// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Deterministic 3D anisotropic boundary-layer (`Tet + Prism`) inflation directly on [`CellMesh<3>`].
//!
//! Supports closed boundary shells, exterior wall-sliding termination walls (`Quad4` / `Tri3` outer
//! facets), and pinned-seam conformal transition splitting (`[S, U, U] -> 1 Tet`,
//! `[S, S, U] -> 2 Tet`, and transitive `[S, S, S]` `Prism -> 3 Tet` sharing canonical ascending
//! vertex-ID quad diagonals) with zero `CellType::Pyramid` requirement, `Bvh3` opposite-wall
//! medial clearance clamping (`<= 0.35 * d_medial`), and `bl_clamped_fraction` diagnostics.

use crate::adapt::metric::{identity, Sym};
use crate::mesh::cells::{simplex_signed_measure, split_quad, CellMesh, CellType};
use crate::mesh::mixed::MixedDiscretisation;
use crate::mesh::quality::{
    cell_dihedral_range_deg_pts, cell_scaled_jacobian_min, orthonormal_frame_from_normal,
    prism_wall_normal_metric, DIHEDRAL_SLIVER_MAX_DEG, DIHEDRAL_SLIVER_MIN_DEG,
};
use crate::meshing::bvh3::{Aabb3, Bvh3};
use crate::meshing::geomdrive::GeomMeshOpts;
use geom::eval::Evaluated;
use geom::labels::LabelMap;
use geom::model::RegionKind;
use geom::select::EntityKind;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

/// Medial clearance fraction ceiling applied to every BL extrusion vertex (`<= 0.35 * d_medial(v)`).
pub const BL_MEDIAL_CLEARANCE_FRACTION: f64 = 0.35;

/// Boundary-layer extrusion specification for a set of 3D boundary/interface labels.
#[derive(Clone, Debug, PartialEq)]
pub struct BoundaryLayerSpec {
    /// Target 1-based boundary/interface facet labels (`LabelMap`).
    /// When empty, applies to all exterior physical wall facets of `into_domains`.
    pub facet_labels: BTreeSet<i32>,
    /// Target 1-based domain labels to inflate INTO (`BTreeSet` empty = any active tetrahedral domain
    /// bordering the target facets).
    pub into_domains: BTreeSet<i32>,
    /// Number of boundary-layer prism stacks (`>= 1`).
    pub n_layers: usize,
    /// Requested first layer thickness in metres (`> 0`).
    pub first_layer: f64,
    /// Geometric thickness growth ratio across consecutive layers (`>= 1.0`).
    pub growth_ratio: f64,
}

/// Diagnostics and per-cell anisotropic metrics produced by [`inflate_boundary_layers`].
#[derive(Clone, Debug, PartialEq)]
pub struct BlReport {
    /// Fraction of BL inflation vertices whose total stack height was clamped by clearance/safety limits.
    pub bl_clamped_fraction: f64,
    /// Total BL inflation vertex columns evaluated.
    pub total_bl_verts: usize,
    /// Count of clamped BL inflation vertex columns.
    pub clamped_verts: usize,
    /// Number of `CellType::Prism` cells emitted.
    pub prism_cells: usize,
    /// Number of conformal transition `CellType::Tet` cells emitted (`[S,U,U]`, `[S,S,U]`, or `Prism -> 3 Tet`).
    pub transition_tet_cells: usize,
    /// Per-cell `Sym<3>` metrics aligned with the mutated `CellMesh<3>` (`identity::<3>()` for core tets;
    /// local wall-normal metrics for prisms and BL transition tets).
    pub cell_metrics: Vec<Sym<3>>,
}

#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

#[inline]
fn scale3(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}

#[inline]
fn normalize3(a: [f64; 3]) -> Option<[f64; 3]> {
    let l = norm3(a);
    (l > 1e-300 && l.is_finite()).then(|| [a[0] / l, a[1] / l, a[2] / l])
}

#[inline]
fn sorted_tri(mut v: [u32; 3]) -> [u32; 3] {
    if v[0] > v[1] {
        v.swap(0, 1);
    }
    if v[1] > v[2] {
        v.swap(1, 2);
    }
    if v[0] > v[1] {
        v.swap(0, 1);
    }
    v
}

#[inline]
fn sorted_pair(a: u32, b: u32) -> [u32; 2] {
    [a.min(b), a.max(b)]
}

#[inline]
fn tri_corner_angle(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    let u = sub3(b, a);
    let v = sub3(c, a);
    let lu = norm3(u);
    let lv = norm3(v);
    if !(lu > 0.0 && lv > 0.0) {
        return 0.0;
    }
    let cos_t = (dot3(u, v) / (lu * lv)).clamp(-1.0, 1.0);
    cos_t.acos()
}

/// Clean-room closest point on triangle `(a, b, c)` to point `p` (Voronoi region classification).
fn closest_point_on_triangle(p: [f64; 3], a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> [f64; 3] {
    let ab = sub3(b, a);
    let ac = sub3(c, a);
    let ap = sub3(p, a);
    let d1 = dot3(ab, ap);
    let d2 = dot3(ac, ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }

    let bp = sub3(p, b);
    let d3 = dot3(ab, bp);
    let d4 = dot3(ac, bp);
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }

    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        return add3(a, scale3(ab, v));
    }

    let cp = sub3(p, c);
    let d5 = dot3(ab, cp);
    let d6 = dot3(ac, cp);
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }

    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        return add3(a, scale3(ac, w));
    }

    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let bc = sub3(c, b);
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return add3(b, scale3(bc, w));
    }

    let denom = 1.0 / (va + vb + vc);
    let v = vb * denom;
    let w = vc * denom;
    add3(a, add3(scale3(ab, v), scale3(ac, w)))
}

/// Clean-room Möller–Trumbore ray-triangle intersection (`t > t_min`).
fn ray_triangle_hit(
    orig: [f64; 3],
    dir: [f64; 3],
    a: [f64; 3],
    b: [f64; 3],
    c: [f64; 3],
    t_min: f64,
    t_max: f64,
) -> Option<f64> {
    let e1 = sub3(b, a);
    let e2 = sub3(c, a);
    let pvec = cross3(dir, e2);
    let det = dot3(e1, pvec);
    if det.abs() <= 1e-18 * (norm3(e1) * norm3(e2)).max(1e-30) {
        return None;
    }
    let inv_det = 1.0 / det;
    let tvec = sub3(orig, a);
    let u = dot3(tvec, pvec) * inv_det;
    if !(-1e-9..=1.0 + 1e-9).contains(&u) {
        return None;
    }
    let qvec = cross3(tvec, e1);
    let v = dot3(dir, qvec) * inv_det;
    if v < -1e-9 || u + v > 1.0 + 1e-9 {
        return None;
    }
    let t = dot3(e2, qvec) * inv_det;
    (t > t_min && t <= t_max && t.is_finite()).then_some(t)
}

/// Solves a small 3x3 linear system `A x = b` via cofactors; returns `None` if singular.
fn solve_3x3(a: [[f64; 3]; 3], b: [f64; 3]) -> Option<[f64; 3]> {
    let det = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    if !(det.is_finite() && det.abs() > 1e-14) {
        return None;
    }
    let det_col = |c: usize| -> f64 {
        let mut m = a;
        for (r, &br) in b.iter().enumerate() {
            m[r][c] = br;
        }
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let x = [det_col(0) / det, det_col(1) / det, det_col(2) / det];
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// Collects deterministic [`BoundaryLayerSpec`] entries from evaluated `Op::Size` rules and global
/// [`GeomMeshOpts`] settings (`None` when neither asks for boundary layers).
pub fn collect_boundary_layer_specs(
    ev: &Evaluated,
    labels: &LabelMap,
    opts: &GeomMeshOpts,
    skip: &[bool],
) -> Vec<BoundaryLayerSpec> {
    if ev.list.dim != 3 {
        return Vec::new();
    }
    let cx = ev.complex();
    let domain_of_region: Vec<i32> = {
        let mut v = vec![0i32; ev.regions().len()];
        for d in &labels.domains {
            if (d.region as usize) < v.len() {
                v[d.region as usize] = d.id;
            }
        }
        v
    };
    let is_active_region = |ri: usize| -> bool {
        ri < ev.regions().len()
            && !skip.get(ri).copied().unwrap_or(false)
            && !matches!(ev.regions()[ri].kind, RegionKind::Hole | RegionKind::Void)
    };
    let active_doms: BTreeSet<i32> = (0..ev.regions().len())
        .filter(|&ri| is_active_region(ri))
        .map(|ri| domain_of_region[ri])
        .filter(|&d| d > 0)
        .collect();
    let pml_doms: BTreeSet<i32> = ev
        .pml_regions()
        .iter()
        .filter_map(|p| domain_of_region.get(p.region as usize).copied())
        .filter(|&d| d > 0)
        .collect();

    let mut face_to_label = vec![0i32; cx.faces.len()];
    for b in &labels.boundaries {
        for &e in &b.entities {
            if let Some(slot) = face_to_label.get_mut(e as usize) {
                *slot = b.id;
            }
        }
    }

    let mut specs = Vec::new();
    let mut explicitly_targeted_labels: BTreeSet<i32> = BTreeSet::new();

    for rule in ev.size_rules() {
        if rule.boundary_layers.is_none()
            && rule.first_layer.is_none()
            && rule.growth_ratio.is_none()
        {
            continue;
        }
        let n_layers = rule
            .boundary_layers
            .or(opts.boundary_layers)
            .unwrap_or(3)
            .max(1);
        let first_layer = rule
            .first_layer
            .or(opts.first_layer)
            .unwrap_or_else(|| (0.1 * rule.h.unwrap_or(opts.h)).max(1e-12));
        let growth_ratio = rule
            .growth_ratio
            .or(opts.growth_ratio)
            .unwrap_or(1.2)
            .max(1.0);

        match rule.entities.kind {
            EntityKind::Faces => {
                let mut flabs = BTreeSet::new();
                for &fid in &rule.entities.ids {
                    if let Some(&bid) = face_to_label.get(fid as usize) {
                        if bid > 0 {
                            flabs.insert(bid);
                            explicitly_targeted_labels.insert(bid);
                        }
                    }
                }
                if !flabs.is_empty() {
                    specs.push(BoundaryLayerSpec {
                        facet_labels: flabs,
                        into_domains: active_doms.clone(),
                        n_layers,
                        first_layer,
                        growth_ratio,
                    });
                }
            }
            EntityKind::Regions => {
                let mut into_doms = BTreeSet::new();
                for &ri in &rule.entities.ids {
                    if is_active_region(ri as usize) {
                        let d = domain_of_region[ri as usize];
                        if d > 0 {
                            into_doms.insert(d);
                        }
                    }
                }
                let mut flabs = BTreeSet::new();
                for (fi, f) in cx.faces.iter().enumerate() {
                    let a_in = f.first.is_some_and(|r| rule.entities.ids.contains(&r));
                    let b_in = f.second.is_some_and(|r| rule.entities.ids.contains(&r));
                    if a_in ^ b_in {
                        let bid = face_to_label[fi];
                        if bid > 0 {
                            flabs.insert(bid);
                            explicitly_targeted_labels.insert(bid);
                        }
                    }
                }
                if !flabs.is_empty() && !into_doms.is_empty() {
                    specs.push(BoundaryLayerSpec {
                        facet_labels: flabs,
                        into_domains: into_doms,
                        n_layers,
                        first_layer,
                        growth_ratio,
                    });
                }
            }
            _ => {}
        }
    }

    if opts.boundary_layers.is_some() || opts.first_layer.is_some() || opts.growth_ratio.is_some() {
        let phys_doms: BTreeSet<i32> = active_doms.difference(&pml_doms).copied().collect();
        if !phys_doms.is_empty() {
            let mut ext_flabs = BTreeSet::new();
            for (fi, f) in cx.faces.iter().enumerate() {
                let first_phys = f.first.is_some_and(|r| {
                    is_active_region(r as usize)
                        && !pml_doms.contains(&domain_of_region[r as usize])
                });
                let second_phys = f.second.is_some_and(|r| {
                    is_active_region(r as usize)
                        && !pml_doms.contains(&domain_of_region[r as usize])
                });
                if first_phys ^ second_phys {
                    let other_is_pml = f
                        .first
                        .is_some_and(|r| pml_doms.contains(&domain_of_region[r as usize]))
                        || f.second
                            .is_some_and(|r| pml_doms.contains(&domain_of_region[r as usize]));
                    let other_is_active_mat = f.first.is_some_and(|r| is_active_region(r as usize))
                        && f.second.is_some_and(|r| is_active_region(r as usize));
                    if !other_is_pml && !other_is_active_mat {
                        let bid = face_to_label[fi];
                        if bid > 0 && !explicitly_targeted_labels.contains(&bid) {
                            ext_flabs.insert(bid);
                        }
                    }
                }
            }
            if !ext_flabs.is_empty() {
                specs.push(BoundaryLayerSpec {
                    facet_labels: ext_flabs,
                    into_domains: phys_doms,
                    n_layers: opts.boundary_layers.unwrap_or(3).max(1),
                    first_layer: opts
                        .first_layer
                        .unwrap_or_else(|| (0.1 * opts.h).max(1e-12)),
                    growth_ratio: opts.growth_ratio.unwrap_or(1.2).max(1.0),
                });
            }
        }
    }

    specs
}

#[derive(Clone, Copy)]
struct SurfTri {
    verts: [u32; 3],
    inward_n: [f64; 3],
    facet_idx: Option<usize>,
    facet_label: i32,
    is_exterior: bool,
    is_bl: bool,
}

#[derive(Clone)]
enum VertexMode {
    Shift {
        dir_unit: [f64; 3],
        normal_scale: f64,
    },
    Pinned,
}

/// Splits a positively oriented prism `[v0, v1, v2, v3, v4, v5]` into 3 conformal positive-volume
/// tetrahedra by coning from its minimum global vertex ID over the faces not containing it,
/// matching [`split_quad`] along every quadrilateral side face.
pub fn split_prism_to_3_tets(vs: &[u32; 6], pts: &[[f64; 3]]) -> [[u32; 4]; 3] {
    let apex_local = (0..6).min_by_key(|&i| vs[i]).unwrap();
    let apex = vs[apex_local];
    let mut out = [[0u32; 4]; 3];
    let mut idx = 0usize;
    for f in CellType::Prism.faces() {
        if f.iter().any(|&l| l as usize == apex_local) {
            continue;
        }
        if f.len() == 3 {
            let mut tet = [
                apex,
                vs[f[0] as usize],
                vs[f[1] as usize],
                vs[f[2] as usize],
            ];
            if simplex_signed_measure::<3>(&[
                pts[tet[0] as usize],
                pts[tet[1] as usize],
                pts[tet[2] as usize],
                pts[tet[3] as usize],
            ]) < 0.0
            {
                tet.swap(2, 3);
            }
            out[idx] = tet;
            idx += 1;
        } else {
            let q = [
                vs[f[0] as usize],
                vs[f[1] as usize],
                vs[f[2] as usize],
                vs[f[3] as usize],
            ];
            for tr in split_quad(&q) {
                let mut tet = [apex, tr[0], tr[1], tr[2]];
                if simplex_signed_measure::<3>(&[
                    pts[tet[0] as usize],
                    pts[tet[1] as usize],
                    pts[tet[2] as usize],
                    pts[tet[3] as usize],
                ]) < 0.0
                {
                    tet.swap(2, 3);
                }
                out[idx] = tet;
                idx += 1;
            }
        }
    }
    debug_assert_eq!(idx, 3);
    out
}

fn orient_tet(pts: &[[f64; 3]], mut tet: [u32; 4]) -> [u32; 4] {
    if simplex_signed_measure::<3>(&[
        pts[tet[0] as usize],
        pts[tet[1] as usize],
        pts[tet[2] as usize],
        pts[tet[3] as usize],
    ]) < 0.0
    {
        tet.swap(2, 3);
    }
    tet
}

fn orient_prism(pts: &[[f64; 3]], mut pr: [u32; 6]) -> [u32; 6] {
    if simplex_signed_measure::<3>(&[
        pts[pr[0] as usize],
        pts[pr[1] as usize],
        pts[pr[2] as usize],
        pts[pr[3] as usize],
    ]) < 0.0
    {
        pr.swap(1, 2);
        pr.swap(4, 5);
    }
    pr
}

fn layer_offsets(n_layers: usize, first_layer: f64, growth_ratio: f64) -> Vec<f64> {
    let mut raw = Vec::with_capacity(n_layers);
    let mut cur = first_layer;
    let mut sum = 0.0;
    for _ in 0..n_layers {
        sum += cur;
        raw.push(sum);
        cur *= growth_ratio;
    }
    if sum > 0.0 {
        for s in &mut raw {
            *s /= sum;
        }
    }
    raw
}

fn requested_stack_height(n_layers: usize, first_layer: f64, growth_ratio: f64) -> f64 {
    let mut sum = 0.0;
    let mut cur = first_layer;
    for _ in 0..n_layers {
        sum += cur;
        cur *= growth_ratio;
    }
    sum
}

/// Computes `v_dir` (normalized direction + ridge/corner thickness scale) at vertex `v` from
/// incident BL triangles `(inward_n, angle)`.
fn compute_inward_normal_vector(incident: &[([f64; 3], f64)]) -> Option<[f64; 3]> {
    let mut avg = [0.0; 3];
    for &(n, ang) in incident {
        let w = ang.max(1e-6);
        avg = add3(avg, scale3(n, w));
    }
    let avg_hat = normalize3(avg)?;

    // Cluster normals within ~10 deg (`dot >= 0.985`) deterministically.
    let mut clusters: Vec<([f64; 3], f64)> = Vec::new();
    for &(n, ang) in incident {
        let w = ang.max(1e-6);
        if let Some((cn, cw)) = clusters
            .iter_mut()
            .find(|(cn, _)| normalize3(*cn).is_some_and(|ch| dot3(ch, n) >= 0.985))
        {
            *cn = add3(*cn, scale3(n, w));
            *cw += w;
        } else {
            clusters.push((scale3(n, w), w));
        }
    }
    let c_hats: Vec<[f64; 3]> = clusters
        .into_iter()
        .filter_map(|(cn, _)| normalize3(cn))
        .collect();

    let mut cand = avg_hat;
    if c_hats.len() == 2 {
        if let Some(b) = normalize3(add3(c_hats[0], c_hats[1])) {
            let d = dot3(b, c_hats[0]);
            if d > 0.25 {
                let s = (1.0 / d).min(2.5);
                cand = scale3(b, s);
            }
        }
    } else if c_hats.len() >= 3 {
        // Solve normal equations (N^T N) x = N^T 1 over cluster normals.
        let mut ata = [[0.0; 3]; 3];
        let mut atb = [0.0; 3];
        for n in &c_hats {
            for r in 0..3 {
                atb[r] += n[r];
                for c in 0..3 {
                    ata[r][c] += n[r] * n[c];
                }
            }
        }
        if let Some(sol) = solve_3x3(ata, atb) {
            let len = norm3(sol);
            if len.is_finite()
                && (0.5..=3.0).contains(&len)
                && incident.iter().all(|&(n, _)| dot3(sol, n) > 0.1)
            {
                cand = sol;
            }
        }
    }
    if incident.iter().all(|&(n, _)| dot3(cand, n) > 0.05) {
        Some(cand)
    } else if incident.iter().all(|&(n, _)| dot3(avg_hat, n) > 0.05) {
        Some(avg_hat)
    } else {
        None
    }
}

/// Inflates anisotropic 3D boundary-layer prism stacks directly inside `cm: &mut CellMesh<3>`
/// for all matching [`BoundaryLayerSpec`] rules.
pub fn inflate_boundary_layers(
    cm: &mut CellMesh<3>,
    specs: &[BoundaryLayerSpec],
) -> Result<BlReport, String> {
    if specs.is_empty() || cm.n_cells() == 0 {
        return Ok(BlReport {
            bl_clamped_fraction: 0.0,
            total_bl_verts: 0,
            clamped_verts: 0,
            prism_cells: cm.types.iter().filter(|&&t| t == CellType::Prism).count(),
            transition_tet_cells: 0,
            cell_metrics: vec![identity::<3>(); cm.n_cells()],
        });
    }
    for sp in specs {
        if sp.n_layers < 1 {
            return Err("boundary_layers must be >= 1".into());
        }
        if !(sp.first_layer > 0.0 && sp.first_layer.is_finite()) {
            return Err("first_layer must be > 0 and finite".into());
        }
        if !(sp.growth_ratio >= 1.0 && sp.growth_ratio.is_finite()) {
            return Err("growth_ratio must be >= 1.0 and finite".into());
        }
    }

    let n_orig_cells = cm.n_cells();
    let n_orig_pts = cm.n_points();
    let n_orig_facets = cm.n_facets();

    // Mark vertices touching any non-Tet cell (e.g. structured PML cells) so they stay untouched.
    let mut touches_non_tet = vec![false; n_orig_pts];
    for c in 0..n_orig_cells {
        if cm.types[c] != CellType::Tet {
            for &v in cm.cell(c) {
                touches_non_tet[v as usize] = true;
            }
        }
    }

    // Build original face -> incident Tet cells map.
    let mut face_cells: BTreeMap<[u32; 3], Vec<(usize, u32)>> = BTreeMap::new();
    for c in 0..n_orig_cells {
        if cm.types[c] != CellType::Tet {
            continue;
        }
        let vs = cm.cell(c);
        for skip_l in 0..4 {
            let mut tri = [0u32; 3];
            let mut ti = 0;
            for (i, &v) in vs.iter().enumerate() {
                if i != skip_l {
                    tri[ti] = v;
                    ti += 1;
                }
            }
            face_cells
                .entry(sorted_tri(tri))
                .or_default()
                .push((c, vs[skip_l]));
        }
    }

    // Build labelled facet lookup by sorted triangle key (only Tri3 facets).
    let mut facet_by_key: BTreeMap<[u32; 3], (usize, i32)> = BTreeMap::new();
    for f in 0..n_orig_facets {
        let fv = cm.facet(f);
        if fv.len() == 3 {
            facet_by_key.insert(sorted_tri([fv[0], fv[1], fv[2]]), (f, cm.facet_label[f]));
        }
    }

    // Determine receiving domains in deterministic ascending order.
    let mut candidate_doms: BTreeSet<i32> = BTreeSet::new();
    for c in 0..n_orig_cells {
        if cm.types[c] == CellType::Tet {
            candidate_doms.insert(cm.label[c]);
        }
    }

    // Precompute original Tet data so multiple domains do not interfere.
    let orig_tets: Vec<([u32; 4], i32, f64)> = (0..n_orig_cells)
        .filter(|&c| cm.types[c] == CellType::Tet)
        .map(|c| {
            let vs = cm.cell(c);
            let t = [vs[0], vs[1], vs[2], vs[3]];
            let vol = simplex_signed_measure::<3>(&[
                cm.points[t[0] as usize],
                cm.points[t[1] as usize],
                cm.points[t[2] as usize],
                cm.points[t[3] as usize],
            ]);
            (t, cm.label[c], vol)
        })
        .collect();
    let mut tet_idx_map = vec![usize::MAX; n_orig_cells];
    {
        let mut ti = 0;
        for c in 0..n_orig_cells {
            if cm.types[c] == CellType::Tet {
                tet_idx_map[c] = ti;
                ti += 1;
            }
        }
    }

    let orig_pts = cm.points.clone();
    let orig_facets: Vec<(Vec<u32>, i32)> = (0..n_orig_facets)
        .map(|f| (cm.facet(f).to_vec(), cm.facet_label[f]))
        .collect();

    // Per-domain replacements: core Tet vertex substitution maps `(cell_idx, [v0..v3])`,
    // updated non-BL exterior facets, newly created prisms/transition tets, and metrics.
    let mut updated_tet_verts: Vec<[u32; 4]> = orig_tets.iter().map(|t| t.0).collect();
    let mut updated_facets: Vec<(Vec<u32>, i32)> = orig_facets.clone();
    let mut extra_cells: Vec<(CellType, Vec<u32>, i32, Sym<3>)> = Vec::new();
    let mut extra_facets: Vec<(Vec<u32>, i32)> = Vec::new();

    let mut total_bl_verts = 0usize;
    let mut clamped_verts = 0usize;

    for dom_id in candidate_doms {
        // Check if any spec targets `dom_id`.
        let matching_specs: Vec<&BoundaryLayerSpec> = specs
            .iter()
            .filter(|sp| sp.into_domains.is_empty() || sp.into_domains.contains(&dom_id))
            .collect();
        if matching_specs.is_empty() {
            continue;
        }

        // Collect all surface triangles (both exterior and domain-interface) of `dom_id`.
        let mut dom_tris: Vec<SurfTri> = Vec::new();
        let mut tri_spec_params: Vec<(usize, f64, f64)> = Vec::new();
        for (key, inc) in &face_cells {
            // Check if `dom_id` owns a cell on this face, and if it is a boundary/interface of `dom_id`.
            let in_dom: Vec<(usize, u32)> = inc
                .iter()
                .copied()
                .filter(|&(c, _)| cm.label[c] == dom_id)
                .collect();
            if in_dom.len() != 1 {
                continue;
            }
            let (_cell_idx, opp_v) = in_dom[0];
            let is_exterior = inc.len() == 1;
            let (facet_idx, facet_label, tri_verts) = match facet_by_key.get(key) {
                Some(&(fi, flab)) => {
                    let fv = &orig_facets[fi].0;
                    (Some(fi), flab, [fv[0], fv[1], fv[2]])
                }
                None => (None, 0, *key),
            };
            let mut n_raw = cross3(
                sub3(
                    orig_pts[tri_verts[1] as usize],
                    orig_pts[tri_verts[0] as usize],
                ),
                sub3(
                    orig_pts[tri_verts[2] as usize],
                    orig_pts[tri_verts[0] as usize],
                ),
            );
            if dot3(
                n_raw,
                sub3(orig_pts[opp_v as usize], orig_pts[tri_verts[0] as usize]),
            ) < 0.0
            {
                n_raw = scale3(n_raw, -1.0);
            }
            let Some(inward_n) = normalize3(n_raw) else {
                continue;
            };

            // Determine whether this triangle is a BL target in `dom_id`.
            let mut matched_spec: Option<(usize, f64, f64)> = None;
            for sp in &matching_specs {
                let hit = if sp.facet_labels.is_empty() {
                    is_exterior && facet_label > 0
                } else {
                    facet_label > 0 && sp.facet_labels.contains(&facet_label)
                };
                if hit {
                    matched_spec = Some((sp.n_layers, sp.first_layer, sp.growth_ratio));
                }
            }

            dom_tris.push(SurfTri {
                verts: tri_verts,
                inward_n,
                facet_idx,
                facet_label,
                is_exterior,
                is_bl: matched_spec.is_some(),
            });
            tri_spec_params.push(matched_spec.unwrap_or((0, 0.0, 1.0)));
        }

        let bl_tri_indices: Vec<usize> = dom_tris
            .iter()
            .enumerate()
            .filter_map(|(i, t)| t.is_bl.then_some(i))
            .collect();
        if bl_tri_indices.is_empty() {
            continue;
        }

        // Unify (n_layers, first_layer, growth_ratio) per connected BL patch in `dom_id`.
        let mut edge_to_bl: BTreeMap<[u32; 2], Vec<usize>> = BTreeMap::new();
        for &ti in &bl_tri_indices {
            let v = dom_tris[ti].verts;
            for (i, j) in [(0, 1), (1, 2), (2, 0)] {
                edge_to_bl
                    .entry(sorted_pair(v[i], v[j]))
                    .or_default()
                    .push(ti);
            }
        }
        let mut patch_id_of_tri = vec![usize::MAX; dom_tris.len()];
        let mut patches: Vec<(Vec<usize>, usize)> = Vec::new();
        for &start in &bl_tri_indices {
            if patch_id_of_tri[start] != usize::MAX {
                continue;
            }
            let pid = patches.len();
            let mut q = VecDeque::new();
            let mut comp = Vec::new();
            let mut max_n = tri_spec_params[start].0;
            patch_id_of_tri[start] = pid;
            q.push_back(start);
            while let Some(ti) = q.pop_front() {
                comp.push(ti);
                max_n = max_n.max(tri_spec_params[ti].0);
                let v = dom_tris[ti].verts;
                for (i, j) in [(0, 1), (1, 2), (2, 0)] {
                    if let Some(nbrs) = edge_to_bl.get(&sorted_pair(v[i], v[j])) {
                        for &nb in nbrs {
                            if patch_id_of_tri[nb] == usize::MAX {
                                patch_id_of_tri[nb] = pid;
                                q.push_back(nb);
                            }
                        }
                    }
                }
            }
            patches.push((comp, max_n));
        }

        // Build vertex -> incident BL / non-BL surface triangles in `dom_id`.
        let mut v_bl_tris: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        let mut v_nonbl_tris: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for (ti, st) in dom_tris.iter().enumerate() {
            for &v in &st.verts {
                if st.is_bl {
                    v_bl_tris.entry(v).or_default().push(ti);
                } else {
                    v_nonbl_tris.entry(v).or_default().push(ti);
                }
            }
        }

        // Build surface triangle BVH for exact opposite-wall medial clearance `d_medial(v)`.
        let mut dom_bbox = Aabb3::EMPTY;
        let tri_boxes: Vec<Aabb3> = dom_tris
            .iter()
            .map(|st| {
                let mut b = Aabb3::from_point(orig_pts[st.verts[0] as usize]);
                b.grow(orig_pts[st.verts[1] as usize]);
                b.grow(orig_pts[st.verts[2] as usize]);
                dom_bbox = dom_bbox.union(&b);
                b
            })
            .collect();
        let bvh = Bvh3::build(tri_boxes);
        let dom_diag = norm3(sub3(dom_bbox.hi, dom_bbox.lo)).max(1e-12);

        // Process each connected BL patch in `dom_id` (usually 1 closed shell or 1 partial patch).
        for (patch_tris, n_layers) in patches {
            let mut patch_verts: BTreeSet<u32> = BTreeSet::new();
            for &ti in &patch_tris {
                for &v in &dom_tris[ti].verts {
                    patch_verts.insert(v);
                }
            }

            // Compute per-vertex requested (first_layer, growth_ratio) by deterministic min/avg across incident patch tris.
            let mut v_req_first: BTreeMap<u32, f64> = BTreeMap::new();
            let mut v_req_growth: BTreeMap<u32, f64> = BTreeMap::new();
            for &v in &patch_verts {
                let mut fl_sum = 0.0;
                let mut gr_sum = 0.0;
                let mut cnt = 0usize;
                for &ti in &v_bl_tris[&v] {
                    let (_, fl, gr) = tri_spec_params[ti];
                    fl_sum += fl;
                    gr_sum += gr;
                    cnt += 1;
                }
                v_req_first.insert(v, fl_sum / (cnt as f64));
                v_req_growth.insert(v, gr_sum / (cnt as f64));
            }

            // Classify each vertex as `Shift` or `Pinned` and compute extrusion vector.
            let mut v_mode: BTreeMap<u32, VertexMode> = BTreeMap::new();
            for &v in &patch_verts {
                if touches_non_tet[v as usize] {
                    v_mode.insert(v, VertexMode::Pinned);
                    continue;
                }
                let mut inc_bl = Vec::new();
                for &ti in &v_bl_tris[&v] {
                    let st = &dom_tris[ti];
                    let pos = st.verts.iter().position(|&x| x == v).unwrap();
                    let pa = orig_pts[st.verts[pos] as usize];
                    let pb = orig_pts[st.verts[(pos + 1) % 3] as usize];
                    let pc = orig_pts[st.verts[(pos + 2) % 3] as usize];
                    let ang = tri_corner_angle(pa, pb, pc);
                    inc_bl.push((st.inward_n, ang));
                }
                let Some(v_dir) = compute_inward_normal_vector(&inc_bl) else {
                    v_mode.insert(v, VertexMode::Pinned);
                    continue;
                };

                let nonbl_list = v_nonbl_tris.get(&v).map(Vec::as_slice).unwrap_or(&[]);
                if nonbl_list.is_empty() {
                    let len = norm3(v_dir);
                    let dir_unit = normalize3(v_dir).unwrap();
                    v_mode.insert(
                        v,
                        VertexMode::Shift {
                            dir_unit,
                            normal_scale: len,
                        },
                    );
                    continue;
                }

                // Check if ALL incident non-BL facets are exterior walls admitting a tangent slide.
                let all_ext = nonbl_list.iter().all(|&ti| {
                    let st = &dom_tris[ti];
                    st.is_exterior && st.verts.iter().all(|&u| !touches_non_tet[u as usize])
                });
                if !all_ext {
                    v_mode.insert(v, VertexMode::Pinned);
                    continue;
                }

                // Cluster wall normals within tight planar tolerance (`dot >= 0.9999`).
                let mut w_clusters: Vec<[f64; 3]> = Vec::new();
                for &ti in nonbl_list {
                    let wn = dom_tris[ti].inward_n;
                    if !w_clusters.iter().any(|&cw| dot3(cw, wn) >= 0.9999) {
                        w_clusters.push(wn);
                    }
                }
                let proj_opt = match w_clusters.len() {
                    1 => {
                        let w0 = w_clusters[0];
                        Some(sub3(v_dir, scale3(w0, dot3(v_dir, w0))))
                    }
                    2 => normalize3(cross3(w_clusters[0], w_clusters[1]))
                        .map(|line| scale3(line, dot3(v_dir, line))),
                    _ => None,
                };

                let Some(proj) = proj_opt else {
                    v_mode.insert(v, VertexMode::Pinned);
                    continue;
                };
                let plen = norm3(proj);
                let vlen = norm3(v_dir).max(1e-30);
                let Some(p_hat) = normalize3(proj) else {
                    v_mode.insert(v, VertexMode::Pinned);
                    continue;
                };
                let valid_slide = plen >= 0.25 * vlen
                    && inc_bl.iter().all(|&(n, _)| dot3(p_hat, n) > 0.15)
                    && nonbl_list
                        .iter()
                        .all(|&ti| dot3(p_hat, dom_tris[ti].inward_n).abs() <= 1e-4);
                if valid_slide {
                    let avg_n_proj = inc_bl
                        .iter()
                        .map(|&(n, ang)| dot3(p_hat, n) * ang.max(1e-6))
                        .sum::<f64>()
                        / inc_bl.iter().map(|&(_, a)| a.max(1e-6)).sum::<f64>();
                    let n_scale = (1.0 / avg_n_proj.max(0.4)).min(2.5);
                    v_mode.insert(
                        v,
                        VertexMode::Shift {
                            dir_unit: p_hat,
                            normal_scale: n_scale,
                        },
                    );
                } else {
                    v_mode.insert(v, VertexMode::Pinned);
                }
            }

            // Evaluate opposite-wall medial clearance `d_medial(v)` & request heights.
            let mut v_h_req: BTreeMap<u32, f64> = BTreeMap::new();
            let mut v_h_final: BTreeMap<u32, f64> = BTreeMap::new();
            let mut v_medial_clamped: BTreeMap<u32, bool> = BTreeMap::new();
            let mut shift_verts: Vec<u32> = Vec::new();

            for (&v, mode) in &v_mode {
                let VertexMode::Shift {
                    dir_unit,
                    normal_scale,
                } = *mode
                else {
                    continue;
                };
                shift_verts.push(v);
                let pv = orig_pts[v as usize];
                let h_req = normal_scale
                    * requested_stack_height(n_layers, v_req_first[&v], v_req_growth[&v]);
                v_h_req.insert(v, h_req);

                // Ray hit along `dir_unit`.
                let t_min_ray = 1e-9 * dom_diag;
                let ray_hit =
                    bvh.ray_intersect(pv, dir_unit, t_min_ray, dom_diag * 2.0, |tid, best_t| {
                        let st = &dom_tris[tid as usize];
                        if st.verts.contains(&v) {
                            return None;
                        }
                        let a = orig_pts[st.verts[0] as usize];
                        let b = orig_pts[st.verts[1] as usize];
                        let c = orig_pts[st.verts[2] as usize];
                        // Exclude triangles coplanar with `pv` (e.g. non-BL sliding walls `pv` lies on).
                        if dot3(sub3(a, pv), st.inward_n).abs() <= 1e-6 * dom_diag {
                            return None;
                        }
                        ray_triangle_hit(pv, dir_unit, a, b, c, t_min_ray, best_t).map(|t| (t, ()))
                    });
                let t_ray = ray_hit.map_or(f64::INFINITY, |(_, t, _)| t);

                // Nearest opposing / confronting surface triangle.
                let opp_hit = bvh.nearest_point(pv, dom_diag * 2.0, |tid, best_d| {
                    let st = &dom_tris[tid as usize];
                    if st.verts.contains(&v) {
                        return None;
                    }
                    let a = orig_pts[st.verts[0] as usize];
                    let b = orig_pts[st.verts[1] as usize];
                    let c = orig_pts[st.verts[2] as usize];
                    let q = closest_point_on_triangle(pv, a, b, c);
                    let dv = sub3(q, pv);
                    let d = norm3(dv);
                    if d <= 1e-12 * dom_diag || d > best_d {
                        return None;
                    }
                    // Exclude triangles coplanar with `pv` (same flat or sliding wall).
                    if dot3(dv, st.inward_n).abs() <= 1e-4 * d {
                        return None;
                    }
                    // Require opposing/transverse obstacle strictly in front of `pv`.
                    if dot3(dv, dir_unit) > 0.15 * d && dot3(st.inward_n, dir_unit) < 0.25 {
                        Some((d, ()))
                    } else {
                        None
                    }
                });
                let d_opp = opp_hit.map_or(f64::INFINITY, |(_, d, _)| d);

                let d_medial = t_ray.min(d_opp);
                let d_medial = if d_medial.is_finite() {
                    d_medial
                } else {
                    dom_diag
                };
                let limit_medial = BL_MEDIAL_CLEARANCE_FRACTION * d_medial;
                if h_req > limit_medial {
                    v_medial_clamped.insert(v, true);
                    v_h_final.insert(v, limit_medial);
                } else {
                    v_medial_clamped.insert(v, false);
                    v_h_final.insert(v, h_req);
                }
            }

            if shift_verts.is_empty() {
                continue;
            }

            // Build vertex -> original `dom_id` Tet indices for local core-tet & prism positivity check.
            let mut v_dom_tets: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
            for (c, &ti) in tet_idx_map.iter().enumerate() {
                if ti == usize::MAX || orig_tets[ti].1 != dom_id {
                    continue;
                }
                let t = updated_tet_verts[ti];
                for &v in &t {
                    if v_h_final.contains_key(&v) {
                        v_dom_tets.entry(v).or_default().push(c);
                    }
                }
            }

            // Safety damping pass: ensure NO core Tet inverts (`vol >= 0.05 * vol_orig`) and NO
            // full prism column self-intersects (`det > 0` across every corner).
            for _pass in 0..16 {
                let mut bad_verts: BTreeSet<u32> = BTreeSet::new();
                let shifted_pos = |u: u32| -> [f64; 3] {
                    if let (Some(VertexMode::Shift { dir_unit, .. }), Some(&h)) =
                        (v_mode.get(&u), v_h_final.get(&u))
                    {
                        add3(orig_pts[u as usize], scale3(*dir_unit, h))
                    } else {
                        orig_pts[u as usize]
                    }
                };
                for (c, &ti) in tet_idx_map.iter().enumerate() {
                    if ti == usize::MAX || orig_tets[ti].1 != dom_id {
                        continue;
                    }
                    let t = updated_tet_verts[ti];
                    if !t.iter().any(|v| v_h_final.contains_key(v)) {
                        continue;
                    }
                    let v_orig = orig_tets[ti].2;
                    let p_new = [
                        shifted_pos(t[0]),
                        shifted_pos(t[1]),
                        shifted_pos(t[2]),
                        shifted_pos(t[3]),
                    ];
                    let v_new = simplex_signed_measure::<3>(&p_new);
                    let mut tet_bad = !(v_new.is_finite() && v_new >= 0.05 * v_orig);
                    if !tet_bad {
                        let (orig_min, orig_max) = cell_dihedral_range_deg_pts(
                            CellType::Tet,
                            &[
                                orig_pts[t[0] as usize],
                                orig_pts[t[1] as usize],
                                orig_pts[t[2] as usize],
                                orig_pts[t[3] as usize],
                            ],
                        );
                        if orig_min >= DIHEDRAL_SLIVER_MIN_DEG
                            && orig_max <= DIHEDRAL_SLIVER_MAX_DEG
                        {
                            let (new_min, new_max) =
                                cell_dihedral_range_deg_pts(CellType::Tet, &p_new);
                            let req_min = orig_min.min(DIHEDRAL_SLIVER_MIN_DEG + 0.5);
                            let req_max = orig_max.max(DIHEDRAL_SLIVER_MAX_DEG - 0.5);
                            if !(new_min.is_finite()
                                && new_max.is_finite()
                                && new_min >= req_min
                                && new_max <= req_max)
                            {
                                tet_bad = true;
                            }
                        }
                    }
                    if tet_bad {
                        let _ = c;
                        for &u in &t {
                            if v_h_final.contains_key(&u) {
                                bad_verts.insert(u);
                            }
                        }
                    }
                }
                for &tri_idx in &patch_tris {
                    let st = &dom_tris[tri_idx];
                    let [a, b, c] = st.verts;
                    let n_shift = [a, b, c]
                        .iter()
                        .filter(|v| v_h_final.contains_key(v))
                        .count();
                    if n_shift == 3 {
                        let pa0 = orig_pts[a as usize];
                        let pb0 = orig_pts[b as usize];
                        let pc0 = orig_pts[c as usize];
                        let pa1 = shifted_pos(a);
                        let pb1 = shifted_pos(b);
                        let pc1 = shifted_pos(c);
                        let mut pts6 = [pa0, pb0, pc0, pa1, pb1, pc1];
                        let mut pr_local = [0u32, 1, 2, 3, 4, 5];
                        if simplex_signed_measure::<3>(&[pa0, pb0, pc0, pa1]) < 0.0 {
                            pts6.swap(1, 2);
                            pts6.swap(4, 5);
                            pr_local = [0, 2, 1, 3, 5, 4];
                        }
                        let mut tmp = CellMesh::<3>::new();
                        tmp.points = pts6.to_vec();
                        tmp.push_cell(CellType::Prism, &[0, 1, 2, 3, 4, 5], dom_id);
                        let _ = pr_local;
                        let sj = cell_scaled_jacobian_min(&tmp, 0);
                        if !(sj.is_finite() && sj > 0.02) {
                            bad_verts.insert(a);
                            bad_verts.insert(b);
                            bad_verts.insert(c);
                        }
                    }
                }
                if bad_verts.is_empty() {
                    break;
                }
                for u in bad_verts {
                    if let Some(h) = v_h_final.get_mut(&u) {
                        *h *= 0.5;
                    }
                }
            }

            // Record clamping stats for this patch.
            for &v in &shift_verts {
                total_bl_verts += 1;
                let h_req = v_h_req[&v];
                let h_fin = v_h_final[&v];
                if v_medial_clamped[&v] || h_fin < h_req * (1.0 - 1e-9) {
                    clamped_verts += 1;
                }
            }

            // Allocate extruded interior vertex towers `[v_1, ..., v_N]`.
            let mut v_stack: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
            for &v in &shift_verts {
                let VertexMode::Shift { dir_unit, .. } = v_mode[&v] else {
                    continue;
                };
                let h_fin = v_h_final[&v];
                let fracs = layer_offsets(n_layers, v_req_first[&v], v_req_growth[&v]);
                let pv = orig_pts[v as usize];
                let mut col = Vec::with_capacity(n_layers);
                for frac in fracs {
                    let vid = cm.points.len() as u32;
                    cm.points.push(add3(pv, scale3(dir_unit, h_fin * frac)));
                    col.push(vid);
                }
                v_stack.insert(v, col);
            }

            // Substitute `v -> v_N` in core `Tet`s and in exterior non-BL facets of `dom_id`.
            let map_dom_end = |v: u32| -> u32 {
                v_stack
                    .get(&v)
                    .and_then(|col| col.last().copied())
                    .unwrap_or(v)
            };
            for (ti, t) in updated_tet_verts.iter_mut().enumerate() {
                if orig_tets[ti].1 != dom_id {
                    continue;
                }
                for slot in t.iter_mut() {
                    *slot = map_dom_end(*slot);
                }
            }
            for st in &dom_tris {
                if !st.is_bl && st.is_exterior {
                    if let Some(fi) = st.facet_idx {
                        let fv = &mut updated_facets[fi].0;
                        for slot in fv.iter_mut() {
                            *slot = map_dom_end(*slot);
                        }
                    }
                }
            }

            // Determine which `[S, S, S]` triangles in this patch must split to 3 conformal Tets
            // (because they share an `(S, S)` quad side wall with a `[S, S, U]` pinned-seam cell).
            let patch_set: BTreeSet<usize> = patch_tris.iter().copied().collect();
            let mut split_to_tets: BTreeSet<usize> = BTreeSet::new();
            let mut queue: VecDeque<usize> = VecDeque::new();
            for &ti in &patch_tris {
                let n_shift = dom_tris[ti]
                    .verts
                    .iter()
                    .filter(|v| v_stack.contains_key(v))
                    .count();
                if n_shift > 0 && n_shift < 3 {
                    split_to_tets.insert(ti);
                    queue.push_back(ti);
                }
            }
            while let Some(ti) = queue.pop_front() {
                let v = dom_tris[ti].verts;
                for (i, j) in [(0, 1), (1, 2), (2, 0)] {
                    if !(v_stack.contains_key(&v[i]) && v_stack.contains_key(&v[j])) {
                        continue;
                    }
                    if let Some(nbrs) = edge_to_bl.get(&sorted_pair(v[i], v[j])) {
                        for &nb in nbrs {
                            if patch_set.contains(&nb) && !split_to_tets.contains(&nb) {
                                split_to_tets.insert(nb);
                                queue.push_back(nb);
                            }
                        }
                    }
                }
            }

            let layer_vert = |v: u32, k: usize| -> u32 {
                if k == 0 {
                    v
                } else {
                    v_stack.get(&v).map_or(v, |col| col[k - 1])
                }
            };

            // Emit Prisms / conformal transition Tets for each layer `k = 0..n_layers`.
            for &ti in &patch_tris {
                let st = &dom_tris[ti];
                let [a, b, c] = st.verts;
                let shifted: Vec<u32> = [a, b, c]
                    .iter()
                    .copied()
                    .filter(|v| v_stack.contains_key(v))
                    .collect();
                let pinned: Vec<u32> = [a, b, c]
                    .iter()
                    .copied()
                    .filter(|v| !v_stack.contains_key(v))
                    .collect();
                let dirs = orthonormal_frame_from_normal(st.inward_n);

                for k in 0..n_layers {
                    match shifted.len() {
                        3 => {
                            let pr = orient_prism(
                                &cm.points,
                                [
                                    layer_vert(a, k),
                                    layer_vert(b, k),
                                    layer_vert(c, k),
                                    layer_vert(a, k + 1),
                                    layer_vert(b, k + 1),
                                    layer_vert(c, k + 1),
                                ],
                            );
                            if split_to_tets.contains(&ti) {
                                let tets = split_prism_to_3_tets(&pr, &cm.points);
                                let h_norm = dot3(
                                    sub3(cm.points[pr[3] as usize], cm.points[pr[0] as usize]),
                                    st.inward_n,
                                )
                                .abs()
                                .max(1e-18);
                                let h_lat = ((norm3(sub3(
                                    cm.points[pr[1] as usize],
                                    cm.points[pr[0] as usize],
                                )) + norm3(sub3(
                                    cm.points[pr[2] as usize],
                                    cm.points[pr[0] as usize],
                                )) + norm3(sub3(
                                    cm.points[pr[2] as usize],
                                    cm.points[pr[1] as usize],
                                ))) / 3.0)
                                    .max(1e-18);
                                let met = crate::adapt::metric::from_sizes(
                                    &[h_norm, h_lat, h_lat],
                                    &dirs,
                                );
                                for t in tets {
                                    extra_cells.push((CellType::Tet, t.to_vec(), dom_id, met));
                                }
                            } else {
                                extra_cells.push((
                                    CellType::Prism,
                                    pr.to_vec(),
                                    dom_id,
                                    identity::<3>(),
                                ));
                            }
                        }
                        2 => {
                            let (s0, s1, u) = (shifted[0], shifted[1], pinned[0]);
                            let q = [
                                layer_vert(s0, k),
                                layer_vert(s1, k),
                                layer_vert(s1, k + 1),
                                layer_vert(s0, k + 1),
                            ];
                            let h_norm = dot3(
                                sub3(cm.points[q[3] as usize], cm.points[q[0] as usize]),
                                st.inward_n,
                            )
                            .abs()
                            .max(1e-18);
                            let h_lat =
                                ((norm3(sub3(cm.points[b as usize], cm.points[a as usize]))
                                    + norm3(sub3(cm.points[c as usize], cm.points[a as usize]))
                                    + norm3(sub3(cm.points[c as usize], cm.points[b as usize])))
                                    / 3.0)
                                    .max(1e-18);
                            let met =
                                crate::adapt::metric::from_sizes(&[h_norm, h_lat, h_lat], &dirs);
                            for tr in split_quad(&q) {
                                let tet = orient_tet(&cm.points, [u, tr[0], tr[1], tr[2]]);
                                extra_cells.push((CellType::Tet, tet.to_vec(), dom_id, met));
                            }
                        }
                        1 => {
                            let (s0, u, v) = (shifted[0], pinned[0], pinned[1]);
                            let s_lo = layer_vert(s0, k);
                            let s_hi = layer_vert(s0, k + 1);
                            let tet = orient_tet(&cm.points, [u, v, s_lo, s_hi]);
                            let h_norm = dot3(
                                sub3(cm.points[s_hi as usize], cm.points[s_lo as usize]),
                                st.inward_n,
                            )
                            .abs()
                            .max(1e-18);
                            let h_lat =
                                ((norm3(sub3(cm.points[b as usize], cm.points[a as usize]))
                                    + norm3(sub3(cm.points[c as usize], cm.points[a as usize]))
                                    + norm3(sub3(cm.points[c as usize], cm.points[b as usize])))
                                    / 3.0)
                                    .max(1e-18);
                            let met =
                                crate::adapt::metric::from_sizes(&[h_norm, h_lat, h_lat], &dirs);
                            extra_cells.push((CellType::Tet, tet.to_vec(), dom_id, met));
                        }
                        _ => {}
                    }
                }
            }

            // Emit exposed termination wall facets along any edge shared between `patch_tris`
            // and an exterior non-BL facet of `dom_id`.
            let mut nonbl_ext_edge_label: BTreeMap<[u32; 2], i32> = BTreeMap::new();
            for st in &dom_tris {
                if !st.is_bl && st.is_exterior && st.facet_label > 0 {
                    let v = st.verts;
                    for (i, j) in [(0, 1), (1, 2), (2, 0)] {
                        nonbl_ext_edge_label.insert(sorted_pair(v[i], v[j]), st.facet_label);
                    }
                }
            }
            for &ti in &patch_tris {
                let v = dom_tris[ti].verts;
                let was_split = split_to_tets.contains(&ti);
                for (i, j) in [(0, 1), (1, 2), (2, 0)] {
                    let (ea, eb) = (v[i], v[j]);
                    let Some(&wlab) = nonbl_ext_edge_label.get(&sorted_pair(ea, eb)) else {
                        continue;
                    };
                    let sa = v_stack.contains_key(&ea);
                    let sb = v_stack.contains_key(&eb);
                    match (sa, sb) {
                        (true, true) => {
                            for k in 0..n_layers {
                                let q = [
                                    layer_vert(ea, k),
                                    layer_vert(eb, k),
                                    layer_vert(eb, k + 1),
                                    layer_vert(ea, k + 1),
                                ];
                                if was_split {
                                    for tr in split_quad(&q) {
                                        extra_facets.push((tr.to_vec(), wlab));
                                    }
                                } else {
                                    extra_facets.push((q.to_vec(), wlab));
                                }
                            }
                        }
                        (true, false) => {
                            for k in 0..n_layers {
                                extra_facets.push((
                                    vec![eb, layer_vert(ea, k), layer_vert(ea, k + 1)],
                                    wlab,
                                ));
                            }
                        }
                        (false, true) => {
                            for k in 0..n_layers {
                                extra_facets.push((
                                    vec![ea, layer_vert(eb, k), layer_vert(eb, k + 1)],
                                    wlab,
                                ));
                            }
                        }
                        (false, false) => {}
                    }
                }
            }
        }
    }

    if extra_cells.is_empty() && total_bl_verts == 0 {
        return Ok(BlReport {
            bl_clamped_fraction: 0.0,
            total_bl_verts: 0,
            clamped_verts: 0,
            prism_cells: cm.types.iter().filter(|&&t| t == CellType::Prism).count(),
            transition_tet_cells: 0,
            cell_metrics: vec![identity::<3>(); cm.n_cells()],
        });
    }

    // Rebuild `CellMesh<3>` cleanly with updated core Tets, non-Tet cells (if any), and new BL cells.
    let pts = std::mem::take(&mut cm.points);
    let edge_nodes = std::mem::take(&mut cm.edge_nodes);
    let qp_edges = std::mem::take(&mut cm.qp_edges);
    let quad_face_nodes = std::mem::take(&mut cm.quad_face_nodes);

    let mut out = CellMesh::<3>::new();
    out.points = pts;

    let mut cell_metrics = Vec::with_capacity(n_orig_cells + extra_cells.len());
    for c in 0..n_orig_cells {
        let ti = tet_idx_map[c];
        if ti != usize::MAX {
            out.push_cell(CellType::Tet, &updated_tet_verts[ti], orig_tets[ti].1);
        } else {
            out.push_cell(cm.types[c], cm.cell(c), cm.label[c]);
        }
        cell_metrics.push(identity::<3>());
    }
    let mut prism_cells = 0usize;
    let mut transition_tet_cells = 0usize;
    for (ct, vs, lab, met) in extra_cells {
        let idx = out.n_cells();
        out.push_cell(ct, &vs, lab);
        if ct == CellType::Prism {
            prism_cells += 1;
            cell_metrics.push(prism_wall_normal_metric(&out, idx));
        } else {
            transition_tet_cells += 1;
            cell_metrics.push(met);
        }
    }

    for (fv, flab) in updated_facets {
        out.push_facet(&fv, flab);
    }
    for (fv, flab) in extra_facets {
        out.push_facet(&fv, flab);
    }

    out.edge_nodes = edge_nodes;
    out.qp_edges = qp_edges;
    out.quad_face_nodes = quad_face_nodes;
    out.retain_existing_edge_nodes();

    MixedDiscretisation::from_cell_mesh(&out)?.check()?;
    *cm = out;

    let bl_clamped_fraction = if total_bl_verts > 0 {
        (clamped_verts as f64) / (total_bl_verts as f64)
    } else {
        0.0
    };

    Ok(BlReport {
        bl_clamped_fraction,
        total_bl_verts,
        clamped_verts,
        prism_cells,
        transition_tet_cells,
        cell_metrics,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unit_cube_tet_mesh(nx: usize, ny: usize, nz: usize, dims: [f64; 3]) -> CellMesh<3> {
        let [lx, ly, lz] = dims;
        let mut cm = CellMesh::<3>::new();
        let vid = |ix: usize, iy: usize, iz: usize| -> u32 {
            ((iz * (ny + 1) + iy) * (nx + 1) + ix) as u32
        };
        for iz in 0..=nz {
            let z = lz * (iz as f64) / (nz as f64);
            for iy in 0..=ny {
                let y = ly * (iy as f64) / (ny as f64);
                for ix in 0..=nx {
                    let x = lx * (ix as f64) / (nx as f64);
                    cm.points.push([x, y, z]);
                }
            }
        }
        const TETS6: [[usize; 4]; 6] = [
            [0, 1, 2, 6],
            [0, 1, 6, 5],
            [0, 4, 5, 6],
            [0, 2, 3, 6],
            [0, 3, 7, 6],
            [0, 4, 6, 7],
        ];
        for iz in 0..nz {
            for iy in 0..ny {
                for ix in 0..nx {
                    let c8 = [
                        vid(ix, iy, iz),
                        vid(ix + 1, iy, iz),
                        vid(ix + 1, iy + 1, iz),
                        vid(ix, iy + 1, iz),
                        vid(ix, iy, iz + 1),
                        vid(ix + 1, iy, iz + 1),
                        vid(ix + 1, iy + 1, iz + 1),
                        vid(ix, iy + 1, iz + 1),
                    ];
                    for t in &TETS6 {
                        let tet = orient_tet(&cm.points, [c8[t[0]], c8[t[1]], c8[t[2]], c8[t[3]]]);
                        cm.push_cell(CellType::Tet, &tet, 1);
                    }
                    if iz == 0 {
                        cm.push_facet(&[c8[0], c8[2], c8[1]], 1);
                        cm.push_facet(&[c8[0], c8[3], c8[2]], 1);
                    }
                    if iz + 1 == nz {
                        cm.push_facet(&[c8[4], c8[5], c8[6]], 2);
                        cm.push_facet(&[c8[4], c8[6], c8[7]], 2);
                    }
                    if ix == 0 {
                        cm.push_facet(&[c8[0], c8[3], c8[7]], 3);
                        cm.push_facet(&[c8[0], c8[7], c8[4]], 3);
                    }
                    if ix + 1 == nx {
                        cm.push_facet(&[c8[1], c8[2], c8[6]], 4);
                        cm.push_facet(&[c8[1], c8[6], c8[5]], 4);
                    }
                    if iy == 0 {
                        cm.push_facet(&[c8[0], c8[1], c8[5]], 5);
                        cm.push_facet(&[c8[0], c8[5], c8[4]], 5);
                    }
                    if iy + 1 == ny {
                        cm.push_facet(&[c8[3], c8[2], c8[6]], 6);
                        cm.push_facet(&[c8[3], c8[6], c8[7]], 6);
                    }
                }
            }
        }
        cm
    }

    #[test]
    fn closed_shell_and_narrow_gap_clamping_produce_conformal_positive_prisms() {
        let mut cm = unit_cube_tet_mesh(10, 8, 2, [0.04, 0.03, 0.004]);
        let spec = BoundaryLayerSpec {
            facet_labels: [1, 2, 3, 4, 5, 6].into_iter().collect(),
            into_domains: [1].into_iter().collect(),
            n_layers: 3,
            // Request huge 1st layer (exceeding half-gap 0.002) -> forces medial clamping!
            first_layer: 0.001,
            growth_ratio: 1.5,
        };
        let rep = inflate_boundary_layers(&mut cm, &[spec]).unwrap();
        assert!(rep.prism_cells > 0);
        assert!(
            rep.bl_clamped_fraction > 0.0,
            "narrow gap must clamp stack height (got {})",
            rep.bl_clamped_fraction
        );
        cm.check().unwrap();
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        md.check().unwrap();
        let mds =
            crate::mesh::quality::mesh_metric_dihedral_stats(&cm, Some(&rep.cell_metrics)).unwrap();
        assert_eq!(mds.sliver_count, 0, "metric dihedrals: {mds:?}");

        // Also verify high-aspect-ratio (100:1) skin-depth prisms have 0 metric-space slivers
        // even when Euclidean prism dihedrals have extreme thickness asymmetry.
        let mut cm_hi = unit_cube_tet_mesh(6, 6, 6, [0.03, 0.03, 0.03]);
        let spec_hi = BoundaryLayerSpec {
            facet_labels: [1, 2, 3, 4, 5, 6].into_iter().collect(),
            into_domains: [1].into_iter().collect(),
            n_layers: 4,
            first_layer: 2e-5, // 250:1 aspect ratio relative to h = 0.005
            growth_ratio: 1.3,
        };
        let rep_hi = inflate_boundary_layers(&mut cm_hi, &[spec_hi]).unwrap();
        assert!(rep_hi.prism_cells > 0);
        cm_hi.check().unwrap();
        let prism_idx = cm_hi
            .types
            .iter()
            .position(|&t| t == CellType::Prism)
            .expect("prisms built");
        let p_met = rep_hi.cell_metrics[prism_idx];
        let ([s0, s1, s2], _) = crate::adapt::metric::sizes(&p_met);
        let max_s = s0.max(s1).max(s2);
        let min_s = s0.min(s1).min(s2);
        assert!(
            max_s / min_s >= 100.0,
            "expected >= 100:1 anisotropic prism aspect ratio, got {max_s}/{min_s}"
        );
        let mds_hi =
            crate::mesh::quality::mesh_metric_dihedral_stats(&cm_hi, Some(&rep_hi.cell_metrics))
                .unwrap();
        assert_eq!(mds_hi.sliver_count, 0, "metric dihedrals: {mds_hi:?}");
        assert!(mds_hi.min_deg >= 30.0, "metric dihedrals: {mds_hi:?}");
    }

    #[test]
    fn coplanar_partial_patch_splits_prism_to_3_tets_conformally() {
        // Relabel half of bottom face (x < 0.02) as label 10 (BL) and right half as label 11 (non-BL)
        let mut cm = unit_cube_tet_mesh(4, 2, 2, [0.04, 0.02, 0.02]);
        for f in 0..cm.n_facets() {
            if cm.facet_label[f] == 1 {
                let fv = cm.facet(f);
                let mx = fv.iter().map(|&v| cm.points[v as usize][0]).sum::<f64>() / 3.0;
                cm.facet_label[f] = if mx < 0.02 { 10 } else { 11 };
            }
        }
        let spec = BoundaryLayerSpec {
            facet_labels: [10].into_iter().collect(),
            into_domains: [1].into_iter().collect(),
            n_layers: 2,
            first_layer: 5e-4,
            growth_ratio: 1.2,
        };
        let rep = inflate_boundary_layers(&mut cm, &[spec]).unwrap();
        assert!(rep.transition_tet_cells > 0);
        cm.check().unwrap();
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        md.check().unwrap();
    }
}
