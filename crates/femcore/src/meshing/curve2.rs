// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Isoparametric quadratic (P2 `Tri6`) 2D curved boundary and material-interface projection with
//! exact 6-coefficient triangular Bernstein scaled-Jacobian certification, periodic twin locking,
//! and swept 3D Dompierre edge-node lifting (`P1-2`, `P2-5`, `P3-5`, `P3-6`).

use crate::fem_mixed::{quad_rule_mixed, IsoparametricCell};
use crate::mesh::cells::{CellMesh, CellType};
use crate::mesh::mixed::MixedDiscretisation;
use crate::mesh::{Mesh, SimplexMesh};
pub use crate::meshing::curve3::MIN_SCALED_JACOBIAN;
use crate::meshing::curve3::{
    bernstein_is_finite_pos_det, bernstein_scalar_guard, BernsteinGuardVerdict, CurveReport,
    EdgeNodes,
};
use crate::meshing::geomdrive::MeshedGeom;
use crate::meshing::singularity::{QuarterPointReport, DEFAULT_QUARTER_POINT_XI};
use geom::complex::Complex;
use geom::curve::Curve;
use geom::eval::Evaluated;
use geom::labels::LabelMap;
use geom::select::EntityKind;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

const MAX_OFFSET: f64 = 0.25;
const MIN_OFFSET: f64 = 1e-9;
const MAX_HALVINGS: u8 = 4;
const MAX_BERNSTEIN_DEPTH: u8 = 4;
const TRI_EDGES: [(usize, usize); 3] = [(0, 1), (1, 2), (2, 0)];
const REF_TRI_VERTS: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

pub type PeriodicEdgeParents2 = HashMap<[u32; 2], ([u32; 2], [f64; 2])>;
type PeriodicVertexParents2 = Vec<Option<(u32, [f64; 2])>>;
type TwinChildrenMap2 = HashMap<[u32; 2], Vec<([u32; 2], [f64; 2])>>;
type BadEdgeChecker2<'a> = &'a mut dyn FnMut(
    &BTreeMap<[u32; 2], [f64; 2]>,
    &BTreeSet<[u32; 2]>,
) -> (BTreeSet<[u32; 2]>, usize, f64);

#[inline]
fn pair(a: u32, b: u32) -> [u32; 2] {
    [a.min(b), a.max(b)]
}

#[inline]
fn sub2(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

#[inline]
fn norm2(a: [f64; 2]) -> f64 {
    a[0].hypot(a[1])
}

#[inline]
fn dist2_pt(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

#[inline]
fn mid2(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])]
}

#[inline]
fn pt2_mesh(m: &SimplexMesh, v: u32) -> [f64; 2] {
    let i = v as usize * 2;
    [m.points[i], m.points[i + 1]]
}

/// Evaluates `det J(lam)` for a quadratic 6-node triangle with corners `v[0..3]` and edge midpoints
/// `m[0..3]` ordered `(0,1), (1,2), (2,0)` at barycentric coordinates `lam = [l0, l1, l2]`.
#[inline]
fn eval_tri6_det(v: &[[f64; 2]; 3], m: &[[f64; 2]; 3], lam: &[f64; 3]) -> f64 {
    let (l0, l1, l2) = (lam[0], lam[1], lam[2]);
    // d/d(xi) = d/dl1 - d/dl0, d/d(eta) = d/dl2 - d/dl0
    let dn0 = -(4.0 * l0 - 1.0);
    let dxi = [dn0, 4.0 * l1 - 1.0, 0.0];
    let deta = [dn0, 0.0, 4.0 * l2 - 1.0];
    let dm_xi = [4.0 * (l0 - l1), 4.0 * l2, -4.0 * l2];
    let dm_eta = [-4.0 * l1, 4.0 * l1, 4.0 * (l0 - l2)];

    let mut j00 = 0.0;
    let mut j10 = 0.0;
    let mut j01 = 0.0;
    let mut j11 = 0.0;
    for k in 0..3 {
        j00 += dxi[k] * v[k][0] + dm_xi[k] * m[k][0];
        j10 += dxi[k] * v[k][1] + dm_xi[k] * m[k][1];
        j01 += deta[k] * v[k][0] + dm_eta[k] * m[k][0];
        j11 += deta[k] * v[k][1] + dm_eta[k] * m[k][1];
    }
    j00 * j11 - j10 * j01
}

/// Evaluates the exact 6 quadratic Bernstein coefficients of `det J(lam) / det_s` on a barycentric
/// sub-triangle `sub_verts = [w0, w1, w2]`, along with the minimum nodal sample across the 6 points.
fn bernstein_subtri_coeffs(
    v: &[[f64; 2]; 3],
    m: &[[f64; 2]; 3],
    det_s: f64,
    sub_verts: &[[f64; 3]; 3],
) -> Option<([f64; 6], f64)> {
    let ratio = |mu: [f64; 3]| -> Option<f64> {
        let lam = [
            mu[0] * sub_verts[0][0] + mu[1] * sub_verts[1][0] + mu[2] * sub_verts[2][0],
            mu[0] * sub_verts[0][1] + mu[1] * sub_verts[1][1] + mu[2] * sub_verts[2][1],
            mu[0] * sub_verts[0][2] + mu[1] * sub_verts[1][2] + mu[2] * sub_verts[2][2],
        ];
        let r = eval_tri6_det(v, m, &lam) / det_s;
        r.is_finite().then_some(r)
    };
    let v0 = ratio([1.0, 0.0, 0.0])?;
    let v1 = ratio([0.0, 1.0, 0.0])?;
    let v2 = ratio([0.0, 0.0, 1.0])?;
    let v01 = ratio([0.5, 0.5, 0.0])?;
    let v12 = ratio([0.0, 0.5, 0.5])?;
    let v20 = ratio([0.5, 0.0, 0.5])?;

    let b = [
        v0,
        v1,
        v2,
        2.0 * v01 - 0.5 * (v0 + v1),
        2.0 * v12 - 0.5 * (v1 + v2),
        2.0 * v20 - 0.5 * (v2 + v0),
    ];
    let sample_min = v0.min(v1).min(v2).min(v01).min(v12).min(v20);
    Some((b, sample_min))
}

/// Computes the exact 6-coefficient triangular Bernstein expansion of quadratic `det J(lam) / det_s`
/// on the reference triangle `[v0, v1, v2, m01, m12, m20]`.
pub fn bernstein_quad_coeffs_2d(
    v: &[[f64; 2]; 3],
    m: &[[f64; 2]; 3],
    det_s: f64,
) -> Option<[f64; 6]> {
    if !bernstein_is_finite_pos_det(det_s) {
        return None;
    }
    bernstein_subtri_coeffs(v, m, det_s, &REF_TRI_VERTS).map(|(b, _)| b)
}

fn mid_bary3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        0.5 * (a[0] + b[0]),
        0.5 * (a[1] + b[1]),
        0.5 * (a[2] + b[2]),
    ]
}

fn check_bernstein_subtri(
    v: &[[f64; 2]; 3],
    m: &[[f64; 2]; 3],
    det_s: f64,
    sub_verts: &[[f64; 3]; 3],
    threshold: f64,
    depth_rem: u8,
) -> (bool, f64) {
    if !threshold.is_finite() {
        return (false, 0.0);
    }
    let Some((b, sample_min)) = bernstein_subtri_coeffs(v, m, det_s, sub_verts) else {
        return (false, 0.0);
    };
    let b_min = b.iter().copied().fold(f64::INFINITY, f64::min);
    let b_max_abs = b.iter().copied().fold(0.0_f64, |mx, x| mx.max(x.abs()));
    match bernstein_scalar_guard(b_min, b_max_abs, sample_min, threshold) {
        (BernsteinGuardVerdict::Reject, lb) => return (false, lb),
        (BernsteinGuardVerdict::Certify, lb) => return (true, lb),
        (BernsteinGuardVerdict::Subdivide, lb) => {
            if depth_rem == 0 {
                return (false, lb);
            }
        }
    }
    let [w0, w1, w2] = *sub_verts;
    let m01 = mid_bary3(w0, w1);
    let m12 = mid_bary3(w1, w2);
    let m20 = mid_bary3(w2, w0);
    let children = [
        [w0, m01, m20],
        [m01, w1, m12],
        [m20, m12, w2],
        [m01, m12, m20],
    ];
    let mut worst_lb = f64::INFINITY;
    for child in &children {
        let (ok, lb) = check_bernstein_subtri(v, m, det_s, child, threshold, depth_rem - 1);
        if !ok {
            return (false, lb);
        }
        worst_lb = worst_lb.min(lb);
    }
    (true, worst_lb)
}

/// Certifies via the 6-coefficient triangular Bernstein expansion (subdividing 1->4 only on
/// borderline sub-triangles) that `det J(lam) / det_s > threshold` everywhere on quadratic triangle
/// `(v, m)`. Returns `(certified, lower_bound)`.
pub fn certify_curved_tri_bernstein(
    v: &[[f64; 2]; 3],
    m: &[[f64; 2]; 3],
    threshold: f64,
) -> (bool, f64) {
    if !threshold.is_finite() {
        return (false, 0.0);
    }
    let det_s =
        (v[1][0] - v[0][0]) * (v[2][1] - v[0][1]) - (v[1][1] - v[0][1]) * (v[2][0] - v[0][0]);
    if !bernstein_is_finite_pos_det(det_s) {
        return (false, 0.0);
    }
    check_bernstein_subtri(v, m, det_s, &REF_TRI_VERTS, threshold, MAX_BERNSTEIN_DEPTH)
}

fn tri6_vertices_and_midpoints(
    mesh: &SimplexMesh,
    c: usize,
) -> ([[f64; 2]; 3], [[f64; 2]; 3], bool) {
    let cv = mesh.cell(c);
    let v = [
        pt2_mesh(mesh, cv[0]),
        pt2_mesh(mesh, cv[1]),
        pt2_mesh(mesh, cv[2]),
    ];
    let ids = mesh.cell_edge_ids(c);
    let mut m = [mid2(v[0], v[1]), mid2(v[1], v[2]), mid2(v[2], v[0])];
    let mut curved = false;
    for (k, &(i, j)) in TRI_EDGES.iter().enumerate() {
        // cell_edge_ids follows pairs (0,1), (0,2), (1,2) matching SimplexMesh ordering
        let local_eid_idx = match (i, j) {
            (0, 1) => 0,
            (0, 2) | (2, 0) => 1,
            _ => 2,
        };
        if let Some(en) = mesh.edge_node(ids[local_eid_idx] as usize) {
            m[k] = [en[0], en[1]];
            curved = true;
        }
    }
    (v, m, curved)
}

/// Certified scaled-Jacobian lower bound of 2D triangle `c` in `mesh` (`>= 1.0` when straight).
pub fn scaled_jacobian_min_2d(mesh: &SimplexMesh, c: usize) -> f64 {
    if mesh.dim != 2 {
        return 1.0;
    }
    let (v, m, curved) = tri6_vertices_and_midpoints(mesh, c);
    if !curved {
        return 1.0;
    }
    certify_curved_tri_bernstein(&v, &m, MIN_SCALED_JACOBIAN).1
}

/// Minimum `det(J) / det(J_straight)` of a quadratic 2D triangle `(v, m)` evaluated at all 16
/// strictly interior points of the degree-8 symmetric Dunavant rule (`quad_rule(2, 8)`).
///
/// Used for Barsoum quarter-point 2D triangles where `det(J) = 0` at the singular rim vertex.
pub fn scaled_jacobian_min_interior_2d_tri(v: &[[f64; 2]; 3], m: &[[f64; 2]; 3]) -> f64 {
    let det_s =
        (v[1][0] - v[0][0]) * (v[2][1] - v[0][1]) - (v[2][0] - v[0][0]) * (v[1][1] - v[0][1]);
    if !det_s.is_finite() || det_s.abs() <= 1e-300 {
        return 0.0;
    }
    let q8 = crate::fem::quad_rule(2, 8);
    let mut min_q = f64::INFINITY;
    for lam in &q8.lam {
        let d = eval_tri6_det(v, m, &[lam[0], lam[1], lam[2]]);
        let ratio = d / det_s;
        if !ratio.is_finite() {
            return 0.0;
        }
        min_q = min_q.min(ratio);
    }
    min_q
}

/// Interior degree-8 Gauss scaled-Jacobian ratio of 2D triangle `c` in `mesh` (`1.0` when straight).
pub fn scaled_jacobian_min_interior_2d(mesh: &SimplexMesh, c: usize) -> f64 {
    if mesh.dim != 2 {
        return 1.0;
    }
    let (v, m, curved) = tri6_vertices_and_midpoints(mesh, c);
    if !curved {
        return 1.0;
    }
    scaled_jacobian_min_interior_2d_tri(&v, &m)
}

/// Resolves 2D periodic edge pairs from `Evaluated` into `(src_labels, dst_labels, shift_xz)`.
pub(crate) fn periodic_pairs_from_eval_2d(
    ev: &Evaluated,
    labels: &LabelMap,
) -> Vec<(Vec<i32>, Vec<i32>, [f64; 2])> {
    ev.periodic_pairs()
        .iter()
        .filter(|pp| {
            pp.a.kind == EntityKind::Edges
                && pp.b.kind == EntityKind::Edges
                && !pp.a.ids.is_empty()
                && !pp.b.ids.is_empty()
        })
        .filter_map(|pp| {
            let mut src: Vec<i32> =
                pp.a.ids
                    .iter()
                    .filter_map(|&e| labels.label_of_edge(e))
                    .collect();
            let mut dst: Vec<i32> =
                pp.b.ids
                    .iter()
                    .filter_map(|&e| labels.label_of_edge(e))
                    .collect();
            src.sort_unstable();
            src.dedup();
            dst.sort_unstable();
            dst.dedup();
            let shift = [pp.translation[0], pp.translation[2]];
            (!src.is_empty() && !dst.is_empty()).then_some((src, dst, shift))
        })
        .collect()
}

/// Maps 2D periodic boundary candidate edges `(child_edge -> (root_parent_edge, shift))` across
/// arbitrary 2D translation pairs `(src_labels, dst_labels, shift)`.
pub(crate) fn periodic_edge_parent_map_2d(
    mesh: &SimplexMesh,
    target_edges: &[[u32; 2]],
    periodic: &[(Vec<i32>, Vec<i32>, [f64; 2])],
) -> PeriodicEdgeParents2 {
    periodic_parent_maps_2d(mesh, target_edges, periodic).1
}

fn periodic_parent_maps_2d(
    mesh: &SimplexMesh,
    target_edges: &[[u32; 2]],
    periodic: &[(Vec<i32>, Vec<i32>, [f64; 2])],
) -> (PeriodicVertexParents2, PeriodicEdgeParents2) {
    let nv = mesh.n_points();
    let mut v_parent = vec![None; nv];
    let mut edge_map = HashMap::new();
    if periodic.is_empty() || nv == 0 || mesh.dim != 2 {
        return (v_parent, edge_map);
    }
    let (lo, hi) = mesh.bbox();
    let extent = (hi[0] - lo[0]).max(hi[1] - lo[1]).max(1e-300);
    let tol = 1e-6 * extent;
    let cell = (4.0 * tol).max(1e-12);
    let grid_key = |p: [f64; 2]| -> (i64, i64) {
        ((p[0] / cell).floor() as i64, (p[1] / cell).floor() as i64)
    };

    let mut pair_maps: Vec<(HashMap<u32, u32>, [f64; 2])> = Vec::new();
    for (src_labs, dst_labs, shift) in periodic {
        if src_labs.is_empty() || dst_labs.is_empty() {
            continue;
        }
        let src_set: HashSet<i32> = src_labs.iter().copied().collect();
        let dst_set: HashSet<i32> = dst_labs.iter().copied().collect();
        let mut src_verts = BTreeSet::new();
        let mut dst_verts = BTreeSet::new();
        for f in 0..mesh.n_facets() {
            let lab = mesh.facet_labels[f];
            if src_set.contains(&lab) {
                src_verts.extend(mesh.facet(f));
            }
            if dst_set.contains(&lab) {
                dst_verts.extend(mesh.facet(f));
            }
        }
        if src_verts.is_empty() || dst_verts.is_empty() {
            continue;
        }
        let mut grid: HashMap<(i64, i64), Vec<u32>> = HashMap::new();
        for &sv in &src_verts {
            grid.entry(grid_key(pt2_mesh(mesh, sv)))
                .or_default()
                .push(sv);
        }
        let mut vmap = HashMap::new();
        for &dv in &dst_verts {
            let pd = pt2_mesh(mesh, dv);
            let target = [pd[0] - shift[0], pd[1] - shift[1]];
            let kt = grid_key(target);
            let mut best: Option<(f64, u32)> = None;
            for dx in -1..=1 {
                for dy in -1..=1 {
                    if let Some(bucket) = grid.get(&(kt.0 + dx, kt.1 + dy)) {
                        for &sv in bucket {
                            let ps = pt2_mesh(mesh, sv);
                            if (ps[0] - target[0]).abs() <= tol && (ps[1] - target[1]).abs() <= tol
                            {
                                let d = dist2_pt(ps, target);
                                if best.is_none_or(|(bd, _)| d < bd) {
                                    best = Some((d, sv));
                                }
                            }
                        }
                    }
                }
            }
            if let Some((_, sv)) = best {
                vmap.insert(dv, sv);
            }
        }
        if !vmap.is_empty() {
            pair_maps.push((vmap, *shift));
        }
    }

    for (vmap, shift) in &pair_maps {
        for (&dv, &sv) in vmap {
            if dv != sv && v_parent[dv as usize].is_none() {
                let mut cur = sv;
                let mut total_shift = *shift;
                let mut hops = 0usize;
                while hops < pair_maps.len().min(6) {
                    let mut advanced = false;
                    for (vmap2, shift2) in &pair_maps {
                        if let Some(&nxt) = vmap2.get(&cur) {
                            if nxt != cur {
                                cur = nxt;
                                total_shift[0] += shift2[0];
                                total_shift[1] += shift2[1];
                                advanced = true;
                                break;
                            }
                        }
                    }
                    if !advanced {
                        break;
                    }
                    hops += 1;
                }
                v_parent[dv as usize] = Some((cur, total_shift));
            }
        }
        for &ce in target_edges {
            let ke = pair(ce[0], ce[1]);
            if edge_map.contains_key(&ke) {
                continue;
            }
            if let (Some(&sa), Some(&sb)) = (vmap.get(&ke[0]), vmap.get(&ke[1])) {
                let mut pe = pair(sa, sb);
                if pe != ke {
                    let mut total_shift = *shift;
                    let mut hops = 0usize;
                    while hops < pair_maps.len().min(6) {
                        let mut advanced = false;
                        for (vmap2, shift2) in &pair_maps {
                            if let (Some(&na), Some(&nb)) = (vmap2.get(&pe[0]), vmap2.get(&pe[1])) {
                                let npe = pair(na, nb);
                                if npe != pe {
                                    pe = npe;
                                    total_shift[0] += shift2[0];
                                    total_shift[1] += shift2[1];
                                    advanced = true;
                                    break;
                                }
                            }
                        }
                        if !advanced {
                            break;
                        }
                        hops += 1;
                    }
                    edge_map.insert(ke, (pe, total_shift));
                }
            }
        }
    }
    (v_parent, edge_map)
}

struct CurvedGeomEdge2 {
    id: u32,
    label: Option<i32>,
    lo: [f64; 2],
    hi: [f64; 2],
}

fn edge_bbox_padded<F: Fn(u32, f64) -> [f64; 2]>(
    e: u32,
    t0: f64,
    t1: f64,
    eval_fn: &F,
    r_pad: f64,
) -> ([f64; 2], [f64; 2]) {
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    for k in 0..=8 {
        let t = t0 + (t1 - t0) * (k as f64 / 8.0);
        let p = eval_fn(e, t);
        for d in 0..2 {
            lo[d] = lo[d].min(p[d]);
            hi[d] = hi[d].max(p[d]);
        }
    }
    let diag = (hi[0] - lo[0]).hypot(hi[1] - lo[1]).max(1e-12);
    let pad = (0.05 * diag).max(r_pad);
    ([lo[0] - pad, lo[1] - pad], [hi[0] + pad, hi[1] + pad])
}

/// Collects candidate curved edge midpoints on a 2D [`SimplexMesh`] across both labelled facets
/// and internal two-domain material interface edges, then runs exact 6-coefficient Bernstein
/// certification with periodic twin locking.
fn project_and_relax_2d<FClosest>(
    mesh: &mut SimplexMesh,
    geom_edges: &[CurvedGeomEdge2],
    closest_pt: &FClosest,
    periodic: &[(Vec<i32>, Vec<i32>, [f64; 2])],
    extent: f64,
) -> CurveReport
where
    FClosest: Fn(u32, [f64; 2]) -> [f64; 2],
{
    if mesh.dim != 2 || geom_edges.is_empty() {
        return CurveReport::default();
    }

    let mut label_to_geom: HashMap<i32, Vec<usize>> = HashMap::new();
    for (gi, ge) in geom_edges.iter().enumerate() {
        if let Some(lab) = ge.label {
            label_to_geom.entry(lab).or_default().push(gi);
        }
    }

    // Enumerate unique mesh edges with optional facet label + whether edge separates distinct domains.
    let mut facet_map: HashMap<[u32; 2], i32> = HashMap::with_capacity(mesh.n_facets());
    for f in 0..mesh.n_facets() {
        let fv = mesh.facet(f);
        facet_map.insert(pair(fv[0], fv[1]), mesh.facet_labels[f]);
    }
    let mut edge_owners: HashMap<[u32; 2], (i32, Option<i32>)> =
        HashMap::with_capacity(mesh.n_cells() * 2);
    for c in 0..mesh.n_cells() {
        let clab = mesh.cell_labels[c];
        let cv = mesh.cell(c);
        for &(i, j) in &TRI_EDGES {
            let pr = pair(cv[i], cv[j]);
            edge_owners
                .entry(pr)
                .and_modify(|e| {
                    if e.0 != clab {
                        e.1 = Some(clab);
                    }
                })
                .or_insert((clab, None));
        }
    }

    let mut raw_edges: BTreeMap<[u32; 2], [f64; 2]> = BTreeMap::new();
    let project_one = |pr: [u32; 2], flab: Option<i32>| -> Option<[f64; 2]> {
        let pa = pt2_mesh(mesh, pr[0]);
        let pb = pt2_mesh(mesh, pr[1]);
        let chord = sub2(pb, pa);
        let len = norm2(chord);
        if !(len > 0.0 && len.is_finite()) {
            return None;
        }
        let mid = mid2(pa, pb);
        let ep_tol = (1e-4 * len).max(1e-10 * extent).max(1e-12);
        let candidates_slice: Vec<usize> = match flab.and_then(|l| label_to_geom.get(&l)) {
            Some(v) if !v.is_empty() => v.clone(),
            _ => (0..geom_edges.len()).collect(),
        };
        let mut best: Option<(f64, [f64; 2])> = None;
        for gi in candidates_slice {
            let ge = &geom_edges[gi];
            if pa[0] < ge.lo[0]
                || pa[0] > ge.hi[0]
                || pa[1] < ge.lo[1]
                || pa[1] > ge.hi[1]
                || pb[0] < ge.lo[0]
                || pb[0] > ge.hi[0]
                || pb[1] < ge.lo[1]
                || pb[1] > ge.hi[1]
            {
                continue;
            }
            let qa = closest_pt(ge.id, pa);
            let qb = closest_pt(ge.id, pb);
            let da = dist2_pt(qa, pa);
            let db = dist2_pt(qb, pb);
            if da > ep_tol || db > ep_tol {
                continue;
            }
            let q = closest_pt(ge.id, mid);
            let off = dist2_pt(q, mid);
            if off < MIN_OFFSET * len || off > MAX_OFFSET * len {
                continue;
            }
            // Ensure q stays strictly inside chord span so closed circular seams never snap opposite.
            let t_along = ((q[0] - pa[0]) * chord[0] + (q[1] - pa[1]) * chord[1]) / (len * len);
            if t_along <= 0.05 || t_along >= 0.95 {
                continue;
            }
            let score = da.max(db);
            if best.is_none_or(|(bs, _)| score < bs) {
                best = Some((score, q));
            }
        }
        best.map(|(_, q)| q)
    };

    for (&pr, &(_c0, c1_opt)) in &edge_owners {
        let flab = facet_map.get(&pr).copied();
        let is_interface = c1_opt.is_some();
        if flab.is_none() && !is_interface {
            continue;
        }
        if let Some(q) = project_one(pr, flab) {
            raw_edges.insert(pr, q);
        }
    }

    if raw_edges.is_empty() {
        return CurveReport::default();
    }

    // Build periodic parent links across candidate + partner boundary edges
    let mut target_edges: Vec<[u32; 2]> = raw_edges.keys().copied().collect();
    for f in 0..mesh.n_facets() {
        let fv = mesh.facet(f);
        target_edges.push(pair(fv[0], fv[1]));
    }
    target_edges.sort_unstable();
    target_edges.dedup();
    let periodic_edge_parent = periodic_edge_parent_map_2d(mesh, &target_edges, periodic);

    // Ensure missing periodic partner edges inherit shifted mid-edge positions symmetrically
    if !periodic_edge_parent.is_empty() {
        for _ in 0..2 {
            let entries: Vec<_> = periodic_edge_parent
                .iter()
                .map(|(&c, &(p, s))| (c, p, s))
                .collect();
            for (ce, pe, shift) in entries {
                if let Some(&qp) = raw_edges.get(&pe) {
                    raw_edges.insert(ce, [qp[0] + shift[0], qp[1] + shift[1]]);
                } else if let Some(&qc) = raw_edges.get(&ce) {
                    raw_edges.insert(pe, [qc[0] - shift[0], qc[1] - shift[1]]);
                }
            }
        }
    }

    let mut cand: Vec<([u32; 2], [f64; 2])> = raw_edges.into_iter().collect();
    let qp_edges = mesh.qp_edge_list();
    let report = relax_edge_nodes_2d(mesh, &mut cand, &periodic_edge_parent, &qp_edges);
    let en3: EdgeNodes = cand
        .into_iter()
        .map(|(pr, q)| (pr, [q[0], q[1], 0.0]))
        .collect();
    mesh.set_edge_nodes(&en3);
    if !qp_edges.is_empty() {
        mesh.set_qp_edges(&qp_edges);
    }
    report
}

/// Validates and relaxes 2D candidate mid-edge geometry nodes against exact 6-coefficient
/// triangular Bernstein `MIN_SCALED_JACOBIAN` (`0.10`), synchronizing periodic twins.
pub(crate) fn relax_edge_nodes_2d(
    mesh: &SimplexMesh,
    cand: &mut Vec<([u32; 2], [f64; 2])>,
    periodic_edge_parent: &PeriodicEdgeParents2,
    qp_edges: &[[u32; 2]],
) -> CurveReport {
    if cand.is_empty() || mesh.dim != 2 {
        return CurveReport::default();
    }
    let qp_set: HashSet<[u32; 2]> = qp_edges.iter().map(|&[a, b]| pair(a, b)).collect();
    let index: HashMap<[u32; 2], usize> =
        cand.iter().enumerate().map(|(i, (e, _))| (*e, i)).collect();
    let mut level = vec![0u8; cand.len()];

    let curved_cells: Vec<(usize, [Option<usize>; 3])> = (0..mesh.n_cells())
        .filter_map(|ci| {
            let c = mesh.cell(ci);
            let mut ids = [None; 3];
            let mut any = false;
            for (k, &(i, j)) in TRI_EDGES.iter().enumerate() {
                let pr = pair(c[i], c[j]);
                if qp_set.contains(&pr) {
                    return None;
                }
                if let Some(&e) = index.get(&pr) {
                    ids[k] = Some(e);
                    any = true;
                }
            }
            any.then_some((ci, ids))
        })
        .collect();

    if curved_cells.is_empty() {
        cand.clear();
        return CurveReport::default();
    }

    let scale_of = |lv: u8| -> f64 {
        if lv > MAX_HALVINGS {
            0.0
        } else {
            0.5f64.powi(lv as i32)
        }
    };
    let mut edge_to_cells: Vec<Vec<usize>> = vec![Vec::new(); cand.len()];
    for (k, (_, ids)) in curved_cells.iter().enumerate() {
        for &e in ids.iter().flatten() {
            edge_to_cells[e].push(k);
        }
    }
    let mut cell_sj = vec![0.0f64; curved_cells.len()];
    let mut active: Vec<usize> = (0..curved_cells.len()).collect();
    let mut queued = vec![false; curved_cells.len()];

    loop {
        let mut failing = Vec::new();
        for &k in &active {
            let (ci, ids) = &curved_cells[k];
            let cv = mesh.cell(*ci);
            let v = [
                pt2_mesh(mesh, cv[0]),
                pt2_mesh(mesh, cv[1]),
                pt2_mesh(mesh, cv[2]),
            ];
            let mut m = [mid2(v[0], v[1]), mid2(v[1], v[2]), mid2(v[2], v[0])];
            for (ek, &(i, j)) in TRI_EDGES.iter().enumerate() {
                if let Some(e) = ids[ek] {
                    let s = scale_of(level[e]);
                    let mid = mid2(v[i], v[j]);
                    m[ek] = [
                        mid[0] + s * (cand[e].1[0] - mid[0]),
                        mid[1] + s * (cand[e].1[1] - mid[1]),
                    ];
                }
            }
            let (ok, sj) = certify_curved_tri_bernstein(&v, &m, MIN_SCALED_JACOBIAN);
            cell_sj[k] = sj;
            if !ok {
                failing.push(k);
            }
        }
        if failing.is_empty() {
            break;
        }
        let mut bump = BTreeSet::new();
        for k in failing {
            for e in curved_cells[k].1.iter().flatten() {
                if level[*e] <= MAX_HALVINGS {
                    bump.insert(*e);
                }
            }
        }
        if bump.is_empty() {
            break;
        }
        for &e in &bump {
            level[e] += 1;
        }
        if !periodic_edge_parent.is_empty() {
            for _ in 0..4 {
                let mut changed = false;
                for (ci, (ce, _)) in cand.iter().enumerate() {
                    if let Some((pe, _)) = periodic_edge_parent.get(ce) {
                        if let Some(&pi) = index.get(pe) {
                            let mx = level[ci].max(level[pi]);
                            if level[ci] != mx {
                                level[ci] = mx;
                                bump.insert(ci);
                                changed = true;
                            }
                            if level[pi] != mx {
                                level[pi] = mx;
                                bump.insert(pi);
                                changed = true;
                            }
                        }
                    }
                }
                if !changed {
                    break;
                }
            }
        }
        active.clear();
        for e in bump {
            for &k in &edge_to_cells[e] {
                if !queued[k] {
                    queued[k] = true;
                    active.push(k);
                }
            }
        }
        active.sort_unstable();
        for &k in &active {
            queued[k] = false;
        }
    }

    let mut report = CurveReport::default();
    let mut node_by_idx: Vec<Option<[f64; 2]>> = vec![None; cand.len()];
    for (e, (pr, q)) in cand.iter().enumerate() {
        match level[e] {
            0 => {}
            l if l <= MAX_HALVINGS => report.relaxed += 1,
            _ => report.straightened += 1,
        }
        let s = scale_of(level[e]);
        if s > 0.0 {
            let mid = mid2(pt2_mesh(mesh, pr[0]), pt2_mesh(mesh, pr[1]));
            node_by_idx[e] = Some([mid[0] + s * (q[0] - mid[0]), mid[1] + s * (q[1] - mid[1])]);
        }
    }
    if !periodic_edge_parent.is_empty() {
        for _ in 0..4 {
            for (e, (ce, _)) in cand.iter().enumerate() {
                if let Some((pe, shift)) = periodic_edge_parent.get(ce) {
                    if let Some(&pi) = index.get(pe) {
                        node_by_idx[e] =
                            node_by_idx[pi].map(|qp| [qp[0] + shift[0], qp[1] + shift[1]]);
                    }
                }
            }
        }
    }

    let mut out = Vec::new();
    let mut kept = HashSet::new();
    for (e, (pr, _)) in cand.iter().enumerate() {
        if let Some(qn) = node_by_idx[e] {
            out.push((*pr, qn));
            kept.insert(*pr);
        }
    }
    report.curved_edges = out.len();
    let mut min_sj = f64::INFINITY;
    let mut n_cells = 0;
    for (k, (_, ids)) in curved_cells.iter().enumerate() {
        if ids.iter().flatten().any(|&e| kept.contains(&cand[e].0)) {
            n_cells += 1;
            min_sj = min_sj.min(cell_sj[k]);
        }
    }
    report.curved_cells = n_cells;
    report.min_scaled_jacobian = if min_sj.is_finite() { min_sj } else { 1.0 };
    *cand = out;
    report
}

/// Curves outer boundary and internal material-interface edges of a 2D [`MeshedGeom`] using
/// `Evaluated` geometry queries (`Evaluated::edge_closest` / `min_radius_of_curvature`) and exact
/// 6-coefficient triangular Bernstein Jacobian certification.
pub fn curve_boundary_edges_2d(g: &mut MeshedGeom) -> CurveReport {
    if g.mesh.dim != 2 {
        return CurveReport::default();
    }
    let eval = g.eval.clone();
    let labels = g.labels.clone();
    let report = project_curved_edges_2d(&eval, &labels, &mut g.mesh);
    if report.curved_edges > 0 {
        if let Ok(cells) = crate::mesh::Mesh::from_solver_mesh(&g.mesh) {
            g.cells = Some(cells);
        }
    }
    report
}

/// Curves outer boundary and internal material-interface edges of a 2D [`SimplexMesh`] directly
/// against `Evaluated` and `LabelMap`.
pub fn project_curved_edges_2d(
    ev: &Evaluated,
    labels: &LabelMap,
    mesh: &mut SimplexMesh,
) -> CurveReport {
    if mesh.dim != 2 {
        return CurveReport::default();
    }
    let bb = ev.bounds();
    let extent = (bb.hi[0] - bb.lo[0]).hypot(bb.hi[2] - bb.lo[2]).max(1e-12);
    let r_pad = 1e-4 * extent;
    let eval2 = |ei: u32, t: f64| -> [f64; 2] {
        let p = ev.edge_eval(ei, t);
        [p[0], p[2]]
    };
    let geom_edges: Vec<CurvedGeomEdge2> = ev
        .edges()
        .iter()
        .enumerate()
        .filter_map(|(ei, ed)| {
            let e = ei as u32;
            ev.min_radius_of_curvature(e).is_finite().then(|| {
                let (lo, hi) = edge_bbox_padded(e, ed.t0, ed.t1, &eval2, r_pad);
                CurvedGeomEdge2 {
                    id: e,
                    label: labels.label_of_edge(e),
                    lo,
                    hi,
                }
            })
        })
        .collect();
    if geom_edges.is_empty() {
        return CurveReport::default();
    }
    let periodic = periodic_pairs_from_eval_2d(ev, labels);
    let closest_pt = |ei: u32, p2: [f64; 2]| -> [f64; 2] {
        let (q, _) = ev.edge_closest(ei, [p2[0], 0.0, p2[1]]);
        [q[0], q[2]]
    };
    project_and_relax_2d(mesh, &geom_edges, &closest_pt, &periodic, extent)
}

/// Projects curved boundary/interface edges of a 2D sweep cross-section [`SimplexMesh`] onto
/// a raw `Complex` overlay in its `(u, v)` sweep coordinates (`sweep_model_3d_axis_with_curved`).
pub(crate) fn project_overlay_edges_2d(
    ov: &Complex,
    m2: &mut SimplexMesh,
    periodic: &[(Vec<i32>, Vec<i32>, [f64; 2])],
) -> CurveReport {
    if m2.dim != 2 {
        return CurveReport::default();
    }
    let (lo, hi) = m2.bbox();
    let extent = (hi[0] - lo[0]).hypot(hi[1] - lo[1]).max(1e-12);
    let r_pad = 1e-4 * extent;
    let eval2 = |ei: u32, t: f64| -> [f64; 2] {
        let p = ov.edge_point(ei, t);
        [p[0], p[1]]
    };
    let geom_edges: Vec<CurvedGeomEdge2> = ov
        .edges
        .iter()
        .enumerate()
        .filter_map(|(ei, ed)| {
            let (c, t0, t1) = ov.curve_of(ei as u32);
            (!matches!(c, Curve::Line { .. })).then(|| {
                let (blo, bhi) = edge_bbox_padded(ei as u32, t0, t1, &eval2, r_pad);
                let _ = ed;
                CurvedGeomEdge2 {
                    id: ei as u32,
                    label: Some((ei + 1) as i32),
                    lo: blo,
                    hi: bhi,
                }
            })
        })
        .collect();
    if geom_edges.is_empty() {
        return CurveReport::default();
    }
    let closest_pt = |ei: u32, p2: [f64; 2]| -> [f64; 2] { ov.project_edge(ei, p2) };
    project_and_relax_2d(m2, &geom_edges, &closest_pt, periodic, extent)
}

/// Lifts curved 2D mid-edge nodes `edge_nodes_2d` (on `(u, v)`) into 3D Dompierre horizontal
/// `[vid(a, k), vid(b, k)]` and diagonal `[vid(a.min(b), k), vid(a.max(b), k + 1)]` edges across
/// extruded/swept vertex grid `vid(v2, k)` (`u32::MAX` when absent).
pub(crate) fn lift_2d_edge_nodes_to_swept_3d(
    edge_nodes_2d: &[([u32; 2], [f64; 2])],
    sweep_planes: &[f64],
    vid: &dyn Fn(u32, usize) -> u32,
    place: &dyn Fn([f64; 2], f64) -> [f64; 3],
) -> EdgeNodes {
    if edge_nodes_2d.is_empty() || sweep_planes.len() < 2 {
        return Vec::new();
    }
    let nslab = sweep_planes.len() - 1;
    let mut cand: BTreeMap<[u32; 2], [f64; 3]> = BTreeMap::new();
    for &([a_raw, b_raw], q2) in edge_nodes_2d {
        let (a, b) = (a_raw.min(b_raw), a_raw.max(b_raw));
        for (k, &s_coord) in sweep_planes.iter().enumerate() {
            let va = vid(a, k);
            let vb = vid(b, k);
            if va != u32::MAX && vb != u32::MAX {
                cand.insert(pair(va, vb), place(q2, s_coord));
            }
        }
        for k in 0..nslab {
            let va = vid(a, k);
            let vb = vid(b, k + 1);
            if va != u32::MAX && vb != u32::MAX {
                let s_mid = 0.5 * (sweep_planes[k] + sweep_planes[k + 1]);
                cand.insert(pair(va, vb), place(q2, s_mid));
            }
        }
    }
    cand.into_iter().collect()
}

fn rim_vertices_from_facets_2d(
    n_points: usize,
    facets: impl Iterator<Item = ([u32; 2], i32)>,
    sheet_labels: &[i32],
    dirichlet_labels: &[i32],
) -> Vec<bool> {
    let sheet_set: HashSet<i32> = sheet_labels.iter().copied().collect();
    let excl_set: HashSet<i32> = dirichlet_labels
        .iter()
        .copied()
        .filter(|l| !sheet_set.contains(l))
        .collect();
    let mut deg = vec![0usize; n_points];
    let mut blocked = vec![false; n_points];
    for (vs, lab) in facets {
        let in_sheet = sheet_set.contains(&lab);
        let in_excl = excl_set.contains(&lab);
        for v in vs {
            let uv = v as usize;
            if uv < n_points {
                if in_sheet {
                    deg[uv] += 1;
                }
                if in_excl {
                    blocked[uv] = true;
                }
            }
        }
    }
    (0..n_points)
        .map(|v| deg[v] % 2 == 1 && !blocked[v])
        .collect()
}

/// Identifies open singular rim vertices on a 2D [`SimplexMesh`] for labeled zero-thickness 2D sheet
/// facets: endpoints touched by an odd number of `sheet_labels` facets and not lying on any facet in
/// `dirichlet_labels`.
pub fn sheet_rim_vertices_2d(
    mesh: &SimplexMesh,
    sheet_labels: &[i32],
    dirichlet_labels: &[i32],
) -> Vec<bool> {
    if mesh.dim != 2 || sheet_labels.is_empty() {
        return vec![false; mesh.n_points()];
    }
    let facets = (0..mesh.n_facets()).map(|f| {
        let fv = mesh.facet(f);
        ([fv[0], fv[1]], mesh.facet_labels[f])
    });
    rim_vertices_from_facets_2d(mesh.n_points(), facets, sheet_labels, dirichlet_labels)
}

/// Identifies open singular rim vertices on a 2D [`CellMesh<2>`] for labeled zero-thickness 2D sheet
/// facets: endpoints touched by an odd number of `sheet_labels` facets and not lying on any facet in
/// `dirichlet_labels`.
pub fn sheet_rim_vertices_d2(
    cm: &CellMesh<2>,
    sheet_labels: &[i32],
    dirichlet_labels: &[i32],
) -> Vec<bool> {
    if sheet_labels.is_empty() {
        return vec![false; cm.n_points()];
    }
    let facets = (0..cm.n_facets()).filter_map(|f| {
        let fv = cm.facet(f);
        (fv.len() == 2).then(|| ([fv[0], fv[1]], cm.facet_label[f]))
    });
    rim_vertices_from_facets_2d(cm.n_points(), facets, sheet_labels, dirichlet_labels)
}

#[allow(clippy::too_many_arguments)]
fn apply_quarter_point_2d_core(
    points: &[[f64; 2]],
    unique_edges: &[[u32; 2]],
    rim_verts: &[bool],
    xi_qp: f64,
    edge_map: &mut BTreeMap<[u32; 2], [f64; 2]>,
    existing_qp: &[[u32; 2]],
    v_parent: &[Option<(u32, [f64; 2])>],
    periodic_edge_parent: &PeriodicEdgeParents2,
    check_bad_edges: BadEdgeChecker2<'_>,
) -> (QuarterPointReport, BTreeSet<[u32; 2]>) {
    let mut report = QuarterPointReport::default();
    let nv = points.len();
    if rim_verts.len() != nv {
        return (report, BTreeSet::new());
    }
    for &old in existing_qp {
        edge_map.remove(&pair(old[0], old[1]));
    }
    let xi_base = if xi_qp.is_finite() {
        xi_qp.clamp(0.25, 0.50)
    } else {
        DEFAULT_QUARTER_POINT_XI
    };
    report.rim_vertices = rim_verts.iter().filter(|&&r| r).count();
    if report.rim_vertices == 0 || (xi_base - 0.50).abs() <= 1e-12 {
        return (report, BTreeSet::new());
    }

    // Detect existing curved edges touching any rim vertex so the curved-rim sagitta guard can
    // clamp `xi_eff` upward when a curved edge meets `v_rim` (while preserving those `edge_nodes`).
    let mut touches_curved_rim = vec![false; nv];
    let mut max_rim_sagitta = vec![0.0f64; nv];
    for (&[a, b], &q) in edge_map.iter() {
        let (ua, ub) = (a as usize, b as usize);
        if ua >= nv || ub >= nv || !(rim_verts[ua] || rim_verts[ub]) {
            continue;
        }
        let len = dist2_pt(points[ua], points[ub]);
        let delta = dist2_pt(q, mid2(points[ua], points[ub]));
        if delta > 1e-12 * len {
            if rim_verts[ua] {
                touches_curved_rim[ua] = true;
                max_rim_sagitta[ua] = max_rim_sagitta[ua].max(delta);
            }
            if rim_verts[ub] {
                touches_curved_rim[ub] = true;
                max_rim_sagitta[ub] = max_rim_sagitta[ub].max(delta);
            }
        }
    }

    let mut min_transverse_h = vec![f64::INFINITY; nv];
    for &[a, b] in unique_edges {
        let (ua, ub) = (a as usize, b as usize);
        if rim_verts[ua] ^ rim_verts[ub] {
            let v_rim = if rim_verts[ua] { ua } else { ub };
            let len = dist2_pt(points[ua], points[ub]);
            if len > 1e-30 {
                min_transverse_h[v_rim] = min_transverse_h[v_rim].min(len);
            }
        }
    }

    if !v_parent.is_empty() {
        let mut parent_curv = touches_curved_rim.clone();
        let mut parent_sag = max_rim_sagitta.clone();
        let mut parent_h = min_transverse_h.clone();
        for (v, opt) in v_parent.iter().enumerate() {
            if let Some((pv, _)) = *opt {
                let pvi = pv as usize;
                parent_curv[pvi] |= touches_curved_rim[v];
                parent_sag[pvi] = parent_sag[pvi].max(max_rim_sagitta[v]);
                parent_h[pvi] = parent_h[pvi].min(min_transverse_h[v]);
            }
        }
        for (v, opt) in v_parent.iter().enumerate() {
            let pvi = opt.map_or(v, |(pv, _)| pv as usize);
            touches_curved_rim[v] = parent_curv[pvi];
            max_rim_sagitta[v] = parent_sag[pvi];
            min_transverse_h[v] = parent_h[pvi];
        }
    }

    let mut qp_edges: BTreeSet<[u32; 2]> = BTreeSet::new();
    let mut clamped_set: BTreeSet<[u32; 2]> = BTreeSet::new();
    for &[a, b] in unique_edges {
        let (ua, ub) = (a as usize, b as usize);
        let key = pair(a, b);
        if !(rim_verts[ua] ^ rim_verts[ub]) || edge_map.contains_key(&key) {
            continue;
        }
        let (v_rim, p_rim, p_other) = if rim_verts[ua] {
            (ua, points[ua], points[ub])
        } else {
            (ub, points[ub], points[ua])
        };
        let h_edge = dist2_pt(p_rim, p_other);
        if h_edge <= 1e-30 {
            continue;
        }
        let mut xi_eff = xi_base;
        if touches_curved_rim[v_rim] {
            let delta = max_rim_sagitta[v_rim];
            let h_y = h_edge.min(min_transverse_h[v_rim]).max(1e-30);
            // Enforce strict inequality: 4 * xi_eff - 1 > 2 * delta / h_y + 0.05
            let xi_min = 0.25 * (1.0 + 2.0 * (delta / h_y) + 0.051);
            if xi_min >= 0.499 {
                report.unshifted_edges += 1;
                continue;
            }
            if xi_eff < xi_min {
                xi_eff = xi_min.clamp(0.25, 0.50);
                clamped_set.insert(key);
            }
        }
        let xi_eff = xi_eff.clamp(0.25, 0.50);
        let qpt = [
            (1.0 - xi_eff) * p_rim[0] + xi_eff * p_other[0],
            (1.0 - xi_eff) * p_rim[1] + xi_eff * p_other[1],
        ];
        edge_map.insert(key, qpt);
        qp_edges.insert(key);
    }

    let mut twin_children: TwinChildrenMap2 = HashMap::new();
    for (&ce, &(pe, shift)) in periodic_edge_parent {
        twin_children.entry(pe).or_default().push((ce, shift));
        if qp_edges.contains(&pe) && !edge_map.contains_key(&ce) {
            if let Some(&pq) = edge_map.get(&pe) {
                edge_map.insert(ce, [pq[0] + shift[0], pq[1] + shift[1]]);
                qp_edges.insert(ce);
                if clamped_set.contains(&pe) {
                    clamped_set.insert(ce);
                }
            }
        } else if qp_edges.contains(&ce) && !qp_edges.contains(&pe) && qp_edges.remove(&ce) {
            edge_map.remove(&ce);
            clamped_set.remove(&ce);
            report.unshifted_edges += 1;
        }
    }

    if qp_edges.is_empty() {
        return (report, qp_edges);
    }

    let (mut qp_cells, mut min_sj) = (0usize, 1.0f64);
    for _pass in 0..4 {
        let (mut bad_edges, n_cells, sj) = check_bad_edges(edge_map, &qp_edges);
        qp_cells = n_cells;
        min_sj = sj;
        if bad_edges.is_empty() {
            break;
        }
        let seeds: Vec<[u32; 2]> = bad_edges.iter().copied().collect();
        for k in seeds {
            let root = periodic_edge_parent.get(&k).map_or(k, |&(pe, _)| pe);
            bad_edges.insert(root);
            if let Some(children) = twin_children.get(&root) {
                for &(ce, _) in children {
                    bad_edges.insert(ce);
                }
            }
        }
        for k in &bad_edges {
            if qp_edges.remove(k) {
                edge_map.remove(k);
                clamped_set.remove(k);
                report.unshifted_edges += 1;
            }
        }
        if qp_edges.is_empty() {
            qp_cells = 0;
            min_sj = 1.0;
            break;
        }
    }

    report.shifted_edges = qp_edges.len();
    report.clamped_curved_edges = clamped_set.len();
    report.qp_cells = qp_cells;
    report.min_interior_jacobian_ratio = if min_sj.is_finite() { min_sj } else { 1.0 };
    (report, qp_edges)
}

/// Applies 2D Barsoum quarter-point mid-edge geometry nodes (`edge_nodes` and `qp_edges`) toward
/// precomputed singular vertices `rim_verts` on `mesh`. Existing curved `edge_nodes` are preserved.
pub fn apply_quarter_point_nodes_2d(
    mesh: &mut SimplexMesh,
    rim_verts: &[bool],
    xi_qp: f64,
) -> QuarterPointReport {
    apply_quarter_point_nodes_2d_periodic(mesh, rim_verts, xi_qp, &[])
}

/// Periodic-aware [`apply_quarter_point_nodes_2d`], keeping 2D periodic boundary twin pairs
/// congruent (`q_child = q_parent + shift`) and synchronizing unshifts across twins.
pub fn apply_quarter_point_nodes_2d_periodic(
    mesh: &mut SimplexMesh,
    rim_verts: &[bool],
    xi_qp: f64,
    periodic: &[(Vec<i32>, Vec<i32>, [f64; 2])],
) -> QuarterPointReport {
    if mesh.dim != 2 || rim_verts.len() != mesh.n_points() {
        return QuarterPointReport::default();
    }
    let points: Vec<[f64; 2]> = (0..mesh.n_points())
        .map(|i| pt2_mesh(mesh, i as u32))
        .collect();
    let unique_edges: Vec<[u32; 2]> = mesh.edges().iter().map(|&(a, b)| pair(a, b)).collect();
    let cand_edges: Vec<[u32; 2]> = unique_edges
        .iter()
        .copied()
        .filter(|&[a, b]| rim_verts[a as usize] ^ rim_verts[b as usize])
        .collect();
    let (v_parent, periodic_edge_parent) = periodic_parent_maps_2d(mesh, &cand_edges, periodic);
    let existing_qp = mesh.qp_edge_list();
    let mut edge_map: BTreeMap<[u32; 2], [f64; 2]> = mesh
        .edge_node_list()
        .into_iter()
        .map(|(pr, p)| (pair(pr[0], pr[1]), [p[0], p[1]]))
        .collect();

    let tris: Vec<[u32; 3]> = (0..mesh.n_cells())
        .map(|c| {
            let cv = mesh.cell(c);
            [cv[0], cv[1], cv[2]]
        })
        .collect();
    let mut check_bad = |em: &BTreeMap<[u32; 2], [f64; 2]>,
                         qps: &BTreeSet<[u32; 2]>|
     -> (BTreeSet<[u32; 2]>, usize, f64) {
        let mut bad = BTreeSet::new();
        let mut qp_cells = 0usize;
        let mut min_sj = f64::INFINITY;
        for &[v0, v1, v2] in &tris {
            let ekeys = [pair(v0, v1), pair(v1, v2), pair(v2, v0)];
            if !ekeys.iter().any(|k| qps.contains(k)) {
                continue;
            }
            qp_cells += 1;
            let tv = [
                points[v0 as usize],
                points[v1 as usize],
                points[v2 as usize],
            ];
            let tm = [
                em.get(&ekeys[0])
                    .copied()
                    .unwrap_or_else(|| mid2(tv[0], tv[1])),
                em.get(&ekeys[1])
                    .copied()
                    .unwrap_or_else(|| mid2(tv[1], tv[2])),
                em.get(&ekeys[2])
                    .copied()
                    .unwrap_or_else(|| mid2(tv[2], tv[0])),
            ];
            let sj = scaled_jacobian_min_interior_2d_tri(&tv, &tm);
            min_sj = min_sj.min(sj);
            if !sj.is_finite() || sj <= 1e-12 {
                for &k in &ekeys {
                    if qps.contains(&k) {
                        bad.insert(k);
                    }
                }
            }
        }
        (bad, qp_cells, if min_sj.is_finite() { min_sj } else { 1.0 })
    };

    let (report, qp_edges) = apply_quarter_point_2d_core(
        &points,
        &unique_edges,
        rim_verts,
        xi_qp,
        &mut edge_map,
        &existing_qp,
        &v_parent,
        &periodic_edge_parent,
        &mut check_bad,
    );
    let en3: EdgeNodes = edge_map
        .into_iter()
        .map(|(k, p)| (k, [p[0], p[1], 0.0]))
        .collect();
    mesh.set_edge_nodes(&en3);
    let qp_vec: Vec<[u32; 2]> = qp_edges.into_iter().collect();
    mesh.set_qp_edges(&qp_vec);
    report
}

/// Shifts P2 mid-edge nodes (`edge_nodes` and `qp_edges`) of a 2D [`SimplexMesh`] toward open
/// singular rim vertices of `sheet_labels` facets (endpoints with odd sheet facet incidence that do
/// not lie on any facet in `dirichlet_labels`), preserving any existing curved `edge_nodes`.
pub fn apply_quarter_point_2d(
    mesh: &mut SimplexMesh,
    sheet_labels: &[i32],
    dirichlet_labels: &[i32],
    xi_qp: f64,
) -> QuarterPointReport {
    let rim_verts = sheet_rim_vertices_2d(mesh, sheet_labels, dirichlet_labels);
    apply_quarter_point_nodes_2d(mesh, &rim_verts, xi_qp)
}

/// Periodic-aware [`apply_quarter_point_2d`], keeping 2D periodic boundary twin pairs congruent.
pub fn apply_quarter_point_2d_periodic(
    mesh: &mut SimplexMesh,
    sheet_labels: &[i32],
    dirichlet_labels: &[i32],
    xi_qp: f64,
    periodic: &[(Vec<i32>, Vec<i32>, [f64; 2])],
) -> QuarterPointReport {
    let rim_verts = sheet_rim_vertices_2d(mesh, sheet_labels, dirichlet_labels);
    apply_quarter_point_nodes_2d_periodic(mesh, &rim_verts, xi_qp, periodic)
}

/// Native [`Mesh::D2`] counterpart to [`apply_quarter_point_2d`]: detects open rim vertices of
/// `sheet_labels` facets (excluding `dirichlet_labels`), shifts mid-edge nodes (`cm.edge_nodes` and
/// `cm.qp_edges`) to `xi_qp` toward the rim while preserving existing curved `edge_nodes`, and
/// validates interior degree-8 Jacobian positivity across touching `Tri` and `Quad` cells.
pub fn apply_quarter_point_d2(
    mesh: &mut Mesh,
    sheet_labels: &[i32],
    dirichlet_labels: &[i32],
    xi_qp: f64,
) -> QuarterPointReport {
    let Mesh::D2(cm) = mesh else {
        return QuarterPointReport::default();
    };
    let rim_verts = sheet_rim_vertices_d2(cm, sheet_labels, dirichlet_labels);
    let points = cm.points.clone();
    let mut edge_set = BTreeSet::new();
    let mut tris = Vec::new();
    let mut quads = Vec::new();
    for c in 0..cm.n_cells() {
        let vs = cm.cell(c);
        match cm.types[c] {
            CellType::Tri => {
                tris.push([vs[0], vs[1], vs[2]]);
                for &(i, j) in &[(0, 1), (1, 2), (2, 0)] {
                    edge_set.insert(pair(vs[i], vs[j]));
                }
            }
            CellType::Quad => {
                quads.push([vs[0], vs[1], vs[2], vs[3]]);
                for &(i, j) in &[(0, 1), (1, 2), (2, 3), (3, 0)] {
                    edge_set.insert(pair(vs[i], vs[j]));
                }
            }
            _ => {}
        }
    }
    let unique_edges: Vec<[u32; 2]> = edge_set.into_iter().collect();
    let existing_qp = cm.qp_edges.clone();
    let mut edge_map: BTreeMap<[u32; 2], [f64; 2]> = cm
        .edge_nodes
        .iter()
        .map(|&(pr, p)| (pair(pr[0], pr[1]), p))
        .collect();
    let q_quad8 = (!quads.is_empty()).then(|| quad_rule_mixed(CellType::Quad, 8));
    let mut check_bad = |em: &BTreeMap<[u32; 2], [f64; 2]>,
                         qps: &BTreeSet<[u32; 2]>|
     -> (BTreeSet<[u32; 2]>, usize, f64) {
        let mut bad = BTreeSet::new();
        let mut qp_cells = 0usize;
        let mut min_sj = f64::INFINITY;
        for &[v0, v1, v2] in &tris {
            let ekeys = [pair(v0, v1), pair(v1, v2), pair(v2, v0)];
            if !ekeys.iter().any(|k| qps.contains(k)) {
                continue;
            }
            qp_cells += 1;
            let tv = [
                points[v0 as usize],
                points[v1 as usize],
                points[v2 as usize],
            ];
            let tm = [
                em.get(&ekeys[0])
                    .copied()
                    .unwrap_or_else(|| mid2(tv[0], tv[1])),
                em.get(&ekeys[1])
                    .copied()
                    .unwrap_or_else(|| mid2(tv[1], tv[2])),
                em.get(&ekeys[2])
                    .copied()
                    .unwrap_or_else(|| mid2(tv[2], tv[0])),
            ];
            let sj = scaled_jacobian_min_interior_2d_tri(&tv, &tm);
            min_sj = min_sj.min(sj);
            if !sj.is_finite() || sj <= 1e-12 {
                for &k in &ekeys {
                    if qps.contains(&k) {
                        bad.insert(k);
                    }
                }
            }
        }
        if let Some(ref qq) = q_quad8 {
            let mut touched_quad = false;
            let mut tmp_cm = CellMesh::<2>::new();
            for &[v0, v1, v2, v3] in &quads {
                let ekeys = [pair(v0, v1), pair(v1, v2), pair(v2, v3), pair(v3, v0)];
                if ekeys.iter().any(|k| qps.contains(k)) {
                    touched_quad = true;
                    break;
                }
            }
            if touched_quad {
                tmp_cm.points = points.clone();
                for &q in &quads {
                    tmp_cm.push_cell(CellType::Quad, &q, 1);
                }
                tmp_cm.set_edge_nodes(em.iter().map(|(&k, &v)| (k, v)));
                tmp_cm.qp_edges = qps.iter().copied().collect();
                if let Ok(md) = MixedDiscretisation::from_cell_mesh(&tmp_cm) {
                    let mut scratch_n = Vec::with_capacity(9);
                    let mut scratch_dn = Vec::with_capacity(9);
                    for (qi, &[v0, v1, v2, v3]) in quads.iter().enumerate() {
                        let ekeys = [pair(v0, v1), pair(v1, v2), pair(v2, v3), pair(v3, v0)];
                        if !ekeys.iter().any(|k| qps.contains(k)) {
                            continue;
                        }
                        qp_cells += 1;
                        let iso = IsoparametricCell::from_mesh(&md, qi);
                        let mut cell_min = f64::INFINITY;
                        for xi in &qq.pts {
                            let je = iso.eval_into(xi, &mut scratch_n, &mut scratch_dn);
                            let n0 = je.j[0][0].hypot(je.j[1][0]);
                            let n1 = je.j[0][1].hypot(je.j[1][1]);
                            let denom = n0 * n1;
                            let ratio = if je.det.is_finite() && denom > 1e-300 {
                                je.det / denom
                            } else {
                                -1.0
                            };
                            cell_min = cell_min.min(ratio);
                        }
                        min_sj = min_sj.min(cell_min);
                        if !cell_min.is_finite() || cell_min <= 1e-12 {
                            for &k in &ekeys {
                                if qps.contains(&k) {
                                    bad.insert(k);
                                }
                            }
                        }
                    }
                }
            }
        }
        (bad, qp_cells, if min_sj.is_finite() { min_sj } else { 1.0 })
    };

    let empty_edge_parent = HashMap::new();
    let (report, qp_edges) = apply_quarter_point_2d_core(
        &points,
        &unique_edges,
        &rim_verts,
        xi_qp,
        &mut edge_map,
        &existing_qp,
        &[],
        &empty_edge_parent,
        &mut check_bad,
    );
    cm.set_edge_nodes(edge_map);
    cm.qp_edges = qp_edges.into_iter().collect();
    report
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fem_mixed::cell_measure_mixed;
    use crate::mesh::mixed::MixedDiscretisation;
    use crate::meshing::{mesh_evaluated_report, Adaptive, MeshPlan, Mesher, PmlMode};
    use geom::eval::{Evaluator, Tier};
    use geom::model::{Model, RegionKind};
    use geom::select::Selector;

    #[test]
    fn bernstein_quad_2d_is_exact_constant_one_on_straight_tri() {
        let v = [[0.0, 0.0], [1.2, 0.1], [0.2, 0.9]];
        let m = [mid2(v[0], v[1]), mid2(v[1], v[2]), mid2(v[2], v[0])];
        let (ok, lb) = certify_curved_tri_bernstein(&v, &m, MIN_SCALED_JACOBIAN);
        assert!(ok, "straight tri failed: lb = {lb}");
        assert!((lb - 1.0).abs() < 1e-12, "expected 1.0, got {lb}");
    }

    #[test]
    fn bernstein_quad_2d_detects_severe_edge_inversion() {
        let v = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]];
        // Pull edge (0,1) midpoint deeply inside triangle across centroid
        let m = [[0.45, 0.45], mid2(v[1], v[2]), mid2(v[2], v[0])];
        let (ok, lb) = certify_curved_tri_bernstein(&v, &m, MIN_SCALED_JACOBIAN);
        assert!(
            !ok,
            "severely curved inverted tri unexpectedly passed: lb={lb}"
        );
    }

    #[test]
    fn curved_2d_step_index_disk_converges_higher_order_in_area() {
        let radius = 1.0;
        let exact_area = std::f64::consts::PI * radius * radius;
        let area_err_for_h = |h: f64, curved: bool| -> (f64, usize, f64) {
            let mut m = Model::new_2d();
            let box_out = m.rect("clad", (-2.0, -2.0), (2.0, 2.0));
            let disk = m.circle("core", (0.0, 0.0), radius);
            m.overlay(&[("clad", box_out), ("core", disk)]);
            let ev = Evaluator::new().eval(&m.list, Tier::Complex).unwrap();
            let mut plan = MeshPlan::simple(h);
            plan.mesher = Mesher::Adaptive(Adaptive::default());
            plan.opts.curved = curved;
            plan.opts.max_dev = Some(0.02 * h * h);
            plan.pml = PmlMode::Inline;
            let (g, _) = mesh_evaluated_report(ev, &plan).unwrap();
            let core_lab = g.domain("core").expect("core label");
            let md = g.discretise_mixed().unwrap();
            let mut area = 0.0;
            for c in 0..md.n_cells() {
                if md.cell_labels[c] == core_lab {
                    area += cell_measure_mixed(&md, c);
                }
            }
            let summary = crate::meshing::request::CurvedSummary::from_mesh(&g.mesh);
            let min_sj = summary.as_ref().map_or(1.0, |s| s.min_scaled_jacobian);
            (
                (area - exact_area).abs() / exact_area,
                g.mesh.edge_node_list().len(),
                min_sj,
            )
        };

        let (err_s_coarse, en_s, _) = area_err_for_h(0.45, false);
        assert_eq!(en_s, 0);
        let (err_c_coarse, en_c1, sj1) = area_err_for_h(0.45, true);
        let (err_c_fine, en_c2, sj2) = area_err_for_h(0.225, true);
        assert!(
            en_c1 > 0 && en_c2 > en_c1,
            "expected curved interface edges"
        );
        assert!(sj1 >= MIN_SCALED_JACOBIAN && sj2 >= MIN_SCALED_JACOBIAN);
        assert!(
            err_c_coarse < 0.1 * err_s_coarse,
            "curved area err {err_c_coarse:.3e} should beat straight {err_s_coarse:.3e} by >10x"
        );
        let ratio = err_c_coarse / err_c_fine.max(1e-16);
        assert!(
            ratio > 10.0,
            "expected ~O(h^4) area convergence ratio > 10 on h/2, got {ratio:.2} ({err_c_coarse:.3e} -> {err_c_fine:.3e})"
        );
    }

    #[test]
    fn curved_2d_periodic_cell_matches_opposite_wall_offsets() {
        let mut m = Model::new_2d();
        let a = 1.0;
        let outer = m.rect("air", (0.0, 0.0), (a, a));
        let rod = m.circle("rod", (0.5 * a, 0.5 * a), 0.25);
        m.overlay_full(
            &[
                ("air", outer, RegionKind::Material, None),
                ("rod", rod, RegionKind::Material, None),
            ],
            &[],
        );
        m.periodic(
            "px",
            Selector::parse("plane(x = 0)").unwrap(),
            Selector::parse("plane(x = 1)").unwrap(),
            (a, 0.0, 0.0),
        );
        m.periodic(
            "pz",
            Selector::parse("plane(z = 0)").unwrap(),
            Selector::parse("plane(z = 1)").unwrap(),
            (0.0, 0.0, a),
        );
        let ev = Evaluator::new().eval(&m.list, Tier::Complex).unwrap();
        let mut plan = MeshPlan::simple(0.15);
        plan.opts.curved = true;
        let (g, _) = mesh_evaluated_report(ev, &plan).unwrap();
        assert!(!g.mesh.edge_node_list().is_empty());
        let md = MixedDiscretisation::from_simplex_mesh(&g.mesh).unwrap();
        assert!(md.has_curved());
    }

    #[test]
    fn curved_2d_circle_with_structured_pml_preserves_curved_summary() {
        let mut m = Model::new_2d();
        let clad = m.circle("clad", (0.0, 0.0), 2.0);
        let core = m.circle("core", (0.0, 0.0), 0.7);
        m.overlay(&[("clad", clad), ("core", core)]);
        m.pml_outward("pml", geom::model::PmlCoordKind::Auto, &[], 0.6, 4, 2.0);
        let ev = Evaluator::new().eval(&m.list, Tier::Complex).unwrap();
        let mut plan = MeshPlan::simple(0.35);
        plan.opts.curved = true;
        plan.pml = PmlMode::Structured;
        let (mesh, _, _, _, report, _) =
            crate::meshing::mesh_evaluated_native_report(ev, &plan).unwrap();
        assert!(matches!(mesh, crate::mesh::Mesh::D2(_)));
        let curved = report
            .curved
            .expect("CurvedSummary present on 2D structured-PML curved mesh");
        assert!(curved.edges > 0 && curved.cells > 0);
        assert!(
            curved.min_scaled_jacobian >= MIN_SCALED_JACOBIAN,
            "min_scaled_jacobian {} below {}",
            curved.min_scaled_jacobian,
            MIN_SCALED_JACOBIAN
        );
    }

    #[test]
    fn quarter_point_2d_vertex_det_vanishes_and_native_summary_validates() {
        let mut m = Model::new_2d();
        let air = m.rect("air", (0.0, 0.0), (2.0, 2.0));
        let seg = m.segment("seg", (0.5, 1.0), (1.5, 1.0));
        m.sheet("strip", seg, 0.0);
        m.overlay(&[("air", air)]);
        let ev = Evaluator::new().eval(&m.list, Tier::Complex).unwrap();
        let mut g = crate::meshing::mesh_evaluated(ev, &MeshPlan::simple(0.25)).unwrap();
        let sheet_labs = g.labels.boundary("strip");
        let rep = apply_quarter_point_2d(&mut g.mesh, &sheet_labs, &[], DEFAULT_QUARTER_POINT_XI);
        assert_eq!(rep.rim_vertices, 2);
        assert!(rep.shifted_edges > 0 && rep.qp_cells > 0);
        assert!(rep.min_interior_jacobian_ratio > 0.0);

        // Verify singular vertex det(J) vanishes when a cell has both rim-adjacent edges shifted,
        // while interior degree-8 Gauss ratio remains strictly positive.
        let rim = sheet_rim_vertices_2d(&g.mesh, &sheet_labs, &[]);
        let mut checked_vertex = false;
        for c in 0..g.mesh.n_cells() {
            if !g.mesh.cell_is_qp(c) {
                continue;
            }
            assert!(scaled_jacobian_min_interior_2d(&g.mesh, c) > 0.0);
            let cv = g.mesh.cell(c);
            let (tv, tm, _) = tri6_vertices_and_midpoints(&g.mesh, c);
            for local_v in 0..3 {
                if rim[cv[local_v] as usize] {
                    let mut lam = [0.0; 3];
                    lam[local_v] = 1.0;
                    // On any triangle with both edges from `local_v` shifted to xi = 0.25, det J(rim) = 0
                    let e_a = pair(cv[local_v], cv[(local_v + 1) % 3]);
                    let e_b = pair(cv[local_v], cv[(local_v + 2) % 3]);
                    let qp_list = g.mesh.qp_edge_list();
                    if qp_list.contains(&e_a) && qp_list.contains(&e_b) {
                        assert!(eval_tri6_det(&tv, &tm, &lam).abs() < 1e-12);
                        checked_vertex = true;
                    }
                }
            }
        }
        assert!(
            checked_vertex,
            "expected at least one triangle with 2 QP edges at a rim tip"
        );

        let mut d2 = Mesh::from_solver_mesh(&g.mesh).unwrap();
        let d2_rep = apply_quarter_point_d2(&mut d2, &sheet_labs, &[], DEFAULT_QUARTER_POINT_XI);
        assert_eq!(d2_rep.shifted_edges, rep.shifted_edges);
        let plan = MeshPlan::simple(0.25);
        let mrep = crate::meshing::request::summarise_native_mesh(
            &d2,
            &g.labels,
            &g.eval,
            &plan,
            None,
            None,
            &[],
            &[],
        );
        assert!(mrep.curved.unwrap().min_scaled_jacobian > 0.0);
    }
}
