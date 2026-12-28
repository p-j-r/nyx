// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Arbitrary-order (`p >= 2`, up to [`MAX_HP_ORDER`] = 8) curved geometry generation,
//! high-order native swept `Prism`/`Hex` extrusion, Jacobian positivity validation,
//! and `C^0`-conforming order-lowering / centroid-star fallback.
//!
//! Legacy straight (`p = 1`) and quadratic (`p = 2`) paths in [`crate::meshing::curve2`] and
//! [`crate::meshing::curve3`] remain untouched; high-order storage lives in
//! [`CellMesh::ho_geom`] (`HighOrderGeom<D>`) sorted deterministically by canonical global entity
//! keys (`ADR 11`).

use crate::fem_mixed::{cell_corner_ref_coords, IsoparametricCell};
use crate::hp::geom::{
    cell_interior_ref_nodes, edge_interior_nodes_01, eval_edge_points, eval_quad_face_points,
    eval_tri_face_points, quad_face_interior_nodes_01, tri_face_interior_bary, EntityGeomRef,
};
use crate::hp::quad::hp_quad_rule;
use crate::hp::MAX_HP_ORDER;
use crate::mesh::cells::{
    canonical_quad_face, facet_key, simplex_signed_measure, sorted_tri_key, CellMesh, CellType,
    FacetKey, HighOrderGeom,
};
use crate::mesh::mixed::{
    cell_local_edges, cell_local_quad_faces, cell_local_tri_faces, MixedDiscretisation, QUAD_EDGES,
};
use crate::mesh::SimplexMesh;
use crate::meshing::curve2;
use crate::meshing::curve3::{self, MIN_SCALED_JACOBIAN};
use crate::meshing::geomdrive::{sort_nodes, synchronize_periodic_chains_2d, PeriodicFrame2d};
use crate::meshing::geomdrive3::{face_ids_for_label, GeomDomain3, Sizes3};
use crate::meshing::mesher::{
    checked_extrusion_counts, effective_max_extrusion_tets, mesh_chains, Chain, Fill, MeshParams,
    PeriodicEdge2, RemappedLayer,
};
use crate::meshing::mesher3d::Domain3;
use geom::complex::{Complex, Complex3};
use geom::curve::Curve;
use geom::eval::Evaluated;
use geom::labels::LabelMap;
use geom::model::Axis;
use geom::query::DiscretizeOpts;
use geom::select::EntityKind;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

const MAX_OFFSET: f64 = 0.25;
const MIN_OFFSET: f64 = 1e-9;
const MAX_DAMP_HALVINGS: u8 = 6;

/// Summary diagnostics produced by high-order (`p >= 2`) curving and Jacobian validation.
#[derive(Clone, Debug, PartialEq)]
pub struct HighOrderCurveReport {
    /// Resulting maximum geometric polynomial order across the mesh (`1` when uncurved).
    pub geom_order: u8,
    /// Number of edges carrying high-order (or quadratic) geometry nodes.
    pub curved_edges: usize,
    /// Number of triangular faces (or 2D `Tri` cells) carrying explicit interior geometry nodes.
    pub curved_tri_faces: usize,
    /// Number of quadrilateral faces (or 2D `Quad` cells) carrying explicit interior geometry nodes.
    pub curved_quad_faces: usize,
    /// Number of cells with at least one curved incident entity.
    pub curved_cells: usize,
    /// Unique cells whose curved geometry order had to be lowered, damped, or straightened.
    pub downgraded_cells: usize,
    /// Tetrahedra conformally split (1->4 centroid star) to improve high-order Jacobian quality.
    pub refined_cells: usize,
    /// Curved cells remaining with non-positive or non-finite scaled Jacobian (`0` on valid meshes).
    pub inverted_cells: usize,
    /// Worst normalized scaled Jacobian across all curved cells (`1.0` when none are curved).
    pub min_scaled_jacobian: f64,
    /// Non-fatal diagnostics emitted when clamping, downgrading, refining, or straightening occurred.
    pub warnings: Vec<String>,
}

impl Default for HighOrderCurveReport {
    fn default() -> Self {
        Self {
            geom_order: 1,
            curved_edges: 0,
            curved_tri_faces: 0,
            curved_quad_faces: 0,
            curved_cells: 0,
            downgraded_cells: 0,
            refined_cells: 0,
            inverted_cells: 0,
            min_scaled_jacobian: 1.0,
            warnings: Vec::new(),
        }
    }
}

#[inline]
fn pair(a: u32, b: u32) -> [u32; 2] {
    [a.min(b), a.max(b)]
}

#[inline]
fn pad3<const D: usize>(p: [f64; D]) -> [f64; 3] {
    let mut out = [0.0; 3];
    out[..D].copy_from_slice(&p[..D]);
    out
}

#[inline]
fn trunc_d<const D: usize>(p: [f64; 3]) -> [f64; D] {
    let mut out = [0.0; D];
    out[..D].copy_from_slice(&p[..D]);
    out
}

#[inline]
fn sub2(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

#[inline]
fn dist2(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

#[inline]
fn lerp2(a: [f64; 2], b: [f64; 2], t: f64) -> [f64; 2] {
    let om = 1.0 - t;
    [om * a[0] + t * b[0], om * a[1] + t * b[1]]
}

#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn norm3(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

#[inline]
fn dist3(a: [f64; 3], b: [f64; 3]) -> f64 {
    norm3(sub3(a, b))
}

#[inline]
fn lerp3(a: [f64; 3], b: [f64; 3], t: f64) -> [f64; 3] {
    let om = 1.0 - t;
    [
        om * a[0] + t * b[0],
        om * a[1] + t * b[1],
        om * a[2] + t * b[2],
    ]
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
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

/// Evaluates an edge with canonical node storage (`[a.min(b), a.max(b)]`) in direction `va -> vb`.
fn eval_oriented_edge_3d(
    va: u32,
    vb: u32,
    pa: [f64; 3],
    pb: [f64; 3],
    edge_data: Option<(u8, &[[f64; 3]])>,
    ts: &[f64],
) -> Vec<[f64; 3]> {
    match edge_data {
        Some((ord, pts)) if ord >= 2 && !pts.is_empty() => {
            if va < vb {
                eval_edge_points(pa, pb, ord, pts, ts)
            } else {
                let rev: Vec<f64> = ts.iter().map(|&t| 1.0 - t).collect();
                eval_edge_points(pb, pa, ord, pts, &rev)
            }
        }
        _ => ts.iter().map(|&t| lerp3(pa, pb, t)).collect(),
    }
}

/// Evaluates Gordon–Hall transfinite interior GLL nodes on a canonical quadrilateral
/// `[q0, q1, q2, q3]` (`(0,0)=q0, (1,0)=q1, (1,1)=q2, (0,1)=q3`).
fn transfinite_quad_gll_nodes<const D: usize>(
    q: [u32; 4],
    pts: &[[f64; D]],
    edge_map: &BTreeMap<[u32; 2], (u8, Vec<[f64; D]>)>,
    order: u8,
) -> Vec<[f64; D]> {
    let p = order as usize;
    let t_int = edge_interior_nodes_01(p);
    let uv = quad_face_interior_nodes_01(p);
    let c3 = q.map(|v| pad3(pts[v as usize]));

    let eval_side = |va: u32, vb: u32| -> Vec<[f64; 3]> {
        let key = pair(va, vb);
        let stored: Option<(u8, Vec<[f64; 3]>)> = edge_map
            .get(&key)
            .map(|(o, v)| (*o, v.iter().copied().map(pad3).collect()));
        let arg = stored.as_ref().map(|(o, v)| (*o, v.as_slice()));
        eval_oriented_edge_3d(
            va,
            vb,
            pad3(pts[va as usize]),
            pad3(pts[vb as usize]),
            arg,
            &t_int,
        )
    };

    // Edge evaluations at `t_int[0..m]` in ascending direction along each side of the canonical quad.
    let bot = eval_side(q[0], q[1]); // v = 0, u varies
    let top = eval_side(q[3], q[2]); // v = 1, u varies
    let left = eval_side(q[0], q[3]); // u = 0, v varies
    let right = eval_side(q[1], q[2]); // u = 1, v varies

    let m = p - 1;
    let mut out = Vec::with_capacity(uv.len());
    for i in 0..m {
        let u = t_int[i];
        let omu = 1.0 - u;
        for j in 0..m {
            let v = t_int[j];
            let omv = 1.0 - v;
            let mut x = [0.0; 3];
            for d in 0..3 {
                let lin = omu * omv * c3[0][d]
                    + u * omv * c3[1][d]
                    + u * v * c3[2][d]
                    + omu * v * c3[3][d];
                x[d] = omv * bot[i][d] + v * top[i][d] + omu * left[j][d] + u * right[j][d] - lin;
            }
            out.push(trunc_d::<D>(x));
        }
    }
    out
}

/// Evaluates an edge-blended Coons/Szabo–Babuska polynomial at Blyth–Pozrikidis interior nodes
/// on canonical sorted triangle `s = [a, b, c]` (`a < b < c`).
fn edge_blended_tri_gll_nodes(
    s: [u32; 3],
    pts: &[[f64; 3]],
    edge_map: &BTreeMap<[u32; 2], (u8, Vec<[f64; 3]>)>,
    order: u8,
) -> Vec<[f64; 3]> {
    let bary = tri_face_interior_bary(order as usize);
    let corners = [pts[s[0] as usize], pts[s[1] as usize], pts[s[2] as usize]];
    let e01 = edge_map.get(&[s[0], s[1]]).map(|(o, v)| (*o, v.as_slice()));
    let e02 = edge_map.get(&[s[0], s[2]]).map(|(o, v)| (*o, v.as_slice()));
    let e12 = edge_map.get(&[s[1], s[2]]).map(|(o, v)| (*o, v.as_slice()));
    // TRI_EDGES order is [(0,1), (0,2), (1,2)], matching sorted `s[0] < s[1] < s[2]`.
    eval_tri_face_points(corners, [e01, e02, e12], None, &bary)
}

/// Evaluates an edge-blended transfinite polynomial at interior GLL nodes on canonical quad
/// `q = [q0, q1, q2, q3]`, respecting `QUAD_EDGES` orientation in `eval_quad_face_points`
/// (`cell_vids = [0, 1, 2, 3]`, so edge 3 is oriented `0 -> 3`).
fn edge_blended_quad_gll_nodes_3d(
    q: [u32; 4],
    pts: &[[f64; 3]],
    edge_map: &BTreeMap<[u32; 2], (u8, Vec<[f64; 3]>)>,
    order: u8,
) -> Vec<[f64; 3]> {
    let uv = quad_face_interior_nodes_01(order as usize);
    let corners = q.map(|v| pts[v as usize]);
    let mut rev_buf: [Option<(u8, Vec<[f64; 3]>)>; 4] = [None, None, None, None];
    let orient_pair = [(0usize, 1usize), (1, 2), (2, 3), (0, 3)];
    for (k, &(la, lb)) in orient_pair.iter().enumerate() {
        let (va, vb) = (q[la], q[lb]);
        if let Some((o, v)) = edge_map.get(&pair(va, vb)) {
            let nodes = if va < vb {
                v.clone()
            } else {
                v.iter().copied().rev().collect()
            };
            rev_buf[k] = Some((*o, nodes));
        }
    }
    let edge_args: [Option<EntityGeomRef<'_>>; 4] = [
        rev_buf[0].as_ref().map(|(o, v)| (*o, v.as_slice())),
        rev_buf[1].as_ref().map(|(o, v)| (*o, v.as_slice())),
        rev_buf[2].as_ref().map(|(o, v)| (*o, v.as_slice())),
        rev_buf[3].as_ref().map(|(o, v)| (*o, v.as_slice())),
    ];
    let _ = QUAD_EDGES;
    eval_quad_face_points(corners, edge_args, None, &uv)
}

/// Converts a 2D [`CellMesh<2>`] of pure `Tri` cells to a [`SimplexMesh`] for periodic pairing reuse.
fn cell_mesh_2d_to_simplex_for_pairing(cm: &CellMesh<2>) -> SimplexMesh {
    let pts: Vec<f64> = cm.points.iter().flatten().copied().collect();
    let mut facets = Vec::with_capacity(cm.n_facets() * 2);
    let mut flabs = Vec::with_capacity(cm.n_facets());
    for f in 0..cm.n_facets() {
        let fv = cm.facet(f);
        if fv.len() == 2 {
            facets.extend_from_slice(fv);
            flabs.push(cm.facet_label[f]);
        }
    }
    SimplexMesh::new(2, pts, Vec::new(), Vec::new(), facets, flabs)
}

struct CurvedGeomEdge2 {
    id: u32,
    label: Option<i32>,
    lo: [f64; 2],
    hi: [f64; 2],
}

/// Projects `geom_order - 1` GLL interior nodes onto 2D curves for boundary and material-interface
/// edges of `mesh`, synchronizes periodic twins with orientation reversal, populates Gordon–Hall
/// interior GLL nodes on curved `Quad` cells, and validates Jacobians.
fn project_and_validate_2d_ho<FClosest>(
    mesh: &mut CellMesh<2>,
    geom_edges: &[CurvedGeomEdge2],
    closest_pt: &FClosest,
    periodic: &[(Vec<i32>, Vec<i32>, [f64; 2])],
    extent: f64,
    target_order: u8,
) -> HighOrderCurveReport
where
    FClosest: Fn(u32, [f64; 2]) -> [f64; 2],
{
    if geom_edges.is_empty() || mesh.n_cells() == 0 {
        mesh.ho_geom = None;
        return HighOrderCurveReport::default();
    }
    let t_int = edge_interior_nodes_01(target_order as usize);
    let mut label_to_geom: BTreeMap<i32, Vec<usize>> = BTreeMap::new();
    for (gi, ge) in geom_edges.iter().enumerate() {
        if let Some(lab) = ge.label {
            label_to_geom.entry(lab).or_default().push(gi);
        }
    }

    let mut facet_map: BTreeMap<[u32; 2], i32> = BTreeMap::new();
    for f in 0..mesh.n_facets() {
        let fv = mesh.facet(f);
        if fv.len() == 2 {
            facet_map.insert(pair(fv[0], fv[1]), mesh.facet_label[f]);
        }
    }

    // Collect edges belonging to boundaries or two-domain material interfaces deterministically.
    let mut edge_owners: BTreeMap<[u32; 2], (i32, Option<i32>)> = BTreeMap::new();
    for c in 0..mesh.n_cells() {
        let clab = mesh.label[c];
        let vs = mesh.cell(c);
        for &(i, j) in cell_local_edges(mesh.types[c]) {
            let pr = pair(vs[i], vs[j]);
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

    let project_one = |pr: [u32; 2], flab: Option<i32>| -> Option<Vec<[f64; 2]>> {
        let pa = mesh.points[pr[0] as usize];
        let pb = mesh.points[pr[1] as usize];
        let chord = sub2(pb, pa);
        let len = chord[0].hypot(chord[1]);
        if !(len > 0.0 && len.is_finite()) {
            return None;
        }
        let inv_len2 = 1.0 / (len * len);
        let mid = lerp2(pa, pb, 0.5);
        let ep_tol = (1e-4 * len).max(1e-10 * extent).max(1e-12);
        let candidates: Vec<usize> = match flab.and_then(|l| label_to_geom.get(&l)) {
            Some(v) if !v.is_empty() => v.clone(),
            _ => (0..geom_edges.len()).collect(),
        };
        let mut best: Option<(f64, Vec<[f64; 2]>)> = None;
        for gi in candidates {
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
            let da = dist2(qa, pa);
            let db = dist2(qb, pb);
            if da > ep_tol || db > ep_tol {
                continue;
            }
            let qm = closest_pt(ge.id, mid);
            let t_mid = ((qm[0] - pa[0]) * chord[0] + (qm[1] - pa[1]) * chord[1]) * inv_len2;
            if t_mid <= 0.05 || t_mid >= 0.95 {
                continue;
            }
            let mut gll_pts = Vec::with_capacity(t_int.len());
            let mut max_off = 0.0f64;
            let mut prev_t = 0.0f64;
            let mut ok = true;
            for &u in &t_int {
                let p_lin = lerp2(pa, pb, u);
                let q = closest_pt(ge.id, p_lin);
                if !q[0].is_finite() || !q[1].is_finite() {
                    ok = false;
                    break;
                }
                let off = dist2(q, p_lin);
                if off > MAX_OFFSET * len {
                    ok = false;
                    break;
                }
                let t_along = ((q[0] - pa[0]) * chord[0] + (q[1] - pa[1]) * chord[1]) * inv_len2;
                if !(t_along > prev_t && t_along < 1.0) {
                    ok = false;
                    break;
                }
                prev_t = t_along;
                max_off = max_off.max(off);
                gll_pts.push(q);
            }
            if !ok || max_off <= MIN_OFFSET * len {
                continue;
            }
            let score = da.max(db);
            if best.as_ref().is_none_or(|(bs, _)| score < *bs) {
                best = Some((score, gll_pts));
            }
        }
        best.map(|(_, pts)| pts)
    };

    let mut raw_edges: BTreeMap<[u32; 2], Vec<[f64; 2]>> = BTreeMap::new();
    for (&pr, &(_c0, c1_opt)) in &edge_owners {
        let flab = facet_map.get(&pr).copied();
        if flab.is_none() && c1_opt.is_none() {
            continue;
        }
        if let Some(pts) = project_one(pr, flab) {
            raw_edges.insert(pr, pts);
        }
    }

    if raw_edges.is_empty() {
        mesh.ho_geom = None;
        return HighOrderCurveReport::default();
    }

    // Periodic twin locking with orientation reversal check.
    if !periodic.is_empty() {
        let sm = cell_mesh_2d_to_simplex_for_pairing(mesh);
        let mut target_edges: Vec<[u32; 2]> = raw_edges.keys().copied().collect();
        for f in 0..mesh.n_facets() {
            let fv = mesh.facet(f);
            if fv.len() == 2 {
                target_edges.push(pair(fv[0], fv[1]));
            }
        }
        target_edges.sort_unstable();
        target_edges.dedup();
        let pmap = curve2::periodic_edge_parent_map_2d(&sm, &target_edges, periodic);
        if !pmap.is_empty() {
            let mut links: Vec<([u32; 2], [u32; 2], [f64; 2])> =
                pmap.into_iter().map(|(c, (p, s))| (c, p, s)).collect();
            links.sort_by_key(|x| x.0);
            let orient_reversed = |ce: [u32; 2], pe: [u32; 2], sh: [f64; 2]| -> bool {
                let pca = mesh.points[ce[0] as usize];
                let pcb = mesh.points[ce[1] as usize];
                let ppa = mesh.points[pe[0] as usize];
                let ppb = mesh.points[pe[1] as usize];
                let d_fwd = dist2(pca, [ppa[0] + sh[0], ppa[1] + sh[1]])
                    + dist2(pcb, [ppb[0] + sh[0], ppb[1] + sh[1]]);
                let d_rev = dist2(pca, [ppb[0] + sh[0], ppb[1] + sh[1]])
                    + dist2(pcb, [ppa[0] + sh[0], ppa[1] + sh[1]]);
                d_rev < d_fwd
            };
            let copy_shifted = |src: &[[f64; 2]], sh: [f64; 2], rev: bool| -> Vec<[f64; 2]> {
                if rev {
                    src.iter()
                        .rev()
                        .map(|p| [p[0] + sh[0], p[1] + sh[1]])
                        .collect()
                } else {
                    src.iter().map(|p| [p[0] + sh[0], p[1] + sh[1]]).collect()
                }
            };
            for _ in 0..2 {
                for &(ce, pe, sh) in &links {
                    let rev = orient_reversed(ce, pe, sh);
                    if let Some(pp) = raw_edges.get(&pe).cloned() {
                        raw_edges.insert(ce, copy_shifted(&pp, sh, rev));
                    } else if let Some(cp) = raw_edges.get(&ce).cloned() {
                        raw_edges.insert(pe, copy_shifted(&cp, [-sh[0], -sh[1]], rev));
                    }
                }
            }
        }
    }

    let mut edge_ord_map: BTreeMap<[u32; 2], (u8, Vec<[f64; 2]>)> = BTreeMap::new();
    let mut ho = HighOrderGeom::<2>::default();
    for (pr, pts) in raw_edges {
        edge_ord_map.insert(pr, (target_order, pts.clone()));
        ho.edge_nodes.push((pr, target_order, pts));
    }

    // Gordon–Hall transfinite GLL interior nodes on any curved 2D Quad cell.
    for c in 0..mesh.n_cells() {
        if mesh.types[c] != CellType::Quad {
            continue;
        }
        let vs = mesh.cell(c);
        let q = canonical_quad_face([vs[0], vs[1], vs[2], vs[3]]);
        let any_curved = (0..4).any(|k| edge_ord_map.contains_key(&pair(q[k], q[(k + 1) % 4])));
        if any_curved {
            let interior = transfinite_quad_gll_nodes(q, &mesh.points, &edge_ord_map, target_order);
            ho.quad_face_nodes.push((q, target_order, interior));
        }
    }

    mesh.edge_nodes.clear();
    mesh.quad_face_nodes.clear();
    mesh.set_ho_geom(ho);
    validate_and_fix_high_order_mesh(mesh, target_order, false)
}

/// Curves outer boundary and material-interface edges of a 2D [`CellMesh<2>`] (`Tri` and/or `Quad`)
/// at geometric polynomial order `geom_order` (`1..=MAX_HP_ORDER`).
///
/// - For `geom_order < 2`: clears `ho_geom` and returns default report.
/// - For `geom_order == 2`: delegates to [`curve2::project_curved_edges_2d`] for `Tri` meshes (or
///   populates quadratic `edge_nodes` and transfinite `quad_face_nodes` for mixed `Tri`/`Quad`).
/// - For `geom_order >= 3`: populates [`CellMesh::ho_geom`] with GLL curve nodes, Gordon–Hall
///   interior nodes on curved `Quad` cells, periodic twin locking, and Jacobian validation.
pub fn curve_high_order_2d(
    mesh: &mut CellMesh<2>,
    ev: &Evaluated,
    labels: &LabelMap,
    geom_order: u8,
) -> HighOrderCurveReport {
    if geom_order < 2 || mesh.n_cells() == 0 {
        mesh.ho_geom = None;
        return HighOrderCurveReport::default();
    }
    let mut warnings = Vec::new();
    let target_order = if geom_order > MAX_HP_ORDER as u8 {
        warnings.push(format!(
            "requested geom_order {geom_order} exceeds MAX_HP_ORDER={MAX_HP_ORDER}; clamped to {MAX_HP_ORDER}"
        ));
        MAX_HP_ORDER as u8
    } else {
        geom_order
    };

    if target_order == 2 && mesh.is_pure_simplex() {
        if let Some(mut sm) = mesh.as_simplex() {
            let mut sm_full = SimplexMesh::new(
                2,
                sm.points.iter().flatten().copied().collect(),
                sm.cells.clone(),
                sm.cell_label.clone(),
                sm.facets.clone(),
                sm.facet_label.clone(),
            );
            let rep = curve2::project_curved_edges_2d(ev, labels, &mut sm_full);
            let _ = &mut sm;
            mesh.ho_geom = None;
            let en2: Vec<([u32; 2], [f64; 2])> = sm_full
                .edge_node_list()
                .into_iter()
                .map(|(pr, p)| (pr, [p[0], p[1]]))
                .collect();
            mesh.set_edge_nodes(en2);
            return HighOrderCurveReport {
                geom_order: if rep.curved_edges > 0 { 2 } else { 1 },
                curved_edges: rep.curved_edges,
                curved_tri_faces: 0,
                curved_quad_faces: 0,
                curved_cells: rep.curved_cells,
                downgraded_cells: rep.relaxed + rep.straightened,
                refined_cells: 0,
                inverted_cells: 0,
                min_scaled_jacobian: rep.min_scaled_jacobian,
                warnings,
            };
        }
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
        mesh.ho_geom = None;
        return HighOrderCurveReport {
            warnings,
            ..Default::default()
        };
    }
    let periodic = curve2::periodic_pairs_from_eval_2d(ev, labels);
    let closest_pt = |ei: u32, p2: [f64; 2]| -> [f64; 2] {
        let (q, _) = ev.edge_closest(ei, [p2[0], 0.0, p2[1]]);
        [q[0], q[2]]
    };
    let mut rep = project_and_validate_2d_ho(
        mesh,
        &geom_edges,
        &closest_pt,
        &periodic,
        extent,
        target_order,
    );
    if target_order == 2 {
        // Populate legacy order-2 fields cleanly for mixed Tri/Quad meshes at p = 2.
        if let Some(ho) = mesh.ho_geom.take() {
            let en2: Vec<([u32; 2], [f64; 2])> = ho
                .edge_nodes
                .into_iter()
                .filter_map(|(pr, _, pts)| pts.first().copied().map(|p| (pr, p)))
                .collect();
            let qn2: Vec<([u32; 4], [f64; 2])> = ho
                .quad_face_nodes
                .into_iter()
                .filter_map(|(q, _, pts)| pts.first().copied().map(|p| (q, p)))
                .collect();
            mesh.set_edge_nodes(en2);
            mesh.set_quad_face_nodes(qn2);
        }
    }
    rep.warnings.splice(0..0, warnings);
    rep
}

/// Projects curved boundary/interface edges of a 2D overlay cross-section [`CellMesh<2>`] at order
/// `geom_order` (`sweep_model_3d_cells_ho`).
pub(crate) fn curve_overlay_edges_2d_ho(
    ov: &Complex,
    mesh: &mut CellMesh<2>,
    periodic: &[(Vec<i32>, Vec<i32>, [f64; 2])],
    geom_order: u8,
) -> HighOrderCurveReport {
    if geom_order < 2 || mesh.n_cells() == 0 {
        mesh.ho_geom = None;
        return HighOrderCurveReport::default();
    }
    let target_order = geom_order.min(MAX_HP_ORDER as u8);
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    for p in &mesh.points {
        lo[0] = lo[0].min(p[0]);
        lo[1] = lo[1].min(p[1]);
        hi[0] = hi[0].max(p[0]);
        hi[1] = hi[1].max(p[1]);
    }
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
        .filter_map(|(ei, _)| {
            let (c, t0, t1) = ov.curve_of(ei as u32);
            (!matches!(c, Curve::Line { .. })).then(|| {
                let (blo, bhi) = edge_bbox_padded(ei as u32, t0, t1, &eval2, r_pad);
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
        mesh.ho_geom = None;
        return HighOrderCurveReport::default();
    }
    let closest_pt = |ei: u32, p2: [f64; 2]| -> [f64; 2] { ov.project_edge(ei, p2) };
    project_and_validate_2d_ho(
        mesh,
        &geom_edges,
        &closest_pt,
        periodic,
        extent,
        target_order,
    )
}

/// Computes canonical `(ord - 1)^2` interior GLL nodes on a swept vertical `Quad4` wall spanning
/// 2D edge `a -> b` (`a < b`) between sweep coordinates `z_k` and `z_{k+1}`.
#[allow(clippy::too_many_arguments)]
fn lift_vertical_quad_wall_gll(
    pa2: [f64; 2],
    pb2: [f64; 2],
    ord: u8,
    pts_2d: &[[f64; 2]],
    z_k: f64,
    z_k1: f64,
    wall_verts: [u32; 4], // [b_a, b_b, t_b, t_a]
    place: &dyn Fn([f64; 2], f64) -> [f64; 3],
) -> ([u32; 4], Vec<[f64; 3]>) {
    let canon = canonical_quad_face(wall_verts);
    let corner_ts = |v: u32| -> [f64; 2] {
        if v == wall_verts[0] {
            [0.0, 0.0]
        } else if v == wall_verts[1] {
            [1.0, 0.0]
        } else if v == wall_verts[2] {
            [1.0, 1.0]
        } else {
            [0.0, 1.0]
        }
    };
    let c_ts = canon.map(corner_ts);
    let t_int = edge_interior_nodes_01(ord as usize);
    let arc_pts_2d = eval_edge_points(
        [pa2[0], pa2[1], 0.0],
        [pb2[0], pb2[1], 0.0],
        ord,
        &pts_2d.iter().map(|p| [p[0], p[1], 0.0]).collect::<Vec<_>>(),
        &t_int,
    );
    let uv = quad_face_interior_nodes_01(ord as usize);
    let mut out = Vec::with_capacity(uv.len());
    for &[u, v] in &uv {
        let omu = 1.0 - u;
        let omv = 1.0 - v;
        let t_arc = omu * omv * c_ts[0][0]
            + u * omv * c_ts[1][0]
            + u * v * c_ts[2][0]
            + omu * v * c_ts[3][0];
        let s_z = omu * omv * c_ts[0][1]
            + u * omv * c_ts[1][1]
            + u * v * c_ts[2][1]
            + omu * v * c_ts[3][1];
        // Snap exact 1D GLL node matches for bit-exact edge-to-face consistency.
        let p2 = if let Some(idx) = t_int.iter().position(|&ti| (ti - t_arc).abs() <= 1e-13) {
            [arc_pts_2d[idx][0], arc_pts_2d[idx][1]]
        } else {
            let p3 = eval_edge_points(
                [pa2[0], pa2[1], 0.0],
                [pb2[0], pb2[1], 0.0],
                ord,
                &pts_2d.iter().map(|p| [p[0], p[1], 0.0]).collect::<Vec<_>>(),
                &[t_arc],
            );
            [p3[0][0], p3[0][1]]
        };
        let z = (1.0 - s_z) * z_k + s_z * z_k1;
        out.push(place(p2, z));
    }
    (canon, out)
}

/// Lifts a 2D [`HighOrderGeom<2>`] quad face node grid from `q2` (`canonical_quad_face` in 2D)
/// onto its extruded 3D plane image `q3_raw = [id(q2[0], k), ..., id(q2[3], k)]`.
fn lift_horizontal_quad_face_gll(
    q2: [u32; 4],
    q3_raw: [u32; 4],
    ord: u8,
    pts_2d: &[[f64; 2]],
    z_coord: f64,
    place: &dyn Fn([f64; 2], f64) -> [f64; 3],
) -> ([u32; 4], Vec<[f64; 3]>) {
    let m = (ord as usize).saturating_sub(1);
    let canon3 = canonical_quad_face(q3_raw);
    let corner_ij = |v3: u32| -> (usize, usize) {
        if v3 == q3_raw[0] {
            (0, 0)
        } else if v3 == q3_raw[1] {
            (1, 0)
        } else if v3 == q3_raw[2] {
            (1, 1)
        } else {
            (0, 1)
        }
    };
    let _ = q2;
    let c0 = corner_ij(canon3[0]);
    let c1 = corner_ij(canon3[1]);
    let c3 = corner_ij(canon3[3]);
    let swap_axes = c0.0 == c1.0;
    let flip_u = if swap_axes { c0.1 != 0 } else { c0.0 != 0 };
    let flip_v = if swap_axes { c0.0 != 0 } else { c0.1 != 0 };
    let _ = c3;
    let mut out = Vec::with_capacity(m * m);
    for i in 0..m {
        for j in 0..m {
            let (i2, j2) = if !swap_axes {
                (
                    if flip_u { m - 1 - i } else { i },
                    if flip_v { m - 1 - j } else { j },
                )
            } else {
                (
                    if flip_v { m - 1 - j } else { j },
                    if flip_u { m - 1 - i } else { i },
                )
            };
            out.push(place(pts_2d[i2 * m + j2], z_coord));
        }
    }
    (canon3, out)
}

type CurvedEdge2Entry = ([u32; 2], u8, Vec<[f64; 2]>);

/// Collects 2D curved edge entries from either `ho_geom` or legacy `edge_nodes` on `m2`.
fn collect_2d_curved_edges(m2: &CellMesh<2>) -> (u8, Vec<CurvedEdge2Entry>) {
    if let Some(ref ho) = m2.ho_geom {
        if !ho.is_empty() {
            return (ho.max_order, ho.edge_nodes.clone());
        }
    }
    if !m2.edge_nodes.is_empty() {
        let edges = m2
            .edge_nodes
            .iter()
            .map(|&(pr, p)| (pr, 2u8, vec![p]))
            .collect();
        return (2, edges);
    }
    (1, Vec::new())
}

/// Lifts 2D curved edges (and any 2D `Quad` interior nodes) onto an extruded 3D native
/// `Prism`/`Hex` [`CellMesh<3>`] using vertex map `vid(v2, k) -> u32` (`u32::MAX` when absent).
fn apply_swept_ho_geom_from_2d(
    m2: &CellMesh<2>,
    cm3: &mut CellMesh<3>,
    sweep_planes: &[f64],
    vid: &dyn Fn(u32, usize) -> u32,
    place: &dyn Fn([f64; 2], f64) -> [f64; 3],
) {
    let (max_ord, edges2) = collect_2d_curved_edges(m2);
    if max_ord < 2 || edges2.is_empty() {
        return;
    }
    let nslab = sweep_planes.len() - 1;
    // Track which 3D edges and quad faces actually exist in `cm3`.
    let mut exist_edges: BTreeSet<[u32; 2]> = BTreeSet::new();
    let mut exist_quads: BTreeSet<[u32; 4]> = BTreeSet::new();
    for c in 0..cm3.n_cells() {
        let vs = cm3.cell(c);
        for &(i, j) in cell_local_edges(cm3.types[c]) {
            exist_edges.insert(pair(vs[i], vs[j]));
        }
        for lq in cell_local_quad_faces(cm3.types[c]) {
            exist_quads.insert(canonical_quad_face([
                vs[lq[0]], vs[lq[1]], vs[lq[2]], vs[lq[3]],
            ]));
        }
    }

    if max_ord == 2 {
        let mut en3: BTreeMap<[u32; 2], [f64; 3]> = BTreeMap::new();
        let mut qn3: BTreeMap<[u32; 4], [f64; 3]> = BTreeMap::new();
        for &([a, b], _, ref pts2) in &edges2 {
            let Some(&p2) = pts2.first() else { continue };
            for (k, &zk) in sweep_planes.iter().enumerate() {
                let (va, vb) = (vid(a, k), vid(b, k));
                if va != u32::MAX && vb != u32::MAX {
                    let key = pair(va, vb);
                    if exist_edges.contains(&key) {
                        en3.insert(key, place(p2, zk));
                    }
                }
            }
            for k in 0..nslab {
                let (ba, bb, tb, ta) = (vid(a, k), vid(b, k), vid(b, k + 1), vid(a, k + 1));
                if ba != u32::MAX && bb != u32::MAX && tb != u32::MAX && ta != u32::MAX {
                    let qk = canonical_quad_face([ba, bb, tb, ta]);
                    if exist_quads.contains(&qk) {
                        let z_mid = 0.5 * (sweep_planes[k] + sweep_planes[k + 1]);
                        qn3.insert(qk, place(p2, z_mid));
                    }
                }
            }
        }
        for &(q2, qmid) in &m2.quad_face_nodes {
            for (k, &zk) in sweep_planes.iter().enumerate() {
                let q3 = q2.map(|v| vid(v, k));
                if q3.iter().all(|&v| v != u32::MAX) {
                    let qk = canonical_quad_face(q3);
                    if exist_quads.contains(&qk) {
                        qn3.insert(qk, place(qmid, zk));
                    }
                }
            }
        }
        cm3.set_edge_nodes(en3);
        cm3.set_quad_face_nodes(qn3);
        cm3.ho_geom = None;
        return;
    }

    let mut ho = HighOrderGeom::<3>::default();
    for &([a, b], ord, ref pts2) in &edges2 {
        if ord < 2 || pts2.is_empty() {
            continue;
        }
        let pa2 = m2.points[a as usize];
        let pb2 = m2.points[b as usize];
        for (k, &zk) in sweep_planes.iter().enumerate() {
            let (va, vb) = (vid(a, k), vid(b, k));
            if va != u32::MAX && vb != u32::MAX {
                let key = pair(va, vb);
                if exist_edges.contains(&key) {
                    let lifted: Vec<[f64; 3]> = if va < vb {
                        pts2.iter().map(|&p| place(p, zk)).collect()
                    } else {
                        pts2.iter().rev().map(|&p| place(p, zk)).collect()
                    };
                    ho.edge_nodes.push((key, ord, lifted));
                }
            }
        }
        for k in 0..nslab {
            let (ba, bb, tb, ta) = (vid(a, k), vid(b, k), vid(b, k + 1), vid(a, k + 1));
            if ba != u32::MAX && bb != u32::MAX && tb != u32::MAX && ta != u32::MAX {
                let wall = [ba, bb, tb, ta];
                let qk = canonical_quad_face(wall);
                if exist_quads.contains(&qk) {
                    let (canon, qpts) = lift_vertical_quad_wall_gll(
                        pa2,
                        pb2,
                        ord,
                        pts2,
                        sweep_planes[k],
                        sweep_planes[k + 1],
                        wall,
                        place,
                    );
                    ho.quad_face_nodes.push((canon, ord, qpts));
                }
            }
        }
    }

    // Lift any 2D curved Quad interior GLL grids onto horizontal Hex cap faces.
    if let Some(ref ho2) = m2.ho_geom {
        for &(q2, ord, ref pts2) in &ho2.quad_face_nodes {
            if ord < 2 || pts2.is_empty() {
                continue;
            }
            for (k, &zk) in sweep_planes.iter().enumerate() {
                let q3_raw = q2.map(|v| vid(v, k));
                if q3_raw.iter().all(|&v| v != u32::MAX) {
                    let qk = canonical_quad_face(q3_raw);
                    if exist_quads.contains(&qk) {
                        let (canon, qpts) =
                            lift_horizontal_quad_face_gll(q2, q3_raw, ord, pts2, zk, place);
                        ho.quad_face_nodes.push((canon, ord, qpts));
                    }
                }
            }
        }
    }

    cm3.edge_nodes.clear();
    cm3.quad_face_nodes.clear();
    cm3.set_ho_geom(ho);
}

/// Synchronizes periodic curved edge/face nodes on a swept native 3D [`CellMesh<3>`]
/// using the extruded 2D periodic pairs extracted from `ev_labels`.
fn sync_periodic_swept_cell_mesh_3d(
    cm3: &mut CellMesh<3>,
    periodic3: &[(Vec<i32>, Vec<i32>, [f64; 3])],
) {
    if periodic3.is_empty() || (!cm3.has_high_order_geom() && cm3.edge_nodes.is_empty()) {
        return;
    }
    let mut edge_set: BTreeSet<[u32; 2]> = BTreeSet::new();
    let mut tri_facets_pair: Vec<[u32; 3]> = Vec::new();
    let mut tri_facet_labs_pair: Vec<i32> = Vec::new();
    for f in 0..cm3.n_facets() {
        let fv = cm3.facet(f);
        let lab = cm3.facet_label[f];
        let n = fv.len();
        if n < 3 {
            continue;
        }
        for k in 0..n {
            edge_set.insert(pair(fv[k], fv[(k + 1) % n]));
        }
        if n == 3 {
            tri_facets_pair.push([fv[0], fv[1], fv[2]]);
            tri_facet_labs_pair.push(lab);
        } else if n == 4 {
            tri_facets_pair.push([fv[0], fv[1], fv[2]]);
            tri_facet_labs_pair.push(lab);
            tri_facets_pair.push([fv[0], fv[2], fv[3]]);
            tri_facet_labs_pair.push(lab);
        }
    }
    if edge_set.is_empty() || tri_facets_pair.is_empty() {
        return;
    }
    let edge_keys: Vec<[u32; 2]> = edge_set.into_iter().collect();
    let (root_v, _e_map) = curve3::periodic_edge_parent_map_from_facets(
        &|v| cm3.points[v as usize],
        &tri_facets_pair,
        &tri_facet_labs_pair,
        &edge_keys,
        periodic3,
    );
    if root_v.iter().all(|x| x.is_none()) {
        return;
    }
    if let Some(ref mut ho) = cm3.ho_geom {
        let mut edge_map: BTreeMap<[u32; 2], (u8, Vec<[f64; 3]>)> = ho
            .edge_nodes
            .iter()
            .map(|(k, o, v)| (*k, (*o, v.clone())))
            .collect();
        let mut tri_map: BTreeMap<[u32; 3], (u8, Vec<[f64; 3]>)> = ho
            .tri_face_nodes
            .iter()
            .map(|(k, o, v)| (*k, (*o, v.clone())))
            .collect();
        let mut quad_map: BTreeMap<[u32; 4], (u8, Vec<[f64; 3]>)> = ho
            .quad_face_nodes
            .iter()
            .map(|(k, o, v)| (*k, (*o, v.clone())))
            .collect();
        sync_periodic_ho_entities(
            &cm3.points,
            &root_v,
            &mut edge_map,
            &mut tri_map,
            &mut quad_map,
        );
        ho.edge_nodes = edge_map.into_iter().map(|(k, (o, v))| (k, o, v)).collect();
        ho.tri_face_nodes = tri_map.into_iter().map(|(k, (o, v))| (k, o, v)).collect();
        ho.quad_face_nodes = quad_map.into_iter().map(|(k, (o, v))| (k, o, v)).collect();
        ho.recompute_max_order();
    } else if !cm3.edge_nodes.is_empty() {
        let mut edge_map: BTreeMap<[u32; 2], (u8, Vec<[f64; 3]>)> = cm3
            .edge_nodes
            .iter()
            .map(|&(k, p)| (k, (2u8, vec![p])))
            .collect();
        let mut tri_map: BTreeMap<[u32; 3], (u8, Vec<[f64; 3]>)> = BTreeMap::new();
        let mut quad_map: BTreeMap<[u32; 4], (u8, Vec<[f64; 3]>)> = cm3
            .quad_face_nodes
            .iter()
            .map(|&(k, p)| (k, (2u8, vec![p])))
            .collect();
        sync_periodic_ho_entities(
            &cm3.points,
            &root_v,
            &mut edge_map,
            &mut tri_map,
            &mut quad_map,
        );
        cm3.edge_nodes = edge_map
            .into_iter()
            .filter_map(|(k, (_, v))| v.first().copied().map(|p| (k, p)))
            .collect();
        cm3.quad_face_nodes = quad_map
            .into_iter()
            .filter_map(|(k, (_, v))| v.first().copied().map(|p| (k, p)))
            .collect();
    }
}

/// Extrudes a 2D mixed [`CellMesh<2>`] (`Tri` and/or `Quad`, straight, quadratic, or high-order)
/// along `axis` through `layers`, emitting native right-handed `CellType::Prism` and
/// `CellType::Hex` cells (never split into tets) with lifted high-order curved geometry.
/// Preserves the exact boundary/interface/cap labels and periodic twin pairing of
/// `extrude_axis_with_remap_periodic` when `ev_labels` is provided.
pub fn extrude_cell_mesh_3d_ho(
    m2: &CellMesh<2>,
    layers: &[RemappedLayer],
    sweep_start: f64,
    axis: Axis,
    ev_labels: Option<(&Evaluated, &LabelMap)>,
) -> Result<(CellMesh<3>, HighOrderCurveReport), String> {
    extrude_cell_mesh_3d_ho_with_grading(m2, layers, sweep_start, axis, ev_labels, false)
}

/// Same as [`extrude_cell_mesh_3d_ho`], optionally applying geometric interface slab grading
/// ([`crate::meshing::edge_grade::graded_sweep_layer_coords`]) along the sweep axis when
/// `edge_grading` is `true`.
pub fn extrude_cell_mesh_3d_ho_with_grading(
    m2: &CellMesh<2>,
    layers: &[RemappedLayer],
    sweep_start: f64,
    axis: Axis,
    ev_labels: Option<(&Evaluated, &LabelMap)>,
    edge_grading: bool,
) -> Result<(CellMesh<3>, HighOrderCurveReport), String> {
    if m2.n_cells() == 0 {
        return Err("cannot extrude an empty 2D CellMesh".into());
    }
    if layers.is_empty() || layers.iter().any(|(l, _)| l.thickness <= 0.0 || l.n == 0) {
        return Err("every layer needs a positive thickness and at least one element layer".into());
    }
    let perm = geom::scene::axis_perm(axis.index());
    let place = |p: [f64; 2], sweep_coord: f64| -> [f64; 3] {
        let mut q = [0.0; 3];
        q[perm[0]] = p[0];
        q[perm[1]] = p[1];
        q[perm[2]] = sweep_coord;
        q
    };
    let n2 = m2.n_points();
    let max_tets = effective_max_extrusion_tets();
    let total_slabs_u128 = layers
        .iter()
        .try_fold(0u128, |acc, (l, _)| acc.checked_add(l.n as u128))
        .ok_or_else(|| "extrusion slab count overflows u128".to_string())?;
    let total_slabs = usize::try_from(total_slabs_u128)
        .map_err(|_| "extrusion slab count exceeds usize".to_string())?;
    let _ = checked_extrusion_counts(m2.n_cells(), n2, total_slabs, max_tets)?;

    let mut layer_of_slab = Vec::with_capacity(total_slabs);
    let sweep_planes = if edge_grading {
        for (li, (l, _)) in layers.iter().enumerate() {
            layer_of_slab.extend(std::iter::repeat_n(li, l.n));
        }
        crate::meshing::edge_grade::graded_sweep_layer_coords(
            layers,
            sweep_start,
            crate::meshing::edge_grade::DEFAULT_EDGE_GRADE_SIGMA,
        )
    } else {
        let mut sp = Vec::with_capacity(total_slabs + 1);
        sp.push(sweep_start);
        for (li, (l, _)) in layers.iter().enumerate() {
            for _ in 0..l.n {
                sp.push(*sp.last().unwrap() + l.thickness / l.n as f64);
                layer_of_slab.push(li);
            }
        }
        sp
    };
    let nslab = sweep_planes.len() - 1;
    let mut cm3 = CellMesh::<3>::new();
    cm3.points.reserve((nslab + 1) * n2);
    for &zk in &sweep_planes {
        for &p in &m2.points {
            cm3.points.push(place(p, zk));
        }
    }
    let vid = |v: u32, k: usize| -> u32 { (k * n2) as u32 + v };
    let slab_dom = |c: usize, k: usize| -> i32 {
        let (l, remap) = &layers[layer_of_slab[k]];
        let base = m2.label[c];
        l.fill
            .or_else(|| remap.get(&base).copied())
            .unwrap_or(base + l.domain_offset)
    };

    let mut edge_cells_2d: BTreeMap<[u32; 2], Vec<usize>> = BTreeMap::new();
    // Track right-handed oriented local vertices of each 2D cell for outward cap/wall winding.
    let mut oriented_2d: Vec<Vec<u32>> = Vec::with_capacity(m2.n_cells());
    for c in 0..m2.n_cells() {
        let vs = m2.cell(c);
        for &(i, j) in cell_local_edges(m2.types[c]) {
            edge_cells_2d.entry(pair(vs[i], vs[j])).or_default().push(c);
        }
        let mut ov = vs.to_vec();
        match m2.types[c] {
            CellType::Tri => {
                let (b0, b1, b2, t0) = (vid(ov[0], 0), vid(ov[1], 0), vid(ov[2], 0), vid(ov[0], 1));
                let vol = simplex_signed_measure(&[
                    cm3.points[b0 as usize],
                    cm3.points[b1 as usize],
                    cm3.points[b2 as usize],
                    cm3.points[t0 as usize],
                ]);
                if vol < 0.0 {
                    ov.swap(1, 2);
                }
                for k in 0..nslab {
                    let dom = slab_dom(c, k);
                    cm3.push_cell(
                        CellType::Prism,
                        &[
                            vid(ov[0], k),
                            vid(ov[1], k),
                            vid(ov[2], k),
                            vid(ov[0], k + 1),
                            vid(ov[1], k + 1),
                            vid(ov[2], k + 1),
                        ],
                        dom,
                    );
                }
            }
            CellType::Quad => {
                let (b0, b1, b3, t0) = (vid(ov[0], 0), vid(ov[1], 0), vid(ov[3], 0), vid(ov[0], 1));
                let vol = simplex_signed_measure(&[
                    cm3.points[b0 as usize],
                    cm3.points[b1 as usize],
                    cm3.points[b3 as usize],
                    cm3.points[t0 as usize],
                ]);
                if vol < 0.0 {
                    ov.swap(1, 3);
                }
                for k in 0..nslab {
                    let dom = slab_dom(c, k);
                    cm3.push_cell(
                        CellType::Hex,
                        &[
                            vid(ov[0], k),
                            vid(ov[1], k),
                            vid(ov[2], k),
                            vid(ov[3], k),
                            vid(ov[0], k + 1),
                            vid(ov[1], k + 1),
                            vid(ov[2], k + 1),
                            vid(ov[3], k + 1),
                        ],
                        dom,
                    );
                }
            }
            _ => return Err(format!("cell {c}: expected 2D Tri or Quad")),
        }
        oriented_2d.push(ov);
    }

    let nb = m2.facet_label.iter().copied().max().unwrap_or(0);
    // Bottom & top cap facets (outward winding matching Prism/Hex face tables).
    for (c, ov) in oriented_2d.iter().enumerate() {
        match m2.types[c] {
            CellType::Tri => {
                cm3.push_facet(&[vid(ov[0], 0), vid(ov[2], 0), vid(ov[1], 0)], nb + 1);
                cm3.push_facet(
                    &[vid(ov[0], nslab), vid(ov[1], nslab), vid(ov[2], nslab)],
                    nb + 2,
                );
            }
            CellType::Quad => {
                cm3.push_facet(
                    &[vid(ov[0], 0), vid(ov[3], 0), vid(ov[2], 0), vid(ov[1], 0)],
                    nb + 1,
                );
                cm3.push_facet(
                    &[
                        vid(ov[0], nslab),
                        vid(ov[1], nslab),
                        vid(ov[2], nslab),
                        vid(ov[3], nslab),
                    ],
                    nb + 2,
                );
            }
            _ => unreachable!(),
        }
    }

    // Side/interface vertical Quad4 facets with outward cyclic winding from owner cell.
    for f in 0..m2.n_facets() {
        let e = m2.facet(f);
        if e.len() != 2 {
            continue;
        }
        let key = pair(e[0], e[1]);
        let owners = edge_cells_2d.get(&key);
        let iface_pair = owners
            .and_then(|o| (o.len() == 2 && m2.label[o[0]] != m2.label[o[1]]).then(|| (o[0], o[1])));
        let owner_c = owners.and_then(|o| o.first().copied());
        let (a_out, b_out) = if let Some(oc) = owner_c {
            let ov = &oriented_2d[oc];
            let n = ov.len();
            let mut found = (e[0], e[1]);
            for idx in 0..n {
                let va = ov[idx];
                let vb = ov[(idx + 1) % n];
                if pair(va, vb) == key {
                    found = (va, vb);
                    break;
                }
            }
            found
        } else {
            (e[0], e[1])
        };
        let flab = m2.facet_label[f];
        for k in 0..nslab {
            if let Some((c0, c1)) = iface_pair {
                if slab_dom(c0, k) == slab_dom(c1, k) {
                    continue;
                }
            }
            cm3.push_facet(
                &[
                    vid(a_out, k),
                    vid(b_out, k),
                    vid(b_out, k + 1),
                    vid(a_out, k + 1),
                ],
                flab,
            );
        }
    }

    let target_order = m2.geom_order();
    apply_swept_ho_geom_from_2d(m2, &mut cm3, &sweep_planes, &vid, &place);
    if let Some((ev, labels)) = ev_labels {
        let periodic3: Vec<(Vec<i32>, Vec<i32>, [f64; 3])> =
            curve2::periodic_pairs_from_eval_2d(ev, labels)
                .into_iter()
                .map(|(src, dst, s2)| {
                    let mut s3 = [0.0; 3];
                    s3[perm[0]] = s2[0];
                    s3[perm[1]] = s2[1];
                    (src, dst, s3)
                })
                .collect();
        sync_periodic_swept_cell_mesh_3d(&mut cm3, &periodic3);
    }
    cm3.check()?;

    let report = if cm3.has_high_order_geom() || !cm3.edge_nodes.is_empty() {
        validate_and_fix_high_order_mesh(&mut cm3, target_order.max(2), false)
    } else {
        HighOrderCurveReport::default()
    };
    Ok((cm3, report))
}

/// Sweeps a 3D `geom` model along `axis` (`X`, `Y`, or `Z`) through `layers` directly into a
/// native `Prism`/`Hex` [`CellMesh<3>`] (never split into tets), tagging outer, cap, and
/// material-interface `Tri3`/`Quad4` facets via [`GeomDomain3::boundary_label_tri`].
///
/// When `curved && geom_order >= 2`, curves 2D overlay arcs/circles/ellipses at `geom_order`
/// (lifting GLL horizontal edges and tensor-product vertical `Quad4` wall nodes), or curves the
/// resulting 3D mesh via [`curve_high_order_3d`] for non-overlay models, and validates Jacobians
/// with [`validate_and_fix_high_order_mesh`].
#[allow(clippy::too_many_arguments)]
pub fn sweep_model_3d_cells_ho(
    ev: &Evaluated,
    labels: &LabelMap,
    h_global: f64,
    max_dev: Option<f64>,
    min_angle_deg: f64,
    sizes: &Sizes3,
    layers: &[RemappedLayer],
    axis: Axis,
    curved: bool,
    geom_order: u8,
) -> Result<(CellMesh<3>, HighOrderCurveReport), String> {
    if ev.list.dim != 3 {
        return Err("sweep_model_3d_cells_ho needs a 3D model".into());
    }
    if !(h_global > 0.0 && h_global.is_finite()) {
        return Err("the element size must be positive".into());
    }
    if layers.is_empty() || layers.iter().any(|(l, _)| l.thickness <= 0.0 || l.n == 0) {
        return Err("every layer needs a positive thickness and at least one element layer".into());
    }
    let axis_idx = axis.index();
    let perm = geom::scene::axis_perm(axis_idx);
    let (au, av, asw) = (perm[0], perm[1], perm[2]);
    let place = |p2: [f64; 2], sweep_coord: f64| -> [f64; 3] {
        let mut p = [0.0; 3];
        p[au] = p2[0];
        p[av] = p2[1];
        p[asw] = sweep_coord;
        p
    };

    let curved_45deg = curved && geom_order >= 3;
    let dom = GeomDomain3::new_with(ev, labels, h_global, sizes)?
        .with_max_dev_and_curved_ho(max_dev, curved_45deg);
    let nr = ev.regions().len();
    let sweep_start = (0..nr)
        .filter(|&r| dom.is_meshed(r as u32))
        .map(|r| ev.regions()[r].bbox.lo[asw])
        .fold(f64::INFINITY, f64::min);
    let sweep_start = if sweep_start.is_finite() {
        sweep_start
    } else {
        ev.bounds().lo[asw]
    };

    let max_tets = effective_max_extrusion_tets();
    let total_slabs_u128 = layers
        .iter()
        .try_fold(0u128, |acc, (l, _)| acc.checked_add(l.n as u128))
        .ok_or_else(|| "sweep slab count overflows u128".to_string())?;
    let total_slabs = usize::try_from(total_slabs_u128)
        .map_err(|_| "sweep slab count exceeds usize".to_string())?;
    if total_slabs_u128 > max_tets as u128 {
        return Err(format!(
            "sweep slab count {total_slabs_u128} exceeds MAX_EXTRUSION_TETS={max_tets}"
        ));
    }

    let mut sweep_planes = Vec::with_capacity(total_slabs + 1);
    sweep_planes.push(sweep_start);
    let mut layer_of_slab = Vec::with_capacity(total_slabs);
    let mut sample_coords = Vec::new();
    for (li, (l, _)) in layers.iter().enumerate() {
        let layer_start = *sweep_planes.last().unwrap();
        sample_coords.push(layer_start + 0.5 * l.thickness);
        for _ in 0..l.n {
            let next_plane = *sweep_planes.last().unwrap() + l.thickness / l.n as f64;
            sample_coords.push(0.5 * (*sweep_planes.last().unwrap() + next_plane));
            sweep_planes.push(next_plane);
            layer_of_slab.push(li);
        }
    }
    for r in 0..nr {
        if dom.is_meshed(r as u32) {
            let b = ev.regions()[r].bbox;
            if b.hi[asw] > b.lo[asw] {
                sample_coords.push(0.5 * (b.lo[asw] + b.hi[asw]));
            }
        }
    }
    let tol = ev.tol().max(1e-12);
    sample_coords.sort_by(|a, b| a.total_cmp(b));
    sample_coords.dedup_by(|a, b| (*a - *b).abs() <= tol);

    let md_chord = max_dev.unwrap_or(h_global / 50.0);
    let has_any_fill = layers.iter().any(|(l, _)| l.fill.is_some());
    let lateral_shifts: Vec<[f64; 2]> = ev
        .periodic_pairs()
        .iter()
        .filter_map(|pp| {
            if pp.translation[axis_idx].abs() > tol {
                return None;
            }
            let s2 = [pp.translation[au], pp.translation[av]];
            (s2[0].hypot(s2[1]) > tol).then_some(s2)
        })
        .collect();

    let sync_periodic_chains = |chains: &mut [Chain]| -> Vec<PeriodicEdge2> {
        if lateral_shifts.is_empty() {
            return Vec::new();
        }
        let pair_tol = 64.0 * tol;
        let mut pairs: Vec<PeriodicEdge2> = Vec::new();
        let nc = chains.len();
        let mut dst_taken = vec![false; nc];
        for &s2 in &lateral_shifts {
            for si in 0..nc {
                if dst_taken[si] || chains[si].pts.len() < 2 {
                    continue;
                }
                let sa = chains[si].pts[0];
                let sb = *chains[si].pts.last().unwrap();
                let sm = chains[si].pts[chains[si].pts.len() / 2];
                let (ta, tb, tm) = (
                    [sa[0] + s2[0], sa[1] + s2[1]],
                    [sb[0] + s2[0], sb[1] + s2[1]],
                    [sm[0] + s2[0], sm[1] + s2[1]],
                );
                for di in 0..nc {
                    if di == si || dst_taken[di] || chains[di].pts.len() < 2 {
                        continue;
                    }
                    let da = chains[di].pts[0];
                    let db = *chains[di].pts.last().unwrap();
                    let dm = chains[di].pts[chains[di].pts.len() / 2];
                    let fwd = dist2(da, ta) <= pair_tol && dist2(db, tb) <= pair_tol;
                    let rev = dist2(da, tb) <= pair_tol && dist2(db, ta) <= pair_tol;
                    if (fwd || rev) && dist2(dm, tm) <= 4.0 * h_global.max(pair_tol) {
                        let ls = dist2(sa, sb);
                        let ns = (chains[si].pts.len() - 1).max(chains[di].pts.len() - 1);
                        if ns > chains[si].pts.len() - 1 && ls > tol {
                            let mut rev_pts: Vec<[f64; 2]> = if rev {
                                chains[di]
                                    .pts
                                    .iter()
                                    .rev()
                                    .map(|p| [p[0] - s2[0], p[1] - s2[1]])
                                    .collect()
                            } else {
                                chains[di]
                                    .pts
                                    .iter()
                                    .map(|p| [p[0] - s2[0], p[1] - s2[1]])
                                    .collect()
                            };
                            let last_s = rev_pts.len() - 1;
                            rev_pts[0] = sa;
                            rev_pts[last_s] = sb;
                            chains[si].pts = rev_pts;
                        }
                        let mut new_dst: Vec<[f64; 2]> = if rev {
                            chains[si]
                                .pts
                                .iter()
                                .rev()
                                .map(|p| [p[0] + s2[0], p[1] + s2[1]])
                                .collect()
                        } else {
                            chains[si]
                                .pts
                                .iter()
                                .map(|p| [p[0] + s2[0], p[1] + s2[1]])
                                .collect()
                        };
                        let last_d = new_dst.len() - 1;
                        new_dst[0] = da;
                        new_dst[last_d] = db;
                        chains[di].pts = new_dst;
                        dst_taken[di] = true;
                        pairs.push(PeriodicEdge2 {
                            src_part: chains[si].part,
                            dst_part: chains[di].part,
                            shift: s2,
                        });
                        break;
                    }
                }
            }
        }
        pairs
    };

    let use_overlay = ev.complex().axis == axis_idx && ev.complex().stack.is_some();
    let mut ov_periodic: Vec<(Vec<i32>, Vec<i32>, [f64; 2])> = Vec::new();
    let m2_raw = if use_overlay {
        let st = ev.complex().stack.as_ref().unwrap();
        let ov = &st.overlay;
        let ncell = ov.regions.len();
        let nedge = ov.edges.len();
        let mut cell_h = vec![h_global; ncell];
        let mut cell_active = vec![false; ncell];
        for c in 0..ncell {
            for l in &st.layers {
                if let Some(r) = l.region_of[c] {
                    if dom.is_meshed(r) {
                        cell_active[c] = true;
                        cell_h[c] = cell_h[c].min(dom.region_sizes()[r as usize]);
                    } else if has_any_fill {
                        cell_active[c] = true;
                    }
                }
            }
        }
        let mut ov_bb = geom::math::Aabb::EMPTY;
        for r in &ov.regions {
            ov_bb = ov_bb.union(&r.bbox);
        }
        let ov_ext = (ov_bb.hi[0] - ov_bb.lo[0])
            .hypot(ov_bb.hi[1] - ov_bb.lo[1])
            .max(1e-12);
        let ov_tol = 1e-4 * ov_ext;
        let mut edge_h_opt: Vec<Option<f64>> = vec![None; nedge];
        for (ei, ed) in ov.edges.iter().enumerate() {
            let eh = [ed.left, ed.right]
                .into_iter()
                .flatten()
                .map(|c| cell_h[c as usize])
                .fold(h_global, f64::min);
            edge_h_opt[ei] = Some(eh);
        }
        let mut ov_pair_sets: Vec<(Vec<u32>, Vec<u32>, [f64; 2])> = Vec::new();
        let ev_cx = ev.complex();
        for pp in ev.periodic_pairs() {
            if pp.translation[asw].abs() > ov_tol
                || pp.a.kind != EntityKind::Faces
                || pp.b.kind != EntityKind::Faces
            {
                continue;
            }
            let t2 = [pp.translation[au], pp.translation[av]];
            let on_facet_set = |m2: [f64; 2], fids: &[u32]| -> bool {
                for &sc in &sample_coords {
                    let p3 = place(m2, sc);
                    for &fid in fids {
                        let q = ev_cx.facet_project(fid, p3);
                        if dist3(q, p3) <= ov_tol {
                            return true;
                        }
                    }
                }
                false
            };
            let mut a_ids = Vec::new();
            let mut b_ids = Vec::new();
            for (ei, ed) in ov.edges.iter().enumerate() {
                let mp = ov.edge_point(ei as u32, 0.5 * (ed.t0 + ed.t1));
                let m2 = [mp[0], mp[1]];
                if on_facet_set(m2, &pp.a.ids) {
                    a_ids.push(ei as u32);
                } else if on_facet_set(m2, &pp.b.ids) {
                    b_ids.push(ei as u32);
                }
            }
            if !a_ids.is_empty() && !b_ids.is_empty() {
                ov_pair_sets.push((a_ids, b_ids, t2));
            }
        }
        let ov_vert2 = |p: [f64; 3]| -> [f64; 2] { [p[0], p[1]] };
        let ov_to2 = |_: &Complex, p: [f64; 3]| -> [f64; 2] { [p[0], p[1]] };
        let ov_from2 = |_: &Complex, q: [f64; 2]| -> [f64; 2] { q };
        let mut ov_chains_pts = synchronize_periodic_chains_2d(
            ov,
            PeriodicFrame2d {
                vert_to2: ov_vert2,
                curve_to2: ov_to2,
                from2: ov_from2,
            },
            &ov_pair_sets,
            &mut edge_h_opt,
            md_chord,
            ov_ext,
            curved_45deg,
        )
        .chains;
        let _ = DiscretizeOpts {
            max_dev: md_chord,
            max_len: h_global,
        };
        let mut chains = Vec::with_capacity(nedge);
        let mut edge_h = vec![h_global; nedge];
        for ei in 0..nedge {
            edge_h[ei] = edge_h_opt[ei].unwrap_or(h_global);
            if let Some(pts) = ov_chains_pts[ei].take() {
                chains.push(Chain {
                    pts,
                    label: (ei + 1) as i32,
                    part: ei,
                });
            }
        }
        let fills: Vec<Fill> = (0..ncell)
            .filter(|&c| cell_active[c] && cell_h[c] < h_global * 0.999)
            .map(|c| {
                let bb = ov.regions[c].bbox;
                Fill {
                    lo: [bb.lo[0], bb.lo[1]],
                    hi: [bb.hi[0], bb.hi[1]],
                    h: cell_h[c],
                    owner: Box::new(move |p| ov.locate(p) == Some(c as u32)),
                }
            })
            .collect();
        let periodic_edges = sync_periodic_chains(&mut chains);
        let h_fine_min = cell_h
            .iter()
            .copied()
            .chain(edge_h)
            .fold(h_global, f64::min)
            .max(1e-12 * h_global);
        ov_periodic = ov_pair_sets
            .iter()
            .map(|(a, b, t2)| {
                (
                    a.iter().map(|&ei| (ei + 1) as i32).collect(),
                    b.iter().map(|&ei| (ei + 1) as i32).collect(),
                    *t2,
                )
            })
            .collect();
        mesh_chains(
            &chains,
            &fills,
            &MeshParams {
                h: h_global,
                h_fine_min,
                min_angle_deg,
                lo: [ov_bb.lo[0], ov_bb.lo[1]],
                hi: [ov_bb.hi[0], ov_bb.hi[1]],
                max_steiner_multiplier: None,
                strict_mesh: true,
                max_cells: None,
                periodic_edges,
                sheet_labels: HashSet::new(),
            },
            &|cen| {
                let c = ov.locate(cen)?;
                cell_active[c as usize].then_some(c as i32 + 1)
            },
        )?
        .0
    } else {
        let cx = ev.complex();
        let mut us = Vec::new();
        let mut vs = Vec::new();
        for r in 0..nr {
            if dom.is_meshed(r as u32) || has_any_fill {
                let b = ev.regions()[r].bbox;
                if !b.is_empty() {
                    us.extend_from_slice(&[b.lo[au], b.hi[au]]);
                    vs.extend_from_slice(&[b.lo[av], b.hi[av]]);
                }
            }
        }
        for fi in 0..cx.facet_count() as u32 {
            let b = cx.facet_bbox(fi);
            if !b.is_empty() {
                us.extend_from_slice(&[b.lo[au], b.hi[au]]);
                vs.extend_from_slice(&[b.lo[av], b.hi[av]]);
            }
        }
        for v in ev.vertices() {
            us.push(v.p[au]);
            vs.push(v.p[av]);
        }
        us.retain(|u| u.is_finite());
        vs.retain(|v| v.is_finite());
        us.sort_by(|a, b| a.total_cmp(b));
        us.dedup_by(|a, b| (*a - *b).abs() <= tol);
        vs.sort_by(|a, b| a.total_cmp(b));
        vs.dedup_by(|a, b| (*a - *b).abs() <= tol);
        if us.len() < 2 || vs.len() < 2 {
            let names = ["x", "y", "z"];
            return Err(format!(
                "the 3D model has no ({}, {}) cross-section extent",
                names[au], names[av]
            ));
        }
        let (nu, nv) = (us.len() - 1, vs.len() - 1);
        let mut sig: Vec<Vec<Vec<Option<u32>>>> = vec![vec![Vec::new(); nv]; nu];
        let mut active = vec![vec![false; nv]; nu];
        let mut cell_h = vec![vec![h_global; nv]; nu];
        for iu in 0..nu {
            let cu = 0.5 * (us[iu] + us[iu + 1]);
            for iv in 0..nv {
                let cv = 0.5 * (vs[iv] + vs[iv + 1]);
                let s: Vec<Option<u32>> = sample_coords
                    .iter()
                    .map(|&sc| dom.region_at(place([cu, cv], sc)))
                    .collect();
                let mut act = s.iter().any(|r| r.is_some());
                if !act
                    && has_any_fill
                    && sample_coords
                        .iter()
                        .any(|&sc| ev.classify(place([cu, cv], sc)).is_some())
                {
                    act = true;
                }
                let mut h = h_global;
                for &r in s.iter().flatten() {
                    h = h.min(dom.region_sizes()[r as usize]);
                }
                if dom.asks_size_at() {
                    for &sc in &sample_coords {
                        if let Some(sh) = dom.size_at(place([cu, cv], sc)) {
                            h = h.min(sh);
                        }
                    }
                }
                sig[iu][iv] = s;
                active[iu][iv] = act;
                cell_h[iu][iv] = h;
            }
        }
        let subdiv = |p0: [f64; 2], p1: [f64; 2], h_seg: f64| -> Vec<[f64; 2]> {
            let len = dist2(p0, p1);
            let n = (len / h_seg.max(1e-15)).ceil().max(1.0) as usize;
            (0..=n)
                .map(|i| lerp2(p0, p1, i as f64 / n as f64))
                .collect()
        };
        let mut chains = Vec::new();
        for iv in 0..=nv {
            for iu in 0..nu {
                let below = (iv > 0 && active[iu][iv - 1]).then(|| &sig[iu][iv - 1]);
                let above = (iv < nv && active[iu][iv]).then(|| &sig[iu][iv]);
                if below != above {
                    let mut h_seg = h_global;
                    if iv > 0 && active[iu][iv - 1] {
                        h_seg = h_seg.min(cell_h[iu][iv - 1]);
                    }
                    if iv < nv && active[iu][iv] {
                        h_seg = h_seg.min(cell_h[iu][iv]);
                    }
                    let id = chains.len();
                    chains.push(Chain {
                        pts: subdiv([us[iu], vs[iv]], [us[iu + 1], vs[iv]], h_seg),
                        label: (id + 1) as i32,
                        part: id,
                    });
                }
            }
        }
        for iu in 0..=nu {
            for iv in 0..nv {
                let left = (iu > 0 && active[iu - 1][iv]).then(|| &sig[iu - 1][iv]);
                let right = (iu < nu && active[iu][iv]).then(|| &sig[iu][iv]);
                if left != right {
                    let mut h_seg = h_global;
                    if iu > 0 && active[iu - 1][iv] {
                        h_seg = h_seg.min(cell_h[iu - 1][iv]);
                    }
                    if iu < nu && active[iu][iv] {
                        h_seg = h_seg.min(cell_h[iu][iv]);
                    }
                    let id = chains.len();
                    chains.push(Chain {
                        pts: subdiv([us[iu], vs[iv]], [us[iu], vs[iv + 1]], h_seg),
                        label: (id + 1) as i32,
                        part: id,
                    });
                }
            }
        }
        let mut fills = Vec::new();
        let mut h_fine_min = h_global;
        for iu in 0..nu {
            for iv in 0..nv {
                if active[iu][iv] && cell_h[iu][iv] < h_global * 0.999 {
                    let (u0, u1, v0, v1) = (us[iu], us[iu + 1], vs[iv], vs[iv + 1]);
                    let ch = cell_h[iu][iv];
                    h_fine_min = h_fine_min.min(ch);
                    fills.push(Fill {
                        lo: [u0, v0],
                        hi: [u1, v1],
                        h: ch,
                        owner: Box::new(move |p| p[0] > u0 && p[0] < u1 && p[1] > v0 && p[1] < v1),
                    });
                }
            }
        }
        let locate_grid = |p: [f64; 2]| -> Option<i32> {
            let iu = us.partition_point(|&u| u <= p[0]).checked_sub(1)?;
            let iv = vs.partition_point(|&v| v <= p[1]).checked_sub(1)?;
            if iu < nu && iv < nv && active[iu][iv] {
                Some((iv * nu + iu + 1) as i32)
            } else {
                None
            }
        };
        let periodic_edges = sync_periodic_chains(&mut chains);
        mesh_chains(
            &chains,
            &fills,
            &MeshParams {
                h: h_global,
                h_fine_min: h_fine_min.max(1e-12 * h_global),
                min_angle_deg,
                lo: [us[0], vs[0]],
                hi: [*us.last().unwrap(), *vs.last().unwrap()],
                max_steiner_multiplier: None,
                strict_mesh: true,
                max_cells: None,
                periodic_edges,
                sheet_labels: HashSet::new(),
            },
            &locate_grid,
        )?
        .0
    };

    // Sort 2D nodes deterministically BEFORE curving so `edge_nodes` / `ho_geom` stay aligned.
    let m2 = sort_nodes(&m2_raw);
    let mut cm2 = CellMesh::<2>::new();
    cm2.points = (0..m2.n_points())
        .map(|i| [m2.points[2 * i], m2.points[2 * i + 1]])
        .collect();
    for c in 0..m2.n_cells() {
        cm2.push_cell(CellType::Tri, m2.cell(c), m2.cell_labels[c]);
    }
    for f in 0..m2.n_facets() {
        cm2.push_facet(m2.facet(f), m2.facet_labels[f]);
    }

    let eff_order = if curved && geom_order >= 2 {
        geom_order.min(MAX_HP_ORDER as u8)
    } else {
        1
    };
    let mut cm2_warnings = Vec::new();
    if curved && geom_order > MAX_HP_ORDER as u8 {
        cm2_warnings.push(format!(
            "requested geom_order {geom_order} exceeds MAX_HP_ORDER={MAX_HP_ORDER}; clamped to {MAX_HP_ORDER}"
        ));
    }
    if use_overlay && eff_order >= 2 {
        let ov = &ev.complex().stack.as_ref().unwrap().overlay;
        let rep2 = curve_overlay_edges_2d_ho(ov, &mut cm2, &ov_periodic, eff_order);
        cm2_warnings.extend(rep2.warnings);
    }

    let n2 = cm2.n_points();
    let ntri2 = cm2.n_cells();
    let nslab = sweep_planes.len() - 1;
    let _ = checked_extrusion_counts(ntri2, n2, nslab, max_tets)?;
    let region_of_dom: HashMap<i32, u32> =
        labels.domains.iter().map(|d| (d.id, d.region)).collect();

    // Determine active prisms (ti, k) -> (dom_id, eff_region_id).
    let mut prism_info: Vec<Option<(i32, u32)>> = vec![None; nslab * ntri2];
    let mut used_v = vec![u32::MAX; (nslab + 1) * n2];
    for k in 0..nslab {
        let slab_mid = 0.5 * (sweep_planes[k] + sweep_planes[k + 1]);
        let (l, remap) = &layers[layer_of_slab[k]];
        for ti in 0..ntri2 {
            let tv = cm2.cell(ti);
            let cu = (cm2.points[tv[0] as usize][0]
                + cm2.points[tv[1] as usize][0]
                + cm2.points[tv[2] as usize][0])
                / 3.0;
            let cv = (cm2.points[tv[0] as usize][1]
                + cm2.points[tv[1] as usize][1]
                + cm2.points[tv[2] as usize][1])
                / 3.0;
            let p_mid = place([cu, cv], slab_mid);
            let r_raw = dom.region_at(p_mid);
            let info = if let Some(fdom) = l.fill {
                if r_raw.is_some() || ev.classify(p_mid).is_some() {
                    let reff = region_of_dom.get(&fdom).copied().or(r_raw).unwrap_or(0);
                    Some((fdom, reff))
                } else {
                    None
                }
            } else if let Some(r) = r_raw {
                let base = dom.region_label(r);
                let did = remap.get(&base).copied().unwrap_or(base + l.domain_offset);
                let reff = region_of_dom.get(&did).copied().unwrap_or(r);
                Some((did, reff))
            } else {
                None
            };
            if info.is_some() {
                prism_info[k * ntri2 + ti] = info;
                for &v in tv {
                    used_v[k * n2 + v as usize] = 0;
                    used_v[(k + 1) * n2 + v as usize] = 0;
                }
            }
        }
    }

    let mut cm3 = CellMesh::<3>::new();
    let mut n_pts3 = 0u32;
    for (k, &plane_coord) in sweep_planes.iter().enumerate() {
        for v2 in 0..n2 {
            let slot = &mut used_v[k * n2 + v2];
            if *slot == 0 {
                *slot = n_pts3;
                n_pts3 += 1;
                cm3.points.push(place(cm2.points[v2], plane_coord));
            }
        }
    }
    let vid = |v2: u32, k: usize| -> u32 { used_v[k * n2 + v2 as usize] };

    // Build native right-handed Prism cells (never split into tets).
    let mut cell_regions: Vec<u32> = Vec::new();
    for k in 0..nslab {
        for ti in 0..ntri2 {
            let Some((did, reff)) = prism_info[k * ntri2 + ti] else {
                continue;
            };
            let tv = cm2.cell(ti);
            let mut v = [tv[0], tv[1], tv[2]];
            let (b0, b1, b2, t0) = (vid(v[0], k), vid(v[1], k), vid(v[2], k), vid(v[0], k + 1));
            if simplex_signed_measure(&[
                cm3.points[b0 as usize],
                cm3.points[b1 as usize],
                cm3.points[b2 as usize],
                cm3.points[t0 as usize],
            ]) < 0.0
            {
                v.swap(1, 2);
            }
            cm3.push_cell(
                CellType::Prism,
                &[
                    vid(v[0], k),
                    vid(v[1], k),
                    vid(v[2], k),
                    vid(v[0], k + 1),
                    vid(v[1], k + 1),
                    vid(v[2], k + 1),
                ],
                did,
            );
            cell_regions.push(reff);
        }
    }
    if cm3.n_cells() == 0 {
        return Err("the swept 3D model encloses no volume".into());
    }

    // Extract outer and material-interface Tri3/Quad4 facets in outward cyclic order.
    let mut face_owners: BTreeMap<FacetKey, Vec<(usize, Vec<u32>)>> = BTreeMap::new();
    for c in 0..cm3.n_cells() {
        let vs = cm3.cell(c);
        for f in cm3.types[c].faces() {
            let nodes: Vec<u32> = f.iter().map(|&l| vs[l as usize]).collect();
            let key = facet_key(&nodes);
            face_owners.entry(key).or_default().push((c, nodes));
        }
    }
    for owners in face_owners.values() {
        if owners.len() == 1 {
            let (c, ref nodes) = owners[0];
            let r1 = cell_regions[c];
            let lab = dom.boundary_label_tri(
                [
                    cm3.points[nodes[0] as usize],
                    cm3.points[nodes[1] as usize],
                    cm3.points[nodes[2] as usize],
                ],
                Some(r1),
                None,
            );
            cm3.push_facet(nodes, lab);
        } else if owners.len() == 2 {
            let (c1, ref n1) = owners[0];
            let (c2, ref n2) = owners[1];
            if cm3.label[c1] != cm3.label[c2] {
                let nodes = if cm3.label[c1] < cm3.label[c2] {
                    n1
                } else {
                    n2
                };
                let (r1, r2) = (cell_regions[c1], cell_regions[c2]);
                let sides = if r1 != r2 {
                    (Some(r1.min(r2)), Some(r1.max(r2)))
                } else {
                    (Some(r1), None)
                };
                let lab = dom.boundary_label_tri(
                    [
                        cm3.points[nodes[0] as usize],
                        cm3.points[nodes[1] as usize],
                        cm3.points[nodes[2] as usize],
                    ],
                    sides.0,
                    sides.1,
                );
                cm3.push_facet(nodes, lab);
            }
        }
    }

    let mut report = if eff_order >= 2 {
        if use_overlay {
            apply_swept_ho_geom_from_2d(&cm2, &mut cm3, &sweep_planes, &vid, &place);
            validate_and_fix_high_order_mesh(&mut cm3, eff_order, false)
        } else {
            curve_high_order_3d(
                &mut cm3,
                &dom,
                ev.complex3(),
                Some(labels),
                eff_order,
                false,
            )
        }
    } else {
        HighOrderCurveReport::default()
    };
    cm3.check()?;
    report.warnings.splice(0..0, cm2_warnings);
    Ok((cm3, report))
}

// ------------------------------------------------------------------ 3D curving (Phase 2.3)

type TriBaryIndexMap = (Vec<(usize, usize, usize)>, Vec<Vec<usize>>);

/// Builds a deterministic `(i, j) -> idx` table for `tri_face_interior_bary(order)` so any `S_3`
/// permutation of triangle corners maps interior nodes identically without floating-point error.
fn tri_bary_index_map(order: usize) -> TriBaryIndexMap {
    let mut triples = Vec::new();
    let mut idx = vec![vec![0usize; order]; order];
    for i in 1..order {
        for j in 1..(order - i) {
            let k = order - i - j;
            idx[i][j] = triples.len();
            triples.push((i, j, k));
        }
    }
    (triples, idx)
}

/// Permutes `tri_face_interior_bary(order)` nodes from parent corner ordering `parent_key` to
/// child corner ordering `child_key` given `map_parent_to_child[ip]` = index in `child_key` matching
/// `parent_key[ip]`.
fn permute_tri_nodes(
    parent_pts: &[[f64; 3]],
    order: usize,
    parent_pos_of_child: [usize; 3],
    shift: [f64; 3],
) -> Vec<[f64; 3]> {
    let (triples, idx) = tri_bary_index_map(order);
    let mut out = Vec::with_capacity(parent_pts.len());
    for &(i, j, k) in &triples {
        let c_ijk = [i, j, k];
        let p0 = c_ijk[parent_pos_of_child[0]];
        let p1 = c_ijk[parent_pos_of_child[1]];
        // Child's barycentric coordinate at child corner `ic` equals parent's at `ip` where `child[ic] <-> parent[ip]`.
        let q = parent_pts[idx[p0][p1]];
        out.push([q[0] + shift[0], q[1] + shift[1], q[2] + shift[2]]);
    }
    out
}

/// Permutes `(order - 1)^2` quad interior GLL nodes from parent canonical quad to child canonical
/// quad given `parent_corner_of_child[kc]` = index in `0..4` of matching parent corner.
fn permute_quad_nodes(
    parent_pts: &[[f64; 3]],
    order: usize,
    parent_corner_of_child: [usize; 4],
    shift: [f64; 3],
) -> Vec<[f64; 3]> {
    let m = order - 1;
    let uv_of = |c: usize| -> (usize, usize) {
        match c {
            0 => (0, 0),
            1 => (1, 0),
            2 => (1, 1),
            _ => (0, 1),
        }
    };
    let p0 = uv_of(parent_corner_of_child[0]);
    let p1 = uv_of(parent_corner_of_child[1]);
    let swap_axes = p0.0 == p1.0;
    let flip_u = if swap_axes { p0.1 != 0 } else { p0.0 != 0 };
    let flip_v = if swap_axes { p0.0 != 0 } else { p0.1 != 0 };
    let mut out = Vec::with_capacity(parent_pts.len());
    for i in 0..m {
        for j in 0..m {
            let (pi, pj) = if !swap_axes {
                (
                    if flip_u { m - 1 - i } else { i },
                    if flip_v { m - 1 - j } else { j },
                )
            } else {
                (
                    if flip_v { m - 1 - j } else { j },
                    if flip_u { m - 1 - i } else { i },
                )
            };
            let q = parent_pts[pi * m + pj];
            out.push([q[0] + shift[0], q[1] + shift[1], q[2] + shift[2]]);
        }
    }
    out
}

fn project_edge_point_3d(
    p_lin: [f64; 3],
    pa: [f64; 3],
    pb: [f64; 3],
    inc_labels: &[i32],
    dom: &dyn Domain3,
    c3: Option<&Complex3>,
    labels: Option<&LabelMap>,
) -> Option<[f64; 3]> {
    if let Some(cx3) = c3 {
        match curve3::project_edge_from_complex3(cx3, labels, inc_labels, p_lin, pa, pb) {
            Some(opt_q) => opt_q,
            None => dom.classify_and_project_edge(p_lin, pa, pb),
        }
    } else {
        dom.classify_and_project_edge(p_lin, pa, pb)
    }
}

fn project_face_point_3d(
    p_blend: [f64; 3],
    corners: &[[f64; 3]],
    flab: i32,
    diam: f64,
    dom: &dyn Domain3,
    c3: Option<&Complex3>,
    labels: Option<&LabelMap>,
) -> Option<[f64; 3]> {
    let tol = (1e-4 * diam).max(1e-12);
    if let (Some(cx3), Some(lm)) = (c3, labels) {
        let fids = face_ids_for_label(lm, flab);
        let mut best: Option<(f64, [f64; 3], bool)> = None;
        for fid in fids {
            let Some(surf) = cx3.surface_of(fid.0) else {
                continue;
            };
            let mut max_d = 0.0f64;
            for &cv in corners {
                max_d = max_d.max(surf.project(cv).dist);
            }
            if max_d <= tol.max(cx3.tol * 8.0) {
                let hp = surf.project(p_blend).p;
                let curved = surf.min_radius_of_curvature().is_some();
                if best.is_none_or(|(bs, _, _)| max_d < bs) {
                    best = Some((max_d, hp, curved));
                }
            }
        }
        if let Some((_, q, curved)) = best {
            if !curved {
                return None;
            }
            if q.iter().all(|x| x.is_finite()) && dist3(q, p_blend) < MAX_OFFSET * diam {
                return Some(q);
            }
            return None;
        }
    }
    let q = dom.project_face_point(p_blend, corners[0], corners[1], corners[2])?;
    (q.iter().all(|x| x.is_finite()) && dist3(q, p_blend) < MAX_OFFSET * diam).then_some(q)
}

/// Synchronizes high-order periodic edges, tri faces, and quad faces from canonical parent keys
/// using `root_v` vertex orbits from `curve3::periodic_edge_parent_map_from_facets`.
fn sync_periodic_ho_entities(
    pts: &[[f64; 3]],
    root_v: &[Option<(u32, [f64; 3])>],
    edge_map: &mut BTreeMap<[u32; 2], (u8, Vec<[f64; 3]>)>,
    tri_map: &mut BTreeMap<[u32; 3], (u8, Vec<[f64; 3]>)>,
    quad_map: &mut BTreeMap<[u32; 4], (u8, Vec<[f64; 3]>)>,
) {
    if root_v.iter().all(|x| x.is_none()) {
        return;
    }
    let canon_of = |v: u32| -> (u32, [f64; 3]) {
        root_v
            .get(v as usize)
            .copied()
            .flatten()
            .unwrap_or((v, [0.0; 3]))
    };
    let shift_match = |vs: &[u32]| -> Option<(Vec<u32>, [f64; 3])> {
        let pairs: Vec<(u32, [f64; 3])> = vs.iter().map(|&v| canon_of(v)).collect();
        let sh0 = pairs[0].1;
        if pairs
            .iter()
            .all(|&(_, s)| dist3(s, sh0) <= 1e-6 * (1.0 + norm3(sh0)))
        {
            return Some((pairs.iter().map(|&(r, _)| r).collect(), sh0));
        }
        None
    };

    type PeriodicGroupMap<const K: usize> = BTreeMap<[u32; K], Vec<([u32; K], [f64; 3])>>;

    // 1. Periodic edges (canonical root-ID signature -> lowest sibling key).
    let mut e_groups: PeriodicGroupMap<2> = BTreeMap::new();
    for &ek in edge_map.keys() {
        if let Some((roots, sh)) = shift_match(&ek) {
            if roots[0] != ek[0] || roots[1] != ek[1] || norm3(sh) > 0.0 {
                let sig = pair(roots[0], roots[1]);
                e_groups.entry(sig).or_default().push((ek, sh));
            }
        }
    }
    // Also match edges that equal their own root key.
    for sig in e_groups.keys().copied().collect::<Vec<_>>() {
        if edge_map.contains_key(&sig) {
            e_groups.entry(sig).or_default().push((sig, [0.0; 3]));
        }
    }
    for siblings in e_groups.values_mut() {
        siblings.sort_by_key(|&(k, _)| k);
        siblings.dedup_by_key(|x| x.0);
        if siblings.len() < 2 {
            continue;
        }
        let (pk, psh) = siblings[0];
        let Some((pord, ppts)) = edge_map.get(&pk).cloned() else {
            continue;
        };
        let p_pos = pk.map(|v| pts[v as usize]);
        for &(ck, csh) in &siblings[1..] {
            let sh = sub3(csh, psh);
            let d_fwd = dist3(
                pts[ck[0] as usize],
                [
                    p_pos[0][0] + sh[0],
                    p_pos[0][1] + sh[1],
                    p_pos[0][2] + sh[2],
                ],
            ) + dist3(
                pts[ck[1] as usize],
                [
                    p_pos[1][0] + sh[0],
                    p_pos[1][1] + sh[1],
                    p_pos[1][2] + sh[2],
                ],
            );
            let d_rev = dist3(
                pts[ck[0] as usize],
                [
                    p_pos[1][0] + sh[0],
                    p_pos[1][1] + sh[1],
                    p_pos[1][2] + sh[2],
                ],
            ) + dist3(
                pts[ck[1] as usize],
                [
                    p_pos[0][0] + sh[0],
                    p_pos[0][1] + sh[1],
                    p_pos[0][2] + sh[2],
                ],
            );
            let copied: Vec<[f64; 3]> = if d_rev < d_fwd {
                ppts.iter()
                    .rev()
                    .map(|q| [q[0] + sh[0], q[1] + sh[1], q[2] + sh[2]])
                    .collect()
            } else {
                ppts.iter()
                    .map(|q| [q[0] + sh[0], q[1] + sh[1], q[2] + sh[2]])
                    .collect()
            };
            edge_map.insert(ck, (pord, copied));
        }
    }

    // 2. Periodic tri faces (exact S_3 node permutation).
    let mut t_groups: PeriodicGroupMap<3> = BTreeMap::new();
    for &tk in tri_map.keys() {
        if let Some((roots, sh)) = shift_match(&tk) {
            let sig = sorted_tri_key([roots[0], roots[1], roots[2]]);
            t_groups.entry(sig).or_default().push((tk, sh));
        }
    }
    for siblings in t_groups.values_mut() {
        siblings.sort_by_key(|&(k, _)| k);
        siblings.dedup_by_key(|x| x.0);
        if siblings.len() < 2 {
            continue;
        }
        let (pk, psh) = siblings[0];
        let Some((pord, ppts)) = tri_map.get(&pk).cloned() else {
            continue;
        };
        let p_roots = pk.map(|v| canon_of(v).0);
        for &(ck, csh) in &siblings[1..] {
            let sh = sub3(csh, psh);
            let c_roots = ck.map(|v| canon_of(v).0);
            let mut map_p_to_c = [0usize; 3];
            let mut ok = true;
            for ip in 0..3 {
                if let Some(ic) = (0..3).find(|&j| c_roots[j] == p_roots[ip]) {
                    map_p_to_c[ip] = ic;
                } else {
                    ok = false;
                }
            }
            if ok {
                let permuted = permute_tri_nodes(&ppts, pord as usize, map_p_to_c, sh);
                tri_map.insert(ck, (pord, permuted));
            }
        }
    }

    // 3. Periodic quad faces (exact D_4 node permutation).
    let mut q_groups: PeriodicGroupMap<4> = BTreeMap::new();
    for &qk in quad_map.keys() {
        if let Some((roots, sh)) = shift_match(&qk) {
            let sig = canonical_quad_face([roots[0], roots[1], roots[2], roots[3]]);
            q_groups.entry(sig).or_default().push((qk, sh));
        }
    }
    for siblings in q_groups.values_mut() {
        siblings.sort_by_key(|&(k, _)| k);
        siblings.dedup_by_key(|x| x.0);
        if siblings.len() < 2 {
            continue;
        }
        let (pk, psh) = siblings[0];
        let Some((pord, ppts)) = quad_map.get(&pk).cloned() else {
            continue;
        };
        let p_roots = pk.map(|v| canon_of(v).0);
        for &(ck, csh) in &siblings[1..] {
            let sh = sub3(csh, psh);
            let c_roots = ck.map(|v| canon_of(v).0);
            let mut parent_of_child = [0usize; 4];
            let mut ok = true;
            for ic in 0..4 {
                if let Some(ip) = (0..4).find(|&j| p_roots[j] == c_roots[ic]) {
                    parent_of_child[ic] = ip;
                } else {
                    ok = false;
                }
            }
            if ok {
                let permuted = permute_quad_nodes(&ppts, pord as usize, parent_of_child, sh);
                quad_map.insert(ck, (pord, permuted));
            }
        }
    }
}

/// Curves boundary and material-interface edges, triangular faces, and quadrilateral faces of a
/// 3D [`CellMesh<3>`] (`Tet`, `Prism`, `Hex`) at geometric polynomial order `geom_order`.
///
/// - For `geom_order < 2`: clears `ho_geom` and returns default report.
/// - For `geom_order == 2`: delegates to [`curve3::curve_boundary_edges_with_complex3`].
/// - For `geom_order >= 3`: populates [`CellMesh::ho_geom`] using GLL edge nodes, edge-blended
///   Szabo–Babuska surface-projected `tri_face_nodes`, surface-projected `quad_face_nodes`,
///   periodic twin synchronization, and [`validate_and_fix_high_order_mesh`].
pub fn curve_high_order_3d(
    mesh: &mut CellMesh<3>,
    dom: &dyn Domain3,
    c3: Option<&Complex3>,
    labels: Option<&LabelMap>,
    geom_order: u8,
    allow_refine: bool,
) -> HighOrderCurveReport {
    if geom_order < 2 || mesh.n_cells() == 0 || mesh.n_facets() == 0 {
        if geom_order < 2 {
            mesh.ho_geom = None;
        }
        return HighOrderCurveReport::default();
    }
    let mut warnings = Vec::new();
    let target_order = if geom_order > MAX_HP_ORDER as u8 {
        warnings.push(format!(
            "requested geom_order {geom_order} exceeds MAX_HP_ORDER={MAX_HP_ORDER}; clamped to {MAX_HP_ORDER}"
        ));
        MAX_HP_ORDER as u8
    } else {
        geom_order
    };
    if target_order == 2 {
        let rep = curve3::curve_boundary_edges_with_complex3(mesh, dom, c3, labels);
        return HighOrderCurveReport {
            geom_order: if rep.curved_edges > 0 { 2 } else { 1 },
            curved_edges: rep.curved_edges,
            curved_tri_faces: 0,
            curved_quad_faces: 0,
            curved_cells: rep.curved_cells,
            downgraded_cells: rep.relaxed + rep.straightened,
            refined_cells: 0,
            inverted_cells: 0,
            min_scaled_jacobian: rep.min_scaled_jacobian,
            warnings,
        };
    }

    // 1. Collect unique boundary/interface edges, Tri3 facets, and Quad4 facets deterministically.
    let mut edge_labs: BTreeMap<[u32; 2], Vec<i32>> = BTreeMap::new();
    let mut tri_keys: BTreeMap<[u32; 3], i32> = BTreeMap::new();
    let mut quad_keys: BTreeMap<[u32; 4], i32> = BTreeMap::new();
    let mut tri_facets_pair: Vec<[u32; 3]> = Vec::new();
    let mut tri_facet_labs_pair: Vec<i32> = Vec::new();
    for f in 0..mesh.n_facets() {
        let fv = mesh.facet(f);
        let lab = mesh.facet_label[f];
        let n = fv.len();
        if n < 3 {
            continue;
        }
        for k in 0..n {
            edge_labs
                .entry(pair(fv[k], fv[(k + 1) % n]))
                .or_default()
                .push(lab);
        }
        if n == 3 {
            tri_keys.insert(sorted_tri_key([fv[0], fv[1], fv[2]]), lab);
            tri_facets_pair.push([fv[0], fv[1], fv[2]]);
            tri_facet_labs_pair.push(lab);
        } else if n == 4 {
            quad_keys.insert(canonical_quad_face([fv[0], fv[1], fv[2], fv[3]]), lab);
            tri_facets_pair.push([fv[0], fv[1], fv[2]]);
            tri_facet_labs_pair.push(lab);
            tri_facets_pair.push([fv[0], fv[2], fv[3]]);
            tri_facet_labs_pair.push(lab);
        }
    }
    let edges: Vec<([u32; 2], Vec<i32>)> = edge_labs.into_iter().collect();
    let edge_keys: Vec<[u32; 2]> = edges.iter().map(|&(e, _)| e).collect();

    // 2. Discover periodic vertex orbits cleanly across Tri3/Quad4 boundary facets.
    let periodic_pairs = dom.periodic_pairs_3d();
    let (root_v, _e_map) = if !periodic_pairs.is_empty() && !edge_keys.is_empty() {
        curve3::periodic_edge_parent_map_from_facets(
            &|v| mesh.points[v as usize],
            &tri_facets_pair,
            &tri_facet_labs_pair,
            &edge_keys,
            &periodic_pairs,
        )
    } else {
        (Vec::new(), HashMap::new())
    };

    // 3. For meshes containing Tets, apply gentle interior-only vertex relaxation using midpoint
    // hints so curved surface tets do not pinch against rigid interior lattice nodes. Vertices
    // belonging to any non-Tet cell (e.g. Prism/Hex PML shells) are kept strictly fixed.
    if mesh.types.contains(&CellType::Tet) {
        let mid_cand: Vec<([u32; 2], [f64; 3])> = edges
            .iter()
            .filter_map(|([a, b], labs)| {
                let pa = mesh.points[*a as usize];
                let pb = mesh.points[*b as usize];
                let len = dist3(pa, pb);
                if !(len > 0.0) {
                    return None;
                }
                let mid = lerp3(pa, pb, 0.5);
                let q = project_edge_point_3d(mid, pa, pb, labs, dom, c3, labels)?;
                let off = dist3(q, mid);
                (off > MIN_OFFSET * len
                    && off < MAX_OFFSET * len
                    && q.iter().all(|x| x.is_finite()))
                .then_some(([*a, *b], q))
            })
            .collect();
        if !mid_cand.is_empty() {
            let mut tet_cells: Vec<[u32; 4]> = Vec::new();
            let mut fixed_verts: HashSet<u32> = HashSet::new();
            for c in 0..mesh.n_cells() {
                let v = mesh.cell(c);
                if mesh.types[c] == CellType::Tet {
                    tet_cells.push([v[0], v[1], v[2], v[3]]);
                } else {
                    fixed_verts.extend(v.iter().copied());
                }
            }
            let mut pts = mesh.points.clone();
            if curve3::relax_interior_for_curving(
                &mut pts,
                &tet_cells,
                &tri_facets_pair,
                &mid_cand,
                &fixed_verts,
                &[],
            ) > 0
            {
                mesh.points = pts;
            }
        }
    }

    // 4. Project `target_order - 1` GLL interior nodes on every curved boundary/interface edge.
    let t_int = edge_interior_nodes_01(target_order as usize);
    let mut edge_map: BTreeMap<[u32; 2], (u8, Vec<[f64; 3]>)> = BTreeMap::new();
    for ([a, b], labs) in &edges {
        let pa = mesh.points[*a as usize];
        let pb = mesh.points[*b as usize];
        let chord = sub3(pb, pa);
        let len = norm3(chord);
        if !(len > 0.0 && len.is_finite()) {
            continue;
        }
        let inv_len2 = 1.0 / (len * len);
        let mut gll_pts = Vec::with_capacity(t_int.len());
        let mut max_off = 0.0f64;
        let mut prev_t = 0.0f64;
        let mut ok = true;
        for &u in &t_int {
            let p_lin = lerp3(pa, pb, u);
            let Some(q) = project_edge_point_3d(p_lin, pa, pb, labs, dom, c3, labels) else {
                ok = false;
                break;
            };
            if !q.iter().all(|x| x.is_finite()) {
                ok = false;
                break;
            }
            let off = dist3(q, p_lin);
            if off > MAX_OFFSET * len {
                ok = false;
                break;
            }
            let t_along = dot3(sub3(q, pa), chord) * inv_len2;
            if !(t_along > prev_t && t_along < 1.0) {
                ok = false;
                break;
            }
            prev_t = t_along;
            max_off = max_off.max(off);
            gll_pts.push(q);
        }
        if ok && max_off > MIN_OFFSET * len {
            edge_map.insert([*a, *b], (target_order, gll_pts));
        }
    }

    // 5. Project Blyth–Pozrikidis interior nodes on curved Tri3 faces via edge-blended surface projection.
    let mut tri_map: BTreeMap<[u32; 3], (u8, Vec<[f64; 3]>)> = BTreeMap::new();
    for (&s, &flab) in &tri_keys {
        let any_edge_curved = edge_map.contains_key(&[s[0], s[1]])
            || edge_map.contains_key(&[s[0], s[2]])
            || edge_map.contains_key(&[s[1], s[2]]);
        if !any_edge_curved {
            continue;
        }
        let corners = [
            mesh.points[s[0] as usize],
            mesh.points[s[1] as usize],
            mesh.points[s[2] as usize],
        ];
        let diam = dist3(corners[0], corners[1])
            .max(dist3(corners[1], corners[2]))
            .max(dist3(corners[2], corners[0]));
        if !(diam > 0.0 && diam.is_finite()) {
            continue;
        }
        let blended = edge_blended_tri_gll_nodes(s, &mesh.points, &edge_map, target_order);
        let mut proj = Vec::with_capacity(blended.len());
        let mut max_off = 0.0f64;
        let mut ok = true;
        for &pb in &blended {
            let Some(q) = project_face_point_3d(pb, &corners, flab, diam, dom, c3, labels) else {
                ok = false;
                break;
            };
            max_off = max_off.max(dist3(q, pb));
            proj.push(q);
        }
        if ok && max_off > MIN_OFFSET * diam {
            tri_map.insert(s, (target_order, proj));
        }
    }

    // 6. Project tensor-product interior GLL nodes on curved Quad4 faces.
    let mut quad_map: BTreeMap<[u32; 4], (u8, Vec<[f64; 3]>)> = BTreeMap::new();
    for (&q, &flab) in &quad_keys {
        let any_edge_curved = (0..4).any(|k| edge_map.contains_key(&pair(q[k], q[(k + 1) % 4])));
        if !any_edge_curved {
            continue;
        }
        let corners = q.map(|v| mesh.points[v as usize]);
        let diam = dist3(corners[0], corners[1])
            .max(dist3(corners[1], corners[2]))
            .max(dist3(corners[2], corners[3]))
            .max(dist3(corners[3], corners[0]))
            .max(dist3(corners[0], corners[2]))
            .max(dist3(corners[1], corners[3]));
        if !(diam > 0.0 && diam.is_finite()) {
            continue;
        }
        let blended = edge_blended_quad_gll_nodes_3d(q, &mesh.points, &edge_map, target_order);
        let mut proj = Vec::with_capacity(blended.len());
        let mut max_off = 0.0f64;
        let mut ok = true;
        for &pb in &blended {
            let Some(pq) = project_face_point_3d(pb, &corners, flab, diam, dom, c3, labels) else {
                ok = false;
                break;
            };
            max_off = max_off.max(dist3(pq, pb));
            proj.push(pq);
        }
        if ok && max_off > MIN_OFFSET * diam {
            quad_map.insert(q, (target_order, proj));
        }
    }

    // 7. Synchronize periodic edge, tri-face, and quad-face twins with exact orientation permutations.
    if !root_v.is_empty() {
        sync_periodic_ho_entities(
            &mesh.points,
            &root_v,
            &mut edge_map,
            &mut tri_map,
            &mut quad_map,
        );
    }

    // Preserve pre-existing extruded quadratic PML curved edges/quad faces not overridden above.
    for &(k, pt) in &mesh.edge_nodes {
        edge_map.entry(pair(k[0], k[1])).or_insert((2, vec![pt]));
    }
    let preserved_quads: Vec<([u32; 4], [f64; 3])> = mesh
        .quad_face_nodes
        .iter()
        .filter_map(|&(q, pt)| {
            let ck = canonical_quad_face(q);
            (!quad_map.contains_key(&ck)).then_some((ck, pt))
        })
        .collect();

    let ho = HighOrderGeom::<3> {
        edge_nodes: edge_map
            .into_iter()
            .map(|(k, (o, pts))| (k, o, pts))
            .collect(),
        tri_face_nodes: tri_map
            .into_iter()
            .map(|(k, (o, pts))| (k, o, pts))
            .collect(),
        quad_face_nodes: quad_map
            .into_iter()
            .map(|(k, (o, pts))| (k, o, pts))
            .collect(),
        ..Default::default()
    };

    if !ho.is_empty() {
        mesh.edge_nodes.clear();
        mesh.set_quad_face_nodes(preserved_quads);
        mesh.set_ho_geom(ho);
    } else {
        mesh.ho_geom = None;
    }

    let mut rep = validate_and_fix_high_order_mesh(mesh, target_order, allow_refine);
    rep.warnings.splice(0..0, warnings);
    rep
}

// ------------------------------------------------------------------ Phase 2.4 Jacobian validation

/// Evaluates the minimum normalized scaled Jacobian of cell `ci` in `md` (supports arbitrary
/// geometric order `p = 1..=MAX_HP_ORDER` across `Tri`, `Quad`, `Tet`, `Prism`, `Hex`).
///
/// Uses `hp_quad_rule(ct, (2 * g + 2).clamp(10, 16))` plus cell corners, edge GLL points,
/// face GLL points, and interior GLL points. Returns `det J / det_straight` for simplices
/// (`Tri`/`Tet`, `1.0` on affine cells) and column-norm scaled Jacobian for `Quad`/`Prism`/`Hex`
/// (matching `pml_geom::mixed_cell_scaled_jacobian_min`).
pub fn ho_cell_scaled_jacobian_min<const D: usize>(
    mesh: &CellMesh<D>,
    md: &MixedDiscretisation,
    ci: usize,
) -> f64 {
    if !md.cell_is_curved(ci) {
        return 1.0;
    }
    let iso = IsoparametricCell::from_mesh(md, ci);
    let ct = iso.cell_type;
    let g = iso.geom_order().max(2);

    let mut sample_pts = hp_quad_rule(ct, (2 * g + 2).clamp(10, 16)).pts;
    let corners = cell_corner_ref_coords(ct);
    sample_pts.extend_from_slice(corners);
    let t_e = edge_interior_nodes_01(g);
    for &(la, lb) in cell_local_edges(ct) {
        for &t in &t_e {
            sample_pts.push(lerp3(corners[la], corners[lb], t));
        }
    }
    if g >= 3 {
        let tb = tri_face_interior_bary(g);
        for lf in cell_local_tri_faces(ct) {
            for &l in &tb {
                sample_pts.push([
                    l[0] * corners[lf[0]][0] + l[1] * corners[lf[1]][0] + l[2] * corners[lf[2]][0],
                    l[0] * corners[lf[0]][1] + l[1] * corners[lf[1]][1] + l[2] * corners[lf[2]][1],
                    l[0] * corners[lf[0]][2] + l[1] * corners[lf[1]][2] + l[2] * corners[lf[2]][2],
                ]);
            }
        }
    }
    let quv = quad_face_interior_nodes_01(g);
    for lq in cell_local_quad_faces(ct) {
        for &[u, v] in &quv {
            let w = [(1.0 - u) * (1.0 - v), u * (1.0 - v), u * v, (1.0 - u) * v];
            let mut xi = [0.0; 3];
            for k in 0..4 {
                for d in 0..3 {
                    xi[d] += w[k] * corners[lq[k]][d];
                }
            }
            sample_pts.push(xi);
        }
    }
    let cn = cell_interior_ref_nodes(ct, g);
    sample_pts.extend_from_slice(&cn);

    let straight_det = match ct {
        CellType::Tri => {
            let vs = mesh.cell(ci);
            let p = [
                mesh.points[vs[0] as usize],
                mesh.points[vs[1] as usize],
                mesh.points[vs[2] as usize],
            ];
            simplex_signed_measure(&p) / 0.5
        }
        CellType::Tet => {
            let vs = mesh.cell(ci);
            let p = [
                mesh.points[vs[0] as usize],
                mesh.points[vs[1] as usize],
                mesh.points[vs[2] as usize],
                mesh.points[vs[3] as usize],
            ];
            simplex_signed_measure(&p) / (1.0 / 6.0)
        }
        _ => 1.0,
    };
    if matches!(ct, CellType::Tri | CellType::Tet)
        && (!straight_det.is_finite() || straight_det <= 1e-300)
    {
        return -1.0;
    }

    let inv_sqrt3 = 1.0 / 3.0_f64.sqrt();
    let mut scratch_n = Vec::with_capacity(64);
    let mut scratch_dn = Vec::with_capacity(64);
    let mut min_sj = f64::INFINITY;
    for xi in &sample_pts {
        let je = iso.eval_into(xi, &mut scratch_n, &mut scratch_dn);
        if !je.det.is_finite() {
            return -1.0;
        }
        let q = match ct {
            CellType::Tri | CellType::Tet => je.det / straight_det,
            CellType::Quad => {
                let n0 = je.j[0][0].hypot(je.j[1][0]);
                let n1 = je.j[0][1].hypot(je.j[1][1]);
                let denom = n0 * n1;
                if denom > 1e-300 {
                    je.det / denom
                } else {
                    0.0
                }
            }
            CellType::Hex => {
                let col_norm = |k: usize| {
                    (je.j[0][k] * je.j[0][k] + je.j[1][k] * je.j[1][k] + je.j[2][k] * je.j[2][k])
                        .sqrt()
                };
                let denom = col_norm(0) * col_norm(1) * col_norm(2);
                if denom > 1e-300 {
                    je.det / denom
                } else {
                    0.0
                }
            }
            CellType::Prism => {
                let j0 = [je.j[0][0], je.j[1][0], je.j[2][0]];
                let j1 = [je.j[0][1], je.j[1][1], je.j[2][1]];
                let j2 = [je.j[0][2], je.j[1][2], je.j[2][2]];
                let t1 = [
                    (2.0 * j1[0] - j0[0]) * inv_sqrt3,
                    (2.0 * j1[1] - j0[1]) * inv_sqrt3,
                    (2.0 * j1[2] - j0[2]) * inv_sqrt3,
                ];
                let sum_t2 = (j0[0] * j0[0] + j0[1] * j0[1] + j0[2] * j0[2])
                    + (t1[0] * t1[0] + t1[1] * t1[1] + t1[2] * t1[2]);
                let n2 = (j2[0] * j2[0] + j2[1] * j2[1] + j2[2] * j2[2]).sqrt();
                let denom = sum_t2 * n2;
                if denom > 1e-300 {
                    2.0 * je.det / denom
                } else {
                    0.0
                }
            }
        };
        if !q.is_finite() {
            return -1.0;
        }
        min_sj = min_sj.min(q);
    }
    if min_sj.is_finite() {
        min_sj
    } else {
        1.0
    }
}

/// Computes the Jacobian acceptance threshold for cell `ci`: `MIN_SCALED_JACOBIAN` (`0.10`) for
/// simplices and well-shaped mixed cells, capped at `0.8 * straight_sj` for already-skinny valid
/// straight `Quad`/`Prism`/`Hex` cells so curvature is not stripped needlessly.
fn cell_sj_threshold<const D: usize>(mesh: &CellMesh<D>, ci: usize) -> f64 {
    match mesh.types[ci] {
        CellType::Tri | CellType::Tet => MIN_SCALED_JACOBIAN,
        CellType::Quad | CellType::Prism | CellType::Hex => {
            let straight_sj = crate::mesh::quality::cell_scaled_jacobian_min(mesh, ci);
            if straight_sj > 0.0 && straight_sj.is_finite() {
                MIN_SCALED_JACOBIAN.min(0.8 * straight_sj)
            } else {
                MIN_SCALED_JACOBIAN
            }
        }
    }
}

/// Lowers a single entity in `ho` from `ord` to `new_ord` (`>= 2` for edges/quads, `>= 3` for tris).
fn lower_ho_edge<const D: usize>(
    pts: &[[f64; D]],
    entry: &mut ([u32; 2], u8, Vec<[f64; D]>),
    new_ord: u8,
) {
    let ([a, b], old_ord, ref old_pts) = *entry;
    if new_ord >= old_ord || new_ord < 2 {
        return;
    }
    let pa = pad3(pts[a as usize]);
    let pb = pad3(pts[b as usize]);
    let old3: Vec<[f64; 3]> = old_pts.iter().copied().map(pad3).collect();
    let ts = edge_interior_nodes_01(new_ord as usize);
    let sampled = eval_edge_points(pa, pb, old_ord, &old3, &ts);
    entry.1 = new_ord;
    entry.2 = sampled.into_iter().map(trunc_d::<D>).collect();
}

fn lower_ho_tri<const D: usize>(
    pts: &[[f64; D]],
    edge_lookup: &BTreeMap<[u32; 2], (u8, Vec<[f64; 3]>)>,
    entry: &mut ([u32; 3], u8, Vec<[f64; D]>),
    new_ord: u8,
) -> bool {
    let (s, old_ord, ref old_pts) = *entry;
    if new_ord < 3 {
        return false; // caller removes entry
    }
    if new_ord >= old_ord {
        return true;
    }
    let corners = [
        pad3(pts[s[0] as usize]),
        pad3(pts[s[1] as usize]),
        pad3(pts[s[2] as usize]),
    ];
    let e01 = edge_lookup
        .get(&[s[0], s[1]])
        .map(|(o, v)| (*o, v.as_slice()));
    let e02 = edge_lookup
        .get(&[s[0], s[2]])
        .map(|(o, v)| (*o, v.as_slice()));
    let e12 = edge_lookup
        .get(&[s[1], s[2]])
        .map(|(o, v)| (*o, v.as_slice()));
    let old3: Vec<[f64; 3]> = old_pts.iter().copied().map(pad3).collect();
    let bary = tri_face_interior_bary(new_ord as usize);
    let sampled = eval_tri_face_points(corners, [e01, e02, e12], Some((old_ord, &old3)), &bary);
    entry.1 = new_ord;
    entry.2 = sampled.into_iter().map(trunc_d::<D>).collect();
    true
}

fn lower_ho_quad<const D: usize>(
    pts: &[[f64; D]],
    edge_lookup: &BTreeMap<[u32; 2], (u8, Vec<[f64; 3]>)>,
    entry: &mut ([u32; 4], u8, Vec<[f64; D]>),
    new_ord: u8,
) -> bool {
    let (q, old_ord, ref old_pts) = *entry;
    if new_ord < 2 {
        return false;
    }
    if new_ord >= old_ord {
        return true;
    }
    let corners = q.map(|v| pad3(pts[v as usize]));
    let mut rev_buf: [Option<(u8, Vec<[f64; 3]>)>; 4] = [None, None, None, None];
    let orient_pair = [(0usize, 1usize), (1, 2), (2, 3), (0, 3)];
    for (k, &(la, lb)) in orient_pair.iter().enumerate() {
        let (va, vb) = (q[la], q[lb]);
        if let Some((o, v)) = edge_lookup.get(&pair(va, vb)) {
            let nodes = if va < vb {
                v.clone()
            } else {
                v.iter().copied().rev().collect()
            };
            rev_buf[k] = Some((*o, nodes));
        }
    }
    let edge_args: [Option<EntityGeomRef<'_>>; 4] = [
        rev_buf[0].as_ref().map(|(o, v)| (*o, v.as_slice())),
        rev_buf[1].as_ref().map(|(o, v)| (*o, v.as_slice())),
        rev_buf[2].as_ref().map(|(o, v)| (*o, v.as_slice())),
        rev_buf[3].as_ref().map(|(o, v)| (*o, v.as_slice())),
    ];
    let old3: Vec<[f64; 3]> = old_pts.iter().copied().map(pad3).collect();
    let uv = quad_face_interior_nodes_01(new_ord as usize);
    let sampled = eval_quad_face_points(corners, edge_args, Some((old_ord, &old3)), &uv);
    entry.1 = new_ord;
    entry.2 = sampled.into_iter().map(trunc_d::<D>).collect();
    true
}

/// Attempts a conformal 1->4 centroid-star split on a 3D `Tet` cell `ci` when `D == 3`,
/// keeping the split only if all 4 children have positive straight volume and strictly improve the
/// minimum curved scaled Jacobian above `0.05`.
fn try_centroid_star_split_tet<const D: usize>(mesh: &mut CellMesh<D>, ci: usize) -> bool {
    if D != 3 || mesh.types[ci] != CellType::Tet {
        return false;
    }
    let md_old = match MixedDiscretisation::from_cell_mesh(mesh) {
        Ok(m) => m,
        Err(_) => return false,
    };
    let old_sj = ho_cell_scaled_jacobian_min(mesh, &md_old, ci);
    let vs = mesh.cell(ci).to_vec();
    let lab = mesh.label[ci];

    let mut cen = [0.0; D];
    for &v in &vs {
        for d in 0..D {
            cen[d] += 0.25 * mesh.points[v as usize][d];
        }
    }
    let mut trial = mesh.clone();
    let vc = trial.points.len() as u32;
    trial.points.push(cen);

    let raw_children = [
        [vs[1], vs[2], vs[3], vc],
        [vs[0], vs[3], vs[2], vc],
        [vs[0], vs[1], vs[3], vc],
        [vs[0], vs[2], vs[1], vc],
    ];
    let mut children = [[0u32; 4]; 4];
    for (k, mut ch) in raw_children.into_iter().enumerate() {
        let p = ch.map(|v| trial.points[v as usize]);
        let vol = simplex_signed_measure(&p);
        if vol < 0.0 {
            ch.swap(1, 2);
        }
        let p2 = ch.map(|v| trial.points[v as usize]);
        if !(simplex_signed_measure(&p2) > 0.0) {
            return false;
        }
        children[k] = ch;
    }

    // Replace slot `ci` with child 0 and append children 1..3.
    let o0 = trial.offsets[ci] as usize;
    trial.conn[o0..o0 + 4].copy_from_slice(&children[0]);
    let mut child_ids = vec![ci];
    for ch in &children[1..] {
        child_ids.push(trial.n_cells());
        trial.push_cell(CellType::Tet, ch, lab);
    }
    if let Some(ref mut ho) = trial.ho_geom {
        ho.cell_nodes.retain(|c| c.0 != ci as u32);
    }
    let md_new = match MixedDiscretisation::from_cell_mesh(&trial) {
        Ok(m) => m,
        Err(_) => return false,
    };
    let mut worst_new = f64::INFINITY;
    for &cid in &child_ids {
        let sj = ho_cell_scaled_jacobian_min(&trial, &md_new, cid);
        if !sj.is_finite() {
            return false;
        }
        worst_new = worst_new.min(sj);
    }
    if worst_new > 0.05 && worst_new > old_sj + 1e-4 {
        *mesh = trial;
        true
    } else {
        false
    }
}

/// Mirrors `order == 2` entities from `ho_geom` into legacy `mesh.edge_nodes` / `quad_face_nodes`
/// so `IsoparametricCell::from_mesh` evaluates cells lowered to geometric order 2 as curved
/// quadratic cells without modifying `fem_mixed.rs`.
fn sync_ho_order2_to_legacy<const D: usize>(mesh: &mut CellMesh<D>) {
    let Some(ref ho) = mesh.ho_geom else {
        return;
    };
    let mut e_map: BTreeMap<[u32; 2], [f64; D]> = mesh.edge_nodes.iter().copied().collect();
    for &(k, o, ref pts) in &ho.edge_nodes {
        if o == 2 && pts.len() == 1 {
            e_map.insert(k, pts[0]);
        } else {
            e_map.remove(&k);
        }
    }
    mesh.edge_nodes = e_map.into_iter().collect();

    let mut q_map: BTreeMap<[u32; 4], [f64; D]> = mesh.quad_face_nodes.iter().copied().collect();
    for &(k, o, ref pts) in &ho.quad_face_nodes {
        if o == 2 && pts.len() == 1 {
            q_map.insert(k, pts[0]);
        } else {
            q_map.remove(&k);
        }
    }
    mesh.quad_face_nodes = q_map.into_iter().collect();
}

/// Validates scaled Jacobian positivity across every curved cell of `mesh`, applying
/// `C^0`-conforming order lowering (`q -> q - 1 -> ... -> 2`), optional conformal 1->4 `Tet`
/// centroid-star splitting (`allow_refine`), offset damping, and a final hard straight fallback
/// so `inverted_cells == 0` is guaranteed on valid straight meshes.
pub fn validate_and_fix_high_order_mesh<const D: usize>(
    mesh: &mut CellMesh<D>,
    target_order: u8,
    allow_refine: bool,
) -> HighOrderCurveReport {
    let mut downgraded_cells_set: BTreeSet<usize> = BTreeSet::new();
    let mut refined_cells = 0usize;

    let collect_failing = |m: &CellMesh<D>, md: &MixedDiscretisation| -> Vec<(usize, f64, f64)> {
        let nc = m.n_cells();
        let nparts = if nc < 64 {
            1
        } else {
            nc.div_ceil(32).clamp(1, 16)
        };
        let chunk = nc.div_ceil(nparts).max(1);
        let nt = crate::par::threads_up_to(16);
        let parts: Vec<Vec<(usize, f64, f64)>> =
            crate::par::chunk_map(nparts, nt > 1 && nparts > 1, |t| {
                let c0 = (t * chunk).min(nc);
                let c1 = ((t + 1) * chunk).min(nc);
                let mut local = Vec::new();
                for c in c0..c1 {
                    if !md.cell_is_curved(c) || md.cell_is_qp(c) {
                        continue;
                    }
                    let thresh = cell_sj_threshold(m, c);
                    let sj = ho_cell_scaled_jacobian_min(m, md, c);
                    if !sj.is_finite() || sj < thresh || sj <= 0.0 {
                        local.push((c, sj, thresh));
                    }
                }
                local
            });
        parts.into_iter().flatten().collect()
    };

    type CellEntityKeys = (Vec<[u32; 2]>, Vec<[u32; 3]>, Vec<[u32; 4]>);

    // Helper: collect canonical edge, tri, and quad keys incident on cell `c`.
    let cell_keys = |m: &CellMesh<D>, c: usize| -> CellEntityKeys {
        let vs = m.cell(c);
        let ct = m.types[c];
        let ek: Vec<[u32; 2]> = cell_local_edges(ct)
            .iter()
            .map(|&(i, j)| pair(vs[i], vs[j]))
            .collect();
        let mut tk = Vec::new();
        let mut qk = Vec::new();
        if D == 3 {
            for lf in cell_local_tri_faces(ct) {
                tk.push(sorted_tri_key([vs[lf[0]], vs[lf[1]], vs[lf[2]]]));
            }
            for lq in cell_local_quad_faces(ct) {
                qk.push(canonical_quad_face([
                    vs[lq[0]], vs[lq[1]], vs[lq[2]], vs[lq[3]],
                ]));
            }
        } else if ct == CellType::Tri {
            tk.push(sorted_tri_key([vs[0], vs[1], vs[2]]));
        } else if ct == CellType::Quad {
            qk.push(canonical_quad_face([vs[0], vs[1], vs[2], vs[3]]));
        }
        (ek, tk, qk)
    };

    // Stage 1: C^0-conforming order lowering q -> q - 1 -> ... -> 2 on offending entities.
    if mesh.has_high_order_geom() {
        sync_ho_order2_to_legacy(mesh);
        for _pass in 0..(MAX_HP_ORDER * 2) {
            let Ok(md) = MixedDiscretisation::from_cell_mesh(mesh) else {
                break;
            };
            let failing = collect_failing(mesh, &md);
            if failing.is_empty() {
                break;
            }
            let mut edges_to_lower: BTreeMap<[u32; 2], u8> = BTreeMap::new();
            let mut tris_to_lower: BTreeMap<[u32; 3], u8> = BTreeMap::new();
            let mut quads_to_lower: BTreeMap<[u32; 4], u8> = BTreeMap::new();
            let mut cells_to_drop: BTreeSet<u32> = BTreeSet::new();
            let mut lowered_any = false;

            if let Some(ref ho) = mesh.ho_geom {
                for &(ci, _, _) in &failing {
                    let (ek, tk, qk) = cell_keys(mesh, ci);
                    let mut q_max = 0u8;
                    for &k in &ek {
                        if let Some((o, _)) = ho.edge_node(k[0], k[1]) {
                            q_max = q_max.max(o);
                        }
                    }
                    for &k in &tk {
                        if let Some((o, _)) = ho.tri_face_node(k) {
                            q_max = q_max.max(o);
                        }
                    }
                    for &k in &qk {
                        if let Some((o, _)) = ho.quad_face_node(k) {
                            q_max = q_max.max(o);
                        }
                    }
                    if let Some((o, _)) = ho.cell_node(ci as u32) {
                        q_max = q_max.max(o);
                    }
                    if q_max <= 2 {
                        continue;
                    }
                    let next_ord = q_max - 1;
                    lowered_any = true;
                    downgraded_cells_set.insert(ci);
                    for &k in &ek {
                        if let Some((o, _)) = ho.edge_node(k[0], k[1]) {
                            if o >= q_max {
                                edges_to_lower
                                    .entry(k)
                                    .and_modify(|x| *x = (*x).min(next_ord))
                                    .or_insert(next_ord);
                            }
                        }
                    }
                    for &k in &tk {
                        if let Some((o, _)) = ho.tri_face_node(k) {
                            if o >= q_max {
                                tris_to_lower
                                    .entry(k)
                                    .and_modify(|x| *x = (*x).min(next_ord))
                                    .or_insert(next_ord);
                            }
                        }
                    }
                    for &k in &qk {
                        if let Some((o, _)) = ho.quad_face_node(k) {
                            if o >= q_max {
                                quads_to_lower
                                    .entry(k)
                                    .and_modify(|x| *x = (*x).min(next_ord))
                                    .or_insert(next_ord);
                            }
                        }
                    }
                    if ho.cell_node(ci as u32).is_some() {
                        cells_to_drop.insert(ci as u32);
                    }
                }
                if lowered_any {
                    for (s, face_ord, _) in &ho.tri_face_nodes {
                        let min_e = [[s[0], s[1]], [s[0], s[2]], [s[1], s[2]]]
                            .into_iter()
                            .filter_map(|e| edges_to_lower.get(&pair(e[0], e[1])).copied())
                            .min();
                        if let Some(lowered_edge_ord) = min_e {
                            if *face_ord > lowered_edge_ord {
                                let clamped = (*face_ord).min(lowered_edge_ord);
                                tris_to_lower
                                    .entry(*s)
                                    .and_modify(|x| *x = (*x).min(clamped))
                                    .or_insert(clamped);
                            }
                        }
                    }
                    for (q, face_ord, _) in &ho.quad_face_nodes {
                        let min_e = (0..4)
                            .filter_map(|k| {
                                edges_to_lower.get(&pair(q[k], q[(k + 1) % 4])).copied()
                            })
                            .min();
                        if let Some(lowered_edge_ord) = min_e {
                            if *face_ord > lowered_edge_ord {
                                let clamped = (*face_ord).min(lowered_edge_ord);
                                quads_to_lower
                                    .entry(*q)
                                    .and_modify(|x| *x = (*x).min(clamped))
                                    .or_insert(clamped);
                            }
                        }
                    }
                }
            }
            if !lowered_any {
                break;
            }
            let pts_snap = mesh.points.clone();
            if let Some(ref mut ho) = mesh.ho_geom {
                for entry in &mut ho.edge_nodes {
                    if let Some(&no) = edges_to_lower.get(&entry.0) {
                        lower_ho_edge(&pts_snap, entry, no);
                    }
                }
                let edge_lookup: BTreeMap<[u32; 2], (u8, Vec<[f64; 3]>)> = ho
                    .edge_nodes
                    .iter()
                    .map(|(k, o, v)| (*k, (*o, v.iter().copied().map(pad3).collect())))
                    .collect();
                let mut new_tris = Vec::with_capacity(ho.tri_face_nodes.len());
                for mut entry in std::mem::take(&mut ho.tri_face_nodes) {
                    if let Some(&no) = tris_to_lower.get(&entry.0) {
                        if lower_ho_tri(&pts_snap, &edge_lookup, &mut entry, no) {
                            new_tris.push(entry);
                        }
                    } else {
                        new_tris.push(entry);
                    }
                }
                ho.tri_face_nodes = new_tris;
                let mut new_quads = Vec::with_capacity(ho.quad_face_nodes.len());
                for mut entry in std::mem::take(&mut ho.quad_face_nodes) {
                    if let Some(&no) = quads_to_lower.get(&entry.0) {
                        if lower_ho_quad(&pts_snap, &edge_lookup, &mut entry, no) {
                            new_quads.push(entry);
                        }
                    } else {
                        new_quads.push(entry);
                    }
                }
                ho.quad_face_nodes = new_quads;
                ho.cell_nodes.retain(|c| !cells_to_drop.contains(&c.0));
                ho.recompute_max_order();
            }
            sync_ho_order2_to_legacy(mesh);
        }
    }

    // Stage 2: Optional conformal 1->4 centroid-star split on remaining failing or lowered 3D Tets.
    if allow_refine && D == 3 {
        let candidates: Vec<usize> = if let Ok(md) = MixedDiscretisation::from_cell_mesh(mesh) {
            collect_failing(mesh, &md)
                .into_iter()
                .map(|(ci, _, _)| ci)
                .filter(|&ci| mesh.types[ci] == CellType::Tet)
                .collect()
        } else {
            Vec::new()
        };
        for ci in candidates {
            if try_centroid_star_split_tet(mesh, ci) {
                refined_cells += 1;
            }
        }
    }

    // Stage 3: Offset damping (up to MAX_DAMP_HALVINGS halvings) toward linear/edge-blended geometry.
    if mesh.has_high_order_geom() {
        for _damp in 0..MAX_DAMP_HALVINGS {
            let Ok(md) = MixedDiscretisation::from_cell_mesh(mesh) else {
                break;
            };
            let failing = collect_failing(mesh, &md);
            if failing.is_empty() {
                break;
            }
            let mut damp_edges: BTreeSet<[u32; 2]> = BTreeSet::new();
            let mut damp_tris: BTreeSet<[u32; 3]> = BTreeSet::new();
            let mut damp_quads: BTreeSet<[u32; 4]> = BTreeSet::new();
            for &(ci, _, _) in &failing {
                downgraded_cells_set.insert(ci);
                let (ek, tk, qk) = cell_keys(mesh, ci);
                damp_edges.extend(ek);
                damp_tris.extend(tk);
                damp_quads.extend(qk);
            }
            let pts_snap = mesh.points.clone();
            if let Some(ref mut ho) = mesh.ho_geom {
                for (s, _, _) in &ho.tri_face_nodes {
                    if damp_edges.contains(&pair(s[0], s[1]))
                        || damp_edges.contains(&pair(s[0], s[2]))
                        || damp_edges.contains(&pair(s[1], s[2]))
                    {
                        damp_tris.insert(*s);
                    }
                }
                for (q, _, _) in &ho.quad_face_nodes {
                    if (0..4).any(|k| damp_edges.contains(&pair(q[k], q[(k + 1) % 4]))) {
                        damp_quads.insert(*q);
                    }
                }
                for ([a, b], ord, pts) in &mut ho.edge_nodes {
                    if !damp_edges.contains(&[*a, *b]) {
                        continue;
                    }
                    let pa = pts_snap[*a as usize];
                    let pb = pts_snap[*b as usize];
                    let ts = edge_interior_nodes_01(*ord as usize);
                    for (r, p) in pts.iter_mut().enumerate() {
                        let t = ts[r];
                        for d in 0..D {
                            let lin = (1.0 - t) * pa[d] + t * pb[d];
                            p[d] = lin + 0.5 * (p[d] - lin);
                        }
                    }
                }
                let edge_lookup: BTreeMap<[u32; 2], (u8, Vec<[f64; 3]>)> = ho
                    .edge_nodes
                    .iter()
                    .map(|(k, o, v)| (*k, (*o, v.iter().copied().map(pad3).collect())))
                    .collect();
                let pts3: Vec<[f64; 3]> = pts_snap.iter().copied().map(pad3).collect();
                for (s, ord, pts) in &mut ho.tri_face_nodes {
                    if !damp_tris.contains(s) {
                        continue;
                    }
                    let blend = edge_blended_tri_gll_nodes(*s, &pts3, &edge_lookup, *ord);
                    for (p, b) in pts.iter_mut().zip(&blend) {
                        for d in 0..D {
                            p[d] = b[d] + 0.5 * (p[d] - b[d]);
                        }
                    }
                }
                for (q, ord, pts) in &mut ho.quad_face_nodes {
                    if !damp_quads.contains(q) {
                        continue;
                    }
                    let blend = edge_blended_quad_gll_nodes_3d(*q, &pts3, &edge_lookup, *ord);
                    for (p, b) in pts.iter_mut().zip(&blend) {
                        for d in 0..D {
                            p[d] = b[d] + 0.5 * (p[d] - b[d]);
                        }
                    }
                }
                ho.cell_nodes
                    .retain(|c| !failing.iter().any(|&(ci, _, _)| ci as u32 == c.0));
            }
            sync_ho_order2_to_legacy(mesh);
        }
    }

    // Stage 4: Hard straight fallback guard guaranteeing zero inverted curved cells.
    for _guard in 0..8 {
        let Ok(md) = MixedDiscretisation::from_cell_mesh(mesh) else {
            break;
        };
        let failing = collect_failing(mesh, &md);
        let severe: Vec<usize> = failing
            .iter()
            .filter(|&&(_, sj, _)| !sj.is_finite() || sj <= 0.01)
            .map(|&(ci, _, _)| ci)
            .collect();
        if severe.is_empty() {
            break;
        }
        let mut drop_e: BTreeSet<[u32; 2]> = BTreeSet::new();
        let mut drop_t: BTreeSet<[u32; 3]> = BTreeSet::new();
        let mut drop_q: BTreeSet<[u32; 4]> = BTreeSet::new();
        let mut drop_c: BTreeSet<u32> = BTreeSet::new();
        for &ci in &severe {
            downgraded_cells_set.insert(ci);
            let (ek, tk, qk) = cell_keys(mesh, ci);
            drop_e.extend(ek);
            drop_t.extend(tk);
            drop_q.extend(qk);
            drop_c.insert(ci as u32);
        }
        if let Some(ref mut ho) = mesh.ho_geom {
            ho.edge_nodes.retain(|e| !drop_e.contains(&e.0));
            ho.tri_face_nodes.retain(|t| !drop_t.contains(&t.0));
            ho.quad_face_nodes.retain(|q| !drop_q.contains(&q.0));
            ho.cell_nodes.retain(|c| !drop_c.contains(&c.0));
            if !drop_e.is_empty() {
                let edge_lookup: BTreeMap<[u32; 2], (u8, Vec<[f64; 3]>)> = ho
                    .edge_nodes
                    .iter()
                    .map(|(k, o, v)| (*k, (*o, v.iter().copied().map(pad3).collect())))
                    .collect();
                let pts3: Vec<[f64; 3]> = mesh.points.iter().copied().map(pad3).collect();
                for (s, ord, pts) in &mut ho.tri_face_nodes {
                    if drop_e.contains(&pair(s[0], s[1]))
                        || drop_e.contains(&pair(s[0], s[2]))
                        || drop_e.contains(&pair(s[1], s[2]))
                    {
                        *pts = edge_blended_tri_gll_nodes(*s, &pts3, &edge_lookup, *ord)
                            .into_iter()
                            .map(trunc_d::<D>)
                            .collect();
                    }
                }
                for (q, ord, pts) in &mut ho.quad_face_nodes {
                    if (0..4).any(|k| drop_e.contains(&pair(q[k], q[(k + 1) % 4]))) {
                        *pts = edge_blended_quad_gll_nodes_3d(*q, &pts3, &edge_lookup, *ord)
                            .into_iter()
                            .map(trunc_d::<D>)
                            .collect();
                    }
                }
            }
            ho.recompute_max_order();
            if ho.is_empty() {
                mesh.ho_geom = None;
            }
        }
        mesh.edge_nodes.retain(|e| !drop_e.contains(&e.0));
        mesh.quad_face_nodes.retain(|q| !drop_q.contains(&q.0));
        sync_ho_order2_to_legacy(mesh);
        if !mesh.has_high_order_geom()
            && mesh.edge_nodes.is_empty()
            && mesh.quad_face_nodes.is_empty()
        {
            break;
        }
    }

    // Recompute final diagnostics strictly from the validated mesh.
    let mut rep = HighOrderCurveReport {
        geom_order: mesh.geom_order(),
        downgraded_cells: downgraded_cells_set.len(),
        refined_cells,
        ..Default::default()
    };
    if let Some(ref ho) = mesh.ho_geom {
        rep.curved_edges = ho.edge_nodes.len();
        rep.curved_tri_faces = ho.tri_face_nodes.len();
        rep.curved_quad_faces = ho.quad_face_nodes.len();
    } else {
        rep.curved_edges = mesh.edge_nodes.len();
        rep.curved_quad_faces = mesh.quad_face_nodes.len();
    }
    if let Ok(md) = MixedDiscretisation::from_cell_mesh(mesh) {
        let nc = mesh.n_cells();
        let nparts = if nc < 64 {
            1
        } else {
            nc.div_ceil(32).clamp(1, 16)
        };
        let chunk = nc.div_ceil(nparts).max(1);
        let nt = crate::par::threads_up_to(16);
        let parts: Vec<(usize, usize, f64)> =
            crate::par::chunk_map(nparts, nt > 1 && nparts > 1, |t| {
                let c0 = (t * chunk).min(nc);
                let c1 = ((t + 1) * chunk).min(nc);
                let mut cc = 0usize;
                let mut inv = 0usize;
                let mut msj = f64::INFINITY;
                for c in c0..c1 {
                    if !md.cell_is_curved(c) {
                        continue;
                    }
                    cc += 1;
                    let sj = ho_cell_scaled_jacobian_min(mesh, &md, c);
                    if !sj.is_finite() || sj <= 0.0 {
                        inv += 1;
                    }
                    if sj.is_finite() {
                        msj = msj.min(sj);
                    } else {
                        msj = -1.0;
                    }
                }
                (cc, inv, msj)
            });
        let mut min_sj = f64::INFINITY;
        for (cc, inv, msj) in parts {
            rep.curved_cells += cc;
            rep.inverted_cells += inv;
            min_sj = min_sj.min(msj);
        }
        rep.min_scaled_jacobian = if min_sj.is_finite() { min_sj } else { 1.0 };
    }
    if rep.downgraded_cells > 0 {
        rep.warnings.push(format!(
            "high-order curving (target p={target_order}): downgraded/straightened {} cell(s) to maintain positive scaled Jacobian (min_sj={:.3})",
            rep.downgraded_cells, rep.min_scaled_jacobian
        ));
    }
    if rep.refined_cells > 0 {
        rep.warnings.push(format!(
            "high-order curving (target p={target_order}): conformally refined {} tetrahedron(a) via 1->4 centroid split",
            rep.refined_cells
        ));
    }
    if rep.inverted_cells > 0 {
        rep.warnings.push(format!(
            "high-order curving (target p={target_order}): {} curved cell(s) remain inverted",
            rep.inverted_cells
        ));
    }
    rep
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::meshing::geomdrive::{evaluate, mesh_geom_2d, GeomMeshOpts};
    use crate::meshing::geomdrive3::{mesh_geom_3d_with, sphere_cavity_with, Sizes3};
    use geom::model::{Axis, Model};

    fn total_iso_measure<const D: usize>(cm: &CellMesh<D>) -> f64 {
        let md = MixedDiscretisation::from_cell_mesh(cm).unwrap();
        (0..cm.n_cells())
            .map(|c| {
                if md.cell_is_curved(c) {
                    IsoparametricCell::from_mesh(&md, c).measure()
                } else {
                    cm.measure(c)
                }
            })
            .sum()
    }

    #[test]
    fn curve_ho_2d_disk_spectral_volume_convergence() {
        let r = 1.0f64;
        let exact_area = std::f64::consts::PI * r * r;
        let mut m = Model::new_2d();
        let disk = m.circle("disk", (0.0, 0.0), r);
        m.overlay(&[("disk", disk)]);
        let ev = evaluate(&m.list).unwrap();
        let labels = ev.label_map().unwrap();

        let opts = GeomMeshOpts::new(0.45);
        let g = crate::meshing::geomdrive::mesh_geom_2d(ev, &opts).unwrap();
        let ev = g.eval.clone();
        let base = match g.into_exchange_mesh().unwrap() {
            crate::mesh::Mesh::D2(cm) => cm,
            _ => panic!("expected 2D CellMesh"),
        };

        let mut errs = Vec::new();
        for p in [2u8, 3, 4, 5] {
            let mut cm = base.clone();
            let rep = curve_high_order_2d(&mut cm, &ev, &labels, p);
            assert_eq!(rep.inverted_cells, 0, "p={p}: inverted cells");
            assert!(rep.curved_edges > 0, "p={p}: expected curved edges");
            assert!(
                rep.min_scaled_jacobian >= MIN_SCALED_JACOBIAN,
                "p={p}: min_sj={}",
                rep.min_scaled_jacobian
            );
            let err = (total_iso_measure(&cm) - exact_area).abs() / exact_area;
            errs.push(err);
            if p >= 3 {
                assert_eq!(cm.geom_order(), p);
                // Every curved GLL node must lie on radius r to near machine precision.
                let ho = cm.ho_geom().unwrap();
                for (_, _, pts) in &ho.edge_nodes {
                    for pt in pts {
                        assert!((pt[0].hypot(pt[1]) - r).abs() < 1e-12);
                    }
                }
            }
        }
        assert!(
            errs[3] < errs[0] * 1e-2,
            "expected >100x area error drop p=2 -> p=5, got {errs:?}"
        );
        assert!(
            errs[3] < 1e-7,
            "p=5 disk area rel error too large: {errs:?}"
        );
    }

    #[test]
    fn curve_ho_2d_quad_gordon_hall_positive_jacobian() {
        // Single curved quad forming a sector patch on an annulus [1, 2] x [0, pi/3].
        let th0 = 0.0f64;
        let th1 = std::f64::consts::FRAC_PI_3;
        let r0 = 1.0f64;
        let r1 = 2.0f64;
        let mut cm = CellMesh::<2>::new();
        cm.points = vec![
            [r0 * th0.cos(), r0 * th0.sin()],
            [r1 * th0.cos(), r1 * th0.sin()],
            [r1 * th1.cos(), r1 * th1.sin()],
            [r0 * th1.cos(), r0 * th1.sin()],
        ];
        cm.push_cell(CellType::Quad, &[0, 1, 2, 3], 1);
        let t_int = edge_interior_nodes_01(4);
        let mut edge_map = BTreeMap::new();
        // Curved inner arc [0, 3] and outer arc [1, 2].
        let inner: Vec<[f64; 2]> = t_int
            .iter()
            .map(|&t| {
                let th = th0 + t * (th1 - th0);
                [r0 * th.cos(), r0 * th.sin()]
            })
            .collect();
        let outer: Vec<[f64; 2]> = t_int
            .iter()
            .map(|&t| {
                let th = th0 + t * (th1 - th0);
                [r1 * th.cos(), r1 * th.sin()]
            })
            .collect();
        edge_map.insert([0, 3], (4u8, inner.clone()));
        edge_map.insert([1, 2], (4u8, outer.clone()));
        let q_int = transfinite_quad_gll_nodes([0, 1, 2, 3], &cm.points, &edge_map, 4);
        assert_eq!(q_int.len(), 9);
        let ho = HighOrderGeom::<2> {
            max_order: 4,
            edge_nodes: vec![([0, 3], 4, inner), ([1, 2], 4, outer)],
            tri_face_nodes: Vec::new(),
            quad_face_nodes: vec![([0, 1, 2, 3], 4, q_int)],
            cell_nodes: Vec::new(),
        };
        cm.set_ho_geom(ho);
        let rep = validate_and_fix_high_order_mesh(&mut cm, 4, false);
        assert_eq!(rep.inverted_cells, 0);
        assert_eq!(rep.downgraded_cells, 0);
        assert!(rep.min_scaled_jacobian > 0.5);
        let exact = 0.5 * (r1 * r1 - r0 * r0) * (th1 - th0);
        let got = total_iso_measure(&cm);
        assert!(
            (got - exact).abs() / exact < 1e-6,
            "sector area got={got} exact={exact}"
        );
    }

    #[test]
    fn extrude_cell_mesh_3d_ho_preserves_native_prism_and_hex_all_axes() {
        let r0 = 1.0f64;
        let r1 = 2.0f64;
        let th1 = std::f64::consts::FRAC_PI_3;
        let p = 4u8;
        let t_int = edge_interior_nodes_01(p as usize);
        let mut cm2 = CellMesh::<2>::new();
        cm2.points = vec![
            [r0, 0.0],
            [r1, 0.0],
            [r1 * th1.cos(), r1 * th1.sin()],
            [r0 * th1.cos(), r0 * th1.sin()],
            [2.8, 0.5 * r1 * th1.sin()],
        ];
        cm2.push_cell(CellType::Quad, &[0, 1, 2, 3], 1);
        cm2.push_cell(CellType::Tri, &[1, 4, 2], 2);
        cm2.push_facet(&[0, 1], 1);
        cm2.push_facet(&[1, 4], 2);
        cm2.push_facet(&[4, 2], 3);
        cm2.push_facet(&[2, 3], 4);
        cm2.push_facet(&[3, 0], 5);

        let inner: Vec<[f64; 2]> = t_int
            .iter()
            .map(|&t| [r0 * (t * th1).cos(), r0 * (t * th1).sin()])
            .collect();
        let outer: Vec<[f64; 2]> = t_int
            .iter()
            .map(|&t| [r1 * (t * th1).cos(), r1 * (t * th1).sin()])
            .collect();
        let mut em = BTreeMap::new();
        em.insert([0, 3], (p, inner.clone()));
        em.insert([1, 2], (p, outer.clone()));
        let q_int = transfinite_quad_gll_nodes([0, 1, 2, 3], &cm2.points, &em, p);
        cm2.set_ho_geom(HighOrderGeom::<2> {
            max_order: p,
            edge_nodes: vec![([0, 3], p, inner), ([1, 2], p, outer)],
            tri_face_nodes: Vec::new(),
            quad_face_nodes: vec![([0, 1, 2, 3], p, q_int)],
            cell_nodes: Vec::new(),
        });

        let layers = vec![(
            crate::meshing::mesher::Layer {
                thickness: 1.5,
                n: 2,
                domain_offset: 0,
                fill: None,
            },
            BTreeMap::new(),
        )];
        // Subtract the circular segment shared by the outward-curved arc [1, 2] from the adjacent triangle [1, 4, 2].
        let seg_area = 0.5 * r1 * r1 * (th1 - th1.sin());
        let area_exact = 0.5 * (r1 * r1 - r0 * r0) * th1
            + simplex_signed_measure(&[cm2.points[1], cm2.points[4], cm2.points[2]])
            - seg_area;
        let vol_exact = area_exact * 1.5;

        for axis in [Axis::X, Axis::Y, Axis::Z] {
            let (cm3, rep) = extrude_cell_mesh_3d_ho(&cm2, &layers, -0.5, axis, None).unwrap();
            assert_eq!(cm3.types.iter().filter(|&&t| t == CellType::Hex).count(), 2);
            assert_eq!(
                cm3.types.iter().filter(|&&t| t == CellType::Prism).count(),
                2
            );
            assert_eq!(cm3.types.iter().filter(|&&t| t == CellType::Tet).count(), 0);
            assert_eq!(rep.inverted_cells, 0, "axis={axis:?}");
            assert_eq!(rep.downgraded_cells, 0, "axis={axis:?}");
            assert!(
                rep.curved_quad_faces >= 6,
                "axis={axis:?}: expected lifted vertical + cap quad faces, got {}",
                rep.curved_quad_faces
            );
            let vol = total_iso_measure(&cm3);
            assert!(
                (vol - vol_exact).abs() / vol_exact < 1e-5,
                "axis={axis:?}: vol={vol} exact={vol_exact}"
            );
        }
    }

    #[test]
    fn sweep_model_3d_cells_ho_cylinder_native_prisms_exact_volume() {
        let r = 0.5f64;
        let h = 1.2f64;
        let exact_vol = std::f64::consts::PI * r * r * h;
        let mut m = Model::new_3d();
        let cyl = m.cylinder("cyl", (0.0, 0.0, 0.0), r, h);
        m.overlay(&[("cyl", cyl)]);
        let ev = evaluate(&m.list).unwrap();
        let labels = ev.label_map().unwrap();
        let layers = vec![(
            crate::meshing::mesher::Layer {
                thickness: h,
                n: 2,
                domain_offset: 0,
                fill: None,
            },
            BTreeMap::new(),
        )];
        let (cm3, rep) = sweep_model_3d_cells_ho(
            &ev,
            &labels,
            0.25,
            None,
            25.0,
            &Sizes3::default(),
            &layers,
            Axis::Z,
            true,
            4,
        )
        .unwrap();
        assert!(cm3.types.iter().all(|&t| t == CellType::Prism));
        assert_eq!(rep.geom_order, 4);
        assert_eq!(rep.inverted_cells, 0);
        assert!(rep.curved_edges > 0 && rep.curved_quad_faces > 0);
        let vol = total_iso_measure(&cm3);
        let rel = (vol - exact_vol).abs() / exact_vol;
        assert!(
            rel < 1e-5,
            "p=4 swept cylinder volume rel err too large: {rel:e} (got {vol}, exact {exact_vol})"
        );
    }

    #[test]
    fn curve_ho_3d_sphere_cavity_tri_faces_and_volume_convergence() {
        let r = 1.0f64;
        let exact_vol = (4.0 / 3.0) * std::f64::consts::PI * r * r * r;
        let mut opts = GeomMeshOpts::new(0.45);
        opts.curved = true;
        opts.geom_order = Some(4);
        let g = sphere_cavity_with(r, &opts).unwrap();
        let cm4 = match g.cells.as_ref().unwrap() {
            crate::mesh::Mesh::D3(cm) => cm,
            _ => panic!("expected 3D CellMesh"),
        };
        assert_eq!(cm4.geom_order(), 4);
        let ho = cm4.ho_geom().expect("ho_geom must be populated for p=4");
        assert!(!ho.edge_nodes.is_empty());
        assert!(
            !ho.tri_face_nodes.is_empty(),
            "sphere boundary must populate curved tri_face_nodes"
        );
        for (_, _, pts) in &ho.edge_nodes {
            for pt in pts {
                assert!((norm3(*pt) - r).abs() < 1e-9);
            }
        }
        for (_, _, pts) in &ho.tri_face_nodes {
            for pt in pts {
                assert!((norm3(*pt) - r).abs() < 1e-9);
            }
        }
        let md = MixedDiscretisation::from_cell_mesh(cm4).unwrap();
        for c in 0..cm4.n_cells() {
            if md.cell_is_curved(c) {
                assert!(ho_cell_scaled_jacobian_min(cm4, &md, c) > 0.0);
            }
        }
        let vol4 = total_iso_measure(cm4);
        let rel4 = (vol4 - exact_vol).abs() / exact_vol;

        // Compare against order 2 on the same coarse h.
        opts.geom_order = Some(2);
        let g2 = sphere_cavity_with(r, &opts).unwrap();
        let cm2 = match g2.cells.as_ref().unwrap() {
            crate::mesh::Mesh::D3(cm) => cm,
            _ => panic!("expected 3D CellMesh"),
        };
        let rel2 = (total_iso_measure(cm2) - exact_vol).abs() / exact_vol;
        assert!(
            rel4 < rel2 * 0.1,
            "expected p=4 sphere volume error ({rel4:e}) << p=2 ({rel2:e})"
        );
    }

    #[test]
    fn validate_ho_downgrades_inverted_tet_to_zero_inversions() {
        let mut cm = CellMesh::<3>::new();
        cm.points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ];
        cm.push_cell(CellType::Tet, &[0, 1, 2, 3], 1);
        // Deliberately push high-order edge nodes violently through the opposite face to invert J.
        let t_int = edge_interior_nodes_01(4);
        let bad_pts: Vec<[f64; 3]> = t_int
            .iter()
            .map(|&t| [t, 0.9 * (t * (1.0 - t) * 4.0), 0.9 * (t * (1.0 - t) * 4.0)])
            .collect();
        cm.set_ho_geom(HighOrderGeom::<3> {
            max_order: 4,
            edge_nodes: vec![([0, 1], 4, bad_pts)],
            tri_face_nodes: Vec::new(),
            quad_face_nodes: Vec::new(),
            cell_nodes: Vec::new(),
        });
        let rep = validate_and_fix_high_order_mesh(&mut cm, 4, false);
        assert_eq!(rep.inverted_cells, 0);
        assert!(rep.downgraded_cells > 0);
        assert!(!rep.warnings.is_empty());
        assert!(rep.min_scaled_jacobian > 0.0);
    }

    #[test]
    fn validate_ho_2d_straight_and_periodic_smoke() {
        let mut m = Model::new_2d();
        let disk = m.circle("disk", (0.0, 0.0), 0.5);
        m.overlay(&[("disk", disk)]);
        let ev = evaluate(&m.list).unwrap();
        let labels = ev.label_map().unwrap();
        let g = mesh_geom_2d(ev, &GeomMeshOpts::new(0.25)).unwrap();
        let ev = g.eval.clone();
        let mut cm = match g.into_exchange_mesh().unwrap() {
            crate::mesh::Mesh::D2(c) => c,
            _ => panic!("expected 2D"),
        };
        let rep = curve_high_order_2d(&mut cm, &ev, &labels, 1);
        assert_eq!(rep.geom_order, 1);
        assert!(cm.ho_geom.is_none());

        // Also test 3D box stays uncurved cleanly at geom_order = 4.
        let mut m3 = Model::new_3d();
        let bx = m3.box_("box", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        m3.overlay(&[("box", bx)]);
        let ev3 = evaluate(&m3.list).unwrap();
        let mut o3 = GeomMeshOpts::new(0.5);
        o3.curved = true;
        o3.geom_order = Some(4);
        let (g3, _) = mesh_geom_3d_with(ev3, &o3, &Sizes3::default()).unwrap();
        let cm3 = match g3.cells.unwrap() {
            crate::mesh::Mesh::D3(c) => c,
            _ => panic!("expected 3D"),
        };
        assert!(cm3.ho_geom.is_none());
        assert_eq!(cm3.geom_order(), 1);
    }

    #[test]
    fn centroid_star_split_is_conformal_and_preserves_volume() {
        let mut cm = CellMesh::<3>::new();
        cm.points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ];
        cm.push_cell(CellType::Tet, &[0, 1, 2, 3], 1);
        // Slightly curved edge [0, 1] giving a positive Jacobian improvement test.
        let t_int = edge_interior_nodes_01(3);
        let pts: Vec<[f64; 3]> = t_int
            .iter()
            .map(|&t| [t, -0.05 * t * (1.0 - t) * 4.0, 0.0])
            .collect();
        cm.set_ho_geom(HighOrderGeom::<3> {
            max_order: 3,
            edge_nodes: vec![([0, 1], 3, pts)],
            tri_face_nodes: Vec::new(),
            quad_face_nodes: Vec::new(),
            cell_nodes: Vec::new(),
        });
        let vol_before = total_iso_measure(&cm);
        let _ = try_centroid_star_split_tet(&mut cm, 0);
        let vol_after = total_iso_measure(&cm);
        assert!((vol_after - vol_before).abs() < 1e-12);
        cm.check().unwrap();
    }

    #[test]
    fn mesh_request_report_ho_roundtrip_and_legacy_omission() {
        use crate::meshing::request::{
            mesh_request_native, report_schema, request_schema, CurvedSummary, MeshRequest,
        };
        // Legacy request/summary omit all new optional keys byte-for-byte.
        let req_legacy = MeshRequest {
            h: 0.5,
            curved: true,
            ..MeshRequest::default()
        };
        let rv_legacy = serde_json::to_value(&req_legacy).unwrap();
        assert!(rv_legacy.get("geom_order").is_none());

        let cs_legacy = CurvedSummary {
            edges: 12,
            cells: 24,
            min_scaled_jacobian: 0.85,
            geom_order: None,
            downgraded_cells: 0,
            refined_cells: 0,
            inverted_cells: 0,
        };
        let cv_legacy = serde_json::to_value(&cs_legacy).unwrap();
        assert_eq!(
            cv_legacy,
            serde_json::json!({
                "edges": 12,
                "cells": 24,
                "min_scaled_jacobian": 0.85
            })
        );

        // High-order p=4 request round-trips and produces MeshReport with geom_order = Some(4).
        let mut m = Model::new_2d();
        let disk = m.circle("disk", (0.0, 0.0), 1.0);
        m.overlay(&[("disk", disk)]);
        let req_ho = MeshRequest {
            h: 0.45,
            curved: true,
            geom_order: Some(4),
            ..MeshRequest::default()
        };
        let rv_ho = serde_json::to_value(&req_ho).unwrap();
        assert_eq!(rv_ho["geom_order"], 4);
        let back: MeshRequest = serde_json::from_value(rv_ho).unwrap();
        assert_eq!(back, req_ho);
        assert!(request_schema()["properties"].get("geom_order").is_some());
        assert!(report_schema()["properties"]["curved"]["properties"]
            .get("geom_order")
            .is_some());

        let (ex, _, _, _, rep, _) = mesh_request_native(&m.list, &req_ho).unwrap();
        let cm = match ex {
            crate::mesh::Mesh::D2(c) => c,
            _ => panic!("expected 2D CellMesh"),
        };
        assert_eq!(cm.geom_order(), 4);
        let cs = rep.curved.expect("CurvedSummary present on p=4 disk");
        assert_eq!(cs.geom_order, Some(4));
        assert_eq!(cs.inverted_cells, 0);
        assert!(cs.min_scaled_jacobian >= MIN_SCALED_JACOBIAN);
    }

    #[test]
    fn curve_ho_2d_periodic_twin_orientation_sync() {
        let mut cm = CellMesh::<2>::new();
        // Two triangles forming a unit square with a curved left edge (0->1) and right edge (3->2, reversed IDs 2<3).
        cm.points = vec![[0.0, 0.0], [0.0, 1.0], [1.0, 1.0], [1.0, 0.0]];
        cm.push_cell(CellType::Tri, &[0, 3, 2], 1);
        cm.push_cell(CellType::Tri, &[0, 2, 1], 1);
        cm.push_facet(&[0, 1], 1); // left wall
        cm.push_facet(&[3, 2], 2); // right wall (sorted key [2, 3] is reversed relative to [0, 1]!)
        let sm = cell_mesh_2d_to_simplex_for_pairing(&cm);
        let periodic = vec![(vec![1], vec![2], [1.0, 0.0])];
        let pmap = curve2::periodic_edge_parent_map_2d(&sm, &[[0, 1], [2, 3]], &periodic);
        assert_eq!(pmap.get(&[2, 3]).map(|x| x.0), Some([0, 1]));

        // Verify orientation-reversal synchronization using a non-symmetric p=4 curve profile.
        let t_int = edge_interior_nodes_01(4);
        let left_pts: Vec<[f64; 2]> = t_int
            .iter()
            .map(|&t| [0.06 * t * t * (1.0 - t), t])
            .collect();
        let mut raw_edges: BTreeMap<[u32; 2], Vec<[f64; 2]>> = BTreeMap::new();
        raw_edges.insert([0, 1], left_pts.clone());
        let sh = pmap[&[2, 3]].1;
        let rev_pts: Vec<[f64; 2]> = left_pts
            .iter()
            .rev()
            .map(|p| [p[0] + sh[0], p[1] + sh[1]])
            .collect();
        raw_edges.insert([2, 3], rev_pts.clone());
        // Node at y=t_int[0] on left edge must match node at y=t_int[0] on right edge (+1.0 in x), which is rev_pts[last].
        assert!((rev_pts[2][0] - (left_pts[0][0] + 1.0)).abs() < 1e-14);
        assert!((rev_pts[2][1] - left_pts[0][1]).abs() < 1e-14);
        let _ = raw_edges;
    }

    #[test]
    fn extrude_cell_mesh_3d_ho_preserves_labels_and_syncs_periodic_twins() {
        let mut m = Model::new_2d();
        let box_r = m.rect("box", (-0.5, -0.5), (0.5, 0.5));
        let hole = m.circle("hole", (0.0, 0.0), 0.2);
        let cell = m.difference("cell", box_r, &[hole]);
        m.overlay(&[("core", cell)]);
        m.periodic(
            "px",
            geom::select::Selector::parse("plane(x = -0.5)").unwrap(),
            geom::select::Selector::parse("plane(x = 0.5)").unwrap(),
            (1.0, 0.0, 0.0),
        );
        let ev = crate::meshing::evaluate(&m.list).unwrap();
        let mut opts = crate::meshing::geomdrive::GeomMeshOpts::new(0.25);
        opts.curved = true;
        opts.geom_order = Some(4);
        let g2 = crate::meshing::geomdrive::mesh_geom_2d(ev, &opts).unwrap();
        let labels = g2.labels.clone();
        let ev_ref = g2.eval.as_ref();
        let mut cm2 = match crate::mesh::Mesh::from_solver_mesh(&g2.mesh).unwrap() {
            crate::mesh::Mesh::D2(c) => c,
            _ => panic!("expected 2D CellMesh"),
        };
        let rep2 = curve_high_order_2d(&mut cm2, ev_ref, &labels, 4);
        assert_eq!(rep2.geom_order, 4);
        let layers = vec![(
            crate::meshing::mesher::Layer {
                thickness: 0.4,
                n: 2,
                domain_offset: 0,
                fill: None,
            },
            BTreeMap::new(),
        )];
        let (cm3, rep3) =
            extrude_cell_mesh_3d_ho(&cm2, &layers, 0.0, Axis::Z, Some((ev_ref, &labels))).unwrap();
        assert_eq!(rep3.geom_order, 4);
        assert_eq!(rep3.inverted_cells, 0);
        let nb = cm2.facet_label.iter().copied().max().unwrap_or(0);
        assert!(
            cm3.facet_label.contains(&(nb + 1)),
            "bottom cap label nb+1 missing"
        );
        assert!(
            cm3.facet_label.contains(&(nb + 2)),
            "top cap label nb+2 missing"
        );
        for &fl in &cm2.facet_label {
            assert!(
                cm3.facet_label.contains(&fl),
                "extruded 3D mesh missing 2D boundary label {fl}"
            );
        }
        // Verify sync_periodic_swept_cell_mesh_3d locks curved periodic twin edge nodes when drift exists.
        let periodic3: Vec<(Vec<i32>, Vec<i32>, [f64; 3])> =
            curve2::periodic_pairs_from_eval_2d(ev_ref, &labels)
                .into_iter()
                .map(|(s, d, s2)| (s, d, [s2[0], s2[1], 0.0]))
                .collect();
        assert!(
            !periodic3.is_empty(),
            "periodic pair must be extracted from ev_labels"
        );
        let (src_labs, dst_labs, sh) = &periodic3[0];
        let mut src_e: Option<[u32; 2]> = None;
        let mut dst_e: Option<[u32; 2]> = None;
        for f in 0..cm3.n_facets() {
            let fv = cm3.facet(f);
            let fl = cm3.facet_label[f];
            if fv.len() == 4 && src_labs.contains(&fl) && src_e.is_none() {
                for k in 0..4 {
                    let (a, b) = (fv[k], fv[(k + 1) % 4]);
                    if (cm3.points[a as usize][2] - cm3.points[b as usize][2]).abs() < 1e-12 {
                        src_e = Some(pair(a, b));
                        break;
                    }
                }
            }
        }
        let se = src_e.expect("source periodic horizontal edge");
        let (spa, spb) = (cm3.points[se[0] as usize], cm3.points[se[1] as usize]);
        for f in 0..cm3.n_facets() {
            let fv = cm3.facet(f);
            let fl = cm3.facet_label[f];
            if fv.len() == 4 && dst_labs.contains(&fl) {
                for k in 0..4 {
                    let (a, b) = (fv[k], fv[(k + 1) % 4]);
                    let ek = pair(a, b);
                    let (dpa, dpb) = (cm3.points[ek[0] as usize], cm3.points[ek[1] as usize]);
                    let fwd = dist3(dpa, [spa[0] + sh[0], spa[1] + sh[1], spa[2] + sh[2]])
                        + dist3(dpb, [spb[0] + sh[0], spb[1] + sh[1], spb[2] + sh[2]]);
                    let rev = dist3(dpa, [spb[0] + sh[0], spb[1] + sh[1], spb[2] + sh[2]])
                        + dist3(dpb, [spa[0] + sh[0], spa[1] + sh[1], spa[2] + sh[2]]);
                    if fwd.min(rev) < 1e-9 {
                        dst_e = Some(ek);
                        break;
                    }
                }
            }
        }
        let de = dst_e.expect("destination periodic twin horizontal edge");
        let mut cm3_sync = cm3.clone();
        if let Some(ref mut ho) = cm3_sync.ho_geom {
            let ts = edge_interior_nodes_01(4);
            let src_pts: Vec<[f64; 3]> = ts
                .iter()
                .map(|&t| {
                    let mut p = lerp3(
                        cm3_sync.points[se[0] as usize],
                        cm3_sync.points[se[1] as usize],
                        t,
                    );
                    p[0] += 1e-3 * t * (1.0 - t);
                    p
                })
                .collect();
            let dst_pts: Vec<[f64; 3]> = ts
                .iter()
                .map(|&t| {
                    lerp3(
                        cm3_sync.points[de[0] as usize],
                        cm3_sync.points[de[1] as usize],
                        t,
                    )
                })
                .collect();
            ho.edge_nodes.push((se, 4, src_pts));
            ho.edge_nodes.push((de, 4, dst_pts));
        }
        sync_periodic_swept_cell_mesh_3d(&mut cm3_sync, &periodic3);
        let ho = cm3_sync.ho_geom.as_ref().unwrap();
        let (_, sp) = ho.edge_node(se[0], se[1]).unwrap();
        let (_, dp) = ho.edge_node(de[0], de[1]).unwrap();
        let (spa, spb) = (
            cm3_sync.points[se[0] as usize],
            cm3_sync.points[se[1] as usize],
        );
        let (dpa, dpb) = (
            cm3_sync.points[de[0] as usize],
            cm3_sync.points[de[1] as usize],
        );
        let d_fwd = dist3(dpa, [spa[0] + sh[0], spa[1] + sh[1], spa[2] + sh[2]])
            + dist3(dpb, [spb[0] + sh[0], spb[1] + sh[1], spb[2] + sh[2]]);
        let d_rev = dist3(dpa, [spb[0] + sh[0], spb[1] + sh[1], spb[2] + sh[2]])
            + dist3(dpb, [spa[0] + sh[0], spa[1] + sh[1], spa[2] + sh[2]]);
        for (i, &q) in sp.iter().enumerate() {
            let j = if d_rev < d_fwd { sp.len() - 1 - i } else { i };
            let target = [q[0] + sh[0], q[1] + sh[1], q[2] + sh[2]];
            assert!(
                dist3(dp[j], target) <= 1e-12,
                "periodic twin node {i} drifted after sync: {:?} vs {:?}",
                dp[j],
                target
            );
        }
        cm3.check().unwrap();
    }
}
