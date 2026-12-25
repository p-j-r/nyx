//! Curved edges for 3D meshes (ADR 82): the mid-edge geometry nodes that make the tetrahedra around a curved surface quadratic
//! (isoparametric) instead of straight.
//!
//! For every edge of a boundary facet or of a facet between two regions the geometry (`Domain3::project_edge`) says where the midpoint of
//! the edge would lie on the exact surface; if it moves by more than `1e-9` of the edge length (a planar face adds nothing) and by less
//! than a quarter of it, the node is kept and the cells that own the edge become curved. Every standard non-QP curved tetrahedron is
//! certified everywhere via the 20-coefficient tetrahedral Bernstein expansion of its cubic scaled Jacobian `det J(lam) / det_straight`
//! (subdividing 1->8 only on borderline elements where `min_i b_i <= threshold` yet sampled values remain positive); if it fails
//! certification above `MIN_SCALED_JACOBIAN` (`0.10`), incident offsets are halved (up to four times, then straightened) while keeping
//! periodic twins locked together. Barsoum quarter-point (QP) cells intentionally satisfy `det J = 0` at the singular rim and are
//! validated separately via `quad_rule_collapsed(8)` interior quadrature. Everything is decided deterministically (`ADR 11`).

#[cfg(test)]
use crate::fem::quad_rule_collapsed;
use crate::fem::{quad_rule_collapsed_8, CurvedTet};
use crate::fem_mixed::{
    lagrange_ref_nodes, quad_rule_mixed, transfinite_quad_center, IsoparametricCell, LagrangeSpace,
};
use crate::mesh::cells::{CellMesh, CellType};
use crate::mesh::mixed::{cell_local_edges, HEX_QUAD_FACES, PRISM_QUAD_FACES};
use crate::mesh::SimplexMesh;
use crate::meshing::mesher3d::Domain3;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};

/// The curved edges: sorted vertex pair and the position of the mid-edge node.
pub type EdgeNodes = Vec<([u32; 2], [f64; 3])>;

/// What `curve_boundary_edges` did.
#[derive(Clone, Debug, PartialEq)]
pub struct CurveReport {
    /// edges that carry a geometry node in the end
    pub curved_edges: usize,
    /// cells with at least one such edge
    pub curved_cells: usize,
    /// edges whose offset had to be reduced (halved up to four times) to keep their cells valid
    pub relaxed: usize,
    /// edges that had to be made straight again
    pub straightened: usize,
    /// smallest ratio of the Jacobian determinant to the straight cell's over the curved cells (1 when none)
    pub min_scaled_jacobian: f64,
}

impl Default for CurveReport {
    fn default() -> Self {
        CurveReport {
            curved_edges: 0,
            curved_cells: 0,
            relaxed: 0,
            straightened: 0,
            min_scaled_jacobian: 1.0,
        }
    }
}

/// A cell must keep this fraction of its straight Jacobian determinant everywhere.
pub const MIN_SCALED_JACOBIAN: f64 = 0.1;
/// A node that moved by more than this fraction of the edge length is not a surface node but a mismatch of the geometry: ignored.
const MAX_OFFSET: f64 = 0.25;
/// A node that moved by less than this fraction of the edge length is on a plane: ignored.
const MIN_OFFSET: f64 = 1e-9;
const MAX_HALVINGS: u8 = 4;
const MAX_BERNSTEIN_DEPTH: u8 = 5;

const REF_SIMPLEX_VERTS: [[f64; 4]; 4] = [
    [1.0, 0.0, 0.0, 0.0],
    [0.0, 1.0, 0.0, 0.0],
    [0.0, 0.0, 1.0, 0.0],
    [0.0, 0.0, 0.0, 1.0],
];

const TET_FACES: [(usize, usize, usize); 4] = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)];

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn norm(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}
fn pair(a: u32, b: u32) -> [u32; 2] {
    [a.min(b), a.max(b)]
}

const EDGES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

type CurvedEdgeTable = HashMap<[u32; 2], ([u32; 2], [f64; 3])>;

/// Projects boundary/interface facet edges onto `dom` and builds the periodic parent map (`0 ULP` deterministic).
fn collect_curved_candidates(
    pos: &(dyn Fn(u32) -> [f64; 3] + Sync),
    facets: &[[u32; 3]],
    facet_labels: Option<&[i32]>,
    dom: &dyn Domain3,
) -> (EdgeNodes, CurvedEdgeTable) {
    let mut set: BTreeSet<[u32; 2]> = BTreeSet::new();
    for f in facets {
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            set.insert(pair(f[i], f[j]));
        }
    }
    let edges: Vec<[u32; 2]> = set.into_iter().collect();
    const CURVE_CHUNK: usize = 256;
    let mut nodes: Vec<Option<[f64; 3]>> = crate::par::map_chunks(&edges, CURVE_CHUNK, |slice| {
        slice
            .iter()
            .map(|&[a, b]| {
                let (pa, pb) = (pos(a), pos(b));
                let mid = [
                    (pa[0] + pb[0]) / 2.0,
                    (pa[1] + pb[1]) / 2.0,
                    (pa[2] + pb[2]) / 2.0,
                ];
                let len = norm(sub(pb, pa));
                if len == 0.0 {
                    return None;
                }
                let q = dom.classify_and_project_edge(mid, pa, pb)?;
                let off = norm(sub(q, mid));
                (off > MIN_OFFSET * len
                    && off < MAX_OFFSET * len
                    && q.iter().all(|x| x.is_finite()))
                .then_some(q)
            })
            .collect::<Vec<_>>()
    })
    .into_iter()
    .flatten()
    .collect();

    let periodic_pairs = dom.periodic_pairs_3d();
    let periodic_edge_parent = if let (false, Some(labels), false) =
        (periodic_pairs.is_empty(), facet_labels, edges.is_empty())
    {
        let (_, e_map) =
            periodic_edge_parent_map_from_facets(pos, facets, labels, &edges, &periodic_pairs);
        sync_periodic_edge_nodes(&edges, &mut nodes, &e_map);
        e_map
    } else {
        // Sync curved mid-edge projections across axis-aligned periodic boundary faces from parent (lo) to child (hi)
        let periodic_axes = dom.periodic_axes();
        let mut p_map: HashMap<[u32; 2], ([u32; 2], [f64; 3])> = HashMap::new();
        if !periodic_axes.is_empty() && !edges.is_empty() {
            let mut verts: BTreeSet<u32> = BTreeSet::new();
            for &[a, b] in &edges {
                verts.insert(a);
                verts.insert(b);
            }
            let (mut blo, mut bhi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for &v in &verts {
                let p = pos(v);
                for k in 0..3 {
                    blo[k] = blo[k].min(p[k]);
                    bhi[k] = bhi[k].max(p[k]);
                }
            }
            let extent = (0..3)
                .map(|k| bhi[k] - blo[k])
                .fold(0.0f64, f64::max)
                .max(1e-300);
            let tol = 1e-10 * extent;
            let mut per_axis: [Option<(f64, f64)>; 3] = [None; 3];
            for pa in &periodic_axes {
                if pa.axis < 3 && pa.hi > pa.lo {
                    per_axis[pa.axis] = Some((pa.lo, pa.hi));
                }
            }
            let mut v_bits: HashMap<u32, u8> = HashMap::new();
            for &v in &verts {
                let p = pos(v);
                let mut bits = 0u8;
                for (k, slot) in per_axis.iter().enumerate() {
                    if let Some((lo, hi)) = *slot {
                        if (p[k] - lo).abs() <= tol {
                            bits |= 1 << (k + 3);
                        } else if (p[k] - hi).abs() <= tol {
                            bits |= 1 << k;
                        }
                    }
                }
                if bits != 0 {
                    v_bits.insert(v, bits);
                }
            }
            let mut bverts: Vec<(u32, [f64; 3], u8)> =
                v_bits.iter().map(|(&v, &b)| (v, pos(v), b)).collect();
            bverts.sort_by_key(|x| x.0);
            let find_shifted = |v: u32, shift: [f64; 3]| -> Option<u32> {
                let pv = pos(v);
                let target = [pv[0] - shift[0], pv[1] - shift[1], pv[2] - shift[2]];
                bverts
                    .iter()
                    .filter(|(_, p, _)| (0..3).all(|k| (p[k] - target[k]).abs() <= tol))
                    .min_by(|a, b| {
                        norm(sub(a.1, target))
                            .total_cmp(&norm(sub(b.1, target)))
                            .then_with(|| a.0.cmp(&b.0))
                    })
                    .map(|x| x.0)
            };
            let edge_idx: HashMap<[u32; 2], usize> =
                edges.iter().enumerate().map(|(i, &e)| (e, i)).collect();
            for (ei, &[a, b]) in edges.iter().enumerate() {
                let (Some(&ba), Some(&bb)) = (v_bits.get(&a), v_bits.get(&b)) else {
                    continue;
                };
                let child_shared = (ba & bb) & 0b111;
                if child_shared == 0 {
                    continue;
                }
                let mut shift = [0.0; 3];
                for (k, slot) in per_axis.iter().enumerate() {
                    if let Some((lo, hi)) = *slot {
                        if (child_shared & (1 << k)) != 0 {
                            shift[k] = hi - lo;
                        }
                    }
                }
                if let (Some(pa), Some(pb)) = (find_shifted(a, shift), find_shifted(b, shift)) {
                    let pe = pair(pa, pb);
                    if let Some(&pi) = edge_idx.get(&pe) {
                        p_map.insert([a, b], (pe, shift));
                        nodes[ei] =
                            nodes[pi].map(|q| [q[0] + shift[0], q[1] + shift[1], q[2] + shift[2]]);
                    }
                }
            }
        }
        p_map
    };
    let mut cand: EdgeNodes = Vec::new();
    for (e, n) in edges.iter().zip(&nodes) {
        if let Some(q) = n {
            cand.push((*e, *q));
        }
    }
    (cand, periodic_edge_parent)
}

/// Propagates high-curvature boundary mid-edge displacements into adjacent strictly interior vertices
/// whenever a non-QP boundary tet fails 20-coefficient Bernstein certification (`MIN_SCALED_JACOBIAN`).
///
/// Never moves any vertex on `facets`, in `fixed_verts`, or on `qp_edges`, preserving CAD surfaces
/// and periodic boundary walls verbatim. Every accepted interior move strictly improves the worst
/// scaled Jacobian across the vertex's incident star while preserving positive straight volume on
/// every incident tetrahedron. Returns the number of interior vertices moved.
pub fn relax_interior_for_curving(
    pts: &mut [[f64; 3]],
    cells: &[[u32; 4]],
    facets: &[[u32; 3]],
    cand: &EdgeNodes,
    fixed_verts: &HashSet<u32>,
    qp_edges: &[[u32; 2]],
) -> usize {
    if cand.is_empty() || pts.is_empty() || cells.is_empty() {
        return 0;
    }
    let nv = pts.len();
    let qp_set: HashSet<[u32; 2]> = qp_edges.iter().map(|&[a, b]| pair(a, b)).collect();
    let cand_map: HashMap<[u32; 2], [f64; 3]> =
        cand.iter().map(|&(e, q)| (pair(e[0], e[1]), q)).collect();

    // Quick check: do any non-QP curved cells fail Bernstein certification at full curvature?
    let mut failing_cells: Vec<usize> = Vec::new();
    for (ci, c) in cells.iter().enumerate() {
        let mut any_curved = false;
        let mut is_qp = false;
        let v = [
            pts[c[0] as usize],
            pts[c[1] as usize],
            pts[c[2] as usize],
            pts[c[3] as usize],
        ];
        let mut x = CurvedTet::straight(v).x;
        for (k, &(i, j)) in EDGES.iter().enumerate() {
            let pr = pair(c[i], c[j]);
            if qp_set.contains(&pr) {
                is_qp = true;
                break;
            }
            if let Some(&q) = cand_map.get(&pr) {
                x[4 + k] = q;
                any_curved = true;
            }
        }
        if !any_curved || is_qp {
            continue;
        }
        let ct = CurvedTet::new(x);
        if !certify_curved_tet_bernstein(&ct, MIN_SCALED_JACOBIAN).0 {
            failing_cells.push(ci);
        }
    }
    if failing_cells.is_empty() {
        return 0;
    }

    // Lock every boundary/interface/sheet facet vertex, explicitly fixed vertex, and QP edge vertex.
    let mut locked = vec![false; nv];
    for f in facets {
        for &v in f {
            if (v as usize) < nv {
                locked[v as usize] = true;
            }
        }
    }
    for &v in fixed_verts {
        if (v as usize) < nv {
            locked[v as usize] = true;
        }
    }
    for &[a, b] in &qp_set {
        if (a as usize) < nv {
            locked[a as usize] = true;
        }
        if (b as usize) < nv {
            locked[b as usize] = true;
        }
    }

    // Build vertex -> incident cells & vertex -> incident boundary curved-edge displacement vectors.
    let mut v_cells: Vec<Vec<usize>> = vec![Vec::new(); nv];
    let mut orig_det_s: Vec<f64> = Vec::with_capacity(cells.len());
    let mut cell_curved_edges: Vec<[Option<[f64; 3]>; 6]> = Vec::with_capacity(cells.len());
    for (ci, c) in cells.iter().enumerate() {
        let v = [
            pts[c[0] as usize],
            pts[c[1] as usize],
            pts[c[2] as usize],
            pts[c[3] as usize],
        ];
        orig_det_s.push(CurvedTet::straight(v).jacobian(&[0.25; 4]).1);
        let mut cedges = [None; 6];
        for (k, &(i, j)) in EDGES.iter().enumerate() {
            let pr = pair(c[i], c[j]);
            if let Some(&q) = cand_map.get(&pr) {
                cedges[k] = Some(q);
            }
        }
        cell_curved_edges.push(cedges);
        for &vi in c {
            v_cells[vi as usize].push(ci);
        }
    }

    // Collect 2-ring of free interior vertices around failing curved cells (sorted deterministically).
    let mut active_set: BTreeSet<u32> = BTreeSet::new();
    let mut frontier: Vec<u32> = Vec::new();
    for &ci in &failing_cells {
        for &vi in &cells[ci] {
            if !locked[vi as usize] && active_set.insert(vi) {
                frontier.push(vi);
            }
        }
    }
    if active_set.is_empty() {
        return 0;
    }
    // Expand one interior ring so displacement propagates smoothly into neighboring interior tets.
    let ring1 = frontier;
    for v in ring1 {
        for &ci in &v_cells[v as usize] {
            for &u in &cells[ci] {
                if !locked[u as usize] {
                    active_set.insert(u);
                }
            }
        }
    }
    let active_verts: Vec<u32> = active_set.into_iter().collect();
    let orig_pts: Vec<[f64; 3]> = pts.to_vec();

    // Helper: minimum scaled Jacobian across all cells incident to vertex `v` if `pts[v] = cand_p`.
    let eval_star = |v: u32, cand_p: [f64; 3], pts_cur: &[[f64; 3]]| -> Option<f64> {
        let mut worst = f64::INFINITY;
        for &ci in &v_cells[v as usize] {
            let c = cells[ci];
            let mut verts = [
                pts_cur[c[0] as usize],
                pts_cur[c[1] as usize],
                pts_cur[c[2] as usize],
                pts_cur[c[3] as usize],
            ];
            for k in 0..4 {
                if c[k] == v {
                    verts[k] = cand_p;
                }
            }
            let det_s = CurvedTet::straight(verts).jacobian(&[0.25; 4]).1;
            if !det_s.is_finite() || det_s <= 1e-12 * orig_det_s[ci].abs().max(1e-300) {
                return None;
            }
            let cedges = &cell_curved_edges[ci];
            let has_curve = cedges.iter().any(|e| e.is_some());
            let score = if has_curve {
                let mut x = CurvedTet::straight(verts).x;
                for (k, q_opt) in cedges.iter().enumerate() {
                    if let Some(q) = *q_opt {
                        x[4 + k] = q;
                    }
                }
                let ct = CurvedTet::new(x);
                // Fast depth-0 Bernstein lower bound (exact enough for ascent, then certified cleanly)
                let (ok, lb) = certify_curved_tet_bernstein(&ct, MIN_SCALED_JACOBIAN);
                if ok {
                    lb.min(1.0)
                } else {
                    // Use exact vertex/edge sample minimum to provide smooth gradient even when negative
                    let b_min = bernstein_cubic_coeffs(&ct, det_s)
                        .map(|b| b.iter().copied().fold(f64::INFINITY, f64::min))
                        .unwrap_or(-1.0);
                    b_min.min(lb)
                }
            } else {
                // Keep straight neighbor quality bounded via volume ratio relative to original straight tet
                (det_s / orig_det_s[ci].max(1e-300)).min(1.0)
            };
            worst = worst.min(score);
        }
        Some(worst)
    };

    let mut moved_verts: BTreeSet<u32> = BTreeSet::new();
    for _sweep in 0..8 {
        let mut any_improved = false;
        for &v in &active_verts {
            let cur_p = pts[v as usize];
            let Some(mut cur_score) = eval_star(v, cur_p, pts) else {
                continue;
            };
            if cur_score > MIN_SCALED_JACOBIAN + 0.05 {
                continue;
            }

            // Direction 1: curved-displacement propagation from incident curved edges + neighbor interior shifts
            let mut disp_sum = [0.0f64; 3];
            let mut disp_w = 0.0f64;
            let mut lap_sum = [0.0f64; 3];
            let mut nbs: Vec<u32> = Vec::new();
            for &ci in &v_cells[v as usize] {
                let c = cells[ci];
                for &u in &c {
                    if u != v {
                        nbs.push(u);
                    }
                }
                for (k, q_opt) in cell_curved_edges[ci].iter().enumerate() {
                    if let Some(q) = *q_opt {
                        let (i, j) = EDGES[k];
                        let (pa, pb) = (pts[c[i] as usize], pts[c[j] as usize]);
                        let mid = [
                            0.5 * (pa[0] + pb[0]),
                            0.5 * (pa[1] + pb[1]),
                            0.5 * (pa[2] + pb[2]),
                        ];
                        // Weight curved boundary bulge strongly (factor 2.0) to relieve inward curvature compression
                        for d in 0..3 {
                            disp_sum[d] += 2.0 * (q[d] - mid[d]);
                        }
                        disp_w += 2.0;
                    }
                }
            }
            nbs.sort_unstable();
            nbs.dedup();
            for &u in &nbs {
                for d in 0..3 {
                    lap_sum[d] += pts[u as usize][d];
                }
                if !locked[u as usize] {
                    for d in 0..3 {
                        disp_sum[d] += pts[u as usize][d] - orig_pts[u as usize][d];
                    }
                    disp_w += 1.0;
                }
            }

            let mut dirs: Vec<[f64; 3]> = Vec::with_capacity(2);
            if disp_w > 0.0 {
                let target_disp = [
                    orig_pts[v as usize][0] + disp_sum[0] / disp_w,
                    orig_pts[v as usize][1] + disp_sum[1] / disp_w,
                    orig_pts[v as usize][2] + disp_sum[2] / disp_w,
                ];
                dirs.push(sub(target_disp, cur_p));
            }
            if !nbs.is_empty() {
                let inv = 1.0 / (nbs.len() as f64);
                let bary = [lap_sum[0] * inv, lap_sum[1] * inv, lap_sum[2] * inv];
                dirs.push(sub(bary, cur_p));
            }

            let mut best_p = cur_p;
            for dir in dirs {
                if norm(dir) <= 1e-15 {
                    continue;
                }
                for &alpha in &[1.0, 0.5, 0.25, 0.125, 0.0625] {
                    let cand_p = [
                        cur_p[0] + alpha * dir[0],
                        cur_p[1] + alpha * dir[1],
                        cur_p[2] + alpha * dir[2],
                    ];
                    if let Some(sc) = eval_star(v, cand_p, pts) {
                        if sc > cur_score + 1e-6 {
                            cur_score = sc;
                            best_p = cand_p;
                            break;
                        }
                    }
                }
            }
            if best_p != cur_p {
                pts[v as usize] = best_p;
                moved_verts.insert(v);
                any_improved = true;
            }
        }
        if !any_improved {
            break;
        }
    }
    moved_verts.len()
}

/// The core: curved edges for the tetrahedra `cells` with vertex positions `pos`, from the edges of the facets `facets` (boundary
/// facets and facets between regions) and the geometry `dom`. Returns the nodes (sorted by vertex pair) and the report.
pub fn curve_edges(
    pos: &(dyn Fn(u32) -> [f64; 3] + Sync),
    cells: &[[u32; 4]],
    facets: &[[u32; 3]],
    dom: &dyn Domain3,
) -> (EdgeNodes, CurveReport) {
    let (mut cand, periodic_edge_parent) = collect_curved_candidates(pos, facets, None, dom);
    let report =
        relax_edge_nodes_periodic_with_qp(pos, cells, &mut cand, &periodic_edge_parent, &[]);
    (cand, report)
}

/// Validates and relaxes curved mid-edge nodes `nodes` over `cells` via exact 20-coefficient tetrahedral
/// Bernstein certification of cubic `det J / det_straight` against `MIN_SCALED_JACOBIAN` (`0.10`), halving
/// offsets (up to [`MAX_HALVINGS`] = 4 times, then straightening) whenever any incident non-QP cell fails.
pub fn relax_edge_nodes(
    pos: &(dyn Fn(u32) -> [f64; 3] + Sync),
    cells: &[[u32; 4]],
    nodes: &mut EdgeNodes,
) -> CurveReport {
    for (e, _) in nodes.iter_mut() {
        *e = pair(e[0], e[1]);
    }
    nodes.sort_by_key(|(e, _)| *e);
    nodes.dedup_by_key(|(e, _)| *e);
    relax_edge_nodes_periodic_with_qp(pos, cells, nodes, &HashMap::new(), &[])
}

/// Periodic-aware curved edge relaxation excluding cells touching Barsoum quarter-point `qp_edges` from
/// Bernstein positivity (since QP cells satisfy `det J = 0` at the singular rim by design).
pub(crate) fn relax_edge_nodes_periodic_with_qp(
    pos: &(dyn Fn(u32) -> [f64; 3] + Sync),
    cells: &[[u32; 4]],
    cand: &mut EdgeNodes,
    periodic_edge_parent: &HashMap<[u32; 2], ([u32; 2], [f64; 3])>,
    qp_edges: &[[u32; 2]],
) -> CurveReport {
    if cand.is_empty() {
        return CurveReport::default();
    }
    let qp_set: HashSet<[u32; 2]> = qp_edges.iter().map(|&[a, b]| pair(a, b)).collect();
    let index: HashMap<[u32; 2], usize> =
        cand.iter().enumerate().map(|(i, (e, _))| (*e, i)).collect();
    let mut level = vec![0u8; cand.len()];

    // 2. non-QP cells with at least one candidate curved edge, and for each edge its index in `cand`
    let curved_cells: Vec<(usize, [Option<usize>; 6])> = cells
        .iter()
        .enumerate()
        .filter_map(|(ci, c)| {
            let mut ids = [None; 6];
            let mut any = false;
            for (k, &(i, j)) in EDGES.iter().enumerate() {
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

    // 3. Bernstein validity, halving incident edge offsets where a non-QP cell fails `> MIN_SCALED_JACOBIAN`
    let scale_of = |lv: u8| -> f64 {
        if lv > MAX_HALVINGS {
            0.0
        } else {
            0.5f64.powi(lv as i32)
        }
    };
    let cell_cert = |ci: usize, ids: &[Option<usize>; 6], level: &[u8]| -> (bool, f64) {
        let c = cells[ci];
        let v = [pos(c[0]), pos(c[1]), pos(c[2]), pos(c[3])];
        let mut x = CurvedTet::straight(v).x;
        for (k, id) in ids.iter().enumerate() {
            if let Some(e) = *id {
                let s = scale_of(level[e]);
                let (i, j) = EDGES[k];
                for d in 0..3 {
                    let mid = 0.5 * (v[i][d] + v[j][d]);
                    x[4 + k][d] = mid + s * (cand[e].1[d] - mid);
                }
            }
        }
        let ct = CurvedTet::new(x);
        certify_curved_tet_bernstein(&ct, MIN_SCALED_JACOBIAN)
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

    const CERT_CHUNK: usize = 256;
    loop {
        let eval: Vec<(usize, bool, f64)> = crate::par::chunk_map(
            active.len().div_ceil(CERT_CHUNK),
            active.len() > CERT_CHUNK && crate::par::threads() > 1,
            |cid| {
                let c0 = cid * CERT_CHUNK;
                let c1 = (c0 + CERT_CHUNK).min(active.len());
                active[c0..c1]
                    .iter()
                    .map(|&k| {
                        let (ci, ids) = &curved_cells[k];
                        let (ok, sj) = cell_cert(*ci, ids, &level);
                        (k, ok, sj)
                    })
                    .collect::<Vec<_>>()
            },
        )
        .into_iter()
        .flatten()
        .collect();
        let mut failing = Vec::new();
        for (k, ok, sj) in eval {
            cell_sj[k] = sj;
            if !ok {
                failing.push(k);
            }
        }
        if failing.is_empty() {
            break;
        }
        let mut bump: BTreeSet<usize> = BTreeSet::new();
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
            for _sync_pass in 0..4 {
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

    // 4. materialize relaxed edge nodes (keeping periodic child positions shift-identical to parents)
    let mut report = CurveReport::default();
    let mut node_by_idx: Vec<Option<[f64; 3]>> = vec![None; cand.len()];
    for (e, (pr, q)) in cand.iter().enumerate() {
        match level[e] {
            0 => {}
            l if l <= MAX_HALVINGS => report.relaxed += 1,
            _ => report.straightened += 1,
        }
        let s = scale_of(level[e]);
        if s > 0.0 {
            let (pa, pb) = (pos(pr[0]), pos(pr[1]));
            let mid = [
                (pa[0] + pb[0]) / 2.0,
                (pa[1] + pb[1]) / 2.0,
                (pa[2] + pb[2]) / 2.0,
            ];
            node_by_idx[e] = Some([
                mid[0] + s * (q[0] - mid[0]),
                mid[1] + s * (q[1] - mid[1]),
                mid[2] + s * (q[2] - mid[2]),
            ]);
        }
    }
    if !periodic_edge_parent.is_empty() {
        for _sync_pass in 0..4 {
            for (e, (ce, _)) in cand.iter().enumerate() {
                if let Some((pe, shift)) = periodic_edge_parent.get(ce) {
                    if let Some(&pi) = index.get(pe) {
                        node_by_idx[e] = node_by_idx[pi]
                            .map(|qp| [qp[0] + shift[0], qp[1] + shift[1], qp[2] + shift[2]]);
                    }
                }
            }
        }
    }
    let mut out: Vec<([u32; 2], [f64; 3])> = Vec::new();
    let mut kept: HashMap<[u32; 2], ()> = HashMap::new();
    for (e, (pr, _)) in cand.iter().enumerate() {
        if let Some(qn) = node_by_idx[e] {
            out.push((*pr, qn));
            kept.insert(*pr, ());
        }
    }
    report.curved_edges = out.len();
    let mut min_sj = f64::INFINITY;
    let mut n_cells = 0;
    for (k, (_ci, ids)) in curved_cells.iter().enumerate() {
        if ids.iter().flatten().any(|&e| kept.contains_key(&cand[e].0)) {
            n_cells += 1;
            min_sj = min_sj.min(cell_sj[k]);
        }
    }
    report.curved_cells = n_cells;
    report.min_scaled_jacobian = if min_sj.is_finite() { min_sj } else { 1.0 };
    *cand = out;
    report
}

/// Evaluates `det J(lam) / det_s` at the 20 cubic Lagrange nodes on the barycentric sub-tetrahedron `verts`
/// and returns `(bernstein_coeffs, sample_min)`.
fn bernstein_subtet_coeffs(
    ct: &CurvedTet,
    det_s: f64,
    verts: &[[f64; 4]; 4],
) -> Option<([f64; 20], f64)> {
    let eval_bary = |mu: [f64; 4]| -> Option<f64> {
        let mut lam = [0.0; 4];
        for c in 0..4 {
            lam[c] = mu[0] * verts[0][c]
                + mu[1] * verts[1][c]
                + mu[2] * verts[2][c]
                + mu[3] * verts[3][c];
        }
        let ratio = ct.jacobian(&lam).1 / det_s;
        ratio.is_finite().then_some(ratio)
    };
    let mut b = [0.0f64; 20];
    let mut sample_min = f64::INFINITY;

    // 4 vertices: indices 0..4
    for a in 0..4 {
        let v = eval_bary(REF_SIMPLEX_VERTS[a])?;
        b[a] = v;
        sample_min = sample_min.min(v);
    }
    // 12 edge trisections: indices 4..16 (for each edge k in 0..6: 4 + 2*k is b_{2,1}, 4 + 2*k + 1 is b_{1,2})
    for (k, &(i, j)) in EDGES.iter().enumerate() {
        let mut mu21 = [0.0; 4];
        mu21[i] = 2.0 / 3.0;
        mu21[j] = 1.0 / 3.0;
        let mut mu12 = [0.0; 4];
        mu12[i] = 1.0 / 3.0;
        mu12[j] = 2.0 / 3.0;
        let p21 = eval_bary(mu21)?;
        let p12 = eval_bary(mu12)?;
        sample_min = sample_min.min(p21).min(p12);
        b[4 + 2 * k] = 3.0 * p21 - 1.5 * p12 - (5.0 / 6.0) * b[i] + (1.0 / 3.0) * b[j];
        b[4 + 2 * k + 1] = 3.0 * p12 - 1.5 * p21 + (1.0 / 3.0) * b[i] - (5.0 / 6.0) * b[j];
    }
    // Map unordered edge `(u, v)` -> index in `EDGES`
    let edge_slot = |u: usize, v: usize| -> usize {
        let (lo, hi) = (u.min(v), u.max(v));
        EDGES.iter().position(|&e| e == (lo, hi)).unwrap()
    };
    // 4 face centers: indices 16..20
    for (f, &(i, j, k)) in TET_FACES.iter().enumerate() {
        let mut mu = [0.0; 4];
        mu[i] = 1.0 / 3.0;
        mu[j] = 1.0 / 3.0;
        mu[k] = 1.0 / 3.0;
        let p111 = eval_bary(mu)?;
        sample_min = sample_min.min(p111);
        let e_ij = edge_slot(i, j);
        let e_ik = edge_slot(i, k);
        let e_jk = edge_slot(j, k);
        let edge_sum = b[4 + 2 * e_ij]
            + b[4 + 2 * e_ij + 1]
            + b[4 + 2 * e_ik]
            + b[4 + 2 * e_ik + 1]
            + b[4 + 2 * e_jk]
            + b[4 + 2 * e_jk + 1];
        b[16 + f] = (27.0 * p111 - (b[i] + b[j] + b[k]) - 3.0 * edge_sum) / 6.0;
    }
    Some((b, sample_min))
}

/// Result of the pure scalar floating-point gate in `check_bernstein_subtet`.
#[repr(u8)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BernsteinGuardVerdict {
    /// Non-finite input or `sample_min <= threshold`: cell fails certification immediately.
    Reject = 0,
    /// `b_min - margin > threshold` for finite inputs: cell is certified everywhere.
    Certify = 1,
    /// Borderline sub-tetrahedron (`b_min - margin <= threshold < sample_min`): subdivide 1->8.
    Subdivide = 2,
}

/// Returns `true` iff `det_s` is finite and strictly positive.
#[inline]
pub fn bernstein_is_finite_pos_det(det_s: f64) -> bool {
    det_s.is_finite() && det_s > 0.0
}

/// Conservative IEEE-754 safety margin `(32 * f64::EPSILON) * max(b_max_abs, 1.0)`.
#[inline]
pub fn bernstein_margin_f64(b_max_abs: f64) -> f64 {
    (32.0 * f64::EPSILON) * b_max_abs.max(1.0)
}

/// Pure scalar IEEE-754 `f64` decision gate for 20-coefficient tetrahedral Bernstein certification.
#[inline]
pub fn bernstein_scalar_guard(
    b_min: f64,
    b_max_abs: f64,
    sample_min: f64,
    threshold: f64,
) -> (BernsteinGuardVerdict, f64) {
    if !threshold.is_finite()
        || !b_min.is_finite()
        || !b_max_abs.is_finite()
        || !sample_min.is_finite()
    {
        return (BernsteinGuardVerdict::Reject, 0.0);
    }
    // Fast reject: an actual evaluated point inside the sub-tet falls <= threshold
    if sample_min <= threshold {
        return (BernsteinGuardVerdict::Reject, sample_min);
    }
    // Fast certify: convex-hull bound minus IEEE-754 safety margin proves p(lam) >= b_min - margin > threshold everywhere
    let safe_lb = b_min - bernstein_margin_f64(b_max_abs);
    if safe_lb > threshold {
        (BernsteinGuardVerdict::Certify, safe_lb)
    } else {
        (BernsteinGuardVerdict::Subdivide, b_min.min(sample_min))
    }
}

/// Computes the exact 20-coefficient tetrahedral Bernstein expansion of cubic `det J(lam) / det_s` on the
/// reference tetrahedron (vertex control points `0..4`, edge control points `4..16`, face-center control
/// points `16..20`). Returns `None` if `det_s <= 0` or non-finite.
pub fn bernstein_cubic_coeffs(ct: &CurvedTet, det_s: f64) -> Option<[f64; 20]> {
    if !bernstein_is_finite_pos_det(det_s) {
        return None;
    }
    bernstein_subtet_coeffs(ct, det_s, &REF_SIMPLEX_VERTS).map(|(b, _)| b)
}

fn mid_bary(a: [f64; 4], b: [f64; 4]) -> [f64; 4] {
    [
        0.5 * (a[0] + b[0]),
        0.5 * (a[1] + b[1]),
        0.5 * (a[2] + b[2]),
        0.5 * (a[3] + b[3]),
    ]
}

fn check_bernstein_subtet(
    ct: &CurvedTet,
    det_s: f64,
    verts: &[[f64; 4]; 4],
    threshold: f64,
    depth_rem: u8,
) -> (bool, f64) {
    if !threshold.is_finite() {
        return (false, 0.0);
    }
    let Some((b, sample_min)) = bernstein_subtet_coeffs(ct, det_s, verts) else {
        return (false, 0.0);
    };
    let b_min = b.iter().copied().fold(f64::INFINITY, f64::min);
    let b_max_abs = b.iter().copied().fold(0.0_f64, |m, v| m.max(v.abs()));
    match bernstein_scalar_guard(b_min, b_max_abs, sample_min, threshold) {
        (BernsteinGuardVerdict::Reject, lb) => return (false, lb),
        (BernsteinGuardVerdict::Certify, lb) => return (true, lb),
        (BernsteinGuardVerdict::Subdivide, lb) => {
            // Borderline (`b_min - margin <= threshold < sample_min`): subdivide 1 -> 8 ONLY on this sub-tet
            if depth_rem == 0 {
                return (false, lb);
            }
        }
    }
    let [v0, v1, v2, v3] = *verts;
    let m01 = mid_bary(v0, v1);
    let m02 = mid_bary(v0, v2);
    let m03 = mid_bary(v0, v3);
    let m12 = mid_bary(v1, v2);
    let m13 = mid_bary(v1, v3);
    let m23 = mid_bary(v2, v3);
    let children = [
        [v0, m01, m02, m03],
        [m01, v1, m12, m13],
        [m02, m12, v2, m23],
        [m03, m13, m23, v3],
        [m01, m23, m02, m12],
        [m01, m23, m12, m13],
        [m01, m23, m13, m03],
        [m01, m23, m03, m02],
    ];
    let mut worst_lb = f64::INFINITY;
    for child in &children {
        let (ok, lb) = check_bernstein_subtet(ct, det_s, child, threshold, depth_rem - 1);
        if !ok {
            return (false, lb);
        }
        worst_lb = worst_lb.min(lb);
    }
    (true, worst_lb)
}

/// Certifies via the 20-coefficient tetrahedral Bernstein expansion (subdividing 1->8 only on borderline
/// sub-tetrahedra where `min_i b_i <= threshold` while sampled values exceed `threshold`) that
/// `det J(lam) / det_s > threshold` everywhere on `ct`. Returns `(certified, bound)`.
pub fn certify_curved_tet_bernstein(ct: &CurvedTet, threshold: f64) -> (bool, f64) {
    if !threshold.is_finite() {
        return (false, 0.0);
    }
    let v = [ct.x[0], ct.x[1], ct.x[2], ct.x[3]];
    let det_s = CurvedTet::straight(v).jacobian(&[0.25; 4]).1;
    if !bernstein_is_finite_pos_det(det_s) {
        return (false, 0.0);
    }
    check_bernstein_subtet(
        ct,
        det_s,
        &REF_SIMPLEX_VERTS,
        threshold,
        MAX_BERNSTEIN_DEPTH,
    )
}

/// Certified Bernstein lower bound of `det J(lam) / det_straight` over a non-QP [`CurvedTet`] (returning
/// `<= 0.0` for degenerate/inverted cells and a certified strictly positive lower bound for valid cells).
pub fn scaled_jacobian_min_tet(ct: &CurvedTet) -> f64 {
    let v = [ct.x[0], ct.x[1], ct.x[2], ct.x[3]];
    let det_s = CurvedTet::straight(v).jacobian(&[0.25; 4]).1;
    if !bernstein_is_finite_pos_det(det_s) {
        return 0.0;
    }
    let (ok_min, lb_min) = check_bernstein_subtet(
        ct,
        det_s,
        &REF_SIMPLEX_VERTS,
        MIN_SCALED_JACOBIAN,
        MAX_BERNSTEIN_DEPTH,
    );
    if ok_min {
        return lb_min;
    }
    let (ok_pos, lb_pos) =
        check_bernstein_subtet(ct, det_s, &REF_SIMPLEX_VERTS, 0.0, MAX_BERNSTEIN_DEPTH);
    if ok_pos {
        return lb_pos;
    }
    if lb_pos < 0.0 {
        lb_pos
    } else {
        0.0
    }
}

/// The smallest certified ratio of the Jacobian determinant to the straight cell's over cell `c` of a solver
/// mesh via the 20-coefficient tetrahedral Bernstein basis (returning `0.0` when `det_straight <= 0` or on
/// Barsoum quarter-point cells where `det J = 0` at the rim; use [`scaled_jacobian_min_interior_q8`] for QP cells).
pub fn scaled_jacobian_min(mesh: &SimplexMesh, c: usize) -> f64 {
    scaled_jacobian_min_tet(&CurvedTet::new(mesh.cell_geometry_nodes(c)))
}

/// The smallest ratio of the Jacobian determinant to the straight cell's over all 216 interior Gauss points of
/// `quad_rule_collapsed(8)` on cell `c` of a solver mesh (used to validate Barsoum quarter-point singularity cells,
/// where vertex/rim nodes intentionally have `det J = 0`).
pub fn scaled_jacobian_min_interior_q8(mesh: &SimplexMesh, c: usize) -> f64 {
    let ct = CurvedTet::new(mesh.cell_geometry_nodes(c));
    let v = [ct.x[0], ct.x[1], ct.x[2], ct.x[3]];
    let det_s = CurvedTet::straight(v).jacobian(&[0.25; 4]).1;
    if !det_s.is_finite() || det_s <= 0.0 {
        return 0.0;
    }
    let rule = quad_rule_collapsed_8();
    let mut m = f64::INFINITY;
    for l in &rule.lam {
        m = m.min(ct.jacobian(&[l[0], l[1], l[2], l[3]]).1 / det_s);
    }
    m
}

pub(crate) type PeriodicVertexParents = Vec<Option<(u32, [f64; 3])>>;
pub(crate) type PeriodicEdgeParents = HashMap<[u32; 2], ([u32; 2], [f64; 3])>;

fn sync_periodic_edge_nodes(
    edges: &[[u32; 2]],
    nodes: &mut [Option<[f64; 3]>],
    periodic_edge_parent: &PeriodicEdgeParents,
) {
    if periodic_edge_parent.is_empty() {
        return;
    }
    let edge_idx: BTreeMap<[u32; 2], usize> =
        edges.iter().enumerate().map(|(i, &e)| (e, i)).collect();
    for (ci, &ce) in edges.iter().enumerate() {
        if let Some((pe, sh)) = periodic_edge_parent.get(&ce) {
            if let Some(&pi) = edge_idx.get(pe) {
                nodes[ci] = nodes[pi].map(|q| [q[0] + sh[0], q[1] + sh[1], q[2] + sh[2]]);
            }
        }
    }
}

pub(crate) fn periodic_edge_parent_map_from_facets(
    pos: &(dyn Fn(u32) -> [f64; 3] + Sync),
    facets: &[[u32; 3]],
    facet_labels: &[i32],
    target_edges: &[[u32; 2]],
    periodic: &[(Vec<i32>, Vec<i32>, [f64; 3])],
) -> (PeriodicVertexParents, PeriodicEdgeParents) {
    let mut max_vid = 0usize;
    let mut has_v = false;
    let (mut blo, mut bhi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    let mut record_v = |v: u32| {
        has_v = true;
        max_vid = max_vid.max(v as usize + 1);
        let p = pos(v);
        for k in 0..3 {
            blo[k] = blo[k].min(p[k]);
            bhi[k] = bhi[k].max(p[k]);
        }
    };
    for f in facets {
        for &v in f {
            record_v(v);
        }
    }
    for &e in target_edges {
        record_v(e[0]);
        record_v(e[1]);
    }
    let mut edge_map: HashMap<[u32; 2], ([u32; 2], [f64; 3])> = HashMap::new();
    if periodic.is_empty() || !has_v {
        return (vec![None; max_vid], edge_map);
    }

    let extent = (0..3)
        .map(|k| bhi[k] - blo[k])
        .fold(0.0f64, f64::max)
        .max(1e-300);
    let tol = 1e-6 * extent;
    let cell = (4.0 * tol).max(f64::MIN_POSITIVE);
    let clamp_coord = |v: f64| -> i64 {
        let q = (v / cell).floor();
        if q.is_finite() {
            q.clamp(-1e12, 1e12) as i64
        } else {
            0
        }
    };
    let grid_key = |p: [f64; 3]| -> (i64, i64, i64) {
        (clamp_coord(p[0]), clamp_coord(p[1]), clamp_coord(p[2]))
    };

    let mut adj: BTreeMap<u32, Vec<(u32, [f64; 3])>> = BTreeMap::new();
    for (src_labs, dst_labs, shift) in periodic {
        if src_labs.is_empty() || dst_labs.is_empty() {
            continue;
        }
        let src_set: BTreeSet<i32> = src_labs.iter().copied().collect();
        let dst_set: BTreeSet<i32> = dst_labs.iter().copied().collect();
        let mut src_verts = BTreeSet::new();
        let mut dst_verts = BTreeSet::new();
        for (fi, f) in facets.iter().enumerate() {
            let lab = facet_labels.get(fi).copied().unwrap_or(0);
            if src_set.contains(&lab) {
                src_verts.extend(f.iter().copied());
            }
            if dst_set.contains(&lab) {
                dst_verts.extend(f.iter().copied());
            }
        }
        if src_verts.is_empty() || dst_verts.is_empty() {
            continue;
        }
        let mut grid: BTreeMap<(i64, i64, i64), Vec<u32>> = BTreeMap::new();
        for &sv in &src_verts {
            grid.entry(grid_key(pos(sv))).or_default().push(sv);
        }
        for &dv in &dst_verts {
            let pd = pos(dv);
            let target = [pd[0] - shift[0], pd[1] - shift[1], pd[2] - shift[2]];
            let kt = grid_key(target);
            let mut best: Option<(f64, u32)> = None;
            for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        if let Some(bucket) = grid.get(&(kt.0 + dx, kt.1 + dy, kt.2 + dz)) {
                            for &sv in bucket {
                                let ps = pos(sv);
                                if (0..3).all(|k| (ps[k] - target[k]).abs() <= tol) {
                                    let d = norm(sub(ps, target));
                                    if best.is_none_or(|(bd, bv)| d < bd || (d == bd && sv < bv)) {
                                        best = Some((d, sv));
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if let Some((_, sv)) = best {
                if sv != dv {
                    adj.entry(sv).or_default().push((dv, *shift));
                    adj.entry(dv)
                        .or_default()
                        .push((sv, [-shift[0], -shift[1], -shift[2]]));
                }
            }
        }
    }
    for nbs in adj.values_mut() {
        nbs.sort_by_key(|a| a.0);
        nbs.dedup_by_key(|x| x.0);
    }

    let mut visited = vec![false; max_vid];
    let mut orbits: Vec<Vec<(u32, [f64; 3])>> = Vec::new();
    let mut v_orbit: BTreeMap<u32, (usize, [f64; 3])> = BTreeMap::new();
    let mut root_v: PeriodicVertexParents = vec![None; max_vid];

    for root in 0..max_vid {
        let r = root as u32;
        if visited[root] || !adj.contains_key(&r) {
            continue;
        }
        visited[root] = true;
        let mut comp = vec![(r, [0.0; 3])];
        let mut q = VecDeque::from([(r, [0.0; 3])]);
        while let Some((cur, sh_cur)) = q.pop_front() {
            if let Some(nbs) = adj.get(&cur) {
                for &(nb, step) in nbs {
                    if !visited[nb as usize] {
                        let sh_nb = [
                            sh_cur[0] + step[0],
                            sh_cur[1] + step[1],
                            sh_cur[2] + step[2],
                        ];
                        let pr = pos(r);
                        let expected = [pr[0] + sh_nb[0], pr[1] + sh_nb[1], pr[2] + sh_nb[2]];
                        if norm(sub(expected, pos(nb))) <= 1e-4 * extent {
                            visited[nb as usize] = true;
                            comp.push((nb, sh_nb));
                            q.push_back((nb, sh_nb));
                        }
                    }
                }
            }
        }
        if comp.len() >= 2 {
            comp.sort_by_key(|&(v, _)| v);
            let oi = orbits.len();
            let can_root = comp[0].0;
            let sh0 = comp[0].1;
            for (v, sh) in &mut comp {
                *sh = [sh[0] - sh0[0], sh[1] - sh0[1], sh[2] - sh0[2]];
                if *v != can_root {
                    root_v[*v as usize] = Some((can_root, *sh));
                }
                v_orbit.insert(*v, (oi, *sh));
            }
            orbits.push(comp);
        }
    }

    let edge_set: BTreeSet<[u32; 2]> = target_edges.iter().map(|&[a, b]| pair(a, b)).collect();
    let shift_tol = 1e-5 * extent;
    for &ce in &edge_set {
        let (Some(&(oa, sha)), Some(&(ob, shb))) = (v_orbit.get(&ce[0]), v_orbit.get(&ce[1]))
        else {
            continue;
        };
        let mut siblings: Vec<([u32; 2], [f64; 3])> = Vec::new();
        for &(ua, sh_ua) in &orbits[oa] {
            let delta = [sh_ua[0] - sha[0], sh_ua[1] - sha[1], sh_ua[2] - sha[2]];
            let want_b = [shb[0] + delta[0], shb[1] + delta[1], shb[2] + delta[2]];
            let mut best_b: Option<(f64, u32)> = None;
            for &(ub, sh_ub) in &orbits[ob] {
                let d = norm(sub(sh_ub, want_b));
                if d <= shift_tol && best_b.is_none_or(|(bd, bu)| d < bd || (d == bd && ub < bu)) {
                    best_b = Some((d, ub));
                }
            }
            if let Some((_, ub)) = best_b {
                let ek = pair(ua, ub);
                if ua != ub && edge_set.contains(&ek) {
                    siblings.push((ek, sh_ua));
                }
            }
        }
        if siblings.len() >= 2 {
            siblings.sort_by_key(|&(ek, _)| ek);
            siblings.dedup_by_key(|x| x.0);
            let (pe, sh_pe) = siblings[0];
            if pe != ce {
                let sh_to_ce = [sha[0] - sh_pe[0], sha[1] - sh_pe[1], sha[2] - sh_pe[2]];
                edge_map.insert(ce, (pe, sh_to_ce));
            }
        }
    }
    (root_v, edge_map)
}

/// Maps periodic boundary vertices and candidate edges `(child_edge -> (root_parent_edge, shift))`
/// across arbitrary 3D translation pairs `(src_labels, dst_labels, shift)`, resolving multi-pair corner
/// chains transitively to a single canonical parent edge.
pub(crate) fn periodic_edge_parent_map(
    mesh: &SimplexMesh,
    target_edges: &[[u32; 2]],
    periodic: &[(Vec<i32>, Vec<i32>, [f64; 3])],
) -> (PeriodicVertexParents, PeriodicEdgeParents) {
    if periodic.is_empty() || mesh.n_points() == 0 || mesh.dim != 3 {
        return (vec![None; mesh.n_points()], HashMap::new());
    }
    let facets: Vec<[u32; 3]> = (0..mesh.n_facets())
        .map(|f| [mesh.facet(f)[0], mesh.facet(f)[1], mesh.facet(f)[2]])
        .collect();
    periodic_edge_parent_map_from_facets(
        &|v| {
            let p = mesh.point(v as usize);
            [p[0], p[1], p[2]]
        },
        &facets,
        &mesh.facet_labels,
        target_edges,
        periodic,
    )
}

/// Resolves evaluated `PeriodicPair`s to boundary-label tuples `(src_labels, dst_labels, translation)` for 3D meshes.
pub(crate) fn periodic_pairs_from_eval(
    ev: &geom::eval::Evaluated,
    labels: &geom::labels::LabelMap,
) -> Vec<(Vec<i32>, Vec<i32>, [f64; 3])> {
    ev.periodic_pairs()
        .iter()
        .filter(|pp| {
            pp.a.kind == geom::select::EntityKind::Faces
                && pp.b.kind == geom::select::EntityKind::Faces
                && !pp.a.ids.is_empty()
                && !pp.b.ids.is_empty()
        })
        .filter_map(|pp| {
            let mut src: Vec<i32> =
                pp.a.ids
                    .iter()
                    .filter_map(|&f| labels.label_of_edge(f))
                    .collect();
            let mut dst: Vec<i32> =
                pp.b.ids
                    .iter()
                    .filter_map(|&f| labels.label_of_edge(f))
                    .collect();
            src.sort_unstable();
            src.dedup();
            dst.sort_unstable();
            dst.dedup();
            (!src.is_empty() && !dst.is_empty()).then_some((src, dst, pp.translation))
        })
        .collect()
}

/// Projects boundary/interface edge `(pa, pb)` directly onto `Complex3::crease(cid)` or
/// `Complex3::surface_of(fid)` when `c3` carries an analytic curve/surface for the edge (`F2.3`).
/// Returns `Some(Some(q))` when `c3` yields a curved midpoint, `Some(None)` when `c3` proves the
/// edge lies on a straight crease or planar face, and `None` when callers should fall back to `Domain3`.
pub(crate) fn project_edge_from_complex3(
    c3: &geom::complex::Complex3,
    labels: Option<&geom::labels::LabelMap>,
    inc_labels: &[i32],
    mid: [f64; 3],
    pa: [f64; 3],
    pb: [f64; 3],
) -> Option<Option<[f64; 3]>> {
    let len = norm(sub(pb, pa));
    if len <= 0.0 {
        return Some(None);
    }
    let tol = (1e-4 * len).max(c3.tol * 8.0).max(1e-12);
    if let Some(cid) = crate::meshing::geomdrive3::crease_of_edge(c3, pa, pb, tol) {
        if let Some(cr) = c3.crease(cid.0) {
            if cr.min_radius_of_curvature().is_finite() {
                let hit = cr.project(mid);
                if hit.p.iter().all(|x| x.is_finite()) {
                    return Some(Some(hit.p));
                }
            } else {
                // Straight analytic crease: keep mid-edge uncurved.
                return Some(None);
            }
        }
    }
    let labels = labels?;
    // Interior edge of a single surface patch (all incident facets share one boundary label).
    if inc_labels.is_empty() {
        return None;
    }
    let first_lab = inc_labels[0];
    if !inc_labels.iter().all(|&l| l == first_lab) {
        // Edge between distinct face labels not resolved as a curved crease: keep straight.
        return Some(None);
    }
    let fids = crate::meshing::geomdrive3::face_ids_for_label(labels, first_lab);
    if fids.is_empty() {
        return None;
    }
    let mut best: Option<(f64, [f64; 3], bool)> = None;
    for fid in fids {
        let Some(surf) = c3.surface_of(fid.0) else {
            continue;
        };
        let ha = surf.project(pa);
        let hb = surf.project(pb);
        let hm = surf.project(mid);
        let score = ha.dist.max(hb.dist);
        let curved = surf.min_radius_of_curvature().is_some();
        if best.is_none_or(|(bs, _, _)| score < bs) {
            best = Some((score, hm.p, curved));
        }
    }
    if let Some((_, q, curved)) = best {
        if curved && q.iter().all(|x| x.is_finite()) {
            return Some(Some(q));
        }
        return Some(None);
    }
    None
}

fn collect_curved_candidates_with_complex3(
    pos: &(dyn Fn(u32) -> [f64; 3] + Sync),
    facets: &[[u32; 3]],
    facet_labels: &[i32],
    dom: &dyn Domain3,
    c3: &geom::complex::Complex3,
    labels: Option<&geom::labels::LabelMap>,
) -> (EdgeNodes, CurvedEdgeTable) {
    let mut edge_labs: std::collections::BTreeMap<[u32; 2], Vec<i32>> =
        std::collections::BTreeMap::new();
    for (fi, f) in facets.iter().enumerate() {
        let lab = facet_labels.get(fi).copied().unwrap_or(0);
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            edge_labs.entry(pair(f[i], f[j])).or_default().push(lab);
        }
    }
    let edges: Vec<([u32; 2], Vec<i32>)> = edge_labs.into_iter().collect();
    const CURVE_CHUNK: usize = 256;
    let mut nodes: Vec<Option<[f64; 3]>> = crate::par::map_chunks(&edges, CURVE_CHUNK, |slice| {
        slice
            .iter()
            .map(|([a, b], labs)| {
                let (pa, pb) = (pos(*a), pos(*b));
                let mid = [
                    (pa[0] + pb[0]) / 2.0,
                    (pa[1] + pb[1]) / 2.0,
                    (pa[2] + pb[2]) / 2.0,
                ];
                let len = norm(sub(pb, pa));
                if len == 0.0 {
                    return None;
                }
                let q = match project_edge_from_complex3(c3, labels, labs, mid, pa, pb) {
                    Some(opt_q) => opt_q?,
                    None => dom.classify_and_project_edge(mid, pa, pb)?,
                };
                let off = norm(sub(q, mid));
                (off > MIN_OFFSET * len
                    && off < MAX_OFFSET * len
                    && q.iter().all(|x| x.is_finite()))
                .then_some(q)
            })
            .collect::<Vec<_>>()
    })
    .into_iter()
    .flatten()
    .collect();
    let edge_keys: Vec<[u32; 2]> = edges.iter().map(|&(e, _)| e).collect();
    let periodic_pairs = dom.periodic_pairs_3d();
    let periodic_edge_parent = if !periodic_pairs.is_empty() && !edge_keys.is_empty() {
        let (_, e_map) = periodic_edge_parent_map_from_facets(
            pos,
            facets,
            facet_labels,
            &edge_keys,
            &periodic_pairs,
        );
        sync_periodic_edge_nodes(&edge_keys, &mut nodes, &e_map);
        e_map
    } else {
        HashMap::new()
    };
    let mut cand: EdgeNodes = Vec::new();
    for ((e, _), n) in edges.iter().zip(&nodes) {
        if let Some(q) = n {
            cand.push((*e, *q));
        }
    }
    (cand, periodic_edge_parent)
}

/// Evaluates minimum scaled Jacobian of any 3D cell (`Tet`, `Prism`, `Hex`) with candidate
/// mid-edge positions `edge_pos`, returning `(certified_above_min, min_scaled_jacobian)`.
fn mixed_cell_cert_with_edges(
    mesh: &CellMesh<3>,
    pts: &[[f64; 3]],
    ci: usize,
    edge_pos: &dyn Fn(u32, u32) -> Option<[f64; 3]>,
) -> (bool, f64) {
    let ct = mesh.types[ci];
    let vs = mesh.cell(ci);
    if ct == CellType::Tet {
        let v = [
            pts[vs[0] as usize],
            pts[vs[1] as usize],
            pts[vs[2] as usize],
            pts[vs[3] as usize],
        ];
        let mut x = CurvedTet::straight(v).x;
        let mut any = false;
        for (k, &(i, j)) in EDGES.iter().enumerate() {
            if let Some(q) = edge_pos(vs[i], vs[j]) {
                x[4 + k] = q;
                any = true;
            }
        }
        if !any {
            return (true, 1.0);
        }
        let ct_tet = CurvedTet::new(x);
        return certify_curved_tet_bernstein(&ct_tet, MIN_SCALED_JACOBIAN);
    }

    let le = cell_local_edges(ct);
    let corners: Vec<[f64; 3]> = vs.iter().map(|&v| pts[v as usize]).collect();
    let mut nodes = corners.clone();
    let mut edge_pts = Vec::with_capacity(le.len());
    let mut any_curved = false;
    for &(i, j) in le {
        let p = if let Some(q) = edge_pos(vs[i], vs[j]) {
            any_curved = true;
            q
        } else {
            let (a, b) = (corners[i], corners[j]);
            [
                0.5 * (a[0] + b[0]),
                0.5 * (a[1] + b[1]),
                0.5 * (a[2] + b[2]),
            ]
        };
        edge_pts.push(p);
        nodes.push(p);
    }

    let qf_list: &[[usize; 4]] = match ct {
        CellType::Prism => &PRISM_QUAD_FACES,
        CellType::Hex => &HEX_QUAD_FACES,
        _ => &[],
    };
    let mut has_qfn = false;
    if !mesh.quad_face_nodes.is_empty() {
        for qf in qf_list {
            let q = [vs[qf[0]], vs[qf[1]], vs[qf[2]], vs[qf[3]]];
            if mesh.quad_face_node(q).is_some() {
                has_qfn = true;
                break;
            }
        }
    }
    if !any_curved && !has_qfn {
        let mut tmp = CellMesh::<3>::new();
        tmp.points = corners;
        let local_vs: Vec<u32> = (0..vs.len() as u32).collect();
        tmp.push_cell(ct, &local_vs, mesh.label[ci]);
        let sj = crate::mesh::quality::cell_scaled_jacobian_min(&tmp, 0);
        return (sj.is_finite() && sj > MIN_SCALED_JACOBIAN, sj);
    }

    let geom_space = if has_qfn {
        LagrangeSpace::Order2Tensor
    } else {
        LagrangeSpace::Order2Serendipity
    };
    if geom_space == LagrangeSpace::Order2Tensor {
        match ct {
            CellType::Prism => {
                let q_edges = [[0usize, 7, 3, 6], [2, 8, 5, 7], [1, 6, 4, 8]];
                for (lq, qf) in PRISM_QUAD_FACES.iter().enumerate() {
                    let q = [vs[qf[0]], vs[qf[1]], vs[qf[2]], vs[qf[3]]];
                    let p = mesh.quad_face_node(q).unwrap_or_else(|| {
                        let c4 = qf.map(|idx| corners[idx]);
                        let m4 = q_edges[lq].map(|ei| edge_pts[ei]);
                        transfinite_quad_center(c4, m4)
                    });
                    nodes.push(p);
                }
            }
            CellType::Hex => {
                let q_edges = [
                    [0usize, 3, 2, 1],
                    [4, 5, 6, 7],
                    [0, 9, 4, 8],
                    [1, 10, 5, 9],
                    [2, 11, 6, 10],
                    [3, 8, 7, 11],
                ];
                for (lq, qf) in HEX_QUAD_FACES.iter().enumerate() {
                    let q = [vs[qf[0]], vs[qf[1]], vs[qf[2]], vs[qf[3]]];
                    let p = mesh.quad_face_node(q).unwrap_or_else(|| {
                        let c4 = qf.map(|idx| corners[idx]);
                        let m4 = q_edges[lq].map(|ei| edge_pts[ei]);
                        transfinite_quad_center(c4, m4)
                    });
                    nodes.push(p);
                }
                let sum_c = corners.iter().fold([0.0; 3], |acc, p| {
                    [acc[0] + p[0], acc[1] + p[1], acc[2] + p[2]]
                });
                nodes.push([sum_c[0] / 8.0, sum_c[1] / 8.0, sum_c[2] / 8.0]);
            }
            _ => {}
        }
    }

    let iso = IsoparametricCell {
        cell_type: ct,
        geom_space,
        curved: true,
        nodes,
        ho: None,
    };
    let mut eval_pts = lagrange_ref_nodes(ct, LagrangeSpace::Order2Tensor);
    let qrule = quad_rule_mixed(ct, 4);
    eval_pts.extend_from_slice(&qrule.pts);
    let mut scratch_n = Vec::with_capacity(27);
    let mut scratch_dn = Vec::with_capacity(27);
    let inv_sqrt3 = 1.0 / 3.0_f64.sqrt();
    let mut min_q = f64::INFINITY;

    for xi in &eval_pts {
        let je = iso.eval_into(xi, &mut scratch_n, &mut scratch_dn);
        if !je.det.is_finite() {
            return (false, -1.0);
        }
        let q = match ct {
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
            _ => 1.0,
        };
        min_q = min_q.min(q);
    }
    let sj = if min_q.is_finite() { min_q } else { 0.0 };
    (sj > MIN_SCALED_JACOBIAN, sj)
}

/// Propagates CAD curvature from outer boundary edges inward along parallel BL `Prism` stacks
/// whenever the chord sagitta is comparable to the first thin prism layer thickness.
fn propagate_bl_prism_stack_curvature(
    mesh: &CellMesh<3>,
    pts: &[[f64; 3]],
    facet_edges: &BTreeSet<[u32; 2]>,
    cand: &mut EdgeNodes,
) {
    if cand.is_empty() || !mesh.types.contains(&CellType::Prism) {
        return;
    }
    // Map directed horizontal edge [a, b] of a Prism -> opposite parallel edge [a', b'] + prism height.
    let mut prism_edge_step: BTreeMap<[u32; 2], Vec<([u32; 2], f64)>> = BTreeMap::new();
    let mut tet_edge_max_h: BTreeMap<[u32; 2], f64> = BTreeMap::new();
    for ci in 0..mesh.n_cells() {
        let vs = mesh.cell(ci);
        match mesh.types[ci] {
            CellType::Prism => {
                for &(i, j) in &[(0usize, 1usize), (1, 2), (2, 0)] {
                    let (a0, b0) = (vs[i], vs[j]);
                    let (a1, b1) = (vs[i + 3], vs[j + 3]);
                    let h = 0.5
                        * (norm(sub(pts[a1 as usize], pts[a0 as usize]))
                            + norm(sub(pts[b1 as usize], pts[b0 as usize])));
                    prism_edge_step
                        .entry(pair(a0, b0))
                        .or_default()
                        .push((pair(a1, b1), h));
                    prism_edge_step
                        .entry(pair(a1, b1))
                        .or_default()
                        .push((pair(a0, b0), h));
                }
            }
            CellType::Tet => {
                let mut max_e = 0.0_f64;
                for &(i, j) in &EDGES {
                    max_e = max_e.max(norm(sub(pts[vs[j] as usize], pts[vs[i] as usize])));
                }
                for &(i, j) in &EDGES {
                    let k = pair(vs[i], vs[j]);
                    let entry = tet_edge_max_h.entry(k).or_insert(0.0);
                    *entry = entry.max(max_e);
                }
            }
            _ => {}
        }
    }

    let cand_map: BTreeMap<[u32; 2], [f64; 3]> = cand.iter().copied().collect();
    let mut extra: BTreeMap<[u32; 2], [f64; 3]> = BTreeMap::new();

    for &(e0, q0) in cand.iter() {
        let (pa0, pb0) = (pts[e0[0] as usize], pts[e0[1] as usize]);
        let mid0 = [
            0.5 * (pa0[0] + pb0[0]),
            0.5 * (pa0[1] + pb0[1]),
            0.5 * (pa0[2] + pb0[2]),
        ];
        let delta = sub(q0, mid0);
        let d_norm = norm(delta);
        if !(d_norm > 0.0 && d_norm.is_finite()) {
            continue;
        }

        // Walk the unique interior prism chain from `e0`.
        let mut chain: Vec<([u32; 2], f64)> = Vec::new();
        let mut visited: BTreeSet<[u32; 2]> = BTreeSet::new();
        visited.insert(e0);
        let mut cur = e0;
        let mut h_first = None;
        while let Some(steps) = prism_edge_step.get(&cur) {
            let next_opt = steps
                .iter()
                .find(|&&(ne, _)| !visited.contains(&ne) && !facet_edges.contains(&ne));
            let Some(&(next_e, h_step)) = next_opt else {
                break;
            };
            if h_first.is_none() {
                h_first = Some(h_step);
            }
            visited.insert(next_e);
            chain.push((next_e, h_step));
            cur = next_e;
        }
        let Some(h0) = h_first else {
            continue;
        };
        if d_norm < 0.20 * h0 || chain.is_empty() {
            continue;
        }
        let h_stack: f64 = chain.iter().map(|&(_, h)| h).sum();
        let h_core = tet_edge_max_h.get(&cur).copied().unwrap_or(0.0);
        let decay_span = if h_stack < 4.0 * d_norm && h_core > 0.0 {
            h_stack + 0.5 * h_core
        } else {
            h_stack
        };
        if !(decay_span > 0.0) {
            continue;
        }
        let mut cum = 0.0;
        let last_idx = chain.len() - 1;
        for (idx, &(ek, hk)) in chain.iter().enumerate() {
            cum += hk;
            if cand_map.contains_key(&ek) {
                continue;
            }
            // Keep the Tet-interface edge straight when the prism stack itself easily absorbs the sagitta.
            if idx == last_idx && h_stack >= 4.0 * d_norm {
                continue;
            }
            let w = (1.0 - cum / decay_span).clamp(0.0, 1.0);
            if w <= 1e-6 {
                continue;
            }
            let (pa, pb) = (pts[ek[0] as usize], pts[ek[1] as usize]);
            let mid = [
                0.5 * (pa[0] + pb[0]),
                0.5 * (pa[1] + pb[1]),
                0.5 * (pa[2] + pb[2]),
            ];
            let len = norm(sub(pb, pa));
            let off = w * d_norm;
            if len > 0.0 && off > MIN_OFFSET * len && off < MAX_OFFSET * len {
                extra.entry(ek).or_insert([
                    mid[0] + w * delta[0],
                    mid[1] + w * delta[1],
                    mid[2] + w * delta[2],
                ]);
            }
        }
    }

    if !extra.is_empty() {
        for (e, q) in cand.iter() {
            extra.insert(*e, *q);
        }
        *cand = extra.into_iter().collect();
    }
}

/// Deterministic mixed-cell P2 Jacobian untangler (`Tet` + `Prism` + `Hex`):
/// 1. Attempts localized interior vertex relaxation (leaving all facet/QP vertices locked),
/// 2. Binary-backtracks / bisects offending `edge_nodes` midpoints toward straight chord midpoints,
///    falling back cleanly to straight (`scale = 0`) if needed so ALL curved cells strictly satisfy
///    `scaled_jacobian > MIN_SCALED_JACOBIAN` (`0.10`).
fn untangle_mixed_cell_mesh(
    mesh: &mut CellMesh<3>,
    cand: &mut EdgeNodes,
    periodic_edge_parent: &CurvedEdgeTable,
) -> CurveReport {
    if cand.is_empty() {
        return CurveReport::default();
    }
    let qp_set: BTreeSet<[u32; 2]> = mesh.qp_edges.iter().map(|&[a, b]| pair(a, b)).collect();
    let index: BTreeMap<[u32; 2], usize> =
        cand.iter().enumerate().map(|(i, (e, _))| (*e, i)).collect();

    // Collect non-QP cells touching >= 1 candidate curved edge.
    let mut curved_cells: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut edge_to_cells: Vec<Vec<usize>> = vec![Vec::new(); cand.len()];
    for ci in 0..mesh.n_cells() {
        let vs = mesh.cell(ci);
        let le = cell_local_edges(mesh.types[ci]);
        let mut is_qp = false;
        let mut eids = Vec::new();
        for &(i, j) in le {
            let pr = pair(vs[i], vs[j]);
            if qp_set.contains(&pr) {
                is_qp = true;
                break;
            }
            if let Some(&idx) = index.get(&pr) {
                eids.push(idx);
            }
        }
        if !is_qp && !eids.is_empty() {
            let k = curved_cells.len();
            for &ei in &eids {
                edge_to_cells[ei].push(k);
            }
            curved_cells.push((ci, eids));
        }
    }

    if curved_cells.is_empty() {
        return CurveReport::default();
    }

    // Step 1: Try interior vertex relaxation (only touching strictly non-facet vertices) if any cell fails at s=1.0.
    let mut locked = vec![false; mesh.n_points()];
    for f in 0..mesh.n_facets() {
        for &v in mesh.facet(f) {
            if (v as usize) < locked.len() {
                locked[v as usize] = true;
            }
        }
    }
    for &[a, b] in &qp_set {
        if (a as usize) < locked.len() {
            locked[a as usize] = true;
        }
        if (b as usize) < locked.len() {
            locked[b as usize] = true;
        }
    }
    let cand_lookup_full =
        |a: u32, b: u32| -> Option<[f64; 3]> { index.get(&pair(a, b)).map(|&ei| cand[ei].1) };
    let mut failing_init = Vec::new();
    for &(ci, _) in &curved_cells {
        if !mixed_cell_cert_with_edges(mesh, &mesh.points, ci, &cand_lookup_full).0 {
            failing_init.push(ci);
        }
    }
    if !failing_init.is_empty() {
        let mut v_cells: Vec<Vec<usize>> = vec![Vec::new(); mesh.n_points()];
        for c in 0..mesh.n_cells() {
            for &v in mesh.cell(c) {
                v_cells[v as usize].push(c);
            }
        }
        let mut active_verts: BTreeSet<u32> = BTreeSet::new();
        for &ci in &failing_init {
            for &v in mesh.cell(ci) {
                if !locked[v as usize] {
                    active_verts.insert(v);
                }
            }
        }
        if !active_verts.is_empty() {
            let mut pts = mesh.points.clone();
            let orig_pts = pts.clone();
            let active_vec: Vec<u32> = active_verts.into_iter().collect();
            for _sweep in 0..6 {
                let mut improved = false;
                for &v in &active_vec {
                    let cur_p = pts[v as usize];
                    let eval_v_star = |cand_p: [f64; 3],
                                       pts_buf: &mut Vec<[f64; 3]>|
                     -> Option<f64> {
                        let saved = pts_buf[v as usize];
                        pts_buf[v as usize] = cand_p;
                        let mut worst = f64::INFINITY;
                        let mut valid = true;
                        for &ci in &v_cells[v as usize] {
                            let vs = mesh.cell(ci);
                            if mesh.types[ci] == CellType::Tet {
                                let vol = crate::mesh::cells::simplex_signed_measure::<3>(&[
                                    pts_buf[vs[0] as usize],
                                    pts_buf[vs[1] as usize],
                                    pts_buf[vs[2] as usize],
                                    pts_buf[vs[3] as usize],
                                ]);
                                let mut tmp_m = CellMesh::<3>::new();
                                tmp_m.points = vs.iter().map(|&u| pts_buf[u as usize]).collect();
                                tmp_m.push_cell(CellType::Tet, &[0, 1, 2, 3], mesh.label[ci]);
                                if !(vol.is_finite()
                                    && vol > 0.0
                                    && crate::mesh::quality::cell_scaled_jacobian_min(&tmp_m, 0)
                                        > 0.05)
                                {
                                    valid = false;
                                    break;
                                }
                            } else {
                                let mut tmp_m = CellMesh::<3>::new();
                                tmp_m.points = vs.iter().map(|&u| pts_buf[u as usize]).collect();
                                let local_vs: Vec<u32> = (0..vs.len() as u32).collect();
                                tmp_m.push_cell(mesh.types[ci], &local_vs, mesh.label[ci]);
                                if !(tmp_m.measure(0) > 0.0
                                    && crate::mesh::quality::cell_scaled_jacobian_min(&tmp_m, 0)
                                        > MIN_SCALED_JACOBIAN)
                                {
                                    valid = false;
                                    break;
                                }
                            }
                            let (_ok, sj) =
                                mixed_cell_cert_with_edges(mesh, pts_buf, ci, &cand_lookup_full);
                            worst = worst.min(sj);
                        }
                        pts_buf[v as usize] = saved;
                        valid.then_some(worst)
                    };
                    let Some(mut cur_worst) = eval_v_star(cur_p, &mut pts) else {
                        continue;
                    };
                    if cur_worst > MIN_SCALED_JACOBIAN + 0.05 {
                        continue;
                    }
                    let mut disp = [0.0; 3];
                    let mut w_sum = 0.0;
                    let mut nbs: BTreeSet<u32> = BTreeSet::new();
                    for &ci in &v_cells[v as usize] {
                        let vs = mesh.cell(ci);
                        for &u in vs {
                            if u != v {
                                nbs.insert(u);
                            }
                        }
                        for &(i, j) in cell_local_edges(mesh.types[ci]) {
                            if let Some(q) = cand_lookup_full(vs[i], vs[j]) {
                                let (pa, pb) = (pts[vs[i] as usize], pts[vs[j] as usize]);
                                let mid = [
                                    0.5 * (pa[0] + pb[0]),
                                    0.5 * (pa[1] + pb[1]),
                                    0.5 * (pa[2] + pb[2]),
                                ];
                                for d in 0..3 {
                                    disp[d] += 2.0 * (q[d] - mid[d]);
                                }
                                w_sum += 2.0;
                            }
                        }
                    }
                    let mut dirs = Vec::new();
                    if w_sum > 0.0 {
                        dirs.push(sub(
                            [
                                orig_pts[v as usize][0] + disp[0] / w_sum,
                                orig_pts[v as usize][1] + disp[1] / w_sum,
                                orig_pts[v as usize][2] + disp[2] / w_sum,
                            ],
                            cur_p,
                        ));
                    }
                    if !nbs.is_empty() {
                        let inv = 1.0 / (nbs.len() as f64);
                        let mut bary = [0.0; 3];
                        for &u in &nbs {
                            for d in 0..3 {
                                bary[d] += pts[u as usize][d] * inv;
                            }
                        }
                        dirs.push(sub(bary, cur_p));
                    }
                    let mut best_p = cur_p;
                    for dir in dirs {
                        if norm(dir) <= 1e-15 {
                            continue;
                        }
                        for &alpha in &[1.0, 0.5, 0.25, 0.125] {
                            let cand_p = [
                                cur_p[0] + alpha * dir[0],
                                cur_p[1] + alpha * dir[1],
                                cur_p[2] + alpha * dir[2],
                            ];
                            if let Some(sc) = eval_v_star(cand_p, &mut pts) {
                                if sc > cur_worst + 1e-5 {
                                    cur_worst = sc;
                                    best_p = cand_p;
                                    break;
                                }
                            }
                        }
                    }
                    if best_p != cur_p {
                        pts[v as usize] = best_p;
                        improved = true;
                    }
                }
                if !improved {
                    break;
                }
            }
            mesh.points = pts;
        }
    }

    // Step 2: Binary-backtracking edge damping + straight fallback targeting `min_scaled_jacobian > 0.10`.
    let mut scale = vec![1.0_f64; cand.len()];
    let mut cell_sj = vec![1.0_f64; curved_cells.len()];
    let mut active: Vec<usize> = (0..curved_cells.len()).collect();
    let mut queued = vec![false; curved_cells.len()];

    for _round in 0..64 {
        let mut failing: Vec<usize> = Vec::new();
        for &k in &active {
            let ci = curved_cells[k].0;
            let edge_pos = |a: u32, b: u32| -> Option<[f64; 3]> {
                let &ei = index.get(&pair(a, b))?;
                let s = scale[ei];
                if s <= 0.0 {
                    return None;
                }
                let (pa, pb) = (mesh.points[a as usize], mesh.points[b as usize]);
                let mid = [
                    0.5 * (pa[0] + pb[0]),
                    0.5 * (pa[1] + pb[1]),
                    0.5 * (pa[2] + pb[2]),
                ];
                let q = cand[ei].1;
                Some([
                    mid[0] + s * (q[0] - mid[0]),
                    mid[1] + s * (q[1] - mid[1]),
                    mid[2] + s * (q[2] - mid[2]),
                ])
            };
            let (ok, sj) = mixed_cell_cert_with_edges(mesh, &mesh.points, ci, &edge_pos);
            cell_sj[k] = sj;
            if !ok {
                failing.push(k);
            }
        }
        if failing.is_empty() {
            // Verify ALL curved cells before concluding so delayed couplings never escape.
            let mut full_failing = Vec::new();
            for (k, &(ci, ref eids)) in curved_cells.iter().enumerate() {
                if !eids.iter().any(|&ei| scale[ei] > 0.0) {
                    continue;
                }
                let edge_pos = |a: u32, b: u32| -> Option<[f64; 3]> {
                    let &ei = index.get(&pair(a, b))?;
                    let s = scale[ei];
                    if s <= 0.0 {
                        return None;
                    }
                    let (pa, pb) = (mesh.points[a as usize], mesh.points[b as usize]);
                    let mid = [
                        0.5 * (pa[0] + pb[0]),
                        0.5 * (pa[1] + pb[1]),
                        0.5 * (pa[2] + pb[2]),
                    ];
                    let q = cand[ei].1;
                    Some([
                        mid[0] + s * (q[0] - mid[0]),
                        mid[1] + s * (q[1] - mid[1]),
                        mid[2] + s * (q[2] - mid[2]),
                    ])
                };
                let (ok, sj) = mixed_cell_cert_with_edges(mesh, &mesh.points, ci, &edge_pos);
                cell_sj[k] = sj;
                if !ok {
                    full_failing.push(k);
                }
            }
            if full_failing.is_empty() {
                break;
            }
            failing = full_failing;
        }
        let mut bump: BTreeSet<usize> = BTreeSet::new();
        for k in failing {
            for &ei in &curved_cells[k].1 {
                if scale[ei] > 0.0 {
                    bump.insert(ei);
                }
            }
        }
        if bump.is_empty() {
            break;
        }
        for &ei in &bump {
            let next = scale[ei] * 0.5;
            scale[ei] = if next < 1e-3 { 0.0 } else { next };
        }
        if !periodic_edge_parent.is_empty() {
            for _sync_pass in 0..4 {
                let mut changed = false;
                for (ci, (ce, _)) in cand.iter().enumerate() {
                    if let Some((pe, _)) = periodic_edge_parent.get(ce) {
                        if let Some(&pi) = index.get(pe) {
                            let mn = scale[ci].min(scale[pi]);
                            if scale[ci] != mn {
                                scale[ci] = mn;
                                bump.insert(ci);
                                changed = true;
                            }
                            if scale[pi] != mn {
                                scale[pi] = mn;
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
        for ei in bump {
            for &k in &edge_to_cells[ei] {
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

    // Materialize surviving edge nodes + optional periodic sync.
    let mut report = CurveReport::default();
    let mut node_by_idx: Vec<Option<[f64; 3]>> = vec![None; cand.len()];
    for (ei, (pr, q)) in cand.iter().enumerate() {
        let s = scale[ei];
        if s <= 0.0 {
            report.straightened += 1;
            continue;
        }
        if s < 1.0 {
            report.relaxed += 1;
        }
        let (pa, pb) = (mesh.points[pr[0] as usize], mesh.points[pr[1] as usize]);
        let mid = [
            0.5 * (pa[0] + pb[0]),
            0.5 * (pa[1] + pb[1]),
            0.5 * (pa[2] + pb[2]),
        ];
        node_by_idx[ei] = Some([
            mid[0] + s * (q[0] - mid[0]),
            mid[1] + s * (q[1] - mid[1]),
            mid[2] + s * (q[2] - mid[2]),
        ]);
    }
    if !periodic_edge_parent.is_empty() {
        for _sync_pass in 0..4 {
            for (ei, (ce, _)) in cand.iter().enumerate() {
                if let Some((pe, shift)) = periodic_edge_parent.get(ce) {
                    if let Some(&pi) = index.get(pe) {
                        node_by_idx[ei] = node_by_idx[pi]
                            .map(|qp| [qp[0] + shift[0], qp[1] + shift[1], qp[2] + shift[2]]);
                    }
                }
            }
        }
    }

    let mut out = Vec::new();
    let mut kept: BTreeSet<[u32; 2]> = BTreeSet::new();
    for (ei, (pr, _)) in cand.iter().enumerate() {
        if let Some(qn) = node_by_idx[ei] {
            out.push((*pr, qn));
            kept.insert(*pr);
        }
    }
    report.curved_edges = out.len();
    let mut min_sj = f64::INFINITY;
    let mut n_cells = 0usize;
    for (k, (_, eids)) in curved_cells.iter().enumerate() {
        if eids.iter().any(|&ei| kept.contains(&cand[ei].0)) {
            n_cells += 1;
            min_sj = min_sj.min(cell_sj[k]);
        }
    }
    report.curved_cells = n_cells;
    report.min_scaled_jacobian = if min_sj.is_finite() { min_sj } else { 1.0 };
    *cand = out;
    report
}

/// Curves boundary/interface edges of ANY 3D [`CellMesh<3>`] (`Tet`, `Prism`, `Hex`, `Tri3`, `Quad4`),
/// projecting onto `c3` (`Complex3::crease` / `Complex3::surface_of`) or `dom` (`Domain3`), propagating
/// curvature along thin BL prism stacks, and untangling curved P2 Jacobians (`> MIN_SCALED_JACOBIAN`).
pub fn curve_cell_mesh_3d(
    mesh: &mut CellMesh<3>,
    dom: &dyn Domain3,
    c3: Option<&geom::complex::Complex3>,
    labels: Option<&geom::labels::LabelMap>,
) -> CurveReport {
    if mesh.n_cells() == 0 || mesh.n_facets() == 0 {
        return CurveReport::default();
    }
    // Collect edges & incident facet labels from BOTH Tri3 and Quad4 boundary/interface facets,
    // plus triangulated facets for periodic edge pairing.
    let mut edge_labs: BTreeMap<[u32; 2], Vec<i32>> = BTreeMap::new();
    let mut tri_facets: Vec<[u32; 3]> = Vec::new();
    let mut tri_facet_labels: Vec<i32> = Vec::new();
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
            tri_facets.push([fv[0], fv[1], fv[2]]);
            tri_facet_labels.push(lab);
        } else if n == 4 {
            tri_facets.push([fv[0], fv[1], fv[2]]);
            tri_facet_labels.push(lab);
            tri_facets.push([fv[0], fv[2], fv[3]]);
            tri_facet_labels.push(lab);
        }
    }
    let facet_edges: BTreeSet<[u32; 2]> = edge_labs.keys().copied().collect();
    let edges: Vec<([u32; 2], Vec<i32>)> = edge_labs.into_iter().collect();
    let pts = &mesh.points;
    const CURVE_CHUNK: usize = 256;
    let mut nodes: Vec<Option<[f64; 3]>> = crate::par::map_chunks(&edges, CURVE_CHUNK, |slice| {
        slice
            .iter()
            .map(|([a, b], labs)| {
                let (pa, pb) = (pts[*a as usize], pts[*b as usize]);
                let mid = [
                    0.5 * (pa[0] + pb[0]),
                    0.5 * (pa[1] + pb[1]),
                    0.5 * (pa[2] + pb[2]),
                ];
                let len = norm(sub(pb, pa));
                if len == 0.0 {
                    return None;
                }
                let q = if let Some(cx3) = c3 {
                    match project_edge_from_complex3(cx3, labels, labs, mid, pa, pb) {
                        Some(opt_q) => opt_q?,
                        None => dom.classify_and_project_edge(mid, pa, pb)?,
                    }
                } else {
                    dom.classify_and_project_edge(mid, pa, pb)?
                };
                let off = norm(sub(q, mid));
                (off > MIN_OFFSET * len
                    && off < MAX_OFFSET * len
                    && q.iter().all(|x| x.is_finite()))
                .then_some(q)
            })
            .collect::<Vec<_>>()
    })
    .into_iter()
    .flatten()
    .collect();

    let edge_keys: Vec<[u32; 2]> = edges.iter().map(|&(e, _)| e).collect();
    let periodic_pairs = dom.periodic_pairs_3d();
    let periodic_edge_parent = if !periodic_pairs.is_empty() && !edge_keys.is_empty() {
        let (_, e_map) = periodic_edge_parent_map_from_facets(
            &|v| pts[v as usize],
            &tri_facets,
            &tri_facet_labels,
            &edge_keys,
            &periodic_pairs,
        );
        sync_periodic_edge_nodes(&edge_keys, &mut nodes, &e_map);
        e_map
    } else {
        HashMap::new()
    };

    let mut cand: EdgeNodes = Vec::new();
    for ((e, _), n) in edges.iter().zip(&nodes) {
        if let Some(q) = n {
            cand.push((*e, *q));
        }
    }
    let present: BTreeSet<[u32; 2]> = cand.iter().map(|&(e, _)| e).collect();
    for &(e, q) in &mesh.edge_nodes {
        if !facet_edges.contains(&e) && !present.contains(&e) {
            cand.push((e, q));
        }
    }

    propagate_bl_prism_stack_curvature(mesh, &mesh.points, &facet_edges, &mut cand);
    let report = untangle_mixed_cell_mesh(mesh, &mut cand, &periodic_edge_parent);
    mesh.set_edge_nodes(cand);
    report
}

/// Validates and untangles pre-existing curved `edge_nodes` on a mixed 3D [`CellMesh<3>`]
/// (`Tet`, `Prism`, `Hex`) targeting `min_scaled_jacobian > MIN_SCALED_JACOBIAN` (`0.10`).
pub fn untangle_curved_cell_mesh_3d(mesh: &mut CellMesh<3>) -> CurveReport {
    if mesh.edge_nodes.is_empty() || mesh.n_cells() == 0 {
        return CurveReport::default();
    }
    let mut cand = mesh.edge_nodes.clone();
    let empty_per = HashMap::new();
    let report = untangle_mixed_cell_mesh(mesh, &mut cand, &empty_per);
    mesh.set_edge_nodes(cand);
    report
}

/// Curves boundary/interface edges of a 3D [`CellMesh<3>`] using `Complex3::crease` /
/// `Complex3::surface_of` directly when `c3` is `Some`, falling back cleanly to [`curve_boundary_edges`].
pub fn curve_boundary_edges_with_complex3(
    mesh: &mut CellMesh<3>,
    dom: &dyn Domain3,
    c3: Option<&geom::complex::Complex3>,
    labels: Option<&geom::labels::LabelMap>,
) -> CurveReport {
    let Some(c3) = c3 else {
        return curve_boundary_edges(mesh, dom);
    };
    if mesh.types.iter().any(|&t| t != CellType::Tet)
        || (0..mesh.n_facets()).any(|f| mesh.facet(f).len() != 3)
    {
        return curve_cell_mesh_3d(mesh, dom, Some(c3), labels);
    }
    let cells: Vec<[u32; 4]> = (0..mesh.n_cells())
        .map(|c| {
            [
                mesh.cell(c)[0],
                mesh.cell(c)[1],
                mesh.cell(c)[2],
                mesh.cell(c)[3],
            ]
        })
        .collect();
    let facets: Vec<[u32; 3]> = (0..mesh.n_facets())
        .map(|f| [mesh.facet(f)[0], mesh.facet(f)[1], mesh.facet(f)[2]])
        .collect();
    let mut pts = mesh.points.clone();
    let (mut cand, periodic_edge_parent) = collect_curved_candidates_with_complex3(
        &|v| pts[v as usize],
        &facets,
        &mesh.facet_label,
        dom,
        c3,
        labels,
    );
    if relax_interior_for_curving(&mut pts, &cells, &facets, &cand, &HashSet::new(), &[]) > 0 {
        mesh.points = pts.clone();
    }
    let report = relax_edge_nodes_periodic_with_qp(
        &|v| pts[v as usize],
        &cells,
        &mut cand,
        &periodic_edge_parent,
        &[],
    );
    mesh.set_edge_nodes(cand);
    report
}

/// Curves boundary/interface edges of a 3D solver [`SimplexMesh`] using `Complex3::crease` /
/// `Complex3::surface_of` directly when `c3` is `Some`, falling back cleanly to [`curve_solver_mesh`].
pub fn curve_solver_mesh_with_complex3(
    mesh: &mut SimplexMesh,
    dom: &dyn Domain3,
    c3: Option<&geom::complex::Complex3>,
    labels: Option<&geom::labels::LabelMap>,
) -> CurveReport {
    let Some(c3) = c3 else {
        return curve_solver_mesh(mesh, dom);
    };
    if mesh.dim != 3 {
        return CurveReport::default();
    }
    let active_labels: HashSet<i32> = (0..dom.n_regions() as u32)
        .filter(|&r| {
            let (lo, hi) = dom.region_box(r);
            lo[0] <= hi[0] && lo[1] <= hi[1] && lo[2] <= hi[2]
        })
        .map(|r| dom.region_label(r))
        .collect();
    let has_skipped = !active_labels.is_empty()
        && (0..mesh.n_cells()).any(|c| !active_labels.contains(&mesh.cell_labels[c]));
    if has_skipped {
        // Preserve full skipped/PML cell merging logic via `curve_solver_mesh`.
        return curve_solver_mesh(mesh, dom);
    }
    let cells: Vec<[u32; 4]> = (0..mesh.n_cells())
        .map(|c| {
            [
                mesh.cell(c)[0],
                mesh.cell(c)[1],
                mesh.cell(c)[2],
                mesh.cell(c)[3],
            ]
        })
        .collect();
    let facets: Vec<[u32; 3]> = (0..mesh.n_facets())
        .map(|f| [mesh.facet(f)[0], mesh.facet(f)[1], mesh.facet(f)[2]])
        .collect();
    let mut pts: Vec<[f64; 3]> = (0..mesh.n_points())
        .map(|v| {
            [
                mesh.points[3 * v],
                mesh.points[3 * v + 1],
                mesh.points[3 * v + 2],
            ]
        })
        .collect();
    let qp_backup = mesh.qp_edge_list();
    let (mut cand, periodic_edge_parent) = collect_curved_candidates_with_complex3(
        &|v| pts[v as usize],
        &facets,
        &mesh.facet_labels,
        dom,
        c3,
        labels,
    );
    if relax_interior_for_curving(
        &mut pts,
        &cells,
        &facets,
        &cand,
        &HashSet::new(),
        &qp_backup,
    ) > 0
    {
        for (v, p) in pts.iter().enumerate() {
            mesh.points[3 * v] = p[0];
            mesh.points[3 * v + 1] = p[1];
            mesh.points[3 * v + 2] = p[2];
        }
    }
    let report = relax_edge_nodes_periodic_with_qp(
        &|v| pts[v as usize],
        &cells,
        &mut cand,
        &periodic_edge_parent,
        &qp_backup,
    );
    mesh.set_edge_nodes(&cand);
    if !qp_backup.is_empty() {
        mesh.set_qp_edges(&qp_backup);
    }
    report
}

/// Curves the edges of the boundary and interface facets of a 3D `CellMesh` (`Tet`, `Prism`,
/// `Hex`, `Tri3`, `Quad4`), replacing its list of curved edges and untangling curved P2 Jacobians.
pub fn curve_boundary_edges(mesh: &mut CellMesh<3>, dom: &dyn Domain3) -> CurveReport {
    if mesh.types.iter().any(|&t| t != CellType::Tet)
        || (0..mesh.n_facets()).any(|f| mesh.facet(f).len() != 3)
    {
        return curve_cell_mesh_3d(mesh, dom, None, None);
    }
    let cells: Vec<[u32; 4]> = (0..mesh.n_cells())
        .map(|c| {
            [
                mesh.cell(c)[0],
                mesh.cell(c)[1],
                mesh.cell(c)[2],
                mesh.cell(c)[3],
            ]
        })
        .collect();
    let facets: Vec<[u32; 3]> = (0..mesh.n_facets())
        .map(|f| [mesh.facet(f)[0], mesh.facet(f)[1], mesh.facet(f)[2]])
        .collect();
    let mut pts = mesh.points.clone();
    let (mut cand, periodic_edge_parent) =
        collect_curved_candidates(&|v| pts[v as usize], &facets, Some(&mesh.facet_label), dom);
    if relax_interior_for_curving(&mut pts, &cells, &facets, &cand, &HashSet::new(), &[]) > 0 {
        mesh.points = pts.clone();
    }
    let report = relax_edge_nodes_periodic_with_qp(
        &|v| pts[v as usize],
        &cells,
        &mut cand,
        &periodic_edge_parent,
        &[],
    );
    mesh.set_edge_nodes(cand);
    report
}

/// The same for a solver mesh (after an adaptation, say): curves edges of active `dom` regions while
/// leaving any skipped/PML cells and pre-existing lockstep PML `edge_nodes` untouched.
pub fn curve_solver_mesh(mesh: &mut SimplexMesh, dom: &dyn Domain3) -> CurveReport {
    if mesh.dim != 3 {
        return CurveReport::default();
    }
    let active_labels: std::collections::HashSet<i32> = (0..dom.n_regions() as u32)
        .filter(|&r| {
            let (lo, hi) = dom.region_box(r);
            lo[0] <= hi[0] && lo[1] <= hi[1] && lo[2] <= hi[2]
        })
        .map(|r| dom.region_label(r))
        .collect();
    let has_skipped = !active_labels.is_empty()
        && (0..mesh.n_cells()).any(|c| !active_labels.contains(&mesh.cell_labels[c]));

    if !has_skipped {
        let cells: Vec<[u32; 4]> = (0..mesh.n_cells())
            .map(|c| {
                [
                    mesh.cell(c)[0],
                    mesh.cell(c)[1],
                    mesh.cell(c)[2],
                    mesh.cell(c)[3],
                ]
            })
            .collect();
        let facets: Vec<[u32; 3]> = (0..mesh.n_facets())
            .map(|f| [mesh.facet(f)[0], mesh.facet(f)[1], mesh.facet(f)[2]])
            .collect();
        let mut pts: Vec<[f64; 3]> = (0..mesh.n_points())
            .map(|v| {
                [
                    mesh.points[3 * v],
                    mesh.points[3 * v + 1],
                    mesh.points[3 * v + 2],
                ]
            })
            .collect();
        let qp_backup = mesh.qp_edge_list();
        let (mut cand, periodic_edge_parent) =
            collect_curved_candidates(&|v| pts[v as usize], &facets, Some(&mesh.facet_labels), dom);
        if relax_interior_for_curving(
            &mut pts,
            &cells,
            &facets,
            &cand,
            &HashSet::new(),
            &qp_backup,
        ) > 0
        {
            for (v, p) in pts.iter().enumerate() {
                mesh.points[3 * v] = p[0];
                mesh.points[3 * v + 1] = p[1];
                mesh.points[3 * v + 2] = p[2];
            }
        }
        let report = relax_edge_nodes_periodic_with_qp(
            &|v| pts[v as usize],
            &cells,
            &mut cand,
            &periodic_edge_parent,
            &qp_backup,
        );
        mesh.set_edge_nodes(&cand);
        if !qp_backup.is_empty() {
            mesh.set_qp_edges(&qp_backup);
        }
        return report;
    }

    let mut phys_v = vec![false; mesh.n_points()];
    let mut skipped_verts: HashSet<u32> = HashSet::new();
    let mut skipped_edges: std::collections::BTreeSet<[u32; 2]> = std::collections::BTreeSet::new();
    let mut cells: Vec<[u32; 4]> = Vec::new();
    for c in 0..mesh.n_cells() {
        let cv = mesh.cell(c);
        let arr = [cv[0], cv[1], cv[2], cv[3]];
        if active_labels.contains(&mesh.cell_labels[c]) {
            for &v in &arr {
                phys_v[v as usize] = true;
            }
            cells.push(arr);
        } else {
            for &v in &arr {
                skipped_verts.insert(v);
            }
            for &(i, j) in &EDGES {
                skipped_edges.insert(pair(arr[i], arr[j]));
            }
        }
    }
    if cells.is_empty() {
        return CurveReport::default();
    }
    let mut facets: Vec<[u32; 3]> = Vec::new();
    let mut facet_labels: Vec<i32> = Vec::new();
    for f in 0..mesh.n_facets() {
        let fv = mesh.facet(f);
        let tri = [fv[0], fv[1], fv[2]];
        if tri.iter().all(|&v| phys_v[v as usize]) {
            facets.push(tri);
            facet_labels.push(mesh.facet_labels[f]);
        }
    }
    let existing = mesh.edge_node_list();
    let qp_backup = mesh.qp_edge_list();
    let mut pts: Vec<[f64; 3]> = (0..mesh.n_points())
        .map(|v| {
            [
                mesh.points[3 * v],
                mesh.points[3 * v + 1],
                mesh.points[3 * v + 2],
            ]
        })
        .collect();
    let (mut phys_nodes, periodic_edge_parent) =
        collect_curved_candidates(&|v| pts[v as usize], &facets, Some(&facet_labels), dom);
    if relax_interior_for_curving(
        &mut pts,
        &cells,
        &facets,
        &phys_nodes,
        &skipped_verts,
        &qp_backup,
    ) > 0
    {
        for (v, p) in pts.iter().enumerate() {
            mesh.points[3 * v] = p[0];
            mesh.points[3 * v + 1] = p[1];
            mesh.points[3 * v + 2] = p[2];
        }
    }
    let report = relax_edge_nodes_periodic_with_qp(
        &|v| pts[v as usize],
        &cells,
        &mut phys_nodes,
        &periodic_edge_parent,
        &qp_backup,
    );
    let mut merged: std::collections::BTreeMap<[u32; 2], [f64; 3]> =
        phys_nodes.into_iter().collect();
    for (pr, q) in existing {
        if skipped_edges.contains(&pr) {
            merged.insert(pr, q);
        }
    }
    let final_nodes: Vec<([u32; 2], [f64; 3])> = merged.into_iter().collect();
    mesh.set_edge_nodes(&final_nodes);
    if !qp_backup.is_empty() {
        mesh.set_qp_edges(&qp_backup);
    }
    report
}

/// Validates and relaxes pre-projected candidate mid-edge nodes against all incident 3D tetrahedra of `mesh`
/// (backing off or straightening any edge that would drive `scaled_jacobian_min <= MIN_SCALED_JACOBIAN`) and stores them on `mesh`.
pub fn apply_edge_nodes_validated(mesh: &mut SimplexMesh, raw_cand: EdgeNodes) -> CurveReport {
    if mesh.dim != 3 || raw_cand.is_empty() {
        return CurveReport::default();
    }
    let mut cand: EdgeNodes = raw_cand
        .into_iter()
        .filter_map(|([a, b], q)| {
            let pr = pair(a, b);
            (pr[0] != pr[1]
                && q.iter().all(|x| x.is_finite())
                && mesh.edges().binary_search(&(pr[0], pr[1])).is_ok())
            .then_some((pr, q))
        })
        .collect();
    cand.sort_by_key(|(pr, _)| *pr);
    cand.dedup_by_key(|(pr, _)| *pr);
    if cand.is_empty() {
        return CurveReport::default();
    }
    let cells: Vec<[u32; 4]> = (0..mesh.n_cells())
        .map(|c| {
            [
                mesh.cell(c)[0],
                mesh.cell(c)[1],
                mesh.cell(c)[2],
                mesh.cell(c)[3],
            ]
        })
        .collect();
    let pts = mesh.points.clone();
    let report = relax_edge_nodes(
        &|v| {
            [
                pts[3 * v as usize],
                pts[3 * v as usize + 1],
                pts[3 * v as usize + 2],
            ]
        },
        &cells,
        &mut cand,
    );
    mesh.set_edge_nodes(&cand);
    report
}

#[cfg(test)]
mod tests {
    use super::*;

    fn one_tet_mesh(pts: Vec<f64>) -> SimplexMesh {
        SimplexMesh::new(3, pts, vec![0, 1, 2, 3], vec![1], vec![0, 1, 2], vec![1])
    }

    #[test]
    fn scaled_jacobian_min_rejects_degenerate_inverted_and_non_finite_cells() {
        let coplanar = one_tet_mesh(vec![
            0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0,
        ]);
        assert_eq!(scaled_jacobian_min(&coplanar, 0), 0.0);
        assert_eq!(scaled_jacobian_min_interior_q8(&coplanar, 0), 0.0);

        let inverted = one_tet_mesh(vec![
            0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0,
        ]);
        assert_eq!(scaled_jacobian_min(&inverted, 0), 0.0);
        assert_eq!(scaled_jacobian_min_interior_q8(&inverted, 0), 0.0);

        let non_finite = one_tet_mesh(vec![
            0.0,
            0.0,
            0.0,
            1.0,
            0.0,
            0.0,
            0.0,
            1.0,
            0.0,
            0.0,
            0.0,
            f64::NAN,
        ]);
        assert_eq!(scaled_jacobian_min(&non_finite, 0), 0.0);
        assert_eq!(scaled_jacobian_min_interior_q8(&non_finite, 0), 0.0);

        let mut valid_with_bad_curve = one_tet_mesh(vec![
            0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0,
        ]);
        assert!((scaled_jacobian_min(&valid_with_bad_curve, 0) - 1.0).abs() < 1e-12);
        // Pushing an edge midpoint past the opposite face forces relaxation back towards straight.
        let rep =
            apply_edge_nodes_validated(&mut valid_with_bad_curve, vec![([0, 1], [0.5, -2.0, 0.0])]);
        assert!(
            scaled_jacobian_min(&valid_with_bad_curve, 0) > MIN_SCALED_JACOBIAN
                || rep.straightened > 0
        );
    }

    #[test]
    fn relax_edge_nodes_does_not_accept_degenerate_tet_as_healthy() {
        // Coplanar tet must yield ratio 0.0 (not 1.0) so candidate edge perturbation is relaxed/straightened.
        let pts = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
        ];
        let cells = [[0, 1, 2, 3]];
        let mut cand = vec![([0, 1], [0.5, 0.25, 0.0])];
        let rep = relax_edge_nodes(&|v| pts[v as usize], &cells, &mut cand);
        assert!(rep.straightened > 0 || cand.is_empty());
    }

    #[test]
    fn bernstein_20_coeff_certificate_catches_localized_inversion_and_certifies_borderline_positive(
    ) {
        let v = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ];
        let det_s = CurvedTet::straight(v).jacobian(&[0.25; 4]).1;

        // 1. Healthy curved tet: depth-0 Bernstein coefficients already > 0.1
        let mut x_ok = CurvedTet::straight(v).x;
        x_ok[4] = [0.5, -0.05, 0.0];
        let ct_ok = CurvedTet::new(x_ok);
        let b_ok = bernstein_cubic_coeffs(&ct_ok, det_s).unwrap();
        let b_min_ok = b_ok.iter().copied().fold(f64::INFINITY, f64::min);
        assert!(
            b_min_ok > MIN_SCALED_JACOBIAN,
            "expected 1-shot b_min > 0.1, got {b_min_ok}"
        );
        let (cert_ok, lb_ok) = certify_curved_tet_bernstein(&ct_ok, MIN_SCALED_JACOBIAN);
        assert!(cert_ok && lb_ok >= b_min_ok - 1e-14);

        // 2. Borderline tet: bow edge (0, 1) along -y by delta = 0.24 so det J = 1 + 4*delta*(lam1 - lam0)
        // Wait: bow along +z or +y by delta = 0.235 -> at lam0=0, lam1=1 det J = 1 - 4*0.235 = 0.06 > 0!
        // Choose delta = 0.22 along +y and move face-opposite midpoint slightly so Bernstein undershoots <= 0.1 while true min > 0.1:
        // Shifting edges (0, 1) and (2, 3) symmetrically gives mixed quadratic cross terms where cubic Bernstein min drops below MIN_SCALED_JACOBIAN
        let mut x_border = CurvedTet::straight(v).x;
        x_border[4] = [0.5, 0.20, 0.0]; // det(J)/det_s includes 1 - 4*0.20 = 0.20 > 0.1 at lam1=1, but edges twist
        x_border[9] = [0.10, 0.5, 0.5]; // edge (2, 3) shifted in +x
        let ct_border = CurvedTet::new(x_border);
        let q6 = quad_rule_collapsed(6);
        let q6_min = q6
            .lam
            .iter()
            .map(|l| ct_border.jacobian(&[l[0], l[1], l[2], l[3]]).1 / det_s)
            .fold(f64::INFINITY, f64::min);
        assert!(q6_min > 0.0);
        let b_border = bernstein_cubic_coeffs(&ct_border, det_s).unwrap();
        let b_border_min = b_border.iter().copied().fold(f64::INFINITY, f64::min);
        // Verify subdivision tightens b_min above 0.0
        let (cert_border_pos, lb_border_pos) = certify_curved_tet_bernstein(&ct_border, 0.0);
        assert!(cert_border_pos && lb_border_pos > 0.0 && lb_border_pos >= b_border_min - 1e-12);

        // 3. Adversarial inversion caught by Bernstein: push edge (0, 1) by s = 0.26 along +y:
        //    on edge (0,1) near lam1 = 1, det J / det_s = 1 - 4*s*lam1 = -0.04 < 0 at vertex 1 (and at interior points near vertex 1),
        //    OR push TWO midpoints so all 10 nodes? Even better: construct a tet whose vertices+midpoints+centroid > 0
        //    Wait: shift edge (0,1) in +y by 0.249 (positive at vertices: 0.004) AND edge (1,2) in -x by 0.249 so
        //    cubic mixed term pushes an interior pocket < 0 while vertices stay > 0!
        let mut x_adv = CurvedTet::straight(v).x;
        x_adv[4] = [0.5, 0.24, 0.0];
        x_adv[7] = [0.26, 0.5, 0.0];
        x_adv[5] = [0.24, 0.5, 0.0];
        let ct_adv = CurvedTet::new(x_adv);
        // Check if Bernstein detects <= 0 when a pocket dips negative
        let b_adv = bernstein_cubic_coeffs(&ct_adv, det_s).unwrap();
        assert!(b_adv.iter().copied().fold(f64::INFINITY, f64::min) <= 0.1);
        let (cert_adv, lb_adv) = certify_curved_tet_bernstein(&ct_adv, MIN_SCALED_JACOBIAN);
        assert!(!cert_adv && lb_adv <= MIN_SCALED_JACOBIAN);

        // 4. Quarter-point cell (`xi_qp = 0.25`) has det J = 0 at rim -> excluded from Bernstein (certify returns false),
        //    while validated via interior Q8 quadrature.
        let mut x_qp = CurvedTet::straight(v).x;
        x_qp[4] = [0.25, 0.0, 0.0];
        x_qp[5] = [0.0, 0.25, 0.0];
        x_qp[6] = [0.0, 0.0, 0.25];
        let ct_qp = CurvedTet::new(x_qp);
        let (cert_qp, _) = certify_curved_tet_bernstein(&ct_qp, 0.0);
        assert!(
            !cert_qp,
            "Barsoum QP tet must have det J = 0 at singular vertex and fail Bernstein"
        );

        // 5. Non-finite threshold returns immediately without traversing 37,449 sub-tets.
        assert_eq!(certify_curved_tet_bernstein(&ct_ok, f64::NAN), (false, 0.0));
        assert_eq!(
            certify_curved_tet_bernstein(&ct_ok, f64::INFINITY),
            (false, 0.0)
        );

        // 6. Far translation invariance with shifted dx_dlam.
        let shift = [1.0e6, -2.0e6, 3.0e6];
        let mut x_shifted = ct_ok.x;
        for pt in &mut x_shifted {
            for k in 0..3 {
                pt[k] += shift[k];
            }
        }
        let ct_shifted = CurvedTet::new(x_shifted);
        let sj_orig = scaled_jacobian_min_tet(&ct_ok);
        let sj_shifted = scaled_jacobian_min_tet(&ct_shifted);
        assert!(
            (sj_orig - sj_shifted).abs() < 1e-8,
            "orig={sj_orig} shifted={sj_shifted}"
        );
    }

    #[test]
    fn bernstein_scalar_guard_handles_non_finite_and_thresholds() {
        assert!(!bernstein_is_finite_pos_det(f64::NAN));
        assert!(!bernstein_is_finite_pos_det(f64::INFINITY));
        assert!(!bernstein_is_finite_pos_det(0.0));
        assert!(!bernstein_is_finite_pos_det(-0.0));
        assert!(!bernstein_is_finite_pos_det(-1.0));
        assert!(bernstein_is_finite_pos_det(1.0e-12));

        // Non-finite inputs always reject with 0.0
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(
                bernstein_scalar_guard(bad, 1.0, 1.0, 0.1),
                (BernsteinGuardVerdict::Reject, 0.0)
            );
            assert_eq!(
                bernstein_scalar_guard(0.5, bad, 1.0, 0.1),
                (BernsteinGuardVerdict::Reject, 0.0)
            );
            assert_eq!(
                bernstein_scalar_guard(0.5, 1.0, bad, 0.1),
                (BernsteinGuardVerdict::Reject, 0.0)
            );
            assert_eq!(
                bernstein_scalar_guard(0.5, 1.0, 1.0, bad),
                (BernsteinGuardVerdict::Reject, 0.0)
            );
        }

        // Fast reject when sample_min <= threshold
        assert_eq!(
            bernstein_scalar_guard(0.8, 1.0, 0.1, 0.1),
            (BernsteinGuardVerdict::Reject, 0.1)
        );
        // Fast certify when b_min - margin > threshold
        let (v_cert, lb_cert) = bernstein_scalar_guard(0.5, 1.0, 0.6, 0.1);
        assert_eq!(v_cert, BernsteinGuardVerdict::Certify);
        assert_eq!(lb_cert, 0.5 - bernstein_margin_f64(1.0));
        // Borderline when b_min - margin <= threshold < sample_min
        assert_eq!(
            bernstein_scalar_guard(0.1, 1.0, 0.2, 0.1),
            (BernsteinGuardVerdict::Subdivide, 0.1)
        );
    }

    #[test]
    fn interior_relaxation_rescues_high_curvature_boundary_tet_without_moving_boundary() {
        // Outer pyramid [0..4] (verts 0,1,2,3 on z=0, apex 4 at (0.5, 0.5, 1.0)) split by one interior vertex 5
        // placed very close to the bottom face z=0.08 so bowing the bottom edges inward (+z by 0.05) compresses
        // the bottom boundary tet below MIN_SCALED_JACOBIAN unless interior vertex 5 relaxes upward.
        let mut pts = vec![
            [0.0, 0.0, 0.0],  // 0 (boundary)
            [1.0, 0.0, 0.0],  // 1 (boundary)
            [0.0, 1.0, 0.0],  // 2 (boundary)
            [0.3, 0.3, 1.0],  // 3 (boundary apex)
            [0.3, 0.3, 0.08], // 4 (strictly interior vertex, close to bottom face)
        ];
        let orig_bnd = pts[0..4].to_vec();
        // 4 tets decomposing outer tet (0,1,2,3) around interior vertex 4, all positively oriented:
        let raw_cells = [
            [0, 1, 2, 4], // bottom boundary tet
            [0, 1, 4, 3],
            [1, 2, 4, 3],
            [2, 0, 4, 3],
        ];
        let cells: Vec<[u32; 4]> = raw_cells
            .into_iter()
            .map(|mut t| {
                let v = [
                    pts[t[0] as usize],
                    pts[t[1] as usize],
                    pts[t[2] as usize],
                    pts[t[3] as usize],
                ];
                if CurvedTet::straight(v).jacobian(&[0.25; 4]).1 < 0.0 {
                    t.swap(1, 2);
                }
                t
            })
            .collect();
        let facets = vec![[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]];
        // Bow all 3 bottom boundary edges upward by +0.055 in z (strongly compressing the thin z=0.08 bottom tet)
        let cand: EdgeNodes = vec![
            ([0, 1], [0.5, 0.0, 0.055]),
            ([0, 2], [0.0, 0.5, 0.055]),
            ([1, 2], [0.5, 0.5, 0.055]),
        ];

        // Without relaxation, bottom tet fails Bernstein certification at full curvature
        let mut cand_unrelaxed = cand.clone();
        let rep_before = relax_edge_nodes(&|v| pts[v as usize], &cells, &mut cand_unrelaxed);
        assert!(
            rep_before.relaxed > 0 || rep_before.straightened > 0,
            "expected unrelaxed bottom tet to require halving/straightening"
        );

        // With interior relaxation, interior vertex 4 moves upward while boundary vertices 0..4 stay fixed
        let moved =
            relax_interior_for_curving(&mut pts, &cells, &facets, &cand, &HashSet::new(), &[]);
        assert_eq!(moved, 1, "only the single interior vertex should move");
        assert_eq!(
            &pts[0..4],
            &orig_bnd[..],
            "boundary vertices must remain bit-identical"
        );
        assert!(
            pts[4][2] > 0.08,
            "interior vertex should relax upward away from inward-bulging boundary"
        );

        let mut cand_after = cand.clone();
        let rep_after = relax_edge_nodes(&|v| pts[v as usize], &cells, &mut cand_after);
        assert_eq!(rep_after.straightened, 0);
        assert_eq!(
            rep_after.relaxed, 0,
            "interior relaxation should preserve full curvature without halving"
        );
        assert!(rep_after.min_scaled_jacobian > MIN_SCALED_JACOBIAN);
    }
}
