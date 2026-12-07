//! Local refinement of a tetrahedral mesh by longest-edge (Rivara) bisection.
//!
//! A cell whose longest edge is larger than the wanted element size at its centroid is marked. For a
//! marked cell the algorithm follows the longest edge to a *terminal* edge (one that is the longest
//! edge of every cell around it) and splits all cells around that edge in two. Because every cell
//! that contains the edge is split along it, the mesh stays conforming, and because terminal edges
//! are the longest ones the cells keep reasonable shapes. Boundary facets are split together with the
//! cells, and the new vertex on an edge that lies on the boundary of the solid or on an interface
//! between domains is moved onto the true (curved) surface by the caller's projection.

use crate::mesh::cells::{CellMesh, CellType};
use crate::meshing::mesher3d::PeriodicAxis3;
use std::collections::HashMap;

type P3 = [f64; 3];

/// Where an edge that is being split lies.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EdgeKind {
    Interior,
    /// on a boundary facet of the mesh
    Boundary,
    /// inside the mesh, between cells of different domains
    Interface,
}

#[derive(Clone, Debug, Default)]
pub struct RefineReport {
    pub rounds: usize,
    pub bisections: usize,
    pub cells_before: usize,
    pub cells_after: usize,
}

fn key(a: u32, b: u32) -> u64 {
    let (lo, hi) = if a < b { (a, b) } else { (b, a) };
    ((lo as u64) << 32) | hi as u64
}

fn dist2(p: P3, q: P3) -> f64 {
    (p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)
}

const PAIRS: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

fn shared_periodic_axes(bits_a: u8, bits_b: u8) -> u8 {
    let common = bits_a & bits_b;
    (common | (common >> 3)) & 0b111
}

fn twin_with_child_mask(
    v: u32,
    target_child_mask: u8,
    parent_v: &[u32],
    plane_bits: &[u8],
    twins_of: &HashMap<u32, Vec<(u32, u8, P3)>>,
) -> u32 {
    if (plane_bits[v as usize] & 0b111) == target_child_mask {
        return v;
    }
    let p = parent_v[v as usize];
    if let Some(list) = twins_of.get(&p) {
        for &(tv, mask, _) in list {
            if mask == target_child_mask {
                return tv;
            }
        }
    }
    v
}

/// Canonical key of an edge `(a, b)`: when both endpoints lie on the same periodic plane(s), reduces both endpoints along
/// their shared periodic axes so periodic twin edges share the exact same tie-break key.
fn edge_order_key(
    a: u32,
    b: u32,
    parent_v: &[u32],
    plane_bits: &[u8],
    twins_of: &HashMap<u32, Vec<(u32, u8, P3)>>,
) -> u64 {
    let axes = shared_periodic_axes(plane_bits[a as usize], plane_bits[b as usize]);
    if axes != 0 {
        let pa = twin_with_child_mask(
            a,
            (plane_bits[a as usize] & 0b111) & !axes,
            parent_v,
            plane_bits,
            twins_of,
        );
        let pb = twin_with_child_mask(
            b,
            (plane_bits[b as usize] & 0b111) & !axes,
            parent_v,
            plane_bits,
            twins_of,
        );
        if pa != pb {
            return key(pa, pb);
        }
    }
    key(a, b)
}

/// The longest edge of a cell under a strict total order (length, then canonical vertex numbers), so two cells
/// that share an edge (or periodic twin edges) always agree on which of two edges is longer.
fn longest(
    cell: &[u32; 4],
    pts: &[P3],
    parent_v: &[u32],
    plane_bits: &[u8],
    twins_of: &HashMap<u32, Vec<(u32, u8, P3)>>,
) -> (u32, u32) {
    let mut best = (0u64, 0u64);
    let mut edge = (cell[0], cell[1]);
    for &(i, j) in &PAIRS {
        let (a, b) = (cell[i], cell[j]);
        let l = (
            dist2(pts[a as usize], pts[b as usize]).to_bits() >> 8,
            edge_order_key(a, b, parent_v, plane_bits, twins_of),
        );
        if l > best {
            best = l;
            edge = (a, b);
        }
    }
    edge
}

fn volume6(p: [P3; 4]) -> f64 {
    let e1 = [p[1][0] - p[0][0], p[1][1] - p[0][1], p[1][2] - p[0][2]];
    let e2 = [p[2][0] - p[0][0], p[2][1] - p[0][1], p[2][2] - p[0][2]];
    let e3 = [p[3][0] - p[0][0], p[3][1] - p[0][1], p[3][2] - p[0][2]];
    e1[0] * (e2[1] * e3[2] - e2[2] * e3[1]) - e1[1] * (e2[0] * e3[2] - e2[2] * e3[0])
        + e1[2] * (e2[0] * e3[1] - e2[1] * e3[0])
}

/// Refines `mesh` until no cell has an edge longer than `ratio` times `size(centroid)`.
///
/// `project(midpoint, a, b, kind)` returns the position of the new vertex on edge `a`-`b`; it is
/// only asked to move the midpoint for edges on the boundary or on an interface.
pub fn refine_to_size(
    mesh: &CellMesh<3>,
    size: &(dyn Fn(P3) -> f64 + Sync),
    project: &(dyn Fn(P3, P3, P3, EdgeKind) -> P3 + Sync),
    ratio: f64,
    max_cells: usize,
) -> Result<(CellMesh<3>, RefineReport), String> {
    refine_to_size_periodic(mesh, size, project, ratio, max_cells, &[])
}

/// Like [`refine_to_size`], keeping opposite periodic faces listed in `periodic_axes` congruent vertex for vertex,
/// edge for edge, and triangle for triangle by bisecting periodic twin boundary edges synchronously from parent to child.
pub fn refine_to_size_periodic(
    mesh: &CellMesh<3>,
    size: &(dyn Fn(P3) -> f64 + Sync),
    project: &(dyn Fn(P3, P3, P3, EdgeKind) -> P3 + Sync),
    ratio: f64,
    max_cells: usize,
    periodic_axes: &[PeriodicAxis3],
) -> Result<(CellMesh<3>, RefineReport), String> {
    if mesh.types.iter().any(|&t| t != CellType::Tet)
        || (0..mesh.n_facets()).any(|f| mesh.facet(f).len() != 3)
    {
        return Err(
            "local refinement works on tetrahedral meshes with triangular boundary facets".into(),
        );
    }
    let mut pts: Vec<P3> = mesh.points.clone();
    let mut cells: Vec<[u32; 4]> = (0..mesh.n_cells())
        .map(|c| {
            [
                mesh.cell(c)[0],
                mesh.cell(c)[1],
                mesh.cell(c)[2],
                mesh.cell(c)[3],
            ]
        })
        .collect();
    let mut labels = mesh.label.clone();
    let mut facets: Vec<[u32; 3]> = (0..mesh.n_facets())
        .map(|f| [mesh.facet(f)[0], mesh.facet(f)[1], mesh.facet(f)[2]])
        .collect();
    let mut flabels = mesh.facet_label.clone();
    let mut report = RefineReport {
        cells_before: cells.len(),
        ..Default::default()
    };

    let mut per_axis: [Option<(f64, f64)>; 3] = [None; 3];
    for pa in periodic_axes {
        if pa.axis < 3 && pa.hi > pa.lo {
            per_axis[pa.axis] = Some((pa.lo, pa.hi));
        }
    }
    let has_periodic = per_axis.iter().any(|x| x.is_some());
    let (mut blo, mut bhi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in &pts {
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

    let classify_planes = |p: P3| -> (u8, P3) {
        let mut bits = 0u8;
        let mut shift = [0.0; 3];
        for (k, slot) in per_axis.iter().enumerate() {
            if let Some((lo, hi)) = *slot {
                if (p[k] - lo).abs() <= tol {
                    bits |= 1 << (k + 3);
                } else if (p[k] - hi).abs() <= tol {
                    bits |= 1 << k;
                    shift[k] = hi - lo;
                }
            }
        }
        (bits, shift)
    };

    let mut plane_bits: Vec<u8> = vec![0; pts.len()];
    let mut parent_v: Vec<u32> = (0..pts.len() as u32).collect();
    let mut shift_v: Vec<P3> = vec![[0.0; 3]; pts.len()];
    let mut twins_of: HashMap<u32, Vec<(u32, u8, P3)>> = HashMap::new();

    if has_periodic {
        let cell_sz = 4.0 * tol;
        let gkey = |p: P3| -> [i64; 3] {
            [
                (p[0] / cell_sz).floor() as i64,
                (p[1] / cell_sz).floor() as i64,
                (p[2] / cell_sz).floor() as i64,
            ]
        };
        let mut grid: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
        for (v, &p) in pts.iter().enumerate() {
            let (bits, shift) = classify_planes(p);
            plane_bits[v] = bits;
            shift_v[v] = shift;
            if bits != 0 {
                grid.entry(gkey(p)).or_default().push(v as u32);
            }
        }
        for v in 0..pts.len() {
            let child_mask = plane_bits[v] & 0b111;
            if child_mask == 0 {
                continue;
            }
            let shift = shift_v[v];
            let target = [
                pts[v][0] - shift[0],
                pts[v][1] - shift[1],
                pts[v][2] - shift[2],
            ];
            let kt = gkey(target);
            let mut found = None;
            let mut best_d2 = f64::INFINITY;
            for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        if let Some(list) = grid.get(&[kt[0] + dx, kt[1] + dy, kt[2] + dz]) {
                            for &cand in list {
                                if (plane_bits[cand as usize] & 0b111) != 0 {
                                    continue;
                                }
                                let pc = pts[cand as usize];
                                if (0..3).all(|k| (pc[k] - target[k]).abs() <= tol) {
                                    let d2 = dist2(pc, target);
                                    if d2 < best_d2 {
                                        best_d2 = d2;
                                        found = Some(cand);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if let Some(p) = found {
                parent_v[v] = p;
            }
        }
        for v in 0..pts.len() {
            if plane_bits[v] != 0 {
                let p = parent_v[v];
                twins_of
                    .entry(p)
                    .or_default()
                    .push((v as u32, plane_bits[v] & 0b111, shift_v[v]));
            }
        }
    }

    let twin_group = |e: (u32, u32),
                      parent_v: &[u32],
                      plane_bits: &[u8],
                      twins_of: &HashMap<u32, Vec<(u32, u8, P3)>>,
                      around: &HashMap<u64, Vec<u32>>|
     -> Vec<(u32, u32, u8, P3)> {
        let axes = shared_periodic_axes(plane_bits[e.0 as usize], plane_bits[e.1 as usize]);
        if !has_periodic || axes == 0 {
            return vec![(e.0, e.1, 0, [0.0; 3])];
        }
        let base_ma = (plane_bits[e.0 as usize] & 0b111) & !axes;
        let base_mb = (plane_bits[e.1 as usize] & 0b111) & !axes;
        let pa0 = twin_with_child_mask(e.0, base_ma, parent_v, plane_bits, twins_of);
        let pb0 = twin_with_child_mask(e.1, base_mb, parent_v, plane_bits, twins_of);
        let (pa0, pb0, base_ma, base_mb) = if pa0 <= pb0 {
            (pa0, pb0, base_ma, base_mb)
        } else {
            (pb0, pa0, base_mb, base_ma)
        };
        let mut out: Vec<(u32, u32, u8, P3)> = Vec::new();
        for sub in 0..8u8 {
            if (sub & !axes) != 0 {
                continue;
            }
            let va = twin_with_child_mask(pa0, base_ma | sub, parent_v, plane_bits, twins_of);
            let vb = twin_with_child_mask(pb0, base_mb | sub, parent_v, plane_bits, twins_of);
            if va != vb && around.contains_key(&key(va, vb)) {
                let mut shift = [0.0; 3];
                for (k, slot) in per_axis.iter().enumerate() {
                    if let Some((lo, hi)) = *slot {
                        if (sub & (1 << k)) != 0 {
                            shift[k] = hi - lo;
                        }
                    }
                }
                out.push((va, vb, sub, shift));
            }
        }
        if out.is_empty() {
            vec![(e.0, e.1, 0, [0.0; 3])]
        } else {
            out
        }
    };

    // Build persistent edge-to-tet and edge-to-facet incidence once via sorted CSR grouping, then
    // maintain incrementally on each bisection (eliminating per-round full HashMap rebuilds).
    let mut around: HashMap<u64, Vec<u32>> = {
        let mut pairs: Vec<(u64, u32)> = Vec::with_capacity(cells.len() * 6);
        for (c, t) in cells.iter().enumerate() {
            for &(i, j) in &PAIRS {
                pairs.push((key(t[i], t[j]), c as u32));
            }
        }
        pairs.sort_unstable();
        let mut map: HashMap<u64, Vec<u32>> = HashMap::with_capacity(cells.len() * 2);
        let mut idx = 0usize;
        while idx < pairs.len() {
            let ek = pairs[idx].0;
            let mut end = idx + 1;
            while end < pairs.len() && pairs[end].0 == ek {
                end += 1;
            }
            let mut star = Vec::with_capacity(end - idx);
            for &(_, ci) in &pairs[idx..end] {
                star.push(ci);
            }
            map.insert(ek, star);
            idx = end;
        }
        map
    };
    let mut facet_edges: HashMap<u64, Vec<u32>> = {
        let mut pairs: Vec<(u64, u32)> = Vec::with_capacity(facets.len() * 3);
        for (f, t) in facets.iter().enumerate() {
            for (i, j) in [(0, 1), (0, 2), (1, 2)] {
                pairs.push((key(t[i], t[j]), f as u32));
            }
        }
        pairs.sort_unstable();
        let mut map: HashMap<u64, Vec<u32>> = HashMap::with_capacity(facets.len() * 2);
        let mut idx = 0usize;
        while idx < pairs.len() {
            let ek = pairs[idx].0;
            let mut end = idx + 1;
            while end < pairs.len() && pairs[end].0 == ek {
                end += 1;
            }
            let mut list = Vec::with_capacity(end - idx);
            for &(_, fi) in &pairs[idx..end] {
                list.push(fi);
            }
            map.insert(ek, list);
            idx = end;
        }
        map
    };

    // Tracks cells already verified <= target size; unsplit cells are immutable so they never need re-evaluating.
    let mut cell_ok: Vec<bool> = vec![false; cells.len()];
    let mut cell_longest: Vec<(u32, u32)> = cells
        .iter()
        .map(|c| longest(c, &pts, &parent_v, &plane_bits, &twins_of))
        .collect();

    let replace_sorted = |list: &mut Vec<u32>, old_id: u32, new_id: u32| {
        if let Some(pos) = list.iter().position(|&x| x == old_id) {
            list[pos] = new_id;
            list.sort_unstable();
        }
    };
    let insert_sorted = |list: &mut Vec<u32>, id: u32| match list.binary_search(&id) {
        Ok(_) => {}
        Err(pos) => list.insert(pos, id),
    };

    const SIZE_CHUNK: usize = 4096;
    for _round in 0..200 {
        crate::progress::check()?;
        // 1. Deterministic parallel evaluation of unchecked cells via fixed chunks (`0 ULP` across threads).
        let n_cells = cells.len();
        let n_chunks = n_cells.div_ceil(SIZE_CHUNK);
        let use_par = n_chunks > 1 && crate::par::threads() > 1;
        let chunk_res: Vec<(Vec<usize>, Vec<usize>)> =
            crate::par::chunk_map(n_chunks, use_par, |ci| {
                let c0 = ci * SIZE_CHUNK;
                let c1 = (c0 + SIZE_CHUNK).min(n_cells);
                let mut loc_marked = Vec::new();
                let mut loc_ok = Vec::new();
                for c in c0..c1 {
                    if cell_ok[c] {
                        continue;
                    }
                    let (a, b) = cell_longest[c];
                    let t = cells[c].map(|v| pts[v as usize]);
                    let cen = [
                        (t[0][0] + t[1][0] + t[2][0] + t[3][0]) / 4.0,
                        (t[0][1] + t[1][1] + t[2][1] + t[3][1]) / 4.0,
                        (t[0][2] + t[1][2] + t[2][2] + t[3][2]) / 4.0,
                    ];
                    let s = ratio * size(cen);
                    if dist2(pts[a as usize], pts[b as usize]) > s * s {
                        loc_marked.push(c);
                    } else {
                        loc_ok.push(c);
                    }
                }
                (loc_marked, loc_ok)
            });
        let mut marked: Vec<usize> = Vec::new();
        for (loc_m, loc_o) in chunk_res {
            marked.extend(loc_m);
            for c in loc_o {
                cell_ok[c] = true;
            }
        }
        if marked.is_empty() {
            break;
        }
        if cells.len() > max_cells {
            return Err(format!("local refinement would exceed {max_cells} cells: use a larger element size or fewer refined regions"));
        }
        report.rounds += 1;

        // 2. terminal edges (or synchronized periodic twin edge groups) whose stars do not overlap
        let mut claimed = vec![false; cells.len()];
        let mut dead_in_round = vec![false; cells.len()];
        let mut selected: Vec<Vec<(u32, u32, u8, P3)>> = vec![];
        let mut trail: Vec<usize> = Vec::new();
        for &c0 in &marked {
            if claimed[c0] || dead_in_round[c0] {
                continue;
            }
            trail.clear();
            let mut c = c0;
            let mut steps = 0;
            let mut hit_dead = false;
            let group = loop {
                if dead_in_round[c] {
                    hit_dead = true;
                    break Vec::new();
                }
                trail.push(c);
                let e = cell_longest[c];
                let grp = twin_group(e, &parent_v, &plane_bits, &twins_of, &around);
                let mut next_cell: Option<u32> = None;
                'search: for &(ga, gb, _, _) in &grp {
                    let gk = key(ga, gb);
                    if let Some(star) = around.get(&gk) {
                        for &s in star {
                            let le = cell_longest[s as usize];
                            if key(le.0, le.1) != gk {
                                next_cell = Some(s);
                                break 'search;
                            }
                        }
                    }
                }
                match next_cell {
                    None => break grp,
                    Some(s) => c = s as usize,
                }
                steps += 1;
                if steps > 100_000 {
                    return Err("local refinement did not find a terminal edge".into());
                }
            };
            if hit_dead {
                for &tc in &trail {
                    dead_in_round[tc] = true;
                }
                continue;
            }
            let overlaps = group.iter().any(|&(ga, gb, _, _)| {
                around
                    .get(&key(ga, gb))
                    .is_some_and(|star| star.iter().any(|&s| claimed[s as usize]))
            });
            if overlaps {
                for &tc in &trail {
                    dead_in_round[tc] = true;
                }
                continue;
            }
            for &(ga, gb, _, _) in &group {
                if let Some(star) = around.get(&key(ga, gb)) {
                    for &s in star {
                        claimed[s as usize] = true;
                    }
                }
            }
            selected.push(group);
        }

        // 3. split selected groups synchronously across periodic twins, updating persistent incidence incrementally
        for group in selected {
            let (pa, pb, _, _) = group[0];
            let pk = key(pa, pb);
            let pstar = &around[&pk];
            let has_bfacets = facet_edges.get(&pk).is_some_and(|v| !v.is_empty());
            let kind = if has_bfacets {
                EdgeKind::Boundary
            } else if pstar
                .iter()
                .any(|&s| labels[s as usize] != labels[pstar[0] as usize])
            {
                EdgeKind::Interface
            } else {
                EdgeKind::Interior
            };
            let (ppa, ppb) = (pts[pa as usize], pts[pb as usize]);
            let mid_p = [
                (ppa[0] + ppb[0]) / 2.0,
                (ppa[1] + ppb[1]) / 2.0,
                (ppa[2] + ppb[2]) / 2.0,
            ];
            let mut mp = if kind == EdgeKind::Interior {
                mid_p
            } else {
                project(mid_p, ppa, ppb, kind)
            };
            let shared_p_planes = plane_bits[pa as usize] & plane_bits[pb as usize];
            for (k, slot) in per_axis.iter().enumerate() {
                if let Some((lo, hi)) = *slot {
                    if (shared_p_planes & (1 << (k + 3))) != 0 {
                        mp[k] = lo;
                    } else if (shared_p_planes & (1 << k)) != 0 {
                        mp[k] = hi;
                    }
                }
            }
            // the projection must keep every new cell positively oriented and not squash it across all twins
            let ok_all = |mp_cand: P3| -> bool {
                group.iter().all(|&(ga, gb, mask, shift)| {
                    let mut m = [
                        mp_cand[0] + shift[0],
                        mp_cand[1] + shift[1],
                        mp_cand[2] + shift[2],
                    ];
                    for (k, slot) in per_axis.iter().enumerate() {
                        if let Some((_, hi)) = *slot {
                            if (mask & (1 << k)) != 0 {
                                m[k] = hi;
                            }
                        }
                    }
                    let star = &around[&key(ga, gb)];
                    star.iter().all(|&s| {
                        let t = cells[s as usize];
                        let vol = volume6(t.map(|v| pts[v as usize]));
                        let child = |drop: u32| -> f64 {
                            let mut q = t.map(|v| pts[v as usize]);
                            for (i, &v) in t.iter().enumerate() {
                                if v == drop {
                                    q[i] = m;
                                }
                            }
                            volume6(q)
                        };
                        let (v1, v2) = (child(gb), child(ga));
                        v1 * vol > 0.05 * vol * vol * 0.5 && v2 * vol > 0.05 * vol * vol * 0.5
                    })
                })
            };
            if mp != mid_p && !ok_all(mp) {
                mp = mid_p;
            }

            type SplitRecord = (u32, u32, u32, Vec<u32>, Vec<u32>);
            let mut parent_mid_id: Option<u32> = None;
            let mut split_records: Vec<SplitRecord> = Vec::with_capacity(group.len());
            for &(a, b, mask, shift) in &group {
                let k = key(a, b);
                let star = around.remove(&k).unwrap_or_default();
                let ids = facet_edges.remove(&k).unwrap_or_default();
                let mut m = [mp[0] + shift[0], mp[1] + shift[1], mp[2] + shift[2]];
                let shared_bits = plane_bits[a as usize] & plane_bits[b as usize];
                for (axis, slot) in per_axis.iter().enumerate() {
                    if let Some((lo, hi)) = *slot {
                        if (shared_bits & (1 << (axis + 3))) != 0 {
                            m[axis] = lo;
                        } else if (shared_bits & (1 << axis)) != 0 {
                            m[axis] = hi;
                        }
                    }
                }
                let mv = pts.len() as u32;
                pts.push(m);
                let p_id = *parent_mid_id.get_or_insert(mv);
                plane_bits.push(shared_bits);
                parent_v.push(p_id);
                shift_v.push(shift);
                if has_periodic && shared_bits != 0 {
                    twins_of.entry(p_id).or_default().push((mv, mask, shift));
                }
                split_records.push((a, b, mv, star, ids));
            }
            // Update cells, facets, persistent incidence, and cached longest edges after all twins are registered in `twins_of`.
            for (a, b, mv, star, ids) in split_records {
                let mut e_am = Vec::with_capacity(star.len());
                let mut e_bm = Vec::with_capacity(star.len());
                for s in star {
                    let t = cells[s as usize];
                    let mut c1 = t;
                    let mut c2 = t;
                    let mut opp = [0u32; 2];
                    let mut oi = 0usize;
                    for i in 0..4 {
                        if t[i] == b {
                            c1[i] = mv;
                        } else if t[i] == a {
                            c2[i] = mv;
                        } else if oi < 2 {
                            opp[oi] = t[i];
                            oi += 1;
                        }
                    }
                    let c2_idx = cells.len() as u32;
                    cells[s as usize] = c1;
                    cells.push(c2);
                    labels.push(labels[s as usize]);
                    cell_ok[s as usize] = false;
                    cell_ok.push(false);
                    cell_longest[s as usize] =
                        longest(&c1, &pts, &parent_v, &plane_bits, &twins_of);
                    cell_longest.push(longest(&c2, &pts, &parent_v, &plane_bits, &twins_of));

                    let (u, v) = (opp[0], opp[1]);
                    if let Some(list) = around.get_mut(&key(b, u)) {
                        replace_sorted(list, s, c2_idx);
                    }
                    if let Some(list) = around.get_mut(&key(b, v)) {
                        replace_sorted(list, s, c2_idx);
                    }
                    if let Some(list) = around.get_mut(&key(u, v)) {
                        insert_sorted(list, c2_idx);
                    }
                    e_am.push(s);
                    e_bm.push(c2_idx);
                    let mu_list = around.entry(key(mv, u)).or_default();
                    insert_sorted(mu_list, s);
                    insert_sorted(mu_list, c2_idx);
                    let mv_list = around.entry(key(mv, v)).or_default();
                    insert_sorted(mv_list, s);
                    insert_sorted(mv_list, c2_idx);
                }
                e_am.sort_unstable();
                e_bm.sort_unstable();
                around.insert(key(a, mv), e_am);
                around.insert(key(b, mv), e_bm);

                if !ids.is_empty() {
                    let mut f_am = Vec::with_capacity(ids.len());
                    let mut f_bm = Vec::with_capacity(ids.len());
                    for f in ids {
                        let t = facets[f as usize];
                        let mut f1 = t;
                        let mut f2 = t;
                        let mut w = 0u32;
                        for i in 0..3 {
                            if t[i] == b {
                                f1[i] = mv;
                            } else if t[i] == a {
                                f2[i] = mv;
                            } else {
                                w = t[i];
                            }
                        }
                        let f2_idx = facets.len() as u32;
                        facets[f as usize] = f1;
                        facets.push(f2);
                        flabels.push(flabels[f as usize]);

                        if let Some(list) = facet_edges.get_mut(&key(b, w)) {
                            replace_sorted(list, f, f2_idx);
                        }
                        f_am.push(f);
                        f_bm.push(f2_idx);
                        let mw_list = facet_edges.entry(key(mv, w)).or_default();
                        insert_sorted(mw_list, f);
                        insert_sorted(mw_list, f2_idx);
                    }
                    f_am.sort_unstable();
                    f_bm.sort_unstable();
                    facet_edges.insert(key(a, mv), f_am);
                    facet_edges.insert(key(b, mv), f_bm);
                }
                report.bisections += 1;
            }
        }
    }

    report.cells_after = cells.len();
    let mut out = CellMesh::<3>::new();
    out.points = pts;
    for (t, &l) in cells.iter().zip(&labels) {
        out.push_cell(CellType::Tet, t, l);
    }
    for (f, &l) in facets.iter().zip(&flabels) {
        out.push_facet(f, l);
    }
    Ok((out, report))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unit_cube_tet_mesh() -> CellMesh<3> {
        let mut m = CellMesh::<3>::new();
        m.points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ];
        // Kuhn 6-tet decomposition of [0,1]^3 along diagonal 0-6
        let tets = [
            [0, 1, 2, 6],
            [0, 2, 3, 6],
            [0, 3, 7, 6],
            [0, 7, 4, 6],
            [0, 4, 5, 6],
            [0, 5, 1, 6],
        ];
        for t in tets {
            let v = volume6(t.map(|i| m.points[i as usize]));
            let t = if v < 0.0 { [t[0], t[2], t[1], t[3]] } else { t };
            m.push_cell(CellType::Tet, &t, 1);
        }
        let bfaces = [
            ([0, 2, 1], 1),
            ([0, 3, 2], 1), // z=0
            ([4, 5, 6], 2),
            ([4, 6, 7], 2), // z=1
            ([0, 1, 5], 3),
            ([0, 5, 4], 3), // y=0
            ([3, 6, 2], 4),
            ([3, 7, 6], 4), // y=1
            ([0, 4, 7], 5),
            ([0, 7, 3], 5), // x=0
            ([1, 2, 6], 6),
            ([1, 6, 5], 6), // x=1
        ];
        for (f, lab) in bfaces {
            m.push_facet(&f, lab);
        }
        m
    }

    #[test]
    fn persistent_incidence_refinement_preserves_conformity_and_periodic_twins() {
        let base = unit_cube_tet_mesh();
        let periodic = [PeriodicAxis3 {
            axis: 0,
            lo: 0.0,
            hi: 1.0,
        }];
        let size = |p: P3| -> f64 {
            if p[1] < 0.35 && p[2] < 0.35 {
                0.25
            } else {
                0.8
            }
        };
        let project = |mid: P3, _a: P3, _b: P3, _k: EdgeKind| mid;
        let (refined1, rep1) =
            refine_to_size_periodic(&base, &size, &project, 1.3, 100_000, &periodic).unwrap();
        let (refined2, rep2) =
            refine_to_size_periodic(&base, &size, &project, 1.3, 100_000, &periodic).unwrap();
        assert!(rep1.bisections > 0);
        assert_eq!(rep1.cells_after, rep2.cells_after);
        assert_eq!(refined1.points, refined2.points);
        assert_eq!(refined1.conn, refined2.conn);

        let sm = crate::mesh::SimplexMesh::from_cells(&refined1).unwrap();
        sm.check()
            .expect("refined mesh must remain strictly conforming");

        // Verify x=0 and x=1 periodic wall vertices match identically under +[1, 0, 0]
        let mut x0: Vec<[f64; 2]> = refined1
            .points
            .iter()
            .filter(|p| p[0].abs() < 1e-12)
            .map(|p| [p[1], p[2]])
            .collect();
        let mut x1: Vec<[f64; 2]> = refined1
            .points
            .iter()
            .filter(|p| (p[0] - 1.0).abs() < 1e-12)
            .map(|p| [p[1], p[2]])
            .collect();
        x0.sort_by(|a, b| a[0].total_cmp(&b[0]).then_with(|| a[1].total_cmp(&b[1])));
        x1.sort_by(|a, b| a[0].total_cmp(&b[0]).then_with(|| a[1].total_cmp(&b[1])));
        assert_eq!(x0.len(), x1.len());
        for (a, b) in x0.iter().zip(&x1) {
            assert!((a[0] - b[0]).abs() < 1e-12 && (a[1] - b[1]).abs() < 1e-12);
        }
    }
}
