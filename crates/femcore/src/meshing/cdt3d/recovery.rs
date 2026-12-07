// SPDX-License-Identifier: (AGPL-3.0-only OR LicenseRef-nyx-Commercial) AND BSD-2-Clause
// Copyright (C) 2026 p-j-r
//! PLC boundary recovery (`recovery.rs`):
//! - Conformal PLC feature-edge pre-subdivision
//! - Stage 2: Constrained segment recovery (2-3 / 4-4 flips + concentric-shell Steiner splitting)
//! - Stage 3: Constrained facet recovery (coplanar patch harvesting, O(1) 3-2 flips, Hang Si cavity
//!   re-triangulation, and 2D circumcenter/chord Steiner insertion) using incremental adjacency
//! - Stage 4: Multi-region BFS flood-fill with zero-thickness `is_sheet` preservation.

use super::delaunay::Delaunay3;
use super::periodic::PeriodicOrbits3;
use super::predicates::{
    cross3, dist3, dot3, sorted_edge, sorted_face, sub3, tet_det6_f64, tet_orient, NONE,
    OUTWARD_FACE, TET_EDGES, UNSET_TAG, VOID_TAG,
};
use super::{Cdt3dOptions, PlcCrease3, PlcInput3, PlcTri3};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

/// Iteratively emits all leaf subsegments of constrained segment `(a, b)` using `children`.
pub(super) fn collect_leaf_subsegments(
    a: u32,
    b: u32,
    children: &BTreeMap<[u32; 2], u32>,
    out: &mut Vec<[u32; 2]>,
) {
    let mut stack = vec![(a, b)];
    while let Some((ca, cb)) = stack.pop() {
        let key = sorted_edge(ca, cb);
        if let Some(&m) = children.get(&key) {
            stack.push((m, cb));
            stack.push((ca, m));
        } else {
            out.push(key);
        }
    }
}

/// Concentric-shell split point along segment `(pa, pb)` with acute-angle protection (Shewchuk 1998).
fn segment_split_point(pa: [f64; 3], pb: [f64; 3], a_acute: bool, b_acute: bool) -> [f64; 3] {
    let len = dist3(pa, pb);
    if len <= 0.0 || a_acute == b_acute {
        return [
            0.5 * (pa[0] + pb[0]),
            0.5 * (pa[1] + pb[1]),
            0.5 * (pa[2] + pb[2]),
        ];
    }
    let exp = (0.5 * len).log2().floor();
    let r = 2.0_f64.powf(exp).clamp(0.25 * len, 0.5 * len);
    let t = if a_acute { r / len } else { 1.0 - r / len };
    [
        pa[0] + t * (pb[0] - pa[0]),
        pa[1] + t * (pb[1] - pa[1]),
        pa[2] + t * (pb[2] - pa[2]),
    ]
}

fn collect_directed_chain_excl_end(
    a: u32,
    b: u32,
    children: &BTreeMap<[u32; 2], u32>,
    out: &mut Vec<u32>,
) {
    let mut stack = vec![(a, b)];
    while let Some((ca, cb)) = stack.pop() {
        let key = sorted_edge(ca, cb);
        if let Some(&m) = children.get(&key) {
            stack.push((m, cb));
            stack.push((ca, m));
        } else {
            out.push(ca);
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn triangulate_plc_polygon_rec(
    t_orig: PlcTri3,
    poly: &[u32],
    dt: &Delaunay3,
    n_unit: [f64; 3],
    area_eps: f64,
    out_tris: &mut Vec<PlcTri3>,
    new_chords: &mut Vec<[u32; 2]>,
) {
    let mut work_stack: Vec<Vec<u32>> = vec![poly.to_vec()];
    while let Some(cur_poly) = work_stack.pop() {
        let k = cur_poly.len();
        if k < 3 {
            continue;
        }
        if k == 3 {
            let (p0, p1, p2) = (
                dt.pts[cur_poly[0] as usize],
                dt.pts[cur_poly[1] as usize],
                dt.pts[cur_poly[2] as usize],
            );
            let area = dot3(cross3(sub3(p1, p0), sub3(p2, p0)), n_unit);
            if area.abs() > area_eps {
                out_tris.push(PlcTri3 {
                    v: [cur_poly[0], cur_poly[1], cur_poly[2]],
                    ..t_orig
                });
            }
            continue;
        }

        let mut best: Option<(bool, f64, usize, usize)> = None;
        for i in 0..k {
            let pi = dt.pts[cur_poly[i] as usize];
            for j in (i + 2)..k {
                if i == 0 && j + 1 == k {
                    continue;
                }
                let pj = dt.pts[cur_poly[j] as usize];
                let d = sub3(pj, pi);
                let mut has_neg = false;
                let mut has_pos = false;
                for &pv in &cur_poly[(i + 1)..j] {
                    let s = dot3(cross3(d, sub3(dt.pts[pv as usize], pi)), n_unit);
                    if s.abs() > area_eps {
                        has_neg = true;
                        break;
                    }
                }
                if !has_neg {
                    continue;
                }
                for &pv in &cur_poly[(j + 1)..k] {
                    let s = dot3(cross3(d, sub3(dt.pts[pv as usize], pi)), n_unit);
                    if s.abs() > area_eps {
                        has_pos = true;
                        break;
                    }
                }
                if !has_pos {
                    for &pv in &cur_poly[..i] {
                        let s = dot3(cross3(d, sub3(dt.pts[pv as usize], pi)), n_unit);
                        if s.abs() > area_eps {
                            has_pos = true;
                            break;
                        }
                    }
                }
                if !has_pos {
                    continue;
                }
                let not_in_dt = !dt.has_edge(cur_poly[i], cur_poly[j]);
                let l2 = dot3(d, d);
                let better = match best {
                    None => true,
                    Some((b_not, b_l2, bi, bj)) => {
                        (!not_in_dt && b_not)
                            || (not_in_dt == b_not
                                && (l2.total_cmp(&b_l2) == std::cmp::Ordering::Less
                                    || (l2 == b_l2 && (i, j) < (bi, bj))))
                    }
                };
                if better {
                    best = Some((not_in_dt, l2, i, j));
                }
            }
        }

        let Some((not_in_dt, _, i, j)) = best else {
            // Choose fan apex maximizing valid non-collinear triangle count and minimum area; skip
            // degenerate collinear triangles (`|area| <= area_eps`).
            let tri_area = |a: u32, b: u32, c: u32| -> f64 {
                let pa = dt.pts[a as usize];
                let pb = dt.pts[b as usize];
                let pc = dt.pts[c as usize];
                dot3(cross3(sub3(pb, pa), sub3(pc, pa)), n_unit)
            };
            let mut best_apex = 0usize;
            let mut best_key: (usize, f64) = (0, -1.0);
            for apex in 0..k {
                let mut cnt = 0usize;
                let mut min_a = f64::INFINITY;
                let mut ok_signs = true;
                let mut sign = 0.0f64;
                for m in 1..(k - 1) {
                    let b = (apex + m) % k;
                    let c = (apex + m + 1) % k;
                    let a = tri_area(cur_poly[apex], cur_poly[b], cur_poly[c]);
                    if a.abs() > area_eps {
                        if sign == 0.0 {
                            sign = a.signum();
                        } else if a * sign < 0.0 {
                            ok_signs = false;
                            break;
                        }
                        cnt += 1;
                        min_a = min_a.min(a.abs());
                    }
                }
                if !ok_signs || cnt == 0 {
                    continue;
                }
                let key = (cnt, min_a);
                if key.0 > best_key.0 || (key.0 == best_key.0 && key.1 > best_key.1) {
                    best_key = key;
                    best_apex = apex;
                }
            }
            for m in 1..(k - 1) {
                let b = (best_apex + m) % k;
                let c = (best_apex + m + 1) % k;
                if tri_area(cur_poly[best_apex], cur_poly[b], cur_poly[c]).abs() > area_eps {
                    out_tris.push(PlcTri3 {
                        v: [cur_poly[best_apex], cur_poly[b], cur_poly[c]],
                        ..t_orig
                    });
                }
            }
            continue;
        };
        if not_in_dt {
            new_chords.push(sorted_edge(cur_poly[i], cur_poly[j]));
        }
        let sub1: Vec<u32> = cur_poly[i..=j].to_vec();
        let mut sub2: Vec<u32> = Vec::with_capacity(k - (j - i) + 2);
        sub2.extend_from_slice(&cur_poly[j..]);
        sub2.extend_from_slice(&cur_poly[..=i]);
        // Push sub2 first so sub1 pops first, matching the original recursive evaluation order.
        work_stack.push(sub2);
        work_stack.push(sub1);
    }
}

fn reconstruct_plc_tris_from_chains(
    orig_tris: &[PlcTri3],
    children: &BTreeMap<[u32; 2], u32>,
    dt: &Delaunay3,
) -> (Vec<PlcTri3>, Vec<[u32; 2]>) {
    let mut out_tris = Vec::with_capacity(orig_tris.len() * 2);
    let mut new_chords = Vec::new();
    let mut poly = Vec::new();
    for &t in orig_tris {
        poly.clear();
        collect_directed_chain_excl_end(t.v[0], t.v[1], children, &mut poly);
        collect_directed_chain_excl_end(t.v[1], t.v[2], children, &mut poly);
        collect_directed_chain_excl_end(t.v[2], t.v[0], children, &mut poly);
        if poly.len() <= 3 {
            out_tris.push(t);
            continue;
        }
        let (p0, p1, p2) = (
            dt.pts[t.v[0] as usize],
            dt.pts[t.v[1] as usize],
            dt.pts[t.v[2] as usize],
        );
        let n = cross3(sub3(p1, p0), sub3(p2, p0));
        let n2 = dot3(n, n);
        if n2 <= 1e-300 {
            continue;
        }
        let n_len = n2.sqrt();
        let n_unit = [n[0] / n_len, n[1] / n_len, n[2] / n_len];
        let area_eps = 1e-12 * n_len;
        triangulate_plc_polygon_rec(
            t,
            &poly,
            dt,
            n_unit,
            area_eps,
            &mut out_tris,
            &mut new_chords,
        );
    }
    (out_tris, new_chords)
}

/// Classifies true PLC feature edges (boundaries, creases, region/face/sheet seams, and
/// non-coplanar dihedral edges with `dot(n0, n1) < 1 - 1e-6`), excluding coplanar interior diagonals.
pub(super) fn classify_feature_edges(
    pts: &[[f64; 3]],
    tris: &[PlcTri3],
    creases: &[PlcCrease3],
) -> BTreeSet<[u32; 2]> {
    let mut normals: Vec<[f64; 3]> = Vec::with_capacity(tris.len());
    let mut edge_tris: BTreeMap<[u32; 2], Vec<usize>> = BTreeMap::new();
    for (ti, t) in tris.iter().enumerate() {
        let n = cross3(
            sub3(pts[t.v[1] as usize], pts[t.v[0] as usize]),
            sub3(pts[t.v[2] as usize], pts[t.v[0] as usize]),
        );
        let n2 = dot3(n, n);
        let nu = if n2 > 1e-300 {
            let inv = 1.0 / n2.sqrt();
            [n[0] * inv, n[1] * inv, n[2] * inv]
        } else {
            [0.0; 3]
        };
        normals.push(nu);
        for ek in [
            sorted_edge(t.v[0], t.v[1]),
            sorted_edge(t.v[1], t.v[2]),
            sorted_edge(t.v[2], t.v[0]),
        ] {
            edge_tris.entry(ek).or_default().push(ti);
        }
    }

    let mut features: BTreeSet<[u32; 2]> = BTreeSet::new();
    for cr in creases {
        if cr.v[0] != cr.v[1] {
            features.insert(sorted_edge(cr.v[0], cr.v[1]));
        }
    }
    for (ek, inc) in edge_tris {
        if inc.len() != 2 {
            features.insert(ek);
            continue;
        }
        let t0 = tris[inc[0]];
        let t1 = tris[inc[1]];
        let same_meta = t0.face_id == t1.face_id
            && t0.surface_id == t1.surface_id
            && t0.region_pos == t1.region_pos
            && t0.region_neg == t1.region_neg
            && t0.is_sheet == t1.is_sheet;
        if !same_meta || dot3(normals[inc[0]], normals[inc[1]]) < 1.0 - 1e-6 {
            features.insert(ek);
        }
    }
    features
}

fn aabb_box_dist3(alo: [f64; 3], ahi: [f64; 3], blo: [f64; 3], bhi: [f64; 3]) -> f64 {
    let gap = |a0: f64, a1: f64, b0: f64, b1: f64| -> f64 {
        if a1 < b0 {
            b0 - a1
        } else if b1 < a0 {
            a0 - b1
        } else {
            0.0
        }
    };
    let dx = gap(alo[0], ahi[0], blo[0], bhi[0]);
    let dy = gap(alo[1], ahi[1], blo[1], bhi[1]);
    let dz = gap(alo[2], ahi[2], blo[2], bhi[2]);
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// Conformally subdivides PLC feature edges exceeding `1.5 * local_h` (up to 10 passes).
pub(super) fn subdivide_plc_long_edges(
    pts: &mut Vec<[f64; 3]>,
    tris: &mut Vec<PlcTri3>,
    creases: &mut Vec<PlcCrease3>,
    plc: &PlcInput3,
    opts: &Cdt3dOptions,
    orbits: &mut PeriodicOrbits3,
) {
    let tri_target_h = |t: &PlcTri3, pts: &[[f64; 3]]| -> f64 {
        let mut h_tri = opts.max_edge_len.unwrap_or(f64::INFINITY);
        if let Some(rp) = t.region_pos {
            if let Some(&rh) = plc.region_sizes.get(&rp) {
                if rh > 0.0 && rh.is_finite() {
                    h_tri = h_tri.min(rh);
                }
            }
        }
        if let Some(rn) = t.region_neg {
            if let Some(&rh) = plc.region_sizes.get(&rn) {
                if rh > 0.0 && rh.is_finite() {
                    h_tri = h_tri.min(rh);
                }
            }
        }
        if let Some(&fh) = plc.face_sizes.get(&t.face_id) {
            if fh > 0.0 && fh.is_finite() {
                h_tri = h_tri.min(fh);
            }
        }
        if !plc.box_sizes.is_empty() {
            let p0 = pts[t.v[0] as usize];
            let p1 = pts[t.v[1] as usize];
            let p2 = pts[t.v[2] as usize];
            let tlo = [
                p0[0].min(p1[0]).min(p2[0]),
                p0[1].min(p1[1]).min(p2[1]),
                p0[2].min(p1[2]).min(p2[2]),
            ];
            let thi = [
                p0[0].max(p1[0]).max(p2[0]),
                p0[1].max(p1[1]).max(p2[1]),
                p0[2].max(p1[2]).max(p2[2]),
            ];
            for (blo, bhi, rf, bh) in &plc.box_sizes {
                let applies = rf.as_ref().is_none_or(|rids| {
                    [t.region_pos, t.region_neg]
                        .into_iter()
                        .flatten()
                        .any(|r| rids.contains(&r))
                });
                if applies && *bh > 0.0 && bh.is_finite() {
                    let d = aabb_box_dist3(tlo, thi, *blo, *bhi);
                    h_tri = h_tri.min(*bh + 0.3 * d);
                }
            }
        }
        h_tri
    };

    let push_two_split = |out: &mut Vec<PlcTri3>,
                          base: PlcTri3,
                          a: u32,
                          b: u32,
                          c: u32,
                          mab: u32,
                          mbc: u32,
                          pts: &[[f64; 3]]| {
        out.push(PlcTri3 {
            v: [mab, b, mbc],
            ..base
        });
        let d1 = sub3(pts[a as usize], pts[mbc as usize]);
        let d2 = sub3(pts[c as usize], pts[mab as usize]);
        if dot3(d1, d1) <= dot3(d2, d2) {
            out.push(PlcTri3 {
                v: [a, mab, mbc],
                ..base
            });
            out.push(PlcTri3 {
                v: [a, mbc, c],
                ..base
            });
        } else {
            out.push(PlcTri3 {
                v: [a, mab, c],
                ..base
            });
            out.push(PlcTri3 {
                v: [mab, mbc, c],
                ..base
            });
        }
    };

    let apply_tri_splits =
        |tris: &mut Vec<PlcTri3>, pts: &[[f64; 3]], split_mid: &BTreeMap<[u32; 2], u32>| {
            let mut next_tris = Vec::with_capacity(tris.len() * 2);
            for &t in tris.iter() {
                let [v0, v1, v2] = t.v;
                let s01 = split_mid.get(&sorted_edge(v0, v1)).copied();
                let s12 = split_mid.get(&sorted_edge(v1, v2)).copied();
                let s20 = split_mid.get(&sorted_edge(v2, v0)).copied();
                match (s01, s12, s20) {
                    (None, None, None) => next_tris.push(t),
                    (Some(m), None, None) => {
                        next_tris.push(PlcTri3 {
                            v: [v0, m, v2],
                            ..t
                        });
                        next_tris.push(PlcTri3 {
                            v: [m, v1, v2],
                            ..t
                        });
                    }
                    (None, Some(m), None) => {
                        next_tris.push(PlcTri3 {
                            v: [v1, m, v0],
                            ..t
                        });
                        next_tris.push(PlcTri3 {
                            v: [m, v2, v0],
                            ..t
                        });
                    }
                    (None, None, Some(m)) => {
                        next_tris.push(PlcTri3 {
                            v: [v2, m, v1],
                            ..t
                        });
                        next_tris.push(PlcTri3 {
                            v: [m, v0, v1],
                            ..t
                        });
                    }
                    (Some(mab), Some(mbc), None) => {
                        push_two_split(&mut next_tris, t, v0, v1, v2, mab, mbc, pts);
                    }
                    (None, Some(mab), Some(mbc)) => {
                        push_two_split(&mut next_tris, t, v1, v2, v0, mab, mbc, pts);
                    }
                    (Some(mbc), None, Some(mab)) => {
                        push_two_split(&mut next_tris, t, v2, v0, v1, mab, mbc, pts);
                    }
                    (Some(m01), Some(m12), Some(m20)) => {
                        next_tris.push(PlcTri3 {
                            v: [v0, m01, m20],
                            ..t
                        });
                        next_tris.push(PlcTri3 {
                            v: [m01, v1, m12],
                            ..t
                        });
                        next_tris.push(PlcTri3 {
                            v: [m20, m12, v2],
                            ..t
                        });
                        next_tris.push(PlcTri3 {
                            v: [m01, m12, m20],
                            ..t
                        });
                    }
                }
            }
            *tris = next_tris;
        };

    let max_plc_pts = (opts.max_steiner_points / 8).clamp(8_000, 64_000);
    for _pass in 0..10 {
        if pts.len() >= max_plc_pts {
            break;
        }
        let feature_edges = classify_feature_edges(pts, tris, creases);
        let mut edge_h: BTreeMap<[u32; 2], f64> = BTreeMap::new();
        for t in tris.iter() {
            let h_tri = tri_target_h(t, pts);
            if !h_tri.is_finite() {
                continue;
            }
            for ek in [
                sorted_edge(t.v[0], t.v[1]),
                sorted_edge(t.v[1], t.v[2]),
                sorted_edge(t.v[2], t.v[0]),
            ] {
                if feature_edges.contains(&ek) {
                    edge_h
                        .entry(ek)
                        .and_modify(|prev| *prev = prev.min(h_tri))
                        .or_insert(h_tri);
                }
            }
        }
        if edge_h.is_empty() {
            break;
        }
        if !orbits.is_empty() {
            let keys: Vec<[u32; 2]> = edge_h.keys().copied().collect();
            for ek in keys {
                if let Some(siblings) = orbits.edge_orbit_in_set(ek[0], ek[1], &feature_edges) {
                    let min_h = siblings
                        .iter()
                        .filter_map(|&(u, v, _)| edge_h.get(&sorted_edge(u, v)).copied())
                        .fold(f64::INFINITY, f64::min);
                    if min_h.is_finite() {
                        for &(u, v, _) in &siblings {
                            edge_h.insert(sorted_edge(u, v), min_h);
                        }
                    }
                }
            }
        }
        let mut split_mid: BTreeMap<[u32; 2], u32> = BTreeMap::new();
        for (&ek, &h) in &edge_h {
            if split_mid.contains_key(&ek) {
                continue;
            }
            if dist3(pts[ek[0] as usize], pts[ek[1] as usize]) > 1.5 * h {
                if let Some(siblings) = orbits.edge_orbit_in_set(ek[0], ek[1], &feature_edges) {
                    let (u_rep, v_rep, _) = siblings[0];
                    let pa = pts[u_rep as usize];
                    let pb = pts[v_rep as usize];
                    let mid_rep = [
                        0.5 * (pa[0] + pb[0]),
                        0.5 * (pa[1] + pb[1]),
                        0.5 * (pa[2] + pb[2]),
                    ];
                    let mut orbit_members = Vec::with_capacity(siblings.len());
                    for (ui, vi, sh) in siblings {
                        let ek_i = sorted_edge(ui, vi);
                        if let std::collections::btree_map::Entry::Vacant(e) = split_mid.entry(ek_i)
                        {
                            let mv_i = pts.len() as u32;
                            pts.push([mid_rep[0] + sh[0], mid_rep[1] + sh[1], mid_rep[2] + sh[2]]);
                            e.insert(mv_i);
                            orbit_members.push((mv_i, sh));
                        }
                    }
                    orbits.register_vertex_orbit(orbit_members);
                } else {
                    let pa = pts[ek[0] as usize];
                    let pb = pts[ek[1] as usize];
                    let mv = pts.len() as u32;
                    pts.push([
                        0.5 * (pa[0] + pb[0]),
                        0.5 * (pa[1] + pb[1]),
                        0.5 * (pa[2] + pb[2]),
                    ]);
                    split_mid.insert(ek, mv);
                }
            }
        }
        if split_mid.is_empty() {
            break;
        }
        apply_tri_splits(tris, pts, &split_mid);
        let mut next_creases = Vec::with_capacity(creases.len() * 2);
        for &cr in creases.iter() {
            if let Some(&m) = split_mid.get(&sorted_edge(cr.v[0], cr.v[1])) {
                next_creases.push(PlcCrease3 {
                    v: [cr.v[0], m],
                    ..cr
                });
                next_creases.push(PlcCrease3 {
                    v: [m, cr.v[1]],
                    ..cr
                });
            } else {
                next_creases.push(cr);
            }
        }
        *creases = next_creases;
    }
    if !orbits.is_empty() {
        orbits.sync_periodic_patches(tris, pts, creases, true);
    }
}

#[inline]
fn point_in_tri_2d(p: [f64; 2], a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> bool {
    let den = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    if den.abs() <= 1e-300 {
        return false;
    }
    let s0 = ((b[0] - p[0]) * (c[1] - p[1]) - (b[1] - p[1]) * (c[0] - p[0])) / den;
    let s1 = ((c[0] - p[0]) * (a[1] - p[1]) - (c[1] - p[1]) * (a[0] - p[0])) / den;
    let s2 = 1.0 - s0 - s1;
    s0 >= -1e-6 && s1 >= -1e-6 && s2 >= -1e-6
}

fn recognize_coplanar_dt_faces(
    orig_tris: &[PlcTri3],
    feature_edges: &BTreeSet<[u32; 2]>,
    seg_children: &BTreeMap<[u32; 2], u32>,
    dt: &Delaunay3,
    diag: f64,
    orbits: &PeriodicOrbits3,
) -> (Vec<PlcTri3>, Vec<Vec<PlcTri3>>) {
    let mut normals: Vec<[f64; 3]> = Vec::with_capacity(orig_tris.len());
    let mut areas: Vec<f64> = Vec::with_capacity(orig_tris.len());
    let mut edge_to_tris: BTreeMap<[u32; 2], Vec<usize>> = BTreeMap::new();
    for (ti, t) in orig_tris.iter().enumerate() {
        let n = cross3(
            sub3(dt.pts[t.v[1] as usize], dt.pts[t.v[0] as usize]),
            sub3(dt.pts[t.v[2] as usize], dt.pts[t.v[0] as usize]),
        );
        let n_len = dot3(n, n).sqrt();
        areas.push(0.5 * n_len);
        normals.push(if n_len > 1e-300 {
            [n[0] / n_len, n[1] / n_len, n[2] / n_len]
        } else {
            [0.0; 3]
        });
        for ek in [
            sorted_edge(t.v[0], t.v[1]),
            sorted_edge(t.v[1], t.v[2]),
            sorted_edge(t.v[2], t.v[0]),
        ] {
            edge_to_tris.entry(ek).or_default().push(ti);
        }
    }

    let mut visited = vec![false; orig_tris.len()];
    let mut patches: Vec<Vec<usize>> = Vec::new();
    let mut q = VecDeque::new();
    for start in 0..orig_tris.len() {
        if visited[start] {
            continue;
        }
        visited[start] = true;
        q.push_back(start);
        let mut patch = Vec::new();
        while let Some(ti) = q.pop_front() {
            patch.push(ti);
            let t = orig_tris[ti];
            for ek in [
                sorted_edge(t.v[0], t.v[1]),
                sorted_edge(t.v[1], t.v[2]),
                sorted_edge(t.v[2], t.v[0]),
            ] {
                if feature_edges.contains(&ek) {
                    continue;
                }
                let Some(inc) = edge_to_tris.get(&ek) else {
                    continue;
                };
                if inc.len() != 2 {
                    continue;
                }
                let nb = if inc[0] == ti { inc[1] } else { inc[0] };
                if visited[nb] {
                    continue;
                }
                let tn = orig_tris[nb];
                let same_meta = t.face_id == tn.face_id
                    && t.surface_id == tn.surface_id
                    && t.region_pos == tn.region_pos
                    && t.region_neg == tn.region_neg
                    && t.is_sheet == tn.is_sheet;
                if same_meta && dot3(normals[ti], normals[nb]) > 1.0 - 1e-6 {
                    visited[nb] = true;
                    q.push_back(nb);
                }
            }
        }
        patches.push(patch);
    }

    let mut rebuilt = Vec::with_capacity(orig_tris.len() * 2);
    let mut pending_patches = Vec::new();
    let mut periodic_recon: Vec<Vec<PlcTri3>> = Vec::new();
    let plane_tol = 1e-6 * diag;

    for patch in patches {
        let is_periodic = !orbits.is_empty()
            && patch
                .first()
                .is_some_and(|&ti| orbits.is_periodic_face(orig_tris[ti].face_id));
        if patch.len() == 1 {
            let t = orig_tris[patch[0]];
            let unsplit = !seg_children.contains_key(&sorted_edge(t.v[0], t.v[1]))
                && !seg_children.contains_key(&sorted_edge(t.v[1], t.v[2]))
                && !seg_children.contains_key(&sorted_edge(t.v[2], t.v[0]));
            if unsplit {
                if is_periodic {
                    periodic_recon.push(vec![t]);
                } else {
                    rebuilt.push(t);
                    if !dt.has_face(t.v[0], t.v[1], t.v[2]) {
                        pending_patches.push(vec![t]);
                    }
                }
                continue;
            }
        }
        if is_periodic {
            let p_orig: Vec<PlcTri3> = patch.into_iter().map(|ti| orig_tris[ti]).collect();
            let (mut p_tris, _) = reconstruct_plc_tris_from_chains(&p_orig, seg_children, dt);
            lawson_flip_plc_tris(&mut p_tris, &dt.pts);
            periodic_recon.push(p_tris);
            continue;
        }

        let Some(&best_ti) = patch
            .iter()
            .max_by(|&&a, &&b| areas[a].total_cmp(&areas[b]))
        else {
            continue;
        };
        let n_unit = normals[best_ti];
        if dot3(n_unit, n_unit) <= 0.5 {
            continue;
        }
        let p0 = dt.pts[orig_tris[best_ti].v[0] as usize];
        let seed_ax = if n_unit[0].abs() < 0.9 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let u_raw = cross3(n_unit, seed_ax);
        let u_len = dot3(u_raw, u_raw).sqrt();
        let u_ax = [u_raw[0] / u_len, u_raw[1] / u_len, u_raw[2] / u_len];
        let v_ax = cross3(n_unit, u_ax);
        let proj2d = |p: [f64; 3]| -> [f64; 2] {
            let d = sub3(p, p0);
            [dot3(d, u_ax), dot3(d, v_ax)]
        };

        let mut patch_area = 0.0f64;
        let mut patch_2d: Vec<([f64; 2], [f64; 2], [f64; 2])> = Vec::with_capacity(patch.len());
        let mut patch_verts: BTreeSet<u32> = BTreeSet::new();
        let mut chain_buf = Vec::new();
        for &ti in &patch {
            let t = orig_tris[ti];
            let q0 = proj2d(dt.pts[t.v[0] as usize]);
            let q1 = proj2d(dt.pts[t.v[1] as usize]);
            let q2 = proj2d(dt.pts[t.v[2] as usize]);
            patch_area +=
                0.5 * ((q1[0] - q0[0]) * (q2[1] - q0[1]) - (q1[1] - q0[1]) * (q2[0] - q0[0])).abs();
            patch_2d.push((q0, q1, q2));
            for k in 0..3 {
                let ea = t.v[k];
                let eb = t.v[(k + 1) % 3];
                patch_verts.insert(ea);
                patch_verts.insert(eb);
                chain_buf.clear();
                collect_directed_chain_excl_end(ea, eb, seg_children, &mut chain_buf);
                for &v in &chain_buf {
                    patch_verts.insert(v);
                }
            }
        }

        let mut cand_faces: BTreeSet<[u32; 3]> = BTreeSet::new();
        for &v in &patch_verts {
            if let Some(ts) = dt.vert_tets.get(v as usize) {
                for &ti in ts {
                    if !dt.tets[ti as usize].alive {
                        continue;
                    }
                    let tv = dt.tets[ti as usize].v;
                    for k in 0..4 {
                        let f = OUTWARD_FACE[k];
                        let (a, b, c) = (tv[f[0]], tv[f[1]], tv[f[2]]);
                        if Delaunay3::is_super(a)
                            || Delaunay3::is_super(b)
                            || Delaunay3::is_super(c)
                        {
                            continue;
                        }
                        if patch_verts.contains(&a)
                            && patch_verts.contains(&b)
                            && patch_verts.contains(&c)
                        {
                            cand_faces.insert(sorted_face(a, b, c));
                        }
                    }
                }
            }
        }

        let in_patch = |q: [f64; 2]| -> bool {
            patch_2d
                .iter()
                .any(|&(a, b, c)| point_in_tri_2d(q, a, b, c))
        };
        let template = orig_tris[patch[0]];
        let mut matched: Vec<PlcTri3> = Vec::new();
        let mut matched_2d: Vec<[[f64; 2]; 3]> = Vec::new();
        let mut matched_area = 0.0f64;
        for fk in cand_faces {
            let (pa, pb, pc) = (
                dt.pts[fk[0] as usize],
                dt.pts[fk[1] as usize],
                dt.pts[fk[2] as usize],
            );
            if dot3(sub3(pa, p0), n_unit).abs() > plane_tol
                || dot3(sub3(pb, p0), n_unit).abs() > plane_tol
                || dot3(sub3(pc, p0), n_unit).abs() > plane_tol
            {
                continue;
            }
            let (qa, qb, qc) = (proj2d(pa), proj2d(pb), proj2d(pc));
            let area =
                0.5 * ((qb[0] - qa[0]) * (qc[1] - qa[1]) - (qb[1] - qa[1]) * (qc[0] - qa[0])).abs();
            if area <= 1e-12 * patch_area {
                continue;
            }
            let cen = [(qa[0] + qb[0] + qc[0]) / 3.0, (qa[1] + qb[1] + qc[1]) / 3.0];
            let m01 = [0.5 * (qa[0] + qb[0]), 0.5 * (qa[1] + qb[1])];
            let m12 = [0.5 * (qb[0] + qc[0]), 0.5 * (qb[1] + qc[1])];
            let m20 = [0.5 * (qc[0] + qa[0]), 0.5 * (qc[1] + qa[1])];
            if in_patch(cen) && in_patch(m01) && in_patch(m12) && in_patch(m20) {
                let mut tv = fk;
                let mut q_tri = [qa, qb, qc];
                if dot3(cross3(sub3(pb, pa), sub3(pc, pa)), n_unit) < 0.0 {
                    tv.swap(1, 2);
                    q_tri.swap(1, 2);
                }
                matched_area += area;
                matched.push(PlcTri3 { v: tv, ..template });
                matched_2d.push(q_tri);
            }
        }

        // Verify `matched` forms a valid, single-sheet 2D planar triangulation (no double-walled
        // sliver shells sharing > 2 faces on an edge or folding two faces to the same side).
        let mut matched_valid = !matched.is_empty()
            && patch_area > 0.0
            && (matched_area - patch_area).abs() <= 1e-6 * patch_area;
        if matched_valid {
            type EdgeOpp2d = BTreeMap<[u32; 2], Vec<([f64; 2], [f64; 2], [f64; 2])>>;
            let mut edge_opp: EdgeOpp2d = BTreeMap::new();
            for (tri, qtri) in matched.iter().zip(&matched_2d) {
                for (a, b, c) in [(0usize, 1usize, 2usize), (1, 2, 0), (2, 0, 1)] {
                    let va = tri.v[a];
                    let vb = tri.v[b];
                    let ek = sorted_edge(va, vb);
                    let (qa, qb, qc) = if va <= vb {
                        (qtri[a], qtri[b], qtri[c])
                    } else {
                        (qtri[b], qtri[a], qtri[c])
                    };
                    let entry = edge_opp.entry(ek).or_default();
                    entry.push((qa, qb, qc));
                    if entry.len() > 2 {
                        matched_valid = false;
                        break;
                    }
                }
                if !matched_valid {
                    break;
                }
            }
            if matched_valid {
                for opp in edge_opp.values() {
                    if opp.len() == 2 {
                        let o0 = orient2d_f64(opp[0].0, opp[0].1, opp[0].2);
                        let o1 = orient2d_f64(opp[1].0, opp[1].1, opp[1].2);
                        if o0 * o1 >= 0.0 {
                            matched_valid = false;
                            break;
                        }
                    }
                }
            }
        }

        if matched_valid {
            rebuilt.append(&mut matched);
        } else {
            let p_orig: Vec<PlcTri3> = patch.into_iter().map(|ti| orig_tris[ti]).collect();
            let (mut p_tris, _) = reconstruct_plc_tris_from_chains(&p_orig, seg_children, dt);
            lawson_flip_plc_tris(&mut p_tris, &dt.pts);
            let any_missing = p_tris.iter().any(|t| !dt.has_face(t.v[0], t.v[1], t.v[2]));
            rebuilt.extend_from_slice(&p_tris);
            if any_missing {
                pending_patches.push(p_tris);
            }
        }
    }

    if !periodic_recon.is_empty() {
        let p_orbits = orbits.group_pending_patch_orbits(&periodic_recon, &dt.pts);
        let mut in_orbit = vec![false; periodic_recon.len()];
        for grp in p_orbits {
            let rep_idx = grp[0].0;
            let rep_tris = periodic_recon[rep_idx].clone();
            let mut synced: Vec<Vec<PlcTri3>> = Vec::with_capacity(grp.len());
            for &(pi, sh) in &grp {
                in_orbit[pi] = true;
                if pi == rep_idx {
                    synced.push(rep_tris.clone());
                } else {
                    let img_tris = &periodic_recon[pi];
                    let img_template = img_tris[0];
                    let mut n_sum = [0.0f64; 3];
                    for &t in img_tris {
                        let tn = cross3(
                            sub3(dt.pts[t.v[1] as usize], dt.pts[t.v[0] as usize]),
                            sub3(dt.pts[t.v[2] as usize], dt.pts[t.v[0] as usize]),
                        );
                        n_sum = [n_sum[0] + tn[0], n_sum[1] + tn[1], n_sum[2] + tn[2]];
                    }
                    let mut mapped_ok = true;
                    let mut out_img = Vec::with_capacity(rep_tris.len());
                    for &rt in &rep_tris {
                        let (Some(m0), Some(m1), Some(m2)) = (
                            orbits.map_vertex_shift(rt.v[0], sh),
                            orbits.map_vertex_shift(rt.v[1], sh),
                            orbits.map_vertex_shift(rt.v[2], sh),
                        ) else {
                            mapped_ok = false;
                            break;
                        };
                        let mut v = [m0, m1, m2];
                        let tn = cross3(
                            sub3(dt.pts[v[1] as usize], dt.pts[v[0] as usize]),
                            sub3(dt.pts[v[2] as usize], dt.pts[v[0] as usize]),
                        );
                        if dot3(tn, n_sum) < 0.0 {
                            v.swap(1, 2);
                        }
                        out_img.push(PlcTri3 { v, ..img_template });
                    }
                    if mapped_ok {
                        synced.push(out_img);
                    } else {
                        synced.push(img_tris.clone());
                    }
                }
            }
            let any_missing = synced.iter().any(|pts_list| {
                pts_list
                    .iter()
                    .any(|t| !dt.has_face(t.v[0], t.v[1], t.v[2]))
            });
            for p_tris in synced {
                rebuilt.extend_from_slice(&p_tris);
                if any_missing {
                    pending_patches.push(p_tris);
                }
            }
        }
        for (pi, p_tris) in periodic_recon.into_iter().enumerate() {
            if !in_orbit[pi] {
                let any_missing = p_tris.iter().any(|t| !dt.has_face(t.v[0], t.v[1], t.v[2]));
                rebuilt.extend_from_slice(&p_tris);
                if any_missing {
                    pending_patches.push(p_tris);
                }
            }
        }
    }

    (rebuilt, pending_patches)
}

#[inline]
fn orient2d_f64(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

#[inline]
fn point_strictly_in_tri_2d(p: [f64; 2], t: [[f64; 2]; 3]) -> bool {
    let den = orient2d_f64(t[0], t[1], t[2]);
    if den.abs() <= 1e-300 {
        return false;
    }
    let s0 = orient2d_f64(t[1], t[2], p) / den;
    let s1 = orient2d_f64(t[2], t[0], p) / den;
    let s2 = 1.0 - s0 - s1;
    s0 > 1e-7 && s1 > 1e-7 && s2 > 1e-7
}

fn tris_overlap_open_2d(a: [[f64; 2]; 3], b: [[f64; 2]; 3]) -> bool {
    let alo = [
        a[0][0].min(a[1][0]).min(a[2][0]),
        a[0][1].min(a[1][1]).min(a[2][1]),
    ];
    let ahi = [
        a[0][0].max(a[1][0]).max(a[2][0]),
        a[0][1].max(a[1][1]).max(a[2][1]),
    ];
    let blo = [
        b[0][0].min(b[1][0]).min(b[2][0]),
        b[0][1].min(b[1][1]).min(b[2][1]),
    ];
    let bhi = [
        b[0][0].max(b[1][0]).max(b[2][0]),
        b[0][1].max(b[1][1]).max(b[2][1]),
    ];
    if ahi[0] < blo[0] || bhi[0] < alo[0] || ahi[1] < blo[1] || bhi[1] < alo[1] {
        return false;
    }
    let aa = orient2d_f64(a[0], a[1], a[2]).abs();
    let ab = orient2d_f64(b[0], b[1], b[2]).abs();
    if aa <= 1e-300 || ab <= 1e-300 {
        return false;
    }
    let cen_a = [
        (a[0][0] + a[1][0] + a[2][0]) / 3.0,
        (a[0][1] + a[1][1] + a[2][1]) / 3.0,
    ];
    let cen_b = [
        (b[0][0] + b[1][0] + b[2][0]) / 3.0,
        (b[0][1] + b[1][1] + b[2][1]) / 3.0,
    ];
    if point_strictly_in_tri_2d(cen_a, b) || point_strictly_in_tri_2d(cen_b, a) {
        return true;
    }
    for &p in &a {
        if point_strictly_in_tri_2d(p, b) {
            return true;
        }
    }
    for &p in &b {
        if point_strictly_in_tri_2d(p, a) {
            return true;
        }
    }
    let ea_scale = aa.sqrt().max(1e-30) * ab.sqrt().max(1e-30) * 1e-7;
    for i in 0..3 {
        let (p0, p1) = (a[i], a[(i + 1) % 3]);
        for j in 0..3 {
            let (q0, q1) = (b[j], b[(j + 1) % 3]);
            let o1 = orient2d_f64(p0, p1, q0);
            let o2 = orient2d_f64(p0, p1, q1);
            let o3 = orient2d_f64(q0, q1, p0);
            let o4 = orient2d_f64(q0, q1, p1);
            if ((o1 > ea_scale && o2 < -ea_scale) || (o1 < -ea_scale && o2 > ea_scale))
                && ((o3 > ea_scale && o4 < -ea_scale) || (o3 < -ea_scale && o4 > ea_scale))
            {
                return true;
            }
        }
    }
    false
}

fn segment_hits_tri(p0: [f64; 3], p1: [f64; 3], ta: [f64; 3], tb: [f64; 3], tc: [f64; 3]) -> bool {
    let o0 = tet_orient(ta, tb, tc, p0);
    let o1 = tet_orient(ta, tb, tc, p1);
    if (o0 > 0.0 && o1 > 0.0) || (o0 < 0.0 && o1 < 0.0) {
        return false;
    }
    if o0 == 0.0 && o1 == 0.0 {
        let n = cross3(sub3(tb, ta), sub3(tc, ta));
        let ax = if n[0].abs() >= n[1].abs() && n[0].abs() >= n[2].abs() {
            0
        } else if n[1].abs() >= n[2].abs() {
            1
        } else {
            2
        };
        let drop_ax = |p: [f64; 3]| -> [f64; 2] {
            match ax {
                0 => [p[1], p[2]],
                1 => [p[0], p[2]],
                _ => [p[0], p[1]],
            }
        };
        let (q0, q1) = (drop_ax(p0), drop_ax(p1));
        let (a2, b2, c2) = (drop_ax(ta), drop_ax(tb), drop_ax(tc));
        if point_in_tri_2d_strict(q0, a2, b2, c2, -1e-9)
            || point_in_tri_2d_strict(q1, a2, b2, c2, -1e-9)
        {
            return true;
        }
        let seg2d_hit = |u0: [f64; 2], u1: [f64; 2], v0: [f64; 2], v1: [f64; 2]| -> bool {
            if u0[0].max(u1[0]) < v0[0].min(v1[0])
                || v0[0].max(v1[0]) < u0[0].min(u1[0])
                || u0[1].max(u1[1]) < v0[1].min(v1[1])
                || v0[1].max(v1[1]) < u0[1].min(u1[1])
            {
                return false;
            }
            let s1 = orient2d_f64(u0, u1, v0);
            let s2 = orient2d_f64(u0, u1, v1);
            let s3 = orient2d_f64(v0, v1, u0);
            let s4 = orient2d_f64(v0, v1, u1);
            if ((s1 > 0.0 && s2 < 0.0) || (s1 < 0.0 && s2 > 0.0))
                && ((s3 > 0.0 && s4 < 0.0) || (s3 < 0.0 && s4 > 0.0))
            {
                return true;
            }
            let on_seg = |a: [f64; 2], b: [f64; 2], p: [f64; 2]| -> bool {
                p[0] >= a[0].min(b[0]) - 1e-12
                    && p[0] <= a[0].max(b[0]) + 1e-12
                    && p[1] >= a[1].min(b[1]) - 1e-12
                    && p[1] <= a[1].max(b[1]) + 1e-12
            };
            let lu = (u1[0] - u0[0]).hypot(u1[1] - u0[1]);
            let lv = (v1[0] - v0[0]).hypot(v1[1] - v0[1]);
            let eps = 1e-12 * (lu * lv).max(1e-30);
            (s1.abs() <= eps && on_seg(u0, u1, v0))
                || (s2.abs() <= eps && on_seg(u0, u1, v1))
                || (s3.abs() <= eps && on_seg(v0, v1, u0))
                || (s4.abs() <= eps && on_seg(v0, v1, u1))
        };
        return seg2d_hit(q0, q1, a2, b2) || seg2d_hit(q0, q1, b2, c2) || seg2d_hit(q0, q1, c2, a2);
    }
    let s0 = tet_orient(p0, p1, ta, tb);
    let s1 = tet_orient(p0, p1, tb, tc);
    let s2 = tet_orient(p0, p1, tc, ta);
    (s0 >= 0.0 && s1 >= 0.0 && s2 >= 0.0) || (s0 <= 0.0 && s1 <= 0.0 && s2 <= 0.0)
}

#[inline]
fn same_cyclic_face(a: [u32; 3], b: [u32; 3]) -> bool {
    a == b || [a[1], a[2], a[0]] == b || [a[2], a[0], a[1]] == b
}

fn ray_hit_tri(
    orig: [f64; 3],
    dir: [f64; 3],
    a: [f64; 3],
    b: [f64; 3],
    c: [f64; 3],
    t_min: f64,
) -> Option<f64> {
    let e1 = sub3(b, a);
    let e2 = sub3(c, a);
    let pvec = cross3(dir, e2);
    let det = dot3(e1, pvec);
    if det.abs() <= 1e-300 || !det.is_finite() {
        return None;
    }
    let inv_det = 1.0 / det;
    let tvec = sub3(orig, a);
    let u = dot3(tvec, pvec) * inv_det;
    if u < -1e-9 || u > 1.0 + 1e-9 {
        return None;
    }
    let qvec = cross3(tvec, e1);
    let v = dot3(dir, qvec) * inv_det;
    if v < -1e-9 || u + v > 1.0 + 1e-9 {
        return None;
    }
    let t = dot3(e2, qvec) * inv_det;
    (t > t_min && t.is_finite()).then_some(t)
}

fn try_local_delaunay_shell(
    pts: &mut Vec<[f64; 3]>,
    rem: &[[u32; 3]],
    steiner_fac: &mut usize,
) -> Option<Vec<[u32; 4]>> {
    if rem.len() < 4 || rem.len() > 1024 {
        return None;
    }
    let mut vset = BTreeSet::new();
    for &f in rem {
        vset.extend(f.iter().copied());
    }
    let local_verts: Vec<u32> = vset.into_iter().collect();
    if local_verts.len() < 4 {
        return None;
    }
    let g2l = |gv: u32| -> Option<u32> {
        local_verts
            .binary_search(&gv)
            .ok()
            .map(|idx| (4 + idx) as u32)
    };
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for &gv in &local_verts {
        let p = pts[gv as usize];
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let rem_diag = dist3(lo, hi);
    if !(rem_diag > 1e-30 && rem_diag.is_finite()) {
        return None;
    }
    let mut sub = Delaunay3::new(lo, hi);
    for &gv in &local_verts {
        sub.push_point(pts[gv as usize]);
    }
    for idx in 0..local_verts.len() {
        if !sub.insert_vertex((4 + idx) as u32, None, None) {
            return None;
        }
    }
    sub.compact();

    let mut rem_local: BTreeMap<[u32; 3], [u32; 3]> = BTreeMap::new();
    for &[a, b, c] in rem {
        let la = g2l(a)?;
        let lb = g2l(b)?;
        let lc = g2l(c)?;
        if rem_local
            .insert(sorted_face(la, lb, lc), [la, lb, lc])
            .is_some()
        {
            return None;
        }
    }

    let mut rem_edges: BTreeSet<[u32; 2]> = BTreeSet::new();
    for &[la, lb, lc] in rem_local.values() {
        rem_edges.insert(sorted_edge(la, lb));
        rem_edges.insert(sorted_edge(lb, lc));
        rem_edges.insert(sorted_edge(lc, la));
    }

    let mut edge_buf = Vec::new();
    let run_local_flips =
        |sub: &mut Delaunay3, edge_buf: &mut Vec<u32>, edge_passes: usize, face_passes: usize| {
            for _ in 0..edge_passes {
                let miss_e: Vec<[u32; 2]> = rem_edges
                    .iter()
                    .copied()
                    .filter(|&[ea, eb]| !sub.has_edge(ea, eb))
                    .collect();
                if miss_e.is_empty() {
                    break;
                }
                let mut flipped = false;
                for [ea, eb] in miss_e {
                    if !sub.has_edge(ea, eb)
                        && (sub.try_recover_edge_23_flip(ea, eb)
                            || sub.try_recover_edge_44_flip(ea, eb))
                    {
                        flipped = true;
                    }
                }
                if !flipped {
                    break;
                }
            }
            for _ in 0..face_passes {
                let missing: Vec<[u32; 3]> = rem_local
                    .values()
                    .copied()
                    .filter(|&[la, lb, lc]| !sub.has_face(la, lb, lc))
                    .collect();
                if missing.is_empty() {
                    break;
                }
                let mut flipped = false;
                for [la, lb, lc] in missing {
                    if !sub.has_face(la, lb, lc)
                        && sub.try_recover_face_32_flip(la, lb, lc, None, edge_buf)
                    {
                        flipped = true;
                    }
                }
                if !flipped {
                    break;
                }
            }
        };

    run_local_flips(&mut sub, &mut edge_buf, 4, 2);

    let mut extra_pts: Vec<[f64; 3]> = Vec::new();
    for _step in 0..16 {
        let miss_f: Vec<[u32; 3]> = rem_local
            .values()
            .copied()
            .filter(|&[la, lb, lc]| !sub.has_face(la, lb, lc))
            .collect();
        if miss_f.is_empty() {
            break;
        }
        let mut inserted = false;
        for [la, lb, lc] in miss_f {
            let (pa, pb, pc) = (
                sub.pts[la as usize],
                sub.pts[lb as usize],
                sub.pts[lc as usize],
            );
            let cen = [
                (pa[0] + pb[0] + pc[0]) / 3.0,
                (pa[1] + pb[1] + pc[1]) / 3.0,
                (pa[2] + pb[2] + pc[2]) / 3.0,
            ];
            let n_raw = cross3(sub3(pc, pa), sub3(pb, pa));
            let n_len = dot3(n_raw, n_raw).sqrt();
            if !(n_len > 1e-300 && n_len.is_finite()) {
                continue;
            }
            let n_in = [n_raw[0] / n_len, n_raw[1] / n_len, n_raw[2] / n_len];
            let self_fk = sorted_face(la, lb, lc);
            let mut min_t = f64::INFINITY;
            let mut hits = 0usize;
            for (fk, &[oa, ob, oc]) in &rem_local {
                if *fk == self_fk {
                    continue;
                }
                if let Some(ht) = ray_hit_tri(
                    cen,
                    n_in,
                    sub.pts[oa as usize],
                    sub.pts[ob as usize],
                    sub.pts[oc as usize],
                    1e-12 * rem_diag,
                ) {
                    hits += 1;
                    min_t = min_t.min(ht);
                }
            }
            if hits % 2 == 1 && min_t.is_finite() && min_t > 1e-8 * rem_diag {
                let lmin = dist3(pa, pb).min(dist3(pb, pc)).min(dist3(pc, pa));
                let delta = (0.25 * min_t).min(0.25 * lmin);
                let p_in = [
                    cen[0] + delta * n_in[0],
                    cen[1] + delta * n_in[1],
                    cen[2] + delta * n_in[2],
                ];
                if tet_orient(pa, pc, pb, p_in) > 0.0 && tet_det6_f64(pa, pc, pb, p_in) > 0.0 {
                    let sv = sub.push_point(p_in);
                    if sub.insert_vertex(sv, None, None) {
                        extra_pts.push(p_in);
                        inserted = true;
                        break;
                    } else {
                        sub.pop_point();
                    }
                }
            }
        }
        if !inserted {
            break;
        }
        run_local_flips(&mut sub, &mut edge_buf, 2, 2);
    }

    let mut cls = vec![0u8; sub.tets.len()];
    let mut q: VecDeque<u32> = VecDeque::new();
    for (ti, t) in sub.tets.iter().enumerate() {
        if t.alive && t.v.iter().any(|&v| Delaunay3::is_super(v)) {
            cls[ti] = 2;
            q.push_back(ti as u32);
        }
    }
    for (fk, &[la, lb, lc]) in &rem_local {
        let [ta, tb] = sub.find_face_tets(la, lb, lc)?;
        for ti in [ta, tb] {
            if ti == NONE || !sub.tets[ti as usize].alive {
                continue;
            }
            let opp = sub.tets[ti as usize]
                .v
                .iter()
                .copied()
                .find(|v| !fk.contains(v))?;
            let o = tet_orient(
                sub.pts[la as usize],
                sub.pts[lc as usize],
                sub.pts[lb as usize],
                sub.pts[opp as usize],
            );
            if o == 0.0 {
                return None;
            }
            let want = if o > 0.0 { 1u8 } else { 2u8 };
            if cls[ti as usize] != 0 && cls[ti as usize] != want {
                return None;
            }
            if cls[ti as usize] == 0 {
                cls[ti as usize] = want;
                q.push_back(ti);
            }
        }
    }
    while let Some(ti) = q.pop_front() {
        let c = cls[ti as usize];
        let t = sub.tets[ti as usize];
        for k in 0..4 {
            let nb = t.nb[k];
            if nb == NONE || !sub.tets[nb as usize].alive {
                continue;
            }
            let f = OUTWARD_FACE[k];
            let fk = sorted_face(t.v[f[0]], t.v[f[1]], t.v[f[2]]);
            if rem_local.contains_key(&fk) {
                continue;
            }
            if cls[nb as usize] == 0 {
                cls[nb as usize] = c;
                q.push_back(nb);
            } else if cls[nb as usize] != c {
                return None;
            }
        }
    }

    let base_global = pts.len();
    let n_local_base = local_verts.len();
    let map_lv = |lv: u32| -> u32 {
        let idx = (lv - 4) as usize;
        if idx < n_local_base {
            local_verts[idx]
        } else {
            (base_global + (idx - n_local_base)) as u32
        }
    };
    let get_pt = |gv: u32| -> [f64; 3] {
        let g = gv as usize;
        if g < base_global {
            pts[g]
        } else {
            extra_pts[g - base_global]
        }
    };

    let mut out_tets: Vec<[u32; 4]> = Vec::new();
    for (ti, t) in sub.tets.iter().enumerate() {
        if !t.alive || cls[ti] != 1 {
            continue;
        }
        if t.v.iter().any(|&v| Delaunay3::is_super(v)) {
            return None;
        }
        let gv = t.v.map(map_lv);
        if tet_orient(get_pt(gv[0]), get_pt(gv[1]), get_pt(gv[2]), get_pt(gv[3])) <= 0.0
            || tet_det6_f64(get_pt(gv[0]), get_pt(gv[1]), get_pt(gv[2]), get_pt(gv[3])) <= 0.0
        {
            return None;
        }
        out_tets.push(gv);
    }
    if out_tets.is_empty() {
        return None;
    }
    pts.extend_from_slice(&extra_pts);
    *steiner_fac += extra_pts.len();
    Some(out_tets)
}

fn tetrahedralize_cavity_shell(
    pts: &mut Vec<[f64; 3]>,
    shell: &[[u32; 3]],
    steiner_fac: &mut usize,
) -> Option<Vec<[u32; 4]>> {
    let try_star_fan = |pts: &[[f64; 3]], faces: &[[u32; 3]]| -> Option<Vec<[u32; 4]>> {
        let mut verts = BTreeSet::new();
        for f in faces {
            verts.extend(f.iter().copied());
        }
        for apex in verts {
            let p_apex = pts[apex as usize];
            let mut out = Vec::with_capacity(faces.len());
            let mut ok = true;
            for &[a, b, c] in faces {
                if a == apex || b == apex || c == apex {
                    continue;
                }
                let tv = [a, c, b, apex];
                if tet_orient(pts[a as usize], pts[c as usize], pts[b as usize], p_apex) <= 0.0
                    || tet_det6_f64(pts[a as usize], pts[c as usize], pts[b as usize], p_apex)
                        <= 0.0
                {
                    ok = false;
                    break;
                }
                out.push(tv);
            }
            if ok && !out.is_empty() {
                return Some(out);
            }
        }
        None
    };

    if let Some(tets) = try_star_fan(pts, shell) {
        return Some(tets);
    }

    let can_toggle_face = |rem: &[[u32; 3]], f_new: [u32; 3]| -> bool {
        let key = sorted_face(f_new[0], f_new[1], f_new[2]);
        if let Some(rf) = rem
            .iter()
            .find(|&&rf| sorted_face(rf[0], rf[1], rf[2]) == key)
        {
            !same_cyclic_face(*rf, f_new)
        } else {
            true
        }
    };

    let toggle_face = |rem: &mut Vec<[u32; 3]>, f_new: [u32; 3]| {
        let key = sorted_face(f_new[0], f_new[1], f_new[2]);
        if let Some(pos) = rem
            .iter()
            .position(|&rf| sorted_face(rf[0], rf[1], rf[2]) == key)
        {
            rem.swap_remove(pos);
        } else {
            rem.push(f_new);
        }
    };

    let mut rem: Vec<[u32; 3]> = shell.to_vec();
    let mut out: Vec<[u32; 4]> = Vec::new();
    let max_steps = shell.len().saturating_mul(4);

    for _ in 0..max_steps {
        if rem.is_empty() {
            return Some(out);
        }
        if rem.len() <= 4 {
            if rem.len() == 4 {
                let mut vs = BTreeSet::new();
                for f in &rem {
                    vs.extend(f.iter().copied());
                }
                if vs.len() == 4 {
                    let v3 = vs.into_iter().find(|v| !rem[0].contains(v))?;
                    let tv = [rem[0][0], rem[0][2], rem[0][1], v3];
                    if tet_orient(
                        pts[tv[0] as usize],
                        pts[tv[1] as usize],
                        pts[tv[2] as usize],
                        pts[tv[3] as usize],
                    ) <= 0.0
                        || tet_det6_f64(
                            pts[tv[0] as usize],
                            pts[tv[1] as usize],
                            pts[tv[2] as usize],
                            pts[tv[3] as usize],
                        ) <= 0.0
                    {
                        return None;
                    }
                    out.push(tv);
                    return Some(out);
                }
            }
            return None;
        }
        if let Some(rest) = try_star_fan(pts, &rem) {
            out.extend(rest);
            return Some(out);
        }

        let mut rem_verts: BTreeSet<u32> = BTreeSet::new();
        let mut vert_faces: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        let mut dir_edge: BTreeMap<(u32, u32), usize> = BTreeMap::new();
        let mut undir_edges: BTreeSet<[u32; 2]> = BTreeSet::new();
        for (fi, &f) in rem.iter().enumerate() {
            for k in 0..3 {
                let a = f[k];
                let b = f[(k + 1) % 3];
                rem_verts.insert(a);
                vert_faces.entry(a).or_default().push(fi);
                dir_edge.insert((a, b), fi);
                undir_edges.insert(sorted_edge(a, b));
            }
        }

        let tet_empty = |tv: [u32; 4]| -> bool {
            let p_verts: [u32; 4] = tv;
            for &w in &rem_verts {
                if p_verts.contains(&w) {
                    continue;
                }
                let pw = pts[w as usize];
                let inside = (0..4).all(|k| {
                    let f = OUTWARD_FACE[k];
                    tet_orient(
                        pts[tv[f[0]] as usize],
                        pts[tv[f[1]] as usize],
                        pts[tv[f[2]] as usize],
                        pw,
                    ) <= 0.0
                });
                if inside {
                    return false;
                }
            }
            true
        };

        let face_clear_of_edges = |fa: u32, fb: u32, fc: u32| -> bool {
            let tri_v = [fa, fb, fc];
            for &[ep, eq] in &undir_edges {
                if tri_v.contains(&ep) || tri_v.contains(&eq) {
                    continue;
                }
                if segment_hits_tri(
                    pts[ep as usize],
                    pts[eq as usize],
                    pts[fa as usize],
                    pts[fb as usize],
                    pts[fc as usize],
                ) {
                    return false;
                }
            }
            true
        };

        let mut peeled = false;
        for (&v, inc) in &vert_faces {
            if inc.len() != 3 {
                continue;
            }
            let mut pairs = [(0u32, 0u32); 3];
            for (idx, &fi) in inc.iter().enumerate() {
                let f = rem[fi];
                let pos = f.iter().position(|&x| x == v).unwrap();
                pairs[idx] = (f[(pos + 1) % 3], f[(pos + 2) % 3]);
            }
            let (u0, u1) = pairs[0];
            let Some(&(_, u2)) = pairs[1..].iter().find(|&&(a, _)| a == u1) else {
                continue;
            };
            if !pairs[1..].contains(&(u2, u0)) || u0 == u1 || u1 == u2 || u2 == u0 {
                continue;
            }
            let tv = [u0, u1, u2, v];
            if tet_orient(
                pts[u0 as usize],
                pts[u1 as usize],
                pts[u2 as usize],
                pts[v as usize],
            ) <= 0.0
                || tet_det6_f64(
                    pts[u0 as usize],
                    pts[u1 as usize],
                    pts[u2 as usize],
                    pts[v as usize],
                ) <= 0.0
            {
                continue;
            }
            if !tet_empty(tv)
                || !face_clear_of_edges(u0, u1, u2)
                || !can_toggle_face(&rem, [u0, u1, u2])
            {
                continue;
            }
            let mut rm = inc.clone();
            rm.sort_unstable_by(|a, b| b.cmp(a));
            for fi in rm {
                rem.swap_remove(fi);
            }
            toggle_face(&mut rem, [u0, u1, u2]);
            out.push(tv);
            peeled = true;
            break;
        }
        if peeled {
            continue;
        }

        for (&(a, b), &fi1) in &dir_edge {
            if a >= b {
                continue;
            }
            let Some(&fi2) = dir_edge.get(&(b, a)) else {
                continue;
            };
            if fi1 == fi2 {
                continue;
            }
            let f1 = rem[fi1];
            let f2 = rem[fi2];
            let Some(&c) = f1.iter().find(|&&v| v != a && v != b) else {
                continue;
            };
            let Some(&d) = f2.iter().find(|&&v| v != a && v != b) else {
                continue;
            };
            if c == d {
                continue;
            }
            let tv = [a, c, b, d];
            if tet_orient(
                pts[a as usize],
                pts[c as usize],
                pts[b as usize],
                pts[d as usize],
            ) <= 0.0
                || tet_det6_f64(
                    pts[a as usize],
                    pts[c as usize],
                    pts[b as usize],
                    pts[d as usize],
                ) <= 0.0
            {
                continue;
            }
            if !tet_empty(tv) {
                continue;
            }
            let cd_blocked = rem.iter().any(|&[x, y, z]| {
                x != c
                    && y != c
                    && z != c
                    && x != d
                    && y != d
                    && z != d
                    && segment_hits_tri(
                        pts[c as usize],
                        pts[d as usize],
                        pts[x as usize],
                        pts[y as usize],
                        pts[z as usize],
                    )
            });
            if cd_blocked
                || !face_clear_of_edges(a, d, c)
                || !face_clear_of_edges(b, c, d)
                || !can_toggle_face(&rem, [a, d, c])
                || !can_toggle_face(&rem, [b, c, d])
            {
                continue;
            }
            let (hi, lo) = (fi1.max(fi2), fi1.min(fi2));
            rem.swap_remove(hi);
            rem.swap_remove(lo);
            toggle_face(&mut rem, [a, d, c]);
            toggle_face(&mut rem, [b, c, d]);
            out.push(tv);
            peeled = true;
            break;
        }
        if !peeled {
            break;
        }
    }

    if let Some(local_tets) = try_local_delaunay_shell(pts, &rem, steiner_fac) {
        out.extend(local_tets);
        return Some(out);
    }
    if !out.is_empty() {
        if let Some(full_tets) = try_local_delaunay_shell(pts, shell, steiner_fac) {
            return Some(full_tets);
        }
    }

    let mut rem_verts = BTreeSet::new();
    for f in &rem {
        rem_verts.extend(f.iter().copied());
    }
    if rem_verts.is_empty() || rem.is_empty() {
        return None;
    }
    let inv_n = 1.0 / (rem_verts.len() as f64);
    let mut cen = [0.0; 3];
    for &v in &rem_verts {
        let p = pts[v as usize];
        cen[0] += p[0] * inv_n;
        cen[1] += p[1] * inv_n;
        cen[2] += p[2] * inv_n;
    }
    let scale = rem_verts
        .iter()
        .map(|&v| dist3(pts[v as usize], cen))
        .fold(0.0f64, f64::max);
    if !(scale > 1e-30 && scale.is_finite()) {
        return None;
    }
    let is_strict_kernel = |pts: &[[f64; 3]], rem_faces: &[[u32; 3]], q: [f64; 3]| -> bool {
        rem_faces.iter().all(|&[a, b, c]| {
            tet_orient(pts[a as usize], pts[c as usize], pts[b as usize], q) > 0.0
                && tet_det6_f64(pts[a as usize], pts[c as usize], pts[b as usize], q) > 0.0
        })
    };
    let mut q = cen;
    if !is_strict_kernel(pts, &rem, q) {
        let mut face_planes: Vec<([f64; 3], [f64; 3])> = Vec::with_capacity(rem.len());
        for &[a, b, c] in &rem {
            let pa = pts[a as usize];
            let pb = pts[b as usize];
            let pc = pts[c as usize];
            let n = cross3(sub3(pc, pa), sub3(pb, pa));
            let n_len = dot3(n, n).sqrt();
            if !(n_len > 1e-300 && n_len.is_finite()) {
                return None;
            }
            face_planes.push((pa, [n[0] / n_len, n[1] / n_len, n[2] / n_len]));
        }
        let margin = 1e-4 * scale;
        for _ in 0..48 {
            let mut min_d = f64::INFINITY;
            let mut min_n = [0.0; 3];
            for &(pa, n_in) in &face_planes {
                let d_in = dot3(sub3(q, pa), n_in);
                if !d_in.is_finite() {
                    return None;
                }
                if d_in < min_d {
                    min_d = d_in;
                    min_n = n_in;
                }
            }
            if min_d >= margin && is_strict_kernel(pts, &rem, q) {
                break;
            }
            let step = (margin - min_d).max(1e-6 * scale);
            q = [
                q[0] + step * min_n[0],
                q[1] + step * min_n[1],
                q[2] + step * min_n[2],
            ];
        }
    }
    if !is_strict_kernel(pts, &rem, q) {
        return None;
    }
    let sv = pts.len() as u32;
    pts.push(q);
    *steiner_fac += 1;
    for &[a, b, c] in &rem {
        out.push([a, c, b, sv]);
    }
    Some(out)
}

#[inline]
fn point_in_tri_2d_strict(p: [f64; 2], a: [f64; 2], b: [f64; 2], c: [f64; 2], tol: f64) -> bool {
    let den = orient2d_f64(a, b, c);
    if den.abs() <= 1e-300 {
        return false;
    }
    let s0 = orient2d_f64(b, c, p) / den;
    let s1 = orient2d_f64(c, a, p) / den;
    let s2 = 1.0 - s0 - s1;
    s0 >= tol && s1 >= tol && s2 >= tol
}

#[inline]
fn incircle2d_ccw(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> f64 {
    let ax = a[0] - d[0];
    let ay = a[1] - d[1];
    let bx = b[0] - d[0];
    let by = b[1] - d[1];
    let cx = c[0] - d[0];
    let cy = c[1] - d[1];
    (ax * ax + ay * ay) * (bx * cy - cx * by) - (bx * bx + by * by) * (ax * cy - cx * ay)
        + (cx * cx + cy * cy) * (ax * by - bx * ay)
}

fn lawson_flip_2d_patch(
    tris: &mut [[u32; 3]],
    pts: &[[f64; 3]],
    proj2d: &impl Fn([f64; 3]) -> [f64; 2],
) {
    if tris.len() < 2 {
        return;
    }
    let max_flips = tris.len().saturating_mul(4);
    for _ in 0..max_flips {
        let mut dir_edge: BTreeMap<(u32, u32), (usize, u32)> = BTreeMap::new();
        for (ti, &tv) in tris.iter().enumerate() {
            for k in 0..3 {
                dir_edge.insert((tv[k], tv[(k + 1) % 3]), (ti, tv[(k + 2) % 3]));
            }
        }
        let mut flipped = false;
        for (&(a, b), &(t1, c)) in &dir_edge {
            if a >= b {
                continue;
            }
            let Some(&(t2, d)) = dir_edge.get(&(b, a)) else {
                continue;
            };
            if t1 == t2
                || c == d
                || dir_edge.contains_key(&(c, d))
                || dir_edge.contains_key(&(d, c))
            {
                continue;
            }
            let (qa, qb, qc, qd) = (
                proj2d(pts[a as usize]),
                proj2d(pts[b as usize]),
                proj2d(pts[c as usize]),
                proj2d(pts[d as usize]),
            );
            let o1 = orient2d_f64(qa, qb, qc);
            let o2 = orient2d_f64(qb, qa, qd);
            if o1 <= 0.0 || o2 <= 0.0 {
                continue;
            }
            let scale2 = o1.max(o2).max(1e-30).powi(2);
            if incircle2d_ccw(qa, qb, qc, qd) <= 1e-10 * scale2 {
                continue;
            }
            let area_eps = 1e-9 * (o1 + o2);
            if orient2d_f64(qc, qd, qb) > area_eps && orient2d_f64(qd, qc, qa) > area_eps {
                tris[t1] = [c, d, b];
                tris[t2] = [d, c, a];
                flipped = true;
                break;
            }
        }
        if !flipped {
            break;
        }
    }
}

type PlanarFrame = ([f64; 3], [f64; 3], [f64; 3], [f64; 3]);

fn planar_patch_frame(tris: &[PlcTri3], pts: &[[f64; 3]]) -> Option<PlanarFrame> {
    let mut best_tri: Option<PlcTri3> = None;
    let mut best_n = [0.0f64; 3];
    let mut best_n2 = 0.0f64;
    for &t in tris {
        let tn = cross3(
            sub3(pts[t.v[1] as usize], pts[t.v[0] as usize]),
            sub3(pts[t.v[2] as usize], pts[t.v[0] as usize]),
        );
        let n2 = dot3(tn, tn);
        if n2 > best_n2 {
            best_n2 = n2;
            best_n = tn;
            best_tri = Some(t);
        }
    }
    let best = best_tri?;
    let n_len = best_n2.sqrt();
    if n_len <= 1e-300 {
        return None;
    }
    let n_unit = [best_n[0] / n_len, best_n[1] / n_len, best_n[2] / n_len];
    let p0_ref = pts[best.v[0] as usize];
    let seed_ax = if n_unit[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let u_raw = cross3(n_unit, seed_ax);
    let u_len = dot3(u_raw, u_raw).sqrt();
    if u_len <= 1e-300 {
        return None;
    }
    let u_axis = [u_raw[0] / u_len, u_raw[1] / u_len, u_raw[2] / u_len];
    let v_axis = cross3(n_unit, u_axis);
    Some((p0_ref, u_axis, v_axis, n_unit))
}

pub(super) fn lawson_flip_plc_tris(tris: &mut Vec<PlcTri3>, pts: &[[f64; 3]]) {
    if tris.len() < 2 {
        return;
    }
    let template = tris[0];
    let same_meta = tris.iter().all(|t| {
        t.face_id == template.face_id
            && t.surface_id == template.surface_id
            && t.region_pos == template.region_pos
            && t.region_neg == template.region_neg
            && t.is_sheet == template.is_sheet
    });
    if !same_meta {
        return;
    }
    let Some((p0_ref, u_axis, v_axis, n_unit)) = planar_patch_frame(tris, pts) else {
        return;
    };
    let mut oriented: Vec<[u32; 3]> = Vec::with_capacity(tris.len());
    for &t in tris.iter() {
        let mut tv = t.v;
        let tn = cross3(
            sub3(pts[tv[1] as usize], pts[tv[0] as usize]),
            sub3(pts[tv[2] as usize], pts[tv[0] as usize]),
        );
        let n_len = dot3(tn, tn).sqrt();
        if n_len > 1e-300 && dot3(tn, n_unit).abs() < 0.999 * n_len {
            return;
        }
        if dot3(tn, n_unit) < 0.0 {
            tv.swap(1, 2);
        }
        oriented.push(tv);
    }
    let proj2d = |p: [f64; 3]| -> [f64; 2] {
        let d = sub3(p, p0_ref);
        [dot3(d, u_axis), dot3(d, v_axis)]
    };
    lawson_flip_2d_patch(&mut oriented, pts, &proj2d);
    *tris = oriented
        .into_iter()
        .map(|v| PlcTri3 { v, ..template })
        .collect();
}

fn group_missing_components(tris: &[PlcTri3]) -> Vec<Vec<PlcTri3>> {
    let mut e2t: BTreeMap<[u32; 2], Vec<usize>> = BTreeMap::new();
    for (i, t) in tris.iter().enumerate() {
        for ek in [
            sorted_edge(t.v[0], t.v[1]),
            sorted_edge(t.v[1], t.v[2]),
            sorted_edge(t.v[2], t.v[0]),
        ] {
            e2t.entry(ek).or_default().push(i);
        }
    }
    let mut vis = vec![false; tris.len()];
    let mut out = Vec::new();
    for start in 0..tris.len() {
        if vis[start] {
            continue;
        }
        vis[start] = true;
        let mut q = VecDeque::new();
        q.push_back(start);
        let mut comp = Vec::new();
        while let Some(i) = q.pop_front() {
            let t = tris[i];
            comp.push(t);
            for ek in [
                sorted_edge(t.v[0], t.v[1]),
                sorted_edge(t.v[1], t.v[2]),
                sorted_edge(t.v[2], t.v[0]),
            ] {
                if let Some(inc) = e2t.get(&ek) {
                    for &nb in inc {
                        if !vis[nb] {
                            vis[nb] = true;
                            q.push_back(nb);
                        }
                    }
                }
            }
        }
        out.push(comp);
    }
    out
}

pub(super) fn split_tri_along_edge(t: PlcTri3, a: u32, b: u32, mid: u32) -> Option<[PlcTri3; 2]> {
    let ek = sorted_edge(a, b);
    let [v0, v1, v2] = t.v;
    if sorted_edge(v0, v1) == ek {
        Some([
            PlcTri3 {
                v: [v0, mid, v2],
                ..t
            },
            PlcTri3 {
                v: [mid, v1, v2],
                ..t
            },
        ])
    } else if sorted_edge(v1, v2) == ek {
        Some([
            PlcTri3 {
                v: [v1, mid, v0],
                ..t
            },
            PlcTri3 {
                v: [mid, v2, v0],
                ..t
            },
        ])
    } else if sorted_edge(v2, v0) == ek {
        Some([
            PlcTri3 {
                v: [v2, mid, v1],
                ..t
            },
            PlcTri3 {
                v: [mid, v0, v1],
                ..t
            },
        ])
    } else {
        None
    }
}

#[derive(Clone, Copy)]
enum CompSteinerPick {
    Face(PlcTri3, [f64; 3]),
    Chord([u32; 2], PlcTri3, PlcTri3, [f64; 3]),
}

#[inline]
fn dist_to_seg_2d(p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let dx = b[0] - a[0];
    let dy = b[1] - a[1];
    let l2 = dx * dx + dy * dy;
    if l2 <= 1e-300 {
        return (p[0] - a[0]).hypot(p[1] - a[1]);
    }
    let t = (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2).clamp(0.0, 1.0);
    let qx = a[0] + t * dx;
    let qy = a[1] + t * dy;
    (p[0] - qx).hypot(p[1] - qy)
}

fn pick_circumcenter_candidates_for_comp(
    dt: &Delaunay3,
    comp: &[PlcTri3],
    diag: f64,
    max_picks: usize,
) -> Vec<CompSteinerPick> {
    if comp.is_empty() || max_picks == 0 {
        return Vec::new();
    }
    let Some((p0_ref, u_axis, v_axis, _n_unit)) = planar_patch_frame(comp, &dt.pts) else {
        return Vec::new();
    };
    let proj2d = |p: [f64; 3]| -> [f64; 2] {
        let d = sub3(p, p0_ref);
        [dot3(d, u_axis), dot3(d, v_axis)]
    };
    let lift2d = |uv: [f64; 2]| -> [f64; 3] {
        [
            p0_ref[0] + uv[0] * u_axis[0] + uv[1] * v_axis[0],
            p0_ref[1] + uv[0] * u_axis[1] + uv[1] * v_axis[1],
            p0_ref[2] + uv[0] * u_axis[2] + uv[1] * v_axis[2],
        ]
    };

    let mut edge_tris: BTreeMap<[u32; 2], Vec<PlcTri3>> = BTreeMap::new();
    for &t in comp {
        for ek in [
            sorted_edge(t.v[0], t.v[1]),
            sorted_edge(t.v[1], t.v[2]),
            sorted_edge(t.v[2], t.v[0]),
        ] {
            edge_tris.entry(ek).or_default().push(t);
        }
    }

    let mut bnd_segs: Vec<([f64; 2], [f64; 2], f64)> = Vec::new();
    for (&ek, inc) in &edge_tris {
        if inc.len() == 1 {
            let a = proj2d(dt.pts[ek[0] as usize]);
            let b = proj2d(dt.pts[ek[1] as usize]);
            let seg_len = (b[0] - a[0]).hypot(b[1] - a[1]);
            if seg_len > 1e-300 && seg_len.is_finite() {
                bnd_segs.push((a, b, seg_len));
            }
        }
    }

    let mut tri_circum: Vec<(f64, PlcTri3, [f64; 2])> = Vec::with_capacity(comp.len());
    for &t in comp {
        let q0 = proj2d(dt.pts[t.v[0] as usize]);
        let q1 = proj2d(dt.pts[t.v[1] as usize]);
        let q2 = proj2d(dt.pts[t.v[2] as usize]);
        let (qa, qb, qc) = if orient2d_f64(q0, q1, q2) >= 0.0 {
            (q0, q1, q2)
        } else {
            (q0, q2, q1)
        };
        let ux = qb[0] - qa[0];
        let uy = qb[1] - qa[1];
        let vx = qc[0] - qa[0];
        let vy = qc[1] - qa[1];
        let u2 = ux * ux + uy * uy;
        let v2 = vx * vx + vy * vy;
        let d = 2.0 * (ux * vy - uy * vx);
        if d.abs() <= (1e-12 * u2.max(v2)).max(1e-300) {
            continue;
        }
        let ox = qa[0] + (vy * u2 - uy * v2) / d;
        let oy = qa[1] + (ux * v2 - vx * u2) / d;
        let r = (ox - qa[0]).hypot(oy - qa[1]);
        if r.is_finite() && r > 0.0 {
            tri_circum.push((r, t, [ox, oy]));
        }
    }
    tri_circum.sort_by(|a, b| {
        b.0.total_cmp(&a.0).then_with(|| {
            sorted_face(a.1.v[0], a.1.v[1], a.1.v[2])
                .cmp(&sorted_face(b.1.v[0], b.1.v[1], b.1.v[2]))
        })
    });

    let mut used_faces: BTreeSet<[u32; 3]> = BTreeSet::new();
    let mut picked_pts: Vec<([f64; 2], f64)> = Vec::new();
    let mut out: Vec<CompSteinerPick> = Vec::new();
    let min_vd_tol = 1e-5 * diag;

    for (r, t, o2d) in tri_circum {
        if out.len() >= max_picks {
            break;
        }
        let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
        if used_faces.contains(&fk) {
            continue;
        }

        let mut host_pick: Option<PlcTri3> = None;
        let sep_ok_circum = picked_pts
            .iter()
            .all(|&(pp, sep)| (o2d[0] - pp[0]).hypot(o2d[1] - pp[1]) >= sep);
        let clear_of_bnd_circum = bnd_segs
            .iter()
            .all(|&(a, b, seg_len)| dist_to_seg_2d(o2d, a, b) > 0.15 * seg_len);
        if sep_ok_circum && clear_of_bnd_circum {
            for &t_host in comp {
                let fk_h = sorted_face(t_host.v[0], t_host.v[1], t_host.v[2]);
                if used_faces.contains(&fk_h) {
                    continue;
                }
                let h0 = proj2d(dt.pts[t_host.v[0] as usize]);
                let h1 = proj2d(dt.pts[t_host.v[1] as usize]);
                let h2 = proj2d(dt.pts[t_host.v[2] as usize]);
                let den = orient2d_f64(h0, h1, h2);
                if den.abs() <= 1e-300 {
                    continue;
                }
                let b0 = orient2d_f64(h1, h2, o2d) / den;
                let b1 = orient2d_f64(h2, h0, o2d) / den;
                let b2 = 1.0 - b0 - b1;
                if b0 >= 0.05 && b1 >= 0.05 && b2 >= 0.05 {
                    let min_vd = [h0, h1, h2]
                        .iter()
                        .map(|&hv| (o2d[0] - hv[0]).hypot(o2d[1] - hv[1]))
                        .fold(f64::INFINITY, f64::min);
                    if min_vd > min_vd_tol {
                        host_pick = Some(t_host);
                        break;
                    }
                }
            }
        }
        if let Some(t_host) = host_pick {
            used_faces.insert(sorted_face(t_host.v[0], t_host.v[1], t_host.v[2]));
            picked_pts.push((o2d, 0.35 * r));
            out.push(CompSteinerPick::Face(t_host, lift2d(o2d)));
            continue;
        }

        let mut chord_cands: [(f64, [u32; 2]); 3] = [
            (
                dist3(dt.pts[t.v[0] as usize], dt.pts[t.v[1] as usize]),
                sorted_edge(t.v[0], t.v[1]),
            ),
            (
                dist3(dt.pts[t.v[1] as usize], dt.pts[t.v[2] as usize]),
                sorted_edge(t.v[1], t.v[2]),
            ),
            (
                dist3(dt.pts[t.v[2] as usize], dt.pts[t.v[0] as usize]),
                sorted_edge(t.v[2], t.v[0]),
            ),
        ];
        chord_cands.sort_by(|a, b| b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
        let mut picked_chord = false;
        for (elen, ek) in chord_cands {
            if elen <= min_vd_tol || !elen.is_finite() {
                continue;
            }
            let Some(inc) = edge_tris.get(&ek) else {
                continue;
            };
            if inc.len() != 2 {
                continue;
            }
            let (t1, t2) = (inc[0], inc[1]);
            let fk1 = sorted_face(t1.v[0], t1.v[1], t1.v[2]);
            let fk2 = sorted_face(t2.v[0], t2.v[1], t2.v[2]);
            if fk1 == fk2 || used_faces.contains(&fk1) || used_faces.contains(&fk2) {
                continue;
            }
            let pa = dt.pts[ek[0] as usize];
            let pb = dt.pts[ek[1] as usize];
            let mid = [
                0.5 * (pa[0] + pb[0]),
                0.5 * (pa[1] + pb[1]),
                0.5 * (pa[2] + pb[2]),
            ];
            let m2d = proj2d(mid);
            let clear_bnd = bnd_segs
                .iter()
                .all(|&(a, b, seg_len)| dist_to_seg_2d(m2d, a, b) > 0.12 * seg_len);
            let sep_ok = picked_pts
                .iter()
                .all(|&(pp, sep)| (m2d[0] - pp[0]).hypot(m2d[1] - pp[1]) >= sep);
            if clear_bnd && sep_ok {
                used_faces.insert(fk1);
                used_faces.insert(fk2);
                picked_pts.push((m2d, 0.35 * elen));
                out.push(CompSteinerPick::Chord(ek, t1, t2, mid));
                picked_chord = true;
                break;
            }
        }
        if picked_chord {
            continue;
        }

        let p0 = dt.pts[t.v[0] as usize];
        let p1 = dt.pts[t.v[1] as usize];
        let p2 = dt.pts[t.v[2] as usize];
        let cen = [
            (p0[0] + p1[0] + p2[0]) / 3.0,
            (p0[1] + p1[1] + p2[1]) / 3.0,
            (p0[2] + p1[2] + p2[2]) / 3.0,
        ];
        let cen2d = proj2d(cen);
        let min_vd = [p0, p1, p2]
            .iter()
            .map(|&pv| dist3(cen, pv))
            .fold(f64::INFINITY, f64::min);
        let sep_ok = picked_pts
            .iter()
            .all(|&(pp, _)| (cen2d[0] - pp[0]).hypot(cen2d[1] - pp[1]) >= 0.25 * r);
        if min_vd > min_vd_tol && sep_ok {
            used_faces.insert(fk);
            picked_pts.push((cen2d, 0.25 * r));
            out.push(CompSteinerPick::Face(t, cen));
        }
    }
    out
}

fn harvest_existing_dt_faces_for_comp(
    dt: &Delaunay3,
    comp: &[PlcTri3],
    diag: f64,
) -> Option<Vec<[u32; 3]>> {
    if comp.len() < 2 {
        return None;
    }
    let mut best_tri = comp[0];
    let mut best_n = [0.0f64; 3];
    let mut best_n2 = -1.0f64;
    for &t in comp {
        let tn = cross3(
            sub3(dt.pts[t.v[1] as usize], dt.pts[t.v[0] as usize]),
            sub3(dt.pts[t.v[2] as usize], dt.pts[t.v[0] as usize]),
        );
        let n2 = dot3(tn, tn);
        if n2 > best_n2 {
            best_n2 = n2;
            best_n = tn;
            best_tri = t;
        }
    }
    if best_n2 <= 1e-60 {
        return None;
    }
    let n_len = best_n2.sqrt();
    let n_unit = [best_n[0] / n_len, best_n[1] / n_len, best_n[2] / n_len];
    let p0 = dt.pts[best_tri.v[0] as usize];
    let seed_ax = if n_unit[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let u_raw = cross3(n_unit, seed_ax);
    let u_len = dot3(u_raw, u_raw).sqrt();
    if u_len <= 1e-30 {
        return None;
    }
    let u_ax = [u_raw[0] / u_len, u_raw[1] / u_len, u_raw[2] / u_len];
    let v_ax = cross3(n_unit, u_ax);
    let proj2d = |p: [f64; 3]| -> [f64; 2] {
        let d = sub3(p, p0);
        [dot3(d, u_ax), dot3(d, v_ax)]
    };

    let mut comp_2d: Vec<([f64; 2], [f64; 2], [f64; 2])> = Vec::with_capacity(comp.len());
    let mut comp_area = 0.0f64;
    let mut comp_verts: BTreeSet<u32> = BTreeSet::new();
    let mut e_comp: BTreeSet<[u32; 2]> = BTreeSet::new();
    let plane_tol = 1e-5 * diag;

    for &t in comp {
        let mut tv = t.v;
        for &vi in &tv {
            if Delaunay3::is_super(vi) {
                return None;
            }
            if dot3(sub3(dt.pts[vi as usize], p0), n_unit).abs() > plane_tol {
                return None;
            }
            comp_verts.insert(vi);
        }
        let tn = cross3(
            sub3(dt.pts[tv[1] as usize], dt.pts[tv[0] as usize]),
            sub3(dt.pts[tv[2] as usize], dt.pts[tv[0] as usize]),
        );
        if dot3(tn, n_unit) < 0.0 {
            tv.swap(1, 2);
        }
        let q0 = proj2d(dt.pts[tv[0] as usize]);
        let q1 = proj2d(dt.pts[tv[1] as usize]);
        let q2 = proj2d(dt.pts[tv[2] as usize]);
        comp_area += 0.5 * orient2d_f64(q0, q1, q2).abs();
        comp_2d.push((q0, q1, q2));
        for ek in [
            sorted_edge(tv[0], tv[1]),
            sorted_edge(tv[1], tv[2]),
            sorted_edge(tv[2], tv[0]),
        ] {
            if !e_comp.remove(&ek) {
                e_comp.insert(ek);
            }
        }
    }
    if comp_area <= 1e-30 || e_comp.is_empty() {
        return None;
    }

    let mut seen_faces: BTreeSet<[u32; 3]> = BTreeSet::new();
    let mut matched: Vec<[u32; 3]> = Vec::new();
    let mut matched_area = 0.0f64;
    let mut e_harv: BTreeSet<[u32; 2]> = BTreeSet::new();
    let mut used_verts: BTreeSet<u32> = BTreeSet::new();
    let min_face_area = 1e-12 * comp_area;

    for &v in &comp_verts {
        for &ti in &dt.vert_tets[v as usize] {
            let t = dt.tets[ti as usize];
            if !t.alive {
                continue;
            }
            for f in OUTWARD_FACE {
                let mut fv = [t.v[f[0]], t.v[f[1]], t.v[f[2]]];
                if !fv.iter().all(|u| comp_verts.contains(u)) {
                    continue;
                }
                let fk = sorted_face(fv[0], fv[1], fv[2]);
                if !seen_faces.insert(fk) {
                    continue;
                }
                let p_a = dt.pts[fv[0] as usize];
                let p_b = dt.pts[fv[1] as usize];
                let p_c = dt.pts[fv[2] as usize];
                if dot3(sub3(p_a, p0), n_unit).abs() > plane_tol
                    || dot3(sub3(p_b, p0), n_unit).abs() > plane_tol
                    || dot3(sub3(p_c, p0), n_unit).abs() > plane_tol
                {
                    continue;
                }
                if dot3(cross3(sub3(p_b, p_a), sub3(p_c, p_a)), n_unit) < 0.0 {
                    fv.swap(1, 2);
                }
                let q0 = proj2d(dt.pts[fv[0] as usize]);
                let q1 = proj2d(dt.pts[fv[1] as usize]);
                let q2 = proj2d(dt.pts[fv[2] as usize]);
                let area = 0.5 * orient2d_f64(q0, q1, q2);
                if area <= min_face_area {
                    continue;
                }
                let qc = [(q0[0] + q1[0] + q2[0]) / 3.0, (q0[1] + q1[1] + q2[1]) / 3.0];
                let m01 = [0.5 * (q0[0] + q1[0]), 0.5 * (q0[1] + q1[1])];
                let m12 = [0.5 * (q1[0] + q2[0]), 0.5 * (q1[1] + q2[1])];
                let m20 = [0.5 * (q2[0] + q0[0]), 0.5 * (q2[1] + q0[1])];
                let all_inside = [qc, m01, m12, m20].iter().all(|&pt| {
                    comp_2d
                        .iter()
                        .any(|&(a, b, c)| point_in_tri_2d(pt, a, b, c))
                });
                if !all_inside {
                    continue;
                }
                matched_area += area;
                matched.push(fv);
                for &vi in &fv {
                    used_verts.insert(vi);
                }
                for ek in [
                    sorted_edge(fv[0], fv[1]),
                    sorted_edge(fv[1], fv[2]),
                    sorted_edge(fv[2], fv[0]),
                ] {
                    if !e_harv.remove(&ek) {
                        e_harv.insert(ek);
                    }
                }
            }
        }
    }

    if !matched.is_empty()
        && (matched_area - comp_area).abs() <= 1e-3 * comp_area
        && e_harv == e_comp
        && used_verts == comp_verts
    {
        Some(matched)
    } else {
        None
    }
}

fn recover_cavity_for_patch(
    dt: &mut Delaunay3,
    patch_tris: &[PlcTri3],
    recovered_faces: &BTreeSet<[u32; 3]>,
    steiner_fac: &mut usize,
    diag: f64,
    allow_lawson_flip: bool,
) -> Option<Vec<[u32; 3]>> {
    if patch_tris.is_empty() {
        return Some(Vec::new());
    }
    let mut best_tri = patch_tris[0];
    let mut best_n = [0.0; 3];
    let mut best_n2 = -1.0f64;
    for &t in patch_tris {
        let n = cross3(
            sub3(dt.pts[t.v[1] as usize], dt.pts[t.v[0] as usize]),
            sub3(dt.pts[t.v[2] as usize], dt.pts[t.v[0] as usize]),
        );
        let n2 = dot3(n, n);
        if n2 > best_n2 {
            best_n2 = n2;
            best_n = n;
            best_tri = t;
        }
    }
    if best_n2 <= 1e-300 {
        return None;
    }
    let n_len = best_n2.sqrt();
    let n_unit = [best_n[0] / n_len, best_n[1] / n_len, best_n[2] / n_len];
    let p_ref = [
        dt.pts[best_tri.v[0] as usize],
        dt.pts[best_tri.v[1] as usize],
        dt.pts[best_tri.v[2] as usize],
    ];
    let p0 = p_ref[0];
    let seed_ax = if n_unit[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let u_raw = cross3(n_unit, seed_ax);
    let u_len = dot3(u_raw, u_raw).sqrt();
    let u_ax = [u_raw[0] / u_len, u_raw[1] / u_len, u_raw[2] / u_len];
    let v_ax = cross3(n_unit, u_ax);
    let proj2d = |p: [f64; 3]| -> [f64; 2] {
        let d = sub3(p, p0);
        [dot3(d, u_ax), dot3(d, v_ax)]
    };

    let mut patch_2d: Vec<[[f64; 2]; 3]> = Vec::with_capacity(patch_tris.len());
    let mut p_verts: BTreeSet<u32> = BTreeSet::new();
    let mut oriented_patch: Vec<[u32; 3]> = Vec::with_capacity(patch_tris.len());
    let mut plo = [f64::INFINITY; 2];
    let mut phi = [f64::NEG_INFINITY; 2];
    for &t in patch_tris {
        let mut tv = t.v;
        let tn = cross3(
            sub3(dt.pts[tv[1] as usize], dt.pts[tv[0] as usize]),
            sub3(dt.pts[tv[2] as usize], dt.pts[tv[0] as usize]),
        );
        if dot3(tn, n_unit) < 0.0 {
            tv.swap(1, 2);
        }
        oriented_patch.push(tv);
    }
    if allow_lawson_flip {
        lawson_flip_2d_patch(&mut oriented_patch, &dt.pts, &proj2d);
    }
    for &tv in &oriented_patch {
        p_verts.extend(tv.iter().copied());
        let q = tv.map(|v| proj2d(dt.pts[v as usize]));
        for qp in &q {
            plo[0] = plo[0].min(qp[0]);
            plo[1] = plo[1].min(qp[1]);
            phi[0] = phi[0].max(qp[0]);
            phi[1] = phi[1].max(qp[1]);
        }
        patch_2d.push(q);
    }

    let side_thresh = 1e-7 * diag;
    let vertex_side = |v: u32| -> i8 {
        if p_verts.contains(&v) {
            return 0;
        }
        let pv = dt.pts[v as usize];
        let d = dot3(sub3(pv, p0), n_unit);
        if d > side_thresh {
            return 1;
        }
        if d < -side_thresh {
            return -1;
        }
        let o = tet_orient(p_ref[0], p_ref[1], p_ref[2], pv);
        if o > 0.0 {
            1
        } else if o < 0.0 {
            -1
        } else {
            0
        }
    };

    let tet_pierces = |ti: u32| -> bool {
        let t = dt.tets[ti as usize];
        if !t.alive {
            return false;
        }
        let s = t.v.map(&vertex_side);
        let has_pos = s.iter().any(|&x| x > 0);
        let has_neg = s.iter().any(|&x| x < 0);
        if !has_pos || !has_neg {
            let zeros: Vec<u32> =
                t.v.iter()
                    .zip(s.iter())
                    .filter_map(|(&v, &sv)| (sv == 0).then_some(v))
                    .collect();
            if zeros.len() == 3 {
                let fk = sorted_face(zeros[0], zeros[1], zeros[2]);
                if !recovered_faces.contains(&fk) {
                    let tri2 = [
                        proj2d(dt.pts[zeros[0] as usize]),
                        proj2d(dt.pts[zeros[1] as usize]),
                        proj2d(dt.pts[zeros[2] as usize]),
                    ];
                    return patch_2d.iter().any(|&pt| tris_overlap_open_2d(tri2, pt));
                }
            }
            return false;
        }
        let mut poly2d: Vec<[f64; 2]> = Vec::with_capacity(4);
        for (&v, &sv) in t.v.iter().zip(s.iter()) {
            if sv == 0 {
                poly2d.push(proj2d(dt.pts[v as usize]));
            }
        }
        for &(i, j) in &TET_EDGES {
            if s[i] * s[j] < 0 {
                let pa = dt.pts[t.v[i] as usize];
                let pb = dt.pts[t.v[j] as usize];
                let da = dot3(sub3(pa, p0), n_unit);
                let db = dot3(sub3(pb, p0), n_unit);
                let u = (da / (da - db)).clamp(0.0, 1.0);
                let px = [
                    pa[0] + u * (pb[0] - pa[0]),
                    pa[1] + u * (pb[1] - pa[1]),
                    pa[2] + u * (pb[2] - pa[2]),
                ];
                poly2d.push(proj2d(px));
            }
        }
        if poly2d.len() < 3 {
            return false;
        }
        let mut slo = [f64::INFINITY; 2];
        let mut shi = [f64::NEG_INFINITY; 2];
        for &qp in &poly2d {
            slo[0] = slo[0].min(qp[0]);
            slo[1] = slo[1].min(qp[1]);
            shi[0] = shi[0].max(qp[0]);
            shi[1] = shi[1].max(qp[1]);
        }
        if shi[0] < plo[0] || phi[0] < slo[0] || shi[1] < plo[1] || phi[1] < slo[1] {
            return false;
        }
        if poly2d.len() == 4 {
            let cx = 0.25 * (poly2d[0][0] + poly2d[1][0] + poly2d[2][0] + poly2d[3][0]);
            let cy = 0.25 * (poly2d[0][1] + poly2d[1][1] + poly2d[2][1] + poly2d[3][1]);
            poly2d.sort_by(|a, b| {
                (a[1] - cy)
                    .atan2(a[0] - cx)
                    .total_cmp(&(b[1] - cy).atan2(b[0] - cx))
            });
            let t0 = [poly2d[0], poly2d[1], poly2d[2]];
            let t1 = [poly2d[0], poly2d[2], poly2d[3]];
            patch_2d
                .iter()
                .any(|&pt| tris_overlap_open_2d(t0, pt) || tris_overlap_open_2d(t1, pt))
        } else {
            let t0 = [poly2d[0], poly2d[1], poly2d[2]];
            patch_2d.iter().any(|&pt| tris_overlap_open_2d(t0, pt))
        }
    };

    let mut cav: BTreeSet<u32> = BTreeSet::new();
    let mut bfs: VecDeque<u32> = VecDeque::new();
    for &v in &p_verts {
        if let Some(ts) = dt.vert_tets.get(v as usize) {
            for &ti in ts {
                if !cav.contains(&ti) && tet_pierces(ti) {
                    cav.insert(ti);
                    bfs.push_back(ti);
                }
            }
        }
    }
    while let Some(ti) = bfs.pop_front() {
        if cav.len() > 2048 {
            return None;
        }
        let t = dt.tets[ti as usize];
        for k in 0..4 {
            let nb = t.nb[k];
            if nb == NONE || cav.contains(&nb) || !dt.tets[nb as usize].alive {
                continue;
            }
            let f = OUTWARD_FACE[k];
            let fk = sorted_face(t.v[f[0]], t.v[f[1]], t.v[f[2]]);
            if recovered_faces.contains(&fk) {
                continue;
            }
            if tet_pierces(nb) {
                cav.insert(nb);
                bfs.push_back(nb);
            }
        }
    }
    if cav.is_empty() {
        return None;
    }

    let mut b_pos: Vec<[u32; 3]> = Vec::new();
    let mut b_neg: Vec<[u32; 3]> = Vec::new();
    let mut old_vol = 0.0f64;
    let mut pinch_ok = false;

    for _pinch_iter in 0..64 {
        loop {
            if cav.len() > 2048 {
                return None;
            }
            let mut to_add: Vec<u32> = Vec::new();
            let mut hit_blocked = false;
            for &ti in &cav {
                let t = dt.tets[ti as usize];
                for k in 0..4 {
                    let nb = t.nb[k];
                    if nb != NONE && cav.contains(&nb) {
                        continue;
                    }
                    let f = OUTWARD_FACE[k];
                    let fv = [t.v[f[0]], t.v[f[1]], t.v[f[2]]];
                    let s0 = vertex_side(fv[0]);
                    let s1 = vertex_side(fv[1]);
                    let s2 = vertex_side(fv[2]);
                    let min_s = s0.min(s1).min(s2);
                    let max_s = s0.max(s1).max(s2);
                    if min_s < 0 && max_s > 0 {
                        let fk = sorted_face(fv[0], fv[1], fv[2]);
                        if nb == NONE
                            || !dt.tets[nb as usize].alive
                            || recovered_faces.contains(&fk)
                        {
                            hit_blocked = true;
                            break;
                        }
                        to_add.push(nb);
                    } else if min_s == 0 && max_s == 0 && nb != NONE && dt.tets[nb as usize].alive {
                        let fk = sorted_face(fv[0], fv[1], fv[2]);
                        if !recovered_faces.contains(&fk) {
                            let tri2 = [
                                proj2d(dt.pts[fv[0] as usize]),
                                proj2d(dt.pts[fv[1] as usize]),
                                proj2d(dt.pts[fv[2] as usize]),
                            ];
                            if patch_2d.iter().any(|&pt| tris_overlap_open_2d(tri2, pt)) {
                                to_add.push(nb);
                            }
                        }
                    }
                }
                if hit_blocked {
                    break;
                }
            }
            if hit_blocked {
                return None;
            }
            if to_add.is_empty() {
                break;
            }
            for nb in to_add {
                cav.insert(nb);
            }
        }
        if cav.len() > 2048 {
            return None;
        }

        b_pos.clear();
        b_neg.clear();
        old_vol = 0.0f64;
        let mut bnd_pos_dir: BTreeMap<(u32, u32), Vec<u32>> = BTreeMap::new();
        let mut bnd_neg_dir: BTreeMap<(u32, u32), Vec<u32>> = BTreeMap::new();
        for &ti in &cav {
            let t = dt.tets[ti as usize];
            old_vol += tet_det6_f64(
                dt.pts[t.v[0] as usize],
                dt.pts[t.v[1] as usize],
                dt.pts[t.v[2] as usize],
                dt.pts[t.v[3] as usize],
            );
            for k in 0..4 {
                let nb = t.nb[k];
                let f = OUTWARD_FACE[k];
                let fv = [t.v[f[0]], t.v[f[1]], t.v[f[2]]];
                if nb != NONE && cav.contains(&nb) {
                    if recovered_faces.contains(&sorted_face(fv[0], fv[1], fv[2])) {
                        return None;
                    }
                    continue;
                }
                let s0 = vertex_side(fv[0]);
                let s1 = vertex_side(fv[1]);
                let s2 = vertex_side(fv[2]);
                let min_s = s0.min(s1).min(s2);
                let max_s = s0.max(s1).max(s2);
                if min_s < 0 && max_s > 0 {
                    return None;
                }
                let push_pos = if min_s == 0 && max_s == 0 {
                    let opp_s = vertex_side(t.v[k]);
                    if opp_s > 0 {
                        true
                    } else if opp_s < 0 {
                        false
                    } else {
                        let fn_ = cross3(
                            sub3(dt.pts[fv[1] as usize], dt.pts[fv[0] as usize]),
                            sub3(dt.pts[fv[2] as usize], dt.pts[fv[0] as usize]),
                        );
                        let d_fn = dot3(fn_, n_unit);
                        if d_fn < 0.0 {
                            true
                        } else if d_fn > 0.0 {
                            false
                        } else {
                            return None;
                        }
                    }
                } else {
                    max_s > 0
                };
                if push_pos {
                    b_pos.push(fv);
                    for m in 0..3 {
                        bnd_pos_dir
                            .entry((fv[m], fv[(m + 1) % 3]))
                            .or_default()
                            .push(ti);
                    }
                } else {
                    b_neg.push(fv);
                    for m in 0..3 {
                        bnd_neg_dir
                            .entry((fv[m], fv[(m + 1) % 3]))
                            .or_default()
                            .push(ti);
                    }
                }
            }
        }
        if b_pos.is_empty() || b_neg.is_empty() {
            return None;
        }

        let find_best_arc = |pa: u32, pb: u32, seed_ti: u32, side_req: i8| -> Option<Vec<u32>> {
            let star = dt.edge_star(pa, pb, seed_ti)?;
            let mut best_arc: Option<Vec<u32>> = None;
            let mut i = 0usize;
            while i < star.len() {
                if cav.contains(&star[i]) {
                    i += 1;
                    continue;
                }
                let start = i;
                while i < star.len() && !cav.contains(&star[i]) {
                    i += 1;
                }
                let arc = star[start..i].to_vec();
                if cav.len() + arc.len() > 2048 {
                    continue;
                }
                let arc_valid = arc.iter().all(|&ati| {
                    let at = dt.tets[ati as usize];
                    if side_req != 0
                        && !at.v.iter().all(|&v| {
                            let s = vertex_side(v);
                            (side_req > 0 && s >= 0) || (side_req < 0 && s <= 0)
                        })
                    {
                        return false;
                    }
                    (0..4).all(|ak| {
                        let anb = at.nb[ak];
                        if anb != NONE && (cav.contains(&anb) || arc.contains(&anb)) {
                            let af = OUTWARD_FACE[ak];
                            let fk = sorted_face(at.v[af[0]], at.v[af[1]], at.v[af[2]]);
                            !recovered_faces.contains(&fk)
                        } else {
                            true
                        }
                    })
                });
                if arc_valid && best_arc.as_ref().is_none_or(|prev| arc.len() < prev.len()) {
                    best_arc = Some(arc);
                }
            }
            best_arc
        };

        let chosen_arc: Option<Vec<u32>> = if let Some((&(pa, pb), inc_list)) = bnd_pos_dir
            .iter()
            .chain(bnd_neg_dir.iter())
            .find(|(_, v)| v.len() > 1)
        {
            let arc = find_best_arc(pa, pb, inc_list[0], 0)?;
            Some(arc)
        } else {
            let mut open_verts: BTreeSet<u32> = BTreeSet::new();
            for &(a, b) in bnd_pos_dir.keys() {
                if !bnd_pos_dir.contains_key(&(b, a)) {
                    open_verts.insert(a);
                    open_verts.insert(b);
                }
            }
            for &(a, b) in bnd_neg_dir.keys() {
                if !bnd_neg_dir.contains_key(&(b, a)) {
                    open_verts.insert(a);
                    open_verts.insert(b);
                }
            }
            bnd_pos_dir
                .iter()
                .filter(|(&(a, b), _)| {
                    a < b
                        && bnd_pos_dir.contains_key(&(b, a))
                        && vertex_side(a) == 0
                        && vertex_side(b) == 0
                        && ((p_verts.contains(&a) && p_verts.contains(&b))
                            || (open_verts.contains(&a) && open_verts.contains(&b)))
                })
                .map(|(&(a, b), inc_list)| (a, b, inc_list[0], 1i8))
                .chain(
                    bnd_neg_dir
                        .iter()
                        .filter(|(&(a, b), _)| {
                            a < b
                                && bnd_neg_dir.contains_key(&(b, a))
                                && vertex_side(a) == 0
                                && vertex_side(b) == 0
                                && ((p_verts.contains(&a) && p_verts.contains(&b))
                                    || (open_verts.contains(&a) && open_verts.contains(&b)))
                        })
                        .map(|(&(a, b), inc_list)| (a, b, inc_list[0], -1i8)),
                )
                .find_map(|(pa, pb, seed_ti, side_req)| find_best_arc(pa, pb, seed_ti, side_req))
        };

        let Some(arc) = chosen_arc else {
            pinch_ok = true;
            break;
        };
        for ati in arc {
            cav.insert(ati);
        }
    }
    if !pinch_ok {
        return None;
    }

    let mut bnd_faces: BTreeMap<[u32; 3], [u32; 3]> = BTreeMap::new();
    for &bf in b_pos.iter().chain(b_neg.iter()) {
        if bnd_faces
            .insert(sorted_face(bf[0], bf[1], bf[2]), bf)
            .is_some()
        {
            return None;
        }
    }

    let open_dir_edges = |faces: &[[u32; 3]]| -> Option<BTreeSet<(u32, u32)>> {
        let mut counts: BTreeMap<(u32, u32), usize> = BTreeMap::new();
        for &f in faces {
            for k in 0..3 {
                let c = counts.entry((f[k], f[(k + 1) % 3])).or_insert(0);
                *c += 1;
                if *c > 1 {
                    return None;
                }
            }
        }
        let open: BTreeSet<(u32, u32)> = counts
            .iter()
            .filter_map(|(&(a, b), &c)| (c == 1 && !counts.contains_key(&(b, a))).then_some((a, b)))
            .collect();
        Some(open)
    };
    let e_pos = open_dir_edges(&b_pos)?;
    let e_neg = open_dir_edges(&b_neg)?;
    if e_pos.len() != e_neg.len() || e_pos.iter().any(|&(u, v)| !e_neg.contains(&(v, u))) {
        return None;
    }

    let mut rem_dir = e_pos;
    for &tv in &oriented_patch {
        for k in 0..3 {
            let (a, b) = (tv[k], tv[(k + 1) % 3]);
            if !rem_dir.remove(&(a, b)) && !rem_dir.insert((b, a)) {
                return None;
            }
        }
    }
    let mut mid_tris = oriented_patch.clone();
    if !rem_dir.is_empty() {
        let plane_eps = 1e-5 * diag;
        let mut out_next: BTreeMap<u32, u32> = BTreeMap::new();
        let mut in_deg: BTreeMap<u32, usize> = BTreeMap::new();
        for &(a, b) in &rem_dir {
            if dot3(sub3(dt.pts[a as usize], p0), n_unit).abs() > plane_eps
                || dot3(sub3(dt.pts[b as usize], p0), n_unit).abs() > plane_eps
            {
                return None;
            }
            if out_next.insert(a, b).is_some() {
                return None;
            }
            *in_deg.entry(b).or_insert(0) += 1;
        }
        if out_next.len() != in_deg.len() || out_next.keys().any(|v| in_deg.get(v) != Some(&1)) {
            return None;
        }
        let mut vis_v: BTreeSet<u32> = BTreeSet::new();
        let area_min = 1e-20 * diag * diag;
        let mut filler_tris: Vec<[u32; 3]> = Vec::new();
        for &start in out_next.keys() {
            if vis_v.contains(&start) {
                continue;
            }
            let mut poly: Vec<u32> = Vec::new();
            let mut cur = start;
            while vis_v.insert(cur) {
                poly.push(cur);
                let nx = *out_next.get(&cur)?;
                cur = nx;
            }
            if cur != start || poly.len() < 3 {
                return None;
            }
            let p_ref2 = proj2d(dt.pts[poly[0] as usize]);
            let mut area2 = 0.0f64;
            for i in 1..(poly.len() - 1) {
                area2 += orient2d_f64(
                    p_ref2,
                    proj2d(dt.pts[poly[i] as usize]),
                    proj2d(dt.pts[poly[i + 1] as usize]),
                );
            }
            if !(area2 > area_min && area2.is_finite()) {
                return None;
            }
            while poly.len() > 3 {
                let m = poly.len();
                let mut clipped = false;
                for i in 0..m {
                    let prev = poly[(i + m - 1) % m];
                    let curr = poly[i];
                    let next = poly[(i + 1) % m];
                    let q_prev = proj2d(dt.pts[prev as usize]);
                    let q_curr = proj2d(dt.pts[curr as usize]);
                    let q_next = proj2d(dt.pts[next as usize]);
                    if orient2d_f64(q_prev, q_curr, q_next) <= 0.0 {
                        continue;
                    }
                    let has_inside = poly.iter().any(|&w| {
                        w != prev
                            && w != curr
                            && w != next
                            && point_in_tri_2d_strict(
                                proj2d(dt.pts[w as usize]),
                                q_prev,
                                q_curr,
                                q_next,
                                -1e-9,
                            )
                    });
                    if has_inside {
                        continue;
                    }
                    filler_tris.push([prev, curr, next]);
                    poly.remove(i);
                    clipped = true;
                    break;
                }
                if !clipped {
                    return None;
                }
            }
            if orient2d_f64(
                proj2d(dt.pts[poly[0] as usize]),
                proj2d(dt.pts[poly[1] as usize]),
                proj2d(dt.pts[poly[2] as usize]),
            ) <= 0.0
            {
                return None;
            }
            filler_tris.push([poly[0], poly[1], poly[2]]);
        }
        for &ft in &filler_tris {
            let f2 = ft.map(|v| proj2d(dt.pts[v as usize]));
            if patch_2d.iter().any(|&pt| tris_overlap_open_2d(f2, pt)) {
                return None;
            }
        }
        mid_tris.extend(filler_tris);
    }

    let mut shell_pos = b_pos;
    let mut shell_neg = b_neg;
    for &tv in &mid_tris {
        shell_pos.push([tv[0], tv[2], tv[1]]);
        shell_neg.push(tv);
    }

    let is_closed_manifold = |shell: &[[u32; 3]]| -> bool {
        let mut dir_counts: BTreeMap<(u32, u32), usize> = BTreeMap::new();
        for &f in shell {
            for k in 0..3 {
                *dir_counts.entry((f[k], f[(k + 1) % 3])).or_insert(0) += 1;
            }
        }
        dir_counts
            .iter()
            .all(|(&(a, b), &c)| c == 1 && dir_counts.get(&(b, a)) == Some(&1))
    };
    if !is_closed_manifold(&shell_pos) || !is_closed_manifold(&shell_neg) {
        return None;
    }

    let pts_checkpoint = dt.pts.len();
    let steiner_checkpoint = *steiner_fac;
    let Some(mut all_new) = tetrahedralize_cavity_shell(&mut dt.pts, &shell_pos, steiner_fac)
    else {
        dt.pts.truncate(pts_checkpoint);
        *steiner_fac = steiner_checkpoint;
        return None;
    };
    let Some(tets_neg) = tetrahedralize_cavity_shell(&mut dt.pts, &shell_neg, steiner_fac) else {
        dt.pts.truncate(pts_checkpoint);
        *steiner_fac = steiner_checkpoint;
        return None;
    };
    all_new.extend(tets_neg);

    let mut new_vol = 0.0f64;
    for &tv in &all_new {
        let d6 = tet_det6_f64(
            dt.pts[tv[0] as usize],
            dt.pts[tv[1] as usize],
            dt.pts[tv[2] as usize],
            dt.pts[tv[3] as usize],
        );
        if d6 <= 0.0 {
            dt.pts.truncate(pts_checkpoint);
            *steiner_fac = steiner_checkpoint;
            return None;
        }
        new_vol += d6;
    }
    if (new_vol - old_vol).abs() > 1e-5 * old_vol.abs().max(1e-30) {
        dt.pts.truncate(pts_checkpoint);
        *steiner_fac = steiner_checkpoint;
        return None;
    }

    let mut face_occs: BTreeMap<[u32; 3], Vec<[u32; 3]>> = BTreeMap::new();
    for &tv in &all_new {
        for k in 0..4 {
            let f = OUTWARD_FACE[k];
            let fv = [tv[f[0]], tv[f[1]], tv[f[2]]];
            face_occs
                .entry(sorted_face(fv[0], fv[1], fv[2]))
                .or_default()
                .push(fv);
        }
    }
    let mut matched_bnd = 0usize;
    let mut topo_ok = true;
    for (fk, occs) in &face_occs {
        match occs.len() {
            1 => {
                if let Some(&bf) = bnd_faces.get(fk) {
                    if !same_cyclic_face(occs[0], bf) {
                        topo_ok = false;
                        break;
                    }
                    matched_bnd += 1;
                } else {
                    topo_ok = false;
                    break;
                }
            }
            2 => {
                if bnd_faces.contains_key(fk) || same_cyclic_face(occs[0], occs[1]) {
                    topo_ok = false;
                    break;
                }
            }
            _ => {
                topo_ok = false;
                break;
            }
        }
    }
    if topo_ok {
        if matched_bnd != bnd_faces.len() {
            topo_ok = false;
        } else {
            for &tv in &oriented_patch {
                let fk = sorted_face(tv[0], tv[1], tv[2]);
                if face_occs.get(&fk).is_none_or(|v| v.len() != 2) {
                    topo_ok = false;
                    break;
                }
            }
        }
    }
    if !topo_ok {
        dt.pts.truncate(pts_checkpoint);
        *steiner_fac = steiner_checkpoint;
        return None;
    }

    let cav_vec: Vec<u32> = cav.into_iter().collect();
    if !dt.replace_submesh(&cav_vec, &all_new) {
        dt.pts.truncate(pts_checkpoint);
        dt.sync_vert_tets();
        dt.vert_tets.truncate(pts_checkpoint);
        *steiner_fac = steiner_checkpoint;
        return None;
    }
    Some(oriented_patch)
}

/// Stage 2: Constrained segment recovery using incremental `Delaunay3` adjacency, 2-3 / 4-4
/// edge flips, and acute-protected concentric-shell Steiner splitting.
#[allow(clippy::too_many_arguments)]
pub(super) fn recover_segments(
    dt: &mut Delaunay3,
    seg_set: &mut BTreeSet<[u32; 2]>,
    acute_verts: &BTreeSet<u32>,
    seg_children: &mut BTreeMap<[u32; 2], u32>,
    steiner_seg: &mut usize,
    steiner_fac: usize,
    opts: &Cdt3dOptions,
    diag: f64,
    orbits: &mut PeriodicOrbits3,
) -> Result<(), String> {
    let min_seg_len = 1e-6 * diag;
    let mut flip_passes = 0usize;
    let mut steiner_passes = 0usize;
    let mut missing: Vec<[u32; 2]> = seg_set
        .iter()
        .copied()
        .filter(|&[a, b]| !dt.has_edge(a, b))
        .collect();

    loop {
        crate::progress::check()?;
        if missing.is_empty() {
            break;
        }
        let mut flipped_any = false;
        let mut still_missing = Vec::new();
        for [a, b] in missing {
            if dt.has_edge(a, b) {
                continue;
            }
            if dt.try_recover_edge_23_flip(a, b) || dt.try_recover_edge_44_flip(a, b) {
                flipped_any = true;
            } else {
                still_missing.push([a, b]);
            }
        }
        if flipped_any {
            flip_passes += 1;
            if flip_passes < 8 {
                missing = still_missing;
                continue;
            }
        }
        steiner_passes += 1;
        if steiner_passes > 64 {
            break;
        }
        let mut inserted_any = false;
        for [a, b] in still_missing {
            let ek_ab = sorted_edge(a, b);
            if !seg_set.contains(&ek_ab) || dt.has_edge(a, b) {
                continue;
            }
            if dist3(dt.pts[a as usize], dt.pts[b as usize]) <= min_seg_len {
                continue;
            }
            if let Some(siblings) = orbits.edge_orbit_in_set(a, b, seg_set) {
                if *steiner_seg + steiner_fac + siblings.len() > opts.max_steiner_points {
                    return Err("cdt3d: exceeded max_steiner_points during segment recovery".into());
                }
                let (u_rep, v_rep, _) = siblings[0];
                if siblings.iter().any(|&(ui, vi, _)| {
                    dist3(dt.pts[ui as usize], dt.pts[vi as usize]) <= min_seg_len
                }) {
                    continue;
                }
                let mid_rep = segment_split_point(
                    dt.pts[u_rep as usize],
                    dt.pts[v_rep as usize],
                    acute_verts.contains(&u_rep),
                    acute_verts.contains(&v_rep),
                );
                let dt_snap = dt.clone();
                let mut mvs = Vec::with_capacity(siblings.len());
                let mut ok = true;
                for &(ui, vi, sh) in &siblings {
                    let pt_i = [mid_rep[0] + sh[0], mid_rep[1] + sh[1], mid_rep[2] + sh[2]];
                    let mv_i = dt.push_point(pt_i);
                    if !dt.insert_vertex(mv_i, None, None) {
                        ok = false;
                        break;
                    }
                    mvs.push((ui, vi, sh, mv_i));
                }
                if ok {
                    let mut new_members = Vec::with_capacity(mvs.len());
                    for (ui, vi, sh, mv_i) in mvs {
                        let key_i = sorted_edge(ui, vi);
                        seg_set.remove(&key_i);
                        seg_set.insert(sorted_edge(ui, mv_i));
                        seg_set.insert(sorted_edge(mv_i, vi));
                        seg_children.insert(key_i, mv_i);
                        new_members.push((mv_i, sh));
                        *steiner_seg += 1;
                    }
                    orbits.register_vertex_orbit(new_members);
                    inserted_any = true;
                } else {
                    *dt = dt_snap;
                }
                continue;
            }
            if *steiner_seg + steiner_fac >= opts.max_steiner_points {
                return Err("cdt3d: exceeded max_steiner_points during segment recovery".into());
            }
            let mid = segment_split_point(
                dt.pts[a as usize],
                dt.pts[b as usize],
                acute_verts.contains(&a),
                acute_verts.contains(&b),
            );
            let mv = dt.push_point(mid);
            if dt.insert_vertex(mv, None, None) {
                seg_set.remove(&ek_ab);
                seg_set.insert(sorted_edge(a, mv));
                seg_set.insert(sorted_edge(mv, b));
                seg_children.insert(ek_ab, mv);
                *steiner_seg += 1;
                inserted_any = true;
            } else {
                dt.pop_point();
            }
        }
        if !inserted_any {
            break;
        }
        flip_passes = 0;
        missing = seg_set
            .iter()
            .copied()
            .filter(|&[a, b]| !dt.has_edge(a, b))
            .collect();
    }
    dt.compact();
    Ok(())
}

/// Stage 3: Constrained facet recovery using incremental adjacency (`has_face`, `vert_tets`),
/// `O(1)` 3-2 flips, Hang Si cavity re-triangulation, and 2D circumcenter/chord Steiner insertion.
#[allow(clippy::too_many_arguments)]
pub(super) fn recover_facets(
    dt: &mut Delaunay3,
    orig_tris: &[PlcTri3],
    initial_feature_edges: &BTreeSet<[u32; 2]>,
    seg_children: &BTreeMap<[u32; 2], u32>,
    steiner_seg: usize,
    steiner_fac: &mut usize,
    opts: &Cdt3dOptions,
    diag: f64,
    orbits: &mut PeriodicOrbits3,
) -> Result<Vec<PlcTri3>, String> {
    let (init_active, mut pending_patches) = recognize_coplanar_dt_faces(
        orig_tris,
        initial_feature_edges,
        seg_children,
        dt,
        diag,
        orbits,
    );
    let mut periodic_orbit_map: BTreeMap<usize, Vec<(usize, [f64; 3])>> = BTreeMap::new();
    for grp in orbits.group_pending_patch_orbits(&pending_patches, &dt.pts) {
        for &(pi, _) in &grp {
            periodic_orbit_map.insert(pi, grp.clone());
        }
    }

    // Maintain `active_slots` + `active_map` for O(log |F|) triangle replacement while keeping order.
    let mut active_slots: Vec<Option<PlcTri3>> = Vec::with_capacity(init_active.len() * 2);
    let mut active_map: BTreeMap<[u32; 3], usize> = BTreeMap::new();
    for t in init_active {
        let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
        active_map.entry(fk).or_insert_with(|| {
            let idx = active_slots.len();
            active_slots.push(Some(t));
            idx
        });
    }

    let mut recovered_faces: BTreeSet<[u32; 3]> = BTreeSet::new();
    let mut unrecovered: Vec<[u32; 3]> = Vec::new();
    for (&fk, &slot) in &active_map {
        let t = active_slots[slot].unwrap();
        if dt.has_face(t.v[0], t.v[1], t.v[2]) {
            recovered_faces.insert(fk);
        } else {
            unrecovered.push(fk);
        }
    }

    let mut edge_buf = Vec::new();
    for _flip_pass in 0..4 {
        crate::progress::check()?;
        if unrecovered.is_empty() {
            break;
        }
        let mut flipped_any = false;
        let mut next_unrec = Vec::with_capacity(unrecovered.len());
        for fk in unrecovered {
            if recovered_faces.contains(&fk) {
                continue;
            }
            let Some(&slot) = active_map.get(&fk) else {
                continue;
            };
            let Some(t) = active_slots[slot] else {
                continue;
            };
            if dt.has_face(t.v[0], t.v[1], t.v[2]) {
                recovered_faces.insert(fk);
                continue;
            }
            if dt.try_recover_face_32_flip(
                t.v[0],
                t.v[1],
                t.v[2],
                Some(&recovered_faces),
                &mut edge_buf,
            ) {
                flipped_any = true;
                recovered_faces.insert(fk);
            } else {
                next_unrec.push(fk);
            }
        }
        unrecovered = next_unrec;
        if !flipped_any {
            break;
        }
    }

    let replace_active_comp = |slots: &mut Vec<Option<PlcTri3>>,
                               map: &mut BTreeMap<[u32; 3], usize>,
                               old_comp: &[PlcTri3],
                               new_faces: &[[u32; 3]]| {
        if old_comp.is_empty() {
            return;
        }
        let old_keys: BTreeSet<[u32; 3]> = old_comp
            .iter()
            .map(|t| sorted_face(t.v[0], t.v[1], t.v[2]))
            .collect();
        let new_keys: BTreeSet<[u32; 3]> = new_faces
            .iter()
            .map(|v| sorted_face(v[0], v[1], v[2]))
            .collect();
        if old_keys != new_keys {
            let template = old_comp[0];
            for fk in old_keys {
                if let Some(pos) = map.remove(&fk) {
                    slots[pos] = None;
                }
            }
            for &v in new_faces {
                let fk = sorted_face(v[0], v[1], v[2]);
                map.entry(fk).or_insert_with(|| {
                    let pos = slots.len();
                    slots.push(Some(PlcTri3 { v, ..template }));
                    pos
                });
            }
        }
    };

    let replace_patch_comp =
        |list: &mut Vec<PlcTri3>, old_comp: &[PlcTri3], new_faces: &[[u32; 3]]| {
            let old_keys: BTreeSet<[u32; 3]> = old_comp
                .iter()
                .map(|t| sorted_face(t.v[0], t.v[1], t.v[2]))
                .collect();
            let new_keys: BTreeSet<[u32; 3]> = new_faces
                .iter()
                .map(|v| sorted_face(v[0], v[1], v[2]))
                .collect();
            if old_keys != new_keys && !old_comp.is_empty() {
                let template = old_comp[0];
                list.retain(|t| !old_keys.contains(&sorted_face(t.v[0], t.v[1], t.v[2])));
                for &v in new_faces {
                    list.push(PlcTri3 { v, ..template });
                }
            }
        };

    let refresh_unrecovered = |dt: &Delaunay3,
                               slots: &[Option<PlcTri3>],
                               map: &BTreeMap<[u32; 3], usize>,
                               recovered: &mut BTreeSet<[u32; 3]>,
                               unrec: &mut Vec<[u32; 3]>| {
        unrec.clear();
        for (&fk, &slot) in map {
            if recovered.contains(&fk) {
                continue;
            }
            if let Some(t) = slots[slot] {
                if dt.has_face(t.v[0], t.v[1], t.v[2]) {
                    recovered.insert(fk);
                } else {
                    unrec.push(fk);
                }
            }
        }
    };

    for steiner_round in 0..24 {
        for _cav_pass in 0..8 {
            crate::progress::check()?;
            refresh_unrecovered(
                dt,
                &active_slots,
                &active_map,
                &mut recovered_faces,
                &mut unrecovered,
            );
            if unrecovered.is_empty() {
                break;
            }
            let mut next_unrec = Vec::with_capacity(unrecovered.len());
            for &fk in &unrecovered {
                if let Some(&slot) = active_map.get(&fk) {
                    if let Some(t) = active_slots[slot] {
                        if dt.has_face(t.v[0], t.v[1], t.v[2])
                            || dt.try_recover_face_32_flip(
                                t.v[0],
                                t.v[1],
                                t.v[2],
                                Some(&recovered_faces),
                                &mut edge_buf,
                            )
                        {
                            recovered_faces.insert(fk);
                            continue;
                        }
                    }
                }
                next_unrec.push(fk);
            }
            unrecovered = next_unrec;
            if unrecovered.is_empty() {
                break;
            }

            let mut recovered_any = false;
            let mut tried_single: BTreeSet<[u32; 3]> = BTreeSet::new();

            for (p_idx, p_tris) in pending_patches.iter_mut().enumerate() {
                let p_miss: Vec<PlcTri3> = p_tris
                    .iter()
                    .copied()
                    .filter(|t| !recovered_faces.contains(&sorted_face(t.v[0], t.v[1], t.v[2])))
                    .collect();
                if p_miss.is_empty() {
                    continue;
                }
                let is_periodic_patch = periodic_orbit_map.contains_key(&p_idx)
                    || (!orbits.is_empty() && orbits.is_periodic_face(p_miss[0].face_id));
                for comp in group_missing_components(&p_miss) {
                    if !is_periodic_patch {
                        if let Some(harv_faces) =
                            harvest_existing_dt_faces_for_comp(dt, &comp, diag)
                        {
                            recovered_any = true;
                            replace_active_comp(
                                &mut active_slots,
                                &mut active_map,
                                &comp,
                                &harv_faces,
                            );
                            replace_patch_comp(p_tris, &comp, &harv_faces);
                            for &fv in &harv_faces {
                                recovered_faces.insert(sorted_face(fv[0], fv[1], fv[2]));
                            }
                            continue;
                        }
                    }
                    if let Some(new_faces) = recover_cavity_for_patch(
                        dt,
                        &comp,
                        &recovered_faces,
                        steiner_fac,
                        diag,
                        !is_periodic_patch,
                    ) {
                        recovered_any = true;
                        replace_active_comp(&mut active_slots, &mut active_map, &comp, &new_faces);
                        replace_patch_comp(p_tris, &comp, &new_faces);
                        for &fv in &new_faces {
                            recovered_faces.insert(sorted_face(fv[0], fv[1], fv[2]));
                        }
                    } else if comp.len() > 1 {
                        for &t in &comp {
                            let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                            if !tried_single.insert(fk) {
                                continue;
                            }
                            if recover_cavity_for_patch(
                                dt,
                                &[t],
                                &recovered_faces,
                                steiner_fac,
                                diag,
                                !is_periodic_patch,
                            )
                            .is_some()
                            {
                                recovered_any = true;
                                recovered_faces.insert(fk);
                            }
                        }
                    } else if let Some(&t) = comp.first() {
                        tried_single.insert(sorted_face(t.v[0], t.v[1], t.v[2]));
                    }
                }
            }

            let rem_snapshot: Vec<PlcTri3> = unrecovered
                .iter()
                .filter_map(|fk| {
                    if recovered_faces.contains(fk) {
                        return None;
                    }
                    let slot = *active_map.get(fk)?;
                    active_slots[slot]
                })
                .collect();
            for t in rem_snapshot {
                let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                if recovered_faces.contains(&fk) || !tried_single.insert(fk) {
                    continue;
                }
                let allow_flip = orbits.is_empty() || !orbits.is_periodic_face(t.face_id);
                if recover_cavity_for_patch(
                    dt,
                    &[t],
                    &recovered_faces,
                    steiner_fac,
                    diag,
                    allow_flip,
                )
                .is_some()
                {
                    recovered_any = true;
                    recovered_faces.insert(fk);
                }
            }

            if !recovered_any {
                break;
            }
        }

        refresh_unrecovered(
            dt,
            &active_slots,
            &active_map,
            &mut recovered_faces,
            &mut unrecovered,
        );
        if unrecovered.is_empty()
            || steiner_round + 1 >= 24
            || steiner_seg + *steiner_fac >= opts.max_steiner_points
        {
            break;
        }

        enum SteinerCand {
            Chord {
                p_idx: Option<usize>,
                ek: [u32; 2],
                t1: PlcTri3,
                t2: PlcTri3,
                mid: [f64; 3],
            },
            Face {
                p_idx: Option<usize>,
                tri: PlcTri3,
                pt: [f64; 3],
            },
        }

        let mut handled_miss: BTreeSet<[u32; 3]> = BTreeSet::new();
        let mut candidates: Vec<SteinerCand> = Vec::new();
        let push_comp_cands =
            |out: &mut Vec<SteinerCand>, p_idx: Option<usize>, comp: &[PlcTri3]| {
                if out.len() >= 64 {
                    return;
                }
                let budget = (64 - out.len()).min(6);
                for pick in pick_circumcenter_candidates_for_comp(dt, comp, diag, budget) {
                    match pick {
                        CompSteinerPick::Face(tri, pt) => {
                            out.push(SteinerCand::Face { p_idx, tri, pt });
                        }
                        CompSteinerPick::Chord(ek, t1, t2, mid) => {
                            out.push(SteinerCand::Chord {
                                p_idx,
                                ek,
                                t1,
                                t2,
                                mid,
                            });
                        }
                    }
                    if out.len() >= 64 {
                        break;
                    }
                }
            };

        for (p_idx, p_tris) in pending_patches.iter().enumerate() {
            if candidates.len() >= 64 {
                break;
            }
            let p_miss: Vec<PlcTri3> = p_tris
                .iter()
                .copied()
                .filter(|t| {
                    let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                    !recovered_faces.contains(&fk) && handled_miss.insert(fk)
                })
                .collect();
            if p_miss.is_empty() {
                continue;
            }
            for comp in group_missing_components(&p_miss) {
                push_comp_cands(&mut candidates, Some(p_idx), &comp);
                if candidates.len() >= 64 {
                    break;
                }
            }
        }
        let mut ungrouped_pi_by_fk: BTreeMap<[u32; 3], usize> = BTreeMap::new();
        if candidates.len() < 64 {
            let mut ungrouped_miss: Vec<PlcTri3> = Vec::new();
            for &fk in &unrecovered {
                if !recovered_faces.contains(&fk) && handled_miss.insert(fk) {
                    if let Some(&slot) = active_map.get(&fk) {
                        if let Some(t) = active_slots[slot] {
                            ungrouped_miss.push(t);
                        }
                    }
                }
            }
            for comp in group_missing_components(&ungrouped_miss) {
                let before = candidates.len();
                push_comp_cands(&mut candidates, None, &comp);
                if candidates.len() > before {
                    let new_pi = pending_patches.len();
                    pending_patches.push(comp.clone());
                    for &t in &comp {
                        ungrouped_pi_by_fk.insert(sorted_face(t.v[0], t.v[1], t.v[2]), new_pi);
                    }
                }
                if candidates.len() >= 64 {
                    break;
                }
            }
        }

        let mut inserted_any = false;
        let mut modified_patches: BTreeSet<usize> = BTreeSet::new();
        for cand in candidates {
            if steiner_seg + *steiner_fac >= opts.max_steiner_points {
                break;
            }
            match cand {
                SteinerCand::Chord {
                    p_idx,
                    ek,
                    t1,
                    t2,
                    mid,
                } => {
                    let fk1 = sorted_face(t1.v[0], t1.v[1], t1.v[2]);
                    let fk2 = sorted_face(t2.v[0], t2.v[1], t2.v[2]);
                    if fk1 == fk2
                        || recovered_faces.contains(&fk1)
                        || recovered_faces.contains(&fk2)
                        || !active_map.contains_key(&fk1)
                        || !active_map.contains_key(&fk2)
                    {
                        continue;
                    }
                    if let Some(orbit) = p_idx.and_then(|pi| periodic_orbit_map.get(&pi)) {
                        let pi = p_idx.unwrap();
                        if steiner_seg + *steiner_fac + orbit.len() > opts.max_steiner_points {
                            break;
                        }
                        let my_sh = orbit
                            .iter()
                            .find(|&&(i, _)| i == pi)
                            .map(|&(_, sh)| sh)
                            .unwrap_or([0.0; 3]);
                        struct ChordImg {
                            img_pi: usize,
                            sh: [f64; 3],
                            ek_m: [u32; 2],
                            fk1_m: [u32; 3],
                            fk2_m: [u32; 3],
                            t1_m: PlcTri3,
                            t2_m: PlcTri3,
                            pt_m: [f64; 3],
                        }
                        let mut imgs: Vec<ChordImg> = Vec::with_capacity(orbit.len());
                        let mut valid_map = true;
                        for &(img_pi, img_sh) in orbit {
                            let delta = [
                                img_sh[0] - my_sh[0],
                                img_sh[1] - my_sh[1],
                                img_sh[2] - my_sh[2],
                            ];
                            let (Some(e0), Some(e1)) = (
                                orbits.map_vertex_shift(ek[0], delta),
                                orbits.map_vertex_shift(ek[1], delta),
                            ) else {
                                valid_map = false;
                                break;
                            };
                            let (Some(a0), Some(a1), Some(a2)) = (
                                orbits.map_vertex_shift(t1.v[0], delta),
                                orbits.map_vertex_shift(t1.v[1], delta),
                                orbits.map_vertex_shift(t1.v[2], delta),
                            ) else {
                                valid_map = false;
                                break;
                            };
                            let (Some(b0), Some(b1), Some(b2)) = (
                                orbits.map_vertex_shift(t2.v[0], delta),
                                orbits.map_vertex_shift(t2.v[1], delta),
                                orbits.map_vertex_shift(t2.v[2], delta),
                            ) else {
                                valid_map = false;
                                break;
                            };
                            let fk1_m = sorted_face(a0, a1, a2);
                            let fk2_m = sorted_face(b0, b1, b2);
                            let (Some(&s1), Some(&s2)) =
                                (active_map.get(&fk1_m), active_map.get(&fk2_m))
                            else {
                                valid_map = false;
                                break;
                            };
                            let (Some(t1_m), Some(t2_m)) = (active_slots[s1], active_slots[s2])
                            else {
                                valid_map = false;
                                break;
                            };
                            imgs.push(ChordImg {
                                img_pi,
                                sh: delta,
                                ek_m: [e0, e1],
                                fk1_m,
                                fk2_m,
                                t1_m,
                                t2_m,
                                pt_m: [mid[0] + delta[0], mid[1] + delta[1], mid[2] + delta[2]],
                            });
                        }
                        if !valid_map {
                            continue;
                        }
                        let mut rec_tmp = recovered_faces.clone();
                        for im in &imgs {
                            rec_tmp.remove(&im.fk1_m);
                            rec_tmp.remove(&im.fk2_m);
                        }
                        let dt_snap = dt.clone();
                        let mut built: Vec<(ChordImg, u32, [PlcTri3; 4])> =
                            Vec::with_capacity(imgs.len());
                        let mut ins_ok = true;
                        for im in imgs {
                            let vid = dt.push_point(im.pt_m);
                            let (Some(subs1), Some(subs2)) = (
                                split_tri_along_edge(im.t1_m, im.ek_m[0], im.ek_m[1], vid),
                                split_tri_along_edge(im.t2_m, im.ek_m[0], im.ek_m[1], vid),
                            ) else {
                                ins_ok = false;
                                break;
                            };
                            if !dt.insert_vertex(vid, Some(&rec_tmp), None) {
                                ins_ok = false;
                                break;
                            }
                            let subs = [subs1[0], subs1[1], subs2[0], subs2[1]];
                            built.push((im, vid, subs));
                        }
                        if !ins_ok {
                            *dt = dt_snap;
                            continue;
                        }
                        let mut orbit_members = Vec::with_capacity(built.len());
                        for (im, vid, subs) in built {
                            recovered_faces.remove(&im.fk1_m);
                            recovered_faces.remove(&im.fk2_m);
                            for fk in [im.fk1_m, im.fk2_m] {
                                if let Some(pos) = active_map.remove(&fk) {
                                    active_slots[pos] = None;
                                }
                            }
                            for sub in subs {
                                let fk = sorted_face(sub.v[0], sub.v[1], sub.v[2]);
                                let pos = active_slots.len();
                                active_slots.push(Some(sub));
                                active_map.insert(fk, pos);
                            }
                            pending_patches[im.img_pi].retain(|t| {
                                let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                                fk != im.fk1_m && fk != im.fk2_m
                            });
                            pending_patches[im.img_pi].extend_from_slice(&subs);
                            orbit_members.push((vid, im.sh));
                            *steiner_fac += 1;
                        }
                        orbits.register_vertex_orbit(orbit_members);
                        inserted_any = true;
                        continue;
                    }
                    let vid = dt.push_point(mid);
                    let (Some(subs1), Some(subs2)) = (
                        split_tri_along_edge(t1, ek[0], ek[1], vid),
                        split_tri_along_edge(t2, ek[0], ek[1], vid),
                    ) else {
                        dt.pop_point();
                        continue;
                    };
                    if !dt.insert_vertex(vid, Some(&recovered_faces), None) {
                        dt.pop_point();
                        continue;
                    }
                    *steiner_fac += 1;
                    inserted_any = true;
                    let subs = [subs1[0], subs1[1], subs2[0], subs2[1]];
                    for fk in [fk1, fk2] {
                        if let Some(pos) = active_map.remove(&fk) {
                            active_slots[pos] = None;
                        }
                    }
                    for sub in subs {
                        let fk = sorted_face(sub.v[0], sub.v[1], sub.v[2]);
                        let pos = active_slots.len();
                        active_slots.push(Some(sub));
                        active_map.insert(fk, pos);
                    }
                    if let Some(pi) = p_idx.or_else(|| ungrouped_pi_by_fk.get(&fk1).copied()) {
                        pending_patches[pi].retain(|t| {
                            let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                            fk != fk1 && fk != fk2
                        });
                        pending_patches[pi].extend_from_slice(&subs);
                        modified_patches.insert(pi);
                    } else {
                        let pi = pending_patches.len();
                        pending_patches.push(subs.to_vec());
                        modified_patches.insert(pi);
                    }
                }
                SteinerCand::Face {
                    p_idx,
                    tri: t_pick,
                    pt: p_new,
                } => {
                    let fk_pick = sorted_face(t_pick.v[0], t_pick.v[1], t_pick.v[2]);
                    if recovered_faces.contains(&fk_pick) || !active_map.contains_key(&fk_pick) {
                        continue;
                    }
                    if let Some(orbit) = p_idx.and_then(|pi| periodic_orbit_map.get(&pi)) {
                        let pi = p_idx.unwrap();
                        if steiner_seg + *steiner_fac + orbit.len() > opts.max_steiner_points {
                            break;
                        }
                        let my_sh = orbit
                            .iter()
                            .find(|&&(i, _)| i == pi)
                            .map(|&(_, sh)| sh)
                            .unwrap_or([0.0; 3]);
                        struct FaceImg {
                            img_pi: usize,
                            sh: [f64; 3],
                            fk_m: [u32; 3],
                            t_m: PlcTri3,
                            pt_m: [f64; 3],
                        }
                        let mut imgs: Vec<FaceImg> = Vec::with_capacity(orbit.len());
                        let mut valid_map = true;
                        for &(img_pi, img_sh) in orbit {
                            let delta = [
                                img_sh[0] - my_sh[0],
                                img_sh[1] - my_sh[1],
                                img_sh[2] - my_sh[2],
                            ];
                            let (Some(v0), Some(v1), Some(v2)) = (
                                orbits.map_vertex_shift(t_pick.v[0], delta),
                                orbits.map_vertex_shift(t_pick.v[1], delta),
                                orbits.map_vertex_shift(t_pick.v[2], delta),
                            ) else {
                                valid_map = false;
                                break;
                            };
                            let fk_m = sorted_face(v0, v1, v2);
                            let Some(&slot) = active_map.get(&fk_m) else {
                                valid_map = false;
                                break;
                            };
                            let Some(t_m) = active_slots[slot] else {
                                valid_map = false;
                                break;
                            };
                            imgs.push(FaceImg {
                                img_pi,
                                sh: delta,
                                fk_m,
                                t_m,
                                pt_m: [
                                    p_new[0] + delta[0],
                                    p_new[1] + delta[1],
                                    p_new[2] + delta[2],
                                ],
                            });
                        }
                        if !valid_map {
                            continue;
                        }
                        let mut rec_tmp = recovered_faces.clone();
                        for im in &imgs {
                            rec_tmp.remove(&im.fk_m);
                        }
                        let dt_snap = dt.clone();
                        let mut built: Vec<(FaceImg, u32, [PlcTri3; 3])> =
                            Vec::with_capacity(imgs.len());
                        let mut ins_ok = true;
                        for im in imgs {
                            let vid = dt.push_point(im.pt_m);
                            if !dt.insert_vertex(vid, Some(&rec_tmp), None) {
                                ins_ok = false;
                                break;
                            }
                            let subs = [
                                PlcTri3 {
                                    v: [im.t_m.v[0], im.t_m.v[1], vid],
                                    ..im.t_m
                                },
                                PlcTri3 {
                                    v: [im.t_m.v[1], im.t_m.v[2], vid],
                                    ..im.t_m
                                },
                                PlcTri3 {
                                    v: [im.t_m.v[2], im.t_m.v[0], vid],
                                    ..im.t_m
                                },
                            ];
                            built.push((im, vid, subs));
                        }
                        if !ins_ok {
                            *dt = dt_snap;
                            continue;
                        }
                        let mut orbit_members = Vec::with_capacity(built.len());
                        for (im, vid, subs) in built {
                            recovered_faces.remove(&im.fk_m);
                            if let Some(pos) = active_map.remove(&im.fk_m) {
                                active_slots[pos] = None;
                            }
                            for sub in subs {
                                let fk = sorted_face(sub.v[0], sub.v[1], sub.v[2]);
                                let pos = active_slots.len();
                                active_slots.push(Some(sub));
                                active_map.insert(fk, pos);
                            }
                            pending_patches[im.img_pi]
                                .retain(|t| sorted_face(t.v[0], t.v[1], t.v[2]) != im.fk_m);
                            pending_patches[im.img_pi].extend_from_slice(&subs);
                            orbit_members.push((vid, im.sh));
                            *steiner_fac += 1;
                        }
                        orbits.register_vertex_orbit(orbit_members);
                        inserted_any = true;
                        continue;
                    }
                    let vid = dt.push_point(p_new);
                    if !dt.insert_vertex(vid, Some(&recovered_faces), None) {
                        dt.pop_point();
                        continue;
                    }
                    *steiner_fac += 1;
                    inserted_any = true;
                    let subs = [
                        PlcTri3 {
                            v: [t_pick.v[0], t_pick.v[1], vid],
                            ..t_pick
                        },
                        PlcTri3 {
                            v: [t_pick.v[1], t_pick.v[2], vid],
                            ..t_pick
                        },
                        PlcTri3 {
                            v: [t_pick.v[2], t_pick.v[0], vid],
                            ..t_pick
                        },
                    ];
                    if let Some(pos) = active_map.remove(&fk_pick) {
                        active_slots[pos] = None;
                    }
                    for sub in subs {
                        let fk = sorted_face(sub.v[0], sub.v[1], sub.v[2]);
                        let pos = active_slots.len();
                        active_slots.push(Some(sub));
                        active_map.insert(fk, pos);
                    }
                    if let Some(pi) = p_idx.or_else(|| ungrouped_pi_by_fk.get(&fk_pick).copied()) {
                        pending_patches[pi]
                            .retain(|t| sorted_face(t.v[0], t.v[1], t.v[2]) != fk_pick);
                        pending_patches[pi].extend_from_slice(&subs);
                        modified_patches.insert(pi);
                    } else {
                        let pi = pending_patches.len();
                        pending_patches.push(subs.to_vec());
                        modified_patches.insert(pi);
                    }
                }
            }
        }
        for pi in modified_patches {
            let mut kept_rec: Vec<PlcTri3> = Vec::new();
            let mut unrec: Vec<PlcTri3> = Vec::new();
            for &t in &pending_patches[pi] {
                let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                if recovered_faces.contains(&fk) {
                    kept_rec.push(t);
                } else {
                    unrec.push(t);
                }
            }
            if unrec.len() >= 2 {
                for &t in &unrec {
                    let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                    if let Some(pos) = active_map.remove(&fk) {
                        active_slots[pos] = None;
                    }
                }
                lawson_flip_plc_tris(&mut unrec, &dt.pts);
                for &t in &unrec {
                    let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
                    let pos = active_slots.len();
                    active_slots.push(Some(t));
                    active_map.insert(fk, pos);
                }
                kept_rec.extend_from_slice(&unrec);
                pending_patches[pi] = kept_rec;
            }
        }
        if !inserted_any {
            break;
        }
    }

    Ok(active_slots.into_iter().flatten().collect())
}

pub(super) type RegionClassification = (BTreeMap<[u32; 3], PlcTri3>, Vec<u32>);

/// Stage 4: Multi-region BFS flood-fill (blocking on non-sheet walls, crossing & preserving `is_sheet`),
/// returning `(recovered_plc_face_map, tet_tag)`.
pub(super) fn classify_regions(
    dt: &Delaunay3,
    plc: &PlcInput3,
    active_tris: &[PlcTri3],
) -> Result<RegionClassification, String> {
    let mut plc_face_map: BTreeMap<[u32; 3], PlcTri3> = BTreeMap::new();
    let mut plc_face_owners: BTreeMap<[u32; 3], [u32; 2]> = BTreeMap::new();
    for &t in active_tris {
        if let Some(owners) = dt.find_face_tets(t.v[0], t.v[1], t.v[2]) {
            let fk = sorted_face(t.v[0], t.v[1], t.v[2]);
            plc_face_map.insert(fk, t);
            plc_face_owners.insert(fk, owners);
        }
    }
    if plc_face_map.is_empty() {
        return Err("cdt3d: failed to recover PLC boundary faces".into());
    }

    let n_tets = dt.tets.len();
    let mut tet_tag: Vec<u32> = vec![UNSET_TAG; n_tets];
    let mut bfs: VecDeque<u32> = VecDeque::new();

    for (ti, t) in dt.tets.iter().enumerate() {
        if t.alive && t.v.iter().any(|&v| Delaunay3::is_super(v)) {
            tet_tag[ti] = VOID_TAG;
            bfs.push_back(ti as u32);
        }
    }

    let is_interior_sheet = |tri: &PlcTri3| tri.is_sheet && tri.region_pos == tri.region_neg;
    let mut has_explicit_region_seed = false;
    for (&fk, &tri) in &plc_face_map {
        if is_interior_sheet(&tri) {
            continue;
        }
        let Some(&[ta, tb]) = plc_face_owners.get(&fk) else {
            continue;
        };
        for ti in [ta, tb] {
            if ti == NONE || !dt.tets[ti as usize].alive || tet_tag[ti as usize] == VOID_TAG {
                continue;
            }
            let tv = dt.tets[ti as usize].v;
            let opp = tv.iter().copied().find(|v| !fk.contains(v)).unwrap();
            let side = tet_orient(
                dt.pts[tri.v[0] as usize],
                dt.pts[tri.v[1] as usize],
                dt.pts[tri.v[2] as usize],
                dt.pts[opp as usize],
            );
            let want = if side > 0.0 {
                tri.region_pos
            } else if side < 0.0 {
                tri.region_neg
            } else {
                None
            };
            if let Some(reg) = want {
                if tet_tag[ti as usize] == UNSET_TAG {
                    tet_tag[ti as usize] = reg;
                    bfs.push_back(ti);
                    has_explicit_region_seed = true;
                }
            }
        }
    }

    for seed in &plc.region_seeds {
        if let Some(ti) = dt.locate(seed.p) {
            if tet_tag[ti as usize] != VOID_TAG {
                tet_tag[ti as usize] = seed.region_id;
                bfs.push_back(ti);
                has_explicit_region_seed = true;
            }
        }
    }

    while let Some(ti) = bfs.pop_front() {
        let tag = tet_tag[ti as usize];
        let t = dt.tets[ti as usize];
        for k in 0..4 {
            let nb = t.nb[k];
            if nb == NONE || !dt.tets[nb as usize].alive || tet_tag[nb as usize] != UNSET_TAG {
                continue;
            }
            let f = OUTWARD_FACE[k];
            let fk = sorted_face(t.v[f[0]], t.v[f[1]], t.v[f[2]]);
            if let Some(tri) = plc_face_map.get(&fk) {
                if !is_interior_sheet(tri) {
                    continue;
                }
            }
            tet_tag[nb as usize] = tag;
            bfs.push_back(nb);
        }
    }

    let any_region_tet = tet_tag
        .iter()
        .enumerate()
        .any(|(i, &tag)| dt.tets[i].alive && tag != UNSET_TAG && tag != VOID_TAG);
    if !any_region_tet || !has_explicit_region_seed {
        let default_reg = plc
            .tris
            .iter()
            .filter_map(|t| t.region_pos.or(t.region_neg))
            .min()
            .unwrap_or(0);
        let mut depth: Vec<u32> = vec![u32::MAX; n_tets];
        let mut dq: VecDeque<u32> = VecDeque::new();
        for (ti, t) in dt.tets.iter().enumerate() {
            if t.alive && t.v.iter().any(|&v| Delaunay3::is_super(v)) {
                depth[ti] = 0;
                dq.push_back(ti as u32);
            }
        }
        while let Some(ti) = dq.pop_front() {
            let d = depth[ti as usize];
            let t = dt.tets[ti as usize];
            for k in 0..4 {
                let nb = t.nb[k];
                if nb == NONE || !dt.tets[nb as usize].alive {
                    continue;
                }
                let f = OUTWARD_FACE[k];
                let fk = sorted_face(t.v[f[0]], t.v[f[1]], t.v[f[2]]);
                let is_wall = plc_face_map
                    .get(&fk)
                    .is_some_and(|tri| !is_interior_sheet(tri));
                let nd = d + u32::from(is_wall);
                if nd < depth[nb as usize] {
                    depth[nb as usize] = nd;
                    if is_wall {
                        dq.push_back(nb);
                    } else {
                        dq.push_front(nb);
                    }
                }
            }
        }
        for (ti, t) in dt.tets.iter().enumerate() {
            if !t.alive || t.v.iter().any(|&v| Delaunay3::is_super(v)) {
                continue;
            }
            if depth[ti] != u32::MAX && depth[ti] % 2 == 1 {
                tet_tag[ti] = default_reg;
            } else {
                tet_tag[ti] = VOID_TAG;
            }
        }
    }

    Ok((plc_face_map, tet_tag))
}
