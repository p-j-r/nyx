// SPDX-License-Identifier: (AGPL-3.0-only OR LicenseRef-nyx-Commercial) AND BSD-2-Clause
// Copyright (C) 2026 p-j-r
//! Stage 5b: Klingner–Shewchuk deterministic sliver elimination:
//! - Multi-face topological flips: `2-3` face flips, `3-2` / `4-4` / `5-6`..`7-10` Klincsek DP
//!   interior edge removal, and 2-sided coplanar boundary/interface quad diagonal removal
//!   maximizing minimum dihedral sine / angle under strict `orient3d > 0`
//! - Nonsmooth min-dihedral interior vertex smoothing (3D active-set minimax steepest ascent +
//!   damped backtracking; strictly rejects any move reducing min dihedral or creating inverted tets;
//!   all boundary, interface, sheet, crease, corner, and periodic vertices remain locked)
//! - Sliver-targeted interior splitting and safe coplanar outer-boundary chord splitting.

use super::delaunay::Delaunay3;
use super::predicates::{
    cross3, dist3, dot3, orient_positive_tet, point_triangle_dist, sorted_edge, sorted_face, sub3,
    tet_circumsphere, tet_det6_f64, tet_dihedral_stats, tet_folded_dihedrals_with_grad_v0,
    tet_mean_ratio, tet_orient, NONE, OUTWARD_FACE, TET_EDGES, UNSET_TAG, VOID_TAG,
};
use super::recovery::split_tri_along_edge;
use super::{Cdt3dOptions, PlcCrease3, PlcTri3};
use crate::meshing::bvh3::{Aabb3, Bvh3};
use crate::meshing::mis::{
    morton3_63, par_map, par_sort_by_unique_key, world_bounds, MortonMisWorkspace,
};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy)]
struct DihedralScore {
    min_sin: f64,
    min_ang: f64,
    min_q: f64,
}

impl DihedralScore {
    #[inline]
    fn is_better_than(self, other: Self) -> bool {
        self.min_sin > other.min_sin + 1e-12
            || ((self.min_sin - other.min_sin).abs() <= 1e-12
                && (self.min_ang > other.min_ang + 1e-12
                    || ((self.min_ang - other.min_ang).abs() <= 1e-12 && self.min_q > other.min_q)))
    }

    #[inline]
    fn min(self, other: Self) -> Self {
        let m_sin_ang = if self.min_sin < other.min_sin
            || ((self.min_sin - other.min_sin).abs() <= 1e-12 && self.min_ang < other.min_ang)
        {
            (self.min_sin, self.min_ang)
        } else {
            (other.min_sin, other.min_ang)
        };
        Self {
            min_sin: m_sin_ang.0,
            min_ang: m_sin_ang.1,
            min_q: self.min_q.min(other.min_q),
        }
    }
}

#[inline]
fn tet_score(pts: &[[f64; 3]], tv: [u32; 4]) -> Option<DihedralScore> {
    let (min_ang, _, min_sin) = tet_dihedral_stats(pts, tv)?;
    let min_q = tet_mean_ratio(pts, tv);
    if !(min_q > 0.0 && min_q.is_finite()) {
        return None;
    }
    Some(DihedralScore {
        min_sin,
        min_ang,
        min_q,
    })
}

/// Fast `sin^2(min dihedral)` without `sqrt` or `atan2` for filtering and DP scoring.
#[inline]
fn tet_min_sin2(pts: &[[f64; 3]], tv: [u32; 4]) -> Option<f64> {
    let p0 = pts[tv[0] as usize];
    let p1 = pts[tv[1] as usize];
    let p2 = pts[tv[2] as usize];
    let p3 = pts[tv[3] as usize];
    let e01 = sub3(p1, p0);
    let e02 = sub3(p2, p0);
    let e03 = sub3(p3, p0);
    let e12 = sub3(p2, p1);
    let e13 = sub3(p3, p1);
    let n = [
        cross3(e12, e13),
        cross3(e03, e02),
        cross3(e01, e03),
        cross3(e02, e01),
    ];
    let d = [
        dot3(n[0], n[0]),
        dot3(n[1], n[1]),
        dot3(n[2], n[2]),
        dot3(n[3], n[3]),
    ];
    if d.iter().any(|&v| !(v > 1e-300 && v.is_finite())) {
        return None;
    }
    let mut min_s2 = f64::INFINITY;
    for i in 0..4 {
        for j in (i + 1)..4 {
            let denom = d[i] * d[j];
            if !(denom > 1e-300 && denom.is_finite()) {
                return None;
            }
            let c = cross3(n[i], n[j]);
            let s2 = (dot3(c, c) / denom).max(0.0);
            min_s2 = min_s2.min(s2);
        }
    }
    Some(min_s2)
}

#[inline]
fn tet_positive_fast_pts(p: [[f64; 3]; 4]) -> bool {
    let det6 = tet_det6_f64(p[0], p[1], p[2], p[3]);
    if !(det6 > 0.0 && det6.is_finite()) {
        return false;
    }
    let mut max_e2 = 0.0f64;
    for i in 0..4 {
        for j in (i + 1)..4 {
            let d = sub3(p[j], p[i]);
            max_e2 = max_e2.max(dot3(d, d));
        }
    }
    let scale3 = max_e2 * max_e2.sqrt();
    if det6 <= 1e-10 * scale3 {
        tet_orient(p[0], p[1], p[2], p[3]) > 0.0
    } else {
        true
    }
}

#[inline]
fn tet_positive_fast(pts: &[[f64; 3]], tv: [u32; 4]) -> bool {
    tet_positive_fast_pts([
        pts[tv[0] as usize],
        pts[tv[1] as usize],
        pts[tv[2] as usize],
        pts[tv[3] as usize],
    ])
}

#[inline]
fn tet_mean_ratio_pts(p: [[f64; 3]; 4]) -> f64 {
    let det6 = tet_det6_f64(p[0], p[1], p[2], p[3]);
    if !(det6 > 0.0 && det6.is_finite()) {
        return 0.0;
    }
    let mut sum_l2 = 0.0f64;
    for &(i, j) in &TET_EDGES {
        let d = sub3(p[i], p[j]);
        sum_l2 += dot3(d, d);
    }
    if !(sum_l2 > 0.0 && sum_l2.is_finite()) {
        return 0.0;
    }
    (12.0 * (0.5 * det6).cbrt().powi(2) / sum_l2).clamp(0.0, 1.0)
}

#[inline]
fn accepts_flip_improvement(old: DihedralScore, new: DihedralScore) -> bool {
    // Protect tet_mean_ratio on low-quality cells so angle nudges never create needle slivers.
    if old.min_q < 0.02 && new.min_q < old.min_q {
        return false;
    }
    if old.min_q >= 0.01 && new.min_q < 0.01 {
        return false;
    }
    (new.min_sin > old.min_sin * 1.005 && new.min_ang >= old.min_ang - 1e-12)
        || (new.min_sin > old.min_sin * 1.05 && new.min_ang > 0.15)
        || (old.min_q < 0.05
            && new.min_q > old.min_q * 1.02
            && new.min_sin >= old.min_sin * 0.98
            && new.min_ang >= old.min_ang * 0.98)
        || (old.min_q < 0.01
            && new.min_q > old.min_q * 1.02
            && new.min_sin >= old.min_sin * 0.85
            && new.min_ang >= old.min_ang * 0.85)
}

fn mark_dirty_around_vertices(
    dt: &Delaunay3,
    verts: &[u32],
    dirty_tets: &mut Vec<bool>,
    dirty_verts: &mut Vec<bool>,
) {
    dirty_tets.resize(dt.tets.len(), true);
    dirty_verts.resize(dt.pts.len(), true);
    for &v in verts {
        if let Some(slot) = dirty_verts.get_mut(v as usize) {
            *slot = true;
        }
        if let Some(inc) = dt.vert_tets.get(v as usize) {
            for &ti in inc {
                let idx = ti as usize;
                if idx < dirty_tets.len() {
                    dirty_tets[idx] = true;
                }
                for &nv in &dt.tets[idx].v {
                    if let Some(vslot) = dirty_verts.get_mut(nv as usize) {
                        *vslot = true;
                    }
                }
            }
        }
    }
}

/// Extracts the ordered cyclic link `[w_0, ..., w_{n-1}]` around `(a, b)` from `star`, oriented
/// so `tet_orient(a, b, w_m, w_{m+1}) > 0` for all `m`.
fn ordered_edge_ring(dt: &Delaunay3, a: u32, b: u32, star: &[u32]) -> Option<Vec<u32>> {
    let n = star.len();
    if n < 3 {
        return None;
    }
    let mut pairs = Vec::with_capacity(n);
    for &si in star {
        let t = dt.tets[si as usize];
        let mut o = [0u32; 2];
        let mut cnt = 0usize;
        for &v in &t.v {
            if v != a && v != b {
                if cnt >= 2 {
                    return None;
                }
                o[cnt] = v;
                cnt += 1;
            }
        }
        if cnt != 2 || o[0] == o[1] {
            return None;
        }
        pairs.push(o);
    }

    let first_shared = pairs[0].iter().copied().find(|w| pairs[1].contains(w))?;
    let w0 = if pairs[0][0] == first_shared {
        pairs[0][1]
    } else {
        pairs[0][0]
    };
    let mut ring = Vec::with_capacity(n);
    ring.push(w0);
    ring.push(first_shared);
    for pair in &pairs[1..(n - 1)] {
        let cur = *ring.last().unwrap();
        let next = if pair[0] == cur {
            pair[1]
        } else if pair[1] == cur {
            pair[0]
        } else {
            return None;
        };
        if ring.contains(&next) {
            return None;
        }
        ring.push(next);
    }
    if ring.len() != n {
        return None;
    }
    let last = *ring.last().unwrap();
    if !((pairs[n - 1][0] == last && pairs[n - 1][1] == w0)
        || (pairs[n - 1][1] == last && pairs[n - 1][0] == w0))
    {
        return None;
    }

    let sign_fast_or_exact = |w0: u32, w1: u32| -> f64 {
        let p0 = dt.pts[a as usize];
        let p1 = dt.pts[b as usize];
        let p2 = dt.pts[w0 as usize];
        let p3 = dt.pts[w1 as usize];
        let det6 = tet_det6_f64(p0, p1, p2, p3);
        let d01 = sub3(p1, p0);
        let d02 = sub3(p2, p0);
        let d03 = sub3(p3, p0);
        let s2 = dot3(d01, d01).max(dot3(d02, d02)).max(dot3(d03, d03));
        if det6.abs() <= 1e-10 * s2 * s2.sqrt() {
            tet_orient(p0, p1, p2, p3)
        } else {
            det6
        }
    };
    let s0 = sign_fast_or_exact(ring[0], ring[1]);
    if s0 == 0.0 {
        return None;
    }
    if s0 < 0.0 {
        ring.reverse();
    }
    for m in 0..n {
        if sign_fast_or_exact(ring[m], ring[(m + 1) % n]) <= 0.0 {
            return None;
        }
    }
    Some(ring)
}

type SliverSwap = (Vec<u32>, Vec<[u32; 4]>, Vec<u32>);

/// Read-only Klincsek DP edge-removal planner for closed interior stars of `3..=7` tets (`3-2`,
/// `4-4`, `5-6`, `6-8`, `7-10`) maximizing `(min_sin_dihedral, min_dihedral_rad)` under strict
/// `tet_orient > 0`. Returns `(old_star_tets, new_tets, stencil_verts)` without mutating `dt`.
fn plan_klincsek_edge_removal(
    dt: &Delaunay3,
    tet_tag: &[u32],
    ti: usize,
    reg: u32,
    blocked_edges: &BTreeSet<[u32; 2]>,
    blocked_faces: &BTreeSet<[u32; 3]>,
) -> Option<SliverSwap> {
    let t = dt.tets[ti];
    for &(ei, ej) in &TET_EDGES {
        let a = t.v[ei];
        let b = t.v[ej];
        if blocked_edges.contains(&sorted_edge(a, b)) {
            continue;
        }
        let Some(star) = dt.edge_star(a, b, ti as u32) else {
            continue;
        };
        let n = star.len();
        if !(3..=7).contains(&n) {
            continue;
        }
        let star_ok = star.iter().all(|&si| {
            let ts = dt.tets[si as usize];
            ts.alive && tet_tag[si as usize] == reg && !ts.v.iter().any(|&v| Delaunay3::is_super(v))
        });
        if !star_ok {
            continue;
        }
        let Some(ring) = ordered_edge_ring(dt, a, b, &star) else {
            continue;
        };
        if ring
            .iter()
            .any(|&w| blocked_faces.contains(&sorted_face(a, b, w)))
        {
            continue;
        }
        if n == 3 {
            let fk = sorted_face(ring[0], ring[1], ring[2]);
            if blocked_faces.contains(&fk) || dt.has_face(ring[0], ring[1], ring[2]) {
                continue;
            }
        }

        let mut old_min_sin2 = f64::INFINITY;
        let mut old_min_q = f64::INFINITY;
        let mut old_det6 = 0.0f64;
        let mut valid_old = true;
        for &si in &star {
            let tv = dt.tets[si as usize].v;
            let Some(s2) = tet_min_sin2(&dt.pts, tv) else {
                valid_old = false;
                break;
            };
            old_min_sin2 = old_min_sin2.min(s2);
            old_min_q = old_min_q.min(tet_mean_ratio(&dt.pts, tv));
            old_det6 += tet_det6_f64(
                dt.pts[tv[0] as usize],
                dt.pts[tv[1] as usize],
                dt.pts[tv[2] as usize],
                dt.pts[tv[3] as usize],
            );
        }
        if !valid_old || !(old_det6 > 0.0 && old_det6.is_finite()) {
            continue;
        }

        // Precompute chord availability matrix once per star (`n <= 7`) to avoid repeated edge scans.
        let mut chord_mat = [[true; 7]; 7];
        for i in 0..n {
            for j in (i + 2)..n {
                if i == 0 && j == n - 1 {
                    continue;
                }
                let ek = sorted_edge(ring[i], ring[j]);
                let ok = !blocked_edges.contains(&ek) && !dt.has_edge(ring[i], ring[j]);
                chord_mat[i][j] = ok;
                chord_mat[j][i] = ok;
            }
        }

        let eval_tri = |i: usize, k: usize, j: usize| -> Option<f64> {
            if !chord_mat[i][k] || !chord_mat[k][j] || !chord_mat[i][j] {
                return None;
            }
            let (wi, wk, wj) = (ring[i], ring[k], ring[j]);
            let tb = [wi, wk, wj, b];
            let ta = [wi, wj, wk, a];
            if !tet_positive_fast(&dt.pts, tb) || !tet_positive_fast(&dt.pts, ta) {
                return None;
            }
            let sb = tet_min_sin2(&dt.pts, tb)?;
            let sa = tet_min_sin2(&dt.pts, ta)?;
            Some(sb.min(sa))
        };

        let mut best = [[-1.0f64; 7]; 7];
        let mut best_k = [[0usize; 7]; 7];
        for len in 2..n {
            for i in 0..(n - len) {
                let j = i + len;
                let mut best_s2 = -1.0f64;
                let mut bk = 0usize;
                for k in (i + 1)..j {
                    let Some(tri_s2) = eval_tri(i, k, j) else {
                        continue;
                    };
                    let mut cand = tri_s2;
                    if k - i >= 2 {
                        let left = best[i][k];
                        if left <= 0.0 {
                            continue;
                        }
                        cand = cand.min(left);
                    }
                    if j - k >= 2 {
                        let right = best[k][j];
                        if right <= 0.0 {
                            continue;
                        }
                        cand = cand.min(right);
                    }
                    if cand > best_s2 {
                        best_s2 = cand;
                        bk = k;
                    }
                }
                best[i][j] = best_s2;
                best_k[i][j] = bk;
            }
        }

        let new_min_sin2 = best[0][n - 1];
        let min_sin2_gate = if old_min_q < 0.05 {
            old_min_sin2 * (0.98 * 0.98)
        } else {
            old_min_sin2 * (1.005 * 1.005)
        };
        if !(new_min_sin2 > min_sin2_gate) {
            continue;
        }

        let mut new_tets: Vec<[u32; 4]> = Vec::with_capacity(2 * (n - 2));
        let mut stack = Vec::with_capacity(n);
        stack.push((0usize, n - 1));
        while let Some((i, j)) = stack.pop() {
            if j - i < 2 {
                continue;
            }
            let k = best_k[i][j];
            let (wi, wk, wj) = (ring[i], ring[k], ring[j]);
            new_tets.push([wi, wk, wj, b]);
            new_tets.push([wi, wj, wk, a]);
            stack.push((i, k));
            stack.push((k, j));
        }

        // Exact final orientation + exact `(min_sin, min_ang)` verification before accepting.
        if new_tets.iter().any(|tv| {
            tet_orient(
                dt.pts[tv[0] as usize],
                dt.pts[tv[1] as usize],
                dt.pts[tv[2] as usize],
                dt.pts[tv[3] as usize],
            ) <= 0.0
        }) {
            continue;
        }
        let mut old_score = DihedralScore {
            min_sin: f64::INFINITY,
            min_ang: f64::INFINITY,
            min_q: f64::INFINITY,
        };
        let mut ok_old = true;
        for &si in &star {
            if let Some(sc) = tet_score(&dt.pts, dt.tets[si as usize].v) {
                old_score = old_score.min(sc);
            } else {
                ok_old = false;
                break;
            }
        }
        let mut new_score = DihedralScore {
            min_sin: f64::INFINITY,
            min_ang: f64::INFINITY,
            min_q: f64::INFINITY,
        };
        let mut ok_new = true;
        for &tv in &new_tets {
            if let Some(sc) = tet_score(&dt.pts, tv) {
                new_score = new_score.min(sc);
            } else {
                ok_new = false;
                break;
            }
        }
        if !ok_old || !ok_new || !accepts_flip_improvement(old_score, new_score) {
            continue;
        }

        let new_det6: f64 = new_tets
            .iter()
            .map(|tv| {
                tet_det6_f64(
                    dt.pts[tv[0] as usize],
                    dt.pts[tv[1] as usize],
                    dt.pts[tv[2] as usize],
                    dt.pts[tv[3] as usize],
                )
            })
            .sum();
        if (new_det6 - old_det6).abs() > 1e-6 * old_det6.max(1e-300) {
            continue;
        }

        let mut stencil_verts = ring;
        stencil_verts.push(a);
        stencil_verts.push(b);
        stencil_verts.sort_unstable();
        stencil_verts.dedup();
        return Some((star, new_tets, stencil_verts));
    }
    None
}

/// Read-only `2-3` face-flip planner for unblocked interior sliver face of `ti`.
fn plan_23_flip(
    dt: &Delaunay3,
    tet_tag: &[u32],
    ti: usize,
    reg: u32,
    old_sc_ti: DihedralScore,
    blocked_faces: &BTreeSet<[u32; 3]>,
) -> Option<SliverSwap> {
    let t = dt.tets[ti];
    for k in 0..4 {
        let nb = t.nb[k];
        if nb == NONE || !dt.tets[nb as usize].alive || tet_tag[nb as usize] != reg {
            continue;
        }
        let t_nb = dt.tets[nb as usize];
        if t_nb.v.iter().any(|&v| Delaunay3::is_super(v)) {
            continue;
        }
        let f = OUTWARD_FACE[k];
        let (u, v, w) = (t.v[f[0]], t.v[f[1]], t.v[f[2]]);
        if blocked_faces.contains(&sorted_face(u, v, w)) {
            continue;
        }
        let Some(kb) = t_nb.nb.iter().position(|&x| x == ti as u32) else {
            continue;
        };
        let a = t.v[k];
        let b = t_nb.v[kb];
        if dt.has_edge(a, b) {
            continue;
        }
        let o1 = tet_orient(
            dt.pts[a as usize],
            dt.pts[b as usize],
            dt.pts[u as usize],
            dt.pts[v as usize],
        );
        let o2 = tet_orient(
            dt.pts[a as usize],
            dt.pts[b as usize],
            dt.pts[v as usize],
            dt.pts[w as usize],
        );
        let o3 = tet_orient(
            dt.pts[a as usize],
            dt.pts[b as usize],
            dt.pts[w as usize],
            dt.pts[u as usize],
        );
        let pos = o1 > 0.0 && o2 > 0.0 && o3 > 0.0;
        let neg = o1 < 0.0 && o2 < 0.0 && o3 < 0.0;
        if !pos && !neg {
            continue;
        }
        let raw3 = if pos {
            [[a, b, u, v], [a, b, v, w], [a, b, w, u]]
        } else {
            [[a, b, v, u], [a, b, w, v], [a, b, u, w]]
        };
        if raw3.iter().any(|tv| {
            tet_orient(
                dt.pts[tv[0] as usize],
                dt.pts[tv[1] as usize],
                dt.pts[tv[2] as usize],
                dt.pts[tv[3] as usize],
            ) <= 0.0
                || tet_det6_f64(
                    dt.pts[tv[0] as usize],
                    dt.pts[tv[1] as usize],
                    dt.pts[tv[2] as usize],
                    dt.pts[tv[3] as usize],
                ) <= 0.0
        }) {
            continue;
        }
        let Some(sc_nb) = tet_score(&dt.pts, t_nb.v) else {
            continue;
        };
        let old_pair = old_sc_ti.min(sc_nb);
        let mut new_pair = DihedralScore {
            min_sin: f64::INFINITY,
            min_ang: f64::INFINITY,
            min_q: f64::INFINITY,
        };
        let mut ok3 = true;
        for &tv in &raw3 {
            let Some(sc) = tet_score(&dt.pts, tv) else {
                ok3 = false;
                break;
            };
            new_pair = new_pair.min(sc);
        }
        if !ok3 || !accepts_flip_improvement(old_pair, new_pair) {
            continue;
        }
        let old_det6 = tet_det6_f64(
            dt.pts[t.v[0] as usize],
            dt.pts[t.v[1] as usize],
            dt.pts[t.v[2] as usize],
            dt.pts[t.v[3] as usize],
        ) + tet_det6_f64(
            dt.pts[t_nb.v[0] as usize],
            dt.pts[t_nb.v[1] as usize],
            dt.pts[t_nb.v[2] as usize],
            dt.pts[t_nb.v[3] as usize],
        );
        let new_det6: f64 = raw3
            .iter()
            .map(|tv| {
                tet_det6_f64(
                    dt.pts[tv[0] as usize],
                    dt.pts[tv[1] as usize],
                    dt.pts[tv[2] as usize],
                    dt.pts[tv[3] as usize],
                )
            })
            .sum();
        if (new_det6 - old_det6).abs() > 1e-6 * old_det6.max(1e-300) {
            continue;
        }
        let mut stencil_verts = vec![a, b, u, v, w];
        stencil_verts.sort_unstable();
        stencil_verts.dedup();
        return Some((vec![ti as u32, nb], raw3.to_vec(), stencil_verts));
    }
    None
}

/// Eliminates a flat boundary/interface sliver `ti = [u, v, p, q]` whose two faces `(u, v, p)` and
/// `(u, v, q)` form a strictly coplanar quad on a non-sheet, non-crease PLC surface by flipping the
/// surface diagonal `(u, v) -> (p, q)` across the adjacent open fan on the opposite side.
#[allow(clippy::too_many_arguments)]
fn try_coplanar_boundary_sliver_flip(
    dt: &mut Delaunay3,
    tet_tag: &mut Vec<u32>,
    ti: usize,
    reg: u32,
    plc_face_map: &mut BTreeMap<[u32; 3], PlcTri3>,
    edge_plc_faces: &mut BTreeMap<[u32; 2], Vec<[u32; 3]>>,
    blocked_faces: &mut BTreeSet<[u32; 3]>,
    blocked_edges: &mut BTreeSet<[u32; 2]>,
    crease_edges: &BTreeSet<[u32; 2]>,
) -> Option<Vec<u32>> {
    let t = dt.tets[ti];
    let old_ti_score = tet_score(&dt.pts, t.v)?;

    for &(ei, ej) in &TET_EDGES {
        let u = t.v[ei];
        let v = t.v[ej];
        let ek = sorted_edge(u, v);
        if crease_edges.contains(&ek) {
            continue;
        }
        let Some(inc_fks) = edge_plc_faces.get(&ek) else {
            continue;
        };
        if inc_fks.len() != 2 {
            continue;
        }

        let mut pq = [0u32; 2];
        let mut oc = 0usize;
        for &w in &t.v {
            if w != u && w != v && oc < 2 {
                pq[oc] = w;
                oc += 1;
            }
        }
        if oc != 2 {
            continue;
        }
        let (p, q) = (pq[0], pq[1]);
        let fk1 = sorted_face(u, v, p);
        let fk2 = sorted_face(u, v, q);
        if !((inc_fks[0] == fk1 && inc_fks[1] == fk2) || (inc_fks[0] == fk2 && inc_fks[1] == fk1)) {
            continue;
        }
        let (Some(&tri1), Some(&tri2)) = (plc_face_map.get(&fk1), plc_face_map.get(&fk2)) else {
            continue;
        };
        if tri1.is_sheet
            || tri2.is_sheet
            || tri1.face_id != tri2.face_id
            || tri1.surface_id != tri2.surface_id
            || tri1.region_pos != tri2.region_pos
            || tri1.region_neg != tri2.region_neg
        {
            continue;
        }

        let n1 = cross3(
            sub3(dt.pts[tri1.v[1] as usize], dt.pts[tri1.v[0] as usize]),
            sub3(dt.pts[tri1.v[2] as usize], dt.pts[tri1.v[0] as usize]),
        );
        let n2 = cross3(
            sub3(dt.pts[tri2.v[1] as usize], dt.pts[tri2.v[0] as usize]),
            sub3(dt.pts[tri2.v[2] as usize], dt.pts[tri2.v[0] as usize]),
        );
        let l1 = dot3(n1, n1).sqrt();
        let l2 = dot3(n2, n2).sqrt();
        if !(l1 > 1e-300 && l2 > 1e-300 && l1.is_finite() && l2.is_finite()) {
            continue;
        }
        if dot3(n1, n2) / (l1 * l2) < 1.0 - 1e-8 {
            continue;
        }
        // Verify quad (u, p, v, q) is strictly convex in the tangent plane and neither new
        // triangle `(p, q, u)` nor `(p, q, v)` is degenerate/collinear.
        let n1_u = [n1[0] / l1, n1[1] / l1, n1[2] / l1];
        let (pu, pv, pp, pq) = (
            dt.pts[u as usize],
            dt.pts[v as usize],
            dt.pts[p as usize],
            dt.pts[q as usize],
        );
        let dpq = sub3(pq, pp);
        let duv = sub3(pv, pu);
        let s_u = dot3(cross3(dpq, sub3(pu, pp)), n1_u);
        let s_v = dot3(cross3(dpq, sub3(pv, pp)), n1_u);
        let o_p = dot3(cross3(duv, sub3(pp, pu)), n1_u);
        let o_q = dot3(cross3(duv, sub3(pq, pu)), n1_u);
        if !(o_p * o_q < 0.0 && s_u * s_v < 0.0) {
            continue;
        }
        let max_old_a = o_p.abs().max(o_q.abs());
        let pq_len2 = dot3(dpq, dpq);
        if s_u.abs().min(s_v.abs()) <= 1e-3 * max_old_a
            || s_u.abs().min(s_v.abs()) <= 1e-4 * pq_len2
        {
            continue;
        }

        let nfk1 = sorted_face(p, q, u);
        let nfk2 = sorted_face(p, q, v);
        if blocked_faces.contains(&nfk1)
            || blocked_faces.contains(&nfk2)
            || crease_edges.contains(&sorted_edge(p, q))
        {
            continue;
        }

        let Some(star) = dt.edge_star(u, v, ti as u32) else {
            continue;
        };
        if star.len() < 3 || star.len() > 8 {
            continue;
        }
        let other_fan: Vec<u32> = star.iter().copied().filter(|&si| si != ti as u32).collect();
        if other_fan.len() + 1 != star.len() || other_fan.len() < 2 {
            continue;
        }
        let other_tag = tet_tag[other_fan[0] as usize];
        if other_tag == reg
            || other_tag == UNSET_TAG
            || other_fan.iter().any(|&si| {
                let ts = dt.tets[si as usize];
                !ts.alive
                    || tet_tag[si as usize] != other_tag
                    || (other_tag != VOID_TAG && ts.v.iter().any(|&x| Delaunay3::is_super(x)))
            })
        {
            continue;
        }

        // Order `other_fan` as an open path `[w_0=p, w_1, ..., w_m=q]`.
        let mut pairs: Vec<[u32; 2]> = Vec::with_capacity(other_fan.len());
        let mut valid_pairs = true;
        for &si in &other_fan {
            let mut o = [0u32; 2];
            let mut c = 0usize;
            for &x in &dt.tets[si as usize].v {
                if x != u && x != v && c < 2 {
                    o[c] = x;
                    c += 1;
                }
            }
            if c != 2 || o[0] == o[1] {
                valid_pairs = false;
                break;
            }
            pairs.push(o);
        }
        if !valid_pairs {
            continue;
        }
        let mut path = Vec::with_capacity(other_fan.len() + 1);
        path.push(p);
        let mut used = vec![false; pairs.len()];
        let mut path_ok = true;
        for _ in 0..pairs.len() {
            let cur = *path.last().unwrap();
            let mut nxt_opt = None;
            for (pi, pair) in pairs.iter().enumerate() {
                if used[pi] {
                    continue;
                }
                if pair[0] == cur {
                    nxt_opt = Some((pi, pair[1]));
                    break;
                } else if pair[1] == cur {
                    nxt_opt = Some((pi, pair[0]));
                    break;
                }
            }
            let Some((pi, nxt)) = nxt_opt else {
                path_ok = false;
                break;
            };
            used[pi] = true;
            path.push(nxt);
        }
        if !path_ok || *path.last().unwrap() != q || path.len() != other_fan.len() + 1 {
            continue;
        }
        // Reject if any internal vertex appears twice
        let distinct_path: BTreeSet<u32> = path.iter().copied().collect();
        if distinct_path.len() != path.len() {
            continue;
        }

        let m = path.len();
        let chord_free = |i: usize, j: usize| -> bool {
            if j <= i + 1 {
                return true;
            }
            if i == 0 && j + 1 == m {
                return true;
            }
            let ek_c = sorted_edge(path[i], path[j]);
            !blocked_edges.contains(&ek_c) && !dt.has_edge(path[i], path[j])
        };

        let mut old_score = old_ti_score;
        if other_tag != VOID_TAG {
            let mut ok_old = true;
            for &si in &other_fan {
                let Some(sc) = tet_score(&dt.pts, dt.tets[si as usize].v) else {
                    ok_old = false;
                    break;
                };
                old_score = old_score.min(sc);
            }
            if !ok_old {
                continue;
            }
        }

        let eval_fan_tri =
            |i: usize, k: usize, j: usize| -> Option<([u32; 4], [u32; 4], DihedralScore)> {
                if !chord_free(i, k) || !chord_free(k, j) || !chord_free(i, j) {
                    return None;
                }
                let (wi, wk, wj) = (path[i], path[k], path[j]);
                let tu = orient_positive_tet(&dt.pts, [wi, wk, wj, u])?;
                let tv = orient_positive_tet(&dt.pts, [wi, wj, wk, v])?;
                // Require u and v lie strictly on opposite sides of triangle (wi, wk, wj)
                let ou = tet_orient(
                    dt.pts[wi as usize],
                    dt.pts[wk as usize],
                    dt.pts[wj as usize],
                    dt.pts[u as usize],
                );
                let ov = tet_orient(
                    dt.pts[wi as usize],
                    dt.pts[wk as usize],
                    dt.pts[wj as usize],
                    dt.pts[v as usize],
                );
                if !(ou * ov < 0.0) {
                    return None;
                }
                let sc = if other_tag == VOID_TAG {
                    DihedralScore {
                        min_sin: 1.0,
                        min_ang: 1.0,
                        min_q: 1.0,
                    }
                } else {
                    tet_score(&dt.pts, tu)?.min(tet_score(&dt.pts, tv)?)
                };
                Some((tu, tv, sc))
            };

        const UNSET_S: DihedralScore = DihedralScore {
            min_sin: -1.0,
            min_ang: -1.0,
            min_q: -1.0,
        };
        let mut best = [[(UNSET_S, 0usize); 9]; 9];
        for len in 2..m {
            for i in 0..(m - len) {
                let j = i + len;
                let mut best_c = (UNSET_S, 0usize);
                for k in (i + 1)..j {
                    let Some((_, _, tsc)) = eval_fan_tri(i, k, j) else {
                        continue;
                    };
                    let mut cand = tsc;
                    if k - i >= 2 {
                        let left = best[i][k].0;
                        if left.min_sin <= 0.0 {
                            continue;
                        }
                        cand = cand.min(left);
                    }
                    if j - k >= 2 {
                        let right = best[k][j].0;
                        if right.min_sin <= 0.0 {
                            continue;
                        }
                        cand = cand.min(right);
                    }
                    if cand.is_better_than(best_c.0) {
                        best_c = (cand, k);
                    }
                }
                best[i][j] = best_c;
            }
        }
        let new_score = best[0][m - 1].0;
        if new_score.min_sin <= 0.0 {
            continue;
        }
        if other_tag != VOID_TAG && !accepts_flip_improvement(old_score, new_score) {
            continue;
        }

        let mut new_tets = Vec::with_capacity(2 * (m - 2));
        let mut stack = vec![(0usize, m - 1)];
        let mut build_ok = true;
        while let Some((i, j)) = stack.pop() {
            if j - i < 2 {
                continue;
            }
            let k = best[i][j].1;
            let Some((tu, tv, _)) = eval_fan_tri(i, k, j) else {
                build_ok = false;
                break;
            };
            new_tets.push(tu);
            new_tets.push(tv);
            stack.push((i, k));
            stack.push((k, j));
        }
        if !build_ok || new_tets.is_empty() {
            continue;
        }

        let prev_len = dt.tets.len();
        if !dt.replace_submesh(&star, &new_tets) {
            continue;
        }
        tet_tag.resize(dt.tets.len(), other_tag);
        for slot in &mut tet_tag[prev_len..] {
            *slot = other_tag;
        }

        // Update PLC facet & lock structures identically to reflect diagonal swap (u, v) -> (p, q).
        plc_face_map.remove(&fk1);
        plc_face_map.remove(&fk2);
        blocked_faces.remove(&fk1);
        blocked_faces.remove(&fk2);
        blocked_edges.remove(&ek);
        if let Some(list) = edge_plc_faces.get_mut(&ek) {
            list.retain(|x| *x != fk1 && *x != fk2);
        }
        for e_old in [
            sorted_edge(u, p),
            sorted_edge(p, v),
            sorted_edge(v, q),
            sorted_edge(q, u),
        ] {
            if let Some(list) = edge_plc_faces.get_mut(&e_old) {
                list.retain(|x| *x != fk1 && *x != fk2);
            }
        }

        let mut new_tri1 = PlcTri3 {
            v: [p, q, u],
            ..tri1
        };
        if dot3(
            cross3(
                sub3(
                    dt.pts[new_tri1.v[1] as usize],
                    dt.pts[new_tri1.v[0] as usize],
                ),
                sub3(
                    dt.pts[new_tri1.v[2] as usize],
                    dt.pts[new_tri1.v[0] as usize],
                ),
            ),
            n1,
        ) < 0.0
        {
            new_tri1.v.swap(1, 2);
        }
        let mut new_tri2 = PlcTri3 {
            v: [p, q, v],
            ..tri1
        };
        if dot3(
            cross3(
                sub3(
                    dt.pts[new_tri2.v[1] as usize],
                    dt.pts[new_tri2.v[0] as usize],
                ),
                sub3(
                    dt.pts[new_tri2.v[2] as usize],
                    dt.pts[new_tri2.v[0] as usize],
                ),
            ),
            n1,
        ) < 0.0
        {
            new_tri2.v.swap(1, 2);
        }
        for (nfk, ntri) in [(nfk1, new_tri1), (nfk2, new_tri2)] {
            plc_face_map.insert(nfk, ntri);
            blocked_faces.insert(nfk);
            for ne in [
                sorted_edge(ntri.v[0], ntri.v[1]),
                sorted_edge(ntri.v[1], ntri.v[2]),
                sorted_edge(ntri.v[2], ntri.v[0]),
            ] {
                blocked_edges.insert(ne);
                edge_plc_faces.entry(ne).or_default().push(nfk);
            }
        }
        return Some(path);
    }
    None
}

/// Computes the steepest ascent direction for `min_i (g_i . d)` via Gilbert's minimum-norm point
/// in the convex hull of active gradients `grads`.
fn minimax_ascent_direction(grads: &[[f64; 3]]) -> Option<[f64; 3]> {
    if grads.is_empty() {
        return None;
    }
    let mut p = grads[0];
    for _ in 0..24 {
        let p2 = dot3(p, p);
        if !(p2 > 1e-28 && p2.is_finite()) {
            return None;
        }
        let mut best_k = 0usize;
        let mut min_dot = f64::INFINITY;
        for (k, &gk) in grads.iter().enumerate() {
            let d = dot3(p, gk);
            if d < min_dot {
                min_dot = d;
                best_k = k;
            }
        }
        if p2 - min_dot <= 1e-12 * p2 {
            break;
        }
        let gk = grads[best_k];
        let v = sub3(gk, p);
        let vv = dot3(v, v);
        if vv <= 1e-30 {
            break;
        }
        let t = (-dot3(p, v) / vv).clamp(0.0, 1.0);
        p = [p[0] + t * v[0], p[1] + t * v[1], p[2] + t * v[2]];
    }
    let norm = dot3(p, p).sqrt();
    if !(norm > 1e-14 && norm.is_finite()) {
        return None;
    }
    Some([p[0] / norm, p[1] / norm, p[2] / norm])
}

/// Evaluates strict positivity and `(min_ang, min_sin, min_q)` over all tets in `inc`, using
/// `p_move` in place of `dt.pts[v_move]` (zero mutation of `dt`).
fn star_quality_override(
    dt: &Delaunay3,
    inc: &[u32],
    v_move: u32,
    p_move: [f64; 3],
    exact_orient: bool,
) -> Option<(f64, f64, f64)> {
    let mut min_ang = f64::INFINITY;
    let mut min_sin = f64::INFINITY;
    let mut min_q = f64::INFINITY;
    for &ti in inc {
        let tv = dt.tets[ti as usize].v;
        let p = std::array::from_fn(|k| {
            if tv[k] == v_move {
                p_move
            } else {
                dt.pts[tv[k] as usize]
            }
        });
        if exact_orient {
            if tet_orient(p[0], p[1], p[2], p[3]) <= 0.0
                || tet_det6_f64(p[0], p[1], p[2], p[3]) <= 0.0
            {
                return None;
            }
        } else if !tet_positive_fast_pts(p) {
            return None;
        }
        // Compute face normals once, find worst angle & worst sine without 6 atan2 calls per tet.
        let e01 = sub3(p[1], p[0]);
        let e02 = sub3(p[2], p[0]);
        let e03 = sub3(p[3], p[0]);
        let e12 = sub3(p[2], p[1]);
        let e13 = sub3(p[3], p[1]);
        let n = [
            cross3(e12, e13),
            cross3(e03, e02),
            cross3(e01, e03),
            cross3(e02, e01),
        ];
        let mut un = [[0.0f64; 3]; 4];
        for k in 0..4 {
            let l2 = dot3(n[k], n[k]);
            if !(l2 > 1e-300 && l2.is_finite()) {
                return None;
            }
            let inv = 1.0 / l2.sqrt();
            un[k] = [n[k][0] * inv, n[k][1] * inv, n[k][2] * inv];
        }
        let mut max_cs = -2.0f64;
        let mut worst_ang_pair = (0usize, 1usize);
        let mut max_abs_cs = -1.0f64;
        let mut worst_sin_pair = (0usize, 1usize);
        for f1 in 0..4 {
            for f2 in (f1 + 1)..4 {
                let cs = -dot3(un[f1], un[f2]);
                if cs > max_cs {
                    max_cs = cs;
                    worst_ang_pair = (f1, f2);
                }
                let ac = cs.abs();
                if ac > max_abs_cs {
                    max_abs_cs = ac;
                    worst_sin_pair = (f1, f2);
                }
            }
        }
        let c_a = cross3(un[worst_ang_pair.0], un[worst_ang_pair.1]);
        let s_a = dot3(c_a, c_a).sqrt();
        let cs_a = -dot3(un[worst_ang_pair.0], un[worst_ang_pair.1]);
        let ang = s_a.atan2(cs_a);
        let c_s = cross3(un[worst_sin_pair.0], un[worst_sin_pair.1]);
        let s = dot3(c_s, c_s).sqrt();
        let q = tet_mean_ratio_pts(p);
        if !(ang.is_finite() && s.is_finite() && q > 0.0 && q.is_finite()) {
            return None;
        }
        min_ang = min_ang.min(ang);
        min_sin = min_sin.min(s);
        min_q = min_q.min(q);
    }
    Some((min_ang, min_sin, min_q))
}

/// Pure read-only nonsmooth min-dihedral smoothing evaluation for unlocked interior vertex `v`.
/// Returns `Some(new_pos)` if an improved positive-volume position is found, else `None`.
fn compute_smooth_interior_vertex_min_dihedral(
    dt: &Delaunay3,
    tet_tag: &[u32],
    v: u32,
) -> Option<[f64; 3]> {
    let inc = &dt.vert_tets[v as usize];
    if inc.is_empty() {
        return None;
    }
    let mut reg_opt: Option<u32> = None;
    let mut l_min = f64::INFINITY;
    let mut nb_verts: Vec<u32> = Vec::new();
    let p_orig = dt.pts[v as usize];
    for &ti in inc {
        let ts = dt.tets[ti as usize];
        if !ts.alive || ts.v.iter().any(|&x| Delaunay3::is_super(x)) {
            return None;
        }
        let tag = tet_tag[ti as usize];
        if tag == VOID_TAG || tag == UNSET_TAG {
            return None;
        }
        if let Some(r0) = reg_opt {
            if r0 != tag {
                return None;
            }
        } else {
            reg_opt = Some(tag);
        }
        for &w in &ts.v {
            if w != v {
                l_min = l_min.min(dist3(p_orig, dt.pts[w as usize]));
                if !nb_verts.contains(&w) {
                    nb_verts.push(w);
                }
            }
        }
    }
    if !(l_min > 0.0 && l_min.is_finite()) || nb_verts.is_empty() {
        return None;
    }
    let (old_min_ang, old_min_sin, old_min_q) = star_quality_override(dt, inc, v, p_orig, false)?;
    if old_min_sin >= 0.28 && old_min_q >= 0.18 {
        return None;
    }
    let min_gain = if old_min_ang < 0.05 {
        1e-6
    } else if old_min_ang < 0.18 {
        2e-4
    } else {
        1e-3
    };

    let mut moved = false;
    let mut best_ang = old_min_ang;
    let mut best_sin = old_min_sin;
    let mut best_q = old_min_q;
    let mut best_pos = p_orig;

    for _step in 0..2 {
        let mut active: Vec<(f64, [f64; 3])> = Vec::with_capacity(inc.len() * 6);
        let mut worst_folded = f64::INFINITY;
        for &ti in inc {
            let tv = dt.tets[ti as usize].v;
            let Some(pos) = tv.iter().position(|&x| x == v) else {
                continue;
            };
            let mut ov = match pos {
                0 => [tv[0], tv[1], tv[2], tv[3]],
                1 => [tv[1], tv[0], tv[3], tv[2]],
                2 => [tv[2], tv[0], tv[1], tv[3]],
                _ => [tv[3], tv[0], tv[2], tv[1]],
            };
            let pt_of = |vid: u32| {
                if vid == v {
                    best_pos
                } else {
                    dt.pts[vid as usize]
                }
            };
            let mut p4 = [pt_of(ov[0]), pt_of(ov[1]), pt_of(ov[2]), pt_of(ov[3])];
            if tet_det6_f64(p4[0], p4[1], p4[2], p4[3]) <= 0.0 {
                ov.swap(1, 2);
                p4.swap(1, 2);
            }
            let Some(ang_grads) = tet_folded_dihedrals_with_grad_v0(p4) else {
                continue;
            };
            for (ang, grad) in ang_grads {
                worst_folded = worst_folded.min(ang);
                if dot3(grad, grad) > 1e-24 {
                    active.push((ang, grad));
                }
            }
        }
        if active.is_empty() {
            break;
        }
        active.sort_by(|a, b| a.0.total_cmp(&b.0));
        let band = worst_folded + (0.04_f64).min(0.5 * worst_folded + 1e-3);
        let grads: Vec<[f64; 3]> = active
            .iter()
            .filter(|&&(a, _)| a <= band)
            .take(16)
            .map(|&(_, g)| g)
            .collect();
        let Some(dir) = minimax_ascent_direction(&grads) else {
            break;
        };

        let cur = best_pos;
        let mut step_accepted = false;
        let max_disp = 0.5 * l_min;
        for frac in [0.5_f64, 0.25, 0.125, 0.0625, 0.03125, 0.015625, 0.005] {
            let h = max_disp * frac;
            let p_try = [
                cur[0] + h * dir[0],
                cur[1] + h * dir[1],
                cur[2] + h * dir[2],
            ];
            if let Some((cand_ang, cand_sin, cand_q)) =
                star_quality_override(dt, inc, v, p_try, false)
            {
                let q_safe = if best_q < 0.02 {
                    cand_q >= best_q * 0.995
                } else {
                    cand_q >= 0.01
                };
                if cand_ang > best_ang + min_gain && cand_sin >= best_sin - 1e-12 && q_safe {
                    best_ang = cand_ang;
                    best_sin = cand_sin;
                    best_q = cand_q;
                    best_pos = p_try;
                    step_accepted = true;
                    moved = true;
                    break;
                }
            }
        }
        if !step_accepted {
            break;
        }
    }

    if best_q < 0.15 {
        let inv_nb = 1.0 / (nb_verts.len() as f64);
        let mut p_avg = [0.0f64; 3];
        for &w in &nb_verts {
            let pw = dt.pts[w as usize];
            p_avg[0] += pw[0] * inv_nb;
            p_avg[1] += pw[1] * inv_nb;
            p_avg[2] += pw[2] * inv_nb;
        }
        let base_pos = best_pos;
        for alpha in [0.5_f64, 0.25, 0.125, 0.0625] {
            let p_try = [
                (1.0 - alpha) * base_pos[0] + alpha * p_avg[0],
                (1.0 - alpha) * base_pos[1] + alpha * p_avg[1],
                (1.0 - alpha) * base_pos[2] + alpha * p_avg[2],
            ];
            if let Some((cand_ang, cand_sin, cand_q)) =
                star_quality_override(dt, inc, v, p_try, false)
            {
                let dih_gain = cand_ang > best_ang + min_gain
                    && cand_sin >= best_sin - 1e-12
                    && (best_q >= 0.02 || cand_q >= best_q * 0.995)
                    && (best_q < 0.01 || cand_q >= 0.01);
                let q_gain = best_q < 0.05
                    && cand_q > best_q * 1.01
                    && cand_ang >= best_ang * 0.98
                    && cand_sin >= best_sin * 0.98;
                if dih_gain || q_gain {
                    best_pos = p_try;
                    moved = true;
                    break;
                }
            }
        }
    }

    if moved {
        if let Some((chk_ang, chk_sin, chk_q)) = star_quality_override(dt, inc, v, best_pos, true) {
            let dih_ok = chk_ang > old_min_ang
                && chk_sin >= old_min_sin - 1e-12
                && (old_min_q >= 0.02 || chk_q >= old_min_q * 0.995)
                && (old_min_q < 0.01 || chk_q >= 0.01);
            let q_ok = old_min_q < 0.05
                && chk_q > old_min_q * 1.01
                && chk_ang >= old_min_ang * 0.98
                && chk_sin >= old_min_sin * 0.98;
            if dih_ok || q_ok {
                return Some(best_pos);
            }
        }
    }
    None
}

/// Nonsmooth min-dihedral smoothing for a single unlocked interior vertex `v`.
/// Strictly rejects any move reducing `min_ang` or producing non-positive volume.
fn smooth_interior_vertex_min_dihedral(dt: &mut Delaunay3, tet_tag: &[u32], v: u32) -> bool {
    if let Some(best_pos) = compute_smooth_interior_vertex_min_dihedral(dt, tet_tag, v) {
        dt.pts[v as usize] = best_pos;
        true
    } else {
        false
    }
}

/// Safe midpoint split on a strictly interior edge `[a, b]` of a severe sliver followed by
/// immediate nonsmooth dihedral smoothing of the inserted vertex.
fn try_split_interior_sliver_edge(
    dt: &mut Delaunay3,
    tet_tag: &mut Vec<u32>,
    ti: usize,
    reg: u32,
    blocked_edges: &BTreeSet<[u32; 2]>,
    blocked_faces: &BTreeSet<[u32; 3]>,
    min_len: f64,
) -> Option<Vec<u32>> {
    let t = dt.tets[ti];
    for &(ei, ej) in &TET_EDGES {
        let a = t.v[ei];
        let b = t.v[ej];
        if blocked_edges.contains(&sorted_edge(a, b)) {
            continue;
        }
        if dist3(dt.pts[a as usize], dt.pts[b as usize]) <= min_len {
            continue;
        }
        let Some(star) = dt.edge_star(a, b, ti as u32) else {
            continue;
        };
        let star_ok = star.iter().all(|&si| {
            let ts = dt.tets[si as usize];
            ts.alive && tet_tag[si as usize] == reg && !ts.v.iter().any(|&v| Delaunay3::is_super(v))
        });
        if !star_ok {
            continue;
        }
        let mut old_min = DihedralScore {
            min_sin: f64::INFINITY,
            min_ang: f64::INFINITY,
            min_q: f64::INFINITY,
        };
        let mut all_valid = true;
        let mut ring_verts = Vec::with_capacity(star.len() + 2);
        ring_verts.push(a);
        ring_verts.push(b);
        for &si in &star {
            let Some(sc) = tet_score(&dt.pts, dt.tets[si as usize].v) else {
                all_valid = false;
                break;
            };
            old_min = old_min.min(sc);
            for &w in &dt.tets[si as usize].v {
                if w != a && w != b {
                    if blocked_faces.contains(&sorted_face(a, b, w)) {
                        all_valid = false;
                        break;
                    }
                    ring_verts.push(w);
                }
            }
            if !all_valid {
                break;
            }
        }
        if !all_valid {
            continue;
        }

        let pa = dt.pts[a as usize];
        let pb = dt.pts[b as usize];
        let mid = [
            0.5 * (pa[0] + pb[0]),
            0.5 * (pa[1] + pb[1]),
            0.5 * (pa[2] + pb[2]),
        ];
        let mv = dt.push_point(mid);
        let mut split_tets: Vec<[u32; 4]> = Vec::with_capacity(star.len() * 2);
        let mut ok = true;
        for &si in &star {
            let ts = dt.tets[si as usize].v;
            let mut t_a = ts;
            let mut t_b = ts;
            let Some(pa_i) = ts.iter().position(|&x| x == a) else {
                ok = false;
                break;
            };
            let Some(pb_i) = ts.iter().position(|&x| x == b) else {
                ok = false;
                break;
            };
            t_a[pb_i] = mv;
            t_b[pa_i] = mv;
            for tv in [t_a, t_b] {
                if tet_orient(
                    dt.pts[tv[0] as usize],
                    dt.pts[tv[1] as usize],
                    dt.pts[tv[2] as usize],
                    dt.pts[tv[3] as usize],
                ) <= 0.0
                    || tet_det6_f64(
                        dt.pts[tv[0] as usize],
                        dt.pts[tv[1] as usize],
                        dt.pts[tv[2] as usize],
                        dt.pts[tv[3] as usize],
                    ) <= 0.0
                {
                    ok = false;
                    break;
                }
                split_tets.push(tv);
            }
            if !ok {
                break;
            }
        }
        if !ok {
            dt.pop_point();
            continue;
        }

        let prev_len = dt.tets.len();
        if !dt.replace_submesh(&star, &split_tets) {
            dt.pop_point();
            continue;
        }
        tet_tag.resize(dt.tets.len(), reg);
        for slot in &mut tet_tag[prev_len..] {
            *slot = reg;
        }
        smooth_interior_vertex_min_dihedral(dt, tet_tag, mv);
        let new_inc = &dt.vert_tets[mv as usize];
        let mut new_min = DihedralScore {
            min_sin: f64::INFINITY,
            min_ang: f64::INFINITY,
            min_q: f64::INFINITY,
        };
        for &ni in new_inc {
            if let Some(sc) = tet_score(&dt.pts, dt.tets[ni as usize].v) {
                new_min = new_min.min(sc);
            }
        }
        if accepts_flip_improvement(old_min, new_min) {
            ring_verts.push(mv);
            return Some(ring_verts);
        }
        let rollback_old = dt.vert_tets[mv as usize].clone();
        let restore: Vec<[u32; 4]> = star.iter().map(|&si| dt.tets[si as usize].v).collect();
        if dt.replace_submesh(&rollback_old, &restore) {
            dt.pop_point();
            tet_tag.resize(dt.tets.len(), reg);
            for slot in &mut tet_tag[(dt.tets.len() - restore.len())..] {
                *slot = reg;
            }
        }
    }
    None
}

/// Last-resort safe conformal midpoint split on an outer, non-sheet, non-interface, non-crease,
/// non-periodic, strictly coplanar PLC boundary chord using O(log |F|) `edge_plc_faces`.
#[allow(clippy::too_many_arguments)]
fn try_safe_coplanar_boundary_sliver_split(
    dt: &mut Delaunay3,
    tet_tag: &mut Vec<u32>,
    ti: usize,
    reg: u32,
    plc_face_map: &mut BTreeMap<[u32; 3], PlcTri3>,
    edge_plc_faces: &mut BTreeMap<[u32; 2], Vec<[u32; 3]>>,
    blocked_faces: &mut BTreeSet<[u32; 3]>,
    blocked_edges: &mut BTreeSet<[u32; 2]>,
    blocked_verts: &mut BTreeSet<u32>,
    crease_edges: &BTreeSet<[u32; 2]>,
    diag: f64,
) -> Option<Vec<u32>> {
    let t = dt.tets[ti];
    for k in 0..4 {
        let f = OUTWARD_FACE[k];
        let fk1 = sorted_face(t.v[f[0]], t.v[f[1]], t.v[f[2]]);
        let Some(&tri1) = plc_face_map.get(&fk1) else {
            continue;
        };
        if tri1.is_sheet || !(tri1.region_pos.is_none() ^ tri1.region_neg.is_none()) {
            continue;
        }
        let nb_ext = t.nb[k];
        if nb_ext != NONE && dt.tets[nb_ext as usize].alive && tet_tag[nb_ext as usize] != VOID_TAG
        {
            continue;
        }

        let n1 = cross3(
            sub3(dt.pts[tri1.v[1] as usize], dt.pts[tri1.v[0] as usize]),
            sub3(dt.pts[tri1.v[2] as usize], dt.pts[tri1.v[0] as usize]),
        );
        let n1_len = dot3(n1, n1).sqrt();
        if !(n1_len > 1e-300 && n1_len.is_finite()) {
            continue;
        }
        let n1_u = [n1[0] / n1_len, n1[1] / n1_len, n1[2] / n1_len];

        for &(i0, i1) in &[(0usize, 1usize), (1, 2), (2, 0)] {
            let ek = sorted_edge(tri1.v[i0], tri1.v[i1]);
            if crease_edges.contains(&ek) {
                continue;
            }
            if dist3(dt.pts[ek[0] as usize], dt.pts[ek[1] as usize]) <= 1e-4 * diag {
                continue;
            }
            let Some(inc_fks) = edge_plc_faces.get(&ek) else {
                continue;
            };
            if inc_fks.len() != 2 {
                continue;
            }
            let fk2 = if inc_fks[0] == fk1 {
                inc_fks[1]
            } else if inc_fks[1] == fk1 {
                inc_fks[0]
            } else {
                continue;
            };
            let Some(&tri2) = plc_face_map.get(&fk2) else {
                continue;
            };
            let same_meta = !tri2.is_sheet
                && tri1.face_id == tri2.face_id
                && tri1.surface_id == tri2.surface_id
                && tri1.region_pos == tri2.region_pos
                && tri1.region_neg == tri2.region_neg;
            if !same_meta {
                continue;
            }
            let n2 = cross3(
                sub3(dt.pts[tri2.v[1] as usize], dt.pts[tri2.v[0] as usize]),
                sub3(dt.pts[tri2.v[2] as usize], dt.pts[tri2.v[0] as usize]),
            );
            let n2_len = dot3(n2, n2).sqrt();
            if !(n2_len > 1e-300 && n2_len.is_finite()) {
                continue;
            }
            let n2_u = [n2[0] / n2_len, n2[1] / n2_len, n2[2] / n2_len];
            if dot3(n1_u, n2_u) < 1.0 - 1e-10 {
                continue;
            }

            let Some(star) = dt.edge_star(ek[0], ek[1], ti as u32) else {
                continue;
            };
            let mut old_int_score = DihedralScore {
                min_sin: f64::INFINITY,
                min_ang: f64::INFINITY,
                min_q: f64::INFINITY,
            };
            let mut star_tags_ok = true;
            let mut star_old_tags = Vec::with_capacity(star.len());
            for &si in &star {
                let ts = dt.tets[si as usize];
                let st = tet_tag[si as usize];
                if !ts.alive || (st != reg && st != VOID_TAG) {
                    star_tags_ok = false;
                    break;
                }
                star_old_tags.push(st);
                if st == reg {
                    if ts.v.iter().any(|&v| Delaunay3::is_super(v)) {
                        star_tags_ok = false;
                        break;
                    }
                    let Some(sc) = tet_score(&dt.pts, ts.v) else {
                        star_tags_ok = false;
                        break;
                    };
                    old_int_score = old_int_score.min(sc);
                }
            }
            if !star_tags_ok {
                continue;
            }

            let pa = dt.pts[ek[0] as usize];
            let pb = dt.pts[ek[1] as usize];
            let mid = [
                0.5 * (pa[0] + pb[0]),
                0.5 * (pa[1] + pb[1]),
                0.5 * (pa[2] + pb[2]),
            ];
            let mv = dt.push_point(mid);
            let (Some(subs1), Some(subs2)) = (
                split_tri_along_edge(tri1, ek[0], ek[1], mv),
                split_tri_along_edge(tri2, ek[0], ek[1], mv),
            ) else {
                dt.pop_point();
                continue;
            };
            let tri_min_sin = |v: [u32; 3]| -> f64 {
                let p0 = dt.pts[v[0] as usize];
                let p1 = dt.pts[v[1] as usize];
                let p2 = dt.pts[v[2] as usize];
                let e0 = sub3(p1, p0);
                let e1 = sub3(p2, p1);
                let e2 = sub3(p0, p2);
                let area2 = {
                    let c = cross3(e0, sub3(p2, p0));
                    dot3(c, c).sqrt()
                };
                let l01 = (dot3(e0, e0) * dot3(e1, e1)).sqrt();
                let l12 = (dot3(e1, e1) * dot3(e2, e2)).sqrt();
                let l20 = (dot3(e2, e2) * dot3(e0, e0)).sqrt();
                let denom = l01.max(l12).max(l20);
                if denom <= 1e-300 {
                    0.0
                } else {
                    area2 / denom
                }
            };
            let old_tri_sin = tri_min_sin(tri1.v).min(tri_min_sin(tri2.v));
            let new_tri_sin = [subs1[0], subs1[1], subs2[0], subs2[1]]
                .iter()
                .map(|sub| tri_min_sin(sub.v))
                .fold(f64::INFINITY, f64::min);
            if new_tri_sin < 0.035 && new_tri_sin < 0.85 * old_tri_sin {
                dt.pop_point();
                continue;
            }

            let mut new_tets: Vec<[u32; 4]> = Vec::with_capacity(star.len() * 2);
            let mut new_tags: Vec<u32> = Vec::with_capacity(star.len() * 2);
            let mut new_int_score = DihedralScore {
                min_sin: f64::INFINITY,
                min_ang: f64::INFINITY,
                min_q: f64::INFINITY,
            };
            let mut all_pos = true;
            let mut touched_verts = vec![mv];
            for (&si, &st) in star.iter().zip(&star_old_tags) {
                let ts = dt.tets[si as usize].v;
                touched_verts.extend(ts.iter().copied());
                let (Some(i_a), Some(i_b)) = (
                    ts.iter().position(|&x| x == ek[0]),
                    ts.iter().position(|&x| x == ek[1]),
                ) else {
                    all_pos = false;
                    break;
                };
                let mut t_a = ts;
                let mut t_b = ts;
                t_a[i_b] = mv;
                t_b[i_a] = mv;
                for tv in [t_a, t_b] {
                    if tet_orient(
                        dt.pts[tv[0] as usize],
                        dt.pts[tv[1] as usize],
                        dt.pts[tv[2] as usize],
                        dt.pts[tv[3] as usize],
                    ) <= 0.0
                        || tet_det6_f64(
                            dt.pts[tv[0] as usize],
                            dt.pts[tv[1] as usize],
                            dt.pts[tv[2] as usize],
                            dt.pts[tv[3] as usize],
                        ) <= 0.0
                    {
                        all_pos = false;
                        break;
                    }
                    if st == reg {
                        let Some(sc) = tet_score(&dt.pts, tv) else {
                            all_pos = false;
                            break;
                        };
                        new_int_score = new_int_score.min(sc);
                    }
                    new_tets.push(tv);
                    new_tags.push(st);
                }
                if !all_pos {
                    break;
                }
            }
            if !all_pos || !accepts_flip_improvement(old_int_score, new_int_score) {
                dt.pop_point();
                continue;
            }

            let prev_len = dt.tets.len();
            if !dt.replace_submesh(&star, &new_tets) {
                dt.pop_point();
                continue;
            }
            tet_tag.resize(dt.tets.len(), VOID_TAG);
            for (slot, &st) in tet_tag[prev_len..].iter_mut().zip(&new_tags) {
                *slot = st;
            }

            plc_face_map.remove(&fk1);
            plc_face_map.remove(&fk2);
            blocked_faces.remove(&fk1);
            blocked_faces.remove(&fk2);
            blocked_edges.remove(&ek);
            blocked_verts.insert(mv);
            for old_tri in [tri1, tri2] {
                let old_fk = sorted_face(old_tri.v[0], old_tri.v[1], old_tri.v[2]);
                for oe in [
                    sorted_edge(old_tri.v[0], old_tri.v[1]),
                    sorted_edge(old_tri.v[1], old_tri.v[2]),
                    sorted_edge(old_tri.v[2], old_tri.v[0]),
                ] {
                    if let Some(list) = edge_plc_faces.get_mut(&oe) {
                        list.retain(|x| *x != old_fk);
                    }
                }
            }
            for sub in [subs1[0], subs1[1], subs2[0], subs2[1]] {
                let sfk = sorted_face(sub.v[0], sub.v[1], sub.v[2]);
                plc_face_map.insert(sfk, sub);
                blocked_faces.insert(sfk);
                for ne in [
                    sorted_edge(sub.v[0], sub.v[1]),
                    sorted_edge(sub.v[1], sub.v[2]),
                    sorted_edge(sub.v[2], sub.v[0]),
                ] {
                    blocked_edges.insert(ne);
                    edge_plc_faces.entry(ne).or_default().push(sfk);
                }
            }
            return Some(touched_verts);
        }
    }
    None
}

/// Runs Klingner–Shewchuk Stage 5b sliver removal on `dt` and `tet_tag`.
#[allow(clippy::too_many_arguments)]
pub(super) fn eliminate_slivers(
    dt: &mut Delaunay3,
    tet_tag: &mut Vec<u32>,
    plc_face_map: &mut BTreeMap<[u32; 3], PlcTri3>,
    shifted_creases: &[PlcCrease3],
    periodic_face_ids: &BTreeSet<u32>,
    n_in: usize,
    opts: &Cdt3dOptions,
    steiner_seg: usize,
    steiner_fac: &mut usize,
    steiner_int: &mut usize,
    diag: f64,
) -> Result<(), String> {
    let mut blocked_faces: BTreeSet<[u32; 3]> = plc_face_map.keys().copied().collect();
    let mut blocked_edges: BTreeSet<[u32; 2]> = BTreeSet::new();
    let mut crease_edges: BTreeSet<[u32; 2]> = BTreeSet::new();
    let mut edge_plc_faces: BTreeMap<[u32; 2], Vec<[u32; 3]>> = BTreeMap::new();
    let has_periodic_creases = shifted_creases.iter().any(|c| c.is_periodic_twin.is_some());
    for cr in shifted_creases {
        let ek = sorted_edge(cr.v[0], cr.v[1]);
        blocked_edges.insert(ek);
        crease_edges.insert(ek);
    }
    let mut blocked_verts: BTreeSet<u32> = (0..((4 + n_in) as u32)).collect();
    for (fk, tri) in plc_face_map.iter() {
        blocked_verts.extend(fk.iter().copied());
        let is_periodic_face = periodic_face_ids.contains(&tri.face_id);
        for ek in [
            sorted_edge(fk[0], fk[1]),
            sorted_edge(fk[1], fk[2]),
            sorted_edge(fk[2], fk[0]),
        ] {
            blocked_edges.insert(ek);
            edge_plc_faces.entry(ek).or_default().push(*fk);
            if is_periodic_face {
                crease_edges.insert(ek);
            }
        }
    }
    for &[a, b] in &blocked_edges {
        blocked_verts.insert(a);
        blocked_verts.insert(b);
    }

    let plc_face_list: Vec<[u32; 3]> = blocked_faces.iter().copied().collect();
    let face_bvh = Bvh3::build(
        plc_face_list
            .iter()
            .map(|&fk| {
                let mut b = Aabb3::from_point(dt.pts[fk[0] as usize]);
                b.grow(dt.pts[fk[1] as usize]);
                b.grow(dt.pts[fk[2] as usize]);
                b
            })
            .collect(),
    );

    let mut stage5b_int_steiner = 0usize;
    let mut stage5b_bnd_steiner = 0usize;
    let min_split_len = 1e-5 * diag;
    let mut dirty_tets = vec![true; dt.tets.len()];
    let mut dirty_verts = vec![true; dt.pts.len()];
    let (lo, inv_span) = world_bounds(&dt.pts);
    let mut mis_ws = MortonMisWorkspace::new();

    for _sliver_pass in 0..8 {
        crate::progress::check()?;
        dirty_tets.resize(dt.tets.len(), true);
        dirty_verts.resize(dt.pts.len(), true);

        let mut scan_tets: Vec<usize> = Vec::new();
        for (ti, t) in dt.tets.iter().enumerate() {
            if !dirty_tets[ti] || !t.alive {
                continue;
            }
            dirty_tets[ti] = false;
            let tag = tet_tag[ti];
            if tag == VOID_TAG || tag == UNSET_TAG || t.v.iter().any(|&v| Delaunay3::is_super(v)) {
                continue;
            }
            scan_tets.push(ti);
        }
        let scored: Vec<Option<(f64, f64, usize)>> = par_map(&scan_tets, 1024, |&ti| {
            let t = dt.tets[ti];
            let ms2 = tet_min_sin2(&dt.pts, t.v).unwrap_or(0.0);
            if ms2 < 0.24 * 0.24 {
                Some((ms2, tet_mean_ratio(&dt.pts, t.v), ti))
            } else {
                let q = tet_mean_ratio(&dt.pts, t.v);
                (q < 0.12).then_some((ms2, q, ti))
            }
        });
        let mut slivers: Vec<(f64, f64, usize)> = scored.into_iter().flatten().collect();

        let any_dirty_vert = ((4 + n_in)..dt.pts.len())
            .any(|v| dirty_verts[v] && !blocked_verts.contains(&(v as u32)));
        if slivers.is_empty() && !any_dirty_vert {
            break;
        }
        slivers.sort_by(|a, b| {
            a.0.total_cmp(&b.0)
                .then_with(|| a.1.total_cmp(&b.1))
                .then_with(|| a.2.cmp(&b.2))
        });

        let mut changed = false;

        // (a0) Coplanar boundary/interface sliver quad diagonal flip (removes flat 1e-14 deg quad slivers).
        if !has_periodic_creases {
            for &(ms2_0, _, ti) in &slivers {
                if ms2_0 >= 0.08 * 0.08 || !dt.tets[ti].alive {
                    continue;
                }
                let reg = tet_tag[ti];
                let t = dt.tets[ti];
                if reg == VOID_TAG
                    || reg == UNSET_TAG
                    || t.v.iter().any(|&v| Delaunay3::is_super(v))
                {
                    continue;
                }
                if let Some(touched) = try_coplanar_boundary_sliver_flip(
                    dt,
                    tet_tag,
                    ti,
                    reg,
                    plc_face_map,
                    &mut edge_plc_faces,
                    &mut blocked_faces,
                    &mut blocked_edges,
                    &crease_edges,
                ) {
                    mark_dirty_around_vertices(dt, &touched, &mut dirty_tets, &mut dirty_verts);
                    changed = true;
                }
            }
        }

        // (a) + (b) Morton-keyed MIS parallel batching for 2-3 flips and Klincsek DP (3-2 .. 7-10),
        // prioritized worst-dihedral-first so severe slivers take precedence on shared vertices.
        struct SliverFlipPlan {
            ti: usize,
            ms2_bits: u64,
            q_bits: u64,
            morton: u64,
            reg: u32,
            old_tets: Vec<u32>,
            new_tets: Vec<[u32; 4]>,
            stencil_verts: Vec<u32>,
        }
        let mut wave_cands: Vec<usize> = slivers
            .iter()
            .filter_map(|&(_, _, ti)| dt.tets[ti].alive.then_some(ti))
            .collect();
        let mut wave_created: Vec<(f64, f64, usize)> = Vec::new();
        for _wave in 0..6 {
            if wave_cands.is_empty() {
                break;
            }
            let evals: Vec<Option<SliverFlipPlan>> = par_map(&wave_cands, 128, |&ti| {
                if !dt.tets[ti].alive {
                    return None;
                }
                let reg = tet_tag[ti];
                let t = dt.tets[ti];
                if reg == VOID_TAG
                    || reg == UNSET_TAG
                    || t.v.iter().any(|&v| Delaunay3::is_super(v))
                {
                    return None;
                }
                let ms2_0 = tet_min_sin2(&dt.pts, t.v).unwrap_or(0.0);
                let q0 = tet_mean_ratio(&dt.pts, t.v);
                if ms2_0 >= 0.24 * 0.24 && q0 >= 0.12 {
                    return None;
                }
                let ms0 = ms2_0.sqrt();
                let old_sc_ti = tet_score(&dt.pts, t.v)?;

                let swap = plan_23_flip(dt, tet_tag, ti, reg, old_sc_ti, &blocked_faces).or_else(
                    || {
                        if ms0 < 0.22 || q0 < 0.10 {
                            plan_klincsek_edge_removal(
                                dt,
                                tet_tag,
                                ti,
                                reg,
                                &blocked_edges,
                                &blocked_faces,
                            )
                        } else {
                            None
                        }
                    },
                )?;
                let cen = [
                    0.25 * (dt.pts[t.v[0] as usize][0]
                        + dt.pts[t.v[1] as usize][0]
                        + dt.pts[t.v[2] as usize][0]
                        + dt.pts[t.v[3] as usize][0]),
                    0.25 * (dt.pts[t.v[0] as usize][1]
                        + dt.pts[t.v[1] as usize][1]
                        + dt.pts[t.v[2] as usize][1]
                        + dt.pts[t.v[3] as usize][1]),
                    0.25 * (dt.pts[t.v[0] as usize][2]
                        + dt.pts[t.v[1] as usize][2]
                        + dt.pts[t.v[2] as usize][2]
                        + dt.pts[t.v[3] as usize][2]),
                ];
                Some(SliverFlipPlan {
                    ti,
                    ms2_bits: ms2_0.max(0.0).to_bits(),
                    q_bits: q0.max(0.0).to_bits(),
                    morton: morton3_63(cen, lo, inv_span),
                    reg,
                    old_tets: swap.0,
                    new_tets: swap.1,
                    stencil_verts: swap.2,
                })
            });

            let mut plans: Vec<SliverFlipPlan> = evals.into_iter().flatten().collect();
            if plans.is_empty() {
                break;
            }
            par_sort_by_unique_key(&mut plans, 512, |p| (p.ms2_bits, p.q_bits, p.morton, p.ti));
            let ordered: Vec<usize> = (0..plans.len()).collect();
            let (sel_idx, def_idx) =
                mis_ws.extract_independent_ordered(&ordered, dt.pts.len(), |i| {
                    &plans[i].stencil_verts
                });
            if sel_idx.is_empty() {
                break;
            }

            let items: Vec<(&[u32], &[[u32; 4]])> = sel_idx
                .iter()
                .map(|&i| (plans[i].old_tets.as_slice(), plans[i].new_tets.as_slice()))
                .collect();
            let ranges = dt.replace_submeshes_batch(&items);
            tet_tag.resize(dt.tets.len(), UNSET_TAG);
            let mut next_cands: Vec<usize> = Vec::with_capacity(def_idx.len() + sel_idx.len() * 4);
            for (&i, range_opt) in sel_idx.iter().zip(ranges) {
                if let Some((first_t, count)) = range_opt {
                    let s = first_t as usize;
                    tet_tag[s..s + count].fill(plans[i].reg);
                    for off in 0..count {
                        let new_ti = s + off;
                        let ms2 = tet_min_sin2(&dt.pts, dt.tets[new_ti].v).unwrap_or(0.0);
                        let q = tet_mean_ratio(&dt.pts, dt.tets[new_ti].v);
                        if ms2 < 0.24 * 0.24 || q < 0.12 {
                            next_cands.push(new_ti);
                            wave_created.push((ms2, q, new_ti));
                        }
                    }
                    mark_dirty_around_vertices(
                        dt,
                        &plans[i].stencil_verts,
                        &mut dirty_tets,
                        &mut dirty_verts,
                    );
                    changed = true;
                }
            }
            for i in def_idx {
                let ti = plans[i].ti;
                if dt.tets[ti].alive {
                    next_cands.push(ti);
                }
            }
            next_cands.sort_unstable();
            next_cands.dedup();
            wave_cands = next_cands;
        }

        if !wave_created.is_empty() {
            slivers.retain(|&(_, _, ti)| dt.tets[ti].alive);
            slivers.extend(
                wave_created
                    .into_iter()
                    .filter(|&(_, _, ti)| dt.tets[ti].alive),
            );
            slivers.sort_by(|a, b| {
                a.0.total_cmp(&b.0)
                    .then_with(|| a.1.total_cmp(&b.1))
                    .then_with(|| a.2.cmp(&b.2))
            });
            slivers.dedup_by_key(|item| item.2);
        }

        // (c) Severe-sliver Steiner breakup & (d) safe coplanar boundary chord split on surviving severe slivers.
        let mut c_or_d_mutated = false;
        for &(_, _, ti) in &slivers {
            if !dt.tets[ti].alive {
                continue;
            }
            let reg = tet_tag[ti];
            let t = dt.tets[ti];
            if reg == VOID_TAG || reg == UNSET_TAG || t.v.iter().any(|&v| Delaunay3::is_super(v)) {
                continue;
            }
            let ms2_0 = tet_min_sin2(&dt.pts, t.v).unwrap_or(0.0);
            let q0 = tet_mean_ratio(&dt.pts, t.v);
            if ms2_0 >= 0.24 * 0.24 && q0 >= 0.12 {
                continue;
            }
            let ms0 = ms2_0.sqrt();
            let Some(old_sc_ti) = tet_score(&dt.pts, t.v) else {
                continue;
            };
            if c_or_d_mutated {
                if !has_periodic_creases && ms0 < 0.08 {
                    if let Some(touched) = try_coplanar_boundary_sliver_flip(
                        dt,
                        tet_tag,
                        ti,
                        reg,
                        plc_face_map,
                        &mut edge_plc_faces,
                        &mut blocked_faces,
                        &mut blocked_edges,
                        &crease_edges,
                    ) {
                        mark_dirty_around_vertices(dt, &touched, &mut dirty_tets, &mut dirty_verts);
                        changed = true;
                        continue;
                    }
                }
                if let Some((old_tets, new_tets, touched)) =
                    plan_23_flip(dt, tet_tag, ti, reg, old_sc_ti, &blocked_faces).or_else(|| {
                        if ms0 < 0.22 || q0 < 0.10 {
                            plan_klincsek_edge_removal(
                                dt,
                                tet_tag,
                                ti,
                                reg,
                                &blocked_edges,
                                &blocked_faces,
                            )
                        } else {
                            None
                        }
                    })
                {
                    let prev_len = dt.tets.len();
                    if dt.replace_submesh(&old_tets, &new_tets) {
                        tet_tag.resize(dt.tets.len(), reg);
                        for slot in &mut tet_tag[prev_len..] {
                            *slot = reg;
                        }
                        mark_dirty_around_vertices(dt, &touched, &mut dirty_tets, &mut dirty_verts);
                        changed = true;
                        continue;
                    }
                }
            }

            // (c) Severe-sliver Steiner breakup (neighbor push, circumcenter, or interior edge split).
            let int_cap = 256usize;
            let min_q_nb = 0.03f64;
            if (q0 < 0.01 || ms0 < 0.02)
                && stage5b_int_steiner < int_cap
                && *steiner_int < opts.max_refine_points
                && steiner_seg + *steiner_fac + *steiner_int < opts.max_steiner_points
            {
                let mut cand_nbs: Vec<(f64, u32, usize, [u32; 3])> = Vec::with_capacity(4);
                for k in 0..4 {
                    let nb = t.nb[k];
                    if nb == NONE || !dt.tets[nb as usize].alive || tet_tag[nb as usize] != reg {
                        continue;
                    }
                    let t_nb = dt.tets[nb as usize];
                    if t_nb.v.iter().any(|&v| Delaunay3::is_super(v)) {
                        continue;
                    }
                    let f = OUTWARD_FACE[k];
                    let fv = [t.v[f[0]], t.v[f[1]], t.v[f[2]]];
                    if blocked_faces.contains(&sorted_face(fv[0], fv[1], fv[2])) {
                        continue;
                    }
                    let q_nb = tet_mean_ratio(&dt.pts, t_nb.v);
                    if q_nb > min_q_nb {
                        if let Some(kb) = t_nb.nb.iter().position(|&x| x == ti as u32) {
                            cand_nbs.push((q_nb, nb, kb, fv));
                        }
                    }
                }
                cand_nbs.sort_by(|a, b| b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
                let mut broke = false;
                let tp0 = dt.pts[t.v[0] as usize];
                let tp1 = dt.pts[t.v[1] as usize];
                let tp2 = dt.pts[t.v[2] as usize];
                let tp3 = dt.pts[t.v[3] as usize];
                let tp_pos = tet_orient(tp0, tp1, tp2, tp3) > 0.0;
                let mut lmin_ti = f64::INFINITY;
                let mut lmax_ti = 0.0f64;
                for &(ei, ej) in &TET_EDGES {
                    let d = dist3(dt.pts[t.v[ei] as usize], dt.pts[t.v[ej] as usize]);
                    lmin_ti = lmin_ti.min(d);
                    lmax_ti = lmax_ti.max(d);
                }
                let wall_clear = (0.25 * lmin_ti).max(0.06 * lmax_ti);
                'nb_loop: for &(_, nb, kb, fv) in &cand_nbs {
                    let t_nb = dt.tets[nb as usize];
                    let opp_p = dt.pts[t_nb.v[kb] as usize];
                    let f0 = dt.pts[fv[0] as usize];
                    let f1 = dt.pts[fv[1] as usize];
                    let f2 = dt.pts[fv[2] as usize];
                    let fcen = [
                        (f0[0] + f1[0] + f2[0]) / 3.0,
                        (f0[1] + f1[1] + f2[1]) / 3.0,
                        (f0[2] + f1[2] + f2[2]) / 3.0,
                    ];
                    for alpha in [0.25_f64, 0.5_f64, 0.125_f64] {
                        let p_ins = [
                            (1.0 - alpha) * fcen[0] + alpha * opp_p[0],
                            (1.0 - alpha) * fcen[1] + alpha * opp_p[1],
                            (1.0 - alpha) * fcen[2] + alpha * opp_p[2],
                        ];
                        let min_d = t_nb
                            .v
                            .iter()
                            .map(|&v| dist3(p_ins, dt.pts[v as usize]))
                            .fold(f64::INFINITY, f64::min);
                        let near_wall_nb = face_bvh
                            .nearest_point(p_ins, wall_clear, |fid, _| {
                                let fk = plc_face_list[fid as usize];
                                let d = point_triangle_dist(
                                    p_ins,
                                    dt.pts[fk[0] as usize],
                                    dt.pts[fk[1] as usize],
                                    dt.pts[fk[2] as usize],
                                );
                                Some((d, ()))
                            })
                            .is_some_and(|(_, d, _)| d < wall_clear);
                        let in_sphere = if tp_pos {
                            super::predicates::insphere(tp0, tp1, tp2, tp3, p_ins) < 0.0
                        } else {
                            super::predicates::insphere(tp0, tp2, tp1, tp3, p_ins) < 0.0
                        };
                        if min_d > 1e-6 * diag
                            && !near_wall_nb
                            && in_sphere
                            && dt
                                .locate_from(nb, p_ins)
                                .is_some_and(|loc| tet_tag[loc as usize] == reg)
                        {
                            let prev_len = dt.tets.len();
                            let vid = dt.push_point(p_ins);
                            if dt.insert_vertex(vid, Some(&blocked_faces), Some((tet_tag, reg))) {
                                tet_tag.resize(dt.tets.len(), reg);
                                for slot in &mut tet_tag[prev_len..] {
                                    *slot = reg;
                                }
                                smooth_interior_vertex_min_dihedral(dt, tet_tag, vid);
                                *steiner_int += 1;
                                stage5b_int_steiner += 1;
                                mark_dirty_around_vertices(
                                    dt,
                                    &[vid],
                                    &mut dirty_tets,
                                    &mut dirty_verts,
                                );
                                changed = true;
                                c_or_d_mutated = true;
                                broke = true;
                                break 'nb_loop;
                            } else {
                                dt.pop_point();
                            }
                        }
                    }
                }
                if !broke {
                    let p = [
                        dt.pts[t.v[0] as usize],
                        dt.pts[t.v[1] as usize],
                        dt.pts[t.v[2] as usize],
                        dt.pts[t.v[3] as usize],
                    ];
                    let mut lmin = f64::INFINITY;
                    let mut lmax = 0.0f64;
                    for &(i, j) in &TET_EDGES {
                        let d = dist3(p[i], p[j]);
                        lmin = lmin.min(d);
                        lmax = lmax.max(d);
                    }
                    if let Some((cc, _r)) = tet_circumsphere(p[0], p[1], p[2], p[3]) {
                        if lmin > min_split_len {
                            if let Some(loc) = dt.locate_from(ti as u32, cc) {
                                if tet_tag[loc as usize] == reg {
                                    let min_v = dt.tets[loc as usize]
                                        .v
                                        .iter()
                                        .map(|&v| dist3(cc, dt.pts[v as usize]))
                                        .fold(f64::INFINITY, f64::min);
                                    let clearance = (0.30 * lmin).max(0.06 * lmax);
                                    let near_wall = face_bvh
                                        .nearest_point(cc, clearance, |fid, _| {
                                            let fk = plc_face_list[fid as usize];
                                            let d = point_triangle_dist(
                                                cc,
                                                dt.pts[fk[0] as usize],
                                                dt.pts[fk[1] as usize],
                                                dt.pts[fk[2] as usize],
                                            );
                                            Some((d, ()))
                                        })
                                        .is_some_and(|(_, d, _)| d < clearance);
                                    if min_v >= clearance && !near_wall {
                                        dt.last_tet = loc;
                                        let prev_len = dt.tets.len();
                                        let vid = dt.push_point(cc);
                                        if dt.insert_vertex(
                                            vid,
                                            Some(&blocked_faces),
                                            Some((tet_tag, reg)),
                                        ) {
                                            tet_tag.resize(dt.tets.len(), reg);
                                            for slot in &mut tet_tag[prev_len..] {
                                                *slot = reg;
                                            }
                                            smooth_interior_vertex_min_dihedral(dt, tet_tag, vid);
                                            *steiner_int += 1;
                                            stage5b_int_steiner += 1;
                                            mark_dirty_around_vertices(
                                                dt,
                                                &[vid],
                                                &mut dirty_tets,
                                                &mut dirty_verts,
                                            );
                                            changed = true;
                                            c_or_d_mutated = true;
                                            broke = true;
                                        } else {
                                            dt.pop_point();
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                if !broke && (q0 < 0.01 || ms0 < 0.02) {
                    if let Some(touched) = try_split_interior_sliver_edge(
                        dt,
                        tet_tag,
                        ti,
                        reg,
                        &blocked_edges,
                        &blocked_faces,
                        min_split_len,
                    ) {
                        *steiner_int += 1;
                        stage5b_int_steiner += 1;
                        mark_dirty_around_vertices(dt, &touched, &mut dirty_tets, &mut dirty_verts);
                        changed = true;
                        c_or_d_mutated = true;
                        broke = true;
                    }
                }
                if broke {
                    continue;
                }
            }

            // (d) Last-resort safe conformal split on strictly coplanar outer boundary chords.
            if !has_periodic_creases
                && (ms0 < 0.08 || q0 < 0.015)
                && stage5b_bnd_steiner < 32
                && steiner_seg + *steiner_fac + *steiner_int < opts.max_steiner_points
            {
                if let Some(touched) = try_safe_coplanar_boundary_sliver_split(
                    dt,
                    tet_tag,
                    ti,
                    reg,
                    plc_face_map,
                    &mut edge_plc_faces,
                    &mut blocked_faces,
                    &mut blocked_edges,
                    &mut blocked_verts,
                    &crease_edges,
                    diag,
                ) {
                    *steiner_fac += 1;
                    stage5b_bnd_steiner += 1;
                    mark_dirty_around_vertices(dt, &touched, &mut dirty_tets, &mut dirty_verts);
                    changed = true;
                    c_or_d_mutated = true;
                }
            }
        }

        // (e) Morton-keyed MIS vertex-star parallel nonsmooth min-dihedral interior vertex smoothing
        // (all boundary/interface/sheet/crease/corner/periodic vertices locked; no two simultaneously
        // smoothed vertices share a tetrahedron).
        let n_pts = dt.pts.len();
        dirty_verts.resize(n_pts, true);
        let mut smooth_cands: Vec<usize> = Vec::new();
        for v in (4 + n_in)..n_pts {
            if dirty_verts[v] && !blocked_verts.contains(&(v as u32)) && !dt.vert_tets[v].is_empty()
            {
                dirty_verts[v] = false;
                smooth_cands.push(v);
            }
        }
        if !smooth_cands.is_empty() {
            let mut keyed: Vec<(u64, usize)> = par_map(&smooth_cands, 256, |&v| {
                (morton3_63(dt.pts[v], lo, inv_span), v)
            });
            par_sort_by_unique_key(&mut keyed, 512, |&item| item);
            let ordered_verts: Vec<usize> = keyed.into_iter().map(|(_, v)| v).collect();
            let batches =
                mis_ws.partition_independent_batches(&ordered_verts, dt.tets.len(), |v| {
                    &dt.vert_tets[v]
                });
            for batch in batches {
                let updates: Vec<Option<[f64; 3]>> = par_map(&batch, 64, |&v| {
                    compute_smooth_interior_vertex_min_dihedral(dt, tet_tag, v as u32)
                });
                for (&v, upd) in batch.iter().zip(updates) {
                    if let Some(new_pos) = upd {
                        dt.pts[v] = new_pos;
                        mark_dirty_around_vertices(
                            dt,
                            &[v as u32],
                            &mut dirty_tets,
                            &mut dirty_verts,
                        );
                        changed = true;
                    }
                }
            }
        }

        if !changed {
            break;
        }
    }

    Ok(())
}
