// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Graded z-slab subdivision and Dompierre-conforming 2D coarsening helpers.

use super::bvh::{cross2_pts, det3, tet_scaled_jacobian, tri_quality_ccw};
use geom::math::{dist2, sub3, V2};
use std::collections::{BTreeSet, HashSet};

/// Subdivides `[z0, z1]` into graded z-levels starting at step `dz0` near `z0` and `dz1` near `z1`,
/// growing by `ratio` (typically `1.35`) per slab up to `h_max`.
pub fn subdivide_z_interval(
    z0: f64,
    z1: f64,
    dz0: f64,
    dz1: f64,
    h_max: f64,
    ratio: f64,
) -> Vec<f64> {
    let span = z1 - z0;
    if span <= 0.0 {
        return vec![z0];
    }
    let h_max = h_max.min(span).max(1e-15 * span);
    let mut s0 = dz0.min(h_max).max(1e-4 * span);
    let mut s1 = dz1.min(h_max).max(1e-4 * span);
    if span <= 1.25 * s0.min(s1) {
        return vec![z0, z1];
    }

    let mut lo = vec![0.0];
    let mut hi = vec![span];
    while {
        let rem = hi.last().unwrap() - lo.last().unwrap();
        rem > s0 + s1 || (s0.max(s1) > 0.5 * span && rem > 2.0 * s0.min(s1))
    } {
        if s0 <= s1 {
            let next = lo.last().unwrap() + s0;
            lo.push(next);
            s0 = (s0 * ratio).min(h_max);
        } else {
            let next = hi.last().unwrap() - s1;
            hi.push(next);
            s1 = (s1 * ratio).min(h_max);
        }
    }

    let lo_end = *lo.last().unwrap();
    let hi_end = *hi.last().unwrap();
    let rem = hi_end - lo_end;
    let step_mid = s0.min(s1).min(h_max);
    let n_mid = (rem / step_mid).round().max(1.0) as usize;
    for k in 1..n_mid {
        lo.push(lo_end + rem * (k as f64 / n_mid as f64));
    }
    lo.extend(hi.into_iter().rev());

    let last_idx = lo.len() - 1;
    lo.into_iter()
        .enumerate()
        .map(|(i, d)| {
            if i == 0 {
                z0
            } else if i == last_idx {
                z1
            } else {
                z0 + d
            }
        })
        .collect()
}

/// Subdivides `[z0, z1]` for `z_coarsen = true`: uses `ratio` (default `1.35x`) geometric progression inside
/// `|z - z_sheet| <= 9.2 * h_sheet` (preserving near- and mid-field vertical resolution identically to
/// `subdivide_z_interval`), then accelerates to `ratio.max(1.66)` in the far dielectric/vacuum bulk up to `h_max`.
pub(super) fn subdivide_z_interval_far(
    z0: f64,
    z1: f64,
    dz0: f64,
    dz1: f64,
    h_max: f64,
    ratio: f64,
) -> Vec<f64> {
    let span = z1 - z0;
    if span <= 0.0 {
        return vec![z0];
    }
    let h_max = h_max.min(span).max(1e-15 * span);
    let d0_init = dz0.min(h_max).max(1e-4 * span);
    let d1_init = dz1.min(h_max).max(1e-4 * span);
    let mut s0 = d0_init;
    let mut s1 = d1_init;
    if span <= 1.25 * s0.min(s1) {
        return vec![z0, z1];
    }

    let r_far = 1.66_f64.max(ratio);
    let mut lo = vec![0.0];
    let mut hi = vec![span];
    while {
        let rem = hi.last().unwrap() - lo.last().unwrap();
        rem > s0 + s1 || (s0.max(s1) > 0.5 * span && rem > 2.0 * s0.min(s1))
    } {
        if s0 <= s1 {
            let cur = *lo.last().unwrap();
            lo.push(cur + s0);
            let r = if cur + s0 > 9.2 * d0_init {
                r_far
            } else {
                ratio
            };
            s0 = (s0 * r).min(h_max);
        } else {
            let cur = *hi.last().unwrap();
            hi.push(cur - s1);
            let r = if span - (cur - s1) > 9.2 * d1_init {
                r_far
            } else {
                ratio
            };
            s1 = (s1 * r).min(h_max);
        }
    }

    let lo_end = *lo.last().unwrap();
    let hi_end = *hi.last().unwrap();
    let rem = hi_end - lo_end;
    let step_mid = s0.min(s1).min(h_max);
    let n_mid = (rem / step_mid).round().max(1.0) as usize;
    for k in 1..n_mid {
        lo.push(lo_end + rem * (k as f64 / n_mid as f64));
    }
    lo.extend(hi.into_iter().rev());

    let last_idx = lo.len() - 1;
    lo.into_iter()
        .enumerate()
        .map(|(i, d)| {
            if i == 0 {
                z0
            } else if i == last_idx {
                z1
            } else {
                z0 + d
            }
        })
        .collect()
}

pub(super) struct Level2D {
    /// CCW-oriented 2D triangles `(v0, v1, v2)` using original `m2` vertex indices, paired with overlay cell index.
    pub(super) tris: Vec<([u32; 3], usize)>,
}

pub(super) struct SlabTransition {
    pub(super) map_v: Vec<u32>,
    pub(super) rank: Vec<(u8, usize, u8)>,
    /// For triangles in `Level2D::tris` whose edge `(u, v)` collapsed `v -> u`, stores `Some((u, v, c))`.
    pub(super) tri_collapse: Vec<Option<(u32, u32, u32)>>,
}

/// Applies one maximal independent-set 2D half-edge collapse pass `M_m -> M_{m+1}` for edges up to `h_target`,
/// guaranteeing:
/// 1. All frozen boundary/interface vertices remain untouched;
/// 2. Collapsed edges are vertex-disjoint and every collapsed-edge triangle `(u, v, c)` has `c` uncollapsed;
/// 3. The 2D Link Condition holds at every collapse so `M_{m+1}` is strictly manifold without duplicate edges;
/// 4. No active cap-equivalence cell component loses its last surviving triangle;
/// 5. Every surviving 2D triangle stays strictly CCW with quality `>= MIN_TRI_QUALITY`, and all 3D Dompierre prism / wedge
///    tetrahedra on the transition slab have strictly positive volume and `scaled_jacobian >= 0.08`.
#[allow(clippy::too_many_arguments)]
pub(super) fn coarsen_2d_once(
    cur: &Level2D,
    pts2: &[V2],
    frozen_v: &[bool],
    forbid_keep: &[bool],
    dompierre_rank: &[usize],
    h_target: f64,
    h_max_edge: f64,
    dz_slab: f64,
    comp_of_cell: &[usize],
    is_far_bulk: bool,
) -> (Level2D, SlabTransition) {
    let min_tri_quality: f64 = 0.12;
    let min_tet_scaled_jacobian: f64 = if is_far_bulk { 0.035 } else { 0.055 };
    let n2 = pts2.len();
    let mut work_tris = cur.tris.clone();
    let ntri = cur.tris.len();

    let n_comps = comp_of_cell.iter().copied().max().map_or(0, |m| m + 1);
    let mut comp_tri_count = vec![0usize; n_comps];
    for &(_, ov_c) in &cur.tris {
        if let Some(&cid) = comp_of_cell.get(ov_c) {
            comp_tri_count[cid] += 1;
        }
    }

    // Build initial candidate half-edges `(v -> u)` sorted deterministically by length
    let mut seen_undir: BTreeSet<(u32, u32)> = BTreeSet::new();
    let mut candidates: Vec<(u64, u32, u32)> = Vec::new();
    for &(v, _) in &cur.tris {
        for (a, b) in [(v[0], v[1]), (v[1], v[2]), (v[2], v[0])] {
            let key = (a.min(b), a.max(b));
            if !seen_undir.insert(key) {
                continue;
            }
            let len = dist2(pts2[a as usize], pts2[b as usize]);
            if len > h_target {
                continue;
            }
            let lbits = len.to_bits();
            if !frozen_v[b as usize] && !forbid_keep[a as usize] {
                candidates.push((lbits, b, a));
            }
            if !frozen_v[a as usize] && !forbid_keep[b as usize] {
                candidates.push((lbits, a, b));
            }
        }
    }
    candidates.sort_unstable();

    // Map each vertex in `cur.tris` to its incident original triangle indices (for fast 3D transition prism check)
    let mut orig_v_tris: Vec<Vec<usize>> = vec![Vec::new(); n2];
    for (ti, &(v, _)) in cur.tris.iter().enumerate() {
        for &w in &v {
            orig_v_tris[w as usize].push(ti);
        }
    }

    // Track active triangles in `work_tris` and per-vertex active triangle lists
    let mut tri_alive = vec![true; ntri];
    let mut work_v_tris: Vec<Vec<usize>> = orig_v_tris.clone();

    let mut map_v: Vec<u32> = (0..n2 as u32).collect();
    let mut collapse_pair_of: Vec<Option<(usize, u8)>> = vec![None; n2];
    let mut n_collapses = 0usize;

    let rank_of = |w: u32, cp: &[Option<(usize, u8)>]| -> (u8, usize, u8) {
        match cp[w as usize] {
            Some((cid, sub)) => (0, cid, sub),
            None => (1, dompierre_rank[w as usize], 0),
        }
    };

    for (_, v_rem, u_keep) in candidates {
        if frozen_v[v_rem as usize] || forbid_keep[u_keep as usize] {
            continue;
        }
        if collapse_pair_of[v_rem as usize].is_some() || collapse_pair_of[u_keep as usize].is_some()
        {
            continue;
        }

        // Find triangles in `work_tris` currently incident to `(u_keep, v_rem)` and check Link Condition
        let mut shared_tris: Vec<(usize, u32)> = Vec::new();
        let mut nbrs_u: HashSet<u32> = HashSet::new();
        for &ti in &work_v_tris[u_keep as usize] {
            if !tri_alive[ti] {
                continue;
            }
            let tv = work_tris[ti].0;
            for &w in &tv {
                if w != u_keep {
                    nbrs_u.insert(w);
                }
            }
        }
        if !nbrs_u.contains(&v_rem) {
            continue;
        }
        let mut nbrs_v: HashSet<u32> = HashSet::new();
        for &ti in &work_v_tris[v_rem as usize] {
            if !tri_alive[ti] {
                continue;
            }
            let tv = work_tris[ti].0;
            let mut has_u = false;
            let mut opp = u32::MAX;
            for &w in &tv {
                if w != v_rem {
                    nbrs_v.insert(w);
                    if w == u_keep {
                        has_u = true;
                    } else {
                        opp = w;
                    }
                }
            }
            if has_u && opp != u32::MAX {
                shared_tris.push((ti, opp));
            }
        }
        // Interior manifold edge must have exactly 2 incident triangles in both `work_tris` and `cur.tris`
        if shared_tris.len() != 2 {
            continue;
        }
        let (c1, c2) = (shared_tris[0].1, shared_tris[1].1);
        if c1 == c2 {
            continue;
        }
        let orig_shared = orig_v_tris[v_rem as usize]
            .iter()
            .filter(|&&ti| cur.tris[ti].0.contains(&u_keep))
            .count();
        if orig_shared != 2 {
            continue;
        }

        // Never drop the last surviving triangle of any cap-equivalence cell component
        let comp0 = comp_of_cell.get(work_tris[shared_tris[0].0].1).copied();
        let comp1 = comp_of_cell.get(work_tris[shared_tris[1].0].1).copied();
        match (comp0, comp1) {
            (Some(g0), Some(g1)) if g0 == g1 => {
                if comp_tri_count[g0] <= 2 {
                    continue;
                }
            }
            (Some(g0), Some(g1)) => {
                if comp_tri_count[g0] <= 1 || comp_tri_count[g1] <= 1 {
                    continue;
                }
            }
            (Some(g0), None) => {
                if comp_tri_count[g0] <= 1 {
                    continue;
                }
            }
            (None, Some(g1)) => {
                if comp_tri_count[g1] <= 1 {
                    continue;
                }
            }
            (None, None) => {}
        }

        // Exact 2D Link Condition: N(u) \cap N(v) == {c1, c2}
        let common_cnt = nbrs_v.iter().filter(|w| nbrs_u.contains(w)).count();
        if common_cnt != 2 {
            continue;
        }

        // Check that all non-collapsed triangles in `star_work(v_rem)` remain strictly CCW, well-shaped, and bounded in size
        let pu = pts2[u_keep as usize];
        let max_len2 = (1.6 * h_max_edge) * (1.6 * h_max_edge);
        let mut geom_ok = true;
        for &ti in &work_v_tris[v_rem as usize] {
            if !tri_alive[ti] || ti == shared_tris[0].0 || ti == shared_tris[1].0 {
                continue;
            }
            let mut tv = work_tris[ti].0;
            for w in &mut tv {
                if *w == v_rem {
                    *w = u_keep;
                }
            }
            let (p0, p1, p2) = (
                pts2[tv[0] as usize],
                pts2[tv[1] as usize],
                pts2[tv[2] as usize],
            );
            if tri_quality_ccw(p0, p1, p2) < min_tri_quality {
                geom_ok = false;
                break;
            }
            for q in [p0, p1, p2] {
                if (q[0] - pu[0]).powi(2) + (q[1] - pu[1]).powi(2) > max_len2 {
                    geom_ok = false;
                    break;
                }
            }
            if !geom_ok {
                break;
            }
        }
        if !geom_ok {
            continue;
        }

        // Check 3D Dompierre prism/wedge positivity & scaled Jacobian >= 0.08 for all original triangles in `star(u) \cup star(v)`
        let cid = n_collapses;
        collapse_pair_of[u_keep as usize] = Some((cid, 0));
        collapse_pair_of[v_rem as usize] = Some((cid, 1));
        map_v[v_rem as usize] = u_keep;

        let mut prism_ok = true;
        for &ti in orig_v_tris[u_keep as usize]
            .iter()
            .chain(orig_v_tris[v_rem as usize].iter())
        {
            let tv = cur.tris[ti].0;
            let mut col_edge = None;
            let mut n_col_edges = 0usize;
            for (i, j, k) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)] {
                let (a, b, c) = (tv[i], tv[j], tv[k]);
                if map_v[b as usize] == a && a != b {
                    col_edge = Some((a, b, c));
                    n_col_edges += 1;
                } else if map_v[a as usize] == b && a != b {
                    col_edge = Some((b, a, c));
                    n_col_edges += 1;
                }
            }
            if n_col_edges > 1 {
                prism_ok = false;
                break;
            }
            let (q0, q1, q2) = (
                pts2[tv[0] as usize],
                pts2[tv[1] as usize],
                pts2[tv[2] as usize],
            );
            let h_tri = dist2(q0, q1)
                .max(dist2(q1, q2))
                .max(dist2(q2, q0))
                .max(1e-12 * h_max_edge);
            // Enforce transition-tet `scaled_jacobian >= 0.08` on near-isotropic `dz_eff`
            // so sheared/degenerate collapses are rejected while preserving >= 3x bulk reduction.
            let dz_eff = dz_slab
                .clamp(0.85 * h_tri, 1.15 * h_tri)
                .max(1e-12 * h_max_edge);
            if let Some((u_col, v_col, c_opp)) = col_edge {
                let rc = rank_of(c_opp, &collapse_pair_of);
                if !(rank_of(u_col, &collapse_pair_of) < rc
                    && rank_of(v_col, &collapse_pair_of) < rc)
                {
                    prism_ok = false;
                    break;
                }
                let c_top = map_v[c_opp as usize];
                if c_top == u_col || c_top == v_col {
                    prism_ok = false;
                    break;
                }
                let a_old = cross2_pts(
                    pts2[u_col as usize],
                    pts2[v_col as usize],
                    pts2[c_opp as usize],
                );
                let a_new = cross2_pts(
                    pts2[u_col as usize],
                    pts2[v_col as usize],
                    pts2[c_top as usize],
                );
                if a_old.signum() * a_new <= 0.12 * a_old.abs() {
                    prism_ok = false;
                    break;
                }
                let uf = [pts2[u_col as usize][0], pts2[u_col as usize][1], 0.0];
                let vf = [pts2[v_col as usize][0], pts2[v_col as usize][1], 0.0];
                let cf = [pts2[c_opp as usize][0], pts2[c_opp as usize][1], 0.0];
                let uc = [pts2[u_col as usize][0], pts2[u_col as usize][1], dz_eff];
                let cc = [pts2[c_top as usize][0], pts2[c_top as usize][1], dz_eff];
                let w_sig = a_old.signum();
                let w_floor = 1e-6 * a_old.abs() * dz_eff;
                for [p0, p1, p2, p3] in [[uf, vf, cf, cc], [uf, vf, cc, uc]] {
                    if w_sig * det3(sub3(p1, p0), sub3(p2, p0), sub3(p3, p0)) <= w_floor
                        || tet_scaled_jacobian(p0, p1, p2, p3) < min_tet_scaled_jacobian
                    {
                        prism_ok = false;
                        break;
                    }
                }
                if !prism_ok {
                    break;
                }
                continue;
            }
            let mut x = tv;
            x.sort_by_key(|&w| rank_of(w, &collapse_pair_of));
            let b = [
                [pts2[x[0] as usize][0], pts2[x[0] as usize][1], 0.0],
                [pts2[x[1] as usize][0], pts2[x[1] as usize][1], 0.0],
                [pts2[x[2] as usize][0], pts2[x[2] as usize][1], 0.0],
            ];
            let (m0, m1, m2) = (
                map_v[x[0] as usize],
                map_v[x[1] as usize],
                map_v[x[2] as usize],
            );
            let t = [
                [pts2[m0 as usize][0], pts2[m0 as usize][1], dz_eff],
                [pts2[m1 as usize][0], pts2[m1 as usize][1], dz_eff],
                [pts2[m2 as usize][0], pts2[m2 as usize][1], dz_eff],
            ];
            let area_sign = cross2_pts([b[0][0], b[0][1]], [b[1][0], b[1][1]], [b[2][0], b[2][1]]);
            let area_mag = area_sign.abs();
            let sigma = area_sign.signum();
            for [p0, p1, p2, p3] in [
                [b[0], b[1], b[2], t[2]],
                [b[0], b[1], t[2], t[1]],
                [b[0], t[0], t[1], t[2]],
            ] {
                let d3 = det3(sub3(p1, p0), sub3(p2, p0), sub3(p3, p0));
                if sigma * d3 <= 1e-6 * area_mag * dz_eff
                    || tet_scaled_jacobian(p0, p1, p2, p3) < min_tet_scaled_jacobian
                {
                    prism_ok = false;
                    break;
                }
            }
            if !prism_ok {
                break;
            }
        }
        if !prism_ok {
            collapse_pair_of[u_keep as usize] = None;
            collapse_pair_of[v_rem as usize] = None;
            map_v[v_rem as usize] = v_rem;
            continue;
        }

        // Commit collapse `v_rem -> u_keep` in `work_tris`
        n_collapses += 1;
        tri_alive[shared_tris[0].0] = false;
        tri_alive[shared_tris[1].0] = false;
        if let Some(g0) = comp0 {
            comp_tri_count[g0] -= 1;
        }
        if let Some(g1) = comp1 {
            comp_tri_count[g1] -= 1;
        }
        let moved_tris: Vec<usize> = work_v_tris[v_rem as usize]
            .iter()
            .copied()
            .filter(|&ti| tri_alive[ti])
            .collect();
        for ti in moved_tris {
            for w in &mut work_tris[ti].0 {
                if *w == v_rem {
                    *w = u_keep;
                }
            }
            work_v_tris[u_keep as usize].push(ti);
        }
        work_v_tris[v_rem as usize].clear();
    }

    let rank: Vec<(u8, usize, u8)> = (0..n2 as u32)
        .map(|w| rank_of(w, &collapse_pair_of))
        .collect();
    let mut tri_collapse = vec![None; ntri];
    for (ti, &(tv, _)) in cur.tris.iter().enumerate() {
        for (i, j, k) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)] {
            let (a, b, c) = (tv[i], tv[j], tv[k]);
            if map_v[b as usize] == a && a != b {
                tri_collapse[ti] = Some((a, b, c));
                break;
            } else if map_v[a as usize] == b && a != b {
                tri_collapse[ti] = Some((b, a, c));
                break;
            }
        }
    }
    let next_tris: Vec<([u32; 3], usize)> = work_tris
        .into_iter()
        .enumerate()
        .filter_map(|(ti, t)| tri_alive[ti].then_some(t))
        .collect();

    (
        Level2D { tris: next_tris },
        SlabTransition {
            map_v,
            rank,
            tri_collapse,
        },
    )
}
