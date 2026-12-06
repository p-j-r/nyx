// SPDX-License-Identifier: (AGPL-3.0-only OR LicenseRef-nyx-Commercial) AND BSD-2-Clause
// Copyright (C) 2026 p-j-r
//! Stage 5: Constrained interior Delaunay refinement honoring per-region/global sizing fields
//! and circumradius-to-shortest-edge quality bounds (`Ruppert` / `Hang Si` Steiner insertion).

use super::delaunay::Delaunay3;
use super::predicates::{
    dist3, point_triangle_dist, tet_circumsphere, TET_EDGES, UNSET_TAG, VOID_TAG,
};
use super::{Cdt3dOptions, PlcInput3};
use crate::meshing::bvh3::{Aabb3, Bvh3};
use std::collections::{BTreeSet, BinaryHeap};

#[allow(clippy::too_many_arguments)]
pub(super) fn refine_interior(
    dt: &mut Delaunay3,
    tet_tag: &mut Vec<u32>,
    blocked_faces: &BTreeSet<[u32; 3]>,
    plc: &PlcInput3,
    opts: &Cdt3dOptions,
    steiner_seg: usize,
    steiner_fac: usize,
    diag: f64,
) -> Result<usize, String> {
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

    let mut steiner_int = 0usize;
    let target_h_for = |reg: u32| -> f64 {
        let mut h = opts.max_edge_len.unwrap_or(f64::INFINITY);
        if let Some(&rh) = plc.region_sizes.get(&reg) {
            if rh > 0.0 && rh.is_finite() {
                h = h.min(rh);
            }
        }
        h
    };
    let want_refine = opts.max_edge_len.is_some()
        || !plc.region_sizes.is_empty()
        || !plc.face_sizes.is_empty()
        || opts.max_radius_edge_ratio.is_finite();
    if !want_refine || opts.max_refine_points == 0 {
        return Ok(0);
    }

    let mut min_plc_edge = f64::INFINITY;
    for t in &plc.tris {
        for &(i, j) in &[(0usize, 1usize), (1, 2), (2, 0)] {
            let d = dist3(plc.verts[t.v[i] as usize], plc.verts[t.v[j] as usize]);
            if d > 1e-12 * diag {
                min_plc_edge = min_plc_edge.min(d);
            }
        }
    }
    let min_r_floor = 1e-4 * diag;
    let min_plc_r_floor = if min_plc_edge.is_finite() {
        (1e-4 * diag).max(0.5 * min_plc_edge)
    } else {
        min_r_floor
    };
    let min_l_floor = 1e-12 * diag;

    let eval_tet =
        |dt: &Delaunay3, tet_tag: &[u32], ti: usize| -> Option<(u64, [f64; 3], u32, f64)> {
            let t = dt.tets[ti];
            if !t.alive {
                return None;
            }
            let tag = tet_tag[ti];
            if tag == VOID_TAG || tag == UNSET_TAG || t.v.iter().any(|&v| Delaunay3::is_super(v)) {
                return None;
            }
            let p = [
                dt.pts[t.v[0] as usize],
                dt.pts[t.v[1] as usize],
                dt.pts[t.v[2] as usize],
                dt.pts[t.v[3] as usize],
            ];
            let mut lmin = f64::INFINITY;
            let mut lmax = 0.0f64;
            for &(i, j) in &TET_EDGES {
                let l = dist3(p[i], p[j]);
                lmin = lmin.min(l);
                lmax = lmax.max(l);
            }
            if lmin <= min_l_floor {
                return None;
            }
            let (cc, r) = tet_circumsphere(p[0], p[1], p[2], p[3])?;
            if r <= min_r_floor {
                return None;
            }
            let th = target_h_for(tag);
            let size_violation = if th.is_finite() && lmax > th {
                lmax / th
            } else {
                0.0
            };
            let qual_r_floor = if th.is_finite() {
                (0.45 * th).max(min_plc_r_floor)
            } else {
                min_plc_r_floor
            };
            let ratio = r / lmin;
            let qual_violation = if (!th.is_finite() || lmax > 0.75 * th)
                && r > qual_r_floor
                && ratio > opts.max_radius_edge_ratio
            {
                ratio / opts.max_radius_edge_ratio
            } else {
                0.0
            };
            let score = size_violation.max(qual_violation);
            (score > 1.0 && score.is_finite()).then_some((score.to_bits(), cc, tag, lmin))
        };

    let mut heap: BinaryHeap<(u64, std::cmp::Reverse<usize>)> =
        BinaryHeap::with_capacity(dt.tets.len());
    for ti in 0..dt.tets.len() {
        if let Some((sb, _, _, _)) = eval_tet(dt, tet_tag, ti) {
            heap.push((sb, std::cmp::Reverse(ti)));
        }
    }

    let mut rejected_tets: BTreeSet<usize> = BTreeSet::new();
    while steiner_int < opts.max_refine_points
        && steiner_seg + steiner_fac + steiner_int < opts.max_steiner_points
    {
        if steiner_int.is_multiple_of(64) {
            crate::progress::check()?;
        }
        let Some((_, std::cmp::Reverse(ti))) = heap.pop() else {
            break;
        };
        if rejected_tets.contains(&ti) {
            continue;
        }
        let Some((_, cc, reg, lmin)) = eval_tet(dt, tet_tag, ti) else {
            continue;
        };
        let Some(loc) = dt.locate_from(ti as u32, cc) else {
            rejected_tets.insert(ti);
            continue;
        };
        if tet_tag[loc as usize] != reg {
            rejected_tets.insert(ti);
            continue;
        }
        let min_v_dist = dt.tets[loc as usize]
            .v
            .iter()
            .map(|&v| dist3(cc, dt.pts[v as usize]))
            .fold(f64::INFINITY, f64::min);
        if min_v_dist < 0.35 * lmin {
            rejected_tets.insert(ti);
            continue;
        }
        let clearance = 0.35 * lmin;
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
        if near_wall {
            rejected_tets.insert(ti);
            continue;
        }
        dt.last_tet = loc;
        let prev_len = dt.tets.len();
        let vid = dt.push_point(cc);
        if dt.insert_vertex(vid, Some(blocked_faces), Some((tet_tag, reg))) {
            tet_tag.resize(dt.tets.len(), reg);
            for slot in &mut tet_tag[prev_len..] {
                *slot = reg;
            }
            for new_ti in prev_len..dt.tets.len() {
                if let Some((sb, _, _, _)) = eval_tet(dt, tet_tag, new_ti) {
                    heap.push((sb, std::cmp::Reverse(new_ti)));
                }
            }
            steiner_int += 1;
        } else {
            dt.pop_point();
            rejected_tets.insert(ti);
        }
    }

    Ok(steiner_int)
}
