// SPDX-License-Identifier: (AGPL-3.0-only OR LicenseRef-nyx-Commercial) AND BSD-2-Clause
// Copyright (C) 2026 p-j-r
//! Stage 5: Constrained interior Delaunay refinement honoring per-region/global sizing fields
//! and circumradius-to-shortest-edge quality bounds (`Ruppert` / `Hang Si` Steiner insertion)
//! with deterministic Morton-keyed MIS parallel cavity evaluation and prefix-sum splicing.

use super::delaunay::{CavityPlan, Delaunay3};
use super::predicates::{
    dist2, dist3, point_triangle_dist, tet_circumsphere, TET_EDGES, UNSET_TAG, VOID_TAG,
};
use super::{Cdt3dOptions, PlcInput3};
use crate::meshing::bvh3::{Aabb3, Bvh3};
use crate::meshing::mis::{
    morton3_63, par_map, par_map_indexed, par_sort_by_unique_key, world_bounds, MortonMisWorkspace,
};
use std::cmp::Reverse;
use std::collections::{BTreeSet, BinaryHeap};

#[inline]
fn box_dist3(p: [f64; 3], lo: [f64; 3], hi: [f64; 3]) -> f64 {
    let dx = (lo[0] - p[0]).max(p[0] - hi[0]).max(0.0);
    let dy = (lo[1] - p[1]).max(p[1] - hi[1]).max(0.0);
    let dz = (lo[2] - p[2]).max(p[2] - hi[2]).max(0.0);
    (dx * dx + dy * dy + dz * dz).sqrt()
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn eval_tet_refine(
    dt: &Delaunay3,
    tet_tag: &[u32],
    ti: usize,
    plc: &PlcInput3,
    opts: &Cdt3dOptions,
    min_r_floor: f64,
    min_plc_r_floor: f64,
    min_l_floor: f64,
) -> Option<(u64, [f64; 3], u32, f64)> {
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
    let mut th = opts.max_edge_len.unwrap_or(f64::INFINITY);
    if let Some(&rh) = plc.region_sizes.get(&tag) {
        if rh > 0.0 && rh.is_finite() {
            th = th.min(rh);
        }
    }
    if !plc.box_sizes.is_empty() {
        let tet_cen = [
            0.25 * (p[0][0] + p[1][0] + p[2][0] + p[3][0]),
            0.25 * (p[0][1] + p[1][1] + p[2][1] + p[3][1]),
            0.25 * (p[0][2] + p[1][2] + p[2][2] + p[3][2]),
        ];
        for (blo, bhi, rf, bh) in &plc.box_sizes {
            if rf.as_ref().is_none_or(|rids| rids.contains(&tag)) && *bh > 0.0 && bh.is_finite() {
                let d = box_dist3(tet_cen, *blo, *bhi);
                th = th.min(*bh + 0.3 * d);
            }
        }
    }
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
}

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
) -> Result<(usize, bool), String> {
    let want_refine = opts.max_edge_len.is_some()
        || !plc.region_sizes.is_empty()
        || !plc.face_sizes.is_empty()
        || !plc.box_sizes.is_empty()
        || opts.max_radius_edge_ratio.is_finite();
    if !want_refine || opts.max_refine_points == 0 {
        return Ok((0, false));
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
    let (lo, inv_span) = world_bounds(&dt.pts);

    let init_scores: Vec<Option<(u64, Reverse<usize>)>> =
        par_map_indexed(dt.tets.len(), 1024, |ti| {
            eval_tet_refine(
                dt,
                tet_tag,
                ti,
                plc,
                opts,
                min_r_floor,
                min_plc_r_floor,
                min_l_floor,
            )
            .map(|(sb, _, _, _)| (sb, Reverse(ti)))
        });
    let mut heap: BinaryHeap<(u64, Reverse<usize>)> =
        BinaryHeap::with_capacity(dt.tets.len().min(65_536));
    for item in init_scores.into_iter().flatten() {
        heap.push(item);
    }

    struct ValidCand {
        ti: usize,
        sb: u64,
        morton: u64,
        cc: [f64; 3],
        reg: u32,
        min_sep: f64,
        plan: CavityPlan,
    }
    enum CandEval {
        Skip,
        Reject(usize),
        Valid(Box<ValidCand>),
    }

    let mut steiner_int = 0usize;
    let mut rejected_tets: BTreeSet<usize> = BTreeSet::new();
    let mut mis_ws = MortonMisWorkspace::new();
    const BATCH_CAP: usize = 512;

    while steiner_int < opts.max_refine_points
        && steiner_seg + steiner_fac + steiner_int < opts.max_steiner_points
    {
        crate::progress::check()?;
        let rem_pts = (opts.max_refine_points - steiner_int)
            .min(opts.max_steiner_points - (steiner_seg + steiner_fac + steiner_int));
        if rem_pts == 0 {
            break;
        }

        let mut batch_raw: Vec<usize> = Vec::with_capacity(BATCH_CAP);
        while batch_raw.len() < BATCH_CAP {
            let Some((_, Reverse(ti))) = heap.pop() else {
                break;
            };
            if rejected_tets.contains(&ti) || !dt.tets[ti].alive {
                continue;
            }
            if batch_raw.last().copied() == Some(ti) {
                continue;
            }
            batch_raw.push(ti);
        }
        if batch_raw.is_empty() {
            break;
        }

        let evals: Vec<CandEval> = par_map(&batch_raw, 128, |&ti| {
            let Some((sb, cc, reg, lmin)) = eval_tet_refine(
                dt,
                tet_tag,
                ti,
                plc,
                opts,
                min_r_floor,
                min_plc_r_floor,
                min_l_floor,
            ) else {
                return CandEval::Skip;
            };
            let Some(loc) = dt.locate_from(ti as u32, cc) else {
                return CandEval::Reject(ti);
            };
            if tet_tag[loc as usize] != reg {
                return CandEval::Reject(ti);
            }
            let min_v_dist = dt.tets[loc as usize]
                .v
                .iter()
                .map(|&v| dist3(cc, dt.pts[v as usize]))
                .fold(f64::INFINITY, f64::min);
            let clearance = 0.35 * lmin;
            if min_v_dist < clearance {
                return CandEval::Reject(ti);
            }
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
                return CandEval::Reject(ti);
            }
            let Some(plan) = dt.compute_cavity_plan(
                cc,
                None,
                Some(loc),
                Some(blocked_faces),
                Some((tet_tag, reg)),
            ) else {
                return CandEval::Reject(ti);
            };
            CandEval::Valid(Box::new(ValidCand {
                ti,
                sb,
                morton: morton3_63(cc, lo, inv_span),
                cc,
                reg,
                min_sep: clearance,
                plan,
            }))
        });

        let mut valids: Vec<ValidCand> = Vec::with_capacity(batch_raw.len());
        for ev in evals {
            match ev {
                CandEval::Skip => {}
                CandEval::Reject(ti) => {
                    rejected_tets.insert(ti);
                }
                CandEval::Valid(v) => valids.push(*v),
            }
        }
        if valids.is_empty() {
            continue;
        }

        par_sort_by_unique_key(&mut valids, 512, |v| (Reverse(v.sb), v.morton, v.ti));
        let ordered: Vec<usize> = (0..valids.len()).collect();
        let mut accepted_pts: Vec<([f64; 3], f64)> = Vec::with_capacity(valids.len().min(rem_pts));
        let (mut sel_idx, def_idx) = mis_ws.extract_independent_with_guard(
            &ordered,
            dt.pts.len(),
            |i| &valids[i].plan.cav_verts,
            |i| {
                if accepted_pts.len() >= rem_pts {
                    return false;
                }
                let v = &valids[i];
                let ok = accepted_pts.iter().all(|&(ap, asep)| {
                    let sep = v.min_sep.max(asep);
                    (v.cc[0] - ap[0]).abs() >= sep
                        || (v.cc[1] - ap[1]).abs() >= sep
                        || (v.cc[2] - ap[2]).abs() >= sep
                        || dist2(v.cc, ap) >= sep * sep
                });
                if ok {
                    accepted_pts.push((v.cc, v.min_sep));
                }
                ok
            },
        );

        sel_idx.truncate(rem_pts);
        sel_idx.sort_unstable_by_key(|&i| (valids[i].morton, valids[i].ti));
        for i in def_idx {
            let v = &valids[i];
            heap.push((v.sb, Reverse(v.ti)));
        }
        if sel_idx.is_empty() {
            continue;
        }

        let mut accepted_plans: Vec<CavityPlan> = Vec::with_capacity(sel_idx.len());
        let mut accepted_regs: Vec<u32> = Vec::with_capacity(sel_idx.len());
        for i in sel_idx {
            accepted_regs.push(valids[i].reg);
            accepted_plans.push(valids[i].plan.clone());
        }

        let prev_len = dt.tets.len();
        let ranges = dt.splice_cavity_plans(&accepted_plans, true);
        tet_tag.resize(dt.tets.len(), UNSET_TAG);
        for (&(first_t, count), &reg) in ranges.iter().zip(&accepted_regs) {
            let s = first_t as usize;
            tet_tag[s..s + count].fill(reg);
        }
        steiner_int += accepted_plans.len();

        let new_n = dt.tets.len() - prev_len;
        let new_scores: Vec<Option<(u64, Reverse<usize>)>> = par_map_indexed(new_n, 512, |off| {
            let new_ti = prev_len + off;
            eval_tet_refine(
                dt,
                tet_tag,
                new_ti,
                plc,
                opts,
                min_r_floor,
                min_plc_r_floor,
                min_l_floor,
            )
            .map(|(sb, _, _, _)| (sb, Reverse(new_ti)))
        });
        for item in new_scores.into_iter().flatten() {
            heap.push(item);
        }
    }

    let mut refine_capped = false;
    if steiner_int >= opts.max_refine_points
        || steiner_seg + steiner_fac + steiner_int >= opts.max_steiner_points
    {
        while let Some((_, Reverse(ti))) = heap.pop() {
            if !rejected_tets.contains(&ti)
                && eval_tet_refine(
                    dt,
                    tet_tag,
                    ti,
                    plc,
                    opts,
                    min_r_floor,
                    min_plc_r_floor,
                    min_l_floor,
                )
                .is_some()
            {
                refine_capped = true;
                break;
            }
        }
    }

    Ok((steiner_int, refine_capped))
}
