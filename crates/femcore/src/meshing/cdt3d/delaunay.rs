// SPDX-License-Identifier: (AGPL-3.0-only OR LicenseRef-nyx-Commercial) AND BSD-2-Clause
// Copyright (C) 2026 p-j-r
//! Incremental 3D Bowyer–Watson Delaunay engine (`Delaunay3`) with half-face neighbor links
//! and incrementally maintained vertex-to-tetrahedron adjacency.

use super::predicates::{
    in_circumsphere_sos, insphere, orient3d, orient_positive_tet, sorted_edge, sorted_face,
    tet_det6_f64, tet_orient, NONE, OUTWARD_FACE,
};
use crate::meshing::mis::{
    morton3_63, par_map, par_map_indexed, par_sort_by_unique_key, prefix_sum_offsets,
    MortonMisWorkspace,
};
use std::collections::{BTreeMap, BTreeSet};

/// Exact match to [`in_circumsphere_sos`] for a candidate point `p` assigned any vertex ID
/// strictly greater than all existing vertex IDs in `pts` (allowing parallel read-only cavity
/// planning before pushing points into `Delaunay3::pts`).
#[inline]
pub(super) fn in_circumsphere_sos_new_point(pts: &[[f64; 3]], tet: [u32; 4], p: [f64; 3]) -> bool {
    let val = insphere(
        pts[tet[0] as usize],
        pts[tet[1] as usize],
        pts[tet[2] as usize],
        pts[tet[3] as usize],
        p,
    );
    if val != 0.0 {
        return val < 0.0;
    }
    let mut arr = tet;
    let mut swaps = 0usize;
    for i in 1..4 {
        let mut j = i;
        while j > 0 && arr[j - 1] > arr[j] {
            arr.swap(j - 1, j);
            swaps += 1;
            j -= 1;
        }
    }
    let perm_sign = if swaps.is_multiple_of(2) { 1.0 } else { -1.0 };
    for drop_k in 0..5 {
        let mut q = [[0.0f64; 3]; 4];
        let mut m = 0usize;
        for idx in 0..5 {
            if idx != drop_k {
                q[m] = if idx < 4 { pts[arr[idx] as usize] } else { p };
                m += 1;
            }
        }
        let o = orient3d(q[0], q[1], q[2], q[3]);
        if o != 0.0 {
            let cof_sign = if drop_k.is_multiple_of(2) { -1.0 } else { 1.0 };
            let perturbed = perm_sign * cof_sign * o;
            return perturbed < 0.0;
        }
    }
    false
}

/// Read-only Bowyer–Watson cavity plan computed on `&Delaunay3` for parallel MIS batching.
#[derive(Clone, Debug)]
pub(super) struct CavityPlan {
    pub vid: Option<u32>,
    pub p: [f64; 3],
    pub in_cav: Vec<u32>,
    pub cav_verts: Vec<u32>,
    pub bfaces: Vec<(u32, u32, u32, u32, usize)>,
    pub had_step_cd: bool,
}

#[derive(Clone, Debug, Default)]
struct SmallSortedSet {
    small: Vec<u32>,
    big: Option<BTreeSet<u32>>,
}

impl SmallSortedSet {
    #[inline]
    fn with_capacity(cap: usize) -> Self {
        Self {
            small: Vec::with_capacity(cap),
            big: None,
        }
    }

    #[inline]
    fn contains(&self, x: u32) -> bool {
        if let Some(b) = &self.big {
            b.contains(&x)
        } else {
            self.small.binary_search(&x).is_ok()
        }
    }

    #[inline]
    fn insert(&mut self, x: u32) -> bool {
        if let Some(b) = &mut self.big {
            return b.insert(x);
        }
        match self.small.binary_search(&x) {
            Ok(_) => false,
            Err(pos) => {
                self.small.insert(pos, x);
                if self.small.len() > 128 {
                    self.big = Some(self.small.drain(..).collect());
                }
                true
            }
        }
    }

    #[inline]
    fn remove(&mut self, x: u32) -> bool {
        if let Some(b) = &mut self.big {
            return b.remove(&x);
        }
        match self.small.binary_search(&x) {
            Ok(pos) => {
                self.small.remove(pos);
                true
            }
            Err(_) => false,
        }
    }

    fn to_vec(&self) -> Vec<u32> {
        if let Some(b) = &self.big {
            b.iter().copied().collect()
        } else {
            self.small.clone()
        }
    }
}

fn build_cavity_tets(
    vid: u32,
    first_new: u32,
    bfaces: &[(u32, u32, u32, u32, usize)],
) -> (Vec<Tet>, Vec<(u32, usize, u32)>) {
    let n = bfaces.len();
    let mut new_tets = Vec::with_capacity(n);
    let mut outer_links = Vec::with_capacity(n);
    let mut internal_faces: Vec<([u32; 3], usize, usize)> = Vec::with_capacity(n * 3);
    for (local_i, &(a, b, c, outer_nb, outer_slot)) in bfaces.iter().enumerate() {
        let new_id = first_new + local_i as u32;
        let nt = Tet {
            v: [a, c, b, vid],
            nb: [NONE, NONE, NONE, outer_nb],
            alive: true,
        };
        if outer_nb != NONE {
            outer_links.push((outer_nb, outer_slot, new_id));
        }
        for k in 0..3 {
            let f = OUTWARD_FACE[k];
            let fk = sorted_face(nt.v[f[0]], nt.v[f[1]], nt.v[f[2]]);
            internal_faces.push((fk, local_i, k));
        }
        new_tets.push(nt);
    }
    internal_faces.sort_unstable();
    let mut idx = 0usize;
    while idx + 1 < internal_faces.len() {
        if internal_faces[idx].0 == internal_faces[idx + 1].0 {
            let (_, i0, k0) = internal_faces[idx];
            let (_, i1, k1) = internal_faces[idx + 1];
            new_tets[i0].nb[k0] = first_new + i1 as u32;
            new_tets[i1].nb[k1] = first_new + i0 as u32;
            idx += 2;
        } else {
            idx += 1;
        }
    }
    (new_tets, outer_links)
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Tet {
    pub v: [u32; 4],
    pub nb: [u32; 4],
    pub alive: bool,
}

#[derive(Clone)]
pub(super) struct Delaunay3 {
    pub pts: Vec<[f64; 3]>,
    pub tets: Vec<Tet>,
    pub vert_tets: Vec<Vec<u32>>,
    pub last_tet: u32,
}

impl Delaunay3 {
    pub(super) fn new(lo: [f64; 3], hi: [f64; 3]) -> Self {
        let cen = [
            0.5 * (lo[0] + hi[0]),
            0.5 * (lo[1] + hi[1]),
            0.5 * (lo[2] + hi[2]),
        ];
        let diag = super::predicates::dist3(lo, hi).max(1e-30);
        let r = 20.0 * diag;
        let s0 = [cen[0] - r, cen[1] - r, cen[2] - r];
        let s1 = [cen[0] + 3.0 * r, cen[1] - r, cen[2] - r];
        let s2 = [cen[0] - r, cen[1] + 3.0 * r, cen[2] - r];
        let s3 = [cen[0] - r, cen[1] - r, cen[2] + 3.0 * r];
        debug_assert!(tet_orient(s0, s1, s2, s3) > 0.0);
        Self {
            pts: vec![s0, s1, s2, s3],
            tets: vec![Tet {
                v: [0, 1, 2, 3],
                nb: [NONE; 4],
                alive: true,
            }],
            vert_tets: vec![vec![0], vec![0], vec![0], vec![0]],
            last_tet: 0,
        }
    }

    #[inline]
    pub(super) fn is_super(v: u32) -> bool {
        v < 4
    }

    #[inline]
    pub(super) fn sync_vert_tets(&mut self) {
        if self.vert_tets.len() < self.pts.len() {
            self.vert_tets.resize_with(self.pts.len(), Vec::new);
        }
    }

    #[inline]
    pub(super) fn push_point(&mut self, p: [f64; 3]) -> u32 {
        let id = self.pts.len() as u32;
        self.pts.push(p);
        self.vert_tets.push(Vec::new());
        id
    }

    #[inline]
    pub(super) fn pop_point(&mut self) {
        self.pts.pop();
        if self.vert_tets.len() > self.pts.len() {
            self.vert_tets.truncate(self.pts.len());
        }
    }

    #[inline]
    fn remove_vert_tet(&mut self, v: u32, tid: u32) {
        if let Some(list) = self.vert_tets.get_mut(v as usize) {
            list.retain(|&x| x != tid);
        }
    }

    #[inline]
    fn add_vert_tet(&mut self, v: u32, tid: u32) {
        self.vert_tets[v as usize].push(tid);
    }

    /// Walking point location returning an alive tet containing `p` (on boundary or strictly inside).
    pub(super) fn locate(&self, p: [f64; 3]) -> Option<u32> {
        self.locate_from(self.last_tet, p)
    }

    /// Walking point location starting from `start` hint.
    pub(super) fn locate_from(&self, start: u32, p: [f64; 3]) -> Option<u32> {
        let mut cur = start;
        if (cur as usize) >= self.tets.len() || !self.tets[cur as usize].alive {
            cur = self.last_tet;
        }
        if (cur as usize) >= self.tets.len() || !self.tets[cur as usize].alive {
            cur = self.tets.iter().position(|t| t.alive)? as u32;
        }
        let max_steps = (self.tets.len() * 2).clamp(64, 4096);
        for step in 0..max_steps {
            let t = &self.tets[cur as usize];
            let mut walked = false;
            for offset in 0..4 {
                let k = (offset + step) & 3;
                let f = OUTWARD_FACE[k];
                if tet_orient(
                    self.pts[t.v[f[0]] as usize],
                    self.pts[t.v[f[1]] as usize],
                    self.pts[t.v[f[2]] as usize],
                    p,
                ) > 0.0
                {
                    let nxt = t.nb[k];
                    if nxt != NONE && self.tets[nxt as usize].alive {
                        cur = nxt;
                        walked = true;
                        break;
                    }
                }
            }
            if !walked {
                return Some(cur);
            }
        }
        for (i, t) in self.tets.iter().enumerate() {
            if !t.alive {
                continue;
            }
            let inside = (0..4).all(|k| {
                let f = OUTWARD_FACE[k];
                tet_orient(
                    self.pts[t.v[f[0]] as usize],
                    self.pts[t.v[f[1]] as usize],
                    self.pts[t.v[f[2]] as usize],
                    p,
                ) <= 0.0
            });
            if inside {
                return Some(i as u32);
            }
        }
        None
    }

    /// Returns an alive tet containing edge `(a, b)` in `O(min(deg(a), deg(b)))`.
    #[inline]
    pub(super) fn find_edge_tet(&self, a: u32, b: u32) -> Option<u32> {
        let la = self.vert_tets.get(a as usize)?;
        let lb = self.vert_tets.get(b as usize)?;
        let (list, other) = if la.len() <= lb.len() {
            (la, b)
        } else {
            (lb, a)
        };
        for &ti in list {
            let t = self.tets[ti as usize];
            if t.alive && t.v.contains(&other) {
                return Some(ti);
            }
        }
        None
    }

    #[inline]
    pub(super) fn has_edge(&self, a: u32, b: u32) -> bool {
        self.find_edge_tet(a, b).is_some()
    }

    /// Collects all alive tetrahedra incident to edge `(a, b)` into `out`.
    pub(super) fn edge_tets_into(&self, a: u32, b: u32, out: &mut Vec<u32>) {
        out.clear();
        let (Some(la), Some(lb)) = (
            self.vert_tets.get(a as usize),
            self.vert_tets.get(b as usize),
        ) else {
            return;
        };
        let (list, other) = if la.len() <= lb.len() {
            (la, b)
        } else {
            (lb, a)
        };
        for &ti in list {
            let t = self.tets[ti as usize];
            if t.alive && t.v.contains(&other) {
                out.push(ti);
            }
        }
    }

    /// Returns the `[tet_a, tet_b]` pair sharing triangle `(a, b, c)` (`tet_b` may be `NONE`).
    pub(super) fn find_face_tets(&self, a: u32, b: u32, c: u32) -> Option<[u32; 2]> {
        let la = self.vert_tets.get(a as usize)?;
        let lb = self.vert_tets.get(b as usize)?;
        let lc = self.vert_tets.get(c as usize)?;
        let list = if la.len() <= lb.len() && la.len() <= lc.len() {
            la
        } else if lb.len() <= lc.len() {
            lb
        } else {
            lc
        };
        for &ti in list {
            let t = self.tets[ti as usize];
            if !t.alive {
                continue;
            }
            let mut opp_k = None;
            let mut match_cnt = 0usize;
            for (k, &v) in t.v.iter().enumerate() {
                if v == a || v == b || v == c {
                    match_cnt += 1;
                } else {
                    opp_k = Some(k);
                }
            }
            if match_cnt == 3 {
                let k = opp_k?;
                return Some([ti, t.nb[k]]);
            }
        }
        None
    }

    #[inline]
    pub(super) fn has_face(&self, a: u32, b: u32, c: u32) -> bool {
        self.find_face_tets(a, b, c).is_some()
    }

    /// Computes a read-only Bowyer–Watson cavity plan for `p` without mutating `self`.
    /// When `existing_vid` is `Some(vid)`, uses `in_circumsphere_sos` with `vid`; when `None`,
    /// uses `in_circumsphere_sos_new_point` (identical for any `vid >= self.pts.len()`).
    pub(super) fn compute_cavity_plan(
        &self,
        p: [f64; 3],
        existing_vid: Option<u32>,
        start_hint: Option<u32>,
        blocked_faces: Option<&BTreeSet<[u32; 3]>>,
        region_filter: Option<(&[u32], u32)>,
    ) -> Option<CavityPlan> {
        let seed = match start_hint {
            Some(h) => self.locate_from(h, p)?,
            None => self.locate(p)?,
        };
        if let Some((tags, reg)) = region_filter {
            if tags.get(seed as usize).copied() != Some(reg) {
                return None;
            }
        }
        for &ev in &self.tets[seed as usize].v {
            if self.pts[ev as usize] == p {
                return None;
            }
        }

        let encloses_blocked = |cand: u32, set: &SmallSortedSet| -> bool {
            if let Some((tags, reg)) = region_filter {
                if tags.get(cand as usize).copied() != Some(reg) {
                    return true;
                }
            }
            let Some(blocked) = blocked_faces else {
                return false;
            };
            let ct = self.tets[cand as usize];
            for ck in 0..4 {
                let cnb = ct.nb[ck];
                if cnb != NONE && set.contains(cnb) {
                    let cf = OUTWARD_FACE[ck];
                    if blocked.contains(&sorted_face(ct.v[cf[0]], ct.v[cf[1]], ct.v[cf[2]])) {
                        return true;
                    }
                }
            }
            false
        };

        // Step A: Coplanar-face / edge seed closure.
        let mut seed_set = SmallSortedSet::with_capacity(8);
        let mut sq: Vec<u32> = Vec::with_capacity(8);
        let mut sq_head = 0usize;
        seed_set.insert(seed);
        sq.push(seed);
        while sq_head < sq.len() {
            let ti = sq[sq_head];
            sq_head += 1;
            let t = self.tets[ti as usize];
            for k in 0..4 {
                let f = OUTWARD_FACE[k];
                if tet_orient(
                    self.pts[t.v[f[0]] as usize],
                    self.pts[t.v[f[1]] as usize],
                    self.pts[t.v[f[2]] as usize],
                    p,
                ) != 0.0
                {
                    continue;
                }
                let nb = t.nb[k];
                if nb == NONE || !self.tets[nb as usize].alive || seed_set.contains(nb) {
                    continue;
                }
                if encloses_blocked(nb, &seed_set) {
                    continue;
                }
                let nt = self.tets[nb as usize];
                let contains_p = (0..4).all(|nk| {
                    let nf = OUTWARD_FACE[nk];
                    tet_orient(
                        self.pts[nt.v[nf[0]] as usize],
                        self.pts[nt.v[nf[1]] as usize],
                        self.pts[nt.v[nf[2]] as usize],
                        p,
                    ) <= 0.0
                });
                if contains_p {
                    for &ev in &nt.v {
                        if self.pts[ev as usize] == p {
                            return None;
                        }
                    }
                    seed_set.insert(nb);
                    sq.push(nb);
                }
            }
        }

        // Step B: BFS collecting alive tets whose circumsphere contains `p` (under SoS).
        let mut in_cav = seed_set.clone();
        let mut queue = sq;
        let mut q_head = 0usize;
        while q_head < queue.len() {
            let ti = queue[q_head];
            q_head += 1;
            let t = self.tets[ti as usize];
            for k in 0..4 {
                let nb = t.nb[k];
                if nb == NONE || !self.tets[nb as usize].alive || in_cav.contains(nb) {
                    continue;
                }
                if encloses_blocked(nb, &in_cav) {
                    continue;
                }
                let in_sphere = match existing_vid {
                    Some(vid) => in_circumsphere_sos(&self.pts, self.tets[nb as usize].v, vid),
                    None => in_circumsphere_sos_new_point(&self.pts, self.tets[nb as usize].v, p),
                };
                if in_sphere {
                    in_cav.insert(nb);
                    queue.push(nb);
                }
            }
        }

        let mut had_step_cd = false;

        // Step C: Enforce strict star-shapedness.
        loop {
            let cur_cav = in_cav.to_vec();
            let mut bad: Vec<u32> = Vec::new();
            for &ti in &cur_cav {
                if seed_set.contains(ti) {
                    continue;
                }
                let t = self.tets[ti as usize];
                let mut violates = false;
                for k in 0..4 {
                    let nb = t.nb[k];
                    if nb == NONE || !in_cav.contains(nb) {
                        let f = OUTWARD_FACE[k];
                        let (pa, pb, pc) = (
                            self.pts[t.v[f[0]] as usize],
                            self.pts[t.v[f[1]] as usize],
                            self.pts[t.v[f[2]] as usize],
                        );
                        if tet_orient(pa, pc, pb, p) <= 0.0 || tet_det6_f64(pa, pc, pb, p) <= 0.0 {
                            violates = true;
                            break;
                        }
                    }
                }
                if violates {
                    bad.push(ti);
                }
            }
            if bad.is_empty() {
                break;
            }
            had_step_cd = true;
            for ti in bad {
                in_cav.remove(ti);
            }
            let mut reach = seed_set.clone();
            let mut q2 = seed_set.to_vec();
            let mut q2_head = 0usize;
            while q2_head < q2.len() {
                let ti = q2[q2_head];
                q2_head += 1;
                let t = self.tets[ti as usize];
                for k in 0..4 {
                    let nb = t.nb[k];
                    if nb != NONE && in_cav.contains(nb) && reach.insert(nb) {
                        q2.push(nb);
                    }
                }
            }
            in_cav = reach;
        }

        // Step D: Expand across unblocked coplanar or `f64`-degenerate boundary faces.
        for _ in 0..64 {
            let cur_cav = in_cav.to_vec();
            let mut expand: Option<u32> = None;
            for &ti in &cur_cav {
                let t = self.tets[ti as usize];
                for k in 0..4 {
                    let nb = t.nb[k];
                    if nb == NONE || !self.tets[nb as usize].alive || in_cav.contains(nb) {
                        continue;
                    }
                    let f = OUTWARD_FACE[k];
                    let (a, b, c) = (t.v[f[0]], t.v[f[1]], t.v[f[2]]);
                    let (pa, pb, pc) = (
                        self.pts[a as usize],
                        self.pts[b as usize],
                        self.pts[c as usize],
                    );
                    let o = tet_orient(pa, pc, pb, p);
                    if (o == 0.0 || (o > 0.0 && tet_det6_f64(pa, pc, pb, p) <= 0.0))
                        && !encloses_blocked(nb, &in_cav)
                    {
                        expand = Some(nb);
                        break;
                    }
                }
                if expand.is_some() {
                    break;
                }
            }
            if let Some(nb) = expand {
                had_step_cd = true;
                seed_set.insert(nb);
                in_cav.insert(nb);
            } else {
                break;
            }
        }

        // Collect cavity boundary faces and verify strict positive volume for all new tets.
        let cav_vec = in_cav.to_vec();
        let mut bfaces: Vec<(u32, u32, u32, u32, usize)> =
            Vec::with_capacity(cav_vec.len() * 2 + 4);
        let mut cav_verts: Vec<u32> = Vec::with_capacity(cav_vec.len() * 2 + 4);
        for &ti in &cav_vec {
            let t = self.tets[ti as usize];
            cav_verts.extend_from_slice(&t.v);
            for k in 0..4 {
                let nb = t.nb[k];
                if nb == NONE || !in_cav.contains(nb) {
                    let f = OUTWARD_FACE[k];
                    let (a, b, c) = (t.v[f[0]], t.v[f[1]], t.v[f[2]]);
                    let (pa, pb, pc) = (
                        self.pts[a as usize],
                        self.pts[b as usize],
                        self.pts[c as usize],
                    );
                    if tet_orient(pa, pc, pb, p) <= 0.0 || tet_det6_f64(pa, pc, pb, p) <= 0.0 {
                        return None;
                    }
                    let outer_slot = if nb != NONE {
                        self.tets[nb as usize].nb.iter().position(|&x| x == ti)?
                    } else {
                        0
                    };
                    bfaces.push((a, b, c, nb, outer_slot));
                }
            }
        }
        if bfaces.is_empty() {
            return None;
        }
        cav_verts.sort_unstable();
        cav_verts.dedup();
        Some(CavityPlan {
            vid: existing_vid,
            p,
            in_cav: cav_vec,
            cav_verts,
            bfaces,
            had_step_cd,
        })
    }

    /// Splices a batch of mutually independent [`CavityPlan`]s into `self` with deterministic
    /// prefix-sum vertex and tet ID allocation. Returns `(first_new_tet, count)` per plan.
    pub(super) fn splice_cavity_plans(
        &mut self,
        plans: &[CavityPlan],
        allocate_points: bool,
    ) -> Vec<(u32, usize)> {
        if plans.is_empty() {
            return Vec::new();
        }
        let base_v = self.pts.len() as u32;
        if allocate_points {
            self.pts.reserve(plans.len());
            for plan in plans {
                self.pts.push(plan.p);
            }
        }
        self.sync_vert_tets();

        let counts: Vec<usize> = plans.iter().map(|pl| pl.bfaces.len()).collect();
        let (offsets, total_new) = prefix_sum_offsets(&counts);
        let base_t = self.tets.len() as u32;

        type BuiltCavity = (Vec<Tet>, Vec<(u32, usize, u32)>);
        let built: Vec<BuiltCavity> = par_map_indexed(plans.len(), 256, |idx| {
            let pl = &plans[idx];
            let vid = if allocate_points {
                base_v + idx as u32
            } else {
                pl.vid
                    .expect("existing_vid required when allocate_points=false")
            };
            let first_new = base_t + offsets[idx] as u32;
            build_cavity_tets(vid, first_new, &pl.bfaces)
        });

        self.tets.reserve(total_new);
        let mut ranges = Vec::with_capacity(plans.len());
        for (idx, (pl, (new_tets, outer_links))) in plans.iter().zip(built).enumerate() {
            for &ti in &pl.in_cav {
                self.tets[ti as usize].alive = false;
                let tv = self.tets[ti as usize].v;
                for &v in &tv {
                    self.remove_vert_tet(v, ti);
                }
            }
            for (outer_nb, outer_slot, new_id) in outer_links {
                self.tets[outer_nb as usize].nb[outer_slot] = new_id;
            }
            let first_new = base_t + offsets[idx] as u32;
            let count = new_tets.len();
            for (local_i, nt) in new_tets.into_iter().enumerate() {
                let new_id = first_new + local_i as u32;
                for &v in &nt.v {
                    self.add_vert_tet(v, new_id);
                }
                self.tets.push(nt);
            }
            ranges.push((first_new, count));
        }
        if total_new > 0 {
            self.last_tet = base_t;
        }
        ranges
    }

    /// Inserts all `vids` (already pushed in `self.pts`) deterministically using Morton-keyed MIS
    /// parallel cavity evaluation and prefix-sum splicing (`0 ULP` bit-identical across thread counts).
    pub(super) fn insert_vertices_morton_parallel(
        &mut self,
        vids: &[u32],
        lo: [f64; 3],
        inv_span: [f64; 3],
    ) -> Result<(), String> {
        if vids.len() < 2048 {
            let mut order: Vec<(u32, u32)> = vids
                .iter()
                .map(|&v| {
                    (
                        super::predicates::morton3(self.pts[v as usize], lo, inv_span),
                        v,
                    )
                })
                .collect();
            order.sort_unstable();
            for (step, &(_, v)) in order.iter().enumerate() {
                if step.is_multiple_of(1024) {
                    crate::progress::check()?;
                }
                self.insert_vertex(v, None, None);
            }
            return Ok(());
        }

        let mut sorted: Vec<(u64, u32)> = par_map(vids, 256, |&v| {
            (morton3_63(self.pts[v as usize], lo, inv_span), v)
        });
        par_sort_by_unique_key(&mut sorted, 1024, |&item| item);

        let seed_n = 256.min(sorted.len());
        let mut is_seed = vec![false; sorted.len()];
        let mut inserted: Vec<(u64, u32)> = Vec::with_capacity(sorted.len());
        for s in 0..seed_n {
            let idx = (s * sorted.len()) / seed_n;
            is_seed[idx] = true;
            let (mk, v) = sorted[idx];
            if self.insert_vertex(v, None, None) {
                inserted.push((mk, v));
            }
        }
        inserted.sort_unstable();

        let mut pending: Vec<(u64, u32)> = sorted
            .iter()
            .enumerate()
            .filter_map(|(i, &item)| (!is_seed[i]).then_some(item))
            .collect();
        let mut alive_est = self.tets.iter().filter(|t| t.alive).count();
        let mut mis_ws = MortonMisWorkspace::new();

        while !pending.is_empty() {
            crate::progress::check()?;
            if pending.len() <= 64 {
                for &(_, v) in &pending {
                    self.insert_vertex(v, None, None);
                }
                break;
            }
            if self.tets.len() > 8192 && self.tets.len() > alive_est.saturating_mul(2) {
                self.compact();
                alive_est = self.tets.len();
            }

            let batch_cap = (alive_est / 8).clamp(64, 2048).min(pending.len());
            let mut in_batch = vec![false; pending.len()];
            let mut batch: Vec<(u64, u32)> = Vec::with_capacity(batch_cap);
            for i in 0..batch_cap {
                let idx = (i * pending.len()) / batch_cap;
                if !in_batch[idx] {
                    in_batch[idx] = true;
                    batch.push(pending[idx]);
                }
            }
            let mut rest: Vec<(u64, u32)> = Vec::with_capacity(pending.len() - batch.len());
            for (i, &item) in pending.iter().enumerate() {
                if !in_batch[i] {
                    rest.push(item);
                }
            }

            let evals: Vec<Option<CavityPlan>> = par_map(&batch, 128, |&(mk, vid)| {
                let hint_tet = if inserted.is_empty() {
                    None
                } else {
                    let pos = inserted.partition_point(|&(imk, _)| imk < mk);
                    let pick_i = if pos == 0 {
                        0
                    } else if pos >= inserted.len() {
                        inserted.len() - 1
                    } else if (mk - inserted[pos - 1].0) <= (inserted[pos].0 - mk) {
                        pos - 1
                    } else {
                        pos
                    };
                    let hv = inserted[pick_i].1;
                    self.vert_tets
                        .get(hv as usize)
                        .and_then(|l| l.first().copied())
                };
                self.compute_cavity_plan(self.pts[vid as usize], Some(vid), hint_tet, None, None)
            });

            let mut clean_plans: Vec<CavityPlan> = Vec::with_capacity(batch.len());
            let mut clean_keys: Vec<(u64, u32)> = Vec::with_capacity(batch.len());
            let mut deferred: Vec<(u64, u32)> = Vec::new();
            let mut cd_cands: Vec<(u64, u32)> = Vec::new();
            for (&item, ev_opt) in batch.iter().zip(evals) {
                if let Some(plan) = ev_opt {
                    if plan.had_step_cd {
                        cd_cands.push(item);
                    } else {
                        clean_plans.push(plan);
                        clean_keys.push(item);
                    }
                }
            }

            let clean_order: Vec<usize> = (0..clean_plans.len()).collect();
            let (sel_idx, def_idx) =
                mis_ws.extract_independent_ordered(&clean_order, self.pts.len(), |i| {
                    &clean_plans[i].cav_verts
                });
            for i in def_idx {
                deferred.push(clean_keys[i]);
            }

            let mut newly_inserted: Vec<(u64, u32)> = Vec::with_capacity(sel_idx.len().max(1));
            if sel_idx.is_empty() {
                if let Some((mk, v)) = cd_cands.first().copied() {
                    if self.insert_vertex(v, None, None) {
                        newly_inserted.push((mk, v));
                        alive_est = alive_est.saturating_add(4);
                    }
                    deferred.extend(cd_cands.into_iter().skip(1));
                }
            } else {
                deferred.extend(cd_cands);
                let mut accepted_plans: Vec<CavityPlan> = Vec::with_capacity(sel_idx.len());
                let mut killed = 0usize;
                let mut added = 0usize;
                for i in sel_idx {
                    let pl = &clean_plans[i];
                    killed += pl.in_cav.len();
                    added += pl.bfaces.len();
                    accepted_plans.push(pl.clone());
                    newly_inserted.push(clean_keys[i]);
                }
                let _ = self.splice_cavity_plans(&accepted_plans, false);
                alive_est = alive_est.saturating_add(added).saturating_sub(killed);
            }

            if !newly_inserted.is_empty() {
                newly_inserted.sort_unstable();
                let mut merged = Vec::with_capacity(inserted.len() + newly_inserted.len());
                let (mut a, mut b) = (0usize, 0usize);
                while a < inserted.len() && b < newly_inserted.len() {
                    if inserted[a] <= newly_inserted[b] {
                        merged.push(inserted[a]);
                        a += 1;
                    } else {
                        merged.push(newly_inserted[b]);
                        b += 1;
                    }
                }
                merged.extend_from_slice(&inserted[a..]);
                merged.extend_from_slice(&newly_inserted[b..]);
                inserted = merged;
            }

            deferred.sort_unstable();
            let mut next_pending = Vec::with_capacity(rest.len() + deferred.len());
            let (mut a, mut b) = (0usize, 0usize);
            while a < rest.len() && b < deferred.len() {
                if rest[a] <= deferred[b] {
                    next_pending.push(rest[a]);
                    a += 1;
                } else {
                    next_pending.push(deferred[b]);
                    b += 1;
                }
            }
            next_pending.extend_from_slice(&rest[a..]);
            next_pending.extend_from_slice(&deferred[b..]);
            pending = next_pending;
        }
        Ok(())
    }

    /// Inserts existing vertex index `vid` (already pushed in `self.pts`) via Bowyer–Watson.
    /// Updates half-face `nb` and `vert_tets` incrementally.
    pub(super) fn insert_vertex(
        &mut self,
        vid: u32,
        blocked_faces: Option<&BTreeSet<[u32; 3]>>,
        region_filter: Option<(&[u32], u32)>,
    ) -> bool {
        let Some(plan) = self.compute_cavity_plan(
            self.pts[vid as usize],
            Some(vid),
            None,
            blocked_faces,
            region_filter,
        ) else {
            return false;
        };
        self.sync_vert_tets();
        for &ti in &plan.in_cav {
            self.tets[ti as usize].alive = false;
            let tv = self.tets[ti as usize].v;
            for &v in &tv {
                self.remove_vert_tet(v, ti);
            }
        }
        let first_new = self.tets.len() as u32;
        let (new_tets, outer_links) = build_cavity_tets(vid, first_new, &plan.bfaces);
        for (outer_nb, outer_slot, new_id) in outer_links {
            self.tets[outer_nb as usize].nb[outer_slot] = new_id;
        }
        self.tets.reserve(new_tets.len());
        for (local_i, nt) in new_tets.into_iter().enumerate() {
            let new_id = first_new + local_i as u32;
            for &v in &nt.v {
                self.add_vert_tet(v, new_id);
            }
            self.tets.push(nt);
        }
        self.last_tet = first_new;
        true
    }

    /// Batch counterpart of [`Delaunay3::replace_submesh`] over mutually disjoint submeshes
    /// (verified via MIS on vertex stencils). Computes local tet adjacency in parallel and commits
    /// deterministically with prefix-sum tet IDs. Returns `Some(first_new)` per valid plan.
    pub(super) fn replace_submeshes_batch(
        &mut self,
        items: &[(&[u32], &[[u32; 4]])],
    ) -> Vec<Option<(u32, usize)>> {
        if items.is_empty() {
            return Vec::new();
        }
        let counts: Vec<usize> = items.iter().map(|(_, nv)| nv.len()).collect();
        let (offsets, total_new) = prefix_sum_offsets(&counts);
        let base_t = self.tets.len() as u32;

        struct PreparedSwap {
            new_tets: Vec<Tet>,
            outer_links: Vec<(u32, usize, u32)>,
        }

        let built: Vec<Option<PreparedSwap>> = par_map_indexed(items.len(), 256, |idx| {
            let (old_tets, new_verts) = items[idx];
            if old_tets.is_empty() || new_verts.is_empty() {
                return None;
            }
            let mut ext_nb: Vec<([u32; 3], u32, usize)> =
                Vec::with_capacity(old_tets.len() * 2 + 4);
            for &si in old_tets {
                let st = self.tets[si as usize];
                if !st.alive {
                    return None;
                }
                for k in 0..4 {
                    let nb = st.nb[k];
                    if nb == NONE || !old_tets.contains(&nb) {
                        let f = OUTWARD_FACE[k];
                        let fk = sorted_face(st.v[f[0]], st.v[f[1]], st.v[f[2]]);
                        let oslot = if nb != NONE {
                            self.tets[nb as usize].nb.iter().position(|&x| x == si)?
                        } else {
                            0
                        };
                        ext_nb.push((fk, nb, oslot));
                    }
                }
            }
            ext_nb.sort_unstable_by_key(|e| e.0);

            let first_new = base_t + offsets[idx] as u32;
            let mut new_tets = Vec::with_capacity(new_verts.len());
            let mut outer_links = Vec::with_capacity(ext_nb.len());
            let mut internal_faces: Vec<([u32; 3], usize, usize)> =
                Vec::with_capacity(new_verts.len() * 4);

            for (local_i, &nv) in new_verts.iter().enumerate() {
                let new_id = first_new + local_i as u32;
                let mut nt = Tet {
                    v: nv,
                    nb: [NONE; 4],
                    alive: true,
                };
                for k in 0..4 {
                    let f = OUTWARD_FACE[k];
                    let fk = sorted_face(nt.v[f[0]], nt.v[f[1]], nt.v[f[2]]);
                    if let Ok(epos) = ext_nb.binary_search_by_key(&fk, |e| e.0) {
                        let (_, nb, oslot) = ext_nb[epos];
                        nt.nb[k] = nb;
                        if nb != NONE {
                            outer_links.push((nb, oslot, new_id));
                        }
                    } else {
                        internal_faces.push((fk, local_i, k));
                    }
                }
                new_tets.push(nt);
            }
            internal_faces.sort_unstable();
            let mut fidx = 0usize;
            while fidx + 1 < internal_faces.len() {
                if internal_faces[fidx].0 == internal_faces[fidx + 1].0 {
                    let (_, i0, k0) = internal_faces[fidx];
                    let (_, i1, k1) = internal_faces[fidx + 1];
                    new_tets[i0].nb[k0] = first_new + i1 as u32;
                    new_tets[i1].nb[k1] = first_new + i0 as u32;
                    fidx += 2;
                } else {
                    fidx += 1;
                }
            }
            Some(PreparedSwap {
                new_tets,
                outer_links,
            })
        });

        self.sync_vert_tets();
        self.tets.reserve(total_new);
        let mut out = Vec::with_capacity(items.len());
        let mut any = false;
        for (idx, ((old_tets, _), prep_opt)) in items.iter().zip(built).enumerate() {
            let Some(prep) = prep_opt else {
                out.push(None);
                continue;
            };
            for &si in *old_tets {
                self.tets[si as usize].alive = false;
                let tv = self.tets[si as usize].v;
                for &v in &tv {
                    self.remove_vert_tet(v, si);
                }
            }
            for (outer_nb, outer_slot, new_id) in prep.outer_links {
                self.tets[outer_nb as usize].nb[outer_slot] = new_id;
            }
            let first_new = self.tets.len() as u32;
            let count = prep.new_tets.len();
            let expected_first = base_t + offsets[idx] as u32;
            // If an earlier item returned None, internal `nb` links were computed with `expected_first`;
            // shift only if `first_new != expected_first` (impossible when caller passes valid swaps).
            let delta = first_new.wrapping_sub(expected_first);
            for mut nt in prep.new_tets {
                if delta != 0 {
                    for nb in &mut nt.nb {
                        if *nb != NONE && *nb >= expected_first {
                            *nb = nb.wrapping_add(delta);
                        }
                    }
                }
                let new_id = self.tets.len() as u32;
                for &v in &nt.v {
                    self.add_vert_tet(v, new_id);
                }
                self.tets.push(nt);
            }
            if delta != 0 {
                // Re-wire outer_links if delta occurred (unreachable when all items valid).
                for k in 0..count {
                    let tid = first_new + k as u32;
                    let nt = self.tets[tid as usize];
                    for slot in 0..4 {
                        let onb = nt.nb[slot];
                        if onb != NONE && onb < base_t {
                            if let Some(oslot) = self.tets[onb as usize]
                                .nb
                                .iter()
                                .position(|&x| x == expected_first + k as u32)
                            {
                                self.tets[onb as usize].nb[oslot] = tid;
                            }
                        }
                    }
                }
            }
            any = true;
            out.push(Some((first_new, count)));
        }
        if any {
            self.last_tet = base_t;
        }
        out
    }

    /// Walks the closed `nb` ring of alive tetrahedra around edge `(u, v)` starting at `seed_tet`.
    pub(super) fn edge_star(&self, u: u32, v: u32, seed_tet: u32) -> Option<Vec<u32>> {
        if seed_tet == NONE || (seed_tet as usize) >= self.tets.len() {
            return None;
        }
        let st = self.tets[seed_tet as usize];
        if !st.alive || !st.v.contains(&u) || !st.v.contains(&v) {
            return None;
        }
        let mut ring = Vec::with_capacity(8);
        let mut curr = seed_tet;
        let mut prev = NONE;
        for _ in 0..32 {
            let t = self.tets[curr as usize];
            if !t.alive || !t.v.contains(&u) || !t.v.contains(&v) {
                return None;
            }
            let mut opp_slots = [0usize; 2];
            let mut cnt = 0usize;
            for (k, &vx) in t.v.iter().enumerate() {
                if vx != u && vx != v {
                    if cnt >= 2 {
                        return None;
                    }
                    opp_slots[cnt] = k;
                    cnt += 1;
                }
            }
            if cnt != 2 {
                return None;
            }
            let n0 = t.nb[opp_slots[0]];
            let n1 = t.nb[opp_slots[1]];
            let next = if prev == NONE {
                n0
            } else if n0 == prev {
                n1
            } else if n1 == prev {
                n0
            } else {
                return None;
            };
            ring.push(curr);
            if next == NONE {
                return None;
            }
            if next == seed_tet {
                return (ring.len() >= 3).then_some(ring);
            }
            if ring.contains(&next) {
                return None;
            }
            prev = curr;
            curr = next;
        }
        None
    }

    /// Replaces `old_tets` (all alive) with `new_verts` (all strictly positively oriented),
    /// rewiring external/internal half-face neighbor links and `vert_tets` in place.
    pub(super) fn replace_submesh(&mut self, old_tets: &[u32], new_verts: &[[u32; 4]]) -> bool {
        let old_set: BTreeSet<u32> = old_tets.iter().copied().collect();
        let mut ext_nb: BTreeMap<[u32; 3], (u32, usize)> = BTreeMap::new();
        for &si in old_tets {
            let st = self.tets[si as usize];
            if !st.alive {
                return false;
            }
            for k in 0..4 {
                let nb = st.nb[k];
                if nb == NONE || !old_set.contains(&nb) {
                    let f = OUTWARD_FACE[k];
                    let fk = sorted_face(st.v[f[0]], st.v[f[1]], st.v[f[2]]);
                    let oslot = if nb != NONE {
                        let Some(slot) = self.tets[nb as usize].nb.iter().position(|&x| x == si)
                        else {
                            return false;
                        };
                        slot
                    } else {
                        0
                    };
                    ext_nb.insert(fk, (nb, oslot));
                }
            }
        }
        self.sync_vert_tets();
        for &si in old_tets {
            self.tets[si as usize].alive = false;
            let tv = self.tets[si as usize].v;
            for &v in &tv {
                self.remove_vert_tet(v, si);
            }
        }
        let first_new = self.tets.len() as u32;
        let mut internal_faces: Vec<([u32; 3], u32, usize)> =
            Vec::with_capacity(new_verts.len() * 4);
        for &nv in new_verts {
            let new_id = self.tets.len() as u32;
            let mut nt = Tet {
                v: nv,
                nb: [NONE; 4],
                alive: true,
            };
            for k in 0..4 {
                let f = OUTWARD_FACE[k];
                let fk = sorted_face(nt.v[f[0]], nt.v[f[1]], nt.v[f[2]]);
                if let Some(&(nb, oslot)) = ext_nb.get(&fk) {
                    nt.nb[k] = nb;
                    if nb != NONE {
                        self.tets[nb as usize].nb[oslot] = new_id;
                    }
                } else {
                    internal_faces.push((fk, new_id, k));
                }
            }
            for &v in &nt.v {
                self.add_vert_tet(v, new_id);
            }
            self.tets.push(nt);
        }
        internal_faces.sort_unstable();
        let mut idx = 0usize;
        while idx + 1 < internal_faces.len() {
            if internal_faces[idx].0 == internal_faces[idx + 1].0 {
                let (_, t0, k0) = internal_faces[idx];
                let (_, t1, k1) = internal_faces[idx + 1];
                self.tets[t0 as usize].nb[k0] = t1;
                self.tets[t1 as usize].nb[k1] = t0;
                idx += 2;
            } else {
                idx += 1;
            }
        }
        self.last_tet = first_new;
        true
    }

    /// Attempts a 2-3 flip recovering edge `(a, b)` using incremental `vert_tets`.
    pub(super) fn try_recover_edge_23_flip(&mut self, a: u32, b: u32) -> bool {
        let (Some(la), Some(lb)) = (
            self.vert_tets.get(a as usize),
            self.vert_tets.get(b as usize),
        ) else {
            return false;
        };
        let (ea, eb, cands) = if la.len() <= lb.len() {
            (a, b, la.clone())
        } else {
            (b, a, lb.clone())
        };
        for ti in cands {
            if !self.tets[ti as usize].alive {
                continue;
            }
            let t = self.tets[ti as usize];
            let Some(ka) = t.v.iter().position(|&v| v == ea) else {
                continue;
            };
            let nb = t.nb[ka];
            if nb == NONE || !self.tets[nb as usize].alive {
                continue;
            }
            let t_nb = self.tets[nb as usize];
            let Some(kb) = t_nb.nb.iter().position(|&x| x == ti) else {
                continue;
            };
            if t_nb.v[kb] != eb {
                continue;
            }
            let f = OUTWARD_FACE[ka];
            let (u, v, w) = (t.v[f[0]], t.v[f[1]], t.v[f[2]]);
            let o1 = tet_orient(
                self.pts[ea as usize],
                self.pts[eb as usize],
                self.pts[u as usize],
                self.pts[v as usize],
            );
            let o2 = tet_orient(
                self.pts[ea as usize],
                self.pts[eb as usize],
                self.pts[v as usize],
                self.pts[w as usize],
            );
            let o3 = tet_orient(
                self.pts[ea as usize],
                self.pts[eb as usize],
                self.pts[w as usize],
                self.pts[u as usize],
            );
            let pos = o1 > 0.0 && o2 > 0.0 && o3 > 0.0;
            let neg = o1 < 0.0 && o2 < 0.0 && o3 < 0.0;
            if !pos && !neg {
                continue;
            }
            let new_tets = if pos {
                [[ea, eb, u, v], [ea, eb, v, w], [ea, eb, w, u]]
            } else {
                [[ea, eb, v, u], [ea, eb, w, v], [ea, eb, u, w]]
            };
            if new_tets.iter().any(|tv| {
                tet_det6_f64(
                    self.pts[tv[0] as usize],
                    self.pts[tv[1] as usize],
                    self.pts[tv[2] as usize],
                    self.pts[tv[3] as usize],
                ) <= 0.0
            }) {
                continue;
            }
            if self.replace_submesh(&[ti, nb], &new_tets) {
                return true;
            }
        }
        false
    }

    /// Attempts an exact coplanar 4-4 flip replacing diagonal `(u, v)` with `(a, b)` inside a
    /// 4-tet octahedral star `{u, v, a, b, p, q}` using incremental `vert_tets`.
    pub(super) fn try_recover_edge_44_flip(&mut self, a: u32, b: u32) -> bool {
        let (Some(la), Some(lb)) = (
            self.vert_tets.get(a as usize),
            self.vert_tets.get(b as usize),
        ) else {
            return false;
        };
        let (ea, eb, cands) = if la.len() <= lb.len() {
            (a, b, la.clone())
        } else {
            (b, a, lb.clone())
        };
        let mut tested: BTreeSet<[u32; 2]> = BTreeSet::new();
        for ti in cands {
            if !self.tets[ti as usize].alive {
                continue;
            }
            let t = self.tets[ti as usize];
            let mut others = [0u32; 3];
            let mut ocnt = 0usize;
            for &x in &t.v {
                if x != ea && ocnt < 3 {
                    others[ocnt] = x;
                    ocnt += 1;
                }
            }
            if ocnt != 3 {
                continue;
            }
            for p_idx in 0..3 {
                for q_idx in (p_idx + 1)..3 {
                    let (u, v) = (others[p_idx], others[q_idx]);
                    if u == eb || v == eb {
                        continue;
                    }
                    let uv_key = sorted_edge(u, v);
                    if !tested.insert(uv_key) {
                        continue;
                    }
                    if tet_orient(
                        self.pts[ea as usize],
                        self.pts[eb as usize],
                        self.pts[u as usize],
                        self.pts[v as usize],
                    ) != 0.0
                    {
                        continue;
                    }
                    let Some(star) = self.edge_star(u, v, ti) else {
                        continue;
                    };
                    if star.len() != 4 {
                        continue;
                    }
                    let mut link: BTreeSet<u32> = BTreeSet::new();
                    for &si in &star {
                        for &vx in &self.tets[si as usize].v {
                            if vx != u && vx != v {
                                link.insert(vx);
                            }
                        }
                    }
                    if link.len() != 4 || !link.contains(&ea) || !link.contains(&eb) {
                        continue;
                    }
                    let mut pq = [0u32; 2];
                    let mut pi = 0usize;
                    for x in link {
                        if x != ea && x != eb && pi < 2 {
                            pq[pi] = x;
                            pi += 1;
                        }
                    }
                    if pi != 2 {
                        continue;
                    }
                    let (p, q) = (pq[0], pq[1]);
                    let op = tet_orient(
                        self.pts[ea as usize],
                        self.pts[u as usize],
                        self.pts[v as usize],
                        self.pts[p as usize],
                    );
                    let oq = tet_orient(
                        self.pts[ea as usize],
                        self.pts[u as usize],
                        self.pts[v as usize],
                        self.pts[q as usize],
                    );
                    if !(op * oq < 0.0) {
                        continue;
                    }
                    let ca = tet_orient(
                        self.pts[p as usize],
                        self.pts[u as usize],
                        self.pts[v as usize],
                        self.pts[ea as usize],
                    );
                    let cb = tet_orient(
                        self.pts[p as usize],
                        self.pts[u as usize],
                        self.pts[v as usize],
                        self.pts[eb as usize],
                    );
                    let cu = tet_orient(
                        self.pts[p as usize],
                        self.pts[ea as usize],
                        self.pts[eb as usize],
                        self.pts[u as usize],
                    );
                    let cv = tet_orient(
                        self.pts[p as usize],
                        self.pts[ea as usize],
                        self.pts[eb as usize],
                        self.pts[v as usize],
                    );
                    if !(ca * cb < 0.0 && cu * cv < 0.0) {
                        continue;
                    }
                    let cand_raw = [
                        [ea, eb, u, p],
                        [ea, eb, v, p],
                        [ea, eb, u, q],
                        [ea, eb, v, q],
                    ];
                    let Some(t0) = orient_positive_tet(&self.pts, cand_raw[0]) else {
                        continue;
                    };
                    let Some(t1) = orient_positive_tet(&self.pts, cand_raw[1]) else {
                        continue;
                    };
                    let Some(t2) = orient_positive_tet(&self.pts, cand_raw[2]) else {
                        continue;
                    };
                    let Some(t3) = orient_positive_tet(&self.pts, cand_raw[3]) else {
                        continue;
                    };
                    if self.replace_submesh(&star, &[t0, t1, t2, t3]) {
                        return true;
                    }
                }
            }
        }
        false
    }

    /// Attempts an exact `O(1)` 3-2 bistellar flip removing piercing edge `(p, q)` using live
    /// `vert_tets` & `edge_star`, strict convexity, and optional protection for recovered faces.
    pub(super) fn try_recover_face_32_flip(
        &mut self,
        a: u32,
        b: u32,
        c: u32,
        recovered_faces: Option<&BTreeSet<[u32; 3]>>,
        edge_buf: &mut Vec<u32>,
    ) -> bool {
        self.edge_tets_into(a, b, edge_buf);
        let want: [u32; 3] = sorted_face(a, b, c);
        for idx_ti in 0..edge_buf.len() {
            let ti = edge_buf[idx_ti];
            if !self.tets[ti as usize].alive {
                continue;
            }
            let t = self.tets[ti as usize];
            if !t.v.contains(&a) || !t.v.contains(&b) {
                continue;
            }
            let mut pq = [0u32; 2];
            let mut idx = 0;
            for &v in &t.v {
                if v != a && v != b && idx < 2 {
                    pq[idx] = v;
                    idx += 1;
                }
            }
            if idx != 2 || pq[0] == c || pq[1] == c {
                continue;
            }
            let (p, q) = (pq[0], pq[1]);
            let op = tet_orient(
                self.pts[a as usize],
                self.pts[b as usize],
                self.pts[c as usize],
                self.pts[p as usize],
            );
            let oq = tet_orient(
                self.pts[a as usize],
                self.pts[b as usize],
                self.pts[c as usize],
                self.pts[q as usize],
            );
            if !(op * oq < 0.0) {
                continue;
            }
            let s1 = tet_orient(
                self.pts[p as usize],
                self.pts[q as usize],
                self.pts[a as usize],
                self.pts[b as usize],
            );
            let s2 = tet_orient(
                self.pts[p as usize],
                self.pts[q as usize],
                self.pts[b as usize],
                self.pts[c as usize],
            );
            let s3 = tet_orient(
                self.pts[p as usize],
                self.pts[q as usize],
                self.pts[c as usize],
                self.pts[a as usize],
            );
            if !((s1 > 0.0 && s2 > 0.0 && s3 > 0.0) || (s1 < 0.0 && s2 < 0.0 && s3 < 0.0)) {
                continue;
            }
            if let Some(rec) = recovered_faces {
                if rec.contains(&sorted_face(p, q, a))
                    || rec.contains(&sorted_face(p, q, b))
                    || rec.contains(&sorted_face(p, q, c))
                {
                    continue;
                }
            }
            let Some(star) = self.edge_star(p, q, ti) else {
                continue;
            };
            if star.len() != 3 {
                continue;
            }
            let mut link: BTreeSet<u32> = BTreeSet::new();
            for &si in &star {
                for &v in &self.tets[si as usize].v {
                    if v != p && v != q {
                        link.insert(v);
                    }
                }
            }
            if link.len() != 3 {
                continue;
            }
            let mut link_arr = [0u32; 3];
            for (i, v) in link.into_iter().enumerate() {
                link_arr[i] = v;
            }
            if link_arr != want {
                continue;
            }
            let Some(t_p) = orient_positive_tet(&self.pts, [a, b, c, p]) else {
                continue;
            };
            let Some(t_q) = orient_positive_tet(&self.pts, [a, b, c, q]) else {
                continue;
            };
            if self.replace_submesh(&star, &[t_p, t_q]) {
                return true;
            }
        }
        false
    }

    /// Removes all dead (`!alive`) tetrahedra and compacts neighbor indices without tags.
    pub(super) fn compact(&mut self) {
        let mut dummy = vec![0u32; self.tets.len()];
        self.compact_with_tags(&mut dummy);
    }

    /// Removes all dead (`!alive`) tetrahedra and compacts neighbor indices, `vert_tets`, and `tags` in `O(T)`.
    pub(super) fn compact_with_tags(&mut self, tags: &mut Vec<u32>) {
        let n = self.tets.len();
        let mut remap = vec![NONE; n];
        let mut new_tets = Vec::with_capacity(n);
        let mut new_tags = Vec::with_capacity(n);
        for (i, t) in self.tets.iter().enumerate() {
            if t.alive {
                remap[i] = new_tets.len() as u32;
                new_tets.push(*t);
                new_tags.push(tags[i]);
            }
        }
        for t in &mut new_tets {
            for nb in &mut t.nb {
                if *nb != NONE {
                    *nb = remap[*nb as usize];
                }
            }
        }
        for list in &mut self.vert_tets {
            list.retain_mut(|tid| {
                let mapped = remap.get(*tid as usize).copied().unwrap_or(NONE);
                if mapped != NONE {
                    *tid = mapped;
                    true
                } else {
                    false
                }
            });
        }
        self.tets = new_tets;
        *tags = new_tags;
        self.last_tet = 0;
    }

    /// Verifies half-face neighbor symmetry and `vert_tets` consistency against a scratch scan.
    #[cfg(test)]
    pub(super) fn debug_verify_adjacency(&self) -> Result<(), String> {
        let mut expected_vt = vec![Vec::new(); self.pts.len()];
        for (ti, t) in self.tets.iter().enumerate() {
            if !t.alive {
                continue;
            }
            for &v in &t.v {
                expected_vt[v as usize].push(ti as u32);
            }
            for k in 0..4 {
                let nb = t.nb[k];
                if nb == NONE {
                    continue;
                }
                let nt = self
                    .tets
                    .get(nb as usize)
                    .ok_or_else(|| format!("tet {ti} nb[{k}]={nb} out of bounds"))?;
                if !nt.alive {
                    return Err(format!("tet {ti} nb[{k}]={nb} points to dead tet"));
                }
                let Some(slot) = nt.nb.iter().position(|&x| x == ti as u32) else {
                    return Err(format!("tet {ti} nb[{k}]={nb} missing reciprocal link"));
                };
                let f0 = OUTWARD_FACE[k];
                let f1 = OUTWARD_FACE[slot];
                let fk0 = sorted_face(t.v[f0[0]], t.v[f0[1]], t.v[f0[2]]);
                let fk1 = sorted_face(nt.v[f1[0]], nt.v[f1[1]], nt.v[f1[2]]);
                if fk0 != fk1 {
                    return Err(format!(
                        "tet {ti} nb[{k}]={nb} face mismatch: {fk0:?} != {fk1:?}"
                    ));
                }
            }
        }
        if self.vert_tets.len() != expected_vt.len() {
            return Err(format!(
                "vert_tets len {} != pts len {}",
                self.vert_tets.len(),
                expected_vt.len()
            ));
        }
        for (v, (got, want)) in self.vert_tets.iter().zip(expected_vt.iter()).enumerate() {
            if got != want {
                return Err(format!(
                    "vert_tets[{v}] mismatch: got {got:?}, want {want:?}"
                ));
            }
        }
        Ok(())
    }
}
