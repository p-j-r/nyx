// SPDX-License-Identifier: (AGPL-3.0-only OR LicenseRef-nyx-Commercial) AND BSD-2-Clause
// Copyright (C) 2026 p-j-r
//! Incremental 3D Bowyer–Watson Delaunay engine (`Delaunay3`) with half-face neighbor links
//! and incrementally maintained vertex-to-tetrahedron adjacency.

use super::predicates::{
    in_circumsphere_sos, orient_positive_tet, sorted_edge, sorted_face, tet_det6_f64, tet_orient,
    NONE, OUTWARD_FACE,
};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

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

    /// Inserts existing vertex index `vid` (already pushed in `self.pts`) via Bowyer–Watson.
    /// Updates half-face `nb` and `vert_tets` incrementally.
    pub(super) fn insert_vertex(
        &mut self,
        vid: u32,
        blocked_faces: Option<&BTreeSet<[u32; 3]>>,
        region_filter: Option<(&[u32], u32)>,
    ) -> bool {
        let p = self.pts[vid as usize];
        let Some(seed) = self.locate(p) else {
            return false;
        };
        if let Some((tags, reg)) = region_filter {
            if tags.get(seed as usize).copied() != Some(reg) {
                return false;
            }
        }

        for &ev in &self.tets[seed as usize].v {
            if self.pts[ev as usize] == p {
                return false;
            }
        }

        let encloses_blocked = |cand: u32, set: &BTreeSet<u32>| -> bool {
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
                if cnb != NONE && set.contains(&cnb) {
                    let cf = OUTWARD_FACE[ck];
                    if blocked.contains(&sorted_face(ct.v[cf[0]], ct.v[cf[1]], ct.v[cf[2]])) {
                        return true;
                    }
                }
            }
            false
        };

        // Step A: Coplanar-face / edge seed closure.
        let mut seed_set: BTreeSet<u32> = BTreeSet::new();
        let mut sq: VecDeque<u32> = VecDeque::new();
        seed_set.insert(seed);
        sq.push_back(seed);
        while let Some(ti) = sq.pop_front() {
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
                if nb == NONE || !self.tets[nb as usize].alive || seed_set.contains(&nb) {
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
                            return false;
                        }
                    }
                    seed_set.insert(nb);
                    sq.push_back(nb);
                }
            }
        }

        // Step B: BFS collecting alive tets whose circumsphere contains `vid` (under SoS).
        let mut in_cav: BTreeSet<u32> = seed_set.clone();
        let mut queue: VecDeque<u32> = seed_set.iter().copied().collect();
        while let Some(ti) = queue.pop_front() {
            let t = self.tets[ti as usize];
            for k in 0..4 {
                let nb = t.nb[k];
                if nb == NONE || !self.tets[nb as usize].alive || in_cav.contains(&nb) {
                    continue;
                }
                if encloses_blocked(nb, &in_cav) {
                    continue;
                }
                if in_circumsphere_sos(&self.pts, self.tets[nb as usize].v, vid) {
                    in_cav.insert(nb);
                    queue.push_back(nb);
                }
            }
        }

        // Step C: Enforce strict star-shapedness.
        loop {
            let mut bad: Vec<u32> = Vec::new();
            for &ti in &in_cav {
                if seed_set.contains(&ti) {
                    continue;
                }
                let t = self.tets[ti as usize];
                let mut violates = false;
                for k in 0..4 {
                    let nb = t.nb[k];
                    if nb == NONE || !in_cav.contains(&nb) {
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
            for ti in bad {
                in_cav.remove(&ti);
            }
            let mut reach: BTreeSet<u32> = seed_set.clone();
            let mut q2: VecDeque<u32> = seed_set.iter().copied().collect();
            while let Some(ti) = q2.pop_front() {
                let t = self.tets[ti as usize];
                for k in 0..4 {
                    let nb = t.nb[k];
                    if nb != NONE && in_cav.contains(&nb) && reach.insert(nb) {
                        q2.push_back(nb);
                    }
                }
            }
            in_cav = reach;
        }

        // Step D: Expand across unblocked coplanar or `f64`-degenerate boundary faces.
        for _ in 0..64 {
            let mut expand: Option<u32> = None;
            for &ti in &in_cav {
                let t = self.tets[ti as usize];
                for k in 0..4 {
                    let nb = t.nb[k];
                    if nb == NONE || !self.tets[nb as usize].alive || in_cav.contains(&nb) {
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
                seed_set.insert(nb);
                in_cav.insert(nb);
            } else {
                break;
            }
        }

        // Collect cavity boundary faces and verify strict positive volume for all new tets.
        let mut bfaces: Vec<(u32, u32, u32, u32, usize)> = Vec::new();
        for &ti in &in_cav {
            let t = self.tets[ti as usize];
            for k in 0..4 {
                let nb = t.nb[k];
                if nb == NONE || !in_cav.contains(&nb) {
                    let f = OUTWARD_FACE[k];
                    let (a, b, c) = (t.v[f[0]], t.v[f[1]], t.v[f[2]]);
                    let (pa, pb, pc) = (
                        self.pts[a as usize],
                        self.pts[b as usize],
                        self.pts[c as usize],
                    );
                    if tet_orient(pa, pc, pb, p) <= 0.0 || tet_det6_f64(pa, pc, pb, p) <= 0.0 {
                        return false;
                    }
                    let outer_slot = if nb != NONE {
                        let Some(slot) = self.tets[nb as usize].nb.iter().position(|&x| x == ti)
                        else {
                            return false;
                        };
                        slot
                    } else {
                        0
                    };
                    bfaces.push((a, b, c, nb, outer_slot));
                }
            }
        }
        if bfaces.is_empty() {
            return false;
        }

        self.sync_vert_tets();
        for &ti in &in_cav {
            self.tets[ti as usize].alive = false;
            let tv = self.tets[ti as usize].v;
            for &v in &tv {
                self.remove_vert_tet(v, ti);
            }
        }
        let first_new = self.tets.len() as u32;
        let mut internal_faces: Vec<([u32; 3], u32, usize)> = Vec::with_capacity(bfaces.len() * 3);
        for (a, b, c, outer_nb, outer_slot) in bfaces {
            let new_id = self.tets.len() as u32;
            let nt = Tet {
                v: [a, c, b, vid],
                nb: [NONE, NONE, NONE, outer_nb],
                alive: true,
            };
            if outer_nb != NONE {
                self.tets[outer_nb as usize].nb[outer_slot] = new_id;
            }
            for k in 0..3 {
                let f = OUTWARD_FACE[k];
                let fk = sorted_face(nt.v[f[0]], nt.v[f[1]], nt.v[f[2]]);
                internal_faces.push((fk, new_id, k));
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
