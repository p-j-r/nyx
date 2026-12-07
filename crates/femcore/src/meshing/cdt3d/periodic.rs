// SPDX-License-Identifier: (AGPL-3.0-only OR LicenseRef-nyx-Commercial) AND BSD-2-Clause
// Copyright (C) 2026 p-j-r
//! Coupled periodic-orbit vertex, segment, and surface triangulation synchronization for `cdt3d` (`M5`).
//!
//! Handles arbitrary 1D, 2D rectangular/oblique/hexagonal Bravais lattices (including multi-way
//! corner and crease orbits), and 3D Bravais lattices (8-way corner orbits) deterministically
//! using sorted `BTreeMap`/`BTreeSet` structures and scale-relative tolerances.

use super::predicates::{cross3, dot3, sorted_edge, sorted_face, sub3};
use super::recovery::{classify_feature_edges, lawson_flip_plc_tris};
use super::{PeriodicFacePair3, PlcCrease3, PlcTri3};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

#[inline]
fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

#[inline]
fn neg3(a: [f64; 3]) -> [f64; 3] {
    [-a[0], -a[1], -a[2]]
}

#[inline]
fn dist3(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = sub3(a, b);
    dot3(d, d).sqrt()
}

fn eval_shift(pairs: &[PeriodicFacePair3], coeffs: &[i32]) -> [f64; 3] {
    let mut s = [0.0f64; 3];
    for (p, &c) in pairs.iter().zip(coeffs.iter()) {
        if c != 0 {
            let cf = c as f64;
            s[0] += cf * p.translation[0];
            s[1] += cf * p.translation[1];
            s[2] += cf * p.translation[2];
        }
    }
    s
}

/// Deterministic transitive vertex orbits built from [`PeriodicFacePair3`] translation pairs.
#[derive(Clone, Debug, Default)]
pub(super) struct PeriodicOrbits3 {
    pub(super) pairs: Vec<PeriodicFacePair3>,
    pub(super) periodic_face_ids: BTreeSet<u32>,
    /// Each orbit stores `(vertex_id, shift_from_root)` sorted by `vertex_id`; entry `0` is canonical root.
    orbits: Vec<Vec<(u32, [f64; 3])>>,
    /// `vertex_id -> (orbit_idx, shift_from_root)`.
    v_info: BTreeMap<u32, (usize, [f64; 3])>,
    pub(super) diag: f64,
}

impl PeriodicOrbits3 {
    pub(super) fn is_empty(&self) -> bool {
        self.pairs.is_empty()
    }

    pub(super) fn is_periodic_face(&self, fid: u32) -> bool {
        self.periodic_face_ids.contains(&fid)
    }

    #[inline]
    fn shift_tol(&self) -> f64 {
        (1e-5 * self.diag).max(1e-14)
    }

    /// Shifts all stored vertex IDs by `+offset` (used when entering `Delaunay3` super-tet indexing `+4`).
    pub(super) fn shift_vertices(&mut self, offset: u32) {
        if offset == 0 {
            return;
        }
        for orbit in &mut self.orbits {
            for (v, _) in orbit.iter_mut() {
                *v += offset;
            }
        }
        let mut next = BTreeMap::new();
        for (&v, &(oi, sh)) in &self.v_info {
            next.insert(v + offset, (oi, sh));
        }
        self.v_info = next;
    }

    /// Builds transitive vertex orbits using generator-tagged BFS and canonicalizes image coordinates.
    pub(super) fn build(
        pts: &mut [[f64; 3]],
        tris: &[PlcTri3],
        raw_pairs: &[PeriodicFacePair3],
    ) -> Self {
        let mut pairs: Vec<PeriodicFacePair3> = Vec::new();
        let mut periodic_face_ids = BTreeSet::new();
        for p in raw_pairs {
            let t_len = dot3(p.translation, p.translation).sqrt();
            if p.faces_a.is_empty() || p.faces_b.is_empty() || !(t_len > 0.0 && t_len.is_finite()) {
                continue;
            }
            let mut fa = p.faces_a.clone();
            fa.sort_unstable();
            fa.dedup();
            let mut fb = p.faces_b.clone();
            fb.sort_unstable();
            fb.dedup();
            periodic_face_ids.extend(fa.iter().copied());
            periodic_face_ids.extend(fb.iter().copied());
            pairs.push(PeriodicFacePair3 {
                faces_a: fa,
                faces_b: fb,
                translation: p.translation,
            });
        }
        let diag = compute_diag(pts);
        if pairs.is_empty() || pts.is_empty() {
            return Self {
                pairs,
                periodic_face_ids,
                orbits: Vec::new(),
                v_info: BTreeMap::new(),
                diag,
            };
        }

        let mut face_verts: BTreeMap<u32, BTreeSet<u32>> = BTreeMap::new();
        let mut min_periodic_edge = f64::INFINITY;
        for t in tris {
            if periodic_face_ids.contains(&t.face_id) {
                let entry = face_verts.entry(t.face_id).or_default();
                entry.extend(t.v.iter().copied());
                for &(i, j) in &[(0usize, 1usize), (1, 2), (2, 0)] {
                    let d = dist3(pts[t.v[i] as usize], pts[t.v[j] as usize]);
                    if d > 1e-14 * diag {
                        min_periodic_edge = min_periodic_edge.min(d);
                    }
                }
            }
        }
        let tol_match = if min_periodic_edge.is_finite() {
            (1e-5 * diag)
                .min(0.25 * min_periodic_edge)
                .max(1e-13 * diag)
        } else {
            (1e-5 * diag).max(1e-14)
        };
        let cycle_tol = (1e-4 * diag).max(10.0 * tol_match);

        // Build symmetric generator-tagged links between vertices on paired face sets.
        let mut adj: BTreeMap<u32, Vec<(u32, usize, i32)>> = BTreeMap::new();
        for (k, pair) in pairs.iter().enumerate() {
            let mut va: BTreeSet<u32> = BTreeSet::new();
            let mut vb: BTreeSet<u32> = BTreeSet::new();
            for &fid in &pair.faces_a {
                if let Some(vs) = face_verts.get(&fid) {
                    va.extend(vs.iter().copied());
                }
            }
            for &fid in &pair.faces_b {
                if let Some(vs) = face_verts.get(&fid) {
                    vb.extend(vs.iter().copied());
                }
            }
            if va.is_empty() || vb.is_empty() {
                continue;
            }
            for &a in &va {
                let target = add3(pts[a as usize], pair.translation);
                let mut best: Option<(f64, u32)> = None;
                for &b in &vb {
                    let d = dist3(pts[b as usize], target);
                    if d <= tol_match && best.is_none_or(|(bd, _)| d < bd) {
                        best = Some((d, b));
                    }
                }
                if let Some((_, b)) = best {
                    if a != b {
                        adj.entry(a).or_default().push((b, k, 1));
                        adj.entry(b).or_default().push((a, k, -1));
                    }
                }
            }
        }
        for list in adj.values_mut() {
            list.sort_unstable();
            list.dedup();
        }

        let k_len = pairs.len();
        let mut visited = vec![false; pts.len()];
        let mut orbits: Vec<Vec<(u32, [f64; 3])>> = Vec::new();
        let mut v_info: BTreeMap<u32, (usize, [f64; 3])> = BTreeMap::new();
        let mut coeffs: Vec<Vec<i32>> = vec![Vec::new(); pts.len()];

        for root in 0..pts.len() {
            let r = root as u32;
            if visited[root] || !adj.contains_key(&r) {
                continue;
            }
            visited[root] = true;
            coeffs[root] = vec![0i32; k_len];
            let mut comp: Vec<(u32, [f64; 3])> = vec![(r, [0.0; 3])];
            let mut queue = VecDeque::from([r]);

            while let Some(cur) = queue.pop_front() {
                let Some(nbs) = adj.get(&cur) else {
                    continue;
                };
                for &(nb, gk, sign) in nbs {
                    let mut cand_c = coeffs[cur as usize].clone();
                    cand_c[gk] += sign;
                    let sh = eval_shift(&pairs, &cand_c);
                    let expected_p = add3(pts[root], sh);
                    if dist3(expected_p, pts[nb as usize]) > cycle_tol {
                        continue;
                    }
                    if !visited[nb as usize] {
                        visited[nb as usize] = true;
                        coeffs[nb as usize] = cand_c;
                        comp.push((nb, sh));
                        queue.push_back(nb);
                    }
                }
            }
            if comp.len() >= 2 {
                comp.sort_by_key(|&(v, _)| v);
                let oi = orbits.len();
                let root_v = comp[0].0;
                let root_sh = comp[0].1;
                let p_root = pts[root_v as usize];
                for (v, sh) in &mut comp {
                    *sh = sub3(*sh, root_sh);
                    if *v != root_v {
                        let exact = add3(p_root, *sh);
                        if dist3(pts[*v as usize], exact) <= cycle_tol {
                            pts[*v as usize] = exact;
                        }
                    }
                    v_info.insert(*v, (oi, *sh));
                }
                orbits.push(comp);
            }
        }

        Self {
            pairs,
            periodic_face_ids,
            orbits,
            v_info,
            diag,
        }
    }

    /// Returns all orbit members of `v` as `[(member_v, shift_from_v)]`.
    pub(super) fn vertex_orbit_shifts(&self, v: u32) -> Option<Vec<(u32, [f64; 3])>> {
        let &(oi, sh_v) = self.v_info.get(&v)?;
        Some(
            self.orbits[oi]
                .iter()
                .map(|&(u, sh_u)| (u, sub3(sh_u, sh_v)))
                .collect(),
        )
    }

    /// Maps vertex `v` by translation vector `shift`, matching the unique orbit member within tolerance.
    pub(super) fn map_vertex_shift(&self, v: u32, shift: [f64; 3]) -> Option<u32> {
        let &(oi, sh_v) = self.v_info.get(&v)?;
        let want = add3(sh_v, shift);
        let tol = self.shift_tol();
        let mut best: Option<(f64, u32)> = None;
        for &(u, sh_u) in &self.orbits[oi] {
            let d = dist3(sh_u, want);
            if d <= tol && best.is_none_or(|(bd, b)| d < bd || (d == bd && u < b)) {
                best = Some((d, u));
            }
        }
        best.map(|(_, u)| u)
    }

    /// Returns true if any vertex in `v`'s orbit appears in `set`, propagating orbit-wide acuteness.
    pub(super) fn close_vertex_set(&self, set: &mut BTreeSet<u32>) {
        let orig: Vec<u32> = set.iter().copied().collect();
        for v in orig {
            if let Some(&(oi, _)) = self.v_info.get(&v) {
                for &(u, _) in &self.orbits[oi] {
                    set.insert(u);
                }
            }
        }
    }

    /// Computes all directed sibling edges `[(u_i, v_i, shift_from_rep)]` in `set` for edge `(a, b)`,
    /// sorted deterministically so index `0` is the canonical representative `(u_rep, v_rep)`.
    /// Returns `None` if `(a, b)` has `< 2` edges in its orbit within `set`.
    pub(super) fn edge_orbit_in_set(
        &self,
        a: u32,
        b: u32,
        set: &BTreeSet<[u32; 2]>,
    ) -> Option<Vec<(u32, u32, [f64; 3])>> {
        let (oi_a, sh_a) = self.v_info.get(&a)?;
        let (oi_b, sh_b) = self.v_info.get(&b)?;
        let tol = self.shift_tol();

        let mut matches: Vec<(u32, u32, [f64; 3])> = Vec::new();
        for &(ua, sha) in &self.orbits[*oi_a] {
            let delta = sub3(sha, *sh_a);
            let want_b = add3(*sh_b, delta);
            let mut best_b: Option<(f64, u32, [f64; 3])> = None;
            for &(ub, shb) in &self.orbits[*oi_b] {
                let d = dist3(shb, want_b);
                if d <= tol && best_b.is_none_or(|(bd, bb, _)| d < bd || (d == bd && ub < bb)) {
                    best_b = Some((d, ub, shb));
                }
            }
            if let Some((_, ub, _)) = best_b {
                if ua != ub && set.contains(&sorted_edge(ua, ub)) {
                    matches.push((ua, ub, delta));
                }
            }
        }
        if matches.len() < 2 {
            return None;
        }
        // Choose canonical representative with smallest sorted key; orient rep edge `u_rep < v_rep`,
        // flipping every sibling direction in lockstep so directional endpoints stay aligned across orbits.
        let mut rep_idx = 0usize;
        for i in 1..matches.len() {
            let k_cur = sorted_edge(matches[i].0, matches[i].1);
            let k_best = sorted_edge(matches[rep_idx].0, matches[rep_idx].1);
            if k_cur < k_best {
                rep_idx = i;
            }
        }
        let need_flip = matches[rep_idx].0 > matches[rep_idx].1;
        if need_flip {
            for item in &mut matches {
                std::mem::swap(&mut item.0, &mut item.1);
            }
        }
        matches.sort_by_key(|&(u, v, _)| (sorted_edge(u, v), u, v));
        matches.dedup_by_key(|item| (item.0, item.1));
        if matches.len() < 2 {
            return None;
        }
        let rep_sh = matches[0].2;
        for item in &mut matches {
            item.2 = sub3(item.2, rep_sh);
        }
        Some(matches)
    }

    /// Registers a brand-new vertex orbit from `[(v_i, shift_from_rep)]` (sorted by `v_i`).
    pub(super) fn register_vertex_orbit(&mut self, mut members: Vec<(u32, [f64; 3])>) {
        if members.len() < 2 {
            return;
        }
        members.sort_by_key(|&(v, _)| v);
        members.dedup_by_key(|m| m.0);
        if members.len() < 2 {
            return;
        }
        let root_sh = members[0].1;
        let oi = self.orbits.len();
        for (v, sh) in &mut members {
            *sh = sub3(*sh, root_sh);
            self.v_info.insert(*v, (oi, *sh));
        }
        self.orbits.push(members);
    }

    /// Synchronizes all periodic planar patch triangulations in `tris` by selecting a canonical
    /// representative patch per orbit, optionally applying 2D Lawson flips to the representative,
    /// and mapping its exact triangle connectivity onto all image patches in the orbit.
    pub(super) fn sync_periodic_patches(
        &self,
        tris: &mut Vec<PlcTri3>,
        pts: &[[f64; 3]],
        creases: &[PlcCrease3],
        apply_lawson_on_rep: bool,
    ) {
        if self.is_empty() || tris.is_empty() {
            return;
        }
        let feature_edges = classify_feature_edges(pts, tris, creases);
        let patches = build_periodic_patch_descriptors(tris, pts, &feature_edges, self);
        let patch_orbits = group_periodic_patches(&patches, self);
        if patch_orbits.is_empty() {
            return;
        }

        let mut replace_slots: BTreeMap<usize, Vec<PlcTri3>> = BTreeMap::new();
        for orbit in patch_orbits {
            if orbit.len() < 2 {
                continue;
            }
            let rep_idx = orbit[0].0;
            let mut rep_tris = patches[rep_idx].tris.clone();
            if apply_lawson_on_rep && rep_tris.len() >= 2 {
                lawson_flip_plc_tris(&mut rep_tris, pts);
            }
            replace_slots.insert(rep_idx, rep_tris.clone());
            for &(img_idx, shift_from_rep) in orbit.iter().skip(1) {
                let p_img = &patches[img_idx];
                if let Some(mapped) = map_patch_tris(&rep_tris, p_img, shift_from_rep, pts, self) {
                    replace_slots.insert(img_idx, mapped);
                }
            }
        }

        if replace_slots.is_empty() {
            return;
        }
        let mut drop_mask = vec![false; tris.len()];
        for &pi in replace_slots.keys() {
            for &ti in &patches[pi].tri_indices {
                drop_mask[ti] = true;
            }
        }
        let mut next_tris = Vec::with_capacity(tris.len());
        for (ti, &t) in tris.iter().enumerate() {
            if !drop_mask[ti] {
                next_tris.push(t);
            }
        }
        for (_, mapped) in replace_slots {
            next_tris.extend(mapped);
        }
        *tris = next_tris;
    }

    /// Finds periodic patch orbits over `pending_patches` (each patch is a vector of `PlcTri3`).
    /// Returns a list of patch-orbit groups `Vec<(patch_idx, shift_from_rep)>`.
    pub(super) fn group_pending_patch_orbits(
        &self,
        pending_patches: &[Vec<PlcTri3>],
        pts: &[[f64; 3]],
    ) -> Vec<Vec<(usize, [f64; 3])>> {
        if self.is_empty() || pending_patches.is_empty() {
            return Vec::new();
        }
        let mut patches = Vec::new();
        let mut orig_idx_map = Vec::new();
        for (pi, p_tris) in pending_patches.iter().enumerate() {
            if p_tris.is_empty() || !p_tris.iter().all(|t| self.is_periodic_face(t.face_id)) {
                continue;
            }
            if let Some(desc) = describe_patch(p_tris, Vec::new(), pts, None) {
                orig_idx_map.push(pi);
                patches.push(desc);
            }
        }
        let grouped = group_periodic_patches(&patches, self);
        grouped
            .into_iter()
            .map(|grp| {
                grp.into_iter()
                    .map(|(local_i, sh)| (orig_idx_map[local_i], sh))
                    .collect()
            })
            .collect()
    }
}

fn compute_diag(pts: &[[f64; 3]]) -> f64 {
    if pts.is_empty() {
        return 1.0;
    }
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in pts {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    dist3(lo, hi).max(1e-30)
}

#[derive(Clone)]
struct PatchDesc {
    tri_indices: Vec<usize>,
    tris: Vec<PlcTri3>,
    verts: BTreeSet<u32>,
    bnd_edges: BTreeSet<[u32; 2]>,
    area: f64,
    normal: [f64; 3],
    template: PlcTri3,
}

fn describe_patch(
    patch_tris: &[PlcTri3],
    tri_indices: Vec<usize>,
    pts: &[[f64; 3]],
    feature_edges: Option<&BTreeSet<[u32; 2]>>,
) -> Option<PatchDesc> {
    if patch_tris.is_empty() {
        return None;
    }
    let mut verts = BTreeSet::new();
    let mut edge_counts: BTreeMap<[u32; 2], usize> = BTreeMap::new();
    let mut n_sum = [0.0f64; 3];
    let mut area = 0.0f64;
    for &t in patch_tris {
        verts.extend(t.v.iter().copied());
        let n = cross3(
            sub3(pts[t.v[1] as usize], pts[t.v[0] as usize]),
            sub3(pts[t.v[2] as usize], pts[t.v[0] as usize]),
        );
        let nl = dot3(n, n).sqrt();
        area += 0.5 * nl;
        n_sum = add3(n_sum, n);
        for ek in [
            sorted_edge(t.v[0], t.v[1]),
            sorted_edge(t.v[1], t.v[2]),
            sorted_edge(t.v[2], t.v[0]),
        ] {
            *edge_counts.entry(ek).or_insert(0) += 1;
        }
    }
    let n_len = dot3(n_sum, n_sum).sqrt();
    if !(n_len > 1e-300 && area > 0.0) {
        return None;
    }
    let normal = [n_sum[0] / n_len, n_sum[1] / n_len, n_sum[2] / n_len];
    let mut bnd_edges = BTreeSet::new();
    for (ek, cnt) in edge_counts {
        if cnt != 2 || feature_edges.is_some_and(|fe| fe.contains(&ek)) {
            bnd_edges.insert(ek);
        }
    }
    Some(PatchDesc {
        tri_indices,
        tris: patch_tris.to_vec(),
        verts,
        bnd_edges,
        area,
        normal,
        template: patch_tris[0],
    })
}

fn build_periodic_patch_descriptors(
    tris: &[PlcTri3],
    pts: &[[f64; 3]],
    feature_edges: &BTreeSet<[u32; 2]>,
    orbits: &PeriodicOrbits3,
) -> Vec<PatchDesc> {
    let mut edge_to_tris: BTreeMap<[u32; 2], Vec<usize>> = BTreeMap::new();
    let mut tri_normals: Vec<[f64; 3]> = Vec::with_capacity(tris.len());
    for (ti, t) in tris.iter().enumerate() {
        let n = cross3(
            sub3(pts[t.v[1] as usize], pts[t.v[0] as usize]),
            sub3(pts[t.v[2] as usize], pts[t.v[0] as usize]),
        );
        let nl = dot3(n, n).sqrt();
        tri_normals.push(if nl > 1e-300 {
            [n[0] / nl, n[1] / nl, n[2] / nl]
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
    let mut visited = vec![false; tris.len()];
    let mut out = Vec::new();
    for start in 0..tris.len() {
        if visited[start] || !orbits.is_periodic_face(tris[start].face_id) {
            continue;
        }
        visited[start] = true;
        let mut comp_idx = Vec::new();
        let mut comp_tris = Vec::new();
        let mut q = VecDeque::from([start]);
        while let Some(ti) = q.pop_front() {
            comp_idx.push(ti);
            let t = tris[ti];
            comp_tris.push(t);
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
                let tn = tris[nb];
                let same_meta = t.face_id == tn.face_id
                    && t.surface_id == tn.surface_id
                    && t.region_pos == tn.region_pos
                    && t.region_neg == tn.region_neg
                    && t.is_sheet == tn.is_sheet;
                if same_meta && dot3(tri_normals[ti], tri_normals[nb]) > 1.0 - 1e-6 {
                    visited[nb] = true;
                    q.push_back(nb);
                }
            }
        }
        if let Some(desc) = describe_patch(&comp_tris, comp_idx, pts, Some(feature_edges)) {
            out.push(desc);
        }
    }
    out
}

fn match_patch_shift(p: &PatchDesc, q: &PatchDesc, orbits: &PeriodicOrbits3) -> Option<[f64; 3]> {
    if p.template.is_sheet != q.template.is_sheet
        || p.verts.len() != q.verts.len()
        || p.bnd_edges.len() != q.bnd_edges.len()
        || (p.area - q.area).abs() > 1e-3 * (p.area + q.area)
        || dot3(p.normal, q.normal).abs() < 1.0 - 1e-4
    {
        return None;
    }
    let &v0 = p.verts.first()?;
    let cand_orbits = orbits.vertex_orbit_shifts(v0)?;
    for &(u0, shift) in &cand_orbits {
        if !q.verts.contains(&u0) || dot3(shift, shift) <= 0.0 {
            continue;
        }
        let mut mapped_verts: BTreeMap<u32, u32> = BTreeMap::new();
        let mut all_v = true;
        for &v in &p.verts {
            let Some(mv) = orbits.map_vertex_shift(v, shift) else {
                all_v = false;
                break;
            };
            if !q.verts.contains(&mv) {
                all_v = false;
                break;
            }
            mapped_verts.insert(v, mv);
        }
        if !all_v || mapped_verts.len() != q.verts.len() {
            continue;
        }
        let all_e = p.bnd_edges.iter().all(|&[ea, eb]| {
            let ma = mapped_verts[&ea];
            let mb = mapped_verts[&eb];
            q.bnd_edges.contains(&sorted_edge(ma, mb))
        });
        if all_e {
            return Some(shift);
        }
    }
    None
}

fn group_periodic_patches(
    patches: &[PatchDesc],
    orbits: &PeriodicOrbits3,
) -> Vec<Vec<(usize, [f64; 3])>> {
    let n = patches.len();
    let mut visited = vec![false; n];
    let mut adj: Vec<Vec<(usize, [f64; 3])>> = vec![Vec::new(); n];
    for i in 0..n {
        for j in (i + 1)..n {
            if let Some(sh) = match_patch_shift(&patches[i], &patches[j], orbits) {
                adj[i].push((j, sh));
                adj[j].push((i, neg3(sh)));
            }
        }
    }
    let mut groups = Vec::new();
    for start in 0..n {
        if visited[start] || adj[start].is_empty() {
            continue;
        }
        visited[start] = true;
        let mut comp = vec![(start, [0.0; 3])];
        let mut q = VecDeque::from([(start, [0.0; 3])]);
        while let Some((cur, sh_cur)) = q.pop_front() {
            for &(nb, step) in &adj[cur] {
                if !visited[nb] {
                    visited[nb] = true;
                    let sh_nb = add3(sh_cur, step);
                    comp.push((nb, sh_nb));
                    q.push_back((nb, sh_nb));
                }
            }
        }
        if comp.len() >= 2 {
            comp.sort_by_key(|&(idx, _)| idx);
            let rep_sh = comp[0].1;
            for item in &mut comp {
                item.1 = sub3(item.1, rep_sh);
            }
            groups.push(comp);
        }
    }
    groups
}

/// Projects representative triangles `rep_tris` onto image patch `img` using `shift_from_rep`,
/// preserving `img`'s outward surface normal and region/face metadata.
fn map_patch_tris(
    rep_tris: &[PlcTri3],
    img: &PatchDesc,
    shift_from_rep: [f64; 3],
    pts: &[[f64; 3]],
    orbits: &PeriodicOrbits3,
) -> Option<Vec<PlcTri3>> {
    let mut out = Vec::with_capacity(rep_tris.len());
    for &rt in rep_tris {
        let mut v = [
            orbits.map_vertex_shift(rt.v[0], shift_from_rep)?,
            orbits.map_vertex_shift(rt.v[1], shift_from_rep)?,
            orbits.map_vertex_shift(rt.v[2], shift_from_rep)?,
        ];
        let tn = cross3(
            sub3(pts[v[1] as usize], pts[v[0] as usize]),
            sub3(pts[v[2] as usize], pts[v[0] as usize]),
        );
        if dot3(tn, img.normal) < 0.0 {
            v.swap(1, 2);
        }
        out.push(PlcTri3 { v, ..img.template });
    }
    Some(out)
}

/// Pre-Stage periodic PLC preparation:
/// 1. Transfers any boundary or interior vertices between paired periodic faces by splitting hit
///    edges (across all incident tris/creases) and interior triangles until fixed point.
/// 2. Builds transitive [`PeriodicOrbits3`] across 1D/2D/oblique/hexagonal/3D Bravais lattices and
///    canonicalizes image coordinates `pts[m] = pts[root] + shift`.
/// 3. Synchronizes surface triangulations across every periodic patch orbit (`Lawson`-flipped on
///    each orbit's canonical representative and copied verbatim by bijection onto every image face).
pub(super) fn pre_stage_sync_periodic(
    pts: &mut Vec<[f64; 3]>,
    tris: &mut Vec<PlcTri3>,
    creases: &mut Vec<PlcCrease3>,
    pairs: &[PeriodicFacePair3],
) -> PeriodicOrbits3 {
    if pairs.is_empty() || pts.is_empty() || tris.is_empty() {
        return PeriodicOrbits3::default();
    }

    // Step A: Overlay boundary & interior vertices across every periodic face pair until fixed point.
    overlay_periodic_face_vertices(pts, tris, creases, pairs);

    // Step B: Build transitive lattice orbits & canonicalize positions `p[m] = p[root] + shift`.
    let orbits = PeriodicOrbits3::build(pts, tris, pairs);

    // Step C: Canonicalize initial surface triangulation diagonally & topologically per patch orbit.
    orbits.sync_periodic_patches(tris, pts, creases, true);

    orbits
}

fn overlay_periodic_face_vertices(
    pts: &mut Vec<[f64; 3]>,
    tris: &mut Vec<PlcTri3>,
    creases: &mut Vec<PlcCrease3>,
    pairs: &[PeriodicFacePair3],
) {
    let diag = compute_diag(pts);
    let max_verts = pts.len().saturating_mul(8).saturating_add(512);

    'outer: for _pass in 0..max_verts {
        if pts.len() >= max_verts {
            break;
        }
        for pair in pairs {
            let t_len = dot3(pair.translation, pair.translation).sqrt();
            if pair.faces_a.is_empty() || pair.faces_b.is_empty() || !(t_len > 0.0) {
                continue;
            }
            for (src_faces, dst_faces, shift) in [
                (&pair.faces_a, &pair.faces_b, pair.translation),
                (&pair.faces_b, &pair.faces_a, neg3(pair.translation)),
            ] {
                let src_set: BTreeSet<u32> = src_faces.iter().copied().collect();
                let dst_set: BTreeSet<u32> = dst_faces.iter().copied().collect();

                let mut src_verts = BTreeSet::new();
                let mut dst_tris = Vec::new();
                let mut dst_verts = BTreeSet::new();
                let mut dst_edges = BTreeSet::new();
                for (ti, t) in tris.iter().enumerate() {
                    if src_set.contains(&t.face_id) {
                        src_verts.extend(t.v.iter().copied());
                    }
                    if dst_set.contains(&t.face_id) {
                        dst_tris.push(ti);
                        dst_verts.extend(t.v.iter().copied());
                        dst_edges.insert(sorted_edge(t.v[0], t.v[1]));
                        dst_edges.insert(sorted_edge(t.v[1], t.v[2]));
                        dst_edges.insert(sorted_edge(t.v[2], t.v[0]));
                    }
                }
                if src_verts.is_empty() || dst_verts.is_empty() {
                    continue;
                }
                let mut min_edge = f64::INFINITY;
                for &ek in &dst_edges {
                    let d = dist3(pts[ek[0] as usize], pts[ek[1] as usize]);
                    if d > 1e-14 * diag {
                        min_edge = min_edge.min(d);
                    }
                }
                let tol_v = if min_edge.is_finite() {
                    (1e-5 * diag).min(0.1 * min_edge).max(1e-13 * diag)
                } else {
                    (1e-5 * diag).max(1e-14)
                };
                let tol_edge = (0.5 * tol_v).min((1e-6 * diag).max(1e-13 * diag));

                for &sv in &src_verts {
                    let q = add3(pts[sv as usize], shift);
                    if dst_verts
                        .iter()
                        .any(|&dv| dist3(pts[dv as usize], q) <= tol_v)
                    {
                        continue;
                    }
                    // 1. Check strict hit on any edge of `dst_tris`.
                    let mut hit_edge: Option<(f64, [u32; 2])> = None;
                    for &ek in &dst_edges {
                        let pa = pts[ek[0] as usize];
                        let pb = pts[ek[1] as usize];
                        let ab = sub3(pb, pa);
                        let l2 = dot3(ab, ab);
                        if l2 <= 1e-300 {
                            continue;
                        }
                        let t_param = dot3(sub3(q, pa), ab) / l2;
                        if !(t_param > 0.0 && t_param < 1.0) {
                            continue;
                        }
                        let proj = add3(pa, [t_param * ab[0], t_param * ab[1], t_param * ab[2]]);
                        let d_perp = dist3(q, proj);
                        if d_perp <= tol_edge
                            && dist3(q, pa) > tol_v
                            && dist3(q, pb) > tol_v
                            && hit_edge.is_none_or(|(bd, _)| d_perp < bd)
                        {
                            hit_edge = Some((d_perp, ek));
                        }
                    }
                    if let Some((_, ek)) = hit_edge {
                        let mv = pts.len() as u32;
                        pts.push(q);
                        let mut next_tris = Vec::with_capacity(tris.len() + 4);
                        for &t in tris.iter() {
                            if let Some(subs) =
                                super::recovery::split_tri_along_edge(t, ek[0], ek[1], mv)
                            {
                                next_tris.push(subs[0]);
                                next_tris.push(subs[1]);
                            } else {
                                next_tris.push(t);
                            }
                        }
                        *tris = next_tris;
                        let mut next_creases = Vec::with_capacity(creases.len() + 2);
                        for &cr in creases.iter() {
                            if sorted_edge(cr.v[0], cr.v[1]) == ek {
                                next_creases.push(PlcCrease3 {
                                    v: [cr.v[0], mv],
                                    ..cr
                                });
                                next_creases.push(PlcCrease3 {
                                    v: [mv, cr.v[1]],
                                    ..cr
                                });
                            } else {
                                next_creases.push(cr);
                            }
                        }
                        *creases = next_creases;
                        continue 'outer;
                    }

                    // 2. Check strict hit inside any triangle of `dst_tris`.
                    let mut hit_tri: Option<(f64, usize)> = None;
                    for &ti in &dst_tris {
                        let t = tris[ti];
                        let pa = pts[t.v[0] as usize];
                        let pb = pts[t.v[1] as usize];
                        let pc = pts[t.v[2] as usize];
                        let ab = sub3(pb, pa);
                        let ac = sub3(pc, pa);
                        let n = cross3(ab, ac);
                        let n_len = dot3(n, n).sqrt();
                        if n_len <= 1e-300 {
                            continue;
                        }
                        let nu = [n[0] / n_len, n[1] / n_len, n[2] / n_len];
                        let signed_d = dot3(sub3(q, pa), nu);
                        let d_plane = signed_d.abs();
                        if d_plane > tol_edge {
                            continue;
                        }
                        let qp = sub3(q, [signed_d * nu[0], signed_d * nu[1], signed_d * nu[2]]);
                        // Compute barycentric areas wrt triangle normal `nu`.
                        let a0 = dot3(cross3(sub3(pb, qp), sub3(pc, qp)), nu) / n_len;
                        let a1 = dot3(cross3(sub3(pc, qp), sub3(pa, qp)), nu) / n_len;
                        let a2 = dot3(cross3(sub3(pa, qp), sub3(pb, qp)), nu) / n_len;
                        let min_b = a0.min(a1).min(a2);
                        if min_b > 1e-5
                            && dist3(q, pa) > tol_v
                            && dist3(q, pb) > tol_v
                            && dist3(q, pc) > tol_v
                            && hit_tri.is_none_or(|(bd, _)| d_plane < bd)
                        {
                            hit_tri = Some((d_plane, ti));
                        }
                    }
                    if let Some((_, ti)) = hit_tri {
                        let t = tris[ti];
                        let mv = pts.len() as u32;
                        pts.push(q);
                        tris[ti] = PlcTri3 {
                            v: [t.v[0], t.v[1], mv],
                            ..t
                        };
                        tris.push(PlcTri3 {
                            v: [t.v[1], t.v[2], mv],
                            ..t
                        });
                        tris.push(PlcTri3 {
                            v: [t.v[2], t.v[0], mv],
                            ..t
                        });
                        continue 'outer;
                    }
                }
            }
        }
        break;
    }
}

/// Validates that every periodic triangle `(face_id in orbits.periodic_face_ids)` maps
/// 1-to-1 as sorted vertex triples modulo the patch orbit shift.
#[allow(dead_code)]
pub(super) fn verify_tris_congruent(
    tris: &[PlcTri3],
    pts: &[[f64; 3]],
    orbits: &PeriodicOrbits3,
) -> Result<(), String> {
    if orbits.is_empty() {
        return Ok(());
    }
    let groups: Vec<Vec<PlcTri3>> = {
        let mut by_face: BTreeMap<u32, Vec<PlcTri3>> = BTreeMap::new();
        for &t in tris {
            if orbits.is_periodic_face(t.face_id) {
                by_face.entry(t.face_id).or_default().push(t);
            }
        }
        by_face.into_values().collect()
    };
    let patch_orbits = orbits.group_pending_patch_orbits(&groups, pts);
    for grp in patch_orbits {
        let rep = &groups[grp[0].0];
        let rep_keys: BTreeSet<[u32; 3]> = rep
            .iter()
            .map(|t| sorted_face(t.v[0], t.v[1], t.v[2]))
            .collect();
        for &(idx, shift) in grp.iter().skip(1) {
            let img = &groups[idx];
            let img_keys: BTreeSet<[u32; 3]> = img
                .iter()
                .map(|t| sorted_face(t.v[0], t.v[1], t.v[2]))
                .collect();
            if rep_keys.len() != img_keys.len() {
                return Err(format!(
                    "periodic patch {} tris {} != rep tris {}",
                    idx,
                    img_keys.len(),
                    rep_keys.len()
                ));
            }
            for t in rep {
                let mut mv = [0u32; 3];
                for k in 0..3 {
                    mv[k] = orbits.map_vertex_shift(t.v[k], shift).ok_or_else(|| {
                        format!(
                            "missing orbit mapping for vertex {} under {:?}",
                            t.v[k], shift
                        )
                    })?;
                }
                let mk = sorted_face(mv[0], mv[1], mv[2]);
                if !img_keys.contains(&mk) {
                    return Err(format!(
                        "missing mapped periodic face {:?} in image patch {}",
                        mk, idx
                    ));
                }
            }
        }
    }
    Ok(())
}
