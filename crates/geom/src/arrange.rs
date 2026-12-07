// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! The planar arrangement: all primitive boundary pieces are interned onto shared curves, split at every crossing and
//! touching point, identical pieces merge (keeping every origin), each piece is classified on both sides with the painter rule
//! (owners decide their own side from orientation; other primitives are sampled at the piece midpoint, which cannot lie on
//! their boundary after the split), pieces with the same region on both sides vanish, collinear leftovers are re-merged,
//! and the surviving pieces become the edges of the region complex with their loops.
//!
//! Global vertex clustering uses `tol = 1e-9 * L` for deterministic snapping, while feature/segment/clearance refusal checks
//! scale dimensionlessly with local primitive/segment geometry (clamped above `2 * tol` and IEEE-754 coordinate precision) so
//! nanoscale features (such as 100–250 nm Josephson junctions on a 10 mm chip) arrange cleanly without false refusals.

use crate::complex::*;
use crate::curve::*;
use crate::error::{GeomError, GeomResult};
use crate::math::*;
use crate::model::{NameScheme, RegionKind};
use crate::predicates::orient2d;
use crate::prim::*;
use crate::scene::{Cache, RegionX, Scene};
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

/// Width of the "undecidable" band around a local or global tolerance, in units of `tol`.
pub const GRAZE_K: f64 = 64.0;

/// Raw curve-curve intersection of two pieces (cached by the content hash of both).
#[derive(Debug, Default, Clone)]
pub struct PairRes {
    pub hits: Vec<V2>,
    pub graze: Vec<V2>,
    pub near: bool,
}

struct Seg {
    cid: u32,
    a: f64,
    b: f64,
    in_left: bool,
    prim: u32,
    role: u32,
    closed: bool,
    bb: Aabb,
    raw_len: f64,
    local_band: f64,
    va: u32,
    vb: u32,
    h: u64,
}

#[derive(Clone, Debug, PartialEq)]
struct Owner {
    prim: u32,
    role: u32,
    in_left: bool,
    /// position of the piece along its originating segment, in `[0, 1)`: continuous in the parameters
    frac: f64,
}

struct Sub {
    cid: u32,
    t0: f64,
    t1: f64,
    v0: u32,
    v1: u32,
    owners: Vec<Owner>,
}

struct KEdge {
    cid: u32,
    t0: f64,
    t1: f64,
    v0: u32,
    v1: u32,
    left: Option<usize>,
    right: Option<usize>,
    owners: Vec<Owner>,
    sheets: Vec<usize>,
    imprints: Vec<usize>,
    split_wire_for: Option<usize>,
}

const LINE_THETA_STEP: f64 = 1e-4;

struct Curves {
    list: Vec<Curve>,
    tol: f64,
    center: V2,
    line_ids: Vec<u32>,
    line_grid: BTreeMap<(i64, i64), Vec<u32>>,
    circle_grid: BTreeMap<(i64, i64, i64), Vec<u32>>,
    ellipse_grid: BTreeMap<(i64, i64, i64), Vec<u32>>,
    bezier_grid: BTreeMap<(i64, i64), Vec<u32>>,
}

impl Curves {
    fn new(tol: f64, center: V2) -> Self {
        Self {
            list: Vec::new(),
            tol,
            center,
            line_ids: Vec::new(),
            line_grid: BTreeMap::new(),
            circle_grid: BTreeMap::new(),
            ellipse_grid: BTreeMap::new(),
            bezier_grid: BTreeMap::new(),
        }
    }

    fn add(&mut self, c: Curve) -> u32 {
        let tol = self.tol;
        let step = (4.0 * tol).max(1e-30);
        match &c {
            Curve::Circle { c: c2, r: r2 } => {
                let (kx, ky, kr) =
                    ((c2[0] / step).floor() as i64, (c2[1] / step).floor() as i64, (*r2 / step).floor() as i64);
                let mut best: Option<u32> = None;
                for dx in -1..=1 {
                    for dy in -1..=1 {
                        for dr in -1..=1 {
                            if let Some(bucket) = self.circle_grid.get(&(kx + dx, ky + dy, kr + dr)) {
                                for &id in bucket {
                                    if best.is_some_and(|b| id >= b) {
                                        continue;
                                    }
                                    if let Curve::Circle { c: c1, r: r1 } = &self.list[id as usize] {
                                        if dist2(*c1, *c2) <= tol && (r1 - r2).abs() <= tol {
                                            best = Some(id);
                                        }
                                    }
                                }
                            }
                            if let Some(bucket) = self.ellipse_grid.get(&(kx + dx, ky + dy, kr + dr)) {
                                for &id in bucket {
                                    if best.is_some_and(|b| id >= b) {
                                        continue;
                                    }
                                    if let Curve::Ellipse { c: c1, a: a1, b: b1, .. } = &self.list[id as usize] {
                                        if dist2(*c1, *c2) <= tol && (a1 - r2).abs() <= tol && (b1 - r2).abs() <= tol {
                                            best = Some(id);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                if let Some(id) = best {
                    return id;
                }
                self.list.push(c);
                let id = (self.list.len() - 1) as u32;
                self.circle_grid.entry((kx, ky, kr)).or_default().push(id);
                id
            }
            Curve::Ellipse { c: c2, a: a2, b: b2, phi: p2 } => {
                let (kx, ky, ka) =
                    ((c2[0] / step).floor() as i64, (c2[1] / step).floor() as i64, (*a2 / step).floor() as i64);
                let mut best: Option<u32> = None;
                for dx in -1..=1 {
                    for dy in -1..=1 {
                        for da in -1..=1 {
                            if (a2 - b2).abs() <= tol {
                                if let Some(bucket) = self.circle_grid.get(&(kx + dx, ky + dy, ka + da)) {
                                    for &id in bucket {
                                        if best.is_some_and(|b| id >= b) {
                                            continue;
                                        }
                                        if let Curve::Circle { c: c1, r: r1 } = &self.list[id as usize] {
                                            if dist2(*c1, *c2) <= tol
                                                && (a2 - r1).abs() <= tol
                                                && (b2 - r1).abs() <= tol
                                            {
                                                best = Some(id);
                                            }
                                        }
                                    }
                                }
                            }
                            if let Some(bucket) = self.ellipse_grid.get(&(kx + dx, ky + dy, ka + da)) {
                                for &id in bucket {
                                    if best.is_some_and(|b| id >= b) {
                                        continue;
                                    }
                                    if let Curve::Ellipse { c: c1, a: a1, b: b1, phi: p1 } = &self.list[id as usize] {
                                        if dist2(*c1, *c2) <= tol
                                            && (a1 - a2).abs() <= tol
                                            && (b1 - b2).abs() <= tol
                                            && (a1 - b1) * (p1 - p2).sin().abs() <= tol
                                        {
                                            best = Some(id);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                if let Some(id) = best {
                    return id;
                }
                self.list.push(c);
                let id = (self.list.len() - 1) as u32;
                self.ellipse_grid.entry((kx, ky, ka)).or_default().push(id);
                id
            }
            Curve::Line { .. } | Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. } => {
                self.list.push(c);
                (self.list.len() - 1) as u32
            }
        }
    }

    /// Interns a quadratic or cubic Bézier curve, matching existing forward or reversed control polygons within `tol`
    /// while keeping newly inserted curves in their primary owner's forward orientation (`rev = false`).
    fn bezier(&mut self, c: Curve) -> (u32, bool) {
        let tol = self.tol;
        let step = (4.0 * tol).max(1e-30);
        let p_first = c.eval(0.0);
        let p_last = c.eval(1.0);
        let cell = |p: V2| ((p[0] / step).floor() as i64, (p[1] / step).floor() as i64);
        let (kx, ky) = cell(p_first);
        let mut best: Option<(u32, bool)> = None;
        for dx in -1..=1 {
            for dy in -1..=1 {
                if let Some(bucket) = self.bezier_grid.get(&(kx + dx, ky + dy)) {
                    for &id in bucket {
                        if best.is_some_and(|(b, _)| id >= b) {
                            continue;
                        }
                        match (&self.list[id as usize], &c) {
                            (
                                Curve::QuadraticBezier { p0: q0, p1: q1, p2: q2 },
                                Curve::QuadraticBezier { p0, p1, p2 },
                            ) => {
                                if dist2(*p0, *q0) <= tol && dist2(*p1, *q1) <= tol && dist2(*p2, *q2) <= tol {
                                    best = Some((id, false));
                                } else if dist2(*p0, *q2) <= tol && dist2(*p1, *q1) <= tol && dist2(*p2, *q0) <= tol {
                                    best = Some((id, true));
                                }
                            }
                            (
                                Curve::CubicBezier { p0: q0, p1: q1, p2: q2, p3: q3 },
                                Curve::CubicBezier { p0, p1, p2, p3 },
                            ) => {
                                if dist2(*p0, *q0) <= tol
                                    && dist2(*p1, *q1) <= tol
                                    && dist2(*p2, *q2) <= tol
                                    && dist2(*p3, *q3) <= tol
                                {
                                    best = Some((id, false));
                                } else if dist2(*p0, *q3) <= tol
                                    && dist2(*p1, *q2) <= tol
                                    && dist2(*p2, *q1) <= tol
                                    && dist2(*p3, *q0) <= tol
                                {
                                    best = Some((id, true));
                                }
                            }
                            _ => {}
                        }
                    }
                }
            }
        }
        if let Some(res) = best {
            return res;
        }
        self.list.push(c);
        let id = (self.list.len() - 1) as u32;
        let c0 = cell(p_first);
        let c1 = cell(p_last);
        self.bezier_grid.entry(c0).or_default().push(id);
        if c1 != c0 {
            self.bezier_grid.entry(c1).or_default().push(id);
        }
        (id, false)
    }

    /// Interned line through `p`, `q`; the flag says that `p -> q` runs against the canonical direction.
    fn line(&mut self, p: V2, q: V2) -> (u32, bool) {
        let (c_cand, rev) = canonical_line(p, sub2(q, p));
        let Curve::Line { o: o_cand, d: d_cand } = c_cand else { unreachable!() };
        let len = dist2(p, q).max(self.tol);
        let r_p = dist2(p, self.center).max(dist2(q, self.center));
        let delta_theta = (2.01 * self.tol / len) + 1e-11;
        let delta_s = delta_theta * r_p + 1.01 * self.tol;
        let s_step = (16.0 * self.tol).max(1e-30);
        let theta = d_cand[1].atan2(d_cand[0]);
        let s_cand = orient2d(self.center, add2(self.center, d_cand), o_cand);
        let kt0 = ((theta - delta_theta) / LINE_THETA_STEP).floor() as i64;
        let kt1 = ((theta + delta_theta) / LINE_THETA_STEP).floor() as i64;
        let ks0 = ((s_cand - delta_s) / s_step).floor() as i64;
        let ks1 = ((s_cand + delta_s) / s_step).floor() as i64;

        let line_contains_both = |o: V2, d: V2, tol: f64| -> bool {
            let o_end = add2(o, d);
            orient2d(o, o_end, p).abs() <= tol && orient2d(o, o_end, q).abs() <= tol
        };

        let mut best: Option<u32> = None;
        if (kt1 - kt0 + 1).saturating_mul(ks1 - ks0 + 1) <= 64 {
            for kt in kt0..=kt1 {
                for ks in ks0..=ks1 {
                    if let Some(bucket) = self.line_grid.get(&(kt, ks)) {
                        for &id in bucket {
                            if best.is_some_and(|b| id >= b) {
                                continue;
                            }
                            if let Curve::Line { o, d } = &self.list[id as usize] {
                                if line_contains_both(*o, *d, self.tol) {
                                    best = Some(id);
                                }
                            }
                        }
                    }
                }
            }
        } else {
            for &id in &self.line_ids {
                if let Curve::Line { o, d } = &self.list[id as usize] {
                    if line_contains_both(*o, *d, self.tol) {
                        best = Some(id);
                        break;
                    }
                }
            }
        }
        if let Some(id) = best {
            let Curve::Line { d, .. } = &self.list[id as usize] else { unreachable!() };
            return (id, dot2(sub2(q, p), *d) < 0.0);
        }
        self.list.push(c_cand);
        let id = (self.list.len() - 1) as u32;
        self.line_ids.push(id);
        let kt = (theta / LINE_THETA_STEP).floor() as i64;
        let ks = (s_cand / s_step).floor() as i64;
        self.line_grid.entry((kt, ks)).or_default().push(id);
        if d_cand[0].abs() <= 0.1 {
            let theta_opp = (-d_cand[1]).atan2(-d_cand[0]);
            let s_opp = -s_cand;
            let kt_opp = (theta_opp / LINE_THETA_STEP).floor() as i64;
            let ks_opp = (s_opp / s_step).floor() as i64;
            if (kt_opp, ks_opp) != (kt, ks) {
                self.line_grid.entry((kt_opp, ks_opp)).or_default().push(id);
            }
        }
        (id, rev)
    }
}

struct Dsu {
    parent: Vec<u32>,
    size: Vec<u32>,
}

impl Dsu {
    fn new(n: usize) -> Self {
        Self { parent: (0..n as u32).collect(), size: vec![1; n] }
    }
    fn find(&mut self, mut x: u32) -> u32 {
        while self.parent[x as usize] != x {
            let p = self.parent[x as usize];
            self.parent[x as usize] = self.parent[p as usize];
            x = p;
        }
        x
    }
    fn union(&mut self, a: u32, b: u32) {
        let (mut ra, mut rb) = (self.find(a), self.find(b));
        if ra == rb {
            return;
        }
        if self.size[ra as usize] < self.size[rb as usize] {
            std::mem::swap(&mut ra, &mut rb);
        }
        self.parent[rb as usize] = ra;
        self.size[ra as usize] += self.size[rb as usize];
    }
}

struct Verts {
    p: Vec<V2>,
    who: Vec<String>,
    v_band: Vec<f64>,
    tol: f64,
    band: f64,
}

impl Verts {
    fn new(tol: f64, band: f64) -> Self {
        Self { p: vec![], who: vec![], v_band: vec![], tol, band }
    }
    #[cfg_attr(not(test), allow(dead_code))]
    fn push_raw(&mut self, p: V2, who: &dyn Fn() -> String) -> u32 {
        self.push_raw_scaled(p, self.band, who)
    }
    fn push_raw_scaled(&mut self, p: V2, local_band: f64, who: &dyn Fn() -> String) -> u32 {
        self.p.push(p);
        self.who.push(who());
        self.v_band.push(local_band.min(self.band));
        (self.p.len() - 1) as u32
    }
    fn cell_with(p: V2, width: f64) -> (i64, i64) {
        ((p[0] / width).floor() as i64, (p[1] / width).floor() as i64)
    }
    /// Clusters raw vertices by union-find over `d <= tol`, rejects clusters whose diameter exceeds
    /// `band` (`64 * tol`) and near-miss vertex/centroid pairs within their local feature band, snaps every
    /// cluster to its deterministic canonical centroid, and returns the canonicalized `Verts` plus `raw_id -> cluster_id`.
    fn cluster(self) -> GeomResult<(Self, Vec<u32>)> {
        let n = self.p.len();
        if n == 0 {
            return Ok((Self { p: vec![], who: vec![], v_band: vec![], tol: self.tol, band: self.band }, vec![]));
        }
        let cell_w = (self.band * (1.0 + 1e-9)).max(1e-300);
        let mut grid: BTreeMap<(i64, i64), Vec<u32>> = BTreeMap::new();
        for (i, &pt) in self.p.iter().enumerate() {
            grid.entry(Self::cell_with(pt, cell_w)).or_default().push(i as u32);
        }
        let mut dsu = Dsu::new(n);
        for (i, &pi) in self.p.iter().enumerate() {
            let (cx, cy) = Self::cell_with(pi, cell_w);
            for dx in -1..=1 {
                for dy in -1..=1 {
                    if let Some(bucket) = grid.get(&(cx + dx, cy + dy)) {
                        for &j in bucket {
                            if (i as u32) < j && dist2(pi, self.p[j as usize]) <= self.tol {
                                dsu.union(i as u32, j);
                            }
                        }
                    }
                }
            }
        }
        let mut comp_map: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for i in 0..n {
            comp_map.entry(dsu.find(i as u32)).or_default().push(i);
        }
        struct Cluster {
            centroid: V2,
            who: String,
            cl_band: f64,
            members: Vec<usize>,
        }
        let mut clusters: Vec<Cluster> = Vec::with_capacity(comp_map.len());
        for (_root, members) in comp_map {
            // Check exact Euclidean diameter <= band (`64 * tol`).
            let mut bb = Aabb::EMPTY;
            let mut cl_band = self.band;
            for &m in &members {
                bb.grow(to3(self.p[m]));
                cl_band = cl_band.min(self.v_band[m]);
            }
            let bb_diag = norm2(sub2([bb.hi[0], bb.hi[1]], [bb.lo[0], bb.lo[1]]));
            if bb_diag > self.band || members.len() > 1 {
                let mut worst: Option<(f64, usize, usize)> = None;
                for (a_idx, &u) in members.iter().enumerate() {
                    for &v in &members[a_idx + 1..] {
                        let d = dist2(self.p[u], self.p[v]);
                        if d > self.band && worst.is_none_or(|w| d > w.0) {
                            worst = Some((d, u, v));
                        }
                    }
                }
                if let Some((d, u, v)) = worst {
                    return Err(GeomError(format!(
                        "{} and {} span a near-coincident vertex cluster of diameter {:.3e} m (> {:.1e} m = 64 tolerances): make vertices coincide cleanly or separate them",
                        self.who[u], self.who[v], d, self.band
                    )));
                }
            }
            // Deterministic order-independent centroid over sorted unique cluster coordinates.
            let mut uniq: Vec<V2> = members
                .iter()
                .map(|&m| {
                    let p = self.p[m];
                    [if p[0] == 0.0 { 0.0 } else { p[0] }, if p[1] == 0.0 { 0.0 } else { p[1] }]
                })
                .collect();
            uniq.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
            uniq.dedup_by(|a, b| a[0].to_bits() == b[0].to_bits() && a[1].to_bits() == b[1].to_bits());
            let (mut sx, mut sy) = (0.0, 0.0);
            for p in &uniq {
                sx += p[0];
                sy += p[1];
            }
            let inv = 1.0 / (uniq.len() as f64);
            let centroid = [sx * inv, sy * inv];
            let rep_who = members.iter().map(|&m| &self.who[m]).min().unwrap().clone();
            clusters.push(Cluster { centroid, who: rep_who, cl_band, members });
        }
        clusters.sort_by(|a, b| {
            a.centroid[0]
                .total_cmp(&b.centroid[0])
                .then(a.centroid[1].total_cmp(&b.centroid[1]))
                .then(a.who.cmp(&b.who))
        });

        // Assert minimum inter-cluster centroid separation > tol first, then reject pairs in `(tol, pair_band]`.
        let mut cgrid: BTreeMap<(i64, i64), Vec<usize>> = BTreeMap::new();
        for (ci, c) in clusters.iter().enumerate() {
            cgrid.entry(Self::cell_with(c.centroid, cell_w)).or_default().push(ci);
        }
        for (ci, ca) in clusters.iter().enumerate() {
            let (cx, cy) = Self::cell_with(ca.centroid, cell_w);
            for dx in -1..=1 {
                for dy in -1..=1 {
                    if let Some(bucket) = cgrid.get(&(cx + dx, cy + dy)) {
                        for &cj in bucket {
                            if ci < cj {
                                let d = dist2(ca.centroid, clusters[cj].centroid);
                                if d <= self.tol {
                                    return Err(GeomError(format!(
                                        "{} and {} have vertex cluster centroids only {:.3e} m apart (<= tolerance {:.1e} m), preventing a near-miss split",
                                        ca.who, clusters[cj].who, d, self.tol
                                    )));
                                }
                            }
                        }
                    }
                }
            }
        }
        // Reject raw points in distinct clusters that fall within `(tol, pair_band]`.
        for (i, &pi) in self.p.iter().enumerate() {
            let (cx, cy) = Self::cell_with(pi, cell_w);
            let ri = dsu.find(i as u32);
            for dx in -1..=1 {
                for dy in -1..=1 {
                    if let Some(bucket) = grid.get(&(cx + dx, cy + dy)) {
                        for &j in bucket {
                            if (i as u32) < j && ri != dsu.find(j) {
                                let d = dist2(pi, self.p[j as usize]);
                                let pair_band = self.v_band[i].min(self.v_band[j as usize]);
                                if d <= pair_band {
                                    return Err(GeomError(format!(
                                        "{} and {} have corners {:.3e} m apart, which is close to but not within the tolerance {:.1e} m: make them coincide or move them apart",
                                        self.who[i], self.who[j as usize], d, self.tol
                                    )));
                                }
                            }
                        }
                    }
                }
            }
        }
        for (ci, ca) in clusters.iter().enumerate() {
            let (cx, cy) = Self::cell_with(ca.centroid, cell_w);
            for dx in -1..=1 {
                for dy in -1..=1 {
                    if let Some(bucket) = cgrid.get(&(cx + dx, cy + dy)) {
                        for &cj in bucket {
                            if ci < cj {
                                let d = dist2(ca.centroid, clusters[cj].centroid);
                                let pair_band = ca.cl_band.min(clusters[cj].cl_band);
                                if d <= pair_band {
                                    return Err(GeomError(format!(
                                        "{} and {} have corners {:.3e} m apart, which is close to but not within the tolerance {:.1e} m: make them coincide or move them apart",
                                        ca.who, clusters[cj].who, d, self.tol
                                    )));
                                }
                            }
                        }
                    }
                }
            }
        }

        let mut remap = vec![0u32; n];
        let mut out_p = Vec::with_capacity(clusters.len());
        let mut out_who = Vec::with_capacity(clusters.len());
        let mut out_band = Vec::with_capacity(clusters.len());
        for (cid, cl) in clusters.into_iter().enumerate() {
            for m in cl.members {
                remap[m] = cid as u32;
            }
            out_p.push(cl.centroid);
            out_who.push(cl.who);
            out_band.push(cl.cl_band);
        }
        Ok((Self { p: out_p, who: out_who, v_band: out_band, tol: self.tol, band: self.band }, remap))
    }
}

fn snapped_param(c: &Curve, p: V2, t_ref: f64) -> f64 {
    if c.periodic() {
        let t = c.closest(p).0;
        t_ref + (t - t_ref + std::f64::consts::PI).rem_euclid(TAU) - std::f64::consts::PI
    } else if matches!(c, Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. }) {
        let mut t = t_ref.clamp(0.0, 1.0);
        for _ in 0..16 {
            let q = sub2(c.eval(t), p);
            let v = c.deriv(t);
            let a = c.deriv2(t);
            let f = dot2(q, v);
            let df = dot2(v, v) + dot2(q, a);
            if df.abs() <= 1e-30 {
                break;
            }
            let step = (f / df).clamp(-0.25, 0.25);
            t = (t - step).clamp(0.0, 1.0);
            if step.abs() <= 1e-15 {
                break;
            }
        }
        let (tg, qg) = c.closest(p);
        if dist2(c.eval(t), p) <= dist2(qg, p) + 1e-13 {
            t
        } else {
            tg
        }
    } else {
        c.closest(p).0
    }
}

fn speed(c: &Curve) -> f64 {
    match c {
        Curve::Line { .. } => 1.0,
        Curve::Circle { r, .. } => *r,
        Curve::Ellipse { b, .. } => *b,
        Curve::QuadraticBezier { p0, p1, p2 } => {
            let chord = dist2(*p0, *p2);
            let ctrl = dist2(*p0, *p1) + dist2(*p1, *p2);
            let v_end = norm2(c.deriv(0.0)).min(norm2(c.deriv(1.0)));
            v_end.max(0.1 * (chord + ctrl)).max(1e-30)
        }
        Curve::CubicBezier { p0, p1, p2, p3 } => {
            let chord = dist2(*p0, *p3);
            let ctrl = dist2(*p0, *p1) + dist2(*p1, *p2) + dist2(*p2, *p3);
            let v_end = norm2(c.deriv(0.0)).min(norm2(c.deriv(1.0)));
            v_end.max(0.1 * (chord + ctrl)).max(1e-30)
        }
    }
}

#[cfg(feature = "parallel")]
fn par_map<T: Send, R: Send>(items: Vec<T>, f: impl Fn(T) -> R + Sync + Send) -> Vec<R> {
    use rayon::prelude::*;
    items.into_par_iter().map(f).collect()
}
#[cfg(not(feature = "parallel"))]
fn par_map<T, R>(items: Vec<T>, f: impl Fn(T) -> R) -> Vec<R> {
    items.into_iter().map(f).collect()
}

type PairWork = (Curve, Curve, (f64, f64), (f64, f64), f64);

/// Builds the region complex of a scene.
pub fn arrange(scene: &Scene, cache: &mut Cache) -> GeomResult<Complex> {
    arrange_with(scene, cache, &|bit| scene.region_of(bit), &|| scene.regions.clone())
}

/// Classifier of a side: the region index (any numbering) for a set of inside bits, `None` for the void.
pub type Classify<'a> = &'a dyn Fn(&dyn Fn(usize) -> bool) -> Option<usize>;

/// The arrangement with a caller-supplied classifier (the layer stack uses composite classes for the common refinement);
/// `regions` is called once the classes are known and returns the region table the class indices refer to.
pub fn arrange_with(
    scene: &Scene,
    cache: &mut Cache,
    classify: Classify,
    regions: &dyn Fn() -> Vec<RegionX>,
) -> GeomResult<Complex> {
    let diag = scene.bounds.diagonal();
    if diag.is_nan() || diag <= 0.0 || !diag.is_finite() {
        return Err(GeomError("the model has no extent: no region has any area".into()));
    }
    let (tol, band) = (1e-9 * diag, GRAZE_K * 1e-9 * diag);
    let max_coord =
        scene
            .bounds
            .lo
            .iter()
            .chain(&scene.bounds.hi)
            .fold(0.0_f64, |m, v| if v.is_finite() { m.max(v.abs()) } else { m });
    let coord_eps = (64.0 * f64::EPSILON * max_coord).max(1e-300);
    // Minimum geometrically resolvable segment/feature floor given global vertex snap `tol` and IEEE-754 representation.
    let min_feature_floor = (2.0 * tol).max(coord_eps);

    let prims = &scene.prims;
    let prim_bands: Vec<f64> = prims
        .iter()
        .map(|p| {
            let pd = [p.bbox.hi[0] - p.bbox.lo[0], p.bbox.hi[1] - p.bbox.lo[1]];
            let p_diag = pd[0].max(0.0).hypot(pd[1].max(0.0));
            if p_diag > 0.0 {
                (GRAZE_K * 1e-9 * p_diag).min(band).max(min_feature_floor)
            } else {
                band
            }
        })
        .collect();

    let scene_center = {
        let c = scene.bounds.center();
        [c[0], c[1]]
    };
    let mut curves = Curves::new(tol, scene_center);
    let mut verts = Verts::new(tol, band);
    let pname =
        |pi: u32, role: u32| format!("{}.{}", prims[pi as usize].name, prims[pi as usize].segs[role as usize].role);

    // 1. boundary pieces with raw endpoint observations
    let mut segs: Vec<Seg> = vec![];
    for (pi, prim) in prims.iter().enumerate() {
        let p_band = prim_bands[pi];
        for (ri, ds) in prim.segs.iter().enumerate() {
            let (pi, ri) = (pi as u32, ri as u32);
            let who = || pname(pi, ri);
            let (cid, a, b, in_left, closed, ends);
            match &ds.geom {
                DGeom::Line { p0, p1 } => {
                    let seg_len = dist2(*p0, *p1);
                    if seg_len <= min_feature_floor {
                        return Err(GeomError(format!(
                            "{} is shorter than {:.1e} m: it has no usable length",
                            who(),
                            min_feature_floor
                        )));
                    }
                    let (id, rev) = curves.line(*p0, *p1);
                    let c = &curves.list[id as usize];
                    let (ta, tb) = (c.closest(*p0).0, c.closest(*p1).0);
                    let ends_ordered = if ta <= tb { (*p0, *p1) } else { (*p1, *p0) };
                    (cid, a, b, in_left, closed, ends) = (id, ta.min(tb), ta.max(tb), !rev, false, Some(ends_ordered));
                }
                DGeom::Arc { c, r, a0, sweep } => {
                    if *r * sweep.abs() <= min_feature_floor {
                        return Err(GeomError(format!(
                            "{} is shorter than {:.1e} m: it has no usable length",
                            who(),
                            min_feature_floor
                        )));
                    }
                    let id = curves.add(Curve::Circle { c: *c, r: *r });
                    let (a_lo, span, left) = if *sweep >= 0.0 {
                        (a0.rem_euclid(TAU), *sweep, true)
                    } else {
                        ((a0 + sweep).rem_euclid(TAU), -*sweep, false)
                    };
                    closed = span >= TAU - 1e-12;
                    let cv = &curves.list[id as usize];
                    ends = if closed { None } else { Some((cv.eval(a_lo), cv.eval(a_lo + span))) };
                    (cid, a, b, in_left) = (id, a_lo, a_lo + span, left);
                }
                DGeom::Ell { c, a: ea, b: eb, phi } => {
                    // Pass tol = 0.0 so semi-axis sweeps across a == b keep Curve::Ellipse provenance;
                    // Curves::add cross-checks circle_grid within `tol` if an Op::Circle coincides with it.
                    let id = curves.add(canonical_ellipse(*c, *ea, *eb, *phi, 0.0));
                    (cid, a, b, in_left, closed, ends) = (id, 0.0, TAU, true, true, None);
                }
                DGeom::EllArc { c, a: ea, b: eb, phi, a0, sweep } => {
                    let (cv_cand, t0, t1) = crate::prim::canonical_ellipse_range(*c, *ea, *eb, *phi, *a0, *sweep);
                    if cv_cand.length(t0, t1) <= min_feature_floor {
                        return Err(GeomError(format!(
                            "{} is shorter than {:.1e} m: it has no usable length",
                            who(),
                            min_feature_floor
                        )));
                    }
                    let id = curves.add(cv_cand);
                    let span = t1 - t0;
                    closed = span >= TAU - 1e-12;
                    let left = *sweep >= 0.0;
                    let cv = &curves.list[id as usize];
                    ends = if closed { None } else { Some((cv.eval(t0), cv.eval(t1))) };
                    (cid, a, b, in_left) = (id, t0, t1, left);
                }
                DGeom::QuadBezier { p0, p1, p2 } => {
                    let cv_cand = Curve::QuadraticBezier { p0: *p0, p1: *p1, p2: *p2 };
                    if cv_cand.length(0.0, 1.0) <= min_feature_floor {
                        return Err(GeomError(format!(
                            "{} is shorter than {:.1e} m: it has no usable length",
                            who(),
                            min_feature_floor
                        )));
                    }
                    let (id, rev) = curves.bezier(cv_cand);
                    let ends_ordered = if !rev { (*p0, *p2) } else { (*p2, *p0) };
                    (cid, a, b, in_left, closed, ends) = (id, 0.0, 1.0, !rev, false, Some(ends_ordered));
                }
                DGeom::CubicBezier { p0, p1, p2, p3 } => {
                    let cv_cand = Curve::CubicBezier { p0: *p0, p1: *p1, p2: *p2, p3: *p3 };
                    if cv_cand.length(0.0, 1.0) <= min_feature_floor {
                        return Err(GeomError(format!(
                            "{} is shorter than {:.1e} m: it has no usable length",
                            who(),
                            min_feature_floor
                        )));
                    }
                    let (id, rev) = curves.bezier(cv_cand);
                    let ends_ordered = if !rev { (*p0, *p3) } else { (*p3, *p0) };
                    (cid, a, b, in_left, closed, ends) = (id, 0.0, 1.0, !rev, false, Some(ends_ordered));
                }
            }
            let cv = &curves.list[cid as usize];
            let raw_len = cv.length(a, b);
            // Local refusal band for this segment: bounded by its primitive's local band and < 0.45 * segment length
            // so endpoints of a legitimate small segment never self-refuse as near-miss corners.
            let seg_band = p_band.min(0.45 * raw_len).max(min_feature_floor);
            let (va, vb) = match ends {
                Some((p, q)) => {
                    let v_band = if dist2(p, q) > tol { seg_band.min(0.45 * dist2(p, q)) } else { seg_band };
                    (verts.push_raw_scaled(p, v_band, &who), verts.push_raw_scaled(q, v_band, &who))
                }
                None => (0, 0),
            };
            let mut h = Hasher64::new();
            cv.hash_into(&mut h);
            h.f64(a).f64(b);
            let bb = cv.bbox(a, b).pad(band);
            segs.push(Seg {
                cid,
                a,
                b,
                in_left,
                prim: pi,
                role: ri,
                closed,
                bb,
                raw_len,
                local_band: seg_band,
                va,
                vb,
                h: h.finish(),
            });
        }
    }

    let is_open_wire: Vec<bool> =
        prims.iter().map(|p| matches!(p.shape, crate::prim::LShape::Polyline { .. })).collect();

    // Refuse degenerate zero-thickness / sub-snapping-tolerance sliver primitives (`thick <= 2 * tol`).
    {
        let o = scene_center;
        let mut acc: Vec<(f64, f64)> = vec![(0.0, 0.0); prims.len()];
        for sg in &segs {
            if is_open_wire[sg.prim as usize] {
                continue;
            }
            let c = &curves.list[sg.cid as usize];
            let g = c.green(sg.a, sg.b, o);
            acc[sg.prim as usize].0 += if sg.in_left { g } else { -g };
            acc[sg.prim as usize].1 += sg.raw_len;
        }
        for (pi, &(a2, per)) in acc.iter().enumerate() {
            if per <= 0.0 || is_open_wire[pi] {
                continue;
            }
            let thick = a2.abs() / per;
            if thick <= min_feature_floor {
                return Err(GeomError(format!(
                    "'{}' is only about {:.2e} m thick, which is below the smallest distinguishable feature ({:.1e} m); make it thicker or remove it",
                    prims[pi].name, thick, min_feature_floor
                )));
            }
        }
    }

    // 2. candidate pairs by sort-and-sweep on x
    let mut order: Vec<usize> = (0..segs.len()).collect();
    order.sort_by(|&i, &j| segs[i].bb.lo[0].total_cmp(&segs[j].bb.lo[0]).then(i.cmp(&j)));
    let mut pairs: Vec<(usize, usize)> = vec![];
    for (k, &i) in order.iter().enumerate() {
        for &j in &order[k + 1..] {
            if segs[j].bb.lo[0] > segs[i].bb.hi[0] {
                break;
            }
            if segs[i].bb.overlaps(&segs[j].bb) {
                pairs.push((i.min(j), i.max(j)));
            }
        }
    }
    pairs.sort_unstable();

    // 3. raw intersections, cached by content hash; misses computed (in parallel) and stored in pair order
    let key = |i: usize, j: usize| (segs[i].h.min(segs[j].h), segs[i].h.max(segs[j].h));
    let mut missing: Vec<(usize, usize)> = vec![];
    let mut missing_keys: BTreeSet<(u64, u64)> = BTreeSet::new();
    for &(i, j) in &pairs {
        if segs[i].cid != segs[j].cid {
            let k = key(i, j);
            if cache.pairs.contains_key(&k) {
                cache.stats.pairs_cached += 1;
            } else if missing_keys.insert(k) {
                missing.push((i, j));
            }
        }
    }
    {
        let work: Vec<PairWork> = missing
            .iter()
            .map(|&(i, j)| {
                let (si, sj) = (&segs[i], &segs[j]);
                let pair_tol = (si.local_band.min(sj.local_band) / GRAZE_K).min(tol);
                (
                    curves.list[si.cid as usize].clone(),
                    curves.list[sj.cid as usize].clone(),
                    (si.a, si.b),
                    (sj.a, sj.b),
                    pair_tol,
                )
            })
            .collect();
        let res = par_map(work, |(ca, cb, ra, rb, pair_tol)| {
            let r = intersect(&ca, &cb, ra, rb, pair_tol, GRAZE_K);
            PairRes { hits: r.hits.iter().map(|h| h.p).collect(), graze: r.graze, near: r.near }
        });
        for (&(i, j), r) in missing.iter().zip(res) {
            cache.stats.pairs_computed += 1;
            cache.pairs.insert(key(i, j), std::sync::Arc::new(r));
        }
    }

    // 4. split points, in pair order
    let mut splits: Vec<Vec<u32>> = vec![vec![]; segs.len()];
    let eps_t = |s: &Seg| 4.0 * tol / speed(&curves.list[s.cid as usize]);
    let near_seg = |s: &Seg, p: V2, pband: f64| -> bool {
        let c = &curves.list[s.cid as usize];
        let (t, q) = c.closest(p);
        dist2(p, q) <= pband && c.in_range(t, s.a, s.b, pband / speed(c))
    };
    for &(i, j) in &pairs {
        let (si, sj) = (&segs[i], &segs[j]);
        let adjacent = si.prim == sj.prim
            && (j == i + 1
                || (!is_open_wire[si.prim as usize]
                    && prims[si.prim as usize].segs.len() > 2
                    && i + prims[si.prim as usize].segs.len() - 1 == j
                    && segs[i].role == 0));
        if adjacent {
            if si.cid == sj.cid
                && (si.in_left != sj.in_left
                    || (!si.closed && !sj.closed && si.a.max(sj.a) + eps_t(si).max(eps_t(sj)) < si.b.min(sj.b)))
            {
                return Err(GeomError(format!(
                    "the profile of '{}' folds back on itself ({} and {}) within the tolerance {:.1e} m",
                    prims[si.prim as usize].name,
                    pname(si.prim, si.role),
                    pname(sj.prim, sj.role),
                    tol,
                )));
            }
            continue;
        }
        let pair_band = si.local_band.min(sj.local_band);
        let who_i = || pname(si.prim, si.role);
        let who_j = || pname(sj.prim, sj.role);
        let (ci, cj) = (&curves.list[si.cid as usize], &curves.list[sj.cid as usize]);
        if si.cid == sj.cid {
            // the same curve: split each piece at the other's end points that fall strictly inside it
            let mut overlap = false;
            for (a, b, ia, ib) in [(si, sj, i, j), (sj, si, j, i)] {
                if b.closed {
                    continue;
                }
                let c = &curves.list[a.cid as usize];
                for (vb, tb) in [(b.va, b.a), (b.vb, b.b)] {
                    let t = c.param_in(tb, a.a);
                    let _ = ib;
                    if a.closed || (t > a.a + eps_t(a) && t < a.b - eps_t(a)) {
                        splits[ia].push(verts.push_raw_scaled(c.eval(tb), b.local_band, &|| pname(b.prim, b.role)));
                        let _ = vb;
                        overlap = true;
                    } else if c.in_range(tb, a.a, a.b, eps_t(a)) {
                        overlap = true;
                    }
                }
            }
            if si.closed || sj.closed {
                overlap = true;
            }
            if overlap && si.prim == sj.prim {
                return Err(GeomError(format!(
                    "the profile of '{}' overlaps itself ({} and {})",
                    prims[si.prim as usize].name,
                    who_i(),
                    who_j()
                )));
            }
            continue;
        }
        let raw = cache.pairs.get(&key(i, j)).cloned().unwrap_or_default();
        // A tangent contact at an explicit vertex shared (within `tol`) with the other curve, or where a profile
        // continues smoothly along the other curve, is a smooth vertex junction ordered by outgoing curvature in `finish`.
        let smooth = |a: &Seg, b: &Seg, g: V2| -> bool {
            segs.iter().any(|o| {
                o.prim == a.prim
                    && o.cid == b.cid
                    && !o.closed
                    && [curves.list[o.cid as usize].eval(o.a), curves.list[o.cid as usize].eval(o.b)]
                        .iter()
                        .any(|e| dist2(*e, g) <= pair_band)
            })
        };
        let vertex_anchored_tangent = |g: V2| -> bool {
            let end_near = |s: &Seg, c: &Curve| -> Option<V2> {
                if s.closed {
                    return None;
                }
                [c.eval(s.a), c.eval(s.b)].into_iter().find(|&e| dist2(e, g) <= pair_band)
            };
            match (end_near(si, ci), end_near(sj, cj)) {
                (Some(ei), Some(ej)) => dist2(ei, ej) <= tol,
                (Some(ei), None) => {
                    let (tj, qj) = cj.closest(ei);
                    dist2(ei, qj) <= tol && cj.in_range(tj, sj.a, sj.b, eps_t(sj))
                }
                (None, Some(ej)) => {
                    let (ti, qi) = ci.closest(ej);
                    dist2(ej, qi) <= tol && ci.in_range(ti, si.a, si.b, eps_t(si))
                }
                (None, None) => false,
            }
        };
        for g in &raw.graze {
            if smooth(si, sj, *g) || smooth(sj, si, *g) || vertex_anchored_tangent(*g) {
                continue;
            }
            if near_seg(si, *g, pair_band) && near_seg(sj, *g, pair_band) {
                return Err(GeomError(format!(
                    "{} touches {} tangentially near ({:.6e}, {:.6e}): move one of them by more than {:.1e} m, or make the curves coincide",
                    who_i(), who_j(), g[0], g[1], pair_band
                )));
            }
        }
        if raw.near {
            let ov = |s: &Seg, o: &Seg| {
                let c = &curves.list[s.cid as usize];
                [o.a, o.b].iter().any(|&t| c.in_range(c.closest(curves.list[o.cid as usize].eval(t)).0, s.a, s.b, 0.0))
                    || near_seg(s, curves.list[o.cid as usize].eval(o.a), pair_band)
            };
            if ov(si, sj) || ov(sj, si) || si.closed || sj.closed {
                return Err(GeomError(format!(
                    "{} and {} are almost, but not exactly, on top of each other (within {:.1e} m): make them coincide or separate them",
                    who_i(), who_j(), pair_band
                )));
            }
        }
        for &h in &raw.hits {
            let (ti, tj) = (ci.closest(h).0, cj.closest(h).0);
            if ci.in_range(ti, si.a, si.b, eps_t(si)) && cj.in_range(tj, sj.a, sj.b, eps_t(sj)) {
                // Skip duplicate crossing if `h` already coincides with endpoints of adjacent/smooth segments within `tol`
                if si.prim == sj.prim {
                    return Err(GeomError(format!(
                        "the profile of '{}' crosses itself ({} and {})",
                        prims[si.prim as usize].name,
                        who_i(),
                        who_j()
                    )));
                }
                let v = verts.push_raw_scaled(h, pair_band, &|| format!("the crossing of {} and {}", who_i(), who_j()));
                splits[i].push(v);
                splits[j].push(v);
            }
        }
        // end points lying on the other curve (T junctions), and near misses
        for (a, b, ia, ib, cb) in [(si, sj, i, j, cj), (sj, si, j, i, ci)] {
            if a.closed {
                continue;
            }
            let ca = &curves.list[a.cid as usize];
            for (v, t) in [(a.va, a.a), (a.vb, a.b)] {
                let p = ca.eval(t);
                let (tb, q) = cb.closest(p);
                let d = dist2(p, q);
                let _ = ia;
                if d <= pair_band && cb.in_range(tb, b.a, b.b, eps_t(b)) {
                    if d <= tol {
                        splits[ib].push(v);
                    } else {
                        return Err(GeomError(format!(
                            "the corner of {} lies {:.3e} m from {}: closer than a model feature but not on it (tolerance {:.1e} m); put it exactly on the curve or move it away",
                            pname(a.prim, a.role), d, pname(b.prim, b.role), tol
                        )));
                    }
                }
            }
        }
    }

    // 4b. canonical union-find vertex clustering over `d <= tol`, then snap endpoints and update `t0`/`t1`
    let mut closed_seam: Vec<Option<u32>> = vec![None; segs.len()];
    for (i, s) in segs.iter().enumerate() {
        if s.closed && splits[i].is_empty() {
            let p = curves.list[s.cid as usize].eval(s.a);
            closed_seam[i] = Some(verts.push_raw_scaled(p, s.local_band, &|| pname(s.prim, s.role)));
        }
    }
    let (verts, remap) = verts.cluster()?;
    for (i, s) in segs.iter_mut().enumerate() {
        for v in &mut splits[i] {
            *v = remap[*v as usize];
        }
        if let Some(seam) = &mut closed_seam[i] {
            *seam = remap[*seam as usize];
        }
        if !s.closed {
            s.va = remap[s.va as usize];
            s.vb = remap[s.vb as usize];
            let c = &curves.list[s.cid as usize];
            s.a = snapped_param(c, verts.p[s.va as usize], s.a);
            s.b = snapped_param(c, verts.p[s.vb as usize], s.b);
        }
    }

    // 5. sub-pieces
    let mut subs: Vec<Sub> = vec![];
    for (i, s) in segs.iter().enumerate() {
        let c = &curves.list[s.cid as usize];
        let eps = eps_t(s);
        let mut uniq_splits = splits[i].clone();
        uniq_splits.sort_unstable();
        uniq_splits.dedup();
        let ref_mid = 0.5 * (s.a + s.b);
        let mut inner: Vec<(f64, u32)> = uniq_splits
            .iter()
            .filter_map(|&v| {
                if !s.closed && (v == s.va || v == s.vb) {
                    return None;
                }
                let t = if s.closed {
                    c.param_in(c.closest(verts.p[v as usize]).0, s.a)
                } else {
                    snapped_param(c, verts.p[v as usize], ref_mid)
                };
                if s.closed || (t > s.a + eps && t < s.b - eps) {
                    Some((t, v))
                } else {
                    None
                }
            })
            .collect();
        inner.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
        inner.dedup_by_key(|x| x.1);
        let span_s = (s.b - s.a).max(1e-300);
        let mut push = |t0: f64, t1: f64, v0: u32, v1: u32| {
            let owner = Owner { prim: s.prim, role: s.role, in_left: s.in_left, frac: (t0 - s.a) / span_s };
            subs.push(Sub { cid: s.cid, t0, t1, v0, v1, owners: vec![owner] })
        };
        if s.closed {
            if inner.is_empty() {
                let v = closed_seam[i].expect("closed seam vertex clustered");
                let t0 = snapped_param(c, verts.p[v as usize], s.a);
                push(t0, t0 + TAU, v, v);
            } else {
                for k in 0..inner.len() {
                    let (t0, v0) = inner[k];
                    let (t1, v1) = if k + 1 < inner.len() { inner[k + 1] } else { (inner[0].0 + TAU, inner[0].1) };
                    push(t0, t1, v0, v1);
                }
            }
        } else {
            let mut pts = vec![(s.a, s.va)];
            pts.extend(inner);
            pts.push((s.b, s.vb));
            for w in pts.windows(2) {
                push(w[0].0, w[1].0, w[0].1, w[1].1);
            }
        }
    }

    // 6. merge identical pieces from different primitives
    let mut idx: Vec<usize> = (0..subs.len()).collect();
    idx.sort_by(|&x, &y| {
        let (a, b) = (&subs[x], &subs[y]);
        (a.cid, a.v0, a.v1).cmp(&(b.cid, b.v0, b.v1)).then((a.t1 - a.t0).total_cmp(&(b.t1 - b.t0)))
    });
    let mut merged: Vec<Sub> = vec![];
    let mut taken: Vec<Option<Sub>> = subs.into_iter().map(Some).collect();
    for k in idx {
        let s = taken[k].take().unwrap();
        if let Some(m) = merged.last_mut() {
            let pt = 4.0 * tol / speed(&curves.list[s.cid as usize]);
            if m.cid == s.cid && m.v0 == s.v0 && m.v1 == s.v1 && ((m.t1 - m.t0) - (s.t1 - s.t0)).abs() <= pt {
                m.owners.extend(s.owners);
                continue;
            }
        }
        merged.push(s);
    }

    // 7. classify both sides (accelerated via 2D AABB BVH over planar primitives)
    let np = prims.len();
    let prim_boxes: Vec<crate::bvh::Bbox2> = prims
        .iter()
        .map(|p| {
            if p.is_curved_solid() || p.poly.is_some() {
                crate::bvh::Bbox2::EMPTY
            } else {
                crate::bvh::Bbox2::from_aabb_xy(&p.bbox)
            }
        })
        .collect();
    let prim_bvh = crate::bvh::AabbBvh2::build(prim_boxes);
    let (mut bl, mut br) = (vec![false; np], vec![false; np]);
    let mut cands: Vec<usize> = Vec::new();
    let mut kept: Vec<KEdge> = vec![];
    for s in merged {
        for (idx_a, oa) in s.owners.iter().enumerate() {
            if let Some(ob) = s.owners[idx_a + 1..].iter().find(|ob| ob.prim == oa.prim) {
                return Err(GeomError(format!(
                    "the profile of '{}' overlaps itself ({} and {}) within the tolerance {:.1e} m",
                    prims[oa.prim as usize].name,
                    pname(oa.prim, oa.role),
                    pname(ob.prim, ob.role),
                    tol,
                )));
            }
        }
        let c = &curves.list[s.cid as usize];
        let mid = c.eval(0.5 * (s.t0 + s.t1));
        let sub_len = c.length(s.t0, s.t1);
        let sub_band = s
            .owners
            .iter()
            .map(|o| prim_bands[o.prim as usize])
            .fold(band, f64::min)
            .min(0.25 * sub_len)
            .max(min_feature_floor);
        cands.clear();
        prim_bvh.query_point(mid, band, |p| cands.push(p as usize));
        for o in &s.owners {
            cands.push(o.prim as usize);
        }
        cands.sort_unstable();
        cands.dedup();
        for &p in &cands {
            let own = s.owners.iter().find(|o| o.prim as usize == p);
            if let Some(o) = own {
                bl[p] = o.in_left;
                br[p] = !o.in_left;
            } else {
                let clear_band = sub_band.min(prim_bands[p]);
                let d = prims[p].sdf_near(mid, clear_band);
                if d.abs() <= clear_band {
                    let o = &s.owners[0];
                    return Err(GeomError(format!(
                        "{} runs along the boundary of '{}' without sharing its curve (within {:.1e} m); make the two coincide exactly",
                        pname(o.prim, o.role), prims[p].name, clear_band
                    )));
                }
                bl[p] = d < 0.0;
                br[p] = bl[p];
            }
        }
        let left = classify(&|i| bl[i]);
        let right = classify(&|i| br[i]);
        let mut matched_sheets = Vec::new();
        if scene.dim == 2 && !scene.sheets.is_empty() {
            let owns_prim = |pi: usize| s.owners.iter().any(|o| o.prim as usize == pi);
            let owns_wire = s.owners.iter().any(|o| is_open_wire[o.prim as usize]);
            for (shi, sh) in scene.sheets.iter().enumerate() {
                let closed_bnd =
                    sh.expr.eval(&|i| !is_open_wire[i] && bl[i]) != sh.expr.eval(&|i| !is_open_wire[i] && br[i]);
                let wire_hit = owns_wire && {
                    let wire_true = sh.expr.eval(&|i| if is_open_wire[i] { owns_prim(i) } else { bl[i] || br[i] });
                    let wire_false = sh.expr.eval(&|i| if is_open_wire[i] { false } else { bl[i] || br[i] });
                    wire_true && !wire_false
                };
                if closed_bnd || wire_hit {
                    matched_sheets.push(shi);
                }
            }
        }
        let mut matched_imprints = Vec::new();
        if scene.dim == 2 && !scene.imprints.is_empty() {
            let owns_prim = |pi: usize| s.owners.iter().any(|o| o.prim as usize == pi);
            let owns_wire = s.owners.iter().any(|o| is_open_wire[o.prim as usize]);
            for (ii, imp) in scene.imprints.iter().enumerate() {
                let closed_bnd =
                    imp.tool.eval(&|i| !is_open_wire[i] && bl[i]) != imp.tool.eval(&|i| !is_open_wire[i] && br[i]);
                let wire_hit = owns_wire && {
                    let wire_true = imp.tool.eval(&|i| if is_open_wire[i] { owns_prim(i) } else { bl[i] || br[i] });
                    let wire_false = imp.tool.eval(&|i| if is_open_wire[i] { false } else { bl[i] || br[i] });
                    wire_true && !wire_false
                };
                let on_target =
                    imp.target.eval(&|i| !is_open_wire[i] && bl[i]) || imp.target.eval(&|i| !is_open_wire[i] && br[i]);
                if (closed_bnd || wire_hit) && on_target && (left.is_some() || right.is_some()) {
                    matched_imprints.push(ii);
                }
            }
        }
        let split_wire_for = if scene.dim == 2 && !scene.split_wires.is_empty() && left == right {
            left.and_then(|reg_idx| {
                let owns_prim = |pi: usize| s.owners.iter().any(|o| o.prim as usize == pi);
                scene
                    .split_wires
                    .iter()
                    .find(|(sr, wire_prims)| *sr == reg_idx && wire_prims.iter().any(|&wp| owns_prim(wp)))
                    .map(|_| reg_idx)
            })
        } else {
            None
        };
        for &p in &cands {
            bl[p] = false;
            br[p] = false;
        }
        if left != right
            || (!matched_sheets.is_empty() && (left.is_some() || right.is_some()))
            || (!matched_imprints.is_empty() && (left.is_some() || right.is_some()))
            || split_wire_for.is_some()
        {
            kept.push(KEdge {
                cid: s.cid,
                t0: s.t0,
                t1: s.t1,
                v0: s.v0,
                v1: s.v1,
                left,
                right,
                owners: s.owners,
                sheets: matched_sheets,
                imprints: matched_imprints,
                split_wire_for,
            });
        }
    }

    // 8. re-merge collinear fragments that the dropped edges split (same curve, sides and origins)
    let owner_key = |o: &[Owner]| -> Vec<(u32, u32)> {
        let mut v: Vec<(u32, u32)> = o.iter().map(|x| (x.prim, x.role)).collect();
        v.sort_unstable();
        v.dedup();
        v
    };
    let okeys: Vec<Vec<(u32, u32)>> = kept.iter().map(|k| owner_key(&k.owners)).collect();
    let mut alive = vec![true; kept.len()];
    let mut inc: Vec<Vec<usize>> = vec![Vec::new(); verts.p.len()];
    for (e, k) in kept.iter().enumerate() {
        inc[k.v0 as usize].push(e);
        inc[k.v1 as usize].push(e);
    }
    let mut worklist: BTreeSet<u32> = (0..verts.p.len() as u32)
        .filter(|&v| inc[v as usize].len() == 2 && inc[v as usize][0] != inc[v as usize][1])
        .collect();
    while let Some(v) = worklist.pop_first() {
        let l = &inc[v as usize];
        if l.len() != 2 || l[0] == l[1] {
            continue;
        }
        let (l0, l1) = (l[0], l[1]);
        if !alive[l0] || !alive[l1] {
            continue;
        }
        let (x, y) = if kept[l0].v1 == v && kept[l1].v0 == v {
            (l0, l1)
        } else if kept[l1].v1 == v && kept[l0].v0 == v {
            (l1, l0)
        } else {
            continue;
        };
        let (a, b) = (&kept[x], &kept[y]);
        let pt = 4.0 * tol / speed(&curves.list[a.cid as usize]);
        let c = &curves.list[a.cid as usize];
        let consecutive = if c.periodic() {
            (wrap_from(b.t0, a.t1) - a.t1).min(TAU - (wrap_from(b.t0, a.t1) - a.t1)) <= pt
        } else {
            (b.t0 - a.t1).abs() <= pt
        };
        if a.cid == b.cid
            && a.left == b.left
            && a.right == b.right
            && a.sheets == b.sheets
            && a.imprints == b.imprints
            && a.split_wire_for == b.split_wire_for
            && consecutive
            && okeys[x] == okeys[y]
        {
            alive[y] = false;
            let b_span = b.t1 - b.t0;
            let b_v1 = b.v1;
            let ax = &mut kept[x];
            let target_t1 = ax.t0 + (ax.t1 - ax.t0) + b_span;
            ax.t1 = if c.periodic() && ax.v0 == b_v1 {
                ax.t0 + TAU
            } else {
                snapped_param(c, verts.p[b_v1 as usize], target_t1)
            };
            ax.v1 = b_v1;
            inc[v as usize].clear();
            for slot in &mut inc[b_v1 as usize] {
                if *slot == y {
                    *slot = x;
                    break;
                }
            }
            if inc[b_v1 as usize].len() == 2 && inc[b_v1 as usize][0] != inc[b_v1 as usize][1] {
                worklist.insert(b_v1);
            }
        }
    }
    let kept: Vec<KEdge> = kept.into_iter().enumerate().filter_map(|(i, k)| alive[i].then_some(k)).collect();
    finish(scene, &regions(), curves, verts, kept, tol, min_feature_floor, &prim_bands, prims)
}

/// Orders edges and vertices, builds loops and regions, names everything.
#[allow(clippy::too_many_arguments)]
fn finish(
    scene: &Scene,
    sreg: &[RegionX],
    curves: Curves,
    verts: Verts,
    mut kept: Vec<KEdge>,
    tol: f64,
    min_feature_floor: f64,
    prim_bands: &[f64],
    prims: &[std::sync::Arc<Prim>],
) -> GeomResult<Complex> {
    let curves = curves.list;
    let area_origin = {
        let c = scene.bounds.center();
        [c[0], c[1]]
    };
    // stable edge order, independent of parameter values: first origin (feature id, instance, role), then the position of the
    // piece along that origin's segment (a fraction, continuous in the parameters), then the curve id
    let key_of = |k: &KEdge| -> (u32, String, String, i64, u32) {
        k.owners
            .iter()
            .map(|o| {
                let p = &prims[o.prim as usize];
                (
                    p.feature,
                    p.name.clone(),
                    p.segs[o.role as usize].role.clone(),
                    (o.frac * 1.0e12).round() as i64,
                    k.cid,
                )
            })
            .min()
            .unwrap()
    };
    let keys: Vec<_> = kept.iter().map(key_of).collect();
    let mut ord: Vec<usize> = (0..kept.len()).collect();
    ord.sort_by(|&a, &b| keys[a].cmp(&keys[b]).then(a.cmp(&b)));
    let mut slots: Vec<Option<KEdge>> = kept.drain(..).map(Some).collect();
    let mut kept: Vec<KEdge> = ord.iter().map(|&i| slots[i].take().unwrap()).collect();

    // vertices in order of first appearance
    let mut vmap: BTreeMap<u32, u32> = BTreeMap::new();
    let mut vpos: Vec<V2> = vec![];
    for k in &kept {
        for v in [k.v0, k.v1] {
            vmap.entry(v).or_insert_with(|| {
                vpos.push(verts.p[v as usize]);
                (vpos.len() - 1) as u32
            });
        }
    }
    let nv = vpos.len();
    let ne = kept.len();
    let edge_lengths: Vec<f64> = kept.iter().map(|k| curves[k.cid as usize].length(k.t0, k.t1)).collect();

    #[derive(Clone, Copy)]
    struct OutHalfEdge {
        raw_ang: f64,
        rel_ang: f64,
        dir: V2,
        k_out: f64,
        h: usize,
    }

    // Half-edge rotation system with exact outgoing curvature (`theta'(0)`) and Shewchuk `orient2d` inflection tie-breaking
    let mut out_he: Vec<Vec<OutHalfEdge>> = vec![vec![]; nv];
    let origin = |h: usize| -> u32 {
        let k = &kept[h / 2];
        vmap[&if h.is_multiple_of(2) { k.v0 } else { k.v1 }]
    };
    for (e, k) in kept.iter().enumerate() {
        let c = &curves[k.cid as usize];
        let (df, db) = (c.tangent(k.t0), mul2(c.tangent(k.t1), -1.0));
        let kf = c.curvature(k.t0);
        let kb = -c.curvature(k.t1);
        out_he[vmap[&k.v0] as usize].push(OutHalfEdge {
            raw_ang: df[1].atan2(df[0]),
            rel_ang: 0.0,
            dir: df,
            k_out: kf,
            h: 2 * e,
        });
        out_he[vmap[&k.v1] as usize].push(OutHalfEdge {
            raw_ang: db[1].atan2(db[0]),
            rel_ang: 0.0,
            dir: db,
            k_out: kb,
            h: 2 * e + 1,
        });
    }

    // Evaluates a half-edge at exact projected distance `ds` along unit reference tangent `t_ref`:
    // returns `(world_point, snap_offset_free_point_anchored_at_vp)`.
    let sample_at_ds = |h: usize, vp: V2, t_ref: V2, ds: f64| -> (V2, V2) {
        let k = &kept[h / 2];
        let c = &curves[k.cid as usize];
        let fwd = h.is_multiple_of(2);
        let t_start = if fwd { k.t0 } else { k.t1 };
        let sgn = if fwd { 1.0 } else { -1.0 };
        let p_start = c.eval(t_start);
        let sp = norm2(c.deriv(t_start)).max(1e-30);
        let mut t = (t_start + sgn * (ds / sp)).clamp(k.t0, k.t1);
        for _ in 0..6 {
            let dp = sub2(c.eval(t), p_start);
            let f = dot2(dp, t_ref) - ds;
            let df = dot2(c.deriv(t), t_ref);
            if df.abs() <= 1e-30 {
                break;
            }
            let step = f / df;
            t = (t - step).clamp(k.t0, k.t1);
            if step.abs() <= 1e-15 {
                break;
            }
        }
        let p_world = c.eval(t);
        let p_anchored = add2(vp, sub2(p_world, p_start));
        (p_world, p_anchored)
    };

    let edge_band = |e: usize| -> f64 {
        kept[e]
            .owners
            .iter()
            .map(|o| prim_bands[o.prim as usize])
            .fold(f64::INFINITY, f64::min)
            .min(0.25 * edge_lengths[e])
            .max(min_feature_floor)
    };

    let mut out: Vec<Vec<(f64, usize)>> = vec![vec![]; nv];
    let mut pos = vec![0usize; 2 * ne];
    for (v, list) in out_he.iter_mut().enumerate() {
        if list.len() > 1 {
            // Place the angular branch cut in the midpoint of the widest empty sector around `v`
            // so collinear/tangent groups near +/-pi never straddle the wrap seam.
            let mut angs: Vec<f64> = list.iter().map(|x| x.raw_ang).collect();
            angs.sort_by(f64::total_cmp);
            let m = angs.len();
            let mut best_gap = -1.0_f64;
            let mut phi_cut = -std::f64::consts::PI;
            for i in 0..m {
                let a = angs[i];
                let b = if i + 1 < m { angs[i + 1] } else { angs[0] + TAU };
                let gap = b - a;
                if gap > best_gap {
                    best_gap = gap;
                    phi_cut = a + 0.5 * gap;
                }
            }
            for item in list.iter_mut() {
                item.rel_ang = (item.raw_ang - phi_cut).rem_euclid(TAU);
            }
            list.sort_by(|a, b| a.rel_ang.total_cmp(&b.rel_ang).then(a.h.cmp(&b.h)));

            // Identify maximal contiguous tangent clusters and order each by exact outgoing curvature + Shewchuk `orient2d`
            let vp = vpos[v];
            let mut g0 = 0usize;
            while g0 < list.len() {
                let mut g1 = g0 + 1;
                while g1 < list.len() {
                    let prev = &list[g1 - 1];
                    let curr = &list[g1];
                    let len_min = edge_lengths[prev.h / 2].min(edge_lengths[curr.h / 2]).max(1e-30);
                    let k_max = prev.k_out.abs().max(curr.k_out.abs());
                    let tang_tol = (1e-9_f64).max(8.0 * tol * (k_max + 1.0 / len_min)).min(1e-3);
                    if dot2(prev.dir, curr.dir) > 0.0 && cross2(prev.dir, curr.dir).abs() <= tang_tol {
                        g1 += 1;
                    } else {
                        break;
                    }
                }
                if g1 - g0 >= 2 {
                    let group = &mut list[g0..g1];
                    let mut sum_dir = [0.0, 0.0];
                    let mut min_len = f64::INFINITY;
                    let mut max_k = 0.0_f64;
                    for item in group.iter() {
                        sum_dir = add2(sum_dir, item.dir);
                        min_len = min_len.min(edge_lengths[item.h / 2]);
                        max_k = max_k.max(item.k_out.abs());
                    }
                    let n_dir = norm2(sum_dir);
                    let t_ref = if n_dir > 1e-30 { mul2(sum_dir, 1.0 / n_dir) } else { group[0].dir };
                    let ds_probe = (0.02 * min_len)
                        .min(if max_k > 1e-30 { 0.1 / max_k } else { 0.02 * min_len })
                        .clamp(1e-6 * min_len, 0.25 * min_len);
                    let probes: Vec<(OutHalfEdge, V2)> =
                        group.iter().map(|&it| (it, sample_at_ds(it.h, vp, t_ref, ds_probe).1)).collect();
                    let mut order_idx: Vec<usize> = (0..probes.len()).collect();
                    order_idx.sort_by(|&ia, &ib| {
                        let (a, pa) = &probes[ia];
                        let (b, pb) = &probes[ib];
                        let dk_tol = 1e-6 * (1.0 + a.k_out.abs() + b.k_out.abs());
                        if (a.k_out - b.k_out).abs() > dk_tol {
                            return a.k_out.total_cmp(&b.k_out);
                        }
                        // Higher-order inflection tie-breaker: in the open half-plane along `t_ref`,
                        // `orient2d(vp, pa, pb) > 0` iff `pa` has strictly smaller polar angle than `pb`.
                        let ori = orient2d(vp, *pa, *pb);
                        if ori > 0.0 {
                            Ordering::Less
                        } else if ori < 0.0 {
                            Ordering::Greater
                        } else {
                            a.h.cmp(&b.h)
                        }
                    });
                    for (slot, &idx_in_p) in group.iter_mut().zip(&order_idx) {
                        *slot = probes[idx_in_p].0;
                    }

                    // Refuse ONLY genuine finite-segment overlap where adjacent curves stay within `pair_band` along `(0, 0.5 * min_len]`
                    for w in group.windows(2) {
                        let (ha, hb) = (w[0].h, w[1].h);
                        let pair_len = edge_lengths[ha / 2].min(edge_lengths[hb / 2]);
                        let pair_band = edge_band(ha / 2).min(edge_band(hb / 2));
                        let (qa1, _) = sample_at_ds(ha, vp, t_ref, 0.2 * pair_len);
                        let (qb1, _) = sample_at_ds(hb, vp, t_ref, 0.2 * pair_len);
                        let (qa2, _) = sample_at_ds(ha, vp, t_ref, 0.45 * pair_len);
                        let (qb2, _) = sample_at_ds(hb, vp, t_ref, 0.45 * pair_len);
                        if dist2(qa1, qb1) <= pair_band && dist2(qa2, qb2) <= pair_band {
                            let name = |h: usize| {
                                let k = &kept[h / 2];
                                let o = &k.owners[0];
                                format!(
                                    "{}.{}",
                                    prims[o.prim as usize].name, prims[o.prim as usize].segs[o.role as usize].role
                                )
                            };
                            return Err(GeomError(format!(
                                "{} and {} leave the point ({:.6e}, {:.6e}) in the same direction (tangent contact); the arrangement cannot order them",
                                name(ha), name(hb), vp[0], vp[1]
                            )));
                        }
                    }
                }
                g0 = g1;
            }
        }
        out[v] = list.iter().map(|it| (it.raw_ang, it.h)).collect();
        for (i, &(_, h)) in out[v].iter().enumerate() {
            pos[h] = i;
        }
    }

    let next = |h: usize| -> usize {
        let tw = h ^ 1;
        let v = origin(tw) as usize;
        let l = &out[v];
        l[(pos[tw] + l.len() - 1) % l.len()].1
    };
    let side = |h: usize| if h.is_multiple_of(2) { kept[h / 2].left } else { kept[h / 2].right };

    // cycles
    let mut seen = vec![false; 2 * ne];
    struct Cyc {
        region: usize,
        edges: Vec<(u32, bool)>,
        area: f64,
    }
    let mut cycles: Vec<Cyc> = vec![];
    for h0 in 0..2 * ne {
        if seen[h0] {
            continue;
        }
        let (mut h, mut list, mut a2) = (h0, vec![], 0.0);
        loop {
            seen[h] = true;
            let k = &kept[h / 2];
            let g = curves[k.cid as usize].green(k.t0, k.t1, area_origin);
            a2 += if h % 2 == 0 { g } else { -g };
            list.push(((h / 2) as u32, h % 2 == 0));
            h = next(h);
            if h == h0 {
                break;
            }
            if seen[h] {
                return Err(GeomError("internal error: the boundary walk revisited an edge".into()));
            }
        }
        let Some(r) = side(h0) else { continue };
        if list.iter().any(|&(e, f)| side(2 * e as usize + usize::from(!f)) != Some(r)) {
            if std::env::var("GEOM_DEBUG").is_ok() {
                for (e, k) in kept.iter().enumerate() {
                    eprintln!(
                        "edge {e}: cid {} t {:.6}..{:.6} v{}->v{} L{:?} R{:?}",
                        k.cid, k.t0, k.t1, k.v0, k.v1, k.left, k.right
                    );
                }
                for (v, p) in vpos.iter().enumerate() {
                    eprintln!("vertex {v}: {:?} out {:?}", p, out[v]);
                }
                eprintln!("cycle {:?}", list);
            }
            return Err(GeomError("internal error: a boundary loop changes region".into()));
        }
        let is_pure_slit = list.iter().all(|&(e, _)| kept[e as usize].left == kept[e as usize].right) && {
            let mut es: Vec<u32> = list.iter().map(|&(e, _)| e).collect();
            es.sort_unstable();
            let (pairs, rem) = es.as_chunks::<2>();
            rem.is_empty() && pairs.iter().all(|w| w[0] == w[1])
        };
        if !is_pure_slit {
            cycles.push(Cyc { region: r, edges: list, area: 0.5 * a2 });
        }
    }

    // Expand any region cut into >= 2 bounded sub-cells by 2D open-wire Op::Split
    let mut sreg = sreg.to_vec();
    let mut sreg_scene_index: Vec<usize> = (0..sreg.len()).collect();
    let mut split_generated: BTreeSet<usize> = BTreeSet::new();
    if !scene.split_wires.is_empty() {
        let mut cyc_boxes: Vec<Aabb> = Vec::with_capacity(cycles.len());
        for c in &cycles {
            let mut bb = Aabb::EMPTY;
            for &(e, _) in &c.edges {
                let k = &kept[e as usize];
                bb = bb.union(&curves[k.cid as usize].bbox(k.t0, k.t1));
            }
            cyc_boxes.push(bb);
        }
        let split_regs: Vec<usize> = scene.split_wires.iter().map(|(r, _)| *r).collect();
        for r_orig in split_regs {
            let mut pos_cycs: Vec<usize> =
                (0..cycles.len()).filter(|&ci| cycles[ci].region == r_orig && cycles[ci].area > 0.0).collect();
            if pos_cycs.len() < 2 {
                continue;
            }
            pos_cycs.sort_by(|&a, &b| {
                let ba = &cyc_boxes[a];
                let bb = &cyc_boxes[b];
                ba.lo[0]
                    .total_cmp(&bb.lo[0])
                    .then(ba.lo[1].total_cmp(&bb.lo[1]))
                    .then(ba.hi[0].total_cmp(&bb.hi[0]))
                    .then(ba.hi[1].total_cmp(&bb.hi[1]))
            });
            let orig_reg = sreg[r_orig].clone();
            let mut sub_reg_ids = Vec::with_capacity(pos_cycs.len());
            for k in 0..pos_cycs.len() {
                let mut sub = orig_reg.clone();
                sub.name = format!("{}_{k}", orig_reg.name);
                if k == 0 {
                    sreg[r_orig] = sub;
                    sub_reg_ids.push(r_orig);
                    split_generated.insert(r_orig);
                } else {
                    let nid = sreg.len();
                    sreg.push(sub);
                    sreg_scene_index.push(r_orig);
                    sub_reg_ids.push(nid);
                    split_generated.insert(nid);
                }
            }
            let mut cyc_assign = BTreeMap::new();
            for (k, &ci) in pos_cycs.iter().enumerate() {
                cyc_assign.insert(ci, sub_reg_ids[k]);
            }
            // Attach any negative hole cycle of `r_orig` to its enclosing positive split piece.
            for hi in 0..cycles.len() {
                if cycles[hi].region != r_orig || cycles[hi].area >= 0.0 {
                    continue;
                }
                let hb = &cyc_boxes[hi];
                let mut cands: Vec<usize> = pos_cycs
                    .iter()
                    .copied()
                    .filter(|&pi| {
                        let pb = &cyc_boxes[pi];
                        pb.overlaps(hb)
                            && pb.lo[0] <= hb.lo[0] + tol
                            && pb.lo[1] <= hb.lo[1] + tol
                            && pb.hi[0] >= hb.hi[0] - tol
                            && pb.hi[1] >= hb.hi[1] - tol
                    })
                    .collect();
                cands.sort_by(|&a, &b| cycles[a].area.total_cmp(&cycles[b].area));
                if let Some(&pi) = cands.first() {
                    cyc_assign.insert(hi, cyc_assign[&pi]);
                }
            }
            for (ci, sub_r) in cyc_assign {
                cycles[ci].region = sub_r;
                for &(e, fwd) in &cycles[ci].edges {
                    if fwd {
                        kept[e as usize].left = Some(sub_r);
                    } else {
                        kept[e as usize].right = Some(sub_r);
                    }
                }
            }
        }
    }

    for k in &kept {
        if k.split_wire_for.is_some() && k.left == k.right {
            return Err(GeomError(
                "Split wire is invalid: an unclosed wire ends inside the region without partitioning it".into(),
            ));
        }
    }

    // regions that exist: all declared ones, and generated (Pml / Split) ones only when they have area
    let nreg = sreg.len();
    let mut has_loop = vec![false; nreg];
    for c in &cycles {
        has_loop[c.region] = true;
    }
    let mut warnings_region = vec![];
    let mut fin: Vec<Option<u32>> = vec![None; nreg];
    let mut regions: Vec<Region> = vec![];
    for (i, r) in sreg.iter().enumerate() {
        let generated = r.pml.is_some() || scene.generated_regions.contains(&i) || split_generated.contains(&i);
        if matches!(r.kind, RegionKind::Hole | RegionKind::Void) {
            continue;
        }
        if generated && !has_loop[i] {
            continue;
        }
        if !has_loop[i] {
            warnings_region.push(r.name.clone());
        }
        fin[i] = Some(regions.len() as u32);
        regions.push(Region {
            name: r.name.clone(),
            kind: r.kind,
            feature: r.feature,
            pinned_id: r.pinned_id,
            scene_index: sreg_scene_index[i],
            measure: 0.0,
            bbox: Aabb::EMPTY,
            loops: vec![],
            parent: None,
        });
    }
    for i in 0..regions.len() {
        let si = regions[i].scene_index;
        if let Some(pn) = &sreg[si].parent {
            regions[i].parent = regions.iter().position(|r| &r.name == pn).map(|p| p as u32);
        }
    }

    // edges
    let leaves: Vec<Vec<usize>> = sreg
        .iter()
        .map(|r| {
            let mut v = vec![];
            r.expr.leaves(&mut v);
            v
        })
        .collect();
    let mut edges: Vec<Edge> = Vec::with_capacity(ne);
    let mut vedges: Vec<Vec<u32>> = vec![vec![]; nv];
    for (e, k) in kept.iter().enumerate() {
        let c = &curves[k.cid as usize];
        let (v0, v1) = (vmap[&k.v0], vmap[&k.v1]);
        let mut prov: Vec<Prov> = k
            .owners
            .iter()
            .map(|o| {
                let p = &prims[o.prim as usize];
                Prov { feature: p.feature, instance: p.name.clone(), role: p.segs[o.role as usize].role.clone() }
            })
            .collect();
        for &shi in &k.sheets {
            let sh = &scene.sheets[shi];
            prov.push(Prov { feature: sh.feature, instance: sh.name.clone(), role: "sheet".to_string() });
        }
        for &ii in &k.imprints {
            let imp = &scene.imprints[ii];
            prov.push(Prov { feature: imp.feature, instance: imp.name.clone(), role: "imprint".to_string() });
        }
        prov.sort();
        prov.dedup();
        let (left, right) = (k.left.and_then(|r| fin[r]), k.right.and_then(|r| fin[r]));
        // auto-name: 2D sheets use the sheet feature name; internal imprints use imprint feature name;
        // interfaces between two regions are `A|B` (sorted); boundaries use the first origin on the region's side
        let name = if let Some(&shi) = k.sheets.last() {
            scene.sheets[shi].name.clone()
        } else if left == right && left.is_some() && !k.imprints.is_empty() {
            scene.imprints[k.imprints[0]].name.clone()
        } else {
            match (left, right) {
                (Some(a), Some(b)) => {
                    let (mut x, mut y) = (regions[a as usize].name.clone(), regions[b as usize].name.clone());
                    if x > y {
                        std::mem::swap(&mut x, &mut y);
                    }
                    format!("{x}|{y}")
                }
                _ => {
                    let inside_left = left.is_some();
                    // the region on the inside owns the name: prefer pieces of its own shapes, then pieces whose interior faces it
                    let own_leaves = &leaves[k.left.or(k.right).unwrap_or(0)];
                    let mut best: Option<(u8, u32, String, String)> = None;
                    for o in &k.owners {
                        let p = &prims[o.prim as usize];
                        let rank =
                            u8::from(!own_leaves.contains(&(o.prim as usize))) * 2 + u8::from(o.in_left != inside_left);
                        let cand = (rank, p.feature, p.name.clone(), p.segs[o.role as usize].role.clone());
                        if best.as_ref().is_none_or(|b| cand < *b) {
                            best = Some(cand);
                        }
                    }
                    let b = best.unwrap();
                    match scene.naming {
                        NameScheme::Feature => format!("{}.{}", b.2, b.3),
                        _ => format!("{}.{}", regions[left.or(right).unwrap() as usize].name, b.3),
                    }
                }
            }
        };
        let length = edge_lengths[e];
        edges.push(Edge {
            name,
            curve: k.cid,
            t0: k.t0,
            t1: k.t1,
            v0,
            v1,
            left,
            right,
            prov,
            owner_prims: {
                let mut o: Vec<u32> = k.owners.iter().map(|x| x.prim).collect();
                o.sort_unstable();
                o.dedup();
                o
            },
            length,
            bbox: c.bbox(k.t0, k.t1),
        });
        vedges[v0 as usize].push(e as u32);
        if v1 != v0 {
            vedges[v1 as usize].push(e as u32);
        }
    }

    if scene.naming == NameScheme::Numbered {
        let mut count = vec![0usize; regions.len()];
        for ed in edges.iter_mut().filter(|e| {
            !e.is_sheet() && !(e.is_imprint() && e.left == e.right) && (e.left.is_none() || e.right.is_none())
        }) {
            let r = ed.left.or(ed.right).unwrap() as usize;
            count[r] += 1;
            ed.name = format!("{}.{}", regions[r].name, count[r]);
        }
    }

    // loops, holes, region measures
    let mut loops: Vec<Loop> = vec![];
    for c in &cycles {
        let Some(r) = fin[c.region] else {
            return Err(GeomError(format!("internal error: boundary of dropped region '{}'", sreg[c.region].name)));
        };
        loops.push(Loop { region: r, edges: c.edges.clone(), area: c.area, outer: None });
    }
    let lbox = |l: &Loop| -> Aabb { l.edges.iter().fold(Aabb::EMPTY, |b, &(e, _)| b.union(&edges[e as usize].bbox)) };
    let boxes: Vec<Aabb> = loops.iter().map(lbox).collect();
    for li in 0..loops.len() {
        regions[loops[li].region as usize].loops.push(li as u32);
        regions[loops[li].region as usize].measure += loops[li].area;
        if loops[li].area > 0.0 {
            let rb = regions[loops[li].region as usize].bbox;
            regions[loops[li].region as usize].bbox = rb.union(&boxes[li]);
        }
    }
    let vertices: Vec<Vertex> = (0..nv)
        .map(|v| {
            let mut names: Vec<&str> = vedges[v].iter().map(|&e| edges[e as usize].name.as_str()).collect();
            names.sort_unstable();
            let name = names.join("/");
            Vertex { p: to3(vpos[v]), name, edges: vedges[v].clone() }
        })
        .collect();
    let _ = warnings_region;
    let mut cx = Complex {
        dim: 2,
        tol,
        origin: area_origin,
        curves,
        regions,
        edges,
        vertices,
        loops,
        scene_to_region: fin,
        axis: 2,
        ..Complex::default()
    };
    cx.rebuild_bvh();
    for li in 0..cx.loops.len() {
        if cx.loops[li].area >= 0.0 {
            continue;
        }
        let r = cx.loops[li].region;
        let hole_box = cx.bvh.loops.item_boxes[li];
        let same_edge_loop = |o: usize| -> bool {
            if cx.loops[o].edges.len() != cx.loops[li].edges.len() {
                return false;
            }
            let mut a: Vec<u32> = cx.loops[o].edges.iter().map(|&(e, _)| e).collect();
            let mut b: Vec<u32> = cx.loops[li].edges.iter().map(|&(e, _)| e).collect();
            a.sort_unstable();
            b.sort_unstable();
            a == b
        };
        let mut cands: Vec<usize> = Vec::new();
        if cx.regions[r as usize].loops.len() >= 32 {
            cx.bvh.loops.query_box(&hole_box, tol, |o| {
                let o = o as usize;
                if cx.loops[o].region == r
                    && cx.loops[o].area > 0.0
                    && !same_edge_loop(o)
                    && boxes[o].overlaps(&boxes[li])
                    && boxes[o].lo[0] <= boxes[li].lo[0] + tol
                    && boxes[o].lo[1] <= boxes[li].lo[1] + tol
                    && boxes[o].hi[0] >= boxes[li].hi[0] - tol
                    && boxes[o].hi[1] >= boxes[li].hi[1] - tol
                {
                    cands.push(o);
                }
            });
            cands.sort_unstable();
        } else {
            for &x in &cx.regions[r as usize].loops {
                let o = x as usize;
                if cx.loops[o].area > 0.0
                    && !same_edge_loop(o)
                    && boxes[o].overlaps(&boxes[li])
                    && boxes[o].lo[0] <= boxes[li].lo[0] + tol
                    && boxes[o].lo[1] <= boxes[li].lo[1] + tol
                    && boxes[o].hi[0] >= boxes[li].hi[0] - tol
                    && boxes[o].hi[1] >= boxes[li].hi[1] - tol
                {
                    cands.push(o);
                }
            }
        }
        let pick = if cands.len() == 1 {
            Some(cands[0])
        } else {
            let (e, f) = cx.loops[li].edges[0];
            let ed = &cx.edges[e as usize];
            let m = cx.curves[ed.curve as usize].eval(0.5 * (ed.t0 + ed.t1));
            let _ = f;
            let mut inside: Vec<usize> = cands.into_iter().filter(|&o| cx.point_in_loop_idx(o, m)).collect();
            inside.sort_by(|&a, &b| cx.loops[a].area.total_cmp(&cx.loops[b].area));
            inside.first().copied()
        };
        cx.loops[li].outer = pick.map(|p| p as u32);
    }
    Ok(cx)
}

/// Parity of crossings of one edge against the horizontal ray `[p[0], +inf) x {p[1]}`.
/// Uses Shewchuk exact `orient2d` for lines, exact quadratic root solving over y-monotone sub-arcs for circles/ellipses,
/// and exact y-monotone root solving for quadratic/cubic Bézier curves.
pub(crate) fn edge_crosses_ray_x(ed: &Edge, curves: &[Curve], _fwd: bool, p: V2) -> bool {
    curve_winding_x(&curves[ed.curve as usize], ed.t0, ed.t1, p).abs() % 2 == 1
}

/// Signed crossing multiplicity of horizontal ray `[p[0], +inf) x {p[1]}` across canonical curve `t0 -> t1`
/// (`+1` per upward crossing at `x > p[0]`, `-1` per downward crossing at `x > p[0]`).
pub(crate) fn curve_winding_x(curve: &Curve, t0: f64, t1: f64, p: V2) -> i32 {
    match *curve {
        Curve::Line { .. } => {
            let (p0, p1) = (curve.eval(t0), curve.eval(t1));
            if (p0[1] > p[1]) != (p1[1] > p[1]) {
                let (pa, pb) = if p0[1] <= p1[1] { (p0, p1) } else { (p1, p0) };
                if orient2d(pa, pb, p) > 0.0 {
                    if p1[1] > p0[1] {
                        1
                    } else {
                        -1
                    }
                } else {
                    0
                }
            } else {
                0
            }
        }
        Curve::Circle { .. } | Curve::Ellipse { .. } => ellipse_arc_winding_x(t0, t1, curve, p),
        Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. } => bezier_arc_winding_x(t0, t1, curve, p),
    }
}

/// Signed horizontal ray-crossing count on an elliptical/circular arc `[t0, t1]` partitioned at vertical extrema.
fn ellipse_arc_winding_x(t0: f64, t1: f64, curve: &Curve, p: V2) -> i32 {
    let (cc, rx, ry, phi) = match *curve {
        Curve::Circle { c, r } => (c, r, r, 0.0),
        Curve::Ellipse { c, a, b, phi } => (c, a, b, phi),
        _ => return 0,
    };
    let (sphi, cphi) = phi.sin_cos();
    let ay = rx * sphi;
    let by = ry * cphi;
    let ry_ext_sq = ay * ay + by * by;
    if ry_ext_sq <= 0.0 {
        return 0;
    }
    let ty = by.atan2(ay);
    let dy = p[1] - cc[1];
    // Collect vertical extrema ty + k*PI strictly inside (t0, t1) to split into at most 3 y-monotone pieces.
    let mut cuts = [t0, 0.0, 0.0, 0.0, t1];
    let mut n = 1usize;
    let mut k = ((t0 - ty) / std::f64::consts::PI).floor() as i64 - 1;
    loop {
        let tk = ty + (k as f64) * std::f64::consts::PI;
        if tk >= t1 {
            break;
        }
        if tk > t0 {
            cuts[n] = tk;
            n += 1;
            if n == 4 {
                break;
            }
        }
        k += 1;
    }
    cuts[n] = t1;
    n += 1;
    cuts[..n].sort_by(f64::total_cmp);

    let shift_x = sphi * cphi * (rx * rx - ry * ry) * dy / ry_ext_sq;
    let disc_scale = rx * ry / ry_ext_sq;
    let mut w = 0i32;
    let mut prev_y = curve.eval(cuts[0])[1];
    for c in cuts[..n].windows(2) {
        let (ta, tb) = (c[0], c[1]);
        let next_y = curve.eval(tb)[1];
        if ta < tb && (prev_y > p[1]) != (next_y > p[1]) {
            let mid_sin = (0.5 * (ta + tb) - ty).sin();
            let sgn = if mid_sin <= 0.0 { 1.0 } else { -1.0 };
            let dx = sgn * disc_scale * (ry_ext_sq - dy * dy).max(0.0).sqrt();
            let x_hit = cc[0] + shift_x + dx;
            if p[0] < x_hit {
                w += if next_y > prev_y { 1 } else { -1 };
            }
        }
        prev_y = next_y;
    }
    w
}

/// Signed horizontal ray-crossing count on a quadratic or cubic Bézier sub-arc `[t0, t1]` partitioned at vertical extrema `y'(t) = 0`.
fn bezier_arc_winding_x(t0: f64, t1: f64, curve: &Curve, p: V2) -> i32 {
    let (lo, hi) = (t0.min(t1), t0.max(t1));
    if hi <= lo {
        return 0;
    }
    let mut cuts = [lo, 0.0, 0.0, hi];
    let mut n = 1usize;
    match *curve {
        Curve::QuadraticBezier { p0, p1, p2 } => {
            let denom = p0[1] - 2.0 * p1[1] + p2[1];
            if denom.abs() > 1e-30 {
                let t = (p0[1] - p1[1]) / denom;
                if t > lo && t < hi {
                    cuts[n] = t;
                    n += 1;
                }
            }
        }
        Curve::CubicBezier { p0, p1, p2, p3 } => {
            let d0 = p1[1] - p0[1];
            let d1 = p2[1] - p1[1];
            let d2 = p3[1] - p2[1];
            let a = d0 - 2.0 * d1 + d2;
            let b = 2.0 * (d1 - d0);
            let c = d0;
            let scale = a.abs().max(b.abs()).max(c.abs());
            if scale > 0.0 {
                if a.abs() <= 1e-14 * scale {
                    if b.abs() > 1e-14 * scale {
                        let t = -c / b;
                        if t > lo && t < hi {
                            cuts[n] = t;
                            n += 1;
                        }
                    }
                } else {
                    let disc = b * b - 4.0 * a * c;
                    if disc >= 0.0 {
                        let sq = disc.sqrt();
                        let q = -0.5 * (b + sq.copysign(b));
                        for t in [q / a, if q.abs() > 1e-300 { c / q } else { -b / a }] {
                            if t > lo && t < hi && cuts[1..n].iter().all(|&x| (x - t).abs() > 1e-13) {
                                cuts[n] = t;
                                n += 1;
                                if n == 3 {
                                    break;
                                }
                            }
                        }
                    }
                }
            }
        }
        _ => return 0,
    }
    cuts[n] = hi;
    n += 1;
    cuts[..n].sort_by(f64::total_cmp);

    let mut w = 0i32;
    let mut prev = curve.eval(cuts[0]);
    for c in cuts[..n].windows(2) {
        let (ta, tb) = (c[0], c[1]);
        let next = curve.eval(tb);
        if ta < tb && (prev[1] > p[1]) != (next[1] > p[1]) {
            // Safeguarded Newton-bisection on monotone y(t) - p[1] = 0 over [ta, tb]
            let (mut a, mut b) = (ta, tb);
            let mut fa = prev[1] - p[1];
            let mut t = a + (p[1] - prev[1]) / (next[1] - prev[1]) * (b - a);
            t = t.clamp(a, b);
            for _ in 0..52 {
                let pt = curve.eval(t);
                let ft = pt[1] - p[1];
                if ft == 0.0 || (b - a) <= 1e-15 {
                    break;
                }
                if (ft < 0.0) == (fa < 0.0) {
                    a = t;
                    fa = ft;
                } else {
                    b = t;
                }
                let dy = curve.deriv(t)[1];
                let cand = if dy.abs() > 1e-30 { t - ft / dy } else { f64::NAN };
                t = if cand > a && cand < b { cand } else { 0.5 * (a + b) };
            }
            let p_hit = curve.eval(t);
            if p[0] < p_hit[0] {
                let dir = if next[1] > prev[1] { 1 } else { -1 };
                w += if t1 >= t0 { dir } else { -dir };
            }
        }
        prev = next;
    }
    w
}

/// Even-odd test of `p` against a loop (used to decide which outer loop a hole belongs to and for `locate`).
pub(crate) fn point_in_loop(l: &Loop, edges: &[Edge], curves: &[Curve], p: V2) -> bool {
    let mut inside = false;
    for &(e, fwd) in &l.edges {
        if edge_crosses_ray_x(&edges[e as usize], curves, fwd, p) {
            inside = !inside;
        }
    }
    inside
}

/// Evaluates an exact 2D offset of `shape` by signed `delta` (`> 0` outward, `< 0` inward) using `join`,
/// trimming all self-intersections via planar arrangement + winding-number classification (`W > 0`).
/// Returns `(outer_shapes, hole_shapes)` where holes are oriented CCW as positive shapes to subtract.
pub(crate) fn eval_offset_2d(
    op_name: &str,
    shape: &LShape,
    delta: f64,
    join: crate::model::OffsetJoin,
) -> GeomResult<(Vec<LShape>, Vec<LShape>)> {
    use crate::model::OffsetJoin;

    if !delta.is_finite() {
        return Err(GeomError(format!("Offset2d '{}' delta must be a finite number", op_name)));
    }
    let in_segs: Vec<DSeg> = shape.local_segs().into_iter().map(|(geom, role)| DSeg { geom, role }).collect();
    let in_bb = dsegs_bbox(&in_segs);
    let in_diag = in_bb.diagonal();
    if in_diag <= 0.0 || !in_diag.is_finite() {
        return Err(GeomError(format!("Offset2d '{}' input collapsed to degenerate", op_name)));
    }
    let min_floor = (2e-9 * in_diag).max(1e-14);
    if delta == 0.0 {
        return Ok((vec![shape.clone()], vec![]));
    }

    // Exact analytic canonical fast paths
    match shape {
        LShape::Circle { c, r } => {
            let rn = r + delta;
            if !rn.is_finite() || rn <= min_floor {
                return Err(GeomError(format!(
                    "Offset2d '{}' collapsed to degenerate circle (radius {rn:.3e})",
                    op_name
                )));
            }
            return Ok((vec![LShape::Circle { c: *c, r: rn }], vec![]));
        }
        LShape::Rect { lo, hi } => {
            if delta < 0.0 {
                let w = (hi[0] - lo[0]) + 2.0 * delta;
                let h = (hi[1] - lo[1]) + 2.0 * delta;
                if w <= min_floor || h <= min_floor {
                    return Err(GeomError(format!("Offset2d '{}' collapsed to degenerate rectangle", op_name)));
                }
                return Ok((
                    vec![LShape::Rect { lo: [lo[0] - delta, lo[1] - delta], hi: [hi[0] + delta, hi[1] + delta] }],
                    vec![],
                ));
            }
            let nlo = [lo[0] - delta, lo[1] - delta];
            let nhi = [hi[0] + delta, hi[1] + delta];
            return match join {
                OffsetJoin::Round => Ok((vec![LShape::Rounded { lo: nlo, hi: nhi, r: delta }], vec![])),
                OffsetJoin::Miter => Ok((vec![LShape::Rect { lo: nlo, hi: nhi }], vec![])),
                OffsetJoin::Bevel => {
                    let segs = vec![
                        DSeg { geom: DGeom::Line { p0: [lo[0], nlo[1]], p1: [hi[0], nlo[1]] }, role: "bottom".into() },
                        DSeg { geom: DGeom::Line { p0: [hi[0], nlo[1]], p1: [nhi[0], lo[1]] }, role: "bevel_1".into() },
                        DSeg { geom: DGeom::Line { p0: [nhi[0], lo[1]], p1: [nhi[0], hi[1]] }, role: "right".into() },
                        DSeg { geom: DGeom::Line { p0: [nhi[0], hi[1]], p1: [hi[0], nhi[1]] }, role: "bevel_2".into() },
                        DSeg { geom: DGeom::Line { p0: [hi[0], nhi[1]], p1: [lo[0], nhi[1]] }, role: "top".into() },
                        DSeg { geom: DGeom::Line { p0: [lo[0], nhi[1]], p1: [nlo[0], hi[1]] }, role: "bevel_3".into() },
                        DSeg { geom: DGeom::Line { p0: [nlo[0], hi[1]], p1: [nlo[0], lo[1]] }, role: "left".into() },
                        DSeg { geom: DGeom::Line { p0: [nlo[0], lo[1]], p1: [lo[0], nlo[1]] }, role: "bevel_0".into() },
                    ];
                    Ok((vec![LShape::Contour { segs }], vec![]))
                }
            };
        }
        LShape::Rounded { lo, hi, r } => {
            let rn = r + delta;
            let w = (hi[0] - lo[0]) + 2.0 * delta;
            let h = (hi[1] - lo[1]) + 2.0 * delta;
            if w <= min_floor || h <= min_floor {
                return Err(GeomError(format!("Offset2d '{}' collapsed to degenerate rounded rect", op_name)));
            }
            if rn > min_floor {
                let nlo = [lo[0] - delta, lo[1] - delta];
                let nhi = [hi[0] + delta, hi[1] + delta];
                return Ok((vec![LShape::Rounded { lo: nlo, hi: nhi, r: rn }], vec![]));
            }
            // Inward offset exceeds corner radius: falls through to general trimmer
        }
        _ => {}
    }

    let ccw_segs = validate_and_orient_contour(in_segs, op_name)?;
    let out_diag = (in_diag + 2.0 * delta.abs()).max(1e-6);
    let seg_min = 1e-11 * out_diag;

    // Emit raw offset spans per input segment, preserving endpoints & tangents for corner joins.
    struct Span {
        t_start: V2,
        t_end: V2,
        v_end: V2,
        q_start: V2,
        q_end: V2,
        pieces: Vec<DSeg>,
    }
    let n_out = |t: V2| [t[1], -t[0]];
    let mut spans: Vec<Span> = Vec::with_capacity(ccw_segs.len());
    for s in &ccw_segs {
        let (v0, v1) = s.geom.endpoints();
        let t0 = s.geom.unit_tangent_u(0.0);
        let t1 = s.geom.unit_tangent_u(1.0);
        let q0 = add2(v0, mul2(n_out(t0), delta));
        let q1 = add2(v1, mul2(n_out(t1), delta));
        let mut pieces = Vec::new();
        match s.geom {
            DGeom::Line { .. } => {
                if dist2(q0, q1) > seg_min {
                    pieces.push(DSeg { geom: DGeom::Line { p0: q0, p1: q1 }, role: s.role.clone() });
                }
            }
            DGeom::Arc { c, r, a0, sweep } => {
                let r_off = if sweep >= 0.0 { r + delta } else { r - delta };
                if r_off > min_floor {
                    pieces.push(DSeg { geom: DGeom::Arc { c, r: r_off, a0, sweep }, role: s.role.clone() });
                }
            }
            DGeom::Ell { .. } | DGeom::EllArc { .. } | DGeom::QuadBezier { .. } | DGeom::CubicBezier { .. } => {
                let (cv, a, b) = s.geom.curve_range();
                let rev_t = matches!(s.geom, DGeom::EllArc { sweep, .. } if sweep < 0.0);
                let (t_start, t_end, tan_dir) = if rev_t { (b, a, -1.0) } else { (a, b, 1.0) };
                let n_sub = if matches!(s.geom, DGeom::Ell { .. } | DGeom::EllArc { .. }) { 64usize } else { 32usize };
                let off_pt = |u: f64| -> (V2, V2) {
                    let t = t_start + (t_end - t_start) * u;
                    let p = cv.eval(t);
                    let tan = mul2(cv.tangent(t), tan_dir);
                    (add2(p, mul2(n_out(tan), delta)), tan)
                };
                let (mut prev_p, mut prev_t) = off_pt(0.0);
                for k in 1..=n_sub {
                    let u = (k as f64) / (n_sub as f64);
                    let (cur_p, cur_t) = if k == n_sub { (q1, t1) } else { off_pt(u) };
                    let chord = sub2(cur_p, prev_p);
                    let cl = norm2(chord);
                    if cl > seg_min {
                        // Use curvature-accurate cubic Hermite when offset tangent aligns with chord (away from cusp),
                        // otherwise clean straight segment near caustics/swallowtails.
                        let cos_d = dot2(prev_t, cur_t).clamp(-1.0, 1.0);
                        let forward_ok = dot2(chord, prev_t) > 0.25 * cl && dot2(chord, cur_t) > 0.25 * cl;
                        if forward_ok && cos_d > 0.5 {
                            let half_cos = (0.5 * (1.0 + cos_d)).max(1e-6).sqrt();
                            let h = (2.0 / 3.0) * (0.5 * cl) / half_cos;
                            let cp1 = add2(prev_p, mul2(prev_t, h));
                            let cp2 = sub2(cur_p, mul2(cur_t, h));
                            pieces.push(DSeg {
                                geom: DGeom::CubicBezier { p0: prev_p, p1: cp1, p2: cp2, p3: cur_p },
                                role: s.role.clone(),
                            });
                        } else {
                            pieces.push(DSeg { geom: DGeom::Line { p0: prev_p, p1: cur_p }, role: s.role.clone() });
                        }
                        prev_p = cur_p;
                        prev_t = cur_t;
                    }
                }
            }
        }
        spans.push(Span { t_start: t0, t_end: t1, v_end: v1, q_start: q0, q_end: q1, pieces });
    }

    // Assemble raw closed chain with Round / Miter / Bevel joins (or bridges across collapsed arcs / folds).
    let mut raw: Vec<DSeg> = Vec::new();
    let ns = spans.len();
    for i in 0..ns {
        raw.extend(spans[i].pieces.iter().cloned());
        if ns == 1
            && (matches!(ccw_segs[0].geom, DGeom::Ell { .. })
                || matches!(ccw_segs[0].geom, DGeom::EllArc { sweep, .. } if sweep.abs() >= TAU - 1e-12))
        {
            // Single closed smooth curve already wraps seamlessly
            let p_last = raw.last().map(|s| s.geom.endpoints().1).unwrap_or(spans[0].q_end);
            let p_first = raw.first().map(|s| s.geom.endpoints().0).unwrap_or(spans[0].q_start);
            if dist2(p_last, p_first) > seg_min {
                raw.push(DSeg { geom: DGeom::Line { p0: p_last, p1: p_first }, role: "join".into() });
            }
            continue;
        }
        let j = (i + 1) % ns;
        let q0 = spans[i].q_end;
        let q1 = spans[j].q_start;
        if dist2(q0, q1) <= seg_min {
            continue;
        }
        let t0 = spans[i].t_end;
        let t1 = spans[j].t_start;
        let vertex = spans[i].v_end;
        let turn_cross = cross2(t0, t1);
        let turn_dot = dot2(t0, t1).clamp(-1.0, 1.0);
        let turn_ang = turn_cross.atan2(turn_dot);
        let expanding = delta * turn_cross > 1e-10;
        if expanding {
            match join {
                OffsetJoin::Round => {
                    let a0 = (q0[1] - vertex[1]).atan2(q0[0] - vertex[0]);
                    let r_arc = delta.abs();
                    if r_arc * turn_ang.abs() > seg_min {
                        raw.push(DSeg {
                            geom: DGeom::Arc { c: vertex, r: r_arc, a0, sweep: turn_ang },
                            role: format!("join_{j}"),
                        });
                    } else {
                        raw.push(DSeg { geom: DGeom::Line { p0: q0, p1: q1 }, role: format!("join_{j}") });
                    }
                }
                OffsetJoin::Bevel => {
                    raw.push(DSeg { geom: DGeom::Line { p0: q0, p1: q1 }, role: format!("join_{j}") });
                }
                OffsetJoin::Miter => {
                    let miter_lim = 4.0 * delta.abs();
                    let denom = cross2(t0, t1);
                    if denom.abs() > 1e-10 {
                        let s = cross2(sub2(q1, q0), t1) / denom;
                        let m = add2(q0, mul2(t0, s));
                        if dist2(m, vertex) <= miter_lim {
                            if dist2(q0, m) > seg_min {
                                raw.push(DSeg { geom: DGeom::Line { p0: q0, p1: m }, role: format!("miter_{j}_0") });
                            }
                            if dist2(m, q1) > seg_min {
                                raw.push(DSeg { geom: DGeom::Line { p0: m, p1: q1 }, role: format!("miter_{j}_1") });
                            }
                        } else {
                            raw.push(DSeg { geom: DGeom::Line { p0: q0, p1: q1 }, role: format!("bevel_{j}") });
                        }
                    } else {
                        raw.push(DSeg { geom: DGeom::Line { p0: q0, p1: q1 }, role: format!("join_{j}") });
                    }
                }
            }
        } else {
            raw.push(DSeg { geom: DGeom::Line { p0: q0, p1: q1 }, role: format!("fold_{j}") });
        }
    }

    if raw.is_empty() {
        return Err(GeomError(format!("Offset2d '{}' collapsed to degenerate empty region", op_name)));
    }
    let trimmed = trim_offset_contour(raw, delta, shape, op_name)?;
    let outers: Vec<LShape> = trimmed.outers.into_iter().map(|segs| LShape::Contour { segs }).collect();
    let holes: Vec<LShape> = trimmed
        .holes
        .into_iter()
        .map(|mut segs| {
            // Re-orient negative hole loops CCW so they can be subtracted via `Node::Diff`.
            for s in &mut segs {
                s.geom = s.geom.reversed();
            }
            segs.reverse();
            LShape::Contour { segs }
        })
        .collect();
    Ok((outers, holes))
}

pub(crate) struct OffsetTrimmed {
    pub outers: Vec<Vec<DSeg>>,
    pub holes: Vec<Vec<DSeg>>,
}

pub(crate) fn trim_offset_contour(
    raw_segs: Vec<DSeg>,
    delta: f64,
    input_shape: &LShape,
    op_name: &str,
) -> GeomResult<OffsetTrimmed> {
    let raw_bb = dsegs_bbox(&raw_segs);
    let diag = raw_bb.diagonal().max(1e-6);
    let tol = 1e-9 * diag;
    let band = GRAZE_K * tol;
    let min_floor = (2.0 * tol).max(1e-15 * diag);
    let center = {
        let c = raw_bb.center();
        [c[0], c[1]]
    };
    let mut curves = Curves::new(tol, center);

    #[derive(Clone)]
    struct RSeg {
        cid: u32,
        a: f64,
        b: f64,
        fwd: bool,
        closed: bool,
        bb: Aabb,
        va: u32,
        vb: u32,
        role: String,
    }
    let mut rverts: Vec<V2> = Vec::new();
    let mut push_rv = |p: V2| -> u32 {
        let id = rverts.len() as u32;
        rverts.push(p);
        id
    };
    let mut segs: Vec<RSeg> = Vec::with_capacity(raw_segs.len());
    for ds in &raw_segs {
        match ds.geom {
            DGeom::Line { p0, p1 } => {
                if dist2(p0, p1) <= min_floor {
                    continue;
                }
                let (cid, rev) = curves.line(p0, p1);
                let cv = &curves.list[cid as usize];
                let (ta, tb) = (cv.closest(p0).0, cv.closest(p1).0);
                let (a, b, va, vb) =
                    if ta <= tb { (ta, tb, push_rv(p0), push_rv(p1)) } else { (tb, ta, push_rv(p1), push_rv(p0)) };
                segs.push(RSeg {
                    cid,
                    a,
                    b,
                    fwd: !rev,
                    closed: false,
                    bb: cv.bbox(a, b).pad(band),
                    va,
                    vb,
                    role: ds.role.clone(),
                });
            }
            DGeom::Arc { c, r, a0, sweep } => {
                if r * sweep.abs() <= min_floor {
                    continue;
                }
                let cid = curves.add(Curve::Circle { c, r });
                let (a_lo, span, fwd) = if sweep >= 0.0 {
                    (a0.rem_euclid(TAU), sweep, true)
                } else {
                    ((a0 + sweep).rem_euclid(TAU), -sweep, false)
                };
                let closed = span >= TAU - 1e-12;
                let cv = &curves.list[cid as usize];
                let (va, vb) = if closed { (0, 0) } else { (push_rv(cv.eval(a_lo)), push_rv(cv.eval(a_lo + span))) };
                segs.push(RSeg {
                    cid,
                    a: a_lo,
                    b: a_lo + span,
                    fwd,
                    closed,
                    bb: cv.bbox(a_lo, a_lo + span).pad(band),
                    va,
                    vb,
                    role: ds.role.clone(),
                });
            }
            DGeom::Ell { c, a: ea, b: eb, phi } => {
                let cid = curves.add(canonical_ellipse(c, ea, eb, phi, 0.0));
                let cv = &curves.list[cid as usize];
                segs.push(RSeg {
                    cid,
                    a: 0.0,
                    b: TAU,
                    fwd: true,
                    closed: true,
                    bb: cv.bbox(0.0, TAU).pad(band),
                    va: 0,
                    vb: 0,
                    role: ds.role.clone(),
                });
            }
            DGeom::EllArc { c, a: ea, b: eb, phi, a0, sweep } => {
                let (cv_cand, t_lo, t_hi) = crate::prim::canonical_ellipse_range(c, ea, eb, phi, a0, sweep);
                if cv_cand.length(t_lo, t_hi) <= min_floor {
                    continue;
                }
                let cid = curves.add(cv_cand);
                let closed = (t_hi - t_lo) >= TAU - 1e-12;
                let cv = &curves.list[cid as usize];
                let (va, vb) = if closed { (0, 0) } else { (push_rv(cv.eval(t_lo)), push_rv(cv.eval(t_hi))) };
                segs.push(RSeg {
                    cid,
                    a: t_lo,
                    b: t_hi,
                    fwd: sweep >= 0.0,
                    closed,
                    bb: cv.bbox(t_lo, t_hi).pad(band),
                    va,
                    vb,
                    role: ds.role.clone(),
                });
            }
            DGeom::QuadBezier { p0, p1, p2 } => {
                let cv_c = Curve::QuadraticBezier { p0, p1, p2 };
                if cv_c.length(0.0, 1.0) <= min_floor {
                    continue;
                }
                let (cid, rev) = curves.bezier(cv_c);
                let (va, vb) = if !rev { (push_rv(p0), push_rv(p2)) } else { (push_rv(p2), push_rv(p0)) };
                segs.push(RSeg {
                    cid,
                    a: 0.0,
                    b: 1.0,
                    fwd: !rev,
                    closed: false,
                    bb: curves.list[cid as usize].bbox(0.0, 1.0).pad(band),
                    va,
                    vb,
                    role: ds.role.clone(),
                });
            }
            DGeom::CubicBezier { p0, p1, p2, p3 } => {
                let cv_c = Curve::CubicBezier { p0, p1, p2, p3 };
                if cv_c.length(0.0, 1.0) <= min_floor {
                    continue;
                }
                let (cid, rev) = curves.bezier(cv_c);
                let (va, vb) = if !rev { (push_rv(p0), push_rv(p3)) } else { (push_rv(p3), push_rv(p0)) };
                segs.push(RSeg {
                    cid,
                    a: 0.0,
                    b: 1.0,
                    fwd: !rev,
                    closed: false,
                    bb: curves.list[cid as usize].bbox(0.0, 1.0).pad(band),
                    va,
                    vb,
                    role: ds.role.clone(),
                });
            }
        }
    }
    if segs.is_empty() {
        return Err(GeomError(format!("Offset2d '{}' collapsed to degenerate empty region", op_name)));
    }

    let eps_t = |s: &RSeg| 4.0 * tol / speed(&curves.list[s.cid as usize]);
    let mut splits: Vec<Vec<u32>> = vec![vec![]; segs.len()];
    let mut order: Vec<usize> = (0..segs.len()).collect();
    order.sort_by(|&i, &j| segs[i].bb.lo[0].total_cmp(&segs[j].bb.lo[0]).then(i.cmp(&j)));
    for k in 0..order.len() {
        let i = order[k];
        for &j in &order[k + 1..] {
            if segs[j].bb.lo[0] > segs[i].bb.hi[0] {
                break;
            }
            if !segs[i].bb.overlaps(&segs[j].bb) {
                continue;
            }
            let (ci, cj) = (&curves.list[segs[i].cid as usize], &curves.list[segs[j].cid as usize]);
            let inter = intersect(ci, cj, (segs[i].a, segs[i].b), (segs[j].a, segs[j].b), tol, GRAZE_K);
            if inter.near {
                for (a_idx, b_idx) in [(i, j), (j, i)] {
                    let (sa, sb) = (&segs[a_idx], &segs[b_idx]);
                    if sa.closed {
                        continue;
                    }
                    let ca = &curves.list[sa.cid as usize];
                    let cb = &curves.list[sb.cid as usize];
                    for &(v, t) in &[(sa.va, sa.a), (sa.vb, sa.b)] {
                        let p = ca.eval(t);
                        let (tb, q) = cb.closest(p);
                        if dist2(p, q) <= band && cb.in_range(tb, sb.a, sb.b, eps_t(sb)) {
                            splits[b_idx].push(v);
                        }
                    }
                }
                continue;
            }
            for &h in &inter.hits {
                let (ti, tj) = (ci.closest(h.p).0, cj.closest(h.p).0);
                if ci.in_range(ti, segs[i].a, segs[i].b, eps_t(&segs[i]))
                    && cj.in_range(tj, segs[j].a, segs[j].b, eps_t(&segs[j]))
                {
                    let v = push_rv(h.p);
                    splits[i].push(v);
                    splits[j].push(v);
                }
            }
            for &g in &inter.graze {
                let (ti, tj) = (ci.closest(g).0, cj.closest(g).0);
                if ci.in_range(ti, segs[i].a, segs[i].b, eps_t(&segs[i]))
                    && cj.in_range(tj, segs[j].a, segs[j].b, eps_t(&segs[j]))
                {
                    let v = push_rv(g);
                    splits[i].push(v);
                    splits[j].push(v);
                }
            }
        }
    }

    let mut closed_seam: Vec<Option<u32>> = vec![None; segs.len()];
    for (i, s) in segs.iter().enumerate() {
        if s.closed && splits[i].is_empty() {
            let p = curves.list[s.cid as usize].eval(s.a);
            closed_seam[i] = Some(push_rv(p));
        }
    }

    // Canonical vertex clustering within `cluster_tol = 4 * tol` (deterministic DSU)
    let c_tol = (4.0 * tol).max(1e-13 * diag);
    let cell_w = (c_tol * (1.0 + 1e-9)).max(1e-300);
    let cell_of = |p: V2| ((p[0] / cell_w).floor() as i64, (p[1] / cell_w).floor() as i64);
    let mut vgrid: BTreeMap<(i64, i64), Vec<u32>> = BTreeMap::new();
    for (i, &p) in rverts.iter().enumerate() {
        vgrid.entry(cell_of(p)).or_default().push(i as u32);
    }
    let mut dsu = Dsu::new(rverts.len());
    for (i, &pi) in rverts.iter().enumerate() {
        let (cx, cy) = cell_of(pi);
        for dx in -1..=1 {
            for dy in -1..=1 {
                if let Some(bucket) = vgrid.get(&(cx + dx, cy + dy)) {
                    for &j in bucket {
                        if (i as u32) < j && dist2(pi, rverts[j as usize]) <= c_tol {
                            dsu.union(i as u32, j);
                        }
                    }
                }
            }
        }
    }
    let mut comp_map: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for i in 0..rverts.len() {
        comp_map.entry(dsu.find(i as u32)).or_default().push(i);
    }
    let mut cluster_list: Vec<(V2, Vec<usize>)> = comp_map
        .into_values()
        .map(|members| {
            let sum = members.iter().fold([0.0, 0.0], |acc, &m| add2(acc, rverts[m]));
            (mul2(sum, 1.0 / (members.len() as f64)), members)
        })
        .collect();
    cluster_list.sort_by(|a, b| a.0[0].total_cmp(&b.0[0]).then(a.0[1].total_cmp(&b.0[1])));
    let mut remap = vec![0u32; rverts.len()];
    let mut vpos = Vec::with_capacity(cluster_list.len());
    for (vid, (pt, members)) in cluster_list.into_iter().enumerate() {
        vpos.push(pt);
        for m in members {
            remap[m] = vid as u32;
        }
    }
    for (i, s) in segs.iter_mut().enumerate() {
        for v in &mut splits[i] {
            *v = remap[*v as usize];
        }
        if let Some(sm) = &mut closed_seam[i] {
            *sm = remap[*sm as usize];
        }
        if !s.closed {
            s.va = remap[s.va as usize];
            s.vb = remap[s.vb as usize];
            let cv = &curves.list[s.cid as usize];
            s.a = snapped_param(cv, vpos[s.va as usize], s.a);
            s.b = snapped_param(cv, vpos[s.vb as usize], s.b);
        }
    }

    // Split into directed sub-segments preserving signed multiplicity
    struct RSub {
        cid: u32,
        t0: f64,
        t1: f64,
        v0: u32,
        v1: u32,
        mult: i32,
        role: String,
    }
    let mut rsubs: Vec<RSub> = Vec::new();
    for (i, s) in segs.iter().enumerate() {
        let cv = &curves.list[s.cid as usize];
        let eps = eps_t(s);
        let mut uniq = splits[i].clone();
        uniq.sort_unstable();
        uniq.dedup();
        let ref_mid = 0.5 * (s.a + s.b);
        let mut inner: Vec<(f64, u32)> = uniq
            .iter()
            .filter_map(|&v| {
                if !s.closed && (v == s.va || v == s.vb) {
                    return None;
                }
                let t = if s.closed {
                    cv.param_in(cv.closest(vpos[v as usize]).0, s.a)
                } else {
                    snapped_param(cv, vpos[v as usize], ref_mid)
                };
                if s.closed || (t > s.a + eps && t < s.b - eps) {
                    Some((t, v))
                } else {
                    None
                }
            })
            .collect();
        inner.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
        inner.dedup_by_key(|x| x.1);
        let mut push_sub = |t0: f64, t1: f64, v0: u32, v1: u32| {
            if !s.closed && v0 == v1 {
                return;
            }
            if cv.length(t0, t1) <= min_floor {
                return;
            }
            rsubs.push(RSub { cid: s.cid, t0, t1, v0, v1, mult: if s.fwd { 1 } else { -1 }, role: s.role.clone() });
        };
        if s.closed {
            if inner.is_empty() {
                let v = closed_seam[i].unwrap();
                push_sub(s.a, s.b, v, v);
            } else {
                for k in 0..inner.len() {
                    let (t0, v0) = inner[k];
                    let (t1, v1) = if k + 1 < inner.len() { inner[k + 1] } else { (inner[0].0 + TAU, inner[0].1) };
                    push_sub(t0, t1, v0, v1);
                }
            }
        } else {
            let mut pts = vec![(s.a, s.va)];
            pts.extend(inner);
            pts.push((s.b, s.vb));
            for w in pts.windows(2) {
                push_sub(w[0].0, w[1].0, w[0].1, w[1].1);
            }
        }
    }
    if rsubs.is_empty() {
        return Err(GeomError(format!("Offset2d '{}' collapsed to degenerate empty region", op_name)));
    }

    // Coalesce identical edges, cancelling opposite-orientation overlaps (`mult == 0`)
    let mut sidx: Vec<usize> = (0..rsubs.len()).collect();
    sidx.sort_by(|&a, &b| {
        let (x, y) = (&rsubs[a], &rsubs[b]);
        (x.cid, x.v0, x.v1).cmp(&(y.cid, y.v0, y.v1)).then((x.t1 - x.t0).total_cmp(&(y.t1 - y.t0)))
    });
    let mut merged: Vec<RSub> = Vec::new();
    let mut taken: Vec<Option<RSub>> = rsubs.into_iter().map(Some).collect();
    for k in sidx {
        let sub = taken[k].take().unwrap();
        if let Some(m) = merged.last_mut() {
            let pt = 8.0 * tol / speed(&curves.list[sub.cid as usize]);
            if m.cid == sub.cid && m.v0 == sub.v0 && m.v1 == sub.v1 && ((m.t1 - m.t0) - (sub.t1 - sub.t0)).abs() <= pt {
                m.mult += sub.mult;
                continue;
            }
        }
        merged.push(sub);
    }
    merged.retain(|e| e.mult != 0);
    if merged.is_empty() {
        return Err(GeomError(format!("Offset2d '{}' collapsed to degenerate zero area", op_name)));
    }

    // Reindex compact vertices used by `merged`
    let mut uv_map: BTreeMap<u32, u32> = BTreeMap::new();
    let mut pos: Vec<V2> = Vec::new();
    for e in &mut merged {
        for v in [&mut e.v0, &mut e.v1] {
            *v = *uv_map.entry(*v).or_insert_with(|| {
                let id = pos.len() as u32;
                pos.push(vpos[*v as usize]);
                id
            });
        }
    }
    let nv = pos.len();
    let ne = merged.len();
    let edge_lens: Vec<f64> = merged.iter().map(|e| curves.list[e.cid as usize].length(e.t0, e.t1)).collect();

    // Sort outgoing half-edges CCW around every vertex (branch cut + curvature + probe)
    #[derive(Clone, Copy)]
    struct OHe {
        raw_ang: f64,
        rel_ang: f64,
        dir: V2,
        k_out: f64,
        h: usize,
    }
    let mut out_he: Vec<Vec<OHe>> = vec![vec![]; nv];
    for (ei, e) in merged.iter().enumerate() {
        let cv = &curves.list[e.cid as usize];
        let df = cv.tangent(e.t0);
        let db = mul2(cv.tangent(e.t1), -1.0);
        out_he[e.v0 as usize].push(OHe {
            raw_ang: df[1].atan2(df[0]),
            rel_ang: 0.0,
            dir: df,
            k_out: cv.curvature(e.t0),
            h: 2 * ei,
        });
        out_he[e.v1 as usize].push(OHe {
            raw_ang: db[1].atan2(db[0]),
            rel_ang: 0.0,
            dir: db,
            k_out: -cv.curvature(e.t1),
            h: 2 * ei + 1,
        });
    }
    let sample_at_ds = |h: usize, vp: V2, t_ref: V2, ds: f64| -> V2 {
        let e = &merged[h / 2];
        let cv = &curves.list[e.cid as usize];
        let fwd = h.is_multiple_of(2);
        let t_start = if fwd { e.t0 } else { e.t1 };
        let sgn = if fwd { 1.0 } else { -1.0 };
        let p_start = cv.eval(t_start);
        let sp = norm2(cv.deriv(t_start)).max(1e-30);
        let mut t = (t_start + sgn * (ds / sp)).clamp(e.t0, e.t1);
        for _ in 0..6 {
            let f = dot2(sub2(cv.eval(t), p_start), t_ref) - ds;
            let df = dot2(cv.deriv(t), t_ref);
            if df.abs() <= 1e-30 {
                break;
            }
            let step = f / df;
            t = (t - step).clamp(e.t0, e.t1);
            if step.abs() <= 1e-15 {
                break;
            }
        }
        add2(vp, sub2(cv.eval(t), p_start))
    };
    let mut out_ord: Vec<Vec<usize>> = vec![vec![]; nv];
    let mut he_pos = vec![0usize; 2 * ne];
    for (v, list) in out_he.iter_mut().enumerate() {
        if list.len() > 1 {
            let mut angs: Vec<f64> = list.iter().map(|x| x.raw_ang).collect();
            angs.sort_by(f64::total_cmp);
            let mut best_gap = -1.0;
            let mut phi_cut = -std::f64::consts::PI;
            for i in 0..angs.len() {
                let a = angs[i];
                let b = if i + 1 < angs.len() { angs[i + 1] } else { angs[0] + TAU };
                if b - a > best_gap {
                    best_gap = b - a;
                    phi_cut = a + 0.5 * (b - a);
                }
            }
            for item in list.iter_mut() {
                item.rel_ang = (item.raw_ang - phi_cut).rem_euclid(TAU);
            }
            list.sort_by(|a, b| a.rel_ang.total_cmp(&b.rel_ang).then(a.h.cmp(&b.h)));
            let mut g0 = 0;
            while g0 < list.len() {
                let mut g1 = g0 + 1;
                while g1 < list.len() {
                    let prev = &list[g1 - 1];
                    let curr = &list[g1];
                    let len_min = edge_lens[prev.h / 2].min(edge_lens[curr.h / 2]).max(1e-30);
                    let tang_tol =
                        (1e-9_f64).max(8.0 * tol * (prev.k_out.abs().max(curr.k_out.abs()) + 1.0 / len_min)).min(1e-3);
                    if dot2(prev.dir, curr.dir) > 0.0 && cross2(prev.dir, curr.dir).abs() <= tang_tol {
                        g1 += 1;
                    } else {
                        break;
                    }
                }
                if g1 - g0 >= 2 {
                    let group = &mut list[g0..g1];
                    let sum_dir = group.iter().fold([0.0, 0.0], |acc, it| add2(acc, it.dir));
                    let t_ref = {
                        let nl = norm2(sum_dir);
                        if nl > 1e-30 {
                            mul2(sum_dir, 1.0 / nl)
                        } else {
                            group[0].dir
                        }
                    };
                    let min_len = group.iter().map(|it| edge_lens[it.h / 2]).fold(f64::INFINITY, f64::min);
                    let max_k = group.iter().map(|it| it.k_out.abs()).fold(0.0_f64, f64::max);
                    let ds_probe = (0.02 * min_len)
                        .min(if max_k > 1e-30 { 0.1 / max_k } else { 0.02 * min_len })
                        .clamp(1e-6 * min_len, 0.25 * min_len);
                    let vp = pos[v];
                    group.sort_by(|a, b| {
                        let dk = 1e-6 * (1.0 + a.k_out.abs() + b.k_out.abs());
                        if (a.k_out - b.k_out).abs() > dk {
                            return a.k_out.total_cmp(&b.k_out);
                        }
                        let pa = sample_at_ds(a.h, vp, t_ref, ds_probe);
                        let pb = sample_at_ds(b.h, vp, t_ref, ds_probe);
                        let ori = orient2d(vp, pa, pb);
                        if ori > 0.0 {
                            Ordering::Less
                        } else if ori < 0.0 {
                            Ordering::Greater
                        } else {
                            a.h.cmp(&b.h)
                        }
                    });
                }
                g0 = g1;
            }
        }
        out_ord[v] = list.iter().map(|it| it.h).collect();
        for (idx_h, &h) in out_ord[v].iter().enumerate() {
            he_pos[h] = idx_h;
        }
    }

    let origin = |h: usize| -> usize {
        if h.is_multiple_of(2) {
            merged[h / 2].v0 as usize
        } else {
            merged[h / 2].v1 as usize
        }
    };
    let next_he = |h: usize| -> usize {
        let tw = h ^ 1;
        let v = origin(tw);
        let l = &out_ord[v];
        l[(he_pos[tw] + l.len() - 1) % l.len()]
    };

    // Walk all face-boundary cycles and determine immediate-left keep mask by exact winding number W(p_probe)
    let mut seen_he = vec![false; 2 * ne];
    let mut he_to_cyc = vec![usize::MAX; 2 * ne];
    struct OffCyc {
        keep: bool,
    }
    let mut off_cycs: Vec<OffCyc> = Vec::new();
    let vert_ys: Vec<f64> = pos.iter().map(|p| p[1]).collect();

    let winding_at = |p: V2| -> i32 {
        let mut w = 0i32;
        for e in &merged {
            w += e.mult * curve_winding_x(&curves.list[e.cid as usize], e.t0, e.t1, p);
        }
        w
    };

    let ray_clear_dist = |p0: V2, dir: V2, skip_edge: usize| -> f64 {
        let ray = Curve::Line { o: p0, d: dir };
        let mut min_s = f64::INFINITY;
        for (ei, e) in merged.iter().enumerate() {
            let cv = &curves.list[e.cid as usize];
            let inter = intersect(&ray, cv, (0.0, diag * 2.0), (e.t0, e.t1), tol, 0.0);
            for pt in inter.hits.iter().map(|h| h.p).chain(inter.graze.iter().copied()) {
                let tc = cv.closest(pt).0;
                if !cv.in_range(tc, e.t0, e.t1, 1e-6) {
                    continue;
                }
                let s = dot2(sub2(pt, p0), dir);
                if s > (if ei == skip_edge { 1e-6 * edge_lens[ei] } else { 1e-12 * diag }) {
                    min_s = min_s.min(s);
                }
            }
        }
        min_s
    };

    for h0 in 0..2 * ne {
        if seen_he[h0] {
            continue;
        }
        let mut hes = Vec::new();
        let mut h = h0;
        let cyc_id = off_cycs.len();
        loop {
            seen_he[h] = true;
            he_to_cyc[h] = cyc_id;
            hes.push(h);
            h = next_he(h);
            if h == h0 {
                break;
            }
            if seen_he[h] {
                return Err(GeomError(format!("Offset2d '{}' failed to decompose planar graph", op_name)));
            }
        }

        // Select an interior probe strictly on the immediate LEFT of this cycle away from vertices & other edges.
        let mut probe_opt: Option<V2> = None;
        let mut best_clear = -1.0_f64;
        for &ch in &hes {
            let ei = ch / 2;
            let e = &merged[ei];
            let cv = &curves.list[e.cid as usize];
            let fwd = ch.is_multiple_of(2);
            for &frac in &[0.5, 0.37, 0.63] {
                let tm = e.t0 + (e.t1 - e.t0) * frac;
                let pm = cv.eval(tm);
                let tan = if fwd { cv.tangent(tm) } else { mul2(cv.tangent(tm), -1.0) };
                let n_left = [-tan[1], tan[0]];
                let d_hit = ray_clear_dist(pm, n_left, ei);
                let step = (0.25 * edge_lens[ei]).min(0.45 * d_hit);
                if step <= min_floor {
                    continue;
                }
                let cand = add2(pm, mul2(n_left, step));
                if vert_ys.iter().all(|&vy| (vy - cand[1]).abs() > 1e-11 * diag) && step > best_clear {
                    best_clear = step;
                    probe_opt = Some(cand);
                }
            }
        }
        let keep = if let Some(probe) = probe_opt {
            winding_at(probe) > 0 && (delta >= 0.0 || input_shape.sdf(probe) < 0.0)
        } else {
            false
        };
        off_cycs.push(OffCyc { keep });
    }

    // Build boundary half-edges where kept(left) == true && kept(right) == false
    let mut bnd_fwd = vec![false; 2 * ne];
    let mut bnd_out: Vec<Vec<usize>> = vec![vec![]; nv];
    let mut nb = 0usize;
    for ei in 0..ne {
        let kl = off_cycs[he_to_cyc[2 * ei]].keep;
        let kr = off_cycs[he_to_cyc[2 * ei + 1]].keep;
        if kl != kr {
            let h = if kl { 2 * ei } else { 2 * ei + 1 };
            bnd_fwd[h] = true;
            bnd_out[origin(h)].push(h);
            nb += 1;
        }
    }
    if nb == 0 {
        return Err(GeomError(format!("Offset2d '{}' collapsed to degenerate empty region", op_name)));
    }

    // Trace closed boundary loops along `(bnd_out)` using the planar rotation system `out_ord`
    let curve_to_dgeom = |cid: u32, t0: f64, t1: f64, fwd: bool| -> DGeom {
        let cv = &curves.list[cid as usize];
        match *cv {
            Curve::Line { .. } => {
                let (p0, p1) = (cv.eval(t0), cv.eval(t1));
                if fwd {
                    DGeom::Line { p0, p1 }
                } else {
                    DGeom::Line { p0: p1, p1: p0 }
                }
            }
            Curve::Circle { c, r } => {
                let span = t1 - t0;
                if fwd {
                    DGeom::Arc { c, r, a0: t0, sweep: span }
                } else {
                    DGeom::Arc { c, r, a0: t1, sweep: -span }
                }
            }
            Curve::Ellipse { c, a, b, phi } => {
                let span = t1 - t0;
                if span >= TAU - 1e-12 {
                    DGeom::Ell { c, a, b, phi }
                } else if fwd {
                    DGeom::EllArc { c, a, b, phi, a0: t0, sweep: span }
                } else {
                    DGeom::EllArc { c, a, b, phi, a0: t1, sweep: -span }
                }
            }
            Curve::QuadraticBezier { p0, p1, p2 } => {
                let g =
                    DGeom::QuadBezier { p0, p1, p2 }.trim_params(t0, t1).unwrap_or(DGeom::QuadBezier { p0, p1, p2 });
                if fwd {
                    g
                } else {
                    g.reversed()
                }
            }
            Curve::CubicBezier { p0, p1, p2, p3 } => {
                let g = DGeom::CubicBezier { p0, p1, p2, p3 }.trim_params(t0, t1).unwrap_or(DGeom::CubicBezier {
                    p0,
                    p1,
                    p2,
                    p3,
                });
                if fwd {
                    g
                } else {
                    g.reversed()
                }
            }
        }
    };

    let next_bnd = |h: usize| -> Option<usize> {
        let tw = h ^ 1;
        let v = origin(tw);
        let l = &out_ord[v];
        let start_idx = he_pos[tw];
        for step in 1..=l.len() {
            let cand = l[(start_idx + l.len() - step) % l.len()];
            if bnd_fwd[cand] {
                return Some(cand);
            }
        }
        None
    };

    let mut used_bnd = vec![false; 2 * ne];
    let mut outers: Vec<Vec<DSeg>> = Vec::new();
    let mut holes: Vec<Vec<DSeg>> = Vec::new();
    let mut total_area = 0.0_f64;
    let mut total_perim = 0.0_f64;
    for h0 in 0..2 * ne {
        if !bnd_fwd[h0] || used_bnd[h0] {
            continue;
        }
        let mut hes = Vec::new();
        let mut h = h0;
        loop {
            used_bnd[h] = true;
            hes.push(h);
            h = next_bnd(h).ok_or_else(|| GeomError(format!("Offset2d '{}' collapsed to open boundary", op_name)))?;
            if h == h0 {
                break;
            }
            if used_bnd[h] {
                return Err(GeomError(format!("Offset2d '{}' collapsed to non-manifold boundary", op_name)));
            }
        }
        // Merge consecutive segments sharing the same curve & role before converting to DSegs
        let mut dsegs: Vec<DSeg> = Vec::with_capacity(hes.len());
        let mut area2 = 0.0_f64;
        for ch in hes {
            let ei = ch / 2;
            let fwd = ch.is_multiple_of(2);
            let e = &merged[ei];
            let cv = &curves.list[e.cid as usize];
            let g = cv.green(e.t0, e.t1, center);
            area2 += if fwd { g } else { -g };
            total_perim += edge_lens[ei];
            dsegs.push(DSeg { geom: curve_to_dgeom(e.cid, e.t0, e.t1, fwd), role: e.role.clone() });
        }
        let loop_area = 0.5 * area2;
        total_area += loop_area;
        if loop_area > 0.0 {
            outers.push(dsegs);
        } else {
            holes.push(dsegs);
        }
    }
    if outers.is_empty()
        || total_area <= min_floor * total_perim.max(min_floor)
        || total_area / total_perim.max(1e-30) <= min_floor
    {
        return Err(GeomError(format!(
            "Offset2d '{}' collapsed to degenerate thin/zero area ({total_area:.3e})",
            op_name
        )));
    }
    Ok(OffsetTrimmed { outers, holes })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eval::Tier;
    use crate::model::Model;
    use crate::scene::Node;
    use std::f64::consts::PI;
    use std::sync::Arc;

    fn test_scene_2d(prims: Vec<Arc<Prim>>, reg_names: &[(&str, u32, usize)]) -> Scene {
        let mut bounds = Aabb::EMPTY;
        for p in &prims {
            bounds = bounds.union(&p.bbox);
        }
        let regions = reg_names
            .iter()
            .map(|&(name, feature, leaf)| RegionX {
                name: name.into(),
                kind: RegionKind::Material,
                feature,
                pinned_id: None,
                expr: Node::Prim(leaf),
                parent: None,
                pml: None,
            })
            .collect();
        Scene {
            dim: 2,
            env: Default::default(),
            prims,
            regions,
            sheets: vec![],
            imprints: vec![],
            generated_regions: std::collections::BTreeSet::new(),
            split_wires: vec![],
            pins: vec![],
            bounds,
            warnings: vec![],
            naming: NameScheme::Feature,
            axis: 2,
            auto_tags: vec![],
            outward_pmls: vec![],
            bvh3: std::sync::OnceLock::new(),
        }
    }

    #[test]
    fn verts_cluster_order_independent_canonical_centroid() {
        let tol = 1e-9;
        let band = GRAZE_K * tol;
        let raw = [
            ([0.0, 0.0], "a.p0"),
            ([0.4e-9, 0.0], "b.p0"),
            ([0.0, 0.3e-9], "c.p0"),
            ([0.5e-9, 0.5e-9], "d.p0"),
            ([1.0, 2.0], "far.p0"),
        ];
        let mut results = vec![];
        for perm in [[0, 1, 2, 3, 4], [3, 4, 1, 0, 2], [4, 2, 0, 3, 1]] {
            let mut v = Verts::new(tol, band);
            let mut ids = [0u32; 5];
            for idx in perm {
                let (pt, nm) = raw[idx];
                ids[idx] = v.push_raw(pt, &|| nm.to_string());
            }
            let (cv, remap) = v.cluster().unwrap();
            assert_eq!(cv.p.len(), 2);
            let c0 = remap[ids[0] as usize];
            for k in 1..4 {
                assert_eq!(remap[ids[k] as usize], c0);
            }
            assert_ne!(remap[ids[4] as usize], c0);
            results.push(cv.p[c0 as usize]);
        }
        assert_eq!(results[0][0].to_bits(), results[1][0].to_bits());
        assert_eq!(results[0][1].to_bits(), results[1][1].to_bits());
        assert_eq!(results[0][0].to_bits(), results[2][0].to_bits());
        assert_eq!(results[0][1].to_bits(), results[2][1].to_bits());
    }

    #[test]
    fn verts_cluster_rejects_chain_diameter_exceeding_64_tol() {
        let tol = 1e-9;
        let band = GRAZE_K * tol;
        let mut v = Verts::new(tol, band);
        for k in 0..80 {
            let _ = v.push_raw([(k as f64) * 0.9 * tol, 0.0], &|| format!("chain.{k}"));
        }
        let err = v.cluster().err().expect("chain > 64*tol diameter must fail").0;
        assert!(err.contains("diameter"), "{err}");
    }

    #[test]
    fn verts_cluster_rejects_inter_cluster_centroid_within_tol() {
        let tol = 1e-9;
        let band = GRAZE_K * tol;
        let mut v = Verts::new(tol, band);
        let r = 1.05 * tol;
        for k in 0..12 {
            let th = TAU * (k as f64) / 12.0;
            v.push_raw([r * th.cos(), r * th.sin()], &|| format!("ring.{k}"));
        }
        v.push_raw([0.0, 0.0], &|| "center".to_string());
        let err = v.cluster().err().expect("centroid collision within tol must fail").0;
        assert!(err.contains("centroids"), "{err}");
    }

    #[test]
    fn exact_circle_and_ellipse_ray_crossing_sub_chord_precision() {
        let curves =
            vec![Curve::Circle { c: [0.0, 0.0], r: 1.0 }, Curve::Ellipse { c: [2.0, 1.0], a: 1.8, b: 0.6, phi: 0.55 }];
        let mk_edge = |cid: u32, t0: f64, t1: f64| Edge {
            name: String::new(),
            curve: cid,
            t0,
            t1,
            v0: 0,
            v1: 0,
            left: None,
            right: None,
            prov: vec![],
            owner_prims: vec![],
            length: 0.0,
            bbox: Aabb::EMPTY,
        };
        let circle_edges = [mk_edge(0, 0.0, TAU)];
        let ell_edges = [mk_edge(1, 0.0, 2.3), mk_edge(1, 2.3, TAU)];
        for &ang in &[0.123, 1.4, 2.7, 4.1, 5.5] {
            let p_c = curves[0].eval(ang);
            let r_in = [p_c[0] * (1.0 - 1e-11), p_c[1] * (1.0 - 1e-11)];
            let r_out = [p_c[0] * (1.0 + 1e-11), p_c[1] * (1.0 + 1e-11)];
            assert!(edge_crosses_ray_x(&circle_edges[0], &curves, true, r_in), "circle inside at {ang}");
            assert!(!edge_crosses_ray_x(&circle_edges[0], &curves, true, r_out), "circle outside at {ang}");

            let p_e = curves[1].eval(ang);
            let d_in = [2.0 + (p_e[0] - 2.0) * (1.0 - 1e-11), 1.0 + (p_e[1] - 1.0) * (1.0 - 1e-11)];
            let d_out = [2.0 + (p_e[0] - 2.0) * (1.0 + 1e-11), 1.0 + (p_e[1] - 1.0) * (1.0 + 1e-11)];
            let parity =
                |pt: V2| ell_edges.iter().fold(false, |acc, ed| acc ^ edge_crosses_ray_x(ed, &curves, true, pt));
            assert!(parity(d_in), "ellipse inside at {ang}");
            assert!(!parity(d_out), "ellipse outside at {ang}");
        }
    }

    #[test]
    fn smooth_tangent_straight_to_circle_and_circle_to_circle_junctions() {
        // 1. Straight-to-circle smooth tangent junctions: a RoundedRect inscribed in its exact bounding Rect!
        // All 8 arc-to-line vertices have collinear outgoing straight & circular half-edges broken by curvature.
        let mut m = Model::new_2d();
        let clad = m.rect("clad", (0.0, 0.0), (2.0, 1.0));
        let core = m.rounded_rect("core", (0.0, 0.0), (2.0, 1.0), 0.3);
        m.overlay(&[("clad", clad), ("core", core)]);
        let ev = m.eval(Tier::Complex).unwrap();
        let cx = ev.complex();
        cx.check().unwrap();
        let core_area = 2.0 - (4.0 - PI) * 0.09;
        let clad_area = 2.0 - core_area;
        assert!((cx.regions[0].measure - clad_area).abs() < 1e-12, "clad: {} vs {clad_area}", cx.regions[0].measure);
        assert!((cx.regions[1].measure - core_area).abs() < 1e-12, "core: {} vs {core_area}", cx.regions[1].measure);

        // 2. Circle-to-circle smooth tangent junction (including +/-pi horizontal tangent!):
        // Two Contour discs of radii r1 = 1.0 (center [0, 1]) and r2 = 0.5 (center [0, 0.5]) sharing an explicit
        // vertex at [0.0, 0.0] where BOTH circles have horizontal tangent [+/-1, 0] and curvatures 1.0 vs 2.0!
        let make_two_arc_disc = |feat: u32, name: &str, cy: f64, r: f64| -> Arc<Prim> {
            // Split circle into two semicircles so [0.0, 0.0] (angle -PI/2 = 3*PI/2) is an explicit shared vertex!
            let segs = vec![
                DSeg { geom: DGeom::Arc { c: [0.0, cy], r, a0: -0.5 * PI, sweep: PI }, role: "right".into() },
                DSeg { geom: DGeom::Arc { c: [0.0, cy], r, a0: 0.5 * PI, sweep: PI }, role: "left".into() },
            ];
            Arc::new(Prim::new(feat, name.into(), LShape::Contour { segs }, Xf2::ID, false).unwrap())
        };
        let p_big = make_two_arc_disc(1, "big_disc", 1.0, 1.0);
        let p_small = make_two_arc_disc(2, "small_disc", 0.5, 0.5);
        let scene = test_scene_2d(vec![p_big, p_small], &[("crescent", 1, 0), ("inner", 2, 1)]);
        let mut cache = Cache::new();
        let cx2 = arrange(&scene, &mut cache).unwrap();
        cx2.check().unwrap();
        assert!((cx2.regions[0].measure - PI * 0.75).abs() < 1e-12);
        assert!((cx2.regions[1].measure - PI * 0.25).abs() < 1e-12);
    }

    #[test]
    fn bezier_contour_arrangement_and_inflection_tie_break() {
        // Region 0: unit box [0, 0]..[1, 1].
        // Region 1: cubic Bezier lens bounded below by y = 0 and above by y(t) = x^3-like inflection curve at (0, 0)
        // where p0=(0,0), p1=(0.4, 0.0), p2=(0.8, 0.0), p3=(1, 0.6) => tangent at (0,0) is [1, 0] AND curvature(0) == 0.0!
        // Exercises exact orient2d secondary tie-breaker when BOTH outgoing half-edges at (0,0) have k_out == 0!
        let p_box = Arc::new(
            Prim::new(1, "box".into(), LShape::Rect { lo: [0.0, 0.0], hi: [1.0, 1.0] }, Xf2::ID, false).unwrap(),
        );
        let p_wedge = Arc::new(
            Prim::new(
                2,
                "wedge".into(),
                LShape::Contour {
                    segs: vec![
                        DSeg { geom: DGeom::Line { p0: [0.0, 0.0], p1: [1.0, 0.0] }, role: "bot".into() },
                        DSeg { geom: DGeom::Line { p0: [1.0, 0.0], p1: [1.0, 0.6] }, role: "right".into() },
                        DSeg {
                            geom: DGeom::CubicBezier { p0: [1.0, 0.6], p1: [0.8, 0.0], p2: [0.4, 0.0], p3: [0.0, 0.0] },
                            role: "arch".into(),
                        },
                    ],
                },
                Xf2::ID,
                false,
            )
            .unwrap(),
        );
        let scene = test_scene_2d(vec![p_box, p_wedge], &[("upper", 1, 0), ("wedge", 2, 1)]);
        let mut cache = Cache::new();
        let cx = arrange(&scene, &mut cache).unwrap();
        cx.check().unwrap();
        assert!((cx.regions[0].measure + cx.regions[1].measure - 1.0).abs() < 1e-14);
        assert!(cx.regions[1].measure > 0.05 && cx.regions[1].measure < 0.3);
        // Verify exact bezier ray-crossing locate agrees inside and outside the cubic arch
        assert_eq!(cx.locate([0.9, 0.05]), Some(1));
        assert_eq!(cx.locate([0.5, 0.8]), Some(0));
    }

    #[test]
    fn nanoscale_120nm_jj_bridge_in_10mm_chip_arranges_without_refusal() {
        // 1. Physical SI scale: 120 nm x 200 nm Josephson junction bridge connecting two 2 mm pads on a 10 mm x 10 mm chip
        let mut m = Model::new_2d();
        let chip = m.rect("chip", (0.0, 0.0), (10e-3, 10e-3));
        let pad_l = m.rect("pad_l", (2e-3, 4e-3), (5e-3, 6e-3));
        let pad_r = m.rect("pad_r", (5e-3 + 120e-9, 4e-3), (8e-3, 6e-3));
        let (jj_x0, jj_x1) = (5e-3_f64, 5e-3_f64 + 120e-9_f64);
        let (jj_y0, jj_y1) = (5e-3_f64 - 100e-9_f64, 5e-3_f64 + 100e-9_f64);
        let jj = m.rect("jj", (jj_x0, jj_y0), (jj_x1, jj_y1));
        m.overlay(&[("chip", chip), ("pad_l", pad_l), ("pad_r", pad_r), ("jj", jj)]);
        let ev = m.eval(Tier::Complex).unwrap();
        let cx = ev.complex();
        cx.check().unwrap();
        let jj_area = (jj_x1 - jj_x0) * (jj_y1 - jj_y0);
        assert!((cx.regions[3].measure - jj_area).abs() <= 1e-14 * jj_area, "jj area: {}", cx.regions[3].measure);
        assert_eq!(cx.locate([5e-3 + 60e-9, 5e-3]), Some(3));

        // 2. Extreme 10^8 dynamic range: 120 nm x 200 nm feature inside a 10 m x 10 m domain (where global 64*tol = 905 nm > 120 nm!)
        let mut m_wide = Model::new_2d();
        let host = m_wide.rect("host", (0.0, 0.0), (10.0, 10.0));
        let (bx1, by1) = (5.0_f64 + 120e-9_f64, 5.0_f64 + 200e-9_f64);
        let bridge = m_wide.rect("bridge", (5.0, 5.0), (bx1, by1));
        m_wide.overlay(&[("host", host), ("bridge", bridge)]);
        let ev_wide = m_wide.eval(Tier::Complex).unwrap();
        ev_wide.complex().check().unwrap();
        let wide_jj_area = (bx1 - 5.0) * (by1 - 5.0);
        assert!((ev_wide.regions()[1].measure - wide_jj_area).abs() <= 1e-9 * wide_jj_area);
    }

    #[test]
    fn adjacent_foldback_spike_refuses_cleanly_and_collinear_edges_succeed() {
        use crate::error::GeomErrorKind;
        use crate::expr::Expr;

        let pts: Vec<(Expr, Expr)> = [(0.0, -1.0), (1e-9, 0.0), (0.0, -3.5), (-0.11077179166435318, -4.0)]
            .into_iter()
            .map(|(x, y)| (Expr::from(x), Expr::from(y)))
            .collect();

        let mut m_single = Model::new_2d();
        let a = m_single.polygon("a", &pts);
        m_single.overlay(&[("i", a)]);
        let err_single = m_single.eval(Tier::Complex).err().expect("single fold-back spike must refuse");
        assert_eq!(err_single.kind(), GeomErrorKind::ToleranceOrGraze, "{err_single}");
        assert!(!err_single.0.contains("internal error") && !err_single.0.contains("self-check"), "{err_single}");

        let mut m_self = Model::new_2d();
        let a2 = m_self.polygon("a", &pts);
        let aa = m_self.intersect("aa", &[a2, a2]);
        m_self.overlay(&[("i", aa)]);
        let err_self = m_self.eval(Tier::Complex).err().expect("self-intersected fold-back spike must refuse");
        assert_eq!(err_self.kind(), GeomErrorKind::ToleranceOrGraze, "{err_self}");
        assert!(!err_self.0.contains("internal error") && !err_self.0.contains("self-check"), "{err_self}");

        let collinear_pts: Vec<(Expr, Expr)> = [(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (0.0, 1.0)]
            .into_iter()
            .map(|(x, y)| (Expr::from(x), Expr::from(y)))
            .collect();
        let mut m_col = Model::new_2d();
        let rect = m_col.polygon("collinear", &collinear_pts);
        m_col.overlay(&[("R", rect)]);
        let ev = m_col.eval(Tier::Complex).unwrap();
        ev.complex().check().unwrap();
        let area: f64 = ev.regions().iter().map(|r| r.measure).sum();
        assert!((area - 2.0).abs() < 1e-12, "area = {area}");
    }
}
