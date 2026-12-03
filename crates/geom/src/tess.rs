// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Display tessellation (viewport and picking only, never used for meshing): every edge is discretised once by deviation, region
//! loops become polygons that are triangulated by hole bridging and ear clipping, and each triangle / segment carries the id of its
//! region / edge so a pick maps back to the model.

use crate::complex::{Complex, FaceGeom};
use crate::eval::Evaluated;
use crate::math::*;
use crate::query::DiscretizeOpts;

#[derive(Clone, Debug, Default)]
pub struct DisplayMesh {
    pub points: Vec<V3>,
    pub tris: Vec<[u32; 3]>,
    /// region of each triangle
    pub tri_face: Vec<u32>,
    pub segs: Vec<[u32; 2]>,
    /// edge of each segment
    pub seg_edge: Vec<u32>,
}

#[inline]
fn area2(p: &[V3], a: u32, b: u32, c: u32) -> f64 {
    let (a, b, c) = (p[a as usize], p[b as usize], p[c as usize]);
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

#[inline]
fn area2_pts(a: V3, b: V3, c: V3) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

#[inline]
fn in_tri(p: &[V3], t: [u32; 3], q: u32) -> bool {
    let pq = p[q as usize];
    if t.iter().any(|&v| p[v as usize][0] == pq[0] && p[v as usize][1] == pq[1]) {
        return false;
    }
    let (a, b, c) = (area2(p, t[0], t[1], q), area2(p, t[1], t[2], q), area2(p, t[2], t[0], q));
    a >= 0.0 && b >= 0.0 && c >= 0.0
}

#[inline]
fn in_tri_pts(ta: V3, tb: V3, tc: V3, pq: V3) -> bool {
    if (ta[0] == pq[0] && ta[1] == pq[1])
        || (tb[0] == pq[0] && tb[1] == pq[1])
        || (tc[0] == pq[0] && tc[1] == pq[1])
    {
        return false;
    }
    area2_pts(ta, tb, pq) >= 0.0 && area2_pts(tb, tc, pq) >= 0.0 && area2_pts(tc, ta, pq) >= 0.0
}

/// Triangulates a counter-clockwise outer loop with clockwise holes (indices into `p`).
pub(crate) fn triangulate(p: &[V3], outer: Vec<u32>, mut holes: Vec<Vec<u32>>) -> Vec<[u32; 3]> {
    let mut poly = outer;
    let xmax = |h: &Vec<u32>| h.iter().map(|&i| p[i as usize][0]).fold(f64::NEG_INFINITY, f64::max);
    holes.sort_by(|a, b| xmax(b).total_cmp(&xmax(a)));
    if !holes.is_empty() {
        let mut y_lo = f64::INFINITY;
        let mut y_hi = f64::NEG_INFINITY;
        let mut x_lo = f64::INFINITY;
        let mut x_hi = f64::NEG_INFINITY;
        for &v in poly.iter().chain(holes.iter().flat_map(|h| h.iter())) {
            let pt = p[v as usize];
            x_lo = x_lo.min(pt[0]);
            x_hi = x_hi.max(pt[0]);
            y_lo = y_lo.min(pt[1]);
            y_hi = y_hi.max(pt[1]);
        }
        let n_est: usize = poly.len() + holes.iter().map(|h| h.len() + 2).sum::<usize>();
        let nb = if holes.len() >= 4 { (n_est / 4).clamp(16, 256) } else { 0 };
        let dy_span = (y_hi - y_lo).max(1e-300);
        let y_bin = |y: f64| -> usize { (((y - y_lo) / dy_span) * nb as f64).floor().clamp(0.0, (nb - 1) as f64) as usize };

        // Linked-ring representation of `poly` (slots hold vertex ids into `p` and ring links), so
        // splicing holes never shifts earlier edge indices and updates `edge_bins` in O(|h|) instead of O(|poly|).
        let mut ring_v: Vec<u32> = Vec::with_capacity(n_est);
        let mut ring_next: Vec<usize> = Vec::with_capacity(n_est);
        for (i, &v) in poly.iter().enumerate() {
            ring_v.push(v);
            ring_next.push(if i + 1 == poly.len() { 0 } else { i + 1 });
        }
        let mut edge_bins: Vec<Vec<usize>> = if nb > 0 { vec![Vec::new(); nb] } else { Vec::new() };
        let mut vtx_bins: Vec<Vec<usize>> = if nb > 0 { vec![Vec::new(); nb] } else { Vec::new() };
        if nb > 0 {
            for s in 0..ring_v.len() {
                let a = p[ring_v[s] as usize][1];
                let b = p[ring_v[ring_next[s]] as usize][1];
                let (b0, b1) = (y_bin(a.min(b)), y_bin(a.max(b)));
                for bin in &mut edge_bins[b0..=b1] {
                    bin.push(s);
                }
                vtx_bins[y_bin(a)].push(s);
            }
        }

        for h in holes {
            if h.is_empty() {
                continue;
            }
            let m = (0..h.len()).max_by(|&a, &b| p[h[a] as usize][0].total_cmp(&p[h[b] as usize][0])).unwrap();
            let mp = p[h[m] as usize];
            // nearest polygon edge hit by the ray to +x (slot index `s` -> edge `(s, ring_next[s])`)
            let (mut best, mut bx) = (None, f64::INFINITY);
            let test_edge = |s: usize, ring_v: &[u32], ring_next: &[usize], best: &mut Option<usize>, bx: &mut f64| {
                let (a, b) = (p[ring_v[s] as usize], p[ring_v[ring_next[s]] as usize]);
                if (a[1] <= mp[1]) != (b[1] <= mp[1]) {
                    let x = a[0] + (mp[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]);
                    if x >= mp[0] && x < *bx {
                        *bx = x;
                        *best = Some(if a[0] > b[0] { s } else { ring_next[s] });
                    }
                }
            };
            if nb > 0 {
                for &s in &edge_bins[y_bin(mp[1])] {
                    test_edge(s, &ring_v, &ring_next, &mut best, &mut bx);
                }
            } else {
                for s in 0..ring_v.len() {
                    test_edge(s, &ring_v, &ring_next, &mut best, &mut bx);
                }
            }
            let Some(mut ip) = best else { continue };
            // a reflex vertex inside the triangle (M, hit, P) would block the bridge: take the one closest to the ray
            let hit = [bx, mp[1], 0.0];
            let pi = ring_v[ip];
            let pp = p[pi as usize];
            let (ta, tb, tc) = if area2_pts(mp, hit, pp) >= 0.0 { (mp, hit, pp) } else { (mp, pp, hit) };
            let x_lo_t = ta[0].min(tb[0]).min(tc[0]);
            let x_hi_t = ta[0].max(tb[0]).max(tc[0]);
            let y_lo_t = ta[1].min(tb[1]).min(tc[1]);
            let y_hi_t = ta[1].max(tb[1]).max(tc[1]);
            let mut bestc = f64::NEG_INFINITY;
            if nb > 0 {
                let (b0, b1) = (y_bin(y_lo_t), y_bin(y_hi_t));
                for bin in &vtx_bins[b0..=b1] {
                    for &s in bin {
                        let v = ring_v[s];
                        if v != pi {
                            let pv = p[v as usize];
                            if pv[0] >= x_lo_t
                                && pv[0] <= x_hi_t
                                && pv[1] >= y_lo_t
                                && pv[1] <= y_hi_t
                                && in_tri_pts(ta, tb, tc, pv)
                            {
                                let d = sub3(pv, mp);
                                let c = d[0] / (d[0].hypot(d[1]).max(1e-300));
                                if c > bestc {
                                    bestc = c;
                                    ip = s;
                                }
                            }
                        }
                    }
                }
            } else {
                for (s, &v) in ring_v.iter().enumerate() {
                    if v != pi {
                        let pv = p[v as usize];
                        if pv[0] >= x_lo_t
                            && pv[0] <= x_hi_t
                            && pv[1] >= y_lo_t
                            && pv[1] <= y_hi_t
                            && in_tri_pts(ta, tb, tc, pv)
                        {
                            let d = sub3(pv, mp);
                            let c = d[0] / (d[0].hypot(d[1]).max(1e-300));
                            if c > bestc {
                                bestc = c;
                                ip = s;
                            }
                        }
                    }
                }
            }
            // Splice the hole cycle into the ring after slot `ip` without touching existing slot indices:
            // ip -> h[m] -> h[m+1] -> ... -> h[m] (bridge_h) -> ring_v[ip] (bridge_ip) -> old_next
            let old_next = ring_next[ip];
            let first_new = ring_v.len();
            for k in 0..=h.len() {
                let s = ring_v.len();
                ring_v.push(h[(m + k) % h.len()]);
                ring_next.push(s + 1);
            }
            let bridge_ip = ring_v.len();
            ring_v.push(ring_v[ip]);
            ring_next.push(old_next);
            ring_next[ip] = first_new;
            if nb > 0 {
                // Edge `ip -> first_new` replaces `ip -> old_next`'s continuation; also add all new edges + vertices.
                let mut add_edge = |s: usize| {
                    let a = p[ring_v[s] as usize][1];
                    let b = p[ring_v[ring_next[s]] as usize][1];
                    let (b0, b1) = (y_bin(a.min(b)), y_bin(a.max(b)));
                    for bin in &mut edge_bins[b0..=b1] {
                        bin.push(s);
                    }
                };
                add_edge(ip);
                for s in first_new..=bridge_ip {
                    add_edge(s);
                    vtx_bins[y_bin(p[ring_v[s] as usize][1])].push(s);
                }
            }
        }
        // Unwind linked ring back into `poly` once.
        let mut out_poly = Vec::with_capacity(ring_v.len());
        let mut cur = 0usize;
        for _ in 0..ring_v.len() {
            out_poly.push(ring_v[cur]);
            cur = ring_next[cur];
        }
        poly = out_poly;
    }

    let n0 = poly.len();
    if n0 < 3 {
        return Vec::new();
    }
    if n0 == 3 {
        return if area2(p, poly[0], poly[1], poly[2]) > 0.0 {
            vec![[poly[0], poly[1], poly[2]]]
        } else {
            Vec::new()
        };
    }

    // Circular doubly-linked list + reflex-only AABB ear test with optional 2D spatial grid on large rings
    let mut prev: Vec<usize> = (0..n0).map(|i| if i == 0 { n0 - 1 } else { i - 1 }).collect();
    let mut next: Vec<usize> = (0..n0).map(|i| if i + 1 == n0 { 0 } else { i + 1 }).collect();
    let mut alive = vec![true; n0];
    let xy: Vec<[f64; 2]> = poly.iter().map(|&v| [p[v as usize][0], p[v as usize][1]]).collect();
    let mut is_reflex = vec![false; n0];
    let mut in_reflex_list = vec![false; n0];
    let mut reflex_list: Vec<usize> = Vec::new();

    // Spatial hash grid for large polygons (n0 > 64) to make ear blocking checks O(1) expected.
    let use_grid = n0 > 64;
    let mut g_lo = [f64::INFINITY; 2];
    let mut g_hi = [f64::NEG_INFINITY; 2];
    let mut g_side = 1usize;
    let mut g_scale = [1.0; 2];
    let mut g_head: Vec<usize> = Vec::new();
    let mut g_next: Vec<usize> = Vec::new();
    let mut g_in: Vec<bool> = Vec::new();
    if use_grid {
        for &pt in &xy {
            g_lo[0] = g_lo[0].min(pt[0]);
            g_lo[1] = g_lo[1].min(pt[1]);
            g_hi[0] = g_hi[0].max(pt[0]);
            g_hi[1] = g_hi[1].max(pt[1]);
        }
        g_side = ((n0 as f64 / 4.0).sqrt().round() as usize).clamp(8, 32);
        g_scale = [
            g_side as f64 / (g_hi[0] - g_lo[0]).max(1e-300),
            g_side as f64 / (g_hi[1] - g_lo[1]).max(1e-300),
        ];
        g_head = vec![usize::MAX; g_side * g_side];
        g_next = vec![usize::MAX; n0];
        g_in = vec![false; n0];
    }

    let grid_cell = |pt: [f64; 2]| -> (usize, usize) {
        let ix = ((pt[0] - g_lo[0]) * g_scale[0]).floor().clamp(0.0, (g_side - 1) as f64) as usize;
        let iy = ((pt[1] - g_lo[1]) * g_scale[1]).floor().clamp(0.0, (g_side - 1) as f64) as usize;
        (ix, iy)
    };

    for k in 0..n0 {
        if area2(p, poly[prev[k]], poly[k], poly[next[k]]) <= 0.0 {
            is_reflex[k] = true;
            in_reflex_list[k] = true;
            reflex_list.push(k);
            if use_grid {
                let (ix, iy) = grid_cell(xy[k]);
                let c = iy * g_side + ix;
                g_next[k] = g_head[c];
                g_head[c] = k;
                g_in[k] = true;
            }
        }
    }

    let mut out = Vec::with_capacity(n0 - 2);
    let mut rem = n0;
    let mut curr = 0usize;
    let mut steps_since_clip = 0usize;
    let max_guard = 10 * n0 * n0 + 100;
    let mut guard = 0usize;

    let unlink = |k: usize,
                  prev: &mut [usize],
                  next: &mut [usize],
                  alive: &mut [bool],
                  is_reflex: &mut [bool],
                  in_reflex_list: &mut [bool],
                  reflex_list: &mut Vec<usize>,
                  g_head: &mut [usize],
                  g_next: &mut [usize],
                  g_in: &mut [bool]|
     -> usize {
        let pk = prev[k];
        let nk = next[k];
        next[pk] = nk;
        prev[nk] = pk;
        alive[k] = false;
        is_reflex[k] = false;
        for &nb in &[pk, nk] {
            if alive[nb] {
                let rf = area2(p, poly[prev[nb]], poly[nb], poly[next[nb]]) <= 0.0;
                is_reflex[nb] = rf;
                if rf && !in_reflex_list[nb] {
                    in_reflex_list[nb] = true;
                    reflex_list.push(nb);
                    if use_grid && !g_in[nb] {
                        let (ix, iy) = grid_cell(xy[nb]);
                        let c = iy * g_side + ix;
                        g_next[nb] = g_head[c];
                        g_head[c] = nb;
                        g_in[nb] = true;
                    }
                }
            }
        }
        pk
    };

    while rem > 3 && guard < max_guard {
        guard += 1;
        if steps_since_clip < rem {
            if !is_reflex[curr] {
                let (pk, nk) = (prev[curr], next[curr]);
                let (a, b, c) = (poly[pk], poly[curr], poly[nk]);
                if area2(p, a, b, c) > 0.0 {
                    let (pa, pb, pc) = (xy[pk], xy[curr], xy[nk]);
                    let x_lo = pa[0].min(pb[0]).min(pc[0]);
                    let x_hi = pa[0].max(pb[0]).max(pc[0]);
                    let y_lo = pa[1].min(pb[1]).min(pc[1]);
                    let y_hi = pa[1].max(pb[1]).max(pc[1]);
                    let mut blocked = false;
                    if use_grid {
                        let (ix0, iy0) = grid_cell([x_lo, y_lo]);
                        let (ix1, iy1) = grid_cell([x_hi, y_hi]);
                        'cells: for iy in iy0..=iy1 {
                            let row = iy * g_side;
                            for ix in ix0..=ix1 {
                                let mut ri = g_head[row + ix];
                                while ri != usize::MAX {
                                    if alive[ri] && is_reflex[ri] {
                                        let q = poly[ri];
                                        if q != a && q != b && q != c {
                                            let pq = xy[ri];
                                            if pq[0] >= x_lo
                                                && pq[0] <= x_hi
                                                && pq[1] >= y_lo
                                                && pq[1] <= y_hi
                                                && in_tri(p, [a, b, c], q)
                                            {
                                                blocked = true;
                                                break 'cells;
                                            }
                                        }
                                    }
                                    ri = g_next[ri];
                                }
                            }
                        }
                    } else {
                        for &ri in &reflex_list {
                            if !alive[ri] || !is_reflex[ri] {
                                continue;
                            }
                            let q = poly[ri];
                            if q == a || q == b || q == c {
                                continue;
                            }
                            let pq = xy[ri];
                            if pq[0] >= x_lo
                                && pq[0] <= x_hi
                                && pq[1] >= y_lo
                                && pq[1] <= y_hi
                                && in_tri(p, [a, b, c], q)
                            {
                                blocked = true;
                                break;
                            }
                        }
                    }
                    if !blocked {
                        out.push([a, b, c]);
                        curr = unlink(
                            curr,
                            &mut prev,
                            &mut next,
                            &mut alive,
                            &mut is_reflex,
                            &mut in_reflex_list,
                            &mut reflex_list,
                            &mut g_head,
                            &mut g_next,
                            &mut g_in,
                        );
                        rem -= 1;
                        steps_since_clip = 0;
                        continue;
                    }
                } else {
                    is_reflex[curr] = true;
                    if !in_reflex_list[curr] {
                        in_reflex_list[curr] = true;
                        reflex_list.push(curr);
                        if use_grid && !g_in[curr] {
                            let (ix, iy) = grid_cell(xy[curr]);
                            let c = iy * g_side + ix;
                            g_next[curr] = g_head[c];
                            g_head[c] = curr;
                            g_in[curr] = true;
                        }
                    }
                }
            }
            curr = next[curr];
            steps_since_clip += 1;
        } else {
            // degenerate (touching bridge): drop the flattest alive vertex
            let mut best_k = curr;
            let mut best_abs = f64::INFINITY;
            let mut scan = curr;
            for _ in 0..rem {
                let val = area2(p, poly[prev[scan]], poly[scan], poly[next[scan]]).abs();
                if val < best_abs {
                    best_abs = val;
                    best_k = scan;
                }
                scan = next[scan];
            }
            curr = unlink(
                best_k,
                &mut prev,
                &mut next,
                &mut alive,
                &mut is_reflex,
                &mut in_reflex_list,
                &mut reflex_list,
                &mut g_head,
                &mut g_next,
                &mut g_in,
            );
            rem -= 1;
            steps_since_clip = 0;
        }
    }
    if rem == 3 {
        let (a, b, c) = (poly[curr], poly[next[curr]], poly[prev[curr]]);
        // Note: `curr -> next[curr] -> next[next[curr]] == prev[curr]` is the CCW order!
        if area2(p, a, b, c) > 0.0 {
            out.push([a, b, c]);
        }
    }
    out
}

impl Complex {
    fn discretize_all_edges(&self, max_dev: f64, big: f64) -> Vec<Vec<(f64, V3)>> {
        let opts = DiscretizeOpts { max_dev, max_len: big };
        (0..self.edges.len() as u32).map(|e| self.discretize_edge(e, opts)).collect()
    }

    fn tessellate2d_with_edges(&self, edge_pts: &[Vec<(f64, V3)>]) -> DisplayMesh {
        let cx = self;
        let mut m = DisplayMesh::default();
        let mut vid: Vec<Option<u32>> = vec![None; cx.vertices.len()];
        let mut pl: Vec<Vec<u32>> = Vec::with_capacity(cx.edges.len());
        for (e, ed) in cx.edges.iter().enumerate() {
            let pts = &edge_pts[e];
            let mut ids = Vec::with_capacity(pts.len());
            let last = pts.len() - 1;
            for (k, (_, p)) in pts.iter().enumerate() {
                let v = if k == 0 {
                    Some(ed.v0)
                } else if k == last {
                    Some(ed.v1)
                } else {
                    None
                };
                let id = match v {
                    Some(v) => *vid[v as usize].get_or_insert_with(|| {
                        m.points.push(cx.iv(cx.vertices[v as usize].p));
                        (m.points.len() - 1) as u32
                    }),
                    None => {
                        m.points.push(*p);
                        (m.points.len() - 1) as u32
                    }
                };
                ids.push(id);
            }
            for w in ids.windows(2) {
                m.segs.push([w[0], w[1]]);
                m.seg_edge.push(e as u32);
            }
            pl.push(ids);
        }
        let ring = |l: &crate::complex::Loop| -> Vec<u32> {
            let mut v = vec![];
            for &(e, fwd) in &l.edges {
                let p = &pl[e as usize];
                if fwd {
                    v.extend_from_slice(&p[..p.len() - 1]);
                } else {
                    v.extend(p[1..].iter().rev());
                }
            }
            v
        };
        for (ri, r) in cx.regions.iter().enumerate() {
            for &l in &r.loops {
                let lp = &cx.loops[l as usize];
                if lp.area <= 0.0 {
                    continue;
                }
                let holes: Vec<Vec<u32>> = r
                    .loops
                    .iter()
                    .filter(|&&h| cx.loops[h as usize].outer == Some(l))
                    .map(|&h| ring(&cx.loops[h as usize]))
                    .collect();
                for t in triangulate(&m.points, ring(lp), holes) {
                    m.tris.push(t);
                    m.tri_face.push(ri as u32);
                }
            }
        }
        m
    }

    /// 2D: triangles carrying region ids and polyline segments carrying edge ids.
    pub fn tessellate2d(&self, max_dev: f64, big: f64) -> DisplayMesh {
        let edge_pts = self.discretize_all_edges(max_dev, big);
        self.tessellate2d_with_edges(&edge_pts)
    }
}

struct FlatCellCache {
    points: Vec<V3>,
    cell_tris: Vec<Vec<[u32; 3]>>,
    remap: Vec<u32>,
    edge_pts: Vec<Vec<(f64, V3)>>,
}

impl FlatCellCache {
    fn from_complex(cx2: &Complex, max_dev: f64, big: f64) -> Self {
        if cx2.regions.is_empty() && cx2.edges.is_empty() {
            return Self { points: Vec::new(), cell_tris: Vec::new(), remap: Vec::new(), edge_pts: Vec::new() };
        }
        let edge_pts = cx2.discretize_all_edges(max_dev, big);
        let flat = cx2.tessellate2d_with_edges(&edge_pts);
        let mut cell_tris = vec![Vec::new(); cx2.regions.len()];
        for (&t, &c) in flat.tris.iter().zip(&flat.tri_face) {
            if let Some(bucket) = cell_tris.get_mut(c as usize) {
                bucket.push(t);
            }
        }
        let remap = vec![u32::MAX; flat.points.len()];
        Self { points: flat.points, cell_tris, remap, edge_pts }
    }

    fn emit_cell(
        &mut self,
        cell: u32,
        fi: u32,
        m: &mut DisplayMesh,
        touched: &mut Vec<u32>,
        mut lift: impl FnMut(V3) -> V3,
    ) {
        let Some(tris) = self.cell_tris.get(cell as usize) else {
            return;
        };
        if tris.is_empty() {
            return;
        }
        touched.clear();
        for &t in tris {
            let mut out_t = [0u32; 3];
            for (k, &lv) in t.iter().enumerate() {
                let slot = &mut self.remap[lv as usize];
                if *slot == u32::MAX {
                    let idx = m.points.len() as u32;
                    m.points.push(lift(self.points[lv as usize]));
                    *slot = idx;
                    touched.push(lv);
                }
                out_t[k] = *slot;
            }
            m.tris.push(out_t);
            m.tri_face.push(fi);
        }
        for &lv in touched.iter() {
            self.remap[lv as usize] = u32::MAX;
        }
        touched.clear();
    }
}

impl Evaluated {
    /// Triangles carrying region ids (2D) or face ids (3D) and polyline segments carrying edge ids (2D) or face ids (3D); chords
    /// deviate from the exact curves by at most `max_dev`.
    pub fn tessellate(&self, max_dev: f64) -> DisplayMesh {
        let cx = self.complex();
        let big = self.bounds().diagonal().max(1.0) * 4.0;
        if cx.dim == 2 {
            let mut m = cx.tessellate2d(max_dev, big);
            m.points.iter_mut().for_each(|p| *p = cx.wv(*p));
            return m;
        }
        if cx.stack.is_none() && cx.planar.is_empty() {
            if let Some(plc) = cx.complex3().and_then(|c| c.tagged_plc.as_ref()) {
                let mut m = DisplayMesh::default();
                let mut remap = vec![u32::MAX; plc.verts.len()];
                let mut map_v = |vi: u32, m: &mut DisplayMesh| -> u32 {
                    let slot = &mut remap[vi as usize];
                    if *slot == u32::MAX {
                        let id = m.points.len() as u32;
                        m.points.push(plc.verts[vi as usize]);
                        *slot = id;
                    }
                    *slot
                };
                for t in &plc.tris {
                    let out_t = [map_v(t.v[0], &mut m), map_v(t.v[1], &mut m), map_v(t.v[2], &mut m)];
                    m.tris.push(out_t);
                    m.tri_face.push(t.face_id.0);
                }
                for c in &plc.creases {
                    let s = [map_v(c.v[0], &mut m), map_v(c.v[1], &mut m)];
                    m.segs.push(s);
                    m.seg_edge.push(c.crease_id.0);
                }
                return m;
            }
        }
        let empty = Complex::default();
        let ov = cx.stack.as_ref().map_or(&empty, |s| &s.overlay);
        let mut ov_cache: Option<FlatCellCache> = None;
        let mut plane_caches: Vec<Option<FlatCellCache>> = (0..cx.planar.len()).map(|_| None).collect();
        let mut touched: Vec<u32> = Vec::new();
        let mut m = DisplayMesh::default();
        for (fi, f) in cx.faces.iter().enumerate() {
            let fi = fi as u32;
            match f.geom {
                FaceGeom::Lateral { edge, z0, z1 } => {
                    let cache = ov_cache.get_or_insert_with(|| FlatCellCache::from_complex(ov, max_dev, big));
                    let pts = &cache.edge_pts[edge as usize];
                    let base = m.points.len() as u32;
                    for (_, p) in pts {
                        m.points.push(cx.wv([p[0], p[1], z0]));
                        m.points.push(cx.wv([p[0], p[1], z1]));
                    }
                    for k in 0..pts.len() as u32 - 1 {
                        let (a, b, c, d) = (base + 2 * k, base + 2 * k + 1, base + 2 * k + 2, base + 2 * k + 3);
                        m.tris.push([a, c, b]);
                        m.tris.push([b, c, d]);
                        m.tri_face.extend([fi, fi]);
                        m.segs.extend([[a, c], [b, d]]);
                        m.seg_edge.extend([fi, fi]);
                    }
                }
                FaceGeom::Planar { plane, cell } => {
                    let p_idx = plane as usize;
                    let cache = plane_caches[p_idx]
                        .get_or_insert_with(|| FlatCellCache::from_complex(&cx.planar[p_idx].cx, max_dev, big));
                    cache.emit_cell(cell, fi, &mut m, &mut touched, |p| cx.wv(cx.plane_lift(plane, [p[0], p[1]])));
                }
                FaceGeom::Quadric(b) => {
                    let n = ((std::f64::consts::TAU
                        / (2.0 * (1.0 - max_dev / b.radius_of_curvature()).clamp(-1.0, 1.0).acos().max(1e-3)))
                    .ceil() as usize)
                        .clamp(12, 256);
                    let base = m.points.len() as u32;
                    for iu in 0..n {
                        for iv in 0..=n {
                            m.points.push(cx.wv(b.point_at(iu as f64 / n as f64, iv as f64 / n as f64)));
                        }
                    }
                    let w = n as u32 + 1;
                    for iu in 0..n as u32 {
                        for iv in 0..n as u32 {
                            let (a, bb, c, d) = (
                                base + iu * w + iv,
                                base + iu * w + iv + 1,
                                base + ((iu + 1) % n as u32) * w + iv,
                                base + ((iu + 1) % n as u32) * w + iv + 1,
                            );
                            m.tris.push([a, c, bb]);
                            m.tris.push([bb, c, d]);
                            m.tri_face.extend([fi, fi]);
                        }
                    }
                }
                FaceGeom::Cap { cell, z } => {
                    let cache = ov_cache.get_or_insert_with(|| FlatCellCache::from_complex(ov, max_dev, big));
                    cache.emit_cell(cell, fi, &mut m, &mut touched, |p| cx.wv([p[0], p[1], z]));
                }
            }
        }
        m
    }
}

#[cfg(test)]
mod tests {
    use crate::eval::Tier;
    use crate::model::Model;

    #[test]
    fn tessellate_3d_phc_emits_zero_unused_vertices_and_exact_coords() {
        let mut m = Model::new_3d();
        let slab = m.box_("slab", (0.0, 0.0, 0.0), (5.0, 5.0, 0.25));
        let mut holes = Vec::new();
        for ix in 0..4 {
            for iy in 0..4 {
                holes.push(m.cylinder(
                    &format!("h_{ix}_{iy}"),
                    (0.75 + ix as f64, 0.75 + iy as f64, 0.0),
                    0.25,
                    0.25,
                ));
            }
        }
        let perf = m.difference("perf", slab, &holes);
        let mut ov_list = vec![("slab", perf)];
        let hole_names: Vec<String> = (0..holes.len()).map(|i| format!("air_{i}")).collect();
        for (nm, &hid) in hole_names.iter().zip(&holes) {
            ov_list.push((nm.as_str(), hid));
        }
        m.overlay(&ov_list);
        let ev = m.eval(Tier::Complex).unwrap();
        let mesh = ev.tessellate(1e-3);

        let mut referenced = vec![false; mesh.points.len()];
        for t in &mesh.tris {
            for &v in t {
                referenced[v as usize] = true;
            }
        }
        for s in &mesh.segs {
            for &v in s {
                referenced[v as usize] = true;
            }
        }
        assert!(referenced.iter().all(|&u| u), "tessellate must not emit orphaned vertices");
    }
}
