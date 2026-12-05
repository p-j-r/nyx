// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! 2D AABB-BVH and geometric helper primitives for sheet-stack meshing.

use geom::math::{dist2, sub3, Aabb, V2, V3};

pub(super) fn det3(a: V3, b: V3, c: V3) -> f64 {
    a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

pub(super) fn norm3(a: V3) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

/// Minimum corner scaled Jacobian of a straight tetrahedron normalized so a regular tetrahedron has `1.0`
/// (`min_k (sqrt(2) * |det|) / (||e1|| ||e2|| ||e3||)`).
pub(super) fn tet_scaled_jacobian(p0: V3, p1: V3, p2: V3, p3: V3) -> f64 {
    let e01 = sub3(p1, p0);
    let e02 = sub3(p2, p0);
    let e03 = sub3(p3, p0);
    let vol6 = det3(e01, e02, e03).abs();
    if !(vol6 > 0.0 && vol6.is_finite()) {
        return 0.0;
    }
    let num = std::f64::consts::SQRT_2 * vol6;
    let l01 = norm3(e01);
    let l02 = norm3(e02);
    let l03 = norm3(e03);
    let l12 = norm3(sub3(p2, p1));
    let l13 = norm3(sub3(p3, p1));
    let l23 = norm3(sub3(p3, p2));
    let mut min_j = f64::INFINITY;
    for prod in [
        l01 * l02 * l03,
        l01 * l12 * l13,
        l02 * l12 * l23,
        l03 * l13 * l23,
    ] {
        if !(prod > 0.0) {
            return 0.0;
        }
        min_j = min_j.min(num / prod);
    }
    min_j
}

pub(super) fn cross2_pts(o: V2, a: V2, b: V2) -> f64 {
    (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
}

pub(super) fn tri_quality_ccw(a: V2, b: V2, c: V2) -> f64 {
    let area2 = cross2_pts(a, b, c);
    if area2 <= 0.0 {
        return 0.0;
    }
    let l2 = (b[0] - a[0]).powi(2)
        + (b[1] - a[1]).powi(2)
        + (c[0] - b[0]).powi(2)
        + (c[1] - b[1]).powi(2)
        + (a[0] - c[0]).powi(2)
        + (a[1] - c[1]).powi(2);
    if l2 <= 0.0 {
        0.0
    } else {
        3.0f64.sqrt() * area2 / l2
    }
}

pub(super) fn chord_size(r: f64, max_dev: f64) -> f64 {
    2.0 * (2.0 * r * max_dev).sqrt()
}

pub(super) fn box_dist2(b: &Aabb, p: V2) -> f64 {
    let dx = (b.lo[0] - p[0]).max(p[0] - b.hi[0]).max(0.0);
    let dy = (b.lo[1] - p[1]).max(p[1] - b.hi[1]).max(0.0);
    dx.hypot(dy)
}

pub(super) fn aabb_dist2(a: &Aabb, b: &Aabb) -> f64 {
    let dx = (a.lo[0] - b.hi[0]).max(b.lo[0] - a.hi[0]).max(0.0);
    let dy = (a.lo[1] - b.hi[1]).max(b.lo[1] - a.hi[1]).max(0.0);
    dx.hypot(dy)
}

pub(super) fn closest_point_on_seg(p: V2, a: V2, b: V2) -> V2 {
    let ab = [b[0] - a[0], b[1] - a[1]];
    let l2 = ab[0] * ab[0] + ab[1] * ab[1];
    let t = if l2 > 0.0 {
        (((p[0] - a[0]) * ab[0] + (p[1] - a[1]) * ab[1]) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    [a[0] + t * ab[0], a[1] + t * ab[1]]
}

pub(super) fn seg_seg_closest(a0: V2, a1: V2, b0: V2, b1: V2) -> (f64, V2, V2) {
    let c1 = cross2_pts(a0, a1, b0);
    let c2 = cross2_pts(a0, a1, b1);
    let c3 = cross2_pts(b0, b1, a0);
    let c4 = cross2_pts(b0, b1, a1);
    if c1 * c2 < 0.0 && c3 * c4 < 0.0 {
        let denom = c1 - c2;
        let s = if denom.abs() > 0.0 {
            (c1 / denom).clamp(0.0, 1.0)
        } else {
            0.5
        };
        let p = [b0[0] + s * (b1[0] - b0[0]), b0[1] + s * (b1[1] - b0[1])];
        return (0.0, p, p);
    }
    let candidates = [
        (a0, closest_point_on_seg(a0, b0, b1)),
        (a1, closest_point_on_seg(a1, b0, b1)),
        (closest_point_on_seg(b0, a0, a1), b0),
        (closest_point_on_seg(b1, a0, a1), b1),
    ];
    let mut best = (f64::INFINITY, a0, b0);
    for (pa, pb) in candidates {
        let d = dist2(pa, pb);
        if d < best.0 {
            best = (d, pa, pb);
        }
    }
    best
}

/// Computes the facing overlap centerline `(m0, m1, d_min)` between two rim subsegments `(a0, a1)` and `(b0, b1)`
/// with outward-into-dielectric unit normals `na`, `nb`. Returns `None` if the segments do not face each other
/// within `d_max`.
pub(super) fn facing_overlap_centerline(
    a0: V2,
    a1: V2,
    na: V2,
    b0: V2,
    b1: V2,
    nb: V2,
    d_max: f64,
) -> Option<(V2, V2, f64)> {
    let dot_nn = na[0] * nb[0] + na[1] * nb[1];
    if dot_nn >= 0.25 {
        return None;
    }
    let (d, pa, pb) = seg_seg_closest(a0, a1, b0, b1);
    if !(d > 0.0 && d <= d_max) {
        return None;
    }
    let dp = [pb[0] - pa[0], pb[1] - pa[1]];
    let dot_a = dp[0] * na[0] + dp[1] * na[1];
    let dot_b = -dp[0] * nb[0] - dp[1] * nb[1];
    if !(dot_a > 0.15 * d && dot_b > 0.15 * d) {
        return None;
    }
    let da = [a1[0] - a0[0], a1[1] - a0[1]];
    let la2 = da[0] * da[0] + da[1] * da[1];
    if la2 > 1e-30 {
        let tb0 = ((b0[0] - a0[0]) * da[0] + (b0[1] - a0[1]) * da[1]) / la2;
        let tb1 = ((b1[0] - a0[0]) * da[0] + (b1[1] - a0[1]) * da[1]) / la2;
        let t_lo = tb0.min(tb1).clamp(0.0, 1.0);
        let t_hi = tb0.max(tb1).clamp(0.0, 1.0);
        if (t_hi - t_lo) * la2.sqrt() >= 0.25 * d {
            let qa0 = [a0[0] + t_lo * da[0], a0[1] + t_lo * da[1]];
            let qa1 = [a0[0] + t_hi * da[0], a0[1] + t_hi * da[1]];
            let qb0 = closest_point_on_seg(qa0, b0, b1);
            let qb1 = closest_point_on_seg(qa1, b0, b1);
            let d0 = dist2(qa0, qb0);
            let d1 = dist2(qa1, qb1);
            if d0 <= 1.6 * d && d1 <= 1.6 * d {
                let m0 = [0.5 * (qa0[0] + qb0[0]), 0.5 * (qa0[1] + qb0[1])];
                let m1 = [0.5 * (qa1[0] + qb1[0]), 0.5 * (qa1[1] + qb1[1])];
                return Some((m0, m1, d));
            }
        }
    }
    let m = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])];
    Some((m, m, d))
}

#[derive(Clone, Copy)]
pub(super) struct GapZone {
    pub(super) a: V2,
    pub(super) b: V2,
    pub(super) h: f64,
    pub(super) bbox: Aabb,
}

#[derive(Clone, Copy)]
pub(super) struct BvhItem2 {
    pub(super) id: usize,
    pub(super) bbox: Aabb,
    pub(super) min_h: f64,
}

pub(super) enum BvhKind2 {
    Leaf { start: usize, end: usize },
    Branch { left: usize, right: usize },
}

pub(super) struct BvhNode2 {
    pub(super) bbox: Aabb,
    pub(super) min_h: f64,
    pub(super) kind: BvhKind2,
}

/// Flat `Vec`-backed 2D AABB BVH with subtree `min_h` augmentation for $O(\log N)$ rim pairing,
/// graded sizing (`local_h_2d`), and nearest-overlay-edge queries (`bnd_edges2`).
pub(super) struct Bvh2 {
    pub(super) items: Vec<BvhItem2>,
    pub(super) nodes: Vec<BvhNode2>,
}

impl Bvh2 {
    pub(super) fn build(mut items: Vec<BvhItem2>) -> Self {
        let mut nodes = Vec::with_capacity(items.len().saturating_mul(2));
        if !items.is_empty() {
            let n = items.len();
            Self::build_rec(&mut items, 0, n, &mut nodes);
        }
        Self { items, nodes }
    }

    pub(super) fn build_rec(
        items: &mut [BvhItem2],
        start: usize,
        end: usize,
        nodes: &mut Vec<BvhNode2>,
    ) -> usize {
        let mut bbox = Aabb::EMPTY;
        let mut min_h = f64::INFINITY;
        let mut c_lo = [f64::INFINITY; 2];
        let mut c_hi = [f64::NEG_INFINITY; 2];
        for it in &items[start..end] {
            bbox = bbox.union(&it.bbox);
            min_h = min_h.min(it.min_h);
            let cx = 0.5 * (it.bbox.lo[0] + it.bbox.hi[0]);
            let cy = 0.5 * (it.bbox.lo[1] + it.bbox.hi[1]);
            c_lo[0] = c_lo[0].min(cx);
            c_lo[1] = c_lo[1].min(cy);
            c_hi[0] = c_hi[0].max(cx);
            c_hi[1] = c_hi[1].max(cy);
        }
        let idx = nodes.len();
        nodes.push(BvhNode2 {
            bbox,
            min_h,
            kind: BvhKind2::Leaf { start, end },
        });
        if end - start <= 8 {
            return idx;
        }
        let axis = usize::from(c_hi[1] - c_lo[1] > c_hi[0] - c_lo[0]);
        let mid = start + (end - start) / 2;
        items[start..end].select_nth_unstable_by(mid - start, |a, b| {
            let ca = 0.5 * (a.bbox.lo[axis] + a.bbox.hi[axis]);
            let cb = 0.5 * (b.bbox.lo[axis] + b.bbox.hi[axis]);
            ca.total_cmp(&cb).then_with(|| a.id.cmp(&b.id))
        });
        let left = Self::build_rec(items, start, mid, nodes);
        let right = Self::build_rec(items, mid, end, nodes);
        nodes[idx].kind = BvhKind2::Branch { left, right };
        idx
    }

    pub(super) fn for_each_within_box(
        &self,
        query: &Aabb,
        margin: f64,
        mut visit: impl FnMut(usize),
    ) {
        if self.nodes.is_empty() {
            return;
        }
        let mut stack = [0usize; 64];
        let mut sp = 1usize;
        while sp > 0 {
            sp -= 1;
            let node = &self.nodes[stack[sp]];
            if aabb_dist2(&node.bbox, query) >= margin {
                continue;
            }
            match node.kind {
                BvhKind2::Leaf { start, end } => {
                    for it in &self.items[start..end] {
                        if aabb_dist2(&it.bbox, query) < margin {
                            visit(it.id);
                        }
                    }
                }
                BvhKind2::Branch { left, right } => {
                    stack[sp] = right;
                    stack[sp + 1] = left;
                    sp += 2;
                }
            }
        }
    }

    pub(super) fn min_graded(
        &self,
        p: V2,
        grade: f64,
        mut best_h: f64,
        mut eval_leaf: impl FnMut(usize, f64, f64) -> f64,
    ) -> f64 {
        if self.nodes.is_empty() {
            return best_h;
        }
        let mut stack = [0usize; 64];
        let mut sp = 1usize;
        while sp > 0 {
            sp -= 1;
            let node = &self.nodes[stack[sp]];
            if node.min_h + grade * box_dist2(&node.bbox, p) >= best_h {
                continue;
            }
            match node.kind {
                BvhKind2::Leaf { start, end } => {
                    for it in &self.items[start..end] {
                        let db = box_dist2(&it.bbox, p);
                        if it.min_h + grade * db < best_h {
                            best_h = best_h.min(eval_leaf(it.id, it.min_h, db));
                        }
                    }
                }
                BvhKind2::Branch { left, right } => {
                    let lb_l =
                        self.nodes[left].min_h + grade * box_dist2(&self.nodes[left].bbox, p);
                    let lb_r =
                        self.nodes[right].min_h + grade * box_dist2(&self.nodes[right].bbox, p);
                    if lb_l <= lb_r {
                        if lb_r < best_h {
                            stack[sp] = right;
                            sp += 1;
                        }
                        if lb_l < best_h {
                            stack[sp] = left;
                            sp += 1;
                        }
                    } else {
                        if lb_l < best_h {
                            stack[sp] = left;
                            sp += 1;
                        }
                        if lb_r < best_h {
                            stack[sp] = right;
                            sp += 1;
                        }
                    }
                }
            }
        }
        best_h
    }

    pub(super) fn nearest_id(
        &self,
        p: V2,
        mut eval_dist: impl FnMut(usize) -> Option<f64>,
    ) -> Option<(f64, u32)> {
        if self.nodes.is_empty() {
            return None;
        }
        let mut best: Option<(f64, u32)> = None;
        let mut stack = [0usize; 64];
        let mut sp = 1usize;
        while sp > 0 {
            sp -= 1;
            let node = &self.nodes[stack[sp]];
            if best.is_some_and(|(bd, _)| box_dist2(&node.bbox, p) > bd) {
                continue;
            }
            match node.kind {
                BvhKind2::Leaf { start, end } => {
                    for it in &self.items[start..end] {
                        if best.is_some_and(|(bd, _)| box_dist2(&it.bbox, p) > bd) {
                            continue;
                        }
                        if let Some(d) = eval_dist(it.id) {
                            let id32 = it.id as u32;
                            if best.is_none_or(|(bd, bid)| d < bd || (d == bd && id32 < bid)) {
                                best = Some((d, id32));
                            }
                        }
                    }
                }
                BvhKind2::Branch { left, right } => {
                    let dl = box_dist2(&self.nodes[left].bbox, p);
                    let dr = box_dist2(&self.nodes[right].bbox, p);
                    let keep =
                        |d: f64, best: Option<(f64, u32)>| best.is_none_or(|(bd, _)| d <= bd);
                    if dl <= dr {
                        if keep(dr, best) {
                            stack[sp] = right;
                            sp += 1;
                        }
                        if keep(dl, best) {
                            stack[sp] = left;
                            sp += 1;
                        }
                    } else {
                        if keep(dl, best) {
                            stack[sp] = left;
                            sp += 1;
                        }
                        if keep(dr, best) {
                            stack[sp] = right;
                            sp += 1;
                        }
                    }
                }
            }
        }
        best
    }
}
