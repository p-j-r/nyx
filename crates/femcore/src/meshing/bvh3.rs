// SPDX-License-Identifier: (AGPL-3.0-only OR LicenseRef-nyx-Commercial) AND BSD-2-Clause
// Copyright (C) 2026 p-j-r
//! Clean-room flat iterative 3D AABB bounding volume hierarchy (`Bvh3`) with binned SAH / median
//! construction, spill-safe traversal stack (no recursion limit), deterministic tie-breaking, and
//! `query_aabb`, `nearest_point`, and `ray_intersect` queries (`F0.2`).

use std::cmp::Ordering;

const DEFAULT_LEAF_CAP: usize = 4;
const SAH_BINS: usize = 12;
const INLINE_STACK_CAP: usize = 64;

/// 3D axis-aligned bounding box.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Aabb3 {
    pub lo: [f64; 3],
    pub hi: [f64; 3],
}

impl Default for Aabb3 {
    fn default() -> Self {
        Self::EMPTY
    }
}

impl Aabb3 {
    pub const EMPTY: Self = Self {
        lo: [f64::INFINITY; 3],
        hi: [f64::NEG_INFINITY; 3],
    };

    #[inline]
    pub fn new(lo: [f64; 3], hi: [f64; 3]) -> Self {
        Self {
            lo: [lo[0].min(hi[0]), lo[1].min(hi[1]), lo[2].min(hi[2])],
            hi: [lo[0].max(hi[0]), lo[1].max(hi[1]), lo[2].max(hi[2])],
        }
    }

    #[inline]
    pub fn from_point(p: [f64; 3]) -> Self {
        Self { lo: p, hi: p }
    }

    #[inline]
    pub fn from_geom(b: &geom::math::Aabb) -> Self {
        if b.is_empty() {
            Self::EMPTY
        } else {
            Self { lo: b.lo, hi: b.hi }
        }
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.lo[0] > self.hi[0] || self.lo[1] > self.hi[1] || self.lo[2] > self.hi[2]
    }

    #[inline]
    pub fn grow(&mut self, p: [f64; 3]) {
        for k in 0..3 {
            self.lo[k] = self.lo[k].min(p[k]);
            self.hi[k] = self.hi[k].max(p[k]);
        }
    }

    #[inline]
    pub fn union(&self, other: &Self) -> Self {
        if self.is_empty() {
            *other
        } else if other.is_empty() {
            *self
        } else {
            Self {
                lo: [
                    self.lo[0].min(other.lo[0]),
                    self.lo[1].min(other.lo[1]),
                    self.lo[2].min(other.lo[2]),
                ],
                hi: [
                    self.hi[0].max(other.hi[0]),
                    self.hi[1].max(other.hi[1]),
                    self.hi[2].max(other.hi[2]),
                ],
            }
        }
    }

    #[inline]
    pub fn pad(&self, d: f64) -> Self {
        if self.is_empty() {
            *self
        } else {
            let d = d.max(0.0);
            Self {
                lo: [self.lo[0] - d, self.lo[1] - d, self.lo[2] - d],
                hi: [self.hi[0] + d, self.hi[1] + d, self.hi[2] + d],
            }
        }
    }

    #[inline]
    pub fn center(&self) -> [f64; 3] {
        [
            0.5 * (self.lo[0] + self.hi[0]),
            0.5 * (self.lo[1] + self.hi[1]),
            0.5 * (self.lo[2] + self.hi[2]),
        ]
    }

    #[inline]
    pub fn surface_area(&self) -> f64 {
        if self.is_empty() {
            return 0.0;
        }
        let dx = (self.hi[0] - self.lo[0]).max(0.0);
        let dy = (self.hi[1] - self.lo[1]).max(0.0);
        let dz = (self.hi[2] - self.lo[2]).max(0.0);
        2.0 * (dx * dy + dy * dz + dz * dx)
    }

    #[inline]
    pub fn overlaps(&self, other: &Self) -> bool {
        if self.is_empty() || other.is_empty() {
            return false;
        }
        self.lo[0] <= other.hi[0]
            && other.lo[0] <= self.hi[0]
            && self.lo[1] <= other.hi[1]
            && other.lo[1] <= self.hi[1]
            && self.lo[2] <= other.hi[2]
            && other.lo[2] <= self.hi[2]
    }

    #[inline]
    pub fn contains_point(&self, p: [f64; 3], pad: f64) -> bool {
        if self.is_empty() {
            return false;
        }
        p[0] >= self.lo[0] - pad
            && p[0] <= self.hi[0] + pad
            && p[1] >= self.lo[1] - pad
            && p[1] <= self.hi[1] + pad
            && p[2] >= self.lo[2] - pad
            && p[2] <= self.hi[2] + pad
    }

    #[inline]
    pub fn dist2_to_point(&self, p: [f64; 3]) -> f64 {
        if self.is_empty() {
            return f64::INFINITY;
        }
        let dx = (self.lo[0] - p[0]).max(p[0] - self.hi[0]).max(0.0);
        let dy = (self.lo[1] - p[1]).max(p[1] - self.hi[1]).max(0.0);
        let dz = (self.lo[2] - p[2]).max(p[2] - self.hi[2]).max(0.0);
        dx * dx + dy * dy + dz * dz
    }

    #[inline]
    pub fn dist_to_point(&self, p: [f64; 3]) -> f64 {
        self.dist2_to_point(p).sqrt()
    }

    /// Slab intersection of ray `orig + t * dir` for `t in [t_min, t_max]`.
    /// Returns the entry parameter `t_enter >= t_min` when the ray hits the box.
    #[inline]
    pub fn intersect_ray(
        &self,
        orig: [f64; 3],
        dir: [f64; 3],
        t_min: f64,
        t_max: f64,
    ) -> Option<f64> {
        if self.is_empty() || t_min > t_max {
            return None;
        }
        let mut t0 = t_min;
        let mut t1 = t_max;
        for k in 0..3 {
            let d = dir[k];
            if d == 0.0 {
                if orig[k] < self.lo[k] || orig[k] > self.hi[k] {
                    return None;
                }
            } else {
                let inv = 1.0 / d;
                let mut a = (self.lo[k] - orig[k]) * inv;
                let mut b = (self.hi[k] - orig[k]) * inv;
                if a > b {
                    std::mem::swap(&mut a, &mut b);
                }
                if a > t0 {
                    t0 = a;
                }
                if b < t1 {
                    t1 = b;
                }
                if t0 > t1 {
                    return None;
                }
            }
        }
        Some(t0)
    }
}

/// One node in a flat `Vec`-backed 3D AABB BVH.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BvhNode3 {
    pub bbox: Aabb3,
    /// For internal nodes (`count == 0`): left child index in `nodes`.
    /// For leaf nodes (`count > 0`): start offset in `items`.
    pub left_or_start: u32,
    /// For internal nodes (`count == 0`): right child index in `nodes`.
    pub right: u32,
    /// Number of items in a leaf (`0` for internal nodes).
    pub count: u32,
}

/// Spill-safe LIFO stack: stores up to `INLINE_STACK_CAP` entries on the stack and spills
/// dynamically to the heap when tree depth exceeds `INLINE_STACK_CAP`.
struct SpillStack<T: Copy> {
    inline: [T; INLINE_STACK_CAP],
    len: usize,
    spill: Vec<T>,
}

impl<T: Copy> SpillStack<T> {
    #[inline]
    fn new(zero: T) -> Self {
        Self {
            inline: [zero; INLINE_STACK_CAP],
            len: 0,
            spill: Vec::new(),
        }
    }

    #[inline]
    fn push(&mut self, v: T) {
        if self.len < INLINE_STACK_CAP && self.spill.is_empty() {
            self.inline[self.len] = v;
            self.len += 1;
        } else {
            self.spill.push(v);
        }
    }

    #[inline]
    fn pop(&mut self) -> Option<T> {
        if let Some(v) = self.spill.pop() {
            Some(v)
        } else if self.len > 0 {
            self.len -= 1;
            Some(self.inline[self.len])
        } else {
            None
        }
    }
}

/// Flat, iterative, deterministic 3D AABB BVH.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Bvh3 {
    pub nodes: Vec<BvhNode3>,
    pub items: Vec<u32>,
    pub item_boxes: Vec<Aabb3>,
}

#[derive(Clone, Copy)]
struct BuildItem {
    id: u32,
    bbox: Aabb3,
    center: [f64; 3],
}

impl Bvh3 {
    /// Builds a deterministic flat iterative 3D BVH using binned SAH with median fallback.
    pub fn build(item_boxes: Vec<Aabb3>) -> Self {
        Self::build_with_leaf_cap(item_boxes, DEFAULT_LEAF_CAP)
    }

    /// Builds a deterministic flat iterative 3D BVH with an explicit maximum leaf size (`>= 1`).
    pub fn build_with_leaf_cap(item_boxes: Vec<Aabb3>, leaf_cap: usize) -> Self {
        let leaf_cap = leaf_cap.max(1);
        let mut work: Vec<BuildItem> = item_boxes
            .iter()
            .enumerate()
            .filter(|(_, b)| !b.is_empty())
            .map(|(i, &b)| BuildItem {
                id: i as u32,
                bbox: b,
                center: b.center(),
            })
            .collect();
        if work.is_empty() {
            return Self {
                nodes: Vec::new(),
                items: Vec::new(),
                item_boxes,
            };
        }

        let est_nodes = (2 * (work.len() / leaf_cap + 1)).max(1);
        let mut nodes = Vec::with_capacity(est_nodes);
        let mut items = Vec::with_capacity(work.len());

        // Reserve root node 0 and iterate via an explicit stack (no recursion limit).
        nodes.push(BvhNode3 {
            bbox: Aabb3::EMPTY,
            left_or_start: 0,
            right: 0,
            count: 0,
        });
        let mut stack: Vec<(u32, usize, usize)> = vec![(0, 0, work.len())];

        while let Some((node_idx, start, end)) = stack.pop() {
            let slice = &mut work[start..end];
            let mut bbox = Aabb3::EMPTY;
            let mut cbox = Aabb3::EMPTY;
            for it in slice.iter() {
                bbox = bbox.union(&it.bbox);
                cbox.grow(it.center);
            }
            if slice.len() <= leaf_cap {
                slice.sort_unstable_by_key(|it| it.id);
                let item_start = items.len() as u32;
                let count = slice.len() as u32;
                for it in slice.iter() {
                    items.push(it.id);
                }
                nodes[node_idx as usize] = BvhNode3 {
                    bbox,
                    left_or_start: item_start,
                    right: 0,
                    count,
                };
                continue;
            }

            let split_offset = Self::choose_split(slice, &bbox, &cbox);
            let mid = start + split_offset;

            let left_idx = nodes.len() as u32;
            nodes.push(BvhNode3 {
                bbox: Aabb3::EMPTY,
                left_or_start: 0,
                right: 0,
                count: 0,
            });
            let right_idx = nodes.len() as u32;
            nodes.push(BvhNode3 {
                bbox: Aabb3::EMPTY,
                left_or_start: 0,
                right: 0,
                count: 0,
            });
            nodes[node_idx as usize] = BvhNode3 {
                bbox,
                left_or_start: left_idx,
                right: right_idx,
                count: 0,
            };

            // Push right then left so left is built first (deterministic node layout).
            stack.push((right_idx, mid, end));
            stack.push((left_idx, start, mid));
        }

        Self {
            nodes,
            items,
            item_boxes,
        }
    }

    /// Partitions `slice` in-place via binned SAH across all 3 axes, falling back to deterministic
    /// longest-axis median split when SAH degenerates. Returns `split_offset in 1..slice.len()`.
    fn choose_split(slice: &mut [BuildItem], bbox: &Aabb3, cbox: &Aabb3) -> usize {
        let n = slice.len();
        let parent_area = bbox.surface_area();
        let mut best_sah: Option<(f64, usize, usize)> = None; // (cost, axis, bin_split)

        if parent_area > 0.0 && parent_area.is_finite() {
            for axis in 0..3 {
                let lo = cbox.lo[axis];
                let hi = cbox.hi[axis];
                let span = hi - lo;
                if !(span > 0.0 && span.is_finite()) {
                    continue;
                }
                let mut bin_count = [0usize; SAH_BINS];
                let mut bin_box = [Aabb3::EMPTY; SAH_BINS];
                let inv_span = (SAH_BINS as f64) / span;
                for it in slice.iter() {
                    let b = (((it.center[axis] - lo) * inv_span) as isize)
                        .clamp(0, (SAH_BINS - 1) as isize) as usize;
                    bin_count[b] += 1;
                    bin_box[b] = bin_box[b].union(&it.bbox);
                }

                let mut prefix_box = [Aabb3::EMPTY; SAH_BINS - 1];
                let mut prefix_cnt = [0usize; SAH_BINS - 1];
                let mut acc_box = Aabb3::EMPTY;
                let mut acc_cnt = 0usize;
                for i in 0..(SAH_BINS - 1) {
                    acc_box = acc_box.union(&bin_box[i]);
                    acc_cnt += bin_count[i];
                    prefix_box[i] = acc_box;
                    prefix_cnt[i] = acc_cnt;
                }

                let mut suf_box = Aabb3::EMPTY;
                let mut suf_cnt = 0usize;
                for i in (0..(SAH_BINS - 1)).rev() {
                    suf_box = suf_box.union(&bin_box[i + 1]);
                    suf_cnt += bin_count[i + 1];
                    let l_cnt = prefix_cnt[i];
                    if l_cnt == 0 || suf_cnt == 0 {
                        continue;
                    }
                    let cost = (prefix_box[i].surface_area() * (l_cnt as f64)
                        + suf_box.surface_area() * (suf_cnt as f64))
                        / parent_area;
                    let better = match best_sah {
                        None => true,
                        Some((bc, ba, bi)) => match cost.total_cmp(&bc) {
                            Ordering::Less => true,
                            Ordering::Equal => (axis, i) < (ba, bi),
                            Ordering::Greater => false,
                        },
                    };
                    if better {
                        best_sah = Some((cost, axis, i));
                    }
                }
            }
        }

        if let Some((_, axis, split_bin)) = best_sah {
            let lo = cbox.lo[axis];
            let span = cbox.hi[axis] - lo;
            let inv_span = (SAH_BINS as f64) / span;
            // Deterministic partition preserving stable order by partitioning with a two-pointer scan
            // after sorting? Partitioning in-place keeps left/right sets exact; leaf sorts by id.
            let mut left = 0usize;
            for cur in 0..n {
                let b = (((slice[cur].center[axis] - lo) * inv_span) as isize)
                    .clamp(0, (SAH_BINS - 1) as isize) as usize;
                if b <= split_bin {
                    slice.swap(left, cur);
                    left += 1;
                }
            }
            if left > 0 && left < n {
                return left;
            }
        }

        // Deterministic longest-axis median fallback.
        let extents = [
            cbox.hi[0] - cbox.lo[0],
            cbox.hi[1] - cbox.lo[1],
            cbox.hi[2] - cbox.lo[2],
        ];
        let mut axis = 0usize;
        if extents[1] > extents[axis] {
            axis = 1;
        }
        if extents[2] > extents[axis] {
            axis = 2;
        }
        let mid = n / 2;
        slice.select_nth_unstable_by(mid, |a, b| {
            a.center[axis]
                .total_cmp(&b.center[axis])
                .then_with(|| a.id.cmp(&b.id))
        });
        mid
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.item_boxes.len()
    }

    #[inline]
    pub fn root_bbox(&self) -> Aabb3 {
        self.nodes.first().map_or(Aabb3::EMPTY, |n| n.bbox)
    }

    /// Maximum depth of the BVH (root = 1; empty = 0). Useful for diagnostics and deep-tree tests.
    pub fn max_depth(&self) -> usize {
        if self.nodes.is_empty() {
            return 0;
        }
        let mut max_d = 0usize;
        let mut stack: SpillStack<(u32, usize)> = SpillStack::new((0, 0));
        stack.push((0, 1));
        while let Some((idx, depth)) = stack.pop() {
            if depth > max_d {
                max_d = depth;
            }
            let node = &self.nodes[idx as usize];
            if node.count == 0 {
                stack.push((node.right, depth + 1));
                stack.push((node.left_or_start, depth + 1));
            }
        }
        max_d
    }

    /// Visits every item index whose bounding box overlaps `query` using a spill-safe stack.
    pub fn visit_aabb(&self, query: &Aabb3, mut visit: impl FnMut(u32)) {
        if self.nodes.is_empty() || query.is_empty() {
            return;
        }
        let mut stack: SpillStack<u32> = SpillStack::new(0);
        stack.push(0);
        while let Some(idx) = stack.pop() {
            let node = &self.nodes[idx as usize];
            if !node.bbox.overlaps(query) {
                continue;
            }
            if node.count > 0 {
                let start = node.left_or_start as usize;
                let end = start + node.count as usize;
                for &id in &self.items[start..end] {
                    if self.item_boxes[id as usize].overlaps(query) {
                        visit(id);
                    }
                }
            } else {
                stack.push(node.right);
                stack.push(node.left_or_start);
            }
        }
    }

    /// Appends every item index whose bounding box overlaps `query` to `out`, sorted ascending
    /// by item ID for deterministic caller iteration.
    pub fn query_aabb(&self, query: &Aabb3, out: &mut Vec<u32>) {
        let base = out.len();
        self.visit_aabb(query, |id| out.push(id));
        out[base..].sort_unstable();
    }

    /// Branch-and-bound nearest-point query from `p` within `max_dist`.
    ///
    /// `eval(id, best_dist)` receives the item ID and the current tightest distance upper bound,
    /// returning `Some((dist, payload))` if item `id` is a valid candidate. Ties in `dist` are
    /// broken deterministically by smallest item ID `id`.
    pub fn nearest_point<R>(
        &self,
        p: [f64; 3],
        max_dist: f64,
        mut eval: impl FnMut(u32, f64) -> Option<(f64, R)>,
    ) -> Option<(u32, f64, R)> {
        if self.nodes.is_empty() || max_dist < 0.0 {
            return None;
        }
        let root_d = self.nodes[0].bbox.dist_to_point(p);
        if root_d > max_dist {
            return None;
        }
        let mut best_dist = max_dist;
        let mut best: Option<(u32, f64, R)> = None;
        let mut stack: SpillStack<(u32, f64)> = SpillStack::new((0, 0.0));
        stack.push((0, root_d));

        while let Some((idx, node_d)) = stack.pop() {
            if node_d > best_dist {
                continue;
            }
            let node = &self.nodes[idx as usize];
            if node.count > 0 {
                let start = node.left_or_start as usize;
                let end = start + node.count as usize;
                for &id in &self.items[start..end] {
                    let item_d = self.item_boxes[id as usize].dist_to_point(p);
                    if item_d > best_dist {
                        continue;
                    }
                    if let Some((d, val)) = eval(id, best_dist) {
                        if !d.is_finite() {
                            continue;
                        }
                        let better = match best {
                            None => d <= best_dist,
                            Some((bid, bd, _)) => match d.total_cmp(&bd) {
                                Ordering::Less => true,
                                Ordering::Equal => id < bid,
                                Ordering::Greater => false,
                            },
                        };
                        if better {
                            best_dist = d;
                            best = Some((id, d, val));
                        }
                    }
                }
            } else {
                let li = node.left_or_start;
                let ri = node.right;
                let dl = self.nodes[li as usize].bbox.dist_to_point(p);
                let dr = self.nodes[ri as usize].bbox.dist_to_point(p);
                if dl <= dr {
                    if dr <= best_dist {
                        stack.push((ri, dr));
                    }
                    if dl <= best_dist {
                        stack.push((li, dl));
                    }
                } else {
                    if dl <= best_dist {
                        stack.push((li, dl));
                    }
                    if dr <= best_dist {
                        stack.push((ri, dr));
                    }
                }
            }
        }
        best
    }

    /// Branch-and-bound closest ray intersection along `orig + t * dir` for `t in [t_min, t_max]`.
    ///
    /// `eval(id, best_t)` returns `Some((t, payload))` for a valid hit with `t_min <= t <= best_t`.
    /// Ties in `t` are broken deterministically by smallest item ID `id`.
    pub fn ray_intersect<R>(
        &self,
        orig: [f64; 3],
        dir: [f64; 3],
        t_min: f64,
        t_max: f64,
        mut eval: impl FnMut(u32, f64) -> Option<(f64, R)>,
    ) -> Option<(u32, f64, R)> {
        if self.nodes.is_empty() || t_min > t_max {
            return None;
        }
        let root_t = self.nodes[0].bbox.intersect_ray(orig, dir, t_min, t_max)?;
        let mut best_t = t_max;
        let mut best: Option<(u32, f64, R)> = None;
        let mut stack: SpillStack<(u32, f64)> = SpillStack::new((0, 0.0));
        stack.push((0, root_t));

        while let Some((idx, node_t)) = stack.pop() {
            if node_t > best_t {
                continue;
            }
            let node = &self.nodes[idx as usize];
            if node.count > 0 {
                let start = node.left_or_start as usize;
                let end = start + node.count as usize;
                for &id in &self.items[start..end] {
                    if self.item_boxes[id as usize]
                        .intersect_ray(orig, dir, t_min, best_t)
                        .is_none()
                    {
                        continue;
                    }
                    if let Some((t, val)) = eval(id, best_t) {
                        if !t.is_finite() || t < t_min || t > best_t {
                            continue;
                        }
                        let better = match best {
                            None => true,
                            Some((bid, bt, _)) => match t.total_cmp(&bt) {
                                Ordering::Less => true,
                                Ordering::Equal => id < bid,
                                Ordering::Greater => false,
                            },
                        };
                        if better {
                            best_t = t;
                            best = Some((id, t, val));
                        }
                    }
                }
            } else {
                let li = node.left_or_start;
                let ri = node.right;
                let tl = self.nodes[li as usize]
                    .bbox
                    .intersect_ray(orig, dir, t_min, best_t);
                let tr = self.nodes[ri as usize]
                    .bbox
                    .intersect_ray(orig, dir, t_min, best_t);
                match (tl, tr) {
                    (Some(a), Some(b)) => {
                        if a <= b {
                            stack.push((ri, b));
                            stack.push((li, a));
                        } else {
                            stack.push((li, a));
                            stack.push((ri, b));
                        }
                    }
                    (Some(a), None) => stack.push((li, a)),
                    (None, Some(b)) => stack.push((ri, b)),
                    (None, None) => {}
                }
            }
        }
        best
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(state: &mut u64) -> f64 {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((*state >> 11) as f64) / ((1u64 << 53) as f64)
    }

    #[test]
    fn query_aabb_nearest_and_ray_match_brute_force() {
        let mut rng = 0x1234_5678_9ABC_DEF0u64;
        let n = 400usize;
        let mut boxes = Vec::with_capacity(n);
        let mut centers = Vec::with_capacity(n);
        for _ in 0..n {
            let c = [
                lcg(&mut rng) * 10.0 - 5.0,
                lcg(&mut rng) * 10.0 - 5.0,
                lcg(&mut rng) * 10.0 - 5.0,
            ];
            let r = [
                0.05 + 0.4 * lcg(&mut rng),
                0.05 + 0.4 * lcg(&mut rng),
                0.05 + 0.4 * lcg(&mut rng),
            ];
            boxes.push(Aabb3::new(
                [c[0] - r[0], c[1] - r[1], c[2] - r[2]],
                [c[0] + r[0], c[1] + r[1], c[2] + r[2]],
            ));
            centers.push(c);
        }
        let bvh = Bvh3::build(boxes.clone());
        assert_eq!(bvh.len(), n);
        assert!(!bvh.is_empty());

        // 1. AABB overlap equivalence
        let mut got = Vec::new();
        for _ in 0..60 {
            let lo = [
                lcg(&mut rng) * 8.0 - 4.0,
                lcg(&mut rng) * 8.0 - 4.0,
                lcg(&mut rng) * 8.0 - 4.0,
            ];
            let hi = [lo[0] + 1.5, lo[1] + 1.5, lo[2] + 1.5];
            let q = Aabb3::new(lo, hi);
            got.clear();
            bvh.query_aabb(&q, &mut got);
            let expected: Vec<u32> = boxes
                .iter()
                .enumerate()
                .filter(|(_, b)| b.overlaps(&q))
                .map(|(i, _)| i as u32)
                .collect();
            assert_eq!(got, expected);
        }

        // 2. Nearest-point equivalence (point-to-box-center distance bounded below by point-to-box distance)
        for _ in 0..80 {
            let p = [
                lcg(&mut rng) * 12.0 - 6.0,
                lcg(&mut rng) * 12.0 - 6.0,
                lcg(&mut rng) * 12.0 - 6.0,
            ];
            let dist_center = |id: u32| -> f64 {
                let c = centers[id as usize];
                ((c[0] - p[0]).powi(2) + (c[1] - p[1]).powi(2) + (c[2] - p[2]).powi(2)).sqrt()
            };
            let bvh_hit = bvh.nearest_point(p, f64::INFINITY, |id, _| {
                Some((dist_center(id), centers[id as usize]))
            });
            let brute = (0..n as u32)
                .map(|id| (id, dist_center(id)))
                .min_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)));
            let (bid, bd, _) = bvh_hit.unwrap();
            let (eid, ed) = brute.unwrap();
            assert_eq!(bid, eid);
            assert_eq!(bd.to_bits(), ed.to_bits());
        }

        // 3. Ray intersection equivalence (exact box entry parameter)
        for _ in 0..80 {
            let orig = [
                lcg(&mut rng) * 12.0 - 6.0,
                lcg(&mut rng) * 12.0 - 6.0,
                lcg(&mut rng) * 12.0 - 6.0,
            ];
            let dir = [
                lcg(&mut rng) - 0.5,
                lcg(&mut rng) - 0.5,
                lcg(&mut rng) - 0.5,
            ];
            let bvh_hit = bvh.ray_intersect(orig, dir, 0.0, 100.0, |id, best_t| {
                boxes[id as usize]
                    .intersect_ray(orig, dir, 0.0, best_t)
                    .map(|t| (t, id))
            });
            let brute = (0..n as u32)
                .filter_map(|id| {
                    boxes[id as usize]
                        .intersect_ray(orig, dir, 0.0, 100.0)
                        .map(|t| (id, t))
                })
                .min_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)));
            match (bvh_hit, brute) {
                (Some((bid, bt, _)), Some((eid, et))) => {
                    assert_eq!(bid, eid);
                    assert_eq!(bt.to_bits(), et.to_bits());
                }
                (None, None) => {}
                (a, b) => panic!("ray mismatch: bvh={a:?} vs brute={b:?}"),
            }
        }
    }

    #[test]
    fn deep_skewed_tree_exceeding_64_depth_spills_safely() {
        // Construct a geometrically exponential chain of 100 boxes (ratio 15 > SAH_BINS = 12) so every
        // SAH level peels off the outermost box into bin 11 and keeps the rest in bin 0, producing
        // exact tree depth 100 > 64 and exercising the heap-spill traversal stack cleanly.
        let n = 100usize;
        let mut boxes = Vec::with_capacity(n);
        let mut x = 0.0f64;
        let mut step = 1e-100f64;
        for _ in 0..n {
            boxes.push(Aabb3::new([x, 0.0, 0.0], [x + 0.1 * step, 1.0, 1.0]));
            x += step;
            step *= 15.0;
        }
        let bvh = Bvh3::build_with_leaf_cap(boxes.clone(), 1);
        let depth = bvh.max_depth();
        assert!(depth > 64, "expected skewed tree depth > 64, got {depth}");

        // Verify query_aabb, nearest_point, and ray_intersect find the deepest leaves accurately.
        let mut hits = Vec::new();
        for &target in &[0usize, 1, 75, n - 1] {
            hits.clear();
            bvh.query_aabb(&boxes[target], &mut hits);
            assert_eq!(hits, vec![target as u32]);

            let c = boxes[target].center();
            let nearest = bvh
                .nearest_point(c, f64::INFINITY, |id, _| {
                    Some((boxes[id as usize].dist_to_point(c), id))
                })
                .unwrap();
            assert_eq!(nearest.0, target as u32);
            assert_eq!(nearest.1, 0.0);
        }

        let ray_hit = bvh
            .ray_intersect(
                [-1.0, 0.5, 0.5],
                [1.0, 0.0, 0.0],
                0.0,
                f64::INFINITY,
                |id, bt| {
                    boxes[id as usize]
                        .intersect_ray([-1.0, 0.5, 0.5], [1.0, 0.0, 0.0], 0.0, bt)
                        .map(|t| (t, id))
                },
            )
            .unwrap();
        assert_eq!(ray_hit.0, 0);
    }

    #[test]
    fn deterministic_tie_breaking_on_identical_boxes() {
        let boxes = vec![Aabb3::new([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]); 32];
        let bvh = Bvh3::build(boxes.clone());
        let p = [0.5, 0.5, 0.5];
        let hit = bvh
            .nearest_point(p, f64::INFINITY, |id, _| Some((0.0, id)))
            .unwrap();
        assert_eq!(
            hit.0, 0,
            "equal-distance ties must deterministically pick lowest item ID"
        );
    }
}
