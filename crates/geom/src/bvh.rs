// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Zero-dependency flat `Vec`-backed 2D and 3D AABB bounding volume hierarchies (`AabbBvh2`,
//! `AabbBvh3`, `Bvh3<T>`) and complex spatial index (`ComplexBvh`) for $O(\log N)$ region, loop,
//! edge, primitive, and ray queries.

use crate::math::{norm3, sub3, Aabb, V2, V3};

const LEAF_CAP: usize = 8;

/// 2D axis-aligned bounding box in the planar curve `(u, v)` frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bbox2 {
    pub lo: V2,
    pub hi: V2,
}

impl Bbox2 {
    pub const EMPTY: Bbox2 = Bbox2 { lo: [f64::INFINITY; 2], hi: [f64::NEG_INFINITY; 2] };

    #[inline]
    pub fn new(lo: V2, hi: V2) -> Self {
        Self { lo: [lo[0].min(hi[0]), lo[1].min(hi[1])], hi: [lo[0].max(hi[0]), lo[1].max(hi[1])] }
    }

    #[inline]
    pub fn from_aabb_xy(b: &Aabb) -> Self {
        if b.is_empty() {
            Self::EMPTY
        } else {
            Self { lo: [b.lo[0], b.lo[1]], hi: [b.hi[0], b.hi[1]] }
        }
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.lo[0] > self.hi[0] || self.lo[1] > self.hi[1]
    }

    #[inline]
    pub fn grow(&mut self, p: V2) {
        self.lo[0] = self.lo[0].min(p[0]);
        self.lo[1] = self.lo[1].min(p[1]);
        self.hi[0] = self.hi[0].max(p[0]);
        self.hi[1] = self.hi[1].max(p[1]);
    }

    #[inline]
    pub fn union(&self, o: &Bbox2) -> Bbox2 {
        if self.is_empty() {
            *o
        } else if o.is_empty() {
            *self
        } else {
            Bbox2 {
                lo: [self.lo[0].min(o.lo[0]), self.lo[1].min(o.lo[1])],
                hi: [self.hi[0].max(o.hi[0]), self.hi[1].max(o.hi[1])],
            }
        }
    }

    #[inline]
    pub fn pad(&self, d: f64) -> Bbox2 {
        if self.is_empty() {
            *self
        } else {
            Bbox2 { lo: [self.lo[0] - d, self.lo[1] - d], hi: [self.hi[0] + d, self.hi[1] + d] }
        }
    }

    #[inline]
    pub fn contains_point(&self, p: V2, pad: f64) -> bool {
        p[0] >= self.lo[0] - pad && p[0] <= self.hi[0] + pad && p[1] >= self.lo[1] - pad && p[1] <= self.hi[1] + pad
    }

    #[inline]
    pub fn overlaps(&self, o: &Bbox2, pad: f64) -> bool {
        self.lo[0] <= o.hi[0] + pad
            && o.lo[0] <= self.hi[0] + pad
            && self.lo[1] <= o.hi[1] + pad
            && o.lo[1] <= self.hi[1] + pad
    }

    /// True if this box overlaps the horizontal ray `[p[0], +inf) x {p[1]}` within `pad`.
    #[inline]
    pub fn overlaps_ray_x(&self, p: V2, pad: f64) -> bool {
        self.hi[0] + pad >= p[0] && self.lo[1] - pad <= p[1] && self.hi[1] + pad >= p[1]
    }

    #[inline]
    pub fn center(&self) -> V2 {
        [0.5 * (self.lo[0] + self.hi[0]), 0.5 * (self.lo[1] + self.hi[1])]
    }
}

/// One node in a flat `Vec`-backed 2D AABB BVH.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BvhNode2 {
    pub bbox: Bbox2,
    /// For internal nodes (`count == 0`): left child index in `nodes`.
    /// For leaf nodes (`count > 0`): start offset in `items`.
    pub left_or_start: u32,
    /// For internal nodes (`count == 0`): right child index in `nodes`.
    pub right: u32,
    /// Number of items in a leaf (`0` for internal nodes).
    pub count: u32,
}

/// Flat, deterministic 2D AABB bounding volume hierarchy.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct AabbBvh2 {
    pub nodes: Vec<BvhNode2>,
    pub items: Vec<u32>,
    pub item_boxes: Vec<Bbox2>,
}

impl AabbBvh2 {
    /// Builds a deterministic top-down median-split 2D BVH over `item_boxes`.
    pub fn build(item_boxes: Vec<Bbox2>) -> Self {
        let mut work: Vec<(u32, Bbox2, V2)> = item_boxes
            .iter()
            .enumerate()
            .filter(|(_, b)| !b.is_empty())
            .map(|(i, &b)| (i as u32, b, b.center()))
            .collect();
        if work.is_empty() {
            return Self { nodes: Vec::new(), items: Vec::new(), item_boxes };
        }
        let mut nodes = Vec::with_capacity(2 * (work.len() / LEAF_CAP + 1));
        let mut items = Vec::with_capacity(work.len());
        Self::build_rec(&mut work, &mut nodes, &mut items);
        Self { nodes, items, item_boxes }
    }

    fn build_rec(work: &mut [(u32, Bbox2, V2)], nodes: &mut Vec<BvhNode2>, items: &mut Vec<u32>) -> u32 {
        let node_idx = nodes.len() as u32;
        let mut bbox = Bbox2::EMPTY;
        let mut cbox = Bbox2::EMPTY;
        for &(_, ref b, c) in work.iter() {
            bbox = bbox.union(b);
            cbox.grow(c);
        }
        if work.len() <= LEAF_CAP {
            work.sort_unstable_by_key(|x| x.0);
            let start = items.len() as u32;
            let count = work.len() as u32;
            for &(id, _, _) in work.iter() {
                items.push(id);
            }
            nodes.push(BvhNode2 { bbox, left_or_start: start, right: 0, count });
            return node_idx;
        }
        nodes.push(BvhNode2 { bbox, left_or_start: 0, right: 0, count: 0 });
        let axis = if (cbox.hi[0] - cbox.lo[0]) >= (cbox.hi[1] - cbox.lo[1]) { 0 } else { 1 };
        let mid = work.len() / 2;
        work.select_nth_unstable_by(mid, |a, b| a.2[axis].total_cmp(&b.2[axis]).then(a.0.cmp(&b.0)));
        let (left_slice, right_slice) = work.split_at_mut(mid);
        let left_child = Self::build_rec(left_slice, nodes, items);
        let right_child = Self::build_rec(right_slice, nodes, items);
        nodes[node_idx as usize].left_or_start = left_child;
        nodes[node_idx as usize].right = right_child;
        node_idx
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    #[inline]
    fn traverse(&self, mut matches: impl FnMut(&Bbox2) -> bool, mut visit: impl FnMut(u32)) {
        if self.nodes.is_empty() {
            return;
        }
        let mut inline_stack = [0u32; 64];
        let mut sp = 1usize;
        let mut spill: Vec<u32> = Vec::new();
        let mut spilled = false;
        loop {
            let idx = if spilled {
                let Some(v) = spill.pop() else { break };
                v
            } else {
                if sp == 0 {
                    break;
                }
                sp -= 1;
                inline_stack[sp]
            };
            let node = &self.nodes[idx as usize];
            if !matches(&node.bbox) {
                continue;
            }
            if node.count > 0 {
                let start = node.left_or_start as usize;
                let end = start + node.count as usize;
                for &id in &self.items[start..end] {
                    if matches(&self.item_boxes[id as usize]) {
                        visit(id);
                    }
                }
            } else if spilled {
                spill.push(node.right);
                spill.push(node.left_or_start);
            } else if sp + 2 <= inline_stack.len() {
                inline_stack[sp] = node.right;
                inline_stack[sp + 1] = node.left_or_start;
                sp += 2;
            } else {
                spill.reserve(sp + 32);
                spill.extend_from_slice(&inline_stack[..sp]);
                spill.push(node.right);
                spill.push(node.left_or_start);
                spilled = true;
            }
        }
    }

    /// Visits all item indices whose 2D AABB (padded by `pad`) contains `p`.
    #[inline]
    pub fn query_point(&self, p: V2, pad: f64, visit: impl FnMut(u32)) {
        self.traverse(|bb| bb.contains_point(p, pad), visit);
    }

    /// Visits all item indices whose 2D AABB overlaps `target` within `pad`.
    #[inline]
    pub fn query_box(&self, target: &Bbox2, pad: f64, visit: impl FnMut(u32)) {
        self.traverse(|bb| bb.overlaps(target, pad), visit);
    }

    /// Visits all item indices whose 2D AABB overlaps the horizontal ray `[p[0], +inf) x {p[1]}` within `pad`.
    #[inline]
    pub fn query_ray_x(&self, p: V2, pad: f64, visit: impl FnMut(u32)) {
        self.traverse(|bb| bb.overlaps_ray_x(p, pad), visit);
    }
}

/// Spatial acceleration hierarchy attached to a 2D [`crate::complex::Complex`] (in the 2D curve `(u, v)` frame).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ComplexBvh {
    pub regions: AabbBvh2,
    pub loops: AabbBvh2,
    pub edges: AabbBvh2,
    /// Per-loop BVH over `0..loop.edges.len()` for loops with `>= 32` edges.
    pub loop_edge_bvhs: Vec<Option<AabbBvh2>>,
}

/// 3D axis-aligned bounding box.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bbox3 {
    pub lo: V3,
    pub hi: V3,
}

impl Bbox3 {
    pub const EMPTY: Bbox3 = Bbox3 { lo: [f64::INFINITY; 3], hi: [f64::NEG_INFINITY; 3] };

    #[inline]
    pub fn new(lo: V3, hi: V3) -> Self {
        Self {
            lo: [lo[0].min(hi[0]), lo[1].min(hi[1]), lo[2].min(hi[2])],
            hi: [lo[0].max(hi[0]), lo[1].max(hi[1]), lo[2].max(hi[2])],
        }
    }

    #[inline]
    pub fn from_aabb(b: &Aabb) -> Self {
        if b.is_empty() {
            Self::EMPTY
        } else {
            Self::new(b.lo, b.hi)
        }
    }

    #[inline]
    pub fn to_aabb(&self) -> Aabb {
        if self.is_empty() {
            Aabb::EMPTY
        } else {
            Aabb { lo: self.lo, hi: self.hi }
        }
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.lo[0] > self.hi[0] || self.lo[1] > self.hi[1] || self.lo[2] > self.hi[2]
    }

    #[inline]
    pub fn grow(&mut self, p: V3) {
        self.lo[0] = self.lo[0].min(p[0]);
        self.lo[1] = self.lo[1].min(p[1]);
        self.lo[2] = self.lo[2].min(p[2]);
        self.hi[0] = self.hi[0].max(p[0]);
        self.hi[1] = self.hi[1].max(p[1]);
        self.hi[2] = self.hi[2].max(p[2]);
    }

    #[inline]
    pub fn union(&self, o: &Bbox3) -> Bbox3 {
        if self.is_empty() {
            *o
        } else if o.is_empty() {
            *self
        } else {
            Bbox3 {
                lo: [self.lo[0].min(o.lo[0]), self.lo[1].min(o.lo[1]), self.lo[2].min(o.lo[2])],
                hi: [self.hi[0].max(o.hi[0]), self.hi[1].max(o.hi[1]), self.hi[2].max(o.hi[2])],
            }
        }
    }

    #[inline]
    pub fn pad(&self, d: f64) -> Bbox3 {
        if self.is_empty() {
            *self
        } else {
            Bbox3 {
                lo: [self.lo[0] - d, self.lo[1] - d, self.lo[2] - d],
                hi: [self.hi[0] + d, self.hi[1] + d, self.hi[2] + d],
            }
        }
    }

    #[inline]
    pub fn contains_point(&self, p: V3, pad: f64) -> bool {
        !self.is_empty()
            && p[0] >= self.lo[0] - pad
            && p[0] <= self.hi[0] + pad
            && p[1] >= self.lo[1] - pad
            && p[1] <= self.hi[1] + pad
            && p[2] >= self.lo[2] - pad
            && p[2] <= self.hi[2] + pad
    }

    #[inline]
    pub fn overlaps(&self, o: &Bbox3, pad: f64) -> bool {
        !self.is_empty()
            && !o.is_empty()
            && self.lo[0] <= o.hi[0] + pad
            && o.lo[0] <= self.hi[0] + pad
            && self.lo[1] <= o.hi[1] + pad
            && o.lo[1] <= self.hi[1] + pad
            && self.lo[2] <= o.hi[2] + pad
            && o.lo[2] <= self.hi[2] + pad
    }

    /// Squared Euclidean distance from `p` to this box (`0.0` if inside, `INFINITY` if empty).
    #[inline]
    pub fn min_dist_sq(&self, p: V3) -> f64 {
        if self.is_empty() {
            return f64::INFINITY;
        }
        let dx = (self.lo[0] - p[0]).max(p[0] - self.hi[0]).max(0.0);
        let dy = (self.lo[1] - p[1]).max(p[1] - self.hi[1]).max(0.0);
        let dz = (self.lo[2] - p[2]).max(p[2] - self.hi[2]).max(0.0);
        dx * dx + dy * dy + dz * dz
    }

    /// True if this box overlaps the plane `n . x = d` within slab half-thickness `pad`
    /// (`min_{x in box} n.x <= d + pad` and `max_{x in box} n.x >= d - pad`).
    #[inline]
    pub fn overlaps_plane(&self, n: V3, d: f64, pad: f64) -> bool {
        if self.is_empty() {
            return false;
        }
        let s_min = (if n[0] >= 0.0 { self.lo[0] } else { self.hi[0] }) * n[0]
            + (if n[1] >= 0.0 { self.lo[1] } else { self.hi[1] }) * n[1]
            + (if n[2] >= 0.0 { self.lo[2] } else { self.hi[2] }) * n[2];
        let s_max = (if n[0] >= 0.0 { self.hi[0] } else { self.lo[0] }) * n[0]
            + (if n[1] >= 0.0 { self.hi[1] } else { self.lo[1] }) * n[1]
            + (if n[2] >= 0.0 { self.hi[2] } else { self.lo[2] }) * n[2];
        s_min <= d + pad && s_max >= d - pad
    }

    /// True if this box overlaps the `+x` ray `[p[0], +inf) x {p[1]} x {p[2]}` within `pad`.
    #[inline]
    pub fn overlaps_ray_x(&self, p: V3, pad: f64) -> bool {
        !self.is_empty()
            && self.hi[0] + pad >= p[0]
            && self.lo[1] - pad <= p[1]
            && self.hi[1] + pad >= p[1]
            && self.lo[2] - pad <= p[2]
            && self.hi[2] + pad >= p[2]
    }

    /// True if the 3D ray segment `origin + t * dir` for `t in [0.0, t_max]` intersects this box
    /// expanded by `pad`. Handles zero-direction axes without IEEE-754 `0/0` `NaN`s.
    #[inline]
    pub fn intersects_ray(&self, origin: V3, dir: V3, t_max: f64, pad: f64) -> bool {
        if self.is_empty() || t_max < 0.0 {
            return false;
        }
        let mut t0 = 0.0_f64;
        let mut t1 = t_max;
        for k in 0..3 {
            let lo = self.lo[k] - pad;
            let hi = self.hi[k] + pad;
            if dir[k].abs() <= 1e-300 {
                if origin[k] < lo || origin[k] > hi {
                    return false;
                }
            } else {
                let inv = 1.0 / dir[k];
                let mut a = (lo - origin[k]) * inv;
                let mut b = (hi - origin[k]) * inv;
                if a > b {
                    std::mem::swap(&mut a, &mut b);
                }
                t0 = t0.max(a);
                t1 = t1.min(b);
                if t0 > t1 {
                    return false;
                }
            }
        }
        true
    }

    #[inline]
    pub fn center(&self) -> V3 {
        [0.5 * (self.lo[0] + self.hi[0]), 0.5 * (self.lo[1] + self.hi[1]), 0.5 * (self.lo[2] + self.hi[2])]
    }

    #[inline]
    pub fn diagonal(&self) -> f64 {
        if self.is_empty() {
            0.0
        } else {
            norm3(sub3(self.hi, self.lo))
        }
    }
}

/// One node in a flat `Vec`-backed 3D AABB BVH.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BvhNode3 {
    pub bbox: Bbox3,
    /// For internal nodes (`count == 0`): left child index in `nodes`.
    /// For leaf nodes (`count > 0`): start offset in `items`.
    pub left_or_start: u32,
    /// For internal nodes (`count == 0`): right child index in `nodes`.
    pub right: u32,
    /// Number of items in a leaf (`0` for internal nodes).
    pub count: u32,
}

/// Flat, deterministic 3D AABB bounding volume hierarchy.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct AabbBvh3 {
    pub nodes: Vec<BvhNode3>,
    pub items: Vec<u32>,
    pub item_boxes: Vec<Bbox3>,
}

impl AabbBvh3 {
    /// Builds a deterministic top-down median-split 3D BVH over `item_boxes`.
    pub fn build(item_boxes: Vec<Bbox3>) -> Self {
        let mut work: Vec<(u32, Bbox3, V3)> = item_boxes
            .iter()
            .enumerate()
            .filter(|(_, b)| !b.is_empty())
            .map(|(i, &b)| (i as u32, b, b.center()))
            .collect();
        if work.is_empty() {
            return Self { nodes: Vec::new(), items: Vec::new(), item_boxes };
        }
        let mut nodes = Vec::with_capacity(2 * (work.len() / LEAF_CAP + 1));
        let mut items = Vec::with_capacity(work.len());
        Self::build_rec(&mut work, &mut nodes, &mut items);
        Self { nodes, items, item_boxes }
    }

    fn build_rec(work: &mut [(u32, Bbox3, V3)], nodes: &mut Vec<BvhNode3>, items: &mut Vec<u32>) -> u32 {
        let node_idx = nodes.len() as u32;
        let mut bbox = Bbox3::EMPTY;
        let mut cbox = Bbox3::EMPTY;
        for &(_, ref b, c) in work.iter() {
            bbox = bbox.union(b);
            cbox.grow(c);
        }
        if work.len() <= LEAF_CAP {
            work.sort_unstable_by_key(|x| x.0);
            let start = items.len() as u32;
            let count = work.len() as u32;
            for &(id, _, _) in work.iter() {
                items.push(id);
            }
            nodes.push(BvhNode3 { bbox, left_or_start: start, right: 0, count });
            return node_idx;
        }
        nodes.push(BvhNode3 { bbox, left_or_start: 0, right: 0, count: 0 });
        let dx = cbox.hi[0] - cbox.lo[0];
        let dy = cbox.hi[1] - cbox.lo[1];
        let dz = cbox.hi[2] - cbox.lo[2];
        let axis = if dx >= dy && dx >= dz {
            0
        } else if dy >= dz {
            1
        } else {
            2
        };
        let mid = work.len() / 2;
        work.select_nth_unstable_by(mid, |a, b| a.2[axis].total_cmp(&b.2[axis]).then(a.0.cmp(&b.0)));
        let (left_slice, right_slice) = work.split_at_mut(mid);
        let left_child = Self::build_rec(left_slice, nodes, items);
        let right_child = Self::build_rec(right_slice, nodes, items);
        nodes[node_idx as usize].left_or_start = left_child;
        nodes[node_idx as usize].right = right_child;
        node_idx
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
    pub fn root_bbox(&self) -> Bbox3 {
        self.nodes.first().map_or(Bbox3::EMPTY, |n| n.bbox)
    }

    #[inline]
    fn traverse(&self, mut matches: impl FnMut(&Bbox3) -> bool, mut visit: impl FnMut(u32)) {
        if self.nodes.is_empty() {
            return;
        }
        let mut inline_stack = [0u32; 64];
        let mut sp = 1usize;
        let mut spill: Vec<u32> = Vec::new();
        let mut spilled = false;
        loop {
            let idx = if spilled {
                let Some(v) = spill.pop() else { break };
                v
            } else {
                if sp == 0 {
                    break;
                }
                sp -= 1;
                inline_stack[sp]
            };
            let node = &self.nodes[idx as usize];
            if !matches(&node.bbox) {
                continue;
            }
            if node.count > 0 {
                let start = node.left_or_start as usize;
                let end = start + node.count as usize;
                for &id in &self.items[start..end] {
                    if matches(&self.item_boxes[id as usize]) {
                        visit(id);
                    }
                }
            } else if spilled {
                spill.push(node.right);
                spill.push(node.left_or_start);
            } else if sp + 2 <= inline_stack.len() {
                inline_stack[sp] = node.right;
                inline_stack[sp + 1] = node.left_or_start;
                sp += 2;
            } else {
                spill.reserve(sp + 32);
                spill.extend_from_slice(&inline_stack[..sp]);
                spill.push(node.right);
                spill.push(node.left_or_start);
                spilled = true;
            }
        }
    }

    /// Visits all item indices whose 3D AABB (padded by `pad`) contains `p`.
    #[inline]
    pub fn query_point(&self, p: V3, pad: f64, visit: impl FnMut(u32)) {
        self.traverse(|bb| bb.contains_point(p, pad), visit);
    }

    /// Visits all item indices whose 3D AABB overlaps `target` within `pad`.
    #[inline]
    pub fn query_box(&self, target: &Bbox3, pad: f64, visit: impl FnMut(u32)) {
        self.traverse(|bb| bb.overlaps(target, pad), visit);
    }

    /// Visits all item indices whose 3D AABB (padded by `pad`) intersects the ray
    /// `origin + t * dir` for `t in [0.0, t_max]`.
    #[inline]
    pub fn query_ray(&self, origin: V3, dir: V3, t_max: f64, pad: f64, visit: impl FnMut(u32)) {
        self.traverse(|bb| bb.intersects_ray(origin, dir, t_max, pad), visit);
    }

    /// Visits all item indices whose 3D AABB overlaps the `+x` ray `[p[0], +inf) x {p[1]} x {p[2]}` within `pad`.
    #[inline]
    pub fn query_ray_x(&self, p: V3, pad: f64, visit: impl FnMut(u32)) {
        self.traverse(|bb| bb.overlaps_ray_x(p, pad), visit);
    }

    /// Visits all item indices whose 3D AABB overlaps the plane `n . x = d` within `pad`.
    #[inline]
    pub fn query_plane(&self, n: V3, d: f64, pad: f64, visit: impl FnMut(u32)) {
        self.traverse(|bb| bb.overlaps_plane(n, d, pad), visit);
    }
}

/// Generic flat 3D AABB bounding volume hierarchy storing per-item payloads alongside [`AabbBvh3`].
#[derive(Clone, Debug, PartialEq)]
pub struct Bvh3<T> {
    pub items_payload: Vec<T>,
    pub bvh: AabbBvh3,
}

impl<T> Default for Bvh3<T> {
    fn default() -> Self {
        Self { items_payload: Vec::new(), bvh: AabbBvh3::default() }
    }
}

impl<T> Bvh3<T> {
    /// Builds a deterministic 3D BVH from `(bbox, payload)` pairs.
    pub fn build(entries: Vec<(Bbox3, T)>) -> Self {
        let mut boxes = Vec::with_capacity(entries.len());
        let mut items_payload = Vec::with_capacity(entries.len());
        for (b, payload) in entries {
            boxes.push(b);
            items_payload.push(payload);
        }
        Self { items_payload, bvh: AabbBvh3::build(boxes) }
    }

    /// Builds a deterministic 3D BVH from parallel `item_boxes` and `items_payload` vectors.
    pub fn from_parts(item_boxes: Vec<Bbox3>, items_payload: Vec<T>) -> Self {
        assert_eq!(item_boxes.len(), items_payload.len(), "Bvh3::from_parts length mismatch");
        Self { items_payload, bvh: AabbBvh3::build(item_boxes) }
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.bvh.is_empty()
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.items_payload.len()
    }

    #[inline]
    pub fn root_bbox(&self) -> Bbox3 {
        self.bvh.root_bbox()
    }

    #[inline]
    pub fn query_point(&self, p: V3, pad: f64, mut visit: impl FnMut(u32, &T)) {
        let payloads = &self.items_payload;
        self.bvh.query_point(p, pad, |id| visit(id, &payloads[id as usize]));
    }

    #[inline]
    pub fn query_box(&self, target: &Bbox3, pad: f64, mut visit: impl FnMut(u32, &T)) {
        let payloads = &self.items_payload;
        self.bvh.query_box(target, pad, |id| visit(id, &payloads[id as usize]));
    }

    #[inline]
    pub fn query_ray(&self, origin: V3, dir: V3, t_max: f64, pad: f64, mut visit: impl FnMut(u32, &T)) {
        let payloads = &self.items_payload;
        self.bvh.query_ray(origin, dir, t_max, pad, |id| visit(id, &payloads[id as usize]));
    }

    #[inline]
    pub fn query_ray_x(&self, p: V3, pad: f64, mut visit: impl FnMut(u32, &T)) {
        let payloads = &self.items_payload;
        self.bvh.query_ray_x(p, pad, |id| visit(id, &payloads[id as usize]));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn collect_sorted(f: impl FnOnce(&mut dyn FnMut(u32))) -> Vec<u32> {
        let mut out = Vec::new();
        let mut push = |id: u32| out.push(id);
        f(&mut push);
        let n = out.len();
        out.sort_unstable();
        out.dedup();
        assert_eq!(out.len(), n, "AabbBvh3 visited an item more than once");
        out
    }

    #[test]
    fn bvh3_matches_brute_force_point_box_and_ray_queries() {
        let mut seed = 0x9E37_79B9_7F4A_7C15_u64;
        let mut next_f = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 11) as f64) / ((1u64 << 53) as f64)
        };
        let n_entries: u32 = if cfg!(miri) { 64 } else { 1_024 };
        let n_queries: usize = if cfg!(miri) { 8 } else { 32 };
        let mut entries = Vec::with_capacity(n_entries as usize);
        for i in 0..n_entries {
            if i % 53 == 0 {
                entries.push((Bbox3::EMPTY, i * 10));
                continue;
            }
            let p0 = [next_f() * 100.0 - 50.0, next_f() * 100.0 - 50.0, next_f() * 100.0 - 50.0];
            let ext = [next_f() * 6.0, next_f() * 6.0, next_f() * 6.0];
            entries.push((Bbox3::new(p0, [p0[0] + ext[0], p0[1] + ext[1], p0[2] + ext[2]]), i * 10));
        }
        let bvh = Bvh3::build(entries.clone());
        assert_eq!(bvh.len(), n_entries as usize);
        for q in 0..n_queries {
            let p = [next_f() * 110.0 - 55.0, next_f() * 110.0 - 55.0, next_f() * 110.0 - 55.0];
            let pad = if q % 3 == 0 { 0.0 } else { 0.25 };
            let target = Bbox3::new([p[0] - 3.0, p[1] - 2.0, p[2] - 4.0], [p[0] + 3.0, p[1] + 2.0, p[2] + 4.0]);
            let dir = if q % 4 == 0 {
                [1.0, 0.0, 0.0] // exercises zero-direction axes
            } else {
                [next_f() - 0.5, next_f() - 0.5, next_f() - 0.5]
            };
            let t_max = 40.0;

            let exp_pt: Vec<u32> = entries
                .iter()
                .enumerate()
                .filter(|(_, (b, _))| b.contains_point(p, pad))
                .map(|(i, _)| i as u32)
                .collect();
            let mut got_pt = Vec::new();
            bvh.query_point(p, pad, |id, &val| {
                assert_eq!(val, id * 10);
                got_pt.push(id);
            });
            got_pt.sort_unstable();
            assert_eq!(got_pt, exp_pt);

            let exp_box: Vec<u32> = entries
                .iter()
                .enumerate()
                .filter(|(_, (b, _))| b.overlaps(&target, pad))
                .map(|(i, _)| i as u32)
                .collect();
            let got_box = collect_sorted(|cb| bvh.bvh.query_box(&target, pad, cb));
            assert_eq!(got_box, exp_box);

            let exp_ray: Vec<u32> = entries
                .iter()
                .enumerate()
                .filter(|(_, (b, _))| b.intersects_ray(p, dir, t_max, pad))
                .map(|(i, _)| i as u32)
                .collect();
            let got_ray = collect_sorted(|cb| bvh.bvh.query_ray(p, dir, t_max, pad, cb));
            assert_eq!(got_ray, exp_ray);

            let exp_rx: Vec<u32> = entries
                .iter()
                .enumerate()
                .filter(|(_, (b, _))| b.overlaps_ray_x(p, pad))
                .map(|(i, _)| i as u32)
                .collect();
            let got_rx = collect_sorted(|cb| bvh.bvh.query_ray_x(p, pad, cb));
            assert_eq!(got_rx, exp_rx);
        }
    }

    #[test]
    fn bvh3_empty_coincident_and_stack_spill() {
        let empty: Bvh3<()> = Bvh3::build(vec![(Bbox3::EMPTY, ()); 5]);
        assert!(empty.is_empty());
        let mut count = 0;
        empty.query_point([0.0; 3], 1.0, |_, _| count += 1);
        assert_eq!(count, 0);

        let depth = 80usize;
        let item_boxes: Vec<Bbox3> =
            (0..=depth).map(|i| Bbox3::new([-(i as f64) - 1.0, -1.0, -1.0], [1.0, 1.0, 1.0])).collect();
        let items: Vec<u32> = (0..=depth as u32).collect();
        let mut nodes = Vec::with_capacity(2 * depth + 1);
        for i in 0..depth {
            nodes.push(BvhNode3 {
                bbox: Bbox3::new([-(depth as f64) - 1.0, -1.0, -1.0], [1.0, 1.0, 1.0]),
                left_or_start: (i + 1) as u32,
                right: (depth + 1 + i) as u32,
                count: 0,
            });
        }
        nodes.push(BvhNode3 { bbox: item_boxes[0], left_or_start: 0, right: 0, count: 1 });
        for i in 0..depth {
            nodes.push(BvhNode3 { bbox: item_boxes[i + 1], left_or_start: (i + 1) as u32, right: 0, count: 1 });
        }
        let bvh = AabbBvh3 { nodes, items, item_boxes };
        let got = collect_sorted(|cb| bvh.query_point([0.0, 0.0, 0.0], 0.0, cb));
        assert_eq!(got, (0..=depth as u32).collect::<Vec<_>>());
    }
}
