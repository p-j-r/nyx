// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Deterministic Morton-keyed Maximal Independent Set (MIS), prefix-sum offset allocation, and
//! deadlock-free `femcore::par` map/sort utilities for 3D meshing and adaptation.

/// Computes `(lo, inv_span)` bounding-box normalization parameters over 3D `pts`.
pub fn world_bounds(pts: &[[f64; 3]]) -> ([f64; 3], [f64; 3]) {
    if pts.is_empty() {
        return ([0.0; 3], [0.0; 3]);
    }
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in pts {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let inv_span = std::array::from_fn(|k| {
        let span = hi[k] - lo[k];
        if span > 0.0 && span.is_finite() {
            1.0 / span
        } else {
            0.0
        }
    });
    (lo, inv_span)
}

/// Dilates the lower 21 bits of `v` into positions `0, 3, 6, ..., 60` of a `u64`.
#[inline]
pub fn expand_bits_21(v: u32) -> u64 {
    let mut x = (v & 0x1F_FFFF) as u64;
    x = (x | (x << 32)) & 0x001F_0000_0000_FFFF;
    x = (x | (x << 16)) & 0x001F_0000_FF00_00FF;
    x = (x | (x << 8)) & 0x100F_00F0_0F00_F00F;
    x = (x | (x << 4)) & 0x10C3_0C30_C30C_30C3;
    x = (x | (x << 2)) & 0x1249_2492_4924_9249;
    x
}

/// 63-bit 3D Morton key (21 bits per axis) over `(lo, inv_span)`.
#[inline]
pub fn morton3_63(p: [f64; 3], lo: [f64; 3], inv_span: [f64; 3]) -> u64 {
    let q = |k: usize| -> u32 {
        (((p[k] - lo[k]) * inv_span[k]).clamp(0.0, 1.0) * 2_097_151.0).round() as u32
    };
    expand_bits_21(q(0)) | (expand_bits_21(q(1)) << 1) | (expand_bits_21(q(2)) << 2)
}

/// Dilates the lower 10 bits of `v` into positions `0, 3, 6, ..., 27` of a `u32`.
#[inline]
pub fn expand_bits_10(v: u32) -> u32 {
    let mut x = v & 0x3FF;
    x = (x | (x << 16)) & 0x0300_00FF;
    x = (x | (x << 8)) & 0x0300_F00F;
    x = (x | (x << 4)) & 0x030C_30C3;
    x = (x | (x << 2)) & 0x0924_9249;
    x
}

/// 30-bit 3D Morton key (10 bits per axis) over `(lo, inv_span)`.
#[inline]
pub fn morton3_30(p: [f64; 3], lo: [f64; 3], inv_span: [f64; 3]) -> u32 {
    let q = |k: usize| -> u32 {
        (((p[k] - lo[k]) * inv_span[k]).clamp(0.0, 1.0) * 1023.0).round() as u32
    };
    expand_bits_10(q(0)) | (expand_bits_10(q(1)) << 1) | (expand_bits_10(q(2)) << 2)
}

/// Returns `true` when `len >= min_batch`, `par::active_budget() > 1`, and we are not already
/// inside a Rayon worker thread (preventing nested Rayon pool deadlocks).
#[inline]
pub fn should_parallel(len: usize, min_batch: usize) -> bool {
    len >= min_batch && crate::par::active_budget() > 1 && rayon::current_thread_index().is_none()
}

/// Evaluates `f` across `items` in deterministic order using `femcore::par::on_active_pool`
/// when `should_parallel(items.len(), min_batch)` holds.
pub fn par_map<T, R, F>(items: &[T], min_batch: usize, f: F) -> Vec<R>
where
    T: Sync,
    R: Send,
    F: Fn(&T) -> R + Sync,
{
    if should_parallel(items.len(), min_batch) {
        crate::par::on_active_pool(|| {
            use rayon::prelude::*;
            items.par_iter().map(&f).collect()
        })
    } else {
        items.iter().map(f).collect()
    }
}

/// Evaluates `f(i)` over `0..n` in deterministic index order using `femcore::par::on_active_pool`
/// when `should_parallel(n, min_batch)` holds.
pub fn par_map_indexed<R, F>(n: usize, min_batch: usize, f: F) -> Vec<R>
where
    R: Send,
    F: Fn(usize) -> R + Sync,
{
    if should_parallel(n, min_batch) {
        crate::par::on_active_pool(|| {
            use rayon::prelude::*;
            (0..n).into_par_iter().map(&f).collect()
        })
    } else {
        (0..n).map(f).collect()
    }
}

/// Evaluates `f(chunk_start, chunk)` over fixed `chunk`-sized slices in deterministic chunk order.
pub fn par_map_chunks<T, R, F>(items: &[T], chunk: usize, min_elems: usize, f: F) -> Vec<R>
where
    T: Sync,
    R: Send,
    F: Fn(usize, &[T]) -> R + Sync,
{
    let c = chunk.max(1);
    if items.is_empty() {
        return Vec::new();
    }
    let nchunks = items.len().div_ceil(c);
    if nchunks >= 2 && should_parallel(items.len(), min_elems) {
        crate::par::on_active_pool(|| {
            use rayon::prelude::*;
            (0..nchunks)
                .into_par_iter()
                .map(|ci| {
                    let s = ci * c;
                    let e = (s + c).min(items.len());
                    f(s, &items[s..e])
                })
                .collect()
        })
    } else {
        (0..nchunks)
            .map(|ci| {
                let s = ci * c;
                let e = (s + c).min(items.len());
                f(s, &items[s..e])
            })
            .collect()
    }
}

/// Deterministic sort by a strictly unique key `key(item)` (parallelized above `min_batch`).
pub fn par_sort_by_unique_key<T, K, F>(items: &mut [T], min_batch: usize, key: F)
where
    T: Send,
    K: Ord + Send,
    F: Fn(&T) -> K + Sync,
{
    if should_parallel(items.len(), min_batch) {
        crate::par::on_active_pool(|| {
            use rayon::prelude::*;
            items.par_sort_unstable_by_key(&key);
        });
    } else {
        items.sort_unstable_by_key(key);
    }
}

/// Reusable scratch workspace for `O(sum |stencil|)` deterministic greedy MIS extraction over
/// integer conflict node domains `0..n_nodes`.
#[derive(Clone, Debug, Default)]
pub struct MortonMisWorkspace {
    stamp: Vec<u32>,
    gen: u32,
}

impl MortonMisWorkspace {
    pub fn new() -> Self {
        Self::default()
    }

    #[inline]
    fn next_stamp(&mut self, n_nodes: usize) -> u32 {
        if self.stamp.len() < n_nodes {
            self.stamp.resize(n_nodes, 0);
        }
        self.gen = self.gen.wrapping_add(1);
        if self.gen == 0 {
            self.stamp[..n_nodes].fill(0);
            self.gen = 1;
        }
        self.gen
    }

    /// Greedily extracts a Maximal Independent Set from `ordered_indices` (already sorted by
    /// `(morton_key, canonical_id)`), returning `(selected, deferred)` in canonical order.
    pub fn extract_independent_ordered<'a, F>(
        &mut self,
        ordered_indices: &[usize],
        n_nodes: usize,
        mut stencil: F,
    ) -> (Vec<usize>, Vec<usize>)
    where
        F: FnMut(usize) -> &'a [u32],
    {
        self.extract_independent_with_guard(ordered_indices, n_nodes, &mut stencil, |_| true)
    }

    /// Like [`MortonMisWorkspace::extract_independent_ordered`], additionally requiring
    /// `extra_guard(idx)` to pass before accepting `idx` and stamping its conflict stencil.
    pub fn extract_independent_with_guard<'a, F, G>(
        &mut self,
        ordered_indices: &[usize],
        n_nodes: usize,
        mut stencil: F,
        mut extra_guard: G,
    ) -> (Vec<usize>, Vec<usize>)
    where
        F: FnMut(usize) -> &'a [u32],
        G: FnMut(usize) -> bool,
    {
        let gen = self.next_stamp(n_nodes);
        let mut selected = Vec::with_capacity(ordered_indices.len());
        let mut deferred = Vec::new();
        for &idx in ordered_indices {
            let st = stencil(idx);
            let free = st.iter().all(|&node| {
                let ni = node as usize;
                ni < self.stamp.len() && self.stamp[ni] != gen
            });
            if free && extra_guard(idx) {
                for &node in st {
                    self.stamp[node as usize] = gen;
                }
                selected.push(idx);
            } else {
                deferred.push(idx);
            }
        }
        (selected, deferred)
    }

    /// Partitions all `ordered_indices` into deterministic MIS batches (colors), preserving
    /// canonical Morton order inside every batch.
    pub fn partition_independent_batches<'a, F>(
        &mut self,
        ordered_indices: &[usize],
        n_nodes: usize,
        mut stencil: F,
    ) -> Vec<Vec<usize>>
    where
        F: FnMut(usize) -> &'a [u32],
    {
        let mut batches = Vec::new();
        let mut remaining: Vec<usize> = ordered_indices.to_vec();
        while !remaining.is_empty() {
            let (sel, def) = self.extract_independent_ordered(&remaining, n_nodes, |i| stencil(i));
            debug_assert!(
                !sel.is_empty(),
                "MortonMisWorkspace::partition_independent_batches: empty MIS round (out-of-range node in stencil?)"
            );
            if sel.is_empty() {
                break;
            }
            batches.push(sel);
            remaining = def;
        }
        batches
    }
}

/// Computes `(offsets, total)` exclusive prefix sums over `counts` deterministically.
pub fn prefix_sum_offsets(counts: &[usize]) -> (Vec<usize>, usize) {
    let mut offsets = Vec::with_capacity(counts.len());
    let mut acc = 0usize;
    for &c in counts {
        offsets.push(acc);
        acc += c;
    }
    (offsets, acc)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    #[test]
    fn morton3_63_bit_dilation_and_ordering_exact() {
        for k in 0..21u32 {
            assert_eq!(expand_bits_21(1u32 << k), 1u64 << (3 * k));
        }
        let naive_expand = |v: u32| -> u64 {
            let mut out = 0u64;
            for b in 0..21u32 {
                if ((v >> b) & 1) != 0 {
                    out |= 1u64 << (3 * b);
                }
            }
            out
        };
        for sample in [0u32, 1, 7, 1023, 0x15_5555, 0x0A_AAAA, 0x1F_FFFF, 123_456] {
            assert_eq!(expand_bits_21(sample), naive_expand(sample));
        }
        let pts = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 1.0]];
        let (lo, inv) = world_bounds(&pts);
        assert_eq!(morton3_63(pts[0], lo, inv), 0);
        assert!(morton3_63(pts[1], lo, inv) < morton3_63(pts[2], lo, inv));
    }

    #[test]
    fn mis_partition_is_disjoint_maximal_and_budget_invariant() {
        let n = 64usize;
        let pts: Vec<[f64; 3]> = (0..n)
            .map(|i| {
                let x = (i % 4) as f64;
                let y = ((i / 4) % 4) as f64;
                let z = (i / 16) as f64;
                [x, y, z]
            })
            .collect();
        let (lo, inv) = world_bounds(&pts);
        let stencils: Vec<Vec<u32>> = (0..n)
            .map(|i| {
                let mut s = vec![i as u32];
                if i + 1 < n {
                    s.push((i + 1) as u32);
                }
                if i + 4 < n {
                    s.push((i + 4) as u32);
                }
                s
            })
            .collect();
        let mut keys: Vec<(u64, usize)> =
            (0..n).map(|i| (morton3_63(pts[i], lo, inv), i)).collect();
        keys.sort_unstable();
        let ordered: Vec<usize> = keys.iter().map(|&(_, i)| i).collect();

        let mut ws = MortonMisWorkspace::new();
        let batches = ws.partition_independent_batches(&ordered, n, |i| &stencils[i]);
        let mut seen = BTreeSet::new();
        for batch in &batches {
            let mut batch_nodes = BTreeSet::new();
            for &idx in batch {
                assert!(seen.insert(idx));
                for &node in &stencils[idx] {
                    assert!(
                        batch_nodes.insert(node),
                        "duplicate stencil node {node} inside MIS batch"
                    );
                }
            }
        }
        assert_eq!(seen.len(), n);

        // Par map and nested Rayon safety check across active_budget 1 vs 4.
        let prev = crate::par::active_budget();
        crate::par::set_active_budget(1);
        let r1 = par_map_indexed(256, 8, |i| (i * 17) ^ 0x55);
        crate::par::set_active_budget(4);
        let r4 = par_map_indexed(256, 8, |i| (i * 17) ^ 0x55);
        let r_nested = crate::par::on_active_pool(|| {
            rayon::join(
                || par_map_indexed(256, 8, |i| (i * 17) ^ 0x55),
                || par_map_indexed(256, 8, |i| (i * 17) ^ 0x55),
            )
        });
        crate::par::set_active_budget(prev);
        assert_eq!(r1, r4);
        assert_eq!(r1, r_nested.0);
        assert_eq!(r1, r_nested.1);

        assert_eq!(prefix_sum_offsets(&[3, 0, 5, 2]), (vec![0, 3, 3, 8], 10));
    }
}
