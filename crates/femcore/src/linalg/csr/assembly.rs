//! The one matrix type of the finite-element code: assembly (`Triplets`), the operations the kernels use, and the aliases that keep
//! kernel code readable (`RCsr` real, `CCsr` complex, `Coo`, `CCoo`). Before phase 3 the kernels had a real and a complex copy of all
//! of this (`sparse`, `csparse`). A child module of `csr` so that it can build `Csr` values from their private fields.

use super::*;

/// Real matrix.
pub type RCsr = Csr<f64>;
/// Complex matrix.
pub type CCsr = Csr<C64>;
/// Complex number as the kernels write it.
pub type C = C64;

/// `re + i im`.
pub fn c(re: f64, im: f64) -> C64 {
    C64::new(re, im)
}

/// Coordinate-format builder; duplicate entries are summed when converted ([`Triplets::to_csr`]).
#[derive(Clone, Debug)]
pub struct Triplets<T: Scalar> {
    nrows: usize,
    ncols: usize,
    rows: Vec<u32>,
    cols: Vec<u32>,
    vals: Vec<T>,
}

pub type Coo = Triplets<f64>;
pub type CCoo = Triplets<C64>;

impl<T: Scalar> Triplets<T> {
    pub fn new(nrows: usize, ncols: usize) -> Self {
        assert!(
            nrows <= u32::MAX as usize && ncols <= u32::MAX as usize,
            "Triplets dimensions ({nrows}, {ncols}) overflow u32"
        );
        Triplets {
            nrows,
            ncols,
            rows: vec![],
            cols: vec![],
            vals: vec![],
        }
    }
    pub fn with_capacity(nrows: usize, ncols: usize, cap: usize) -> Self {
        assert!(
            nrows <= u32::MAX as usize && ncols <= u32::MAX as usize,
            "Triplets dimensions ({nrows}, {ncols}) overflow u32"
        );
        Triplets {
            nrows,
            ncols,
            rows: Vec::with_capacity(cap),
            cols: Vec::with_capacity(cap),
            vals: Vec::with_capacity(cap),
        }
    }
    pub fn nrows(&self) -> usize {
        self.nrows
    }
    pub fn ncols(&self) -> usize {
        self.ncols
    }
    pub fn rows(&self) -> &[u32] {
        &self.rows
    }
    pub fn cols(&self) -> &[u32] {
        &self.cols
    }
    pub fn vals(&self) -> &[T] {
        &self.vals
    }
    #[inline]
    pub fn push(&mut self, r: usize, c: usize, v: T) {
        assert!(
            r < self.nrows && c < self.ncols,
            "Triplets::push ({r}, {c}) out of bounds ({}, {})",
            self.nrows,
            self.ncols
        );
        let r_u32 = u32::try_from(r).expect("Triplets row index overflows u32");
        let c_u32 = u32::try_from(c).expect("Triplets column index overflows u32");
        self.rows.push(r_u32);
        self.cols.push(c_u32);
        self.vals.push(v);
    }
    /// Appends all entries from `other` after checking matching `(nrows, ncols)` dimensions.
    pub fn extend(&mut self, other: &Self) {
        assert!(
            self.nrows == other.nrows && self.ncols == other.ncols,
            "Triplets::extend shape mismatch: ({}, {}) != ({}, {})",
            self.nrows,
            self.ncols,
            other.nrows,
            other.ncols
        );
        assert!(
            other.rows.len() == other.cols.len() && other.rows.len() == other.vals.len(),
            "Triplets::extend buffer length mismatch"
        );
        self.rows.extend_from_slice(&other.rows);
        self.cols.extend_from_slice(&other.cols);
        self.vals.extend_from_slice(&other.vals);
    }
    /// Adds the dense block `local[a*cols.len() + b]` at `(rows[a], cols[b])`; exact zeros are skipped.
    pub fn push_block(&mut self, rows: &[usize], cols: &[usize], local: &[T]) {
        let expected = rows
            .len()
            .checked_mul(cols.len())
            .expect("push_block block size overflow");
        assert_eq!(local.len(), expected);
        for (a, &r) in rows.iter().enumerate() {
            for (b, &cc) in cols.iter().enumerate() {
                let v = local[a * cols.len() + b];
                if v != T::ZERO {
                    self.push(r, cc, v);
                }
            }
        }
    }
    /// Counting sort by row, then each row sorted by column with duplicates summed.
    pub fn to_csr(&self) -> Csr<T> {
        let n = self.nrows;
        let nnz = self.rows.len();
        assert!(
            nnz == self.cols.len() && nnz == self.vals.len(),
            "Triplets buffer length mismatch"
        );
        #[cfg(kani)]
        {
            assert!(
                n <= 2 && nnz <= 4,
                "Kani harnesses bound Triplets::to_csr dimensions"
            );
            let mut count = [0usize; 3];
            for k in 0..nnz {
                let ru = self.rows[k] as usize;
                assert!(ru < n, "Triplets row index {ru} >= {n}");
                count[ru + 1] += 1;
            }
            for i in 0..n {
                count[i + 1] += count[i];
            }
            let mut order = [0usize; 4];
            let mut next = count;
            for k in 0..nnz {
                let r = self.rows[k] as usize;
                order[next[r]] = k;
                next[r] += 1;
            }
            let mut indptr = vec![0usize; 3];
            let mut indptr_len = 1usize;
            let mut indices = vec![0u32; 4];
            let mut values = vec![T::ZERO; 4];
            let mut out_len = 0usize;
            let mut row = [(0u32, T::ZERO); 4];
            for r in 0..2 {
                if r >= n {
                    break;
                }
                let mut row_len = 0usize;
                for idx_o in count[r]..count[r + 1] {
                    let k = order[idx_o];
                    let col = self.cols[k];
                    assert!(
                        (col as usize) < self.ncols,
                        "Triplets col index {col} >= {}",
                        self.ncols
                    );
                    row[row_len] = (col, self.vals[k]);
                    row_len += 1;
                }
                sort_row_by_col(&mut row[..row_len]);
                let start = out_len;
                for idx_r in 0..row_len {
                    let (col, v) = row[idx_r];
                    if out_len > start && indices[out_len - 1] == col {
                        values[out_len - 1] = v;
                    } else {
                        indices[out_len] = col;
                        values[out_len] = v;
                        out_len += 1;
                    }
                }
                indptr[indptr_len] = out_len;
                indptr_len += 1;
            }
            indptr.truncate(indptr_len);
            indices.truncate(out_len);
            values.truncate(out_len);
            Csr::try_new(n, self.ncols, indptr, indices, values).expect("valid CSR from Triplets")
        }
        #[cfg(not(kani))]
        {
            let mut count = vec![0usize; n.checked_add(1).expect("Triplets nrows overflow")];
            for &r in &self.rows {
                let ru = r as usize;
                assert!(ru < n, "Triplets row index {ru} >= {n}");
                count[ru + 1] += 1;
            }
            for i in 0..n {
                count[i + 1] += count[i];
            }
            let mut order = vec![0usize; nnz];
            let mut next = count.clone();
            for k in 0..nnz {
                let r = self.rows[k] as usize;
                order[next[r]] = k;
                next[r] += 1;
            }
            let mut indptr = Vec::with_capacity(n + 1);
            let mut indices: Vec<u32> = Vec::with_capacity(nnz);
            let mut values: Vec<T> = Vec::with_capacity(nnz);
            indptr.push(0);
            let mut row: Vec<(u32, T)> = Vec::with_capacity(nnz);
            for r in 0..n {
                row.clear();
                for &k in &order[count[r]..count[r + 1]] {
                    let col = self.cols[k];
                    assert!(
                        (col as usize) < self.ncols,
                        "Triplets col index {col} >= {}",
                        self.ncols
                    );
                    row.push((col, self.vals[k]));
                }
                sort_row_by_col(&mut row);
                let mut i = 0;
                while i < row.len() {
                    let col = row[i].0;
                    let mut s = T::ZERO;
                    while i < row.len() && row[i].0 == col {
                        s += row[i].1;
                        i += 1;
                    }
                    indices.push(col);
                    values.push(s);
                }
                indptr.push(indices.len());
            }
            Csr::try_new(n, self.ncols, indptr, indices, values).expect("valid CSR from Triplets")
        }
    }
}

/// Sorts `(col, val)` entries within one CSR row by column index (keeping CBMC unwind bounds small under Kani).
#[inline]
fn sort_row_by_col<T: Copy>(row: &mut [(u32, T)]) {
    #[cfg(not(kani))]
    row.sort_unstable_by_key(|e| e.0);
    #[cfg(kani)]
    {
        assert!(
            row.len() <= 4,
            "Kani harnesses bound per-row sort length to <= 4"
        );
        let len = row.len();
        if len >= 2 && row[0].0 > row[1].0 {
            let t = row[0];
            row[0] = row[1];
            row[1] = t;
        }
        if len >= 4 && row[2].0 > row[3].0 {
            let t = row[2];
            row[2] = row[3];
            row[3] = t;
        }
        if len >= 3 && row[0].0 > row[2].0 {
            let t = row[0];
            row[0] = row[2];
            row[2] = t;
        }
        if len >= 4 && row[1].0 > row[3].0 {
            let t = row[1];
            row[1] = row[3];
            row[3] = t;
        }
        if len >= 3 && row[1].0 > row[2].0 {
            let t = row[1];
            row[1] = row[2];
            row[2] = t;
        }
    }
}

pub(super) type SumBlock<T> = (Vec<usize>, Vec<u32>, Vec<T>);

pub(super) fn validate_sum_parts<T: Scalar>(parts: &[Csr<T>]) -> (usize, usize) {
    let (nrows, ncols) = (parts[0].nrows, parts[0].ncols);
    for (idx, p) in parts.iter().enumerate().skip(1) {
        assert!(
            p.nrows == nrows && p.ncols == ncols,
            "Csr::sum_all shape mismatch at part {idx}: ({}, {}) != ({nrows}, {ncols})",
            p.nrows,
            p.ncols
        );
    }
    (nrows, ncols)
}

pub(super) fn sum_block_rows<T: Scalar>(parts: &[Csr<T>], r0: usize, r1: usize) -> SumBlock<T> {
    let max_nnz: usize = parts.iter().map(|p| p.indptr[r1] - p.indptr[r0]).sum();
    #[cfg(kani)]
    {
        assert!(
            r1 - r0 <= 2 && max_nnz <= 4,
            "Kani harnesses bound sum_block_rows dimensions"
        );
        let mut counts = vec![0usize; 2];
        let mut counts_len = 0usize;
        let mut idx = vec![0u32; 4];
        let mut val = vec![T::ZERO; 4];
        let mut out_len = 0usize;
        let mut row = [(0u32, T::ZERO); 4];
        for dr in 0..2 {
            let r = r0 + dr;
            if r >= r1 {
                break;
            }
            let mut row_len = 0usize;
            for p in parts {
                let (cs, vs) = p.row(r);
                for j in 0..cs.len() {
                    row[row_len] = (cs[j], vs[j]);
                    row_len += 1;
                }
            }
            sort_row_by_col(&mut row[..row_len]);
            let start = out_len;
            for idx_r in 0..row_len {
                let (cc, v) = row[idx_r];
                if out_len > start && idx[out_len - 1] == cc {
                    val[out_len - 1] = v;
                } else {
                    idx[out_len] = cc;
                    val[out_len] = v;
                    out_len += 1;
                }
            }
            counts[counts_len] = out_len - start;
            counts_len += 1;
        }
        counts.truncate(counts_len);
        idx.truncate(out_len);
        val.truncate(out_len);
        (counts, idx, val)
    }
    #[cfg(not(kani))]
    {
        let mut counts = Vec::with_capacity(r1 - r0);
        let (mut idx, mut val): (Vec<u32>, Vec<T>) =
            (Vec::with_capacity(max_nnz), Vec::with_capacity(max_nnz));
        let mut row: Vec<(u32, T)> = Vec::with_capacity(max_nnz);
        for r in r0..r1 {
            row.clear();
            for p in parts {
                let (cs, vs) = p.row(r);
                row.extend(cs.iter().copied().zip(vs.iter().copied()));
            }
            sort_row_by_col(&mut row);
            let start = idx.len();
            for &(cc, v) in &row {
                if idx.len() > start && *idx.last().unwrap() == cc {
                    *val.last_mut().unwrap() += v;
                } else {
                    idx.push(cc);
                    val.push(v);
                }
            }
            counts.push(idx.len() - start);
        }
        (counts, idx, val)
    }
}

pub(super) fn assemble_sum_blocks<T: Scalar>(
    nrows: usize,
    ncols: usize,
    blocks: Vec<SumBlock<T>>,
) -> Csr<T> {
    let total: usize = blocks.iter().map(|b| b.1.len()).sum();
    #[cfg(kani)]
    {
        assert!(
            nrows <= 2 && total <= 4,
            "Kani harnesses bound assemble_sum_blocks dimensions"
        );
        let mut indptr = vec![0usize; 3];
        let mut indptr_len = 1usize;
        let mut indices = vec![0u32; 4];
        let mut values = vec![T::ZERO; 4];
        let mut out_len = 0usize;
        for (counts, idx, val) in blocks {
            for cnt in counts {
                indptr[indptr_len] = indptr[indptr_len - 1] + cnt;
                indptr_len += 1;
            }
            for j in 0..idx.len() {
                indices[out_len] = idx[j];
                values[out_len] = val[j];
                out_len += 1;
            }
        }
        indptr.truncate(indptr_len);
        indices.truncate(out_len);
        values.truncate(out_len);
        Csr::try_new(nrows, ncols, indptr, indices, values).expect("valid summed CSR")
    }
    #[cfg(not(kani))]
    {
        let mut indptr = Vec::with_capacity(nrows + 1);
        indptr.push(0usize);
        let (mut indices, mut values) = (Vec::with_capacity(total), Vec::with_capacity(total));
        for (counts, idx, val) in blocks {
            for cnt in counts {
                indptr.push(indptr.last().unwrap() + cnt);
            }
            indices.extend(idx);
            values.extend(val);
        }
        Csr::try_new(nrows, ncols, indptr, indices, values).expect("valid summed CSR")
    }
}

/// Target local-element batch scratch budget (~4 MiB) so peak memory stays well below 2x
/// final CSR size regardless of `NYX_THREADS`.
const STATIC_BATCH_TARGET_BYTES: usize = 4 * 1024 * 1024;
const STATIC_ROW_BANDS: usize = 16;

/// Chooses a thread-count-independent cell batch size for bounded-memory static-pattern assembly.
pub fn static_batch_cells<T>(max_nb: usize, n_mats_per_cell: usize) -> usize {
    let bytes_per_cell = max_nb
        .saturating_mul(max_nb)
        .saturating_mul(std::mem::size_of::<T>())
        .saturating_mul(n_mats_per_cell.max(1))
        .max(1);
    (STATIC_BATCH_TARGET_BYTES / bytes_per_cell).clamp(64, 1024)
}

/// Precomputed contiguous row bands partitioning a [`CsrPattern`] by nonzeros for lock-free,
/// 0-ULP deterministic parallel scatter in ascending cell order.
#[derive(Clone, Debug)]
pub struct CsrRowBands {
    pub row_bounds: Vec<usize>,
    pub row_to_band: Vec<u8>,
}

impl CsrRowBands {
    /// Partitions `0..pattern.nrows` into `<= 16` contiguous row bands with balanced nonzero counts.
    pub fn new(pattern: &CsrPattern) -> Self {
        let nrows = pattern.nrows;
        let nnz = pattern.nnz();
        if nrows == 0 {
            return Self {
                row_bounds: vec![0],
                row_to_band: Vec::new(),
            };
        }
        if nnz < 4096 || nrows < 64 {
            return Self {
                row_bounds: vec![0, nrows],
                row_to_band: vec![0u8; nrows],
            };
        }
        let n_bands = STATIC_ROW_BANDS.min(nrows);
        let mut row_bounds = Vec::with_capacity(n_bands + 1);
        row_bounds.push(0);
        for b in 1..n_bands {
            let target = (nnz * b) / n_bands;
            let r = pattern.indptr[..=nrows].partition_point(|&off| off < target);
            let r = r.min(nrows);
            if r > *row_bounds.last().unwrap() {
                row_bounds.push(r);
            }
        }
        if *row_bounds.last().unwrap() < nrows {
            row_bounds.push(nrows);
        }
        let actual_bands = row_bounds.len() - 1;
        let mut row_to_band = vec![0u8; nrows];
        for b in 0..actual_bands {
            let b_u8 = u8::try_from(b).expect("band index fits u8");
            for r in row_bounds[b]..row_bounds[b + 1] {
                row_to_band[r] = b_u8;
            }
        }
        Self {
            row_bounds,
            row_to_band,
        }
    }
}

/// Static CSR sparsity pattern (`nrows`, `ncols`, `indptr`, `indices`) with strictly increasing,
/// deduplicated `u32` column indices in every row.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CsrPattern {
    pub nrows: usize,
    pub ncols: usize,
    pub indptr: Vec<usize>,
    pub indices: Vec<u32>,
}

impl CsrPattern {
    #[inline]
    pub fn nnz(&self) -> usize {
        self.indices.len()
    }

    /// Builds a static sparsity pattern directly from flattened symmetric block DOF slices.
    pub fn from_symmetric_flat(
        nrows: usize,
        ncols: usize,
        cell_dof_ptr: &[usize],
        cell_dofs_flat: &[u32],
    ) -> Self {
        assert!(
            nrows <= u32::MAX as usize && ncols <= u32::MAX as usize,
            "CsrPattern dimensions ({nrows}, {ncols}) overflow u32"
        );
        let nc = cell_dof_ptr.len().saturating_sub(1);
        if nc == 0 || nrows == 0 || ncols == 0 {
            return Self {
                nrows,
                ncols,
                indptr: vec![0usize; nrows + 1],
                indices: Vec::new(),
            };
        }
        Self::from_symmetric_indexed(nrows, ncols, nc, |ci| {
            &cell_dofs_flat[cell_dof_ptr[ci]..cell_dof_ptr[ci + 1]]
        })
    }

    /// Builds a static sparsity pattern from `nc` symmetric DOF slices `cell_dofs(ci)`.
    pub fn from_symmetric_indexed<'a, F>(
        nrows: usize,
        ncols: usize,
        nc: usize,
        cell_dofs: F,
    ) -> Self
    where
        F: Fn(usize) -> &'a [u32] + Sync,
    {
        assert!(
            nrows <= u32::MAX as usize && ncols <= u32::MAX as usize,
            "CsrPattern dimensions ({nrows}, {ncols}) overflow u32"
        );
        assert!(
            nc <= u32::MAX as usize,
            "CsrPattern cell count {nc} overflows u32"
        );
        if nc == 0 || nrows == 0 || ncols == 0 {
            return Self {
                nrows,
                ncols,
                indptr: vec![0usize; nrows + 1],
                indices: Vec::new(),
            };
        }

        let mut row_cell_ptr = vec![0usize; nrows + 1];
        for ci in 0..nc {
            for &d in cell_dofs(ci) {
                let ru = d as usize;
                assert!(
                    ru < nrows && ru < ncols,
                    "CsrPattern DOF {ru} out of bounds ({nrows}, {ncols})"
                );
                row_cell_ptr[ru + 1] += 1;
            }
        }
        for r in 0..nrows {
            row_cell_ptr[r + 1] += row_cell_ptr[r];
        }
        let total_inc = row_cell_ptr[nrows];
        let mut next = row_cell_ptr[..nrows].to_vec();
        let mut row_cell_idx = vec![0u32; total_inc];
        for ci in 0..nc {
            let ci_u32 = ci as u32;
            for &d in cell_dofs(ci) {
                let ru = d as usize;
                row_cell_idx[next[ru]] = ci_u32;
                next[ru] += 1;
            }
        }
        drop(next);

        const ROW_CHUNK: usize = 512;
        let n_chunks = nrows.div_ceil(ROW_CHUNK);
        let par = nrows > ROW_CHUNK && crate::par::threads() > 1;
        let row_cell_ptr_ref = &row_cell_ptr;
        let row_cell_idx_ref = &row_cell_idx;
        let cell_dofs_ref = &cell_dofs;
        let chunks: Vec<(Vec<usize>, Vec<u32>)> = crate::par::chunk_map(n_chunks, par, |cid| {
            let r0 = cid * ROW_CHUNK;
            let r1 = ((cid + 1) * ROW_CHUNK).min(nrows);
            let mut counts = Vec::with_capacity(r1 - r0);
            let mut idx = Vec::new();
            let mut cols: Vec<u32> = Vec::new();
            for r in r0..r1 {
                cols.clear();
                for &ci_u32 in &row_cell_idx_ref[row_cell_ptr_ref[r]..row_cell_ptr_ref[r + 1]] {
                    cols.extend_from_slice(cell_dofs_ref(ci_u32 as usize));
                }
                cols.sort_unstable();
                cols.dedup();
                counts.push(cols.len());
                idx.extend_from_slice(&cols);
            }
            (counts, idx)
        });
        drop(row_cell_ptr);
        drop(row_cell_idx);

        let total_nnz: usize = chunks.iter().map(|c| c.1.len()).sum();
        let mut indptr = Vec::with_capacity(nrows + 1);
        let mut indices = Vec::with_capacity(total_nnz);
        indptr.push(0usize);
        for (counts, idx) in chunks {
            for cnt in counts {
                indptr.push(indptr.last().unwrap() + cnt);
            }
            indices.extend(idx);
        }
        Self {
            nrows,
            ncols,
            indptr,
            indices,
        }
    }
}

/// Reusable temporary buffers for [`scatter_symmetric_batch`] so multi-batch assembly does
/// zero per-batch heap allocations after warm-up.
#[derive(Clone, Debug, Default)]
pub struct StaticScatterScratch {
    sorted_cols: Vec<(u32, u16)>,
    col_offsets: Vec<usize>,
    band_queues: Vec<Vec<(u32, u16, u32)>>,
}

/// Scatters a batch of dense symmetric-DOF cell matrices into `targets` over a static [`CsrPattern`]
/// deterministically (ascending item order per disjoint row band -> 0-ULP invariant across threads).
///
/// * `items`: pairs `(dof_cell_id, mat_slot)` specifying which cell's DOFs (`cell_dofs(dof_cell_id)`)
///   and which slice inside `mats[m][mat_ptrs[mat_slot]..]` belong to each active item in the batch.
///   Items MUST be in the desired canonical summation order (normally ascending global cell index).
/// * `mats`: `M` slices (matching `targets.len()`), each laid out as concatenated `nb * nb` row-major
///   local blocks at `mat_ptrs[mat_slot]`.
#[allow(clippy::too_many_arguments)]
pub fn scatter_symmetric_batch<'a, T, F>(
    pattern: &CsrPattern,
    bands: &CsrRowBands,
    targets: &mut [&mut [T]],
    items: &[(usize, usize)],
    cell_dofs: F,
    mats: &[&[T]],
    mat_ptrs: &[usize],
    scratch: &mut StaticScatterScratch,
) where
    T: Scalar,
    F: Fn(usize) -> &'a [u32] + Sync,
{
    assert_eq!(
        targets.len(),
        mats.len(),
        "scatter_symmetric_batch targets/mats length mismatch"
    );
    if items.is_empty() || pattern.nrows == 0 || targets.is_empty() {
        return;
    }
    let nnz = pattern.nnz();
    for (m_idx, t) in targets.iter().enumerate() {
        assert_eq!(
            t.len(),
            nnz,
            "scatter_symmetric_batch target[{m_idx}] len {} != nnz {nnz}",
            t.len()
        );
    }

    let n_items = items.len();
    scratch.sorted_cols.clear();
    scratch.col_offsets.clear();
    scratch.col_offsets.reserve(n_items + 1);
    scratch.col_offsets.push(0);

    let n_bands = bands.row_bounds.len() - 1;
    if scratch.band_queues.len() != n_bands {
        scratch.band_queues.resize_with(n_bands, Vec::new);
    }
    for q in &mut scratch.band_queues {
        q.clear();
    }

    for (item_idx, &(dof_id, _mat_slot)) in items.iter().enumerate() {
        let cdofs = cell_dofs(dof_id);
        let nb = cdofs.len();
        assert!(nb <= u16::MAX as usize, "cell DOF count {nb} overflows u16");
        let start = scratch.sorted_cols.len();
        for (c_local, &col_u32) in cdofs.iter().enumerate() {
            scratch.sorted_cols.push((col_u32, c_local as u16));
        }
        scratch.sorted_cols[start..start + nb].sort_unstable();
        scratch.col_offsets.push(scratch.sorted_cols.len());

        let item_u32 = u32::try_from(item_idx).expect("batch item index overflows u32");
        for (lr, &gr) in cdofs.iter().enumerate() {
            let b = bands.row_to_band[gr as usize] as usize;
            scratch.band_queues[b].push((item_u32, lr as u16, gr));
        }
    }

    type BandTask<'a, T> = (usize, &'a [(u32, u16, u32)], Vec<&'a mut [T]>);

    let mut rest: Vec<&mut [T]> = targets.iter_mut().map(|t| &mut **t).collect();
    let mut band_tasks: Vec<BandTask<'_, T>> = Vec::with_capacity(n_bands);
    for b in 0..n_bands {
        let base_nnz = pattern.indptr[bands.row_bounds[b]];
        let end_nnz = pattern.indptr[bands.row_bounds[b + 1]];
        let len = end_nnz - base_nnz;
        let mut slices = Vec::with_capacity(rest.len());
        for r in &mut rest {
            let whole = std::mem::take(r);
            let (head, tail) = whole.split_at_mut(len);
            slices.push(head);
            *r = tail;
        }
        band_tasks.push((base_nnz, &scratch.band_queues[b], slices));
    }

    let sorted_cols = &scratch.sorted_cols;
    let col_offsets = &scratch.col_offsets;
    let par = n_bands > 1 && n_items >= 32 && crate::par::threads() > 1;
    crate::par::for_each_mut(&mut band_tasks[..], par, |(base_nnz, queue, slices)| {
        for &(item_u32, lr_u16, gr_u32) in *queue {
            let item_idx = item_u32 as usize;
            let (_dof_id, mat_slot) = items[item_idx];
            let col_perm = &sorted_cols[col_offsets[item_idx]..col_offsets[item_idx + 1]];
            let nb = col_perm.len();
            if nb == 0 {
                continue;
            }
            let lr = lr_u16 as usize;
            let mat_row_off = mat_ptrs[mat_slot] + lr * nb;
            let r = gr_u32 as usize;
            let r_start = pattern.indptr[r];
            let r_end = pattern.indptr[r + 1];
            let row_cols = &pattern.indices[r_start..r_end];
            let rel_start = r_start - *base_nnz;
            let mut p = 0usize;
            for &(col_u32, lc) in col_perm {
                while row_cols[p] < col_u32 {
                    p += 1;
                }
                debug_assert_eq!(row_cols[p], col_u32);
                let idx_in_mat = mat_row_off + lc as usize;
                let nz_pos = rel_start + p;
                for m_idx in 0..slices.len() {
                    let v = mats[m_idx][idx_in_mat];
                    if v != T::ZERO {
                        slices[m_idx][nz_pos] += v;
                    }
                }
            }
        }
    });
}

impl<T: Scalar> Csr<T> {
    pub fn zeros(nrows: usize, ncols: usize) -> Self {
        let len = nrows.checked_add(1).expect("Csr::zeros nrows overflow");
        Self::try_new(nrows, ncols, vec![0; len], vec![], vec![]).expect("valid zero CSR")
    }
    pub fn from_diag(d: &[T]) -> Self {
        let n = d.len();
        assert!(
            n <= u32::MAX as usize,
            "Csr::from_diag dimension {n} overflows u32"
        );
        let indices: Vec<u32> = (0..n)
            .map(|i| u32::try_from(i).expect("u32 index"))
            .collect();
        Self::try_new(n, n, (0..=n).collect(), indices, d.to_vec()).expect("valid diagonal CSR")
    }
    /// From `usize` column indices (rows sorted by the caller); panics on an inconsistent matrix, which is a bug of the caller.
    pub fn from_raw(
        nrows: usize,
        ncols: usize,
        indptr: Vec<usize>,
        indices: Vec<usize>,
        values: Vec<T>,
    ) -> Self {
        let u32_indices: Vec<u32> = indices
            .into_iter()
            .map(|c| u32::try_from(c).expect("Csr::from_raw column index overflows u32"))
            .collect();
        Self::try_new(nrows, ncols, indptr, u32_indices, values).expect("a consistent CSR matrix")
    }
    #[inline]
    pub fn row_range(&self, r: usize) -> std::ops::Range<usize> {
        self.indptr[r]..self.indptr[r + 1]
    }
    /// Entry `(r, c)` (zero where not stored); rows must be sorted.
    pub fn get(&self, r: usize, c: usize) -> T {
        let (cols, vals) = self.row(r);
        if c >= self.ncols {
            return T::ZERO;
        }
        let Ok(c_u32) = u32::try_from(c) else {
            return T::ZERO;
        };
        match cols.binary_search(&c_u32) {
            Ok(p) => vals[p],
            Err(_) => T::ZERO,
        }
    }
    /// `A x` as a new vector.
    pub fn matvec(&self, x: &[T]) -> Vec<T> {
        let mut y = vec![T::ZERO; self.nrows];
        self.spmv(x, &mut y);
        y
    }
    pub fn matvec_into(&self, x: &[T], y: &mut [T]) {
        self.spmv(x, y)
    }
    /// `self + alpha * other` (same shape).
    pub fn add_scaled(&self, other: &Csr<T>, alpha: T) -> Csr<T> {
        Csr::axpby(T::ONE, self, alpha, other)
    }
    pub fn scaled(&self, a: T) -> Csr<T> {
        let mut m = self.clone();
        m.values.iter_mut().for_each(|v| *v *= a);
        m
    }
    /// The stored values, mutable (same pattern): the row and column scaling of a generalised problem.
    pub fn values_mut(&mut self) -> &mut [T] {
        &mut self.values
    }
    /// Rows `rows` and columns `cols` (index lists in the given order); entries whose column is not in `cols` are dropped.
    pub fn submatrix(&self, rows: &[usize], cols: &[usize]) -> Csr<T> {
        assert!(
            cols.len() <= u32::MAX as usize,
            "Csr::submatrix column count overflows u32"
        );
        let mut map = vec![u32::MAX; self.ncols];
        for (j, &c) in cols.iter().enumerate() {
            map[c] = u32::try_from(j).expect("u32 index");
        }
        let mut indptr = vec![0usize];
        let mut indices: Vec<u32> = Vec::new();
        let mut values: Vec<T> = Vec::new();
        let mut row: Vec<(u32, T)> = Vec::new();
        for &r in rows {
            row.clear();
            let (cs, vs) = self.row(r);
            for (&cc, &v) in cs.iter().zip(vs) {
                let j = map[cc as usize];
                if j != u32::MAX {
                    row.push((j, v));
                }
            }
            row.sort_unstable_by_key(|e| e.0);
            for &(j, v) in &row {
                indices.push(j);
                values.push(v);
            }
            indptr.push(indices.len());
        }
        Self::try_new(rows.len(), cols.len(), indptr, indices, values).expect("valid submatrix CSR")
    }
    pub fn block_diag(blocks: &[&Csr<T>]) -> Csr<T> {
        let nrows = blocks
            .iter()
            .try_fold(0usize, |acc, b| acc.checked_add(b.nrows))
            .expect("Csr::block_diag nrows overflow");
        let ncols = blocks
            .iter()
            .try_fold(0usize, |acc, b| acc.checked_add(b.ncols))
            .expect("Csr::block_diag ncols overflow");
        assert!(
            ncols <= u32::MAX as usize,
            "Csr::block_diag ncols {ncols} overflows u32"
        );
        let mut indptr = vec![0usize];
        let (mut indices, mut values) = (Vec::new(), Vec::new());
        let mut co = 0usize;
        for b in blocks {
            let co_u32 = u32::try_from(co).expect("u32 column offset");
            for r in 0..b.nrows {
                let (cs, vs) = b.row(r);
                for (&cc, &v) in cs.iter().zip(vs) {
                    indices.push(
                        cc.checked_add(co_u32)
                            .expect("Csr::block_diag index overflow"),
                    );
                    values.push(v);
                }
                indptr.push(indices.len());
            }
            co += b.ncols;
        }
        Self::try_new(nrows, ncols, indptr, indices, values).expect("valid block_diag CSR")
    }
    /// Sum of matrices of one shape. Blocks of rows are merged on the shared pool in fixed row chunks.
    pub fn sum_all(mut parts: Vec<Csr<T>>) -> Csr<T> {
        assert!(!parts.is_empty(), "Csr::sum_all requires at least one part");
        if parts.len() == 1 {
            return parts.pop().unwrap();
        }
        let (nrows, ncols) = validate_sum_parts(&parts);
        const SUM_ROW_CHUNK: usize = 512;
        let parts_ref = &parts;
        let blocks: Vec<SumBlock<T>> = crate::par::chunk_map(
            nrows.div_ceil(SUM_ROW_CHUNK),
            nrows > SUM_ROW_CHUNK && crate::par::threads() > 1,
            |b| {
                let (r0, r1) = (b * SUM_ROW_CHUNK, ((b + 1) * SUM_ROW_CHUNK).min(nrows));
                sum_block_rows(parts_ref, r0, r1)
            },
        );
        // the parts are as large as the sum: free them before the blocks are copied into the final arrays
        drop(parts);
        assemble_sum_blocks(nrows, ncols, blocks)
    }
    /// Symmetrised copy `(A + A^T)/2`.
    pub fn symmetrized(&self) -> Csr<T> {
        self.add_scaled(&self.transpose(), T::ONE)
            .scaled(T::from_f64(0.5))
    }
    /// Entrywise conjugate (identity for real matrices).
    pub fn conj(&self) -> Csr<T> {
        self.map(|v| v.conj())
    }

    /// Builds a `Csr<T>` from an owned [`CsrPattern`] and assembled value array, compacting
    /// exact `T::ZERO` entries in place with zero extra allocation when `drop_zeros` is true.
    pub fn from_pattern(pattern: CsrPattern, mut values: Vec<T>, drop_zeros: bool) -> Self {
        let CsrPattern {
            nrows,
            ncols,
            mut indptr,
            mut indices,
        } = pattern;
        assert_eq!(
            values.len(),
            indices.len(),
            "Csr::from_pattern values length mismatch"
        );
        if drop_zeros && values.contains(&T::ZERO) {
            let mut w = 0usize;
            let mut prev_end = 0usize;
            for r in 0..nrows {
                let row_end = indptr[r + 1];
                for k in prev_end..row_end {
                    let v = values[k];
                    if v != T::ZERO {
                        indices[w] = indices[k];
                        values[w] = v;
                        w += 1;
                    }
                }
                prev_end = row_end;
                indptr[r + 1] = w;
            }
            indices.truncate(w);
            values.truncate(w);
        }
        Self::try_new(nrows, ncols, indptr, indices, values).expect("valid CSR from CsrPattern")
    }

    /// Builds a `Csr<T>` borrowing `&CsrPattern` (used when multiple outputs share a pattern).
    pub fn from_shared_pattern(pattern: &CsrPattern, values: Vec<T>, drop_zeros: bool) -> Self {
        assert_eq!(
            values.len(),
            pattern.indices.len(),
            "Csr::from_shared_pattern values length mismatch"
        );
        if !drop_zeros || !values.contains(&T::ZERO) {
            return Self::try_new(
                pattern.nrows,
                pattern.ncols,
                pattern.indptr.clone(),
                pattern.indices.clone(),
                values,
            )
            .expect("valid CSR from shared CsrPattern");
        }
        const COMPACT_ROW_CHUNK: usize = 512;
        let nrows = pattern.nrows;
        let n_chunks = nrows.div_ceil(COMPACT_ROW_CHUNK).max(1);
        let par = nrows > COMPACT_ROW_CHUNK && crate::par::threads() > 1;
        let blocks: Vec<SumBlock<T>> = crate::par::chunk_map(n_chunks, par, |cid| {
            let r0 = cid * COMPACT_ROW_CHUNK;
            let r1 = ((cid + 1) * COMPACT_ROW_CHUNK).min(nrows);
            let mut counts = Vec::with_capacity(r1 - r0);
            let mut idx = Vec::new();
            let mut vals = Vec::new();
            for r in r0..r1 {
                let mut cnt = 0usize;
                for k in pattern.indptr[r]..pattern.indptr[r + 1] {
                    let v = values[k];
                    if v != T::ZERO {
                        idx.push(pattern.indices[k]);
                        vals.push(v);
                        cnt += 1;
                    }
                }
                counts.push(cnt);
            }
            (counts, idx, vals)
        });
        drop(values);
        assemble_sum_blocks(pattern.nrows, pattern.ncols, blocks)
    }
}

impl Csr<C64> {
    /// The real part of every entry (same pattern).
    pub fn real_part(&self) -> Csr<f64> {
        self.map(|z| z.re)
    }
    /// All imaginary parts are exactly zero.
    pub fn is_real(&self) -> bool {
        self.values.iter().all(|z| z.im == 0.0)
    }
}
