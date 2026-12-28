// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Static condensation (element-level Schur complement elimination) for high-order `hp`
//! discretisations (`p >= 5`).
//!
//! Eliminates uncoupled cell-interior DOF blocks `I_c` against the shared vertex/edge/face
//! interface `B` before passing the reduced Schur complement
//! `S = M_BB - sum_c M_{B,I_c} M_{I_c,I_c}^{-1} M_{I_c,B}` to [`ShiftedFactorization`].
//!
//! Design invariants:
//! - Borrows `&'a Csr<T>` matrices `A` and optional `B` without cloning them.
//! - Runs every cell's dense partial-pivoting LU, triangular solves, and GEMMs strictly with
//!   `Par::Seq` and accumulates `Delta_c` into `S` (and `contrib_c` into `rhs_B`) strictly in
//!   ascending block order `0..k`, ensuring 0-ULP determinism across `NYX_THREADS` (`ADR 11`).
//! - Precomputes the exact union CSR sparsity pattern `(s_indptr, s_indices)` of `S` once in
//!   [`CondensedShiftedSolver::new`] and reuses symbolic analysis across detune shifts via
//!   [`ShiftedFactorization::replace_matrices`].
//! - Uses [`SingularRecovery::Disabled`] on the condensed interface factorization so a shift
//!   landing on a pole propagates [`SolverError::Singular`] cleanly to the outer detune loop.

use super::dofmap::HpDofMap;
use crate::linalg::csr::Csr;
use crate::linalg::direct::{
    Definiteness, FactorBackend, FactorDiagnostics, FactorStats, ShiftedFactorization,
    ShiftedSolver, SingularRecovery, SolverError, Used,
};
use crate::linalg::faer_glue::{clear_upper_vector_state, FaerScalar};
use crate::linalg::ordering::FillOrdering;
use crate::linalg::scalar::C64;
use crate::periodic::Reduction;
use faer::dyn_stack::{MemBuffer, MemStack};
use faer::linalg::lu::partial_pivoting::factor::{lu_in_place, lu_in_place_scratch};
use faer::linalg::matmul::matmul;
use faer::linalg::triangular_solve::{
    solve_unit_lower_triangular_in_place, solve_upper_triangular_in_place,
};
use faer::{Accum, MatMut, MatRef, Par};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

/// Maximum number of cell blocks whose dense `Delta_c` / `contrib_c` temporaries are held live
/// simultaneously during parallel batched condensation or forward elimination.
const CONDENSE_BATCH_CELLS: usize = 32;
const SOLVE_BATCH_CELLS: usize = 64;

/// Relative pivot threshold below which a cell-interior block `M_{I_c,I_c}` is treated as singular.
const INTERIOR_SINGULAR_REL_TOL: f64 = 1e-13;

fn condense_fill_ordering() -> FillOrdering {
    match std::env::var("NYX_ORDERING").ok().as_deref() {
        Some("amd") => FillOrdering::Amd,
        Some("auto") => FillOrdering::Auto,
        Some("nd") => FillOrdering::NestedDissection,
        _ => FillOrdering::Auto,
    }
}

fn par_map_in_order<R: Send, F: Fn(usize) -> R + Sync + Send>(
    len: usize,
    parallel: bool,
    f: F,
) -> Vec<R> {
    #[cfg(not(kani))]
    if parallel && len > 1 && !crate::linalg::direct::deterministic_factor_env() {
        if rayon::current_thread_index().is_some() {
            if crate::par::factor_threads() > 1 {
                use rayon::prelude::*;
                return (0..len).into_par_iter().map(f).collect();
            }
            return (0..len).map(f).collect();
        }
        return crate::linalg::par::chunk_map(len, true, f);
    }
    (0..len).map(f).collect()
}

fn run_on_factor_pool<R: Send>(f: impl FnOnce() -> R + Send) -> R {
    if rayon::current_thread_index().is_some() {
        f()
    } else {
        crate::par::on_factor_pool(f)
    }
}

/// Collects candidate cell-interior DOF blocks mapped into a `free` DOF numbering.
///
/// Builds an `O(n_comp * dof_map.n_dofs)` lookup table once and emits one sorted, deduplicated
/// block of free indices per cell that owns at least one unconstrained interior DOF.
pub fn collect_cell_interior_blocks_from_free(
    dof_map: &HpDofMap,
    n_comp: usize,
    free: &[usize],
) -> Vec<Vec<usize>> {
    if n_comp == 0 {
        return Vec::new();
    }
    let n_tot = n_comp
        .checked_mul(dof_map.n_dofs)
        .expect("total DOF count overflows usize");
    let mut global_to_free = vec![usize::MAX; n_tot];
    for (fi, &g) in free.iter().enumerate() {
        assert!(g < n_tot, "free DOF {g} out of range for n_tot={n_tot}");
        global_to_free[g] = fi;
    }

    let nc = dof_map.cell_interior_offsets.len().saturating_sub(1);
    let mut blocks = Vec::new();
    for c in 0..nc {
        let lo = dof_map.cell_interior_offsets[c];
        let hi = dof_map.cell_interior_offsets[c + 1];
        if lo >= hi {
            continue;
        }
        let mut block = Vec::with_capacity((hi - lo) * n_comp);
        for s in lo..hi {
            let base = n_comp * s;
            for comp in 0..n_comp {
                let fi = global_to_free[base + comp];
                if fi != usize::MAX {
                    block.push(fi);
                }
            }
        }
        if !block.is_empty() {
            block.sort_unstable();
            block.dedup();
            blocks.push(block);
        }
    }
    blocks
}

/// Collects candidate cell-interior DOF blocks from a periodic/Dirichlet [`Reduction`].
///
/// Retains only unconstrained, non-periodic-mapped root interior DOFs satisfying
/// `red.index_of[g] != usize::MAX`, `(red.ratio[g] - C64::ONE).norm() < 1e-12`, and
/// `red.roots[red.index_of[g]] == g`.
pub fn collect_cell_interior_blocks_from_reduction(
    dof_map: &HpDofMap,
    n_comp: usize,
    red: &Reduction,
) -> Vec<Vec<usize>> {
    if n_comp == 0 {
        return Vec::new();
    }
    let n_tot = n_comp
        .checked_mul(dof_map.n_dofs)
        .expect("total DOF count overflows usize");
    let nc = dof_map.cell_interior_offsets.len().saturating_sub(1);
    let mut blocks = Vec::new();
    for c in 0..nc {
        let lo = dof_map.cell_interior_offsets[c];
        let hi = dof_map.cell_interior_offsets[c + 1];
        if lo >= hi {
            continue;
        }
        let mut block = Vec::with_capacity((hi - lo) * n_comp);
        for s in lo..hi {
            let base = n_comp * s;
            for comp in 0..n_comp {
                let g = base + comp;
                if g >= n_tot || g >= red.index_of.len() || g >= red.ratio.len() {
                    continue;
                }
                let ri = red.index_of[g];
                if ri != usize::MAX
                    && (red.ratio[g] - C64::ONE).norm() < 1e-12
                    && red.roots.get(ri).copied() == Some(g)
                {
                    block.push(ri);
                }
            }
        }
        if !block.is_empty() {
            block.sort_unstable();
            block.dedup();
            blocks.push(block);
        }
    }
    blocks
}

struct BlockMeta {
    /// Sorted unique global DOF indices in `0..n`.
    dofs: Vec<usize>,
    /// Sorted unique interface DOF indices in `0..n_b` coupled to this block in `A` or `B`.
    b_cols: Vec<usize>,
    /// Pre-indexed `(local_b_row, local_i_col, csr_val_idx)` entries of `A_{B, I_c}`.
    m_bi_a: Vec<(u32, u32, usize)>,
    /// Pre-indexed `(local_b_row, local_i_col, csr_val_idx)` entries of `B_{B, I_c}`.
    m_bi_b: Vec<(u32, u32, usize)>,
}

struct BlockFactor<T: FaerScalar> {
    /// Packed column-major LU factor of `M_{ii}` (`m_c x m_c`).
    lu: Vec<T>,
    /// Row pivot permutation with `(P M_{ii})[i, :] = M_{ii}[perm[i], :]`.
    perm: Vec<usize>,
    /// Column-major off-diagonal coupling `M_{ib} = A_{ib} - sigma B_{ib}` (`m_c x b_c`).
    m_ib: Vec<T>,
    /// Column-major off-diagonal coupling `M_{bi} = A_{bi} - sigma B_{bi}` (`b_c x m_c`).
    m_bi: Vec<T>,
}

/// Shifted sparse solver using element-level static condensation of uncoupled interior DOF blocks.
///
/// Implements [`ShiftedSolver<T>`] with zero shared mutable state in
/// [`ShiftedSolver::solve_block_in_place`], so `ParShiftInvert` can issue concurrent single-column
/// solves safely across threads.
pub struct CondensedShiftedSolver<'a, T: FaerScalar> {
    a: &'a Csr<T>,
    b: Option<&'a Csr<T>>,
    definiteness: Definiteness,
    n: usize,
    n_b: usize,
    n_i: usize,
    b_dofs: Vec<usize>,
    global_to_b: Vec<usize>,
    new_block_of: Vec<usize>,
    local_in_block: Vec<usize>,
    blocks: Vec<BlockMeta>,
    s_indptr: Vec<usize>,
    s_indices: Vec<u32>,
    cell_factors: Vec<BlockFactor<T>>,
    s_fac: Option<ShiftedFactorization<T>>,
    fallback_fac: Option<ShiftedFactorization<T>>,
    factored: bool,
    analyse_secs: f64,
    numeric_secs_total: f64,
    numeric_secs_last: f64,
    numeric_count: usize,
    assemble_secs_last: f64,
    solves: AtomicUsize,
}

#[inline]
fn scatter_row_entry<T: FaerScalar>(
    row_cols: &[u32],
    row_vals: &mut [T],
    cursor: &mut usize,
    col_u32: u32,
    val: T,
) {
    let mut p = *cursor;
    while p < row_cols.len() && row_cols[p] < col_u32 {
        p += 1;
    }
    if p < row_cols.len() && row_cols[p] == col_u32 {
        row_vals[p] += val;
        *cursor = p;
    } else if let Ok(idx) = row_cols.binary_search(&col_u32) {
        row_vals[idx] += val;
        *cursor = idx;
    }
}

#[inline]
fn apply_perm_and_solve_lu<T: FaerScalar>(
    lu: &[T],
    perm: &[usize],
    m: usize,
    rhs: &mut [T],
    nrhs: usize,
) {
    if m == 0 || nrhs == 0 {
        return;
    }
    let mut tmp = vec![T::ZERO; m];
    for c in 0..nrhs {
        let col = &mut rhs[c * m..(c + 1) * m];
        for i in 0..m {
            tmp[i] = col[perm[i]];
        }
        col.copy_from_slice(&tmp);
    }
    let lu_ref = MatRef::from_column_major_slice(T::faer_slice(lu), m, m);
    let mut rhs_mut = MatMut::from_column_major_slice_mut(T::faer_slice_mut(rhs), m, nrhs);
    solve_unit_lower_triangular_in_place(lu_ref, rhs_mut.as_mut(), Par::Seq);
    solve_upper_triangular_in_place(lu_ref, rhs_mut, Par::Seq);
    clear_upper_vector_state();
}

impl<'a, T: FaerScalar> CondensedShiftedSolver<'a, T> {
    /// Builds a statically condensed shifted solver borrowing `a` and optional `b`.
    ///
    /// Candidate `raw_blocks` are validated for overlaps and cross-block couplings across both
    /// `a` and `b` (including `B -> I` back-couplings for unsymmetric matrices). Any conflicting
    /// block is deterministically demoted into the interface set `B`. If no blocks survive, falls
    /// back directly to a single [`ShiftedFactorization`] on `(a, b)`.
    pub fn new(
        a: &'a Csr<T>,
        b: Option<&'a Csr<T>>,
        raw_blocks: Vec<Vec<usize>>,
        definiteness: Definiteness,
    ) -> Result<Self, SolverError> {
        let t0 = Instant::now();
        let n = a.nrows();
        if a.ncols() != n {
            return Err(SolverError::InvalidArgument("matrix A must be square"));
        }
        if b.is_some_and(|bm| bm.nrows() != n || bm.ncols() != n) {
            return Err(SolverError::InvalidArgument(
                "A and B must have the same square dimensions",
            ));
        }

        // 1. Validate candidate blocks and demote overlapping blocks deterministically.
        let mut block_of = vec![usize::MAX; n];
        let mut active_block = vec![false; raw_blocks.len()];
        let mut cand_blocks: Vec<Vec<usize>> = Vec::with_capacity(raw_blocks.len());
        for (bid, mut blk) in raw_blocks.into_iter().enumerate() {
            blk.sort_unstable();
            blk.dedup();
            if blk.iter().any(|&d| d >= n) {
                return Err(SolverError::InvalidArgument(
                    "interior block index out of range",
                ));
            }
            if blk.is_empty() {
                cand_blocks.push(blk);
                continue;
            }
            if blk.iter().any(|&d| block_of[d] != usize::MAX) {
                cand_blocks.push(blk);
                continue;
            }
            for &d in &blk {
                block_of[d] = bid;
            }
            active_block[bid] = true;
            cand_blocks.push(blk);
        }

        // 2. Structural isolation check across all rows of `A` and `B`.
        // Demoting `max(br, bc)` only turns interior DOFs into `B` DOFs, so a single pass
        // guarantees no retained interior block couples to any other retained interior block.
        let mut check_matrix = |mat: &Csr<T>| {
            for r in 0..n {
                let (cols, _) = mat.row(r);
                for &col_u32 in cols {
                    let br = block_of[r];
                    if br == usize::MAX {
                        continue;
                    }
                    let bc = block_of[col_u32 as usize];
                    if bc != usize::MAX && br != bc {
                        let demote = br.max(bc);
                        active_block[demote] = false;
                        for &d in &cand_blocks[demote] {
                            block_of[d] = usize::MAX;
                        }
                    }
                }
            }
        };
        check_matrix(a);
        if let Some(bm) = b {
            check_matrix(bm);
        }

        // 3. Partition `0..n` into sorted interface `b_dofs` and retained compact blocks `0..k`.
        let mut global_to_b = vec![usize::MAX; n];
        let mut b_dofs = Vec::new();
        for (d, &bid) in block_of.iter().enumerate() {
            if bid == usize::MAX {
                global_to_b[d] = b_dofs.len();
                b_dofs.push(d);
            }
        }
        let n_b = b_dofs.len();
        let n_i = n - n_b;

        let mut old_to_new = vec![usize::MAX; cand_blocks.len()];
        let mut retained_dofs: Vec<Vec<usize>> = Vec::new();
        for (old_id, blk) in cand_blocks.into_iter().enumerate() {
            if active_block[old_id] && !blk.is_empty() {
                old_to_new[old_id] = retained_dofs.len();
                retained_dofs.push(blk);
            }
        }

        if retained_dofs.is_empty() {
            let mut fb = ShiftedFactorization::new(a, b, definiteness)?;
            fb.ordering = condense_fill_ordering();
            fb.recovery = SingularRecovery::Disabled;
            fb.set_shift_invert_pencil(b.is_some());
            return Ok(Self {
                a,
                b,
                definiteness,
                n,
                n_b: n,
                n_i: 0,
                b_dofs,
                global_to_b,
                new_block_of: Vec::new(),
                local_in_block: Vec::new(),
                blocks: Vec::new(),
                s_indptr: Vec::new(),
                s_indices: Vec::new(),
                cell_factors: Vec::new(),
                s_fac: None,
                fallback_fac: Some(fb),
                factored: false,
                analyse_secs: t0.elapsed().as_secs_f64(),
                numeric_secs_total: 0.0,
                numeric_secs_last: 0.0,
                numeric_count: 0,
                assemble_secs_last: 0.0,
                solves: AtomicUsize::new(0),
            });
        }

        let k = retained_dofs.len();
        let mut new_block_of = vec![usize::MAX; n];
        let mut local_in_block = vec![usize::MAX; n];
        for (new_id, dofs) in retained_dofs.iter().enumerate() {
            for (loc, &g) in dofs.iter().enumerate() {
                new_block_of[g] = new_id;
                local_in_block[g] = loc;
            }
        }

        // 4. Collect sorted unique interface neighbors `b_cols[c]` catching both `(I_c, B)` and
        // `(B, I_c)` couplings across `A` and `B` (including unsymmetric matrices).
        let mut nbrs: Vec<Vec<usize>> = vec![Vec::new(); k];
        let collect_nbrs = |mat: &Csr<T>, nbrs: &mut [Vec<usize>]| {
            for r in 0..n {
                let br = new_block_of[r];
                let (cols, _) = mat.row(r);
                if br != usize::MAX {
                    for &col_u32 in cols {
                        let col = col_u32 as usize;
                        if new_block_of[col] == usize::MAX {
                            nbrs[br].push(global_to_b[col]);
                        }
                    }
                } else {
                    let b_row = global_to_b[r];
                    for &col_u32 in cols {
                        let bc = new_block_of[col_u32 as usize];
                        if bc != usize::MAX {
                            nbrs[bc].push(b_row);
                        }
                    }
                }
            }
        };
        collect_nbrs(a, &mut nbrs);
        if let Some(bm) = b {
            collect_nbrs(bm, &mut nbrs);
        }
        for list in &mut nbrs {
            list.sort_unstable();
            list.dedup();
        }

        // 5. Pre-index `M_{B, I_c}` CSR value positions so `set_shift` extracts `M_bi` in O(nnz).
        let mut m_bi_a: Vec<Vec<(u32, u32, usize)>> = vec![Vec::new(); k];
        let mut m_bi_b: Vec<Vec<(u32, u32, usize)>> = vec![Vec::new(); k];
        let index_bi = |mat: &Csr<T>, out: &mut [Vec<(u32, u32, usize)>]| {
            let indptr = mat.indptr();
            let indices = mat.indices();
            for (b_row, &r) in b_dofs.iter().enumerate() {
                for pos in indptr[r]..indptr[r + 1] {
                    let col = indices[pos] as usize;
                    let bc = new_block_of[col];
                    if bc != usize::MAX {
                        let lb = nbrs[bc]
                            .binary_search(&b_row)
                            .expect("b_row recorded in nbrs[bc]");
                        let lc = local_in_block[col];
                        out[bc].push((lb as u32, lc as u32, pos));
                    }
                }
            }
        };
        index_bi(a, &mut m_bi_a);
        if let Some(bm) = b {
            index_bi(bm, &mut m_bi_b);
        }

        let blocks: Vec<BlockMeta> = retained_dofs
            .into_iter()
            .zip(nbrs)
            .zip(m_bi_a.into_iter().zip(m_bi_b))
            .map(|((dofs, b_cols), (m_bi_a, m_bi_b))| BlockMeta {
                dofs,
                b_cols,
                m_bi_a,
                m_bi_b,
            })
            .collect();

        // 6. Precompute the exact union CSR sparsity pattern `(s_indptr, s_indices)` of `S`.
        // Diagonal `(br, br)` is always included so `replace_matrices(&s_csr, None)` matches
        // `direct::assemble`'s pattern identically on subsequent detune shifts.
        let mut b_to_cells: Vec<Vec<usize>> = vec![Vec::new(); n_b];
        for (c, meta) in blocks.iter().enumerate() {
            for &br in &meta.b_cols {
                b_to_cells[br].push(c);
            }
        }
        let mut marker = vec![usize::MAX; n_b];
        let mut touched: Vec<u32> = Vec::new();
        let mut s_indptr = Vec::with_capacity(n_b + 1);
        s_indptr.push(0);
        let mut s_indices: Vec<u32> = Vec::new();
        for (br, &r) in b_dofs.iter().enumerate() {
            touched.clear();
            marker[br] = br;
            touched.push(br as u32);
            let (a_cols, _) = a.row(r);
            for &col_u32 in a_cols {
                let bc = global_to_b[col_u32 as usize];
                if bc != usize::MAX && marker[bc] != br {
                    marker[bc] = br;
                    touched.push(bc as u32);
                }
            }
            if let Some(bm) = b {
                let (b_cols_row, _) = bm.row(r);
                for &col_u32 in b_cols_row {
                    let bc = global_to_b[col_u32 as usize];
                    if bc != usize::MAX && marker[bc] != br {
                        marker[bc] = br;
                        touched.push(bc as u32);
                    }
                }
            }
            for &c in &b_to_cells[br] {
                for &bj in &blocks[c].b_cols {
                    if marker[bj] != br {
                        marker[bj] = br;
                        touched.push(bj as u32);
                    }
                }
            }
            touched.sort_unstable();
            s_indices.extend_from_slice(&touched);
            if s_indices.len().saturating_add(n_b) >= u32::MAX as usize / 2 {
                return Err(SolverError::TooLarge);
            }
            s_indptr.push(s_indices.len());
        }

        Ok(Self {
            a,
            b,
            definiteness,
            n,
            n_b,
            n_i,
            b_dofs,
            global_to_b,
            new_block_of,
            local_in_block,
            blocks,
            s_indptr,
            s_indices,
            cell_factors: Vec::new(),
            s_fac: None,
            fallback_fac: None,
            factored: false,
            analyse_secs: t0.elapsed().as_secs_f64(),
            numeric_secs_total: 0.0,
            numeric_secs_last: 0.0,
            numeric_count: 0,
            assemble_secs_last: 0.0,
            solves: AtomicUsize::new(0),
        })
    }

    /// Number of retained interface DOFs (`|B|`).
    #[inline]
    pub fn n_interface(&self) -> usize {
        self.n_b
    }

    /// Number of eliminated cell-interior DOFs (`|I|`).
    #[inline]
    pub fn n_eliminated(&self) -> usize {
        self.n_i
    }

    /// Sparse factor non-zeros of the interface factorization (or fallback factorization).
    #[inline]
    pub fn factor_nnz(&self) -> usize {
        self.stats().factor_nnz
    }

    /// Pivot, inertia, and recovery diagnostics of the interface (or fallback) factorization.
    #[inline]
    pub fn diagnostics(&self) -> FactorDiagnostics {
        if self.blocks.is_empty() {
            self.fallback_fac
                .as_ref()
                .map_or_else(FactorDiagnostics::default, |f| f.diagnostics())
        } else {
            self.s_fac
                .as_ref()
                .map_or_else(FactorDiagnostics::default, |f| f.diagnostics())
        }
    }

    fn factor_cell(&self, c: usize, sigma: T) -> Result<(BlockFactor<T>, Vec<T>), SolverError> {
        let meta = &self.blocks[c];
        let m_c = meta.dofs.len();
        let b_c = meta.b_cols.len();

        let mut lu = vec![T::ZERO; m_c * m_c];
        let mut m_ib = vec![T::ZERO; m_c * b_c];
        let mut m_bi = vec![T::ZERO; b_c * m_c];

        // Extract `M_{ii} = A_{ii} - sigma B_{ii}` and `M_{ib} = A_{ib} - sigma B_{ib}`.
        for (lr, &r) in meta.dofs.iter().enumerate() {
            let (a_cols, a_vals) = self.a.row(r);
            for (&col_u32, &val) in a_cols.iter().zip(a_vals) {
                let col = col_u32 as usize;
                let bc = self.new_block_of[col];
                if bc == c {
                    let lc = self.local_in_block[col];
                    lu[lc * m_c + lr] += val;
                } else if bc == usize::MAX {
                    let lb = meta
                        .b_cols
                        .binary_search(&self.global_to_b[col])
                        .expect("interface neighbor recorded in b_cols");
                    m_ib[lb * m_c + lr] += val;
                }
            }
            match self.b {
                Some(bm) => {
                    let (b_cols_row, b_vals) = bm.row(r);
                    for (&col_u32, &val) in b_cols_row.iter().zip(b_vals) {
                        let col = col_u32 as usize;
                        let bc = self.new_block_of[col];
                        if bc == c {
                            let lc = self.local_in_block[col];
                            lu[lc * m_c + lr] -= sigma * val;
                        } else if bc == usize::MAX {
                            let lb = meta
                                .b_cols
                                .binary_search(&self.global_to_b[col])
                                .expect("interface neighbor recorded in b_cols");
                            m_ib[lb * m_c + lr] -= sigma * val;
                        }
                    }
                }
                None => {
                    lu[lr * m_c + lr] -= sigma;
                }
            }
        }

        // Extract `M_{bi} = A_{bi} - sigma B_{bi}` via pre-indexed positions.
        let a_vals = self.a.values();
        for &(lb, lc, pos) in &meta.m_bi_a {
            m_bi[lc as usize * b_c + lb as usize] += a_vals[pos];
        }
        if let Some(bm) = self.b {
            let b_vals = bm.values();
            for &(lb, lc, pos) in &meta.m_bi_b {
                m_bi[lc as usize * b_c + lb as usize] -= sigma * b_vals[pos];
            }
        }

        if !lu.iter().all(|v| v.is_finite())
            || !m_ib.iter().all(|v| v.is_finite())
            || !m_bi.iter().all(|v| v.is_finite())
        {
            return Err(SolverError::Singular);
        }

        // Dense partial-pivoting LU of `M_{ii}` strictly on `Par::Seq`.
        let (mut perm, mut inv) = (vec![0usize; m_c], vec![0usize; m_c]);
        let mut mem = MemBuffer::new(lu_in_place_scratch::<usize, T::Elem>(
            m_c,
            m_c,
            Par::Seq,
            Default::default(),
        ));
        let mat = MatMut::from_column_major_slice_mut(T::faer_slice_mut(&mut lu), m_c, m_c);
        let _ = lu_in_place(
            mat,
            &mut perm,
            &mut inv,
            Par::Seq,
            MemStack::new(&mut mem),
            Default::default(),
        );
        clear_upper_vector_state();

        let mut max_diag = 0.0_f64;
        let mut min_diag = f64::INFINITY;
        for i in 0..m_c {
            let d = lu[i * m_c + i];
            let mag = d.modulus();
            if !mag.is_finite() {
                return Err(SolverError::Singular);
            }
            if mag > max_diag {
                max_diag = mag;
            }
            if mag < min_diag {
                min_diag = mag;
            }
        }
        if !max_diag.is_finite()
            || !min_diag.is_finite()
            || max_diag == 0.0
            || min_diag <= INTERIOR_SINGULAR_REL_TOL * max_diag
        {
            return Err(SolverError::Singular);
        }

        let delta_c = if b_c > 0 {
            let mut w = m_ib.clone();
            apply_perm_and_solve_lu(&lu, &perm, m_c, &mut w, b_c);
            let mut delta = vec![T::ZERO; b_c * b_c];
            let m_bi_ref = MatRef::from_column_major_slice(T::faer_slice(&m_bi), b_c, m_c);
            let w_ref = MatRef::from_column_major_slice(T::faer_slice(&w), m_c, b_c);
            let delta_mut =
                MatMut::from_column_major_slice_mut(T::faer_slice_mut(&mut delta), b_c, b_c);
            matmul(
                delta_mut,
                Accum::Replace,
                m_bi_ref,
                w_ref,
                T::to_faer(-T::ONE),
                Par::Seq,
            );
            clear_upper_vector_state();
            delta
        } else {
            Vec::new()
        };

        Ok((
            BlockFactor {
                lu,
                perm,
                m_ib,
                m_bi,
            },
            delta_c,
        ))
    }

    fn forward_cell(&self, c: usize, rhs: &[T], nrhs: usize) -> Vec<T> {
        let meta = &self.blocks[c];
        let bf = &self.cell_factors[c];
        let m_c = meta.dofs.len();
        let b_c = meta.b_cols.len();
        if m_c == 0 || b_c == 0 || nrhs == 0 {
            return Vec::new();
        }
        let mut z = vec![T::ZERO; m_c * nrhs];
        for col in 0..nrhs {
            let src = &rhs[col * self.n..(col + 1) * self.n];
            let dst = &mut z[col * m_c..(col + 1) * m_c];
            for (lr, &gr) in meta.dofs.iter().enumerate() {
                dst[lr] = src[gr];
            }
        }
        apply_perm_and_solve_lu(&bf.lu, &bf.perm, m_c, &mut z, nrhs);
        let mut contrib = vec![T::ZERO; b_c * nrhs];
        let m_bi_ref = MatRef::from_column_major_slice(T::faer_slice(&bf.m_bi), b_c, m_c);
        let z_ref = MatRef::from_column_major_slice(T::faer_slice(&z), m_c, nrhs);
        let c_mut = MatMut::from_column_major_slice_mut(T::faer_slice_mut(&mut contrib), b_c, nrhs);
        matmul(
            c_mut,
            Accum::Replace,
            m_bi_ref,
            z_ref,
            T::to_faer(-T::ONE),
            Par::Seq,
        );
        clear_upper_vector_state();
        contrib
    }

    fn backward_cell(&self, c: usize, rhs: &[T], x_b: &[T], nrhs: usize) -> Vec<T> {
        let meta = &self.blocks[c];
        let bf = &self.cell_factors[c];
        let m_c = meta.dofs.len();
        let b_c = meta.b_cols.len();
        if m_c == 0 || nrhs == 0 {
            return Vec::new();
        }
        let mut tmp = vec![T::ZERO; m_c * nrhs];
        for col in 0..nrhs {
            let src = &rhs[col * self.n..(col + 1) * self.n];
            let dst = &mut tmp[col * m_c..(col + 1) * m_c];
            for (lr, &gr) in meta.dofs.iter().enumerate() {
                dst[lr] = src[gr];
            }
        }
        if b_c > 0 {
            let mut x_b_loc = vec![T::ZERO; b_c * nrhs];
            for col in 0..nrhs {
                let src = &x_b[col * self.n_b..(col + 1) * self.n_b];
                let dst = &mut x_b_loc[col * b_c..(col + 1) * b_c];
                for (lb, &br) in meta.b_cols.iter().enumerate() {
                    dst[lb] = src[br];
                }
            }
            let m_ib_ref = MatRef::from_column_major_slice(T::faer_slice(&bf.m_ib), m_c, b_c);
            let x_b_ref = MatRef::from_column_major_slice(T::faer_slice(&x_b_loc), b_c, nrhs);
            let tmp_mut =
                MatMut::from_column_major_slice_mut(T::faer_slice_mut(&mut tmp), m_c, nrhs);
            matmul(
                tmp_mut,
                Accum::Add,
                m_ib_ref,
                x_b_ref,
                T::to_faer(-T::ONE),
                Par::Seq,
            );
            clear_upper_vector_state();
        }
        apply_perm_and_solve_lu(&bf.lu, &bf.perm, m_c, &mut tmp, nrhs);
        tmp
    }
}

impl<T: FaerScalar> ShiftedSolver<T> for CondensedShiftedSolver<'_, T> {
    fn dim(&self) -> usize {
        self.n
    }

    fn set_shift(&mut self, sigma: T) -> Result<(), SolverError> {
        self.factored = false;
        if crate::progress::is_cancelled() {
            return Err(SolverError::Cancelled);
        }
        if self.blocks.is_empty() {
            let fb = self.fallback_fac.as_mut().ok_or(SolverError::NotFactored)?;
            let t0 = Instant::now();
            run_on_factor_pool(|| fb.set_shift(sigma))?;
            let dt = t0.elapsed().as_secs_f64();
            self.numeric_secs_last = dt;
            self.numeric_secs_total += dt;
            self.numeric_count += 1;
            self.factored = true;
            return Ok(());
        }

        let t_asm = Instant::now();
        let k = self.blocks.len();
        let mut s_values = Vec::new();
        s_values
            .try_reserve_exact(self.s_indices.len())
            .map_err(|_| SolverError::OutOfMemory)?;
        s_values.resize(self.s_indices.len(), T::ZERO);

        // 1. Fill `A_BB - sigma * B_BB` into the precomputed Schur CSR values.
        for (br, &r) in self.b_dofs.iter().enumerate() {
            let start = self.s_indptr[br];
            let end = self.s_indptr[br + 1];
            let row_cols = &self.s_indices[start..end];
            let row_vals = &mut s_values[start..end];
            let mut cursor = 0usize;
            let (a_cols, a_vals) = self.a.row(r);
            for (&col_u32, &val) in a_cols.iter().zip(a_vals) {
                let bc = self.global_to_b[col_u32 as usize];
                if bc != usize::MAX {
                    scatter_row_entry(row_cols, row_vals, &mut cursor, bc as u32, val);
                }
            }
            match self.b {
                Some(bm) => {
                    cursor = 0;
                    let (b_cols_row, b_vals) = bm.row(r);
                    for (&col_u32, &val) in b_cols_row.iter().zip(b_vals) {
                        let bc = self.global_to_b[col_u32 as usize];
                        if bc != usize::MAX {
                            scatter_row_entry(
                                row_cols,
                                row_vals,
                                &mut cursor,
                                bc as u32,
                                -(sigma * val),
                            );
                        }
                    }
                }
                None => {
                    if sigma != T::ZERO {
                        scatter_row_entry(row_cols, row_vals, &mut cursor, br as u32, -sigma);
                    }
                }
            }
        }

        // 2. Factor cell-interior blocks and accumulate `Delta_c` in fixed batches and strict
        // cell order `0..k` (bounded temporary memory + 0-ULP thread-count invariance).
        let t_num = Instant::now();
        type CellFactorResult<S> = Result<(BlockFactor<S>, Vec<S>), SolverError>;
        let mut new_cell_factors = Vec::with_capacity(k);
        let parallel = k > 1 && crate::par::factor_threads() > 1;
        let mut batch_start = 0usize;
        while batch_start < k {
            if crate::progress::is_cancelled() {
                return Err(SolverError::Cancelled);
            }
            let batch_end = (batch_start + CONDENSE_BATCH_CELLS).min(k);
            let batch_len = batch_end - batch_start;
            let batch_res: Vec<CellFactorResult<T>> =
                par_map_in_order(batch_len, parallel, |local_idx| {
                    self.factor_cell(batch_start + local_idx, sigma)
                });
            for (local_idx, item) in batch_res.into_iter().enumerate() {
                let (bf, delta_c) = item?;
                let meta = &self.blocks[batch_start + local_idx];
                let b_c = meta.b_cols.len();
                if b_c > 0 {
                    for (li, &bi) in meta.b_cols.iter().enumerate() {
                        let start = self.s_indptr[bi];
                        let end = self.s_indptr[bi + 1];
                        let row_cols = &self.s_indices[start..end];
                        let row_vals = &mut s_values[start..end];
                        let mut p = 0usize;
                        for (lj, &bj) in meta.b_cols.iter().enumerate() {
                            let bju = bj as u32;
                            while row_cols[p] < bju {
                                p += 1;
                            }
                            debug_assert_eq!(row_cols[p], bju);
                            row_vals[p] += delta_c[lj * b_c + li];
                            p += 1;
                        }
                    }
                }
                new_cell_factors.push(bf);
            }
            batch_start = batch_end;
        }
        let cell_secs = t_num.elapsed().as_secs_f64();

        // 3. Factor the sparse Schur complement `S` with `SingularRecovery::Disabled`.
        let mut sparse_secs = 0.0_f64;
        if self.n_b > 0 {
            let s_csr = Csr::try_new(
                self.n_b,
                self.n_b,
                self.s_indptr.clone(),
                self.s_indices.clone(),
                s_values,
            )
            .map_err(|_| SolverError::InvalidArgument("invalid Schur complement CSR"))?;
            let t_sf = Instant::now();
            if let Some(sf) = self.s_fac.as_mut() {
                sf.replace_matrices(&s_csr, None)?;
                run_on_factor_pool(|| sf.set_shift(T::ZERO))?;
            } else {
                let mut sf = ShiftedFactorization::new(&s_csr, None, self.definiteness)?;
                sf.ordering = condense_fill_ordering();
                sf.recovery = SingularRecovery::Disabled;
                sf.set_shift_invert_pencil(self.b.is_some());
                let res = run_on_factor_pool(|| sf.set_shift(T::ZERO));
                self.s_fac = Some(sf);
                res?;
            }
            sparse_secs = t_sf.elapsed().as_secs_f64();
        }

        self.cell_factors = new_cell_factors;
        self.factored = true;
        self.numeric_secs_last = cell_secs + sparse_secs;
        self.numeric_secs_total += self.numeric_secs_last;
        self.numeric_count += 1;
        self.assemble_secs_last =
            (t_asm.elapsed().as_secs_f64() - cell_secs - sparse_secs).max(0.0);
        Ok(())
    }

    fn solve_block_in_place(&self, rhs: &mut [T], nrhs: usize) -> Result<(), SolverError> {
        if !self.factored {
            return Err(SolverError::NotFactored);
        }
        if self.blocks.is_empty() {
            return self
                .fallback_fac
                .as_ref()
                .ok_or(SolverError::NotFactored)?
                .solve_block_in_place(rhs, nrhs);
        }
        let expected = self
            .n
            .checked_mul(nrhs)
            .ok_or(SolverError::InvalidArgument(
                "rhs block size overflows usize",
            ))?;
        if rhs.len() < expected {
            return Err(SolverError::InvalidArgument(
                "rhs slice shorter than dim * nrhs",
            ));
        }
        self.solves.fetch_add(nrhs, Ordering::Relaxed);
        if self.n == 0 || nrhs == 0 {
            return Ok(());
        }

        // 1. Gather `rhs_b` (`n_b x nrhs`, column-major).
        let mut rhs_b = vec![T::ZERO; self.n_b * nrhs];
        for col in 0..nrhs {
            let src = &rhs[col * self.n..(col + 1) * self.n];
            let dst = &mut rhs_b[col * self.n_b..(col + 1) * self.n_b];
            for (br, &gr) in self.b_dofs.iter().enumerate() {
                dst[br] = src[gr];
            }
        }

        // 2. Forward elimination: `rhs_b -= sum_c M_{bi,c} M_{ii,c}^{-1} rhs_{i,c}`.
        // Uses `chunk_map` only outside an active Rayon pool (so `ParShiftInvert`'s column-parallel
        // loop avoids nested oversubscription) and always accumulates in cell order `0..k`.
        let k = self.blocks.len();
        let use_par = rayon::current_thread_index().is_none()
            && k > 32
            && crate::par::threads() > 1
            && !crate::linalg::direct::deterministic_factor_env();
        if use_par {
            let mut batch_start = 0usize;
            while batch_start < k {
                let batch_end = (batch_start + SOLVE_BATCH_CELLS).min(k);
                let contribs =
                    crate::linalg::par::chunk_map(batch_end - batch_start, true, |loc| {
                        self.forward_cell(batch_start + loc, rhs, nrhs)
                    });
                for (loc, contrib) in contribs.into_iter().enumerate() {
                    let meta = &self.blocks[batch_start + loc];
                    let b_c = meta.b_cols.len();
                    if b_c == 0 {
                        continue;
                    }
                    for col in 0..nrhs {
                        let dst = &mut rhs_b[col * self.n_b..(col + 1) * self.n_b];
                        let src = &contrib[col * b_c..(col + 1) * b_c];
                        for (lb, &br) in meta.b_cols.iter().enumerate() {
                            dst[br] += src[lb];
                        }
                    }
                }
                batch_start = batch_end;
            }
        } else {
            for c in 0..k {
                let contrib = self.forward_cell(c, rhs, nrhs);
                let meta = &self.blocks[c];
                let b_c = meta.b_cols.len();
                if b_c == 0 {
                    continue;
                }
                for col in 0..nrhs {
                    let dst = &mut rhs_b[col * self.n_b..(col + 1) * self.n_b];
                    let src = &contrib[col * b_c..(col + 1) * b_c];
                    for (lb, &br) in meta.b_cols.iter().enumerate() {
                        dst[br] += src[lb];
                    }
                }
            }
        }

        // 3. Interface solve: `S x_b = rhs_b`.
        if self.n_b > 0 {
            let sf = self.s_fac.as_ref().ok_or(SolverError::NotFactored)?;
            sf.solve_block_in_place(&mut rhs_b, nrhs)?;
        }

        // 4. Back-substitute interior cells using solved `x_b` (read-only) and original `rhs_i`.
        if use_par {
            let mut batch_start = 0usize;
            while batch_start < k {
                let batch_end = (batch_start + SOLVE_BATCH_CELLS).min(k);
                let xs = crate::linalg::par::chunk_map(batch_end - batch_start, true, |loc| {
                    self.backward_cell(batch_start + loc, rhs, &rhs_b, nrhs)
                });
                for (loc, x_ic) in xs.into_iter().enumerate() {
                    let meta = &self.blocks[batch_start + loc];
                    let m_c = meta.dofs.len();
                    for col in 0..nrhs {
                        let dst = &mut rhs[col * self.n..(col + 1) * self.n];
                        let src = &x_ic[col * m_c..(col + 1) * m_c];
                        for (lr, &gr) in meta.dofs.iter().enumerate() {
                            dst[gr] = src[lr];
                        }
                    }
                }
                batch_start = batch_end;
            }
        } else {
            for c in 0..k {
                let x_ic = self.backward_cell(c, rhs, &rhs_b, nrhs);
                let meta = &self.blocks[c];
                let m_c = meta.dofs.len();
                for col in 0..nrhs {
                    let dst = &mut rhs[col * self.n..(col + 1) * self.n];
                    let src = &x_ic[col * m_c..(col + 1) * m_c];
                    for (lr, &gr) in meta.dofs.iter().enumerate() {
                        dst[gr] = src[lr];
                    }
                }
            }
        }

        // 5. Write solved interface `x_b` back into `rhs`.
        for col in 0..nrhs {
            let dst = &mut rhs[col * self.n..(col + 1) * self.n];
            let src = &rhs_b[col * self.n_b..(col + 1) * self.n_b];
            for (br, &gr) in self.b_dofs.iter().enumerate() {
                dst[gr] = src[br];
            }
        }

        Ok(())
    }

    fn stats(&self) -> FactorStats {
        if self.blocks.is_empty() {
            return self.fallback_fac.as_ref().map_or(
                FactorStats {
                    analyse_secs: self.analyse_secs,
                    symbolic_count: 0,
                    numeric_secs_total: self.numeric_secs_total,
                    numeric_secs_last: self.numeric_secs_last,
                    numeric_count: self.numeric_count,
                    assemble_secs_last: self.assemble_secs_last,
                    used: Used::None,
                    backend: FactorBackend::None,
                    cholesky_fallbacks: 0,
                    solves: self.solves.load(Ordering::Relaxed),
                    factor_nnz: 0,
                    solve_secs_total: 0.0,
                },
                |f| f.stats(),
            );
        }
        let sf_stats = self.s_fac.as_ref().map(|f| f.stats());
        FactorStats {
            analyse_secs: self.analyse_secs + sf_stats.map_or(0.0, |s| s.analyse_secs),
            symbolic_count: sf_stats.map_or(0, |s| s.symbolic_count),
            numeric_secs_total: self.numeric_secs_total,
            numeric_secs_last: self.numeric_secs_last,
            numeric_count: self.numeric_count,
            assemble_secs_last: self.assemble_secs_last,
            used: sf_stats.map_or(Used::None, |s| s.used),
            backend: sf_stats.map_or(FactorBackend::None, |s| s.backend),
            cholesky_fallbacks: sf_stats.map_or(0, |s| s.cholesky_fallbacks),
            solves: self.solves.load(Ordering::Relaxed),
            factor_nnz: sf_stats.map_or(0, |s| s.factor_nnz),
            solve_secs_total: sf_stats.map_or(0.0, |s| s.solve_secs_total),
        }
    }

    fn last_oom_detail(&self) -> Option<(usize, usize, usize)> {
        if self.blocks.is_empty() {
            self.fallback_fac.as_ref().and_then(|f| f.last_oom_detail())
        } else {
            self.s_fac.as_ref().and_then(|f| f.last_oom_detail())
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hp::HpSpace;
    use crate::mesh::cells::{CellMesh, CellType};
    use crate::mesh::mixed::MixedDiscretisation;

    fn two_quad_mesh() -> MixedDiscretisation {
        let mut cm = CellMesh::<2>::new();
        cm.points = vec![
            [0.0, 0.0],
            [1.0, 0.0],
            [2.0, 0.0],
            [0.0, 1.0],
            [1.0, 1.0],
            [2.0, 1.0],
        ];
        cm.push_cell(CellType::Quad, &[0, 1, 4, 3], 1);
        cm.push_cell(CellType::Quad, &[1, 2, 5, 4], 1);
        cm.push_facet(&[0, 1], 1);
        cm.push_facet(&[1, 2], 1);
        cm.push_facet(&[2, 5], 2);
        cm.push_facet(&[5, 4], 3);
        cm.push_facet(&[4, 3], 3);
        cm.push_facet(&[3, 0], 4);
        cm.push_facet(&[1, 4], 5);
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        md.validate_conforming().unwrap();
        md
    }

    #[test]
    fn collect_blocks_from_free_and_reduction_filters_periodic_and_fixed() {
        let md = two_quad_mesh();
        let dm = HpDofMap::uniform(&md, HpSpace::H1, 3);
        assert_eq!(dm.cell_interior_offsets[1] - dm.cell_interior_offsets[0], 4);
        assert_eq!(dm.cell_interior_offsets[2] - dm.cell_interior_offsets[1], 4);

        let n_comp = 2usize;
        let n_tot = n_comp * dm.n_dofs;
        let fixed_dof = n_comp * dm.cell_interior_offsets[0];
        let free: Vec<usize> = (0..n_tot).filter(|&g| g != fixed_dof).collect();
        let blocks = collect_cell_interior_blocks_from_free(&dm, n_comp, &free);
        assert_eq!(blocks.len(), 2);
        assert_eq!(blocks[0].len(), 4 * n_comp - 1);
        assert_eq!(blocks[1].len(), 4 * n_comp);

        let src_dof = n_comp * dm.cell_interior_offsets[0] + 1;
        let dst_dof = n_comp * dm.cell_interior_offsets[1] + 1;
        let phase_dof = n_comp * dm.cell_interior_offsets[1] + 2;
        let red = Reduction::build(
            n_tot,
            &[
                (dst_dof, src_dof, C64::ONE),
                (phase_dof, src_dof, C64::new(0.0, 1.0)),
            ],
            &[fixed_dof],
        );
        let red_blocks = collect_cell_interior_blocks_from_reduction(&dm, n_comp, &red);
        assert_eq!(red_blocks.len(), 2);
        assert_eq!(red_blocks[0].len(), 4 * n_comp - 1);
        // dst_dof is mapped to src_dof (not root) and phase_dof has ratio != 1, so both excluded.
        assert_eq!(red_blocks[1].len(), 4 * n_comp - 2);
    }

    #[test]
    fn condensed_solver_matches_direct_for_real_spd_and_complex_unsymmetric() {
        // Two interior blocks [0, 1] and [2, 3], interface [4, 5, 6].
        let n = 7usize;
        let mut ta = Vec::new();
        let mut tb = Vec::new();
        for i in 0..n {
            ta.push((i, i, 6.0 + 0.5 * i as f64));
            tb.push((i, i, 1.5 + 0.1 * i as f64));
        }
        let pairs_a = [
            (0usize, 1usize, -0.7),
            (2, 3, -0.6),
            (0, 4, -0.5),
            (1, 5, -0.4),
            (2, 5, -0.3),
            (3, 6, -0.8),
            (4, 5, -0.2),
            (5, 6, -0.25),
        ];
        for &(r, c, v) in &pairs_a {
            ta.push((r, c, v));
            ta.push((c, r, v));
            tb.push((r, c, 0.05 * v));
            tb.push((c, r, 0.05 * v));
        }
        let a = Csr::from_triplets(n, n, &ta).unwrap();
        let b = Csr::from_triplets(n, n, &tb).unwrap();

        let mut cond = CondensedShiftedSolver::new(
            &a,
            Some(&b),
            vec![vec![0, 1], vec![2, 3]],
            Definiteness::PositiveDefinite,
        )
        .unwrap();
        assert_eq!(cond.n_eliminated(), 4);
        assert_eq!(cond.n_interface(), 3);

        let mut direct =
            ShiftedFactorization::new(&a, Some(&b), Definiteness::PositiveDefinite).unwrap();
        for sigma in [0.5_f64, 1.25_f64] {
            cond.set_shift(sigma).unwrap();
            direct.set_shift(sigma).unwrap();
            let rhs0: Vec<f64> = (0..n * 2).map(|i| ((i + 1) as f64 * 0.37).sin()).collect();
            let mut x_c = rhs0.clone();
            let mut x_d = rhs0;
            cond.solve_block_in_place(&mut x_c, 2).unwrap();
            direct.solve_block_in_place(&mut x_d, 2).unwrap();
            for (xc, xd) in x_c.iter().zip(&x_d) {
                assert!((xc - xd).abs() < 1e-12, "mismatch: {xc} vs {xd}");
            }
        }
        assert_eq!(cond.stats().symbolic_count, 1);

        // Complex unsymmetric matrix with one-way (B -> I) coupling and cross-block coupling
        // causing demotion of block 1.
        let mut tac = Vec::new();
        let mut tbc = Vec::new();
        for i in 0..n {
            tac.push((i, i, C64::new(5.0 + i as f64 * 0.3, 0.4 - 0.1 * i as f64)));
            tbc.push((i, i, C64::new(1.0 + 0.05 * i as f64, 0.02)));
        }
        // One-way B -> I coupling (row 4 -> col 0)
        tac.push((4, 0, C64::new(-0.9, 0.3)));
        // One-way I -> B coupling (row 1 -> col 5)
        tbc.push((1, 5, C64::new(0.2, -0.4)));
        // Cross-block coupling (row 0 -> col 2) forces demotion of block [2, 3]
        tac.push((0, 2, C64::new(-0.2, 0.1)));
        let ac = Csr::from_triplets(n, n, &tac).unwrap();
        let bc = Csr::from_triplets(n, n, &tbc).unwrap();
        let mut cond_c = CondensedShiftedSolver::new(
            &ac,
            Some(&bc),
            vec![vec![0, 1], vec![2, 3]],
            Definiteness::General,
        )
        .unwrap();
        assert_eq!(cond_c.n_eliminated(), 2);
        assert_eq!(cond_c.n_interface(), 5);
        let sigma_c = C64::new(0.8, -0.35);
        cond_c.set_shift(sigma_c).unwrap();
        let mut direct_c =
            ShiftedFactorization::new(&ac, Some(&bc), Definiteness::General).unwrap();
        direct_c.set_shift(sigma_c).unwrap();
        let rhs_c0: Vec<C64> = (0..n * 3)
            .map(|i| C64::new((i as f64 * 0.7).cos(), (i as f64 * 0.3).sin()))
            .collect();
        let mut xc = rhs_c0.clone();
        let mut xd = rhs_c0;
        cond_c.solve_block_in_place(&mut xc, 3).unwrap();
        direct_c.solve_block_in_place(&mut xd, 3).unwrap();
        for (p, q) in xc.iter().zip(&xd) {
            assert!((p - q).norm() < 1e-12, "complex mismatch: {p} vs {q}");
        }
    }

    #[test]
    fn condensed_solver_handles_pure_interior_and_overlapping_and_identity_b() {
        let n = 4usize;
        let mut ta = Vec::new();
        for i in 0..n {
            ta.push((i, i, 4.0 + i as f64));
        }
        ta.push((0, 1, -0.5));
        ta.push((1, 0, -0.5));
        ta.push((2, 3, -0.4));
        ta.push((3, 2, -0.4));
        let a = Csr::from_triplets(n, n, &ta).unwrap();

        // Overlapping block [1, 2] gets demoted; [0, 1] and [2, 3] remain with n_b == 0.
        let mut cond = CondensedShiftedSolver::new(
            &a,
            None,
            vec![vec![0, 1], vec![1, 2], vec![2, 3]],
            Definiteness::General,
        )
        .unwrap();
        assert_eq!(cond.n_eliminated(), 4);
        assert_eq!(cond.n_interface(), 0);
        cond.set_shift(1.0).unwrap();
        let rhs0 = vec![1.0, 2.0, -1.0, 3.0];
        let mut x = rhs0.clone();
        cond.solve_block_in_place(&mut x, 1).unwrap();
        let ax = a.matvec(&x);
        for i in 0..n {
            assert!(((ax[i] - x[i]) - rhs0[i]).abs() < 1e-12);
        }

        // Singular shift on interior block returns SolverError::Singular.
        let mut singular_block =
            CondensedShiftedSolver::new(&a, None, vec![vec![0]], Definiteness::General).unwrap();
        assert_eq!(singular_block.set_shift(4.0), Err(SolverError::Singular));
        assert_eq!(
            singular_block.solve_block_in_place(&mut x, 1),
            Err(SolverError::NotFactored)
        );
    }

    #[test]
    fn condensed_solver_is_send_sync_and_falls_back_when_no_blocks() {
        fn assert_send_sync<T: Send + Sync>() {}
        assert_send_sync::<CondensedShiftedSolver<'_, f64>>();
        assert_send_sync::<CondensedShiftedSolver<'_, C64>>();

        let a = Csr::from_triplets(3, 3, &[(0, 0, 2.0), (1, 1, 3.0), (2, 2, 4.0)]).unwrap();
        let mut fb =
            CondensedShiftedSolver::new(&a, None, Vec::new(), Definiteness::PositiveDefinite)
                .unwrap();
        assert_eq!(fb.n_eliminated(), 0);
        assert_eq!(fb.n_interface(), 3);
        fb.set_shift(0.5).unwrap();
        let mut x = vec![1.5, 2.5, 3.5];
        fb.solve_block_in_place(&mut x, 1).unwrap();
        assert!((x[0] - 1.0).abs() < 1e-12);
        assert!((x[1] - 1.0).abs() < 1e-12);
        assert!((x[2] - 1.0).abs() < 1e-12);
    }
}
