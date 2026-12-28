// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Hierarchical `p`-multigrid preconditioner over smoothed-aggregation elastic AMG for 3D
//! arbitrary-order `H¹` linear elasticity (`K + neg_sigma * M`, `neg_sigma >= 0`).
//!
//! Level 0 borrows the fine free-DOF matrices `k_free` and optional `m_free` directly (zero
//! matrix copy). Intermediate hierarchical `p`-levels (`p = 2`, and `p = 3` when `max_p >= 6`)
//! use exact canonical injection/restriction (`R = P^T`) and symmetric 1st-kind Chebyshev
//! block-Jacobi smoothing (`1x1`, `2x2`, or `3x3` Cholesky-inverted nodal blocks). The coarsest
//! `p = 1` vertex subspace is expanded to `3 * n_vertices` with decoupled diagonal scaling on
//! fixed vertex DOFs and preconditioned by [`crate::linalg::amg_elastic::Amg`] with the 6
//! rigid-body near-nullspace modes.
//!
//! Every level applies the same symmetric Chebyshev polynomial on both sides of its symmetric
//! coarse correction, preserving exact symmetry `<x, M^{-1} y> == <M^{-1} x, y>` and strict
//! ADR-11 0-ULP determinism across `NYX_THREADS`.

use crate::hp::dofmap::HpDofMap;
use crate::hp::HpSpace;
use crate::linalg::amg_elastic::{Amg, AmgOptions, PcgResult};
use crate::linalg::csr::RCsr as Csr;
use crate::linalg::linop::{LinearOperator, Preconditioner};
use crate::linalg::vecops;
use crate::mesh::mixed::MixedDiscretisation;
use std::time::Instant;

const PAR_MIN_LEN: usize = 4096;
const PAR_CHUNK: usize = vecops::CHUNK;
const BLOCK_PAR_CHUNK: usize = 1024;
const SPECTRAL_SEED: u64 = 0x5EED_6201;
const POWER_ITERS: usize = 15;
const DEFAULT_CHEB_DEG: usize = 3;

#[inline]
fn dot_det(a: &[f64], b: &[f64]) -> f64 {
    vecops::dotc(a, b)
}

#[inline]
fn vec_sub_into(a: &[f64], b: &[f64], out: &mut [f64]) {
    let n = out.len();
    debug_assert_eq!(a.len(), n);
    debug_assert_eq!(b.len(), n);
    let par = n >= PAR_MIN_LEN && crate::par::threads() > 1;
    crate::linalg::par::for_chunks_mut(out, PAR_CHUNK, par, |ci, oc| {
        let off = ci * PAR_CHUNK;
        for (j, oj) in oc.iter_mut().enumerate() {
            *oj = a[off + j] - b[off + j];
        }
    });
}

#[inline]
fn vec_add_assign(x: &mut [f64], y: &[f64]) {
    let n = x.len();
    debug_assert_eq!(y.len(), n);
    let par = n >= PAR_MIN_LEN && crate::par::threads() > 1;
    crate::linalg::par::for_chunks_mut(x, PAR_CHUNK, par, |ci, xc| {
        let off = ci * PAR_CHUNK;
        for (j, xj) in xc.iter_mut().enumerate() {
            *xj += y[off + j];
        }
    });
}

/// Linear operator `A = K + neg_sigma * M` (`neg_sigma >= 0`), borrowing `K` and optional `M`
/// without copying either matrix.
pub struct ShiftedElasticOp<'a> {
    pub k: &'a Csr,
    pub m: Option<&'a Csr>,
    pub neg_sigma: f64,
}

impl<'a> ShiftedElasticOp<'a> {
    /// Applies `y = (K + neg_sigma * M) * x`, reusing `mx_buf` when `neg_sigma > 0.0` and `M` is present.
    pub fn apply_with_scratch(&self, x: &[f64], y: &mut [f64], mx_buf: &mut [f64]) {
        assert_eq!(x.len(), self.k.ncols());
        assert_eq!(y.len(), self.k.nrows());
        self.k.spmv(x, y);
        if self.neg_sigma > 0.0 {
            if let Some(m) = self.m {
                assert_eq!(mx_buf.len(), y.len());
                m.spmv(x, mx_buf);
                let s = self.neg_sigma;
                let par = y.len() >= PAR_MIN_LEN && crate::par::threads() > 1;
                crate::linalg::par::for_chunks_mut(y, PAR_CHUNK, par, |ci, yc| {
                    let off = ci * PAR_CHUNK;
                    for (j, yj) in yc.iter_mut().enumerate() {
                        *yj += s * mx_buf[off + j];
                    }
                });
            }
        }
    }
}

impl LinearOperator<f64> for ShiftedElasticOp<'_> {
    fn dim(&self) -> usize {
        self.k.nrows()
    }

    fn apply(&self, x: &[f64], y: &mut [f64]) {
        if self.neg_sigma > 0.0 && self.m.is_some() {
            let mut mx_buf = vec![0.0; self.k.nrows()];
            self.apply_with_scratch(x, y, &mut mx_buf);
        } else {
            self.k.spmv(x, y);
        }
    }

    fn frobenius_norm(&self) -> Option<f64> {
        if self.neg_sigma <= 0.0 {
            return Some(self.k.frobenius());
        }
        Some(match self.m {
            Some(m) => self.k.frobenius() + self.neg_sigma * m.frobenius(),
            None => self.k.frobenius(),
        })
    }
}

#[inline]
fn diag_fallback_inv(m: &[f64; 9], bs: usize, inv: &mut [f64; 9]) {
    *inv = [0.0; 9];
    for r in 0..bs {
        let d = m[r * 3 + r];
        inv[r * 3 + r] = if d.abs() > 1e-300 && d.is_finite() {
            1.0 / d.abs()
        } else {
            1.0
        };
    }
}

/// Symmetrised SPD Cholesky inverse of a `1x1`, `2x2`, or `3x3` nodal block stored in the
/// upper-left corner of row-major `[f64; 9]` (stride 3). Falls back to positive scalar diagonal
/// reciprocals if the block is numerically rank-deficient or indefinite.
fn invert_spd_block(m: &[f64; 9], bs: usize) -> [f64; 9] {
    let mut inv = [0.0_f64; 9];
    match bs {
        1 => {
            diag_fallback_inv(m, 1, &mut inv);
        }
        2 => {
            let a = m[0];
            let c = m[4];
            let b = 0.5 * (m[1] + m[3]);
            let det = a * c - b * b;
            if a > 0.0 && c > 0.0 && a.is_finite() && c.is_finite() && det > 1e-13 * a * c {
                let idet = 1.0 / det;
                inv[0] = c * idet;
                inv[1] = -b * idet;
                inv[3] = -b * idet;
                inv[4] = a * idet;
            } else {
                diag_fallback_inv(m, 2, &mut inv);
            }
        }
        3 => {
            let a00 = m[0];
            let a10 = 0.5 * (m[3] + m[1]);
            let a11 = m[4];
            let a20 = 0.5 * (m[6] + m[2]);
            let a21 = 0.5 * (m[7] + m[5]);
            let a22 = m[8];
            let scale = a00.abs().max(a11.abs()).max(a22.abs());
            let thresh = 1e-13 * scale;
            if scale > 0.0 && scale.is_finite() && a00 > thresh {
                let l00 = a00.sqrt();
                let l10 = a10 / l00;
                let d11 = a11 - l10 * l10;
                if d11 > thresh {
                    let l11 = d11.sqrt();
                    let l20 = a20 / l00;
                    let l21 = (a21 - l20 * l10) / l11;
                    let d22 = a22 - l20 * l20 - l21 * l21;
                    if d22 > thresh {
                        let l22 = d22.sqrt();
                        // Invert lower-triangular L, then form L^{-T} L^{-1} (explicitly symmetric).
                        let w00 = 1.0 / l00;
                        let w11 = 1.0 / l11;
                        let w22 = 1.0 / l22;
                        let w10 = -l10 * w00 * w11;
                        let w20 = -(l20 * w00 + l21 * w10) * w22;
                        let w21 = -l21 * w11 * w22;
                        let i00 = w00 * w00 + w10 * w10 + w20 * w20;
                        let i10 = w10 * w11 + w20 * w21;
                        let i11 = w11 * w11 + w21 * w21;
                        let i20 = w20 * w22;
                        let i21 = w21 * w22;
                        let i22 = w22 * w22;
                        inv[0] = i00;
                        inv[1] = i10;
                        inv[2] = i20;
                        inv[3] = i10;
                        inv[4] = i11;
                        inv[5] = i21;
                        inv[6] = i20;
                        inv[7] = i21;
                        inv[8] = i22;
                        return inv;
                    }
                }
            }
            diag_fallback_inv(m, 3, &mut inv);
        }
        _ => unreachable!("nodal block size must be 1, 2, or 3"),
    }
    inv
}

fn cheb_deg_from_env() -> usize {
    std::env::var("NYX_PMG_CHEB")
        .ok()
        .and_then(|v| v.parse::<usize>().ok())
        .filter(|&d| d >= 1)
        .unwrap_or(DEFAULT_CHEB_DEG)
}

/// Symmetric 1st-kind Chebyshev polynomial smoother preconditioned by per-node `1x1`/`2x2`/`3x3`
/// Cholesky-inverted diagonal blocks (`D_blk^{-1}`).
pub struct BlockChebyshevSmoother {
    n: usize,
    block_starts: Vec<usize>,
    block_sizes: Vec<u8>,
    inv_blocks: Vec<[f64; 9]>,
    a_lo: f64,
    b_hi: f64,
    deg: usize,
}

impl BlockChebyshevSmoother {
    /// Builds a block-Jacobi Chebyshev smoother for `A = k + neg_sigma * m` on free DOFs whose
    /// strictly ascending global vector IDs are given in `global_free` (`3 * d + comp`).
    pub fn from_shifted_csr(
        k: &Csr,
        m: Option<&Csr>,
        neg_sigma: f64,
        global_free: &[usize],
    ) -> Self {
        let n = global_free.len();
        assert_eq!(k.nrows(), n);
        assert_eq!(k.ncols(), n);
        if let Some(mm) = m {
            assert_eq!(mm.nrows(), n);
            assert_eq!(mm.ncols(), n);
        }
        let deg = cheb_deg_from_env();
        if n == 0 {
            return Self {
                n: 0,
                block_starts: Vec::new(),
                block_sizes: Vec::new(),
                inv_blocks: Vec::new(),
                a_lo: 0.08,
                b_hi: 1.12,
                deg,
            };
        }

        let mut block_starts = Vec::with_capacity(n.div_ceil(3));
        let mut block_sizes = Vec::with_capacity(n.div_ceil(3));
        let mut i = 0usize;
        while i < n {
            let node = global_free[i] / 3;
            let mut j = i + 1;
            while j < n && j - i < 3 && global_free[j] / 3 == node {
                debug_assert!(global_free[j] > global_free[j - 1]);
                j += 1;
            }
            block_starts.push(i);
            block_sizes.push((j - i) as u8);
            i = j;
        }

        let nblk = block_starts.len();
        let par = n >= PAR_MIN_LEN && crate::par::threads() > 1;
        let use_m = neg_sigma > 0.0 && m.is_some();
        let inv_blocks: Vec<[f64; 9]> = crate::linalg::par::chunk_map(nblk, par, |b| {
            let s = block_starts[b];
            let bs = block_sizes[b] as usize;
            let mut blk = [0.0_f64; 9];
            for r_loc in 0..bs {
                let row = s + r_loc;
                let (cols, vals) = k.row(row);
                for (&col_u32, &val) in cols.iter().zip(vals) {
                    let col = col_u32 as usize;
                    if col >= s && col < s + bs {
                        blk[r_loc * 3 + (col - s)] += val;
                    }
                }
            }
            if use_m {
                let mm = m.unwrap();
                for r_loc in 0..bs {
                    let row = s + r_loc;
                    let (cols, vals) = mm.row(row);
                    for (&col_u32, &val) in cols.iter().zip(vals) {
                        let col = col_u32 as usize;
                        if col >= s && col < s + bs {
                            blk[r_loc * 3 + (col - s)] += neg_sigma * val;
                        }
                    }
                }
            }
            invert_spd_block(&blk, bs)
        });

        let mut smoother = Self {
            n,
            block_starts,
            block_sizes,
            inv_blocks,
            a_lo: 0.08,
            b_hi: 1.12,
            deg,
        };

        let op = ShiftedElasticOp { k, m, neg_sigma };
        let mut mx_buf = if use_m { vec![0.0; n] } else { Vec::new() };
        let rho = smoother.estimate_lambda_max(&mut |x, y| {
            op.apply_with_scratch(x, y, &mut mx_buf);
        });
        let lambda_max = if rho > 0.0 && rho.is_finite() {
            rho
        } else {
            1.0
        };
        smoother.a_lo = 0.08 * lambda_max;
        smoother.b_hi = 1.12 * lambda_max;
        smoother
    }

    fn estimate_lambda_max(&self, spmv: &mut dyn FnMut(&[f64], &mut [f64])) -> f64 {
        let n = self.n;
        let mut state = SPECTRAL_SEED;
        let mut v: Vec<f64> = (0..n)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                if (state >> 63) == 0 {
                    1.0
                } else {
                    -1.0
                }
            })
            .collect();
        let mut av = vec![0.0; n];
        let mut w = vec![0.0; n];
        let mut rho = 1.0_f64;
        let par = n >= PAR_MIN_LEN && crate::par::threads() > 1;
        for _ in 0..POWER_ITERS {
            spmv(&v, &mut av);
            self.apply_block_inv(&av, &mut w);
            let vn = dot_det(&v, &v).sqrt().max(1e-300);
            let wn = dot_det(&w, &w).sqrt().max(1e-300);
            rho = wn / vn;
            let inv_wn = 1.0 / wn;
            crate::linalg::par::for_chunks_mut(&mut v, PAR_CHUNK, par, |ci, vc| {
                let off = ci * PAR_CHUNK;
                for (j, vj) in vc.iter_mut().enumerate() {
                    *vj = w[off + j] * inv_wn;
                }
            });
        }
        rho
    }

    /// Applies `y = D_blk^{-1} x` deterministically across fixed block chunks.
    pub fn apply_block_inv(&self, x: &[f64], y: &mut [f64]) {
        assert_eq!(x.len(), self.n);
        assert_eq!(y.len(), self.n);
        let nblk = self.block_starts.len();
        if nblk == 0 {
            return;
        }
        let nchunks = nblk.div_ceil(BLOCK_PAR_CHUNK);
        let par = self.n >= PAR_MIN_LEN && nchunks > 1 && crate::par::threads() > 1;
        if !par {
            for b in 0..nblk {
                let s = self.block_starts[b];
                let bs = self.block_sizes[b] as usize;
                let inv = &self.inv_blocks[b];
                for r in 0..bs {
                    let mut sum = 0.0;
                    for c in 0..bs {
                        sum += inv[r * 3 + c] * x[s + c];
                    }
                    y[s + r] = sum;
                }
            }
            return;
        }

        let mut rest = y;
        let mut tasks: Vec<(usize, usize, usize, &mut [f64])> = Vec::with_capacity(nchunks);
        for ci in 0..nchunks {
            let b0 = ci * BLOCK_PAR_CHUNK;
            let b1 = (b0 + BLOCK_PAR_CHUNK).min(nblk);
            let s0 = self.block_starts[b0];
            let s1 = if b1 < nblk {
                self.block_starts[b1]
            } else {
                self.n
            };
            let (head, tail) = rest.split_at_mut(s1 - s0);
            rest = tail;
            tasks.push((b0, b1, s0, head));
        }
        let starts = &self.block_starts;
        let sizes = &self.block_sizes;
        let invs = &self.inv_blocks;
        crate::par::for_each_mut(&mut tasks[..], true, |task| {
            let (b0, b1, s0, ref mut yc) = *task;
            for b in b0..b1 {
                let s = starts[b];
                let bs = sizes[b] as usize;
                let inv = &invs[b];
                let local = s - s0;
                for r in 0..bs {
                    let mut sum = 0.0;
                    for c in 0..bs {
                        sum += inv[r * 3 + c] * x[s + c];
                    }
                    yc[local + r] = sum;
                }
            }
        });
    }

    /// Returns the Chebyshev spectral interval `[a_lo, b_hi]` and polynomial degree.
    pub fn spectral_bounds(&self) -> (f64, f64, usize) {
        (self.a_lo, self.b_hi, self.deg)
    }

    /// Applies `deg` steps of the symmetric 1st-kind Chebyshev polynomial starting from `x = 0`.
    pub fn smooth_zero(&self, spmv: &dyn Fn(&[f64], &mut [f64]), b: &[f64], x: &mut [f64]) {
        x.fill(0.0);
        let mut f = |u: &[f64], v: &mut [f64]| spmv(u, v);
        let mut scratch = SmoothScratch::default();
        self.smooth_impl(&mut f, b, x, true, &mut scratch);
    }

    /// Applies `deg` steps of the symmetric 1st-kind Chebyshev polynomial updating `x <- x + S(b - A x)`.
    pub fn smooth_update(&self, spmv: &dyn Fn(&[f64], &mut [f64]), b: &[f64], x: &mut [f64]) {
        let mut f = |u: &[f64], v: &mut [f64]| spmv(u, v);
        let mut scratch = SmoothScratch::default();
        self.smooth_impl(&mut f, b, x, false, &mut scratch);
    }

    fn smooth_zero_with_scratch(
        &self,
        spmv: &mut dyn FnMut(&[f64], &mut [f64]),
        b: &[f64],
        x: &mut [f64],
        scratch: &mut SmoothScratch,
    ) {
        x.fill(0.0);
        self.smooth_impl(spmv, b, x, true, scratch);
    }

    fn smooth_update_with_scratch(
        &self,
        spmv: &mut dyn FnMut(&[f64], &mut [f64]),
        b: &[f64],
        x: &mut [f64],
        scratch: &mut SmoothScratch,
    ) {
        self.smooth_impl(spmv, b, x, false, scratch);
    }

    fn smooth_impl(
        &self,
        spmv: &mut dyn FnMut(&[f64], &mut [f64]),
        b: &[f64],
        x: &mut [f64],
        zero: bool,
        scratch: &mut SmoothScratch,
    ) {
        let n = self.n;
        assert_eq!(b.len(), n);
        assert_eq!(x.len(), n);
        if n == 0 || self.deg == 0 {
            return;
        }
        let theta = 0.5 * (self.b_hi + self.a_lo);
        let delta = 0.5 * (self.b_hi - self.a_lo);
        let sigma = theta / delta;
        let mut rho_old = 1.0 / sigma;
        let par = n >= PAR_MIN_LEN && crate::par::threads() > 1;

        scratch.ensure(n);
        let ax = &mut scratch.ax[..n];
        let rr = &mut scratch.rr[..n];
        let r_pre = &mut scratch.r_pre[..n];
        let d = &mut scratch.d[..n];

        if zero {
            self.apply_block_inv(b, r_pre);
        } else {
            spmv(x, ax);
            vec_sub_into(b, ax, rr);
            self.apply_block_inv(rr, r_pre);
        }
        let inv_theta = 1.0 / theta;
        crate::linalg::par::for_chunks_mut(d, PAR_CHUNK, par, |ci, dc| {
            let off = ci * PAR_CHUNK;
            for (j, dj) in dc.iter_mut().enumerate() {
                *dj = r_pre[off + j] * inv_theta;
            }
        });
        vec_add_assign(x, d);

        for _ in 1..self.deg {
            let rho_new = 1.0 / (2.0 * sigma - rho_old);
            spmv(x, ax);
            vec_sub_into(b, ax, rr);
            self.apply_block_inv(rr, r_pre);
            let c1 = rho_new * rho_old;
            let c2 = 2.0 * rho_new / delta;
            crate::linalg::par::for_chunks_mut(d, PAR_CHUNK, par, |ci, dc| {
                let off = ci * PAR_CHUNK;
                for (j, dj) in dc.iter_mut().enumerate() {
                    *dj = c1 * *dj + c2 * r_pre[off + j];
                }
            });
            vec_add_assign(x, d);
            rho_old = rho_new;
        }
    }
}

#[derive(Default)]
struct SmoothScratch {
    ax: Vec<f64>,
    rr: Vec<f64>,
    r_pre: Vec<f64>,
    d: Vec<f64>,
}

impl SmoothScratch {
    fn ensure(&mut self, n: usize) {
        if self.ax.len() < n {
            self.ax.resize(n, 0.0);
        }
        if self.rr.len() < n {
            self.rr.resize(n, 0.0);
        }
        if self.r_pre.len() < n {
            self.r_pre.resize(n, 0.0);
        }
        if self.d.len() < n {
            self.d.resize(n, 0.0);
        }
    }
}

#[derive(Default)]
struct LevelScratch {
    az: Vec<f64>,
    res: Vec<f64>,
    r_c: Vec<f64>,
    e_c: Vec<f64>,
    smooth: SmoothScratch,
}

impl LevelScratch {
    fn ensure(&mut self, n: usize, n_child: usize) {
        if self.az.len() < n {
            self.az.resize(n, 0.0);
        }
        if self.res.len() < n {
            self.res.resize(n, 0.0);
        }
        if self.r_c.len() < n_child {
            self.r_c.resize(n_child, 0.0);
        }
        if self.e_c.len() < n_child {
            self.e_c.resize(n_child, 0.0);
        }
        self.smooth.ensure(n);
    }
}

#[derive(Default)]
struct PmgScratch {
    mx_buf: Vec<f64>,
    fine: LevelScratch,
    inter: Vec<LevelScratch>,
    p1_rhs: Vec<f64>,
}

struct InterLevel {
    a: Csr,
    /// Indices of this level's free DOFs inside the parent level's free-DOF vector.
    restrict_idx: Vec<usize>,
    smoother: BlockChebyshevSmoother,
}

/// Hierarchical `p`-multigrid preconditioner over smoothed-aggregation elastic AMG for 3D
/// `H¹` linear elasticity (`K + neg_sigma * M`, `neg_sigma >= 0`).
///
/// Borrows Level 0 matrices (`k_free`, `m_free`) directly so no copy of the fine operator is allocated.
pub struct ElasticPMultigrid<'a> {
    op: ShiftedElasticOp<'a>,
    n_free: usize,
    /// Fine-level (`max_p >= 2`) block Chebyshev smoother; `None` when `max_p == 1`.
    fine_smoother: Option<BlockChebyshevSmoother>,
    /// Intermediate hierarchical `p`-levels ordered finest-to-coarsest (e.g. `[p=2]` or `[p=3, p=2]`).
    inter: Vec<InterLevel>,
    /// Dimension `3 * mesh.n_points()` of the expanded `p = 1` vertex AMG system.
    v3_dim: usize,
    /// Indices of free vertex DOFs inside the coarsest `p > 1` level (or Level 0 if `max_p == 1`).
    p1_free_in_last: Vec<usize>,
    /// Corresponding global vertex DOF IDs in `0..3 * n_vertices` (strictly ascending).
    p1_free_in_v3: Vec<usize>,
    /// Smoothed-aggregation elastic AMG solver on the `3 * n_vertices` vertex system.
    amg: Option<Amg>,
    scratch: std::sync::Mutex<PmgScratch>,
    setup_seconds: f64,
}

impl<'a> ElasticPMultigrid<'a> {
    /// Constructs a symmetric SPD `p`-multigrid preconditioner over elastic AMG.
    pub fn new(
        mesh: &MixedDiscretisation,
        dof_map: &HpDofMap,
        k_free: &'a Csr,
        m_free: Option<&'a Csr>,
        neg_sigma: f64,
        free: &[usize],
        fixed: &[usize],
    ) -> Result<Self, String> {
        let t0 = Instant::now();
        if mesh.dim != 3 {
            return Err(format!(
                "ElasticPMultigrid requires a 3D mesh, got dim={}",
                mesh.dim
            ));
        }
        if dof_map.space != HpSpace::H1 {
            return Err("ElasticPMultigrid requires an HpSpace::H1 dofmap".into());
        }
        if !neg_sigma.is_finite() || neg_sigma < 0.0 {
            return Err(format!(
                "ElasticPMultigrid requires finite neg_sigma >= 0.0, got {neg_sigma}"
            ));
        }
        let n_scalar = dof_map.n_dofs;
        let n_tot = n_scalar
            .checked_mul(3)
            .ok_or_else(|| "vector DOF count overflows usize".to_string())?;
        let n_free = free.len();
        if k_free.nrows() != n_free || k_free.ncols() != n_free {
            return Err(format!(
                "k_free shape ({}, {}) does not match free.len() ({n_free})",
                k_free.nrows(),
                k_free.ncols()
            ));
        }
        if let Some(m) = m_free {
            if m.nrows() != n_free || m.ncols() != n_free {
                return Err(format!(
                    "m_free shape ({}, {}) does not match free.len() ({n_free})",
                    m.nrows(),
                    m.ncols()
                ));
            }
        }
        for &g in fixed {
            if g >= n_tot {
                return Err(format!("fixed DOF {g} out of range 0..{n_tot}"));
            }
        }

        let mut global_to_free = vec![usize::MAX; n_tot];
        for (fi, &g) in free.iter().enumerate() {
            if g >= n_tot {
                return Err(format!("free DOF {g} out of range 0..{n_tot}"));
            }
            if fi > 0 && g <= free[fi - 1] {
                return Err("free DOFs must be strictly ascending and unique".into());
            }
            global_to_free[g] = fi;
        }

        let op = ShiftedElasticOp {
            k: k_free,
            m: m_free,
            neg_sigma,
        };
        let nv = mesh.n_points();
        let v3_dim = nv
            .checked_mul(3)
            .ok_or_else(|| "vertex DOF count overflows usize".to_string())?;

        if n_free == 0 || v3_dim == 0 {
            return Ok(Self {
                op,
                n_free,
                fine_smoother: None,
                inter: Vec::new(),
                v3_dim,
                p1_free_in_last: Vec::new(),
                p1_free_in_v3: Vec::new(),
                amg: None,
                scratch: std::sync::Mutex::new(PmgScratch::default()),
                setup_seconds: t0.elapsed().as_secs_f64(),
            });
        }

        let max_p = dof_map.spec.cell_orders.iter().copied().max().unwrap_or(1);
        let inter_orders: &[u8] = if max_p >= 6 {
            &[3, 2]
        } else if max_p >= 4 {
            &[2]
        } else {
            &[]
        };

        let fine_smoother = if max_p >= 2 {
            Some(BlockChebyshevSmoother::from_shifted_csr(
                k_free, m_free, neg_sigma, free,
            ))
        } else {
            None
        };

        let mut inter: Vec<InterLevel> = Vec::with_capacity(inter_orders.len());
        let mut parent_global_free: Vec<usize> = free.to_vec();

        if max_p >= 2 {
            for &tp in inter_orders {
                let sub_scalar = dof_map.h1_subspace_scalar_dofs(mesh, tp);
                let mut child_global_free = Vec::with_capacity(sub_scalar.len() * 3);
                for &d in &sub_scalar {
                    let base = 3 * d;
                    for comp in 0..3 {
                        let g = base + comp;
                        if global_to_free[g] != usize::MAX {
                            child_global_free.push(g);
                        }
                    }
                }
                if child_global_free.is_empty()
                    || child_global_free.len() == parent_global_free.len()
                {
                    continue;
                }
                let restrict_idx = sorted_subset_indices(&parent_global_free, &child_global_free);
                let a_c = if inter.is_empty() {
                    let k_c = k_free.submatrix(&restrict_idx, &restrict_idx);
                    if neg_sigma > 0.0 {
                        if let Some(m) = m_free {
                            let m_c = m.submatrix(&restrict_idx, &restrict_idx);
                            k_c.add_scaled(&m_c, neg_sigma)
                        } else {
                            k_c
                        }
                    } else {
                        k_c
                    }
                } else {
                    inter
                        .last()
                        .unwrap()
                        .a
                        .submatrix(&restrict_idx, &restrict_idx)
                };
                let smoother =
                    BlockChebyshevSmoother::from_shifted_csr(&a_c, None, 0.0, &child_global_free);
                inter.push(InterLevel {
                    a: a_c,
                    restrict_idx,
                    smoother,
                });
                parent_global_free = child_global_free;
            }
        }

        // All free vertex DOFs (`0..3*nv`) form a contiguous prefix of `parent_global_free`.
        let n_v_free = parent_global_free.partition_point(|&g| g < v3_dim);
        let p1_free_in_last: Vec<usize> = (0..n_v_free).collect();
        let p1_free_in_v3: Vec<usize> = parent_global_free[..n_v_free].to_vec();

        let amg = if p1_free_in_v3.is_empty() {
            None
        } else {
            let k1_ff = if inter.is_empty() {
                let k_v = k_free.submatrix(&p1_free_in_last, &p1_free_in_last);
                if neg_sigma > 0.0 {
                    if let Some(m) = m_free {
                        let m_v = m.submatrix(&p1_free_in_last, &p1_free_in_last);
                        k_v.add_scaled(&m_v, neg_sigma)
                    } else {
                        k_v
                    }
                } else {
                    k_v
                }
            } else {
                inter
                    .last()
                    .unwrap()
                    .a
                    .submatrix(&p1_free_in_last, &p1_free_in_last)
            };

            let diag1 = k1_ff.diagonal();
            let (mut sum_d, mut cnt_d) = (0.0_f64, 0usize);
            for &dv in &diag1 {
                if dv > 0.0 && dv.is_finite() {
                    sum_d += dv;
                    cnt_d += 1;
                }
            }
            let dscale = if cnt_d > 0 { sum_d / cnt_d as f64 } else { 1.0 };

            let mut v3_to_p1_free = vec![usize::MAX; v3_dim];
            for (fi, &gv) in p1_free_in_v3.iter().enumerate() {
                v3_to_p1_free[gv] = fi;
            }
            let mut indptr = Vec::with_capacity(v3_dim + 1);
            let cap_nnz = k1_ff.nnz() + (v3_dim - p1_free_in_v3.len());
            let mut indices = Vec::with_capacity(cap_nnz);
            let mut values = Vec::with_capacity(cap_nnz);
            indptr.push(0);
            for (gv, &fi) in v3_to_p1_free.iter().enumerate() {
                if fi == usize::MAX {
                    indices.push(gv);
                    values.push(dscale);
                } else {
                    let (cols, vals) = k1_ff.row(fi);
                    for (&c_u32, &val) in cols.iter().zip(vals) {
                        indices.push(p1_free_in_v3[c_u32 as usize]);
                        values.push(val);
                    }
                }
                indptr.push(indices.len());
            }
            let k1_full = Csr::from_raw(v3_dim, v3_dim, indptr, indices, values);

            let ns_p1 = build_rigid_body_nullspace(mesh, &v3_to_p1_free);
            let opts = AmgOptions::default();
            Some(Amg::new(&k1_full, ns_p1, 3, &opts)?)
        };

        Ok(Self {
            op,
            n_free,
            fine_smoother,
            inter,
            v3_dim,
            p1_free_in_last,
            p1_free_in_v3,
            amg,
            scratch: std::sync::Mutex::new(PmgScratch::default()),
            setup_seconds: t0.elapsed().as_secs_f64(),
        })
    }

    /// Free-DOF sizes of each `p`-multigrid level from finest to `p = 1` vertex subspace.
    pub fn sizes(&self) -> Vec<usize> {
        let mut out = Vec::with_capacity(self.inter.len() + 2);
        if self.fine_smoother.is_some() {
            out.push(self.n_free);
            for lev in &self.inter {
                out.push(lev.a.nrows());
            }
        }
        out.push(self.p1_free_in_v3.len());
        out
    }

    /// Matrix sizes across the underlying `p = 1` elastic AMG hierarchy, finest first.
    pub fn amg_sizes(&self) -> Vec<usize> {
        self.amg.as_ref().map_or_else(Vec::new, Amg::sizes)
    }

    /// Wall-clock setup time in seconds spent constructing smoothers, coarse levels, and AMG.
    pub fn setup_seconds(&self) -> f64 {
        self.setup_seconds
    }

    /// Solves `(K + neg_sigma * M) x = b` with deterministic Preconditioned Conjugate Gradients.
    pub fn solve_pcg(&self, b: &[f64], tol: f64, max_it: usize) -> Result<PcgResult, String> {
        let n = self.op.dim();
        if b.len() != n {
            return Err(format!(
                "RHS length {} does not match operator dim {n}",
                b.len()
            ));
        }
        if n == 0 {
            return Ok(PcgResult {
                x: Vec::new(),
                iterations: 0,
                relative_residual: 0.0,
            });
        }
        let b_norm = dot_det(b, b).sqrt();
        if b_norm == 0.0 {
            return Ok(PcgResult {
                x: vec![0.0; n],
                iterations: 0,
                relative_residual: 0.0,
            });
        }
        let trace = std::env::var("NYX_PMG_TRACE").is_ok();
        let par = n >= PAR_MIN_LEN && crate::par::threads() > 1;
        let mut x = vec![0.0; n];
        let mut r = b.to_vec();
        let mut z = vec![0.0; n];
        self.apply(&r, &mut z);
        let mut p = z.clone();
        let mut rz = dot_det(&r, &z);
        if !rz.is_finite() || rz <= 0.0 {
            return Err(format!(
                "ElasticPMultigrid preconditioner produced non-positive r^T z = {rz:e}"
            ));
        }
        let mut ap = vec![0.0; n];
        let mut mx_buf = if self.op.neg_sigma > 0.0 && self.op.m.is_some() {
            vec![0.0; n]
        } else {
            Vec::new()
        };
        let mut last_rel = 1.0_f64;

        for it in 0..max_it {
            crate::progress::check()?;
            self.op.apply_with_scratch(&p, &mut ap, &mut mx_buf);
            let pap = dot_det(&p, &ap);
            if !pap.is_finite() || pap <= 0.0 {
                return Err(format!(
                    "Shifted elasticity operator produced non-positive p^T A p = {pap:e} at iter {it}"
                ));
            }
            let alpha = rz / pap;
            crate::linalg::par::for_chunks_mut(&mut x, PAR_CHUNK, par, |ci, xc| {
                let off = ci * PAR_CHUNK;
                for (j, xj) in xc.iter_mut().enumerate() {
                    *xj += alpha * p[off + j];
                }
            });
            crate::linalg::par::for_chunks_mut(&mut r, PAR_CHUNK, par, |ci, rc| {
                let off = ci * PAR_CHUNK;
                for (j, rj) in rc.iter_mut().enumerate() {
                    *rj -= alpha * ap[off + j];
                }
            });
            let rel = dot_det(&r, &r).sqrt() / b_norm;
            last_rel = rel;
            if trace && it % 10 == 0 {
                eprintln!("  pmg_pcg it {it}: rel={rel:.3e}");
            }
            if rel <= tol {
                return Ok(PcgResult {
                    x,
                    iterations: it + 1,
                    relative_residual: rel,
                });
            }
            self.apply(&r, &mut z);
            let rz_new = dot_det(&r, &z);
            if !rz_new.is_finite() || rz_new <= 0.0 {
                return Err(format!(
                    "ElasticPMultigrid preconditioner produced non-positive r^T z = {rz_new:e} at iter {it}"
                ));
            }
            let beta = rz_new / rz;
            rz = rz_new;
            crate::linalg::par::for_chunks_mut(&mut p, PAR_CHUNK, par, |ci, pc| {
                let off = ci * PAR_CHUNK;
                for (j, pj) in pc.iter_mut().enumerate() {
                    *pj = z[off + j] + beta * *pj;
                }
            });
        }
        Ok(PcgResult {
            x,
            iterations: max_it,
            relative_residual: last_rel,
        })
    }

    fn apply_p1_coarse_add(&self, res: &[f64], z: &mut [f64], p1_rhs: &mut [f64]) {
        let Some(amg) = &self.amg else {
            return;
        };
        let rhs = &mut p1_rhs[..self.v3_dim];
        rhs.fill(0.0);
        for (&pi, &gv) in self.p1_free_in_last.iter().zip(&self.p1_free_in_v3) {
            rhs[gv] = res[pi];
        }
        let sol = amg.apply(rhs);
        for (&pi, &gv) in self.p1_free_in_last.iter().zip(&self.p1_free_in_v3) {
            z[pi] += sol[gv];
        }
    }

    fn vcycle_inter(
        &self,
        idx: usize,
        r: &[f64],
        z: &mut [f64],
        inter_sc: &mut [LevelScratch],
        p1_rhs: &mut [f64],
    ) {
        let lev = &self.inter[idx];
        let n = lev.a.nrows();
        let (cur_sc, rest_sc) = inter_sc
            .split_first_mut()
            .expect("intermediate level scratch missing");
        let mut spmv = |x: &[f64], y: &mut [f64]| lev.a.spmv(x, y);
        lev.smoother
            .smooth_zero_with_scratch(&mut spmv, r, z, &mut cur_sc.smooth);

        let az = &mut cur_sc.az[..n];
        spmv(z, az);
        let res = &mut cur_sc.res[..n];
        vec_sub_into(r, az, res);

        if idx + 1 < self.inter.len() {
            let child_idx = &self.inter[idx + 1].restrict_idx;
            let nc = child_idx.len();
            let r_c = &mut cur_sc.r_c[..nc];
            let e_c = &mut cur_sc.e_c[..nc];
            for (dst, &pi) in r_c.iter_mut().zip(child_idx) {
                *dst = res[pi];
            }
            self.vcycle_inter(idx + 1, r_c, e_c, rest_sc, p1_rhs);
            for (&pi, &ev) in child_idx.iter().zip(e_c.iter()) {
                z[pi] += ev;
            }
        } else {
            self.apply_p1_coarse_add(res, z, p1_rhs);
        }

        lev.smoother
            .smooth_update_with_scratch(&mut spmv, r, z, &mut cur_sc.smooth);
    }
}

impl Preconditioner<f64> for ElasticPMultigrid<'_> {
    fn apply(&self, r: &[f64], z: &mut [f64]) {
        let n = self.n_free;
        assert_eq!(r.len(), n);
        assert_eq!(z.len(), n);
        if n == 0 {
            return;
        }
        let mut sc = self.scratch.lock().unwrap_or_else(|e| e.into_inner());
        if self.amg.is_some() && sc.p1_rhs.len() < self.v3_dim {
            sc.p1_rhs.resize(self.v3_dim, 0.0);
        }
        let Some(fine_smoother) = &self.fine_smoother else {
            z.fill(0.0);
            self.apply_p1_coarse_add(r, z, &mut sc.p1_rhs);
            return;
        };

        let need_mx = self.op.neg_sigma > 0.0 && self.op.m.is_some();
        if need_mx && sc.mx_buf.len() < n {
            sc.mx_buf.resize(n, 0.0);
        }
        let fine_child = self.inter.first().map_or(0, |l| l.restrict_idx.len());
        sc.fine.ensure(n, fine_child);
        if sc.inter.len() < self.inter.len() {
            sc.inter
                .resize_with(self.inter.len(), LevelScratch::default);
        }
        for (i, lev) in self.inter.iter().enumerate() {
            let child_len = self.inter.get(i + 1).map_or(0, |c| c.restrict_idx.len());
            sc.inter[i].ensure(lev.a.nrows(), child_len);
        }

        let PmgScratch {
            mx_buf,
            fine,
            inter,
            p1_rhs,
        } = &mut *sc;
        let mx_slice = if need_mx {
            &mut mx_buf[..n]
        } else {
            &mut mx_buf[..0]
        };
        let mut fine_spmv = |x: &[f64], y: &mut [f64]| {
            self.op.apply_with_scratch(x, y, mx_slice);
        };

        fine_smoother.smooth_zero_with_scratch(&mut fine_spmv, r, z, &mut fine.smooth);

        let az = &mut fine.az[..n];
        fine_spmv(z, az);
        let res = &mut fine.res[..n];
        vec_sub_into(r, az, res);

        if let Some(first_inter) = self.inter.first() {
            let nc = first_inter.restrict_idx.len();
            let r_c = &mut fine.r_c[..nc];
            let e_c = &mut fine.e_c[..nc];
            for (dst, &pi) in r_c.iter_mut().zip(&first_inter.restrict_idx) {
                *dst = res[pi];
            }
            self.vcycle_inter(0, r_c, e_c, inter, p1_rhs);
            for (&pi, &ev) in first_inter.restrict_idx.iter().zip(e_c.iter()) {
                z[pi] += ev;
            }
        } else {
            self.apply_p1_coarse_add(res, z, p1_rhs);
        }

        fine_smoother.smooth_update_with_scratch(&mut fine_spmv, r, z, &mut fine.smooth);
    }
}

/// Linear two-pointer scan finding indices of strictly ascending `child` inside strictly ascending `parent`.
fn sorted_subset_indices(parent: &[usize], child: &[usize]) -> Vec<usize> {
    let mut out = Vec::with_capacity(child.len());
    let mut p_pos = 0usize;
    for &g in child {
        while parent[p_pos] < g {
            p_pos += 1;
        }
        debug_assert_eq!(parent[p_pos], g);
        out.push(p_pos);
        p_pos += 1;
    }
    out
}

/// Builds the 6 node-major rigid-body near-nullspace modes (`3` translations + `3` rotations
/// about the vertex centroid), zeroed on fixed vertex DOFs (`v3_to_p1_free[gv] == usize::MAX`).
fn build_rigid_body_nullspace(
    mesh: &MixedDiscretisation,
    v3_to_p1_free: &[usize],
) -> Vec<Vec<f64>> {
    let nv = mesh.n_points();
    let v3 = 3 * nv;
    let inv_nv = if nv > 0 { 1.0 / nv as f64 } else { 0.0 };
    let mut centre = [0.0_f64; 3];
    for v in 0..nv {
        for a in 0..3 {
            centre[a] += mesh.points[v * 3 + a] * inv_nv;
        }
    }
    let mut ns = Vec::with_capacity(6);
    for t in 0..3 {
        let mut mode = vec![0.0_f64; v3];
        for v in 0..nv {
            mode[3 * v + t] = 1.0;
        }
        ns.push(mode);
    }
    for r in 0..3 {
        let mut mode = vec![0.0_f64; v3];
        for v in 0..nv {
            let x = mesh.points[v * 3] - centre[0];
            let y = mesh.points[v * 3 + 1] - centre[1];
            let z = mesh.points[v * 3 + 2] - centre[2];
            let rot = match r {
                0 => [0.0, -z, y],
                1 => [z, 0.0, -x],
                _ => [-y, x, 0.0],
            };
            for c in 0..3 {
                mode[3 * v + c] = rot[c];
            }
        }
        ns.push(mode);
    }
    for mode in &mut ns {
        for (gv, val) in mode.iter_mut().enumerate() {
            if v3_to_p1_free[gv] == usize::MAX {
                *val = 0.0;
            }
        }
    }
    ns
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hp::assemble::{assemble_h1_elastic_3d, dirichlet_zero_submatrix};
    use crate::material::isotropic_stiffness;
    use crate::mesh::cells::{CellMesh, CellType};

    fn hex_grid(nx: usize, ny: usize, nz: usize) -> MixedDiscretisation {
        let mut cm = CellMesh::<3>::new();
        let vid =
            |i: usize, j: usize, k: usize| -> u32 { ((k * (ny + 1) + j) * (nx + 1) + i) as u32 };
        for k in 0..=nz {
            for j in 0..=ny {
                for i in 0..=nx {
                    cm.points.push([
                        i as f64 / nx as f64,
                        j as f64 / ny as f64,
                        k as f64 / nz as f64,
                    ]);
                }
            }
        }
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    cm.push_cell(
                        CellType::Hex,
                        &[
                            vid(i, j, k),
                            vid(i + 1, j, k),
                            vid(i + 1, j + 1, k),
                            vid(i, j + 1, k),
                            vid(i, j, k + 1),
                            vid(i + 1, j, k + 1),
                            vid(i + 1, j + 1, k + 1),
                            vid(i, j + 1, k + 1),
                        ],
                        1,
                    );
                }
            }
        }
        // Clamp x == 0 face with label 1.
        for k in 0..nz {
            for j in 0..ny {
                cm.push_facet(
                    &[
                        vid(0, j, k),
                        vid(0, j, k + 1),
                        vid(0, j + 1, k + 1),
                        vid(0, j + 1, k),
                    ],
                    1,
                );
            }
        }
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        md.validate_conforming().unwrap();
        md
    }

    fn clamped_elastic_system(
        mesh: &MixedDiscretisation,
        p: u8,
    ) -> (HpDofMap, Csr, Csr, Vec<usize>, Vec<usize>) {
        let dm = HpDofMap::uniform(mesh, HpSpace::H1, p);
        let nc = mesh.n_cells();
        let c_voigt = vec![isotropic_stiffness(70e9, 0.3); nc];
        let rho = vec![2700.0; nc];
        let (k, m) = assemble_h1_elastic_3d(mesh, &dm, &c_voigt, &rho);
        let bd = dm.boundary_dofs(mesh, &[1]);
        let mut fixed = Vec::with_capacity(bd.len() * 3);
        for &d in &bd {
            fixed.push(3 * d);
            fixed.push(3 * d + 1);
            fixed.push(3 * d + 2);
        }
        let (kf, mf, free) = dirichlet_zero_submatrix(&k, &m, 3 * dm.n_dofs, &fixed);
        (dm, kf, mf, free, fixed)
    }

    #[test]
    fn shifted_elastic_op_matches_explicit_sum() {
        let mesh = hex_grid(2, 1, 1);
        let (_dm, kf, mf, _free, _fixed) = clamped_elastic_system(&mesh, 2);
        let neg_sigma = 1.5e7;
        let op = ShiftedElasticOp {
            k: &kf,
            m: Some(&mf),
            neg_sigma,
        };
        let n = kf.nrows();
        let x: Vec<f64> = (0..n).map(|i| ((i + 1) as f64 * 0.37).sin()).collect();
        let mut y = vec![0.0; n];
        op.apply(&x, &mut y);
        let a_ref = kf.add_scaled(&mf, neg_sigma);
        let y_ref = a_ref.matvec(&x);
        let scale = y_ref.iter().fold(0.0_f64, |m, &v| m.max(v.abs())).max(1.0);
        let err = y
            .iter()
            .zip(&y_ref)
            .fold(0.0_f64, |m, (&a, &b)| m.max((a - b).abs()));
        assert!(err / scale < 1e-13, "rel err = {:.3e}", err / scale);
    }

    fn tet_grid(nx: usize, ny: usize, nz: usize) -> MixedDiscretisation {
        let mut cm = CellMesh::<3>::new();
        let vid =
            |i: usize, j: usize, k: usize| -> u32 { ((k * (ny + 1) + j) * (nx + 1) + i) as u32 };
        for k in 0..=nz {
            for j in 0..=ny {
                for i in 0..=nx {
                    cm.points.push([
                        i as f64 / nx as f64,
                        j as f64 / ny as f64,
                        k as f64 / nz as f64,
                    ]);
                }
            }
        }
        // Standard 6-tet cube decomposition (consistent diagonals).
        let tets: [[usize; 4]; 6] = [
            [0, 1, 2, 6],
            [0, 2, 3, 6],
            [0, 3, 7, 6],
            [0, 7, 4, 6],
            [0, 4, 5, 6],
            [0, 5, 1, 6],
        ];
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let c = [
                        vid(i, j, k),
                        vid(i + 1, j, k),
                        vid(i + 1, j + 1, k),
                        vid(i, j + 1, k),
                        vid(i, j, k + 1),
                        vid(i + 1, j, k + 1),
                        vid(i + 1, j + 1, k + 1),
                        vid(i, j + 1, k + 1),
                    ];
                    for t in &tets {
                        cm.push_cell(CellType::Tet, &[c[t[0]], c[t[1]], c[t[2]], c[t[3]]], 1);
                    }
                }
            }
        }
        for k in 0..nz {
            for j in 0..ny {
                let (v00, v10, v11, v01) = (
                    vid(0, j, k),
                    vid(0, j, k + 1),
                    vid(0, j + 1, k + 1),
                    vid(0, j + 1, k),
                );
                cm.push_facet(&[v00, v10, v11], 1);
                cm.push_facet(&[v00, v11, v01], 1);
            }
        }
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        md.validate_conforming().unwrap();
        md
    }

    #[test]
    fn elastic_pmg_is_send_sync() {
        fn assert_send_sync<T: Send + Sync>() {}
        assert_send_sync::<ElasticPMultigrid<'_>>();
    }

    #[test]
    fn elastic_pmg_symmetry_spd_and_convergence() {
        use crate::linalg::lobpcg::{lobpcg, LobpcgOptions, LobpcgReason};
        let tet_mesh = tet_grid(2, 2, 2);
        for (p, neg_sigma) in [(2u8, 0.0), (3, 0.0), (4, 0.0), (4, 1e8), (6, 0.0)] {
            let (dm, kf, mf, free, fixed) = clamped_elastic_system(&tet_mesh, p);
            let m_opt = if neg_sigma > 0.0 { Some(&mf) } else { None };
            let pmg = ElasticPMultigrid::new(&tet_mesh, &dm, &kf, m_opt, neg_sigma, &free, &fixed)
                .expect("ElasticPMultigrid::new must succeed on Tet");
            let n = free.len();
            let x: Vec<f64> = (0..n).map(|i| ((i + 1) as f64 * 0.19).sin()).collect();
            let y: Vec<f64> = (0..n).map(|i| ((i + 2) as f64 * 0.43).cos()).collect();
            let mut mx = vec![0.0; n];
            let mut my = vec![0.0; n];
            pmg.apply(&x, &mut mx);
            pmg.apply(&y, &mut my);
            let xmy = dot_det(&x, &my);
            let ymx = dot_det(&y, &mx);
            let xmx = dot_det(&x, &mx);
            let sym_err = (xmy - ymx).abs() / xmy.abs().max(ymx.abs()).max(1e-300);
            assert!(
                sym_err < 1e-11,
                "tet p={p} neg_sigma={neg_sigma}: symmetry err={sym_err:.3e}"
            );
            assert!(
                xmx > 0.0,
                "tet p={p}: expected positive definite x^T M^-1 x, got {xmx}"
            );

            let b: Vec<f64> = (0..n).map(|i| ((i + 3) as f64 * 0.29).sin()).collect();
            let res = pmg
                .solve_pcg(&b, 1e-10, 200)
                .expect("solve_pcg must succeed on Tet");
            assert!(
                res.relative_residual <= 1e-10,
                "tet p={p} neg_sigma={neg_sigma}: did not converge, it={} rel={:.3e}, sizes={:?}",
                res.iterations,
                res.relative_residual,
                pmg.sizes()
            );

            // Check true backward residual ||A x - b|| / ||b||.
            let mut ax = vec![0.0; n];
            pmg.op.apply(&res.x, &mut ax);
            let mut diff = vec![0.0; n];
            vec_sub_into(&ax, &b, &mut diff);
            let true_rel = dot_det(&diff, &diff).sqrt() / dot_det(&b, &b).sqrt();
            assert!(
                true_rel < 1e-9,
                "tet p={p} neg_sigma={neg_sigma}: true_rel={true_rel:.3e}"
            );

            if p == 4 && neg_sigma == 0.0 {
                let lopts = LobpcgOptions {
                    tol: 1e-8,
                    max_it: 100,
                    ..LobpcgOptions::new(4)
                };
                let lres = lobpcg(&kf, Some(&mf), Some(&pmg), None, &[], &lopts).unwrap();
                assert_eq!(lres.reason, LobpcgReason::Converged);
                assert!(
                    lres.iterations < 60,
                    "tet p=4 LOBPCG took {} iterations >= 60",
                    lres.iterations
                );
            }
        }

        let hex_mesh = hex_grid(2, 2, 2);
        for p in [2u8, 3, 4] {
            let (dm, kf, _mf, free, fixed) = clamped_elastic_system(&hex_mesh, p);
            let pmg = ElasticPMultigrid::new(&hex_mesh, &dm, &kf, None, 0.0, &free, &fixed)
                .expect("ElasticPMultigrid::new must succeed on Hex");
            let n = free.len();
            let x: Vec<f64> = (0..n).map(|i| ((i + 1) as f64 * 0.19).sin()).collect();
            let y: Vec<f64> = (0..n).map(|i| ((i + 2) as f64 * 0.43).cos()).collect();
            let (mut mx, mut my) = (vec![0.0; n], vec![0.0; n]);
            pmg.apply(&x, &mut mx);
            pmg.apply(&y, &mut my);
            let xmy = dot_det(&x, &my);
            let ymx = dot_det(&y, &mx);
            let sym_err = (xmy - ymx).abs() / xmy.abs().max(ymx.abs()).max(1e-300);
            assert!(sym_err < 1e-11, "hex p={p}: sym_err={sym_err:.3e}");
            assert!(dot_det(&x, &mx) > 0.0);

            let b: Vec<f64> = (0..n).map(|i| ((i + 3) as f64 * 0.29).sin()).collect();
            let res = pmg
                .solve_pcg(&b, 1e-9, 350)
                .expect("solve_pcg must succeed on Hex");
            assert!(
                res.relative_residual <= 1e-9,
                "hex p={p}: it={} rel={:.3e} sizes={:?}",
                res.iterations,
                res.relative_residual,
                pmg.sizes()
            );
        }
    }
}
