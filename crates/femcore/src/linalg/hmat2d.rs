// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Clean-room 2D strong-admissibility hierarchical matrix (`HMatrix2d`) and `faer` dense
//! Cholesky helper (`dense_cholesky_solve_many`) shared by 2D planar BEM and biot-savart
//! stream-function solvers.
//!
//! Reference: Hackbusch (1999) / Bebendorf (2000) strong admissibility criterion
//! `max(diam(tau), diam(sigma)) <= eta * dist(tau, sigma)` with partial-pivoted ACA
//! off-diagonal blocks (`aca_partial`), symmetric canonical-order matvec (`0-ULP`
//! thread-count deterministic), and Jacobi-preconditioned `ksp::Cg`.

use crate::linalg::faer_glue::{clear_upper_vector_state, dense_par_dim};
use crate::linalg::ksp::{Cg, CgNorm, CgOptions, ConvergedReason, Tolerances};
use crate::linalg::linop::{LinearOperator, Preconditioner, Scaling};
use crate::linalg::lowrank::{aca_partial, LowRank};
use crate::linalg::par::{chunk_map, PAR_MIN_ELEMS};
use crate::linalg::scalar::Scalar;
use crate::linalg::vecops::{axpy, dotc};

/// Scalar type stored by [`HMatrix2d`].
///
/// [`HMatrix2d`] symmetric half-storage assumes real (`f64`) symmetric/SPD (or Hermitian
/// `A = A^H`) operators and MUST NOT be used silently on complex non-Hermitian symmetric
/// (`A = A^T != A^H`) operators where [`dotc`] conjugates.
type HMatScalar = f64;

const _: () = assert!(
    !<HMatScalar as Scalar>::IS_COMPLEX,
    "HMatrix2d symmetric storage assumes real symmetric/SPD or Hermitian operators (dotc conjugates)"
);

/// Solves a symmetric positive-definite dense linear system `A X = B` (`A`: row-major `n x n`)
/// for multiple right-hand sides `rhs_cols` using `faer` Cholesky (`LL^T`) with exact
/// power-of-two diagonal scaling and deterministic thread control (`dense_par_dim`).
pub fn dense_cholesky_solve_many(
    a_sym_row_major: &[f64],
    n: usize,
    rhs_cols: &[Vec<f64>],
) -> Result<Vec<Vec<f64>>, String> {
    use faer::dyn_stack::{MemBuffer, MemStack};
    use faer::linalg::cholesky::llt::factor::{cholesky_in_place, cholesky_in_place_scratch};
    use faer::linalg::triangular_solve::{
        solve_lower_triangular_in_place, solve_upper_triangular_in_place,
    };

    if n == 0 {
        return Ok(rhs_cols.to_vec());
    }
    if a_sym_row_major.len() != n * n {
        return Err(format!(
            "dense_cholesky_solve_many expected {} entries for {n}x{n} matrix, got {}",
            n * n,
            a_sym_row_major.len()
        ));
    }
    for (c, rhs) in rhs_cols.iter().enumerate() {
        if rhs.len() != n {
            return Err(format!(
                "rhs[{c}] length {} does not match n={n}",
                rhs.len()
            ));
        }
    }

    let max_diag = (0..n)
        .map(|i| a_sym_row_major[i * n + i].abs())
        .fold(0.0_f64, f64::max);
    if !max_diag.is_finite() || max_diag == 0.0 {
        return Err("matrix diagonal is zero or non-finite in Cholesky solve".into());
    }
    let scale = 2.0_f64.powi(max_diag.log2().ceil() as i32);
    let inv_s = 1.0 / scale;

    let mut a_fac = faer::Mat::from_fn(n, n, |i, j| {
        if i >= j {
            0.5 * (a_sym_row_major[i * n + j] + a_sym_row_major[j * n + i]) * inv_s
        } else {
            0.0
        }
    });
    let par = dense_par_dim(n);
    {
        let mut llt_mem =
            MemBuffer::new(cholesky_in_place_scratch::<f64>(n, par, Default::default()));
        let res = cholesky_in_place(
            a_fac.as_mut(),
            Default::default(),
            par,
            MemStack::new(&mut llt_mem),
            Default::default(),
        );
        clear_upper_vector_state();
        res.map_err(|e| format!("dense Cholesky factorization failed (not SPD?): {e:?}"))?;
    }

    let nrhs = rhs_cols.len();
    if nrhs == 0 {
        return Ok(Vec::new());
    }
    let mut x = faer::Mat::from_fn(n, nrhs, |i, c| rhs_cols[c][i] * inv_s);
    let l = a_fac.as_ref();
    solve_lower_triangular_in_place(l, x.as_mut(), par);
    solve_upper_triangular_in_place(l.transpose(), x.as_mut(), par);
    clear_upper_vector_state();

    Ok((0..nrhs)
        .map(|c| (0..n).map(|i| x[(i, c)]).collect())
        .collect())
}

/// Configuration for building a 2D strong-admissibility [`HMatrix2d`].
#[derive(Debug, Clone, Copy)]
pub struct HMatrix2dOptions {
    /// Maximum degrees of freedom in a cluster leaf before splitting stops (default `32`).
    pub leaf_size: usize,
    /// Strong admissibility parameter: `max(diam(tau), diam(sigma)) <= eta * dist(tau, sigma)` (default `0.8`).
    pub eta: f64,
    /// Partial-pivoted ACA relative Frobenius tolerance (default `1e-8`).
    pub aca_tol: f64,
    /// Hard rank cap on any admissible off-diagonal low-rank block (default `64`).
    pub max_rank: usize,
    /// Upper dimension guard rejecting problems larger than 50k panels/DOFs (default `50_000`).
    pub max_n: usize,
}

impl Default for HMatrix2dOptions {
    fn default() -> Self {
        Self {
            leaf_size: 32,
            eta: 0.8,
            aca_tol: 1.0e-8,
            max_rank: 64,
            max_n: 50_000,
        }
    }
}

/// Simple elementwise diagonal preconditioner for [`Preconditioner<f64>`].
#[derive(Debug, Clone)]
pub struct DiagPreconditioner(pub Vec<f64>);

impl Preconditioner<f64> for DiagPreconditioner {
    fn apply(&self, r: &[f64], z: &mut [f64]) {
        for ((zi, &di), &ri) in z.iter_mut().zip(&self.0).zip(r) {
            *zi = di * ri;
        }
    }

    fn scaling(&self) -> Option<Scaling<'_, f64>> {
        Some(Scaling::Diagonal(&self.0))
    }
}

struct ClusterNode {
    start: usize,
    end: usize,
    min: [f64; 2],
    max: [f64; 2],
    diam: f64,
    left: Option<usize>,
    right: Option<usize>,
}

#[derive(Clone, Copy)]
enum BlockDesc {
    DenseDiag {
        r0: usize,
        m: usize,
    },
    DenseOff {
        r0: usize,
        m: usize,
        c0: usize,
        n: usize,
    },
    LowRankOff {
        r0: usize,
        m: usize,
        c0: usize,
        n: usize,
    },
}

enum HBlock {
    DenseDiag {
        r0: usize,
        m: usize,
        data: Vec<f64>,
    },
    DenseOff {
        r0: usize,
        m: usize,
        c0: usize,
        n: usize,
        data: Vec<f64>,
    },
    LowRankOff {
        r0: usize,
        c0: usize,
        lr: LowRank<f64>,
    },
}

/// Symmetric 2D strong-admissibility hierarchical matrix (`tau <= sigma` stored once,
/// yielding exact floating-point symmetry and deterministic `0-ULP` matvecs).
///
/// # Symmetry Contract
///
/// `HMatrix2d` symmetric upper-triangular storage assumes **real (`f64`) symmetric/SPD**
/// (or Hermitian `A = A^H`) operators and MUST NOT be used silently on complex
/// non-Hermitian symmetric (`A = A^T != A^H`) matrices: the lower-triangle `LowRankOff`
/// matvec uses [`dotc`] (conjugate transpose `V U^H`), whereas `DenseDiag` / `DenseOff`
/// mirror without conjugation (`A^T`).
pub struct HMatrix2d {
    n: usize,
    perm: Vec<usize>,
    blocks: Vec<HBlock>,
    diag: Vec<f64>,
}

fn bbox_dist(a_min: [f64; 2], a_max: [f64; 2], b_min: [f64; 2], b_max: [f64; 2]) -> f64 {
    let dx = (b_min[0] - a_max[0]).max(a_min[0] - b_max[0]).max(0.0);
    let dy = (b_min[1] - a_max[1]).max(a_min[1] - b_max[1]).max(0.0);
    dx.hypot(dy)
}

fn build_cluster_tree(
    boxes: &[([f64; 2], [f64; 2])],
    perm: &mut [usize],
    start: usize,
    end: usize,
    leaf_size: usize,
    nodes: &mut Vec<ClusterNode>,
) -> usize {
    let mut bmin = [f64::INFINITY, f64::INFINITY];
    let mut bmax = [f64::NEG_INFINITY, f64::NEG_INFINITY];
    let mut cmin = [f64::INFINITY, f64::INFINITY];
    let mut cmax = [f64::NEG_INFINITY, f64::NEG_INFINITY];
    for &idx in &perm[start..end] {
        let (p0, p1) = boxes[idx];
        for k in 0..2 {
            bmin[k] = bmin[k].min(p0[k]);
            bmax[k] = bmax[k].max(p1[k]);
            let c = 0.5 * (p0[k] + p1[k]);
            cmin[k] = cmin[k].min(c);
            cmax[k] = cmax[k].max(c);
        }
    }
    let diam = (bmax[0] - bmin[0]).hypot(bmax[1] - bmin[1]);
    let my_id = nodes.len();
    nodes.push(ClusterNode {
        start,
        end,
        min: bmin,
        max: bmax,
        diam,
        left: None,
        right: None,
    });

    let len = end - start;
    if len <= leaf_size.max(1) {
        return my_id;
    }

    let span0 = cmax[0] - cmin[0];
    let span1 = cmax[1] - cmin[1];
    let axis = if span0 >= span1 { 0 } else { 1 };
    let cent = |idx: usize| -> f64 { 0.5 * (boxes[idx].0[axis] + boxes[idx].1[axis]) };
    perm[start..end].sort_by(|&a, &b| cent(a).total_cmp(&cent(b)).then_with(|| a.cmp(&b)));

    let mid = start + len / 2;
    let left_id = build_cluster_tree(boxes, perm, start, mid, leaf_size, nodes);
    let right_id = build_cluster_tree(boxes, perm, mid, end, leaf_size, nodes);
    nodes[my_id].left = Some(left_id);
    nodes[my_id].right = Some(right_id);
    my_id
}

fn partition_sym(
    nodes: &[ClusterNode],
    tau_id: usize,
    sigma_id: usize,
    eta: f64,
    out: &mut Vec<BlockDesc>,
) {
    let tau = &nodes[tau_id];
    let sigma = &nodes[sigma_id];
    if tau_id == sigma_id {
        if let (Some(l), Some(r)) = (tau.left, tau.right) {
            partition_sym(nodes, l, l, eta, out);
            partition_sym(nodes, l, r, eta, out);
            partition_sym(nodes, r, r, eta, out);
        } else {
            out.push(BlockDesc::DenseDiag {
                r0: tau.start,
                m: tau.end - tau.start,
            });
        }
        return;
    }

    let dist = bbox_dist(tau.min, tau.max, sigma.min, sigma.max);
    let max_d = tau.diam.max(sigma.diam);
    if dist > 0.0 && max_d <= eta * dist {
        out.push(BlockDesc::LowRankOff {
            r0: tau.start,
            m: tau.end - tau.start,
            c0: sigma.start,
            n: sigma.end - sigma.start,
        });
        return;
    }

    match (tau.left, tau.right, sigma.left, sigma.right) {
        (None, None, None, None) => {
            out.push(BlockDesc::DenseOff {
                r0: tau.start,
                m: tau.end - tau.start,
                c0: sigma.start,
                n: sigma.end - sigma.start,
            });
        }
        (Some(tl), Some(tr), None, None) => {
            partition_sym(nodes, tl, sigma_id, eta, out);
            partition_sym(nodes, tr, sigma_id, eta, out);
        }
        (None, None, Some(sl), Some(sr)) => {
            partition_sym(nodes, tau_id, sl, eta, out);
            partition_sym(nodes, tau_id, sr, eta, out);
        }
        (Some(tl), Some(tr), Some(sl), Some(sr)) => {
            if tau.diam >= sigma.diam {
                partition_sym(nodes, tl, sigma_id, eta, out);
                partition_sym(nodes, tr, sigma_id, eta, out);
            } else {
                partition_sym(nodes, tau_id, sl, eta, out);
                partition_sym(nodes, tau_id, sr, eta, out);
            }
        }
        _ => {}
    }
}

impl HMatrix2d {
    /// Builds a symmetric strong-admissibility [`HMatrix2d`] over 2D bounding boxes `boxes`
    /// (`(min_xy, max_xy)`), calling `entry(i, j)` in original index ordering.
    pub fn build(
        boxes: &[([f64; 2], [f64; 2])],
        entry: &(dyn Fn(usize, usize) -> f64 + Sync),
        opts: HMatrix2dOptions,
    ) -> Result<Self, String> {
        let par = boxes.len() >= 128 && crate::par::threads() > 1;
        Self::build_with_parallel(boxes, entry, opts, par)
    }

    pub(crate) fn build_with_parallel(
        boxes: &[([f64; 2], [f64; 2])],
        entry: &(dyn Fn(usize, usize) -> f64 + Sync),
        opts: HMatrix2dOptions,
        par: bool,
    ) -> Result<Self, String> {
        assert!(
            !<HMatScalar as Scalar>::IS_COMPLEX,
            "HMatrix2d symmetric storage does not support complex non-Hermitian symmetric operators"
        );
        crate::progress::check()?;
        let n = boxes.len();
        if n > opts.max_n {
            return Err(format!(
                "HMatrix2d dimension {n} exceeds max_n={}",
                opts.max_n
            ));
        }
        if n == 0 {
            return Ok(Self {
                n: 0,
                perm: Vec::new(),
                blocks: Vec::new(),
                diag: Vec::new(),
            });
        }

        let mut perm: Vec<usize> = (0..n).collect();
        let mut nodes = Vec::new();
        let root = build_cluster_tree(boxes, &mut perm, 0, n, opts.leaf_size, &mut nodes);
        let mut descs = Vec::new();
        partition_sym(&nodes, root, root, opts.eta, &mut descs);

        let blocks: Vec<HBlock> = chunk_map(descs.len(), par, |bi| {
            if crate::progress::is_cancelled() {
                return match descs[bi] {
                    BlockDesc::DenseDiag { r0, m } => HBlock::DenseDiag {
                        r0,
                        m,
                        data: Vec::new(),
                    },
                    BlockDesc::DenseOff { r0, m, c0, n: bn } => HBlock::DenseOff {
                        r0,
                        m,
                        c0,
                        n: bn,
                        data: Vec::new(),
                    },
                    BlockDesc::LowRankOff { r0, m, c0, n: bn } => HBlock::LowRankOff {
                        r0,
                        c0,
                        lr: LowRank::zero(m, bn),
                    },
                };
            }
            match descs[bi] {
                BlockDesc::DenseDiag { r0, m } => {
                    let mut data = vec![0.0_f64; m * m];
                    for i in 0..m {
                        let gi = perm[r0 + i];
                        data[i * m + i] = entry(gi, gi);
                        for j in (i + 1)..m {
                            let gj = perm[r0 + j];
                            let v = entry(gi, gj);
                            data[i * m + j] = v;
                            data[j * m + i] = v;
                        }
                    }
                    HBlock::DenseDiag { r0, m, data }
                }
                BlockDesc::DenseOff { r0, m, c0, n: bn } => {
                    let mut data = vec![0.0_f64; m * bn];
                    for i in 0..m {
                        let gi = perm[r0 + i];
                        for j in 0..bn {
                            data[i * bn + j] = entry(gi, perm[c0 + j]);
                        }
                    }
                    HBlock::DenseOff {
                        r0,
                        m,
                        c0,
                        n: bn,
                        data,
                    }
                }
                BlockDesc::LowRankOff { r0, m, c0, n: bn } => {
                    let block_entry =
                        |i: usize, j: usize| -> f64 { entry(perm[r0 + i], perm[c0 + j]) };
                    let lr = aca_partial(m, bn, &block_entry, opts.aca_tol, opts.max_rank);
                    HBlock::LowRankOff { r0, c0, lr }
                }
            }
        });
        crate::progress::check()?;

        let mut diag = vec![0.0_f64; n];
        for blk in &blocks {
            if let HBlock::DenseDiag { r0, m, data } = blk {
                for i in 0..*m {
                    diag[perm[*r0 + i]] = data[i * m + i];
                }
            }
        }

        Ok(Self {
            n,
            perm,
            blocks,
            diag,
        })
    }

    pub fn diagonal(&self) -> &[f64] {
        &self.diag
    }

    /// Returns total scalar storage inside dense leaves + low-rank factors (compared against `n * n`).
    pub fn storage_entries(&self) -> usize {
        self.blocks
            .iter()
            .map(|b| match b {
                HBlock::DenseDiag { data, .. } | HBlock::DenseOff { data, .. } => data.len(),
                HBlock::LowRankOff { lr, .. } => lr.storage(),
            })
            .sum()
    }

    /// Builds an inverse-diagonal Jacobi preconditioner vector safe against zero entries.
    pub fn jacobi_preconditioner(&self) -> Vec<f64> {
        let dmax = self
            .diag
            .iter()
            .map(|v| v.abs())
            .fold(0.0_f64, f64::max)
            .max(1.0e-30);
        let thresh = 1.0e-14 * dmax;
        self.diag
            .iter()
            .map(|&d| {
                if d.abs() > thresh {
                    1.0 / d
                } else {
                    1.0 / dmax
                }
            })
            .collect()
    }

    /// Solves the SPD system `H x = rhs` via Jacobi-preconditioned Conjugate Gradient (`ksp::Cg`).
    pub fn solve_cg(
        &self,
        rhs: &[f64],
        tol: f64,
        max_it: usize,
    ) -> Result<(Vec<f64>, usize, f64), String> {
        crate::progress::check()?;
        if rhs.len() != self.n {
            return Err(format!(
                "HMatrix2d::solve_cg rhs length {} != dim {}",
                rhs.len(),
                self.n
            ));
        }
        if self.n == 0 {
            return Ok((Vec::new(), 0, 0.0));
        }
        let pc = DiagPreconditioner(self.jacobi_preconditioner());
        let mut cg = Cg::new(CgOptions {
            tol: Tolerances {
                rtol: tol,
                atol: 1.0e-30,
                dtol: 1.0e6,
                max_it: max_it.max(self.n.min(200)),
            },
            norm: CgNorm::Unpreconditioned,
            ..CgOptions::default()
        });
        let mut x = vec![0.0_f64; self.n];
        let info = cg.solve(self, &pc, rhs, &mut x);
        if matches!(
            info.reason,
            ConvergedReason::DivergedBreakdown
                | ConvergedReason::DivergedIndefiniteMat
                | ConvergedReason::DivergedNanOrInf
        ) {
            return Err(format!(
                "HMatrix2d CG diverged ({:?}, res={:.3e})",
                info.reason, info.residual_norm
            ));
        }
        let bnorm = crate::linalg::vecops::norm2(rhs).max(1.0e-30);
        let rel_res = info.residual_norm / bnorm;
        Ok((x, info.iterations, rel_res))
    }
}

impl LinearOperator<f64> for HMatrix2d {
    fn dim(&self) -> usize {
        self.n
    }

    fn apply(&self, x: &[f64], y: &mut [f64]) {
        assert_eq!(x.len(), self.n);
        assert_eq!(y.len(), self.n);
        if self.n == 0 {
            return;
        }
        let x_p: Vec<f64> = self.perm.iter().map(|&idx| x[idx]).collect();
        let mut y_p = vec![0.0_f64; self.n];

        // Parallel threshold guard keeps tiny matvecs free of thread wake overhead
        let _ = PAR_MIN_ELEMS;
        for blk in &self.blocks {
            match blk {
                HBlock::DenseDiag { r0, m, data } => {
                    let xr = &x_p[*r0..*r0 + *m];
                    let yr = &mut y_p[*r0..*r0 + *m];
                    for i in 0..*m {
                        let row = &data[i * *m..(i + 1) * *m];
                        let mut acc = 0.0_f64;
                        for j in 0..*m {
                            acc += row[j] * xr[j];
                        }
                        yr[i] += acc;
                    }
                }
                HBlock::DenseOff {
                    r0,
                    m,
                    c0,
                    n: bn,
                    data,
                } => {
                    let xc = &x_p[*c0..*c0 + *bn];
                    for i in 0..*m {
                        let row = &data[i * *bn..(i + 1) * *bn];
                        let mut acc = 0.0_f64;
                        for j in 0..*bn {
                            acc += row[j] * xc[j];
                        }
                        y_p[*r0 + i] += acc;
                    }
                    let xr = &x_p[*r0..*r0 + *m];
                    let yc = &mut y_p[*c0..*c0 + *bn];
                    for i in 0..*m {
                        let row = &data[i * *bn..(i + 1) * *bn];
                        let xi = xr[i];
                        if xi != 0.0 {
                            for j in 0..*bn {
                                yc[j] += row[j] * xi;
                            }
                        }
                    }
                }
                HBlock::LowRankOff { r0, c0, lr } => {
                    // Guard: `LowRank` stores `U V^H`, so `dotc(lr.ucol(k), xr)` computes the
                    // conjugate/Hermitian transpose `V U^H = A^H` (matching `A^T` ONLY for real
                    // `f64` or Hermitian `A = A^H`, NEVER for complex non-Hermitian symmetric
                    // `A = A^T != A^H` matrices).
                    const _: () = assert!(
                        !<HMatScalar as Scalar>::IS_COMPLEX,
                        "HMatrix2d LowRankOff lower-triangle dotc assumes real or Hermitian symmetry"
                    );
                    assert!(
                        !<HMatScalar as Scalar>::IS_COMPLEX,
                        "HMatrix2d LowRankOff lower-triangle matvec cannot be used on complex non-Hermitian symmetric operators"
                    );
                    let xc = &x_p[*c0..*c0 + lr.n];
                    let (yr_slice, yc_slice) = {
                        // r0 + lr.m <= c0 guaranteed by preorder cluster partitioning
                        let (left, right) = y_p.split_at_mut(*c0);
                        (&mut left[*r0..*r0 + lr.m], &mut right[..lr.n])
                    };
                    lr.apply_acc(xc, yr_slice);
                    let xr = &x_p[*r0..*r0 + lr.m];
                    for k in 0..lr.r {
                        let c = dotc(lr.ucol(k), xr);
                        axpy(c, lr.vcol(k), yc_slice);
                    }
                }
            }
        }

        for (pi, &orig) in self.perm.iter().enumerate() {
            y[orig] = y_p[pi];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn synthetic_1_over_r_kernel(
        pts: &[[f64; 2]],
        h_cell: f64,
    ) -> impl Fn(usize, usize) -> f64 + '_ {
        // Discrete panel self-integral ~ 3.5 / (4*pi*h) keeps the 2D single-layer operator SPD across refinements
        let diag_reg = 3.5 / (4.0 * std::f64::consts::PI * h_cell);
        move |i: usize, j: usize| -> f64 {
            if i == j {
                return diag_reg;
            }
            let dx = pts[i][0] - pts[j][0];
            let dy = pts[i][1] - pts[j][1];
            let d = dx.hypot(dy).max(1.0e-4);
            1.0 / (4.0 * std::f64::consts::PI * d)
        }
    }

    #[test]
    fn hmat2d_and_cholesky_match_dense_1_over_r_and_compress_1024() {
        type Grid = (Vec<[f64; 2]>, Vec<([f64; 2], [f64; 2])>);
        let make_grid = |nx: usize, ny: usize| -> Grid {
            let mut pts = Vec::with_capacity(nx * ny);
            let mut boxes = Vec::with_capacity(nx * ny);
            let hx = 1.0 / nx as f64;
            let hy = 1.0 / ny as f64;
            for j in 0..ny {
                for i in 0..nx {
                    let cx = (i as f64 + 0.5) * hx;
                    let cy = (j as f64 + 0.5) * hy;
                    pts.push([cx, cy]);
                    boxes.push((
                        [cx - 0.4 * hx, cy - 0.4 * hy],
                        [cx + 0.4 * hx, cy + 0.4 * hy],
                    ));
                }
            }
            (pts, boxes)
        };

        // 1. N = 256 accuracy against exact dense matvec and faer Cholesky
        let (pts256, boxes256) = make_grid(16, 16);
        let k256 = synthetic_1_over_r_kernel(&pts256, 1.0 / 16.0);
        let h256 = HMatrix2d::build(&boxes256, &k256, HMatrix2dOptions::default()).unwrap();
        let n = 256usize;
        let mut dense = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..n {
                dense[i * n + j] = k256(i, j);
            }
        }
        let x_probe: Vec<f64> = (0..n).map(|i| ((i as f64) * 0.37).sin()).collect();
        let mut y_h = vec![0.0; n];
        h256.apply(&x_probe, &mut y_h);
        let mut y_d = vec![0.0; n];
        for i in 0..n {
            for j in 0..n {
                y_d[i] += dense[i * n + j] * x_probe[j];
            }
        }
        let mv_err = y_h
            .iter()
            .zip(&y_d)
            .map(|(a, b)| (a - b) * (a - b))
            .sum::<f64>()
            .sqrt()
            / y_d.iter().map(|b| b * b).sum::<f64>().sqrt();
        assert!(
            mv_err < 1.0e-6,
            "HMatrix2d N=256 matvec rel err = {mv_err:.3e}"
        );

        let rhs: Vec<f64> = (0..n)
            .map(|i| 1.0 + 0.5 * ((i as f64) * 0.21).cos())
            .collect();
        let sol_chol = dense_cholesky_solve_many(&dense, n, std::slice::from_ref(&rhs))
            .unwrap()
            .pop()
            .unwrap();
        let (sol_cg, _its, rel_res) = h256.solve_cg(&rhs, 1.0e-10, 500).unwrap();
        assert!(rel_res < 1.0e-9, "HMatrix2d CG residual = {rel_res:.3e}");
        let sol_err = sol_cg
            .iter()
            .zip(&sol_chol)
            .map(|(a, b)| (a - b) * (a - b))
            .sum::<f64>()
            .sqrt()
            / sol_chol.iter().map(|b| b * b).sum::<f64>().sqrt();
        assert!(
            sol_err < 1.0e-6,
            "HMatrix2d CG vs Cholesky rel err = {sol_err:.3e}"
        );

        // 2. N = 1024 compression and accuracy
        let (pts1k, boxes1k) = make_grid(32, 32);
        let k1k = synthetic_1_over_r_kernel(&pts1k, 1.0 / 32.0);
        let h1k = HMatrix2d::build(&boxes1k, &k1k, HMatrix2dOptions::default()).unwrap();
        assert!(
            h1k.storage_entries() * 2 < 1024 * 1024,
            "expected < 50% storage at N=1024, got {} vs {}",
            h1k.storage_entries(),
            1024 * 1024
        );
        let rhs1k: Vec<f64> = (0..1024)
            .map(|i| 1.0 + 0.1 * ((i as f64) * 0.17).sin())
            .collect();
        let (sol1k, _, r1k) = h1k.solve_cg(&rhs1k, 1.0e-9, 500).unwrap();
        assert!(r1k < 1.0e-8 && sol1k.iter().all(|v| v.is_finite()));

        // 3. 0-ULP determinism: serial vs parallel chunk assembly & matvec/CG
        let h_seq =
            HMatrix2d::build_with_parallel(&boxes256, &k256, HMatrix2dOptions::default(), false)
                .unwrap();
        let (s1, _, _) = h_seq.solve_cg(&rhs, 1.0e-10, 500).unwrap();
        let h_par =
            HMatrix2d::build_with_parallel(&boxes256, &k256, HMatrix2dOptions::default(), true)
                .unwrap();
        let (s4, _, _) = h_par.solve_cg(&rhs, 1.0e-10, 500).unwrap();
        for (i, (&a, &b)) in s1.iter().zip(&s4).enumerate() {
            assert_eq!(
                a.to_bits(),
                b.to_bits(),
                "HMatrix2d ULP mismatch at {i}: {a} vs {b}"
            );
        }
    }
}
