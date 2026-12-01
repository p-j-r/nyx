// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Dense (`d <= 1024`, `Par::Seq`) and matrix-free shifted preconditioned LOBPCG (`d <= 65536`) eigensolvers
//! over [`HamiltonianIr`], with `0-ULP` determinism across `NYX_THREADS`.

use crate::circuit::ir::HamiltonianIr;
use crate::circuit::kron_op::{DiagShiftPreconditioner, DiagTargetPreconditioner, KronSumOperator};
use femcore::linalg::dense::{hermitian_eig, Dense};
use femcore::linalg::jd::{jacobi_davidson_op, JdOptions};
use femcore::linalg::linop::LinearOperator;
use femcore::linalg::lobpcg::{lobpcg, LobpcgOptions, LobpcgReason, LobpcgWhich};
use femcore::linalg::rng::random_vector;
use femcore::linalg::scalar::{Scalar, C64};
use femcore::linalg::vecops::dotc;
use nyx_physics::{EigensolverKind, Error};
use std::sync::Arc;

pub const DENSE_THRESHOLD: usize = 1024;
pub const MAX_HILBERT_DIM: usize = 65_536;

/// Solved spectrum over an IR block.
#[derive(Clone, Debug)]
pub struct SpectrumSolution {
    pub evals_hz: Vec<f64>,
    /// Column eigenstates `[k][i]`, orthonormal under Euclidean inner product.
    pub evecs: Vec<Vec<C64>>,
    pub solver_used: String,
    pub iterations: usize,
    pub max_residual: f64,
}

/// Power-of-2 scale factor so `hermitian_eig` operates strictly on O(1) normalized entries without rounding.
pub(crate) fn pow2_scale_dense(m: &Dense<C64>) -> f64 {
    let mut max_abs = 0.0_f64;
    for r in 0..m.rows() {
        for c in 0..m.cols() {
            max_abs = max_abs.max(m[(r, c)].norm());
        }
    }
    if max_abs > 0.0 && max_abs.is_finite() {
        2.0_f64.powi(max_abs.log2().ceil() as i32)
    } else {
        1.0
    }
}

/// Calls `hermitian_eig` after exact IEEE-754 power-of-2 normalization to O(1), preventing `faer`
/// divide-and-conquer / QR threshold degradation on ~1e11 Hz or ~1e-15 F scales.
pub fn scaled_hermitian_eig(m: &Dense<C64>) -> Result<(Vec<f64>, Dense<C64>), Error> {
    let scale = pow2_scale_dense(m);
    if scale == 1.0 {
        return hermitian_eig(m).map_err(|e| Error::from_kernel(e.to_string()));
    }
    let inv = 1.0 / scale;
    let m_norm = Dense::from_fn(m.rows(), m.cols(), |r, c| m[(r, c)].scale(inv));
    let (mut evals, evecs) = hermitian_eig(&m_norm).map_err(|e| Error::from_kernel(e.to_string()))?;
    for e in &mut evals {
        *e *= scale;
    }
    Ok((evals, evecs))
}

/// Materializes `HamiltonianIr` into a dense Hermitian `d_tot x d_tot` matrix (`Par::Seq`-friendly size).
pub fn ir_to_dense(ir: &HamiltonianIr) -> Dense<C64> {
    let d_tot = ir.d_tot;
    let op = KronSumOperator::new(Arc::new(ir.clone()), 0.0);
    let mut h = Dense::<C64>::zeros(d_tot, d_tot);
    // Notice for cosine terms with K=1 we already folded them into one_body; using op.apply on basis cols e_c is O(nnz)
    let mut col_vec = vec![C64::ZERO; d_tot];
    let mut out_col = vec![C64::ZERO; d_tot];
    for c in 0..d_tot {
        col_vec[c] = C64::ONE;
        op.apply(&col_vec, &mut out_col);
        for r in 0..d_tot {
            h[(r, c)] = out_col[r];
        }
        col_vec[c] = C64::ZERO;
    }
    h
}

/// Computes `v^H H_{ir} w` matrix-free without materializing `d_tot x d_tot`.
pub fn matrix_element_ir(ir: &HamiltonianIr, left: &[C64], right: &[C64]) -> C64 {
    let op = KronSumOperator::new(Arc::new(ir.clone()), 0.0);
    let mut y = vec![C64::ZERO; ir.d_tot];
    op.apply(right, &mut y);
    dotc(left, &y)
}

struct ScaledKronOp {
    op: KronSumOperator,
    inv_scale: f64,
}

impl LinearOperator<C64> for ScaledKronOp {
    fn dim(&self) -> usize {
        self.op.dim()
    }

    fn apply(&self, x: &[C64], y: &mut [C64]) {
        self.op.apply(x, y);
        if self.inv_scale != 1.0 {
            for v in y.iter_mut() {
                *v = v.scale(self.inv_scale);
            }
        }
    }
}

/// Solves lowest `n_evals` eigenpairs of `ir` using Dense (`<= 1024`) or matrix-free LOBPCG (`<= 65536`).
pub fn solve_ir_spectrum(
    ir: &HamiltonianIr,
    n_evals: usize,
    solver_kind: EigensolverKind,
    tol: f64,
) -> Result<SpectrumSolution, Error> {
    solve_ir_spectrum_targeted(ir, n_evals, solver_kind, tol, None)
}

/// Solves `n_evals` eigenpairs of `ir` (lowest if `target_energy_hz == None`, or closest to `target` via
/// Dense / matrix-free harmonic Jacobi–Davidson when `target_energy_hz == Some(target)`).
pub fn solve_ir_spectrum_targeted(
    ir: &HamiltonianIr,
    n_evals: usize,
    solver_kind: EigensolverKind,
    tol: f64,
    target_energy_hz: Option<f64>,
) -> Result<SpectrumSolution, Error> {
    let d_tot = ir.d_tot;
    if d_tot == 0 {
        return Err(Error::invalid("empty Hilbert space"));
    }
    if d_tot > MAX_HILBERT_DIM {
        return Err(Error::invalid(format!(
            "Hilbert space dimension {d_tot} exceeds maximum {MAX_HILBERT_DIM}; use Hierarchical Diagonalization (`hierarchy`) or reduce cutoffs"
        )));
    }
    if solver_kind == EigensolverKind::Lobpcg && target_energy_hz.is_some() {
        return Err(Error::invalid(
            "LOBPCG only supports lowest eigenpairs; use eigensolver = 'jacobi_davidson', 'dense', or 'auto' with target_energy_hz",
        ));
    }
    let nev = n_evals.clamp(1, d_tot);

    let use_dense = match solver_kind {
        EigensolverKind::Dense => true,
        EigensolverKind::Lobpcg => 3 * (nev + nev.div_ceil(4).max(2)) >= d_tot,
        EigensolverKind::JacobiDavidson => d_tot < (nev + 6).max(16) || nev >= d_tot,
        EigensolverKind::Auto => {
            d_tot <= DENSE_THRESHOLD || (target_energy_hz.is_none() && 3 * (nev + nev.div_ceil(4).max(2)) >= d_tot)
        }
    };

    if use_dense {
        if d_tot > 4096 {
            return Err(Error::invalid(format!(
                "explicit Dense eigensolver requested for d={d_tot} > 4096; use Auto, Lobpcg, or JacobiDavidson"
            )));
        }
        let h_mat = ir_to_dense(ir);
        let (evals, evecs_dense) = scaled_hermitian_eig(&h_mat)?;
        let selected: Vec<usize> = if let Some(tau) = target_energy_hz {
            let mut order: Vec<usize> = (0..d_tot).collect();
            order.sort_by(|&a, &b| (evals[a] - tau).abs().total_cmp(&(evals[b] - tau).abs()).then_with(|| a.cmp(&b)));
            order.truncate(nev);
            order.sort_unstable();
            order
        } else {
            (0..nev).collect()
        };
        let evals_hz: Vec<f64> = selected.iter().map(|&k| evals[k]).collect();
        let evecs: Vec<Vec<C64>> =
            selected.into_iter().map(|k| (0..d_tot).map(|r| evecs_dense[(r, k)]).collect()).collect();
        return Ok(SpectrumSolution {
            evals_hz,
            evecs,
            solver_used: "dense_hermitian_eig".into(),
            iterations: 0,
            max_residual: 0.0,
        });
    }

    let ir_arc = Arc::new(ir.clone());
    let op_unshifted = KronSumOperator::new(ir_arc.clone(), 0.0);
    let d_min = op_unshifted.diag_hz.iter().copied().fold(f64::INFINITY, f64::min);
    let d_max = op_unshifted.diag_hz.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut diag_sorted = op_unshifted.diag_hz.clone();
    diag_sorted.sort_by(|a, b| a.total_cmp(b));
    let span_low = (diag_sorted[nev.min(d_tot - 1)] - diag_sorted[0]).abs().max(1.0e8);
    let off_bound = op_unshifted.off_diag_gershgorin_bound();
    // Safe shift guaranteeing H + shift * I strictly positive definite
    let shift_hz = (-(d_min - off_bound) + span_low).max(0.0);

    let use_jd = solver_kind == EigensolverKind::JacobiDavidson
        || (solver_kind == EigensolverKind::Auto && target_energy_hz.is_some());
    if use_jd {
        let max_mag = (d_max + shift_hz + off_bound).abs().max(1.0);
        let scale = 2.0_f64.powi(max_mag.log2().ceil() as i32);
        let inv_scale = 1.0 / scale;

        let op_shifted = KronSumOperator::new(ir_arc, shift_hz);
        let scaled_op = ScaledKronOp { op: op_shifted, inv_scale };
        let (target_raw_hz, harmonic) = match target_energy_hz {
            Some(tau) => (tau, true),
            None => (d_min - off_bound - 0.1 * span_low, false),
        };
        let damping_hz = (0.05 * span_low).max(1.0e6);
        let pc = DiagTargetPreconditioner::from_operator(&op_unshifted, target_raw_hz, damping_hz, inv_scale);

        let seed_target = target_energy_hz.unwrap_or(d_min);
        let mut diag_near: Vec<(usize, f64)> =
            op_unshifted.diag_hz.iter().enumerate().map(|(i, &d)| (i, (d - seed_target).abs())).collect();
        diag_near.sort_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)));

        let mut start_vec = random_vector::<C64>(d_tot, 0x1D_5EED);
        let noise_scale = 1.0e-3 / (d_tot as f64).sqrt();
        for x in &mut start_vec {
            *x = x.scale(noise_scale);
        }
        for (rank, &(idx, _)) in diag_near.iter().take(nev.clamp(1, 4)).enumerate() {
            start_vec[idx] += C64::new(1.0 / ((rank + 1) as f64), 0.0);
        }

        let nev_ask = if target_energy_hz.is_some() && d_tot > nev + 10 { (nev + 4).min(d_tot - 7) } else { nev };
        let m_min = (nev_ask + 4).clamp(6, (d_tot.saturating_sub(4)) / 2).max(2);
        let m_max = (m_min * 2 + 8).min(d_tot - 2);
        let target_scaled = C64::new((target_raw_hz + shift_hz) * inv_scale, 0.0);

        let mut opts = JdOptions::new(nev_ask, target_scaled, true);
        opts.tol = tol;
        opts.m_min = m_min;
        opts.m_max = m_max;
        opts.max_it = 400;
        opts.inner_its = 16;
        opts.inner_tol = 0.05;
        opts.harmonic = harmonic;
        opts.seed = 0x1D_5EED;

        let mut res = jacobi_davidson_op(&scaled_op, None, &pc, Some(&start_vec), &opts)
            .map_err(|e| Error::Solver(e.to_string()))?;
        if !res.converged {
            let retry_opts = JdOptions { m_max: (m_max + 12).min(d_tot - 2), max_it: 800, inner_its: 24, ..opts };
            let retry = jacobi_davidson_op(&scaled_op, None, &pc, Some(&start_vec), &retry_opts)
                .map_err(|e| Error::Solver(e.to_string()))?;
            let max_cur = res.residuals.iter().copied().fold(f64::INFINITY, f64::max);
            let max_ret = retry.residuals.iter().copied().fold(f64::INFINITY, f64::max);
            if retry.converged || max_ret < max_cur {
                res = retry;
            }
        }
        if !res.converged || res.values.len() < nev {
            let max_res = res.residuals.iter().copied().fold(0.0_f64, f64::max);
            return Err(Error::Solver(format!(
                "matrix-free Jacobi-Davidson did not converge after {} iterations (converged={}/{}, max_residual={max_res:.3e}, tol={tol:.1e})",
                res.iterations,
                res.values.len(),
                nev_ask
            )));
        }

        let mut pairs: Vec<(f64, Vec<C64>, f64)> = (0..res.values.len())
            .map(|j| (res.values[j].re * scale - shift_hz, res.vectors.col(j).to_vec(), res.residuals[j]))
            .collect();
        if let Some(tau) = target_energy_hz {
            pairs.sort_by(|a, b| (a.0 - tau).abs().total_cmp(&(b.0 - tau).abs()));
            pairs.truncate(nev);
        }
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

        let max_residual = pairs.iter().map(|p| p.2).fold(0.0_f64, f64::max);
        let evals_hz: Vec<f64> = pairs.iter().map(|p| p.0).collect();
        let evecs: Vec<Vec<C64>> = pairs.into_iter().map(|p| p.1).collect();
        return Ok(SpectrumSolution {
            evals_hz,
            evecs,
            solver_used: "matrix_free_jacobi_davidson".into(),
            iterations: res.iterations,
            max_residual,
        });
    }

    // Matrix-free shifted diagonally preconditioned LOBPCG
    let op = KronSumOperator::new(ir_arc, shift_hz);
    let pc = DiagShiftPreconditioner::from_operator(&op, (0.05 * span_low).max(1.0e6));

    // Deterministic starting block seeded at lowest diagonal basis vectors + slight mixing
    let block = (nev + nev.div_ceil(4).max(2)).min((d_tot.saturating_sub(1)) / 3).max(nev);
    let mut diag_idx: Vec<(usize, f64)> = op_unshifted.diag_hz.iter().copied().enumerate().collect();
    diag_idx.sort_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)));

    let mut x0 = Vec::with_capacity(block);
    for (j, &(idx, _)) in diag_idx.iter().take(block).enumerate() {
        let mut v = random_vector::<C64>(d_tot, 0x10B9_u64.wrapping_add(j as u64 * 0x9E37));
        for vi in &mut v {
            *vi = vi.scale(1.0e-3);
        }
        v[idx] += C64::ONE;
        x0.push(v);
    }

    let opts = LobpcgOptions {
        nev,
        block,
        tol,
        max_it: 400,
        which: LobpcgWhich::Lowest,
        stall_window: 120,
        stall_gain: 1.0e-3,
        seed: 0x10B9,
    };
    let mut res = lobpcg(&op, None, Some(&pc), Some(&x0), &[], &opts).map_err(|e| Error::Solver(e.to_string()))?;
    if res.reason != LobpcgReason::Converged && tol <= 1e-8 {
        let retry_opts = LobpcgOptions { max_it: 800, stall_window: 300, ..opts };
        let retry = lobpcg(&op, None, Some(&pc), Some(&res.vectors), &[], &retry_opts)
            .map_err(|e| Error::Solver(e.to_string()))?;
        if retry.residuals.iter().copied().fold(0.0_f64, f64::max)
            < res.residuals.iter().copied().fold(0.0_f64, f64::max)
        {
            res = retry;
        }
    }

    let max_res = res.residuals.iter().copied().fold(0.0_f64, f64::max);
    if res.reason != LobpcgReason::Converged && max_res > tol.max(1e-7) {
        return Err(Error::Solver(format!(
            "matrix-free LOBPCG did not converge after {} iterations (reason={:?}, max_residual={max_res:.3e}, tol={tol:.1e})",
            res.iterations, res.reason
        )));
    }

    let evals_hz: Vec<f64> = res.values.into_iter().map(|v| v - shift_hz).collect();
    Ok(SpectrumSolution {
        evals_hz,
        evecs: res.vectors,
        solver_used: "matrix_free_lobpcg".into(),
        iterations: res.iterations,
        max_residual: max_res,
    })
}
