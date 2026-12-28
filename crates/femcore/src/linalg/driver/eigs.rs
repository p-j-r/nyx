use super::cancel::{cancel_point, catching_cancel, CancelUnwind, Guarded};
use super::direct::fill_ordering;
use crate::linalg::arnoldi_real::{EigOpts, EigPairs};
use crate::linalg::csr::{CCsr, Csr, RCsr};
use crate::linalg::dense::Dense;
use crate::linalg::direct::{
    Definiteness, ShiftedFactorization, ShiftedSolver, SingularRecovery, SolverError, SolverUnwind,
};
use crate::linalg::eps::{
    krylov_schur, EigenResult, EpsError, EpsOptions, EpsReason, Kind, KrylovSchurSession, Which,
};
use crate::linalg::faer_glue::{generalized_eig_c64, FaerScalar};
use crate::linalg::linop::LinearOperator;
use crate::linalg::mixed::{LowPrecision, MixedPrecisionLu};
use crate::linalg::problem::Symmetry;
use crate::linalg::scalar::{Scalar, C64};
use crate::linalg::vecops::{dotc, norm2};
use crate::progress;
use serde::{Deserialize, Serialize};
use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};
use std::sync::Mutex;

/// Options of the shift-and-invert eigensolvers. `tol` is the relative residual of the transformed problem
/// (`|OP x - nu x| / |nu x|`, SLEPc's test) that every returned pair meets.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct EigenOptions {
    pub tol: f64,
    /// vectors per Krylov block; 0 picks `min(nev, 8)` (several vectors find every copy of a repeated eigenvalue)
    pub block: usize,
    /// largest Krylov basis; 0 picks the library default (about `2 nev`, at least `nev + 15` and room for the block)
    pub ncv: usize,
    /// solve the columns of a block on parallel threads (each thread runs the sequential triangular solve on a group of columns, as the
    /// old complex eigensolver did) when the problem has at least this many unknowns; 0 solves every block on one thread. The library's
    /// own parallel multi-RHS solve is not used (pathologically slow in faer 0.24.4, see `ThreadPolicy`).
    #[serde(default)]
    pub par_solve_min_n: usize,
}

impl Default for EigenOptions {
    fn default() -> Self {
        EigenOptions {
            tol: 1e-10,
            block: 0,
            ncv: 0,
            par_solve_min_n: 0,
        }
    }
}

/// Eigenpairs of `A x = lambda B x` nearest the shift, nearest first.
#[derive(Clone, Debug)]
pub struct Pairs<T: Scalar> {
    pub values: Vec<C64>,
    /// unit norm in the `B` inner product for a Hermitian pencil, unit 2-norm otherwise
    pub vectors: Vec<Vec<T>>,
    /// `|A x - lambda B x| / (|lambda| |x|)`, recomputed from the vectors
    pub residuals: Vec<f64>,
    /// the eigensolver's own relative error estimate of the transformed problem (`|OP x - nu x| / |nu x|`, what `EigenOptions::tol` bounds); the old stack reported this one
    pub errors: Vec<f64>,
    pub converged: bool,
    /// Krylov dimension used
    pub dim: usize,
    pub restarts: usize,
    pub matvecs: usize,
}

/// A projection applied to every operator result (removes a known null space of `A`). It must be a `B`-orthogonal projection.
pub type Projector<'a, T> = &'a dyn Fn(&mut Vec<T>);

/// Default finite restart bound for shift-and-invert Krylov-Schur so large 3D meshes never
/// fall back to `max(100, 2 * n / ncv)` (10,000+ restarts).
const SHIFT_INVERT_MAX_RESTARTS: usize = 200;

/// Dimension threshold up to which small eigenproblems with `nev >= n` or `n < nev + block + 1`
/// automatically fall back to a dense eigensolver (`H2-2`).
const SMALL_DENSE_EIGS_MAX_N: usize = 256;

#[inline]
fn hybrid_pencil_residual(
    r_norm: f64,
    ax_norm: f64,
    bx_norm: f64,
    x_norm: f64,
    lam_abs: f64,
    a_fro: f64,
    b_fro: f64,
) -> f64 {
    let vec_denom = ax_norm + lam_abs * bx_norm;
    let rg_scale = (a_fro + lam_abs * b_fro) * x_norm;
    if vec_denom < 1e-10 * rg_scale {
        r_norm / (rg_scale + 1e-30)
    } else {
        r_norm / (vec_denom + 1e-30)
    }
}

#[inline]
fn hybrid_qep_residual(
    r_norm: f64,
    term_norms: [f64; 3],
    fro_norms: [f64; 3],
    u_norm: f64,
    lam_abs: f64,
) -> f64 {
    let lam2_abs = lam_abs * lam_abs;
    let vec_denom = term_norms[0] + lam_abs * term_norms[1] + lam2_abs * term_norms[2];
    let rg_scale = (fro_norms[0] + lam_abs * fro_norms[1] + lam2_abs * fro_norms[2]) * u_norm;
    if vec_denom < 1e-10 * rg_scale {
        r_norm / (rg_scale + 1e-30)
    } else {
        r_norm / (vec_denom + 1e-300)
    }
}

fn csr_to_dense_c64<T: Scalar>(m: &Csr<T>) -> Dense<C64> {
    let mut out = Dense::<C64>::zeros(m.nrows(), m.ncols());
    for r in 0..m.nrows() {
        let (cols, vals) = m.row(r);
        for (&c, &v) in cols.iter().zip(vals) {
            out[(r, c as usize)] += v.to_c64();
        }
    }
    out
}

fn b_orthonormalize_clusters<T: Scalar>(
    values: &[C64],
    vectors: &mut [Vec<T>],
    b: &Csr<T>,
    char_eig: f64,
) {
    let n = b.nrows();
    let mut bx_i = vec![T::ZERO; n];
    let mut b_imgs: Vec<Vec<T>> = Vec::with_capacity(vectors.len());
    for i in 0..vectors.len() {
        let cluster_tol = 1e-6 * values[i].norm().max(char_eig * 1e-12).max(1e-30);
        for _pass in 0..2 {
            let (head, tail) = vectors.split_at_mut(i);
            let vi = &mut tail[0];
            for j in 0..i {
                if (values[i] - values[j]).norm() <= cluster_tol {
                    let h = dotc(&b_imgs[j], vi);
                    for (dst, &src) in vi.iter_mut().zip(&head[j]) {
                        *dst -= h * src;
                    }
                }
            }
        }
        b.spmv(&vectors[i], &mut bx_i);
        let b_norm_sq = dotc(&vectors[i], &bx_i).re();
        let x_norm = norm2(&vectors[i]);
        if b_norm_sq > 1e-28 * x_norm * x_norm {
            let s = 1.0 / b_norm_sq.sqrt();
            vectors[i].iter_mut().for_each(|v| *v = v.scale(s));
            bx_i.iter_mut().for_each(|v| *v = v.scale(s));
        } else if x_norm > 0.0 {
            let s = 1.0 / x_norm;
            vectors[i].iter_mut().for_each(|v| *v = v.scale(s));
            b.spmv(&vectors[i], &mut bx_i);
        }
        b_imgs.push(bx_i.clone());
    }
}

fn dense_eigs_near<T: FaerScalar>(
    a: &Csr<T>,
    b: &Csr<T>,
    sigma: T,
    nev: usize,
    sym: Symmetry,
) -> Result<Pairs<T>, String> {
    progress::check()?;
    let n = a.nrows();
    let a_fro = a.frobenius();
    let b_fro = b.frobenius();
    let char_eig = a_fro / b_fro.max(1e-30);
    let sigma_c = sigma.to_c64();

    if !T::IS_COMPLEX && sym == Symmetry::Hermitian {
        let a_rm: Vec<f64> = a.to_dense().into_iter().map(|v| v.re()).collect();
        let b_rm: Vec<f64> = b.to_dense().into_iter().map(|v| v.re()).collect();
        if let Ok((vals, vecs)) = super::dense::dense_gen_eigh(&a_rm, &b_rm, n) {
            let mut order: Vec<usize> = (0..vals.len()).filter(|&i| vals[i].is_finite()).collect();
            order.sort_by(|&i, &j| {
                (vals[i] - sigma_c.re)
                    .abs()
                    .total_cmp(&(vals[j] - sigma_c.re).abs())
                    .then_with(|| vals[i].total_cmp(&vals[j]))
            });
            order.truncate(nev);
            let (mut ax, mut bx) = (vec![T::ZERO; n], vec![T::ZERO; n]);
            let mut values = Vec::with_capacity(order.len());
            let mut vectors = Vec::with_capacity(order.len());
            let mut residuals = Vec::with_capacity(order.len());
            for idx in order {
                let lam = C64::new(vals[idx], 0.0);
                let x: Vec<T> = vecs[idx].iter().map(|&v| T::from_f64(v)).collect();
                a.spmv(&x, &mut ax);
                b.spmv(&x, &mut bx);
                let r2: f64 = ax
                    .iter()
                    .zip(&bx)
                    .map(|(p, q)| (p.to_c64() - lam * q.to_c64()).norm_sqr())
                    .sum();
                let res = hybrid_pencil_residual(
                    r2.sqrt(),
                    norm2(&ax),
                    norm2(&bx),
                    norm2(&x),
                    lam.norm(),
                    a_fro,
                    b_fro,
                );
                values.push(lam);
                vectors.push(x);
                residuals.push(res);
            }
            let errors = residuals.clone();
            let converged = values.len() == nev;
            return Ok(Pairs {
                values,
                vectors,
                residuals,
                errors,
                converged,
                dim: n,
                restarts: 0,
                matvecs: 0,
            });
        }
    }

    let da = csr_to_dense_c64(a);
    let db = csr_to_dense_c64(b);
    let (lams, ur) = generalized_eig_c64(&da, &db)
        .map_err(|e| format!("dense generalised eigensolver failed: {e}"))?;
    let mut order: Vec<usize> = (0..n).filter(|&i| lams[i].is_finite()).collect();
    order.sort_by(|&i, &j| {
        (lams[i] - sigma_c)
            .norm()
            .total_cmp(&(lams[j] - sigma_c).norm())
            .then_with(|| lams[i].re.total_cmp(&lams[j].re))
            .then_with(|| lams[i].im.total_cmp(&lams[j].im))
    });
    order.truncate(nev);

    let mut values = Vec::with_capacity(order.len());
    let mut vectors: Vec<Vec<T>> = Vec::with_capacity(order.len());
    for idx in order {
        let lam = if sym == Symmetry::Hermitian {
            C64::new(lams[idx].re, 0.0)
        } else {
            lams[idx]
        };
        let col = ur.col(idx);
        let mut x: Vec<T> = if T::IS_COMPLEX {
            col.iter().map(|z| T::from_parts(z.re, z.im)).collect()
        } else {
            let big = col.iter().copied().fold(C64::ZERO, |m, z| {
                if z.norm_sqr() > m.norm_sqr() {
                    z
                } else {
                    m
                }
            });
            let rot = if big.norm() > 0.0 {
                big.conj() / big.norm()
            } else {
                C64::ONE
            };
            col.iter().map(|&z| T::from_f64((z * rot).re)).collect()
        };
        let xn = norm2(&x);
        if xn > 0.0 {
            x.iter_mut().for_each(|v| *v = v.scale(1.0 / xn));
        }
        values.push(lam);
        vectors.push(x);
    }
    if sym == Symmetry::Hermitian {
        b_orthonormalize_clusters(&values, &mut vectors, b, char_eig);
    }

    let (mut ax, mut bx) = (vec![T::ZERO; n], vec![T::ZERO; n]);
    let mut residuals = Vec::with_capacity(values.len());
    for (lam, x) in values.iter().zip(&vectors) {
        a.spmv(x, &mut ax);
        b.spmv(x, &mut bx);
        let r2: f64 = ax
            .iter()
            .zip(&bx)
            .map(|(p, q)| (p.to_c64() - *lam * q.to_c64()).norm_sqr())
            .sum();
        residuals.push(hybrid_pencil_residual(
            r2.sqrt(),
            norm2(&ax),
            norm2(&bx),
            norm2(x),
            lam.norm(),
            a_fro,
            b_fro,
        ));
    }
    let errors = residuals.clone();
    let converged = values.len() == nev;
    Ok(Pairs {
        values,
        vectors,
        residuals,
        errors,
        converged,
        dim: n,
        restarts: 0,
        matvecs: 0,
    })
}

struct MergedMode<T: Scalar> {
    val: C64,
    vec: Vec<T>,
    res: f64,
    err: f64,
    b_vec: Option<Vec<T>>,
}

#[allow(clippy::too_many_arguments)]
fn merge_pairs_into<T: Scalar>(
    pool: &mut Vec<MergedMode<T>>,
    cand: Pairs<T>,
    a: &Csr<T>,
    b: &Csr<T>,
    a_fro: f64,
    b_fro: f64,
    sym: Symmetry,
    tol: f64,
) {
    let n = a.nrows();
    let char_eig = a_fro / b_fro.max(1e-30);
    let accept_res = (tol * 1e3).max(1e-7);
    let (mut ax, mut bx) = (vec![T::ZERO; n], vec![T::ZERO; n]);

    for (((val, vec), res), err) in cand
        .values
        .into_iter()
        .zip(cand.vectors)
        .zip(cand.residuals)
        .zip(cand.errors)
    {
        if !val.is_finite()
            || !res.is_finite()
            || !(res <= tol || (err <= tol && res <= accept_res))
        {
            continue;
        }
        let cluster_tol = 1e-5 * val.norm().max(char_eig * 1e-12).max(1e-30);
        let mut w = vec.clone();
        let orig_norm = norm2(&w).max(1e-300);
        let mut matched_idx = None;
        for _pass in 0..2 {
            for (idx, m) in pool.iter().enumerate() {
                if (m.val - val).norm() <= cluster_tol {
                    let h = match (&m.b_vec, sym) {
                        (Some(bv), Symmetry::Hermitian) => dotc(bv, &w),
                        _ => dotc(&m.vec, &w),
                    };
                    for (wi, &mi) in w.iter_mut().zip(&m.vec) {
                        *wi -= h * mi;
                    }
                    matched_idx.get_or_insert(idx);
                }
            }
        }
        let rem_ratio = if sym == Symmetry::Hermitian {
            b.spmv(&w, &mut bx);
            let b_sq = dotc(&w, &bx).re().max(0.0);
            b.spmv(&vec, &mut ax);
            let orig_b_sq = dotc(&vec, &ax).re().max(1e-60);
            (b_sq / orig_b_sq).sqrt()
        } else {
            norm2(&w) / orig_norm
        };
        if rem_ratio < 0.15 {
            if let Some(idx) = matched_idx {
                if res < pool[idx].res {
                    let b_vec = if sym == Symmetry::Hermitian {
                        let mut bv = vec![T::ZERO; n];
                        b.spmv(&vec, &mut bv);
                        Some(bv)
                    } else {
                        None
                    };
                    pool[idx] = MergedMode {
                        val,
                        vec,
                        res,
                        err,
                        b_vec,
                    };
                }
            }
            continue;
        }
        // Distinct mode (or linearly independent degenerate partner): normalise `w` and verify residual.
        let b_vec = if sym == Symmetry::Hermitian {
            b.spmv(&w, &mut bx);
            let b_sq = dotc(&w, &bx).re();
            if b_sq <= 0.0 || !b_sq.is_finite() {
                continue;
            }
            let s = 1.0 / b_sq.sqrt();
            w.iter_mut().for_each(|v| *v = v.scale(s));
            bx.iter_mut().for_each(|v| *v = v.scale(s));
            Some(bx.clone())
        } else {
            let wn = norm2(&w);
            if wn <= 0.0 || !wn.is_finite() {
                continue;
            }
            let s = 1.0 / wn;
            w.iter_mut().for_each(|v| *v = v.scale(s));
            None
        };
        a.spmv(&w, &mut ax);
        b.spmv(&w, &mut bx);
        let r2: f64 = ax
            .iter()
            .zip(&bx)
            .map(|(p, q)| (p.to_c64() - val * q.to_c64()).norm_sqr())
            .sum();
        let w_res = hybrid_pencil_residual(
            r2.sqrt(),
            norm2(&ax),
            norm2(&bx),
            norm2(&w),
            val.norm(),
            a_fro,
            b_fro,
        );
        if w_res.is_finite() && w_res <= accept_res {
            pool.push(MergedMode {
                val,
                vec: w,
                res: w_res,
                err,
                b_vec,
            });
        }
    }
}

/// The `nev` eigenpairs of `A x = lambda B x` nearest `sigma` (block Krylov-Schur on the shift-and-invert operator). `sym` says whether
/// the pencil is Hermitian with `B` positive definite and the shift real (then eigenvectors are `B`-orthonormal and the Cholesky
/// factorisation is available through `definiteness`), or general (complex symmetric PML pencils, tilted crystals). Cancels with the
/// error `"cancelled"`.
#[allow(clippy::too_many_arguments)]
pub fn eigs_near<T: FaerScalar>(
    a: &Csr<T>,
    b: &Csr<T>,
    sigma: T,
    nev: usize,
    sym: Symmetry,
    definiteness: Definiteness,
    opts: &EigenOptions,
    project: Option<Projector<'_, T>>,
) -> Result<Pairs<T>, String> {
    eigs_near_capped(a, b, sigma, nev, sym, definiteness, opts, None, project)
}

/// Shift-and-invert Krylov–Schur using [`MixedPrecisionLu`] (`f32`/`c32` LU + GMRES-IR with automatic `f64`/`C64` fallback).
#[allow(clippy::too_many_arguments)]
pub fn eigs_near_mixed<T: LowPrecision>(
    a: &Csr<T>,
    b: &Csr<T>,
    sigma: T,
    nev: usize,
    sym: Symmetry,
    opts: &EigenOptions,
    project: Option<Projector<'_, T>>,
) -> Result<Pairs<T>, String> {
    let n = a.nrows();
    if n == 0 || a.ncols() != n || b.nrows() != n || b.ncols() != n {
        return Err("matrices must be square and of the same non-zero dimension".into());
    }
    if sym == Symmetry::General && !T::IS_COMPLEX {
        return Err(
            "a general pencil needs complex arithmetic (use eigs_real_general_near)".into(),
        );
    }
    let block_init = if opts.block > 0 {
        opts.block
    } else {
        nev.min(8)
    };
    if nev == 0 || ((n > SMALL_DENSE_EIGS_MAX_N || project.is_some()) && nev >= n) {
        return Err("number of eigenvalues must be between 1 and n-1".into());
    }
    if n <= SMALL_DENSE_EIGS_MAX_N
        && project.is_none()
        && (nev >= n || n < nev + block_init + 1 || n < 2 * block_init + 1)
    {
        return dense_eigs_near(a, b, sigma, nev, sym);
    }
    progress::check()?;
    let _stage = progress::stage(format!(
        "mixed-precision shift-and-invert Krylov-Schur eigensolver ({nev} modes, {n} unknowns)"
    ));
    let mut fac = MixedPrecisionLu::new(a, Some(b))
        .map_err(|e| format!("mixed-precision sparse factorisation failed: {e}"))?;
    let a_fro = a.frobenius();
    let b_fro = b.frobenius();
    let char_eig = a_fro / b_fro.max(1e-30);
    let can_detune = sigma.modulus() > 1e-12 * char_eig;
    let factor_res = {
        let kind = if T::IS_COMPLEX { "complex " } else { "" };
        let _f = progress::stage(format!(
            "factorising the {kind}shifted matrix ({n} unknowns, f32+IR); this cannot be interrupted"
        ));
        crate::par::on_factor_pool(|| fac.set_shift(sigma))
    };
    let (p0_opt, need_detune) = match factor_res {
        Ok(()) => {
            progress::check()?;
            match eigs_near_with_solver_diag(
                a, b, a_fro, b_fro, sigma, nev, sym, opts, None, project, &fac,
            ) {
                Ok((p0, ratio_outlier)) => {
                    let sigma_hit = p0.values.first().is_some_and(|&v0| {
                        (v0 - sigma.to_c64()).norm() <= 1e-7 * v0.norm().max(char_eig).max(1e-30)
                    });
                    let detune = !p0.converged
                        && p0.values.len() < nev
                        && (ratio_outlier || sigma_hit)
                        && can_detune;
                    if !detune {
                        return Ok(p0);
                    }
                    (Some(p0), true)
                }
                Err(e) if can_detune && e.to_ascii_lowercase().contains("singular") => (None, true),
                Err(e) => return Err(e),
            }
        }
        Err(SolverError::Cancelled) => return Err(progress::CANCELLED.into()),
        Err(SolverError::Singular) if can_detune => (None, true),
        Err(e) => return Err(format!("mixed-precision sparse factorisation failed: {e}")),
    };
    debug_assert!(need_detune);
    detune_and_merge_eigs(
        a,
        b,
        a_fro,
        b_fro,
        sigma,
        nev,
        sym,
        opts,
        None,
        project,
        p0_opt,
        &mut fac,
        |_, s_try| s_try,
    )
}

#[allow(clippy::too_many_arguments)]
fn validate_or_dense_eigs<T: FaerScalar>(
    a: &Csr<T>,
    b: &Csr<T>,
    sigma: T,
    nev: usize,
    sym: Symmetry,
    opts: &EigenOptions,
    project: Option<Projector<'_, T>>,
) -> Result<Option<Pairs<T>>, String> {
    let n = a.nrows();
    if n == 0 || a.ncols() != n || b.nrows() != n || b.ncols() != n {
        return Err("matrices must be square and of the same non-zero dimension".into());
    }
    if sym == Symmetry::General && !T::IS_COMPLEX {
        return Err(
            "a general pencil needs complex arithmetic (use eigs_real_general_near)".into(),
        );
    }
    let block_init = if opts.block > 0 {
        opts.block
    } else {
        nev.min(8)
    };
    if nev == 0 || ((n > SMALL_DENSE_EIGS_MAX_N || project.is_some()) && nev >= n) {
        return Err("number of eigenvalues must be between 1 and n-1".into());
    }
    if n <= SMALL_DENSE_EIGS_MAX_N
        && project.is_none()
        && (nev >= n || n < nev + block_init + 1 || n < 2 * block_init + 1)
    {
        return dense_eigs_near(a, b, sigma, nev, sym).map(Some);
    }
    Ok(None)
}

#[allow(clippy::too_many_arguments)]
fn eigs_near_with_solver_inner<T: FaerScalar, S: ShiftedSolver<T> + Send + Sync>(
    a: &Csr<T>,
    b: &Csr<T>,
    sigma: T,
    nev: usize,
    sym: Symmetry,
    opts: &EigenOptions,
    max_dim: Option<usize>,
    project: Option<Projector<'_, T>>,
    fac: &mut S,
    effective_sigma_of: impl Fn(&S, T) -> T,
    diagnostics_of: impl Fn(&S) -> Option<crate::linalg::direct::FactorDiagnostics>,
) -> Result<Pairs<T>, String> {
    let n = a.nrows();
    let a_fro = a.frobenius();
    let b_fro = b.frobenius();
    let char_eig = a_fro / b_fro.max(1e-30);
    let can_detune = sigma.modulus() > 1e-12 * char_eig;
    let factor_res = {
        let kind = if T::IS_COMPLEX { "complex " } else { "" };
        let _f = progress::stage(format!(
            "factorising the {kind}shifted matrix ({n} unknowns); this cannot be interrupted"
        ));
        crate::par::on_factor_pool(|| fac.set_shift(sigma))
    };
    let p0_opt = match factor_res {
        Ok(()) => {
            let effective_sigma = effective_sigma_of(fac, sigma);
            let mut had_perturbation = false;
            if let Some(diag) = diagnostics_of(fac) {
                let shift_delta = diag.shift_perturbation_re.hypot(diag.shift_perturbation_im);
                if shift_delta > 1e-3 * sigma.modulus().max(1.0) {
                    let _w = progress::stage(format!(
                        "shift-and-invert perturbed search shift by {shift_delta:.3e} due to near-singular pencil"
                    ));
                }
                had_perturbation = diag.has_shift_perturbation();
            }
            progress::check()?;
            let (mut p0, ratio_outlier) = eigs_near_with_solver_diag(
                a,
                b,
                a_fro,
                b_fro,
                effective_sigma,
                nev,
                sym,
                opts,
                max_dim,
                project,
                fac,
            )?;
            let sigma_hit = p0.values.first().is_some_and(|&v0| {
                (v0 - sigma.to_c64()).norm() <= 1e-7 * v0.norm().max(char_eig).max(1e-30)
            });
            let need_detune = !p0.converged
                && p0.values.len() < nev
                && (ratio_outlier || sigma_hit || had_perturbation)
                && can_detune;
            if !need_detune {
                if had_perturbation && p0.values.len() > 1 {
                    sort_pairs_by_sigma(&mut p0, sigma.to_c64());
                }
                return Ok(p0);
            }
            Some(p0)
        }
        Err(SolverError::Cancelled) => return Err(progress::CANCELLED.into()),
        Err(SolverError::Singular) if can_detune => None,
        Err(e) => {
            return Err(crate::linalg::direct::format_factor_error(
                "sparse factorisation failed at the search shift",
                e,
                a.nrows(),
                a.nnz(),
                fac.last_oom_detail(),
            ))
        }
    };
    detune_and_merge_eigs(
        a,
        b,
        a_fro,
        b_fro,
        sigma,
        nev,
        sym,
        opts,
        max_dim,
        project,
        p0_opt,
        fac,
        effective_sigma_of,
    )
}

/// Shift-and-invert Krylov-Schur using a caller-supplied [`ShiftedSolver`] (for example static
/// condensation on high-order `hp` discretisations).
#[allow(clippy::too_many_arguments)]
pub fn eigs_near_with_solver<T: FaerScalar, S: ShiftedSolver<T> + Send + Sync>(
    a: &Csr<T>,
    b: &Csr<T>,
    sigma: T,
    nev: usize,
    sym: Symmetry,
    opts: &EigenOptions,
    max_dim: Option<usize>,
    project: Option<Projector<'_, T>>,
    fac: &mut S,
) -> Result<Pairs<T>, String> {
    if let Some(p) = validate_or_dense_eigs(a, b, sigma, nev, sym, opts, project)? {
        return Ok(p);
    }
    progress::check()?;
    let n = a.nrows();
    let _stage = progress::stage(format!(
        "shift-and-invert Krylov-Schur eigensolver ({nev} modes, {n} unknowns)"
    ));
    eigs_near_with_solver_inner(
        a,
        b,
        sigma,
        nev,
        sym,
        opts,
        max_dim,
        project,
        fac,
        |_, s_try| s_try,
        |_| None,
    )
}

#[allow(clippy::too_many_arguments)]
fn eigs_near_capped<T: FaerScalar>(
    a: &Csr<T>,
    b: &Csr<T>,
    sigma: T,
    nev: usize,
    sym: Symmetry,
    definiteness: Definiteness,
    opts: &EigenOptions,
    max_dim: Option<usize>,
    project: Option<Projector<'_, T>>,
) -> Result<Pairs<T>, String> {
    if let Some(p) = validate_or_dense_eigs(a, b, sigma, nev, sym, opts, project)? {
        return Ok(p);
    }
    progress::check()?;
    let n = a.nrows();
    let _stage = progress::stage(format!(
        "shift-and-invert Krylov-Schur eigensolver ({nev} modes, {n} unknowns)"
    ));
    let mut fac = ShiftedFactorization::new(a, Some(b), definiteness)
        .map_err(|e| format!("sparse factorisation failed: {e}"))?;
    fac.ordering = fill_ordering(n);
    fac.recovery = SingularRecovery::PerturbShift;
    fac.accept_perturbed_shift = true;
    eigs_near_with_solver_inner(
        a,
        b,
        sigma,
        nev,
        sym,
        opts,
        max_dim,
        project,
        &mut fac,
        |f, _| f.factor_sigma(),
        |f| Some(f.diagnostics()),
    )
}

fn sort_pairs_by_sigma<T: Scalar>(p: &mut Pairs<T>, sigma_c: C64) {
    let mut order: Vec<usize> = (0..p.values.len()).collect();
    order.sort_by(|&i, &j| {
        (p.values[i] - sigma_c)
            .norm()
            .total_cmp(&(p.values[j] - sigma_c).norm())
            .then_with(|| i.cmp(&j))
    });
    if order.iter().enumerate().all(|(k, &idx)| k == idx) {
        return;
    }
    p.values = order.iter().map(|&i| p.values[i]).collect();
    p.residuals = order.iter().map(|&i| p.residuals[i]).collect();
    p.errors = order.iter().map(|&i| p.errors[i]).collect();
    let old_vecs = std::mem::take(&mut p.vectors);
    let mut indexed: Vec<Option<Vec<T>>> = old_vecs.into_iter().map(Some).collect();
    p.vectors = order
        .into_iter()
        .map(|i| indexed[i].take().unwrap())
        .collect();
}

#[allow(clippy::too_many_arguments)]
fn detune_and_merge_eigs<T: FaerScalar, S: ShiftedSolver<T> + Send + Sync>(
    a: &Csr<T>,
    b: &Csr<T>,
    a_fro: f64,
    b_fro: f64,
    orig_sigma: T,
    nev: usize,
    sym: Symmetry,
    opts: &EigenOptions,
    max_dim: Option<usize>,
    project: Option<Projector<'_, T>>,
    p0_opt: Option<Pairs<T>>,
    fac: &mut S,
    effective_sigma_of: impl Fn(&S, T) -> T,
) -> Result<Pairs<T>, String> {
    let n = a.nrows();
    let nev_eff = (nev + 2).min(n.saturating_sub(2)).max(nev);
    let mut pool: Vec<MergedMode<T>> = Vec::new();
    let (mut total_restarts, mut total_matvecs, mut last_dim) = (0usize, 0usize, 0usize);
    let had_p0 = p0_opt.is_some();
    if let Some(p0) = p0_opt {
        total_restarts += p0.restarts;
        total_matvecs += p0.matvecs;
        last_dim = p0.dim;
        merge_pairs_into(&mut pool, p0, a, b, a_fro, b_fro, sym, opts.tol);
    }

    let s1 = orig_sigma.scale(1.0 - 1e-6);
    let s2 = orig_sigma.scale(1.0 - 1e-4);
    let s3 = if T::IS_COMPLEX && sym == Symmetry::General {
        orig_sigma + T::from_parts(0.0, 1e-5 * orig_sigma.modulus())
    } else {
        orig_sigma.scale(1.0 + 1e-4)
    };

    let mut any_factor_ok = had_p0;
    for s_try in [s1, s2, s3] {
        progress::check()?;
        let eff_s = match crate::par::on_factor_pool(|| fac.set_shift(s_try)) {
            Ok(()) => {
                any_factor_ok = true;
                effective_sigma_of(fac, s_try)
            }
            Err(SolverError::Cancelled) => return Err(progress::CANCELLED.into()),
            Err(SolverError::OutOfMemory) => {
                return Err(crate::linalg::direct::format_factor_error(
                    "sparse factorisation failed at the search shift",
                    SolverError::OutOfMemory,
                    a.nrows(),
                    a.nnz(),
                    fac.last_oom_detail(),
                ));
            }
            Err(_) => continue,
        };
        progress::check()?;
        let (p_try, _) = eigs_near_with_solver_diag(
            a, b, a_fro, b_fro, eff_s, nev_eff, sym, opts, max_dim, project, fac,
        )?;
        let try_conv = p_try.converged;
        total_restarts += p_try.restarts;
        total_matvecs += p_try.matvecs;
        last_dim = p_try.dim;
        merge_pairs_into(&mut pool, p_try, a, b, a_fro, b_fro, sym, opts.tol);
        if pool.len() >= nev && (try_conv || pool.iter().all(|m| m.res <= opts.tol)) {
            break;
        }
    }

    if !any_factor_ok && pool.is_empty() {
        return Err(crate::linalg::direct::format_factor_error(
            "sparse factorisation failed at the search shift",
            SolverError::Singular,
            a.nrows(),
            a.nnz(),
            fac.last_oom_detail(),
        ));
    }

    let orig_c = orig_sigma.to_c64();
    pool.sort_by(|a_m, b_m| {
        (a_m.val - orig_c)
            .norm()
            .total_cmp(&(b_m.val - orig_c).norm())
            .then_with(|| a_m.val.re.total_cmp(&b_m.val.re))
            .then_with(|| a_m.val.im.total_cmp(&b_m.val.im))
    });
    pool.truncate(nev);

    let accept_res = (opts.tol * 1e3).max(1e-7);
    let converged = pool.len() == nev
        && pool.iter().all(|m| {
            m.res.is_finite() && (m.res <= opts.tol || (m.err <= opts.tol && m.res <= accept_res))
        });
    let mut values = Vec::with_capacity(pool.len());
    let mut vectors = Vec::with_capacity(pool.len());
    let mut residuals = Vec::with_capacity(pool.len());
    let mut errors = Vec::with_capacity(pool.len());
    for m in pool {
        values.push(m.val);
        vectors.push(m.vec);
        residuals.push(m.res);
        errors.push(m.err);
    }
    Ok(Pairs {
        values,
        vectors,
        residuals,
        errors,
        converged,
        dim: last_dim,
        restarts: total_restarts,
        matvecs: total_matvecs,
    })
}

#[allow(clippy::too_many_arguments)]
fn eval_linear_pairs<T: FaerScalar>(
    a: &Csr<T>,
    b: &Csr<T>,
    a_fro: f64,
    b_fro: f64,
    effective_sigma: T,
    nev: usize,
    tol: f64,
    res: &EigenResult<T>,
) -> (Pairs<T>, bool) {
    let n = a.nrows();
    let s = effective_sigma.to_c64();
    let mut th_norms: Vec<f64> = res
        .values
        .iter()
        .map(|v| v.norm())
        .filter(|x| x.is_finite())
        .collect();
    th_norms.sort_by(|x, y| y.total_cmp(x));
    let th_max = th_norms.first().copied().unwrap_or(0.0);
    let th_next = th_norms.get(1).copied().unwrap_or(0.0);
    let char_eig = a_fro / b_fro.max(1e-30);
    let ratio_outlier = (th_next > 0.0 && th_max / th_next > 1e8)
        || (th_norms.len() == 1 && th_max * char_eig.max(1.0) > 1e8);

    let th_cutoff = 1e-15 * th_max;
    let (mut ax, mut bx) = (vec![T::ZERO; n], vec![T::ZERO; n]);
    let mut values = Vec::with_capacity(res.values.len());
    let mut residuals = Vec::with_capacity(res.values.len());
    let mut errors = Vec::with_capacity(res.values.len());
    let mut vectors = Vec::with_capacity(res.values.len());
    for (i, &th) in res.values.iter().enumerate() {
        if th.norm() == 0.0 || th.norm() < th_cutoff {
            continue;
        }
        let lam = s + C64::ONE / th;
        if !lam.is_finite() {
            continue;
        }
        let x = res.vectors.col(i);
        a.spmv(x, &mut ax);
        b.spmv(x, &mut bx);
        let r2: f64 = ax
            .iter()
            .zip(&bx)
            .map(|(p, q)| (p.to_c64() - lam * q.to_c64()).norm_sqr())
            .sum();
        let res_i = hybrid_pencil_residual(
            r2.sqrt(),
            norm2(&ax),
            norm2(&bx),
            norm2(x),
            lam.norm(),
            a_fro,
            b_fro,
        );
        let err_i = res.errors.get(i).copied().unwrap_or(0.0);
        if res.reason != EpsReason::Converged && err_i >= tol && res_i > tol {
            continue;
        }
        values.push(lam);
        residuals.push(res_i);
        errors.push(err_i);
        vectors.push(x.to_vec());
    }

    let all_res_tol = values.len() >= nev
        && residuals
            .iter()
            .take(nev)
            .all(|&r| r.is_finite() && r <= tol);
    let eps_conv_ok = res.reason == EpsReason::Converged
        && values.len() >= nev
        && residuals
            .iter()
            .take(nev)
            .all(|&r| r.is_finite() && r <= (tol * 1e4).max(1e-5));
    let converged = values.len() >= nev && (all_res_tol || eps_conv_ok);
    if res.reason != EpsReason::Converged && converged && values.len() > nev {
        values.truncate(nev);
        vectors.truncate(nev);
        residuals.truncate(nev);
        errors.truncate(nev);
    }
    (
        Pairs {
            values,
            vectors,
            residuals,
            errors,
            converged,
            dim: res.ncv,
            restarts: res.iterations,
            matvecs: res.matvecs,
        },
        ratio_outlier,
    )
}

#[allow(clippy::too_many_arguments)]
fn eigs_near_with_solver_diag<T: FaerScalar>(
    a: &Csr<T>,
    b: &Csr<T>,
    a_fro: f64,
    b_fro: f64,
    effective_sigma: T,
    nev: usize,
    sym: Symmetry,
    opts: &EigenOptions,
    max_dim: Option<usize>,
    project: Option<Projector<'_, T>>,
    fac: &(dyn ShiftedSolver<T> + Sync),
) -> Result<(Pairs<T>, bool), String> {
    let n = a.nrows();
    let block = if opts.block > 0 {
        opts.block
    } else {
        nev.min(8)
    };
    // a warm start (P5b): the modes of the previous solve of a sweep are the start block, all of them, so the block holds at least `nev` columns
    let ticket = crate::warm::begin("shift_invert", n, nev);
    let warm_start: Option<Vec<T>> = ticket.as_ref().and_then(|t| t.start_columns::<T>());
    let mut block = if warm_start.is_some() {
        block.max(nev)
    } else {
        block
    };
    // Shrink block size when `n < nev + block + 1` or `n < 2 * block + 1` (e.g. `n > 256` or with an external projector).
    if n < nev + block + 1 || n < 2 * block + 1 {
        block = 1;
    }
    if let Some(cap) = max_dim.filter(|&c| c > 0) {
        if cap < block + 1 {
            block = 1;
        }
    }
    let kind = match sym {
        Symmetry::Hermitian => Kind::Hermitian,
        Symmetry::General => Kind::General,
    };
    let default_ncv = (2 * nev).max(nev + 15).max(nev + 5 * block);
    let ncv = match (opts.ncv, max_dim) {
        (c, _) if c > 0 => Some(c),
        (_, Some(cap)) if cap > 0 => Some(default_ncv.min(cap)),
        _ => None,
    };
    let eps = EpsOptions {
        which: Which::LargestMagnitude,
        tol: opts.tol,
        block_size: block,
        ncv,
        max_it: Some(SHIFT_INVERT_MAX_RESTARTS),
        nev,
        original_shift: Some(effective_sigma.to_c64()),
        ..match kind {
            Kind::Hermitian => EpsOptions::hermitian(nev),
            Kind::General => EpsOptions::general(nev),
        }
    };
    let op = Guarded {
        inner: ParShiftInvert {
            fac,
            b,
            min_n: opts.par_solve_min_n,
            err_slot: Mutex::new(None),
        },
        project,
        _t: std::marker::PhantomData,
    };
    let weight: Option<&dyn LinearOperator<T>> = if sym == Symmetry::Hermitian {
        Some(b)
    } else {
        None
    };
    let res = match catch_unwind(AssertUnwindSafe(|| {
        krylov_schur(&op, weight, warm_start.as_deref(), &eps)
    })) {
        Ok(Ok(r)) => r,
        Ok(Err(EpsError::Cancelled)) | Ok(Err(EpsError::Solver(SolverError::Cancelled))) => {
            return Err(progress::CANCELLED.into());
        }
        Ok(Err(EpsError::Solver(e))) => {
            return Err(format!(
                "shifted linear solve failed during eigensolve: {e}"
            ))
        }
        Ok(Err(EpsError::Operator(m))) => {
            return Err(format!(
                "shift-and-invert eigensolver failed ({m}); adjust f_search or try solver='ams_jd'"
            ))
        }
        Ok(Err(e)) => return Err(format!("the eigensolver failed: {e}")),
        Err(payload) if payload.is::<CancelUnwind>() => return Err(progress::CANCELLED.into()),
        Err(payload) => match payload.downcast::<SolverUnwind>() {
            Ok(su) => match su.0 {
                SolverError::Cancelled => return Err(progress::CANCELLED.into()),
                other => {
                    return Err(format!(
                        "shifted linear solve failed during eigensolve: {other}"
                    ))
                }
            },
            Err(payload) => {
                if let Some(err) = op.inner.take_error() {
                    if err == SolverError::Cancelled {
                        return Err(progress::CANCELLED.into());
                    }
                    return Err(format!(
                        "shifted linear solve failed during eigensolve: {err}"
                    ));
                }
                resume_unwind(payload)
            }
        },
    };
    if let Some(err) = op.inner.take_error() {
        if err == SolverError::Cancelled {
            return Err(progress::CANCELLED.into());
        }
        return Err(format!(
            "shifted linear solve failed during eigensolve: {err}"
        ));
    }

    let (pairs, ratio_outlier) =
        eval_linear_pairs(a, b, a_fro, b_fro, effective_sigma, nev, opts.tol, &res);
    if let Some(t) = ticket {
        if pairs.converged {
            t.finish(pairs.vectors.iter().map(Vec::as_slice), res.iterations);
        }
    }
    Ok((pairs, ratio_outlier))
}

/// Real eigenpairs of a pencil with real, non-symmetric matrices (the 2D waveguide modes): the real eigenvalues nearest the real
/// shift, with real vectors. The library takes the pencil as complex; complex eigenvalues (conjugate pairs, not physical modes of the
/// formulation) are skipped, and the Krylov-Schur run asks for a few more pairs so that `nev` real ones remain.
pub fn eigs_real_general_near(
    a: &Csr<f64>,
    b: &Csr<f64>,
    sigma: f64,
    nev: usize,
    opts: &EigenOptions,
) -> Result<Pairs<f64>, String> {
    let n = a.nrows();
    if n == 0 || a.ncols() != n || b.nrows() != n || b.ncols() != n {
        return Err("matrices must be square and of the same non-zero dimension".into());
    }
    if nev == 0 || (n > SMALL_DENSE_EIGS_MAX_N && nev >= n) {
        return Err("number of eigenvalues must be between 1 and n-1".into());
    }
    let a_fro = a.frobenius();
    let b_fro = b.frobenius();
    let block_init = if opts.block > 0 {
        opts.block
    } else {
        nev.min(8)
    };
    if n <= SMALL_DENSE_EIGS_MAX_N
        && (nev >= n || n < nev + block_init + 1 || n < 2 * block_init + 1)
    {
        progress::check()?;
        let da = csr_to_dense_c64(a);
        let db = csr_to_dense_c64(b);
        let (lams, ur) = generalized_eig_c64(&da, &db)
            .map_err(|e| format!("dense generalised eigensolver failed: {e}"))?;
        let mut real_idx: Vec<usize> = (0..n)
            .filter(|&i| {
                lams[i].is_finite() && lams[i].im.abs() <= 1e-8 * lams[i].re.abs().max(1e-300)
            })
            .collect();
        real_idx.sort_by(|&i, &j| {
            (lams[i].re - sigma)
                .abs()
                .total_cmp(&(lams[j].re - sigma).abs())
                .then_with(|| lams[i].re.total_cmp(&lams[j].re))
        });
        real_idx.truncate(nev);
        if real_idx.is_empty() {
            return Err("no real eigenvalue was found near the shift".into());
        }
        let (mut rax, mut rbx) = (vec![0.0; n], vec![0.0; n]);
        let mut out = Pairs {
            values: Vec::with_capacity(real_idx.len()),
            vectors: Vec::with_capacity(real_idx.len()),
            residuals: Vec::with_capacity(real_idx.len()),
            errors: Vec::with_capacity(real_idx.len()),
            converged: real_idx.len() == nev,
            dim: n,
            restarts: 0,
            matvecs: 0,
        };
        for idx in real_idx {
            let col = ur.col(idx);
            let big = col.iter().copied().fold(C64::ZERO, |m, z| {
                if z.norm_sqr() > m.norm_sqr() {
                    z
                } else {
                    m
                }
            });
            let rot = if big.norm() > 0.0 {
                big.conj() / big.norm()
            } else {
                C64::ONE
            };
            let mut x: Vec<f64> = col.iter().map(|&z| (z * rot).re).collect();
            let xn = norm2(&x);
            if xn > 0.0 {
                x.iter_mut().for_each(|t| *t /= xn);
            }
            let lam_re = lams[idx].re;
            a.spmv(&x, &mut rax);
            b.spmv(&x, &mut rbx);
            let rr2: f64 = rax
                .iter()
                .zip(&rbx)
                .map(|(&ai, &bi)| (ai - lam_re * bi).powi(2))
                .sum();
            let real_res = hybrid_pencil_residual(
                rr2.sqrt(),
                norm2(&rax),
                norm2(&rbx),
                norm2(&x),
                lam_re.abs(),
                a_fro,
                b_fro,
            );
            out.values.push(C64::new(lam_re, 0.0));
            out.vectors.push(x);
            out.residuals.push(real_res);
            out.errors.push(real_res);
        }
        return Ok(out);
    }
    let (ac, bc) = (a.to_complex(), b.to_complex());
    let (mut rax, mut rbx) = (vec![0.0; n], vec![0.0; n]);
    let mut ask = nev + 4;
    let max_ask = if n <= SMALL_DENSE_EIGS_MAX_N {
        n
    } else {
        n - 1
    };
    loop {
        let ask_now = ask.min(max_ask);
        let p = eigs_near(
            &ac,
            &bc,
            C64::new(sigma, 0.0),
            ask_now,
            Symmetry::General,
            Definiteness::General,
            opts,
            None,
        )?;
        if std::env::var_os("NYX_DEBUG_EIG").is_some() {
            eprintln!(
                "sigma {sigma:e} ask {ask_now} conv {} values {:?}",
                p.converged,
                p.values.iter().take(8).collect::<Vec<_>>()
            );
        }
        let mut out = Pairs {
            values: vec![],
            vectors: vec![],
            residuals: vec![],
            errors: vec![],
            converged: p.converged,
            dim: p.dim,
            restarts: p.restarts,
            matvecs: p.matvecs,
        };
        for (i, &lam) in p.values.iter().enumerate() {
            if lam.im.abs() > 1e-8 * lam.re.abs().max(1e-300) {
                continue;
            }
            // the real eigenvector: rotate the phase so that the largest entry is real, then drop the (tiny) imaginary part
            let big = p.vectors[i]
                .iter()
                .copied()
                .fold(C64::new(0.0, 0.0), |m, z| {
                    if z.norm_sqr() > m.norm_sqr() {
                        z
                    } else {
                        m
                    }
                });
            let rot = if big.norm() > 0.0 {
                big.conj() / big.norm()
            } else {
                C64::ONE
            };
            let mut x: Vec<f64> = p.vectors[i].iter().map(|z| (z * rot).re).collect();
            let xn = norm2(&x);
            if xn > 0.0 {
                x.iter_mut().for_each(|t| *t /= xn);
            }
            let lam_re = lam.re;
            a.spmv(&x, &mut rax);
            b.spmv(&x, &mut rbx);
            let rr2: f64 = rax
                .iter()
                .zip(&rbx)
                .map(|(&ai, &bi)| (ai - lam_re * bi).powi(2))
                .sum();
            let real_res = hybrid_pencil_residual(
                rr2.sqrt(),
                norm2(&rax),
                norm2(&rbx),
                norm2(&x),
                lam_re.abs(),
                a_fro,
                b_fro,
            );
            out.values.push(C64::new(lam_re, 0.0));
            out.vectors.push(x);
            out.residuals.push(real_res);
            out.errors.push(p.errors.get(i).copied().unwrap_or(0.0));
            if out.values.len() == nev {
                break;
            }
        }
        if out.values.len() == nev {
            return Ok(out);
        }
        if ask_now >= max_ask || ask > 8 * nev + 32 {
            out.converged = false;
            return if out.values.is_empty() {
                Err("no real eigenvalue was found near the shift".into())
            } else {
                Ok(out)
            };
        }
        ask *= 2;
    }
}

/// Start of the error text returned when the LOBPCG stall guard gives up (the caller falls back to a factorisation).
pub const STALLED: &str = "LOBPCG stalled";

/// Eigensolver tolerance override for experiments on the tolerance rule (gate G2): `NYX_EIG_TOL=1e-12` replaces the tolerance every
/// kernel asks for. Not set: each kernel keeps its own (1e-9 to 1e-11).
fn tol_override() -> Option<f64> {
    use std::sync::OnceLock;
    static T: OnceLock<Option<f64>> = OnceLock::new();
    *T.get_or_init(|| {
        std::env::var("NYX_EIG_TOL")
            .ok()
            .and_then(|v| v.trim().parse::<f64>().ok())
            .filter(|t| *t > 0.0)
    })
}

fn opts_of(tol: f64, block: usize) -> EigenOptions {
    EigenOptions {
        tol: tol_override().unwrap_or(tol),
        block,
        ncv: 0,
        par_solve_min_n: par_solve_min_n(),
    }
}

/// Column-parallel triangular-solve threshold for shift-and-invert blocks (`NYX_PAR_SOLVE_MIN_N=<n>`,
/// default `5000`; `0` forces sequential block solves for benchmarking).
fn par_solve_min_n() -> usize {
    use std::sync::OnceLock;
    static N: OnceLock<usize> = OnceLock::new();
    *N.get_or_init(|| {
        std::env::var("NYX_PAR_SOLVE_MIN_N")
            .ok()
            .and_then(|v| v.trim().parse::<usize>().ok())
            .unwrap_or(5000)
    })
}

fn real_pairs(p: Pairs<f64>) -> EigPairs {
    EigPairs {
        values: p.values.iter().map(|z| z.re).collect(),
        vectors: p.vectors,
        residuals: p.residuals,
        dim: p.dim,
        restarts: p.restarts,
        matvecs: p.matvecs,
        converged: p.converged,
        complex_found: false,
    }
}

/// Real symmetric pencil `A x = lambda M x` solved with a caller-supplied [`ShiftedSolver`]
/// (for example static condensation on high-order `hp` discretisations).
#[allow(clippy::too_many_arguments)]
pub fn eigs_sym_with_solver<S: ShiftedSolver<f64> + Send + Sync>(
    a: &RCsr,
    m: &RCsr,
    sigma: f64,
    nev: usize,
    sym: Symmetry,
    opts: &EigOpts,
    project: Option<Projector<'_, f64>>,
    fac: &mut S,
) -> Result<EigPairs, String> {
    let p = eigs_near_with_solver(
        a,
        m,
        sigma,
        nev,
        sym,
        &opts_of(opts.tol, opts.block),
        None,
        project,
        fac,
    )?;
    Ok(real_pairs(p))
}

/// Real symmetric pencil `A x = lambda M x` with `M` positive definite, eigenvalues nearest `sigma`;
/// tries Cholesky first and falls back to `LBL^H`/LU if `A - sigma M` is indefinite. `project` removes a known null space from every operator result.
pub fn eigs_sym(
    a: &RCsr,
    m: &RCsr,
    sigma: f64,
    nev: usize,
    opts: &EigOpts,
    project: Option<Projector<f64>>,
) -> Result<EigPairs, String> {
    let p = eigs_near(
        a,
        m,
        sigma,
        nev,
        Symmetry::Hermitian,
        Definiteness::PositiveDefinite,
        &opts_of(opts.tol, opts.block),
        project,
    )?;
    Ok(real_pairs(p))
}

/// Like [`eigs_sym`] for an indefinite `A - sigma M` (always LU).
pub fn eigs_sym_indefinite(
    a: &RCsr,
    m: &RCsr,
    sigma: f64,
    nev: usize,
    opts: &EigOpts,
    project: Option<Projector<f64>>,
) -> Result<EigPairs, String> {
    let p = eigs_near(
        a,
        m,
        sigma,
        nev,
        Symmetry::Hermitian,
        Definiteness::General,
        &opts_of(opts.tol, opts.block),
        project,
    )?;
    Ok(real_pairs(p))
}

/// Mixed-precision (`f32` LU + GMRES-IR) variant of [`eigs_sym_indefinite`].
pub fn eigs_sym_indefinite_mixed(
    a: &RCsr,
    m: &RCsr,
    sigma: f64,
    nev: usize,
    opts: &EigOpts,
    project: Option<Projector<f64>>,
) -> Result<EigPairs, String> {
    let p = eigs_near_mixed(
        a,
        m,
        sigma,
        nev,
        Symmetry::Hermitian,
        &opts_of(opts.tol, opts.block),
        project,
    )?;
    Ok(real_pairs(p))
}

/// Real eigenvalues and real vectors of a real non-symmetric pencil (2D waveguide modes), in real arithmetic
/// (see `arnoldi_real` for why the complex Krylov-Schur is not used here).
pub fn eigs_general(
    a: &RCsr,
    b: &RCsr,
    sigma: f64,
    nev: usize,
    opts: &EigOpts,
) -> Result<EigPairs, String> {
    crate::linalg::arnoldi_real::eigs_general(a, b, sigma, nev, opts)
}

/// Eigenpairs of a complex pencil.
#[derive(Clone, Debug)]
pub struct CEigPairs {
    pub values: Vec<C64>,
    pub vectors: Vec<Vec<C64>>,
    /// original-pencil relative residuals `||Ax - lambda Bx||_2 / (||Ax||_2 + |lambda| ||Bx||_2 + 1e-30)`
    pub residuals: Vec<f64>,
    pub dim: usize,
    pub restarts: usize,
    pub matvecs: usize,
    pub converged: bool,
}

/// Complex pencil solved with a caller-supplied [`ShiftedSolver`] (for example static
/// condensation on high-order `hp` discretisations); `project` as in [`eigs_sym`].
#[allow(clippy::too_many_arguments)]
pub fn eigs_complex_projected_with_solver<S: ShiftedSolver<C64> + Send + Sync>(
    a: &CCsr,
    b: &CCsr,
    sigma: C64,
    nev: usize,
    tol: f64,
    max_dim: usize,
    project: Option<Projector<'_, C64>>,
    fac: &mut S,
) -> Result<CEigPairs, String> {
    let opts = opts_of(tol, 0);
    let p = eigs_near_with_solver(
        a,
        b,
        sigma,
        nev,
        Symmetry::General,
        &opts,
        (max_dim > 0).then_some(max_dim),
        project,
        fac,
    )?;
    Ok(CEigPairs {
        values: p.values,
        vectors: p.vectors,
        residuals: p.residuals,
        dim: p.dim,
        restarts: p.restarts,
        matvecs: p.matvecs,
        converged: p.converged,
    })
}

/// Complex pencil (PML, tilted crystals, Floquet phases), nearest the complex shift; `project` as in [`eigs_sym`].
pub fn eigs_complex_projected(
    a: &CCsr,
    b: &CCsr,
    sigma: C64,
    nev: usize,
    tol: f64,
    max_dim: usize,
    project: Option<Projector<C64>>,
) -> Result<CEigPairs, String> {
    let opts = opts_of(tol, 0);
    let p = eigs_near_capped(
        a,
        b,
        sigma,
        nev,
        Symmetry::General,
        Definiteness::General,
        &opts,
        (max_dim > 0).then_some(max_dim),
        project,
    )?;
    Ok(CEigPairs {
        values: p.values,
        vectors: p.vectors,
        residuals: p.residuals,
        dim: p.dim,
        restarts: p.restarts,
        matvecs: p.matvecs,
        converged: p.converged,
    })
}

/// Mixed-precision (`c32` LU + GMRES-IR) variant of [`eigs_complex_projected`].
pub fn eigs_complex_projected_mixed(
    a: &CCsr,
    b: &CCsr,
    sigma: C64,
    nev: usize,
    tol: f64,
    project: Option<Projector<C64>>,
) -> Result<CEigPairs, String> {
    let opts = opts_of(tol, 0);
    let p = eigs_near_mixed(a, b, sigma, nev, Symmetry::General, &opts, project)?;
    Ok(CEigPairs {
        values: p.values,
        vectors: p.vectors,
        residuals: p.residuals,
        dim: p.dim,
        restarts: p.restarts,
        matvecs: p.matvecs,
        converged: p.converged,
    })
}

pub fn eigs_complex(
    a: &CCsr,
    b: &CCsr,
    sigma: C64,
    nev: usize,
    tol: f64,
    max_dim: usize,
) -> Result<CEigPairs, String> {
    eigs_complex_projected(a, b, sigma, nev, tol, max_dim, None)
}

/// Complex Hermitian pencil `A x = lambda B x` (`A = A^H`, `B = B^H > 0`) nearest real `sigma`
/// using `B`-orthogonal Hermitian Krylov-Schur (`Symmetry::Hermitian`).
pub fn eigs_complex_hermitian(
    a: &CCsr,
    b: &CCsr,
    sigma: f64,
    nev: usize,
    tol: f64,
    max_dim: usize,
) -> Result<CEigPairs, String> {
    let opts = opts_of(tol, 0);
    let p = eigs_near_capped(
        a,
        b,
        C64::new(sigma, 0.0),
        nev,
        Symmetry::Hermitian,
        Definiteness::General,
        &opts,
        (max_dim > 0).then_some(max_dim),
        None,
    )?;
    Ok(CEigPairs {
        values: p.values,
        vectors: p.vectors,
        residuals: p.residuals,
        dim: p.dim,
        restarts: p.restarts,
        matvecs: p.matvecs,
        converged: p.converged,
    })
}

/// Resumable linear shift-and-invert eigensolver session for complex general pencils
/// `(A - sigma B) x = (1 / theta) B x`, keeping both the sparse LU factorisation and the
/// locked Krylov-Schur Schur basis alive across incremental `nev` retries.
pub struct ComplexEigsSession {
    a: CCsr,
    b: CCsr,
    a_fro: f64,
    b_fro: f64,
    sigma: C64,
    effective_sigma: C64,
    tol: f64,
    max_dim: Option<usize>,
    fac: Option<ShiftedFactorization<C64>>,
    eps: Option<KrylovSchurSession<C64>>,
    block_size: usize,
}

impl ComplexEigsSession {
    pub fn new(a: CCsr, b: CCsr, sigma: C64, tol: f64, max_dim: usize) -> Result<Self, String> {
        let n = a.nrows();
        if n == 0 || a.ncols() != n || b.nrows() != n || b.ncols() != n {
            return Err("matrices must be square and of the same non-zero dimension".into());
        }
        let a_fro = a.frobenius();
        let b_fro = b.frobenius();
        Ok(Self {
            a,
            b,
            a_fro,
            b_fro,
            sigma,
            effective_sigma: sigma,
            tol,
            max_dim: (max_dim > 0).then_some(max_dim),
            fac: None,
            eps: None,
            block_size: 0,
        })
    }

    pub fn factor_numeric_count(&self) -> usize {
        self.fac.as_ref().map_or(0, |f| f.stats().numeric_count)
    }

    pub fn has_factorization(&self) -> bool {
        self.fac.is_some()
    }

    pub fn eff_sigma(&self) -> C64 {
        self.effective_sigma
    }

    pub fn solve_shifted_transpose_block_in_place(
        &self,
        rhs: &mut [C64],
        nrhs: usize,
    ) -> Result<(), SolverError> {
        self.fac
            .as_ref()
            .ok_or(SolverError::NotFactored)?
            .solve_transpose_block_in_place(rhs, nrhs)
    }

    pub fn solve(&mut self, nev: usize) -> Result<CEigPairs, String> {
        self.solve_with_tol(nev, self.tol)
    }

    pub fn solve_with_tol(&mut self, nev: usize, tol: f64) -> Result<CEigPairs, String> {
        let n = self.a.nrows();
        if nev == 0 || (n > SMALL_DENSE_EIGS_MAX_N && nev >= n) {
            return Err("number of eigenvalues must be between 1 and n-1".into());
        }
        let opts = opts_of(tol, 0);
        let block_curr = if self.block_size > 0 {
            self.block_size
        } else {
            nev.min(8)
        };
        if n <= SMALL_DENSE_EIGS_MAX_N
            && (nev >= n || n < nev + block_curr + 1 || n < 2 * block_curr + 1)
        {
            let p = dense_eigs_near(&self.a, &self.b, self.sigma, nev, Symmetry::General)?;
            return Ok(CEigPairs {
                values: p.values,
                vectors: p.vectors,
                residuals: p.residuals,
                dim: p.dim,
                restarts: p.restarts,
                matvecs: p.matvecs,
                converged: p.converged,
            });
        }
        progress::check()?;

        if let (Some(fac), Some(eps_sess)) = (&self.fac, &mut self.eps) {
            let block = self.block_size;
            let default_ncv = (2 * nev).max(nev + 15).max(nev + 5 * block);
            let ncv_opt = self
                .max_dim
                .filter(|&c| c > 0)
                .map(|cap| default_ncv.min(cap));
            let op = Guarded {
                inner: ParShiftInvert {
                    fac,
                    b: &self.b,
                    min_n: opts.par_solve_min_n,
                    err_slot: Mutex::new(None),
                },
                project: None,
                _t: std::marker::PhantomData,
            };
            let res = eps_sess
                .expand(
                    &op,
                    None,
                    nev,
                    ncv_opt,
                    Some(opts.tol),
                    Some(SHIFT_INVERT_MAX_RESTARTS),
                )
                .map_err(|e| match op.inner.take_error() {
                    Some(SolverError::Cancelled) => progress::CANCELLED.to_string(),
                    Some(err) => format!("shifted linear solve failed during eigensolve: {err}"),
                    None if matches!(e, EpsError::Cancelled) => progress::CANCELLED.to_string(),
                    None => format!("shift-and-invert eigensolver continuation failed: {e}"),
                })?;
            if let Some(err) = op.inner.take_error() {
                if err == SolverError::Cancelled {
                    return Err(progress::CANCELLED.into());
                }
                return Err(format!(
                    "shifted linear solve failed during eigensolve: {err}"
                ));
            }
            let (pairs, _) = eval_linear_pairs(
                &self.a,
                &self.b,
                self.a_fro,
                self.b_fro,
                self.effective_sigma,
                nev,
                opts.tol,
                &res,
            );
            return Ok(CEigPairs {
                values: pairs.values,
                vectors: pairs.vectors,
                residuals: pairs.residuals,
                dim: pairs.dim,
                restarts: pairs.restarts,
                matvecs: pairs.matvecs,
                converged: pairs.converged,
            });
        }

        // First Krylov invocation: factorize once and retain both `fac` and `KrylovSchurSession`.
        let mut fac = ShiftedFactorization::new(&self.a, Some(&self.b), Definiteness::General)
            .map_err(|e| format!("sparse factorisation failed: {e}"))?;
        fac.ordering = fill_ordering(n);
        fac.recovery = SingularRecovery::PerturbShift;
        fac.accept_perturbed_shift = true;
        let char_eig = self.a_fro / self.b_fro.max(1e-30);
        let can_detune = self.sigma.modulus() > 1e-12 * char_eig;
        let factor_res = {
            let _f = progress::stage(format!(
                "factorising the complex shifted matrix ({n} unknowns); this cannot be interrupted"
            ));
            crate::par::on_factor_pool(|| fac.set_shift(self.sigma))
        };
        let p0_opt = match factor_res {
            Ok(()) => {
                let effective_sigma = fac.factor_sigma();
                let diag = fac.diagnostics();
                let had_perturbation = diag.has_shift_perturbation();
                progress::check()?;
                let mut block = nev.min(8);
                if n < nev + block + 1 || n < 2 * block + 1 {
                    block = 1;
                }
                if let Some(cap) = self.max_dim.filter(|&c| c > 0) {
                    if cap < block + 1 {
                        block = 1;
                    }
                }
                let default_ncv = (2 * nev).max(nev + 15).max(nev + 5 * block);
                let ncv = self
                    .max_dim
                    .filter(|&c| c > 0)
                    .map(|cap| default_ncv.min(cap));
                let eps_opts = EpsOptions {
                    which: Which::LargestMagnitude,
                    tol: opts.tol,
                    block_size: block,
                    ncv,
                    max_it: Some(SHIFT_INVERT_MAX_RESTARTS),
                    nev,
                    original_shift: Some(effective_sigma.to_c64()),
                    ..EpsOptions::general(nev)
                };
                let op = Guarded {
                    inner: ParShiftInvert {
                        fac: &fac,
                        b: &self.b,
                        min_n: opts.par_solve_min_n,
                        err_slot: Mutex::new(None),
                    },
                    project: None,
                    _t: std::marker::PhantomData,
                };
                let (sess, res) =
                    KrylovSchurSession::start(&op, None, None, &eps_opts).map_err(|e| match op
                        .inner
                        .take_error()
                    {
                        Some(SolverError::Cancelled) => progress::CANCELLED.to_string(),
                        Some(err) => {
                            format!("shifted linear solve failed during eigensolve: {err}")
                        }
                        None if matches!(e, EpsError::Cancelled) => progress::CANCELLED.to_string(),
                        None => format!("shift-and-invert eigensolver failed: {e}"),
                    })?;
                if let Some(err) = op.inner.take_error() {
                    if err == SolverError::Cancelled {
                        return Err(progress::CANCELLED.into());
                    }
                    return Err(format!(
                        "shifted linear solve failed during eigensolve: {err}"
                    ));
                }
                let (mut p0, ratio_outlier) = eval_linear_pairs(
                    &self.a,
                    &self.b,
                    self.a_fro,
                    self.b_fro,
                    effective_sigma,
                    nev,
                    opts.tol,
                    &res,
                );
                let sigma_hit = p0.values.first().is_some_and(|&v0| {
                    (v0 - self.sigma).norm() <= 1e-7 * v0.norm().max(char_eig).max(1e-30)
                });
                let need_detune = !p0.converged
                    && p0.values.len() < nev
                    && (ratio_outlier || sigma_hit || had_perturbation)
                    && can_detune;
                if !need_detune {
                    if had_perturbation && p0.values.len() > 1 {
                        sort_pairs_by_sigma(&mut p0, self.sigma);
                    }
                    self.effective_sigma = effective_sigma;
                    self.block_size = block;
                    self.eps = Some(sess);
                    self.fac = Some(fac);
                    return Ok(CEigPairs {
                        values: p0.values,
                        vectors: p0.vectors,
                        residuals: p0.residuals,
                        dim: p0.dim,
                        restarts: p0.restarts,
                        matvecs: p0.matvecs,
                        converged: p0.converged,
                    });
                }
                Some(p0)
            }
            Err(SolverError::Cancelled) => return Err(progress::CANCELLED.into()),
            Err(SolverError::Singular) if can_detune => None,
            Err(e) => {
                return Err(crate::linalg::direct::format_factor_error(
                    "sparse factorisation failed at the search shift",
                    e,
                    self.a.nrows(),
                    self.a.nnz(),
                    fac.last_oom_detail(),
                ))
            }
        };

        let merged = detune_and_merge_eigs(
            &self.a,
            &self.b,
            self.a_fro,
            self.b_fro,
            self.sigma,
            nev,
            Symmetry::General,
            &opts,
            self.max_dim,
            None,
            p0_opt,
            &mut fac,
            |f, _| f.factor_sigma(),
        )?;
        self.fac = Some(fac);
        self.eps = None;
        Ok(CEigPairs {
            values: merged.values,
            vectors: merged.vectors,
            residuals: merged.residuals,
            dim: merged.dim,
            restarts: merged.restarts,
            matvecs: merged.matvecs,
            converged: merged.converged,
        })
    }
}

#[allow(clippy::too_many_arguments)]
fn eval_qep_pairs(
    a0: &CCsr,
    a1: &CCsr,
    a2: &CCsr,
    a0_fro: f64,
    a1_fro: f64,
    a2_fro: f64,
    eff_sigma: C64,
    sigma: C64,
    nev: usize,
    tol_eff: f64,
    res: &EigenResult<C64>,
) -> CEigPairs {
    let n = a0.nrows();
    let (mut r0, mut r1, mut r2) = (vec![C64::ZERO; n], vec![C64::ZERO; n], vec![C64::ZERO; n]);
    let mut pairs: Vec<(C64, Vec<C64>, f64)> = Vec::with_capacity(res.values.len());
    for (i, &th) in res.values.iter().enumerate() {
        if th.norm() < 1e-15 {
            continue;
        }
        let lam = eff_sigma + C64::ONE / th;
        let col = res.vectors.col(i);
        let u_raw = &col[..n];
        let unorm = norm2(u_raw);
        if unorm <= 1e-300 {
            continue;
        }
        let u: Vec<C64> = u_raw.iter().map(|&z| z / unorm).collect();
        a0.spmv(&u, &mut r0);
        a1.spmv(&u, &mut r1);
        a2.spmv(&u, &mut r2);
        let lam2 = lam * lam;
        let num = (0..n)
            .map(|k| (r0[k] + lam * r1[k] + lam2 * r2[k]).norm_sqr())
            .sum::<f64>()
            .sqrt();
        let res_qep = hybrid_qep_residual(
            num,
            [norm2(&r0), norm2(&r1), norm2(&r2)],
            [a0_fro, a1_fro, a2_fro],
            1.0,
            lam.norm(),
        );
        if res.reason != EpsReason::Converged && res_qep > tol_eff {
            continue;
        }
        pairs.push((lam, u, res_qep));
    }
    pairs.sort_by(|x, y| (x.0 - sigma).norm().total_cmp(&(y.0 - sigma).norm()));
    let all_qep_tol = pairs.len() >= nev
        && pairs
            .iter()
            .take(nev)
            .all(|p| p.2.is_finite() && p.2 <= tol_eff);
    let converged = pairs.len() >= nev && (res.reason == EpsReason::Converged || all_qep_tol);
    let mut values = Vec::with_capacity(pairs.len());
    let mut vectors = Vec::with_capacity(pairs.len());
    let mut residuals = Vec::with_capacity(pairs.len());
    for (v, u, r) in pairs {
        values.push(v);
        vectors.push(u);
        residuals.push(r);
    }
    CEigPairs {
        values,
        vectors,
        residuals,
        dim: res.ncv,
        restarts: res.iterations,
        matvecs: res.matvecs,
        converged,
    }
}

/// Resumable complex quadratic eigensolver session `(A0 + lambda A1 + lambda^2 A2) u = 0`,
/// retaining the single `n x n` sparse LU factorisation of `P(sigma)` and the `2n`-dim
/// locked Schur basis across incremental `nev` or relaxed-tolerance retries.
pub struct QuadraticComplexEigsSession {
    a0: CCsr,
    a1: CCsr,
    a2: CCsr,
    a0_fro: f64,
    a1_fro: f64,
    a2_fro: f64,
    sigma: C64,
    eff_sigma: C64,
    tol: f64,
    p_prime: Option<CCsr>,
    fac: Option<ShiftedFactorization<C64>>,
    eps: Option<KrylovSchurSession<C64>>,
    block_size: usize,
}

impl QuadraticComplexEigsSession {
    pub fn new(a0: CCsr, a1: CCsr, a2: CCsr, sigma: C64, tol: f64) -> Result<Self, String> {
        let n = a0.nrows();
        if n == 0
            || a0.ncols() != n
            || a1.nrows() != n
            || a1.ncols() != n
            || a2.nrows() != n
            || a2.ncols() != n
        {
            return Err(
                "quadratic eigenproblem matrices must be square and of the same non-zero dimension"
                    .into(),
            );
        }
        let (a0_fro, a1_fro, a2_fro) = (a0.frobenius(), a1.frobenius(), a2.frobenius());
        Ok(Self {
            a0,
            a1,
            a2,
            a0_fro,
            a1_fro,
            a2_fro,
            sigma,
            eff_sigma: sigma,
            tol,
            p_prime: None,
            fac: None,
            eps: None,
            block_size: 0,
        })
    }

    pub fn factor_numeric_count(&self) -> usize {
        self.fac.as_ref().map_or(0, |f| f.stats().numeric_count)
    }

    pub fn has_factorization(&self) -> bool {
        self.fac.is_some()
    }

    pub fn eff_sigma(&self) -> C64 {
        self.eff_sigma
    }

    pub fn solve_shifted_transpose_block_in_place(
        &self,
        rhs: &mut [C64],
        nrhs: usize,
    ) -> Result<(), SolverError> {
        self.fac
            .as_ref()
            .ok_or(SolverError::NotFactored)?
            .solve_transpose_block_in_place(rhs, nrhs)
    }

    pub fn solve(&mut self, nev: usize) -> Result<CEigPairs, String> {
        self.solve_with_tol(nev, self.tol)
    }

    pub fn solve_with_tol(&mut self, nev: usize, tol: f64) -> Result<CEigPairs, String> {
        let n = self.a0.nrows();
        if nev == 0 || (n > SMALL_DENSE_EIGS_MAX_N && nev >= 2 * n) {
            return Err("number of eigenvalues must be between 1 and 2n-1".into());
        }
        progress::check()?;
        let block_init = if self.block_size > 0 {
            self.block_size
        } else {
            nev.min(8)
        };
        if n <= SMALL_DENSE_EIGS_MAX_N
            && (nev >= n
                || n < nev + block_init + 1
                || 2 * n < nev + block_init + 1
                || 2 * n < 2 * block_init + 1)
        {
            return dense_qep_c64(
                &self.a0,
                &self.a1,
                &self.a2,
                self.a0_fro,
                self.a1_fro,
                self.a2_fro,
                self.sigma,
                nev,
            );
        }

        let tol_eff = tol_override().unwrap_or(tol);
        let tol_inner = (tol_eff * 0.05).max(1e-14).min(tol_eff);
        let min_n = par_solve_min_n();

        if let (Some(fac), Some(p_prime), Some(eps_sess)) =
            (&self.fac, &self.p_prime, &mut self.eps)
        {
            let op = Guarded {
                inner: QepShiftInvert {
                    fac,
                    a2: &self.a2,
                    p_prime,
                    min_n,
                    err_slot: Mutex::new(None),
                },
                project: None,
                _t: std::marker::PhantomData,
            };
            let res = eps_sess
                .expand(
                    &op,
                    None,
                    nev,
                    None,
                    Some(tol_inner),
                    Some(SHIFT_INVERT_MAX_RESTARTS),
                )
                .map_err(|e| match op.inner.take_error() {
                    Some(SolverError::Cancelled) => progress::CANCELLED.to_string(),
                    Some(err) => format!("quadratic shifted linear solve failed: {err}"),
                    None if matches!(e, EpsError::Cancelled) => progress::CANCELLED.to_string(),
                    None => format!("the quadratic eigensolver continuation failed: {e}"),
                })?;
            if let Some(err) = op.inner.take_error() {
                if err == SolverError::Cancelled {
                    return Err(progress::CANCELLED.into());
                }
                return Err(format!("quadratic shifted linear solve failed: {err}"));
            }
            return Ok(eval_qep_pairs(
                &self.a0,
                &self.a1,
                &self.a2,
                self.a0_fro,
                self.a1_fro,
                self.a2_fro,
                self.eff_sigma,
                self.sigma,
                nev,
                tol_eff,
                &res,
            ));
        }

        let _stage = progress::stage(format!(
            "quadratic shift-and-invert Krylov-Schur eigensolver ({nev} modes, {n} unknowns)"
        ));
        let mut block = nev.min(8);
        let ticket = crate::warm::begin("qep_shift_invert", 2 * n, nev);
        let warm_start: Option<Vec<C64>> = ticket.as_ref().and_then(|t| t.start_columns::<C64>());
        if warm_start.is_some() {
            block = block.max(nev);
        }
        if 2 * n < nev + block + 1 || 2 * n < 2 * block + 1 {
            block = 1;
        }
        let eps_opts = EpsOptions {
            which: Which::LargestMagnitude,
            tol: tol_inner,
            block_size: block,
            ncv: None,
            max_it: Some(SHIFT_INVERT_MAX_RESTARTS),
            nev,
            ..EpsOptions::general(nev)
        };
        let scale = self.sigma.norm().max(1.0);
        let cand_sigmas = [
            self.sigma,
            self.sigma + C64::new(1e-6 * scale, 1e-7 * scale),
            self.sigma + C64::new(-1e-6 * scale, 1e-7 * scale),
            self.sigma + C64::new(1e-4 * scale, 1e-5 * scale),
            self.sigma + C64::new(-1e-4 * scale, 1e-5 * scale),
        ];
        struct QepSolved {
            eff_sigma: C64,
            p_prime: CCsr,
            fac: ShiftedFactorization<C64>,
            sess: KrylovSchurSession<C64>,
            res: EigenResult<C64>,
        }
        let mut solved: Option<QepSolved> = None;
        let mut last_singular_err = String::new();
        for (attempt, &eff_sigma) in cand_sigmas.iter().enumerate() {
            let p_sigma = self
                .a0
                .add_scaled(&self.a1, eff_sigma)
                .add_scaled(&self.a2, eff_sigma * eff_sigma);
            let p_prime = self.a1.add_scaled(&self.a2, C64::new(2.0, 0.0) * eff_sigma);
            let mut fac = ShiftedFactorization::new(&p_sigma, None, Definiteness::General)
                .map_err(|e| format!("sparse factorisation failed: {e}"))?;
            fac.ordering = fill_ordering(n);
            fac.recovery = SingularRecovery::Disabled;
            {
                let _f = progress::stage(format!(
                    "factorising the complex quadratic shifted matrix ({n} unknowns); this cannot be interrupted"
                ));
                match crate::par::on_factor_pool(|| fac.set_shift(C64::ZERO)) {
                    Ok(()) => {}
                    Err(SolverError::Cancelled) => return Err(progress::CANCELLED.into()),
                    Err(SolverError::Singular) => {
                        last_singular_err =
                            "singular quadratic pencil at the search shift".to_string();
                        continue;
                    }
                    Err(e) => {
                        return Err(format!(
                            "sparse factorisation failed (quadratic pencil): {e}"
                        ))
                    }
                }
            }
            progress::check()?;
            if attempt > 0 {
                let _p = progress::stage(format!(
                    "quadratic eigensolver retrying at perturbed shift ({eff_sigma:?})"
                ));
            }
            let attempt_res = {
                let op = Guarded {
                    inner: QepShiftInvert {
                        fac: &fac,
                        a2: &self.a2,
                        p_prime: &p_prime,
                        min_n,
                        err_slot: Mutex::new(None),
                    },
                    project: None,
                    _t: std::marker::PhantomData,
                };
                let pair = match catch_unwind(AssertUnwindSafe(|| {
                    KrylovSchurSession::start(&op, None, warm_start.as_deref(), &eps_opts)
                })) {
                    Ok(Ok(pair)) => Ok(Some(pair)),
                    Ok(Err(EpsError::Cancelled))
                    | Ok(Err(EpsError::Solver(SolverError::Cancelled))) => {
                        Err(progress::CANCELLED.into())
                    }
                    Ok(Err(EpsError::Solver(SolverError::Singular))) => {
                        last_singular_err =
                            "singular quadratic pencil during eigensolve".to_string();
                        Ok(None)
                    }
                    Ok(Err(EpsError::Solver(e))) => {
                        Err(format!("quadratic shifted linear solve failed: {e}"))
                    }
                    Ok(Err(EpsError::Operator(m)))
                        if matches!(op.inner.take_error(), Some(SolverError::Singular))
                            || m.to_ascii_lowercase().contains("singular") =>
                    {
                        last_singular_err = m;
                        Ok(None)
                    }
                    Ok(Err(EpsError::Operator(m))) => {
                        Err(format!("the quadratic eigensolver operator failed: {m}"))
                    }
                    Ok(Err(e)) => Err(format!("the quadratic eigensolver failed: {e}")),
                    Err(payload) if payload.is::<CancelUnwind>() => Err(progress::CANCELLED.into()),
                    Err(payload) => match payload.downcast::<SolverUnwind>() {
                        Ok(su) => match su.0 {
                            SolverError::Cancelled => Err(progress::CANCELLED.into()),
                            SolverError::Singular => {
                                last_singular_err =
                                    "singular quadratic pencil during eigensolve".to_string();
                                Ok(None)
                            }
                            other => Err(format!("quadratic shifted linear solve failed: {other}")),
                        },
                        Err(payload) => {
                            if let Some(err) = op.inner.take_error() {
                                if err == SolverError::Cancelled {
                                    return Err(progress::CANCELLED.into());
                                }
                                return Err(format!(
                                    "quadratic shifted linear solve failed: {err}"
                                ));
                            }
                            resume_unwind(payload)
                        }
                    },
                }?;
                if let Some(err) = op.inner.take_error() {
                    if err == SolverError::Cancelled {
                        return Err(progress::CANCELLED.into());
                    }
                    if err == SolverError::Singular {
                        last_singular_err =
                            "singular quadratic pencil during eigensolve".to_string();
                        continue;
                    }
                    return Err(format!("quadratic shifted linear solve failed: {err}"));
                }
                pair
            };
            let Some((sess, res)) = attempt_res else {
                continue;
            };
            solved = Some(QepSolved {
                eff_sigma,
                p_prime,
                fac,
                sess,
                res,
            });
            break;
        }
        let QepSolved {
            eff_sigma,
            p_prime,
            fac,
            sess,
            res,
        } = solved.ok_or_else(|| {
            format!(
                "the quadratic eigensolver could not factorize a non-singular shift near search frequency ({last_singular_err}); try adjusting f_search"
            )
        })?;
        let pairs = eval_qep_pairs(
            &self.a0,
            &self.a1,
            &self.a2,
            self.a0_fro,
            self.a1_fro,
            self.a2_fro,
            eff_sigma,
            self.sigma,
            nev,
            tol_eff,
            &res,
        );
        if let Some(t) = ticket {
            if pairs.converged {
                t.finish(
                    (0..res.values.len()).map(|i| res.vectors.col(i)),
                    res.iterations,
                );
            }
        }
        self.eff_sigma = eff_sigma;
        self.block_size = block;
        self.p_prime = Some(p_prime);
        self.fac = Some(fac);
        self.eps = Some(sess);
        Ok(pairs)
    }
}

#[allow(clippy::too_many_arguments)]
fn dense_qep_c64(
    a0: &CCsr,
    a1: &CCsr,
    a2: &CCsr,
    a0_fro: f64,
    a1_fro: f64,
    a2_fro: f64,
    sigma: C64,
    nev: usize,
) -> Result<CEigPairs, String> {
    let n = a0.nrows();
    let gamma = if sigma.norm() > 0.0 {
        sigma.norm()
    } else if a0_fro > 0.0 && a2_fro > 0.0 {
        (a0_fro / a2_fro).sqrt()
    } else if a0_fro > 0.0 && a1_fro > 0.0 {
        a0_fro / a1_fro
    } else {
        1.0
    }
    .clamp(1e-30, 1e30);
    let rho = (a0_fro + gamma * a1_fro + gamma * gamma * a2_fro).max(1e-300);
    let mut la = Dense::<C64>::zeros(2 * n, 2 * n);
    let mut lb = Dense::<C64>::zeros(2 * n, 2 * n);
    for i in 0..n {
        la[(i, n + i)] = C64::ONE;
        lb[(i, i)] = C64::ONE;
        let (c0, v0) = a0.row(i);
        for (&c, &v) in c0.iter().zip(v0) {
            la[(n + i, c as usize)] -= v.scale(1.0 / rho);
        }
        let (c1, v1) = a1.row(i);
        for (&c, &v) in c1.iter().zip(v1) {
            la[(n + i, n + c as usize)] -= v.scale(gamma / rho);
        }
        let (c2, v2) = a2.row(i);
        for (&c, &v) in c2.iter().zip(v2) {
            lb[(n + i, n + c as usize)] += v.scale(gamma * gamma / rho);
        }
    }
    let (mus, zvecs) = generalized_eig_c64(&la, &lb)
        .map_err(|e| format!("dense quadratic eigensolver failed: {e}"))?;
    let (mut r0, mut r1, mut r2) = (vec![C64::ZERO; n], vec![C64::ZERO; n], vec![C64::ZERO; n]);
    let mut pairs: Vec<(C64, Vec<C64>, f64)> = Vec::new();
    for (j, &mu) in mus.iter().enumerate() {
        if !mu.is_finite() {
            continue;
        }
        let lam = mu.scale(gamma);
        if !lam.is_finite() {
            continue;
        }
        let col = zvecs.col(j);
        let u_raw = if norm2(&col[..n]) >= norm2(&col[n..2 * n]) {
            &col[..n]
        } else {
            &col[n..2 * n]
        };
        let unorm = norm2(u_raw);
        if unorm <= 1e-300 {
            continue;
        }
        let u: Vec<C64> = u_raw.iter().map(|&z| z.scale(1.0 / unorm)).collect();
        a0.spmv(&u, &mut r0);
        a1.spmv(&u, &mut r1);
        a2.spmv(&u, &mut r2);
        let lam2 = lam * lam;
        let num = (0..n)
            .map(|k| (r0[k] + lam * r1[k] + lam2 * r2[k]).norm_sqr())
            .sum::<f64>()
            .sqrt();
        let res_qep = hybrid_qep_residual(
            num,
            [norm2(&r0), norm2(&r1), norm2(&r2)],
            [a0_fro, a1_fro, a2_fro],
            1.0,
            lam.norm(),
        );
        if mu.norm() > 1e12 && res_qep > 1e-3 {
            continue;
        }
        pairs.push((lam, u, res_qep));
    }
    pairs.sort_by(|a, b| {
        (a.0 - sigma)
            .norm()
            .total_cmp(&(b.0 - sigma).norm())
            .then_with(|| a.0.re.total_cmp(&b.0.re))
            .then_with(|| a.0.im.total_cmp(&b.0.im))
    });
    pairs.truncate(nev);
    let converged = pairs.len() == nev;
    let mut values = Vec::with_capacity(pairs.len());
    let mut vectors = Vec::with_capacity(pairs.len());
    let mut residuals = Vec::with_capacity(pairs.len());
    for (v, u, r) in pairs {
        values.push(v);
        vectors.push(u);
        residuals.push(r);
    }
    Ok(CEigPairs {
        values,
        vectors,
        residuals,
        dim: 2 * n,
        restarts: 0,
        matvecs: 0,
        converged,
    })
}

/// Complex quadratic eigenproblem `(A0 + lambda A1 + lambda^2 A2) u = 0`, returning up to `nev` eigenpairs nearest `sigma`.
pub fn eigs_quadratic_complex(
    a0: &CCsr,
    a1: &CCsr,
    a2: &CCsr,
    sigma: C64,
    nev: usize,
    tol: f64,
) -> Result<CEigPairs, String> {
    QuadraticComplexEigsSession::new(a0.clone(), a1.clone(), a2.clone(), sigma, tol)?.solve(nev)
}

/// A preconditioner given as a closure over free-dof vectors (one multigrid cycle).
struct ClosurePc<'a>(&'a dyn Fn(&[f64]) -> Vec<f64>);

impl crate::linalg::linop::Preconditioner<f64> for ClosurePc<'_> {
    fn apply(&self, r: &[f64], z: &mut [f64]) {
        cancel_point();
        z.copy_from_slice(&(self.0)(r));
    }
}

/// The `nev` lowest eigenpairs of `K x = lambda M x` by LOBPCG with the given preconditioner. With `stall_guard` the run gives up (error
/// starting with [`STALLED`]) as soon as the worst residual improves by less than 10 % over 10 iterations, so that the caller can fall
/// back to a factorisation.
#[allow(clippy::too_many_arguments)]
pub fn lobpcg_guarded(
    k: &RCsr,
    m: &RCsr,
    nev: usize,
    extra: usize,
    precond: &dyn Fn(&[f64]) -> Vec<f64>,
    tol: f64,
    max_iter: usize,
    stall_guard: bool,
) -> Result<EigPairs, String> {
    use crate::linalg::lobpcg::{lobpcg, LobpcgOptions, LobpcgReason};
    let n = k.nrows();
    let _stage = progress::stage(format!(
        "LOBPCG eigensolver with multigrid preconditioner ({nev} modes, {n} unknowns)"
    ));
    let opts = LobpcgOptions {
        block: nev + extra,
        tol,
        max_it: max_iter,
        stall_window: if stall_guard { 10 } else { max_iter.max(1) },
        stall_gain: if stall_guard { 0.1 } else { 0.01 },
        ..LobpcgOptions::new(nev)
    };
    let pc = ClosurePc(precond);
    let res = catching_cancel(|| lobpcg(k, Some(m), Some(&pc), None, &[], &opts))?
        .map_err(|e| format!("the LOBPCG eigensolver failed: {e}"))?;
    if res.reason == LobpcgReason::Stalled {
        return Err(format!("{STALLED} after {} iterations", res.iterations));
    }
    Ok(EigPairs {
        values: res.values,
        vectors: res.vectors,
        residuals: res.residuals,
        dim: nev + extra,
        restarts: res.iterations,
        matvecs: res.matvecs,
        converged: res.reason == LobpcgReason::Converged,
        complex_found: false,
    })
}

/// `x -> (A - sigma B)^-1 B x` with the columns of a block solved on parallel threads when
/// `n >= min_n` (each thread runs faer's sequential triangular solve on its group of columns: independent solves against one shared
/// factorisation). `min_n == 0` or a single column is the library operator unchanged.
struct ParShiftInvert<'a, T: FaerScalar> {
    fac: &'a (dyn ShiftedSolver<T> + Sync),
    b: &'a Csr<T>,
    min_n: usize,
    err_slot: Mutex<Option<SolverError>>,
}

impl<T: FaerScalar> ParShiftInvert<'_, T> {
    fn take_error(&self) -> Option<SolverError> {
        self.err_slot
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .take()
    }

    fn solve_block(&self, y: &mut [T], nrhs: usize) -> Result<(), String> {
        let n = self.fac.dim();
        if self.min_n == 0 || nrhs <= 1 || n < self.min_n {
            return self
                .fac
                .solve_block_in_place(&mut y[..n * nrhs], nrhs)
                .map_err(|err| {
                    let cancelled = err == SolverError::Cancelled;
                    *self.err_slot.lock().unwrap_or_else(|e| e.into_inner()) = Some(err.clone());
                    if cancelled {
                        progress::CANCELLED.into()
                    } else {
                        format!("ParShiftInvert solve failed: {err}")
                    }
                });
        }
        // Always solve 1 column per call when column-parallel mode is enabled so `NYX_THREADS=1`
        // and `NYX_THREADS=N` execute the exact same triangular-solve kernel (`ADR 11`).
        crate::par::try_for_chunks_mut(
            &mut y[..n * nrhs],
            n,
            crate::par::threads() > 1,
            |_, chunk| {
                self.fac.solve_block_in_place(chunk, 1).map_err(|err| {
                    let cancelled = err == SolverError::Cancelled;
                    self.err_slot
                        .lock()
                        .unwrap_or_else(|e| e.into_inner())
                        .get_or_insert(err.clone());
                    if cancelled {
                        progress::CANCELLED.into()
                    } else {
                        format!("ParShiftInvert solve failed: {err}")
                    }
                })
            },
        )
    }
}

impl<T: FaerScalar> LinearOperator<T> for ParShiftInvert<'_, T> {
    fn dim(&self) -> usize {
        self.fac.dim()
    }
    fn apply(&self, x: &[T], y: &mut [T]) {
        self.apply_block(x, y, 1)
    }
    fn apply_block(&self, x: &[T], y: &mut [T], nrhs: usize) {
        if let Err(e) = self.try_apply_block(x, y, nrhs) {
            panic!("{e}");
        }
    }
    fn apply_block_with_bx(&self, x: &[T], bx: &[T], y: &mut [T], nrhs: usize) {
        if let Err(e) = self.try_apply_block_with_bx(x, bx, y, nrhs) {
            panic!("{e}");
        }
    }
    fn try_apply_block(&self, x: &[T], y: &mut [T], nrhs: usize) -> Result<(), String> {
        let n = self.fac.dim();
        for c in 0..nrhs {
            self.b
                .spmv(&x[c * n..(c + 1) * n], &mut y[c * n..(c + 1) * n]);
        }
        self.solve_block(y, nrhs)
    }
    fn try_apply_block_with_bx(
        &self,
        _x: &[T],
        bx: &[T],
        y: &mut [T],
        nrhs: usize,
    ) -> Result<(), String> {
        let n = self.fac.dim();
        y[..n * nrhs].copy_from_slice(&bx[..n * nrhs]);
        self.solve_block(y, nrhs)
    }
}

/// Companion shift-and-invert operator `T [u; w] = [w; -P(sigma)^-1 (A2 u + P'(sigma) w)]` on `C^{2n}` for
/// [`eigs_quadratic_complex`].
struct QepShiftInvert<'a> {
    fac: &'a ShiftedFactorization<C64>,
    a2: &'a CCsr,
    p_prime: &'a CCsr,
    min_n: usize,
    err_slot: Mutex<Option<SolverError>>,
}

impl QepShiftInvert<'_> {
    fn take_error(&self) -> Option<SolverError> {
        self.err_slot
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .take()
    }

    fn solve_block(&self, rhs: &mut [C64], nrhs: usize) -> Result<(), String> {
        let n = self.fac.dim();
        if self.min_n == 0 || nrhs <= 1 || n < self.min_n {
            return self
                .fac
                .solve_block_in_place(&mut rhs[..n * nrhs], nrhs)
                .map_err(|err| {
                    let cancelled = err == SolverError::Cancelled;
                    *self.err_slot.lock().unwrap_or_else(|e| e.into_inner()) = Some(err.clone());
                    if cancelled {
                        progress::CANCELLED.into()
                    } else {
                        format!("QepShiftInvert solve failed: {err}")
                    }
                });
        }
        // Always solve 1 column per call when column-parallel mode is enabled so `NYX_THREADS=1`
        // and `NYX_THREADS=N` execute the exact same triangular-solve kernel (`ADR 11`).
        crate::par::try_for_chunks_mut(
            &mut rhs[..n * nrhs],
            n,
            crate::par::threads() > 1,
            |_, chunk| {
                self.fac.solve_block_in_place(chunk, 1).map_err(|err| {
                    let cancelled = err == SolverError::Cancelled;
                    self.err_slot
                        .lock()
                        .unwrap_or_else(|e| e.into_inner())
                        .get_or_insert(err.clone());
                    if cancelled {
                        progress::CANCELLED.into()
                    } else {
                        format!("QepShiftInvert solve failed: {err}")
                    }
                })
            },
        )
    }
}

impl LinearOperator<C64> for QepShiftInvert<'_> {
    fn dim(&self) -> usize {
        2 * self.fac.dim()
    }
    fn apply(&self, x: &[C64], y: &mut [C64]) {
        self.apply_block(x, y, 1)
    }
    fn apply_block(&self, x: &[C64], y: &mut [C64], nrhs: usize) {
        if let Err(e) = self.try_apply_block(x, y, nrhs) {
            panic!("{e}");
        }
    }
    fn try_apply_block(&self, x: &[C64], y: &mut [C64], nrhs: usize) -> Result<(), String> {
        let n = self.fac.dim();
        let n2 = 2 * n;
        let mut rhs = vec![C64::ZERO; n * nrhs];
        let mut tmp = vec![C64::ZERO; n];
        for c in 0..nrhs {
            let xc = &x[c * n2..(c + 1) * n2];
            let (u, w) = (&xc[..n], &xc[n..n2]);
            y[c * n2..c * n2 + n].copy_from_slice(w);
            let rc = &mut rhs[c * n..(c + 1) * n];
            self.a2.spmv(u, rc);
            self.p_prime.spmv(w, &mut tmp);
            for i in 0..n {
                rc[i] = -(rc[i] + tmp[i]);
            }
        }
        self.solve_block(&mut rhs, nrhs)?;
        for c in 0..nrhs {
            y[c * n2 + n..(c + 1) * n2].copy_from_slice(&rhs[c * n..(c + 1) * n]);
        }
        Ok(())
    }
}
