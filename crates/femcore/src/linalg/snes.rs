//! Nonlinear solvers for `F(x) = 0` (port item L1; the role of PETSc `SNES`): Newton with a
//! backtracking line search and an optional Jacobian lag, Jacobian-free Newton–Krylov (JFNK) with
//! Eisenstat–Walker forcing, Picard iteration and Anderson acceleration of fixed-point maps.
//!
//! Uses: temperature-dependent conductivity, Kerr and thermo-optic nonlinearities, photothermal
//! coupling. All solvers are generic over real and complex scalars; for complex `x`, `F` must be
//! *complex-analytic* (its Jacobian a complex matrix); non-analytic maps such as `|u|²u` are solved as a
//! real system of twice the size.
//!
//! * [`newton`]: `J(x_k) d = −F(x_k)` by sparse direct factorisation (one symbolic analysis for the
//!   whole solve, values replaced every Jacobian evaluation), step `x ← x + α d` with `α` from quadratic
//!   backtracking on `½‖F‖²` (Armijo, `c = 1e-4`) or `α = 1`. `jacobian_lag = L` reuses the Jacobian and
//!   its factorisation for `L` iterations (modified Newton: fewer factorisations, linear convergence).
//! * [`jfnk`]: the Jacobian-vector product is a forward difference `(F(x + εv) − F(x))/ε`,
//!   the linear system is solved by GMRES to the Eisenstat–Walker tolerance, and any
//!   [`Preconditioner`] (an LU or AMG of an approximate Jacobian) can be supplied.
//! * [`picard`], [`anderson`]: fixed-point maps `x ← G(x)`; Anderson (type II, Walker & Ni 2011) mixes
//!   the last `m` residuals by a least-squares problem solved with QR (modified Gram–Schmidt).
//!
//! Convergence tests follow PETSc: `‖F‖ ≤ max(rtol·‖F₀‖, atol)`; reasons are reported, never hidden.

use crate::linalg::csr::Csr;
use crate::linalg::direct::{Definiteness, ShiftedFactorization, ShiftedSolver, SolverError};
use crate::linalg::faer_glue::FaerScalar;
use crate::linalg::ksp::{ConvergedReason, Gmres, GmresOptions, PcSide, Tolerances};
use crate::linalg::linop::{FnOperator, Identity, LinearOperator, Preconditioner};
use crate::linalg::scalar::{Scalar, C64};
use crate::linalg::vecops::{dotc, norm2};
use std::cell::RefCell;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Reason {
    ConvergedRtol,
    ConvergedAtol,
    /// The step became smaller than `stol·‖x‖` *and* `‖F‖ ≤ √rtol·‖F₀‖` (unlike PETSc's `snes_stol` test, a negligible step
    /// with a large residual is reported as [`Reason::DivergedStagnation`]).
    ConvergedStep,
    DivergedMaxIt,
    /// The line search could not reduce `‖F‖`.
    DivergedLineSearch,
    /// The step became negligible while `‖F‖` is still far from the tolerance (PETSc would call this converged).
    DivergedStagnation,
    /// `F` returned NaN or infinity.
    DivergedFunctionNorm,
    /// The linear solve failed (singular Jacobian or Krylov breakdown).
    DivergedLinearSolve,
}

impl Reason {
    pub fn is_converged(self) -> bool {
        matches!(
            self,
            Reason::ConvergedRtol | Reason::ConvergedAtol | Reason::ConvergedStep
        )
    }
}

#[derive(Debug, Clone)]
pub struct NonlinearResult<T> {
    pub x: Vec<T>,
    pub reason: Reason,
    pub iterations: usize,
    /// `‖F(x_k)‖` for `k = 0 ..= iterations`.
    pub residual_norms: Vec<f64>,
    pub function_evals: usize,
    pub jacobian_evals: usize,
    /// Numeric factorisations (Newton) and symbolic analyses.
    pub factorizations: usize,
    pub symbolic_analyses: usize,
    /// Krylov iterations in total (JFNK).
    pub linear_iterations: usize,
    /// Backtracking steps taken in total.
    pub backtracks: usize,
}

impl<T> NonlinearResult<T> {
    pub fn converged(&self) -> bool {
        self.reason.is_converged()
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum LineSearch {
    /// Full steps.
    None,
    /// Quadratic backtracking with Armijo constant `c` and a floor on the step length.
    Backtracking { c: f64, alpha_min: f64 },
}

impl Default for LineSearch {
    fn default() -> Self {
        LineSearch::Backtracking {
            c: 1e-4,
            alpha_min: 1e-10,
        }
    }
}

#[derive(Debug, Clone)]
pub struct NewtonOptions {
    pub rtol: f64,
    pub atol: f64,
    /// Stop when `‖αd‖ ≤ stol·‖x‖` (default 1e-12, a stagnation guard).
    pub stol: f64,
    pub max_it: usize,
    pub line_search: LineSearch,
    /// Jacobian re-evaluated and refactorised every `jacobian_lag` iterations (1 = every iteration).
    pub jacobian_lag: usize,
    pub definiteness: Definiteness,
}

impl Default for NewtonOptions {
    fn default() -> Self {
        Self {
            rtol: 1e-8,
            atol: 1e-50,
            stol: 1e-12,
            max_it: 50,
            line_search: LineSearch::default(),
            jacobian_lag: 1,
            definiteness: Definiteness::General,
        }
    }
}

fn axpy_into<T: Scalar>(x: &[T], alpha: f64, d: &[T], out: &mut [T]) {
    for ((o, &xi), &di) in out.iter_mut().zip(x).zip(d) {
        *o = xi + di.scale(alpha);
    }
}

struct Tracker<T> {
    norms: Vec<f64>,
    fevals: usize,
    _p: std::marker::PhantomData<T>,
}

fn converged(norm: f64, f0: f64, rtol: f64, atol: f64) -> Option<Reason> {
    if norm <= atol {
        Some(Reason::ConvergedAtol)
    } else if norm <= rtol * f0 {
        Some(Reason::ConvergedRtol)
    } else {
        None
    }
}

/// Quadratic backtracking on `φ(α) = ½‖F(x + αd)‖²`; returns `(α, ‖F‖, backtracks)` or `None` on failure.
#[allow(clippy::too_many_arguments)]
fn backtrack<T: Scalar>(
    f: &mut dyn FnMut(&[T], &mut [T]),
    x: &[T],
    d: &[T],
    fnorm: f64,
    ls: LineSearch,
    trial: &mut [T],
    ftrial: &mut [T],
    fevals: &mut usize,
) -> Option<(f64, f64, usize)> {
    match ls {
        LineSearch::None => {
            axpy_into(x, 1.0, d, trial);
            f(trial, ftrial);
            *fevals += 1;
            let nn = norm2(ftrial);
            if nn.is_finite() {
                Some((1.0, nn, 0))
            } else {
                None
            }
        }
        LineSearch::Backtracking { c, alpha_min } => {
            let phi0 = fnorm * fnorm;
            let (mut alpha, mut bt) = (1.0f64, 0usize);
            loop {
                axpy_into(x, alpha, d, trial);
                f(trial, ftrial);
                *fevals += 1;
                let nn = norm2(ftrial);
                // exact Newton direction: ‖F + αJd‖ = (1 − α)‖F‖, so ½-merit slope is −‖F‖²
                if nn.is_finite() && nn * nn <= (1.0 - 2.0 * c * alpha) * phi0 {
                    return Some((alpha, nn, bt));
                }
                if alpha <= alpha_min {
                    return None;
                }
                // minimiser of the quadratic through φ(0), φ'(0) = −2φ0 (in ‖F‖² units) and φ(α)
                let phi_a = if nn.is_finite() {
                    nn * nn
                } else {
                    f64::INFINITY
                };
                let denom = phi_a - phi0 + 2.0 * phi0 * alpha;
                let next = if denom > 0.0 && phi_a.is_finite() {
                    phi0 * alpha * alpha / denom
                } else {
                    0.1 * alpha
                };
                alpha = next.clamp(0.1 * alpha, 0.5 * alpha).max(alpha_min * 0.5);
                bt += 1;
            }
        }
    }
}

/// Newton's method with a sparse direct linear solve (see the module docs).
pub fn newton<T: FaerScalar>(
    f: &mut dyn FnMut(&[T], &mut [T]),
    jac: &mut dyn FnMut(&[T]) -> Csr<T>,
    x0: &[T],
    opts: &NewtonOptions,
) -> Result<NonlinearResult<T>, SolverError> {
    let n = x0.len();
    let mut x = x0.to_vec();
    let (mut fx, mut trial, mut ftrial, mut d) = (
        vec![T::ZERO; n],
        vec![T::ZERO; n],
        vec![T::ZERO; n],
        vec![T::ZERO; n],
    );
    let mut tr = Tracker::<T> {
        norms: Vec::new(),
        fevals: 0,
        _p: Default::default(),
    };
    f(&x, &mut fx);
    tr.fevals += 1;
    let mut fnorm = norm2(&fx);
    let f0 = fnorm;
    tr.norms.push(fnorm);
    let (mut jevals, mut backtracks, mut iterations) = (0usize, 0usize, 0usize);
    let mut fac: Option<ShiftedFactorization<T>> = None;
    let mut since_jac = usize::MAX;
    let mut reason = if !fnorm.is_finite() {
        Some(Reason::DivergedFunctionNorm)
    } else {
        converged(fnorm, f0, opts.rtol, opts.atol)
    };
    while reason.is_none() {
        if iterations >= opts.max_it {
            reason = Some(Reason::DivergedMaxIt);
            break;
        }
        if since_jac >= opts.jacobian_lag.max(1) {
            let j = jac(&x);
            jevals += 1;
            let ff = match fac.as_mut() {
                Some(ff) => {
                    ff.replace_matrices(&j, None)?;
                    ff
                }
                None => fac.insert(ShiftedFactorization::new(&j, None, opts.definiteness)?),
            };
            if ff.set_shift(T::ZERO).is_err() {
                reason = Some(Reason::DivergedLinearSolve);
                break;
            }
            since_jac = 0;
        }
        since_jac += 1;
        for (di, fi) in d.iter_mut().zip(&fx) {
            *di = -*fi;
        }
        fac.as_ref()
            .ok_or(SolverError::NotFactored)?
            .solve_block_in_place(&mut d, 1)?;
        if d.iter().any(|v| !v.is_finite()) {
            reason = Some(Reason::DivergedLinearSolve);
            break;
        }
        let Some((alpha, new_norm, bt)) = backtrack(
            f,
            &x,
            &d,
            fnorm,
            opts.line_search,
            &mut trial,
            &mut ftrial,
            &mut tr.fevals,
        ) else {
            reason = Some(if ftrial.iter().any(|v| !v.is_finite()) {
                Reason::DivergedFunctionNorm
            } else {
                Reason::DivergedLineSearch
            });
            break;
        };
        backtracks += bt;
        let step = alpha * norm2(&d);
        x.copy_from_slice(&trial);
        fx.copy_from_slice(&ftrial);
        fnorm = new_norm;
        iterations += 1;
        tr.norms.push(fnorm);
        reason = converged(fnorm, f0, opts.rtol, opts.atol);
        if reason.is_none() && step <= opts.stol * norm2(&x).max(f64::MIN_POSITIVE) {
            reason = Some(if fnorm <= opts.rtol.sqrt() * f0 {
                Reason::ConvergedStep
            } else {
                Reason::DivergedStagnation
            });
        }
    }
    let (fz, sy) = fac.as_ref().map_or((0, 0), |ff| {
        (ff.stats().numeric_count, ff.stats().symbolic_count)
    });
    Ok(NonlinearResult {
        x,
        reason: reason.unwrap(),
        iterations,
        residual_norms: tr.norms,
        function_evals: tr.fevals,
        jacobian_evals: jevals,
        factorizations: fz,
        symbolic_analyses: sy,
        linear_iterations: 0,
        backtracks,
    })
}

// ---------------------------------------------------------------------------------------------
// JFNK
// ---------------------------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Forcing {
    Fixed(f64),
    /// Eisenstat–Walker choice 2: `η_k = γ (‖F_k‖/‖F_{k−1}‖)^α`, `γ = 1`, `α = (1+√5)/2`, clipped to `[1e-6, 0.9]`
    /// and safeguarded against a too fast decrease.
    EisenstatWalker2,
}

#[derive(Debug, Clone)]
pub struct JfnkOptions {
    pub rtol: f64,
    pub atol: f64,
    pub max_it: usize,
    pub line_search: LineSearch,
    pub forcing: Forcing,
    /// GMRES restart and iteration cap per Newton step.
    pub restart: usize,
    pub max_linear_it: usize,
}

impl Default for JfnkOptions {
    fn default() -> Self {
        Self {
            rtol: 1e-8,
            atol: 1e-50,
            max_it: 50,
            line_search: LineSearch::default(),
            forcing: Forcing::EisenstatWalker2,
            restart: 30,
            max_linear_it: 100,
        }
    }
}

/// Jacobian-free Newton–Krylov. `pc` approximates `J⁻¹` (identity if `None`), is applied from the *right* (so the
/// forcing tolerance bounds the true linear residual) and is fixed for the solve.
pub fn jfnk<T: Scalar>(
    f: &mut dyn FnMut(&[T], &mut [T]),
    x0: &[T],
    pc: Option<&dyn Preconditioner<T>>,
    opts: &JfnkOptions,
) -> NonlinearResult<T> {
    let n = x0.len();
    let mut x = x0.to_vec();
    let (mut fx, mut trial, mut ftrial, mut d) = (
        vec![T::ZERO; n],
        vec![T::ZERO; n],
        vec![T::ZERO; n],
        vec![T::ZERO; n],
    );
    let f_cell = RefCell::new(&mut *f);
    let fevals_cell = RefCell::new(0usize);
    let mut tr = Tracker::<T> {
        norms: Vec::new(),
        fevals: 0,
        _p: Default::default(),
    };
    (f_cell.borrow_mut())(&x, &mut fx);
    *fevals_cell.borrow_mut() += 1;
    let mut fnorm = norm2(&fx);
    let (f0, mut fprev) = (fnorm, fnorm);
    tr.norms.push(fnorm);
    let (mut linear_its, mut backtracks, mut iterations) = (0usize, 0usize, 0usize);
    let mut eta = match opts.forcing {
        Forcing::Fixed(e) => e,
        Forcing::EisenstatWalker2 => 0.3,
    };
    let mut reason = if !fnorm.is_finite() {
        Some(Reason::DivergedFunctionNorm)
    } else {
        converged(fnorm, f0, opts.rtol, opts.atol)
    };
    let ident = Identity;
    let pcr: &dyn Preconditioner<T> = pc.unwrap_or(&ident);
    while reason.is_none() {
        if iterations >= opts.max_it {
            reason = Some(Reason::DivergedMaxIt);
            break;
        }
        if iterations > 0 && opts.forcing == Forcing::EisenstatWalker2 {
            {
                let ratio = fnorm / fprev.max(f64::MIN_POSITIVE);
                let alpha = 0.5 * (1.0 + 5.0f64.sqrt());
                let mut e = ratio.powf(alpha);
                // safeguard: do not let the tolerance drop faster than the previous one allows
                let prev_pow = eta.powf(alpha);
                if prev_pow > 0.1 {
                    e = e.max(prev_pow);
                }
                eta = e.clamp(1e-6, 0.9);
            }
        }
        let (xs, fxs) = (x.clone(), fx.clone());
        let xnorm = norm2(&xs);
        // J v ≈ (F(x + εv) − F(x)) / ε
        let jv = |v: &[T], out: &mut [T]| {
            let vn = norm2(v);
            if vn == 0.0 {
                out.fill(T::ZERO);
                return;
            }
            let eps = f64::EPSILON.sqrt() * (1.0 + xnorm) / vn;
            let pert: Vec<T> = xs.iter().zip(v).map(|(&a, &b)| a + b.scale(eps)).collect();
            (f_cell.borrow_mut())(&pert, out);
            *fevals_cell.borrow_mut() += 1;
            for (o, &f0i) in out.iter_mut().zip(&fxs) {
                *o = (*o - f0i).scale(1.0 / eps);
            }
        };
        let op = FnOperator::new(n, jv);
        let rhs: Vec<T> = fx.iter().map(|&v| -v).collect();
        let mut gm = Gmres::<T>::new(GmresOptions {
            tol: Tolerances {
                rtol: eta,
                atol: 1e-50,
                max_it: opts.max_linear_it,
                ..Default::default()
            },
            restart: opts.restart,
            // right preconditioning: the Krylov residual is the *true* linear residual, which is what the
            // forcing term `η` (inexact-Newton theory) refers to
            side: PcSide::Right,
            ..Default::default()
        });
        d.fill(T::ZERO);
        let info = gm.solve(&op, pcr, &rhs, &mut d);
        linear_its += info.iterations;
        if matches!(
            info.reason,
            ConvergedReason::DivergedBreakdown | ConvergedReason::DivergedNanOrInf
        ) || d.iter().any(|v| !v.is_finite())
        {
            reason = Some(Reason::DivergedLinearSolve);
            break;
        }
        let mut fe = 0usize;
        let ls = {
            let mut fb = |a: &[T], b: &mut [T]| (f_cell.borrow_mut())(a, b);
            backtrack(
                &mut fb,
                &x,
                &d,
                fnorm,
                opts.line_search,
                &mut trial,
                &mut ftrial,
                &mut fe,
            )
        };
        *fevals_cell.borrow_mut() += fe;
        let Some((alpha, new_norm, bt)) = ls else {
            reason = Some(if ftrial.iter().any(|v| !v.is_finite()) {
                Reason::DivergedFunctionNorm
            } else {
                Reason::DivergedLineSearch
            });
            break;
        };
        let _ = alpha;
        backtracks += bt;
        x.copy_from_slice(&trial);
        fx.copy_from_slice(&ftrial);
        fprev = fnorm;
        fnorm = new_norm;
        iterations += 1;
        tr.norms.push(fnorm);
        reason = converged(fnorm, f0, opts.rtol, opts.atol);
    }
    tr.fevals = *fevals_cell.borrow();
    NonlinearResult {
        x,
        reason: reason.unwrap(),
        iterations,
        residual_norms: tr.norms,
        function_evals: tr.fevals,
        jacobian_evals: 0,
        factorizations: 0,
        symbolic_analyses: 0,
        linear_iterations: linear_its,
        backtracks,
    }
}

// ---------------------------------------------------------------------------------------------
// Fixed-point iterations
// ---------------------------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct FixedPointOptions {
    pub rtol: f64,
    pub atol: f64,
    pub max_it: usize,
    /// Relaxation `β` (1 = plain Picard step `x ← G(x)`).
    pub beta: f64,
    /// Anderson depth `m` (0 = plain Picard).
    pub depth: usize,
}

impl Default for FixedPointOptions {
    fn default() -> Self {
        Self {
            rtol: 1e-8,
            atol: 1e-50,
            max_it: 500,
            beta: 1.0,
            depth: 0,
        }
    }
}

/// Picard iteration `x ← x + β (G(x) − x)`.
pub fn picard<T: Scalar>(
    g: &mut dyn FnMut(&[T], &mut [T]),
    x0: &[T],
    opts: &FixedPointOptions,
) -> NonlinearResult<T> {
    anderson(
        g,
        x0,
        &FixedPointOptions {
            depth: 0,
            ..opts.clone()
        },
    )
}

/// Anderson acceleration of `x ← G(x)` (type II, depth `opts.depth`); depth 0 is Picard. The residual
/// is `f_k = G(x_k) − x_k` and the test is `‖f_k‖ ≤ max(rtol‖f_0‖, atol)`.
pub fn anderson<T: Scalar>(
    g: &mut dyn FnMut(&[T], &mut [T]),
    x0: &[T],
    opts: &FixedPointOptions,
) -> NonlinearResult<T> {
    let n = x0.len();
    let mut x = x0.to_vec();
    let mut gx = vec![T::ZERO; n];
    let mut fk = vec![T::ZERO; n];
    let mut norms = Vec::new();
    let (mut dx, mut df): (Vec<Vec<T>>, Vec<Vec<T>>) = (Vec::new(), Vec::new());
    let (mut x_prev, mut f_prev): (Option<Vec<T>>, Option<Vec<T>>) = (None, None);
    let mut fevals = 0usize;
    let mut iterations = 0usize;
    let mut f0 = 0.0;
    let reason = loop {
        g(&x, &mut gx);
        fevals += 1;
        for i in 0..n {
            fk[i] = gx[i] - x[i];
        }
        let fnorm = norm2(&fk);
        if iterations == 0 {
            f0 = fnorm;
        }
        norms.push(fnorm);
        if !fnorm.is_finite() {
            break Reason::DivergedFunctionNorm;
        }
        if let Some(r) = converged(fnorm, f0, opts.rtol, opts.atol) {
            break r;
        }
        if iterations >= opts.max_it {
            break Reason::DivergedMaxIt;
        }
        // update the difference histories
        if let (Some(xp), Some(fp)) = (&x_prev, &f_prev) {
            dx.push(x.iter().zip(xp).map(|(&a, &b)| a - b).collect());
            df.push(fk.iter().zip(fp).map(|(&a, &b)| a - b).collect());
            if dx.len() > opts.depth {
                dx.remove(0);
                df.remove(0);
            }
        }
        x_prev = Some(x.clone());
        f_prev = Some(fk.clone());
        let mut next: Vec<T> = (0..n).map(|i| x[i] + fk[i].scale(opts.beta)).collect();
        if opts.depth > 0 && !df.is_empty() {
            // least squares  min_γ ‖f_k − ΔF γ‖  by modified Gram–Schmidt QR, dropping dependent columns
            let m = df.len();
            let mut q: Vec<Vec<T>> = Vec::with_capacity(m);
            let mut r = vec![vec![T::ZERO; m]; m];
            let mut keep: Vec<usize> = Vec::new();
            for (j, col) in df.iter().enumerate() {
                let mut v = col.clone();
                let scale = norm2(&v).max(f64::MIN_POSITIVE);
                for (qi, &ki) in q.iter().zip(&keep) {
                    let h = crate::linalg::vecops::dotc(qi, &v);
                    r[ki][j] = h;
                    for (vv, qq) in v.iter_mut().zip(qi) {
                        *vv -= h * *qq;
                    }
                }
                let nv = norm2(&v);
                if nv > 1e-10 * scale {
                    v.iter_mut().for_each(|e| *e = e.scale(1.0 / nv));
                    r[j][j] = T::from_f64(nv);
                    q.push(v);
                    keep.push(j);
                }
            }
            let rhs: Vec<T> = q
                .iter()
                .map(|qi| crate::linalg::vecops::dotc(qi, &fk))
                .collect();
            // back substitution on the kept columns
            let k = keep.len();
            let mut gamma = vec![T::ZERO; m];
            for a in (0..k).rev() {
                let ia = keep[a];
                let mut s = rhs[a];
                for b in a + 1..k {
                    s -= r[ia][keep[b]] * gamma[keep[b]];
                }
                gamma[ia] = s / r[ia][ia];
            }
            for (j, gj) in gamma.iter().enumerate() {
                for i in 0..n {
                    next[i] -= (dx[j][i] + df[j][i].scale(opts.beta)) * *gj;
                }
            }
        }
        x = next;
        iterations += 1;
    };
    NonlinearResult {
        x,
        reason,
        iterations,
        residual_norms: norms,
        function_evals: fevals,
        jacobian_evals: 0,
        factorizations: 0,
        symbolic_analyses: 0,
        linear_iterations: 0,
        backtracks: 0,
    }
}

// ---------------------------------------------------------------------------------------------
// Jacobian-free Newton–Krylov with Walker–Pernice JVP and Armijo cubic-backtracking line search
// ---------------------------------------------------------------------------------------------

/// Walker–Pernice (1998) directional finite-difference perturbation size
/// `ε = fd_eps · sqrt(1 + ‖x‖₂) / ‖v‖₂`, safeguarded against floating-point absorption at very
/// large `‖x‖₂`.
#[inline]
pub fn walker_pernice_step(x_norm: f64, v_norm: f64, fd_eps: f64) -> f64 {
    let wp_num = fd_eps * (1.0 + x_norm).sqrt();
    let floor_num = 1e-12 * x_norm;
    wp_num.max(floor_num) / v_norm
}

/// Options for [`newton_krylov`] (Jacobian-free Newton–Krylov with Walker–Pernice JVP step sizing,
/// right-preconditioned `Gmres`, and Armijo cubic-backtracking line search).
#[derive(Debug, Clone)]
pub struct NewtonKrylovOptions {
    pub rtol: f64,
    pub atol: f64,
    /// Stagnation guard: stop when `‖αd‖₂ ≤ stol·‖x‖₂` (default `1e-12`).
    pub stol: f64,
    pub max_it: usize,
    pub forcing: Forcing,
    /// GMRES restart dimension per Newton step.
    pub restart: usize,
    /// Maximum GMRES iterations per Newton step.
    pub max_linear_it: usize,
    /// Armijo sufficient-decrease constant `c` on `φ(α) = ½‖F(x + αd)‖₂²` (default `1e-4`).
    pub armijo_c: f64,
    /// Minimum step length floor during cubic backtracking (default `1e-10`).
    pub alpha_min: f64,
    /// Enable Armijo cubic-backtracking line search (`true`, default) or take full steps (`false`).
    pub use_line_search: bool,
    /// Base perturbation constant for Walker–Pernice JVP (default `sqrt(f64::EPSILON)`).
    pub fd_eps: f64,
}

impl Default for NewtonKrylovOptions {
    fn default() -> Self {
        Self {
            rtol: 1e-8,
            atol: 1e-50,
            stol: 1e-12,
            max_it: 50,
            forcing: Forcing::EisenstatWalker2,
            restart: 30,
            max_linear_it: 100,
            armijo_c: 1e-4,
            alpha_min: 1e-10,
            use_line_search: true,
            fd_eps: f64::EPSILON.sqrt(),
        }
    }
}

/// Armijo line search with safeguarded quadratic (first backtrack) and cubic (subsequent
/// backtracks) interpolation on `φ(α) = ½‖F(x + αd)‖₂²`.
#[allow(clippy::too_many_arguments)]
fn cubic_backtrack<T: Scalar>(
    f: &mut dyn FnMut(&[T], &mut [T]),
    x: &[T],
    d: &[T],
    fnorm: f64,
    slope: f64,
    c: f64,
    alpha_min: f64,
    use_line_search: bool,
    trial: &mut [T],
    ftrial: &mut [T],
    fevals: &mut usize,
) -> Option<(f64, f64, usize)> {
    if !use_line_search {
        axpy_into(x, 1.0, d, trial);
        f(trial, ftrial);
        *fevals += 1;
        let nn = norm2(ftrial);
        return if nn.is_finite() {
            Some((1.0, nn, 0))
        } else {
            None
        };
    }
    let phi0 = 0.5 * fnorm * fnorm;
    let dphi0 = if slope.is_finite() && slope < -1e-12 * phi0 {
        slope
    } else {
        -2.0 * phi0
    };
    let mut alpha = 1.0_f64;
    let mut prev: Option<(f64, f64)> = None;
    let mut bt = 0usize;
    loop {
        axpy_into(x, alpha, d, trial);
        f(trial, ftrial);
        *fevals += 1;
        let nn = norm2(ftrial);
        let phi_curr = if nn.is_finite() {
            0.5 * nn * nn
        } else {
            f64::INFINITY
        };
        if nn.is_finite() && phi_curr <= phi0 + c * alpha * dphi0 {
            return Some((alpha, nn, bt));
        }
        if alpha <= alpha_min {
            return None;
        }
        let next = match prev {
            None => {
                // Quadratic minimiser through (0, phi0), dphi0, (alpha, phi_curr).
                let denom = 2.0 * (phi_curr - phi0 - dphi0 * alpha);
                if denom > 0.0 && phi_curr.is_finite() {
                    -dphi0 * alpha * alpha / denom
                } else {
                    0.5 * alpha
                }
            }
            Some((alpha_prev, phi_prev)) => {
                // Cubic minimiser through (0, phi0), dphi0, (alpha_prev, phi_prev), (alpha, phi_curr).
                let da = alpha - alpha_prev;
                if phi_curr.is_finite() && phi_prev.is_finite() && da.abs() > 1e-30 {
                    let r_c = (phi_curr - phi0 - dphi0 * alpha) / (alpha * alpha);
                    let r_p = (phi_prev - phi0 - dphi0 * alpha_prev) / (alpha_prev * alpha_prev);
                    let a = (r_c - r_p) / da;
                    let b = (-alpha_prev * r_c + alpha * r_p) / da;
                    if a.abs() <= 1e-30 * (b.abs() + dphi0.abs()) {
                        if b > 0.0 {
                            -dphi0 / (2.0 * b)
                        } else {
                            0.5 * alpha
                        }
                    } else {
                        let disc = b * b - 3.0 * a * dphi0;
                        if disc >= 0.0 {
                            (-b + disc.sqrt()) / (3.0 * a)
                        } else {
                            0.5 * alpha
                        }
                    }
                } else {
                    0.5 * alpha
                }
            }
        };
        let clamped = if next.is_finite() {
            next.clamp(0.1 * alpha, 0.5 * alpha)
        } else {
            0.5 * alpha
        };
        prev = Some((alpha, phi_curr));
        alpha = clamped.max(alpha_min * 0.5);
        bt += 1;
    }
}

/// Jacobian-free Newton–Krylov solver using Walker–Pernice directional finite-difference JVPs
/// `(F(x + ε v) − F(x)) / ε`, right-preconditioned [`Gmres`], Eisenstat–Walker forcing, and an
/// Armijo cubic-backtracking line search.
///
/// Supply an optional right [`Preconditioner`] `pc` approximating `J(x)⁻¹` (or `None` for
/// unpreconditioned GMRES).
pub fn newton_krylov<T: Scalar>(
    f: &mut dyn FnMut(&[T], &mut [T]),
    x0: &[T],
    pc: Option<&dyn Preconditioner<T>>,
    opts: &NewtonKrylovOptions,
) -> NonlinearResult<T> {
    let n = x0.len();
    let mut x = x0.to_vec();
    let (mut fx, mut trial, mut ftrial, mut d, mut jd) = (
        vec![T::ZERO; n],
        vec![T::ZERO; n],
        vec![T::ZERO; n],
        vec![T::ZERO; n],
        vec![T::ZERO; n],
    );
    let f_cell = RefCell::new(&mut *f);
    let fevals_cell = RefCell::new(0usize);
    let mut norms = Vec::new();
    (f_cell.borrow_mut())(&x, &mut fx);
    *fevals_cell.borrow_mut() += 1;
    let mut fnorm = norm2(&fx);
    let (f0, mut fprev) = (fnorm, fnorm);
    norms.push(fnorm);
    let (mut linear_its, mut backtracks, mut iterations) = (0usize, 0usize, 0usize);
    let mut eta = match opts.forcing {
        Forcing::Fixed(e) => e,
        Forcing::EisenstatWalker2 => 0.3,
    };
    let mut reason = if !fnorm.is_finite() {
        Some(Reason::DivergedFunctionNorm)
    } else {
        converged(fnorm, f0, opts.rtol, opts.atol)
    };
    let ident = Identity;
    let pcr: &dyn Preconditioner<T> = pc.unwrap_or(&ident);
    let fd_eps = if opts.fd_eps > 0.0 && opts.fd_eps.is_finite() {
        opts.fd_eps
    } else {
        f64::EPSILON.sqrt()
    };

    while reason.is_none() {
        if iterations >= opts.max_it {
            reason = Some(Reason::DivergedMaxIt);
            break;
        }
        if iterations > 0 && opts.forcing == Forcing::EisenstatWalker2 {
            let ratio = fnorm / fprev.max(f64::MIN_POSITIVE);
            let alpha = 0.5 * (1.0 + 5.0_f64.sqrt());
            let mut e = ratio.powf(alpha);
            let prev_pow = eta.powf(alpha);
            if prev_pow > 0.1 {
                e = e.max(prev_pow);
            }
            eta = e.clamp(1e-6, 0.9);
        }

        let (xs, fxs) = (x.clone(), fx.clone());
        let xnorm = norm2(&xs);
        let (lin_ok, slope) = {
            let jv = |v: &[T], out: &mut [T]| {
                let vn = norm2(v);
                if vn == 0.0 {
                    out.fill(T::ZERO);
                    return;
                }
                let eps = walker_pernice_step(xnorm, vn, fd_eps);
                let pert: Vec<T> = xs.iter().zip(v).map(|(&a, &b)| a + b.scale(eps)).collect();
                (f_cell.borrow_mut())(&pert, out);
                *fevals_cell.borrow_mut() += 1;
                for (o, &f0i) in out.iter_mut().zip(&fxs) {
                    *o = (*o - f0i).scale(1.0 / eps);
                }
            };
            let op = FnOperator::new(n, &jv);
            let rhs: Vec<T> = fx.iter().map(|&v| -v).collect();
            let mut gm = Gmres::<T>::new(GmresOptions {
                tol: Tolerances {
                    rtol: eta,
                    atol: 1e-50,
                    max_it: opts.max_linear_it,
                    ..Default::default()
                },
                restart: opts.restart.max(2),
                side: PcSide::Right,
                ..Default::default()
            });
            d.fill(T::ZERO);
            let info = gm.solve(&op, pcr, &rhs, &mut d);
            linear_its += info.iterations;
            let ok = !matches!(
                info.reason,
                ConvergedReason::DivergedBreakdown | ConvergedReason::DivergedNanOrInf
            ) && d.iter().all(|v| v.is_finite());
            let sl = if ok && opts.use_line_search {
                jv(&d, &mut jd);
                dotc(&fx, &jd).re()
            } else {
                -(fnorm * fnorm)
            };
            (ok, sl)
        };
        if !lin_ok {
            reason = Some(Reason::DivergedLinearSolve);
            break;
        }

        let mut fe = 0usize;
        let ls = {
            let mut fb = |a: &[T], b: &mut [T]| (f_cell.borrow_mut())(a, b);
            cubic_backtrack(
                &mut fb,
                &x,
                &d,
                fnorm,
                slope,
                opts.armijo_c,
                opts.alpha_min,
                opts.use_line_search,
                &mut trial,
                &mut ftrial,
                &mut fe,
            )
        };
        *fevals_cell.borrow_mut() += fe;
        let Some((alpha, new_norm, bt)) = ls else {
            reason = Some(if ftrial.iter().any(|v| !v.is_finite()) {
                Reason::DivergedFunctionNorm
            } else {
                Reason::DivergedLineSearch
            });
            break;
        };
        backtracks += bt;
        let step = alpha * norm2(&d);
        x.copy_from_slice(&trial);
        fx.copy_from_slice(&ftrial);
        fprev = fnorm;
        fnorm = new_norm;
        iterations += 1;
        norms.push(fnorm);
        reason = converged(fnorm, f0, opts.rtol, opts.atol);
        if reason.is_none() && step <= opts.stol * norm2(&x).max(f64::MIN_POSITIVE) {
            reason = Some(if fnorm <= opts.rtol.sqrt() * f0 {
                Reason::ConvergedStep
            } else {
                Reason::DivergedStagnation
            });
        }
    }

    let function_evals = *fevals_cell.borrow();
    NonlinearResult {
        x,
        reason: reason.unwrap(),
        iterations,
        residual_norms: norms,
        function_evals,
        jacobian_evals: 0,
        factorizations: 0,
        symbolic_analyses: 0,
        linear_iterations: linear_its,
        backtracks,
    }
}

// ---------------------------------------------------------------------------------------------
// 2n real-split Wirtinger preconditioner adapter (C^n <-> R^{2n})
// ---------------------------------------------------------------------------------------------

/// Storage ordering of the `C^n <-> R^{2n}` real-split isomorphism for complex nonlinear systems.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum RealSplitLayout {
    /// Block layout `[Re(z_0), ..., Re(z_{n-1}), Im(z_0), ..., Im(z_{n-1})]`.
    #[default]
    Blocked,
    /// Interleaved layout `[Re(z_0), Im(z_0), Re(z_1), Im(z_1), ...]`.
    Interleaved,
}

/// Maps `z ∈ C^n` into `out ∈ R^{2n}` according to `layout`.
pub fn complex_to_real_split(z: &[C64], layout: RealSplitLayout, out: &mut [f64]) {
    let n = z.len();
    assert_eq!(out.len(), 2 * n, "real-split buffer length must be 2 * n");
    match layout {
        RealSplitLayout::Blocked => {
            for (i, &zi) in z.iter().enumerate() {
                out[i] = zi.re;
                out[n + i] = zi.im;
            }
        }
        RealSplitLayout::Interleaved => {
            for (i, &zi) in z.iter().enumerate() {
                out[2 * i] = zi.re;
                out[2 * i + 1] = zi.im;
            }
        }
    }
}

/// Maps `u ∈ R^{2n}` back into `out ∈ C^n` according to `layout`.
pub fn real_split_to_complex(u: &[f64], layout: RealSplitLayout, out: &mut [C64]) {
    let n = out.len();
    assert_eq!(u.len(), 2 * n, "real-split buffer length must be 2 * n");
    match layout {
        RealSplitLayout::Blocked => {
            for (i, zi) in out.iter_mut().enumerate() {
                *zi = C64::new(u[i], u[n + i]);
            }
        }
        RealSplitLayout::Interleaved => {
            for (i, zi) in out.iter_mut().enumerate() {
                *zi = C64::new(u[2 * i], u[2 * i + 1]);
            }
        }
    }
}

/// Builds the exact `2n × 2n` real Wirtinger Jacobian matrix representing the real-linear map
/// `v ↦ (∂F/∂z) v + (∂F/∂z̄) v̄` under the `C^n <-> R^{2n}` isomorphism:
///
/// ```text
/// [ Re(A + B)   Im(B - A) ] [ Re(v) ]
/// [ Im(A + B)   Re(A - B) ] [ Im(v) ]
/// ```
///
/// where `A = df_dz` and `B = df_dzbar` (if `None`, `B = 0`, giving the standard Cauchy–Riemann
/// real-equivalent block matrix for holomorphic `F`).
pub fn wirtinger_real_matrix(
    df_dz: &Csr<C64>,
    df_dzbar: Option<&Csr<C64>>,
    layout: RealSplitLayout,
) -> Csr<f64> {
    let n = df_dz.nrows();
    assert_eq!(df_dz.ncols(), n, "df_dz must be square");
    if let Some(b) = df_dzbar {
        assert!(
            b.nrows() == n && b.ncols() == n,
            "df_dzbar must match df_dz dimension"
        );
    }
    let idx_re = |i: usize| match layout {
        RealSplitLayout::Blocked => i,
        RealSplitLayout::Interleaved => 2 * i,
    };
    let idx_im = |i: usize| match layout {
        RealSplitLayout::Blocked => n + i,
        RealSplitLayout::Interleaved => 2 * i + 1,
    };
    let extra = df_dzbar.map_or(0, Csr::nnz);
    let mut trip = Vec::with_capacity(4 * (df_dz.nnz() + extra));
    for i in 0..n {
        let (ri, ii) = (idx_re(i), idx_im(i));
        let (cols, vals) = df_dz.row(i);
        for (&j, &a) in cols.iter().zip(vals) {
            let (rj, ij) = (idx_re(j as usize), idx_im(j as usize));
            if a.re != 0.0 {
                trip.push((ri, rj, a.re));
                trip.push((ii, ij, a.re));
            }
            if a.im != 0.0 {
                trip.push((ri, ij, -a.im));
                trip.push((ii, rj, a.im));
            }
        }
    }
    if let Some(b_mat) = df_dzbar {
        for i in 0..n {
            let (ri, ii) = (idx_re(i), idx_im(i));
            let (cols, vals) = b_mat.row(i);
            for (&j, &b) in cols.iter().zip(vals) {
                let (rj, ij) = (idx_re(j as usize), idx_im(j as usize));
                if b.re != 0.0 {
                    trip.push((ri, rj, b.re));
                    trip.push((ii, ij, -b.re));
                }
                if b.im != 0.0 {
                    trip.push((ri, ij, b.im));
                    trip.push((ii, rj, b.im));
                }
            }
        }
    }
    Csr::from_triplets(2 * n, 2 * n, &trip).expect("valid 2n real-split Wirtinger CSR")
}

/// `2n` real-split Wirtinger preconditioner adapter implementing [`Preconditioner<C64>`] around
/// any real [`Preconditioner<f64>`] of dimension `2n`.
pub struct WirtingerPreconditioner<P> {
    n: usize,
    layout: RealSplitLayout,
    real_pc: P,
    scratch: RefCell<(Vec<f64>, Vec<f64>)>,
}

impl<P: Preconditioner<f64>> WirtingerPreconditioner<P> {
    pub fn new(n: usize, layout: RealSplitLayout, real_pc: P) -> Self {
        Self {
            n,
            layout,
            real_pc,
            scratch: RefCell::new((vec![0.0; 2 * n], vec![0.0; 2 * n])),
        }
    }

    pub fn dim(&self) -> usize {
        self.n
    }

    pub fn layout(&self) -> RealSplitLayout {
        self.layout
    }

    pub fn inner(&self) -> &P {
        &self.real_pc
    }
}

impl<P: Preconditioner<f64>> Preconditioner<C64> for WirtingerPreconditioner<P> {
    fn apply(&self, r: &[C64], z: &mut [C64]) {
        assert_eq!(r.len(), self.n);
        assert_eq!(z.len(), self.n);
        let mut guard = self.scratch.borrow_mut();
        let (r_real, z_real) = &mut *guard;
        complex_to_real_split(r, self.layout, r_real);
        self.real_pc.apply(r_real, z_real);
        real_split_to_complex(z_real, self.layout, z);
    }
}

/// `2n` real-split Wirtinger preconditioner adapter implementing [`Preconditioner<C64>`] around
/// any real [`LinearOperator<f64>`] of even dimension `2n` (e.g. a matrix-free approximate inverse).
pub struct WirtingerOperatorPreconditioner<O> {
    n: usize,
    layout: RealSplitLayout,
    real_op: O,
    scratch: RefCell<(Vec<f64>, Vec<f64>)>,
}

impl<O: LinearOperator<f64>> WirtingerOperatorPreconditioner<O> {
    pub fn new(layout: RealSplitLayout, real_op: O) -> Self {
        let dim2 = real_op.dim();
        assert_eq!(
            dim2 % 2,
            0,
            "WirtingerOperatorPreconditioner requires an even 2n operator dimension"
        );
        let n = dim2 / 2;
        Self {
            n,
            layout,
            real_op,
            scratch: RefCell::new((vec![0.0; dim2], vec![0.0; dim2])),
        }
    }

    pub fn dim(&self) -> usize {
        self.n
    }

    pub fn layout(&self) -> RealSplitLayout {
        self.layout
    }

    pub fn inner(&self) -> &O {
        &self.real_op
    }
}

impl<O: LinearOperator<f64>> Preconditioner<C64> for WirtingerOperatorPreconditioner<O> {
    fn apply(&self, r: &[C64], z: &mut [C64]) {
        assert_eq!(r.len(), self.n);
        assert_eq!(z.len(), self.n);
        let mut guard = self.scratch.borrow_mut();
        let (r_real, z_real) = &mut *guard;
        complex_to_real_split(r, self.layout, r_real);
        self.real_op.apply(r_real, z_real);
        real_split_to_complex(z_real, self.layout, z);
    }
}

/// Solves a general (possibly non-holomorphic, e.g. Kerr `|z|² z`) complex nonlinear system
/// `F(z) = 0` via [`newton_krylov`] in the real-split Wirtinger space `R^{2n}`, accepting an
/// optional real `2n`-dimensional [`Preconditioner<f64>`].
pub fn newton_krylov_wirtinger(
    f: &mut dyn FnMut(&[C64], &mut [C64]),
    x0: &[C64],
    layout: RealSplitLayout,
    pc_real: Option<&dyn Preconditioner<f64>>,
    opts: &NewtonKrylovOptions,
) -> NonlinearResult<C64> {
    let n = x0.len();
    let mut u0 = vec![0.0; 2 * n];
    complex_to_real_split(x0, layout, &mut u0);
    let mut z_buf = vec![C64::ZERO; n];
    let mut fz_buf = vec![C64::ZERO; n];
    let mut f_real = |u: &[f64], out: &mut [f64]| {
        real_split_to_complex(u, layout, &mut z_buf);
        f(&z_buf, &mut fz_buf);
        complex_to_real_split(&fz_buf, layout, out);
    };
    let res = newton_krylov(&mut f_real, &u0, pc_real, opts);
    let mut x_c = vec![C64::ZERO; n];
    real_split_to_complex(&res.x, layout, &mut x_c);
    NonlinearResult {
        x: x_c,
        reason: res.reason,
        iterations: res.iterations,
        residual_norms: res.residual_norms,
        function_evals: res.function_evals,
        jacobian_evals: res.jacobian_evals,
        factorizations: res.factorizations,
        symbolic_analyses: res.symbolic_analyses,
        linear_iterations: res.linear_iterations,
        backtracks: res.backtracks,
    }
}

#[cfg(test)]
#[allow(clippy::needless_range_loop)]
mod tests {
    use super::*;
    use crate::linalg::csr::laplacian_1d;
    use crate::linalg::rng::random_vector;

    struct LuPc<'a>(&'a ShiftedFactorization<f64>);

    impl Preconditioner<f64> for LuPc<'_> {
        fn apply(&self, r: &[f64], z: &mut [f64]) {
            z.copy_from_slice(r);
            self.0.solve_block_in_place(z, 1).unwrap();
        }
    }

    #[test]
    fn newton_krylov_converges_with_walker_pernice_and_cubic_backtracking() {
        // 1) Coupled atan system where full Newton steps diverge from x0 = 2.0: cubic backtracking rescues it.
        let n = 12;
        let mut f_atan = |x: &[f64], out: &mut [f64]| {
            for i in 0..n {
                out[i] = x[i].atan() + 0.08 * (x[i] - x[(i + 1) % n]);
            }
        };
        let x0_atan = vec![2.0; n];
        let res_atan = newton_krylov(
            &mut f_atan,
            &x0_atan,
            None,
            &NewtonKrylovOptions {
                rtol: 1e-11,
                max_it: 40,
                ..Default::default()
            },
        );
        assert!(
            res_atan.converged(),
            "atan newton_krylov failed: {:?}",
            res_atan.reason
        );
        assert!(
            res_atan.backtracks > 0,
            "expected cubic backtracking to engage"
        );
        assert!(
            res_atan.x.iter().all(|v| v.abs() < 1e-9),
            "solution {:?}",
            res_atan.x
        );

        // 2) Nonlinear 1D cubic PDE L u + u^3 - g = 0: compare unpreconditioned vs LU-preconditioned.
        let m = 80;
        let lap = laplacian_1d(m);
        let ustar: Vec<f64> = (1..=m)
            .map(|j| 2.0 * (std::f64::consts::PI * j as f64 / (m as f64 + 1.0)).sin())
            .collect();
        let mut g = vec![0.0; m];
        lap.spmv(&ustar, &mut g);
        for i in 0..m {
            g[i] += ustar[i].powi(3);
        }
        let mut f_cubic = |u: &[f64], out: &mut [f64]| {
            lap.spmv(u, out);
            for i in 0..m {
                out[i] += u[i].powi(3) - g[i];
            }
        };
        let x0: Vec<f64> = ustar.iter().map(|&v| 0.5 * v).collect();
        let opts = NewtonKrylovOptions {
            rtol: 1e-10,
            max_linear_it: 200,
            ..Default::default()
        };
        let plain = newton_krylov(&mut f_cubic, &x0, None, &opts);
        assert!(
            plain.converged(),
            "unpreconditioned newton_krylov failed: {:?}",
            plain.reason
        );
        let err_plain = plain
            .x
            .iter()
            .zip(&ustar)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
        assert!(err_plain < 1e-8, "err_plain = {err_plain:e}");

        // Approximate Jacobian at x0 as real LU preconditioner.
        let diag: Vec<(usize, usize, f64)> = (0..m).map(|i| (i, i, 3.0 * x0[i] * x0[i])).collect();
        let j0 = Csr::axpby(1.0, &lap, 1.0, &Csr::from_triplets(m, m, &diag).unwrap());
        let mut fac = ShiftedFactorization::new(&j0, None, Definiteness::General).unwrap();
        fac.set_shift(0.0).unwrap();
        let precond = newton_krylov(&mut f_cubic, &x0, Some(&LuPc(&fac)), &opts);
        assert!(
            precond.converged(),
            "preconditioned newton_krylov failed: {:?}",
            precond.reason
        );
        let err_pc = precond
            .x
            .iter()
            .zip(&ustar)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
        assert!(err_pc < 1e-8, "err_pc = {err_pc:e}");
        assert!(
            precond.linear_iterations * 2 < plain.linear_iterations,
            "expected preconditioner speedup: pc={} vs plain={}",
            precond.linear_iterations,
            plain.linear_iterations
        );
    }

    #[test]
    fn wirtinger_real_split_preconditioner_and_non_holomorphic_kerr_solve() {
        let n = 24;
        // 1) Verify wirtinger_real_matrix reproduces A v + B conj(v) for both Blocked and Interleaved layouts.
        let a_c: Csr<C64> = Csr::axpby(
            C64::new(1.0, 0.2),
            &laplacian_1d(n).to_complex(),
            C64::new(0.5, -0.3),
            &Csr::identity(n),
        );
        let b_diag: Vec<(usize, usize, C64)> = (0..n)
            .map(|i| (i, i, C64::new(0.2 + 0.01 * i as f64, -0.15)))
            .collect();
        let b_c = Csr::from_triplets(n, n, &b_diag).unwrap();
        let v = random_vector::<C64>(n, 301);
        let v_conj: Vec<C64> = v.iter().map(|z| z.conj()).collect();
        let (mut av, mut bv) = (vec![C64::ZERO; n], vec![C64::ZERO; n]);
        a_c.spmv(&v, &mut av);
        b_c.spmv(&v_conj, &mut bv);
        let expected: Vec<C64> = av.iter().zip(&bv).map(|(&p, &q)| p + q).collect();

        for layout in [RealSplitLayout::Blocked, RealSplitLayout::Interleaved] {
            let j_real = wirtinger_real_matrix(&a_c, Some(&b_c), layout);
            let mut vr = vec![0.0; 2 * n];
            let mut yr = vec![0.0; 2 * n];
            let mut yc = vec![C64::ZERO; n];
            complex_to_real_split(&v, layout, &mut vr);
            j_real.spmv(&vr, &mut yr);
            real_split_to_complex(&yr, layout, &mut yc);
            let max_diff = yc
                .iter()
                .zip(&expected)
                .map(|(p, q)| (*p - *q).norm())
                .fold(0.0, f64::max);
            assert!(
                max_diff < 1e-13,
                "layout {layout:?}: Wirtinger matrix mismatch {max_diff:e}"
            );
        }

        // 2) Test WirtingerPreconditioner<P> and WirtingerOperatorPreconditioner<O> as Preconditioner<C64>
        //    driving newton_krylov::<C64> on a complex-analytic cubic system.
        let kappa = C64::new(0.8, 0.4);
        let ustar: Vec<C64> = (0..n)
            .map(|i| {
                C64::new(
                    0.5 * ((i + 1) as f64 / n as f64).sin(),
                    0.25 * (i as f64 / n as f64),
                )
            })
            .collect();
        let mut rhs = vec![C64::ZERO; n];
        a_c.spmv(&ustar, &mut rhs);
        for i in 0..n {
            rhs[i] += kappa * ustar[i] * ustar[i] * ustar[i];
        }
        let mut f_holo = |u: &[C64], out: &mut [C64]| {
            a_c.spmv(u, out);
            for i in 0..n {
                out[i] += kappa * u[i] * u[i] * u[i] - rhs[i];
            }
        };
        let x0: Vec<C64> = ustar
            .iter()
            .map(|&z| z.scale(0.5) + C64::new(0.05, -0.02))
            .collect();
        let j_real_holo = wirtinger_real_matrix(&a_c, None, RealSplitLayout::Interleaved);
        let mut fac_holo =
            ShiftedFactorization::new(&j_real_holo, None, Definiteness::General).unwrap();
        fac_holo.set_shift(0.0).unwrap();
        let w_pc = WirtingerPreconditioner::new(n, RealSplitLayout::Interleaved, LuPc(&fac_holo));
        let opts = NewtonKrylovOptions {
            rtol: 1e-10,
            max_linear_it: 200,
            ..Default::default()
        };
        let res_holo = newton_krylov(&mut f_holo, &x0, Some(&w_pc), &opts);
        assert!(
            res_holo.converged(),
            "WirtingerPreconditioner newton_krylov failed: {:?}",
            res_holo.reason
        );
        let err_holo = res_holo
            .x
            .iter()
            .zip(&ustar)
            .map(|(p, q)| (*p - *q).norm())
            .fold(0.0, f64::max);
        assert!(err_holo < 1e-8, "err_holo = {err_holo:e}");

        // Also test WirtingerOperatorPreconditioner wrapping a LinearOperator<f64>.
        let op_pc = WirtingerOperatorPreconditioner::new(
            RealSplitLayout::Blocked,
            FnOperator::new(2 * n, |r: &[f64], z: &mut [f64]| {
                z.copy_from_slice(r);
            }),
        );
        let mut z_out = vec![C64::ZERO; n];
        op_pc.apply(&v, &mut z_out);
        for (a, b) in z_out.iter().zip(&v) {
            assert_eq!(*a, *b);
        }

        // 3) Test non-holomorphic Kerr system F(z) = A z + gamma |z|^2 z - b via newton_krylov_wirtinger
        //    with a 2n real Wirtinger LU preconditioner built at x0.
        let gamma = C64::new(0.6, -0.2);
        let mut b_kerr = vec![C64::ZERO; n];
        a_c.spmv(&ustar, &mut b_kerr);
        for i in 0..n {
            b_kerr[i] += gamma * C64::new(ustar[i].norm_sqr(), 0.0) * ustar[i];
        }
        let mut f_kerr = |z: &[C64], out: &mut [C64]| {
            a_c.spmv(z, out);
            for i in 0..n {
                out[i] += gamma * C64::new(z[i].norm_sqr(), 0.0) * z[i] - b_kerr[i];
            }
        };
        // Wirtinger derivatives of gamma |z|^2 z = gamma z^2 conj(z) at x0:
        // dF/dz = A + 2 gamma |z|^2 I,  dF/dzbar = gamma z^2 I.
        let d_dz: Vec<(usize, usize, C64)> = (0..n)
            .map(|i| (i, i, gamma * C64::new(2.0 * x0[i].norm_sqr(), 0.0)))
            .collect();
        let d_dzbar: Vec<(usize, usize, C64)> =
            (0..n).map(|i| (i, i, gamma * x0[i] * x0[i])).collect();
        let df_dz = Csr::axpby(
            C64::ONE,
            &a_c,
            C64::ONE,
            &Csr::from_triplets(n, n, &d_dz).unwrap(),
        );
        let df_dzbar = Csr::from_triplets(n, n, &d_dzbar).unwrap();
        let j_kerr_real = wirtinger_real_matrix(&df_dz, Some(&df_dzbar), RealSplitLayout::Blocked);
        let mut fac_kerr =
            ShiftedFactorization::new(&j_kerr_real, None, Definiteness::General).unwrap();
        fac_kerr.set_shift(0.0).unwrap();

        let res_kerr = newton_krylov_wirtinger(
            &mut f_kerr,
            &x0,
            RealSplitLayout::Blocked,
            Some(&LuPc(&fac_kerr)),
            &NewtonKrylovOptions {
                rtol: 1e-11,
                max_linear_it: 150,
                ..Default::default()
            },
        );
        assert!(
            res_kerr.converged(),
            "Kerr newton_krylov_wirtinger failed: {:?}",
            res_kerr.reason
        );
        let err_kerr = res_kerr
            .x
            .iter()
            .zip(&ustar)
            .map(|(p, q)| (*p - *q).norm())
            .fold(0.0, f64::max);
        assert!(err_kerr < 1e-9, "Kerr solution error = {err_kerr:e}");
    }
}
