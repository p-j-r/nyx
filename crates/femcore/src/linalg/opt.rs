//! Optimisation (port item O1; the role of PETSc `TAO`): **L-BFGS**, **nonlinear conjugate
//! gradients** (Polak–Ribière⁺) with a strong-Wolfe line search for smooth unconstrained problems,
//! and the **method of moving asymptotes** (MMA, Svanberg 1987) for box-constrained problems with
//! inequality constraints, as used in topology optimisation. Gradients are the caller's job:
//! [`adjoint_gradient`] shows the adjoint pattern for objectives that depend on the solution of a
//! linear system `K(p) u = f(p)`, and [`crate::linalg::sens`] gives eigenvalue derivatives for eigenvalue
//! objectives.
//!
//! MMA here solves the convex separable subproblem through its *dual*: `x_j(λ)` is closed form, and
//! the dual variables `λ_i ∈ [0, c]` (the upper bound `c` is the exact-penalty form of Svanberg's
//! artificial variables, which keeps every subproblem feasible) are maximised with a bound-projected
//! Levenberg–Marquardt damped Newton solver using the exact analytical dual Hessian.

use crate::linalg::csr::Csr;
use crate::linalg::direct::{Definiteness, ShiftedFactorization, ShiftedSolver, SolverError};
use crate::linalg::scalar::{Scalar, C64};
use crate::linalg::vecops::dotc;
use std::sync::atomic::{AtomicBool, Ordering};

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StopReason {
    GradientTolerance,
    FunctionTolerance,
    StepTolerance,
    MaxIterations,
    LineSearchFailed,
    KktTolerance,
}

impl StopReason {
    pub fn is_converged(self) -> bool {
        matches!(
            self,
            StopReason::GradientTolerance
                | StopReason::FunctionTolerance
                | StopReason::StepTolerance
                | StopReason::KktTolerance
        )
    }
}

#[derive(Debug, Clone)]
pub struct MinResult {
    pub x: Vec<f64>,
    pub f: f64,
    pub grad_norm: f64,
    pub iterations: usize,
    pub evaluations: usize,
    pub reason: StopReason,
    /// Objective after each iteration (index 0 = start).
    pub history: Vec<f64>,
}

#[derive(Debug, Clone)]
pub struct MinOptions {
    /// Stop when `‖g‖ ≤ gtol·max(1, |f|)`... (relative to `max(1, ‖x‖)`: `‖g‖ ≤ gtol·max(1, ‖x‖)`).
    pub gtol: f64,
    /// Stop when `|f_k − f_{k−1}| ≤ ftol·max(1, |f_k|)` for three consecutive iterations.
    pub ftol: f64,
    pub max_it: usize,
    /// L-BFGS memory.
    pub memory: usize,
    pub c1: f64,
    pub c2: f64,
}

impl Default for MinOptions {
    fn default() -> Self {
        Self {
            gtol: 1e-8,
            ftol: 0.0,
            max_it: 1000,
            memory: 10,
            c1: 1e-4,
            c2: 0.9,
        }
    }
}

type Fg<'a> = &'a mut dyn FnMut(&[f64], &mut [f64]) -> f64;
/// Line-search evaluation `α ↦ (f, f')` along the search direction (also fills the trial point and gradient).
type LineEval<'a> = &'a mut dyn FnMut(f64, &mut [f64], &mut [f64]) -> (f64, f64);

/// Strong-Wolfe line search (Nocedal & Wright, Algorithms 3.5/3.6) along `d` from `x`; returns the step
/// `α`, `f(x+αd)` and fills `x_new`, `g_new`.
#[allow(clippy::too_many_arguments)]
fn wolfe_search(
    fg: Fg,
    x: &[f64],
    d: &[f64],
    f0: f64,
    g0: &[f64],
    alpha_init: f64,
    c1: f64,
    c2: f64,
    x_new: &mut [f64],
    g_new: &mut [f64],
    evals: &mut usize,
    cancel: Option<&AtomicBool>,
) -> Option<(f64, f64)> {
    let dg0 = dot(g0, d);
    if dg0 >= 0.0 || cancel.is_some_and(|c| c.load(Ordering::Acquire)) {
        return None;
    }
    let mut eval = |a: f64, xn: &mut [f64], gn: &mut [f64]| -> (f64, f64) {
        for ((o, &xi), &di) in xn.iter_mut().zip(x).zip(d) {
            *o = xi + a * di;
        }
        let f = fg(xn, gn);
        *evals += 1;
        (f, dot(gn, d))
    };
    let round = 1e-14 * f0.abs().max(1.0);
    let (mut a_prev, mut f_prev, mut dg_prev) = (0.0, f0, dg0);
    let mut a = alpha_init;
    for i in 0..40 {
        if cancel.is_some_and(|c| c.load(Ordering::Acquire)) {
            return None;
        }
        let (f, dg) = eval(a, x_new, g_new);
        if cancel.is_some_and(|c| c.load(Ordering::Acquire)) {
            return None;
        }
        if !f.is_finite() {
            a = 0.5 * (a_prev + a);
            continue;
        }
        // the sufficient-decrease test is relaxed by a rounding allowance, otherwise the search fails once the
        // expected decrease is below the resolution of `f` (flat minima, tight gradient tolerances)
        if f > f0 + c1 * a * dg0 + round || (i > 0 && f >= f_prev + round) {
            return zoom(
                &mut eval, a_prev, f_prev, dg_prev, a, f, dg, f0, dg0, c1, c2, round, x_new, g_new,
                cancel,
            );
        }
        if dg.abs() <= -c2 * dg0 {
            return Some((a, f));
        }
        if dg >= 0.0 {
            return zoom(
                &mut eval, a, f, dg, a_prev, f_prev, dg_prev, f0, dg0, c1, c2, round, x_new, g_new,
                cancel,
            );
        }
        a_prev = a;
        f_prev = f;
        dg_prev = dg;
        a *= 2.0;
    }
    None
}

#[allow(clippy::too_many_arguments)]
fn zoom(
    eval: LineEval,
    mut lo: f64,
    mut flo: f64,
    mut dlo: f64,
    mut hi: f64,
    mut fhi: f64,
    mut dhi: f64,
    f0: f64,
    dg0: f64,
    c1: f64,
    c2: f64,
    round: f64,
    x_new: &mut [f64],
    g_new: &mut [f64],
    cancel: Option<&AtomicBool>,
) -> Option<(f64, f64)> {
    for _ in 0..40 {
        if cancel.is_some_and(|c| c.load(Ordering::Acquire)) {
            return None;
        }
        // cubic interpolation between lo and hi (safeguarded to the inner 80 %)
        let (d1, d2);
        let dd = hi - lo;
        d1 = dlo + dhi - 3.0 * (flo - fhi) / (lo - hi);
        let disc = d1 * d1 - dlo * dhi;
        let mut a = if disc >= 0.0 {
            d2 = disc.sqrt() * (hi - lo).signum();
            hi - dd * (dhi + d2 - d1) / (dhi - dlo + 2.0 * d2)
        } else {
            0.5 * (lo + hi)
        };
        let (mn, mx) = (lo.min(hi), lo.max(hi));
        if !a.is_finite() || a <= mn + 0.1 * (mx - mn) || a >= mx - 0.1 * (mx - mn) {
            a = 0.5 * (lo + hi);
        }
        let (f, dg) = eval(a, x_new, g_new);
        if cancel.is_some_and(|c| c.load(Ordering::Acquire)) {
            return None;
        }
        if f > f0 + c1 * a * dg0 + round || f >= flo + round {
            hi = a;
            fhi = f;
            dhi = dg;
        } else {
            if dg.abs() <= -c2 * dg0 {
                return Some((a, f));
            }
            if dg * (hi - lo) >= 0.0 {
                hi = lo;
                fhi = flo;
                dhi = dlo;
            }
            lo = a;
            flo = f;
            dlo = dg;
        }
        if (hi - lo).abs() < 1e-14 * lo.abs().max(1.0) {
            break;
        }
    }
    None
}

/// L-BFGS. `fg(x, g)` writes the gradient and returns the objective.
pub fn lbfgs(fg: Fg, x0: &[f64], opts: &MinOptions) -> MinResult {
    minimise(fg, x0, opts, Method::Lbfgs, None)
}

/// Like [`lbfgs`], aborting cleanly when `cancel` becomes `true`.
pub fn lbfgs_cancellable(fg: Fg, x0: &[f64], opts: &MinOptions, cancel: &AtomicBool) -> MinResult {
    minimise(fg, x0, opts, Method::Lbfgs, Some(cancel))
}

/// Nonlinear conjugate gradients, Polak–Ribière⁺ with restarts (use `opts.c2 = 0.1`).
pub fn nonlinear_cg(fg: Fg, x0: &[f64], opts: &MinOptions) -> MinResult {
    minimise(
        fg,
        x0,
        &MinOptions {
            c2: opts.c2.min(0.4),
            ..opts.clone()
        },
        Method::Cg,
        None,
    )
}

/// Like [`nonlinear_cg`], aborting cleanly when `cancel` becomes `true`.
pub fn nonlinear_cg_cancellable(
    fg: Fg,
    x0: &[f64],
    opts: &MinOptions,
    cancel: &AtomicBool,
) -> MinResult {
    minimise(
        fg,
        x0,
        &MinOptions {
            c2: opts.c2.min(0.4),
            ..opts.clone()
        },
        Method::Cg,
        Some(cancel),
    )
}

#[derive(Clone, Copy, PartialEq)]
enum Method {
    Lbfgs,
    Cg,
}

fn minimise(
    fg: Fg,
    x0: &[f64],
    opts: &MinOptions,
    method: Method,
    cancel: Option<&AtomicBool>,
) -> MinResult {
    let n = x0.len();
    let mut x = x0.to_vec();
    let mut g = vec![0.0; n];
    if cancel.is_some_and(|c| c.load(Ordering::Acquire)) {
        return MinResult {
            x,
            f: f64::NAN,
            grad_norm: 0.0,
            iterations: 0,
            evaluations: 0,
            reason: StopReason::LineSearchFailed,
            history: vec![],
        };
    }
    let mut f = fg(&x, &mut g);
    let mut evals = 1usize;
    let mut history = vec![f];
    let (mut xn, mut gn) = (vec![0.0; n], vec![0.0; n]);
    let mut d = vec![0.0; n];
    let mut s_hist: Vec<Vec<f64>> = Vec::new();
    let mut y_hist: Vec<Vec<f64>> = Vec::new();
    let mut small_f = 0;
    let (mut last_alpha, mut last_dg) = (f64::NAN, f64::NAN);
    let mut reason = StopReason::MaxIterations;
    let mut it = 0;
    while it < opts.max_it {
        if cancel.is_some_and(|c| c.load(Ordering::Acquire)) {
            break;
        }
        if norm(&g) <= opts.gtol * norm(&x).max(1.0) {
            reason = StopReason::GradientTolerance;
            break;
        }
        // direction
        match method {
            Method::Lbfgs => {
                let mut q = g.clone();
                let m = s_hist.len();
                let mut alpha = vec![0.0; m];
                for i in (0..m).rev() {
                    let rho = 1.0 / dot(&y_hist[i], &s_hist[i]);
                    alpha[i] = rho * dot(&s_hist[i], &q);
                    for (qj, yj) in q.iter_mut().zip(&y_hist[i]) {
                        *qj -= alpha[i] * yj;
                    }
                }
                let gamma = if m > 0 {
                    dot(&s_hist[m - 1], &y_hist[m - 1]) / dot(&y_hist[m - 1], &y_hist[m - 1])
                } else {
                    1.0 / norm(&g).max(1.0)
                };
                for qj in q.iter_mut() {
                    *qj *= gamma;
                }
                for i in 0..m {
                    let rho = 1.0 / dot(&y_hist[i], &s_hist[i]);
                    let beta = rho * dot(&y_hist[i], &q);
                    for (qj, sj) in q.iter_mut().zip(&s_hist[i]) {
                        *qj += (alpha[i] - beta) * sj;
                    }
                }
                for (dj, qj) in d.iter_mut().zip(&q) {
                    *dj = -qj;
                }
            }
            Method::Cg => {
                if s_hist.is_empty() {
                    for (dj, gj) in d.iter_mut().zip(&g) {
                        *dj = -gj;
                    }
                } else {
                    // β = max(0, gnewᵀ(gnew − gold)/‖gold‖²); y_hist holds gnew − gold, s_hist the previous direction
                    let y = &y_hist[0];
                    let gold2 = dot(&g, &g) - 2.0 * dot(&g, y) + dot(y, y); // ‖gold‖² = ‖g − y‖²
                    let beta = (dot(&g, y) / gold2.max(1e-300)).max(0.0);
                    for ((dj, gj), pj) in d.iter_mut().zip(&g).zip(&s_hist[0]) {
                        *dj = -gj + beta * pj;
                    }
                    if dot(&d, &g) >= 0.0 {
                        for (dj, gj) in d.iter_mut().zip(&g) {
                            *dj = -gj;
                        }
                    }
                }
            }
        }
        let dg_now = dot(&g, &d);
        let alpha0 = if it == 0 && (method == Method::Cg || s_hist.is_empty()) {
            (1.0 / norm(&d).max(1e-300)).min(1.0)
        } else if method == Method::Cg && last_alpha.is_finite() && dg_now < 0.0 {
            // Nocedal–Wright (3.60): scale the previous step by the ratio of directional derivatives
            (last_alpha * last_dg / dg_now).clamp(1e-3, 1e3)
        } else {
            1.0
        };
        let Some((alpha, fnew)) = wolfe_search(
            &mut *fg, &x, &d, f, &g, alpha0, opts.c1, opts.c2, &mut xn, &mut gn, &mut evals, cancel,
        ) else {
            if cancel.is_some_and(|c| c.load(Ordering::Acquire)) {
                break;
            }
            // a steepest-descent restart if a quasi-Newton/CG direction failed
            if !s_hist.is_empty() {
                s_hist.clear();
                y_hist.clear();
                continue;
            }
            reason = StopReason::LineSearchFailed;
            break;
        };
        last_alpha = alpha;
        last_dg = dg_now;
        let s: Vec<f64> = xn.iter().zip(&x).map(|(a, b)| a - b).collect();
        let y: Vec<f64> = gn.iter().zip(&g).map(|(a, b)| a - b).collect();
        match method {
            Method::Lbfgs => {
                if dot(&s, &y) > 1e-12 * norm(&s) * norm(&y) {
                    s_hist.push(s.clone());
                    y_hist.push(y);
                    if s_hist.len() > opts.memory {
                        s_hist.remove(0);
                        y_hist.remove(0);
                    }
                }
            }
            Method::Cg => {
                s_hist = vec![d.iter().map(|v| v * alpha).collect()];
                s_hist[0] = d.clone();
                y_hist = vec![y];
            }
        }
        let df = (f - fnew).abs();
        x.copy_from_slice(&xn);
        g.copy_from_slice(&gn);
        f = fnew;
        history.push(f);
        it += 1;
        if opts.ftol > 0.0 && df <= opts.ftol * f.abs().max(1.0) {
            small_f += 1;
            if small_f >= 3 {
                reason = StopReason::FunctionTolerance;
                break;
            }
        } else {
            small_f = 0;
        }
    }
    MinResult {
        x,
        f,
        grad_norm: norm(&g),
        iterations: it,
        evaluations: evals,
        reason,
        history,
    }
}

// ---------------------------------------------------------------------------------------------
// Adjoint gradient
// ---------------------------------------------------------------------------------------------

/// Adjoint gradient of `J(p) = gᵀ u` with `K(p) u = f` for real `K`:
/// `dJ/dp_k = (∂f/∂p_k)ᵀ w − wᵀ (∂K/∂p_k) u` with `K w = g` (symmetric `K`; pass `Kᵀ` otherwise).
/// `dk_du(k)` returns `(∂K/∂p_k) u` and `df(k)` returns `∂f/∂p_k` (or `None` if `f` does not depend on `p`).
/// One factorisation is shared by the forward and adjoint solves.
pub fn adjoint_gradient(
    k_mat: &Csr<f64>,
    f: &[f64],
    g: &[f64],
    n_params: usize,
    mut dk_u: impl FnMut(usize, &[f64]) -> Vec<f64>,
    mut df: impl FnMut(usize) -> Option<Vec<f64>>,
    definiteness: Definiteness,
) -> Result<(f64, Vec<f64>, Vec<f64>), SolverError> {
    let mut fac = ShiftedFactorization::new(k_mat, None, definiteness)?;
    fac.set_shift(0.0)?;
    let mut u = f.to_vec();
    fac.solve_block_in_place(&mut u, 1)?;
    let mut w = g.to_vec();
    fac.solve_block_in_place(&mut w, 1)?;
    let mut grad = vec![0.0; n_params];
    for (k, gk) in grad.iter_mut().enumerate() {
        let ku = dk_u(k, &u);
        *gk = -dot(&w, &ku);
        if let Some(dfk) = df(k) {
            *gk += dot(&dfk, &w);
        }
    }
    Ok((dot(g, &u), grad, u))
}

/// Symmetry class of the complex system matrix `K(p)` in [`complex_adjoint_gradient`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ComplexAdjointKind {
    /// Hermitian matrix `Kᴴ = K`. Reuses the single forward factorisation of `K` directly to solve
    /// `K λ = g_u`, yielding `dg/dp = ∂g/∂p + Re(λᴴ (∂f/∂p − (∂K/∂p) u))`.
    Hermitian,
    /// Complex-symmetric matrix `Kᵀ = K` (e.g. PML / reciprocal frequency-domain Maxwell or
    /// Helmholtz). Since `Kᴴ = conj(K)`, reuses the single forward factorisation of `K` to solve
    /// `K λ_sym = conj(g_u)` and sets `λ = conj(λ_sym)`, giving
    /// `dg/dp = ∂g/∂p + Re(λ_symᵀ (∂f/∂p − (∂K/∂p) u)) = ∂g/∂p + Re(λᴴ (∂f/∂p − (∂K/∂p) u))`.
    ComplexSymmetric,
    /// General complex matrix (`Kᴴ ≠ K` and `Kᵀ ≠ K`). Explicitly forms and factors `Kᴴ` to solve
    /// `Kᴴ λ = g_u`.
    General,
}

/// Output of [`complex_adjoint_gradient`].
#[derive(Debug, Clone)]
pub struct ComplexAdjointResult {
    /// Total parameter sensitivities `dg/dp_k` (`k = 0..n_params`).
    pub grad: Vec<f64>,
    /// Forward state vector `u` solving `K u = f`.
    pub u: Vec<C64>,
    /// Adjoint vector `λ` solving `Kᴴ λ = g_u`.
    pub lambda: Vec<C64>,
}

/// Complex adjoint gradient of a real-valued scalar objective `g(u(p), p) ∈ ℝ` subject to a
/// complex linear state equation `K(p) u(p) = f(p)` with respect to real parameters `p ∈ ℝ^{n_params}`.
///
/// # Wirtinger gradient convention
/// `dg_du(u)` must return the vector `g_u ∈ ℂⁿ` satisfying the first-variation identity
/// `δg = Re(g_uᴴ δu)` (equivalently `g_u[j] = ∂g/∂Re(u_j) + i ∂g/∂Im(u_j) = 2 (∂g/∂u_j)*`):
/// - Linear functional `g(u) = Re(cᴴ u)`: `g_u = c`
/// - Field mismatch `g(u) = ½ ‖u − u_t‖₂²`: `g_u = u − u_t`
/// - Port power `g(u) = |cᵀ u|²`: `g_u = 2 (cᵀ u) conj(c)`
///
/// # Adjoint equations (`Kᴴ` vs `Kᵀ`)
/// Differentiating `K u = f` gives
/// `dg/dp_k = ∂g/∂p_k + Re(λᴴ (∂f/∂p_k − (∂K/∂p_k) u))`
/// where `λ` solves `Kᴴ λ = g_u`:
/// - For [`ComplexAdjointKind::Hermitian`] (`Kᴴ = K`), `K λ = g_u` reuses the forward factorisation.
/// - For [`ComplexAdjointKind::ComplexSymmetric`] (`Kᵀ = K`), conjugating `Kᴴ λ = g_u` yields
///   `Kᵀ λ_sym = K λ_sym = conj(g_u)` with `λ = conj(λ_sym)`, also reusing the forward factorisation.
/// - For [`ComplexAdjointKind::General`], `Kᴴ` is formed and factored separately.
#[allow(clippy::too_many_arguments)]
pub fn complex_adjoint_gradient(
    k_mat: &Csr<C64>,
    f: &[C64],
    mut dg_du: impl FnMut(&[C64]) -> Vec<C64>,
    n_params: usize,
    mut dk_u: impl FnMut(usize, &[C64]) -> Vec<C64>,
    mut df: impl FnMut(usize) -> Option<Vec<C64>>,
    mut dg_dp_explicit: impl FnMut(usize, &[C64]) -> f64,
    kind: ComplexAdjointKind,
    definiteness: Definiteness,
) -> Result<ComplexAdjointResult, SolverError> {
    let n = k_mat.nrows();
    if k_mat.ncols() != n || f.len() != n {
        return Err(SolverError::InvalidArgument(
            "complex_adjoint_gradient dimension mismatch",
        ));
    }
    let mut fac = ShiftedFactorization::new(k_mat, None, definiteness)?;
    fac.set_shift(C64::ZERO)?;
    let mut u = f.to_vec();
    fac.solve_block_in_place(&mut u, 1)?;

    let g_u = dg_du(&u);
    if g_u.len() != n {
        return Err(SolverError::InvalidArgument(
            "dg_du length must match state dimension",
        ));
    }

    let lambda = match kind {
        ComplexAdjointKind::Hermitian => {
            let mut lam = g_u;
            fac.solve_block_in_place(&mut lam, 1)?;
            lam
        }
        ComplexAdjointKind::ComplexSymmetric => {
            let mut lam_sym: Vec<C64> = g_u.into_iter().map(|z| z.conj()).collect();
            fac.solve_block_in_place(&mut lam_sym, 1)?;
            lam_sym.into_iter().map(|z| z.conj()).collect()
        }
        ComplexAdjointKind::General => {
            let kh = k_mat.transpose().map(|v| v.conj());
            let mut fac_adj = ShiftedFactorization::new(&kh, None, definiteness)?;
            fac_adj.set_shift(C64::ZERO)?;
            let mut lam = g_u;
            fac_adj.solve_block_in_place(&mut lam, 1)?;
            lam
        }
    };

    let mut grad = vec![0.0_f64; n_params];
    for (k, gk) in grad.iter_mut().enumerate() {
        let ku = dk_u(k, &u);
        let mut sens = -dotc(&lambda, &ku).re();
        if let Some(dfk) = df(k) {
            sens += dotc(&lambda, &dfk).re();
        }
        *gk = dg_dp_explicit(k, &u) + sens;
    }
    Ok(ComplexAdjointResult { grad, u, lambda })
}

// ---------------------------------------------------------------------------------------------
// MMA
// ---------------------------------------------------------------------------------------------

/// Function values and gradients for MMA: objective `f0`, constraints `c_i(x) ≤ 0`.
#[derive(Debug, Clone)]
pub struct MmaEval {
    pub f0: f64,
    pub g0: Vec<f64>,
    pub c: Vec<f64>,
    pub gc: Vec<Vec<f64>>,
}

#[derive(Debug, Clone)]
pub struct MmaOptions {
    pub xmin: Vec<f64>,
    pub xmax: Vec<f64>,
    /// Move limit as a fraction of `xmax − xmin` per iteration.
    pub move_limit: f64,
    pub max_it: usize,
    /// Stop when the largest design change is below this.
    pub xtol: f64,
    /// Upper bound of the dual variables (the penalty of violating a constraint).
    pub penalty: f64,
    pub asymptote_init: f64,
    pub asymptote_increase: f64,
    pub asymptote_decrease: f64,
}

impl MmaOptions {
    pub fn new(xmin: Vec<f64>, xmax: Vec<f64>) -> Self {
        Self {
            xmin,
            xmax,
            move_limit: 0.2,
            max_it: 200,
            xtol: 1e-6,
            penalty: 1e3,
            asymptote_init: 0.5,
            asymptote_increase: 1.2,
            asymptote_decrease: 0.7,
        }
    }
}

#[derive(Debug, Clone)]
pub struct MmaResult {
    pub x: Vec<f64>,
    pub f0: f64,
    pub constraints: Vec<f64>,
    pub iterations: usize,
    pub history: Vec<f64>,
    pub reason: StopReason,
}

struct Subproblem<'a> {
    low: &'a [f64],
    upp: &'a [f64],
    alpha: &'a [f64],
    beta: &'a [f64],
    p: Vec<Vec<f64>>, // [i][j], i = 0 objective
    q: Vec<Vec<f64>>,
    r: Vec<f64>,
}

/// Solves an `m × m` symmetric positive-definite linear system `A x = rhs` via Cholesky `L Lᵀ`.
#[allow(clippy::needless_range_loop)]
fn solve_spd_cholesky(a: &[f64], rhs: &[f64], m: usize) -> Option<Vec<f64>> {
    if m == 0 {
        return Some(Vec::new());
    }
    let mut l = vec![0.0_f64; m * m];
    for i in 0..m {
        for j in 0..=i {
            let mut s = a[i * m + j];
            for p in 0..j {
                s -= l[i * m + p] * l[j * m + p];
            }
            if i == j {
                if s <= 1e-30 || !s.is_finite() {
                    return None;
                }
                l[i * m + i] = s.sqrt();
            } else {
                l[i * m + j] = s / l[j * m + j];
            }
        }
    }
    let mut z = vec![0.0_f64; m];
    for i in 0..m {
        let mut s = rhs[i];
        for p in 0..i {
            s -= l[i * m + p] * z[p];
        }
        z[i] = s / l[i * m + i];
    }
    let mut x = vec![0.0_f64; m];
    for i in (0..m).rev() {
        let mut s = z[i];
        for p in (i + 1)..m {
            s -= l[p * m + i] * x[p];
        }
        x[i] = s / l[i * m + i];
    }
    if x.iter().all(|v| v.is_finite()) {
        Some(x)
    } else {
        None
    }
}

impl Subproblem<'_> {
    #[allow(clippy::needless_range_loop)]
    fn x_of(&self, lam: &[f64], x: &mut [f64]) {
        for j in 0..x.len() {
            let mut pj = self.p[0][j];
            let mut qj = self.q[0][j];
            for (i, l) in lam.iter().enumerate() {
                pj += l * self.p[i + 1][j];
                qj += l * self.q[i + 1][j];
            }
            let (sp, sq) = (pj.max(1e-30).sqrt(), qj.max(1e-30).sqrt());
            x[j] = ((sp * self.low[j] + sq * self.upp[j]) / (sp + sq))
                .clamp(self.alpha[j], self.beta[j]);
        }
    }

    /// Value of the approximated function `i` (`0` = objective, `1..=m` = constraints) at `x`.
    fn approx_val(&self, i: usize, x: &[f64]) -> f64 {
        self.r[i]
            + (0..x.len())
                .map(|j| self.p[i][j] / (self.upp[j] - x[j]) + self.q[i][j] / (x[j] - self.low[j]))
                .sum::<f64>()
    }

    /// Evaluates the concave dual objective `W(y) = f̃_0(x(y)) + Σ_i y_i f̃_{i+1}(x(y))` and its
    /// exact gradient `g_i(y) = ∂W/∂y_i = f̃_{i+1}(x(y))`.
    fn dual_eval(&self, y: &[f64], x_buf: &mut [f64], g_out: &mut [f64]) -> f64 {
        self.x_of(y, x_buf);
        let mut w = self.approx_val(0, x_buf);
        for (i, gi) in g_out.iter_mut().enumerate() {
            let ci = self.approx_val(i + 1, x_buf);
            *gi = ci;
            w += y[i] * ci;
        }
        w
    }

    /// Evaluates the negative dual Hessian `M(y) = -∇²W(y)` (symmetric positive semidefinite):
    /// `M_{ik}(y) = Σ_{j free} (∂f̃_{i+1}/∂x_j)(∂f̃_{k+1}/∂x_j) / (∂²L/∂x_j²)`.
    #[allow(clippy::needless_range_loop)]
    fn dual_neg_hessian(&self, y: &[f64], m_out: &mut [f64], a_col: &mut [f64]) {
        let m = y.len();
        let n = self.low.len();
        m_out.fill(0.0);
        for j in 0..n {
            let mut pj = self.p[0][j];
            let mut qj = self.q[0][j];
            for (i, &yi) in y.iter().enumerate() {
                pj += yi * self.p[i + 1][j];
                qj += yi * self.q[i + 1][j];
            }
            let (sp, sq) = (pj.max(1e-30).sqrt(), qj.max(1e-30).sqrt());
            let x_star = (sp * self.low[j] + sq * self.upp[j]) / (sp + sq);
            if x_star <= self.alpha[j] || x_star >= self.beta[j] {
                continue;
            }
            let u = self.upp[j] - x_star;
            let l = x_star - self.low[j];
            let (u2, l2) = (u * u, l * l);
            let dj = 2.0 * (pj / (u2 * u) + qj / (l2 * l));
            if dj <= 0.0 || !dj.is_finite() {
                continue;
            }
            let inv_dj = 1.0 / dj;
            for i in 0..m {
                a_col[i] = self.p[i + 1][j] / u2 - self.q[i + 1][j] / l2;
            }
            for i in 0..m {
                let ai_s = a_col[i] * inv_dj;
                for k in i..m {
                    let v = ai_s * a_col[k];
                    m_out[i * m + k] += v;
                    if k != i {
                        m_out[k * m + i] += v;
                    }
                }
            }
        }
    }

    /// Maximizes the concave MMA dual `W(y)` over `0 <= y_i <= penalty` using bound-projected
    /// Levenberg–Marquardt damped Newton with the exact analytical dual Hessian.
    #[allow(clippy::needless_range_loop)]
    fn solve_dual_lm(&self, penalty: f64, x_buf: &mut [f64]) -> Vec<f64> {
        let m = self.p.len() - 1;
        let mut y = vec![0.0_f64; m];
        if m == 0 {
            self.x_of(&y, x_buf);
            return y;
        }
        let mut g = vec![0.0_f64; m];
        let mut g_trial = vec![0.0_f64; m];
        let mut h_neg = vec![0.0_f64; m * m];
        let mut a_col = vec![0.0_f64; m];
        let mut y_trial = vec![0.0_f64; m];
        let mut dy = vec![0.0_f64; m];

        let mut w_curr = self.dual_eval(&y, x_buf, &mut g);
        let g0_inf = g.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let tol = 1e-11 * (1.0 + g0_inf);
        let mut mu = 1e-4_f64;

        for _it in 0..120 {
            let mut pg_inf = 0.0_f64;
            let mut free = Vec::with_capacity(m);
            for i in 0..m {
                let active_lo = y[i] <= 0.0 && g[i] <= 0.0;
                let active_hi = y[i] >= penalty && g[i] >= 0.0;
                if !active_lo && !active_hi {
                    pg_inf = pg_inf.max(g[i].abs());
                    free.push(i);
                }
            }
            if pg_inf <= tol || free.is_empty() {
                break;
            }

            self.dual_neg_hessian(&y, &mut h_neg, &mut a_col);
            let nf = free.len();
            let diag_scale = free
                .iter()
                .map(|&i| h_neg[i * m + i])
                .fold(0.0_f64, f64::max)
                .max(1.0);
            let mut mu_try = mu.max(1e-12 * diag_scale);

            // Solve (M_FF + mu I) dy_F = g_F, increasing damping if needed to ensure positive
            // projected directional derivative on the bound box [0, penalty]^m.
            let mut found_dir = false;
            let mut a_red = vec![0.0_f64; nf * nf];
            let mut rhs_red = vec![0.0_f64; nf];
            for _attempt in 0..12 {
                for a in 0..nf {
                    let ia = free[a];
                    rhs_red[a] = g[ia];
                    for b in 0..nf {
                        let ib = free[b];
                        a_red[a * nf + b] = h_neg[ia * m + ib] + if a == b { mu_try } else { 0.0 };
                    }
                }
                if let Some(dy_red) = solve_spd_cholesky(&a_red, &rhs_red, nf) {
                    dy.fill(0.0);
                    for a in 0..nf {
                        dy[free[a]] = dy_red[a];
                    }
                    let proj_slope: f64 = free
                        .iter()
                        .map(|&i| {
                            if (y[i] <= 0.0 && dy[i] < 0.0) || (y[i] >= penalty && dy[i] > 0.0) {
                                0.0
                            } else {
                                g[i] * dy[i]
                            }
                        })
                        .sum();
                    if proj_slope > 0.0 {
                        found_dir = true;
                        break;
                    }
                }
                mu_try = (mu_try * 10.0).max(1e-6 * diag_scale);
            }
            if !found_dir {
                dy.fill(0.0);
                for &i in &free {
                    dy[i] = g[i];
                }
            }

            // Projected backtracking line search along y(alpha) = clamp(y + alpha * dy, 0, penalty).
            let mut alpha = 1.0_f64;
            let mut accepted = false;
            let mut max_step = 0.0_f64;
            for _bt in 0..30 {
                max_step = 0.0;
                for i in 0..m {
                    y_trial[i] = (y[i] + alpha * dy[i]).clamp(0.0, penalty);
                    max_step = max_step.max((y_trial[i] - y[i]).abs());
                }
                if max_step <= 1e-15 * (1.0 + y.iter().fold(0.0_f64, |acc, &v| acc.max(v))) {
                    break;
                }
                let w_trial = self.dual_eval(&y_trial, x_buf, &mut g_trial);
                let lin_gain: f64 = (0..m).map(|i| (y_trial[i] - y[i]) * g[i]).sum();
                if w_trial.is_finite()
                    && w_trial >= w_curr + 1e-4 * lin_gain.max(0.0) - 1e-13 * (1.0 + w_curr.abs())
                {
                    y.copy_from_slice(&y_trial);
                    g.copy_from_slice(&g_trial);
                    w_curr = w_trial;
                    accepted = true;
                    break;
                }
                alpha *= 0.5;
            }
            if accepted {
                if alpha >= 0.99 {
                    mu = (mu_try * 0.25).max(1e-12 * diag_scale);
                } else {
                    mu = (mu_try * 2.0).min(1e10 * diag_scale);
                }
                if max_step <= 1e-14 * (1.0 + y.iter().fold(0.0_f64, |acc, &v| acc.max(v))) {
                    break;
                }
            } else {
                mu = (mu_try * 10.0).min(1e12 * diag_scale);
                if mu >= 1e12 * diag_scale {
                    break;
                }
            }
        }
        self.x_of(&y, x_buf);
        y
    }
}

/// Method of moving asymptotes. `eval(x)` returns the objective, constraints and gradients.
pub fn mma(eval: &mut dyn FnMut(&[f64]) -> MmaEval, x0: &[f64], opts: &MmaOptions) -> MmaResult {
    mma_impl(eval, x0, opts, None)
}

/// Like [`mma`], aborting cleanly when `cancel` becomes `true`.
pub fn mma_cancellable(
    eval: &mut dyn FnMut(&[f64]) -> MmaEval,
    x0: &[f64],
    opts: &MmaOptions,
    cancel: &AtomicBool,
) -> MmaResult {
    mma_impl(eval, x0, opts, Some(cancel))
}

fn mma_impl(
    eval: &mut dyn FnMut(&[f64]) -> MmaEval,
    x0: &[f64],
    opts: &MmaOptions,
    cancel: Option<&AtomicBool>,
) -> MmaResult {
    let n = x0.len();
    let range: Vec<f64> = (0..n)
        .map(|j| (opts.xmax[j] - opts.xmin[j]).max(1e-12))
        .collect();
    let mut x = x0.to_vec();
    let (mut x1, mut x2) = (vec![0.0; n], vec![0.0; n]);
    let (mut low, mut upp) = (vec![0.0; n], vec![0.0; n]);
    let mut history = Vec::new();
    let mut reason = StopReason::MaxIterations;
    if cancel.is_some_and(|c| c.load(Ordering::Acquire)) {
        return MmaResult {
            x,
            f0: f64::NAN,
            constraints: vec![],
            iterations: 0,
            history,
            reason,
        };
    }
    let mut last = eval(&x);
    let m = last.c.len();
    let mut iterations = 0;
    for k in 1..=opts.max_it {
        if cancel.is_some_and(|c| c.load(Ordering::Acquire)) {
            break;
        }
        history.push(last.f0);
        // asymptotes
        for j in 0..n {
            if k <= 2 {
                low[j] = x[j] - opts.asymptote_init * range[j];
                upp[j] = x[j] + opts.asymptote_init * range[j];
            } else {
                let zz = (x[j] - x1[j]) * (x1[j] - x2[j]);
                let factor = if zz > 0.0 {
                    opts.asymptote_increase
                } else if zz < 0.0 {
                    opts.asymptote_decrease
                } else {
                    1.0
                };
                low[j] = x[j] - factor * (x1[j] - low[j]);
                upp[j] = x[j] + factor * (upp[j] - x1[j]);
                low[j] = low[j].clamp(x[j] - 10.0 * range[j], x[j] - 0.01 * range[j]);
                upp[j] = upp[j].clamp(x[j] + 0.01 * range[j], x[j] + 10.0 * range[j]);
            }
        }
        let alpha: Vec<f64> = (0..n)
            .map(|j| {
                opts.xmin[j]
                    .max(low[j] + 0.1 * (x[j] - low[j]))
                    .max(x[j] - opts.move_limit * range[j])
            })
            .collect();
        let beta: Vec<f64> = (0..n)
            .map(|j| {
                opts.xmax[j]
                    .min(upp[j] - 0.1 * (upp[j] - x[j]))
                    .min(x[j] + opts.move_limit * range[j])
            })
            .collect();
        // convex separable approximations of f0 and the constraints
        let (mut p, mut q, mut r) = (
            vec![vec![0.0; n]; m + 1],
            vec![vec![0.0; n]; m + 1],
            vec![0.0; m + 1],
        );
        for i in 0..=m {
            let (g, fval) = if i == 0 {
                (&last.g0, last.f0)
            } else {
                (&last.gc[i - 1], last.c[i - 1])
            };
            let raa = 1e-5;
            let mut rr = fval;
            for j in 0..n {
                let (up, dn) = (g[j].max(0.0), (-g[j]).max(0.0));
                p[i][j] = (upp[j] - x[j]).powi(2) * (1.001 * up + 0.001 * dn + raa / range[j]);
                q[i][j] = (x[j] - low[j]).powi(2) * (0.001 * up + 1.001 * dn + raa / range[j]);
                rr -= p[i][j] / (upp[j] - x[j]) + q[i][j] / (x[j] - low[j]);
            }
            r[i] = rr;
        }
        let sp = Subproblem {
            low: &low,
            upp: &upp,
            alpha: &alpha,
            beta: &beta,
            p,
            q,
            r,
        };
        let mut xs = x.clone();
        let _lam = sp.solve_dual_lm(opts.penalty, &mut xs);
        x2.copy_from_slice(&x1);
        x1.copy_from_slice(&x);
        let change = xs
            .iter()
            .zip(&x)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
        x.copy_from_slice(&xs);
        iterations = k;
        last = eval(&x);
        if change <= opts.xtol {
            reason = StopReason::StepTolerance;
            break;
        }
    }
    history.push(last.f0);
    MmaResult {
        x,
        f0: last.f0,
        constraints: last.c,
        iterations,
        history,
        reason,
    }
}

/// Computes the Hadamard surface shape derivative
/// `dJ/dp = integral_Gamma G(u) (V_p . n_hat) dGamma`
/// combining piecewise-constant per-triangle boundary stress / energy density sensitivities
/// `density_per_tri` with analytic boundary vertex design velocities `vertex_velocities` (`dx/dp`,
/// e.g. produced by `geom` `Dual` parameter differentiation, `F3.1`).
///
/// Each triangle `[v0, v1, v2]` in `boundary_tris` must be oriented so `(p1 - p0) x (p2 - p0)`
/// points along the outward unit normal `n_hat`. Uses deterministic triangle-index summation.
pub fn boundary_shape_sensitivity_from_velocities(
    points: &[[f64; 3]],
    boundary_tris: &[[u32; 3]],
    density_per_tri: &[f64],
    vertex_velocities: &[[f64; 3]],
) -> Result<f64, String> {
    if boundary_tris.len() != density_per_tri.len() {
        return Err(format!(
            "boundary_shape_sensitivity_from_velocities: {} triangles vs {} density entries",
            boundary_tris.len(),
            density_per_tri.len()
        ));
    }
    if points.len() != vertex_velocities.len() {
        return Err(format!(
            "boundary_shape_sensitivity_from_velocities: {} points vs {} velocity entries",
            points.len(),
            vertex_velocities.len()
        ));
    }
    let mut total = 0.0f64;
    for (ti, (&tri, &g)) in boundary_tris.iter().zip(density_per_tri).enumerate() {
        if !g.is_finite() {
            return Err(format!("non-finite sensitivity density at triangle {ti}"));
        }
        let (i0, i1, i2) = (tri[0] as usize, tri[1] as usize, tri[2] as usize);
        if i0 >= points.len() || i1 >= points.len() || i2 >= points.len() {
            return Err(format!(
                "triangle {ti} vertex index out of bounds ({})",
                points.len()
            ));
        }
        let (p0, p1, p2) = (points[i0], points[i1], points[i2]);
        let e1 = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
        let e2 = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
        // Oriented area vector A = 0.5 * (e1 x e2) = |A| * n_hat.
        let area_vec = [
            0.5 * (e1[1] * e2[2] - e1[2] * e2[1]),
            0.5 * (e1[2] * e2[0] - e1[0] * e2[2]),
            0.5 * (e1[0] * e2[1] - e1[1] * e2[0]),
        ];
        let (v0, v1, v2) = (
            vertex_velocities[i0],
            vertex_velocities[i1],
            vertex_velocities[i2],
        );
        let v_avg = [
            (v0[0] + v1[0] + v2[0]) / 3.0,
            (v0[1] + v1[1] + v2[1]) / 3.0,
            (v0[2] + v1[2] + v2[2]) / 3.0,
        ];
        let flux = area_vec[0] * v_avg[0] + area_vec[1] * v_avg[1] + area_vec[2] * v_avg[2];
        total += g * flux;
    }
    Ok(total)
}

/// Computes the consistent P1-P1 Hadamard surface shape derivative
/// `dJ/dp = integral_Gamma G(x) (V_p(x) . n_hat) dGamma`
/// when both the boundary sensitivity density `density_per_vertex` and the boundary design velocity
/// `vertex_velocities` are linear (nodal P1) fields on `boundary_tris`.
pub fn boundary_shape_sensitivity_nodal(
    points: &[[f64; 3]],
    boundary_tris: &[[u32; 3]],
    density_per_vertex: &[f64],
    vertex_velocities: &[[f64; 3]],
) -> Result<f64, String> {
    if points.len() != density_per_vertex.len() || points.len() != vertex_velocities.len() {
        return Err(format!(
            "boundary_shape_sensitivity_nodal: length mismatch (points={}, density={}, velocities={})",
            points.len(),
            density_per_vertex.len(),
            vertex_velocities.len()
        ));
    }
    let mut total = 0.0f64;
    for (ti, &tri) in boundary_tris.iter().enumerate() {
        let idx = [tri[0] as usize, tri[1] as usize, tri[2] as usize];
        if idx.iter().any(|&i| i >= points.len()) {
            return Err(format!(
                "triangle {ti} vertex index out of bounds ({})",
                points.len()
            ));
        }
        let (p0, p1, p2) = (points[idx[0]], points[idx[1]], points[idx[2]]);
        let e1 = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
        let e2 = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
        let area_vec = [
            0.5 * (e1[1] * e2[2] - e1[2] * e2[1]),
            0.5 * (e1[2] * e2[0] - e1[0] * e2[2]),
            0.5 * (e1[0] * e2[1] - e1[1] * e2[0]),
        ];
        // Consistent P1 mass matrix on triangle: M_ij = (|A|/12) * (1 + delta_ij).
        let mut vn = [0.0f64; 3];
        for k in 0..3 {
            let vk = vertex_velocities[idx[k]];
            vn[k] = area_vec[0] * vk[0] + area_vec[1] * vk[1] + area_vec[2] * vk[2];
        }
        let g = [
            density_per_vertex[idx[0]],
            density_per_vertex[idx[1]],
            density_per_vertex[idx[2]],
        ];
        let mut elem = 0.0f64;
        for (i, &gi) in g.iter().enumerate() {
            for (j, &vnj) in vn.iter().enumerate() {
                let w = if i == j { 2.0 } else { 1.0 };
                elem += w * gi * vnj;
            }
        }
        total += elem / 12.0;
    }
    Ok(total)
}

#[cfg(test)]
#[allow(clippy::needless_range_loop)]
mod tests {
    use super::*;

    #[test]
    fn mma_lm_newton_converges_on_coupled_multi_constraint_problem() {
        // 1) Coupled 4-constraint convex problem (starts infeasible on constraint 0 and 3).
        let mut ev = |x: &[f64]| {
            let f0 = 2.0 / x[0] + 3.0 / x[1] + 4.0 / x[2] + 1.5 / x[3] + 2.5 / x[4];
            let g0 = vec![
                -2.0 / (x[0] * x[0]),
                -3.0 / (x[1] * x[1]),
                -4.0 / (x[2] * x[2]),
                -1.5 / (x[3] * x[3]),
                -2.5 / (x[4] * x[4]),
            ];
            let c0 = x[0] + 2.0 * x[1] + x[2] - 4.0;
            let c1 = 2.0 * x[1] + x[2] + x[3] - 4.2;
            let c2 = x[0] + x[3] + x[4] - 3.0;
            let c3 = 1.0 / x[2] + 1.0 / x[4] - 2.5;
            MmaEval {
                f0,
                g0,
                c: vec![c0, c1, c2, c3],
                gc: vec![
                    vec![1.0, 2.0, 1.0, 0.0, 0.0],
                    vec![0.0, 2.0, 1.0, 1.0, 0.0],
                    vec![1.0, 0.0, 0.0, 1.0, 1.0],
                    vec![0.0, 0.0, -1.0 / (x[2] * x[2]), 0.0, -1.0 / (x[4] * x[4])],
                ],
            }
        };
        let opts = MmaOptions {
            max_it: 250,
            xtol: 1e-8,
            ..MmaOptions::new(vec![0.1; 5], vec![4.0; 5])
        };
        let res = mma(&mut ev, &[2.0, 1.5, 0.5, 1.0, 0.5], &opts);
        assert!(
            res.reason.is_converged(),
            "MMA failed to converge: {:?}",
            res.reason
        );
        for (i, &ci) in res.constraints.iter().enumerate() {
            assert!(ci <= 1e-5, "constraint {i} violated: {ci:e}");
        }

        // 2) Verify KKT optimality on analytical separable problem with exact closed-form optimum.
        let c = [1.0, 4.0, 9.0, 16.0];
        let v = 10.0;
        let mut ev_sep = |x: &[f64]| MmaEval {
            f0: x.iter().zip(&c).map(|(xi, ci)| ci / xi).sum(),
            g0: x.iter().zip(&c).map(|(xi, ci)| -ci / (xi * xi)).collect(),
            c: vec![x.iter().sum::<f64>() - v],
            gc: vec![vec![1.0; 4]],
        };
        let r_sep = mma(
            &mut ev_sep,
            &[2.5; 4],
            &MmaOptions {
                max_it: 200,
                xtol: 1e-9,
                ..MmaOptions::new(vec![0.05; 4], vec![9.0; 4])
            },
        );
        let s: f64 = c.iter().map(|w| w.sqrt()).sum();
        for (xi, ci) in r_sep.x.iter().zip(&c) {
            let want = v * ci.sqrt() / s;
            assert!((xi - want).abs() < 1e-4 * want, "got {xi}, expected {want}");
        }
        assert!(r_sep.constraints[0] <= 1e-6);
    }

    #[test]
    fn complex_adjoint_hermitian_matches_finite_differences() {
        let n = 6usize;
        let n_params = 4usize;
        let p0 = [1.2, 0.7, -0.4, 0.9];
        let u_target: Vec<C64> = (0..n)
            .map(|i| C64::new(0.3 * i as f64, -0.2 * (n - i) as f64))
            .collect();

        // Build Hermitian K(p) with imaginary off-diagonals (K^H = K != K^T) and complex f(p).
        let build_kf = |p: &[f64]| -> (Csr<C64>, Vec<C64>) {
            let mut trip = Vec::new();
            for i in 0..n {
                let diag = 5.0 + p[0] * (1.0 + 0.2 * i as f64) + p[1] * p[1] * 0.5;
                trip.push((i, i, C64::new(diag, 0.0)));
                if i + 1 < n {
                    let re = -0.8 - 0.3 * p[2];
                    let im = 0.4 + 0.5 * p[3] * (1.0 + 0.1 * i as f64);
                    trip.push((i, i + 1, C64::new(re, im)));
                    trip.push((i + 1, i, C64::new(re, -im)));
                }
            }
            let k_mat = Csr::from_triplets(n, n, &trip).unwrap();
            let f: Vec<C64> = (0..n)
                .map(|i| C64::new(1.0 + 0.4 * p[1] * (i as f64), -0.5 + 0.3 * p[3]))
                .collect();
            (k_mat, f)
        };

        let eval_obj = |p: &[f64]| -> f64 {
            let (k_mat, f) = build_kf(p);
            let mut fac =
                ShiftedFactorization::new(&k_mat, None, Definiteness::PositiveDefinite).unwrap();
            fac.set_shift(C64::ZERO).unwrap();
            let mut u = f;
            fac.solve_block_in_place(&mut u, 1).unwrap();
            let misfit: f64 = u
                .iter()
                .zip(&u_target)
                .map(|(ui, ti)| (*ui - *ti).norm_sqr())
                .sum();
            let reg: f64 = p.iter().map(|&pk| pk * pk).sum();
            0.5 * misfit + 0.1 * reg
        };

        let (k0, f0) = build_kf(&p0);
        assert!(k0.is_hermitian(1e-14), "expected Hermitian K");
        assert!(
            !k0.is_symmetric(1e-3),
            "K must be non-symmetric to test K^H != K^T"
        );

        let dk_u = |k: usize, u: &[C64]| -> Vec<C64> {
            let mut out = vec![C64::ZERO; n];
            match k {
                0 => {
                    for i in 0..n {
                        out[i] = C64::new(1.0 + 0.2 * i as f64, 0.0) * u[i];
                    }
                }
                1 => {
                    for i in 0..n {
                        out[i] = C64::new(p0[1], 0.0) * u[i];
                    }
                }
                2 => {
                    for i in 0..n - 1 {
                        let c = C64::new(-0.3, 0.0);
                        out[i] += c * u[i + 1];
                        out[i + 1] += c * u[i];
                    }
                }
                3 => {
                    for i in 0..n - 1 {
                        let im = 0.5 * (1.0 + 0.1 * i as f64);
                        out[i] += C64::new(0.0, im) * u[i + 1];
                        out[i + 1] += C64::new(0.0, -im) * u[i];
                    }
                }
                _ => unreachable!(),
            }
            out
        };
        let df = |k: usize| -> Option<Vec<C64>> {
            match k {
                1 => Some((0..n).map(|i| C64::new(0.4 * i as f64, 0.0)).collect()),
                3 => Some(vec![C64::new(0.0, 0.3); n]),
                _ => None,
            }
        };
        let dg_du =
            |u: &[C64]| -> Vec<C64> { u.iter().zip(&u_target).map(|(&ui, &ti)| ui - ti).collect() };
        let dg_dp = |k: usize, _u: &[C64]| -> f64 { 0.2 * p0[k] };

        let adj = complex_adjoint_gradient(
            &k0,
            &f0,
            dg_du,
            n_params,
            dk_u,
            df,
            dg_dp,
            ComplexAdjointKind::Hermitian,
            Definiteness::PositiveDefinite,
        )
        .unwrap();

        let adj_gen = complex_adjoint_gradient(
            &k0,
            &f0,
            dg_du,
            n_params,
            dk_u,
            df,
            dg_dp,
            ComplexAdjointKind::General,
            Definiteness::General,
        )
        .unwrap();

        let h = 1e-6;
        for k in 0..n_params {
            let (mut pp, mut pm) = (p0, p0);
            pp[k] += h;
            pm[k] -= h;
            let fd = (eval_obj(&pp) - eval_obj(&pm)) / (2.0 * h);
            assert!(
                (adj.grad[k] - fd).abs() < 1e-7 * fd.abs().max(1.0),
                "Hermitian adjoint mismatch at param {k}: adj={} vs fd={fd}",
                adj.grad[k]
            );
            assert!(
                (adj.grad[k] - adj_gen.grad[k]).abs() < 1e-12 * fd.abs().max(1.0),
                "Hermitian vs General mismatch at param {k}"
            );
        }
    }

    #[test]
    fn complex_adjoint_complex_symmetric_matches_finite_differences() {
        let n = 6usize;
        let n_params = 4usize;
        let p0 = [0.8, -0.5, 1.1, 0.6];
        let c_port: Vec<C64> = (0..n)
            .map(|i| C64::new(0.2 + 0.15 * i as f64, -0.3 + 0.05 * i as f64))
            .collect();

        // Build complex-symmetric K(p) (K^T = K != K^H, PML/lossy Maxwell style) and complex f(p).
        let build_kf = |p: &[f64]| -> (Csr<C64>, Vec<C64>) {
            let mut trip = Vec::new();
            for i in 0..n {
                let diag = C64::new(4.0 + p[0] * (1.0 + 0.15 * i as f64), -1.2 - 0.4 * p[1]);
                trip.push((i, i, diag));
                if i + 1 < n {
                    let off = C64::new(-0.9 - 0.25 * p[2], 0.35 + 0.3 * p[3]);
                    trip.push((i, i + 1, off));
                    trip.push((i + 1, i, off));
                }
            }
            let k_mat = Csr::from_triplets(n, n, &trip).unwrap();
            let f: Vec<C64> = (0..n)
                .map(|i| C64::new(0.7 + 0.2 * p[0], 0.4 - 0.35 * p[2] * (1.0 + 0.1 * i as f64)))
                .collect();
            (k_mat, f)
        };

        let eval_obj = |p: &[f64]| -> f64 {
            let (k_mat, f) = build_kf(p);
            let mut fac = ShiftedFactorization::new(&k_mat, None, Definiteness::General).unwrap();
            fac.set_shift(C64::ZERO).unwrap();
            let mut u = f;
            fac.solve_block_in_place(&mut u, 1).unwrap();
            let ctu: C64 = c_port
                .iter()
                .zip(&u)
                .fold(C64::ZERO, |acc, (&ci, &ui)| acc + ci * ui);
            ctu.norm_sqr() + 0.25 * p[0] * p[0]
        };

        let (k0, f0) = build_kf(&p0);
        assert!(k0.is_symmetric(1e-14), "expected complex-symmetric K");
        assert!(
            !k0.is_hermitian(1e-3),
            "K must be non-Hermitian to test K^T != K^H"
        );

        let dk_u = |k: usize, u: &[C64]| -> Vec<C64> {
            let mut out = vec![C64::ZERO; n];
            match k {
                0 => {
                    for i in 0..n {
                        out[i] = C64::new(1.0 + 0.15 * i as f64, 0.0) * u[i];
                    }
                }
                1 => {
                    for i in 0..n {
                        out[i] = C64::new(0.0, -0.4) * u[i];
                    }
                }
                2 => {
                    for i in 0..n - 1 {
                        let c = C64::new(-0.25, 0.0);
                        out[i] += c * u[i + 1];
                        out[i + 1] += c * u[i];
                    }
                }
                3 => {
                    for i in 0..n - 1 {
                        let c = C64::new(0.0, 0.3);
                        out[i] += c * u[i + 1];
                        out[i + 1] += c * u[i];
                    }
                }
                _ => unreachable!(),
            }
            out
        };
        let df = |k: usize| -> Option<Vec<C64>> {
            match k {
                0 => Some(vec![C64::new(0.2, 0.0); n]),
                2 => Some(
                    (0..n)
                        .map(|i| C64::new(0.0, -0.35 * (1.0 + 0.1 * i as f64)))
                        .collect(),
                ),
                _ => None,
            }
        };
        // g(u) = |c^T u|^2 => dg = 2 Re((c^T u)* c^T du) = Re((2 (c^T u) conj(c))^H du).
        let dg_du = |u: &[C64]| -> Vec<C64> {
            let ctu: C64 = c_port
                .iter()
                .zip(u)
                .fold(C64::ZERO, |acc, (&ci, &ui)| acc + ci * ui);
            c_port
                .iter()
                .map(|&ci| ctu.scale(2.0) * ci.conj())
                .collect()
        };
        let dg_dp = |k: usize, _u: &[C64]| -> f64 {
            if k == 0 {
                0.5 * p0[0]
            } else {
                0.0
            }
        };

        let adj = complex_adjoint_gradient(
            &k0,
            &f0,
            dg_du,
            n_params,
            dk_u,
            df,
            dg_dp,
            ComplexAdjointKind::ComplexSymmetric,
            Definiteness::General,
        )
        .unwrap();

        let adj_gen = complex_adjoint_gradient(
            &k0,
            &f0,
            dg_du,
            n_params,
            dk_u,
            df,
            dg_dp,
            ComplexAdjointKind::General,
            Definiteness::General,
        )
        .unwrap();

        // Check K^H lambda == g_u explicitly.
        let kh = k0.transpose().map(|v| v.conj());
        let mut kh_lam = vec![C64::ZERO; n];
        kh.spmv(&adj.lambda, &mut kh_lam);
        let gu = dg_du(&adj.u);
        let adj_res = kh_lam
            .iter()
            .zip(&gu)
            .map(|(a, b)| (*a - *b).norm())
            .fold(0.0, f64::max);
        assert!(adj_res < 1e-12, "K^H lambda != g_u: max err = {adj_res:e}");

        let h = 1e-6;
        for k in 0..n_params {
            let (mut pp, mut pm) = (p0, p0);
            pp[k] += h;
            pm[k] -= h;
            let fd = (eval_obj(&pp) - eval_obj(&pm)) / (2.0 * h);
            assert!(
                (adj.grad[k] - fd).abs() < 1e-7 * fd.abs().max(1.0),
                "ComplexSymmetric adjoint mismatch at param {k}: adj={} vs fd={fd}",
                adj.grad[k]
            );
            assert!(
                (adj.grad[k] - adj_gen.grad[k]).abs() < 1e-12 * fd.abs().max(1.0),
                "ComplexSymmetric vs General mismatch at param {k}"
            );
        }
    }

    #[test]
    fn seam_a3_boundary_shape_sensitivity_matches_finite_difference() {
        // Parametric box [0, a(p)] x [0, b(p)] x [0, c(p)] with linear spatial density G(x, y, z) = 1 + 2x + 3y + 4z.
        // Analytic volume integral J(p) = integral_Omega G dV = a*b*c*(1 + a + 1.5*b + 2*c).
        let box_mesh = |a: f64, b: f64, c: f64| -> (Vec<[f64; 3]>, Vec<[u32; 3]>) {
            let pts = vec![
                [0.0, 0.0, 0.0],
                [a, 0.0, 0.0],
                [a, b, 0.0],
                [0.0, b, 0.0],
                [0.0, 0.0, c],
                [a, 0.0, c],
                [a, b, c],
                [0.0, b, c],
            ];
            // Outward-oriented boundary triangulation of the 6 box faces.
            let tris = vec![
                [0, 2, 1],
                [0, 3, 2], // z = 0 (-z)
                [4, 5, 6],
                [4, 6, 7], // z = c (+z)
                [0, 1, 5],
                [0, 5, 4], // y = 0 (-y)
                [3, 7, 6],
                [3, 6, 2], // y = b (+y)
                [0, 4, 7],
                [0, 7, 3], // x = 0 (-x)
                [1, 2, 6],
                [1, 6, 5], // x = a (+x)
            ];
            (pts, tris)
        };
        let eval_dims = |p: f64| (1.5 + 0.4 * p, 1.2 - 0.2 * p, 0.9 + 0.3 * p);
        let vel_dims = (0.4_f64, -0.2_f64, 0.3_f64);
        let p0 = 0.25_f64;
        let (a0, b0, c0) = eval_dims(p0);
        let (pts, tris) = box_mesh(a0, b0, c0);
        let vels: Vec<[f64; 3]> = pts
            .iter()
            .map(|q| {
                [
                    if q[0] > 0.0 { vel_dims.0 } else { 0.0 },
                    if q[1] > 0.0 { vel_dims.1 } else { 0.0 },
                    if q[2] > 0.0 { vel_dims.2 } else { 0.0 },
                ]
            })
            .collect();

        // 1. Constant density G = 2.5 -> J(p) = 2.5 * a(p) * b(p) * c(p).
        let g_const = vec![2.5; tris.len()];
        let dj_const =
            boundary_shape_sensitivity_from_velocities(&pts, &tris, &g_const, &vels).unwrap();
        let exact_const =
            2.5 * (vel_dims.0 * b0 * c0 + a0 * vel_dims.1 * c0 + a0 * b0 * vel_dims.2);
        let eps = 1e-6;
        let (ap, bp, cp) = eval_dims(p0 + eps);
        let (am, bm, cm) = eval_dims(p0 - eps);
        let fd_const = 2.5 * (ap * bp * cp - am * bm * cm) / (2.0 * eps);
        assert!(
            (dj_const - exact_const).abs() < 1e-13,
            "constant Hadamard shape derivative exact mismatch: got {dj_const}, exact {exact_const}"
        );
        assert!(
            (dj_const - fd_const).abs() < 1e-8,
            "constant Hadamard shape derivative FD mismatch: got {dj_const}, fd {fd_const}"
        );

        // 2. Linear nodal density G(x,y,z) = 1 + 2x + 3y + 4z -> exact P1-P1 surface integral matches dJ/dp.
        let g_nodal: Vec<f64> = pts
            .iter()
            .map(|q| 1.0 + 2.0 * q[0] + 3.0 * q[1] + 4.0 * q[2])
            .collect();
        let dj_nodal = boundary_shape_sensitivity_nodal(&pts, &tris, &g_nodal, &vels).unwrap();
        let j_of = |a: f64, b: f64, c: f64| a * b * c * (1.0 + a + 1.5 * b + 2.0 * c);
        let exact_nodal = vel_dims.0 * b0 * c0 * (1.0 + 2.0 * a0 + 1.5 * b0 + 2.0 * c0)
            + a0 * vel_dims.1 * c0 * (1.0 + a0 + 3.0 * b0 + 2.0 * c0)
            + a0 * b0 * vel_dims.2 * (1.0 + a0 + 1.5 * b0 + 4.0 * c0);
        let fd_nodal = (j_of(ap, bp, cp) - j_of(am, bm, cm)) / (2.0 * eps);
        assert!(
            (dj_nodal - exact_nodal).abs() < 1e-13,
            "nodal Hadamard shape derivative exact mismatch: got {dj_nodal}, exact {exact_nodal}"
        );
        assert!(
            (dj_nodal - fd_nodal).abs() < 1e-8,
            "nodal Hadamard shape derivative FD mismatch: got {dj_nodal}, fd {fd_nodal}"
        );
    }
}
