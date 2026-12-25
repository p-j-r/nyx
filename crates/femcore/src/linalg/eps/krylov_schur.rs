use super::orth::{orthogonalize, OrthWork};
use super::{EigenResult, EpsError, EpsOptions, EpsReason, HistoryEntry, Kind, Timings};
use crate::linalg::basis::Basis;
use crate::linalg::dense::{hermitian_eig, reorder, schur, triangular_eigenvector, Dense};
use crate::linalg::faer_glue::FaerScalar;
use crate::linalg::linop::LinearOperator;
use crate::linalg::rng::random_vector;
use crate::linalg::scalar::{Scalar, C64};
use crate::linalg::vecops::{norm2, scale_real};
use std::time::Instant;

fn map_op_err(msg: String) -> EpsError {
    if msg == crate::progress::CANCELLED {
        EpsError::Cancelled
    } else {
        EpsError::Operator(msg)
    }
}

/// Ritz data of the active window, in "most wanted first" order.
struct Ritz<T: Scalar> {
    theta: Vec<C64>,
    /// Residual norm estimates `‖F·Q·y‖/‖y‖` (`y` = unit vector or triangular eigenvector).
    rho: Vec<f64>,
    /// Orthogonal/unitary transformation (`m × m`, columns in wanted order).
    q: Dense<T>,
    /// Upper triangular Schur factor in wanted order (general kind only).
    s: Option<Dense<C64>>,
}

/// Thick-restart Krylov–Schur with locking for `op·x = λ x`.
///
/// * `weight`: Hermitian positive (semi)definite `B`; when given, the basis is orthonormal in
///   `⟨x,y⟩ = xᴴBy` and `op` must be self-adjoint in it (e.g. `(A−σB)⁻¹B`). Use `None` for the
///   Euclidean inner product.
/// * `start`: first start vector (the other block columns are pseudo-random); `None` uses a
///   fixed pseudo-random vector.
///
/// Follows SLEPc's `EPSKRYLOVSCHUR`: restart keeps `max(1, ⌊(nv−k)·keep⌋)` Ritz vectors beyond
/// the `k` converged ones, convergence is the leading run of Ritz pairs (in wanted order) with
/// `‖r‖ < tol·|θ|`, and defaults for `ncv`/`max_it` are SLEPc's. For `block_size = 1` and the
/// Hermitian kind this reproduces SLEPc's restart and matvec counts on the problems tested (see
/// `docs/STATUS.md`).
///
/// Residual estimates for [`Kind::General`] use the eigenvector of the triangular factor,
/// ignoring the (locked-part) components of the eigenvector; callers that need guaranteed
/// accuracy must recompute `‖Ax − λBx‖` themselves, which [`crate::linalg::problem`] does.
pub fn krylov_schur<T, A>(
    op: &A,
    weight: Option<&dyn LinearOperator<T>>,
    start: Option<&[T]>,
    opts: &EpsOptions,
) -> Result<EigenResult<T>, EpsError>
where
    T: Scalar + FaerScalar,
    A: LinearOperator<T> + ?Sized,
{
    let (_session, res) = KrylovSchurSession::start(op, weight, start, opts)?;
    Ok(res)
}

/// Resumable Krylov–Schur decomposition keeping locked Schur vectors `V` and projected factor
/// `T` intact across incremental `nev` expansions (e.g. PML / guided-mode oversolve retries).
pub struct KrylovSchurSession<T: Scalar> {
    n: usize,
    b: usize,
    ncv: usize,
    weighted: bool,
    opts: EpsOptions,
    v: Basis<T>,
    t: Dense<T>,
    lam: Vec<C64>,
    errs: Vec<f64>,
    work: OrthWork<T>,
    nconv: usize,
    kept: usize,
    its: usize,
    matvecs: usize,
    last_final_nv: usize,
    last_reason: EpsReason,
    /// [`Self::run_loop`] may widen the basis: a non-Hermitian problem whose basis size the caller left to the solver.
    auto_ncv: bool,
    /// [`Self::run_loop`] did widen it. The converged pairs beyond `nev` that a wider basis yields are kept for a later
    /// [`Self::expand`] and not returned, so the caller gets as many modes as it asked for.
    widened: bool,
    /// The last call ended because of [`blocked_by_null_space`]: its unconverged Ritz pairs are null vectors, not modes.
    only_null_space_left: bool,
}

/// Restarts a call may take before a basis of default size is widened (see [`widened_ncv`]).
const RESTARTS_BEFORE_WIDENING: usize = 5;
/// Block steps per restart of a widened basis.
const WIDENED_BLOCK_STEPS: usize = 10;

/// Restarts without a newly converged eigenpair before [`blocked_by_null_space`] ends the iteration.
const NULL_SPACE_STALL_RESTARTS: usize = 12;

/// Whether the null space of `A` (`λ = 0`) is all that is left among the wanted Ritz values `active` (sorted, nearest first).
///
/// Curl-curl and waveguide pencils have thousands of eigenvalues `λ = 0` (gradient fields). Seen from the shift `σ` they all
/// sit at `|θ| = 1/|σ|`, and the convergence test is relative to `|λ|`, so a computed one never passes: rounding alone leaves
/// `ε·|σ|/|λ| > tol`. If fewer than `nev` eigenvalues are nearer to `σ` than zero is, the remaining restarts cannot help.
/// A mode nearer than zero that is still converging keeps `|θ|` above the 1 % band and the iteration going; an eigenvalue
/// that is merely small (above `1e-9·|σ|`) is not mistaken for zero.
fn blocked_by_null_space(active: &[C64], sigma: C64, tol: f64) -> bool {
    let s = sigma.norm();
    let in_null_space = |th: &C64| {
        let lam = (sigma + C64::ONE / *th).norm();
        lam < 1e-9 * s && lam * tol < f64::EPSILON * s
    };
    s > 0.0 && active.iter().all(|th| th.norm() * s <= 1.01) && active.iter().any(in_null_space)
}

/// Basis size for a block iteration that is slow to converge.
///
/// The default size leaves room for only three or four block steps between restarts, whatever the block size: with
/// `nev = b = 8` it is 32 columns, a Krylov polynomial of degree 4. That is enough for well-separated eigenvalues and cheap,
/// but clustered ones (guided modes next to a PML continuum) then need hundreds of restarts or never converge.
fn widened_ncv(nev: usize, b: usize, n: usize) -> usize {
    (nev + WIDENED_BLOCK_STEPS * b).min(n.saturating_sub(b))
}

impl<T: Scalar + FaerScalar> KrylovSchurSession<T> {
    /// Starts a Krylov–Schur session and solves for `opts.nev` eigenpairs.
    pub fn start<A>(
        op: &A,
        weight: Option<&dyn LinearOperator<T>>,
        start: Option<&[T]>,
        opts: &EpsOptions,
    ) -> Result<(Self, EigenResult<T>), EpsError>
    where
        A: LinearOperator<T> + ?Sized,
    {
        let mut sess = Self::init(op, weight, start, opts)?;
        let res = sess.run_guarded(op, weight, opts.max_it)?;
        Ok((sess, res))
    }

    /// Expands the active subspace to solve for `new_nev` eigenpairs while reusing all locked
    /// Schur vectors and the continuation block already stored in `self`.
    pub fn expand<A>(
        &mut self,
        op: &A,
        weight: Option<&dyn LinearOperator<T>>,
        new_nev: usize,
        new_ncv: Option<usize>,
        new_tol: Option<f64>,
        additional_max_it: Option<usize>,
    ) -> Result<EigenResult<T>, EpsError>
    where
        A: LinearOperator<T> + ?Sized,
    {
        if new_nev == 0 || new_nev > self.n {
            return Err(EpsError::InvalidArgument("nev must be in 1..=n"));
        }
        if let Some(tol) = new_tol {
            if tol.is_nan() || tol <= 0.0 {
                return Err(EpsError::InvalidArgument("tol must be positive"));
            }
            self.opts.tol = tol;
        }
        if weight.is_some() != self.weighted {
            return Err(EpsError::InvalidArgument(
                "weight presence cannot change during KrylovSchurSession continuation",
            ));
        }
        if weight.is_some_and(|w| w.dim() != self.n) {
            return Err(EpsError::InvalidArgument(
                "weight matrix dimension differs from the operator",
            ));
        }
        self.opts.nev = new_nev;
        if new_tol.is_none() && self.nconv >= new_nev && self.last_reason == EpsReason::Converged {
            let tm = Timings {
                weight: self.work.b_time.as_secs_f64(),
                ..Timings::default()
            };
            return Ok(self.extract_result(
                self.last_final_nv.max(self.nconv),
                EpsReason::Converged,
                0,
                0,
                tm,
                Vec::new(),
            ));
        }
        let default_ncv = (2 * new_nev).max(new_nev + 15).max(new_nev + 3 * self.b);
        let max_allowed = self.n.saturating_sub(self.b);
        let desired_ncv = new_ncv
            .unwrap_or(default_ncv)
            .max(self.ncv)
            .max(self.kept + self.b)
            .min(max_allowed);
        if desired_ncv < new_nev + 1 || desired_ncv < self.b + 1 || desired_ncv < self.kept + self.b
        {
            return Err(EpsError::InvalidArgument(
                "problem too small for this nev/block size (n >= nev + block_size + 1 is needed); use a dense solver",
            ));
        }
        self.auto_ncv = new_ncv.is_none() && self.auto_ncv;
        self.grow_basis(desired_ncv);
        self.run_guarded(op, weight, additional_max_it.or(self.opts.max_it))
    }

    /// Makes room for `ncv` basis columns, keeping the decomposition; never shrinks.
    fn grow_basis(&mut self, ncv: usize) {
        if ncv > self.ncv {
            self.v.grow_cols(ncv + self.b);
            self.t = self.t.resized(ncv + self.b, ncv);
            self.lam.resize(ncv, C64::ZERO);
            self.errs.resize(ncv, f64::INFINITY);
            self.work.ensure_max_k(ncv + self.b);
            self.ncv = ncv;
            self.opts.ncv = Some(ncv);
        }
    }

    pub fn block_size(&self) -> usize {
        self.b
    }

    pub fn total_restarts(&self) -> usize {
        self.its
    }

    pub fn total_matvecs(&self) -> usize {
        self.matvecs
    }

    fn run_guarded<A>(
        &mut self,
        op: &A,
        weight: Option<&dyn LinearOperator<T>>,
        max_it_opt: Option<usize>,
    ) -> Result<EigenResult<T>, EpsError>
    where
        A: LinearOperator<T> + ?Sized,
    {
        use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};
        match catch_unwind(AssertUnwindSafe(|| self.run_loop(op, weight, max_it_opt))) {
            Ok(res) => res,
            Err(payload) => match payload.downcast::<crate::linalg::direct::SolverUnwind>() {
                Ok(su) => match su.0 {
                    crate::linalg::direct::SolverError::Cancelled => Err(EpsError::Cancelled),
                    other => Err(EpsError::Solver(other)),
                },
                Err(payload) => resume_unwind(payload),
            },
        }
    }

    fn init<A>(
        op: &A,
        weight: Option<&dyn LinearOperator<T>>,
        start: Option<&[T]>,
        opts: &EpsOptions,
    ) -> Result<Self, EpsError>
    where
        A: LinearOperator<T> + ?Sized,
    {
        use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};
        match catch_unwind(AssertUnwindSafe(|| {
            Self::init_inner(op, weight, start, opts)
        })) {
            Ok(res) => res,
            Err(payload) => match payload.downcast::<crate::linalg::direct::SolverUnwind>() {
                Ok(su) => match su.0 {
                    crate::linalg::direct::SolverError::Cancelled => Err(EpsError::Cancelled),
                    other => Err(EpsError::Solver(other)),
                },
                Err(payload) => resume_unwind(payload),
            },
        }
    }

    fn init_inner<A>(
        op: &A,
        weight: Option<&dyn LinearOperator<T>>,
        start: Option<&[T]>,
        opts: &EpsOptions,
    ) -> Result<Self, EpsError>
    where
        A: LinearOperator<T> + ?Sized,
    {
        let n = op.dim();
        let nev = opts.nev;
        let b = opts.block_size;
        if nev == 0 || nev > n {
            return Err(EpsError::InvalidArgument("nev must be in 1..=n"));
        }
        if b == 0 {
            return Err(EpsError::InvalidArgument("block_size must be at least 1"));
        }
        if opts.tol.is_nan() || opts.tol <= 0.0 {
            return Err(EpsError::InvalidArgument("tol must be positive"));
        }
        if !(0.1..=0.9).contains(&opts.keep) {
            return Err(EpsError::InvalidArgument("keep must be in [0.1, 0.9]"));
        }
        if opts.kind == Kind::General && !T::IS_COMPLEX {
            return Err(EpsError::Unsupported(
                "the general (non-Hermitian) kind needs a complex scalar",
            ));
        }
        if weight.is_some_and(|w| w.dim() != n) {
            return Err(EpsError::InvalidArgument(
                "weight matrix dimension differs from the operator",
            ));
        }
        if start.is_some_and(|s| s.is_empty() || s.len() % n != 0) {
            return Err(EpsError::InvalidArgument("start vector has wrong length"));
        }
        let default_ncv = (2 * nev).max(nev + 15).max(nev + 3 * b);
        let ncv = opts.ncv.unwrap_or(default_ncv).min(n.saturating_sub(b));
        if ncv < nev + 1 || ncv < b + 1 {
            return Err(EpsError::InvalidArgument(
                "problem too small for this nev/block size (n >= nev + block_size + 1 is needed); use a dense solver",
            ));
        }
        let weighted = weight.is_some();
        let ld = ncv + b;

        let mut v = Basis::<T>::new(n, ncv + b);
        let t = Dense::<T>::zeros(ld, ncv);
        let lam = vec![C64::ZERO; ncv];
        let errs = vec![f64::INFINITY; ncv];
        let mut work = OrthWork::<T>::new(n, ncv + b, b, weighted, opts.seed ^ 0xB0B0_B0B0);
        let mut matvecs = 0usize;

        {
            let cols = v.cols_mut(0, b);
            let given = start.map_or(0, |s| (s.len() / n).min(b));
            match start {
                Some(s) => cols[..n * given].copy_from_slice(&s[..n * given]),
                None => cols[..n].copy_from_slice(&random_vector::<T>(n, opts.seed)),
            }
            for c in given.max(1)..b {
                cols[c * n..(c + 1) * n].copy_from_slice(&random_vector::<T>(
                    n,
                    opts.seed.wrapping_add(0x1000 + c as u64),
                ));
            }
            let nrm = norm2(&cols[..n]);
            if nrm.is_nan() || nrm <= 0.0 || !nrm.is_finite() {
                return Err(EpsError::InvalidArgument(
                    "start vector must be non-zero and finite",
                ));
            }
            let in_range = opts
                .start_in_range
                .unwrap_or(weighted && opts.kind == Kind::Hermitian);
            if in_range {
                let mut tmp = vec![T::ZERO; n * b];
                op.try_apply_block(&cols[..n * b], &mut tmp, b)
                    .map_err(map_op_err)?;
                matvecs += b;
                cols[..n * b].copy_from_slice(&tmp);
                let nr = norm2(&cols[..n]);
                if nr.is_nan() || nr <= 0.0 {
                    return Err(EpsError::InvalidArgument(
                        "start vector lies in the null space of the operator",
                    ));
                }
            }
            let (head, w) = v.split_cols_mut(0);
            orthogonalize(head, 0, &mut w[..n * b], b, weight, &mut work);
            if weighted {
                std::mem::swap(&mut work.u, &mut work.bx);
            }
        }

        Ok(Self {
            n,
            b,
            ncv,
            weighted,
            opts: opts.clone(),
            v,
            t,
            lam,
            errs,
            work,
            nconv: 0,
            kept: 0,
            its: 0,
            matvecs,
            last_final_nv: 0,
            last_reason: EpsReason::Converged,
            auto_ncv: opts.ncv.is_none() && opts.kind == Kind::General,
            widened: false,
            only_null_space_left: false,
        })
    }

    fn run_loop<A>(
        &mut self,
        op: &A,
        weight: Option<&dyn LinearOperator<T>>,
        max_it_opt: Option<usize>,
    ) -> Result<EigenResult<T>, EpsError>
    where
        A: LinearOperator<T> + ?Sized,
    {
        let t_start = Instant::now();
        let (n, b, nev) = (self.n, self.b, self.opts.nev);
        let mut ncv = self.ncv;
        let max_it = max_it_opt.unwrap_or_else(|| 100.max(2 * n / ncv));
        let mut tm = Timings::default();
        let mut history = Vec::new();
        let mut call_its = 0usize;
        let matvecs_before = self.matvecs;
        let mut stagnant_outlier_its = 0usize;
        let mut null_space_its = 0usize;
        self.only_null_space_left = false;
        let mut last_note = t_start;
        let final_nv;
        let reason;
        let bt_start = self.work.b_time;

        loop {
            if crate::progress::check().is_err() {
                return Err(EpsError::Cancelled);
            }
            self.its += 1;
            call_its += 1;

            // ---- Expand the Krylov–Schur decomposition from `kept` columns to `nv`.
            let mut j0 = self.kept;
            while j0 + b <= ncv {
                let k = j0 + b;
                {
                    let (head, tail) = self.v.split_cols_mut(k);
                    let y = &mut tail[..n * b];
                    let t0 = Instant::now();
                    if self.weighted {
                        op.try_apply_block_with_bx(head.cols(j0, k), &self.work.bx, y, b)
                            .map_err(map_op_err)?;
                    } else {
                        op.try_apply_block(head.cols(j0, k), y, b)
                            .map_err(map_op_err)?;
                    }
                    tm.operator += t0.elapsed().as_secs_f64();
                    self.matvecs += b;
                    let (t1, bt0) = (Instant::now(), self.work.b_time);
                    orthogonalize(head, k, y, b, weight, &mut self.work);
                    let dt = t1.elapsed().as_secs_f64() - (self.work.b_time - bt0).as_secs_f64();
                    tm.orthogonalize += dt;
                }
                for c in 0..b {
                    for i in 0..k {
                        self.t[(i, j0 + c)] = self.work.h[i + c * k];
                    }
                    for i in 0..=c {
                        self.t[(k + i, j0 + c)] = self.work.r[i + c * b];
                    }
                }
                if self.weighted {
                    std::mem::swap(&mut self.work.u, &mut self.work.bx);
                }
                j0 += b;
            }
            let nv = j0;

            // ---- Projected problem on the active window [nconv, nv).
            let nconv_old = self.nconv;
            let m = nv - nconv_old;
            let t0 = Instant::now();
            let ritz = solve_projected(&self.t, nconv_old, nv, b, &self.opts)?;
            tm.dense += t0.elapsed().as_secs_f64();

            let mut k = nconv_old;
            let mut run = true;
            let (mut cycle_errs, mut cycle_ritz) = (Vec::new(), Vec::new());
            for p in 0..m {
                let (theta, rho) = (ritz.theta[p], ritz.rho[p]);
                let err = if rho == 0.0 {
                    0.0
                } else if theta.norm() > 0.0 {
                    match self.opts.original_shift {
                        None => rho / theta.norm(),
                        Some(sigma) => {
                            let lam_norm = (sigma + C64::ONE / theta).norm();
                            let denom = theta.norm() * lam_norm.min(1.0);
                            if denom > 0.0 {
                                rho / denom
                            } else {
                                f64::MAX
                            }
                        }
                    }
                } else {
                    f64::MAX
                };
                self.lam[nconv_old + p] = theta;
                self.errs[nconv_old + p] = err;
                if run && err < self.opts.tol {
                    k += 1;
                } else {
                    run = false;
                }
                if self.opts.record_history && p < nev + 2 {
                    cycle_errs.push(err);
                    cycle_ritz.push(theta);
                }
            }
            if self.opts.record_history {
                history.push(HistoryEntry {
                    cycle: self.its,
                    nconv: k,
                    nv,
                    matvecs: self.matvecs,
                    errors: cycle_errs,
                    ritz: cycle_ritz,
                });
            }
            crate::progress::fraction((k as f64 / nev.max(1) as f64).clamp(0.0, 0.99));
            if call_its == 1 || k > nconv_old || last_note.elapsed().as_secs_f64() >= 2.0 {
                let active = if k < nev.min(nv) {
                    &self.errs[k..nev.min(nv)]
                } else {
                    &self.errs[..nev.min(nv)]
                };
                let best = active.iter().copied().fold(f64::INFINITY, f64::min);
                let worst = active.iter().copied().fold(0.0_f64, f64::max);
                crate::progress::note(format!(
                    "Krylov-Schur restart {}: converged {k}/{nev}, active residual {best:.1e}..{worst:.1e} (goal {:.0e}), {} matvecs",
                    self.its, self.opts.tol, self.matvecs
                ));
                last_note = Instant::now();
            }

            if self.opts.original_shift.is_some() && k < nev && k >= 1 && k == nconv_old {
                let locked_max = self.lam[..k]
                    .iter()
                    .map(|v| v.norm())
                    .fold(0.0_f64, f64::max);
                let active_max = ritz.theta.get(k - nconv_old).map_or(0.0, |v| v.norm());
                if active_max > 0.0 && locked_max / active_max > 1e8 {
                    stagnant_outlier_its += 1;
                } else {
                    stagnant_outlier_its = 0;
                }
            } else {
                stagnant_outlier_its = 0;
            }

            null_space_its = match self.opts.original_shift {
                Some(sigma)
                    if self.opts.kind == Kind::General
                        && k == nconv_old
                        && k < nev.min(nv)
                        && blocked_by_null_space(
                            &self.lam[k..nev.min(nv)],
                            sigma,
                            self.opts.tol,
                        ) =>
                {
                    null_space_its + 1
                }
                _ => 0,
            };

            let stop = if k >= nev {
                Some(EpsReason::Converged)
            } else if null_space_its >= NULL_SPACE_STALL_RESTARTS {
                self.only_null_space_left = true;
                crate::progress::note(format!(
                    "Krylov-Schur stopped at restart {}: {k} eigenvalues are nearer to the target than the null space (eigenvalue 0) of the operator; {nev} were asked for",
                    self.its
                ));
                Some(EpsReason::DivergedIts)
            } else if call_its >= max_it || stagnant_outlier_its >= 12 {
                Some(EpsReason::DivergedIts)
            } else {
                None
            };
            let l = match stop {
                Some(EpsReason::Converged) => 0,
                Some(EpsReason::DivergedIts) => nev.min(nv).saturating_sub(k),
                None if k == nv => 0,
                None => 1
                    .max(((nv - k) as f64 * self.opts.keep) as usize)
                    .min(ncv - k - b),
            };

            // ---- Restart: V[:, nconv..] ← V[:, nconv..nv]·Q, rebuild the leading part of T.
            let t0 = Instant::now();
            let cols = k - nconv_old + l;
            let new_kept = nconv_old + cols;
            let q_sel = &ritz.q.as_slice()[..m * cols];
            let mut fq = Dense::<T>::zeros(b, cols);
            for c in 0..cols {
                for r in 0..b {
                    let mut s = T::ZERO;
                    for i in 0..m {
                        s += self.t[(nv + r, nconv_old + i)] * q_sel[c * m + i];
                    }
                    fq[(r, c)] = s;
                }
            }
            let mut locked_coupling = Dense::<T>::zeros(nconv_old, cols);
            if self.opts.kind == Kind::General {
                for c in 0..cols {
                    for r in 0..nconv_old {
                        let mut s = T::ZERO;
                        for i in 0..m {
                            s += self.t[(r, nconv_old + i)] * q_sel[c * m + i];
                        }
                        locked_coupling[(r, c)] = s;
                    }
                }
            }
            if cols > 0 {
                self.v.mult_in_place(nconv_old, m, cols, q_sel, m);
            }
            for c in nconv_old..ncv {
                self.t.col_mut(c).fill(T::ZERO);
            }
            for c in 0..cols {
                let th = ritz.theta[c];
                match &ritz.s {
                    None => self.t[(nconv_old + c, nconv_old + c)] = T::from_f64(th.re),
                    Some(s) => {
                        for r in 0..=c {
                            self.t[(nconv_old + r, nconv_old + c)] =
                                T::from_parts(s[(r, c)].re, s[(r, c)].im);
                        }
                        for r in 0..nconv_old {
                            self.t[(r, nconv_old + c)] = locked_coupling[(r, c)];
                        }
                    }
                }
                if nconv_old + c >= k {
                    for r in 0..b {
                        self.t[(new_kept + r, nconv_old + c)] = fq[(r, c)];
                    }
                }
            }
            self.lam[nconv_old..nconv_old + cols].copy_from_slice(&ritz.theta[..cols]);
            self.nconv = k;
            self.v.move_cols(nv, new_kept, b);
            self.kept = new_kept;
            tm.restart += t0.elapsed().as_secs_f64();

            if let Some(r) = stop {
                final_nv = nv;
                reason = r;
                break;
            }
            if self.auto_ncv && b > 1 && call_its == RESTARTS_BEFORE_WIDENING {
                self.grow_basis(widened_ncv(nev, b, n));
                self.widened = self.ncv > ncv;
                ncv = self.ncv;
            }
        }

        self.last_final_nv = final_nv;
        self.last_reason = reason;
        tm.weight = self.work.b_time.saturating_sub(bt_start).as_secs_f64();
        tm.total = t_start.elapsed().as_secs_f64();
        let call_matvecs = self.matvecs - matvecs_before;
        Ok(self.extract_result(final_nv, reason, call_its, call_matvecs, tm, history))
    }

    fn extract_result(
        &self,
        final_nv: usize,
        reason: EpsReason,
        call_its: usize,
        call_matvecs: usize,
        mut tm: Timings,
        history: Vec<HistoryEntry>,
    ) -> EigenResult<T> {
        let t0 = Instant::now();
        let n_out =
            if reason == EpsReason::DivergedIts && !(self.only_null_space_left && self.nconv > 0) {
                self.nconv.max(self.opts.nev.min(final_nv))
            } else {
                self.nconv
            };
        let mut idx: Vec<usize> = (0..n_out).collect();
        idx.sort_by(|&x, &y| {
            self.opts
                .which
                .key(self.lam[x])
                .total_cmp(&self.opts.which.key(self.lam[y]))
        });
        if self.widened {
            idx.truncate(self.opts.nev);
        }
        let kept = idx.len();
        let mut vectors = Basis::<T>::new(self.n, kept.max(1));
        if self.opts.kind == Kind::General && n_out > 0 {
            let tc = Dense::<C64>::from_fn(n_out, n_out, |i, j| {
                if i <= j {
                    self.t[(i, j)].to_c64()
                } else {
                    C64::ZERO
                }
            });
            let mut y = Dense::<T>::zeros(n_out, kept);
            for (dst, &src) in idx.iter().enumerate() {
                let col = triangular_eigenvector(&tc, n_out, src);
                for (i, c) in col.iter().enumerate() {
                    y[(i, dst)] = T::from_parts(c.re, c.im);
                }
            }
            self.v
                .mult_into(0, n_out, kept, y.as_slice(), n_out, &mut vectors, 0);
            for p in 0..kept {
                let nrm = norm2(vectors.col(p));
                scale_real(1.0 / nrm, vectors.col_mut(p));
            }
        } else {
            for (dst, &src) in idx.iter().enumerate() {
                vectors.col_mut(dst).copy_from_slice(self.v.col(src));
            }
        }
        tm.restart += t0.elapsed().as_secs_f64();
        EigenResult {
            reason,
            values: idx.iter().map(|&i| self.lam[i]).collect(),
            errors: idx.iter().map(|&i| self.errs[i]).collect(),
            vectors,
            nconv: self.nconv.min(kept),
            ncv: self.ncv,
            iterations: call_its,
            matvecs: call_matvecs,
            b_products: self.work.b_products,
            breakdowns: self.work.breakdowns,
            orth_calls: self.work.calls,
            orth_refinements: self.work.refinements,
            timings: tm,
            history,
        }
    }
}

/// Solves the projected problem of the active window `[nconv, nv)` and orders the Ritz pairs.
fn solve_projected<T: Scalar + FaerScalar>(
    t: &Dense<T>,
    nconv: usize,
    nv: usize,
    b: usize,
    opts: &EpsOptions,
) -> Result<Ritz<T>, EpsError> {
    let m = nv - nconv;
    let f = |r: usize, i: usize| t[(nv + r, nconv + i)];
    match opts.kind {
        Kind::Hermitian => {
            // Use the computed upper triangle and mirror it (the lower part holds only the
            // restart coupling).
            let tact = Dense::<T>::from_fn(m, m, |i, j| {
                if i < j {
                    t[(nconv + i, nconv + j)]
                } else if i > j {
                    t[(nconv + j, nconv + i)].conj()
                } else {
                    T::from_f64(t[(nconv + i, nconv + i)].re())
                }
            });
            let (w, q) = hermitian_eig(&tact)?;
            let mut order: Vec<usize> = (0..m).collect();
            order.sort_by(|&x, &y| {
                opts.which
                    .key(C64::new(w[x], 0.0))
                    .total_cmp(&opts.which.key(C64::new(w[y], 0.0)))
            });
            let qs = Dense::<T>::from_fn(m, m, |i, p| q[(i, order[p])]);
            let mut rho = vec![0.0; m];
            for p in 0..m {
                let mut s = 0.0;
                for r in 0..b {
                    let mut z = T::ZERO;
                    for i in 0..m {
                        z += f(r, i) * qs[(i, p)];
                    }
                    s += z.modulus_sq();
                }
                rho[p] = s.sqrt();
            }
            Ok(Ritz {
                theta: order.iter().map(|&i| C64::new(w[i], 0.0)).collect(),
                rho,
                q: qs,
                s: None,
            })
        }
        Kind::General => {
            let tact = Dense::<C64>::from_fn(m, m, |i, j| t[(nconv + i, nconv + j)].to_c64());
            let (mut s, mut z) = schur(&tact)?;
            reorder(&mut s, &mut z, m, |c| opts.which.key(c));
            // F·Z (b × m)
            let fz = Dense::<C64>::from_fn(b, m, |r, c| {
                (0..m).fold(C64::ZERO, |a, i| a + f(r, i).to_c64() * z[(i, c)])
            });
            let mut rho = vec![0.0; m];
            for (p, rho_p) in rho.iter_mut().enumerate() {
                let y = triangular_eigenvector(&s, m, p);
                let ynorm = y.iter().map(|c| c.norm_sqr()).sum::<f64>().sqrt();
                let mut acc = 0.0;
                for r in 0..b {
                    let val = (0..=p).fold(C64::ZERO, |a, i| a + fz[(r, i)] * y[i]);
                    acc += val.norm_sqr();
                }
                *rho_p = acc.sqrt() / ynorm;
            }
            let theta = (0..m).map(|p| s[(p, p)]).collect();
            let q = Dense::<T>::from_fn(m, m, |i, j| T::from_parts(z[(i, j)].re, z[(i, j)].im));
            Ok(Ritz {
                theta,
                rho,
                q,
                s: Some(s),
            })
        }
    }
}
