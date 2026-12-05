use super::cancel::{cancel_point, catching_cancel, CancelUnwind, Guarded};
use super::direct::fill_ordering;
use crate::linalg::arnoldi_real::{EigOpts, EigPairs};
use crate::linalg::csr::{CCsr, Csr, RCsr};
use crate::linalg::direct::{Definiteness, ShiftedFactorization, ShiftedSolver, SingularRecovery};
use crate::linalg::eps::{krylov_schur, EpsError, EpsOptions, EpsReason, Kind, Which};
use crate::linalg::faer_glue::FaerScalar;
use crate::linalg::linop::LinearOperator;
use crate::linalg::mixed::{LowPrecision, MixedPrecisionLu};
use crate::linalg::problem::Symmetry;
use crate::linalg::scalar::{Scalar, C64};
use crate::linalg::vecops::norm2;
use crate::progress;
use serde::{Deserialize, Serialize};
use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};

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
    if nev == 0 || nev >= n {
        return Err("number of eigenvalues must be between 1 and n-1".into());
    }
    if sym == Symmetry::General && !T::IS_COMPLEX {
        return Err(
            "a general pencil needs complex arithmetic (use eigs_real_general_near)".into(),
        );
    }
    progress::check()?;
    let _stage = progress::stage(format!(
        "mixed-precision shift-and-invert Krylov-Schur eigensolver ({nev} modes, {n} unknowns)"
    ));
    let mut fac = MixedPrecisionLu::new(a, Some(b))
        .map_err(|e| format!("mixed-precision sparse factorisation failed: {e}"))?;
    fac.exact_recovery = SingularRecovery::Disabled;
    let scale = sigma.modulus().max(1.0);
    let mut shifts = vec![sigma];
    for &m in &[1e-6_f64, 1e-4_f64] {
        let step = m * scale;
        if T::IS_COMPLEX {
            shifts.push(sigma + T::from_parts(step, 0.1 * step));
            shifts.push(sigma + T::from_parts(-step, 0.1 * step));
        } else {
            shifts.push(sigma + T::from_f64(-step));
            shifts.push(sigma + T::from_f64(step));
        }
    }
    let mut last_singular_err = String::new();
    for (attempt, &cand_sigma) in shifts.iter().enumerate() {
        {
            let kind = if T::IS_COMPLEX { "complex " } else { "" };
            let _f = progress::stage(format!(
                "factorising the {kind}shifted matrix ({n} unknowns, f32+IR); this cannot be interrupted"
            ));
            match crate::par::on_factor_pool(|| fac.set_shift(cand_sigma)) {
                Ok(()) => {}
                Err(crate::linalg::direct::SolverError::Singular) => {
                    last_singular_err = "matrix is singular at this shift".into();
                    continue;
                }
                Err(e) => return Err(format!("mixed-precision sparse factorisation failed: {e}")),
            }
        }
        progress::check()?;
        if attempt > 0 {
            let _p = progress::stage(format!(
                "mixed-precision shift-and-invert retrying with perturbed shift ({cand_sigma:?})"
            ));
        }
        match eigs_near_with_solver(a, b, cand_sigma, nev, sym, opts, None, project, &fac) {
            Ok(pairs) => return Ok(pairs),
            Err(e) if e.to_ascii_lowercase().contains("singular") => {
                last_singular_err = e;
            }
            Err(e) => return Err(e),
        }
    }
    Err(format!(
        "mixed-precision shift-and-invert failed at search shift and small perturbations ({last_singular_err}); try adjusting f_search or using solver='direct'"
    ))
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
    let n = a.nrows();
    if nev == 0 || nev >= n {
        return Err("number of eigenvalues must be between 1 and n-1".into());
    }
    if sym == Symmetry::General && !T::IS_COMPLEX {
        return Err(
            "a general pencil needs complex arithmetic (use eigs_real_general_near)".into(),
        );
    }
    progress::check()?;
    let _stage = progress::stage(format!(
        "shift-and-invert Krylov-Schur eigensolver ({nev} modes, {n} unknowns)"
    ));
    let mut fac = ShiftedFactorization::new(a, Some(b), definiteness)
        .map_err(|e| format!("sparse factorisation failed: {e}"))?;
    fac.ordering = fill_ordering(n);
    fac.recovery = SingularRecovery::PerturbShift;
    fac.accept_perturbed_shift = true;
    {
        let kind = if T::IS_COMPLEX { "complex " } else { "" };
        let _f = progress::stage(format!(
            "factorising the {kind}shifted matrix ({n} unknowns); this cannot be interrupted"
        ));
        crate::par::on_factor_pool(|| fac.set_shift(sigma)).map_err(|e| {
            format!("sparse factorisation failed (singular matrix at the search shift?): {e}")
        })?;
    }
    let diag = fac.diagnostics();
    let shift_delta = diag.shift_perturbation_re.hypot(diag.shift_perturbation_im);
    if shift_delta > 1e-3 * sigma.modulus().max(1.0) {
        let _w = progress::stage(format!(
            "shift-and-invert perturbed search shift by {shift_delta:.3e} due to near-singular pencil"
        ));
    }
    let effective_sigma = fac.factor_sigma();
    progress::check()?;
    eigs_near_with_solver(
        a,
        b,
        effective_sigma,
        nev,
        sym,
        opts,
        max_dim,
        project,
        &fac,
    )
}

#[allow(clippy::too_many_arguments)]
fn eigs_near_with_solver<T: FaerScalar>(
    a: &Csr<T>,
    b: &Csr<T>,
    effective_sigma: T,
    nev: usize,
    sym: Symmetry,
    opts: &EigenOptions,
    max_dim: Option<usize>,
    project: Option<Projector<'_, T>>,
    fac: &(dyn ShiftedSolver<T> + Sync),
) -> Result<Pairs<T>, String> {
    let n = a.nrows();
    let block = if opts.block > 0 {
        opts.block
    } else {
        nev.min(8)
    };
    // a warm start (P5b): the modes of the previous solve of a sweep are the start block, all of them, so the block holds at least `nev` columns
    let ticket = crate::warm::begin("shift_invert", n, nev);
    let warm_start: Option<Vec<T>> = ticket.as_ref().and_then(|t| t.start_columns::<T>());
    let block = if warm_start.is_some() {
        block.max(nev)
    } else {
        block
    };
    let kind = match sym {
        Symmetry::Hermitian => Kind::Hermitian,
        Symmetry::General => Kind::General,
    };
    let default_ncv = (2 * nev).max(nev + 15).max(nev + 3 * block);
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
        Ok(Err(EpsError::Cancelled)) => return Err(progress::CANCELLED.into()),
        Ok(Err(EpsError::Operator(m))) => {
            return Err(format!(
                "shift-and-invert eigensolver failed ({m}); adjust f_search or try solver='ams_jd'"
            ))
        }
        Ok(Err(e)) => return Err(format!("the eigensolver failed: {e}")),
        Err(payload) if payload.is::<CancelUnwind>() => return Err(progress::CANCELLED.into()),
        Err(payload) => resume_unwind(payload),
    };
    if let Some(t) = ticket {
        if res.reason == EpsReason::Converged {
            t.finish(
                (0..res.values.len()).map(|i| res.vectors.col(i)),
                res.iterations,
            );
        }
    }
    let s = effective_sigma.to_c64();
    let th_max = res.values.iter().map(|v| v.norm()).fold(0.0_f64, f64::max);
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
        values.push(lam);
        residuals.push(r2.sqrt() / (norm2(&ax) + lam.norm() * norm2(&bx) + 1e-30));
        errors.push(res.errors.get(i).copied().unwrap_or(0.0));
        vectors.push(x.to_vec());
    }
    Ok(Pairs {
        values,
        vectors,
        residuals,
        errors,
        converged: res.reason == EpsReason::Converged,
        dim: res.ncv,
        restarts: res.iterations,
        matvecs: res.matvecs,
    })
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
    if nev == 0 || nev >= n {
        return Err("number of eigenvalues must be between 1 and n-1".into());
    }
    let (ac, bc) = (a.to_complex(), b.to_complex());
    let (mut rax, mut rbx) = (vec![0.0; n], vec![0.0; n]);
    let mut ask = nev + 4;
    loop {
        let ask_now = ask.min(n - 1);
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
            let rot = big.conj() / big.norm();
            let mut x: Vec<f64> = p.vectors[i].iter().map(|z| (z * rot).re).collect();
            let xn = norm2(&x);
            x.iter_mut().for_each(|t| *t /= xn);
            let lam_re = lam.re;
            a.spmv(&x, &mut rax);
            b.spmv(&x, &mut rbx);
            let rr2: f64 = rax
                .iter()
                .zip(&rbx)
                .map(|(&ai, &bi)| (ai - lam_re * bi).powi(2))
                .sum();
            let real_res = rr2.sqrt() / (norm2(&rax) + lam_re.abs() * norm2(&rbx) + 1e-30);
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
        if ask_now >= n - 1 || ask > 8 * nev + 32 {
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
        par_solve_min_n: 0,
    }
}

/// Column-parallel solves for the complex stages: the old complex eigensolver spread the columns of a block over the pool for n > 5000. `NYX_PAR_SOLVE_MIN_N=<n>` changes
/// the size from which it happens, `0` turns it off (sequential solves), for benchmarking.
fn par_solve_min_n_complex() -> usize {
    use std::sync::OnceLock;
    static N: OnceLock<usize> = OnceLock::new();
    *N.get_or_init(|| {
        std::env::var("NYX_PAR_SOLVE_MIN_N")
            .ok()
            .and_then(|v| v.trim().parse::<usize>().ok())
            .unwrap_or(5000)
    })
}

fn definiteness(spd: bool) -> Definiteness {
    if spd {
        Definiteness::PositiveDefinite
    } else {
        Definiteness::General
    }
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

/// Real symmetric pencil `A x = lambda M x` with `M` positive definite, eigenvalues nearest `sigma`; a shift at or below zero is taken to
/// leave `A - sigma M` positive definite (Cholesky), otherwise LU is used. `project` removes a known null space from every operator result.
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
        definiteness(sigma <= 0.0),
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
    let opts = EigenOptions {
        par_solve_min_n: par_solve_min_n_complex(),
        ..opts_of(tol, 0)
    };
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
    let opts = EigenOptions {
        par_solve_min_n: par_solve_min_n_complex(),
        ..opts_of(tol, 0)
    };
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

/// Complex quadratic eigenproblem `(A0 + lambda A1 + lambda^2 A2) u = 0`, returning up to `nev` eigenpairs nearest `sigma`.
///
/// Linearises the shifted pencil `P(sigma + mu) u = (P(sigma) + mu P'(sigma) + mu^2 A2) u = 0` (`lambda = sigma + 1/theta`)
/// through the `2n x 2n` shift-and-invert companion operator `T [u; w] = [w; -P(sigma)^-1 (A2 u + P'(sigma) w)]`, factorising
/// only the `n x n` matrix `P(sigma) = A0 + sigma A1 + sigma^2 A2` once (`A2` may be singular; zero-`theta` roots at infinity
/// sit at the origin of `T` and are skipped).
pub fn eigs_quadratic_complex(
    a0: &CCsr,
    a1: &CCsr,
    a2: &CCsr,
    sigma: C64,
    nev: usize,
    tol: f64,
) -> Result<CEigPairs, String> {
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
    if nev == 0 || nev >= 2 * n {
        return Err("number of eigenvalues must be between 1 and 2n-1".into());
    }
    progress::check()?;
    let _stage = progress::stage(format!(
        "quadratic shift-and-invert Krylov-Schur eigensolver ({nev} modes, {n} unknowns)"
    ));
    let tol_eff = tol_override().unwrap_or(tol);
    let tol_inner = (tol_eff * 0.05).max(1e-14).min(tol_eff);
    let mut block = nev.min(8);
    let ticket = crate::warm::begin("qep_shift_invert", 2 * n, nev);
    let warm_start: Option<Vec<C64>> = ticket.as_ref().and_then(|t| t.start_columns::<C64>());
    if warm_start.is_some() {
        block = block.max(nev);
    }
    let eps = EpsOptions {
        which: Which::LargestMagnitude,
        tol: tol_inner,
        block_size: block,
        ncv: None,
        max_it: Some(SHIFT_INVERT_MAX_RESTARTS),
        nev,
        ..EpsOptions::general(nev)
    };

    let scale = sigma.norm().max(1.0);
    let cand_sigmas = [
        sigma,
        sigma + C64::new(1e-6 * scale, 1e-7 * scale),
        sigma + C64::new(-1e-6 * scale, 1e-7 * scale),
        sigma + C64::new(1e-4 * scale, 1e-5 * scale),
        sigma + C64::new(-1e-4 * scale, 1e-5 * scale),
    ];
    let mut solved: Option<(C64, crate::linalg::eps::EigenResult<C64>)> = None;
    let mut last_singular_err = String::new();
    for (attempt, &eff_sigma) in cand_sigmas.iter().enumerate() {
        let p_sigma = a0
            .add_scaled(a1, eff_sigma)
            .add_scaled(a2, eff_sigma * eff_sigma);
        let p_prime = a1.add_scaled(a2, C64::new(2.0, 0.0) * eff_sigma);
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
                Err(crate::linalg::direct::SolverError::Singular) => {
                    last_singular_err = "singular quadratic pencil at the search shift".to_string();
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
        let op = Guarded {
            inner: QepShiftInvert {
                fac: &fac,
                a2,
                p_prime: &p_prime,
                min_n: par_solve_min_n_complex(),
            },
            project: None,
            _t: std::marker::PhantomData,
        };
        let res = match catch_unwind(AssertUnwindSafe(|| {
            krylov_schur(&op, None, warm_start.as_deref(), &eps)
        })) {
            Ok(Ok(r)) => r,
            Ok(Err(EpsError::Cancelled)) => return Err(progress::CANCELLED.into()),
            Ok(Err(EpsError::Operator(m))) if m.to_ascii_lowercase().contains("singular") => {
                last_singular_err = m;
                continue;
            }
            Ok(Err(EpsError::Operator(m))) => {
                return Err(format!("the quadratic eigensolver operator failed: {m}"))
            }
            Ok(Err(e)) => return Err(format!("the quadratic eigensolver failed: {e}")),
            Err(payload) if payload.is::<CancelUnwind>() => return Err(progress::CANCELLED.into()),
            Err(payload) => resume_unwind(payload),
        };
        solved = Some((eff_sigma, res));
        break;
    }
    let (eff_sigma, res) = solved.ok_or_else(|| {
        format!(
            "the quadratic eigensolver could not factorize a non-singular shift near search frequency ({last_singular_err}); try adjusting f_search"
        )
    })?;
    if let Some(t) = ticket {
        if res.reason == EpsReason::Converged {
            t.finish(
                (0..res.values.len()).map(|i| res.vectors.col(i)),
                res.iterations,
            );
        }
    }

    let (mut r0, mut r1, mut r2) = (vec![C64::ZERO; n], vec![C64::ZERO; n], vec![C64::ZERO; n]);
    let mut pairs: Vec<(C64, Vec<C64>, f64)> = Vec::with_capacity(res.values.len());
    for (i, &theta) in res.values.iter().enumerate() {
        if theta.norm() < 1e-15 {
            continue;
        }
        let lam = eff_sigma + C64::ONE / theta;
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
        let den = norm2(&r0) + lam.norm() * norm2(&r1) + lam2.norm() * norm2(&r2) + 1e-300;
        pairs.push((lam, u, num / den));
    }
    pairs.sort_by(|a, b| (a.0 - sigma).norm().total_cmp(&(b.0 - sigma).norm()));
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
        dim: res.ncv,
        restarts: res.iterations,
        matvecs: res.matvecs,
        converged: res.reason == EpsReason::Converged,
    })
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
}

impl<T: FaerScalar> ParShiftInvert<'_, T> {
    fn solve_block(&self, y: &mut [T], nrhs: usize) -> Result<(), String> {
        let n = self.fac.dim();
        if self.min_n == 0 || nrhs <= 1 || n < self.min_n {
            return self
                .fac
                .solve_block_in_place(&mut y[..n * nrhs], nrhs)
                .map_err(|e| format!("ParShiftInvert solve failed: {e}"));
        }
        // Always solve 1 column per call when column-parallel mode is enabled so `NYX_THREADS=1`
        // and `NYX_THREADS=N` execute the exact same triangular-solve kernel (`ADR 11`).
        crate::par::try_for_chunks_mut(
            &mut y[..n * nrhs],
            n,
            crate::par::threads() > 1,
            |_, chunk| {
                self.fac
                    .solve_block_in_place(chunk, 1)
                    .map_err(|e| format!("ParShiftInvert solve failed: {e}"))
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
}

impl QepShiftInvert<'_> {
    fn solve_block(&self, rhs: &mut [C64], nrhs: usize) -> Result<(), String> {
        let n = self.fac.dim();
        if self.min_n == 0 || nrhs <= 1 || n < self.min_n {
            return self
                .fac
                .solve_block_in_place(&mut rhs[..n * nrhs], nrhs)
                .map_err(|e| format!("QepShiftInvert solve failed: {e}"));
        }
        // Always solve 1 column per call when column-parallel mode is enabled so `NYX_THREADS=1`
        // and `NYX_THREADS=N` execute the exact same triangular-solve kernel (`ADR 11`).
        crate::par::try_for_chunks_mut(
            &mut rhs[..n * nrhs],
            n,
            crate::par::threads() > 1,
            |_, chunk| {
                self.fac
                    .solve_block_in_place(chunk, 1)
                    .map_err(|e| format!("QepShiftInvert solve failed: {e}"))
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
