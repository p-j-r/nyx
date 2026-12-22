use crate::linalg::csr::Csr;
use crate::linalg::direct::{
    Definiteness, FactorBackend, FactorDiagnostics, FactorStats, ShiftedFactorization,
    ShiftedSolver, SingularRecovery, SolverError, Used,
};
use crate::linalg::faer_glue::FaerScalar;
use crate::linalg::mixed::{LowPrecision, MixedPrecisionLu};
use crate::linalg::scalar::Scalar;
use crate::linalg::vecops::norm2;
use crate::progress;

/// Checked backward-residual and dynamic conditioning report produced by [`DirectSolver::solve_checked`]
/// and [`DirectSolver::solve_many_checked`].
#[derive(Debug, Clone, Copy)]
pub struct DirectSolveCheck {
    /// Maximum relative backward residual `||A x - b||_2 / (||A||_F ||x||_2 + ||b||_2)` across RHS.
    pub algebraic_residual: f64,
    /// Dynamic 2-step Hager-Higham 1-norm `rcond` estimate (computed only when pivot/diagonal growth is
    /// anomalous or `algebraic_residual > 1e-8`, and always `None` for shift-and-invert pencils).
    pub rcond_estimate: Option<f64>,
    pub stats: FactorStats,
    pub diagnostics: FactorDiagnostics,
    pub cholesky_fallbacks: usize,
    pub pivot_growth: f64,
    pub solver_kind: &'static str,
}

/// Computes `||A x - b||_2 / (a_fro * ||x||_2 + ||b||_2)` using a single `SpMV` into scratch `ax`.
pub fn backward_residual_with_fro<T: Scalar>(
    a: &Csr<T>,
    a_fro: f64,
    b: &[T],
    x: &[T],
    ax: &mut [T],
) -> f64 {
    if !x.iter().all(|v| v.is_finite()) || !b.iter().all(|v| v.is_finite()) {
        return f64::INFINITY;
    }
    a.spmv(x, ax);
    let mut r2 = 0.0_f64;
    for (&axi, &bi) in ax.iter().zip(b) {
        let d = axi - bi;
        if !d.is_finite() {
            return f64::INFINITY;
        }
        let m = d.modulus();
        r2 += m * m;
    }
    let r_norm = r2.sqrt();
    if r_norm == 0.0 {
        return 0.0;
    }
    let x_norm = norm2(x);
    let b_norm = norm2(b);
    let denom = a_fro * x_norm + b_norm;
    if denom <= 0.0 || !denom.is_finite() {
        f64::INFINITY
    } else {
        r_norm / denom
    }
}

/// Computes the relative backward residual `||A x - b||_2 / (||A||_F ||x||_2 + ||b||_2)`.
pub fn backward_residual<T: Scalar>(a: &Csr<T>, b: &[T], x: &[T]) -> f64 {
    let a_fro = a
        .values()
        .iter()
        .map(|v| {
            let m = v.modulus();
            m * m
        })
        .sum::<f64>()
        .sqrt();
    let mut ax = vec![T::ZERO; a.nrows()];
    backward_residual_with_fro(a, a_fro, b, x, &mut ax)
}

/// Computes the worst (maximum) relative backward residual `||A x - b||_2 / (||A||_F ||x||_2 + ||b||_2)` across RHS.
pub fn backward_residual_many<T: Scalar>(a: &Csr<T>, bs: &[Vec<T>], xs: &[Vec<T>]) -> f64 {
    if bs.is_empty() {
        return 0.0;
    }
    let a_fro = a
        .values()
        .iter()
        .map(|v| {
            let m = v.modulus();
            m * m
        })
        .sum::<f64>()
        .sqrt();
    let mut ax = vec![T::ZERO; a.nrows()];
    let mut worst = 0.0_f64;
    for (b, x) in bs.iter().zip(xs) {
        worst = worst.max(backward_residual_with_fro(a, a_fro, b, x, &mut ax));
    }
    worst
}

fn direct_solver_kind(stats: &FactorStats, diag: &FactorDiagnostics) -> &'static str {
    if diag.krylov_fallback {
        "krylov_fallback"
    } else {
        match stats.backend {
            FactorBackend::CholeskyAmd | FactorBackend::CholeskyNd => "direct_chol",
            FactorBackend::LbltAmd | FactorBackend::LbltNd => "direct_lbl",
            FactorBackend::LuColamd
            | FactorBackend::LuAmd
            | FactorBackend::LuNd
            | FactorBackend::BlrNd => "direct_lu",
            FactorBackend::None => match stats.used {
                Used::Cholesky => "direct_chol",
                Used::Lu => "direct_lu",
                Used::None => "direct_lu",
            },
        }
    }
}

/// Fill-reducing ordering of the Cholesky, LBL^H, and custom-ordered LU paths.
/// `NYX_ORDERING=amd|auto|nd` overrides the choice.
pub(super) fn fill_ordering(_n: usize) -> crate::linalg::ordering::FillOrdering {
    use crate::linalg::ordering::FillOrdering;
    match std::env::var("NYX_ORDERING").ok().as_deref() {
        Some("amd") => FillOrdering::Amd,
        Some("auto") => FillOrdering::Auto,
        Some("nd") => FillOrdering::NestedDissection,
        _ => FillOrdering::Auto,
    }
}

trait MixedBackendOps<T: FaerScalar>: ShiftedSolver<T> + Send + Sync {
    fn replace_a(&mut self, a: &Csr<T>) -> Result<(), String>;
    fn used_fallback(&self) -> bool;
}

impl<T: LowPrecision> MixedBackendOps<T> for MixedPrecisionLu<T> {
    fn replace_a(&mut self, a: &Csr<T>) -> Result<(), String> {
        self.replace_matrices(a, None)
            .map_err(|e| format!("mixed matrix update failed: {e}"))?;
        crate::par::on_factor_pool(|| self.set_shift(T::ZERO)).map_err(|e| {
            crate::linalg::direct::format_factor_error(
                "mixed factorisation failed",
                e,
                a.nrows(),
                a.nnz(),
                None,
            )
        })?;
        Ok(())
    }

    fn used_fallback(&self) -> bool {
        !self.low_factor_active()
    }
}

enum DirectBackend<T: FaerScalar> {
    Exact(Box<ShiftedFactorization<T>>),
    Mixed {
        solver: Box<dyn MixedBackendOps<T>>,
        shift_invert: bool,
    },
}

/// A sparse matrix factorised once, then solved for any number of right-hand sides: Cholesky when the matrix is symmetric (Hermitian)
/// positive definite and `spd` says so, sparse LU otherwise (and as the fallback when Cholesky finds the matrix not positive definite).
/// The factorisation runs on the factorisation pool and cannot be interrupted (the stage line says so).
pub struct DirectSolver<T: FaerScalar> {
    backend: DirectBackend<T>,
    n: usize,
}

impl<T: FaerScalar> DirectSolver<T> {
    pub fn new(a: &Csr<T>, spd: bool) -> Result<Self, String> {
        let n = a.nrows();
        if n == 0 || a.ncols() != n {
            return Err("the matrix to factorise must be square and not empty".into());
        }
        progress::check()?;
        let kind = if T::IS_COMPLEX { "complex " } else { "" };
        let _stage = progress::stage(format!(
            "factorising a sparse {kind}{} matrix ({n} unknowns, {} non-zeros); this cannot be interrupted",
            if spd { "symmetric" } else { "general" },
            a.nnz()
        ));
        let mut fac = ShiftedFactorization::new(
            a,
            None,
            if spd {
                Definiteness::PositiveDefinite
            } else {
                Definiteness::General
            },
        )
        .map_err(|e| {
            crate::linalg::direct::format_factor_error(
                "sparse factorisation failed",
                e,
                n,
                a.nnz(),
                None,
            )
        })?;
        fac.ordering = fill_ordering(n);
        let shift_res = crate::par::on_factor_pool(|| fac.set_shift(T::ZERO));
        if let Err(e) = shift_res {
            return Err(crate::linalg::direct::format_factor_error(
                "sparse factorisation failed",
                e,
                n,
                a.nnz(),
                fac.last_oom_detail(),
            ));
        }
        Ok(DirectSolver {
            backend: DirectBackend::Exact(Box::new(fac)),
            n,
        })
    }

    /// Factorises a non-symmetric sparse matrix directly with general COLAMD `LU` (`FR-34`),
    /// bypassing symmetric/Hermitian `LBL^T` probes.
    pub fn new_general_lu(a: &Csr<T>) -> Result<Self, String> {
        let n = a.nrows();
        if n == 0 || a.ncols() != n {
            return Err("the matrix to factorise must be square and not empty".into());
        }
        progress::check()?;
        let kind = if T::IS_COMPLEX { "complex " } else { "" };
        let _stage = progress::stage(format!(
            "factorising a sparse {kind}non-symmetric matrix ({n} unknowns, {} non-zeros) with general LU; this cannot be interrupted",
            a.nnz()
        ));
        let mut fac = ShiftedFactorization::new(a, None, Definiteness::General).map_err(|e| {
            crate::linalg::direct::format_factor_error(
                "sparse factorisation failed",
                e,
                n,
                a.nnz(),
                None,
            )
        })?;
        fac.ordering = fill_ordering(n);
        fac.force_general_lu = true;
        if let Err(e) = crate::par::on_factor_pool(|| fac.set_shift(T::ZERO)) {
            return Err(crate::linalg::direct::format_factor_error(
                "sparse factorisation failed",
                e,
                n,
                a.nnz(),
                fac.last_oom_detail(),
            ));
        }
        Ok(DirectSolver {
            backend: DirectBackend::Exact(Box::new(fac)),
            n,
        })
    }

    /// Factorises a sparse matrix using single-precision `LU` with double-precision Carson–Higham GMRES-IR refinement,
    /// automatically falling back to double-precision `ShiftedFactorization` when single precision stagnates.
    pub fn new_mixed(a: &Csr<T>) -> Result<Self, String>
    where
        T: LowPrecision,
    {
        let n = a.nrows();
        if n == 0 || a.ncols() != n {
            return Err("the matrix to factorise must be square and not empty".into());
        }
        progress::check()?;
        let kind = if T::IS_COMPLEX { "complex " } else { "" };
        let _stage = progress::stage(format!(
            "factorising a sparse {kind}matrix ({n} unknowns, {} non-zeros) with mixed-precision LU + GMRES-IR; this cannot be interrupted",
            a.nnz()
        ));
        let mut fac = MixedPrecisionLu::new(a, None).map_err(|e| {
            crate::linalg::direct::format_factor_error(
                "mixed-precision sparse factorisation failed",
                e,
                n,
                a.nnz(),
                None,
            )
        })?;
        crate::par::on_factor_pool(|| fac.set_shift(T::ZERO)).map_err(|e| {
            crate::linalg::direct::format_factor_error(
                "mixed-precision factorisation failed",
                e,
                n,
                a.nnz(),
                None,
            )
        })?;
        Ok(DirectSolver {
            backend: DirectBackend::Mixed {
                solver: Box::new(fac),
                shift_invert: false,
            },
            n,
        })
    }

    /// Driven-solver constructor returning typed [`SolverError`] (preserving [`SolverError::OutOfMemory`]).
    /// When `allow_krylov_oom` is `false` (e.g. `solver == "auto"`), `OutOfMemory` aborts rather than
    /// falling back to unpreconditioned Krylov inside `ShiftedFactorization` so callers can switch to BLR.
    pub(crate) fn try_new_for_driven(
        a: &Csr<T>,
        force_general_lu: bool,
        allow_krylov_oom: bool,
        max_factor_bytes: Option<usize>,
    ) -> Result<Self, SolverError> {
        let n = a.nrows();
        if n == 0 || a.ncols() != n {
            return Err(SolverError::InvalidArgument(
                "the matrix to factorise must be square and not empty",
            ));
        }
        progress::check().map_err(|_| SolverError::Cancelled)?;
        let kind = if T::IS_COMPLEX { "complex " } else { "" };
        let _stage = progress::stage(format!(
            "factorising a sparse {kind}{} matrix ({n} unknowns, {} non-zeros); this cannot be interrupted",
            if force_general_lu {
                "non-symmetric"
            } else {
                "general"
            },
            a.nnz()
        ));
        let mut fac = ShiftedFactorization::new(a, None, Definiteness::General)?;
        fac.ordering = fill_ordering(n);
        fac.force_general_lu = force_general_lu;
        fac.max_factor_bytes = max_factor_bytes;
        if !allow_krylov_oom {
            fac.recovery = SingularRecovery::PerturbShift;
        }
        crate::par::on_factor_pool(|| fac.set_shift(T::ZERO))?;
        Ok(DirectSolver {
            backend: DirectBackend::Exact(Box::new(fac)),
            n,
        })
    }

    pub fn n(&self) -> usize {
        self.n
    }

    /// Marks whether this factorization represents a shift-and-invert spectral pencil `(A - sigma B)`,
    /// skipping dynamic `rcond` estimation (where proximity to an eigenvalue makes near-singularity intentional).
    pub fn set_shift_invert_pencil(&mut self, is_pencil: bool) {
        match &mut self.backend {
            DirectBackend::Exact(fac) => fac.set_shift_invert_pencil(is_pencil),
            DirectBackend::Mixed { shift_invert, .. } => *shift_invert = is_pencil,
        }
    }

    /// Replaces the numeric values of `a` while reusing the cached symbolic analysis
    /// (requiring an identical sparsity pattern), and re-runs numeric factorisation on the factorisation pool.
    pub fn update_matrix(&mut self, a: &Csr<T>) -> Result<(), String> {
        self.try_update_matrix_typed(a)
            .map_err(|e| format!("sparse matrix update failed: {e}"))
    }

    pub(crate) fn set_max_factor_bytes(&mut self, limit: Option<usize>) {
        if let DirectBackend::Exact(fac) = &mut self.backend {
            fac.max_factor_bytes = limit;
        }
    }

    pub(crate) fn try_update_matrix_typed(&mut self, a: &Csr<T>) -> Result<(), SolverError> {
        if a.nrows() != self.n || a.ncols() != self.n {
            return Err(SolverError::InvalidArgument(
                "updated matrix dimension does not match the solver dimension",
            ));
        }
        progress::check().map_err(|_| SolverError::Cancelled)?;
        match &mut self.backend {
            DirectBackend::Exact(fac) => {
                fac.replace_matrices(a, None)?;
                crate::par::on_factor_pool(|| fac.set_shift(T::ZERO))
            }
            DirectBackend::Mixed { solver, .. } => solver
                .replace_a(a)
                .map_err(|_| SolverError::InvalidArgument("mixed matrix update failed")),
        }
    }

    /// Factorisation statistics (including `symbolic_count` and `numeric_count`).
    pub fn stats(&self) -> FactorStats {
        match &self.backend {
            DirectBackend::Exact(fac) => fac.stats(),
            DirectBackend::Mixed { solver, .. } => solver.stats(),
        }
    }

    /// Snapshot of pivot, inertia, growth ratio, and singular-recovery diagnostics.
    pub fn diagnostics(&self) -> FactorDiagnostics {
        match &self.backend {
            DirectBackend::Exact(fac) => fac.diagnostics(),
            DirectBackend::Mixed { .. } => FactorDiagnostics::default(),
        }
    }

    /// Estimates the 1-norm reciprocal condition number via 2-step Hager-Higham (returns `None` on
    /// shift-and-invert pencils, mixed-precision, or Krylov fallback).
    pub fn rcond_estimate(&self) -> Option<f64> {
        match &self.backend {
            DirectBackend::Exact(fac) => fac.estimate_rcond_1norm(),
            DirectBackend::Mixed { .. } => None,
        }
    }

    /// Fallibly solves `A x = b` without panicking on unfactored, cancelled, or singular fallback failures.
    pub fn try_solve(&self, b: &[T]) -> Result<Vec<T>, String> {
        if b.len() != self.n {
            return Err(format!(
                "rhs length {} does not match solver dimension {}",
                b.len(),
                self.n
            ));
        }
        let mut x = b.to_vec();
        let res = match &self.backend {
            DirectBackend::Exact(fac) => fac.solve_block_in_place(&mut x, 1),
            DirectBackend::Mixed { solver, .. } => solver.solve_block_in_place(&mut x, 1),
        };
        res.map_err(|e| match e {
            crate::linalg::direct::SolverError::Cancelled => progress::CANCELLED.to_string(),
            other => format!("sparse direct solve failed: {other}"),
        })?;
        Ok(x)
    }

    /// Fallibly solves `A x = b` and returns the backward-residual and dynamic conditioning report.
    pub fn try_solve_checked(
        &self,
        a: &Csr<T>,
        b: &[T],
    ) -> Result<(Vec<T>, DirectSolveCheck), String> {
        let x = self.try_solve(b)?;
        let eps_alg = backward_residual(a, b, &x);
        let check = self.build_check(eps_alg);
        Ok((x, check))
    }

    /// Fallibly solves for several right-hand sides on the shared pool.
    pub fn try_solve_many(&self, bs: &[Vec<T>]) -> Result<Vec<Vec<T>>, String> {
        progress::check()?;
        if bs.len() <= 1 || self.n <= 5_000 || crate::par::threads() <= 1 {
            return bs.iter().map(|b| self.try_solve(b)).collect();
        }
        crate::par::map_chunks(bs, 1, |cols| {
            cols.iter()
                .map(|b| self.try_solve(b))
                .collect::<Result<Vec<Vec<T>>, String>>()
        })
        .into_iter()
        .collect::<Result<Vec<Vec<Vec<T>>>, String>>()
        .map(|chunks| chunks.into_iter().flatten().collect())
    }

    /// Fallibly solves for several right-hand sides and checks the worst backward residual across RHS.
    pub fn try_solve_many_checked(
        &self,
        a: &Csr<T>,
        bs: &[Vec<T>],
    ) -> Result<(Vec<Vec<T>>, DirectSolveCheck), String> {
        let xs = self.try_solve_many(bs)?;
        let eps_alg = backward_residual_many(a, bs, &xs);
        let check = self.build_check(eps_alg);
        Ok((xs, check))
    }

    /// Solves `A x = b` without computing a backward-residual check.
    /// Production physics callers should prefer [`DirectSolver::try_solve_checked`].
    pub fn solve(&self, b: &[T]) -> Vec<T> {
        self.try_solve(b)
            .unwrap_or_else(|e| panic!("DirectSolver::solve failed: {e}"))
    }

    /// Solves `A x = b` and checks the backward residual `||A x - b||_2 / (||A||_F ||x||_2 + ||b||_2)`.
    /// Triggers the 2-step Hager-Higham 1-norm `rcond` estimate dynamically only when pivot/diagonal
    /// growth is anomalous or `eps_alg > 1e-8` (skipped on shift-and-invert pencils).
    pub fn solve_checked(&self, a: &Csr<T>, b: &[T]) -> (Vec<T>, DirectSolveCheck) {
        self.try_solve_checked(a, b)
            .unwrap_or_else(|e| panic!("DirectSolver::solve_checked failed: {e}"))
    }

    /// Several right-hand sides; the independent triangular solves are spread over the threads of the shared pool.
    /// Production physics callers should prefer [`DirectSolver::try_solve_many_checked`].
    pub fn solve_many(&self, bs: &[Vec<T>]) -> Vec<Vec<T>> {
        self.try_solve_many(bs)
            .unwrap_or_else(|e| panic!("DirectSolver::solve_many failed: {e}"))
    }

    /// Solves for several right-hand sides and checks the worst backward residual across RHS, triggering
    /// dynamic 2-step Hager-Higham `rcond` estimation only on anomalous pivot growth or `eps_alg > 1e-8`.
    pub fn solve_many_checked(&self, a: &Csr<T>, bs: &[Vec<T>]) -> (Vec<Vec<T>>, DirectSolveCheck) {
        self.try_solve_many_checked(a, bs)
            .unwrap_or_else(|e| panic!("DirectSolver::solve_many_checked failed: {e}"))
    }

    fn build_check(&self, eps_alg: f64) -> DirectSolveCheck {
        let stats = self.stats();
        let diagnostics = self.diagnostics();
        let (is_shift_invert, mixed_kind) = match &self.backend {
            DirectBackend::Exact(fac) => (fac.is_shift_invert_pencil(), None),
            DirectBackend::Mixed {
                solver,
                shift_invert,
            } => (
                *shift_invert,
                Some(if solver.used_fallback() {
                    "mixed_lu_fallback"
                } else {
                    "mixed_lu"
                }),
            ),
        };
        let trigger_rcond = !is_shift_invert
            && (diagnostics.is_anomalous_pivot_growth() || !eps_alg.is_finite() || eps_alg > 1e-8);
        let rcond_estimate = if trigger_rcond {
            self.rcond_estimate()
        } else {
            None
        };
        DirectSolveCheck {
            algebraic_residual: eps_alg,
            rcond_estimate,
            cholesky_fallbacks: stats.cholesky_fallbacks,
            pivot_growth: diagnostics.pivot_growth,
            solver_kind: mixed_kind.unwrap_or_else(|| direct_solver_kind(&stats, &diagnostics)),
            stats,
            diagnostics,
        }
    }
}
