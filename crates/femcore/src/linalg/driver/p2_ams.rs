use super::cancel::{cancel_point, catching_cancel};
use super::eigs::CEigPairs;
pub use crate::linalg::ams::{AmsP2, AmsP2Options, AmsP2Topology};
use crate::linalg::csr::Csr;
use crate::linalg::direct::{FactorBackend, FactorStats, ShiftedSolver};
use crate::linalg::faer_glue::FaerScalar;
use crate::linalg::scalar::{Scalar, C64};
use crate::linalg::vecops::norm2;
use crate::progress;

/// Options for [`solve_curl_curl_p2_iterative`] (FGMRES/GMRES preconditioned by [`AmsP2`]).
#[derive(Clone, Debug)]
pub struct IterativeCurlCurlOptions {
    /// Target relative residual `‖A x − b‖₂ / ‖b‖₂`.
    pub rtol: f64,
    /// Absolute residual stopping tolerance.
    pub atol: f64,
    /// Maximum Krylov iterations.
    pub max_it: usize,
    /// Restart dimension `m` of FGMRES/GMRES(m).
    pub restart: usize,
    /// Use Flexible GMRES (`true`, default) instead of standard right-preconditioned GMRES.
    pub flexible: bool,
    /// Options of the $P_2$ Hiptmair–Xu auxiliary-space preconditioner.
    pub ams: AmsP2Options,
}

impl Default for IterativeCurlCurlOptions {
    fn default() -> Self {
        Self {
            rtol: 1e-9,
            atol: 1e-14,
            max_it: 400,
            restart: 40,
            flexible: true,
            ams: AmsP2Options::default(),
        }
    }
}

/// Output of [`solve_curl_curl_p2_iterative`].
#[derive(Clone, Debug)]
pub struct IterativeSolveReport<T: Scalar> {
    pub x: Vec<T>,
    pub iterations: usize,
    /// Independently recomputed true relative residual `‖A x − b‖₂ / ‖b‖₂`.
    pub relative_residual: f64,
    pub converged: bool,
    /// Total sparse non-zeros stored by the `AmsP2` preconditioner hierarchy.
    pub preconditioner_nnz: usize,
}

struct CancelPc<'a, T: Scalar, P: crate::linalg::linop::Preconditioner<T>>(
    &'a P,
    std::marker::PhantomData<T>,
);

impl<T: Scalar, P: crate::linalg::linop::Preconditioner<T>> crate::linalg::linop::Preconditioner<T>
    for CancelPc<'_, T, P>
{
    fn apply(&self, r: &[T], z: &mut [T]) {
        cancel_point();
        self.0.apply(r, z);
    }
}

/// Solves a 3D $P_2$ Nédélec curl-curl linear system `A x = b` (driven frequency-domain or
/// shifted Helmholtz/Maxwell) iteratively with FGMRES/GMRES preconditioned by [`AmsP2`].
///
/// When `A = K − σ M` is indefinite, pass a positive-definite or complex-shifted auxiliary
/// matrix as `pc_matrix` (e.g. `Some(&(K + |σ| M))` or `Some(&(K − (σ + iγ) M))`); when `A` is
/// already SPD or complex-damped, pass `pc_matrix = None` to build `AmsP2` directly on `A`.
pub fn solve_curl_curl_p2_iterative<T: FaerScalar>(
    a: &Csr<T>,
    pc_matrix: Option<&Csr<T>>,
    topo: &AmsP2Topology,
    rhs: &[T],
    opts: &IterativeCurlCurlOptions,
) -> Result<IterativeSolveReport<T>, String> {
    use crate::linalg::ksp::{Gmres, GmresOptions, Orthogonalization, PcSide, Tolerances};
    let n = a.nrows();
    if n == 0 || a.ncols() != n || rhs.len() != n {
        return Err(
            "solve_curl_curl_p2_iterative: matrix must be square and match rhs length".into(),
        );
    }
    progress::check()?;
    let _stage = progress::stage(format!("iterative P2 curl-curl FGMRES+AMS ({n} unknowns)"));
    let pc_mat = pc_matrix.unwrap_or(a);
    let ams =
        AmsP2::new(pc_mat, topo, &opts.ams).map_err(|e| format!("AmsP2 setup failed: {e}"))?;
    let preconditioner_nnz = ams.nnz_storage();
    let gmres_opts = GmresOptions {
        tol: Tolerances {
            rtol: opts.rtol,
            atol: opts.atol,
            max_it: opts.max_it,
            ..Default::default()
        },
        restart: opts.restart.max(2),
        side: PcSide::Right,
        orthog: Orthogonalization::ClassicalGramSchmidtIfNeeded,
        flexible: opts.flexible,
        ..Default::default()
    };
    let mut solver = Gmres::<T>::new(gmres_opts);
    let mut x = vec![T::ZERO; n];
    let pc = CancelPc(&ams, std::marker::PhantomData);
    let info = catching_cancel(|| solver.solve(a, &pc, rhs, &mut x))?;
    let mut ax = vec![T::ZERO; n];
    a.spmv(&x, &mut ax);
    let b_norm = norm2(rhs).max(1e-300);
    let r_norm = ax
        .iter()
        .zip(rhs)
        .map(|(p, q)| (*p - *q).modulus_sq())
        .sum::<f64>()
        .sqrt();
    let relative_residual = r_norm / b_norm;
    Ok(IterativeSolveReport {
        x,
        iterations: info.iterations,
        relative_residual,
        converged: info.reason.is_converged()
            && relative_residual <= (opts.rtol * 10.0).max(opts.atol),
        preconditioner_nnz,
    })
}

/// Finds `nev` interior eigenpairs of a 3D $P_2$ Nédélec curl-curl pencil `K x = λ M x` near
/// `target` via Jacobi–Davidson preconditioned by [`AmsP2`] on `K + |target| M` (no sparse LU).
pub fn eigs_curl_curl_p2_jd(
    k: &Csr<C64>,
    m: &Csr<C64>,
    topo: &AmsP2Topology,
    target: C64,
    nev: usize,
    tol: f64,
    max_it: usize,
) -> Result<CEigPairs, String> {
    use crate::linalg::jd::{jacobi_davidson, JdOptions};
    let n = k.nrows();
    if n == 0 || k.ncols() != n || m.nrows() != n || m.ncols() != n {
        return Err("eigs_curl_curl_p2_jd: K and M must be square of identical dimension".into());
    }
    if nev == 0 || nev >= n {
        return Err("eigs_curl_curl_p2_jd: nev must be between 1 and n-1".into());
    }
    progress::check()?;
    let _stage = progress::stage(format!(
        "P2 curl-curl Jacobi–Davidson + AMS ({nev} modes, {n} unknowns)"
    ));
    let beta = target.norm().max(1.0);
    let spd = Csr::axpby(C64::ONE, k, C64::new(beta, 0.0), m);
    let ams = AmsP2::new(&spd, topo, &AmsP2Options::default())
        .map_err(|e| format!("AmsP2 setup failed: {e}"))?;
    let mut opts = JdOptions::new(nev, target, true);
    opts.tol = tol;
    opts.max_it = max_it;
    opts.harmonic = false;
    opts.inner_its = 25;
    opts.m_min = (nev + 6).max(8);
    opts.m_max = (opts.m_min + 16).min(n.saturating_sub(2));
    let pc = CancelPc(&ams, std::marker::PhantomData);
    let res = catching_cancel(|| jacobi_davidson(k, Some(m), &pc, None, &opts))?
        .map_err(|e| format!("Jacobi–Davidson failed: {e}"))?;
    let vectors = (0..res.values.len())
        .map(|j| res.vectors.col(j).to_vec())
        .collect();
    Ok(CEigPairs {
        values: res.values,
        vectors,
        residuals: res.residuals,
        dim: opts.m_max,
        restarts: res.iterations,
        matvecs: res.matvecs,
        converged: res.converged,
    })
}

/// Matrix-free / low-memory [`ShiftedSolver`] for 3D $P_2$ Nédélec shifted curl-curl systems
/// `(K − σ M)⁻¹` solved iteratively via [`AmsP2`] + FGMRES (usable inside `ShiftInvertOperator`
/// and `krylov_schur` without allocating sparse LU factors).
pub struct IterativeShiftInvertP2<T: FaerScalar> {
    k: Csr<T>,
    m: Csr<T>,
    topo: AmsP2Topology,
    opts: IterativeCurlCurlOptions,
    shifted: Option<Csr<T>>,
    ams: Option<AmsP2<T>>,
    stats: FactorStats,
    solves: std::sync::atomic::AtomicUsize,
}

impl<T: FaerScalar> IterativeShiftInvertP2<T> {
    pub fn new(
        k: &Csr<T>,
        m: &Csr<T>,
        topo: AmsP2Topology,
        opts: IterativeCurlCurlOptions,
    ) -> Self {
        Self {
            k: k.clone(),
            m: m.clone(),
            topo,
            opts,
            shifted: None,
            ams: None,
            stats: FactorStats {
                analyse_secs: 0.0,
                symbolic_count: 0,
                numeric_secs_total: 0.0,
                numeric_secs_last: 0.0,
                numeric_count: 0,
                assemble_secs_last: 0.0,
                used: crate::linalg::direct::Used::None,
                backend: FactorBackend::None,
                cholesky_fallbacks: 0,
                solves: 0,
                factor_nnz: 0,
                solve_secs_total: 0.0,
            },
            solves: std::sync::atomic::AtomicUsize::new(0),
        }
    }
}

impl<T: FaerScalar> ShiftedSolver<T> for IterativeShiftInvertP2<T> {
    fn dim(&self) -> usize {
        self.k.nrows()
    }

    fn set_shift(&mut self, sigma: T) -> Result<(), crate::linalg::direct::SolverError> {
        let t0 = std::time::Instant::now();
        let shifted = Csr::axpby(T::ONE, &self.k, -sigma, &self.m);
        let beta = T::from_f64(sigma.modulus().max(1.0));
        let pc_mat = Csr::axpby(T::ONE, &self.k, beta, &self.m);
        let ams = AmsP2::new(&pc_mat, &self.topo, &self.opts.ams)?;
        let secs = t0.elapsed().as_secs_f64();
        self.stats.factor_nnz = ams.nnz_storage();
        self.stats.numeric_secs_last = secs;
        self.stats.numeric_secs_total += secs;
        self.stats.numeric_count += 1;
        self.shifted = Some(shifted);
        self.ams = Some(ams);
        Ok(())
    }

    fn solve_block_in_place(
        &self,
        rhs: &mut [T],
        nrhs: usize,
    ) -> Result<(), crate::linalg::direct::SolverError> {
        use crate::linalg::direct::SolverError;
        use crate::linalg::ksp::{Gmres, GmresOptions, Orthogonalization, PcSide, Tolerances};
        use std::sync::atomic::Ordering;
        let a = self.shifted.as_ref().ok_or(SolverError::NotFactored)?;
        let ams = self.ams.as_ref().ok_or(SolverError::NotFactored)?;
        let n = self.dim();
        let expected = n.checked_mul(nrhs).ok_or(SolverError::InvalidArgument(
            "rhs block size overflows usize",
        ))?;
        if rhs.len() < expected {
            return Err(SolverError::InvalidArgument(
                "rhs slice shorter than dim * nrhs",
            ));
        }
        let mut gmres = Gmres::<T>::new(GmresOptions {
            tol: Tolerances {
                rtol: self.opts.rtol,
                atol: self.opts.atol,
                max_it: self.opts.max_it,
                ..Default::default()
            },
            restart: self.opts.restart.max(2),
            side: PcSide::Right,
            orthog: Orthogonalization::ClassicalGramSchmidtIfNeeded,
            flexible: self.opts.flexible,
            ..Default::default()
        });
        let mut x = vec![T::ZERO; n];
        for c in 0..nrhs {
            let col = &mut rhs[c * n..(c + 1) * n];
            let b = col.to_vec();
            let info = gmres.solve(a, ams, &b, &mut x);
            if !info.reason.is_converged() || !x.iter().all(|v| v.is_finite()) {
                return Err(SolverError::Singular);
            }
            col.copy_from_slice(&x);
        }
        self.solves.fetch_add(nrhs, Ordering::Relaxed);
        Ok(())
    }

    fn stats(&self) -> FactorStats {
        FactorStats {
            solves: self.solves.load(std::sync::atomic::Ordering::Relaxed),
            ..self.stats
        }
    }
}
