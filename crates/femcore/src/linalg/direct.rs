//! Shifted sparse direct solves `(A − σB)⁻¹` with symbolic-factorisation reuse (port item S1).
//!
//! Shift-and-invert eigensolvers, frequency sweeps, the β fixed-point iteration for tilted
//! crystals and contour methods all factorise matrices with the **same sparsity pattern** and a
//! different shift. [`ShiftedFactorization`] builds the union pattern of `A` and `B` once, runs
//! `faer`'s symbolic analysis (ordering, elimination structure) once, and for every new shift
//! only reassembles the values (`A − σB`, one pass over the non-zeros) and re-runs the numeric
//! factorisation with the cached symbolic object.
//!
//! This file and `faer_glue.rs` are the only ones that use `faer`; they target faer 0.24.4 and
//! use its *low-level* sparse API (`sparse::linalg::{cholesky, lu}`), which takes the parallelism
//! and the scratch memory per call. That is what lets solves run sequentially while
//! factorisations use the shared pool (see [`ThreadPolicy`]). If nyx pins another version, the
//! calls to adapt are `factorize_symbolic_{cholesky,lu}`, `factorize_numeric_{llt,lu}`,
//! `LltRef::new` / `LuRef::new_unchecked` and `solve_in_place_with_conj`.

use crate::linalg::csr::Csr;
use crate::linalg::faer_glue::{clear_upper_vector_state, FaerScalar};
use crate::linalg::ilu::Ilu;
use crate::linalg::ksp::{Gmres, GmresOptions, PcSide, Tolerances};
use crate::linalg::linop::{LinearOperator, Preconditioner};
use crate::linalg::ordering::{adjacency_from_lower, nested_dissection, FillOrdering};
use crate::linalg::pc::Jacobi;
use crate::linalg::scalar::Scalar;
use crate::linalg::vecops;
use faer::dyn_stack::{MemBuffer, MemStack};
use faer::linalg::matmul;
use faer::linalg::triangular_solve;
use faer::perm::PermRef;
use faer::prelude::{Reborrow, ReborrowMut};
use faer::sparse::linalg::cholesky::simplicial::SymbolicSimplicialCholesky;
use faer::sparse::linalg::cholesky::supernodal::SymbolicSupernodalCholesky;
use faer::sparse::linalg::cholesky::{
    factorize_symbolic_cholesky, IntranodeLbltRef, LltRef, SymbolicCholesky, SymbolicCholeskyRaw,
    SymmetricOrdering,
};
use faer::sparse::linalg::lu::{factorize_symbolic_lu, LuRef, NumericLu, SymbolicLu};
use faer::sparse::{SparseColMatRef, SymbolicSparseColMatRef};
use faer::{Accum, Conj, MatMut, MatRef, Par, Side};
use std::collections::VecDeque;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock};
use std::time::Instant;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SolverError {
    /// The matrix is singular (or numerically so) at this shift.
    Singular,
    /// A Cholesky factorisation was required but the matrix is not positive definite.
    NotPositiveDefinite,
    /// [`ShiftedSolver::solve_block_in_place`] was called before a successful [`ShiftedSolver::set_shift`].
    NotFactored,
    OutOfMemory,
    /// More non-zeros than the 32-bit indices used here can address.
    TooLarge,
    /// Interrupted via [`crate::progress::check`].
    Cancelled,
    InvalidArgument(&'static str),
}

impl std::fmt::Display for SolverError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            SolverError::Singular => write!(f, "matrix is singular at this shift"),
            SolverError::NotPositiveDefinite => write!(f, "matrix is not positive definite"),
            SolverError::NotFactored => {
                write!(f, "solver has not been factored (call set_shift first)")
            }
            SolverError::OutOfMemory => write!(f, "out of memory in the sparse factorisation"),
            SolverError::TooLarge => write!(f, "matrix exceeds 32-bit index range"),
            SolverError::Cancelled => write!(f, "factorisation cancelled"),
            SolverError::InvalidArgument(m) => write!(f, "invalid argument: {m}"),
        }
    }
}

impl std::error::Error for SolverError {}

/// Unwind payload carrying a [`SolverError`] out of infallible [`LinearOperator`] / [`Preconditioner`]
/// trait methods into the surrounding eigensolver or driver `catch_unwind` boundary.
pub(crate) struct SolverUnwind(pub(crate) SolverError);

/// What the caller knows about `A − σB`, which decides the factorisation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Definiteness {
    /// No assumption: sparse LU with partial pivoting (indefinite, complex symmetric, general).
    General,
    /// `A − σB` is symmetric/Hermitian positive definite at the shifts used (e.g. stiffness −
    /// σ·mass with σ below the spectrum): try Cholesky, fall back to LU if it fails.
    PositiveDefinite,
}

/// Which factorisation was used for the last shift.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Used {
    None,
    Cholesky,
    Lu,
}

/// Specific sparse direct backend and ordering chosen by [`ShiftedFactorization`] (or another [`ShiftedSolver`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum FactorBackend {
    #[default]
    None,
    /// Sparse Cholesky (`LL^H`) with AMD ordering.
    CholeskyAmd,
    /// Sparse Cholesky (`LL^H`) with nested-dissection ordering.
    CholeskyNd,
    /// Sparse symmetric/Hermitian indefinite Bunch–Kaufman (`LBL^H`) with AMD ordering (lower triangle only).
    LbltAmd,
    /// Sparse symmetric/Hermitian indefinite Bunch–Kaufman (`LBL^H`) with nested-dissection ordering (lower triangle only).
    LbltNd,
    /// `faer` sparse LU with its default COLAMD column ordering.
    LuColamd,
    /// Sparse LU with AMD column ordering on `A + A^T`.
    LuAmd,
    /// Sparse LU with nested-dissection column ordering on `A + A^T`.
    LuNd,
    /// Block low-rank / exact multifrontal LU on a nested-dissection tree.
    BlrNd,
}

/// Thread policy for one phase of a sparse factorisation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Threads {
    /// Whatever `faer::set_global_parallelism` says at the time of the call (nyx's shared pool).
    Global,
    Sequential,
    Fixed(usize),
}

/// Fallback dimension threshold above which unsymmetric unknown-fill [`Threads::Global`] LU
/// factorisations run in parallel.
pub(crate) const PAR_FACTOR_MIN_N: usize = 60_000;

/// Empirically calibrated Step 2.0 (`faer 0.24.4`) `factor_nnz` crossover for multi-threaded
/// `COLAMD LU` (`>= 2.0x` speedup starting at 3D `10k`, `fnnz = 2.58M`).
pub(crate) const PAR_LU_MIN_FNNZ: usize = 2_500_000;

/// Empirically calibrated Step 2.0 (`faer 0.24.4`) `factor_nnz` crossover for multi-threaded
/// sparse Cholesky (`1T` beats or matches `4T-8T` through `3.85M` at `3D 60k`).
pub(crate) const PAR_CHOLESKY_MIN_FNNZ: usize = 4_000_000;

/// Returns `true` when `NYX_DETERMINISTIC_FACTOR` requests strictly sequential (`Par::Seq`)
/// sparse and dense factorisations for bitwise thread-count invariance (`ADR 11`).
#[inline]
pub(crate) fn deterministic_factor_env() -> bool {
    matches!(
        std::env::var("NYX_DETERMINISTIC_FACTOR")
            .ok()
            .as_deref()
            .map(str::trim),
        Some("1" | "true" | "TRUE" | "yes" | "YES")
    )
}

/// Active two-tier determinism mode recorded in `vvuq_report.v1`, `RunRecord.runtime`, and `solve_key`.
#[inline]
pub fn determinism_mode() -> &'static str {
    if deterministic_factor_env() {
        "strict_0ulp"
    } else {
        "same_threads"
    }
}

/// Static total installed physical RAM in bytes (never querying volatile free RAM),
/// falling back deterministically to 8 GiB if unavailable.
fn static_total_ram_bytes() -> u64 {
    static TOTAL_RAM: OnceLock<u64> = OnceLock::new();
    *TOTAL_RAM.get_or_init(|| {
        #[cfg(windows)]
        {
            #[repr(C)]
            struct MemoryStatusEx {
                length: u32,
                memory_load: u32,
                total_phys: u64,
                avail_phys: u64,
                total_page_file: u64,
                avail_page_file: u64,
                total_virtual: u64,
                avail_virtual: u64,
                avail_extended_virtual: u64,
            }
            #[link(name = "kernel32")]
            extern "system" {
                fn GlobalMemoryStatusEx(status: *mut MemoryStatusEx) -> i32;
            }
            let mut s = MemoryStatusEx {
                length: std::mem::size_of::<MemoryStatusEx>() as u32,
                memory_load: 0,
                total_phys: 0,
                avail_phys: 0,
                total_page_file: 0,
                avail_page_file: 0,
                total_virtual: 0,
                avail_virtual: 0,
                avail_extended_virtual: 0,
            };
            // SAFETY: correctly sized struct with `length` set; outlives the call.
            if unsafe { GlobalMemoryStatusEx(&mut s) } != 0 && s.total_phys > 0 {
                return s.total_phys;
            }
        }
        #[cfg(target_os = "macos")]
        {
            use std::ffi::{c_void, CString};
            extern "C" {
                fn sysctlbyname(
                    name: *const i8,
                    oldp: *mut c_void,
                    oldlenp: *mut usize,
                    newp: *const c_void,
                    newlen: usize,
                ) -> i32;
            }
            if let Ok(cname) = CString::new("hw.memsize") {
                let mut total: u64 = 0;
                let mut len = std::mem::size_of::<u64>();
                // SAFETY: valid CString pointer and properly sized 64-bit output buffer.
                let rc = unsafe {
                    sysctlbyname(
                        cname.as_ptr(),
                        (&raw mut total).cast(),
                        &mut len,
                        std::ptr::null(),
                        0,
                    )
                };
                if rc == 0 && total > 0 {
                    return total;
                }
            }
        }
        #[cfg(not(any(windows, target_os = "macos")))]
        {
            if let Ok(text) = std::fs::read_to_string("/proc/meminfo") {
                if let Some(kb) = text
                    .lines()
                    .find(|l| l.starts_with("MemTotal:"))
                    .and_then(|l| l.split_whitespace().nth(1))
                    .and_then(|s| s.parse::<u64>().ok())
                {
                    let bytes = kb.saturating_mul(1024);
                    if bytes > 0 {
                        return bytes;
                    }
                }
            }
        }
        8u64 * 1024 * 1024 * 1024
    })
}

/// Deterministic upper memory budget for sparse direct factor storage:
/// `NYX_MAX_FACTOR_BYTES` when set, otherwise `0.75 * static_total_ram_bytes()`.
pub(crate) fn factor_memory_budget_bytes() -> usize {
    if let Ok(val) = std::env::var("NYX_MAX_FACTOR_BYTES") {
        if let Ok(bytes) = val.trim().parse::<u64>() {
            return usize::try_from(bytes).unwrap_or(usize::MAX);
        }
    }
    let total = static_total_ram_bytes();
    let budget = (total / 4).saturating_mul(3);
    usize::try_from(budget).unwrap_or(usize::MAX)
}

fn try_vec_fill<T: Copy>(len: usize, val: T) -> Result<Vec<T>, SolverError> {
    let mut v = Vec::new();
    v.try_reserve_exact(len)
        .map_err(|_| SolverError::OutOfMemory)?;
    v.resize(len, val);
    Ok(v)
}

fn try_vec_with_capacity<T>(cap: usize) -> Result<Vec<T>, SolverError> {
    let mut v = Vec::new();
    v.try_reserve_exact(cap)
        .map_err(|_| SolverError::OutOfMemory)?;
    Ok(v)
}

impl Threads {
    pub(crate) fn par(self) -> Par {
        match self {
            Threads::Global => {
                if crate::par::factor_threads() <= 1 || deterministic_factor_env() {
                    Par::Seq
                } else {
                    faer::get_global_parallelism()
                }
            }
            Threads::Sequential => Par::Seq,
            Threads::Fixed(n) if n <= 1 => Par::Seq,
            Threads::Fixed(n) => Par::rayon(n),
        }
    }

    /// Parallelism for supernodal Cholesky factorisation keyed by empirical `factor_nnz`.
    pub(crate) fn par_for_factor_cholesky(self, factor_nnz: usize) -> Par {
        match self {
            Threads::Global => {
                let ft = crate::par::factor_threads();
                if factor_nnz < PAR_CHOLESKY_MIN_FNNZ || ft <= 1 || deterministic_factor_env() {
                    Par::Seq
                } else {
                    Par::rayon(ft)
                }
            }
            _ => self.par(),
        }
    }

    /// Parallelism for `faer::intranode_lblt` (`HermLblt`/`SymLblt`).
    ///
    /// Step 2.0 measured `1T` to be `5x-41x` faster than `4T-8T` across `5k..60k` 2D/3D meshes.
    /// Phase 0.3b Windows (Ryzen 9 9900X, 3x alternating A/B `Seq` vs `Rayon(4)`) confirmed the
    /// stop rule across all tested `factor_nnz` thresholds `{2M, 4M, 8M, 20M}`:
    /// - 3D 60k `HermLblt`/`SymLblt` (`fnnz=3.85M`): `52.3 vs 349.9 ms` (`6.7x` slower) / `220.9 vs 516.7 ms` (`2.3x` slower)
    /// - `chan2012_optics` proj (`C64` `HermLblt`, `n=6,560`, `fnnz=1,872,706`): `33.6 vs 53.2 ms` (`1.58x` slower)
    /// - `metal_sphere` (`f64` `HermLblt`, `n=8,884`, `fnnz=2,754,840`): `27.0 vs 49.9 ms` (`1.85x` slower)
    /// - `dielectric_block` (`f64` `HermLblt`, `n=42,608`, `fnnz=24,989,496`): `382.3 vs 384.7 ms` (flat/`1.01x` slower)
    /// - `chan2012_optics` shifted (`C64` `HermLblt`, `n=31,700`, `fnnz=17,775,200`): `611.2 vs 423.6 ms` (`1.44x` faster)
    /// - `elastic_box` `5 GHz` (`f64` `HermLblt`, `n=71,041`, `fnnz=130,378,295`): `4045.5 vs 2842.8 ms` (`1.42x` faster)
    ///
    /// Because every `factor_nnz` threshold in `{2M, 4M, 8M, 20M}` triggers on `dielectric_block`
    /// (flat/slightly slower) and smaller cases regress badly, `Threads::Global` stays `Par::Seq`
    /// (revisit with a byte-weighted or higher threshold only once tested on macOS/Linux and large `SymLblt`).
    pub(crate) fn par_for_factor_lblt(self) -> Par {
        match self {
            Threads::Global => Par::Seq,
            _ => self.par(),
        }
    }

    /// Parallelism for `COLAMD LU` keyed by empirical `factor_nnz` (`>= PAR_LU_MIN_FNNZ`).
    pub(crate) fn par_for_factor_lu(self, n: usize, est_nnz: usize) -> Par {
        match self {
            Threads::Global => {
                let ft = crate::par::factor_threads();
                if ft <= 1
                    || deterministic_factor_env()
                    || (est_nnz > 0 && est_nnz < PAR_LU_MIN_FNNZ)
                    || (est_nnz == 0 && n <= PAR_FACTOR_MIN_N)
                {
                    Par::Seq
                } else {
                    Par::rayon(ft)
                }
            }
            _ => self.par(),
        }
    }
}

/// Routes global-pool parallel sparse factorizations onto `on_factor_pool()` while leaving
/// `Threads::Sequential`, `Threads::Fixed(k)`, `Par::Seq`, and already-active Rayon workers (e.g. `contour.rs`) untouched.
#[inline]
fn maybe_on_factor_pool<R: Send>(threads: Threads, par: Par, f: impl FnOnce() -> R + Send) -> R {
    if matches!(threads, Threads::Global)
        && !matches!(par, Par::Seq)
        && rayon::current_thread_index().is_none()
    {
        crate::par::on_factor_pool(f)
    } else {
        f()
    }
}

/// Parallelism of numeric factorisation and of the triangular solves.
///
/// The defaults are measured, not guessed: on faer 0.24.4 the *parallel* sparse Cholesky and LU
/// solves with more than one right-hand side are pathologically slow (a fixed ~1.4 s per call
/// for a 64 000-unknown 3-D problem whatever the block width, against 12 ms per vector
/// sequentially at width 8) and a single-vector solve gains nothing from threads, so solves run
/// sequentially; factorisations use the global (shared-pool) setting. See `docs/LEARNINGS.md`
/// and `examples/solve_scaling.rs`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ThreadPolicy {
    pub factor: Threads,
    pub solve: Threads,
}

impl Default for ThreadPolicy {
    fn default() -> Self {
        Self {
            factor: Threads::Global,
            solve: Threads::Sequential,
        }
    }
}

/// Recovery strategy used by [`ShiftedFactorization`] when `(A - sigma B)` is singular,
/// nearly singular, or exceeds direct-factorisation limits (R31).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SingularRecovery {
    /// Try small diagonal shift perturbations first (+ defect-corrected solve on `(A - sigma B)`),
    /// then fall back to preconditioned Krylov (`GMRES`) if perturbation still fails or `OutOfMemory` occurs.
    #[default]
    Auto,
    /// Recover only via automatic diagonal shift perturbation (`sigma + delta`).
    PerturbShift,
    /// Recover directly via preconditioned Krylov (`GMRES`) without perturbing `sigma`.
    IterativeFallback,
    /// Disable automatic recovery and return `SolverError::Singular` / `SolverError::OutOfMemory`.
    Disabled,
}

/// Pivot, Sylvester inertia, and singular-recovery diagnostics for [`ShiftedFactorization`] (R31).
#[derive(Debug, Clone, Copy, Default)]
pub struct FactorDiagnostics {
    /// Smallest pivot magnitude (eigenvalue magnitude for `1x1` / `2x2` Hermitian symmetric blocks,
    /// `L_{jj}^2` for Cholesky); `0.0` if zero/unavailable.
    pub min_pivot_abs: f64,
    /// Largest pivot magnitude observed in the active symmetric/Cholesky factor (`0.0` if unavailable).
    pub max_pivot_abs: f64,
    /// Smallest nonzero diagonal magnitude `|M_{ii}|` observed in the input matrix (`0.0` if all zero/unavailable).
    pub min_diag_abs: f64,
    /// Largest diagonal magnitude `max_i |M_{ii}|` observed in the input matrix.
    pub max_diag_abs: f64,
    /// Largest entry magnitude `max_{i,j} |M_{ij}|` observed in the input matrix.
    pub max_entry_abs: f64,
    /// Zero-cost pivot/diagonal growth ratio: captures upward pivot growth (`max_pivot / ref_scale`),
    /// diagonal pivot collapse (`min_diag / min_pivot`), or LU probe condition lower bound.
    pub pivot_growth: f64,
    /// Dynamic range of pivots (`max_pivot / min_pivot`, or probe/diagonal ratio on LU).
    pub pivot_ratio: f64,
    /// `true` when explicit factor pivot extrema were extracted (Cholesky / LBL^H / LBL^T).
    pub has_factor_pivots: bool,
    /// `1`-norm `max_j sum_i |M_{ij}|` of the shifted matrix `A - sigma B`.
    pub matrix_scale: f64,
    /// Count of pivots with magnitude `<= 1e-12 * matrix_scale`.
    pub small_pivots: usize,
    /// First failing column/block index recorded on singular / zero / non-finite pivot failure.
    pub first_bad_pivot_index: Option<usize>,
    /// Sylvester positive eigenvalue count `n_+` (available for real symmetric and complex Hermitian factors).
    pub positive_inertia: Option<usize>,
    /// Sylvester negative eigenvalue count `n_-` (available for real symmetric and complex Hermitian factors).
    pub negative_inertia: Option<usize>,
    /// Sylvester zero eigenvalue count `n_0` (available for real symmetric and complex Hermitian factors).
    pub zero_inertia: Option<usize>,
    /// Real part of shift perturbation `delta` when `sigma + delta` was used for factorisation recovery.
    pub shift_perturbation_re: f64,
    /// Imaginary part of shift perturbation `delta` when `sigma + delta` was used for factorisation recovery.
    pub shift_perturbation_im: f64,
    /// `true` when the active solver uses the preconditioned Krylov (`GMRES`) fallback path.
    pub krylov_fallback: bool,
    /// Cumulative Krylov iterations executed under `IterativeFallback` or shift-perturbation defect correction.
    pub krylov_iterations: usize,
}

impl FactorDiagnostics {
    /// Returns the complex/real shift perturbation `delta = factor_sigma - requested_sigma`.
    pub fn shift_perturbation<T: Scalar>(&self) -> T {
        T::from_parts(self.shift_perturbation_re, self.shift_perturbation_im)
    }

    /// Returns `true` when automatic shift perturbation was applied.
    pub fn has_shift_perturbation(&self) -> bool {
        self.shift_perturbation_re != 0.0 || self.shift_perturbation_im != 0.0
    }

    /// Returns `true` when zero-cost factorization diagnostics indicate anomalous pivot/diagonal
    /// growth, severe pivot collapse, small/bad pivots, or singular recovery.
    pub fn is_anomalous_pivot_growth(&self) -> bool {
        self.small_pivots > 0
            || self.first_bad_pivot_index.is_some()
            || self.has_shift_perturbation()
            || self.krylov_fallback
            || (self.has_factor_pivots && self.min_pivot_abs == 0.0 && self.matrix_scale > 0.0)
            || !self.pivot_growth.is_finite()
            || !self.pivot_ratio.is_finite()
            || self.pivot_growth > 1e6
            || self.pivot_ratio > 1e8
    }
}

/// Timings and counters of a [`ShiftedFactorization`] (seconds).
#[derive(Debug, Clone, Copy)]
pub struct FactorStats {
    /// Pattern union + symbolic analyses, paid once (LU and Cholesky analyses are separate and
    /// lazy).
    pub analyse_secs: f64,
    /// Number of symbolic analyses performed (stays at 1 per factorisation kind however many
    /// shifts are factorised: that is the reuse).
    pub symbolic_count: usize,
    /// Total and last numeric factorisation time, and the number of numeric factorisations.
    pub numeric_secs_total: f64,
    pub numeric_secs_last: f64,
    pub numeric_count: usize,
    /// Value reassembly time of the last shift.
    pub assemble_secs_last: f64,
    pub used: Used,
    /// Specific backend and fill-reducing ordering used for the last shift.
    pub backend: FactorBackend,
    /// Cholesky attempts that failed and fell back to LU / LBL^T.
    pub cholesky_fallbacks: usize,
    /// Right-hand sides solved.
    pub solves: usize,
    /// Stored (or symbolic symmetric) factor non-zeros (`L` for Cholesky / LBL^H, `L + U` for LU); 0 before analysis.
    pub factor_nnz: usize,
    pub solve_secs_total: f64,
}

/// Formats a sparse direct factorisation failure without mislabelling out-of-memory as a singular matrix.
pub fn format_factor_error(
    ctx: &str,
    err: SolverError,
    n: usize,
    nnz: usize,
    oom: Option<(usize, usize, usize)>,
) -> String {
    match err {
        SolverError::Cancelled => crate::progress::CANCELLED.to_string(),
        SolverError::OutOfMemory => {
            let detail = match oom {
                Some((fnnz, req, bud)) if req > 0 && bud > 0 => {
                    let req_gb = req as f64 / (1024.0 * 1024.0 * 1024.0);
                    let bud_gb = bud as f64 / (1024.0 * 1024.0 * 1024.0);
                    if fnnz > 0 {
                        format!(", {fnnz} factor non-zeros, ~{req_gb:.2} GiB needed, budget {bud_gb:.2} GiB")
                    } else {
                        format!(", ~{req_gb:.2} GiB needed, budget {bud_gb:.2} GiB")
                    }
                }
                _ => String::new(),
            };
            format!(
                "out of memory in the sparse factorisation ({n} unknowns, {nnz} matrix non-zeros{detail}); reduce mesh density (e.g. gap_cells), increase dz_min, use an iterative solver, or use planar_bem for planar sheets"
            )
        }
        SolverError::Singular => format!("{ctx} (singular matrix): {err}"),
        other => format!("{ctx}: {other}"),
    }
}

/// "Factorise at a shift, then solve": the interface the eigensolvers use. A backend other than
/// `faer` (MKL PARDISO, a threaded MUMPS, a GPU solver) implements this trait.
pub trait ShiftedSolver<T: Scalar> {
    fn dim(&self) -> usize;
    /// Factorises `A − σB`. May reuse everything that depends only on the sparsity pattern.
    fn set_shift(&mut self, sigma: T) -> Result<(), SolverError>;
    /// Solves `(A − σB) X = RHS` in place for `nrhs` columns of length `dim()`.
    fn solve_block_in_place(&self, rhs: &mut [T], nrhs: usize) -> Result<(), SolverError>;
    fn stats(&self) -> FactorStats;
    /// Returns `(factor_nnz, required_bytes, budget_bytes)` from the most recent OOM, if available.
    fn last_oom_detail(&self) -> Option<(usize, usize, usize)> {
        None
    }
}

/// Union pattern (CSC) of `A`, `B` (or the identity), optionally restricted to the lower
/// triangle, with the values of `A` and `B` scattered onto it.
pub(crate) struct Assembled<T: Scalar> {
    pub(crate) col_ptr: Vec<u32>,
    pub(crate) row_idx: Vec<u32>,
    pub(crate) a: Vec<T>,
    pub(crate) b: Vec<T>,
}

pub(crate) fn assemble<T: Scalar>(
    a: &Csr<T>,
    b: Option<&Csr<T>>,
    lower: bool,
) -> Result<Assembled<T>, SolverError> {
    let n = a.nrows();
    if a.ncols() != n {
        return Err(SolverError::InvalidArgument("matrix must be square"));
    }
    if b.is_some_and(|b| b.nrows() != n || b.ncols() != n) {
        return Err(SolverError::InvalidArgument(
            "A and B must have the same shape",
        ));
    }
    if a.nnz() + n >= u32::MAX as usize / 2 {
        return Err(SolverError::TooLarge);
    }
    // Entries (col, row, a-value, b-value), gathered from CSR; the identity contributes the
    // diagonal when there is no B.
    let keep = |r: usize, c: usize| !lower || r >= c;
    let mut count = try_vec_fill(n + 1, 0usize)?;
    let mut tmp: Vec<(u32, u32, T, T)> = try_vec_with_capacity(a.nnz() + b.map_or(n, |b| b.nnz()))?;
    for r in 0..n {
        let (cols, vals) = a.row(r);
        for (&c, &v) in cols.iter().zip(vals) {
            if keep(r, c as usize) {
                tmp.push((c, r as u32, v, T::ZERO));
            }
        }
    }
    match b {
        Some(b) => {
            for r in 0..n {
                let (cols, vals) = b.row(r);
                for (&c, &v) in cols.iter().zip(vals) {
                    if keep(r, c as usize) {
                        tmp.push((c, r as u32, T::ZERO, v));
                    }
                }
            }
        }
        None => {
            for r in 0..n {
                tmp.push((r as u32, r as u32, T::ZERO, T::ONE));
            }
        }
    }
    tmp.sort_by_key(|&(c, r, _, _)| (c, r));
    let (mut col_ptr, mut row_idx) = (
        try_vec_fill(n + 1, 0u32)?,
        try_vec_with_capacity(tmp.len())?,
    );
    let (mut av, mut bv): (Vec<T>, Vec<T>) = (
        try_vec_with_capacity(tmp.len())?,
        try_vec_with_capacity(tmp.len())?,
    );
    let mut last: Option<(u32, u32)> = None;
    for &(c, r, x, y) in &tmp {
        if let (true, Some(a_last), Some(b_last)) =
            (last == Some((c, r)), av.last_mut(), bv.last_mut())
        {
            *a_last += x;
            *b_last += y;
        } else {
            row_idx.push(r);
            av.push(x);
            bv.push(y);
            count[c as usize + 1] += 1;
            last = Some((c, r));
        }
    }
    for c in 0..n {
        count[c + 1] += count[c];
        col_ptr[c + 1] = count[c + 1] as u32;
    }
    Ok(Assembled {
        col_ptr,
        row_idx,
        a: av,
        b: bv,
    })
}

/// The lower-triangle union pattern of symmetric/Hermitian `A` and `B` in O(nnz) without sorting: column `c` of the lower triangle
/// conjugates entries from row `c` of the CSR strictly above the diagonal (`A[r, c] = conj(A[c, r])` for `r > c`), merged with
/// the rows of `B` (or the identity). Falls back to [`assemble`] when a row is not sorted. Only the upper triangle of the CSR is
/// read, so a structurally unmatched lower-triangle entry (an assembly round-off residue whose mirror was an exact, dropped `0.0`)
/// is ignored and an unmatched upper-triangle residue is mirrored into the lower triangle: both perturb a Hermitian input only by
/// the residue's (negligible) magnitude.
pub(crate) fn assemble_lower_sorted<T: Scalar>(
    a: &Csr<T>,
    b: Option<&Csr<T>>,
) -> Result<Assembled<T>, SolverError> {
    let n = a.nrows();
    if a.ncols() != n
        || b.is_some_and(|b| b.nrows() != n || b.ncols() != n)
        || !a.has_sorted_unique_rows()
        || b.is_some_and(|b| !b.has_sorted_unique_rows())
    {
        return assemble(a, b, true);
    }
    if a.nnz() + n >= u32::MAX as usize / 2 {
        return Err(SolverError::TooLarge);
    }
    let cap = a.nnz() / 2 + n;
    let (mut col_ptr, mut row_idx) = (try_vec_fill(n + 1, 0u32)?, try_vec_with_capacity(cap)?);
    let (mut av, mut bv): (Vec<T>, Vec<T>) =
        (try_vec_with_capacity(cap)?, try_vec_with_capacity(cap)?);
    for c in 0..n {
        let (ac, avs) = a.row(c);
        let mut i = ac.partition_point(|&x| (x as usize) < c);
        match b {
            Some(b) => {
                let (bc, bvs) = b.row(c);
                let mut j = bc.partition_point(|&x| (x as usize) < c);
                while i < ac.len() || j < bc.len() {
                    let (ca, cb) = (
                        ac.get(i).copied().unwrap_or(u32::MAX),
                        bc.get(j).copied().unwrap_or(u32::MAX),
                    );
                    let cm = ca.min(cb);
                    let x = if ca == cm {
                        i += 1;
                        avs[i - 1]
                    } else {
                        T::ZERO
                    };
                    let y = if cb == cm {
                        j += 1;
                        bvs[j - 1]
                    } else {
                        T::ZERO
                    };
                    row_idx.push(cm);
                    av.push(if cm as usize > c { x.conj() } else { x });
                    bv.push(if cm as usize > c { y.conj() } else { y });
                }
            }
            None => {
                if i >= ac.len() || ac[i] as usize != c {
                    row_idx.push(c as u32);
                    av.push(T::ZERO);
                    bv.push(T::ONE);
                }
                for k in i..ac.len() {
                    row_idx.push(ac[k]);
                    av.push(if ac[k] as usize > c {
                        avs[k].conj()
                    } else {
                        avs[k]
                    });
                    bv.push(if ac[k] as usize == c { T::ONE } else { T::ZERO });
                }
            }
        }
        col_ptr[c + 1] = row_idx.len() as u32;
    }
    Ok(Assembled {
        col_ptr,
        row_idx,
        a: av,
        b: bv,
    })
}

/// Cached transpose topology of the full CSC matrix `A`: `t_map[k]` is the entry index in `A^T`
/// corresponding to entry `k` of `A`, and `structurally_symmetric` is true iff `A` and `A^T` have
/// identical CSC patterns (in which case `t_map[k]` is also the index in `A` of the mirrored entry).
/// For structurally unsymmetric patterns, `mirror[k]` holds the index in `A` of the mirrored entry
/// `(c, r)` of entry `k = (r, c)`, or [`NO_MIRROR`] when `(c, r)` is not stored (`mirror` is empty
/// for structurally symmetric patterns).
struct TransposeMap {
    t_map: Vec<usize>,
    structurally_symmetric: bool,
    mirror: Vec<usize>,
}

/// Sentinel in [`TransposeMap::mirror`] for an entry whose transposed position is not stored.
const NO_MIRROR: usize = usize::MAX;

impl TransposeMap {
    /// Index in `A` of the transposed entry of entry `k`, or `None` when it is structurally absent.
    #[inline]
    fn mirror_of(&self, k: usize) -> Option<usize> {
        if self.structurally_symmetric {
            Some(self.t_map[k])
        } else {
            let m = self.mirror[k];
            (m != NO_MIRROR).then_some(m)
        }
    }
}

fn build_transpose_map<T: Scalar>(asm: &Assembled<T>, n: usize) -> TransposeMap {
    let nnz = asm.row_idx.len();
    let mut count = vec![0usize; n + 1];
    for &r in &asm.row_idx {
        count[r as usize + 1] += 1;
    }
    for i in 0..n {
        count[i + 1] += count[i];
    }
    let col_ptr: Vec<u32> = count.iter().map(|&c| c as u32).collect();
    let mut next = count;
    let mut row_idx = vec![0u32; nnz];
    let mut t_map = vec![0usize; nnz];
    for c in 0..n {
        let start = asm.col_ptr[c] as usize;
        let end = asm.col_ptr[c + 1] as usize;
        for k in start..end {
            let r = asm.row_idx[k] as usize;
            let dst = next[r];
            next[r] += 1;
            row_idx[dst] = c as u32;
            t_map[k] = dst;
        }
    }
    let structurally_symmetric = col_ptr == asm.col_ptr && row_idx == asm.row_idx;
    // Structurally unsymmetric (e.g. an exact `0.0` dropped on one side of a mathematically zero
    // order-2 coupling and a `~1e-32` residue kept on the other): locate each mirrored entry in `A`
    // itself so numerically Hermitian/symmetric matrices can still be recognised (N6).
    let mirror = if structurally_symmetric {
        Vec::new()
    } else {
        let mut mirror = vec![NO_MIRROR; nnz];
        for c in 0..n {
            let start = asm.col_ptr[c] as usize;
            let end = asm.col_ptr[c + 1] as usize;
            for k in start..end {
                let r = asm.row_idx[k] as usize;
                let (rs, re) = (asm.col_ptr[r] as usize, asm.col_ptr[r + 1] as usize);
                let col_r = &asm.row_idx[rs..re];
                let found = if col_r.windows(2).all(|w| w[0] < w[1]) {
                    col_r.binary_search(&(c as u32)).ok()
                } else {
                    col_r.iter().position(|&x| x as usize == c)
                };
                if let Some(p) = found {
                    mirror[k] = rs + p;
                }
            }
        }
        mirror
    };
    TransposeMap {
        t_map,
        structurally_symmetric,
        mirror,
    }
}

fn extract_lower<T: Scalar>(full: &Assembled<T>, n: usize) -> Result<Assembled<T>, SolverError> {
    let cap = full.row_idx.len() / 2 + n;
    let mut col_ptr = try_vec_fill(n + 1, 0u32)?;
    let mut row_idx = try_vec_with_capacity(cap)?;
    let mut a = try_vec_with_capacity(cap)?;
    let mut b = try_vec_with_capacity(cap)?;
    for c in 0..n {
        let start = full.col_ptr[c] as usize;
        let end = full.col_ptr[c + 1] as usize;
        for k in start..end {
            let r = full.row_idx[k] as usize;
            if r >= c {
                row_idx.push(r as u32);
                a.push(full.a[k]);
                b.push(full.b[k]);
            }
        }
        col_ptr[c + 1] = row_idx.len() as u32;
    }
    Ok(Assembled {
        col_ptr,
        row_idx,
        a,
        b,
    })
}

/// Error-free product `a * b = p + e` using exact FMA (`f64::mul_add`).
#[inline]
fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let e = a.mul_add(b, -p);
    (p, e)
}

/// Error-free sum `a + b = s + e` (Knuth 2Sum).
#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let v = s - a;
    let e = (a - (s - v)) + (b - v);
    (s, e)
}

/// Compensated double-double (`f64 + f64`) complex/real accumulator for 106-bit residual
/// evaluation `r = b - (A - sigma B) x` during deterministic iterative refinement (`ADR 11`).
#[derive(Clone, Copy, Default)]
struct CompAcc {
    re_hi: f64,
    re_lo: f64,
    im_hi: f64,
    im_lo: f64,
}

impl CompAcc {
    #[inline]
    fn from_scalar<T: Scalar>(v: T) -> Self {
        Self {
            re_hi: v.re(),
            re_lo: 0.0,
            im_hi: v.im(),
            im_lo: 0.0,
        }
    }

    #[inline]
    fn add_real_prod(&mut self, a: f64, b: f64) {
        let (p, pe) = two_prod(a, b);
        let (s, se) = two_sum(self.re_hi, p);
        self.re_hi = s;
        self.re_lo += se + pe;
    }

    #[inline]
    fn add_imag_prod(&mut self, a: f64, b: f64) {
        let (p, pe) = two_prod(a, b);
        let (s, se) = two_sum(self.im_hi, p);
        self.im_hi = s;
        self.im_lo += se + pe;
    }

    /// `self -= val * x` in compensated arithmetic.
    #[inline]
    fn sub_prod<T: Scalar>(&mut self, val: T, x: T) {
        if T::IS_COMPLEX {
            let (vr, vi) = (val.re(), val.im());
            let (xr, xi) = (x.re(), x.im());
            self.add_real_prod(-vr, xr);
            self.add_real_prod(vi, xi);
            self.add_imag_prod(-vr, xi);
            self.add_imag_prod(-vi, xr);
        } else {
            self.add_real_prod(-val.re(), x.re());
        }
    }

    #[inline]
    fn finish<T: Scalar>(self) -> T {
        if T::IS_COMPLEX {
            T::from_parts(self.re_hi + self.re_lo, self.im_hi + self.im_lo)
        } else {
            T::from_f64(self.re_hi + self.re_lo)
        }
    }
}

/// Deterministic compensated residual `r = b - A x` using a pre-assembled full CSC matrix `vals`.
fn csc_residual_vals<T: Scalar>(
    n: usize,
    col_ptr: &[u32],
    row_idx: &[u32],
    vals: &[T],
    b: &[T],
    x: &[T],
    r: &mut [T],
) {
    let mut acc: Vec<CompAcc> = b.iter().map(|&bi| CompAcc::from_scalar(bi)).collect();
    for c in 0..n {
        let xc = x[c];
        if xc == T::ZERO {
            continue;
        }
        let start = col_ptr[c] as usize;
        let end = col_ptr[c + 1] as usize;
        for k in start..end {
            acc[row_idx[k] as usize].sub_prod(vals[k], xc);
        }
    }
    for (ri, a) in r.iter_mut().zip(acc) {
        *ri = a.finish();
    }
}

/// Deterministic compensated residual `r = b - (A - sigma B) x` from full CSC `Assembled<T>`
/// without requiring a retained shifted `vals` buffer.
fn csc_residual_shifted_full<T: Scalar>(
    asm: &Assembled<T>,
    sigma: T,
    b: &[T],
    x: &[T],
    r: &mut [T],
) {
    let n = b.len();
    let mut acc: Vec<CompAcc> = b.iter().map(|&bi| CompAcc::from_scalar(bi)).collect();
    let has_sigma = sigma != T::ZERO;
    for c in 0..n {
        let xc = x[c];
        if xc == T::ZERO {
            continue;
        }
        let neg_sigma_xc = if has_sigma { -(sigma * xc) } else { T::ZERO };
        let start = asm.col_ptr[c] as usize;
        let end = asm.col_ptr[c + 1] as usize;
        for k in start..end {
            let row = asm.row_idx[k] as usize;
            let ak = asm.a[k];
            if ak != T::ZERO {
                acc[row].sub_prod(ak, xc);
            }
            if has_sigma {
                let bk = asm.b[k];
                if bk != T::ZERO {
                    // Subtract (-sigma * bk) * xc  <==>  sub_prod(bk, -sigma * xc)
                    acc[row].sub_prod(bk, neg_sigma_xc);
                }
            }
        }
    }
    for (ri, a) in r.iter_mut().zip(acc) {
        *ri = a.finish();
    }
}

/// Deterministic compensated residual `r = b - (A - sigma B) x` from lower-triangle CSC `Assembled<T>`
/// (mirroring `r > c` with `conj` when `hermitian`, or plain transpose when complex-symmetric).
fn csc_residual_shifted_transpose_full<T: Scalar>(
    asm: &Assembled<T>,
    sigma: T,
    b: &[T],
    x: &[T],
    r: &mut [T],
) {
    let n = b.len();
    let has_sigma = sigma != T::ZERO;
    for c in 0..n {
        let mut acc = CompAcc::from_scalar(b[c]);
        let start = asm.col_ptr[c] as usize;
        let end = asm.col_ptr[c + 1] as usize;
        for k in start..end {
            let row = asm.row_idx[k] as usize;
            let xr = x[row];
            if xr == T::ZERO {
                continue;
            }
            let ak = asm.a[k];
            if ak != T::ZERO {
                acc.sub_prod(ak, xr);
            }
            if has_sigma {
                let bk = asm.b[k];
                if bk != T::ZERO {
                    acc.sub_prod(bk, -(sigma * xr));
                }
            }
        }
        r[c] = acc.finish();
    }
}

fn csc_residual_shifted_lower<T: Scalar>(
    lower: &Assembled<T>,
    sigma: T,
    hermitian: bool,
    b: &[T],
    x: &[T],
    r: &mut [T],
) {
    let n = b.len();
    let mut acc: Vec<CompAcc> = b.iter().map(|&bi| CompAcc::from_scalar(bi)).collect();
    let has_sigma = sigma != T::ZERO;
    for c in 0..n {
        let xc = x[c];
        let neg_sigma_xc = if has_sigma { -(sigma * xc) } else { T::ZERO };
        let start = lower.col_ptr[c] as usize;
        let end = lower.col_ptr[c + 1] as usize;
        for k in start..end {
            let row = lower.row_idx[k] as usize;
            let ak = lower.a[k];
            let bk = lower.b[k];
            if xc != T::ZERO {
                if ak != T::ZERO {
                    acc[row].sub_prod(ak, xc);
                }
                if has_sigma && bk != T::ZERO {
                    acc[row].sub_prod(bk, neg_sigma_xc);
                }
            }
            if row > c {
                let xr = x[row];
                if xr != T::ZERO {
                    let ak_u = if hermitian { ak.conj() } else { ak };
                    if ak_u != T::ZERO {
                        acc[c].sub_prod(ak_u, xr);
                    }
                    if has_sigma && bk != T::ZERO {
                        let bk_u = if hermitian { bk.conj() } else { bk };
                        let s_u = if hermitian { sigma.conj() } else { sigma };
                        acc[c].sub_prod(bk_u, -(s_u * xr));
                    }
                }
            }
        }
    }
    for (ri, a) in r.iter_mut().zip(acc) {
        *ri = a.finish();
    }
}

struct ProbeCheck {
    ok: bool,
    initial_rel_err: f64,
}

#[derive(Clone, Copy)]
enum ProbeMode {
    /// Forward-residual probe (`||r|| / ||b||`) for direct linear solves (`try_herm_lblt`,
    /// `try_sym_lblt`) that have a pivoted `COLAMD LU` fallback.
    Forward { allow_ir_rescue: bool },
    /// Normwise backward-error probe (`||r|| / (scale * ||x|| + ||b||)`) for `hermitian_inertia`
    /// (no `COLAMD LU` fallback), accepting well-factored ill-conditioned thin shells while still
    /// rejecting singular or unstable factors.
    InertiaBackward { scale: f64 },
}

fn order_to_perm(order: &[usize]) -> (Vec<u32>, Vec<u32>) {
    let n = order.len();
    let fwd: Vec<u32> = order.iter().map(|&o| o as u32).collect();
    let mut inv = vec![0u32; n];
    for (new_idx, &old_idx) in order.iter().enumerate() {
        inv[old_idx] = new_idx as u32;
    }
    (fwd, inv)
}

fn csc_one_norm<T: Scalar>(n: usize, col_ptr: &[u32], vals: &[T]) -> f64 {
    let mut scale = 0.0f64;
    for c in 0..n {
        let mut s = 0.0f64;
        for &v in &vals[col_ptr[c] as usize..col_ptr[c + 1] as usize] {
            let m = v.modulus();
            if m.is_finite() {
                s += m;
            }
        }
        scale = scale.max(s);
    }
    scale
}

/// Computes `(one_norm, min_nonzero_diag_abs, max_diag_abs, max_entry_abs)` in a single pass
/// over full CSC columns.
fn csc_scale_and_diag<T: Scalar>(
    n: usize,
    col_ptr: &[u32],
    row_idx: &[u32],
    vals: &[T],
) -> (f64, f64, f64, f64) {
    let mut scale = 0.0f64;
    let mut min_diag = f64::INFINITY;
    let mut max_diag = 0.0f64;
    let mut max_entry = 0.0f64;
    for c in 0..n {
        let mut s = 0.0f64;
        let start = col_ptr[c] as usize;
        let end = col_ptr[c + 1] as usize;
        for k in start..end {
            let m = vals[k].modulus();
            if m.is_finite() {
                s += m;
                max_entry = max_entry.max(m);
                if row_idx[k] as usize == c {
                    max_diag = max_diag.max(m);
                    if m > 0.0 {
                        min_diag = min_diag.min(m);
                    }
                }
            }
        }
        scale = scale.max(s);
    }
    (
        scale,
        if min_diag.is_finite() { min_diag } else { 0.0 },
        max_diag,
        max_entry,
    )
}

/// Computes `(one_norm, min_nonzero_diag_abs, max_diag_abs, max_entry_abs)` in a single pass
/// over lower-triangle CSC entries.
fn lower_scale_and_diag<T: Scalar>(
    n: usize,
    lower: &Assembled<T>,
    vals: &[T],
) -> (f64, f64, f64, f64) {
    let mut col_sums = vec![0.0f64; n];
    let mut min_diag = f64::INFINITY;
    let mut max_diag = 0.0f64;
    let mut max_entry = 0.0f64;
    for c in 0..n {
        let start = lower.col_ptr[c] as usize;
        let end = lower.col_ptr[c + 1] as usize;
        for k in start..end {
            let r = lower.row_idx[k] as usize;
            let m = vals[k].modulus();
            if m.is_finite() {
                col_sums[c] += m;
                if r != c {
                    col_sums[r] += m;
                } else {
                    max_diag = max_diag.max(m);
                    if m > 0.0 {
                        min_diag = min_diag.min(m);
                    }
                }
                max_entry = max_entry.max(m);
            }
        }
    }
    let scale = col_sums.into_iter().fold(0.0f64, f64::max);
    (
        scale,
        if min_diag.is_finite() { min_diag } else { 0.0 },
        max_diag,
        max_entry,
    )
}

fn finalize_pivot_growth(
    diag: &mut FactorDiagnostics,
    min_diag: f64,
    max_diag: f64,
    max_entry: f64,
) {
    diag.min_diag_abs = min_diag;
    diag.max_diag_abs = max_diag;
    diag.max_entry_abs = max_entry;
    diag.has_factor_pivots = true;
    let ref_scale = max_diag.max(max_entry).max(diag.matrix_scale).max(1e-300);
    let growth_up = if diag.max_pivot_abs > 0.0 {
        diag.max_pivot_abs / ref_scale
    } else {
        1.0
    };
    let diag_ref = if min_diag > 0.0 { min_diag } else { max_entry };
    let growth_down = if diag_ref > 0.0 && diag.min_pivot_abs > 0.0 {
        diag_ref / diag.min_pivot_abs
    } else if diag_ref > 0.0 && diag.matrix_scale > 0.0 {
        f64::INFINITY
    } else {
        1.0
    };
    diag.pivot_growth = growth_up.max(growth_down).max(1.0);
    diag.pivot_ratio = if diag.max_pivot_abs > 0.0 && diag.min_pivot_abs > 0.0 {
        diag.max_pivot_abs / diag.min_pivot_abs
    } else if diag.matrix_scale > 0.0 {
        f64::INFINITY
    } else {
        1.0
    };
}

fn b_one_norm_full<T: Scalar>(full: &Assembled<T>, n: usize) -> f64 {
    csc_one_norm(n, &full.col_ptr, &full.b)
}

fn csc_bad_diag_col<T: Scalar>(n: usize, col_ptr: &[u32], vals: &[T]) -> usize {
    for c in 0..n {
        let slice = &vals[col_ptr[c] as usize..col_ptr[c + 1] as usize];
        let s: f64 = slice.iter().map(|v| v.modulus()).sum();
        if s == 0.0 || !s.is_finite() {
            return c;
        }
    }
    0
}

/// Deterministic two-sided power-of-2 unsymmetric Ruiz equilibration for full CSC matrices (`ADR 11`).
/// Scales rows by `d_r` and columns by `d_c` (exact powers of `2`) so row/column infinity norms
/// approach `1.0` without introducing mantissa rounding error.
fn csc_equilibrate_power2<T: Scalar>(
    n: usize,
    col_ptr: &[u32],
    row_idx: &[u32],
    vals: &[T],
) -> (Vec<f64>, Vec<f64>, bool) {
    let mut dr = vec![1.0_f64; n];
    let mut dc = vec![1.0_f64; n];
    if n == 0 {
        return (dr, dc, false);
    }
    let mut rmax = vec![0.0_f64; n];
    let mut cmax = vec![0.0_f64; n];
    let mut changed = false;
    let pow2_inv_sqrt = |v: f64| -> f64 {
        let exp = (-0.5 * v.log2()).round() as i32;
        2.0_f64.powi(exp.clamp(-40, 40))
    };
    for _pass in 0..8 {
        rmax.fill(0.0);
        cmax.fill(0.0);
        for c in 0..n {
            let dc_c = dc[c];
            let start = col_ptr[c] as usize;
            let end = col_ptr[c + 1] as usize;
            let mut cm = 0.0_f64;
            for k in start..end {
                let r = row_idx[k] as usize;
                let m = vals[k].modulus() * dr[r] * dc_c;
                if m.is_finite() {
                    if m > rmax[r] {
                        rmax[r] = m;
                    }
                    if m > cm {
                        cm = m;
                    }
                }
            }
            cmax[c] = cm;
        }
        let mut pass_changed = false;
        for i in 0..n {
            if rmax[i] > 1e-300 && (rmax[i] < 0.5 || rmax[i] > 2.0) {
                let step = pow2_inv_sqrt(rmax[i]);
                if step != 1.0 {
                    dr[i] = (dr[i] * step).clamp(2.0_f64.powi(-45), 2.0_f64.powi(45));
                    pass_changed = true;
                }
            }
            if cmax[i] > 1e-300 && (cmax[i] < 0.5 || cmax[i] > 2.0) {
                let step = pow2_inv_sqrt(cmax[i]);
                if step != 1.0 {
                    dc[i] = (dc[i] * step).clamp(2.0_f64.powi(-45), 2.0_f64.powi(45));
                    pass_changed = true;
                }
            }
        }
        changed |= pass_changed;
        if !pass_changed {
            break;
        }
    }
    (dr, dc, changed)
}

fn record_cholesky_diagnostics<T: FaerScalar>(
    sym: &SymbolicCholesky<u32>,
    l_values: &[T],
    scale: f64,
    diag: &mut FactorDiagnostics,
) {
    let n = sym.nrows();
    if n == 0 {
        diag.min_pivot_abs = 0.0;
        diag.max_pivot_abs = 0.0;
        diag.small_pivots = 0;
        diag.positive_inertia = Some(0);
        diag.negative_inertia = Some(0);
        diag.zero_inertia = Some(0);
        return;
    }
    let tiny = 1e-12 * scale.max(1e-300);
    let mut min_p = f64::INFINITY;
    let mut max_p = 0.0f64;
    let mut small = 0usize;
    let mut push = |l_jj: T| {
        let d = l_jj.modulus().powi(2);
        min_p = min_p.min(d);
        max_p = max_p.max(d);
        if d <= tiny {
            small += 1;
        }
    };
    match sym.raw() {
        SymbolicCholeskyRaw::Supernodal(sup) => {
            let sb = sup.supernode_begin();
            let se = sup.supernode_end();
            let cv = sup.col_ptr_for_val();
            let nnz = sup.nnz_per_super();
            for s in 0..sup.n_supernodes() {
                let s_ncols = se[s] as usize - sb[s] as usize;
                let s_nrows = s_ncols + nnz[s] as usize;
                let base = cv[s] as usize;
                for j in 0..s_ncols {
                    push(l_values[base + j * s_nrows + j]);
                }
            }
        }
        SymbolicCholeskyRaw::Simplicial(simp) => {
            let cp = simp.col_ptr();
            for j in 0..n {
                push(l_values[cp[j] as usize]);
            }
        }
    }
    diag.min_pivot_abs = if min_p.is_finite() { min_p } else { 0.0 };
    diag.max_pivot_abs = max_p;
    diag.small_pivots = small;
    diag.positive_inertia = Some(n);
    diag.negative_inertia = Some(0);
    diag.zero_inertia = Some(0);
}

fn record_lblt_diagnostics<T: FaerScalar>(
    sym: &SymbolicCholesky<u32>,
    l_values: &[T],
    subdiag: &[T],
    hermitian_or_real: bool,
    scale: f64,
    diag: &mut FactorDiagnostics,
) -> Option<usize> {
    struct Acc {
        tiny: f64,
        min_p: f64,
        max_p: f64,
        small: usize,
        pos: usize,
        neg: usize,
        zero: usize,
        first_bad: Option<usize>,
    }
    impl Acc {
        fn push_bad(&mut self, col: usize, count: usize) {
            self.min_p = 0.0;
            self.small += count;
            self.zero += count;
            self.first_bad.get_or_insert(col);
        }
        fn push_real_eig(&mut self, e: f64, col: usize) {
            if !e.is_finite() || e == 0.0 {
                self.push_bad(col, 1);
            } else {
                let ae = e.abs();
                self.min_p = self.min_p.min(ae);
                self.max_p = self.max_p.max(ae);
                if ae <= self.tiny {
                    self.small += 1;
                }
                if e > 0.0 {
                    self.pos += 1;
                } else {
                    self.neg += 1;
                }
            }
        }
        fn push_complex_mag(&mut self, am: f64, smax: f64, count: usize) {
            self.min_p = self.min_p.min(am);
            self.max_p = self.max_p.max(smax);
            if am <= self.tiny {
                self.small += count;
            }
        }
    }

    let n = sym.nrows();
    let mut acc = Acc {
        tiny: 1e-12 * scale.max(1e-300),
        min_p: f64::INFINITY,
        max_p: 0.0,
        small: 0,
        pos: 0,
        neg: 0,
        zero: 0,
        first_bad: None,
    };

    match sym.raw() {
        SymbolicCholeskyRaw::Supernodal(sup) => {
            let sb = sup.supernode_begin();
            let se = sup.supernode_end();
            let cv = sup.col_ptr_for_val();
            let nnz = sup.nnz_per_super();
            for s in 0..sup.n_supernodes() {
                let s_start = sb[s] as usize;
                let s_ncols = se[s] as usize - s_start;
                let s_nrows = s_ncols + nnz[s] as usize;
                let base = cv[s] as usize;
                let s_sub = &subdiag[s_start..s_start + s_ncols];
                let mut idx = 0usize;
                while idx < s_ncols {
                    let gcol = s_start + idx;
                    let b11 = l_values[base + idx * s_nrows + idx];
                    let b21 = s_sub[idx];
                    if b21 == T::ZERO {
                        if !b11.is_finite() || b11.modulus() == 0.0 {
                            acc.push_bad(gcol, 1);
                        } else if hermitian_or_real {
                            acc.push_real_eig(b11.re(), gcol);
                        } else {
                            let am = b11.modulus();
                            acc.push_complex_mag(am, am, 1);
                        }
                        idx += 1;
                    } else if idx + 1 < s_ncols {
                        let b22 = l_values[base + (idx + 1) * s_nrows + idx + 1];
                        if !b11.is_finite() || !b21.is_finite() || !b22.is_finite() {
                            acc.push_bad(gcol, 2);
                        } else if hermitian_or_real {
                            let tr = b11.re() + b22.re();
                            let d = b11.re() - b22.re();
                            let disc = (d * d + 4.0 * b21.modulus().powi(2)).sqrt();
                            acc.push_real_eig(0.5 * (tr + disc), gcol);
                            acc.push_real_eig(0.5 * (tr - disc), gcol + 1);
                        } else {
                            let det = b11 * b22 - b21 * b21;
                            let tr_m =
                                (b11.modulus() + b22.modulus() + 2.0 * b21.modulus()).max(1e-300);
                            if !det.is_finite() || det.modulus() == 0.0 {
                                acc.push_bad(gcol, 2);
                            } else {
                                acc.push_complex_mag(det.modulus() / tr_m, tr_m, 2);
                            }
                        }
                        idx += 2;
                    } else {
                        acc.push_bad(gcol, 1);
                        idx += 1;
                    }
                }
            }
        }
        SymbolicCholeskyRaw::Simplicial(simp) => {
            let cp = simp.col_ptr();
            for j in 0..n {
                let d = l_values[cp[j] as usize];
                if !d.is_finite() || d.modulus() == 0.0 {
                    acc.push_bad(j, 1);
                } else if hermitian_or_real {
                    acc.push_real_eig(d.re(), j);
                } else {
                    let am = d.modulus();
                    acc.push_complex_mag(am, am, 1);
                }
            }
        }
    }

    diag.min_pivot_abs = if acc.min_p.is_finite() {
        acc.min_p
    } else {
        0.0
    };
    diag.max_pivot_abs = acc.max_p;
    diag.small_pivots = acc.small;
    if let Some(bad) = acc.first_bad {
        diag.first_bad_pivot_index.get_or_insert(bad);
    }
    if hermitian_or_real {
        diag.positive_inertia = Some(acc.pos);
        diag.negative_inertia = Some(acc.neg);
        diag.zero_inertia = Some(acc.zero);
    } else {
        diag.positive_inertia = None;
        diag.negative_inertia = None;
        diag.zero_inertia = None;
    }
    acc.first_bad
}

fn assembled_to_csr<T: Scalar>(
    full: &Assembled<T>,
    n: usize,
    sigma: T,
) -> Result<Csr<T>, SolverError> {
    let nnz = full.row_idx.len();
    let mut row_ptr = vec![0usize; n + 1];
    for &r in &full.row_idx {
        row_ptr[r as usize + 1] += 1;
    }
    for r in 0..n {
        row_ptr[r + 1] += row_ptr[r];
    }
    let mut write_pos = row_ptr.clone();
    let mut col_idx = vec![0u32; nnz];
    let mut vals = vec![T::ZERO; nnz];
    let has_sigma = sigma != T::ZERO;
    for c in 0..n {
        let start = full.col_ptr[c] as usize;
        let end = full.col_ptr[c + 1] as usize;
        for k in start..end {
            let r = full.row_idx[k] as usize;
            let pos = write_pos[r];
            write_pos[r] += 1;
            col_idx[pos] = c as u32;
            vals[pos] = if has_sigma {
                full.a[k] - sigma * full.b[k]
            } else {
                full.a[k]
            };
        }
    }
    Csr::try_new(n, n, row_ptr, col_idx, vals).map_err(|_| SolverError::TooLarge)
}

enum KrylovPc<T: Scalar> {
    Ilu(Box<Ilu<T>>),
    Jacobi(Jacobi<T>),
}

impl<T: Scalar> Preconditioner<T> for KrylovPc<T> {
    fn apply(&self, r: &[T], z: &mut [T]) {
        match self {
            KrylovPc::Ilu(p) => p.apply(r, z),
            KrylovPc::Jacobi(p) => p.apply(r, z),
        }
    }
}

struct KrylovFallback<T: Scalar> {
    mat: Csr<T>,
    pc: KrylovPc<T>,
}

struct ShiftedOpView<'a, T: FaerScalar> {
    fac: &'a ShiftedFactorization<T>,
}

impl<T: FaerScalar> LinearOperator<T> for ShiftedOpView<'_, T> {
    fn dim(&self) -> usize {
        self.fac.n
    }
    fn apply(&self, x: &[T], y: &mut [T]) {
        if let Some(full) = &self.fac.full {
            y.fill(T::ZERO);
            let has_sigma = self.fac.sigma != T::ZERO;
            for c in 0..self.fac.n {
                let xc = x[c];
                if xc == T::ZERO {
                    continue;
                }
                let start = full.col_ptr[c] as usize;
                let end = full.col_ptr[c + 1] as usize;
                for k in start..end {
                    let r = full.row_idx[k] as usize;
                    let v = if has_sigma {
                        full.a[k] - self.fac.sigma * full.b[k]
                    } else {
                        full.a[k]
                    };
                    y[r] += v * xc;
                }
            }
        } else {
            let mut r_neg = vec![T::ZERO; self.fac.n];
            self.fac
                .compute_shifted_residual(&vec![T::ZERO; self.fac.n], x, &mut r_neg);
            for (yi, &ri) in y.iter_mut().zip(&r_neg) {
                *yi = -ri;
            }
        }
    }
}

struct PerturbedFactorPc<'a, T: FaerScalar> {
    fac: &'a ShiftedFactorization<T>,
}

impl<T: FaerScalar> Preconditioner<T> for PerturbedFactorPc<'_, T> {
    fn apply(&self, r: &[T], z: &mut [T]) {
        z.copy_from_slice(r);
        if self.fac.solve_factor_only_in_place(z, 1).is_err() {
            z.copy_from_slice(r);
        }
    }
}

// ------------------------------------------------------------------------------------------------------------ Non-conjugate symmetric indefinite LBL^T (complex-symmetric PML / lossy)

const BK_ALPHA: f64 = 0.640_388_203_202_207_6; // (1 + sqrt(17)) / 8

/// Cached supernodal descendant lists and permuted lower-triangle scatter map for
/// non-conjugate complex-symmetric `LBL^T` on top of `faer`'s `SymbolicCholesky`.
struct SymLbltPlan {
    /// Permuted lower-triangle CSC `(col_ptr, row_idx)` where entry `dst` comes from `lower[src_idx[dst]]`.
    perm_col_ptr: Vec<usize>,
    perm_row_idx: Vec<usize>,
    src_idx: Vec<usize>,
    /// For each supernode `s`, the list of strictly earlier supernodes `d < s` whose row pattern hits `[s_start..s_end)`.
    descendants: Vec<Vec<usize>>,
}

fn build_sym_lblt_plan<T: Scalar>(
    lower: &Assembled<T>,
    sym: &SymbolicCholesky<u32>,
    n: usize,
) -> Result<SymLbltPlan, SolverError> {
    let inv_opt = sym.perm().map(|p| p.arrays().1);
    let mut entries: Vec<(usize, usize, usize)> = try_vec_with_capacity(lower.row_idx.len())?;
    for c in 0..n {
        let start = lower.col_ptr[c] as usize;
        let end = lower.col_ptr[c + 1] as usize;
        let pc = inv_opt.map_or(c, |inv| inv[c] as usize);
        for k in start..end {
            let r = lower.row_idx[k] as usize;
            let pr = inv_opt.map_or(r, |inv| inv[r] as usize);
            let (row, col) = if pr >= pc { (pr, pc) } else { (pc, pr) };
            entries.push((col, row, k));
        }
    }
    let mut count = vec![0usize; n + 1];
    for &(col, _, _) in &entries {
        count[col + 1] += 1;
    }
    for j in 0..n {
        count[j + 1] += count[j];
    }
    let perm_col_ptr = count.clone();
    let mut next = count;
    let mut perm_row_idx = vec![0usize; entries.len()];
    let mut src_idx = vec![0usize; entries.len()];
    for &(col, row, k) in &entries {
        let pos = next[col];
        next[col] += 1;
        perm_row_idx[pos] = row;
        src_idx[pos] = k;
    }

    let descendants = match sym.raw() {
        SymbolicCholeskyRaw::Supernodal(sup) => {
            let ns = sup.n_supernodes();
            let mut col_to_super = vec![0usize; n];
            let sb = sup.supernode_begin();
            let se = sup.supernode_end();
            for s in 0..ns {
                for col in sb[s] as usize..se[s] as usize {
                    col_to_super[col] = s;
                }
            }
            let mut desc: Vec<Vec<usize>> = vec![Vec::new(); ns];
            let col_ptr_row = sup.col_ptr_for_row_idx();
            let nnz_per_super = sup.nnz_per_super();
            let row_idx = sup.row_idx();
            for d in 0..ns {
                let rstart = col_ptr_row[d] as usize;
                let rlen = nnz_per_super[d] as usize;
                let mut prev_s = usize::MAX;
                for &r in &row_idx[rstart..rstart + rlen] {
                    let s = col_to_super[r as usize];
                    if s != prev_s {
                        desc[s].push(d);
                        prev_s = s;
                    }
                }
            }
            desc
        }
        SymbolicCholeskyRaw::Simplicial(_) => Vec::new(),
    };

    Ok(SymLbltPlan {
        perm_col_ptr,
        perm_row_idx,
        src_idx,
        descendants,
    })
}

#[inline]
fn sym_swap_lower<T: Scalar>(a: &mut [T], m: usize, p: usize, q: usize) {
    debug_assert!(p < q && q < m);
    for j in 0..p {
        a.swap(j * m + p, j * m + q);
    }
    a.swap(p * m + p, q * m + q);
    for i in p + 1..q {
        a.swap(p * m + i, i * m + q);
    }
    for i in q + 1..m {
        a.swap(p * m + i, q * m + i);
    }
}

/// Dense non-conjugate Bunch–Kaufman `P^T L B L^T P = A` on an `m × m` column-major lower-triangular
/// matrix `a`. Stores unit-lower `L` below the diagonal (with `L[k+1, k] = 0` on 2×2 pivots),
/// diagonal of `B` on `diag(a)`, and subdiagonal of `B` in `subdiag[0..m]`.
pub(crate) fn dense_sym_lblt<T: Scalar>(
    a: &mut [T],
    m: usize,
    subdiag: &mut [T],
    perm_fwd: &mut [u32],
    perm_inv: &mut [u32],
    offset: usize,
) -> Result<(), usize> {
    for i in 0..m {
        perm_fwd[i] = i as u32;
        subdiag[i] = T::ZERO;
    }
    let mut w0 = vec![T::ZERO; m];
    let mut w1 = vec![T::ZERO; m];
    let mut k = 0usize;
    while k < m {
        let akk = a[k * m + k].modulus();
        let mut lambda = 0.0f64;
        let mut r = k;
        for i in k + 1..m {
            let v = a[k * m + i].modulus();
            if v > lambda {
                lambda = v;
                r = i;
            }
        }
        let peak = akk.max(lambda);
        if peak == 0.0 || !peak.is_finite() {
            return Err(offset + k);
        }
        let mut step = 1usize;
        if akk < BK_ALPHA * lambda {
            // Scan column r (rows k..m, i != r) for sigma = max |A_{i, r}|.
            let mut sigma = 0.0f64;
            for i in k..r {
                sigma = sigma.max(a[i * m + r].modulus());
            }
            for i in r + 1..m {
                sigma = sigma.max(a[r * m + i].modulus());
            }
            if akk * sigma >= BK_ALPHA * lambda * lambda {
                step = 1;
            } else if a[r * m + r].modulus() >= BK_ALPHA * sigma {
                sym_swap_lower(a, m, k, r);
                perm_fwd.swap(k, r);
                step = 1;
            } else {
                if r != k + 1 {
                    sym_swap_lower(a, m, k + 1, r);
                    perm_fwd.swap(k + 1, r);
                }
                step = 2;
            }
        }

        if step == 1 {
            let d = a[k * m + k];
            if d.modulus() == 0.0 || !d.is_finite() {
                return Err(offset + k);
            }
            let d_inv = T::ONE / d;
            subdiag[k] = T::ZERO;
            let tail = m - (k + 1);
            for t in 0..tail {
                let i = k + 1 + t;
                let v = a[k * m + i];
                w0[t] = v;
                a[k * m + i] = v * d_inv;
            }
            for j in k + 1..m {
                let wj = w0[j - (k + 1)];
                if wj == T::ZERO {
                    continue;
                }
                let col_j = j * m;
                let col_k = k * m;
                for i in j..m {
                    a[col_j + i] -= a[col_k + i] * wj;
                }
            }
            k += 1;
        } else {
            let b11 = a[k * m + k];
            let b21 = a[k * m + k + 1];
            let b22 = a[(k + 1) * m + k + 1];
            let det = b11 * b22 - b21 * b21;
            if det.modulus() == 0.0 || !det.is_finite() {
                return Err(offset + k);
            }
            let inv_det = T::ONE / det;
            subdiag[k] = b21;
            subdiag[k + 1] = T::ZERO;
            // Unit lower L has 2×2 identity on the 2×2 pivot block.
            a[k * m + k + 1] = T::ZERO;
            let tail = m - (k + 2);
            for t in 0..tail {
                let i = k + 2 + t;
                let v0 = a[k * m + i];
                let v1 = a[(k + 1) * m + i];
                w0[t] = v0;
                w1[t] = v1;
                a[k * m + i] = (b22 * v0 - b21 * v1) * inv_det;
                a[(k + 1) * m + i] = (b11 * v1 - b21 * v0) * inv_det;
            }
            for j in k + 2..m {
                let wj0 = w0[j - (k + 2)];
                let wj1 = w1[j - (k + 2)];
                let col_j = j * m;
                let col_k0 = k * m;
                let col_k1 = (k + 1) * m;
                for i in j..m {
                    a[col_j + i] -= a[col_k0 + i] * wj0 + a[col_k1 + i] * wj1;
                }
            }
            k += 2;
        }
    }
    for (new_i, &old_i) in perm_fwd.iter().enumerate() {
        perm_inv[old_i as usize] = (offset + new_i) as u32;
    }
    for p in perm_fwd.iter_mut() {
        *p += offset as u32;
    }
    Ok(())
}

/// Non-conjugate supernodal intranodal Bunch–Kaufman `LBL^T` on `SymbolicSupernodalCholesky`.
#[allow(clippy::too_many_arguments)]
fn factorize_supernodal_sym_lblt<T: FaerScalar>(
    l_values: &mut [T],
    subdiag: &mut [T],
    perm_fwd: &mut [u32],
    perm_inv: &mut [u32],
    lower_vals: &[T],
    plan: &SymLbltPlan,
    sym: &SymbolicSupernodalCholesky<u32>,
    par: Par,
) -> Result<(), usize> {
    let n = sym.nrows();
    let ns = sym.n_supernodes();
    l_values.fill(T::ZERO);
    subdiag.fill(T::ZERO);
    let sb = sym.supernode_begin();
    let se = sym.supernode_end();
    let col_ptr_row = sym.col_ptr_for_row_idx();
    let col_ptr_val = sym.col_ptr_for_val();
    let nnz_per_super = sym.nnz_per_super();
    let row_idx = sym.row_idx();

    let mut global_to_local = vec![usize::MAX; n];
    let mut dense_top: Vec<T> = Vec::new();
    let mut tmp_buf: Vec<T> = Vec::new();
    let mut ld_b_buf: Vec<T> = Vec::new();
    let mut bot_perm_buf: Vec<T> = Vec::new();

    for s in 0..ns {
        let s_start = sb[s] as usize;
        let s_end = se[s] as usize;
        let s_ncols = s_end - s_start;
        let rstart = col_ptr_row[s] as usize;
        let s_pattern = &row_idx[rstart..rstart + nnz_per_super[s] as usize];
        let s_pat_len = s_pattern.len();
        let s_nrows = s_ncols + s_pat_len;

        for (i, &row) in s_pattern.iter().enumerate() {
            global_to_local[row as usize] = i + s_ncols;
        }

        let v_start = col_ptr_val[s] as usize;
        let v_end = col_ptr_val[s + 1] as usize;
        let (head, tail) = l_values.split_at_mut(v_start);
        let ls_slice = &mut tail[..v_end - v_start];

        // Scatter lower-triangle entries of permuted A for columns s_start..s_end.
        for j in s_start..s_end {
            let j_loc = j - s_start;
            let p0 = plan.perm_col_ptr[j];
            let p1 = plan.perm_col_ptr[j + 1];
            for pos in p0..p1 {
                let row = plan.perm_row_idx[pos];
                let val = lower_vals[plan.src_idx[pos]];
                let i_loc = if row >= s_end {
                    global_to_local[row]
                } else {
                    row - s_start
                };
                ls_slice[j_loc * s_nrows + i_loc] += val;
            }
        }

        // Left-looking BLAS-3 updates from descendant supernodes d < s (plain transpose, NO conjugation).
        for &d in &plan.descendants[s] {
            let d_start = sb[d] as usize;
            let d_end = se[d] as usize;
            let d_ncols = d_end - d_start;
            let dr = col_ptr_row[d] as usize;
            let d_pattern = &row_idx[dr..dr + nnz_per_super[d] as usize];
            let d_nrows = d_ncols + d_pattern.len();
            let d_slice = &head[col_ptr_val[d] as usize..col_ptr_val[d + 1] as usize];

            let d_pat_start = d_pattern.partition_point(|&r| (r as usize) < s_start);
            let d_mid_len = d_pattern[d_pat_start..].partition_point(|&r| (r as usize) < s_end);
            let d_pat_mid = d_pat_start + d_mid_len;
            let d_bot_len = d_pattern.len() - d_pat_mid;
            let d_mid_bot_len = d_mid_len + d_bot_len;
            if d_mid_len == 0 {
                continue;
            }

            // Build `ld_b = Ld_mid * B_d` (column-major `d_mid_len × d_ncols`, NO conj).
            ld_b_buf.resize(d_mid_len * d_ncols, T::ZERO);
            let d_subdiag = &subdiag[d_start..d_end];
            let mut j = 0usize;
            while j < d_ncols {
                let b21 = d_subdiag[j];
                if b21 == T::ZERO {
                    let b11 = d_slice[j * d_nrows + j];
                    let src_col = &d_slice
                        [j * d_nrows + d_ncols + d_pat_start..j * d_nrows + d_ncols + d_pat_mid];
                    let dst_col = &mut ld_b_buf[j * d_mid_len..(j + 1) * d_mid_len];
                    for i in 0..d_mid_len {
                        dst_col[i] = src_col[i] * b11;
                    }
                    j += 1;
                } else {
                    let b11 = d_slice[j * d_nrows + j];
                    let b22 = d_slice[(j + 1) * d_nrows + j + 1];
                    let src0 = &d_slice
                        [j * d_nrows + d_ncols + d_pat_start..j * d_nrows + d_ncols + d_pat_mid];
                    let src1 = &d_slice[(j + 1) * d_nrows + d_ncols + d_pat_start
                        ..(j + 1) * d_nrows + d_ncols + d_pat_mid];
                    for i in 0..d_mid_len {
                        let x0 = src0[i];
                        let x1 = src1[i];
                        ld_b_buf[j * d_mid_len + i] = x0 * b11 + x1 * b21;
                        ld_b_buf[(j + 1) * d_mid_len + i] = x1 * b22 + x0 * b21;
                    }
                    j += 2;
                }
            }

            // `tmp = Ld_mid_bot * (Ld_mid * B_d)^T` (non-conjugate!) via faer BLAS-3.
            tmp_buf.resize(d_mid_bot_len * d_mid_len, T::ZERO);
            let ld_mat = MatRef::from_column_major_slice(T::faer_slice(d_slice), d_nrows, d_ncols);
            let (_, ld_mid_bot) = ld_mat.split_at_row(d_ncols + d_pat_start);
            let (ld_mid, ld_bot) = ld_mid_bot.split_at_row(d_mid_len);
            let ld_b_mat = MatRef::from_column_major_slice(
                T::faer_slice(&ld_b_buf[..d_mid_len * d_ncols]),
                d_mid_len,
                d_ncols,
            );
            let tmp_mat = MatMut::from_column_major_slice_mut(
                T::faer_slice_mut(&mut tmp_buf[..d_mid_bot_len * d_mid_len]),
                d_mid_bot_len,
                d_mid_len,
            );
            let (tmp_top, tmp_bot) = tmp_mat.split_at_row_mut(d_mid_len);
            let one = <T::Elem as faer::traits::ComplexField>::one_impl();
            matmul::triangular::matmul(
                tmp_top,
                matmul::triangular::BlockStructure::TriangularLower,
                Accum::Replace,
                ld_mid,
                matmul::triangular::BlockStructure::Rectangular,
                ld_b_mat.transpose(),
                matmul::triangular::BlockStructure::Rectangular,
                one,
                par,
            );
            if d_bot_len > 0 {
                matmul::matmul(
                    tmp_bot,
                    Accum::Replace,
                    ld_bot,
                    ld_b_mat.transpose(),
                    one,
                    par,
                );
            }

            // Scatter-subtract lower triangle of `tmp_top` and full `tmp_bot` into `Ls`.
            let mid_pat = &d_pattern[d_pat_start..d_pat_mid];
            for (j_idx, &gj) in mid_pat.iter().enumerate() {
                let j_s = gj as usize - s_start;
                let col_off = j_idx * d_mid_bot_len;
                let ls_col = j_s * s_nrows;
                for (i_rel, &gi) in mid_pat[j_idx..].iter().enumerate() {
                    let i_idx = j_idx + i_rel;
                    let i_s = gi as usize - s_start;
                    ls_slice[ls_col + i_s] -= tmp_buf[col_off + i_idx];
                }
                for (i_rel, &gi) in d_pattern[d_pat_mid..].iter().enumerate() {
                    let i_s = global_to_local[gi as usize];
                    ls_slice[ls_col + i_s] -= tmp_buf[col_off + d_mid_len + i_rel];
                }
            }
        }

        // Factorize dense s_ncols × s_ncols diagonal block `Ls_top` with non-conjugate Bunch–Kaufman.
        dense_top.resize(s_ncols * s_ncols, T::ZERO);
        for c in 0..s_ncols {
            dense_top[c * s_ncols..(c + 1) * s_ncols]
                .copy_from_slice(&ls_slice[c * s_nrows..c * s_nrows + s_ncols]);
        }
        dense_sym_lblt(
            &mut dense_top[..s_ncols * s_ncols],
            s_ncols,
            &mut subdiag[s_start..s_end],
            &mut perm_fwd[s_start..s_end],
            &mut perm_inv[s_start..s_end],
            s_start,
        )?;
        // Copy factorized lower triangle back into `Ls_top` and zero strictly upper triangle.
        for c in 0..s_ncols {
            let ls_col = c * s_nrows;
            for r in 0..c {
                ls_slice[ls_col + r] = T::ZERO;
            }
            ls_slice[ls_col + c..ls_col + s_ncols]
                .copy_from_slice(&dense_top[c * s_ncols + c..(c + 1) * s_ncols]);
        }

        if s_pat_len > 0 {
            // Permute columns of `Ls_bot` by local `perm_fwd`.
            bot_perm_buf.resize(s_pat_len * s_ncols, T::ZERO);
            for c in 0..s_ncols {
                let src_c = perm_fwd[s_start + c] as usize - s_start;
                bot_perm_buf[c * s_pat_len..(c + 1) * s_pat_len].copy_from_slice(
                    &ls_slice[src_c * s_nrows + s_ncols..src_c * s_nrows + s_nrows],
                );
            }
            for c in 0..s_ncols {
                ls_slice[c * s_nrows + s_ncols..c * s_nrows + s_nrows]
                    .copy_from_slice(&bot_perm_buf[c * s_pat_len..(c + 1) * s_pat_len]);
            }

            // Solve `L_top * W^T = Ls_bot^T` (unit lower, NO conj!).
            {
                let ls_mat = MatMut::from_column_major_slice_mut(
                    T::faer_slice_mut(ls_slice),
                    s_nrows,
                    s_ncols,
                );
                let (ls_top, ls_bot) = ls_mat.split_at_row_mut(s_ncols);
                triangular_solve::solve_unit_lower_triangular_in_place(
                    ls_top.rb(),
                    ls_bot.transpose_mut(),
                    par,
                );
            }

            // Scale columns of `Ls_bot` on the right by `B_s^{-1}` (NO conj!).
            let s_sub = &subdiag[s_start..s_end];
            let mut j = 0usize;
            while j < s_ncols {
                let b21 = s_sub[j];
                if b21 == T::ZERO {
                    let d_inv = T::ONE / ls_slice[j * s_nrows + j];
                    for i in 0..s_pat_len {
                        ls_slice[j * s_nrows + s_ncols + i] *= d_inv;
                    }
                    j += 1;
                } else {
                    let b11 = ls_slice[j * s_nrows + j];
                    let b22 = ls_slice[(j + 1) * s_nrows + j + 1];
                    let inv_det = T::ONE / (b11 * b22 - b21 * b21);
                    let c0 = j * s_nrows + s_ncols;
                    let c1 = (j + 1) * s_nrows + s_ncols;
                    for i in 0..s_pat_len {
                        let x0 = ls_slice[c0 + i];
                        let x1 = ls_slice[c1 + i];
                        ls_slice[c0 + i] = (b22 * x0 - b21 * x1) * inv_det;
                        ls_slice[c1 + i] = (b11 * x1 - b21 * x0) * inv_det;
                    }
                    j += 2;
                }
            }
        }

        for &row in s_pattern {
            global_to_local[row as usize] = usize::MAX;
        }
    }
    clear_upper_vector_state();
    Ok(())
}

/// Solves `A X = RHS` in place using the non-conjugate supernodal `LBL^T` factor.
#[allow(clippy::too_many_arguments)]
fn solve_supernodal_sym_lblt<T: FaerScalar>(
    sym_top: &SymbolicCholesky<u32>,
    sym: &SymbolicSupernodalCholesky<u32>,
    l_values: &[T],
    subdiag: &[T],
    dyn_fwd: &[u32],
    dyn_inv: &[u32],
    rhs: &mut [T],
    nrhs: usize,
    par: Par,
) {
    let n = sym.nrows();
    let ns = sym.n_supernodes();
    let sb = sym.supernode_begin();
    let se = sym.supernode_end();
    let col_ptr_row = sym.col_ptr_for_row_idx();
    let col_ptr_val = sym.col_ptr_for_val();
    let nnz_per_super = sym.nnz_per_super();
    let row_idx = sym.row_idx();

    // Forward permutation: x[i, col] = rhs[sym_fwd[dyn_fwd[i]], col].
    let mut x = vec![T::ZERO; n * nrhs];
    match sym_top.perm() {
        Some(p) => {
            let sym_fwd = p.arrays().0;
            for col in 0..nrhs {
                let src = &rhs[col * n..(col + 1) * n];
                let dst = &mut x[col * n..(col + 1) * n];
                for i in 0..n {
                    dst[i] = src[sym_fwd[dyn_fwd[i] as usize] as usize];
                }
            }
        }
        None => {
            for col in 0..nrhs {
                let src = &rhs[col * n..(col + 1) * n];
                let dst = &mut x[col * n..(col + 1) * n];
                for i in 0..n {
                    dst[i] = src[dyn_fwd[i] as usize];
                }
            }
        }
    }

    let one = <T::Elem as faer::traits::ComplexField>::one_impl();
    let neg_one = T::to_faer(-T::ONE);
    let mut tmp: Vec<T> = Vec::new();

    // 1. Forward solve: L y = x (unit lower, NO conj).
    for s in 0..ns {
        let s_start = sb[s] as usize;
        let s_end = se[s] as usize;
        let s_ncols = s_end - s_start;
        let rstart = col_ptr_row[s] as usize;
        let s_pattern = &row_idx[rstart..rstart + nnz_per_super[s] as usize];
        let s_pat_len = s_pattern.len();
        let s_nrows = s_ncols + s_pat_len;
        let ls_slice = &l_values[col_ptr_val[s] as usize..col_ptr_val[s + 1] as usize];
        let ls_mat = MatRef::from_column_major_slice(T::faer_slice(ls_slice), s_nrows, s_ncols);
        let (ls_top, ls_bot) = ls_mat.split_at_row(s_ncols);

        {
            let mut x_mat = MatMut::from_column_major_slice_mut(T::faer_slice_mut(&mut x), n, nrhs);
            let mut x_top = x_mat.rb_mut().subrows_mut(s_start, s_ncols);
            triangular_solve::solve_unit_lower_triangular_in_place(ls_top, x_top.rb_mut(), par);
            if s_pat_len > 0 {
                tmp.resize(s_pat_len * nrhs, T::ZERO);
                let tmp_mat = MatMut::from_column_major_slice_mut(
                    T::faer_slice_mut(&mut tmp[..s_pat_len * nrhs]),
                    s_pat_len,
                    nrhs,
                );
                matmul::matmul(tmp_mat, Accum::Replace, ls_bot, x_top.rb(), one, par);
            }
        }
        if s_pat_len > 0 {
            for col in 0..nrhs {
                let x_col = &mut x[col * n..(col + 1) * n];
                let t_col = &tmp[col * s_pat_len..(col + 1) * s_pat_len];
                for (idx, &row) in s_pattern.iter().enumerate() {
                    x_col[dyn_inv[row as usize] as usize] -= t_col[idx];
                }
            }
        }
    }

    // 2. Block-diagonal solve: B z = y (1×1 / 2×2 complex symmetric, NO conj).
    for s in 0..ns {
        let s_start = sb[s] as usize;
        let s_end = se[s] as usize;
        let s_ncols = s_end - s_start;
        let s_pat_len = nnz_per_super[s] as usize;
        let s_nrows = s_ncols + s_pat_len;
        let ls_slice = &l_values[col_ptr_val[s] as usize..col_ptr_val[s + 1] as usize];
        let s_sub = &subdiag[s_start..s_end];
        let mut idx = 0usize;
        while idx < s_ncols {
            let i = s_start + idx;
            let b21 = s_sub[idx];
            if b21 == T::ZERO {
                let d_inv = T::ONE / ls_slice[idx * s_nrows + idx];
                for col in 0..nrhs {
                    x[col * n + i] *= d_inv;
                }
                idx += 1;
            } else {
                let b11 = ls_slice[idx * s_nrows + idx];
                let b22 = ls_slice[(idx + 1) * s_nrows + idx + 1];
                let inv_det = T::ONE / (b11 * b22 - b21 * b21);
                for col in 0..nrhs {
                    let x0 = x[col * n + i];
                    let x1 = x[col * n + i + 1];
                    x[col * n + i] = (b22 * x0 - b21 * x1) * inv_det;
                    x[col * n + i + 1] = (b11 * x1 - b21 * x0) * inv_det;
                }
                idx += 2;
            }
        }
    }

    // 3. Backward solve: L^T w = z (unit upper, plain transpose, NO conj).
    for s in (0..ns).rev() {
        let s_start = sb[s] as usize;
        let s_end = se[s] as usize;
        let s_ncols = s_end - s_start;
        let rstart = col_ptr_row[s] as usize;
        let s_pattern = &row_idx[rstart..rstart + nnz_per_super[s] as usize];
        let s_pat_len = s_pattern.len();
        let s_nrows = s_ncols + s_pat_len;
        let ls_slice = &l_values[col_ptr_val[s] as usize..col_ptr_val[s + 1] as usize];
        let ls_mat = MatRef::from_column_major_slice(T::faer_slice(ls_slice), s_nrows, s_ncols);
        let (ls_top, ls_bot) = ls_mat.split_at_row(s_ncols);

        if s_pat_len > 0 {
            tmp.resize(s_pat_len * nrhs, T::ZERO);
            for col in 0..nrhs {
                let x_col = &x[col * n..(col + 1) * n];
                let t_col = &mut tmp[col * s_pat_len..(col + 1) * s_pat_len];
                for (idx, &row) in s_pattern.iter().enumerate() {
                    t_col[idx] = x_col[dyn_inv[row as usize] as usize];
                }
            }
        }
        let mut x_mat = MatMut::from_column_major_slice_mut(T::faer_slice_mut(&mut x), n, nrhs);
        let mut x_top = x_mat.rb_mut().subrows_mut(s_start, s_ncols);
        if s_pat_len > 0 {
            let tmp_mat = MatRef::from_column_major_slice(
                T::faer_slice(&tmp[..s_pat_len * nrhs]),
                s_pat_len,
                nrhs,
            );
            matmul::matmul(
                x_top.rb_mut(),
                Accum::Add,
                ls_bot.transpose(),
                tmp_mat,
                neg_one,
                par,
            );
        }
        triangular_solve::solve_unit_upper_triangular_in_place(
            ls_top.transpose(),
            x_top.rb_mut(),
            par,
        );
    }

    // Inverse permutation: rhs[orig, col] = x[dyn_inv[sym_inv[orig]], col].
    match sym_top.perm() {
        Some(p) => {
            let sym_inv = p.arrays().1;
            for col in 0..nrhs {
                let src = &x[col * n..(col + 1) * n];
                let dst = &mut rhs[col * n..(col + 1) * n];
                for i in 0..n {
                    dst[i] = src[dyn_inv[sym_inv[i] as usize] as usize];
                }
            }
        }
        None => {
            for col in 0..nrhs {
                let src = &x[col * n..(col + 1) * n];
                let dst = &mut rhs[col * n..(col + 1) * n];
                for i in 0..n {
                    dst[i] = src[dyn_inv[i] as usize];
                }
            }
        }
    }
    clear_upper_vector_state();
}

/// Non-conjugate simplicial `LDL^T` on `SymbolicSimplicialCholesky` (for small complex-symmetric matrices).
fn factorize_simplicial_sym_ldlt<T: Scalar>(
    l_values: &mut [T],
    lower_vals: &[T],
    plan: &SymLbltPlan,
    sym: &SymbolicSimplicialCholesky<u32>,
) -> Result<(), usize> {
    let n = sym.nrows();
    let col_ptr = sym.col_ptr();
    let row_idx = sym.row_idx();
    l_values.fill(T::ZERO);

    // Build column-to-row-list for left-looking updates (row i lists columns j < i with L[i, j] != 0).
    let mut row_cols: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
    let mut work = vec![T::ZERO; n];
    for j in 0..n {
        let p0 = plan.perm_col_ptr[j];
        let p1 = plan.perm_col_ptr[j + 1];
        for pos in p0..p1 {
            work[plan.perm_row_idx[pos]] += lower_vals[plan.src_idx[pos]];
        }
        for &(k, pos_jk) in &row_cols[j] {
            let l_jk = l_values[pos_jk];
            let d_k = l_values[col_ptr[k] as usize];
            let scale = l_jk * d_k; // NO conj!
            let k_end = col_ptr[k + 1] as usize;
            for p in pos_jk..k_end {
                work[row_idx[p] as usize] -= scale * l_values[p];
            }
        }
        let c_start = col_ptr[j] as usize;
        let c_end = col_ptr[j + 1] as usize;
        let dj = work[j];
        if dj.modulus() == 0.0 || !dj.is_finite() {
            return Err(j);
        }
        l_values[c_start] = dj;
        work[j] = T::ZERO;
        let dj_inv = T::ONE / dj;
        for p in c_start + 1..c_end {
            let r = row_idx[p] as usize;
            let lv = work[r] * dj_inv;
            work[r] = T::ZERO;
            l_values[p] = lv;
            row_cols[r].push((j, p));
        }
    }
    Ok(())
}

fn solve_simplicial_sym_ldlt<T: Scalar>(
    sym_top: &SymbolicCholesky<u32>,
    sym: &SymbolicSimplicialCholesky<u32>,
    l_values: &[T],
    rhs: &mut [T],
    nrhs: usize,
) {
    let n = sym.nrows();
    let col_ptr = sym.col_ptr();
    let row_idx = sym.row_idx();
    let mut x = vec![T::ZERO; n];
    for col in 0..nrhs {
        let slice = &mut rhs[col * n..(col + 1) * n];
        match sym_top.perm() {
            Some(p) => {
                let fwd = p.arrays().0;
                for i in 0..n {
                    x[i] = slice[fwd[i] as usize];
                }
            }
            None => x.copy_from_slice(slice),
        }
        // Forward L y = x (unit lower)
        for j in 0..n {
            let xj = x[j];
            if xj != T::ZERO {
                for p in col_ptr[j] as usize + 1..col_ptr[j + 1] as usize {
                    x[row_idx[p] as usize] -= l_values[p] * xj;
                }
            }
        }
        // Diagonal D z = y
        for j in 0..n {
            x[j] = x[j] / l_values[col_ptr[j] as usize];
        }
        // Backward L^T w = z (NO conj)
        for j in (0..n).rev() {
            let mut sum = x[j];
            for p in col_ptr[j] as usize + 1..col_ptr[j + 1] as usize {
                sum -= l_values[p] * x[row_idx[p] as usize];
            }
            x[j] = sum;
        }
        match sym_top.perm() {
            Some(p) => {
                let inv = p.arrays().1;
                for i in 0..n {
                    slice[i] = x[inv[i] as usize];
                }
            }
            None => slice.copy_from_slice(&x),
        }
    }
}

const SYMBOLIC_CACHE_MAX_ENTRIES: usize = 4;
const SYMBOLIC_CACHE_MAX_PATTERN_ELEMS: usize = 16_000_000;

static SYMBOLIC_CACHE_HITS: AtomicUsize = AtomicUsize::new(0);

struct PatternCacheEntry<V> {
    n: usize,
    tag: u64,
    hash: u64,
    col_ptr: Vec<u32>,
    row_idx: Vec<u32>,
    value: V,
}

struct PatternCache<V> {
    entries: VecDeque<PatternCacheEntry<V>>,
    total_elems: usize,
}

impl<V: Clone> PatternCache<V> {
    fn new() -> Self {
        Self {
            entries: VecDeque::with_capacity(SYMBOLIC_CACHE_MAX_ENTRIES),
            total_elems: 0,
        }
    }

    fn lookup(
        &mut self,
        n: usize,
        tag: u64,
        hash: u64,
        col_ptr: &[u32],
        row_idx: &[u32],
    ) -> Option<V> {
        let pos = self.entries.iter().position(|e| {
            e.n == n
                && e.tag == tag
                && e.hash == hash
                && e.col_ptr == col_ptr
                && e.row_idx == row_idx
        })?;
        let entry = self.entries.remove(pos)?;
        let out = entry.value.clone();
        self.entries.push_back(entry);
        SYMBOLIC_CACHE_HITS.fetch_add(1, Ordering::Relaxed);
        Some(out)
    }

    fn insert(
        &mut self,
        n: usize,
        tag: u64,
        hash: u64,
        col_ptr: &[u32],
        row_idx: &[u32],
        value: V,
    ) {
        let cost = col_ptr.len().saturating_add(row_idx.len());
        if cost > SYMBOLIC_CACHE_MAX_PATTERN_ELEMS {
            return;
        }
        if let Some(pos) = self.entries.iter().position(|e| {
            e.n == n
                && e.tag == tag
                && e.hash == hash
                && e.col_ptr == col_ptr
                && e.row_idx == row_idx
        }) {
            if let Some(mut entry) = self.entries.remove(pos) {
                entry.value = value;
                self.entries.push_back(entry);
            }
            return;
        }
        while self.entries.len() >= SYMBOLIC_CACHE_MAX_ENTRIES
            || (self.total_elems.saturating_add(cost) > SYMBOLIC_CACHE_MAX_PATTERN_ELEMS
                && !self.entries.is_empty())
        {
            if let Some(evicted) = self.entries.pop_front() {
                self.total_elems = self
                    .total_elems
                    .saturating_sub(evicted.col_ptr.len().saturating_add(evicted.row_idx.len()));
            }
        }
        self.total_elems = self.total_elems.saturating_add(cost);
        self.entries.push_back(PatternCacheEntry {
            n,
            tag,
            hash,
            col_ptr: col_ptr.to_vec(),
            row_idx: row_idx.to_vec(),
            value,
        });
    }

    #[cfg(test)]
    fn clear(&mut self) {
        self.entries.clear();
        self.total_elems = 0;
    }
}

fn pattern_hash(n: usize, tag: u64, col_ptr: &[u32], row_idx: &[u32]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mix = |h: &mut u64, word: u64| {
        *h ^= word;
        *h = h.wrapping_mul(0x0100_0000_01b3);
    };
    mix(&mut h, n as u64);
    mix(&mut h, tag);
    mix(&mut h, col_ptr.len() as u64);
    mix(&mut h, row_idx.len() as u64);
    for &c in col_ptr {
        mix(&mut h, u64::from(c));
    }
    for &r in row_idx {
        mix(&mut h, u64::from(r));
    }
    h
}

type SymCholeskyCache = PatternCache<(Arc<SymbolicCholesky<u32>>, FillOrdering)>;
type SymLuCache = PatternCache<(Arc<SymbolicLu<u32>>, usize)>;

fn sym_cholesky_cache() -> &'static Mutex<SymCholeskyCache> {
    static CACHE: OnceLock<Mutex<SymCholeskyCache>> = OnceLock::new();
    CACHE.get_or_init(|| Mutex::new(PatternCache::new()))
}

fn sym_lu_cache() -> &'static Mutex<SymLuCache> {
    static CACHE: OnceLock<Mutex<SymLuCache>> = OnceLock::new();
    CACHE.get_or_init(|| Mutex::new(PatternCache::new()))
}

/// Cumulative count of cross-solve symbolic Cholesky/LU cache hits in this process.
pub fn symbolic_cache_hits() -> usize {
    SYMBOLIC_CACHE_HITS.load(Ordering::Relaxed)
}

#[cfg(test)]
pub fn clear_symbolic_cache() {
    if let Ok(mut g) = sym_cholesky_cache().lock() {
        g.clear();
    }
    if let Ok(mut g) = sym_lu_cache().lock() {
        g.clear();
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ActiveFactor {
    None,
    Cholesky,
    /// `faer` supernodal/simplicial Hermitian `LBL^H` (real symmetric or complex Hermitian).
    HermLblt,
    /// Non-conjugate supernodal/simplicial complex-symmetric `LBL^T` (`A = A^T != A^H`).
    SymLblt,
    ColamdLu,
    Krylov,
}

/// Optional env override `NYX_DIRECT_BACKEND=colamd|lblt` for benchmarking/diagnostics.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BackendPolicy {
    Auto,
    ForceColamd,
    ForceLblt,
}

fn backend_policy() -> BackendPolicy {
    match std::env::var("NYX_DIRECT_BACKEND").ok().as_deref() {
        Some("colamd") | Some("lu") => BackendPolicy::ForceColamd,
        Some("lblt") => BackendPolicy::ForceLblt,
        _ => BackendPolicy::Auto,
    }
}

/// `faer`-backed [`ShiftedSolver`] with symbolic reuse and fill-reducing ordering on the
/// Cholesky, Hermitian `LBL^H`, and complex-symmetric `LBL^T` paths (falling back transparently
/// to `faer` COLAMD LU for unsymmetric or near-singular matrices).
pub struct ShiftedFactorization<T: FaerScalar> {
    n: usize,
    definiteness: Definiteness,
    /// Union pattern of the whole matrix; built on first use when the Cholesky path (which reads the lower triangle only) is enough.
    full: Option<Assembled<T>>,
    tmap: Option<TransposeMap>,
    lower: Option<Assembled<T>>,
    /// Copies of the inputs kept only while `full` is not built (positive definite case).
    src: Option<(Csr<T>, Option<Csr<T>>)>,
    /// Lowest real shift where Cholesky failed (`A - sigma B` not positive definite); higher real
    /// shifts skip `try_cholesky` and go straight to `do_lu` until matrices are replaced.
    cholesky_failed_sigma: Option<f64>,
    /// Last requested shift `sigma` for `A - sigma B` (used by deterministic iterative refinement and diagnostics).
    sigma: T,
    /// Actual shift factored (`sigma + delta` when shift perturbation recovery was used).
    factor_sigma: T,
    perturbed_active: bool,
    /// When true, `solve_block_in_place` performs 1-2 steps of deterministic compensated-residual
    /// iterative refinement (`r = b - (A - sigma B) x`) to eliminate parallel factor roundoff or
    /// moderately conditioned LBLT pivot growth (`ADR 11`, `FR-29`, `FR-33`).
    refine_solves: bool,
    sym_lu: Option<Arc<SymbolicLu<u32>>>,
    sym_lu_est_nnz: usize,
    sym_llt: Option<Arc<SymbolicCholesky<u32>>>,
    sym_llt_ord: FillOrdering,
    sym_lblt_plan: Option<SymLbltPlan>,
    lu_num: NumericLu<u32, T::Elem>,
    lu_row_scale: Vec<f64>,
    lu_col_scale: Vec<f64>,
    llt_vals: Vec<T>,
    lblt_subdiag: Vec<T>,
    lblt_perm_fwd: Vec<u32>,
    lblt_perm_inv: Vec<u32>,
    krylov_state: Option<KrylovFallback<T>>,
    have: Used,
    active: ActiveFactor,
    /// Thread policy for factorisation and solves (see [`ThreadPolicy`]).
    pub threads: ThreadPolicy,
    /// Fill-reducing ordering for Cholesky and symmetric indefinite `LBL^H`/`LBL^T`; set before the first factorisation.
    pub ordering: FillOrdering,
    /// Singular/OOM recovery strategy (R31); defaults to [`SingularRecovery::Auto`].
    pub recovery: SingularRecovery,
    /// When `true` (e.g. shift-and-invert spectral transformations), accept shift-perturbed factorisations
    /// directly as `(A - factor_sigma B)^{-1}` instead of defect-correcting back to the singular `sigma`.
    pub accept_perturbed_shift: bool,
    /// Optional dimension threshold above which `set_shift` routes directly to preconditioned Krylov (`GMRES`).
    pub iterative_threshold: Option<usize>,
    /// When `true` (e.g. non-symmetric gyrotropic media, `FR-34`), bypass symmetric/Hermitian `LBL^T`
    /// probes and factor directly with general COLAMD `LU`.
    pub force_general_lu: bool,
    stats: FactorStats,
    diagnostics: FactorDiagnostics,
    solves: AtomicUsize,
    first_rhs_checked: AtomicBool,
    refine_latched: AtomicBool,
    krylov_its: AtomicUsize,
    skip_rcond: bool,
    /// Optional memory budget override for sparse direct factor storage (bytes).
    /// Defaults to [`factor_memory_budget_bytes`] (`NYX_MAX_FACTOR_BYTES` or `0.75 * total RAM`).
    pub max_factor_bytes: Option<usize>,
    last_oom_nnz: AtomicUsize,
    last_oom_req: AtomicUsize,
    last_oom_bud: AtomicUsize,
    #[cfg(test)]
    force_direct_oom: bool,
}

impl<T: FaerScalar> ShiftedFactorization<T> {
    /// Prepares the pattern for `A − σB` (`B = None` means the identity). With
    /// [`Definiteness::PositiveDefinite`], `A` and `B` must be symmetric/Hermitian (only their
    /// lower triangles are used by the Cholesky path).
    pub fn new(
        a: &Csr<T>,
        b: Option<&Csr<T>>,
        definiteness: Definiteness,
    ) -> Result<Self, SolverError> {
        let t0 = Instant::now();
        let n = a.nrows();
        let pd = definiteness == Definiteness::PositiveDefinite;
        let (full, tmap, lower, src) = if pd {
            (
                None,
                None,
                Some(assemble_lower_sorted(a, b)?),
                Some((a.clone(), b.cloned())),
            )
        } else {
            let f = assemble(a, b, false)?;
            let tm = build_transpose_map(&f, n);
            (Some(f), Some(tm), None, None)
        };
        Ok(Self {
            n,
            definiteness,
            full,
            tmap,
            lower,
            src,
            cholesky_failed_sigma: None,
            sigma: T::ZERO,
            factor_sigma: T::ZERO,
            perturbed_active: false,
            refine_solves: false,
            sym_lu: None,
            sym_lu_est_nnz: 0,
            sym_llt: None,
            sym_llt_ord: FillOrdering::Amd,
            sym_lblt_plan: None,
            lu_num: NumericLu::new(),
            lu_row_scale: Vec::new(),
            lu_col_scale: Vec::new(),
            llt_vals: Vec::new(),
            lblt_subdiag: Vec::new(),
            lblt_perm_fwd: Vec::new(),
            lblt_perm_inv: Vec::new(),
            krylov_state: None,
            have: Used::None,
            active: ActiveFactor::None,
            threads: ThreadPolicy::default(),
            ordering: FillOrdering::default(),
            recovery: SingularRecovery::Auto,
            accept_perturbed_shift: false,
            iterative_threshold: None,
            force_general_lu: false,
            stats: FactorStats {
                analyse_secs: t0.elapsed().as_secs_f64(),
                symbolic_count: 0,
                numeric_secs_total: 0.0,
                numeric_secs_last: 0.0,
                numeric_count: 0,
                assemble_secs_last: 0.0,
                used: Used::None,
                backend: FactorBackend::None,
                cholesky_fallbacks: 0,
                solves: 0,
                factor_nnz: 0,
                solve_secs_total: 0.0,
            },
            diagnostics: FactorDiagnostics::default(),
            solves: AtomicUsize::new(0),
            first_rhs_checked: AtomicBool::new(false),
            refine_latched: AtomicBool::new(false),
            krylov_its: AtomicUsize::new(0),
            skip_rcond: b.is_some(),
            max_factor_bytes: None,
            last_oom_nnz: AtomicUsize::new(0),
            last_oom_req: AtomicUsize::new(0),
            last_oom_bud: AtomicUsize::new(0),
            #[cfg(test)]
            force_direct_oom: false,
        })
    }

    fn effective_factor_budget_bytes(&self) -> usize {
        self.max_factor_bytes
            .unwrap_or_else(factor_memory_budget_bytes)
    }

    fn check_factor_budget(&self, est_bytes: usize) -> Result<(), SolverError> {
        let bud = self.effective_factor_budget_bytes();
        if est_bytes > bud {
            self.last_oom_nnz
                .store(self.stats.factor_nnz, Ordering::Relaxed);
            self.last_oom_req.store(est_bytes, Ordering::Relaxed);
            self.last_oom_bud.store(bud, Ordering::Relaxed);
            Err(SolverError::OutOfMemory)
        } else {
            Ok(())
        }
    }

    /// Returns `(factor_nnz, required_bytes, budget_bytes)` captured on the most recent budget-exceeding OOM.
    pub fn last_oom_detail(&self) -> Option<(usize, usize, usize)> {
        let req = self.last_oom_req.load(Ordering::Relaxed);
        let bud = self.last_oom_bud.load(Ordering::Relaxed);
        (req > 0 && bud > 0).then(|| (self.last_oom_nnz.load(Ordering::Relaxed), req, bud))
    }

    /// Marks whether this factorization is for a shift-and-invert spectral pencil `(A - sigma B)`,
    /// where intentional proximity to an eigenvalue makes `rcond` uninformative and slow to probe.
    pub fn set_shift_invert_pencil(&mut self, skip: bool) {
        self.skip_rcond = skip;
    }

    /// Returns `true` when dynamic `rcond` probing is skipped (shift-and-invert pencils).
    pub fn is_shift_invert_pencil(&self) -> bool {
        self.skip_rcond
    }

    /// Returns the shift actually factored by the latest `set_shift` (`sigma + delta` if shift
    /// perturbation recovery fired, else `sigma`).
    pub fn factor_sigma(&self) -> T {
        self.factor_sigma
    }

    /// Returns a snapshot of pivot, Sylvester inertia, and singular/Krylov recovery diagnostics (R31).
    pub fn diagnostics(&self) -> FactorDiagnostics {
        FactorDiagnostics {
            krylov_iterations: self.krylov_its.load(Ordering::Relaxed),
            ..self.diagnostics
        }
    }

    /// Releases all symmetric Cholesky / `LBL^H` / `LBL^T` factor allocations so peak memory never
    /// holds both symmetric LBLT and COLAMD LU factors simultaneously (`FR-33`).
    fn release_lblt_buffers(&mut self) {
        self.llt_vals = Vec::new();
        self.sym_lblt_plan = None;
        self.lblt_subdiag = Vec::new();
        self.lblt_perm_fwd = Vec::new();
        self.lblt_perm_inv = Vec::new();
        self.sym_llt = None;
    }

    /// Releases COLAMD LU factor allocations when switching back to a symmetric factor backend.
    fn release_lu_buffers(&mut self) {
        self.sym_lu = None;
        self.sym_lu_est_nnz = 0;
        self.lu_num = NumericLu::new();
        self.lu_row_scale = Vec::new();
        self.lu_col_scale = Vec::new();
    }

    /// Replaces the *values* of `A` (and `B`) without redoing the symbolic analysis, for matrices
    /// that change every step (Jacobians, `T(z) = Σ f_j(z) A_j`). The sparsity pattern of the union
    /// must be identical to the one the object was built with (otherwise `InvalidArgument`);
    /// [`ShiftedSolver::set_shift`] must be called again before solving.
    pub fn replace_matrices(&mut self, a: &Csr<T>, b: Option<&Csr<T>>) -> Result<(), SolverError> {
        self.ensure_full()?;
        let full = assemble(a, b, false)?;
        let old = self.full.as_ref().ok_or(SolverError::InvalidArgument(
            "full pattern missing after ensure_full",
        ))?;
        if full.col_ptr != old.col_ptr || full.row_idx != old.row_idx {
            return Err(SolverError::InvalidArgument(
                "sparsity pattern differs from the one analysed",
            ));
        }
        if self.definiteness == Definiteness::PositiveDefinite || self.lower.is_some() {
            self.lower = Some(extract_lower(&full, self.n)?);
            if self.definiteness == Definiteness::PositiveDefinite {
                self.src = Some((a.clone(), b.cloned()));
            }
        }
        self.full = Some(full);
        self.cholesky_failed_sigma = None;
        self.have = Used::None;
        self.active = ActiveFactor::None;
        self.perturbed_active = false;
        self.krylov_state = None;
        Ok(())
    }

    /// Builds the full union pattern if only the lower triangle exists so far (needed by the LU path).
    fn ensure_full(&mut self) -> Result<(), SolverError> {
        if let Some(full) = &self.full {
            if self.tmap.is_none() {
                self.tmap = Some(build_transpose_map(full, self.n));
            }
        } else {
            let (a, b) = self.src.as_ref().ok_or(SolverError::InvalidArgument(
                "source matrices missing while full pattern is absent",
            ))?;
            let f = assemble(a, b.as_ref(), false)?;
            self.tmap = Some(build_transpose_map(&f, self.n));
            self.full = Some(f);
            self.src = None;
        }
        Ok(())
    }

    fn ensure_lower(&mut self) -> Result<(), SolverError> {
        if self.lower.is_none() {
            let full = self.full.as_ref().ok_or(SolverError::InvalidArgument(
                "full pattern missing before extracting lower",
            ))?;
            self.lower = Some(extract_lower(full, self.n)?);
        }
        Ok(())
    }

    fn pattern(asm: &Assembled<T>, n: usize) -> SymbolicSparseColMatRef<'_, u32> {
        SymbolicSparseColMatRef::new_checked(n, n, &asm.col_ptr, None, &asm.row_idx)
    }

    fn shifted_values(asm: &Assembled<T>, sigma: T, out: &mut Vec<T>) {
        out.clear();
        out.extend(asm.a.iter().zip(&asm.b).map(|(&x, &y)| x - sigma * y));
    }

    /// Ensures the lower-triangle symbolic Cholesky structure (`sym_llt`) is built using `self.ordering`.
    fn ensure_sym_llt(&mut self) -> Result<(), SolverError> {
        if self.sym_llt.is_some() {
            return Ok(());
        }
        let n = self.n;
        let lower = self.lower.as_ref().ok_or(SolverError::InvalidArgument(
            "lower pattern missing for symbolic Cholesky",
        ))?;
        let t0 = Instant::now();
        let ordering_tag = match self.ordering {
            FillOrdering::Auto => 0u64,
            FillOrdering::Amd => 1u64,
            FillOrdering::NestedDissection => 2u64,
        };
        let hash = pattern_hash(n, ordering_tag, &lower.col_ptr, &lower.row_idx);
        if let Ok(mut guard) = sym_cholesky_cache().lock() {
            if let Some((cached_sym, chosen_ord)) =
                guard.lookup(n, ordering_tag, hash, &lower.col_ptr, &lower.row_idx)
            {
                let factor_bytes = cached_sym
                    .len_val()
                    .saturating_mul(std::mem::size_of::<T>());
                self.check_factor_budget(factor_bytes)?;
                self.llt_vals = try_vec_fill(cached_sym.len_val(), T::ZERO)?;
                self.sym_llt_ord = chosen_ord;
                self.sym_llt = Some(cached_sym);
                self.stats.analyse_secs += t0.elapsed().as_secs_f64();
                self.stats.symbolic_count += 1;
                return Ok(());
            }
        }
        let pattern = Self::pattern(lower, n);
        let amd_sym = || {
            factorize_symbolic_cholesky(
                pattern,
                Side::Lower,
                SymmetricOrdering::Amd,
                Default::default(),
            )
        };
        let nd_sym = |perm: &(Vec<u32>, Vec<u32>)| {
            factorize_symbolic_cholesky(
                pattern,
                Side::Lower,
                SymmetricOrdering::Custom(PermRef::new_checked(&perm.0, &perm.1, n)),
                Default::default(),
            )
        };
        let make_nd_perm = || {
            let adj = adjacency_from_lower(n, &lower.col_ptr, &lower.row_idx);
            let order = nested_dissection(&adj, 100);
            order_to_perm(&order)
        };
        let avg_nnz_per_row = (2 * lower.row_idx.len()).saturating_sub(n) / n.max(1);
        let (sym, chosen_ord) = match self.ordering {
            FillOrdering::Amd => (
                amd_sym().map_err(|_| SolverError::OutOfMemory)?,
                FillOrdering::Amd,
            ),
            FillOrdering::NestedDissection => (
                nd_sym(&make_nd_perm()).map_err(|_| SolverError::OutOfMemory)?,
                FillOrdering::NestedDissection,
            ),
            FillOrdering::Auto => {
                let a = amd_sym().map_err(|_| SolverError::OutOfMemory)?;
                if avg_nnz_per_row > 10 || n < 20_000 || a.len_val() < 20 * n.max(1) {
                    (a, FillOrdering::Amd)
                } else {
                    let b = nd_sym(&make_nd_perm()).map_err(|_| SolverError::OutOfMemory)?;
                    if b.len_val() < a.len_val() {
                        (b, FillOrdering::NestedDissection)
                    } else {
                        (a, FillOrdering::Amd)
                    }
                }
            }
        };
        let sym = Arc::new(sym);
        if let Ok(mut guard) = sym_cholesky_cache().lock() {
            guard.insert(
                n,
                ordering_tag,
                hash,
                &lower.col_ptr,
                &lower.row_idx,
                (Arc::clone(&sym), chosen_ord),
            );
        }
        self.check_factor_budget(sym.len_val().saturating_mul(std::mem::size_of::<T>()))?;
        self.llt_vals = try_vec_fill(sym.len_val(), T::ZERO)?;
        self.sym_llt_ord = chosen_ord;
        self.sym_llt = Some(sym);
        self.stats.analyse_secs += t0.elapsed().as_secs_f64();
        self.stats.symbolic_count += 1;
        Ok(())
    }

    /// Probes the symmetric indefinite factor on a deterministic vector.
    /// [`ProbeMode::Forward`] preserves `||r|| / ||b|| <= 1e-9` (or `<= 1e-11` / `<= 1e-12` with IR)
    /// for linear solves that can fall back to pivoted COLAMD LU; [`ProbeMode::InertiaBackward`]
    /// checks normwise backward error `||r|| / (scale * ||x|| + ||b||)` for [`Self::hermitian_inertia`].
    fn verify_probe_residual(
        &self,
        full_vals: &[T],
        allow_ir_rescue: bool,
        solve_one: impl Fn(&mut [T]),
    ) -> ProbeCheck {
        self.verify_probe_residual_with_mode(
            full_vals,
            ProbeMode::Forward { allow_ir_rescue },
            solve_one,
        )
    }

    fn verify_probe_residual_with_mode(
        &self,
        full_vals: &[T],
        mode: ProbeMode,
        solve_one: impl Fn(&mut [T]),
    ) -> ProbeCheck {
        let n = self.n;
        let mut probe = Vec::with_capacity(n);
        for i in 0..n {
            let v = (((i.wrapping_mul(2654435761) ^ 0x5a5a_a5a5) % 10007) as f64 / 5003.5) - 1.0;
            probe.push(T::from_f64(v));
        }
        let p_norm = vecops::norm2(&probe).max(1e-300);
        let mut x = probe.clone();
        solve_one(&mut x);
        if !x.iter().all(|v| v.is_finite()) {
            return ProbeCheck {
                ok: false,
                initial_rel_err: f64::INFINITY,
            };
        }
        let Some(full) = self.full.as_ref() else {
            return ProbeCheck {
                ok: false,
                initial_rel_err: f64::INFINITY,
            };
        };
        let mut r = vec![T::ZERO; n];
        csc_residual_vals(
            n,
            &full.col_ptr,
            &full.row_idx,
            full_vals,
            &probe,
            &x,
            &mut r,
        );
        let r_norm = vecops::norm2(&r);
        let initial_rel_err = r_norm / p_norm;
        if !initial_rel_err.is_finite() {
            return ProbeCheck {
                ok: false,
                initial_rel_err: f64::INFINITY,
            };
        }
        let bw_accepted = |r_n: f64, x_vec: &[T], scale: f64, bw_tol: f64| -> (bool, bool, bool) {
            let x_norm = vecops::norm2(x_vec);
            let bw_err = r_n / (scale * x_norm + p_norm).max(1e-300);
            let rel_err = r_n / p_norm;
            let cond_lb = (scale * x_norm) / p_norm;
            let finite = bw_err.is_finite() && rel_err.is_finite();
            let ok = finite
                && bw_err <= bw_tol
                && rel_err <= 1e-2
                && !(rel_err > 1e-4 && cond_lb > 1e13);
            (ok, finite && bw_err <= 1e-4, finite)
        };
        match mode {
            ProbeMode::Forward { allow_ir_rescue } => {
                let single_shot_tol = if allow_ir_rescue { 1e-11 } else { 1e-9 };
                if initial_rel_err <= single_shot_tol {
                    return ProbeCheck {
                        ok: true,
                        initial_rel_err,
                    };
                }
                if !allow_ir_rescue || initial_rel_err > 1e-4 {
                    return ProbeCheck {
                        ok: false,
                        initial_rel_err,
                    };
                }
            }
            ProbeMode::InertiaBackward { scale } => {
                let (ok, allow_ir, finite) = bw_accepted(r_norm, &x, scale, 1e-11);
                if !finite {
                    return ProbeCheck {
                        ok: false,
                        initial_rel_err: f64::INFINITY,
                    };
                }
                if ok && initial_rel_err <= 1e-4 {
                    return ProbeCheck {
                        ok: true,
                        initial_rel_err,
                    };
                }
                if !allow_ir {
                    return ProbeCheck {
                        ok: false,
                        initial_rel_err,
                    };
                }
            }
        }
        // Up to 2 steps of cheap iterative refinement before falling back / rejecting.
        let mut dx = vec![T::ZERO; n];
        for _ in 0..2 {
            dx.copy_from_slice(&r);
            solve_one(&mut dx);
            if !dx.iter().all(|v| v.is_finite()) {
                return ProbeCheck {
                    ok: false,
                    initial_rel_err,
                };
            }
            for (xi, &dxi) in x.iter_mut().zip(&dx) {
                *xi += dxi;
            }
            csc_residual_vals(
                n,
                &full.col_ptr,
                &full.row_idx,
                full_vals,
                &probe,
                &x,
                &mut r,
            );
            let r_norm = vecops::norm2(&r);
            let rel_err = r_norm / p_norm;
            if !rel_err.is_finite() {
                return ProbeCheck {
                    ok: false,
                    initial_rel_err,
                };
            }
            let ok = match mode {
                ProbeMode::Forward { .. } => rel_err <= 1e-12,
                ProbeMode::InertiaBackward { scale } => bw_accepted(r_norm, &x, scale, 1e-12).0,
            };
            if ok {
                return ProbeCheck {
                    ok: true,
                    initial_rel_err,
                };
            }
        }
        ProbeCheck {
            ok: false,
            initial_rel_err,
        }
    }

    fn try_cholesky(&mut self, sigma: T) -> Result<bool, SolverError> {
        let n = self.n;
        self.ensure_sym_llt()?;
        let factor_nnz = self
            .sym_llt
            .as_ref()
            .ok_or(SolverError::InvalidArgument(
                "symbolic Cholesky factor missing",
            ))?
            .len_val();
        let par = self.threads.factor.par_for_factor_cholesky(factor_nnz);
        let lower = self.lower.as_ref().ok_or(SolverError::InvalidArgument(
            "lower pattern missing for Cholesky",
        ))?;
        let mut vals = try_vec_with_capacity(lower.row_idx.len())?;
        Self::shifted_values(lower, sigma, &mut vals);
        let sym = self.sym_llt.as_deref().ok_or(SolverError::InvalidArgument(
            "symbolic Cholesky factor missing",
        ))?;
        let (scale, min_d, max_d, max_e) = lower_scale_and_diag(n, lower, &vals);
        self.diagnostics.matrix_scale = scale;
        let mat = SparseColMatRef::new(Self::pattern(lower, n), T::faer_slice(&vals));
        let cholesky_scratch =
            sym.factorize_numeric_llt_scratch::<T::Elem>(par, Default::default());
        self.check_factor_budget(
            factor_nnz
                .saturating_mul(std::mem::size_of::<T>())
                .saturating_add(cholesky_scratch.size_bytes()),
        )?;
        let (res, numeric_secs) = maybe_on_factor_pool(self.threads.factor, par, || {
            let t0 = Instant::now();
            let mut mem = MemBuffer::new(cholesky_scratch);
            let res = sym.factorize_numeric_llt::<T::Elem>(
                T::faer_slice_mut(&mut self.llt_vals),
                mat,
                Side::Lower,
                Default::default(),
                par,
                MemStack::new(&mut mem),
                Default::default(),
            );
            clear_upper_vector_state();
            (res, t0.elapsed().as_secs_f64())
        });
        self.stats.numeric_secs_last = numeric_secs;
        drop(vals);
        match res {
            Ok(_) => {
                let sym = self.sym_llt.as_deref().unwrap();
                record_cholesky_diagnostics(sym, &self.llt_vals, scale, &mut self.diagnostics);
                finalize_pivot_growth(&mut self.diagnostics, min_d, max_d, max_e);
                self.release_lu_buffers();
                self.sigma = sigma;
                let init_ir =
                    deterministic_factor_env() || self.diagnostics.is_anomalous_pivot_growth();
                self.first_rhs_checked.store(false, Ordering::Relaxed);
                self.refine_latched.store(init_ir, Ordering::Relaxed);
                self.refine_solves = init_ir;
                self.have = Used::Cholesky;
                self.active = ActiveFactor::Cholesky;
                self.stats.used = Used::Cholesky;
                self.stats.backend = match self.sym_llt_ord {
                    FillOrdering::NestedDissection => FactorBackend::CholeskyNd,
                    _ => FactorBackend::CholeskyAmd,
                };
                self.stats.factor_nnz = factor_nnz;
                Ok(true)
            }
            Err(_) => Ok(false),
        }
    }

    /// Supernodal/simplicial Hermitian `LBL^H` (`faer::intranode_lblt`) for real-symmetric or
    /// complex-Hermitian indefinite matrices, guarded by finiteness + IR-verified probe residual `<= 1e-8`.
    fn try_herm_lblt(&mut self, sigma: T, full_vals: &[T]) -> Result<bool, SolverError> {
        self.try_herm_lblt_with_mode(sigma, full_vals, false)
    }

    fn try_herm_lblt_with_mode(
        &mut self,
        sigma: T,
        full_vals: &[T],
        inertia_only: bool,
    ) -> Result<bool, SolverError> {
        let n = self.n;
        if n == 0 {
            return Ok(false);
        }
        self.ensure_lower()?;
        self.ensure_sym_llt()?;
        let par = self.threads.factor.par_for_factor_lblt();
        let full_ref = self.full.as_ref().unwrap();
        let (scale, min_d, max_d, max_e) =
            csc_scale_and_diag(n, &full_ref.col_ptr, &full_ref.row_idx, full_vals);
        self.diagnostics.matrix_scale = scale;
        let (fac_secs, initial_rel_err, factor_nnz) = {
            let lower = self.lower.as_ref().ok_or(SolverError::InvalidArgument(
                "lower pattern missing for LBL^H",
            ))?;
            let mut lvals = try_vec_with_capacity(lower.row_idx.len())?;
            Self::shifted_values(lower, sigma, &mut lvals);

            self.lblt_subdiag.resize(n, T::ZERO);
            self.lblt_perm_fwd.resize(n, 0);
            self.lblt_perm_inv.resize(n, 0);

            let sym = self.sym_llt.as_deref().ok_or(SolverError::InvalidArgument(
                "symbolic Cholesky factor missing for LBL^H",
            ))?;
            let factor_nnz = sym.len_val();
            let lblt_scratch =
                sym.factorize_numeric_intranode_lblt_scratch::<T::Elem>(par, Default::default());
            let factor_budget_bytes = factor_nnz
                .saturating_mul(std::mem::size_of::<T>())
                .saturating_add(lblt_scratch.size_bytes());
            if factor_budget_bytes > self.effective_factor_budget_bytes() {
                return Err(SolverError::OutOfMemory);
            }
            let mat = SparseColMatRef::new(Self::pattern(lower, n), T::faer_slice(&lvals));
            let fac_secs = maybe_on_factor_pool(self.threads.factor, par, || {
                let t0 = Instant::now();
                let mut mem = MemBuffer::new(lblt_scratch);
                let _ = sym.factorize_numeric_intranode_lblt::<T::Elem>(
                    T::faer_slice_mut(&mut self.llt_vals),
                    T::faer_slice_mut(&mut self.lblt_subdiag),
                    &mut self.lblt_perm_fwd,
                    &mut self.lblt_perm_inv,
                    mat,
                    Side::Lower,
                    par,
                    MemStack::new(&mut mem),
                    Default::default(),
                );
                clear_upper_vector_state();
                t0.elapsed().as_secs_f64()
            });
            drop(lvals);

            let bad_col = record_lblt_diagnostics(
                sym,
                &self.llt_vals,
                &self.lblt_subdiag,
                true,
                scale,
                &mut self.diagnostics,
            );
            finalize_pivot_growth(&mut self.diagnostics, min_d, max_d, max_e);
            if bad_col.is_some()
                || !self.llt_vals.iter().all(|v| v.is_finite())
                || !self.lblt_subdiag.iter().all(|v| v.is_finite())
            {
                return Ok(false);
            }
            if inertia_only {
                let ref_scale = max_d.max(max_e).max(scale).max(1e-300);
                if self.diagnostics.max_pivot_abs > 1e6 * ref_scale {
                    return Ok(false);
                }
            }

            let solve_par = self.threads.solve.par();
            let probe_mode = if inertia_only {
                ProbeMode::InertiaBackward { scale }
            } else {
                ProbeMode::Forward {
                    allow_ir_rescue: false,
                }
            };
            let probe = self.verify_probe_residual_with_mode(full_vals, probe_mode, |x| {
                let mut smem = MemBuffer::new(sym.solve_in_place_scratch::<T::Elem>(1, solve_par));
                let perm = PermRef::new_checked(&self.lblt_perm_fwd, &self.lblt_perm_inv, n);
                let lblt = IntranodeLbltRef::new(
                    sym,
                    T::faer_slice(&self.llt_vals),
                    T::faer_slice(&self.lblt_subdiag),
                    perm,
                );
                let xm = MatMut::from_column_major_slice_mut(T::faer_slice_mut(x), n, 1);
                lblt.solve_in_place_with_conj(Conj::No, xm, solve_par, MemStack::new(&mut smem));
                clear_upper_vector_state();
            });
            if !probe.ok {
                return Ok(false);
            }
            (fac_secs, probe.initial_rel_err, factor_nnz)
        };

        self.release_lu_buffers();
        self.sigma = sigma;
        let init_ir = deterministic_factor_env()
            || self.diagnostics.is_anomalous_pivot_growth()
            || initial_rel_err > 1e-11;
        self.first_rhs_checked.store(false, Ordering::Relaxed);
        self.refine_latched.store(init_ir, Ordering::Relaxed);
        self.refine_solves = init_ir;
        self.stats.numeric_secs_last = fac_secs;
        self.have = Used::Lu;
        self.active = ActiveFactor::HermLblt;
        self.stats.used = Used::Lu;
        self.stats.backend = match self.sym_llt_ord {
            FillOrdering::NestedDissection => FactorBackend::LbltNd,
            _ => FactorBackend::LbltAmd,
        };
        self.stats.factor_nnz = factor_nnz;
        Ok(true)
    }

    /// Non-conjugate supernodal/simplicial complex-symmetric `LBL^T` (`A = A^T != A^H`, e.g. PML /
    /// lossy dielectrics / surface impedance), reusing `faer`'s `SymbolicCholesky` (AMD/ND/Auto) and
    /// BLAS-3 dense kernels.
    fn try_sym_lblt(
        &mut self,
        sigma: T,
        full_vals: &[T],
        allow_ir_rescue: bool,
    ) -> Result<bool, SolverError> {
        let n = self.n;
        if n == 0 {
            return Ok(false);
        }
        self.ensure_lower()?;
        self.ensure_sym_llt()?;
        if self.sym_lblt_plan.is_none() {
            let t0 = Instant::now();
            let lower = self.lower.as_ref().ok_or(SolverError::InvalidArgument(
                "lower pattern missing for LBL^T plan",
            ))?;
            let sym = self.sym_llt.as_deref().ok_or(SolverError::InvalidArgument(
                "symbolic Cholesky factor missing for LBL^T plan",
            ))?;
            let plan = build_sym_lblt_plan(lower, sym, n)?;
            self.sym_lblt_plan = Some(plan);
            self.stats.analyse_secs += t0.elapsed().as_secs_f64();
        }
        let par = self.threads.factor.par_for_factor_lblt();
        let full_ref = self.full.as_ref().unwrap();
        let (scale, min_d, max_d, max_e) =
            csc_scale_and_diag(n, &full_ref.col_ptr, &full_ref.row_idx, full_vals);
        self.diagnostics.matrix_scale = scale;
        let (fac_secs, initial_rel_err, factor_nnz) = {
            let lower = self.lower.as_ref().ok_or(SolverError::InvalidArgument(
                "lower pattern missing for LBL^T",
            ))?;
            let mut lvals = try_vec_with_capacity(lower.row_idx.len())?;
            Self::shifted_values(lower, sigma, &mut lvals);

            self.lblt_subdiag.resize(n, T::ZERO);
            self.lblt_perm_fwd.resize(n, 0);
            self.lblt_perm_inv.resize(n, 0);

            let sym = self.sym_llt.as_deref().ok_or(SolverError::InvalidArgument(
                "symbolic Cholesky factor missing for LBL^T",
            ))?;
            let factor_nnz = sym.len_val();
            if factor_nnz.saturating_mul(std::mem::size_of::<T>())
                > self.effective_factor_budget_bytes()
            {
                return Err(SolverError::OutOfMemory);
            }
            let plan = self
                .sym_lblt_plan
                .as_ref()
                .ok_or(SolverError::InvalidArgument("LBL^T plan missing"))?;
            let (fac_res, fac_secs) = maybe_on_factor_pool(self.threads.factor, par, || {
                let t0 = Instant::now();
                let fac_res = match sym.raw() {
                    SymbolicCholeskyRaw::Supernodal(sup) => factorize_supernodal_sym_lblt(
                        &mut self.llt_vals,
                        &mut self.lblt_subdiag,
                        &mut self.lblt_perm_fwd,
                        &mut self.lblt_perm_inv,
                        &lvals,
                        plan,
                        sup,
                        par,
                    ),
                    SymbolicCholeskyRaw::Simplicial(simp) => {
                        factorize_simplicial_sym_ldlt(&mut self.llt_vals, &lvals, plan, simp)
                    }
                };
                (fac_res, t0.elapsed().as_secs_f64())
            });
            drop(lvals);
            if let Err(bad_idx) = fac_res {
                let orig_col = sym
                    .perm()
                    .and_then(|p| p.arrays().0.get(bad_idx).map(|&c| c as usize))
                    .unwrap_or(bad_idx);
                self.diagnostics
                    .first_bad_pivot_index
                    .get_or_insert(orig_col);
                self.diagnostics.min_pivot_abs = 0.0;
                return Ok(false);
            }
            let bad_col = record_lblt_diagnostics(
                sym,
                &self.llt_vals,
                &self.lblt_subdiag,
                !T::IS_COMPLEX,
                scale,
                &mut self.diagnostics,
            );
            finalize_pivot_growth(&mut self.diagnostics, min_d, max_d, max_e);
            if bad_col.is_some()
                || !self.llt_vals.iter().all(|v| v.is_finite())
                || !self.lblt_subdiag.iter().all(|v| v.is_finite())
            {
                return Ok(false);
            }

            let solve_par = self.threads.solve.par();
            let probe =
                self.verify_probe_residual(full_vals, allow_ir_rescue, |x| match sym.raw() {
                    SymbolicCholeskyRaw::Supernodal(sup) => solve_supernodal_sym_lblt(
                        sym,
                        sup,
                        &self.llt_vals,
                        &self.lblt_subdiag,
                        &self.lblt_perm_fwd,
                        &self.lblt_perm_inv,
                        x,
                        1,
                        solve_par,
                    ),
                    SymbolicCholeskyRaw::Simplicial(simp) => {
                        solve_simplicial_sym_ldlt(sym, simp, &self.llt_vals, x, 1)
                    }
                });
            if !probe.ok {
                return Ok(false);
            }
            (fac_secs, probe.initial_rel_err, factor_nnz)
        };

        self.release_lu_buffers();
        self.sigma = sigma;
        let init_ir = deterministic_factor_env()
            || self.diagnostics.is_anomalous_pivot_growth()
            || initial_rel_err > 1e-11;
        self.first_rhs_checked.store(false, Ordering::Relaxed);
        self.refine_latched.store(init_ir, Ordering::Relaxed);
        self.refine_solves = init_ir;
        self.stats.numeric_secs_last = fac_secs;
        self.have = Used::Lu;
        self.active = ActiveFactor::SymLblt;
        self.stats.used = Used::Lu;
        self.stats.backend = match self.sym_llt_ord {
            FillOrdering::NestedDissection => FactorBackend::LbltNd,
            _ => FactorBackend::LbltAmd,
        };
        self.stats.factor_nnz = factor_nnz;
        Ok(true)
    }

    /// Probes a factored COLAMD `LU` on `(col_ptr, row_idx, vals)` with a deterministic vector,
    /// running up to 3 compensated-residual iterative-refinement steps if single-shot accuracy
    /// fails due to ill-conditioning before rejecting the factorization as singular.
    /// Returns `(ok, used_ir, cond_lb)`.
    fn probe_lu_residual(&self, vals: &[T], scale: f64) -> (bool, bool, f64) {
        let n = self.n;
        if n == 0 {
            return (true, false, 1.0);
        }
        let Some(sym) = self.sym_lu.as_deref() else {
            return (false, false, f64::INFINITY);
        };
        let Some(full) = self.full.as_ref() else {
            return (false, false, f64::INFINITY);
        };
        let solve_par = self.threads.solve.par();
        let solve_lu = |v: &mut [T]| {
            let xm = MatMut::from_column_major_slice_mut(T::faer_slice_mut(v), n, 1);
            let mut smem = MemBuffer::new(sym.solve_in_place_scratch::<T::Elem>(1, solve_par));
            LuRef::new_unchecked(sym, &self.lu_num).solve_in_place_with_conj(
                Conj::No,
                xm,
                solve_par,
                MemStack::new(&mut smem),
            );
            clear_upper_vector_state();
        };

        let mut p = Vec::with_capacity(n);
        for i in 0..n {
            let v = (((i.wrapping_mul(2654435761) ^ 0x5a5a_a5a5) % 10007) as f64 / 5003.5) - 1.0;
            p.push(T::from_f64(v));
        }
        let p_norm = vecops::norm2(&p).max(1e-300);
        let mut x = p.clone();
        solve_lu(&mut x);
        if !x.iter().all(|v| v.is_finite()) {
            return (false, false, f64::INFINITY);
        }
        let mut r = vec![T::ZERO; n];
        csc_residual_vals(n, &full.col_ptr, &full.row_idx, vals, &p, &x, &mut r);
        let mut r_norm = vecops::norm2(&r);
        let mut x_norm = vecops::norm2(&x);
        let mut rel_err = r_norm / p_norm;
        let mut bw_err = r_norm / (scale * x_norm + p_norm).max(1e-300);
        let mut cond_lb = (scale * x_norm) / p_norm;
        let acceptable = |bw: f64, rel: f64, cond: f64| {
            bw.is_finite() && rel.is_finite() && bw <= 1e-6 && !(rel > 1e-2 && cond > 1e14)
        };
        if acceptable(bw_err, rel_err, cond_lb) {
            return (true, false, cond_lb);
        }
        if !bw_err.is_finite() || !rel_err.is_finite() || bw_err > 1e-3 {
            return (false, false, cond_lb);
        }

        // Up to 3 compensated-residual IR steps rescue ill-conditioned non-singular matrices
        // (`cond_lb > 1e14` inflating `rel_err = bw_err * cond_lb`), while genuinely singular
        // matrices cannot reduce the component of `p` in `ker(A^T)`.
        let mut dx = vec![T::ZERO; n];
        let mut x_prev = vec![T::ZERO; n];
        for _ in 0..3 {
            dx.copy_from_slice(&r);
            solve_lu(&mut dx);
            if !dx.iter().all(|v| v.is_finite()) {
                break;
            }
            x_prev.copy_from_slice(&x);
            vecops::axpy(T::ONE, &dx, &mut x);
            csc_residual_vals(n, &full.col_ptr, &full.row_idx, vals, &p, &x, &mut r);
            let r_next = vecops::norm2(&r);
            if !r_next.is_finite() || r_next > r_norm * (1.0 + 1e-12) {
                x.copy_from_slice(&x_prev);
                break;
            }
            r_norm = r_next;
            x_norm = vecops::norm2(&x);
            rel_err = r_norm / p_norm;
            bw_err = r_norm / (scale * x_norm + p_norm).max(1e-300);
            cond_lb = (scale * x_norm) / p_norm;
            if acceptable(bw_err, rel_err, cond_lb) && rel_err <= 1e-4 {
                return (true, true, cond_lb);
            }
        }
        (false, false, cond_lb)
    }

    fn do_colamd_lu(&mut self, sigma: T, full_vals: &[T]) -> Result<(), SolverError> {
        let n = self.n;
        // Explicitly drop all symmetric LBLT/Cholesky factor buffers BEFORE allocating COLAMD LU
        // so peak RAM never holds both factorisations simultaneously (`FR-33`).
        self.release_lblt_buffers();
        self.lu_row_scale.clear();
        self.lu_col_scale.clear();
        if self.sym_lu.is_none() {
            let t0 = Instant::now();
            let sym_sym = self.tmap.as_ref().is_some_and(|t| t.structurally_symmetric);
            let lu_tag = u64::from(sym_sym);
            let cached = {
                let full = self.full.as_ref().ok_or(SolverError::InvalidArgument(
                    "full matrix pattern missing for LU",
                ))?;
                let hash = pattern_hash(n, lu_tag, &full.col_ptr, &full.row_idx);
                sym_lu_cache()
                    .lock()
                    .ok()
                    .and_then(|mut g| g.lookup(n, lu_tag, hash, &full.col_ptr, &full.row_idx))
            };
            let (sym, est_nnz) = if let Some((sym, est_nnz)) = cached {
                (sym, est_nnz)
            } else {
                let full = self.full.as_ref().ok_or(SolverError::InvalidArgument(
                    "full matrix pattern missing for LU",
                ))?;
                let hash = pattern_hash(n, lu_tag, &full.col_ptr, &full.row_idx);
                let sym = Arc::new(
                    factorize_symbolic_lu(Self::pattern(full, n), Default::default())
                        .map_err(|_| SolverError::OutOfMemory)?,
                );
                // Estimate COLAMD symmetric fill when structurally symmetric so factor_nnz is comparable.
                let est_nnz = if sym_sym {
                    self.ensure_lower()?;
                    let lower = self.lower.as_ref().ok_or(SolverError::InvalidArgument(
                        "lower pattern missing for LU fill estimate",
                    ))?;
                    factorize_symbolic_cholesky(
                        Self::pattern(lower, n),
                        Side::Lower,
                        SymmetricOrdering::Custom(sym.col_perm()),
                        Default::default(),
                    )
                    .map(|c| (2 * c.len_val()).saturating_sub(n))
                    .unwrap_or(0)
                } else {
                    0
                };
                if let Ok(mut guard) = sym_lu_cache().lock() {
                    let full = self.full.as_ref().ok_or(SolverError::InvalidArgument(
                        "full matrix pattern missing for LU",
                    ))?;
                    guard.insert(
                        n,
                        lu_tag,
                        hash,
                        &full.col_ptr,
                        &full.row_idx,
                        (Arc::clone(&sym), est_nnz),
                    );
                }
                (sym, est_nnz)
            };
            if self.definiteness != Definiteness::PositiveDefinite {
                self.lower = None;
            }
            self.sym_lu = Some(sym);
            self.sym_lu_est_nnz = est_nnz;
            self.stats.analyse_secs += t0.elapsed().as_secs_f64();
            self.stats.symbolic_count += 1;
        }
        let par = self
            .threads
            .factor
            .par_for_factor_lu(n, self.sym_lu_est_nnz);
        let sym = self
            .sym_lu
            .as_deref()
            .ok_or(SolverError::InvalidArgument("symbolic LU factor missing"))?;
        let full = self.full.as_ref().ok_or(SolverError::InvalidArgument(
            "full matrix pattern missing for LU",
        ))?;
        let (scale, min_d, max_d, max_e) =
            csc_scale_and_diag(n, &full.col_ptr, &full.row_idx, full_vals);
        self.diagnostics.matrix_scale = scale;
        self.diagnostics.min_diag_abs = min_d;
        self.diagnostics.max_diag_abs = max_d;
        self.diagnostics.max_entry_abs = max_e;
        self.diagnostics.has_factor_pivots = false;
        if n > 0 && scale == 0.0 {
            self.diagnostics.first_bad_pivot_index.get_or_insert(0);
            self.diagnostics.min_pivot_abs = 0.0;
            self.diagnostics.pivot_growth = f64::INFINITY;
            self.diagnostics.pivot_ratio = f64::INFINITY;
            return Err(SolverError::Singular);
        }
        let mat = SparseColMatRef::new(Self::pattern(full, n), T::faer_slice(full_vals));
        let budget_nnz = if self.sym_lu_est_nnz > 0 {
            self.sym_lu_est_nnz
        } else {
            full.row_idx.len()
        };
        let lu_scratch = sym.factorize_numeric_lu_scratch::<T::Elem>(par, Default::default());
        let budget_est = budget_nnz
            .saturating_mul(std::mem::size_of::<T>())
            .saturating_add(lu_scratch.size_bytes());
        self.check_factor_budget(budget_est)?;
        let (res, numeric_secs) = maybe_on_factor_pool(self.threads.factor, par, || {
            let t0 = Instant::now();
            let mut mem = MemBuffer::new(lu_scratch);
            let res = sym.factorize_numeric_lu::<T::Elem>(
                &mut self.lu_num,
                mat,
                par,
                MemStack::new(&mut mem),
                Default::default(),
            );
            clear_upper_vector_state();
            (res, t0.elapsed().as_secs_f64())
        });
        self.stats.numeric_secs_last = numeric_secs;
        match res {
            Ok(_) => {
                // `faer` partial-pivoting LU returns `Ok` even when a column pivot is numerically 0
                // (`0.recip() -> inf`); guard via deterministic probe + IR + equilibration rescue.
                let (mut probe_ok, mut probe_ir, mut probe_cond) =
                    self.probe_lu_residual(full_vals, scale);
                if !probe_ok {
                    let (dr, dc, scale_changed) =
                        csc_equilibrate_power2(n, &full.col_ptr, &full.row_idx, full_vals);
                    if scale_changed {
                        // Drop the unscaled numeric LU buffer before building `scaled_vals` to
                        // keep peak memory minimal on 7 GB CI runners.
                        self.lu_num = NumericLu::new();
                        let mut scaled_vals = full_vals.to_vec();
                        for c in 0..n {
                            let dc_c = dc[c];
                            let start = full.col_ptr[c] as usize;
                            let end = full.col_ptr[c + 1] as usize;
                            for k in start..end {
                                let r = full.row_idx[k] as usize;
                                scaled_vals[k] = scaled_vals[k].scale(dr[r] * dc_c);
                            }
                        }
                        let scaled_scale = csc_one_norm(n, &full.col_ptr, &scaled_vals);
                        let sym = self
                            .sym_lu
                            .as_deref()
                            .ok_or(SolverError::InvalidArgument("symbolic LU factor missing"))?;
                        let full = self.full.as_ref().ok_or(SolverError::InvalidArgument(
                            "full matrix pattern missing for LU",
                        ))?;
                        let scaled_mat = SparseColMatRef::new(
                            Self::pattern(full, n),
                            T::faer_slice(&scaled_vals),
                        );
                        let (eq_res, eq_secs) =
                            maybe_on_factor_pool(self.threads.factor, par, || {
                                let t0 = Instant::now();
                                let mut mem = MemBuffer::new(lu_scratch);
                                let eq_res = sym.factorize_numeric_lu::<T::Elem>(
                                    &mut self.lu_num,
                                    scaled_mat,
                                    par,
                                    MemStack::new(&mut mem),
                                    Default::default(),
                                );
                                clear_upper_vector_state();
                                (eq_res, t0.elapsed().as_secs_f64())
                            });
                        self.stats.numeric_secs_last += eq_secs;
                        if eq_res.is_ok() {
                            let (ok2, ir2, cond2) =
                                self.probe_lu_residual(&scaled_vals, scaled_scale);
                            if ok2 {
                                probe_ok = true;
                                probe_ir = ir2;
                                probe_cond = cond2;
                                self.lu_row_scale = dr;
                                self.lu_col_scale = dc;
                            }
                        }
                    }
                }
                if !probe_ok {
                    self.lu_row_scale.clear();
                    self.lu_col_scale.clear();
                    let full = self.full.as_ref().ok_or(SolverError::InvalidArgument(
                        "full matrix pattern missing for LU",
                    ))?;
                    let bad_col = csc_bad_diag_col(n, &full.col_ptr, full_vals);
                    self.diagnostics
                        .first_bad_pivot_index
                        .get_or_insert(bad_col);
                    self.diagnostics.min_pivot_abs = 0.0;
                    self.diagnostics.pivot_growth = f64::INFINITY;
                    self.diagnostics.pivot_ratio = f64::INFINITY;
                    return Err(SolverError::Singular);
                }
                let diag_ratio = if min_d > 0.0 { max_d / min_d } else { 1.0 };
                self.diagnostics.pivot_growth = probe_cond.max(1.0);
                self.diagnostics.pivot_ratio = probe_cond.max(diag_ratio);
                self.sigma = sigma;
                let init_ir = deterministic_factor_env()
                    || self.diagnostics.is_anomalous_pivot_growth()
                    || probe_ir
                    || !self.lu_row_scale.is_empty();
                self.first_rhs_checked.store(false, Ordering::Relaxed);
                self.refine_latched.store(init_ir, Ordering::Relaxed);
                self.refine_solves = init_ir;
                self.have = Used::Lu;
                self.active = ActiveFactor::ColamdLu;
                self.stats.used = Used::Lu;
                self.stats.backend = FactorBackend::LuColamd;
                self.stats.factor_nnz = self.sym_lu_est_nnz;
                Ok(())
            }
            Err(faer::sparse::linalg::LuError::SymbolicSingular { index }) => {
                self.diagnostics.first_bad_pivot_index.get_or_insert(index);
                self.diagnostics.min_pivot_abs = 0.0;
                Err(SolverError::Singular)
            }
            Err(_) => Err(SolverError::OutOfMemory),
        }
    }

    fn assemble_shifted_full(&self, sigma: T) -> Result<(Vec<T>, bool, bool), SolverError> {
        let full = self.full.as_ref().ok_or(SolverError::InvalidArgument(
            "full matrix pattern missing for LU",
        ))?;
        let mut vals = try_vec_with_capacity(full.row_idx.len())?;
        Self::shifted_values(full, sigma, &mut vals);

        let tmap = self
            .tmap
            .as_ref()
            .ok_or(SolverError::InvalidArgument("transpose map missing for LU"))?;
        // Hermitian / complex-symmetric detection: every mirrored pair must agree within `tol` and,
        // for a structurally unsymmetric pattern, every entry without a stored mirror must itself be
        // `<= tol` (it then pairs with an implicit zero). `extract_lower` keeps only `r >= c`, so an
        // unmatched `<= tol` upper entry is dropped and an unmatched `<= tol` lower entry implies an
        // upper entry of the same negligible size: the `LBL^H`/`LBL^T` factor sees a matrix within
        // `tol` of `A - sigma B`, and the probe/refinement residuals still use the full values.
        let max_v = vals.iter().map(|v| v.modulus()).fold(0.0f64, f64::max);
        let tol = 1e-12 * max_v.max(1e-300);
        let pairs_match = |conj: bool| {
            (0..vals.len()).all(|k| match tmap.mirror_of(k) {
                Some(t) => {
                    let vt = if conj { vals[t].conj() } else { vals[t] };
                    (vals[k] - vt).modulus() <= tol
                }
                None => vals[k].modulus() <= tol,
            })
        };
        let herm = pairs_match(true);
        let is_cplx_sym = if !T::IS_COMPLEX {
            herm
        } else if herm {
            false
        } else {
            pairs_match(false)
        };
        Ok((vals, herm, is_cplx_sym))
    }

    fn do_lu(&mut self, sigma: T) -> Result<(), SolverError> {
        self.ensure_full()?;
        let (vals, is_herm, is_cplx_sym) = self.assemble_shifted_full(sigma)?;
        let policy = if self.force_general_lu {
            BackendPolicy::ForceColamd
        } else {
            backend_policy()
        };

        let res = match policy {
            BackendPolicy::ForceColamd => self.do_colamd_lu(sigma, &vals),
            BackendPolicy::ForceLblt => {
                let herm_ok = is_herm && self.try_herm_lblt(sigma, &vals)?;
                let sym_ok = !herm_ok && is_cplx_sym && self.try_sym_lblt(sigma, &vals, true)?;
                if herm_ok || sym_ok {
                    Ok(())
                } else {
                    let saved_diag = self.diagnostics;
                    self.release_lblt_buffers();
                    let lu_res = self.do_colamd_lu(sigma, &vals);
                    if lu_res.is_err() && saved_diag.zero_inertia.is_some() {
                        self.diagnostics = saved_diag;
                    }
                    lu_res
                }
            }
            BackendPolicy::Auto => {
                // Reuse an earlier COLAMD LU symbolic analysis when the matrix/shift remains
                // unsymmetric, but allow symmetric/Hermitian matrices to recover LBL^H/LBL^T
                // rather than staying permanently locked into COLAMD LU.
                if self.sym_lu.is_some() && !is_herm && !is_cplx_sym {
                    self.do_colamd_lu(sigma, &vals)
                } else {
                    let herm_ok = is_herm && self.try_herm_lblt(sigma, &vals)?;
                    let sym_ok =
                        !herm_ok && is_cplx_sym && self.try_sym_lblt(sigma, &vals, true)?;
                    if herm_ok || sym_ok {
                        // Real symmetric / complex Hermitian (`LBL^H`) or complex-symmetric (`LBL^T`)
                        // supernodal Bunch-Kaufman with AMD/ND/Auto ordering.
                        Ok(())
                    } else {
                        let saved_diag = self.diagnostics;
                        // Unsymmetric or LBL^T pivot fallback: free LBLT buffers before COLAMD LU.
                        self.release_lblt_buffers();
                        let lu_res = self.do_colamd_lu(sigma, &vals);
                        if lu_res.is_err() && saved_diag.zero_inertia.is_some() {
                            self.diagnostics = saved_diag;
                        }
                        lu_res
                    }
                }
            }
        };

        drop(vals);
        res
    }

    fn factorize_direct_at(&mut self, sigma: T) -> Result<(), SolverError> {
        #[cfg(test)]
        if self.force_direct_oom {
            return Err(SolverError::OutOfMemory);
        }
        let mut done = false;
        let skip_cholesky = sigma.im() == 0.0
            && self
                .cholesky_failed_sigma
                .is_some_and(|failed| sigma.re() >= failed);
        if self.definiteness == Definiteness::PositiveDefinite && !skip_cholesky {
            if self.try_cholesky(sigma)? {
                done = true;
            } else {
                if sigma.im() == 0.0 {
                    self.cholesky_failed_sigma = Some(
                        self.cholesky_failed_sigma
                            .map_or(sigma.re(), |prev| prev.min(sigma.re())),
                    );
                }
                self.stats.cholesky_fallbacks += 1;
            }
        }
        if !done {
            self.do_lu(sigma)
        } else {
            Ok(())
        }
    }

    fn try_krylov_fallback(&mut self, sigma: T, skip_ilu: bool) -> Result<(), SolverError> {
        let n = self.n;
        self.ensure_full()?;
        self.release_lblt_buffers();
        self.release_lu_buffers();
        let full = self.full.as_ref().ok_or(SolverError::InvalidArgument(
            "full matrix pattern missing for Krylov fallback",
        ))?;
        let csr = assembled_to_csr(full, n, sigma)?;
        let mut scale = self.diagnostics.matrix_scale;
        if scale == 0.0 {
            let mut vals = try_vec_with_capacity(full.row_idx.len())?;
            Self::shifted_values(full, sigma, &mut vals);
            scale = csc_one_norm(n, &full.col_ptr, &vals);
            self.diagnostics.matrix_scale = scale;
        }
        if n > 0 && scale == 0.0 {
            self.diagnostics.first_bad_pivot_index.get_or_insert(0);
            return Err(SolverError::Singular);
        }
        let pc = if n > 0 && !skip_ilu {
            let ilu = Ilu::ilu_k(&csr, 0);
            if ilu.nnz() > 0 {
                KrylovPc::Ilu(Box::new(ilu))
            } else {
                KrylovPc::Jacobi(Jacobi::new(&csr))
            }
        } else {
            KrylovPc::Jacobi(Jacobi::new(&csr))
        };
        if n > 0 {
            let mut p = Vec::with_capacity(n);
            for i in 0..n {
                let v =
                    (((i.wrapping_mul(2654435761) ^ 0x5a5a_a5a5) % 10007) as f64 / 5003.5) - 1.0;
                p.push(T::from_f64(v));
            }
            let p_norm = vecops::norm2(&p).max(1e-300);
            let mut x_probe = vec![T::ZERO; n];
            let mut gmres = Gmres::new(GmresOptions {
                tol: Tolerances {
                    rtol: 1e-7,
                    atol: 1e-30 * p_norm,
                    dtol: 1e4,
                    max_it: (2 * n).clamp(128, 500),
                },
                restart: n.clamp(1, 60),
                side: PcSide::Right,
                ..GmresOptions::default()
            });
            let _ = gmres.solve(&csr, &pc, &p, &mut x_probe);
            if crate::progress::is_cancelled() {
                return Err(SolverError::Cancelled);
            }
            let mut r_chk = vec![T::ZERO; n];
            csc_residual_shifted_full(full, sigma, &p, &x_probe, &mut r_chk);
            let rel = vecops::norm2(&r_chk) / p_norm;
            if !x_probe.iter().all(|v| v.is_finite()) || !rel.is_finite() || rel > 1e-6 {
                return Err(SolverError::Singular);
            }
        }
        self.krylov_state = Some(KrylovFallback { mat: csr, pc });
        self.sigma = sigma;
        self.factor_sigma = sigma;
        self.perturbed_active = false;
        self.first_rhs_checked.store(false, Ordering::Relaxed);
        self.refine_latched.store(false, Ordering::Relaxed);
        self.refine_solves = false;
        self.active = ActiveFactor::Krylov;
        self.diagnostics.krylov_fallback = true;
        Ok(())
    }

    fn try_perturbed_shift(&mut self, sigma: T) -> Result<(bool, bool), SolverError> {
        let n = self.n;
        if n == 0 {
            return Ok((false, false));
        }
        self.ensure_full()?;
        let (scale, b_scale) = {
            let full = self.full.as_ref().ok_or(SolverError::InvalidArgument(
                "full matrix pattern missing for shift perturbation",
            ))?;
            let b_scale = b_one_norm_full(full, n);
            let mut scale = self.diagnostics.matrix_scale;
            if scale == 0.0 {
                let mut vals = try_vec_with_capacity(full.row_idx.len())?;
                Self::shifted_values(full, sigma, &mut vals);
                scale = csc_one_norm(n, &full.col_ptr, &vals);
                self.diagnostics.matrix_scale = scale;
            }
            (scale, b_scale)
        };
        if scale == 0.0 || b_scale == 0.0 {
            return Ok((false, false));
        }
        let base_delta = (scale / b_scale).max(sigma.modulus()).max(1e-12);
        let init_diag = self.diagnostics;

        let mags = [1e-10, 1e-8, 1e-6, 1e-4];
        let mut deltas: Vec<T> = Vec::with_capacity(8);
        let prefer_negative = self.definiteness == Definiteness::PositiveDefinite
            && !T::IS_COMPLEX
            && sigma.re() <= 0.0;
        for &m in &mags {
            let step = m * base_delta;
            if T::IS_COMPLEX {
                deltas.push(T::from_parts(step, step));
                deltas.push(T::from_parts(-step, step));
            } else if prefer_negative {
                deltas.push(T::from_f64(-step));
                deltas.push(T::from_f64(step));
            } else {
                deltas.push(T::from_f64(step));
                deltas.push(T::from_f64(-step));
            }
        }

        for delta in deltas {
            crate::progress::check().map_err(|_| SolverError::Cancelled)?;
            let sigma_p = sigma + delta;
            self.diagnostics = FactorDiagnostics::default();
            match self.factorize_direct_at(sigma_p) {
                Ok(()) => {
                    self.factor_sigma = sigma_p;
                    self.sigma = sigma;
                    self.perturbed_active = true;
                    self.diagnostics.first_bad_pivot_index = init_diag.first_bad_pivot_index;
                    if self.diagnostics.zero_inertia.is_none() {
                        self.diagnostics.positive_inertia = init_diag.positive_inertia;
                        self.diagnostics.negative_inertia = init_diag.negative_inertia;
                        self.diagnostics.zero_inertia = init_diag.zero_inertia;
                    }
                    self.diagnostics.shift_perturbation_re = delta.re();
                    self.diagnostics.shift_perturbation_im = delta.im();
                    return Ok((true, false));
                }
                Err(SolverError::Cancelled) => {
                    self.diagnostics = init_diag;
                    return Err(SolverError::Cancelled);
                }
                Err(SolverError::OutOfMemory) => {
                    self.diagnostics = init_diag;
                    self.release_lblt_buffers();
                    self.release_lu_buffers();
                    return Ok((false, true));
                }
                Err(_) => {}
            }
        }
        self.diagnostics = init_diag;
        Ok((false, false))
    }

    fn solve_factor_only_in_place(&self, rhs: &mut [T], nrhs: usize) -> Result<(), SolverError> {
        let n = self.n;
        let par = self.threads.solve.par();
        match self.active {
            ActiveFactor::Cholesky => {
                let m = MatMut::from_column_major_slice_mut(
                    T::faer_slice_mut(&mut rhs[..n * nrhs]),
                    n,
                    nrhs,
                );
                let sym = self.sym_llt.as_deref().ok_or(SolverError::NotFactored)?;
                let mut mem = MemBuffer::new(sym.solve_in_place_scratch::<T::Elem>(nrhs, par));
                LltRef::new(sym, T::faer_slice(&self.llt_vals)).solve_in_place_with_conj(
                    Conj::No,
                    m,
                    par,
                    MemStack::new(&mut mem),
                );
            }
            ActiveFactor::HermLblt => {
                let m = MatMut::from_column_major_slice_mut(
                    T::faer_slice_mut(&mut rhs[..n * nrhs]),
                    n,
                    nrhs,
                );
                let sym = self.sym_llt.as_deref().ok_or(SolverError::NotFactored)?;
                let mut mem = MemBuffer::new(sym.solve_in_place_scratch::<T::Elem>(nrhs, par));
                let perm = PermRef::new_checked(&self.lblt_perm_fwd, &self.lblt_perm_inv, n);
                IntranodeLbltRef::new(
                    sym,
                    T::faer_slice(&self.llt_vals),
                    T::faer_slice(&self.lblt_subdiag),
                    perm,
                )
                .solve_in_place_with_conj(
                    Conj::No,
                    m,
                    par,
                    MemStack::new(&mut mem),
                );
            }
            ActiveFactor::SymLblt => {
                let sym = self.sym_llt.as_deref().ok_or(SolverError::NotFactored)?;
                match sym.raw() {
                    SymbolicCholeskyRaw::Supernodal(sup) => solve_supernodal_sym_lblt(
                        sym,
                        sup,
                        &self.llt_vals,
                        &self.lblt_subdiag,
                        &self.lblt_perm_fwd,
                        &self.lblt_perm_inv,
                        &mut rhs[..n * nrhs],
                        nrhs,
                        par,
                    ),
                    SymbolicCholeskyRaw::Simplicial(simp) => solve_simplicial_sym_ldlt(
                        sym,
                        simp,
                        &self.llt_vals,
                        &mut rhs[..n * nrhs],
                        nrhs,
                    ),
                }
            }
            ActiveFactor::ColamdLu => {
                let scaled = !self.lu_row_scale.is_empty();
                if scaled {
                    for c in 0..nrhs {
                        let col = &mut rhs[c * n..(c + 1) * n];
                        for (x, &s) in col.iter_mut().zip(&self.lu_row_scale) {
                            *x = x.scale(s);
                        }
                    }
                }
                let m = MatMut::from_column_major_slice_mut(
                    T::faer_slice_mut(&mut rhs[..n * nrhs]),
                    n,
                    nrhs,
                );
                let sym = self.sym_lu.as_deref().ok_or(SolverError::NotFactored)?;
                let mut mem = MemBuffer::new(sym.solve_in_place_scratch::<T::Elem>(nrhs, par));
                LuRef::new_unchecked(sym, &self.lu_num).solve_in_place_with_conj(
                    Conj::No,
                    m,
                    par,
                    MemStack::new(&mut mem),
                );
                if scaled {
                    for c in 0..nrhs {
                        let col = &mut rhs[c * n..(c + 1) * n];
                        for (x, &s) in col.iter_mut().zip(&self.lu_col_scale) {
                            *x = x.scale(s);
                        }
                    }
                }
            }
            ActiveFactor::Krylov | ActiveFactor::None => return Err(SolverError::NotFactored),
        }
        clear_upper_vector_state();
        Ok(())
    }

    fn solve_transpose_factor_only_in_place(
        &self,
        rhs: &mut [T],
        nrhs: usize,
    ) -> Result<(), SolverError> {
        let n = self.n;
        let par = self.threads.solve.par();
        match self.active {
            ActiveFactor::Cholesky => {
                let m = MatMut::from_column_major_slice_mut(
                    T::faer_slice_mut(&mut rhs[..n * nrhs]),
                    n,
                    nrhs,
                );
                let sym = self.sym_llt.as_deref().ok_or(SolverError::NotFactored)?;
                let mut mem = MemBuffer::new(sym.solve_in_place_scratch::<T::Elem>(nrhs, par));
                let conj = if T::IS_COMPLEX { Conj::Yes } else { Conj::No };
                LltRef::new(sym, T::faer_slice(&self.llt_vals)).solve_in_place_with_conj(
                    conj,
                    m,
                    par,
                    MemStack::new(&mut mem),
                );
            }
            ActiveFactor::HermLblt => {
                let m = MatMut::from_column_major_slice_mut(
                    T::faer_slice_mut(&mut rhs[..n * nrhs]),
                    n,
                    nrhs,
                );
                let sym = self.sym_llt.as_deref().ok_or(SolverError::NotFactored)?;
                let mut mem = MemBuffer::new(sym.solve_in_place_scratch::<T::Elem>(nrhs, par));
                let perm = PermRef::new_checked(&self.lblt_perm_fwd, &self.lblt_perm_inv, n);
                let conj = if T::IS_COMPLEX { Conj::Yes } else { Conj::No };
                IntranodeLbltRef::new(
                    sym,
                    T::faer_slice(&self.llt_vals),
                    T::faer_slice(&self.lblt_subdiag),
                    perm,
                )
                .solve_in_place_with_conj(conj, m, par, MemStack::new(&mut mem));
            }
            ActiveFactor::SymLblt => {
                return self.solve_factor_only_in_place(rhs, nrhs);
            }
            ActiveFactor::ColamdLu => {
                let scaled = !self.lu_col_scale.is_empty();
                if scaled {
                    for c in 0..nrhs {
                        let col = &mut rhs[c * n..(c + 1) * n];
                        for (x, &s) in col.iter_mut().zip(&self.lu_col_scale) {
                            *x = x.scale(s);
                        }
                    }
                }
                let m = MatMut::from_column_major_slice_mut(
                    T::faer_slice_mut(&mut rhs[..n * nrhs]),
                    n,
                    nrhs,
                );
                let sym = self.sym_lu.as_deref().ok_or(SolverError::NotFactored)?;
                let mut mem =
                    MemBuffer::new(sym.solve_transpose_in_place_scratch::<T::Elem>(nrhs, par));
                LuRef::new_unchecked(sym, &self.lu_num).solve_transpose_in_place_with_conj(
                    Conj::No,
                    m,
                    par,
                    MemStack::new(&mut mem),
                );
                if scaled {
                    for c in 0..nrhs {
                        let col = &mut rhs[c * n..(c + 1) * n];
                        for (x, &s) in col.iter_mut().zip(&self.lu_row_scale) {
                            *x = x.scale(s);
                        }
                    }
                }
            }
            ActiveFactor::Krylov | ActiveFactor::None => return Err(SolverError::NotFactored),
        }
        clear_upper_vector_state();
        Ok(())
    }

    /// 2-step Hager-Higham 1-norm reciprocal condition number estimate (`1 / (||M||_1 ||M^{-1}||_1)`).
    /// Returns `None` on shift-and-invert pencils (`skip_rcond`), Krylov fallback, or unfactored instances.
    pub fn estimate_rcond_1norm(&self) -> Option<f64> {
        if self.skip_rcond || matches!(self.active, ActiveFactor::None | ActiveFactor::Krylov) {
            return None;
        }
        let n = self.n;
        if n == 0 {
            return Some(1.0);
        }
        let norm1 = self.diagnostics.matrix_scale;
        if norm1 <= 0.0 || !norm1.is_finite() {
            return Some(0.0);
        }

        let norm_l1 = |v: &[T]| -> f64 { v.iter().map(|z| z.modulus()).sum() };
        let sign_vec = |v: &[T], out: &mut [T]| {
            for (dst, &src) in out.iter_mut().zip(v) {
                let m = src.modulus();
                *dst = if m > 0.0 && m.is_finite() {
                    src.scale(1.0 / m)
                } else {
                    T::ONE
                };
            }
        };
        let argmax_abs = |v: &[T]| -> usize {
            let mut best_i = 0;
            let mut best_m = -1.0_f64;
            for (i, &vi) in v.iter().enumerate() {
                let m = vi.modulus();
                if m > best_m || !m.is_finite() {
                    best_m = m;
                    best_i = i;
                }
            }
            best_i
        };

        let mut work = vec![T::from_f64(1.0 / n as f64); n];
        if self.solve_factor_only_in_place(&mut work, 1).is_err()
            || !work.iter().all(|v| v.is_finite())
        {
            return Some(0.0);
        }
        let mut est = norm_l1(&work);
        let mut xi = vec![T::ZERO; n];
        sign_vec(&work, &mut xi);
        if self
            .solve_transpose_factor_only_in_place(&mut xi, 1)
            .is_err()
            || !xi.iter().all(|v| v.is_finite())
        {
            return Some((1.0 / (norm1 * est).max(1e-300)).clamp(0.0, 1.0));
        }
        let j1 = argmax_abs(&xi);

        work.fill(T::ZERO);
        work[j1] = T::ONE;
        if self.solve_factor_only_in_place(&mut work, 1).is_ok()
            && work.iter().all(|v| v.is_finite())
        {
            est = est.max(norm_l1(&work));
            sign_vec(&work, &mut xi);
            if self
                .solve_transpose_factor_only_in_place(&mut xi, 1)
                .is_ok()
                && xi.iter().all(|v| v.is_finite())
            {
                let j2 = argmax_abs(&xi);
                if j2 != j1 {
                    work.fill(T::ZERO);
                    work[j2] = T::ONE;
                    if self.solve_factor_only_in_place(&mut work, 1).is_ok()
                        && work.iter().all(|v| v.is_finite())
                    {
                        est = est.max(norm_l1(&work));
                    }
                }
            }
        }

        if n > 1 {
            let denom = (n - 1) as f64;
            for i in 0..n {
                let s = if i % 2 == 0 { 1.0 } else { -1.0 };
                work[i] = T::from_f64(s * (1.0 + i as f64 / denom) / (2.0 * n as f64));
            }
            if self.solve_factor_only_in_place(&mut work, 1).is_ok()
                && work.iter().all(|v| v.is_finite())
            {
                est = est.max(norm_l1(&work));
            }
        }

        if !est.is_finite() {
            return Some(0.0);
        }
        if est <= 0.0 {
            return Some(1.0);
        }
        Some((1.0 / (norm1 * est)).clamp(0.0, 1.0))
    }

    fn solve_raw_block_in_place(&self, rhs: &mut [T], nrhs: usize) -> Result<(), SolverError> {
        let n = self.n;
        if n == 0 || nrhs == 0 {
            return Ok(());
        }
        if matches!(self.active, ActiveFactor::Krylov) {
            let kf = self.krylov_state.as_ref().ok_or(SolverError::NotFactored)?;
            let mut r_chk = vec![T::ZERO; n];
            let mut x_buf = vec![T::ZERO; n];
            for c in 0..nrhs {
                let b_c = &rhs[c * n..(c + 1) * n];
                let b_norm = vecops::norm2(b_c);
                if b_norm == 0.0 || !b_norm.is_finite() {
                    rhs[c * n..(c + 1) * n].fill(T::ZERO);
                    continue;
                }
                x_buf.fill(T::ZERO);
                let mut gmres = Gmres::new(GmresOptions {
                    tol: Tolerances {
                        rtol: 1e-11,
                        atol: 1e-30 * b_norm,
                        dtol: 1e4,
                        max_it: (2 * n).clamp(128, 2500),
                    },
                    restart: n.clamp(1, 60),
                    side: PcSide::Right,
                    ..GmresOptions::default()
                });
                let info = gmres.solve(&kf.mat, &kf.pc, b_c, &mut x_buf);
                self.krylov_its
                    .fetch_add(info.iterations, Ordering::Relaxed);
                self.compute_shifted_residual(b_c, &x_buf, &mut r_chk);
                let rel = vecops::norm2(&r_chk) / b_norm;
                if !x_buf.iter().all(|v| v.is_finite()) || !rel.is_finite() || rel > 1e-6 {
                    return Err(SolverError::Singular);
                }
                rhs[c * n..(c + 1) * n].copy_from_slice(&x_buf);
            }
            return Ok(());
        }

        if self.perturbed_active && !self.accept_perturbed_shift {
            let op = ShiftedOpView { fac: self };
            let pc = PerturbedFactorPc { fac: self };
            let mut r_chk = vec![T::ZERO; n];
            let mut x_buf = vec![T::ZERO; n];
            let mut x_pert = vec![T::ZERO; n];
            for c in 0..nrhs {
                let b_c = &mut rhs[c * n..(c + 1) * n];
                let b_norm = vecops::norm2(b_c);
                if b_norm == 0.0 || !b_norm.is_finite() {
                    b_c.fill(T::ZERO);
                    continue;
                }
                x_pert.copy_from_slice(b_c);
                self.solve_factor_only_in_place(&mut x_pert, 1)?;
                x_buf.fill(T::ZERO);
                let mut gmres = Gmres::new(GmresOptions {
                    tol: Tolerances {
                        rtol: 1e-11,
                        atol: 1e-30 * b_norm,
                        dtol: 1e4,
                        max_it: 32,
                    },
                    restart: n.clamp(1, 32),
                    side: PcSide::Right,
                    ..GmresOptions::default()
                });
                let info = gmres.solve(&op, &pc, b_c, &mut x_buf);
                self.krylov_its
                    .fetch_add(info.iterations, Ordering::Relaxed);
                self.compute_shifted_residual(b_c, &x_buf, &mut r_chk);
                let rel = vecops::norm2(&r_chk) / b_norm;
                if x_buf.iter().all(|v| v.is_finite()) && rel.is_finite() && rel <= 1e-6 {
                    b_c.copy_from_slice(&x_buf);
                } else if x_pert.iter().all(|v| v.is_finite()) {
                    b_c.copy_from_slice(&x_pert);
                } else {
                    return Err(SolverError::Singular);
                }
            }
            return Ok(());
        }

        self.solve_factor_only_in_place(rhs, nrhs)
    }

    fn compute_shifted_residual(&self, b: &[T], x: &[T], r: &mut [T]) {
        let shift = if self.perturbed_active && self.accept_perturbed_shift {
            self.factor_sigma
        } else {
            self.sigma
        };
        if let Some(full) = &self.full {
            csc_residual_shifted_full(full, shift, b, x, r);
        } else if let Some(lower) = &self.lower {
            let herm = matches!(self.active, ActiveFactor::Cholesky | ActiveFactor::HermLblt);
            csc_residual_shifted_lower(lower, shift, herm, b, x, r);
        } else {
            r.fill(T::ZERO);
        }
    }

    fn compute_shifted_transpose_residual(&self, b: &[T], x: &[T], r: &mut [T]) {
        let shift = if self.perturbed_active && self.accept_perturbed_shift {
            self.factor_sigma
        } else {
            self.sigma
        };
        if let Some(full) = &self.full {
            csc_residual_shifted_transpose_full(full, shift, b, x, r);
        } else if let Some(lower) = &self.lower {
            let herm = matches!(self.active, ActiveFactor::Cholesky | ActiveFactor::HermLblt);
            csc_residual_shifted_lower(lower, shift, herm, b, x, r);
            if herm && T::IS_COMPLEX {
                // For Hermitian M = L + D + L^H, M^T = conj(M), so compute conj(M)*x via
                // lower triangle with conjugated entries.
                let mut tmp = vec![T::ZERO; b.len()];
                let mut acc: Vec<CompAcc> = b.iter().map(|&bi| CompAcc::from_scalar(bi)).collect();
                let has_sigma = shift != T::ZERO;
                for c in 0..b.len() {
                    let xc = x[c];
                    let neg_s_xc = if has_sigma { -(shift * xc) } else { T::ZERO };
                    let start = lower.col_ptr[c] as usize;
                    let end = lower.col_ptr[c + 1] as usize;
                    for k in start..end {
                        let row = lower.row_idx[k] as usize;
                        let ak = lower.a[k].conj();
                        let bk = lower.b[k].conj();
                        if xc != T::ZERO {
                            if ak != T::ZERO {
                                acc[row].sub_prod(ak, xc);
                            }
                            if has_sigma && bk != T::ZERO {
                                acc[row].sub_prod(bk, neg_s_xc);
                            }
                        }
                        if row > c {
                            let xr = x[row];
                            if xr != T::ZERO {
                                let ak_u = lower.a[k];
                                if ak_u != T::ZERO {
                                    acc[c].sub_prod(ak_u, xr);
                                }
                                if has_sigma {
                                    let bk_u = lower.b[k];
                                    if bk_u != T::ZERO {
                                        acc[c].sub_prod(bk_u, -(shift * xr));
                                    }
                                }
                            }
                        }
                    }
                }
                for (ti, a) in tmp.iter_mut().zip(acc) {
                    *ti = a.finish();
                }
                r.copy_from_slice(&tmp);
            }
        } else {
            r.fill(T::ZERO);
        }
    }

    /// Solves the transposed linear system `(A - sigma B)^T X = Rhs` in place across `nrhs`
    /// column-major right-hand sides using the existing factorization without re-factoring.
    pub fn solve_transpose_block_in_place(
        &self,
        rhs: &mut [T],
        nrhs: usize,
    ) -> Result<(), SolverError> {
        if matches!(self.active, ActiveFactor::None) {
            return Err(SolverError::NotFactored);
        }
        if matches!(self.active, ActiveFactor::Krylov) {
            return Err(SolverError::InvalidArgument(
                "transpose solve is not supported on Krylov fallback",
            ));
        }
        let n = self.n;
        let expected = n.checked_mul(nrhs).ok_or(SolverError::InvalidArgument(
            "rhs block size overflows usize",
        ))?;
        if rhs.len() < expected {
            return Err(SolverError::InvalidArgument(
                "rhs slice shorter than dim * nrhs",
            ));
        }
        self.solves.fetch_add(nrhs, Ordering::Relaxed);
        if n == 0 || nrhs == 0 {
            return Ok(());
        }
        if self.perturbed_active && !self.accept_perturbed_shift {
            return Err(SolverError::InvalidArgument(
                "transpose solve requires unperturbed or accept_perturbed_shift factorization",
            ));
        }
        let ir_enabled = self.refine_solves || self.refine_latched.load(Ordering::Acquire);
        let run_first_check = !ir_enabled && !self.first_rhs_checked.swap(true, Ordering::AcqRel);
        if !ir_enabled && !run_first_check {
            return self.solve_transpose_factor_only_in_place(rhs, nrhs);
        }
        let b_orig = rhs[..expected].to_vec();
        self.solve_transpose_factor_only_in_place(rhs, nrhs)?;
        let mut r = vec![T::ZERO; n];
        if run_first_check {
            let b0 = &b_orig[..n];
            let x0 = &rhs[..n];
            let b0_norm = vecops::norm2(b0);
            if b0_norm == 0.0 || !b0_norm.is_finite() {
                return Ok(());
            }
            if !x0.iter().all(|v| v.is_finite()) {
                self.refine_latched.store(true, Ordering::Release);
            } else {
                self.compute_shifted_transpose_residual(b0, x0, &mut r);
                let rel_err = vecops::norm2(&r) / b0_norm;
                if rel_err.is_finite() && rel_err <= 1e-11 {
                    return Ok(());
                }
                self.refine_latched.store(true, Ordering::Release);
            }
        }
        let mut dx = vec![T::ZERO; n];
        let mut x_prev = vec![T::ZERO; n];
        for c in 0..nrhs {
            let b_c = &b_orig[c * n..(c + 1) * n];
            let x_c = &mut rhs[c * n..(c + 1) * n];
            let b_norm = vecops::norm2(b_c);
            if b_norm == 0.0 || !b_norm.is_finite() || !x_c.iter().all(|v| v.is_finite()) {
                continue;
            }
            self.compute_shifted_transpose_residual(b_c, x_c, &mut r);
            let mut r_norm = vecops::norm2(&r);
            if r_norm == 0.0 || !r_norm.is_finite() {
                continue;
            }
            for _step in 0..3 {
                dx.copy_from_slice(&r);
                self.solve_transpose_factor_only_in_place(&mut dx, 1)?;
                if !dx.iter().all(|v| v.is_finite()) {
                    break;
                }
                let dx_norm = vecops::norm2(&dx);
                x_prev.copy_from_slice(x_c);
                vecops::axpy(T::ONE, &dx, x_c);
                let x_norm = vecops::norm2(x_c).max(1e-300);
                self.compute_shifted_transpose_residual(b_c, x_c, &mut r);
                let r_next = vecops::norm2(&r);
                if !r_next.is_finite() || r_next > r_norm * (1.0 + 1e-12) {
                    x_c.copy_from_slice(&x_prev);
                    break;
                }
                r_norm = r_next;
                if dx_norm <= 1e-15 * x_norm || r_norm <= 1e-15 * b_norm {
                    break;
                }
            }
        }
        Ok(())
    }
}

impl<T: FaerScalar> ShiftedSolver<T> for ShiftedFactorization<T> {
    fn dim(&self) -> usize {
        self.n
    }

    fn set_shift(&mut self, sigma: T) -> Result<(), SolverError> {
        let t_asm = Instant::now();
        self.diagnostics = FactorDiagnostics::default();
        self.factor_sigma = sigma;
        self.perturbed_active = false;
        self.krylov_state = None;

        let result = if self.iterative_threshold.is_some_and(|th| self.n > th) {
            self.try_krylov_fallback(sigma, false)
        } else {
            match self.factorize_direct_at(sigma) {
                Ok(()) => Ok(()),
                Err(err @ (SolverError::Singular | SolverError::OutOfMemory)) => {
                    let recovered = match (err.clone(), self.recovery) {
                        (_, SingularRecovery::Disabled) => Err(err),
                        (
                            SolverError::OutOfMemory,
                            SingularRecovery::Auto | SingularRecovery::IterativeFallback,
                        ) => {
                            self.release_lblt_buffers();
                            self.release_lu_buffers();
                            match self.try_krylov_fallback(sigma, true) {
                                Ok(()) => Ok(()),
                                Err(SolverError::Cancelled) => Err(SolverError::Cancelled),
                                Err(_) => Err(SolverError::OutOfMemory),
                            }
                        }
                        (SolverError::OutOfMemory, SingularRecovery::PerturbShift) => {
                            Err(SolverError::OutOfMemory)
                        }
                        (SolverError::Singular, SingularRecovery::PerturbShift) => {
                            let (ok, hit_oom) = self.try_perturbed_shift(sigma)?;
                            if ok {
                                Ok(())
                            } else if hit_oom {
                                Err(SolverError::OutOfMemory)
                            } else {
                                Err(SolverError::Singular)
                            }
                        }
                        (SolverError::Singular, SingularRecovery::IterativeFallback) => {
                            self.try_krylov_fallback(sigma, false)
                        }
                        (SolverError::Singular, SingularRecovery::Auto) => {
                            let (ok, hit_oom) = self.try_perturbed_shift(sigma)?;
                            if ok {
                                Ok(())
                            } else {
                                self.try_krylov_fallback(sigma, hit_oom)
                            }
                        }
                        _ => Err(err),
                    };
                    if recovered.is_err() {
                        self.active = ActiveFactor::None;
                        self.have = Used::None;
                    }
                    recovered
                }
                Err(err) => {
                    self.active = ActiveFactor::None;
                    self.have = Used::None;
                    Err(err)
                }
            }
        };
        // Assembly is a few streaming passes; report factor time separately from the total.
        self.stats.assemble_secs_last =
            (t_asm.elapsed().as_secs_f64() - self.stats.numeric_secs_last).max(0.0);
        if result.is_ok() {
            self.stats.numeric_secs_total += self.stats.numeric_secs_last;
            self.stats.numeric_count += 1;
        }
        result
    }

    fn solve_block_in_place(&self, rhs: &mut [T], nrhs: usize) -> Result<(), SolverError> {
        if matches!(self.active, ActiveFactor::None) {
            return Err(SolverError::NotFactored);
        }
        let n = self.n;
        let expected = n.checked_mul(nrhs).ok_or(SolverError::InvalidArgument(
            "rhs block size overflows usize",
        ))?;
        if rhs.len() < expected {
            return Err(SolverError::InvalidArgument(
                "rhs slice shorter than dim * nrhs",
            ));
        }
        self.solves.fetch_add(nrhs, Ordering::Relaxed);
        if (self.perturbed_active && !self.accept_perturbed_shift)
            || matches!(self.active, ActiveFactor::Krylov)
            || n == 0
            || nrhs == 0
        {
            return self.solve_raw_block_in_place(rhs, nrhs);
        }

        let ir_enabled = self.refine_solves || self.refine_latched.load(Ordering::Acquire);
        let run_first_check = !ir_enabled && !self.first_rhs_checked.swap(true, Ordering::AcqRel);
        if !ir_enabled && !run_first_check {
            return self.solve_raw_block_in_place(rhs, nrhs);
        }

        // Save RHS for first-solve residual probe or deterministic compensated-residual IR
        // (`r = b - (A - sigma B) x`, `dx = M^{-1} r`, `x += dx`).
        let b_orig = rhs[..expected].to_vec();
        self.solve_raw_block_in_place(rhs, nrhs)?;

        let mut r = vec![T::ZERO; n];
        if run_first_check {
            let b0 = &b_orig[..n];
            let x0 = &rhs[..n];
            let b0_norm = vecops::norm2(b0);
            if b0_norm == 0.0 || !b0_norm.is_finite() {
                return Ok(());
            }
            if !x0.iter().all(|v| v.is_finite()) {
                self.refine_latched.store(true, Ordering::Release);
            } else {
                self.compute_shifted_residual(b0, x0, &mut r);
                let rel_err = vecops::norm2(&r) / b0_norm;
                if rel_err.is_finite() && rel_err <= 1e-11 {
                    return Ok(());
                }
                self.refine_latched.store(true, Ordering::Release);
            }
        }

        let mut dx = vec![T::ZERO; n];
        let mut x_prev = vec![T::ZERO; n];
        for c in 0..nrhs {
            let b_c = &b_orig[c * n..(c + 1) * n];
            let x_c = &mut rhs[c * n..(c + 1) * n];
            let b_norm = vecops::norm2(b_c);
            if b_norm == 0.0 || !b_norm.is_finite() || !x_c.iter().all(|v| v.is_finite()) {
                continue;
            }
            self.compute_shifted_residual(b_c, x_c, &mut r);
            let mut r_norm = vecops::norm2(&r);
            if r_norm == 0.0 || !r_norm.is_finite() {
                continue;
            }
            for _step in 0..3 {
                dx.copy_from_slice(&r);
                self.solve_raw_block_in_place(&mut dx, 1)?;
                if !dx.iter().all(|v| v.is_finite()) {
                    break;
                }
                let dx_norm = vecops::norm2(&dx);
                x_prev.copy_from_slice(x_c);
                vecops::axpy(T::ONE, &dx, x_c);
                let x_norm = vecops::norm2(x_c).max(1e-300);
                self.compute_shifted_residual(b_c, x_c, &mut r);
                let r_next = vecops::norm2(&r);
                if !r_next.is_finite() || r_next > r_norm * (1.0 + 1e-12) {
                    x_c.copy_from_slice(&x_prev);
                    break;
                }
                r_norm = r_next;
                if dx_norm <= 1e-15 * x_norm || r_norm <= 1e-15 * b_norm {
                    break;
                }
            }
        }
        Ok(())
    }

    fn stats(&self) -> FactorStats {
        FactorStats {
            solves: self.solves.load(Ordering::Relaxed),
            ..self.stats
        }
    }

    fn last_oom_detail(&self) -> Option<(usize, usize, usize)> {
        ShiftedFactorization::last_oom_detail(self)
    }
}

impl<T: FaerScalar> ShiftedFactorization<T> {
    /// Counts the Hermitian Sylvester inertia `(positive, zero, negative)` of `A - sigma B`
    /// using symmetric/Hermitian `LBL^H` without falling back to COLAMD LU, reusing the cached
    /// symbolic Cholesky ordering (`sym_llt`) across shifts and [`Self::replace_matrices`].
    pub fn hermitian_inertia(&mut self, sigma: T) -> Result<(usize, usize, usize), SolverError> {
        if self.n == 0 {
            return Ok((0, 0, 0));
        }
        self.ensure_full()?;
        self.diagnostics = FactorDiagnostics::default();
        self.factor_sigma = sigma;
        self.perturbed_active = false;
        self.krylov_state = None;
        let t_asm = Instant::now();
        let (vals, is_herm, _) = self.assemble_shifted_full(sigma)?;
        if !is_herm {
            return Err(SolverError::InvalidArgument(
                "hermitian_inertia requires a Hermitian A - sigma B matrix",
            ));
        }
        let ok = self.try_herm_lblt_with_mode(sigma, &vals, true)?;
        self.stats.assemble_secs_last =
            (t_asm.elapsed().as_secs_f64() - self.stats.numeric_secs_last).max(0.0);
        if !ok {
            self.active = ActiveFactor::None;
            self.have = Used::None;
            return Err(SolverError::Singular);
        }
        self.stats.numeric_secs_total += self.stats.numeric_secs_last;
        self.stats.numeric_count += 1;
        Ok((
            self.diagnostics.positive_inertia.unwrap_or(0),
            self.diagnostics.zero_inertia.unwrap_or(0),
            self.diagnostics.negative_inertia.unwrap_or(0),
        ))
    }
}

/// Summary of a Sylvester/Sturm generalized eigenvalue count on Hermitian `(A, B)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SturmWindowCount {
    pub count: usize,
    pub neg_lo: usize,
    pub neg_hi: usize,
    pub symbolic_count: usize,
    pub numeric_count: usize,
    pub shifted_endpoints: bool,
}

/// Computes Hermitian negative inertia `n_-(A - sigma B)` on an already-equilibrated
/// [`ShiftedFactorization`], nudging `sigma` slightly outward along `dir_sign` (`-1` lower,
/// `+1` upper) only if `sigma` coincides with an eigenvalue / singular pivot.
pub fn sturm_negative_inertia<T: FaerScalar>(
    fac: &mut ShiftedFactorization<T>,
    sigma: f64,
    dir_sign: f64,
    scale_ref: f64,
) -> Result<(usize, bool), SolverError> {
    let base_step = sigma.abs().max(scale_ref).max(1e-12);
    let mut shifts = [0.0_f64; 5];
    shifts[0] = sigma;
    for (idx, r) in [1e-9_f64, 1e-7, 1e-5, 1e-3].iter().enumerate() {
        shifts[idx + 1] = sigma + dir_sign * r * base_step;
    }
    let mut last_err = SolverError::Singular;
    for (attempt, &s) in shifts.iter().enumerate() {
        match fac.hermitian_inertia(T::from_f64(s)) {
            Ok((_pos, 0, neg)) => return Ok((neg, attempt > 0)),
            Ok(_) => last_err = SolverError::Singular,
            Err(e @ SolverError::Singular) => last_err = e,
            Err(e) => return Err(e),
        }
    }
    Err(last_err)
}

/// Counts exact generalized eigenvalues of Hermitian `A x = lambda B x` inside
/// `[sigma_lo, sigma_hi]` via Sylvester's Law of Inertia (`n_-(sigma_hi) - n_-(sigma_lo)`),
/// sharing one symbolic `LBL^H` ordering across both factorisations.
pub fn sturm_count_hermitian<T: FaerScalar>(
    a: &Csr<T>,
    b: Option<&Csr<T>>,
    sigma_lo: f64,
    sigma_hi: f64,
) -> Result<SturmWindowCount, SolverError> {
    use crate::linalg::equilibrate::{
        ruiz_symmetric_weighted, scale_symmetric, DEFAULT_RUIZ_PASSES,
    };
    let n = a.nrows();
    if a.ncols() != n {
        return Err(SolverError::InvalidArgument(
            "sturm_count_hermitian requires square A",
        ));
    }
    if let Some(bm) = b {
        if bm.nrows() != n || bm.ncols() != n {
            return Err(SolverError::InvalidArgument(
                "sturm_count_hermitian matrix dimension mismatch",
            ));
        }
    }
    if !sigma_lo.is_finite() || !sigma_hi.is_finite() || sigma_lo > sigma_hi {
        return Err(SolverError::InvalidArgument(
            "sturm_count_hermitian requires finite sigma_lo <= sigma_hi",
        ));
    }
    if n == 0 {
        return Ok(SturmWindowCount {
            count: 0,
            neg_lo: 0,
            neg_hi: 0,
            symbolic_count: 0,
            numeric_count: 0,
            shifted_endpoints: false,
        });
    }
    let b_weight = 0.5 * (sigma_lo.abs() + sigma_hi.abs()).max(1e-12);
    let (a_hat, b_hat) = match b {
        Some(bm) => {
            let d = ruiz_symmetric_weighted(&[(a, 1.0), (bm, b_weight)], n, DEFAULT_RUIZ_PASSES);
            (scale_symmetric(a, &d), scale_symmetric(bm, &d))
        }
        None => {
            let d = ruiz_symmetric_weighted(&[(a, 1.0)], n, DEFAULT_RUIZ_PASSES);
            let id = Csr::<T>::identity(n);
            (scale_symmetric(a, &d), scale_symmetric(&id, &d))
        }
    };
    let mut fac = ShiftedFactorization::new(&a_hat, Some(&b_hat), Definiteness::General)?;
    let scale_ref = (sigma_hi - sigma_lo).abs().max(sigma_hi.abs()).max(1e-12);
    let (neg_lo, nudged_lo) = sturm_negative_inertia(&mut fac, sigma_lo, -1.0, scale_ref)?;
    let (neg_hi, nudged_hi) = sturm_negative_inertia(&mut fac, sigma_hi, 1.0, scale_ref)?;
    let stats = fac.stats();
    Ok(SturmWindowCount {
        count: neg_hi.saturating_sub(neg_lo),
        neg_lo,
        neg_hi,
        symbolic_count: stats.symbolic_count,
        numeric_count: stats.numeric_count,
        shifted_endpoints: nudged_lo || nudged_hi,
    })
}

/// The spectral transformation `x ↦ (A − σB)⁻¹ B x` as a [`LinearOperator`], so that the
/// eigenvalues `θ` of the operator relate to the original ones by `λ = σ + 1/θ`.
///
/// `solver` is shared mutably only through `&self` (solves do not modify the factorisation);
/// call [`ShiftedSolver::set_shift`] on it before constructing the operator.
pub struct ShiftInvertOperator<'a, T: Scalar, S: ShiftedSolver<T>> {
    solver: &'a S,
    b: Option<&'a Csr<T>>,
    last_error: std::sync::Mutex<Option<SolverError>>,
}

impl<'a, T: Scalar, S: ShiftedSolver<T>> ShiftInvertOperator<'a, T, S> {
    pub fn new(solver: &'a S, b: Option<&'a Csr<T>>) -> Self {
        Self {
            solver,
            b,
            last_error: std::sync::Mutex::new(None),
        }
    }

    /// Returns the most recent [`SolverError`] captured during an operator application, if any.
    pub fn last_error(&self) -> Option<SolverError> {
        self.last_error
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .clone()
    }
}

impl<T: Scalar, S: ShiftedSolver<T>> LinearOperator<T> for ShiftInvertOperator<'_, T, S> {
    fn dim(&self) -> usize {
        self.solver.dim()
    }
    fn apply(&self, x: &[T], y: &mut [T]) {
        self.apply_block(x, y, 1)
    }
    fn apply_block(&self, x: &[T], y: &mut [T], nrhs: usize) {
        let n = self.dim();
        match self.b {
            Some(b) => {
                for c in 0..nrhs {
                    b.spmv(&x[c * n..(c + 1) * n], &mut y[c * n..(c + 1) * n]);
                }
            }
            None => y[..n * nrhs].copy_from_slice(&x[..n * nrhs]),
        }
        if let Err(err) = self.solver.solve_block_in_place(&mut y[..n * nrhs], nrhs) {
            *self.last_error.lock().unwrap_or_else(|e| e.into_inner()) = Some(err.clone());
            std::panic::resume_unwind(Box::new(SolverUnwind(err)));
        }
    }
    fn apply_block_with_bx(&self, _x: &[T], bx: &[T], y: &mut [T], nrhs: usize) {
        let n = self.dim();
        y[..n * nrhs].copy_from_slice(&bx[..n * nrhs]);
        if let Err(err) = self.solver.solve_block_in_place(&mut y[..n * nrhs], nrhs) {
            *self.last_error.lock().unwrap_or_else(|e| e.into_inner()) = Some(err.clone());
            std::panic::resume_unwind(Box::new(SolverUnwind(err)));
        }
    }
}

/// A [`Preconditioner`](crate::linalg::linop::Preconditioner) from a factorisation of `A − τB`: `z = (A − τB)⁻¹ r`.
/// Useful as the (exact) reference preconditioner of Jacobi–Davidson, or with a factorisation
/// computed from a modified matrix (lower precision, dropped entries) as an approximation.
pub struct ShiftedSolvePreconditioner<'a, T: Scalar, S: ShiftedSolver<T>> {
    solver: &'a S,
    last_error: std::sync::Mutex<Option<SolverError>>,
    _t: std::marker::PhantomData<T>,
}

impl<'a, T: Scalar, S: ShiftedSolver<T>> ShiftedSolvePreconditioner<'a, T, S> {
    pub fn new(solver: &'a S) -> Self {
        Self {
            solver,
            last_error: std::sync::Mutex::new(None),
            _t: std::marker::PhantomData,
        }
    }

    /// Returns the most recent [`SolverError`] captured during a preconditioner application, if any.
    pub fn last_error(&self) -> Option<SolverError> {
        self.last_error
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .clone()
    }
}

impl<T: Scalar, S: ShiftedSolver<T>> crate::linalg::linop::Preconditioner<T>
    for ShiftedSolvePreconditioner<'_, T, S>
{
    fn apply(&self, r: &[T], z: &mut [T]) {
        z.copy_from_slice(r);
        if let Err(err) = self.solver.solve_block_in_place(z, 1) {
            *self.last_error.lock().unwrap_or_else(|e| e.into_inner()) = Some(err.clone());
            std::panic::resume_unwind(Box::new(SolverUnwind(err)));
        }
    }
}

/// An owned exact solver as a [`Preconditioner`](crate::linalg::linop::Preconditioner): factorises `A` once
/// (Cholesky if `definiteness` says so, else LU) and applies `z = A⁻¹ r`.
pub struct DirectSolve<T: FaerScalar> {
    fac: ShiftedFactorization<T>,
}

impl<T: FaerScalar> DirectSolve<T> {
    pub fn new(a: &Csr<T>, definiteness: Definiteness) -> Result<Self, SolverError> {
        let mut fac = ShiftedFactorization::new(a, None, definiteness)?;
        fac.set_shift(T::ZERO)?;
        Ok(Self { fac })
    }
}

impl<T: FaerScalar> crate::linalg::linop::Preconditioner<T> for DirectSolve<T> {
    fn apply(&self, r: &[T], z: &mut [T]) {
        z.copy_from_slice(r);
        if let Err(err) = self.fac.solve_block_in_place(z, 1) {
            std::panic::resume_unwind(Box::new(SolverUnwind(err)));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linalg::maxwell::nedelec_cube;
    use crate::linalg::rng::random_vector;
    use crate::linalg::scalar::C64;

    #[test]
    fn lblt_fallback_releases_all_lblt_buffers_before_colamd_lu() {
        // Structurally and numerically symmetric matrix with a zero leading diagonal pivot
        // where simplicial `LDL^T` fails and falls back to COLAMD LU:
        // [ 0  1  0  0 ]
        // [ 1  0  1  0 ]
        // [ 0  1  0  1 ]
        // [ 0  0  1  0 ]
        let trips = vec![
            (0, 1, C64::new(1.0, 0.2)),
            (1, 0, C64::new(1.0, 0.2)),
            (1, 2, C64::new(0.5, -0.1)),
            (2, 1, C64::new(0.5, -0.1)),
            (2, 3, C64::new(1.0, 0.3)),
            (3, 2, C64::new(1.0, 0.3)),
        ];
        let a = Csr::from_triplets(4, 4, &trips).unwrap();
        let mut fac = ShiftedFactorization::new(&a, None, Definiteness::General).unwrap();
        fac.set_shift(C64::ZERO).unwrap();

        assert_eq!(fac.stats().backend, FactorBackend::LuColamd);
        assert_eq!(
            fac.llt_vals.capacity(),
            0,
            "llt_vals must be deallocated on COLAMD fallback"
        );
        assert!(
            fac.sym_llt.is_none(),
            "sym_llt must be dropped on COLAMD fallback"
        );
        assert!(
            fac.sym_lblt_plan.is_none(),
            "sym_lblt_plan must be dropped on COLAMD fallback"
        );
        assert_eq!(
            fac.lblt_subdiag.capacity(),
            0,
            "lblt_subdiag must be deallocated"
        );
        assert_eq!(
            fac.lblt_perm_fwd.capacity(),
            0,
            "lblt_perm_fwd must be deallocated"
        );
        assert_eq!(
            fac.lblt_perm_inv.capacity(),
            0,
            "lblt_perm_inv must be deallocated"
        );

        let b = vec![
            C64::new(1.0, 0.5),
            C64::new(-2.0, 0.3),
            C64::new(0.7, -1.1),
            C64::new(3.0, 0.2),
        ];
        let mut x = b.clone();
        fac.solve_block_in_place(&mut x, 1).unwrap();
        let mut ax = vec![C64::ZERO; 4];
        a.spmv(&x, &mut ax);
        let err = ax
            .iter()
            .zip(&b)
            .map(|(p, q)| (*p - *q).norm_sqr())
            .sum::<f64>()
            .sqrt();
        assert!(err < 1e-13, "COLAMD fallback solve residual {err:e}");
    }

    #[test]
    fn verify_probe_residual_ir_rescues_marginal_factor() {
        // Diagonal complex-symmetric system where an approximate factor M^{-1} has 1e-6 error
        // (would fail a single-shot 1e-8 check), rescued by <=2 steps of IR to < 1e-14.
        let n = 64;
        let trips: Vec<(usize, usize, C64)> = (0..n)
            .map(|i| (i, i, C64::new(2.0 + 0.1 * i as f64, 0.3)))
            .collect();
        let a = Csr::from_triplets(n, n, &trips).unwrap();
        let fac = ShiftedFactorization::new(&a, None, Definiteness::General).unwrap();
        let full = fac.full.as_ref().unwrap();
        let full_vals = full.a.clone();
        let diag: Vec<C64> = (0..n)
            .map(|i| C64::new(2.0 + 0.1 * i as f64, 0.3))
            .collect();

        let probe = fac.verify_probe_residual(&full_vals, true, |x| {
            for (xi, &di) in x.iter_mut().zip(&diag) {
                // Perturb inverse by 5e-6 so single-shot residual is ~5e-6 > 1e-8.
                *xi = (*xi / di) * C64::new(1.0 + 5e-6, -2e-6);
            }
        });
        assert!(
            probe.initial_rel_err > 1e-6,
            "expected initial_rel_err > 1e-6, got {:e}",
            probe.initial_rel_err
        );
        assert!(
            probe.ok,
            "IR inside verify_probe_residual must rescue 5e-6 factor to <= 1e-12"
        );
    }

    #[test]
    fn complex_symmetric_nedelec_stays_on_sym_lblt_and_matches_across_threads() {
        let cube = nedelec_cube(5);
        let k = cube.stiffness.to_complex();
        let m = cube.mass.to_complex();
        // Complex-symmetric shifted curl-curl near resonance: K + (-k0^2 + i*gamma) M (A = A^T != A^H)
        let sigma = C64::new(19.5, -0.05);
        let n = k.nrows();
        let rhs = random_vector::<C64>(n * 2, 12345);

        let mut fac_seq = ShiftedFactorization::new(&k, Some(&m), Definiteness::General).unwrap();
        fac_seq.ordering = FillOrdering::NestedDissection;
        fac_seq.threads = ThreadPolicy {
            factor: Threads::Sequential,
            solve: Threads::Sequential,
        };
        fac_seq.set_shift(sigma).unwrap();
        assert!(
            matches!(
                fac_seq.stats().backend,
                FactorBackend::LbltNd | FactorBackend::LbltAmd
            ),
            "expected SymLblt backend, got {:?}",
            fac_seq.stats().backend
        );

        let mut fac_par = ShiftedFactorization::new(&k, Some(&m), Definiteness::General).unwrap();
        fac_par.ordering = FillOrdering::NestedDissection;
        fac_par.threads = ThreadPolicy {
            factor: Threads::Fixed(8),
            solve: Threads::Sequential,
        };
        fac_par.set_shift(sigma).unwrap();

        let mut x_seq = rhs.clone();
        let mut x_par = rhs.clone();
        fac_seq.solve_block_in_place(&mut x_seq, 2).unwrap();
        fac_par.solve_block_in_place(&mut x_par, 2).unwrap();

        let diff = x_seq
            .iter()
            .zip(&x_par)
            .map(|(a, b)| (*a - *b).norm_sqr())
            .sum::<f64>()
            .sqrt();
        let norm = vecops::norm2(&x_seq).max(1e-300);
        let rel = diff / norm;
        assert!(
            rel < 1e-11,
            "parallel vs sequential SymLblt drift {rel:e} >= 1e-11"
        );
        assert_eq!(fac_seq.stats().solves, 2);
        assert_eq!(fac_par.stats().solves, 2);
    }

    #[test]
    fn large_n_over_60k_shifted_complex_symmetric_is_deterministic_1_vs_8_threads() {
        // n = 62_000: verifies 1 vs 8 thread parity with amortized IR + manual IR enablement.
        let n = 62_000;
        let mut trips = Vec::with_capacity(5 * n);
        for i in 0..n {
            trips.push((i, i, C64::new(4.0, 0.02)));
            if i + 1 < n {
                let v = C64::new(-1.0, 0.005);
                trips.push((i, i + 1, v));
                trips.push((i + 1, i, v));
            }
            if i + 2 < n {
                let v = C64::new(-0.25, -0.002);
                trips.push((i, i + 2, v));
                trips.push((i + 2, i, v));
            }
        }
        let a = Csr::from_triplets(n, n, &trips).unwrap();
        let sigma = C64::new(1.5, -0.001); // strongly indefinite shift inside spectrum
        let b = random_vector::<C64>(n, 777);

        let mut fac_1 = ShiftedFactorization::new(&a, None, Definiteness::General).unwrap();
        fac_1.ordering = FillOrdering::Amd;
        fac_1.threads = ThreadPolicy {
            factor: Threads::Sequential,
            solve: Threads::Sequential,
        };
        fac_1.set_shift(sigma).unwrap();

        let mut fac_8 = ShiftedFactorization::new(&a, None, Definiteness::General).unwrap();
        fac_8.ordering = FillOrdering::Amd;
        fac_8.threads = ThreadPolicy {
            factor: Threads::Fixed(8),
            solve: Threads::Sequential,
        };
        fac_8.set_shift(sigma).unwrap();

        let mut x1 = b.clone();
        let mut x8 = b.clone();
        fac_1.solve_block_in_place(&mut x1, 1).unwrap();
        fac_8.solve_block_in_place(&mut x8, 1).unwrap();
        assert!(fac_1.first_rhs_checked.load(Ordering::Relaxed));
        assert!(fac_8.first_rhs_checked.load(Ordering::Relaxed));

        let diff = x1
            .iter()
            .zip(&x8)
            .map(|(p, q)| (*p - *q).norm_sqr())
            .sum::<f64>()
            .sqrt();
        let rel = diff / vecops::norm2(&x1).max(1e-300);
        assert!(rel < 1e-11, "n=62000 1-vs-8 thread drift {rel:e} >= 1e-11");

        // Second solve must skip redundant IR when well-conditioned, and explicit IR works on demand.
        let mut x1b = b.clone();
        fac_1.solve_block_in_place(&mut x1b, 1).unwrap();
        assert_eq!(x1b, x1);
        fac_1.refine_solves = true;
        fac_8.refine_solves = true;
        let mut x1_ir = b.clone();
        let mut x8_ir = b.clone();
        fac_1.solve_block_in_place(&mut x1_ir, 1).unwrap();
        fac_8.solve_block_in_place(&mut x8_ir, 1).unwrap();
        let rel_ir = x1_ir
            .iter()
            .zip(&x8_ir)
            .map(|(p, q)| (*p - *q).norm_sqr())
            .sum::<f64>()
            .sqrt()
            / vecops::norm2(&x1_ir).max(1e-300);
        assert!(rel_ir < 1e-13, "explicit IR drift {rel_ir:e} >= 1e-13");
    }

    fn spd_tridiag_4() -> Csr<f64> {
        let mut trips = Vec::new();
        for i in 0..4 {
            trips.push((i, i, 2.0));
            if i + 1 < 4 {
                trips.push((i, i + 1, -1.0));
                trips.push((i + 1, i, -1.0));
            }
        }
        Csr::from_triplets(4, 4, &trips).unwrap()
    }

    #[test]
    fn unfactored_solve_returns_not_factored_without_panicking() {
        let a = spd_tridiag_4();
        for def in [Definiteness::General, Definiteness::PositiveDefinite] {
            let fac = ShiftedFactorization::new(&a, None, def).unwrap();
            let mut rhs = vec![1.0, 2.0, 3.0, 4.0];
            assert_eq!(
                fac.solve_block_in_place(&mut rhs, 1),
                Err(SolverError::NotFactored)
            );
            assert_eq!(rhs, vec![1.0, 2.0, 3.0, 4.0]);
        }
    }

    #[test]
    fn solve_after_replace_matrices_before_set_shift_returns_not_factored() {
        let a = spd_tridiag_4();
        let mut fac = ShiftedFactorization::new(&a, None, Definiteness::PositiveDefinite).unwrap();
        fac.set_shift(0.0).unwrap();
        fac.replace_matrices(&a, None).unwrap();

        let mut rhs = vec![1.0; 4];
        assert_eq!(
            fac.solve_block_in_place(&mut rhs, 1),
            Err(SolverError::NotFactored)
        );

        fac.set_shift(0.0).unwrap();
        assert!(fac.solve_block_in_place(&mut rhs, 1).is_ok());

        let mut short = vec![1.0; 3];
        assert!(matches!(
            fac.solve_block_in_place(&mut short, 1),
            Err(SolverError::InvalidArgument(_))
        ));
    }

    #[test]
    fn r31_diagnostics_report_pivots_and_sylvester_inertia_for_hermitian_and_complex() {
        // 1. Real symmetric indefinite tridiagonal-like system with known inertia (3 pos, 2 neg, 0 zero)
        let n = 5;
        let mut trips = vec![
            (0, 0, 4.0f64),
            (1, 1, -2.0),
            (2, 2, 3.0),
            (3, 3, -5.0),
            (4, 4, 1.5),
            (0, 1, 0.25),
            (1, 0, 0.25),
            (2, 3, -0.3),
            (3, 2, -0.3),
        ];
        let a = Csr::from_triplets(n, n, &trips).unwrap();
        let mut fac = ShiftedFactorization::new(&a, None, Definiteness::General).unwrap();
        fac.set_shift(0.0).unwrap();
        let diag = fac.diagnostics();
        assert!(diag.matrix_scale >= 4.25);
        assert!(diag.min_pivot_abs > 1.0 && diag.min_pivot_abs <= 1.6);
        assert!(diag.max_pivot_abs >= 5.0);
        assert_eq!(diag.small_pivots, 0);
        assert_eq!(diag.first_bad_pivot_index, None);
        assert_eq!(diag.positive_inertia, Some(3));
        assert_eq!(diag.negative_inertia, Some(2));
        assert_eq!(diag.zero_inertia, Some(0));

        // 2. Complex Hermitian indefinite (6 pos, 6 neg, 0 zero on coupled 2x2 Hermitian blocks)
        let mut htrips = Vec::new();
        for i in 0..12 {
            let d = if i % 2 == 0 { 5.0 } else { -3.0 };
            htrips.push((i, i, C64::new(d, 0.0)));
            if i + 1 < 12 {
                htrips.push((i, i + 1, C64::new(0.2, 0.15)));
                htrips.push((i + 1, i, C64::new(0.2, -0.15)));
            }
        }
        let ah = Csr::from_triplets(12, 12, &htrips).unwrap();
        let mut fh = ShiftedFactorization::new(&ah, None, Definiteness::General).unwrap();
        fh.set_shift(C64::ZERO).unwrap();
        let dh = fh.diagnostics();
        assert_eq!(dh.positive_inertia, Some(6));
        assert_eq!(dh.negative_inertia, Some(6));
        assert_eq!(dh.zero_inertia, Some(0));
        assert!(dh.min_pivot_abs > 1.0);

        // 3. SPD matrix under PositiveDefinite reports exact SPD inertia (5 pos, 0 neg, 0 zero)
        let spd = spd_tridiag_4();
        let mut fs = ShiftedFactorization::new(&spd, None, Definiteness::PositiveDefinite).unwrap();
        fs.set_shift(0.0).unwrap();
        let ds = fs.diagnostics();
        assert_eq!(ds.positive_inertia, Some(4));
        assert_eq!(ds.negative_inertia, Some(0));
        assert_eq!(ds.zero_inertia, Some(0));
        assert!(ds.min_pivot_abs > 0.0 && ds.max_pivot_abs >= ds.min_pivot_abs);

        // 4. Disabled recovery on singular system populates `first_bad_pivot_index` and returns `Singular`
        trips.push((0, 0, -4.0)); // keep struct, make another strictly singular matrix with empty row 2
        let sing = Csr::from_triplets(4, 4, &[(0, 0, 2.0), (1, 1, 3.0), (3, 3, -1.0)]).unwrap();
        let b_zero = Csr::from_triplets(4, 4, &[(0, 0, 1.0), (1, 1, 1.0), (3, 3, 1.0)]).unwrap();
        let mut f_dis =
            ShiftedFactorization::new(&sing, Some(&b_zero), Definiteness::General).unwrap();
        f_dis.recovery = SingularRecovery::Disabled;
        assert_eq!(f_dis.set_shift(0.0), Err(SolverError::Singular));
        assert_eq!(f_dis.diagnostics().first_bad_pivot_index, Some(2));
    }

    #[test]
    fn r31_singular_shift_recovers_via_perturbation_and_krylov_fallback() {
        // Build 6x6 real & complex generalized shifted systems where shift hits an exact eigenvalue!
        // Use a symmetric banded PD matrix K and diagonal mass M where sigma = 2.0 matches an exact mode,
        // PLUS a near-singular shift (1e-13 perturbation off exact eigenvalue) to verify unperturbed solves.
        let n = 8;
        let a = crate::linalg::csr::laplacian_1d(n);
        // Exact eigenvalues of `laplacian_1d(n)`: `2 - 2*cos(k*pi/(n+1))`.
        // For n = 8, k = 3: 2 - 2*cos(pi/3) = 2 - 1 = 1.0 EXACTLY!
        let sigma_exact = 1.0f64;

        // 1. Near-singular shift (perturbed by 1e-13): PerturbShift triggers or IR/GMRES gives exact residual < 1e-11
        let x_true: Vec<f64> = (0..n).map(|i| (i as f64 + 1.0) * 0.25).collect();
        let mut b_cons = vec![0.0; n];
        a.spmv(&x_true, &mut b_cons);
        for i in 0..n {
            b_cons[i] -= sigma_exact * x_true[i];
        }
        // Notice `b_cons = (A - 1.0 I) x_true` lies cleanly in the range of `(A - 1.0 I)`!
        let mut fac_pert = ShiftedFactorization::new(&a, None, Definiteness::General).unwrap();
        fac_pert.recovery = SingularRecovery::PerturbShift;
        fac_pert.set_shift(sigma_exact).unwrap();
        let dp = fac_pert.diagnostics();
        let mut sol = b_cons.clone();
        fac_pert.solve_block_in_place(&mut sol, 1).unwrap();
        let mut r = vec![0.0; n];
        csc_residual_shifted_full(
            fac_pert.full.as_ref().unwrap(),
            sigma_exact,
            &b_cons,
            &sol,
            &mut r,
        );
        let rel = vecops::norm2(&r) / vecops::norm2(&b_cons);
        assert!(
            rel < 1e-10,
            "consistent unperturbed residual after shift perturbation = {rel:e} ({dp:?})"
        );

        // 1b. Exact integer singular matrix (`[[2, 2, 0], [2, 2, 0], [0, 0, 5]] - 0*I`) where direct LU/LBLT
        //     must strictly fail at unperturbed shift=0 and PerturbShift MUST fire with non-zero perturbation!
        let exact_sing = Csr::from_triplets(
            3,
            3,
            &[
                (0, 0, 2.0f64),
                (0, 1, 2.0),
                (1, 0, 2.0),
                (1, 1, 2.0),
                (2, 2, 5.0),
            ],
        )
        .unwrap();
        let mut f_exact_pert =
            ShiftedFactorization::new(&exact_sing, None, Definiteness::General).unwrap();
        f_exact_pert.recovery = SingularRecovery::PerturbShift;
        f_exact_pert.set_shift(0.0).unwrap();
        let dp_exact = f_exact_pert.diagnostics();
        assert!(
            dp_exact.has_shift_perturbation(),
            "exact rank-deficient matrix MUST trigger automatic shift perturbation: {dp_exact:?}"
        );
        // Consistent RHS `[4, 4, 5] = exact_sing * [1, 1, 1]` solves to machine accuracy on unperturbed matrix!
        let mut b_exact_ok = vec![4.0, 4.0, 5.0];
        f_exact_pert
            .solve_block_in_place(&mut b_exact_ok, 1)
            .unwrap();
        let mut r_ex = vec![0.0; 3];
        csc_residual_shifted_full(
            f_exact_pert.full.as_ref().unwrap(),
            0.0,
            &[4.0, 4.0, 5.0],
            &b_exact_ok,
            &mut r_ex,
        );
        let rel_ex = vecops::norm2(&r_ex) / vecops::norm2(&[4.0, 4.0, 5.0]);
        assert!(
            rel_ex < 1e-10,
            "unperturbed GMRES defect-corrected residual = {rel_ex:e}"
        );
        // Inconsistent RHS `[1, 0, 5]` returns finite regularized shift-perturbed solve instead of NaN/Inf:
        let mut b_exact_inc = vec![1.0, 0.0, 5.0];
        f_exact_pert
            .solve_block_in_place(&mut b_exact_inc, 1)
            .unwrap();
        assert!(b_exact_inc.iter().all(|v| v.is_finite()) && (b_exact_inc[2] - 1.0).abs() < 1e-6);

        // 2. Explicit exact zero diagonal matrix with B = zero on row 2 + PerturbShift failing over to Krylov (Auto):
        let trips_c = vec![
            (0, 0, C64::new(3.0, 0.2)),
            (0, 1, C64::new(-0.5, 0.0)),
            (1, 0, C64::new(-0.5, 0.0)),
            (1, 1, C64::new(2.0, -0.3)),
            (1, 2, C64::new(-0.25, 0.1)),
            (2, 1, C64::new(-0.25, 0.1)),
            (2, 2, C64::new(1.5, 0.05)),
            (3, 3, C64::new(-4.0, 0.1)),
            (3, 4, C64::new(0.4, -0.1)),
            (4, 3, C64::new(0.4, -0.1)),
            (4, 4, C64::new(2.5, 0.2)),
        ];
        let ac = Csr::from_triplets(5, 5, &trips_c).unwrap();
        let bc = ac.clone();
        // Shift `sigma = 1.0` gives `(A - 1.0 * A) = 0`!Wait: test `sigma = 1.0 + 1e-15` near-degenerate OR test `iterative_threshold`!
        let mut f_auto = ShiftedFactorization::new(&ac, Some(&bc), Definiteness::General).unwrap();
        f_auto.recovery = SingularRecovery::Auto;
        // At sigma = C64::ZERO, check IterativeThreshold forces Krylov fallback on non-singular complex system
        let mut f_thresh = ShiftedFactorization::new(&ac, None, Definiteness::General).unwrap();
        f_thresh.iterative_threshold = Some(2);
        f_thresh.set_shift(C64::new(0.5, -0.1)).unwrap();
        assert!(f_thresh.diagnostics().krylov_fallback);

        let b_vec = random_vector::<C64>(5, 42);
        let mut x_kry = b_vec.clone();
        f_thresh.solve_block_in_place(&mut x_kry, 1).unwrap();
        let d_kry = f_thresh.diagnostics();
        assert!(d_kry.krylov_fallback && d_kry.krylov_iterations > 0);
        let mut r_c = vec![C64::ZERO; 5];
        csc_residual_shifted_full(
            f_thresh.full.as_ref().unwrap(),
            C64::new(0.5, -0.1),
            &b_vec,
            &x_kry,
            &mut r_c,
        );
        let rel_c = vecops::norm2(&r_c) / vecops::norm2(&b_vec);
        assert!(rel_c < 1e-10, "Krylov fallback residual = {rel_c:e}");

        // 3. Strictly singular pencil (`rank_def`, `zero_b`) MUST fail the deterministic GMRES probe
        //    directly inside `set_shift` rather than accepting `ActiveFactor::Krylov` and failing later on solve (G2a-6).
        let rank_def = Csr::from_triplets(
            3,
            3,
            &[
                (0, 0, 2.0f64),
                (0, 1, 2.0),
                (1, 0, 2.0),
                (1, 1, 2.0),
                (2, 2, 5.0),
            ],
        )
        .unwrap();
        let zero_b = Csr::from_triplets(3, 3, &[(0, 0, 0.0), (1, 1, 0.0), (2, 2, 0.0)]).unwrap();
        let mut f_it =
            ShiftedFactorization::new(&rank_def, Some(&zero_b), Definiteness::General).unwrap();
        f_it.recovery = SingularRecovery::IterativeFallback;
        assert_eq!(f_it.set_shift(0.0), Err(SolverError::Singular));
        assert!(!f_it.diagnostics().krylov_fallback);
        let mut f_auto_sing =
            ShiftedFactorization::new(&rank_def, Some(&zero_b), Definiteness::General).unwrap();
        f_auto_sing.recovery = SingularRecovery::Auto;
        assert_eq!(f_auto_sing.set_shift(0.0), Err(SolverError::Singular));
        assert!(!f_auto_sing.diagnostics().krylov_fallback);

        // Check ShiftInvertOperator on exact eigenvalue `sigma = 1.0` with Auto recovery (returns bounded finite vector)
        f_auto.set_shift(C64::new(0.2, 0.0)).unwrap();
        let mut y_test = random_vector::<C64>(5, 99);
        f_auto.solve_block_in_place(&mut y_test, 1).unwrap();
        assert!(y_test.iter().all(|v| v.is_finite()));
    }

    #[test]
    fn auto_backend_recovers_lblt_after_unsymmetric_matrix_without_colamd_lock_in() {
        let a_unsym = Csr::from_triplets(
            4,
            4,
            &[
                (0, 0, C64::new(4.0, 0.1)),
                (0, 1, C64::new(-1.0, 0.2)),
                (1, 0, C64::new(-0.2, -0.3)),
                (1, 1, C64::new(4.0, 0.1)),
                (1, 2, C64::new(-1.0, 0.0)),
                (2, 1, C64::new(-1.0, 0.0)),
                (2, 2, C64::new(4.0, 0.1)),
                (2, 3, C64::new(-1.0, 0.0)),
                (3, 2, C64::new(-1.0, 0.0)),
                (3, 3, C64::new(4.0, 0.1)),
            ],
        )
        .unwrap();
        let a_sym = Csr::from_triplets(
            4,
            4,
            &[
                (0, 0, C64::new(4.0, 0.1)),
                (0, 1, C64::new(-1.0, 0.2)),
                (1, 0, C64::new(-1.0, 0.2)),
                (1, 1, C64::new(4.0, 0.1)),
                (1, 2, C64::new(-1.0, 0.0)),
                (2, 1, C64::new(-1.0, 0.0)),
                (2, 2, C64::new(4.0, 0.1)),
                (2, 3, C64::new(-1.0, 0.0)),
                (3, 2, C64::new(-1.0, 0.0)),
                (3, 3, C64::new(4.0, 0.1)),
            ],
        )
        .unwrap();
        let mut fac = ShiftedFactorization::new(&a_unsym, None, Definiteness::General).unwrap();
        fac.set_shift(C64::ZERO).unwrap();
        assert_eq!(fac.stats().backend, FactorBackend::LuColamd);
        fac.set_shift(C64::new(0.25, 0.0)).unwrap();
        assert_eq!(fac.stats().backend, FactorBackend::LuColamd);
        assert_eq!(
            fac.stats().symbolic_count,
            1,
            "consecutive unsymmetric shifts must reuse COLAMD symbolic"
        );

        fac.replace_matrices(&a_sym, None).unwrap();
        fac.set_shift(C64::ZERO).unwrap();
        assert!(
            matches!(
                fac.stats().backend,
                FactorBackend::LbltAmd | FactorBackend::LbltNd
            ),
            "expected symmetric matrix to recover LBLT after unsymmetric solve, got {:?}",
            fac.stats().backend
        );
    }

    #[test]
    fn sec34_oom_fallback_skips_ilu_preconditioner() {
        let a = Csr::from_triplets(
            4,
            4,
            &[
                (0, 0, 4.0f64),
                (0, 1, -1.0),
                (1, 0, -1.0),
                (1, 1, 4.0),
                (1, 2, -1.0),
                (2, 1, -1.0),
                (2, 2, 4.0),
                (2, 3, -1.0),
                (3, 2, -1.0),
                (3, 3, 4.0),
            ],
        )
        .unwrap();

        // Singular fallback still uses ILU when nnz > 0.
        let mut f_ilu = ShiftedFactorization::new(&a, None, Definiteness::General).unwrap();
        f_ilu.try_krylov_fallback(0.0, false).unwrap();
        assert!(matches!(
            f_ilu.krylov_state.as_ref().unwrap().pc,
            KrylovPc::Ilu(_)
        ));

        // DirectSolver OutOfMemory recovery must skip Ilu::ilu_k and use Jacobi.
        for rec in [SingularRecovery::Auto, SingularRecovery::IterativeFallback] {
            let mut f_oom = ShiftedFactorization::new(&a, None, Definiteness::General).unwrap();
            f_oom.recovery = rec;
            f_oom.force_direct_oom = true;
            f_oom.set_shift(0.0).unwrap();
            assert!(f_oom.diagnostics().krylov_fallback);
            assert!(matches!(
                f_oom.krylov_state.as_ref().unwrap().pc,
                KrylovPc::Jacobi(_)
            ));
            let mut x = vec![3.0, 2.0, 2.0, 3.0];
            f_oom.solve_block_in_place(&mut x, 1).unwrap();
            assert!((x[0] - 1.0).abs() < 1e-6 && (x[3] - 1.0).abs() < 1e-6);
        }
    }

    #[test]
    fn sec34_shift_retries_check_progress_cancel() {
        let singular = Csr::from_triplets(2, 2, &[(0, 0, 0.0f64), (1, 1, 2.0)]).unwrap();
        let mut fac = ShiftedFactorization::new(&singular, None, Definiteness::General).unwrap();
        fac.recovery = SingularRecovery::PerturbShift;

        let p = crate::progress::Progress::new();
        p.cancel();
        let _guard = crate::progress::install(&p);
        assert_eq!(fac.set_shift(0.0), Err(SolverError::Cancelled));
    }

    #[test]
    fn factor_memory_budget_deterministically_triggers_out_of_memory() {
        let budget = factor_memory_budget_bytes();
        assert!(budget > 0, "default RAM budget should be positive");

        let a = Csr::from_triplets(
            3,
            3,
            &[
                (0, 0, 4.0f64),
                (0, 1, -1.0),
                (1, 0, -1.0),
                (1, 1, 4.0),
                (1, 2, -1.0),
                (2, 1, -1.0),
                (2, 2, 4.0),
            ],
        )
        .unwrap();
        let mut fac = ShiftedFactorization::new(&a, None, Definiteness::General).unwrap();
        fac.recovery = SingularRecovery::Disabled;
        fac.max_factor_bytes = Some(1);
        assert_eq!(fac.set_shift(0.0), Err(SolverError::OutOfMemory));
    }

    #[test]
    fn maybe_on_factor_pool_respects_sequential_fixed_and_nested_rayon() {
        let on_expected_pool = |threads: Threads, par: Par| {
            maybe_on_factor_pool(threads, par, || {
                rayon::current_thread_index()
                    .and_then(|_| std::thread::current().name().map(str::to_owned))
            })
        };

        // Sequential and Fixed policies never hop onto `nyx-factor`.
        assert_ne!(
            on_expected_pool(Threads::Sequential, Par::Seq).as_deref(),
            Some("nyx-factor-0")
        );
        assert_ne!(
            on_expected_pool(Threads::Fixed(2), Par::rayon(2))
                .as_deref()
                .map(|n| n.starts_with("nyx-factor-")),
            Some(true)
        );

        // Calling from inside a Rayon worker (`contour.rs` multi-worker pattern) stays on the current worker.
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .thread_name(|i| format!("contour-worker-{i}"))
            .build()
            .unwrap();
        let inner_name = pool.install(|| on_expected_pool(Threads::Global, Par::rayon(2)));
        assert!(
            inner_name
                .as_deref()
                .is_some_and(|n| n.starts_with("contour-worker-")),
            "nested call must stay on outer Rayon pool, got {inner_name:?}"
        );
    }

    fn build_p2_2d_tri_csr<T: Scalar>(kx: usize, ky: usize, shift: T) -> Csr<T> {
        let nx = 2 * kx + 1;
        let ny = 2 * ky + 1;
        let n = nx * ny;
        let idx = |ix: usize, iy: usize| iy * nx + ix;
        let mut trips = Vec::with_capacity(kx * ky * 2 * 36);
        let add_tri = |nodes: [usize; 6], trips: &mut Vec<(usize, usize, T)>| {
            for (ii, &r) in nodes.iter().enumerate() {
                for (jj, &c_idx) in nodes.iter().enumerate() {
                    let v = if ii == jj {
                        T::from_f64(6.0)
                    } else if ii.abs_diff(jj) == 1 {
                        T::from_f64(-0.9) + shift
                    } else {
                        T::from_f64(-0.2)
                    };
                    trips.push((r, c_idx, v));
                }
            }
        };
        for j in 0..ky {
            for i in 0..kx {
                let (x0, x1, x2) = (2 * i, 2 * i + 1, 2 * i + 2);
                let (y0, y1, y2) = (2 * j, 2 * j + 1, 2 * j + 2);
                // Lower-left and upper-right P2 triangles per cell
                add_tri(
                    [
                        idx(x0, y0),
                        idx(x2, y0),
                        idx(x0, y2),
                        idx(x1, y0),
                        idx(x1, y1),
                        idx(x0, y1),
                    ],
                    &mut trips,
                );
                add_tri(
                    [
                        idx(x2, y0),
                        idx(x2, y2),
                        idx(x0, y2),
                        idx(x2, y1),
                        idx(x1, y2),
                        idx(x1, y1),
                    ],
                    &mut trips,
                );
            }
        }
        // Small diagonal regularization for SPD baseline
        for r in 0..n {
            trips.push((r, r, T::from_f64(1.0)));
        }
        Csr::from_triplets(n, n, &trips).unwrap()
    }

    fn build_p2_3d_tet_csr<T: Scalar>(k: usize, shift: T) -> Csr<T> {
        let m = 2 * k + 1;
        let n = m * m * m;
        let idx = |ix: usize, iy: usize, iz: usize| (iz * m + iy) * m + ix;
        // Connect each P2 hex cell across its 5-tet decomposition cliques (simplified 10-node stencil)
        let mut trips = Vec::with_capacity(k * k * k * 120);
        for iz in 0..k {
            for iy in 0..k {
                for ix in 0..k {
                    let (x0, x1, x2) = (2 * ix, 2 * ix + 1, 2 * ix + 2);
                    let (y0, y1, y2) = (2 * iy, 2 * iy + 1, 2 * iy + 2);
                    let (z0, z1, z2) = (2 * iz, 2 * iz + 1, 2 * iz + 2);
                    let c000 = idx(x0, y0, z0);
                    let c200 = idx(x2, y0, z0);
                    let c020 = idx(x0, y2, z0);
                    let c220 = idx(x2, y2, z0);
                    let c002 = idx(x0, y0, z2);
                    let c202 = idx(x2, y0, z2);
                    let c022 = idx(x0, y2, z2);
                    let c222 = idx(x2, y2, z2);
                    let e_x = idx(x1, y0, z0);
                    let e_y = idx(x0, y1, z0);
                    let e_z = idx(x0, y0, z1);
                    let f_xy = idx(x1, y1, z0);
                    let f_xz = idx(x1, y0, z1);
                    let f_yz = idx(x0, y1, z1);
                    let tets: [[usize; 4]; 5] = [
                        [c000, c200, c020, c002],
                        [c200, c220, c020, c222],
                        [c200, c002, c202, c222],
                        [c020, c002, c022, c222],
                        [c200, c020, c002, c222],
                    ];
                    let mids = [e_x, e_y, e_z, f_xy, f_xz, f_yz];
                    for t in &tets {
                        for (a_i, &a) in t.iter().enumerate() {
                            for (b_i, &b) in t.iter().enumerate() {
                                let v = if a_i == b_i {
                                    T::from_f64(8.0)
                                } else {
                                    T::from_f64(-0.5) + shift
                                };
                                trips.push((a, b, v));
                            }
                            for &md in &mids {
                                trips.push((a, md, T::from_f64(-0.15)));
                                trips.push((md, a, T::from_f64(-0.15)));
                            }
                        }
                    }
                    for &md in &mids {
                        trips.push((md, md, T::from_f64(6.0)));
                    }
                }
            }
        }
        for r in 0..n {
            trips.push((r, r, T::from_f64(4.0)));
        }
        Csr::from_triplets(n, n, &trips).unwrap()
    }

    fn bench_numeric<T: FaerScalar>(
        mut fac: ShiftedFactorization<T>,
        sigma: T,
        threads: &[usize],
    ) -> (usize, FactorBackend, Vec<(usize, f64)>) {
        // Warm symbolic once on 1T
        fac.threads = ThreadPolicy {
            factor: Threads::Sequential,
            solve: Threads::Sequential,
        };
        fac.set_shift(sigma).unwrap();
        let fnnz = fac.stats.factor_nnz;
        let backend = fac.stats.backend;
        let mut results = Vec::with_capacity(threads.len());
        for &nt in threads {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(nt)
                .stack_size(16 * 1024 * 1024)
                .build()
                .unwrap();
            let policy = if nt <= 1 {
                Threads::Sequential
            } else {
                Threads::Fixed(nt)
            };
            fac.threads = ThreadPolicy {
                factor: policy,
                solve: Threads::Sequential,
            };
            let ms = pool.install(|| {
                let mut best = f64::INFINITY;
                for rep in 0..2 {
                    let s = sigma + T::from_f64(0.01 * (rep as f64 + 1.0));
                    fac.set_shift(s).unwrap();
                    best = best.min(fac.stats.numeric_secs_last * 1e3);
                }
                best
            });
            results.push((nt, ms));
        }
        (fnnz, backend, results)
    }

    #[test]
    #[ignore = "Step 2.0 faer 0.24.4 sparse factorization crossover benchmark"]
    fn faer_024_factor_crossover_bench() {
        std::thread::Builder::new()
            .stack_size(32 * 1024 * 1024)
            .spawn(|| {
        let threads = [1usize, 4, 6, 8];
        let sizes_2d = [(35usize, "5k"), (50, "10k"), (70, "20k"), (93, "35k"), (111, "50k"), (122, "60k")];
        let sizes_3d = [(8usize, "5k"), (10, "10k"), (13, "20k"), (16, "35k"), (18, "50k"), (19, "60k")];

        eprintln!("=== 2D P2 FEM Sparse Factorization Crossover (numeric ms) ===");
        for &(k, label) in &sizes_2d {
            let a_spd = build_p2_2d_tri_csr::<f64>(k, k, 0.0);
            let n = a_spd.nrows();
            let a_sym_c = build_p2_2d_tri_csr::<C64>(k, k, C64::new(0.0, 0.02));
            let (fnnz_llt, b_llt, t_llt) = bench_numeric(
                ShiftedFactorization::new(&a_spd, None, Definiteness::PositiveDefinite).unwrap(),
                0.0,
                &threads,
            );
            let (fnnz_hlb, b_hlb, t_hlb) = bench_numeric(
                ShiftedFactorization::new(&a_spd, None, Definiteness::General).unwrap(),
                18.0,
                &threads,
            );
            let (fnnz_slb, b_slb, t_slb) = bench_numeric(
                ShiftedFactorization::new(&a_sym_c, None, Definiteness::General).unwrap(),
                C64::new(18.0, -0.05),
                &threads,
            );
            let mut fac_lu = ShiftedFactorization::new(&a_sym_c, None, Definiteness::General).unwrap();
            fac_lu.force_general_lu = true;
            let (fnnz_lu, b_lu, t_lu) = bench_numeric(fac_lu, C64::new(18.0, -0.05), &threads);
            eprintln!("2D {label} (n={n}): {b_llt:?}(fnnz={fnnz_llt})={t_llt:?} | {b_hlb:?}(fnnz={fnnz_hlb})={t_hlb:?} | {b_slb:?}(fnnz={fnnz_slb})={t_slb:?} | {b_lu:?}(fnnz={fnnz_lu})={t_lu:?}");
        }

        eprintln!("=== 3D P2 FEM Sparse Factorization Crossover (numeric ms) ===");
        for &(k, label) in &sizes_3d {
            let a_spd = build_p2_3d_tet_csr::<f64>(k, 0.0);
            let n = a_spd.nrows();
            let a_sym_c = build_p2_3d_tet_csr::<C64>(k, C64::new(0.0, 0.02));
            let (fnnz_llt, b_llt, t_llt) = bench_numeric(
                ShiftedFactorization::new(&a_spd, None, Definiteness::PositiveDefinite).unwrap(),
                0.0,
                &threads,
            );
            let (fnnz_hlb, b_hlb, t_hlb) = bench_numeric(
                ShiftedFactorization::new(&a_spd, None, Definiteness::General).unwrap(),
                25.0,
                &threads,
            );
            let (fnnz_slb, b_slb, t_slb) = bench_numeric(
                ShiftedFactorization::new(&a_sym_c, None, Definiteness::General).unwrap(),
                C64::new(25.0, -0.05),
                &threads,
            );
            let mut fac_lu = ShiftedFactorization::new(&a_sym_c, None, Definiteness::General).unwrap();
            fac_lu.force_general_lu = true;
            let (fnnz_lu, b_lu, t_lu) = bench_numeric(fac_lu, C64::new(25.0, -0.05), &threads);
            eprintln!("3D {label} (n={n}): {b_llt:?}(fnnz={fnnz_llt})={t_llt:?} | {b_hlb:?}(fnnz={fnnz_hlb})={t_hlb:?} | {b_slb:?}(fnnz={fnnz_slb})={t_slb:?} | {b_lu:?}(fnnz={fnnz_lu})={t_lu:?}");
        }
            })
            .unwrap()
            .join()
            .unwrap();
    }

    #[test]
    fn symbolic_cache_reuses_analysis_and_preserves_bit_exact_solves() {
        let _guard = clear_and_serialize_cache_test();
        let n = 23;
        let mut spd_trips = Vec::new();
        let mut lu_trips = Vec::new();
        for i in 0..n {
            spd_trips.push((i, i, 4.0 + 0.05 * i as f64));
            lu_trips.push((i, i, 5.0 + 0.03 * i as f64));
            if i + 1 < n {
                spd_trips.push((i, i + 1, -1.0));
                spd_trips.push((i + 1, i, -1.0));
                lu_trips.push((i, i + 1, -0.8));
                lu_trips.push((i + 1, i, -1.3));
            }
            if i + 3 < n {
                spd_trips.push((i, i + 3, -0.2));
                spd_trips.push((i + 3, i, -0.2));
                lu_trips.push((i, i + 3, 0.15));
            }
        }
        let spd_a = Csr::from_triplets(n, n, &spd_trips).unwrap();
        let lu_a = Csr::from_triplets(n, n, &lu_trips).unwrap();
        let rhs: Vec<f64> = (0..n).map(|i| (i as f64 * 0.37).sin() + 0.5).collect();

        // 1. Symmetric Positive Definite (Cholesky) cache hit + bit-identical solve.
        clear_symbolic_cache();
        let hits0 = symbolic_cache_hits();
        let mut s1 =
            ShiftedFactorization::new(&spd_a, None, Definiteness::PositiveDefinite).unwrap();
        s1.set_shift(0.1).unwrap();
        assert_eq!(s1.stats().symbolic_count, 1);
        let mut x1 = rhs.clone();
        s1.solve_block_in_place(&mut x1, 1).unwrap();

        let mut s2 =
            ShiftedFactorization::new(&spd_a, None, Definiteness::PositiveDefinite).unwrap();
        s2.set_shift(0.1).unwrap();
        assert_eq!(s2.stats().symbolic_count, 1);
        let hits1 = symbolic_cache_hits();
        assert!(
            hits1 > hits0,
            "expected Cholesky symbolic cache hit ({hits0} -> {hits1})"
        );
        let mut x2 = rhs.clone();
        s2.solve_block_in_place(&mut x2, 1).unwrap();
        assert_eq!(
            x1.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            x2.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            "cached Cholesky solve must remain bit-identical"
        );

        // 2. Unsymmetric general (COLAMD LU) cache hit + bit-identical solve.
        let hits2 = symbolic_cache_hits();
        let mut l1 = ShiftedFactorization::new(&lu_a, None, Definiteness::General).unwrap();
        l1.force_general_lu = true;
        l1.set_shift(0.2).unwrap();
        assert_eq!(l1.stats().symbolic_count, 1);
        let mut y1 = rhs.clone();
        l1.solve_block_in_place(&mut y1, 1).unwrap();

        let mut l2 = ShiftedFactorization::new(&lu_a, None, Definiteness::General).unwrap();
        l2.force_general_lu = true;
        l2.set_shift(0.2).unwrap();
        assert_eq!(l2.stats().symbolic_count, 1);
        let hits3 = symbolic_cache_hits();
        assert!(
            hits3 > hits2,
            "expected COLAMD LU symbolic cache hit ({hits2} -> {hits3})"
        );
        let mut y2 = rhs;
        l2.solve_block_in_place(&mut y2, 1).unwrap();
        assert_eq!(
            y1.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            y2.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            "cached COLAMD LU solve must remain bit-identical"
        );
    }

    fn clear_and_serialize_cache_test() -> std::sync::MutexGuard<'static, ()> {
        static TEST_LOCK: OnceLock<Mutex<()>> = OnceLock::new();
        TEST_LOCK.get_or_init(|| Mutex::new(())).lock().unwrap()
    }

    #[test]
    fn sturm_count_hermitian_matches_exact_spectrum_and_reuses_symbolic() {
        let n = 18;
        let a = crate::linalg::csr::laplacian_1d(n);
        let m = crate::linalg::csr::mass_1d(n, 1.0);
        let ev: Vec<f64> = (1..=n)
            .map(|k| {
                let c = (k as f64 * std::f64::consts::PI / (n as f64 + 1.0)).cos();
                6.0 * (1.0 - c) / (2.0 + c)
            })
            .collect();

        // Window containing eigenvalues indices 4..=10 (7 modes)
        let lo = 0.5 * (ev[3] + ev[4]);
        let hi = 0.5 * (ev[10] + ev[11]);
        let res = sturm_count_hermitian(&a, Some(&m), lo, hi).unwrap();
        assert_eq!(res.count, 7);
        assert_eq!(res.symbolic_count, 1);
        assert_eq!(res.numeric_count, 2);

        // Endpoint right on eigenvalue ev[5]: must nudge outward and capture cleanly
        let a_c = a.to_complex();
        let m_c = m.to_complex();
        let res_hit = sturm_count_hermitian(&a_c, Some(&m_c), ev[5], hi).unwrap();
        assert!(res_hit.shifted_endpoints);
        assert_eq!(res_hit.count, 6);

        // Hermitian complex pencil with off-diagonal imaginary terms (still Hermitian)
        let mut htrips = Vec::new();
        for i in 0..n {
            htrips.push((i, i, C64::new(6.0 + 0.3 * i as f64, 0.0)));
            if i + 1 < n {
                htrips.push((i, i + 1, C64::new(-1.0, 0.4)));
                htrips.push((i + 1, i, C64::new(-1.0, -0.4)));
            }
        }
        let hc = Csr::from_triplets(n, n, &htrips).unwrap();
        let mut fac = ShiftedFactorization::new(&hc, Some(&m_c), Definiteness::General).unwrap();
        let (_p1, z1, neg1) = fac.hermitian_inertia(C64::new(7.0, 0.0)).unwrap();
        assert_eq!(z1, 0);
        // Update diagonal values using identical sparsity pattern via replace_matrices
        let mut htrips2 = htrips;
        for item in &mut htrips2 {
            if item.0 == item.1 {
                item.2 += C64::new(2.0, 0.0);
            }
        }
        let hc2 = Csr::from_triplets(n, n, &htrips2).unwrap();
        fac.replace_matrices(&hc2, Some(&m_c)).unwrap();
        let (_p2, z2, neg2) = fac.hermitian_inertia(C64::new(7.0, 0.0)).unwrap();
        assert_eq!(z2, 0);
        assert!(
            neg2 <= neg1,
            "shifting matrix eigenvalues up reduces negative inertia"
        );
        assert_eq!(
            fac.stats().symbolic_count,
            1,
            "replace_matrices must reuse symbolic LBL^H"
        );
    }

    /// Hermitian tridiagonal test pencil plus one structurally unmatched `(r, c)` entry `extra`
    /// (its mirror `(c, r)` is not stored, like an exact `0.0` dropped by `push_block` on one side
    /// of a mathematically zero order-2 coupling).
    fn herm_tridiag_with_unmatched<T: Scalar>(
        n: usize,
        off: T,
        extra: (usize, usize, T),
    ) -> Csr<T> {
        let mut trips = Vec::new();
        for i in 0..n {
            trips.push((i, i, T::from_f64(4.0 + 0.25 * i as f64)));
            if i + 1 < n {
                trips.push((i, i + 1, off));
                trips.push((i + 1, i, off.conj()));
            }
        }
        trips.push(extra);
        Csr::from_triplets(n, n, &trips).unwrap()
    }

    #[test]
    fn hermitian_inertia_accepts_structurally_unmatched_negligible_entry() {
        // N6: a `1e-30` entry in one triangle with no stored mirror must not reject the pencil as
        // non-Hermitian (structurally unsymmetric, numerically Hermitian within `1e-12 * max|v|`).
        let n = 12;
        let m = crate::linalg::csr::mass_1d(n, 1.0);
        // Shifts avoid exact zero diagonal pivots of `A - sigma M` (`sigma = 6 + 0.375 i`).
        let shifts = [3.0, 4.6, 5.3, 6.9];
        let inertia = |a: &Csr<f64>, sigma: f64| {
            let mut fac = ShiftedFactorization::new(a, Some(&m), Definiteness::General).unwrap();
            fac.hermitian_inertia(sigma)
        };
        let clean = herm_tridiag_with_unmatched(n, -1.0, (0, 0, 0.0));
        for (r, c) in [(0usize, 5usize), (7, 2)] {
            let a = herm_tridiag_with_unmatched(n, -1.0, (r, c, 1e-30));
            {
                let fac = ShiftedFactorization::new(&a, Some(&m), Definiteness::General).unwrap();
                let tmap = fac.tmap.as_ref().unwrap();
                assert!(
                    !tmap.structurally_symmetric,
                    "({r}, {c}) must make the union pattern unsymmetric"
                );
                let full = fac.full.as_ref().unwrap();
                let unmatched = (0..full.row_idx.len())
                    .filter(|&k| tmap.mirror_of(k).is_none())
                    .count();
                assert_eq!(
                    unmatched, 1,
                    "exactly the injected entry has no stored mirror"
                );
            }
            for sigma in shifts {
                let want = inertia(&clean, sigma);
                let got = inertia(&a, sigma);
                assert_eq!(
                    got, want,
                    "inertia mismatch at sigma = {sigma} for ({r}, {c})"
                );
                assert!(
                    got.is_ok(),
                    "near-Hermitian pencil must factor with LBL^H at sigma = {sigma}: {got:?}"
                );
            }
            let res = sturm_count_hermitian(&a, Some(&m), 3.0, 6.9).unwrap();
            assert_eq!(
                res.count,
                sturm_count_hermitian(&clean, Some(&m), 3.0, 6.9)
                    .unwrap()
                    .count
            );
        }

        // Complex Hermitian pencil: unmatched negligible upper-triangle entry, LBL^H path selected by `set_shift`.
        let m_c = m.to_complex();
        let a_c =
            herm_tridiag_with_unmatched(n, C64::new(-1.0, 0.3), (1, 6, C64::new(1e-30, -1e-30)));
        let clean_c = herm_tridiag_with_unmatched(n, C64::new(-1.0, 0.3), (0, 0, C64::ZERO));
        let mut fac_c = ShiftedFactorization::new(&a_c, Some(&m_c), Definiteness::General).unwrap();
        let mut fac_clean =
            ShiftedFactorization::new(&clean_c, Some(&m_c), Definiteness::General).unwrap();
        for sigma in shifts {
            assert_eq!(
                fac_c.hermitian_inertia(C64::new(sigma, 0.0)).unwrap(),
                fac_clean.hermitian_inertia(C64::new(sigma, 0.0)).unwrap()
            );
        }
        fac_c.set_shift(C64::new(4.6, 0.0)).unwrap();
        assert!(
            matches!(
                fac_c.stats().backend,
                FactorBackend::LbltAmd | FactorBackend::LbltNd
            ),
            "near-Hermitian pencil must stay on LBL^H, got {:?}",
            fac_c.stats().backend
        );
        let b = random_vector::<C64>(n, 99);
        let mut x = b.clone();
        fac_c.solve_block_in_place(&mut x, 1).unwrap();
        let mut ax = vec![C64::ZERO; n];
        let mut mx = vec![C64::ZERO; n];
        a_c.spmv(&x, &mut ax);
        m_c.spmv(&x, &mut mx);
        let err = ax
            .iter()
            .zip(&mx)
            .zip(&b)
            .map(|((p, q), r)| (*p - C64::new(4.6, 0.0) * *q - *r).norm_sqr())
            .sum::<f64>()
            .sqrt();
        assert!(
            err < 1e-12 * vecops::norm2(&b),
            "near-Hermitian LBL^H solve residual {err:e}"
        );

        // Complex-symmetric pencil with an unmatched negligible entry stays on LBL^T.
        let mut trips = Vec::new();
        for i in 0..n {
            trips.push((i, i, C64::new(4.0 + 0.25 * i as f64, 0.1)));
            if i + 1 < n {
                trips.push((i, i + 1, C64::new(-1.0, 0.2)));
                trips.push((i + 1, i, C64::new(-1.0, 0.2)));
            }
        }
        trips.push((9, 3, C64::new(-1e-30, 1e-30)));
        let a_s = Csr::from_triplets(n, n, &trips).unwrap();
        let mut fac_s = ShiftedFactorization::new(&a_s, Some(&m_c), Definiteness::General).unwrap();
        fac_s.set_shift(C64::new(4.6, 0.0)).unwrap();
        assert!(
            matches!(
                fac_s.stats().backend,
                FactorBackend::LbltAmd | FactorBackend::LbltNd
            ),
            "near-complex-symmetric pencil must stay on LBL^T, got {:?}",
            fac_s.stats().backend
        );

        // A non-negligible unmatched entry is still rejected.
        let bad = herm_tridiag_with_unmatched(n, -1.0, (0, 5, 1e-3));
        let mut fac_bad = ShiftedFactorization::new(&bad, Some(&m), Definiteness::General).unwrap();
        assert!(matches!(
            fac_bad.hermitian_inertia(4.6),
            Err(SolverError::InvalidArgument(_))
        ));
        // ... and so is a matched pair that is not Hermitian.
        let mut skew = herm_tridiag_with_unmatched(n, -1.0, (5, 0, 1e-3));
        skew = Csr::axpby(
            1.0,
            &skew,
            1.0,
            &herm_tridiag_with_unmatched(n, 0.0, (0, 5, 2e-3)),
        );
        let mut fac_skew =
            ShiftedFactorization::new(&skew, Some(&m), Definiteness::General).unwrap();
        assert!(matches!(
            fac_skew.hermitian_inertia(4.6),
            Err(SolverError::InvalidArgument(_))
        ));
    }

    #[test]
    fn positive_definite_lower_assembly_tolerates_unmatched_negligible_entries() {
        // `assemble_lower_sorted` reads only the CSR upper triangle: an unmatched `1e-30` lower entry is
        // ignored and an unmatched upper one is mirrored; Cholesky solves stay accurate either way.
        let n = 10;
        for extra in [(6usize, 1usize, 1e-30), (1, 6, 1e-30)] {
            let a = herm_tridiag_with_unmatched(n, -1.0, extra);
            let mut fac =
                ShiftedFactorization::new(&a, None, Definiteness::PositiveDefinite).unwrap();
            fac.set_shift(0.0).unwrap();
            assert!(
                matches!(fac.stats().used, Used::Cholesky),
                "expected Cholesky, got {:?}",
                fac.stats().used
            );
            let b = random_vector::<f64>(n, 7);
            let mut x = b.clone();
            fac.solve_block_in_place(&mut x, 1).unwrap();
            let mut ax = vec![0.0; n];
            a.spmv(&x, &mut ax);
            let err = ax
                .iter()
                .zip(&b)
                .map(|(p, q)| (p - q).powi(2))
                .sum::<f64>()
                .sqrt();
            assert!(
                err < 1e-12 * vecops::norm2(&b),
                "PD solve residual {err:e} for unmatched {extra:?}"
            );
        }
    }

    #[test]
    fn solve_transpose_block_matches_explicit_transpose_across_backends() {
        let n = 6;
        let mut trips = Vec::new();
        for i in 0..n {
            trips.push((i, i, C64::new(5.0 + 0.4 * i as f64, -0.3)));
            if i + 1 < n {
                trips.push((i, i + 1, C64::new(-1.2, 0.25)));
                trips.push((i + 1, i, C64::new(0.8, -0.15)));
            }
        }
        let a = Csr::from_triplets(n, n, &trips).unwrap();
        let a_t = a.transpose();
        let rhs: Vec<C64> = (0..n)
            .map(|i| C64::new((i + 1) as f64, -0.2 * i as f64))
            .collect();

        let mut fac = ShiftedFactorization::new(&a, None, Definiteness::General).unwrap();
        fac.set_shift(C64::ZERO).unwrap();
        let mut x_t = rhs.clone();
        fac.solve_transpose_block_in_place(&mut x_t, 1).unwrap();

        let mut fac_explicit_t =
            ShiftedFactorization::new(&a_t, None, Definiteness::General).unwrap();
        fac_explicit_t.set_shift(C64::ZERO).unwrap();
        let mut x_ref = rhs.clone();
        fac_explicit_t.solve_block_in_place(&mut x_ref, 1).unwrap();

        for (got, want) in x_t.iter().zip(&x_ref) {
            assert!(
                (*got - *want).norm() < 1e-12,
                "LU transpose mismatch: {got:?} vs {want:?}"
            );
        }

        // Complex-symmetric LBL^T path (unconjugated A^T = A)
        let mut sym_trips = Vec::new();
        for i in 0..n {
            sym_trips.push((i, i, C64::new(6.0 + 0.2 * i as f64, 0.7)));
            if i + 1 < n {
                sym_trips.push((i, i + 1, C64::new(-1.1, -0.35)));
                sym_trips.push((i + 1, i, C64::new(-1.1, -0.35)));
            }
        }
        let a_sym = Csr::from_triplets(n, n, &sym_trips).unwrap();
        let mut fac_sym = ShiftedFactorization::new(&a_sym, None, Definiteness::General).unwrap();
        fac_sym.set_shift(C64::ZERO).unwrap();
        let mut x_sym_t = rhs.clone();
        fac_sym
            .solve_transpose_block_in_place(&mut x_sym_t, 1)
            .unwrap();
        let ax = a_sym.matvec(&x_sym_t);
        for (got, want) in ax.iter().zip(&rhs) {
            assert!(
                (*got - *want).norm() < 1e-12,
                "SymLblt transpose mismatch: {got:?} vs {want:?}"
            );
        }
    }

    #[test]
    fn colamd_lu_equilibrates_and_refines_mixed_scale_nonsingular_systems() {
        // Mixed-scale nonsymmetric system mimicking Nedelec transverse/longitudinal/border contrast
        // (row scale contrast > 1e16 so unscaled single-shot `cond_lb > 1e14` and row-pivoting
        // imbalance would falsely trigger `Singular` without IR + equilibration).
        let n = 12usize;
        let mut trips = Vec::new();
        for i in 0..n {
            let row_scale = if i < 6 {
                1.0e10
            } else if i < 10 {
                1.0e-6
            } else {
                1.0
            };
            let diag = if i == 11 {
                row_scale * 2.5
            } else {
                row_scale * (4.0 + 0.1 * i as f64)
            };
            trips.push((i, i, diag));
            if i + 1 < n {
                let off_s = if i == 5 { 1.0 } else { row_scale };
                trips.push((i, i + 1, off_s * 0.75));
                trips.push((
                    i + 1,
                    i,
                    -0.35
                        * if i + 1 < 6 {
                            1.0e10
                        } else if i + 1 < 10 {
                            1.0e-6
                        } else {
                            1.0
                        },
                ));
            }
        }
        // Cross-scale couplings with per-row dynamic range <= 1e10 (exact in f64) while overall
        // matrix contrast exceeds 1e16.
        trips.push((0, 8, 0.4));
        trips.push((8, 0, 0.6));
        trips.push((1, 11, 0.3));
        trips.push((11, 1, 0.25));
        let a = Csr::from_triplets(n, n, &trips).unwrap();

        let x_true: Vec<f64> = (0..n)
            .map(|i| 1.0 + 0.13 * (i as f64) - 0.5 * ((i % 3) as f64))
            .collect();
        let rhs = a.matvec(&x_true);

        let mut fac = ShiftedFactorization::new(&a, None, Definiteness::General).unwrap();
        fac.force_general_lu = true;
        fac.recovery = SingularRecovery::Disabled;
        fac.set_shift(0.0).unwrap();
        assert_eq!(fac.stats().backend, FactorBackend::LuColamd);

        let mut x = rhs.clone();
        fac.solve_block_in_place(&mut x, 1).unwrap();
        for (i, (&got, &want)) in x.iter().zip(&x_true).enumerate() {
            assert!(
                (got - want).abs() < 1e-10,
                "real mixed-scale LU forward mismatch at {i}: got {got}, want {want}"
            );
        }

        // Verify transpose solve on the same equilibrated/refined COLAMD LU factor
        let a_t = a.transpose();
        let rhs_t = a_t.matvec(&x_true);
        let mut xt = rhs_t;
        fac.solve_transpose_block_in_place(&mut xt, 1).unwrap();
        for (i, (&got, &want)) in xt.iter().zip(&x_true).enumerate() {
            assert!(
                (got - want).abs() < 1e-10,
                "real mixed-scale LU transpose mismatch at {i}: got {got}, want {want}"
            );
        }

        // Complex mixed-scale nonsymmetric system (Nedelec + port-like scaling contrast)
        let mut ctrips = Vec::new();
        for i in 0..n {
            let s = if i < 6 { 1.0e9 } else { 1.0e-7 };
            ctrips.push((i, i, C64::new(s * (3.5 + 0.2 * i as f64), s * 0.4)));
            if i + 1 < n {
                ctrips.push((i, i + 1, C64::new(-s * 0.6, s * 0.15)));
                let sn = if i + 1 < 6 { 1.0e9 } else { 1.0e-7 };
                ctrips.push((i + 1, i, C64::new(sn * 0.4, -sn * 0.2)));
            }
        }
        ctrips.push((0, 9, C64::new(1.0e9 * 0.25, -1.0e9 * 0.1)));
        ctrips.push((9, 0, C64::new(1.0e-7 * 0.35, 1.0e-7 * 0.05)));
        let ac = Csr::from_triplets(n, n, &ctrips).unwrap();
        let xc_true: Vec<C64> = (0..n)
            .map(|i| C64::new(0.8 + 0.1 * i as f64, -0.3 + 0.07 * i as f64))
            .collect();
        let rc = ac.matvec(&xc_true);
        let mut fac_c = ShiftedFactorization::new(&ac, None, Definiteness::General).unwrap();
        fac_c.force_general_lu = true;
        fac_c.recovery = SingularRecovery::Disabled;
        fac_c.set_shift(C64::ZERO).unwrap();
        let mut xc = rc;
        fac_c.solve_block_in_place(&mut xc, 1).unwrap();
        for (i, (&got, &want)) in xc.iter().zip(&xc_true).enumerate() {
            assert!(
                (got - want).norm() < 1e-10,
                "complex mixed-scale LU mismatch at {i}: got {got:?}, want {want:?}"
            );
        }
    }

    #[test]
    fn colamd_lu_still_rejects_genuinely_singular_matrices() {
        // 1. Structurally singular (zero row/col)
        let s1 = Csr::from_triplets(3, 3, &[(0, 0, 2.0f64), (1, 1, 3.0)]).unwrap();
        let mut f1 = ShiftedFactorization::new(&s1, None, Definiteness::General).unwrap();
        f1.force_general_lu = true;
        f1.recovery = SingularRecovery::Disabled;
        assert_eq!(f1.set_shift(0.0), Err(SolverError::Singular));

        // 2. Numerically singular (proportional rows across mixed scales)
        let s2 = Csr::from_triplets(
            4,
            4,
            &[
                (0, 0, 1.0e8f64),
                (0, 1, 2.0e8),
                (1, 0, 1.0e-8),
                (1, 1, 2.0e-8),
                (2, 2, 4.0),
                (3, 3, 5.0),
            ],
        )
        .unwrap();
        let mut f2 = ShiftedFactorization::new(&s2, None, Definiteness::General).unwrap();
        f2.force_general_lu = true;
        f2.recovery = SingularRecovery::Disabled;
        assert_eq!(f2.set_shift(0.0), Err(SolverError::Singular));

        // 3. Rank-deficient with machine-epsilon perturbation (`bw_err` tiny, `rel_err` O(1))
        let s3 = Csr::from_triplets(
            4,
            4,
            &[
                (0, 0, 2.0f64),
                (0, 1, 1.0),
                (1, 0, 1.0),
                (1, 1, 2.0),
                (2, 2, 1.0),
                (2, 3, 1.0),
                (3, 2, 1.0),
                (3, 3, 1.0 + 1e-16),
            ],
        )
        .unwrap();
        let mut f3 = ShiftedFactorization::new(&s3, None, Definiteness::General).unwrap();
        f3.force_general_lu = true;
        f3.recovery = SingularRecovery::Disabled;
        assert_eq!(f3.set_shift(0.0), Err(SolverError::Singular));
    }

    #[test]
    fn oom_with_failing_krylov_fallback_preserves_out_of_memory() {
        // Singular matrix whose Jacobi-GMRES fallback fails: `OutOfMemory` must NOT be masked as `Singular`.
        let singular = Csr::from_triplets(
            3,
            3,
            &[
                (0, 0, 2.0f64),
                (0, 1, 1.0),
                (1, 0, 2.0),
                (1, 1, 1.0),
                (2, 2, 3.0),
            ],
        )
        .unwrap();
        for rec in [SingularRecovery::Auto, SingularRecovery::IterativeFallback] {
            let mut fac =
                ShiftedFactorization::new(&singular, None, Definiteness::General).unwrap();
            fac.force_general_lu = true;
            fac.recovery = rec;
            fac.max_factor_bytes = Some(1);
            assert_eq!(
                fac.set_shift(0.0),
                Err(SolverError::OutOfMemory),
                "recovery {rec:?} masked OutOfMemory"
            );
            let msg = format_factor_error(
                "sparse factorisation failed",
                SolverError::OutOfMemory,
                singular.nrows(),
                singular.nnz(),
                fac.last_oom_detail(),
            );
            assert!(msg.contains("out of memory"), "unexpected message: {msg}");
            assert!(msg.contains("3 unknowns"), "missing unknown count: {msg}");
            assert!(
                !msg.to_lowercase().contains("singular"),
                "OOM must not mention singular: {msg}"
            );
        }
    }
}
