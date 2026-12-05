//! **Mixed-precision shifted factorisation** with stationary iterative refinement and Carson–Higham
//! GMRES-IR (port item S3): the sparse LU of `A − σB` is computed in single precision (`f32` for
//! real, `Complex<f32>` for complex matrices) — about half the factor memory and a faster
//! factorisation — and every solve is refined in double precision.
//!
//! When stationary IR slows (`κ(A − σB) ~ 10⁶–10¹¹`), the solver automatically switches to
//! Carson–Higham GMRES-IR (`GMRES(16)` right-preconditioned by the single-precision LU). If the
//! matrix is singular in single precision or GMRES-IR fails to reach the double-precision
//! backward-error floor, the single-precision factor is **dropped before allocating** the
//! double-precision [`ShiftedFactorization`] fallback (`MixedState`), keeping peak memory low
//! while guaranteeing accuracy. [`MixedStats`] reports refinement, GMRES-IR, and fallback counts.
//!
//! Implements [`ShiftedSolver`] and is `Send + Sync`, so it can replace [`ShiftedFactorization`]
//! in [`DirectSolver`](crate::linalg::driver::DirectSolver), `SparseDrivenSolver`, and
//! shift-and-invert eigensolvers.

use crate::linalg::csr::Csr;
use crate::linalg::direct::{
    assemble, Definiteness, FactorBackend, FactorStats, ShiftedFactorization, ShiftedSolver,
    SingularRecovery, SolverError, ThreadPolicy, Used,
};
use crate::linalg::faer_glue::{clear_upper_vector_state, FaerScalar};
use crate::linalg::ksp::{Gmres, GmresOptions, Orthogonalization, PcSide, Tolerances};
use crate::linalg::linop::{LinearOperator, Preconditioner};
use crate::linalg::scalar::C64;
use crate::linalg::vecops::{self, norm2};
use faer::dyn_stack::{MemBuffer, MemStack};
use faer::sparse::linalg::lu::{factorize_symbolic_lu, LuRef, NumericLu, SymbolicLu};
use faer::sparse::SparseColMatRef;
use faer::sparse::SymbolicSparseColMatRef;
use faer::traits::ComplexField;
use faer::{Conj, MatMut, Par};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Mutex, RwLock};
use std::time::Instant;

/// Scalars with a single-precision counterpart usable by `faer`.
pub trait LowPrecision: FaerScalar {
    type Low: ComplexField + Copy;
    fn to_low(self) -> Self::Low;
    fn from_low(l: Self::Low) -> Self;
}

impl LowPrecision for f64 {
    type Low = f32;
    fn to_low(self) -> f32 {
        self as f32
    }
    fn from_low(l: f32) -> f64 {
        l as f64
    }
}

impl LowPrecision for C64 {
    type Low = faer::c32;
    fn to_low(self) -> faer::c32 {
        faer::c32::new(self.re as f32, self.im as f32)
    }
    fn from_low(l: faer::c32) -> C64 {
        C64::new(l.re as f64, l.im as f64)
    }
}

#[derive(Debug, Clone, Copy, Default)]
pub struct MixedStats {
    /// Right-hand sides solved through refinement (stationary IR or GMRES-IR).
    pub refined_solves: usize,
    /// Right-hand sides solved through Carson–Higham GMRES-IR.
    pub gmres_ir_solves: usize,
    /// Right-hand sides handled by the double-precision fallback.
    pub fallback_solves: usize,
    /// Total refinement steps (one single-precision solve each).
    pub refinement_steps: usize,
    /// Single-precision factorisations that failed (singular in `f32`) and numeric factorisations done.
    pub low_factor_failures: usize,
    pub low_factor_secs: f64,
}

enum MixedState<T: LowPrecision> {
    Empty,
    Low(Box<NumericLu<u32, T::Low>>),
    Exact(Box<ShiftedFactorization<T>>),
}

pub struct MixedPrecisionLu<T: LowPrecision> {
    n: usize,
    a: Csr<T>,
    b: Option<Csr<T>>,
    col_ptr: Vec<u32>,
    row_idx: Vec<u32>,
    a_vals: Vec<T>,
    b_vals: Vec<T>,
    sym: Option<SymbolicLu<u32>>,
    sigma: T,
    a_norm_1: f64,
    /// Required drop of the residual per refinement step.
    pub min_contraction: f64,
    pub max_refine: usize,
    /// Relative residual to reach (default 1e-13).
    pub tol: f64,
    /// Parallelism of the single-precision factorisation and solves (same defaults as [`ShiftedFactorization`]).
    pub threads: ThreadPolicy,
    /// Singular recovery policy used if `exact_solve` escalates to double precision.
    pub exact_recovery: SingularRecovery,
    state: RwLock<MixedState<T>>,
    stats: Mutex<MixedStats>,
    solve_count: AtomicUsize,
    base: FactorStats,
}

struct MixedShiftedOp<'a, T: LowPrecision> {
    parent: &'a MixedPrecisionLu<T>,
}

impl<T: LowPrecision> LinearOperator<T> for MixedShiftedOp<'_, T> {
    fn dim(&self) -> usize {
        self.parent.n
    }
    fn apply(&self, x: &[T], y: &mut [T]) {
        self.parent.apply_shifted(x, y);
    }
}

struct MixedLowPc<'a, T: LowPrecision> {
    n: usize,
    sym: &'a SymbolicLu<u32>,
    num: &'a NumericLu<u32, T::Low>,
    par: Par,
}

impl<T: LowPrecision> Preconditioner<T> for MixedLowPc<'_, T> {
    fn apply(&self, r: &[T], z: &mut [T]) {
        let rn = norm2(r);
        if rn == 0.0 || !rn.is_finite() {
            z.fill(T::ZERO);
            return;
        }
        let scale = 1.0 / rn;
        let mut low: Vec<T::Low> = r.iter().map(|v| v.scale(scale).to_low()).collect();
        let mut mem = MemBuffer::new(self.sym.solve_in_place_scratch::<T::Low>(1, self.par));
        let m = MatMut::from_column_major_slice_mut(&mut low, self.n, 1);
        LuRef::new_unchecked(self.sym, self.num).solve_in_place_with_conj(
            Conj::No,
            m,
            self.par,
            MemStack::new(&mut mem),
        );
        clear_upper_vector_state();
        for (zi, &li) in z.iter_mut().zip(&low) {
            *zi = T::from_low(li).scale(rn);
        }
    }
}

impl<T: LowPrecision> MixedPrecisionLu<T> {
    pub fn new(a: &Csr<T>, b: Option<&Csr<T>>) -> Result<Self, SolverError> {
        let asm = assemble(a, b, false)?;
        Ok(Self {
            n: a.nrows(),
            a: a.clone(),
            b: b.cloned(),
            col_ptr: asm.col_ptr,
            row_idx: asm.row_idx,
            a_vals: asm.a,
            b_vals: asm.b,
            sym: None,
            sigma: T::ZERO,
            a_norm_1: 0.0,
            min_contraction: 0.5,
            max_refine: 12,
            tol: 1e-13,
            threads: ThreadPolicy::default(),
            exact_recovery: SingularRecovery::Auto,
            state: RwLock::new(MixedState::Empty),
            stats: Mutex::new(MixedStats::default()),
            solve_count: AtomicUsize::new(0),
            base: FactorStats {
                analyse_secs: 0.0,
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
        })
    }

    pub fn mixed_stats(&self) -> MixedStats {
        *self.stats.lock().unwrap()
    }

    /// Returns `true` when the single-precision LU factor is currently held in memory (dropped once double-precision fallback triggers).
    pub fn low_factor_active(&self) -> bool {
        matches!(*self.state.read().unwrap(), MixedState::Low(_))
    }

    /// Replaces the numeric matrices `A` (and optional `B`), reusing the cached symbolic analysis when the union sparsity pattern matches.
    pub fn replace_matrices(&mut self, a: &Csr<T>, b: Option<&Csr<T>>) -> Result<(), SolverError> {
        if a.nrows() != self.n || a.ncols() != self.n {
            return Err(SolverError::InvalidArgument(
                "matrix dimension does not match mixed solver",
            ));
        }
        let asm = assemble(a, b, false)?;
        if asm.col_ptr != self.col_ptr || asm.row_idx != self.row_idx {
            self.sym = None;
            self.col_ptr = asm.col_ptr;
            self.row_idx = asm.row_idx;
        }
        self.a = a.clone();
        self.b = b.cloned();
        self.a_vals = asm.a;
        self.b_vals = asm.b;
        *self.state.write().unwrap() = MixedState::Empty;
        self.base.used = Used::None;
        Ok(())
    }

    fn pattern(&self) -> SymbolicSparseColMatRef<'_, u32> {
        SymbolicSparseColMatRef::new_checked(self.n, self.n, &self.col_ptr, None, &self.row_idx)
    }

    /// `y ← (A − σB) x` in working precision.
    fn apply_shifted(&self, x: &[T], y: &mut [T]) {
        self.a.spmv(x, y);
        if let Some(b) = &self.b {
            let mut t = vec![T::ZERO; self.n];
            b.spmv(x, &mut t);
            for (yi, ti) in y.iter_mut().zip(&t) {
                *yi -= self.sigma * *ti;
            }
        } else {
            for (yi, xi) in y.iter_mut().zip(x) {
                *yi -= self.sigma * *xi;
            }
        }
    }

    fn solve_low_with(
        &self,
        sym: &SymbolicLu<u32>,
        num: &NumericLu<u32, T::Low>,
        v: &mut [T::Low],
    ) {
        let par = self.threads.solve.par();
        let mut mem = MemBuffer::new(sym.solve_in_place_scratch::<T::Low>(1, par));
        let m = MatMut::from_column_major_slice_mut(v, self.n, 1);
        LuRef::new_unchecked(sym, num).solve_in_place_with_conj(
            Conj::No,
            m,
            par,
            MemStack::new(&mut mem),
        );
        clear_upper_vector_state();
    }

    fn exact_solve(&self, col: &mut [T]) -> Result<(), SolverError> {
        let mut slot = self.state.write().unwrap();
        if let MixedState::Exact(exact) = &*slot {
            exact.solve_block_in_place(col, 1)?;
            self.stats.lock().unwrap().fallback_solves += 1;
            self.solve_count.fetch_add(1, Ordering::Relaxed);
            return Ok(());
        }
        // Drop single-precision LU factors BEFORE allocating the double-precision factorization
        // so peak resident memory never holds both simultaneously.
        *slot = MixedState::Empty;
        let mut f = ShiftedFactorization::new(&self.a, self.b.as_ref(), Definiteness::General)?;
        f.recovery = self.exact_recovery;
        f.set_shift(self.sigma)?;
        f.solve_block_in_place(col, 1)?;
        *slot = MixedState::Exact(Box::new(f));
        self.stats.lock().unwrap().fallback_solves += 1;
        self.solve_count.fetch_add(1, Ordering::Relaxed);
        Ok(())
    }

    /// Stationary IR followed by Carson–Higham GMRES-IR when stationary contraction slows.
    fn refine_with_low(
        &self,
        num: &NumericLu<u32, T::Low>,
        rhs: &[T],
        x: &mut [T],
    ) -> Result<bool, SolverError> {
        let n = self.n;
        let bn = norm2(rhs);
        x.fill(T::ZERO);
        if bn == 0.0 {
            return Ok(true);
        }
        if !bn.is_finite() || self.max_refine == 0 {
            return Ok(false);
        }
        let sym = self.sym.as_ref().ok_or(SolverError::NotFactored)?;
        let mut r = rhs.to_vec();
        let mut prev = bn;
        let mut ax = vec![T::ZERO; n];
        let mut steps = 0usize;
        let mut ok = false;
        let mut used_gmres_ir = false;

        // Phase 1: fast stationary iterative refinement while residual contracts strongly.
        for _ in 0..self.max_refine {
            if crate::progress::is_cancelled() {
                return Err(SolverError::Cancelled);
            }
            let rn = norm2(&r);
            if rn == 0.0 {
                ok = true;
                break;
            }
            let scale = 1.0 / rn;
            let mut low: Vec<T::Low> = r.iter().map(|v| v.scale(scale).to_low()).collect();
            self.solve_low_with(sym, num, &mut low);
            for (xi, l) in x.iter_mut().zip(&low) {
                *xi += T::from_low(*l).scale(rn);
            }
            steps += 1;
            self.apply_shifted(x, &mut ax);
            for i in 0..n {
                r[i] = rhs[i] - ax[i];
            }
            let new = norm2(&r);
            if !new.is_finite() {
                self.stats.lock().unwrap().refinement_steps += steps;
                return Ok(false);
            }
            if new <= self.tol * bn {
                ok = true;
                break;
            }
            if new > self.min_contraction.min(0.05) * prev {
                break; // Stationary IR is slowing; escalate to Carson–Higham GMRES-IR.
            }
            prev = new;
        }

        // Phase 2: Carson–Higham GMRES-IR (`GMRES(16)` right-preconditioned by `f32` LU).
        if !ok && self.max_refine >= 4 {
            let op = MixedShiftedOp { parent: self };
            let pc = MixedLowPc {
                n,
                sym,
                num,
                par: self.threads.solve.par(),
            };
            let mut prev_gmres = norm2(&r);
            let mut dx = vec![T::ZERO; n];
            let restart = 16usize.min(n).max(1);
            for outer in 0..2 {
                if crate::progress::is_cancelled() {
                    return Err(SolverError::Cancelled);
                }
                let mut gmres = Gmres::new(GmresOptions {
                    tol: Tolerances {
                        rtol: self.tol,
                        atol: 1e-30 * bn,
                        dtol: 1e4,
                        max_it: 32,
                    },
                    restart,
                    side: PcSide::Right,
                    orthog: Orthogonalization::ModifiedGramSchmidt,
                    ..GmresOptions::default()
                });
                let info = gmres.solve(&op, &pc, &r, &mut dx);
                steps += info.pc_applies;
                if !dx.iter().all(|v| v.is_finite()) {
                    break;
                }
                vecops::axpy(T::ONE, &dx, x);
                self.apply_shifted(x, &mut ax);
                for i in 0..n {
                    r[i] = rhs[i] - ax[i];
                }
                let new = norm2(&r);
                if !new.is_finite() {
                    break;
                }
                let x_norm = norm2(x);
                let tight_bwd = 4.0 * f64::EPSILON * (bn + self.a_norm_1 * x_norm);
                let bwd_bound = 16.0 * f64::EPSILON * (bn + self.a_norm_1 * x_norm);
                if new <= self.tol * bn
                    || (outer == 0 && new <= tight_bwd)
                    || (outer == 1 && new <= bwd_bound)
                {
                    ok = true;
                    used_gmres_ir = true;
                    break;
                }
                if new > 0.9 * prev_gmres && new > bwd_bound {
                    break;
                }
                prev_gmres = new;
            }
        }

        let mut st = self.stats.lock().unwrap();
        st.refinement_steps += steps;
        if ok {
            st.refined_solves += 1;
            if used_gmres_ir {
                st.gmres_ir_solves += 1;
            }
        }
        Ok(ok)
    }
}

impl<T: LowPrecision> ShiftedSolver<T> for MixedPrecisionLu<T> {
    fn dim(&self) -> usize {
        self.n
    }

    fn set_shift(&mut self, sigma: T) -> Result<(), SolverError> {
        crate::progress::check().map_err(|_| SolverError::Cancelled)?;
        self.sigma = sigma;
        *self.state.write().unwrap() = MixedState::Empty;
        if self.sym.is_none() {
            let t0 = Instant::now();
            self.sym = Some(
                factorize_symbolic_lu(self.pattern(), Default::default())
                    .map_err(|_| SolverError::OutOfMemory)?,
            );
            self.base.analyse_secs += t0.elapsed().as_secs_f64();
            self.base.symbolic_count += 1;
        }
        let mut vals = Vec::with_capacity(self.a_vals.len());
        let mut norm1 = 0.0_f64;
        for c in 0..self.n {
            let start = self.col_ptr[c] as usize;
            let end = self.col_ptr[c + 1] as usize;
            let mut col_sum = 0.0_f64;
            for k in start..end {
                let v = self.a_vals[k] - sigma * self.b_vals[k];
                col_sum += v.modulus();
                vals.push(v.to_low());
            }
            norm1 = norm1.max(col_sum);
        }
        self.a_norm_1 = norm1;

        let t0 = Instant::now();
        let sym = self.sym.as_ref().unwrap();
        let par = self.threads.factor.par();
        let mut mem =
            MemBuffer::new(sym.factorize_numeric_lu_scratch::<T::Low>(par, Default::default()));
        // (the pattern is built from the fields directly so that `self.state` can be updated cleanly)
        let pattern = SymbolicSparseColMatRef::new_checked(
            self.n,
            self.n,
            &self.col_ptr,
            None,
            &self.row_idx,
        );
        let mat = SparseColMatRef::new(pattern, &vals);
        let mut num = NumericLu::new();
        let res = sym.factorize_numeric_lu::<T::Low>(
            &mut num,
            mat,
            par,
            MemStack::new(&mut mem),
            Default::default(),
        );
        clear_upper_vector_state();
        let secs = t0.elapsed().as_secs_f64();
        let mut low_ok = res.is_ok();
        if low_ok && self.n > 0 {
            if norm1 == 0.0 || !norm1.is_finite() {
                low_ok = false;
            } else {
                let mut probe_low: Vec<T::Low> = (0..self.n)
                    .map(|i| {
                        let v = (((i.wrapping_mul(2654435761) ^ 0x5a5a_a5a5) % 10007) as f64
                            / 5003.5)
                            - 1.0;
                        T::from_f64(v).to_low()
                    })
                    .collect();
                self.solve_low_with(sym, &num, &mut probe_low);
                if !probe_low.iter().all(|&v| T::from_low(v).is_finite()) {
                    low_ok = false;
                }
            }
        }
        self.stats.lock().unwrap().low_factor_secs += secs;
        if low_ok {
            *self.state.write().unwrap() = MixedState::Low(Box::new(num));
            self.base.numeric_secs_last = secs;
            self.base.numeric_secs_total += secs;
            self.base.numeric_count += 1;
            self.base.used = Used::Lu;
            self.base.backend = FactorBackend::LuColamd;
            Ok(())
        } else {
            self.stats.lock().unwrap().low_factor_failures += 1;
            drop(num);
            drop(vals);
            let mut exact =
                ShiftedFactorization::new(&self.a, self.b.as_ref(), Definiteness::General)?;
            if let Err(err) = exact.set_shift(sigma) {
                self.base.used = Used::None;
                self.base.backend = FactorBackend::None;
                *self.state.write().unwrap() = MixedState::Empty;
                return Err(err);
            }
            let es = exact.stats();
            self.base.numeric_secs_last = secs + es.numeric_secs_last;
            self.base.numeric_secs_total += self.base.numeric_secs_last;
            self.base.numeric_count += 1;
            self.base.used = es.used;
            self.base.backend = es.backend;
            self.base.factor_nnz = es.factor_nnz;
            *self.state.write().unwrap() = MixedState::Exact(Box::new(exact));
            Ok(())
        }
    }

    fn solve_block_in_place(&self, rhs: &mut [T], nrhs: usize) -> Result<(), SolverError> {
        crate::progress::check().map_err(|_| SolverError::Cancelled)?;
        if self.base.used == Used::None {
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
        for c in 0..nrhs {
            if crate::progress::is_cancelled() {
                return Err(SolverError::Cancelled);
            }
            let col = &mut rhs[c * n..(c + 1) * n];
            let mut handled = false;
            {
                let guard = self.state.read().unwrap();
                match &*guard {
                    MixedState::Low(num) => {
                        let b = col.to_vec();
                        if self.refine_with_low(num, &b, col)? {
                            self.solve_count.fetch_add(1, Ordering::Relaxed);
                            handled = true;
                        } else {
                            col.copy_from_slice(&b);
                        }
                    }
                    MixedState::Exact(exact) => {
                        exact.solve_block_in_place(col, 1)?;
                        self.stats.lock().unwrap().fallback_solves += 1;
                        self.solve_count.fetch_add(1, Ordering::Relaxed);
                        handled = true;
                    }
                    MixedState::Empty => {}
                }
            }
            if !handled {
                self.exact_solve(col)?;
            }
        }
        Ok(())
    }

    fn stats(&self) -> FactorStats {
        let mut s = self.base;
        s.solves = self.solve_count.load(Ordering::Relaxed);
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linalg::csr::laplacian_1d;

    #[test]
    fn mixed_is_send_and_sync_and_drops_low_before_exact_on_fallback() {
        fn assert_send_sync<U: Send + Sync>() {}
        assert_send_sync::<MixedPrecisionLu<f64>>();
        assert_send_sync::<MixedPrecisionLu<C64>>();

        let n = 120;
        let a = laplacian_1d(n);
        let lam = 2.0 - 2.0 * (5.0 * std::f64::consts::PI / (n as f64 + 1.0)).cos();
        // Force immediate fallback with `max_refine = 0` so single precision refuses refinement.
        let mut mixed = MixedPrecisionLu::new(&a, None).unwrap();
        mixed.max_refine = 0;
        mixed.set_shift(lam * (1.0 + 1e-6)).unwrap();
        assert!(mixed.low_factor_active());

        let mut x = vec![1.0; n];
        mixed.solve_block_in_place(&mut x, 1).unwrap();
        assert!(
            !mixed.low_factor_active(),
            "Low factor must be dropped on fallback"
        );
        assert_eq!(mixed.mixed_stats().fallback_solves, 1);
    }
}
