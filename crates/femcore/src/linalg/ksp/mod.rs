//! Krylov linear solvers (the role of PETSc `KSP`) for real and complex systems.
//!
//! * [`Cg`]: preconditioned conjugate gradients; [`CgKind::Hermitian`] for Hermitian positive
//!   definite systems, [`CgKind::Symmetric`] = **COCG** (conjugate gradients with the bilinear
//!   form `xᵀy`, no conjugation) for complex *symmetric* systems such as PML problems. PETSc's
//!   `KSPCG` with `-ksp_cg_type symmetric` is the same algorithm.
//! * [`Gmres`]: restarted GMRES(m) with left or right preconditioning and the flexible variant
//!   (FGMRES, needed when the preconditioner changes from step to step, e.g. inner iterations or
//!   AMG with different cycles).
//! * [`GcroDr`]: GMRES with Krylov-subspace recycling (always available).
//! * Under `extra-solvers`: `Minres` (Hermitian indefinite), `Bicgstab` (general non-Hermitian),
//!   `Cocr` (complex symmetric smoother than COCG), `Idrs` (IDR(s)), and `Qmr` (quasi-minimal residual).
//!
//! Defaults, norms and the convergence test follow PETSc 3.19 (`rtol 1e-5`, `atol 1e-50`,
//! `dtol 1e4`, `max_it 10000`; CG monitors the preconditioned residual norm; GMRES restarts
//! every 30 iterations with left preconditioning and classical Gram–Schmidt), so iteration
//! counts can be compared with PETSc one to one (`harness/`).

#[cfg(feature = "extra-solvers")]
mod bicgstab;
mod cg;
#[cfg(feature = "extra-solvers")]
mod cocr;
mod gcrodr;
mod gmres;
#[cfg(feature = "extra-solvers")]
mod idrs;
#[cfg(feature = "extra-solvers")]
mod minres;
#[cfg(feature = "extra-solvers")]
mod qmr;

#[cfg(feature = "extra-solvers")]
pub use bicgstab::{Bicgstab, BicgstabOptions};
pub use cg::{Cg, CgKind, CgNorm, CgOptions};
#[cfg(feature = "extra-solvers")]
pub use cocr::{Cocr, CocrOptions};
pub use gcrodr::{GcroDr, GcroDrOptions, GcroDrStats};
pub use gmres::{Gmres, GmresOptions, Orthogonalization, PcSide};
#[cfg(feature = "extra-solvers")]
pub use idrs::{Idrs, IdrsOptions};
#[cfg(feature = "extra-solvers")]
pub use minres::{Minres, MinresOptions};
#[cfg(feature = "extra-solvers")]
pub use qmr::{Qmr, QmrOptions};

use crate::linalg::scalar::Scalar;

/// Why a solve stopped (PETSc `KSPConvergedReason`, the cases that can occur here).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConvergedReason {
    /// `‖r‖ ≤ rtol · ‖r₀‖`.
    Rtol,
    /// `‖r‖ < atol`.
    Atol,
    DivergedIts,
    /// `‖r‖ ≥ dtol · ‖r₀‖`.
    DivergedDtol,
    /// Breakdown (GMRES, COCG `pᵀAp = 0`) or non-finite scalar.
    DivergedBreakdown,
    /// Hermitian CG saw `pᴴAp ≤ 0`: `A` is not positive definite.
    DivergedIndefiniteMat,
    /// Hermitian CG saw `rᴴM⁻¹r` change sign: `M` is not positive definite.
    DivergedIndefinitePc,
    DivergedNanOrInf,
    /// Residual norm failed to decrease by at least 1% over the sliding stagnation window.
    DivergedStagnation,
}

impl ConvergedReason {
    pub fn is_converged(self) -> bool {
        matches!(self, ConvergedReason::Rtol | ConvergedReason::Atol)
    }

    pub fn is_diverged(self) -> bool {
        matches!(
            self,
            ConvergedReason::DivergedIts
                | ConvergedReason::DivergedDtol
                | ConvergedReason::DivergedBreakdown
                | ConvergedReason::DivergedIndefiniteMat
                | ConvergedReason::DivergedIndefinitePc
                | ConvergedReason::DivergedNanOrInf
                | ConvergedReason::DivergedStagnation
        )
    }
}

impl std::fmt::Display for ConvergedReason {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ConvergedReason::Rtol => write!(f, "converged (rtol)"),
            ConvergedReason::Atol => write!(f, "converged (atol)"),
            ConvergedReason::DivergedIts => write!(f, "diverged (max iterations)"),
            ConvergedReason::DivergedDtol => write!(f, "diverged (dtol)"),
            ConvergedReason::DivergedBreakdown => write!(f, "diverged (breakdown)"),
            ConvergedReason::DivergedIndefiniteMat => write!(f, "diverged (indefinite matrix)"),
            ConvergedReason::DivergedIndefinitePc => {
                write!(f, "diverged (indefinite preconditioner)")
            }
            ConvergedReason::DivergedNanOrInf => write!(f, "diverged (NaN or Inf)"),
            ConvergedReason::DivergedStagnation => write!(f, "diverged (stagnation)"),
        }
    }
}

/// Result of a linear solve.
#[derive(Debug, Clone)]
pub struct SolveInfo {
    pub iterations: usize,
    pub reason: ConvergedReason,
    /// The monitored residual norm at exit (see each solver's norm/side option).
    pub residual_norm: f64,
    /// One entry per iteration (index 0 is the initial norm) if `record_history` is set: the
    /// convergence-history log used to compare with PETSc's `-ksp_monitor`.
    pub history: Vec<f64>,
    pub matvecs: usize,
    pub pc_applies: usize,
}

/// Convergence tolerances (PETSc `KSPSetTolerances`).
#[derive(Debug, Clone, Copy)]
pub struct Tolerances {
    pub rtol: f64,
    pub atol: f64,
    pub dtol: f64,
    pub max_it: usize,
}

impl Default for Tolerances {
    fn default() -> Self {
        Self {
            rtol: 1e-5,
            atol: 1e-50,
            dtol: 1e4,
            max_it: 10_000,
        }
    }
}

/// PETSc `KSPConvergedDefault`.
#[derive(Debug, Clone)]
pub(crate) struct ConvTest {
    tol: Tolerances,
    rnorm0: f64,
    ttol: f64,
}

impl ConvTest {
    pub(crate) fn new(tol: Tolerances) -> Self {
        Self {
            tol,
            rnorm0: 0.0,
            ttol: 0.0,
        }
    }
    pub(crate) fn set_reference(&mut self, rnorm0: f64) {
        self.rnorm0 = rnorm0;
        self.ttol = (self.tol.rtol * rnorm0).max(self.tol.atol);
    }
    pub(crate) fn rnorm0(&self) -> f64 {
        self.rnorm0
    }
    pub(crate) fn check(&self, rnorm: f64) -> Option<ConvergedReason> {
        if !rnorm.is_finite() {
            Some(ConvergedReason::DivergedNanOrInf)
        } else if rnorm <= self.ttol {
            Some(if rnorm < self.tol.atol {
                ConvergedReason::Atol
            } else {
                ConvergedReason::Rtol
            })
        } else if rnorm >= self.tol.dtol * self.rnorm0 {
            Some(ConvergedReason::DivergedDtol)
        } else {
            None
        }
    }
}

/// Sliding-window residual stagnation detector for Krylov solvers (`GMRES`, `GCRO-DR`).
///
/// After at least `60` iterations have completed, flags stagnation when the current residual
/// norm has not decreased by at least `1%` over the preceding `50` iterations
/// (`res_now > 0.99 * res_prev_50`), skipping zero residuals and residuals already below
/// `1e-3 * rtol`.
#[derive(Debug, Clone)]
pub(crate) struct StagnationMonitor {
    window: std::collections::VecDeque<f64>,
}

impl StagnationMonitor {
    const MIN_ITERS: usize = 60;
    const WINDOW: usize = 50;
    const DECAY_THRESHOLD: f64 = 0.99;

    pub(crate) fn new(res0: f64) -> Self {
        let mut window = std::collections::VecDeque::with_capacity(Self::WINDOW + 1);
        if res0.is_finite() {
            window.push_back(res0);
        }
        Self { window }
    }

    pub(crate) fn record_and_check(&mut self, its: usize, res_now: f64, rtol: f64) -> bool {
        if !res_now.is_finite() {
            return false;
        }
        self.window.push_back(res_now);
        while self.window.len() > Self::WINDOW + 1 {
            self.window.pop_front();
        }
        if its < Self::MIN_ITERS || self.window.len() < Self::WINDOW + 1 {
            return false;
        }
        if res_now == 0.0 || res_now < 1e-3 * rtol {
            return false;
        }
        let res_prev = self.window.front().copied().unwrap_or(res_now);
        res_now > Self::DECAY_THRESHOLD * res_prev
    }
}

pub(crate) fn ensure_len<T: Scalar>(v: &mut Vec<T>, n: usize) {
    if v.len() != n {
        v.clear();
        v.resize(n, T::ZERO);
    }
}
