// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Unified `SolverDiagnostics` and `NumericalErrorBudget` builders for `nyx-sms`.

use femcore::linalg::driver::{CEigPairs, DirectSolveCheck, EigPairs};
use nyx_physics::{DiagBuilder, NumericalErrorBudget, SolverDiagnostics};
use std::ops::{Deref, DerefMut};

/// Accumulator for solver telemetry and error-budget construction across `nyx-sms` studies.
#[derive(Clone, Debug)]
pub(crate) struct SmsDiag(pub DiagBuilder);

impl Deref for SmsDiag {
    type Target = DiagBuilder;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl DerefMut for SmsDiag {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

impl SmsDiag {
    pub(crate) fn new(solver_kind: impl Into<String>) -> Self {
        Self(DiagBuilder::new(solver_kind))
    }

    pub(crate) fn absorb_direct(&mut self, chk: &DirectSolveCheck) {
        self.0.absorb_direct(chk);
    }

    pub(crate) fn from_eig_pairs(solver_kind: impl Into<String>, pairs: &EigPairs) -> Self {
        Self(DiagBuilder::from_eig_pairs(solver_kind, pairs))
    }

    #[allow(dead_code)]
    pub(crate) fn from_complex_eig_pairs(solver_kind: impl Into<String>, pairs: &CEigPairs) -> Self {
        Self(DiagBuilder::from_complex_eig_pairs(solver_kind, pairs))
    }

    pub(crate) fn finish(self) -> (SolverDiagnostics, NumericalErrorBudget) {
        self.0.finish()
    }
}

/// Rigal-Gaches normwise generalized eigenproblem backward error
/// `||A x - lambda B x||_2 / ((||A||_F + |lambda| ||B||_F) ||x||_2 + 1e-300)`.
/// Remains small (`O(eps_mach)`) for exact zero / rigid-body modes where vectorwise `||A x||` vanishes.
pub(crate) fn rigal_gaches_complex_residuals(
    a: &femcore::linalg::csr::CCsr,
    b: &femcore::linalg::csr::CCsr,
    values: &[femcore::linalg::csr::C],
    vectors: &[Vec<femcore::linalg::csr::C>],
) -> Vec<f64> {
    let n = a.nrows();
    if values.is_empty() || n == 0 {
        return Vec::new();
    }
    let a_fro = a.values().iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
    let b_fro = b.values().iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
    let mut ax = vec![femcore::linalg::csr::C::new(0.0, 0.0); n];
    let mut bx = vec![femcore::linalg::csr::C::new(0.0, 0.0); n];
    values
        .iter()
        .zip(vectors)
        .map(|(&lam, x)| {
            let x_norm = x.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
            if x_norm <= 0.0 || !x_norm.is_finite() || !lam.is_finite() {
                return f64::INFINITY;
            }
            a.spmv(x, &mut ax);
            b.spmv(x, &mut bx);
            let rr2: f64 = ax.iter().zip(&bx).map(|(&ai, &bi)| (ai - lam * bi).norm_sqr()).sum();
            let denom = (a_fro + lam.norm() * b_fro) * x_norm + 1e-300;
            rr2.sqrt() / denom
        })
        .collect()
}
