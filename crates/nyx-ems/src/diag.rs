// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Unified `SolverDiagnostics` and `NumericalErrorBudget` builders for `nyx-ems`.

use femcore::linalg::driver::DirectSolveCheck;
use nyx_physics::{DiagBuilder, NumericalErrorBudget, SolverDiagnostics};
use std::ops::{Deref, DerefMut};

/// Accumulator for solver telemetry and error-budget construction across `nyx-ems` studies.
#[derive(Clone, Debug)]
pub(crate) struct EmsDiag(pub DiagBuilder);

impl Deref for EmsDiag {
    type Target = DiagBuilder;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl DerefMut for EmsDiag {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

impl EmsDiag {
    pub(crate) fn new(solver_kind: impl Into<String>) -> Self {
        Self(DiagBuilder::new(solver_kind))
    }

    pub(crate) fn absorb_direct(&mut self, chk: &DirectSolveCheck) {
        self.0.absorb_direct_keep_kind(chk);
    }

    pub(crate) fn finish(self) -> (SolverDiagnostics, NumericalErrorBudget) {
        self.0.finish()
    }
}
