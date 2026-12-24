// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Unified `SolverDiagnostics` and `NumericalErrorBudget` builders for `nyx-ems`.

use femcore::linalg::driver::DirectSolveCheck;
use nyx_physics::{
    DiagBuilder, DiagnosticSeverity, DiagnosticWarning, NumericalErrorBudget, SolveResult, SolverDiagnostics,
};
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

/// Emits a structured `"fewer_modes_found"` warning whenever an EMS eigenmode study returns
/// fewer modes than requested (`P2-4`), unless `"fewer_modes_found"` or `"no_modes_found"` is already recorded.
pub(crate) fn maybe_warn_fewer_modes(problem: &crate::problem::Problem, result: &mut SolveResult) {
    let requested = match &problem.study {
        crate::problem::Study::Modes { n_modes, .. }
        | crate::problem::Study::AxisymmetricModes { n_modes, .. }
        | crate::problem::Study::Cavity { n_modes, .. }
        | crate::problem::Study::Bloch { n_modes, .. } => *n_modes,
        crate::problem::Study::BlochBands(spec) => spec.n_modes,
        _ => return,
    };
    let found = result.solutions.len();
    if found >= requested {
        return;
    }
    let diag = result.diagnostics.get_or_insert_with(SolverDiagnostics::default);
    if diag.warnings.iter().any(|w| {
        matches!(
            w.code.as_str(),
            "fewer_modes_found"
                | "no_modes_found"
                | "fewer_guided_modes_than_requested"
                | "no_guided_modes_above_cutoff"
        )
    }) {
        return;
    }
    let msg = format!("requested {requested} mode(s) from the {} study, found {found}", problem.study.kind());
    diag.warnings.push(DiagnosticWarning {
        code: "fewer_modes_found".into(),
        severity: DiagnosticSeverity::Warning,
        message: msg.clone(),
    });
    result.log.push(format!("warning: {msg}"));
}
