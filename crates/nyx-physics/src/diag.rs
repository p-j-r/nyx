// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Shared `SolverDiagnostics` and `NumericalErrorBudget` accumulator across all physics crates.

use crate::{DiagnosticSeverity, DiagnosticWarning, NumericalErrorBudget, SolverDiagnostics, SpatialErrorEstimate};
use femcore::linalg::driver::{CEigPairs, DirectSolveCheck, EigPairs};

/// Unified builder for solver telemetry and numerical error-budget construction (`solve_result` `2.1+`).
#[derive(Clone, Debug)]
pub struct DiagBuilder {
    pub solver_kind: String,
    pub converged: bool,
    pub iterations: Option<usize>,
    pub restarts: Option<usize>,
    pub max_algebraic_residual: f64,
    pub per_mode_residuals: Vec<f64>,
    pub rcond_estimate: Option<f64>,
    pub cholesky_fallbacks: usize,
    pub warnings: Vec<DiagnosticWarning>,
    pub spatial_discretization: Option<SpatialErrorEstimate>,
    pub temporal_rel: Option<f64>,
    pub model_truncation_rel: Option<f64>,
    high_residual_error_tol: f64,
    floor_label: &'static str,
}

impl DiagBuilder {
    pub fn new(solver_kind: impl Into<String>) -> Self {
        Self {
            solver_kind: solver_kind.into(),
            converged: true,
            iterations: None,
            restarts: None,
            max_algebraic_residual: 0.0,
            per_mode_residuals: Vec::new(),
            rcond_estimate: None,
            cholesky_fallbacks: 0,
            warnings: Vec::new(),
            spatial_discretization: None,
            temporal_rel: None,
            model_truncation_rel: None,
            high_residual_error_tol: 1e-4,
            floor_label: "discretization/truncation error",
        }
    }

    pub fn with_high_residual_error_tol(mut self, tol: f64) -> Self {
        self.high_residual_error_tol = tol;
        self
    }

    pub fn with_floor_label(mut self, label: &'static str) -> Self {
        self.floor_label = label;
        self
    }

    pub fn push_warning(&mut self, code: &str, severity: DiagnosticSeverity, message: impl Into<String>) {
        self.warnings.push(DiagnosticWarning { code: code.to_string(), severity, message: message.into() });
    }

    pub fn absorb_direct(&mut self, chk: &DirectSolveCheck) {
        self.solver_kind = chk.solver_kind.to_string();
        self.absorb_direct_keep_kind(chk);
    }

    pub fn absorb_direct_keep_kind(&mut self, chk: &DirectSolveCheck) {
        if !chk.algebraic_residual.is_finite() {
            self.max_algebraic_residual = f64::INFINITY;
            self.converged = false;
        } else {
            self.max_algebraic_residual = self.max_algebraic_residual.max(chk.algebraic_residual);
            if chk.algebraic_residual > self.high_residual_error_tol {
                self.converged = false;
            }
        }
        self.cholesky_fallbacks += chk.cholesky_fallbacks;
        if let Some(rc) = chk.rcond_estimate {
            self.rcond_estimate = Some(self.rcond_estimate.map_or(rc, |prev| prev.min(rc)));
            if rc < 1e-12 {
                self.push_warning(
                    "ill_conditioned_system",
                    DiagnosticSeverity::Warning,
                    format!("estimated 1-norm rcond = {rc:.2e} (< 1e-12), pivot growth = {:.2e}", chk.pivot_growth),
                );
            }
        }
    }

    pub fn from_eig_pairs(solver_kind: impl Into<String>, pairs: &EigPairs) -> Self {
        let mut d = Self::new(solver_kind);
        d.record_mode_residuals(d.solver_kind.clone(), pairs.residuals.clone(), pairs.converged, Some(pairs.restarts));
        d
    }

    pub fn from_complex_eig_pairs(solver_kind: impl Into<String>, pairs: &CEigPairs) -> Self {
        let mut d = Self::new(solver_kind);
        d.record_mode_residuals(d.solver_kind.clone(), pairs.residuals.clone(), pairs.converged, Some(pairs.restarts));
        d
    }

    pub fn record_mode_residuals(
        &mut self,
        solver_kind: impl Into<String>,
        residuals: Vec<f64>,
        converged: bool,
        restarts: Option<usize>,
    ) {
        self.solver_kind = solver_kind.into();
        let max_res = residuals.iter().copied().fold(0.0_f64, |a, b| {
            if a.is_finite() && b.is_finite() {
                a.max(b)
            } else {
                f64::INFINITY
            }
        });
        self.max_algebraic_residual = self.max_algebraic_residual.max(max_res);
        self.per_mode_residuals = residuals;
        self.converged &= converged;
        if let Some(r) = restarts {
            self.restarts = Some(self.restarts.map_or(r, |prev| prev + r));
        }
    }

    pub fn record_amg(&mut self, its: usize, rel: f64, converged: bool) {
        self.solver_kind = "amg_pcg".to_string();
        self.iterations = Some(self.iterations.map_or(its, |prev| prev + its));
        if !rel.is_finite() {
            self.max_algebraic_residual = f64::INFINITY;
        } else {
            self.max_algebraic_residual = self.max_algebraic_residual.max(rel);
        }
        self.converged &= converged;
    }

    pub fn set_spatial_estimate(&mut self, est: SpatialErrorEstimate) {
        self.spatial_discretization = Some(est);
    }

    pub fn set_temporal_rel(&mut self, rel: f64) {
        self.temporal_rel = Some(rel);
    }

    pub fn set_model_truncation_rel(&mut self, rel: f64) {
        self.model_truncation_rel = Some(match self.model_truncation_rel {
            Some(prev) => prev.max(rel),
            None => rel,
        });
    }

    pub fn finish(mut self) -> (SolverDiagnostics, NumericalErrorBudget) {
        let algebraic_rel =
            if self.max_algebraic_residual.is_finite() { self.max_algebraic_residual.max(0.0) } else { f64::INFINITY };

        let mut disc_sq = 0.0_f64;
        let mut has_disc = false;
        if let Some(sp) = &self.spatial_discretization {
            if sp.rel_bound.is_finite() {
                disc_sq += sp.rel_bound * sp.rel_bound;
                has_disc = true;
            }
        }
        if let Some(t) = self.temporal_rel {
            if t.is_finite() {
                disc_sq += t * t;
                has_disc = true;
            }
        }
        if let Some(m) = self.model_truncation_rel {
            if m.is_finite() {
                disc_sq += m * m;
                has_disc = true;
            }
        }
        let disc_rel = has_disc.then(|| disc_sq.sqrt());
        let combined_num_uncertainty_rel = disc_rel.map(|d| d.hypot(algebraic_rel));
        let alg_below_disc_ratio = disc_rel.filter(|&d| d > 0.0).map(|d| algebraic_rel / d);

        if let Some(ratio) = alg_below_disc_ratio {
            if ratio > 0.01 || !ratio.is_finite() {
                let d_val = disc_rel.unwrap_or(0.0);
                self.push_warning(
                    "algebraic_floor_exceeded",
                    DiagnosticSeverity::Warning,
                    format!(
                        "algebraic residual ({algebraic_rel:.3e}) exceeds 1% of {} ({d_val:.3e}, ratio {ratio:.3e})",
                        self.floor_label
                    ),
                );
            }
        }
        if !algebraic_rel.is_finite() || algebraic_rel > 1e-6 {
            let is_err = !algebraic_rel.is_finite() || algebraic_rel > self.high_residual_error_tol;
            if !is_err || !self.warnings.iter().any(|w| w.severity == DiagnosticSeverity::Error) {
                let sev = if is_err { DiagnosticSeverity::Error } else { DiagnosticSeverity::Warning };
                self.push_warning(
                    "high_algebraic_residual",
                    sev,
                    format!("algebraic relative residual is {algebraic_rel:.3e} (> 1e-6)"),
                );
            }
        }
        if !algebraic_rel.is_finite()
            || algebraic_rel > self.high_residual_error_tol
            || self.warnings.iter().any(|w| w.severity == DiagnosticSeverity::Error)
        {
            self.converged = false;
        }
        if !self.converged && !self.warnings.iter().any(|w| w.severity == DiagnosticSeverity::Error) {
            self.push_warning(
                "solver_not_converged",
                DiagnosticSeverity::Error,
                format!("solver '{}' did not converge (max residual = {algebraic_rel:.3e})", self.solver_kind),
            );
        }

        let diag = SolverDiagnostics {
            solver_kind: self.solver_kind,
            converged: self.converged,
            iterations: self.iterations,
            restarts: self.restarts,
            max_algebraic_residual: algebraic_rel,
            per_mode_residuals: self.per_mode_residuals,
            rcond_estimate: self.rcond_estimate,
            cholesky_fallbacks: self.cholesky_fallbacks,
            warnings: self.warnings,
            ..Default::default()
        };
        let budget = NumericalErrorBudget {
            algebraic_rel,
            spatial_discretization: self.spatial_discretization,
            temporal_rel: self.temporal_rel,
            model_truncation_rel: self.model_truncation_rel,
            combined_num_uncertainty_rel,
            alg_below_disc_ratio,
        };
        (diag, budget)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::linalg::direct::{FactorBackend, FactorDiagnostics, FactorStats, Used};

    fn dummy_check(algebraic_residual: f64, rcond_estimate: Option<f64>) -> DirectSolveCheck {
        let stats = FactorStats {
            analyse_secs: 0.0,
            symbolic_count: 1,
            numeric_secs_total: 0.0,
            numeric_secs_last: 0.0,
            numeric_count: 1,
            assemble_secs_last: 0.0,
            used: Used::Cholesky,
            backend: FactorBackend::CholeskyAmd,
            cholesky_fallbacks: 0,
            solves: 1,
            factor_nnz: 1,
            solve_secs_total: 0.0,
        };
        DirectSolveCheck {
            algebraic_residual,
            rcond_estimate,
            stats,
            diagnostics: FactorDiagnostics::default(),
            cholesky_fallbacks: 0,
            pivot_growth: 1.0,
            solver_kind: "direct_lu",
        }
    }

    #[test]
    fn high_residual_forces_converged_false_even_when_eigensolver_claimed_convergence() {
        let pairs = EigPairs {
            values: vec![1.0, 2.0],
            vectors: vec![vec![1.0], vec![1.0]],
            residuals: vec![1e-13, 0.84],
            dim: 4,
            restarts: 0,
            matvecs: 8,
            converged: true,
            complex_found: false,
        };
        let (diag, budget) = DiagBuilder::from_eig_pairs("shift_invert_lanczos", &pairs).finish();
        assert!(!diag.converged, "residual > high_residual_error_tol must force converged=false");
        assert!((budget.algebraic_rel - 0.84).abs() < 1e-15);
        assert!(
            diag.warnings
                .iter()
                .any(|w| w.code == "high_algebraic_residual" && w.severity == DiagnosticSeverity::Error),
            "expected high_algebraic_residual Error warning, got {:?}",
            diag.warnings
        );
    }

    #[test]
    fn absorb_direct_keep_kind_marks_non_convergent_above_tol_and_preserves_solver_kind() {
        let mut b = DiagBuilder::new("ems_driven_hdm");
        b.absorb_direct_keep_kind(&dummy_check(5e-3, Some(1e-14)));
        assert_eq!(b.solver_kind, "ems_driven_hdm");
        assert!(!b.converged);
        let (diag, _) = b.finish();
        assert!(!diag.converged);
        assert_eq!(diag.solver_kind, "ems_driven_hdm");
        assert!(diag
            .warnings
            .iter()
            .any(|w| w.code == "ill_conditioned_system" && w.severity == DiagnosticSeverity::Warning));
        assert!(diag
            .warnings
            .iter()
            .any(|w| w.code == "high_algebraic_residual" && w.severity == DiagnosticSeverity::Error));
    }

    #[test]
    fn error_severity_warning_forces_converged_false_while_info_and_warning_keep_true() {
        let mut ok_builder = DiagBuilder::new("direct_chol");
        ok_builder.absorb_direct(&dummy_check(5e-6, None));
        ok_builder.push_warning("passivity_note", DiagnosticSeverity::Info, "sigma_max = 1.0");
        ok_builder.push_warning("coarse_mesh", DiagnosticSeverity::Warning, "adapt_passes=1");
        let (ok_diag, _) = ok_builder.finish();
        assert!(ok_diag.converged, "Info and Warning diagnostics with moderate residual <= tol must stay converged");
        assert!(ok_diag
            .warnings
            .iter()
            .any(|w| w.code == "high_algebraic_residual" && w.severity == DiagnosticSeverity::Warning));

        let mut err_builder = DiagBuilder::new("direct_lu");
        err_builder.absorb_direct(&dummy_check(1e-14, None));
        err_builder.push_warning("rom_projection_failed", DiagnosticSeverity::Error, "singular Gram matrix");
        let (err_diag, _) = err_builder.finish();
        assert!(!err_diag.converged, "any Error-severity warning must force converged=false");
        assert_eq!(err_diag.warnings.len(), 1);
        assert_eq!(err_diag.warnings[0].code, "rom_projection_failed");
    }

    #[test]
    fn non_finite_residual_forces_converged_false() {
        let mut b = DiagBuilder::new("amg_pcg");
        b.max_algebraic_residual = f64::NAN;
        let (diag, budget) = b.finish();
        assert!(!diag.converged);
        assert!(!budget.algebraic_rel.is_finite());
        assert!(diag.warnings.iter().any(|w| w.severity == DiagnosticSeverity::Error));
    }
}
