// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Kato–Temple certified two-sided eigenvalue bounds from Rayleigh quotients and residual norms.
//!
//! Implements T. Kato, *On the Upper and Lower Bounds of Eigenvalues*, Phys. Rev. **77**, 413 (1950), Eq. (1),
//! reducing to G. Temple (1928) for the ground state (`alpha -> -inf`) with Weinstein outer isolation estimates
//! `alpha_k = eta_{k-1} + eps_{k-1}` and `beta_k = eta_{k+1} - eps_{k+1}`.

use crate::circuit::assemble::SpectrumSolution;
use crate::circuit::ir::HamiltonianIr;
use crate::circuit::kron_op::KronSumOperator;
use femcore::linalg::linop::LinearOperator;
use femcore::linalg::scalar::{Scalar, C64};
use femcore::linalg::vecops::{dotc, norm2};
use nyx_physics::Error;
use serde::{Deserialize, Serialize};
use std::sync::Arc;

/// Certified Weinstein and Kato–Temple eigenvalue enclosure for a single eigenpair `(w_k, eta_k)`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct LevelSpectralBound {
    pub level: usize,
    pub rayleigh_hz: f64,
    pub residual_hz: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub alpha_hz: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub beta_hz: Option<f64>,
    pub weinstein_lower_hz: f64,
    pub weinstein_upper_hz: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kato_lower_hz: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kato_upper_hz: Option<f64>,
    pub kato_certified: bool,
    pub half_width_hz: f64,
}

/// Summary report of two-sided Kato–Temple bounds across computed eigenstates.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SpectralBoundsReport {
    pub n_levels: usize,
    pub n_certified: usize,
    pub max_residual_hz: f64,
    pub max_certified_half_width_hz: f64,
    pub levels: Vec<LevelSpectralBound>,
}

fn summarize_levels(levels: Vec<LevelSpectralBound>) -> SpectralBoundsReport {
    let n_levels = levels.len();
    let n_certified = levels.iter().filter(|l| l.kato_certified).count();
    let max_residual_hz = levels.iter().map(|l| l.residual_hz).fold(0.0_f64, f64::max);
    let max_certified_half_width_hz =
        levels.iter().filter(|l| l.kato_certified).map(|l| l.half_width_hz).fold(0.0_f64, f64::max);
    SpectralBoundsReport { n_levels, n_certified, max_residual_hz, max_certified_half_width_hz, levels }
}

/// Computes two-sided Kato–Temple intervals `[kato_lower_hz, kato_upper_hz]` from ordered Rayleigh
/// quotients `eta_k` and residual norms `eps_k = ||(H - eta_k) w_k|| / ||w_k||` (Hz).
pub fn kato_temple_intervals(rayleigh_hz: &[f64], residual_hz: &[f64]) -> SpectralBoundsReport {
    let n = rayleigh_hz.len().min(residual_hz.len());
    let mut levels = Vec::with_capacity(n);
    for k in 0..n {
        let eta = rayleigh_hz[k];
        let eps = residual_hz[k].abs();
        let eps2 = eps * eps;
        let weinstein_lower_hz = eta - eps;
        let weinstein_upper_hz = eta + eps;

        let alpha_hz = if k > 0 { Some(rayleigh_hz[k - 1] + residual_hz[k - 1].abs()) } else { None };
        let beta_hz = if k + 1 < n { Some(rayleigh_hz[k + 1] - residual_hz[k + 1].abs()) } else { None };

        let (kato_lower_hz, kato_upper_hz, kato_certified) = if !eta.is_finite() || !eps.is_finite() {
            (None, None, false)
        } else if k == 0 {
            // Kato (1950) Eq. (1) in the ground-state limit alpha -> -inf gives Temple's inequality.
            match beta_hz {
                Some(b) if b.is_finite() && b > eta => {
                    let lower = (eta - eps2 / (b - eta)).max(weinstein_lower_hz);
                    (Some(lower), Some(eta), true)
                }
                _ => (None, Some(eta), false),
            }
        } else {
            match (alpha_hz, beta_hz) {
                (Some(a), Some(b))
                    if a.is_finite() && b.is_finite() && a < eta && eta < b && eps2 < (eta - a) * (b - eta) =>
                {
                    let lower = (eta - eps2 / (b - eta)).max(weinstein_lower_hz);
                    let upper = (eta + eps2 / (eta - a)).min(weinstein_upper_hz);
                    (Some(lower), Some(upper), true)
                }
                (Some(a), None) if a.is_finite() && a < eta => {
                    let upper = (eta + eps2 / (eta - a)).min(weinstein_upper_hz);
                    (None, Some(upper), false)
                }
                _ => (None, None, false),
            }
        };

        let half_width_hz = match (kato_lower_hz, kato_upper_hz) {
            (Some(lo), Some(hi)) => 0.5 * (hi - lo),
            _ => eps,
        };

        levels.push(LevelSpectralBound {
            level: k,
            rayleigh_hz: eta,
            residual_hz: eps,
            alpha_hz,
            beta_hz,
            weinstein_lower_hz,
            weinstein_upper_hz,
            kato_lower_hz,
            kato_upper_hz,
            kato_certified,
            half_width_hz,
        });
    }
    summarize_levels(levels)
}

/// Evaluates exact full-space Rayleigh quotients and residuals via [`KronSumOperator`] and certifies
/// two-sided Kato–Temple bounds for the lowest eigenstates in `solution`.
pub fn compute_spectral_bounds(
    ir: &HamiltonianIr,
    solution: &SpectrumSolution,
    max_levels: Option<usize>,
) -> Result<SpectralBoundsReport, Error> {
    if solution.evecs.is_empty() {
        return Err(Error::invalid("spectral bounds require full-space eigenvectors in SpectrumSolution"));
    }
    if max_levels == Some(0) {
        return Err(Error::invalid("spectral_bounds max_levels must be >= 1"));
    }
    if solution.evecs.iter().any(|v| v.len() != ir.d_tot) {
        return Err(Error::invalid(format!(
            "spectral bounds require full-space eigenvectors matching d_tot={} (HD-truncated states are not supported)",
            ir.d_tot
        )));
    }

    let n_avail = solution.evecs.len();
    let n_out = max_levels.unwrap_or(n_avail).min(n_avail);
    // Keep one guard eigenpair above max_levels when available so level n_out - 1 gets a certified beta.
    let m = n_avail.min(n_out.saturating_add(1));

    let op = KronSumOperator::new(Arc::new(ir.clone()), 0.0);
    let mut hw = vec![C64::ZERO; ir.d_tot];
    let mut rayleigh_hz = Vec::with_capacity(m);
    let mut residual_hz = Vec::with_capacity(m);

    for (idx, w) in solution.evecs[..m].iter().enumerate() {
        let nrm = norm2(w);
        if !nrm.is_finite() || nrm == 0.0 {
            return Err(Error::invalid(format!("eigenvector {idx} has zero or non-finite norm")));
        }
        op.apply(w, &mut hw);
        let eta = dotc(w, &hw).re / (nrm * nrm);
        if !eta.is_finite() {
            return Err(Error::invalid(format!("non-finite Rayleigh quotient at level {idx}")));
        }
        for i in 0..ir.d_tot {
            hw[i] -= w[i].scale(eta);
        }
        let eps = norm2(&hw) / nrm;
        if !eps.is_finite() {
            return Err(Error::invalid(format!("non-finite residual norm at level {idx}")));
        }
        rayleigh_hz.push(eta);
        residual_hz.push(eps);
    }

    let mut report = kato_temple_intervals(&rayleigh_hz, &residual_hz);
    report.levels.truncate(n_out);
    Ok(summarize_levels(report.levels))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circuit::assemble::scaled_hermitian_eig;
    use crate::circuit::report::quantize_circuit;
    use femcore::linalg::dense::Dense;
    use nyx_physics::{CircuitBasisConfig, CircuitBranch, CircuitBranchKind, CircuitSpec, ExtendedBasis};

    #[test]
    fn kato_temple_synthetic_scales_quadratically_and_brackets_exact_eigenvalues() {
        // 5x5 complex Hermitian matrix built from known orthogonal basis + well-separated eigenvalues.
        let n = 5;
        let mut h = Dense::<C64>::zeros(n, n);
        let diag_hz = [1.0e9, 2.5e9, 4.2e9, 6.8e9, 9.5e9];
        for i in 0..n {
            h[(i, i)] = C64::new(diag_hz[i], 0.0);
            for j in (i + 1)..n {
                let re = 0.08e9 / ((i + j) as f64);
                let im = 0.05e9 * (if (i + j) % 2 == 0 { 1.0 } else { -1.0 });
                h[(i, j)] = C64::new(re, im);
                h[(j, i)] = C64::new(re, -im);
            }
        }
        let (evals, evecs) = scaled_hermitian_eig(&h).unwrap();

        let matvec = |v: &[C64]| -> Vec<C64> {
            (0..n).map(|r| (0..n).fold(C64::ZERO, |acc, c| acc + h[(r, c)] * v[c])).collect()
        };

        let mut half_widths_by_delta: Vec<Vec<f64>> = Vec::new();
        for &delta in &[1.0e-2_f64, 1.0e-3_f64, 1.0e-4_f64] {
            let mut eta = Vec::with_capacity(n);
            let mut eps = Vec::with_capacity(n);
            for k in 0..n {
                let orth = (k + 1) % n;
                let mut w: Vec<C64> = (0..n).map(|r| evecs[(r, k)] + evecs[(r, orth)].scale(delta)).collect();
                let nrm = norm2(&w);
                for x in &mut w {
                    *x = x.scale(1.0 / nrm);
                }
                let hw = matvec(&w);
                let rq = dotc(&w, &hw).re;
                let res_vec: Vec<C64> = hw.iter().zip(&w).map(|(&y, &x)| y - x.scale(rq)).collect();
                eta.push(rq);
                eps.push(norm2(&res_vec));
            }
            let report = kato_temple_intervals(&eta, &eps);
            assert_eq!(report.n_levels, n);
            assert_eq!(report.n_certified, n - 1, "delta={delta}: levels 0..n-1 must certify");
            for (k, &exact) in evals.iter().enumerate().take(n - 1) {
                let b = &report.levels[k];
                assert!(b.kato_certified);
                let lo = b.kato_lower_hz.unwrap();
                let hi = b.kato_upper_hz.unwrap();
                assert!(
                    lo <= exact + 1.0e-4 && exact <= hi + 1.0e-4,
                    "delta={delta} level {k}: eval={exact} outside [{lo}, {hi}]",
                );
                assert!(b.half_width_hz < b.residual_hz * 0.25);
            }
            // Top level gets one-sided Kato upper bound and kato_certified=false.
            assert!(!report.levels[n - 1].kato_certified);
            assert!(report.levels[n - 1].kato_upper_hz.is_some());
            assert!(report.levels[n - 1].kato_lower_hz.is_none());
            half_widths_by_delta.push(report.levels[..n - 1].iter().map(|b| b.half_width_hz).collect());
        }

        // Residual scales O(delta), so Kato-Temple half-width must scale quadratically O(delta^2):
        // reducing delta by 100x (1e-2 -> 1e-4) tightens bounds by ~10^4x.
        for (k, (&hw_fine, &hw_coarse)) in half_widths_by_delta[2].iter().zip(&half_widths_by_delta[0]).enumerate() {
            let ratio = hw_fine / hw_coarse;
            assert!(ratio < 2.0e-4, "level {k} quadratic scaling ratio={ratio:.3e}");
        }
    }

    #[test]
    fn kato_temple_handles_degenerate_levels_without_false_certification() {
        let eta = [1.0e9, 1.0e9 + 1.0e5, 5.0e9];
        let eps = [1.0e6, 1.0e6, 1.0e3];
        let rep = kato_temple_intervals(&eta, &eps);
        assert_eq!(rep.n_levels, 3);
        assert_eq!(rep.n_certified, 0);
        assert!(!rep.levels[0].kato_certified);
        assert!(rep.levels[0].kato_lower_hz.is_none());
        assert!(!rep.levels[1].kato_certified);
        assert!(rep.levels[1].kato_lower_hz.is_none());
    }

    #[test]
    fn compute_spectral_bounds_certifies_quantized_transmon_spectrum() {
        let spec = CircuitSpec {
            branches: vec![
                CircuitBranch {
                    name: "C".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 80.0e-15 },
                },
                CircuitBranch {
                    name: "JJ".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 15.0e9, c_j_f: 0.0, harmonics: vec![] },
                },
            ],
            basis: CircuitBasisConfig { extended_basis: ExtendedBasis::Harmonic, n_evals: 6, ..Default::default() },
            ..Default::default()
        };
        let (_, state) = quantize_circuit(&spec).unwrap();
        let bounds = compute_spectral_bounds(&state.ir, &state.solution, Some(5)).unwrap();
        assert_eq!(bounds.n_levels, 5);
        assert_eq!(bounds.n_certified, 5, "guard state 5 allows certifying all 5 requested levels");
        for (k, b) in bounds.levels.iter().enumerate() {
            assert!(b.kato_certified);
            let ev = state.solution.evals_hz[k];
            let lo = b.kato_lower_hz.unwrap();
            let hi = b.kato_upper_hz.unwrap();
            assert!(lo - 1.0 <= ev && ev <= hi + 1.0, "level {k}: {ev} outside [{lo}, {hi}]");
        }
        assert!(compute_spectral_bounds(&state.ir, &state.solution, Some(0)).is_err());
    }
}
