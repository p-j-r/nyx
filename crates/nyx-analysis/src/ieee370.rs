// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! IEEE Std 370 (P370) scattering-parameter quality metrics (`PQMi`, `RQMi`, `CQMi`).
//!
//! Evaluates frequency-domain S-parameter data (`exp(+j omega t)` phasor convention) against the
//! three IEEE P370 physical consistency checks:
//! - **Passivity (`pqmi_pct`)**: singular-value excess above unity across the sweep (`sigma_max(S) <= 1`).
//! - **Reciprocity (`rqmi_pct`)**: transpose asymmetry `||S - S^T||_F / sqrt(2 P)` across ports.
//! - **Causality (`cqmi_pct`)**: singularity-free Kramers–Kronig / Generalized Hilbert Transform check
//!   after optional non-negative propagation-delay extraction (`tau >= 0`), plus grid harmonicity diagnostics.

#![allow(clippy::needless_range_loop)]

use femcore::linalg::dense::Dense;
use femcore::linalg::driver::svd_c64_dense;
use femcore::linalg::scalar::C64;
use nyx_physics::Error;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::f64::consts::PI;

/// IEEE Std 370-2020 quality report for multi-port scattering data.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct P370QualityReport {
    /// Passivity Quality Metric in `[0, 100]` (`%`).
    pub pqmi_pct: f64,
    /// Reciprocity Quality Metric in `[0, 100]` (`%`).
    pub rqmi_pct: f64,
    /// Causality Quality Metric in `[0, 100]` (`%`).
    pub cqmi_pct: f64,
    /// IEEE 370 grade label for `pqmi_pct` (`"good"`, `"acceptable"`, `"inconclusive"`, `"poor"`).
    pub pqmi_label: String,
    /// IEEE 370 grade label for `rqmi_pct`.
    pub rqmi_label: String,
    /// IEEE 370 grade label for `cqmi_pct`.
    pub cqmi_label: String,
    /// Overall grade label corresponding to `min(pqmi_pct, rqmi_pct, cqmi_pct)`.
    pub overall_label: String,
    /// Maximum singular value `sigma_max(S(f))` observed across all frequency points.
    pub max_singular_value: f64,
    /// Maximum normalized reciprocity defect `||S - S^T||_F / sqrt(2 P)` observed across frequencies.
    pub max_reciprocity_defect: f64,
    /// True when `freqs_hz` is uniformly spaced and aligned with a harmonic DC-anchored grid (`f_0 = 0` or `df`).
    pub is_harmonic_grid: bool,
    /// Grid spacing and quality diagnostic warnings.
    pub warnings: Vec<String>,
}

impl P370QualityReport {
    /// Converts this report to JSON.
    pub fn to_json(&self) -> Value {
        json!(self)
    }
}

/// Maps an IEEE 370 quality percentage in `[0, 100]` to its categorical grade label.
#[inline]
pub fn p370_grade_label(pct: f64) -> String {
    if pct >= 95.0 {
        "good".to_string()
    } else if pct >= 90.0 {
        "acceptable".to_string()
    } else if pct >= 80.0 {
        "inconclusive".to_string()
    } else {
        "poor".to_string()
    }
}

fn check_grid_harmonicity(freqs_hz: &[f64]) -> (bool, Vec<String>) {
    let n = freqs_hz.len();
    let mut warnings = Vec::new();
    if n < 2 {
        warnings.push("fewer than 2 frequency points; causality and grid checks are degenerate".to_string());
        return (false, warnings);
    }
    let mut dfs: Vec<f64> = freqs_hz.windows(2).map(|w| w[1] - w[0]).collect();
    dfs.sort_by(|a, b| a.total_cmp(b));
    let df_med = dfs[dfs.len() / 2];
    let uniform = df_med > 0.0 && dfs.iter().all(|&d| (d - df_med).abs() <= 1.0e-3 * df_med);
    if !uniform {
        warnings.push("frequency grid is non-uniform; causality accuracy may be reduced".to_string());
    }
    let f0 = freqs_hz[0];
    let starts_near_harmonic = if f0 == 0.0 {
        true
    } else if df_med > 0.0 {
        let ratio = f0 / df_med;
        let aligned = (ratio - ratio.round()).abs() <= 1.0e-3 * ratio.max(1.0);
        if f0 > 1.5 * df_med {
            warnings.push(format!(
                "frequency grid starts above df (f_min={f0:.6e} Hz, df={df_med:.6e} Hz); low-frequency extrapolation applied for causality"
            ));
        } else if !aligned {
            warnings.push(format!(
                "frequency grid starting point f_min={f0:.6e} Hz is not an integer harmonic multiple of df={df_med:.6e} Hz"
            ));
        }
        aligned && f0 <= 1.001 * df_med
    } else {
        false
    };
    if n < 8 {
        warnings
            .push(format!("frequency grid has only {n} points; IEEE P370 causality resolution may be under-resolved"));
    }
    (uniform && starts_near_harmonic, warnings)
}

/// Evaluates `V_KK(omega)` and `U_KK(omega)` on a possibly non-uniform grid `omegas >= 0` using
/// analytical piecewise-linear integration of the folded singularity-free Kramers-Kronig integrals
/// (with even quadratic DC continuation on `[0, omega_0]` and `u_inf + c_u/w^2` / `c_v/w` tails).
/// Returns `(err_sq_sum, data_sq_sum)`.
fn kramers_kronig_error(omegas: &[f64], vals: &[C64]) -> (f64, f64) {
    let n = omegas.len();
    if n < 2 {
        return (0.0, vals.iter().map(|z| z.norm_sqr()).sum());
    }
    let u: Vec<f64> = vals.iter().map(|z| z.re).collect();
    let v: Vec<f64> = vals.iter().map(|z| z.im).collect();
    let data_sq: f64 = vals.iter().map(|z| z.norm_sqr()).sum();
    if data_sq <= 1.0e-300 {
        return (0.0, 0.0);
    }

    let u_min = u.iter().copied().fold(f64::INFINITY, f64::min);
    let u_max = u.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let u_span = (u_max - u_min).max(1.0e-12);
    let max_h = vals.iter().map(|z| z.norm()).fold(0.0_f64, f64::max).max(1.0e-12);

    // Low-frequency DC real value `u0` and even quadratic coeff `c0` on `[0, omega_0]`
    let w0 = omegas[0];
    let (u0, c0_u) = if w0 == 0.0 {
        (u[0], 0.0)
    } else {
        let w1 = omegas[1];
        let dw = w1 - w0;
        let u0_est = if w0 <= 1.5 * dw && (w1 * w1 - w0 * w0) > 0.0 {
            let raw = (w1 * w1 * u[0] - w0 * w0 * u[1]) / (w1 * w1 - w0 * w0);
            let du = (u[1] - u[0]).abs().max(0.05 * u_span);
            raw.clamp(u[0].min(u[1]) - du, u[0].max(u[1]) + du)
        } else {
            u[0]
        };
        (u0_est, (u[0] - u0_est) / (w0 * w0))
    };

    // High-frequency asymptotic `u_inf + c_u / w^2` and `c_v / w`
    let w_top = omegas[n - 1];
    let a_idx = if n >= 10 { n - 1 - (n / 10).max(1) } else { 0 };
    let wa = omegas[a_idx];
    let u_inf = if w_top > wa && (w_top * w_top - wa * wa) > 0.0 {
        let cand = (w_top * w_top * u[n - 1] - wa * wa * u[a_idx]) / (w_top * w_top - wa * wa);
        if (cand - u[n - 1]).abs() <= 2.0 * u_span.max(0.25 * max_h) && cand.abs() <= 2.0 * max_h {
            cand
        } else {
            u[n - 1]
        }
    } else {
        u[n - 1]
    };
    let c_u = (u[n - 1] - u_inf) * w_top * w_top;
    let c_v = w_top * v[n - 1];

    // Precompute `f_k = omega_k * v_k` for the `U_KK` transform
    let fv: Vec<f64> = omegas.iter().zip(&v).map(|(&w, &vk)| w * vk).collect();

    // Evaluate at up to ~200 sample points for O(N * M) bounded cost on large grids
    let step = (n / 200).max(1);
    let mut check_indices: Vec<usize> = (0..n).step_by(step).collect();
    if *check_indices.last().unwrap_or(&0) != n - 1 {
        check_indices.push(n - 1);
    }

    let mut err_sq = 0.0_f64;
    let mut sub_data_sq = 0.0_f64;

    for &idx in &check_indices {
        let w = omegas[idx];
        sub_data_sq += vals[idx].norm_sqr();
        if w == 0.0 {
            // At DC: V_KK(0) = 0, U_KK(0) = u_inf - (2/pi) int_0^inf V(w')/w' dw'
            let mut int_vw = 0.0_f64;
            for j in 0..(n - 1) {
                let wj = omegas[j];
                let wj1 = omegas[j + 1];
                if wj == 0.0 {
                    // V(w') linear from (0, 0) to (w1, v1) => V(w')/w' = v1/w1
                    int_vw += v[j + 1];
                } else {
                    let mv = (v[j + 1] - v[j]) / (wj1 - wj);
                    int_vw += (v[j] - mv * wj) * (wj1 / wj).ln() + mv * (wj1 - wj);
                }
            }
            int_vw += v[n - 1]; // tail int_{w_top}^inf (c_v / w'^2) dw' = c_v / w_top = v_{n-1}
            let u_kk = u_inf - (2.0 / PI) * int_vw;
            let du = u[idx] - u_kk;
            let dv = v[idx]; // V_KK(0) = 0
            err_sq += du * du + dv * dv;
            continue;
        }

        // 1. V_KK(w) = (2 w / pi) int_0^inf (U(w') - U(w)) / (w'^2 - w^2) dw'
        let mut int_u = 0.0_f64;
        if w0 > 0.0 {
            int_u += c0_u * w0;
            if idx > 0 {
                let delta0 = u0 + c0_u * w * w - u[idx];
                int_u += (delta0 / (2.0 * w)) * ((w - w0) / (w + w0)).ln();
            }
        }
        for j in 0..(n - 1) {
            let wj = omegas[j];
            let wj1 = omegas[j + 1];
            let mj = (u[j + 1] - u[j]) / (wj1 - wj);
            int_u += mj * ((wj1 + w) / (wj + w)).ln();
            if j != idx && j + 1 != idx {
                let delta_j = u[j] + mj * (w - wj) - u[idx];
                let ratio = ((wj1 - w) * (wj + w)) / ((wj - w) * (wj1 + w));
                if ratio > 0.0 {
                    int_u += (delta_j / (2.0 * w)) * ratio.ln();
                }
            }
        }
        if idx + 1 < n {
            let a = u_inf - u[idx];
            int_u += (a + c_u / (w * w)) * (0.5 / w) * ((w_top + w) / (w_top - w)).ln() - c_u / (w * w * w_top);
        } else {
            int_u -= c_u / (w_top * w_top * w_top);
        }
        let v_kk = (2.0 * w / PI) * int_u;

        // 2. U_KK(w) = u_inf - (2 / pi) int_0^inf (w' V(w') - w V(w)) / (w'^2 - w^2) dw'
        let mut int_fv = 0.0_f64;
        if w0 > 0.0 {
            let c0_fv = v[0] / w0;
            int_fv += c0_fv * w0;
            if idx > 0 {
                let delta0 = c0_fv * w * w - fv[idx];
                int_fv += (delta0 / (2.0 * w)) * ((w - w0) / (w + w0)).ln();
            }
        }
        for j in 0..(n - 1) {
            let wj = omegas[j];
            let wj1 = omegas[j + 1];
            let mf = (fv[j + 1] - fv[j]) / (wj1 - wj);
            int_fv += mf * ((wj1 + w) / (wj + w)).ln();
            if j != idx && j + 1 != idx {
                let delta_j = fv[j] + mf * (w - wj) - fv[idx];
                let ratio = ((wj1 - w) * (wj + w)) / ((wj - w) * (wj1 + w));
                if ratio > 0.0 {
                    int_fv += (delta_j / (2.0 * w)) * ratio.ln();
                }
            }
        }
        if idx + 1 < n {
            int_fv += ((c_v - fv[idx]) / (2.0 * w)) * ((w_top + w) / (w_top - w)).ln();
        }
        let u_kk = u_inf - (2.0 / PI) * int_fv;

        let du = u[idx] - u_kk;
        let dv = v[idx] - v_kk;
        err_sq += du * du + dv * dv;
    }

    // Scale back to full-grid equivalent energy so multi-port entry weighting stays uniform
    let scale = if sub_data_sq > 1.0e-300 { data_sq / sub_data_sq } else { 1.0 };
    (err_sq * scale, data_sq)
}

/// Estimates non-negative linear delay candidates `tau >= 0` from unwrapped phase `-d(phi)/d(omega)`.
fn non_negative_delay_candidates(omegas: &[f64], vals: &[C64]) -> Vec<f64> {
    let n = omegas.len();
    let max_norm = vals.iter().map(|z| z.norm()).fold(0.0_f64, f64::max);
    if n < 3 || max_norm <= 0.0 {
        return Vec::new();
    }
    let thresh = 0.02 * max_norm;
    let mut active_w = Vec::new();
    let mut unwrapped = Vec::new();
    let mut prev_raw = 0.0;
    let mut acc = 0.0;
    let mut has_prev = false;
    for (&w, &z) in omegas.iter().zip(vals) {
        if z.norm() <= thresh {
            continue;
        }
        let raw = z.im.atan2(z.re);
        if !has_prev {
            acc = raw;
            has_prev = true;
        } else {
            let mut d = raw - prev_raw;
            while d > PI {
                d -= 2.0 * PI;
            }
            while d <= -PI {
                d += 2.0 * PI;
            }
            acc += d;
        }
        prev_raw = raw;
        active_w.push(w);
        unwrapped.push(acc);
    }
    if active_w.len() < 3 {
        return Vec::new();
    }
    let total_drop = unwrapped.first().copied().unwrap_or(0.0) - unwrapped.last().copied().unwrap_or(0.0);
    if total_drop <= 0.5 * PI {
        return Vec::new();
    }

    let fit_neg_slope = |ws: &[f64], phs: &[f64]| -> Option<f64> {
        let m = ws.len();
        if m < 2 {
            return None;
        }
        let mw = ws.iter().sum::<f64>() / (m as f64);
        let mp = phs.iter().sum::<f64>() / (m as f64);
        let mut num = 0.0;
        let mut den = 0.0;
        for (&w, &p) in ws.iter().zip(phs) {
            let dw = w - mw;
            num += dw * (p - mp);
            den += dw * dw;
        }
        if den <= 0.0 {
            return None;
        }
        let tau = -num / den;
        (tau.is_finite() && tau > 0.0).then_some(tau)
    };

    let mut cands = Vec::new();
    if let Some(tau_all) = fit_neg_slope(&active_w, &unwrapped) {
        cands.push(tau_all);
    }
    let start_hi = (active_w.len() * 2) / 3;
    if active_w.len() - start_hi >= 2 {
        if let Some(tau_hi) = fit_neg_slope(&active_w[start_hi..], &unwrapped[start_hi..]) {
            cands.push(tau_hi);
        }
    }
    cands
}

fn entry_causality_error_sq(omegas: &[f64], vals: &[C64]) -> (f64, f64) {
    let (mut best_err_sq, data_sq) = kramers_kronig_error(omegas, vals);
    if data_sq <= 1.0e-300 {
        return (0.0, 0.0);
    }
    if (best_err_sq / data_sq).sqrt() <= 0.02 {
        return (best_err_sq, data_sq);
    }
    for tau in non_negative_delay_candidates(omegas, vals) {
        // Multiply by exp(+i * omega * tau) to remove pure causal delay tau >= 0
        let shifted: Vec<C64> = omegas
            .iter()
            .zip(vals)
            .map(|(&w, &z)| {
                let (s, c) = (w * tau).sin_cos();
                z * C64::new(c, s)
            })
            .collect();
        let (err_sq, _) = kramers_kronig_error(omegas, &shifted);
        if err_sq < best_err_sq {
            best_err_sq = err_sq;
        }
    }
    (best_err_sq, data_sq)
}

/// Evaluates IEEE Std 370 quality metrics (`PQMi`, `RQMi`, `CQMi`) for multi-port S-parameters `s_mats`.
pub fn compute_p370_quality(freqs_hz: &[f64], s_mats: &[Vec<Vec<C64>>]) -> Result<P370QualityReport, Error> {
    let n_f = freqs_hz.len();
    if n_f < 2 {
        return Err(Error::invalid("IEEE P370 quality analysis requires at least 2 frequency points"));
    }
    if s_mats.len() != n_f {
        return Err(Error::invalid(format!("freqs_hz length ({n_f}) does not match s_mats length ({})", s_mats.len())));
    }
    let p = s_mats[0].len();
    if p == 0 {
        return Err(Error::invalid("IEEE P370 quality analysis requires at least 1 port"));
    }
    for (k, &f) in freqs_hz.iter().enumerate() {
        if !f.is_finite() || f < 0.0 {
            return Err(Error::invalid(format!("freqs_hz[{k}] must be finite and non-negative, got {f}")));
        }
        if k > 0 && f <= freqs_hz[k - 1] {
            return Err(Error::invalid("freqs_hz must be strictly ascending"));
        }
        if s_mats[k].len() != p || s_mats[k].iter().any(|row| row.len() != p) {
            return Err(Error::invalid(format!("s_mats[{k}] must be a {p}x{p} matrix")));
        }
        if s_mats[k].iter().flatten().any(|z| !z.is_finite()) {
            return Err(Error::NonFinite(format!("s_mats[{k}] contains non-finite complex entries")));
        }
    }

    let (is_harmonic_grid, warnings) = check_grid_harmonicity(freqs_hz);

    // 1. Passivity Quality Metric (PQMi) & Reciprocity Quality Metric (RQMi)
    let mut pass_excess_sq_sum = 0.0_f64;
    let mut max_singular_value = 0.0_f64;
    let mut recip_sq_sum = 0.0_f64;
    let mut max_reciprocity_defect = 0.0_f64;
    let recip_denom = (2.0 * p as f64).sqrt();

    for mat in s_mats {
        let s_dense = Dense::from_fn(p, p, |i, j| mat[i][j]);
        let (_, sigmas, _) = svd_c64_dense(&s_dense).map_err(Error::from_kernel)?;
        let smax = sigmas.first().copied().unwrap_or(0.0);
        max_singular_value = max_singular_value.max(smax);
        let excess = (smax - 1.0).max(0.0);
        pass_excess_sq_sum += excess * excess;

        if p > 1 {
            let mut diff_sq = 0.0_f64;
            for i in 0..p {
                for j in (i + 1)..p {
                    diff_sq += 2.0 * (mat[i][j] - mat[j][i]).norm_sqr();
                }
            }
            let defect = diff_sq.sqrt() / recip_denom;
            max_reciprocity_defect = max_reciprocity_defect.max(defect);
            recip_sq_sum += defect * defect;
        }
    }

    let inv_nf = 1.0 / (n_f as f64);
    let pass_rms = (pass_excess_sq_sum * inv_nf).sqrt();
    let pqmi_pct = if pass_rms <= 1.0e-12 { 100.0 } else { (100.0 * (1.0 - pass_rms)).clamp(0.0, 100.0) };

    let recip_rms = (recip_sq_sum * inv_nf).sqrt();
    let rqmi_pct = if recip_rms <= 1.0e-12 { 100.0 } else { (100.0 * (1.0 - recip_rms)).clamp(0.0, 100.0) };

    // 2. Causality Quality Metric (CQMi)
    let omegas: Vec<f64> = freqs_hz.iter().map(|&f| 2.0 * PI * f).collect();
    let mut total_err_sq = 0.0_f64;
    let mut total_data_sq = 0.0_f64;
    let mut trace = Vec::with_capacity(n_f);
    for i in 0..p {
        for j in 0..p {
            trace.clear();
            for mat in s_mats {
                trace.push(mat[i][j]);
            }
            let (e2, d2) = entry_causality_error_sq(&omegas, &trace);
            total_err_sq += e2;
            total_data_sq += d2;
        }
    }
    let rel_kk = if total_data_sq > 1.0e-300 { (total_err_sq / total_data_sq).sqrt() } else { 0.0 };
    let cqmi_pct = if rel_kk <= 1.0e-12 { 100.0 } else { (100.0 * (1.0 - rel_kk)).clamp(0.0, 100.0) };

    let pqmi_label = p370_grade_label(pqmi_pct);
    let rqmi_label = p370_grade_label(rqmi_pct);
    let cqmi_label = p370_grade_label(cqmi_pct);
    let overall_label = p370_grade_label(pqmi_pct.min(rqmi_pct).min(cqmi_pct));

    Ok(P370QualityReport {
        pqmi_pct,
        rqmi_pct,
        cqmi_pct,
        pqmi_label,
        rqmi_label,
        cqmi_label,
        overall_label,
        max_singular_value,
        max_reciprocity_defect,
        is_harmonic_grid,
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn causal_rc_lowpass_and_damped_resonator_score_good() {
        // 1. Passive causal 1st-order RC lowpass S11(w) = 1 / (1 + i * w * tau)
        let f_c = 1.0e9_f64;
        let tau = 1.0 / (2.0 * PI * f_c);
        let n = 201usize;
        let df = 50.0e6_f64;
        let freqs: Vec<f64> = (0..n).map(|k| (k as f64) * df).collect(); // 0 to 10 GHz
        let s_rc: Vec<Vec<Vec<C64>>> = freqs
            .iter()
            .map(|&f| {
                let w = 2.0 * PI * f;
                let s = C64::ONE / C64::new(1.0, w * tau);
                vec![vec![s]]
            })
            .collect();

        let rep_rc = compute_p370_quality(&freqs, &s_rc).unwrap();
        assert!(rep_rc.is_harmonic_grid);
        assert!((rep_rc.pqmi_pct - 100.0).abs() < 1e-9, "PQMi={}", rep_rc.pqmi_pct);
        assert!((rep_rc.rqmi_pct - 100.0).abs() < 1e-9, "RQMi={}", rep_rc.rqmi_pct);
        assert!(rep_rc.cqmi_pct >= 98.0, "RC CQMi={}", rep_rc.cqmi_pct);
        assert_eq!(rep_rc.pqmi_label, "good");
        assert_eq!(rep_rc.rqmi_label, "good");
        assert_eq!(rep_rc.cqmi_label, "good");
        assert_eq!(rep_rc.overall_label, "good");

        // 2. Causal damped 1-port reflection resonator (poles strictly in LHP s, UHP omega):
        // S11(w) = (1 - x^2 + i * x / Q_num) / (1 - x^2 + i * x / Q_den) with Q_num > Q_den => |S11| <= 1
        let f0 = 3.0e9_f64;
        let q_den = 5.0_f64;
        let q_num = 15.0_f64;
        let freqs_res: Vec<f64> = (1..=300).map(|k| (k as f64) * 30.0e6).collect();
        let s_res: Vec<Vec<Vec<C64>>> = freqs_res
            .iter()
            .map(|&f| {
                let x = f / f0;
                let num = C64::new(1.0 - x * x, x / q_num);
                let den = C64::new(1.0 - x * x, x / q_den);
                vec![vec![num / den]]
            })
            .collect();
        let rep_res = compute_p370_quality(&freqs_res, &s_res).unwrap();
        assert!(rep_res.is_harmonic_grid);
        assert!((rep_res.pqmi_pct - 100.0).abs() < 1e-9);
        assert!((rep_res.rqmi_pct - 100.0).abs() < 1e-9);
        assert!(rep_res.cqmi_pct >= 95.0, "resonator CQMi={}", rep_res.cqmi_pct);
        assert_eq!(rep_res.overall_label, "good");
    }

    #[test]
    fn causal_delayed_transmission_line_passes_causality() {
        // Delayed lowpass S21 = exp(-i * w * tau_d) / (1 + i * w * tau_rc), symmetric 2-port
        let tau_d = 0.6e-9_f64;
        let tau_rc = 1.0 / (2.0 * PI * 2.0e9);
        let freqs: Vec<f64> = (0..=200).map(|k| (k as f64) * 50.0e6).collect();
        let s_line: Vec<Vec<Vec<C64>>> = freqs
            .iter()
            .map(|&f| {
                let w = 2.0 * PI * f;
                let (s, c) = (-w * tau_d).sin_cos();
                let s21 = C64::new(c, s) / C64::new(1.0, w * tau_rc);
                vec![vec![C64::ZERO, s21], vec![s21, C64::ZERO]]
            })
            .collect();
        let rep = compute_p370_quality(&freqs, &s_line).unwrap();
        assert!((rep.pqmi_pct - 100.0).abs() < 1e-9);
        assert!((rep.rqmi_pct - 100.0).abs() < 1e-9);
        assert!(rep.cqmi_pct >= 95.0, "delayed line CQMi={}", rep.cqmi_pct);
    }

    #[test]
    fn non_causal_non_passive_and_non_reciprocal_score_low() {
        let freqs: Vec<f64> = (0..=100).map(|k| (k as f64) * 100.0e6).collect();
        let tau = 1.0 / (2.0 * PI * 2.0e9);

        // 1. Zero-imaginary Lorentzian (non-causal)
        let s_zero_im: Vec<Vec<Vec<C64>>> = freqs
            .iter()
            .map(|&f| {
                let w = 2.0 * PI * f;
                vec![vec![C64::new(1.0 / (1.0 + (w * tau).powi(2)), 0.0)]]
            })
            .collect();
        let r1 = compute_p370_quality(&freqs, &s_zero_im).unwrap();
        assert!(r1.cqmi_pct < 60.0, "zero-imag CQMi={} should be poor", r1.cqmi_pct);
        assert_eq!(r1.cqmi_label, "poor");

        // 2. Constant non-real phase shift S = i (or exp(i*pi/3)) -> non-causal
        let s_const_phase: Vec<Vec<Vec<C64>>> = freqs.iter().map(|_| vec![vec![C64::new(0.5, 0.8660254)]]).collect();
        let r2 = compute_p370_quality(&freqs, &s_const_phase).unwrap();
        assert!(r2.cqmi_pct < 50.0, "constant-phase CQMi={} should be poor", r2.cqmi_pct);

        // 3. Anti-causal time advance exp(+i * w * tau) -> non-causal
        let s_adv: Vec<Vec<Vec<C64>>> = freqs
            .iter()
            .map(|&f| {
                let w = 2.0 * PI * f;
                let (s, c) = (w * 0.5e-9).sin_cos();
                vec![vec![C64::new(c, s)]]
            })
            .collect();
        let r3 = compute_p370_quality(&freqs, &s_adv).unwrap();
        assert!(r3.cqmi_pct < 50.0, "time-advance CQMi={} should be poor", r3.cqmi_pct);

        // 4. Non-passive |S| = 1.3 -> low PQMi
        let s_gain: Vec<Vec<Vec<C64>>> = freqs.iter().map(|_| vec![vec![C64::new(1.3, 0.0)]]).collect();
        let r4 = compute_p370_quality(&freqs, &s_gain).unwrap();
        assert!((r4.pqmi_pct - 70.0).abs() < 1e-9, "PQMi={}", r4.pqmi_pct);
        assert_eq!(r4.pqmi_label, "poor");

        // 5. Non-reciprocal isolator S21 = 1, S12 = 0 -> low RQMi
        let s_iso: Vec<Vec<Vec<C64>>> =
            freqs.iter().map(|_| vec![vec![C64::ZERO, C64::ZERO], vec![C64::ONE, C64::ZERO]]).collect();
        let r5 = compute_p370_quality(&freqs, &s_iso).unwrap();
        assert!(r5.rqmi_pct < 40.0, "isolator RQMi={}", r5.rqmi_pct);
        assert_eq!(r5.rqmi_label, "poor");
    }

    #[test]
    fn non_uniform_and_band_limited_grids_emit_warnings() {
        let freqs = vec![1.0e9, 1.3e9, 2.0e9, 2.5e9, 4.0e9];
        let s: Vec<Vec<Vec<C64>>> = freqs.iter().map(|_| vec![vec![C64::new(0.5, 0.0)]]).collect();
        let rep = compute_p370_quality(&freqs, &s).unwrap();
        assert!(!rep.is_harmonic_grid);
        assert!(!rep.warnings.is_empty());
    }
}
