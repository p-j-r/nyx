// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Guarded sparse Polynomial Chaos Expansion (PCE) surrogates and analytic Sobol' variance
//! decompositions (`ADR 0153`).
//!
//! Fits orthonormal Legendre (`Uniform`) and probabilists' Hermite (`Normal`) polynomial bases
//! over multi-dimensional parametric samples via deterministic `faer` thin SVD (`0-ULP`), selects
//! polynomial degree by Blatman–Sudret analytic leave-one-out cross-validation ($Q^2_{\text{LOO}}$),
//! extracts closed-form mean, variance, first-order $S_j$, and total-effect $S_{T_j}$ Sobol'
//! indices directly from PCE coefficients, and isolates surrogate LOO error strictly inside
//! [`EpistemicInterval`] per ASME V&V 20 while refusing non-smooth surrogates ($Q^2_{\text{LOO}} < 0.99$).

use crate::uq_core::{outer_pbox, AleatoricEstimate, EpistemicInterval, UqQuantity};
use femcore::linalg::faer_glue::thin_svd_uv_c64;
use femcore::linalg::scalar::C64;
use nyx_physics::Error;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

const MAX_PCE_DEGREE: usize = 16;
const MAX_PCE_BASIS: usize = 1024;
const SINGULAR_REL_TOL: f64 = 1.0e-12;
const Z95: f64 = 1.959_963_984_540_054;

/// Supported parametric input marginals for orthonormal polynomial chaos bases.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum PceDistribution {
    Uniform { min: f64, max: f64 },
    Normal { mean: f64, sigma: f64 },
}

impl PceDistribution {
    fn validate(&self, name: &str) -> Result<(), Error> {
        match *self {
            Self::Uniform { min, max } => {
                if !(min.is_finite() && max.is_finite() && max > min) {
                    return Err(Error::invalid(format!(
                        "PCE parameter '{name}' Uniform requires finite min < max, got [{min}, {max}]"
                    )));
                }
            }
            Self::Normal { mean, sigma } => {
                if !(mean.is_finite() && sigma.is_finite() && sigma > 0.0) {
                    return Err(Error::invalid(format!(
                        "PCE parameter '{name}' Normal requires finite mean and sigma > 0, got ({mean}, {sigma})"
                    )));
                }
            }
        }
        Ok(())
    }

    #[inline]
    fn to_standard_coord(self, x: f64) -> f64 {
        match self {
            Self::Uniform { min, max } => (2.0 * (x - min) / (max - min)) - 1.0,
            Self::Normal { mean, sigma } => (x - mean) / sigma,
        }
    }

    #[inline]
    fn std_dev(&self) -> f64 {
        match *self {
            Self::Uniform { min, max } => (max - min) / 12.0_f64.sqrt(),
            Self::Normal { sigma, .. } => sigma,
        }
    }

    #[inline]
    fn eval_poly_row(&self, xi: f64, max_deg: usize) -> Vec<f64> {
        let mut out = vec![0.0_f64; max_deg + 1];
        out[0] = 1.0;
        if max_deg == 0 {
            return out;
        }
        match *self {
            Self::Uniform { .. } => {
                let mut p_prev2 = 1.0_f64;
                let mut p_prev1 = xi;
                out[1] = 3.0_f64.sqrt() * p_prev1;
                for (k, slot) in out.iter_mut().enumerate().take(max_deg + 1).skip(2) {
                    let kf = k as f64;
                    let pk = ((2.0 * kf - 1.0) * xi * p_prev1 - (kf - 1.0) * p_prev2) / kf;
                    *slot = (2.0 * kf + 1.0).sqrt() * pk;
                    p_prev2 = p_prev1;
                    p_prev1 = pk;
                }
            }
            Self::Normal { .. } => {
                out[1] = xi;
                for k in 2..=max_deg {
                    let kf = k as f64;
                    out[k] = (xi / kf.sqrt()) * out[k - 1] - ((kf - 1.0) / kf).sqrt() * out[k - 2];
                }
            }
        }
        out
    }
}

/// Named marginal specification for one uncertain PCE input variable.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PceParamSpec {
    pub name: String,
    pub dist: PceDistribution,
}

/// Configuration options for [`fit_pce`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PceOptions {
    pub max_degree: usize,
    pub q_norm: f64,
    pub min_q2_loo: f64,
    pub strict_guard: bool,
    pub qoi_name: String,
    pub unit: String,
}

impl Default for PceOptions {
    fn default() -> Self {
        Self {
            max_degree: 6,
            q_norm: 1.0,
            min_q2_loo: 0.99,
            strict_guard: true,
            qoi_name: "qoi".into(),
            unit: String::new(),
        }
    }
}

/// Fitted PCE surrogate, analytic Sobol' sensitivity indices, and isolated LOO error interval.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PceReport {
    pub certified: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub refusal_reason: Option<String>,
    pub degree: usize,
    pub n_basis: usize,
    pub n_samples: usize,
    pub r2: f64,
    pub q2_loo: f64,
    pub loo_rmse: f64,
    pub max_loo_abs_err: f64,
    pub mean: f64,
    pub variance: f64,
    pub std_dev: f64,
    pub sobol_first: BTreeMap<String, f64>,
    pub sobol_total: BTreeMap<String, f64>,
    pub multi_indices: Vec<Vec<usize>>,
    pub coefficients: Vec<f64>,
    pub epistemic_surrogate: EpistemicInterval,
    pub uq_quantity: UqQuantity,
}

fn generate_multi_indices(dim: usize, max_deg: usize, q_norm: f64, max_terms: usize) -> Option<Vec<Vec<usize>>> {
    struct Cfg {
        q_cap: f64,
        q_norm: f64,
        max_terms: usize,
    }
    fn rec(pos: usize, rem_l1: usize, q_acc: f64, cfg: &Cfg, cur: &mut [usize], out: &mut Vec<Vec<usize>>) -> bool {
        if out.len() > cfg.max_terms {
            return false;
        }
        if pos == cur.len() {
            out.push(cur.to_vec());
            return out.len() <= cfg.max_terms;
        }
        for d in 0..=rem_l1 {
            let next_q = q_acc + if d == 0 { 0.0 } else { (d as f64).powf(cfg.q_norm) };
            if next_q > cfg.q_cap {
                break;
            }
            cur[pos] = d;
            if !rec(pos + 1, rem_l1 - d, next_q, cfg, cur, out) {
                return false;
            }
        }
        true
    }
    let mut out = Vec::new();
    let mut current = vec![0usize; dim];
    let q_cap = if max_deg == 0 { 0.0 } else { (max_deg as f64).powf(q_norm) * (1.0 + 1.0e-11) + 1.0e-12 };
    let cfg = Cfg { q_cap, q_norm, max_terms };
    if !rec(0, max_deg, 0.0, &cfg, &mut current, &mut out) {
        return None;
    }
    out.sort_by(|a, b| {
        let sa: usize = a.iter().sum();
        let sb: usize = b.iter().sum();
        sa.cmp(&sb).then_with(|| a.cmp(b))
    });
    Some(out)
}

struct CandidateFit {
    deg: usize,
    multi_indices: Vec<Vec<usize>>,
    coeffs: Vec<f64>,
    r2: f64,
    q2_loo: f64,
    loo_rmse: f64,
    max_loo_abs_err: f64,
}

fn eval_basis_matrix(poly_tables: &[Vec<Vec<f64>>], multi_indices: &[Vec<usize>], n_samples: usize) -> Vec<C64> {
    let n_basis = multi_indices.len();
    let dim = poly_tables.len();
    let mut psi = vec![C64::ZERO; n_samples * n_basis];
    for (col, alpha) in multi_indices.iter().enumerate() {
        let col_offset = col * n_samples;
        for row in 0..n_samples {
            let mut val = 1.0_f64;
            for j in 0..dim {
                val *= poly_tables[j][row][alpha[j]];
            }
            psi[col_offset + row] = C64::new(val, 0.0);
        }
    }
    psi
}

fn solve_candidate(
    deg: usize,
    multi_indices: Vec<Vec<usize>>,
    poly_tables: &[Vec<Vec<f64>>],
    values: &[f64],
    var_y: f64,
) -> Result<Option<CandidateFit>, Error> {
    let n_samples = values.len();
    let n_basis = multi_indices.len();
    if n_basis == 0 || n_basis > n_samples {
        return Ok(None);
    }

    let psi = eval_basis_matrix(poly_tables, &multi_indices, n_samples);
    let (s, u, v) = thin_svd_uv_c64(&psi, n_samples, n_basis).map_err(|e| Error::from_kernel(e.to_string()))?;
    let s_max = s.iter().copied().fold(0.0_f64, f64::max);
    if !(s_max > 0.0 && s_max.is_finite()) {
        return Ok(None);
    }
    let s_tol = SINGULAR_REL_TOL * s_max;

    let mut coeffs = vec![0.0_f64; n_basis];
    let mut leverage = vec![0.0_f64; n_samples];
    for (k, &sk) in s.iter().enumerate().take(n_basis) {
        if sk <= s_tol {
            continue;
        }
        let u_off = k * n_samples;
        let v_off = k * n_basis;
        let mut uk_hy = C64::ZERO;
        for i in 0..n_samples {
            let uik = u[u_off + i];
            leverage[i] += uik.norm_sqr();
            uk_hy += uik.conj() * values[i];
        }
        let scale = uk_hy / sk;
        for j in 0..n_basis {
            coeffs[j] += (v[v_off + j] * scale).re;
        }
    }
    if coeffs.iter().any(|c| !c.is_finite()) {
        return Ok(None);
    }

    let mut fit_sq = 0.0_f64;
    let mut loo_sq = 0.0_f64;
    let mut max_loo = 0.0_f64;
    for i in 0..n_samples {
        let denom = 1.0 - leverage[i];
        if denom <= 1.0e-10 {
            return Ok(None);
        }
        let mut y_hat = 0.0_f64;
        for j in 0..n_basis {
            y_hat += psi[j * n_samples + i].re * coeffs[j];
        }
        let res = values[i] - y_hat;
        let e_loo = (res / denom).abs();
        fit_sq += res * res;
        loo_sq += e_loo * e_loo;
        max_loo = max_loo.max(e_loo);
    }

    let nf = n_samples as f64;
    let mse_fit = fit_sq / nf;
    let mse_loo = loo_sq / nf;
    let (r2, q2_loo) = if var_y <= 1.0e-30 {
        (if mse_fit <= 1.0e-30 { 1.0 } else { 0.0 }, if mse_loo <= 1.0e-30 { 1.0 } else { 0.0 })
    } else {
        (1.0 - mse_fit / var_y, 1.0 - mse_loo / var_y)
    };
    if !q2_loo.is_finite() {
        return Ok(None);
    }

    Ok(Some(CandidateFit {
        deg,
        multi_indices,
        coeffs,
        r2,
        q2_loo,
        loo_rmse: mse_loo.sqrt(),
        max_loo_abs_err: max_loo,
    }))
}

/// Fits a degree-adaptive sparse orthonormal Polynomial Chaos surrogate with Blatman–Sudret
/// analytic $Q^2_{\text{LOO}}$ cross-validation and Sobol' global sensitivity decomposition.
pub fn fit_pce(
    params: &[PceParamSpec],
    samples: &[Vec<f64>],
    values: &[f64],
    opts: &PceOptions,
) -> Result<PceReport, Error> {
    let dim = params.len();
    if dim == 0 {
        return Err(Error::invalid("fit_pce requires at least one parameter"));
    }
    let mut seen_names = BTreeSet::new();
    for p in params {
        if p.name.trim().is_empty() {
            return Err(Error::invalid("PCE parameter name cannot be empty"));
        }
        if !seen_names.insert(p.name.as_str()) {
            return Err(Error::invalid(format!("duplicate PCE parameter name '{}'", p.name)));
        }
        p.dist.validate(&p.name)?;
    }
    if !(opts.q_norm.is_finite() && opts.q_norm > 0.0 && opts.q_norm <= 1.0) {
        return Err(Error::invalid(format!("q_norm must lie in (0, 1], got {}", opts.q_norm)));
    }
    if !(opts.min_q2_loo.is_finite() && (0.0..=1.0).contains(&opts.min_q2_loo)) {
        return Err(Error::invalid(format!("min_q2_loo must lie in [0, 1], got {}", opts.min_q2_loo)));
    }
    if samples.len() != values.len() {
        return Err(Error::invalid(format!(
            "samples length ({}) does not match values length ({})",
            samples.len(),
            values.len()
        )));
    }
    let n_samples = samples.len();
    if n_samples < 3 {
        return Err(Error::invalid(format!("fit_pce requires at least 3 samples for LOO validation, got {n_samples}")));
    }
    for (i, row) in samples.iter().enumerate() {
        if row.len() != dim {
            return Err(Error::invalid(format!("sample row {i} has length {}, expected {dim}", row.len())));
        }
        if row.iter().any(|v| !v.is_finite()) {
            return Err(Error::NonFinite(format!("sample row {i} contains non-finite coordinates")));
        }
    }
    if values.iter().any(|v| !v.is_finite()) {
        return Err(Error::NonFinite("values slice contains non-finite numbers".into()));
    }

    let max_deg = opts.max_degree.clamp(1, MAX_PCE_DEGREE);
    let mut poly_tables: Vec<Vec<Vec<f64>>> = Vec::with_capacity(dim);
    for (j, p) in params.iter().enumerate() {
        let mut rows_j = Vec::with_capacity(n_samples);
        for row in samples {
            let xi = p.dist.to_standard_coord(row[j]);
            rows_j.push(p.dist.eval_poly_row(xi, max_deg));
        }
        poly_tables.push(rows_j);
    }

    let y_mean = values.iter().sum::<f64>() / (n_samples as f64);
    let var_y = values.iter().map(|&y| (y - y_mean) * (y - y_mean)).sum::<f64>() / (n_samples as f64);

    let mut best: Option<CandidateFit> = None;
    for deg in 0..=max_deg {
        let cap = MAX_PCE_BASIS.min(n_samples.saturating_sub(2).max(1));
        if deg >= 1 && n_samples < 4 {
            break;
        }
        let Some(indices) = generate_multi_indices(dim, deg, opts.q_norm, cap) else {
            break;
        };
        if deg >= 1 && indices.len() + 2 > n_samples {
            break;
        }
        if let Some(cand) = solve_candidate(deg, indices, &poly_tables, values, var_y)? {
            let replace = match &best {
                None => true,
                Some(prev) => cand.q2_loo > prev.q2_loo + 1.0e-12,
            };
            if replace {
                best = Some(cand);
            }
        }
    }

    let best = best.ok_or_else(|| {
        Error::invalid("fit_pce could not construct a well-conditioned polynomial basis for the supplied samples")
    })?;

    let n_basis = best.multi_indices.len();
    let mean = best.coeffs[0];
    let variance = best.coeffs[1..].iter().map(|&c| c * c).sum::<f64>();
    let std_dev = variance.sqrt();

    let mut sobol_first = BTreeMap::new();
    let mut sobol_total = BTreeMap::new();
    let mut sensitivities = BTreeMap::new();
    let mut linear_var = 0.0_f64;

    for (j, p) in params.iter().enumerate() {
        let mut s1 = 0.0_f64;
        let mut st = 0.0_f64;
        let mut c_lin = 0.0_f64;
        if variance > 1.0e-30 {
            for (k, alpha) in best.multi_indices.iter().enumerate().skip(1) {
                if alpha[j] > 0 {
                    let c2 = best.coeffs[k] * best.coeffs[k];
                    st += c2;
                    let total_deg: usize = alpha.iter().sum();
                    if alpha[j] == total_deg {
                        s1 += c2;
                    }
                    if total_deg == 1 {
                        c_lin = best.coeffs[k];
                    }
                }
            }
            s1 /= variance;
            st /= variance;
        }
        linear_var += c_lin * c_lin;
        sobol_first.insert(p.name.clone(), s1);
        sobol_total.insert(p.name.clone(), st);
        sensitivities.insert(p.name.clone(), c_lin / p.dist.std_dev());
    }

    let linear_sigma = linear_var.sqrt();
    let denom = mean.abs().max(1.0e-300);
    let rel_linear_sigma = if mean.is_finite() && mean.abs() > 0.0 { linear_sigma / denom } else { 0.0 };
    let rel_std = if mean.is_finite() && mean.abs() > 0.0 { std_dev / denom } else { 0.0 };
    let ci_68 = [mean - std_dev, mean + std_dev];
    let ci_95 = [mean - Z95 * std_dev, mean + Z95 * std_dev];

    let epistemic_surrogate = EpistemicInterval::from_bounds(
        mean - 2.0 * best.loo_rmse,
        mean + 2.0 * best.loo_rmse,
        mean,
        "pce_loo_2sigma",
        false,
    );
    let aleatoric = AleatoricEstimate {
        linear_sigma,
        rel_linear_sigma,
        mc_mean: mean,
        mc_sigma: std_dev,
        rel_mc_sigma: rel_std,
        ci_68,
        ci_95,
        variance_contributions: sobol_total.clone(),
        sensitivities,
    };
    let outer_envelope = outer_pbox(mean, Some(&aleatoric), Some(&epistemic_surrogate));
    let uq_quantity = UqQuantity {
        name: opts.qoi_name.clone(),
        unit: opts.unit.clone(),
        nominal: mean,
        aleatoric: Some(aleatoric),
        epistemic: Some(epistemic_surrogate.clone()),
        outer_envelope,
    };

    let certified = best.q2_loo.is_finite() && best.q2_loo >= opts.min_q2_loo;
    let refusal_reason = if certified {
        None
    } else {
        Some(format!(
            "PCE surrogate refused: Q^2_LOO = {:.6} < {:.4} (non-smooth or resonant QoI; use QMC direct statistics instead)",
            best.q2_loo, opts.min_q2_loo
        ))
    };
    if !certified && opts.strict_guard {
        return Err(Error::invalid(refusal_reason.unwrap()));
    }

    Ok(PceReport {
        certified,
        refusal_reason,
        degree: best.deg,
        n_basis,
        n_samples,
        r2: best.r2,
        q2_loo: best.q2_loo,
        loo_rmse: best.loo_rmse,
        max_loo_abs_err: best.max_loo_abs_err,
        mean,
        variance,
        std_dev,
        sobol_first,
        sobol_total,
        multi_indices: best.multi_indices,
        coefficients: best.coeffs,
        epistemic_surrogate,
        uq_quantity,
    })
}

/// Evaluates a fitted PCE surrogate at one physical parameter vector `x`.
pub fn eval_pce(report: &PceReport, params: &[PceParamSpec], x: &[f64]) -> Result<f64, Error> {
    if params.len() != x.len() {
        return Err(Error::invalid(format!("eval_pce expected {} parameter values, got {}", params.len(), x.len())));
    }
    if x.iter().any(|v| !v.is_finite()) {
        return Err(Error::NonFinite("eval_pce input point contains non-finite values".into()));
    }
    if report.multi_indices.len() != report.coefficients.len() {
        return Err(Error::invalid("PceReport multi_indices/coefficients length mismatch"));
    }
    let mut max_deg = 0usize;
    for alpha in &report.multi_indices {
        if alpha.len() != params.len() {
            return Err(Error::invalid("PceReport multi-index dimension mismatch"));
        }
        for &d in alpha {
            max_deg = max_deg.max(d);
        }
    }
    let mut polys = Vec::with_capacity(params.len());
    for (j, p) in params.iter().enumerate() {
        p.dist.validate(&p.name)?;
        polys.push(p.dist.eval_poly_row(p.dist.to_standard_coord(x[j]), max_deg));
    }
    let mut sum = 0.0_f64;
    for (alpha, &coeff) in report.multi_indices.iter().zip(&report.coefficients) {
        let mut prod = coeff;
        for (j, &d) in alpha.iter().enumerate() {
            prod *= polys[j][d];
        }
        sum += prod;
    }
    Ok(sum)
}
