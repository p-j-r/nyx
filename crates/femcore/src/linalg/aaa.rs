// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Deterministic matrix-valued Adaptive AAA / Loewner rational interpolation for bounded
//! terminated scattering matrices $\mathbf{S}(\omega) \in \mathbb{C}^{P \times P}$ ($\lVert \mathbf{S} \rVert_2 \le 1$).
//!
//! Used by `nyx-ems` and `nyx-sms` driven frequency sweeps to sample expensive full-order
//! FEM solves adaptively at Chebyshev seeds + greedy rational error maxima while reusing
//! a single sparse symbolic LU factorization across the sweep.
//!
//! All state uses sorted arrays and [`BTreeMap`] / [`BTreeSet`] (no `HashMap` / `HashSet`),
//! and small dense complex SVDs run sequentially inside [`thin_svd_uv_c64`], guaranteeing
//! `0 ULP` bitwise determinism across thread counts and repeated invocations.

use crate::linalg::faer_glue::thin_svd_uv_c64;
use crate::linalg::scalar::C64;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

/// Configuration for deterministic matrix-valued Adaptive AAA / Loewner sampling.
#[derive(Clone, Debug)]
pub struct AdaptiveAaaConfig {
    /// Target relative rational approximation delta tolerance (`> 0.0`).
    pub tol: f64,
    /// Maximum number of expensive full-order evaluations allowed (`>= 1`).
    pub max_samples: usize,
    /// Number of initial Chebyshev-Lobatto seed nodes across `[f_min, f_max]` (`5..=7` when `max_samples >= 5`).
    pub n_seed: usize,
    /// Optional explicit seed frequencies (Hz) merged deterministically into the initial sample set.
    pub seed_freqs_hz: Vec<f64>,
}

impl Default for AdaptiveAaaConfig {
    fn default() -> Self {
        Self {
            tol: 1e-3,
            max_samples: 16,
            n_seed: 7,
            seed_freqs_hz: Vec::new(),
        }
    }
}

/// Converged barycentric rational matrix interpolant:
/// $$R(s) = \frac{\sum_{k=1}^{K} \frac{w_k \mathbf{S}_k}{s - s_k}}{\sum_{k=1}^{K} \frac{w_k}{s - s_k}}, \qquad s = \frac{i\omega}{\omega_{\text{scale}}}.$$
#[derive(Clone, Debug)]
pub struct MatrixAaaModel {
    pub p_ports: usize,
    pub omega_scale: f64,
    pub support_freqs_hz: Vec<f64>,
    pub support_omegas: Vec<f64>,
    /// Row-major flattened `P x P` values (`[support][p * P + q]`).
    pub support_values: Vec<Vec<C64>>,
    pub weights: Vec<C64>,
}

impl MatrixAaaModel {
    /// Evaluates the rational matrix model at angular frequency `omega` (rad/s),
    /// returning row-major flattened `P * P` complex entries.
    pub fn eval_at_omega(&self, omega: f64) -> Vec<C64> {
        let k_len = self.support_omegas.len();
        let p2 = self.p_ports * self.p_ports;
        if k_len == 0 || p2 == 0 {
            return vec![C64::ZERO; p2];
        }
        if k_len == 1 {
            return self.support_values[0].clone();
        }

        let w_min = self
            .support_omegas
            .iter()
            .copied()
            .fold(f64::INFINITY, f64::min);
        let w_max = self
            .support_omegas
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max);
        let w_span = (w_max - w_min).max(self.omega_scale).max(1e-30);

        let mut k_near = 0usize;
        let mut d_min = f64::INFINITY;
        for (k, &wk) in self.support_omegas.iter().enumerate() {
            let d = (omega - wk).abs();
            if d < d_min {
                d_min = d;
                k_near = k;
            }
        }
        if d_min <= 1e-14 * w_span {
            return self.support_values[k_near].clone();
        }

        let max_w = self
            .weights
            .iter()
            .map(|w| w.norm())
            .fold(0.0_f64, f64::max);

        // Residue-free barycentric form near a support node when `w[k_near]` is non-negligible:
        // R(s) = (w_k S_k + (s - s_k) sum_{j != k} w_j S_j / (s - s_j))
        //      / (w_k     + (s - s_k) sum_{j != k} w_j     / (s - s_j))
        if d_min <= 1e-10 * w_span && self.weights[k_near].norm() > 1e-14 * max_w {
            let dz_near = diff_s(omega, self.support_omegas[k_near], self.omega_scale);
            let mut sum_num = vec![C64::ZERO; p2];
            let mut sum_den = C64::ZERO;
            for j in 0..k_len {
                if j == k_near {
                    continue;
                }
                let wj = self.weights[j];
                if wj.re == 0.0 && wj.im == 0.0 {
                    continue;
                }
                let dz = diff_s(omega, self.support_omegas[j], self.omega_scale);
                let c_j = wj / dz;
                sum_den += c_j;
                let sj = &self.support_values[j];
                for q in 0..p2 {
                    sum_num[q] += c_j * sj[q];
                }
            }
            let wk = self.weights[k_near];
            let sk = &self.support_values[k_near];
            let den = wk + dz_near * sum_den;
            if den.norm() <= 1e-300 {
                return vec![C64::new(1e30, 0.0); p2];
            }
            let inv_den = C64::ONE / den;
            return (0..p2)
                .map(|q| (wk * sk[q] + dz_near * sum_num[q]) * inv_den)
                .collect();
        }

        let mut num = vec![C64::ZERO; p2];
        let mut den = C64::ZERO;
        for j in 0..k_len {
            let wj = self.weights[j];
            if wj.re == 0.0 && wj.im == 0.0 {
                continue;
            }
            let dz = diff_s(omega, self.support_omegas[j], self.omega_scale);
            let c_j = wj / dz;
            den += c_j;
            let sj = &self.support_values[j];
            for q in 0..p2 {
                num[q] += c_j * sj[q];
            }
        }
        if den.norm() <= 1e-300 {
            return vec![C64::new(1e30, 0.0); p2];
        }
        let inv_den = C64::ONE / den;
        num.into_iter().map(|v| v * inv_den).collect()
    }

    /// Evaluates the rational matrix model at `freq_hz` (Hz), returning a `P x P` matrix.
    pub fn eval_matrix(&self, freq_hz: f64) -> Vec<Vec<C64>> {
        let flat = self.eval_at_omega(2.0 * PI * freq_hz);
        unflatten_row_major(&flat, self.p_ports)
    }
}

/// Output of [`adaptive_aaa_sample`].
#[derive(Clone, Debug)]
pub struct AdaptiveAaaResult {
    /// Interpolated/sampled `P x P` complex matrices aligned with `freqs_hz`.
    pub matrices: Vec<Vec<Vec<C64>>>,
    /// Per-frequency relative delta `||R^(m) - R^(m-1)||_F / s_scale` (`0.0` at directly sampled frequencies).
    pub per_freq_deltas: Vec<f64>,
    /// Maximum relative delta across the candidate grid at termination.
    pub max_rel_delta: f64,
    /// Number of full-order oracle evaluations executed.
    pub sample_count: usize,
    /// Frequencies (Hz) evaluated by the full-order oracle in deterministic evaluation order.
    pub sample_freqs_hz: Vec<f64>,
    /// Number of barycentric support points in the converged AAA model (`0` if all requested points were solved directly).
    pub support_count: usize,
    /// Converged rational model (`None` when all requested points were solved directly without interpolation).
    pub model: Option<MatrixAaaModel>,
}

#[inline]
fn diff_s(omega_a: f64, omega_b: f64, omega_scale: f64) -> C64 {
    C64::new(0.0, (omega_a - omega_b) / omega_scale)
}

#[inline]
fn fro_norm(v: &[C64]) -> f64 {
    v.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt()
}

#[inline]
fn fro_diff(a: &[C64], b: &[C64]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(&x, &y)| (x - y).norm_sqr())
        .sum::<f64>()
        .sqrt()
}

fn flatten_row_major(mat: &[Vec<C64>], p: usize) -> Result<Vec<C64>, String> {
    if mat.len() != p || mat.iter().any(|row| row.len() != p) {
        return Err(format!("AAA expected {p}x{p} complex matrix"));
    }
    let mut flat = Vec::with_capacity(p * p);
    for row in mat {
        flat.extend_from_slice(row);
    }
    if flat.iter().any(|v| !v.is_finite()) {
        return Err("AAA encountered non-finite matrix entry".into());
    }
    Ok(flat)
}

fn unflatten_row_major(flat: &[C64], p: usize) -> Vec<Vec<C64>> {
    (0..p).map(|r| flat[r * p..(r + 1) * p].to_vec()).collect()
}

fn build_model(
    samples: &[(f64, f64, Vec<C64>)],
    support: &[usize],
    weights: Vec<C64>,
    p_ports: usize,
    omega_scale: f64,
) -> MatrixAaaModel {
    MatrixAaaModel {
        p_ports,
        omega_scale,
        support_freqs_hz: support.iter().map(|&i| samples[i].0).collect(),
        support_omegas: support.iter().map(|&i| samples[i].1).collect(),
        support_values: support.iter().map(|&i| samples[i].2.clone()).collect(),
        weights,
    }
}

/// Fits a deterministic matrix-valued AAA rational barycentric model onto sorted `samples`.
/// Returns `(model, max_test_rel_err, worst_sample_idx)`.
fn fit_aaa_on_samples(
    samples: &[(f64, f64, Vec<C64>)],
    p_ports: usize,
    omega_scale: f64,
    cand_omegas: &[f64],
    preferred_tol: f64,
) -> Result<(MatrixAaaModel, f64, usize), String> {
    let m = samples.len();
    let p2 = p_ports * p_ports;
    debug_assert!(m >= 1 && p_ports >= 1);

    let s_scale = samples
        .iter()
        .map(|s| fro_norm(&s.2))
        .fold(0.0_f64, f64::max)
        .max(1e-30);
    let s_bound = s_scale.max(1.0);

    if m == 1 {
        let model = build_model(samples, &[0], vec![C64::ONE], p_ports, omega_scale);
        return Ok((model, 0.0, 0));
    }

    let max_diff0 = samples
        .iter()
        .skip(1)
        .map(|s| fro_diff(&s.2, &samples[0].2))
        .fold(0.0_f64, f64::max);
    if max_diff0 <= 1e-13 * s_scale {
        let model = build_model(samples, &[0], vec![C64::ONE], p_ports, omega_scale);
        return Ok((model, max_diff0 / s_scale, 0));
    }

    let mut s_mean = vec![C64::ZERO; p2];
    let inv_m = 1.0 / (m as f64);
    for (_, _, vals) in samples {
        for q in 0..p2 {
            s_mean[q] += vals[q] * inv_m;
        }
    }
    let mut j0 = 0usize;
    let mut best_d = -1.0_f64;
    for (j, (_, _, vals)) in samples.iter().enumerate() {
        let d = fro_diff(vals, &s_mean);
        if d > best_d {
            best_d = d;
            j0 = j;
        }
    }

    let mut support = vec![j0];
    let mut test: BTreeSet<usize> = (0..m).filter(|&j| j != j0).collect();
    let mut weights = vec![C64::ONE];

    // Maximum support count so the (|T| * P^2) x k Loewner matrix keeps >= k - 1 rows
    // (unique 1D nullspace or overdetermined least-squares).
    let k_max = ((m * p2 + 1) / (p2 + 1)).min(m.saturating_sub(1)).max(1);

    let mut best_1: Option<(MatrixAaaModel, f64, usize)> = None;
    let mut best_bounded_ge2: Option<(MatrixAaaModel, f64, usize)> = None;
    let mut best_any_ge2: Option<(MatrixAaaModel, f64, usize)> = None;

    loop {
        let model = build_model(samples, &support, weights.clone(), p_ports, omega_scale);

        let mut worst_t = *test.iter().next().unwrap_or(&0);
        let mut max_test_err = -1.0_f64;
        for &t in &test {
            let pred = model.eval_at_omega(samples[t].1);
            let err = fro_diff(&samples[t].2, &pred);
            if err > max_test_err {
                max_test_err = err;
                worst_t = t;
            }
        }
        let rel_err = max_test_err / s_scale;

        let is_bounded = if support.len() == 1 || cand_omegas.is_empty() {
            true
        } else {
            let cand_max = cand_omegas
                .iter()
                .map(|&w| fro_norm(&model.eval_at_omega(w)))
                .fold(0.0_f64, f64::max);
            cand_max.is_finite() && cand_max <= 4.0 * s_bound
        };

        if support.len() == 1 {
            best_1 = Some((model, rel_err, worst_t));
        } else {
            if best_any_ge2
                .as_ref()
                .is_none_or(|(_, prev_e, _)| rel_err < *prev_e)
            {
                best_any_ge2 = Some((model.clone(), rel_err, worst_t));
            }
            if is_bounded
                && best_bounded_ge2
                    .as_ref()
                    .is_none_or(|(_, prev_e, _)| rel_err < prev_e * (1.0 - 1e-12))
            {
                best_bounded_ge2 = Some((model, rel_err, worst_t));
            }
        }

        let stop_err = (0.05 * preferred_tol).clamp(1e-12, 1e-6);
        if is_bounded && rel_err <= stop_err {
            break;
        }
        if support.len() >= k_max || test.len() <= 1 {
            break;
        }

        support.push(worst_t);
        test.remove(&worst_t);

        let ncols = support.len();
        let n_rows = test.len() * p2;
        let eff_rows = n_rows.max(ncols);
        let mut data = vec![C64::ZERO; eff_rows * ncols];
        for (col_l, &s_idx) in support.iter().enumerate() {
            let (_, w_s, ref val_s) = samples[s_idx];
            for (row_i, &t_idx) in test.iter().enumerate() {
                let (_, w_t, ref val_t) = samples[t_idx];
                let denom = diff_s(w_t, w_s, omega_scale);
                let inv_denom = C64::ONE / denom;
                let base = col_l * eff_rows + row_i * p2;
                for q in 0..p2 {
                    data[base + q] = (val_t[q] - val_s[q]) * inv_denom;
                }
            }
        }

        let (_s_vals, _u, v) = thin_svd_uv_c64(&data, eff_rows, ncols)
            .map_err(|e| format!("AAA thin SVD failed: {e}"))?;
        let col_off = (ncols - 1) * ncols;
        weights = (0..ncols).map(|r| v[col_off + r]).collect();
    }

    if let Some((b_mod, b_err, b_wt)) = best_bounded_ge2 {
        let any_err = best_any_ge2.as_ref().map_or(f64::INFINITY, |(_, e, _)| *e);
        if b_err <= (10.0 * preferred_tol).max(1e-10) || b_err <= 2.0 * any_err {
            return Ok((b_mod, b_err, b_wt));
        }
    }
    if let Some(any) = best_any_ge2 {
        return Ok(any);
    }
    best_1.ok_or_else(|| "AAA failed to construct rational model".into())
}

fn chebyshev_lobatto_seeds(f_min: f64, f_max: f64, n_seed: usize) -> Vec<f64> {
    if n_seed <= 1 || f_max <= f_min {
        return vec![0.5 * (f_min + f_max)];
    }
    let mid = 0.5 * (f_min + f_max);
    let half = 0.5 * (f_max - f_min);
    let denom = (n_seed - 1) as f64;
    let mut seeds = Vec::with_capacity(n_seed);
    for j in 0..n_seed {
        if j == 0 {
            seeds.push(f_min);
        } else if j == n_seed - 1 {
            seeds.push(f_max);
        } else {
            let theta = PI * (j as f64) / denom;
            seeds.push(mid - half * theta.cos());
        }
    }
    seeds
}

fn build_initial_seed_freqs(
    f_min: f64,
    f_max: f64,
    n_seed: usize,
    user_seeds: &[f64],
    max_samples: usize,
) -> Vec<f64> {
    let f_span = (f_max - f_min).max(1.0);
    let tol_dup = 1e-9 * f_span;
    let mut chosen = Vec::new();
    let push_unique = |list: &mut Vec<f64>, f: f64| {
        if f.is_finite()
            && f >= f_min - tol_dup
            && f <= f_max + tol_dup
            && !list.iter().any(|&x| (x - f).abs() <= tol_dup)
        {
            list.push(f.clamp(f_min, f_max));
        }
    };

    push_unique(&mut chosen, f_min);
    if max_samples >= 2 {
        push_unique(&mut chosen, f_max);
    }
    for &sf in user_seeds {
        if chosen.len() >= max_samples {
            break;
        }
        push_unique(&mut chosen, sf);
    }
    for cf in chebyshev_lobatto_seeds(f_min, f_max, n_seed) {
        if chosen.len() >= max_samples {
            break;
        }
        push_unique(&mut chosen, cf);
    }
    chosen.sort_by(f64::total_cmp);
    chosen
}

fn build_subset_indices(m: usize) -> Vec<usize> {
    if m <= 1 {
        return vec![0];
    }
    if m == 2 {
        return vec![0];
    }
    if m <= 4 {
        let drop = m / 2;
        return (0..m).filter(|&i| i != drop).collect();
    }
    if m == 7 {
        // Drop interior nodes j = 2, 4 (0.25 and 0.75) so R^(7) vs R^(5) tests both halves.
        return vec![0, 1, 3, 5, 6];
    }
    let sub_len = (m - 2).max(3);
    let mut idxs = Vec::with_capacity(sub_len);
    for k in 0..sub_len {
        let idx = (k * (m - 1)) / (sub_len - 1);
        if idxs.last() != Some(&idx) {
            idxs.push(idx);
        }
    }
    idxs
}

/// Runs deterministic matrix-valued Adaptive AAA / Loewner sampling across `freqs_hz`
/// given an expensive full-order oracle `eval_s(freq_hz) -> Result<Vec<Vec<C64>>, String>`.
///
/// - `freqs_hz` must be non-empty, positive, finite, and ascending.
/// - Seeds at `cfg.n_seed` (`5..=7`) Chebyshev-Lobatto nodes (or exact `freqs_hz` when
///   `freqs_hz.len() <= cfg.n_seed`), greedily refines at the frequency maximizing
///   `||R^(m)(w) - R^(m-1)(w)||_F`, and stops when relative max delta `< cfg.tol` or
///   `cfg.max_samples` is reached.
pub fn adaptive_aaa_sample<F>(
    freqs_hz: &[f64],
    p_ports: usize,
    cfg: &AdaptiveAaaConfig,
    mut eval_s: F,
) -> Result<AdaptiveAaaResult, String>
where
    F: FnMut(f64) -> Result<Vec<Vec<C64>>, String>,
{
    if freqs_hz.is_empty() {
        return Err("adaptive_aaa_sample requires non-empty freqs_hz".into());
    }
    if p_ports == 0 {
        return Err("adaptive_aaa_sample requires p_ports >= 1".into());
    }
    if !cfg.tol.is_finite() || cfg.tol <= 0.0 {
        return Err(format!(
            "adaptive_aaa_sample requires tol > 0 (got {})",
            cfg.tol
        ));
    }
    if cfg.max_samples == 0 {
        return Err("adaptive_aaa_sample requires max_samples >= 1".into());
    }
    for &f in freqs_hz {
        if !(f > 0.0 && f.is_finite()) {
            return Err(format!(
                "adaptive_aaa_sample requires positive finite freqs_hz (got {f})"
            ));
        }
    }
    if freqs_hz.windows(2).any(|w| w[1] < w[0]) {
        return Err("adaptive_aaa_sample requires freqs_hz to be monotonically ascending".into());
    }

    let n_pts = freqs_hz.len();
    let f_min = freqs_hz[0];
    let f_max = freqs_hz[n_pts - 1];
    let f_span = f_max - f_min;
    let n_seed_eff = cfg.n_seed.clamp(5, 7).min(cfg.max_samples).max(1);

    // Degenerate single-frequency or zero-span sweep: evaluate once and replicate.
    if n_pts == 1 || f_span <= 1e-12 * f_min.max(1.0) {
        let s0 = eval_s(f_min)?;
        let _ = flatten_row_major(&s0, p_ports)?;
        return Ok(AdaptiveAaaResult {
            matrices: vec![s0; n_pts],
            per_freq_deltas: vec![0.0; n_pts],
            max_rel_delta: 0.0,
            sample_count: 1,
            sample_freqs_hz: vec![f_min],
            support_count: 0,
            model: None,
        });
    }

    // Short grid (<= n_seed_eff and within max_samples): evaluate exact requested points directly.
    if n_pts <= n_seed_eff && n_pts <= cfg.max_samples {
        let mut matrices = Vec::with_capacity(n_pts);
        let mut sample_freqs_hz = Vec::with_capacity(n_pts);
        for &f in freqs_hz {
            let s = eval_s(f)?;
            let _ = flatten_row_major(&s, p_ports)?;
            matrices.push(s);
            sample_freqs_hz.push(f);
        }
        return Ok(AdaptiveAaaResult {
            matrices,
            per_freq_deltas: vec![0.0; n_pts],
            max_rel_delta: 0.0,
            sample_count: n_pts,
            sample_freqs_hz,
            support_count: 0,
            model: None,
        });
    }

    let omega_min = 2.0 * PI * f_min;
    let omega_max = 2.0 * PI * f_max;
    let omega_scale = (0.5 * (omega_max - omega_min)).max(1e-30);

    // Deterministic sorted map of evaluated samples keyed by f64::to_bits (order-preserving for positive f64).
    let mut sample_map: BTreeMap<u64, (f64, f64, Vec<C64>)> = BTreeMap::new();
    let mut sample_order: Vec<f64> = Vec::new();
    let tol_dup = 1e-9 * f_span.max(1.0);

    let init_seeds = build_initial_seed_freqs(
        f_min,
        f_max,
        n_seed_eff,
        &cfg.seed_freqs_hz,
        cfg.max_samples,
    );
    for f in init_seeds {
        let s_mat = eval_s(f)?;
        let flat = flatten_row_major(&s_mat, p_ports)?;
        sample_map.insert(f.to_bits(), (f, 2.0 * PI * f, flat));
        sample_order.push(f);
    }

    let collect_samples = |map: &BTreeMap<u64, (f64, f64, Vec<C64>)>| -> Vec<(f64, f64, Vec<C64>)> {
        map.values().cloned().collect()
    };
    let build_cands = |samples: &[(f64, f64, Vec<C64>)]| -> (Vec<f64>, Vec<f64>) {
        let mut cands = freqs_hz.to_vec();
        for w in samples.windows(2) {
            if w[1].0 - w[0].0 > 2.0 * tol_dup {
                cands.push(0.5 * (w[0].0 + w[1].0));
            }
        }
        cands.sort_by(f64::total_cmp);
        let dedup_eps = 1e-11 * f_span.max(1.0);
        cands.dedup_by(|a, b| (*a - *b).abs() <= dedup_eps);
        let omegas = cands.iter().map(|&f| 2.0 * PI * f).collect();
        (cands, omegas)
    };

    let mut samples = collect_samples(&sample_map);
    let (mut cand_freqs, mut cand_omegas) = build_cands(&samples);

    let sub_indices = build_subset_indices(samples.len());
    let sub_samples: Vec<(f64, f64, Vec<C64>)> =
        sub_indices.iter().map(|&i| samples[i].clone()).collect();
    let (mut prev_model, _, _) =
        fit_aaa_on_samples(&sub_samples, p_ports, omega_scale, &cand_omegas, cfg.tol)?;
    let (mut cur_model, mut fit_rel_err, mut worst_sample_idx) =
        fit_aaa_on_samples(&samples, p_ports, omega_scale, &cand_omegas, cfg.tol)?;

    let mut final_max_delta_rel;
    loop {
        let s_scale = samples
            .iter()
            .map(|s| fro_norm(&s.2))
            .fold(0.0_f64, f64::max)
            .max(1e-30);
        let s_bound = s_scale.max(1.0);

        let mut max_delta_rel = 0.0_f64;
        let mut best_unsampled: Option<(f64, f64)> = None;
        let mut has_spike = false;

        for (&cf, &cw) in cand_freqs.iter().zip(&cand_omegas) {
            let v_cur = cur_model.eval_at_omega(cw);
            let v_prev = prev_model.eval_at_omega(cw);
            let n_cur = fro_norm(&v_cur);
            if !n_cur.is_finite() || n_cur > 4.0 * s_bound {
                has_spike = true;
            }
            let delta = fro_diff(&v_cur, &v_prev) / s_scale;
            if delta > max_delta_rel {
                max_delta_rel = delta;
            }
            let already_sampled = samples.iter().any(|s| (s.0 - cf).abs() <= tol_dup);
            if !already_sampled
                && best_unsampled
                    .as_ref()
                    .is_none_or(|(_, best_d)| delta > *best_d)
            {
                best_unsampled = Some((cf, delta));
            }
        }

        final_max_delta_rel = max_delta_rel.max(fit_rel_err);
        if fit_rel_err <= cfg.tol && max_delta_rel <= cfg.tol && !has_spike {
            break;
        }
        if samples.len() >= cfg.max_samples {
            break;
        }

        let next_freq = match best_unsampled {
            Some((cf, d)) if d > 0.0 || has_spike => cf,
            Some((cf, _)) => {
                // Degenerate zero-delta fallback when fit_rel_err > tol: bisect widest gap near worst sample.
                let mut best_mid = None;
                let mut best_score = -1.0_f64;
                let f_worst = samples[worst_sample_idx].0;
                for w in samples.windows(2) {
                    let gap = w[1].0 - w[0].0;
                    if gap <= 2.0 * tol_dup {
                        continue;
                    }
                    let mid = 0.5 * (w[0].0 + w[1].0);
                    let touches_worst = (w[0].0 - f_worst).abs() <= 1e-12 * f_span
                        || (w[1].0 - f_worst).abs() <= 1e-12 * f_span;
                    let score = if touches_worst { gap * 10.0 } else { gap };
                    if score > best_score {
                        best_score = score;
                        best_mid = Some(mid);
                    }
                }
                best_mid.unwrap_or(cf)
            }
            None => break,
        };

        let s_next = eval_s(next_freq)?;
        let flat_next = flatten_row_major(&s_next, p_ports)?;
        sample_map.insert(
            next_freq.to_bits(),
            (next_freq, 2.0 * PI * next_freq, flat_next),
        );
        sample_order.push(next_freq);

        samples = collect_samples(&sample_map);
        (cand_freqs, cand_omegas) = build_cands(&samples);
        prev_model = cur_model;
        let (next_model, next_fit_err, next_worst) =
            fit_aaa_on_samples(&samples, p_ports, omega_scale, &cand_omegas, cfg.tol)?;
        cur_model = next_model;
        fit_rel_err = next_fit_err;
        worst_sample_idx = next_worst;
    }

    let s_scale = samples
        .iter()
        .map(|s| fro_norm(&s.2))
        .fold(0.0_f64, f64::max)
        .max(1e-30);
    let exact_snap = 1e-12 * f_span.max(1.0);
    let mut matrices = Vec::with_capacity(n_pts);
    let mut per_freq_deltas = Vec::with_capacity(n_pts);
    for &f in freqs_hz {
        if let Some(hit) = samples.iter().find(|s| (s.0 - f).abs() <= exact_snap) {
            matrices.push(unflatten_row_major(&hit.2, p_ports));
            per_freq_deltas.push(0.0);
        } else {
            let w = 2.0 * PI * f;
            let v_cur = cur_model.eval_at_omega(w);
            let v_prev = prev_model.eval_at_omega(w);
            let delta = fro_diff(&v_cur, &v_prev) / s_scale;
            matrices.push(unflatten_row_major(&v_cur, p_ports));
            per_freq_deltas.push(delta);
        }
    }

    let support_count = cur_model.support_freqs_hz.len();
    let sample_count = sample_order.len();
    Ok(AdaptiveAaaResult {
        matrices,
        per_freq_deltas,
        max_rel_delta: final_max_delta_rel,
        sample_count,
        sample_freqs_hz: sample_order,
        support_count,
        model: Some(cur_model),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn c(re: f64, im: f64) -> C64 {
        C64::new(re, im)
    }

    /// Bounded 1-port passive multi-pole reflection coefficient S11(s) = prod_k (s - z_k)/(s - p_k)
    /// with poles in left-half s-plane and zeros as mirror reflections (all-pass lossless) or shifted (lossy).
    fn eval_1port_multipole(
        freq_hz: f64,
        poles_hz: &[(f64, f64)],
        loss_shift_hz: f64,
    ) -> Vec<Vec<C64>> {
        let mut s_val = c(1.0, 0.0);
        let jw = c(0.0, freq_hz);
        for &(gamma, f0) in poles_hz {
            let p = c(-gamma, f0);
            let z = c(gamma - loss_shift_hz, f0);
            s_val *= (jw - z) / (jw - p);
        }
        vec![vec![s_val]]
    }

    /// Bounded 2-port symmetric reciprocal rational S(omega) with sharp resonator coupling:
    /// S(s) = I - sum_k 2 * gamma_c_k / (s - p_k) * u_k u_k^T (unitary when gamma_tot = gamma_c).
    fn eval_2port_multipole(freq_hz: f64, modes: &[(f64, f64, f64, [f64; 2])]) -> Vec<Vec<C64>> {
        let jw = c(0.0, freq_hz);
        let mut s = vec![
            vec![c(1.0, 0.0), c(0.0, 0.0)],
            vec![c(0.0, 0.0), c(1.0, 0.0)],
        ];
        for &(f0, gamma_c, gamma_i, u) in modes {
            let p = c(-(gamma_c + gamma_i), f0);
            let weight = c(2.0 * gamma_c, 0.0) / (jw - p);
            for r in 0..2 {
                for col in 0..2 {
                    s[r][col] -= weight * u[r] * u[col];
                }
            }
        }
        s
    }

    fn matrix_fro_err(a: &[Vec<C64>], b: &[Vec<C64>]) -> f64 {
        a.iter()
            .zip(b)
            .flat_map(|(ra, rb)| ra.iter().zip(rb).map(|(&x, &y)| (x - y).norm_sqr()))
            .sum::<f64>()
            .sqrt()
    }

    #[test]
    fn exact_rational_recovery_1port_lossless_and_lossy_multipole() {
        let freqs: Vec<f64> = (0..101)
            .map(|k| 4.0e9 + 2.0e9 * (k as f64) / 100.0)
            .collect();

        // 1. Lossless 2-pole all-pass reflection (|S11| == 1.0 everywhere, rapid 720 deg phase swing)
        let poles_2 = [(0.08e9, 4.65e9), (0.06e9, 5.35e9)];
        let cfg = AdaptiveAaaConfig {
            tol: 1e-12,
            max_samples: 14,
            n_seed: 7,
            seed_freqs_hz: Vec::new(),
        };
        let res_lossless = adaptive_aaa_sample(&freqs, 1, &cfg, |f| {
            Ok(eval_1port_multipole(f, &poles_2, 0.0))
        })
        .unwrap();
        let max_err_lossless = freqs
            .iter()
            .zip(&res_lossless.matrices)
            .map(|(&f, got)| matrix_fro_err(got, &eval_1port_multipole(f, &poles_2, 0.0)))
            .fold(0.0_f64, f64::max);
        assert!(
            max_err_lossless < 1e-10,
            "1-port lossless 2-pole AAA error {max_err_lossless:.3e} >= 1e-10 (samples={})",
            res_lossless.sample_count
        );
        assert!(res_lossless.sample_count <= 14);

        // 2. Lossy 3-pole coupled resonator reflection (|S11| < 1 with deep absorption dips)
        let poles_3 = [(0.05e9, 4.35e9), (0.07e9, 4.95e9), (0.06e9, 5.55e9)];
        let res_lossy = adaptive_aaa_sample(&freqs, 1, &cfg, |f| {
            Ok(eval_1port_multipole(f, &poles_3, 0.025e9))
        })
        .unwrap();
        let max_err_lossy = freqs
            .iter()
            .zip(&res_lossy.matrices)
            .map(|(&f, got)| matrix_fro_err(got, &eval_1port_multipole(f, &poles_3, 0.025e9)))
            .fold(0.0_f64, f64::max);
        assert!(
            max_err_lossy < 1e-10,
            "1-port lossy 3-pole AAA error {max_err_lossy:.3e} >= 1e-10 (samples={})",
            res_lossy.sample_count
        );
    }

    #[test]
    fn exact_rational_recovery_2port_multipole_and_0ulp_determinism() {
        let freqs: Vec<f64> = (0..101)
            .map(|k| 5.0e9 + 1.5e9 * (k as f64) / 100.0)
            .collect();
        let s2 = std::f64::consts::FRAC_1_SQRT_2;
        let modes = [
            (5.32e9, 0.025e9, 0.008e9, [s2, s2]),
            (5.78e9, 0.030e9, 0.010e9, [s2, -s2]),
            (6.18e9, 0.022e9, 0.005e9, [0.6, 0.8]),
        ];
        let cfg = AdaptiveAaaConfig {
            tol: 1e-12,
            max_samples: 14,
            n_seed: 7,
            seed_freqs_hz: Vec::new(),
        };

        let run_once = || {
            adaptive_aaa_sample(&freqs, 2, &cfg, |f| Ok(eval_2port_multipole(f, &modes))).unwrap()
        };
        let r1 = run_once();
        let r2 = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap()
            .install(run_once);

        let max_err = freqs
            .iter()
            .zip(&r1.matrices)
            .map(|(&f, got)| matrix_fro_err(got, &eval_2port_multipole(f, &modes)))
            .fold(0.0_f64, f64::max);
        assert!(
            max_err < 1e-10,
            "2-port 3-pole AAA error {max_err:.3e} >= 1e-10 (samples={})",
            r1.sample_count
        );
        assert!(
            r1.sample_count <= 14,
            "expected <= 14 samples, got {}",
            r1.sample_count
        );

        // 0-ULP determinism across runs and thread pools
        assert_eq!(r1.sample_freqs_hz.len(), r2.sample_freqs_hz.len());
        for (a, b) in r1.sample_freqs_hz.iter().zip(&r2.sample_freqs_hz) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
        for (m1, m2) in r1.matrices.iter().zip(&r2.matrices) {
            for (r_a, r_b) in m1.iter().zip(m2) {
                for (ca, cb) in r_a.iter().zip(r_b) {
                    assert_eq!(ca.re.to_bits(), cb.re.to_bits());
                    assert_eq!(ca.im.to_bits(), cb.im.to_bits());
                }
            }
        }
    }

    #[test]
    fn short_grid_evaluates_exact_points_without_interpolation() {
        let freqs = vec![1.0e9, 2.0e9, 3.0e9, 4.0e9, 5.0e9];
        let poles = [(0.2e9, 2.7e9)];
        let cfg = AdaptiveAaaConfig::default();
        let res = adaptive_aaa_sample(&freqs, 1, &cfg, |f| {
            Ok(eval_1port_multipole(f, &poles, 0.05e9))
        })
        .unwrap();
        assert_eq!(res.sample_count, 5);
        assert_eq!(res.support_count, 0);
        assert!(res.model.is_none());
        assert_eq!(res.sample_freqs_hz, freqs);
        for (&f, got) in freqs.iter().zip(&res.matrices) {
            assert_eq!(got, &eval_1port_multipole(f, &poles, 0.05e9));
        }
    }
}
