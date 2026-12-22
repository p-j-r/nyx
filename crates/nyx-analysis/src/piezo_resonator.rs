// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Piezoelectric resonator extraction & Larson (2000) 6-parameter modified Butterworth–Van Dyke (mBVD)
//! fitting (`PiezoResonatorAnalysis`, `id = "piezo_resonator"`).
//!
//! Operates on multi-port [`DrivenPortData`] produced by `nyx-sms` `Study::Driven`:
//! - Reduces multi-port admittance matrices via [`crate::network::schur_reduced_admittance`] supporting
//!   `0.0` (short), positive `f64` (Ohm), and `"open"` terminations.
//! - Extracts series/parallel resonance frequencies `f_s_hz`, `f_p_hz`, effective coupling `k_eff2`,
//!   IEEE Std 176 thickness-mode coupling `k_t2_ieee`, unreduced static capacitance `c_0_raw_f`,
//!   and unwrapped phase-slope quality factors `q_s`, `q_p` (`None` / `null` when lossless or under-resolved).
//! - Fits the 6-parameter Larson mBVD circuit `(C_0, R_0, R_s, C_m, L_m, R_m)` via bounded
//!   Levenberg–Marquardt in bounded reflection space `Gamma = (1 - Z_ref Y) / (1 + Z_ref Y)`.
#![allow(clippy::needless_range_loop)]

use crate::network::schur_reduced_admittance;
use crate::Analysis;
use femcore::fem_mixed::{
    lagrange_nloc, lagrange_shape, quad_rule_mixed, quad_rules_mixed_table, IsoparametricCell, LagrangeSpace,
    MixedLagrangeDofMap,
};
use femcore::linalg::dense::Dense;
use femcore::linalg::scalar::C64;
use femcore::mesh::cells::CellType;
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::optical::fine_rule;
use nyx_physics::{DrivenPortData, Error, FieldFrame, Mesh, Solution, SolveResult};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

/// Extracted resonant mode summary (primary or secondary spurious mode inside the window).
#[derive(Clone, Debug)]
pub struct PiezoModeMetrics {
    pub f_s_hz: f64,
    pub f_p_hz: f64,
    pub k_eff2: f64,
    pub k_t2_ieee: f64,
    pub q_s: Option<f64>,
    pub q_p: Option<f64>,
}

/// Fitted 6-parameter Larson (2000) modified Butterworth–Van Dyke equivalent circuit and resonator FoMs.
#[derive(Clone, Debug)]
pub struct PiezoResonatorReport {
    pub port: String,
    pub z_ref_ohm: f64,
    pub f_s_hz: f64,
    pub f_p_hz: f64,
    pub k_eff2: f64,
    pub k_t2_ieee: f64,
    pub c_0_raw_f: f64,
    pub c0_f: f64,
    pub r0_ohm: f64,
    pub r_s_ohm: f64,
    pub cm_f: f64,
    pub lm_h: f64,
    pub rm_ohm: f64,
    pub q_s: Option<f64>,
    pub q_p: Option<f64>,
    pub q_m: Option<f64>,
    pub fom: Option<f64>,
    pub fit_residual: f64,
    pub f_s_zero_hz: Option<f64>,
    pub f_p_zero_hz: Option<f64>,
    pub f_s_fit_hz: Option<f64>,
    pub f_p_fit_hz: Option<f64>,
    pub additional_modes: Vec<PiezoModeMetrics>,
    pub warnings: Vec<String>,
}

impl PiezoResonatorReport {
    pub fn to_json(&self) -> Value {
        let extra: Vec<Value> = self
            .additional_modes
            .iter()
            .map(|m| {
                json!({
                    "f_s_hz": m.f_s_hz,
                    "f_p_hz": m.f_p_hz,
                    "k_eff2": m.k_eff2,
                    "k_t2_ieee": m.k_t2_ieee,
                    "q_s": m.q_s,
                    "q_p": m.q_p,
                })
            })
            .collect();
        json!({
            "port": self.port,
            "z_ref_ohm": self.z_ref_ohm,
            "f_s_hz": self.f_s_hz,
            "f_p_hz": self.f_p_hz,
            "k_eff2": self.k_eff2,
            "k_t2_ieee": self.k_t2_ieee,
            "c_0_raw_f": self.c_0_raw_f,
            "c0_f": self.c0_f,
            "r0_ohm": self.r0_ohm,
            "r_s_ohm": self.r_s_ohm,
            "cm_f": self.cm_f,
            "lm_h": self.lm_h,
            "rm_ohm": self.rm_ohm,
            "q_s": self.q_s,
            "q_p": self.q_p,
            "q_m": self.q_m,
            "fom": self.fom,
            "fit_residual": self.fit_residual,
            "f_s_zero_hz": self.f_s_zero_hz,
            "f_p_zero_hz": self.f_p_zero_hz,
            "f_s_fit_hz": self.f_s_fit_hz,
            "f_p_fit_hz": self.f_p_fit_hz,
            "additional_modes": extra,
            "warnings": self.warnings,
        })
    }
}

fn is_eigen_study(result: &SolveResult) -> bool {
    matches!(result.study.as_str(), "eigenfrequency" | "axisymmetric_eigenfrequency" | "eigen" | "modes")
}

fn has_piezo_energy_share(result: &SolveResult) -> bool {
    result.mode_scalars.iter().any(|ms| ms.base == "electrical energy share")
        || result
            .scalars
            .iter()
            .any(|(k, _)| k == "electrical energy share" || k.starts_with("electrical energy share "))
}

/// True when `result` is a `nyx-sms` driven solve carrying `DrivenPortData`, or a coupled
/// piezoelectric `nyx-sms` eigenfrequency/`modes` solve carrying `electrical energy share`.
pub fn piezo_resonator_applies(result: &SolveResult) -> bool {
    if result.physics != "sms" {
        return false;
    }
    if DrivenPortData::of(result).is_some() {
        return true;
    }
    is_eigen_study(result) && !result.solutions.is_empty() && has_piezo_energy_share(result)
}

/// True when `result` is a `nyx-sms` eigenfrequency or waveguide `modes` solve suitable for SAW / Bloch analysis.
pub fn saw_applies(result: &SolveResult) -> bool {
    result.physics == "sms" && is_eigen_study(result) && !result.solutions.is_empty()
}

/// Evaluates the Larson (2000) 6-parameter mBVD admittance `Y(omega)` for `(C0, R0, Rs, Cm, Lm, Rm)`.
#[inline]
pub fn mbvd_admittance(omega: f64, c0: f64, r0: f64, r_s: f64, cm: f64, lm: f64, rm: f64) -> C64 {
    let iwc0 = C64::new(0.0, omega * c0);
    let y0 = iwc0 / (C64::ONE + iwc0 * r0);
    let zm = C64::new(rm, omega * lm - 1.0 / (omega * cm));
    let y_core = y0 + C64::ONE / zm;
    if r_s <= 0.0 {
        y_core
    } else {
        C64::ONE / (C64::new(r_s, 0.0) + C64::ONE / y_core)
    }
}

fn pairs_to_dense(raw: &[Vec<[f64; 2]>]) -> Dense<C64> {
    let n = raw.len();
    Dense::from_fn(n, n, |i, j| C64::new(raw[i][j][0], raw[i][j][1]))
}

fn parse_terminations(ports: &[String], active_idx: usize, params: &Value) -> Result<(Vec<usize>, Vec<f64>), Error> {
    let mut term_map: BTreeMap<String, f64> = BTreeMap::new();
    if let Some(obj) = params.get("terminations").filter(|v| !v.is_null()) {
        let map = obj.as_object().ok_or_else(|| {
            Error::invalid("parameter 'terminations' must be an object mapping port names to Ohm values or \"open\"")
        })?;
        for (name, val) in map {
            if !ports.iter().any(|p| p == name) {
                return Err(Error::invalid(format!("termination port '{name}' not found in {ports:?}")));
            }
            let z = if let Some(s) = val.as_str() {
                if s.eq_ignore_ascii_case("open") {
                    f64::INFINITY
                } else {
                    return Err(Error::invalid(format!(
                        "termination for port '{name}' must be a non-negative number or \"open\", got '{s}'"
                    )));
                }
            } else if let Some(v) = val.as_f64() {
                if !v.is_finite() || v < 0.0 {
                    return Err(Error::invalid(format!(
                        "termination for port '{name}' must be non-negative and finite, got {v}"
                    )));
                }
                v
            } else {
                return Err(Error::invalid(format!(
                    "termination for port '{name}' must be a non-negative number or \"open\""
                )));
            };
            term_map.insert(name.clone(), z);
        }
    }
    let mut term_idx = Vec::new();
    let mut z_loads = Vec::new();
    for (idx, p) in ports.iter().enumerate() {
        if idx != active_idx {
            term_idx.push(idx);
            z_loads.push(term_map.get(p).copied().unwrap_or(0.0));
        }
    }
    Ok((term_idx, z_loads))
}

fn phase_slope_q(freqs: &[f64], vals: &[C64], f_center: f64, peak_height_check: bool) -> Option<f64> {
    if freqs.len() < 3 {
        return None;
    }
    let idx = freqs
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| (*a - f_center).abs().total_cmp(&(*b - f_center).abs()))
        .map(|(i, _)| i)?;
    let (i0, i1) = if idx == 0 {
        (0, 1)
    } else if idx + 1 >= freqs.len() {
        (freqs.len() - 2, freqs.len() - 1)
    } else {
        (idx - 1, idx + 1)
    };
    let mut phases: Vec<f64> = vals[i0..=i1].iter().map(|z| z.im.atan2(z.re)).collect();
    for k in 1..phases.len() {
        let mut d = phases[k] - phases[k - 1];
        while d > PI {
            d -= 2.0 * PI;
        }
        while d < -PI {
            d += 2.0 * PI;
        }
        phases[k] = phases[k - 1] + d;
    }
    let dphi = (phases[phases.len() - 1] - phases[0]).abs();
    let df = freqs[i1] - freqs[i0];
    if df <= 0.0 || dphi <= 1e-9 || dphi > 2.8 {
        // Zero slope (lossless flat zero/pi) or severely under-resolved (>~0.9*pi phase jump over one stencil)
        return None;
    }
    if peak_height_check {
        let re_vals: Vec<f64> = vals[i0..=i1].iter().map(|v| v.re).collect();
        let max_re = re_vals.iter().copied().fold(0.0_f64, f64::max);
        let max_im = vals[i0..=i1].iter().map(|v| v.im.abs()).fold(0.0_f64, f64::max);
        if max_re <= 1e-12 * max_im.max(1e-30) {
            return None;
        }
    }
    let slope = dphi / df;
    let q = 0.5 * f_center * slope;
    if q.is_finite() && q > 0.5 && q < 1e9 {
        Some(q)
    } else {
        None
    }
}

fn find_upward_zero_crossings(freqs: &[f64], x: &[f64], mag: &[f64]) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    for k in 0..freqs.len().saturating_sub(1) {
        if x[k] <= 0.0 && x[k + 1] > 0.0 && (x[k + 1] - x[k]) > 0.0 {
            let t = (-x[k]) / (x[k + 1] - x[k]);
            let f_z = freqs[k] + t * (freqs[k + 1] - freqs[k]);
            let m = mag[k].max(mag[k + 1]);
            out.push((f_z, m));
        }
    }
    out
}

fn compute_kt2_ieee(f_s: f64, f_p: f64) -> f64 {
    if f_s <= 0.0 || f_p <= f_s {
        return 0.0;
    }
    let x = 0.5 * PI * (f_s / f_p);
    let gap = 0.5 * PI * (f_p - f_s) / f_p;
    (x * gap.tan()).max(0.0)
}

fn estimate_c0(freqs: &[f64], y: &[C64], f_s: f64, f_p: f64) -> f64 {
    let mut ests = Vec::new();
    for (&f, &yk) in freqs.iter().zip(y) {
        if f < 0.92 * f_s || f > 1.08 * f_p {
            let c_est = yk.im / (2.0 * PI * f);
            if c_est.is_finite() && c_est > 0.0 {
                ests.push(c_est);
            }
        }
    }
    if ests.is_empty() {
        for (&f, &yk) in freqs.iter().zip(y) {
            let c_est = yk.im / (2.0 * PI * f);
            if c_est.is_finite() && c_est > 0.0 {
                ests.push(c_est);
            }
        }
    }
    if ests.is_empty() {
        return 1.0e-12;
    }
    ests.sort_by(|a, b| a.total_cmp(b));
    ests[ests.len() / 2]
}

fn gamma_of(y: C64, z_ref: f64) -> C64 {
    let zy = y * z_ref;
    (C64::ONE - zy) / (C64::ONE + zy)
}

fn solve_small_real(a: &[Vec<f64>], b: &[f64]) -> Option<Vec<f64>> {
    let n = b.len();
    let mut m = a.to_vec();
    let mut x = b.to_vec();
    for k in 0..n {
        let mut piv = k;
        let mut best = m[k][k].abs();
        for r in (k + 1)..n {
            if m[r][k].abs() > best {
                best = m[r][k].abs();
                piv = r;
            }
        }
        if !best.is_finite() || best <= 1e-30 {
            return None;
        }
        if piv != k {
            m.swap(k, piv);
            x.swap(k, piv);
        }
        let d = m[k][k];
        for r in (k + 1)..n {
            let f = m[r][k] / d;
            if f != 0.0 {
                for c in k..n {
                    m[r][c] -= f * m[k][c];
                }
                x[r] -= f * x[k];
            }
        }
    }
    for k in (0..n).rev() {
        let mut s = x[k];
        for c in (k + 1)..n {
            s -= m[k][c] * x[c];
        }
        x[k] = s / m[k][k];
    }
    Some(x)
}

fn fit_mbvd_gamma_lm(
    freqs: &[f64],
    y_data: &[C64],
    z_ref: f64,
    f_s0: f64,
    f_p0: f64,
    c0_init: f64,
    fix_r_s: Option<f64>,
) -> ([f64; 6], f64) {
    let mut k2_eff = ((f_p0 / f_s0).powi(2) - 1.0).max(1e-4);
    if !k2_eff.is_finite() {
        k2_eff = 0.05;
    }
    let cm0 = (c0_init * k2_eff).max(1e-24);
    let lm0 = 1.0 / ((2.0 * PI * f_s0).powi(2) * cm0);
    let z_min_re = y_data.iter().map(|y| (C64::ONE / *y).re.max(0.0)).fold(f64::INFINITY, f64::min);
    let rs0 = fix_r_s.unwrap_or_else(|| if z_min_re.is_finite() { z_min_re.max(0.0) } else { 0.0 });
    let near_fs = freqs
        .iter()
        .zip(y_data)
        .min_by(|(fa, _), (fb, _)| (*fa - f_s0).abs().total_cmp(&(*fb - f_s0).abs()))
        .map(|(_, y)| ((C64::ONE / *y).re - rs0).max(0.0))
        .unwrap_or(1.0);
    let rm0 = near_fs.max(1e-6);
    let tan_off = freqs
        .iter()
        .zip(y_data)
        .filter(|(&f, _)| f < 0.9 * f_s0 || f > 1.1 * f_p0)
        .map(|(_, y)| (y.re / y.im.abs().max(1e-30)).max(0.0))
        .fold(0.0_f64, f64::max);
    let r0_0 = (tan_off / (2.0 * PI * f_s0 * c0_init)).max(1e-7);

    // Parameter vector: [ln(c0), ln(cm), ln(lm), sqrt(rm), sqrt(r0), (optional sqrt(rs))]
    let mut p = vec![c0_init.ln(), cm0.ln(), lm0.ln(), rm0.sqrt(), r0_0.sqrt()];
    if fix_r_s.is_none() {
        p.push(rs0.sqrt());
    }
    let z_fit = if c0_init.is_finite() && c0_init > 0.0 && f_s0.is_finite() && f_s0 > 0.0 {
        (1.0 / (2.0 * PI * f_s0 * c0_init)).clamp(1.0, 1.0e12)
    } else {
        z_ref
    };
    let r_max = (1.0e6 * z_fit).max(1.0e12);
    let unpack = |u: &[f64]| -> (f64, f64, f64, f64, f64, f64) {
        let c0 = u[0].exp().clamp(1e-22, 1e-3);
        let cm = u[1].exp().clamp(1e-24, 1e-3);
        let lm = u[2].exp().clamp(1e-16, 1e2);
        let rm = (u[3] * u[3]).min(r_max);
        let r0 = (u[4] * u[4]).min(r_max);
        let rs = fix_r_s.unwrap_or_else(|| (u[5] * u[5]).min(r_max));
        (c0, r0, rs, cm, lm, rm)
    };

    let n_pts = freqs.len();
    let gamma_target: Vec<C64> = y_data.iter().map(|&y| gamma_of(y, z_fit)).collect();
    let residuals = |u: &[f64]| -> Vec<f64> {
        let (c0, r0, rs, cm, lm, rm) = unpack(u);
        let mut r = Vec::with_capacity(2 * n_pts);
        for (&f, &gt) in freqs.iter().zip(&gamma_target) {
            let gm = gamma_of(mbvd_admittance(2.0 * PI * f, c0, r0, rs, cm, lm, rm), z_fit);
            r.push(gm.re - gt.re);
            r.push(gm.im - gt.im);
        }
        r
    };
    let cost = |r: &[f64]| -> f64 { r.iter().map(|&v| v * v).sum() };

    let mut r_cur = residuals(&p);
    let mut err_cur = cost(&r_cur);
    let mut lambda = 1e-3_f64;
    let m_dim = p.len();
    let mut jac = vec![vec![0.0; m_dim]; 2 * n_pts];

    for _ in 0..80 {
        for j in 0..m_dim {
            let step = if j < 3 { 1e-5 } else { 1e-6 * p[j].abs().max(1.0) };
            let mut p_hi = p.clone();
            p_hi[j] += step;
            let r_hi = residuals(&p_hi);
            for i in 0..(2 * n_pts) {
                jac[i][j] = (r_hi[i] - r_cur[i]) / step;
            }
        }
        let mut jtj = vec![vec![0.0; m_dim]; m_dim];
        let mut jtr = vec![0.0; m_dim];
        for i in 0..(2 * n_pts) {
            for a in 0..m_dim {
                jtr[a] -= jac[i][a] * r_cur[i];
                for b in a..m_dim {
                    jtj[a][b] += jac[i][a] * jac[i][b];
                }
            }
        }
        for a in 0..m_dim {
            for b in 0..a {
                jtj[a][b] = jtj[b][a];
            }
            jtj[a][a] += lambda * jtj[a][a].max(1e-12);
        }
        let Some(dp) = solve_small_real(&jtj, &jtr) else {
            lambda *= 10.0;
            continue;
        };
        let step_norm: f64 = dp.iter().map(|&v| v * v).sum::<f64>().sqrt();
        if step_norm < 1e-11 {
            break;
        }
        let r_sqrt_max = r_max.sqrt();
        let p_try: Vec<f64> = p
            .iter()
            .zip(&dp)
            .enumerate()
            .map(|(j, (&v, &d))| {
                let nv = v + d;
                if j < 3 {
                    nv.clamp(-55.0, 5.0)
                } else {
                    nv.clamp(-r_sqrt_max, r_sqrt_max)
                }
            })
            .collect();
        let r_try = residuals(&p_try);
        let err_try = cost(&r_try);
        if err_try < err_cur {
            let rel_imp = (err_cur - err_try) / err_cur.max(1e-30);
            p = p_try;
            r_cur = r_try;
            err_cur = err_try;
            lambda = (lambda * 0.3).max(1e-12);
            if rel_imp < 1e-11 && err_cur < 1e-22 {
                break;
            }
        } else {
            lambda = (lambda * 5.0).min(1e12);
        }
    }

    let (c0, r0, rs, cm, lm, rm) = unpack(&p);
    let err_ref: f64 = freqs
        .iter()
        .zip(y_data)
        .map(|(&f, &yt)| {
            let gt = gamma_of(yt, z_ref);
            let gm = gamma_of(mbvd_admittance(2.0 * PI * f, c0, r0, rs, cm, lm, rm), z_ref);
            (gm - gt).norm_sqr()
        })
        .sum();
    let rms = (err_ref / (n_pts as f64)).sqrt();
    ([c0, r0, rs, cm, lm, rm], rms)
}

fn lookup_mode_scalar(result: &SolveResult, mode_idx: usize, base: &str) -> Option<f64> {
    if let Some(ms) = result.mode_scalars.iter().find(|m| m.mode_index == Some(mode_idx) && m.base == base) {
        if let Some(v) = result.scalar(&ms.name) {
            return Some(v);
        }
    }
    if let Some(v) = result.scalar(&format!("{base} {}", mode_idx + 1)) {
        return Some(v);
    }
    if mode_idx == 0 {
        return result.scalar(base);
    }
    None
}

fn mode_freq_hz(result: &SolveResult, mode_idx: usize) -> Option<f64> {
    result
        .solutions
        .get(mode_idx)
        .and_then(|s| s.value.or_else(|| s.eigenvalue.map(|e| e[0])))
        .or_else(|| lookup_mode_scalar(result, mode_idx, "f re"))
        .filter(|f| f.is_finite() && *f > 0.0)
}

fn mode_quality_factor(result: &SolveResult, mode_idx: usize, f_hz: f64) -> Option<f64> {
    if let Some(q) = lookup_mode_scalar(result, mode_idx, "Q")
        .or_else(|| result.scalar(&format!("Q{}", mode_idx + 1)))
        .filter(|q| q.is_finite() && *q > 0.0 && *q < 1.0e9)
    {
        return Some(q);
    }
    let eig = result.solutions.get(mode_idx).and_then(|s| s.eigenvalue)?;
    if eig[1].is_finite() && eig[1].abs() > 1.0e-12 * f_hz {
        let q = 0.5 * f_hz / eig[1].abs();
        (q.is_finite() && q < 1.0e9).then_some(q)
    } else {
        None
    }
}

fn piezo_resonator_from_eigen(result: &SolveResult, params: &Value) -> Result<PiezoResonatorReport, Error> {
    let n_sols = result.solutions.len();
    let mode_idx = match params.get("mode").or_else(|| params.get("mode_index")).or_else(|| params.get("solution")) {
        None | Some(Value::Null) => 0usize,
        Some(v) => {
            v.as_u64().ok_or_else(|| Error::invalid("parameter 'mode' must be a non-negative integer"))? as usize
        }
    };
    if n_sols > 0 && mode_idx >= n_sols {
        return Err(Error::invalid(format!("mode index {mode_idx} out of range (n_solutions={n_sols})")));
    }

    let parse_pos = |key: &str| -> Result<Option<f64>, Error> {
        match params.get(key) {
            None | Some(Value::Null) => Ok(None),
            Some(v) => {
                let val = v
                    .as_f64()
                    .filter(|x| x.is_finite() && *x > 0.0)
                    .ok_or_else(|| Error::invalid(format!("parameter '{key}' must be positive and finite")))?;
                Ok(Some(val))
            }
        }
    };

    let f_s_override = parse_pos("f_s_hz")?;
    let f_p_override = parse_pos("f_p_hz")?;
    let anti_mode_idx = match params.get("antiresonant_mode") {
        None | Some(Value::Null) => None,
        Some(v) => {
            let idx =
                v.as_u64().ok_or_else(|| Error::invalid("parameter 'antiresonant_mode' must be an integer"))? as usize;
            if idx >= n_sols {
                return Err(Error::invalid(format!("antiresonant_mode {idx} out of range (n_solutions={n_sols})")));
            }
            Some(idx)
        }
    };

    let f_mode = f_s_override.or_else(|| mode_freq_hz(result, mode_idx)).ok_or_else(|| {
        Error::invalid("eigenfrequency result has no positive mode frequency and no 'f_s_hz' in params")
    })?;

    let elec_share_opt = match params.get("electrical_energy_share") {
        None | Some(Value::Null) => lookup_mode_scalar(result, mode_idx, "electrical energy share"),
        Some(v) => {
            let x = v
                .as_f64()
                .filter(|x| x.is_finite() && *x >= 0.0 && *x < 1.0)
                .ok_or_else(|| Error::invalid("parameter 'electrical_energy_share' must lie in [0, 1)"))?;
            Some(x)
        }
    };

    let open_circuit = params.get("open_circuit").and_then(Value::as_bool).unwrap_or(false);

    let f_p_from_mode = anti_mode_idx.and_then(|idx| mode_freq_hz(result, idx));
    let (f_s_hz, f_p_hz, k_eff2) = if let Some(f_p) = f_p_override.or(f_p_from_mode) {
        if f_p <= f_mode {
            return Err(Error::invalid(format!(
                "antiresonance f_p_hz ({f_p:.6e}) must exceed series resonance f_s_hz ({f_mode:.6e})"
            )));
        }
        let ke2 = (f_p * f_p - f_mode * f_mode) / (f_p * f_p);
        (f_mode, f_p, ke2)
    } else if let Some(elec_share) = elec_share_opt {
        if !(elec_share.is_finite() && (0.0..1.0).contains(&elec_share)) {
            return Err(Error::invalid(format!("invalid electrical energy share {elec_share}")));
        }
        let ke2 = elec_share;
        if open_circuit {
            (f_mode * (1.0 - ke2).sqrt(), f_mode, ke2)
        } else {
            (f_mode, f_mode / (1.0 - ke2).max(1.0e-12).sqrt(), ke2)
        }
    } else {
        return Err(Error::invalid(
            "eigenfrequency piezo_resonator requires 'electrical energy share' scalar or 'f_p_hz' / 'antiresonant_mode' in params",
        ));
    };

    let k_t2_ieee = compute_kt2_ieee(f_s_hz, f_p_hz);
    let q_m = mode_quality_factor(result, mode_idx, f_mode);
    let fom = q_m.map(|q| k_eff2 * q);

    let c0_f = parse_pos("c0_f")?
        .or_else(|| result.scalar("C_0 (F)"))
        .or_else(|| result.scalar("capacitance (F)"))
        .filter(|c| c.is_finite() && *c > 0.0)
        .unwrap_or(0.0);
    let (cm_f, lm_h, rm_ohm) = if c0_f > 0.0 && k_eff2 > 0.0 {
        let cm = c0_f * k_eff2 / (1.0 - k_eff2).max(1.0e-12);
        let lm = 1.0 / ((2.0 * PI * f_s_hz).powi(2) * cm);
        let rm = q_m.map_or(0.0, |q| (2.0 * PI * f_s_hz * lm) / q);
        (cm, lm, rm)
    } else {
        (0.0, 0.0, 0.0)
    };

    let mut additional_modes = Vec::new();
    for j in 0..n_sols {
        if j == mode_idx {
            continue;
        }
        let Some(fj) = mode_freq_hz(result, j) else { continue };
        let Some(es) = lookup_mode_scalar(result, j, "electrical energy share") else { continue };
        if !(es.is_finite() && (0.0..1.0).contains(&es)) {
            continue;
        }
        let (fsj, fpj) =
            if open_circuit { (fj * (1.0 - es).sqrt(), fj) } else { (fj, fj / (1.0 - es).max(1.0e-12).sqrt()) };
        let qj = mode_quality_factor(result, j, fj);
        additional_modes.push(PiezoModeMetrics {
            f_s_hz: fsj,
            f_p_hz: fpj,
            k_eff2: es,
            k_t2_ieee: compute_kt2_ieee(fsj, fpj),
            q_s: qj,
            q_p: qj,
        });
    }

    let z_ref_ohm = match ["z_ref_ohm", "z0_ohm", "Z_0", "Z0_ohm"]
        .iter()
        .find_map(|k| params.get(*k).filter(|v| !v.is_null()).map(|v| (*k, v)))
    {
        Some((key, v)) => {
            let z = v.as_f64().ok_or_else(|| Error::invalid(format!("parameter '{key}' must be a number")))?;
            if !z.is_finite() || z <= 0.0 {
                return Err(Error::invalid(format!("parameter '{key}' must be positive, got {z}")));
            }
            z
        }
        None => 50.0,
    };

    Ok(PiezoResonatorReport {
        port: params.get("port").and_then(Value::as_str).unwrap_or("eigenfrequency").to_string(),
        z_ref_ohm,
        f_s_hz,
        f_p_hz,
        k_eff2,
        k_t2_ieee,
        c_0_raw_f: c0_f,
        c0_f,
        r0_ohm: 0.0,
        r_s_ohm: 0.0,
        cm_f,
        lm_h,
        rm_ohm,
        q_s: q_m,
        q_p: q_m,
        q_m,
        fom,
        fit_residual: 0.0,
        f_s_zero_hz: None,
        f_p_zero_hz: None,
        f_s_fit_hz: None,
        f_p_fit_hz: None,
        additional_modes,
        warnings: Vec::new(),
    })
}

/// Runs piezoelectric resonator extraction & mBVD fitting with optional JSON parameters.
pub fn piezo_resonator_with_params(result: &SolveResult, params: &Value) -> Result<PiezoResonatorReport, Error> {
    if result.physics == "sms" && DrivenPortData::of(result).is_none() && is_eigen_study(result) {
        return piezo_resonator_from_eigen(result, params);
    }
    if !piezo_resonator_applies(result) {
        return Err(Error::invalid(
            "piezo_resonator requires a nyx-sms driven solve (DrivenPortData) or eigenfrequency solve",
        ));
    }
    let drv = DrivenPortData::of(result).ok_or_else(|| Error::invalid("missing DrivenPortData"))?;
    if drv.ports.is_empty() || drv.freqs_hz.len() < 5 {
        return Err(Error::invalid("piezo_resonator requires at least 1 port and 5 frequency points"));
    }

    let port_name = match params.get("port").filter(|v| !v.is_null()) {
        Some(v) => v.as_str().ok_or_else(|| Error::invalid("parameter 'port' must be a string"))?.to_string(),
        None => drv.ports[0].clone(),
    };
    let active_idx = drv
        .ports
        .iter()
        .position(|p| p == &port_name)
        .ok_or_else(|| Error::invalid(format!("port '{port_name}' not found in {:?}", drv.ports)))?;

    let (term_idx, z_loads) = parse_terminations(&drv.ports, active_idx, params)?;

    let f_window = match params.get("f_window_hz").filter(|v| !v.is_null()) {
        Some(v) => {
            let arr = v
                .as_array()
                .filter(|a| a.len() == 2)
                .ok_or_else(|| Error::invalid("parameter 'f_window_hz' must be [f_lo_hz, f_hi_hz]"))?;
            let lo = arr[0].as_f64().ok_or_else(|| Error::invalid("f_window_hz[0] must be numeric"))?;
            let hi = arr[1].as_f64().ok_or_else(|| Error::invalid("f_window_hz[1] must be numeric"))?;
            if !lo.is_finite() || !hi.is_finite() || lo >= hi {
                return Err(Error::invalid(format!("invalid f_window_hz [{lo}, {hi}]")));
            }
            Some([lo, hi])
        }
        None => None,
    };

    let fix_r_s = match params.get("fix_r_s_ohm").filter(|v| !v.is_null()) {
        Some(v) => {
            let r = v.as_f64().ok_or_else(|| Error::invalid("parameter 'fix_r_s_ohm' must be a number"))?;
            if !r.is_finite() || r < 0.0 {
                return Err(Error::invalid(format!("parameter 'fix_r_s_ohm' must be non-negative, got {r}")));
            }
            Some(r)
        }
        None => None,
    };

    let default_z0 = drv
        .z0_ohm
        .first()
        .and_then(|row| row.get(active_idx))
        .map(|pair| pair[0])
        .filter(|z| z.is_finite() && *z > 0.0)
        .unwrap_or(50.0);
    let z_ref_ohm = match ["z_ref_ohm", "z0_ohm", "Z_0", "Z0_ohm"]
        .iter()
        .find_map(|k| params.get(*k).filter(|v| !v.is_null()).map(|v| (*k, v)))
    {
        Some((key, v)) => {
            let z = v.as_f64().ok_or_else(|| Error::invalid(format!("parameter '{key}' must be a number")))?;
            if !z.is_finite() || z <= 0.0 {
                return Err(Error::invalid(format!("parameter '{key}' must be positive, got {z}")));
            }
            z
        }
        None => default_z0,
    };

    let mut pts: Vec<(f64, C64)> = Vec::new();
    for (k, &f) in drv.freqs_hz.iter().enumerate() {
        if let Some([lo, hi]) = f_window {
            if f < lo || f > hi {
                continue;
            }
        }
        let y_mat = pairs_to_dense(&drv.y_matrix[k]);
        let z_mat = if k < drv.z_matrix.len() {
            pairs_to_dense(&drv.z_matrix[k])
        } else {
            Dense::zeros(drv.ports.len(), drv.ports.len())
        };
        let y_red = schur_reduced_admittance(&y_mat, &z_mat, true, &[active_idx], &term_idx, &z_loads)?;
        pts.push((f, y_red[(0, 0)]));
    }
    pts.sort_by(|a, b| a.0.total_cmp(&b.0));
    if pts.len() < 5 {
        return Err(Error::invalid("f_window_hz retains fewer than 5 frequency points"));
    }

    let freqs: Vec<f64> = pts.iter().map(|(f, _)| *f).collect();
    let y_vec: Vec<C64> = pts.iter().map(|(_, y)| *y).collect();
    let z_vec: Vec<C64> =
        y_vec.iter().map(|&y| if y.norm_sqr() > 1e-60 { C64::ONE / y } else { C64::new(1e30, 0.0) }).collect();

    let im_z: Vec<f64> = z_vec.iter().map(|z| z.im).collect();
    let im_y: Vec<f64> = y_vec.iter().map(|y| y.im).collect();
    let mag_y: Vec<f64> = y_vec.iter().map(|y| y.norm()).collect();
    let mag_z: Vec<f64> = z_vec.iter().map(|z| z.norm()).collect();

    let s_crossings = find_upward_zero_crossings(&freqs, &im_z, &mag_y);
    let p_crossings = find_upward_zero_crossings(&freqs, &im_y, &mag_z);

    let mut pairs: Vec<(f64, f64, f64)> = Vec::new();
    for &(fs, ms) in &s_crossings {
        if let Some((fp, _)) = p_crossings.iter().filter(|&&(fp, _)| fp > fs).min_by(|a, b| a.0.total_cmp(&b.0)) {
            pairs.push((fs, *fp, ms));
        }
    }

    let had_zero_crossings = !pairs.is_empty();
    let (f_s_hz, f_p_hz, extra_pairs) = if had_zero_crossings {
        let best_idx = pairs.iter().enumerate().max_by(|(_, a), (_, b)| a.2.total_cmp(&b.2)).map(|(i, _)| i).unwrap();
        let (fs0, fp0, _) = pairs[best_idx];
        let mut extras = Vec::new();
        for (i, &(fs, fp, _)) in pairs.iter().enumerate() {
            if i != best_idx {
                extras.push((fs, fp));
            }
        }
        (fs0, fp0, extras)
    } else {
        // Fallback: peak Re(Y) / Re(Z) or |Y| / |Z| if zero crossing was skipped on grid
        let i_s = y_vec
            .iter()
            .enumerate()
            .max_by(|(_, a), (_, b)| (a.re.abs() + 1e-6 * a.norm()).total_cmp(&(b.re.abs() + 1e-6 * b.norm())))
            .map(|(i, _)| i)
            .unwrap_or(0);
        let i_p = z_vec
            .iter()
            .enumerate()
            .skip(i_s)
            .max_by(|(_, a), (_, b)| (a.re.abs() + 1e-6 * a.norm()).total_cmp(&(b.re.abs() + 1e-6 * b.norm())))
            .map(|(i, _)| i)
            .unwrap_or((i_s + 1).min(freqs.len() - 1));
        (freqs[i_s], freqs[i_p].max(freqs[i_s] * 1.0001), Vec::new())
    };

    let c_0_raw_f = result
        .scalar("C_0 (F)")
        .filter(|v| v.is_finite() && *v > 0.0)
        .unwrap_or_else(|| estimate_c0(&freqs, &y_vec, f_s_hz, f_p_hz));
    let c0_init = if drv.ports.len() == 1 { c_0_raw_f } else { estimate_c0(&freqs, &y_vec, f_s_hz, f_p_hz) };

    let ([c0_f, r0_ohm, r_s_ohm, cm_f, lm_h, rm_ohm], fit_residual) =
        fit_mbvd_gamma_lm(&freqs, &y_vec, z_ref_ohm, f_s_hz, f_p_hz, c0_init, fix_r_s);

    // Compute precise fs, fp from fitted mBVD, and compare against direct zero crossings when present.
    let f_s_fit = 1.0 / (2.0 * PI * (lm_h * cm_f).sqrt());
    let f_p_fit = f_s_fit * (1.0 + cm_f / c0_f).sqrt();

    let q_s = phase_slope_q(&freqs, &z_vec, f_s_hz, true);
    let q_p = phase_slope_q(&freqs, &y_vec, f_p_hz, true);

    let mut warnings = Vec::new();
    let (f_s_zero_hz, f_p_zero_hz, f_s_out, f_p_out) = if had_zero_crossings {
        let bw = (f_p_hz - f_s_hz).abs().max(1.0);
        let dfs = (f_s_fit - f_s_hz).abs();
        let dfp = (f_p_fit - f_p_hz).abs();
        if dfs > 0.02 * bw || dfp > 0.02 * bw {
            warnings.push(format!(
                "mBVD fit (f_s_fit = {:.6} MHz, f_p_fit = {:.6} MHz) disagrees with direct zero crossings (f_s_zero = {:.6} MHz, f_p_zero = {:.6} MHz); reporting direct zero crossings",
                f_s_fit / 1e6,
                f_p_fit / 1e6,
                f_s_hz / 1e6,
                f_p_hz / 1e6
            ));
        }
        // Prefer direct zero crossings when lossless (exact resonances) or when mBVD fit drifts from crossings.
        if q_s.is_none() || dfs > 0.01 * bw || dfp > 0.01 * bw {
            (Some(f_s_hz), Some(f_p_hz), f_s_hz, f_p_hz)
        } else {
            (Some(f_s_hz), Some(f_p_hz), f_s_fit, f_p_fit)
        }
    } else {
        (None, None, f_s_fit, f_p_fit)
    };
    let k_eff2 = if f_p_out > f_s_out { (f_p_out * f_p_out - f_s_out * f_s_out) / (f_p_out * f_p_out) } else { 0.0 };
    let k_t2_ieee = compute_kt2_ieee(f_s_out, f_p_out);

    let q_m = if rm_ohm > 1e-12 && cm_f > 0.0 {
        let qm_raw = (2.0 * PI * f_s_fit * lm_h) / rm_ohm;
        if qm_raw.is_finite() && qm_raw < 1e9 && q_s.is_some() {
            Some(qm_raw)
        } else {
            None
        }
    } else {
        None
    };
    let fom = q_m.or(q_s).map(|q| k_eff2 * q);

    let additional_modes = extra_pairs
        .into_iter()
        .map(|(fs, fp)| PiezoModeMetrics {
            f_s_hz: fs,
            f_p_hz: fp,
            k_eff2: (fp * fp - fs * fs) / (fp * fp),
            k_t2_ieee: compute_kt2_ieee(fs, fp),
            q_s: phase_slope_q(&freqs, &z_vec, fs, true),
            q_p: phase_slope_q(&freqs, &y_vec, fp, true),
        })
        .collect();

    Ok(PiezoResonatorReport {
        port: port_name,
        z_ref_ohm,
        f_s_hz: f_s_out,
        f_p_hz: f_p_out,
        k_eff2,
        k_t2_ieee,
        c_0_raw_f,
        c0_f,
        r0_ohm,
        r_s_ohm,
        cm_f,
        lm_h,
        rm_ohm,
        q_s,
        q_p,
        q_m,
        fom,
        fit_residual,
        f_s_zero_hz,
        f_p_zero_hz,
        f_s_fit_hz: Some(f_s_fit),
        f_p_fit_hz: Some(f_p_fit),
        additional_modes,
        warnings,
    })
}

fn is_saw_request(params: &Value) -> bool {
    let Some(obj) = params.as_object() else {
        return false;
    };
    if obj
        .get("mode")
        .or_else(|| obj.get("analysis"))
        .or_else(|| obj.get("analysis_type"))
        .and_then(Value::as_str)
        .is_some_and(|s| s.eq_ignore_ascii_case("saw"))
    {
        return true;
    }
    ["bloch_sweep", "open_sweep", "short_sweep", "shorted_result", "short_result", "surface"]
        .iter()
        .any(|k| obj.get(*k).is_some_and(|v| !v.is_null()))
}

/// Piezoelectric resonator mBVD & SAW extraction analysis behind the [`Analysis`] trait (`id: "piezo_resonator"`).
pub struct PiezoResonatorAnalysis;

impl Analysis for PiezoResonatorAnalysis {
    fn id(&self) -> &'static str {
        "piezo_resonator"
    }

    fn name(&self) -> &'static str {
        "Piezoelectric resonator mBVD & SAW extraction"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        piezo_resonator_applies(result)
    }

    fn run(&self, _mesh: &Mesh, result: &SolveResult) -> Result<Value, Error> {
        Ok(piezo_resonator_with_params(result, &Value::Null)?.to_json())
    }

    fn run_with_params(&self, mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        if is_saw_request(params) {
            return saw_with_params(mesh, result, params);
        }
        Ok(piezo_resonator_with_params(result, params)?.to_json())
    }
}

/// Target free surface where Surface Acoustic Waves (SAW) localize (`F1-3`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SawSurface {
    /// Maximum coordinate along the vertical axis (`z` in 2D `(x, z)` or 3D, default).
    #[default]
    Top,
    /// Minimum coordinate along the vertical axis.
    Bottom,
    /// Minimum coordinate along the horizontal `x` axis.
    Left,
    /// Maximum coordinate along the horizontal `x` axis.
    Right,
}

impl SawSurface {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Top => "top",
            Self::Bottom => "bottom",
            Self::Left => "left",
            Self::Right => "right",
        }
    }

    fn parse(s: &str) -> Result<Self, Error> {
        match s.trim().to_ascii_lowercase().as_str() {
            "top" | "+z" | "z+" | "upper" => Ok(Self::Top),
            "bottom" | "-z" | "z-" | "lower" => Ok(Self::Bottom),
            "left" | "-x" | "x-" => Ok(Self::Left),
            "right" | "+x" | "x+" => Ok(Self::Right),
            _ => Err(Error::invalid(format!(
                "parameter 'surface' must be 'top', 'bottom', 'left', or 'right', got '{s}'"
            ))),
        }
    }

    #[inline]
    fn normal_wafer_axis(self) -> usize {
        match self {
            Self::Top | Self::Bottom => 2,
            Self::Left | Self::Right => 0,
        }
    }

    #[inline]
    fn is_max_face(self) -> bool {
        matches!(self, Self::Top | Self::Right)
    }

    #[inline]
    fn normal_vec(self) -> [f64; 3] {
        match self {
            Self::Top => [0.0, 0.0, 1.0],
            Self::Bottom => [0.0, 0.0, -1.0],
            Self::Left => [-1.0, 0.0, 0.0],
            Self::Right => [1.0, 0.0, 0.0],
        }
    }

    #[inline]
    fn default_prop_vec(self) -> [f64; 3] {
        match self {
            Self::Top | Self::Bottom => [1.0, 0.0, 0.0],
            Self::Left | Self::Right => [0.0, 0.0, 1.0],
        }
    }
}

/// Target SAW polarization branch for automatic mode picking (`F1-3`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SawPolarization {
    /// Quasi-sagittal Rayleigh SAW (dominated by propagation + surface-normal displacement `(u_x, u_z)`).
    #[default]
    Rayleigh,
    /// Shear-horizontal SAW / Love wave (dominated by out-of-plane transverse displacement `u_y`).
    Sh,
    /// Any surface-localized mode regardless of sagittal vs SH polarization.
    Any,
}

impl SawPolarization {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Rayleigh => "rayleigh",
            Self::Sh => "sh",
            Self::Any => "any",
        }
    }

    fn parse(s: &str) -> Result<Self, Error> {
        match s.trim().to_ascii_lowercase().as_str() {
            "rayleigh" | "sagittal" | "psv" => Ok(Self::Rayleigh),
            "sh" | "sh_saw" | "sh-saw" | "love" => Ok(Self::Sh),
            "any" | "all" => Ok(Self::Any),
            _ => Err(Error::invalid(format!("parameter 'polarization' must be 'rayleigh', 'sh', or 'any', got '{s}'"))),
        }
    }
}

/// Configuration options for SAW mode picking, surface localization, open/short $K^2$, and Bloch sweeps (`F1-3`).
#[derive(Clone, Debug)]
pub struct SawOptions {
    pub surface: SawSurface,
    pub polarization: SawPolarization,
    /// Optional explicit unit propagation direction in wafer `(x, y, z)` coordinates.
    pub propagation_axis: Option<[f64; 3]>,
    /// Depth fraction of active solid thickness defining the surface skin zone (default `0.25`).
    pub surface_fraction: f64,
    /// True when `surface_fraction` was explicitly passed by the caller.
    pub surface_fraction_explicit: bool,
    /// Optional explicit physical skin depth in meters (`> 0`), overriding `surface_fraction`.
    pub skin_depth_m: Option<f64>,
    /// Optional skin depth measured in SAW wavelengths $\lambda = 2\pi / k$ when wavevector is known.
    pub skin_depth_wavelengths: Option<f64>,
    /// Rigid-body frequency ceiling in Hz below which modes are ignored (default `1000.0`).
    pub min_freq_hz: f64,
    /// Optional frequency search window `[f_min_hz, f_max_hz]`.
    pub f_window_hz: Option<[f64; 2]>,
    /// Optional phase-velocity search window `[v_min_m_s, v_max_m_s]`.
    pub v_window_m_s: Option<[f64; 2]>,
    /// Periodic unit-cell pitch $L$ (m) used to convert Bloch phase $\theta = kL$ to wavevector and velocity.
    pub period_m: Option<f64>,
    /// Bloch phase advance $\theta = kL$ (rad) for single or open/short paired evaluations.
    pub phase_rad: Option<f64>,
    /// Explicit wavevector $k$ ($\text{rad/m}$); inferred from `period_m` + `phase_rad` or `result` scalar when omitted.
    pub k_rad_per_m: Option<f64>,
    /// Additional domain IDs (beyond `FieldFrame.outside`) to exclude when integrating mechanical energy.
    pub exclude_domains: BTreeSet<i32>,
    /// Optional manual 0-based open mode override.
    pub open_mode_index: Option<usize>,
    /// Optional manual 0-based shorted mode override.
    pub short_mode_index: Option<usize>,
}

impl Default for SawOptions {
    fn default() -> Self {
        Self {
            surface: SawSurface::Top,
            polarization: SawPolarization::Rayleigh,
            propagation_axis: None,
            surface_fraction: 0.25,
            surface_fraction_explicit: false,
            skin_depth_m: None,
            skin_depth_wavelengths: None,
            min_freq_hz: 1.0e3,
            f_window_hz: None,
            v_window_m_s: None,
            period_m: None,
            phase_rad: None,
            k_rad_per_m: None,
            exclude_domains: BTreeSet::new(),
            open_mode_index: None,
            short_mode_index: None,
        }
    }
}

fn parse_saw_mode_idx(
    obj: &serde_json::Map<String, Value>,
    one_key: &str,
    zero_key: &str,
) -> Result<Option<usize>, Error> {
    let v1 = obj.get(one_key).filter(|v| !v.is_null());
    let v0 = obj.get(zero_key).filter(|v| !v.is_null());
    match (v1, v0) {
        (Some(_), Some(_)) => Err(Error::invalid(format!(
            "parameters '{one_key}' (1-based) and '{zero_key}' (0-based) are mutually exclusive"
        ))),
        (Some(v), None) => {
            let idx = v.as_u64().filter(|&n| n >= 1).ok_or_else(|| {
                Error::invalid(format!("parameter '{one_key}' must be a positive 1-based integer (>= 1)"))
            })?;
            Ok(Some((idx - 1) as usize))
        }
        (None, Some(v)) => {
            let idx = v.as_u64().ok_or_else(|| {
                Error::invalid(format!("parameter '{zero_key}' must be a non-negative 0-based integer"))
            })?;
            Ok(Some(idx as usize))
        }
        (None, None) => Ok(None),
    }
}

fn parse_pair_window(
    obj: &serde_json::Map<String, Value>,
    arr_key: &str,
    lo_key: &str,
    hi_key: &str,
) -> Result<Option<[f64; 2]>, Error> {
    if let Some(v) = obj.get(arr_key).filter(|v| !v.is_null()) {
        let arr = v
            .as_array()
            .filter(|a| a.len() == 2)
            .ok_or_else(|| Error::invalid(format!("parameter '{arr_key}' must be [lo, hi]")))?;
        let lo = arr[0]
            .as_f64()
            .filter(|x| x.is_finite() && *x >= 0.0)
            .ok_or_else(|| Error::invalid(format!("{arr_key}[0] must be non-negative and finite")))?;
        let hi = arr[1]
            .as_f64()
            .filter(|x| x.is_finite() && *x > lo)
            .ok_or_else(|| Error::invalid(format!("{arr_key}[1] must be finite and > {arr_key}[0]")))?;
        return Ok(Some([lo, hi]));
    }
    let lo = obj
        .get(lo_key)
        .filter(|v| !v.is_null())
        .map(|v| {
            v.as_f64()
                .filter(|x| x.is_finite() && *x >= 0.0)
                .ok_or_else(|| Error::invalid(format!("parameter '{lo_key}' must be non-negative and finite")))
        })
        .transpose()?;
    let hi = obj
        .get(hi_key)
        .filter(|v| !v.is_null())
        .map(|v| {
            v.as_f64()
                .filter(|x| x.is_finite() && *x > 0.0)
                .ok_or_else(|| Error::invalid(format!("parameter '{hi_key}' must be positive and finite")))
        })
        .transpose()?;
    match (lo, hi) {
        (Some(a), Some(b)) => {
            if b <= a {
                return Err(Error::invalid(format!("'{hi_key}' ({b}) must exceed '{lo_key}' ({a})")));
            }
            Ok(Some([a, b]))
        }
        (Some(a), None) => Ok(Some([a, f64::INFINITY])),
        (None, Some(b)) => Ok(Some([0.0, b])),
        (None, None) => Ok(None),
    }
}

impl SawOptions {
    /// Parses [`SawOptions`] from a JSON parameter object.
    pub fn from_params(params: &Value) -> Result<Self, Error> {
        let mut out = Self::default();
        let Some(obj) = params.as_object() else {
            return Ok(out);
        };
        if let Some(s) = obj.get("surface").and_then(Value::as_str) {
            out.surface = SawSurface::parse(s)?;
        }
        if let Some(s) = obj.get("polarization").or_else(|| obj.get("saw_polarization")).and_then(Value::as_str) {
            out.polarization = SawPolarization::parse(s)?;
        }
        if let Some(v) = obj.get("propagation_axis").filter(|v| !v.is_null()) {
            if let Some(s) = v.as_str() {
                out.propagation_axis = Some(match s.trim().to_ascii_lowercase().as_str() {
                    "x" | "+x" => [1.0, 0.0, 0.0],
                    "-x" => [-1.0, 0.0, 0.0],
                    "y" | "+y" => [0.0, 1.0, 0.0],
                    "-y" => [0.0, -1.0, 0.0],
                    "z" | "+z" => [0.0, 0.0, 1.0],
                    "-z" => [0.0, 0.0, -1.0],
                    _ => return Err(Error::invalid(format!("invalid 'propagation_axis': '{s}'"))),
                });
            } else if let Some(arr) = v.as_array().filter(|a| a.len() == 3) {
                let mut d = [0.0_f64; 3];
                for i in 0..3 {
                    d[i] = arr[i]
                        .as_f64()
                        .filter(|x| x.is_finite())
                        .ok_or_else(|| Error::invalid(format!("propagation_axis[{i}] must be finite")))?;
                }
                let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
                if len <= 1.0e-12 {
                    return Err(Error::invalid("propagation_axis cannot be zero"));
                }
                out.propagation_axis = Some([d[0] / len, d[1] / len, d[2] / len]);
            } else {
                return Err(Error::invalid("parameter 'propagation_axis' must be 'x'/'y'/'z' or [dx, dy, dz]"));
            }
        }
        if let Some(v) = obj.get("surface_fraction").filter(|v| !v.is_null()) {
            let f = v
                .as_f64()
                .filter(|&x| x.is_finite() && x > 0.0 && x < 1.0)
                .ok_or_else(|| Error::invalid("parameter 'surface_fraction' must lie in (0, 1)"))?;
            out.surface_fraction = f;
            out.surface_fraction_explicit = true;
        }
        if let Some(v) = obj.get("skin_depth_m").or_else(|| obj.get("surface_skin_depth_m")).filter(|v| !v.is_null()) {
            let d = v
                .as_f64()
                .filter(|&x| x.is_finite() && x > 0.0)
                .ok_or_else(|| Error::invalid("parameter 'skin_depth_m' must be positive and finite"))?;
            out.skin_depth_m = Some(d);
        }
        if let Some(v) = obj.get("skin_depth_wavelengths").filter(|v| !v.is_null()) {
            let w = v
                .as_f64()
                .filter(|&x| x.is_finite() && x > 0.0)
                .ok_or_else(|| Error::invalid("parameter 'skin_depth_wavelengths' must be positive and finite"))?;
            out.skin_depth_wavelengths = Some(w);
        }
        if let Some(v) = obj.get("min_freq_hz").filter(|v| !v.is_null()) {
            let f = v
                .as_f64()
                .filter(|&x| x.is_finite() && x >= 0.0)
                .ok_or_else(|| Error::invalid("parameter 'min_freq_hz' must be non-negative and finite"))?;
            out.min_freq_hz = f;
        }
        out.f_window_hz = parse_pair_window(obj, "f_window_hz", "f_min_hz", "f_max_hz")?;
        out.v_window_m_s = parse_pair_window(obj, "v_window_m_s", "v_min_m_s", "v_max_m_s")?;
        if let Some(v) = obj.get("period_m").or_else(|| obj.get("cell_period_m")).filter(|v| !v.is_null()) {
            let l = v
                .as_f64()
                .filter(|&x| x.is_finite() && x > 0.0)
                .ok_or_else(|| Error::invalid("parameter 'period_m' must be positive and finite"))?;
            out.period_m = Some(l);
        }
        if let Some(v) = obj.get("phase_rad").or_else(|| obj.get("bloch_phase_rad")).filter(|v| !v.is_null()) {
            let ph = v
                .as_f64()
                .filter(|&x| x.is_finite() && x >= 0.0)
                .ok_or_else(|| Error::invalid("parameter 'phase_rad' must be finite and >= 0"))?;
            out.phase_rad = Some(ph);
        }
        if let Some(v) = obj.get("k_rad_per_m").or_else(|| obj.get("wavevector")).filter(|v| !v.is_null()) {
            let k = v
                .as_f64()
                .filter(|&x| x.is_finite() && x > 0.0)
                .ok_or_else(|| Error::invalid("parameter 'k_rad_per_m' must be positive and finite"))?;
            out.k_rad_per_m = Some(k);
        }
        if let Some(arr) = obj.get("exclude_domains").or_else(|| obj.get("pml_domains")).and_then(Value::as_array) {
            for item in arr {
                let d = item
                    .as_i64()
                    .ok_or_else(|| Error::invalid("exclude_domains entries must be integer domain IDs"))?;
                out.exclude_domains.insert(d as i32);
            }
        }
        out.open_mode_index = parse_saw_mode_idx(obj, "open_mode", "open_mode_index")?;
        out.short_mode_index = parse_saw_mode_idx(obj, "short_mode", "short_mode_index")?;
        Ok(out)
    }

    fn effective_k(&self, result: &SolveResult, phase_override: Option<f64>) -> Option<f64> {
        if let (Some(l), Some(ph)) = (self.period_m, phase_override.or(self.phase_rad)) {
            if ph > 0.0 && l > 0.0 {
                return Some(ph / l);
            }
        }
        if let Some(k) = self.k_rad_per_m {
            return Some(k);
        }
        if let (Some(l), Some(ph)) = (
            self.period_m,
            result
                .scalar("bloch_phase_rad")
                .or_else(|| result.scalar("phase_rad"))
                .filter(|&ph| ph > 0.0 && ph.is_finite()),
        ) {
            return Some(ph / l);
        }
        result.scalar("wavevector").or_else(|| result.scalar("kx")).filter(|&k| k > 0.0 && k.is_finite())
    }
}

/// Surface localization & polarization summary for one eigenmode (`F1-3`).
#[derive(Clone, Debug, PartialEq)]
pub struct SawModeCandidate {
    pub mode_index: usize,
    pub mode: usize,
    pub f_hz: f64,
    pub q_m: Option<f64>,
    pub v_phase_m_s: Option<f64>,
    /// Fraction of non-PML solid displacement energy $\int_{\text{skin}} |\mathbf{u}|^2 dV / \int_{\text{solid}} |\mathbf{u}|^2 dV$ near the target surface.
    pub surface_localization: f64,
    /// Energy-weighted centroid depth from the target surface divided by total solid thickness (`0` = pinned to surface, `0.5` = uniform bulk).
    pub decay_depth_fraction: f64,
    /// Sagittal polarization share $(|u_{\parallel}|^2 + |u_{\perp}|^2) / |\mathbf{u}|^2$ in the propagation-normal plane.
    pub sagittal_share: f64,
    /// Out-of-plane shear-horizontal polarization share $|u_{\text{SH}}|^2 / |\mathbf{u}|^2$.
    pub sh_share: f64,
    /// Reported `"electrical energy share"` scalar from a coupled piezoelectric solve when present.
    pub electrical_energy_share: Option<f64>,
    /// Composite picking score combining surface localization, shallow decay depth, and target polarization.
    pub rayleigh_score: f64,
}

impl SawModeCandidate {
    pub fn to_json(&self) -> Value {
        json!({
            "mode": self.mode,
            "mode_index": self.mode_index,
            "f_hz": self.f_hz,
            "q_m": self.q_m,
            "v_phase_m_s": self.v_phase_m_s,
            "surface_localization": self.surface_localization,
            "decay_depth_fraction": self.decay_depth_fraction,
            "sagittal_share": self.sagittal_share,
            "sh_share": self.sh_share,
            "electrical_energy_share": self.electrical_energy_share,
            "rayleigh_score": self.rayleigh_score,
        })
    }
}

/// Output of single-solve SAW surface-localization & mode picking ([`analyze_saw_modes`]).
#[derive(Clone, Debug, PartialEq)]
pub struct SawResultReport {
    pub surface: String,
    pub polarization: String,
    pub solid_thickness_m: f64,
    pub skin_depth_m: f64,
    pub k_rad_per_m: Option<f64>,
    pub wavelength_m: Option<f64>,
    pub picked_mode: SawModeCandidate,
    pub k_eff2_estimate: Option<f64>,
    pub candidates: Vec<SawModeCandidate>,
    pub warnings: Vec<String>,
}

impl SawResultReport {
    pub fn to_json(&self) -> Value {
        let rows: Vec<Value> = self.candidates.iter().map(SawModeCandidate::to_json).collect();
        json!({
            "analysis": "saw",
            "pair": false,
            "surface": self.surface,
            "polarization": self.polarization,
            "solid_thickness_m": self.solid_thickness_m,
            "skin_depth_m": self.skin_depth_m,
            "k_rad_per_m": self.k_rad_per_m,
            "wavelength_m": self.wavelength_m,
            "picked_mode": self.picked_mode.to_json(),
            "mode_index": self.picked_mode.mode_index,
            "mode": self.picked_mode.mode,
            "f_hz": self.picked_mode.f_hz,
            "v_phase_m_s": self.picked_mode.v_phase_m_s,
            "surface_localization": self.picked_mode.surface_localization,
            "decay_depth_fraction": self.picked_mode.decay_depth_fraction,
            "sagittal_share": self.picked_mode.sagittal_share,
            "sh_share": self.picked_mode.sh_share,
            "k_eff2_estimate": self.k_eff2_estimate,
            "candidates": rows,
            "warnings": self.warnings,
        })
    }
}

/// Output of open/short periodic SAW pair analysis ([`analyze_saw_pair`]).
#[derive(Clone, Debug, PartialEq)]
pub struct SawPairReport {
    pub surface: String,
    pub polarization: String,
    pub solid_thickness_m: f64,
    pub skin_depth_m: f64,
    pub k_rad_per_m: Option<f64>,
    pub wavelength_m: Option<f64>,
    pub open_mode: SawModeCandidate,
    pub short_mode: SawModeCandidate,
    pub mac_overlap: f64,
    pub f_open_hz: f64,
    pub f_short_hz: f64,
    pub v_open_m_s: Option<f64>,
    pub v_short_m_s: Option<f64>,
    /// Surface Acoustic Wave electromechanical coupling $K^2 = 2 (v_{\text{open}} - v_{\text{short}}) / v_{\text{open}} = 2(f_{\text{open}} - f_{\text{short}}) / f_{\text{open}}$.
    pub k2_saw: Option<f64>,
    /// Resonator-definition coupling $k_{\text{eff}}^2 = (f_{\text{open}}^2 - f_{\text{short}}^2) / f_{\text{open}}^2$.
    pub k_eff2: Option<f64>,
    /// True when open/short picks represent a physically consistent matched surface-wave pair.
    pub pair_valid: bool,
    pub open_candidates: Vec<SawModeCandidate>,
    pub short_candidates: Vec<SawModeCandidate>,
    pub warnings: Vec<String>,
}

impl SawPairReport {
    pub fn to_json(&self) -> Value {
        let open_rows: Vec<Value> = self.open_candidates.iter().map(SawModeCandidate::to_json).collect();
        let short_rows: Vec<Value> = self.short_candidates.iter().map(SawModeCandidate::to_json).collect();
        json!({
            "analysis": "saw",
            "pair": true,
            "surface": self.surface,
            "polarization": self.polarization,
            "solid_thickness_m": self.solid_thickness_m,
            "skin_depth_m": self.skin_depth_m,
            "k_rad_per_m": self.k_rad_per_m,
            "wavelength_m": self.wavelength_m,
            "picked_open_mode": self.open_mode.to_json(),
            "picked_short_mode": self.short_mode.to_json(),
            "mac_overlap": self.mac_overlap,
            "f_open_hz": self.f_open_hz,
            "f_short_hz": self.f_short_hz,
            "v_open_m_s": self.v_open_m_s,
            "v_short_m_s": self.v_short_m_s,
            "k2_saw": self.k2_saw,
            "k_eff2": self.k_eff2,
            "pair_valid": self.pair_valid,
            "surface_localization": self.open_mode.surface_localization,
            "decay_depth_fraction": self.open_mode.decay_depth_fraction,
            "sagittal_share": self.open_mode.sagittal_share,
            "sh_share": self.open_mode.sh_share,
            "open_candidates": open_rows,
            "short_candidates": short_rows,
            "warnings": self.warnings,
        })
    }
}

/// One Bloch phase-advance sweep point passed to [`analyze_saw_bloch_sweep`].
#[derive(Clone, Copy)]
pub struct SawBlochPointInput<'a> {
    pub phase_rad: f64,
    pub open_result: &'a SolveResult,
    pub short_result: Option<&'a SolveResult>,
}

/// Tracked Rayleigh SAW branch metrics at one Bloch phase advance $\theta = k L$.
#[derive(Clone, Debug, PartialEq)]
pub struct SawBlochPoint {
    pub phase_rad: f64,
    pub k_rad_per_m: Option<f64>,
    pub wavelength_m: Option<f64>,
    pub open_mode: SawModeCandidate,
    pub f_open_hz: f64,
    pub v_open_m_s: Option<f64>,
    pub v_group_m_s: Option<f64>,
    pub mac_prev: Option<f64>,
    pub short_mode: Option<SawModeCandidate>,
    pub f_short_hz: Option<f64>,
    pub v_short_m_s: Option<f64>,
    pub mac_open_short: Option<f64>,
    pub k2_saw: Option<f64>,
    pub k_eff2: Option<f64>,
}

impl SawBlochPoint {
    pub fn to_json(&self) -> Value {
        json!({
            "phase_rad": self.phase_rad,
            "k_rad_per_m": self.k_rad_per_m,
            "wavelength_m": self.wavelength_m,
            "open_mode": self.open_mode.mode,
            "open_mode_index": self.open_mode.mode_index,
            "f_open_hz": self.f_open_hz,
            "v_open_m_s": self.v_open_m_s,
            "v_group_m_s": self.v_group_m_s,
            "mac_prev": self.mac_prev,
            "surface_localization": self.open_mode.surface_localization,
            "decay_depth_fraction": self.open_mode.decay_depth_fraction,
            "sagittal_share": self.open_mode.sagittal_share,
            "sh_share": self.open_mode.sh_share,
            "electrical_energy_share": self.open_mode.electrical_energy_share,
            "rayleigh_score": self.open_mode.rayleigh_score,
            "q_m": self.open_mode.q_m,
            "short_mode": self.short_mode.as_ref().map(|m| m.mode),
            "short_mode_index": self.short_mode.as_ref().map(|m| m.mode_index),
            "f_short_hz": self.f_short_hz,
            "v_short_m_s": self.v_short_m_s,
            "mac_open_short": self.mac_open_short,
            "k2_saw": self.k2_saw,
            "k_eff2": self.k_eff2,
        })
    }
}

/// Tracked SAW Bloch dispersion, $K^2(\theta)$, and zone-edge Bragg stopband summary (`F1-3`).
#[derive(Clone, Debug, PartialEq)]
pub struct SawBlochSweepReport {
    pub surface: String,
    pub polarization: String,
    pub period_m: Option<f64>,
    pub solid_thickness_m: f64,
    pub points: Vec<SawBlochPoint>,
    pub mean_k2_saw: Option<f64>,
    pub max_k2_saw: Option<f64>,
    pub stopband_lower_hz: Option<f64>,
    pub stopband_upper_hz: Option<f64>,
    pub stopband_width_hz: Option<f64>,
    pub stopband_center_hz: Option<f64>,
    pub stopband_rel_width: Option<f64>,
    pub warnings: Vec<String>,
}

impl SawBlochSweepReport {
    pub fn to_json(&self) -> Value {
        let rows: Vec<Value> = self.points.iter().map(SawBlochPoint::to_json).collect();
        json!({
            "analysis": "saw",
            "sweep": true,
            "surface": self.surface,
            "polarization": self.polarization,
            "period_m": self.period_m,
            "solid_thickness_m": self.solid_thickness_m,
            "n_points": rows.len(),
            "points": rows,
            "mean_k2_saw": self.mean_k2_saw,
            "max_k2_saw": self.max_k2_saw,
            "stopband_lower_hz": self.stopband_lower_hz,
            "stopband_upper_hz": self.stopband_upper_hz,
            "stopband_width_hz": self.stopband_width_hz,
            "stopband_center_hz": self.stopband_center_hz,
            "stopband_rel_width": self.stopband_rel_width,
            "warnings": self.warnings,
        })
    }
}

#[inline]
fn jac_pos_wafer(dim: usize, jx: [f64; 3]) -> [f64; 3] {
    if dim == 2 {
        [jx[0], 0.0, jx[1]]
    } else {
        jx
    }
}

#[inline]
fn space_slot(space: LagrangeSpace) -> usize {
    match space {
        LagrangeSpace::Order1 => 0,
        LagrangeSpace::Order2Serendipity => 1,
        LagrangeSpace::Order2Tensor => 2,
    }
}

fn find_saw_cell_u_comp(sol: &Solution, name: &str, nc: usize, stride: usize) -> Option<Vec<C64>> {
    let total = nc * stride;
    let cf = sol.cell_fields.iter().find(|f| f.name == name)?;
    if cf.nloc != stride || cf.re.len() != total {
        return None;
    }
    Some((0..total).map(|i| C64::new(cf.re[i], cf.im.get(i).copied().unwrap_or(0.0))).collect())
}

fn scatter_saw_nodal_u_comp(
    disc: &MixedDiscretisation,
    space: LagrangeSpace,
    stride: usize,
    sol: &Solution,
    name: &str,
) -> Option<Vec<C64>> {
    let nc = disc.n_cells();
    let dm = MixedLagrangeDofMap::new(disc, space);
    let re_key = format!("Re {name}");
    let im_key = format!("Im {name}");
    let re_vals = sol.flat(&re_key).or_else(|| sol.flat(name))?;
    if re_vals.len() != dm.n_dofs {
        return None;
    }
    let im_vals = sol.flat(&im_key).filter(|v| v.len() == dm.n_dofs);
    let mut out = vec![C64::new(0.0, 0.0); nc * stride];
    for ci in 0..nc {
        for (a, &gd) in dm.cell_dofs(ci).iter().enumerate() {
            let im = im_vals.as_ref().map_or(0.0, |iv| iv[gd]);
            out[ci * stride + a] = C64::new(re_vals[gd], im);
        }
    }
    Some(out)
}

fn infer_saw_u_space(disc: &MixedDiscretisation, sol: &Solution, result: &SolveResult) -> Result<LagrangeSpace, Error> {
    for &name in &["ux", "uy", "uz"] {
        if let Some(cf) = sol.cell_fields.iter().find(|f| f.name == name) {
            return crate::infer_cell_field_space(disc, cf.nloc);
        }
    }
    let preferred = if result.field_sample_order() <= 1 {
        [LagrangeSpace::Order1, LagrangeSpace::Order2Serendipity, LagrangeSpace::Order2Tensor]
    } else {
        [LagrangeSpace::Order2Serendipity, LagrangeSpace::Order2Tensor, LagrangeSpace::Order1]
    };
    for &name in &["ux", "Re ux", "uy", "Re uy", "uz", "Re uz"] {
        if let Some(vals) = sol.flat(name) {
            for &sp in &preferred {
                if vals.len() == MixedLagrangeDofMap::new(disc, sp).n_dofs {
                    return Ok(sp);
                }
            }
        }
    }
    Ok(preferred[0])
}

fn extract_saw_cell_u(
    disc: &MixedDiscretisation,
    sol: &Solution,
    result: &SolveResult,
) -> Result<(Vec<[C64; 3]>, LagrangeSpace, usize), Error> {
    let space = infer_saw_u_space(disc, sol, result)?;
    let nc = disc.n_cells();
    let stride = disc.max_lagrange_nloc(space);
    let total = nc * stride;
    let ux_opt = find_saw_cell_u_comp(sol, "ux", nc, stride)
        .or_else(|| scatter_saw_nodal_u_comp(disc, space, stride, sol, "ux"));
    let uy_opt = find_saw_cell_u_comp(sol, "uy", nc, stride)
        .or_else(|| scatter_saw_nodal_u_comp(disc, space, stride, sol, "uy"));
    let uz_opt = find_saw_cell_u_comp(sol, "uz", nc, stride)
        .or_else(|| scatter_saw_nodal_u_comp(disc, space, stride, sol, "uz"));
    if ux_opt.is_none() && uy_opt.is_none() && uz_opt.is_none() {
        return Err(Error::invalid(
            "mechanical solution has no displacement field ('ux', 'uy', 'uz') for SAW localization (solve with save_fields: true)",
        ));
    }
    let zero = vec![C64::new(0.0, 0.0); total];
    let ux = ux_opt.as_deref().unwrap_or(&zero);
    let uy = uy_opt.as_deref().unwrap_or(&zero);
    let uz = uz_opt.as_deref().unwrap_or(&zero);
    let mut out = Vec::with_capacity(total);
    for i in 0..total {
        out.push([ux[i], uy[i], uz[i]]);
    }
    Ok((out, space, stride))
}

struct SawQuadPt {
    cell: usize,
    ct_idx: usize,
    q_idx: usize,
    weight: f64,
    pos_wafer: [f64; 3],
}

struct SawSolidGrid {
    pts: Vec<SawQuadPt>,
    sh_by_space: [[Vec<Vec<f64>>; 5]; 3],
    coord_min: f64,
    coord_max: f64,
    thickness: f64,
}

type SolDisplacementData = Vec<(Vec<[C64; 3]>, LagrangeSpace, usize)>;

fn prepare_saw_solid_grid(
    disc: &MixedDiscretisation,
    sol_sets: &[(&SolveResult, SolDisplacementData)],
    opts: &SawOptions,
) -> Result<SawSolidGrid, Error> {
    let nc = disc.n_cells();
    if nc == 0 {
        return Err(Error::invalid("SAW analysis requires a non-empty mesh"));
    }
    let mut outside = opts.exclude_domains.clone();
    for (res, _) in sol_sets {
        if let Some(ff) = FieldFrame::of(res) {
            outside.extend(ff.outside);
        }
    }

    let mut cell_peak = vec![0.0_f64; nc];
    let mut global_peak = 0.0_f64;
    for (_, sol_data) in sol_sets {
        for (u_cell, space, stride) in sol_data {
            for ci in 0..nc {
                let dom = disc.cell_labels[ci];
                if outside.contains(&dom) {
                    continue;
                }
                let cloc = lagrange_nloc(disc.cell_type(ci), *space);
                for a in 0..cloc {
                    let u = u_cell[ci * *stride + a];
                    let n2 = u[0].norm_sqr() + u[1].norm_sqr() + u[2].norm_sqr();
                    if n2 > cell_peak[ci] {
                        cell_peak[ci] = n2;
                    }
                    if n2 > global_peak {
                        global_peak = n2;
                    }
                }
            }
        }
    }
    if !(global_peak > 0.0 && global_peak.is_finite()) {
        return Err(Error::invalid("all displacement fields on non-excluded solid domains are zero"));
    }
    let tol_sq = 1.0e-24 * global_peak;
    let active_cells: Vec<bool> =
        (0..nc).map(|ci| !outside.contains(&disc.cell_labels[ci]) && cell_peak[ci] > tol_sq).collect();

    let dim = disc.dim;
    let mut pts_by_ct: [Vec<([f64; 3], f64)>; 5] = Default::default();
    if dim == 2 {
        let (tri_pts, tri_w) = fine_rule();
        pts_by_ct[CellType::Tri.code() as usize] =
            tri_pts.into_iter().zip(tri_w).map(|(l, w)| ([l[1], l[2], 0.0], 0.5 * w)).collect();
        let quad_r = quad_rule_mixed(CellType::Quad, 6);
        pts_by_ct[CellType::Quad.code() as usize] = quad_r.pts.into_iter().zip(quad_r.w).collect();
    } else {
        let table = quad_rules_mixed_table(4);
        for ct in [CellType::Tet, CellType::Prism, CellType::Hex] {
            let idx = ct.code() as usize;
            let qr = &table[idx];
            pts_by_ct[idx] = qr.pts.iter().copied().zip(qr.w.iter().copied()).collect();
        }
    }

    let spaces = [LagrangeSpace::Order1, LagrangeSpace::Order2Serendipity, LagrangeSpace::Order2Tensor];
    let mut sh_by_space: [[Vec<Vec<f64>>; 5]; 3] = Default::default();
    let cts: &[CellType] =
        if dim == 2 { &[CellType::Tri, CellType::Quad] } else { &[CellType::Tet, CellType::Prism, CellType::Hex] };
    for (sp_i, &sp) in spaces.iter().enumerate() {
        for &ct in cts {
            let ct_i = ct.code() as usize;
            sh_by_space[sp_i][ct_i] = pts_by_ct[ct_i].iter().map(|(xi, _)| lagrange_shape(ct, sp, xi).0).collect();
        }
    }

    let axis = opts.surface.normal_wafer_axis();
    let mut coord_min = f64::INFINITY;
    let mut coord_max = f64::NEG_INFINITY;
    let mut pts = Vec::new();
    let (mut jsh, mut jdxi) = (Vec::new(), Vec::new());

    for (ci, &is_act) in active_cells.iter().enumerate() {
        if !is_act {
            continue;
        }
        for &vi in disc.cell(ci) {
            let p = disc.point(vi as usize);
            let pw = if dim == 2 { [p[0], 0.0, p[1]] } else { [p[0], p[1], p[2]] };
            coord_min = coord_min.min(pw[axis]);
            coord_max = coord_max.max(pw[axis]);
        }
        let ct_idx = disc.cell_type(ci).code() as usize;
        let iso = IsoparametricCell::from_mesh(disc, ci);
        for (q_idx, &(xi, wq)) in pts_by_ct[ct_idx].iter().enumerate() {
            let jac = iso.eval_into(&xi, &mut jsh, &mut jdxi);
            let pos_wafer = jac_pos_wafer(dim, jac.x);
            coord_min = coord_min.min(pos_wafer[axis]);
            coord_max = coord_max.max(pos_wafer[axis]);
            pts.push(SawQuadPt { cell: ci, ct_idx, q_idx, weight: jac.det.abs() * wq, pos_wafer });
        }
    }

    let thickness = (coord_max - coord_min).max(1.0e-30);
    Ok(SawSolidGrid { pts, sh_by_space, coord_min, coord_max, thickness })
}

fn eval_mode_at_grid(grid: &SawSolidGrid, u_cell: &[[C64; 3]], space: LagrangeSpace, stride: usize) -> Vec<[C64; 3]> {
    let sh_table = &grid.sh_by_space[space_slot(space)];
    let mut out = Vec::with_capacity(grid.pts.len());
    for pt in &grid.pts {
        let sh = &sh_table[pt.ct_idx][pt.q_idx];
        let base = pt.cell * stride;
        let mut uq = [C64::new(0.0, 0.0); 3];
        for (a, &na) in sh.iter().enumerate() {
            let ua = u_cell[base + a];
            uq[0] += ua[0] * na;
            uq[1] += ua[1] * na;
            uq[2] += ua[2] * na;
        }
        out.push(uq);
    }
    out
}

#[inline]
fn cdot3(a: &[C64; 3], b: [f64; 3]) -> C64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn saw_basis_vecs(opts: &SawOptions) -> ([f64; 3], [f64; 3], [f64; 3]) {
    let n = opts.surface.normal_vec();
    let p_raw = opts.propagation_axis.unwrap_or_else(|| opts.surface.default_prop_vec());
    // Gram-Schmidt orthogonalize propagation direction against surface normal if needed
    let pn = p_raw[0] * n[0] + p_raw[1] * n[1] + p_raw[2] * n[2];
    let p_orth = [p_raw[0] - pn * n[0], p_raw[1] - pn * n[1], p_raw[2] - pn * n[2]];
    let plen = (p_orth[0] * p_orth[0] + p_orth[1] * p_orth[1] + p_orth[2] * p_orth[2]).sqrt();
    let prop = if plen > 1.0e-12 {
        [p_orth[0] / plen, p_orth[1] / plen, p_orth[2] / plen]
    } else {
        opts.surface.default_prop_vec()
    };
    let sh = [n[1] * prop[2] - n[2] * prop[1], n[2] * prop[0] - n[0] * prop[2], n[0] * prop[1] - n[1] * prop[0]];
    (prop, n, sh)
}

fn resolve_skin_depth_m(grid: &SawSolidGrid, opts: &SawOptions, k_opt: Option<f64>) -> f64 {
    if let Some(d) = opts.skin_depth_m {
        return d.min(grid.thickness);
    }
    if let (Some(nw), Some(k)) = (opts.skin_depth_wavelengths, k_opt.filter(|&k| k > 0.0)) {
        let lambda = 2.0 * PI / k;
        return (nw * lambda).min(grid.thickness);
    }
    if !opts.surface_fraction_explicit {
        if let Some(k) = k_opt.filter(|&k| k > 0.0) {
            let lambda = 2.0 * PI / k;
            if lambda < 0.5 * grid.thickness {
                return lambda;
            }
        }
    }
    opts.surface_fraction * grid.thickness
}

fn score_saw_candidate(
    result: &SolveResult,
    mode: (usize, f64),
    grid: &SawSolidGrid,
    u_q: &[[C64; 3]],
    opts: &SawOptions,
    k_opt: Option<f64>,
) -> SawModeCandidate {
    let (mode_idx, f_hz) = mode;
    let skin_depth = resolve_skin_depth_m(grid, opts, k_opt);
    let axis = opts.surface.normal_wafer_axis();
    let max_face = opts.surface.is_max_face();
    let (e_prop, e_norm, e_sh) = saw_basis_vecs(opts);

    let mut tot = 0.0_f64;
    let mut skin = 0.0_f64;
    let mut depth_wt = 0.0_f64;
    let mut sag_tot = 0.0_f64;
    let mut sh_tot = 0.0_f64;

    for (pt, u) in grid.pts.iter().zip(u_q.iter()) {
        let u2 = u[0].norm_sqr() + u[1].norm_sqr() + u[2].norm_sqr();
        let w = pt.weight;
        let ew = w * u2;
        tot += ew;
        let depth = if max_face {
            (grid.coord_max - pt.pos_wafer[axis]).max(0.0)
        } else {
            (pt.pos_wafer[axis] - grid.coord_min).max(0.0)
        };
        if depth <= skin_depth {
            skin += ew;
        }
        depth_wt += ew * depth;

        let u_p = cdot3(u, e_prop).norm_sqr();
        let u_n = cdot3(u, e_norm).norm_sqr();
        let u_s = cdot3(u, e_sh).norm_sqr();
        sag_tot += w * (u_p + u_n);
        sh_tot += w * u_s;
    }

    let (surface_localization, decay_depth_fraction, sagittal_share, sh_share) = if tot > 0.0 {
        let pol_tot = (sag_tot + sh_tot).max(tot);
        (
            (skin / tot).clamp(0.0, 1.0),
            (depth_wt / (tot * grid.thickness)).clamp(0.0, 1.0),
            (sag_tot / pol_tot).clamp(0.0, 1.0),
            (sh_tot / pol_tot).clamp(0.0, 1.0),
        )
    } else {
        (0.0, 1.0, 0.0, 0.0)
    };

    let pol_weight = match opts.polarization {
        SawPolarization::Rayleigh => 0.05 + 0.95 * sagittal_share,
        SawPolarization::Sh => 0.05 + 0.95 * sh_share,
        SawPolarization::Any => 1.0,
    };
    let rayleigh_score = surface_localization * (1.0 - 0.5 * decay_depth_fraction) * pol_weight;

    let v_phase_m_s = k_opt.map(|k| 2.0 * PI * f_hz / k);
    let q_m = mode_quality_factor(result, mode_idx, f_hz);
    let electrical_energy_share = lookup_mode_scalar(result, mode_idx, "electrical energy share");

    SawModeCandidate {
        mode_index: mode_idx,
        mode: mode_idx + 1,
        f_hz,
        q_m,
        v_phase_m_s,
        surface_localization,
        decay_depth_fraction,
        sagittal_share,
        sh_share,
        electrical_energy_share,
        rayleigh_score,
    }
}

fn saw_mac_overlap(grid: &SawSolidGrid, a: &[[C64; 3]], b: &[[C64; 3]]) -> f64 {
    let mut dot = C64::new(0.0, 0.0);
    let mut na = 0.0_f64;
    let mut nb = 0.0_f64;
    for (pt, (va, vb)) in grid.pts.iter().zip(a.iter().zip(b.iter())) {
        let w = pt.weight;
        dot += (va[0].conj() * vb[0] + va[1].conj() * vb[1] + va[2].conj() * vb[2]) * w;
        na += w * (va[0].norm_sqr() + va[1].norm_sqr() + va[2].norm_sqr());
        nb += w * (vb[0].norm_sqr() + vb[1].norm_sqr() + vb[2].norm_sqr());
    }
    let denom = na * nb;
    if denom > 0.0 {
        (dot.norm_sqr() / denom).clamp(0.0, 1.0)
    } else {
        0.0
    }
}

fn mode_in_saw_windows(f_hz: f64, k_opt: Option<f64>, opts: &SawOptions) -> bool {
    if f_hz <= opts.min_freq_hz || !f_hz.is_finite() {
        return false;
    }
    if let Some([flo, fhi]) = opts.f_window_hz {
        if f_hz < flo || f_hz > fhi {
            return false;
        }
    }
    if let (Some([vlo, vhi]), Some(k)) = (opts.v_window_m_s, k_opt) {
        let v = 2.0 * PI * f_hz / k;
        if v < vlo || v > vhi {
            return false;
        }
    }
    true
}

fn extract_result_disps(disc: &MixedDiscretisation, res: &SolveResult) -> Result<SolDisplacementData, Error> {
    if res.solutions.is_empty() {
        return Err(Error::invalid("SAW analysis requires a SolveResult with at least one solution"));
    }
    let mut out = Vec::with_capacity(res.solutions.len());
    for sol in &res.solutions {
        out.push(extract_saw_cell_u(disc, sol, res)?);
    }
    Ok(out)
}

fn eval_result_candidates(
    grid: &SawSolidGrid,
    res: &SolveResult,
    sol_data: &[(Vec<[C64; 3]>, LagrangeSpace, usize)],
    opts: &SawOptions,
    k_opt: Option<f64>,
) -> Vec<(SawModeCandidate, Vec<[C64; 3]>)> {
    let mut candidates = Vec::new();
    for (idx, (u_cell, space, stride)) in sol_data.iter().enumerate() {
        let Some(f_hz) = mode_freq_hz(res, idx) else {
            continue;
        };
        if !mode_in_saw_windows(f_hz, k_opt, opts) {
            continue;
        }
        let u_q = eval_mode_at_grid(grid, u_cell, *space, *stride);
        let cand = score_saw_candidate(res, (idx, f_hz), grid, &u_q, opts, k_opt);
        candidates.push((cand, u_q));
    }
    candidates
}

fn pick_best_saw_idx(cands: &[(SawModeCandidate, Vec<[C64; 3]>)], manual_mode: Option<usize>) -> Result<usize, Error> {
    if let Some(m_idx) = manual_mode {
        return cands
            .iter()
            .position(|(c, _)| c.mode_index == m_idx)
            .ok_or_else(|| Error::invalid(format!("requested SAW mode index {m_idx} was not among valid modes")));
    }
    cands
        .iter()
        .enumerate()
        .max_by(|(_, (a, _)), (_, (b, _))| a.rayleigh_score.total_cmp(&b.rayleigh_score))
        .map(|(i, _)| i)
        .ok_or_else(|| {
            Error::invalid("no SAW modes matched constraints (all modes fell below min_freq_hz or outside window)")
        })
}

fn pick_matched_short_idx(
    open_uq: &[[C64; 3]],
    grid: &SawSolidGrid,
    short_cands: &[(SawModeCandidate, Vec<[C64; 3]>)],
    manual_short: Option<usize>,
) -> Result<(usize, f64), Error> {
    if let Some(s_idx) = manual_short {
        let pos = short_cands
            .iter()
            .position(|(c, _)| c.mode_index == s_idx)
            .ok_or_else(|| Error::invalid(format!("requested short_mode_index {s_idx} not found")))?;
        let mac = saw_mac_overlap(grid, open_uq, &short_cands[pos].1);
        return Ok((pos, mac));
    }
    let mut best_pos = None;
    let mut best_comb = -1.0_f64;
    let mut best_mac = 0.0_f64;
    for (pos, (cand, u_q)) in short_cands.iter().enumerate() {
        let mac = saw_mac_overlap(grid, open_uq, u_q);
        let combined = mac * (0.4 + 0.6 * cand.rayleigh_score);
        if combined > best_comb {
            best_comb = combined;
            best_pos = Some(pos);
            best_mac = mac;
        }
    }
    let pos = best_pos.ok_or_else(|| Error::invalid("no shorted SAW modes matched constraints"))?;
    Ok((pos, best_mac))
}

fn saw_pol_share(cand: &SawModeCandidate, pol: SawPolarization) -> f64 {
    match pol {
        SawPolarization::Rayleigh => cand.sagittal_share,
        SawPolarization::Sh => cand.sh_share,
        SawPolarization::Any => 1.0,
    }
}

fn validate_single_saw_mode(cand: &SawModeCandidate, opts: &SawOptions, role: &str, warnings: &mut Vec<String>) {
    if cand.surface_localization < 0.5 {
        warnings.push(format!(
            "{role} mode {} (f = {:.4e} Hz) is weakly confined (surface_localization = {:.3} < 0.50); it may be a bulk mode",
            cand.mode, cand.f_hz, cand.surface_localization
        ));
    }
    if opts.polarization != SawPolarization::Any {
        let share = saw_pol_share(cand, opts.polarization);
        if share < 0.5 {
            warnings.push(format!(
                "{role} mode {} polarization mismatch: requested '{}' but matching share is {:.3} < 0.50 (sagittal = {:.3}, SH = {:.3})",
                cand.mode,
                opts.polarization.as_str(),
                share,
                cand.sagittal_share,
                cand.sh_share
            ));
        }
    }
}

fn demodulate_bloch_uq(grid: &SawSolidGrid, u_q: &[[C64; 3]], opts: &SawOptions, k_opt: Option<f64>) -> Vec<[C64; 3]> {
    let Some(k) = k_opt.filter(|&k| k.is_finite() && k > 0.0) else {
        return u_q.to_vec();
    };
    let (e_prop, _, _) = saw_basis_vecs(opts);
    grid.pts
        .iter()
        .zip(u_q.iter())
        .map(|(pt, u)| {
            let x_prop = pt.pos_wafer[0] * e_prop[0] + pt.pos_wafer[1] * e_prop[1] + pt.pos_wafer[2] * e_prop[2];
            let phase = k * x_prop;
            let fac = C64::new(phase.cos(), phase.sin());
            [u[0] * fac, u[1] * fac, u[2] * fac]
        })
        .collect()
}

/// Evaluates surface localization and polarization breakdown across all valid eigenmodes of a 2D/3D
/// SAW / piezoelectric unit-cell `SolveResult` and automatically picks the target Rayleigh / SH-SAW mode (`F1-3`).
pub fn analyze_saw_modes(mesh: &Mesh, result: &SolveResult, opts: &SawOptions) -> Result<SawResultReport, Error> {
    let disc = crate::resolve_result_mixed(mesh, result)?;
    let sol_data = extract_result_disps(&disc, result)?;
    let sets = [(result, sol_data)];
    let grid = prepare_saw_solid_grid(&disc, &sets, opts)?;
    let k_opt = opts.effective_k(result, None);
    let skin_depth_m = resolve_skin_depth_m(&grid, opts, k_opt);
    let mut cands = eval_result_candidates(&grid, result, &sets[0].1, opts, k_opt);
    let pick_pos = pick_best_saw_idx(&cands, opts.open_mode_index)?;
    let picked_mode = cands[pick_pos].0.clone();
    let mut warnings = Vec::new();
    validate_single_saw_mode(&picked_mode, opts, "picked", &mut warnings);
    cands.sort_by(|(a, _), (b, _)| b.rayleigh_score.total_cmp(&a.rayleigh_score));
    let candidates: Vec<SawModeCandidate> = cands.into_iter().map(|(c, _)| c).collect();
    let k_eff2_estimate = picked_mode.electrical_energy_share.filter(|&e| (0.0..1.0).contains(&e));
    let wavelength_m = k_opt.map(|k| 2.0 * PI / k);
    Ok(SawResultReport {
        surface: opts.surface.as_str().to_string(),
        polarization: opts.polarization.as_str().to_string(),
        solid_thickness_m: grid.thickness,
        skin_depth_m,
        k_rad_per_m: k_opt,
        wavelength_m,
        picked_mode,
        k_eff2_estimate,
        candidates,
        warnings,
    })
}

/// Evaluates open-circuit vs shorted-surface SAW solves on the same unit-cell mesh, automatically
/// picks the Rayleigh SAW branch via surface localization + MAC overlap, and returns $v_o, v_s, K^2$ (`F1-3`).
pub fn analyze_saw_pair(
    mesh: &Mesh,
    open_result: &SolveResult,
    short_result: &SolveResult,
    opts: &SawOptions,
) -> Result<SawPairReport, Error> {
    let disc = crate::resolve_result_mixed(mesh, open_result)?;
    let open_disp = extract_result_disps(&disc, open_result)?;
    let short_disp = extract_result_disps(&disc, short_result)?;
    let k_opt = opts.effective_k(open_result, None).or_else(|| opts.effective_k(short_result, None));
    let sets = [(open_result, open_disp), (short_result, short_disp)];
    let grid = prepare_saw_solid_grid(&disc, &sets, opts)?;
    let skin_depth_m = resolve_skin_depth_m(&grid, opts, k_opt);

    let open_cands = eval_result_candidates(&grid, open_result, &sets[0].1, opts, k_opt);
    let short_cands = eval_result_candidates(&grid, short_result, &sets[1].1, opts, k_opt);

    let (o_pos, s_pos, mac_overlap) = if opts.open_mode_index.is_none() && opts.short_mode_index.is_none() {
        // First search jointly for a physically consistent matched surface-wave pair.
        let mut best_valid: Option<(usize, usize, f64, f64)> = None;
        for (oi, (oc, ouq)) in open_cands.iter().enumerate() {
            if oc.surface_localization < 0.5 || saw_pol_share(oc, opts.polarization) < 0.5 {
                continue;
            }
            for (si, (sc, suq)) in short_cands.iter().enumerate() {
                if sc.surface_localization < 0.5
                    || saw_pol_share(sc, opts.polarization) < 0.5
                    || sc.f_hz > oc.f_hz * (1.0 + 1.0e-6)
                {
                    continue;
                }
                let mac = saw_mac_overlap(&grid, ouq, suq);
                if mac < 0.5 {
                    continue;
                }
                let score = (oc.rayleigh_score + sc.rayleigh_score) * 0.5 * (0.4 + 0.6 * mac);
                if best_valid.is_none_or(|(_, _, _, bs)| score > bs) {
                    best_valid = Some((oi, si, mac, score));
                }
            }
        }
        if let Some((oi, si, mac, _)) = best_valid {
            (oi, si, mac)
        } else {
            let oi = pick_best_saw_idx(&open_cands, None)?;
            let (si, mac) = pick_matched_short_idx(&open_cands[oi].1, &grid, &short_cands, None)?;
            (oi, si, mac)
        }
    } else {
        let oi = pick_best_saw_idx(&open_cands, opts.open_mode_index)?;
        let (si, mac) = pick_matched_short_idx(&open_cands[oi].1, &grid, &short_cands, opts.short_mode_index)?;
        (oi, si, mac)
    };

    let open_mode = open_cands[o_pos].0.clone();
    let short_mode = short_cands[s_pos].0.clone();
    let f_open_hz = open_mode.f_hz;
    let f_short_hz = short_mode.f_hz;
    let mut warnings = Vec::new();
    let mut pair_valid = true;

    validate_single_saw_mode(&open_mode, opts, "open", &mut warnings);
    validate_single_saw_mode(&short_mode, opts, "short", &mut warnings);
    if open_mode.surface_localization < 0.45 || short_mode.surface_localization < 0.45 {
        pair_valid = false;
    }
    if opts.polarization != SawPolarization::Any
        && (saw_pol_share(&open_mode, opts.polarization) < 0.5 || saw_pol_share(&short_mode, opts.polarization) < 0.5)
    {
        pair_valid = false;
    }
    if f_short_hz > f_open_hz * (1.0 + 1.0e-7) {
        warnings.push(format!(
            "shorted mode frequency ({:.6e} Hz) exceeds open mode frequency ({:.6e} Hz); branch crossing or unrelated mode pair (negative K^2 = {:.4e})",
            f_short_hz,
            f_open_hz,
            2.0 * (f_open_hz - f_short_hz) / f_open_hz
        ));
        pair_valid = false;
    }
    if mac_overlap < 0.5 {
        warnings.push(format!(
            "low open/short modal assurance criterion (MAC = {:.3} < 0.50); open and short picks may belong to different wave branches",
            mac_overlap
        ));
        if mac_overlap < 0.35 {
            pair_valid = false;
        }
    }

    let (k2_saw, k_eff2) = if pair_valid {
        (
            Some(2.0 * (f_open_hz - f_short_hz) / f_open_hz),
            Some((f_open_hz * f_open_hz - f_short_hz * f_short_hz) / (f_open_hz * f_open_hz)),
        )
    } else {
        (None, None)
    };
    let wavelength_m = k_opt.map(|k| 2.0 * PI / k);

    let mut open_sorted: Vec<SawModeCandidate> = open_cands.into_iter().map(|(c, _)| c).collect();
    open_sorted.sort_by(|a, b| b.rayleigh_score.total_cmp(&a.rayleigh_score));
    let mut short_sorted: Vec<SawModeCandidate> = short_cands.into_iter().map(|(c, _)| c).collect();
    short_sorted.sort_by(|a, b| b.rayleigh_score.total_cmp(&a.rayleigh_score));

    Ok(SawPairReport {
        surface: opts.surface.as_str().to_string(),
        polarization: opts.polarization.as_str().to_string(),
        solid_thickness_m: grid.thickness,
        skin_depth_m,
        k_rad_per_m: k_opt,
        wavelength_m,
        v_open_m_s: open_mode.v_phase_m_s,
        v_short_m_s: short_mode.v_phase_m_s,
        open_mode,
        short_mode,
        mac_overlap,
        f_open_hz,
        f_short_hz,
        k2_saw,
        k_eff2,
        pair_valid,
        open_candidates: open_sorted,
        short_candidates: short_sorted,
        warnings,
    })
}

/// Evaluates a Bloch phase-advance sweep ($\theta = kL \in (0, \pi]$) on a periodic SAW unit cell,
/// tracking the Rayleigh branch continuously across $\theta$, computing $v_{\text{phase}}, v_g, K^2(\theta)$,
/// and detecting the zone-edge Bragg stopband near $\theta = \pi$ (`F1-3`).
pub fn analyze_saw_bloch_sweep(
    mesh: &Mesh,
    sweep: &[SawBlochPointInput<'_>],
    opts: &SawOptions,
) -> Result<SawBlochSweepReport, Error> {
    if sweep.is_empty() {
        return Err(Error::invalid("analyze_saw_bloch_sweep requires at least one sweep point"));
    }
    let mut order: Vec<usize> = (0..sweep.len()).collect();
    order.sort_by(|&i, &j| sweep[i].phase_rad.total_cmp(&sweep[j].phase_rad));

    let disc = crate::resolve_result_mixed(mesh, sweep[order[0]].open_result)?;
    let mut sets: Vec<(&SolveResult, SolDisplacementData)> = Vec::new();
    for &idx in &order {
        let pt = &sweep[idx];
        sets.push((pt.open_result, extract_result_disps(&disc, pt.open_result)?));
        if let Some(sr) = pt.short_result {
            sets.push((sr, extract_result_disps(&disc, sr)?));
        }
    }
    let grid = prepare_saw_solid_grid(&disc, &sets, opts)?;

    let mut set_iter = sets.iter();
    let mut prev_uq_env: Option<Vec<[C64; 3]>> = None;
    let mut points = Vec::with_capacity(order.len());
    let mut warnings = Vec::new();
    let mut stopband_lower_hz = None;
    let mut stopband_upper_hz = None;

    for &idx in &order {
        let pt = &sweep[idx];
        let open_disp = &set_iter.next().expect("open displacement set present").1;
        let short_disp = pt.short_result.map(|_| &set_iter.next().expect("short displacement set present").1);

        let k_opt = opts.effective_k(pt.open_result, Some(pt.phase_rad));
        let open_cands = eval_result_candidates(&grid, pt.open_result, open_disp, opts, k_opt);
        if open_cands.is_empty() {
            continue;
        }

        let (o_pos, mac_prev) = if let Some(ref p_env) = prev_uq_env {
            let mut best_i = 0usize;
            let mut best_score = -1.0_f64;
            let mut best_mac = 0.0_f64;
            for (i, (c, uq)) in open_cands.iter().enumerate() {
                let u_env = demodulate_bloch_uq(&grid, uq, opts, k_opt);
                let mac = saw_mac_overlap(&grid, p_env, &u_env);
                let s = c.rayleigh_score * (0.35 + 0.65 * mac);
                if s > best_score {
                    best_score = s;
                    best_i = i;
                    best_mac = mac;
                }
            }
            (best_i, Some(best_mac))
        } else {
            (pick_best_saw_idx(&open_cands, opts.open_mode_index)?, None)
        };

        let open_mode = open_cands[o_pos].0.clone();
        let f_open_hz = open_mode.f_hz;
        let open_uq = open_cands[o_pos].1.clone();
        let open_env = demodulate_bloch_uq(&grid, &open_uq, opts, k_opt);

        // Detect Bragg standing-wave splitting near zone boundary theta ≈ pi
        if (pt.phase_rad - PI).abs() <= 0.05 * PI {
            let surface_floor = (0.45 * open_mode.rayleigh_score).max(0.20);
            let mut edge_freqs: Vec<(f64, f64)> = open_cands
                .iter()
                .filter(|(c, _)| c.rayleigh_score >= surface_floor && c.surface_localization >= 0.45)
                .map(|(c, _)| (c.rayleigh_score, c.f_hz))
                .collect();
            edge_freqs.sort_by(|a, b| b.0.total_cmp(&a.0));
            if edge_freqs.len() >= 2 {
                let fa = edge_freqs[0].1;
                let fb = edge_freqs[1].1;
                let (flo, fhi) = if fa <= fb { (fa, fb) } else { (fb, fa) };
                if (fhi - flo) > 1.0e-5 * 0.5 * (flo + fhi) {
                    stopband_lower_hz = Some(flo);
                    stopband_upper_hz = Some(fhi);
                }
            }
        }

        let (short_mode, f_short_hz, v_short_m_s, mac_open_short, k2_saw, k_eff2) =
            if let (Some(sr), Some(sd)) = (pt.short_result, short_disp) {
                let short_cands = eval_result_candidates(&grid, sr, sd, opts, k_opt);
                let (s_pos, mac) = pick_matched_short_idx(&open_uq, &grid, &short_cands, opts.short_mode_index)?;
                let sm = short_cands[s_pos].0.clone();
                let fs = sm.f_hz;
                let vs = sm.v_phase_m_s;
                if fs > f_open_hz * (1.0 + 1.0e-7) {
                    warnings.push(format!(
                        "phase {:.4} rad: shorted mode frequency ({:.6e} Hz) exceeds open mode ({:.6e} Hz)",
                        pt.phase_rad, fs, f_open_hz
                    ));
                    (Some(sm), Some(fs), vs, Some(mac), None, None)
                } else {
                    let k2 = 2.0 * (f_open_hz - fs) / f_open_hz;
                    let ke2 = (f_open_hz * f_open_hz - fs * fs) / (f_open_hz * f_open_hz);
                    (Some(sm), Some(fs), vs, Some(mac), Some(k2), Some(ke2))
                }
            } else {
                (None, None, None, None, None, None)
            };

        prev_uq_env = Some(open_env);
        let wavelength_m = k_opt.map(|k| 2.0 * PI / k);
        points.push(SawBlochPoint {
            phase_rad: pt.phase_rad,
            k_rad_per_m: k_opt,
            wavelength_m,
            v_open_m_s: open_mode.v_phase_m_s,
            open_mode,
            f_open_hz,
            v_group_m_s: None,
            mac_prev,
            short_mode,
            f_short_hz,
            v_short_m_s,
            mac_open_short,
            k2_saw,
            k_eff2,
        });
    }

    if points.is_empty() {
        return Err(Error::invalid("analyze_saw_bloch_sweep found no valid SAW modes across sweep points"));
    }

    if let Some(pitch) = opts.period_m {
        let n = points.len();
        if n >= 2 {
            for i in 0..n {
                let (i0, i1) = if i == 0 {
                    (0, 1)
                } else if i + 1 == n {
                    (n - 2, n - 1)
                } else {
                    (i - 1, i + 1)
                };
                let dth = points[i1].phase_rad - points[i0].phase_rad;
                if dth.abs() > 1.0e-12 {
                    let df = points[i1].f_open_hz - points[i0].f_open_hz;
                    points[i].v_group_m_s = Some(2.0 * PI * pitch * df / dth);
                }
            }
        }
    }

    let k2_vals: Vec<f64> = points.iter().filter_map(|p| p.k2_saw).collect();
    let mean_k2_saw = (!k2_vals.is_empty()).then(|| k2_vals.iter().sum::<f64>() / (k2_vals.len() as f64));
    let max_k2_saw = k2_vals.iter().copied().reduce(f64::max);
    let stopband_width_hz = stopband_lower_hz.zip(stopband_upper_hz).map(|(lo, hi)| hi - lo);
    let stopband_center_hz = stopband_lower_hz.zip(stopband_upper_hz).map(|(lo, hi)| 0.5 * (lo + hi));
    let stopband_rel_width = stopband_width_hz.zip(stopband_center_hz).and_then(|(w, c)| (c > 0.0).then_some(w / c));

    Ok(SawBlochSweepReport {
        surface: opts.surface.as_str().to_string(),
        polarization: opts.polarization.as_str().to_string(),
        period_m: opts.period_m,
        solid_thickness_m: grid.thickness,
        points,
        mean_k2_saw,
        max_k2_saw,
        stopband_lower_hz,
        stopband_upper_hz,
        stopband_width_hz,
        stopband_center_hz,
        stopband_rel_width,
        warnings,
    })
}

/// JSON dispatcher for SAW mode picking, open/short $K^2$, and Bloch phase-advance sweeps (`F1-3`).
pub fn saw_with_params(mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
    let opts = SawOptions::from_params(params)?;
    let obj = params.as_object();

    if let Some(arr) = obj.and_then(|o| o.get("bloch_sweep").and_then(Value::as_array)) {
        if arr.is_empty() {
            return Err(Error::invalid("parameter 'bloch_sweep' must not be empty"));
        }
        let mut owned: Vec<(f64, SolveResult, Option<SolveResult>)> = Vec::with_capacity(arr.len());
        for (i, item) in arr.iter().enumerate() {
            let item_obj =
                item.as_object().ok_or_else(|| Error::invalid(format!("bloch_sweep[{i}] must be a JSON object")))?;
            let phase_rad = item_obj
                .get("phase_rad")
                .or_else(|| item_obj.get("bloch_phase_rad"))
                .and_then(Value::as_f64)
                .filter(|x| x.is_finite() && *x >= 0.0)
                .ok_or_else(|| Error::invalid(format!("bloch_sweep[{i}].phase_rad must be non-negative and finite")))?;
            let open_val = item_obj
                .get("open_result")
                .or_else(|| item_obj.get("result"))
                .ok_or_else(|| Error::invalid(format!("bloch_sweep[{i}] requires 'open_result' or 'result'")))?;
            let open_res: SolveResult = serde_json::from_value(open_val.clone())
                .map_err(|e| Error::invalid(format!("invalid bloch_sweep[{i}].open_result: {e}")))?;
            let short_res = match item_obj
                .get("short_result")
                .or_else(|| item_obj.get("shorted_result"))
                .filter(|v| !v.is_null())
            {
                Some(sv) => Some(
                    serde_json::from_value(sv.clone())
                        .map_err(|e| Error::invalid(format!("invalid bloch_sweep[{i}].short_result: {e}")))?,
                ),
                None => None,
            };
            owned.push((phase_rad, open_res, short_res));
        }
        let inputs: Vec<SawBlochPointInput<'_>> = owned
            .iter()
            .map(|(ph, o, s)| SawBlochPointInput { phase_rad: *ph, open_result: o, short_result: s.as_ref() })
            .collect();
        return Ok(analyze_saw_bloch_sweep(mesh, &inputs, &opts)?.to_json());
    }

    if let Some(open_arr) = obj.and_then(|o| o.get("open_sweep").and_then(Value::as_array)) {
        if open_arr.is_empty() {
            return Err(Error::invalid("parameter 'open_sweep' must not be empty"));
        }
        let parse_sweep_item = |item: &Value, label: &str| -> Result<(f64, SolveResult), Error> {
            let io = item.as_object().ok_or_else(|| Error::invalid(format!("{label} entries must be objects")))?;
            let ph = io
                .get("phase_rad")
                .or_else(|| io.get("bloch_phase_rad"))
                .and_then(Value::as_f64)
                .filter(|x| x.is_finite() && *x >= 0.0)
                .ok_or_else(|| Error::invalid(format!("{label}.phase_rad must be non-negative and finite")))?;
            let rv = io
                .get("result")
                .or_else(|| io.get("open_result"))
                .or_else(|| io.get("short_result"))
                .ok_or_else(|| Error::invalid(format!("{label} requires 'result'")))?;
            let r: SolveResult = serde_json::from_value(rv.clone())
                .map_err(|e| Error::invalid(format!("invalid {label}.result: {e}")))?;
            Ok((ph, r))
        };
        let open_items: Vec<(f64, SolveResult)> = open_arr
            .iter()
            .enumerate()
            .map(|(i, v)| parse_sweep_item(v, &format!("open_sweep[{i}]")))
            .collect::<Result<_, _>>()?;
        let short_items: Vec<(f64, SolveResult)> =
            match obj.and_then(|o| o.get("short_sweep").and_then(Value::as_array)) {
                Some(sa) => sa
                    .iter()
                    .enumerate()
                    .map(|(i, v)| parse_sweep_item(v, &format!("short_sweep[{i}]")))
                    .collect::<Result<_, _>>()?,
                None => Vec::new(),
            };
        let inputs: Vec<SawBlochPointInput<'_>> = open_items
            .iter()
            .map(|(ph, ores)| {
                let matched_short = short_items
                    .iter()
                    .find(|(sph, _)| (*sph - *ph).abs() <= 1.0e-6 * ph.abs().max(1.0))
                    .map(|(_, sr)| sr);
                SawBlochPointInput { phase_rad: *ph, open_result: ores, short_result: matched_short }
            })
            .collect();
        return Ok(analyze_saw_bloch_sweep(mesh, &inputs, &opts)?.to_json());
    }

    let open_override: Option<SolveResult> = match obj.and_then(|o| o.get("open_result")).filter(|v| !v.is_null()) {
        Some(v) => Some(
            serde_json::from_value(v.clone())
                .map_err(|e| Error::invalid(format!("invalid 'open_result' in params: {e}")))?,
        ),
        None => None,
    };
    let short_opt: Option<SolveResult> =
        match obj.and_then(|o| o.get("shorted_result").or_else(|| o.get("short_result"))).filter(|v| !v.is_null()) {
            Some(v) => Some(
                serde_json::from_value(v.clone())
                    .map_err(|e| Error::invalid(format!("invalid 'shorted_result' in params: {e}")))?,
            ),
            None => None,
        };
    let open_ref = open_override.as_ref().unwrap_or(result);
    if let Some(ref short_res) = short_opt {
        return Ok(analyze_saw_pair(mesh, open_ref, short_res, &opts)?.to_json());
    }
    Ok(analyze_saw_modes(mesh, open_ref, &opts)?.to_json())
}

/// SAW / Bloch periodic-cell surface-localization and open/short $K^2$ analysis behind [`Analysis`] (`id: "saw"`).
pub struct SawAnalysis;

impl Analysis for SawAnalysis {
    fn id(&self) -> &'static str {
        "saw"
    }

    fn name(&self) -> &'static str {
        "Surface acoustic wave (SAW) & Bloch dispersion analysis"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        saw_applies(result)
    }

    fn run(&self, mesh: &Mesh, result: &SolveResult) -> Result<Value, Error> {
        saw_with_params(mesh, result, &Value::Null)
    }

    fn run_with_params(&self, mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        saw_with_params(mesh, result, params)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::mesh::cells::CellMesh;
    use nyx_physics::{CellField, Scalar};

    fn synthetic_mbvd_result(freqs_hz: &[f64], c0: f64, r0: f64, rs: f64, cm: f64, lm: f64, rm: f64) -> SolveResult {
        let mut y_mat = Vec::with_capacity(freqs_hz.len());
        let mut z_mat = Vec::with_capacity(freqs_hz.len());
        let mut s_mat = Vec::with_capacity(freqs_hz.len());
        for &f in freqs_hz {
            let y = mbvd_admittance(2.0 * PI * f, c0, r0, rs, cm, lm, rm);
            let z = C64::ONE / y;
            let s = gamma_of(y, 50.0);
            y_mat.push(vec![vec![[y.re, y.im]]]);
            z_mat.push(vec![vec![[z.re, z.im]]]);
            s_mat.push(vec![vec![[s.re, s.im]]]);
        }
        let drv = DrivenPortData {
            ports: vec!["top".into()],
            freqs_hz: freqs_hz.to_vec(),
            y_matrix: y_mat,
            z_matrix: z_mat,
            s_matrix: s_mat,
            z0_ohm: vec![vec![[50.0, 0.0]]; freqs_hz.len()],
            hdm_solves: freqs_hz.len(),
            rom_dim: 0,
            anchor_freqs_hz: vec![],
            max_residual: 0.0,
        };
        SolveResult {
            physics: "sms".into(),
            study: "driven".into(),
            scalars: vec![drv.scalar(), ("C_0 (F)".into(), Scalar::Num(c0))],
            ..Default::default()
        }
    }

    #[test]
    fn fits_six_parameter_larson_mbvd_and_extracts_q_to_under_1pct() {
        let (c0, r0, rs, cm, lm, rm): (f64, f64, f64, f64, f64, f64) = (1.5e-12, 0.4, 1.2, 9.0e-14, 3.2e-6, 2.5);
        let fs_true = 1.0 / (2.0 * PI * (lm * cm).sqrt());
        let fp_true = fs_true * (1.0 + cm / c0).sqrt();
        let n_pts = 401usize;
        let f_lo = 0.96 * fs_true;
        let f_hi = 1.04 * fp_true;
        let freqs: Vec<f64> = (0..n_pts).map(|k| f_lo + (f_hi - f_lo) * (k as f64) / ((n_pts - 1) as f64)).collect();
        let res = synthetic_mbvd_result(&freqs, c0, r0, rs, cm, lm, rm);
        assert!(PiezoResonatorAnalysis.applies_to(&res));

        let rep = piezo_resonator_with_params(&res, &Value::Null).unwrap();
        assert!((rep.f_s_hz / fs_true - 1.0).abs() < 1e-4, "fs: {} vs {fs_true}", rep.f_s_hz);
        assert!((rep.f_p_hz / fp_true - 1.0).abs() < 1e-4, "fp: {} vs {fp_true}", rep.f_p_hz);
        assert!((rep.c0_f / c0 - 1.0).abs() < 5e-3, "c0: {} vs {c0}", rep.c0_f);
        assert!((rep.cm_f / cm - 1.0).abs() < 5e-3, "cm: {} vs {cm}", rep.cm_f);
        assert!((rep.lm_h / lm - 1.0).abs() < 5e-3, "lm: {} vs {lm}", rep.lm_h);
        assert!((rep.rm_ohm / rm - 1.0).abs() < 1e-2, "rm: {} vs {rm}", rep.rm_ohm);
        assert!((rep.r_s_ohm / rs - 1.0).abs() < 1e-2, "rs: {} vs {rs}", rep.r_s_ohm);
        assert!((rep.r0_ohm / r0 - 1.0).abs() < 1e-2, "r0: {} vs {r0}", rep.r0_ohm);
        assert!(rep.fit_residual < 1e-4, "residual {}", rep.fit_residual);
        assert!(rep.q_s.is_some() && rep.q_p.is_some() && rep.fom.is_some());
    }

    #[test]
    fn lossless_resonator_returns_null_q_and_bounded_gamma_fit() {
        let (c0, cm, lm): (f64, f64, f64) = (2.0e-12, 1.0e-13, 2.5e-6);
        let fs_true = 1.0 / (2.0 * PI * (lm * cm).sqrt());
        let fp_true = fs_true * (1.0 + cm / c0).sqrt();
        let freqs: Vec<f64> =
            (0..121).map(|k| 0.94 * fs_true + (1.06 * fp_true - 0.94 * fs_true) * (k as f64) / 120.0).collect();
        let res = synthetic_mbvd_result(&freqs, c0, 0.0, 0.0, cm, lm, 0.0);
        let rep = piezo_resonator_with_params(&res, &json!({ "fix_r_s_ohm": 0.0 })).unwrap();
        assert!(rep.q_s.is_none() && rep.q_p.is_none(), "expected null Q for lossless resonator");
        assert!((rep.f_s_hz / fs_true - 1.0).abs() < 1e-3);
        assert!((rep.f_p_hz / fp_true - 1.0).abs() < 1e-3);
        assert!(rep.fit_residual < 1e-4);
    }

    #[test]
    fn two_port_schur_terminations_short_open_and_load() {
        // Two-port capacitively coupled resonator (physical C_c = 0.25 pF coupling + C_2 = 0.8 pF shunt at port 2)
        let (c0, cm, lm, rm): (f64, f64, f64, f64) = (1.0e-12, 8.0e-14, 3.0e-6, 1.5);
        let fs = 1.0 / (2.0 * PI * (lm * cm).sqrt());
        let freqs: Vec<f64> = (0..101).map(|k| 0.92 * fs + 0.16 * fs * (k as f64) / 100.0).collect();
        let (cc, c2): (f64, f64) = (0.25e-12, 0.8e-12);
        let mut y_mat = Vec::new();
        let mut z_mat = Vec::new();
        for &f in &freqs {
            let w = 2.0 * PI * f;
            let y_coup = C64::new(0.0, w * cc);
            let y1 = mbvd_admittance(w, c0, 0.0, 0.0, cm, lm, rm) + y_coup;
            let y2 = C64::new(0.0, w * c2) + y_coup;
            let row0 = vec![[y1.re, y1.im], [-y_coup.re, -y_coup.im]];
            let row1 = vec![[-y_coup.re, -y_coup.im], [y2.re, y2.im]];
            y_mat.push(vec![row0, row1]);
            z_mat.push(vec![vec![[0.0, 0.0]; 2]; 2]);
        }
        let drv = DrivenPortData {
            ports: vec!["p1".into(), "p2".into()],
            freqs_hz: freqs,
            y_matrix: y_mat,
            z_matrix: z_mat,
            s_matrix: vec![],
            z0_ohm: vec![],
            hdm_solves: 101,
            rom_dim: 0,
            anchor_freqs_hz: vec![],
            max_residual: 0.0,
        };
        let res = SolveResult {
            physics: "sms".into(),
            study: "driven".into(),
            scalars: vec![drv.scalar()],
            ..Default::default()
        };
        let r_short =
            piezo_resonator_with_params(&res, &json!({ "port": "p1", "terminations": { "p2": 0.0 } })).unwrap();
        let r_load =
            piezo_resonator_with_params(&res, &json!({ "port": "p1", "terminations": { "p2": 50.0 } })).unwrap();
        let r_open =
            piezo_resonator_with_params(&res, &json!({ "port": "p1", "terminations": { "p2": "open" } })).unwrap();
        assert!(r_short.fit_residual < 1e-3 && r_load.fit_residual < 1e-3 && r_open.fit_residual < 1e-3);
        // Short vs open alters input shunt capacitance across y_coup -> different antiresonance frequency fp
        assert!((r_short.f_p_hz - r_open.f_p_hz).abs() > 1e-4 * r_short.f_p_hz);
    }

    #[test]
    fn o5_6_eigenfrequency_piezo_extracts_keff2_from_energy_share_or_fp() {
        use nyx_physics::{ModeScalarMeta, Solution};
        // 1. Coupled eigenfrequency with Rayleigh electrical energy share = k_eff^2 = 0.065 (e.g. AlScN FBAR)
        let f_s_true = 2.45e9_f64;
        let k2_true = 0.065_f64;
        let f_p_true = f_s_true / (1.0 - k2_true).sqrt();
        let res_eig = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            solutions: vec![
                Solution {
                    label: "mode 1".into(),
                    value: Some(f_s_true),
                    eigenvalue: Some([f_s_true, 1.225e6]), // Q = f_s / (2 |f_im|) = 1000
                    ..Default::default()
                },
                Solution {
                    label: "mode 2 (open)".into(),
                    value: Some(f_p_true),
                    eigenvalue: Some([f_p_true, 0.0]),
                    ..Default::default()
                },
            ],
            scalars: vec![
                ("electrical energy share 1".into(), Scalar::Num(k2_true)),
                ("mechanical energy share 1".into(), Scalar::Num(1.0 - k2_true)),
                ("electrical energy share 2".into(), Scalar::Num(0.02)),
                ("mechanical energy share 2".into(), Scalar::Num(0.98)),
            ],
            mode_scalars: vec![
                ModeScalarMeta {
                    name: "electrical energy share 1".into(),
                    base: "electrical energy share".into(),
                    unit: "".into(),
                    mode_index: Some(0),
                },
                ModeScalarMeta {
                    name: "electrical energy share 2".into(),
                    base: "electrical energy share".into(),
                    unit: "".into(),
                    mode_index: Some(1),
                },
            ],
            ..Default::default()
        };
        assert!(PiezoResonatorAnalysis.applies_to(&res_eig));

        let rep_share = piezo_resonator_with_params(&res_eig, &json!({ "c0_f": 1.2e-12 })).unwrap();
        assert!((rep_share.k_eff2 - k2_true).abs() < 1e-12);
        assert!((rep_share.f_s_hz - f_s_true).abs() < 1.0);
        assert!((rep_share.f_p_hz - f_p_true).abs() / f_p_true < 1e-12);
        assert!((rep_share.k_t2_ieee - compute_kt2_ieee(f_s_true, f_p_true)).abs() < 1e-12);
        assert!((rep_share.q_m.unwrap() - 1000.0).abs() < 1e-9);
        assert_eq!(rep_share.additional_modes.len(), 1);

        // 2. Explicit f_p_hz or antiresonant_mode pair recovers exact (f_p^2 - f_s^2)/f_p^2
        let rep_fp = piezo_resonator_with_params(&res_eig, &json!({ "f_p_hz": f_p_true })).unwrap();
        let rep_pair = piezo_resonator_with_params(&res_eig, &json!({ "antiresonant_mode": 1 })).unwrap();
        assert!((rep_fp.k_eff2 - k2_true).abs() < 1e-12);
        assert!((rep_pair.k_eff2 - k2_true).abs() < 1e-12);
    }

    fn build_saw_test_mesh(pitch: f64, thickness: f64, nx: usize, ny: usize) -> (CellMesh<2>, MixedDiscretisation) {
        let mut cm = CellMesh::<2>::new();
        // Bottom PML [-0.2*H, 0] (dom 3), solid substrate [0, H] subdivided into ny layers (dom 1), vacuum [H, 1.2*H] (dom 2)
        let mut z_levels = Vec::with_capacity(ny + 3);
        z_levels.push(-0.2 * thickness);
        for j in 0..=ny {
            z_levels.push(thickness * (j as f64) / (ny as f64));
        }
        z_levels.push(1.2 * thickness);
        let row_stride = nx + 1;
        for &z in &z_levels {
            for ix in 0..=nx {
                cm.points.push([pitch * (ix as f64) / (nx as f64), z]);
            }
        }
        for row in 0..(z_levels.len() - 1) {
            let dom = if row == 0 {
                3
            } else if row + 2 == z_levels.len() {
                2
            } else {
                1
            };
            for ix in 0..nx {
                let p0 = (row * row_stride + ix) as u32;
                let p1 = p0 + 1;
                let p2 = ((row + 1) * row_stride + ix) as u32;
                let p3 = p2 + 1;
                cm.push_cell(CellType::Quad, &[p0, p1, p3, p2], dom);
            }
        }
        let disc = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        (cm, disc)
    }

    fn make_saw_mode(
        disc: &MixedDiscretisation,
        thickness: f64,
        f_hz: f64,
        phase_rad: f64,
        kind: &str,
        k_alpha: f64,
    ) -> Solution {
        let nc = disc.n_cells();
        let stride = disc.max_lagrange_nloc(LagrangeSpace::Order1);
        let mut ux_re = vec![0.0; nc * stride];
        let mut ux_im = vec![0.0; nc * stride];
        let mut uy_re = vec![0.0; nc * stride];
        let mut uz_re = vec![0.0; nc * stride];
        let mut uz_im = vec![0.0; nc * stride];
        let pitch = 4.0e-6_f64;
        for ci in 0..nc {
            if disc.cell_labels[ci] != 1 {
                continue;
            }
            for (a, &vi) in disc.cell(ci).iter().enumerate() {
                let pt = disc.point(vi as usize);
                let x = pt[0];
                let depth = (thickness - pt[1]).max(0.0);
                let decay = (-k_alpha * depth / thickness).exp();
                let phi = phase_rad * (x / pitch);
                let (cph, sph) = (phi.cos(), phi.sin());
                match kind {
                    "bulk" => {
                        ux_re[ci * stride + a] = cph;
                        ux_im[ci * stride + a] = sph;
                    }
                    "sh" => {
                        uy_re[ci * stride + a] = decay * cph;
                    }
                    "rayleigh_cos" => {
                        let a_x = (std::f64::consts::PI * x / pitch).cos();
                        ux_re[ci * stride + a] = decay * a_x;
                        uz_re[ci * stride + a] = 1.2 * decay * a_x;
                    }
                    "rayleigh_sin" => {
                        let a_x = (std::f64::consts::PI * x / pitch).sin();
                        ux_re[ci * stride + a] = decay * a_x;
                        uz_re[ci * stride + a] = 1.2 * decay * a_x;
                    }
                    _ => {
                        // Rayleigh traveling Bloch wave u_z 90 deg out of phase with u_x
                        ux_re[ci * stride + a] = decay * cph;
                        ux_im[ci * stride + a] = decay * sph;
                        uz_re[ci * stride + a] = -1.2 * decay * sph;
                        uz_im[ci * stride + a] = 1.2 * decay * cph;
                    }
                }
            }
        }
        Solution {
            label: format!("{kind} @ {:.3e}", f_hz),
            value: Some(f_hz),
            eigenvalue: Some([f_hz, 0.0]),
            cell_fields: vec![
                CellField {
                    name: "ux".into(),
                    unit: "m".into(),
                    nloc: stride,
                    re: ux_re,
                    im: ux_im,
                    sample_order: Some(1),
                },
                CellField {
                    name: "uy".into(),
                    unit: "m".into(),
                    nloc: stride,
                    re: uy_re,
                    im: vec![],
                    sample_order: Some(1),
                },
                CellField {
                    name: "uz".into(),
                    unit: "m".into(),
                    nloc: stride,
                    re: uz_re,
                    im: uz_im,
                    sample_order: Some(1),
                },
            ],
            ..Default::default()
        }
    }

    #[test]
    fn f1_3_saw_auto_picks_rayleigh_extracts_open_short_k2_and_bloch_stopband() {
        let pitch = 4.0e-6;
        let thickness = 16.0e-6;
        let (cm, disc) = build_saw_test_mesh(pitch, thickness, 4, 8);
        let mesh = Mesh::D2(cm);

        let f_open = 500.0e6;
        let f_short = f_open * 0.975; // K^2 = 2 * 0.025 = 0.05 (e.g. LiNbO3)
        let ff = FieldFrame { lateral: 0, normal: 2, propagation: 1, left_handed: false, outside: vec![3] };

        // Open result puts bulk at mode 0, SH-SAW at mode 1, and Rayleigh SAW at mode 2
        let open_res = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            dim: 2,
            order: 1,
            scalars: vec![ff.scalar(), ("electrical energy share 3".into(), Scalar::Num(0.05))],
            solutions: vec![
                make_saw_mode(&disc, thickness, 620.0e6, 0.5 * PI, "bulk", 0.0),
                make_saw_mode(&disc, thickness, 540.0e6, 0.5 * PI, "sh", 8.0),
                make_saw_mode(&disc, thickness, f_open, 0.5 * PI, "rayleigh", 8.0),
            ],
            ..Default::default()
        };
        // Short result swaps mode order so Rayleigh SAW sits at mode 0!
        let short_res = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            dim: 2,
            order: 1,
            scalars: vec![ff.scalar()],
            solutions: vec![
                make_saw_mode(&disc, thickness, f_short, 0.5 * PI, "rayleigh", 8.0),
                make_saw_mode(&disc, thickness, 620.0e6, 0.5 * PI, "bulk", 0.0),
            ],
            ..Default::default()
        };

        assert!(SawAnalysis.applies_to(&open_res));
        assert!(SawAnalysis.applies_to(&short_res));

        let opts = SawOptions { period_m: Some(pitch), phase_rad: Some(0.5 * PI), ..Default::default() };
        let pair = analyze_saw_pair(&mesh, &open_res, &short_res, &opts).unwrap();
        assert_eq!(pair.open_mode.mode_index, 2, "must skip bulk/SH and pick Rayleigh mode 2");
        assert_eq!(pair.short_mode.mode_index, 0, "must match swapped shorted Rayleigh mode 0 via MAC");
        assert!(pair.mac_overlap > 0.99);
        assert!(pair.open_mode.surface_localization > 0.90);
        assert!(pair.open_mode.decay_depth_fraction < 0.20);
        assert!(pair.open_mode.sagittal_share > 0.99);
        assert!(pair.pair_valid);
        assert!((pair.k2_saw.unwrap() - 0.05).abs() < 1e-12);
        let k_expected = (0.5 * PI) / pitch;
        assert!((pair.v_open_m_s.unwrap() - 2.0 * PI * f_open / k_expected).abs() < 1e-3);

        // SH polarization mode selection picks SH mode 1 instead of Rayleigh mode 2
        let sh_only =
            analyze_saw_modes(&mesh, &open_res, &SawOptions { polarization: SawPolarization::Sh, ..opts.clone() })
                .unwrap();
        assert_eq!(sh_only.picked_mode.mode_index, 1);
        assert!(sh_only.picked_mode.sh_share > 0.99);

        // Bloch phase-advance sweep from pi/4 to zone-edge pi with Bragg standing-wave stopband
        let v_r = 4000.0_f64;
        let f_edge_lo = 0.98 * (v_r * 0.5 / pitch);
        let f_edge_hi = 1.02 * (v_r * 0.5 / pitch);
        let mk_pt = |ph: f64, open_r: bool| -> (SolveResult, SolveResult) {
            let f_base = v_r * ph / (2.0 * PI * pitch);
            let o = SolveResult {
                physics: "sms".into(),
                study: "eigenfrequency".into(),
                dim: 2,
                order: 1,
                scalars: vec![ff.scalar()],
                solutions: if open_r {
                    vec![
                        make_saw_mode(&disc, thickness, f_base * 1.35, ph, "bulk", 0.0),
                        make_saw_mode(&disc, thickness, f_base, ph, "rayleigh", 8.0),
                    ]
                } else {
                    vec![
                        make_saw_mode(&disc, thickness, 680.0e6, ph, "bulk", 0.0),
                        make_saw_mode(&disc, thickness, f_edge_lo, ph, "rayleigh_cos", 8.0),
                        make_saw_mode(&disc, thickness, f_edge_hi, ph, "rayleigh_sin", 8.0),
                    ]
                },
                ..Default::default()
            };
            let s = SolveResult {
                physics: "sms".into(),
                study: "eigenfrequency".into(),
                dim: 2,
                order: 1,
                scalars: vec![ff.scalar()],
                solutions: if open_r {
                    vec![make_saw_mode(&disc, thickness, f_base * 0.975, ph, "rayleigh", 8.0)]
                } else {
                    vec![
                        make_saw_mode(&disc, thickness, f_edge_lo * 0.975, ph, "rayleigh_cos", 8.0),
                        make_saw_mode(&disc, thickness, f_edge_hi * 0.975, ph, "rayleigh_sin", 8.0),
                    ]
                },
                ..Default::default()
            };
            (o, s)
        };
        let (o1, s1) = mk_pt(0.25 * PI, true);
        let (o2, s2) = mk_pt(0.50 * PI, true);
        let (o3, s3) = mk_pt(0.75 * PI, true);
        let (o4, s4) = mk_pt(PI, false);

        let sweep_in = [
            SawBlochPointInput { phase_rad: 0.25 * PI, open_result: &o1, short_result: Some(&s1) },
            SawBlochPointInput { phase_rad: 0.50 * PI, open_result: &o2, short_result: Some(&s2) },
            SawBlochPointInput { phase_rad: 0.75 * PI, open_result: &o3, short_result: Some(&s3) },
            SawBlochPointInput { phase_rad: PI, open_result: &o4, short_result: Some(&s4) },
        ];
        let sweep =
            analyze_saw_bloch_sweep(&mesh, &sweep_in, &SawOptions { period_m: Some(pitch), ..Default::default() })
                .unwrap();
        assert_eq!(sweep.points.len(), 4);
        assert!((sweep.mean_k2_saw.unwrap() - 0.05).abs() < 1e-12);
        assert!((sweep.points[1].v_open_m_s.unwrap() - v_r).abs() < 1e-3);
        assert!((sweep.points[1].v_group_m_s.unwrap() - v_r).abs() < 1e-3);
        assert!((sweep.stopband_lower_hz.unwrap() - f_edge_lo).abs() < 1.0);
        assert!((sweep.stopband_upper_hz.unwrap() - f_edge_hi).abs() < 1.0);
        assert!((sweep.stopband_width_hz.unwrap() - (f_edge_hi - f_edge_lo)).abs() < 1.0);

        // Verify PiezoResonatorAnalysis::run_with_params dispatches seamlessly to SAW pair mode
        let json_pair = PiezoResonatorAnalysis
            .run_with_params(
                &mesh,
                &open_res,
                &json!({ "mode": "saw", "shorted_result": short_res, "period_m": pitch, "phase_rad": 0.5 * PI }),
            )
            .unwrap();
        assert_eq!(json_pair["pair"].as_bool(), Some(true));
        assert!((json_pair["k2_saw"].as_f64().unwrap() - 0.05).abs() < 1e-12);
    }
}
