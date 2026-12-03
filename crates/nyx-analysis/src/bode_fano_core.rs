// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Bode (1945) & Fano (1950) broadband impedance matching limits, finite-order-`N` Chebyshev
//! matching penalties, Purcell-filter / JPA gain-bandwidth bounds, and `DrivenPortData` / explicit
//! RLC load adapters shared cleanly across multi-physics network analysis and cQED design.

use nyx_physics::{DrivenPortData, Error};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Request parameters for Bode–Fano broadband matching and Purcell/JPA feasibility bounds.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BodeFanoRequest {
    /// Port index of `CircuitRom` or `DrivenPortData` (default `0`).
    #[serde(default)]
    pub port_index: usize,
    /// Center passband frequency `f_0` (Hz, default `7.0e9`).
    #[serde(default = "default_center_freq")]
    pub center_freq_hz: f64,
    /// Target passband width `Delta f` (Hz, default `200.0e6`).
    #[serde(default = "default_bandwidth")]
    pub bandwidth_hz: f64,
    /// Order `N >= 1` of finite Chebyshev ladder matching network (default `3`).
    #[serde(default = "default_matching_order")]
    pub matching_order_n: usize,
    /// Optional explicit load resistance `R` (Ohm) overriding ROM/port estimate.
    #[serde(default)]
    pub load_r_ohm: Option<f64>,
    /// Optional explicit parallel capacitance `C` (F) overriding ROM/port estimate.
    #[serde(default)]
    pub load_c_f: Option<f64>,
    /// Optional explicit series inductance `L_1` (H) for two-pole Fano (1950) Eqs. (27)-(28) refinement.
    #[serde(default)]
    pub load_l_series_h: Option<f64>,
    /// Optional desired reflection ceiling `20*log10(|Gamma|_max)` (dB, e.g. `-20.0`).
    #[serde(default)]
    pub target_reflection_db: Option<f64>,
    /// Optional readout / qubit frequencies for Purcell stopband suppression bound across detuning.
    #[serde(default)]
    pub qubit_freq_hz: Option<f64>,
    /// Optional JPA target power gain (dB) to report gain-bandwidth saturation ceiling.
    #[serde(default)]
    pub jpa_target_gain_db: Option<f64>,
}

fn default_center_freq() -> f64 {
    7.0e9
}
fn default_bandwidth() -> f64 {
    200.0e6
}
fn default_matching_order() -> usize {
    3
}

impl Default for BodeFanoRequest {
    fn default() -> Self {
        Self {
            port_index: 0,
            center_freq_hz: default_center_freq(),
            bandwidth_hz: default_bandwidth(),
            matching_order_n: default_matching_order(),
            load_r_ohm: None,
            load_c_f: None,
            load_l_series_h: None,
            target_reflection_db: Some(-20.0),
            qubit_freq_hz: None,
            jpa_target_gain_db: None,
        }
    }
}

/// Fano (1950) matching feasibility and Herglotz–Nevanlinna sum-rule diagnostic report.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BodeFanoReport {
    pub load_r_ohm: f64,
    pub load_c_f: f64,
    pub load_l_series_h: Option<f64>,
    pub center_freq_hz: f64,
    pub bandwidth_hz: f64,
    pub matching_order_n: usize,
    /// Load decrement `delta = 1 / (2*pi * bandwidth_hz * R * C)`.
    pub decrement_delta: f64,
    /// Ideal infinite-order Bode–Fano minimum reflection `|Gamma|_ideal = exp(-pi * delta)`.
    pub ideal_min_reflection: f64,
    pub ideal_min_reflection_db: f64,
    /// Two-pole Fano (1950) Eqs. (27)-(28) tightened minimum reflection when `load_l_series_h` is present.
    pub two_pole_min_reflection: Option<f64>,
    /// Exact finite-order-`N` Chebyshev equal-ripple minimum reflection `|Gamma|_N >= |Gamma|_ideal`.
    pub finite_order_min_reflection: f64,
    pub finite_order_min_reflection_db: f64,
    /// Maximum passband bandwidth (Hz) achievable for `target_reflection_db` at infinite order.
    pub max_feasible_bandwidth_hz: Option<f64>,
    pub target_is_physically_feasible: Option<bool>,
    /// Estimated Purcell filter minimum stopband suppression penalty / tradeoff factor at `qubit_freq_hz`.
    pub purcell_suppression_db: Option<f64>,
    /// Maximum JPA 3-dB bandwidth (Hz) allowed for `jpa_target_gain_db` at the given `(R, C)` load.
    pub max_jpa_bandwidth_hz: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub herglotz: Option<HerglotzSumRuleReport>,
}

/// Herglotz–Nevanlinna causality and Foster reactance-slope sum-rule verification for a 1-port ROM.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HerglotzSumRuleReport {
    pub port_name: String,
    pub c_high_freq_f: f64,
    pub l_low_freq_h: f64,
    pub foster_residue_sum_rule_rel_err: f64,
    pub min_real_z_ohm: f64,
    pub min_reactance_slope_excess_ohm_per_rad_s: f64,
    pub is_causal_passive: bool,
}

/// Computes exact finite-order-`N` Fano–Chebyshev optimal reflection ceiling `|Gamma|_max`
/// for single-pole RC/RL load decrement `delta = 1 / (w_c * R * C)` by minimizing
/// `cosh(n*a) / cosh(n * asinh(sinh(a) + 2*delta*sin(pi/(2n))))` over `a >= 0`.
pub fn finite_order_chebyshev_reflection(delta: f64, order_n: usize) -> f64 {
    if delta <= 0.0 || !delta.is_finite() {
        return 1.0;
    }
    let n = order_n.max(1);
    let nf = n as f64;
    let s_ang = (PI / (2.0 * nf)).sin();
    let obj = |a: f64| -> f64 {
        let b = (a.sinh() + 2.0 * delta * s_ang).asinh();
        let num = nf * a;
        let den = nf * b;
        // Stable evaluation for large n*a: cosh(x)/cosh(y) ~ exp(x - y) * (1 + e^{-2x})/(1 + e^{-2y})
        if num > 30.0 {
            let corr = (1.0 + (-2.0 * num).exp()) / (1.0 + (-2.0 * den).exp());
            (num - den).exp() * corr
        } else {
            num.cosh() / den.cosh()
        }
    };
    let mut lo = 0.0_f64;
    let mut hi = 6.0_f64;
    let gr = 0.5 * (5.0_f64.sqrt() - 1.0);
    for _ in 0..90 {
        let x1 = hi - gr * (hi - lo);
        let x2 = lo + gr * (hi - lo);
        if obj(x1) < obj(x2) {
            hi = x2;
        } else {
            lo = x1;
        }
    }
    obj(0.5 * (lo + hi)).clamp(0.0, 1.0)
}

/// Solves Fano (1950) Eqs. (27)–(28) for a two-element reactive load (`N' = 2` zero at infinity):
/// `w_c * K = A1 - 2 * sigma_r` and `w_c^3 * K = -3 * A3 + 2 * sigma_r^3` where
/// `A1 = 2*R/L1` and `A3 = 2/3*(R/L1)^3 - 2*R/(L1^2 * C2)`.
/// Returns `|Gamma|_min = exp(-pi/2 * K)`.
pub fn fano_two_pole_limit(r_ohm: f64, c_f: f64, l1_h: f64, bandwidth_rad_s: f64) -> f64 {
    if r_ohm <= 0.0 || c_f <= 0.0 || l1_h <= 0.0 || bandwidth_rad_s <= 0.0 {
        return 1.0;
    }
    let a1 = 2.0 * r_ohm / l1_h;
    let inv_lc = 1.0 / (l1_h * c_f);
    let a3 = (2.0 / 3.0) * (r_ohm / l1_h).powi(3) - 2.0 * (r_ohm / l1_h) * inv_lc;
    let wc = bandwidth_rad_s;
    let rhs = wc * wc * a1 + 3.0 * a3;
    let k = if rhs <= 0.0 {
        // Degenerate zero at infinity (Fano Fig. 4a): shunt C absorbed cleanly without RHP zero
        a1 / wc
    } else {
        // Monotonic cubic 2*sigma^3 + 2*wc^2*sigma = rhs on [0, A1/2]
        let mut lo = 0.0_f64;
        let mut hi = (0.5 * a1).max(1.0e-12);
        while 2.0 * hi * hi * hi + 2.0 * wc * wc * hi < rhs && hi < 1.0e30 {
            hi *= 2.0;
        }
        for _ in 0..90 {
            let mid = 0.5 * (lo + hi);
            let f = 2.0 * mid * mid * mid + 2.0 * wc * wc * mid;
            if f < rhs {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let sigma_r = 0.5 * (lo + hi);
        ((a1 - 2.0 * sigma_r) / wc).max(0.0)
    };
    (-0.5 * PI * k).exp().clamp(0.0, 1.0)
}

/// Evaluates Bode (1945) & Fano (1950) broadband matching, Purcell stopband, and JPA gain-bandwidth limits
/// from explicit or inferred parallel `(R, C)` load parameters and an optional Herglotz certificate.
pub fn compute_bode_fano_from_load(
    req: &BodeFanoRequest,
    herglotz: Option<HerglotzSumRuleReport>,
    default_r: f64,
    default_c: f64,
) -> Result<BodeFanoReport, Error> {
    if req.center_freq_hz <= 0.0
        || !req.center_freq_hz.is_finite()
        || req.bandwidth_hz <= 0.0
        || !req.bandwidth_hz.is_finite()
    {
        return Err(Error::invalid("Bode–Fano requires positive finite center_freq_hz and bandwidth_hz"));
    }
    let r_ohm = req.load_r_ohm.unwrap_or(default_r);
    let c_f = req.load_c_f.unwrap_or(default_c);
    if !r_ohm.is_finite() || !c_f.is_finite() || r_ohm <= 0.0 || c_f <= 0.0 {
        return Err(Error::invalid("Bode–Fano requires positive load_r_ohm and load_c_f"));
    }

    let w_rad = 2.0 * PI * req.bandwidth_hz;
    let rc = r_ohm * c_f;
    let delta = 1.0 / (w_rad * rc);
    let ideal_min_reflection = (-PI * delta).exp().clamp(0.0, 1.0);
    let ideal_min_reflection_db =
        if ideal_min_reflection > 1.0e-30 { 20.0 * ideal_min_reflection.log10() } else { -600.0 };

    let finite_order_min_reflection = finite_order_chebyshev_reflection(delta, req.matching_order_n);
    let finite_order_min_reflection_db =
        if finite_order_min_reflection > 1.0e-30 { 20.0 * finite_order_min_reflection.log10() } else { -600.0 };

    let two_pole_min_reflection = req.load_l_series_h.map(|l1| fano_two_pole_limit(r_ohm, c_f, l1, w_rad));

    let (max_feasible_bandwidth_hz, target_is_physically_feasible) = match req.target_reflection_db {
        Some(db) if db < 0.0 => {
            let gamma = 10.0_f64.powf(db / 20.0);
            let ln_inv_g = (1.0 / gamma).ln();
            let max_bw = 1.0 / (2.0 * rc * ln_inv_g);
            let feasible = finite_order_min_reflection <= gamma + 1.0e-12;
            (Some(max_bw), Some(feasible))
        }
        Some(_) => (Some(f64::INFINITY), Some(true)),
        None => (None, None),
    };

    // Purcell suppression factor scaling for N-stage Butterworth/Chebyshev filter around readout passband
    let purcell_suppression_db = req.qubit_freq_hz.map(|fq| {
        let det = (req.center_freq_hz - fq).abs();
        let half_bw = 0.5 * req.bandwidth_hz;
        let norm_det = (det / half_bw).max(1.0);
        let n = req.matching_order_n.max(1) as f64;
        20.0 * n * norm_det.log10()
    });

    // JPA reflection amplifier gain-bandwidth integral bound: w_bw * ln(sqrt(G)) <= pi / (R*C) => bw <= 1 / (R*C*ln(G))
    let max_jpa_bandwidth_hz = req.jpa_target_gain_db.map(|g_db| {
        let g_pow = 10.0_f64.powf(g_db / 10.0).max(1.0001);
        1.0 / (rc * g_pow.ln())
    });

    Ok(BodeFanoReport {
        load_r_ohm: r_ohm,
        load_c_f: c_f,
        load_l_series_h: req.load_l_series_h,
        center_freq_hz: req.center_freq_hz,
        bandwidth_hz: req.bandwidth_hz,
        matching_order_n: req.matching_order_n.max(1),
        decrement_delta: delta,
        ideal_min_reflection,
        ideal_min_reflection_db,
        two_pole_min_reflection,
        finite_order_min_reflection,
        finite_order_min_reflection_db,
        max_feasible_bandwidth_hz,
        target_is_physically_feasible,
        purcell_suppression_db,
        max_jpa_bandwidth_hz,
        herglotz,
    })
}

/// Evaluates Bode–Fano broadband matching bounds from a multi-port driven EM frequency sweep (`DrivenPortData`)
/// by inferring the driving-point parallel `(R, C)` load near `req.center_freq_hz` unless explicitly overridden.
pub fn bode_fano_from_driven_port(dpd: &DrivenPortData, req: &BodeFanoRequest) -> Result<BodeFanoReport, Error> {
    if dpd.ports.is_empty() || dpd.freqs_hz.is_empty() {
        return Err(Error::invalid("DrivenPortData requires non-empty ports and freqs_hz for Bode–Fano analysis"));
    }
    if req.port_index >= dpd.ports.len() {
        return Err(Error::invalid(format!(
            "Bode–Fano port_index {} out of bounds for {} driven ports",
            req.port_index,
            dpd.ports.len()
        )));
    }
    let pi = req.port_index;
    let mut k0 = 0usize;
    let mut best_dist = f64::INFINITY;
    for (k, &f_hz) in dpd.freqs_hz.iter().enumerate() {
        let d = (f_hz - req.center_freq_hz).abs();
        if d < best_dist {
            best_dist = d;
            k0 = k;
        }
    }

    let z0_est = dpd
        .z0_ohm
        .get(k0)
        .or_else(|| dpd.z0_ohm.first())
        .and_then(|row| row.get(pi))
        .map(|pair| pair[0])
        .filter(|&v| v.is_finite() && v > 0.0)
        .unwrap_or(50.0);

    let y_diag = |k: usize| -> Option<[f64; 2]> { dpd.y_matrix.get(k)?.get(pi)?.get(pi).copied() };
    let default_r = y_diag(k0)
        .map(|y| y[0])
        .filter(|&g| g.is_finite() && g > 1.0e-9 && (1.0 / g) <= 1.0e6)
        .map(|g| 1.0 / g)
        .unwrap_or(z0_est);

    let omega0 = 2.0 * PI * dpd.freqs_hz[k0];
    let c_direct = y_diag(k0).map(|y| y[1] / omega0).filter(|&c| c.is_finite() && c > 1.0e-18);
    let c_slope = if dpd.freqs_hz.len() >= 2 {
        let kl = k0.saturating_sub(1);
        let kr = if k0 + 1 < dpd.freqs_hz.len() { k0 + 1 } else { k0 };
        let kl_eff = if kl == kr && kr > 0 { kr - 1 } else { kl };
        if let (Some(yl), Some(yr)) = (y_diag(kl_eff), y_diag(kr)) {
            let dw = 2.0 * PI * (dpd.freqs_hz[kr] - dpd.freqs_hz[kl_eff]);
            let dc = (yr[1] - yl[1]) / dw;
            (dw.abs() > 0.0 && dc.is_finite() && dc > 1.0e-18).then_some(dc)
        } else {
            None
        }
    } else {
        None
    };
    let default_c = c_direct.or(c_slope).unwrap_or(100.0e-15);

    compute_bode_fano_from_load(req, None, default_r, default_c)
}

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::linalg::scalar::C64;

    #[test]
    fn finite_order_chebyshev_strictly_monotone_and_converges_to_bode_fano() {
        let delta = 0.8_f64;
        let ideal = (-PI * delta).exp();
        let mut prev = 1.0_f64;
        for n in [1usize, 2, 3, 5, 10, 40] {
            let g = finite_order_chebyshev_reflection(delta, n);
            assert!(g > ideal, "order {n} must exceed ideal limit: {g} vs {ideal}");
            assert!(g < prev, "order {n} did not monotonically improve: {g} vs {prev}");
            prev = g;
        }
        assert!((prev - ideal).abs() / ideal < 0.02);
    }

    #[test]
    fn two_pole_fano_eq27_28_tightens_match_for_large_series_inductance() {
        let r = 50.0_f64;
        let c = 200.0e-15_f64;
        let l1 = 2.0e-9_f64;
        let w = 2.0 * PI * 3.0e9;
        let g1 = (-PI / (w * r * c)).exp();
        let g2 = fano_two_pole_limit(r, c, l1, w);
        assert!(g2 >= g1 - 1.0e-12 && g2 <= 1.0);
    }

    #[test]
    fn bode_fano_from_driven_port_infers_parallel_rc_load() {
        let r_load = 80.0_f64;
        let c_load = 250.0e-15_f64;
        let freqs = vec![6.8e9, 7.0e9, 7.2e9];
        let y_mat: Vec<Vec<Vec<[f64; 2]>>> =
            freqs.iter().map(|&f| vec![vec![[1.0 / r_load, 2.0 * PI * f * c_load]]]).collect();
        let z_mat: Vec<Vec<Vec<[f64; 2]>>> = y_mat
            .iter()
            .map(|ym| {
                let y = C64::new(ym[0][0][0], ym[0][0][1]);
                let z = C64::ONE / y;
                vec![vec![[z.re, z.im]]]
            })
            .collect();
        let dpd = DrivenPortData {
            freqs_hz: freqs,
            ports: vec!["p0".into()],
            z0_ohm: vec![vec![[50.0, 0.0]]; 3],
            s_matrix: vec![vec![vec![[0.0, 0.0]]]; 3],
            z_matrix: z_mat,
            y_matrix: y_mat,
            hdm_solves: 3,
            rom_dim: 0,
            anchor_freqs_hz: Vec::new(),
            max_residual: 0.0,
        };
        let rep = bode_fano_from_driven_port(
            &dpd,
            &BodeFanoRequest { center_freq_hz: 7.0e9, bandwidth_hz: 500.0e6, ..Default::default() },
        )
        .unwrap();
        assert!((rep.load_r_ohm - r_load).abs() / r_load < 1.0e-12);
        assert!((rep.load_c_f - c_load).abs() / c_load < 1.0e-12);
    }
}
