// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Bode (1945) & Fano (1950) broadband impedance matching limits, finite-order-`N` Chebyshev
//! matching penalties, Purcell-filter / JPA gain-bandwidth bounds, and Herglotz–Nevanlinna
//! causality/reactance sum rules from `CircuitRom` or explicit RLC load parameters.

use crate::circuit::foster::{eval_foster_z_open, synthesize_foster_network, FosterOptions};
use femcore::linalg::scalar::C64;
use nyx_physics::{CircuitRom, Error};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Request parameters for Bode–Fano broadband matching and Purcell/JPA feasibility bounds.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BodeFanoRequest {
    /// Port index of `CircuitRom` (when `em_slot` / `CircuitRom` is provided; default `0`).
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
    /// Optional explicit load resistance `R` (Ohm) overriding ROM estimate.
    #[serde(default)]
    pub load_r_ohm: Option<f64>,
    /// Optional explicit parallel capacitance `C` (F) overriding ROM estimate.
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
/// `A1 = 2 / (R*C)` (or `2*R/L1` in dual ladder; wait for series L1 + shunt C2 + load R,
/// `A1 = 2*R/L1`, `A3 = 2/3*(R/L1)^3 - 2*R/(L1^2 * C2)`!).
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

/// Verifies Herglotz–Nevanlinna sum rules and Foster reactance theorem on port `port_index` of `CircuitRom`.
pub fn check_herglotz_nevanlinna_sum_rules(
    rom: &CircuitRom,
    port_index: usize,
) -> Result<HerglotzSumRuleReport, Error> {
    if rom.ports.is_empty() {
        return Err(Error::invalid("Herglotz check requires at least one ROM port"));
    }
    let p_idx = port_index.min(rom.ports.len() - 1);
    let port_name = rom.ports[p_idx].name.clone();
    let foster = synthesize_foster_network(rom, &FosterOptions::default())?;

    // Check sum_{m} r_{m,p}^2 + static_c_inv (Herglotz–Nevanlinna / Foster high-frequency sum rule)
    let mut sum_inv_c = foster.static_c_inv.get(p_idx).and_then(|r| r.get(p_idx)).copied().unwrap_or(0.0);
    let mut sum_l_dc = foster.l_hf_residual_h.get(p_idx).and_then(|r| r.get(p_idx)).copied().unwrap_or(0.0);
    for mode in &foster.modes {
        let rp = mode.residue_vec.get(p_idx).copied().unwrap_or(0.0);
        let rp2 = rp * rp;
        sum_inv_c += rp2;
        if mode.omega_rad_s > 0.0 {
            sum_l_dc += rp2 / (mode.omega_rad_s * mode.omega_rad_s);
        }
    }
    let f_max_mode = foster.modes.iter().map(|s| s.freq_hz).fold(1.0e9_f64, f64::max);
    let omega_hi = 2.0 * PI * 50.0 * f_max_mode;
    let z_hi = eval_foster_z_open(&foster, omega_hi);
    let c_eff_hi = -1.0 / (omega_hi * z_hi[p_idx][p_idx].im.min(-1.0e-30));
    let c_sum_rule = 1.0 / sum_inv_c.max(1.0e-30);
    let c_rom_port =
        rom.c_port_f.get(p_idx).and_then(|r| r.get(p_idx)).copied().filter(|&v| v > 0.0).unwrap_or(c_sum_rule);
    let rel_err = (c_sum_rule - c_eff_hi).abs() / c_eff_hi.max(1.0e-30);

    // Sample Re Z(iw) and d(Im Z)/dw - |Im Z / w| across lossless/off-pole points
    let mut min_re = f64::INFINITY;
    let mut min_slope_excess = f64::INFINITY;
    let mut probes = vec![0.5e9_f64, 1.8e9, 4.3e9, 8.7e9, 13.5e9];
    for w in foster.modes.windows(2) {
        probes.push(0.5 * (w[0].freq_hz + w[1].freq_hz));
    }
    for &f in &probes {
        if f <= 0.0 || foster.modes.iter().any(|s| (s.freq_hz - f).abs() < 1.0e-3 * f) {
            continue;
        }
        let om = 2.0 * PI * f;
        let dom = 1.0e-5 * om;
        let z0: C64 = eval_foster_z_open(&foster, om)[p_idx][p_idx];
        let zp: C64 = eval_foster_z_open(&foster, om + dom)[p_idx][p_idx];
        let zm: C64 = eval_foster_z_open(&foster, om - dom)[p_idx][p_idx];
        min_re = min_re.min(z0.re);
        let dxdw = (zp.im - zm.im) / (2.0 * dom);
        let excess = dxdw - (z0.im / om).abs();
        min_slope_excess = min_slope_excess.min(excess);
    }
    if !min_re.is_finite() {
        min_re = 0.0;
    }
    if !min_slope_excess.is_finite() {
        min_slope_excess = 0.0;
    }

    let is_causal_passive = min_re >= -1.0e-10 && min_slope_excess >= -1.0e-12;
    Ok(HerglotzSumRuleReport {
        port_name,
        c_high_freq_f: c_eff_hi.min(c_rom_port),
        l_low_freq_h: sum_l_dc,
        foster_residue_sum_rule_rel_err: rel_err,
        min_real_z_ohm: min_re,
        min_reactance_slope_excess_ohm_per_rad_s: min_slope_excess,
        is_causal_passive,
    })
}

/// Evaluates Bode (1945) & Fano (1950) broadband matching, Purcell stopband, and JPA gain-bandwidth limits.
pub fn compute_bode_fano_bounds(rom_opt: Option<&CircuitRom>, req: &BodeFanoRequest) -> Result<BodeFanoReport, Error> {
    if req.center_freq_hz <= 0.0 || req.bandwidth_hz <= 0.0 || !req.bandwidth_hz.is_finite() {
        return Err(Error::invalid("Bode–Fano requires positive finite center_freq_hz and bandwidth_hz"));
    }
    let herglotz =
        if let Some(rom) = rom_opt { Some(check_herglotz_nevanlinna_sum_rules(rom, req.port_index)?) } else { None };

    let default_r = rom_opt
        .and_then(|r| {
            let i = req.port_index.min(r.ports.len().saturating_sub(1));
            r.ports.get(i).and_then(|p| p.z0_ohm).filter(|&v| v > 0.0)
        })
        .unwrap_or(50.0);
    let default_c = herglotz.as_ref().map(|h| h.c_high_freq_f).filter(|&v| v > 0.0).unwrap_or(100.0e-15);

    let r_ohm = req.load_r_ohm.unwrap_or(default_r);
    let c_f = req.load_c_f.unwrap_or(default_c);
    if r_ohm <= 0.0 || c_f <= 0.0 {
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

#[cfg(test)]
mod tests {
    use super::*;
    use nyx_physics::{ModeEnergyRow, RomPort};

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
    fn impossible_bandwidth_target_is_flagged_infeasible_and_rom_herglotz_holds() {
        // Test impossible target on 50 Ohm, 2 pF over 5 GHz at -20 dB
        let rep = compute_bode_fano_bounds(
            None,
            &BodeFanoRequest {
                load_r_ohm: Some(50.0),
                load_c_f: Some(2.0e-12),
                bandwidth_hz: 5.0e9,
                target_reflection_db: Some(-20.0),
                jpa_target_gain_db: Some(20.0),
                qubit_freq_hz: Some(5.0e9),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(rep.target_is_physically_feasible, Some(false));
        assert!(rep.max_feasible_bandwidth_hz.unwrap() < 5.0e9);
        assert!(rep.max_jpa_bandwidth_hz.unwrap() > 0.0);

        // Realistic 100 MHz 3-pole Purcell filter centered at 7 GHz suppresses 5 GHz qubit > 90 dB
        let purcell_rep = compute_bode_fano_bounds(
            None,
            &BodeFanoRequest {
                load_r_ohm: Some(50.0),
                load_c_f: Some(100.0e-15),
                center_freq_hz: 7.0e9,
                bandwidth_hz: 100.0e6,
                matching_order_n: 3,
                qubit_freq_hz: Some(5.0e9),
                ..Default::default()
            },
        )
        .unwrap();
        assert!(purcell_rep.purcell_suppression_db.unwrap() > 90.0);

        // Lossless 1-port 2-mode ROM Herglotz reactance theorem verification
        let mu0 = 4.0 * PI * 1.0e-7;
        let c0 = 299_792_458.0;
        let eps0 = 1.0 / (mu0 * c0 * c0);
        let w1 = 2.0 * PI * 2.0e9;
        let w2 = 2.0 * PI * 4.0e9;
        let rom = CircuitRom {
            ports: vec![RomPort {
                name: "p0".into(),
                kind: "lumped_port".into(),
                l_j_h: None,
                e_j_hz: None,
                c_j_f: 0.0,
                e_l_hz: None,
                phi_ext_rad: 0.0,
                n_g: 0.0,
                squid_asymmetry: None,
                z0_ohm: Some(50.0),
                direction: [0.0, 0.0, 1.0],
                formulation: "rank1".into(),
                dc_shunted: None,
            }],
            r_static: 0,
            r_dyn: 2,
            k_r: vec![vec![w1 * w1 * mu0, 0.0], vec![0.0, w2 * w2 * mu0]],
            c_r: Vec::new(),
            m_r: vec![vec![1.0 / eps0, 0.0], vec![0.0, 1.0 / eps0]],
            b_r: vec![vec![(1.0 / 50.0e-15_f64).sqrt()], vec![(1.0 / 80.0e-15_f64).sqrt()]],
            c_port_f: vec![vec![(50.0e-15 * 80.0e-15) / (50.0e-15 + 80.0e-15)]],
            modes: vec![
                ModeEnergyRow {
                    freq_hz: 2.0e9,
                    q_factor: None,
                    u_elec_j: 1.0,
                    u_mag_vol_j: 1.0,
                    u_kin_ibc_j: 0.0,
                    u_ind_jj_j: Vec::new(),
                    v_mj: Vec::new(),
                    i_mj: Vec::new(),
                },
                ModeEnergyRow {
                    freq_hz: 4.0e9,
                    q_factor: None,
                    u_elec_j: 1.0,
                    u_mag_vol_j: 1.0,
                    u_kin_ibc_j: 0.0,
                    u_ind_jj_j: Vec::new(),
                    v_mj: Vec::new(),
                    i_mj: Vec::new(),
                },
            ],
        };
        let herg = check_herglotz_nevanlinna_sum_rules(&rom, 0).unwrap();
        assert!(herg.is_causal_passive);
        assert!(herg.min_reactance_slope_excess_ohm_per_rad_s > 0.0);
        assert!(herg.foster_residue_sum_rule_rel_err < 1.0e-2);
    }
}
