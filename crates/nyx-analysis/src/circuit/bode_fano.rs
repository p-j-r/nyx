// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! `CircuitRom`-backed Bode–Fano broadband impedance matching and Herglotz–Nevanlinna
//! causality/reactance sum rules (re-exporting generic load bounds from [`crate::bode_fano_core`]).

pub use crate::bode_fano_core::*;

use crate::circuit::foster::{eval_foster_z_open, synthesize_foster_network, FosterOptions};
use femcore::linalg::scalar::C64;
use nyx_physics::{CircuitRom, Error};
use std::f64::consts::PI;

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

    compute_bode_fano_from_load(req, herglotz, default_r, default_c)
}

#[cfg(test)]
mod tests {
    use super::*;
    use nyx_physics::{ModeEnergyRow, RomPort};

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
