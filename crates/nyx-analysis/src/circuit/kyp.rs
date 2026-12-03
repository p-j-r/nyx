// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! `CircuitRom`-backed multi-port passive/non-reciprocal synthesis built on generic KYP and
//! Brayton–Moser stability primitives from [`crate::passivity`].

pub use crate::passivity::{
    analyze_brayton_moser_stability, certify_kyp_and_youla_factor, eval_spectral_factor_w, eval_state_space_z,
    BraytonMoserAnalysis, KypCertificate, StateSpaceSystem,
};

use crate::passivity::{frob_norm, herm_eigh_scaled_c64, matmul_real, solve_real_mat, sym_eigh_scaled, transpose_real};
use femcore::linalg::dense::Dense;
use femcore::linalg::prom::solve_dense_complex_multi;
use femcore::linalg::scalar::C64;
use nyx_physics::{CircuitRom, Error};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

const MU0: f64 = 4.0 * PI * 1e-7;
const C0: f64 = 299_792_458.0;
const EPS0: f64 = 1.0 / (MU0 * C0 * C0);

/// Synthesized lossy and/or non-reciprocal multi-port passive realization from `CircuitRom`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SynthesizedPassiveMultiport {
    pub port_names: Vec<String>,
    pub n_reactive_modes: usize,
    pub modal_freqs_hz: Vec<f64>,
    pub modal_q_factors: Vec<Option<f64>>,
    /// Symmetric positive-semidefinite direct port resistance matrix `0.5 * (D + D^T)` (Ohms).
    pub r_port_ohm: Vec<Vec<f64>>,
    /// Skew-symmetric non-reciprocal port gyrator matrix `0.5 * (D - D^T)` (Ohms).
    pub g_gyrator_ohm: Vec<Vec<f64>>,
    /// Transformer/gyrator state-to-port coupling matrices in reactance-extraction form (`M`).
    pub transformer_turns: Vec<Vec<f64>>,
    /// Anderson–Vongpanitlerd Ch. 9 lower bound `0.5 * rank(Z(i*omega) - Z^T(i*omega))`.
    pub min_gyrator_count_lower_bound: usize,
    pub kyp: KypCertificate,
    pub max_impedance_fit_rel_err: f64,
}

/// Evaluates the open-port impedance matrix `Z_open(i*omega)` of a possibly lossy & non-reciprocal `CircuitRom`.
pub fn eval_rom_lossy_nonreciprocal_z_open(
    rom: &CircuitRom,
    g_gyr_r: Option<&[Vec<f64>]>,
    omega: f64,
) -> Result<Vec<Vec<C64>>, Error> {
    let r = rom.k_r.len();
    let p_ports = rom.ports.len();
    if r == 0 || p_ports == 0 {
        return Err(Error::invalid("CircuitRom must have non-empty k_r and ports"));
    }
    if rom.m_r.len() != r || rom.b_r.len() != r {
        return Err(Error::invalid("CircuitRom matrix dimensions are inconsistent"));
    }
    if !rom.c_r.is_empty() && (rom.c_r.len() != r || rom.c_r.iter().any(|row| row.len() != r)) {
        return Err(Error::invalid("CircuitRom c_r dimension mismatch"));
    }
    if let Some(gyr) = g_gyr_r {
        if gyr.len() != r || gyr.iter().any(|row| row.len() != r) {
            return Err(Error::invalid("g_gyr_r dimension mismatch against CircuitRom"));
        }
    }

    let k0 = omega / C0;
    let mut a_flat = vec![femcore::linalg::csr::c(0.0, 0.0); r * r];
    for i in 0..r {
        for j in 0..r {
            let re = rom.k_r[i][j] - k0 * k0 * rom.m_r[i][j];
            let im_loss = if rom.c_r.is_empty() { 0.0 } else { k0 * rom.c_r[i][j] };
            let im_gyr = if let Some(gyr) = g_gyr_r { omega * MU0 * gyr[i][j] } else { 0.0 };
            a_flat[i * r + j] = femcore::linalg::csr::c(re, im_loss + im_gyr);
        }
    }
    let rhs: Vec<Vec<femcore::linalg::csr::C>> =
        (0..p_ports).map(|p| (0..r).map(|row| femcore::linalg::csr::c(rom.b_r[row][p], 0.0)).collect()).collect();
    let sol = solve_dense_complex_multi(&a_flat, &rhs, r)
        .ok_or_else(|| Error::invalid("singular lossy/non-reciprocal CircuitRom matrix at evaluation frequency"))?;
    let mut out = vec![vec![C64::ZERO; p_ports]; p_ports];
    for i in 0..p_ports {
        for j in 0..p_ports {
            let mut dot = femcore::linalg::csr::c(0.0, 0.0);
            for (b_row, &sj) in rom.b_r.iter().zip(&sol[j]) {
                dot += femcore::linalg::csr::c(b_row[i], 0.0) * sj;
            }
            let z_ij = femcore::linalg::csr::c(0.0, omega * MU0) * dot;
            out[i][j] = C64::new(z_ij.re, z_ij.im);
        }
    }
    Ok(out)
}

/// Converts a passive (possibly lossy and non-reciprocal) `CircuitRom` into an energy-balanced
/// real continuous-time state-space realization `(A, B, C, D)`.
pub fn state_space_from_circuit_rom(rom: &CircuitRom, g_gyr_r: Option<&[Vec<f64>]>) -> Result<StateSpaceSystem, Error> {
    let r = rom.k_r.len();
    let p_ports = rom.ports.len();
    if r == 0 || p_ports == 0 {
        return Err(Error::invalid("state_space_from_circuit_rom requires non-empty CircuitRom"));
    }
    if rom.m_r.len() != r || rom.b_r.len() != r {
        return Err(Error::invalid("CircuitRom matrix dimensions inconsistent"));
    }

    let mut gamma = vec![vec![0.0_f64; r]; r];
    let mut c_cap = vec![vec![0.0_f64; r]; r];
    let mut g_loss = vec![vec![0.0_f64; r]; r];
    let mut g_gyr = vec![vec![0.0_f64; r]; r];
    for i in 0..r {
        for j in 0..r {
            gamma[i][j] = 0.5 * (rom.k_r[i][j] + rom.k_r[j][i]) / MU0;
            c_cap[i][j] = 0.5 * (rom.m_r[i][j] + rom.m_r[j][i]) * EPS0;
            if !rom.c_r.is_empty() {
                g_loss[i][j] = 0.5 * (rom.c_r[i][j] + rom.c_r[j][i]) / (MU0 * C0);
            }
            if let Some(gyr) = g_gyr_r {
                g_gyr[i][j] = 0.5 * (gyr[i][j] - gyr[j][i]);
            }
        }
    }
    let mut g_tot = vec![vec![0.0_f64; r]; r];
    for i in 0..r {
        for j in 0..r {
            g_tot[i][j] = g_loss[i][j] + g_gyr[i][j];
        }
    }

    let (c_eigs, c_vecs) = sym_eigh_scaled(&c_cap)?;
    let c_max = c_eigs.iter().copied().fold(0.0_f64, f64::max);
    if c_max <= 0.0 || !c_max.is_finite() {
        return Err(Error::invalid("CircuitRom m_r has no positive eigenvalues"));
    }
    let c_tol = 1.0e-12 * c_max;
    let mut u1_cols = Vec::new();
    let mut c1_lams = Vec::new();
    let mut u0_cols = Vec::new();
    for (lam, v) in c_eigs.iter().zip(&c_vecs) {
        if *lam > c_tol {
            u1_cols.push(v.clone());
            c1_lams.push(*lam);
        } else {
            u0_cols.push(v.clone());
        }
    }
    let rc = u1_cols.len();
    let r0 = u0_cols.len();

    let mut u1 = vec![vec![0.0_f64; rc]; r];
    for (col, v) in u1_cols.iter().enumerate() {
        for row in 0..r {
            u1[row][col] = v[row];
        }
    }
    let u1t = transpose_real(&u1);

    let g_11_raw = matmul_real(&u1t, &matmul_real(&g_tot, &u1));
    let mut b_1 = matmul_real(&u1t, &rom.b_r);
    let mut c_1_trans = b_1.clone();
    let mut g_11 = g_11_raw;
    let mut d_mat = vec![vec![0.0_f64; p_ports]; p_ports];

    // If zero-capacitance modes have invertible resistive/gyrator shunt G_00, Schur eliminate into direct feedthrough D
    if r0 > 0 {
        let mut u0 = vec![vec![0.0_f64; r0]; r];
        for (col, v) in u0_cols.iter().enumerate() {
            for row in 0..r {
                u0[row][col] = v[row];
            }
        }
        let u0t = transpose_real(&u0);
        let g_00 = matmul_real(&u0t, &matmul_real(&g_tot, &u0));
        let gamma_00 = matmul_real(&u0t, &matmul_real(&gamma, &u0));
        let g00_norm = frob_norm(&g_00);
        let gam00_norm = frob_norm(&gamma_00);
        if g00_norm > 1.0e-15 && gam00_norm <= 1.0e-10 * frob_norm(&gamma).max(1.0) {
            let g_10 = matmul_real(&u1t, &matmul_real(&g_tot, &u0));
            let g_01 = matmul_real(&u0t, &matmul_real(&g_tot, &u1));
            let b_0 = matmul_real(&u0t, &rom.b_r);
            if let Ok(g00_inv_b0) = solve_real_mat(&g_00, &b_0) {
                if let Ok(g00_inv_g01) = solve_real_mat(&g_00, &g_01) {
                    d_mat = matmul_real(&transpose_real(&b_0), &g00_inv_b0);
                    let sub_b = matmul_real(&g_10, &g00_inv_b0);
                    for i in 0..rc {
                        for j in 0..p_ports {
                            b_1[i][j] -= sub_b[i][j];
                        }
                    }
                    let sub_c = matmul_real(&transpose_real(&g00_inv_g01), &b_0);
                    for i in 0..rc {
                        for j in 0..p_ports {
                            c_1_trans[i][j] -= sub_c[i][j];
                        }
                    }
                    let sub_g = matmul_real(&g_10, &g00_inv_g01);
                    for i in 0..rc {
                        for j in 0..rc {
                            g_11[i][j] -= sub_g[i][j];
                        }
                    }
                }
            }
        }
    }

    // Energy-normalize capacitor coordinates x_v = C_1^{1/2} v_1
    let mut t_c = vec![vec![0.0_f64; rc]; rc];
    for (i, &lam) in c1_lams.iter().enumerate() {
        t_c[i][i] = 1.0 / lam.sqrt();
    }
    let g_hat = matmul_real(&t_c, &matmul_real(&g_11, &t_c));
    let b_hat = matmul_real(&t_c, &b_1);
    let c_hat_trans = matmul_real(&t_c, &c_1_trans);

    let gamma_11 = matmul_real(&u1t, &matmul_real(&gamma, &u1));
    let gamma_hat = matmul_real(&t_c, &matmul_real(&gamma_11, &t_c));
    let (gam_eigs, gam_vecs) = sym_eigh_scaled(&gamma_hat)?;
    let gam_max = gam_eigs.iter().map(|v| v.abs()).fold(0.0_f64, f64::max).max(1.0);
    let gam_tol = 1.0e-12 * gam_max;

    let mut q_g = vec![vec![0.0_f64; rc]; rc];
    for (col, v) in gam_vecs.iter().enumerate() {
        for row in 0..rc {
            q_g[row][col] = v[row];
        }
    }
    let q_gt = transpose_real(&q_g);
    let g_mode = matmul_real(&q_gt, &matmul_real(&g_hat, &q_g));
    let b_mode = matmul_real(&q_gt, &b_hat);
    let c_mode_trans = matmul_real(&q_gt, &c_hat_trans);

    let mut dyn_indices = Vec::new();
    for (idx, &lam) in gam_eigs.iter().enumerate() {
        if lam.abs() > gam_tol {
            dyn_indices.push((idx, lam));
        }
    }
    let m = dyn_indices.len();
    let ns = rc + m;
    let mut a = vec![vec![0.0_f64; ns]; ns];
    let mut b = vec![vec![0.0_f64; p_ports]; ns];
    let mut c = vec![vec![0.0_f64; ns]; p_ports];

    for i in 0..rc {
        for j in 0..rc {
            a[i][j] = -g_mode[i][j];
        }
        for p in 0..p_ports {
            b[i][p] = b_mode[i][p];
            c[p][i] = c_mode_trans[i][p];
        }
    }
    for (k, &(idx, lam)) in dyn_indices.iter().enumerate() {
        let om = lam.abs().sqrt();
        let sgn = if lam > 0.0 { 1.0 } else { -1.0 };
        a[idx][rc + k] = -sgn * om;
        a[rc + k][idx] = om;
    }

    Ok(StateSpaceSystem { port_names: rom.ports.iter().map(|p| p.name.clone()).collect(), a, b, c, d: d_mat })
}

/// Synthesizes a passive lossy and/or non-reciprocal multi-port network directly from `CircuitRom`
/// using Anderson–Vongpanitlerd KYP certification and reactance extraction.
pub fn synthesize_kyp_multiport(
    rom: &CircuitRom,
    g_gyr_r: Option<&[Vec<f64>]>,
) -> Result<SynthesizedPassiveMultiport, Error> {
    let sys = state_space_from_circuit_rom(rom, g_gyr_r)?;
    let p = sys.port_names.len();
    let ns = sys.a.len();

    // Estimate physical modal frequencies & Q factors from eigenvalues / oscillatory structure
    let r_cap = {
        let n_m = rom.k_r.len();
        let mut c_cap = vec![vec![0.0_f64; n_m]; n_m];
        for (i, row) in c_cap.iter_mut().enumerate().take(n_m) {
            for (j, cell) in row.iter_mut().enumerate().take(n_m) {
                *cell = 0.5 * (rom.m_r[i][j] + rom.m_r[j][i]) * EPS0;
            }
        }
        let (ce, _) = sym_eigh_scaled(&c_cap)?;
        let cmax = ce.iter().copied().fold(0.0_f64, f64::max);
        ce.iter().filter(|&&lam| lam > 1.0e-12 * cmax).count()
    };
    let m = ns.saturating_sub(r_cap);
    let mut modal_freqs_hz = Vec::with_capacity(m);
    let mut modal_q_factors = Vec::with_capacity(m);
    for k in 0..m {
        let mut col_norm_sq = 0.0_f64;
        for i in 0..r_cap {
            let v = sys.a[r_cap + k][i];
            col_norm_sq += v * v;
        }
        let om0 = col_norm_sq.sqrt();
        let f_hz = om0 / (2.0 * PI);
        let mut diag_loss = 0.0_f64;
        for i in 0..r_cap {
            let w_k = sys.a[r_cap + k][i] / om0.max(1.0);
            diag_loss += w_k * (-sys.a[i][i]) * w_k;
        }
        let q = if diag_loss > 1.0e-12 * om0 { Some(om0 / diag_loss) } else { None };
        modal_freqs_hz.push(f_hz);
        modal_q_factors.push(q);
    }

    // Build off-pole passband probe frequencies
    let mut probes = vec![1.2e9, 3.7e9, 7.1e9, 11.3e9];
    for &f in &modal_freqs_hz {
        if f > 1.0e6 {
            probes.push(0.73 * f);
            probes.push(1.29 * f);
        }
    }
    probes.sort_by(|a, b| a.total_cmp(b));

    let kyp = certify_kyp_and_youla_factor(&sys, &probes)?;

    let mut min_gyrator_count_lower_bound = 0usize;
    let mut max_impedance_fit_rel_err = 0.0_f64;
    for &f_hz in &probes {
        let omega = 2.0 * PI * f_hz;
        let z_ss = eval_state_space_z(&sys, omega)?;
        let z_rom = eval_rom_lossy_nonreciprocal_z_open(rom, g_gyr_r, omega)?;
        let mut ref_sq = 0.0_f64;
        let mut diff_sq = 0.0_f64;
        for i in 0..p {
            for j in 0..p {
                ref_sq += z_rom[i][j].norm_sqr();
                diff_sq += (z_ss[i][j] - z_rom[i][j]).norm_sqr();
            }
        }
        let rel = diff_sq.sqrt() / ref_sq.sqrt().max(1.0);
        max_impedance_fit_rel_err = max_impedance_fit_rel_err.max(rel);

        // Compute rank(Z - Z^T) / 2 via Hermitian Gram matrix (Z - Z^T)^H (Z - Z^T)
        if p >= 2 {
            let mut skew_gram = Dense::<C64>::zeros(p, p);
            let mut max_g = 0.0_f64;
            for i in 0..p {
                for j in 0..p {
                    let mut acc = C64::ZERO;
                    for (k, z_row) in z_ss.iter().enumerate().take(p) {
                        let aki = z_row[i] - z_ss[i][k];
                        let akj = z_row[j] - z_ss[j][k];
                        acc += aki.conj() * akj;
                    }
                    skew_gram[(i, j)] = acc;
                    max_g = max_g.max(acc.norm());
                }
            }
            if max_g > 1.0e-18 * ref_sq.max(1.0) {
                let (eigs, _) = herm_eigh_scaled_c64(&skew_gram)?;
                let lmax = eigs.iter().copied().fold(0.0_f64, f64::max);
                if lmax > 1.0e-16 * ref_sq.max(1.0) {
                    let rnk = eigs.iter().filter(|&&l| l > 1.0e-10 * lmax).count();
                    min_gyrator_count_lower_bound = min_gyrator_count_lower_bound.max(rnk / 2);
                }
            }
        }
    }

    let mut r_port_ohm = vec![vec![0.0_f64; p]; p];
    let mut g_gyrator_ohm = vec![vec![0.0_f64; p]; p];
    for i in 0..p {
        for j in 0..p {
            r_port_ohm[i][j] = 0.5 * (sys.d[i][j] + sys.d[j][i]);
            g_gyrator_ohm[i][j] = 0.5 * (sys.d[i][j] - sys.d[j][i]);
        }
    }

    let transformer_turns = sys.b;

    Ok(SynthesizedPassiveMultiport {
        port_names: sys.port_names,
        n_reactive_modes: m,
        modal_freqs_hz,
        modal_q_factors,
        r_port_ohm,
        g_gyrator_ohm,
        transformer_turns,
        min_gyrator_count_lower_bound,
        kyp,
        max_impedance_fit_rel_err,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use nyx_physics::{ModeEnergyRow, RomPort};

    fn test_rom_port(name: &str) -> RomPort {
        RomPort {
            name: name.into(),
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
        }
    }

    #[test]
    fn kyp_certifies_lossy_and_nonreciprocal_circuit_rom() {
        // Two coupled lossy resonators coupled to 2 ports plus a non-reciprocal internal gyrator G_01 = -G_10
        let w1 = 2.0 * PI * 4.8e9;
        let w2 = 2.0 * PI * 6.2e9;
        let c0_r1 = 100.0e-15_f64;
        let c0_r2 = 120.0e-15_f64;
        let g1 = (w1 * c0_r1) / 50.0;
        let g2 = (w2 * c0_r2) / 50.0;
        let rom = CircuitRom {
            ports: vec![test_rom_port("p0"), test_rom_port("p1")],
            r_static: 0,
            r_dyn: 2,
            k_r: vec![vec![w1 * w1 * c0_r1 * MU0, 0.0], vec![0.0, w2 * w2 * c0_r2 * MU0]],
            // Add physical modal conductance C_r / (MU0 * C0) ~ g (Q ~ 50)
            c_r: vec![vec![g1 * MU0 * C0, 0.0], vec![0.0, g2 * MU0 * C0]],
            m_r: vec![vec![c0_r1 / EPS0, 0.0], vec![0.0, c0_r2 / EPS0]],
            b_r: vec![vec![1.0, 0.15], vec![-0.1, 1.0]],
            c_port_f: vec![vec![c0_r1, 0.0], vec![0.0, c0_r2]],
            modes: vec![
                ModeEnergyRow {
                    freq_hz: 4.8e9,
                    q_factor: Some(50.0),
                    u_elec_j: 1.0,
                    u_mag_vol_j: 1.0,
                    u_kin_ibc_j: 0.0,
                    u_ind_jj_j: Vec::new(),
                    v_mj: Vec::new(),
                    i_mj: Vec::new(),
                },
                ModeEnergyRow {
                    freq_hz: 6.2e9,
                    q_factor: Some(50.0),
                    u_elec_j: 1.0,
                    u_mag_vol_j: 1.0,
                    u_kin_ibc_j: 0.0,
                    u_ind_jj_j: Vec::new(),
                    v_mj: Vec::new(),
                    i_mj: Vec::new(),
                },
            ],
        };
        let g_val = 4.0e-5_f64;
        let g_gyr = vec![vec![0.0, g_val], vec![-g_val, 0.0]];
        let synth = synthesize_kyp_multiport(&rom, Some(&g_gyr)).unwrap();
        assert!(synth.kyp.is_passive, "lossy+gyrator ROM must be KYP passive: {:?}", synth.kyp);
        assert!(synth.kyp.max_lmi_residual < 1.0e-8, "KYP LMI residual too high: {:.3e}", synth.kyp.max_lmi_residual);
        assert!(
            synth.kyp.max_youla_factorization_err < 1.0e-8,
            "Youla Z + Z^H = W^H W error too high: {:.3e}",
            synth.kyp.max_youla_factorization_err
        );
        assert!(
            synth.max_impedance_fit_rel_err < 1.0e-10,
            "State-space vs ROM Z(iw) mismatch: {:.3e}",
            synth.max_impedance_fit_rel_err
        );
        assert_eq!(synth.min_gyrator_count_lower_bound, 1);

        // Verify Z(iw) != Z^T(iw) directly confirms non-reciprocity
        let z_probe = eval_rom_lossy_nonreciprocal_z_open(&rom, Some(&g_gyr), 2.0 * PI * 5.5e9).unwrap();
        assert!((z_probe[0][1] - z_probe[1][0]).norm() > 1.0e-3);
    }
}
