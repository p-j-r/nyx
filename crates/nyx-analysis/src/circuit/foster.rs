// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Positive-real multi-port Foster impedance synthesis from passive `CircuitRom` operators.

use femcore::linalg::csr::{c, C};
use femcore::linalg::driver::{dense_eigh, dense_gen_eigh};
use femcore::linalg::prom::solve_dense_complex_multi;
use femcore::linalg::scalar::C64;
use nyx_physics::{CircuitRom, Error};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

const MU0: f64 = 4.0 * PI * 1e-7;
const C0: f64 = 299_792_458.0;
const EPS0: f64 = 1.0 / (MU0 * C0 * C0);

/// Configuration options for positive-real Foster pole-residue synthesis.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FosterOptions {
    /// Minimum dynamic mode frequency retained as an explicit LC pole (Hz).
    pub f_min_hz: f64,
    /// Maximum dynamic mode frequency retained as an explicit LC pole (Hz).
    pub f_max_hz: f64,
    /// Maximum number of explicit dynamic Foster poles retained (sorted nearest passband / lowest frequency).
    pub max_modes: usize,
    /// Modes below this frequency (Hz) are treated as quasi-static capacitive poles `1 / (i omega C_dc)`.
    pub f_dc_cutoff_hz: f64,
}

impl Default for FosterOptions {
    fn default() -> Self {
        Self { f_min_hz: 0.0, f_max_hz: 50.0e9, max_modes: 16, f_dc_cutoff_hz: 1.0e6 }
    }
}

/// One passive Foster impedance pole `Z_k(omega) = (i omega / (omega_k^2 - omega^2)) r_k r_k^T`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FosterMode {
    pub freq_hz: f64,
    pub omega_rad_s: f64,
    /// Canonical single-mode equivalent inductance `L_k = ||r_k||^2 / omega_k^2` (H).
    pub l_h: f64,
    /// Canonical single-mode equivalent capacitance `C_k = 1 / ||r_k||^2` (F).
    pub c_f: f64,
    /// Modal port voltage residue vector `r_k = B_r^T v_k` (`P`, units `F^{-1/2}`).
    pub residue_vec: Vec<f64>,
}

/// Positive-real Foster impedance network extracted from a passive `CircuitRom`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FosterNetwork {
    pub port_names: Vec<String>,
    /// Passive quasi-static port capacitance matrix (`P x P`, in F) if available from `rom.c_port_f`.
    pub c_static_f: Vec<Vec<f64>>,
    /// DC pole inverse-capacitance dyad sum `sum_{f_k < f_dc_cutoff} r_k r_k^T` (`P x P`, units `F^{-1}`).
    pub static_c_inv: Vec<Vec<f64>>,
    /// High-frequency inductive remainder `sum_{f_k > f_max} (r_k r_k^T) / omega_k^2` (`P x P`, units H).
    pub l_hf_residual_h: Vec<Vec<f64>>,
    /// Synthesized positive-real dynamic resonator modes inside `[f_min_hz, f_max_hz]`.
    pub modes: Vec<FosterMode>,
    /// Maximum passivity violation magnitude (0.0 for strictly positive-real synthesis).
    pub passivity_residual: f64,
}

fn pow2_norm(scale: f64) -> f64 {
    if scale > 0.0 && scale.is_finite() {
        2.0_f64.powi(scale.log2().round() as i32)
    } else {
        1.0
    }
}

fn scaled_gen_eigh(a_mat: &[f64], b_mat: &[f64], n: usize) -> Result<(Vec<f64>, Vec<Vec<f64>>), Error> {
    if n == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let max_a = a_mat.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let max_b = b_mat.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let sa = pow2_norm(max_a);
    let sb = pow2_norm(max_b);
    let a_sc: Vec<f64> = a_mat.iter().map(|&v| v / sa).collect();
    let b_sc: Vec<f64> = b_mat.iter().map(|&v| v / sb).collect();
    let (evals_sc, mut evecs) = dense_gen_eigh(&a_sc, &b_sc, n).map_err(Error::from_kernel)?;
    let ratio = sa / sb;
    let evals: Vec<f64> = evals_sc.into_iter().map(|v| v * ratio).collect();
    // Normalize each eigenvector exactly so v^T B v == 1
    for v in &mut evecs {
        let mut vtbv = 0.0_f64;
        for i in 0..n {
            let mut brow = 0.0_f64;
            for j in 0..n {
                brow += b_mat[i * n + j] * v[j];
            }
            vtbv += v[i] * brow;
        }
        if vtbv > 0.0 {
            let inv = 1.0 / vtbv.sqrt();
            for x in v.iter_mut() {
                *x *= inv;
            }
        }
    }
    Ok((evals, evecs))
}

fn scaled_eigh(a_mat: &[f64], n: usize) -> Result<(Vec<f64>, Vec<Vec<f64>>), Error> {
    if n == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let max_a = a_mat.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let sa = pow2_norm(max_a);
    let a_sc: Vec<f64> = a_mat.iter().map(|&v| v / sa).collect();
    let (evals_sc, evecs) = dense_eigh(&a_sc, n).map_err(Error::from_kernel)?;
    Ok((evals_sc.into_iter().map(|v| v * sa).collect(), evecs))
}

/// Synthesizes a positive-real Foster impedance network from a passive `CircuitRom`.
pub fn synthesize_foster_network(rom: &CircuitRom, opts: &FosterOptions) -> Result<FosterNetwork, Error> {
    let r = rom.k_r.len();
    let n_ports = rom.ports.len();
    if r == 0 || n_ports == 0 {
        return Err(Error::invalid("foster synthesis requires non-empty CircuitRom k_r and ports"));
    }
    if rom.m_r.len() != r || rom.b_r.len() != r {
        return Err(Error::invalid("CircuitRom matrix dimensions (k_r, m_r, b_r) are inconsistent"));
    }
    if rom.k_r.iter().any(|row| row.len() != r)
        || rom.m_r.iter().any(|row| row.len() != r)
        || rom.b_r.iter().any(|row| row.len() != n_ports)
    {
        return Err(Error::invalid("CircuitRom contains ragged matrix rows"));
    }

    // Symmetrize L_rom^{-1} = K_r / MU0 and C_rom = EPS0 * M_r
    let mut l_inv_flat = vec![0.0_f64; r * r];
    let mut c_flat = vec![0.0_f64; r * r];
    for i in 0..r {
        for j in i..r {
            let lk = 0.5 * (rom.k_r[i][j] + rom.k_r[j][i]) / MU0;
            let cm = 0.5 * (rom.m_r[i][j] + rom.m_r[j][i]) * EPS0;
            l_inv_flat[i * r + j] = lk;
            l_inv_flat[j * r + i] = lk;
            c_flat[i * r + j] = cm;
            c_flat[j * r + i] = cm;
        }
    }

    // Verify passivity of M_r (SPD) and K_r (PSD up to numerical roundoff)
    let (c_eigs, c_vecs) = scaled_eigh(&c_flat, r)?;
    let c_max = c_eigs.iter().copied().fold(0.0_f64, f64::max);
    if c_max <= 0.0 || !c_max.is_finite() {
        return Err(Error::invalid("CircuitRom m_r is non-positive; cannot synthesize Foster network"));
    }
    let mut passivity_residual = 0.0_f64;
    let c_tol = 1e-12 * c_max;
    let active_vecs: Vec<Vec<f64>> = c_eigs
        .iter()
        .zip(&c_vecs)
        .filter_map(|(&lam, v)| {
            if lam < -1e-9 * c_max {
                passivity_residual = passivity_residual.max((-lam) / c_max);
            }
            (lam > c_tol).then(|| v.clone())
        })
        .collect();
    if active_vecs.is_empty() {
        return Err(Error::invalid("CircuitRom m_r has zero positive eigenvalues"));
    }

    let r_act = active_vecs.len();
    let (l_flat_act, c_flat_act, b_act) = if r_act == r {
        let mut b_out = Vec::with_capacity(r);
        for row in &rom.b_r {
            b_out.push(row.clone());
        }
        (l_inv_flat, c_flat, b_out)
    } else {
        let mut l_sub = vec![0.0_f64; r_act * r_act];
        let mut c_sub = vec![0.0_f64; r_act * r_act];
        let mut b_sub = vec![vec![0.0_f64; n_ports]; r_act];
        for (a, va) in active_vecs.iter().enumerate() {
            for (p, dst) in b_sub[a].iter_mut().enumerate().take(n_ports) {
                *dst = (0..r).map(|i| va[i] * rom.b_r[i][p]).sum();
            }
            for (b, vb) in active_vecs.iter().enumerate().skip(a) {
                let mut lab = 0.0_f64;
                let mut cab = 0.0_f64;
                for i in 0..r {
                    for j in 0..r {
                        lab += va[i] * l_inv_flat[i * r + j] * vb[j];
                        cab += va[i] * c_flat[i * r + j] * vb[j];
                    }
                }
                l_sub[a * r_act + b] = lab;
                l_sub[b * r_act + a] = lab;
                c_sub[a * r_act + b] = cab;
                c_sub[b * r_act + a] = cab;
            }
        }
        (l_sub, c_sub, b_sub)
    };

    let (omega2, evecs) = scaled_gen_eigh(&l_flat_act, &c_flat_act, r_act)?;
    let om2_max = omega2.iter().copied().fold(0.0_f64, f64::max).max(1.0);
    let mut static_c_inv = vec![vec![0.0_f64; n_ports]; n_ports];
    let mut l_hf_residual_h = vec![vec![0.0_f64; n_ports]; n_ports];
    let mut all_dynamic = Vec::new();
    let w_dc = 2.0 * PI * opts.f_dc_cutoff_hz.max(0.0);

    for (w2, vk) in omega2.into_iter().zip(evecs) {
        if w2 < -1e-9 * om2_max {
            passivity_residual = passivity_residual.max((-w2) / om2_max);
        }
        let w2_clamped = w2.max(0.0);
        let omega_k = w2_clamped.sqrt();
        let freq_hz = omega_k / (2.0 * PI);
        let r_k: Vec<f64> = (0..n_ports).map(|p| (0..r_act).map(|a| vk[a] * b_act[a][p]).sum()).collect();
        let r_norm2: f64 = r_k.iter().map(|v| v * v).sum();
        if r_norm2 <= 0.0 || !r_norm2.is_finite() {
            continue;
        }
        if omega_k <= w_dc {
            for p in 0..n_ports {
                for q in 0..n_ports {
                    static_c_inv[p][q] += r_k[p] * r_k[q];
                }
            }
        } else if freq_hz >= opts.f_min_hz && freq_hz <= opts.f_max_hz {
            let c_f = 1.0 / r_norm2;
            let l_h = r_norm2 / w2_clamped;
            all_dynamic.push(FosterMode { freq_hz, omega_rad_s: omega_k, l_h, c_f, residue_vec: r_k });
        } else {
            for p in 0..n_ports {
                for q in 0..n_ports {
                    l_hf_residual_h[p][q] += (r_k[p] * r_k[q]) / w2_clamped;
                }
            }
        }
    }

    // Cap dynamic modes by proximity to passband center, folding truncated modes into L_hf_residual
    if opts.max_modes > 0 && all_dynamic.len() > opts.max_modes {
        let f_mid = 0.5 * (opts.f_min_hz.max(0.0) + opts.f_max_hz.min(50.0e9));
        let mut indexed: Vec<(usize, f64)> = all_dynamic
            .iter()
            .enumerate()
            .map(|(i, m)| {
                (i, (m.freq_hz - f_mid).abs() / (m.residue_vec.iter().map(|v| v * v).sum::<f64>().max(1e-30)))
            })
            .collect();
        indexed.sort_by(|a, b| a.1.total_cmp(&b.1));
        let keep_set: std::collections::BTreeSet<usize> =
            indexed.into_iter().take(opts.max_modes).map(|(i, _)| i).collect();
        let mut kept = Vec::with_capacity(opts.max_modes);
        for (i, mode) in all_dynamic.into_iter().enumerate() {
            if keep_set.contains(&i) {
                kept.push(mode);
            } else {
                let inv_w2 = 1.0 / (mode.omega_rad_s * mode.omega_rad_s);
                for (row, &rp) in l_hf_residual_h.iter_mut().zip(&mode.residue_vec) {
                    for (dst, &rq) in row.iter_mut().zip(&mode.residue_vec) {
                        *dst += rp * rq * inv_w2;
                    }
                }
            }
        }
        kept.sort_by(|a, b| a.freq_hz.total_cmp(&b.freq_hz));
        all_dynamic = kept;
    } else {
        all_dynamic.sort_by(|a, b| a.freq_hz.total_cmp(&b.freq_hz));
    }

    let c_static_f = if rom.c_port_f.len() == n_ports && rom.c_port_f.iter().all(|row| row.len() == n_ports) {
        rom.c_port_f.clone()
    } else {
        vec![vec![0.0_f64; n_ports]; n_ports]
    };

    Ok(FosterNetwork {
        port_names: rom.ports.iter().map(|p| p.name.clone()).collect(),
        c_static_f,
        static_c_inv,
        l_hf_residual_h,
        modes: all_dynamic,
        passivity_residual,
    })
}

/// Evaluates the synthesized positive-real open-port impedance matrix `Z_open(omega)` (`P x P`, Ohm).
pub fn eval_foster_z_open(net: &FosterNetwork, omega: f64) -> Vec<Vec<C64>> {
    let p = net.port_names.len();
    let mut z = vec![vec![C64::ZERO; p]; p];
    let w2 = omega * omega;
    for (i, z_row) in z.iter_mut().enumerate() {
        for (j, cell) in z_row.iter_mut().enumerate() {
            let im_static = -net.static_c_inv[i][j] / omega.max(1e-30);
            let im_hf = omega * net.l_hf_residual_h[i][j];
            *cell += C64::new(0.0, im_static + im_hf);
        }
    }
    for mode in &net.modes {
        let denom = mode.omega_rad_s * mode.omega_rad_s - w2;
        if denom.abs() <= 1e-30 * mode.omega_rad_s.powi(2).max(1.0) {
            continue;
        }
        let factor = omega / denom;
        for (z_row, &ri) in z.iter_mut().zip(&mode.residue_vec) {
            for (cell, &rj) in z_row.iter_mut().zip(&mode.residue_vec) {
                *cell += C64::new(0.0, factor * ri * rj);
            }
        }
    }
    z
}

/// Evaluates the direct lossless open-port impedance `Z_open(omega) = i omega mu_0 B_r^T (K_r - k_0^2 M_r)^{-1} B_r`.
pub fn eval_rom_z_open(rom: &CircuitRom, omega: f64) -> Result<Vec<Vec<C64>>, Error> {
    let r = rom.k_r.len();
    let p_ports = rom.ports.len();
    if r == 0 || p_ports == 0 {
        return Err(Error::invalid("eval_rom_z_open requires non-empty CircuitRom"));
    }
    let k0 = omega / C0;
    let mut a_mat = vec![c(0.0, 0.0); r * r];
    for i in 0..r {
        for j in 0..r {
            a_mat[i * r + j] = c(rom.k_r[i][j] - k0 * k0 * rom.m_r[i][j], 0.0);
        }
    }
    let rhs: Vec<Vec<C>> = (0..p_ports).map(|p| (0..r).map(|a| c(rom.b_r[a][p], 0.0)).collect()).collect();
    let sol = solve_dense_complex_multi(&a_mat, &rhs, r)
        .ok_or_else(|| Error::invalid("singular lossless CircuitRom impedance matrix at evaluation frequency"))?;
    let mut out = vec![vec![C64::ZERO; p_ports]; p_ports];
    for (i, out_row) in out.iter_mut().enumerate() {
        for (j, cell) in out_row.iter_mut().enumerate() {
            let mut dot = c(0.0, 0.0);
            for (b_row, &sj) in rom.b_r.iter().zip(&sol[j]) {
                dot += c(b_row[i], 0.0) * sj;
            }
            let z_ij = c(0.0, omega * MU0) * dot;
            *cell = C64::new(z_ij.re, z_ij.im);
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use nyx_physics::RomPort;

    fn port(name: &str) -> RomPort {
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
    fn foster_one_and_two_port_lossless_roms_reproduce_open_impedance_and_passivity() {
        // Two-port lossless CircuitRom with one DC capacitive mode + two dynamic resonator modes
        let c_q0 = 72.0e-15;
        let c_q1 = 68.0e-15;
        let c_g0: f64 = 2.0e-15;
        let c_g1: f64 = -1.6e-15; // negative off-diagonal coupling across second port!
        let c_r1 = 55.0e-15;
        let c_r2 = 42.0e-15;
        let w1 = 2.0 * PI * 6.3e9;
        let w2 = 2.0 * PI * 9.8e9;
        let rom = CircuitRom {
            ports: vec![port("p1"), port("p2")],
            r_static: 1,
            r_dyn: 3,
            k_r: vec![
                vec![0.0; 4],
                vec![0.0; 4],
                vec![0.0, 0.0, MU0 * w1 * w1 * (c_r1 + c_g0.abs() + c_g1.abs()), 0.0],
                vec![0.0, 0.0, 0.0, MU0 * w2 * w2 * c_r2],
            ],
            c_r: Vec::new(),
            m_r: vec![
                vec![(c_q0 + c_g0.abs()) / EPS0, -1.2e-15 / EPS0, -c_g0 / EPS0, 0.4e-15 / EPS0],
                vec![-1.2e-15 / EPS0, (c_q1 + c_g1.abs()) / EPS0, -c_g1 / EPS0, -0.7e-15 / EPS0],
                vec![-c_g0 / EPS0, -c_g1 / EPS0, (c_r1 + c_g0.abs() + c_g1.abs()) / EPS0, 0.0],
                vec![0.4e-15 / EPS0, -0.7e-15 / EPS0, 0.0, c_r2 / EPS0],
            ],
            b_r: vec![vec![1.0, 0.0], vec![0.0, 1.0], vec![0.0, 0.0], vec![0.0, 0.0]],
            c_port_f: vec![vec![c_q0, 1.2e-15], vec![1.2e-15, c_q1]],
            modes: Vec::new(),
        };

        let net = synthesize_foster_network(&rom, &FosterOptions::default()).unwrap();
        assert_eq!(net.passivity_residual, 0.0);
        assert_eq!(net.modes.len(), 2);
        for m in &net.modes {
            assert!(m.l_h > 0.0 && m.c_f > 0.0 && m.freq_hz > 1.0e9);
        }

        for f_ghz in [3.5, 5.2, 7.6, 8.9] {
            let omega = 2.0 * PI * f_ghz * 1e9;
            let z_fos = eval_foster_z_open(&net, omega);
            let z_ref = eval_rom_z_open(&rom, omega).unwrap();
            for p in 0..2 {
                for q in 0..2 {
                    let rel = (z_fos[p][q] - z_ref[p][q]).norm() / z_ref[p][q].norm().max(1.0);
                    assert!(rel < 1e-10, "f={f_ghz} GHz ({p},{q}) rel_err={rel:.2e}");
                }
            }
        }
    }
}
