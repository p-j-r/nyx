// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Positive-real multi-port Foster impedance synthesis from passive `CircuitRom` operators and
//! broadband `DrivenPortData` via rational Vector Fitting (`macromodel`), Cayley KYP/Youla
//! passivity certification, Cauchy pole-residue extraction, and out-of-band susceptance folding.

use crate::circuit::fem_bridge::circuit_spec_from_rom;
use crate::circuit::kyp::state_space_from_circuit_rom;
use crate::epr::project_rom_modes;
use crate::macromodel::{eval_macromodel_s, fit_s_macromodel, MacromodelOptions, MacromodelReport};
use crate::passivity::{certify_kyp_and_youla_factor, solve_real_mat, sym_eigh_scaled, KypCertificate, StateSpaceSystem};
use femcore::linalg::csr::{c, C};
use femcore::linalg::dense::{schur, Dense};
use femcore::linalg::driver::{dense_eigh, dense_gen_eigh, thin_svd_f64};
use femcore::linalg::faer_glue::generalized_eig_c64;
use femcore::linalg::prom::solve_dense_complex_multi;
use femcore::linalg::scalar::{Scalar, C64};
use nyx_physics::{CircuitRom, CircuitSpec, DiagnosticSeverity, DiagnosticWarning, DrivenPortData, Error, RomPort};
use serde::{Deserialize, Serialize};
use serde_json::Value;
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

fn default_true_flag() -> bool {
    true
}

fn default_port_f_max_hz() -> f64 {
    50.0e9
}

fn default_port_max_modes() -> usize {
    16
}

fn default_port_f_dc_cutoff_hz() -> f64 {
    1.0e6
}

fn default_port_max_vf_iters() -> usize {
    18
}

fn default_rank1_warning_ratio() -> f64 {
    1.0e-3
}

/// Configuration options for synthesizing passive Foster / `CircuitRom` networks directly from broadband `DrivenPortData`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PortFosterOptions {
    /// Minimum dynamic mode frequency retained as an explicit LC pole (Hz).
    #[serde(default)]
    pub f_min_hz: f64,
    /// Maximum dynamic mode frequency retained as an explicit LC pole (Hz).
    #[serde(default = "default_port_f_max_hz")]
    pub f_max_hz: f64,
    /// Maximum number of explicit dynamic Foster poles retained (sorted nearest passband / lowest frequency).
    #[serde(default = "default_port_max_modes")]
    pub max_modes: usize,
    /// Modes below this frequency (Hz) are folded into the quasi-static capacitive pole `static_c_inv`.
    #[serde(default = "default_port_f_dc_cutoff_hz")]
    pub f_dc_cutoff_hz: f64,
    /// Optional Vector Fitting pole count (`None` picks an adaptive order up to `freqs_hz.len() - 1`).
    #[serde(default)]
    pub vf_order: Option<usize>,
    /// Maximum Relaxed Vector Fitting iterations passed to `fit_s_macromodel`.
    #[serde(default = "default_port_max_vf_iters")]
    pub max_vf_iters: usize,
    /// Emit diagonal `c_r` damping rows in `circuit_rom` when genuine modal loss (`gamma_k > 1e-7 omega_k`) is present.
    #[serde(default = "default_true_flag")]
    pub include_loss_c_r: bool,
    /// Warn with `"foster_non_rank1_residue"` when residue SVD singular-value ratio `sigma_2 / sigma_1` exceeds this threshold.
    #[serde(default = "default_rank1_warning_ratio")]
    pub rank1_warning_ratio: f64,
    /// Optional JSON parameters forwarded to `circuit_spec_from_rom` to construct `PortFosterResult::circuit_spec`.
    #[serde(default)]
    pub spec_params: Option<Value>,
}

impl Default for PortFosterOptions {
    fn default() -> Self {
        Self {
            f_min_hz: 0.0,
            f_max_hz: default_port_f_max_hz(),
            max_modes: default_port_max_modes(),
            f_dc_cutoff_hz: default_port_f_dc_cutoff_hz(),
            vf_order: None,
            max_vf_iters: default_port_max_vf_iters(),
            include_loss_c_r: true,
            rank1_warning_ratio: default_rank1_warning_ratio(),
            spec_params: None,
        }
    }
}

/// SVD rank-1 purity diagnostic for a synthesized Foster impedance pole.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PortFosterDiagnostic {
    pub freq_hz: f64,
    pub sigma1: f64,
    pub sigma2: f64,
    pub rank1_leak_ratio: f64,
    pub retained: bool,
}

/// Complete passive multi-port synthesis result bridging broadband `DrivenPortData` to `FosterNetwork`,
/// `CircuitRom`, global KYP/Youla passivity certificates, and optional `CircuitSpec`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PortFosterResult {
    pub foster: FosterNetwork,
    pub circuit_rom: CircuitRom,
    pub macromodel: MacromodelReport,
    pub kyp_certificate: KypCertificate,
    pub diagnostics: Vec<PortFosterDiagnostic>,
    pub warnings: Vec<DiagnosticWarning>,
    pub circuit_spec: Option<CircuitSpec>,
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

fn solve_complex_multi_c64(a: &[Vec<C64>], rhs_cols: &[Vec<C64>]) -> Option<Vec<Vec<C64>>> {
    let n = a.len();
    if n == 0 {
        return Some(vec![Vec::new(); rhs_cols.len()]);
    }
    let mut a_flat = Vec::with_capacity(n * n);
    for row in a {
        for &v in row {
            a_flat.push(c(v.re, v.im));
        }
    }
    let rhs: Vec<Vec<C>> = rhs_cols
        .iter()
        .map(|col| col.iter().map(|&v| c(v.re, v.im)).collect())
        .collect();
    let sol = solve_dense_complex_multi(&a_flat, &rhs, n)?;
    Some(
        sol.into_iter()
            .map(|col| col.into_iter().map(|v| C64::new(v.re, v.im)).collect())
            .collect(),
    )
}

fn complex_sqrt_c64(z: C64) -> C64 {
    let r = z.norm();
    if r == 0.0 {
        return C64::ZERO;
    }
    let half_angle = 0.5 * z.im.atan2(z.re);
    let mag = r.sqrt();
    C64::new(mag * half_angle.cos(), mag * half_angle.sin())
}

fn sym_psd_project(mat: &[Vec<f64>], rel_clip: f64) -> Result<Vec<Vec<f64>>, Error> {
    let n = mat.len();
    if n == 0 {
        return Ok(Vec::new());
    }
    let (eigs, vecs) = sym_eigh_scaled(mat)?;
    let max_eig = eigs.iter().copied().fold(0.0_f64, f64::max);
    let clip = rel_clip * max_eig.max(0.0);
    let mut out = vec![vec![0.0_f64; n]; n];
    for (lam, v) in eigs.iter().zip(&vecs) {
        if *lam > clip {
            for i in 0..n {
                for j in 0..n {
                    out[i][j] += *lam * v[i] * v[j];
                }
            }
        }
    }
    Ok(out)
}

fn symmetrize_real(mat: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = mat.len();
    let mut out = vec![vec![0.0_f64; n]; n];
    for i in 0..n {
        for j in i..n {
            let s = 0.5 * (mat[i][j] + mat[j][i]);
            out[i][j] = s;
            out[j][i] = s;
        }
    }
    out
}

fn invert_spd_if_well_conditioned(mat: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = mat.len();
    if n == 0 {
        return Vec::new();
    }
    let Ok((eigs, vecs)) = sym_eigh_scaled(mat) else {
        return vec![vec![0.0_f64; n]; n];
    };
    let max_eig = eigs.iter().copied().fold(0.0_f64, f64::max);
    let min_eig = eigs.iter().copied().fold(f64::INFINITY, f64::min);
    if max_eig <= 0.0 || min_eig <= 1.0e-10 * max_eig {
        return vec![vec![0.0_f64; n]; n];
    }
    let mut inv = vec![vec![0.0_f64; n]; n];
    for (lam, v) in eigs.iter().zip(&vecs) {
        let w = 1.0 / *lam;
        for i in 0..n {
            for j in 0..n {
                inv[i][j] += w * v[i] * v[j];
            }
        }
    }
    inv
}

fn z_or_y_to_s_dense(mat: &[Vec<C64>], r0: &[f64], is_y: bool) -> Result<Dense<C64>, Error> {
    let p = r0.len();
    let mut lhs = vec![vec![C64::ZERO; p]; p];
    let mut rhs = vec![vec![C64::ZERO; p]; p];
    for i in 0..p {
        for j in 0..p {
            let scale = (r0[i] * r0[j]).sqrt();
            let norm_v = if is_y { mat[i][j] * scale } else { mat[i][j] / scale };
            let eye = if i == j { C64::ONE } else { C64::ZERO };
            lhs[i][j] = eye + norm_v;
            rhs[j][i] = if is_y { eye - norm_v } else { norm_v - eye };
        }
    }
    let sol = solve_complex_multi_c64(&lhs, &rhs)
        .ok_or_else(|| Error::invalid("singular Z/Y to S Cayley conversion matrix in DrivenPortData"))?;
    Ok(Dense::from_fn(p, p, |i, j| sol[j][i]))
}

fn decode_c64_plane(plane: &[Vec<[f64; 2]>], p: usize, ctx: &str) -> Result<Vec<Vec<C64>>, Error> {
    if plane.len() != p || plane.iter().any(|row| row.len() != p) {
        return Err(Error::invalid(format!("DrivenPortData.{ctx} plane does not match {p}x{p}")));
    }
    Ok(plane
        .iter()
        .map(|row| row.iter().map(|&[re, im]| C64::new(re, im)).collect())
        .collect())
}

fn plane_has_nonzero_signal(planes: &[Vec<Vec<[f64; 2]>>]) -> bool {
    planes
        .iter()
        .flatten()
        .flatten()
        .any(|&[re, im]| re.abs() > 0.0 || im.abs() > 0.0)
}

type ExtractedPortData = (Vec<String>, Vec<f64>, Vec<Dense<C64>>, Vec<f64>);

fn extract_uniform_s_and_r0(ports: &DrivenPortData) -> Result<ExtractedPortData, Error> {
    ports.validate_finite()?;
    let p = ports.ports.len();
    let nf = ports.freqs_hz.len();
    if p == 0 {
        return Err(Error::invalid("DrivenPortData contains no ports"));
    }
    if nf < 2 {
        return Err(Error::invalid("DrivenPortData requires at least 2 frequency points for rational synthesis"));
    }
    let mut order_idx: Vec<usize> = (0..nf).collect();
    order_idx.sort_by(|&a, &b| ports.freqs_hz[a].total_cmp(&ports.freqs_hz[b]));
    for w in order_idx.windows(2) {
        if (ports.freqs_hz[w[0]] - ports.freqs_hz[w[1]]).abs() <= 0.0 {
            return Err(Error::invalid("DrivenPortData.freqs_hz contains duplicate frequencies"));
        }
    }
    if ports.freqs_hz[order_idx[0]] < 0.0 {
        return Err(Error::invalid("DrivenPortData.freqs_hz must be non-negative"));
    }
    let freqs_hz: Vec<f64> = order_idx.iter().map(|&i| ports.freqs_hz[i]).collect();

    // Target uniform real reference impedance r0
    let mut r0 = vec![50.0_f64; p];
    if !ports.z0_ohm.is_empty() {
        let mid_row = &ports.z0_ohm[ports.z0_ohm.len() / 2];
        if mid_row.len() != p {
            return Err(Error::invalid(format!("DrivenPortData.z0_ohm column count {} != P={p}", mid_row.len())));
        }
        for (j, &[re, _im]) in mid_row.iter().enumerate() {
            r0[j] = if re > 0.0 && re.is_finite() { re } else { 50.0 };
        }
    }
    let uniform_real_r0 = ports.z0_ohm.is_empty()
        || ports.z0_ohm.iter().all(|row| {
            row.len() == p
                && row.iter().enumerate().all(|(j, &[re, im])| {
                    im.abs() <= 1.0e-12 * re.abs().max(1.0) && (re - r0[j]).abs() <= 1.0e-12 * r0[j]
                })
        });

    let has_s = ports.s_matrix.len() == nf && plane_has_nonzero_signal(&ports.s_matrix);
    let has_z = ports.z_matrix.len() == nf && plane_has_nonzero_signal(&ports.z_matrix);
    let has_y = ports.y_matrix.len() == nf && plane_has_nonzero_signal(&ports.y_matrix);

    let mut s_mats = Vec::with_capacity(nf);
    if uniform_real_r0 && (has_s || (!has_z && !has_y && ports.s_matrix.len() == nf)) {
        for &k in &order_idx {
            let s_k = decode_c64_plane(&ports.s_matrix[k], p, "s_matrix")?;
            s_mats.push(Dense::from_fn(p, p, |i, j| s_k[i][j]));
        }
    } else if has_z {
        for &k in &order_idx {
            let z_k = decode_c64_plane(&ports.z_matrix[k], p, "z_matrix")?;
            s_mats.push(z_or_y_to_s_dense(&z_k, &r0, false)?);
        }
    } else if has_y {
        for &k in &order_idx {
            let y_k = decode_c64_plane(&ports.y_matrix[k], p, "y_matrix")?;
            s_mats.push(z_or_y_to_s_dense(&y_k, &r0, true)?);
        }
    } else if ports.s_matrix.len() == nf {
        // Varying or complex z0_ohm in S: Cayley-transform to Z(f) then re-normalize to uniform real r0
        for &k in &order_idx {
            let s_k = decode_c64_plane(&ports.s_matrix[k], p, "s_matrix")?;
            let z0_row = if ports.z0_ohm.len() == nf {
                &ports.z0_ohm[k]
            } else if !ports.z0_ohm.is_empty() {
                &ports.z0_ohm[0]
            } else {
                return Err(Error::invalid("DrivenPortData.z0_ohm missing"));
            };
            if z0_row.len() != p {
                return Err(Error::invalid("DrivenPortData.z0_ohm length mismatch"));
            }
            let z0_sqrt: Vec<C64> = z0_row.iter().map(|&[re, im]| complex_sqrt_c64(C64::new(re, im))).collect();
            let mut lhs = vec![vec![C64::ZERO; p]; p];
            let mut rhs = vec![vec![C64::ZERO; p]; p];
            for i in 0..p {
                for j in 0..p {
                    let eye = if i == j { C64::ONE } else { C64::ZERO };
                    lhs[i][j] = eye - s_k[i][j];
                    rhs[j][i] = eye + s_k[i][j];
                }
            }
            let w = solve_complex_multi_c64(&lhs, &rhs)
                .ok_or_else(|| Error::invalid("singular (I - S) while re-normalizing varying z0_ohm"))?;
            let mut z_k = vec![vec![C64::ZERO; p]; p];
            for i in 0..p {
                for j in 0..p {
                    z_k[i][j] = z0_sqrt[i] * w[j][i] * z0_sqrt[j];
                }
            }
            s_mats.push(z_or_y_to_s_dense(&z_k, &r0, false)?);
        }
    } else {
        return Err(Error::invalid("DrivenPortData carries neither S, Z, nor Y matrices of length freqs_hz"));
    }

    Ok((ports.ports.clone(), freqs_hz, s_mats, r0))
}

fn max_sigma_on_s_mats(s_mats: &[Dense<C64>], p: usize) -> Result<f64, Error> {
    let mut max_sv = 0.0_f64;
    let mut row_buf = vec![0.0_f64; 4 * p * p];
    for s in s_mats {
        row_buf.fill(0.0);
        // Realified 2P x 2P matrix [[Re S, -Im S], [Im S, Re S]] has exact singular value pairs of S
        let two_p = 2 * p;
        for i in 0..p {
            for j in 0..p {
                let v = s[(i, j)];
                row_buf[i * two_p + j] = v.re;
                row_buf[i * two_p + (p + j)] = -v.im;
                row_buf[(p + i) * two_p + j] = v.im;
                row_buf[(p + i) * two_p + (p + j)] = v.re;
            }
        }
        let (sv, _, _) = thin_svd_f64(&row_buf, two_p, two_p).map_err(Error::from_kernel)?;
        if let Some(&s0) = sv.first() {
            max_sv = max_sv.max(s0);
        }
    }
    Ok(max_sv)
}

fn scale_macromodel_strictly_passive(report: &mut MacromodelReport, peak_sigma: f64) {
    if peak_sigma <= 1.0 {
        return;
    }
    let alpha = (1.0 - 1.0e-12) / peak_sigma;
    for row in &mut report.state_space.c {
        for v in row {
            *v *= alpha;
        }
    }
    for row in &mut report.state_space.d {
        for v in row {
            *v *= alpha;
        }
    }
    for row in &mut report.d_matrix {
        for v in row {
            *v *= alpha;
        }
    }
    for pr in &mut report.poles_and_residues {
        for row in &mut pr.residue_re {
            for v in row {
                *v *= alpha;
            }
        }
        for row in &mut pr.residue_im {
            for v in row {
                *v *= alpha;
            }
        }
    }
    report.passivity.max_sigma_after = peak_sigma * alpha;
    report.passivity.was_enforced = true;
    report.passivity.is_globally_passive = true;
}

fn fit_best_s_macromodel(
    port_names: &[String],
    freqs_hz: &[f64],
    s_mats: &[Dense<C64>],
    r0: &[f64],
    opts: &PortFosterOptions,
) -> Result<MacromodelReport, Error> {
    let p = port_names.len();
    let nf = freqs_hz.len();
    let max_ord = nf.saturating_sub(1).clamp(1, 24);
    let candidate_orders: Vec<usize> = if let Some(ord) = opts.vf_order {
        vec![ord.clamp(1, nf.saturating_sub(1).max(1))]
    } else {
        let base = (2 * p + 4).clamp(2, max_ord).min(max_ord);
        let mut cands = vec![base];
        for o in [8usize, 12, 16, 20, 24] {
            let co = o.min(max_ord);
            if !cands.contains(&co) {
                cands.push(co);
            }
        }
        cands
    };

    let mut best: Option<MacromodelReport> = None;
    for ord in candidate_orders {
        let mm_opts = MacromodelOptions {
            order: ord,
            max_vf_iters: opts.max_vf_iters.max(6),
            enforce_passivity: true,
            enforce_reciprocal: Some(true),
            z0_ohm: Some(r0.to_vec()),
            model_name: "foster_port_vf".into(),
            max_passivity_iters: 32,
        };
        if let Ok(mut rep) = fit_s_macromodel(port_names, freqs_hz, s_mats, &mm_opts) {
            let s_eval = eval_macromodel_s(&rep, freqs_hz)?;
            let grid_peak = max_sigma_on_s_mats(&s_eval, p)?;
            let peak = rep.passivity.max_sigma_after.max(grid_peak);
            if peak > 1.0 {
                scale_macromodel_strictly_passive(&mut rep, peak);
            }
            let rms = rep.final_rms_err;
            let replace = match &best {
                None => true,
                Some(prev) => {
                    (rep.passivity.is_globally_passive && !prev.passivity.is_globally_passive)
                        || (rep.passivity.is_globally_passive == prev.passivity.is_globally_passive
                            && rms < prev.final_rms_err)
                }
            };
            if replace {
                best = Some(rep);
            }
            if opts.vf_order.is_some() || rms <= 1.0e-5 {
                break;
            }
        }
    }

    best.ok_or_else(|| Error::invalid("Vector Fitting failed to produce a valid scattering macromodel"))
}

#[allow(clippy::needless_range_loop)]
fn eval_ss_z_open(sys: &StateSpaceSystem, r0: &[f64], s: C64, omega_scale: f64) -> Option<Vec<Vec<C64>>> {
    let nx = sys.a.len();
    let p = r0.len();
    let w_sc = omega_scale.max(1.0);
    let s_n = s.scale(1.0 / w_sc);

    let mut s_val = vec![vec![C64::ZERO; p]; p];
    for i in 0..p {
        for j in 0..p {
            s_val[i][j] = C64::new(sys.d[i][j], 0.0);
        }
    }
    if nx > 0 {
        let mut lhs = vec![vec![C64::ZERO; nx]; nx];
        for i in 0..nx {
            for j in 0..nx {
                let a_ij = sys.a[i][j] / w_sc;
                lhs[i][j] = if i == j { s_n - C64::new(a_ij, 0.0) } else { C64::new(-a_ij, 0.0) };
            }
        }
        let rhs: Vec<Vec<C64>> = (0..p)
            .map(|col| (0..nx).map(|row| C64::new(sys.b[row][col], 0.0)).collect())
            .collect();
        let x = solve_complex_multi_c64(&lhs, &rhs)?;
        for i in 0..p {
            for j in 0..p {
                let mut acc = C64::ZERO;
                for k in 0..nx {
                    acc += C64::new(sys.c[i][k] / w_sc, 0.0) * x[j][k];
                }
                s_val[i][j] += acc;
            }
        }
    }

    let mut lhs_p = vec![vec![C64::ZERO; p]; p];
    let mut rhs_p = vec![vec![C64::ZERO; p]; p];
    for i in 0..p {
        for j in 0..p {
            let eye = if i == j { C64::ONE } else { C64::ZERO };
            lhs_p[i][j] = eye - s_val[i][j];
            rhs_p[j][i] = eye + s_val[i][j];
        }
    }
    let w_mat = solve_complex_multi_c64(&lhs_p, &rhs_p)?;
    let mut z_out = vec![vec![C64::ZERO; p]; p];
    for i in 0..p {
        for j in 0..p {
            z_out[i][j] = w_mat[j][i].scale((r0[i] * r0[j]).sqrt());
        }
    }
    Some(z_out)
}

#[allow(clippy::needless_range_loop)]
fn extract_z_open_poles(sys: &StateSpaceSystem, omega_scale: f64) -> Result<Vec<C64>, Error> {
    let nx = sys.a.len();
    let p = sys.d.len();
    if nx == 0 {
        return Ok(Vec::new());
    }
    let w_sc = omega_scale.max(1.0);
    let mut m_mat = vec![vec![0.0_f64; p]; p];
    let mut m_flat = Vec::with_capacity(p * p);
    for i in 0..p {
        for j in 0..p {
            let v = (if i == j { 1.0 } else { 0.0 }) - sys.d[i][j];
            m_mat[i][j] = v;
            m_flat.push(v);
        }
    }
    let (sv_m, _, _) = thin_svd_f64(&m_flat, p, p).map_err(Error::from_kernel)?;
    let min_sv_m = sv_m.last().copied().unwrap_or(0.0);

    if min_sv_m > 1.0e-4 {
        let mut eye = vec![vec![0.0_f64; p]; p];
        for i in 0..p {
            eye[i][i] = 1.0;
        }
        let m_inv = solve_real_mat(&m_mat, &eye)?;
        let a_n: Vec<Vec<f64>> = sys.a.iter().map(|r| r.iter().map(|&v| v / w_sc).collect()).collect();
        let c_n: Vec<Vec<f64>> = sys.c.iter().map(|r| r.iter().map(|&v| v / w_sc).collect()).collect();
        let mut a_z = a_n;
        for i in 0..nx {
            for j in 0..nx {
                let mut sum = 0.0;
                for q in 0..p {
                    let b_iq = sys.b[i][q];
                    if b_iq == 0.0 {
                        continue;
                    }
                    for r_idx in 0..p {
                        sum += b_iq * m_inv[q][r_idx] * c_n[r_idx][j];
                    }
                }
                a_z[i][j] += sum;
            }
        }
        let dense = Dense::from_fn(nx, nx, |i, j| C64::new(a_z[i][j], 0.0));
        let (t, _) = schur(&dense).map_err(|e| Error::from_kernel(e.to_string()))?;
        return Ok((0..nx).map(|i| t[(i, i)].scale(w_sc)).collect());
    }

    let dim = nx + p;
    let mut a_p = Dense::<C64>::zeros(dim, dim);
    let mut e_p = Dense::<C64>::zeros(dim, dim);
    for i in 0..nx {
        e_p[(i, i)] = C64::ONE;
        for j in 0..nx {
            a_p[(i, j)] = C64::new(sys.a[i][j] / w_sc, 0.0);
        }
        for q in 0..p {
            a_p[(i, nx + q)] = C64::new(sys.b[i][q], 0.0);
        }
    }
    for q in 0..p {
        for j in 0..nx {
            a_p[(nx + q, j)] = C64::new(-sys.c[q][j] / w_sc, 0.0);
        }
        for r_idx in 0..p {
            a_p[(nx + q, nx + r_idx)] = C64::new(m_mat[q][r_idx], 0.0);
        }
    }
    let (lams, _) = generalized_eig_c64(&a_p, &e_p).map_err(|e| Error::from_kernel(e.to_string()))?;
    Ok(lams
        .into_iter()
        .filter(|lam| lam.is_finite() && lam.norm() < 1.0e5)
        .map(|lam| lam.scale(w_sc))
        .collect())
}

fn contour_residue_z_open(
    sys: &StateSpaceSystem,
    r0: &[f64],
    omega_scale: f64,
    center: C64,
    radius: f64,
) -> Option<Vec<Vec<C64>>> {
    const N_QUAD: usize = 32;
    let p = r0.len();
    for &scale in &[1.0_f64, 0.73, 0.59] {
        let rho = radius * scale;
        let mut accum = vec![vec![C64::ZERO; p]; p];
        let mut ok = true;
        for m in 0..N_QUAD {
            let theta = 2.0 * PI * (m as f64) / (N_QUAD as f64);
            let dz = C64::new(rho * theta.cos(), rho * theta.sin());
            if let Some(z) = eval_ss_z_open(sys, r0, center + dz, omega_scale) {
                for i in 0..p {
                    for j in 0..p {
                        accum[i][j] += z[i][j] * dz;
                    }
                }
            } else {
                ok = false;
                break;
            }
        }
        if ok {
            let inv = 1.0 / (N_QUAD as f64);
            for row in &mut accum {
                for cell in row {
                    *cell = cell.scale(inv);
                }
            }
            return Some(accum);
        }
    }
    None
}

fn eval_port_foster_model_z(
    static_c_inv: &[Vec<f64>],
    l_hf_residual_h: &[Vec<f64>],
    modes: &[(FosterMode, f64)],
    omega: f64,
) -> Vec<Vec<C64>> {
    let p = static_c_inv.len();
    let mut z = vec![vec![C64::ZERO; p]; p];
    let w2 = omega * omega;
    for i in 0..p {
        for j in 0..p {
            let im_static = -static_c_inv[i][j] / omega.max(1e-30);
            let im_hf = omega * l_hf_residual_h[i][j];
            z[i][j] = C64::new(0.0, im_static + im_hf);
        }
    }
    for (mode, gamma_k) in modes {
        let denom = C64::new(mode.omega_rad_s * mode.omega_rad_s - w2, omega * *gamma_k);
        if denom.norm() <= 1.0e-30 * mode.omega_rad_s.powi(2).max(1.0) {
            continue;
        }
        let factor = C64::new(0.0, omega) / denom;
        for (z_row, &ri) in z.iter_mut().zip(&mode.residue_vec) {
            for (cell, &rj) in z_row.iter_mut().zip(&mode.residue_vec) {
                *cell += factor.scale(ri * rj);
            }
        }
    }
    z
}

fn fold_background_susceptance(
    sys: &StateSpaceSystem,
    r0: &[f64],
    omega_scale: f64,
    freqs_hz: &[f64],
    modes: &[(FosterMode, f64)],
    static_c_inv: &mut Vec<Vec<f64>>,
    l_hf_residual_h: &mut Vec<Vec<f64>>,
) -> Result<(), Error> {
    let p = r0.len();
    let f_lo = freqs_hz.iter().copied().filter(|&f| f > 0.0).fold(f64::INFINITY, f64::min);
    let f_hi = freqs_hz.iter().copied().fold(0.0_f64, f64::max);
    if !f_lo.is_finite() || f_hi <= f_lo {
        *static_c_inv = sym_psd_project(static_c_inv, 1.0e-13)?;
        *l_hf_residual_h = sym_psd_project(l_hf_residual_h, 1.0e-13)?;
        return Ok(());
    }

    let mut grid_f = freqs_hz.iter().copied().filter(|&f| f > 0.0).collect::<Vec<f64>>();
    for k in 0..=24 {
        let t = (k as f64) / 24.0;
        let f = f_lo * (f_hi / f_lo).powf(t);
        grid_f.push(f);
    }
    grid_f.sort_by(|a, b| a.total_cmp(b));
    grid_f.dedup_by(|a, b| (*a - *b).abs() <= 1.0e-9 * (*b).max(1.0));

    let mut samples: Vec<(f64, Vec<Vec<f64>>)> = Vec::new();
    let mut z_model_sq = 0.0_f64;
    let mut err_before_sq = 0.0_f64;
    for f in grid_f {
        let omega = 2.0 * PI * f;
        if modes
            .iter()
            .any(|(m, _)| (omega - m.omega_rad_s).abs() <= 0.02 * m.omega_rad_s.max(1.0))
        {
            continue;
        }
        let Some(z_m) = eval_ss_z_open(sys, r0, C64::new(0.0, omega), omega_scale) else {
            continue;
        };
        let z_f = eval_port_foster_model_z(static_c_inv, l_hf_residual_h, modes, omega);
        let mut dx = vec![vec![0.0_f64; p]; p];
        for i in 0..p {
            for j in 0..p {
                let d_im = 0.5 * ((z_m[i][j].im - z_f[i][j].im) + (z_m[j][i].im - z_f[j][i].im));
                dx[i][j] = d_im;
                z_model_sq += z_m[i][j].norm_sqr();
                err_before_sq += d_im * d_im;
            }
        }
        samples.push((omega, dx));
    }

    if samples.len() >= 2 && err_before_sq.sqrt() > 1.0e-6 * z_model_sq.sqrt().max(1.0) {
        let w_min = samples[0].0;
        let w_max = samples[samples.len() - 1].0;
        let w_ref = (w_min * w_max).sqrt().max(1.0);
        let bw_ratio = w_max / w_min.max(1.0);

        let mut delta_c = vec![vec![0.0_f64; p]; p];
        let mut delta_l = vec![vec![0.0_f64; p]; p];

        if bw_ratio >= 1.25 {
            let mut g11 = 0.0;
            let mut g12 = 0.0;
            let mut g22 = 0.0;
            for &(w, _) in &samples {
                let u = w / w_ref;
                let p1 = -1.0 / u;
                let p2 = u;
                g11 += p1 * p1;
                g12 += p1 * p2;
                g22 += p2 * p2;
            }
            let det = g11 * g22 - g12 * g12;
            if det > 1.0e-12 * g11 * g22 {
                for i in 0..p {
                    for j in i..p {
                        let mut b1 = 0.0;
                        let mut b2 = 0.0;
                        for (w, dx) in &samples {
                            let u = *w / w_ref;
                            b1 += (-1.0 / u) * dx[i][j];
                            b2 += u * dx[i][j];
                        }
                        let dc = (g22 * b1 - g12 * b2) / det * w_ref;
                        let dl = (-g12 * b1 + g11 * b2) / det / w_ref;
                        delta_c[i][j] = dc;
                        delta_c[j][i] = dc;
                        delta_l[i][j] = dl;
                        delta_l[j][i] = dl;
                    }
                }
            }
        } else {
            // Narrowband: regress capacitive or inductive individually based on residual sign
            let mut dc_only = vec![vec![0.0_f64; p]; p];
            let mut dl_only = vec![vec![0.0_f64; p]; p];
            let mut s_c11 = 0.0;
            let mut s_l22 = 0.0;
            for &(w, _) in &samples {
                s_c11 += 1.0 / (w * w);
                s_l22 += w * w;
            }
            for i in 0..p {
                for j in i..p {
                    let mut bc = 0.0;
                    let mut bl = 0.0;
                    for (w, dx) in &samples {
                        bc += (-1.0 / *w) * dx[i][j];
                        bl += *w * dx[i][j];
                    }
                    let dc = bc / s_c11;
                    let dl = bl / s_l22;
                    dc_only[i][j] = dc;
                    dc_only[j][i] = dc;
                    dl_only[i][j] = dl;
                    dl_only[j][i] = dl;
                }
            }
            let mut err_c = 0.0;
            let mut err_l = 0.0;
            for (w, dx) in &samples {
                for i in 0..p {
                    for j in 0..p {
                        let ec = dx[i][j] + dc_only[i][j] / *w;
                        let el = dx[i][j] - *w * dl_only[i][j];
                        err_c += ec * ec;
                        err_l += el * el;
                    }
                }
            }
            if err_c <= err_l {
                delta_c = dc_only;
            } else {
                delta_l = dl_only;
            }
        }

        let mut cand_c = vec![vec![0.0_f64; p]; p];
        let mut cand_l = vec![vec![0.0_f64; p]; p];
        for i in 0..p {
            for j in 0..p {
                cand_c[i][j] = static_c_inv[i][j] + delta_c[i][j];
                cand_l[i][j] = l_hf_residual_h[i][j] + delta_l[i][j];
            }
        }
        cand_c = sym_psd_project(&cand_c, 1.0e-13)?;
        cand_l = sym_psd_project(&cand_l, 1.0e-13)?;

        let mut err_after_sq = 0.0_f64;
        for (w, dx) in &samples {
            for i in 0..p {
                for j in 0..p {
                    let pred = -(cand_c[i][j] - static_c_inv[i][j]) / *w + *w * (cand_l[i][j] - l_hf_residual_h[i][j]);
                    let rem = dx[i][j] - pred;
                    err_after_sq += rem * rem;
                }
            }
        }
        if err_after_sq < 0.9 * err_before_sq {
            *static_c_inv = cand_c;
            *l_hf_residual_h = cand_l;
            return Ok(());
        }
    }

    *static_c_inv = sym_psd_project(static_c_inv, 1.0e-13)?;
    *l_hf_residual_h = sym_psd_project(l_hf_residual_h, 1.0e-13)?;
    Ok(())
}

/// Synthesizes a globally passive, positive-real multi-port Foster impedance network, equivalent
/// passive `CircuitRom`, Cayley KYP/Youla certificates, rank-1 SVD purity diagnostics, and optional
/// `CircuitSpec` directly from broadband `DrivenPortData`.
pub fn synthesize_foster_from_port_data(
    ports: &DrivenPortData,
    opts: &PortFosterOptions,
) -> Result<PortFosterResult, Error> {
    let (port_names, freqs_hz, s_mats, r0) = extract_uniform_s_and_r0(ports)?;
    let p = port_names.len();
    let macromodel = fit_best_s_macromodel(&port_names, &freqs_hz, &s_mats, &r0, opts)?;

    let sys = &macromodel.state_space;
    let w_sc = macromodel.omega_scale_rad_s.max(1.0);
    let raw_poles = extract_z_open_poles(sys, w_sc)?;

    let f_min_data_pos = freqs_hz.iter().copied().filter(|&f| f > 0.0).fold(f64::INFINITY, f64::min);
    let f_min_data_pos = if f_min_data_pos.is_finite() { f_min_data_pos } else { 1.0e9 };
    let f_max_data = freqs_hz.iter().copied().fold(f_min_data_pos, f64::max);

    // Reference impedance / capacitance scale for Froissart doublet & HF truncation filtering
    let mut max_z_norm = 0.0_f64;
    for &f in &freqs_hz {
        if f <= 0.0 {
            continue;
        }
        if let Some(zm) = eval_ss_z_open(sys, &r0, C64::new(0.0, 2.0 * PI * f), w_sc) {
            for row in &zm {
                for v in row {
                    max_z_norm = max_z_norm.max(v.norm());
                }
            }
        }
    }
    let z_scale = max_z_norm.max(r0.iter().copied().fold(0.0_f64, f64::max)).max(1.0);
    let ref_c_inv = z_scale * (2.0 * PI * f_max_data);

    let is_real_pole = |s: C64| s.im.abs() <= 1.0e-6 * s.norm().max(1.0);
    let omega_dc_c = 2.0 * PI * opts.f_dc_cutoff_hz.max(0.0);
    let min_osc_mag = raw_poles
        .iter()
        .filter(|&&s| !is_real_pole(s))
        .map(|s| s.norm())
        .fold(f64::INFINITY, f64::min);
    let omega_dc_r = 2.0 * PI * opts.f_dc_cutoff_hz.max(0.02 * f_min_data_pos);
    let omega_dc_r_cap = if min_osc_mag.is_finite() { omega_dc_r.min(0.4 * min_osc_mag) } else { omega_dc_r };

    let mut dc_poles = Vec::new();
    let mut non_dc_all = Vec::new();
    let mut upper_complex_non_dc = Vec::new();
    for &s in &raw_poles {
        let mag = s.norm();
        let is_dc = if is_real_pole(s) { mag <= omega_dc_r_cap } else { mag <= omega_dc_c };
        if is_dc {
            dc_poles.push(s);
        } else {
            non_dc_all.push(s);
            if !is_real_pole(s) && s.im > 0.0 {
                upper_complex_non_dc.push(s);
            }
        }
    }

    let mut static_c_inv = vec![vec![0.0_f64; p]; p];
    let mut l_hf_residual_h = vec![vec![0.0_f64; p]; p];

    if !dc_poles.is_empty() {
        let r_dc_max = dc_poles.iter().map(|s| s.norm()).fold(0.0_f64, f64::max);
        let d_min_ext = non_dc_all.iter().map(|s| s.norm()).fold(f64::INFINITY, f64::min);
        let rho_dc = if d_min_ext.is_finite() {
            let lo = r_dc_max * 1.5 + 2.0 * PI * 1.0e3;
            let hi = 0.55 * d_min_ext;
            if lo < hi {
                (3.0 * r_dc_max.max(2.0 * PI * 1.0e3)).min(0.45 * d_min_ext)
            } else {
                0.5 * (r_dc_max + d_min_ext)
            }
        } else {
            (3.0 * r_dc_max).max(2.0 * PI * 0.05 * f_min_data_pos)
        };
        if let Some(res_dc) = contour_residue_z_open(sys, &r0, w_sc, C64::ZERO, rho_dc) {
            for i in 0..p {
                for j in 0..p {
                    static_c_inv[i][j] += 0.5 * (res_dc[i][j].re + res_dc[j][i].re);
                }
            }
        }
    }

    // Cluster nearby upper-half non-DC complex poles (1e-4 relative separation)
    upper_complex_non_dc.sort_by(|a, b| a.im.total_cmp(&b.im));
    let mut clusters: Vec<Vec<C64>> = Vec::new();
    for s in upper_complex_non_dc {
        let mut merged = false;
        if let Some(last) = clusters.last_mut() {
            let sum: C64 = last.iter().copied().fold(C64::ZERO, |acc, v| acc + v);
            let centroid = sum.scale(1.0 / (last.len() as f64));
            if (s - centroid).norm() <= 1.0e-4 * centroid.norm().max(1.0) {
                last.push(s);
                merged = true;
            }
        }
        if !merged {
            clusters.push(vec![s]);
        }
    }

    let mut all_poles_full = Vec::with_capacity(raw_poles.len() * 2);
    for &s in &raw_poles {
        all_poles_full.push(s);
        if !is_real_pole(s) {
            all_poles_full.push(s.conj());
        }
    }

    let mut diagnostics = Vec::new();
    let mut warnings = Vec::new();
    let mut dynamic: Vec<(FosterMode, f64, PortFosterDiagnostic)> = Vec::new();

    for cl in clusters {
        let sum: C64 = cl.iter().copied().fold(C64::ZERO, |acc, v| acc + v);
        let center = sum.scale(1.0 / (cl.len() as f64));
        let r_int = cl.iter().map(|&v| (v - center).norm()).fold(0.0_f64, f64::max);
        let d_ext = all_poles_full
            .iter()
            .filter(|&&q| !cl.iter().any(|&c| (q - c).norm() <= 1.0e-12 * center.norm().max(1.0)))
            .map(|&q| (q - center).norm())
            .fold(f64::INFINITY, f64::min);
        if !d_ext.is_finite() || d_ext <= 1.5 * r_int {
            continue;
        }
        let min_rho = 2.0 * r_int + 1.0e-6 * d_ext;
        let max_rho = 0.48 * d_ext;
        let rho_k = if min_rho < max_rho {
            (20.0 * r_int).max(0.05 * d_ext).clamp(min_rho, 0.42 * d_ext)
        } else {
            0.5 * (r_int + d_ext)
        };

        let sigma_k = (-center.re).max(0.0);
        let omega_k = sigma_k.hypot(center.im);
        let freq_hz = omega_k / (2.0 * PI);
        let gamma_k = 2.0 * sigma_k;
        if omega_k <= 0.0 || sigma_k >= 0.9 * omega_k {
            continue;
        }

        let Some(res_c) = contour_residue_z_open(sys, &r0, w_sc, center, rho_k) else {
            continue;
        };
        let mut r_res = vec![vec![0.0_f64; p]; p];
        for i in 0..p {
            for j in 0..p {
                r_res[i][j] = res_c[i][j].re + res_c[j][i].re;
            }
        }

        // Rank-1 SVD purity diagnostic BEFORE outer-product projection
        let r_flat: Vec<f64> = r_res.iter().flat_map(|row| row.iter().copied()).collect();
        let (sv, _, _) = thin_svd_f64(&r_flat, p, p).map_err(Error::from_kernel)?;
        let sigma1 = sv.first().copied().unwrap_or(0.0);
        let sigma2 = sv.get(1).copied().unwrap_or(0.0);
        let rank1_leak_ratio = if sigma1 > 0.0 { sigma2 / sigma1 } else { 0.0 };

        let (evals_r, evecs_r) = sym_eigh_scaled(&r_res)?;
        let lam_max = evals_r.last().copied().unwrap_or(0.0);
        if lam_max <= 1.0e-9 * ref_c_inv {
            continue;
        }
        let v_max = evecs_r.last().ok_or_else(|| Error::invalid("empty eigenvectors in Foster residue"))?;
        let dominant_sign = v_max
            .iter()
            .copied()
            .max_by(|a, b| a.abs().total_cmp(&b.abs()))
            .is_some_and(|v| v < 0.0);
        let scale_r = if dominant_sign { -lam_max.sqrt() } else { lam_max.sqrt() };
        let r_vec: Vec<f64> = v_max.iter().map(|&v| scale_r * v).collect();
        let r_norm2: f64 = r_vec.iter().map(|v| v * v).sum();

        if freq_hz < opts.f_min_hz {
            for i in 0..p {
                for j in 0..p {
                    static_c_inv[i][j] += r_vec[i] * r_vec[j];
                }
            }
            diagnostics.push(PortFosterDiagnostic { freq_hz, sigma1, sigma2, rank1_leak_ratio, retained: false });
        } else if freq_hz > opts.f_max_hz {
            let inv_w2 = 1.0 / (omega_k * omega_k);
            for i in 0..p {
                for j in 0..p {
                    l_hf_residual_h[i][j] += r_vec[i] * r_vec[j] * inv_w2;
                }
            }
            diagnostics.push(PortFosterDiagnostic { freq_hz, sigma1, sigma2, rank1_leak_ratio, retained: false });
        } else {
            if rank1_leak_ratio > opts.rank1_warning_ratio {
                warnings.push(DiagnosticWarning {
                    code: "foster_non_rank1_residue".into(),
                    severity: DiagnosticSeverity::Warning,
                    message: format!(
                        "Foster mode at {:.6} GHz has multi-port residue rank-2 ratio sigma2/sigma1 = {:.3e} > {:.3e}",
                        freq_hz * 1.0e-9,
                        rank1_leak_ratio,
                        opts.rank1_warning_ratio
                    ),
                });
            }
            let mode = FosterMode {
                freq_hz,
                omega_rad_s: omega_k,
                l_h: r_norm2 / (omega_k * omega_k),
                c_f: 1.0 / r_norm2,
                residue_vec: r_vec,
            };
            let diag = PortFosterDiagnostic { freq_hz, sigma1, sigma2, rank1_leak_ratio, retained: true };
            dynamic.push((mode, gamma_k, diag));
        }
    }

    // Enforce opts.max_modes, folding evicted modes into l_hf_residual_h
    if opts.max_modes > 0 && dynamic.len() > opts.max_modes {
        let f_mid = 0.5 * (opts.f_min_hz.max(0.0) + opts.f_max_hz.min(50.0e9));
        let mut ranked: Vec<(usize, f64)> = dynamic
            .iter()
            .enumerate()
            .map(|(i, (m, _, _))| {
                let r2: f64 = m.residue_vec.iter().map(|v| v * v).sum();
                (i, (m.freq_hz - f_mid).abs() / r2.max(1.0e-30))
            })
            .collect();
        ranked.sort_by(|a, b| a.1.total_cmp(&b.1));
        let keep_set: std::collections::BTreeSet<usize> =
            ranked.into_iter().take(opts.max_modes).map(|(i, _)| i).collect();
        let mut kept = Vec::with_capacity(opts.max_modes);
        for (i, (mode, gamma_k, mut diag)) in dynamic.into_iter().enumerate() {
            if keep_set.contains(&i) {
                kept.push((mode, gamma_k, diag));
            } else {
                diag.retained = false;
                diagnostics.push(diag);
                let inv_w2 = 1.0 / (mode.omega_rad_s * mode.omega_rad_s);
                for (row, &ri) in l_hf_residual_h.iter_mut().zip(&mode.residue_vec) {
                    for (cell, &rj) in row.iter_mut().zip(&mode.residue_vec) {
                        *cell += ri * rj * inv_w2;
                    }
                }
            }
        }
        dynamic = kept;
    }
    dynamic.sort_by(|a, b| a.0.freq_hz.total_cmp(&b.0.freq_hz));
    let mut kept_modes: Vec<(FosterMode, f64)> = Vec::with_capacity(dynamic.len());
    for (mode, gamma_k, diag) in dynamic {
        diagnostics.push(diag);
        kept_modes.push((mode, gamma_k));
    }
    diagnostics.sort_by(|a, b| a.freq_hz.total_cmp(&b.freq_hz));

    fold_background_susceptance(
        sys,
        &r0,
        w_sc,
        &freqs_hz,
        &kept_modes,
        &mut static_c_inv,
        &mut l_hf_residual_h,
    )?;

    let c_static_f = invert_spd_if_well_conditioned(&static_c_inv);

    // Synthesize equivalent passive CircuitRom using EPS0 / MU0 conventions (C_r = EPS0 * M_r, L_r^-1 = K_r / MU0)
    let (dc_eigs, dc_vecs) = sym_eigh_scaled(&static_c_inv)?;
    let dc_max = dc_eigs.iter().copied().fold(0.0_f64, f64::max);
    let mut dc_rows: Vec<(f64, Vec<f64>)> = Vec::new();
    for (lam, v) in dc_eigs.into_iter().zip(dc_vecs) {
        if lam > 1.0e-12 * dc_max.max(0.0) {
            let s = lam.sqrt();
            dc_rows.push((0.0, v.into_iter().map(|x| s * x).collect()));
        }
    }

    let (hf_eigs, hf_vecs) = sym_eigh_scaled(&l_hf_residual_h)?;
    let omega_ref_hf = 2.0 * PI * f_max_data.max(10.0e9);
    let omega_hf = 100.0 * (2.0 * PI * opts.f_max_hz.max(50.0e9));
    let mut hf_rows: Vec<(f64, Vec<f64>)> = Vec::new();
    for (ell, v) in hf_eigs.into_iter().zip(hf_vecs) {
        if ell > 0.0 && omega_ref_hf * ell > 1.0e-9 * z_scale {
            let scale = omega_hf * ell.sqrt();
            hf_rows.push((omega_hf, v.into_iter().map(|x| scale * x).collect()));
        }
    }

    let r_static = dc_rows.len();
    let r_dyn = kept_modes.len() + hf_rows.len();
    let r_tot = r_static + r_dyn;
    if r_tot == 0 {
        return Err(Error::invalid("synthesized Foster network yielded zero passive state dimensions"));
    }

    let sqrt_eps0 = EPS0.sqrt();
    let mut k_r = vec![vec![0.0_f64; r_tot]; r_tot];
    let mut m_r = vec![vec![0.0_f64; r_tot]; r_tot];
    let mut b_r = vec![vec![0.0_f64; p]; r_tot];
    let has_genuine_loss = opts.include_loss_c_r
        && kept_modes
            .iter()
            .any(|(m, g)| m.omega_rad_s > 0.0 && *g > 1.0e-7 * m.omega_rad_s);
    let mut c_r = if has_genuine_loss { vec![vec![0.0_f64; r_tot]; r_tot] } else { Vec::new() };

    let mut row_idx = 0usize;
    for (_, r_vec) in dc_rows {
        m_r[row_idx][row_idx] = 1.0;
        for (dst, &src) in b_r[row_idx].iter_mut().zip(r_vec.iter().take(p)) {
            *dst = sqrt_eps0 * src;
        }
        row_idx += 1;
    }
    for (mode, gamma_k) in &kept_modes {
        m_r[row_idx][row_idx] = 1.0;
        k_r[row_idx][row_idx] = MU0 * EPS0 * mode.omega_rad_s * mode.omega_rad_s;
        if has_genuine_loss && *gamma_k > 1.0e-7 * mode.omega_rad_s {
            c_r[row_idx][row_idx] = *gamma_k / C0;
        }
        for (dst, &src) in b_r[row_idx].iter_mut().zip(mode.residue_vec.iter().take(p)) {
            *dst = sqrt_eps0 * src;
        }
        row_idx += 1;
    }
    for (w_hf, b_hf) in hf_rows {
        m_r[row_idx][row_idx] = 1.0;
        k_r[row_idx][row_idx] = MU0 * EPS0 * w_hf * w_hf;
        for (dst, &src) in b_r[row_idx].iter_mut().zip(b_hf.iter().take(p)) {
            *dst = sqrt_eps0 * src;
        }
        row_idx += 1;
    }

    let rom_ports: Vec<RomPort> = port_names
        .iter()
        .enumerate()
        .map(|(i, name)| RomPort {
            name: name.clone(),
            kind: "lumped_port".into(),
            l_j_h: None,
            e_j_hz: None,
            c_j_f: 0.0,
            e_l_hz: None,
            phi_ext_rad: 0.0,
            n_g: 0.0,
            squid_asymmetry: None,
            z0_ohm: Some(r0[i]),
            direction: [0.0, 0.0, 1.0],
            formulation: "foster_vf".into(),
            dc_shunted: None,
        })
        .collect();

    let mut circuit_rom = CircuitRom {
        ports: rom_ports,
        r_static,
        r_dyn,
        k_r,
        c_r,
        m_r,
        b_r,
        c_port_f: Vec::new(),
        modes: Vec::new(),
    };
    if !kept_modes.is_empty() {
        if let Ok(all_rows) = project_rom_modes(&circuit_rom, &circuit_rom.ports) {
            let max_keep = opts.f_max_hz * 1.1;
            circuit_rom.modes = all_rows.into_iter().filter(|m| m.freq_hz <= max_keep).collect();
        }
    }

    // Off-pole test frequencies for KYP/Youla certification on the synthesized CircuitRom
    let nf = freqs_hz.len();
    let mut kyp_test_freqs = Vec::with_capacity(8);
    for idx in 0..8 {
        let f_base = freqs_hz[idx * (nf - 1) / 7].max(1.0e3);
        let mut f_use = f_base;
        if kept_modes
            .iter()
            .any(|(m, _)| (f_use - m.freq_hz).abs() <= 0.005 * m.freq_hz.max(1.0))
        {
            f_use *= 1.013;
        }
        kyp_test_freqs.push(f_use);
    }
    let ss_rom = state_space_from_circuit_rom(&circuit_rom, None)?;
    let kyp_certificate = certify_kyp_and_youla_factor(&ss_rom, &kyp_test_freqs)?;

    let circuit_spec = if let Some(ref params) = opts.spec_params {
        Some(circuit_spec_from_rom(&circuit_rom, params)?.spec)
    } else {
        circuit_spec_from_rom(&circuit_rom, &Value::Null).ok().map(|sum| sum.spec)
    };

    let foster = FosterNetwork {
        port_names,
        c_static_f,
        static_c_inv: symmetrize_real(&static_c_inv),
        l_hf_residual_h: symmetrize_real(&l_hf_residual_h),
        modes: kept_modes.into_iter().map(|(m, _)| m).collect(),
        passivity_residual: 0.0,
    };

    Ok(PortFosterResult { foster, circuit_rom, macromodel, kyp_certificate, diagnostics, warnings, circuit_spec })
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

    fn driven_data_from_lossless_rom(rom: &CircuitRom, freqs_hz: &[f64], r0: &[f64]) -> DrivenPortData {
        let p = rom.ports.len();
        let mut z0_ohm = Vec::with_capacity(freqs_hz.len());
        let mut s_matrix = Vec::with_capacity(freqs_hz.len());
        let mut z_matrix = Vec::with_capacity(freqs_hz.len());
        let mut y_matrix = Vec::with_capacity(freqs_hz.len());
        for &f in freqs_hz {
            let z_c = eval_rom_z_open(rom, 2.0 * PI * f).unwrap();
            let s_d = z_or_y_to_s_dense(&z_c, r0, false).unwrap();
            let y_cols = solve_complex_multi_c64(
                &z_c,
                &(0..p)
                    .map(|j| (0..p).map(|i| if i == j { C64::ONE } else { C64::ZERO }).collect())
                    .collect::<Vec<_>>(),
            )
            .unwrap();
            z0_ohm.push(r0.iter().map(|&r| [r, 0.0]).collect());
            s_matrix.push((0..p).map(|i| (0..p).map(|j| [s_d[(i, j)].re, s_d[(i, j)].im]).collect()).collect());
            z_matrix.push((0..p).map(|i| (0..p).map(|j| [z_c[i][j].re, z_c[i][j].im]).collect()).collect());
            y_matrix.push((0..p).map(|i| (0..p).map(|j| [y_cols[j][i].re, y_cols[j][i].im]).collect()).collect());
        }
        DrivenPortData {
            freqs_hz: freqs_hz.to_vec(),
            ports: rom.ports.iter().map(|pt| pt.name.clone()).collect(),
            z0_ohm,
            s_matrix,
            z_matrix,
            y_matrix,
            hdm_solves: freqs_hz.len(),
            rom_dim: rom.k_r.len(),
            anchor_freqs_hz: vec![freqs_hz[freqs_hz.len() / 2]],
            max_residual: 1.0e-12,
        }
    }

    #[test]
    fn port_foster_passivity_reciprocity_and_out_of_band_susceptance_folding() {
        // 2-port lossless ROM with DC static cap, one in-band mode (6.3 GHz), and one out-of-band mode (24 GHz)
        let c_q0 = 75.0e-15_f64;
        let c_q1 = 68.0e-15_f64;
        let c_m = 1.8e-15_f64;
        let c_r1 = 55.0e-15_f64;
        let c_g1 = 2.1e-15_f64;
        let c_r2 = 40.0e-15_f64;
        let c_g2 = 1.4e-15_f64;
        let w1 = 2.0 * PI * 6.3e9;
        let w2 = 2.0 * PI * 24.0e9;

        let rom = CircuitRom {
            ports: vec![port("Q1_JJ"), port("RO")],
            r_static: 2,
            r_dyn: 2,
            k_r: vec![
                vec![0.0; 4],
                vec![0.0; 4],
                vec![0.0, 0.0, MU0 * w1 * w1 * (c_r1 + c_g1), 0.0],
                vec![0.0, 0.0, 0.0, MU0 * w2 * w2 * (c_r2 + c_g2)],
            ],
            c_r: Vec::new(),
            m_r: vec![
                vec![(c_q0 + c_g1 + c_g2) / EPS0, -c_m / EPS0, -c_g1 / EPS0, -c_g2 / EPS0],
                vec![-c_m / EPS0, c_q1 / EPS0, 0.0, 0.0],
                vec![-c_g1 / EPS0, 0.0, (c_r1 + c_g1) / EPS0, 0.0],
                vec![-c_g2 / EPS0, 0.0, 0.0, (c_r2 + c_g2) / EPS0],
            ],
            b_r: vec![vec![1.0, 0.0], vec![0.0, 1.0], vec![0.0, 0.0], vec![0.0, 0.0]],
            c_port_f: Vec::new(),
            modes: Vec::new(),
        };

        let ref_foster = synthesize_foster_network(
            &rom,
            &FosterOptions { f_min_hz: 1.0e9, f_max_hz: 15.0e9, max_modes: 16, f_dc_cutoff_hz: 1.0e6 },
        )
        .unwrap();

        let freqs: Vec<f64> = (0..121).map(|i| 1.5e9 + (30.0e9 - 1.5e9) * (i as f64) / 120.0).collect();
        let driven = driven_data_from_lossless_rom(&rom, &freqs, &[50.0, 50.0]);

        let opts = PortFosterOptions { f_min_hz: 1.0e9, f_max_hz: 15.0e9, max_modes: 16, ..Default::default() };
        let res = synthesize_foster_from_port_data(&driven, &opts).unwrap();

        assert_eq!(res.foster.passivity_residual, 0.0);
        assert!(res.kyp_certificate.is_passive);
        assert!(res.foster.modes.len() == 1, "expected 1 retained mode inside [1, 15] GHz, got {:?}", res.foster.modes);

        // Passivity (sigma_max <= 1 + 1e-11) & Reciprocity (||S - S^T||_F <= 1e-11) on dense grid
        let dense_f: Vec<f64> = (0..200).map(|i| 0.5e9 + (32.0e9 - 0.5e9) * (i as f64) / 199.0).collect();
        let s_eval = eval_macromodel_s(&res.macromodel, &dense_f).unwrap();
        let max_sv = max_sigma_on_s_mats(&s_eval, 2).unwrap();
        assert!(max_sv - 1.0 <= 1.0e-11, "passivity violation max_sv={max_sv:.15}");
        for s in &s_eval {
            let asym = ((s[(0, 1)] - s[(1, 0)]).norm_sqr() * 2.0).sqrt();
            assert!(asym <= 1.0e-11, "reciprocity violation ||S - S^T||_F = {asym:.3e}");
        }

        // Static capacitance inverse & out-of-band inductive remainder accuracy
        let mut c_inv_diff = 0.0_f64;
        let mut c_inv_norm = 0.0_f64;
        let mut l_hf_diff = 0.0_f64;
        let mut l_hf_norm = 0.0_f64;
        for i in 0..2 {
            for j in 0..2 {
                let d_c = res.foster.static_c_inv[i][j] - ref_foster.static_c_inv[i][j];
                c_inv_diff += d_c * d_c;
                c_inv_norm += ref_foster.static_c_inv[i][j] * ref_foster.static_c_inv[i][j];

                let d_l = res.foster.l_hf_residual_h[i][j] - ref_foster.l_hf_residual_h[i][j];
                l_hf_diff += d_l * d_l;
                l_hf_norm += ref_foster.l_hf_residual_h[i][j] * ref_foster.l_hf_residual_h[i][j];
            }
        }
        let c_rel = c_inv_diff.sqrt() / c_inv_norm.sqrt();
        let l_rel = l_hf_diff.sqrt() / l_hf_norm.sqrt();
        assert!(c_rel < 1.0e-4, "static_c_inv rel_err = {c_rel:.3e}");
        assert!(l_rel < 1.0e-2, "l_hf_residual_h rel_err = {l_rel:.3e}");

        // Synthesized CircuitRom reproduces Foster Z_open accurately
        for f_ghz in [3.2, 5.1, 8.7, 11.4] {
            let w = 2.0 * PI * f_ghz * 1e9;
            let z_rom = eval_rom_z_open(&res.circuit_rom, w).unwrap();
            let z_fos = eval_foster_z_open(&res.foster, w);
            for i in 0..2 {
                for j in 0..2 {
                    let rel = (z_rom[i][j] - z_fos[i][j]).norm() / z_fos[i][j].norm().max(1.0);
                    assert!(rel < 1.0e-3, "f={f_ghz} GHz ({i},{j}) rom vs foster rel={rel:.3e}");
                }
            }
        }
    }

    #[test]
    fn port_foster_near_degenerate_modes_emit_non_rank1_residue_warning() {
        // Two orthogonal 2-port modes separated by 1.5e-5 relative frequency (clustered -> rank-2 residue)
        let w_a = 2.0 * PI * 6.00000e9;
        let w_b = 2.0 * PI * 6.00009e9;
        let r_a = [2.6e6_f64, 0.7e6_f64];
        let r_b = [-0.7e6_f64, 2.5e6_f64];
        let freqs: Vec<f64> = (0..101).map(|i| 3.0e9 + 6.0e9 * (i as f64) / 100.0).collect();

        let mut z0_ohm = Vec::with_capacity(freqs.len());
        let mut s_matrix = Vec::with_capacity(freqs.len());
        let mut z_matrix = Vec::with_capacity(freqs.len());
        let mut y_matrix = Vec::with_capacity(freqs.len());
        let r0 = [50.0, 50.0];
        for &f in &freqs {
            let w = 2.0 * PI * f;
            let f_a = C64::new(0.0, w) / C64::new(w_a * w_a - w * w, w * 1.0e6);
            let f_b = C64::new(0.0, w) / C64::new(w_b * w_b - w * w, w * 1.0e6);
            let mut z_c = vec![vec![C64::ZERO; 2]; 2];
            for i in 0..2 {
                for j in 0..2 {
                    let z_dc = C64::new(0.0, -1.0 / (w * 70.0e-15)) * (if i == j { 1.0 } else { 0.0 });
                    z_c[i][j] = z_dc + f_a.scale(r_a[i] * r_a[j]) + f_b.scale(r_b[i] * r_b[j]);
                }
            }
            let s_d = z_or_y_to_s_dense(&z_c, &r0, false).unwrap();
            z0_ohm.push(vec![[50.0, 0.0], [50.0, 0.0]]);
            s_matrix.push((0..2).map(|i| (0..2).map(|j| [s_d[(i, j)].re, s_d[(i, j)].im]).collect()).collect());
            z_matrix.push((0..2).map(|i| (0..2).map(|j| [z_c[i][j].re, z_c[i][j].im]).collect()).collect());
            y_matrix.push(vec![vec![[0.0, 0.0]; 2]; 2]);
        }

        let driven = DrivenPortData {
            freqs_hz: freqs,
            ports: vec!["p0".into(), "p1".into()],
            z0_ohm,
            s_matrix,
            z_matrix,
            y_matrix,
            hdm_solves: 101,
            rom_dim: 4,
            anchor_freqs_hz: vec![6.0e9],
            max_residual: 1.0e-12,
        };
        let res = synthesize_foster_from_port_data(&driven, &PortFosterOptions::default()).unwrap();
        assert!(
            res.diagnostics.iter().any(|d| d.rank1_leak_ratio > 1.0e-3),
            "expected sigma2/sigma1 > 1e-3 diagnostic on near-degenerate modes, got {:?}",
            res.diagnostics
        );
        assert!(
            res.warnings
                .iter()
                .any(|w| w.code == "foster_non_rank1_residue" && w.severity == DiagnosticSeverity::Warning),
            "expected foster_non_rank1_residue warning, got {:?}",
            res.warnings
        );
    }
}
