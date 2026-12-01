// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Anderson–Vongpanitlerd (1973) Positive Real Lemma (KYP), bilinear Riccati passivity certification,
//! Youla (1961) para-Hermitian spectral factorization, lossy/non-reciprocal `CircuitRom` multi-port
//! synthesis, and Brayton–Moser (1964) mixed-potential stability criteria.

use femcore::linalg::dense::Dense;
use femcore::linalg::driver::{dense_eigh, pinv_f64};
use femcore::linalg::prom::solve_dense_complex_multi;
use femcore::linalg::scalar::C64;
use nyx_physics::{CircuitRom, Error};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

const MU0: f64 = 4.0 * PI * 1e-7;
const C0: f64 = 299_792_458.0;
const EPS0: f64 = 1.0 / (MU0 * C0 * C0);

/// Real continuous-time multi-port state-space impedance realization `Z(s) = D + C (sI - A)^{-1} B`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StateSpaceSystem {
    pub port_names: Vec<String>,
    pub a: Vec<Vec<f64>>,
    pub b: Vec<Vec<f64>>,
    pub c: Vec<Vec<f64>>,
    pub d: Vec<Vec<f64>>,
}

/// Positive Real Lemma (Kalman–Yakubovich–Popov) & Youla spectral factorization certificate.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct KypCertificate {
    pub is_passive: bool,
    pub min_p_eig: f64,
    pub min_lmi_eig: f64,
    pub max_lmi_residual: f64,
    pub min_hermitian_z_eig: f64,
    /// Spectral factor realization `W(s) = W_0 + L^T (sI - A)^{-1} B` with `Z + Z^H = W^H W`.
    pub spectral_factor_l: Vec<Vec<f64>>,
    pub spectral_factor_w0: Vec<Vec<f64>>,
    pub max_youla_factorization_err: f64,
}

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

/// Brayton–Moser (1964) mixed-potential stability certificate for nonlinear RLC-Josephson multi-ports.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BraytonMoserAnalysis {
    pub current_potential_a_w: f64,
    pub voltage_potential_b_w: f64,
    pub mixed_potential_p_w: f64,
    pub max_josephson_inductance_inv_h: f64,
    pub mu_stability_margin: f64,
    pub is_globally_stable: bool,
    pub detail: String,
}

fn pow2_scale_slice(vals: &[f64]) -> f64 {
    let max_abs = vals.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    if max_abs > 0.0 && max_abs.is_finite() {
        2.0_f64.powi(max_abs.log2().ceil() as i32)
    } else {
        1.0
    }
}

fn sym_eigh_scaled(m: &[Vec<f64>]) -> Result<(Vec<f64>, Vec<Vec<f64>>), Error> {
    let n = m.len();
    if n == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let mut flat = Vec::with_capacity(n * n);
    for row in m {
        if row.len() != n {
            return Err(Error::invalid("matrix must be square"));
        }
        flat.extend_from_slice(row);
    }
    for i in 0..n {
        for j in (i + 1)..n {
            let sym = 0.5 * (flat[i * n + j] + flat[j * n + i]);
            flat[i * n + j] = sym;
            flat[j * n + i] = sym;
        }
    }
    let s = pow2_scale_slice(&flat);
    let inv = 1.0 / s;
    for v in &mut flat {
        *v *= inv;
    }
    let (mut evals, vecs) = dense_eigh(&flat, n).map_err(Error::from_kernel)?;
    for e in &mut evals {
        *e *= s;
    }
    Ok((evals, vecs))
}

fn herm_eigh_scaled_c64(m: &Dense<C64>) -> Result<(Vec<f64>, Dense<C64>), Error> {
    crate::circuit::assemble::scaled_hermitian_eig(m)
}

fn matmul_real(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let m = a.len();
    let k = a.first().map_or(0, Vec::len);
    let n = b.first().map_or(0, Vec::len);
    let mut out = vec![vec![0.0_f64; n]; m];
    for i in 0..m {
        for p in 0..k {
            let aip = a[i][p];
            if aip == 0.0 {
                continue;
            }
            for j in 0..n {
                out[i][j] += aip * b[p][j];
            }
        }
    }
    out
}

fn transpose_real(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let m = a.len();
    let n = a.first().map_or(0, Vec::len);
    let mut out = vec![vec![0.0_f64; m]; n];
    for (i, row) in a.iter().enumerate() {
        for (j, &v) in row.iter().enumerate() {
            out[j][i] = v;
        }
    }
    out
}

fn frob_norm(a: &[Vec<f64>]) -> f64 {
    a.iter().flat_map(|r| r.iter()).map(|&v| v * v).sum::<f64>().sqrt()
}

fn eye_mat(n: usize) -> Vec<Vec<f64>> {
    let mut out = vec![vec![0.0_f64; n]; n];
    for (i, row) in out.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    out
}

fn solve_real_mat(a: &[Vec<f64>], b: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, Error> {
    let n = a.len();
    if n == 0 {
        return Ok(Vec::new());
    }
    let nrhs = b.first().map_or(0, Vec::len);
    let mut a_flat = vec![femcore::linalg::csr::c(0.0, 0.0); n * n];
    for i in 0..n {
        for j in 0..n {
            a_flat[i * n + j] = femcore::linalg::csr::c(a[i][j], 0.0);
        }
    }
    let rhs_cols: Vec<Vec<femcore::linalg::csr::C>> =
        (0..nrhs).map(|col| (0..n).map(|row| femcore::linalg::csr::c(b[row][col], 0.0)).collect()).collect();
    let sol = solve_dense_complex_multi(&a_flat, &rhs_cols, n)
        .ok_or_else(|| Error::invalid("singular real linear system in state-space KYP solver"))?;
    let mut out = vec![vec![0.0_f64; nrhs]; n];
    for col in 0..nrhs {
        for row in 0..n {
            out[row][col] = sol[col][row].re;
        }
    }
    Ok(out)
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

/// Evaluates `Z(s) = D + C (sI - A)^{-1} B` at `s = i * omega`.
pub fn eval_state_space_z(sys: &StateSpaceSystem, omega: f64) -> Result<Vec<Vec<C64>>, Error> {
    let n = sys.a.len();
    let p = sys.port_names.len();
    let mut out: Vec<Vec<C64>> = sys.d.iter().map(|row| row.iter().map(|&v| C64::new(v, 0.0)).collect()).collect();
    if n == 0 {
        return Ok(out);
    }
    let mut mat = vec![femcore::linalg::csr::c(0.0, 0.0); n * n];
    for i in 0..n {
        for j in 0..n {
            let re = -sys.a[i][j];
            let im = if i == j { omega } else { 0.0 };
            mat[i * n + j] = femcore::linalg::csr::c(re, im);
        }
    }
    let rhs: Vec<Vec<femcore::linalg::csr::C>> =
        (0..p).map(|col| (0..n).map(|row| femcore::linalg::csr::c(sys.b[row][col], 0.0)).collect()).collect();
    let sol = solve_dense_complex_multi(&mat, &rhs, n)
        .ok_or_else(|| Error::invalid("state-space matrix (i*omega*I - A) is singular at evaluation frequency"))?;
    for (i, out_row) in out.iter_mut().enumerate().take(p) {
        for (j, cell) in out_row.iter_mut().enumerate().take(p) {
            let acc: C64 =
                sys.c[i][..n].iter().zip(&sol[j][..n]).map(|(&cik, &sjk)| C64::new(cik * sjk.re, cik * sjk.im)).sum();
            *cell += acc;
        }
    }
    Ok(out)
}

/// Evaluates spectral factor `W(s) = W_0 + L^T (sI - A)^{-1} B` at `s = i * omega`.
pub fn eval_spectral_factor_w(
    a: &[Vec<f64>],
    b: &[Vec<f64>],
    l: &[Vec<f64>],
    w0: &[Vec<f64>],
    omega: f64,
) -> Result<Vec<Vec<C64>>, Error> {
    let n = a.len();
    let q = w0.len();
    let p = w0.first().map_or(0, Vec::len);
    let mut out: Vec<Vec<C64>> = w0.iter().map(|row| row.iter().map(|&v| C64::new(v, 0.0)).collect()).collect();
    if n == 0 || q == 0 {
        return Ok(out);
    }
    let mut mat = vec![femcore::linalg::csr::c(0.0, 0.0); n * n];
    for i in 0..n {
        for j in 0..n {
            let re = -a[i][j];
            let im = if i == j { omega } else { 0.0 };
            mat[i * n + j] = femcore::linalg::csr::c(re, im);
        }
    }
    let rhs: Vec<Vec<femcore::linalg::csr::C>> =
        (0..p).map(|col| (0..n).map(|row| femcore::linalg::csr::c(b[row][col], 0.0)).collect()).collect();
    let sol = solve_dense_complex_multi(&mat, &rhs, n)
        .ok_or_else(|| Error::invalid("singular (i*omega*I - A) in spectral factor evaluation"))?;
    for i in 0..q {
        for j in 0..p {
            let mut acc = C64::ZERO;
            for k in 0..n {
                acc += C64::new(l[k][i], 0.0) * C64::new(sol[j][k].re, sol[j][k].im);
            }
            out[i][j] += acc;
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

fn evaluate_kyp_lmi(
    a: &[Vec<f64>],
    b: &[Vec<f64>],
    c: &[Vec<f64>],
    d: &[Vec<f64>],
    p_mat: &[Vec<f64>],
) -> Vec<Vec<f64>> {
    let ns = a.len();
    let p = b.first().map_or(0, Vec::len);
    let dim = p + ns;
    let mut q = vec![vec![0.0_f64; dim]; dim];
    for i in 0..p {
        for j in 0..p {
            q[i][j] = d[i][j] + d[j][i];
        }
    }
    let pb = matmul_real(p_mat, b);
    for i in 0..ns {
        for j in 0..p {
            let val = -c[j][i] + pb[i][j];
            q[p + i][j] = val;
            q[j][p + i] = val;
        }
    }
    let pa = matmul_real(p_mat, a);
    for i in 0..ns {
        for j in 0..ns {
            q[p + i][p + j] = -(pa[i][j] + pa[j][i]);
        }
    }
    q
}

/// Solves continuous-time KYP Riccati via Anderson–Vongpanitlerd Section 6.4 Eqs. (6.4.11)-(6.4.14)
/// bilinear discrete-time transformation with Moore-Penrose pseudoinverse fallback.
fn solve_kyp_bilinear_riccati(
    a: &[Vec<f64>],
    b: &[Vec<f64>],
    c: &[Vec<f64>],
    d: &[Vec<f64>],
) -> Result<Vec<Vec<f64>>, Error> {
    let ns = a.len();
    let p = b.first().map_or(0, Vec::len);
    let a_scale = frob_norm(a).max(1.0);
    let alpha = 1.37 * a_scale;

    let mut alpha_i_minus_a = vec![vec![0.0_f64; ns]; ns];
    let mut alpha_i_plus_a = vec![vec![0.0_f64; ns]; ns];
    for i in 0..ns {
        for j in 0..ns {
            alpha_i_minus_a[i][j] = (if i == j { alpha } else { 0.0 }) - a[i][j];
            alpha_i_plus_a[i][j] = (if i == j { alpha } else { 0.0 }) + a[i][j];
        }
    }
    let a_d = solve_real_mat(&alpha_i_minus_a, &alpha_i_plus_a)?;
    let mut ad_plus_i = a_d.clone();
    for (i, row) in ad_plus_i.iter_mut().enumerate() {
        row[i] += 1.0;
    }
    let ad_plus_i_t = transpose_real(&ad_plus_i);
    let inv_sqrt_2a = 1.0 / (2.0 * alpha).sqrt();
    let mut b_d = matmul_real(&ad_plus_i, b);
    for row in &mut b_d {
        for v in row {
            *v *= inv_sqrt_2a;
        }
    }
    let c_t = transpose_real(c);
    let mut c_d = matmul_real(&ad_plus_i_t, &c_t);
    for row in &mut c_d {
        for v in row {
            *v *= inv_sqrt_2a;
        }
    }

    let ad_inv_bd = solve_real_mat(&ad_plus_i, &b_d)?;
    let cross_u = matmul_real(&transpose_real(&c_d), &ad_inv_bd);
    let mut u_d = vec![vec![0.0_f64; p]; p];
    for i in 0..p {
        for j in 0..p {
            let r_ij = d[i][j] + d[j][i];
            u_d[i][j] = (r_ij + (cross_u[i][j] + cross_u[j][i]) / alpha) / alpha;
        }
    }

    let ad_t = transpose_real(&a_d);
    let bd_t = transpose_real(&b_d);
    let cd_t = transpose_real(&c_d);
    let mut pi = vec![vec![0.0_f64; ns]; ns];
    for _iter in 0..200 {
        let pi_ad = matmul_real(&pi, &a_d);
        let pi_bd = matmul_real(&pi, &b_d);
        let ad_pi_ad = matmul_real(&ad_t, &pi_ad);
        let mut mid = matmul_real(&ad_t, &pi_bd);
        for i in 0..ns {
            for j in 0..p {
                mid[i][j] += c_d[i][j];
            }
        }
        let mut gram = matmul_real(&bd_t, &pi_bd);
        for i in 0..p {
            for j in 0..p {
                gram[i][j] += u_d[i][j];
            }
        }
        let gram_flat: Vec<f64> = gram.into_iter().flatten().collect();
        let gram_pinv_flat = pinv_f64(&gram_flat, p, p, 1.0e-12).map_err(Error::invalid)?;
        let mut gram_pinv = vec![vec![0.0_f64; p]; p];
        for i in 0..p {
            for j in 0..p {
                gram_pinv[i][j] = gram_pinv_flat[i * p + j];
            }
        }
        let mut mid_t = matmul_real(&bd_t, &pi_ad);
        for i in 0..p {
            for j in 0..ns {
                mid_t[i][j] += cd_t[i][j];
            }
        }
        let sub = matmul_real(&mid, &matmul_real(&gram_pinv, &mid_t));
        let mut next = vec![vec![0.0_f64; ns]; ns];
        let mut diff_sq = 0.0_f64;
        for i in 0..ns {
            for j in 0..ns {
                let v = 0.5 * ((ad_pi_ad[i][j] - sub[i][j]) + (ad_pi_ad[j][i] - sub[j][i]));
                next[i][j] = v;
                let dlt = v - pi[i][j];
                diff_sq += dlt * dlt;
            }
        }
        let next_nrm = frob_norm(&next).max(1.0);
        pi = next;
        if diff_sq.sqrt() <= 1.0e-13 * next_nrm {
            break;
        }
    }

    let mut p_sol = vec![vec![0.0_f64; ns]; ns];
    for i in 0..ns {
        for j in 0..ns {
            p_sol[i][j] = -0.5 * (pi[i][j] + pi[j][i]);
        }
    }
    Ok(p_sol)
}

/// Certifies KYP Positive Real Lemma passivity and extracts Youla spectral factor `(L, W_0)`.
pub fn certify_kyp_and_youla_factor(sys: &StateSpaceSystem, test_freqs_hz: &[f64]) -> Result<KypCertificate, Error> {
    let ns = sys.a.len();
    let p = sys.port_names.len();
    if sys.b.len() != ns || sys.c.len() != p || sys.d.len() != p {
        return Err(Error::invalid("StateSpaceSystem dimension mismatch"));
    }

    let mut min_hermitian_z_eig = f64::INFINITY;
    let mut z_scale = 1.0_f64;
    for &f_hz in test_freqs_hz {
        if f_hz <= 0.0 || !f_hz.is_finite() {
            continue;
        }
        let z = eval_state_space_z(sys, 2.0 * PI * f_hz)?;
        let mut zh = Dense::<C64>::zeros(p, p);
        for i in 0..p {
            for j in 0..p {
                let sum = z[i][j] + z[j][i].conj();
                zh[(i, j)] = sum;
                z_scale = z_scale.max(sum.norm());
            }
        }
        let (eigs, _) = herm_eigh_scaled_c64(&zh)?;
        if let Some(&lam0) = eigs.first() {
            min_hermitian_z_eig = min_hermitian_z_eig.min(lam0);
        }
    }
    if !min_hermitian_z_eig.is_finite() {
        min_hermitian_z_eig = 0.0;
    }

    if ns == 0 {
        let mut sym_d = vec![vec![0.0_f64; p]; p];
        for (i, row) in sym_d.iter_mut().enumerate().take(p) {
            for (j, cell) in row.iter_mut().enumerate().take(p) {
                *cell = sys.d[i][j] + sys.d[j][i];
            }
        }
        let (eigs, vecs) = sym_eigh_scaled(&sym_d)?;
        let min_e = eigs.first().copied().unwrap_or(0.0);
        let scale = frob_norm(&sym_d).max(1.0);
        let is_passive = min_e >= -1.0e-9 * scale && min_hermitian_z_eig >= -1.0e-9 * z_scale;
        let mut w0_rows = Vec::new();
        for (lam, v) in eigs.iter().zip(&vecs) {
            if *lam > 1.0e-14 * scale {
                let s = lam.sqrt();
                w0_rows.push(v.iter().map(|&x| s * x).collect::<Vec<f64>>());
            }
        }
        return Ok(KypCertificate {
            is_passive,
            min_p_eig: 1.0,
            min_lmi_eig: min_e,
            max_lmi_residual: if is_passive { 0.0 } else { (-min_e).max(0.0) },
            min_hermitian_z_eig,
            spectral_factor_l: Vec::new(),
            spectral_factor_w0: w0_rows,
            max_youla_factorization_err: 0.0,
        });
    }

    // Frequency-normalize time axis so A, B, C, D live on O(1) scale during LMI/Riccati solution
    let w_ref = pow2_scale_slice(&[frob_norm(&sys.a) / (ns as f64).sqrt().max(1.0)]).max(1.0);
    let inv_w = 1.0 / w_ref;
    let inv_sqrt_w = inv_w.sqrt();
    let sqrt_w = w_ref.sqrt();

    let a_n: Vec<Vec<f64>> = sys.a.iter().map(|r| r.iter().map(|&v| v * inv_w).collect()).collect();
    let b_n: Vec<Vec<f64>> = sys.b.iter().map(|r| r.iter().map(|&v| v * inv_sqrt_w).collect()).collect();
    let c_n: Vec<Vec<f64>> = sys.c.iter().map(|r| r.iter().map(|&v| v * inv_sqrt_w).collect()).collect();

    let p_eye = eye_mat(ns);
    let q_eye = evaluate_kyp_lmi(&a_n, &b_n, &c_n, &sys.d, &p_eye);
    let (mut q_eigs, mut q_vecs) = sym_eigh_scaled(&q_eye)?;
    let mut q_scale = frob_norm(&q_eye).max(1.0);
    let mut p_cand = p_eye;
    let mut min_p_eig = 1.0_f64;

    if q_eigs[0] < -1.0e-9 * q_scale {
        if let Ok(p_ric) = solve_kyp_bilinear_riccati(&a_n, &b_n, &c_n, &sys.d) {
            let (p_eigs, _) = sym_eigh_scaled(&p_ric)?;
            let q_ric = evaluate_kyp_lmi(&a_n, &b_n, &c_n, &sys.d, &p_ric);
            let (qe_r, qv_r) = sym_eigh_scaled(&q_ric)?;
            let qs_r = frob_norm(&q_ric).max(1.0);
            if p_eigs[0] > 0.0 && qe_r[0] > q_eigs[0] {
                p_cand = p_ric;
                min_p_eig = p_eigs[0];
                q_eigs = qe_r;
                q_vecs = qv_r;
                q_scale = qs_r;
            }
        }
    }

    let min_lmi_eig = q_eigs[0];
    let mut cols: Vec<Vec<f64>> = Vec::new();
    for (lam, v) in q_eigs.iter().zip(&q_vecs) {
        if *lam > 1.0e-13 * q_scale {
            let s = lam.sqrt();
            cols.push(v.iter().map(|&x| s * x).collect());
        }
    }
    let q_dim = cols.len();
    let mut spectral_factor_w0 = vec![vec![0.0_f64; p]; q_dim];
    let mut spectral_factor_l = vec![vec![0.0_f64; q_dim]; ns];
    for (col_idx, col) in cols.iter().enumerate() {
        spectral_factor_w0[col_idx][..p].copy_from_slice(&col[..p]);
        for i in 0..ns {
            spectral_factor_l[i][col_idx] = -col[p + i] * sqrt_w;
        }
    }

    // Measure full LMI residual directly from reconstructed (P, L, W_0)
    let (llt, l_w0, w0t_w0) = if q_dim == 0 {
        (vec![vec![0.0_f64; ns]; ns], vec![vec![0.0_f64; p]; ns], vec![vec![0.0_f64; p]; p])
    } else {
        let mut l_scaled = vec![vec![0.0_f64; q_dim]; ns];
        for i in 0..ns {
            for k in 0..q_dim {
                l_scaled[i][k] = spectral_factor_l[i][k] * inv_sqrt_w;
            }
        }
        (
            matmul_real(&l_scaled, &transpose_real(&l_scaled)),
            matmul_real(&l_scaled, &spectral_factor_w0),
            matmul_real(&transpose_real(&spectral_factor_w0), &spectral_factor_w0),
        )
    };
    let mut r1 = vec![vec![0.0_f64; ns]; ns];
    let mut r2 = vec![vec![0.0_f64; p]; ns];
    let mut r3 = vec![vec![0.0_f64; p]; p];
    let pa = matmul_real(&p_cand, &a_n);
    for i in 0..ns {
        for j in 0..ns {
            r1[i][j] = pa[i][j] + pa[j][i] + llt[i][j];
        }
    }
    let pb = matmul_real(&p_cand, &b_n);
    for i in 0..ns {
        for j in 0..p {
            r2[i][j] = pb[i][j] - c_n[j][i] + l_w0[i][j];
        }
    }
    for i in 0..p {
        for j in 0..p {
            r3[i][j] = (sys.d[i][j] + sys.d[j][i]) - w0t_w0[i][j];
        }
    }
    let max_lmi_residual = (frob_norm(&r1) / q_scale).max(frob_norm(&r2) / q_scale).max(frob_norm(&r3) / q_scale);

    // Check Youla identity Z(iw) + Z^H(iw) = W^H(iw) W(iw) across test_freqs_hz
    let mut max_youla_factorization_err = 0.0_f64;
    for &f_hz in test_freqs_hz {
        if f_hz <= 0.0 || !f_hz.is_finite() {
            continue;
        }
        let omega = 2.0 * PI * f_hz;
        let z = eval_state_space_z(sys, omega)?;
        let w = eval_spectral_factor_w(&sys.a, &sys.b, &spectral_factor_l, &spectral_factor_w0, omega)?;
        let mut lhs_norm = 0.0_f64;
        let mut err_sq = 0.0_f64;
        for i in 0..p {
            for j in 0..p {
                let lhs = z[i][j] + z[j][i].conj();
                let mut rhs = C64::ZERO;
                for w_row in &w {
                    rhs += w_row[i].conj() * w_row[j];
                }
                lhs_norm += lhs.norm_sqr();
                err_sq += (lhs - rhs).norm_sqr();
            }
        }
        let rel = err_sq.sqrt() / lhs_norm.sqrt().max(1.0);
        max_youla_factorization_err = max_youla_factorization_err.max(rel);
    }

    let is_passive = min_p_eig > 0.0
        && min_lmi_eig >= -1.0e-8 * q_scale
        && min_hermitian_z_eig >= -1.0e-8 * z_scale
        && max_lmi_residual < 1.0e-6;

    Ok(KypCertificate {
        is_passive,
        min_p_eig,
        min_lmi_eig,
        max_lmi_residual,
        min_hermitian_z_eig,
        spectral_factor_l,
        spectral_factor_w0,
        max_youla_factorization_err,
    })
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

fn dense_real_to_vv(m: &Dense<f64>) -> Vec<Vec<f64>> {
    (0..m.rows()).map(|r| (0..m.cols()).map(|c| m[(r, c)]).collect()).collect()
}

fn symmetrize_real_vv(m: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = m.len();
    let mut out = vec![vec![0.0_f64; n]; n];
    for r in 0..n {
        for c in 0..n {
            out[r][c] = 0.5 * (m[r][c] + m[c][r]);
        }
    }
    out
}

fn quad_form_real(x: &[f64], m: &[Vec<f64>]) -> f64 {
    let mut acc = 0.0_f64;
    for (r, &xr) in x.iter().enumerate() {
        for (c, &xc) in x.iter().enumerate() {
            acc += xr * m[r][c] * xc;
        }
    }
    acc
}

type SpdRoots = (Vec<Vec<f64>>, Vec<Vec<f64>>);

fn build_spd_roots(name: &str, m: &[Vec<f64>]) -> Result<SpdRoots, Error> {
    let n = m.len();
    let (eigs, vecs) = sym_eigh_scaled(m)?;
    let max_eig = eigs.iter().copied().fold(0.0_f64, f64::max);
    if eigs.iter().any(|&e| !e.is_finite() || e <= 0.0) {
        return Err(Error::invalid(format!(
            "Brayton–Moser requires symmetric positive-definite {name} matrix (min_eig={:.3e}, max_eig={max_eig:.3e})",
            eigs.first().copied().unwrap_or(0.0)
        )));
    }
    let mut m_sqrt = vec![vec![0.0_f64; n]; n];
    let mut m_inv_sqrt = vec![vec![0.0_f64; n]; n];
    for i in 0..n {
        for j in 0..n {
            let mut s_p = 0.0_f64;
            let mut s_m = 0.0_f64;
            for (k, &ek) in eigs.iter().enumerate() {
                let s = ek.sqrt();
                let uik_ujk = vecs[i][k] * vecs[j][k];
                s_p += uik_ujk * s;
                s_m += uik_ujk / s;
            }
            m_sqrt[i][j] = s_p;
            m_inv_sqrt[i][j] = s_m;
        }
    }
    Ok((m_sqrt, m_inv_sqrt))
}

/// Evaluates Brayton–Moser (1964) Part I & II global non-oscillation and equilibrium stability
/// criteria (Theorems 3 & 5) via the mixed potential `P(i, v) = -A(i) + B(v) + i^T gamma v`.
#[allow(clippy::too_many_arguments)]
pub fn analyze_brayton_moser_stability(
    l_mat_h: &Dense<f64>,
    c_mat_f: &Dense<f64>,
    r_series_ohm: &Dense<f64>,
    g_shunt_s: &Dense<f64>,
    gamma: &Dense<f64>,
    i_op_a: &[f64],
    v_op_v: &[f64],
    jj_l0_h: &[f64],
) -> Result<BraytonMoserAnalysis, Error> {
    let r = l_mat_h.rows();
    let s = c_mat_f.rows();
    if r == 0 || s == 0 {
        return Err(Error::invalid("Brayton–Moser requires r > 0 inductors and s > 0 capacitors"));
    }
    if l_mat_h.cols() != r || r_series_ohm.rows() != r || r_series_ohm.cols() != r {
        return Err(Error::invalid("Brayton–Moser L and R_series must be r x r matrices"));
    }
    if c_mat_f.cols() != s || g_shunt_s.rows() != s || g_shunt_s.cols() != s {
        return Err(Error::invalid("Brayton–Moser C and G_shunt must be s x s matrices"));
    }
    if gamma.rows() != r || gamma.cols() != s {
        return Err(Error::invalid("Brayton–Moser gamma coupling matrix must be r x s"));
    }
    if i_op_a.len() != r || v_op_v.len() != s {
        return Err(Error::invalid("Brayton–Moser operating point vector length mismatch"));
    }

    let check_finite = |vals: &[f64], label: &str| -> Result<(), Error> {
        if vals.iter().any(|v| !v.is_finite()) {
            return Err(Error::invalid(format!("Brayton–Moser {label} contains non-finite values")));
        }
        Ok(())
    };
    check_finite(l_mat_h.as_slice(), "l_mat_h")?;
    check_finite(c_mat_f.as_slice(), "c_mat_f")?;
    check_finite(r_series_ohm.as_slice(), "r_series_ohm")?;
    check_finite(g_shunt_s.as_slice(), "g_shunt_s")?;
    check_finite(gamma.as_slice(), "gamma")?;
    check_finite(i_op_a, "i_op_a")?;
    check_finite(v_op_v, "v_op_v")?;
    check_finite(jj_l0_h, "jj_l0_h")?;

    let l_sym = symmetrize_real_vv(&dense_real_to_vv(l_mat_h));
    let c_sym = symmetrize_real_vv(&dense_real_to_vv(c_mat_f));
    let r_sym = symmetrize_real_vv(&dense_real_to_vv(r_series_ohm));
    let g_sym = symmetrize_real_vv(&dense_real_to_vv(g_shunt_s));
    let gamma_vv = dense_real_to_vv(gamma);

    let (l_sqrt, l_inv_sqrt) = build_spd_roots("L", &l_sym)?;
    let (_, c_inv_sqrt) = build_spd_roots("C", &c_sym)?;

    let current_potential_a_w = 0.5 * quad_form_real(i_op_a, &r_sym);
    let voltage_potential_b_w = 0.5 * quad_form_real(v_op_v, &g_sym);
    let mut i_gamma_v = 0.0_f64;
    for (a, &ia) in i_op_a.iter().enumerate() {
        for (b, &vb) in v_op_v.iter().enumerate() {
            i_gamma_v += ia * gamma_vv[a][b] * vb;
        }
    }
    let mixed_potential_p_w = -current_potential_a_w + voltage_potential_b_w + i_gamma_v;
    let max_josephson_inductance_inv_h = jj_l0_h.iter().filter(|&&l| l > 0.0).map(|&l| 1.0 / l).fold(0.0_f64, f64::max);

    // Theorem 5 (Part I, Eq. 8.15): mu_1 + mu_2 > 0 where
    // mu_1 = lambda_min(L^{-1/2} A_{ii} L^{-1/2}), mu_2 = lambda_min(C^{-1/2} B_{vv} C^{-1/2}).
    let w1 = symmetrize_real_vv(&matmul_real(&l_inv_sqrt, &matmul_real(&r_sym, &l_inv_sqrt)));
    let w2 = symmetrize_real_vv(&matmul_real(&c_inv_sqrt, &matmul_real(&g_sym, &c_inv_sqrt)));
    let (w1_eigs, _) = sym_eigh_scaled(&w1)?;
    let (w2_eigs, _) = sym_eigh_scaled(&w2)?;
    let mu_1 = w1_eigs[0];
    let mu_2 = w2_eigs[0];
    let mu_stability_margin = mu_1 + mu_2;

    // Theorem 3 (Part I, Eq. 8.9): if R_series > 0, ||L^{1/2} R^{-1} gamma C^{-1/2}||_2 < 1.
    let (r_eigs, _) = sym_eigh_scaled(&r_sym)?;
    let r_min_eig = r_eigs[0];
    let (thm3_ok, k_norm_str) = if r_min_eig > 1.0e-18 {
        let gamma_c_inv_sqrt = matmul_real(&gamma_vv, &c_inv_sqrt);
        let r_inv_gamma_c = solve_real_mat(&r_sym, &gamma_c_inv_sqrt)?;
        let k_mat = matmul_real(&l_sqrt, &r_inv_gamma_c);
        let k_gram = symmetrize_real_vv(&matmul_real(&transpose_real(&k_mat), &k_mat));
        let (k_eigs, _) = sym_eigh_scaled(&k_gram)?;
        let k_norm = k_eigs.iter().copied().fold(0.0_f64, f64::max).max(0.0).sqrt();
        (k_norm < 1.0 - 1.0e-12, format!("{k_norm:.6e}"))
    } else {
        (false, "inf(R_series not PD)".to_string())
    };

    let is_globally_stable = mu_stability_margin > 0.0 || thm3_ok;
    let detail = format!(
        "mu1={mu_1:.3e} s^-1, mu2={mu_2:.3e} s^-1, mu1+mu2={mu_stability_margin:.3e} s^-1, ||K||_2={k_norm_str}"
    );

    Ok(BraytonMoserAnalysis {
        current_potential_a_w,
        voltage_potential_b_w,
        mixed_potential_p_w,
        max_josephson_inductance_inv_h,
        mu_stability_margin,
        is_globally_stable,
        detail,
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

    #[test]
    fn kyp_rejects_nonpassive_system() {
        // Active negative resistance feedthrough D = [-10.0] fails Positive Real Lemma
        let sys = StateSpaceSystem {
            port_names: vec!["p0".into()],
            a: vec![vec![-1.0e8, -2.0 * PI * 5.0e9], vec![2.0 * PI * 5.0e9, 0.0]],
            b: vec![vec![1.0e6], vec![0.0]],
            c: vec![vec![1.0e6, 0.0]],
            d: vec![vec![-10.0]],
        };
        let cert = certify_kyp_and_youla_factor(&sys, &[2.5e9, 4.0e9, 6.0e9]).unwrap();
        assert!(!cert.is_passive);
        assert!(cert.min_hermitian_z_eig < 0.0);
        assert!(cert.min_lmi_eig < 0.0);
    }

    #[test]
    fn brayton_moser_separates_stable_vs_unstable_regimes() {
        let l = Dense::from_fn(1, 1, |_, _| 10.0e-9_f64);
        let c = Dense::from_fn(1, 1, |_, _| 100.0e-15_f64);
        let gamma = Dense::from_fn(1, 1, |_, _| 1.0_f64);
        let i_op = [1.0e-3_f64];
        let v_op = [2.0e-3_f64];

        // 1. Passive lossy RLC + JJ
        let r_pass = Dense::from_fn(1, 1, |_, _| 50.0_f64);
        let g_pass = Dense::from_fn(1, 1, |_, _| 1.0e-3_f64);
        let bm_pass =
            analyze_brayton_moser_stability(&l, &c, &r_pass, &g_pass, &gamma, &i_op, &v_op, &[10.0e-9]).unwrap();
        let expected_a = 0.5 * 50.0 * 1.0e-6;
        let expected_b = 0.5 * 1.0e-3 * 4.0e-6;
        let expected_p = -expected_a + expected_b + 1.0e-3 * 2.0e-3;
        assert!((bm_pass.current_potential_a_w - expected_a).abs() < 1.0e-15);
        assert!((bm_pass.voltage_potential_b_w - expected_b).abs() < 1.0e-15);
        assert!((bm_pass.mixed_potential_p_w - expected_p).abs() < 1.0e-15);
        assert!((bm_pass.max_josephson_inductance_inv_h - 1.0e8).abs() < 1.0);
        assert!(bm_pass.mu_stability_margin > 0.0);
        assert!(bm_pass.is_globally_stable);

        // 2. Unstable active negative conductance (fails Theorem 5 AND ||K|| > 1)
        let r_act = Dense::from_fn(1, 1, |_, _| 10.0_f64);
        let g_act = Dense::from_fn(1, 1, |_, _| -2.0e-3_f64);
        let bm_act = analyze_brayton_moser_stability(&l, &c, &r_act, &g_act, &gamma, &i_op, &v_op, &[]).unwrap();
        assert!(bm_act.mu_stability_margin < 0.0);
        assert!(!bm_act.is_globally_stable);

        // 3. Theorem 3 sharp non-oscillation rescue: mu1 + mu2 < 0 yet ||K||_2 = sqrt(L / (R^2 C)) < 1
        let r_thm3 = Dense::from_fn(1, 1, |_, _| 500.0_f64);
        let g_thm3 = Dense::from_fn(1, 1, |_, _| -8.0e-3_f64);
        let bm_thm3 = analyze_brayton_moser_stability(&l, &c, &r_thm3, &g_thm3, &gamma, &i_op, &v_op, &[]).unwrap();
        assert!(bm_thm3.mu_stability_margin < 0.0);
        assert!(bm_thm3.is_globally_stable, "Theorem 3 should certify stability: {:?}", bm_thm3);
    }
}
