// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Anderson–Vongpanitlerd (1973) Positive Real Lemma (KYP), bilinear Riccati passivity certification,
//! Youla (1961) para-Hermitian spectral factorization, scaled Hermitian eigensolver utilities,
//! and Brayton–Moser (1964) mixed-potential stability criteria.

use femcore::linalg::dense::{hermitian_eig, Dense};
use femcore::linalg::driver::{dense_eigh, pinv_f64};
use femcore::linalg::prom::solve_dense_complex_multi;
use femcore::linalg::scalar::C64;
use nyx_physics::Error;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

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

/// Exact power-of-two Frobenius/entry scale factor for a dense complex matrix.
pub(crate) fn pow2_scale_dense(m: &Dense<C64>) -> f64 {
    let mut max_abs = 0.0_f64;
    for r in 0..m.rows() {
        for c in 0..m.cols() {
            max_abs = max_abs.max(m[(r, c)].norm());
        }
    }
    if max_abs > 0.0 && max_abs.is_finite() {
        2.0_f64.powi(max_abs.log2().ceil() as i32)
    } else {
        1.0
    }
}

/// Calls `hermitian_eig` after exact IEEE-754 power-of-2 normalization to O(1), preventing `faer`
/// divide-and-conquer / QR threshold degradation on ~1e11 Hz or ~1e-15 F scales.
pub fn scaled_hermitian_eig(m: &Dense<C64>) -> Result<(Vec<f64>, Dense<C64>), Error> {
    let scale = pow2_scale_dense(m);
    if scale == 1.0 {
        return hermitian_eig(m).map_err(|e| Error::from_kernel(e.to_string()));
    }
    let inv = 1.0 / scale;
    let m_norm = Dense::from_fn(m.rows(), m.cols(), |r, c| m[(r, c)].scale(inv));
    let (mut evals, evecs) = hermitian_eig(&m_norm).map_err(|e| Error::from_kernel(e.to_string()))?;
    for e in &mut evals {
        *e *= scale;
    }
    Ok((evals, evecs))
}

pub(crate) fn pow2_scale_slice(vals: &[f64]) -> f64 {
    let max_abs = vals.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    if max_abs > 0.0 && max_abs.is_finite() {
        2.0_f64.powi(max_abs.log2().ceil() as i32)
    } else {
        1.0
    }
}

pub(crate) fn sym_eigh_scaled(m: &[Vec<f64>]) -> Result<(Vec<f64>, Vec<Vec<f64>>), Error> {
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

pub(crate) fn herm_eigh_scaled_c64(m: &Dense<C64>) -> Result<(Vec<f64>, Dense<C64>), Error> {
    scaled_hermitian_eig(m)
}

pub(crate) fn matmul_real(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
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

pub(crate) fn transpose_real(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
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

pub(crate) fn frob_norm(a: &[Vec<f64>]) -> f64 {
    a.iter().flat_map(|r| r.iter()).map(|&v| v * v).sum::<f64>().sqrt()
}

pub(crate) fn eye_mat(n: usize) -> Vec<Vec<f64>> {
    let mut out = vec![vec![0.0_f64; n]; n];
    for (i, row) in out.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    out
}

pub(crate) fn solve_real_mat(a: &[Vec<f64>], b: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, Error> {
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
