// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Williamson symplectic normal form (1936) and Faddeev–Jackiw presymplectic constraint reduction (1988)
//! for non-reciprocal gyrator and constrained superconducting quantum circuits.

use crate::circuit::assemble::scaled_hermitian_eig;
use femcore::linalg::dense::Dense;
use femcore::linalg::driver::dense_eigh;
use femcore::linalg::scalar::C64;
use nyx_physics::Error;
use std::f64::consts::PI;

/// Canonical Williamson symplectic decomposition `S^T M S = diag(omega, omega)` and `S^T J S = J`.
#[derive(Clone, Debug)]
pub struct WilliamsonDecomposition {
    /// Positive symplectic eigenvalues `(omega_0, ..., omega_{n-1})` in ascending order.
    pub symplectic_evals: Vec<f64>,
    /// Symplectic matrix `S` (`2n x 2n`) mapping canonical coordinates `zeta = (q, p)^T` to `z = S zeta`.
    pub s_matrix: Vec<Vec<f64>>,
    /// Frobenius error `||S^T J S - J||_F`.
    pub symplectic_err: f64,
    /// Relative Frobenius diagonalization error `||S^T M S - diag(omega, omega)||_F / ||diag(omega, omega)||_F`.
    pub diag_err: f64,
}

/// Canonical reduced quadratic+linear Hamiltonian from Faddeev–Jackiw + Darboux + Williamson reduction.
#[derive(Clone, Debug)]
pub struct FaddeevJackiwResult {
    /// Number of surviving canonical bosonic degrees of freedom (`m`).
    pub n_modes: usize,
    /// Eigenfrequencies `f_alpha = omega_alpha / (2*pi)` (Hz, ascending).
    pub freqs_hz: Vec<f64>,
    /// Linear flux-quadrature projection `Phi = T_q * x + T_p * p + delta_phi_wb` (`n_act x n_modes`),
    /// where `x_alpha, p_alpha` satisfy `[x_alpha, p_beta] = i * delta_{alpha,beta}` (units Wb).
    pub phi_from_x_wb: Vec<Vec<f64>>,
    pub phi_from_p_wb: Vec<Vec<f64>>,
    /// Constant static equilibrium flux shift `delta_phi_wb` (Wb, length `n_act`).
    pub delta_phi_wb: Vec<f64>,
    /// Linear flux bias drive energy `h_q * x + h_p * p` in Hz.
    pub linear_h_x_hz: Vec<f64>,
    pub linear_h_p_hz: Vec<f64>,
    /// Constant energy shift induced by eliminating constrained variables (Hz).
    pub e_const_shift_hz: f64,
    /// Symplectic certification error `||S^T J S - J||_F`.
    pub symplectic_err: f64,
    /// Number of algebraic constraints eliminated in Faddeev–Jackiw reduction.
    pub n_constraints_eliminated: usize,
}

const PLANCK_H: f64 = 6.626_070_15e-34;

fn canonical_j(n: usize) -> Vec<Vec<f64>> {
    let dim = 2 * n;
    let mut j = vec![vec![0.0_f64; dim]; dim];
    for i in 0..n {
        j[i][n + i] = 1.0;
        j[n + i][i] = -1.0;
    }
    j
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

fn pow2_scale_slice(vals: &[f64]) -> f64 {
    let max_abs = vals.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    if max_abs > 0.0 && max_abs.is_finite() {
        2.0_f64.powi(max_abs.log2().ceil() as i32)
    } else {
        1.0
    }
}

fn sym_eigh_scaled(m: &[Vec<f64>]) -> Result<(Vec<f64>, Vec<Vec<f64>>), Error> {
    let dim = m.len();
    if dim == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let mut flat = vec![0.0_f64; dim * dim];
    for i in 0..dim {
        if m[i].len() != dim {
            return Err(Error::invalid("matrix must be square"));
        }
        for j in 0..dim {
            flat[i * dim + j] = 0.5 * (m[i][j] + m[j][i]);
        }
    }
    let s = pow2_scale_slice(&flat);
    let inv_s = 1.0 / s;
    for v in &mut flat {
        *v *= inv_s;
    }
    let (mut evals, vecs) = dense_eigh(&flat, dim).map_err(Error::from_kernel)?;
    for e in &mut evals {
        *e *= s;
    }
    Ok((evals, vecs))
}

type DarbouxBasis = (Vec<f64>, Vec<Vec<f64>>, Vec<Vec<f64>>);

/// Builds orthonormal real Darboux pairs `(x_k, y_k)` from positive eigenpairs of Hermitian `A = i W`
/// where `W` is `2n x 2n` real skew-symmetric and invertible. Returns `(pos_sigmas, x_cols, y_cols)`.
fn extract_skew_darboux_basis(w: &[Vec<f64>]) -> Result<DarbouxBasis, Error> {
    let dim = w.len();
    if dim == 0 || !dim.is_multiple_of(2) {
        return Err(Error::invalid(format!(
            "skew-symmetric Darboux decomposition requires positive even dim, got {dim}"
        )));
    }
    let n = dim / 2;
    let mut h_mat = Dense::<C64>::zeros(dim, dim);
    for r in 0..dim {
        for c in (r + 1)..dim {
            let wij = 0.5 * (w[r][c] - w[c][r]);
            h_mat[(r, c)] = C64::new(0.0, wij);
            h_mat[(c, r)] = C64::new(0.0, -wij);
        }
    }
    let (evals, evecs) = scaled_hermitian_eig(&h_mat)?;
    let sigmas: Vec<f64> = evals[n..dim].to_vec();
    if sigmas.iter().any(|&s| !s.is_finite() || s <= 0.0) {
        return Err(Error::invalid("skew-symmetric matrix is singular during Darboux reduction"));
    }

    // Extract raw orthogonal (x_k, y_k) pairs from eigenvectors with lambda_k = +sigma_k > 0.
    // Since i W (u + i w) = sigma (u + i w) => W u = sigma w and W w = -sigma u.
    // Setting x = sqrt(2) u, y = -sqrt(2) w gives x^T W y = +sigma and x^T x = y^T y = 1.
    let sqrt2 = 2.0_f64.sqrt();
    let mut x_cols: Vec<Vec<f64>> = Vec::with_capacity(n);
    let mut y_cols: Vec<Vec<f64>> = Vec::with_capacity(n);
    for k in 0..n {
        let col = n + k;
        let mut xk: Vec<f64> = (0..dim).map(|r| sqrt2 * evecs[(r, col)].re).collect();
        let mut yk: Vec<f64> = (0..dim).map(|r| -sqrt2 * evecs[(r, col)].im).collect();

        // Modified Gram-Schmidt polish against previous pairs (handles degenerate clusters)
        for j in 0..k {
            let dot_xx: f64 = xk.iter().zip(&x_cols[j]).map(|(a, b)| a * b).sum();
            let dot_xy: f64 = xk.iter().zip(&y_cols[j]).map(|(a, b)| a * b).sum();
            for r in 0..dim {
                xk[r] -= dot_xx * x_cols[j][r] + dot_xy * y_cols[j][r];
            }
        }
        let nx = xk.iter().map(|v| v * v).sum::<f64>().sqrt();
        if nx <= 1.0e-12 {
            // Pick complementary direction from Im part if Re part vanished under phase choice
            xk = (0..dim).map(|r| sqrt2 * evecs[(r, col)].im).collect();
            for j in 0..k {
                let dot_xx: f64 = xk.iter().zip(&x_cols[j]).map(|(a, b)| a * b).sum();
                let dot_xy: f64 = xk.iter().zip(&y_cols[j]).map(|(a, b)| a * b).sum();
                for r in 0..dim {
                    xk[r] -= dot_xx * x_cols[j][r] + dot_xy * y_cols[j][r];
                }
            }
            let nx2 = xk.iter().map(|v| v * v).sum::<f64>().sqrt();
            for v in &mut xk {
                *v /= nx2.max(1.0e-30);
            }
            // Generate conjugate partner along W xk
            let mut wx = vec![0.0_f64; dim];
            for r in 0..dim {
                wx[r] = (0..dim).map(|c| 0.5 * (w[r][c] - w[c][r]) * xk[c]).sum();
            }
            yk = wx;
        } else {
            for v in &mut xk {
                *v /= nx;
            }
        }

        // Derive/polish yk via MGS against all x[0..=k] and y[0..k], aligned to W xk > 0
        for prev_x in &x_cols {
            let dot_yx: f64 = yk.iter().zip(prev_x).map(|(a, b)| a * b).sum();
            for r in 0..dim {
                yk[r] -= dot_yx * prev_x[r];
            }
        }
        let dot_yk_xk: f64 = yk.iter().zip(&xk).map(|(a, b)| a * b).sum();
        for r in 0..dim {
            yk[r] -= dot_yk_xk * xk[r];
        }
        for prev_y in &y_cols {
            let dot_yy: f64 = yk.iter().zip(prev_y).map(|(a, b)| a * b).sum();
            for r in 0..dim {
                yk[r] -= dot_yy * prev_y[r];
            }
        }
        let ny = yk.iter().map(|v| v * v).sum::<f64>().sqrt();
        for v in &mut yk {
            *v /= ny.max(1.0e-30);
        }
        // Ensure positive orientation xk^T W yk > 0
        let mut xwy = 0.0_f64;
        for r in 0..dim {
            let mut wy = 0.0_f64;
            for c in 0..dim {
                wy += 0.5 * (w[r][c] - w[c][r]) * yk[c];
            }
            xwy += xk[r] * wy;
        }
        if xwy < 0.0 {
            for v in &mut yk {
                *v = -*v;
            }
        }
        x_cols.push(xk);
        y_cols.push(yk);
    }

    Ok((sigmas, x_cols, y_cols))
}

/// Computes the canonical Williamson symplectic normal form `S^T M S = diag(omega, omega)`
/// and `S^T J S = J` for any `2n x 2n` real symmetric positive-definite matrix `M`.
pub fn williamson_normal_form(m: &[Vec<f64>]) -> Result<WilliamsonDecomposition, Error> {
    let dim = m.len();
    if dim == 0 || !dim.is_multiple_of(2) {
        return Err(Error::invalid(format!("Williamson normal form requires non-empty even dimension, got {dim}")));
    }
    let n = dim / 2;
    let (evals, evecs) = sym_eigh_scaled(m)?;
    let max_e = evals.iter().copied().fold(0.0_f64, f64::max);
    if max_e <= 0.0 || evals[0] <= 1.0e-13 * max_e {
        return Err(Error::invalid(format!(
            "Williamson normal form requires strictly positive-definite M (min_eig={:.3e})",
            evals[0]
        )));
    }

    let mut m_inv_sqrt = vec![vec![0.0_f64; dim]; dim];
    for (lam, v) in evals.iter().zip(&evecs) {
        let w = 1.0 / lam.sqrt();
        for i in 0..dim {
            for j in 0..dim {
                m_inv_sqrt[i][j] += w * v[i] * v[j];
            }
        }
    }

    let j_mat = canonical_j(n);
    let w_skew = matmul_real(&m_inv_sqrt, &matmul_real(&j_mat, &m_inv_sqrt));
    let (mu_pos, x_cols, y_cols) = extract_skew_darboux_basis(&w_skew)?;

    // Reverse order so symplectic_evals = 1 / mu_pos appear in ascending order: omega_0 <= ... <= omega_{n-1}.
    let mut symplectic_evals = Vec::with_capacity(n);
    let mut k_cols_x = Vec::with_capacity(n);
    let mut k_cols_y = Vec::with_capacity(n);
    for idx in (0..n).rev() {
        symplectic_evals.push(1.0 / mu_pos[idx]);
        k_cols_x.push(x_cols[idx].clone());
        k_cols_y.push(y_cols[idx].clone());
    }

    let mut k_mat = vec![vec![0.0_f64; dim]; dim];
    for a in 0..n {
        for r in 0..dim {
            k_mat[r][a] = k_cols_x[a][r];
            k_mat[r][n + a] = k_cols_y[a][r];
        }
    }

    let mut d_sqrt = vec![vec![0.0_f64; dim]; dim];
    for (a, &om) in symplectic_evals.iter().enumerate() {
        let s = om.sqrt();
        d_sqrt[a][a] = s;
        d_sqrt[n + a][n + a] = s;
    }

    let s_matrix = matmul_real(&m_inv_sqrt, &matmul_real(&k_mat, &d_sqrt));
    let st = transpose_real(&s_matrix);
    let st_j_s = matmul_real(&st, &matmul_real(&j_mat, &s_matrix));
    let mut j_diff = st_j_s;
    for i in 0..dim {
        for j in 0..dim {
            j_diff[i][j] -= j_mat[i][j];
        }
    }
    let symplectic_err = frob_norm(&j_diff);

    let st_m_s = matmul_real(&st, &matmul_real(m, &s_matrix));
    let mut diag_diff = st_m_s;
    let mut diag_norm_sq = 0.0_f64;
    for (a, &om) in symplectic_evals.iter().enumerate() {
        diag_diff[a][a] -= om;
        diag_diff[n + a][n + a] -= om;
        diag_norm_sq += 2.0 * om * om;
    }
    let diag_err = frob_norm(&diag_diff) / diag_norm_sq.sqrt().max(1.0);

    Ok(WilliamsonDecomposition { symplectic_evals, s_matrix, symplectic_err, diag_err })
}

fn find_skew_nullspace(w: &[Vec<f64>], tol_rel: f64) -> Result<Vec<Vec<f64>>, Error> {
    let d = w.len();
    if d == 0 {
        return Ok(Vec::new());
    }
    let wt = transpose_real(w);
    let wtw = matmul_real(&wt, w);
    let (evals, vecs) = sym_eigh_scaled(&wtw)?;
    let max_e = evals.iter().copied().fold(0.0_f64, f64::max);
    let thresh = if max_e > 0.0 { tol_rel * tol_rel * max_e } else { 1.0e-24 };
    let mut null_vecs = Vec::new();
    for (lam, v) in evals.into_iter().zip(vecs) {
        if lam <= thresh {
            null_vecs.push(v);
        }
    }
    Ok(null_vecs)
}

/// Drops one vector direction `dir` (unit vector) cleanly using Householder/QR orthogonal complement `Q_keep`.
fn orthogonal_complement_basis(dir: &[f64]) -> Vec<Vec<f64>> {
    let d = dir.len();
    let mut cols: Vec<Vec<f64>> = Vec::with_capacity(d - 1);
    let mut pivot = 0usize;
    let mut best = 0.0_f64;
    for (i, &v) in dir.iter().enumerate() {
        if v.abs() > best {
            best = v.abs();
            pivot = i;
        }
    }
    let mut ortho = vec![dir.to_vec()];
    for e_i in 0..d {
        if e_i == pivot {
            continue;
        }
        let mut w = vec![0.0_f64; d];
        w[e_i] = 1.0;
        for prev in &ortho {
            let dot: f64 = w.iter().zip(prev).map(|(a, b)| a * b).sum();
            for r in 0..d {
                w[r] -= dot * prev[r];
            }
        }
        let nrm = w.iter().map(|v| v * v).sum::<f64>().sqrt();
        if nrm > 1.0e-12 {
            for v in &mut w {
                *v /= nrm;
            }
            ortho.push(w.clone());
            cols.push(w);
        }
    }
    let mut q = vec![vec![0.0_f64; cols.len()]; d];
    for (j, col) in cols.iter().enumerate() {
        for r in 0..d {
            q[r][j] = col[r];
        }
    }
    q
}

/// Executes Faddeev–Jackiw presymplectic reduction + Darboux + Williamson normal-form quantization
/// on a linear extended core `(C, Gamma, Y_G, h_flux_hz)` where `C` (F) may be singular (massless gyrator nodes),
/// `Gamma` (`1/H`) is the inductive matrix, and `Y_G` (`S`) is skew-symmetric gyration conductance.
///
/// `phi_to_act` (`n_act x n_sub`) maps local coordinates `Phi_sub` onto active nodal flux coordinates;
/// if reducing the full active space directly, pass `I_n`.
pub fn faddeev_jackiw_reduce(
    c_f: &[Vec<f64>],
    l_inv_h: &[Vec<f64>],
    y_gyr_s: &[Vec<f64>],
    h_flux_hz: &[f64],
) -> Result<FaddeevJackiwResult, Error> {
    let n = c_f.len();
    if n == 0 {
        return Err(Error::invalid("faddeev_jackiw_reduce requires non-empty matrices"));
    }
    if l_inv_h.len() != n || y_gyr_s.len() != n || h_flux_hz.len() != n {
        return Err(Error::invalid("faddeev_jackiw_reduce dimension mismatch"));
    }

    // Dimensional equalization scale Z_0 (Ohms): brings Omega^{-1}/C and Omega*Gamma onto unified rad/s scale.
    let c_max = c_f.iter().flatten().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let g_max = l_inv_h.iter().flatten().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let y_max = y_gyr_s.iter().flatten().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let c_ref = c_max.max(1.0e-18);
    let y2_over_c = if c_max > 0.0 { (y_max * y_max) / c_ref } else { 0.0 };
    let k_ref = g_max.max(y2_over_c).max(1.0e6);
    let z0 = (1.0 / (c_ref * k_ref)).sqrt();
    let sqrt_z0 = z0.sqrt();
    let inv_sqrt_z0 = 1.0 / sqrt_z0;

    // Rescale coordinates Phi = sqrt(z0) u_phi so C_hat = z0 C (s), Gamma_hat = z0 Gamma (s^-1), Y_hat = z0 Y_G (dimensionless).
    let (c_evals, c_vecs) = sym_eigh_scaled(c_f)?;
    let c_thresh = 1.0e-12 * c_max.max(1.0e-30);
    let mut keep_c = Vec::new();
    let mut drop_c = Vec::new();
    for (k, &lam) in c_evals.iter().enumerate() {
        if lam > c_thresh {
            keep_c.push((lam, &c_vecs[k]));
        } else {
            drop_c.push(&c_vecs[k]);
        }
    }
    let r = keep_c.len();
    let n0 = n - r;
    // Build orthogonal transformation U_c = [U_1 (n x r), U_0 (n x n0)]
    let mut u_c = vec![vec![0.0_f64; n]; n];
    for (col, (_, v)) in keep_c.iter().enumerate() {
        for row in 0..n {
            u_c[row][col] = v[row];
        }
    }
    for (offset, v) in drop_c.iter().enumerate() {
        for row in 0..n {
            u_c[row][r + offset] = v[row];
        }
    }
    let u_ct = transpose_real(&u_c);

    // Transform L_inv, Y_G, and linear bias into U_c coordinates, in scaled time/impedance units (rad/s)
    // Remember theta = Phi / phi0_2pi, and H_flux_J = h * h_flux_hz^T * theta = sqrt(z0) * b_u^T * u_phi
    let phi0 = PLANCK_H / (2.0 * 1.602_176_634e-19);
    let phi0_2pi = phi0 / (2.0 * PI);
    let hbar = PLANCK_H / (2.0 * PI);

    let y_tilde = matmul_real(&u_ct, &matmul_real(y_gyr_s, &u_c));
    let g_tilde = matmul_real(&u_ct, &matmul_real(l_inv_h, &u_c));

    // Work in Faddeev-Jackiw phase space xi = (u_phi_1 (r), u_phi_0 (n0), u_P1 (r)) of dimension d = n + r,
    // where Phi = sqrt(z0) * U_c * u_phi and P_1 = sqrt(z0) * C_1 * d(u_phi_1)/dt has dimension sqrt(z0)*Q/Phi scales:
    // H_J = 0.5 * (z0 u_phi^T g_tilde u_phi + 1/z0 u_P1^T C_1^{-1} u_P1) + b_u^T u_phi.
    let d_init = n + r;
    let mut omega = vec![vec![0.0_f64; d_init]; d_init];
    for i in 0..n {
        for j in 0..n {
            omega[i][j] = 0.5 * (y_tilde[i][j] - y_tilde[j][i]) * z0;
        }
    }
    for i in 0..r {
        omega[i][n + i] = 1.0;
        omega[n + i][i] = -1.0;
    }

    let mut m_quad = vec![vec![0.0_f64; d_init]; d_init];
    for i in 0..n {
        for j in 0..n {
            m_quad[i][j] = 0.5 * (g_tilde[i][j] + g_tilde[j][i]) * z0;
        }
    }
    for (i, &(c_lam, _)) in keep_c.iter().enumerate() {
        m_quad[n + i][n + i] = 1.0 / (c_lam * z0);
    }

    // Linear flux gradient g_lin in J / (scaled unit) with sign convention omega dxi = -(M xi - g_lin)
    let mut g_lin = vec![0.0_f64; d_init];
    for i in 0..n {
        let h_mode: f64 = (0..n).map(|row| u_c[row][i] * h_flux_hz[row]).sum();
        g_lin[i] = -PLANCK_H * h_mode * sqrt_z0 / phi0_2pi;
    }

    // Affine projection Phi_wb = T_phi * xi + delta_phi_wb (starts as [sqrt_z0 * U_c, 0])
    let mut t_phi = vec![vec![0.0_f64; d_init]; n];
    for i in 0..n {
        for j in 0..n {
            t_phi[i][j] = sqrt_z0 * u_c[i][j];
        }
    }
    let mut delta_phi = vec![0.0_f64; n];
    let mut e_const_j = 0.0_f64;
    let mut n_constraints_eliminated = 0usize;
    let _ = n0;

    // Iterative Faddeev-Jackiw presymplectic zero-mode elimination until omega is non-singular
    for _iter in 0..d_init {
        if omega.is_empty() {
            return Err(Error::invalid("Faddeev-Jackiw reduction eliminated all coordinates (no dynamical modes)"));
        }
        let null_vecs = find_skew_nullspace(&omega, 1.0e-10)?;
        if null_vecs.is_empty() {
            break;
        }
        let z = &null_vecs[0];
        let d_cur = omega.len();
        let mz: Vec<f64> = (0..d_cur).map(|i| (0..d_cur).map(|j| m_quad[i][j] * z[j]).sum()).collect();
        let mz_norm = mz.iter().map(|v| v * v).sum::<f64>().sqrt();
        let m_scale = frob_norm(&m_quad).max(1.0);

        if mz_norm <= 1.0e-12 * m_scale {
            // Pure cyclic gauge coordinate (zero energy & zero symplectic coupling): project out
            let q = orthogonal_complement_basis(z);
            let q_cols = q.first().map_or(0, Vec::len);
            if q_cols == 0 {
                omega.clear();
                break;
            }
            let qt = transpose_real(&q);
            omega = matmul_real(&qt, &matmul_real(&omega, &q));
            m_quad = matmul_real(&qt, &matmul_real(&m_quad, &q));
            g_lin = (0..q_cols).map(|c| (0..d_cur).map(|r| q[r][c] * g_lin[r]).sum()).collect();
            t_phi = matmul_real(&t_phi, &q);
        } else {
            // Holonomic algebraic constraint mz^T xi = z^T g_lin: solve Pivot and substitute!
            let z_dot_g: f64 = z.iter().zip(&g_lin).map(|(a, b)| a * b).sum();
            let mut piv = 0usize;
            let mut best = 0.0_f64;
            for (i, &v) in mz.iter().enumerate() {
                if v.abs() > best {
                    best = v.abs();
                    piv = i;
                }
            }
            let d_next = d_cur - 1;
            let mut e_step = vec![vec![0.0_f64; d_next]; d_cur];
            let mut c_out = 0usize;
            for j in 0..d_cur {
                if j == piv {
                    continue;
                }
                e_step[j][c_out] = 1.0;
                e_step[piv][c_out] = -mz[j] / mz[piv];
                c_out += 1;
            }
            let mut d_step = vec![0.0_f64; d_cur];
            d_step[piv] = z_dot_g / mz[piv];

            // Energy shift 0.5 d^T M d - g^T d
            let md: Vec<f64> = (0..d_cur).map(|i| (0..d_cur).map(|j| m_quad[i][j] * d_step[j]).sum()).collect();
            let d_md: f64 = d_step.iter().zip(&md).map(|(a, b)| a * b).sum();
            let g_d: f64 = g_lin.iter().zip(&d_step).map(|(a, b)| a * b).sum();
            e_const_j += 0.5 * d_md - g_d;

            // delta_phi += T_phi d_step; T_phi = T_phi E_step
            for (i, df) in delta_phi.iter_mut().enumerate() {
                *df += (0..d_cur).map(|k| t_phi[i][k] * d_step[k]).sum::<f64>();
            }
            t_phi = matmul_real(&t_phi, &e_step);

            let et = transpose_real(&e_step);
            omega = matmul_real(&et, &matmul_real(&omega, &e_step));
            m_quad = matmul_real(&et, &matmul_real(&m_quad, &e_step));
            g_lin = (0..d_next).map(|c| (0..d_cur).map(|r| e_step[r][c] * (g_lin[r] - md[r])).sum()).collect();
            n_constraints_eliminated += 1;
        }
    }

    let d_red = omega.len();
    if d_red == 0 || !d_red.is_multiple_of(2) {
        return Err(Error::invalid(format!("Faddeev-Jackiw reduced dimension {d_red} must be non-empty even")));
    }
    let m_modes = d_red / 2;

    // Bring reduced non-singular omega into canonical Darboux form D^T omega D = J_{2m}
    let (sigmas, x_cols, y_cols) = extract_skew_darboux_basis(&omega)?;
    let mut d_darboux = vec![vec![0.0_f64; d_red]; d_red];
    for k in 0..m_modes {
        let scale = 1.0 / sigmas[k].sqrt();
        for r_idx in 0..d_red {
            d_darboux[r_idx][k] = scale * x_cols[k][r_idx];
            d_darboux[r_idx][m_modes + k] = scale * y_cols[k][r_idx];
        }
    }

    let dt = transpose_real(&d_darboux);
    let m_darboux = matmul_real(&dt, &matmul_real(&m_quad, &d_darboux));
    let williamson = williamson_normal_form(&m_darboux)?;

    // Total canonical transform: xi = D * S * zeta_rad + c_shift? Keep zeta canonical under J_{2m}:
    // H = 0.5 sum_k omega_k (tilde_Phi_k^2 + tilde_Q_k^2) - g_zeta^T zeta + e_const_j
    let ds = matmul_real(&d_darboux, &williamson.s_matrix);
    let t_total = matmul_real(&t_phi, &ds);
    let g_zeta: Vec<f64> = (0..d_red).map(|c| (0..d_red).map(|r_idx| ds[r_idx][c] * g_lin[r_idx]).sum()).collect();

    // Express canonical variables as dimensionless quadrature pairs (x_alpha, p_alpha) with [x, p] = i:
    // zeta_alpha = sqrt(hbar) * x_alpha, zeta_{m + alpha} = sqrt(hbar) * p_alpha.
    // Energy in Hz: f_alpha * 0.5 * (x_alpha^2 + p_alpha^2) - (g_zeta_alpha * sqrt(hbar)/h) x_alpha - ...
    let sqrt_hbar = hbar.sqrt();
    let freqs_hz: Vec<f64> = williamson.symplectic_evals.iter().map(|&w| w / (2.0 * PI)).collect();
    let mut phi_from_x_wb = vec![vec![0.0_f64; m_modes]; n];
    let mut phi_from_p_wb = vec![vec![0.0_f64; m_modes]; n];
    for i in 0..n {
        for a in 0..m_modes {
            phi_from_x_wb[i][a] = t_total[i][a] * sqrt_hbar;
            phi_from_p_wb[i][a] = t_total[i][m_modes + a] * sqrt_hbar;
        }
    }
    let linear_h_x_hz: Vec<f64> = (0..m_modes).map(|a| -g_zeta[a] * sqrt_hbar / PLANCK_H).collect();
    let linear_h_p_hz: Vec<f64> = (0..m_modes).map(|a| -g_zeta[m_modes + a] * sqrt_hbar / PLANCK_H).collect();
    let e_const_shift_hz = e_const_j / PLANCK_H;
    let _ = inv_sqrt_z0;

    Ok(FaddeevJackiwResult {
        n_modes: m_modes,
        freqs_hz,
        phi_from_x_wb,
        phi_from_p_wb,
        delta_phi_wb: delta_phi,
        linear_h_x_hz,
        linear_h_p_hz,
        e_const_shift_hz,
        symplectic_err: williamson.symplectic_err,
        n_constraints_eliminated,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn williamson_normal_form_diagonalizes_non_diagonal_spd_matrix() {
        // Explicit correlated 4x4 SPD matrix
        let m = vec![
            vec![4.2, 0.7, -0.5, 0.3],
            vec![0.7, 3.1, 0.4, -0.6],
            vec![-0.5, 0.4, 2.8, 0.2],
            vec![0.3, -0.6, 0.2, 3.5],
        ];
        let w = williamson_normal_form(&m).unwrap();
        assert_eq!(w.symplectic_evals.len(), 2);
        assert!(w.symplectic_err < 1.0e-12, "symplectic_err={:e}", w.symplectic_err);
        assert!(w.diag_err < 1.0e-12, "diag_err={:e}", w.diag_err);
        assert!(w.symplectic_evals[0] > 0.0 && w.symplectic_evals[0] <= w.symplectic_evals[1]);
    }

    #[test]
    fn faddeev_jackiw_identical_lc_gyrator_matches_exact_analytical_splitting() {
        let c0 = 50.0e-15_f64;
        let l0 = 20.0e-9_f64;
        let g = 1.0 / 500.0_f64; // 2 mS gyrator conductance
        let c_f = vec![vec![c0, 0.0], vec![0.0, c0]];
        let l_inv = vec![vec![1.0 / l0, 0.0], vec![0.0, 1.0 / l0]];
        let y_gyr = vec![vec![0.0, g], vec![-g, 0.0]];
        let h_flux = vec![0.0, 0.0];

        let fj = faddeev_jackiw_reduce(&c_f, &l_inv, &y_gyr, &h_flux).unwrap();
        assert_eq!(fj.n_modes, 2);
        assert_eq!(fj.n_constraints_eliminated, 0);
        assert!(fj.symplectic_err < 1.0e-12);

        let w0 = 1.0 / (l0 * c0).sqrt();
        let shift = g / (2.0 * c0);
        let sq = (w0 * w0 + shift * shift).sqrt();
        let f_minus = (sq - shift) / (2.0 * PI);
        let f_plus = (sq + shift) / (2.0 * PI);
        assert!((fj.freqs_hz[0] - f_minus).abs() / f_minus < 1.0e-12, "got {} vs {f_minus}", fj.freqs_hz[0]);
        assert!((fj.freqs_hz[1] - f_plus).abs() / f_plus < 1.0e-12, "got {} vs {f_plus}", fj.freqs_hz[1]);
    }

    #[test]
    fn faddeev_jackiw_eliminates_massless_gyrator_constraint() {
        // 3 nodes: nodes 0 and 1 have capacitors and inductors; node 2 is MASSLESS (C_2 = 0)
        // with inductor L2 = 20 nH and gyrator coupling node 0 and node 2!
        // Constraint row 2: g * V_0 = -Phi_2 / L2 => reduces 3 nodes to 2 canonical modes without singularity.
        let c0 = 40.0e-15_f64;
        let c1 = 60.0e-15_f64;
        let l0 = 15.0e-9_f64;
        let l1 = 25.0e-9_f64;
        let l2 = 20.0e-9_f64;
        let g = 1.0 / 200.0_f64;
        let c_f = vec![vec![c0, 0.0, 0.0], vec![0.0, c1, 0.0], vec![0.0, 0.0, 0.0]];
        let l_inv = vec![vec![1.0 / l0, 0.0, 0.0], vec![0.0, 1.0 / l1, -0.2 / l1], vec![0.0, -0.2 / l1, 1.0 / l2]];
        let y_gyr = vec![vec![0.0, 0.0, g], vec![0.0, 0.0, 0.0], vec![-g, 0.0, 0.0]];
        let h_flux = vec![0.0; 3];

        let fj = faddeev_jackiw_reduce(&c_f, &l_inv, &y_gyr, &h_flux).unwrap();
        assert_eq!(fj.n_modes, 2);
        assert_eq!(fj.n_constraints_eliminated, 1);
        assert!(fj.symplectic_err < 1.0e-11);
        // Check analytical formula: L_2 * g^2 increases effective capacitance at node 0 to C_eff = C0 + L2 * g^2 (Wait: Phi_2 coupled to Phi_1 via l_inv[1][2] too!)
        assert!(fj.freqs_hz[0] > 1.0e9 && fj.freqs_hz[1] > fj.freqs_hz[0]);
    }

    #[test]
    fn quantize_circuit_gyrator_coupled_oscillators_and_jj_matches_analytical_spectrum() {
        use crate::circuit::quantize_circuit;
        use nyx_physics::{
            CircuitBasisConfig, CircuitBranch, CircuitBranchKind, CircuitSpec, ExtendedBasis, GyratorCoupling,
        };
        let c0 = 50.0e-15_f64;
        let l0 = 20.0e-9_f64;
        let g = 1.0 / 500.0_f64;
        let spec_lin = CircuitSpec {
            name: Some("gyrator_dual_lc".into()),
            branches: vec![
                CircuitBranch {
                    name: "C1".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: c0 },
                },
                CircuitBranch {
                    name: "L1".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Inductor { l_h: l0 },
                },
                CircuitBranch {
                    name: "C2".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: c0 },
                },
                CircuitBranch {
                    name: "L2".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Inductor { l_h: l0 },
                },
            ],
            gyrators: vec![GyratorCoupling {
                name: "G12".into(),
                port1_a: "1".into(),
                port1_b: "0".into(),
                port2_a: "2".into(),
                port2_b: "0".into(),
                g_s: g,
            }],
            basis: CircuitBasisConfig {
                extended_basis: ExtendedBasis::Harmonic,
                n_ho_cut: 10,
                n_evals: 6,
                ..Default::default()
            },
            ..Default::default()
        };
        let (rep_lin, _) = quantize_circuit(&spec_lin).unwrap();
        assert!(rep_lin.transform.has_gyrators);
        assert!(rep_lin.transform.symplectic_err < 1.0e-12);

        let w0 = 1.0 / (l0 * c0).sqrt();
        let shift = g / (2.0 * c0);
        let sq = (w0 * w0 + shift * shift).sqrt();
        let f_minus = (sq - shift) / (2.0 * PI);
        let f_plus = (sq + shift) / (2.0 * PI);
        assert!((rep_lin.spectrum.f01_hz[0] - f_minus).abs() / f_minus < 1.0e-11);
        assert!((rep_lin.spectrum.f01_hz[1] - f_plus).abs() / f_plus < 1.0e-11);

        // Now add a nonlinear Josephson junction across port 1 -> tests momentum-quadrature exp(i(a phi + b n))
        let mut spec_jj = spec_lin;
        spec_jj.branches.push(CircuitBranch {
            name: "JJ1".into(),
            node_a: "0".into(),
            node_b: "1".into(),
            kind: CircuitBranchKind::Junction { e_j_hz: 2.0e9, c_j_f: 2.0e-15, harmonics: vec![] },
        });
        spec_jj.basis.n_ho_cut = 14;
        let (rep_jj, _) = quantize_circuit(&spec_jj).unwrap();
        assert!(rep_jj.max_residual < 1.0e-8);
        assert!(rep_jj.spectrum.alpha_hz[0].abs() > 1.0e6, "JJ must induce nonzero anharmonicity on hybridized mode");
    }
}
