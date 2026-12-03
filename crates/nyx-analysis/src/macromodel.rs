// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Rational Vector Fitting (`ADR 0153`), Hamiltonian passivity certification and enforcement,
//! Cayley-transformed KYP / Youla spectral certification, and SPICE3 `.subckt` / Verilog-A `.va`
//! macromodel synthesis for multi-port scattering networks (`e^{+j\omega t}`, `s = j\omega`).

#![allow(clippy::needless_range_loop)]

use crate::passivity::{
    certify_kyp_and_youla_factor, frob_norm, matmul_real, solve_real_mat, sym_eigh_scaled, transpose_real,
    KypCertificate, StateSpaceSystem,
};
use femcore::linalg::dense::{reorder, schur, solve_small, Dense};
use femcore::linalg::faer_glue::{generalized_eig_c64, thin_svd_uv_c64};
use femcore::linalg::scalar::C64;
use nyx_physics::Error;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::f64::consts::PI;
use std::fmt::Write as _;

const DEFAULT_ORDER: usize = 8;
const MAX_VF_ORDER: usize = 64;
const PASSIVITY_LIMIT_TOL: f64 = 1.0 + 1.0e-9;
const PASSIVITY_ENFORCE_TARGET: f64 = 1.0 - 1.0e-7;

/// Configuration options for multi-port scattering Vector Fitting and passivity enforcement.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MacromodelOptions {
    /// Target number of poles `N_p` (automatically clamped when `freqs_hz.len()` is small; default `8`).
    #[serde(default = "default_order")]
    pub order: usize,
    /// Maximum Relaxed Vector Fitting pole-relocation iterations (default `14`).
    #[serde(default = "default_max_vf_iters")]
    pub max_vf_iters: usize,
    /// Whether to enforce matrix passivity (`sigma_max(S(j*omega)) <= 1 + 1e-9`; default `true`).
    #[serde(default = "default_true")]
    pub enforce_passivity: bool,
    /// Whether to enforce reciprocity `S = S^T` (`None` auto-detects from input `S`; `Some(bool)` overrides).
    #[serde(default)]
    pub enforce_reciprocal: Option<bool>,
    /// Optional explicit real port reference impedances (Ohm); defaults to `[50.0; P]`.
    #[serde(default)]
    pub z0_ohm: Option<Vec<f64>>,
    /// Subcircuit / module name emitted in `.subckt` and `.va` text (default `"nyx_macromodel"`).
    #[serde(default = "default_model_name")]
    pub model_name: String,
    /// Maximum passivity enforcement iterations (default `24`).
    #[serde(default = "default_max_passivity_iters")]
    pub max_passivity_iters: usize,
}

fn default_order() -> usize {
    DEFAULT_ORDER
}
fn default_max_vf_iters() -> usize {
    14
}
fn default_true() -> bool {
    true
}
fn default_model_name() -> String {
    "nyx_macromodel".to_string()
}
fn default_max_passivity_iters() -> usize {
    24
}

impl Default for MacromodelOptions {
    fn default() -> Self {
        Self {
            order: default_order(),
            max_vf_iters: default_max_vf_iters(),
            enforce_passivity: true,
            enforce_reciprocal: None,
            z0_ohm: None,
            model_name: default_model_name(),
            max_passivity_iters: default_max_passivity_iters(),
        }
    }
}

/// Complex continuous-time pole (`rad/s`, `Re(p) < 0`) and its `P x P` residue matrix (`e^{+j*omega*t}`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PoleResidue {
    /// Real part of pole `alpha < 0` (`rad/s`).
    pub pole_re_rad_s: f64,
    /// Imaginary part of pole `beta` (`rad/s`); `beta > 0` indicates a conjugate pair `alpha +/- j*beta`.
    pub pole_im_rad_s: f64,
    /// True when this entry represents a conjugate pair `p, p^*` with residue pair `R, R^*`.
    pub is_conjugate_pair: bool,
    /// Real part of `P x P` residue matrix `Re(R)` (`rad/s`).
    pub residue_re: Vec<Vec<f64>>,
    /// Imaginary part of `P x P` residue matrix `Im(R)` (`rad/s`; identically zero for real poles).
    pub residue_im: Vec<Vec<f64>>,
}

/// Hamiltonian passivity diagnostic and enforcement summary across `[0, +inf)`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PassivityReport {
    /// Peak `sigma_max(S(j*omega))` observed before passivity enforcement (grid + Hamiltonian scan).
    pub max_sigma_before: f64,
    /// Peak `sigma_max(S(j*omega))` after enforcement (grid + Hamiltonian scan).
    pub max_sigma_after: f64,
    /// Sorted strictly positive crossover frequencies `f_c = omega_c / (2*pi)` (Hz) where `sigma(S) == 1`.
    pub crossover_freqs_hz_before: Vec<f64>,
    /// Positive crossover frequencies remaining after enforcement (empty when strictly passive).
    pub crossover_freqs_hz_after: Vec<f64>,
    /// True when passivity enforcement modified the fitted residue matrix `C` or feedthrough `D`.
    pub was_enforced: bool,
    /// Number of passivity enforcement iterations executed.
    pub enforcement_iters: usize,
    /// True when global continuous-frequency passivity holds (`max_sigma_after <= 1 + 1e-9`).
    pub is_globally_passive: bool,
    /// Positive-real Cayley impedance (`Z` or `Y` / regularized feedthrough) KYP + Youla spectral certificate.
    pub kyp_certificate: KypCertificate,
    /// Non-zero if reactive-at-infinity (`sigma_max(D) ~ 1`) required tiny series regularization `dR` for KYP Riccati.
    pub kyp_feedthrough_reg_ohm: f64,
}

/// Complete Vector Fitted multi-port scattering macromodel with passivity certificate and netlists.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MacromodelReport {
    pub model_name: String,
    pub port_names: Vec<String>,
    pub z0_ohm: Vec<f64>,
    pub order: usize,
    pub is_reciprocal: bool,
    pub vf_iters: usize,
    /// Root-mean-square Frobenius error of Vector Fitting prior to passivity perturbation.
    pub vf_rms_err: f64,
    /// Root-mean-square Frobenius error after passivity enforcement (equals `vf_rms_err` if untouched).
    pub final_rms_err: f64,
    /// Maximum point-wise relative Frobenius error across sweep frequencies.
    pub max_rel_err: f64,
    /// Asymptotic feedthrough matrix `D = S(infinity)` (`P x P`, real).
    pub d_matrix: Vec<Vec<f64>>,
    /// Frequency normalization scale `omega_scale` (`rad/s`) used during fitting and SPICE scaling.
    pub omega_scale_rad_s: f64,
    /// Physical real state-space matrices `(A, B, C, D)` for `S(s) = C (s I - A)^{-1} B + D`.
    pub state_space: StateSpaceSystem,
    /// Pole-residue expansion `S(s) = D + sum R_m/(s - p_m)`.
    pub poles_and_residues: Vec<PoleResidue>,
    /// Global Hamiltonian + KYP passivity verification report.
    pub passivity: PassivityReport,
    /// Standard SPICE3 `.subckt` netlist using strictly passive `R`, `C`, `G` elements.
    pub spice_subckt: String,
    /// IEEE 1364-2005 / Verilog-AMS `.va` behavioral module text.
    pub verilog_a: String,
}

/// Internal pole representation in normalized frequency `s_tilde = s / omega_scale`.
#[derive(Clone, Copy, Debug)]
enum NormPole {
    Real(f64),
    Conj { re: f64, im: f64 },
}

#[derive(Clone, Debug)]
struct VfFitCore {
    /// For each entry `(p_i, p_j)`, stores `(P_basis + 1)` real coefficients matching `vf_basis_matrix`.
    d_mat: Vec<Vec<f64>>,
    /// Per pole group: either Real (`idx` into residues) or Conj (`idx`, `idx+1` for `Re(R), Im(R)`).
    pole_residues: Vec<PoleResidueNorm>,
    vf_rms_err: f64,
    iters: usize,
}

#[derive(Clone, Debug)]
struct PoleResidueNorm {
    pole: NormPole,
    re: Vec<Vec<f64>>,
    im: Vec<Vec<f64>>,
}

fn validate_inputs(
    port_names: &[String],
    freqs_hz: &[f64],
    s_mats: &[Dense<C64>],
    z0_ohm: &[f64],
) -> Result<(usize, f64, Vec<usize>, bool), Error> {
    let p = port_names.len();
    if p == 0 {
        return Err(Error::invalid("macromodel requires at least 1 port"));
    }
    if freqs_hz.len() < 2 {
        return Err(Error::invalid("macromodel requires at least 2 frequency points"));
    }
    if s_mats.len() != freqs_hz.len() {
        return Err(Error::invalid("freqs_hz and s_mats length mismatch"));
    }
    if z0_ohm.len() != p || z0_ohm.iter().any(|&z| !z.is_finite() || z <= 0.0) {
        return Err(Error::invalid("z0_ohm must have P positive finite entries"));
    }
    for (k, (&f, s)) in freqs_hz.iter().zip(s_mats).enumerate() {
        if !f.is_finite() || f < 0.0 {
            return Err(Error::invalid(format!("non-finite or negative frequency at index {k}: {f}")));
        }
        if s.rows() != p || s.cols() != p || !s.is_finite() {
            return Err(Error::invalid(format!("s_mats[{k}] must be finite {p}x{p}")));
        }
    }

    let mut order_idx: Vec<usize> = (0..freqs_hz.len()).collect();
    order_idx.sort_by(|&a, &b| freqs_hz[a].total_cmp(&freqs_hz[b]));
    for w in order_idx.windows(2) {
        if (freqs_hz[w[0]] - freqs_hz[w[1]]).abs() <= 0.0 {
            return Err(Error::invalid("freqs_hz must contain distinct frequencies"));
        }
    }

    let max_omega = order_idx.iter().map(|&i| 2.0 * PI * freqs_hz[i]).fold(0.0_f64, f64::max).max(1.0);

    // Check reciprocity on raw input matrices
    let mut asym_sq = 0.0_f64;
    let mut norm_sq = 0.0_f64;
    for s in s_mats {
        for i in 0..p {
            for j in 0..p {
                let v = s[(i, j)];
                norm_sq += v.norm_sqr();
                asym_sq += (s[(i, j)] - s[(j, i)]).norm_sqr();
            }
        }
    }
    let looks_reciprocal = asym_sq.sqrt() <= 1.0e-6 * norm_sq.sqrt().max(1.0);

    Ok((p, max_omega, order_idx, looks_reciprocal))
}

fn sanitize_identifier(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len().max(1));
    for (i, ch) in raw.chars().enumerate() {
        let ok = ch.is_ascii_alphanumeric() || ch == '_';
        let c = if ok { ch } else { '_' };
        if i == 0 && c.is_ascii_digit() {
            out.push('p');
        }
        out.push(c);
    }
    if out.is_empty() {
        out.push_str("port");
    }
    out
}

/// Counts scalar real basis functions per pole list (`Real` -> 1, `Conj` -> 2).
fn basis_col_count(poles: &[NormPole]) -> usize {
    poles.iter().map(|p| if matches!(p, NormPole::Real(_)) { 1 } else { 2 }).sum()
}

/// Evaluates `Phi(tilde_omega)` where row `2*k` is Re and `2*k + 1` is Im,
/// columns are `[pole basis ..., 1.0 (d_term)]`.
fn build_vf_basis_real(w_norm: &[f64], poles: &[NormPole]) -> Vec<Vec<f64>> {
    let nf = w_norm.len();
    let nb = basis_col_count(poles) + 1;
    let mut phi = vec![vec![0.0_f64; nb]; 2 * nf];
    for (k, &w) in w_norm.iter().enumerate() {
        let s = C64::new(0.0, w);
        let mut col = 0;
        for &p in poles {
            match p {
                NormPole::Real(a) => {
                    let v = C64::ONE / (s - C64::new(a, 0.0));
                    phi[2 * k][col] = v.re;
                    phi[2 * k + 1][col] = v.im;
                    col += 1;
                }
                NormPole::Conj { re, im } => {
                    let p_c = C64::new(re, im);
                    let pc_c = C64::new(re, -im);
                    let t1 = C64::ONE / (s - p_c);
                    let t2 = C64::ONE / (s - pc_c);
                    let sum_v = t1 + t2;
                    let diff_v = C64::I * (t1 - t2);
                    phi[2 * k][col] = sum_v.re;
                    phi[2 * k + 1][col] = sum_v.im;
                    phi[2 * k][col + 1] = diff_v.re;
                    phi[2 * k + 1][col + 1] = diff_v.im;
                    col += 2;
                }
            }
        }
        phi[2 * k][col] = 1.0;
        phi[2 * k + 1][col] = 0.0;
    }
    phi
}

fn initial_norm_poles(w_norm: &[f64], n_poles: usize, damp_ratio: f64) -> Vec<NormPole> {
    let w_min = w_norm.first().copied().unwrap_or(0.0).max(0.0);
    let w_max = w_norm.last().copied().unwrap_or(1.0).max(1.0e-6);
    if n_poles == 1 {
        let mid = 0.5 * (w_min + w_max).max(1.0e-2);
        return vec![NormPole::Real(-mid)];
    }

    let broadband = w_min < 0.05 * w_max;
    let mut poles = Vec::new();
    let n_real = if broadband && n_poles >= 6 { 2 + (n_poles % 2) } else { n_poles % 2 };
    let n_pairs = (n_poles - n_real) / 2;

    if n_real > 0 {
        let r_lo = (w_min.max(1.0e-3 * w_max)).max(1.0e-4);
        let r_hi = w_max.max(r_lo * 1.1);
        for i in 0..n_real {
            let alpha = if n_real == 1 {
                0.5 * (w_min + w_max).max(1.0e-2)
            } else {
                let t = i as f64 / (n_real - 1) as f64;
                r_lo * (r_hi / r_lo).powf(t)
            };
            poles.push(NormPole::Real(-alpha.max(1.0e-4)));
        }
    }

    if n_pairs > 0 {
        let lo = if broadband { w_min.max(0.02 * w_max) } else { w_min + 0.02 * (w_max - w_min) };
        let hi = w_max;
        for i in 0..n_pairs {
            let t = if n_pairs == 1 { 0.5 } else { i as f64 / (n_pairs - 1) as f64 };
            let beta = if broadband && lo > 0.0 { lo * (hi / lo).powf(t) } else { lo + t * (hi - lo) };
            let beta_c = beta.max(1.0e-4);
            let alpha = -(damp_ratio * beta_c).max(1.0e-4);
            poles.push(NormPole::Conj { re: alpha, im: beta_c });
        }
    }
    poles
}

/// Real thin-SVD pseudoinverse solve `min ||A x - b||_2` (deterministic for `cols <= 128`).
fn solve_ls_svd_real(a: &[Vec<f64>], b_cols: &[Vec<f64>], rtol: f64) -> Result<Vec<Vec<f64>>, Error> {
    let m = a.len();
    if m == 0 {
        return Err(Error::invalid("empty matrix in solve_ls_svd_real"));
    }
    let n = a[0].len();
    if n == 0 || m < n {
        return Err(Error::invalid(format!("underdetermined LS matrix {m}x{n}")));
    }
    let nrhs = b_cols.len();
    let mut data = vec![C64::ZERO; m * n];
    for j in 0..n {
        for i in 0..m {
            data[j * m + i] = C64::new(a[i][j], 0.0);
        }
    }
    let (s_vals, u, v) =
        thin_svd_uv_c64(&data, m, n).map_err(|e| Error::invalid(format!("SVD failed in Vector Fitting: {e}")))?;
    let s_max = s_vals.first().copied().unwrap_or(0.0);
    let cutoff = rtol * s_max;

    // U^T * b for each RHS column
    let mut out = vec![vec![0.0_f64; n]; nrhs];
    for r in 0..nrhs {
        if b_cols[r].len() != m {
            return Err(Error::invalid("RHS length mismatch in solve_ls_svd_real"));
        }
        let mut ut_b = vec![0.0_f64; n];
        for k in 0..n {
            if s_vals[k] <= cutoff {
                continue;
            }
            let mut dot = 0.0_f64;
            for i in 0..m {
                dot += u[k * m + i].re * b_cols[r][i];
            }
            ut_b[k] = dot / s_vals[k];
        }
        // V * ut_b where thin_svd_uv_c64 returns column-major V: v[k * n + j] = V[j, k].
        for j in 0..n {
            let mut acc = 0.0_f64;
            for k in 0..n {
                acc += v[k * n + j].re * ut_b[k];
            }
            out[r][j] = acc;
        }
    }
    Ok(out)
}

/// In-place upper-triangular Householder QR on real matrix `mat` (`m` rows x `n` cols, `m >= n`).
/// Returns the upper `n x n` factor `R`.
fn householder_r_real(mat: &mut [Vec<f64>]) -> Vec<Vec<f64>> {
    let m = mat.len();
    let n = mat[0].len();
    let k_lim = m.min(n);
    for col in 0..k_lim {
        let mut norm_sq = 0.0_f64;
        for row in col..m {
            norm_sq += mat[row][col] * mat[row][col];
        }
        let norm_x = norm_sq.sqrt();
        if norm_x == 0.0 {
            continue;
        }
        let x0 = mat[col][col];
        let sign = if x0 >= 0.0 { 1.0 } else { -1.0 };
        let u0 = x0 + sign * norm_x;
        let mut v = vec![0.0_f64; m - col];
        v[0] = 1.0;
        for row in (col + 1)..m {
            v[row - col] = mat[row][col] / u0;
        }
        let mut v_norm_sq = 0.0_f64;
        for &vi in &v {
            v_norm_sq += vi * vi;
        }
        let tau = 2.0 / v_norm_sq;
        for c in col..n {
            let mut dot = 0.0_f64;
            for r in 0..v.len() {
                dot += v[r] * mat[col + r][c];
            }
            let scale = tau * dot;
            for r in 0..v.len() {
                mat[col + r][c] -= scale * v[r];
            }
        }
    }
    let out_rows = k_lim;
    mat[..out_rows].to_vec()
}

/// Relocates poles as the zeros of `sigma(s_tilde) = d_sigma + sum r_m / (s_tilde - a_m)`.
fn relocate_norm_poles(old_poles: &[NormPole], theta_sigma: &[f64]) -> Result<Vec<NormPole>, Error> {
    let n_p = basis_col_count(old_poles);
    if theta_sigma.len() != n_p + 1 {
        return Err(Error::invalid("theta_sigma dimension mismatch"));
    }
    let mut a_sig = vec![vec![0.0_f64; n_p]; n_p];
    let mut b_sig = vec![0.0_f64; n_p];
    let mut c_sig = vec![0.0_f64; n_p];
    let mut idx = 0;
    for &p in old_poles {
        match p {
            NormPole::Real(a) => {
                a_sig[idx][idx] = a;
                b_sig[idx] = 1.0;
                c_sig[idx] = theta_sigma[idx];
                idx += 1;
            }
            NormPole::Conj { re, im } => {
                a_sig[idx][idx] = re;
                a_sig[idx][idx + 1] = im;
                a_sig[idx + 1][idx] = -im;
                a_sig[idx + 1][idx + 1] = re;
                b_sig[idx] = 2.0;
                b_sig[idx + 1] = 0.0;
                c_sig[idx] = theta_sigma[idx];
                c_sig[idx + 1] = theta_sigma[idx + 1];
                idx += 2;
            }
        }
    }
    let d_sig = theta_sigma[n_p];

    let raw_eigs: Vec<C64> = if d_sig.abs() > 1.0e-6 {
        let mut h = Dense::zeros(n_p, n_p);
        for i in 0..n_p {
            for j in 0..n_p {
                h[(i, j)] = C64::new(a_sig[i][j] - b_sig[i] * c_sig[j] / d_sig, 0.0);
            }
        }
        let (t, _) = schur(&h).map_err(|e| Error::invalid(format!("Schur failed in VF pole relocation: {e}")))?;
        (0..n_p).map(|i| t[(i, i)]).collect()
    } else {
        // Generalized pencil avoiding 1/d_sigma division: [A, b; -c, -d] x = lam [I, 0; 0, 0] x
        let m_dim = n_p + 1;
        let mut ap = Dense::zeros(m_dim, m_dim);
        let mut bp = Dense::zeros(m_dim, m_dim);
        for i in 0..n_p {
            bp[(i, i)] = C64::ONE;
            ap[(i, n_p)] = C64::new(b_sig[i], 0.0);
            ap[(n_p, i)] = C64::new(-c_sig[i], 0.0);
            for j in 0..n_p {
                ap[(i, j)] = C64::new(a_sig[i][j], 0.0);
            }
        }
        ap[(n_p, n_p)] = C64::new(-d_sig, 0.0);
        let (lam, _) =
            generalized_eig_c64(&ap, &bp).map_err(|e| Error::invalid(format!("GEVD pole relocation failed: {e}")))?;
        let mut finite: Vec<C64> = lam.into_iter().filter(|z| z.is_finite() && z.norm() < 1.0e5).collect();
        while finite.len() < n_p {
            finite.push(C64::new(-0.5, 0.0));
        }
        finite.truncate(n_p);
        finite
    };

    // Stabilize into open LHP and bucket cleanly into Real + Conj pairs preserving total order `n_p`.
    let mut stabilized: Vec<C64> = raw_eigs
        .into_iter()
        .map(|z| {
            let re = -z.re.abs().clamp(1.0e-5, 500.0);
            let im = z.im.clamp(-500.0, 500.0);
            C64::new(re, im)
        })
        .collect();

    stabilized.sort_by(|a, b| b.im.total_cmp(&a.im).then_with(|| a.re.total_cmp(&b.re)));

    let mut new_poles = Vec::new();
    let mut used = vec![false; n_p];
    // First pair clear complex conjugates (+im with nearest -im)
    for i in 0..n_p {
        if used[i] {
            continue;
        }
        let zi = stabilized[i];
        if zi.im > 1.0e-7 * (1.0 + zi.re.abs()) {
            let mut best_j = None;
            let mut best_dist = f64::INFINITY;
            for j in (i + 1)..n_p {
                if !used[j] && stabilized[j].im < 0.0 {
                    let d = (zi.conj() - stabilized[j]).norm();
                    if d < best_dist {
                        best_dist = d;
                        best_j = Some(j);
                    }
                }
            }
            if let Some(j) = best_j {
                used[i] = true;
                used[j] = true;
                let avg_re = 0.5 * (zi.re + stabilized[j].re);
                let avg_im = 0.5 * (zi.im - stabilized[j].im).abs();
                new_poles.push(NormPole::Conj { re: avg_re.min(-1.0e-5), im: avg_im.max(1.0e-5) });
            }
        }
    }
    let mut leftovers: Vec<C64> = (0..n_p).filter(|&i| !used[i]).map(|i| stabilized[i]).collect();
    leftovers.sort_by(|a, b| a.re.total_cmp(&b.re));
    let mut li = 0;
    while li + 1 < leftovers.len() && leftovers[li].im.abs() > 1.0e-7 {
        let z1 = leftovers[li];
        let z2 = leftovers[li + 1];
        if (z1.im * z2.im) <= 0.0 {
            new_poles
                .push(NormPole::Conj { re: 0.5 * (z1.re + z2.re), im: 0.5 * (z1.im.abs() + z2.im.abs()).max(1.0e-5) });
            li += 2;
        } else {
            new_poles.push(NormPole::Real(z1.re.min(-1.0e-5)));
            li += 1;
        }
    }
    while li < leftovers.len() {
        new_poles.push(NormPole::Real(leftovers[li].re.min(-1.0e-5)));
        li += 1;
    }

    // Sanity check exact count
    if basis_col_count(&new_poles) != n_p {
        return Err(Error::invalid("internal VF pole pairing mismatch"));
    }
    Ok(new_poles)
}

fn run_vf_with_init(
    w_norm: &[f64],
    channels: &[Vec<C64>],
    pairs: &[(usize, usize)],
    p: usize,
    init_poles: Vec<NormPole>,
    max_iters: usize,
    is_reciprocal: bool,
) -> Result<VfFitCore, Error> {
    let nf = w_norm.len();
    let n_ch = channels.len();
    let mut poles = init_poles;
    let np = basis_col_count(&poles);
    let nb = np + 1;

    // Channel Frobenius scale for Relaxed VF weight
    let ch_norm_sq: f64 = channels.iter().flat_map(|v| v.iter()).map(|c| c.norm_sqr()).sum();
    let relaxed_weight = (ch_norm_sq / (nf as f64 * n_ch as f64)).sqrt().max(1.0e-6);

    let mut prev_rms = f64::INFINITY;
    let mut iters_done = 0usize;

    for iter in 0..max_iters {
        iters_done = iter + 1;
        let phi = build_vf_basis_real(w_norm, &poles);

        // Relaxed VF normalization constraint on sigma(s): sum_k Re(sigma(s_k)) = N_f
        let mut norm_row = vec![0.0_f64; nb];
        for col in 0..nb {
            let mut sum_re = 0.0_f64;
            for k in 0..nf {
                sum_re += phi[2 * k][col];
            }
            norm_row[col] = relaxed_weight * sum_re / (nf as f64).sqrt();
        }
        let norm_rhs = relaxed_weight * (nf as f64).sqrt();

        // Fast QR block elimination across channels: K_ch = [Phi | -S_ch * Phi] -> R_22
        let mut r22_stack: Vec<Vec<f64>> = Vec::with_capacity(n_ch * nb + 1);
        let mut r22_rhs: Vec<f64> = Vec::with_capacity(n_ch * nb + 1);
        for ch in channels {
            let mut k_mat = vec![vec![0.0_f64; 2 * nb]; 2 * nf];
            for k in 0..nf {
                let sv = ch[k];
                for c in 0..nb {
                    let ph_re = phi[2 * k][c];
                    let ph_im = phi[2 * k + 1][c];
                    k_mat[2 * k][c] = ph_re;
                    k_mat[2 * k + 1][c] = ph_im;
                    // -(sv * ph) = -(sv_re*ph_re - sv_im*ph_im) - j(sv_re*ph_im + sv_im*ph_re)
                    k_mat[2 * k][nb + c] = -(sv.re * ph_re - sv.im * ph_im);
                    k_mat[2 * k + 1][nb + c] = -(sv.re * ph_im + sv.im * ph_re);
                }
            }
            let r_fac = householder_r_real(&mut k_mat);
            let avail = r_fac.len();
            for row in nb..avail {
                r22_stack.push(r_fac[row][nb..2 * nb].to_vec());
                r22_rhs.push(0.0);
            }
        }
        r22_stack.push(norm_row);
        r22_rhs.push(norm_rhs);

        let theta_sigma = &solve_ls_svd_real(&r22_stack, &[r22_rhs], 1.0e-12)?[0];
        let next_poles = relocate_norm_poles(&poles, theta_sigma)?;

        // Check quick residual stability
        let max_shift = poles
            .iter()
            .zip(&next_poles)
            .map(|(a, b)| match (a, b) {
                (NormPole::Real(r1), NormPole::Real(r2)) => (r1 - r2).abs(),
                (NormPole::Conj { re: r1, im: i1 }, NormPole::Conj { re: r2, im: i2 }) => {
                    ((r1 - r2).powi(2) + (i1 - i2).powi(2)).sqrt()
                }
                _ => 1.0,
            })
            .fold(0.0_f64, f64::max);
        poles = next_poles;
        if iter >= 3 && max_shift < 1.0e-9 {
            break;
        }
        let _ = &mut prev_rms;
    }

    // Stage 2: Exact residue + D solve at final converged poles
    let phi = build_vf_basis_real(w_norm, &poles);
    let mut b_cols = Vec::with_capacity(n_ch);
    for ch in channels {
        let mut b = Vec::with_capacity(2 * nf);
        for v in ch {
            b.push(v.re);
            b.push(v.im);
        }
        b_cols.push(b);
    }
    let coeffs = solve_ls_svd_real(&phi, &b_cols, 1.0e-13)?;

    // Build P x P residue matrices + D matrix + compute exact RMS Frobenius error
    let mut d_mat = vec![vec![0.0_f64; p]; p];
    let mut pole_residues = Vec::with_capacity(poles.len());
    let mut idx = 0usize;
    for &pole in &poles {
        let mut r_re = vec![vec![0.0_f64; p]; p];
        let mut r_im = vec![vec![0.0_f64; p]; p];
        match pole {
            NormPole::Real(_) => {
                for (ch_i, &(pi, pj)) in pairs.iter().enumerate() {
                    let val = coeffs[ch_i][idx];
                    r_re[pi][pj] = val;
                    if is_reciprocal && pi != pj {
                        r_re[pj][pi] = val;
                    }
                }
                idx += 1;
            }
            NormPole::Conj { .. } => {
                for (ch_i, &(pi, pj)) in pairs.iter().enumerate() {
                    let vr = coeffs[ch_i][idx];
                    let vi = coeffs[ch_i][idx + 1];
                    r_re[pi][pj] = vr;
                    r_im[pi][pj] = vi;
                    if is_reciprocal && pi != pj {
                        r_re[pj][pi] = vr;
                        r_im[pj][pi] = vi;
                    }
                }
                idx += 2;
            }
        }
        pole_residues.push(PoleResidueNorm { pole, re: r_re, im: r_im });
    }
    for (ch_i, &(pi, pj)) in pairs.iter().enumerate() {
        let vd = coeffs[ch_i][nb - 1];
        d_mat[pi][pj] = vd;
        if is_reciprocal && pi != pj {
            d_mat[pj][pi] = vd;
        }
    }

    let ss_norm = assemble_state_space_from_norm(p, &pole_residues, &d_mat, 1.0);
    let mut err_sq = 0.0_f64;
    for k in 0..nf {
        let s_fit = eval_state_space_complex(&ss_norm, w_norm[k])?;
        for (ch_i, &(pi, pj)) in pairs.iter().enumerate() {
            let diff = s_fit[pi][pj] - channels[ch_i][k];
            let mult = if is_reciprocal && pi != pj { 2.0 } else { 1.0 };
            err_sq += mult * diff.norm_sqr();
        }
    }
    let vf_rms_err = (err_sq / (nf * p * p) as f64).sqrt();
    let _ = prev_rms;

    Ok(VfFitCore { d_mat, pole_residues, vf_rms_err, iters: iters_done })
}

/// Real state-space realization `(A, B, C, D)` of size `n_x = P * basis_col_count(poles)`
/// with `S(s) = C (s I - A)^{-1} B + D`.
fn assemble_state_space_from_norm(
    p: usize,
    pole_residues: &[PoleResidueNorm],
    d_mat: &[Vec<f64>],
    omega_scale: f64,
) -> StateSpaceSystem {
    let n_scalar: usize = pole_residues.iter().map(|pr| if matches!(pr.pole, NormPole::Real(_)) { 1 } else { 2 }).sum();
    let nx = p * n_scalar;
    let mut a = vec![vec![0.0_f64; nx]; nx];
    let mut b = vec![vec![0.0_f64; p]; nx];
    let mut c = vec![vec![0.0_f64; nx]; p];

    let mut offset = 0usize;
    for pr in pole_residues {
        match pr.pole {
            NormPole::Real(alpha) => {
                let alpha_s = alpha * omega_scale;
                for q in 0..p {
                    let row = offset + q;
                    a[row][row] = alpha_s;
                    b[row][q] = 1.0;
                    for i in 0..p {
                        c[i][row] = pr.re[i][q] * omega_scale;
                    }
                }
                offset += p;
            }
            NormPole::Conj { re, im } => {
                let re_s = re * omega_scale;
                let im_s = im * omega_scale;
                for q in 0..p {
                    let r1 = offset + q;
                    let r2 = offset + p + q;
                    a[r1][r1] = re_s;
                    a[r1][r2] = im_s;
                    a[r2][r1] = -im_s;
                    a[r2][r2] = re_s;
                    b[r1][q] = 2.0;
                    for i in 0..p {
                        c[i][r1] = pr.re[i][q] * omega_scale;
                        c[i][r2] = pr.im[i][q] * omega_scale;
                    }
                }
                offset += 2 * p;
            }
        }
    }

    let port_names = (0..p).map(|i| format!("p{i}")).collect();
    StateSpaceSystem { port_names, a, b, c, d: d_mat.to_vec() }
}

fn eval_q_matrix(sys: &StateSpaceSystem, omega: f64) -> Result<Vec<Vec<C64>>, Error> {
    let nx = sys.a.len();
    let p = sys.d.len();
    let mut m = Dense::zeros(nx, nx);
    for i in 0..nx {
        for j in 0..nx {
            m[(i, j)] = C64::new(if i == j { 0.0 } else { -sys.a[i][j] }, if i == j { omega } else { 0.0 });
            if i == j {
                m[(i, j)].re = -sys.a[i][i];
            }
        }
    }
    let mut cols = vec![vec![C64::ZERO; p]; nx];
    for col in 0..p {
        let mut rhs = vec![C64::ZERO; nx];
        for r in 0..nx {
            rhs[r] = C64::new(sys.b[r][col], 0.0);
        }
        let x = solve_small(&m, &rhs)
            .ok_or_else(|| Error::invalid("singular (j*omega*I - A) during macromodel evaluation"))?;
        for r in 0..nx {
            cols[r][col] = x[r];
        }
    }
    Ok(cols)
}

fn eval_state_space_complex(sys: &StateSpaceSystem, omega: f64) -> Result<Vec<Vec<C64>>, Error> {
    let p = sys.d.len();
    let nx = sys.a.len();
    let q = eval_q_matrix(sys, omega)?;
    let mut out = vec![vec![C64::ZERO; p]; p];
    for i in 0..p {
        for j in 0..p {
            let mut sum = C64::new(sys.d[i][j], 0.0);
            for k in 0..nx {
                sum += C64::new(sys.c[i][k], 0.0) * q[k][j];
            }
            out[i][j] = sum;
        }
    }
    Ok(out)
}

type ComplexSvd = (Vec<f64>, Vec<C64>, Vec<C64>);
type PassivityScan = (f64, Vec<f64>, Vec<(f64, f64)>);
type AbcMats = (Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<Vec<f64>>);

struct PassivityEnforceOutcome {
    max_before: f64,
    max_after: f64,
    crossings_before: Vec<f64>,
    crossings_after: Vec<f64>,
    was_enforced: bool,
    iters: usize,
}

/// Computes `S(j*omega) = U * diag(sigma) * V^H` (descending singular values).
fn svd_matrix_c64(mat: &[Vec<C64>]) -> Result<ComplexSvd, Error> {
    let p = mat.len();
    let mut data = vec![C64::ZERO; p * p];
    for j in 0..p {
        for i in 0..p {
            data[j * p + i] = mat[i][j];
        }
    }
    thin_svd_uv_c64(&data, p, p).map_err(|e| Error::invalid(format!("SVD failed at S(jw): {e}")))
}

fn sigma_max_c64(mat: &[Vec<C64>]) -> Result<f64, Error> {
    let (s, _, _) = svd_matrix_c64(mat)?;
    Ok(s.first().copied().unwrap_or(0.0))
}

fn real_mat_inv_spd_or_lu(m: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, Error> {
    let n = m.len();
    let mut eye = vec![vec![0.0_f64; n]; n];
    for i in 0..n {
        eye[i][i] = 1.0;
    }
    solve_real_mat(m, &eye)
}

/// Computes sorted strictly positive Hamiltonian crossover frequencies `omega_c > 0` (normalized scale)
/// where at least one singular value of `S(j*omega)` equals `gamma`.
fn hamiltonian_crossover_omegas(sys: &StateSpaceSystem, gamma: f64, omega_scale: f64) -> Result<Vec<f64>, Error> {
    let nx = sys.a.len();
    let p = sys.d.len();
    if nx == 0 {
        return Ok(Vec::new());
    }
    let scale = omega_scale.max(1.0);
    // Work in normalized frequency s_tilde = s / scale so matrices have O(1) entries!
    let a_s: Vec<Vec<f64>> = (0..nx).map(|i| (0..nx).map(|j| sys.a[i][j] / scale).collect()).collect();
    let c_s: Vec<Vec<f64>> = (0..p).map(|i| (0..nx).map(|j| sys.c[i][j] / scale).collect()).collect();

    let d_norm = {
        let d_c: Vec<Vec<C64>> = (0..p).map(|i| (0..p).map(|j| C64::new(sys.d[i][j], 0.0)).collect()).collect();
        sigma_max_c64(&d_c)?
    };

    let raw_eigs: Vec<C64> = if (gamma - d_norm).abs() > 1.0e-5 * gamma {
        // M = gamma^2 I - D^T D, N = gamma^2 I - D D^T
        let mut m_mat = vec![vec![0.0_f64; p]; p];
        let mut n_mat = vec![vec![0.0_f64; p]; p];
        for i in 0..p {
            for j in 0..p {
                let mut dtd = 0.0;
                let mut ddt = 0.0;
                for k in 0..p {
                    dtd += sys.d[k][i] * sys.d[k][j];
                    ddt += sys.d[i][k] * sys.d[j][k];
                }
                m_mat[i][j] = (if i == j { gamma * gamma } else { 0.0 }) - dtd;
                n_mat[i][j] = (if i == j { gamma * gamma } else { 0.0 }) - ddt;
            }
        }
        let m_inv = real_mat_inv_spd_or_lu(&m_mat)?;
        let n_inv = real_mat_inv_spd_or_lu(&n_mat)?;
        let dt_c = matmul_real(&transpose_real(&sys.d), &c_s);
        let b_m_inv = matmul_real(&sys.b, &m_inv);
        let h11_add = matmul_real(&b_m_inv, &dt_c);
        let h12 = matmul_real(&b_m_inv, &transpose_real(&sys.b));
        let h21_pos = matmul_real(&transpose_real(&c_s), &matmul_real(&n_inv, &c_s));

        let mut h = Dense::zeros(2 * nx, 2 * nx);
        for i in 0..nx {
            for j in 0..nx {
                let tl = a_s[i][j] + h11_add[i][j];
                h[(i, j)] = C64::new(tl, 0.0);
                h[(nx + j, nx + i)] = C64::new(-tl, 0.0);
                h[(i, nx + j)] = C64::new(h12[i][j], 0.0);
                h[(nx + i, j)] = C64::new(-h21_pos[i][j], 0.0);
            }
        }
        let (t, _) = schur(&h).map_err(|e| Error::invalid(format!("Hamiltonian Schur failed: {e}")))?;
        (0..(2 * nx)).map(|i| t[(i, i)]).collect()
    } else {
        // Descriptor generalized pencil handling singular gamma^2 I - D^T D (e.g. |D| = 1)
        let dim = 2 * nx + 2 * p;
        let mut ap = Dense::zeros(dim, dim);
        let mut ep = Dense::zeros(dim, dim);
        for i in 0..nx {
            ep[(i, i)] = C64::ONE;
            ep[(nx + i, nx + i)] = C64::ONE;
            for j in 0..nx {
                ap[(i, j)] = C64::new(a_s[i][j], 0.0);
                ap[(nx + j, nx + i)] = C64::new(-a_s[i][j], 0.0);
            }
            for col in 0..p {
                ap[(i, 2 * nx + col)] = C64::new(sys.b[i][col], 0.0);
                ap[(nx + i, 2 * nx + p + col)] = C64::new(-c_s[col][i], 0.0);
                ap[(2 * nx + col, i)] = C64::new(c_s[col][i], 0.0);
                ap[(2 * nx + p + col, nx + i)] = C64::new(sys.b[i][col], 0.0);
            }
        }
        for i in 0..p {
            for j in 0..p {
                ap[(2 * nx + i, 2 * nx + j)] = C64::new(sys.d[i][j], 0.0);
                ap[(2 * nx + p + i, 2 * nx + p + j)] = C64::new(sys.d[j][i], 0.0);
            }
            ap[(2 * nx + i, 2 * nx + p + i)] = C64::new(-gamma, 0.0);
            ap[(2 * nx + p + i, 2 * nx + i)] = C64::new(-gamma, 0.0);
        }
        let (lam, _) = generalized_eig_c64(&ap, &ep)
            .map_err(|e| Error::invalid(format!("descriptor Hamiltonian GEVD failed: {e}")))?;
        lam.into_iter().filter(|z| z.is_finite() && z.norm() < 1.0e5).collect()
    };

    let mut crossings = Vec::new();
    for z in raw_eigs {
        if z.im > 1.0e-7 && z.re.abs() <= 1.0e-5 * (1.0 + z.im) {
            crossings.push(z.im * scale);
        }
    }
    crossings.sort_by(|a, b| a.total_cmp(b));
    let mut dedup: Vec<f64> = Vec::new();
    for w in crossings {
        if dedup.last().is_none_or(|&prev| (w - prev).abs() > 1.0e-6 * w.max(1.0)) {
            dedup.push(w);
        }
    }
    Ok(dedup)
}

fn scan_global_passivity(
    sys: &StateSpaceSystem,
    freqs_hz: &[f64],
    omega_scale: f64,
    gamma_cross: f64,
) -> Result<PassivityScan, Error> {
    let crossings = hamiltonian_crossover_omegas(sys, gamma_cross, omega_scale)?;
    let mut anchors = vec![0.0_f64];
    anchors.extend(crossings.iter().copied());
    let w_top = crossings
        .last()
        .copied()
        .unwrap_or(0.0)
        .max(2.0 * PI * freqs_hz.iter().copied().fold(0.0_f64, f64::max))
        .max(omega_scale)
        * 4.0;
    anchors.push(w_top);

    let mut candidate_w = Vec::new();
    for &f in freqs_hz {
        candidate_w.push(2.0 * PI * f);
    }
    for win in anchors.windows(2) {
        let a = win[0];
        let b = win[1];
        if b > a {
            candidate_w.push(0.5 * (a + b));
            // 5 interior probes per Hamiltonian interval catch sharp violations
            for s in 1..=5 {
                let frac = s as f64 / 6.0;
                candidate_w.push(a + frac * (b - a));
            }
        }
    }
    candidate_w.push(0.0);
    candidate_w.push(omega_scale * 1.0e5);

    let mut max_sig = 0.0_f64;
    let mut peak_list: Vec<(f64, f64)> = Vec::new();
    for w in candidate_w {
        let s = eval_state_space_complex(sys, w)?;
        let sig = sigma_max_c64(&s)?;
        if sig > max_sig {
            max_sig = sig;
        }
        if sig > PASSIVITY_ENFORCE_TARGET {
            peak_list.push((w, sig));
        }
    }
    // Check D matrix (s -> inf) directly too
    let p = sys.d.len();
    let d_c: Vec<Vec<C64>> = (0..p).map(|i| (0..p).map(|j| C64::new(sys.d[i][j], 0.0)).collect()).collect();
    let d_sig = sigma_max_c64(&d_c)?;
    if d_sig > max_sig {
        max_sig = d_sig;
    }

    // Group nearby violated points retaining highest peak per neighborhood
    peak_list.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut reduced: Vec<(f64, f64)> = Vec::new();
    for (w, sig) in peak_list {
        if let Some(last) = reduced.last_mut() {
            if (w - last.0).abs() <= 0.02 * w.max(omega_scale * 1.0e-3) {
                if sig > last.1 {
                    *last = (w, sig);
                }
                continue;
            }
        }
        reduced.push((w, sig));
    }

    let crossing_hz = crossings.into_iter().map(|w| w / (2.0 * PI)).collect();
    Ok((max_sig, crossing_hz, reduced))
}

fn clamp_d_passivity(d: &mut [Vec<f64>], target: f64, reciprocal: bool) -> Result<bool, Error> {
    let p = d.len();
    let d_c: Vec<Vec<C64>> = (0..p).map(|i| (0..p).map(|j| C64::new(d[i][j], 0.0)).collect()).collect();
    let cur = sigma_max_c64(&d_c)?;
    if cur <= target {
        return Ok(false);
    }
    if reciprocal {
        let mut sym = vec![vec![0.0_f64; p]; p];
        for i in 0..p {
            for j in 0..p {
                sym[i][j] = 0.5 * (d[i][j] + d[j][i]);
            }
        }
        let (eigs, vecs) = sym_eigh_scaled(&sym)?;
        for i in 0..p {
            for j in 0..p {
                let mut val = 0.0_f64;
                for k in 0..p {
                    let ek = eigs[k].clamp(-target, target);
                    val += vecs[k][i] * ek * vecs[k][j];
                }
                d[i][j] = val;
            }
        }
    } else {
        let (s, u, v) = svd_matrix_c64(&d_c)?;
        for i in 0..p {
            for j in 0..p {
                let mut val = 0.0_f64;
                for k in 0..p {
                    let sk = s[k].min(target);
                    val += u[k * p + i].re * sk * v[k * p + j].re;
                }
                d[i][j] = val;
            }
        }
    }
    Ok(true)
}

/// Maps free parameter coordinates for `C` (keeping block-state structure & optional reciprocity).
struct CParamMap {
    /// For each free parameter: list of `(c_row, c_col, scale)`.
    groups: Vec<Vec<(usize, usize)>>,
}

impl CParamMap {
    fn build(p: usize, pole_residues: &[PoleResidueNorm], reciprocal: bool) -> Self {
        let mut groups = Vec::new();
        let mut offset = 0usize;
        let pairs: Vec<(usize, usize)> = if reciprocal {
            (0..p).flat_map(|i| (i..p).map(move |j| (i, j))).collect()
        } else {
            (0..p).flat_map(|i| (0..p).map(move |j| (i, j))).collect()
        };
        for pr in pole_residues {
            match pr.pole {
                NormPole::Real(_) => {
                    for &(i, j) in &pairs {
                        let mut grp = vec![(i, offset + j)];
                        if reciprocal && i != j {
                            grp.push((j, offset + i));
                        }
                        groups.push(grp);
                    }
                    offset += p;
                }
                NormPole::Conj { .. } => {
                    // Two blocks: Re(R) at [offset + q], Im(R) at [offset + p + q]
                    for &(i, j) in &pairs {
                        let mut grp = vec![(i, offset + j)];
                        if reciprocal && i != j {
                            grp.push((j, offset + i));
                        }
                        groups.push(grp);
                    }
                    for &(i, j) in &pairs {
                        let mut grp = vec![(i, offset + p + j)];
                        if reciprocal && i != j {
                            grp.push((j, offset + p + i));
                        }
                        groups.push(grp);
                    }
                    offset += 2 * p;
                }
            }
        }
        Self { groups }
    }

    fn apply_delta(&self, c: &mut [Vec<f64>], delta: &[f64]) {
        for (grp, &dv) in self.groups.iter().zip(delta) {
            for &(r, col) in grp {
                c[r][col] += dv;
            }
        }
    }
}

/// Active-set projected Gauss–Seidel solve for min ||theta||_M s.t. G * theta >= rhs (>= 0 constraints).
/// Solves `(G M^{-1} G^T) lam >= rhs, lam >= 0`, returning `delta = -M^{-1} G^T lam` (where we target G*delta <= -rhs).
fn solve_kkt_passivity_step(m_mat: &[Vec<f64>], grads: &[Vec<f64>], violations: &[f64]) -> Result<Vec<f64>, Error> {
    let n_free = m_mat.len();
    let n_c = grads.len();
    let mut g_rhs = vec![vec![0.0_f64; n_c]; n_free];
    for c in 0..n_c {
        for i in 0..n_free {
            g_rhs[i][c] = grads[c][i];
        }
    }
    let m_inv_gt = solve_real_mat(m_mat, &g_rhs)?;
    let mut gram = vec![vec![0.0_f64; n_c]; n_c];
    for a in 0..n_c {
        for b in 0..n_c {
            let mut acc = 0.0_f64;
            for i in 0..n_free {
                acc += grads[a][i] * m_inv_gt[i][b];
            }
            gram[a][b] = acc;
        }
    }
    let g_scale = frob_norm(&gram) / (n_c as f64).max(1.0);
    for a in 0..n_c {
        gram[a][a] += 1.0e-10 * g_scale.max(1.0e-12);
    }

    // Projected Gauss-Seidel for (Gram) lam = violations, lam >= 0
    let mut lam = vec![0.0_f64; n_c];
    for _ in 0..80 {
        for a in 0..n_c {
            let mut sum = violations[a];
            for b in 0..n_c {
                if b != a {
                    sum -= gram[a][b] * lam[b];
                }
            }
            lam[a] = (sum / gram[a][a]).max(0.0);
        }
    }

    let mut delta = vec![0.0_f64; n_free];
    for i in 0..n_free {
        let mut acc = 0.0_f64;
        for c in 0..n_c {
            acc -= m_inv_gt[i][c] * lam[c];
        }
        delta[i] = acc;
    }
    Ok(delta)
}

fn sync_residues_from_c(pole_residues: &mut [PoleResidueNorm], c: &[Vec<f64>], omega_scale: f64, p: usize) {
    let mut offset = 0usize;
    for pr in pole_residues {
        match pr.pole {
            NormPole::Real(_) => {
                for i in 0..p {
                    for j in 0..p {
                        pr.re[i][j] = c[i][offset + j] / omega_scale;
                    }
                }
                offset += p;
            }
            NormPole::Conj { .. } => {
                for i in 0..p {
                    for j in 0..p {
                        pr.re[i][j] = c[i][offset + j] / omega_scale;
                        pr.im[i][j] = c[i][offset + p + j] / omega_scale;
                    }
                }
                offset += 2 * p;
            }
        }
    }
}

fn enforce_global_passivity(
    sys: &mut StateSpaceSystem,
    pole_residues: &mut [PoleResidueNorm],
    freqs_hz: &[f64],
    omega_scale: f64,
    is_reciprocal: bool,
    enforce: bool,
    max_iters: usize,
) -> Result<PassivityEnforceOutcome, Error> {
    let p = sys.d.len();
    let (max_before, crossings_before, _) = scan_global_passivity(sys, freqs_hz, omega_scale, 1.0)?;

    if !enforce || max_before <= PASSIVITY_LIMIT_TOL {
        return Ok(PassivityEnforceOutcome {
            max_before,
            max_after: max_before,
            crossings_before: crossings_before.clone(),
            crossings_after: crossings_before,
            was_enforced: false,
            iters: 0,
        });
    }

    let mut was_enforced = clamp_d_passivity(&mut sys.d, PASSIVITY_ENFORCE_TARGET, is_reciprocal)?;
    let cmap = CParamMap::build(p, pole_residues, is_reciprocal);
    let n_free = cmap.groups.len();
    let nx = sys.a.len();

    // Build data-fit weighted Gram matrix M = J^T J + reg * I across sweep frequencies
    let mut m_mat = vec![vec![0.0_f64; n_free]; n_free];
    for &f in freqs_hz {
        let w = 2.0 * PI * f;
        let q = eval_q_matrix(sys, w)?;
        for j_port in 0..p {
            // Only assemble per (i_out, j_port) output row of S(j*w)
            let mut j_cols = vec![vec![C64::ZERO; n_free]; p];
            for (g_idx, grp) in cmap.groups.iter().enumerate() {
                for &(r_row, col_idx) in grp {
                    j_cols[r_row][g_idx] += q[col_idx][j_port];
                }
            }
            for i_port in 0..p {
                for a in 0..n_free {
                    let va = j_cols[i_port][a];
                    if va == C64::ZERO {
                        continue;
                    }
                    for b in a..n_free {
                        let vb = j_cols[i_port][b];
                        if vb == C64::ZERO {
                            continue;
                        }
                        let prod = va.re * vb.re + va.im * vb.im;
                        m_mat[a][b] += prod;
                        if b != a {
                            m_mat[b][a] += prod;
                        }
                    }
                }
            }
        }
    }
    let m_scale = (frob_norm(&m_mat) / (n_free as f64).max(1.0)).max(1.0e-18);
    let diag_scale = (1.0e-6 * m_scale).max(1.0 / (omega_scale * omega_scale));
    for i in 0..n_free {
        m_mat[i][i] += diag_scale;
    }

    let mut iters = 0usize;
    let mut persistent_ws: Vec<f64> = Vec::new();
    for iter in 0..max_iters {
        let (cur_max, _, peaks) = scan_global_passivity(sys, freqs_hz, omega_scale, 1.0)?;
        if cur_max <= 1.0 && peaks.is_empty() {
            break;
        }
        iters = iter + 1;
        for (w, _) in &peaks {
            if !persistent_ws.iter().any(|&pw| (pw - *w).abs() <= 1.0e-4 * w.max(omega_scale * 1e-3)) {
                persistent_ws.push(*w);
            }
        }

        let mut grads = Vec::new();
        let mut violations = Vec::new();
        for &w in &persistent_ws {
            let s_mat = eval_state_space_complex(sys, w)?;
            let q = eval_q_matrix(sys, w)?;
            let (sigmas, u, v) = svd_matrix_c64(&s_mat)?;
            for m_sv in 0..p {
                if sigmas[m_sv] <= PASSIVITY_ENFORCE_TARGET {
                    continue;
                }
                let excess = sigmas[m_sv] - PASSIVITY_ENFORCE_TARGET;
                // q_v = Q(jw) * v_m where v[m_sv * p + j] = V[j, m_sv]
                let mut q_v = vec![C64::ZERO; nx];
                for col in 0..nx {
                    let mut sum = C64::ZERO;
                    for j_p in 0..p {
                        let vj = v[m_sv * p + j_p];
                        sum += q[col][j_p] * vj;
                    }
                    q_v[col] = sum;
                }
                let mut g = vec![0.0_f64; n_free];
                for (g_idx, grp) in cmap.groups.iter().enumerate() {
                    let mut sens = 0.0_f64;
                    for &(r_row, col_idx) in grp {
                        let u_conj = u[m_sv * p + r_row].conj();
                        sens += (u_conj * q_v[col_idx]).re;
                    }
                    g[g_idx] = sens;
                }
                grads.push(g);
                violations.push(excess);
            }
        }
        if grads.is_empty() {
            break;
        }
        let delta = solve_kkt_passivity_step(&m_mat, &grads, &violations)?;
        let c_backup = sys.c.clone();
        let mut accepted = false;
        let mut alpha = 1.0;
        for _ in 0..5 {
            sys.c = c_backup.clone();
            let scaled: Vec<f64> = delta.iter().map(|&d| alpha * d).collect();
            cmap.apply_delta(&mut sys.c, &scaled);
            let (trial_max, _, _) = scan_global_passivity(sys, freqs_hz, omega_scale, 1.0)?;
            if trial_max < cur_max + 1.0e-12 || trial_max <= 1.0 {
                accepted = true;
                was_enforced = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            sys.c = c_backup;
            break;
        }
    }

    sync_residues_from_c(pole_residues, &sys.c, omega_scale, p);
    let (max_after, crossings_after, _) = scan_global_passivity(sys, freqs_hz, omega_scale, 1.0)?;
    Ok(PassivityEnforceOutcome { max_before, max_after, crossings_before, crossings_after, was_enforced, iters })
}

/// Solves continuous Lyapunov equation `A W + W A^T = -B B^T` via Schur triangle back-substitution.
fn solve_lyapunov_psd(a: &[Vec<f64>], b_rhs: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, Error> {
    let n = a.len();
    let ncols = b_rhs.first().map_or(0, Vec::len);
    if n == 0 {
        return Ok(Vec::new());
    }
    let a_d = Dense::from_fn(n, n, |i, j| C64::new(a[i][j], 0.0));
    let (t, z) = schur(&a_d).map_err(|e| Error::invalid(format!("Lyapunov Schur failed: {e}")))?;
    // Z^H * B
    let mut b_tilde = vec![vec![C64::ZERO; ncols]; n];
    for i in 0..n {
        for j in 0..ncols {
            let mut acc = C64::ZERO;
            for k in 0..n {
                acc += z[(k, i)].conj() * C64::new(b_rhs[k][j], 0.0);
            }
            b_tilde[i][j] = acc;
        }
    }
    // Y = b_tilde * b_tilde^H
    let mut y = vec![vec![C64::ZERO; n]; n];
    for i in 0..n {
        for j in 0..n {
            let mut acc = C64::ZERO;
            for c in 0..ncols {
                acc += b_tilde[i][c] * b_tilde[j][c].conj();
            }
            y[i][j] = acc;
        }
    }
    // Solve T X + X T^H = -Y
    let mut x = vec![vec![C64::ZERO; n]; n];
    for i in (0..n).rev() {
        for j in (0..n).rev() {
            let mut rhs = -y[i][j];
            for k in (i + 1)..n {
                rhs -= t[(i, k)] * x[k][j];
            }
            for k in (j + 1)..n {
                rhs -= x[i][k] * t[(j, k)].conj();
            }
            let denom = t[(i, i)] + t[(j, j)].conj();
            if denom.norm() <= 1.0e-15 {
                return Err(Error::invalid("nearly singular Lyapunov eigenvalue sum (marginal pole)"));
            }
            x[i][j] = rhs / denom;
        }
    }
    // W = Z X Z^H (real symmetric)
    let mut z_x = vec![vec![C64::ZERO; n]; n];
    for i in 0..n {
        for j in 0..n {
            let mut acc = C64::ZERO;
            for k in 0..n {
                acc += z[(i, k)] * x[k][j];
            }
            z_x[i][j] = acc;
        }
    }
    let mut w_raw = vec![vec![0.0_f64; n]; n];
    for i in 0..n {
        for j in 0..n {
            let mut acc = C64::ZERO;
            for k in 0..n {
                acc += z_x[i][k] * z[(j, k)].conj();
            }
            w_raw[i][j] = acc.re;
        }
    }
    Ok((0..n).map(|i| (0..n).map(|j| 0.5 * (w_raw[i][j] + w_raw[j][i])).collect()).collect())
}

/// Square-root balanced realization + truncation discarding near-uncontrollable/unobservable VF states.
fn balanced_minimal_realization(a: &[Vec<f64>], b: &[Vec<f64>], c: &[Vec<f64>], rtol: f64) -> Result<AbcMats, Error> {
    let n = a.len();
    let p = c.len();
    if n == 0 {
        return Ok((Vec::new(), Vec::new(), Vec::new()));
    }
    let wc = solve_lyapunov_psd(a, b)?;
    let wo = solve_lyapunov_psd(&transpose_real(a), &transpose_real(c))?;
    let (ec, vc) = sym_eigh_scaled(&wc)?;
    let (eo, vo) = sym_eigh_scaled(&wo)?;

    let mut lc = vec![vec![0.0_f64; n]; n];
    let mut lo = vec![vec![0.0_f64; n]; n];
    for i in 0..n {
        for k in 0..n {
            lc[i][k] = vc[k][i] * ec[k].max(0.0).sqrt();
            lo[i][k] = vo[k][i] * eo[k].max(0.0).sqrt();
        }
    }
    // H = L_o^T L_c
    let lo_t = transpose_real(&lo);
    let h = matmul_real(&lo_t, &lc);
    let mut h_flat = vec![C64::ZERO; n * n];
    for j in 0..n {
        for i in 0..n {
            h_flat[j * n + i] = C64::new(h[i][j], 0.0);
        }
    }
    let (hsv, u_h, v_h) = thin_svd_uv_c64(&h_flat, n, n)
        .map_err(|e| Error::invalid(format!("Hankel SVD failed in KYP balancing: {e}")))?;
    let hsv_max = hsv.first().copied().unwrap_or(0.0);
    if hsv_max <= 0.0 || !hsv_max.is_finite() {
        return Ok((a.to_vec(), b.to_vec(), c.to_vec()));
    }
    let r = hsv.iter().filter(|&&s| s > rtol * hsv_max).count().max(1);

    let mut tl = vec![vec![0.0_f64; n]; r];
    let mut tr = vec![vec![0.0_f64; r]; n];
    for k in 0..r {
        let inv_sqrt = 1.0 / hsv[k].sqrt();
        for i in 0..n {
            let mut sum_lo = 0.0_f64;
            let mut sum_lc = 0.0_f64;
            for m in 0..n {
                sum_lo += lo[i][m] * u_h[k * n + m].re;
                sum_lc += lc[i][m] * v_h[k * n + m].re;
            }
            tl[k][i] = inv_sqrt * sum_lo;
            tr[i][k] = inv_sqrt * sum_lc;
        }
    }
    let a_m = matmul_real(&tl, &matmul_real(a, &tr));
    let b_m = matmul_real(&tl, b);
    let mut c_m = vec![vec![0.0_f64; r]; p];
    for i in 0..p {
        for k in 0..r {
            let mut acc = 0.0_f64;
            for j in 0..n {
                acc += c[i][j] * tr[j][k];
            }
            c_m[i][k] = acc;
        }
    }
    Ok((a_m, b_m, c_m))
}

/// Solves Positive-Real CARE `A^T P + P A + (P B - C^T) R^{-1} (B^T P - C) = 0` via Laub Schur
/// reordering and transforms `(A, B, C)` by `T = P^{1/2}` so `P_new = I` satisfies KYP identically.
fn transform_to_identity_storage_care(
    a: &[Vec<f64>],
    b: &[Vec<f64>],
    c: &[Vec<f64>],
    d: &[Vec<f64>],
) -> Result<AbcMats, Error> {
    let n = a.len();
    if n == 0 {
        return Ok((Vec::new(), Vec::new(), Vec::new()));
    }
    let p_dim = d.len();
    let mut r_mat = vec![vec![0.0_f64; p_dim]; p_dim];
    for i in 0..p_dim {
        for j in 0..p_dim {
            r_mat[i][j] = d[i][j] + d[j][i];
        }
    }
    let (re_eig, _) = sym_eigh_scaled(&r_mat)?;
    let r_max = re_eig.last().copied().unwrap_or(1.0).max(1.0);
    if !re_eig.first().copied().is_some_and(|e| e.is_finite() && e > 1.0e-9 * r_max) {
        return Err(Error::invalid(format!(
            "PR-CARE requires strictly positive definite D + D^T (min_eig={:.3e})",
            re_eig.first().copied().unwrap_or(0.0)
        )));
    }
    let r_inv = real_mat_inv_spd_or_lu(&r_mat)?;
    let a_tilde_sub = matmul_real(b, &matmul_real(&r_inv, c));
    let mut a_tilde = vec![vec![0.0_f64; n]; n];
    for i in 0..n {
        for j in 0..n {
            a_tilde[i][j] = a[i][j] - a_tilde_sub[i][j];
        }
    }
    let b_rinv_bt = matmul_real(b, &matmul_real(&r_inv, &transpose_real(b)));
    let ct_rinv_c = matmul_real(&transpose_real(c), &matmul_real(&r_inv, c));

    let mut ham = Dense::zeros(2 * n, 2 * n);
    for i in 0..n {
        for j in 0..n {
            ham[(i, j)] = C64::new(a_tilde[i][j], 0.0);
            ham[(n + j, n + i)] = C64::new(-a_tilde[i][j], 0.0);
            ham[(i, n + j)] = C64::new(b_rinv_bt[i][j], 0.0);
            ham[(n + i, j)] = C64::new(-ct_rinv_c[i][j], 0.0);
        }
    }
    let (mut t, mut z) = schur(&ham).map_err(|e| Error::invalid(format!("PR-CARE Hamiltonian Schur failed: {e}")))?;
    reorder(&mut t, &mut z, 2 * n, |lam| lam.re);

    // P = X_2 X_1^{-1} <=> X_1^T P^T = X_2^T
    let x1_t = Dense::from_fn(n, n, |i, j| z[(j, i)]);
    let mut p_raw = vec![vec![0.0_f64; n]; n];
    for row in 0..n {
        let mut rhs = vec![C64::ZERO; n];
        for k in 0..n {
            rhs[k] = z[(n + row, k)];
        }
        let col =
            solve_small(&x1_t, &rhs).ok_or_else(|| Error::invalid("singular X_1 in PR-CARE stabilizing subspace"))?;
        for c_i in 0..n {
            p_raw[row][c_i] = col[c_i].re;
        }
    }
    let p_sym: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| 0.5 * (p_raw[i][j] + p_raw[j][i])).collect()).collect();
    let (pe, pv) = sym_eigh_scaled(&p_sym)?;
    let p_max = pe.iter().copied().fold(0.0_f64, f64::max);
    if !pe.iter().all(|&e| e.is_finite() && e > 1.0e-12 * p_max.max(1.0e-15)) {
        return Err(Error::invalid(format!(
            "PR-CARE solution P not strictly positive definite (min_eig={:.3e})",
            pe.first().copied().unwrap_or(0.0)
        )));
    }
    let mut t_sqrt = vec![vec![0.0_f64; n]; n];
    let mut t_inv = vec![vec![0.0_f64; n]; n];
    for i in 0..n {
        for j in 0..n {
            let mut sp = 0.0_f64;
            let mut sm = 0.0_f64;
            for k in 0..n {
                let sk = pe[k].sqrt();
                let u = pv[k][i] * pv[k][j];
                sp += u * sk;
                sm += u / sk;
            }
            t_sqrt[i][j] = sp;
            t_inv[i][j] = sm;
        }
    }
    let a_hat = matmul_real(&t_sqrt, &matmul_real(a, &t_inv));
    let b_hat = matmul_real(&t_sqrt, b);
    let c_hat = matmul_real(c, &t_inv);
    Ok((a_hat, b_hat, c_hat))
}

/// Cayley transform from passive scattering state-space `S(s)` (`z0_ohm`) to positive-real
/// impedance (`use_admittance = false`) or admittance (`use_admittance = true`) state-space
/// reduced to minimal balanced PR-CARE coordinates for `passivity::certify_kyp_and_youla_factor`.
fn cayley_passivity_kyp(
    sys: &StateSpaceSystem,
    z0_ohm: &[f64],
    test_freqs_hz: &[f64],
    omega_scale: f64,
    allow_marginal_reg: bool,
) -> Result<(KypCertificate, f64), Error> {
    let p = sys.d.len();
    let nx = sys.a.len();
    let t_scale = omega_scale.max(1.0);

    let build_cayley_balanced = |use_admittance: bool,
                                 atten: f64|
     -> Result<(StateSpaceSystem, StateSpaceSystem), Error> {
        let sign = if use_admittance { -1.0 } else { 1.0 };
        let g = 1.0 - atten;
        let sqrt_g = g.sqrt();
        let d_reg: Vec<Vec<f64>> = (0..p).map(|i| (0..p).map(|j| g * sys.d[i][j]).collect()).collect();
        let b_reg: Vec<Vec<f64>> = (0..nx).map(|i| (0..p).map(|j| sqrt_g * sys.b[i][j]).collect()).collect();
        let c_reg: Vec<Vec<f64>> = (0..p).map(|i| (0..nx).map(|j| sqrt_g * sys.c[i][j]).collect()).collect();

        let mut m_mat = vec![vec![0.0_f64; p]; p];
        for i in 0..p {
            for j in 0..p {
                m_mat[i][j] = (if i == j { 1.0 } else { 0.0 }) - sign * d_reg[i][j];
            }
        }
        let m_inv = real_mat_inv_spd_or_lu(&m_mat)?;
        let r0_sqrt: Vec<f64> =
            z0_ohm.iter().map(|&z| if use_admittance { 1.0 / z.sqrt() } else { z.sqrt() }).collect();

        let m_inv_c = matmul_real(&m_inv, &c_reg);
        let b_m_inv = matmul_real(&b_reg, &m_inv);
        let mut a_z = matmul_real(&b_m_inv, &c_reg);
        for i in 0..nx {
            for j in 0..nx {
                a_z[i][j] = sys.a[i][j] + sign * a_z[i][j];
            }
        }
        let mut b_z = vec![vec![0.0_f64; p]; nx];
        let mut c_z = vec![vec![0.0_f64; nx]; p];
        let mut d_z = vec![vec![0.0_f64; p]; p];
        for i in 0..nx {
            for j in 0..p {
                b_z[i][j] = b_m_inv[i][j] * r0_sqrt[j];
            }
        }
        for i in 0..p {
            for j in 0..nx {
                c_z[i][j] = 2.0 * r0_sqrt[i] * m_inv_c[i][j];
            }
        }
        for i in 0..p {
            for j in 0..p {
                let core = 2.0 * m_inv[i][j] - if i == j { 1.0 } else { 0.0 };
                d_z[i][j] = r0_sqrt[i] * core * r0_sqrt[j];
            }
        }
        let raw_z = StateSpaceSystem {
            port_names: sys.port_names.clone(),
            a: a_z.clone(),
            b: b_z.clone(),
            c: c_z.clone(),
            d: d_z.clone(),
        };

        // Dimensionless time + impedance normalization for well-conditioned Lyapunov/CARE
        let ref_scale = if use_admittance {
            1.0 / z0_ohm.first().copied().unwrap_or(50.0)
        } else {
            z0_ohm.first().copied().unwrap_or(50.0)
        };
        let z_scale = ref_scale.max(frob_norm(&d_z) / (p as f64).sqrt()).max(1.0e-6);
        let scale_bc = (t_scale * z_scale).sqrt();
        let a_0: Vec<Vec<f64>> = (0..nx).map(|i| (0..nx).map(|j| a_z[i][j] / t_scale).collect()).collect();
        let b_0: Vec<Vec<f64>> = (0..nx).map(|i| (0..p).map(|j| b_z[i][j] / scale_bc).collect()).collect();
        let c_0: Vec<Vec<f64>> = (0..p).map(|i| (0..nx).map(|j| c_z[i][j] / scale_bc).collect()).collect();
        let d_0: Vec<Vec<f64>> = (0..p).map(|i| (0..p).map(|j| d_z[i][j] / z_scale).collect()).collect();

        let (a_min, b_min, c_min) = balanced_minimal_realization(&a_0, &b_0, &c_0, 1.0e-8)?;
        let (a_hat, b_hat, c_hat) = transform_to_identity_storage_care(&a_min, &b_min, &c_min, &d_0)?;

        let nr = a_hat.len();
        let a_phys = (0..nr).map(|i| (0..nr).map(|j| a_hat[i][j] * t_scale).collect()).collect();
        let b_phys = (0..nr).map(|i| (0..p).map(|j| b_hat[i][j] * scale_bc).collect()).collect();
        let c_phys = (0..p).map(|i| (0..nr).map(|j| c_hat[i][j] * scale_bc).collect()).collect();
        Ok((StateSpaceSystem { port_names: sys.port_names.clone(), a: a_phys, b: b_phys, c: c_phys, d: d_z }, raw_z))
    };

    let base_z0 = z0_ohm.first().copied().unwrap_or(50.0);
    let sigma_min_diff = {
        let m: Vec<Vec<C64>> = (0..p)
            .map(|i| (0..p).map(|j| C64::new((if i == j { 1.0 } else { 0.0 }) - sys.d[i][j], 0.0)).collect())
            .collect();
        svd_matrix_c64(&m)?.0.last().copied().unwrap_or(0.0)
    };
    let sigma_min_sum = {
        let m: Vec<Vec<C64>> = (0..p)
            .map(|i| (0..p).map(|j| C64::new((if i == j { 1.0 } else { 0.0 }) + sys.d[i][j], 0.0)).collect())
            .collect();
        svd_matrix_c64(&m)?.0.last().copied().unwrap_or(0.0)
    };
    let use_y = sigma_min_sum > 2.0 * sigma_min_diff && sigma_min_diff < 1.0e-4;

    let atten_schedule: &[f64] = if allow_marginal_reg { &[0.0, 1.0e-6, 1.0e-4, 1.0e-3] } else { &[0.0] };
    for &atten in atten_schedule {
        // If S(0) or S(inf) makes one Cayley form marginal at DC/inf, check both Z and Y when atten > 0
        let adm_order: &[bool] = if atten == 0.0 { &[use_y] } else { &[use_y, !use_y] };
        for &adm in adm_order {
            if let Ok((z_bal, _)) = build_cayley_balanced(adm, atten) {
                if let Ok(cert) = certify_kyp_and_youla_factor(&z_bal, test_freqs_hz) {
                    if cert.is_passive {
                        return Ok((cert, atten * base_z0));
                    }
                }
            }
        }
    }

    let (_, raw_z) = build_cayley_balanced(use_y, 0.0).unwrap_or_else(|_| {
        (
            StateSpaceSystem {
                port_names: sys.port_names.clone(),
                a: vec![],
                b: vec![],
                c: vec![],
                d: vec![vec![0.0; p]; p],
            },
            StateSpaceSystem {
                port_names: sys.port_names.clone(),
                a: vec![],
                b: vec![],
                c: vec![],
                d: vec![vec![0.0; p]; p],
            },
        )
    });
    let cert = certify_kyp_and_youla_factor(&raw_z, test_freqs_hz)?;
    Ok((cert, 0.0))
}

/// Emits a standard SPICE3 `.subckt` netlist using strictly `R`, `C`, and `G` (VCCS) elements.
pub fn emit_spice_subcircuit(
    model_name: &str,
    port_names: &[String],
    z0_ohm: &[f64],
    sys: &StateSpaceSystem,
    omega_scale_rad_s: f64,
) -> String {
    let p = port_names.len();
    let nx = sys.a.len();
    let c_unit = 1.0 / omega_scale_rad_s.max(1.0);
    let mod_id = sanitize_identifier(model_name);
    let sanitized_ports: Vec<String> = port_names.iter().map(|s| sanitize_identifier(s)).collect();

    let mut out = String::new();
    let _ = writeln!(out, "* Nyx Rational Scattering Macromodel (e^{{+j*omega*t}}, s = j*omega)");
    let _ = writeln!(out, "* Order (state dim): {nx}, Ports: {p}, omega_scale: {omega_scale_rad_s:.12e} rad/s");
    let _ = write!(out, ".subckt {mod_id}");
    for pname in &sanitized_ports {
        let _ = write!(out, " {pname}");
    }
    let _ = writeln!(out, " ref");

    for (k, pname) in sanitized_ports.iter().enumerate() {
        let z0 = z0_ohm[k];
        let inv_sqrt_z0 = 1.0 / z0.sqrt();
        let _ = writeln!(out, "R_port_{k} {pname} ref {z0:.15e}");
        let _ = writeln!(out, "G_b_{k} {pname} ref b_{k} ref {:.15e}", -2.0 * inv_sqrt_z0);
        let _ = writeln!(out, "R_a_{k} a_{k} ref 1.0");
        let _ = writeln!(out, "G_av_{k} ref a_{k} {pname} ref {inv_sqrt_z0:.15e}");
        let _ = writeln!(out, "G_ab_{k} a_{k} ref b_{k} ref 1.0");
        let _ = writeln!(out, "R_bnorm_{k} b_{k} ref 1.0");
    }

    for i in 0..nx {
        let _ = writeln!(out, "C_x_{i} x_{i} ref {c_unit:.15e}");
        let g_diag = -c_unit * sys.a[i][i];
        if g_diag.abs() > 0.0 {
            let r_diag = 1.0 / g_diag;
            let _ = writeln!(out, "R_x_{i} x_{i} ref {r_diag:.15e}");
        }
        for j in 0..nx {
            if i == j {
                continue;
            }
            let g_ij = c_unit * sys.a[i][j];
            if g_ij.abs() > 1.0e-18 {
                let _ = writeln!(out, "G_Ax_{i}_{j} ref x_{i} x_{j} ref {g_ij:.15e}");
            }
        }
        for k in 0..p {
            let g_ik = c_unit * sys.b[i][k];
            if g_ik.abs() > 1.0e-18 {
                let _ = writeln!(out, "G_Bx_{i}_{k} ref x_{i} a_{k} ref {g_ik:.15e}");
            }
        }
    }

    for k in 0..p {
        for j in 0..nx {
            let c_kj = sys.c[k][j];
            if c_kj.abs() > 1.0e-18 {
                let _ = writeln!(out, "G_Cx_{k}_{j} ref b_{k} x_{j} ref {c_kj:.15e}");
            }
        }
        for m in 0..p {
            let d_km = sys.d[k][m];
            if d_km.abs() > 1.0e-18 {
                let _ = writeln!(out, "G_D_{k}_{m} ref b_{k} a_{m} ref {d_km:.15e}");
            }
        }
    }

    let _ = writeln!(out, ".ends {mod_id}");
    out
}

/// Emits an IEEE 1364-2005 / Verilog-AMS `.va` behavioral macromodel module.
pub fn emit_verilog_a(
    model_name: &str,
    port_names: &[String],
    z0_ohm: &[f64],
    sys: &StateSpaceSystem,
    omega_scale_rad_s: f64,
) -> String {
    let p = port_names.len();
    let nx = sys.a.len();
    let c_unit = 1.0 / omega_scale_rad_s.max(1.0);
    let mod_id = sanitize_identifier(model_name);
    let sanitized_ports: Vec<String> = port_names.iter().map(|s| sanitize_identifier(s)).collect();

    let mut out = String::new();
    let _ = writeln!(out, "// Nyx Rational Scattering Macromodel (Verilog-A)");
    let _ = writeln!(out, "`include \"disciplines.vams\"");
    let _ = write!(out, "module {mod_id}(");
    for pname in &sanitized_ports {
        let _ = write!(out, "{pname}, ");
    }
    let _ = writeln!(out, "ref);");
    for pname in &sanitized_ports {
        let _ = writeln!(out, "  inout {pname};");
    }
    let _ = writeln!(out, "  inout ref;");
    for pname in &sanitized_ports {
        let _ = writeln!(out, "  electrical {pname};");
    }
    let _ = writeln!(out, "  electrical ref;");
    if nx > 0 {
        let _ = write!(out, "  electrical ");
        for i in 0..nx {
            let sep = if i + 1 == nx { ";" } else { ", " };
            let _ = write!(out, "x_{i}{sep}");
        }
        let _ = writeln!(out);
    }
    for k in 0..p {
        let _ = writeln!(out, "  electrical a_{k}, b_{k};");
        let _ = writeln!(out, "  parameter real z0_{k} = {:.15e} from (0:inf);", z0_ohm[k]);
    }
    let _ = writeln!(out, "  parameter real c_unit = {c_unit:.15e} from (0:inf);");
    let _ = writeln!(out, "  analog begin");

    for (k, pname) in sanitized_ports.iter().enumerate() {
        let inv_sqrt = 1.0 / z0_ohm[k].sqrt();
        let _ = writeln!(
            out,
            "    I({pname}, ref) <+ (V({pname}, ref) / z0_{k}) - ({:.15e}) * V(b_{k}, ref);",
            2.0 * inv_sqrt
        );
        let _ =
            writeln!(out, "    I(a_{k}, ref) <+ V(a_{k}, ref) - ({inv_sqrt:.15e}) * V({pname}, ref) + V(b_{k}, ref);");
        let _ = write!(out, "    I(b_{k}, ref) <+ V(b_{k}, ref)");
        for m in 0..p {
            let d = sys.d[k][m];
            if d.abs() > 1.0e-18 {
                let _ = write!(out, " - ({d:.15e}) * V(a_{m}, ref)");
            }
        }
        for j in 0..nx {
            let c_kj = sys.c[k][j];
            if c_kj.abs() > 1.0e-18 {
                let _ = write!(out, " - ({c_kj:.15e}) * V(x_{j}, ref)");
            }
        }
        let _ = writeln!(out, ";");
    }

    for i in 0..nx {
        let _ = write!(out, "    I(x_{i}, ref) <+ c_unit * ddt(V(x_{i}, ref))");
        for j in 0..nx {
            let g = c_unit * sys.a[i][j];
            if g.abs() > 1.0e-18 {
                let _ = write!(out, " - ({g:.15e}) * V(x_{j}, ref)");
            }
        }
        for k in 0..p {
            let g = c_unit * sys.b[i][k];
            if g.abs() > 1.0e-18 {
                let _ = write!(out, " - ({g:.15e}) * V(a_{k}, ref)");
            }
        }
        let _ = writeln!(out, ";");
    }

    let _ = writeln!(out, "  end");
    let _ = writeln!(out, "endmodule");
    out
}

/// Independent SPICE3 `.subckt` parser and MNA AC evaluator used to verify round-trip fidelity
/// directly from emitted SPICE text (`R`, `C`, `G` elements stamped against port Norton sources).
pub fn verify_spice_subcircuit_s_matrix(
    spice_subckt: &str,
    freqs_hz: &[f64],
    z0_ohm: &[f64],
) -> Result<Vec<Dense<C64>>, Error> {
    #[derive(Clone, Copy)]
    enum SpiceElem {
        Res(usize, usize, f64),
        Cap(usize, usize, f64),
        Vccs(usize, usize, usize, usize, f64),
    }

    let mut nodes: HashMap<String, Option<usize>> = HashMap::new();
    let mut n_nodes = 0usize;
    let mut subckt_ports: Vec<String> = Vec::new();
    let mut elems = Vec::new();

    for raw_line in spice_subckt.lines() {
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('*') {
            continue;
        }
        let lower = line.to_ascii_lowercase();
        if lower.starts_with(".subckt") {
            let tok: Vec<&str> = line.split_whitespace().collect();
            if tok.len() < 4 {
                return Err(Error::invalid("malformed .subckt header in SPICE verifier"));
            }
            let ref_name = tok[tok.len() - 1].to_string();
            subckt_ports = tok[2..tok.len() - 1].iter().map(|s| s.to_string()).collect();
            nodes.insert(ref_name, None);
            nodes.insert("0".to_string(), None);
            for pn in &subckt_ports {
                if !nodes.contains_key(pn) {
                    nodes.insert(pn.clone(), Some(n_nodes));
                    n_nodes += 1;
                }
            }
            continue;
        }
        if lower.starts_with(".ends") {
            break;
        }
        let tok: Vec<&str> = line.split_whitespace().collect();
        let mut get_node = |name: &str| -> Option<usize> {
            if let Some(&v) = nodes.get(name) {
                v
            } else {
                let id = n_nodes;
                nodes.insert(name.to_string(), Some(id));
                n_nodes += 1;
                Some(id)
            }
        };
        let head = tok[0].chars().next().unwrap_or(' ').to_ascii_uppercase();
        match head {
            'R' if tok.len() >= 4 => {
                let n1 = get_node(tok[1]);
                let n2 = get_node(tok[2]);
                let val: f64 = tok[3].parse().map_err(|e| Error::invalid(format!("bad R value: {e}")))?;
                if let (Some(a), Some(b)) = (n1, n2) {
                    elems.push(SpiceElem::Res(a, b, val));
                } else if let Some(a) = n1.or(n2) {
                    elems.push(SpiceElem::Res(a, usize::MAX, val));
                }
            }
            'C' if tok.len() >= 4 => {
                let n1 = get_node(tok[1]);
                let n2 = get_node(tok[2]);
                let val: f64 = tok[3].parse().map_err(|e| Error::invalid(format!("bad C value: {e}")))?;
                let a = n1.unwrap_or(usize::MAX);
                let b = n2.unwrap_or(usize::MAX);
                elems.push(SpiceElem::Cap(a, b, val));
            }
            'G' if tok.len() >= 6 => {
                let np = get_node(tok[1]).unwrap_or(usize::MAX);
                let nn = get_node(tok[2]).unwrap_or(usize::MAX);
                let ncp = get_node(tok[3]).unwrap_or(usize::MAX);
                let ncn = get_node(tok[4]).unwrap_or(usize::MAX);
                let val: f64 = tok[5].parse().map_err(|e| Error::invalid(format!("bad G value: {e}")))?;
                elems.push(SpiceElem::Vccs(np, nn, ncp, ncn, val));
            }
            _ => return Err(Error::invalid(format!("unsupported SPICE element line: {line}"))),
        }
    }

    let p = subckt_ports.len();
    if p == 0 || z0_ohm.len() != p {
        return Err(Error::invalid("SPICE .subckt port count mismatch against z0_ohm"));
    }
    let port_ids: Vec<usize> = subckt_ports.iter().filter_map(|pn| nodes.get(pn).and_then(|&v| v)).collect();

    let mut out = Vec::with_capacity(freqs_hz.len());
    for &f in freqs_hz {
        let omega = 2.0 * PI * f;
        let mut m = Dense::<C64>::zeros(n_nodes, n_nodes);
        // External port reference terminations z0_k -> g_ext = 1 / z0_k
        for (k, &pid) in port_ids.iter().enumerate() {
            m[(pid, pid)].re += 1.0 / z0_ohm[k];
        }
        for &el in &elems {
            match el {
                SpiceElem::Res(a, b, r) => {
                    let g = 1.0 / r;
                    if a != usize::MAX {
                        m[(a, a)].re += g;
                    }
                    if b != usize::MAX {
                        m[(b, b)].re += g;
                    }
                    if a != usize::MAX && b != usize::MAX {
                        m[(a, b)].re -= g;
                        m[(b, a)].re -= g;
                    }
                }
                SpiceElem::Cap(a, b, c_val) => {
                    let y = omega * c_val;
                    if a != usize::MAX {
                        m[(a, a)].im += y;
                    }
                    if b != usize::MAX {
                        m[(b, b)].im += y;
                    }
                    if a != usize::MAX && b != usize::MAX {
                        m[(a, b)].im -= y;
                        m[(b, a)].im -= y;
                    }
                }
                SpiceElem::Vccs(np, nn, ncp, ncn, gm) => {
                    if np != usize::MAX && ncp != usize::MAX {
                        m[(np, ncp)].re += gm;
                    }
                    if np != usize::MAX && ncn != usize::MAX {
                        m[(np, ncn)].re -= gm;
                    }
                    if nn != usize::MAX && ncp != usize::MAX {
                        m[(nn, ncp)].re -= gm;
                    }
                    if nn != usize::MAX && ncn != usize::MAX {
                        m[(nn, ncn)].re += gm;
                    }
                }
            }
        }
        let mut s_f = Dense::zeros(p, p);
        for j in 0..p {
            let mut rhs = vec![C64::ZERO; n_nodes];
            rhs[port_ids[j]] = C64::new(2.0 / z0_ohm[j].sqrt(), 0.0);
            let v =
                solve_small(&m, &rhs).ok_or_else(|| Error::invalid("singular SPICE MNA matrix during verification"))?;
            for i in 0..p {
                let b_i = v[port_ids[i]] / z0_ohm[i].sqrt() - if i == j { C64::ONE } else { C64::ZERO };
                s_f[(i, j)] = b_i;
            }
        }
        out.push(s_f);
    }
    Ok(out)
}

/// Evaluates the fitted macromodel scattering matrix `S(j*2*pi*f)` across `freqs_hz`.
pub fn eval_macromodel_s(report: &MacromodelReport, freqs_hz: &[f64]) -> Result<Vec<Dense<C64>>, Error> {
    let p = report.port_names.len();
    let mut out = Vec::with_capacity(freqs_hz.len());
    for &f in freqs_hz {
        let mat = eval_state_space_complex(&report.state_space, 2.0 * PI * f)?;
        out.push(Dense::from_fn(p, p, |i, j| mat[i][j]));
    }
    Ok(out)
}

/// Fits a multi-port causal rational scattering macromodel via Relaxed Vector Fitting, certifies
/// and enforces global passivity across `[0, +inf)` using Hamiltonian eigenvalue crossings and
/// KYP/Youla factorization, and emits SPICE3 `.subckt` + Verilog-A `.va` netlists.
pub fn fit_s_macromodel(
    port_names: &[String],
    freqs_hz: &[f64],
    s_mats: &[Dense<C64>],
    options: &MacromodelOptions,
) -> Result<MacromodelReport, Error> {
    let default_z0 = vec![50.0; port_names.len()];
    let z0 = options.z0_ohm.as_deref().unwrap_or(&default_z0);
    let (p, omega_scale, order_idx, looks_reciprocal) = validate_inputs(port_names, freqs_hz, s_mats, z0)?;

    let is_reciprocal = options.enforce_reciprocal.unwrap_or(looks_reciprocal);
    let max_supported_order = (freqs_hz.len().saturating_sub(1)).clamp(1, MAX_VF_ORDER);
    let order = options.order.clamp(1, max_supported_order);

    let sorted_freqs: Vec<f64> = order_idx.iter().map(|&i| freqs_hz[i]).collect();
    let w_norm: Vec<f64> = sorted_freqs.iter().map(|&f| 2.0 * PI * f / omega_scale).collect();
    let pairs: Vec<(usize, usize)> = if is_reciprocal {
        (0..p).flat_map(|i| (i..p).map(move |j| (i, j))).collect()
    } else {
        (0..p).flat_map(|i| (0..p).map(move |j| (i, j))).collect()
    };
    let channels: Vec<Vec<C64>> = pairs
        .iter()
        .map(|&(pi, pj)| {
            order_idx
                .iter()
                .map(|&k| {
                    if is_reciprocal && pi != pj {
                        (s_mats[k][(pi, pj)] + s_mats[k][(pj, pi)]) * 0.5
                    } else {
                        s_mats[k][(pi, pj)]
                    }
                })
                .collect()
        })
        .collect();

    let init1 = initial_norm_poles(&w_norm, order, 0.02);
    let mut best_fit = run_vf_with_init(&w_norm, &channels, &pairs, p, init1, options.max_vf_iters, is_reciprocal)?;
    if best_fit.vf_rms_err > 1.0e-3 {
        let init2 = initial_norm_poles(&w_norm, order, 0.12);
        if let Ok(alt) = run_vf_with_init(&w_norm, &channels, &pairs, p, init2, options.max_vf_iters + 6, is_reciprocal)
        {
            if alt.vf_rms_err < best_fit.vf_rms_err {
                best_fit = alt;
            }
        }
    }

    let mut sys = assemble_state_space_from_norm(p, &best_fit.pole_residues, &best_fit.d_mat, omega_scale);
    let mut pole_residues_mut = best_fit.pole_residues;
    let PassivityEnforceOutcome {
        max_before,
        max_after,
        crossings_before: cross_before,
        crossings_after: cross_after,
        was_enforced,
        iters: passivity_iters,
    } = enforce_global_passivity(
        &mut sys,
        &mut pole_residues_mut,
        &sorted_freqs,
        omega_scale,
        is_reciprocal,
        options.enforce_passivity,
        options.max_passivity_iters,
    )?;

    // KYP + Youla spectral certification on Cayley impedance/admittance
    let kyp_test_freqs: Vec<f64> = if sorted_freqs.len() <= 8 {
        sorted_freqs.clone()
    } else {
        (0..8).map(|i| sorted_freqs[i * (sorted_freqs.len() - 1) / 7]).collect()
    };
    let allow_reg = max_after <= PASSIVITY_LIMIT_TOL;
    let (kyp_cert, kyp_reg_ohm) = cayley_passivity_kyp(&sys, z0, &kyp_test_freqs, omega_scale, allow_reg)?;

    // Final error metrics on sorted grid
    let mut final_err_sq = 0.0_f64;
    let mut max_rel_err = 0.0_f64;
    for (k, &f) in sorted_freqs.iter().enumerate() {
        let s_fit = eval_state_space_complex(&sys, 2.0 * PI * f)?;
        let s_ref = &s_mats[order_idx[k]];
        let mut f_err_sq = 0.0_f64;
        let mut f_ref_sq = 0.0_f64;
        for i in 0..p {
            for j in 0..p {
                let d = s_fit[i][j] - s_ref[(i, j)];
                f_err_sq += d.norm_sqr();
                f_ref_sq += s_ref[(i, j)].norm_sqr();
            }
        }
        final_err_sq += f_err_sq;
        let rel = f_err_sq.sqrt() / f_ref_sq.sqrt().max(1.0);
        if rel > max_rel_err {
            max_rel_err = rel;
        }
    }
    let final_rms_err = (final_err_sq / (sorted_freqs.len() * p * p) as f64).sqrt();

    let poles_and_residues: Vec<PoleResidue> = pole_residues_mut
        .iter()
        .map(|pr| match pr.pole {
            NormPole::Real(a) => PoleResidue {
                pole_re_rad_s: a * omega_scale,
                pole_im_rad_s: 0.0,
                is_conjugate_pair: false,
                residue_re: pr.re.iter().map(|row| row.iter().map(|&v| v * omega_scale).collect()).collect(),
                residue_im: vec![vec![0.0; p]; p],
            },
            NormPole::Conj { re, im } => PoleResidue {
                pole_re_rad_s: re * omega_scale,
                pole_im_rad_s: im * omega_scale,
                is_conjugate_pair: true,
                residue_re: pr.re.iter().map(|row| row.iter().map(|&v| v * omega_scale).collect()).collect(),
                residue_im: pr.im.iter().map(|row| row.iter().map(|&v| v * omega_scale).collect()).collect(),
            },
        })
        .collect();

    let spice_subckt = emit_spice_subcircuit(&options.model_name, port_names, z0, &sys, omega_scale);
    let verilog_a = emit_verilog_a(&options.model_name, port_names, z0, &sys, omega_scale);
    let d_matrix = sys.d.clone();
    let passivity = PassivityReport {
        max_sigma_before: max_before,
        max_sigma_after: max_after,
        crossover_freqs_hz_before: cross_before,
        crossover_freqs_hz_after: cross_after,
        was_enforced,
        enforcement_iters: passivity_iters,
        is_globally_passive: max_after <= PASSIVITY_LIMIT_TOL,
        kyp_certificate: kyp_cert,
        kyp_feedthrough_reg_ohm: kyp_reg_ohm,
    };

    Ok(MacromodelReport {
        model_name: options.model_name.clone(),
        port_names: port_names.to_vec(),
        z0_ohm: z0.to_vec(),
        order,
        is_reciprocal,
        vf_iters: best_fit.iters,
        vf_rms_err: best_fit.vf_rms_err,
        final_rms_err,
        max_rel_err,
        d_matrix,
        omega_scale_rad_s: omega_scale,
        state_space: sys,
        poles_and_residues,
        passivity,
        spice_subckt,
        verilog_a,
    })
}
