// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Filter Diagonalization Method (Mandelshtam & Taylor, J. Chem. Phys. 107, 6756, 1997)
//! for extracting closely spaced, high-Q damped resonances `(f_0, Q)` from short time-domain
//! ringdown traces below the Rayleigh Fourier limit `1 / T`.

use crate::fdtd::sources_monitors::{householder_lstsq, PronyResonance};
use femcore::linalg::dense::Dense;
use femcore::linalg::faer_glue::{generalized_eig_c64, thin_svd_uv_c64};
use femcore::linalg::scalar::C64;
use std::f64::consts::PI;

/// Extracts damped complex exponential modes `y(t_k) = sum_m A_m exp(-alpha_m t_k) cos(2 pi f_m t_k + phi_m)`
/// within `freq_range_hz = [f_min, f_max]` using the band-limited Filter Diagonalization Method (FDM).
///
/// Regularizes the Fourier-Krylov overlap pencil `(U^(1), U^(0))` by complex SVD truncation via
/// `femcore::linalg::faer_glue::{thin_svd_uv_c64, generalized_eig_c64}` for bitwise determinism
/// across thread counts, then performs a Vandermonde Householder least-squares fit to reject spurious poles.
pub fn find_resonances_fdm(signal: &[f64], dt: f64, freq_range_hz: [f64; 2], max_modes: usize) -> Vec<PronyResonance> {
    let f_min = freq_range_hz[0];
    let f_max = freq_range_hz[1];
    if signal.len() < 16
        || max_modes == 0
        || !dt.is_finite()
        || dt <= 0.0
        || !f_min.is_finite()
        || !f_max.is_finite()
        || f_min <= 0.0
        || f_max <= f_min
        || f_min >= 0.5 / dt
    {
        return Vec::new();
    }
    let f_max_eff = f_max.min(0.495 / dt);
    if f_max_eff <= f_min {
        return Vec::new();
    }

    // Decimate only when strongly oversampled (`fs > 12 f_max` and long trace) so `U^(0)` remains
    // well-conditioned while keeping Nyquist well above `3 * f_max_eff`.
    let stride = if 1.0 / dt > 12.0 * f_max_eff && signal.len() > 2048 {
        let max_s = (signal.len() / 64).max(1);
        ((1.0 / (dt * 6.0 * f_max_eff)).floor() as usize).clamp(1, max_s)
    } else {
        1
    };
    let mut y: Vec<f64> = signal.iter().step_by(stride).copied().collect();
    let dt_eff = dt * (stride as f64);
    if y.len() < 16 || y.iter().any(|v| !v.is_finite()) {
        return Vec::new();
    }

    // Remove DC mean when probing strictly positive frequencies so static bias cannot enter the band.
    let mean = y.iter().sum::<f64>() / (y.len() as f64);
    for v in &mut y {
        *v -= mean;
    }
    let y_peak = y.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    if !(y_peak > 1e-30 && y_peak.is_finite()) {
        return Vec::new();
    }
    let c_norm: Vec<f64> = y.iter().map(|&v| v / y_peak).collect();

    let n = c_norm.len();
    let m = (n - 2) / 2;
    if m < 4 {
        return Vec::new();
    }

    // Uniform Fourier-Krylov grid across [f_min, f_max_eff]. When K >= 2*max_modes + 8 exceeds the
    // Fourier bin count in a narrow window, SVD truncation cleanly isolates the rank-deficient span.
    let n_bins = ((m as f64) * 2.0 * PI * (f_max_eff - f_min) * dt_eff / PI).ceil() as usize;
    let k_max_allow = m.clamp(2, 48);
    let k_basis = (n_bins + 8).clamp((2 * max_modes + 4).max(12), k_max_allow).min(m);

    let phis: Vec<f64> = (0..k_basis)
        .map(|j| {
            let t = if k_basis > 1 { (j as f64) / ((k_basis - 1) as f64) } else { 0.5 };
            2.0 * PI * (f_min + t * (f_max_eff - f_min)) * dt_eff
        })
        .collect();
    let z: Vec<C64> = phis.iter().map(|&phi| C64::new(phi.cos(), phi.sin())).collect();
    let z_pow_m1: Vec<C64> = phis
        .iter()
        .map(|&phi| {
            let ang = ((m + 1) as f64) * phi;
            C64::new(ang.cos(), ang.sin())
        })
        .collect();

    // Precompute O(K * N) 1D sums and diagonals for U^(0) (p = 0) and U^(1) (p = 1).
    let mut a = [vec![C64::ZERO; k_basis], vec![C64::ZERO; k_basis]];
    let mut b = [vec![C64::ZERO; k_basis], vec![C64::ZERO; k_basis]];
    let mut diag = [vec![C64::ZERO; k_basis], vec![C64::ZERO; k_basis]];

    for j in 0..k_basis {
        let zj = z[j];
        let mut z_s = C64::new(1.0, 0.0);
        for s in 0..=m {
            let w0 = C64::new(c_norm[s], 0.0) * z_s;
            let w1 = C64::new(c_norm[s + 1], 0.0) * z_s;
            a[0][j] += w0;
            a[1][j] += w1;
            let mult = (s + 1) as f64;
            diag[0][j] += w0 * mult;
            diag[1][j] += w1 * mult;
            z_s *= zj;
        }
        let mut z_sm = zj;
        for s in (m + 1)..=(2 * m) {
            let w0 = C64::new(c_norm[s], 0.0) * z_sm;
            let w1 = C64::new(c_norm[s + 1], 0.0) * z_sm;
            b[0][j] += w0;
            b[1][j] += w1;
            // z_j^s = z_j^{m+1} * z_j^{s - (m+1)}
            let zs = z_pow_m1[j] * z_sm * zj.conj();
            let mult = (2 * m + 1 - s) as f64;
            diag[0][j] += zs * (c_norm[s] * mult);
            diag[1][j] += zs * (c_norm[s + 1] * mult);
            z_sm *= zj;
        }
    }

    let mut u0_col = vec![C64::ZERO; k_basis * k_basis];
    let mut u1_col = vec![C64::ZERO; k_basis * k_basis];
    for j in 0..k_basis {
        u0_col[j * k_basis + j] = diag[0][j];
        u1_col[j * k_basis + j] = diag[1][j];
        for k in (j + 1)..k_basis {
            let dz = z[j] - z[k];
            let (v0, v1) = if dz.norm() > 1e-10 {
                let num0 = z[j] * a[0][j] - z[k] * a[0][k] + z_pow_m1[j] * b[0][k] - z_pow_m1[k] * b[0][j];
                let num1 = z[j] * a[1][j] - z[k] * a[1][k] + z_pow_m1[j] * b[1][k] - z_pow_m1[k] * b[1][j];
                (num0 / dz, num1 / dz)
            } else {
                // Direct O(m) fallback only if two grid points nearly coincide.
                let (mut s0, mut s1) = (C64::ZERO, C64::ZERO);
                for s in 0..=2 * m {
                    let lo = s.saturating_sub(m);
                    let hi = s.min(m);
                    let mut wjk = C64::ZERO;
                    for n_idx in lo..=hi {
                        let ph = (n_idx as f64) * phis[j] + ((s - n_idx) as f64) * phis[k];
                        wjk += C64::new(ph.cos(), ph.sin());
                    }
                    s0 += wjk * c_norm[s];
                    s1 += wjk * c_norm[s + 1];
                }
                (s0, s1)
            };
            u0_col[k * k_basis + j] = v0;
            u0_col[j * k_basis + k] = v0;
            u1_col[k * k_basis + j] = v1;
            u1_col[j * k_basis + k] = v1;
        }
    }

    let Ok((sigma, w_col, v_col)) = thin_svd_uv_c64(&u0_col, k_basis, k_basis) else {
        return Vec::new();
    };
    let s0 = sigma.first().copied().unwrap_or(0.0);
    if !(s0 > 1e-30 && s0.is_finite()) {
        return Vec::new();
    }
    let rank = sigma.iter().filter(|&&s| s > 1e-8 * s0).count().max(1);

    let project = |mat_col: &[C64]| -> Dense<C64> {
        // Compute tmp = A * V_r (k_basis x rank)
        let mut tmp = vec![C64::ZERO; k_basis * rank];
        for j in 0..rank {
            for p in 0..k_basis {
                let mut sum = C64::ZERO;
                for q in 0..k_basis {
                    sum += mat_col[q * k_basis + p] * v_col[j * k_basis + q];
                }
                tmp[j * k_basis + p] = sum;
            }
        }
        // Compute W_r^H * tmp (rank x rank)
        Dense::from_fn(rank, rank, |i, j| {
            let mut sum = C64::ZERO;
            for p in 0..k_basis {
                sum += w_col[i * k_basis + p].conj() * tmp[j * k_basis + p];
            }
            sum
        })
    };

    let u0_r = project(&u0_col);
    let u1_r = project(&u1_col);
    let Ok((eigs, _)) = generalized_eig_c64(&u1_r, &u0_r) else {
        return Vec::new();
    };

    // Extract candidate poles in [f_min, f_max_eff]. With z_j = exp(+i omega_j dt), u_k = exp((-alpha - i omega) dt)
    // is the pole selected by the positive-frequency bandpass, so omega = -Im(ln u_k)/dt and alpha = -Re(ln u_k)/dt.
    #[derive(Clone, Copy)]
    struct CandPole {
        freq_hz: f64,
        omega: f64,
        decay: f64,
        z_upper: C64,
    }
    let mut cands: Vec<CandPole> = Vec::new();
    for uk in eigs {
        if !uk.is_finite() || uk.norm() <= 1e-12 {
            continue;
        }
        let ln_u = uk.ln();
        if !ln_u.is_finite() {
            continue;
        }
        let omega = -ln_u.im / dt_eff;
        let freq_hz = omega / (2.0 * PI);
        let raw_decay = -ln_u.re / dt_eff;
        if !(omega > 0.0 && freq_hz >= f_min && freq_hz <= f_max_eff) {
            continue;
        }
        // Allow small negative numerical overshoot due to truncation noise, rejecting strongly growing unphysical poles.
        if raw_decay < -1e-3 * omega {
            continue;
        }
        let decay = raw_decay.max(0.0);
        let dup = cands.iter().any(|c| {
            let df = (c.freq_hz - freq_hz).abs() / freq_hz.max(1e-30);
            let dd = (c.decay - decay).abs();
            let d_scale = c.decay.max(decay).max(1e-3 * omega);
            df < 1e-4 && dd < 1e-2 * d_scale
        });
        if !dup {
            let mag = (-decay * dt_eff).exp();
            let z_upper = C64::new(mag * (omega * dt_eff).cos(), mag * (omega * dt_eff).sin());
            cands.push(CandPole { freq_hz, omega, decay, z_upper });
        }
    }
    if cands.is_empty() {
        return Vec::new();
    }

    // Real Vandermonde linear least-squares fit:
    //   c_norm[k] ~ sum_p (a_p Re(z_p^k) - b_p Im(z_p^k))
    let np = cands.len();
    let ncols = 2 * np;
    let mut a_ls = vec![0.0; n * ncols];
    for (p, cp) in cands.iter().enumerate() {
        let mut zk = C64::new(1.0, 0.0);
        for k in 0..n {
            a_ls[k * ncols + 2 * p] = zk.re;
            a_ls[k * ncols + 2 * p + 1] = -zk.im;
            zk *= cp.z_upper;
        }
    }
    let coeffs = householder_lstsq(&a_ls, &c_norm, n, ncols);
    let mut err2 = 0.0;
    let mut norm2 = 0.0;
    for k in 0..n {
        let mut fit_k = 0.0;
        for c_idx in 0..ncols {
            fit_k += a_ls[k * ncols + c_idx] * coeffs[c_idx];
        }
        let d = c_norm[k] - fit_k;
        err2 += d * d;
        norm2 += c_norm[k] * c_norm[k];
    }
    let rel_error = (err2 / norm2.max(1e-30)).sqrt();

    let mut modes = Vec::with_capacity(np);
    let mut max_amp = 0.0_f64;
    for (p, cp) in cands.iter().enumerate() {
        let a_p = coeffs[2 * p];
        let b_p = coeffs[2 * p + 1];
        let amp = a_p.hypot(b_p) * y_peak;
        if !amp.is_finite() {
            continue;
        }
        max_amp = max_amp.max(amp);
        let q_factor = if cp.decay > 1e-12 * cp.omega { cp.omega / (2.0 * cp.decay) } else { 1.0e12 };
        let phase_rad = b_p.atan2(a_p);
        modes.push(PronyResonance {
            freq_hz: cp.freq_hz,
            q_factor,
            decay_rate_rad_s: cp.decay,
            amplitude: amp,
            phase_rad,
            rel_error,
        });
    }

    modes.retain(|m| m.amplitude >= 1e-3 * max_amp);
    modes.sort_by(|a, b| b.amplitude.total_cmp(&a.amplitude));
    modes.truncate(max_modes);
    modes.sort_by(|a, b| a.freq_hz.total_cmp(&b.freq_hz));
    modes
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fdm_resolves_sub_rayleigh_doublet_with_q_within_2pct_and_is_deterministic() {
        // Closely spaced high-Q doublet: df = 20 MHz, T = 25 ns => Rayleigh FFT limit 1/T = 40 MHz = 2 * df!
        // Resolving df = 20 MHz by FFT (with Hann window ~2 bins) requires T >= 100 ns (>= 4x longer).
        let f1 = 10.00e9_f64;
        let q1 = 5000.0_f64;
        let a1 = 1.0_f64;
        let phi1 = 0.25_f64;

        let f2 = 10.02e9_f64;
        let q2 = 3000.0_f64;
        let a2 = 0.8_f64;
        let phi2 = -0.60_f64;

        let dt = 1.0 / 80.0e9;
        let n = 2000usize; // T = 25 ns
        let alpha1 = PI * f1 / q1;
        let alpha2 = PI * f2 / q2;

        let signal: Vec<f64> = (0..n)
            .map(|k| {
                let t = (k as f64) * dt;
                a1 * (-alpha1 * t).exp() * (2.0 * PI * f1 * t + phi1).cos()
                    + a2 * (-alpha2 * t).exp() * (2.0 * PI * f2 * t + phi2).cos()
            })
            .collect();

        let frange = [9.95e9, 10.07e9];
        let res_a = find_resonances_fdm(&signal, dt, frange, 4);
        let res_b = find_resonances_fdm(&signal, dt, frange, 4);
        assert_eq!(res_a.len(), 2, "expected 2 doublet modes, got {}: {:?}", res_a.len(), res_a);
        assert_eq!(res_a[0].freq_hz.to_bits(), res_b[0].freq_hz.to_bits());
        assert_eq!(res_a[0].q_factor.to_bits(), res_b[0].q_factor.to_bits());
        assert_eq!(res_a[1].freq_hz.to_bits(), res_b[1].freq_hz.to_bits());
        assert_eq!(res_a[1].q_factor.to_bits(), res_b[1].q_factor.to_bits());

        for (got, (f_true, q_true)) in res_a.iter().zip([(f1, q1), (f2, q2)]) {
            let df = (got.freq_hz - f_true).abs() / f_true;
            let dq = (got.q_factor - q_true).abs() / q_true;
            assert!(df < 5.0e-3, "FDM frequency error {df:.3e} >= 0.5% (got {:.6e}, true {f_true:.6e})", got.freq_hz);
            assert!(dq < 0.02, "FDM Q error {dq:.3e} >= 2% (got {:.2}, true {q_true:.2})", got.q_factor);
        }
    }
}
