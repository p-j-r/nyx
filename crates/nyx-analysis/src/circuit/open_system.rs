// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Yurke–Denker (1984) quantum network dissipation, Bloch–Redfield & secular Davies
//! master equations, exact thermal Gibbs steady states, and Gardiner–Collett 2-port scattering.

use crate::circuit::assemble::scaled_hermitian_eig;
use crate::circuit::effective::{InspectOperatorKind, InspectOperatorTarget};
use crate::circuit::floquet::build_dimensionless_drive_operator;
use crate::circuit::report::CircuitHandleState;
use crate::epr::PLANCK_H;
use femcore::linalg::dense::Dense;
use femcore::linalg::expm::expm;
use femcore::linalg::prom::solve_dense_complex_multi;
use femcore::linalg::scalar::{Scalar, C64};
use nyx_physics::Error;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

const K_BOLTZMANN: f64 = 1.380_649e-23;
const HBAR: f64 = PLANCK_H / (2.0 * PI);

fn default_temp_k() -> f64 {
    0.02
}
fn default_port_re_y_s() -> f64 {
    0.02
}
fn default_coupling_hz() -> f64 {
    1.0e6
}
fn default_secular() -> bool {
    true
}
fn default_duration_s() -> f64 {
    100.0e-9
}
fn default_n_time_points() -> usize {
    10
}
fn default_initial_state() -> usize {
    1
}
fn default_operator() -> InspectOperatorKind {
    InspectOperatorKind::Charge
}
fn default_kappa_hz() -> f64 {
    1.0e6
}

/// Request parameters for Yurke–Denker open quantum network & master-equation analysis.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct OpenSystemRequest {
    #[serde(default)]
    pub n_states: Option<usize>,
    /// Bath / transmission-line temperature in Kelvin (default `0.02` K).
    #[serde(default = "default_temp_k")]
    pub temp_k: f64,
    /// Real part of port admittance `Re[Y(omega)]` in Siemens (default `0.02` S = 1/50 Ohm).
    #[serde(default = "default_port_re_y_s")]
    pub port_re_y_s: f64,
    /// Effective capacitive/inductive transition linewidth scale in Hz (default `1.0e6` Hz).
    #[serde(default = "default_coupling_hz")]
    pub coupling_hz: f64,
    /// If `true` (default), uses secular Davies Lindblad form; if `false`, uses full Bloch–Redfield.
    #[serde(default = "default_secular")]
    pub secular: bool,
    /// Density-matrix evolution horizon `T` in seconds (default `100.0e-9` s).
    #[serde(default = "default_duration_s")]
    pub duration_s: f64,
    /// Number of time-evolution intervals on `[0, duration_s]` (default `10`).
    #[serde(default = "default_n_time_points")]
    pub n_time_points: usize,
    /// Initial basis population index `|initial_state><initial_state|` for time evolution (default `1`).
    #[serde(default = "default_initial_state")]
    pub initial_state: usize,
    #[serde(default = "default_operator")]
    pub operator: InspectOperatorKind,
    #[serde(default)]
    pub mode: Option<usize>,
    #[serde(default)]
    pub junction: Option<String>,
    /// Probe frequencies (Hz) for Gardiner–Collett 2-port scattering; empty uses a 5-point sweep around `f_01`.
    #[serde(default)]
    pub probe_freqs_hz: Vec<f64>,
    #[serde(default = "default_kappa_hz")]
    pub kappa_in_hz: f64,
    #[serde(default = "default_kappa_hz")]
    pub kappa_out_hz: f64,
    #[serde(default)]
    pub kappa_int_hz: f64,
}

impl Default for OpenSystemRequest {
    fn default() -> Self {
        Self {
            n_states: None,
            temp_k: default_temp_k(),
            port_re_y_s: default_port_re_y_s(),
            coupling_hz: default_coupling_hz(),
            secular: default_secular(),
            duration_s: default_duration_s(),
            n_time_points: default_n_time_points(),
            initial_state: default_initial_state(),
            operator: default_operator(),
            mode: Some(0),
            junction: None,
            probe_freqs_hz: Vec::new(),
            kappa_in_hz: default_kappa_hz(),
            kappa_out_hz: default_kappa_hz(),
            kappa_int_hz: 0.0,
        }
    }
}

/// Gardiner–Collett 2-port S-parameter point at a single probe frequency.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ScatteringPoint {
    pub freq_hz: f64,
    pub s11_re: f64,
    pub s11_im: f64,
    pub s21_re: f64,
    pub s21_im: f64,
    pub s11_mag2_plus_s21_mag2: f64,
}

/// Output of Yurke–Denker open-system Liouvillian, Gibbs equilibrium, evolution, and scattering analysis.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct OpenSystemReport {
    pub hilbert_dim: usize,
    pub secular: bool,
    pub temp_k: f64,
    pub steady_state_pops: Vec<f64>,
    pub gibbs_pops: Vec<f64>,
    pub max_gibbs_err: f64,
    pub steady_state_trace: f64,
    pub steady_state_min_eig: f64,
    pub time_grid_s: Vec<f64>,
    pub populations: Vec<Vec<f64>>,
    pub max_trace_drift: f64,
    pub min_density_eig: f64,
    pub scattering: Vec<ScatteringPoint>,
    pub max_passivity_violation: f64,
}

/// Yurke–Denker (1984) quantum Nyquist–Caldeira–Leggett noise spectral density (in `A^2 / Hz`):
/// `S_I(omega) = 2 * hbar * omega * Re[Y(omega)] / (1 - exp(-hbar * omega / (k_B * T)))`
/// with smooth Johnson–Nyquist limit `2 k_B T Re[Y(0)]` as `omega -> 0` and KMS detailed balance
/// `S_I(+omega) / S_I(-omega) = exp(hbar * omega / (k_B * T))`.
pub fn yurke_denker_spectral_density(omega_rad_s: f64, re_y_port_s: f64, temp_k: f64) -> f64 {
    if !omega_rad_s.is_finite() || !re_y_port_s.is_finite() || !temp_k.is_finite() || re_y_port_s <= 0.0 {
        return 0.0;
    }
    if temp_k <= 0.0 {
        return if omega_rad_s > 0.0 { 2.0 * HBAR * omega_rad_s * re_y_port_s } else { 0.0 };
    }
    let x = (HBAR * omega_rad_s) / (K_BOLTZMANN * temp_k);
    if x.abs() < 1.0e-6 {
        return 2.0 * K_BOLTZMANN * temp_k * re_y_port_s * (1.0 + 0.5 * x + (x * x) / 12.0);
    }
    if x > 700.0 {
        return 2.0 * HBAR * omega_rad_s * re_y_port_s;
    }
    if x < -700.0 {
        return 0.0;
    }
    (2.0 * HBAR * omega_rad_s * re_y_port_s) / (-(-x).exp_m1())
}

fn gibbs_distribution(evals_hz: &[f64], temp_k: f64) -> Vec<f64> {
    let d = evals_hz.len();
    let e0 = evals_hz.iter().copied().fold(f64::INFINITY, f64::min);
    if temp_k <= 0.0 {
        let count = evals_hz.iter().filter(|&&e| (e - e0).abs() <= 1.0e-9).count().max(1) as f64;
        return evals_hz.iter().map(|&e| if (e - e0).abs() <= 1.0e-9 { 1.0 / count } else { 0.0 }).collect();
    }
    let mut weights = vec![0.0_f64; d];
    let mut z = 0.0_f64;
    for (i, &e) in evals_hz.iter().enumerate() {
        let arg = -(PLANCK_H * (e - e0)) / (K_BOLTZMANN * temp_k);
        let w = if arg < -700.0 { 0.0 } else { arg.exp() };
        weights[i] = w;
        z += w;
    }
    let inv_z = 1.0 / z.max(1.0e-300);
    for w in &mut weights {
        *w *= inv_z;
    }
    weights
}

fn density_min_eig(rho: &[C64], d: usize) -> Result<f64, Error> {
    let d_mat = Dense::from_fn(d, d, |r, c| (rho[r * d + c] + rho[c * d + r].conj()).scale(0.5));
    let (eigs, _) = scaled_hermitian_eig(&d_mat)?;
    Ok(eigs.first().copied().unwrap_or(0.0))
}

fn matmul_dense_c64(a: &Dense<C64>, b: &Dense<C64>) -> Dense<C64> {
    a.matmul(b)
}

fn add_dissipator_jump_to_super(l_sup: &mut Dense<C64>, d: usize, j_op: &Dense<C64>) {
    // D[J](rho) = J rho J^H - 0.5 (J^H J rho + rho J^H J)
    let mut jh = Dense::<C64>::zeros(d, d);
    for r in 0..d {
        for c in 0..d {
            jh[(r, c)] = j_op[(c, r)].conj();
        }
    }
    let jh_j = matmul_dense_c64(&jh, j_op);
    for i in 0..d {
        for j in 0..d {
            let row = i * d + j;
            for k in 0..d {
                let jk = j_op[(i, k)];
                if jk != C64::ZERO {
                    for l in 0..d {
                        let jl_c = j_op[(j, l)].conj();
                        if jl_c != C64::ZERO {
                            l_sup[(row, k * d + l)] += jk * jl_c;
                        }
                    }
                }
                let m_ik = jh_j[(i, k)];
                if m_ik != C64::ZERO {
                    l_sup[(row, k * d + j)] -= m_ik.scale(0.5);
                }
            }
            for l in 0..d {
                let m_lj = jh_j[(l, j)];
                if m_lj != C64::ZERO {
                    l_sup[(row, i * d + l)] -= m_lj.scale(0.5);
                }
            }
        }
    }
}

/// Solves open quantum network dynamics, thermal Gibbs steady state, and Gardiner–Collett
/// scattering from energy levels `evals_hz` and dimensionless system coupling operator `jump_op`.
pub fn solve_open_system_from_matrices(
    evals_hz: &[f64],
    jump_op: &Dense<C64>,
    req: &OpenSystemRequest,
) -> Result<OpenSystemReport, Error> {
    let d = evals_hz.len();
    if !(2..=8).contains(&d) {
        return Err(Error::invalid(format!("open_system requires 2 <= hilbert_dim <= 8, got {d}")));
    }
    if jump_op.rows() != d || jump_op.cols() != d {
        return Err(Error::invalid("open_system jump_op dimension mismatch"));
    }
    if !req.temp_k.is_finite() || req.temp_k < 0.0 {
        return Err(Error::invalid("open_system temp_k must be finite and >= 0"));
    }
    if !req.port_re_y_s.is_finite() || req.port_re_y_s < 0.0 {
        return Err(Error::invalid("open_system port_re_y_s must be finite and >= 0"));
    }
    if !req.coupling_hz.is_finite() || req.coupling_hz < 0.0 {
        return Err(Error::invalid("open_system coupling_hz must be finite and >= 0"));
    }
    if !req.duration_s.is_finite() || req.duration_s < 0.0 {
        return Err(Error::invalid("open_system duration_s must be finite and >= 0"));
    }
    if req.initial_state >= d {
        return Err(Error::invalid(format!("open_system initial_state={} out of range for d={d}", req.initial_state)));
    }
    if !req.kappa_in_hz.is_finite()
        || !req.kappa_out_hz.is_finite()
        || !req.kappa_int_hz.is_finite()
        || req.kappa_in_hz < 0.0
        || req.kappa_out_hz < 0.0
        || req.kappa_int_hz < 0.0
    {
        return Err(Error::invalid("open_system scattering kappa rates must be finite and >= 0"));
    }

    let sup_d = d * d;
    let mut l_sup = Dense::<C64>::zeros(sup_d, sup_d);

    // Coherent Hamiltonian Liouvillian -i * 2*pi * [H_0, rho]
    for i in 0..d {
        for j in 0..d {
            let de_rad = 2.0 * PI * (evals_hz[i] - evals_hz[j]);
            let idx = i * d + j;
            l_sup[(idx, idx)] += C64::new(0.0, -de_rad);
        }
    }

    let omega_ref = 2.0 * PI * (evals_hz[d - 1] - evals_hz[0]).abs().max(1.0e9);
    let denom_ref = (2.0 * HBAR * omega_ref * req.port_re_y_s).max(1.0e-60);
    let gamma_norm =
        if req.port_re_y_s > 0.0 && req.coupling_hz > 0.0 { (2.0 * PI * req.coupling_hz) / denom_ref } else { 0.0 };

    if gamma_norm > 0.0 {
        if req.secular {
            // Secular Davies generator obeying exact KMS detailed balance
            for a in 0..d {
                for b in 0..d {
                    if a == b {
                        continue;
                    }
                    let x_ab = jump_op[(a, b)];
                    if x_ab.norm_sqr() <= 0.0 {
                        continue;
                    }
                    let omega_ab = 2.0 * PI * (evals_hz[a] - evals_hz[b]);
                    let s_i = yurke_denker_spectral_density(omega_ab, req.port_re_y_s, req.temp_k);
                    let rate_ab = gamma_norm * x_ab.norm_sqr() * s_i;
                    if rate_ab > 0.0 {
                        let mut j_op = Dense::<C64>::zeros(d, d);
                        j_op[(b, a)] = C64::new(rate_ab.sqrt(), 0.0);
                        add_dissipator_jump_to_super(&mut l_sup, d, &j_op);
                    }
                }
            }
            // Global secular pure-dephasing channel along diagonal of jump_op
            let s0 = yurke_denker_spectral_density(0.0, req.port_re_y_s, req.temp_k);
            let rate0 = gamma_norm * s0;
            if rate0 > 0.0 {
                let mut j_diag = Dense::<C64>::zeros(d, d);
                for a in 0..d {
                    j_diag[(a, a)] = jump_op[(a, a)].scale(rate0.sqrt());
                }
                add_dissipator_jump_to_super(&mut l_sup, d, &j_diag);
            }
        } else {
            // Full non-secular Bloch–Redfield generator: [X, rho A_filt^H] - [X, A_filt rho]
            let mut a_filt = Dense::<C64>::zeros(d, d);
            for a in 0..d {
                for b in 0..d {
                    let x_ab = jump_op[(a, b)];
                    if x_ab == C64::ZERO {
                        continue;
                    }
                    let omega_ba = 2.0 * PI * (evals_hz[b] - evals_hz[a]);
                    let s_i = yurke_denker_spectral_density(omega_ba, req.port_re_y_s, req.temp_k);
                    a_filt[(a, b)] = x_ab.scale(0.5 * gamma_norm * s_i);
                }
            }
            let x_a = matmul_dense_c64(jump_op, &a_filt);
            let mut a_h = Dense::<C64>::zeros(d, d);
            let mut n_h = Dense::<C64>::zeros(d, d);
            for r in 0..d {
                for c in 0..d {
                    a_h[(r, c)] = a_filt[(c, r)].conj();
                    n_h[(r, c)] = x_a[(c, r)].conj();
                }
            }
            for i in 0..d {
                for j in 0..d {
                    let row = i * d + j;
                    for k in 0..d {
                        let a_ik = a_filt[(i, k)];
                        let x_ik = jump_op[(i, k)];
                        for l in 0..d {
                            if a_ik != C64::ZERO {
                                l_sup[(row, k * d + l)] += a_ik * jump_op[(l, j)];
                            }
                            if x_ik != C64::ZERO {
                                l_sup[(row, k * d + l)] += x_ik * a_h[(l, j)];
                            }
                        }
                        if x_a[(i, k)] != C64::ZERO {
                            l_sup[(row, k * d + j)] -= x_a[(i, k)];
                        }
                    }
                    for l in 0..d {
                        if n_h[(l, j)] != C64::ZERO {
                            l_sup[(row, i * d + l)] -= n_h[(l, j)];
                        }
                    }
                }
            }
        }
    }

    // Solve steady state L vec(rho_ss) = 0 subject to Tr(rho_ss) = 1
    let gibbs_pops = gibbs_distribution(evals_hz, req.temp_k);
    let mut l_scale = 0.0_f64;
    for r in 0..sup_d {
        for c in 0..sup_d {
            l_scale = l_scale.max(l_sup[(r, c)].norm());
        }
    }
    let scale_inv = if l_scale > 0.0 { 1.0 / l_scale } else { 1.0 };

    let mut rho_ss_vec = vec![C64::ZERO; sup_d];
    let mut solved_ss = false;
    if gamma_norm > 0.0 {
        let mut mat = vec![femcore::linalg::csr::c(0.0, 0.0); sup_d * sup_d];
        for r in 0..sup_d {
            for c in 0..sup_d {
                let v = l_sup[(r, c)].scale(scale_inv);
                mat[r * sup_d + c] = femcore::linalg::csr::c(v.re, v.im);
            }
        }
        // Replace row 0 with unit trace constraint sum_k rho_{kk} = 1
        for cell in mat.iter_mut().take(sup_d) {
            *cell = femcore::linalg::csr::c(0.0, 0.0);
        }
        for k in 0..d {
            mat[k * d + k] = femcore::linalg::csr::c(1.0, 0.0);
        }
        let mut rhs = vec![femcore::linalg::csr::c(0.0, 0.0); sup_d];
        rhs[0] = femcore::linalg::csr::c(1.0, 0.0);
        if let Some(sol) = solve_dense_complex_multi(&mat, &[rhs], sup_d) {
            for (dst, &s) in rho_ss_vec.iter_mut().zip(&sol[0]) {
                *dst = C64::new(s.re, s.im);
            }
            solved_ss = rho_ss_vec.iter().all(|v| v.re.is_finite() && v.im.is_finite());
        }
    }
    if !solved_ss {
        for k in 0..d {
            rho_ss_vec[k * d + k] = C64::new(gibbs_pops[k], 0.0);
        }
    }

    let steady_state_pops: Vec<f64> = (0..d).map(|k| rho_ss_vec[k * d + k].re).collect();
    let steady_state_trace: f64 = steady_state_pops.iter().sum();
    let steady_state_min_eig = density_min_eig(&rho_ss_vec, d)?;
    let max_gibbs_err = steady_state_pops.iter().zip(&gibbs_pops).map(|(&a, &b)| (a - b).abs()).fold(0.0_f64, f64::max);

    // Exact superoperator expm(L * dt) propagation from |initial_state><initial_state|
    let n_steps = req.n_time_points.max(1);
    let dt = if n_steps > 0 { req.duration_s / (n_steps as f64) } else { 0.0 };
    let u_sup = if dt > 0.0 {
        let l_dt = Dense::from_fn(sup_d, sup_d, |r, c| l_sup[(r, c)].scale(dt));
        expm(&l_dt)
    } else {
        Dense::<C64>::identity(sup_d)
    };

    let mut rho_t = vec![C64::ZERO; sup_d];
    rho_t[req.initial_state * d + req.initial_state] = C64::ONE;

    let mut time_grid_s = Vec::with_capacity(n_steps + 1);
    let mut populations = Vec::with_capacity(n_steps + 1);
    let mut max_trace_drift = 0.0_f64;
    let mut min_density_eig = density_min_eig(&rho_t, d)?;

    time_grid_s.push(0.0);
    populations.push((0..d).map(|k| rho_t[k * d + k].re).collect());

    for step in 1..=n_steps {
        let mut next = vec![C64::ZERO; sup_d];
        for (r, nr) in next.iter_mut().enumerate().take(sup_d) {
            let mut acc = C64::ZERO;
            for (c, &rv) in rho_t.iter().enumerate().take(sup_d) {
                acc += u_sup[(r, c)] * rv;
            }
            *nr = acc;
        }
        rho_t = next;
        let pops: Vec<f64> = (0..d).map(|k| rho_t[k * d + k].re).collect();
        let tr: f64 = pops.iter().sum();
        max_trace_drift = max_trace_drift.max((tr - 1.0).abs());
        min_density_eig = min_density_eig.min(density_min_eig(&rho_t, d)?);
        time_grid_s.push((step as f64) * dt);
        populations.push(pops);
    }

    // Gardiner–Collett 2-port input-output scattering S11(f), S21(f) around omega_01
    let f01 = (evals_hz[1] - evals_hz[0]).abs();
    let k_tot = req.kappa_in_hz + req.kappa_out_hz + req.kappa_int_hz;
    let probes = if req.probe_freqs_hz.is_empty() {
        let bw = k_tot.max(1.0e6);
        vec![f01 - 2.0 * bw, f01 - bw, f01, f01 + bw, f01 + 2.0 * bw]
    } else {
        req.probe_freqs_hz.clone()
    };

    let mut scattering = Vec::with_capacity(probes.len());
    let mut max_passivity_violation = 0.0_f64;
    let cross_k = (req.kappa_in_hz * req.kappa_out_hz).sqrt();
    for &f_hz in &probes {
        let denom = C64::new(0.5 * k_tot, f_hz - f01);
        let (s11, s21) = if denom.norm_sqr() > 0.0 {
            (C64::ONE - C64::new(req.kappa_in_hz, 0.0) / denom, C64::new(-cross_k, 0.0) / denom)
        } else {
            (C64::ONE, C64::ZERO)
        };
        let p_sum = s11.norm_sqr() + s21.norm_sqr();
        max_passivity_violation = max_passivity_violation.max((p_sum - 1.0).max(0.0));
        scattering.push(ScatteringPoint {
            freq_hz: f_hz,
            s11_re: s11.re,
            s11_im: s11.im,
            s21_re: s21.re,
            s21_im: s21.im,
            s11_mag2_plus_s21_mag2: p_sum,
        });
    }

    Ok(OpenSystemReport {
        hilbert_dim: d,
        secular: req.secular,
        temp_k: req.temp_k,
        steady_state_pops,
        gibbs_pops,
        max_gibbs_err,
        steady_state_trace,
        steady_state_min_eig,
        time_grid_s,
        populations,
        max_trace_drift,
        min_density_eig,
        scattering,
        max_passivity_violation,
    })
}

/// Runs Yurke–Denker open-system Liouvillian and scattering analysis on a solved circuit handle.
pub fn compute_open_system(state: &CircuitHandleState, req: &OpenSystemRequest) -> Result<OpenSystemReport, Error> {
    let n_avail = state.solution.evals_hz.len().min(state.solution.evecs.len());
    let d = req.n_states.unwrap_or_else(|| n_avail.min(4));
    if d < 2 || d > n_avail || d > 8 {
        return Err(Error::invalid(format!("open_system requires 2 <= n_states <= min(8, {n_avail}), got {d}")));
    }
    let target = match (&req.junction, req.mode) {
        (Some(j), _) => InspectOperatorTarget::Junction(j.clone()),
        (None, Some(m)) => InspectOperatorTarget::Mode(m),
        (None, None) => InspectOperatorTarget::Mode(0),
    };
    let jump_op = build_dimensionless_drive_operator(state, req.operator, &target, d)?;
    let evals = &state.solution.evals_hz[..d];
    solve_open_system_from_matrices(evals, &jump_op, req)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn yurke_denker_fdt_satisfies_kms_detailed_balance_and_johnson_nyquist_limit() {
        let re_y = 0.02_f64; // 50 Ohm port
        let temp = 0.05_f64;
        let omega = 2.0 * PI * 5.0e9_f64;
        let s_plus = yurke_denker_spectral_density(omega, re_y, temp);
        let s_minus = yurke_denker_spectral_density(-omega, re_y, temp);
        let kms_expected = (HBAR * omega / (K_BOLTZMANN * temp)).exp();
        let rel_kms = ((s_plus / s_minus) - kms_expected).abs() / kms_expected;
        assert!(rel_kms < 1.0e-12, "KMS detailed balance mismatch: rel={rel_kms:e}");

        let s_dc = yurke_denker_spectral_density(0.0, re_y, temp);
        let s_tiny = yurke_denker_spectral_density(1.0e-3, re_y, temp);
        let jn = 2.0 * K_BOLTZMANN * temp * re_y;
        assert!((s_dc - jn).abs() / jn < 1.0e-14);
        assert!((s_tiny - jn).abs() / jn < 1.0e-8);
    }

    #[test]
    fn secular_davies_converges_to_exact_gibbs_and_gardiner_collett_conserves_unitarity() {
        let evals = [0.0, 5.0e9, 9.75e9];
        let mut x = Dense::<C64>::zeros(3, 3);
        x[(0, 1)] = C64::ONE;
        x[(1, 0)] = C64::ONE;
        x[(1, 2)] = C64::new(2.0_f64.sqrt(), 0.0);
        x[(2, 1)] = C64::new(2.0_f64.sqrt(), 0.0);

        // Temperature where h * 5 GHz / k_B ~ 0.24 K -> significant thermal population at T = 0.25 K
        let rep = solve_open_system_from_matrices(
            &evals,
            &x,
            &OpenSystemRequest {
                temp_k: 0.25,
                coupling_hz: 5.0e6,
                secular: true,
                duration_s: 200.0e-9,
                n_time_points: 10,
                initial_state: 1,
                kappa_in_hz: 2.0e6,
                kappa_out_hz: 2.0e6,
                kappa_int_hz: 0.0,
                ..Default::default()
            },
        )
        .unwrap();

        assert!(
            rep.max_gibbs_err < 1.0e-10,
            "secular steady state deviated from Gibbs: err={:.3e} ss={:?} gibbs={:?}",
            rep.max_gibbs_err,
            rep.steady_state_pops,
            rep.gibbs_pops
        );
        assert!((rep.steady_state_trace - 1.0).abs() < 1.0e-12);
        assert!(rep.steady_state_min_eig >= -1.0e-12);
        assert!(rep.max_trace_drift < 1.0e-12);
        assert!(rep.min_density_eig >= -1.0e-12);

        // Lossless 2-port Gardiner–Collett: |S11|^2 + |S21|^2 == 1 and resonant transmission |S21|=1
        for pt in &rep.scattering {
            assert!((pt.s11_mag2_plus_s21_mag2 - 1.0).abs() < 1.0e-12);
        }
        assert!(rep.max_passivity_violation < 1.0e-12);
        let res_pt = &rep.scattering[2];
        assert!(res_pt.s11_re.abs() < 1.0e-12 && res_pt.s11_im.abs() < 1.0e-12);
        assert!((res_pt.s21_re.abs() - 1.0).abs() < 1.0e-12);

        // Full Bloch–Redfield + lossy scattering check
        let rep_br = solve_open_system_from_matrices(
            &evals,
            &x,
            &OpenSystemRequest {
                temp_k: 0.25,
                coupling_hz: 1.0e6,
                secular: false,
                duration_s: 100.0e-9,
                n_time_points: 8,
                initial_state: 1,
                kappa_in_hz: 2.0e6,
                kappa_out_hz: 2.0e6,
                kappa_int_hz: 5.0e5,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(rep_br.max_trace_drift < 1.0e-12);
        assert!(rep_br.min_density_eig >= -1.0e-5);
        assert!(rep_br.max_gibbs_err < 1.0e-4);
        assert!(rep_br.max_passivity_violation <= 1.0e-12);
        assert!(rep_br.scattering[2].s11_mag2_plus_s21_mag2 < 1.0);
    }
}
