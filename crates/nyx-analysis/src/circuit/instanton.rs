// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Callan–Coleman (1977) 1-loop Euclidean instanton tunneling & false-vacuum decay,
//! Affleck (1981) quantum-to-thermal crossover, and Kramers (1940) thermal escape rates
//! for protected qubits (`cos(phi)` / double-well fluxonium / periodic Cooper-pair potentials).

use crate::circuit::transform::TransformedCircuit;
use femcore::linalg::driver::dense_eigh;
use nyx_physics::Error;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

const HBAR_J_S: f64 = 1.054_571_817_646_156_5e-34;
const KB_J_K: f64 = 1.380_649e-23;

/// Classification of the 1D semiclassical tunneling process along the softest barrier mode.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InstantonKind {
    /// Symmetric double-well or periodic Bloch lattice instanton yielding tunnel splitting `Delta E`.
    DegenerateSplitting,
    /// Asymmetric false-vacuum bounce out of a metastable well yielding escape rate `Gamma`.
    MetastableBounce,
}

/// Request for semiclassical instanton / Kramers analysis of a quantized circuit.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct InstantonRequest {
    /// Index of the soft coordinate mode (`0..n_extended` or `0..n_periodic`, default `0`).
    #[serde(default)]
    pub mode_index: usize,
    /// Temperature in Kelvin used for Kramers thermal escape and quantum/thermal crossover comparison.
    #[serde(default = "default_temperature_k")]
    pub temperature_k: f64,
    /// Environmental Markovian damping rate `gamma` in `rad/s` for Kramers prefactor (default `1e7`).
    #[serde(default = "default_damping_rad_s")]
    pub damping_rad_s: f64,
    /// Number of Euclidean time grid points for the 1-loop fluctuation Hessian (default `241`).
    #[serde(default = "default_n_grid")]
    pub n_fluc_grid: usize,
}

fn default_temperature_k() -> f64 {
    0.020
}
fn default_damping_rad_s() -> f64 {
    1.0e7
}
fn default_n_grid() -> usize {
    241
}

impl Default for InstantonRequest {
    fn default() -> Self {
        Self {
            mode_index: 0,
            temperature_k: default_temperature_k(),
            damping_rad_s: default_damping_rad_s(),
            n_fluc_grid: default_n_grid(),
        }
    }
}

/// Result of 1D Euclidean instanton / bounce + Kramers thermal escape computation.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct InstantonReport {
    pub kind: InstantonKind,
    pub mode_label: String,
    /// Dimensionless WKB Euclidean action `S_E / hbar = int |p| dq`.
    pub euclidean_action_hbar: f64,
    /// Classical well plasma frequency `omega_0 / (2*pi)` (Hz) around left/ground minimum.
    pub well_plasma_freq_hz: f64,
    /// Inverted-barrier curvature frequency `omega_b / (2*pi)` (Hz) at barrier top.
    pub barrier_freq_hz: f64,
    /// Barrier height `V_top - V_min` in Hz (`Delta E / h`).
    pub barrier_height_hz: f64,
    /// Affleck quantum-to-thermal crossover temperature `T* = hbar * omega_b / (2 * pi * k_B)` (K).
    pub crossover_temp_k: f64,
    /// Left/right well minima coordinates and barrier peak coordinate.
    pub left_min_x: f64,
    pub barrier_top_x: f64,
    pub right_turning_x: f64,
    /// Log of Callan–Coleman fluctuation prefactor ratio `ln(|det_0 / det'|)` (units adjusted by well freq).
    pub log_det_ratio: f64,
    /// Tunnel splitting `Delta E / h` (Hz) for symmetric/periodic degenerate wells (`2 * t_inst` for DW,
    /// `4 * t_inst` peak-to-peak band dispersion for periodic Bloch cosine).
    pub tunnel_splitting_hz: Option<f64>,
    /// Quantum false-vacuum bounce decay rate `Gamma / (2*pi)` (Hz) when `MetastableBounce`.
    pub quantum_escape_rate_hz: Option<f64>,
    /// Kramers classical thermal escape rate `Gamma_K / (2*pi)` (Hz) at `temperature_k`.
    pub kramers_escape_rate_hz: f64,
    /// True if `S_E / hbar > 32`, i.e., deep tunneling below IEEE `f64` eigenvalue cancellation floor.
    pub below_f64_diag_floor: bool,
}

/// 32-point Gauss–Legendre nodes/weights on `[-1, 1]` mirrored to build an exact 64-point rule
/// (computed deterministically by Golub–Welsch tridiagonal Jacobi eigensolver).
fn gauss_legendre_nodes_weights(n: usize) -> Result<(Vec<f64>, Vec<f64>), Error> {
    let mut j_flat = vec![0.0_f64; n * n];
    for k in 0..(n.saturating_sub(1)) {
        let kf = (k + 1) as f64;
        let b = kf / (4.0 * kf * kf - 1.0).sqrt();
        j_flat[k * n + (k + 1)] = b;
        j_flat[(k + 1) * n + k] = b;
    }
    let (evals, vecs) = dense_eigh(&j_flat, n).map_err(Error::from_kernel)?;
    let weights: Vec<f64> = vecs.iter().map(|v| 2.0 * v[0] * v[0]).collect();
    Ok((evals, weights))
}

#[derive(Clone, Copy, Debug)]
pub struct EvalDeriv {
    pub v: f64,
    pub dv: f64,
    pub d2v: f64,
}

/// Scans a 1D potential slice `f(x)` on `[x_lo, x_hi]`, refines the two adjacent minima/turning point
/// and barrier maximum, integrates the 64-point Gauss–Legendre Euclidean bounce action `S_E`, reconstructs
/// the Euclidean trajectory `x(tau)` by RK4 + arc-length quadrature, and evaluates the log-space 1-loop
/// Callan–Coleman fluctuation determinant via symmetric tridiagonal eigensolver.
#[allow(clippy::too_many_arguments)]
pub fn analyze_1d_instanton_potential<F>(
    mode_label: String,
    mass_inv_hz: f64,
    x_lo: f64,
    x_hi: f64,
    is_periodic_2pi: bool,
    temperature_k: f64,
    damping_rad_s: f64,
    n_fluc_grid: usize,
    potential_and_derivs: F,
) -> Result<InstantonReport, Error>
where
    F: Fn(f64) -> EvalDeriv,
{
    if mass_inv_hz <= 0.0 || !mass_inv_hz.is_finite() {
        return Err(Error::invalid("instanton: effective mass must be finite and positive"));
    }
    if temperature_k < 0.0 || damping_rad_s < 0.0 {
        return Err(Error::invalid("instanton: temperature and damping must be non-negative"));
    }
    let n_scan = 2001usize;
    let dx_scan = (x_hi - x_lo) / ((n_scan - 1) as f64);
    let mut xs = Vec::with_capacity(n_scan);
    let mut vs = Vec::with_capacity(n_scan);
    for i in 0..n_scan {
        let x = x_lo + (i as f64) * dx_scan;
        xs.push(x);
        vs.push(potential_and_derivs(x).v);
    }

    // Refine global or local minima with Newton iterations on V'(x) = 0
    let refine_extremum = |x0: f64, want_min: bool| -> f64 {
        let mut x = x0;
        for _ in 0..40 {
            let ed = potential_and_derivs(x);
            if ed.dv.abs() <= 1.0e-14 * (1.0 + ed.d2v.abs()) {
                break;
            }
            let ok_curv = if want_min { ed.d2v > 1.0e-14 } else { ed.d2v < -1.0e-14 };
            let step = if ok_curv {
                (-ed.dv / ed.d2v).clamp(-dx_scan * 4.0, dx_scan * 4.0)
            } else {
                let dir = if want_min { -ed.dv } else { ed.dv };
                dir.signum() * 0.25 * dx_scan
            };
            x += step;
        }
        x
    };

    let mut local_mins = Vec::new();
    let mut local_maxs = Vec::new();
    if is_periodic_2pi && n_scan >= 3 {
        if vs[0] <= vs[n_scan - 2] && vs[0] <= vs[1] {
            local_mins.push(refine_extremum(xs[0], true));
        }
        if vs[0] >= vs[n_scan - 2] && vs[0] >= vs[1] {
            local_maxs.push(refine_extremum(xs[0], false));
        }
    }
    for i in 1..(n_scan - 1) {
        if vs[i] <= vs[i - 1] && vs[i] <= vs[i + 1] {
            local_mins.push(refine_extremum(xs[i], true));
        }
        if vs[i] >= vs[i - 1] && vs[i] >= vs[i + 1] {
            local_maxs.push(refine_extremum(xs[i], false));
        }
    }
    if is_periodic_2pi {
        let orig_maxs = local_maxs.clone();
        for xb in orig_maxs {
            local_maxs.push(xb + 2.0 * PI);
            local_maxs.push(xb - 2.0 * PI);
        }
        if local_mins.len() == 1 {
            let m0 = local_mins[0];
            local_mins.push(m0 + 2.0 * PI);
        }
    }
    if local_mins.is_empty() || local_maxs.is_empty() {
        return Err(Error::invalid(format!(
            "instanton mode '{mode_label}' does not form a barriered double-well or periodic barrier on [{x_lo:.3}, {x_hi:.3}]"
        )));
    }
    // Deduplicate refined minima within tolerance
    local_mins.sort_by(|a, b| a.total_cmp(b));
    let mut uniq_mins: Vec<f64> = Vec::new();
    for m in local_mins {
        if uniq_mins.last().is_none_or(|&prev| (m - prev).abs() > 1.0e-4 * (x_hi - x_lo)) {
            uniq_mins.push(m);
        }
    }

    let (left_min_x, barrier_top_x, raw_right_x) = if uniq_mins.len() >= 2 {
        // Pick the pair of adjacent minima with the shallowest/strongest global minimum and intermediate barrier
        let mut best = None;
        let mut best_score = f64::INFINITY;
        for w in uniq_mins.windows(2) {
            let x_l = w[0];
            let x_r = w[1];
            let v_l = potential_and_derivs(x_l).v;
            let v_r = potential_and_derivs(x_r).v;
            let gap = 1.0e-6 * (x_r - x_l);
            if let Some(&x_b) = local_maxs.iter().find(|&&xb| xb > x_l + gap && xb < x_r - gap) {
                let score = v_l + v_r;
                if score < best_score {
                    best_score = score;
                    best = Some((x_l, x_b, x_r));
                }
            }
        }
        best.ok_or_else(|| {
            Error::invalid(format!("instanton mode '{mode_label}': no barrier maximum between adjacent minima"))
        })?
    } else {
        // Single metastable well spilling toward x_hi or x_lo across nearest barrier
        let x_l = uniq_mins[0];
        let x_b = *local_maxs
            .iter()
            .min_by(|a, b| ((**a - x_l).abs()).total_cmp(&((**b - x_l).abs())))
            .ok_or_else(|| Error::invalid("instanton: missing barrier maximum"))?;
        (x_l, x_b, if x_b > x_l { x_hi } else { x_lo })
    };

    let (x_a, x_b, x_c) = if left_min_x <= barrier_top_x {
        (left_min_x, barrier_top_x, raw_right_x)
    } else {
        (raw_right_x, barrier_top_x, left_min_x)
    };
    let ed_a = potential_and_derivs(x_a);
    let ed_b = potential_and_derivs(x_b);
    let ed_c = potential_and_derivs(x_c);

    // Check degeneracy between endpoints
    let tol_v = 1.0e-5 * (ed_b.v - ed_a.v).abs().max(1.0);
    let is_degenerate = (ed_c.v - ed_a.v).abs() <= tol_v && ed_c.d2v > 1.0e-14;

    let (false_min_x, ed_false, kind, right_turning_x) = if is_degenerate {
        (x_a, ed_a, InstantonKind::DegenerateSplitting, x_c)
    } else {
        // Tunnel out of the higher-energy metastable well (or positive minimum if biased)
        let (x_meta, ed_meta, x_scan_end) =
            if ed_a.v >= ed_c.v && ed_a.d2v > 0.0 { (x_a, ed_a, x_c) } else { (x_c, ed_c, x_a) };
        // Find classical escape turning point past the barrier where V(x_turn) == V(x_meta)
        let dir = if x_b > x_meta { 1.0 } else { -1.0 };
        let steps = 4000usize;
        let span = (x_scan_end - x_b).abs().max(2.0 * (x_b - x_meta).abs());
        let mut x_prev = x_b;
        let mut f_prev = ed_b.v - ed_meta.v;
        let mut x_turn = x_scan_end;
        for k in 1..=steps {
            let x_cur = x_b + dir * (span * (k as f64) / (steps as f64));
            let f_cur = potential_and_derivs(x_cur).v - ed_meta.v;
            if f_prev > 0.0 && f_cur <= 0.0 {
                let mut lo = x_prev;
                let mut hi = x_cur;
                for _ in 0..60 {
                    let mid = 0.5 * (lo + hi);
                    if potential_and_derivs(mid).v - ed_meta.v > 0.0 {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                x_turn = 0.5 * (lo + hi);
                break;
            }
            x_prev = x_cur;
            f_prev = f_cur;
        }
        (x_meta, ed_meta, InstantonKind::MetastableBounce, x_turn)
    };

    let (x_lo_int, x_hi_int) =
        if false_min_x < right_turning_x { (false_min_x, right_turning_x) } else { (right_turning_x, false_min_x) };
    let v0 = ed_false.v;
    let barrier_height_hz = (ed_b.v - v0).max(0.0);
    if barrier_height_hz <= 0.0 {
        return Err(Error::invalid(format!("instanton mode '{mode_label}' has zero barrier height")));
    }

    // Well frequency & barrier frequency (in cyclic Hz because mass_inv_hz is in Hz^{-1})
    let d2_well = ed_false.d2v.max(1.0e-18);
    let omega_0_hz = (d2_well / mass_inv_hz).sqrt();
    let d2_top = (-ed_b.d2v).max(1.0e-18);
    let omega_b_hz = (d2_top / mass_inv_hz).sqrt();
    let omega_b_rad = 2.0 * PI * omega_b_hz;

    // 64-point Gauss-Legendre quadrature for WKB Euclidean action S_E / hbar
    // Notice for a bounce out to x_turn and back, S_bounce = 2 * S_half; for kink/instanton, S_kink = S_half.
    let (gl_x, gl_w) = gauss_legendre_nodes_weights(64)?;
    // Map x(s) with smooth endpoint-clustering transform x = a + (b-a)*(0.5 + 0.75*s - 0.25*s^3)... actually split at barrier_top_x with cubic clustering near turning points for square-root end singularities!
    let integrate_half_action = |xa: f64, xb: f64| -> f64 {
        let mut sum = 0.0_f64;
        for (&s, &w) in gl_x.iter().zip(&gl_w) {
            let t = 0.5 * (s + 1.0); // [0, 1]
                                     // Sine-squared endpoint bunching: t -> sin^2(pi*u/2) is exact against sqrt(t*(1-t)) zeros!
            let ang = 0.5 * PI * t;
            let u = ang.sin().powi(2);
            let du_dt = PI * ang.sin() * ang.cos();
            let x = xa + (xb - xa) * u;
            let dv = (potential_and_derivs(x).v - v0).max(0.0);
            let integrand = (2.0 * mass_inv_hz * dv).sqrt() * du_dt;
            sum += 0.5 * (xb - xa) * w * integrand;
        }
        sum
    };
    let s_single = integrate_half_action(x_lo_int, x_hi_int);
    let euclidean_action_hbar = match kind {
        InstantonKind::DegenerateSplitting => s_single,
        InstantonKind::MetastableBounce => 2.0 * s_single,
    };

    // Reconstruct classical Euclidean trajectory x(tau) and V''(x(tau)) on [-T/2, T/2] via adaptive quadrature of tau(x) = int dx / sqrt(2*(V(x)-V0)/M)
    let t_half = (12.0 / omega_0_hz).max(8.0 / omega_b_hz);
    let n_tau_samp = 801usize;
    let dx_tau = (x_hi_int - x_lo_int) / ((n_tau_samp - 1) as f64);
    let mut x_grid_mono = Vec::with_capacity(n_tau_samp);
    let mut tau_grid_mono = Vec::with_capacity(n_tau_samp);
    // Avoid exact endpoint division by zero by integrating outward from barrier peak x_mid
    let mut i_mid = 0usize;
    let mut best_mid_d = f64::INFINITY;
    for i in 0..n_tau_samp {
        let x = x_lo_int + (i as f64) * dx_tau;
        x_grid_mono.push(x);
        let d = (x - x_b).abs();
        if d < best_mid_d {
            best_mid_d = d;
            i_mid = i;
        }
    }
    let tau_anchor = if matches!(kind, InstantonKind::DegenerateSplitting) { 0.0 } else { -0.5 * t_half };
    tau_grid_mono.resize(n_tau_samp, tau_anchor);
    let speed = |x: f64| -> f64 {
        let dv = (potential_and_derivs(x).v - v0).max(0.0);
        (2.0 * dv / mass_inv_hz).sqrt()
    };
    let floor_v = 1.0e-8 * omega_0_hz * (x_hi_int - x_lo_int).abs();
    // Forward from i_mid
    for i in (i_mid + 1)..n_tau_samp {
        let s0 = speed(x_grid_mono[i - 1]).max(floor_v);
        let s1 = speed(x_grid_mono[i]).max(floor_v);
        let sm = speed(0.5 * (x_grid_mono[i - 1] + x_grid_mono[i])).max(floor_v);
        let dt = (dx_tau / 6.0) * (1.0 / s0 + 4.0 / sm + 1.0 / s1);
        tau_grid_mono[i] = tau_grid_mono[i - 1] + dt;
    }
    // Backward from i_mid
    for i in (0..i_mid).rev() {
        let s0 = speed(x_grid_mono[i]).max(floor_v);
        let s1 = speed(x_grid_mono[i + 1]).max(floor_v);
        let sm = speed(0.5 * (x_grid_mono[i] + x_grid_mono[i + 1])).max(floor_v);
        let dt = (dx_tau / 6.0) * (1.0 / s0 + 4.0 / sm + 1.0 / s1);
        tau_grid_mono[i] = tau_grid_mono[i + 1] - dt;
    }

    // Interpolate V''(x(tau))/M on uniform Euclidean grid inside [-T/2, T/2]
    let n_fluc = n_fluc_grid.max(101);
    let tau_full = 2.0 * t_half;
    let h_tau = tau_full / ((n_fluc + 1) as f64);
    let interp_vpp = |tau_q: f64| -> f64 {
        // Map Euclidean time consistently: for DegenerateSplitting use monotonic curve on [-T/2, T/2];
        // for MetastableBounce place turning point right_turning_x at tau = 0, symmetric bounce around tau = 0!
        let val_x = match kind {
            InstantonKind::DegenerateSplitting => {
                let target = tau_q;
                if target <= tau_grid_mono[0] {
                    x_lo_int
                } else if target >= *tau_grid_mono.last().unwrap() {
                    x_hi_int
                } else {
                    let pos = tau_grid_mono.partition_point(|&tv| tv < target).clamp(1, n_tau_samp - 1);
                    let w =
                        (target - tau_grid_mono[pos - 1]) / (tau_grid_mono[pos] - tau_grid_mono[pos - 1]).max(1.0e-18);
                    x_grid_mono[pos - 1] + w * (x_grid_mono[pos] - x_grid_mono[pos - 1])
                }
            }
            InstantonKind::MetastableBounce => {
                // Shift so turning point is at tau = 0 and false vacuum is at |tau| -> infinity
                let turn_at_hi = (right_turning_x - x_hi_int).abs() < (right_turning_x - x_lo_int).abs();
                let tau_turn = if turn_at_hi { *tau_grid_mono.last().unwrap() } else { tau_grid_mono[0] };
                let target = if turn_at_hi { tau_turn - tau_q.abs() } else { tau_turn + tau_q.abs() };
                if target <= tau_grid_mono[0] {
                    x_lo_int
                } else if target >= *tau_grid_mono.last().unwrap() {
                    x_hi_int
                } else {
                    let pos = tau_grid_mono.partition_point(|&tv| tv < target).clamp(1, n_tau_samp - 1);
                    let w =
                        (target - tau_grid_mono[pos - 1]) / (tau_grid_mono[pos] - tau_grid_mono[pos - 1]).max(1.0e-18);
                    x_grid_mono[pos - 1] + w * (x_grid_mono[pos] - x_grid_mono[pos - 1])
                }
            }
        };
        potential_and_derivs(val_x).d2v / mass_inv_hz
    };

    // Dimensionless rescaled time s = omega_0_hz * tau so eigenvalues sit around O(1)
    let h_s = omega_0_hz * h_tau;
    let inv_hs2 = 1.0 / (h_s * h_s);
    let omega0_sq = omega_0_hz * omega_0_hz;
    let mut k_fluc = vec![0.0_f64; n_fluc * n_fluc];
    let mut k_free = vec![0.0_f64; n_fluc * n_fluc];
    for i in 0..n_fluc {
        let tau_i = -t_half + ((i + 1) as f64) * h_tau;
        let vpp_norm = interp_vpp(tau_i) / omega0_sq;
        k_fluc[i * n_fluc + i] = 2.0 * inv_hs2 + vpp_norm;
        k_free[i * n_fluc + i] = 2.0 * inv_hs2 + 1.0;
        if i + 1 < n_fluc {
            k_fluc[i * n_fluc + (i + 1)] = -inv_hs2;
            k_fluc[(i + 1) * n_fluc + i] = -inv_hs2;
            k_free[i * n_fluc + (i + 1)] = -inv_hs2;
            k_free[(i + 1) * n_fluc + i] = -inv_hs2;
        }
    }
    let (lam_fluc, _) = dense_eigh(&k_fluc, n_fluc).map_err(Error::from_kernel)?;
    let (lam_free, _) = dense_eigh(&k_free, n_fluc).map_err(Error::from_kernel)?;

    // Drop the translation zero mode (closest to 0)
    let zero_idx =
        lam_fluc.iter().enumerate().min_by(|(_, a), (_, b)| a.abs().total_cmp(&b.abs())).map(|(i, _)| i).unwrap_or(0);

    // Log of dimensionless ratio prod(lam_free) / prod_{k != zero_idx} |lam_fluc[k]|, plus 1/omega_0_hz^2 restored later
    let mut log_det_dimless = 0.0_f64;
    for (k, &mu) in lam_free.iter().enumerate() {
        log_det_dimless += mu.max(1.0e-18).ln();
        if k != zero_idx {
            log_det_dimless -= lam_fluc[k].abs().max(1.0e-12).ln();
        }
    }
    let prefactor_sqrt = (euclidean_action_hbar / (2.0 * PI)).sqrt() * (0.5 * log_det_dimless).exp() * omega_0_hz;
    let tunneling_amp_hz = prefactor_sqrt * (-euclidean_action_hbar).exp();

    let (tunnel_splitting_hz, quantum_escape_rate_hz) = match kind {
        InstantonKind::DegenerateSplitting => {
            let mult = if is_periodic_2pi { 4.0 } else { 2.0 };
            (Some(mult * tunneling_amp_hz), None)
        }
        InstantonKind::MetastableBounce => (None, Some(0.5 * tunneling_amp_hz)),
    };

    // Affleck (1981) quantum-thermal crossover temperature T* = hbar * omega_b / (2*pi*k_B)
    let crossover_temp_k = HBAR_J_S * omega_b_rad / (2.0 * PI * KB_J_K);
    // Kramers (1940) thermal escape rate Gamma / (2*pi) (Hz)
    let half_g = 0.5 * damping_rad_s;
    let kramers_prefac = ((half_g * half_g + omega_b_rad * omega_b_rad).sqrt() - half_g) / omega_b_rad.max(1.0e-12);
    let barrier_over_kbt = if temperature_k > 0.0 {
        (2.0 * PI * HBAR_J_S * barrier_height_hz) / (KB_J_K * temperature_k)
    } else {
        f64::INFINITY
    };
    let kramers_escape_rate_hz =
        if barrier_over_kbt.is_finite() { omega_0_hz * kramers_prefac * (-barrier_over_kbt).exp() } else { 0.0 };

    Ok(InstantonReport {
        kind,
        mode_label,
        euclidean_action_hbar,
        well_plasma_freq_hz: omega_0_hz,
        barrier_freq_hz: omega_b_hz,
        barrier_height_hz,
        crossover_temp_k,
        left_min_x,
        barrier_top_x,
        right_turning_x,
        log_det_ratio: log_det_dimless + 2.0 * omega_0_hz.ln(),
        tunnel_splitting_hz,
        quantum_escape_rate_hz,
        kramers_escape_rate_hz,
        below_f64_diag_floor: euclidean_action_hbar > 32.0,
    })
}

/// Evaluates 1D Callan–Coleman instanton tunneling & Kramers escape along `request.mode_index`
/// of a canonical `TransformedCircuit`.
///
/// Works seamlessly for both extended double-well/fluxonium modes (mode_index in `0..n_extended`)
/// and periodic Bloch cosine modes (when `n_extended == 0`, indexing periodic mode with mass `1/(8*E_C)`).
pub fn analyze_circuit_instanton(
    tc: &TransformedCircuit,
    request: &InstantonRequest,
) -> Result<InstantonReport, Error> {
    if tc.n_extended > 0 && request.mode_index < tc.n_extended {
        let m = request.mode_index;
        let f_hz = tc.extended_freqs_hz[m];
        let zpf = tc.extended_zpf[m];
        let h_lin = tc.extended_h_flux_hz[m];
        let max_c = tc.junctions.iter().map(|j| j.coeff_ext[m].abs()).fold(0.0_f64, f64::max);
        let coord_scale = if max_c > 1.0e-15 { max_c } else { 1.0 / zpf.max(1.0e-18) };
        let u_zpf = coord_scale * zpf;
        let mass_inv_hz = 0.5 / (f_hz * u_zpf * u_zpf);
        let v_quad_coeff = 0.25 * f_hz / (u_zpf * u_zpf);
        let h_lin_u = h_lin / coord_scale;
        let span = (2.5 * PI).max(8.0 * u_zpf);
        let x_eq_center = -h_lin_u / (2.0 * v_quad_coeff);
        let x_lo = x_eq_center - span;
        let x_hi = x_eq_center + span;

        analyze_1d_instanton_potential(
            format!("ext_{m}"),
            mass_inv_hz,
            x_lo,
            x_hi,
            false,
            request.temperature_k,
            request.damping_rad_s,
            request.n_fluc_grid,
            |u| {
                let mut v = v_quad_coeff * u * u + h_lin_u * u;
                let mut dv = 2.0 * v_quad_coeff * u + h_lin_u;
                let mut d2v = 2.0 * v_quad_coeff;
                for j in &tc.junctions {
                    let c_m = j.coeff_ext[m] / coord_scale;
                    if c_m.abs() <= 1.0e-15 {
                        continue;
                    }
                    for &(harm, ej) in &j.harmonics {
                        let k = c_m * (harm as f64);
                        let arg = k * u + (harm as f64) * j.phi_e_rad;
                        v -= ej * arg.cos();
                        dv += ej * k * arg.sin();
                        d2v += ej * k * k * arg.cos();
                    }
                }
                EvalDeriv { v, dv, d2v }
            },
        )
    } else if tc.n_periodic > 0 {
        let p_idx = request.mode_index.saturating_sub(tc.n_extended).min(tc.n_periodic - 1);
        let ec = tc.ec_pp_hz[p_idx][p_idx];
        let mass_inv_hz = 0.125 / ec; // 4 * E_C * p^2 = (1 / 2M) p^2 => M = 1/(8*E_C)
        analyze_1d_instanton_potential(
            format!("per_{p_idx}"),
            mass_inv_hz,
            -PI,
            PI,
            true,
            request.temperature_k,
            request.damping_rad_s,
            request.n_fluc_grid,
            |theta| {
                let mut v = 0.0_f64;
                let mut dv = 0.0_f64;
                let mut d2v = 0.0_f64;
                for j in &tc.junctions {
                    let w = j.coeff_per[p_idx] as f64;
                    if w.abs() <= 1.0e-15 {
                        continue;
                    }
                    for &(harm, ej) in &j.harmonics {
                        let k = w * (harm as f64);
                        let arg = k * theta + (harm as f64) * j.phi_e_rad;
                        v += ej * (1.0 - arg.cos());
                        dv += ej * k * arg.sin();
                        d2v += ej * k * k * arg.cos();
                    }
                }
                EvalDeriv { v, dv, d2v }
            },
        )
    } else {
        Err(Error::invalid("TransformedCircuit has no dynamical modes for instanton analysis"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mathieu_periodic_instanton_matches_asymptotic_transmon_dispersion() {
        let ej = 50.0e9_f64;
        let ec = 0.5e9_f64; // E_J / E_C = 100
        let mass_inv_hz = 0.125 / ec;
        let rep =
            analyze_1d_instanton_potential("transmon_per".into(), mass_inv_hz, -PI, PI, true, 0.02, 1e7, 301, |x| {
                EvalDeriv { v: ej * (1.0 - x.cos()), dv: ej * x.sin(), d2v: ej * x.cos() }
            })
            .unwrap();

        let s_exact = (8.0 * ej / ec).sqrt();
        assert!(
            (rep.euclidean_action_hbar - s_exact).abs() / s_exact < 1.0e-5,
            "S_E mismatch: {} vs {}",
            rep.euclidean_action_hbar,
            s_exact
        );
        // Koch et al. (2007) exact asymptotic charge dispersion eps_0 (peak-to-peak band width)
        let u = ej / (2.0 * ec);
        let eps0_koch = 32.0 * (2.0 / PI).sqrt() * u.powf(0.75) * ec * (-s_exact).exp();
        let eps0_inst = rep.tunnel_splitting_hz.unwrap();
        let rel = (eps0_inst - eps0_koch).abs() / eps0_koch;
        assert!(
            rel < 0.02,
            "1-loop instanton charge dispersion {eps0_inst:.3e} Hz deviates from Koch Mathieu {eps0_koch:.3e} Hz (rel={rel:.4})"
        );
    }

    #[test]
    fn symmetric_double_well_instanton_captures_deep_fluxonium_tunneling() {
        // Quartic double well V(x) = m*w0^2 / (8*a^2) * (x^2 - a^2)^2 with S_E = (2/3)*m*w0*a^2 >> 32
        let m = 1.0 / 2.0e9_f64;
        let w0 = 5.0e9_f64;
        let a = 5.0_f64; // S_E = (2/3) * 2.5 * 25 = 41.67 > 32
        let k4 = m * w0 * w0 / (8.0 * a * a);
        let rep = analyze_1d_instanton_potential("deep_dw".into(), m, -8.0, 8.0, false, 0.015, 1e7, 301, |x| {
            let u = x * x - a * a;
            EvalDeriv { v: k4 * u * u, dv: 4.0 * k4 * x * u, d2v: 4.0 * k4 * (3.0 * x * x - a * a) }
        })
        .unwrap();

        let s_exact = (2.0 / 3.0) * m * w0 * a * a;
        assert!((rep.euclidean_action_hbar - s_exact).abs() / s_exact < 1.0e-5);
        assert!(rep.below_f64_diag_floor);
        // Exact Coleman 1-loop phi^4 double-well splitting: 2 * w0 * sqrt(6/pi * S_E) * exp(-S_E)
        let delta_exact = 2.0 * w0 * (6.0 * s_exact / PI).sqrt() * (-s_exact).exp();
        let delta_inst = rep.tunnel_splitting_hz.unwrap();
        let rel = (delta_inst - delta_exact).abs() / delta_exact;
        assert!(rel < 0.03, "phi^4 instanton {delta_inst:.3e} vs exact {delta_exact:.3e} (rel={rel:.4})");
    }

    #[test]
    fn false_vacuum_bounce_and_kramers_crossover_scale_consistently() {
        // Cubic metastable potential V(x) = 0.5*m*w0^2*x^2 - lambda*x^3
        let m = 1.0 / 2.0e9_f64;
        let w0 = 6.0e9_f64;
        let lam = 0.25 * m * w0 * w0; // barrier top at x_b = m*w0^2 / (3*lam) = 4/3, barrier = m*w0^2 * x_b^2 / 6
        let rep_cold =
            analyze_1d_instanton_potential("false_vac".into(), m, -2.0, 3.0, false, 0.010, 1e7, 241, |x| EvalDeriv {
                v: 0.5 * m * w0 * w0 * x * x - lam * x * x * x,
                dv: m * w0 * w0 * x - 3.0 * lam * x * x,
                d2v: m * w0 * w0 - 6.0 * lam * x,
            })
            .unwrap();
        assert_eq!(rep_cold.kind, InstantonKind::MetastableBounce);
        assert!(rep_cold.quantum_escape_rate_hz.unwrap() > 0.0);

        let rep_hot = analyze_1d_instanton_potential(
            "false_vac".into(),
            m,
            -2.0,
            3.0,
            false,
            5.0 * rep_cold.crossover_temp_k,
            1e7,
            241,
            |x| EvalDeriv {
                v: 0.5 * m * w0 * w0 * x * x - lam * x * x * x,
                dv: m * w0 * w0 * x - 3.0 * lam * x * x,
                d2v: m * w0 * w0 - 6.0 * lam * x,
            },
        )
        .unwrap();
        assert!(rep_hot.kramers_escape_rate_hz > rep_cold.kramers_escape_rate_hz);
    }
}
