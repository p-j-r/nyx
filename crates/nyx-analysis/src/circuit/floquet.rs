// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Shirley (1965) / Sambe (1973) / Breuer–Holthaus (1989, 1991) extended-Hilbert-space
//! Floquet quasienergy solver, adiabatic branch tracking, Magnus AC Stark shifts,
//! Landau–Zener transition estimates, BGS chaos spacing metrics, and MIST ionization detection.

use crate::circuit::assemble::scaled_hermitian_eig;
use crate::circuit::effective::{compute_matrix_elements, InspectOperatorKind, InspectOperatorTarget};
use crate::circuit::report::CircuitHandleState;
use femcore::linalg::dense::Dense;
use femcore::linalg::expm::expm;
use femcore::linalg::scalar::{Scalar, C64};
use femcore::linalg::sens::hungarian_rectangular;
use nyx_physics::Error;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

fn default_n_harmonics() -> usize {
    6
}
fn default_tracked_states() -> Vec<usize> {
    vec![0, 1]
}

/// Request parameters for a Floquet quasienergy sweep over drive amplitude.
///
/// For extended modes (`Mode(m)` with `m < n_extended`), `Charge` and `Flux` drive operators
/// are normalized to canonical dimensionless quadratures `(2 * zpf) * n_xi` and `(1 / zpf) * xi`
/// so `drive_amplitudes_hz` represents physical Rabi drive coupling strength in Hz.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FloquetRequest {
    pub drive_freq_hz: f64,
    pub drive_amplitudes_hz: Vec<f64>,
    #[serde(default)]
    pub drive_phase_rad: f64,
    #[serde(default = "default_drive_operator")]
    pub operator: InspectOperatorKind,
    #[serde(default)]
    pub mode: Option<usize>,
    #[serde(default)]
    pub junction: Option<String>,
    #[serde(default = "default_n_harmonics")]
    pub n_harmonics: usize,
    #[serde(default)]
    pub n_states: Option<usize>,
    #[serde(default = "default_tracked_states")]
    pub tracked_states: Vec<usize>,
    /// Optional adiabatic amplitude slew rate `dA/dt` (Hz/s) for Breuer–Holthaus Landau–Zener probability.
    #[serde(default)]
    pub ramp_rate_hz_per_s: Option<f64>,
}

fn default_drive_operator() -> InspectOperatorKind {
    InspectOperatorKind::Charge
}

impl Default for FloquetRequest {
    fn default() -> Self {
        Self {
            drive_freq_hz: 6.0e9,
            drive_amplitudes_hz: vec![0.0, 50.0e6, 100.0e6, 200.0e6],
            drive_phase_rad: 0.0,
            operator: default_drive_operator(),
            mode: Some(0),
            junction: None,
            n_harmonics: default_n_harmonics(),
            n_states: None,
            tracked_states: default_tracked_states(),
            ramp_rate_hz_per_s: None,
        }
    }
}

/// Floquet observables evaluated at one drive amplitude `A` (Hz) for `H(t) = H_0 + A cos(2*pi*f_d t + theta) V`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FloquetBranchPoint {
    pub amplitude_hz: f64,
    /// Brillouin-zone quasienergies wrapped into `[-f_d/2, f_d/2)` (Hz), ordered by adiabatic branch `0..n_states`.
    pub quasienergies_hz: Vec<f64>,
    /// AC Stark shift `quasienergy(A) - quasienergy(0)` modulo `f_d` into `[-f_d/2, f_d/2)` (Hz).
    pub ac_stark_shift_hz: Vec<f64>,
    /// Time-averaged bare eigenstate index `sum_{j,k} j |c_{j,k}^{(alpha)}|^2` per adiabatic branch.
    pub branch_bare_occupation: Vec<f64>,
    /// Escape probability `1 - sum_k |c_{alpha, k}^{(alpha)}|^2` from the initial bare level `alpha`.
    pub branch_escape_prob: Vec<f64>,
    /// Breuer–Holthaus mean bare energy center `<u_alpha | H_0 | u_alpha>` (Hz).
    pub branch_center_energy_hz: Vec<f64>,
    /// Max probability weight residing on outermost Floquet harmonics `|k| = N_F` or top bare level `d-1`.
    pub max_truncation_edge_weight: f64,
    /// Minimum pairwise Brillouin-zone quasienergy spacing `min_{a<b, m} |eps_a - eps_b + m f_d|` (Hz).
    pub min_gap_hz: f64,
    /// Bohigas–Giannoni–Schmit adjacent Brillouin-zone level spacing ratio `<r>` in `[0, 1]`.
    pub bgs_spacing_ratio: f64,
}

/// Complete Sambe–Breuer–Holthaus Floquet & MIST ionization report.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FloquetReport {
    pub drive_freq_hz: f64,
    pub n_states: usize,
    pub n_harmonics: usize,
    /// Second-order high-frequency Magnus AC Stark coefficients `delta_E_a / A^2` (1/Hz) at small amplitude.
    pub magnus_ac_stark_per_amp2_hz: Vec<f64>,
    /// First swept amplitude where any `tracked_states` exhibits strong MIST hybridization / escape (`P_esc >= 0.25`).
    pub mist_threshold_hz: Option<f64>,
    pub mist_state: Option<usize>,
    /// Maximum estimated Breuer–Holthaus Landau–Zener transition probability across avoided crossings.
    pub max_lz_prob: f64,
    pub points: Vec<FloquetBranchPoint>,
    pub warnings: Vec<String>,
}

fn wrap_brillouin(val_hz: f64, f_d: f64) -> f64 {
    let r = (val_hz + 0.5 * f_d).rem_euclid(f_d) - 0.5 * f_d;
    if (r - 0.5 * f_d).abs() < 1.0e-12 * f_d {
        -0.5 * f_d
    } else {
        r
    }
}

/// Computes the 2nd-order high-frequency Magnus AC Stark coefficients `delta_E_a / A^2` for
/// `H(t) = H_0 + A cos(omega_d t + theta) V`.
pub fn magnus_ac_stark_coeffs(evals_hz: &[f64], drive_mat: &Dense<C64>, drive_freq_hz: f64) -> Vec<f64> {
    let d = evals_hz.len();
    let mut out = vec![0.0_f64; d];
    for a in 0..d {
        let mut s = 0.0_f64;
        for b in 0..d {
            if a == b {
                continue;
            }
            let v2 = drive_mat[(a, b)].norm_sqr();
            if v2 <= 0.0 {
                continue;
            }
            let de = evals_hz[a] - evals_hz[b];
            let d1 = de - drive_freq_hz;
            let d2 = de + drive_freq_hz;
            if d1.abs() > 1.0e-6 * drive_freq_hz {
                s += 0.25 * v2 / d1;
            }
            if d2.abs() > 1.0e-6 * drive_freq_hz {
                s += 0.25 * v2 / d2;
            }
        }
        out[a] = s;
    }
    out
}

/// Assembles the Hermitian Sambe Floquet Hamiltonian `H_F` of dimension `d * (2 * n_harmonics + 1)`
/// in basis `|j, k>` (`k = -n_harmonics ..= n_harmonics`).
pub fn build_sambe_floquet_matrix(
    evals_hz: &[f64],
    drive_mat: &Dense<C64>,
    drive_freq_hz: f64,
    amplitude_hz: f64,
    drive_phase_rad: f64,
    n_harmonics: usize,
) -> Dense<C64> {
    let d = evals_hz.len();
    let n_blocks = 2 * n_harmonics + 1;
    let dim_f = d * n_blocks;
    let mut hf = Dense::<C64>::zeros(dim_f, dim_f);

    for kb in 0..n_blocks {
        let k = (kb as isize) - (n_harmonics as isize);
        let shift = (k as f64) * drive_freq_hz;
        let base = kb * d;
        for j in 0..d {
            hf[(base + j, base + j)] = C64::new(evals_hz[j] + shift, 0.0);
        }
    }

    if amplitude_hz != 0.0 {
        let pre_plus = C64::new(drive_phase_rad.cos(), drive_phase_rad.sin()).scale(0.5 * amplitude_hz);
        for kb in 0..(n_blocks - 1) {
            let b0 = kb * d;
            let b1 = (kb + 1) * d;
            for i in 0..d {
                for j in 0..d {
                    let v = pre_plus * drive_mat[(i, j)];
                    if v.norm_sqr() > 0.0 {
                        hf[(b1 + i, b0 + j)] += v;
                        hf[(b0 + j, b1 + i)] += v.conj();
                    }
                }
            }
        }
    }
    hf
}

/// BGS adjacent spacing ratio `<r>` on Brillouin-zone folded eigenvalues.
fn compute_bgs_spacing_ratio(quasis_hz: &[f64], drive_freq_hz: f64) -> f64 {
    if quasis_hz.len() < 3 {
        return 0.0;
    }
    let mut wrapped: Vec<f64> = quasis_hz.iter().map(|&q| wrap_brillouin(q, drive_freq_hz)).collect();
    wrapped.sort_by(|a, b| a.total_cmp(b));
    let mut spacings: Vec<f64> = wrapped.windows(2).map(|w| (w[1] - w[0]).max(0.0)).collect();
    // Include wrap-around spacing across Brillouin zone boundary [-f_d/2, +f_d/2)
    if let (Some(&first), Some(&last)) = (wrapped.first(), wrapped.last()) {
        spacings.push((first + drive_freq_hz - last).max(0.0));
    }
    let m = spacings.len();
    if m < 2 {
        return 0.0;
    }
    let mut sum_r = 0.0_f64;
    let mut count = 0usize;
    for i in 0..m {
        let s1 = spacings[i];
        let s2 = spacings[(i + 1) % m];
        let hi = s1.max(s2);
        if hi > 1.0e-12 * drive_freq_hz {
            sum_r += s1.min(s2) / hi;
            count += 1;
        }
    }
    if count > 0 {
        sum_r / (count as f64)
    } else {
        0.0
    }
}

/// Independent period-1T monodromy propagator `U(T, 0)` computed by fine Suzuki–Trotter time-slicing
/// for ASME V&V 20 verification against Sambe extended-Hilbert quasienergies.
pub fn monodromy_quasienergies(
    evals_hz: &[f64],
    drive_mat: &Dense<C64>,
    drive_freq_hz: f64,
    amplitude_hz: f64,
    drive_phase_rad: f64,
    n_steps: usize,
) -> Result<Vec<f64>, Error> {
    let d = evals_hz.len();
    if d == 0 || drive_freq_hz <= 0.0 || n_steps < 16 {
        return Err(Error::invalid("invalid inputs for monodromy_quasienergies"));
    }
    let t_period = 1.0 / drive_freq_hz;
    let dt = t_period / (n_steps as f64);
    let mut u_tot = Dense::<C64>::identity(d);

    let sqrt3 = 3.0_f64.sqrt();
    let c1 = 0.5 - sqrt3 / 6.0;
    let c2 = 0.5 + sqrt3 / 6.0;
    let a1 = 0.25 - sqrt3 / 6.0;
    let a2 = 0.25 + sqrt3 / 6.0;

    let build_step_exp = |w1: f64, amp1: f64, w2: f64, amp2: f64| -> Dense<C64> {
        let mut neg_i_h_dt = Dense::<C64>::zeros(d, d);
        for i in 0..d {
            for j in 0..d {
                let mut h_ij = drive_mat[(i, j)].scale(w1 * amp1 + w2 * amp2);
                if i == j {
                    h_ij += C64::new((w1 + w2) * evals_hz[i], 0.0);
                }
                neg_i_h_dt[(i, j)] = C64::new(0.0, -2.0 * PI * dt) * h_ij;
            }
        }
        expm(&neg_i_h_dt)
    };

    for step in 0..n_steps {
        let t0 = (step as f64) * dt;
        let amp1 = amplitude_hz * (2.0 * PI * drive_freq_hz * (t0 + c1 * dt) + drive_phase_rad).cos();
        let amp2 = amplitude_hz * (2.0 * PI * drive_freq_hz * (t0 + c2 * dt) + drive_phase_rad).cos();
        let u_right = build_step_exp(a2, amp1, a1, amp2);
        let u_left = build_step_exp(a1, amp1, a2, amp2);
        u_tot = u_left.matmul(&u_right.matmul(&u_tot));
    }

    // Extract eigenphases of unitary u_tot via skew-Hermitian log proxy: U = exp(-2*pi*i * eps / f_d).
    // Equivalently use faer eig on U_tot via normalized Schur / Hermitian proxy? For small d <= 16,
    // solve via complex SVD / power-free Schur or wait: eigenvalues of unitary U lie on unit circle!
    // Even simpler: compute K = i (I - U)(I + U)^{-1} (Cayley transform -> Hermitian tan(pi eps / f_d))
    // if -1 is not an eigenvalue (apply random phase rotation exp(i*0.1234567) first to avoid -1!).
    let shift_ang = 0.123_456_7_f64;
    let rot = C64::new(shift_ang.cos(), shift_ang.sin());
    let mut u_rot = Dense::<C64>::zeros(d, d);
    for i in 0..d {
        for j in 0..d {
            u_rot[(i, j)] = u_tot[(i, j)] * rot;
        }
    }
    let mut ipu = Dense::<C64>::zeros(d, d);
    let mut imu = Dense::<C64>::zeros(d, d);
    for i in 0..d {
        for j in 0..d {
            let uij = u_rot[(i, j)];
            ipu[(i, j)] = (if i == j { C64::ONE } else { C64::ZERO }) + uij;
            imu[(i, j)] = (if i == j { C64::ONE } else { C64::ZERO }) - uij;
        }
    }
    // Solve Hermitian Cayley matrix K = i (I - U)(I + U)^{-1} -> tan(phi / 2)
    // Wait: (I + U)^{-1} solved column-by-column using femcore::linalg::dense::solve_small
    let mut k_herm = Dense::<C64>::zeros(d, d);
    for col in 0..d {
        let rhs: Vec<C64> = (0..d).map(|r| imu[(r, col)]).collect();
        let sol = femcore::linalg::dense::solve_small(&ipu, &rhs)
            .ok_or_else(|| Error::invalid("Cayley transform encountered -1 eigenphase in monodromy matrix"))?;
        for r in 0..d {
            k_herm[(r, col)] = C64::new(0.0, 1.0) * sol[r];
        }
    }
    for i in 0..d {
        k_herm[(i, i)] = C64::new(k_herm[(i, i)].re, 0.0);
        for j in (i + 1)..d {
            let avg = (k_herm[(i, j)] + k_herm[(j, i)].conj()).scale(0.5);
            k_herm[(i, j)] = avg;
            k_herm[(j, i)] = avg.conj();
        }
    }
    let (tan_half, _) = scaled_hermitian_eig(&k_herm)?;
    // u_rot = exp(i * (-2*pi*eps/f_d + shift_ang)) = exp(i phi) => -i(1 - e^{i phi})/(1+e^{i phi})?
    // Wait: i(1 - e^{i phi})/(1 + e^{i phi}) = tan(phi / 2). And phi = -2*pi*eps/f_d + shift_ang!
    let mut quasis = Vec::with_capacity(d);
    for th in tan_half {
        let phi = 2.0 * th.atan();
        let neg_phase = shift_ang - phi; // = 2*pi*eps/f_d (mod 2*pi)
        let eps = wrap_brillouin((neg_phase / (2.0 * PI)) * drive_freq_hz, drive_freq_hz);
        quasis.push(eps);
    }
    quasis.sort_by(|a, b| a.total_cmp(b));
    Ok(quasis)
}

#[derive(Clone)]
struct FloquetCandidate {
    raw_idx: usize,
    quasi_hz: f64,
    photon_center: f64,
    psi_t0: Vec<C64>,
    psi_t0_norm: f64,
    edge_weight: f64,
    bare_mean: f64,
    energy_center_hz: f64,
    bare_weights: Vec<f64>,
    vec_full: Vec<C64>,
}

fn build_floquet_candidate(
    nu: usize,
    evals_f: &[f64],
    evecs_f: &Dense<C64>,
    evals_hz: &[f64],
    drive_freq_hz: f64,
    n_harmonics: usize,
) -> FloquetCandidate {
    let d = evals_hz.len();
    let n_blocks = 2 * n_harmonics + 1;
    let dim_f = d * n_blocks;
    let mut photon_center = 0.0_f64;
    let mut bare_mean = 0.0_f64;
    let mut energy_center_hz = 0.0_f64;
    let mut edge_weight = 0.0_f64;
    let mut bare_weights = vec![0.0_f64; d];
    let mut psi_t0 = vec![C64::ZERO; d];
    let mut vec_full = Vec::with_capacity(dim_f);

    for kb in 0..n_blocks {
        let k = (kb as isize) - (n_harmonics as isize);
        let is_edge_k = kb == 0 || kb + 1 == n_blocks;
        for j in 0..d {
            let c = evecs_f[(kb * d + j, nu)];
            vec_full.push(c);
            let p = c.norm_sqr();
            photon_center += (k as f64) * p;
            bare_mean += (j as f64) * p;
            energy_center_hz += evals_hz[j] * p;
            bare_weights[j] += p;
            psi_t0[j] += c;
            if is_edge_k || (d > 2 && j + 1 == d) {
                edge_weight += p;
            }
        }
    }
    let psi_t0_norm = psi_t0.iter().map(|v| v.norm_sqr()).sum::<f64>().sqrt();
    FloquetCandidate {
        raw_idx: nu,
        quasi_hz: wrap_brillouin(evals_f[nu], drive_freq_hz),
        photon_center,
        psi_t0,
        psi_t0_norm,
        edge_weight,
        bare_mean,
        energy_center_hz,
        bare_weights,
        vec_full,
    }
}

fn select_physical_floquet_modes(
    evals_f: &[f64],
    evecs_f: &Dense<C64>,
    evals_hz: &[f64],
    drive_freq_hz: f64,
    n_harmonics: usize,
) -> Vec<FloquetCandidate> {
    let d = evals_hz.len();
    let n_blocks = 2 * n_harmonics + 1;
    let dim_f = d * n_blocks;

    // When all static levels stay strictly interior to the harmonic truncation ladder, select
    // the exact d eigenvalues inside a single central Brillouin window [cut, cut + f_d) placed
    // at the largest spectral gap near the static spectral center.
    let e_mean = evals_hz.iter().sum::<f64>() / (d as f64);
    let max_dev = evals_hz.iter().map(|&e| (e - e_mean).abs()).fold(0.0_f64, f64::max);
    if (n_harmonics as f64) * drive_freq_hz > max_dev + drive_freq_hz {
        let mut center_evals: Vec<(usize, f64)> = evals_f
            .iter()
            .copied()
            .enumerate()
            .filter(|&(_, e)| e >= e_mean - drive_freq_hz && e <= e_mean + drive_freq_hz)
            .collect();
        center_evals.sort_by(|a, b| a.1.total_cmp(&b.1));

        let mut best_gap = -1.0_f64;
        let mut best_center_dist = f64::INFINITY;
        let mut best_cut = e_mean - 0.5 * drive_freq_hz;
        for w in center_evals.windows(2) {
            let gap = w[1].1 - w[0].1;
            let mut cut = 0.5 * (w[0].1 + w[1].1);
            while cut > e_mean {
                cut -= drive_freq_hz;
            }
            while cut < e_mean - drive_freq_hz {
                cut += drive_freq_hz;
            }
            let center_dist = (cut + 0.5 * drive_freq_hz - e_mean).abs();
            let better = gap > best_gap + 1.0e-6 * drive_freq_hz
                || ((gap - best_gap).abs() <= 1.0e-6 * drive_freq_hz && center_dist < best_center_dist);
            if better {
                best_gap = gap;
                best_center_dist = center_dist;
                best_cut = cut;
            }
        }

        let hi = best_cut + drive_freq_hz;
        let win: Vec<FloquetCandidate> = center_evals
            .iter()
            .filter(|&&(_, e)| e >= best_cut && e < hi)
            .map(|&(nu, _)| build_floquet_candidate(nu, evals_f, evecs_f, evals_hz, drive_freq_hz, n_harmonics))
            .collect();
        if win.len() == d {
            return win;
        }
    }

    let mut cands = Vec::with_capacity(dim_f);
    for nu in 0..dim_f {
        cands.push(build_floquet_candidate(nu, evals_f, evecs_f, evals_hz, drive_freq_hz, n_harmonics));
    }

    // Prioritize candidates centered near photon index k = 0 with unit-norm t=0 snapshots.
    cands.sort_by(|a, b| {
        let sa = a.photon_center.abs() + (1.0 - a.psi_t0_norm).abs() * 5.0;
        let sb = b.photon_center.abs() + (1.0 - b.psi_t0_norm).abs() * 5.0;
        sa.total_cmp(&sb).then(a.raw_idx.cmp(&b.raw_idx))
    });

    // Greedily pick `d` representatives whose t=0 states are mutually distinct (filtering photon replicas).
    let mut kept: Vec<FloquetCandidate> = Vec::with_capacity(d);
    for c in &cands {
        if kept.len() == d {
            break;
        }
        if c.psi_t0_norm < 1.0e-3 {
            continue;
        }
        let mut is_replica = false;
        for prev in &kept {
            let mut ov = C64::ZERO;
            for j in 0..d {
                ov += prev.psi_t0[j].conj() * c.psi_t0[j];
            }
            let cos2 = ov.norm_sqr() / (prev.psi_t0_norm * prev.psi_t0_norm * c.psi_t0_norm * c.psi_t0_norm).max(1e-30);
            if cos2 > 0.35 {
                is_replica = true;
                break;
            }
        }
        if !is_replica {
            kept.push(c.clone());
        }
    }

    // Fallback fill if strong hybridization blurred t=0 separation
    if kept.len() < d {
        for c in cands {
            if kept.len() == d {
                break;
            }
            if !kept.iter().any(|k| k.raw_idx == c.raw_idx) {
                kept.push(c);
            }
        }
    }

    kept
}

/// Shift-invariant Sambe overlap max_{m} |sum_{j,k} c1_{j,k}^* c2_{j,k+m}|^2.
fn sambe_shift_overlap_sq(v1: &[C64], v2: &[C64], d: usize, n_harmonics: usize) -> f64 {
    let n_blocks = 2 * n_harmonics + 1;
    let max_m = n_harmonics as isize;
    let mut best = 0.0_f64;
    for m in -max_m..=max_m {
        let mut acc = C64::ZERO;
        for kb in 0..n_blocks {
            let k2 = (kb as isize) + m;
            if k2 < 0 || (k2 as usize) >= n_blocks {
                continue;
            }
            let b1 = kb * d;
            let b2 = (k2 as usize) * d;
            for j in 0..d {
                acc += v1[b1 + j].conj() * v2[b2 + j];
            }
        }
        best = best.max(acc.norm_sqr());
    }
    best.clamp(0.0, 1.0)
}

/// Solves a pure finite-level Floquet sweep from static energies `evals_hz` and drive operator `drive_mat`.
pub fn compute_floquet_sweep_from_matrix(
    evals_hz: &[f64],
    drive_mat: &Dense<C64>,
    req: &FloquetRequest,
) -> Result<FloquetReport, Error> {
    let d = evals_hz.len();
    if d < 2 {
        return Err(Error::invalid("Floquet sweep requires at least 2 eigenstates"));
    }
    if drive_mat.rows() != d || drive_mat.cols() != d {
        return Err(Error::invalid("Floquet drive operator dimension mismatch"));
    }
    if !req.drive_freq_hz.is_finite() || req.drive_freq_hz <= 0.0 {
        return Err(Error::invalid("drive_freq_hz must be finite and > 0"));
    }
    if req.drive_amplitudes_hz.is_empty() {
        return Err(Error::invalid("drive_amplitudes_hz must be non-empty"));
    }
    if req.n_harmonics == 0 {
        return Err(Error::invalid("n_harmonics must be >= 1"));
    }
    for &a in &req.drive_amplitudes_hz {
        if !a.is_finite() || a < 0.0 {
            return Err(Error::invalid("drive_amplitudes_hz entries must be finite and >= 0"));
        }
    }

    let mut amps = req.drive_amplitudes_hz.clone();
    amps.sort_by(|a, b| a.total_cmp(b));

    let magnus_coeffs = magnus_ac_stark_coeffs(evals_hz, drive_mat, req.drive_freq_hz);
    let zero_quasis: Vec<f64> = evals_hz.iter().map(|&e| wrap_brillouin(e, req.drive_freq_hz)).collect();

    let mut prev_vecs: Option<Vec<Vec<C64>>> = None;
    let mut points = Vec::with_capacity(amps.len());
    let mut mist_threshold_hz = None;
    let mut mist_state = None;
    let mut warnings = Vec::new();
    let mut edge_warned = false;

    for &amp in &amps {
        let hf = build_sambe_floquet_matrix(
            evals_hz,
            drive_mat,
            req.drive_freq_hz,
            amp,
            req.drive_phase_rad,
            req.n_harmonics,
        );
        let (ef, vf) = scaled_hermitian_eig(&hf)?;
        let cands = select_physical_floquet_modes(&ef, &vf, evals_hz, req.drive_freq_hz, req.n_harmonics);

        let mut cost = vec![vec![1.0_f64; d]; d];
        for (a, cost_row) in cost.iter_mut().enumerate().take(d) {
            for (nu, cand) in cands.iter().enumerate().take(d) {
                let score = if let Some(ref pv) = prev_vecs {
                    sambe_shift_overlap_sq(&pv[a], &cand.vec_full, d, req.n_harmonics)
                } else {
                    cand.bare_weights[a].clamp(0.0, 1.0)
                };
                cost_row[nu] = 1.0 - score;
            }
        }
        let assign = hungarian_rectangular(&cost);

        let mut quasienergies_hz = Vec::with_capacity(d);
        let mut ac_stark_shift_hz = Vec::with_capacity(d);
        let mut branch_bare_occupation = Vec::with_capacity(d);
        let mut branch_escape_prob = Vec::with_capacity(d);
        let mut branch_center_energy_hz = Vec::with_capacity(d);
        let mut max_truncation_edge_weight = 0.0_f64;
        let mut next_prev = Vec::with_capacity(d);

        for (a, &nu) in assign.iter().enumerate() {
            let cand = &cands[nu];
            quasienergies_hz.push(cand.quasi_hz);
            ac_stark_shift_hz.push(wrap_brillouin(cand.quasi_hz - zero_quasis[a], req.drive_freq_hz));
            branch_bare_occupation.push(cand.bare_mean);
            branch_escape_prob.push((1.0 - cand.bare_weights[a]).clamp(0.0, 1.0));
            branch_center_energy_hz.push(cand.energy_center_hz);
            max_truncation_edge_weight = max_truncation_edge_weight.max(cand.edge_weight);
            next_prev.push(cand.vec_full.clone());
        }
        prev_vecs = Some(next_prev);

        if max_truncation_edge_weight > 0.05 && !edge_warned {
            warnings.push(format!(
                "Floquet boundary weight {max_truncation_edge_weight:.3} > 0.05 at A={amp:.3e} Hz; increase n_states or n_harmonics (Breuer–Holthaus finite-N center boundary)"
            ));
            edge_warned = true;
        }

        let mut min_gap_hz = f64::INFINITY;
        for a in 0..d {
            for b in (a + 1)..d {
                let diff = wrap_brillouin(quasienergies_hz[a] - quasienergies_hz[b], req.drive_freq_hz).abs();
                min_gap_hz = min_gap_hz.min(diff);
            }
        }
        if !min_gap_hz.is_finite() {
            min_gap_hz = 0.0;
        }
        let bgs_spacing_ratio = compute_bgs_spacing_ratio(&quasienergies_hz, req.drive_freq_hz);

        if mist_threshold_hz.is_none() {
            for &ts in &req.tracked_states {
                if ts < d {
                    let esc = branch_escape_prob[ts];
                    let dn = (branch_bare_occupation[ts] - (ts as f64)).abs();
                    if esc >= 0.25 || dn >= 0.5 {
                        mist_threshold_hz = Some(amp);
                        mist_state = Some(ts);
                        break;
                    }
                }
            }
        }

        points.push(FloquetBranchPoint {
            amplitude_hz: amp,
            quasienergies_hz,
            ac_stark_shift_hz,
            branch_bare_occupation,
            branch_escape_prob,
            branch_center_energy_hz,
            max_truncation_edge_weight,
            min_gap_hz,
            bgs_spacing_ratio,
        });
    }

    // Estimate Breuer-Holthaus Eq. (4.29)-(4.30) Landau-Zener transition probabilities across local gap minima
    let mut max_lz_prob = 0.0_f64;
    if points.len() >= 3 {
        let slew = req.ramp_rate_hz_per_s.unwrap_or_else(|| {
            let max_a = amps.last().copied().unwrap_or(1.0e6).max(1.0e6);
            max_a * req.drive_freq_hz * 0.05
        });
        for i in 1..(points.len() - 1) {
            let de = points[i].min_gap_hz;
            if de <= points[i - 1].min_gap_hz && de <= points[i + 1].min_gap_hz && de > 0.0 {
                // Estimate local half-width delta_lambda where gap enlarges by sqrt(2) from neighboring points
                let da = 0.5 * (points[i + 1].amplitude_hz - points[i - 1].amplitude_hz).max(1.0);
                let g_avg = 0.5 * (points[i - 1].min_gap_hz + points[i + 1].min_gap_hz);
                let slope = ((g_avg * g_avg - de * de).max(0.0)).sqrt() / da;
                let delta_lambda = if slope > 0.0 { de / slope } else { da };
                let eta = (de * delta_lambda) / slew.max(1.0);
                let p_lz = (-0.5 * PI * eta).exp().clamp(0.0, 1.0);
                max_lz_prob = max_lz_prob.max(p_lz);
            }
        }
    }

    Ok(FloquetReport {
        drive_freq_hz: req.drive_freq_hz,
        n_states: d,
        n_harmonics: req.n_harmonics,
        magnus_ac_stark_per_amp2_hz: magnus_coeffs,
        mist_threshold_hz,
        mist_state,
        max_lz_prob,
        points,
        warnings,
    })
}

/// Builds a canonical drive operator matrix in the lowest `n_states` eigenstates.
///
/// For extended modes (`Mode(m)` with `m < tc.n_extended`), `Charge` and `Flux` operators are
/// rescaled by `(2 * zpf)` and `(1 / zpf)` respectively so `drive_amplitudes_hz` expresses the
/// dimensionless quadrature coupling strength in Hz rather than mass-weighted coordinate units.
pub fn build_dimensionless_drive_operator(
    state: &CircuitHandleState,
    operator: InspectOperatorKind,
    target: &InspectOperatorTarget,
    n_states: usize,
) -> Result<Dense<C64>, Error> {
    let me = compute_matrix_elements(
        &state.tc,
        &state.bases,
        &state.ir,
        &state.solution,
        state.hd_root.as_ref(),
        operator,
        target,
        n_states,
    )?;
    let scale = match (target, operator) {
        (InspectOperatorTarget::Mode(m), InspectOperatorKind::Charge) if *m < state.tc.n_extended => {
            let zpf = state.tc.extended_zpf[*m];
            if zpf > 0.0 {
                2.0 * zpf
            } else {
                1.0
            }
        }
        (InspectOperatorTarget::Mode(m), InspectOperatorKind::Flux) if *m < state.tc.n_extended => {
            let zpf = state.tc.extended_zpf[*m];
            if zpf > 0.0 {
                1.0 / zpf
            } else {
                1.0
            }
        }
        _ => 1.0,
    };
    let mut v_mat = Dense::<C64>::zeros(n_states, n_states);
    for r in 0..n_states {
        for c in 0..n_states {
            v_mat[(r, c)] = C64::new(me.real[r][c] * scale, me.imag[r][c] * scale);
        }
    }
    Ok(v_mat)
}

/// Runs a Shirley–Sambe–Breuer–Holthaus Floquet & MIST analysis on a solved circuit handle.
///
/// Extended-mode `Charge` and `Flux` drive operators are automatically normalized to canonical
/// dimensionless quadratures `(2 * zpf) * n_xi` and `(1 / zpf) * xi`.
pub fn compute_floquet_analysis(state: &CircuitHandleState, req: &FloquetRequest) -> Result<FloquetReport, Error> {
    let n_avail = state.solution.evals_hz.len().min(state.solution.evecs.len());
    let n_states = req.n_states.unwrap_or_else(|| n_avail.min(12));
    if n_states < 2 || n_states > n_avail {
        return Err(Error::invalid(format!(
            "Floquet analysis requested n_states={n_states}, but solved handle has {n_avail} eigenstates"
        )));
    }
    let target = match (&req.junction, req.mode) {
        (Some(j), _) => InspectOperatorTarget::Junction(j.clone()),
        (None, Some(m)) => InspectOperatorTarget::Mode(m),
        (None, None) => InspectOperatorTarget::Mode(0),
    };
    let v_mat = build_dimensionless_drive_operator(state, req.operator, &target, n_states)?;
    let evals: Vec<f64> = state.solution.evals_hz[..n_states].to_vec();
    compute_floquet_sweep_from_matrix(&evals, &v_mat, req)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rabi_and_bloch_siegert_floquet_matches_monodromy_and_rwa_to_high_accuracy() {
        let fq = 5.0e9_f64;
        let fd = 5.08e9_f64;
        let delta = fq - fd;
        let evals = vec![-0.5 * fq, 0.5 * fq];
        let mut sx = Dense::<C64>::zeros(2, 2);
        sx[(0, 1)] = C64::ONE;
        sx[(1, 0)] = C64::ONE;

        let amp = 80.0e6_f64;
        let req = FloquetRequest {
            drive_freq_hz: fd,
            drive_amplitudes_hz: vec![0.0, amp],
            n_harmonics: 8,
            ..Default::default()
        };
        let rep = compute_floquet_sweep_from_matrix(&evals, &sx, &req).unwrap();
        let pt = &rep.points[1];
        let split_floquet = wrap_brillouin(pt.quasienergies_hz[1] - pt.quasienergies_hz[0], fd).abs();

        // Cross-check 1: Independent time-ordered monodromy propagator U(T, 0)
        let q_mono = monodromy_quasienergies(&evals, &sx, fd, amp, 0.0, 256).unwrap();
        let split_mono = wrap_brillouin(q_mono[1] - q_mono[0], fd).abs();
        let rel_mono = (split_floquet - split_mono).abs() / split_mono;
        assert!(
            rel_mono < 1.0e-10,
            "Sambe vs Monodromy mismatch: sambe={split_floquet:.3} mono={split_mono:.3} rel={rel_mono:e}"
        );

        // Cross-check 2: RWA + Bloch-Siegert analytical correction
        let bs = (amp * amp) / (4.0 * (fq + fd));
        let split_rwa_bs = ((delta + 2.0 * bs).powi(2) + amp * amp).sqrt();
        let rel_rwa = (split_floquet - split_rwa_bs).abs() / split_rwa_bs;
        assert!(rel_rwa < 1.0e-4, "Sambe vs RWA+BS mismatch: sambe={split_floquet:.3} rwa_bs={split_rwa_bs:.3}");
    }

    #[test]
    fn anharmonic_transmon_floquet_magnus_and_mist_ionization_threshold() {
        // 8-level weakly anharmonic transmon model: omega_q = 5.0 GHz, alpha = -250 MHz, drive at 6.3 GHz
        let mut evals = Vec::with_capacity(8);
        let fq = 5.0e9_f64;
        let alpha = -250.0e6_f64;
        for m in 0..8 {
            let mf = m as f64;
            evals.push(fq * mf + 0.5 * alpha * mf * (mf - 1.0));
        }
        let mut n_op = Dense::<C64>::zeros(8, 8);
        for m in 0..7 {
            let val = ((m + 1) as f64).sqrt();
            n_op[(m, m + 1)] = C64::new(val, 0.0);
            n_op[(m + 1, m)] = C64::new(val, 0.0);
        }

        let amps: Vec<f64> = (0..=20).map(|i| (i as f64) * 150.0e6).collect();
        let req = FloquetRequest {
            drive_freq_hz: 6.3e9,
            drive_amplitudes_hz: amps,
            n_harmonics: 8,
            n_states: Some(8),
            tracked_states: vec![0, 1],
            ..Default::default()
        };
        let rep = compute_floquet_sweep_from_matrix(&evals, &n_op, &req).unwrap();

        // Weak-drive AC Stark at A = 150 MHz (points[1]) vs Magnus 2nd order
        let pt1 = &rep.points[1];
        let a1 = pt1.amplitude_hz;
        let chi01_fl = pt1.ac_stark_shift_hz[1] - pt1.ac_stark_shift_hz[0];
        let chi01_mag = (rep.magnus_ac_stark_per_amp2_hz[1] - rep.magnus_ac_stark_per_amp2_hz[0]) * a1 * a1;
        let rel = (chi01_fl - chi01_mag).abs() / chi01_mag.abs().max(1.0);
        assert!(rel < 2.0e-2, "weak AC Stark mismatch: floquet={chi01_fl:.1} magnus={chi01_mag:.1} rel={rel:.3e}");

        // Strong-drive MIST onset must trigger before A = 3.0 GHz
        assert!(rep.mist_threshold_hz.is_some(), "expected MIST ionization threshold on 6.3 GHz strong drive");
    }
}
