// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Tal-Ezer–Kosloff (1984) Chebyshev time propagation (`KronSumOperator` matrix-free and dense),
//! Jurdjevic–Sussmann (1972) Lie-algebra controllability analysis, and Krotov–Tannor (1983/1992/1999)
//! monotonically convergent quantum optimal control.

use crate::circuit::kron_op::KronSumOperator;
use crate::circuit::report::CircuitHandleState;
use crate::circuit::weyl::{analyze_two_qubit_unitary, WeylGateAnalysis};
use femcore::linalg::dense::Dense;
use femcore::linalg::expm::expm;
use femcore::linalg::linop::LinearOperator;
use femcore::linalg::scalar::{Scalar, C64};
use femcore::linalg::vecops::{dotc, norm2};
use nyx_physics::Error;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;
use std::sync::Arc;

/// Request for matrix-free Tal-Ezer–Kosloff Chebyshev unitary evolution on a quantized circuit handle.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TimeEvolveRequest {
    /// Total propagation duration (s).
    pub duration_s: f64,
    /// Initial state amplitudes in the solved dressed eigenbasis (normalized automatically).
    #[serde(default)]
    pub initial_dressed_amplitudes: Vec<[f64; 2]>,
    /// Index of initial dressed eigenstate when `initial_dressed_amplitudes` is empty (default `0`).
    #[serde(default)]
    pub initial_state: usize,
    /// Optional time step samples returned; when empty, returns final state only.
    #[serde(default)]
    pub n_sample_steps: usize,
}

impl Default for TimeEvolveRequest {
    fn default() -> Self {
        Self { duration_s: 20.0e-9, initial_dressed_amplitudes: Vec::new(), initial_state: 0, n_sample_steps: 1 }
    }
}

/// Output summary of Chebyshev unitary time propagation.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TimeEvolveReport {
    pub duration_s: f64,
    pub hilbert_dim: usize,
    pub max_chebyshev_order: usize,
    pub norm_drift: f64,
    /// Probabilities `|<psi_k | psi(T)>|^2` on the lowest solved dressed states `k`.
    pub final_dressed_probs: Vec<f64>,
    pub norm_history: Vec<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub weyl: Option<WeylGateAnalysis>,
}

/// Jurdjevic–Sussmann Lie-algebraic controllability certificate.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ControllabilityReport {
    pub hilbert_dim: usize,
    pub full_su_dim: usize,
    pub lie_algebra_dim: usize,
    pub is_fully_controllable: bool,
    pub closure_depth: usize,
}

/// Configuration for Krotov–Tannor monotonic pulse optimization.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct KrotovOptions {
    pub duration_s: f64,
    pub n_steps: usize,
    pub max_iters: usize,
    pub target_fidelity: f64,
    /// Krotov update penalty weight (larger = smaller conservative steps; automatically safeguards monotonicity).
    pub step_penalty: f64,
    #[serde(default = "default_krotov_n_states")]
    pub n_states: Option<usize>,
    /// Modes/operators used as control drives (`mode` indices). Defaults to `[0]`.
    #[serde(default = "default_krotov_modes")]
    pub control_modes: Vec<usize>,
    /// Initial state index (when `target_unitary_gate` is not set) and target state index.
    #[serde(default)]
    pub initial_state: usize,
    #[serde(default = "default_target_state")]
    pub target_state: usize,
    /// Optional 4x4 target two-qubit gate matrix entries `[row][col] = [re, im]` on lowest 4 computational states.
    #[serde(default)]
    pub target_gate_matrix: Option<Vec<Vec<[f64; 2]>>>,
}

fn default_krotov_n_states() -> Option<usize> {
    Some(6)
}
fn default_krotov_modes() -> Vec<usize> {
    vec![0]
}
fn default_target_state() -> usize {
    1
}

impl Default for KrotovOptions {
    fn default() -> Self {
        Self {
            duration_s: 20.0e-9,
            n_steps: 64,
            max_iters: 40,
            target_fidelity: 0.999,
            step_penalty: 0.05,
            n_states: Some(6),
            control_modes: vec![0],
            initial_state: 0,
            target_state: 1,
            target_gate_matrix: None,
        }
    }
}

/// Result of Krotov–Tannor optimal quantum control & Lie-algebra controllability audit.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct KrotovReport {
    pub duration_s: f64,
    pub n_steps: usize,
    pub n_controls: usize,
    pub iterations_run: usize,
    pub initial_fidelity: f64,
    pub final_fidelity: f64,
    pub is_monotonic: bool,
    pub fidelity_history: Vec<f64>,
    pub pulses_hz: Vec<Vec<f64>>,
    pub controllability: ControllabilityReport,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub weyl: Option<WeylGateAnalysis>,
}

/// Evaluates Bessel functions `J_0(alpha), J_1(alpha), ..., J_{n_max}(alpha)` to machine precision
/// via downward Miller recurrence and `J_0 + 2 sum_{m>=1} J_{2m} = 1` normalization.
pub fn bessel_j_series(alpha: f64, n_max: usize) -> Vec<f64> {
    let mut out = vec![0.0_f64; n_max + 1];
    if n_max == 0 && alpha == 0.0 {
        out[0] = 1.0;
        return out;
    }
    if alpha == 0.0 {
        out[0] = 1.0;
        return out;
    }
    let sign_neg = alpha < 0.0;
    let a = alpha.abs();
    let tail = (6.0 * a.max(1.0).sqrt() + 40.0).ceil() as usize;
    let mut m_top = n_max + tail.max(40);
    if !m_top.is_multiple_of(2) {
        m_top += 1;
    }

    let mut f_all = vec![0.0_f64; m_top + 2];
    f_all[m_top] = 1.0e-150;
    let mut k = m_top;
    while k >= 1 {
        let f_prev = (2.0 * (k as f64) / a) * f_all[k] - f_all[k + 1];
        f_all[k - 1] = f_prev;
        if f_prev.abs() > 1.0e150 {
            let inv = 1.0e-150;
            for v in &mut f_all[(k - 1)..=m_top] {
                *v *= inv;
            }
        }
        k -= 1;
    }

    let mut even_sum = 0.0_f64;
    for m in 1..=(m_top / 2) {
        even_sum += f_all[2 * m];
    }
    let norm = f_all[0] + 2.0 * even_sum;
    let inv_norm = if norm != 0.0 { 1.0 / norm } else { 0.0 };
    for (n, dst) in out.iter_mut().enumerate().take(n_max + 1) {
        let mut jn = f_all[n] * inv_norm;
        if sign_neg && n % 2 == 1 {
            jn = -jn;
        }
        *dst = jn;
    }
    out
}

/// Propagates `|psi0>` under `exp(-2*pi*i * op * dt_s)` matrix-free via Tal-Ezer–Kosloff (1984)
/// Chebyshev polynomial expansion on `[e_min_hz, e_max_hz]`. Returns `(psi_final, max_chebyshev_order)`.
pub fn chebyshev_propagate_op<O: LinearOperator<C64> + ?Sized>(
    op: &O,
    e_min_hz: f64,
    e_max_hz: f64,
    dt_s: f64,
    psi0: &[C64],
) -> Result<(Vec<C64>, usize), Error> {
    let dim = op.dim();
    if psi0.len() != dim || dim == 0 {
        return Err(Error::invalid("chebyshev_propagate_op state dimension mismatch"));
    }
    if !e_min_hz.is_finite() || !e_max_hz.is_finite() || !dt_s.is_finite() {
        return Err(Error::invalid("chebyshev_propagate_op received non-finite energy bounds or dt"));
    }
    if dt_s == 0.0 {
        return Ok((psi0.to_vec(), 0));
    }

    let e_lo = e_min_hz.min(e_max_hz);
    let e_hi = e_max_hz.max(e_min_hz);
    let e_avg = 0.5 * (e_hi + e_lo);
    let half_span = (0.5 * (e_hi - e_lo)).max(1.0);
    let inv_span = 1.0 / half_span;
    let alpha = 2.0 * PI * half_span * dt_s;
    let abs_alpha = alpha.abs();

    let n_max = ((1.30 * abs_alpha).ceil() as usize + 48).max(48);
    let bessel = bessel_j_series(abs_alpha, n_max);
    let mut k_eff = n_max;
    while k_eff > 4 && 2.0 * bessel[k_eff].abs() < 1.0e-15 {
        k_eff -= 1;
    }

    // Build scaled action w = H_scaled v = (op v - e_avg * v) / half_span
    let apply_scaled = |v: &[C64], out: &mut [C64]| {
        op.apply(v, out);
        for (y, &vi) in out.iter_mut().zip(v) {
            *y = (*y - vi.scale(e_avg)).scale(inv_span);
        }
    };

    // -i sign convention for e^{-i alpha x} = J_0(|alpha|) + 2 sum_{k>=1} (-i * sgn(alpha))^k J_k(|alpha|) T_k(x)
    let neg_i_pow = |k: usize| -> C64 {
        if alpha >= 0.0 {
            match k % 4 {
                0 => C64::new(1.0, 0.0),
                1 => C64::new(0.0, -1.0),
                2 => C64::new(-1.0, 0.0),
                _ => C64::new(0.0, 1.0),
            }
        } else {
            match k % 4 {
                0 => C64::new(1.0, 0.0),
                1 => C64::new(0.0, 1.0),
                2 => C64::new(-1.0, 0.0),
                _ => C64::new(0.0, -1.0),
            }
        }
    };

    let mut t_prev = psi0.to_vec();
    let mut acc: Vec<C64> = t_prev.iter().map(|&v| v.scale(bessel[0])).collect();
    if k_eff == 0 {
        let phase_avg = -2.0 * PI * e_avg * dt_s;
        let rot = C64::new(phase_avg.cos(), phase_avg.sin());
        for v in &mut acc {
            *v *= rot;
        }
        return Ok((acc, 0));
    }

    let mut t_cur = vec![C64::ZERO; dim];
    apply_scaled(&t_prev, &mut t_cur);
    let c1 = neg_i_pow(1).scale(2.0 * bessel[1]);
    for (dst, &tc) in acc.iter_mut().zip(&t_cur) {
        *dst += c1 * tc;
    }

    let mut t_next = vec![C64::ZERO; dim];
    let mut hv = vec![C64::ZERO; dim];
    for (k, &bk) in bessel.iter().enumerate().take(k_eff + 1).skip(2) {
        apply_scaled(&t_cur, &mut hv);
        for ((nxt, &hvi), &prv) in t_next.iter_mut().zip(&hv).zip(&t_prev) {
            *nxt = hvi.scale(2.0) - prv;
        }
        let ck = neg_i_pow(k).scale(2.0 * bk);
        for (dst, &tn) in acc.iter_mut().zip(&t_next) {
            *dst += ck * tn;
        }
        std::mem::swap(&mut t_prev, &mut t_cur);
        std::mem::swap(&mut t_cur, &mut t_next);
    }

    let phase_avg = -2.0 * PI * e_avg * dt_s;
    let rot = C64::new(phase_avg.cos(), phase_avg.sin());
    for v in &mut acc {
        *v *= rot;
    }
    Ok((acc, k_eff))
}

struct DenseHermOp<'a> {
    h: &'a Dense<C64>,
}

impl<'a> LinearOperator<C64> for DenseHermOp<'a> {
    fn dim(&self) -> usize {
        self.h.rows()
    }
    fn apply(&self, x: &[C64], y: &mut [C64]) {
        let n = self.h.rows();
        for (r, yr) in y.iter_mut().enumerate().take(n) {
            let mut acc = C64::ZERO;
            for (c, &xc) in x.iter().enumerate().take(n) {
                acc += self.h[(r, c)] * xc;
            }
            *yr = acc;
        }
    }
}

/// Propagates `|psi0>` under dense Hermitian `h_hz` (`exp(-2*pi*i * H * dt_s) |psi0>`) via Chebyshev.
pub fn chebyshev_propagate_dense(h_hz: &Dense<C64>, dt_s: f64, psi0: &[C64]) -> Result<(Vec<C64>, usize), Error> {
    let n = h_hz.rows();
    if n == 0 || h_hz.cols() != n || psi0.len() != n {
        return Err(Error::invalid("chebyshev_propagate_dense dimension mismatch"));
    }
    let mut e_min = f64::INFINITY;
    let mut e_max = f64::NEG_INFINITY;
    for r in 0..n {
        let diag = h_hz[(r, r)].re;
        let off: f64 = (0..n).filter(|&c| c != r).map(|c| h_hz[(r, c)].norm()).sum();
        e_min = e_min.min(diag - off);
        e_max = e_max.max(diag + off);
    }
    chebyshev_propagate_op(&DenseHermOp { h: h_hz }, e_min, e_max, dt_s, psi0)
}

/// Executes matrix-free Chebyshev unitary time propagation on the full `KronSumOperator` of `state`.
pub fn time_evolve_circuit(state: &CircuitHandleState, req: &TimeEvolveRequest) -> Result<TimeEvolveReport, Error> {
    if state.hd_root.is_some() {
        return Err(Error::invalid("time_evolve requires flat full-space eigenstates matching HamiltonianIr::d_tot"));
    }
    let d_tot = state.ir.d_tot;
    let n_vecs = state.solution.evecs.len();
    if n_vecs == 0 || state.solution.evecs[0].len() != d_tot {
        return Err(Error::invalid("solved handle lacks full-space eigenstates"));
    }
    if !req.duration_s.is_finite() || req.duration_s < 0.0 {
        return Err(Error::invalid("time_evolve duration_s must be finite and >= 0"));
    }

    let mut psi0 = vec![C64::ZERO; d_tot];
    if req.initial_dressed_amplitudes.is_empty() {
        if req.initial_state >= n_vecs {
            return Err(Error::invalid(format!(
                "initial_state {} >= solved eigenstate count {n_vecs}",
                req.initial_state
            )));
        }
        psi0 = state.solution.evecs[req.initial_state].clone();
    } else {
        let m = req.initial_dressed_amplitudes.len().min(n_vecs);
        for (k, &[re, im]) in req.initial_dressed_amplitudes.iter().take(m).enumerate() {
            let w = C64::new(re, im);
            for (dst, &vk) in psi0.iter_mut().zip(&state.solution.evecs[k]) {
                *dst += w * vk;
            }
        }
        let nrm = norm2(&psi0);
        if nrm <= 1.0e-30 {
            return Err(Error::invalid("initial_dressed_amplitudes has zero norm"));
        }
        let inv = 1.0 / nrm;
        for v in &mut psi0 {
            *v = v.scale(inv);
        }
    }

    let op = KronSumOperator::new(Arc::new(state.ir.clone()), 0.0);
    let b_off = op.off_diag_gershgorin_bound();
    let d_min = op.diag_hz.iter().copied().fold(f64::INFINITY, f64::min);
    let d_max = op.diag_hz.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let e_min = d_min - b_off;
    let e_max = d_max + b_off;

    let n_steps = req.n_sample_steps.max(1);
    let dt = req.duration_s / (n_steps as f64);
    let mut cur = psi0;
    let mut max_order = 0usize;
    let mut norm_history = Vec::with_capacity(n_steps + 1);
    norm_history.push(norm2(&cur));
    let mut norm_drift = 0.0_f64;

    for _ in 0..n_steps {
        let (next, ord) = chebyshev_propagate_op(&op, e_min, e_max, dt, &cur)?;
        let nrm = norm2(&next);
        norm_drift = norm_drift.max((nrm - 1.0).abs());
        norm_history.push(nrm);
        max_order = max_order.max(ord);
        cur = next;
    }

    let final_dressed_probs: Vec<f64> =
        state.solution.evecs.iter().map(|vk| dotc(vk, &cur).norm_sqr().clamp(0.0, 1.0)).collect();

    Ok(TimeEvolveReport {
        duration_s: req.duration_s,
        hilbert_dim: d_tot,
        max_chebyshev_order: max_order,
        norm_drift,
        final_dressed_probs,
        norm_history,
        weyl: None,
    })
}

fn traceless_skew_from_herm(h: &Dense<C64>) -> Dense<C64> {
    let d = h.rows();
    let mut tr = C64::ZERO;
    for i in 0..d {
        tr += h[(i, i)];
    }
    let avg = tr.scale(1.0 / (d.max(1) as f64));
    let mut out = Dense::zeros(d, d);
    for r in 0..d {
        for c in 0..d {
            let v = if r == c { h[(r, c)] - avg } else { h[(r, c)] };
            out[(r, c)] = C64::new(0.0, -1.0) * v;
        }
    }
    out
}

fn trace_inner(a: &Dense<C64>, b: &Dense<C64>) -> f64 {
    let n = a.rows();
    let mut acc = 0.0_f64;
    for r in 0..n {
        for c in 0..n {
            acc += (a[(r, c)].conj() * b[(r, c)]).re;
        }
    }
    acc
}

fn commutator_skew(a: &Dense<C64>, b: &Dense<C64>) -> Dense<C64> {
    let ab = a.matmul(b);
    let ba = b.matmul(a);
    let n = a.rows();
    Dense::from_fn(n, n, |r, c| ab[(r, c)] - ba[(r, c)])
}

/// Evaluates the Jurdjevic–Sussmann (1972) dynamical Lie-algebra rank controllability condition
/// on drift `h0` and control Hamiltonians `controls`.
pub fn check_controllability(h0: &Dense<C64>, controls: &[Dense<C64>], tol: f64) -> ControllabilityReport {
    let d = h0.rows();
    let full_su_dim = d * d - 1;
    let mut seeds = Vec::with_capacity(1 + controls.len());
    seeds.push(traceless_skew_from_herm(h0));
    for c in controls {
        seeds.push(traceless_skew_from_herm(c));
    }

    let nrm0: f64 = seeds.iter().map(|m| trace_inner(m, m).sqrt()).fold(1.0_f64, f64::max);
    let eff_tol = tol.max(1.0e-12) * nrm0.max(1.0);

    let mut basis: Vec<Dense<C64>> = Vec::new();
    let push_if_independent = |basis: &mut Vec<Dense<C64>>, cand: &Dense<C64>| -> bool {
        if basis.len() >= full_su_dim {
            return false;
        }
        let mut w = cand.clone();
        for _pass in 0..2 {
            for b in basis.iter() {
                let ov = trace_inner(b, &w);
                for r in 0..d {
                    for c in 0..d {
                        w[(r, c)] -= b[(r, c)].scale(ov);
                    }
                }
            }
        }
        let nrm = trace_inner(&w, &w).max(0.0).sqrt();
        if nrm > eff_tol {
            let inv = 1.0 / nrm;
            for r in 0..d {
                for c in 0..d {
                    w[(r, c)] = w[(r, c)].scale(inv);
                }
            }
            basis.push(w);
            true
        } else {
            false
        }
    };

    for s in &seeds {
        push_if_independent(&mut basis, s);
    }
    let mut depth = 0usize;
    let mut frontier_start = 0usize;
    while frontier_start < basis.len() && basis.len() < full_su_dim {
        let frontier_end = basis.len();
        depth += 1;
        for i in frontier_start..frontier_end {
            for j in 0..i {
                let comm = commutator_skew(&basis[i], &basis[j]);
                push_if_independent(&mut basis, &comm);
                if basis.len() >= full_su_dim {
                    break;
                }
            }
            if basis.len() >= full_su_dim {
                break;
            }
        }
        frontier_start = frontier_end;
    }

    let lie_algebra_dim = basis.len();
    ControllabilityReport {
        hilbert_dim: d,
        full_su_dim,
        lie_algebra_dim,
        is_fully_controllable: lie_algebra_dim == full_su_dim,
        closure_depth: depth,
    }
}

fn eval_bilinear_fidelity(
    h0: &Dense<C64>,
    controls: &[Dense<C64>],
    pulses: &[Vec<f64>],
    dt_s: f64,
    initial_states: &[Vec<C64>],
    target_states: &[Vec<C64>],
) -> (f64, Vec<Vec<Vec<C64>>>) {
    let d = h0.rows();
    let n_steps = pulses.first().map_or(0, Vec::len);
    let m_count = initial_states.len();
    let mut trajectories = vec![vec![Vec::new(); n_steps + 1]; m_count];
    for m in 0..m_count {
        trajectories[m][0] = initial_states[m].clone();
    }

    for step in 0..n_steps {
        let mut h_step = h0.clone();
        for (c_idx, hc) in controls.iter().enumerate() {
            let amp = pulses[c_idx][step];
            if amp != 0.0 {
                for r in 0..d {
                    for c in 0..d {
                        h_step[(r, c)] += hc[(r, c)].scale(amp);
                    }
                }
            }
        }
        let mut neg_i_h_dt = Dense::<C64>::zeros(d, d);
        let scale = -2.0 * PI * dt_s;
        for r in 0..d {
            for c in 0..d {
                neg_i_h_dt[(r, c)] = C64::new(0.0, scale) * h_step[(r, c)];
            }
        }
        let u_step = expm(&neg_i_h_dt);
        for traj in &mut trajectories {
            let psi = &traj[step];
            let mut next = vec![C64::ZERO; d];
            for (r, nr) in next.iter_mut().enumerate().take(d) {
                let mut acc = C64::ZERO;
                for (c, &pc) in psi.iter().enumerate().take(d) {
                    acc += u_step[(r, c)] * pc;
                }
                *nr = acc;
            }
            traj[step + 1] = next;
        }
    }

    let mut tau = C64::ZERO;
    for m in 0..m_count {
        tau += dotc(&target_states[m], &trajectories[m][n_steps]);
    }
    tau = tau.scale(1.0 / (m_count.max(1) as f64));
    (tau.norm_sqr().clamp(0.0, 1.0), trajectories)
}

/// Runs Krotov–Tannor (1983/1992/1999) monotonically convergent optimal quantum control
/// for bilinear Schrödinger dynamics `H(t) = H_0 + sum_c u_c(t) H_c` in Hz.
pub fn krotov_optimize_pulse(
    h0: &Dense<C64>,
    controls: &[Dense<C64>],
    initial_states: &[Vec<C64>],
    target_states: &[Vec<C64>],
    initial_pulses_hz: Option<&[Vec<f64>]>,
    opts: &KrotovOptions,
) -> Result<KrotovReport, Error> {
    let d = h0.rows();
    if d < 2 || h0.cols() != d {
        return Err(Error::invalid("krotov_optimize_pulse requires >= 2x2 square H_0"));
    }
    if controls.is_empty() || controls.iter().any(|h| h.rows() != d || h.cols() != d) {
        return Err(Error::invalid("krotov_optimize_pulse requires valid control Hamiltonians matching H_0"));
    }
    if initial_states.is_empty() || initial_states.len() != target_states.len() {
        return Err(Error::invalid("initial_states and target_states must be same non-empty length"));
    }
    if opts.n_steps < 4 || !opts.duration_s.is_finite() || opts.duration_s <= 0.0 {
        return Err(Error::invalid("Krotov requires n_steps >= 4 and positive finite duration_s"));
    }

    let controllability = check_controllability(h0, controls, 1.0e-11);
    let m_count = initial_states.len();
    let n_ctrl = controls.len();
    let dt = opts.duration_s / (opts.n_steps as f64);

    // Compute control operator scales so Krotov update step is well-conditioned even when ||H_c|| differs across controls
    let ctrl_scales: Vec<f64> = controls
        .iter()
        .map(|hc| (0..d).flat_map(|r| (0..d).map(move |c| hc[(r, c)].norm_sqr())).sum::<f64>().sqrt().max(1.0))
        .collect();
    let shape: Vec<f64> = (0..opts.n_steps)
        .map(|s| {
            let phase = PI * ((s as f64) + 0.5) / (opts.n_steps as f64);
            let sn = phase.sin();
            sn * sn
        })
        .collect();

    let mut pulses = if let Some(init) = initial_pulses_hz {
        if init.len() != n_ctrl || init.iter().any(|p| p.len() != opts.n_steps) {
            return Err(Error::invalid("initial_pulses_hz dimensions do not match (n_ctrl, n_steps)"));
        }
        init.to_vec()
    } else {
        // Small deterministic seed amplitude so gradient starts non-zero on exact resonance/off-diagonal
        let mut p0 = vec![vec![0.0_f64; opts.n_steps]; n_ctrl];
        let base_amp = (0.05 / opts.duration_s).max(1.0e5);
        for (c_idx, pulse) in p0.iter_mut().enumerate() {
            let f_res = (h0[(1, 1)].re - h0[(0, 0)].re).abs();
            for (step, slot) in pulse.iter_mut().enumerate() {
                let t = (step as f64 + 0.5) * dt;
                *slot = (base_amp / ctrl_scales[c_idx]) * shape[step] * (2.0 * PI * f_res * t).cos();
            }
        }
        p0
    };

    let (init_fid, mut traj) = eval_bilinear_fidelity(h0, controls, &pulses, dt, initial_states, target_states);
    let mut cur_fid = init_fid;
    let mut fidelity_history = vec![cur_fid];
    let mut penalty = opts.step_penalty.max(1.0e-4);
    let mut is_monotonic = true;
    let mut iters_run = 0usize;

    for _iter in 0..opts.max_iters {
        if cur_fid >= opts.target_fidelity {
            break;
        }
        iters_run += 1;

        // Backward costates |chi_m(t)> from T down to 0 using current pulses
        let mut tau = C64::ZERO;
        for m in 0..m_count {
            tau += dotc(&target_states[m], &traj[m][opts.n_steps]);
        }
        tau = tau.scale(1.0 / (m_count as f64));
        let mut chi_steps = vec![vec![Vec::new(); opts.n_steps + 1]; m_count];
        for m in 0..m_count {
            chi_steps[m][opts.n_steps] =
                target_states[m].iter().map(|&v| v * tau.scale(2.0 / (m_count as f64))).collect();
        }
        for step in (0..opts.n_steps).rev() {
            let mut h_step = h0.clone();
            for (c_idx, hc) in controls.iter().enumerate() {
                let amp = pulses[c_idx][step];
                for r in 0..d {
                    for c in 0..d {
                        h_step[(r, c)] += hc[(r, c)].scale(amp);
                    }
                }
            }
            let mut pos_i_h_dt = Dense::<C64>::zeros(d, d);
            for r in 0..d {
                for c in 0..d {
                    pos_i_h_dt[(r, c)] = C64::new(0.0, 2.0 * PI * dt) * h_step[(r, c)];
                }
            }
            let u_bwd = expm(&pos_i_h_dt);
            for chi_m in chi_steps.iter_mut().take(m_count) {
                let mut prev = vec![C64::ZERO; d];
                for (r, pr) in prev.iter_mut().enumerate().take(d) {
                    let mut acc = C64::ZERO;
                    for (c, &vc) in chi_m[step + 1].iter().enumerate().take(d) {
                        acc += u_bwd[(r, c)] * vc;
                    }
                    *pr = acc;
                }
                chi_m[step] = prev;
            }
        }

        // Sequential forward Krotov sweep with backtracking penalty check guaranteeing strict monotonicity
        let mut accepted = false;
        let mut local_pen = penalty;
        for _retry in 0..24 {
            let mut cand_pulses = pulses.clone();
            let mut psi_fwd: Vec<Vec<C64>> = initial_states.to_vec();

            for step in 0..opts.n_steps {
                let s_t = shape[step];
                let mut h_base = h0.clone();
                for (c_idx, hc) in controls.iter().enumerate() {
                    let amp = cand_pulses[c_idx][step];
                    for r in 0..d {
                        for c in 0..d {
                            h_base[(r, c)] += hc[(r, c)].scale(amp);
                        }
                    }
                }
                let a_k = Dense::from_fn(d, d, |r, c| C64::new(0.0, -2.0 * PI * dt) * h_base[(r, c)]);
                for (c_idx, hc) in controls.iter().enumerate() {
                    // Exact discrete-step Frechet derivative via 2d x 2d upper-triangular block expm
                    let mut block = Dense::<C64>::zeros(2 * d, 2 * d);
                    for r in 0..d {
                        for c in 0..d {
                            block[(r, c)] = a_k[(r, c)];
                            block[(d + r, d + c)] = a_k[(r, c)];
                            block[(r, d + c)] = C64::new(0.0, -2.0 * PI * dt) * hc[(r, c)];
                        }
                    }
                    let exp_b = expm(&block);
                    let mut grad = 0.0_f64;
                    for m in 0..m_count {
                        let mut du_psi = vec![C64::ZERO; d];
                        for (r, dr) in du_psi.iter_mut().enumerate().take(d) {
                            let mut acc = C64::ZERO;
                            for (col, &pv) in psi_fwd[m].iter().enumerate().take(d) {
                                acc += exp_b[(r, d + col)] * pv;
                            }
                            *dr = acc;
                        }
                        grad += dotc(&chi_steps[m][step + 1], &du_psi).re;
                    }
                    // Discretization-invariant update step scaled by dt * duration_s * ||H_c||^2
                    let denom = local_pen * dt * opts.duration_s * ctrl_scales[c_idx] * ctrl_scales[c_idx];
                    let du = s_t * grad / denom.max(1.0e-30);
                    cand_pulses[c_idx][step] += du;
                }

                let mut h_step = h0.clone();
                for (c_idx, hc) in controls.iter().enumerate() {
                    let amp = cand_pulses[c_idx][step];
                    for r in 0..d {
                        for c in 0..d {
                            h_step[(r, c)] += hc[(r, c)].scale(amp);
                        }
                    }
                }
                let mut neg_i_h_dt = Dense::<C64>::zeros(d, d);
                for r in 0..d {
                    for c in 0..d {
                        neg_i_h_dt[(r, c)] = C64::new(0.0, -2.0 * PI * dt) * h_step[(r, c)];
                    }
                }
                let u_fwd = expm(&neg_i_h_dt);
                for psi in &mut psi_fwd {
                    let mut next = vec![C64::ZERO; d];
                    for (r, nr) in next.iter_mut().enumerate().take(d) {
                        let mut acc = C64::ZERO;
                        for (c, &pc) in psi.iter().enumerate().take(d) {
                            acc += u_fwd[(r, c)] * pc;
                        }
                        *nr = acc;
                    }
                    *psi = next;
                }
            }

            let (cand_fid, cand_traj) =
                eval_bilinear_fidelity(h0, controls, &cand_pulses, dt, initial_states, target_states);
            if cand_fid >= cur_fid - 1.0e-12 {
                if cand_fid < cur_fid - 1.0e-12 {
                    is_monotonic = false;
                }
                pulses = cand_pulses;
                traj = cand_traj;
                cur_fid = cand_fid;
                penalty = (local_pen * 0.7).max(1.0e-5);
                fidelity_history.push(cur_fid);
                accepted = true;
                break;
            } else {
                local_pen *= 2.0;
            }
        }
        if !accepted {
            break;
        }
    }

    // Optional Weyl gate analysis if target_gate_matrix is a 4x4 two-qubit gate and initial_states span 4x4
    let weyl = if m_count == 4 && d >= 4 && opts.target_gate_matrix.is_some() {
        let mut u4 = [[C64::ZERO; 4]; 4];
        for col in 0..4 {
            for row in 0..4 {
                u4[row][col] = dotc(&target_states[row], &traj[col][opts.n_steps]);
            }
        }
        // Build realized 4x4 computational unitary from computational basis rows -> target or traj
        let u_dense = Dense::from_fn(4, 4, |row, col| traj[col][opts.n_steps][row]);
        let _ = u4;
        analyze_two_qubit_unitary(&u_dense).ok()
    } else {
        None
    };

    Ok(KrotovReport {
        duration_s: opts.duration_s,
        n_steps: opts.n_steps,
        n_controls: n_ctrl,
        iterations_run: iters_run,
        initial_fidelity: init_fid,
        final_fidelity: cur_fid,
        is_monotonic,
        fidelity_history,
        pulses_hz: pulses,
        controllability,
        weyl,
    })
}

/// Runs Krotov–Tannor optimal pulse synthesis on the truncated dressed eigenbasis of a solved circuit handle.
pub fn optimize_circuit_krotov(state: &CircuitHandleState, opts: &KrotovOptions) -> Result<KrotovReport, Error> {
    let n_avail = state.solution.evals_hz.len().min(state.solution.evecs.len());
    let d = opts.n_states.unwrap_or_else(|| n_avail.min(6));
    if d < 2 || d > n_avail {
        return Err(Error::invalid(format!("krotov_optimize requires 2 <= n_states <= {n_avail}, got {d}")));
    }
    let mut h0 = Dense::<C64>::zeros(d, d);
    for i in 0..d {
        h0[(i, i)] = C64::new(state.solution.evals_hz[i] - state.solution.evals_hz[0], 0.0);
    }

    let modes = if opts.control_modes.is_empty() { vec![0usize] } else { opts.control_modes.clone() };
    let mut controls = Vec::with_capacity(modes.len());
    for m in modes {
        let hc = crate::circuit::floquet::build_dimensionless_drive_operator(
            state,
            crate::circuit::effective::InspectOperatorKind::Charge,
            &crate::circuit::effective::InspectOperatorTarget::Mode(m),
            d,
        )?;
        controls.push(hc);
    }

    let (init_states, tgt_states) = if let Some(ref gate) = opts.target_gate_matrix {
        if d < 4 || gate.len() != 4 || gate.iter().any(|r| r.len() != 4) {
            return Err(Error::invalid("target_gate_matrix requires n_states >= 4 and a 4x4 matrix"));
        }
        let mut inits = Vec::with_capacity(4);
        let mut tgts = Vec::with_capacity(4);
        for col in 0..4 {
            let mut v0 = vec![C64::ZERO; d];
            v0[col] = C64::ONE;
            inits.push(v0);
            let mut vt = vec![C64::ZERO; d];
            for (row, gate_row) in gate.iter().enumerate() {
                let [re, im] = gate_row[col];
                vt[row] = C64::new(re, im);
            }
            tgts.push(vt);
        }
        (inits, tgts)
    } else {
        if opts.initial_state >= d || opts.target_state >= d {
            return Err(Error::invalid("initial_state / target_state out of range for n_states"));
        }
        let mut v0 = vec![C64::ZERO; d];
        v0[opts.initial_state] = C64::ONE;
        let mut vt = vec![C64::ZERO; d];
        vt[opts.target_state] = C64::ONE;
        (vec![v0], vec![vt])
    };

    krotov_optimize_pulse(&h0, &controls, &init_states, &tgt_states, None, opts)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chebyshev_propagator_matches_exact_expm_and_preserves_norm() {
        let d = 5;
        let mut h = Dense::<C64>::zeros(d, d);
        let f0 = 5.0e9_f64;
        let alpha = -250.0e6_f64;
        for i in 0..d {
            let fi = i as f64;
            h[(i, i)] = C64::new(f0 * fi + 0.5 * alpha * fi * (fi - 1.0), 0.0);
            if i + 1 < d {
                let g = 180.0e6 * ((i + 1) as f64).sqrt();
                h[(i, i + 1)] = C64::new(g, 0.2 * g);
                h[(i + 1, i)] = h[(i, i + 1)].conj();
            }
        }
        let dt = 7.5e-9_f64;
        let psi0 = vec![C64::new(0.6, 0.0), C64::new(0.0, 0.8), C64::ZERO, C64::ZERO, C64::ZERO];
        let (psi_cheb, ord) = chebyshev_propagate_dense(&h, dt, &psi0).unwrap();
        assert!(ord > 10);
        let neg_i_h_dt = Dense::from_fn(d, d, |r, c| h[(r, c)] * C64::new(0.0, -2.0 * PI * dt));
        let u_exact = expm(&neg_i_h_dt);
        let mut psi_exact = vec![C64::ZERO; d];
        for r in 0..d {
            psi_exact[r] = (0..d).map(|c| u_exact[(r, c)] * psi0[c]).sum();
        }
        let err: f64 = psi_cheb.iter().zip(&psi_exact).map(|(&a, &b)| (a - b).norm_sqr()).sum::<f64>().sqrt();
        assert!(err < 1.0e-12, "Chebyshev vs expm error = {err:e}");
        assert!((norm2(&psi_cheb) - 1.0).abs() < 1.0e-13);
    }

    #[test]
    fn jurdjevic_sussmann_controllability_distinguishes_su2_and_commuting_controls() {
        let mut sz = Dense::<C64>::zeros(2, 2);
        sz[(0, 0)] = C64::ONE;
        sz[(1, 1)] = C64::new(-1.0, 0.0);
        let mut sx = Dense::<C64>::zeros(2, 2);
        sx[(0, 1)] = C64::ONE;
        sx[(1, 0)] = C64::ONE;

        let ctrl_ok = check_controllability(&sz, &[sx], 1.0e-11);
        assert!(ctrl_ok.is_fully_controllable);
        assert_eq!(ctrl_ok.lie_algebra_dim, 3);

        let ctrl_no = check_controllability(&sz, &[sz.clone()], 1.0e-11);
        assert!(!ctrl_no.is_fully_controllable);
        assert_eq!(ctrl_no.lie_algebra_dim, 1);
    }

    #[test]
    fn krotov_pi_pulse_converges_monotonically_to_high_fidelity() {
        let d = 3;
        let mut h0 = Dense::<C64>::zeros(d, d);
        h0[(1, 1)] = C64::new(5.0e9, 0.0);
        h0[(2, 2)] = C64::new(9.75e9, 0.0);
        let mut hx = Dense::<C64>::zeros(d, d);
        hx[(0, 1)] = C64::ONE;
        hx[(1, 0)] = C64::ONE;
        let s2 = 2.0_f64.sqrt();
        hx[(1, 2)] = C64::new(s2, 0.0);
        hx[(2, 1)] = C64::new(s2, 0.0);

        let init = vec![vec![C64::ONE, C64::ZERO, C64::ZERO]];
        let tgt = vec![vec![C64::ZERO, C64::ONE, C64::ZERO]];
        let opts = KrotovOptions {
            duration_s: 15.0e-9,
            n_steps: 300,
            max_iters: 35,
            target_fidelity: 0.995,
            step_penalty: 0.04,
            ..Default::default()
        };
        let rep = krotov_optimize_pulse(&h0, &[hx], &init, &tgt, None, &opts).unwrap();
        assert!(rep.is_monotonic, "Krotov must be monotonic: {:?}", rep.fidelity_history);
        for w in rep.fidelity_history.windows(2) {
            assert!(w[1] >= w[0] - 1.0e-12);
        }
        assert!(rep.final_fidelity > 0.99, "expected Krotov |0>->|1> fidelity > 0.99, got {:.6}", rep.final_fidelity);
    }
}
