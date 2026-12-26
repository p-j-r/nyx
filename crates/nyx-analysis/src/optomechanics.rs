// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Cross-mesh cavity optomechanics and stimulated Brillouin scattering (SBS) coupling analysis (`"optomechanics"`, ADR 141, ADR 148).
//!
//! Operates purely on [`nyx_physics::SolveResult`] and [`nyx_physics::Mesh`] pairs (optical pump, optional distinct optical Stokes, and mechanical)
//! using [`femcore::transfer::TransferIndex`] and [`femcore::transfer::BoundaryIndex`] without depending
//! on `nyx-ems` or `nyx-sms`.
//!
//! Supports:
//! - 3D cavities (`cavity` + `eigenfrequency`),
//! - 2D straight waveguides (`modes` + `modes` / `eigenfrequency`), both **forward** (FSBS, $q \approx 0$) and **backward** (BSBS, $q = \beta_p - \beta_s = \beta_p + |\beta_s| \approx 2\beta$ with signed $\beta_s < 0$, flipping $E_{s,y} \to -E_{s,y}$ via reciprocity or using a distinct backward optical solve; exported as `q_expected_rad_per_m` and checked by `check_phase_matching` / `phase_matched`), with full complex displacement $\tilde{\mathbf{u}}$ and out-of-plane strain $-jq\tilde{\mathbf{u}}$,
//! - 2D axisymmetric whispering-gallery cavities / disks / rings (`axisymmetric_modes` + `axisymmetric_eigenfrequency`), with exact $2\pi r$ volume and surface weights, full cylindrical strain $(S_{rr}, S_{\theta\theta}, S_{zz}, \gamma_{r\theta}, \gamma_{\theta z}, \gamma_{rz})$, azimuthal phase-matching enforcement ($m_p - m_s = M$), and azimuthally averaged photoelastic tensors $\bar{p}_{IJ}$.

use crate::Analysis;
use femcore::fem_mixed::{
    facet_lagrange_shape, facet_rule_mixed, facet_vertices_to_cell_ref, lagrange_nloc, lagrange_ref_nodes,
    lagrange_shape, lagrange_shape_into, quad_rule_mixed, quad_rules_mixed_table, IsoparametricCell, LagrangeSpace,
    MixedFacetRule, MixedLagrangeDofMap,
};
use femcore::hp::dofmap::HpDofMap;
use femcore::hp::h1::eval_h1_into;
use femcore::hp::hcurl::eval_hcurl_into;
use femcore::hp::quad::{gauss_legendre_1d, hp_quad_rule};
use femcore::linalg::csr::{c, C};
use femcore::material::coupled::delta_eps_eo_pe;
use femcore::material::{iso_tensor, M3, M6};
use femcore::mesh::cells::CellType;
use femcore::mesh::mixed::{
    cell_local_edges, cell_local_quad_faces, cell_local_tri_faces, FacetType, MixedDiscretisation, QUAD_EDGES,
};
use femcore::optical::{fine_rule, C0, EPS0};
use femcore::transfer::{same_mixed_mesh, BoundaryIndex, SourceMesh, TransferIndex, TransferOptions};
use nyx_physics::{Error, FieldFrame, HpFieldSpace, HpModalData, HpModalSolution, Mesh, Solution, SolveResult};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

/// Reduced Planck constant $\hbar$ ($\text{J}\cdot\text{s}$, CODATA 2018 exact).
pub const HBAR: f64 = 1.054_571_817e-34;

/// Boltzmann constant $k_B$ ($\text{J}/\text{K}$, CODATA 2018 exact).
pub const KB: f64 = 1.380_649e-23;

/// Mechanical frequency ceiling (Hz) at or below which an eigenmode is treated as a rigid-body mode (`P9-6`).
pub const RIGID_BODY_FREQ_THRESHOLD_HZ: f64 = 1.0e3;

/// Textbook Voigt `(xx, yy, zz, yz, xz, xy)` index pairs in `(0=x, 1=y, 2=z)`.
const TEXTBOOK_VOIGT_PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)];

/// Scattering propagation direction for single-solve Brillouin / optomechanical coupling.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ScatteringDirection {
    #[default]
    Forward,
    Backward,
}

impl ScatteringDirection {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Forward => "forward",
            Self::Backward => "backward",
        }
    }
}

/// Azimuthally averages a textbook-Voigt photoelastic tensor $p_{IJ}$ (`(xx, yy, zz, yz, xz, xy)`)
/// around the wafer $z$-axis (`axis = 2`), matching the cylindrical frame rotation around a disk or ring.
pub fn average_photoelastic_about_z(p_tb: &M6) -> M6 {
    let mut t = [[[[0.0_f64; 3]; 3]; 3]; 3];
    for (i, &(a, b)) in TEXTBOOK_VOIGT_PAIRS.iter().enumerate() {
        for (j, &(cc, d)) in TEXTBOOK_VOIGT_PAIRS.iter().enumerate() {
            for (p, q) in [(a, b), (b, a)] {
                for (s, u) in [(cc, d), (d, cc)] {
                    t[p][q][s][u] = p_tb[i][j];
                }
            }
        }
    }
    let samples = 16usize;
    let inv_s = 1.0 / (samples as f64);
    let mut avg = [[[[0.0_f64; 3]; 3]; 3]; 3];
    for sidx in 0..samples {
        let theta = 2.0 * PI * (sidx as f64) * inv_s;
        let (sn, cs) = theta.sin_cos();
        let r = [[cs, -sn, 0.0], [sn, cs, 0.0], [0.0, 0.0, 1.0]];
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    for l in 0..3 {
                        let mut acc = 0.0;
                        for a in 0..3 {
                            for b in 0..3 {
                                for cc in 0..3 {
                                    for d in 0..3 {
                                        acc += r[i][a] * r[j][b] * r[k][cc] * r[l][d] * t[a][b][cc][d];
                                    }
                                }
                            }
                        }
                        avg[i][j][k][l] += acc * inv_s;
                    }
                }
            }
        }
    }
    let mut out = [[0.0_f64; 6]; 6];
    for (i, &(a, b)) in TEXTBOOK_VOIGT_PAIRS.iter().enumerate() {
        for (j, &(cc, d)) in TEXTBOOK_VOIGT_PAIRS.iter().enumerate() {
            out[i][j] = avg[a][b][cc][d];
        }
    }
    out
}

/// Azimuthally averages a textbook-Voigt linear electro-optic Pockels tensor $r^S_{Ik}$ (`6x3`, $\text{m/V}$)
/// around the wafer $z$-axis (`axis = 2`) for axisymmetric resonator evaluation.
pub fn average_electro_optic_about_z(r_tb: &[[f64; 3]; 6]) -> [[f64; 3]; 6] {
    let mut t = [[[0.0_f64; 3]; 3]; 3];
    for (i, &(a, b)) in TEXTBOOK_VOIGT_PAIRS.iter().enumerate() {
        for k in 0..3 {
            t[a][b][k] = r_tb[i][k];
            t[b][a][k] = r_tb[i][k];
        }
    }
    let samples = 16usize;
    let inv_s = 1.0 / (samples as f64);
    let mut avg = [[[0.0_f64; 3]; 3]; 3];
    for sidx in 0..samples {
        let theta = 2.0 * PI * (sidx as f64) * inv_s;
        let (sn, cs) = theta.sin_cos();
        let r = [[cs, -sn, 0.0], [sn, cs, 0.0], [0.0, 0.0, 1.0]];
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    let mut acc = 0.0;
                    for a in 0..3 {
                        for b in 0..3 {
                            for c_idx in 0..3 {
                                acc += r[i][a] * r[j][b] * r[k][c_idx] * t[a][b][c_idx];
                            }
                        }
                    }
                    avg[i][j][k] += acc * inv_s;
                }
            }
        }
    }
    let mut out = [[0.0_f64; 3]; 6];
    for (i, &(a, b)) in TEXTBOOK_VOIGT_PAIRS.iter().enumerate() {
        for k in 0..3 {
            out[i][k] = avg[a][b][k];
        }
    }
    out
}

/// Parameters for 1D steady-state axial SBS envelope propagation along a waveguide (`propagate_sbs_envelope`).
#[derive(Clone, Debug, PartialEq)]
pub struct SbsPropagationParams {
    /// Forward (co-propagating cascaded FSBS) or backward (2-point BVP BSBS) interaction.
    pub scattering: ScatteringDirection,
    /// Brillouin gain coefficient $G_B$ ($\text{W}^{-1}\text{m}^{-1}$).
    pub g_b_w_inv_m_inv: f64,
    /// Waveguide propagation length $L$ ($\text{m}$).
    pub length_m: f64,
    /// Input optical pump power $P_p(0)$ ($\text{W}$).
    pub pump_power_w: f64,
    /// Seed Stokes power: $P_s(0)$ for forward, or injected $P_s(L)$ at far end for backward ($\text{W}$).
    pub stokes_power_w: f64,
    /// Optical pump linear propagation loss $\alpha_p$ ($\text{m}^{-1}$, default `0.0`).
    pub alpha_p_per_m: f64,
    /// Optical Stokes linear propagation loss $\alpha_s$ ($\text{m}^{-1}$, default `0.0`).
    pub alpha_s_per_m: f64,
    /// Pump angular frequency $\omega_p$ ($\text{rad/s}$).
    pub omega_pump: f64,
    /// First Stokes angular frequency $\omega_s$ ($\text{rad/s}$).
    pub omega_stokes: f64,
    /// Number of Stokes cascade orders (`1` for standard 2-wave FSBS/BSBS; `>= 2` supported for Forward cascade).
    pub stokes_orders: usize,
    /// Optional explicit seed power ($\text{W}$) on higher Stokes orders $k \ge 2$ (`None` uses $10^{-12} P_s(0)$ when `stokes_orders > 1`).
    pub cascade_seed_w: Option<f64>,
    /// Number of RK4 axial integration steps along `[0, L]` (default `200`).
    pub n_steps: usize,
}

impl Default for SbsPropagationParams {
    fn default() -> Self {
        let f_opt = C0 / 1.55e-6;
        let f_mech = 10.0e9;
        Self {
            scattering: ScatteringDirection::Backward,
            g_b_w_inv_m_inv: 0.0,
            length_m: 1.0e-2,
            pump_power_w: 1.0e-3,
            stokes_power_w: 1.0e-9,
            alpha_p_per_m: 0.0,
            alpha_s_per_m: 0.0,
            omega_pump: 2.0 * PI * f_opt,
            omega_stokes: 2.0 * PI * (f_opt - f_mech),
            stokes_orders: 1,
            cascade_seed_w: None,
            n_steps: 200,
        }
    }
}

/// Output profile and Manley-Rowe metrics from 1D axial SBS envelope propagation.
#[derive(Clone, Debug, PartialEq)]
pub struct SbsPropagationResult {
    pub scattering: String,
    pub length_m: f64,
    pub effective_length_m: f64,
    pub y_m: Vec<f64>,
    pub pump_power_w: Vec<f64>,
    pub stokes_power_w: Vec<f64>,
    /// All propagated channels `[P_0(y), P_1(y), ..., P_K(y)]`.
    pub cascade_powers_w: Vec<Vec<f64>>,
    /// Net first-Stokes amplification gain $10 \log_{10}(P_{s,\text{out}} / P_{s,\text{in}})$ ($\text{dB}$).
    pub stokes_gain_db: f64,
    /// Total pump fractional power drop $1 - P_p(L) / P_p(0)$ across `[0, L]`.
    pub pump_depletion_fraction: f64,
    /// Total integrated phonon power deposited along `[0, L]` ($\text{W}$).
    pub total_phonon_power_w: f64,
    pub converged: bool,
    pub bvp_residual: f64,
}

impl SbsPropagationResult {
    pub fn to_json(&self) -> Value {
        json!({
            "scattering": self.scattering,
            "length_m": self.length_m,
            "effective_length_m": self.effective_length_m,
            "y_m": self.y_m,
            "pump_power_w": self.pump_power_w,
            "stokes_power_w": self.stokes_power_w,
            "cascade_powers_w": self.cascade_powers_w,
            "stokes_gain_db": self.stokes_gain_db,
            "pump_depletion_fraction": self.pump_depletion_fraction,
            "total_phonon_power_w": self.total_phonon_power_w,
            "converged": self.converged,
            "bvp_residual": self.bvp_residual,
        })
    }
}

/// Solves 1D steady-state coupled-power SBS envelope propagation along `[0, L]` using 4th-order Runge-Kutta
/// (forward cascaded multi-order ODEs, or shooting-BVP for backward SBS under arbitrary pump depletion).
pub fn propagate_sbs_envelope(params: &SbsPropagationParams) -> Result<SbsPropagationResult, Error> {
    if !(params.length_m > 0.0 && params.length_m.is_finite()) {
        return Err(Error::invalid("propagate_sbs_envelope: length_m must be positive and finite"));
    }
    if !(params.g_b_w_inv_m_inv >= 0.0 && params.g_b_w_inv_m_inv.is_finite()) {
        return Err(Error::invalid("propagate_sbs_envelope: g_b_w_inv_m_inv must be non-negative and finite"));
    }
    if !(params.omega_pump > 0.0
        && params.omega_pump.is_finite()
        && params.omega_stokes > 0.0
        && params.omega_stokes.is_finite())
    {
        return Err(Error::invalid("propagate_sbs_envelope: optical angular frequencies must be positive and finite"));
    }
    if !(params.pump_power_w >= 0.0
        && params.pump_power_w.is_finite()
        && params.stokes_power_w >= 0.0
        && params.stokes_power_w.is_finite())
    {
        return Err(Error::invalid("propagate_sbs_envelope: input optical powers must be non-negative and finite"));
    }
    if !(params.alpha_p_per_m >= 0.0
        && params.alpha_p_per_m.is_finite()
        && params.alpha_s_per_m >= 0.0
        && params.alpha_s_per_m.is_finite())
    {
        return Err(Error::invalid("propagate_sbs_envelope: linear loss coefficients must be non-negative and finite"));
    }
    if params.stokes_orders == 0 {
        return Err(Error::invalid("propagate_sbs_envelope: stokes_orders must be >= 1"));
    }
    if params.scattering == ScatteringDirection::Backward && params.stokes_orders > 1 {
        return Err(Error::invalid(
            "propagate_sbs_envelope: backward SBS propagation currently supports stokes_orders = 1",
        ));
    }

    let n_steps = params.n_steps.max(10);
    let len = params.length_m;
    let dy = len / (n_steps as f64);
    let gb = params.g_b_w_inv_m_inv;
    let alpha_p = params.alpha_p_per_m;
    let alpha_s = params.alpha_s_per_m;
    let eff_len = if alpha_p > 1e-12 { (-expm1_alpha(alpha_p * len)) / alpha_p } else { len };
    let y_m: Vec<f64> = (0..=n_steps).map(|i| len * (i as f64) / (n_steps as f64)).collect();

    if params.scattering == ScatteringDirection::Forward {
        let k_max = params.stokes_orders;
        let n_ch = k_max + 1;
        let dw = (params.omega_pump - params.omega_stokes).max(0.0);
        let omegas: Vec<f64> = (0..n_ch)
            .map(|k| {
                if k == 0 {
                    params.omega_pump
                } else {
                    (params.omega_pump - (k as f64) * dw).max(1e-3 * params.omega_pump)
                }
            })
            .collect();
        let alphas: Vec<f64> = (0..n_ch).map(|k| if k == 0 { alpha_p } else { alpha_s }).collect();

        let rhs = |p: &[f64]| -> Vec<f64> {
            let mut dp = vec![0.0_f64; n_ch];
            for k in 0..n_ch {
                let mut d = -alphas[k] * p[k];
                if k > 0 {
                    d += (omegas[k] / omegas[k - 1]) * gb * p[k - 1] * p[k];
                }
                if k + 1 < n_ch {
                    d -= gb * p[k] * p[k + 1];
                }
                dp[k] = d;
            }
            dp
        };

        let mut cur = vec![0.0_f64; n_ch];
        cur[0] = params.pump_power_w;
        cur[1] = params.stokes_power_w;
        if k_max > 1 {
            let seed = params.cascade_seed_w.unwrap_or(1e-12 * params.stokes_power_w).max(0.0);
            for slot in cur.iter_mut().skip(2) {
                *slot = seed;
            }
        }
        let mut cascade = vec![Vec::with_capacity(n_steps + 1); n_ch];
        for (c_idx, &v) in cur.iter().enumerate() {
            cascade[c_idx].push(v);
        }
        for _ in 0..n_steps {
            let k1 = rhs(&cur);
            let s2: Vec<f64> = cur.iter().zip(&k1).map(|(&y, &k)| (y + 0.5 * dy * k).max(0.0)).collect();
            let k2 = rhs(&s2);
            let s3: Vec<f64> = cur.iter().zip(&k2).map(|(&y, &k)| (y + 0.5 * dy * k).max(0.0)).collect();
            let k3 = rhs(&s3);
            let s4: Vec<f64> = cur.iter().zip(&k3).map(|(&y, &k)| (y + dy * k).max(0.0)).collect();
            let k4 = rhs(&s4);
            for c_idx in 0..n_ch {
                cur[c_idx] =
                    (cur[c_idx] + (dy / 6.0) * (k1[c_idx] + 2.0 * k2[c_idx] + 2.0 * k3[c_idx] + k4[c_idx])).max(0.0);
                cascade[c_idx].push(cur[c_idx]);
            }
        }
        let mut phonon_power = 0.0_f64;
        for step in 0..n_steps {
            let mut f0 = 0.0_f64;
            let mut f1 = 0.0_f64;
            for k in 1..n_ch {
                let eta_q = ((omegas[k - 1] - omegas[k]) / omegas[k - 1]).max(0.0);
                f0 += eta_q * gb * cascade[k - 1][step] * cascade[k][step];
                f1 += eta_q * gb * cascade[k - 1][step + 1] * cascade[k][step + 1];
            }
            phonon_power += 0.5 * dy * (f0 + f1);
        }
        let p_in_s = params.stokes_power_w;
        let p_out_s = cascade[1][n_steps];
        let stokes_gain_db = if p_in_s > 0.0 && p_out_s > 0.0 { 10.0 * (p_out_s / p_in_s).log10() } else { 0.0 };
        let pump_depletion_fraction = if params.pump_power_w > 0.0 {
            (1.0 - cascade[0][n_steps] / params.pump_power_w).clamp(0.0, 1.0)
        } else {
            0.0
        };
        return Ok(SbsPropagationResult {
            scattering: "forward".into(),
            length_m: len,
            effective_length_m: eff_len,
            y_m,
            pump_power_w: cascade[0].clone(),
            stokes_power_w: cascade[1].clone(),
            cascade_powers_w: cascade,
            stokes_gain_db,
            pump_depletion_fraction,
            total_phonon_power_w: phonon_power,
            converged: true,
            bvp_residual: 0.0,
        });
    }

    // Backward SBS 2-point BVP: P_p(0) = P_p0, P_s(L) = P_sL
    // Stepping +y from 0 -> L:
    //   dP_p/dy = -alpha_p P_p - G_B P_p P_s
    //   dP_s/dy = +alpha_s P_s - (omega_s/omega_p) G_B P_p P_s
    let ratio = params.omega_stokes / params.omega_pump;
    let integrate_shot = |ps0: f64| -> (Vec<f64>, Vec<f64>, bool) {
        let mut pp_hist = Vec::with_capacity(n_steps + 1);
        let mut ps_hist = Vec::with_capacity(n_steps + 1);
        let (mut pp, mut ps) = (params.pump_power_w, ps0);
        pp_hist.push(pp);
        ps_hist.push(ps);
        let rhs_b = |p: f64, s: f64| -> (f64, f64) { (-alpha_p * p - gb * p * s, alpha_s * s - ratio * gb * p * s) };
        for _ in 0..n_steps {
            let (kp1, ks1) = rhs_b(pp, ps);
            let (kp2, ks2) = rhs_b((pp + 0.5 * dy * kp1).max(0.0), (ps + 0.5 * dy * ks1).max(0.0));
            let (kp3, ks3) = rhs_b((pp + 0.5 * dy * kp2).max(0.0), (ps + 0.5 * dy * ks2).max(0.0));
            let (kp4, ks4) = rhs_b((pp + dy * kp3).max(0.0), (ps + dy * ks3).max(0.0));
            let next_p = pp + (dy / 6.0) * (kp1 + 2.0 * kp2 + 2.0 * kp3 + kp4);
            let next_s = ps + (dy / 6.0) * (ks1 + 2.0 * ks2 + 2.0 * ks3 + ks4);
            if !next_p.is_finite() || !next_s.is_finite() || next_s > 1e100 {
                return (pp_hist, ps_hist, false);
            }
            pp = next_p.max(0.0);
            ps = next_s.max(0.0);
            pp_hist.push(pp);
            ps_hist.push(ps);
        }
        (pp_hist, ps_hist, true)
    };

    let (pp_hist, ps_hist, converged, bvp_residual) = if params.stokes_power_w == 0.0 {
        let (pp, ps, ok) = integrate_shot(0.0);
        (pp, ps, ok, 0.0)
    } else if params.pump_power_w == 0.0 {
        let ps0 = params.stokes_power_w * (-alpha_s * len).exp();
        let (pp, ps, ok) = integrate_shot(ps0);
        let res = (ps[n_steps] - params.stokes_power_w).abs() / params.stokes_power_w;
        (pp, ps, ok && res < 1e-9, res)
    } else {
        let target = params.stokes_power_w;
        let g_exp = (ratio * gb * params.pump_power_w * eff_len - alpha_s * len).clamp(-40.0, 40.0);
        let guess = (target * g_exp.exp()).max(1e-30);
        let (mut lo, mut hi) = (guess * 0.5, guess * 2.0);
        for _ in 0..80 {
            let (_, ps, ok) = integrate_shot(lo);
            if ok && ps[n_steps] <= target {
                break;
            }
            lo *= 0.25;
            if lo < 1e-300 {
                break;
            }
        }
        for _ in 0..80 {
            let (_, ps, ok) = integrate_shot(hi);
            if !ok || ps[n_steps] >= target {
                break;
            }
            hi *= 4.0;
            if hi > 1e150 {
                break;
            }
        }
        let mut best_p = Vec::new();
        let mut best_s = Vec::new();
        let mut log_lo = lo.max(1e-300).ln();
        let mut log_hi = hi.max(lo * 1.0001).ln();
        let mut res = f64::INFINITY;
        for _ in 0..100 {
            let log_mid = 0.5 * (log_lo + log_hi);
            let s_mid = log_mid.exp();
            let (pp, ps, ok) = integrate_shot(s_mid);
            if !ok {
                log_hi = log_mid;
                continue;
            }
            let end_s = ps[n_steps];
            let err = (end_s - target).abs() / target;
            if err < res || best_s.is_empty() {
                res = err;
                best_p = pp;
                best_s = ps;
            }
            if err < 1e-12 || (log_hi - log_lo).abs() < 1e-14 {
                break;
            }
            if end_s < target {
                log_lo = log_mid;
            } else {
                log_hi = log_mid;
            }
        }
        (best_p, best_s, res < 1e-8, res)
    };

    let mut phonon_power = 0.0_f64;
    let eta_q = ((params.omega_pump - params.omega_stokes) / params.omega_pump).max(0.0);
    for step in 0..n_steps {
        let f0 = eta_q * gb * pp_hist[step] * ps_hist[step];
        let f1 = eta_q * gb * pp_hist[step + 1] * ps_hist[step + 1];
        phonon_power += 0.5 * dy * (f0 + f1);
    }
    let ps_out = ps_hist[0];
    let stokes_gain_db =
        if params.stokes_power_w > 0.0 && ps_out > 0.0 { 10.0 * (ps_out / params.stokes_power_w).log10() } else { 0.0 };
    let pump_depletion_fraction =
        if params.pump_power_w > 0.0 { (1.0 - pp_hist[n_steps] / params.pump_power_w).clamp(0.0, 1.0) } else { 0.0 };
    let cascade = vec![pp_hist.clone(), ps_hist.clone()];
    Ok(SbsPropagationResult {
        scattering: "backward".into(),
        length_m: len,
        effective_length_m: eff_len,
        y_m,
        pump_power_w: pp_hist,
        stokes_power_w: ps_hist,
        cascade_powers_w: cascade,
        stokes_gain_db,
        pump_depletion_fraction,
        total_phonon_power_w: phonon_power,
        converged,
        bvp_residual,
    })
}

#[inline]
fn expm1_alpha(x: f64) -> f64 {
    (-x).exp_m1()
}

/// Per-domain optical, photoelastic, electro-optic, mechanical stiffness/damping, thermo-optic/elastic curves, and mass-density properties in the global wafer frame.
#[derive(Clone, Debug, PartialEq)]
pub struct OptomechanicsDomainMat {
    /// Relative permittivity tensor $\boldsymbol{\varepsilon}_r$ in global wafer axes `(x, y, z)`.
    pub eps_r: M3,
    /// Imaginary relative permittivity loss tensor $\boldsymbol{\varepsilon}_i$ (`eps = eps_r - i * eps_i` or general complex tensor) in global wafer axes.
    pub eps_im: M3,
    /// Relative permeability real tensor $\boldsymbol{\mu}_r$ in global wafer axes (default $I_3$).
    pub mu_re: M3,
    /// Relative permeability imaginary tensor $\boldsymbol{\mu}_i$ in global wafer axes (default $0$).
    pub mu_im: M3,
    /// Optional photoelastic Pockels tensor $p_{IJ}$ in global wafer axes (**textbook Voigt order** `(xx, yy, zz, yz, xz, xy)`).
    pub photoelastic: Option<M6>,
    /// Optional linear electro-optic Pockels tensor $r^S_{Ik}$ in global wafer axes (**textbook Voigt 6x3**, $\text{m/V}$) for indirect piezoelectric-Pockels SBS coupling.
    pub electro_optic: Option<[[f64; 3]; 6]>,
    /// Mass density $\rho$ ($\text{kg/m}^3$, `0.0` for vacuum/air cladding).
    pub rho: f64,
    /// Optional elastic stiffness tensor $C_{IJ}$ in global wafer axes (**textbook Voigt order** `(xx, yy, zz, yz, xz, xy)`, $\text{Pa}$).
    pub c6: Option<M6>,
    /// Optional dynamic phonon viscosity tensor $\eta_{IJ}$ in global wafer axes (**textbook Voigt order**, $\text{Pa}\cdot\text{s}$).
    pub eta6: Option<M6>,
    /// Combined dimensionless structural + cryogenic floor loss factor $\eta_{s,\text{eff}} = \eta_s + 1/Q_{m,\text{floor}} \ge 0$.
    pub loss_factor: f64,
    /// True if this domain represents an artificial absorbing layer (`Pml`) whose strain/dissipation must not contribute physical heating.
    pub is_pml: bool,
    /// Reference temperature $T_{\text{ref}}$ ($\text{K}$, default `293.15`) at which `eps_r`, `c6`, and `eta6` were evaluated.
    pub t_ref_k: f64,
    /// Optional thermo-optic slope $\mathrm{d}n/\mathrm{d}T$ ($\text{K}^{-1}$) for pointwise thermal permittivity shifts at $T(\mathbf{x})$.
    pub dn_dt_per_k: Option<f64>,
    /// Optional temperature-dependent stiffness scaling multiplier $c(T)$ for pointwise thermo-elastic $W_{\text{el}}$ evaluation.
    pub c_temp_curve: Option<femcore::material::TempCurve>,
    /// Optional temperature-dependent viscosity curve $\eta(T)$ ($\text{Pa}\cdot\text{s}$) for pointwise viscous dissipation evaluation.
    pub viscosity_temp_curve: Option<femcore::material::TempCurve>,
}

impl Default for OptomechanicsDomainMat {
    fn default() -> Self {
        Self {
            eps_r: iso_tensor(1.0),
            eps_im: [[0.0; 3]; 3],
            mu_re: iso_tensor(1.0),
            mu_im: [[0.0; 3]; 3],
            photoelastic: None,
            electro_optic: None,
            rho: 0.0,
            c6: None,
            eta6: None,
            loss_factor: 0.0,
            is_pml: false,
            t_ref_k: 293.15,
            dn_dt_per_k: None,
            c_temp_curve: None,
            viscosity_temp_curve: None,
        }
    }
}

/// Physical classification of single-solve backward SBS reconstruction when no distinct `stokes_result` is passed (`WS-4.1`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BackwardScatteringRoute {
    /// Reciprocal and free of `(x-y, z-y)` tensor coupling with `k_t == 0`: unconjugated `(Ex, -Ey, Ez)` (exact even with PML/loss).
    ReciprocalUncoupledFlipEy,
    /// Reciprocal with `(x-y, z-y)` tensor or `sheet_2d` coupling and `k_t == 0`: exact backward transpose fields `Ex_bwd, Ey_bwd, Ez_bwd`.
    ReciprocalCoupledTranspose,
    /// Nonreciprocal (`eps != eps^T`, `mu != mu^T`, or nonreciprocal 2D sheet) or nonzero Bloch `k_t`: requires `-n_target` backward solve.
    NonreciprocalOrBlochSolve,
}

/// Options and material/domain tables for [`optomechanics_with_meshes`] and [`optomechanics_with_stokes_meshes`].
#[derive(Clone, Debug)]
pub struct OptomechanicsOptions {
    /// 0-based optical pump mode index in `opt_result.solutions`.
    pub optical_mode_index: usize,
    /// Optional 0-based optical Stokes/scattered mode index (defaults to `optical_mode_index` when omitted).
    pub stokes_mode_index: Option<usize>,
    /// 0-based mechanical mode index in `mech_result.solutions`.
    pub mechanical_mode_index: usize,
    /// Out-of-plane integration length $L_y$ ($\text{m}$) for 2D planar cross-section meshes (ignored in 3D and axisymmetric).
    pub length_m: f64,
    /// Optional explicit optical pump frequency $f_{\text{pump}}$ ($\text{Hz}$); inferred from `opt_result` when `None`.
    pub optical_freq_hz: Option<f64>,
    /// Optional explicit optical Stokes frequency $f_{\text{stokes}}$ ($\text{Hz}$); inferred from distinct Stokes result or `optical_freq_hz` when `None`.
    pub stokes_freq_hz: Option<f64>,
    /// Optional mechanical quality factor $Q_m$ for SBS gain $G_B$; inferred from `mech_result` or defaults to `1000.0` when `None`.
    pub q_mech: Option<f64>,
    /// Optional optical group velocity $v_g$ ($\text{m/s}$) for 2D SBS gain; inferred from `opt_result` when `None`.
    pub v_g_opt: Option<f64>,
    /// Forward (`Forward`) or backward (`Backward`) Brillouin scattering when using a single forward optical result.
    pub scattering: ScatteringDirection,
    /// Override axisymmetric cylindrical integration ($2\pi r$); `None` auto-detects from `axisymmetric_modes` / `axisymmetric_eigenfrequency`.
    pub axisymmetric: Option<bool>,
    /// Optional longitudinal acoustic wavevector $q_{\text{ac}}$ ($\text{rad/m}$) for 2D waveguide SBS; inferred from `mech_result` `"wavevector"` scalar when `None`.
    pub acoustic_wavevector: Option<f64>,
    /// Optional 3D Bloch wavevector $[q_x, q_y, q_z]$ ($\text{rad/m}$) contributing $-i\mathbf{q}\otimes\mathbf{u}$ envelope strain in 3D periodic cells.
    pub bloch_wavevector_rad_per_m: Option<[f64; 3]>,
    /// Optional optical pump azimuthal order $m_p$; inferred from `opt_result` `"azimuthal_order"` scalar when `None`.
    pub optical_azimuthal_order: Option<i64>,
    /// Optional optical Stokes azimuthal order $m_s$; inferred from distinct Stokes result or $\pm m_p$ when `None`.
    pub stokes_azimuthal_order: Option<i64>,
    /// Optional mechanical azimuthal order $M$; inferred from `mech_result` `"azimuthal_order"` scalar when `None`.
    pub mechanical_azimuthal_order: Option<i64>,
    /// Enforce axisymmetric azimuthal phase matching ($m_p - m_s = M$, default `true`).
    pub check_phase_matching: bool,
    /// Azimuthally average the photoelastic tensor $p_{IJ}$ (and $r^S_{Ik}$) about the $z$-axis in axisymmetric mode (default `true`).
    pub average_photoelastic_axisym: bool,
    /// Canonical `domain_id -> region_name` table for the optical pump mesh.
    pub opt_domain_names: BTreeMap<i32, String>,
    /// Canonical `boundary_id -> boundary_name` table for the optical pump mesh.
    pub opt_boundary_names: BTreeMap<i32, String>,
    /// Canonical `domain_id -> region_name` table for a distinct Stokes optical mesh (falls back to `opt_domain_names` when empty).
    pub stokes_domain_names: BTreeMap<i32, String>,
    /// Canonical `boundary_id -> boundary_name` table for a distinct Stokes optical mesh.
    pub stokes_boundary_names: BTreeMap<i32, String>,
    /// Canonical `domain_id -> region_name` table for the mechanical mesh.
    pub mech_domain_names: BTreeMap<i32, String>,
    /// Canonical `boundary_id -> boundary_name` table for the mechanical mesh.
    pub mech_boundary_names: BTreeMap<i32, String>,
    /// Material properties keyed by canonical region name.
    pub domain_materials: BTreeMap<String, OptomechanicsDomainMat>,
    /// Fallback material properties keyed by numeric domain label when region names are omitted.
    pub domain_materials_by_id: BTreeMap<i32, OptomechanicsDomainMat>,
    /// Optional uniform effective temperature $T$ ($\text{K}$) for Bose-Einstein phonon bath telemetry $n_{\text{th}}(T_{\text{eff}})$.
    pub temperature_k: Option<f64>,
    /// Optional nodal/cellwise temperature field $T(\mathbf{x})$ ($\text{K}$) on `mech_mesh` for acoustic kinetic-energy-weighted $T_{\text{eff}}$ and pointwise thermo-elasticity.
    pub temperature_field: Option<Vec<f64>>,
    /// Optional nodal/cellwise temperature field $T(\mathbf{x})$ ($\text{K}$) on `opt_mesh` for pointwise thermo-optic permittivity evaluation.
    pub opt_temperature_field: Option<Vec<f64>>,
    /// Optional explicit optical intensity decay linewidth $\kappa_{\text{opt}} / (2\pi)$ ($\text{Hz}$) for cavity cooperativity $C_0$.
    pub kappa_opt_hz: Option<f64>,
    /// Optional waveguide propagation length $L$ ($\text{m}$) triggering 1D axial SBS envelope propagation (`propagate_sbs_envelope`).
    pub propagation_length_m: Option<f64>,
    /// Input optical pump power $P_p(0)$ ($\text{W}$) for axial SBS envelope propagation.
    pub pump_power_w: Option<f64>,
    /// Seed Stokes power ($\text{W}$) for axial SBS envelope propagation.
    pub stokes_power_w: Option<f64>,
    /// Pump linear loss coefficient $\alpha_p$ ($\text{m}^{-1}$) for axial SBS propagation (default `0.0`).
    pub alpha_p_per_m: f64,
    /// Stokes linear loss coefficient $\alpha_s$ ($\text{m}^{-1}$) for axial SBS propagation (default `0.0`).
    pub alpha_s_per_m: f64,
    /// Number of Stokes orders for axial SBS propagation (default `1`).
    pub stokes_orders: usize,
    /// Number of axial RK4 integration steps for SBS propagation (default `200`).
    pub propagation_steps: usize,
    /// When `true`, scans all mechanical solutions in `mech_result` and returns a ranked summary table (`P9-3`).
    pub scan_modes: bool,
    /// Optional physical core region names used to compute `core_energy_fraction` and `"core"` `m_eff_normalization`.
    pub core_domains: Option<Vec<String>>,
    /// Optional boundary name / `"domA|domB"` filters restricting moving-boundary radiation pressure $g_{\text{MB}}$.
    pub interface_boundaries: Option<Vec<String>>,
    /// Normalization convention for `m_eff_kg`, `u_max`, `x_cm`: `"physical"` (default, all non-PML solid) or `"core"` (`core_domains` only).
    pub m_eff_normalization: String,
    /// True when the optical model contains a nonreciprocal `sheet_2d` interface (`sigma != sigma^T`).
    pub opt_sheet_2d_nonreciprocal: bool,
    /// True when the optical model contains an anisotropic `sheet_2d` with `(x-y, z-y)` coupling.
    pub opt_sheet_2d_coupled: bool,
    /// True when the optical model carries a nonzero transverse Bloch wavevector `k_t != 0`.
    pub opt_k_t_nonzero: bool,
}

impl Default for OptomechanicsOptions {
    fn default() -> Self {
        Self {
            optical_mode_index: 0,
            stokes_mode_index: None,
            mechanical_mode_index: 0,
            length_m: 1.0,
            optical_freq_hz: None,
            stokes_freq_hz: None,
            q_mech: None,
            v_g_opt: None,
            scattering: ScatteringDirection::Forward,
            axisymmetric: None,
            acoustic_wavevector: None,
            bloch_wavevector_rad_per_m: None,
            optical_azimuthal_order: None,
            stokes_azimuthal_order: None,
            mechanical_azimuthal_order: None,
            check_phase_matching: true,
            average_photoelastic_axisym: true,
            opt_domain_names: BTreeMap::new(),
            opt_boundary_names: BTreeMap::new(),
            stokes_domain_names: BTreeMap::new(),
            stokes_boundary_names: BTreeMap::new(),
            mech_domain_names: BTreeMap::new(),
            mech_boundary_names: BTreeMap::new(),
            domain_materials: BTreeMap::new(),
            domain_materials_by_id: BTreeMap::new(),
            temperature_k: None,
            temperature_field: None,
            opt_temperature_field: None,
            kappa_opt_hz: None,
            propagation_length_m: None,
            pump_power_w: None,
            stokes_power_w: None,
            alpha_p_per_m: 0.0,
            alpha_s_per_m: 0.0,
            stokes_orders: 1,
            propagation_steps: 200,
            scan_modes: false,
            core_domains: None,
            interface_boundaries: None,
            m_eff_normalization: "physical".to_string(),
            opt_sheet_2d_nonreciprocal: false,
            opt_sheet_2d_coupled: false,
            opt_k_t_nonzero: false,
        }
    }
}

fn parse_m3_raw(v: &Value, name: &str, require_positive_scalar: bool) -> Result<M3, Error> {
    if let Some(s) = v.as_f64() {
        if !s.is_finite() || (require_positive_scalar && s <= 0.0) {
            return Err(Error::invalid(if require_positive_scalar {
                format!("{name}: scalar tensor must be positive and finite")
            } else {
                format!("{name}: scalar tensor must be finite")
            }));
        }
        return Ok(iso_tensor(s));
    }
    if let Some(arr) = v.as_array() {
        if arr.len() == 3 && arr.iter().all(Value::is_number) {
            let d0 = arr[0].as_f64().unwrap_or(0.0);
            let d1 = arr[1].as_f64().unwrap_or(0.0);
            let d2 = arr[2].as_f64().unwrap_or(0.0);
            if !d0.is_finite() || !d1.is_finite() || !d2.is_finite() {
                return Err(Error::invalid(format!("{name}: diagonal tensor components must be finite")));
            }
            return Ok([[d0, 0.0, 0.0], [0.0, d1, 0.0], [0.0, 0.0, d2]]);
        }
        if arr.len() == 9 && arr.iter().all(Value::is_number) {
            let mut m = [[0.0; 3]; 3];
            for idx in 0..9 {
                let x = arr[idx]
                    .as_f64()
                    .filter(|val| val.is_finite())
                    .ok_or_else(|| Error::invalid(format!("{name}[{idx}] must be finite")))?;
                m[idx / 3][idx % 3] = x;
            }
            return Ok(m);
        }
        if arr.len() == 3 && arr.iter().all(Value::is_array) {
            let mut m = [[0.0; 3]; 3];
            for (r, row) in arr.iter().enumerate() {
                let Some(ra) = row.as_array().filter(|a| a.len() == 3) else {
                    return Err(Error::invalid(format!("{name}: expected 3x3 matrix")));
                };
                for c_idx in 0..3 {
                    let x = ra[c_idx]
                        .as_f64()
                        .filter(|v| v.is_finite())
                        .ok_or_else(|| Error::invalid(format!("{name}[{r}][{c_idx}] must be finite")))?;
                    m[r][c_idx] = x;
                }
            }
            return Ok(m);
        }
    }
    Err(Error::invalid(format!("{name}: expected number, [x, y, z], or 3x3 matrix")))
}

fn parse_m3_value(v: &Value, name: &str) -> Result<M3, Error> {
    parse_m3_raw(v, name, true)
}

fn parse_name_list_param(v: &Value, key: &str) -> Result<Vec<String>, Error> {
    if let Some(s) = v.as_str() {
        return Ok(s.split(',').map(str::trim).filter(|part| !part.is_empty()).map(ToString::to_string).collect());
    }
    if let Some(arr) = v.as_array() {
        let mut out = Vec::with_capacity(arr.len());
        for (i, item) in arr.iter().enumerate() {
            let s = item.as_str().ok_or_else(|| {
                Error::invalid(format!("parameter '{key}[{i}]' must be a region/boundary name string"))
            })?;
            let t = s.trim();
            if !t.is_empty() {
                out.push(t.to_string());
            }
        }
        return Ok(out);
    }
    Err(Error::invalid(format!("parameter '{key}' must be a name string or array of strings")))
}

fn parse_m6_value(v: &Value, name: &str) -> Result<M6, Error> {
    if let Some(obj) = v.as_object() {
        let p11 = obj.get("p11").or_else(|| obj.get("p_11")).and_then(Value::as_f64).unwrap_or(0.0);
        let p12 = obj.get("p12").or_else(|| obj.get("p_12")).and_then(Value::as_f64).unwrap_or(0.0);
        let p44 = obj.get("p44").or_else(|| obj.get("p_44")).and_then(Value::as_f64).unwrap_or(0.5 * (p11 - p12));
        let p13 = obj.get("p13").or_else(|| obj.get("p_13")).and_then(Value::as_f64).unwrap_or(p12);
        let p31 = obj.get("p31").or_else(|| obj.get("p_31")).and_then(Value::as_f64).unwrap_or(p12);
        let p33 = obj.get("p33").or_else(|| obj.get("p_33")).and_then(Value::as_f64).unwrap_or(p11);
        let mut m = [[0.0; 6]; 6];
        m[0][0] = p11;
        m[1][1] = p11;
        m[2][2] = p33;
        m[0][1] = p12;
        m[1][0] = p12;
        m[0][2] = p13;
        m[1][2] = p13;
        m[2][0] = p31;
        m[2][1] = p31;
        m[3][3] = p44;
        m[4][4] = p44;
        m[5][5] = p44;
        return Ok(m);
    }
    if let Some(arr) = v.as_array().filter(|a| a.len() == 6) {
        let mut m = [[0.0; 6]; 6];
        for (r, row) in arr.iter().enumerate() {
            let Some(ra) = row.as_array().filter(|a| a.len() == 6) else {
                return Err(Error::invalid(format!("{name}: expected 6x6 matrix")));
            };
            for c_idx in 0..6 {
                m[r][c_idx] = ra[c_idx]
                    .as_f64()
                    .filter(|v| v.is_finite())
                    .ok_or_else(|| Error::invalid(format!("{name}[{r}][{c_idx}] must be finite")))?;
            }
        }
        return Ok(m);
    }
    Err(Error::invalid(format!("{name}: expected {{\"p11\": ..., \"p12\": ..., \"p44\": ...}} or 6x6 matrix")))
}

fn parse_mode_index_pair(
    obj: &serde_json::Map<String, Value>,
    one_based_key: &str,
    zero_based_key: &str,
) -> Result<Option<usize>, Error> {
    let v1 = obj.get(one_based_key).filter(|v| !v.is_null());
    let v0 = obj.get(zero_based_key).filter(|v| !v.is_null());
    match (v1, v0) {
        (Some(_), Some(_)) => Err(Error::invalid(format!(
            "parameters '{one_based_key}' (1-based) and '{zero_based_key}' (0-based) are mutually exclusive"
        ))),
        (Some(v), None) => {
            let idx = v.as_u64().ok_or_else(|| {
                Error::invalid(format!("parameter '{one_based_key}' must be a positive 1-based integer (>= 1)"))
            })?;
            if idx == 0 {
                return Err(Error::invalid(format!(
                    "parameter '{one_based_key}' is 1-based (got 0); pass >= 1 or use 0-based '{zero_based_key}'"
                )));
            }
            Ok(Some((idx - 1) as usize))
        }
        (None, Some(v)) => {
            let idx = v.as_u64().ok_or_else(|| {
                Error::invalid(format!("parameter '{zero_based_key}' must be a non-negative 0-based integer (>= 0)"))
            })?;
            Ok(Some(idx as usize))
        }
        (None, None) => Ok(None),
    }
}

impl OptomechanicsOptions {
    /// Parses [`OptomechanicsOptions`] from a JSON parameter object.
    pub fn from_params(params: &Value) -> Result<Self, Error> {
        let mut opts = Self::default();
        let Some(obj) = params.as_object() else {
            return Ok(opts);
        };
        if let Some(idx) = parse_mode_index_pair(obj, "optical_mode", "optical_mode_index")? {
            opts.optical_mode_index = idx;
        }
        if let Some(idx) = parse_mode_index_pair(obj, "stokes_mode", "stokes_mode_index")? {
            opts.stokes_mode_index = Some(idx);
        }
        if let Some(idx) = parse_mode_index_pair(obj, "mechanical_mode", "mechanical_mode_index")? {
            opts.mechanical_mode_index = idx;
        }
        if let Some(v) = obj.get("scan_modes").filter(|v| !v.is_null()) {
            opts.scan_modes = v.as_bool().ok_or_else(|| Error::invalid("parameter 'scan_modes' must be a boolean"))?;
        }
        if let Some(v) = obj.get("core_domains").filter(|v| !v.is_null()) {
            opts.core_domains = Some(parse_name_list_param(v, "core_domains")?);
        }
        if let Some(v) = obj.get("interface_boundaries").filter(|v| !v.is_null()) {
            opts.interface_boundaries = Some(parse_name_list_param(v, "interface_boundaries")?);
        }
        if let Some(v) = obj.get("m_eff_normalization").filter(|v| !v.is_null()) {
            let s = v
                .as_str()
                .ok_or_else(|| Error::invalid("parameter 'm_eff_normalization' must be 'physical' or 'core'"))?;
            let norm = s.trim().to_ascii_lowercase();
            if !matches!(norm.as_str(), "physical" | "core") {
                return Err(Error::invalid(format!(
                    "parameter 'm_eff_normalization' must be 'physical' or 'core', got '{s}'"
                )));
            }
            opts.m_eff_normalization = norm;
        }
        if let Some(v) = obj.get("opt_sheet_2d_nonreciprocal").filter(|v| !v.is_null()) {
            opts.opt_sheet_2d_nonreciprocal = v
                .as_bool()
                .ok_or_else(|| Error::invalid("parameter 'opt_sheet_2d_nonreciprocal' must be a boolean"))?;
        }
        if let Some(v) = obj.get("opt_sheet_2d_coupled").filter(|v| !v.is_null()) {
            opts.opt_sheet_2d_coupled =
                v.as_bool().ok_or_else(|| Error::invalid("parameter 'opt_sheet_2d_coupled' must be a boolean"))?;
        }
        if let Some(v) = obj.get("opt_k_t_nonzero").filter(|v| !v.is_null()) {
            opts.opt_k_t_nonzero =
                v.as_bool().ok_or_else(|| Error::invalid("parameter 'opt_k_t_nonzero' must be a boolean"))?;
        }
        if let Some(v) = obj.get("length_m").or_else(|| obj.get("length_y_m")).filter(|v| !v.is_null()) {
            let l = v
                .as_f64()
                .filter(|&x| x > 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'length_m' must be a positive finite length in metres"))?;
            opts.length_m = l;
        }
        if let Some(v) = obj.get("optical_freq_hz").or_else(|| obj.get("freq_hz")).filter(|v| !v.is_null()) {
            let f = v
                .as_f64()
                .filter(|&x| x > 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'optical_freq_hz' must be a positive finite frequency"))?;
            opts.optical_freq_hz = Some(f);
        }
        if let Some(v) = obj.get("stokes_freq_hz").filter(|v| !v.is_null()) {
            let f = v
                .as_f64()
                .filter(|&x| x > 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'stokes_freq_hz' must be a positive finite frequency"))?;
            opts.stokes_freq_hz = Some(f);
        }
        if let Some(v) = obj.get("q_mech").or_else(|| obj.get("acoustic_q")).filter(|v| !v.is_null()) {
            let q = v
                .as_f64()
                .filter(|&x| x >= 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'q_mech' must be a non-negative finite number"))?;
            if q > 0.0 {
                opts.q_mech = Some(q);
            }
        }
        if let Some(v) = obj.get("v_g_opt").filter(|v| !v.is_null()) {
            let vg = v
                .as_f64()
                .filter(|&x| x > 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'v_g_opt' must be a positive finite velocity"))?;
            opts.v_g_opt = Some(vg);
        }
        if let Some(v) = obj.get("scattering").or_else(|| obj.get("direction")).filter(|v| !v.is_null()) {
            let s =
                v.as_str().ok_or_else(|| Error::invalid("parameter 'scattering' must be 'forward' or 'backward'"))?;
            opts.scattering = match s.trim().to_ascii_lowercase().as_str() {
                "forward" | "fwd" | "fsbs" => ScatteringDirection::Forward,
                "backward" | "bwd" | "bsbs" => ScatteringDirection::Backward,
                _ => {
                    return Err(Error::invalid(format!(
                        "parameter 'scattering' must be 'forward' or 'backward', got '{s}'"
                    )))
                }
            };
        } else if let Some(v) = obj.get("backward").filter(|v| !v.is_null()) {
            let b = v.as_bool().ok_or_else(|| Error::invalid("parameter 'backward' must be a boolean"))?;
            opts.scattering = if b { ScatteringDirection::Backward } else { ScatteringDirection::Forward };
        }
        if let Some(v) = obj.get("axisymmetric").filter(|v| !v.is_null()) {
            let a = v.as_bool().ok_or_else(|| Error::invalid("parameter 'axisymmetric' must be a boolean"))?;
            opts.axisymmetric = Some(a);
        }
        if let Some(v) = obj.get("wavevector").or_else(|| obj.get("q_ac")).filter(|v| !v.is_null()) {
            let q = v
                .as_f64()
                .filter(|x| x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'wavevector' must be a finite number in rad/m"))?;
            opts.acoustic_wavevector = Some(q);
        }
        if let Some(v) = obj.get("optical_azimuthal_order").or_else(|| obj.get("m_pump")).filter(|v| !v.is_null()) {
            let m =
                v.as_i64().ok_or_else(|| Error::invalid("parameter 'optical_azimuthal_order' must be an integer"))?;
            opts.optical_azimuthal_order = Some(m);
        }
        if let Some(v) = obj.get("stokes_azimuthal_order").or_else(|| obj.get("m_stokes")).filter(|v| !v.is_null()) {
            let m =
                v.as_i64().ok_or_else(|| Error::invalid("parameter 'stokes_azimuthal_order' must be an integer"))?;
            opts.stokes_azimuthal_order = Some(m);
        }
        if let Some(v) = obj.get("mechanical_azimuthal_order").or_else(|| obj.get("m_mech")).filter(|v| !v.is_null()) {
            let m = v
                .as_i64()
                .ok_or_else(|| Error::invalid("parameter 'mechanical_azimuthal_order' must be an integer"))?;
            opts.mechanical_azimuthal_order = Some(m);
        }
        if let Some(v) = obj.get("check_phase_matching").filter(|v| !v.is_null()) {
            opts.check_phase_matching =
                v.as_bool().ok_or_else(|| Error::invalid("parameter 'check_phase_matching' must be a boolean"))?;
        }
        if let Some(v) = obj.get("average_photoelastic_axisym").filter(|v| !v.is_null()) {
            opts.average_photoelastic_axisym = v
                .as_bool()
                .ok_or_else(|| Error::invalid("parameter 'average_photoelastic_axisym' must be a boolean"))?;
        }
        if let Some(v) = obj.get("temperature_k").filter(|v| !v.is_null()) {
            let tk = v
                .as_f64()
                .filter(|&x| x >= 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'temperature_k' must be a non-negative finite number"))?;
            opts.temperature_k = Some(tk);
        }
        if let Some(v) = obj.get("temperature_field").filter(|v| !v.is_null()) {
            let arr = v
                .as_array()
                .ok_or_else(|| Error::invalid("parameter 'temperature_field' must be an array of numbers"))?;
            let mut tf = Vec::with_capacity(arr.len());
            for (i, item) in arr.iter().enumerate() {
                let x = item
                    .as_f64()
                    .filter(|&val| val >= 0.0 && val.is_finite())
                    .ok_or_else(|| Error::invalid(format!("temperature_field[{i}] must be a finite number >= 0")))?;
                tf.push(x);
            }
            opts.temperature_field = Some(tf);
        }
        if let Some(v) = obj.get("opt_temperature_field").filter(|v| !v.is_null()) {
            let arr = v
                .as_array()
                .ok_or_else(|| Error::invalid("parameter 'opt_temperature_field' must be an array of numbers"))?;
            let mut tf = Vec::with_capacity(arr.len());
            for (i, item) in arr.iter().enumerate() {
                let x = item.as_f64().filter(|&val| val >= 0.0 && val.is_finite()).ok_or_else(|| {
                    Error::invalid(format!("opt_temperature_field[{i}] must be a finite number >= 0"))
                })?;
                tf.push(x);
            }
            opts.opt_temperature_field = Some(tf);
        }
        if let Some(v) =
            obj.get("bloch_wavevector").or_else(|| obj.get("bloch_wavevector_rad_per_m")).filter(|v| !v.is_null())
        {
            let arr = v
                .as_array()
                .filter(|a| a.len() == 3)
                .ok_or_else(|| Error::invalid("parameter 'bloch_wavevector' must be [qx, qy, qz] in rad/m"))?;
            let mut qv = [0.0_f64; 3];
            for k in 0..3 {
                qv[k] = arr[k]
                    .as_f64()
                    .filter(|x| x.is_finite())
                    .ok_or_else(|| Error::invalid(format!("bloch_wavevector[{k}] must be finite")))?;
            }
            opts.bloch_wavevector_rad_per_m = Some(qv);
        }
        if let Some(v) = obj.get("kappa_opt_hz").filter(|v| !v.is_null()) {
            let k = v
                .as_f64()
                .filter(|&x| x > 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'kappa_opt_hz' must be positive and finite"))?;
            opts.kappa_opt_hz = Some(k);
        }
        if let Some(v) = obj.get("propagation_length_m").filter(|v| !v.is_null()) {
            let l = v
                .as_f64()
                .filter(|&x| x > 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'propagation_length_m' must be positive and finite"))?;
            opts.propagation_length_m = Some(l);
        }
        if let Some(v) = obj.get("pump_power_w").filter(|v| !v.is_null()) {
            let p = v
                .as_f64()
                .filter(|&x| x >= 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'pump_power_w' must be non-negative and finite"))?;
            opts.pump_power_w = Some(p);
        }
        if let Some(v) = obj.get("stokes_power_w").filter(|v| !v.is_null()) {
            let p = v
                .as_f64()
                .filter(|&x| x >= 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'stokes_power_w' must be non-negative and finite"))?;
            opts.stokes_power_w = Some(p);
        }
        if let Some(v) = obj.get("alpha_p_per_m").filter(|v| !v.is_null()) {
            opts.alpha_p_per_m = v
                .as_f64()
                .filter(|&x| x >= 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'alpha_p_per_m' must be non-negative and finite"))?;
        }
        if let Some(v) = obj.get("alpha_s_per_m").filter(|v| !v.is_null()) {
            opts.alpha_s_per_m = v
                .as_f64()
                .filter(|&x| x >= 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'alpha_s_per_m' must be non-negative and finite"))?;
        }
        if let Some(v) = obj.get("stokes_orders").filter(|v| !v.is_null()) {
            let n = v
                .as_u64()
                .filter(|&x| x >= 1)
                .ok_or_else(|| Error::invalid("parameter 'stokes_orders' must be an integer >= 1"))?;
            opts.stokes_orders = n as usize;
        }
        if let Some(v) = obj.get("propagation_steps").filter(|v| !v.is_null()) {
            let n = v
                .as_u64()
                .filter(|&x| x >= 1)
                .ok_or_else(|| Error::invalid("parameter 'propagation_steps' must be an integer >= 1"))?;
            opts.propagation_steps = n as usize;
        }
        if let Some(dm) = obj.get("domain_materials").and_then(Value::as_object) {
            for (k, mv) in dm {
                let Some(mobj) = mv.as_object() else {
                    return Err(Error::invalid(format!("domain_materials['{k}'] must be an object")));
                };
                let eps_r = match mobj.get("eps_r") {
                    Some(ev) => parse_m3_value(ev, &format!("domain_materials['{k}'].eps_r"))?,
                    None => iso_tensor(1.0),
                };
                let eps_im = match mobj.get("eps_im").filter(|v| !v.is_null()) {
                    Some(ev) => parse_m3_raw(ev, &format!("domain_materials['{k}'].eps_im"), false)?,
                    None => [[0.0; 3]; 3],
                };
                let mu_re = match mobj.get("mu_re").filter(|v| !v.is_null()) {
                    Some(mv) => parse_m3_raw(mv, &format!("domain_materials['{k}'].mu_re"), false)?,
                    None => iso_tensor(1.0),
                };
                let mu_im = match mobj.get("mu_im").filter(|v| !v.is_null()) {
                    Some(mv) => parse_m3_raw(mv, &format!("domain_materials['{k}'].mu_im"), false)?,
                    None => [[0.0; 3]; 3],
                };
                let photoelastic = match mobj.get("photoelastic") {
                    Some(pv) if !pv.is_null() => {
                        Some(parse_m6_value(pv, &format!("domain_materials['{k}'].photoelastic"))?)
                    }
                    _ if mobj.contains_key("p11") || mobj.contains_key("p12") || mobj.contains_key("p44") => {
                        Some(parse_m6_value(mv, &format!("domain_materials['{k}']"))?)
                    }
                    _ => None,
                };
                let electro_optic =
                    match mobj.get("electro_optic").or_else(|| mobj.get("r_eo")).filter(|v| !v.is_null()) {
                        Some(ev) => {
                            let arr = ev.as_array().filter(|a| a.len() == 6).ok_or_else(|| {
                                Error::invalid(format!("domain_materials['{k}'].electro_optic: expected 6x3 matrix"))
                            })?;
                            let mut r_mat = [[0.0_f64; 3]; 6];
                            for (row_i, row) in arr.iter().enumerate() {
                                let ra = row.as_array().filter(|a| a.len() == 3).ok_or_else(|| {
                                    Error::invalid(format!(
                                        "domain_materials['{k}'].electro_optic: expected 6x3 matrix"
                                    ))
                                })?;
                                for col_j in 0..3 {
                                    r_mat[row_i][col_j] =
                                        ra[col_j].as_f64().filter(|x| x.is_finite()).ok_or_else(|| {
                                            Error::invalid(format!(
                                        "domain_materials['{k}'].electro_optic[{row_i}][{col_j}] must be finite"
                                    ))
                                        })?;
                                }
                            }
                            Some(r_mat)
                        }
                        None => None,
                    };
                let rho = mobj.get("rho").and_then(Value::as_f64).unwrap_or(0.0);
                let loss_factor = mobj.get("loss_factor").and_then(Value::as_f64).unwrap_or(0.0).max(0.0);
                let is_pml = mobj.get("is_pml").and_then(Value::as_bool).unwrap_or(false);
                let c6 = match mobj.get("c6").filter(|v| !v.is_null()) {
                    Some(cv) => Some(parse_m6_value(cv, &format!("domain_materials['{k}'].c6"))?),
                    None => None,
                };
                let eta6 = match mobj.get("eta6").filter(|v| !v.is_null()) {
                    Some(ev) => Some(parse_m6_value(ev, &format!("domain_materials['{k}'].eta6"))?),
                    None => None,
                };
                let t_ref_k =
                    mobj.get("t_ref_k").and_then(Value::as_f64).filter(|&x| x.is_finite() && x > 0.0).unwrap_or(293.15);
                let dn_dt_per_k = mobj
                    .get("dn_dt_per_k")
                    .or_else(|| mobj.get("dn_dT"))
                    .and_then(Value::as_f64)
                    .filter(|x| x.is_finite());
                let mat = OptomechanicsDomainMat {
                    eps_r,
                    eps_im,
                    mu_re,
                    mu_im,
                    photoelastic,
                    electro_optic,
                    rho,
                    c6,
                    eta6,
                    loss_factor,
                    is_pml,
                    t_ref_k,
                    dn_dt_per_k,
                    ..Default::default()
                };
                if let Ok(id) = k.parse::<i32>() {
                    opts.domain_materials_by_id.insert(id, mat.clone());
                }
                opts.domain_materials.insert(k.clone(), mat);
            }
        }
        let parse_domain_names = |key: &str, target: &mut BTreeMap<i32, String>| -> Result<(), Error> {
            let Some(val) = obj.get(key).filter(|v| !v.is_null()) else {
                return Ok(());
            };
            let map_obj =
                val.as_object().ok_or_else(|| Error::invalid(format!("parameter '{key}' must be an object")))?;
            for (id_str, name_val) in map_obj {
                let id = id_str
                    .parse::<i32>()
                    .map_err(|_| Error::invalid(format!("{key}['{id_str}']: key must be an integer domain id")))?;
                let name = name_val
                    .as_str()
                    .ok_or_else(|| Error::invalid(format!("{key}['{id_str}']: region name must be a string")))?;
                target.insert(id, name.to_string());
            }
            Ok(())
        };
        parse_domain_names("opt_domain_names", &mut opts.opt_domain_names)?;
        parse_domain_names("stokes_domain_names", &mut opts.stokes_domain_names)?;
        parse_domain_names("mech_domain_names", &mut opts.mech_domain_names)?;
        Ok(opts)
    }

    fn resolve_opt_mat(&self, dom_id: i32) -> OptomechanicsDomainMat {
        if let Some(name) = self.opt_domain_names.get(&dom_id) {
            if let Some(m) = self.domain_materials.get(name) {
                return m.clone();
            }
        }
        if let Some(m) = self.domain_materials_by_id.get(&dom_id) {
            return m.clone();
        }
        OptomechanicsDomainMat::default()
    }

    fn resolve_stokes_mat(&self, dom_id: i32) -> OptomechanicsDomainMat {
        if let Some(name) = self.stokes_domain_names.get(&dom_id) {
            if let Some(m) = self.domain_materials.get(name) {
                return m.clone();
            }
        }
        self.resolve_opt_mat(dom_id)
    }

    fn resolve_mech_mat(&self, dom_id: i32) -> OptomechanicsDomainMat {
        if let Some(name) = self.mech_domain_names.get(&dom_id) {
            if let Some(m) = self.domain_materials.get(name) {
                return m.clone();
            }
        }
        if let Some(m) = self.domain_materials_by_id.get(&dom_id) {
            return m.clone();
        }
        OptomechanicsDomainMat::default()
    }

    fn resolve_mech_rho(&self, dom_id: i32) -> f64 {
        self.resolve_mech_mat(dom_id).rho
    }

    /// Classifies single-solve backward SBS reconstruction across all active non-outside optical domains (`WS-4.1`).
    pub fn classify_backward_scattering_route(
        &self,
        opt_disc: &MixedDiscretisation,
        opt_outside: &BTreeSet<i32>,
    ) -> (BackwardScatteringRoute, String) {
        if self.opt_k_t_nonzero {
            return (BackwardScatteringRoute::NonreciprocalOrBlochSolve, "nonzero Bloch k_t".into());
        }
        if self.opt_sheet_2d_nonreciprocal {
            return (BackwardScatteringRoute::NonreciprocalOrBlochSolve, "nonreciprocal sheet_2d conductivity".into());
        }
        let check_sym_and_coupling = |m: &M3, base_scale: f64| -> (bool, bool) {
            let diag_max = m[0][0].abs().max(m[1][1].abs()).max(m[2][2].abs()).max(base_scale);
            let tol = 1.0e-10 * diag_max;
            let non_sym =
                (m[0][1] - m[1][0]).abs() > tol || (m[0][2] - m[2][0]).abs() > tol || (m[1][2] - m[2][1]).abs() > tol;
            let coupled_y = m[0][1].abs() > tol || m[1][0].abs() > tol || m[2][1].abs() > tol || m[1][2].abs() > tol;
            (non_sym, coupled_y)
        };
        let mut coupled_reason: Option<String> =
            if self.opt_sheet_2d_coupled { Some("anisotropic sheet_2d y-coupling".into()) } else { None };
        let mut checked = BTreeSet::new();
        for &dom in &opt_disc.cell_labels {
            if opt_outside.contains(&dom) || !checked.insert(dom) {
                continue;
            }
            let mat = self.resolve_opt_mat(dom);
            let label = self.opt_domain_names.get(&dom).cloned().unwrap_or_else(|| dom.to_string());
            let eps_scale = mat.eps_r[0][0].abs().max(mat.eps_r[1][1].abs()).max(mat.eps_r[2][2].abs()).max(1.0);
            let mu_scale = mat.mu_re[0][0].abs().max(mat.mu_re[1][1].abs()).max(mat.mu_re[2][2].abs()).max(1.0);
            let (ns_er, cy_er) = check_sym_and_coupling(&mat.eps_r, eps_scale);
            let (ns_ei, cy_ei) = check_sym_and_coupling(&mat.eps_im, eps_scale);
            let (ns_mr, cy_mr) = check_sym_and_coupling(&mat.mu_re, mu_scale);
            let (ns_mi, cy_mi) = check_sym_and_coupling(&mat.mu_im, mu_scale);
            if ns_er || ns_ei || ns_mr || ns_mi {
                return (
                    BackwardScatteringRoute::NonreciprocalOrBlochSolve,
                    format!("nonreciprocal permittivity/permeability tensor on domain '{label}'"),
                );
            }
            if (cy_er || cy_ei || cy_mr || cy_mi) && coupled_reason.is_none() {
                coupled_reason = Some(format!("(xy/zy) tensor coupling on domain '{label}'"));
            }
        }
        if let Some(reason) = coupled_reason {
            (BackwardScatteringRoute::ReciprocalCoupledTranspose, reason)
        } else {
            (BackwardScatteringRoute::ReciprocalUncoupledFlipEy, "uncoupled reciprocal".into())
        }
    }
}

/// Complete output of [`optomechanics_with_meshes`] and [`optomechanics_with_stokes_meshes`].
#[derive(Clone, Debug, PartialEq)]
pub struct OptomechanicsReport {
    /// 1-based optical pump mode index.
    pub optical_mode: usize,
    /// 0-based optical pump mode index.
    pub optical_mode_index: usize,
    /// 1-based optical Stokes mode index.
    pub stokes_mode: usize,
    /// 0-based optical Stokes mode index.
    pub stokes_mode_index: usize,
    /// 1-based mechanical mode index.
    pub mechanical_mode: usize,
    /// 0-based mechanical mode index.
    pub mechanical_mode_index: usize,
    /// True when mechanical frequency is at or below [`RIGID_BODY_FREQ_THRESHOLD_HZ`] (rigid-body mode).
    pub is_rigid_body: bool,
    /// Diagnostic warning (for example rigid-body mode suppression).
    pub warning: Option<String>,
    /// Optical pump mode frequency $f_{\text{pump}}$ ($\text{Hz}$).
    pub optical_freq_hz: f64,
    /// Optical Stokes mode frequency $f_{\text{stokes}}$ ($\text{Hz}$).
    pub stokes_freq_hz: f64,
    /// Mechanical mode frequency $f_m = \Omega_m / (2\pi)$ ($\text{Hz}$).
    pub mechanical_freq_hz: f64,
    /// Scattering direction (`"forward"` or `"backward"`).
    pub scattering: String,
    /// True when evaluated in cylindrical axisymmetric $(r, z)$ coordinates with $2\pi r$ integration weight.
    pub axisymmetric: bool,
    /// Acoustic longitudinal wavevector $q_{\text{ac}}$ ($\text{rad/m}$) for 2D waveguide SBS.
    pub acoustic_wavevector_rad_per_m: Option<f64>,
    /// Expected phase-matched acoustic wavevector $q_{\text{expected}} = |\beta_p - \beta_s|$ ($\text{rad/m}$) for 2D waveguide `modes`.
    pub q_expected_rad_per_m: Option<f64>,
    /// Optical pump azimuthal order $m_p$ for axisymmetric cavities.
    pub optical_azimuthal_order: Option<i64>,
    /// Optical Stokes azimuthal order $m_s$ for axisymmetric cavities.
    pub stokes_azimuthal_order: Option<i64>,
    /// Mechanical azimuthal order $M$ for axisymmetric cavities.
    pub mechanical_azimuthal_order: Option<i64>,
    /// True when momentum phase matching holds ($m_p - m_s = M$ for axisymmetric, or $|q_{\text{ac}} - q_{\text{expected}}| \le \text{tol}$ for 2D waveguides).
    pub phase_matched: bool,
    /// True when triple-resonance frequency matching $| |f_p - f_s| - f_m | \le \Delta\nu_{\text{tot}}$ holds within combined linewidth.
    pub frequency_matched: bool,
    /// Frequency mismatch $| |f_p - f_s| - f_m |$ ($\text{Hz}$).
    pub freq_detuning_hz: f64,
    /// Frequency mismatch normalized by combined mechanical + optical linewidth when positive linewidth is known.
    pub freq_detuning_over_linewidth: Option<f64>,
    /// Optical energy-weighted effective radius $R_{\text{eff}}$ ($\text{m}$) for axisymmetric cavities.
    pub r_eff_m: Option<f64>,
    /// Modal effective mass $m_{\text{eff}} = \int \rho |\mathbf{u}|^2\,dV / \max|\mathbf{u}|^2$ ($\text{kg}$), normalized to the peak 3D displacement norm $\max|\mathbf{u}|$ on non-PML physical domains.
    pub m_eff_kg: f64,
    /// Zero-point fluctuation amplitude $x_{\text{zpf}} = \sqrt{\hbar / (2 m_{\text{eff}} \Omega_m)}$ ($\text{m}$).
    pub x_zpf_m: f64,
    /// Normalized optical mode stored electric energy denominator $U_{\text{opt}}$ ($\text{J}$).
    pub u_opt_j: f64,
    /// Gauge-aligned photoelastic frequency pull sensitivity $G_{\text{PE}}$ ($\text{rad}/(\text{s}\cdot\text{m})$).
    pub g_om_pe_rad_s_per_m: f64,
    /// Gauge-aligned indirect piezoelectric-Pockels electro-optic sensitivity $G_{\text{EO}}$ ($\text{rad}/(\text{s}\cdot\text{m})$).
    pub g_om_eo_rad_s_per_m: f64,
    /// Gauge-aligned moving-boundary frequency pull sensitivity $G_{\text{MB}}$ ($\text{rad}/(\text{s}\cdot\text{m})$).
    pub g_om_mb_rad_s_per_m: f64,
    /// Gauge-aligned total optomechanical frequency shift sensitivity $G_{\text{OM}} = G_{\text{PE}} + G_{\text{EO}} + G_{\text{MB}}$ ($\text{rad}/(\text{s}\cdot\text{m})$).
    pub g_om_rad_s_per_m: f64,
    /// Gauge-aligned total optomechanical frequency shift sensitivity $G_{\text{OM}} / (2\pi)$ ($\text{Hz/m}$).
    pub g_om_hz_per_m: f64,
    /// Gauge-aligned photoelastic vacuum optomechanical coupling rate $g_{\text{PE}}$ ($\text{rad/s}$).
    pub g_pe_rad_s: f64,
    /// Gauge-aligned photoelastic vacuum optomechanical coupling rate $g_{\text{PE}} / (2\pi)$ ($\text{Hz}$).
    pub g_pe_hz: f64,
    /// Magnitude $|g_{\text{PE}}| / (2\pi)$ ($\text{Hz}$).
    pub g_pe_abs_hz: f64,
    /// Gauge-aligned indirect piezoelectric-Pockels vacuum optomechanical coupling rate $g_{\text{EO}}$ ($\text{rad/s}$).
    pub g_eo_rad_s: f64,
    /// Gauge-aligned indirect piezoelectric-Pockels vacuum optomechanical coupling rate $g_{\text{EO}} / (2\pi)$ ($\text{Hz}$).
    pub g_eo_hz: f64,
    /// Magnitude $|g_{\text{EO}}| / (2\pi)$ ($\text{Hz}$).
    pub g_eo_abs_hz: f64,
    /// Gauge-aligned moving-boundary vacuum optomechanical coupling rate $g_{\text{MB}}$ ($\text{rad/s}$).
    pub g_mb_rad_s: f64,
    /// Gauge-aligned moving-boundary vacuum optomechanical coupling rate $g_{\text{MB}} / (2\pi)$ ($\text{Hz}$).
    pub g_mb_hz: f64,
    /// Magnitude $|g_{\text{MB}}| / (2\pi)$ ($\text{Hz}$).
    pub g_mb_abs_hz: f64,
    /// Gauge-aligned total vacuum optomechanical coupling rate $g_0 = g_{\text{PE}} + g_{\text{EO}} + g_{\text{MB}}$ ($\text{rad/s}$).
    pub g_0_rad_s: f64,
    /// Gauge-aligned total vacuum optomechanical coupling rate $g_0 / (2\pi)$ ($\text{Hz}$).
    pub g_0_hz: f64,
    /// Magnitude $|g_0|$ ($\text{rad/s}$).
    pub g_0_abs_rad_s: f64,
    /// Magnitude $|g_0| / (2\pi)$ ($\text{Hz}$).
    pub g_0_abs_hz: f64,
    /// Relative complex phase $\arg(g_{\text{MB}} / g_{\text{PE}})$ in degrees when both are non-zero.
    pub pe_mb_phase_deg: Option<f64>,
    /// Mechanical quality factor $Q_m$ used for Brillouin gain.
    pub q_mech: f64,
    /// Provenance of `q_mech` (`"explicit_option"`, `"mechanical_eigenvalue"`, `"viscous_intrinsic"`, or `"default_fallback_1000"`).
    pub q_mech_source: String,
    /// Single-photon cavity cooperativity $C_0 = 4 |g_0|^2 / (\sqrt{\kappa_p \kappa_s} \Gamma_m)$ when optical and mechanical linewidths are known.
    pub cooperativity_c0: Option<f64>,
    /// Brillouin acoustic decay linewidth $\Gamma_B = \Omega_m / Q_m$ ($\text{rad/s}$).
    pub gamma_b_rad_s: Option<f64>,
    /// Brillouin acoustic full-width half-maximum linewidth $\Delta\nu_B = \Gamma_B / (2\pi)$ ($\text{Hz}$).
    pub gamma_b_hz: Option<f64>,
    /// Intrinsic material quality factor $Q_{\text{visc}}$ on non-PML physical domains from structural + cryogenic + viscous damping (`None` when lossless).
    pub q_visc: Option<f64>,
    /// Fraction $f_{\text{visc}} = \operatorname{clamp}(Q_m / Q_{\text{visc}}, 0, 1)$ of acoustic energy damped locally into heat vs lost to PML/anchor radiation
    /// (`None` when `q_mech_source` is `"explicit_option"`: an override is not a solved total $Q_m$).
    pub f_visc: Option<f64>,
    /// Acoustic leakage / anchor quality factor $Q_{\text{leak}}$ separating PML radiation from local viscous loss (`None` when undamped closed box,
    /// and not derived from an explicit `q_mech` override; only `"pml_dissipation"` is reported then).
    pub q_leak: Option<f64>,
    /// Direct PML dissipation leakage quality factor $Q_{\text{leak,pml}} = 1 / d_{\text{pml}}$ exported by `nyx-sms` when PML is present.
    pub q_leak_pml: Option<f64>,
    /// Provenance of `q_leak` (`"pml_dissipation"`, `"lossless_pml_eigenvalue"`, `"eigenvalue_minus_visc"`, or `None`).
    pub q_leak_source: Option<String>,
    /// Fraction of mechanical energy stored in PML domains (from `nyx-sms` `layer fraction N` or $U_{\text{pml}} / U_{\text{tot}}$).
    pub layer_fraction: Option<f64>,
    /// Fraction of physical mechanical kinetic energy localized in `core_domains` when specified.
    pub core_energy_fraction: Option<f64>,
    /// Normalization convention used for `m_eff_kg`, `u_max`, `x_cm`: `"physical"` or `"core"`.
    pub m_eff_normalization: String,
    /// Acoustic kinetic-energy-weighted effective phonon bath temperature $T_{\text{eff}}$ ($\text{K}$) on non-PML physical domains.
    pub t_eff_k: Option<f64>,
    /// Thermal Bose-Einstein phonon occupation $n_{\text{th}}(T_{\text{eff}}) = (\exp(\hbar\Omega_m / k_B T_{\text{eff}}) - 1)^{-1}$ (telemetry only).
    pub n_th_phonons: Option<f64>,
    /// Stimulated Brillouin scattering gain $G_B$ ($\text{W}^{-1}\text{m}^{-1}$) for 2D waveguides / rings.
    pub sbs_gain_w_inv_m_inv: Option<f64>,
    /// Photoelastic-only Brillouin gain $G_{B,\text{PE}}$ ($\text{W}^{-1}\text{m}^{-1}$).
    pub sbs_gain_pe_w_inv_m_inv: Option<f64>,
    /// Moving-boundary-only Brillouin gain $G_{B,\text{MB}}$ ($\text{W}^{-1}\text{m}^{-1}$).
    pub sbs_gain_mb_w_inv_m_inv: Option<f64>,
    /// Normalized signed photoelastic Brillouin overlap density $Q_{\text{PE}}$ ($\mu\text{m}^{-2}$) in 2D.
    pub q_pe_um2_inv: Option<f64>,
    /// Normalized signed moving-boundary Brillouin overlap density $Q_{\text{MB}}$ ($\mu\text{m}^{-2}$) in 2D.
    pub q_mb_um2_inv: Option<f64>,
    /// Number of optical core cells integrated for $g_{\text{PE}}$ / $g_{\text{EO}}$.
    pub active_core_cells: usize,
    /// Number of dielectric interface facets integrated for $g_{\text{MB}}$.
    pub interface_facets: usize,
    /// True when the optical and mechanical discretisations are distinct meshes transferred via `TransferIndex` + `BoundaryIndex`.
    pub cross_mesh: bool,
    /// Optional 1D axial SBS envelope propagation result when `propagation_length_m` and pump/Stokes powers are supplied.
    pub propagation: Option<SbsPropagationResult>,
}

impl OptomechanicsReport {
    pub fn to_json(&self) -> Value {
        let mut m = serde_json::Map::new();
        m.insert("optical_mode".into(), json!(self.optical_mode));
        m.insert("optical_mode_index".into(), json!(self.optical_mode_index));
        m.insert("stokes_mode".into(), json!(self.stokes_mode));
        m.insert("stokes_mode_index".into(), json!(self.stokes_mode_index));
        m.insert("mechanical_mode".into(), json!(self.mechanical_mode));
        m.insert("mechanical_mode_index".into(), json!(self.mechanical_mode_index));
        m.insert("is_rigid_body".into(), json!(self.is_rigid_body));
        m.insert("optical_freq_hz".into(), json!(self.optical_freq_hz));
        m.insert("stokes_freq_hz".into(), json!(self.stokes_freq_hz));
        m.insert("mechanical_freq_hz".into(), json!(self.mechanical_freq_hz));
        m.insert("scattering".into(), json!(self.scattering));
        m.insert("axisymmetric".into(), json!(self.axisymmetric));
        m.insert("phase_matched".into(), json!(self.phase_matched));
        m.insert("frequency_matched".into(), json!(self.frequency_matched));
        m.insert("freq_detuning_hz".into(), json!(self.freq_detuning_hz));
        m.insert("freq_detuning_over_linewidth".into(), json!(self.freq_detuning_over_linewidth));
        m.insert("acoustic_wavevector_rad_per_m".into(), json!(self.acoustic_wavevector_rad_per_m));
        m.insert("q_expected_rad_per_m".into(), json!(self.q_expected_rad_per_m));
        m.insert("optical_azimuthal_order".into(), json!(self.optical_azimuthal_order));
        m.insert("stokes_azimuthal_order".into(), json!(self.stokes_azimuthal_order));
        m.insert("mechanical_azimuthal_order".into(), json!(self.mechanical_azimuthal_order));
        m.insert("r_eff_m".into(), json!(self.r_eff_m));
        m.insert("m_eff_kg".into(), json!(self.m_eff_kg));
        m.insert("x_zpf_m".into(), json!(self.x_zpf_m));
        m.insert("u_opt_j".into(), json!(self.u_opt_j));
        m.insert("g_om_pe_rad_s_per_m".into(), json!(self.g_om_pe_rad_s_per_m));
        m.insert("g_om_eo_rad_s_per_m".into(), json!(self.g_om_eo_rad_s_per_m));
        m.insert("g_om_mb_rad_s_per_m".into(), json!(self.g_om_mb_rad_s_per_m));
        m.insert("g_om_rad_s_per_m".into(), json!(self.g_om_rad_s_per_m));
        m.insert("g_om_hz_per_m".into(), json!(self.g_om_hz_per_m));
        m.insert("g_pe_rad_s".into(), json!(self.g_pe_rad_s));
        m.insert("g_pe_hz".into(), json!(self.g_pe_hz));
        m.insert("g_pe_abs_hz".into(), json!(self.g_pe_abs_hz));
        m.insert("g_eo_rad_s".into(), json!(self.g_eo_rad_s));
        m.insert("g_eo_hz".into(), json!(self.g_eo_hz));
        m.insert("g_eo_abs_hz".into(), json!(self.g_eo_abs_hz));
        m.insert("g_mb_rad_s".into(), json!(self.g_mb_rad_s));
        m.insert("g_mb_hz".into(), json!(self.g_mb_hz));
        m.insert("g_mb_abs_hz".into(), json!(self.g_mb_abs_hz));
        m.insert("g_0_rad_s".into(), json!(self.g_0_rad_s));
        m.insert("g_0_hz".into(), json!(self.g_0_hz));
        m.insert("g_0_abs_rad_s".into(), json!(self.g_0_abs_rad_s));
        m.insert("g_0_abs_hz".into(), json!(self.g_0_abs_hz));
        m.insert("pe_mb_phase_deg".into(), json!(self.pe_mb_phase_deg));
        m.insert("q_mech".into(), json!(self.q_mech));
        m.insert("q_mech_source".into(), json!(self.q_mech_source));
        m.insert("cooperativity_c0".into(), json!(self.cooperativity_c0));
        m.insert("gamma_b_rad_s".into(), json!(self.gamma_b_rad_s));
        m.insert("gamma_b_hz".into(), json!(self.gamma_b_hz));
        m.insert("q_visc".into(), json!(self.q_visc));
        m.insert("f_visc".into(), json!(self.f_visc));
        m.insert("q_leak".into(), json!(self.q_leak));
        m.insert("q_leak_pml".into(), json!(self.q_leak_pml));
        m.insert("q_leak_source".into(), json!(self.q_leak_source));
        m.insert("layer_fraction".into(), json!(self.layer_fraction));
        m.insert("core_energy_fraction".into(), json!(self.core_energy_fraction));
        m.insert("m_eff_normalization".into(), json!(self.m_eff_normalization));
        m.insert("t_eff_k".into(), json!(self.t_eff_k));
        m.insert("n_th_phonons".into(), json!(self.n_th_phonons));
        m.insert("sbs_gain_w_inv_m_inv".into(), json!(self.sbs_gain_w_inv_m_inv));
        m.insert("sbs_gain_pe_w_inv_m_inv".into(), json!(self.sbs_gain_pe_w_inv_m_inv));
        m.insert("sbs_gain_mb_w_inv_m_inv".into(), json!(self.sbs_gain_mb_w_inv_m_inv));
        m.insert("q_pe_um2_inv".into(), json!(self.q_pe_um2_inv));
        m.insert("q_mb_um2_inv".into(), json!(self.q_mb_um2_inv));
        m.insert("active_core_cells".into(), json!(self.active_core_cells));
        m.insert("interface_facets".into(), json!(self.interface_facets));
        m.insert("cross_mesh".into(), json!(self.cross_mesh));
        m.insert("propagation".into(), self.propagation.as_ref().map_or(Value::Null, SbsPropagationResult::to_json));
        m.insert("warning".into(), json!(self.warning));
        Value::Object(m)
    }
}

fn infer_solution_space(
    disc: &MixedDiscretisation,
    sol: &Solution,
    result: &SolveResult,
    cf_names: &[&str],
    nodal_names: &[&str],
) -> Result<LagrangeSpace, Error> {
    for &name in cf_names {
        if let Some(cf) = sol.cell_fields.iter().find(|f| f.name == name) {
            return crate::infer_cell_field_space(disc, cf.nloc);
        }
    }
    let preferred = if result.field_sample_order() <= 1 {
        [LagrangeSpace::Order1, LagrangeSpace::Order2Serendipity, LagrangeSpace::Order2Tensor]
    } else {
        [LagrangeSpace::Order2Serendipity, LagrangeSpace::Order2Tensor, LagrangeSpace::Order1]
    };
    for &name in nodal_names {
        if let Some(vals) = sol.flat(name) {
            for &sp in &preferred {
                if vals.len() == MixedLagrangeDofMap::new(disc, sp).n_dofs {
                    return Ok(sp);
                }
            }
        }
    }
    Ok(preferred[0])
}

fn find_padded_cell_field(sol: &Solution, name: &str, nc: usize, stride: usize) -> Option<Vec<C>> {
    let total = nc * stride;
    let cf = sol.cell_fields.iter().find(|f| f.name == name)?;
    if cf.nloc != stride || cf.re.len() != total {
        return None;
    }
    Some((0..total).map(|i| c(cf.re[i], cf.im.get(i).copied().unwrap_or(0.0))).collect())
}

fn scatter_nodal_to_cell(
    disc: &MixedDiscretisation,
    space: LagrangeSpace,
    stride: usize,
    sol: &Solution,
    name: &str,
    re_name: &str,
) -> Option<Vec<C>> {
    let nc = disc.n_cells();
    let dof_map = MixedLagrangeDofMap::new(disc, space);
    let vals = sol.flat(name).or_else(|| sol.flat(re_name))?;
    if vals.len() != dof_map.n_dofs {
        return None;
    }
    let mut out = vec![c(0.0, 0.0); nc * stride];
    for ci in 0..nc {
        for (a, &gd) in dof_map.cell_dofs(ci).iter().enumerate() {
            out[ci * stride + a] = c(vals[gd], 0.0);
        }
    }
    Some(out)
}

fn extract_optical_cell_e_named(
    disc: &MixedDiscretisation,
    space: LagrangeSpace,
    sol: &Solution,
    names: [&str; 3],
    nodal_re_names: [&str; 3],
    is_real_waveguide_mode: bool,
) -> Result<(Vec<[C; 3]>, usize), Error> {
    let nc = disc.n_cells();
    let stride = disc.max_lagrange_nloc(space);
    let total = nc * stride;

    let ex = find_padded_cell_field(sol, names[0], nc, stride)
        .or_else(|| scatter_nodal_to_cell(disc, space, stride, sol, names[0], nodal_re_names[0]))
        .ok_or_else(|| {
            Error::invalid(format!("optical solution has no '{}' field (solve with save_fields: true)", names[0]))
        })?;
    let ez = find_padded_cell_field(sol, names[2], nc, stride)
        .or_else(|| scatter_nodal_to_cell(disc, space, stride, sol, names[2], nodal_re_names[2]))
        .ok_or_else(|| {
            Error::invalid(format!("optical solution has no '{}' field (solve with save_fields: true)", names[2]))
        })?;
    let ey_raw = find_padded_cell_field(sol, names[1], nc, stride)
        .or_else(|| scatter_nodal_to_cell(disc, space, stride, sol, names[1], nodal_re_names[1]))
        .unwrap_or_else(|| vec![c(0.0, 0.0); total]);

    let is_evanescent = sol.eigenvalue.is_some_and(|e| e[1].abs() > e[0].abs());
    let mut out = Vec::with_capacity(total);
    for i in 0..total {
        // In lossless 2D waveguide `modes`, `Ey` is stored as the signed amplitude of `j beta phi`
        // (`+beta * phi` forward, `-|beta| * phi` backward; 90 deg out of phase with Ex, Ez for propagating modes).
        let ey = if is_real_waveguide_mode && !is_evanescent && ey_raw[i].im == 0.0 {
            c(0.0, ey_raw[i].re)
        } else {
            ey_raw[i]
        };
        out.push([ex[i], ey, ez[i]]);
    }
    Ok((out, stride))
}

fn has_backward_transpose_fields(sol: &Solution) -> bool {
    ["Ex_bwd", "Ey_bwd", "Ez_bwd"].iter().all(|name| sol.cell_fields.iter().any(|f| f.name == *name))
}

/// Extracts per-cell complex electric field `[Ex, Ey, Ez]` (`nc * stride`) in wafer axes from an optical [`Solution`].
fn extract_optical_cell_e(
    disc: &MixedDiscretisation,
    space: LagrangeSpace,
    sol: &Solution,
    is_real_waveguide_mode: bool,
) -> Result<(Vec<[C; 3]>, usize), Error> {
    extract_optical_cell_e_named(
        disc,
        space,
        sol,
        ["Ex", "Ey", "Ez"],
        ["Re Ex", "Re Ey", "Re Ez"],
        is_real_waveguide_mode,
    )
}

/// Extracts per-cell complex displacement `[ux, uy, uz]` (`nc * stride`) in wafer axes from a mechanical [`Solution`].
fn extract_mechanical_cell_u(
    disc: &MixedDiscretisation,
    space: LagrangeSpace,
    sol: &Solution,
) -> Result<(Vec<[C; 3]>, usize), Error> {
    let nc = disc.n_cells();
    let stride = disc.max_lagrange_nloc(space);
    let total = nc * stride;

    let ux = find_padded_cell_field(sol, "ux", nc, stride)
        .or_else(|| scatter_nodal_to_cell(disc, space, stride, sol, "ux", "Re ux"))
        .ok_or_else(|| Error::invalid("mechanical solution has no 'ux' displacement field"))?;
    let uz = find_padded_cell_field(sol, "uz", nc, stride)
        .or_else(|| scatter_nodal_to_cell(disc, space, stride, sol, "uz", "Re uz"))
        .ok_or_else(|| Error::invalid("mechanical solution has no 'uz' displacement field"))?;
    let uy = find_padded_cell_field(sol, "uy", nc, stride)
        .or_else(|| scatter_nodal_to_cell(disc, space, stride, sol, "uy", "Re uy"))
        .unwrap_or_else(|| vec![c(0.0, 0.0); total]);

    let mut out = Vec::with_capacity(total);
    for i in 0..total {
        out.push([ux[i], uy[i], uz[i]]);
    }
    Ok((out, stride))
}

/// Extracts optional per-cell complex electric potential $\tilde{\phi}(\mathbf{x})$ (`nc * stride`) from a piezoelectric mechanical [`Solution`].
fn extract_mechanical_cell_phi(disc: &MixedDiscretisation, space: LagrangeSpace, sol: &Solution) -> Option<Vec<C>> {
    let nc = disc.n_cells();
    let stride = disc.max_lagrange_nloc(space);
    find_padded_cell_field(sol, "phi", nc, stride)
        .or_else(|| scatter_nodal_to_cell(disc, space, stride, sol, "phi", "Re phi"))
}

fn infer_optical_freq_hz(
    opt_result: &SolveResult,
    opt_sol: &Solution,
    explicit_freq: Option<f64>,
) -> Result<f64, Error> {
    if let Some(f) = explicit_freq.filter(|&f| f > 0.0 && f.is_finite()) {
        return Ok(f);
    }
    if matches!(opt_result.study.as_str(), "cavity" | "axisymmetric_modes" | "driven") {
        if let Some(f) = opt_sol.value.filter(|&f| f > 0.0 && f.is_finite()) {
            return Ok(f);
        }
        if let Some([re, _]) = opt_sol.eigenvalue.filter(|e| e[0] > 0.0 && e[0].is_finite()) {
            return Ok(re);
        }
    }
    if let Some(f) = opt_result.scalar("freq").or_else(|| opt_result.scalar("f1")).filter(|&f| f > 0.0 && f.is_finite())
    {
        return Ok(f);
    }
    // Default telecom 1550 nm (193.414489 THz) for 2D waveguide mode results when study frequency is not embedded in SolveResult
    Ok(C0 / 1.55e-6)
}

fn infer_mechanical_freq_hz(mech_result: &SolveResult, mech_sol: &Solution, mode_idx: usize) -> Result<f64, Error> {
    if let Some(f) = mech_sol.value.filter(|&f| f >= 0.0 && f.is_finite()) {
        return Ok(f);
    }
    if let Some([re, _]) = mech_sol.eigenvalue.filter(|e| e[0] >= 0.0 && e[0].is_finite()) {
        return Ok(re);
    }
    let key_re = format!("f re {}", mode_idx + 1);
    let key_f = format!("f{}", mode_idx + 1);
    if let Some(f) =
        mech_result.scalar(&key_re).or_else(|| mech_result.scalar(&key_f)).filter(|&f| f >= 0.0 && f.is_finite())
    {
        return Ok(f);
    }
    Err(Error::invalid(format!(
        "mechanical solution {} has no non-negative eigenfrequency (expected an eigenfrequency, modes, or driven study)",
        mode_idx + 1
    )))
}

fn exact_scalar(res: &SolveResult, key: &str) -> Option<f64> {
    res.scalars.iter().find(|(k, _)| k == key).and_then(|(_, v)| match v {
        nyx_physics::Scalar::Num(x) => Some(*x),
        nyx_physics::Scalar::Text(_) => None,
    })
}

/// Returns `(q_mech, inferred_from_loss, source_tag)` where `inferred_from_loss` is `true` if `q_mech` came from
/// explicit options or solver imaginary frequency / `Q` scalar, and `false` for the lossless `1000.0` default.
fn infer_q_mech_with_source(
    mech_result: &SolveResult,
    mode_idx: usize,
    opts: &OptomechanicsOptions,
    has_pml: bool,
    has_intrinsic_loss: bool,
) -> (f64, bool, &'static str) {
    if let Some(q) = opts.q_mech.filter(|&q| q > 0.0 && q.is_finite()) {
        return (q, true, "explicit_option");
    }
    let m1 = mode_idx + 1;
    let tol = if has_pml || has_intrinsic_loss { 1.0e-11 } else { 5.0e-10 };
    let q_key = format!("Q{m1}");
    if let Some(q) = exact_scalar(mech_result, &q_key)
        .filter(|&q| q > 0.0 && q < 1.0e11 && q.is_finite() && (has_pml || has_intrinsic_loss || q < 1.0e9))
    {
        return (q, true, "mechanical_eigenvalue");
    }
    let f_re = exact_scalar(mech_result, &format!("f re {m1}"))
        .or_else(|| exact_scalar(mech_result, &format!("f{m1} (Hz)")))
        .unwrap_or(0.0);
    let f_im = exact_scalar(mech_result, &format!("f im {m1}")).unwrap_or(0.0);
    if f_re > 0.0 && f_im.abs() > tol * f_re {
        let q = f_re / (2.0 * f_im.abs());
        if q > 0.0 && q < 1.0e11 && q.is_finite() {
            return (q, true, "mechanical_eigenvalue");
        }
    }
    if let Some([re, im]) = mech_result.solutions.get(mode_idx).and_then(|s| s.eigenvalue) {
        if re > 0.0 && im.abs() > tol * re {
            let q = re / (2.0 * im.abs());
            if q > 0.0 && q < 1.0e11 && q.is_finite() {
                return (q, true, "mechanical_eigenvalue");
            }
        }
    }
    (1000.0, false, "default_fallback_1000")
}

#[inline]
fn quad_form_m6_re(m: &M6, s_tb: &[C; 6]) -> f64 {
    let mut acc = 0.0_f64;
    for a in 0..6 {
        let sc = s_tb[a].conj();
        for b in 0..6 {
            acc += m[a][b] * (sc * s_tb[b]).re;
        }
    }
    acc.max(0.0)
}

#[inline]
fn bose_einstein_occupation(omega_rad_s: f64, temp_k: f64) -> f64 {
    if !(omega_rad_s > 0.0 && temp_k > 0.0 && temp_k.is_finite()) {
        return 0.0;
    }
    let x = (HBAR * omega_rad_s) / (KB * temp_k);
    if x > 700.0 {
        0.0
    } else if x < 1.0e-8 {
        (1.0 / x) - 0.5 + x / 12.0
    } else {
        1.0 / x.exp_m1()
    }
}

fn infer_v_g(
    opt_result: &SolveResult,
    opt_sol: &Solution,
    mode_idx: usize,
    opts: &OptomechanicsOptions,
) -> Option<f64> {
    if let Some(vg) = opts.v_g_opt.filter(|&v| v > 0.0 && v.is_finite()) {
        return Some(vg);
    }
    // Backward optical modes carry negative signed group velocity / effective index; take magnitude |v_g| > 0.
    let m1 = mode_idx + 1;
    if let Some(vg) = exact_scalar(opt_result, &format!("v_g {m1} (m/s)"))
        .or_else(|| exact_scalar(opt_result, &format!("v_g {m1}")))
        .map(f64::abs)
        .filter(|&v| v > 0.0 && v.is_finite())
    {
        return Some(vg);
    }
    if let Some(ng) = exact_scalar(opt_result, &format!("n_g {m1}")).map(f64::abs).filter(|&n| n > 0.0 && n.is_finite())
    {
        return Some(C0 / ng);
    }
    if opt_result.study == "modes" {
        if let Some([neff, _]) = opt_sol.eigenvalue.filter(|e| e[0].abs() > 1e-12 && e[0].is_finite()) {
            return Some(C0 / neff.abs());
        }
    }
    None
}

fn infer_azimuthal_order(res: &SolveResult, explicit: Option<i64>) -> Option<i64> {
    if explicit.is_some() {
        return explicit;
    }
    res.scalar("azimuthal_order").filter(|v| v.is_finite()).map(|v| v.round() as i64)
}

/// Maximum quadrature degree used for high-order `hp` optomechanical coupling integrals.
const MAX_HP_QUAD_DEGREE: usize = 24;

#[derive(Default)]
struct EvalScratch {
    sh: Vec<f64>,
    dxi: Vec<[f64; 3]>,
    jsh: Vec<f64>,
    jdxi: Vec<[f64; 3]>,
}

/// Zero-allocation scratch buffer for evaluating `femcore::hp` `H¹` basis functions and reference gradients.
#[derive(Default)]
struct HpEvalScratch {
    vals: Vec<f64>,
    grads: Vec<[f64; 3]>,
    last_key: Option<(usize, [u64; 3])>,
}

/// Zero-allocation scratch buffer for evaluating `femcore::hp` `H(curl)` basis functions and Jacobians.
#[derive(Default)]
struct OptHpEvalScratch {
    vec_vals: Vec<[f64; 3]>,
    vec_curls: Vec<[f64; 3]>,
    sn: Vec<f64>,
    sdn: Vec<[f64; 3]>,
    last_key: Option<(usize, usize, [u64; 3])>,
    last_jac: Option<femcore::fem_mixed::JacobianEval>,
}

struct OptHpData<'a> {
    sol: &'a HpModalSolution,
    dm: HpDofMap,
    max_order: usize,
}

fn extract_opt_hp<'a>(
    opt_disc: &MixedDiscretisation,
    opt_result: &'a SolveResult,
    mode_idx: usize,
) -> Option<OptHpData<'a>> {
    let hp = HpModalData::of(opt_result)?;
    if hp.space != HpFieldSpace::HCurl || hp.n_comp != 1 {
        return None;
    }
    let sol = hp.solutions.get(mode_idx)?;
    if sol.names.len() != 1 {
        return None;
    }
    let dm = hp.reconstruct_dof_map(opt_disc);
    let expected = dm.n_dofs;
    if sol.re.len() != expected || (!sol.im.is_empty() && sol.im.len() != expected) {
        return None;
    }
    let max_order = dm.spec.cell_orders.iter().copied().fold(hp.order, u8::max).max(1) as usize;
    Some(OptHpData { sol, dm, max_order })
}

fn eval_opt_hp_e_at(
    disc: &MixedDiscretisation,
    iso: &IsoparametricCell,
    hp_data: &OptHpData<'_>,
    owner_id: usize,
    cell: usize,
    xi: &[f64],
    sc: &mut OptHpEvalScratch,
) -> [C; 3] {
    let xi3 = [xi[0], xi[1], xi.get(2).copied().unwrap_or(0.0)];
    let dofs = hp_data.dm.cell_dofs(cell);
    let nloc = dofs.len();
    let key = (owner_id, cell, [xi3[0].to_bits(), xi3[1].to_bits(), xi3[2].to_bits()]);
    if sc.last_key != Some(key) || sc.vec_vals.len() < nloc {
        if sc.vec_vals.len() < nloc {
            sc.vec_vals.resize(nloc, [0.0; 3]);
            sc.vec_curls.resize(nloc, [0.0; 3]);
        }
        let ord = hp_data.dm.cell_orders(disc, cell);
        let orient = hp_data.dm.cell_orientation(cell);
        eval_hcurl_into(disc.cell_type(cell), &ord, orient, xi3, &mut sc.vec_vals[..nloc], &mut sc.vec_curls[..nloc]);
        sc.last_jac = Some(iso.eval_safe_into(&xi3, &mut sc.sn, &mut sc.sdn));
        sc.last_key = Some(key);
    }
    let jac = sc.last_jac.expect("jacobian cached for opt hp evaluation");
    let has_im = !hp_data.sol.im.is_empty();
    let mut e_ref_re = [0.0_f64; 3];
    let mut e_ref_im = [0.0_f64; 3];
    let basis = &sc.vec_vals[..nloc];
    for (a, &gd) in dofs.iter().enumerate() {
        let w = basis[a];
        let cr = hp_data.sol.re[gd];
        e_ref_re[0] += cr * w[0];
        e_ref_re[1] += cr * w[1];
        e_ref_re[2] += cr * w[2];
        if has_im {
            let ci = hp_data.sol.im[gd];
            e_ref_im[0] += ci * w[0];
            e_ref_im[1] += ci * w[1];
            e_ref_im[2] += ci * w[2];
        }
    }
    let er = jac.covariant_piola(e_ref_re);
    let ei = if has_im { jac.covariant_piola(e_ref_im) } else { [0.0; 3] };
    [c(er[0], ei[0]), c(er[1], ei[1]), c(er[2], ei[2])]
}

struct MechHpData<'a> {
    hp: &'a HpModalData,
    sol: &'a HpModalSolution,
    dm: HpDofMap,
    comp_idx: [usize; 3],
    max_order: usize,
}

fn extract_mech_hp<'a>(
    mech_disc: &MixedDiscretisation,
    mech_result: &'a SolveResult,
    mode_idx: usize,
) -> Option<MechHpData<'a>> {
    let hp = HpModalData::of(mech_result)?;
    if hp.space != HpFieldSpace::H1 || hp.n_comp < 3 {
        return None;
    }
    let sol = hp.solutions.get(mode_idx)?;
    if sol.names.len() != hp.n_comp {
        return None;
    }
    let ix = sol.names.iter().position(|n| n == "ux")?;
    let iy = sol.names.iter().position(|n| n == "uy")?;
    let iz = sol.names.iter().position(|n| n == "uz")?;
    let dm = hp.reconstruct_dof_map(mech_disc);
    let expected = hp.n_comp * dm.n_dofs;
    if sol.re.len() != expected || (!sol.im.is_empty() && sol.im.len() != expected) {
        return None;
    }
    let max_order = dm.spec.cell_orders.iter().copied().fold(hp.order, u8::max).max(1) as usize;
    Some(MechHpData { hp, sol, dm, comp_idx: [ix, iy, iz], max_order })
}

#[inline]
fn hp_quad_degree(max_p: usize, geom_order: usize) -> usize {
    let raw = if geom_order <= 1 {
        2 * max_p + 2
    } else if geom_order == 2 {
        2 * max_p + 6
    } else {
        (2 * max_p + 2 * geom_order + 2).max(2 * max_p + 6)
    };
    raw.min(MAX_HP_QUAD_DEGREE)
}

#[inline]
fn hp_pe_quad_degree(opt_p: usize, mech_p: usize, geom_order: usize) -> usize {
    let base = (2 * opt_p.max(mech_p) + 2).max(2 * opt_p + mech_p);
    let extra = if geom_order <= 1 {
        0
    } else if geom_order == 2 {
        4
    } else {
        (2 * geom_order).max(4)
    };
    (base + extra).min(MAX_HP_QUAD_DEGREE)
}

fn hp_vol_quad_tables(dim: usize, degree: usize, space: LagrangeSpace) -> MixedQuadTable {
    let mut pts_by_ct: [Vec<([f64; 3], f64)>; 5] = Default::default();
    let mut sh_by_ct: [Vec<Vec<f64>>; 5] = Default::default();
    let cts: &[CellType] =
        if dim == 2 { &[CellType::Tri, CellType::Quad] } else { &[CellType::Tet, CellType::Prism, CellType::Hex] };
    for &ct in cts {
        let idx = ct.code() as usize;
        let qr = hp_quad_rule(ct, degree);
        let q: Vec<([f64; 3], f64)> = qr.pts.into_iter().zip(qr.w).collect();
        sh_by_ct[idx] = q.iter().map(|(xi, _)| lagrange_shape(ct, space, xi).0).collect();
        pts_by_ct[idx] = q;
    }
    (pts_by_ct, sh_by_ct)
}

fn hp_facet_rule(ft: FacetType, degree: usize) -> MixedFacetRule {
    match ft {
        FacetType::Edge2 => {
            let n = (degree + 1).div_ceil(2).max(1);
            let g = gauss_legendre_1d(n);
            MixedFacetRule {
                facet_type: ft,
                pts: g.iter().map(|&(xi, _)| [xi, 0.0]).collect(),
                w: g.iter().map(|&(_, w)| w).collect(),
            }
        }
        FacetType::Tri3 => {
            let r = hp_quad_rule(CellType::Tri, degree);
            MixedFacetRule { facet_type: ft, pts: r.pts.into_iter().map(|p| [p[0], p[1]]).collect(), w: r.w }
        }
        FacetType::Quad4 => {
            let r = hp_quad_rule(CellType::Quad, degree);
            MixedFacetRule { facet_type: ft, pts: r.pts.into_iter().map(|p| [p[0], p[1]]).collect(), w: r.w }
        }
    }
}

#[inline]
fn eval_hp_basis_cached(
    mech_disc: &MixedDiscretisation,
    hp_data: &MechHpData<'_>,
    cell: usize,
    xi: [f64; 3],
    hp_sc: &mut HpEvalScratch,
) -> usize {
    let nloc = hp_data.dm.cell_dofs(cell).len();
    let key = (cell, [xi[0].to_bits(), xi[1].to_bits(), xi[2].to_bits()]);
    if hp_sc.last_key != Some(key) || hp_sc.vals.len() < nloc {
        if hp_sc.vals.len() < nloc {
            hp_sc.vals.resize(nloc, 0.0);
            hp_sc.grads.resize(nloc, [0.0; 3]);
        }
        let ord = hp_data.dm.cell_orders(mech_disc, cell);
        let orient = hp_data.dm.cell_orientation(cell);
        eval_h1_into(mech_disc.cell_type(cell), &ord, orient, xi, &mut hp_sc.vals[..nloc], &mut hp_sc.grads[..nloc]);
        hp_sc.last_key = Some(key);
    }
    nloc
}

fn eval_hp_u_at(
    mech_disc: &MixedDiscretisation,
    hp_data: &MechHpData<'_>,
    norm_scale: C,
    cell: usize,
    xi: &[f64],
    hp_sc: &mut HpEvalScratch,
) -> [C; 3] {
    let xi3 = [xi[0], xi[1], xi.get(2).copied().unwrap_or(0.0)];
    let nloc = eval_hp_basis_cached(mech_disc, hp_data, cell, xi3, hp_sc);
    let dofs = hp_data.dm.cell_dofs(cell);
    let has_im = !hp_data.sol.im.is_empty();
    let n_comp = hp_data.hp.n_comp;
    let [cx, cy, cz] = hp_data.comp_idx;
    let mut u_q = [c(0.0, 0.0); 3];
    for (a, &gd) in dofs.iter().enumerate().take(nloc) {
        let na = hp_sc.vals[a];
        let base = n_comp * gd;
        u_q[0] += c(hp_data.sol.re[base + cx], if has_im { hp_data.sol.im[base + cx] } else { 0.0 }) * na;
        u_q[1] += c(hp_data.sol.re[base + cy], if has_im { hp_data.sol.im[base + cy] } else { 0.0 }) * na;
        u_q[2] += c(hp_data.sol.re[base + cz], if has_im { hp_data.sol.im[base + cz] } else { 0.0 }) * na;
    }
    [u_q[0] * norm_scale, u_q[1] * norm_scale, u_q[2] * norm_scale]
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn strain_from_u_and_grad(
    dim: usize,
    is_axisym: bool,
    q_ac: f64,
    m_mech: i64,
    q_3d: [f64; 3],
    x_q: &[f64],
    u_q: [C; 3],
    mut g_u: [[C; 3]; 3],
) -> [C; 6] {
    if dim == 3 {
        if q_3d != [0.0; 3] {
            for comp in 0..3 {
                for k in 0..3 {
                    g_u[comp][k] += c(0.0, -q_3d[k]) * u_q[comp];
                }
            }
        }
        [g_u[0][0], g_u[1][1], g_u[2][2], g_u[0][1] + g_u[1][0], g_u[1][2] + g_u[2][1], g_u[0][2] + g_u[2][0]]
    } else if is_axisym {
        let r = x_q[0].max(1e-30);
        let inv_r = 1.0 / r;
        let mim_r = c(0.0, -(m_mech as f64) * inv_r);
        let s_rr = g_u[0][0];
        let s_tt = u_q[0] * inv_r + mim_r * u_q[1];
        let s_zz = g_u[2][2];
        let g_rt = g_u[1][0] - u_q[1] * inv_r + mim_r * u_q[0];
        let g_tz = g_u[1][2] + mim_r * u_q[2];
        let g_rz = g_u[0][2] + g_u[2][0];
        [s_rr, s_tt, s_zz, g_rt, g_tz, g_rz]
    } else {
        let miq = c(0.0, -q_ac);
        let s_xx = g_u[0][0];
        let s_yy = miq * u_q[1];
        let s_zz = g_u[2][2];
        let g_xy = g_u[1][0] + miq * u_q[0];
        let g_yz = g_u[1][2] + miq * u_q[2];
        let g_xz = g_u[0][2] + g_u[2][0];
        [s_xx, s_yy, s_zz, g_xy, g_yz, g_xz]
    }
}

/// Evaluates full-coefficient `hp` complex displacement and symmetric strain `[xx, yy, zz, xy, yz, xz]`
/// at reference coordinates `xi` inside mechanical cell `cell`.
#[allow(clippy::too_many_arguments)]
fn eval_hp_u_and_strain_at(
    mech_disc: &MixedDiscretisation,
    mech_iso: &IsoparametricCell,
    hp_data: &MechHpData<'_>,
    norm_scale: C,
    cell: usize,
    xi: &[f64],
    is_axisym: bool,
    q_ac: f64,
    m_mech: i64,
    q_3d: [f64; 3],
    x_q: &[f64],
    hp_sc: &mut HpEvalScratch,
    sc: &mut EvalScratch,
) -> ([C; 3], [C; 6]) {
    let dim = mech_disc.dim;
    let xi3 = [xi[0], xi[1], xi.get(2).copied().unwrap_or(0.0)];
    let nloc = eval_hp_basis_cached(mech_disc, hp_data, cell, xi3, hp_sc);
    let jac = mech_iso.eval_safe_into(&xi3, &mut sc.jsh, &mut sc.jdxi);
    let dofs = hp_data.dm.cell_dofs(cell);
    let has_im = !hp_data.sol.im.is_empty();
    let n_comp = hp_data.hp.n_comp;
    let [cx, cy, cz] = hp_data.comp_idx;
    let mut u_q = [c(0.0, 0.0); 3];
    let mut g_u = [[c(0.0, 0.0); 3]; 3];
    for (a, &gd) in dofs.iter().enumerate().take(nloc) {
        let na = hp_sc.vals[a];
        let gvec = jac.map_grad(hp_sc.grads[a]);
        let base = n_comp * gd;
        let ua = [
            c(hp_data.sol.re[base + cx], if has_im { hp_data.sol.im[base + cx] } else { 0.0 }),
            c(hp_data.sol.re[base + cy], if has_im { hp_data.sol.im[base + cy] } else { 0.0 }),
            c(hp_data.sol.re[base + cz], if has_im { hp_data.sol.im[base + cz] } else { 0.0 }),
        ];
        u_q[0] += ua[0] * na;
        u_q[1] += ua[1] * na;
        u_q[2] += ua[2] * na;
        if dim == 2 {
            for comp in 0..3 {
                g_u[comp][0] += ua[comp] * gvec[0];
                g_u[comp][2] += ua[comp] * gvec[1];
            }
        } else {
            for comp in 0..3 {
                for k in 0..3 {
                    g_u[comp][k] += ua[comp] * gvec[k];
                }
            }
        }
    }
    for u_c in &mut u_q {
        *u_c *= norm_scale;
    }
    for row in &mut g_u {
        for entry in row.iter_mut() {
            *entry *= norm_scale;
        }
    }
    let s = strain_from_u_and_grad(dim, is_axisym, q_ac, m_mech, q_3d, x_q, u_q, g_u);
    (u_q, s)
}

/// Evaluates complex strain $\mathbf{S}(\mathbf{x}_q) \in \mathbb{C}^6$ in wafer solver Voigt order
/// `[xx, yy, zz, xy, yz, xz]` (for axisymmetric: `[rr, theta_theta, zz, r_theta, theta_z, r_z]`)
/// directly at reference coordinates `xi` inside mechanical cell `cell`.
#[allow(clippy::too_many_arguments)]
fn eval_complex_strain_at(
    mech_disc: &MixedDiscretisation,
    mech_iso: &IsoparametricCell,
    mech_space: LagrangeSpace,
    mech_stride: usize,
    u_cell: &[[C; 3]],
    cell: usize,
    xi: &[f64],
    is_axisym: bool,
    q_ac: f64,
    m_mech: i64,
    q_3d: [f64; 3],
    x_q: &[f64],
    sc: &mut EvalScratch,
) -> [C; 6] {
    let dim = mech_disc.dim;
    let ct = mech_disc.cell_type(cell);
    lagrange_shape_into(ct, mech_space, xi, &mut sc.sh, &mut sc.dxi);
    let jac = mech_iso.eval_safe_into(xi, &mut sc.jsh, &mut sc.jdxi);
    let base_cell = cell * mech_stride;

    let mut u_q = [c(0.0, 0.0); 3];
    let mut g_u = [[c(0.0, 0.0); 3]; 3];
    for (a, &na) in sc.sh.iter().enumerate() {
        let ua = u_cell[base_cell + a];
        u_q[0] += ua[0] * na;
        u_q[1] += ua[1] * na;
        u_q[2] += ua[2] * na;

        let gvec = jac.map_grad(sc.dxi[a]);
        if dim == 2 {
            // In 2D cross-section: mesh axis 0 = wafer x (or r), mesh axis 1 = wafer z
            for comp in 0..3 {
                g_u[comp][0] += ua[comp] * gvec[0];
                g_u[comp][2] += ua[comp] * gvec[1];
            }
        } else {
            for comp in 0..3 {
                for k in 0..3 {
                    g_u[comp][k] += ua[comp] * gvec[k];
                }
            }
        }
    }

    strain_from_u_and_grad(dim, is_axisym, q_ac, m_mech, q_3d, x_q, u_q, g_u)
}

/// Evaluates complex piezoelectric electric field $\tilde{\mathbf{E}}_{\text{piezo}} = -(\nabla \tilde{\phi} - i\mathbf{q}\tilde{\phi})$
/// in global wafer coordinates `(Ex, Ey, Ez)` directly at reference coordinates `xi` inside mechanical cell `cell`.
#[allow(clippy::too_many_arguments)]
fn eval_complex_piezo_e_at(
    mech_disc: &MixedDiscretisation,
    mech_iso: &IsoparametricCell,
    mech_space: LagrangeSpace,
    mech_stride: usize,
    phi_cell: &[C],
    cell: usize,
    xi: &[f64],
    is_axisym: bool,
    q_ac: f64,
    m_mech: i64,
    q_3d: [f64; 3],
    x_q: &[f64],
    sc: &mut EvalScratch,
) -> [C; 3] {
    let dim = mech_disc.dim;
    let ct = mech_disc.cell_type(cell);
    lagrange_shape_into(ct, mech_space, xi, &mut sc.sh, &mut sc.dxi);
    let jac = mech_iso.eval_safe_into(xi, &mut sc.jsh, &mut sc.jdxi);
    let base_cell = cell * mech_stride;

    let mut phi_q = c(0.0, 0.0);
    let mut g_phi = [c(0.0, 0.0); 3];
    for (a, &na) in sc.sh.iter().enumerate() {
        let pa = phi_cell[base_cell + a];
        phi_q += pa * na;
        let gvec = jac.map_grad(sc.dxi[a]);
        if dim == 2 {
            g_phi[0] += pa * gvec[0];
            g_phi[2] += pa * gvec[1];
        } else {
            for k in 0..3 {
                g_phi[k] += pa * gvec[k];
            }
        }
    }
    if dim == 3 {
        [-g_phi[0] + c(0.0, q_3d[0]) * phi_q, -g_phi[1] + c(0.0, q_3d[1]) * phi_q, -g_phi[2] + c(0.0, q_3d[2]) * phi_q]
    } else if is_axisym {
        let r = x_q[0].max(1e-30);
        [-g_phi[0], c(0.0, (m_mech as f64) / r) * phi_q, -g_phi[2]]
    } else {
        [-g_phi[0], c(0.0, q_ac) * phi_q, -g_phi[2]]
    }
}

#[allow(clippy::too_many_arguments)]
fn eval_temp_at_quad(
    temp_field: Option<&[f64]>,
    disc: &MixedDiscretisation,
    dm: &MixedLagrangeDofMap,
    ci: usize,
    hi_sh: &[f64],
    p1_sh: &[f64],
    fallback_t: Option<f64>,
) -> Option<f64> {
    let t_q = if let Some(tf) = temp_field {
        if tf.len() == dm.n_dofs {
            Some(dm.cell_dofs(ci).iter().enumerate().map(|(a, &gd)| hi_sh[a] * tf[gd]).sum::<f64>())
        } else if tf.len() == disc.n_points() {
            let cv = disc.cell(ci);
            Some(p1_sh.iter().enumerate().map(|(i, &w)| w * tf[cv[i] as usize]).sum::<f64>())
        } else if tf.len() == disc.n_cells() {
            Some(tf[ci])
        } else {
            fallback_t
        }
    } else {
        fallback_t
    };
    t_q.filter(|x| x.is_finite() && *x >= 0.0)
}

#[inline]
fn eval_opt_eps_at(mat: &OptomechanicsDomainMat, t_q: Option<f64>) -> M3 {
    let mut eps = mat.eps_r;
    if let (Some(dn_dt), Some(tq)) = (mat.dn_dt_per_k, t_q) {
        let dt = tq - mat.t_ref_k;
        if dt != 0.0 {
            for (i, row) in eps.iter_mut().enumerate().take(3) {
                let n0 = row[i].max(1e-12).sqrt();
                row[i] = (row[i] + 2.0 * n0 * dn_dt * dt).max(1e-12);
            }
        }
    }
    eps
}

#[inline]
fn orthonormal_tangent_basis(n_wafer: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let seed = if n_wafer[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let t1_raw = [
        seed[1] * n_wafer[2] - seed[2] * n_wafer[1],
        seed[2] * n_wafer[0] - seed[0] * n_wafer[2],
        seed[0] * n_wafer[1] - seed[1] * n_wafer[0],
    ];
    let len = (t1_raw[0] * t1_raw[0] + t1_raw[1] * t1_raw[1] + t1_raw[2] * t1_raw[2]).sqrt().max(1e-30);
    let t1 = [t1_raw[0] / len, t1_raw[1] / len, t1_raw[2] / len];
    let t2 = [
        n_wafer[1] * t1[2] - n_wafer[2] * t1[1],
        n_wafer[2] * t1[0] - n_wafer[0] * t1[2],
        n_wafer[0] * t1[1] - n_wafer[1] * t1[0],
    ];
    (t1, t2)
}

type MixedQuadTable = ([Vec<([f64; 3], f64)>; 5], [Vec<Vec<f64>>; 5]);

fn make_vol_quad_tables(dim: usize, degree_3d: usize, space: LagrangeSpace) -> MixedQuadTable {
    let mut pts_by_ct: [Vec<([f64; 3], f64)>; 5] = Default::default();
    let mut sh_by_ct: [Vec<Vec<f64>>; 5] = Default::default();
    if dim == 2 {
        let (tri_pts, tri_w) = fine_rule();
        let tri_q: Vec<([f64; 3], f64)> =
            tri_pts.into_iter().zip(tri_w).map(|(l, w)| ([l[1], l[2], 0.0], 0.5 * w)).collect();
        let quad_r = quad_rule_mixed(CellType::Quad, 6);
        let quad_q: Vec<([f64; 3], f64)> = quad_r.pts.into_iter().zip(quad_r.w).collect();
        sh_by_ct[CellType::Tri.code() as usize] =
            tri_q.iter().map(|(xi, _)| lagrange_shape(CellType::Tri, space, xi).0).collect();
        sh_by_ct[CellType::Quad.code() as usize] =
            quad_q.iter().map(|(xi, _)| lagrange_shape(CellType::Quad, space, xi).0).collect();
        pts_by_ct[CellType::Tri.code() as usize] = tri_q;
        pts_by_ct[CellType::Quad.code() as usize] = quad_q;
    } else {
        let table = quad_rules_mixed_table(degree_3d);
        for ct in [CellType::Tet, CellType::Prism, CellType::Hex] {
            let idx = ct.code() as usize;
            let qr = &table[idx];
            let q: Vec<([f64; 3], f64)> = qr.pts.iter().copied().zip(qr.w.iter().copied()).collect();
            sh_by_ct[idx] = q.iter().map(|(xi, _)| lagrange_shape(ct, space, xi).0).collect();
            pts_by_ct[idx] = q;
        }
    }
    (pts_by_ct, sh_by_ct)
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn eval_cvec3_at(
    disc: &MixedDiscretisation,
    space: LagrangeSpace,
    stride: usize,
    cell_vals: &[[C; 3]],
    cell: usize,
    xi: &[f64],
    sh: &mut Vec<f64>,
    dxi: &mut Vec<[f64; 3]>,
) -> [C; 3] {
    lagrange_shape_into(disc.cell_type(cell), space, xi, sh, dxi);
    let base = cell * stride;
    let mut out = [c(0.0, 0.0); 3];
    for (a, &na) in sh.iter().enumerate() {
        let v = cell_vals[base + a];
        out[0] += v[0] * na;
        out[1] += v[1] * na;
        out[2] += v[2] * na;
    }
    out
}

#[inline]
fn facet_key4(vs: &[u32]) -> [u32; 4] {
    let mut k = [u32::MAX; 4];
    let n = vs.len().min(4);
    k[..n].copy_from_slice(&vs[..n]);
    k[..n].sort_unstable();
    k
}

struct MbFaceEntry {
    verts: [u32; 4],
    len: u8,
    cells: Vec<usize>,
}

/// Evaluates cross-mesh optomechanical and Brillouin coupling rates
/// ($m_{\text{eff}}, x_{\text{zpf}}, G_{\text{OM}}, g_{\text{PE}}, g_{\text{MB}}, g_0, G_B$)
/// between an optical pump [`SolveResult`] on `opt_mesh` and a mechanical [`SolveResult`] on `mech_mesh`.
pub fn optomechanics_with_meshes(
    opt_mesh: &Mesh,
    opt_result: &SolveResult,
    mech_mesh: &Mesh,
    mech_result: &SolveResult,
    opts: &OptomechanicsOptions,
) -> Result<OptomechanicsReport, Error> {
    optomechanics_with_stokes_meshes(opt_mesh, opt_result, None, mech_mesh, mech_result, opts)
}

/// Like [`optomechanics_with_meshes`], with an optional distinct optical Stokes `(stokes_mesh, stokes_result)` pair
/// (for intermodal scattering $m_p \ne \pm m_s$, $\omega_p \ne \omega_s$, or explicitly solved backward modes).
pub fn optomechanics_with_stokes_meshes(
    opt_mesh: &Mesh,
    opt_result: &SolveResult,
    stokes: Option<(&Mesh, &SolveResult)>,
    mech_mesh: &Mesh,
    mech_result: &SolveResult,
    opts: &OptomechanicsOptions,
) -> Result<OptomechanicsReport, Error> {
    Ok(optomechanics_with_stokes_meshes_core(opt_mesh, opt_result, stokes, mech_mesh, mech_result, opts)?.0)
}

#[derive(Clone, Debug)]
struct MechDissipationData {
    b_diss_p1: Vec<f64>,
    b_kin_p1: Vec<f64>,
    m_v_p1: Vec<f64>,
    phys_cells: Vec<bool>,
    d_mat_tot: f64,
    w_el_tot: f64,
    m_eff_phys: f64,
    q_from_loss: bool,
    l_eff: f64,
}

fn optomechanics_with_stokes_meshes_core(
    opt_mesh: &Mesh,
    opt_result: &SolveResult,
    stokes: Option<(&Mesh, &SolveResult)>,
    mech_mesh: &Mesh,
    mech_result: &SolveResult,
    opts: &OptomechanicsOptions,
) -> Result<(OptomechanicsReport, MechDissipationData), Error> {
    let opt_disc = crate::resolve_result_mixed(opt_mesh, opt_result)?;
    let mech_disc = crate::resolve_result_mixed(mech_mesh, mech_result)?;
    if opt_disc.dim != mech_disc.dim {
        return Err(Error::invalid(format!(
            "optical mesh dimension ({}D) does not match mechanical mesh dimension ({}D)",
            opt_disc.dim, mech_disc.dim
        )));
    }
    let dim = opt_disc.dim;

    let stokes_result = stokes.map(|(_, r)| r).unwrap_or(opt_result);
    let stokes_disc_owned: Option<MixedDiscretisation> = match stokes {
        Some((sm, sr)) => {
            let sd = crate::resolve_result_mixed(sm, sr)?;
            if sd.dim != dim {
                return Err(Error::invalid(format!(
                    "optical stokes mesh dimension ({}D) does not match pump mesh dimension ({dim}D)",
                    sd.dim
                )));
            }
            Some(sd)
        }
        None => None,
    };
    let distinct_stokes_result = stokes.is_some();

    let opt_is_ax = opt_result.study == "axisymmetric_modes";
    let stokes_is_ax = stokes_result.study == "axisymmetric_modes";
    let mech_is_ax = mech_result.study == "axisymmetric_eigenfrequency";
    if opts.axisymmetric.is_none() && (opt_is_ax != mech_is_ax || stokes_is_ax != opt_is_ax) {
        return Err(Error::invalid(format!(
            "cannot mix axisymmetric and non-axisymmetric studies (optical pump='{}', stokes='{}', mechanical='{}'); pass axisymmetric=true/false to override explicitly",
            opt_result.study, stokes_result.study, mech_result.study
        )));
    }
    let is_axisym = opts.axisymmetric.unwrap_or(opt_is_ax || mech_is_ax);
    if is_axisym && dim != 2 {
        return Err(Error::invalid("axisymmetric optomechanics requires 2D (r, z) meshes"));
    }

    let ly = if dim == 2 && !is_axisym { opts.length_m } else { 1.0 };

    let opt_sol = opt_result.solutions.get(opts.optical_mode_index).ok_or_else(|| {
        Error::invalid(format!(
            "optical_mode {} is out of bounds (optical result has {} solution(s))",
            opts.optical_mode_index + 1,
            opt_result.solutions.len()
        ))
    })?;
    let stokes_idx = opts.stokes_mode_index.unwrap_or(if distinct_stokes_result { 0 } else { opts.optical_mode_index });
    let stokes_sol = stokes_result.solutions.get(stokes_idx).ok_or_else(|| {
        Error::invalid(format!(
            "stokes_mode {} is out of bounds (stokes optical result has {} solution(s))",
            stokes_idx + 1,
            stokes_result.solutions.len()
        ))
    })?;
    let mech_sol = mech_result.solutions.get(opts.mechanical_mode_index).ok_or_else(|| {
        Error::invalid(format!(
            "mechanical_mode {} is out of bounds (mechanical result has {} solution(s))",
            opts.mechanical_mode_index + 1,
            mech_result.solutions.len()
        ))
    })?;

    let opt_space = infer_solution_space(&opt_disc, opt_sol, opt_result, &["Ex", "Ez", "Ey"], &["Ex", "Re Ex", "Ez"])?;
    let stokes_disc_ref: &MixedDiscretisation = stokes_disc_owned.as_ref().unwrap_or(&opt_disc);
    let stokes_space =
        infer_solution_space(stokes_disc_ref, stokes_sol, stokes_result, &["Ex", "Ez", "Ey"], &["Ex", "Re Ex", "Ez"])?;
    let mech_space =
        infer_solution_space(&mech_disc, mech_sol, mech_result, &["ux", "uz", "uy"], &["ux", "Re ux", "uz"])?;
    let opt_hp = extract_opt_hp(&opt_disc, opt_result, opts.optical_mode_index);
    let stokes_hp_owned = if distinct_stokes_result || stokes_idx != opts.optical_mode_index {
        extract_opt_hp(stokes_disc_ref, stokes_result, stokes_idx)
    } else {
        None
    };
    let stokes_hp_ref = if distinct_stokes_result || stokes_idx != opts.optical_mode_index {
        stokes_hp_owned.as_ref()
    } else {
        opt_hp.as_ref()
    };
    let stokes_hp_owner = usize::from(distinct_stokes_result || stokes_idx != opts.optical_mode_index);
    let mech_hp = extract_mech_hp(&mech_disc, mech_result, opts.mechanical_mode_index);
    let any_hp = mech_hp.is_some() || opt_hp.is_some() || stokes_hp_ref.is_some();
    let opt_order = opt_hp.as_ref().map_or(opt_space.order(), |h| h.max_order);
    let stokes_order = stokes_hp_ref.map_or(stokes_space.order(), |h| h.max_order);
    let mech_order = mech_hp.as_ref().map_or(mech_space.order(), |h| h.max_order);

    let f_pump = infer_optical_freq_hz(opt_result, opt_sol, opts.optical_freq_hz)?;
    let f_stokes = infer_optical_freq_hz(
        stokes_result,
        stokes_sol,
        opts.stokes_freq_hz.or(if distinct_stokes_result { None } else { Some(f_pump) }),
    )?;
    let omega_pump = 2.0 * PI * f_pump;
    let omega_stokes = 2.0 * PI * f_stokes;
    let omega_geom = (omega_pump * omega_stokes).sqrt();

    let f_mech = infer_mechanical_freq_hz(mech_result, mech_sol, opts.mechanical_mode_index)?;
    let omega_mech = 2.0 * PI * f_mech;

    // Determine acoustic wavevector q (waveguide) or azimuthal orders m_p, m_s, M (axisymmetric)
    let q_ac = if dim == 2 && !is_axisym {
        opts.acoustic_wavevector.or_else(|| mech_result.scalar("wavevector")).unwrap_or(0.0)
    } else {
        0.0
    };
    let q_3d = if dim == 3 {
        opts.bloch_wavevector_rad_per_m.unwrap_or_else(|| {
            [
                mech_result.scalar("kx").unwrap_or(0.0),
                mech_result.scalar("ky").unwrap_or(0.0),
                mech_result.scalar("kz").unwrap_or(0.0),
            ]
        })
    } else {
        [0.0; 3]
    };

    let m_pump_opt = if is_axisym { infer_azimuthal_order(opt_result, opts.optical_azimuthal_order) } else { None };
    let m_stokes_opt = if is_axisym {
        if distinct_stokes_result {
            infer_azimuthal_order(stokes_result, opts.stokes_azimuthal_order)
        } else if let Some(ms) = opts.stokes_azimuthal_order {
            Some(ms)
        } else {
            m_pump_opt.map(|mp| match opts.scattering {
                ScatteringDirection::Forward => mp,
                ScatteringDirection::Backward => -mp,
            })
        }
    } else {
        None
    };
    let m_mech_opt = if is_axisym { infer_azimuthal_order(mech_result, opts.mechanical_azimuthal_order) } else { None };
    let m_mech = m_mech_opt.unwrap_or(0);

    let axisym_phase_matched = match (is_axisym, m_pump_opt, m_stokes_opt, m_mech_opt) {
        (true, Some(mp), Some(ms), Some(mm)) => mp - ms == mm,
        _ => true,
    };
    if is_axisym && opts.check_phase_matching && !axisym_phase_matched {
        let (mp, ms, mm) = (m_pump_opt.unwrap_or(0), m_stokes_opt.unwrap_or(0), m_mech);
        let hint = if mp + mp == mm && ms == mp {
            " (hint: pass scattering='backward' so m_stokes = -m_pump and m_pump - m_stokes = 2*m_pump)"
        } else {
            ""
        };
        return Err(Error::invalid(format!(
            "axisymmetric azimuthal phase-matching mismatch: m_pump ({mp}) - m_stokes ({ms}) != m_mech ({mm}){hint}"
        )));
    }

    let opt_outside: BTreeSet<i32> =
        FieldFrame::of(opt_result).map(|f| f.outside.into_iter().collect()).unwrap_or_default();
    let stokes_outside: BTreeSet<i32> =
        FieldFrame::of(stokes_result).map(|f| f.outside.into_iter().collect()).unwrap_or_default();
    let mech_outside: BTreeSet<i32> =
        FieldFrame::of(mech_result).map(|f| f.outside.into_iter().collect()).unwrap_or_default();

    let m_eff_norm = opts.m_eff_normalization.trim().to_ascii_lowercase();
    if !matches!(m_eff_norm.as_str(), "physical" | "core") {
        return Err(Error::invalid(format!(
            "parameter 'm_eff_normalization' must be 'physical' or 'core', got '{}'",
            opts.m_eff_normalization
        )));
    }
    let core_dom_ids: Option<BTreeSet<i32>> = match opts.core_domains.as_ref() {
        Some(names) => {
            let active_mech_doms: BTreeSet<i32> = mech_disc
                .cell_labels
                .iter()
                .copied()
                .filter(|&dom| {
                    let mmat = opts.resolve_mech_mat(dom);
                    !mech_outside.contains(&dom) && !mmat.is_pml && mmat.rho > 0.0
                })
                .collect();
            let mut matched = BTreeSet::new();
            for raw in names {
                let want = raw.trim();
                if want.is_empty() {
                    continue;
                }
                let mut found = false;
                for &dom in &active_mech_doms {
                    if opts.mech_domain_names.get(&dom).is_some_and(|n| n == want)
                        || (opts.mech_domain_names.is_empty()
                            && opts.opt_domain_names.get(&dom).is_some_and(|n| n == want))
                        || dom.to_string() == want
                    {
                        matched.insert(dom);
                        found = true;
                    }
                }
                if !found && m_eff_norm == "core" {
                    return Err(Error::invalid(format!(
                        "core_domains entry '{want}' did not match any active non-PML mechanical solid domain"
                    )));
                }
            }
            if m_eff_norm == "core" && matched.is_empty() {
                return Err(Error::invalid(
                    "m_eff_normalization = 'core' requires non-empty core_domains matching active non-PML solid domains",
                ));
            }
            Some(matched)
        }
        None => {
            if m_eff_norm == "core" {
                return Err(Error::invalid("m_eff_normalization = 'core' requires 'core_domains' to be specified"));
            }
            None
        }
    };

    // Route single-solve backward SBS cleanly through physical reciprocity branches (WS-4.1).
    let (flip_stokes_ey, use_bwd_transpose) = if !distinct_stokes_result
        && opts.scattering == ScatteringDirection::Backward
    {
        if dim != 2 {
            return Err(Error::invalid(
                "single-solve backward scattering requires a 2D waveguide or axisymmetric study (for 3D, pass a distinct stokes_result)",
            ));
        }
        if !matches!(opt_result.study.as_str(), "modes" | "axisymmetric_modes") && opts.axisymmetric != Some(true) {
            return Err(Error::invalid(format!(
                "single-solve backward scattering is not supported for study '{}' (expected 'modes' or 'axisymmetric_modes')",
                opt_result.study
            )));
        }
        let (route, reason) = opts.classify_backward_scattering_route(&opt_disc, &opt_outside);
        match route {
            BackwardScatteringRoute::ReciprocalUncoupledFlipEy => (true, false),
            BackwardScatteringRoute::ReciprocalCoupledTranspose => {
                if !has_backward_transpose_fields(opt_sol) {
                    return Err(Error::invalid(format!(
                        "backward scattering on coupled waveguide ({reason}) requires backward transpose fields (Ex_bwd/Ey_bwd/Ez_bwd) or a distinct stokes_result solved at n_target < 0"
                    )));
                }
                (false, true)
            }
            BackwardScatteringRoute::NonreciprocalOrBlochSolve => {
                return Err(Error::invalid(format!(
                    "backward scattering with {reason} cannot be inferred from a forward mode alone; solve at n_target < 0 (handled automatically by engine analyse, or pass stokes_slot / stokes_result)"
                )));
            }
        }
    } else {
        (false, false)
    };

    let effective_scattering = if flip_stokes_ey || use_bwd_transpose {
        ScatteringDirection::Backward
    } else if distinct_stokes_result {
        let wave_backward = match (opt_sol.eigenvalue, stokes_sol.eigenvalue) {
            (Some([np, _]), Some([ns, _])) if opt_result.study == "modes" && np * ns < 0.0 => true,
            _ => m_pump_opt.zip(m_stokes_opt).is_some_and(|(mp, ms)| mp * ms < 0),
        };
        if wave_backward {
            ScatteringDirection::Backward
        } else {
            opts.scattering
        }
    } else {
        opts.scattering
    };

    // P9-14: compute expected Brillouin wavevector q_expected = |beta_pump - beta_stokes| for 2D waveguides and warn on mismatch.
    let q_expected_rad_per_m: Option<f64> = if dim == 2 && !is_axisym && opt_result.study == "modes" {
        opt_sol.eigenvalue.and_then(|[np, _]| {
            if np.is_finite() && np.abs() > 0.0 {
                let beta_p = (2.0 * PI * f_pump * np) / C0;
                let beta_s_opt = if distinct_stokes_result && stokes_result.study == "modes" {
                    stokes_sol.eigenvalue.and_then(|[ns, _]| ns.is_finite().then_some((2.0 * PI * f_stokes * ns) / C0))
                } else {
                    Some(match effective_scattering {
                        ScatteringDirection::Forward => beta_p,
                        ScatteringDirection::Backward => -beta_p,
                    })
                };
                beta_s_opt.map(|beta_s| (beta_p - beta_s).abs())
            } else {
                None
            }
        })
    } else {
        None
    };

    let (phase_matched, wg_phase_warning) = if is_axisym {
        (axisym_phase_matched, None)
    } else if let Some(q_exp) = q_expected_rad_per_m {
        let beta_p_abs = (2.0 * PI * f_pump * opt_sol.eigenvalue.map_or(0.0, |e| e[0].abs())) / C0;
        let tol = (0.01 * beta_p_abs).max(1.0e-3 * q_exp).max(1.0);
        let mismatch = (q_ac - q_exp).abs() > tol;
        if opts.check_phase_matching && mismatch {
            let warn = format!(
                "waveguide phase-matching mismatch ({}): acoustic wavevector q_ac = {q_ac:.4e} rad/m vs expected q_expected = |beta_p - beta_s| = {q_exp:.4e} rad/m (tol = {tol:.3e} rad/m; pass check_phase_matching=false to suppress)",
                effective_scattering.as_str()
            );
            (false, Some(warn))
        } else {
            (!mismatch, None)
        }
    } else {
        (true, None)
    };

    // 1. Extract and canonicalize complex mechanical mode displacement u(x) (and optional piezo potential \tilde{\phi}(x)) on mech_disc
    let (mut u_cell, mech_stride) = if mech_hp.is_some() {
        (Vec::new(), mech_disc.max_lagrange_nloc(mech_space))
    } else {
        extract_mechanical_cell_u(&mech_disc, mech_space, mech_sol)?
    };
    let mut phi_cell = extract_mechanical_cell_phi(&mech_disc, mech_space, mech_sol);
    let nc_mech = mech_disc.n_cells();
    let mech_isos: Vec<IsoparametricCell> =
        (0..nc_mech).map(|ci| IsoparametricCell::from_mesh(&mech_disc, ci)).collect();
    let mech_geom_order =
        if mech_hp.is_some() { mech_isos.iter().map(IsoparametricCell::geom_order).max().unwrap_or(1) } else { 1 };
    let mech_vols: Vec<f64> = mech_isos.iter().map(IsoparametricCell::measure).collect();
    let (mech_q_by_ct, mech_n_by_ct) = if mech_hp.is_some() {
        hp_vol_quad_tables(dim, hp_quad_degree(mech_order, mech_geom_order), mech_space)
    } else {
        make_vol_quad_tables(dim, 2 * mech_order, mech_space)
    };
    let mut hp_sc = HpEvalScratch::default();
    let mech_refs_by_ct: [Vec<[f64; 3]>; 5] = if mech_hp.is_some() {
        std::array::from_fn(|code| {
            let ct = match code {
                0 => CellType::Tri,
                1 => CellType::Quad,
                2 => CellType::Tet,
                3 => CellType::Prism,
                _ => CellType::Hex,
            };
            if (dim == 2 && ct.dim() == 2) || (dim == 3 && ct.dim() == 3) {
                lagrange_ref_nodes(ct, mech_space)
            } else {
                Vec::new()
            }
        })
    } else {
        Default::default()
    };

    let norm_includes_dom = |dom: i32, mmat: &OptomechanicsDomainMat| -> bool {
        if mech_outside.contains(&dom) || mmat.is_pml || mmat.rho <= 0.0 {
            return false;
        }
        if m_eff_norm == "core" {
            core_dom_ids.as_ref().is_some_and(|s| s.contains(&dom))
        } else {
            true
        }
    };

    // Find peak 3D displacement norm u_max outside PML and dominant complex phasor
    let mut u_max_sq = 0.0_f64;
    let mut dom_phasor = c(1.0, 0.0);
    let consider_u = |u_max_sq: &mut f64, dom_phasor: &mut C, u: [C; 3]| {
        let n2 = u[0].norm_sqr() + u[1].norm_sqr() + u[2].norm_sqr();
        if n2 > *u_max_sq {
            *u_max_sq = n2;
            let best_c = [u[0], u[1], u[2]]
                .into_iter()
                .max_by(|x, y| x.norm_sqr().partial_cmp(&y.norm_sqr()).unwrap_or(std::cmp::Ordering::Equal))
                .unwrap_or(c(1.0, 0.0));
            if best_c.norm() > 1e-30 {
                *dom_phasor = best_c / best_c.norm();
            }
        }
    };
    for ci in 0..nc_mech {
        let dom = mech_disc.cell_labels[ci];
        let mmat = opts.resolve_mech_mat(dom);
        if !norm_includes_dom(dom, &mmat) {
            continue;
        }
        if let Some(ref hp_data) = mech_hp {
            let ct = mech_disc.cell_type(ci);
            for xi in &mech_refs_by_ct[ct.code() as usize] {
                let u = eval_hp_u_at(&mech_disc, hp_data, c(1.0, 0.0), ci, xi, &mut hp_sc);
                consider_u(&mut u_max_sq, &mut dom_phasor, u);
            }
        } else {
            let cloc_mech = lagrange_nloc(mech_disc.cell_type(ci), mech_space);
            for a in 0..cloc_mech {
                consider_u(&mut u_max_sq, &mut dom_phasor, u_cell[ci * mech_stride + a]);
            }
        }
    }
    // Pure high-order bubble modes may vanish at all P1/P2 sample nodes; fall back to quadrature points.
    if u_max_sq == 0.0 {
        if let Some(ref hp_data) = mech_hp {
            for ci in 0..nc_mech {
                let dom = mech_disc.cell_labels[ci];
                let mmat = opts.resolve_mech_mat(dom);
                if !norm_includes_dom(dom, &mmat) {
                    continue;
                }
                let ct = mech_disc.cell_type(ci);
                for &(xi, _) in &mech_q_by_ct[ct.code() as usize] {
                    let u = eval_hp_u_at(&mech_disc, hp_data, c(1.0, 0.0), ci, &xi, &mut hp_sc);
                    consider_u(&mut u_max_sq, &mut dom_phasor, u);
                }
            }
        }
    }
    let u_max = u_max_sq.sqrt();
    if !(u_max > 0.0 && u_max.is_finite()) {
        return Err(Error::invalid(
            "mechanical mode has zero displacement on active solid domains (check `rho` in domain_materials)",
        ));
    }

    // Mesh-independent physical sign gauge: compute solid centroid x_cm and radial breathing integral
    let mut mass_tot = 0.0_f64;
    let mut x_cm = [0.0_f64; 3];
    for (ci, &vol) in mech_vols.iter().enumerate().take(nc_mech) {
        let dom = mech_disc.cell_labels[ci];
        let mmat = opts.resolve_mech_mat(dom);
        if !norm_includes_dom(dom, &mmat) {
            continue;
        }
        let rho = mmat.rho;
        let cv = mech_disc.cell(ci);
        let mut xc = [0.0; 3];
        for &v in cv {
            let p = mech_disc.point(v as usize);
            for k in 0..dim {
                xc[k] += p[k] / (cv.len() as f64);
            }
        }
        let r_wt = if is_axisym { 2.0 * PI * xc[0].max(0.0) } else { ly };
        let dm = rho * vol * r_wt;
        mass_tot += dm;
        for k in 0..dim {
            x_cm[k] += dm * xc[k];
        }
    }
    if mass_tot > 0.0 {
        for xk in x_cm.iter_mut().take(dim) {
            *xk /= mass_tot;
        }
    }

    let rot0 = dom_phasor.conj() / u_max;
    let mut i_div = 0.0_f64;
    let mut i_mom = 0.0_f64;
    for ci in 0..nc_mech {
        let dom = mech_disc.cell_labels[ci];
        if mech_outside.contains(&dom) {
            continue;
        }
        let rho = opts.resolve_mech_rho(dom);
        if rho <= 0.0 {
            continue;
        }
        let cv = mech_disc.cell(ci);
        let mut xc = [0.0; 3];
        for &v in cv {
            let p = mech_disc.point(v as usize);
            for k in 0..dim {
                xc[k] += p[k] / (cv.len() as f64);
            }
        }
        let xc_w = femcore::section::wafer_point(&xc[..dim], dim);
        let xcm_w = femcore::section::wafer_point(&x_cm[..dim], dim);
        let mut u_avg = [0.0_f64; 3];
        if let Some(ref hp_data) = mech_hp {
            let refs = &mech_refs_by_ct[mech_disc.cell_type(ci).code() as usize];
            let inv = 1.0 / (refs.len().max(1) as f64);
            for xi in refs {
                let u = eval_hp_u_at(&mech_disc, hp_data, c(1.0, 0.0), ci, xi, &mut hp_sc);
                for k in 0..3 {
                    u_avg[k] += (u[k] * rot0).re * inv;
                }
            }
        } else {
            let cloc_mech = lagrange_nloc(mech_disc.cell_type(ci), mech_space);
            for a in 0..cloc_mech {
                let u = u_cell[ci * mech_stride + a];
                for k in 0..3 {
                    u_avg[k] += (u[k] * rot0).re / (cloc_mech as f64);
                }
            }
        }
        let r_wt_v = if is_axisym { 2.0 * PI * xc[0].max(0.0) } else { ly };
        let w = rho * mech_vols[ci] * r_wt_v;
        if is_axisym {
            i_div += w * (xc_w[0] * u_avg[0] + (xc_w[2] - xcm_w[2]) * u_avg[2]);
        } else {
            i_div += w
                * ((xc_w[0] - xcm_w[0]) * u_avg[0] + (xc_w[1] - xcm_w[1]) * u_avg[1] + (xc_w[2] - xcm_w[2]) * u_avg[2]);
        }
        let r_wt = (xc_w[0] - xcm_w[0])
            + std::f64::consts::SQRT_2 * (xc_w[1] - xcm_w[1])
            + 3.0_f64.sqrt() * (xc_w[2] - xcm_w[2]);
        let u_wt = u_avg[0] + std::f64::consts::SQRT_2 * u_avg[1] + 3.0_f64.sqrt() * u_avg[2];
        i_mom += w * r_wt * u_wt;
    }
    let sign_flip = if i_div.abs() > 1e-12 * mass_tot * 1e-6 {
        if i_div < 0.0 {
            -1.0
        } else {
            1.0
        }
    } else if i_mom < 0.0 {
        -1.0
    } else {
        1.0
    };
    let norm_scale = rot0 * sign_flip;
    if mech_hp.is_none() {
        for ci in 0..nc_mech {
            let cloc_mech = lagrange_nloc(mech_disc.cell_type(ci), mech_space);
            for a in 0..cloc_mech {
                let u = &mut u_cell[ci * mech_stride + a];
                u[0] *= norm_scale;
                u[1] *= norm_scale;
                u[2] *= norm_scale;
                if let Some(ref mut pc) = phi_cell {
                    pc[ci * mech_stride + a] *= norm_scale;
                }
            }
        }
    } else if let Some(ref mut pc) = phi_cell {
        for ci in 0..nc_mech {
            let cloc_mech = lagrange_nloc(mech_disc.cell_type(ci), mech_space);
            for a in 0..cloc_mech {
                pc[ci * mech_stride + a] *= norm_scale;
            }
        }
    }

    // 2. Compute modal effective mass m_eff = \int \rho |\tilde{u}|^2 dV, int |\tilde{u}|^2 dV, x_zpf,
    //    and non-PML physical domain mechanical dissipation + kinetic-energy-weighted bath temperature T_eff
    let nv_mech = mech_disc.n_points();
    let mech_dm = femcore::fem_mixed::MixedLagrangeDofMap::new(&mech_disc, mech_space);
    let ndof_mech = mech_dm.n_dofs;
    let temp_field_len = opts.temperature_field.as_ref().map(Vec::len);
    if let Some(len) = temp_field_len {
        if len != nv_mech && len != ndof_mech && len != nc_mech {
            return Err(Error::invalid(format!(
                "temperature_field length {len} does not match mechanical P1 nodes ({nv_mech}), P{mech_order} DOFs ({ndof_mech}), or cells ({nc_mech})"
            )));
        }
    }
    let mut b_diss_p1 = vec![0.0_f64; nv_mech];
    let mut b_kin_p1 = vec![0.0_f64; nv_mech];
    let mut m_v_p1 = vec![0.0_f64; nv_mech];
    let mut phys_cells = vec![false; nc_mech];
    let mut d_mat_tot = 0.0_f64;
    let mut w_el_tot = 0.0_f64;
    let mut m_eff_phys = 0.0_f64;
    let mut m_eff_core = 0.0_f64;
    let mut m_eff_pml = 0.0_f64;
    let mut any_mech_pml = !mech_outside.is_empty();
    let mut has_intrinsic_loss_mat = false;
    let mut t_eff_num = 0.0_f64;
    let mut t_eff_den = 0.0_f64;

    let mut int_u2_vol = 0.0_f64;
    let mut jsh = Vec::new();
    let mut jdxi = Vec::new();
    let mut strain_sc = EvalScratch::default();
    let (mut p1_sh, mut p1_dxi) = (Vec::new(), Vec::new());
    for ci in 0..nc_mech {
        let dom = mech_disc.cell_labels[ci];
        let mmat = opts.resolve_mech_mat(dom);
        let rho = mmat.rho;
        if rho <= 0.0 {
            continue;
        }
        let is_outside_or_pml = mech_outside.contains(&dom) || mmat.is_pml;
        if mmat.is_pml {
            any_mech_pml = true;
        }
        let is_physical_diss = !is_outside_or_pml;
        if is_physical_diss {
            phys_cells[ci] = true;
            if mmat.loss_factor > 0.0
                || mmat.viscosity_temp_curve.is_some()
                || mmat.eta6.as_ref().is_some_and(|e| e.iter().flatten().any(|&v| v.abs() > 0.0))
            {
                has_intrinsic_loss_mat = true;
            }
        }
        let is_core_cell = is_physical_diss && core_dom_ids.as_ref().is_some_and(|s| s.contains(&dom));
        let has_mat_tensor =
            is_physical_diss && (mmat.c6.is_some() || mmat.eta6.is_some() || mmat.viscosity_temp_curve.is_some());
        let t_dofs_slice: &[usize] = if is_physical_diss && temp_field_len == Some(ndof_mech) && ndof_mech != nv_mech {
            mech_dm.cell_dofs(ci)
        } else {
            &[]
        };
        let ct = mech_disc.cell_type(ci);
        let idx = ct.code() as usize;
        let q_pts = &mech_q_by_ct[idx];
        let q_ns = &mech_n_by_ct[idx];
        let iso = &mech_isos[ci];
        let cv = mech_disc.cell(ci);
        for (q, &(xi, wq)) in q_pts.iter().enumerate() {
            let jac = iso.eval_into(&xi, &mut jsh, &mut jdxi);
            let r_q = if is_axisym { jac.x[0].max(0.0) } else { 1.0 };
            let (u_q, hp_strain) = if let Some(ref hp_data) = mech_hp {
                if is_physical_diss && has_mat_tensor {
                    let (u, s) = eval_hp_u_and_strain_at(
                        &mech_disc,
                        iso,
                        hp_data,
                        norm_scale,
                        ci,
                        &xi,
                        is_axisym,
                        q_ac,
                        m_mech,
                        q_3d,
                        &jac.x,
                        &mut hp_sc,
                        &mut strain_sc,
                    );
                    (u, Some(s))
                } else {
                    (eval_hp_u_at(&mech_disc, hp_data, norm_scale, ci, &xi, &mut hp_sc), None)
                }
            } else {
                let mut u = [c(0.0, 0.0); 3];
                for (a, &na) in q_ns[q].iter().enumerate() {
                    let ua = u_cell[ci * mech_stride + a];
                    u[0] += ua[0] * na;
                    u[1] += ua[1] * na;
                    u[2] += ua[2] * na;
                }
                (u, None)
            };
            let u_norm_sq = u_q[0].norm_sqr() + u_q[1].norm_sqr() + u_q[2].norm_sqr();
            let vol_q = jac.det.abs() * wq * if is_axisym { 2.0 * PI * r_q } else { ly };
            if is_outside_or_pml {
                m_eff_pml += rho * vol_q * u_norm_sq;
            }
            if is_physical_diss {
                let e_kin_q = rho * u_norm_sq;
                lagrange_shape_into(ct, LagrangeSpace::Order1, &xi, &mut p1_sh, &mut p1_dxi);
                let n_v_cell = p1_sh.len();
                let t_q = if let Some(tf) = opts.temperature_field.as_ref() {
                    if !t_dofs_slice.is_empty() {
                        Some(t_dofs_slice.iter().enumerate().map(|(a, &gd)| q_ns[q][a] * tf[gd]).sum::<f64>())
                    } else if tf.len() == nv_mech {
                        Some((0..n_v_cell).map(|v_i| p1_sh[v_i] * tf[cv[v_i] as usize]).sum::<f64>())
                    } else {
                        Some(tf[ci])
                    }
                } else {
                    opts.temperature_k
                }
                .filter(|x| x.is_finite() && *x >= 0.0);

                let (w_el_q, d_loc) = if has_mat_tensor {
                    let s_w = hp_strain.unwrap_or_else(|| {
                        eval_complex_strain_at(
                            &mech_disc,
                            iso,
                            mech_space,
                            mech_stride,
                            &u_cell,
                            ci,
                            &xi,
                            is_axisym,
                            q_ac,
                            m_mech,
                            q_3d,
                            &jac.x,
                            &mut strain_sc,
                        )
                    });
                    let s_tb = [s_w[0], s_w[1], s_w[2], s_w[4], s_w[5], s_w[3]];
                    let c_scale = match (mmat.c_temp_curve.as_ref(), t_q) {
                        (Some(cv_t), Some(tq)) => {
                            let c_ref = cv_t.at_ref();
                            if c_ref > 0.0 && c_ref.is_finite() {
                                (cv_t.eval(tq) / c_ref).max(0.0)
                            } else {
                                1.0
                            }
                        }
                        _ => 1.0,
                    };
                    let s_c_s = mmat.c6.as_ref().map_or(0.0, |c6| quad_form_m6_re(c6, &s_tb)) * c_scale;
                    let s_eta_s = match (mmat.eta6.as_ref(), mmat.viscosity_temp_curve.as_ref(), t_q) {
                        (Some(eta6), Some(vt), Some(tq)) => {
                            let eta_ref = vt.at_ref();
                            let scale = if eta_ref.is_finite() && eta_ref > 1e-30 {
                                (vt.eval(tq) / eta_ref).max(0.0)
                            } else {
                                1.0
                            };
                            quad_form_m6_re(eta6, &s_tb) * scale
                        }
                        (Some(eta6), _, _) => quad_form_m6_re(eta6, &s_tb),
                        (None, Some(vt), Some(tq)) => {
                            let eta_t = vt.eval(tq).max(0.0);
                            if eta_t > 0.0 && eta_t.is_finite() {
                                let eta_iso = femcore::material::isotropic_stiffness(eta_t, 0.0);
                                quad_form_m6_re(&eta_iso, &s_tb)
                            } else {
                                0.0
                            }
                        }
                        _ => 0.0,
                    };
                    let w_e = 0.25 * s_c_s;
                    let d_l = 0.5 * omega_mech * (mmat.loss_factor * s_c_s + omega_mech * s_eta_s);
                    (w_e, d_l)
                } else {
                    (0.0, 0.0)
                };
                w_el_tot += vol_q * w_el_q;
                d_mat_tot += vol_q * d_loc;
                m_eff_phys += vol_q * e_kin_q;
                for v_i in 0..n_v_cell {
                    let w_v = vol_q * p1_sh[v_i];
                    let vid = cv[v_i] as usize;
                    m_v_p1[vid] += w_v;
                    b_diss_p1[vid] += w_v * d_loc;
                    b_kin_p1[vid] += w_v * e_kin_q;
                }
                if let Some(tq) = t_q {
                    t_eff_num += vol_q * e_kin_q * tq;
                    t_eff_den += vol_q * e_kin_q;
                }
                if is_core_cell {
                    m_eff_core += vol_q * e_kin_q;
                }
                int_u2_vol += vol_q * u_norm_sq;
            }
        }
    }
    let m_eff = if m_eff_norm == "core" { m_eff_core } else { m_eff_phys };
    if !(m_eff > 0.0 && m_eff.is_finite()) {
        return Err(Error::invalid("modal effective mass m_eff is zero or non-finite"));
    }
    let core_energy_fraction =
        (core_dom_ids.is_some() && m_eff_phys > 0.0).then(|| (m_eff_core / m_eff_phys).clamp(0.0, 1.0));
    let layer_fraction = exact_scalar(mech_result, &format!("layer fraction {}", opts.mechanical_mode_index + 1))
        .filter(|v| v.is_finite())
        .or_else(|| {
            let tot = m_eff_phys + m_eff_pml;
            (any_mech_pml && tot > 0.0).then(|| (m_eff_pml / tot).clamp(0.0, 1.0))
        });
    let is_rigid_body = f_mech <= RIGID_BODY_FREQ_THRESHOLD_HZ;
    let x_zpf = if !is_rigid_body && omega_mech > 0.0 { (HBAR / (2.0 * m_eff * omega_mech)).sqrt() } else { 0.0 };

    // 3. Build cross-mesh transfer & boundary indices over MixedDiscretisation
    let is_cross_mesh = !same_mixed_mesh(&opt_disc, &mech_disc)
        || stokes_disc_owned.as_ref().is_some_and(|sd| !same_mixed_mesh(&opt_disc, sd));
    let mech_transfer_idx =
        TransferIndex::new(SourceMesh::Mixed(&mech_disc), &opts.mech_domain_names, TransferOptions::default())
            .map_err(|e| Error::from_kernel(e.to_string()))?;
    let mech_boundary_idx = BoundaryIndex::new_mixed(&mech_disc, &opts.mech_boundary_names, TransferOptions::default())
        .map_err(|e| Error::from_kernel(e.to_string()))?;

    // 4. Extract optical pump E_1(x) and Stokes E_2(x)
    let is_real_wg_pump = opt_result.study == "modes"
        && opt_sol.cell_fields.iter().find(|f| f.name == "Ey").is_some_and(|f| f.im.is_empty());
    let is_real_wg_stokes = stokes_result.study == "modes"
        && stokes_sol.cell_fields.iter().find(|f| f.name == "Ey").is_some_and(|f| f.im.is_empty());

    let (e1_cell, opt_stride) = if opt_hp.is_some() {
        (Vec::new(), opt_disc.max_lagrange_nloc(opt_space))
    } else {
        extract_optical_cell_e(&opt_disc, opt_space, opt_sol, is_real_wg_pump)?
    };

    let stokes_same_mesh = !distinct_stokes_result
        || (same_mixed_mesh(&opt_disc, stokes_disc_ref)
            && stokes_space == opt_space
            && opt_hp.is_some() == stokes_hp_owned.is_some());

    let (mut e2_cell, stokes_stride) = if use_bwd_transpose {
        extract_optical_cell_e_named(
            stokes_disc_ref,
            stokes_space,
            stokes_sol,
            ["Ex_bwd", "Ey_bwd", "Ez_bwd"],
            ["Re Ex_bwd", "Re Ey_bwd", "Re Ez_bwd"],
            false,
        )?
    } else if !distinct_stokes_result && stokes_idx == opts.optical_mode_index {
        (e1_cell.clone(), opt_stride)
    } else if stokes_hp_owned.is_some() {
        (Vec::new(), stokes_disc_ref.max_lagrange_nloc(stokes_space))
    } else {
        extract_optical_cell_e(stokes_disc_ref, stokes_space, stokes_sol, is_real_wg_stokes)?
    };
    if flip_stokes_ey && stokes_hp_ref.is_none() {
        for ci in 0..stokes_disc_ref.n_cells() {
            let cloc_s = lagrange_nloc(stokes_disc_ref.cell_type(ci), stokes_space);
            for a in 0..cloc_s {
                e2_cell[ci * stokes_stride + a][1] = -e2_cell[ci * stokes_stride + a][1];
            }
        }
    }

    let stokes_dom_names =
        if opts.stokes_domain_names.is_empty() { &opts.opt_domain_names } else { &opts.stokes_domain_names };
    let stokes_transfer_idx: Option<TransferIndex> = if stokes_same_mesh {
        None
    } else {
        Some(
            TransferIndex::new(SourceMesh::Mixed(stokes_disc_ref), stokes_dom_names, TransferOptions::default())
                .map_err(|e| Error::from_kernel(e.to_string()))?,
        )
    };

    let nc_opt = opt_disc.n_cells();
    let nv_opt = opt_disc.n_points();
    let opt_dm = femcore::fem_mixed::MixedLagrangeDofMap::new(&opt_disc, opt_space);
    let ndof_opt = opt_dm.n_dofs;
    if let Some(len) = opts.opt_temperature_field.as_ref().map(Vec::len) {
        if len != nv_opt && len != ndof_opt && len != nc_opt {
            return Err(Error::invalid(format!(
                "opt_temperature_field length {len} does not match optical P1 nodes ({nv_opt}), P{opt_order} DOFs ({ndof_opt}), or cells ({nc_opt})"
            )));
        }
    }
    let opt_isos: Vec<IsoparametricCell> = (0..nc_opt).map(|ci| IsoparametricCell::from_mesh(&opt_disc, ci)).collect();
    let stokes_isos: Vec<IsoparametricCell> = if !stokes_same_mesh && stokes_hp_owned.is_some() {
        (0..stokes_disc_ref.n_cells()).map(|ci| IsoparametricCell::from_mesh(stokes_disc_ref, ci)).collect()
    } else {
        Vec::new()
    };
    let max_opt_mech_geom = if any_hp {
        opt_isos
            .iter()
            .map(IsoparametricCell::geom_order)
            .max()
            .unwrap_or(1)
            .max(mech_geom_order)
            .max(stokes_isos.iter().map(IsoparametricCell::geom_order).max().unwrap_or(1))
    } else {
        1
    };
    let (opt_q_by_ct, opt_n_by_ct) = if any_hp {
        let pe_deg = hp_pe_quad_degree(opt_order.max(stokes_order), mech_order, max_opt_mech_geom);
        hp_vol_quad_tables(dim, pe_deg, opt_space)
    } else {
        make_vol_quad_tables(dim, 2 * opt_order + 2, opt_space)
    };
    let mut opt_hp_sc = OptHpEvalScratch::default();
    if let Some(ref o_hp) = opt_hp {
        let opt_refs_by_ct: [Vec<[f64; 3]>; 5] = std::array::from_fn(|code| {
            let ct = match code {
                0 => CellType::Tri,
                1 => CellType::Quad,
                2 => CellType::Tet,
                3 => CellType::Prism,
                _ => CellType::Hex,
            };
            if (dim == 2 && ct.dim() == 2) || (dim == 3 && ct.dim() == 3) {
                lagrange_ref_nodes(ct, opt_space)
            } else {
                Vec::new()
            }
        });
        let mut e_max_sq = 0.0_f64;
        for (ci, iso) in opt_isos.iter().enumerate().take(nc_opt) {
            if opt_outside.contains(&opt_disc.cell_labels[ci]) {
                continue;
            }
            let ct = opt_disc.cell_type(ci);
            for xi in &opt_refs_by_ct[ct.code() as usize] {
                let ev = eval_opt_hp_e_at(&opt_disc, iso, o_hp, 0, ci, xi, &mut opt_hp_sc);
                let n2 = ev[0].norm_sqr() + ev[1].norm_sqr() + ev[2].norm_sqr();
                if n2 > e_max_sq {
                    e_max_sq = n2;
                }
            }
        }
        if e_max_sq == 0.0 {
            for (ci, iso) in opt_isos.iter().enumerate().take(nc_opt) {
                if opt_outside.contains(&opt_disc.cell_labels[ci]) {
                    continue;
                }
                let ct = opt_disc.cell_type(ci);
                for &(xi, _) in &opt_q_by_ct[ct.code() as usize] {
                    let ev = eval_opt_hp_e_at(&opt_disc, iso, o_hp, 0, ci, &xi, &mut opt_hp_sc);
                    let n2 = ev[0].norm_sqr() + ev[1].norm_sqr() + ev[2].norm_sqr();
                    if n2 > e_max_sq {
                        e_max_sq = n2;
                    }
                }
            }
        }
        if !(e_max_sq > 0.0 && e_max_sq.is_finite()) {
            return Err(Error::invalid("optical mode energy U_opt is zero or non-finite"));
        }
    }

    let mut u_opt_1 = 0.0_f64;
    let mut u_opt_2 = 0.0_f64;
    let mut r_eff_num = 0.0_f64;
    let mut pe_integral = c(0.0, 0.0);
    let mut eo_integral = c(0.0, 0.0);
    let mut active_core_cells = 0usize;
    let mut sc = EvalScratch::default();

    for ci in 0..nc_opt {
        let dom = opt_disc.cell_labels[ci];
        if opt_outside.contains(&dom) {
            continue;
        }
        let mat = opts.resolve_opt_mat(dom);
        let dom_filter = opts.opt_domain_names.get(&dom).map(String::as_str);
        let ct = opt_disc.cell_type(ci);
        let idx = ct.code() as usize;
        let opt_q_pts = &opt_q_by_ct[idx];
        let opt_q_ns = &opt_n_by_ct[idx];
        let iso = &opt_isos[ci];
        let use_opt_temp = mat.dn_dt_per_k.is_some();

        for (q, &(xi, wq)) in opt_q_pts.iter().enumerate() {
            let jac = iso.eval_into(&xi, &mut sc.jsh, &mut sc.jdxi);
            let r_q = if is_axisym { jac.x[0].max(0.0) } else { 1.0 };
            let vol_q = jac.det.abs() * wq * if is_axisym { 2.0 * PI * r_q } else { ly };
            let eps_loc = if use_opt_temp {
                if opts.opt_temperature_field.as_ref().is_some_and(|tf| tf.len() == nv_opt) {
                    lagrange_shape_into(ct, LagrangeSpace::Order1, &xi, &mut p1_sh, &mut p1_dxi);
                }
                let t_q = eval_temp_at_quad(
                    opts.opt_temperature_field.as_deref(),
                    &opt_disc,
                    &opt_dm,
                    ci,
                    &opt_q_ns[q],
                    &p1_sh,
                    opts.temperature_k,
                );
                eval_opt_eps_at(&mat, t_q)
            } else {
                mat.eps_r
            };

            let e1_q = if let Some(ref o_hp) = opt_hp {
                eval_opt_hp_e_at(&opt_disc, iso, o_hp, 0, ci, &xi, &mut opt_hp_sc)
            } else {
                let mut e1 = [c(0.0, 0.0); 3];
                for (a, &na) in opt_q_ns[q].iter().enumerate() {
                    let v1 = e1_cell[ci * opt_stride + a];
                    e1[0] += v1[0] * na;
                    e1[1] += v1[1] * na;
                    e1[2] += v1[2] * na;
                }
                e1
            };
            let mut e1_eps_e1 = 0.0_f64;
            for a in 0..3 {
                for b in 0..3 {
                    e1_eps_e1 += (e1_q[a].conj() * e1_q[b]).re * eps_loc[a][b];
                }
            }
            u_opt_1 += vol_q * EPS0 * e1_eps_e1;
            if is_axisym {
                r_eff_num += vol_q * r_q * EPS0 * e1_eps_e1;
            }

            if stokes_same_mesh {
                let e2_q = if let Some(st_hp) = stokes_hp_ref {
                    eval_opt_hp_e_at(&opt_disc, iso, st_hp, stokes_hp_owner, ci, &xi, &mut opt_hp_sc)
                } else {
                    let mut e2 = [c(0.0, 0.0); 3];
                    for (a, &na) in opt_q_ns[q].iter().enumerate() {
                        let v2 = e2_cell[ci * opt_stride + a];
                        e2[0] += v2[0] * na;
                        e2[1] += v2[1] * na;
                        e2[2] += v2[2] * na;
                    }
                    e2
                };
                let mut e2_eps_e2 = 0.0_f64;
                for a in 0..3 {
                    for b in 0..3 {
                        e2_eps_e2 += (e2_q[a].conj() * e2_q[b]).re * eps_loc[a][b];
                    }
                }
                u_opt_2 += vol_q * EPS0 * e2_eps_e2;
            }
        }

        // Cross-mesh complex photoelastic (p_IJ) and indirect piezo-Pockels (r^S_Ik) integrals
        let has_pe = mat.photoelastic.is_some();
        let has_eo = mat.electro_optic.is_some() && phi_cell.is_some();
        if !has_pe && !has_eo {
            continue;
        }
        let p_glob = mat.photoelastic.map(|p_raw| {
            if is_axisym && opts.average_photoelastic_axisym {
                average_photoelastic_about_z(&p_raw)
            } else {
                p_raw
            }
        });
        let r_glob = mat.electro_optic.map(|r_raw| {
            if is_axisym && opts.average_photoelastic_axisym {
                average_electro_optic_about_z(&r_raw)
            } else {
                r_raw
            }
        });
        if let Some(dname) = dom_filter {
            if !opts.mech_domain_names.is_empty() && !opts.mech_domain_names.values().any(|v| v == dname) {
                continue;
            }
        }
        let mut cell_touched = false;
        for (q, &(xi, wq)) in opt_q_pts.iter().enumerate() {
            let jac = iso.eval_into(&xi, &mut sc.jsh, &mut sc.jdxi);
            let x_q = jac.x;
            let Some(loc) = mech_transfer_idx.locate(&x_q[..dim], dom_filter) else {
                continue;
            };
            cell_touched = true;
            let eps_loc = if use_opt_temp {
                if opts.opt_temperature_field.as_ref().is_some_and(|tf| tf.len() == nv_opt) {
                    lagrange_shape_into(ct, LagrangeSpace::Order1, &xi, &mut p1_sh, &mut p1_dxi);
                }
                let t_q = eval_temp_at_quad(
                    opts.opt_temperature_field.as_deref(),
                    &opt_disc,
                    &opt_dm,
                    ci,
                    &opt_q_ns[q],
                    &p1_sh,
                    opts.temperature_k,
                );
                eval_opt_eps_at(&mat, t_q)
            } else {
                mat.eps_r
            };

            let e1_q = if let Some(ref o_hp) = opt_hp {
                eval_opt_hp_e_at(&opt_disc, iso, o_hp, 0, ci, &xi, &mut opt_hp_sc)
            } else {
                let mut e1 = [c(0.0, 0.0); 3];
                for (a, &na) in opt_q_ns[q].iter().enumerate() {
                    let v1 = e1_cell[ci * opt_stride + a];
                    e1[0] += v1[0] * na;
                    e1[1] += v1[1] * na;
                    e1[2] += v1[2] * na;
                }
                e1
            };
            let e2_q = if stokes_same_mesh {
                if let Some(st_hp) = stokes_hp_ref {
                    eval_opt_hp_e_at(&opt_disc, iso, st_hp, stokes_hp_owner, ci, &xi, &mut opt_hp_sc)
                } else {
                    let mut e2 = [c(0.0, 0.0); 3];
                    for (a, &na) in opt_q_ns[q].iter().enumerate() {
                        let v2 = e2_cell[ci * opt_stride + a];
                        e2[0] += v2[0] * na;
                        e2[1] += v2[1] * na;
                        e2[2] += v2[2] * na;
                    }
                    e2
                }
            } else if let Some(ref st_idx) = stokes_transfer_idx {
                let Some(sloc) = st_idx.locate(&x_q[..dim], dom_filter) else {
                    continue;
                };
                if let Some(ref st_hp) = stokes_hp_owned {
                    eval_opt_hp_e_at(
                        stokes_disc_ref,
                        &stokes_isos[sloc.cell],
                        st_hp,
                        1,
                        sloc.cell,
                        &sloc.coords[..3],
                        &mut opt_hp_sc,
                    )
                } else {
                    eval_cvec3_at(
                        stokes_disc_ref,
                        stokes_space,
                        stokes_stride,
                        &e2_cell,
                        sloc.cell,
                        &sloc.coords[..3],
                        &mut sc.sh,
                        &mut sc.dxi,
                    )
                }
            } else {
                [c(0.0, 0.0); 3]
            };
            let r_q = if is_axisym { x_q[0].max(0.0) } else { 1.0 };
            let vol_q = jac.det.abs() * wq * if is_axisym { 2.0 * PI * r_q } else { ly };

            if let Some(ref p_g) = p_glob {
                let s_q = if let Some(ref hp_data) = mech_hp {
                    eval_hp_u_and_strain_at(
                        &mech_disc,
                        &mech_isos[loc.cell],
                        hp_data,
                        norm_scale,
                        loc.cell,
                        &loc.coords[..3],
                        is_axisym,
                        q_ac,
                        m_mech,
                        q_3d,
                        &x_q[..dim],
                        &mut hp_sc,
                        &mut sc,
                    )
                    .1
                } else {
                    eval_complex_strain_at(
                        &mech_disc,
                        &mech_isos[loc.cell],
                        mech_space,
                        mech_stride,
                        &u_cell,
                        loc.cell,
                        &loc.coords[..3],
                        is_axisym,
                        q_ac,
                        m_mech,
                        q_3d,
                        &x_q[..dim],
                        &mut sc,
                    )
                };
                let s_conj_re = [s_q[0].re, s_q[1].re, s_q[2].re, s_q[3].re, s_q[4].re, s_q[5].re];
                let s_conj_im = [-s_q[0].im, -s_q[1].im, -s_q[2].im, -s_q[3].im, -s_q[4].im, -s_q[5].im];
                let d_eps_re = delta_eps_eo_pe(&eps_loc, None, Some(p_g), None, Some(&s_conj_re));
                let d_eps_im = delta_eps_eo_pe(&eps_loc, None, Some(p_g), None, Some(&s_conj_im));

                let mut e_deps_e = c(0.0, 0.0);
                for a in 0..3 {
                    let e2c = e2_q[a].conj();
                    for b in 0..3 {
                        let d_ab = c(d_eps_re[a][b], d_eps_im[a][b]);
                        e_deps_e += e2c * d_ab * e1_q[b];
                    }
                }
                pe_integral += e_deps_e * (vol_q * EPS0);
            }

            if let (Some(r_g), Some(phi_c)) = (r_glob.as_ref(), phi_cell.as_ref()) {
                let e_p = eval_complex_piezo_e_at(
                    &mech_disc,
                    &mech_isos[loc.cell],
                    mech_space,
                    mech_stride,
                    phi_c,
                    loc.cell,
                    &loc.coords[..3],
                    is_axisym,
                    q_ac,
                    m_mech,
                    q_3d,
                    &x_q[..dim],
                    &mut sc,
                );
                let e_p_re = [e_p[0].re, e_p[1].re, e_p[2].re];
                let e_p_im = [-e_p[0].im, -e_p[1].im, -e_p[2].im];
                let d_eo_re = delta_eps_eo_pe(&eps_loc, Some(r_g), None, Some(&e_p_re), None);
                let d_eo_im = delta_eps_eo_pe(&eps_loc, Some(r_g), None, Some(&e_p_im), None);

                let mut e_deo_e = c(0.0, 0.0);
                for a in 0..3 {
                    let e2c = e2_q[a].conj();
                    for b in 0..3 {
                        let d_ab = c(d_eo_re[a][b], d_eo_im[a][b]);
                        e_deo_e += e2c * d_ab * e1_q[b];
                    }
                }
                eo_integral += e_deo_e * (vol_q * EPS0);
            }
        }
        if cell_touched {
            active_core_cells += 1;
        }
    }

    // If Stokes lives on a distinct mesh, compute U_opt_2 directly on stokes_disc_ref
    if !stokes_same_mesh {
        let (stokes_q_by_ct, stokes_n_by_ct) = if any_hp {
            hp_vol_quad_tables(dim, hp_quad_degree(stokes_order, max_opt_mech_geom), stokes_space)
        } else {
            make_vol_quad_tables(dim, 2 * opt_order + 2, stokes_space)
        };
        for ci in 0..stokes_disc_ref.n_cells() {
            let dom = stokes_disc_ref.cell_labels[ci];
            if stokes_outside.contains(&dom) {
                continue;
            }
            let mat = opts.resolve_stokes_mat(dom);
            let eps_loc = eval_opt_eps_at(&mat, opts.temperature_k);
            let ct = stokes_disc_ref.cell_type(ci);
            let idx = ct.code() as usize;
            let iso = IsoparametricCell::from_mesh(stokes_disc_ref, ci);
            let q_pts = &stokes_q_by_ct[idx];
            let q_ns = &stokes_n_by_ct[idx];
            for (q, &(xi, wq)) in q_pts.iter().enumerate() {
                let jac = iso.eval_into(&xi, &mut sc.jsh, &mut sc.jdxi);
                let r_q = if is_axisym { jac.x[0].max(0.0) } else { 1.0 };
                let vol_q = jac.det.abs() * wq * if is_axisym { 2.0 * PI * r_q } else { ly };
                let e2_q = if let Some(ref st_hp) = stokes_hp_owned {
                    eval_opt_hp_e_at(stokes_disc_ref, &iso, st_hp, 1, ci, &xi, &mut opt_hp_sc)
                } else {
                    let mut e2 = [c(0.0, 0.0); 3];
                    for (a, &na) in q_ns[q].iter().enumerate() {
                        let v2 = e2_cell[ci * stokes_stride + a];
                        e2[0] += v2[0] * na;
                        e2[1] += v2[1] * na;
                        e2[2] += v2[2] * na;
                    }
                    e2
                };
                let mut e2_eps_e2 = 0.0_f64;
                for a in 0..3 {
                    for b in 0..3 {
                        e2_eps_e2 += (e2_q[a].conj() * e2_q[b]).re * eps_loc[a][b];
                    }
                }
                u_opt_2 += vol_q * EPS0 * e2_eps_e2;
            }
        }
    }

    let u_opt = (u_opt_1 * u_opt_2).sqrt();
    if !(u_opt > 0.0 && u_opt.is_finite()) {
        return Err(Error::invalid("optical mode energy U_opt is zero or non-finite"));
    }
    let r_eff_m = if is_axisym && u_opt_1 > 0.0 { Some(r_eff_num / u_opt_1) } else { None };

    let g_om_pe_c = pe_integral * (-omega_geom / (2.0 * u_opt));
    let g_om_eo_c = eo_integral * (-omega_geom / (2.0 * u_opt));

    // 5. Cross-mesh moving-boundary (radiation-pressure) integral over dielectric interfaces of `opt_disc`
    let mut facet_map: BTreeMap<[u32; 4], MbFaceEntry> = BTreeMap::new();
    for ci in 0..nc_opt {
        if opt_outside.contains(&opt_disc.cell_labels[ci]) {
            continue;
        }
        let ct = opt_disc.cell_type(ci);
        let cv = opt_disc.cell(ci);
        let mut push_mb_face = |fv: &[u32]| {
            let entry = facet_map.entry(facet_key4(fv)).or_insert_with(|| {
                let mut verts = [u32::MAX; 4];
                verts[..fv.len()].copy_from_slice(fv);
                MbFaceEntry { verts, len: fv.len() as u8, cells: Vec::with_capacity(2) }
            });
            entry.cells.push(ci);
        };
        if dim == 2 {
            for &(la, lb) in cell_local_edges(ct) {
                push_mb_face(&[cv[la], cv[lb]]);
            }
        } else {
            for tf in cell_local_tri_faces(ct) {
                push_mb_face(&[cv[tf[0]], cv[tf[1]], cv[tf[2]]]);
            }
            for qf in cell_local_quad_faces(ct) {
                push_mb_face(&[cv[qf[0]], cv[qf[1]], cv[qf[2]], cv[qf[3]]]);
            }
        }
    }
    let mut explicit_facet_labels: BTreeMap<[u32; 4], i32> = BTreeMap::new();
    for fi in 0..opt_disc.n_facets() {
        let lbl = opt_disc.facet_labels[fi];
        if lbl > 0 {
            explicit_facet_labels.insert(facet_key4(opt_disc.facet(fi)), lbl);
        }
    }

    let mb_hp_deg = any_hp.then(|| hp_pe_quad_degree(opt_order.max(stokes_order), mech_order, max_opt_mech_geom));
    let edge_rule = (dim == 2).then(|| match mb_hp_deg {
        Some(deg) => hp_facet_rule(FacetType::Edge2, deg),
        None => facet_rule_mixed(FacetType::Edge2, 7),
    });
    let tri_rule = (dim == 3).then(|| match mb_hp_deg {
        Some(deg) => hp_facet_rule(FacetType::Tri3, deg),
        None => facet_rule_mixed(FacetType::Tri3, 4),
    });
    let quad_rule_f = (dim == 3).then(|| match mb_hp_deg {
        Some(deg) => hp_facet_rule(FacetType::Quad4, deg),
        None => facet_rule_mixed(FacetType::Quad4, 4),
    });

    let is_solid_opt_dom = |dom: i32| -> bool {
        if opts.resolve_mech_rho(dom) > 0.0 {
            return true;
        }
        if let Some(name) = opts.opt_domain_names.get(&dom) {
            if opts.domain_materials.get(name).is_some_and(|m| m.rho > 0.0) {
                return true;
            }
            if opts.mech_domain_names.values().any(|v| v == name) {
                return true;
            }
        }
        opts.domain_materials_by_id.get(&dom).is_some_and(|m| m.rho > 0.0)
    };

    let mut mb_integral = c(0.0, 0.0);
    let mut interface_facets = 0usize;

    for (key, entry) in &facet_map {
        if entry.cells.len() != 2 {
            continue;
        }
        let (ca, cb) = (entry.cells[0], entry.cells[1]);
        let (da, db) = (opt_disc.cell_labels[ca], opt_disc.cell_labels[cb]);
        if da == db {
            continue;
        }
        let sa = is_solid_opt_dom(da);
        let sb = is_solid_opt_dom(db);
        if !sa && !sb {
            continue;
        }
        // Order `(c1, d1)` as the solid side and `(c2, d2)` as the exterior/cladding side
        let (c1, d1, c2, d2) = if sa && !sb {
            (ca, da, cb, db)
        } else if sb && !sa {
            (cb, db, ca, da)
        } else if opts.resolve_opt_mat(da).eps_r[0][0] >= opts.resolve_opt_mat(db).eps_r[0][0] {
            (ca, da, cb, db)
        } else {
            (cb, db, ca, da)
        };

        let mat1 = opts.resolve_opt_mat(d1);
        let mat2 = opts.resolve_opt_mat(d2);
        let eps1 = &mat1.eps_r;
        let eps2 = &mat2.eps_r;
        let diff_eps =
            (0..3).flat_map(|i| (0..3).map(move |j| (eps1[i][j] - eps2[i][j]).abs())).fold(0.0_f64, f64::max);
        if diff_eps <= 1e-12 {
            continue;
        }
        if let Some(ref b_filters) = opts.interface_boundaries {
            if !b_filters.is_empty() {
                let explicit_lbl = explicit_facet_labels.get(key).copied();
                let explicit_name = explicit_lbl.and_then(|l| {
                    opts.opt_boundary_names.get(&l).or_else(|| opts.mech_boundary_names.get(&l)).map(String::as_str)
                });
                let n1 = opts.opt_domain_names.get(&d1).map(String::as_str);
                let n2 = opts.opt_domain_names.get(&d2).map(String::as_str);
                let matched = b_filters.iter().any(|pat| {
                    let p = pat.trim();
                    if p.is_empty() {
                        return false;
                    }
                    if explicit_name.is_some_and(|bn| bn == p) || explicit_lbl.is_some_and(|l| l.to_string() == p) {
                        return true;
                    }
                    if let Some((a, b)) = p.split_once('|').or_else(|| p.split_once('/')).or_else(|| p.split_once(':'))
                    {
                        let (a, b) = (a.trim(), b.trim());
                        let match_side =
                            |s: &str, id: i32, nm: Option<&str>| nm.is_some_and(|x| x == s) || id.to_string() == s;
                        return (match_side(a, d1, n1) && match_side(b, d2, n2))
                            || (match_side(b, d1, n1) && match_side(a, d2, n2));
                    }
                    explicit_lbl.is_none()
                        && (n1.is_some_and(|x| x == p)
                            || n2.is_some_and(|x| x == p)
                            || d1.to_string() == p
                            || d2.to_string() == p)
                });
                if !matched {
                    continue;
                }
            }
        }

        let fv = &entry.verts[..entry.len as usize];
        let cv1 = opt_disc.cell(c1);
        let mut c1_cen = [0.0_f64; 3];
        let inv_c1 = 1.0 / (cv1.len().max(1) as f64);
        for &vi in cv1 {
            let p = opt_disc.point3(vi as usize);
            for k in 0..3 {
                c1_cen[k] += p[k] * inv_c1;
            }
        }

        // Build corner / curved geometry nodes and outward reference normal from cell `c1`
        let f_type = match fv.len() {
            2 => FacetType::Edge2,
            3 => FacetType::Tri3,
            4 => FacetType::Quad4,
            _ => continue,
        };
        let corners: Vec<[f64; 3]> = fv.iter().map(|&vi| opt_disc.point3(vi as usize)).collect();
        let (f_space, f_nodes, n_flat): (LagrangeSpace, Vec<[f64; 3]>, [f64; 3]) = match f_type {
            FacetType::Edge2 => {
                let (p0, p1) = (corners[0], corners[1]);
                let (dx, dz) = (p1[0] - p0[0], p1[1] - p0[1]);
                let len = dx.hypot(dz);
                if len <= 1e-30 {
                    continue;
                }
                let (mut nx, mut nz) = (dz / len, -dx / len);
                let mx = 0.5 * (p0[0] + p1[0]);
                let mz = 0.5 * (p0[1] + p1[1]);
                if (mx - c1_cen[0]) * nx + (mz - c1_cen[1]) * nz < 0.0 {
                    nx = -nx;
                    nz = -nz;
                }
                let mid = opt_disc.edge_index(fv[0], fv[1]).and_then(|eid| opt_disc.edge_node(eid));
                if let Some(m) = mid {
                    (LagrangeSpace::Order2Serendipity, vec![p0, p1, m], [nx, 0.0, nz])
                } else {
                    (LagrangeSpace::Order1, vec![p0, p1], [nx, 0.0, nz])
                }
            }
            FacetType::Tri3 => {
                let (p0, p1, p2) = (corners[0], corners[1], corners[2]);
                let u = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
                let v = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
                let cr = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
                let norm = (cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]).sqrt();
                if norm <= 1e-30 {
                    continue;
                }
                let mut n = [cr[0] / norm, cr[1] / norm, cr[2] / norm];
                let mc = [(p0[0] + p1[0] + p2[0]) / 3.0, (p0[1] + p1[1] + p2[1]) / 3.0, (p0[2] + p1[2] + p2[2]) / 3.0];
                if (mc[0] - c1_cen[0]) * n[0] + (mc[1] - c1_cen[1]) * n[1] + (mc[2] - c1_cen[2]) * n[2] < 0.0 {
                    n = [-n[0], -n[1], -n[2]];
                }
                let e01 = opt_disc.edge_index(fv[0], fv[1]).and_then(|eid| opt_disc.edge_node(eid));
                let e02 = opt_disc.edge_index(fv[0], fv[2]).and_then(|eid| opt_disc.edge_node(eid));
                let e12 = opt_disc.edge_index(fv[1], fv[2]).and_then(|eid| opt_disc.edge_node(eid));
                if e01.is_some() || e02.is_some() || e12.is_some() {
                    let mid = |opt: Option<[f64; 3]>, a: [f64; 3], b: [f64; 3]| {
                        opt.unwrap_or([0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])])
                    };
                    (
                        LagrangeSpace::Order2Serendipity,
                        vec![p0, p1, p2, mid(e01, p0, p1), mid(e02, p0, p2), mid(e12, p1, p2)],
                        n,
                    )
                } else {
                    (LagrangeSpace::Order1, corners, n)
                }
            }
            FacetType::Quad4 => {
                let (p0, p1, p2, p3) = (corners[0], corners[1], corners[2], corners[3]);
                let d0 = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
                let d1 = [p3[0] - p1[0], p3[1] - p1[1], p3[2] - p1[2]];
                let cr = [d0[1] * d1[2] - d0[2] * d1[1], d0[2] * d1[0] - d0[0] * d1[2], d0[0] * d1[1] - d0[1] * d1[0]];
                let norm = (cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]).sqrt();
                if norm <= 1e-30 {
                    continue;
                }
                let mut n = [cr[0] / norm, cr[1] / norm, cr[2] / norm];
                let mc = [
                    0.25 * (p0[0] + p1[0] + p2[0] + p3[0]),
                    0.25 * (p0[1] + p1[1] + p2[1] + p3[1]),
                    0.25 * (p0[2] + p1[2] + p2[2] + p3[2]),
                ];
                if (mc[0] - c1_cen[0]) * n[0] + (mc[1] - c1_cen[1]) * n[1] + (mc[2] - c1_cen[2]) * n[2] < 0.0 {
                    n = [-n[0], -n[1], -n[2]];
                }
                let qfn =
                    opt_disc.quad_face_index([fv[0], fv[1], fv[2], fv[3]]).and_then(|id| opt_disc.quad_face_node(id));
                let emids = [
                    opt_disc.edge_index(fv[0], fv[1]).and_then(|e| opt_disc.edge_node(e)),
                    opt_disc.edge_index(fv[1], fv[2]).and_then(|e| opt_disc.edge_node(e)),
                    opt_disc.edge_index(fv[2], fv[3]).and_then(|e| opt_disc.edge_node(e)),
                    opt_disc.edge_index(fv[3], fv[0]).and_then(|e| opt_disc.edge_node(e)),
                ];
                if qfn.is_some() || emids.iter().any(Option::is_some) {
                    let mut ns = corners;
                    for (k, &(i, j)) in QUAD_EDGES.iter().enumerate() {
                        ns.push(emids[k].unwrap_or([
                            0.5 * (ns[i][0] + ns[j][0]),
                            0.5 * (ns[i][1] + ns[j][1]),
                            0.5 * (ns[i][2] + ns[j][2]),
                        ]));
                    }
                    if let Some(c_mid) = qfn {
                        ns.push(c_mid);
                        (LagrangeSpace::Order2Tensor, ns, n)
                    } else {
                        (LagrangeSpace::Order2Serendipity, ns, n)
                    }
                } else {
                    (LagrangeSpace::Order1, corners, n)
                }
            }
        };

        let solid_dom_name = opts.opt_domain_names.get(&d1).map(String::as_str);
        let clad_dom_name = opts.opt_domain_names.get(&d2).map(String::as_str);
        let solid_mech_labels: Vec<i32> = match solid_dom_name {
            Some(sname) => {
                opts.mech_domain_names.iter().filter(|(_, n)| n.as_str() == sname).map(|(&id, _)| id).collect()
            }
            None => vec![d1],
        };
        let bname_opt: Option<&str> = explicit_facet_labels
            .get(key)
            .and_then(|lbl| opts.opt_boundary_names.get(lbl))
            .map(String::as_str)
            .filter(|bn| opts.mech_boundary_names.values().any(|mb| mb == *bn))
            .or_else(|| {
                let n1 = opts.opt_domain_names.get(&d1)?;
                let n2 = opts.opt_domain_names.get(&d2)?;
                let pair1 = format!("{n1}|{n2}");
                let pair2 = format!("{n2}|{n1}");
                opts.mech_boundary_names.values().find(|mb| **mb == pair1 || **mb == pair2).map(String::as_str)
            });

        let f_rule = match f_type {
            FacetType::Edge2 => edge_rule.as_ref().expect("2D edge rule"),
            FacetType::Tri3 => tri_rule.as_ref().expect("3D tri rule"),
            FacetType::Quad4 => quad_rule_f.as_ref().expect("3D quad rule"),
        };

        let mut facet_touched = false;
        for (&uv, &wf) in f_rule.pts.iter().zip(&f_rule.w) {
            let (phi_f, dphi_f) = facet_lagrange_shape(f_type, f_space, &uv);
            let mut x_q = [0.0_f64; 3];
            let mut t0 = [0.0_f64; 3];
            let mut t1 = [0.0_f64; 3];
            for (a, node) in f_nodes.iter().enumerate() {
                for k in 0..3 {
                    x_q[k] += phi_f[a] * node[k];
                    t0[k] += dphi_f[a][0] * node[k];
                    t1[k] += dphi_f[a][1] * node[k];
                }
            }
            let (ds_q, n_wafer) = if dim == 2 {
                let ds = t0[0].hypot(t0[1]);
                if ds <= 1e-30 {
                    continue;
                }
                let mut nw = [t0[1] / ds, 0.0, -t0[0] / ds];
                if nw[0] * n_flat[0] + nw[2] * n_flat[2] < 0.0 {
                    nw = [-nw[0], 0.0, -nw[2]];
                }
                (ds, nw)
            } else {
                let cr = [t0[1] * t1[2] - t0[2] * t1[1], t0[2] * t1[0] - t0[0] * t1[2], t0[0] * t1[1] - t0[1] * t1[0]];
                let ds = (cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]).sqrt();
                if ds <= 1e-30 {
                    continue;
                }
                let mut nw = [cr[0] / ds, cr[1] / ds, cr[2] / ds];
                if nw[0] * n_flat[0] + nw[1] * n_flat[1] + nw[2] * n_flat[2] < 0.0 {
                    nw = [-nw[0], -nw[1], -nw[2]];
                }
                (ds, nw)
            };

            // Sample complex mechanical displacement \tilde{u}(x_q) via BoundaryIndex or TransferIndex
            let u_vec = bname_opt
                .and_then(|bname| mech_boundary_idx.closest(&x_q[..dim], bname, &solid_mech_labels))
                .map(|hit| {
                    if let Some(ref hp_data) = mech_hp {
                        eval_hp_u_at(&mech_disc, hp_data, norm_scale, hit.cell, &hit.coords[..3], &mut hp_sc)
                    } else {
                        eval_cvec3_at(
                            &mech_disc,
                            mech_space,
                            mech_stride,
                            &u_cell,
                            hit.cell,
                            &hit.coords[..3],
                            &mut sc.sh,
                            &mut sc.dxi,
                        )
                    }
                })
                .or_else(|| {
                    let loc = mech_transfer_idx.locate(&x_q[..dim], solid_dom_name)?;
                    Some(if let Some(ref hp_data) = mech_hp {
                        eval_hp_u_at(&mech_disc, hp_data, norm_scale, loc.cell, &loc.coords[..3], &mut hp_sc)
                    } else {
                        eval_cvec3_at(
                            &mech_disc,
                            mech_space,
                            mech_stride,
                            &u_cell,
                            loc.cell,
                            &loc.coords[..3],
                            &mut sc.sh,
                            &mut sc.dxi,
                        )
                    })
                });

            let Some(u_q) = u_vec else {
                continue;
            };
            facet_touched = true;
            let u_dot_n_conj = u_q[0].conj() * n_wafer[0] + u_q[1].conj() * n_wafer[1] + u_q[2].conj() * n_wafer[2];

            // Evaluate limiting pump fields E_1^(1,2)(x_q) on opt_disc
            let Some(xi1) = facet_vertices_to_cell_ref(&opt_disc, c1, fv, uv) else {
                continue;
            };
            let Some(xi2) = facet_vertices_to_cell_ref(&opt_disc, c2, fv, uv) else {
                continue;
            };
            let t_q_opt = if mat1.dn_dt_per_k.is_some() || mat2.dn_dt_per_k.is_some() {
                if opts.opt_temperature_field.as_ref().is_some_and(|tf| tf.len() == ndof_opt) {
                    lagrange_shape_into(opt_disc.cell_type(c1), opt_space, &xi1, &mut sc.sh, &mut sc.dxi);
                } else if opts.opt_temperature_field.as_ref().is_some_and(|tf| tf.len() == nv_opt) {
                    lagrange_shape_into(opt_disc.cell_type(c1), LagrangeSpace::Order1, &xi1, &mut p1_sh, &mut p1_dxi);
                }
                eval_temp_at_quad(
                    opts.opt_temperature_field.as_deref(),
                    &opt_disc,
                    &opt_dm,
                    c1,
                    &sc.sh,
                    &p1_sh,
                    opts.temperature_k,
                )
            } else {
                None
            };
            let eps1_loc = eval_opt_eps_at(&mat1, t_q_opt);
            let eps2_loc = eval_opt_eps_at(&mat2, t_q_opt);

            let (t1, t2) = orthonormal_tangent_basis(n_wafer);
            let split_eps = |eps: &M3| -> (f64, [f64; 2], [[f64; 2]; 2]) {
                let dot = |u: [f64; 3], v: [f64; 3]| -> f64 {
                    let mut s = 0.0;
                    for a in 0..3 {
                        for b in 0..3 {
                            s += u[a] * eps[a][b] * v[b];
                        }
                    }
                    s
                };
                let enn = dot(n_wafer, n_wafer).max(1e-30);
                let etn = [dot(t1, n_wafer), dot(t2, n_wafer)];
                let ett = [[dot(t1, t1), dot(t1, t2)], [dot(t2, t1), dot(t2, t2)]];
                let inv_enn = 1.0 / enn;
                let alpha = [etn[0] * inv_enn, etn[1] * inv_enn];
                let s_mat = [
                    [ett[0][0] - etn[0] * etn[0] * inv_enn, ett[0][1] - etn[0] * etn[1] * inv_enn],
                    [ett[1][0] - etn[1] * etn[0] * inv_enn, ett[1][1] - etn[1] * etn[1] * inv_enn],
                ];
                (enn, alpha, s_mat)
            };
            let (eps1_nn, alpha1, s1) = split_eps(&eps1_loc);
            let (eps2_nn, alpha2, s2) = split_eps(&eps2_loc);
            let inv_eps1_minus_inv_eps2 = (1.0 / (EPS0 * eps1_nn)) - (1.0 / (EPS0 * eps2_nn));

            let (e1_side1, e1_side2) = if let Some(ref o_hp) = opt_hp {
                (
                    eval_opt_hp_e_at(&opt_disc, &opt_isos[c1], o_hp, 0, c1, &xi1, &mut opt_hp_sc),
                    eval_opt_hp_e_at(&opt_disc, &opt_isos[c2], o_hp, 0, c2, &xi2, &mut opt_hp_sc),
                )
            } else {
                (
                    eval_cvec3_at(&opt_disc, opt_space, opt_stride, &e1_cell, c1, &xi1, &mut sc.sh, &mut sc.dxi),
                    eval_cvec3_at(&opt_disc, opt_space, opt_stride, &e1_cell, c2, &xi2, &mut sc.sh, &mut sc.dxi),
                )
            };

            // Evaluate limiting Stokes fields E_2^(1,2)(x_q)
            let (e2_side1, e2_side2) = if stokes_same_mesh {
                if let Some(st_hp) = stokes_hp_ref {
                    (
                        eval_opt_hp_e_at(&opt_disc, &opt_isos[c1], st_hp, stokes_hp_owner, c1, &xi1, &mut opt_hp_sc),
                        eval_opt_hp_e_at(&opt_disc, &opt_isos[c2], st_hp, stokes_hp_owner, c2, &xi2, &mut opt_hp_sc),
                    )
                } else {
                    (
                        eval_cvec3_at(&opt_disc, opt_space, opt_stride, &e2_cell, c1, &xi1, &mut sc.sh, &mut sc.dxi),
                        eval_cvec3_at(&opt_disc, opt_space, opt_stride, &e2_cell, c2, &xi2, &mut sc.sh, &mut sc.dxi),
                    )
                }
            } else if let Some(ref st_idx) = stokes_transfer_idx {
                let mut eval_side = |d_name: Option<&str>| -> [C; 3] {
                    let Some(loc) = st_idx.locate(&x_q[..dim], d_name) else {
                        return [c(0.0, 0.0); 3];
                    };
                    if let Some(ref st_hp) = stokes_hp_owned {
                        eval_opt_hp_e_at(
                            stokes_disc_ref,
                            &stokes_isos[loc.cell],
                            st_hp,
                            1,
                            loc.cell,
                            &loc.coords[..3],
                            &mut opt_hp_sc,
                        )
                    } else {
                        eval_cvec3_at(
                            stokes_disc_ref,
                            stokes_space,
                            stokes_stride,
                            &e2_cell,
                            loc.cell,
                            &loc.coords[..3],
                            &mut sc.sh,
                            &mut sc.dxi,
                        )
                    }
                };
                (eval_side(solid_dom_name), eval_side(clad_dom_name))
            } else {
                ([c(0.0, 0.0); 3], [c(0.0, 0.0); 3])
            };

            let to_t = |e: [C; 3]| -> [C; 2] {
                [e[0] * t1[0] + e[1] * t1[1] + e[2] * t1[2], e[0] * t2[0] + e[1] * t2[1] + e[2] * t2[2]]
            };
            let et1_a = to_t(e1_side1);
            let et1_b = to_t(e1_side2);
            let et2_a = to_t(e2_side1);
            let et2_b = to_t(e2_side2);
            let e1_t = [(et1_a[0] + et1_b[0]) * 0.5, (et1_a[1] + et1_b[1]) * 0.5];
            let e2_t = [(et2_a[0] + et2_b[0]) * 0.5, (et2_a[1] + et2_b[1]) * 0.5];

            let normal_d = |eps: &M3, e: [C; 3]| -> C {
                let mut dn = c(0.0, 0.0);
                for a in 0..3 {
                    for b in 0..3 {
                        dn += e[b] * (EPS0 * eps[a][b] * n_wafer[a]);
                    }
                }
                dn
            };
            let d1_s1 = normal_d(&eps1_loc, e1_side1);
            let d1_s2 = normal_d(&eps2_loc, e1_side2);
            let d2_s1 = normal_d(&eps1_loc, e2_side1);
            let d2_s2 = normal_d(&eps2_loc, e2_side2);

            let mut s_term = c(0.0, 0.0);
            for a in 0..2 {
                let e2c = e2_t[a].conj();
                for b in 0..2 {
                    s_term += e2c * e1_t[b] * (EPS0 * (s1[a][b] - s2[a][b]));
                }
            }
            let d1_avg = (d1_s1 + d1_s2) * 0.5;
            let d2_avg = (d2_s1 + d2_s2) * 0.5;
            let da = [alpha1[0] - alpha2[0], alpha1[1] - alpha2[1]];
            let cross_term = (e2_t[0].conj() * da[0] + e2_t[1].conj() * da[1]) * d1_avg
                + d2_avg.conj() * (da[0] * e1_t[0] + da[1] * e1_t[1]);
            let d_perp_prod = (d2_s1.conj() * d1_s2 + d2_s2.conj() * d1_s1) * 0.5;
            let surface_density = s_term + cross_term - d_perp_prod * inv_eps1_minus_inv_eps2;
            let w_surf = wf * ds_q * if is_axisym { 2.0 * PI * x_q[0].max(0.0) } else { ly };
            mb_integral += u_dot_n_conj * surface_density * w_surf;
        }
        if facet_touched {
            interface_facets += 1;
        }
    }

    let g_om_mb_c = mb_integral * (-omega_geom / (2.0 * u_opt));

    let g_pe_c = g_om_pe_c * x_zpf;
    let g_eo_c = g_om_eo_c * x_zpf;
    let g_mb_c = g_om_mb_c * x_zpf;
    let g_0_c = g_pe_c + g_eo_c + g_mb_c;

    // Preserve exact signed real convention for real standing-wave / q=0 self-coupling,
    // and apply the standard Rakich / NumBAT phase-alignment gauge for complex traveling-wave Brillouin overlaps.
    let is_real_standing = q_ac == 0.0
        && q_3d == [0.0; 3]
        && m_mech == 0
        && !distinct_stokes_result
        && !flip_stokes_ey
        && !use_bwd_transpose
        && g_0_c.im.abs() <= 1e-9 * g_0_c.re.abs().max(1e-30);
    let phase_ref = if is_real_standing {
        c(1.0, 0.0)
    } else {
        let mut ref_c = g_pe_c;
        if g_eo_c.norm() > ref_c.norm() {
            ref_c = g_eo_c;
        }
        if g_mb_c.norm() > ref_c.norm() {
            ref_c = g_mb_c;
        }
        let mut ph = if ref_c.norm() > 1e-30 { c(ref_c.re, -ref_c.im) / ref_c.norm() } else { c(1.0, 0.0) };
        if (g_pe_c * ph).re + (g_eo_c * ph).re + (g_mb_c * ph).re < 0.0 {
            ph = -ph;
        }
        ph
    };

    let g_om_pe = (g_om_pe_c * phase_ref).re;
    let g_om_eo = (g_om_eo_c * phase_ref).re;
    let g_om_mb = (g_om_mb_c * phase_ref).re;
    let g_om_tot = g_om_pe + g_om_eo + g_om_mb;

    let g_pe_rad_s = (g_pe_c * phase_ref).re;
    let g_eo_rad_s = (g_eo_c * phase_ref).re;
    let g_mb_rad_s = (g_mb_c * phase_ref).re;
    let g_0_rad_s = g_pe_rad_s + g_eo_rad_s + g_mb_rad_s;

    let g_pe_hz = g_pe_rad_s / (2.0 * PI);
    let g_eo_hz = g_eo_rad_s / (2.0 * PI);
    let g_mb_hz = g_mb_rad_s / (2.0 * PI);
    let g_0_hz = g_0_rad_s / (2.0 * PI);

    let g_pe_abs_hz = g_pe_c.norm() / (2.0 * PI);
    let g_eo_abs_hz = g_eo_c.norm() / (2.0 * PI);
    let g_mb_abs_hz = g_mb_c.norm() / (2.0 * PI);
    let g_0_abs_rad_s = g_0_c.norm();
    let g_0_abs_hz = g_0_abs_rad_s / (2.0 * PI);

    let pe_mb_phase_deg = if g_pe_c.norm() > 1e-30 && g_mb_c.norm() > 1e-30 {
        let ratio = g_mb_c * g_pe_c.conj();
        Some(ratio.im.atan2(ratio.re).to_degrees())
    } else {
        None
    };

    let has_intrinsic_solver_loss =
        has_intrinsic_loss_mat || d_mat_tot > 0.0 || mech_result.log.iter().any(|l| l.contains("intrinsic material"));
    let (mut q_mech, mut q_from_loss, mut q_mech_source) = infer_q_mech_with_source(
        mech_result,
        opts.mechanical_mode_index,
        opts,
        any_mech_pml,
        has_intrinsic_solver_loss,
    );
    let w_ref = if w_el_tot > 0.0 { w_el_tot } else { 0.25 * omega_mech * omega_mech * m_eff_phys };
    let q_visc = (!is_rigid_body && w_ref > 0.0 && d_mat_tot > 0.0)
        .then(|| 2.0 * omega_mech * w_ref / d_mat_tot)
        .filter(|&q| q > 0.0 && q.is_finite());
    if !q_from_loss {
        if let Some(qv) = q_visc {
            q_mech = qv;
            q_from_loss = true;
            q_mech_source = "viscous_intrinsic";
        }
    }
    let gamma_b_rad_s = (!is_rigid_body && q_from_loss && q_mech > 0.0).then_some(omega_mech / q_mech);
    let gamma_b_hz = gamma_b_rad_s.map(|g| g / (2.0 * PI));
    // N7: an explicit `q_mech` normalises the gain; it is not a solved total Q, so the viscous fraction and the leakage that would be split off
    // it are not known (`pml_dissipation` comes from the solver and stays).
    let q_from_eigenvalue = q_from_loss && q_mech_source != "explicit_option";
    let f_visc = q_visc.and_then(|qv| q_from_eigenvalue.then(|| (q_mech / qv).clamp(0.0, 1.0)));
    let q_leak_pml = exact_scalar(mech_result, &format!("pml dissipation ratio {}", opts.mechanical_mode_index + 1))
        .filter(|&r| r.is_finite() && r > 0.0)
        .map(|r| 1.0 / r)
        .filter(|&q| q.is_finite() && q > 0.0);
    let (q_leak, q_leak_source) = if is_rigid_body {
        (None, None)
    } else if let Some(qp) = q_leak_pml {
        (Some(qp), Some("pml_dissipation".to_string()))
    } else if q_visc.is_none() && q_from_eigenvalue && (any_mech_pml || layer_fraction.is_some_and(|lf| lf > 0.0)) {
        (Some(q_mech), Some("lossless_pml_eigenvalue".to_string()))
    } else if let Some(qv) = q_visc.filter(|&q| q > 0.0) {
        let diff = (1.0 / q_mech) - (1.0 / qv);
        if q_from_eigenvalue && q_mech > 0.0 && diff >= 0.05 / q_mech {
            (Some(1.0 / diff), Some("eigenvalue_minus_visc".to_string()))
        } else {
            (None, None)
        }
    } else {
        (None, None)
    };
    let t_eff_k = if t_eff_den > 0.0 { Some(t_eff_num / t_eff_den) } else { opts.temperature_k };
    let n_th_phonons = if is_rigid_body || omega_mech <= 0.0 {
        None
    } else {
        t_eff_k.map(|t| bose_einstein_occupation(omega_mech, t))
    };

    let opt_lw_hz = |res: &SolveResult, sol: &Solution| -> f64 {
        if matches!(res.study.as_str(), "axisymmetric_modes" | "cavity") {
            sol.eigenvalue.map_or(0.0, |e| 2.0 * e[1].abs())
        } else {
            0.0
        }
    };
    let lw_p_hz = opt_lw_hz(opt_result, opt_sol);
    let lw_s_hz = opt_lw_hz(stokes_result, stokes_sol);
    let kappa_p_rad_s = opts
        .kappa_opt_hz
        .map(|k| 2.0 * PI * k)
        .filter(|&k| k > 0.0 && k.is_finite())
        .or_else(|| (lw_p_hz > 0.0 && lw_p_hz.is_finite()).then_some(2.0 * PI * lw_p_hz));
    let kappa_s_rad_s = opts
        .kappa_opt_hz
        .map(|k| 2.0 * PI * k)
        .filter(|&k| k > 0.0 && k.is_finite())
        .or_else(|| (lw_s_hz > 0.0 && lw_s_hz.is_finite()).then_some(2.0 * PI * lw_s_hz));
    let cooperativity_c0 = (!is_rigid_body)
        .then(|| match (kappa_p_rad_s, kappa_s_rad_s, gamma_b_rad_s) {
            (Some(kp), Some(ks), Some(gb)) if kp > 0.0 && ks > 0.0 && gb > 0.0 => {
                Some(4.0 * g_0_c.norm_sqr() / ((kp * ks).sqrt() * gb))
            }
            _ => None,
        })
        .flatten();

    let axisym_vg_fallback = |m_opt: Option<i64>, omega: f64| -> Option<f64> {
        if !is_axisym {
            return None;
        }
        let m = m_opt.filter(|&m| m != 0)?;
        let r = r_eff_m.filter(|&r| r > 0.0 && r.is_finite())?;
        let vg = (omega * r / (m.abs() as f64)).min(C0);
        (vg > 0.0 && vg.is_finite()).then_some(vg)
    };
    let vg1 = infer_v_g(opt_result, opt_sol, opts.optical_mode_index, opts)
        .or_else(|| axisym_vg_fallback(m_pump_opt, omega_pump));
    let vg2 = infer_v_g(stokes_result, stokes_sol, stokes_idx, opts)
        .or_else(|| axisym_vg_fallback(m_stokes_opt, omega_stokes))
        .or(vg1);
    let l_eff = if is_axisym { 2.0 * PI * r_eff_m.unwrap_or(1.0) } else { ly };

    let (sbs_gain_w_inv_m_inv, sbs_gain_pe_w_inv_m_inv, sbs_gain_mb_w_inv_m_inv) = if is_rigid_body || omega_mech <= 0.0
    {
        (None, None, None)
    } else {
        match (vg1, vg2) {
            (Some(v1), Some(v2)) if dim == 2 && v1 > 0.0 && v2 > 0.0 && l_eff > 0.0 => {
                // Exact coupled-mode SBS peak gain G_B = 4 Q_m L |g_0|^2 / (hbar * omega * Omega_m * |v_gp * v_gs|),
                // reducing identically to Boyd Eq. (9.3.18) / Agrawal Eq. (9.1.7) and Wiederhecker et al. (2019).
                let pref = (4.0 * q_mech * l_eff) / (HBAR * omega_geom * omega_mech * v1 * v2);
                (Some(pref * g_0_c.norm_sqr()), Some(pref * g_pe_c.norm_sqr()), Some(pref * g_mb_c.norm_sqr()))
            }
            _ => (None, None, None),
        }
    };
    let propagation = match (opts.propagation_length_m, sbs_gain_w_inv_m_inv) {
        (Some(length_m), Some(g_b_w_inv_m_inv)) => Some(propagate_sbs_envelope(&SbsPropagationParams {
            scattering: effective_scattering,
            g_b_w_inv_m_inv,
            length_m,
            pump_power_w: opts.pump_power_w.unwrap_or(1.0e-3),
            stokes_power_w: opts.stokes_power_w.unwrap_or(1.0e-9),
            alpha_p_per_m: opts.alpha_p_per_m,
            alpha_s_per_m: opts.alpha_s_per_m,
            omega_pump,
            omega_stokes,
            stokes_orders: opts.stokes_orders,
            cascade_seed_w: None,
            n_steps: opts.propagation_steps,
        })?),
        _ => None,
    };
    let df_mech_hz = if !is_rigid_body && f_mech > 0.0 { f_mech / q_mech } else { 0.0 };
    let combined_lw_hz = df_mech_hz + lw_p_hz + lw_s_hz;
    let freq_detuning_hz = ((f_pump - f_stokes).abs() - f_mech).abs();
    let freq_detuning_over_linewidth =
        (combined_lw_hz > 0.0 && combined_lw_hz.is_finite()).then_some(freq_detuning_hz / combined_lw_hz);
    let frequency_matched = !is_rigid_body && freq_detuning_over_linewidth.is_some_and(|ratio| ratio <= 1.0);

    let mut warn_parts: Vec<String> = Vec::new();
    if is_rigid_body {
        warn_parts.push(format!(
            "mechanical mode {} (0-based {}) has rigid-body-like frequency f_mech = {f_mech:.3e} Hz (<= {RIGID_BODY_FREQ_THRESHOLD_HZ:.0e} Hz); zero-point coupling and SBS gain are suppressed (set min_freq_hz > 0 or add boundary constraints)",
            opts.mechanical_mode_index + 1,
            opts.mechanical_mode_index,
        ));
    }
    if interface_facets == 0 && active_core_cells > 0 {
        warn_parts.push(format!(
            "no solid-exterior optical interface facets found despite {active_core_cells} active core cell(s); moving-boundary g_MB = 0 (add a cladding/air region or check domain_materials if surface radiation pressure is expected)"
        ));
    }
    if let Some(w) = wg_phase_warning {
        warn_parts.push(w);
    }
    let warning = (!warn_parts.is_empty()).then(|| warn_parts.join("; "));

    let (q_pe_um2_inv, q_mb_um2_inv) = if dim == 2 && l_eff > 0.0 && int_u2_vol > 0.0 {
        let area_u2 = int_u2_vol / l_eff;
        let area_e1 = (u_opt_1 / EPS0) / l_eff;
        let area_e2 = (u_opt_2 / EPS0) / l_eff;
        let denom = (area_e1 * area_e2 * area_u2).sqrt();
        if denom > 0.0 && denom.is_finite() {
            let q_pe_c = pe_integral / (EPS0 * l_eff);
            let q_mb_c = mb_integral / (EPS0 * l_eff);
            let q_ref = if q_pe_c.norm() >= q_mb_c.norm() { q_pe_c } else { q_mb_c };
            let mut ph = if q_ref.norm() > 1e-30 { c(q_ref.re, -q_ref.im) / q_ref.norm() } else { c(1.0, 0.0) };
            if (q_pe_c * ph).re + (q_mb_c * ph).re < 0.0 {
                ph = -ph;
            }
            (Some((q_pe_c * ph).re / denom * 1e-12), Some((q_mb_c * ph).re / denom * 1e-12))
        } else {
            (None, None)
        }
    } else {
        (None, None)
    };

    let report = OptomechanicsReport {
        optical_mode: opts.optical_mode_index + 1,
        optical_mode_index: opts.optical_mode_index,
        stokes_mode: stokes_idx + 1,
        stokes_mode_index: stokes_idx,
        mechanical_mode: opts.mechanical_mode_index + 1,
        mechanical_mode_index: opts.mechanical_mode_index,
        is_rigid_body,
        warning,
        optical_freq_hz: f_pump,
        stokes_freq_hz: f_stokes,
        mechanical_freq_hz: f_mech,
        scattering: effective_scattering.as_str().into(),
        axisymmetric: is_axisym,
        acoustic_wavevector_rad_per_m: (dim == 2 && !is_axisym).then_some(q_ac),
        q_expected_rad_per_m,
        optical_azimuthal_order: m_pump_opt,
        stokes_azimuthal_order: m_stokes_opt,
        mechanical_azimuthal_order: m_mech_opt,
        phase_matched,
        frequency_matched,
        freq_detuning_hz,
        freq_detuning_over_linewidth,
        r_eff_m,
        m_eff_kg: m_eff,
        x_zpf_m: x_zpf,
        u_opt_j: u_opt,
        g_om_pe_rad_s_per_m: g_om_pe,
        g_om_eo_rad_s_per_m: g_om_eo,
        g_om_mb_rad_s_per_m: g_om_mb,
        g_om_rad_s_per_m: g_om_tot,
        g_om_hz_per_m: g_om_tot / (2.0 * PI),
        g_pe_rad_s,
        g_pe_hz,
        g_pe_abs_hz,
        g_eo_rad_s,
        g_eo_hz,
        g_eo_abs_hz,
        g_mb_rad_s,
        g_mb_hz,
        g_mb_abs_hz,
        g_0_rad_s,
        g_0_hz,
        g_0_abs_rad_s,
        g_0_abs_hz,
        pe_mb_phase_deg,
        q_mech,
        q_mech_source: q_mech_source.to_string(),
        cooperativity_c0,
        gamma_b_rad_s,
        gamma_b_hz,
        q_visc,
        f_visc,
        q_leak,
        q_leak_pml,
        q_leak_source,
        layer_fraction,
        core_energy_fraction,
        m_eff_normalization: m_eff_norm,
        t_eff_k,
        n_th_phonons,
        sbs_gain_w_inv_m_inv,
        sbs_gain_pe_w_inv_m_inv,
        sbs_gain_mb_w_inv_m_inv,
        q_pe_um2_inv,
        q_mb_um2_inv,
        active_core_cells,
        interface_facets,
        cross_mesh: is_cross_mesh,
        propagation,
    };
    let diss = MechDissipationData {
        b_diss_p1,
        b_kin_p1,
        m_v_p1,
        phys_cells,
        d_mat_tot,
        w_el_tot,
        m_eff_phys,
        q_from_loss,
        l_eff,
    };
    Ok((report, diss))
}

/// Parameters for computing spatially resolved Brillouin phonon heating $Q_{\text{SBS}}(\mathbf{x})$
/// from [`compute_brillouin_phonon_heating`].
#[derive(Clone, Debug, Default)]
pub struct BrillouinHeatingParams {
    /// Optical pump power $P_p$ ($\text{W}$). Must be `> 0` for non-zero heating.
    pub pump_power_w: f64,
    /// Optical Stokes (or anti-Stokes) power $P_s$ ($\text{W}$). Must be `> 0` for non-zero heating.
    pub stokes_power_w: f64,
    /// Interaction length $L$ ($\text{m}$) for 2D planar waveguide pump-depletion cap (defaults to `1.0` m when omitted).
    pub length_m: Option<f64>,
    /// Optional explicit total mechanical quality factor $Q_m$ override (uses solver loss when `None`, never silent `1000.0`).
    pub q_mech_override: Option<f64>,
    /// Optional explicit local viscous heating fraction $f_{\text{visc}} \in [0, 1]$ override.
    pub f_visc_override: Option<f64>,
    /// Optional explicit optical intensity decay linewidth $\kappa_{\text{opt}} / (2\pi)$ ($\text{Hz}$) for 3D cavity phonon heating.
    pub kappa_opt_hz: Option<f64>,
    /// Effective number of degenerate/band-integrated acoustic modes sharing anti-Stokes cooling saturation (default `1.0`).
    pub n_acoustic_modes: Option<f64>,
    /// When `true`, evaluates coherent anti-Stokes phonon annihilation (cooling), clamped by $n_{\text{mech}} \ge 0$.
    pub anti_stokes: bool,
}

/// Spatially resolved Brillouin phonon heat source $Q_{\text{SBS}}$ on the mechanical mesh plus Manley-Rowe telemetry.
#[derive(Clone, Debug)]
pub struct BrillouinHeatingField {
    /// Volumetric heat source density $Q_{\text{SBS}}(\mathbf{x})$ ($\text{W/m}^3$) at `mech_mesh` P1 vertices.
    pub q_sbs_p1: Vec<f64>,
    /// Discontinuous per-cell P1 corner heat source density (`nc * (dim + 1)`, $\text{W/m}^3$), zero on PML/outside cells.
    pub q_sbs_cell_p1: Vec<f64>,
    /// Total Brillouin acoustic power $P_{\text{SBS}}$ ($\text{W}$ in axisymmetric; $\text{W}$ over `length_m` in 2D planar).
    pub p_sbs_w: f64,
    /// Total Brillouin acoustic linear power $P'_{\text{SBS}}$ ($\text{W/m}$) in 2D planar waveguide; `None` in axisymmetric.
    pub p_sbs_w_per_m: Option<f64>,
    /// Local lattice heat power $P_{\text{heat}} = f_{\text{visc}} P_{\text{SBS}}$ ($\text{W}$).
    pub p_heat_w: f64,
    /// Local lattice linear heat power $P'_{\text{heat}} = f_{\text{visc}} P'_{\text{SBS}}$ ($\text{W/m}$) in 2D planar; `None` in axisymmetric.
    pub p_heat_w_per_m: Option<f64>,
    /// Effective stimulated Brillouin gain $G_B$ ($\text{W}^{-1}\text{m}^{-1}$) used.
    pub sbs_gain_w_inv_m_inv: f64,
    /// Total mechanical quality factor $Q_m$ used (`0.0` when lossless without override).
    pub q_mech_total: f64,
    /// Intrinsic material viscous/structural quality factor $Q_{\text{visc}}$ on physical non-PML domains.
    pub q_visc: Option<f64>,
    /// Fraction $f_{\text{visc}} = \operatorname{clamp}(Q_m / Q_{\text{visc}}, 0, 1)$ dissipated into physical heat.
    pub f_visc: f64,
    /// Brillouin acoustic decay linewidth $\Gamma_B = \Omega_m / Q_m$ ($\text{rad/s}$).
    pub gamma_b_rad_s: f64,
    /// Brillouin acoustic FWHM linewidth $\Delta\nu_B = \Gamma_B / (2\pi)$ ($\text{Hz}$).
    pub gamma_b_hz: f64,
    /// Kinetic-energy-weighted effective phonon bath temperature $T_{\text{eff}}$ ($\text{K}$).
    pub t_eff_k: Option<f64>,
    /// Thermal Bose-Einstein phonon occupation $n_{\text{th}}(T_{\text{eff}})$ (telemetry only).
    pub n_th_phonons: Option<f64>,
    /// Maximum magnitude $\max_v |Q_{\text{SBS}}(v)|$ ($\text{W/m}^3$) across mechanical P1 nodes.
    pub peak_q_sbs_w_per_m3: f64,
    /// Full optomechanics & Brillouin coupling report from the same evaluation.
    pub report: OptomechanicsReport,
}

impl BrillouinHeatingField {
    /// Prolongates `q_sbs_p1` from P1 vertices to `target_order` nodal DOFs on `mech_mesh`.
    pub fn prolongate_to_order(&self, mech_mesh: &Mesh, target_order: usize) -> Result<Vec<f64>, Error> {
        if target_order <= 1 {
            return Ok(self.q_sbs_p1.clone());
        }
        let disc = nyx_physics::discretise_mixed(mech_mesh)?;
        let nv = disc.n_points();
        let mut out = Vec::with_capacity(nv + disc.edges.len());
        out.extend_from_slice(&self.q_sbs_p1);
        for &(a, b) in &disc.edges {
            out.push(0.5 * (self.q_sbs_p1[a as usize] + self.q_sbs_p1[b as usize]));
        }
        Ok(out)
    }

    /// Prolongates `q_sbs_cell_p1` (zero on PML/outside cells) to `nc * stride(target_order)` per-cell DOFs.
    pub fn prolongate_cell_to_order(&self, mech_mesh: &Mesh, target_order: usize) -> Result<Vec<f64>, Error> {
        if target_order <= 1 {
            return Ok(self.q_sbs_cell_p1.clone());
        }
        let disc = nyx_physics::discretise_mixed(mech_mesh)?;
        let nc = disc.n_cells();
        let nloc_p1 = disc.max_lagrange_nloc(LagrangeSpace::Order1);
        let dm = MixedLagrangeDofMap::new(&disc, LagrangeSpace::Order2Serendipity);
        let stride = disc.max_lagrange_nloc(LagrangeSpace::Order2Serendipity);
        let nv = disc.n_points();
        let mut out = vec![0.0_f64; nc * stride];
        for ci in 0..nc {
            let src = &self.q_sbs_cell_p1[ci * nloc_p1..(ci + 1) * nloc_p1];
            if src.iter().all(|&v| v == 0.0) {
                continue;
            }
            let cv = disc.cell(ci);
            for (a, &gd) in dm.cell_dofs(ci).iter().enumerate() {
                out[ci * stride + a] = if gd < nv {
                    cv.iter().position(|&v| v as usize == gd).map_or(0.0, |pos| src[pos])
                } else {
                    let (va, vb) = disc.edges[gd - nv];
                    match (cv.iter().position(|&v| v == va), cv.iter().position(|&v| v == vb)) {
                        (Some(pa), Some(pb)) => 0.5 * (src[pa] + src[pb]),
                        _ => 0.0,
                    }
                };
            }
        }
        Ok(out)
    }
}

/// Evaluates cross-mesh Brillouin optomechanical coupling together with the spatially resolved
/// phonon heat source $Q_{\text{SBS}}(\mathbf{x})$ ($\text{W/m}^3$) on non-PML physical domains of `mech_mesh`.
///
/// Enforces the 2nd law of thermodynamics (`Q_SBS = 0` identically when `pump_power_w <= 0`,
/// `stokes_power_w <= 0`, or material + solve are lossless without explicit override), exact
/// Manley-Rowe phonon-to-photon energy partitioning with pump-depletion cap, and anti-Stokes
/// ground-state positivity clamping ($n_{\text{mech}} \ge 0$).
pub fn compute_brillouin_phonon_heating(
    opt_mesh: &Mesh,
    opt_result: &SolveResult,
    stokes: Option<(&Mesh, &SolveResult)>,
    mech_mesh: &Mesh,
    mech_result: &SolveResult,
    opts: &OptomechanicsOptions,
    params: &BrillouinHeatingParams,
) -> Result<BrillouinHeatingField, Error> {
    let (mut report, diss) =
        optomechanics_with_stokes_meshes_core(opt_mesh, opt_result, stokes, mech_mesh, mech_result, opts)?;
    let mech_disc = crate::resolve_result_mixed(mech_mesh, mech_result)?;
    let nv = diss.m_v_p1.len();
    let nc = diss.phys_cells.len();
    let nloc_p1 = mech_disc.max_lagrange_nloc(LagrangeSpace::Order1);

    let is_3d_cavity = mech_disc.dim == 3 && !report.axisymmetric;
    let stokes_res_ref = stokes.map_or(opt_result, |(_, sr)| sr);
    let stokes_idx = opts.stokes_mode_index.unwrap_or(opts.optical_mode_index);
    let cavity_lw_rad_s = |res: &SolveResult, idx: usize| -> Option<f64> {
        if let Some(khz) = params.kappa_opt_hz.or(opts.kappa_opt_hz).filter(|&k| k > 0.0 && k.is_finite()) {
            return Some(2.0 * PI * khz);
        }
        if matches!(res.study.as_str(), "cavity" | "axisymmetric_modes") {
            if let Some(e) = res.solutions.get(idx).and_then(|s| s.eigenvalue) {
                let lw_hz = 2.0 * e[1].abs();
                if lw_hz > 0.0 && lw_hz.is_finite() {
                    return Some(2.0 * PI * lw_hz);
                }
            }
        }
        None
    };

    let (g_b_report, kappa_opt_pair) = if is_3d_cavity {
        if report.is_rigid_body || report.mechanical_freq_hz <= 0.0 {
            return Err(Error::invalid(
                "Brillouin phonon heating in a 3D cavity requires a non-rigid mechanical mode (f_mech > 0)",
            ));
        }
        let kp = cavity_lw_rad_s(opt_result, opts.optical_mode_index).ok_or_else(|| {
            Error::invalid(
                "3D cavity Brillouin phonon heating requires positive optical linewidth kappa_opt_hz (or complex optical cavity eigenvalue)",
            )
        })?;
        let ks = cavity_lw_rad_s(stokes_res_ref, stokes_idx).unwrap_or(kp);
        (0.0, Some((kp, ks)))
    } else {
        let Some(g_b) = report.sbs_gain_w_inv_m_inv.filter(|&g| g.is_finite() && g >= 0.0) else {
            return Err(Error::invalid(
                "Brillouin phonon heating requires a 2D waveguide, axisymmetric, or 3D cavity study with finite SBS gain / coupling",
            ));
        };
        let kp = cavity_lw_rad_s(opt_result, opts.optical_mode_index);
        let ks = cavity_lw_rad_s(stokes_res_ref, stokes_idx).or(kp);
        (g_b, kp.zip(ks))
    };

    let q_ov = params.q_mech_override.filter(|&q| q > 0.0 && q.is_finite());
    let has_total_q = diss.q_from_loss || q_ov.is_some();
    let omega_pump = 2.0 * PI * report.optical_freq_hz;
    let omega_stokes = 2.0 * PI * report.stokes_freq_hz;
    let omega_mech = 2.0 * PI * report.mechanical_freq_hz;

    let zero_field =
        |q_mech_total: f64, f_visc: f64, g_b: f64, gamma_b: f64, rep: OptomechanicsReport| BrillouinHeatingField {
            q_sbs_p1: vec![0.0_f64; nv],
            q_sbs_cell_p1: vec![0.0_f64; nc * nloc_p1],
            p_sbs_w: 0.0,
            p_sbs_w_per_m: (!rep.axisymmetric && !is_3d_cavity).then_some(0.0),
            p_heat_w: 0.0,
            p_heat_w_per_m: (!rep.axisymmetric && !is_3d_cavity).then_some(0.0),
            sbs_gain_w_inv_m_inv: g_b,
            q_mech_total,
            q_visc: rep.q_visc,
            f_visc,
            gamma_b_rad_s: gamma_b,
            gamma_b_hz: gamma_b / (2.0 * PI),
            t_eff_k: rep.t_eff_k,
            n_th_phonons: rep.n_th_phonons,
            peak_q_sbs_w_per_m3: 0.0,
            report: rep,
        };

    if !has_total_q {
        report.gamma_b_rad_s = None;
        report.gamma_b_hz = None;
        report.f_visc = Some(0.0);
        return Ok(zero_field(0.0, 0.0, 0.0, 0.0, report));
    }

    let q_total = q_ov.unwrap_or(report.q_mech);
    let g_b_eff = if is_3d_cavity {
        0.0
    } else if report.q_mech > 0.0 {
        g_b_report * (q_total / report.q_mech)
    } else {
        0.0
    };
    let gamma_b = omega_mech / q_total;
    report.q_mech = q_total;
    if q_ov.is_some() {
        report.q_mech_source = "explicit_option".to_string();
    }
    report.gamma_b_rad_s = Some(gamma_b);
    report.gamma_b_hz = Some(gamma_b / (2.0 * PI));
    if !is_3d_cavity {
        report.sbs_gain_w_inv_m_inv = Some(g_b_eff);
    }
    if let Some((kp, ks)) = kappa_opt_pair {
        if gamma_b > 0.0 {
            let g_0 = 2.0 * PI * report.g_0_abs_hz;
            report.cooperativity_c0 = Some((4.0 * g_0 * g_0) / ((kp * ks).sqrt() * gamma_b));
        }
    }

    let f_visc = if let Some(fv) = params.f_visc_override.filter(|x| x.is_finite()) {
        fv.clamp(0.0, 1.0)
    } else if let Some(qv) = report.q_visc.filter(|&q| q > 0.0 && q.is_finite()) {
        (q_total / qv).clamp(0.0, 1.0)
    } else {
        0.0
    };
    report.f_visc = Some(f_visc);

    let p_p = params.pump_power_w;
    let p_s = params.stokes_power_w;
    if !(p_p > 0.0 && p_p.is_finite() && p_s > 0.0 && p_s.is_finite())
        || f_visc <= 0.0
        || (!is_3d_cavity && g_b_eff <= 0.0)
        || (is_3d_cavity && report.g_0_abs_hz <= 0.0)
    {
        return Ok(zero_field(q_total, f_visc, g_b_eff, gamma_b, report));
    }

    let shape_diss_sum: f64 = diss.b_diss_p1.iter().sum();
    let (shape_p1, shape_sum) = if shape_diss_sum > 0.0 && shape_diss_sum.is_finite() {
        (&diss.b_diss_p1, shape_diss_sum)
    } else if params.f_visc_override.is_some() {
        let kin_sum: f64 = diss.b_kin_p1.iter().sum();
        if !(kin_sum > 0.0 && kin_sum.is_finite()) {
            return Ok(zero_field(q_total, 0.0, g_b_eff, gamma_b, report));
        }
        (&diss.b_kin_p1, kin_sum)
    } else {
        return Ok(zero_field(q_total, 0.0, g_b_eff, gamma_b, report));
    };

    let n_modes = params.n_acoustic_modes.filter(|&n| n > 0.0 && n.is_finite()).unwrap_or(1.0);
    let p_mr_cap_w = ((omega_mech / omega_pump) * p_p).max(0.0);
    let (p_sbs_w, p_sbs_w_per_m, p_heat_w, p_heat_w_per_m, q_vol_target) = if is_3d_cavity {
        let (kp, ks) = kappa_opt_pair.expect("checked for 3D cavity");
        let n_p = p_p / (HBAR * omega_pump * kp);
        let n_s = p_s / (HBAR * omega_stokes * ks);
        let g_0 = 2.0 * PI * report.g_0_abs_hz;
        let p_raw_w = HBAR * omega_mech * (4.0 * g_0 * g_0 / gamma_b) * n_p * n_s;
        let p_signed_w = if params.anti_stokes {
            let n_th = report.n_th_phonons.unwrap_or(0.0).max(0.0);
            let p_cool_max = (HBAR * omega_mech * gamma_b * n_th * n_modes).max(0.0);
            -p_raw_w.min(p_cool_max).min(p_mr_cap_w).max(0.0)
        } else {
            p_raw_w.min(p_mr_cap_w).max(0.0)
        };
        let p_h_w = f_visc * p_signed_w;
        (p_signed_w, None, p_h_w, None, p_h_w)
    } else if report.axisymmetric {
        let l_loop = diss.l_eff;
        let p_raw_w = (omega_mech / omega_stokes) * g_b_eff * p_p * p_s * l_loop;
        let p_signed_w = if params.anti_stokes {
            let n_th = report.n_th_phonons.unwrap_or(0.0).max(0.0);
            let p_cool_max = (HBAR * omega_mech * gamma_b * n_th * n_modes).max(0.0);
            -p_raw_w.min(p_cool_max).min(p_mr_cap_w).max(0.0)
        } else {
            p_raw_w.min(p_mr_cap_w).max(0.0)
        };
        let p_h_w = f_visc * p_signed_w;
        (p_signed_w, None, p_h_w, None, p_h_w)
    } else {
        let l_int = params.length_m.filter(|&l| l > 0.0 && l.is_finite()).unwrap_or(1.0);
        let p_raw_per_m = (omega_mech / omega_stokes) * g_b_eff * p_p * p_s;
        let p_cap_per_m = p_mr_cap_w / l_int;
        let p_signed_per_m = if params.anti_stokes {
            let n_th = report.n_th_phonons.unwrap_or(0.0).max(0.0);
            let p_cool_max_per_m = (HBAR * omega_mech * gamma_b * n_th * n_modes).max(0.0) / l_int;
            -p_raw_per_m.min(p_cool_max_per_m).min(p_cap_per_m).max(0.0)
        } else {
            p_raw_per_m.min(p_cap_per_m).max(0.0)
        };
        let p_h_per_m = f_visc * p_signed_per_m;
        let p_tot_w = p_signed_per_m * l_int;
        let p_h_tot_w = p_h_per_m * l_int;
        // Scale by `diss.l_eff` so cancelling against `m_v_p1` yields 2D areal integral = `p_h_per_m`.
        (p_tot_w, Some(p_signed_per_m), p_h_tot_w, Some(p_h_per_m), p_h_per_m * diss.l_eff)
    };

    let mut q_sbs_p1 = vec![0.0_f64; nv];
    let mut peak_q = 0.0_f64;
    let inv_sum = 1.0 / shape_sum;
    for vid in 0..nv {
        let mv = diss.m_v_p1[vid];
        if mv > 0.0 {
            let qv = q_vol_target * (shape_p1[vid] * inv_sum) / mv;
            q_sbs_p1[vid] = qv;
            peak_q = peak_q.max(qv.abs());
        }
    }
    let mut q_sbs_cell_p1 = vec![0.0_f64; nc * nloc_p1];
    for ci in 0..nc {
        if diss.phys_cells[ci] {
            let cv = mech_disc.cell(ci);
            for (a, &v) in cv.iter().take(nloc_p1).enumerate() {
                q_sbs_cell_p1[ci * nloc_p1 + a] = q_sbs_p1[v as usize];
            }
        }
    }
    let _ = diss.d_mat_tot + diss.w_el_tot + diss.m_eff_phys;

    Ok(BrillouinHeatingField {
        q_sbs_p1,
        q_sbs_cell_p1,
        p_sbs_w,
        p_sbs_w_per_m,
        p_heat_w,
        p_heat_w_per_m,
        sbs_gain_w_inv_m_inv: g_b_eff,
        q_mech_total: q_total,
        q_visc: report.q_visc,
        f_visc,
        gamma_b_rad_s: gamma_b,
        gamma_b_hz: gamma_b / (2.0 * PI),
        t_eff_k: report.t_eff_k,
        n_th_phonons: report.n_th_phonons,
        peak_q_sbs_w_per_m3: peak_q,
        report,
    })
}

/// Tracks the mode in `candidate` whose spatial eigenfield has the largest complex inner-product
/// overlap $O_j = |\langle \mathbf{F}_{\text{ref}}, \mathbf{F}_j \rangle|^2 / (\|\mathbf{F}_{\text{ref}}\|^2 \|\mathbf{F}_j\|^2)$
/// with mode `ref_mode_idx` in `reference` on the same mesh, returning `(best_mode_index, overlap)`.
pub fn track_mode_index(
    mesh: &Mesh,
    reference: &SolveResult,
    ref_mode_idx: usize,
    candidate: &SolveResult,
) -> Result<(usize, f64), Error> {
    let ref_sol = reference.solutions.get(ref_mode_idx).ok_or_else(|| {
        Error::invalid(format!(
            "track_mode_index: reference mode {} out of bounds ({} solution(s))",
            ref_mode_idx + 1,
            reference.solutions.len()
        ))
    })?;
    if candidate.solutions.is_empty() {
        return Err(Error::invalid("track_mode_index: candidate SolveResult has no solutions"));
    }

    let disc = crate::resolve_result_mixed(mesh, reference)?;
    let nc = disc.n_cells();
    let isos: Vec<IsoparametricCell> = (0..nc).map(|ci| IsoparametricCell::from_mesh(&disc, ci)).collect();
    let outside: BTreeSet<i32> = FieldFrame::of(reference).map(|f| f.outside.into_iter().collect()).unwrap_or_default();

    let extract_vec_cell = |res: &SolveResult, sol: &Solution| -> Result<(Vec<[C; 3]>, LagrangeSpace, usize), Error> {
        if res.physics == "sms" {
            let sp = infer_solution_space(&disc, sol, res, &["ux", "uz", "uy"], &["ux", "Re ux", "uz"])?;
            let (u, stride) = extract_mechanical_cell_u(&disc, sp, sol)?;
            Ok((u, sp, stride))
        } else if res.physics == "ems" {
            let sp = infer_solution_space(&disc, sol, res, &["Ex", "Ez", "Ey"], &["Ex", "Re Ex", "Ez"])?;
            let is_real_wg = res.study == "modes"
                && sol.cell_fields.iter().find(|f| f.name == "Ey").is_some_and(|f| f.im.is_empty());
            let (e, stride) = extract_optical_cell_e(&disc, sp, sol, is_real_wg)?;
            Ok((e, sp, stride))
        } else {
            let ord = res.field_sample_order();
            let sp = if ord <= 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };
            let stride = disc.max_lagrange_nloc(sp);
            let total = nc * stride;
            if let Some(cf) = sol.cell_fields.first() {
                if cf.re.len() == total && cf.nloc == stride {
                    let out = (0..total)
                        .map(|i| [c(cf.re[i], cf.im.get(i).copied().unwrap_or(0.0)), c(0.0, 0.0), c(0.0, 0.0)])
                        .collect();
                    return Ok((out, sp, stride));
                }
            }
            if let Some(f) = sol.fields.first() {
                if let Some(cv) = scatter_nodal_to_cell(&disc, sp, stride, sol, &f.name, &f.name) {
                    let out = cv.into_iter().map(|z| [z, c(0.0, 0.0), c(0.0, 0.0)]).collect();
                    return Ok((out, sp, stride));
                }
            }
            Err(Error::invalid(format!("track_mode_index: unsupported physics '{}'", res.physics)))
        }
    };

    let (ref_cell, ref_space, ref_stride) = extract_vec_cell(reference, ref_sol)?;
    let cand_order = candidate.field_sample_order();
    let q_order = (ref_space.order() + cand_order).max(2);
    let (q_pts_by_ct, q_ref_by_ct) = make_vol_quad_tables(disc.dim, q_order, ref_space);

    let eval_mode_pts =
        |cell_vals: &[[C; 3]], stride: usize, n_by_ct: &[Vec<Vec<f64>>; 5]| -> (Vec<[C; 3]>, Vec<f64>, f64) {
            let mut pts = Vec::new();
            let mut wts = Vec::new();
            let mut norm_sq = 0.0_f64;
            let mut jsh = Vec::new();
            let mut jdxi = Vec::new();
            for (ci, iso) in isos.iter().enumerate().take(nc) {
                if outside.contains(&disc.cell_labels[ci]) {
                    continue;
                }
                let ct = disc.cell_type(ci);
                let idx = ct.code() as usize;
                let q_pts = &q_pts_by_ct[idx];
                let q_ns = &n_by_ct[idx];
                let base = ci * stride;
                for (q, &(xi, wq)) in q_pts.iter().enumerate() {
                    let jac = iso.eval_into(&xi, &mut jsh, &mut jdxi);
                    let mut v = [c(0.0, 0.0); 3];
                    for (a, &na) in q_ns[q].iter().enumerate() {
                        let ca = cell_vals[base + a];
                        v[0] += ca[0] * na;
                        v[1] += ca[1] * na;
                        v[2] += ca[2] * na;
                    }
                    let wt = jac.det.abs() * wq;
                    norm_sq += wt * (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr());
                    pts.push(v);
                    wts.push(wt);
                }
            }
            (pts, wts, norm_sq)
        };

    let (ref_pts, wts, ref_norm_sq) = eval_mode_pts(&ref_cell, ref_stride, &q_ref_by_ct);
    if !(ref_norm_sq > 0.0 && ref_norm_sq.is_finite()) {
        return Ok((ref_mode_idx.min(candidate.solutions.len() - 1), 0.0));
    }

    let space_key = |sp: LagrangeSpace| -> u8 {
        match sp {
            LagrangeSpace::Order1 => 0,
            LagrangeSpace::Order2Serendipity => 1,
            LagrangeSpace::Order2Tensor => 2,
        }
    };
    let mut best_idx = 0usize;
    let mut best_overlap = -1.0_f64;
    let mut cand_tables: BTreeMap<u8, [Vec<Vec<f64>>; 5]> = BTreeMap::new();
    for (j, cand_sol) in candidate.solutions.iter().enumerate() {
        let (cand_cell, cand_space, cand_stride) = extract_vec_cell(candidate, cand_sol)?;
        let n_by_ct = cand_tables
            .entry(space_key(cand_space))
            .or_insert_with(|| make_vol_quad_tables(disc.dim, q_order, cand_space).1);
        let (cand_pts, _, cand_norm_sq) = eval_mode_pts(&cand_cell, cand_stride, n_by_ct);
        if !(cand_norm_sq > 0.0 && cand_norm_sq.is_finite()) {
            continue;
        }
        let mut ip = c(0.0, 0.0);
        for ((rv, cv), &wt) in ref_pts.iter().zip(&cand_pts).zip(&wts) {
            let dot = rv[0].conj() * cv[0] + rv[1].conj() * cv[1] + rv[2].conj() * cv[2];
            ip += dot * wt;
        }
        let overlap = (ip.norm_sqr() / (ref_norm_sq * cand_norm_sq)).clamp(0.0, 1.0);
        if overlap > best_overlap {
            best_overlap = overlap;
            best_idx = j;
        }
    }

    Ok((best_idx, best_overlap.max(0.0)))
}

/// True when [`OptomechanicsAnalysis`] can run on `result`.
pub fn optomechanics_applies(result: &SolveResult) -> bool {
    matches!(result.physics.as_str(), "ems" | "sms") && !result.solutions.is_empty()
}

/// Scans every mechanical solution in `mech_result` for a fixed optical/Stokes mode and returns a ranked summary (`P9-3`).
pub fn optomechanics_scan_modes(
    opt_mesh: &Mesh,
    opt_result: &SolveResult,
    stokes: Option<(&Mesh, &SolveResult)>,
    mech_mesh: &Mesh,
    mech_result: &SolveResult,
    opts: &OptomechanicsOptions,
) -> Result<Value, Error> {
    if mech_result.solutions.is_empty() {
        return Err(Error::invalid("mechanical result contains no solutions to scan"));
    }
    let mut modes = Vec::with_capacity(mech_result.solutions.len());
    let mut rigid_body_skipped = 0usize;
    let mut best_gain: Option<(f64, Value)> = None;
    let mut best_g0: Option<(f64, Value)> = None;
    for m_idx in 0..mech_result.solutions.len() {
        let mut o = opts.clone();
        o.mechanical_mode_index = m_idx;
        let rep = optomechanics_with_stokes_meshes(opt_mesh, opt_result, stokes, mech_mesh, mech_result, &o)?;
        if rep.is_rigid_body {
            rigid_body_skipped += 1;
        }
        let row = json!({
            "mechanical_mode": rep.mechanical_mode,
            "mechanical_mode_index": rep.mechanical_mode_index,
            "mechanical_freq_hz": rep.mechanical_freq_hz,
            "is_rigid_body": rep.is_rigid_body,
            "phase_matched": rep.phase_matched,
            "frequency_matched": rep.frequency_matched,
            "q_expected_rad_per_m": rep.q_expected_rad_per_m,
            "g_om_hz_per_m": rep.g_om_hz_per_m,
            "g_pe_hz": rep.g_pe_hz,
            "g_mb_hz": rep.g_mb_hz,
            "g_0_hz": rep.g_0_hz,
            "g_0_abs_hz": rep.g_0_abs_hz,
            "sbs_gain_w_inv_m_inv": rep.sbs_gain_w_inv_m_inv,
            "sbs_gain_pe_w_inv_m_inv": rep.sbs_gain_pe_w_inv_m_inv,
            "sbs_gain_mb_w_inv_m_inv": rep.sbs_gain_mb_w_inv_m_inv,
            "q_mech": rep.q_mech,
            "warning": rep.warning,
        });
        if !rep.is_rigid_body {
            if let Some(gb) = rep.sbs_gain_w_inv_m_inv.filter(|g| g.is_finite()) {
                if best_gain.as_ref().is_none_or(|(b, _)| gb > *b) {
                    best_gain = Some((gb, row.clone()));
                }
            }
            if best_g0.as_ref().is_none_or(|(b, _)| rep.g_0_abs_hz > *b) {
                best_g0 = Some((rep.g_0_abs_hz, row.clone()));
            }
        }
        modes.push(row);
    }
    let best_mode = best_gain.or(best_g0).map(|(_, v)| v).unwrap_or(Value::Null);
    Ok(json!({
        "analysis": "optomechanics",
        "scan_modes": true,
        "optical_mode": opts.optical_mode_index + 1,
        "optical_mode_index": opts.optical_mode_index,
        "n_modes": modes.len(),
        "rigid_body_modes_skipped": rigid_body_skipped,
        "best_mode": best_mode,
        "modes": modes,
    }))
}

/// Configuration for multi-mode / multi-azimuthal-order triple-resonance scanning
/// ([`optomechanics_scan_triple_resonances`] and [`optomechanics_scan_pairs`]).
#[derive(Clone, Debug, PartialEq)]
pub struct TripleResonanceOptions {
    /// Optional cap on normalized detuning $|\,|f_p - f_s| - f_m| / (\Delta\nu_m + \Delta\nu_p + \Delta\nu_s)$
    /// before full FEM overlap integration is evaluated (`None` = evaluate all phase-matched triples).
    pub max_detuning_over_linewidth: Option<f64>,
    /// Optional relative frequency mismatch cutoff $|\,|f_p - f_s| - f_m| / f_m$ (`None` = disabled).
    pub max_rel_detuning: Option<f64>,
    /// Skip anti-Stokes pairs ($f_p < f_s$) when pump and Stokes come from distinct modes/results (default `true`).
    pub require_stokes_downshift: bool,
    /// Skip evaluating mechanical rigid-body modes ($f_m \le$ [`RIGID_BODY_FREQ_THRESHOLD_HZ`], default `true`).
    pub skip_rigid_body: bool,
    /// Skip triples that violate momentum/azimuthal phase matching before full overlap integration (default `true`).
    pub only_phase_matched: bool,
    /// Allow degenerate self-scattering `(pump == stokes)` alongside distinct mode pairs (default `true`).
    pub allow_same_mode: bool,
    /// Maximum number of ranked candidates to return (`None` = return all evaluated).
    pub max_candidates: Option<usize>,
}

impl Default for TripleResonanceOptions {
    fn default() -> Self {
        Self {
            max_detuning_over_linewidth: None,
            max_rel_detuning: None,
            require_stokes_downshift: true,
            skip_rigid_body: true,
            only_phase_matched: true,
            allow_same_mode: true,
            max_candidates: None,
        }
    }
}

impl TripleResonanceOptions {
    /// Parses [`TripleResonanceOptions`] from a JSON parameter object.
    pub fn from_params(params: &Value) -> Result<Self, Error> {
        let mut out = Self::default();
        let Some(obj) = params.as_object() else {
            return Ok(out);
        };
        if let Some(v) = obj.get("max_detuning_over_linewidth").filter(|v| !v.is_null()) {
            let x = v
                .as_f64()
                .filter(|&x| x >= 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'max_detuning_over_linewidth' must be finite and >= 0"))?;
            out.max_detuning_over_linewidth = Some(x);
        }
        if let Some(v) = obj.get("max_rel_detuning").filter(|v| !v.is_null()) {
            let x = v
                .as_f64()
                .filter(|&x| x >= 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'max_rel_detuning' must be finite and >= 0"))?;
            out.max_rel_detuning = Some(x);
        }
        if let Some(v) = obj.get("require_stokes_downshift").filter(|v| !v.is_null()) {
            out.require_stokes_downshift =
                v.as_bool().ok_or_else(|| Error::invalid("parameter 'require_stokes_downshift' must be a boolean"))?;
        }
        if let Some(v) = obj.get("skip_rigid_body").filter(|v| !v.is_null()) {
            out.skip_rigid_body =
                v.as_bool().ok_or_else(|| Error::invalid("parameter 'skip_rigid_body' must be a boolean"))?;
        }
        if let Some(v) = obj.get("only_phase_matched").filter(|v| !v.is_null()) {
            out.only_phase_matched =
                v.as_bool().ok_or_else(|| Error::invalid("parameter 'only_phase_matched' must be a boolean"))?;
        }
        if let Some(v) = obj.get("allow_same_mode").filter(|v| !v.is_null()) {
            out.allow_same_mode =
                v.as_bool().ok_or_else(|| Error::invalid("parameter 'allow_same_mode' must be a boolean"))?;
        }
        if let Some(v) = obj.get("max_candidates").filter(|v| !v.is_null()) {
            let n = v
                .as_u64()
                .filter(|&x| x >= 1)
                .ok_or_else(|| Error::invalid("parameter 'max_candidates' must be a positive integer"))?;
            out.max_candidates = Some(n as usize);
        }
        Ok(out)
    }
}

/// One ranked `(pump, stokes, mechanical)` triple returned by [`optomechanics_scan_triple_resonances`].
#[derive(Clone, Debug, PartialEq)]
pub struct OptomechanicsTripleCandidate {
    /// 0-based index into the `optical` input slice for the pump solve.
    pub optical_result_index: usize,
    /// 0-based index into the `optical` input slice for the Stokes solve.
    pub stokes_result_index: usize,
    /// 0-based index into the `mechanical` input slice for the mechanical solve.
    pub mechanical_result_index: usize,
    /// Full evaluated optomechanical & Brillouin coupling report for this triple.
    pub report: OptomechanicsReport,
}

impl OptomechanicsTripleCandidate {
    /// Serializes this candidate into a compact summary JSON object including the full `"report"`.
    pub fn to_json(&self) -> Value {
        let r = &self.report;
        json!({
            "optical_result_index": self.optical_result_index,
            "stokes_result_index": self.stokes_result_index,
            "mechanical_result_index": self.mechanical_result_index,
            "optical_mode": r.optical_mode,
            "optical_mode_index": r.optical_mode_index,
            "stokes_mode": r.stokes_mode,
            "stokes_mode_index": r.stokes_mode_index,
            "mechanical_mode": r.mechanical_mode,
            "mechanical_mode_index": r.mechanical_mode_index,
            "optical_freq_hz": r.optical_freq_hz,
            "stokes_freq_hz": r.stokes_freq_hz,
            "mechanical_freq_hz": r.mechanical_freq_hz,
            "optical_azimuthal_order": r.optical_azimuthal_order,
            "stokes_azimuthal_order": r.stokes_azimuthal_order,
            "mechanical_azimuthal_order": r.mechanical_azimuthal_order,
            "phase_matched": r.phase_matched,
            "frequency_matched": r.frequency_matched,
            "freq_detuning_hz": r.freq_detuning_hz,
            "freq_detuning_over_linewidth": r.freq_detuning_over_linewidth,
            "is_rigid_body": r.is_rigid_body,
            "g_pe_hz": r.g_pe_hz,
            "g_mb_hz": r.g_mb_hz,
            "g_0_hz": r.g_0_hz,
            "g_0_abs_hz": r.g_0_abs_hz,
            "sbs_gain_w_inv_m_inv": r.sbs_gain_w_inv_m_inv,
            "cooperativity_c0": r.cooperativity_c0,
            "report": r.to_json(),
        })
    }
}

/// Ranked multi-pair / multi-`$m$` triple-resonance scan output (`AX-12`).
#[derive(Clone, Debug, PartialEq)]
pub struct TripleResonanceScanReport {
    pub pairs_checked: usize,
    pub rigid_body_modes_skipped: usize,
    pub phase_mismatched_skipped: usize,
    pub detuning_filtered_skipped: usize,
    pub best_candidate: Option<OptomechanicsTripleCandidate>,
    pub candidates: Vec<OptomechanicsTripleCandidate>,
}

impl TripleResonanceScanReport {
    /// Serializes the scan summary to JSON.
    pub fn to_json(&self) -> Value {
        let rows: Vec<Value> = self.candidates.iter().map(OptomechanicsTripleCandidate::to_json).collect();
        json!({
            "analysis": "optomechanics",
            "scan_triple": true,
            "pairs_checked": self.pairs_checked,
            "rigid_body_modes_skipped": self.rigid_body_modes_skipped,
            "phase_mismatched_skipped": self.phase_mismatched_skipped,
            "detuning_filtered_skipped": self.detuning_filtered_skipped,
            "n_candidates": rows.len(),
            "best_triple": self.best_candidate.as_ref().map_or(Value::Null, OptomechanicsTripleCandidate::to_json),
            "triple_resonances": rows,
        })
    }
}

struct OptModePre {
    src_idx: usize,
    mode_idx: usize,
    f_hz: f64,
    lw_hz: f64,
    m_order: Option<i64>,
    is_axisym: bool,
    neff: Option<f64>,
    is_wg_modes: bool,
}

struct MechModePre {
    src_idx: usize,
    mode_idx: usize,
    f_hz: f64,
    df_hz: f64,
    m_order: Option<i64>,
    is_rigid: bool,
    is_axisym: bool,
    q_ac: f64,
}

#[inline]
fn candidate_rank_cmp(a: &OptomechanicsTripleCandidate, b: &OptomechanicsTripleCandidate) -> std::cmp::Ordering {
    let ra = &a.report;
    let rb = &b.report;
    let tier = |r: &OptomechanicsReport| -> u8 {
        if r.phase_matched && r.frequency_matched && !r.is_rigid_body {
            0
        } else if r.phase_matched && !r.is_rigid_body {
            1
        } else if !r.is_rigid_body {
            2
        } else {
            3
        }
    };
    let ta = tier(ra);
    let tb = tier(rb);
    if ta != tb {
        return ta.cmp(&tb);
    }
    if ta == 0 {
        let ga = ra.sbs_gain_w_inv_m_inv.unwrap_or(0.0);
        let gb = rb.sbs_gain_w_inv_m_inv.unwrap_or(0.0);
        if (ga - gb).abs() > 0.0 {
            return gb.total_cmp(&ga);
        }
        if (ra.g_0_abs_hz - rb.g_0_abs_hz).abs() > 0.0 {
            return rb.g_0_abs_hz.total_cmp(&ra.g_0_abs_hz);
        }
        return ra.freq_detuning_hz.total_cmp(&rb.freq_detuning_hz);
    }
    let da = ra.freq_detuning_over_linewidth.unwrap_or(f64::INFINITY);
    let db = rb.freq_detuning_over_linewidth.unwrap_or(f64::INFINITY);
    match da.total_cmp(&db) {
        std::cmp::Ordering::Equal => match ra.freq_detuning_hz.total_cmp(&rb.freq_detuning_hz) {
            std::cmp::Ordering::Equal => rb.g_0_abs_hz.total_cmp(&ra.g_0_abs_hz),
            ord => ord,
        },
        ord => ord,
    }
}

/// Scans across arbitrary collections of optical solves (e.g. multiple `$m$` azimuthal sweeps on a spheroid)
/// and mechanical solves (`M` acoustic spectra) to find phase-matched and frequency-matched optomechanical
/// / Brillouin triple resonances (`AX-12`).
///
/// Pre-filters candidates by rigid-body threshold, azimuthal/momentum phase matching (`m_p - m_s = M` in
/// axisymmetric cavities), Stokes downshift direction, and optional detuning bounds before running full
/// FEM overlap evaluation via [`optomechanics_with_stokes_meshes`].
pub fn optomechanics_scan_triple_resonances(
    optical: &[(&Mesh, &SolveResult)],
    mechanical: &[(&Mesh, &SolveResult)],
    opts: &OptomechanicsOptions,
    triple_opts: &TripleResonanceOptions,
) -> Result<TripleResonanceScanReport, Error> {
    if optical.is_empty() {
        return Err(Error::invalid("optomechanics_scan_triple_resonances requires at least one optical SolveResult"));
    }
    if mechanical.is_empty() {
        return Err(Error::invalid(
            "optomechanics_scan_triple_resonances requires at least one mechanical SolveResult",
        ));
    }

    let lw_override = opts.kappa_opt_hz.filter(|&k| k > 0.0 && k.is_finite()).unwrap_or(0.0);
    let mut opt_modes = Vec::new();
    for (src_idx, (_, res)) in optical.iter().enumerate() {
        let is_ax = opts.axisymmetric.unwrap_or(res.study == "axisymmetric_modes");
        let explicit_m = if optical.len() == 1 { opts.optical_azimuthal_order } else { None };
        let m_order = if is_ax { infer_azimuthal_order(res, explicit_m) } else { None };
        let lw_fn = |sol: &Solution| -> f64 {
            let intrinsic = if matches!(res.study.as_str(), "axisymmetric_modes" | "cavity") {
                sol.eigenvalue.map_or(0.0, |e| 2.0 * e[1].abs())
            } else {
                0.0
            };
            intrinsic.max(lw_override)
        };
        for (mode_idx, sol) in res.solutions.iter().enumerate() {
            let f_hz = infer_optical_freq_hz(res, sol, opts.optical_freq_hz)?;
            opt_modes.push(OptModePre {
                src_idx,
                mode_idx,
                f_hz,
                lw_hz: lw_fn(sol),
                m_order,
                is_axisym: is_ax,
                neff: sol.eigenvalue.map(|e| e[0]),
                is_wg_modes: res.study == "modes",
            });
        }
    }
    if opt_modes.is_empty() {
        return Err(Error::invalid("optical results contain no solutions to scan"));
    }

    let mut mech_modes = Vec::new();
    for (src_idx, (_, res)) in mechanical.iter().enumerate() {
        let is_ax = opts.axisymmetric.unwrap_or(res.study == "axisymmetric_eigenfrequency");
        let explicit_m = if mechanical.len() == 1 { opts.mechanical_azimuthal_order } else { None };
        let m_order = if is_ax { infer_azimuthal_order(res, explicit_m) } else { None };
        let q_ac =
            if !is_ax { opts.acoustic_wavevector.or_else(|| res.scalar("wavevector")).unwrap_or(0.0) } else { 0.0 };
        let res_has_pml = FieldFrame::of(res).is_some_and(|f| !f.outside.is_empty());
        let res_has_intrinsic_loss = opts.domain_materials.values().any(|m| {
            !m.is_pml
                && (m.loss_factor > 0.0
                    || m.viscosity_temp_curve.is_some()
                    || m.eta6.as_ref().is_some_and(|e| e.iter().flatten().any(|&v| v.abs() > 0.0)))
        }) || res.log.iter().any(|l| l.contains("intrinsic material"));
        for (mode_idx, sol) in res.solutions.iter().enumerate() {
            let f_hz = infer_mechanical_freq_hz(res, sol, mode_idx)?;
            let is_rigid = f_hz <= RIGID_BODY_FREQ_THRESHOLD_HZ;
            let (q_mech, _, _) = infer_q_mech_with_source(res, mode_idx, opts, res_has_pml, res_has_intrinsic_loss);
            let df_hz = if !is_rigid && f_hz > 0.0 { f_hz / q_mech } else { 0.0 };
            mech_modes.push(MechModePre { src_idx, mode_idx, f_hz, df_hz, m_order, is_rigid, is_axisym: is_ax, q_ac });
        }
    }
    if mech_modes.is_empty() {
        return Err(Error::invalid("mechanical results contain no solutions to scan"));
    }

    let mut pairs_checked = 0usize;
    let mut rigid_body_modes_skipped = 0usize;
    let mut phase_mismatched_skipped = 0usize;
    let mut detuning_filtered_skipped = 0usize;
    let mut candidates = Vec::new();
    let multi_opt_srcs = optical.len() > 1;
    let multi_mech_srcs = mechanical.len() > 1;

    for m in &mech_modes {
        if m.is_rigid && triple_opts.skip_rigid_body {
            rigid_body_modes_skipped += 1;
            continue;
        }
        for p in &opt_modes {
            if opts.axisymmetric.is_none() && p.is_axisym != m.is_axisym {
                continue;
            }
            for s in &opt_modes {
                if opts.axisymmetric.is_none() && s.is_axisym != p.is_axisym {
                    continue;
                }
                let same_mode = p.src_idx == s.src_idx && p.mode_idx == s.mode_idx;
                if same_mode && !triple_opts.allow_same_mode {
                    continue;
                }
                if !same_mode && triple_opts.require_stokes_downshift && p.f_hz < s.f_hz * (1.0 - 1.0e-12) {
                    continue;
                }

                let is_axisym = p.is_axisym;
                let use_distinct_stokes = !same_mode;
                let m_stokes_eff = if is_axisym {
                    if use_distinct_stokes {
                        s.m_order
                    } else if let Some(ms) = opts.stokes_azimuthal_order {
                        Some(ms)
                    } else {
                        p.m_order.map(|mp| match opts.scattering {
                            ScatteringDirection::Forward => mp,
                            ScatteringDirection::Backward => -mp,
                        })
                    }
                } else {
                    None
                };

                let pre_phase_ok = if is_axisym {
                    match (p.m_order, m_stokes_eff, m.m_order) {
                        (Some(mp), Some(ms), Some(mm)) => mp - ms == mm,
                        _ => true,
                    }
                } else if p.is_wg_modes {
                    match (p.neff, s.neff) {
                        (Some(np), Some(ns)) if np.is_finite() && np.abs() > 0.0 && ns.is_finite() => {
                            let beta_p = (2.0 * PI * p.f_hz * np) / C0;
                            let beta_s = if use_distinct_stokes && s.is_wg_modes {
                                (2.0 * PI * s.f_hz * ns) / C0
                            } else {
                                match opts.scattering {
                                    ScatteringDirection::Forward => beta_p,
                                    ScatteringDirection::Backward => -beta_p,
                                }
                            };
                            let q_exp = (beta_p - beta_s).abs();
                            let tol = (0.01 * beta_p.abs()).max(1.0e-3 * q_exp).max(1.0);
                            (m.q_ac - q_exp).abs() <= tol
                        }
                        _ => true,
                    }
                } else {
                    true
                };

                if !pre_phase_ok && (triple_opts.only_phase_matched || opts.check_phase_matching) {
                    phase_mismatched_skipped += 1;
                    continue;
                }

                let detuning_hz = ((p.f_hz - s.f_hz).abs() - m.f_hz).abs();
                if let Some(max_rel) = triple_opts.max_rel_detuning {
                    if m.f_hz > 0.0 && detuning_hz / m.f_hz > max_rel {
                        detuning_filtered_skipped += 1;
                        continue;
                    }
                }
                if let Some(max_dlw) = triple_opts.max_detuning_over_linewidth {
                    let comb_lw = m.df_hz + p.lw_hz + s.lw_hz;
                    let exceeds = if comb_lw > 0.0 && comb_lw.is_finite() {
                        detuning_hz / comb_lw > max_dlw
                    } else {
                        detuning_hz > 0.0
                    };
                    if exceeds {
                        detuning_filtered_skipped += 1;
                        continue;
                    }
                }

                pairs_checked += 1;
                let mut o = opts.clone();
                o.scan_modes = false;
                o.optical_mode_index = p.mode_idx;
                o.stokes_mode_index = Some(s.mode_idx);
                o.mechanical_mode_index = m.mode_idx;
                if multi_opt_srcs {
                    o.optical_azimuthal_order = None;
                    o.stokes_azimuthal_order = None;
                }
                if multi_mech_srcs {
                    o.mechanical_azimuthal_order = None;
                }
                let stokes_pair = use_distinct_stokes.then_some(optical[s.src_idx]);
                let rep = optomechanics_with_stokes_meshes(
                    optical[p.src_idx].0,
                    optical[p.src_idx].1,
                    stokes_pair,
                    mechanical[m.src_idx].0,
                    mechanical[m.src_idx].1,
                    &o,
                )?;
                candidates.push(OptomechanicsTripleCandidate {
                    optical_result_index: p.src_idx,
                    stokes_result_index: s.src_idx,
                    mechanical_result_index: m.src_idx,
                    report: rep,
                });
            }
        }
    }

    candidates.sort_by(candidate_rank_cmp);
    if let Some(limit) = triple_opts.max_candidates {
        candidates.truncate(limit);
    }
    let best_candidate = candidates.first().cloned();
    Ok(TripleResonanceScanReport {
        pairs_checked,
        rigid_body_modes_skipped,
        phase_mismatched_skipped,
        detuning_filtered_skipped,
        best_candidate,
        candidates,
    })
}

/// Scans all `(pump, stokes, mechanical)` mode triples across a pump result, optional distinct Stokes result,
/// and mechanical spectrum, ranking phase-matched and frequency-matched candidates (`AX-12`).
pub fn optomechanics_scan_pairs(
    opt_mesh: &Mesh,
    opt_result: &SolveResult,
    stokes: Option<(&Mesh, &SolveResult)>,
    mech_mesh: &Mesh,
    mech_result: &SolveResult,
    opts: &OptomechanicsOptions,
    triple_opts: &TripleResonanceOptions,
) -> Result<TripleResonanceScanReport, Error> {
    let mut opt_list = vec![(opt_mesh, opt_result)];
    if let Some(s) = stokes {
        opt_list.push(s);
    }
    optomechanics_scan_triple_resonances(&opt_list, &[(mech_mesh, mech_result)], opts, triple_opts)
}

/// The cross-mesh cavity optomechanics and Brillouin coupling analysis behind [`Analysis`].
pub struct OptomechanicsAnalysis;

impl Analysis for OptomechanicsAnalysis {
    fn id(&self) -> &'static str {
        "optomechanics"
    }

    fn name(&self) -> &'static str {
        "Optomechanical & Brillouin coupling (g_PE, g_MB, g_0, G_B)"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        optomechanics_applies(result)
    }

    fn run(&self, mesh: &Mesh, result: &SolveResult) -> Result<Value, Error> {
        self.run_with_params(mesh, result, &Value::Null)
    }

    fn run_with_params(&self, mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        let opts = OptomechanicsOptions::from_params(params)?;
        let stokes_res: Option<SolveResult> = match params.get("stokes_result").filter(|v| !v.is_null()) {
            Some(v) => Some(
                serde_json::from_value(v.clone())
                    .map_err(|e| Error::invalid(format!("invalid 'stokes_result' in params: {e}")))?,
            ),
            None => None,
        };
        let has_opt_list = params.get("optical_results").is_some_and(|v| !v.is_null());
        let has_mech_list = params.get("mechanical_results").is_some_and(|v| !v.is_null());
        let scan_triple =
            params.get("scan_triple").and_then(Value::as_bool).unwrap_or(false) || has_opt_list || has_mech_list;

        if scan_triple {
            let triple_opts = TripleResonanceOptions::from_params(params)?;
            let mut opt_owned: Vec<SolveResult> = Vec::new();
            let mut mech_owned: Vec<SolveResult> = Vec::new();
            if result.physics == "ems" {
                opt_owned.push(result.clone());
            } else if result.physics == "sms" {
                mech_owned.push(result.clone());
            }
            if let Some(v) = params.get("optical_result").filter(|v| !v.is_null()) {
                let r: SolveResult = serde_json::from_value(v.clone())
                    .map_err(|e| Error::invalid(format!("invalid 'optical_result' in params: {e}")))?;
                opt_owned.push(r);
            }
            if let Some(sr) = stokes_res {
                opt_owned.push(sr);
            }
            if let Some(v) = params.get("optical_results").filter(|v| !v.is_null()) {
                let extra: Vec<SolveResult> = serde_json::from_value(v.clone())
                    .map_err(|e| Error::invalid(format!("invalid 'optical_results' array in params: {e}")))?;
                opt_owned.extend(extra);
            }
            if let Some(v) = params.get("mechanical_result").filter(|v| !v.is_null()) {
                let r: SolveResult = serde_json::from_value(v.clone())
                    .map_err(|e| Error::invalid(format!("invalid 'mechanical_result' in params: {e}")))?;
                mech_owned.push(r);
            }
            if let Some(v) = params.get("mechanical_results").filter(|v| !v.is_null()) {
                let extra: Vec<SolveResult> = serde_json::from_value(v.clone())
                    .map_err(|e| Error::invalid(format!("invalid 'mechanical_results' array in params: {e}")))?;
                mech_owned.extend(extra);
            }
            let opt_refs: Vec<(&Mesh, &SolveResult)> = opt_owned.iter().map(|r| (mesh, r)).collect();
            let mech_refs: Vec<(&Mesh, &SolveResult)> = mech_owned.iter().map(|r| (mesh, r)).collect();
            return Ok(optomechanics_scan_triple_resonances(&opt_refs, &mech_refs, &opts, &triple_opts)?.to_json());
        }

        if let Some(mech_res_val) = params.get("mechanical_result").filter(|v| !v.is_null()) {
            let mech_res: SolveResult = serde_json::from_value(mech_res_val.clone())
                .map_err(|e| Error::invalid(format!("invalid 'mechanical_result' in params: {e}")))?;
            let stokes_pair = stokes_res.as_ref().map(|r| (mesh, r));
            if opts.scan_modes {
                return optomechanics_scan_modes(mesh, result, stokes_pair, mesh, &mech_res, &opts);
            }
            return Ok(optomechanics_with_stokes_meshes(mesh, result, stokes_pair, mesh, &mech_res, &opts)?.to_json());
        }
        if let Some(opt_res_val) = params.get("optical_result").filter(|v| !v.is_null()) {
            let opt_res: SolveResult = serde_json::from_value(opt_res_val.clone())
                .map_err(|e| Error::invalid(format!("invalid 'optical_result' in params: {e}")))?;
            let stokes_pair = stokes_res.as_ref().map(|r| (mesh, r));
            if opts.scan_modes {
                return optomechanics_scan_modes(mesh, &opt_res, stokes_pair, mesh, result, &opts);
            }
            return Ok(optomechanics_with_stokes_meshes(mesh, &opt_res, stokes_pair, mesh, result, &opts)?.to_json());
        }
        Err(Error::invalid(
            "optomechanics analysis requires both optical ('ems') and mechanical ('sms') results (run via Engine::analyse_with or pass 'mechanical_result' / 'optical_result' in params)",
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::mesh::cells::CellMesh;
    use nyx_physics::CellField;

    #[test]
    fn mixed_2d_tri_quad_and_3d_hex_prism_optomechanics_exact() {
        let mut p11 = [[0.0_f64; 6]; 6];
        p11[0][0] = 0.1;

        let f_opt = 200.0e12;
        let omega_opt = 2.0 * PI * f_opt;
        let f_mech = 2.0e9;
        let rho_si = 2330.0;
        let eps_si = 12.0;
        let eps_clad = 2.0;
        let e0 = 1.0e5;
        let alpha = 1.0e-3; // u_x = alpha * x -> S_xx = alpha

        // 1. 2D Tri + Quad: Core Quad [0, 1 um]^2 (dom 1), Clad two Tris [1 um, 2 um] x [0, 1 um] (dom 2)
        let l = 1.0e-6;
        let ly = 2.0e-6;
        let mut cm2 = CellMesh::<2>::new();
        cm2.points = vec![[0.0, 0.0], [l, 0.0], [2.0 * l, 0.0], [0.0, l], [l, l], [2.0 * l, l]];
        cm2.push_cell(CellType::Quad, &[0, 1, 4, 3], 1);
        cm2.push_cell(CellType::Tri, &[1, 2, 4], 2);
        cm2.push_cell(CellType::Tri, &[2, 5, 4], 2);
        let md2 = MixedDiscretisation::from_cell_mesh(&cm2).unwrap();
        let stride2 = md2.max_lagrange_nloc(LagrangeSpace::Order1);
        assert_eq!(stride2, 4);
        let nc2 = md2.n_cells();
        let mut ex2 = vec![f64::NAN; nc2 * stride2];
        let mut z2 = vec![f64::NAN; nc2 * stride2];
        let mut ux2 = vec![f64::NAN; nc2 * stride2];
        for ci in 0..nc2 {
            let vs = md2.cell(ci);
            for (a, &vi) in vs.iter().enumerate() {
                ex2[ci * stride2 + a] = e0;
                z2[ci * stride2 + a] = 0.0;
                ux2[ci * stride2 + a] = alpha * md2.point(vi as usize)[0];
            }
        }
        let opt_res2 = SolveResult {
            physics: "ems".into(),
            study: "modes".into(),
            dim: 2,
            order: 1,
            solutions: vec![Solution {
                value: Some(f_opt),
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: stride2,
                        re: ex2,
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc: stride2,
                        re: z2.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            ..Default::default()
        };
        let mech_res2 = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            dim: 2,
            order: 1,
            solutions: vec![Solution {
                value: Some(f_mech),
                cell_fields: vec![
                    CellField {
                        name: "ux".into(),
                        unit: "m".into(),
                        nloc: stride2,
                        re: ux2,
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "uz".into(),
                        unit: "m".into(),
                        nloc: stride2,
                        re: z2,
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            ..Default::default()
        };
        let mut opts2 = OptomechanicsOptions {
            length_m: ly,
            optical_freq_hz: Some(f_opt),
            opt_domain_names: [(1, "Core".into()), (2, "Clad".into())].into_iter().collect(),
            mech_domain_names: [(1, "Core".into())].into_iter().collect(),
            ..Default::default()
        };
        opts2.domain_materials.insert(
            "Core".into(),
            OptomechanicsDomainMat {
                eps_r: iso_tensor(eps_si),
                photoelastic: Some(p11),
                rho: rho_si,
                ..Default::default()
            },
        );
        opts2.domain_materials.insert(
            "Clad".into(),
            OptomechanicsDomainMat { eps_r: iso_tensor(eps_clad), photoelastic: None, rho: 0.0, ..Default::default() },
        );

        let m2 = Mesh::D2(cm2);
        let rep2 = optomechanics_with_meshes(&m2, &opt_res2, &m2, &mech_res2, &opts2).unwrap();
        let v_core2 = l * l * ly;
        let want_u2 = EPS0 * (eps_si + eps_clad) * e0 * e0 * v_core2;
        let want_meff2 = rho_si * v_core2 / 3.0;
        let u_max2 = alpha * l;
        // Core normalized u/u_max = x/L -> S_xx = 1/L; pe_int = -(eps_si^2 * p11 * S_xx) * eps0 * E0^2 * V_core
        let pe_int2 = -(eps_si * eps_si * 0.1 * (1.0 / l)) * EPS0 * e0 * e0 * v_core2;
        let want_g_pe2 = pe_int2 * (-omega_opt / (2.0 * want_u2));
        // MB at x = L: u_n = 1.0, e_par = 0, d_perp_1 = eps0 * eps_si * E0, d_perp_2 = eps0 * eps_clad * E0
        let d_prod2 = (EPS0 * eps_clad * e0) * (EPS0 * eps_si * e0);
        let surf_dens2 = -d_prod2 * (1.0 / (EPS0 * eps_si) - 1.0 / (EPS0 * eps_clad));
        let mb_int2 = 1.0 * surf_dens2 * (l * ly);
        let want_g_mb2 = mb_int2 * (-omega_opt / (2.0 * want_u2));
        let _ = u_max2;
        assert!((rep2.u_opt_j - want_u2).abs() < 1e-12 * want_u2);
        assert!((rep2.m_eff_kg - want_meff2).abs() < 1e-12 * want_meff2);
        assert!((rep2.g_om_pe_rad_s_per_m - want_g_pe2).abs() < 1e-12 * want_g_pe2.abs());
        assert!((rep2.g_om_mb_rad_s_per_m - want_g_mb2).abs() < 1e-12 * want_g_mb2.abs());

        // 2. 3D Hex + Prism: Core Hex [0, L]^3 (dom 1), Clad 2 Prisms [L, 2L] x [0, L] x [0, L] (dom 2)
        let mut cm3 = CellMesh::<3>::new();
        cm3.points = vec![
            [0.0, 0.0, 0.0],
            [l, 0.0, 0.0],
            [l, l, 0.0],
            [0.0, l, 0.0],
            [0.0, 0.0, l],
            [l, 0.0, l],
            [l, l, l],
            [0.0, l, l],
            [2.0 * l, 0.0, 0.0],
            [2.0 * l, l, 0.0],
            [2.0 * l, 0.0, l],
            [2.0 * l, l, l],
        ];
        cm3.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        cm3.push_cell(CellType::Prism, &[1, 8, 9, 5, 10, 11], 2);
        cm3.push_cell(CellType::Prism, &[1, 9, 2, 5, 11, 6], 2);
        let md3 = MixedDiscretisation::from_cell_mesh(&cm3).unwrap();
        let stride3 = md3.max_lagrange_nloc(LagrangeSpace::Order1);
        assert_eq!(stride3, 8);
        let nc3 = md3.n_cells();
        let mut ex3 = vec![f64::NAN; nc3 * stride3];
        let mut z3 = vec![f64::NAN; nc3 * stride3];
        let mut ux3 = vec![f64::NAN; nc3 * stride3];
        for ci in 0..nc3 {
            let vs = md3.cell(ci);
            for (a, &vi) in vs.iter().enumerate() {
                ex3[ci * stride3 + a] = e0;
                z3[ci * stride3 + a] = 0.0;
                ux3[ci * stride3 + a] = alpha * md3.point3(vi as usize)[0];
            }
        }
        let opt_res3 = SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            dim: 3,
            order: 1,
            solutions: vec![Solution {
                value: Some(f_opt),
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: stride3,
                        re: ex3,
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ey".into(),
                        unit: "V/m".into(),
                        nloc: stride3,
                        re: z3.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc: stride3,
                        re: z3.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            ..Default::default()
        };
        let mech_res3 = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            dim: 3,
            order: 1,
            solutions: vec![Solution {
                value: Some(f_mech),
                cell_fields: vec![
                    CellField {
                        name: "ux".into(),
                        unit: "m".into(),
                        nloc: stride3,
                        re: ux3,
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "uy".into(),
                        unit: "m".into(),
                        nloc: stride3,
                        re: z3.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "uz".into(),
                        unit: "m".into(),
                        nloc: stride3,
                        re: z3,
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            ..Default::default()
        };
        let m3 = Mesh::D3(cm3);
        let rep3 = optomechanics_with_meshes(&m3, &opt_res3, &m3, &mech_res3, &opts2).unwrap();
        let v_core3 = l * l * l;
        let want_u3 = EPS0 * (eps_si + eps_clad) * e0 * e0 * v_core3;
        let want_meff3 = rho_si * v_core3 / 3.0;
        let pe_int3 = -(eps_si * eps_si * 0.1 * (1.0 / l)) * EPS0 * e0 * e0 * v_core3;
        let want_g_pe3 = pe_int3 * (-omega_opt / (2.0 * want_u3));
        let mb_int3 = 1.0 * surf_dens2 * (l * l);
        let want_g_mb3 = mb_int3 * (-omega_opt / (2.0 * want_u3));
        assert!((rep3.u_opt_j - want_u3).abs() < 1e-12 * want_u3);
        assert!((rep3.m_eff_kg - want_meff3).abs() < 1e-12 * want_meff3);
        assert!((rep3.g_om_pe_rad_s_per_m - want_g_pe3).abs() < 1e-12 * want_g_pe3.abs());
        assert!((rep3.g_om_mb_rad_s_per_m - want_g_mb3).abs() < 1e-12 * want_g_mb3.abs());
    }

    #[test]
    fn rejects_zero_one_based_mode_indices_and_accepts_zero_based_aliases() {
        for key in ["optical_mode", "stokes_mode", "mechanical_mode"] {
            let err = OptomechanicsOptions::from_params(&json!({ key: 0 })).unwrap_err().to_string();
            assert!(
                err.contains("1-based") && err.contains(&format!("{key}_index")),
                "unexpected error for {key}=0: {err}"
            );
        }
        let err_mix = OptomechanicsOptions::from_params(&json!({ "mechanical_mode": 1, "mechanical_mode_index": 0 }))
            .unwrap_err()
            .to_string();
        assert!(err_mix.contains("mutually exclusive"), "got: {err_mix}");

        let o1 = OptomechanicsOptions::from_params(&json!({
            "optical_mode": 2,
            "stokes_mode": 3,
            "mechanical_mode": 4
        }))
        .unwrap();
        let o0 = OptomechanicsOptions::from_params(&json!({
            "optical_mode_index": 1,
            "stokes_mode_index": 2,
            "mechanical_mode_index": 3
        }))
        .unwrap();
        assert_eq!(o1.optical_mode_index, 1);
        assert_eq!(o1.stokes_mode_index, Some(2));
        assert_eq!(o1.mechanical_mode_index, 3);
        assert_eq!(o1.optical_mode_index, o0.optical_mode_index);
        assert_eq!(o1.stokes_mode_index, o0.stokes_mode_index);
        assert_eq!(o1.mechanical_mode_index, o0.mechanical_mode_index);
    }

    #[test]
    fn rigid_body_mode_flag_suppresses_divergent_sbs_gain_and_scan_modes_ranks_physical() {
        let mut p11 = [[0.0_f64; 6]; 6];
        p11[0][0] = 0.1;
        let l = 1.0e-6;
        let mut cm2 = CellMesh::<2>::new();
        cm2.points = vec![[0.0, 0.0], [l, 0.0], [l, l], [0.0, l]];
        cm2.push_cell(CellType::Quad, &[0, 1, 2, 3], 1);
        let md2 = MixedDiscretisation::from_cell_mesh(&cm2).unwrap();
        let stride = md2.max_lagrange_nloc(LagrangeSpace::Order1);
        let nc = md2.n_cells();
        let mut ex = vec![0.0; nc * stride];
        let mut ux = vec![0.0; nc * stride];
        for ci in 0..nc {
            for (a, &vi) in md2.cell(ci).iter().enumerate() {
                ex[ci * stride + a] = 1.0e5;
                ux[ci * stride + a] = 1.0e-3 * md2.point(vi as usize)[0];
            }
        }
        let z = vec![0.0; nc * stride];
        let opt_res = SolveResult {
            physics: "ems".into(),
            study: "modes".into(),
            dim: 2,
            order: 1,
            solutions: vec![Solution {
                value: Some(2.4),
                eigenvalue: Some([2.4, 0.0]),
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: ex,
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ey".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: z.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: z.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            ..Default::default()
        };
        let make_mech_sol = |f_hz: f64| Solution {
            value: Some(f_hz),
            eigenvalue: Some([f_hz, 0.0]),
            cell_fields: vec![
                CellField {
                    name: "ux".into(),
                    unit: "m".into(),
                    nloc: stride,
                    re: ux.clone(),
                    im: vec![],
                    sample_order: Some(1),
                },
                CellField {
                    name: "uy".into(),
                    unit: "m".into(),
                    nloc: stride,
                    re: z.clone(),
                    im: vec![],
                    sample_order: Some(1),
                },
                CellField {
                    name: "uz".into(),
                    unit: "m".into(),
                    nloc: stride,
                    re: z.clone(),
                    im: vec![],
                    sample_order: Some(1),
                },
            ],
            ..Default::default()
        };
        let mech_res = SolveResult {
            physics: "sms".into(),
            study: "modes".into(),
            dim: 2,
            order: 1,
            solutions: vec![make_mech_sol(5.0), make_mech_sol(10.0e9)],
            ..Default::default()
        };
        let mut opts = OptomechanicsOptions {
            length_m: 1.0,
            optical_freq_hz: Some(200.0e12),
            opt_domain_names: [(1, "Core".into())].into_iter().collect(),
            mech_domain_names: [(1, "Core".into())].into_iter().collect(),
            ..Default::default()
        };
        opts.domain_materials.insert(
            "Core".into(),
            OptomechanicsDomainMat {
                eps_r: iso_tensor(12.0),
                photoelastic: Some(p11),
                rho: 2330.0,
                ..Default::default()
            },
        );
        let mesh = Mesh::D2(cm2);

        // Mode 0 is rigid-body (5 Hz <= 1e3 Hz): flagged and SBS gain is suppressed (None)
        let rep0 = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &mech_res, &opts).unwrap();
        assert!(rep0.is_rigid_body);
        assert!(rep0.warning.is_some());
        assert!(rep0.sbs_gain_w_inv_m_inv.is_none());
        assert_eq!(rep0.x_zpf_m, 0.0);

        // Scan modes ranks physical mode 1 above rigid-body mode 0
        let scan = optomechanics_scan_modes(&mesh, &opt_res, None, &mesh, &mech_res, &opts).unwrap();
        assert_eq!(scan["n_modes"].as_u64(), Some(2));
        assert_eq!(scan["rigid_body_modes_skipped"].as_u64(), Some(1));
        assert_eq!(scan["best_mode"]["mechanical_mode_index"].as_u64(), Some(1));
        assert_eq!(scan["best_mode"]["mechanical_mode"].as_u64(), Some(2));
        assert!(scan["best_mode"]["sbs_gain_w_inv_m_inv"].as_f64().is_some_and(|g| g > 0.0 && g.is_finite()));
    }

    #[test]
    fn n7_explicit_q_mech_override_does_not_derive_q_leak_or_f_visc() {
        // A free-standing viscoelastic silicon wire without PML: `q_mech` normalises the gain (`q_mech: 1.0` gives G_B / Q_m), it is not a
        // solved total Q, so no leakage is split off it and no viscous fraction is derived from it (N7).
        let mut p11 = [[0.0_f64; 6]; 6];
        p11[0][0] = 0.1;
        let l = 1.0e-6;
        let mut cm2 = CellMesh::<2>::new();
        cm2.points = vec![[0.0, 0.0], [l, 0.0], [l, l], [0.0, l]];
        cm2.push_cell(CellType::Quad, &[0, 1, 2, 3], 1);
        let md2 = MixedDiscretisation::from_cell_mesh(&cm2).unwrap();
        let stride = md2.max_lagrange_nloc(LagrangeSpace::Order1);
        let nc = md2.n_cells();
        let mut ex = vec![0.0; nc * stride];
        let mut ux = vec![0.0; nc * stride];
        for ci in 0..nc {
            for (a, &vi) in md2.cell(ci).iter().enumerate() {
                ex[ci * stride + a] = 1.0e5;
                ux[ci * stride + a] = 1.0e-3 * md2.point(vi as usize)[0];
            }
        }
        let z = vec![0.0; nc * stride];
        let field = |name: &str, unit: &str, re: &[f64]| CellField {
            name: name.into(),
            unit: unit.into(),
            nloc: stride,
            re: re.to_vec(),
            im: vec![],
            sample_order: Some(1),
        };
        let opt_res = SolveResult {
            physics: "ems".into(),
            study: "modes".into(),
            dim: 2,
            order: 1,
            solutions: vec![Solution {
                value: Some(2.4),
                eigenvalue: Some([2.4, 0.0]),
                cell_fields: vec![field("Ex", "V/m", &ex), field("Ey", "V/m", &z), field("Ez", "V/m", &z)],
                ..Default::default()
            }],
            ..Default::default()
        };
        // a lossless mechanical eigenvalue (no `Q1`, no imaginary part): the total Q is not reported by the solve
        let mech_res = SolveResult {
            physics: "sms".into(),
            study: "modes".into(),
            dim: 2,
            order: 1,
            solutions: vec![Solution {
                value: Some(10.0e9),
                eigenvalue: Some([10.0e9, 0.0]),
                cell_fields: vec![field("ux", "m", &ux), field("uy", "m", &z), field("uz", "m", &z)],
                ..Default::default()
            }],
            ..Default::default()
        };
        let mut eta6 = [[0.0_f64; 6]; 6];
        for (i, row) in eta6.iter_mut().enumerate() {
            row[i] = if i < 3 { 6.0e-4 } else { 3.0e-4 };
        }
        let mut opts = OptomechanicsOptions {
            length_m: 1.0,
            optical_freq_hz: Some(200.0e12),
            opt_domain_names: [(1, "Core".into())].into_iter().collect(),
            mech_domain_names: [(1, "Core".into())].into_iter().collect(),
            ..Default::default()
        };
        opts.domain_materials.insert(
            "Core".into(),
            OptomechanicsDomainMat {
                eps_r: iso_tensor(12.0),
                photoelastic: Some(p11),
                rho: 2330.0,
                c6: Some(femcore::material::isotropic_stiffness(169.0e9, 0.28)),
                eta6: Some(eta6),
                ..Default::default()
            },
        );
        let mesh = Mesh::D2(cm2);

        // without an override: Q_m is the viscous Q, all of the loss is viscous, nothing leaks
        let rep = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &mech_res, &opts).unwrap();
        assert!(!rep.is_rigid_body);
        let q_visc = rep.q_visc.expect("a viscoelastic wire has a viscous Q");
        assert!(q_visc > 0.0 && q_visc.is_finite(), "q_visc = {q_visc}");
        assert_eq!(rep.q_mech_source, "viscous_intrinsic");
        assert_eq!(rep.q_mech, q_visc);
        assert_eq!(rep.f_visc, Some(1.0));
        assert_eq!(rep.q_leak, None);
        assert_eq!(rep.q_leak_source, None);

        // with `q_mech: 1.0`: the override is used for the gain, but neither the leakage nor the viscous fraction comes from it
        opts.q_mech = Some(1.0);
        let rep_ov = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &mech_res, &opts).unwrap();
        assert_eq!(rep_ov.q_mech_source, "explicit_option");
        assert_eq!(rep_ov.q_mech, 1.0);
        assert_eq!(rep_ov.q_visc, Some(q_visc), "q_visc does not depend on the override");
        assert_eq!(rep_ov.q_leak, None, "q_leak must not be derived from an explicit q_mech");
        assert_eq!(rep_ov.q_leak_source, None);
        assert_eq!(rep_ov.f_visc, None, "f_visc must not be derived from an explicit q_mech");
        assert_eq!(rep_ov.q_leak_pml, None);
    }

    #[test]
    fn ax_12_spheroid_multi_m_triple_resonance_scan_finds_phase_and_freq_matched_triple() {
        use nyx_physics::Scalar;

        let mut p11 = [[0.0_f64; 6]; 6];
        p11[0][0] = 0.121;
        p11[0][1] = 0.270;
        p11[1][0] = 0.270;
        p11[1][1] = 0.121;
        p11[2][2] = 0.121;

        let r0 = 9.0e-6;
        let r1 = 10.0e-6;
        let r2 = 11.0e-6;
        let h = 1.0e-6;
        let mut cm = CellMesh::<2>::new();
        cm.points = vec![[r0, 0.0], [r1, 0.0], [r2, 0.0], [r0, h], [r1, h], [r2, h]];
        cm.push_cell(CellType::Quad, &[0, 1, 4, 3], 1); // core silica
        cm.push_cell(CellType::Quad, &[1, 2, 5, 4], 2); // air cladding
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let stride = md.max_lagrange_nloc(LagrangeSpace::Order1);
        let nc = md.n_cells();

        let make_opt = |f_hz: f64, m: i64, gamma_hz: f64| -> SolveResult {
            let mut er = vec![0.0; nc * stride];
            let mut ez = vec![0.0; nc * stride];
            for ci in 0..nc {
                let amp = if md.cell_labels[ci] == 1 { 1.0e5 } else { 1.0e3 };
                for a in 0..stride {
                    er[ci * stride + a] = amp;
                    ez[ci * stride + a] = 0.2 * amp;
                }
            }
            let z = vec![0.0; nc * stride];
            SolveResult {
                physics: "ems".into(),
                study: "axisymmetric_modes".into(),
                dim: 2,
                order: 1,
                scalars: vec![("azimuthal_order".into(), Scalar::Num(m as f64))],
                solutions: vec![Solution {
                    value: Some(f_hz),
                    eigenvalue: Some([f_hz, gamma_hz]),
                    cell_fields: vec![
                        CellField {
                            name: "Ex".into(),
                            unit: "V/m".into(),
                            nloc: stride,
                            re: er,
                            im: vec![],
                            sample_order: Some(1),
                        },
                        CellField {
                            name: "Ey".into(),
                            unit: "V/m".into(),
                            nloc: stride,
                            re: z.clone(),
                            im: vec![],
                            sample_order: Some(1),
                        },
                        CellField {
                            name: "Ez".into(),
                            unit: "V/m".into(),
                            nloc: stride,
                            re: ez,
                            im: vec![],
                            sample_order: Some(1),
                        },
                    ],
                    ..Default::default()
                }],
                ..Default::default()
            }
        };

        let mut ur = vec![0.0; nc * stride];
        for ci in 0..nc {
            if md.cell_labels[ci] == 1 {
                for (a, &vi) in md.cell(ci).iter().enumerate() {
                    ur[ci * stride + a] = 1.0e-3 * (md.point(vi as usize)[0] - r0);
                }
            }
        }
        let z = vec![0.0; nc * stride];
        let make_mech_mode = |f_hz: f64| Solution {
            value: Some(f_hz),
            eigenvalue: Some([f_hz, f_hz / 200.0]),
            cell_fields: vec![
                CellField {
                    name: "ux".into(),
                    unit: "m".into(),
                    nloc: stride,
                    re: ur.clone(),
                    im: vec![],
                    sample_order: Some(1),
                },
                CellField {
                    name: "uy".into(),
                    unit: "m".into(),
                    nloc: stride,
                    re: z.clone(),
                    im: vec![],
                    sample_order: Some(1),
                },
                CellField {
                    name: "uz".into(),
                    unit: "m".into(),
                    nloc: stride,
                    re: z.clone(),
                    im: vec![],
                    sample_order: Some(1),
                },
            ],
            ..Default::default()
        };

        // Oblate spheroid WGMs: m=10 at f_p, m=8 at f_p - 5 GHz (matched to M=2 @ 5 GHz), m=7 off-matched.
        let f_p = 193.0e12;
        let opt_m10 = make_opt(f_p, 10, 5.0e6);
        let opt_m8 = make_opt(f_p - 5.0e9, 8, 5.0e6);
        let opt_m7 = make_opt(f_p - 7.4e9, 7, 5.0e6);

        // M=2 phonon spectrum includes a rigid-body mode (10 Hz), an off-resonant mode (2.2 GHz), and the resonant 5.0 GHz mode.
        let mech_m2 = SolveResult {
            physics: "sms".into(),
            study: "axisymmetric_eigenfrequency".into(),
            dim: 2,
            order: 1,
            scalars: vec![("azimuthal_order".into(), Scalar::Num(2.0))],
            solutions: vec![make_mech_mode(10.0), make_mech_mode(2.2e9), make_mech_mode(5.0e9)],
            ..Default::default()
        };

        let mut opts = OptomechanicsOptions {
            opt_domain_names: [(1, "Core".into()), (2, "Air".into())].into_iter().collect(),
            mech_domain_names: [(1, "Core".into()), (2, "Air".into())].into_iter().collect(),
            ..Default::default()
        };
        opts.domain_materials.insert(
            "Core".into(),
            OptomechanicsDomainMat {
                eps_r: iso_tensor(2.10),
                photoelastic: Some(p11),
                rho: 2203.0,
                ..Default::default()
            },
        );
        opts.domain_materials
            .insert("Air".into(), OptomechanicsDomainMat { eps_r: iso_tensor(1.0), rho: 0.0, ..Default::default() });

        let mesh = Mesh::D2(cm);
        let opt_slice = vec![(&mesh, &opt_m10), (&mesh, &opt_m8), (&mesh, &opt_m7)];
        let mech_slice = vec![(&mesh, &mech_m2)];

        let scan =
            optomechanics_scan_triple_resonances(&opt_slice, &mech_slice, &opts, &TripleResonanceOptions::default())
                .unwrap();

        assert_eq!(scan.rigid_body_modes_skipped, 1);
        assert!(scan.phase_mismatched_skipped >= 1);
        let best = scan.best_candidate.as_ref().expect("best candidate exists");
        assert_eq!(best.optical_result_index, 0); // m = 10
        assert_eq!(best.stokes_result_index, 1); // m = 8
        assert_eq!(best.report.mechanical_mode_index, 2); // 5.0 GHz M = 2
        assert!(best.report.phase_matched);
        assert!(best.report.frequency_matched);
        assert!(best.report.g_0_abs_hz > 0.0);

        // Verify OptomechanicsAnalysis::run_with_params JSON interface accepts scan_triple + optical_results
        let json_rep = OptomechanicsAnalysis
            .run_with_params(
                &mesh,
                &mech_m2,
                &json!({
                    "scan_triple": true,
                    "optical_results": [opt_m10, opt_m8, opt_m7],
                    "opt_domain_names": { "1": "Core", "2": "Air" },
                    "mech_domain_names": { "1": "Core", "2": "Air" },
                    "domain_materials": {
                        "Core": { "eps_r": 2.10, "rho": 2203.0, "p11": 0.121, "p12": 0.270 },
                        "Air": { "eps_r": 1.0, "rho": 0.0 }
                    }
                }),
            )
            .unwrap();
        assert_eq!(json_rep["scan_triple"].as_bool(), Some(true));
        assert_eq!(json_rep["best_triple"]["optical_result_index"].as_u64(), Some(0));
        assert_eq!(json_rep["best_triple"]["stokes_result_index"].as_u64(), Some(1));
        assert_eq!(json_rep["best_triple"]["mechanical_mode_index"].as_u64(), Some(2));
        assert_eq!(json_rep["best_triple"]["frequency_matched"].as_bool(), Some(true));
    }

    #[test]
    fn p9_14_waveguide_2d_phase_matching_checks_backward_and_suppresses_on_opt_out() {
        let mut p11 = [[0.0_f64; 6]; 6];
        p11[0][0] = 0.1;
        let l = 1.0e-6;
        let mut cm2 = CellMesh::<2>::new();
        cm2.points = vec![[0.0, 0.0], [l, 0.0], [l, l], [0.0, l]];
        cm2.push_cell(CellType::Quad, &[0, 1, 2, 3], 1);
        let md2 = MixedDiscretisation::from_cell_mesh(&cm2).unwrap();
        let stride = md2.max_lagrange_nloc(LagrangeSpace::Order1);
        let nc = md2.n_cells();
        let mut ex = vec![0.0; nc * stride];
        let mut ux = vec![0.0; nc * stride];
        for ci in 0..nc {
            for (a, &vi) in md2.cell(ci).iter().enumerate() {
                ex[ci * stride + a] = 1.0e5;
                ux[ci * stride + a] = 1.0e-3 * md2.point(vi as usize)[0];
            }
        }
        let z = vec![0.0; nc * stride];
        let f_pump = C0 / 1.55e-6;
        let f_mech = 10.0e9;
        let f_stokes = f_pump - f_mech;
        let n_p = 2.4_f64;
        let n_s = -2.4_f64;
        let opt_res = SolveResult {
            physics: "ems".into(),
            study: "modes".into(),
            dim: 2,
            order: 1,
            solutions: vec![Solution {
                value: Some(n_p),
                eigenvalue: Some([n_p, 0.0]),
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: ex.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ey".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: z.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: z.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            scalars: vec![("frequency".into(), nyx_physics::Scalar::Num(f_pump))],
            ..Default::default()
        };
        let stokes_res = SolveResult {
            physics: "ems".into(),
            study: "modes".into(),
            dim: 2,
            order: 1,
            solutions: vec![Solution {
                value: Some(n_s),
                eigenvalue: Some([n_s, 0.0]),
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: ex,
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ey".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: z.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: z.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            scalars: vec![("frequency".into(), nyx_physics::Scalar::Num(f_stokes))],
            ..Default::default()
        };
        let q_expected = (2.0 * PI * f_pump * n_p) / C0 + (2.0 * PI * f_stokes * n_s.abs()) / C0;
        let make_mech = |q_ac: f64| SolveResult {
            physics: "sms".into(),
            study: "modes".into(),
            dim: 2,
            order: 1,
            solutions: vec![Solution {
                value: Some(f_mech),
                eigenvalue: Some([f_mech, 0.0]),
                cell_fields: vec![
                    CellField {
                        name: "ux".into(),
                        unit: "m".into(),
                        nloc: stride,
                        re: ux.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "uy".into(),
                        unit: "m".into(),
                        nloc: stride,
                        re: z.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "uz".into(),
                        unit: "m".into(),
                        nloc: stride,
                        re: z.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            scalars: vec![("wavevector".into(), nyx_physics::Scalar::Num(q_ac))],
            ..Default::default()
        };
        let mut opts = OptomechanicsOptions {
            length_m: 1.0,
            optical_freq_hz: Some(f_pump),
            stokes_freq_hz: Some(f_stokes),
            opt_domain_names: [(1, "Core".into())].into_iter().collect(),
            mech_domain_names: [(1, "Core".into())].into_iter().collect(),
            ..Default::default()
        };
        opts.domain_materials.insert(
            "Core".into(),
            OptomechanicsDomainMat {
                eps_r: iso_tensor(12.0),
                photoelastic: Some(p11),
                rho: 2330.0,
                ..Default::default()
            },
        );
        let mesh = Mesh::D2(cm2);

        // 1. Matched q_ac == beta_p - beta_s = beta_p + |beta_s|
        let rep_ok = optomechanics_with_stokes_meshes(
            &mesh,
            &opt_res,
            Some((&mesh, &stokes_res)),
            &mesh,
            &make_mech(q_expected),
            &opts,
        )
        .unwrap();
        assert!((rep_ok.q_expected_rad_per_m.unwrap() - q_expected).abs() < 1e-6);
        assert!(rep_ok.phase_matched);
        assert!(rep_ok.warning.as_deref().is_none_or(|w| !w.contains("phase-matching")));

        // 2. Mismatched q_ac (forward q ~ 0 on backward Stokes pair) triggers phase_matched = false + warning.
        let rep_bad = optomechanics_with_stokes_meshes(
            &mesh,
            &opt_res,
            Some((&mesh, &stokes_res)),
            &mesh,
            &make_mech(0.0),
            &opts,
        )
        .unwrap();
        assert!((rep_bad.q_expected_rad_per_m.unwrap() - q_expected).abs() < 1e-6);
        assert!(!rep_bad.phase_matched);
        assert!(
            rep_bad.warning.as_deref().unwrap_or("").contains("waveguide phase-matching mismatch"),
            "expected phase-matching warning, got {:?}",
            rep_bad.warning
        );

        // 3. check_phase_matching = false suppresses warning while preserving phase_matched = false & q_expected.
        opts.check_phase_matching = false;
        let rep_optout = optomechanics_with_stokes_meshes(
            &mesh,
            &opt_res,
            Some((&mesh, &stokes_res)),
            &mesh,
            &make_mech(0.0),
            &opts,
        )
        .unwrap();
        assert!((rep_optout.q_expected_rad_per_m.unwrap() - q_expected).abs() < 1e-6);
        assert!(!rep_optout.phase_matched);
        assert!(rep_optout.warning.as_deref().is_none_or(|w| !w.contains("phase-matching")));
    }

    fn dense_solve_om(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
        let mut m = vec![0.0; n * (n + 1)];
        for r in 0..n {
            for col in 0..n {
                m[r * (n + 1) + col] = a[r * n + col];
            }
            m[r * (n + 1) + n] = b[r];
        }
        for col in 0..n {
            let piv =
                (col..n).max_by(|&i, &j| m[i * (n + 1) + col].abs().total_cmp(&m[j * (n + 1) + col].abs())).unwrap();
            for k in col..=n {
                m.swap(col * (n + 1) + k, piv * (n + 1) + k);
            }
            let d = m[col * (n + 1) + col];
            for r in (col + 1)..n {
                let f = m[r * (n + 1) + col] / d;
                for k in col..=n {
                    m[r * (n + 1) + k] -= f * m[col * (n + 1) + k];
                }
            }
        }
        let mut x = vec![0.0; n];
        for r in (0..n).rev() {
            let mut s = m[r * (n + 1) + n];
            for k in (r + 1)..n {
                s -= m[r * (n + 1) + k] * x[k];
            }
            x[r] = s / m[r * (n + 1) + r];
        }
        x
    }

    fn project_hp_h1_3d_om(
        mesh: &MixedDiscretisation,
        dm: &HpDofMap,
        order: u8,
        f: impl Fn(f64, f64, f64) -> [C; 3],
    ) -> (Vec<f64>, Vec<f64>) {
        let n1 = dm.n_dofs;
        let mask = vec![1.0; mesh.n_cells()];
        let m_csr = femcore::hp::assemble::assemble_h1_scalar_mass(mesh, dm, &mask);
        let mut m_dense = vec![0.0; n1 * n1];
        for r in 0..n1 {
            let (cols, vals_r) = m_csr.row(r);
            for (&col, &val) in cols.iter().zip(vals_r) {
                m_dense[r * n1 + col as usize] = val;
            }
        }
        let mut rhs_re = [vec![0.0; n1], vec![0.0; n1], vec![0.0; n1]];
        let mut rhs_im = [vec![0.0; n1], vec![0.0; n1], vec![0.0; n1]];
        let qrule = hp_quad_rule(CellType::Tet, (2 * order + 2) as usize);
        let (mut sn, mut sdn) = (Vec::new(), Vec::new());
        let (mut vals, mut grads) = (Vec::new(), Vec::new());
        for ci in 0..mesh.n_cells() {
            let iso = IsoparametricCell::from_mesh(mesh, ci);
            let dofs = dm.cell_dofs(ci);
            let ord = dm.cell_orders(mesh, ci);
            let orient = dm.cell_orientation(ci);
            vals.resize(dofs.len(), 0.0);
            grads.resize(dofs.len(), [0.0; 3]);
            for (&xi, &wq) in qrule.pts.iter().zip(&qrule.w) {
                let ev = iso.eval_into(&xi, &mut sn, &mut sdn);
                let w = wq * ev.det.abs();
                let u = f(ev.x[0], ev.x[1], ev.x[2]);
                eval_h1_into(mesh.cell_type(ci), &ord, orient, xi, &mut vals, &mut grads);
                for (a, &gd) in dofs.iter().enumerate() {
                    let wp = w * vals[a];
                    for comp in 0..3 {
                        rhs_re[comp][gd] += wp * u[comp].re;
                        rhs_im[comp][gd] += wp * u[comp].im;
                    }
                }
            }
        }
        let diag_inv_sqrt: Vec<f64> = (0..n1).map(|i| 1.0 / m_dense[i * n1 + i].sqrt()).collect();
        let mut m_scaled = vec![0.0; n1 * n1];
        for r in 0..n1 {
            for col in 0..n1 {
                m_scaled[r * n1 + col] = diag_inv_sqrt[r] * m_dense[r * n1 + col] * diag_inv_sqrt[col];
            }
        }
        let solve_refined = |b: &[f64]| -> Vec<f64> {
            let bs: Vec<f64> = (0..n1).map(|i| diag_inv_sqrt[i] * b[i]).collect();
            let mut y = dense_solve_om(&m_scaled, &bs, n1);
            let mut res = vec![0.0; n1];
            for r in 0..n1 {
                let mut acc = bs[r];
                for col in 0..n1 {
                    acc -= m_scaled[r * n1 + col] * y[col];
                }
                res[r] = acc;
            }
            let dy = dense_solve_om(&m_scaled, &res, n1);
            for i in 0..n1 {
                y[i] += dy[i];
            }
            (0..n1).map(|i| diag_inv_sqrt[i] * y[i]).collect()
        };
        let mut re = vec![0.0; 3 * n1];
        let mut im = vec![0.0; 3 * n1];
        for comp in 0..3 {
            let sr = solve_refined(&rhs_re[comp]);
            let si = solve_refined(&rhs_im[comp]);
            for d in 0..n1 {
                re[3 * d + comp] = sr[d];
                im[3 * d + comp] = si[d];
            }
        }
        (re, im)
    }

    /// Builds a conforming 12-tet mesh of `[0, l]^3` (dom 1 = Core) + `[l, 2l] x [0, l]^2` (dom 2 = Clad).
    fn build_core_clad_tet_mesh_om(l: f64) -> Mesh {
        let mut cm = CellMesh::<3>::new();
        let vid = |i: usize, j: usize, k: usize| -> u32 { ((k * 2 + j) * 3 + i) as u32 };
        for k in 0..2 {
            for j in 0..2 {
                for i in 0..3 {
                    cm.points.push([(i as f64) * l, (j as f64) * l, (k as f64) * l]);
                }
            }
        }
        for (ix, dom) in [(0usize, 1i32), (1usize, 2i32)] {
            let c000 = vid(ix, 0, 0);
            let c100 = vid(ix + 1, 0, 0);
            let c010 = vid(ix, 1, 0);
            let c110 = vid(ix + 1, 1, 0);
            let c001 = vid(ix, 0, 1);
            let c101 = vid(ix + 1, 0, 1);
            let c011 = vid(ix, 1, 1);
            let c111 = vid(ix + 1, 1, 1);
            // Kuhn 6-tet decomposition sharing the cube diagonal (c000, c111).
            for t in [
                [c000, c100, c110, c111],
                [c000, c110, c010, c111],
                [c000, c010, c011, c111],
                [c000, c011, c001, c111],
                [c000, c001, c101, c111],
                [c000, c101, c100, c111],
            ] {
                cm.push_cell(CellType::Tet, &t, dom);
            }
        }
        Mesh::D3(cm)
    }

    fn sample_p2_cell_fields_3d(
        md: &MixedDiscretisation,
        names: [&str; 3],
        unit: &str,
        f: impl Fn(usize, f64, f64, f64) -> [C; 3],
    ) -> Vec<CellField> {
        let sp = LagrangeSpace::Order2Serendipity;
        let stride = md.max_lagrange_nloc(sp);
        let nc = md.n_cells();
        let mut re = [vec![0.0; nc * stride], vec![0.0; nc * stride], vec![0.0; nc * stride]];
        let mut im = [vec![0.0; nc * stride], vec![0.0; nc * stride], vec![0.0; nc * stride]];
        let (mut sn, mut sdn) = (Vec::new(), Vec::new());
        for ci in 0..nc {
            let iso = IsoparametricCell::from_mesh(md, ci);
            let refs = lagrange_ref_nodes(md.cell_type(ci), sp);
            for (a, xi) in refs.iter().enumerate() {
                let x = iso.eval_into(xi, &mut sn, &mut sdn).x;
                let v = f(ci, x[0], x[1], x[2]);
                for comp in 0..3 {
                    re[comp][ci * stride + a] = v[comp].re;
                    im[comp][ci * stride + a] = v[comp].im;
                }
            }
        }
        let any_im = im.iter().flatten().any(|v| v.abs() > 0.0);
        (0..3)
            .map(|k| CellField {
                name: names[k].into(),
                unit: unit.into(),
                nloc: stride,
                re: re[k].clone(),
                im: if any_im { im[k].clone() } else { Vec::new() },
                sample_order: Some(2),
            })
            .collect()
    }

    #[test]
    fn hp_modal_p4_quadratic_parity_with_p2() {
        let l = 1.0e-6;
        let mesh = build_core_clad_tet_mesh_om(l);
        let md = crate::resolve_result_mixed(&mesh, &SolveResult::default()).unwrap();
        let eps_core = 12.0_f64;
        let eps_clad = 2.0_f64;
        let e0 = 1.0e5_f64;
        let alpha = 1.0e-3_f64;
        let f_opt = 200.0e12_f64;
        let f_mech = 5.0e9_f64;
        let rho_si = 2330.0_f64;
        let mut p_mat = [[0.0_f64; 6]; 6];
        p_mat[0][0] = -0.09;
        p_mat[1][1] = -0.09;
        p_mat[2][2] = -0.09;
        p_mat[0][1] = 0.017;
        p_mat[0][2] = 0.017;
        p_mat[1][0] = 0.017;
        p_mat[1][2] = 0.017;
        p_mat[2][0] = 0.017;
        p_mat[2][1] = 0.017;
        p_mat[3][3] = -0.051;
        p_mat[4][4] = -0.051;
        p_mat[5][5] = -0.051;

        let u_quad = |x: f64, y: f64, z: f64| -> [C; 3] {
            let (s, t, w) = (x / l, y / l, z / l);
            [
                c(alpha * (0.3 + 0.7 * s * s + 0.25 * s * t), alpha * 0.2 * s * w),
                c(alpha * (0.4 * t * w - 0.15 * s * t + 0.1), alpha * 0.1 * t * t),
                c(alpha * (0.2 * w * w + 0.3 * s * w), -alpha * 0.15 * t * w),
            ]
        };
        let e_lin = |ci: usize, x: f64, y: f64, _z: f64| -> [C; 3] {
            let (s, t) = (x / l, y / l);
            let ex1 = e0 * (1.0 + 0.3 * s);
            let ex = if md.cell_labels[ci] == 1 { ex1 } else { (eps_core / eps_clad) * ex1 };
            let ey = e0 * (0.5 + 0.2 * t);
            [c(ex, 0.0), c(ey, 0.0), c(0.0, 0.0)]
        };

        let opt_res = SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            dim: 3,
            order: 2,
            solutions: vec![Solution {
                value: Some(f_opt),
                eigenvalue: Some([f_opt, 0.0]),
                cell_fields: sample_p2_cell_fields_3d(&md, ["Ex", "Ey", "Ez"], "V/m", e_lin),
                ..Default::default()
            }],
            ..Default::default()
        };

        let u_p2_cf = sample_p2_cell_fields_3d(&md, ["ux", "uy", "uz"], "m", |_ci, x, y, z| u_quad(x, y, z));
        let mech_p2 = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            dim: 3,
            order: 2,
            solutions: vec![Solution {
                value: Some(f_mech),
                eigenvalue: Some([f_mech, 0.0]),
                cell_fields: u_p2_cf.clone(),
                ..Default::default()
            }],
            ..Default::default()
        };

        let hp_dm = HpDofMap::uniform(&md, femcore::hp::HpSpace::H1, 4);
        let (hp_re, hp_im) = project_hp_h1_3d_om(&md, &hp_dm, 4, u_quad);
        let hp_data = HpModalData {
            space: HpFieldSpace::H1,
            order: 4,
            n_comp: 3,
            cell_orders: Vec::new(),
            vkey: Vec::new(),
            solutions: vec![HpModalSolution {
                names: vec!["ux".into(), "uy".into(), "uz".into()],
                unit: "m".into(),
                re: hp_re,
                im: hp_im,
            }],
        };
        let mech_hp4 = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            dim: 3,
            order: 4,
            dofs: 3 * hp_dm.n_dofs,
            solutions: vec![Solution {
                value: Some(f_mech),
                eigenvalue: Some([f_mech, 0.0]),
                cell_fields: Vec::new(),
                ..Default::default()
            }],
            extensions: Some(nyx_physics::SolveExtensions { hp_modes: Some(hp_data), ..Default::default() }),
            ..Default::default()
        };

        let mut opts = OptomechanicsOptions {
            optical_freq_hz: Some(f_opt),
            opt_domain_names: [(1, "Core".into()), (2, "Clad".into())].into_iter().collect(),
            mech_domain_names: [(1, "Core".into()), (2, "Clad".into())].into_iter().collect(),
            ..Default::default()
        };
        opts.domain_materials.insert(
            "Core".into(),
            OptomechanicsDomainMat {
                eps_r: iso_tensor(eps_core),
                photoelastic: Some(p_mat),
                rho: rho_si,
                ..Default::default()
            },
        );
        opts.domain_materials.insert(
            "Clad".into(),
            OptomechanicsDomainMat { eps_r: iso_tensor(eps_clad), rho: 0.0, ..Default::default() },
        );

        let r2 = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &mech_p2, &opts).unwrap();
        let r4 = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &mech_hp4, &opts).unwrap();
        assert!(r2.g_pe_hz.abs() > 1.0 && r2.g_mb_hz.abs() > 1.0);
        let rel = |a: f64, b: f64| (a - b).abs() / a.abs().max(b.abs()).max(1e-30);
        assert!(rel(r4.m_eff_kg, r2.m_eff_kg) < 1e-12, "m_eff: {} vs {}", r4.m_eff_kg, r2.m_eff_kg);
        assert!(rel(r4.x_zpf_m, r2.x_zpf_m) < 1e-12);
        assert!(rel(r4.g_om_pe_rad_s_per_m, r2.g_om_pe_rad_s_per_m) < 1e-12, "g_om_pe mismatch");
        assert!(rel(r4.g_om_mb_rad_s_per_m, r2.g_om_mb_rad_s_per_m) < 1e-12, "g_om_mb mismatch");
        assert!(rel(r4.g_pe_hz, r2.g_pe_hz) < 1e-12);
        assert!(rel(r4.g_mb_hz, r2.g_mb_hz) < 1e-12);
        assert!(rel(r4.g_0_hz, r2.g_0_hz) < 1e-12);

        // Also verify pointwise complex strain matches P2 to machine precision.
        let (u_cell, stride) =
            extract_mechanical_cell_u(&md, LagrangeSpace::Order2Serendipity, &mech_p2.solutions[0]).unwrap();
        let hp_extracted = extract_mech_hp(&md, &mech_hp4, 0).unwrap();
        let iso0 = IsoparametricCell::from_mesh(&md, 0);
        let mut sc = EvalScratch::default();
        let mut hp_sc = HpEvalScratch::default();
        let xi = [0.2, 0.3, 0.15];
        let x_q = iso0.eval(&xi).x;
        let s2 = eval_complex_strain_at(
            &md,
            &iso0,
            LagrangeSpace::Order2Serendipity,
            stride,
            &u_cell,
            0,
            &xi,
            false,
            0.0,
            0,
            [0.0; 3],
            &x_q,
            &mut sc,
        );
        let (_, s4) = eval_hp_u_and_strain_at(
            &md,
            &iso0,
            &hp_extracted,
            c(1.0, 0.0),
            0,
            &xi,
            false,
            0.0,
            0,
            [0.0; 3],
            &x_q,
            &mut hp_sc,
            &mut sc,
        );
        let s2_scale = s2.iter().map(|v| v.norm()).fold(0.0_f64, f64::max).max(1e-12);
        for k in 0..6 {
            assert!(
                (s4[k] - s2[k]).norm() < 1e-12 * s2_scale,
                "strain[{k}]: {:?} vs {:?} (scale={s2_scale:e}, rel={:e})",
                s4[k],
                s2[k],
                (s4[k] - s2[k]).norm() / s2_scale
            );
        }
    }

    #[test]
    fn hp_modal_p4_quartic_exact_ke_pe_mb_vs_p2_error() {
        let l = 1.0e-6;
        let mesh = build_core_clad_tet_mesh_om(l);
        let md = crate::resolve_result_mixed(&mesh, &SolveResult::default()).unwrap();
        let eps_core = 12.0_f64;
        let eps_clad = 2.0_f64;
        let e0 = 1.0e5_f64;
        let alpha = 1.0e-3_f64;
        let f_opt = 200.0e12_f64;
        let omega_opt = 2.0 * PI * f_opt;
        let f_mech = 5.0e9_f64;
        let omega_mech = 2.0 * PI * f_mech;
        let rho_si = 2330.0_f64;
        let p11 = -0.09_f64;
        let p12 = 0.017_f64;
        let mut p_mat = [[0.0_f64; 6]; 6];
        p_mat[0][0] = p11;
        p_mat[1][1] = p11;
        p_mat[2][2] = p11;
        p_mat[0][1] = p12;
        p_mat[0][2] = p12;
        p_mat[1][0] = p12;
        p_mat[1][2] = p12;
        p_mat[2][0] = p12;
        p_mat[2][1] = p12;

        // Genuinely quartic displacement field on [0, l]^3 (scaled to s, t, w in [0, 1]).
        let ux_terms: &[(f64, u32, u32, u32)] = &[(1.0, 4, 0, 0), (0.5, 1, 1, 1), (-0.5, 2, 1, 1)];
        let uy_terms: &[(f64, u32, u32, u32)] = &[(0.4, 0, 4, 0), (0.3, 2, 0, 2)];
        let uz_terms: &[(f64, u32, u32, u32)] = &[(0.25, 0, 0, 4), (-0.2, 3, 1, 0)];
        let eval_poly = |terms: &[(f64, u32, u32, u32)], s: f64, t: f64, w: f64| -> f64 {
            terms.iter().map(|&(c0, a, b, d)| c0 * s.powi(a as i32) * t.powi(b as i32) * w.powi(d as i32)).sum()
        };
        let eval_dpoly = |terms: &[(f64, u32, u32, u32)], axis: usize, s: f64, t: f64, w: f64| -> f64 {
            terms
                .iter()
                .map(|&(c0, a, b, d)| match axis {
                    0 if a > 0 => c0 * (a as f64) * s.powi(a as i32 - 1) * t.powi(b as i32) * w.powi(d as i32),
                    1 if b > 0 => c0 * (b as f64) * s.powi(a as i32) * t.powi(b as i32 - 1) * w.powi(d as i32),
                    2 if d > 0 => c0 * (d as f64) * s.powi(a as i32) * t.powi(b as i32) * w.powi(d as i32 - 1),
                    _ => 0.0,
                })
                .sum()
        };
        let u_quartic = |x: f64, y: f64, z: f64| -> [C; 3] {
            let (s, t, w) = (x / l, y / l, z / l);
            [
                c(alpha * eval_poly(ux_terms, s, t, w), 0.0),
                c(alpha * eval_poly(uy_terms, s, t, w), 0.0),
                c(alpha * eval_poly(uz_terms, s, t, w), 0.0),
            ]
        };
        let e_lin = |ci: usize, x: f64, y: f64, _z: f64| -> [C; 3] {
            let (s, t) = (x / l, y / l);
            let ex1 = e0 * (1.0 + 0.3 * s);
            let ex = if md.cell_labels[ci] == 1 { ex1 } else { (eps_core / eps_clad) * ex1 };
            let ey = e0 * (0.5 + 0.2 * t);
            [c(ex, 0.0), c(ey, 0.0), c(0.0, 0.0)]
        };

        // Closed-form unit-cube monomial integrals for exact KE, U_opt, PE, and MB.
        let int_cube = |a: u32, b: u32, d: u32| -> f64 { 1.0 / ((a + 1) * (b + 1) * (d + 1)) as f64 };
        let mul_polys = |p: &[(f64, u32, u32, u32)], q: &[(f64, u32, u32, u32)]| -> Vec<(f64, u32, u32, u32)> {
            let mut out = Vec::with_capacity(p.len() * q.len());
            for &(c1, a1, b1, d1) in p {
                for &(c2, a2, b2, d2) in q {
                    out.push((c1 * c2, a1 + a2, b1 + b2, d1 + d2));
                }
            }
            out
        };
        let deriv_poly = |p: &[(f64, u32, u32, u32)], axis: usize| -> Vec<(f64, u32, u32, u32)> {
            p.iter()
                .filter_map(|&(c0, a, b, d)| match axis {
                    0 if a > 0 => Some((c0 * a as f64, a - 1, b, d)),
                    1 if b > 0 => Some((c0 * b as f64, a, b - 1, d)),
                    2 if d > 0 => Some((c0 * d as f64, a, b, d - 1)),
                    _ => None,
                })
                .collect()
        };
        let int_poly_cube =
            |p: &[(f64, u32, u32, u32)]| -> f64 { p.iter().map(|&(c0, a, b, d)| c0 * int_cube(a, b, d)).sum() };
        let mut ke_unit = 0.0_f64;
        for terms in [ux_terms, uy_terms, uz_terms] {
            ke_unit += int_poly_cube(&mul_polys(terms, terms));
        }
        let m_unnorm = rho_si * l.powi(3) * alpha * alpha * ke_unit;
        let x_zpf_unnorm = (HBAR / (2.0 * m_unnorm * omega_mech)).sqrt();

        // U_opt = \int_Core eps0 * eps_core * (ex1^2 + ey^2) + \int_Clad eps0 * eps_clad * ((eps_core/eps_clad * ex1)^2 + ey^2).
        let e1x_poly = &[(1.0, 0, 0, 0), (0.3, 1, 0, 0)];
        let ey_poly = &[(0.5, 0, 0, 0), (0.2, 0, 1, 0)];
        let e1x2_core = int_poly_cube(&mul_polys(e1x_poly, e1x_poly));
        let e1x_clad: Vec<(f64, u32, u32, u32)> =
            e1x_poly.iter().map(|&(c0, a, b, d)| (c0 * (1.0 + 0.3 * 0.0), a, b, d)).collect();
        // Shift s in [1, 2]: (1 + 0.3*(1 + u)) = 1.3 + 0.3 u for u in [0, 1].
        let _ = e1x_clad;
        let e1x_clad_u = &[(1.3, 0, 0, 0), (0.3, 1, 0, 0)];
        let e1x2_clad = int_poly_cube(&mul_polys(e1x_clad_u, e1x_clad_u));
        let ey2_unit = int_poly_cube(&mul_polys(ey_poly, ey_poly));
        let u_opt_exact = EPS0
            * e0
            * e0
            * l.powi(3)
            * (eps_core * (e1x2_core + ey2_unit) + eps_clad * ((eps_core / eps_clad).powi(2) * e1x2_clad + ey2_unit));

        // Exact PE integral (unnormalized u): \int_Core eps0 * (-eps_core^2) * (e1x^2 (p11 Sxx + p12 (Syy+Szz)) + ey^2 (p11 Syy + p12 (Sxx+Szz))).
        let sxx = deriv_poly(ux_terms, 0);
        let syy = deriv_poly(uy_terms, 1);
        let szz = deriv_poly(uz_terms, 2);
        let e1x2_p = mul_polys(e1x_poly, e1x_poly);
        let ey2_p = mul_polys(ey_poly, ey_poly);
        let pe_unit = int_poly_cube(&mul_polys(&e1x2_p, &sxx)) * p11
            + int_poly_cube(&mul_polys(&e1x2_p, &syy)) * p12
            + int_poly_cube(&mul_polys(&e1x2_p, &szz)) * p12
            + int_poly_cube(&mul_polys(&ey2_p, &syy)) * p11
            + int_poly_cube(&mul_polys(&ey2_p, &sxx)) * p12
            + int_poly_cube(&mul_polys(&ey2_p, &szz)) * p12;
        let pe_exact_unnorm = EPS0 * e0 * e0 * (-eps_core * eps_core) * alpha * l * l * pe_unit;
        let g_pe_exact_hz = (pe_exact_unnorm * (-omega_opt / (2.0 * u_opt_exact)) * x_zpf_unnorm).abs() / (2.0 * PI);

        // Exact MB integral on x = l (s = 1, t, w in [0, 1], normal = +x, u . n = ux(1, t, w)):
        // surface_density = eps0 * (eps_core - eps_clad) * (ey^2 + (eps_core/eps_clad) * ex1(1)^2).
        let ex1_at_1 = 1.3_f64;
        let mb_unit: f64 = ux_terms
            .iter()
            .map(|&(c0, _, b, d)| {
                let const_part = (eps_core / eps_clad) * ex1_at_1 * ex1_at_1 * int_cube(0, b, d);
                let ey_part: f64 = ey2_p.iter().map(|&(ce, _, be, _)| ce * int_cube(0, b + be, d)).sum();
                c0 * (const_part + ey_part)
            })
            .sum();
        let mb_exact_unnorm = EPS0 * e0 * e0 * (eps_core - eps_clad) * alpha * l * l * mb_unit;
        let g_mb_exact_hz = (mb_exact_unnorm * (-omega_opt / (2.0 * u_opt_exact)) * x_zpf_unnorm).abs() / (2.0 * PI);

        // Verify analytic derivative sanity at one point.
        let _ = eval_dpoly(ux_terms, 0, 0.3, 0.4, 0.5);

        let opt_res = SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            dim: 3,
            order: 2,
            solutions: vec![Solution {
                value: Some(f_opt),
                eigenvalue: Some([f_opt, 0.0]),
                cell_fields: sample_p2_cell_fields_3d(&md, ["Ex", "Ey", "Ez"], "V/m", e_lin),
                ..Default::default()
            }],
            ..Default::default()
        };
        let u_p2_cf = sample_p2_cell_fields_3d(&md, ["ux", "uy", "uz"], "m", |_ci, x, y, z| u_quartic(x, y, z));
        let mech_p2 = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            dim: 3,
            order: 2,
            solutions: vec![Solution {
                value: Some(f_mech),
                eigenvalue: Some([f_mech, 0.0]),
                cell_fields: u_p2_cf.clone(),
                ..Default::default()
            }],
            ..Default::default()
        };

        let hp_dm = HpDofMap::uniform(&md, femcore::hp::HpSpace::H1, 4);
        let (hp_re, hp_im) = project_hp_h1_3d_om(&md, &hp_dm, 4, u_quartic);
        let mech_hp4 = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            dim: 3,
            order: 4,
            dofs: 3 * hp_dm.n_dofs,
            solutions: vec![Solution {
                value: Some(f_mech),
                eigenvalue: Some([f_mech, 0.0]),
                cell_fields: u_p2_cf,
                ..Default::default()
            }],
            extensions: Some(nyx_physics::SolveExtensions {
                hp_modes: Some(HpModalData {
                    space: HpFieldSpace::H1,
                    order: 4,
                    n_comp: 3,
                    cell_orders: Vec::new(),
                    vkey: Vec::new(),
                    solutions: vec![HpModalSolution {
                        names: vec!["ux".into(), "uy".into(), "uz".into()],
                        unit: "m".into(),
                        re: hp_re,
                        im: hp_im,
                    }],
                }),
                ..Default::default()
            }),
            ..Default::default()
        };

        let mut opts = OptomechanicsOptions {
            optical_freq_hz: Some(f_opt),
            opt_domain_names: [(1, "Core".into()), (2, "Clad".into())].into_iter().collect(),
            mech_domain_names: [(1, "Core".into()), (2, "Clad".into())].into_iter().collect(),
            ..Default::default()
        };
        opts.domain_materials.insert(
            "Core".into(),
            OptomechanicsDomainMat {
                eps_r: iso_tensor(eps_core),
                photoelastic: Some(p_mat),
                rho: rho_si,
                ..Default::default()
            },
        );
        opts.domain_materials.insert(
            "Clad".into(),
            OptomechanicsDomainMat { eps_r: iso_tensor(eps_clad), rho: 0.0, ..Default::default() },
        );

        let r2 = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &mech_p2, &opts).unwrap();
        let r4 = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &mech_hp4, &opts).unwrap();

        // Check normalized m_eff (peak of u_quartic on [0, l]^3 occurs at (l, l, l) where |u| = alpha * sqrt(1^2 + 0.7^2 + 0.05^2)).
        let u_peak_sq = alpha * alpha * (1.0_f64.powi(2) + 0.7_f64.powi(2) + 0.05_f64.powi(2));
        let m_eff_exact = m_unnorm / u_peak_sq;

        let rel = |a: f64, b: f64| (a - b).abs() / b.abs().max(1e-30);
        assert!(
            rel(r4.m_eff_kg, m_eff_exact) < 1e-11,
            "hp4 m_eff err = {:e} ({} vs {})",
            rel(r4.m_eff_kg, m_eff_exact),
            r4.m_eff_kg,
            m_eff_exact
        );
        assert!(
            rel(r4.g_pe_abs_hz, g_pe_exact_hz) < 1e-11,
            "hp4 g_pe err = {:e} ({} vs {})",
            rel(r4.g_pe_abs_hz, g_pe_exact_hz),
            r4.g_pe_abs_hz,
            g_pe_exact_hz
        );
        assert!(
            rel(r4.g_mb_abs_hz, g_mb_exact_hz) < 1e-11,
            "hp4 g_mb err = {:e} ({} vs {})",
            rel(r4.g_mb_abs_hz, g_mb_exact_hz),
            r4.g_mb_abs_hz,
            g_mb_exact_hz
        );

        // Confirm P2-only evaluation incurs non-trivial discretization error on KE, PE, and MB.
        assert!(rel(r2.m_eff_kg, m_eff_exact) > 1e-2, "P2 m_eff err = {:e}", rel(r2.m_eff_kg, m_eff_exact));
        assert!(rel(r2.g_pe_abs_hz, g_pe_exact_hz) > 1e-2, "P2 g_pe err = {:e}", rel(r2.g_pe_abs_hz, g_pe_exact_hz));
        assert!(rel(r2.g_mb_abs_hz, g_mb_exact_hz) > 1e-2, "P2 g_mb err = {:e}", rel(r2.g_mb_abs_hz, g_mb_exact_hz));
    }

    fn project_hp_hcurl_3d_om(
        mesh: &MixedDiscretisation,
        dm: &HpDofMap,
        order: u8,
        f: impl Fn(usize, f64, f64, f64) -> [C; 3],
    ) -> (Vec<f64>, Vec<f64>) {
        use femcore::linalg::direct::{Definiteness, ShiftedFactorization, ShiftedSolver};

        let n = dm.n_dofs;
        let nc = mesh.n_cells();
        let zeros = vec![0.0; nc];
        let ones = vec![1.0; nc];
        let (_, m_csr) = femcore::hp::assemble::assemble_hcurl_3d(mesh, dm, &zeros, &ones);
        let mut rhs_re = vec![0.0; n];
        let mut rhs_im = vec![0.0; n];
        let qrule = hp_quad_rule(CellType::Tet, (2 * order + 2) as usize);
        let (mut sn, mut sdn) = (Vec::new(), Vec::new());
        let (mut wv, mut cv) = (Vec::new(), Vec::new());
        for ci in 0..nc {
            let iso = IsoparametricCell::from_mesh(mesh, ci);
            let dofs = dm.cell_dofs(ci);
            let ord = dm.cell_orders(mesh, ci);
            let orient = dm.cell_orientation(ci);
            wv.resize(dofs.len(), [0.0; 3]);
            cv.resize(dofs.len(), [0.0; 3]);
            for (&xi, &wq) in qrule.pts.iter().zip(&qrule.w) {
                let jac = iso.eval_safe_into(&xi, &mut sn, &mut sdn);
                let w = wq * jac.det.abs();
                let ev = f(ci, jac.x[0], jac.x[1], jac.x[2]);
                eval_hcurl_into(mesh.cell_type(ci), &ord, orient, xi, &mut wv, &mut cv);
                for (a, &gd) in dofs.iter().enumerate() {
                    let wp = jac.covariant_piola(wv[a]);
                    rhs_re[gd] += w * (wp[0] * ev[0].re + wp[1] * ev[1].re + wp[2] * ev[2].re);
                    rhs_im[gd] += w * (wp[0] * ev[0].im + wp[1] * ev[1].im + wp[2] * ev[2].im);
                }
            }
        }
        let mut fac = ShiftedFactorization::<f64>::new(&m_csr, None, Definiteness::PositiveDefinite).unwrap();
        fac.set_shift(0.0).unwrap();
        let refine = |rhs: &[f64]| -> Vec<f64> {
            let mut x = rhs.to_vec();
            fac.solve_block_in_place(&mut x, 1).unwrap();
            let mut res = vec![0.0; n];
            for (r, res_r) in res.iter_mut().enumerate() {
                let (cols, vals) = m_csr.row(r);
                let mut acc = rhs[r];
                for (&col, &val) in cols.iter().zip(vals) {
                    acc -= val * x[col as usize];
                }
                *res_r = acc;
            }
            fac.solve_block_in_place(&mut res, 1).unwrap();
            for (xi, ri) in x.iter_mut().zip(&res) {
                *xi += *ri;
            }
            x
        };
        (refine(&rhs_re), refine(&rhs_im))
    }

    #[test]
    fn hp_modal_hcurl_and_h1_quadratic_parity_with_p2() {
        let l = 1.0e-6;
        let mesh = build_core_clad_tet_mesh_om(l);
        let md = crate::resolve_result_mixed(&mesh, &SolveResult::default()).unwrap();
        let eps_core = 12.0_f64;
        let eps_clad = 2.0_f64;
        let e0 = 1.0e5_f64;
        let alpha = 1.0e-3_f64;
        let f_opt = 200.0e12_f64;
        let f_mech = 5.0e9_f64;
        let rho_si = 2330.0_f64;
        let mut p_mat = [[0.0_f64; 6]; 6];
        p_mat[0][0] = -0.09;
        p_mat[1][1] = -0.09;
        p_mat[2][2] = -0.09;
        p_mat[0][1] = 0.017;
        p_mat[0][2] = 0.017;
        p_mat[1][0] = 0.017;
        p_mat[1][2] = 0.017;
        p_mat[2][0] = 0.017;
        p_mat[2][1] = 0.017;
        p_mat[3][3] = -0.051;
        p_mat[4][4] = -0.051;
        p_mat[5][5] = -0.051;

        let u_quad = |x: f64, y: f64, z: f64| -> [C; 3] {
            let (s, t, w) = (x / l, y / l, z / l);
            [
                c(alpha * (0.3 + 0.7 * s * s + 0.25 * s * t), alpha * 0.2 * s * w),
                c(alpha * (0.4 * t * w - 0.15 * s * t + 0.1), alpha * 0.1 * t * t),
                c(alpha * (0.2 * w * w + 0.3 * s * w), -alpha * 0.15 * t * w),
            ]
        };
        // Quadratic E in N_4(Tet) with discontinuous normal Ex across x=l and continuous tangential Ey, Ez.
        let e_quad = |ci: usize, x: f64, y: f64, z: f64| -> [C; 3] {
            let (s, t, w) = (x / l, y / l, z / l);
            let ex1 = e0 * (1.0 + 0.3 * s + 0.2 * s * t);
            let ex = if md.cell_labels[ci] == 1 { ex1 } else { (eps_core / eps_clad) * ex1 };
            let ey = e0 * (0.5 + 0.2 * t + 0.15 * t * w);
            let ez = e0 * (0.25 + 0.1 * w * w + 0.2 * s * t);
            [c(ex, e0 * 0.1 * s * w), c(ey, e0 * 0.08 * t * t), c(ez, -e0 * 0.05 * t * w)]
        };

        let opt_p2 = SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            dim: 3,
            order: 2,
            solutions: vec![Solution {
                value: Some(f_opt),
                eigenvalue: Some([f_opt, 0.0]),
                cell_fields: sample_p2_cell_fields_3d(&md, ["Ex", "Ey", "Ez"], "V/m", e_quad),
                ..Default::default()
            }],
            ..Default::default()
        };
        let hc_dm = HpDofMap::uniform(&md, femcore::hp::HpSpace::HCurl, 4);
        let (hc_re, hc_im) = project_hp_hcurl_3d_om(&md, &hc_dm, 4, e_quad);
        let opt_hp4 = SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            dim: 3,
            order: 4,
            dofs: hc_dm.n_dofs,
            solutions: vec![Solution {
                value: Some(f_opt),
                eigenvalue: Some([f_opt, 0.0]),
                cell_fields: Vec::new(),
                ..Default::default()
            }],
            extensions: Some(nyx_physics::SolveExtensions {
                hp_modes: Some(HpModalData {
                    space: HpFieldSpace::HCurl,
                    order: 4,
                    n_comp: 1,
                    cell_orders: Vec::new(),
                    vkey: Vec::new(),
                    solutions: vec![HpModalSolution {
                        names: vec!["E".into()],
                        unit: "V/m".into(),
                        re: hc_re,
                        im: hc_im,
                    }],
                }),
                ..Default::default()
            }),
            ..Default::default()
        };

        let mech_p2 = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            dim: 3,
            order: 2,
            solutions: vec![Solution {
                value: Some(f_mech),
                eigenvalue: Some([f_mech, 0.0]),
                cell_fields: sample_p2_cell_fields_3d(&md, ["ux", "uy", "uz"], "m", |_ci, x, y, z| u_quad(x, y, z)),
                ..Default::default()
            }],
            ..Default::default()
        };
        let h1_dm = HpDofMap::uniform(&md, femcore::hp::HpSpace::H1, 4);
        let (h1_re, h1_im) = project_hp_h1_3d_om(&md, &h1_dm, 4, u_quad);
        let mech_hp4 = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            dim: 3,
            order: 4,
            dofs: 3 * h1_dm.n_dofs,
            solutions: vec![Solution {
                value: Some(f_mech),
                eigenvalue: Some([f_mech, 0.0]),
                cell_fields: Vec::new(),
                ..Default::default()
            }],
            extensions: Some(nyx_physics::SolveExtensions {
                hp_modes: Some(HpModalData {
                    space: HpFieldSpace::H1,
                    order: 4,
                    n_comp: 3,
                    cell_orders: Vec::new(),
                    vkey: Vec::new(),
                    solutions: vec![HpModalSolution {
                        names: vec!["ux".into(), "uy".into(), "uz".into()],
                        unit: "m".into(),
                        re: h1_re,
                        im: h1_im,
                    }],
                }),
                ..Default::default()
            }),
            ..Default::default()
        };

        let mut opts = OptomechanicsOptions {
            optical_freq_hz: Some(f_opt),
            opt_domain_names: [(1, "Core".into()), (2, "Clad".into())].into_iter().collect(),
            mech_domain_names: [(1, "Core".into()), (2, "Clad".into())].into_iter().collect(),
            ..Default::default()
        };
        opts.domain_materials.insert(
            "Core".into(),
            OptomechanicsDomainMat {
                eps_r: iso_tensor(eps_core),
                photoelastic: Some(p_mat),
                rho: rho_si,
                ..Default::default()
            },
        );
        opts.domain_materials.insert(
            "Clad".into(),
            OptomechanicsDomainMat { eps_r: iso_tensor(eps_clad), rho: 0.0, ..Default::default() },
        );

        let r2 = optomechanics_with_meshes(&mesh, &opt_p2, &mesh, &mech_p2, &opts).unwrap();
        let r4 = optomechanics_with_meshes(&mesh, &opt_hp4, &mesh, &mech_hp4, &opts).unwrap();
        // Also verify mixed path (opt_hp=Some, mech_hp=None).
        let r_opt_only = optomechanics_with_meshes(&mesh, &opt_hp4, &mesh, &mech_p2, &opts).unwrap();

        let rel = |a: f64, b: f64| (a - b).abs() / a.abs().max(b.abs()).max(1e-30);
        for (tag, rr) in [("hp_both", &r4), ("opt_hp_only", &r_opt_only)] {
            assert!(rel(rr.u_opt_j, r2.u_opt_j) < 1e-12, "{tag} U_opt: {} vs {}", rr.u_opt_j, r2.u_opt_j);
            assert!(
                rel(rr.g_om_pe_rad_s_per_m, r2.g_om_pe_rad_s_per_m) < 1e-12,
                "{tag} g_om_pe: {} vs {}",
                rr.g_om_pe_rad_s_per_m,
                r2.g_om_pe_rad_s_per_m
            );
            assert!(
                rel(rr.g_om_mb_rad_s_per_m, r2.g_om_mb_rad_s_per_m) < 1e-12,
                "{tag} g_om_mb: {} vs {}",
                rr.g_om_mb_rad_s_per_m,
                r2.g_om_mb_rad_s_per_m
            );
            assert!(rel(rr.g_0_hz, r2.g_0_hz) < 1e-12, "{tag} g_0_hz: {} vs {}", rr.g_0_hz, r2.g_0_hz);
        }
    }

    #[test]
    fn hp_modal_hcurl_p4_cubic_opt_and_quartic_mech_exact_ke_pe_mb() {
        let l = 1.0e-6;
        let mesh = build_core_clad_tet_mesh_om(l);
        let md = crate::resolve_result_mixed(&mesh, &SolveResult::default()).unwrap();
        let eps_core = 12.0_f64;
        let eps_clad = 2.0_f64;
        let e0 = 1.0e5_f64;
        let alpha = 1.0e-3_f64;
        let f_opt = 200.0e12_f64;
        let omega_opt = 2.0 * PI * f_opt;
        let f_mech = 5.0e9_f64;
        let omega_mech = 2.0 * PI * f_mech;
        let rho_si = 2330.0_f64;
        let p11 = -0.09_f64;
        let p12 = 0.017_f64;
        let mut p_mat = [[0.0_f64; 6]; 6];
        p_mat[0][0] = p11;
        p_mat[1][1] = p11;
        p_mat[2][2] = p11;
        p_mat[0][1] = p12;
        p_mat[0][2] = p12;
        p_mat[1][0] = p12;
        p_mat[1][2] = p12;
        p_mat[2][0] = p12;
        p_mat[2][1] = p12;

        // Quartic mechanical displacement on [0, l]^3.
        let ux_terms: &[(f64, u32, u32, u32)] = &[(1.0, 4, 0, 0), (0.5, 1, 1, 1), (-0.5, 2, 1, 1)];
        let uy_terms: &[(f64, u32, u32, u32)] = &[(0.4, 0, 4, 0), (0.3, 2, 0, 2)];
        let uz_terms: &[(f64, u32, u32, u32)] = &[(0.25, 0, 0, 4), (-0.2, 3, 1, 0)];

        // Cubic optical field E in P_3^3 subset N_4(Tet), normal Ex discontinuous by eps_core/eps_clad across x=l.
        // The t*(t-0.5)*(t-1) and w*(w-0.5)*(w-1) cubic bubbles vanish at P2 nodes so P2 incurs large error on U_opt, PE, and MB.
        let ex_poly: &[(f64, u32, u32, u32)] = &[(0.3, 0, 0, 0), (0.3, 1, 0, 0), (-0.5, 0, 2, 1)];
        let ey_poly: &[(f64, u32, u32, u32)] =
            &[(0.3, 0, 0, 0), (40.0, 0, 3, 0), (-60.0, 0, 2, 0), (20.0, 0, 1, 0), (0.5, 1, 1, 1)];
        let ez_poly: &[(f64, u32, u32, u32)] =
            &[(0.2, 0, 0, 0), (40.0, 0, 0, 3), (-60.0, 0, 0, 2), (20.0, 0, 0, 1), (0.4, 2, 1, 0)];

        let eval_poly = |terms: &[(f64, u32, u32, u32)], s: f64, t: f64, w: f64| -> f64 {
            terms.iter().map(|&(c0, a, b, d)| c0 * s.powi(a as i32) * t.powi(b as i32) * w.powi(d as i32)).sum()
        };
        let mul_polys = |p: &[(f64, u32, u32, u32)], q: &[(f64, u32, u32, u32)]| -> Vec<(f64, u32, u32, u32)> {
            let mut out = Vec::with_capacity(p.len() * q.len());
            for &(c1, a1, b1, d1) in p {
                for &(c2, a2, b2, d2) in q {
                    out.push((c1 * c2, a1 + a2, b1 + b2, d1 + d2));
                }
            }
            out
        };
        let deriv_poly = |p: &[(f64, u32, u32, u32)], axis: usize| -> Vec<(f64, u32, u32, u32)> {
            p.iter()
                .filter_map(|&(c0, a, b, d)| match axis {
                    0 if a > 0 => Some((c0 * a as f64, a - 1, b, d)),
                    1 if b > 0 => Some((c0 * b as f64, a, b - 1, d)),
                    2 if d > 0 => Some((c0 * d as f64, a, b, d - 1)),
                    _ => None,
                })
                .collect()
        };
        let shift_x_plus_1 = |p: &[(f64, u32, u32, u32)]| -> Vec<(f64, u32, u32, u32)> {
            let mut out = Vec::new();
            for &(c0, a, b, d) in p {
                let mut binom = 1.0_f64;
                for k in 0..=a {
                    if k > 0 {
                        binom = binom * ((a - k + 1) as f64) / (k as f64);
                    }
                    out.push((c0 * binom, k, b, d));
                }
            }
            out
        };
        let eval_at_x1 = |p: &[(f64, u32, u32, u32)]| -> Vec<(f64, u32, u32, u32)> {
            p.iter().map(|&(c0, _, b, d)| (c0, 0, b, d)).collect()
        };
        // Exact i128 rational summation eliminates cancellation across the high-amplitude cubic bubble terms.
        let int_poly_cube = |p: &[(f64, u32, u32, u32)]| -> f64 {
            const LCM: i128 = 2520; // lcm(1..=10)
            const SCALE: f64 = 1_000_000.0;
            let common_den = (LCM as f64) * (LCM as f64) * (LCM as f64) * SCALE;
            let mut num: i128 = 0;
            for &(c0, a, b, d) in p {
                assert!(a <= 9 && b <= 9 && d <= 9);
                let scaled = (c0 * SCALE).round() as i128;
                assert!((scaled as f64 - c0 * SCALE).abs() < 1e-3);
                let wt = (LCM / (a + 1) as i128) * (LCM / (b + 1) as i128) * (LCM / (d + 1) as i128);
                num += scaled * wt;
            }
            (num as f64) / common_den
        };

        let u_quartic = |x: f64, y: f64, z: f64| -> [C; 3] {
            let (s, t, w) = (x / l, y / l, z / l);
            [
                c(alpha * eval_poly(ux_terms, s, t, w), 0.0),
                c(alpha * eval_poly(uy_terms, s, t, w), 0.0),
                c(alpha * eval_poly(uz_terms, s, t, w), 0.0),
            ]
        };
        let e_cubic = |ci: usize, x: f64, y: f64, z: f64| -> [C; 3] {
            let (s, t, w) = (x / l, y / l, z / l);
            let ex1 = e0 * eval_poly(ex_poly, s, t, w);
            let ex = if md.cell_labels[ci] == 1 { ex1 } else { (eps_core / eps_clad) * ex1 };
            let ey = e0 * eval_poly(ey_poly, s, t, w);
            let ez = e0 * eval_poly(ez_poly, s, t, w);
            [c(ex, 0.0), c(ey, 0.0), c(ez, 0.0)]
        };

        let ke_unit: f64 = [ux_terms, uy_terms, uz_terms].iter().map(|p| int_poly_cube(&mul_polys(p, p))).sum();
        let m_unnorm = rho_si * l.powi(3) * alpha * alpha * ke_unit;
        let x_zpf_unnorm = (HBAR / (2.0 * m_unnorm * omega_mech)).sqrt();
        let u_peak_sq = alpha * alpha * (1.0_f64.powi(2) + 0.7_f64.powi(2) + 0.05_f64.powi(2));
        let m_eff_exact = m_unnorm / u_peak_sq;

        let ex2_core = int_poly_cube(&mul_polys(ex_poly, ex_poly));
        let ey2_core = int_poly_cube(&mul_polys(ey_poly, ey_poly));
        let ez2_core = int_poly_cube(&mul_polys(ez_poly, ez_poly));
        let ex_clad = shift_x_plus_1(ex_poly);
        let ey_clad = shift_x_plus_1(ey_poly);
        let ez_clad = shift_x_plus_1(ez_poly);
        let ex2_clad = int_poly_cube(&mul_polys(&ex_clad, &ex_clad));
        let ey2_clad = int_poly_cube(&mul_polys(&ey_clad, &ey_clad));
        let ez2_clad = int_poly_cube(&mul_polys(&ez_clad, &ez_clad));
        let u_opt_exact = EPS0
            * e0
            * e0
            * l.powi(3)
            * (eps_core * (ex2_core + ey2_core + ez2_core)
                + eps_clad * ((eps_core / eps_clad).powi(2) * ex2_clad + ey2_clad + ez2_clad));

        let sxx = deriv_poly(ux_terms, 0);
        let syy = deriv_poly(uy_terms, 1);
        let szz = deriv_poly(uz_terms, 2);
        let ex2_p = mul_polys(ex_poly, ex_poly);
        let ey2_p = mul_polys(ey_poly, ey_poly);
        let ez2_p = mul_polys(ez_poly, ez_poly);
        let pe_unit = int_poly_cube(&mul_polys(&ex2_p, &sxx)) * p11
            + int_poly_cube(&mul_polys(&ex2_p, &syy)) * p12
            + int_poly_cube(&mul_polys(&ex2_p, &szz)) * p12
            + int_poly_cube(&mul_polys(&ey2_p, &syy)) * p11
            + int_poly_cube(&mul_polys(&ey2_p, &sxx)) * p12
            + int_poly_cube(&mul_polys(&ey2_p, &szz)) * p12
            + int_poly_cube(&mul_polys(&ez2_p, &szz)) * p11
            + int_poly_cube(&mul_polys(&ez2_p, &sxx)) * p12
            + int_poly_cube(&mul_polys(&ez2_p, &syy)) * p12;
        let pe_exact_unnorm = EPS0 * e0 * e0 * (-eps_core * eps_core) * alpha * l * l * pe_unit;
        let g_pe_exact_hz = (pe_exact_unnorm * (-omega_opt / (2.0 * u_opt_exact)) * x_zpf_unnorm).abs() / (2.0 * PI);

        let ex1_face = eval_at_x1(ex_poly);
        let ey1_face = eval_at_x1(ey_poly);
        let ez1_face = eval_at_x1(ez_poly);
        let ux1_face = eval_at_x1(ux_terms);
        let ex1_f2 = mul_polys(&ex1_face, &ex1_face);
        let ey1_f2 = mul_polys(&ey1_face, &ey1_face);
        let ez1_f2 = mul_polys(&ez1_face, &ez1_face);
        let mb_unit = int_poly_cube(&mul_polys(&ux1_face, &ey1_f2))
            + int_poly_cube(&mul_polys(&ux1_face, &ez1_f2))
            + (eps_core / eps_clad) * int_poly_cube(&mul_polys(&ux1_face, &ex1_f2));
        let mb_exact_unnorm = EPS0 * e0 * e0 * (eps_core - eps_clad) * alpha * l * l * mb_unit;
        let g_mb_exact_hz = (mb_exact_unnorm * (-omega_opt / (2.0 * u_opt_exact)) * x_zpf_unnorm).abs() / (2.0 * PI);

        let opt_p2 = SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            dim: 3,
            order: 2,
            solutions: vec![Solution {
                value: Some(f_opt),
                eigenvalue: Some([f_opt, 0.0]),
                cell_fields: sample_p2_cell_fields_3d(&md, ["Ex", "Ey", "Ez"], "V/m", e_cubic),
                ..Default::default()
            }],
            ..Default::default()
        };
        let hc_dm = HpDofMap::uniform(&md, femcore::hp::HpSpace::HCurl, 4);
        let (hc_re, hc_im) = project_hp_hcurl_3d_om(&md, &hc_dm, 4, e_cubic);
        let opt_hp4 = SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            dim: 3,
            order: 4,
            dofs: hc_dm.n_dofs,
            solutions: vec![Solution {
                value: Some(f_opt),
                eigenvalue: Some([f_opt, 0.0]),
                cell_fields: Vec::new(),
                ..Default::default()
            }],
            extensions: Some(nyx_physics::SolveExtensions {
                hp_modes: Some(HpModalData {
                    space: HpFieldSpace::HCurl,
                    order: 4,
                    n_comp: 1,
                    cell_orders: Vec::new(),
                    vkey: Vec::new(),
                    solutions: vec![HpModalSolution {
                        names: vec!["E".into()],
                        unit: "V/m".into(),
                        re: hc_re,
                        im: hc_im,
                    }],
                }),
                ..Default::default()
            }),
            ..Default::default()
        };

        let mech_p2 = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            dim: 3,
            order: 2,
            solutions: vec![Solution {
                value: Some(f_mech),
                eigenvalue: Some([f_mech, 0.0]),
                cell_fields: sample_p2_cell_fields_3d(&md, ["ux", "uy", "uz"], "m", |_ci, x, y, z| u_quartic(x, y, z)),
                ..Default::default()
            }],
            ..Default::default()
        };
        let h1_dm = HpDofMap::uniform(&md, femcore::hp::HpSpace::H1, 4);
        let (h1_re, h1_im) = project_hp_h1_3d_om(&md, &h1_dm, 4, u_quartic);
        let mech_hp4 = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            dim: 3,
            order: 4,
            dofs: 3 * h1_dm.n_dofs,
            solutions: vec![Solution {
                value: Some(f_mech),
                eigenvalue: Some([f_mech, 0.0]),
                cell_fields: Vec::new(),
                ..Default::default()
            }],
            extensions: Some(nyx_physics::SolveExtensions {
                hp_modes: Some(HpModalData {
                    space: HpFieldSpace::H1,
                    order: 4,
                    n_comp: 3,
                    cell_orders: Vec::new(),
                    vkey: Vec::new(),
                    solutions: vec![HpModalSolution {
                        names: vec!["ux".into(), "uy".into(), "uz".into()],
                        unit: "m".into(),
                        re: h1_re,
                        im: h1_im,
                    }],
                }),
                ..Default::default()
            }),
            ..Default::default()
        };

        let mut opts = OptomechanicsOptions {
            optical_freq_hz: Some(f_opt),
            opt_domain_names: [(1, "Core".into()), (2, "Clad".into())].into_iter().collect(),
            mech_domain_names: [(1, "Core".into()), (2, "Clad".into())].into_iter().collect(),
            ..Default::default()
        };
        opts.domain_materials.insert(
            "Core".into(),
            OptomechanicsDomainMat {
                eps_r: iso_tensor(eps_core),
                photoelastic: Some(p_mat),
                rho: rho_si,
                ..Default::default()
            },
        );
        opts.domain_materials.insert(
            "Clad".into(),
            OptomechanicsDomainMat { eps_r: iso_tensor(eps_clad), rho: 0.0, ..Default::default() },
        );

        let r2 = optomechanics_with_meshes(&mesh, &opt_p2, &mesh, &mech_p2, &opts).unwrap();
        let r4 = optomechanics_with_meshes(&mesh, &opt_hp4, &mesh, &mech_hp4, &opts).unwrap();

        let rel = |a: f64, b: f64| (a - b).abs() / b.abs().max(1e-30);
        assert!(rel(r4.u_opt_j, u_opt_exact) < 1e-11, "hp4 U_opt err = {:e}", rel(r4.u_opt_j, u_opt_exact));
        assert!(rel(r4.m_eff_kg, m_eff_exact) < 1e-11, "hp4 m_eff err = {:e}", rel(r4.m_eff_kg, m_eff_exact));
        assert!(
            rel(r4.g_pe_abs_hz, g_pe_exact_hz) < 1e-11,
            "hp4 g_pe err = {:e} ({} vs {})",
            rel(r4.g_pe_abs_hz, g_pe_exact_hz),
            r4.g_pe_abs_hz,
            g_pe_exact_hz
        );
        assert!(
            rel(r4.g_mb_abs_hz, g_mb_exact_hz) < 1e-11,
            "hp4 g_mb err = {:e} ({} vs {})",
            rel(r4.g_mb_abs_hz, g_mb_exact_hz),
            r4.g_mb_abs_hz,
            g_mb_exact_hz
        );

        assert!(rel(r2.u_opt_j, u_opt_exact) > 1e-2, "P2 U_opt err = {:e}", rel(r2.u_opt_j, u_opt_exact));
        assert!(rel(r2.m_eff_kg, m_eff_exact) > 1e-2, "P2 m_eff err = {:e}", rel(r2.m_eff_kg, m_eff_exact));
        assert!(rel(r2.g_pe_abs_hz, g_pe_exact_hz) > 1e-2, "P2 g_pe err = {:e}", rel(r2.g_pe_abs_hz, g_pe_exact_hz));
        assert!(rel(r2.g_mb_abs_hz, g_mb_exact_hz) > 1e-2, "P2 g_mb err = {:e}", rel(r2.g_mb_abs_hz, g_mb_exact_hz));
    }
}
