// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Unified dressed-state decoherence engine (`T_1`, `T_phi`, `T_2`) over quantized circuit eigenstates:
//! - Capacitive / dielectric & 3D FEM TLS surface relaxation (`FGR` over kinetic quadratic form)
//! - Inductive & Mattis–Bardeen thermal quasiparticle surface loss
//! - Dual-parity `4*pi` quasiparticle tunneling (`sin(phi_j / 2)`) across Josephson junctions
//! - Multi-port Purcell decay (explicit cavity modes and/or 3D FEM `CircuitRom` `Re[Y_ext(omega)]`)
//! - Flux and charge bias-line Johnson–Nyquist relaxation
//! - `1/f` flux, charge, and critical-current dephasing using exact Hellmann–Feynman (1st) + SOS (2nd) derivatives
//! - Thermal resonator photon shot-noise dephasing

use crate::beam::bessel_k_scaled;
use crate::circuit::assemble::{solve_ir_spectrum, SpectrumSolution};
use crate::circuit::basis::{build_mode_bases, ModeBasis};
use crate::circuit::effective::{
    compute_matrix_elements, compute_spectral_derivatives, evaluate_operator_ir_matrix, InspectOperatorKind,
    InspectOperatorTarget,
};
use crate::circuit::graph::build_circuit_graph;
use crate::circuit::hd::{solve_hierarchical, SolvedHdNode};
use crate::circuit::ir::{compile_hamiltonian_ir, CircuitDerivParam, CosineProductTerm, HamiltonianIr};
use crate::circuit::report::CircuitHandleState;
use crate::circuit::transform::TransformedJunction;
use crate::epr::{assemble_rom_damping, jj_inv_l_tot, C0, EPS0, E_CHARGE, MU0, PHI0, PLANCK_H};
use femcore::linalg::dense::Dense;
use femcore::linalg::scalar::{Scalar, C64};
use femcore::linalg::vecops::dotc;
use nyx_physics::{CircuitRom, Error, SubsystemTree};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

const K_BOLTZMANN: f64 = 1.380_649e-23;
const HBAR: f64 = PLANCK_H / (2.0 * PI);

/// Dielectric TLS interface contribution (typically extracted from 3D FEM `TlsReport`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TlsInterfaceInput {
    pub name: String,
    pub participation: f64,
    pub tan_delta: f64,
}

/// Explicit Purcell-coupled readout/filter mode parameters.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PurcellPortInput {
    pub name: String,
    pub f_cav_hz: f64,
    pub g_hz: f64,
    pub kappa_hz: f64,
}

fn default_state_j() -> usize {
    1
}
fn default_temp_k() -> f64 {
    0.015
}
fn default_delta_bcs_ev() -> f64 {
    180.0e-6
}
fn default_line_z0_ohm() -> f64 {
    50.0
}
fn default_omega_ir() -> f64 {
    2.0 * PI
}
fn default_omega_uv() -> f64 {
    2.0 * PI * 3.0e9
}
fn default_t_exp_s() -> f64 {
    10.0e-6
}

/// Input specification for dressed-state coherence (`T_1`, `T_phi`, `T_2`) calculation.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CoherenceRequest {
    #[serde(default)]
    pub state_i: usize,
    #[serde(default = "default_state_j")]
    pub state_j: usize,
    #[serde(default = "default_temp_k")]
    pub temperature_k: f64,
    #[serde(default)]
    pub q_cap: Option<f64>,
    #[serde(default)]
    pub tan_delta_cap: Option<f64>,
    #[serde(default)]
    pub tls_interfaces: Vec<TlsInterfaceInput>,
    #[serde(default)]
    pub q_ind: Option<f64>,
    #[serde(default = "default_delta_bcs_ev")]
    pub delta_bcs_ev: f64,
    #[serde(default)]
    pub x_qp: f64,
    #[serde(default)]
    pub purcell_ports: Vec<PurcellPortInput>,
    #[serde(default)]
    pub flux_line_m_h: Option<f64>,
    #[serde(default)]
    pub charge_line_c_f: Option<f64>,
    #[serde(default = "default_line_z0_ohm")]
    pub line_z0_ohm: f64,
    #[serde(default)]
    pub a_flux_phi0: f64,
    #[serde(default)]
    pub a_charge_2e: f64,
    #[serde(default)]
    pub a_ic_rel: f64,
    #[serde(default = "default_omega_ir")]
    pub omega_ir_rad_s: f64,
    #[serde(default = "default_omega_uv")]
    pub omega_uv_rad_s: f64,
    #[serde(default = "default_t_exp_s")]
    pub t_exp_s: f64,
    #[serde(default)]
    pub shot_noise_chi_hz: Option<f64>,
    #[serde(default)]
    pub shot_noise_kappa_hz: Option<f64>,
    #[serde(default)]
    pub shot_noise_f_cav_hz: Option<f64>,
}

impl Default for CoherenceRequest {
    fn default() -> Self {
        Self {
            state_i: 0,
            state_j: default_state_j(),
            temperature_k: default_temp_k(),
            q_cap: None,
            tan_delta_cap: None,
            tls_interfaces: Vec::new(),
            q_ind: None,
            delta_bcs_ev: default_delta_bcs_ev(),
            x_qp: 0.0,
            purcell_ports: Vec::new(),
            flux_line_m_h: None,
            charge_line_c_f: None,
            line_z0_ohm: default_line_z0_ohm(),
            a_flux_phi0: 0.0,
            a_charge_2e: 0.0,
            a_ic_rel: 0.0,
            omega_ir_rad_s: default_omega_ir(),
            omega_uv_rad_s: default_omega_uv(),
            t_exp_s: default_t_exp_s(),
            shot_noise_chi_hz: None,
            shot_noise_kappa_hz: None,
            shot_noise_f_cav_hz: None,
        }
    }
}

/// Per-channel relaxation or pure-dephasing breakdown.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NoiseChannelRate {
    pub channel: String,
    pub kind: String,
    pub rate_s_inv: f64,
    pub time_s: Option<f64>,
    pub detail: String,
}

/// Total dressed-state coherence times and itemized channel breakdown.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CoherenceReport {
    pub state_i: usize,
    pub state_j: usize,
    pub freq_ij_hz: f64,
    pub temperature_k: f64,
    pub gamma_1_s_inv: f64,
    pub t1_s: Option<f64>,
    pub gamma_phi_s_inv: f64,
    pub t_phi_s: Option<f64>,
    pub gamma_2_s_inv: f64,
    pub t2_s: Option<f64>,
    pub channels: Vec<NoiseChannelRate>,
}

fn rate_to_time(rate: f64) -> Option<f64> {
    if rate.is_finite() && rate > 1.0e-30 {
        Some(1.0 / rate)
    } else {
        None
    }
}

fn coth_thermal(freq_hz: f64, temp_k: f64) -> f64 {
    if freq_hz <= 0.0 || temp_k <= 0.0 {
        return 1.0;
    }
    let x = (PLANCK_H * freq_hz) / (2.0 * K_BOLTZMANN * temp_k);
    if x > 300.0 {
        1.0
    } else if x <= 1.0e-12 {
        1.0 / 1.0e-12
    } else {
        1.0 / x.tanh()
    }
}

fn mattis_bardeen_inv_q(freq_hz: f64, temp_k: f64, delta_bcs_ev: f64) -> f64 {
    if delta_bcs_ev <= 0.0 || temp_k <= 0.0 || freq_hz <= 0.0 {
        return 0.0;
    }
    let delta_j = delta_bcs_ev * E_CHARGE;
    let exponent = delta_j / (K_BOLTZMANN * temp_k);
    if exponent > 200.0 {
        return 0.0;
    }
    let xi = (PLANCK_H * freq_hz) / (2.0 * K_BOLTZMANN * temp_k);
    if xi <= 0.0 || !xi.is_finite() {
        return 0.0;
    }
    let sinh_k0 = if xi > 500.0 {
        0.5 * (PI / (2.0 * xi)).sqrt()
    } else {
        0.5 * (1.0 - (-2.0 * xi).exp()) * bessel_k_scaled(0, xi)
    };
    (4.0 / PI) * (-exponent).exp() * sinh_k0
}

fn zero_ir_from_bases(bases: &[ModeBasis]) -> HamiltonianIr {
    let dims: Vec<usize> = bases.iter().map(ModeBasis::dim).collect();
    let (d_tot, strides) = crate::circuit::ir::compute_strides(&dims);
    HamiltonianIr {
        dims: dims.clone(),
        strides,
        d_tot,
        const_offset_hz: 0.0,
        one_body: dims.iter().map(|&d| Dense::zeros(d, d)).collect(),
        two_body: Vec::new(),
        cosine_terms: Vec::new(),
    }
}

fn periodic_half_shift_matrix(dim: usize, shift: isize) -> Dense<C64> {
    let mut u = Dense::<C64>::zeros(dim, dim);
    for c in 0..dim {
        let r = c as isize + shift;
        if r >= 0 && (r as usize) < dim {
            u[(r as usize, c)] = C64::ONE;
        }
    }
    u
}

fn hd_tree_from_solved_node(node: &SolvedHdNode) -> SubsystemTree {
    if node.is_leaf {
        SubsystemTree::Leaf { modes: node.owned_modes.clone(), trunc_dim: Some(node.solution.evecs.len()) }
    } else {
        SubsystemTree::Node {
            children: node.children.iter().map(hd_tree_from_solved_node).collect(),
            trunc_dim: node.solution.evecs.len(),
        }
    }
}

fn eval_dense_kron_row_into(
    mats: &[(usize, Dense<C64>)],
    r_idx: &[usize],
    strides: &[usize],
    base_col: usize,
    weight: C64,
    x: &[C64],
) -> C64 {
    if mats.is_empty() {
        return weight * x[base_col];
    }
    let m0 = &mats[0].1;
    let r0 = r_idx[0];
    let s0 = strides[0];
    let mut acc = C64::ZERO;
    for c0 in 0..m0.cols() {
        let v = m0[(r0, c0)];
        if v.norm_sqr() > 1.0e-32 {
            acc += eval_dense_kron_row_into(&mats[1..], &r_idx[1..], &strides[1..], base_col + c0 * s0, weight * v, x);
        }
    }
    acc
}

fn project_product_between_nodes(
    even_node: &SolvedHdNode,
    odd_node: &SolvedHdNode,
    factors: &[(usize, Dense<C64>)],
) -> Result<Dense<C64>, Error> {
    let m_even = even_node.solution.evecs.len();
    let m_odd = odd_node.solution.evecs.len();
    let d_cur = odd_node.ir.d_tot;
    type NodeKronSpec = (Vec<usize>, Vec<usize>, Vec<(usize, Dense<C64>)>);

    let (target_dims, target_strides, factor_mats): NodeKronSpec = if even_node.is_leaf {
        let mut mapped = Vec::with_capacity(factors.len());
        for &(gm, ref u) in factors {
            let local = even_node
                .owned_modes
                .iter()
                .position(|&m| m == gm)
                .ok_or_else(|| Error::invalid(format!("parity projection: mode {gm} not in leaf")))?;
            mapped.push((local, u.clone()));
        }
        (even_node.dims.clone(), even_node.strides.clone(), mapped)
    } else {
        let mut by_child: BTreeMap<usize, Vec<(usize, Dense<C64>)>> = BTreeMap::new();
        for &(gm, ref u) in factors {
            let ci = even_node
                .children
                .iter()
                .position(|ch| ch.owned_modes.contains(&gm))
                .ok_or_else(|| Error::invalid(format!("parity projection: mode {gm} not in children")))?;
            by_child.entry(ci).or_default().push((gm, u.clone()));
        }
        let mut mapped = Vec::with_capacity(even_node.children.len());
        for ci in 0..even_node.children.len() {
            let sub = by_child.remove(&ci).unwrap_or_default();
            mapped.push((ci, project_product_between_nodes(&even_node.children[ci], &odd_node.children[ci], &sub)?));
        }
        (even_node.dims.clone(), even_node.strides.clone(), mapped)
    };

    let mut out = Dense::zeros(m_even, m_odd);
    let mut act_vecs = Vec::with_capacity(m_odd);
    for v in &odd_node.solution.evecs {
        let mut w = vec![C64::ZERO; d_cur];
        for (r, wr) in w.iter_mut().enumerate().take(d_cur) {
            let k_len = factor_mats.len();
            let mut base = r;
            let mut r_idx = [0usize; 8];
            let mut s_arr = [0usize; 8];
            for (pos, &(m, _)) in factor_mats.iter().enumerate() {
                let sm = target_strides[m];
                let rm = (r / sm) % target_dims[m];
                r_idx[pos] = rm;
                s_arr[pos] = sm;
                base -= rm * sm;
            }
            *wr = eval_dense_kron_row_into(&factor_mats, &r_idx[..k_len], &s_arr[..k_len], base, C64::ONE, v);
        }
        act_vecs.push(w);
    }
    for i in 0..m_even {
        for j in 0..m_odd {
            out[(i, j)] = dotc(&even_node.solution.evecs[i], &act_vecs[j]);
        }
    }
    Ok(out)
}

fn eval_product_between_flat(
    dims: &[usize],
    strides: &[usize],
    even_vecs: &[Vec<C64>],
    odd_vecs: &[Vec<C64>],
    factors: &[(usize, Dense<C64>)],
) -> Dense<C64> {
    let d_tot: usize = dims.iter().copied().product();
    let m_even = even_vecs.len();
    let m_odd = odd_vecs.len();
    let mut out = Dense::zeros(m_even, m_odd);
    let mut act_vecs = Vec::with_capacity(m_odd);
    for v in odd_vecs {
        let mut w = vec![C64::ZERO; d_tot];
        for (r, wr) in w.iter_mut().enumerate().take(d_tot) {
            let k_len = factors.len();
            let mut base = r;
            let mut r_idx = [0usize; 8];
            let mut s_arr = [0usize; 8];
            for (pos, &(m, _)) in factors.iter().enumerate() {
                let sm = strides[m];
                let rm = (r / sm) % dims[m];
                r_idx[pos] = rm;
                s_arr[pos] = sm;
                base -= rm * sm;
            }
            *wr = eval_dense_kron_row_into(factors, &r_idx[..k_len], &s_arr[..k_len], base, C64::ONE, v);
        }
        act_vecs.push(w);
    }
    for i in 0..m_even {
        for j in 0..m_odd {
            out[(i, j)] = dotc(&even_vecs[i], &act_vecs[j]);
        }
    }
    out
}

fn sin_half_phi_sq(
    state: &CircuitHandleState,
    jj: &TransformedJunction,
    state_i: usize,
    state_j: usize,
) -> Result<f64, Error> {
    let n_e = state.tc.n_extended;
    let n_keep = state_i.max(state_j) + 1;
    let odd_per: Vec<usize> =
        jj.coeff_per.iter().enumerate().filter_map(|(p, &cp)| (cp.rem_euclid(2) != 0).then_some(p)).collect();

    if odd_per.is_empty() {
        // Same-parity 4*pi operator inside original 2*pi charge lattice:
        // sin(phi_j / 2) = 0.5 * (exp(i (phi_e/2 - pi/2)) prod U_{1/2} + h.c.)
        let mut op_ir = zero_ir_from_bases(&state.bases);
        let phase_rad = 0.5 * jj.phi_e_rad - 0.5 * PI;
        let mut factors = Vec::new();
        for (alpha, (&ce, &cep)) in jj.coeff_ext.iter().zip(&jj.coeff_ext_p).enumerate() {
            let half_p = 0.5 * ce;
            let half_n = 0.5 * cep;
            if half_p.abs() > 1.0e-14 || half_n.abs() > 1.0e-14 {
                factors.push((alpha, state.bases[alpha].exp_i_linear_op(half_p, half_n)?));
            }
        }
        for (p, &cp) in jj.coeff_per.iter().enumerate() {
            if cp != 0 {
                factors.push((n_e + p, state.bases[n_e + p].exp_i_phase_op(0.5 * (cp as f64))?));
            }
        }
        if factors.is_empty() {
            let s = (0.5 * jj.phi_e_rad).sin();
            return Ok(s * s);
        }
        if factors.len() == 1 {
            let (m_idx, u_mat) = factors.into_iter().next().unwrap();
            let pre = C64::new(phase_rad.cos(), phase_rad.sin()).scale(0.5);
            for r in 0..u_mat.rows() {
                for c in 0..u_mat.cols() {
                    let t1 = pre * u_mat[(r, c)];
                    let t2 = (pre * u_mat[(c, r)]).conj();
                    op_ir.one_body[m_idx][(r, c)] = t1 + t2;
                }
            }
        } else {
            op_ir.cosine_terms.push(CosineProductTerm {
                junction_name: jj.name.clone(),
                harmonic_m: 1,
                coeff_hz: 0.5,
                phase_rad,
                factors,
            });
        }
        let mat = evaluate_operator_ir_matrix(&op_ir, &state.solution, state.hd_root.as_ref(), n_keep)?;
        return Ok(C64::new(mat[(state_i, state_j)].re, mat[(state_i, state_j)].im).norm_sqr());
    }

    // Odd-parity Cooper-pair shift: solve opposite parity sector (n_g_per[p] - 0.5 on odd modes)
    let mut tc_odd = state.tc.clone();
    for &p in &odd_per {
        tc_odd.n_g_per[p] -= 0.5;
    }
    let bases_odd = build_mode_bases(&tc_odd, &state.spec)?;
    let ir_odd = compile_hamiltonian_ir(&tc_odd, &bases_odd)?;
    let (sol_odd, hd_odd_opt): (SpectrumSolution, Option<SolvedHdNode>) = if let Some(ref hd_even) = state.hd_root {
        let tree = hd_tree_from_solved_node(hd_even);
        let root_odd = solve_hierarchical(
            &ir_odd,
            &tree,
            state.spec.basis.n_evals,
            state.spec.basis.eigensolver,
            state.spec.basis.tol,
            true,
        )?;
        (root_odd.solution.clone(), Some(root_odd))
    } else {
        (
            solve_ir_spectrum(&ir_odd, state.spec.basis.n_evals, state.spec.basis.eigensolver, state.spec.basis.tol)?,
            None,
        )
    };

    if state_j >= sol_odd.evecs.len() {
        return Err(Error::invalid("odd-parity eigensolver returned fewer states than state_j"));
    }

    // Build T_+ = exp(i phi_e/2) prod_alpha exp(i c_alpha/2 xi_alpha) prod_p S_p^{(+)}
    // and  T_- = exp(-i phi_e/2) prod_alpha exp(-i c_alpha/2 xi_alpha) prod_p S_p^{(-)}
    let mut f_plus = Vec::new();
    let mut f_minus = Vec::new();
    for (alpha, (&ce, &cep)) in jj.coeff_ext.iter().zip(&jj.coeff_ext_p).enumerate() {
        let half_p = 0.5 * ce;
        let half_n = 0.5 * cep;
        if half_p.abs() > 1.0e-14 || half_n.abs() > 1.0e-14 {
            f_plus.push((alpha, state.bases[alpha].exp_i_linear_op(half_p, half_n)?));
            f_minus.push((alpha, state.bases[alpha].exp_i_linear_op(-half_p, -half_n)?));
        }
    }
    for (p, &cp) in jj.coeff_per.iter().enumerate() {
        let m_idx = n_e + p;
        let dim = state.bases[m_idx].dim();
        if cp.rem_euclid(2) != 0 {
            let s_plus = (cp + 1) / 2;
            let s_minus = (1 - cp) / 2;
            f_plus.push((m_idx, periodic_half_shift_matrix(dim, s_plus as isize)));
            f_minus.push((m_idx, periodic_half_shift_matrix(dim, s_minus as isize)));
        } else if cp != 0 {
            let half = (cp / 2) as isize;
            f_plus.push((m_idx, periodic_half_shift_matrix(dim, half)));
            f_minus.push((m_idx, periodic_half_shift_matrix(dim, -half)));
        }
    }

    let (m_plus, m_minus) = match (state.hd_root.as_ref(), hd_odd_opt.as_ref()) {
        (Some(re), Some(ro)) => {
            (project_product_between_nodes(re, ro, &f_plus)?, project_product_between_nodes(re, ro, &f_minus)?)
        }
        _ => (
            eval_product_between_flat(
                &state.ir.dims,
                &state.ir.strides,
                &state.solution.evecs,
                &sol_odd.evecs,
                &f_plus,
            ),
            eval_product_between_flat(
                &state.ir.dims,
                &state.ir.strides,
                &state.solution.evecs,
                &sol_odd.evecs,
                &f_minus,
            ),
        ),
    };

    let ep = C64::new((0.5 * jj.phi_e_rad).cos(), (0.5 * jj.phi_e_rad).sin());
    let em = ep.conj();
    let op_ij = (ep * m_plus[(state_i, state_j)] - em * m_minus[(state_i, state_j)]) * C64::new(0.0, -0.5);
    // Note (1 / 2i) = -i / 2
    Ok(op_ij.norm_sqr())
}

fn solve_small_complex(a: &Dense<C64>, rhs: &[C64]) -> Option<Vec<C64>> {
    let n = a.rows();
    if n == 0 || rhs.len() != n {
        return None;
    }
    let mut m = vec![vec![C64::ZERO; n]; n];
    for r in 0..n {
        for c in 0..n {
            m[r][c] = a[(r, c)];
        }
    }
    let mut b = rhs.to_vec();
    for k in 0..n {
        let mut piv = k;
        let mut best = m[k][k].norm();
        for (i, row) in m.iter().enumerate().skip(k + 1) {
            let v = row[k].norm();
            if v > best {
                best = v;
                piv = i;
            }
        }
        if best <= 1.0e-30 || !best.is_finite() {
            return None;
        }
        if piv != k {
            m.swap(k, piv);
            b.swap(k, piv);
        }
        let bk = b[k];
        let inv = C64::ONE / m[k][k];
        for i in (k + 1)..n {
            let f = m[i][k] * inv;
            if f.norm_sqr() == 0.0 {
                continue;
            }
            let (top, bot) = m.split_at_mut(i);
            for (dst, &mkj) in bot[0][k..n].iter_mut().zip(&top[k][k..n]) {
                *dst -= f * mkj;
            }
            b[i] -= f * bk;
        }
    }
    let mut x = vec![C64::ZERO; n];
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in (i + 1)..n {
            s -= m[i][j] * x[j];
        }
        x[i] = s / m[i][i];
    }
    Some(x)
}

fn rom_purcell_gamma1(
    rom: &CircuitRom,
    state: &CircuitHandleState,
    freq_ij_hz: f64,
    coth_factor: f64,
    phi_ext_by_alpha: &[C64],
    n_per_by_p: &[C64],
) -> Result<f64, Error> {
    let r = rom.k_r.len();
    if r == 0 || freq_ij_hz <= 0.0 {
        return Ok(0.0);
    }
    let (_, c_tot, has_damping) = assemble_rom_damping(rom, &rom.ports, None);
    if !has_damping {
        return Ok(0.0);
    }
    let omega = 2.0 * PI * freq_ij_hz;
    let k0 = omega / C0;
    let nl_indices: Vec<usize> =
        rom.ports.iter().enumerate().filter(|(_, p)| crate::epr::is_nonlinear_port(p)).map(|(i, _)| i).collect();
    if nl_indices.is_empty() {
        return Ok(0.0);
    }

    let mut gamma_tot = 0.0_f64;
    for (jj_pos, &orig_j) in nl_indices.iter().enumerate() {
        let mut a_env = Dense::<C64>::zeros(r, r);
        for ia in 0..r {
            for ib in 0..r {
                a_env[(ia, ib)] = C64::new(rom.k_r[ia][ib] - k0 * k0 * rom.m_r[ia][ib], k0 * c_tot[ia][ib]);
            }
        }
        for (k, &orig_k) in nl_indices.iter().enumerate() {
            let pk = &rom.ports[orig_k];
            let el = pk.e_l_hz.unwrap_or(0.0).max(0.0);
            let inv_l = if k == jj_pos { jj_inv_l_tot(0.0, el) } else { jj_inv_l_tot(pk.l_j_h.unwrap_or(0.0), el) };
            let add_re = MU0 * inv_l - k0 * k0 * (pk.c_j_f / EPS0);
            if add_re.abs() > 0.0 {
                for ia in 0..r {
                    let bi = rom.b_r[ia].get(orig_k).copied().unwrap_or(0.0);
                    if bi == 0.0 {
                        continue;
                    }
                    for ib in 0..r {
                        let bj = rom.b_r[ib].get(orig_k).copied().unwrap_or(0.0);
                        a_env[(ia, ib)] += C64::new(add_re * bi * bj, 0.0);
                    }
                }
            }
        }
        let rhs: Vec<C64> = (0..r).map(|ia| C64::new(rom.b_r[ia].get(orig_j).copied().unwrap_or(0.0), 0.0)).collect();
        let Some(sol) = solve_small_complex(&a_env, &rhs) else { continue };
        let b_dot_sol: C64 = rhs.iter().zip(&sol).map(|(&a, &b)| a * b).sum();
        let z_env = C64::new(0.0, omega * MU0) * b_dot_sol;
        if z_env.norm_sqr() <= 1.0e-300 {
            continue;
        }
        let re_y = (C64::ONE / z_env).re.max(0.0);
        if re_y <= 0.0 {
            continue;
        }

        // Evaluate |<i | phi_port | j>|^2 in rad^2: directly from extended modes if c_p == 0,
        // else via the exact commutator [H, phi] / f_{ij} with Ec_pp + extended charge terms.
        let jj_opt = state
            .tc
            .junctions
            .iter()
            .find(|jj| jj.name == rom.ports[orig_j].name)
            .or_else(|| state.tc.junctions.get(jj_pos));
        let phi_sq_rad = if let Some(jj) = jj_opt {
            if jj.coeff_per.iter().all(|&cp| cp == 0) {
                let phi_ij: C64 = jj.coeff_ext.iter().zip(phi_ext_by_alpha).map(|(&c, &v)| v.scale(c)).sum();
                phi_ij.norm_sqr()
            } else {
                // Use |[H_Hz, phi]| / f_ij: sum_p 8 * c_p * sum_b E_{C,pb} <i|n_b|j> / f_{ij}
                let mut v_hz = C64::ZERO;
                for (p, &cp) in jj.coeff_per.iter().enumerate() {
                    if cp == 0 {
                        continue;
                    }
                    let cp_f = cp as f64;
                    for (b, &nb_val) in n_per_by_p.iter().enumerate().take(state.tc.n_periodic) {
                        v_hz += nb_val.scale(8.0 * cp_f * state.tc.ec_pp_hz[p][b]);
                    }
                }
                (v_hz.norm() / freq_ij_hz).powi(2)
            }
        } else {
            continue;
        };

        let phi_wb_sq = ((PHI0 / (2.0 * PI)) * (PHI0 / (2.0 * PI))) * phi_sq_rad;
        gamma_tot += (2.0 * omega / HBAR) * phi_wb_sq * re_y * coth_factor;
    }

    Ok(gamma_tot)
}

/// Computes unified dressed-state relaxation (`T_1`), pure dephasing (`T_phi`), and `T_2`
/// for `(state_i <-> state_j)` of a quantized circuit handle.
pub fn compute_coherence(
    state: &CircuitHandleState,
    req: &CoherenceRequest,
    rom: Option<&CircuitRom>,
) -> Result<CoherenceReport, Error> {
    let n_evals = state.solution.evals_hz.len().min(state.solution.evecs.len());
    if req.state_i >= n_evals || req.state_j >= n_evals {
        return Err(Error::invalid(format!(
            "state indices ({}, {}) out of range (solved n_evals = {n_evals})",
            req.state_i, req.state_j
        )));
    }
    if req.state_i == req.state_j {
        return Err(Error::invalid("coherence requires distinct state_i and state_j"));
    }
    if !req.temperature_k.is_finite() || req.temperature_k <= 0.0 {
        return Err(Error::invalid(format!("temperature_k must be > 0 K, got {}", req.temperature_k)));
    }
    if !req.line_z0_ohm.is_finite() || req.line_z0_ohm <= 0.0 {
        return Err(Error::invalid("line_z0_ohm must be > 0"));
    }

    let i = req.state_i;
    let j = req.state_j;
    let freq_ij_hz = (state.solution.evals_hz[j] - state.solution.evals_hz[i]).abs();
    let omega_ij = 2.0 * PI * freq_ij_hz;
    let coth_factor = coth_thermal(freq_ij_hz, req.temperature_k);
    let n_keep = i.max(j) + 1;
    let n_e = state.tc.n_extended;
    let n_p = state.tc.n_periodic;

    let mut ext_n_ij = Vec::with_capacity(n_e);
    let mut ext_phi_ij = Vec::with_capacity(n_e);
    for alpha in 0..n_e {
        let nm = compute_matrix_elements(
            &state.tc,
            &state.bases,
            &state.ir,
            &state.solution,
            state.hd_root.as_ref(),
            InspectOperatorKind::Charge,
            &InspectOperatorTarget::Mode(alpha),
            n_keep,
        )?;
        ext_n_ij.push(C64::new(nm.real[i][j], nm.imag[i][j]));

        let pm = compute_matrix_elements(
            &state.tc,
            &state.bases,
            &state.ir,
            &state.solution,
            state.hd_root.as_ref(),
            InspectOperatorKind::Flux,
            &InspectOperatorTarget::Mode(alpha),
            n_keep,
        )?;
        ext_phi_ij.push(C64::new(pm.real[i][j], pm.imag[i][j]));
    }

    let mut per_n_ij = Vec::with_capacity(n_p);
    for p in 0..n_p {
        let nm = compute_matrix_elements(
            &state.tc,
            &state.bases,
            &state.ir,
            &state.solution,
            state.hd_root.as_ref(),
            InspectOperatorKind::Charge,
            &InspectOperatorTarget::Mode(n_e + p),
            n_keep,
        )?;
        per_n_ij.push(C64::new(nm.real[i][j], nm.imag[i][j]));
    }

    // Capacitive quadratic form (8 e^2 / hbar) sum_alpha |<i|n_alpha|j>|^2 + 32 pi sum E_C,ab n_a^* n_b
    let mut cap_form_s_inv = 0.0_f64;
    let scale_ext_c = (8.0 * E_CHARGE * E_CHARGE) / HBAR;
    for v in &ext_n_ij {
        cap_form_s_inv += scale_ext_c * v.norm_sqr();
    }
    for a in 0..n_p {
        for b in 0..n_p {
            cap_form_s_inv += 32.0 * PI * state.tc.ec_pp_hz[a][b] * (per_n_ij[a].conj() * per_n_ij[b]).re;
        }
    }

    // Inductive quadratic form sum_alpha omega_alpha |<i|xi_alpha|j>|^2 / zpf_alpha^2
    let mut ind_form_s_inv = 0.0_f64;
    for (alpha, phi_ij) in ext_phi_ij.iter().enumerate().take(n_e) {
        let zpf = state.tc.extended_zpf[alpha];
        if zpf > 0.0 {
            let omega_a = 2.0 * PI * state.tc.extended_freqs_hz[alpha];
            ind_form_s_inv += omega_a * (phi_ij.norm_sqr() / (zpf * zpf));
        }
    }

    let mut channels = Vec::new();
    let mut gamma_1 = 0.0_f64;
    let mut gamma_phi = 0.0_f64;

    // 1. Capacitive dielectric bulk loss
    let mut td_cap = req.tan_delta_cap.filter(|&v| v.is_finite() && v > 0.0).unwrap_or(0.0);
    if let Some(q) = req.q_cap.filter(|&v| v.is_finite() && v > 0.0) {
        td_cap += 1.0 / q;
    }
    if td_cap > 0.0 && cap_form_s_inv > 0.0 {
        let rate = td_cap * cap_form_s_inv * coth_factor;
        gamma_1 += rate;
        channels.push(NoiseChannelRate {
            channel: "capacitive_dielectric".into(),
            kind: "t1".into(),
            rate_s_inv: rate,
            time_s: rate_to_time(rate),
            detail: format!("tan_delta_eff={td_cap:.3e}, coth={coth_factor:.4}"),
        });
    }

    // 2. 3D FEM TLS surface interfaces
    if !req.tls_interfaces.is_empty() && cap_form_s_inv > 0.0 {
        let td_tls: f64 = req
            .tls_interfaces
            .iter()
            .filter(|t| t.participation.is_finite() && t.tan_delta.is_finite())
            .map(|t| t.participation.max(0.0) * t.tan_delta.max(0.0))
            .sum();
        if td_tls > 0.0 {
            let rate = td_tls * cap_form_s_inv * coth_factor;
            gamma_1 += rate;
            let summary: Vec<String> = req
                .tls_interfaces
                .iter()
                .map(|t| format!("{}:p={:.2e}*td={:.2e}", t.name, t.participation, t.tan_delta))
                .collect();
            channels.push(NoiseChannelRate {
                channel: "tls_surface".into(),
                kind: "t1".into(),
                rate_s_inv: rate,
                time_s: rate_to_time(rate),
                detail: summary.join(", "),
            });
        }
    }

    // 3. Inductive & Mattis-Bardeen thermal QP surface loss
    if req.q_ind.is_some() && ind_form_s_inv > 0.0 {
        let inv_q0 = req.q_ind.filter(|&q| q.is_finite() && q > 0.0).map_or(0.0, |q| 1.0 / q);
        let inv_q_mb = mattis_bardeen_inv_q(freq_ij_hz, req.temperature_k, req.delta_bcs_ev);
        let rate = (inv_q0 + inv_q_mb) * ind_form_s_inv * coth_factor;
        if rate > 0.0 {
            gamma_1 += rate;
            channels.push(NoiseChannelRate {
                channel: "inductive_loss".into(),
                kind: "t1".into(),
                rate_s_inv: rate,
                time_s: rate_to_time(rate),
                detail: format!("1/Q_ind={inv_q0:.3e}, 1/Q_MB={inv_q_mb:.3e}"),
            });
        }
    }

    // 4. Dual-parity 4*pi quasiparticle tunneling across Josephson junctions
    if req.x_qp > 0.0 && freq_ij_hz > 0.0 && !state.tc.junctions.is_empty() {
        let delta_j = req.delta_bcs_ev * E_CHARGE;
        let bose_up = (-PLANCK_H * freq_ij_hz / (K_BOLTZMANN * req.temperature_k)).exp();
        for jj in &state.tc.junctions {
            let e_j_hz = jj.harmonics.iter().find(|&&(m, _)| m == 1).map(|&(_, ej)| ej.abs()).unwrap_or(0.0);
            if e_j_hz <= 0.0 {
                continue;
            }
            let s2 = sin_half_phi_sq(state, jj, i, j)?;
            let s_qp = 16.0 * e_j_hz * req.x_qp * (2.0 * delta_j / (PLANCK_H * freq_ij_hz)).sqrt() * (1.0 + bose_up);
            let rate = s2 * s_qp;
            if rate >= 0.0 {
                gamma_1 += rate;
                channels.push(NoiseChannelRate {
                    channel: format!("quasiparticle_tunneling:{}", jj.name),
                    kind: "t1".into(),
                    rate_s_inv: rate,
                    time_s: rate_to_time(rate),
                    detail: format!("|<i|sin(phi/2)|j>|^2={s2:.4e}, x_qp={:.2e}", req.x_qp),
                });
            }
        }
    }

    // 5. Explicit & ROM Purcell decay
    for pp in &req.purcell_ports {
        if pp.kappa_hz > 0.0 && pp.g_hz != 0.0 {
            let detuning = (freq_ij_hz - pp.f_cav_hz).abs().max(1.0);
            let rate = 2.0 * PI * pp.kappa_hz * (pp.g_hz / detuning).powi(2) * coth_factor;
            gamma_1 += rate;
            channels.push(NoiseChannelRate {
                channel: format!("purcell:{}", pp.name),
                kind: "t1".into(),
                rate_s_inv: rate,
                time_s: rate_to_time(rate),
                detail: format!("g={:.3e} Hz, kappa={:.3e} Hz, delta={detuning:.3e} Hz", pp.g_hz, pp.kappa_hz),
            });
        }
    }
    if let Some(r) = rom {
        let rate = rom_purcell_gamma1(r, state, freq_ij_hz, coth_factor, &ext_phi_ij, &per_n_ij)?;
        if rate > 0.0 {
            gamma_1 += rate;
            channels.push(NoiseChannelRate {
                channel: "purcell_rom".into(),
                kind: "t1".into(),
                rate_s_inv: rate,
                time_s: rate_to_time(rate),
                detail: "3D FEM CircuitRom Re[Y_env(omega_ij)]".into(),
            });
        }
    }

    // Collect loop keys & periodic charge keys for bias-line and 1/f dephasing
    let graph = build_circuit_graph(&state.spec)?;
    let loop_keys: Vec<String> = if !state.spec.loop_flux_phi0.is_empty() {
        state.spec.loop_flux_phi0.keys().cloned().collect()
    } else {
        graph
            .loops
            .iter()
            .map(|lp| state.spec.branches[lp.closure_branch].name.clone())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect()
    };
    let charge_keys: Vec<String> = (0..n_p).map(|p| format!("n_g_{p}")).collect();

    // 6. Flux bias line (Johnson-Nyquist current noise coupled through M into loop flux)
    if let Some(m_h) = req.flux_line_m_h.filter(|&v| v.is_finite() && v > 0.0) {
        let mut rate_flux_line = 0.0_f64;
        for key in &loop_keys {
            let dp = CircuitDerivParam::FluxPhi0(key.clone());
            let d1_ir = crate::circuit::ir::compile_derivative_ir(&state.spec, &state.tc, &state.bases, &dp)?;
            let d1_mat = evaluate_operator_ir_matrix(&d1_ir, &state.solution, state.hd_root.as_ref(), n_keep)?;
            let elem = d1_mat[(i, j)].norm_sqr();
            let pre = 4.0 * PI * PI * (m_h / PHI0).powi(2) * (2.0 * HBAR * omega_ij / req.line_z0_ohm) * coth_factor;
            rate_flux_line += pre * elem;
        }
        if rate_flux_line > 0.0 {
            gamma_1 += rate_flux_line;
            channels.push(NoiseChannelRate {
                channel: "flux_bias_line".into(),
                kind: "t1".into(),
                rate_s_inv: rate_flux_line,
                time_s: rate_to_time(rate_flux_line),
                detail: format!("M={m_h:.3e} H, Z0={} Ohm", req.line_z0_ohm),
            });
        }
    }

    // 7. Charge bias line (Johnson-Nyquist voltage noise coupled through C_c into offset charge)
    if let Some(c_f) = req.charge_line_c_f.filter(|&v| v.is_finite() && v > 0.0) {
        let mut rate_charge_line = 0.0_f64;
        let q_pair = 2.0 * E_CHARGE;
        for key in &charge_keys {
            let dp = CircuitDerivParam::OffsetCharge(key.clone());
            let d1_ir = crate::circuit::ir::compile_derivative_ir(&state.spec, &state.tc, &state.bases, &dp)?;
            let d1_mat = evaluate_operator_ir_matrix(&d1_ir, &state.solution, state.hd_root.as_ref(), n_keep)?;
            let elem = d1_mat[(i, j)].norm_sqr();
            let pre = 4.0 * PI * PI * (c_f / q_pair).powi(2) * (2.0 * HBAR * omega_ij * req.line_z0_ohm) * coth_factor;
            rate_charge_line += pre * elem;
        }
        if rate_charge_line > 0.0 {
            gamma_1 += rate_charge_line;
            channels.push(NoiseChannelRate {
                channel: "charge_bias_line".into(),
                kind: "t1".into(),
                rate_s_inv: rate_charge_line,
                time_s: rate_to_time(rate_charge_line),
                detail: format!("C_c={c_f:.3e} F, Z0={} Ohm", req.line_z0_ohm),
            });
        }
    }

    // 8. Pure dephasing T_phi: 1/f flux, charge, and critical-current noise via Hellmann-Feynman + SOS
    let ln_ir_t = (req.omega_ir_rad_s * req.t_exp_s).abs().max(1.0e-30).ln().abs();
    let ln_uv_ir = (req.omega_uv_rad_s / req.omega_ir_rad_s.max(1.0e-30)).abs().max(1.0).ln();
    let sqrt_log1 = (2.0 * ln_ir_t).sqrt();
    let sqrt_log2 = (2.0 * ln_uv_ir * ln_uv_ir + 2.0 * ln_ir_t * ln_ir_t).sqrt();

    if req.a_flux_phi0 > 0.0 {
        for key in &loop_keys {
            let deriv = compute_spectral_derivatives(
                &state.spec,
                &state.tc,
                &state.bases,
                &state.solution,
                state.hd_root.as_ref(),
                &state.report.spectrum,
                &CircuitDerivParam::FluxPhi0(key.clone()),
            )?;
            let d1 = deriv.de_dparam[j] - deriv.de_dparam[i];
            let d2 = deriv.d2e_dparam2[j] - deriv.d2e_dparam2[i];
            let g1 = 2.0 * PI * d1.abs() * req.a_flux_phi0 * sqrt_log1;
            let g2 = 2.0 * PI * d2.abs() * req.a_flux_phi0 * req.a_flux_phi0 * sqrt_log2;
            let rate = g1.hypot(g2);
            if rate >= 0.0 {
                gamma_phi += rate;
                channels.push(NoiseChannelRate {
                    channel: format!("1_over_f_flux:{key}"),
                    kind: "t_phi".into(),
                    rate_s_inv: rate,
                    time_s: rate_to_time(rate),
                    detail: format!("D1={d1:.3e} Hz/Phi0, D2={d2:.3e} Hz/Phi0^2, g1={g1:.3e}, g2={g2:.3e}"),
                });
            }
        }
    }

    if req.a_charge_2e > 0.0 {
        for key in &charge_keys {
            let deriv = compute_spectral_derivatives(
                &state.spec,
                &state.tc,
                &state.bases,
                &state.solution,
                state.hd_root.as_ref(),
                &state.report.spectrum,
                &CircuitDerivParam::OffsetCharge(key.clone()),
            )?;
            let d1 = deriv.de_dparam[j] - deriv.de_dparam[i];
            let d2 = deriv.d2e_dparam2[j] - deriv.d2e_dparam2[i];
            let g1 = 2.0 * PI * d1.abs() * req.a_charge_2e * sqrt_log1;
            let g2 = 2.0 * PI * d2.abs() * req.a_charge_2e * req.a_charge_2e * sqrt_log2;
            let rate = g1.hypot(g2);
            if rate >= 0.0 {
                gamma_phi += rate;
                channels.push(NoiseChannelRate {
                    channel: format!("1_over_f_charge:{key}"),
                    kind: "t_phi".into(),
                    rate_s_inv: rate,
                    time_s: rate_to_time(rate),
                    detail: format!("D1={d1:.3e} Hz/2e, D2={d2:.3e} Hz/(2e)^2, g1={g1:.3e}, g2={g2:.3e}"),
                });
            }
        }
    }

    if req.a_ic_rel > 0.0 {
        for jj in &state.tc.junctions {
            let e_j1 = jj.harmonics.iter().find(|&&(m, _)| m == 1).map(|&(_, ej)| ej).unwrap_or(0.0);
            if e_j1 == 0.0 {
                continue;
            }
            let deriv = compute_spectral_derivatives(
                &state.spec,
                &state.tc,
                &state.bases,
                &state.solution,
                state.hd_root.as_ref(),
                &state.report.spectrum,
                &CircuitDerivParam::JunctionEj(jj.name.clone()),
            )?;
            let d1 = (deriv.de_dparam[j] - deriv.de_dparam[i]) * e_j1;
            let d2 = (deriv.d2e_dparam2[j] - deriv.d2e_dparam2[i]) * e_j1 * e_j1;
            let g1 = 2.0 * PI * d1.abs() * req.a_ic_rel * sqrt_log1;
            let g2 = 2.0 * PI * d2.abs() * req.a_ic_rel * req.a_ic_rel * sqrt_log2;
            let rate = g1.hypot(g2);
            if rate >= 0.0 {
                gamma_phi += rate;
                channels.push(NoiseChannelRate {
                    channel: format!("1_over_f_ic:{}", jj.name),
                    kind: "t_phi".into(),
                    rate_s_inv: rate,
                    time_s: rate_to_time(rate),
                    detail: format!("D1={d1:.3e} Hz/rel, D2={d2:.3e} Hz/rel^2"),
                });
            }
        }
    }

    // 9. Thermal resonator photon shot-noise dephasing
    if let (Some(chi_hz), Some(kappa_hz), Some(f_cav_hz)) =
        (req.shot_noise_chi_hz, req.shot_noise_kappa_hz, req.shot_noise_f_cav_hz)
    {
        if kappa_hz > 0.0 && f_cav_hz > 0.0 {
            let x = (PLANCK_H * f_cav_hz) / (K_BOLTZMANN * req.temperature_k);
            let n_th = if x > 500.0 { 0.0 } else { 1.0 / (x.exp() - 1.0) };
            let kappa_rad = 2.0 * PI * kappa_hz;
            let chi_rad = 2.0 * PI * chi_hz;
            let ratio = chi_rad / kappa_rad;
            let c1 = C64::new(1.0, ratio);
            let z = c1 * c1 + C64::new(0.0, 4.0 * ratio * n_th);
            let rate = (0.5 * kappa_rad * (z.sqrt().re - 1.0)).max(0.0);
            gamma_phi += rate;
            channels.push(NoiseChannelRate {
                channel: "thermal_photon_shot_noise".into(),
                kind: "t_phi".into(),
                rate_s_inv: rate,
                time_s: rate_to_time(rate),
                detail: format!("n_th={n_th:.3e}, chi={chi_hz:.3e} Hz, kappa={kappa_hz:.3e} Hz"),
            });
        }
    }

    let gamma_2 = 0.5 * gamma_1 + gamma_phi;
    Ok(CoherenceReport {
        state_i: i,
        state_j: j,
        freq_ij_hz,
        temperature_k: req.temperature_k,
        gamma_1_s_inv: gamma_1,
        t1_s: rate_to_time(gamma_1),
        gamma_phi_s_inv: gamma_phi,
        t_phi_s: rate_to_time(gamma_phi),
        gamma_2_s_inv: gamma_2,
        t2_s: rate_to_time(gamma_2),
        channels,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circuit::quantize_circuit;
    use crate::epr::jj_flux_scale;
    use nyx_physics::{CircuitBasisConfig, CircuitBranch, CircuitBranchKind, CircuitSpec, ExtendedBasis};

    #[test]
    fn transmon_capacitive_t1_matches_q_over_omega_at_low_t() {
        // 1) Exact Harmonic LC oscillator: cap_form == omega_01 to machine precision
        let f_lc = 5.0e9_f64;
        let c_lc = 80.0e-15_f64;
        let l_lc = 1.0 / ((2.0 * PI * f_lc).powi(2) * c_lc);
        let lc_spec = CircuitSpec {
            name: Some("lc".into()),
            branches: vec![
                CircuitBranch {
                    name: "C".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: c_lc },
                },
                CircuitBranch {
                    name: "L".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Inductor { l_h: l_lc },
                },
            ],
            basis: CircuitBasisConfig {
                extended_basis: ExtendedBasis::Harmonic,
                n_ho_cut: 8,
                n_evals: 4,
                ..Default::default()
            },
            ..Default::default()
        };
        let (_, st_lc) = quantize_circuit(&lc_spec).unwrap();
        let rep_lc = compute_coherence(
            &st_lc,
            &CoherenceRequest { q_cap: Some(1.0e6), temperature_k: 0.010, ..Default::default() },
            None,
        )
        .unwrap();
        let t1_exact = 1.0e6 / (2.0 * PI * rep_lc.freq_ij_hz);
        let rel_lc = (rep_lc.t1_s.unwrap() - t1_exact).abs() / t1_exact;
        assert!(rel_lc < 1.0e-6, "LC T1 mismatch: got={:?}, want={t1_exact}, rel={rel_lc:e}", rep_lc.t1_s);

        // 2) Deep-regime Transmon (E_J/E_C ~ 85): T_1 = Q_cap / omega_01 within 2%
        let tr_spec = CircuitSpec {
            name: Some("tr_coh".into()),
            branches: vec![
                CircuitBranch {
                    name: "C_s".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 78.0e-15 },
                },
                CircuitBranch {
                    name: "JJ".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 20.0e9, c_j_f: 2.0e-15, harmonics: vec![] },
                },
            ],
            basis: CircuitBasisConfig { n_charge_cut: 20, n_evals: 6, ..Default::default() },
            ..Default::default()
        };
        let (_, st_tr) = quantize_circuit(&tr_spec).unwrap();
        let rep_tr = compute_coherence(
            &st_tr,
            &CoherenceRequest { q_cap: Some(1.0e6), temperature_k: 0.015, ..Default::default() },
            None,
        )
        .unwrap();
        let t1_tr_approx = 1.0e6 / (2.0 * PI * rep_tr.freq_ij_hz);
        let rel_tr = (rep_tr.t1_s.unwrap() - t1_tr_approx).abs() / t1_tr_approx;
        assert!(rel_tr < 0.02, "transmon T1 rel diff = {rel_tr:.4} (got {:?} vs {t1_tr_approx})", rep_tr.t1_s);
    }

    #[test]
    fn fluxonium_sweet_spot_second_order_flux_dephasing_dominates() {
        let mk_flux = |phi_ext: f64| {
            let e_c_hz = 1.0e9_f64;
            let c_tot = (E_CHARGE * E_CHARGE) / (2.0 * PLANCK_H * e_c_hz);
            let l_h = jj_flux_scale() / 0.5e9;
            CircuitSpec {
                name: Some("flux".into()),
                branches: vec![
                    CircuitBranch {
                        name: "C".into(),
                        node_a: "0".into(),
                        node_b: "1".into(),
                        kind: CircuitBranchKind::Capacitor { c_f: c_tot },
                    },
                    CircuitBranch {
                        name: "L".into(),
                        node_a: "0".into(),
                        node_b: "1".into(),
                        kind: CircuitBranchKind::Inductor { l_h },
                    },
                    CircuitBranch {
                        name: "JJ".into(),
                        node_a: "0".into(),
                        node_b: "1".into(),
                        kind: CircuitBranchKind::Junction { e_j_hz: 4.0e9, c_j_f: 0.0, harmonics: vec![] },
                    },
                ],
                loop_flux_phi0: [("JJ".into(), phi_ext)].into(),
                basis: CircuitBasisConfig { n_ho_cut: 40, n_evals: 12, ..Default::default() },
                ..Default::default()
            }
        };
        let (_, st_sweet) = quantize_circuit(&mk_flux(0.5)).unwrap();
        let (_, st_off) = quantize_circuit(&mk_flux(0.25)).unwrap();
        let req = CoherenceRequest { a_flux_phi0: 1.0e-6, q_cap: Some(1.0e6), ..Default::default() };
        let rep_sweet = compute_coherence(&st_sweet, &req, None).unwrap();
        let rep_off = compute_coherence(&st_off, &req, None).unwrap();

        assert!(rep_sweet.gamma_phi_s_inv > 0.0 && rep_sweet.t_phi_s.unwrap().is_finite());
        assert!(
            rep_off.gamma_phi_s_inv > 10.0 * rep_sweet.gamma_phi_s_inv,
            "expected off-sweet-spot 1/f dephasing >> sweet-spot: off={}, sweet={}",
            rep_off.gamma_phi_s_inv,
            rep_sweet.gamma_phi_s_inv
        );
        let flux_ch = rep_sweet.channels.iter().find(|c| c.channel.starts_with("1_over_f_flux")).unwrap();
        assert!(flux_ch.detail.contains("D1="));
    }

    #[test]
    fn quasiparticle_sin_half_phi_flux_selection_rule_and_transmon_parity() {
        // 1) Fluxonium at Phi = 0 vs Phi = 0.5 Phi_0: coherent interference changes |<0|sin(phi/2)|1>|^2 dramatically
        let mk_flux = |phi_ext: f64| {
            let e_c_hz = 1.0e9_f64;
            let c_tot = (E_CHARGE * E_CHARGE) / (2.0 * PLANCK_H * e_c_hz);
            let l_h = jj_flux_scale() / 0.5e9;
            CircuitSpec {
                name: Some("flux_qp".into()),
                branches: vec![
                    CircuitBranch {
                        name: "C".into(),
                        node_a: "0".into(),
                        node_b: "1".into(),
                        kind: CircuitBranchKind::Capacitor { c_f: c_tot },
                    },
                    CircuitBranch {
                        name: "L".into(),
                        node_a: "0".into(),
                        node_b: "1".into(),
                        kind: CircuitBranchKind::Inductor { l_h },
                    },
                    CircuitBranch {
                        name: "JJ".into(),
                        node_a: "0".into(),
                        node_b: "1".into(),
                        kind: CircuitBranchKind::Junction { e_j_hz: 4.0e9, c_j_f: 0.0, harmonics: vec![] },
                    },
                ],
                loop_flux_phi0: [("JJ".into(), phi_ext)].into(),
                basis: CircuitBasisConfig { n_ho_cut: 36, n_evals: 6, ..Default::default() },
                ..Default::default()
            }
        };
        let (_, st0) = quantize_circuit(&mk_flux(0.0)).unwrap();
        let (_, st_half) = quantize_circuit(&mk_flux(0.5)).unwrap();
        let req = CoherenceRequest { x_qp: 1.0e-6, ..Default::default() };
        let qp0 = compute_coherence(&st0, &req, None).unwrap();
        let qp_half = compute_coherence(&st_half, &req, None).unwrap();
        assert!(qp0.gamma_1_s_inv > 0.0);
        // At half flux (sin((phi+pi)/2) = cos(phi/2)), ground/excited states are symmetric/antisymmetric wrt phi=0 => matrix element cancels!
        assert!(
            qp0.gamma_1_s_inv > 100.0 * qp_half.gamma_1_s_inv.max(1.0e-12),
            "expected Fluxonium QP suppression at half flux: phi=0 rate={}, phi=0.5 rate={}",
            qp0.gamma_1_s_inv,
            qp_half.gamma_1_s_inv
        );

        // 2) Transmon dual-parity QP tunneling with odd coeff_per = 1
        let tr_spec = CircuitSpec {
            name: Some("tr_qp".into()),
            branches: vec![
                CircuitBranch {
                    name: "C_s".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 70.0e-15 },
                },
                CircuitBranch {
                    name: "JJ".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 15.0e9, c_j_f: 2.0e-15, harmonics: vec![] },
                },
            ],
            basis: CircuitBasisConfig { n_charge_cut: 18, n_evals: 6, ..Default::default() },
            ..Default::default()
        };
        let (_, st_tr) = quantize_circuit(&tr_spec).unwrap();
        let rep_tr = compute_coherence(&st_tr, &req, None).unwrap();
        let t1 = rep_tr.t1_s.unwrap();
        assert!(t1 > 1.0e-6 && t1 < 5.0e-4, "expected physical transmon QP T1 for x_qp=1e-6, got {t1:.3e} s");
    }

    #[test]
    fn thermal_photon_shot_noise_scales_with_temperature() {
        let tr_spec = CircuitSpec {
            name: Some("tr_shot".into()),
            branches: vec![
                CircuitBranch {
                    name: "C_s".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 70.0e-15 },
                },
                CircuitBranch {
                    name: "JJ".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 15.0e9, c_j_f: 2.0e-15, harmonics: vec![] },
                },
            ],
            basis: CircuitBasisConfig { n_charge_cut: 15, n_evals: 4, ..Default::default() },
            ..Default::default()
        };
        let (_, st) = quantize_circuit(&tr_spec).unwrap();
        let rep_cold = compute_coherence(
            &st,
            &CoherenceRequest {
                temperature_k: 0.015,
                shot_noise_chi_hz: Some(-1.5e6),
                shot_noise_kappa_hz: Some(2.0e6),
                shot_noise_f_cav_hz: Some(7.0e9),
                ..Default::default()
            },
            None,
        )
        .unwrap();
        let rep_warm = compute_coherence(
            &st,
            &CoherenceRequest {
                temperature_k: 0.120,
                shot_noise_chi_hz: Some(-1.5e6),
                shot_noise_kappa_hz: Some(2.0e6),
                shot_noise_f_cav_hz: Some(7.0e9),
                ..Default::default()
            },
            None,
        )
        .unwrap();
        assert!(
            rep_warm.gamma_phi_s_inv > 1.0e3 && rep_warm.gamma_phi_s_inv > 1.0e6 * rep_cold.gamma_phi_s_inv.max(1e-12)
        );
    }
}
