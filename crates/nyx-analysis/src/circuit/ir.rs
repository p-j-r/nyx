// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Factorized Operator Monomial IR (Plan D3): represents generic circuit Hamiltonians and exact symbolic
//! parameter derivatives `dH / dlambda` as sums of 1-body mode terms, 2-body kinetic products, and
//! conjugate multi-mode Josephson exponential monomials.

use crate::circuit::basis::ModeBasis;
use crate::circuit::graph::build_circuit_graph;
use crate::circuit::transform::{transform_circuit, TransformedCircuit};
use femcore::linalg::dense::Dense;
use femcore::linalg::scalar::{Scalar, C64};
use nyx_physics::{CircuitSpec, Error};
use std::f64::consts::PI;

/// Bilinear 2-mode term `coeff * op_a (x) op_b`.
#[derive(Clone, Debug)]
pub struct TwoBodyTerm {
    pub mode_a: usize,
    pub mode_b: usize,
    pub op_a: Dense<C64>,
    pub op_b: Dense<C64>,
    pub coeff: f64,
}

/// Multi-mode Josephson exponential pair:
/// `coeff_hz * (exp(i * phase_rad) prod_k U_k + exp(-i * phase_rad) prod_k U_k^dagger)`.
#[derive(Clone, Debug)]
pub struct CosineProductTerm {
    pub junction_name: String,
    pub harmonic_m: u32,
    pub coeff_hz: f64,
    pub phase_rad: f64,
    pub factors: Vec<(usize, Dense<C64>)>,
}

/// Canonical tensor-product Hamiltonian / derivative operator IR over `(0..n_modes)`.
#[derive(Clone, Debug)]
pub struct HamiltonianIr {
    pub dims: Vec<usize>,
    pub strides: Vec<usize>,
    pub d_tot: usize,
    pub const_offset_hz: f64,
    pub one_body: Vec<Dense<C64>>,
    pub two_body: Vec<TwoBodyTerm>,
    pub cosine_terms: Vec<CosineProductTerm>,
}

/// Exact parameter specification for Hellmann–Feynman & SOS derivative evaluation.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CircuitDerivParam {
    FluxPhi0(String),
    JunctionEj(String),
    OffsetCharge(String),
}

pub fn compute_strides(dims: &[usize]) -> (usize, Vec<usize>) {
    let n = dims.len();
    let mut strides = vec![1usize; n];
    for m in (0..n.saturating_sub(1)).rev() {
        strides[m] = strides[m + 1] * dims[m + 1];
    }
    let d_tot = dims.iter().copied().product::<usize>().max(1);
    (d_tot, strides)
}

fn add_scaled_dense(dst: &mut Dense<C64>, src: &Dense<C64>, scale: C64) {
    for r in 0..dst.rows() {
        for c in 0..dst.cols() {
            let prev = dst[(r, c)];
            dst[(r, c)] = prev + src[(r, c)] * scale;
        }
    }
}

/// Compiles `TransformedCircuit` + `ModeBasis` list into `HamiltonianIr`.
pub fn compile_hamiltonian_ir(tc: &TransformedCircuit, bases: &[ModeBasis]) -> Result<HamiltonianIr, Error> {
    let n_modes = bases.len();
    let dims: Vec<usize> = bases.iter().map(ModeBasis::dim).collect();
    let (d_tot, strides) = compute_strides(&dims);
    let const_offset_hz = tc.e_flux_const_hz;
    let mut one_body: Vec<Dense<C64>> = bases.iter().map(ModeBasis::h0_matrix).collect();
    let mut two_body = Vec::new();
    let mut cosine_terms = Vec::new();

    // Linear momentum drive terms (non-reciprocal gyrator shifts): extended_h_flux_p_hz * n_op
    let n_e = tc.n_extended;
    for (alpha, &hp) in tc.extended_h_flux_p_hz.iter().enumerate().take(n_e) {
        if hp.abs() > 1.0e-18 {
            add_scaled_dense(&mut one_body[alpha], bases[alpha].n_operator(), C64::new(hp, 0.0));
        }
    }

    // Off-diagonal periodic charging energy: 8 * E_{C,ab} n_a (x) n_b for a < b
    for a in 0..tc.n_periodic {
        for b in (a + 1)..tc.n_periodic {
            let ec_ab = tc.ec_pp_hz[a][b];
            if ec_ab.abs() > 1.0e-6 {
                let ma = n_e + a;
                let mb = n_e + b;
                two_body.push(TwoBodyTerm {
                    mode_a: ma,
                    mode_b: mb,
                    op_a: bases[ma].n_operator().clone(),
                    op_b: bases[mb].n_operator().clone(),
                    coeff: 8.0 * ec_ab,
                });
            }
        }
    }

    // Josephson multi-harmonic terms: -0.5 * E_{J,m} * (exp(i m phi_e) prod U_k + adj)
    for jj in &tc.junctions {
        for &(m_order, e_jm_hz) in &jj.harmonics {
            if e_jm_hz == 0.0 {
                continue;
            }
            let m_f = f64::from(m_order);
            let phase_rad = m_f * jj.phi_e_rad;
            let mut factors: Vec<(usize, Dense<C64>)> = Vec::new();
            for (alpha, (&ce, &cep)) in jj.coeff_ext.iter().zip(&jj.coeff_ext_p).enumerate() {
                let eff_phi = m_f * ce;
                let eff_n = m_f * cep;
                if eff_phi.abs() > 1.0e-14 || eff_n.abs() > 1.0e-14 {
                    factors.push((alpha, bases[alpha].exp_i_linear_op(eff_phi, eff_n)?));
                }
            }
            for (p, &cp) in jj.coeff_per.iter().enumerate() {
                if cp != 0 {
                    let eff = m_f * (cp as f64);
                    factors.push((n_e + p, bases[n_e + p].exp_i_phase_op(eff)?));
                }
            }

            if factors.is_empty() {
                continue;
            } else if factors.len() == 1 {
                let (m_idx, u_mat) = factors.into_iter().next().unwrap();
                let pre = C64::new(phase_rad.cos(), phase_rad.sin()).scale(-0.5 * e_jm_hz);
                for r in 0..u_mat.rows() {
                    for c in 0..u_mat.cols() {
                        let t1 = pre * u_mat[(r, c)];
                        let t2 = (pre * u_mat[(c, r)]).conj();
                        one_body[m_idx][(r, c)] += t1 + t2;
                    }
                }
            } else {
                cosine_terms.push(CosineProductTerm {
                    junction_name: jj.name.clone(),
                    harmonic_m: m_order,
                    coeff_hz: -0.5 * e_jm_hz,
                    phase_rad,
                    factors,
                });
            }
        }
    }

    let _ = n_modes;
    Ok(HamiltonianIr { dims, strides, d_tot, const_offset_hz, one_body, two_body, cosine_terms })
}

/// Compiles the explicit second-derivative operator `d^2 H / d(param)^2` needed for exact SOS curvature.
pub fn compile_second_derivative_ir(
    spec: &CircuitSpec,
    tc: &TransformedCircuit,
    bases: &[ModeBasis],
    param: &CircuitDerivParam,
) -> Result<HamiltonianIr, Error> {
    let dims: Vec<usize> = bases.iter().map(ModeBasis::dim).collect();
    let (d_tot, strides) = compute_strides(&dims);
    let mut one_body: Vec<Dense<C64>> = dims.iter().map(|&d| Dense::zeros(d, d)).collect();
    let two_body = Vec::new();
    let mut cosine_terms = Vec::new();
    let mut const_offset_hz = 0.0_f64;
    let n_e = tc.n_extended;

    match param {
        CircuitDerivParam::JunctionEj(_) => {}
        CircuitDerivParam::OffsetCharge(key) => {
            let graph = build_circuit_graph(spec)?;
            let mut dn_node = vec![0.0_f64; graph.active_nodes.len()];
            let mut matched = false;
            if let Some(pos) = graph.active_nodes.iter().position(|&v| graph.node_names[v] == *key) {
                dn_node[pos] = 1.0;
                matched = true;
            }
            let n_act = graph.active_nodes.len();
            let mut dn_per = vec![0.0_f64; tc.n_periodic];
            if matched && n_act == tc.u_act_to_ep.len() {
                for (p, dn_val) in dn_per.iter_mut().enumerate() {
                    *dn_val = (0..n_act).map(|r| (tc.u_act_to_ep[r][n_e + p] as f64) * dn_node[r]).sum();
                }
            } else if let Some(p) =
                key.strip_prefix("n_g_").and_then(|s| s.parse::<usize>().ok()).filter(|&p| p < tc.n_periodic)
            {
                dn_per[p] = 1.0;
            } else if let Some(p) = key.parse::<usize>().ok().filter(|&p| p < tc.n_periodic) {
                dn_per[p] = 1.0;
            }
            for a in 0..tc.n_periodic {
                for b in 0..tc.n_periodic {
                    const_offset_hz += 8.0 * tc.ec_pp_hz[a][b] * dn_per[a] * dn_per[b];
                }
            }
        }
        CircuitDerivParam::FluxPhi0(key) => {
            let mut unit_spec = spec.clone();
            unit_spec.loop_flux_phi0.clear();
            unit_spec.loop_flux_phi0.insert(key.clone(), 1.0);
            let unit_g = build_circuit_graph(&unit_spec)?;
            let unit_tc = transform_circuit(&unit_spec)?;
            const_offset_hz += 2.0 * unit_tc.e_flux_const_hz;
            // d^2/dPhi^2 [-E_{J,m} cos(m(phi + phi_e))] = + m^2 * E_{J,m} * dphi^2 * cos(m(phi + phi_e))
            for jj in &tc.junctions {
                let dphi_jj: f64 = unit_g.junctions.iter().find(|uj| uj.name == jj.name).map_or(0.0, |uj| uj.phi_e_rad);
                if dphi_jj == 0.0 {
                    continue;
                }
                for &(m_order, e_jm_hz) in &jj.harmonics {
                    if e_jm_hz == 0.0 {
                        continue;
                    }
                    let m_f = f64::from(m_order);
                    let amp = m_f * m_f * e_jm_hz * dphi_jj * dphi_jj;
                    let phase_rad = m_f * jj.phi_e_rad;
                    let mut factors = Vec::new();
                    for (alpha, (&ce, &cep)) in jj.coeff_ext.iter().zip(&jj.coeff_ext_p).enumerate() {
                        let eff_phi = m_f * ce;
                        let eff_n = m_f * cep;
                        if eff_phi.abs() > 1.0e-14 || eff_n.abs() > 1.0e-14 {
                            factors.push((alpha, bases[alpha].exp_i_linear_op(eff_phi, eff_n)?));
                        }
                    }
                    for (p, &cp) in jj.coeff_per.iter().enumerate() {
                        if cp != 0 {
                            factors.push((n_e + p, bases[n_e + p].exp_i_phase_op(m_f * (cp as f64))?));
                        }
                    }
                    if factors.len() == 1 {
                        let (m_idx, u_mat) = factors.into_iter().next().unwrap();
                        let pre = C64::new(phase_rad.cos(), phase_rad.sin()).scale(0.5 * amp);
                        for r in 0..u_mat.rows() {
                            for c in 0..u_mat.cols() {
                                let t1 = pre * u_mat[(r, c)];
                                let t2 = (pre * u_mat[(c, r)]).conj();
                                one_body[m_idx][(r, c)] += t1 + t2;
                            }
                        }
                    } else if !factors.is_empty() {
                        cosine_terms.push(CosineProductTerm {
                            junction_name: jj.name.clone(),
                            harmonic_m: m_order,
                            coeff_hz: 0.5 * amp,
                            phase_rad,
                            factors,
                        });
                    }
                }
            }
        }
    }

    Ok(HamiltonianIr { dims, strides, d_tot, const_offset_hz, one_body, two_body, cosine_terms })
}

/// Compiles the exact analytical derivative operator `dH / d(param)` (in Hz per unit of `param`,
/// i.e. Hz/Phi_0 for flux, dimensionless for `E_J`, Hz/2e for `n_g`) in the fixed basis of `tc`.
pub fn compile_derivative_ir(
    spec: &CircuitSpec,
    tc: &TransformedCircuit,
    bases: &[ModeBasis],
    param: &CircuitDerivParam,
) -> Result<HamiltonianIr, Error> {
    let n_modes = bases.len();
    let dims: Vec<usize> = bases.iter().map(ModeBasis::dim).collect();
    let (d_tot, strides) = compute_strides(&dims);
    let mut one_body: Vec<Dense<C64>> = dims.iter().map(|&d| Dense::zeros(d, d)).collect();
    let two_body = Vec::new();
    let mut cosine_terms = Vec::new();
    let mut const_offset_hz = 0.0_f64;
    let n_e = tc.n_extended;

    match param {
        CircuitDerivParam::JunctionEj(name) => {
            let jj = tc
                .junctions
                .iter()
                .find(|j| &j.name == name)
                .ok_or_else(|| Error::invalid(format!("derivative junction '{name}' not found")))?;
            // Derivative wrt E_{J,1} is -cos(phi + phi_e)
            let phase_rad = jj.phi_e_rad;
            let mut factors = Vec::new();
            for (alpha, (&ce, &cep)) in jj.coeff_ext.iter().zip(&jj.coeff_ext_p).enumerate() {
                if ce.abs() > 1.0e-14 || cep.abs() > 1.0e-14 {
                    factors.push((alpha, bases[alpha].exp_i_linear_op(ce, cep)?));
                }
            }
            for (p, &cp) in jj.coeff_per.iter().enumerate() {
                if cp != 0 {
                    factors.push((n_e + p, bases[n_e + p].exp_i_phase_op(cp as f64)?));
                }
            }
            if factors.len() == 1 {
                let (m_idx, u_mat) = factors.into_iter().next().unwrap();
                let pre = C64::new(phase_rad.cos(), phase_rad.sin()).scale(-0.5);
                for r in 0..u_mat.rows() {
                    for c in 0..u_mat.cols() {
                        let t1 = pre * u_mat[(r, c)];
                        let t2 = (pre * u_mat[(c, r)]).conj();
                        one_body[m_idx][(r, c)] += t1 + t2;
                    }
                }
            } else if !factors.is_empty() {
                cosine_terms.push(CosineProductTerm {
                    junction_name: jj.name.clone(),
                    harmonic_m: 1,
                    coeff_hz: -0.5,
                    phase_rad,
                    factors,
                });
            }
        }
        CircuitDerivParam::OffsetCharge(key) => {
            // Compute d n_g_per / d(param) following identical contraction path as transform_circuit
            let graph = build_circuit_graph(spec)?;
            let mut dn_node = vec![0.0_f64; graph.active_nodes.len()];
            let mut matched = false;
            if let Some(pos) = graph.active_nodes.iter().position(|&v| graph.node_names[v] == *key) {
                dn_node[pos] = 1.0;
                matched = true;
            }
            let n_act = graph.active_nodes.len();
            let n_cap_act = tc.u_act_to_ep.len();
            // When n_frozen == 0, n_act == n_cap_act; otherwise offset charges lie on active capacitor nodes
            let mut dn_per = vec![0.0_f64; tc.n_periodic];
            if matched && n_act == n_cap_act {
                for (p, dn_val) in dn_per.iter_mut().enumerate() {
                    *dn_val = (0..n_act).map(|r| (tc.u_act_to_ep[r][n_e + p] as f64) * dn_node[r]).sum();
                }
            } else if let Some(p) = key.strip_prefix("n_g_").and_then(|s| s.parse::<usize>().ok()) {
                if p < tc.n_periodic {
                    dn_per[p] = 1.0;
                    matched = true;
                }
            } else if let Some(p) = key.parse::<usize>().ok().filter(|&p| p < tc.n_periodic) {
                dn_per[p] = 1.0;
                matched = true;
            }
            if !matched {
                return Err(Error::invalid(format!("derivative offset charge '{key}' matched no periodic coordinate")));
            }
            // d/d(n_g_p) [ 4 sum_{a,b} E_{C,ab} (n_a - n_ga)(n_b - n_gb) ] = -8 sum_b E_{C,pb} (n_b - n_gb)
            for b in 0..tc.n_periodic {
                let mut coef_b = 0.0_f64;
                for (p, &dn_val) in dn_per.iter().enumerate() {
                    coef_b += -8.0 * tc.ec_pp_hz[p][b] * dn_val;
                }
                if coef_b != 0.0 {
                    add_scaled_dense(&mut one_body[n_e + b], bases[n_e + b].n_operator(), C64::new(coef_b, 0.0));
                }
            }
        }
        CircuitDerivParam::FluxPhi0(key) => {
            // Exact chain rule on H_flux + JJ phase shifts wrt unit loop flux (Phi_ext / Phi_0)
            let mut unit_spec = spec.clone();
            unit_spec.loop_flux_phi0.clear();
            unit_spec.loop_flux_phi0.insert(key.clone(), 1.0);
            let unit_g = build_circuit_graph(&unit_spec)?;
            let mut zero_spec = spec.clone();
            zero_spec.loop_flux_phi0.clear();
            let mut plus_spec = spec.clone();
            let prev_v = plus_spec.loop_flux_phi0.get(key).copied().unwrap_or(0.0);
            plus_spec.loop_flux_phi0.insert(key.clone(), prev_v + 1.0);
            let unit_tc = transform_circuit(&unit_spec)?;
            let zero_tc = transform_circuit(&zero_spec)?;
            let plus_tc = transform_circuit(&plus_spec)?;
            // Exact directional derivative of quadratic inductive flux shift E_const: q(a + b) - q(a) - q(b)
            const_offset_hz += plus_tc.e_flux_const_hz - tc.e_flux_const_hz - unit_tc.e_flux_const_hz;
            if n_e > 0 {
                for alpha in 0..n_e {
                    let dh_alpha = unit_tc.extended_h_flux_hz[alpha] - zero_tc.extended_h_flux_hz[alpha];
                    if dh_alpha.abs() > 0.0 {
                        if let Some(phi_op) = bases[alpha].phi_operator() {
                            add_scaled_dense(&mut one_body[alpha], phi_op, C64::new(dh_alpha, 0.0));
                        }
                    }
                }
            }

            // Josephson derivatives: d/dPhi_ext [-E_{J,m} cos(m(phi + phi_e))] = m * E_{J,m} * dphi_e * sin(m(phi + phi_e))
            for jj in &tc.junctions {
                let dphi_jj: f64 = unit_g.junctions.iter().find(|uj| uj.name == jj.name).map_or(0.0, |uj| uj.phi_e_rad);
                if dphi_jj == 0.0 {
                    continue;
                }
                for &(m_order, e_jm_hz) in &jj.harmonics {
                    if e_jm_hz == 0.0 {
                        continue;
                    }
                    let m_f = f64::from(m_order);
                    let amp = m_f * e_jm_hz * dphi_jj;
                    // sin(x) = -i/2 * (e^{ix} - e^{-ix}) = 0.5 * (e^{i(x - pi/2)} + e^{-i(x - pi/2)})!
                    let phase_rad = m_f * jj.phi_e_rad - 0.5 * PI;
                    let mut factors = Vec::new();
                    for (alpha, (&ce, &cep)) in jj.coeff_ext.iter().zip(&jj.coeff_ext_p).enumerate() {
                        let eff_phi = m_f * ce;
                        let eff_n = m_f * cep;
                        if eff_phi.abs() > 1.0e-14 || eff_n.abs() > 1.0e-14 {
                            factors.push((alpha, bases[alpha].exp_i_linear_op(eff_phi, eff_n)?));
                        }
                    }
                    for (p, &cp) in jj.coeff_per.iter().enumerate() {
                        if cp != 0 {
                            factors.push((n_e + p, bases[n_e + p].exp_i_phase_op(m_f * (cp as f64))?));
                        }
                    }
                    if factors.len() == 1 {
                        let (m_idx, u_mat) = factors.into_iter().next().unwrap();
                        let pre = C64::new(phase_rad.cos(), phase_rad.sin()).scale(0.5 * amp);
                        for r in 0..u_mat.rows() {
                            for c in 0..u_mat.cols() {
                                let t1 = pre * u_mat[(r, c)];
                                let t2 = (pre * u_mat[(c, r)]).conj();
                                one_body[m_idx][(r, c)] += t1 + t2;
                            }
                        }
                    } else if !factors.is_empty() {
                        cosine_terms.push(CosineProductTerm {
                            junction_name: jj.name.clone(),
                            harmonic_m: m_order,
                            coeff_hz: 0.5 * amp,
                            phase_rad,
                            factors,
                        });
                    }
                }
            }
        }
    }

    let _ = n_modes;
    Ok(HamiltonianIr { dims, strides, d_tot, const_offset_hz, one_body, two_body, cosine_terms })
}
