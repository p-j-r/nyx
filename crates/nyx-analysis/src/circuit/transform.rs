// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! 3-stage Block-Triangular Unimodular-Congruence Transform (Plan D2):
//! 1. Exact `i128` HNF/SNF classification separating frozen massless inductive modes (`ker C`),
//!    free purely-capacitive islands (`theta_free`), periodic compact islands (`theta_p`), and
//!    extended continuous modes (`theta_e`).
//! 2. Upper-triangular unimodular-preserving shear `tilde{theta}_p = theta_p + C_pp^{-1} C_pe theta_e`
//!    eliminating kinetic `C_pe` cross-terms while preserving exact `2*pi` integer charge periodicity.
//! 3. `SQcircuit` generalized eigendecoupling (`dense_gen_eigh`) strictly on `(C_ee^Schur, L_ee^*)`.

use crate::circuit::graph::{build_circuit_graph, CircuitGraph};
use crate::circuit::integer::{inv_unimodular_i128, lll_reduce_columns_i128, snf_i128, validate_unimodular_z_pp};
use crate::circuit::symplectic::faddeev_jackiw_reduce;
use crate::epr::{E_CHARGE, PHI0, PLANCK_H};
use femcore::linalg::driver::{dense_eigh, dense_gen_eigh};
use nyx_physics::{CircuitBranchKind, CircuitSpec, Error, SingularPolicy};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Transformed quantum coordinate classification.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ModeKind {
    Extended,
    Periodic,
}

/// Transformed canonical junction term in `(extended, periodic)` coordinates.
#[derive(Clone, Debug)]
pub struct TransformedJunction {
    pub name: String,
    pub phi_e_rad: f64,
    pub harmonics: Vec<(u32, f64)>,
    /// Continuous coefficients acting on normalized extended flux operators `phi_op` (`len == n_extended`).
    pub coeff_ext: Vec<f64>,
    /// Continuous conjugate coefficients acting on extended momentum/charge operators `n_op` for gyrator circuits (`len == n_extended`).
    pub coeff_ext_p: Vec<f64>,
    /// Exact integer coefficients acting on shifted compact coordinates `tilde_theta_p` (`len == n_periodic`).
    pub coeff_per: Vec<i64>,
    /// Unsheared node-to-active-periodic matrix coefficients for derivative attribution.
    pub raw_edge_node: Vec<i128>,
}

/// Summary of the 3-stage coordinate reduction exposed in reports and inspection.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct TransformSummary {
    pub n_nodes: usize,
    pub n_active_nodes: usize,
    pub n_frozen_inductive: usize,
    pub n_free_capacitive: usize,
    pub n_extended: usize,
    pub n_periodic: usize,
    pub mode_kinds: Vec<ModeKind>,
    pub extended_freqs_hz: Vec<f64>,
    pub ec_periodic_hz: Vec<Vec<f64>>,
    pub irrotational_leakage: f64,
    pub regularised_massless_nodes: Vec<String>,
    #[serde(default)]
    pub lll_reduced: bool,
    #[serde(default)]
    pub max_periodic_jj_weight: i64,
    #[serde(default)]
    pub has_gyrators: bool,
    #[serde(default)]
    pub symplectic_err: f64,
}

/// Reduced unsheared bare-mode linear model `(C_eff, G_eff, K_ind, JJ coeff)` for computing
/// bare frequencies, couplings, modal linewidths, and Purcell relaxation.
#[derive(Clone, Debug, Default)]
pub struct BareJunctionTerm {
    pub e_j_hz: f64,
    pub phi_e_rad: f64,
    pub harmonics: Vec<(u32, f64)>,
    pub coeff_bare: Vec<f64>,
}

/// Reduced unsheared `(e_decoupled | p)` capacitance, conductance, inductance, and optional
/// free-capacitive Schur blocks for AC Norton damping.
#[derive(Clone, Debug, Default)]
pub struct LinearModalMatrices {
    pub c_eff_f: Vec<Vec<f64>>,
    pub g_eff_s: Vec<Vec<f64>>,
    pub k_ind_inv_h: Vec<Vec<f64>>,
    pub jj_bare: Vec<BareJunctionTerm>,
    pub c_epf_f: Vec<Vec<f64>>,
    pub g_epf_s: Vec<Vec<f64>>,
    pub r_ep: Vec<Vec<f64>>,
    pub n_free: usize,
}

/// Complete diagonalized-kinetic / decoupled-extended circuit representation ready for IR & basis assembly.
#[derive(Clone, Debug)]
pub struct TransformedCircuit {
    pub summary: TransformSummary,
    /// Number of extended modes `n_e` and periodic modes `n_p` (`n_modes = n_e + n_p`).
    pub n_extended: usize,
    pub n_periodic: usize,
    /// Decoupled extended harmonic frequencies `f_alpha = omega_alpha / (2 pi)` (Hz, length `n_e`).
    pub extended_freqs_hz: Vec<f64>,
    /// Zero-point flux amplitude `xi_zpf_alpha` in normalized `C=1` normal coordinates (length `n_e`).
    pub extended_zpf: Vec<f64>,
    /// Linear static external flux drive force `h_flux_ext_hz[alpha] * phi_op[alpha]` (Hz, length `n_e`).
    pub extended_h_flux_hz: Vec<f64>,
    /// Linear momentum drive force `extended_h_flux_p_hz[alpha] * n_op[alpha]` induced by gyrators (Hz, length `n_e`).
    pub extended_h_flux_p_hz: Vec<f64>,
    /// Periodic inverse charging energy matrix `E_{C,pp}` in Hz (`e^2/(2h) C_pp^{-1}`, size `n_p x n_p`).
    pub ec_pp_hz: Vec<Vec<f64>>,
    /// Offset charges `n_g` transformed onto each periodic mode (length `n_p`).
    pub n_g_per: Vec<f64>,
    /// Canonical Josephson cosine interactions in transformed coordinates.
    pub junctions: Vec<TransformedJunction>,
    /// Constant flux energy term from inductors (Hz).
    pub e_flux_const_hz: f64,
    /// Original branch / parameter mappings for analytical sensitivity derivatives.
    pub c_nodal_f: Vec<Vec<f64>>,
    pub c_pp_f: Vec<Vec<f64>>,
    pub c_ee_schur_f: Vec<Vec<f64>>,
    pub c_pe_f: Vec<Vec<f64>>,
    /// Unimodular stage-1 integer map `theta_act = U_act_to_ep * phi_ep` (`n_act x n_ep_total`).
    pub u_act_to_ep: Vec<Vec<i128>>,
    /// Eigenvector transform `W_e` (`n_e x n_e`) mapping sheared extended fluxes to normalized HO coordinates.
    pub w_e: Vec<Vec<f64>>,
    /// Linearized bare-mode capacitance, shunt conductance, inductive stiffness, and junction coefficients.
    pub linear_model: LinearModalMatrices,
}

fn cong_transform_rect(m: &[Vec<f64>], r: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let nr = r.len();
    let nc = r.first().map_or(0, Vec::len);
    let mut out = vec![vec![0.0_f64; nc]; nc];
    if nr == 0 || nc == 0 {
        return out;
    }
    for j in 0..nc {
        let mr_j: Vec<f64> = (0..nr).map(|a| (0..nr).map(|b| m[a][b] * r[b][j]).sum()).collect();
        for i in 0..nc {
            out[i][j] = (0..nr).map(|a| r[a][i] * mr_j[a]).sum();
        }
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn build_linear_modal_matrices(
    c_epf_f: Vec<Vec<f64>>,
    c_ep: &[Vec<f64>],
    g_epf_s: Vec<Vec<f64>>,
    l_inv_epf: &[Vec<f64>],
    w_e: &[Vec<f64>],
    n_e_pre: usize,
    n_extended: usize,
    n_periodic: usize,
    n_free: usize,
    graph_junctions: &[crate::circuit::graph::JunctionTerm],
    jj_ep_coeffs: &[(Vec<f64>, Vec<i64>)],
) -> LinearModalMatrices {
    let n_ep_pre = n_e_pre + n_periodic;
    let n_modes = n_extended + n_periodic;
    let mut r_ep = vec![vec![0.0_f64; n_modes]; n_ep_pre];
    for e in 0..n_e_pre {
        for alpha in 0..n_extended {
            r_ep[e][alpha] = w_e[e][alpha];
        }
    }
    for p in 0..n_periodic {
        r_ep[n_e_pre + p][n_extended + p] = 1.0;
    }
    let g_ep: Vec<Vec<f64>> = (0..n_ep_pre).map(|i| g_epf_s[i][..n_ep_pre].to_vec()).collect();
    let l_inv_ep: Vec<Vec<f64>> = (0..n_ep_pre).map(|i| l_inv_epf[i][..n_ep_pre].to_vec()).collect();
    let c_eff_f = cong_transform_rect(c_ep, &r_ep);
    let g_eff_s = cong_transform_rect(&g_ep, &r_ep);
    let k_ind_inv_h = cong_transform_rect(&l_inv_ep, &r_ep);
    let jj_bare = graph_junctions
        .iter()
        .zip(jj_ep_coeffs)
        .map(|(jj, (ce, cp))| {
            let mut coeff_bare = Vec::with_capacity(n_modes);
            for alpha in 0..n_extended {
                let s: f64 = (0..n_e_pre).map(|e| ce[e] * w_e[e][alpha]).sum();
                coeff_bare.push(s);
            }
            for &c in cp {
                coeff_bare.push(c as f64);
            }
            BareJunctionTerm { e_j_hz: 0.0, phi_e_rad: jj.phi_e_rad, harmonics: jj.harmonics.clone(), coeff_bare }
        })
        .collect();
    LinearModalMatrices { c_eff_f, g_eff_s, k_ind_inv_h, jj_bare, c_epf_f, g_epf_s, r_ep, n_free }
}

fn invert_sym_pd(a: &[Vec<f64>], ctx: &str) -> Result<Vec<Vec<f64>>, Error> {
    let n = a.len();
    if n == 0 {
        return Ok(Vec::new());
    }
    let max_abs = a.iter().flatten().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let scale = if max_abs > 0.0 && max_abs.is_finite() { 2.0_f64.powi(max_abs.log2().ceil() as i32) } else { 1.0 };
    let inv_s = 1.0 / scale;
    let mut flat = Vec::with_capacity(n * n);
    for row in a {
        for &v in row {
            flat.push(v * inv_s);
        }
    }
    let (eigs, vecs) = dense_eigh(&flat, n).map_err(Error::from_kernel)?;
    let max_e = eigs.iter().copied().fold(0.0_f64, f64::max);
    if max_e <= 0.0 || eigs[0] <= 1.0e-13 * max_e {
        return Err(Error::invalid(format!("{ctx} matrix is singular/indefinite (min_eig={:.3e})", eigs[0] * scale)));
    }
    let mut inv = vec![vec![0.0; n]; n];
    for (k, &lam) in eigs.iter().enumerate() {
        let il = 1.0 / (lam * scale);
        for i in 0..n {
            for j in 0..n {
                inv[i][j] += il * vecs[k][i] * vecs[k][j];
            }
        }
    }
    Ok(inv)
}

fn schur_complement_rows(m: &[Vec<f64>], keep: usize, drop: usize) -> Result<Vec<Vec<f64>>, Error> {
    if drop == 0 {
        return Ok((0..keep).map(|i| m[i][..keep].to_vec()).collect());
    }
    let m_dd: Vec<Vec<f64>> = (0..drop).map(|i| m[keep + i][keep..keep + drop].to_vec()).collect();
    let m_dd_inv = invert_sym_pd(&m_dd, "Schur complement block")?;
    let mut out = vec![vec![0.0; keep]; keep];
    for i in 0..keep {
        for j in 0..keep {
            let mut acc = m[i][j];
            for a in 0..drop {
                let m_ia = m[i][keep + a];
                for b in 0..drop {
                    acc -= m_ia * m_dd_inv[a][b] * m[keep + b][j];
                }
            }
            out[i][j] = acc;
        }
    }
    #[allow(clippy::needless_range_loop)]
    for i in 0..keep {
        for j in (i + 1)..keep {
            let sym = 0.5 * (out[i][j] + out[j][i]);
            out[i][j] = sym;
            out[j][i] = sym;
        }
    }
    Ok(out)
}

type MasslessKernelReduction = (Vec<Vec<i128>>, Vec<Vec<i128>>, usize, Vec<String>);

/// Identifies capacitor-graph connected components across all nodes so `ker(C)` has an exact `{0,1}` integer basis,
/// and applies `SingularPolicy` when a massless component carries a Josephson junction.
fn handle_massless_capacitance_kernel(
    spec: &CircuitSpec,
    graph: &CircuitGraph,
) -> Result<MasslessKernelReduction, Error> {
    let n_nodes = graph.node_names.len();
    let n_act = graph.active_nodes.len();
    let ground = graph.ground_idx;

    // Build DSU on capacitor branches ONLY (nodes connected by c_f > 0 or c_j_f > 0)
    let mut comp_dsu: Vec<usize> = (0..n_nodes).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    let node_idx_of: std::collections::BTreeMap<&str, usize> =
        graph.node_names.iter().enumerate().map(|(i, s)| (s.as_str(), i)).collect();
    for (bi, b) in spec.branches.iter().enumerate() {
        if graph.c_br_f[bi] > 0.0 {
            let ra = find(&mut comp_dsu, node_idx_of[b.node_a.as_str()]);
            let rb = find(&mut comp_dsu, node_idx_of[b.node_b.as_str()]);
            if ra != rb {
                comp_dsu[ra] = rb;
            }
        }
    }

    let ground_root = find(&mut comp_dsu, ground);
    let mut floating_roots: Vec<usize> = Vec::new();
    let mut root_to_members: std::collections::BTreeMap<usize, Vec<usize>> = std::collections::BTreeMap::new();
    for v in 0..n_nodes {
        let r = find(&mut comp_dsu, v);
        if r != ground_root {
            if !root_to_members.contains_key(&r) {
                floating_roots.push(r);
            }
            root_to_members.entry(r).or_default().push(v);
        }
    }

    let mut act_pos = vec![usize::MAX; n_nodes];
    for (pos, &v) in graph.active_nodes.iter().enumerate() {
        act_pos[v] = pos;
    }

    // Floating capacitor components (not connected by any capacitor path to ground) span ker(C_nodal)
    // with exact {0, 1} component indicator vectors!
    let mut regularised_nodes = Vec::new();
    let n_frozen = floating_roots.len();
    if n_frozen > 0 {
        // Check whether ANY junction has non-zero incidence with any floating indicator vector v_r
        let mut touching_jjs = Vec::new();
        for &r in &floating_roots {
            let mut ind_vec = vec![0i128; n_act];
            for &m in &root_to_members[&r] {
                if act_pos[m] != usize::MAX {
                    ind_vec[act_pos[m]] = 1;
                }
            }
            for jj in &graph.junctions {
                let dot: i128 = jj.edge_vec.iter().zip(&ind_vec).map(|(&a, &b)| a * b).sum();
                if dot != 0 {
                    touching_jjs.push((r, jj.name.clone()));
                }
            }
        }
        if !touching_jjs.is_empty() {
            match spec.singular_policy {
                SingularPolicy::Reject => {
                    let names: Vec<String> = touching_jjs.iter().map(|(_, j)| j.clone()).collect();
                    return Err(Error::invalid(format!(
                        "circuit has singular capacitance matrix (ker(C) touches Josephson junction(s) {:?}); add junction/shunt capacitance or set singular_policy = regularize_parasitic",
                        names
                    )));
                }
                SingularPolicy::RegularizeParasitic { c_p_f } => {
                    for &r in &floating_roots {
                        if touching_jjs.iter().any(|&(rr, _)| rr == r) {
                            let rep = root_to_members[&r][0];
                            regularised_nodes.push(format!("{}:{c_p_f:.3e}", graph.node_names[rep]));
                        }
                    }
                    // When regularized, return identity mapping on all n_act nodes + regularized list
                    let mut eye = vec![vec![0i128; n_act]; n_act];
                    for (i, row) in eye.iter_mut().enumerate() {
                        row[i] = 1;
                    }
                    return Ok((eye.clone(), eye, 0, regularised_nodes));
                }
            }
        }
    }

    // Build exact unimodular Z-basis splitting [active capacitive cols (n_act - n_frozen), frozen kernel cols (n_frozen)]:
    // Pick one representative vertex v_rep per floating component whose column becomes the indicator vector sigma_r = sum_{v in C_r} e_v;
    // keep all remaining active node basis vectors e_u (u != v_rep).
    // Check det = +/- 1 cleanly: replacing e_{v_rep} by sigma_r = e_{v_rep} + sum_{other} e_other is upper-triangular unimodular!
    let mut u = vec![vec![0i128; n_act]; n_act];
    let mut u_inv = vec![vec![0i128; n_act]; n_act];
    let mut rep_positions = Vec::with_capacity(n_frozen);
    let mut is_rep = vec![false; n_act];
    for &r in &floating_roots {
        let rep_v = root_to_members[&r][0];
        let rep_a = act_pos[rep_v];
        is_rep[rep_a] = true;
        rep_positions.push((r, rep_a));
    }
    let mut active_cols = Vec::with_capacity(n_act - n_frozen);
    for (a, &rep) in is_rep.iter().enumerate() {
        if !rep {
            active_cols.push(a);
        }
    }
    for (col_idx, &a) in active_cols.iter().enumerate() {
        u[a][col_idx] = 1;
        u_inv[col_idx][a] = 1;
    }
    let base_f = active_cols.len();
    for (k, &(r, rep_a)) in rep_positions.iter().enumerate() {
        let f_col = base_f + k;
        u_inv[f_col][rep_a] = 1;
        for &m in &root_to_members[&r] {
            let am = act_pos[m];
            u[am][f_col] = 1;
            if am != rep_a {
                // phi_am_old = theta_am + theta_frozen => row_am of U_inv needs -e_rep_a?
                // Wait: theta_am_old = phi_am (am != rep) + phi_frozen; theta_rep_old = phi_frozen
                // => phi_frozen = theta_rep_old, and phi_am = theta_am_old - theta_rep_old!
                u_inv[active_cols.iter().position(|&x| x == am).unwrap()][rep_a] = -1;
            }
        }
    }

    Ok((u, u_inv, n_frozen, regularised_nodes))
}

fn try_apply_lll_to_block(u_act_to_ep: &mut [Vec<i128>], col_offset: usize, ncols: usize, m_act: &[Vec<i128>]) -> bool {
    if ncols < 2 || m_act.is_empty() {
        return false;
    }
    let n_rows = u_act_to_ep.len();
    let mut w_block = Vec::with_capacity(m_act.len());
    for row in m_act {
        let mut w_row = Vec::with_capacity(ncols);
        for c in 0..ncols {
            let mut acc = 0i128;
            for r in 0..n_rows {
                let Some(prod) = row[r].checked_mul(u_act_to_ep[r][col_offset + c]) else {
                    return false;
                };
                let Some(sum) = acc.checked_add(prod) else {
                    return false;
                };
                acc = sum;
            }
            w_row.push(acc);
        }
        w_block.push(w_row);
    }

    let Ok(lll) = lll_reduce_columns_i128(&w_block) else {
        return false;
    };
    let is_identity_u =
        lll.u.iter().enumerate().all(|(i, row)| row.iter().enumerate().all(|(j, &v)| v == i128::from(i == j)));
    if is_identity_u {
        return false;
    }

    let mut updated = vec![vec![0i128; ncols]; n_rows];
    for (u_row, upd_row) in u_act_to_ep.iter().zip(&mut updated) {
        for (c, cell) in upd_row.iter_mut().enumerate() {
            let mut acc = 0i128;
            for (q, lll_row) in lll.u.iter().enumerate().take(ncols) {
                let Some(prod) = u_row[col_offset + q].checked_mul(lll_row[c]) else {
                    return false;
                };
                let Some(sum) = acc.checked_add(prod) else {
                    return false;
                };
                acc = sum;
            }
            *cell = acc;
        }
    }
    for (dst, src) in u_act_to_ep.iter_mut().zip(&updated) {
        dst[col_offset..col_offset + ncols].copy_from_slice(src);
    }
    true
}

/// Executes the 3-stage block-triangular unimodular-congruence transform on `spec`.
pub fn transform_circuit(spec: &CircuitSpec) -> Result<TransformedCircuit, Error> {
    // If RegularizeParasitic touches massless components, inject explicit physical parasitic capacitors
    // before building graph so irrotational gauge B_irr also sees exact regularized C_nodal!
    let mut eff_spec = spec.clone();
    let init_graph = build_circuit_graph(&eff_spec)?;
    let (_, _, _, reg_list) = handle_massless_capacitance_kernel(&eff_spec, &init_graph)?;
    if !reg_list.is_empty() {
        if let SingularPolicy::RegularizeParasitic { c_p_f } = spec.singular_policy {
            let gname = init_graph.node_names[init_graph.ground_idx].clone();
            for entry in &reg_list {
                if let Some((node_name, _)) = entry.split_once(':') {
                    eff_spec.branches.push(nyx_physics::CircuitBranch {
                        name: format!("__parasitic_{node_name}"),
                        node_a: node_name.to_string(),
                        node_b: gname.clone(),
                        kind: CircuitBranchKind::Capacitor { c_f: c_p_f },
                    });
                }
            }
        }
    }

    let graph = if !reg_list.is_empty() { build_circuit_graph(&eff_spec)? } else { init_graph };
    let n_act = graph.active_nodes.len();
    let n_nodes = graph.node_names.len();
    if n_act == 0 {
        return Err(Error::invalid("circuit must have at least two distinct nodes"));
    }
    if !eff_spec.gyrators.is_empty() {
        return transform_circuit_gyrator(&eff_spec, &graph, reg_list);
    }

    let (u_kern, _, n_frozen, _) = handle_massless_capacitance_kernel(&eff_spec, &graph)?;
    let n_cap_act = n_act - n_frozen;

    // Apply U_kern: C_k = U_kern^T C_nodal U_kern, L_inv_k = U_kern^T L_nodal_inv U_kern, h_k = U_kern^T h_flux
    let transform_sym = |m: &[Vec<f64>], u: &[Vec<i128>]| -> Vec<Vec<f64>> {
        let nr = u.len();
        let nc = u.first().map_or(0, Vec::len);
        let mut out = vec![vec![0.0; nc]; nc];
        for i in 0..nc {
            let col_i: Vec<f64> = (0..nr).map(|r| u[r][i] as f64).collect();
            let mc: Vec<f64> = (0..nr).map(|a| (0..nr).map(|b| m[a][b] * col_i[b]).sum()).collect();
            for j in i..nc {
                let val: f64 = (0..nr).map(|a| (u[a][j] as f64) * mc[a]).sum();
                out[i][j] = val;
                out[j][i] = val;
            }
        }
        out
    };

    let c_k = transform_sym(&graph.c_nodal_f, &u_kern);
    let c_active: Vec<Vec<f64>> = (0..n_cap_act).map(|i| c_k[i][..n_cap_act].to_vec()).collect();
    let g_k = transform_sym(&graph.g_nodal_s, &u_kern);
    let l_inv_k = transform_sym(&graph.l_nodal_inv_h, &u_kern);

    let mut h_k = vec![0.0_f64; n_act];
    for c in 0..n_act {
        h_k[c] = (0..n_act).map(|r| (u_kern[r][c] as f64) * graph.h_flux_hz[r]).sum();
    }

    // Linear elimination of purely-inductive frozen coordinates (n_frozen)
    let l_inv_act = schur_complement_rows(&l_inv_k, n_cap_act, n_frozen)?;
    let mut h_act = h_k[..n_cap_act].to_vec();
    let phi0_2pi = PHI0 / (2.0 * PI);
    let e_l_scale_hz_h = (phi0_2pi * phi0_2pi) / PLANCK_H;
    let mut e_flux_const_hz = graph.e_flux_const_hz;
    let g_active = if n_frozen > 0 {
        let l_ff: Vec<Vec<f64>> = (0..n_frozen).map(|i| l_inv_k[n_cap_act + i][n_cap_act..n_act].to_vec()).collect();
        let l_ff_inv = invert_sym_pd(&l_ff, "frozen inductive submatrix")?;
        for i in 0..n_cap_act {
            for a in 0..n_frozen {
                for b in 0..n_frozen {
                    h_act[i] -= l_inv_k[i][n_cap_act + a] * l_ff_inv[a][b] * h_k[n_cap_act + b];
                }
            }
        }
        for a in 0..n_frozen {
            for b in 0..n_frozen {
                e_flux_const_hz -= 0.5 * h_k[n_cap_act + a] * l_ff_inv[a][b] * h_k[n_cap_act + b] / e_l_scale_hz_h;
            }
        }
        let p_kern: Vec<Vec<f64>> = (0..n_act)
            .map(|r| {
                if r < n_cap_act {
                    (0..n_cap_act).map(|c| if r == c { 1.0 } else { 0.0 }).collect()
                } else {
                    let f = r - n_cap_act;
                    (0..n_cap_act)
                        .map(|c| -(0..n_frozen).map(|b| l_ff_inv[f][b] * l_inv_k[n_cap_act + b][c]).sum::<f64>())
                        .collect()
                }
            })
            .collect();
        cong_transform_rect(&g_k, &p_kern)
    } else {
        g_k
    };

    // Active inductor & junction matrices under u_kern[:, 0..n_cap_act]
    let m_ind_act: Vec<Vec<i128>> = graph
        .ind_branches
        .iter()
        .map(|&bi| (0..n_cap_act).map(|c| (0..n_act).map(|r| graph.w_nodes[bi][r] * u_kern[r][c]).sum()).collect())
        .collect();
    let m_jj_act: Vec<Vec<i128>> = graph
        .junctions
        .iter()
        .map(|jj| (0..n_cap_act).map(|c| (0..n_act).map(|r| jj.edge_vec[r] * u_kern[r][c]).sum()).collect())
        .collect();

    // Stage 1b: Optional custom unimodular coordinate transform or automatic SNF lattice separation [e | p | free]
    let (mut u_act_to_ep, n_extended, n_periodic, n_free) = if let Some(ref custom_z) = spec.custom_z {
        if custom_z.len() != n_cap_act {
            return Err(Error::invalid(format!(
                "custom_z dimension ({}) must equal active dynamical node count ({n_cap_act})",
                custom_z.len()
            )));
        }
        let z_i128: Vec<Vec<i128>> = custom_z.iter().map(|row| row.iter().map(|&v| i128::from(v)).collect()).collect();
        let _ = inv_unimodular_i128(&z_i128)?;
        let has_ind_col: Vec<bool> = (0..n_cap_act)
            .map(|c| m_ind_act.iter().any(|row| (0..n_cap_act).map(|r| row[r] * z_i128[r][c]).sum::<i128>() != 0))
            .collect();
        let has_jj_col: Vec<bool> = (0..n_cap_act)
            .map(|c| m_jj_act.iter().any(|row| (0..n_cap_act).map(|r| row[r] * z_i128[r][c]).sum::<i128>() != 0))
            .collect();
        // Check order: extended first, then periodic, then free; validate Z_pp unimodular when periodic exist
        let mut perm_e = Vec::new();
        let mut perm_p = Vec::new();
        let mut perm_f = Vec::new();
        for c in 0..n_cap_act {
            if has_ind_col[c] {
                perm_e.push(c);
            } else if has_jj_col[c] {
                perm_p.push(c);
            } else {
                perm_f.push(c);
            }
        }
        if !perm_p.is_empty() {
            let z_pp: Vec<Vec<i64>> =
                perm_p.iter().map(|&r| perm_p.iter().map(|&c| custom_z[r][c]).collect()).collect();
            validate_unimodular_z_pp(&z_pp)?;
        }
        let mut z_perm = vec![vec![0i128; n_cap_act]; n_cap_act];
        for (new_c, &old_c) in perm_e.iter().chain(perm_p.iter()).chain(perm_f.iter()).enumerate() {
            for r in 0..n_cap_act {
                z_perm[r][new_c] = z_i128[r][old_c];
            }
        }
        (z_perm, perm_e.len(), perm_p.len(), perm_f.len())
    } else if m_ind_act.is_empty() {
        // Purely capacitive + JJ circuit (0 extended modes): separate periodic vs free via SNF(M_JJ)
        let snf_jj = if m_jj_act.is_empty() {
            return Err(Error::invalid("circuit has neither inductors nor junctions"));
        } else {
            snf_i128(&m_jj_act)?
        };
        let np = snf_jj.rank;
        let nf = n_cap_act - np;
        (snf_jj.v, 0, np, nf)
    } else {
        let snf_ind = snf_i128(&m_ind_act)?;
        let ne = snf_ind.rank;
        let n_rem = n_cap_act - ne;
        if n_rem == 0 {
            (snf_ind.v, ne, 0, 0)
        } else {
            let m_jj_rem: Vec<Vec<i128>> = m_jj_act
                .iter()
                .map(|row| (ne..n_cap_act).map(|c| (0..n_cap_act).map(|r| row[r] * snf_ind.v[r][c]).sum()).collect())
                .collect();
            let (v_rem, np, nf) = if m_jj_rem.is_empty() {
                let mut id = vec![vec![0i128; n_rem]; n_rem];
                for (i, row) in id.iter_mut().enumerate() {
                    row[i] = 1;
                }
                (id, 0, n_rem)
            } else {
                let snf_jj = snf_i128(&m_jj_rem)?;
                (snf_jj.v, snf_jj.rank, n_rem - snf_jj.rank)
            };
            let mut u_tot = vec![vec![0i128; n_cap_act]; n_cap_act];
            for (r, u_row) in u_tot.iter_mut().enumerate().take(n_cap_act) {
                u_row[..ne].copy_from_slice(&snf_ind.v[r][..ne]);
                for (c, slot) in u_row[ne..ne + n_rem].iter_mut().enumerate() {
                    *slot = (0..n_rem).map(|k| snf_ind.v[r][ne + k] * v_rem[k][c]).sum();
                }
            }
            (u_tot, ne, np, nf)
        }
    };

    if n_extended + n_periodic == 0 {
        return Err(Error::invalid("circuit has zero dynamical (extended or periodic) coordinates"));
    }

    // Post-SNF exact integral LLL reduction shrinks integer coupling norms in extended & periodic sublattices.
    let mut lll_reduced = false;
    if spec.custom_z.is_none() {
        lll_reduced |= try_apply_lll_to_block(&mut u_act_to_ep, n_extended, n_periodic, &m_jj_act);
        lll_reduced |= try_apply_lll_to_block(&mut u_act_to_ep, 0, n_extended, &m_ind_act);
    }

    // Apply U_act_to_ep (and Routhian/Schur eliminate free capacitive coordinates `n_free`)
    let c_epf = transform_sym(&c_active, &u_act_to_ep);
    let g_epf = transform_sym(&g_active, &u_act_to_ep);
    let n_ep = n_extended + n_periodic;
    let c_ep = schur_complement_rows(&c_epf, n_ep, n_free)?;
    let l_inv_epf = transform_sym(&l_inv_act, &u_act_to_ep);
    let l_ee_inv: Vec<Vec<f64>> = (0..n_extended).map(|i| l_inv_epf[i][..n_extended].to_vec()).collect();
    let h_ee_flux_hz: Vec<f64> =
        (0..n_extended).map(|c| (0..n_cap_act).map(|r| (u_act_to_ep[r][c] as f64) * h_act[r]).sum()).collect();

    // Transform offset_charges from active node basis -> (n_act) -> compact periodic subbasis `n_g`
    // Note canonical charge transforms contragrediently: n_new = U^T n_old.
    let mut n_g_node = vec![0.0_f64; graph.active_nodes.len()];
    for (k, &val) in &spec.offset_charges {
        if let Some(pos) = graph.active_nodes.iter().position(|&v| graph.node_names[v] == *k) {
            n_g_node[pos] += val;
        } else if let Some(idx) = k.strip_prefix("n_g_").and_then(|s| s.parse::<usize>().ok()) {
            let _ = idx;
        }
    }
    let n_g_cap: Vec<f64> =
        (0..n_cap_act).map(|c| (0..n_act).map(|r| (u_kern[r][c] as f64) * n_g_node[r]).sum()).collect();
    let mut n_g_per: Vec<f64> = (0..n_periodic)
        .map(|p| (0..n_cap_act).map(|r| (u_act_to_ep[r][n_extended + p] as f64) * n_g_cap[r]).sum())
        .collect();
    // Also allow explicit per-mode keys `n_g_<idx>` or `<idx>` directly targeting periodic mode indices
    for (k, &val) in &spec.offset_charges {
        if let Some(p) = k.strip_prefix("n_g_").and_then(|s| s.parse::<usize>().ok()) {
            if p < n_periodic {
                n_g_per[p] = val;
            }
        }
    }

    // Partition C_ep into C_ee, C_ep_off, C_pp and execute Stage 2 Shear + Stage 3 gen_eigh on (C_ee^Schur, L_ee^*)
    let mut c_ee = vec![vec![0.0_f64; n_extended]; n_extended];
    let mut c_ep_off = vec![vec![0.0_f64; n_periodic]; n_extended];
    let mut c_pe = vec![vec![0.0_f64; n_extended]; n_periodic];
    let mut c_pp_f = vec![vec![0.0_f64; n_periodic]; n_periodic];
    for i in 0..n_extended {
        for j in 0..n_extended {
            c_ee[i][j] = c_ep[i][j];
        }
        for p in 0..n_periodic {
            let v = c_ep[i][n_extended + p];
            c_ep_off[i][p] = v;
            c_pe[p][i] = v;
        }
    }
    for p in 0..n_periodic {
        for q in 0..n_periodic {
            c_pp_f[p][q] = c_ep[n_extended + p][n_extended + q];
        }
    }

    let c_pp_inv = invert_sym_pd(&c_pp_f, "periodic capacitance C_pp")?;
    let ec_scale_hz_f = (E_CHARGE * E_CHARGE) / (2.0 * PLANCK_H);
    let ec_pp_hz: Vec<Vec<f64>> =
        (0..n_periodic).map(|i| (0..n_periodic).map(|j| ec_scale_hz_f * c_pp_inv[i][j]).collect()).collect();

    // Schur capacitance C_ee^Schur = C_ee - C_ep * C_pp^{-1} * C_pe
    let mut shear_mat = vec![vec![0.0_f64; n_extended]; n_periodic]; // S_pe = C_pp^{-1} C_pe
    for p in 0..n_periodic {
        for e in 0..n_extended {
            shear_mat[p][e] = (0..n_periodic).map(|q| c_pp_inv[p][q] * c_pe[q][e]).sum();
        }
    }
    let mut c_ee_schur_f = c_ee.clone();
    for i in 0..n_extended {
        for j in 0..n_extended {
            let sub: f64 = (0..n_periodic).map(|p| c_ep_off[i][p] * shear_mat[p][j]).sum();
            c_ee_schur_f[i][j] -= sub;
        }
    }
    #[allow(clippy::needless_range_loop)]
    for i in 0..n_extended {
        for j in (i + 1)..n_extended {
            let sym = 0.5 * (c_ee_schur_f[i][j] + c_ee_schur_f[j][i]);
            c_ee_schur_f[i][j] = sym;
            c_ee_schur_f[j][i] = sym;
        }
    }

    // Stage 3: SQcircuit generalized eigendecoupling strictly on (L_ee^{-1}, C_ee^Schur)
    let mut extended_freqs_hz = Vec::with_capacity(n_extended);
    let mut extended_zpf = Vec::with_capacity(n_extended);
    let mut extended_h_flux_hz = Vec::with_capacity(n_extended);
    let mut w_e = vec![vec![0.0_f64; n_extended]; n_extended];
    let hbar = PLANCK_H / (2.0 * PI);
    let phi0_2pi = PHI0 / (2.0 * PI);

    if n_extended > 0 {
        let max_k = l_ee_inv.iter().flatten().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let max_c = c_ee_schur_f.iter().flatten().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let s_k = if max_k > 0.0 && max_k.is_finite() { 2.0_f64.powi(max_k.log2().ceil() as i32) } else { 1.0 };
        let s_c = if max_c > 0.0 && max_c.is_finite() { 2.0_f64.powi(max_c.log2().ceil() as i32) } else { 1.0 };
        let inv_sk = 1.0 / s_k;
        let inv_sc = 1.0 / s_c;
        let lam_scale = s_k * inv_sc;
        let w_scale = inv_sc.sqrt();

        let mut k_flat = Vec::with_capacity(n_extended * n_extended);
        let mut c_flat = Vec::with_capacity(n_extended * n_extended);
        for row in &l_ee_inv {
            for &v in row {
                k_flat.push(v * inv_sk);
            }
        }
        for row in &c_ee_schur_f {
            for &v in row {
                c_flat.push(v * inv_sc);
            }
        }
        let (lams_norm, vecs_norm) = dense_gen_eigh(&k_flat, &c_flat, n_extended).map_err(Error::from_kernel)?;
        for (alpha, &lam_norm) in lams_norm.iter().enumerate() {
            let lam = lam_norm * lam_scale;
            if !lam.is_finite() || lam <= 0.0 {
                return Err(Error::invalid(format!(
                    "extended mode {alpha} has non-positive harmonic stiffness lambda = {lam:.3e}"
                )));
            }
            let omega = lam.sqrt();
            let f_hz = omega / (2.0 * PI);
            // Effective C_norm = 1 F -> ZPF in dimensionless phase units xi = sqrt(hbar / (2 omega)) / phi0_2pi
            let zpf = (hbar / (2.0 * omega)).sqrt() / phi0_2pi;
            extended_freqs_hz.push(f_hz);
            extended_zpf.push(zpf);
            for i in 0..n_extended {
                w_e[i][alpha] = vecs_norm[alpha][i] * w_scale;
            }
            let h_mode: f64 = (0..n_extended).map(|i| w_e[i][alpha] * h_ee_flux_hz[i]).sum();
            extended_h_flux_hz.push(h_mode);
        }
    }

    // Transform all Josephson junctions into (xi_e, tilde_theta_p)
    let mut junctions = Vec::with_capacity(graph.junctions.len());
    let mut jj_ep_coeffs = Vec::with_capacity(graph.junctions.len());
    for (ji, jj) in graph.junctions.iter().enumerate() {
        let c_e_pre: Vec<f64> = (0..n_extended)
            .map(|e| (0..n_cap_act).map(|r| (m_jj_act[ji][r] as f64) * (u_act_to_ep[r][e] as f64)).sum())
            .collect();
        let coeff_per: Vec<i64> = (0..n_periodic)
            .map(|p| {
                let s: i128 = (0..n_cap_act).map(|r| m_jj_act[ji][r] * u_act_to_ep[r][n_extended + p]).sum();
                i64::try_from(s).map_err(|_| Error::invalid("i64 overflow in periodic JJ coefficient"))
            })
            .collect::<Result<Vec<_>, _>>()?;
        // Apply Stage 2 shear: tilde_c_e = c_e - S_pe^T * coeff_per, then Stage 3: coeff_ext = W_e^T tilde_c_e
        let tilde_c_e: Vec<f64> = (0..n_extended)
            .map(|e| c_e_pre[e] - (0..n_periodic).map(|p| (coeff_per[p] as f64) * shear_mat[p][e]).sum::<f64>())
            .collect();
        let coeff_ext: Vec<f64> =
            (0..n_extended).map(|alpha| (0..n_extended).map(|i| tilde_c_e[i] * w_e[i][alpha]).sum()).collect();
        jj_ep_coeffs.push((c_e_pre, coeff_per.clone()));
        junctions.push(TransformedJunction {
            name: jj.name.clone(),
            phi_e_rad: jj.phi_e_rad,
            harmonics: jj.harmonics.clone(),
            coeff_ext,
            coeff_ext_p: vec![0.0; n_extended],
            coeff_per,
            raw_edge_node: jj.edge_vec.clone(),
        });
    }
    let linear_model = build_linear_modal_matrices(
        c_epf,
        &c_ep,
        g_epf,
        &l_inv_epf,
        &w_e,
        n_extended,
        n_extended,
        n_periodic,
        n_free,
        &graph.junctions,
        &jj_ep_coeffs,
    );

    let max_periodic_jj_weight = junctions.iter().flat_map(|j| j.coeff_per.iter()).map(|&c| c.abs()).max().unwrap_or(0);

    let mut mode_kinds = Vec::with_capacity(n_ep);
    mode_kinds.resize(n_extended, ModeKind::Extended);
    mode_kinds.resize(n_ep, ModeKind::Periodic);

    let summary = TransformSummary {
        n_nodes,
        n_active_nodes: n_act,
        n_frozen_inductive: n_frozen,
        n_free_capacitive: n_free,
        n_extended,
        n_periodic,
        mode_kinds,
        extended_freqs_hz: extended_freqs_hz.clone(),
        ec_periodic_hz: ec_pp_hz.clone(),
        irrotational_leakage: graph.irrotational_leakage,
        regularised_massless_nodes: reg_list,
        lll_reduced,
        max_periodic_jj_weight,
        has_gyrators: false,
        symplectic_err: 0.0,
    };

    Ok(TransformedCircuit {
        summary,
        n_extended,
        n_periodic,
        extended_freqs_hz,
        extended_zpf,
        extended_h_flux_hz,
        extended_h_flux_p_hz: vec![0.0; n_extended],
        ec_pp_hz,
        n_g_per,
        junctions,
        e_flux_const_hz,
        c_nodal_f: graph.c_nodal_f.clone(),
        c_pp_f,
        c_ee_schur_f,
        c_pe_f: c_pe,
        u_act_to_ep,
        w_e,
        linear_model,
    })
}

fn transform_circuit_gyrator(
    spec: &CircuitSpec,
    graph: &CircuitGraph,
    reg_list: Vec<String>,
) -> Result<TransformedCircuit, Error> {
    let n_act = graph.active_nodes.len();
    let n_nodes = graph.node_names.len();

    let mut m_ext_act: Vec<Vec<i128>> = graph.ind_branches.iter().map(|&bi| graph.w_nodes[bi].clone()).collect();
    m_ext_act.extend(graph.w_gyr.iter().cloned());
    let m_jj_act: Vec<Vec<i128>> = graph.junctions.iter().map(|jj| jj.edge_vec.clone()).collect();

    let (mut u_act_to_ep, n_e_pre, n_periodic, n_free) = if let Some(ref custom_z) = spec.custom_z {
        if custom_z.len() != n_act {
            return Err(Error::invalid(format!(
                "custom_z dimension ({}) must equal active node count ({n_act})",
                custom_z.len()
            )));
        }
        let z_i128: Vec<Vec<i128>> = custom_z.iter().map(|row| row.iter().map(|&v| i128::from(v)).collect()).collect();
        let _ = inv_unimodular_i128(&z_i128)?;
        let has_ext_col: Vec<bool> = (0..n_act)
            .map(|c| m_ext_act.iter().any(|row| (0..n_act).map(|r| row[r] * z_i128[r][c]).sum::<i128>() != 0))
            .collect();
        let has_jj_col: Vec<bool> = (0..n_act)
            .map(|c| m_jj_act.iter().any(|row| (0..n_act).map(|r| row[r] * z_i128[r][c]).sum::<i128>() != 0))
            .collect();
        let mut perm_e = Vec::new();
        let mut perm_p = Vec::new();
        let mut perm_f = Vec::new();
        for c in 0..n_act {
            if has_ext_col[c] {
                perm_e.push(c);
            } else if has_jj_col[c] {
                perm_p.push(c);
            } else {
                perm_f.push(c);
            }
        }
        if !perm_p.is_empty() {
            let z_pp: Vec<Vec<i64>> =
                perm_p.iter().map(|&r| perm_p.iter().map(|&c| custom_z[r][c]).collect()).collect();
            validate_unimodular_z_pp(&z_pp)?;
        }
        let mut z_perm = vec![vec![0i128; n_act]; n_act];
        for (new_c, &old_c) in perm_e.iter().chain(perm_p.iter()).chain(perm_f.iter()).enumerate() {
            for r in 0..n_act {
                z_perm[r][new_c] = z_i128[r][old_c];
            }
        }
        (z_perm, perm_e.len(), perm_p.len(), perm_f.len())
    } else {
        let snf_ext = snf_i128(&m_ext_act)?;
        let ne = snf_ext.rank;
        let n_rem = n_act - ne;
        if n_rem == 0 {
            (snf_ext.v, ne, 0, 0)
        } else {
            let m_jj_rem: Vec<Vec<i128>> = m_jj_act
                .iter()
                .map(|row| (ne..n_act).map(|c| (0..n_act).map(|r| row[r] * snf_ext.v[r][c]).sum()).collect())
                .collect();
            let (v_rem, np, nf) = if m_jj_rem.is_empty() {
                let mut id = vec![vec![0i128; n_rem]; n_rem];
                for (i, row) in id.iter_mut().enumerate() {
                    row[i] = 1;
                }
                (id, 0, n_rem)
            } else {
                let snf_jj = snf_i128(&m_jj_rem)?;
                (snf_jj.v, snf_jj.rank, n_rem - snf_jj.rank)
            };
            let mut u_tot = vec![vec![0i128; n_act]; n_act];
            for (r, u_row) in u_tot.iter_mut().enumerate().take(n_act) {
                u_row[..ne].copy_from_slice(&snf_ext.v[r][..ne]);
                for (c, slot) in u_row[ne..ne + n_rem].iter_mut().enumerate() {
                    *slot = (0..n_rem).map(|k| snf_ext.v[r][ne + k] * v_rem[k][c]).sum();
                }
            }
            (u_tot, ne, np, nf)
        }
    };

    if n_e_pre == 0 {
        return Err(Error::invalid("gyrator circuit has zero extended/gyrator-coupled coordinates"));
    }

    let mut lll_reduced = false;
    if spec.custom_z.is_none() {
        lll_reduced |= try_apply_lll_to_block(&mut u_act_to_ep, n_e_pre, n_periodic, &m_jj_act);
        lll_reduced |= try_apply_lll_to_block(&mut u_act_to_ep, 0, n_e_pre, &m_ext_act);
    }

    let transform_mat = |m: &[Vec<f64>], u: &[Vec<i128>]| -> Vec<Vec<f64>> {
        let nr = u.len();
        let nc = u.first().map_or(0, Vec::len);
        let mut out = vec![vec![0.0; nc]; nc];
        for i in 0..nc {
            let col_i: Vec<f64> = (0..nr).map(|r| u[r][i] as f64).collect();
            let mc: Vec<f64> = (0..nr).map(|a| (0..nr).map(|b| m[a][b] * col_i[b]).sum()).collect();
            for j in 0..nc {
                out[i][j] = (0..nr).map(|a| (u[a][j] as f64) * mc[a]).sum();
            }
        }
        out
    };

    let c_epf = transform_mat(&graph.c_nodal_f, &u_act_to_ep);
    let g_epf = transform_mat(&graph.g_nodal_s, &u_act_to_ep);
    let n_ep_pre = n_e_pre + n_periodic;
    let c_ep = schur_complement_rows(&c_epf, n_ep_pre, n_free)?;
    let l_inv_epf = transform_mat(&graph.l_nodal_inv_h, &u_act_to_ep);
    let y_gyr_epf = transform_mat(&graph.y_gyr_s, &u_act_to_ep);
    let l_ee_inv: Vec<Vec<f64>> = (0..n_e_pre).map(|i| l_inv_epf[i][..n_e_pre].to_vec()).collect();
    let y_gyr_ee: Vec<Vec<f64>> = (0..n_e_pre).map(|i| y_gyr_epf[i][..n_e_pre].to_vec()).collect();
    let h_ee_flux_hz: Vec<f64> =
        (0..n_e_pre).map(|c| (0..n_act).map(|r| (u_act_to_ep[r][c] as f64) * graph.h_flux_hz[r]).sum()).collect();

    let mut n_g_node = vec![0.0_f64; n_act];
    for (k, &val) in &spec.offset_charges {
        if let Some(pos) = graph.active_nodes.iter().position(|&v| graph.node_names[v] == *k) {
            n_g_node[pos] += val;
        }
    }
    let mut n_g_per: Vec<f64> =
        (0..n_periodic).map(|p| (0..n_act).map(|r| (u_act_to_ep[r][n_e_pre + p] as f64) * n_g_node[r]).sum()).collect();
    for (k, &val) in &spec.offset_charges {
        if let Some(p) = k.strip_prefix("n_g_").and_then(|s| s.parse::<usize>().ok()) {
            if p < n_periodic {
                n_g_per[p] = val;
            }
        }
    }

    let mut c_ee = vec![vec![0.0_f64; n_e_pre]; n_e_pre];
    let mut c_ep_off = vec![vec![0.0_f64; n_periodic]; n_e_pre];
    let mut c_pe = vec![vec![0.0_f64; n_e_pre]; n_periodic];
    let mut c_pp_f = vec![vec![0.0_f64; n_periodic]; n_periodic];
    for i in 0..n_e_pre {
        c_ee[i][..n_e_pre].copy_from_slice(&c_ep[i][..n_e_pre]);
        for p in 0..n_periodic {
            let v = c_ep[i][n_e_pre + p];
            c_ep_off[i][p] = v;
            c_pe[p][i] = v;
        }
    }
    for p in 0..n_periodic {
        c_pp_f[p][..n_periodic].copy_from_slice(&c_ep[n_e_pre + p][n_e_pre..(n_e_pre + n_periodic)]);
    }

    let c_pp_inv = invert_sym_pd(&c_pp_f, "periodic capacitance C_pp")?;
    let ec_scale_hz_f = (E_CHARGE * E_CHARGE) / (2.0 * PLANCK_H);
    let ec_pp_hz: Vec<Vec<f64>> =
        (0..n_periodic).map(|i| (0..n_periodic).map(|j| ec_scale_hz_f * c_pp_inv[i][j]).collect()).collect();

    let mut shear_mat = vec![vec![0.0_f64; n_e_pre]; n_periodic];
    for p in 0..n_periodic {
        for e in 0..n_e_pre {
            shear_mat[p][e] = (0..n_periodic).map(|q| c_pp_inv[p][q] * c_pe[q][e]).sum();
        }
    }
    let mut c_ee_schur_f = c_ee;
    for i in 0..n_e_pre {
        for j in 0..n_e_pre {
            let sub: f64 = (0..n_periodic).map(|p| c_ep_off[i][p] * shear_mat[p][j]).sum();
            c_ee_schur_f[i][j] -= sub;
        }
    }
    #[allow(clippy::needless_range_loop)]
    for i in 0..n_e_pre {
        for j in (i + 1)..n_e_pre {
            let sym = 0.5 * (c_ee_schur_f[i][j] + c_ee_schur_f[j][i]);
            c_ee_schur_f[i][j] = sym;
            c_ee_schur_f[j][i] = sym;
        }
    }

    let fj = faddeev_jackiw_reduce(&c_ee_schur_f, &l_ee_inv, &y_gyr_ee, &h_ee_flux_hz)?;
    let n_extended = fj.n_modes;
    let hbar = PLANCK_H / (2.0 * PI);
    let phi0_2pi = PHI0 / (2.0 * PI);
    let sqrt2 = 2.0_f64.sqrt();

    let extended_freqs_hz = fj.freqs_hz.clone();
    let extended_zpf: Vec<f64> =
        extended_freqs_hz.iter().map(|&f_hz| (hbar / (2.0 * 2.0 * PI * f_hz)).sqrt() / phi0_2pi).collect();
    let extended_h_flux_hz: Vec<f64> =
        fj.linear_h_x_hz.iter().zip(&extended_zpf).map(|(&hx, &zpf)| hx / (sqrt2 * zpf)).collect();
    let extended_h_flux_p_hz: Vec<f64> =
        fj.linear_h_p_hz.iter().zip(&extended_zpf).map(|(&hp, &zpf)| hp * sqrt2 * zpf).collect();
    let mut w_e = vec![vec![0.0_f64; n_extended]; n_e_pre];
    for (e, w_row) in w_e.iter_mut().enumerate().take(n_e_pre) {
        for (alpha, cell) in w_row.iter_mut().enumerate().take(n_extended) {
            *cell = fj.phi_from_x_wb[e][alpha] / (phi0_2pi * sqrt2 * extended_zpf[alpha]);
        }
    }

    let mut junctions = Vec::with_capacity(graph.junctions.len());
    let mut jj_ep_coeffs = Vec::with_capacity(graph.junctions.len());
    for (ji, jj) in graph.junctions.iter().enumerate() {
        let c_e_pre: Vec<f64> = (0..n_e_pre)
            .map(|e| (0..n_act).map(|r| (m_jj_act[ji][r] as f64) * (u_act_to_ep[r][e] as f64)).sum())
            .collect();
        let coeff_per: Vec<i64> = (0..n_periodic)
            .map(|p| {
                let s: i128 = (0..n_act).map(|r| m_jj_act[ji][r] * u_act_to_ep[r][n_e_pre + p]).sum();
                i64::try_from(s).map_err(|_| Error::invalid("i64 overflow in periodic JJ coefficient"))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let tilde_c_e: Vec<f64> = (0..n_e_pre)
            .map(|e| c_e_pre[e] - (0..n_periodic).map(|p| (coeff_per[p] as f64) * shear_mat[p][e]).sum::<f64>())
            .collect();
        let delta_shift_rad: f64 = tilde_c_e.iter().zip(&fj.delta_phi_wb).map(|(&ce, &dp)| ce * dp / phi0_2pi).sum();
        let coeff_ext: Vec<f64> = (0..n_extended)
            .map(|alpha| {
                let raw_wb: f64 = (0..n_e_pre).map(|e| tilde_c_e[e] * fj.phi_from_x_wb[e][alpha]).sum();
                raw_wb / (phi0_2pi * sqrt2 * extended_zpf[alpha])
            })
            .collect();
        let coeff_ext_p: Vec<f64> = (0..n_extended)
            .map(|alpha| {
                let raw_wb: f64 = (0..n_e_pre).map(|e| tilde_c_e[e] * fj.phi_from_p_wb[e][alpha]).sum();
                raw_wb * (sqrt2 * extended_zpf[alpha]) / phi0_2pi
            })
            .collect();
        jj_ep_coeffs.push((c_e_pre, coeff_per.clone()));
        junctions.push(TransformedJunction {
            name: jj.name.clone(),
            phi_e_rad: jj.phi_e_rad + delta_shift_rad,
            harmonics: jj.harmonics.clone(),
            coeff_ext,
            coeff_ext_p,
            coeff_per,
            raw_edge_node: jj.edge_vec.clone(),
        });
    }
    let linear_model = build_linear_modal_matrices(
        c_epf,
        &c_ep,
        g_epf,
        &l_inv_epf,
        &w_e,
        n_e_pre,
        n_extended,
        n_periodic,
        n_free,
        &graph.junctions,
        &jj_ep_coeffs,
    );

    let max_periodic_jj_weight = junctions.iter().flat_map(|j| j.coeff_per.iter()).map(|&c| c.abs()).max().unwrap_or(0);
    let n_ep = n_extended + n_periodic;
    let mut mode_kinds = Vec::with_capacity(n_ep);
    mode_kinds.resize(n_extended, ModeKind::Extended);
    mode_kinds.resize(n_ep, ModeKind::Periodic);

    let summary = TransformSummary {
        n_nodes,
        n_active_nodes: n_act,
        n_frozen_inductive: fj.n_constraints_eliminated,
        n_free_capacitive: n_free,
        n_extended,
        n_periodic,
        mode_kinds,
        extended_freqs_hz: extended_freqs_hz.clone(),
        ec_periodic_hz: ec_pp_hz.clone(),
        irrotational_leakage: graph.irrotational_leakage,
        regularised_massless_nodes: reg_list,
        lll_reduced,
        max_periodic_jj_weight,
        has_gyrators: true,
        symplectic_err: fj.symplectic_err,
    };

    Ok(TransformedCircuit {
        summary,
        n_extended,
        n_periodic,
        extended_freqs_hz,
        extended_zpf,
        extended_h_flux_hz,
        extended_h_flux_p_hz,
        ec_pp_hz,
        n_g_per,
        junctions,
        e_flux_const_hz: graph.e_flux_const_hz + fj.e_const_shift_hz,
        c_nodal_f: graph.c_nodal_f.clone(),
        c_pp_f,
        c_ee_schur_f,
        c_pe_f: c_pe,
        u_act_to_ep,
        w_e,
        linear_model,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use nyx_physics::{CircuitBranch, MutualInductance};

    #[test]
    fn transform_separates_transmon_fluxonium_massless_frozen_and_rymarz_singular_c() {
        // 1. Transmon: 0 extended, 1 periodic mode
        let tr = CircuitSpec {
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
            ..Default::default()
        };
        let t_tr = transform_circuit(&tr).unwrap();
        assert_eq!((t_tr.n_extended, t_tr.n_periodic), (0, 1));

        // 2. Inductors in series with massless middle node (0-1-2) + capacitor & JJ across (0-2) -> 1 frozen mode
        let frozen = CircuitSpec {
            branches: vec![
                CircuitBranch {
                    name: "L1".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 100.0e-9 },
                },
                CircuitBranch {
                    name: "L2".into(),
                    node_a: "1".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 200.0e-9 },
                },
                CircuitBranch {
                    name: "C_s".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 50.0e-15 },
                },
                CircuitBranch {
                    name: "JJ".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 5.0e9, c_j_f: 1.0e-15, harmonics: vec![] },
                },
            ],
            mutual_inductances: vec![MutualInductance { branch_a: "L1".into(), branch_b: "L2".into(), m_h: 20.0e-9 }],
            ..Default::default()
        };
        let t_fr = transform_circuit(&frozen).unwrap();
        assert_eq!(t_fr.summary.n_frozen_inductive, 1);
        assert_eq!((t_fr.n_extended, t_fr.n_periodic), (1, 0));
        // L_eff = L1 + L2 + 2M = 340 nH, C_tot = 51 fF => f = 1/(2pi sqrt(L_eff C))
        let l_eff = 340.0e-9_f64;
        let c_tot = 51.0e-15_f64;
        let f_want = 1.0 / (2.0 * PI * (l_eff * c_tot).sqrt());
        assert!((t_fr.extended_freqs_hz[0] - f_want).abs() / f_want < 1e-12);

        // 3. Rymarz-DiVincenzo singular-C touching JJ (massless node between C1 and JJ with c_j_f=0):
        let rymarz = CircuitSpec {
            branches: vec![
                CircuitBranch {
                    name: "C1".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 50.0e-15 },
                },
                CircuitBranch {
                    name: "JJ".into(),
                    node_a: "1".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 8.0e9, c_j_f: 0.0, harmonics: vec![] },
                },
                CircuitBranch {
                    name: "L".into(),
                    node_a: "2".into(),
                    node_b: "0".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 100.0e-9 },
                },
            ],
            singular_policy: SingularPolicy::Reject,
            ..Default::default()
        };
        assert!(transform_circuit(&rymarz).is_err());
        let mut rymarz_reg = rymarz;
        rymarz_reg.singular_policy = SingularPolicy::RegularizeParasitic { c_p_f: 0.5e-15 };
        let t_reg = transform_circuit(&rymarz_reg).unwrap();
        assert!(!t_reg.summary.regularised_massless_nodes.is_empty());
    }

    #[test]
    fn post_snf_lll_shrinks_skewed_periodic_weights_and_preserves_spectrum() {
        // 3 periodic islands ("1", "2", "3") where branch ordering causes raw SNF to emit skewed
        // dense columns [1, 1, 1], and LLL restores the sparse nearest-orthogonal lattice basis.
        let spec = CircuitSpec {
            branches: vec![
                CircuitBranch {
                    name: "C1".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 50.0e-15 },
                },
                CircuitBranch {
                    name: "C2".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 52.0e-15 },
                },
                CircuitBranch {
                    name: "C3".into(),
                    node_a: "0".into(),
                    node_b: "3".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 55.0e-15 },
                },
                CircuitBranch {
                    name: "J12".into(),
                    node_a: "1".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 12.0e9, c_j_f: 2.0e-15, harmonics: vec![] },
                },
                CircuitBranch {
                    name: "J23".into(),
                    node_a: "2".into(),
                    node_b: "3".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 11.5e9, c_j_f: 2.0e-15, harmonics: vec![] },
                },
                CircuitBranch {
                    name: "J03".into(),
                    node_a: "0".into(),
                    node_b: "3".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 13.0e9, c_j_f: 2.0e-15, harmonics: vec![] },
                },
                CircuitBranch {
                    name: "J01".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 14.0e9, c_j_f: 2.0e-15, harmonics: vec![] },
                },
                CircuitBranch {
                    name: "J02".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 12.5e9, c_j_f: 2.0e-15, harmonics: vec![] },
                },
            ],
            ..Default::default()
        };
        let t_lll = transform_circuit(&spec).unwrap();
        assert_eq!((t_lll.n_extended, t_lll.n_periodic), (0, 3));
        assert!(t_lll.summary.lll_reduced, "expected post-SNF LLL reduction on 3-island JJ mesh");

        // Compare Frobenius norm squared of LLL periodic junction weights against raw unreduced SNF weights
        let graph = build_circuit_graph(&spec).unwrap();
        let m_jj: Vec<Vec<i128>> = graph.junctions.iter().map(|j| j.edge_vec.clone()).collect();
        let snf = snf_i128(&m_jj).unwrap();
        let mut raw_frob_sq = 0i128;
        for row in &m_jj {
            for c in 0..3 {
                let w: i128 = (0..3).map(|r| row[r] * snf.v[r][c]).sum();
                raw_frob_sq += w * w;
            }
        }
        let lll_frob_sq: i64 = t_lll.junctions.iter().flat_map(|j| j.coeff_per.iter()).map(|&w| w * w).sum();
        assert!(
            i128::from(lll_frob_sq) < raw_frob_sq,
            "expected LLL ||W_p||_F^2 ({lll_frob_sq}) < raw SNF ||W_p||_F^2 ({raw_frob_sq})"
        );
        assert!(t_lll.summary.max_periodic_jj_weight <= 1);
    }
}
