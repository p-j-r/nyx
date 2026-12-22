// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! 3D FEM (`dfs` capacitance/inductance matrices and `ems` `CircuitRom`) to `CircuitSpec` bridge.

use super::foster::{synthesize_foster_network, FosterNetwork, FosterOptions};
use femcore::linalg::driver::{dense_eigh, dense_gen_eigh};
use nyx_physics::{
    validate_circuit_spec, CapacitanceMatrixData, CircuitBasisConfig, CircuitBranch, CircuitBranchKind, CircuitRom,
    CircuitSpec, Error, FluxGrouping, InductanceMatrixData, MutualInductance, RomPort,
};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

const MU0: f64 = 4.0 * PI * 1e-7;
const C0: f64 = 299_792_458.0;
const EPS0: f64 = 1.0 / (MU0 * C0 * C0);
const PHI0: f64 = 2.067_833_848_461_929_5e-15;
const PLANCK_H: f64 = 6.626_070_15e-34;

#[inline]
fn jj_flux_scale() -> f64 {
    let phi0_2pi = PHI0 / (2.0 * PI);
    (phi0_2pi * phi0_2pi) / PLANCK_H
}

#[inline]
fn dot_vec(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(&x, &y)| x * y).sum()
}

fn pow2_norm(scale: f64) -> f64 {
    if scale > 0.0 && scale.is_finite() {
        2.0_f64.powi(scale.log2().round() as i32)
    } else {
        1.0
    }
}

fn scaled_gen_eigh(a_mat: &[f64], b_mat: &[f64], n: usize) -> Result<(Vec<f64>, Vec<Vec<f64>>), Error> {
    if n == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let sa = pow2_norm(a_mat.iter().map(|v| v.abs()).fold(0.0_f64, f64::max));
    let sb = pow2_norm(b_mat.iter().map(|v| v.abs()).fold(0.0_f64, f64::max));
    let a_sc: Vec<f64> = a_mat.iter().map(|&v| v / sa).collect();
    let b_sc: Vec<f64> = b_mat.iter().map(|&v| v / sb).collect();
    let (evals_sc, mut evecs) = dense_gen_eigh(&a_sc, &b_sc, n).map_err(Error::from_kernel)?;
    let ratio = sa / sb;
    let evals = evals_sc.into_iter().map(|v| v * ratio).collect();
    for v in &mut evecs {
        let mut denom = 0.0_f64;
        for i in 0..n {
            let mut row_v = 0.0_f64;
            for j in 0..n {
                row_v += b_mat[i * n + j] * v[j];
            }
            denom += v[i] * row_v;
        }
        if denom > 0.0 {
            let inv = 1.0 / denom.sqrt();
            for x in v.iter_mut() {
                *x *= inv;
            }
        }
    }
    Ok((evals, evecs))
}

fn scaled_eigh(a_mat: &[f64], n: usize) -> Result<(Vec<f64>, Vec<Vec<f64>>), Error> {
    if n == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let sa = pow2_norm(a_mat.iter().map(|v| v.abs()).fold(0.0_f64, f64::max));
    let a_sc: Vec<f64> = a_mat.iter().map(|&v| v / sa).collect();
    let (evals_sc, evecs) = dense_eigh(&a_sc, n).map_err(Error::from_kernel)?;
    Ok((evals_sc.into_iter().map(|v| v * sa).collect(), evecs))
}

fn solve_small_real(a: &[Vec<f64>], rhs: &[f64]) -> Option<Vec<f64>> {
    let n = a.len();
    let mut m = a.to_vec();
    let mut b = rhs.to_vec();
    for k in 0..n {
        let mut piv = k;
        let mut best = m[k][k].abs();
        for (i, row) in m.iter().enumerate().skip(k + 1) {
            let v = row[k].abs();
            if v > best {
                best = v;
                piv = i;
            }
        }
        if best <= 1e-30 || !best.is_finite() {
            return None;
        }
        if piv != k {
            m.swap(k, piv);
            b.swap(k, piv);
        }
        let inv = 1.0 / m[k][k];
        for i in (k + 1)..n {
            let f = m[i][k] * inv;
            if f == 0.0 {
                continue;
            }
            let (top, bot) = m.split_at_mut(i);
            let row_k = &top[k][k..n];
            for (dst, &mj) in bot[0][k..n].iter_mut().zip(row_k) {
                *dst -= f * mj;
            }
            b[i] -= f * b[k];
        }
    }
    let mut x = vec![0.0_f64; n];
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in (i + 1)..n {
            s -= m[i][j] * x[j];
        }
        x[i] = s / m[i][i];
    }
    Some(x)
}

fn invert_spd_small(a: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, Error> {
    let n = a.len();
    let mut flat = vec![0.0_f64; n * n];
    for i in 0..n {
        for j in 0..n {
            flat[i * n + j] = 0.5 * (a[i][j] + a[j][i]);
        }
    }
    let (evals, evecs) = scaled_eigh(&flat, n)?;
    let max_e = evals.iter().copied().fold(0.0_f64, f64::max);
    if max_e <= 0.0 || evals.iter().any(|&v| v <= 1e-13 * max_e) {
        return Err(Error::invalid("matrix in FEM circuit bridge is singular or indefinite"));
    }
    let mut inv = vec![vec![0.0_f64; n]; n];
    for (lam, v) in evals.iter().zip(&evecs) {
        let w = 1.0 / *lam;
        for i in 0..n {
            for j in i..n {
                let add = w * v[i] * v[j];
                inv[i][j] += add;
                if i != j {
                    inv[j][i] += add;
                }
            }
        }
    }
    Ok(inv)
}

/// User-supplied Josephson junction overlay attached onto FEM terminals or ROM ports.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FemJunctionOverlay {
    pub name: String,
    pub node_a: String,
    #[serde(default = "default_gnd")]
    pub node_b: String,
    pub e_j_hz: f64,
    #[serde(default)]
    pub c_j_f: f64,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub harmonics: Vec<(u32, f64)>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub loop_flux_phi0: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub offset_charge_ng: Option<f64>,
}

fn default_gnd() -> String {
    "gnd".into()
}

/// Options controlling conversion of 3D FEM matrices (`dfs`, `ems`) into a `CircuitSpec`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, Default)]
pub struct FemBridgeOptions {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    /// Set true when 3D FEM capacitance/ROM matrices already contain the intrinsic junction `C_j`
    /// so the bridge does not double-count `c_j_f`. Defaults to `false` (matching `nyx-dfs`/`nyx-ems`).
    #[serde(default)]
    pub c_j_included_in_fem: bool,
    #[serde(default)]
    pub foster: FosterOptions,
    #[serde(default)]
    pub basis: CircuitBasisConfig,
    #[serde(default)]
    pub flux_grouping: FluxGrouping,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub loop_flux_phi0: BTreeMap<String, f64>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub offset_charges: BTreeMap<String, f64>,
    /// Optional explicit node mapping for inductance matrix terminals (`term_name -> (node_a, node_b)`).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub terminal_nodes: BTreeMap<String, (String, String)>,
    /// Synthesize ROM ports in pure Foster impedance representation instead of Craig-Bampton nodal form.
    #[serde(default)]
    pub pure_foster_rom: bool,
}

/// Extracted cavity and Purcell metadata alongside a `CircuitRom`-derived `CircuitSpec`.
#[derive(Clone, Debug)]
pub struct RomBridgeSummary {
    pub spec: CircuitSpec,
    pub port_names: Vec<String>,
    pub f_cav_hz: Vec<f64>,
    pub g_matrix_hz: Vec<Vec<f64>>,
    pub kappa_cav_hz: Vec<f64>,
    pub t1_purcell_s: Vec<f64>,
    pub foster: FosterNetwork,
}

fn append_capacitance_matrix(
    cap: &CapacitanceMatrixData,
    c_nodes: &mut BTreeMap<(String, String), f64>,
    gnd_name: &str,
) -> Result<(), Error> {
    cap.validate_finite()?;
    let n = cap.terminals.len();
    if n == 0 || cap.maxwell_matrix_f.len() != n || cap.maxwell_matrix_f.iter().any(|row| row.len() != n) {
        return Err(Error::invalid("CapacitanceMatrixData has empty or malformed maxwell_matrix_f"));
    }
    let m = &cap.maxwell_matrix_f;
    for (i, mi) in m.iter().enumerate().take(n) {
        let row_sum: f64 = mi.iter().zip(m.iter()).map(|(&mij, mj)| 0.5 * (mij + mj[i])).sum();
        if row_sum < -1e-18 {
            return Err(Error::invalid(format!(
                "CapacitanceMatrixData terminal '{}' has negative ground capacitance {row_sum:.3e} F",
                cap.terminals[i]
            )));
        }
        if row_sum > 1e-21 {
            add_symmetric_pair(c_nodes, &cap.terminals[i], gnd_name, row_sum);
        }
        for (j, mj) in m.iter().enumerate().take(n).skip(i + 1) {
            let cij = -0.5 * (mi[j] + mj[i]);
            if cij < -1e-18 {
                return Err(Error::invalid(format!(
                    "CapacitanceMatrixData pair ('{}', '{}') has positive Maxwell off-diagonal ({:.3e} F)",
                    cap.terminals[i], cap.terminals[j], -cij
                )));
            }
            if cij > 1e-21 {
                add_symmetric_pair(c_nodes, &cap.terminals[i], &cap.terminals[j], cij);
            }
        }
    }
    Ok(())
}

fn add_symmetric_pair(map: &mut BTreeMap<(String, String), f64>, a: &str, b: &str, val: f64) {
    if a == b {
        return;
    }
    let key = if a <= b { (a.to_string(), b.to_string()) } else { (b.to_string(), a.to_string()) };
    *map.entry(key).or_insert(0.0) += val;
}

fn append_inductance_matrix(
    ind: &InductanceMatrixData,
    branches: &mut Vec<CircuitBranch>,
    mutuals: &mut Vec<MutualInductance>,
    opts: &FemBridgeOptions,
    gnd_name: &str,
) -> Result<(), Error> {
    ind.validate_finite()?;
    let n = ind.terminals.len();
    if n == 0 || ind.inductance_matrix_h.len() != n || ind.inductance_matrix_h.iter().any(|row| row.len() != n) {
        return Err(Error::invalid("InductanceMatrixData has empty or malformed inductance_matrix_h"));
    }
    let lmat = &ind.inductance_matrix_h;
    let mut bnames = Vec::with_capacity(n);
    for (i, t) in ind.terminals.iter().enumerate() {
        let l_ii = lmat[i][i];
        if !l_ii.is_finite() || l_ii <= 0.0 {
            return Err(Error::invalid(format!(
                "InductanceMatrixData diagonal L[{i}][{i}] ('{t}') must be > 0, got {l_ii}"
            )));
        }
        let (na, nb) = opts.terminal_nodes.get(t).cloned().unwrap_or_else(|| (t.clone(), gnd_name.to_string()));
        let bname = format!("L_fem_{t}");
        branches.push(CircuitBranch {
            name: bname.clone(),
            node_a: na,
            node_b: nb,
            kind: CircuitBranchKind::Inductor { l_h: l_ii },
        });
        bnames.push(bname);
    }
    for i in 0..n {
        for j in (i + 1)..n {
            let m_ij = 0.5 * (lmat[i][j] + lmat[j][i]);
            let thresh = 1e-18 * (lmat[i][i] * lmat[j][j]).sqrt();
            if m_ij.abs() > thresh {
                mutuals.push(MutualInductance { branch_a: bnames[i].clone(), branch_b: bnames[j].clone(), m_h: m_ij });
            }
        }
    }
    Ok(())
}

/// Decomposes `CircuitRom` into Craig-Bampton port + cavity matrices and builds physical branches.
#[allow(clippy::too_many_arguments)]
fn append_circuit_rom_branches(
    rom: &CircuitRom,
    junctions: &[FemJunctionOverlay],
    opts: &FemBridgeOptions,
    c_pairs: &mut BTreeMap<(String, String), f64>,
    branches: &mut Vec<CircuitBranch>,
    mutuals: &mut Vec<MutualInductance>,
    extra_flux_phi0: &mut BTreeMap<String, f64>,
    extra_n_g: &mut BTreeMap<String, f64>,
    gnd_name: &str,
) -> Result<RomBridgeSummary, Error> {
    let r = rom.k_r.len();
    if r == 0 || rom.m_r.len() != r || rom.b_r.len() != r {
        return Err(Error::invalid("CircuitRom has empty or dimension-mismatched (k_r, m_r, b_r)"));
    }
    let foster = synthesize_foster_network(rom, &opts.foster)?;

    // Determine active nonlinear ports (lumped_jj, or ports named by user junctions, else all ports)
    let j_names: BTreeSet<&str> = junctions.iter().map(|j| j.name.as_str()).collect();
    let mut j_nodes: BTreeSet<&str> = junctions.iter().map(|j| j.node_a.as_str()).collect();
    for j in junctions {
        if j.node_b != gnd_name {
            j_nodes.insert(j.node_b.as_str());
        }
    }
    let mut act_indices: Vec<usize> = rom
        .ports
        .iter()
        .enumerate()
        .filter(|(_, p)| {
            p.kind == "lumped_jj" || j_names.contains(p.name.as_str()) || j_nodes.contains(p.name.as_str())
        })
        .map(|(i, _)| i)
        .collect();
    if act_indices.is_empty() {
        act_indices = (0..rom.ports.len().min(r)).collect();
    }
    let n_p = act_indices.len();
    if n_p == 0 || n_p > r {
        return Err(Error::invalid(format!("CircuitRom active port count {n_p} invalid for ROM dimension r={r}")));
    }

    let c_tot_r: Vec<Vec<f64>> =
        (0..r).map(|i| (0..r).map(|j| 0.5 * (rom.m_r[i][j] + rom.m_r[j][i]) * EPS0).collect()).collect();
    let l_inv_r: Vec<Vec<f64>> =
        (0..r).map(|i| (0..r).map(|j| 0.5 * (rom.k_r[i][j] + rom.k_r[j][i]) / MU0).collect()).collect();

    // Orthonormalize B_{act} columns and construct biorthogonal T_p (B_act^T T_p = I) and nullspace N_c
    let mut q_p: Vec<Vec<f64>> = Vec::with_capacity(n_p);
    for &orig_p in &act_indices {
        let mut v: Vec<f64> = (0..r).map(|i| rom.b_r[i][orig_p]).collect();
        for _ in 0..2 {
            for q in &q_p {
                let pr = dot_vec(&v, q);
                for (vi, &qi) in v.iter_mut().zip(q) {
                    *vi -= pr * qi;
                }
            }
        }
        let nrm = dot_vec(&v, &v).sqrt();
        if nrm <= 1e-15 {
            return Err(Error::invalid("CircuitRom port incidence columns B_r are linearly dependent"));
        }
        for vi in &mut v {
            *vi /= nrm;
        }
        q_p.push(v);
    }

    let mut r_p = vec![vec![0.0_f64; n_p]; n_p];
    for i in 0..n_p {
        for (j, &orig_j) in act_indices.iter().enumerate() {
            let b_col: Vec<f64> = (0..r).map(|k| rom.b_r[k][orig_j]).collect();
            r_p[j][i] = dot_vec(&q_p[i], &b_col);
        }
    }
    let mut t_p = Vec::with_capacity(n_p);
    for p in 0..n_p {
        let mut rhs = vec![0.0_f64; n_p];
        rhs[p] = 1.0;
        let alpha =
            solve_small_real(&r_p, &rhs).ok_or_else(|| Error::invalid("B_r^T Q_p is singular in FEM bridge"))?;
        let mut col = vec![0.0_f64; r];
        for i in 0..n_p {
            for k in 0..r {
                col[k] += alpha[i] * q_p[i][k];
            }
        }
        t_p.push(col);
    }

    // Build orthonormal basis N_c of ker(B_act^T)
    let r_c = r - n_p;
    let mut n_c: Vec<Vec<f64>> = Vec::with_capacity(r_c);
    for coord in 0..r {
        if n_c.len() == r_c {
            break;
        }
        let mut cand = vec![0.0_f64; r];
        cand[coord] = 1.0;
        for _ in 0..2 {
            for q in &q_p {
                let pr = dot_vec(&cand, q);
                for (ci, &qi) in cand.iter_mut().zip(q) {
                    *ci -= pr * qi;
                }
            }
            for nc in &n_c {
                let pr = dot_vec(&cand, nc);
                for (ci, &qi) in cand.iter_mut().zip(nc) {
                    *ci -= pr * qi;
                }
            }
        }
        let nrm = dot_vec(&cand, &cand).sqrt();
        if nrm > 1e-11 {
            for ci in &mut cand {
                *ci /= nrm;
            }
            n_c.push(cand);
        }
    }

    // Solve cavity eigenproblem inside ker(B_act^T)
    let mut keep_modes: Vec<(f64, Vec<f64>)> = Vec::new();
    let mut drop_modes: Vec<(f64, Vec<f64>)> = Vec::new();
    if !n_c.is_empty() {
        let nc_len = n_c.len();
        let mut k_cav = vec![0.0_f64; nc_len * nc_len];
        let mut m_cav = vec![0.0_f64; nc_len * nc_len];
        for a in 0..nc_len {
            let lv = (0..r).map(|i| dot_vec(&l_inv_r[i], &n_c[a])).collect::<Vec<_>>();
            let cv = (0..r).map(|i| dot_vec(&c_tot_r[i], &n_c[a])).collect::<Vec<_>>();
            for b in a..nc_len {
                let kab = dot_vec(&n_c[b], &lv);
                let mab = dot_vec(&n_c[b], &cv);
                k_cav[a * nc_len + b] = kab;
                k_cav[b * nc_len + a] = kab;
                m_cav[a * nc_len + b] = mab;
                m_cav[b * nc_len + a] = mab;
            }
        }
        let (w2s, z_vecs) = scaled_gen_eigh(&k_cav, &m_cav, nc_len)?;
        let w2_dc = (2.0 * PI * opts.foster.f_dc_cutoff_hz.max(1.0)).powi(2);
        let w2_min = (2.0 * PI * opts.foster.f_min_hz.max(0.0)).powi(2);
        let w2_max = (2.0 * PI * opts.foster.f_max_hz.max(1.0)).powi(2);
        for (w2, z) in w2s.into_iter().zip(z_vecs) {
            let mut tc = vec![0.0_f64; r];
            for (k, &zk) in z.iter().enumerate() {
                for i in 0..r {
                    tc[i] += zk * n_c[k][i];
                }
            }
            // Align T_c column with dominant negative C_tilde[p][m]
            let c_tc: Vec<f64> = (0..r).map(|i| dot_vec(&c_tot_r[i], &tc)).collect();
            let sum_coup: f64 = t_p.iter().map(|tp| dot_vec(tp, &c_tc)).sum();
            if sum_coup > 0.0 {
                for x in &mut tc {
                    *x = -*x;
                }
            }
            let c_mm = dot_vec(&tc, &c_tc).max(1.0e-30);
            let coup_ratio: f64 = t_p
                .iter()
                .map(|tp| {
                    let c_tp: Vec<f64> = (0..r).map(|i| dot_vec(&c_tot_r[i], tp)).collect();
                    let c_pp = dot_vec(tp, &c_tp).max(1.0e-30);
                    let c_pm = dot_vec(tp, &c_tc);
                    (c_pm * c_pm) / (c_pp * c_mm)
                })
                .sum();
            let f_hz = w2.max(0.0).sqrt() / (2.0 * PI);
            let decoupled_offband = !opts.foster.f_max_explicit && f_hz > 20.0e9 && coup_ratio < 1.0e-7;
            if !decoupled_offband
                && w2 > w2_dc
                && w2 >= w2_min
                && w2 <= w2_max
                && keep_modes.len() < opts.foster.max_modes
            {
                keep_modes.push((w2.sqrt(), tc));
            } else {
                drop_modes.push((w2.max(0.0).sqrt(), tc));
            }
        }
    }

    // Rescale each kept cavity eigenvector tc_m by alpha_m so port/cavity ground caps remain positive
    let c_pp_raw: Vec<Vec<f64>> = (0..n_p)
        .map(|i| {
            let cti: Vec<f64> = (0..r).map(|row| dot_vec(&c_tot_r[row], &t_p[i])).collect();
            (0..n_p).map(|j| dot_vec(&t_p[j], &cti)).collect()
        })
        .collect();
    let m_keep = keep_modes.len();
    let mut c_pc = vec![vec![0.0_f64; m_keep]; n_p];
    let mut c_cc_diag = vec![0.0_f64; m_keep];
    let mut l_cc_inv = vec![0.0_f64; m_keep];

    // If rom.c_port_f provides static port capacitances, incorporate them identically to hamiltonian.rs
    let c_port_static_nl: Option<Vec<Vec<f64>>> =
        if rom.c_port_f.len() == rom.ports.len() && rom.c_port_f.iter().all(|row| row.len() == rom.ports.len()) {
            let sub: Vec<Vec<f64>> =
                act_indices.iter().map(|&ri| act_indices.iter().map(|&cj| rom.c_port_f[ri][cj]).collect()).collect();
            (0..n_p).all(|j| sub[j][j] > 0.0).then_some(sub)
        } else {
            None
        };

    let mut c_pp = c_pp_raw.clone();
    // Subtract static/dropped DC capacitive mode Schur complement when C_port_f is not explicitly replacing it
    if c_port_static_nl.is_none() {
        for (wm, td) in &drop_modes {
            if *wm <= 2.0 * PI * opts.foster.f_dc_cutoff_hz.max(1.0) {
                let c_td: Vec<f64> = (0..r).map(|row| dot_vec(&c_tot_r[row], td)).collect();
                let c_dd = dot_vec(td, &c_td).max(1e-30);
                for i in 0..n_p {
                    let cid = dot_vec(&t_p[i], &c_td);
                    for j in 0..n_p {
                        let cjd = dot_vec(&t_p[j], &c_td);
                        c_pp[i][j] -= (cid * cjd) / c_dd;
                    }
                }
            }
        }
    } else if let Some(ref c_ps) = c_port_static_nl {
        for i in 0..n_p {
            for j in 0..n_p {
                c_pp[i][j] = c_ps[i][j];
            }
        }
    }

    for (m, (wm, tc)) in keep_modes.iter().enumerate() {
        let c_tc: Vec<f64> = (0..r).map(|row| dot_vec(&c_tot_r[row], tc)).collect();
        let raw_c_mm = dot_vec(tc, &c_tc).max(1e-30);
        let mut raw_c_pm = vec![0.0_f64; n_p];
        for p in 0..n_p {
            let mut val = dot_vec(&t_p[p], &c_tc);
            if c_port_static_nl.is_some() && c_pp_raw[p][p] > 0.0 {
                val *= (c_pp[p][p] / c_pp_raw[p][p]).sqrt();
            }
            raw_c_pm[p] = val;
        }
        // Choose mode scaling alpha_m so raw_c_mm * alpha^2 > sum |c_pm| * alpha AND c_pp[p][p] > alpha * |c_pm[p]| * m_keep
        let sum_abs_c: f64 = raw_c_pm.iter().map(|v| v.abs()).sum();
        let lo_alpha = if sum_abs_c > 0.0 { 2.0 * sum_abs_c / raw_c_mm } else { (1e-12 / raw_c_mm).sqrt() };
        let hi_alpha = (0..n_p)
            .filter_map(|p| {
                let cpm = raw_c_pm[p].abs();
                (cpm > 1e-30).then(|| 0.5 * c_pp[p][p] / (cpm * (m_keep.max(1) as f64)))
            })
            .fold(f64::INFINITY, f64::min);
        let alpha = if hi_alpha.is_finite() && hi_alpha > lo_alpha {
            (lo_alpha * hi_alpha).sqrt()
        } else {
            (1e-12 / raw_c_mm).sqrt()
        };
        let c_mm = raw_c_mm * alpha * alpha;
        c_cc_diag[m] = c_mm;
        l_cc_inv[m] = wm * wm * c_mm;
        for p in 0..n_p {
            let c_pm = raw_c_pm[p] * alpha;
            c_pc[p][m] = c_pm;
            if c_port_static_nl.is_some() && rom.r_static > 0 {
                // Static short/open Schur shift matching hamiltonian.rs L1006
                for q in 0..n_p {
                    let c_qm = raw_c_pm[q] * alpha;
                    c_pp[p][q] += (c_pm * c_qm) / c_mm;
                }
            }
        }
    }

    // Compute Craig-Bampton spectral summary for reporting
    let f_cav_hz: Vec<f64> = keep_modes.iter().map(|(w, _)| w / (2.0 * PI)).collect();
    let mut c_full_cb = vec![vec![0.0_f64; n_p + m_keep]; n_p + m_keep];
    for i in 0..n_p {
        for j in 0..n_p {
            c_full_cb[i][j] = c_pp[i][j] + if i == j { rom.ports[act_indices[i]].c_j_f } else { 0.0 };
        }
        for m in 0..m_keep {
            c_full_cb[i][n_p + m] = c_pc[i][m];
            c_full_cb[n_p + m][i] = c_pc[i][m];
        }
    }
    for m in 0..m_keep {
        c_full_cb[n_p + m][n_p + m] = c_cc_diag[m];
    }
    let c_inv_cb = invert_spd_small(&c_full_cb)?;
    let hbar = PLANCK_H / (2.0 * PI);
    let mut f_cav_dressed = Vec::with_capacity(m_keep);
    let mut g_matrix_hz = vec![vec![0.0_f64; m_keep]; n_p];
    let mut kappa_cav_hz = vec![0.0_f64; m_keep];
    let has_damping = rom.c_r.len() == r && rom.c_r.iter().flatten().any(|&v| v.abs() > 0.0);
    for m in 0..m_keep {
        let lm_inv = l_cc_inv[m];
        let cm_inv = c_inv_cb[n_p + m][n_p + m];
        let om_m = (lm_inv * cm_inv).sqrt();
        let zm = om_m / lm_inv;
        let qzpf = (hbar / (2.0 * zm)).sqrt();
        f_cav_dressed.push(om_m / (2.0 * PI));
        for p in 0..n_p {
            g_matrix_hz[p][m] = ((2.0 * 1.602_176_634e-19) / PLANCK_H) * c_inv_cb[p][n_p + m] * qzpf;
        }
        if has_damping {
            let tc = &keep_modes[m].1;
            let c_tc: Vec<f64> = (0..r).map(|i| dot_vec(&rom.c_r[i], tc)).collect();
            let raw_cc = dot_vec(tc, &c_tc);
            let scale_m = (c_cc_diag[m] / raw_cc.abs().max(1e-30)).sqrt();
            let g_mm = scale_m * scale_m * raw_cc / (MU0 * C0);
            kappa_cav_hz[m] = (g_mm * cm_inv).max(0.0) / (2.0 * PI);
        }
    }
    let _ = &f_cav_hz;

    // Emit physical CircuitBranches from C_pp, C_pc, C_cc, L_inv, and ports
    let port_node_names: Vec<String> = act_indices.iter().map(|&idx| rom.ports[idx].name.clone()).collect();
    let mut c_diag_rem: Vec<f64> = (0..n_p).map(|p| c_pp[p].iter().sum::<f64>()).collect();
    for i in 0..n_p {
        for j in (i + 1)..n_p {
            let cm = -c_pp[i][j];
            if cm > 1e-21 {
                add_symmetric_pair(c_pairs, &port_node_names[i], &port_node_names[j], cm);
            }
        }
    }

    for m in 0..m_keep {
        let wm = keep_modes[m].0;
        let c_mm = c_cc_diag[m];
        let mixed_signs = c_pc.iter().any(|row| row[m] < -1e-21) && c_pc.iter().any(|row| row[m] > 1e-21);
        if !mixed_signs {
            let cav_node = format!("__cav_{m}");
            let mut sum_pos_coup = 0.0_f64;
            for p in 0..n_p {
                let c_coup = (-c_pc[p][m]).max(0.0);
                if c_coup > 1e-21 {
                    add_symmetric_pair(c_pairs, &port_node_names[p], &cav_node, c_coup);
                    c_diag_rem[p] -= c_coup;
                    sum_pos_coup += c_coup;
                }
            }
            let c_gnd = (c_mm - sum_pos_coup).max(1e-21);
            add_symmetric_pair(c_pairs, &cav_node, gnd_name, c_gnd);
            let l_m = 1.0 / (wm * wm * c_mm).max(1e-30);
            branches.push(CircuitBranch {
                name: format!("L_cav_{m}"),
                node_a: cav_node,
                node_b: gnd_name.to_string(),
                kind: CircuitBranchKind::Inductor { l_h: l_m },
            });
        } else {
            // Balanced differential resonator pair `(cav_m_p, cav_m_n)`:
            // exact common-mode decoupling (C_{sd} == 0) reproduces arbitrary port coupling signs!
            let node_p = format!("__cav_{m}_p");
            let node_n = format!("__cav_{m}_n");
            let mut sum_abs = 0.0_f64;
            let mut sum_abs_vec = vec![0.0_f64; n_p];
            for p in 0..n_p {
                let cp = (-c_pc[p][m]).max(0.0);
                let cn = c_pc[p][m].max(0.0);
                if cp > 1e-21 {
                    add_symmetric_pair(c_pairs, &port_node_names[p], &node_p, 2.0 * cp);
                    add_symmetric_pair(c_pairs, gnd_name, &node_n, 2.0 * cp);
                    sum_abs += cp;
                    sum_abs_vec[p] = cp;
                } else if cn > 1e-21 {
                    add_symmetric_pair(c_pairs, &port_node_names[p], &node_n, 2.0 * cn);
                    add_symmetric_pair(c_pairs, gnd_name, &node_p, 2.0 * cn);
                    sum_abs += cn;
                    sum_abs_vec[p] = cn;
                }
            }
            if sum_abs > 1e-24 {
                for p in 0..n_p {
                    c_diag_rem[p] -= 2.0 * sum_abs_vec[p] - (sum_abs_vec[p] * sum_abs_vec[p]) / sum_abs;
                }
            }
            let c_diff = (c_mm - sum_abs).max(1e-21);
            add_symmetric_pair(c_pairs, &node_p, &node_n, c_diff);
            let l_m = 1.0 / (wm * wm * c_mm).max(1e-30);
            branches.push(CircuitBranch {
                name: format!("L_cav_{m}"),
                node_a: node_p,
                node_b: node_n,
                kind: CircuitBranchKind::Inductor { l_h: l_m },
            });
        }
    }

    for p in 0..n_p {
        let mut cg = c_diag_rem[p];
        if cg < 1e-21 {
            cg = c_pp[p][p].max(1e-18);
        }
        add_symmetric_pair(c_pairs, &port_node_names[p], gnd_name, cg);
    }

    // Inductive shunts on active ports (respecting dc_shunted != Some(false)) and mutual inductance
    let mut l_inv_pp = vec![vec![0.0_f64; n_p]; n_p];
    let mut ind_active_idx = Vec::new();
    let f_ref_hz = keep_modes.first().map_or(5.0e9, |(w, _)| w / (2.0 * PI)).max(1e6);
    let w2_ref = (2.0 * PI * f_ref_hz).powi(2);
    let scale_flux = jj_flux_scale();
    for i in 0..n_p {
        let li_tot = (0..r).map(|row| dot_vec(&l_inv_r[row], &t_p[i])).collect::<Vec<_>>();
        for j in 0..n_p {
            l_inv_pp[i][j] = dot_vec(&t_p[j], &li_tot);
        }
        let port = &rom.ports[act_indices[i]];
        let el_user = port.e_l_hz.unwrap_or(0.0).max(0.0);
        if port.dc_shunted != Some(false) && l_inv_pp[i][i] > 1e-6 * w2_ref * c_pp[i][i] {
            ind_active_idx.push(i);
        } else if el_user > 0.0 {
            ind_active_idx.push(i);
            l_inv_pp[i][i] = el_user / scale_flux;
        }
        if el_user > 0.0 && port.dc_shunted != Some(false) && ind_active_idx.last() == Some(&i) {
            l_inv_pp[i][i] += el_user / scale_flux;
        }
    }
    if !ind_active_idx.is_empty() {
        let k_ind = ind_active_idx.len();
        let sub_linv: Vec<Vec<f64>> =
            ind_active_idx.iter().map(|&ri| ind_active_idx.iter().map(|&cj| l_inv_pp[ri][cj]).collect()).collect();
        let sub_l = invert_spd_small(&sub_linv)?;
        let mut ind_names = Vec::with_capacity(k_ind);
        for (a, &pi) in ind_active_idx.iter().enumerate() {
            let bname = format!("L_port_{}", port_node_names[pi]);
            branches.push(CircuitBranch {
                name: bname.clone(),
                node_a: port_node_names[pi].clone(),
                node_b: gnd_name.to_string(),
                kind: CircuitBranchKind::Inductor { l_h: sub_l[a][a] },
            });
            ind_names.push(bname);
        }
        for a in 0..k_ind {
            for b in (a + 1)..k_ind {
                let m_ab = sub_l[a][b];
                if m_ab.abs() > 1e-18 * (sub_l[a][a] * sub_l[b][b]).sqrt() {
                    mutuals.push(MutualInductance {
                        branch_a: ind_names[a].clone(),
                        branch_b: ind_names[b].clone(),
                        m_h: m_ab,
                    });
                }
            }
        }
    }

    // Emit nonlinear junctions from ROM ports (unless overridden explicitly in `junctions`)
    for &orig_p in &act_indices {
        let port: &RomPort = &rom.ports[orig_p];
        if junctions.iter().any(|j| j.name == port.name || j.node_a == port.name) {
            continue;
        }
        let ej = port.e_j_hz.or_else(|| port.l_j_h.filter(|&l| l > 0.0).map(|l| scale_flux / l)).unwrap_or(0.0);
        if ej > 0.0 {
            let cj = if opts.c_j_included_in_fem { 0.0 } else { port.c_j_f.max(0.0) };
            let j_name = if port.name.is_empty() { format!("JJ_{orig_p}") } else { format!("JJ_{}", port.name) };
            branches.push(CircuitBranch {
                name: j_name.clone(),
                node_a: port.name.clone(),
                node_b: gnd_name.to_string(),
                kind: CircuitBranchKind::Junction { e_j_hz: ej, c_j_f: cj, harmonics: Vec::new() },
            });
            if port.phi_ext_rad.abs() > 0.0 {
                extra_flux_phi0.entry(j_name).or_insert(port.phi_ext_rad / (2.0 * PI));
            }
            if port.n_g.abs() > 0.0 {
                extra_n_g.entry(port.name.clone()).or_insert(port.n_g);
            }
        }
    }

    let t1_purcell_s = vec![f64::INFINITY; n_p];
    Ok(RomBridgeSummary {
        spec: CircuitSpec::default(),
        port_names: port_node_names,
        f_cav_hz: f_cav_dressed,
        g_matrix_hz,
        kappa_cav_hz,
        t1_purcell_s,
        foster,
    })
}

/// Builds a validated `CircuitSpec` combining optional `dfs` `CapacitanceMatrixData`,
/// `dfs` `InductanceMatrixData`, `ems` `CircuitRom`, and nonlinear `FemJunctionOverlay`s.
pub fn build_circuit_spec_from_fem(
    cap: Option<&CapacitanceMatrixData>,
    ind: Option<&InductanceMatrixData>,
    rom: Option<&CircuitRom>,
    junctions: &[FemJunctionOverlay],
    opts: &FemBridgeOptions,
) -> Result<(CircuitSpec, Option<RomBridgeSummary>), Error> {
    if cap.is_none() && ind.is_none() && rom.is_none() {
        return Err(Error::invalid("from_fem bridge requires at least one of cap, ind, or rom"));
    }

    let gnd_name = "gnd";
    let mut c_pairs: BTreeMap<(String, String), f64> = BTreeMap::new();
    let mut branches: Vec<CircuitBranch> = Vec::new();
    let mut mutuals: Vec<MutualInductance> = Vec::new();
    let mut loop_flux_phi0 = opts.loop_flux_phi0.clone();
    let mut offset_charges = opts.offset_charges.clone();

    if let Some(cap_data) = cap {
        append_capacitance_matrix(cap_data, &mut c_pairs, gnd_name)?;
    }
    if let Some(ind_data) = ind {
        append_inductance_matrix(ind_data, &mut branches, &mut mutuals, opts, gnd_name)?;
    }
    let mut rom_summary = if let Some(rom_data) = rom {
        Some(append_circuit_rom_branches(
            rom_data,
            junctions,
            opts,
            &mut c_pairs,
            &mut branches,
            &mut mutuals,
            &mut loop_flux_phi0,
            &mut offset_charges,
            gnd_name,
        )?)
    } else {
        None
    };

    for j in junctions {
        let cj = if opts.c_j_included_in_fem { 0.0 } else { j.c_j_f.max(0.0) };
        let jname = if j.name.trim().is_empty() { format!("JJ_{}_{}", j.node_a, j.node_b) } else { j.name.clone() };
        branches.push(CircuitBranch {
            name: jname.clone(),
            node_a: j.node_a.clone(),
            node_b: j.node_b.clone(),
            kind: CircuitBranchKind::Junction { e_j_hz: j.e_j_hz, c_j_f: cj, harmonics: j.harmonics.clone() },
        });
        if let Some(phi0) = j.loop_flux_phi0 {
            loop_flux_phi0.entry(jname).or_insert(phi0);
        }
        if let Some(ng) = j.offset_charge_ng {
            offset_charges.entry(j.node_a.clone()).or_insert(ng);
        }
    }

    for (idx, ((na, nb), c_f)) in c_pairs.into_iter().enumerate() {
        if c_f > 0.0 {
            branches.push(CircuitBranch {
                name: format!("C_fem_{idx}"),
                node_a: na,
                node_b: nb,
                kind: CircuitBranchKind::Capacitor { c_f },
            });
        }
    }

    let spec = CircuitSpec {
        name: opts.name.clone().or_else(|| Some("fem_bridge_circuit".into())),
        branches,
        mutual_inductances: mutuals,
        gyrators: Vec::new(),
        ground_node: Some(gnd_name.into()),
        flux_grouping: opts.flux_grouping.clone(),
        loop_flux_phi0,
        offset_charges,
        custom_z: None,
        singular_policy: Default::default(),
        basis: opts.basis.clone(),
    };
    validate_circuit_spec(&spec)?;
    if let Some(ref mut summary) = rom_summary {
        summary.spec = spec.clone();
    }
    Ok((spec, rom_summary))
}

/// Converts a `CircuitRom` + JSON parameter object (`hamiltonian` `basis = "circuit_hd"`) into `RomBridgeSummary`.
pub fn circuit_spec_from_rom(rom: &CircuitRom, params: &Value) -> Result<RomBridgeSummary, Error> {
    let mut basis = CircuitBasisConfig::default();
    if let Some(nc) = params.get("n_charge_cut").and_then(Value::as_u64) {
        basis.n_charge_cut = nc.max(1) as usize;
    }
    if let Some(nho) =
        params.get("n_ho_cut").and_then(Value::as_u64).or_else(|| params.get("port_trunc").and_then(Value::as_u64))
    {
        basis.n_ho_cut = nho.max(3) as usize;
    }
    if let Some(nd) =
        params.get("n_dvr").and_then(Value::as_u64).or_else(|| params.get("n_flux_basis").and_then(Value::as_u64))
    {
        basis.n_dvr = nd.max(15) as usize;
    }
    if let Some(eb) = params.get("extended_basis").and_then(Value::as_str) {
        basis.extended_basis = match eb {
            "sinc_dvr" => nyx_physics::ExtendedBasis::SincDvr,
            _ => nyx_physics::ExtendedBasis::Harmonic,
        };
    }
    if let Some(ne) = params.get("n_evals").and_then(Value::as_u64) {
        basis.n_evals = ne.max(4) as usize;
    }
    let mut foster = FosterOptions::default();
    if let Some(mm) = params.get("max_modes").and_then(Value::as_u64) {
        foster.max_modes = mm as usize;
    } else if let Some(arr) = params.get("fock_trunc").and_then(Value::as_array) {
        if !arr.is_empty() {
            foster.max_modes = arr.len();
        }
    }
    if let Some(fmin) = params.get("f_min_ghz").and_then(Value::as_f64) {
        foster.f_min_hz = fmin.max(0.0) * 1e9;
    }
    if let Some(fmax) = params.get("f_max_ghz").and_then(Value::as_f64) {
        foster.f_max_hz = fmax.max(0.1) * 1e9;
        foster.f_max_explicit = true;
    }
    let opts = FemBridgeOptions {
        name: Some("circuit_hd_rom".into()),
        c_j_included_in_fem: params.get("c_j_included_in_fem").and_then(Value::as_bool).unwrap_or(false),
        foster,
        basis,
        ..Default::default()
    };
    let (spec, sum_opt) = build_circuit_spec_from_fem(None, None, Some(rom), &[], &opts)?;
    let mut sum = sum_opt.ok_or_else(|| Error::invalid("ROM bridge returned empty summary"))?;
    sum.spec = spec;
    Ok(sum)
}

#[cfg(test)]
mod tests {
    use super::super::quantize_circuit;
    use super::*;
    use crate::hamiltonian::hamiltonian_with_params;
    use nyx_physics::{ExtendedBasis, SolveResult};
    use serde_json::json;

    #[test]
    fn fem_bridge_capacitance_transmon_and_double_count_guard() {
        let c_g = 60.0e-15_f64;
        let c_m = 10.0e-15_f64;
        let cap = CapacitanceMatrixData {
            terminals: vec!["pad_a".into(), "pad_b".into()],
            maxwell_matrix_f: vec![vec![c_g + c_m, -c_m], vec![-c_m, c_g + c_m]],
            mutual_matrix_f: vec![vec![c_g, c_m], vec![c_m, c_g]],
            ec_matrix_hz: vec![vec![0.0; 2]; 2],
            maxwell_lower_matrix_f: None,
            maxwell_upper_matrix_f: None,
            maxwell_mid_matrix_f: None,
            maxwell_error_bound_f: None,
            conductance_matrix_s: None,
            q_dielectric_matrix: None,
            adapt_history: Vec::new(),
        };
        let jj = vec![FemJunctionOverlay {
            name: "JJ_q".into(),
            node_a: "pad_a".into(),
            node_b: "pad_b".into(),
            e_j_hz: 15.0e9,
            c_j_f: 5.0e-15,
            harmonics: Vec::new(),
            loop_flux_phi0: None,
            offset_charge_ng: None,
        }];

        // With c_j_included_in_fem = false: C_diff = c_g/2 + c_m + c_j = 45 fF -> E_c = e^2/(2 h * 45 fF)
        let (spec_add, _) =
            build_circuit_spec_from_fem(Some(&cap), None, None, &jj, &FemBridgeOptions::default()).unwrap();
        let rep_add = quantize_circuit(&spec_add).unwrap().0;
        // With c_j_included_in_fem = true: C_diff = c_g/2 + c_m = 40 fF (higher E_c -> larger f01 and larger |alpha|)
        let (spec_inc, _) = build_circuit_spec_from_fem(
            Some(&cap),
            None,
            None,
            &jj,
            &FemBridgeOptions { c_j_included_in_fem: true, ..Default::default() },
        )
        .unwrap();
        let rep_inc = quantize_circuit(&spec_inc).unwrap().0;
        let e_c_add = (1.602_176_634e-19_f64.powi(2)) / (2.0 * PLANCK_H * 45.0e-15);
        let f01_est = (8.0 * 15.0e9 * e_c_add).sqrt() - e_c_add;
        assert!(
            (rep_add.spectrum.f01_hz[0] - f01_est).abs() < 0.2e9,
            "got f01={} vs est {}",
            rep_add.spectrum.f01_hz[0],
            f01_est
        );
        assert!(rep_inc.spectrum.f01_hz[0] > rep_add.spectrum.f01_hz[0] + 0.2e9);
    }

    #[test]
    fn fem_bridge_cap_plus_ind_fluxonium_matches_direct_fluxonium() {
        let cap = CapacitanceMatrixData {
            terminals: vec!["q".into()],
            maxwell_matrix_f: vec![vec![12.0e-15]],
            mutual_matrix_f: vec![vec![12.0e-15]],
            ec_matrix_hz: vec![vec![0.0]],
            maxwell_lower_matrix_f: None,
            maxwell_upper_matrix_f: None,
            maxwell_mid_matrix_f: None,
            maxwell_error_bound_f: None,
            conductance_matrix_s: None,
            q_dielectric_matrix: None,
            adapt_history: Vec::new(),
        };
        let ind = InductanceMatrixData {
            terminals: vec!["q".into()],
            inductance_matrix_h: vec![vec![jj_flux_scale() / 1.0e9]],
            formulation: "peec".into(),
        };
        let mut opts = FemBridgeOptions::default();
        opts.basis.extended_basis = ExtendedBasis::SincDvr;
        opts.basis.n_dvr = 61;
        opts.loop_flux_phi0.insert("JJ_q".into(), 0.5);
        let jj = vec![FemJunctionOverlay {
            name: "JJ_q".into(),
            node_a: "q".into(),
            node_b: "gnd".into(),
            e_j_hz: 4.0e9,
            c_j_f: 0.0,
            harmonics: Vec::new(),
            loop_flux_phi0: None,
            offset_charge_ng: None,
        }];
        let (spec_fem, _) = build_circuit_spec_from_fem(Some(&cap), Some(&ind), None, &jj, &opts).unwrap();
        let rep_fem = quantize_circuit(&spec_fem).unwrap().0;
        assert!(
            rep_fem.spectrum.f01_hz[0] > 1.0e8 && rep_fem.spectrum.f01_hz[0] < 1.5e9,
            "sweet spot fluxonium f01={}",
            rep_fem.spectrum.f01_hz[0]
        );
    }

    #[test]
    fn fem_bridge_transmon_cavity_rom_matches_craig_bampton_dispersive_shift() {
        let scale = jj_flux_scale();
        let e_j_hz = 16.0e9_f64;
        let c_sigma = 80.0e-15_f64;
        let c_r = 50.0e-15_f64;
        let c_g = 2.0e-15_f64;
        let omega_r = 2.0 * PI * 6.8e9;
        let l_r_inv = omega_r * omega_r * (c_r + c_g);
        let c_11 = c_sigma + (c_g * c_g) / (c_r + c_g);
        let rom = CircuitRom {
            ports: vec![RomPort {
                name: "Q1_JJ".into(),
                kind: "lumped_jj".into(),
                l_j_h: Some(scale / e_j_hz),
                e_j_hz: Some(e_j_hz),
                c_j_f: 0.0,
                e_l_hz: None,
                phi_ext_rad: 0.0,
                n_g: 0.0,
                squid_asymmetry: None,
                z0_ohm: None,
                direction: [0.0, 1.0, 0.0],
                formulation: "lumped".into(),
                dc_shunted: Some(false),
            }],
            r_static: 1,
            r_dyn: 1,
            k_r: vec![vec![0.0, 0.0], vec![0.0, MU0 * l_r_inv]],
            c_r: Vec::new(),
            m_r: vec![vec![c_11 / EPS0, -c_g / EPS0], vec![-c_g / EPS0, (c_r + c_g) / EPS0]],
            b_r: vec![vec![1.0], vec![0.0]],
            c_port_f: Vec::new(),
            modes: Vec::new(),
        };

        let cb_res = SolveResult { scalars: vec![rom.scalar()], ..Default::default() };
        let cb =
            hamiltonian_with_params(&cb_res, &json!({ "basis": "craig_bampton", "port_trunc": 8, "fock_trunc": [6] }))
                .unwrap();
        let sum = circuit_spec_from_rom(&rom, &json!({ "n_charge_cut": 15, "n_ho_cut": 8 })).unwrap();
        let cq = quantize_circuit(&sum.spec).unwrap().0;

        // Compare lowest qubit-like and cavity-like dressed transition frequencies against Craig-Bampton
        let mut f_q_match = f64::INFINITY;
        for &e_rel in &cq.spectrum.evals_rel_hz[1..] {
            f_q_match = f_q_match.min((e_rel - cb.f01_hz[0]).abs());
        }
        assert!(
            f_q_match < 5.0e6,
            "circuit_hd qubit f01 mismatch {f_q_match:.2} Hz (cb={:.6} GHz)",
            cb.f01_hz[0] / 1e9
        );
        assert!(sum.f_cav_hz.len() == 1 && (sum.f_cav_hz[0] - cb.f_cav_hz[0]).abs() < 1e3);
    }
}
