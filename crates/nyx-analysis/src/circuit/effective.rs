// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Bare-to-dressed state labeling via rectangular Hungarian assignment, Unitary Löwdin
//! / Cederbaum–Schirmer–Meyer (1989) SVD polar-factor block diagonalization (`F_nn = V_n U_n^H`),
//! boundary occupation diagnostics, operator matrix elements (`charge`, `flux`, `cos_phi`, `sin_phi`),
//! and exact Hellmann–Feynman 1st / Sum-Over-States 2nd spectral derivatives.

use crate::circuit::assemble::{scaled_hermitian_eig, SpectrumSolution};
use crate::circuit::basis::ModeBasis;
use crate::circuit::hd::SolvedHdNode;
use crate::circuit::ir::{
    compile_derivative_ir, compile_second_derivative_ir, CircuitDerivParam, CosineProductTerm, HamiltonianIr,
};
use crate::circuit::kron_op::KronSumOperator;
use crate::circuit::transform::TransformedCircuit;
use crate::epr::{E_CHARGE, PHI0, PLANCK_H};
use femcore::linalg::csr::{c, C};
use femcore::linalg::dense::Dense;
use femcore::linalg::driver::{dense_eigh, svd_c64_dense};
use femcore::linalg::linop::LinearOperator;
use femcore::linalg::prom::solve_dense_complex_multi;
use femcore::linalg::scalar::{Scalar, C64};
use femcore::linalg::sens::hungarian_rectangular;
use femcore::linalg::vecops::dotc;
use nyx_physics::{CircuitSpec, Error};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::sync::Arc;

const LOWDIN_WARN_MIN_EIG: f64 = 1.0e-4;
const LOWDIN_SINGULAR_MIN_EIG: f64 = 1.0e-10;
const BOUNDARY_WARN_THRESH: f64 = 1.0e-4;
const SOS_DEGEN_GAP_HZ: f64 = 1.0e-3;

/// Unitary Löwdin effective Hamiltonian projected onto the computational qubit manifold.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct EffectiveHamiltonian {
    pub basis_labels: Vec<String>,
    pub matched_eigenstates: Vec<usize>,
    pub min_overlap_eig: f64,
    pub max_hermiticity_err_hz: f64,
    pub max_unitarity_err: f64,
    pub h_eff_re_hz: Vec<Vec<f64>>,
    pub h_eff_im_hz: Vec<Vec<f64>>,
}

/// Complete labeled spectral summary extracted from a flat or hierarchical circuit solve.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SpectralSummary {
    pub evals_hz: Vec<f64>,
    pub evals_rel_hz: Vec<f64>,
    pub n_subsystems: usize,
    pub sub_dims: Vec<usize>,
    pub f01_hz: Vec<f64>,
    pub f12_hz: Vec<f64>,
    pub f02_hz: Vec<f64>,
    pub alpha_hz: Vec<f64>,
    pub chi_matrix_hz: Vec<Vec<f64>>,
    #[serde(default)]
    pub labeled_modes: Vec<bool>,
    #[serde(default)]
    pub f12_labeled: Vec<bool>,
    #[serde(default)]
    pub chi_labeled: Vec<Vec<bool>>,
    pub labeled_states: BTreeMap<String, usize>,
    pub min_label_overlap: f64,
    pub max_boundary_occupation: f64,
    pub boundary_occupation_by_mode: Vec<f64>,
    pub h_eff: Option<EffectiveHamiltonian>,
    pub warnings: Vec<String>,
}

/// Supported operator queries in `circuit_inspect`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InspectOperatorKind {
    Charge,
    Flux,
    CosPhi,
    SinPhi,
}

/// Target coordinate (transformed mode index or named junction branch) for operator inspection.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum InspectOperatorTarget {
    Mode(usize),
    Junction(String),
}

/// Complex operator matrix evaluated in the lowest `dim` dressed eigenstates.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct MatrixElementResult {
    pub dim: usize,
    pub real: Vec<Vec<f64>>,
    pub imag: Vec<Vec<f64>>,
}

/// Exact Hellmann–Feynman 1st and Sum-Over-States 2nd derivatives wrt a circuit parameter.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct DerivativeResult {
    pub param: String,
    pub de_dparam: Vec<f64>,
    pub d2e_dparam2: Vec<f64>,
    pub df01_dparam: Vec<f64>,
    pub d2f01_dparam2: Vec<f64>,
}

fn format_state_label(state: &[usize]) -> String {
    let body: Vec<String> = state.iter().map(usize::to_string).collect();
    format!("|{},>", body.join(",")).replace(",>", ">")
}

fn is_nearly_diagonal(m: &Dense<C64>) -> bool {
    let d = m.rows();
    for r in 0..d {
        for c in 0..d {
            if r != c && m[(r, c)].norm_sqr() > 1.0e-24 {
                return false;
            }
        }
    }
    true
}

fn build_bare_mode_vectors(ir: &HamiltonianIr, is_hd_root: bool) -> Result<Vec<Dense<C64>>, Error> {
    if !is_hd_root && !ir.cosine_terms.is_empty() {
        return crate::circuit::hd::compute_mode_mean_field_eigenbases(ir);
    }
    let mut vecs = Vec::with_capacity(ir.dims.len());
    for (m, &d) in ir.dims.iter().enumerate() {
        let h_m = &ir.one_body[m];
        if is_nearly_diagonal(h_m) {
            // Order indices by ascending diagonal energy
            let mut order: Vec<(usize, f64)> = (0..d).map(|i| (i, h_m[(i, i)].re)).collect();
            order.sort_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)));
            let mut v = Dense::<C64>::zeros(d, d);
            for (col, &(row, _)) in order.iter().enumerate() {
                v[(row, col)] = C64::ONE;
            }
            vecs.push(v);
        } else {
            let (_, ev) = scaled_hermitian_eig(h_m)?;
            vecs.push(ev);
        }
    }
    Ok(vecs)
}

fn build_bare_product_vec(mode_vecs: &[Dense<C64>], tuple: &[usize]) -> Vec<C64> {
    let mut v = vec![C64::ONE];
    for (m, &j) in tuple.iter().enumerate() {
        let dm = mode_vecs[m].rows();
        let mut next = Vec::with_capacity(v.len() * dm);
        for &a in &v {
            for r in 0..dm {
                next.push(a * mode_vecs[m][(r, j)]);
            }
        }
        v = next;
    }
    v
}

/// Evaluates any Hermitian `HamiltonianIr` matrix `mat[(i, j)] = <psi_i | op_ir | psi_j>` on the
/// first `n_keep` eigenstates, matrix-free (flat) or recursively projected (`SolvedHdNode`).
pub fn evaluate_operator_ir_matrix(
    op_ir: &HamiltonianIr,
    solution: &SpectrumSolution,
    hd_root: Option<&SolvedHdNode>,
    n_keep: usize,
) -> Result<Dense<C64>, Error> {
    let k = n_keep.min(solution.evecs.len());
    if k == 0 {
        return Ok(Dense::zeros(0, 0));
    }
    if let Some(root) = hd_root {
        let full = root.project_operator(op_ir)?;
        if full.rows() == k {
            return Ok(full);
        }
        let mut sliced = Dense::zeros(k, k);
        for r in 0..k {
            for c in 0..k {
                sliced[(r, c)] = full[(r, c)];
            }
        }
        return Ok(sliced);
    }

    let op = KronSumOperator::new(Arc::new(op_ir.clone()), 0.0);
    let d_tot = op_ir.d_tot;
    let mut cols = Vec::with_capacity(k);
    for j in 0..k {
        let mut y = vec![C64::ZERO; d_tot];
        op.apply(&solution.evecs[j], &mut y);
        cols.push(y);
    }
    let mut mat = Dense::zeros(k, k);
    for i in 0..k {
        for j in i..k {
            let v = dotc(&solution.evecs[i], &cols[j]);
            mat[(i, j)] = v;
            if i != j {
                mat[(j, i)] = v.conj();
            }
        }
    }
    Ok(mat)
}

fn zero_ir_like(full_ir: &HamiltonianIr) -> HamiltonianIr {
    HamiltonianIr {
        dims: full_ir.dims.clone(),
        strides: full_ir.strides.clone(),
        d_tot: full_ir.d_tot,
        const_offset_hz: 0.0,
        one_body: full_ir.dims.iter().map(|&d| Dense::zeros(d, d)).collect(),
        two_body: Vec::new(),
        cosine_terms: Vec::new(),
    }
}

fn compute_boundary_occupations(
    bases: &[ModeBasis],
    full_ir: &HamiltonianIr,
    solution: &SpectrumSolution,
    hd_root: Option<&SolvedHdNode>,
    labeled_eig_indices: &[usize],
) -> Result<Vec<f64>, Error> {
    let n_modes = bases.len();
    let mut max_occ_by_mode = vec![0.0_f64; n_modes];
    let n_vecs = solution.evecs.len();
    if n_vecs == 0 {
        return Ok(max_occ_by_mode);
    }

    if let Some(root) = hd_root {
        for (m, basis) in bases.iter().enumerate() {
            let b_idx = basis.boundary_indices();
            if b_idx.is_empty() {
                continue;
            }
            let mut bdry_ir = zero_ir_like(full_ir);
            for &r in &b_idx {
                bdry_ir.one_body[m][(r, r)] = C64::ONE;
            }
            let proj = root.project_operator(&bdry_ir)?;
            let mut max_m = 0.0_f64;
            for &k in labeled_eig_indices {
                if k < proj.rows() {
                    max_m = max_m.max(proj[(k, k)].re.max(0.0));
                }
            }
            max_occ_by_mode[m] = max_m;
        }
    } else {
        let mut bdry_masks: Vec<Vec<bool>> = Vec::with_capacity(n_modes);
        for (m, basis) in bases.iter().enumerate() {
            let mut mask = vec![false; full_ir.dims[m]];
            for r in basis.boundary_indices() {
                if r < mask.len() {
                    mask[r] = true;
                }
            }
            bdry_masks.push(mask);
        }
        for &k in labeled_eig_indices {
            let psi = &solution.evecs[k];
            let mut mode_occ = vec![0.0_f64; n_modes];
            for (r, amp) in psi.iter().enumerate() {
                let p = amp.norm_sqr();
                if p <= 1.0e-24 {
                    continue;
                }
                for m in 0..n_modes {
                    let rm = (r / full_ir.strides[m]) % full_ir.dims[m];
                    if bdry_masks[m][rm] {
                        mode_occ[m] += p;
                    }
                }
            }
            for m in 0..n_modes {
                max_occ_by_mode[m] = max_occ_by_mode[m].max(mode_occ[m]);
            }
        }
    }

    Ok(max_occ_by_mode)
}

fn compute_lowdin_h_eff(
    mode_vecs: &[Dense<C64>],
    sub_dims: &[usize],
    evals_hz: &[f64],
    evecs: &[Vec<C64>],
    warnings: &mut Vec<String>,
) -> Result<Option<EffectiveHamiltonian>, Error> {
    let n_sub = sub_dims.len();
    let n_vecs = evals_hz.len().min(evecs.len());
    if n_sub == 0 || n_vecs == 0 {
        return Ok(None);
    }

    // Enumerate qubit computational manifold |b_0, ..., b_{M-1}> with b_m in {0..min(dim_m, 2)}
    let comp_radix: Vec<usize> = sub_dims.iter().map(|&d| d.min(2)).collect();
    let comp_total: usize = comp_radix.iter().copied().product();
    let mut comp_states: Vec<Vec<usize>> = Vec::new();
    if comp_total <= n_vecs && comp_total <= 16 {
        let mut cur = vec![0usize; n_sub];
        for flat in 0..comp_total {
            let mut rem = flat;
            for m in (0..n_sub).rev() {
                cur[m] = rem % comp_radix[m];
                rem /= comp_radix[m];
            }
            comp_states.push(cur.clone());
        }
    } else {
        // Fallback single-excitation manifold when total 2^M > n_vecs or M > 4
        comp_states.push(vec![0; n_sub]);
        for m in 0..n_sub {
            if sub_dims[m] >= 2 && comp_states.len() < n_vecs {
                let mut s = vec![0; n_sub];
                s[m] = 1;
                comp_states.push(s);
            }
        }
    }

    let d_eff = comp_states.len();
    if d_eff > n_vecs {
        return Ok(None);
    }

    let bare_vecs: Vec<Vec<C64>> = comp_states.iter().map(|st| build_bare_product_vec(mode_vecs, st)).collect();
    let mut cost = vec![vec![1.0_f64; n_vecs]; d_eff];
    let mut m_mat = Dense::<C64>::zeros(d_eff, n_vecs);
    for (alpha, bare) in bare_vecs.iter().enumerate() {
        for (k, psi_k) in evecs.iter().take(n_vecs).enumerate() {
            // M_{beta, alpha} = <psi_{k_beta} | bare_alpha>
            let ov = dotc(psi_k, bare);
            m_mat[(alpha, k)] = ov;
            cost[alpha][k] = 1.0 - ov.norm_sqr().clamp(0.0, 1.0);
        }
    }
    let assigned_k = hungarian_rectangular(&cost);

    // Assemble d_eff x d_eff overlap matrix S_nn[(alpha, beta)] = <bare_alpha | psi_{k_beta}>
    let mut s_nn = Dense::<C64>::zeros(d_eff, d_eff);
    for alpha in 0..d_eff {
        for (beta, &k_beta) in assigned_k.iter().enumerate() {
            s_nn[(alpha, beta)] = m_mat[(alpha, k_beta)].conj();
        }
    }

    let e0 = evals_hz[0];
    let e_sub: Vec<f64> = assigned_k.iter().map(|&k| evals_hz[k] - e0).collect();
    let tr = csm_polar_block_transform(&s_nn, &e_sub)?;
    let min_eig = tr.min_singular_value * tr.min_singular_value;
    if min_eig < LOWDIN_WARN_MIN_EIG {
        warnings.push(format!(
            "Löwdin overlap matrix min_eig(S) = {min_eig:.3e} < {LOWDIN_WARN_MIN_EIG:.1e}; computational subspace is strongly hybridized"
        ));
    }
    if min_eig <= LOWDIN_SINGULAR_MIN_EIG {
        return Ok(None);
    }

    let (h_eff_re_hz, h_eff_im_hz) = dense_to_re_im(&tr.h_block);

    Ok(Some(EffectiveHamiltonian {
        basis_labels: comp_states.iter().map(|s| format_state_label(s)).collect(),
        matched_eigenstates: assigned_k,
        min_overlap_eig: min_eig,
        max_hermiticity_err_hz: tr.hermiticity_err_hz,
        max_unitarity_err: tr.max_unitarity_entry_err,
        h_eff_re_hz,
        h_eff_im_hz,
    }))
}

/// Specification of one diabatic manifold block for Cederbaum–Schirmer–Meyer unitary block diagonalization.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CsmBlockSpec {
    pub label: String,
    pub bare_labels: Vec<String>,
}

/// Unitary least-action block-diagonalized Hamiltonian and overlap diagnostics for a single manifold.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CsmBlockResult {
    pub label: String,
    pub bare_labels: Vec<String>,
    pub matched_eigenstates: Vec<usize>,
    pub matched_evals_hz: Vec<f64>,
    pub h_eff_re_hz: Vec<Vec<f64>>,
    pub h_eff_im_hz: Vec<Vec<f64>>,
    pub singular_values: Vec<f64>,
    pub min_singular_value: f64,
    pub mean_overlap: f64,
    pub least_action_norm: f64,
    pub unitarity_err: f64,
    pub hermiticity_err_hz: f64,
    pub isospectral_err_hz: f64,
}

/// Multi-block Cederbaum–Schirmer–Meyer (1989) unitary block diagonalization result across manifolds.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CsmMultiBlockResult {
    pub n_blocks: usize,
    pub total_dim: usize,
    pub blocks: Vec<CsmBlockResult>,
    pub max_unitarity_err: f64,
    pub max_hermiticity_err_hz: f64,
    pub max_isospectral_err_hz: f64,
    pub total_least_action_norm: f64,
    pub global_mean_overlap: f64,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub warnings: Vec<String>,
}

struct PolarBlockTransform {
    h_block: Dense<C64>,
    singular_values: Vec<f64>,
    min_singular_value: f64,
    mean_overlap: f64,
    least_action_norm: f64,
    unitarity_frob_err: f64,
    max_unitarity_entry_err: f64,
    hermiticity_err_hz: f64,
}

/// Computes Cederbaum–Schirmer–Meyer (1989) Eqs. (11–14, 25a) unitary block transform from SVD of `S_nn`.
/// `s_nn[(a, beta)] = <bare_a | psi_{k_beta}>` yields polar factor `F_nn = V_n U_n^H` and `H_nn = F_nn^H diag(e_sub) F_nn`.
fn csm_polar_block_transform(s_nn: &Dense<C64>, e_sub: &[f64]) -> Result<PolarBlockTransform, Error> {
    let d = s_nn.rows();
    if s_nn.cols() != d || e_sub.len() != d || d == 0 {
        return Err(Error::invalid("csm_polar_block_transform requires matching non-empty square dimensions"));
    }
    let (u_n, singular_values, v_n) = svd_c64_dense(s_nn).map_err(Error::from_kernel)?;
    let min_singular_value = singular_values.last().copied().unwrap_or(0.0);
    let f_nn = v_n.matmul(&u_n.adjoint());

    let mut max_unitarity_entry_err = 0.0_f64;
    let mut unitarity_frob_sq = 0.0_f64;
    let ft_f = f_nn.adjoint().matmul(&f_nn);
    for a in 0..d {
        for b in 0..d {
            let target = if a == b { C64::ONE } else { C64::ZERO };
            let diff = (ft_f[(a, b)] - target).norm();
            max_unitarity_entry_err = max_unitarity_entry_err.max(diff);
            unitarity_frob_sq += diff * diff;
        }
    }

    let mut h_block = Dense::<C64>::zeros(d, d);
    for a in 0..d {
        for b in 0..d {
            let mut acc = C64::ZERO;
            for (beta, &eb) in e_sub.iter().enumerate() {
                acc += (f_nn[(beta, a)].conj() * f_nn[(beta, b)]).scale(eb);
            }
            h_block[(a, b)] = acc;
        }
    }

    let mut hermiticity_err_hz = 0.0_f64;
    for a in 0..d {
        for b in 0..d {
            hermiticity_err_hz = hermiticity_err_hz.max((h_block[(a, b)] - h_block[(b, a)].conj()).norm());
        }
    }

    let mean_overlap = singular_values.iter().sum::<f64>() / (d as f64);
    let least_action_norm = singular_values.iter().map(|&sv| (1.0 - sv) * (1.0 - sv)).sum::<f64>().sqrt();

    Ok(PolarBlockTransform {
        h_block,
        singular_values,
        min_singular_value,
        mean_overlap,
        least_action_norm,
        unitarity_frob_err: unitarity_frob_sq.sqrt(),
        max_unitarity_entry_err,
        hermiticity_err_hz,
    })
}

fn dense_to_re_im(m: &Dense<C64>) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let r = m.rows();
    let c = m.cols();
    let re = (0..r).map(|i| (0..c).map(|j| m[(i, j)].re).collect()).collect();
    let im = (0..r).map(|i| (0..c).map(|j| m[(i, j)].im).collect()).collect();
    (re, im)
}

fn parse_state_label(label: &str, dims: &[usize]) -> Result<Vec<usize>, Error> {
    let trimmed = label.trim();
    let inner = trimmed.strip_prefix('|').and_then(|s| s.strip_suffix('>')).unwrap_or(trimmed);
    let parts: Vec<&str> = inner.split(',').map(str::trim).collect();
    if parts.len() != dims.len() {
        return Err(Error::invalid(format!(
            "bare state label '{label}' has {} modes, expected {}",
            parts.len(),
            dims.len()
        )));
    }
    let mut tuple = Vec::with_capacity(dims.len());
    for (m, &part) in parts.iter().enumerate() {
        let idx = part
            .parse::<usize>()
            .map_err(|_| Error::invalid(format!("invalid mode occupation '{part}' in bare label '{label}'")))?;
        if idx >= dims[m] {
            return Err(Error::invalid(format!(
                "bare state label '{label}' occupation {idx} >= mode {m} dim {}",
                dims[m]
            )));
        }
        tuple.push(idx);
    }
    Ok(tuple)
}

fn build_csm_block_result(
    label: String,
    bare_labels: Vec<String>,
    matched_eigenstates: Vec<usize>,
    matched_evals_hz: Vec<f64>,
    s_nn: &Dense<C64>,
) -> Result<CsmBlockResult, Error> {
    let tr = csm_polar_block_transform(s_nn, &matched_evals_hz)?;
    let (h_eff_re_hz, h_eff_im_hz) = dense_to_re_im(&tr.h_block);
    let (mut block_eigs, _) = scaled_hermitian_eig(&tr.h_block)?;
    let mut target_eigs = matched_evals_hz.clone();
    block_eigs.sort_by(|a, b| a.total_cmp(b));
    target_eigs.sort_by(|a, b| a.total_cmp(b));
    let isospectral_err_hz = block_eigs.iter().zip(&target_eigs).map(|(&a, &b)| (a - b).abs()).fold(0.0_f64, f64::max);

    Ok(CsmBlockResult {
        label,
        bare_labels,
        matched_eigenstates,
        matched_evals_hz,
        h_eff_re_hz,
        h_eff_im_hz,
        singular_values: tr.singular_values,
        min_singular_value: tr.min_singular_value,
        mean_overlap: tr.mean_overlap,
        least_action_norm: tr.least_action_norm,
        unitarity_err: tr.unitarity_frob_err,
        hermiticity_err_hz: tr.hermiticity_err_hz,
        isospectral_err_hz,
    })
}

fn finalize_csm_result(blocks: Vec<CsmBlockResult>, total_dim: usize, warnings: Vec<String>) -> CsmMultiBlockResult {
    let max_unitarity_err = blocks.iter().map(|b| b.unitarity_err).fold(0.0_f64, f64::max);
    let max_hermiticity_err_hz = blocks.iter().map(|b| b.hermiticity_err_hz).fold(0.0_f64, f64::max);
    let max_isospectral_err_hz = blocks.iter().map(|b| b.isospectral_err_hz).fold(0.0_f64, f64::max);
    let total_least_action_norm = blocks.iter().map(|b| b.least_action_norm * b.least_action_norm).sum::<f64>().sqrt();
    let total_sv_sum: f64 = blocks.iter().flat_map(|b| b.singular_values.iter().copied()).sum();
    let global_mean_overlap = if total_dim > 0 { total_sv_sum / (total_dim as f64) } else { 0.0 };

    CsmMultiBlockResult {
        n_blocks: blocks.len(),
        total_dim,
        blocks,
        max_unitarity_err,
        max_hermiticity_err_hz,
        max_isospectral_err_hz,
        total_least_action_norm,
        global_mean_overlap,
        warnings,
    }
}

/// Exact Cederbaum–Schirmer–Meyer (1989) multi-block unitary block diagonalization of an `N x N`
/// Hermitian matrix partitioned consecutively into blocks of sizes `block_dims` (`sum == N`).
pub fn csm_block_diagonalize_matrix(h: &Dense<C64>, block_dims: &[usize]) -> Result<CsmMultiBlockResult, Error> {
    let n = h.rows();
    if n == 0 || h.cols() != n {
        return Err(Error::invalid("csm_block_diagonalize_matrix requires a non-empty square matrix"));
    }
    if block_dims.is_empty() || block_dims.contains(&0) {
        return Err(Error::invalid("block_dims must be non-empty positive integers"));
    }
    if block_dims.iter().sum::<usize>() != n {
        return Err(Error::invalid(format!(
            "sum(block_dims)={} does not match matrix dimension {n}",
            block_dims.iter().sum::<usize>()
        )));
    }

    let (evals, evecs_dense) = scaled_hermitian_eig(h)?;
    let mut cost = vec![vec![1.0_f64; n]; n];
    for a in 0..n {
        for k in 0..n {
            cost[a][k] = 1.0 - evecs_dense[(a, k)].norm_sqr().clamp(0.0, 1.0);
        }
    }
    let assigned_k = hungarian_rectangular(&cost);

    let mut results = Vec::with_capacity(block_dims.len());
    let mut warnings = Vec::new();
    let mut offset = 0usize;
    for (b_idx, &d_b) in block_dims.iter().enumerate() {
        let mut matched: Vec<usize> = assigned_k[offset..(offset + d_b)].to_vec();
        matched.sort_unstable();
        let e_sub: Vec<f64> = matched.iter().map(|&k| evals[k]).collect();
        let mut s_nn = Dense::<C64>::zeros(d_b, d_b);
        let mut bare_labels = Vec::with_capacity(d_b);
        for a in 0..d_b {
            bare_labels.push(format!("|{}>", offset + a));
            for beta in 0..d_b {
                s_nn[(a, beta)] = evecs_dense[(offset + a, matched[beta])];
            }
        }
        let blk = build_csm_block_result(format!("block_{b_idx}"), bare_labels, matched, e_sub, &s_nn)?;
        if blk.min_singular_value < 0.5 {
            warnings.push(format!(
                "block '{}' min singular value {:.3e} < 0.5 indicates strong intruder-state hybridization",
                blk.label, blk.min_singular_value
            ));
        }
        results.push(blk);
        offset += d_b;
    }

    Ok(finalize_csm_result(results, n, warnings))
}

/// Computes exact Cederbaum–Schirmer–Meyer (1989) multi-block unitary block diagonalization across
/// user-specified diabatic manifolds `blocks` from a solved circuit spectrum.
pub fn compute_csm_multi_block(
    _tc: &TransformedCircuit,
    _bases: &[ModeBasis],
    ir: &HamiltonianIr,
    solution: &SpectrumSolution,
    blocks: &[CsmBlockSpec],
) -> Result<CsmMultiBlockResult, Error> {
    if blocks.is_empty() {
        return Err(Error::invalid("block_diagonalize requires at least one block specification"));
    }
    if solution.evecs.is_empty() {
        return Err(Error::invalid("block_diagonalize requires solved eigenvectors in SpectrumSolution"));
    }
    if solution.evecs.iter().any(|v| v.len() != ir.d_tot) {
        return Err(Error::invalid(format!(
            "block_diagonalize requires full-space eigenvectors matching d_tot={}",
            ir.d_tot
        )));
    }

    let mut all_tuples = Vec::new();
    let mut seen_tuples: Vec<Vec<usize>> = Vec::new();
    let mut block_ranges = Vec::with_capacity(blocks.len());
    for blk in blocks {
        if blk.bare_labels.is_empty() {
            return Err(Error::invalid(format!("block '{}' bare_labels must be non-empty", blk.label)));
        }
        let start = all_tuples.len();
        for lbl in &blk.bare_labels {
            let tuple = parse_state_label(lbl, &ir.dims)?;
            if seen_tuples.contains(&tuple) {
                return Err(Error::invalid(format!(
                    "duplicate bare state label '{lbl}' across blocks in block_diagonalize"
                )));
            }
            seen_tuples.push(tuple.clone());
            all_tuples.push(tuple);
        }
        block_ranges.push((blk.label.clone(), blk.bare_labels.clone(), start..all_tuples.len()));
    }

    let total_dim = all_tuples.len();
    let n_vecs = solution.evals_hz.len().min(solution.evecs.len());
    if total_dim > n_vecs {
        return Err(Error::invalid(format!(
            "block_diagonalize requires {total_dim} solved eigenstates, but only {n_vecs} were computed"
        )));
    }

    let mode_vecs = build_bare_mode_vectors(ir, false)?;
    let mut s_full = Dense::<C64>::zeros(total_dim, n_vecs);
    let mut cost = vec![vec![1.0_f64; n_vecs]; total_dim];
    for (i, tuple) in all_tuples.iter().enumerate() {
        let bare = build_bare_product_vec(&mode_vecs, tuple);
        for k in 0..n_vecs {
            let s_ik = dotc(&bare, &solution.evecs[k]);
            s_full[(i, k)] = s_ik;
            cost[i][k] = 1.0 - s_ik.norm_sqr().clamp(0.0, 1.0);
        }
    }
    let assigned_k = hungarian_rectangular(&cost);

    let mut results = Vec::with_capacity(block_ranges.len());
    let mut warnings = Vec::new();
    for (label, bare_labels, range) in block_ranges {
        let d_b = range.len();
        let mut matched: Vec<usize> = assigned_k[range.clone()].to_vec();
        matched.sort_unstable();
        let e_sub: Vec<f64> = matched.iter().map(|&k| solution.evals_hz[k]).collect();
        let mut s_nn = Dense::<C64>::zeros(d_b, d_b);
        for (a, row_idx) in range.enumerate() {
            for (beta, &k_beta) in matched.iter().enumerate() {
                s_nn[(a, beta)] = s_full[(row_idx, k_beta)];
            }
        }
        let blk = build_csm_block_result(label, bare_labels, matched, e_sub, &s_nn)?;
        if blk.min_singular_value < 0.5 {
            warnings.push(format!(
                "block '{}' min singular value {:.3e} < 0.5 indicates strong intruder-state hybridization",
                blk.label, blk.min_singular_value
            ));
        }
        results.push(blk);
    }

    Ok(finalize_csm_result(results, total_dim, warnings))
}

/// Extracts transition frequencies, anharmonicities, cross-Kerr matrix, boundary weights,
/// bare-to-dressed labels, and Löwdin effective Hamiltonian from a solved spectrum.
pub fn analyze_spectrum(
    bases: &[ModeBasis],
    full_ir: &HamiltonianIr,
    solution: &SpectrumSolution,
    hd_root: Option<&SolvedHdNode>,
) -> Result<SpectralSummary, Error> {
    let (target_ir, sub_dims) = match hd_root {
        Some(root) => (&root.ir, root.dims.clone()),
        None => (full_ir, full_ir.dims.clone()),
    };
    let n_sub = sub_dims.len();
    let n_vecs = solution.evals_hz.len().min(solution.evecs.len());
    let mode_vecs = build_bare_mode_vectors(target_ir, hd_root.is_some())?;
    let mut warnings = Vec::new();

    // Build excitation target states prioritized so core levels fit inside solved n_vecs
    let mut targets: Vec<Vec<usize>> = Vec::new();
    targets.push(vec![0; n_sub]);
    for a in 0..n_sub {
        if sub_dims[a] >= 2 {
            let mut s = vec![0; n_sub];
            s[a] = 1;
            targets.push(s);
        }
    }
    for a in 0..n_sub {
        if sub_dims[a] >= 3 {
            let mut s = vec![0; n_sub];
            s[a] = 2;
            targets.push(s);
        }
    }
    for a in 0..n_sub {
        for b in (a + 1)..n_sub {
            if sub_dims[a] >= 2 && sub_dims[b] >= 2 {
                let mut s = vec![0; n_sub];
                s[a] = 1;
                s[b] = 1;
                targets.push(s);
            }
        }
    }

    const MIN_LABEL_OVERLAP_ACCEPT: f64 = 0.20;
    const MIN_LABEL_OVERLAP_WARN: f64 = 0.50;
    let n_fit = targets.len().min(n_vecs);
    let mut matched: Vec<Option<(usize, f64)>> = vec![None; targets.len()];
    if n_fit > 0 {
        let mut cost = vec![vec![1.0_f64; n_vecs]; n_fit];
        let mut ov_sq = vec![vec![0.0_f64; n_vecs]; n_fit];
        for t_idx in 0..n_fit {
            let bare = build_bare_product_vec(&mode_vecs, &targets[t_idx]);
            for k in 0..n_vecs {
                let p = dotc(&bare, &solution.evecs[k]).norm_sqr().clamp(0.0, 1.0);
                ov_sq[t_idx][k] = p;
                cost[t_idx][k] = 1.0 - p;
            }
        }
        let assign = hungarian_rectangular(&cost);
        for (t_idx, &k) in assign.iter().enumerate() {
            let ov = ov_sq[t_idx][k];
            if ov >= MIN_LABEL_OVERLAP_ACCEPT {
                matched[t_idx] = Some((k, ov));
            } else {
                warnings.push(format!(
                    "target state {} was not present among the {n_vecs} computed eigenstates (best overlap {ov:.3e} < {MIN_LABEL_OVERLAP_ACCEPT:.2}); increase n_evals or filter out off-band modes with f_max_ghz",
                    format_state_label(&targets[t_idx])
                ));
            }
        }
    }

    let index_of = |st: &[usize]| -> Option<usize> {
        let pos = targets.iter().position(|t| t == st)?;
        matched[pos].map(|(k, _)| k)
    };
    let energy_of = |st: &[usize]| -> Option<f64> { index_of(st).map(|k| solution.evals_hz[k]) };

    let mut labeled_states = BTreeMap::new();
    let mut min_label_overlap = 1.0_f64;
    let mut labeled_eig_indices = Vec::new();
    for (t_idx, st) in targets.iter().enumerate() {
        if let Some((k, ov)) = matched[t_idx] {
            labeled_states.insert(format_state_label(st), k);
            min_label_overlap = min_label_overlap.min(ov);
            labeled_eig_indices.push(k);
        }
    }
    if min_label_overlap < MIN_LABEL_OVERLAP_WARN {
        warnings.push(format!(
            "low bare-to-dressed state labeling overlap ({min_label_overlap:.3} < {MIN_LABEL_OVERLAP_WARN:.2}); check hybridization or basis cutoffs"
        ));
    }
    labeled_eig_indices.sort_unstable();
    labeled_eig_indices.dedup();
    if labeled_eig_indices.is_empty() && n_vecs > 0 {
        labeled_eig_indices.push(0);
    }

    let e0 = energy_of(&vec![0; n_sub]).unwrap_or_else(|| solution.evals_hz.first().copied().unwrap_or(0.0));
    let mut f01_hz = vec![0.0_f64; n_sub];
    let mut f12_hz = vec![0.0_f64; n_sub];
    let mut f02_hz = vec![0.0_f64; n_sub];
    let mut alpha_hz = vec![0.0_f64; n_sub];
    let mut chi_matrix_hz = vec![vec![0.0_f64; n_sub]; n_sub];
    let mut labeled_modes = vec![false; n_sub];
    let mut f12_labeled = vec![false; n_sub];
    let mut chi_labeled = vec![vec![false; n_sub]; n_sub];

    for a in 0..n_sub {
        if sub_dims[a] >= 2 {
            let mut s1 = vec![0; n_sub];
            s1[a] = 1;
            if let Some(e1) = energy_of(&s1) {
                f01_hz[a] = e1 - e0;
                labeled_modes[a] = true;
            } else {
                warnings.push(format!(
                    "mode {a} fundamental excitation |1_{a}> is missing from the computed spectrum; f01_hz[{a}] and alpha_hz[{a}] reported as null"
                ));
            }
        }
        if labeled_modes[a] && sub_dims[a] >= 3 {
            let mut s2 = vec![0; n_sub];
            s2[a] = 2;
            if let Some(e2) = energy_of(&s2) {
                f02_hz[a] = e2 - e0;
                f12_hz[a] = f02_hz[a] - f01_hz[a];
                alpha_hz[a] = f12_hz[a] - f01_hz[a];
                f12_labeled[a] = true;
            }
        }
    }
    for a in 0..n_sub {
        for b in (a + 1)..n_sub {
            if labeled_modes[a] && labeled_modes[b] && sub_dims[a] >= 2 && sub_dims[b] >= 2 {
                let mut s11 = vec![0; n_sub];
                s11[a] = 1;
                s11[b] = 1;
                if let Some(e11) = energy_of(&s11) {
                    let chi = (e11 - e0) - f01_hz[a] - f01_hz[b];
                    chi_matrix_hz[a][b] = chi;
                    chi_matrix_hz[b][a] = chi;
                    chi_labeled[a][b] = true;
                    chi_labeled[b][a] = true;
                }
            }
        }
    }

    let evals_abs = solution.evals_hz.clone();
    let e0_abs = evals_abs.first().copied().unwrap_or(0.0);
    let evals_rel_hz: Vec<f64> = evals_abs.iter().map(|&e| e - e0_abs).collect();

    let boundary_occupation_by_mode =
        compute_boundary_occupations(bases, full_ir, solution, hd_root, &labeled_eig_indices)?;
    let max_boundary_occupation = boundary_occupation_by_mode.iter().copied().fold(0.0_f64, f64::max);
    if max_boundary_occupation > BOUNDARY_WARN_THRESH {
        warnings.push(format!(
            "basis boundary occupation weight {max_boundary_occupation:.3e} > {BOUNDARY_WARN_THRESH:.1e}; increase n_ho_cut / n_dvr / n_charge_cut or enable adaptive_ho_cutoff"
        ));
    }

    let h_eff = compute_lowdin_h_eff(&mode_vecs, &sub_dims, &evals_abs, &solution.evecs, &mut warnings)?;

    Ok(SpectralSummary {
        evals_hz: evals_abs,
        evals_rel_hz,
        n_subsystems: n_sub,
        sub_dims,
        f01_hz,
        f12_hz,
        f02_hz,
        alpha_hz,
        chi_matrix_hz,
        labeled_modes,
        f12_labeled,
        chi_labeled,
        labeled_states,
        min_label_overlap,
        max_boundary_occupation,
        boundary_occupation_by_mode,
        h_eff,
        warnings,
    })
}

fn compile_inspect_operator_ir(
    tc: &TransformedCircuit,
    bases: &[ModeBasis],
    full_ir: &HamiltonianIr,
    kind: InspectOperatorKind,
    target: &InspectOperatorTarget,
) -> Result<HamiltonianIr, Error> {
    let mut op_ir = zero_ir_like(full_ir);
    let n_e = tc.n_extended;

    match target {
        InspectOperatorTarget::Mode(m) => {
            if *m >= bases.len() {
                return Err(Error::invalid(format!("mode index {m} out of range (n_modes={})", bases.len())));
            }
            match kind {
                InspectOperatorKind::Charge => {
                    op_ir.one_body[*m] = bases[*m].n_operator().clone();
                }
                InspectOperatorKind::Flux => {
                    op_ir.one_body[*m] = bases[*m].phi_operator().cloned().ok_or_else(|| {
                        Error::invalid(format!(
                            "mode {m} is compact Periodic; inspect `cos_phi`, `sin_phi`, or `charge` instead of `flux`"
                        ))
                    })?;
                }
                InspectOperatorKind::CosPhi | InspectOperatorKind::SinPhi => {
                    let u_mat = bases[*m].exp_i_phase_op(1.0)?;
                    let phase_rad = if kind == InspectOperatorKind::SinPhi { -0.5 * PI } else { 0.0 };
                    let pre = C64::new(phase_rad.cos(), phase_rad.sin()).scale(0.5);
                    for r in 0..u_mat.rows() {
                        for c in 0..u_mat.cols() {
                            let t1 = pre * u_mat[(r, c)];
                            let t2 = (pre * u_mat[(c, r)]).conj();
                            op_ir.one_body[*m][(r, c)] = t1 + t2;
                        }
                    }
                }
            }
        }
        InspectOperatorTarget::Junction(name) => {
            let jj = tc
                .junctions
                .iter()
                .find(|j| &j.name == name)
                .ok_or_else(|| Error::invalid(format!("junction '{name}' not found")))?;
            match kind {
                InspectOperatorKind::CosPhi | InspectOperatorKind::SinPhi => {
                    let phase_rad =
                        if kind == InspectOperatorKind::SinPhi { jj.phi_e_rad - 0.5 * PI } else { jj.phi_e_rad };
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
                        let pre = C64::new(phase_rad.cos(), phase_rad.sin()).scale(0.5);
                        for r in 0..u_mat.rows() {
                            for c in 0..u_mat.cols() {
                                let t1 = pre * u_mat[(r, c)];
                                let t2 = (pre * u_mat[(c, r)]).conj();
                                op_ir.one_body[m_idx][(r, c)] = t1 + t2;
                            }
                        }
                    } else if !factors.is_empty() {
                        op_ir.cosine_terms.push(CosineProductTerm {
                            junction_name: jj.name.clone(),
                            harmonic_m: 1,
                            coeff_hz: 0.5,
                            phase_rad,
                            factors,
                        });
                    }
                }
                InspectOperatorKind::Charge | InspectOperatorKind::Flux => {
                    return Err(Error::invalid(
                        "`charge` and `flux` inspect queries target a mode index, whereas junction target supports `cos_phi`/`sin_phi`",
                    ));
                }
            }
        }
    }

    Ok(op_ir)
}

/// Evaluates `charge`, `flux`, `cos_phi`, or `sin_phi` matrix elements in the lowest `n_keep` eigenstates.
#[allow(clippy::too_many_arguments)]
pub fn compute_matrix_elements(
    tc: &TransformedCircuit,
    bases: &[ModeBasis],
    full_ir: &HamiltonianIr,
    solution: &SpectrumSolution,
    hd_root: Option<&SolvedHdNode>,
    kind: InspectOperatorKind,
    target: &InspectOperatorTarget,
    n_keep: usize,
) -> Result<MatrixElementResult, Error> {
    let op_ir = compile_inspect_operator_ir(tc, bases, full_ir, kind, target)?;
    let mat = evaluate_operator_ir_matrix(&op_ir, solution, hd_root, n_keep)?;
    let dim = mat.rows();
    let mut real = vec![vec![0.0_f64; dim]; dim];
    let mut imag = vec![vec![0.0_f64; dim]; dim];
    for r in 0..dim {
        for c in 0..dim {
            real[r][c] = mat[(r, c)].re;
            imag[r][c] = mat[(r, c)].im;
        }
    }
    Ok(MatrixElementResult { dim, real, imag })
}

/// Evaluates exact Hellmann–Feynman 1st and Sum-Over-States 2nd derivatives wrt `param`.
pub fn compute_spectral_derivatives(
    spec: &CircuitSpec,
    tc: &TransformedCircuit,
    bases: &[ModeBasis],
    solution: &SpectrumSolution,
    hd_root: Option<&SolvedHdNode>,
    summary: &SpectralSummary,
    param: &CircuitDerivParam,
) -> Result<DerivativeResult, Error> {
    let d1_ir = compile_derivative_ir(spec, tc, bases, param)?;
    let d2_ir = compile_second_derivative_ir(spec, tc, bases, param)?;
    let n_keep = solution.evals_hz.len().min(solution.evecs.len());
    let d1_mat = evaluate_operator_ir_matrix(&d1_ir, solution, hd_root, n_keep)?;
    let d2_mat = evaluate_operator_ir_matrix(&d2_ir, solution, hd_root, n_keep)?;

    let mut de_dparam = Vec::with_capacity(n_keep);
    let mut d2e_dparam2 = Vec::with_capacity(n_keep);
    for n in 0..n_keep {
        de_dparam.push(d1_mat[(n, n)].re);
        let en = solution.evals_hz[n];
        let mut sos = d2_mat[(n, n)].re;
        for m in 0..n_keep {
            if m == n {
                continue;
            }
            let gap = en - solution.evals_hz[m];
            if gap.abs() >= SOS_DEGEN_GAP_HZ {
                sos += 2.0 * d1_mat[(m, n)].norm_sqr() / gap;
            }
        }
        d2e_dparam2.push(sos);
    }

    let idx_vac = summary.labeled_states.get(&format_state_label(&vec![0; summary.n_subsystems])).copied().unwrap_or(0);
    let mut df01_dparam = vec![0.0_f64; summary.n_subsystems];
    let mut d2f01_dparam2 = vec![0.0_f64; summary.n_subsystems];
    for a in 0..summary.n_subsystems {
        if summary.sub_dims[a] >= 2 {
            let mut s1 = vec![0; summary.n_subsystems];
            s1[a] = 1;
            if let Some(&idx_1) = summary.labeled_states.get(&format_state_label(&s1)) {
                if idx_1 < n_keep && idx_vac < n_keep {
                    df01_dparam[a] = de_dparam[idx_1] - de_dparam[idx_vac];
                    d2f01_dparam2[a] = d2e_dparam2[idx_1] - d2e_dparam2[idx_vac];
                }
            }
        }
    }

    let param_label = match param {
        CircuitDerivParam::FluxPhi0(k) => format!("flux_phi0:{k}"),
        CircuitDerivParam::JunctionEj(k) => format!("ej_hz:{k}"),
        CircuitDerivParam::OffsetCharge(k) => format!("offset_charge:{k}"),
    };

    Ok(DerivativeResult { param: param_label, de_dparam, d2e_dparam2, df01_dparam, d2f01_dparam2 })
}

/// Linearized bare-mode frequencies, pairwise couplings, modal linewidths, and dressed Purcell `T_1`.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct LinearDissipationSummary {
    pub bare_freqs_hz: Vec<f64>,
    pub g_matrix_hz: Vec<Vec<f64>>,
    pub kappa_hz: Vec<f64>,
    pub t1_purcell_s: Option<f64>,
}

fn invert_sym_pd_small(a: &[Vec<f64>], ctx: &str) -> Result<Vec<Vec<f64>>, Error> {
    let n = a.len();
    if n == 0 {
        return Ok(Vec::new());
    }
    // Jacobi diagonal equilibration makes mixed extended (O(1)) + periodic (O(1e-14 F)) blocks O(1)-conditioned.
    let mut diag_inv_sqrt = vec![0.0_f64; n];
    for i in 0..n {
        let d = a[i][i];
        if !d.is_finite() || d <= 0.0 {
            return Err(Error::invalid(format!("{ctx} diagonal entry {i} must be positive finite, got {d:.3e}")));
        }
        diag_inv_sqrt[i] = 1.0 / d.sqrt();
    }
    let mut flat = Vec::with_capacity(n * n);
    for i in 0..n {
        for j in 0..n {
            flat.push(0.5 * (a[i][j] + a[j][i]) * diag_inv_sqrt[i] * diag_inv_sqrt[j]);
        }
    }
    let (eigs, vecs) = dense_eigh(&flat, n).map_err(Error::from_kernel)?;
    let max_e = eigs.iter().copied().fold(0.0_f64, f64::max);
    if max_e <= 0.0 || eigs[0] <= 1.0e-12 * max_e {
        return Err(Error::invalid(format!("{ctx} normalized matrix is singular (min_eig={:.3e})", eigs[0])));
    }
    let mut inv = vec![vec![0.0_f64; n]; n];
    for (k, &lam) in eigs.iter().enumerate() {
        let il = 1.0 / lam;
        for i in 0..n {
            let vi = vecs[k][i] * diag_inv_sqrt[i];
            for j in 0..n {
                inv[i][j] += il * vi * vecs[k][j] * diag_inv_sqrt[j];
            }
        }
    }
    Ok(inv)
}

type BareJjTerm<'a> = (f64, f64, &'a [(u32, f64)], f64);

fn find_1d_bare_equilibrium(
    e_l_ind_hz: f64,
    terms: &[BareJjTerm<'_>], // (ej1, phi_e, harmonics, coeff)
    is_periodic: bool,
) -> f64 {
    let pot = |phi: f64| -> (f64, f64, f64) {
        let mut v = 0.5 * e_l_ind_hz * phi * phi;
        let mut dv = e_l_ind_hz * phi;
        let mut d2v = e_l_ind_hz;
        for &(ej1, phi_e, harms, c) in terms {
            let th = c * phi + phi_e;
            let mut add = |m: u32, ejm: f64| {
                let mf = f64::from(m);
                let ang = mf * th;
                let s = ang.sin();
                let cs = ang.cos();
                v -= ejm * cs;
                dv += ejm * mf * c * s;
                d2v += ejm * mf * mf * c * c * cs;
            };
            if ej1 != 0.0 {
                add(1, ej1);
            }
            for &(ord, ejm) in harms {
                if ejm != 0.0 {
                    add(ord, ejm);
                }
            }
        }
        (v, dv, d2v)
    };
    let (_, dv0, d2v0) = pot(0.0);
    if dv0.abs() <= 1.0e-9 * d2v0.abs().max(1.0) && d2v0 > 0.0 {
        return 0.0;
    }
    let span = if is_periodic { PI } else { 4.0 * PI };
    let mut best_phi = 0.0;
    let mut best_v = f64::INFINITY;
    for i in 0..=128 {
        let phi = -span + 2.0 * span * (i as f64) / 128.0;
        let (v, _, _) = pot(phi);
        if v < best_v {
            best_v = v;
            best_phi = phi;
        }
    }
    let mut phi = best_phi;
    for _ in 0..20 {
        let (_, dv, d2v) = pot(phi);
        if dv.abs() <= 1.0e-12 * d2v.abs().max(1.0) {
            break;
        }
        if d2v > 1.0e-12 {
            phi -= (dv / d2v).clamp(-0.5, 0.5);
        } else {
            break;
        }
    }
    phi
}

struct BareMode1dSolution {
    f01_hz: f64,
    n01: f64,
    phi01: f64,
    phi_eq: f64,
}

fn solve_1d_bare_mode(
    tc: &TransformedCircuit,
    mode_idx: usize,
    e_c_hz: f64,
    e_l_ind_hz: f64,
    phi0_scale: f64,
) -> Result<BareMode1dSolution, Error> {
    if tc.summary.has_gyrators && mode_idx < tc.n_extended {
        let f01 = tc.extended_freqs_hz[mode_idx];
        let phi01 = 2.0_f64.sqrt() * tc.extended_zpf[mode_idx];
        let n01 = if phi01 > 1.0e-30 { 0.5 / phi01 } else { 0.0 };
        return Ok(BareMode1dSolution { f01_hz: f01, n01, phi01, phi_eq: 0.0 });
    }

    let lm = &tc.linear_model;
    let jjs: Vec<BareJjTerm<'_>> = lm
        .jj_bare
        .iter()
        .filter_map(|jj| {
            let c = jj.coeff_bare.get(mode_idx).copied().unwrap_or(0.0);
            if c.abs() > 1.0e-12 {
                Some((jj.e_j_hz, jj.phi_e_rad, jj.harmonics.as_slice(), c))
            } else {
                None
            }
        })
        .collect();

    if jjs.is_empty() {
        let f01 = (8.0 * e_c_hz * e_l_ind_hz.max(0.0)).sqrt();
        let (n01, phi01) = if f01 > 0.0 && e_c_hz > 0.0 {
            let e_l = e_l_ind_hz.max(1.0e-30);
            ((e_l / (32.0 * e_c_hz)).powf(0.25), (2.0 * e_c_hz / e_l).powf(0.25))
        } else {
            (0.0, 0.0)
        };
        return Ok(BareMode1dSolution { f01_hz: f01, n01, phi01, phi_eq: 0.0 });
    }

    let is_periodic = mode_idx >= tc.n_extended;
    let phi_eq = find_1d_bare_equilibrium(e_l_ind_hz, &jjs, is_periodic);
    let all_int_c = jjs.iter().all(|&(_, _, _, c)| (c - c.round()).abs() < 1.0e-9);

    if is_periodic && e_l_ind_hz.abs() <= 1.0e-15 && all_int_c {
        let n_cut: isize = 16;
        let dim = (2 * n_cut + 1) as usize;
        let p_idx = mode_idx - tc.n_extended;
        let n_g = tc.n_g_per.get(p_idx).copied().unwrap_or(0.0);
        let mut h = Dense::<C64>::zeros(dim, dim);
        let mut n_diag = Vec::with_capacity(dim);
        for (i, k) in (-n_cut..=n_cut).enumerate() {
            let nk = (k as f64) - n_g;
            n_diag.push(nk);
            h[(i, i)] = C64::new(4.0 * e_c_hz * nk * nk, 0.0);
        }
        for &(ej1, phi_e, harms, c) in &jjs {
            let c_int = c.round() as isize;
            let mut add_cos = |ord: u32, ejm: f64| {
                let shift = (ord as isize) * c_int;
                let ang = f64::from(ord) * phi_e;
                // -0.5 * E_J * (e^{+i phi_e} |k><k-shift| + e^{-i phi_e} |k-shift><k|)
                let w = C64::new(-0.5 * ejm * ang.cos(), -0.5 * ejm * ang.sin());
                for i in 0..dim {
                    let k = -n_cut + (i as isize);
                    let kp = k - shift;
                    if kp >= -n_cut && kp <= n_cut {
                        let j = (kp + n_cut) as usize;
                        h[(i, j)] += w;
                        h[(j, i)] += w.conj();
                    }
                }
            };
            if ej1 != 0.0 {
                add_cos(1, ej1);
            }
            for &(ord, ejm) in harms {
                if ejm != 0.0 {
                    add_cos(ord, ejm);
                }
            }
        }
        let (evals, evecs_dense) = scaled_hermitian_eig(&h)?;
        let f01 = (evals[1] - evals[0]).max(0.0);
        let mut n01_c = C64::ZERO;
        for (i, &nk) in n_diag.iter().enumerate() {
            n01_c += evecs_dense[(i, 1)].conj() * evecs_dense[(i, 0)] * nk;
        }
        let n01 = n01_c.norm();
        let phi01 = if f01 > 1.0e-12 { (8.0 * e_c_hz * n01 / f01).abs() } else { 0.0 };
        let _ = phi0_scale;
        return Ok(BareMode1dSolution { f01_hz: f01, n01, phi01, phi_eq });
    }

    // General extended / fluxonium / multi-harmonic 1D potential via HO DVR
    let mut e_l_lin = e_l_ind_hz;
    for &(ej1, phi_e, harms, c) in &jjs {
        let th = c * phi_eq + phi_e;
        if ej1 != 0.0 {
            e_l_lin += ej1 * c * c * th.cos();
        }
        for &(ord, ejm) in harms {
            if ejm != 0.0 {
                let mf = f64::from(ord);
                e_l_lin += ejm * mf * mf * c * c * (mf * th).cos();
            }
        }
    }
    let e_l_ho = e_l_lin.abs().max(1.0e-3 * e_c_hz).max(1.0);
    let dim = 35usize;
    let x_zpf = (2.0 * e_c_hz / e_l_ho).powf(0.25);
    let p_zpf = 0.5 / x_zpf;
    let mut x_mat = vec![0.0_f64; dim * dim];
    for n in 0..(dim - 1) {
        let val = x_zpf * ((n + 1) as f64).sqrt();
        x_mat[n * dim + (n + 1)] = val;
        x_mat[(n + 1) * dim + n] = val;
    }
    let (x_grid, q_vecs) = dense_eigh(&x_mat, dim).map_err(Error::from_kernel)?;
    let mut h_flat = vec![0.0_f64; dim * dim];
    // Kinetic operator 4 E_C n^2 in HO basis: n = -i p_zpf (a - a^dag), so n^2 couples n <-> n and n <-> n+/-2
    for n in 0..dim {
        let diag_n = 4.0 * e_c_hz * p_zpf * p_zpf * ((2 * n + 1) as f64);
        h_flat[n * dim + n] += diag_n;
        if n + 2 < dim {
            let off = -4.0 * e_c_hz * p_zpf * p_zpf * (((n + 1) * (n + 2)) as f64).sqrt();
            h_flat[n * dim + (n + 2)] += off;
            h_flat[(n + 2) * dim + n] += off;
        }
    }
    // Transform potential V(phi_eq + x_k) from DVR grid back into HO basis
    for (k, &xk) in x_grid.iter().enumerate() {
        let phi = phi_eq + xk;
        let mut vk = 0.5 * e_l_ind_hz * phi * phi;
        for &(ej1, phi_e, harms, c) in &jjs {
            let th = c * phi + phi_e;
            if ej1 != 0.0 {
                vk -= ej1 * th.cos();
            }
            for &(ord, ejm) in harms {
                if ejm != 0.0 {
                    vk -= ejm * (f64::from(ord) * th).cos();
                }
            }
        }
        for i in 0..dim {
            let qi = q_vecs[k][i];
            for j in 0..dim {
                h_flat[i * dim + j] += vk * qi * q_vecs[k][j];
            }
        }
    }
    let scale_h = h_flat.iter().map(|v| v.abs()).fold(0.0_f64, f64::max).max(1.0);
    let h_sc: Vec<f64> = h_flat.iter().map(|&v| v / scale_h).collect();
    let (evals_sc, evecs) = dense_eigh(&h_sc, dim).map_err(Error::from_kernel)?;
    let f01 = ((evals_sc[1] - evals_sc[0]) * scale_h).max(0.0);
    let mut phi01_acc = 0.0_f64;
    let mut n01_im = 0.0_f64;
    for n in 0..(dim - 1) {
        let sq = ((n + 1) as f64).sqrt();
        phi01_acc += x_zpf * sq * (evecs[1][n] * evecs[0][n + 1] + evecs[1][n + 1] * evecs[0][n]);
        n01_im += p_zpf * sq * (evecs[1][n + 1] * evecs[0][n] - evecs[1][n] * evecs[0][n + 1]);
    }
    Ok(BareMode1dSolution { f01_hz: f01, n01: n01_im.abs(), phi01: phi01_acc.abs(), phi_eq })
}

fn compute_effective_conductance_at_omega(tc: &TransformedCircuit, omega_rad_s: f64) -> Option<Vec<Vec<f64>>> {
    let lm = &tc.linear_model;
    let n_ep = lm.r_ep.len();
    let n_free = lm.n_free;
    if n_free == 0 {
        return Some(lm.g_eff_s.clone());
    }
    let has_free_g = (0..(n_ep + n_free))
        .any(|i| (n_ep..(n_ep + n_free)).any(|j| lm.g_epf_s[i][j].abs() > 1.0e-30 || lm.g_epf_s[j][i].abs() > 1.0e-30));
    if !has_free_g {
        return Some(lm.g_eff_s.clone());
    }
    let omega = omega_rad_s.max(1.0);
    let mut y_ff = Vec::with_capacity(n_free * n_free);
    for a in 0..n_free {
        for b in 0..n_free {
            y_ff.push(c(lm.g_epf_s[n_ep + a][n_ep + b], omega * lm.c_epf_f[n_ep + a][n_ep + b]));
        }
    }
    let rhs_cols: Vec<Vec<C>> = (0..n_ep)
        .map(|col| (0..n_free).map(|a| c(lm.g_epf_s[n_ep + a][col], omega * lm.c_epf_f[n_ep + a][col])).collect())
        .collect();
    let sol_cols = solve_dense_complex_multi(&y_ff, &rhs_cols, n_free)?;
    let mut g_ep = vec![vec![0.0_f64; n_ep]; n_ep];
    for (i, g_row) in g_ep.iter_mut().enumerate().take(n_ep) {
        for (j, sol_col) in sol_cols.iter().enumerate().take(n_ep) {
            let mut corr = 0.0_f64;
            for (a, &sol_ja) in sol_col.iter().enumerate().take(n_free) {
                let y_ia = c(lm.g_epf_s[i][n_ep + a], omega * lm.c_epf_f[i][n_ep + a]);
                corr += (y_ia * sol_ja).re;
            }
            g_row[j] = lm.g_epf_s[i][j] - corr;
        }
    }
    let n_modes = lm.c_eff_f.len();
    let mr_cols: Vec<Vec<f64>> = (0..n_modes)
        .map(|j| (0..n_ep).map(|a| (0..n_ep).map(|b| g_ep[a][b] * lm.r_ep[b][j]).sum()).collect())
        .collect();
    let mut g_eff = vec![vec![0.0_f64; n_modes]; n_modes];
    for (i, g_row) in g_eff.iter_mut().enumerate().take(n_modes) {
        for (cell, mr) in g_row.iter_mut().zip(&mr_cols) {
            *cell = (0..n_ep).map(|a| lm.r_ep[a][i] * mr[a]).sum();
        }
    }
    Some(g_eff)
}

/// Computes bare subsystem frequencies, pairwise capacitive+inductive couplings `g_matrix_hz`,
/// linearized modal linewidths `kappa_hz = diag(C_eff^{-1} G_eff) / (2 pi)`, and dressed
/// Purcell relaxation `t1_purcell_s` matching `gamma_P = sum_m kappa_rad[m] * |U_{m,q}|^2`.
pub fn analyze_bare_and_dissipation(
    tc: &TransformedCircuit,
    spectrum: &SpectralSummary,
) -> Result<LinearDissipationSummary, Error> {
    let n_modes = tc.n_extended + tc.n_periodic;
    if n_modes == 0 {
        return Ok(LinearDissipationSummary::default());
    }
    let lm = &tc.linear_model;
    let ec_scale = (E_CHARGE * E_CHARGE) / (2.0 * PLANCK_H);
    let phi0_2pi = PHI0 / (2.0 * PI);
    let jj_scale = (phi0_2pi * phi0_2pi) / PLANCK_H;

    // Faddeev–Jackiw symplectic reduction mixes (x, p) coordinates in phase space so configuration-space
    // projection `w_e` alone can be rank-deficient; use extended FJ frequencies + periodic C_pp modes directly.
    if tc.summary.has_gyrators {
        let mut bare_freqs_hz = tc.extended_freqs_hz.clone();
        let c_pp_inv = invert_sym_pd_small(&tc.c_pp_f, "periodic capacitance C_pp")?;
        for (p, c_row) in c_pp_inv.iter().enumerate().take(tc.n_periodic) {
            let m = tc.n_extended + p;
            let e_c_m = ec_scale * c_row[p];
            let e_l_ind_m = lm.k_ind_inv_h[m][m] * jj_scale;
            let sol = solve_1d_bare_mode(tc, m, e_c_m, e_l_ind_m, phi0_2pi)?;
            bare_freqs_hz.push(sol.f01_hz);
        }
        return Ok(LinearDissipationSummary {
            bare_freqs_hz,
            g_matrix_hz: vec![vec![0.0; n_modes]; n_modes],
            kappa_hz: vec![0.0; n_modes],
            t1_purcell_s: None,
        });
    }

    let c_inv = invert_sym_pd_small(&lm.c_eff_f, "bare modal capacitance C_eff")?;

    let mut bare_freqs_hz = Vec::with_capacity(n_modes);
    let mut n01 = Vec::with_capacity(n_modes);
    let mut phi01 = Vec::with_capacity(n_modes);
    let mut phi_eq = Vec::with_capacity(n_modes);
    for (m, c_row) in c_inv.iter().enumerate().take(n_modes) {
        let e_c_m = ec_scale * c_row[m];
        let e_l_ind_m = lm.k_ind_inv_h[m][m] * jj_scale;
        let sol = solve_1d_bare_mode(tc, m, e_c_m, e_l_ind_m, phi0_2pi)?;
        bare_freqs_hz.push(sol.f01_hz);
        n01.push(sol.n01);
        phi01.push(sol.phi01);
        phi_eq.push(sol.phi_eq);
    }

    let mut e_l_lin = vec![vec![0.0_f64; n_modes]; n_modes];
    for (e_row, k_row) in e_l_lin.iter_mut().zip(&lm.k_ind_inv_h).take(n_modes) {
        for (cell, &k_ab) in e_row.iter_mut().zip(k_row).take(n_modes) {
            *cell = k_ab * jj_scale;
        }
    }
    for jj in &lm.jj_bare {
        let mut phi_j = jj.phi_e_rad;
        for (a, &ca) in jj.coeff_bare.iter().enumerate() {
            phi_j += ca * phi_eq[a];
        }
        let mut ej_lin = 0.0_f64;
        if jj.e_j_hz != 0.0 {
            ej_lin += jj.e_j_hz * phi_j.cos();
        }
        for &(ord, ejm) in &jj.harmonics {
            let mf = f64::from(ord);
            ej_lin += ejm * mf * mf * (mf * phi_j).cos();
        }
        for (&ca, e_row) in jj.coeff_bare.iter().zip(e_l_lin.iter_mut()).take(n_modes) {
            if ca == 0.0 {
                continue;
            }
            for (&cb, cell) in jj.coeff_bare.iter().zip(e_row.iter_mut()).take(n_modes) {
                *cell += ej_lin * ca * cb;
            }
        }
    }

    let mut g_matrix_hz = vec![vec![0.0_f64; n_modes]; n_modes];
    for a in 0..n_modes {
        for b in (a + 1)..n_modes {
            let e_c_ab = ec_scale * c_inv[a][b];
            let g_ab = 8.0 * e_c_ab * n01[a] * n01[b] + e_l_lin[a][b] * phi01[a] * phi01[b];
            g_matrix_hz[a][b] = g_ab;
            g_matrix_hz[b][a] = g_ab;
        }
    }

    let mut kappa_hz = Vec::with_capacity(n_modes);
    for m in 0..n_modes {
        let g_eff = compute_effective_conductance_at_omega(tc, 2.0 * PI * bare_freqs_hz[m].max(1.0))
            .unwrap_or_else(|| lm.g_eff_s.clone());
        let gamma_m: f64 = (0..n_modes).map(|b| c_inv[m][b] * g_eff[b][m]).sum();
        kappa_hz.push((gamma_m / (2.0 * PI)).max(0.0));
    }

    let mut q_candidates: Vec<(usize, f64, f64)> = Vec::new();
    for (m, &kappa_m) in kappa_hz.iter().enumerate() {
        let alpha_abs = spectrum.alpha_hz.get(m).copied().unwrap_or(0.0).abs();
        let has_jj = lm.jj_bare.iter().any(|jj| jj.coeff_bare.get(m).copied().unwrap_or(0.0).abs() > 1.0e-9);
        if alpha_abs > 1.0e4 || m >= tc.n_extended || has_jj {
            q_candidates.push((m, kappa_m, -alpha_abs));
        }
    }
    let has_dissipation = kappa_hz.iter().any(|&k| k > 1.0e-18);
    let t1_purcell_s = if !has_dissipation || q_candidates.is_empty() {
        None
    } else {
        q_candidates.sort_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.2.total_cmp(&b.2)));
        let q_idx = q_candidates[0].0;
        let mut h_rwa = vec![0.0_f64; n_modes * n_modes];
        for a in 0..n_modes {
            h_rwa[a * n_modes + a] = bare_freqs_hz[a];
            for b in (a + 1)..n_modes {
                let g = g_matrix_hz[a][b];
                h_rwa[a * n_modes + b] = g;
                h_rwa[b * n_modes + a] = g;
            }
        }
        let scale_rwa = h_rwa.iter().map(|v| v.abs()).fold(0.0_f64, f64::max).max(1.0);
        let h_rwa_sc: Vec<f64> = h_rwa.iter().map(|&v| v / scale_rwa).collect();
        let (_, rwa_evecs) = dense_eigh(&h_rwa_sc, n_modes).map_err(Error::from_kernel)?;
        let (k_q, _) = rwa_evecs
            .iter()
            .enumerate()
            .max_by(|(_, va), (_, vb)| (va[q_idx] * va[q_idx]).total_cmp(&(vb[q_idx] * vb[q_idx])))
            .ok_or_else(|| Error::invalid("empty eigenbasis in Purcell hybridization"))?;
        let gamma_p_rad_s: f64 =
            (0..n_modes).map(|m| 2.0 * PI * kappa_hz[m] * rwa_evecs[k_q][m] * rwa_evecs[k_q][m]).sum();
        if gamma_p_rad_s > 1.0e-30 && gamma_p_rad_s.is_finite() {
            Some(1.0 / gamma_p_rad_s)
        } else {
            None
        }
    };

    Ok(LinearDissipationSummary { bare_freqs_hz, g_matrix_hz, kappa_hz, t1_purcell_s })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn csm_schucan_weidenmuller_3x3_matches_exact_closed_form() {
        // Cederbaum, Schirmer & Meyer (1989), J. Phys. A 22, 2427, Section 3 Eqs. (29)-(33).
        let e1 = 0.0_f64;
        let e2 = 1.0_f64;
        let e3 = 4.5_f64;
        let v1 = C64::new(0.35, 0.15);
        let v2 = C64::new(-0.25, 0.30);

        let mut h = Dense::<C64>::zeros(3, 3);
        h[(0, 0)] = C64::new(e1, 0.0);
        h[(1, 1)] = C64::new(e2, 0.0);
        h[(2, 2)] = C64::new(e3, 0.0);
        h[(0, 2)] = v1;
        h[(2, 0)] = v1.conj();
        h[(1, 2)] = v2;
        h[(2, 1)] = v2.conj();

        let res = csm_block_diagonalize_matrix(&h, &[2, 1]).unwrap();
        assert_eq!(res.n_blocks, 2);
        assert_eq!(res.total_dim, 3);
        assert!(res.max_unitarity_err < 1e-13, "unitarity_err={}", res.max_unitarity_err);
        assert!(res.max_hermiticity_err_hz < 1e-13);
        assert!(res.max_isospectral_err_hz < 1e-13);

        let lambda = res.blocks[1].h_eff_re_hz[0][0];
        let x1 = v1.scale(1.0 / (lambda - e1));
        let x2 = v2.scale(1.0 / (lambda - e2));
        let x1_sq = x1.norm_sqr();
        let x2_sq = x2.norm_sqr();
        let q = (1.0 + x1_sq + x2_sq).sqrt();

        // Eq. (31): non-Hermitian H_NH,11
        let nh00 = C64::new(e1 + v1.norm_sqr() / (e1 - lambda), 0.0);
        let nh11 = C64::new(e2 + v2.norm_sqr() / (e2 - lambda), 0.0);
        let nh01 = (v1 * v2.conj()).scale(1.0 / (e2 - lambda));
        let nh10 = (v1.conj() * v2).scale(1.0 / (e1 - lambda));

        // Eqs. (32)-(33): Hermitian H_11 = 0.5*(H_NH + H_NH^H) + ((E2 - E1)/(1+q)^2) * C
        let pre = (e2 - e1) / ((1.0 + q) * (1.0 + q));
        let c00 = x1_sq * x2_sq;
        let c01 = (x1 * x2.conj()).scale(0.5 * (x2_sq - x1_sq));
        let c10 = c01.conj();
        let c11 = -x1_sq * x2_sq;

        let want = [
            [C64::new(0.5 * (nh00.re + nh00.re) + pre * c00, 0.0), (nh01 + nh10.conj()).scale(0.5) + c01.scale(pre)],
            [(nh10 + nh01.conj()).scale(0.5) + c10.scale(pre), C64::new(0.5 * (nh11.re + nh11.re) + pre * c11, 0.0)],
        ];

        for (r, row) in want.iter().enumerate() {
            for (c, &w_rc) in row.iter().enumerate() {
                let got = C64::new(res.blocks[0].h_eff_re_hz[r][c], res.blocks[0].h_eff_im_hz[r][c]);
                assert!((got - w_rc).norm() < 1e-13, "CSM Eq. (32) mismatch at ({r},{c}): got={got:?} want={w_rc:?}");
            }
        }
    }

    #[test]
    fn csm_multi_block_three_manifolds_partitions_eigenstates_cleanly() {
        // 5x5 matrix with three weakly coupled blocks of sizes [1, 2, 2].
        let diag = [0.0, 4.8, 5.1, 9.6, 10.2];
        let mut h = Dense::<C64>::zeros(5, 5);
        for (i, &d) in diag.iter().enumerate() {
            h[(i, i)] = C64::new(d, 0.0);
        }
        // Within-block coupling + weak inter-block couplings
        h[(1, 2)] = C64::new(0.12, 0.04);
        h[(2, 1)] = h[(1, 2)].conj();
        h[(3, 4)] = C64::new(0.20, -0.05);
        h[(4, 3)] = h[(3, 4)].conj();
        h[(0, 1)] = C64::new(0.08, 0.0);
        h[(1, 0)] = h[(0, 1)].conj();
        h[(2, 3)] = C64::new(0.15, 0.06);
        h[(3, 2)] = h[(2, 3)].conj();

        let res = csm_block_diagonalize_matrix(&h, &[1, 2, 2]).unwrap();
        assert_eq!(res.n_blocks, 3);
        assert_eq!(res.total_dim, 5);
        let mut seen: Vec<usize> = res.blocks.iter().flat_map(|b| b.matched_eigenstates.iter().copied()).collect();
        seen.sort_unstable();
        assert_eq!(seen, vec![0, 1, 2, 3, 4], "blocks must form a disjoint partition");
        assert!(res.max_unitarity_err < 1e-13);
        assert!(res.max_hermiticity_err_hz < 1e-13);
        assert!(res.max_isospectral_err_hz < 1e-13);
        assert!(res.global_mean_overlap > 0.99);
    }
}
