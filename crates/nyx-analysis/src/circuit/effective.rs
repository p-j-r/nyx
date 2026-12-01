// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Bare-to-dressed state labeling via rectangular Hungarian assignment, Unitary Löwdin
//! effective computational Hamiltonians (`U_eff = M S^{-1/2}`), boundary occupation diagnostics,
//! operator matrix elements (`charge`, `flux`, `cos_phi`, `sin_phi`), and exact Hellmann–Feynman
//! 1st / Sum-Over-States 2nd spectral derivatives.

use crate::circuit::assemble::{scaled_hermitian_eig, SpectrumSolution};
use crate::circuit::basis::ModeBasis;
use crate::circuit::hd::SolvedHdNode;
use crate::circuit::ir::{
    compile_derivative_ir, compile_second_derivative_ir, CircuitDerivParam, CosineProductTerm, HamiltonianIr,
};
use crate::circuit::kron_op::KronSumOperator;
use crate::circuit::transform::TransformedCircuit;
use femcore::linalg::dense::Dense;
use femcore::linalg::linop::LinearOperator;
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

    // Assemble d_eff x d_eff overlap matrix M_sub[(beta, alpha)] = <psi_{k_beta} | bare_alpha>
    let mut m_sub = Dense::<C64>::zeros(d_eff, d_eff);
    for beta in 0..d_eff {
        let k_beta = assigned_k[beta];
        for alpha in 0..d_eff {
            m_sub[(beta, alpha)] = m_mat[(alpha, k_beta)];
        }
    }

    // S = M_sub^H M_sub (Hermitian positive-semidefinite)
    let mut s_mat = Dense::<C64>::zeros(d_eff, d_eff);
    for a in 0..d_eff {
        for b in a..d_eff {
            let mut sum = C64::ZERO;
            for beta in 0..d_eff {
                sum += m_sub[(beta, a)].conj() * m_sub[(beta, b)];
            }
            s_mat[(a, b)] = sum;
            s_mat[(b, a)] = sum.conj();
        }
    }

    let (s_eigs, w_vecs) = scaled_hermitian_eig(&s_mat)?;
    let min_eig = s_eigs.first().copied().unwrap_or(0.0);
    if min_eig < LOWDIN_WARN_MIN_EIG {
        warnings.push(format!(
            "Löwdin overlap matrix min_eig(S) = {min_eig:.3e} < {LOWDIN_WARN_MIN_EIG:.1e}; computational subspace is strongly hybridized"
        ));
    }
    if min_eig <= LOWDIN_SINGULAR_MIN_EIG {
        return Ok(None);
    }

    // Compute S^{-1/2} = W diag(lam^{-1/2}) W^H
    let mut s_inv_half = Dense::<C64>::zeros(d_eff, d_eff);
    for (p, &lam) in s_eigs.iter().enumerate() {
        let scale = 1.0 / lam.sqrt();
        for a in 0..d_eff {
            for b in 0..d_eff {
                let prev = s_inv_half[(a, b)];
                s_inv_half[(a, b)] = prev + (w_vecs[(a, p)] * w_vecs[(b, p)].conj()).scale(scale);
            }
        }
    }

    // U_eff = M_sub * S^{-1/2}
    let mut u_eff = Dense::<C64>::zeros(d_eff, d_eff);
    for beta in 0..d_eff {
        for b in 0..d_eff {
            let mut acc = C64::ZERO;
            for a in 0..d_eff {
                acc += m_sub[(beta, a)] * s_inv_half[(a, b)];
            }
            u_eff[(beta, b)] = acc;
        }
    }

    let mut max_unitarity_err = 0.0_f64;
    for a in 0..d_eff {
        for b in 0..d_eff {
            let mut dot = C64::ZERO;
            for beta in 0..d_eff {
                dot += u_eff[(beta, a)].conj() * u_eff[(beta, b)];
            }
            let target = if a == b { C64::ONE } else { C64::ZERO };
            max_unitarity_err = max_unitarity_err.max((dot - target).norm());
        }
    }

    let e0 = evals_hz[0];
    let e_sub: Vec<f64> = assigned_k.iter().map(|&k| evals_hz[k] - e0).collect();
    let mut h_eff_re_hz = vec![vec![0.0_f64; d_eff]; d_eff];
    let mut h_eff_im_hz = vec![vec![0.0_f64; d_eff]; d_eff];
    let mut h_eff_raw = Dense::<C64>::zeros(d_eff, d_eff);
    for a in 0..d_eff {
        for b in 0..d_eff {
            let mut acc = C64::ZERO;
            for beta in 0..d_eff {
                acc += (u_eff[(beta, a)].conj() * u_eff[(beta, b)]).scale(e_sub[beta]);
            }
            h_eff_raw[(a, b)] = acc;
            h_eff_re_hz[a][b] = acc.re;
            h_eff_im_hz[a][b] = acc.im;
        }
    }
    let mut max_hermiticity_err_hz = 0.0_f64;
    for a in 0..d_eff {
        for b in 0..d_eff {
            let err = (h_eff_raw[(a, b)] - h_eff_raw[(b, a)].conj()).norm();
            max_hermiticity_err_hz = max_hermiticity_err_hz.max(err);
        }
    }

    Ok(Some(EffectiveHamiltonian {
        basis_labels: comp_states.iter().map(|s| format_state_label(s)).collect(),
        matched_eigenstates: assigned_k,
        min_overlap_eig: min_eig,
        max_hermiticity_err_hz,
        max_unitarity_err,
        h_eff_re_hz,
        h_eff_im_hz,
    }))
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
            matched[t_idx] = Some((k, ov_sq[t_idx][k]));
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

    for a in 0..n_sub {
        if sub_dims[a] >= 2 {
            let mut s1 = vec![0; n_sub];
            s1[a] = 1;
            if let Some(e1) = energy_of(&s1) {
                f01_hz[a] = e1 - e0;
            }
        }
        if sub_dims[a] >= 3 {
            let mut s2 = vec![0; n_sub];
            s2[a] = 2;
            if let Some(e2) = energy_of(&s2) {
                f02_hz[a] = e2 - e0;
                f12_hz[a] = f02_hz[a] - f01_hz[a];
                alpha_hz[a] = f12_hz[a] - f01_hz[a];
            }
        }
    }
    for a in 0..n_sub {
        for b in (a + 1)..n_sub {
            if sub_dims[a] >= 2 && sub_dims[b] >= 2 {
                let mut s11 = vec![0; n_sub];
                s11[a] = 1;
                s11[b] = 1;
                if let Some(e11) = energy_of(&s11) {
                    let chi = (e11 - e0) - f01_hz[a] - f01_hz[b];
                    chi_matrix_hz[a][b] = chi;
                    chi_matrix_hz[b][a] = chi;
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
                    for (alpha, &ce) in jj.coeff_ext.iter().enumerate() {
                        if ce.abs() > 1.0e-14 {
                            factors.push((alpha, bases[alpha].exp_i_phase_op(ce)?));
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
