// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Recursive multi-level Hierarchical Diagonalization (`SubsystemTree`) for multi-qubit circuits:
//! solves each leaf/child subsystem to its lowest `trunc_dim` dressed eigenstates, projects child
//! charge/phase/cosine operators accurately into dressed child eigenbases, and solves the coupled
//! parent Hamiltonian at `<= d_tot <= 65536`.

use crate::circuit::assemble::{scaled_hermitian_eig, solve_ir_spectrum, solve_ir_spectrum_targeted, SpectrumSolution};
use crate::circuit::ir::{compute_strides, CosineProductTerm, HamiltonianIr, TwoBodyTerm};
use femcore::linalg::dense::Dense;
use femcore::linalg::scalar::{Scalar, C64};
use femcore::linalg::vecops::dotc;
use nyx_physics::{EigensolverKind, Error, SubsystemTree};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

/// Convergence diagnostics returned by adaptive ML-MCTDH natural-orbital tree solve.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AdaptiveHdDiagnostics {
    pub iterations: usize,
    pub final_leaf_dims: Vec<usize>,
    pub max_discarded_natural_orbital_weight: f64,
    pub converged: bool,
}

/// Solved tree node keeping eigenvectors and projected child maps so parent derivatives/overlaps stay exact.
#[derive(Clone, Debug)]
pub struct SolvedHdNode {
    pub dims: Vec<usize>,
    pub strides: Vec<usize>,
    pub solution: SpectrumSolution,
    pub ir: HamiltonianIr,
    pub children: Vec<SolvedHdNode>,
    /// Global original mode indices owned below this node (leaf only has direct slice).
    pub owned_modes: Vec<usize>,
    /// Map from global mode index to `(child_idx, local_op_mode_idx)`.
    pub is_leaf: bool,
}

impl SolvedHdNode {
    /// Projects an arbitrary operator matching global `full_ir` dimensions through this HD tree into this node's eigenbasis!
    pub fn project_operator(&self, full_ir: &HamiltonianIr) -> Result<Dense<C64>, Error> {
        self.project_operator_inner(full_ir, true)
    }

    fn project_operator_inner(&self, full_ir: &HamiltonianIr, is_root: bool) -> Result<Dense<C64>, Error> {
        let m_out = self.solution.evecs.len();
        let ir_proj = if self.is_leaf {
            extract_leaf_ir(full_ir, &self.owned_modes)
        } else {
            // Re-express child-level operators on full_ir recursively
            let mut one_body: Vec<Dense<C64>> = self
                .children
                .iter()
                .map(|c| c.project_operator_inner(full_ir, false))
                .collect::<Result<Vec<_>, _>>()?;
            let mut two_body = Vec::new();
            let mut cosine_terms = Vec::new();

            let mut mode_owner: BTreeMap<usize, usize> = BTreeMap::new();
            for (ci, child) in self.children.iter().enumerate() {
                for &m in &child.owned_modes {
                    mode_owner.insert(m, ci);
                }
            }

            // Terms in full_ir spanning >= 2 different children within this subtree
            for tb in &full_ir.two_body {
                let (Some(&ca), Some(&cb)) = (mode_owner.get(&tb.mode_a), mode_owner.get(&tb.mode_b)) else {
                    continue;
                };
                if ca != cb {
                    let op_a = project_single_global_op(&self.children[ca], tb.mode_a, &tb.op_a)?;
                    let op_b = project_single_global_op(&self.children[cb], tb.mode_b, &tb.op_b)?;
                    two_body.push(TwoBodyTerm { mode_a: ca, mode_b: cb, op_a, op_b, coeff: tb.coeff });
                }
            }

            for ct in &full_ir.cosine_terms {
                if !ct.factors.iter().all(|(m, _)| mode_owner.contains_key(m)) {
                    continue;
                }
                let mut by_child: BTreeMap<usize, Vec<(usize, Dense<C64>)>> = BTreeMap::new();
                for &(m, ref u) in &ct.factors {
                    let ci = mode_owner[&m];
                    by_child.entry(ci).or_default().push((m, u.clone()));
                }
                if by_child.len() <= 1 {
                    // Already folded recursively inside that child's `project_operator_inner`
                    continue;
                }
                let mut macro_factors = Vec::with_capacity(by_child.len());
                for (ci, sub_factors) in by_child {
                    let p_mat = project_product_global_op(&self.children[ci], &sub_factors)?;
                    macro_factors.push((ci, p_mat));
                }
                if macro_factors.len() == 1 {
                    let (ci, u_mat) = macro_factors.into_iter().next().unwrap();
                    let pre = C64::new(ct.phase_rad.cos(), ct.phase_rad.sin()).scale(ct.coeff_hz);
                    for r in 0..u_mat.rows() {
                        for c in 0..u_mat.cols() {
                            let t1 = pre * u_mat[(r, c)];
                            let t2 = (pre * u_mat[(c, r)]).conj();
                            one_body[ci][(r, c)] += t1 + t2;
                        }
                    }
                } else {
                    cosine_terms.push(CosineProductTerm {
                        junction_name: ct.junction_name.clone(),
                        harmonic_m: ct.harmonic_m,
                        coeff_hz: ct.coeff_hz,
                        phase_rad: ct.phase_rad,
                        factors: macro_factors,
                    });
                }
            }

            let dims: Vec<usize> = self.children.iter().map(|c| c.solution.evecs.len()).collect();
            let (d_tot, strides) = compute_strides(&dims);
            HamiltonianIr { dims, strides, d_tot, const_offset_hz: 0.0, one_body, two_body, cosine_terms }
        };

        // Compute <psi_i | ir_proj | psi_j> matrix-free
        let op = crate::circuit::kron_op::KronSumOperator::new(std::sync::Arc::new(ir_proj), 0.0);
        let d_cur = self.ir.d_tot;
        let mut h_vecs = Vec::with_capacity(m_out);
        for v in &self.solution.evecs {
            let mut hv = vec![C64::ZERO; d_cur];
            <crate::circuit::kron_op::KronSumOperator as femcore::linalg::linop::LinearOperator<C64>>::apply(
                &op, v, &mut hv,
            );
            h_vecs.push(hv);
        }
        let mut out = Dense::zeros(m_out, m_out);
        let const_extra = if is_root { full_ir.const_offset_hz } else { 0.0 };
        for i in 0..m_out {
            for j in i..m_out {
                let mut val = femcore::linalg::vecops::dotc(&self.solution.evecs[i], &h_vecs[j]);
                if i == j {
                    val += C64::new(const_extra, 0.0);
                }
                out[(i, j)] = val;
                out[(j, i)] = val.conj();
            }
        }
        Ok(out)
    }
}

fn project_single_global_op(node: &SolvedHdNode, global_mode: usize, op: &Dense<C64>) -> Result<Dense<C64>, Error> {
    project_product_global_op(node, &[(global_mode, op.clone())])
}

fn project_product_global_op(node: &SolvedHdNode, factors: &[(usize, Dense<C64>)]) -> Result<Dense<C64>, Error> {
    let m_out = node.solution.evecs.len();
    let d_cur = node.ir.d_tot;
    type HdFactorSpec = (Vec<usize>, Vec<usize>, Vec<(usize, Dense<C64>)>);

    let (target_dims, target_strides, factor_mats): HdFactorSpec = if node.is_leaf {
        let mut mapped = Vec::with_capacity(factors.len());
        for &(gm, ref u) in factors {
            let local = node
                .owned_modes
                .iter()
                .position(|&m| m == gm)
                .ok_or_else(|| Error::invalid(format!("HD projection: mode {gm} not in leaf")))?;
            mapped.push((local, u.clone()));
        }
        (node.dims.clone(), node.strides.clone(), mapped)
    } else {
        let mut by_child: BTreeMap<usize, Vec<(usize, Dense<C64>)>> = BTreeMap::new();
        for &(gm, ref u) in factors {
            let ci = node
                .children
                .iter()
                .position(|ch| ch.owned_modes.contains(&gm))
                .ok_or_else(|| Error::invalid(format!("HD projection: mode {gm} not in node children")))?;
            by_child.entry(ci).or_default().push((gm, u.clone()));
        }
        let mut mapped = Vec::with_capacity(by_child.len());
        for (ci, sub) in by_child {
            mapped.push((ci, project_product_global_op(&node.children[ci], &sub)?));
        }
        (node.dims.clone(), node.strides.clone(), mapped)
    };

    // Apply pure Kronecker product of `factor_mats` over each eigenstate column
    let mut out = Dense::zeros(m_out, m_out);
    let mut act_vecs = Vec::with_capacity(m_out);
    for v in &node.solution.evecs {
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
            *wr = eval_dense_kron_row(&factor_mats, &r_idx[..k_len], &s_arr[..k_len], base, C64::ONE, v);
        }
        act_vecs.push(w);
    }
    for i in 0..m_out {
        for j in 0..m_out {
            out[(i, j)] = femcore::linalg::vecops::dotc(&node.solution.evecs[i], &act_vecs[j]);
        }
    }
    Ok(out)
}

fn eval_dense_kron_row(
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
            acc += eval_dense_kron_row(&mats[1..], &r_idx[1..], &strides[1..], base_col + c0 * s0, weight * v, x);
        }
    }
    acc
}

fn extract_leaf_ir(full_ir: &HamiltonianIr, owned_modes: &[usize]) -> HamiltonianIr {
    let dims: Vec<usize> = owned_modes.iter().map(|&m| full_ir.dims[m]).collect();
    let (d_tot, strides) = compute_strides(&dims);
    let one_body: Vec<Dense<C64>> = owned_modes.iter().map(|&m| full_ir.one_body[m].clone()).collect();
    let mut two_body = Vec::new();
    for tb in &full_ir.two_body {
        if let (Some(la), Some(lb)) =
            (owned_modes.iter().position(|&m| m == tb.mode_a), owned_modes.iter().position(|&m| m == tb.mode_b))
        {
            two_body.push(TwoBodyTerm {
                mode_a: la,
                mode_b: lb,
                op_a: tb.op_a.clone(),
                op_b: tb.op_b.clone(),
                coeff: tb.coeff,
            });
        }
    }
    let mut cosine_terms = Vec::new();
    for ct in &full_ir.cosine_terms {
        if ct.factors.iter().all(|(m, _)| owned_modes.contains(m)) {
            let factors = ct
                .factors
                .iter()
                .map(|(m, u)| (owned_modes.iter().position(|&x| x == *m).unwrap(), u.clone()))
                .collect();
            cosine_terms.push(CosineProductTerm {
                junction_name: ct.junction_name.clone(),
                harmonic_m: ct.harmonic_m,
                coeff_hz: ct.coeff_hz,
                phase_rad: ct.phase_rad,
                factors,
            });
        }
    }
    HamiltonianIr { dims, strides, d_tot, const_offset_hz: 0.0, one_body, two_body, cosine_terms }
}

fn mat_vec_expect(op: &Dense<C64>, psi: &[C64]) -> C64 {
    let d = psi.len();
    let mut tmp = vec![C64::ZERO; d];
    for r in 0..d {
        let mut s = C64::ZERO;
        for c in 0..d {
            s += op[(r, c)] * psi[c];
        }
        tmp[r] = s;
    }
    dotc(psi, &tmp)
}

fn fold_1body_cosine(dst: &mut Dense<C64>, u_mat: &Dense<C64>, pre: C64) {
    for r in 0..u_mat.rows() {
        for c in 0..u_mat.cols() {
            let t1 = pre * u_mat[(r, c)];
            let t2 = (pre * u_mat[(c, r)]).conj();
            dst[(r, c)] += t1 + t2;
        }
    }
}

/// Computes 2-pass self-consistent 1D Hartree eigenbases across all modes so sheared
/// multi-mode cosine and two-body couplings inform both HD truncation and state labeling.
pub(crate) fn compute_mode_mean_field_eigenbases(full_ir: &HamiltonianIr) -> Result<Vec<Dense<C64>>, Error> {
    let n_modes = full_ir.dims.len();
    let mut bases = Vec::with_capacity(n_modes);
    let mut gnd: Vec<Vec<C64>> = Vec::with_capacity(n_modes);
    for m in 0..n_modes {
        let d = full_ir.dims[m];
        let (_, ev) = scaled_hermitian_eig(&full_ir.one_body[m])?;
        gnd.push((0..d).map(|r| ev[(r, 0)]).collect());
        bases.push(ev);
    }

    for _pass in 0..2 {
        for m in 0..n_modes {
            let d = full_ir.dims[m];
            let mut h1 = full_ir.one_body[m].clone();
            for tb in &full_ir.two_body {
                if tb.mode_a == m {
                    let w = mat_vec_expect(&tb.op_b, &gnd[tb.mode_b]).re * tb.coeff;
                    for r in 0..d {
                        for c in 0..d {
                            h1[(r, c)] += tb.op_a[(r, c)].scale(w);
                        }
                    }
                } else if tb.mode_b == m {
                    let w = mat_vec_expect(&tb.op_a, &gnd[tb.mode_a]).re * tb.coeff;
                    for r in 0..d {
                        for c in 0..d {
                            h1[(r, c)] += tb.op_b[(r, c)].scale(w);
                        }
                    }
                }
            }
            for ct in &full_ir.cosine_terms {
                let mut u_m_opt = None;
                let mut ext_prod = C64::ONE;
                for &(fm, ref u_f) in &ct.factors {
                    if fm == m {
                        u_m_opt = Some(u_f);
                    } else {
                        ext_prod *= mat_vec_expect(u_f, &gnd[fm]);
                    }
                }
                if let Some(u_m) = u_m_opt {
                    if ext_prod.norm() > 1.0e-12 {
                        let pre = C64::new(ct.phase_rad.cos(), ct.phase_rad.sin()).scale(ct.coeff_hz) * ext_prod;
                        fold_1body_cosine(&mut h1, u_m, pre);
                    }
                }
            }
            let (_, ev) = scaled_hermitian_eig(&h1)?;
            gnd[m] = (0..d).map(|r| ev[(r, 0)]).collect();
            bases[m] = ev;
        }
    }

    Ok(bases)
}

/// Computes 2-pass self-consistent 1D Hartree ground states `|0_m>` across all modes.
fn compute_mode_ground_states(full_ir: &HamiltonianIr) -> Result<Vec<Vec<C64>>, Error> {
    let bases = compute_mode_mean_field_eigenbases(full_ir)?;
    Ok(bases.into_iter().map(|ev| (0..ev.rows()).map(|r| ev[(r, 0)]).collect()).collect())
}

/// Augments `extract_leaf_ir` with mean-field expectations of external modes for better leaf basis choice.
fn build_surrogate_leaf_ir(full_ir: &HamiltonianIr, owned_modes: &[usize], gnd: &[Vec<C64>]) -> HamiltonianIr {
    let mut ir = extract_leaf_ir(full_ir, owned_modes);
    for tb in &full_ir.two_body {
        let pa = owned_modes.iter().position(|&m| m == tb.mode_a);
        let pb = owned_modes.iter().position(|&m| m == tb.mode_b);
        match (pa, pb) {
            (Some(la), None) => {
                let w = mat_vec_expect(&tb.op_b, &gnd[tb.mode_b]).re * tb.coeff;
                for r in 0..ir.dims[la] {
                    for c in 0..ir.dims[la] {
                        ir.one_body[la][(r, c)] += tb.op_a[(r, c)].scale(w);
                    }
                }
            }
            (None, Some(lb)) => {
                let w = mat_vec_expect(&tb.op_a, &gnd[tb.mode_a]).re * tb.coeff;
                for r in 0..ir.dims[lb] {
                    for c in 0..ir.dims[lb] {
                        ir.one_body[lb][(r, c)] += tb.op_b[(r, c)].scale(w);
                    }
                }
            }
            _ => {}
        }
    }

    for ct in &full_ir.cosine_terms {
        let mut in_factors = Vec::new();
        let mut ext_prod = C64::ONE;
        let mut has_ext = false;
        for &(fm, ref u_f) in &ct.factors {
            if let Some(lm) = owned_modes.iter().position(|&m| m == fm) {
                in_factors.push((lm, u_f.clone()));
            } else {
                has_ext = true;
                ext_prod *= mat_vec_expect(u_f, &gnd[fm]);
            }
        }
        if !in_factors.is_empty() && has_ext && ext_prod.norm() > 1.0e-12 {
            let pre = C64::new(ct.phase_rad.cos(), ct.phase_rad.sin()).scale(ct.coeff_hz) * ext_prod;
            if in_factors.len() == 1 {
                let (lm, u_mat) = in_factors.into_iter().next().unwrap();
                fold_1body_cosine(&mut ir.one_body[lm], &u_mat, pre);
            } else {
                ir.cosine_terms.push(CosineProductTerm {
                    junction_name: ct.junction_name.clone(),
                    harmonic_m: ct.harmonic_m,
                    coeff_hz: ct.coeff_hz * ext_prod.norm(),
                    phase_rad: ct.phase_rad + ext_prod.arg(),
                    factors: in_factors,
                });
            }
        }
    }

    ir
}

/// Validates that `tree` covers every mode `0..n_modes` once with disjoint leaves.
pub fn validate_hierarchy(tree: &SubsystemTree, n_modes: usize) -> Result<(), Error> {
    let mut seen = BTreeSet::new();
    fn walk(t: &SubsystemTree, n_modes: usize, seen: &mut BTreeSet<usize>) -> Result<(), Error> {
        match t {
            SubsystemTree::Leaf { modes, trunc_dim } => {
                if modes.is_empty() {
                    return Err(Error::invalid("SubsystemTree::Leaf must own at least one mode"));
                }
                if trunc_dim.is_some_and(|d| d == 0) {
                    return Err(Error::invalid("SubsystemTree::Leaf trunc_dim must be >= 1"));
                }
                for &m in modes {
                    if m >= n_modes {
                        return Err(Error::invalid(format!(
                            "SubsystemTree mode index {m} out of range (n_modes={n_modes})"
                        )));
                    }
                    if !seen.insert(m) {
                        return Err(Error::invalid(format!("SubsystemTree duplicates mode {m}")));
                    }
                }
            }
            SubsystemTree::Node { children, trunc_dim } => {
                if children.len() < 2 {
                    return Err(Error::invalid("SubsystemTree::Node must combine at least 2 children"));
                }
                if *trunc_dim == 0 {
                    return Err(Error::invalid("SubsystemTree::Node trunc_dim must be >= 1"));
                }
                for c in children {
                    walk(c, n_modes, seen)?;
                }
            }
        }
        Ok(())
    }
    walk(tree, n_modes, &mut seen)?;
    if seen.len() != n_modes {
        return Err(Error::invalid(format!("SubsystemTree covers {} of {n_modes} transformed modes", seen.len())));
    }
    Ok(())
}

/// Builds a static 1-mode-per-leaf default tree when a flat product exceeds `65536`.
pub fn default_static_hierarchy(full_ir: &HamiltonianIr, n_evals: usize) -> SubsystemTree {
    let n = full_ir.dims.len();
    let per_mode = ((65536.0_f64).powf(1.0 / (n.max(1) as f64)).floor() as usize).clamp(4, 12);
    let children = (0..n)
        .map(|m| SubsystemTree::Leaf { modes: vec![m], trunc_dim: Some(per_mode.min(full_ir.dims[m])) })
        .collect();
    SubsystemTree::Node { children, trunc_dim: n_evals }
}

/// Recursively solves `full_ir` following `tree`, returning the solved root node and spectrum.
pub fn solve_hierarchical(
    full_ir: &HamiltonianIr,
    tree: &SubsystemTree,
    n_evals: usize,
    solver_kind: EigensolverKind,
    tol: f64,
    is_root: bool,
) -> Result<SolvedHdNode, Error> {
    solve_hierarchical_targeted(full_ir, tree, n_evals, solver_kind, tol, is_root, None)
}

/// Recursively solves `full_ir` following `tree`, optionally targeting `target_energy_hz` at the root level.
pub fn solve_hierarchical_targeted(
    full_ir: &HamiltonianIr,
    tree: &SubsystemTree,
    n_evals: usize,
    solver_kind: EigensolverKind,
    tol: f64,
    is_root: bool,
    target_energy_hz: Option<f64>,
) -> Result<SolvedHdNode, Error> {
    let gnd = compute_mode_ground_states(full_ir)?;
    solve_hierarchical_with_gs(full_ir, tree, n_evals, solver_kind, tol, is_root, target_energy_hz, &gnd)
}

#[allow(clippy::too_many_arguments)]
fn solve_hierarchical_with_gs(
    full_ir: &HamiltonianIr,
    tree: &SubsystemTree,
    n_evals: usize,
    solver_kind: EigensolverKind,
    tol: f64,
    is_root: bool,
    target_energy_hz: Option<f64>,
    gnd: &[Vec<C64>],
) -> Result<SolvedHdNode, Error> {
    match tree {
        SubsystemTree::Leaf { modes, trunc_dim } => {
            let mut leaf_ir = extract_leaf_ir(full_ir, modes);
            if is_root {
                leaf_ir.const_offset_hz = full_ir.const_offset_hz;
            }
            let keep = if is_root { n_evals } else { trunc_dim.unwrap_or(leaf_ir.d_tot) };
            let basis_ir = if is_root { leaf_ir.clone() } else { build_surrogate_leaf_ir(full_ir, modes, gnd) };
            let sol = if is_root {
                solve_ir_spectrum_targeted(&basis_ir, keep, solver_kind, tol, target_energy_hz)?
            } else {
                solve_ir_spectrum(&basis_ir, keep, solver_kind, tol)?
            };
            Ok(SolvedHdNode {
                dims: leaf_ir.dims.clone(),
                strides: leaf_ir.strides.clone(),
                solution: sol,
                ir: leaf_ir,
                children: Vec::new(),
                owned_modes: modes.clone(),
                is_leaf: true,
            })
        }
        SubsystemTree::Node { children, trunc_dim } => {
            let mut solved_children = Vec::with_capacity(children.len());
            for child in children {
                let sc = solve_hierarchical_with_gs(full_ir, child, n_evals, solver_kind, tol, false, None, gnd)?;
                solved_children.push(sc);
            }
            let mut owned_modes = Vec::new();
            let mut mode_owner = BTreeMap::new();
            let mut dims = Vec::with_capacity(solved_children.len());
            let mut one_body = Vec::with_capacity(solved_children.len());
            for (ci, sc) in solved_children.iter().enumerate() {
                owned_modes.extend_from_slice(&sc.owned_modes);
                for &m in &sc.owned_modes {
                    mode_owner.insert(m, ci);
                }
                dims.push(sc.solution.evecs.len());
                // Project exact true subtree operator into child's optimal dressed basis `sc.solution.evecs`
                one_body.push(sc.project_operator_inner(full_ir, false)?);
            }

            let (d_tot, strides) = compute_strides(&dims);
            let mut two_body = Vec::new();
            for tb in &full_ir.two_body {
                let (Some(&ca), Some(&cb)) = (mode_owner.get(&tb.mode_a), mode_owner.get(&tb.mode_b)) else {
                    continue;
                };
                if ca != cb {
                    let op_a = project_single_global_op(&solved_children[ca], tb.mode_a, &tb.op_a)?;
                    let op_b = project_single_global_op(&solved_children[cb], tb.mode_b, &tb.op_b)?;
                    two_body.push(TwoBodyTerm { mode_a: ca, mode_b: cb, op_a, op_b, coeff: tb.coeff });
                }
            }

            let mut cosine_terms = Vec::new();
            for ct in &full_ir.cosine_terms {
                if !ct.factors.iter().all(|(m, _)| mode_owner.contains_key(m)) {
                    continue;
                }
                let mut by_child: BTreeMap<usize, Vec<(usize, Dense<C64>)>> = BTreeMap::new();
                for &(m, ref u) in &ct.factors {
                    let ci = mode_owner[&m];
                    by_child.entry(ci).or_default().push((m, u.clone()));
                }
                if by_child.len() <= 1 {
                    continue;
                }
                let mut macro_factors = Vec::with_capacity(by_child.len());
                for (ci, sub) in by_child {
                    macro_factors.push((ci, project_product_global_op(&solved_children[ci], &sub)?));
                }
                cosine_terms.push(CosineProductTerm {
                    junction_name: ct.junction_name.clone(),
                    harmonic_m: ct.harmonic_m,
                    coeff_hz: ct.coeff_hz,
                    phase_rad: ct.phase_rad,
                    factors: macro_factors,
                });
            }

            let parent_ir = HamiltonianIr {
                dims: dims.clone(),
                strides: strides.clone(),
                d_tot,
                const_offset_hz: if is_root { full_ir.const_offset_hz } else { 0.0 },
                one_body,
                two_body,
                cosine_terms,
            };
            let basis_ir = if is_root {
                parent_ir.clone()
            } else {
                let mut surr = parent_ir.clone();
                for ct in &full_ir.cosine_terms {
                    let mut by_child: BTreeMap<usize, Vec<(usize, Dense<C64>)>> = BTreeMap::new();
                    let mut ext_prod = C64::ONE;
                    let mut has_ext = false;
                    for &(m, ref u) in &ct.factors {
                        if let Some(&ci) = mode_owner.get(&m) {
                            by_child.entry(ci).or_default().push((m, u.clone()));
                        } else {
                            has_ext = true;
                            ext_prod *= mat_vec_expect(u, &gnd[m]);
                        }
                    }
                    if !by_child.is_empty() && has_ext && ext_prod.norm() > 1.0e-12 {
                        let mut macro_factors = Vec::with_capacity(by_child.len());
                        for (ci, sub) in by_child {
                            macro_factors.push((ci, project_product_global_op(&solved_children[ci], &sub)?));
                        }
                        if macro_factors.len() == 1 {
                            let (ci, u_mat) = macro_factors.into_iter().next().unwrap();
                            let pre = C64::new(ct.phase_rad.cos(), ct.phase_rad.sin()).scale(ct.coeff_hz) * ext_prod;
                            fold_1body_cosine(&mut surr.one_body[ci], &u_mat, pre);
                        } else {
                            surr.cosine_terms.push(CosineProductTerm {
                                junction_name: ct.junction_name.clone(),
                                harmonic_m: ct.harmonic_m,
                                coeff_hz: ct.coeff_hz * ext_prod.norm(),
                                phase_rad: ct.phase_rad + ext_prod.arg(),
                                factors: macro_factors,
                            });
                        }
                    }
                }
                surr
            };
            let keep = if is_root { n_evals } else { *trunc_dim };
            let sol = if is_root {
                solve_ir_spectrum_targeted(&basis_ir, keep, solver_kind, tol, target_energy_hz)?
            } else {
                solve_ir_spectrum(&basis_ir, keep, solver_kind, tol)?
            };
            Ok(SolvedHdNode {
                dims,
                strides,
                solution: sol,
                ir: parent_ir,
                children: solved_children,
                owned_modes,
                is_leaf: false,
            })
        }
    }
}

fn child_tail_natural_orbital_weights(root: &SolvedHdNode, n_states: usize) -> Result<Vec<f64>, Error> {
    if root.is_leaf {
        return Ok(vec![0.0]);
    }
    let n_children = root.ir.dims.len();
    let n_vecs = n_states.min(root.solution.evecs.len()).max(1);
    let mut weights = Vec::with_capacity(n_children);

    for ci in 0..n_children {
        let d_c = root.ir.dims[ci];
        let stride_c = root.ir.strides[ci];
        let d_tot = root.ir.d_tot;
        let block = d_c * stride_c;
        let mut rho_c = Dense::<C64>::zeros(d_c, d_c);
        let norm = 1.0 / (n_vecs as f64);

        for psi in root.solution.evecs.iter().take(n_vecs) {
            if psi.len() != d_tot {
                continue;
            }
            for outer in (0..d_tot).step_by(block) {
                for inner in 0..stride_c {
                    let base = outer + inner;
                    for a in 0..d_c {
                        let pa = psi[base + a * stride_c];
                        for b in 0..d_c {
                            let pb = psi[base + b * stride_c];
                            rho_c[(a, b)] += (pa * pb.conj()).scale(norm);
                        }
                    }
                }
            }
        }
        // Symmetrize Hermitian reduced density matrix
        for a in 0..d_c {
            rho_c[(a, a)] = C64::new(rho_c[(a, a)].re, 0.0);
            for b in (a + 1)..d_c {
                let avg = (rho_c[(a, b)] + rho_c[(b, a)].conj()).scale(0.5);
                rho_c[(a, b)] = avg;
                rho_c[(b, a)] = avg.conj();
            }
        }
        let (eigs, _) = scaled_hermitian_eig(&rho_c)?;
        weights.push(eigs.first().copied().unwrap_or(0.0).max(0.0));
    }
    Ok(weights)
}

fn collect_leaf_dims(tree: &SubsystemTree, full_ir: &HamiltonianIr, out: &mut Vec<usize>) {
    match tree {
        SubsystemTree::Leaf { modes, trunc_dim } => {
            let max_d: usize = modes.iter().map(|&m| full_ir.dims[m]).product();
            out.push(trunc_dim.unwrap_or(max_d).min(max_d));
        }
        SubsystemTree::Node { children, .. } => {
            for ch in children {
                collect_leaf_dims(ch, full_ir, out);
            }
        }
    }
}

fn refine_subtree_trunc_dims(
    tree: &mut SubsystemTree,
    full_ir: &HamiltonianIr,
    need_refine: bool,
    bumped: &mut bool,
) -> usize {
    match tree {
        SubsystemTree::Leaf { modes, trunc_dim } => {
            let max_d: usize = modes.iter().map(|&m| full_ir.dims[m]).product();
            let cur = trunc_dim.unwrap_or(max_d).min(max_d);
            if need_refine && cur < max_d {
                let next = (cur + 4).min(max_d);
                *trunc_dim = Some(next);
                *bumped = true;
                next
            } else {
                cur
            }
        }
        SubsystemTree::Node { children, trunc_dim } => {
            let mut max_prod = 1usize;
            for ch in children.iter_mut() {
                max_prod = max_prod.saturating_mul(refine_subtree_trunc_dims(ch, full_ir, need_refine, bumped));
            }
            if need_refine && *trunc_dim < max_prod {
                let next = (*trunc_dim + 4).min(max_prod);
                *trunc_dim = next;
                *bumped = true;
            }
            *trunc_dim
        }
    }
}

/// Solves a hierarchical ML-MCTDH tree adaptively by monitoring the least-occupied natural orbital
/// weight in each child's reduced density matrix and expanding leaf/branch truncations until
/// `max_discarded_natural_orbital_weight <= natural_orbital_tol` or `max_iters` is reached.
#[allow(clippy::too_many_arguments)]
pub fn solve_adaptive_ml_mctdh(
    full_ir: &HamiltonianIr,
    initial_tree: &SubsystemTree,
    n_evals: usize,
    solver_kind: EigensolverKind,
    tol: f64,
    target_energy_hz: Option<f64>,
    natural_orbital_tol: f64,
    max_iters: usize,
) -> Result<(SolvedHdNode, AdaptiveHdDiagnostics), Error> {
    if !natural_orbital_tol.is_finite() || natural_orbital_tol < 0.0 {
        return Err(Error::invalid("natural_orbital_tol must be finite and >= 0"));
    }
    let mut tree = initial_tree.clone();
    let max_it = max_iters.max(1);
    let mut last_root: Option<SolvedHdNode> = None;
    let mut last_tail = 0.0_f64;
    let mut iters_run = 0usize;

    for iter in 0..max_it {
        iters_run = iter + 1;
        let root = solve_hierarchical_targeted(full_ir, &tree, n_evals, solver_kind, tol, true, target_energy_hz)?;
        let tails = child_tail_natural_orbital_weights(&root, n_evals)?;
        last_tail = tails.iter().copied().fold(0.0_f64, f64::max);

        if last_tail <= natural_orbital_tol || iter + 1 == max_it {
            last_root = Some(root);
            break;
        }

        let mut bumped = false;
        if let SubsystemTree::Node { children, .. } = &mut tree {
            for (ci, ch) in children.iter_mut().enumerate() {
                let need = tails.get(ci).copied().unwrap_or(0.0) > natural_orbital_tol;
                refine_subtree_trunc_dims(ch, full_ir, need, &mut bumped);
            }
        } else {
            last_root = Some(root);
            break;
        }

        if !bumped {
            last_root = Some(root);
            break;
        }
        last_root = Some(root);
    }

    let root = last_root.ok_or_else(|| Error::invalid("adaptive ML-MCTDH failed to produce a solved root node"))?;
    let mut final_leaf_dims = Vec::new();
    collect_leaf_dims(&tree, full_ir, &mut final_leaf_dims);
    let converged = last_tail <= natural_orbital_tol;

    Ok((
        root,
        AdaptiveHdDiagnostics {
            iterations: iters_run,
            final_leaf_dims,
            max_discarded_natural_orbital_weight: last_tail,
            converged,
        },
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circuit::basis::build_mode_bases;
    use crate::circuit::ir::compile_hamiltonian_ir;
    use crate::circuit::transform::transform_circuit;
    use nyx_physics::{CircuitBasisConfig, CircuitBranch, CircuitBranchKind, CircuitSpec, ExtendedBasis};

    #[test]
    fn adaptive_ml_mctdh_grows_leaf_truncation_by_natural_orbital_weights() {
        // Two strongly coupled transmon/oscillator modes where 4-state truncation discards noticeable NO weight
        let spec = CircuitSpec {
            branches: vec![
                CircuitBranch {
                    name: "C1".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 80.0e-15 },
                },
                CircuitBranch {
                    name: "L1".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 14.0e-9 },
                },
                CircuitBranch {
                    name: "C2".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 80.0e-15 },
                },
                CircuitBranch {
                    name: "L2".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 13.5e-9 },
                },
                CircuitBranch {
                    name: "JJ12".into(),
                    node_a: "1".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 12.0e9, c_j_f: 35.0e-15, harmonics: vec![] },
                },
            ],
            basis: CircuitBasisConfig {
                extended_basis: ExtendedBasis::Harmonic,
                n_ho_cut: 10,
                n_evals: 4,
                ..Default::default()
            },
            ..Default::default()
        };
        let tc = transform_circuit(&spec).unwrap();
        let bases = build_mode_bases(&tc, &spec).unwrap();
        let ir = compile_hamiltonian_ir(&tc, &bases).unwrap();
        let init_tree = SubsystemTree::Node {
            children: vec![
                SubsystemTree::Leaf { modes: vec![0], trunc_dim: Some(3) },
                SubsystemTree::Leaf { modes: vec![1], trunc_dim: Some(3) },
            ],
            trunc_dim: 4,
        };
        let (root, diag) =
            solve_adaptive_ml_mctdh(&ir, &init_tree, 4, EigensolverKind::Dense, 1.0e-11, None, 1.0e-4, 4).unwrap();
        assert!(diag.iterations >= 2, "expected adaptive refinement iterations >= 2, got {:?}", diag);
        assert!(diag.final_leaf_dims.iter().any(|&d| d > 3), "expected at least one leaf dim to grow: {:?}", diag);
        assert!(diag.max_discarded_natural_orbital_weight < 1.0e-4, "expected converged tail weight: {:?}", diag);
        assert!(diag.converged);
        assert_eq!(root.solution.evals_hz.len(), 4);
    }
}
