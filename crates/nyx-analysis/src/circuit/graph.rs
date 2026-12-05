// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Circuit graph assembly, fundamental loops, capacitance/inductance matrices, and You–Sauls–Koch irrotational flux grouping.

use crate::epr::PHI0;
use crate::epr::PLANCK_H;
use femcore::linalg::driver::pinv_f64;
use nyx_physics::{validate_circuit_spec, CircuitBranchKind, CircuitSpec, Error, FluxGrouping};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

#[derive(Clone, Debug)]
pub struct IndLoop {
    pub name: String,
    pub closure_branch: usize,
    pub branch_weights: Vec<i8>,
    pub phi_ext_rad: f64,
}

#[derive(Clone, Debug)]
pub struct JunctionTerm {
    pub branch_idx: usize,
    pub name: String,
    pub edge_vec: Vec<i128>,
    pub phi_e_rad: f64,
    /// Multi-harmonic couplings `(m, E_{J,m})` in Hz (`E_{J,m}` may be negative).
    pub harmonics: Vec<(u32, f64)>,
}

/// Assembled reduced nodal circuit graph (after choosing reference ground node).
#[derive(Clone, Debug)]
pub struct CircuitGraph {
    pub node_names: Vec<String>,
    pub ground_idx: usize,
    pub active_nodes: Vec<usize>,
    pub branch_names: Vec<String>,
    /// Branch-to-active-node incidence matrix (`n_branches x n_active`), `phi_b = theta_a - theta_b`.
    pub w_nodes: Vec<Vec<i128>>,
    /// Branch capacitances (F) per branch (`Capacitor::c_f` or `Junction::c_j_f`).
    pub c_br_f: Vec<f64>,
    /// Indices of pure linear `Inductor` branches in original branch list.
    pub ind_branches: Vec<usize>,
    /// Linear inductor inverse inductance matrix `L_br^{-1}` (`n_ind x n_ind`, 1/H).
    pub l_br_inv: Vec<Vec<f64>>,
    /// Branch external flux distribution `B` (`n_branches x n_ind_loops`) with `K_loop * B = I`.
    pub b_flux: Vec<Vec<f64>>,
    /// Max Frobenius norm of `W^T C_br B` measuring irrotational gauge orthogonality.
    pub irrotational_leakage: f64,
    pub loops: Vec<IndLoop>,
    pub junctions: Vec<JunctionTerm>,
    /// Active node capacitance matrix `W^T diag(c_br) W` (F).
    pub c_nodal_f: Vec<Vec<f64>>,
    /// Active node shunt/branch conductance matrix `W^T diag(g_br) W` (Siemens).
    pub g_nodal_s: Vec<Vec<f64>>,
    /// Per-branch conductances `1 / R` or `1 / Z_0` (Siemens, zero for lossless elements).
    pub g_br_s: Vec<f64>,
    /// Active node inverse inductance matrix `W_ind^T L_br^{-1} W_ind` (1/H).
    pub l_nodal_inv_h: Vec<Vec<f64>>,
    /// Linear flux bias energy vector `h_flux_hz = phi0_2pi^2 / h * (W_ind^T L_br^{-1} phi_e_ind)` (Hz).
    pub h_flux_hz: Vec<f64>,
    /// Constant scalar inductive flux shift energy `0.5 * phi0_2pi^2 / h * phi_e_ind^T L_br^{-1} phi_e_ind` (Hz).
    pub e_flux_const_hz: f64,
    /// Skew-symmetric nodal gyration admittance matrix `Y_G` (`n_act x n_act`, Siemens).
    pub y_gyr_s: Vec<Vec<f64>>,
    /// Gyrator port incidence rows (`2 * n_gyr x n_act`) identifying gyrator-coupled active coordinates.
    pub w_gyr: Vec<Vec<i128>>,
}

fn dense_sym_inv_pd(a: &[Vec<f64>], ctx: &str) -> Result<Vec<Vec<f64>>, Error> {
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
    let (eigs, vecs) = femcore::linalg::driver::dense_eigh(&flat, n).map_err(Error::from_kernel)?;
    let max_e = eigs.iter().copied().fold(0.0_f64, f64::max);
    if max_e <= 0.0 || eigs[0] <= 1.0e-12 * max_e {
        return Err(Error::invalid(format!("{ctx} matrix is not positive definite (min_eig={:.3e})", eigs[0] * scale)));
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

/// Builds the reduced nodal circuit matrices, fundamental inductive loops, and irrotational flux assignment.
pub fn build_circuit_graph(spec: &CircuitSpec) -> Result<CircuitGraph, Error> {
    validate_circuit_spec(spec)?;

    let mut node_set = BTreeSet::new();
    for b in &spec.branches {
        node_set.insert(b.node_a.clone());
        node_set.insert(b.node_b.clone());
    }
    for g in &spec.gyrators {
        node_set.insert(g.port1_a.clone());
        node_set.insert(g.port1_b.clone());
        node_set.insert(g.port2_a.clone());
        node_set.insert(g.port2_b.clone());
    }
    let node_names: Vec<String> = node_set.into_iter().collect();
    let n_nodes = node_names.len();
    let node_idx_of: BTreeMap<&str, usize> = node_names.iter().enumerate().map(|(i, s)| (s.as_str(), i)).collect();

    let ground_idx = if let Some(ref g) = spec.ground_node {
        *node_idx_of.get(g.as_str()).ok_or_else(|| Error::invalid(format!("unknown ground_node '{g}'")))?
    } else if let Some(&i) = node_idx_of.get("0") {
        i
    } else if let Some(&i) = node_idx_of.get("gnd") {
        i
    } else {
        0
    };

    let active_nodes: Vec<usize> = (0..n_nodes).filter(|&i| i != ground_idx).collect();
    let n_act = active_nodes.len();
    let mut act_pos = vec![usize::MAX; n_nodes];
    for (pos, &node_i) in active_nodes.iter().enumerate() {
        act_pos[node_i] = pos;
    }

    let n_br = spec.branches.len();
    let mut w_nodes = vec![vec![0i128; n_act]; n_br];
    let mut c_br_f = vec![0.0_f64; n_br];
    let mut g_br_s = vec![0.0_f64; n_br];
    let mut branch_names = Vec::with_capacity(n_br);
    let mut branch_endpoints = Vec::with_capacity(n_br);
    let mut branch_idx_of = BTreeMap::new();
    let mut ind_branches = Vec::new();
    let mut ind_pos_of_branch = vec![usize::MAX; n_br];

    for (bi, b) in spec.branches.iter().enumerate() {
        let ia = node_idx_of[b.node_a.as_str()];
        let ib = node_idx_of[b.node_b.as_str()];
        if ia != ground_idx {
            w_nodes[bi][act_pos[ia]] += 1;
        }
        if ib != ground_idx {
            w_nodes[bi][act_pos[ib]] -= 1;
        }
        branch_names.push(b.name.clone());
        branch_endpoints.push((ia, ib));
        branch_idx_of.insert(b.name.as_str(), bi);
        match &b.kind {
            CircuitBranchKind::Capacitor { c_f } => {
                c_br_f[bi] = *c_f;
            }
            CircuitBranchKind::Inductor { .. } => {
                ind_pos_of_branch[bi] = ind_branches.len();
                ind_branches.push(bi);
            }
            CircuitBranchKind::Junction { c_j_f, .. } => {
                c_br_f[bi] = *c_j_f;
            }
            CircuitBranchKind::Resistor { r_ohm } => {
                g_br_s[bi] = 1.0 / *r_ohm;
            }
            CircuitBranchKind::Port { z0_ohm } => {
                g_br_s[bi] = 1.0 / *z0_ohm;
            }
        }
    }

    // Build inductive branch inductance matrix L_br (diagonal L_i + symmetric M_ij)
    let n_ind = ind_branches.len();
    let mut l_br = vec![vec![0.0_f64; n_ind]; n_ind];
    for (p, &bi) in ind_branches.iter().enumerate() {
        if let CircuitBranchKind::Inductor { l_h } = &spec.branches[bi].kind {
            l_br[p][p] = *l_h;
        }
    }
    for mi in &spec.mutual_inductances {
        let ba = branch_idx_of[mi.branch_a.as_str()];
        let bb = branch_idx_of[mi.branch_b.as_str()];
        let pa = ind_pos_of_branch[ba];
        let pb = ind_pos_of_branch[bb];
        l_br[pa][pb] = mi.m_h;
        l_br[pb][pa] = mi.m_h;
    }
    let l_br_inv = dense_sym_inv_pd(&l_br, "branch inductance")?;

    // Spanning tree prioritizing Inductor (0), Junction (1), Capacitor (2)
    // Spanning tree prioritizing Inductor (0) < Junction (1) < Capacitor (2); exclude dissipative Resistor/Port branches
    let mut sorted_edges: Vec<(u8, usize)> = (0..n_br)
        .filter_map(|bi| {
            let prio = match spec.branches[bi].kind {
                CircuitBranchKind::Inductor { .. } => Some(0),
                CircuitBranchKind::Junction { .. } => Some(1),
                CircuitBranchKind::Capacitor { .. } => Some(2),
                CircuitBranchKind::Resistor { .. } | CircuitBranchKind::Port { .. } => None,
            }?;
            Some((prio, bi))
        })
        .collect();
    sorted_edges.sort();

    let mut dsu: Vec<usize> = (0..n_nodes).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    let mut in_tree = vec![false; n_br];
    let mut tree_adj: Vec<Vec<(usize, usize, i8)>> = vec![Vec::new(); n_nodes];
    for &(_, bi) in &sorted_edges {
        let (u, v) = branch_endpoints[bi];
        let ru = find(&mut dsu, u);
        let rv = find(&mut dsu, v);
        if ru != rv {
            dsu[ru] = rv;
            in_tree[bi] = true;
            // Forward orientation b: u -> v (+1 along u->v corresponds to theta_u - theta_v)
            tree_adj[u].push((v, bi, 1));
            tree_adj[v].push((u, bi, -1));
        }
    }

    // Extract fundamental cycles for every closure edge; retain purely inductive/JJ loops
    let mut loops = Vec::new();
    for &(_, c_bi) in &sorted_edges {
        if in_tree[c_bi] {
            continue;
        }
        if !matches!(spec.branches[c_bi].kind, CircuitBranchKind::Inductor { .. } | CircuitBranchKind::Junction { .. })
        {
            continue;
        }
        let (u_c, v_c) = branch_endpoints[c_bi];
        // BFS tree path from v_c to u_c so closure c_bi (u_c -> v_c) + path (v_c -> u_c) forms closed loop
        let mut parent: Vec<Option<(usize, usize, i8)>> = vec![None; n_nodes];
        let mut queue = std::collections::VecDeque::new();
        queue.push_back(v_c);
        parent[v_c] = Some((v_c, usize::MAX, 0));
        while let Some(cur) = queue.pop_front() {
            if cur == u_c {
                break;
            }
            for &(nxt, e_idx, dir) in &tree_adj[cur] {
                if parent[nxt].is_none() {
                    parent[nxt] = Some((cur, e_idx, dir));
                    queue.push_back(nxt);
                }
            }
        }
        let mut weights = vec![0i8; n_br];
        weights[c_bi] = 1;
        let mut cur = u_c;
        let mut inductive_only = true;
        while cur != v_c {
            let Some((prev, e_idx, dir)) = parent[cur] else {
                inductive_only = false;
                break;
            };
            if !matches!(
                spec.branches[e_idx].kind,
                CircuitBranchKind::Inductor { .. } | CircuitBranchKind::Junction { .. }
            ) {
                inductive_only = false;
                break;
            }
            weights[e_idx] = dir;
            cur = prev;
        }
        if inductive_only {
            let l_idx = loops.len();
            loops.push(IndLoop {
                name: format!("loop_{l_idx}"),
                closure_branch: c_bi,
                branch_weights: weights,
                phi_ext_rad: 0.0,
            });
        }
    }

    // Resolve external flux biases into loops
    for (k, &val_phi0) in &spec.loop_flux_phi0 {
        let phi_rad = 2.0 * PI * val_phi0;
        let by_closure = loops.iter().position(|lp| spec.branches[lp.closure_branch].name == *k);
        let by_loop_name = loops.iter().position(|lp| &lp.name == k);
        let by_idx = k.parse::<usize>().ok().filter(|&i| i < loops.len());
        if let Some(li) = by_closure.or(by_loop_name).or(by_idx) {
            loops[li].phi_ext_rad = phi_rad;
        } else if let Some(&bi) = branch_idx_of.get(k.as_str()) {
            let matching: Vec<usize> =
                loops.iter().enumerate().filter(|(_, lp)| lp.branch_weights[bi] != 0).map(|(i, _)| i).collect();
            if matching.len() == 1 {
                let li = matching[0];
                let sgn = loops[li].branch_weights[bi] as f64;
                loops[li].phi_ext_rad = sgn * phi_rad;
            } else {
                return Err(Error::invalid(format!(
                    "loop_flux_phi0['{k}'] does not uniquely identify a single inductive loop (matched {})",
                    matching.len()
                )));
            }
        } else {
            return Err(Error::invalid(format!(
                "loop_flux_phi0 key '{k}' does not match any inductive loop or branch"
            )));
        }
    }

    // Active nodal capacitance matrix C_nodal = W^T diag(c_br) W
    let assemble_nodal = |br_vals: &[f64]| -> Vec<Vec<f64>> {
        let mut mat = vec![vec![0.0_f64; n_act]; n_act];
        for (bi, &val) in br_vals.iter().enumerate() {
            if val == 0.0 {
                continue;
            }
            for i in 0..n_act {
                let wi = w_nodes[bi][i] as f64;
                if wi == 0.0 {
                    continue;
                }
                for j in 0..n_act {
                    let wj = w_nodes[bi][j] as f64;
                    mat[i][j] += val * wi * wj;
                }
            }
        }
        mat
    };
    let c_nodal_f = assemble_nodal(&c_br_f);
    let g_nodal_s = assemble_nodal(&g_br_s);

    // Build branch external flux matrix B (n_br x n_loops)
    let n_loops = loops.len();
    let mut b_flux = vec![vec![0.0_f64; n_loops]; n_br];
    match &spec.flux_grouping {
        FluxGrouping::Closure => {
            for (l_idx, lp) in loops.iter().enumerate() {
                b_flux[lp.closure_branch][l_idx] = 1.0;
            }
        }
        FluxGrouping::Manual(weights_map) => {
            if n_loops != 1 && !weights_map.is_empty() {
                return Err(Error::invalid(
                    "FluxGrouping::Manual requires a single inductive loop (use Irrotational or Closure for multi-loop circuits)",
                ));
            }
            if n_loops == 1 {
                for (bname, &wt) in weights_map {
                    let &bi = branch_idx_of
                        .get(bname.as_str())
                        .ok_or_else(|| Error::invalid(format!("flux_grouping references unknown branch '{bname}'")))?;
                    b_flux[bi][0] = wt;
                }
                let circ: f64 = (0..n_br).map(|bi| (loops[0].branch_weights[bi] as f64) * b_flux[bi][0]).sum();
                if (circ - 1.0).abs() > 1.0e-9 && (circ + 1.0).abs() > 1.0e-9 {
                    return Err(Error::invalid(format!(
                        "Manual flux_grouping loop sum must equal +/- 1.0 around loop, got {circ:.6}"
                    )));
                }
            }
        }
        FluxGrouping::Auto | FluxGrouping::Irrotational => {
            // Compute Moore-Penrose pseudoinverse of C_nodal once
            let mut c_flat = Vec::with_capacity(n_act * n_act);
            for row in &c_nodal_f {
                c_flat.extend_from_slice(row);
            }
            let c_pinv = pinv_f64(&c_flat, n_act, n_act, 1.0e-12).map_err(Error::invalid)?;
            for (l_idx, lp) in loops.iter().enumerate() {
                let c_bi = lp.closure_branch;
                b_flux[c_bi][l_idx] = 1.0;
                // Solve C_nodal delta = - W^T C_br e_{c_bi}
                let cb = c_br_f[c_bi];
                if cb != 0.0 && n_act > 0 {
                    let rhs: Vec<f64> = (0..n_act).map(|i| -cb * (w_nodes[c_bi][i] as f64)).collect();
                    let delta: Vec<f64> =
                        (0..n_act).map(|i| (0..n_act).map(|j| c_pinv[i * n_act + j] * rhs[j]).sum()).collect();
                    for bi in 0..n_br {
                        let w_d: f64 = (0..n_act).map(|j| (w_nodes[bi][j] as f64) * delta[j]).sum();
                        b_flux[bi][l_idx] += w_d;
                    }
                }
            }
        }
    }

    // Check residual irrotational coupling ||W^T C_br B||_F
    let mut leak_sq = 0.0_f64;
    #[allow(clippy::needless_range_loop)]
    for l_idx in 0..n_loops {
        for i in 0..n_act {
            let mut val = 0.0_f64;
            for bi in 0..n_br {
                val += (w_nodes[bi][i] as f64) * c_br_f[bi] * b_flux[bi][l_idx];
            }
            leak_sq += val * val;
        }
    }
    let irrotational_leakage = leak_sq.sqrt();

    // Nodal inverse inductance matrix L_nodal^{-1} = W_ind^T L_br^{-1} W_ind and linear flux bias h_flux_hz
    let mut l_nodal_inv_h = vec![vec![0.0_f64; n_act]; n_act];
    for (pa, &bi_a) in ind_branches.iter().enumerate() {
        for (pb, &bi_b) in ind_branches.iter().enumerate() {
            let inv_ab = l_br_inv[pa][pb];
            if inv_ab == 0.0 {
                continue;
            }
            for i in 0..n_act {
                let wia = w_nodes[bi_a][i] as f64;
                if wia == 0.0 {
                    continue;
                }
                for j in 0..n_act {
                    l_nodal_inv_h[i][j] += inv_ab * wia * (w_nodes[bi_b][j] as f64);
                }
            }
        }
    }

    let phi0_2pi = PHI0 / (2.0 * PI);
    let e_l_scale_hz_h = (phi0_2pi * phi0_2pi) / PLANCK_H;
    let phi_e_br: Vec<f64> =
        (0..n_br).map(|bi| (0..n_loops).map(|l_idx| b_flux[bi][l_idx] * loops[l_idx].phi_ext_rad).sum()).collect();
    let phi_e_ind: Vec<f64> = ind_branches.iter().map(|&bi| phi_e_br[bi]).collect();
    let l_inv_phi_e: Vec<f64> =
        (0..n_ind).map(|pa| (0..n_ind).map(|pb| l_br_inv[pa][pb] * phi_e_ind[pb]).sum()).collect();
    let mut h_flux_hz = vec![0.0_f64; n_act];
    for (pa, &bi_a) in ind_branches.iter().enumerate() {
        for i in 0..n_act {
            h_flux_hz[i] += e_l_scale_hz_h * (w_nodes[bi_a][i] as f64) * l_inv_phi_e[pa];
        }
    }
    let e_flux_const_hz = 0.5 * e_l_scale_hz_h * (0..n_ind).map(|pa| phi_e_ind[pa] * l_inv_phi_e[pa]).sum::<f64>();

    let mut junctions = Vec::new();
    for (bi, b) in spec.branches.iter().enumerate() {
        if let CircuitBranchKind::Junction { e_j_hz, harmonics, .. } = &b.kind {
            let mut h_all = Vec::new();
            if *e_j_hz != 0.0 {
                h_all.push((1u32, *e_j_hz));
            }
            h_all.extend_from_slice(harmonics);
            junctions.push(JunctionTerm {
                branch_idx: bi,
                name: b.name.clone(),
                edge_vec: w_nodes[bi].clone(),
                phi_e_rad: phi_e_br[bi],
                harmonics: h_all,
            });
        }
    }

    let mut y_gyr_s = vec![vec![0.0_f64; n_act]; n_act];
    let mut w_gyr = Vec::with_capacity(2 * spec.gyrators.len());
    for g in &spec.gyrators {
        let mut w1 = vec![0i128; n_act];
        let mut w2 = vec![0i128; n_act];
        let i1a = node_idx_of[g.port1_a.as_str()];
        let i1b = node_idx_of[g.port1_b.as_str()];
        let i2a = node_idx_of[g.port2_a.as_str()];
        let i2b = node_idx_of[g.port2_b.as_str()];
        if i1a != ground_idx {
            w1[act_pos[i1a]] += 1;
        }
        if i1b != ground_idx {
            w1[act_pos[i1b]] -= 1;
        }
        if i2a != ground_idx {
            w2[act_pos[i2a]] += 1;
        }
        if i2b != ground_idx {
            w2[act_pos[i2b]] -= 1;
        }
        for i in 0..n_act {
            for j in 0..n_act {
                y_gyr_s[i][j] += g.g_s * ((w1[i] * w2[j] - w2[i] * w1[j]) as f64);
            }
        }
        w_gyr.push(w1);
        w_gyr.push(w2);
    }

    Ok(CircuitGraph {
        node_names,
        ground_idx,
        active_nodes,
        branch_names,
        w_nodes,
        c_br_f,
        ind_branches,
        l_br_inv,
        b_flux,
        irrotational_leakage,
        loops,
        junctions,
        c_nodal_f,
        g_nodal_s,
        g_br_s,
        l_nodal_inv_h,
        h_flux_hz,
        e_flux_const_hz,
        y_gyr_s,
        w_gyr,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use nyx_physics::{CircuitBranch, SingularPolicy};

    #[test]
    fn irrotational_flux_grouping_zeros_cap_flux_dot_coupling() {
        // Bryon-like asymmetric inductively shunted circuit with C1 != C2
        let spec = CircuitSpec {
            branches: vec![
                CircuitBranch {
                    name: "C1".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 90.0e-15 },
                },
                CircuitBranch {
                    name: "C2".into(),
                    node_a: "1".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 25.0e-15 },
                },
                CircuitBranch {
                    name: "C_g".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 40.0e-15 },
                },
                CircuitBranch {
                    name: "L1".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 200.0e-9 },
                },
                CircuitBranch {
                    name: "JJ".into(),
                    node_a: "1".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 6.0e9, c_j_f: 3.0e-15, harmonics: vec![] },
                },
                CircuitBranch {
                    name: "L2".into(),
                    node_a: "2".into(),
                    node_b: "0".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 120.0e-9 },
                },
            ],
            loop_flux_phi0: [("loop_0".into(), 0.37)].into(),
            flux_grouping: FluxGrouping::Irrotational,
            singular_policy: SingularPolicy::Reject,
            ..Default::default()
        };
        let g = build_circuit_graph(&spec).unwrap();
        assert_eq!(g.loops.len(), 1);
        assert!(g.irrotational_leakage < 1.0e-25, "irrotational leakage = {:e}", g.irrotational_leakage);
    }
}
