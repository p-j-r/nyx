// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Pure-data superconducting circuit graph, basis, and hierarchical-diagonalization types.

use crate::error::Error;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

/// Physical branch element in a superconducting lumped-element circuit.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum CircuitBranchKind {
    Capacitor {
        c_f: f64,
    },
    Inductor {
        l_h: f64,
    },
    Junction {
        e_j_hz: f64,
        #[serde(default)]
        c_j_f: f64,
        /// Additional harmonics `(m, E_{J,m})` in Hz; allows negative values (Willsch et al. 2024).
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        harmonics: Vec<(u32, f64)>,
    },
    /// Linear shunt or coupling resistor with conductance `1 / r_ohm` (S).
    Resistor {
        r_ohm: f64,
    },
    /// Matched microwave port termination with characteristic impedance `z0_ohm` (Ohm).
    Port {
        z0_ohm: f64,
    },
}

/// Directed two-terminal circuit branch between `node_a` and `node_b`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CircuitBranch {
    pub name: String,
    pub node_a: String,
    pub node_b: String,
    #[serde(flatten)]
    pub kind: CircuitBranchKind,
}

/// Mutual inductance coupling `M * I_a * I_b` between two inductor branches.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MutualInductance {
    pub branch_a: String,
    pub branch_b: String,
    pub m_h: f64,
}

/// Non-reciprocal ideal two-port gyrator coupling (`I_1 = g_s V_2`, `I_2 = -g_s V_1`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GyratorCoupling {
    pub name: String,
    pub port1_a: String,
    pub port1_b: String,
    pub port2_a: String,
    pub port2_b: String,
    /// Gyration conductance `g_s = 1 / R_g` in Siemens (`g_s != 0`).
    pub g_s: f64,
}

/// External magnetic flux allocation policy across inductive loops.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum FluxGrouping {
    #[default]
    Auto,
    Irrotational,
    Closure,
    Manual(BTreeMap<String, f64>),
}

/// Handling of massless nodes (zero capacitance rows) incident on nonlinear junctions.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, Default)]
#[serde(tag = "policy", rename_all = "snake_case")]
pub enum SingularPolicy {
    #[default]
    Reject,
    RegularizeParasitic {
        c_p_f: f64,
    },
}

/// Basis representation for extended (non-compact) circuit degrees of freedom.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum ExtendedBasis {
    #[default]
    Harmonic,
    SincDvr,
    PoDvr,
    ZakModular,
}

/// Eigensolver dispatch selection for transformed circuit Hamiltonians.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum EigensolverKind {
    #[default]
    Auto,
    Dense,
    Lobpcg,
    JacobiDavidson,
}

/// Explicit recursive Hierarchical Diagonalization tree over transformed mode indices (`0..n_modes`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum SubsystemTree {
    Leaf {
        modes: Vec<usize>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        trunc_dim: Option<usize>,
    },
    Node {
        children: Vec<SubsystemTree>,
        trunc_dim: usize,
    },
}

fn default_n_charge_cut() -> usize {
    15
}
fn default_n_ho_cut() -> usize {
    25
}
fn default_n_dvr() -> usize {
    45
}
fn default_n_po_dvr() -> usize {
    18
}
fn default_n_zak_q() -> usize {
    8
}
fn default_n_zak_p() -> usize {
    8
}
fn default_phi_grid_range() -> f64 {
    6.0 * PI
}
fn default_n_evals() -> usize {
    12
}
fn default_tol() -> f64 {
    1.0e-11
}

/// Truncation, basis, and eigensolver configuration for circuit quantization.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CircuitBasisConfig {
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub mode_cutoffs: BTreeMap<usize, usize>,
    #[serde(default = "default_n_charge_cut")]
    pub n_charge_cut: usize,
    #[serde(default = "default_n_ho_cut")]
    pub n_ho_cut: usize,
    #[serde(default = "default_n_dvr")]
    pub n_dvr: usize,
    #[serde(default = "default_n_po_dvr")]
    pub n_po_dvr: usize,
    #[serde(default = "default_n_zak_q")]
    pub n_zak_q: usize,
    #[serde(default = "default_n_zak_p")]
    pub n_zak_p: usize,
    #[serde(default = "default_phi_grid_range")]
    pub phi_grid_range: f64,
    #[serde(default)]
    pub extended_basis: ExtendedBasis,
    #[serde(default)]
    pub eigensolver: EigensolverKind,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub target_energy_hz: Option<f64>,
    #[serde(default = "default_n_evals")]
    pub n_evals: usize,
    #[serde(default = "default_tol")]
    pub tol: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hierarchy: Option<SubsystemTree>,
    #[serde(default)]
    pub adaptive_ho_cutoff: bool,
    #[serde(default)]
    pub adaptive_hd: bool,
}

impl Default for CircuitBasisConfig {
    fn default() -> Self {
        Self {
            mode_cutoffs: BTreeMap::new(),
            n_charge_cut: default_n_charge_cut(),
            n_ho_cut: default_n_ho_cut(),
            n_dvr: default_n_dvr(),
            n_po_dvr: default_n_po_dvr(),
            n_zak_q: default_n_zak_q(),
            n_zak_p: default_n_zak_p(),
            phi_grid_range: default_phi_grid_range(),
            extended_basis: ExtendedBasis::Harmonic,
            eigensolver: EigensolverKind::Auto,
            target_energy_hz: None,
            n_evals: default_n_evals(),
            tol: default_tol(),
            hierarchy: None,
            adaptive_ho_cutoff: false,
            adaptive_hd: false,
        }
    }
}

/// Complete lumped-element superconducting circuit specification (`SI`: Hz, F, H, Phi_0, S).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, Default)]
pub struct CircuitSpec {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    pub branches: Vec<CircuitBranch>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub mutual_inductances: Vec<MutualInductance>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub gyrators: Vec<GyratorCoupling>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ground_node: Option<String>,
    #[serde(default)]
    pub flux_grouping: FluxGrouping,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub loop_flux_phi0: BTreeMap<String, f64>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub offset_charges: BTreeMap<String, f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub custom_z: Option<Vec<Vec<i64>>>,
    #[serde(default)]
    pub singular_policy: SingularPolicy,
    #[serde(default)]
    pub basis: CircuitBasisConfig,
}

/// Validates structural invariants, physical positivities, and graph connectivity of `spec`.
pub fn validate_circuit_spec(spec: &CircuitSpec) -> Result<(), Error> {
    if spec.branches.is_empty() {
        return Err(Error::invalid("circuit spec must contain at least one branch"));
    }

    let mut branch_kinds: BTreeMap<&str, &CircuitBranchKind> = BTreeMap::new();
    let mut nodes: BTreeSet<&str> = BTreeSet::new();
    let mut adj: BTreeMap<&str, Vec<&str>> = BTreeMap::new();

    for (idx, b) in spec.branches.iter().enumerate() {
        let name = b.name.trim();
        let na = b.node_a.trim();
        let nb = b.node_b.trim();
        if name.is_empty() {
            return Err(Error::invalid(format!("branch[{idx}] has an empty name")));
        }
        if na.is_empty() || nb.is_empty() {
            return Err(Error::invalid(format!("branch '{name}' has an empty endpoint node name")));
        }
        if na == nb {
            return Err(Error::invalid(format!("branch '{name}' is a self-loop on node '{na}'")));
        }
        if branch_kinds.insert(b.name.as_str(), &b.kind).is_some() {
            return Err(Error::invalid(format!("duplicate branch name '{}'", b.name)));
        }
        match &b.kind {
            CircuitBranchKind::Capacitor { c_f } => {
                if !c_f.is_finite() || *c_f <= 0.0 {
                    return Err(Error::invalid(format!("capacitor '{name}' c_f must be finite and > 0, got {c_f}")));
                }
            }
            CircuitBranchKind::Inductor { l_h } => {
                if !l_h.is_finite() || *l_h <= 0.0 {
                    return Err(Error::invalid(format!("inductor '{name}' l_h must be finite and > 0, got {l_h}")));
                }
            }
            CircuitBranchKind::Junction { e_j_hz, c_j_f, harmonics } => {
                if !e_j_hz.is_finite() {
                    return Err(Error::invalid(format!("junction '{name}' e_j_hz must be finite")));
                }
                if !c_j_f.is_finite() || *c_j_f < 0.0 {
                    return Err(Error::invalid(format!(
                        "junction '{name}' c_j_f must be finite and >= 0, got {c_j_f}"
                    )));
                }
                let mut orders = BTreeSet::new();
                for &(m, e_m) in harmonics {
                    if m == 0 {
                        return Err(Error::invalid(format!("junction '{name}' harmonic order must be >= 1")));
                    }
                    if !e_m.is_finite() {
                        return Err(Error::invalid(format!("junction '{name}' harmonic E_J,{m} must be finite")));
                    }
                    if m == 1 && *e_j_hz != 0.0 {
                        return Err(Error::invalid(format!(
                            "junction '{name}' specifies both e_j_hz and harmonic order m=1"
                        )));
                    }
                    if !orders.insert(m) {
                        return Err(Error::invalid(format!("junction '{name}' has duplicate harmonic order m={m}")));
                    }
                }
            }
            CircuitBranchKind::Resistor { r_ohm } => {
                if !r_ohm.is_finite() || *r_ohm <= 0.0 {
                    return Err(Error::invalid(format!("resistor '{name}' r_ohm must be finite and > 0, got {r_ohm}")));
                }
            }
            CircuitBranchKind::Port { z0_ohm } => {
                if !z0_ohm.is_finite() || *z0_ohm <= 0.0 {
                    return Err(Error::invalid(format!("port '{name}' z0_ohm must be finite and > 0, got {z0_ohm}")));
                }
            }
        }
        nodes.insert(b.node_a.as_str());
        nodes.insert(b.node_b.as_str());
        adj.entry(b.node_a.as_str()).or_default().push(b.node_b.as_str());
        adj.entry(b.node_b.as_str()).or_default().push(b.node_a.as_str());
    }

    let mut gyr_names: BTreeSet<&str> = BTreeSet::new();
    for (idx, g) in spec.gyrators.iter().enumerate() {
        let name = g.name.trim();
        let p1a = g.port1_a.trim();
        let p1b = g.port1_b.trim();
        let p2a = g.port2_a.trim();
        let p2b = g.port2_b.trim();
        if name.is_empty() {
            return Err(Error::invalid(format!("gyrators[{idx}] has an empty name")));
        }
        if branch_kinds.contains_key(g.name.as_str()) || !gyr_names.insert(g.name.as_str()) {
            return Err(Error::invalid(format!("duplicate element name '{}'", g.name)));
        }
        if p1a.is_empty() || p1b.is_empty() || p2a.is_empty() || p2b.is_empty() {
            return Err(Error::invalid(format!("gyrator '{name}' has an empty port endpoint node name")));
        }
        if p1a == p1b {
            return Err(Error::invalid(format!("gyrator '{name}' port 1 is shorted on node '{p1a}'")));
        }
        if p2a == p2b {
            return Err(Error::invalid(format!("gyrator '{name}' port 2 is shorted on node '{p2a}'")));
        }
        if !g.g_s.is_finite() || g.g_s == 0.0 {
            return Err(Error::invalid(format!("gyrator '{name}' g_s must be finite and non-zero, got {}", g.g_s)));
        }
        for n in [g.port1_a.as_str(), g.port1_b.as_str(), g.port2_a.as_str(), g.port2_b.as_str()] {
            nodes.insert(n);
        }
        adj.entry(g.port1_a.as_str()).or_default().push(g.port1_b.as_str());
        adj.entry(g.port1_b.as_str()).or_default().push(g.port1_a.as_str());
        adj.entry(g.port2_a.as_str()).or_default().push(g.port2_b.as_str());
        adj.entry(g.port2_b.as_str()).or_default().push(g.port2_a.as_str());
    }

    if let Some(ref g) = spec.ground_node {
        if !nodes.contains(g.as_str()) {
            return Err(Error::invalid(format!("ground_node '{g}' does not match any node in circuit branches")));
        }
    }

    // Require a single connected graph component
    let start = *nodes.iter().next().ok_or_else(|| Error::invalid("circuit has no nodes"))?;
    let mut seen: BTreeSet<&str> = BTreeSet::new();
    let mut stack = vec![start];
    seen.insert(start);
    while let Some(u) = stack.pop() {
        if let Some(nbrs) = adj.get(u) {
            for &v in nbrs {
                if seen.insert(v) {
                    stack.push(v);
                }
            }
        }
    }
    if seen.len() != nodes.len() {
        return Err(Error::invalid(format!(
            "circuit graph is disconnected ({} of {} nodes reachable from '{start}')",
            seen.len(),
            nodes.len()
        )));
    }

    let mut mutual_pairs = BTreeSet::new();
    for mi in &spec.mutual_inductances {
        if mi.branch_a == mi.branch_b {
            return Err(Error::invalid(format!("mutual_inductance cannot self-couple branch '{}'", mi.branch_a)));
        }
        if !mi.m_h.is_finite() {
            return Err(Error::invalid("mutual_inductance m_h must be finite"));
        }
        for bname in [&mi.branch_a, &mi.branch_b] {
            match branch_kinds.get(bname.as_str()) {
                Some(CircuitBranchKind::Inductor { .. }) => {}
                Some(_) => {
                    return Err(Error::invalid(format!("mutual_inductance branch '{bname}' must be an Inductor")));
                }
                None => {
                    return Err(Error::invalid(format!("mutual_inductance references unknown branch '{bname}'")));
                }
            }
        }
        let key = if mi.branch_a <= mi.branch_b {
            (mi.branch_a.as_str(), mi.branch_b.as_str())
        } else {
            (mi.branch_b.as_str(), mi.branch_a.as_str())
        };
        if !mutual_pairs.insert(key) {
            return Err(Error::invalid(format!(
                "duplicate mutual_inductance between '{}' and '{}'",
                mi.branch_a, mi.branch_b
            )));
        }
    }

    for (k, &v) in &spec.loop_flux_phi0 {
        if !v.is_finite() {
            return Err(Error::invalid(format!("loop_flux_phi0['{k}'] must be finite")));
        }
    }
    for (k, &v) in &spec.offset_charges {
        if !v.is_finite() {
            return Err(Error::invalid(format!("offset_charges['{k}'] must be finite")));
        }
    }
    if let FluxGrouping::Manual(ref m) = spec.flux_grouping {
        for (k, &v) in m {
            if !v.is_finite() {
                return Err(Error::invalid(format!("flux_grouping['{k}'] must be finite")));
            }
        }
    }
    if let SingularPolicy::RegularizeParasitic { c_p_f } = spec.singular_policy {
        if !c_p_f.is_finite() || c_p_f <= 0.0 {
            return Err(Error::invalid(format!("singular_policy c_p_f must be finite and > 0, got {c_p_f}")));
        }
    }
    if let Some(ref z) = spec.custom_z {
        let nr = z.len();
        if nr == 0 || z.iter().any(|row| row.len() != nr) {
            return Err(Error::invalid("custom_z must be a non-empty square integer matrix"));
        }
    }

    let b = &spec.basis;
    if b.n_charge_cut == 0 {
        return Err(Error::invalid("basis.n_charge_cut must be >= 1"));
    }
    if b.n_ho_cut < 2 {
        return Err(Error::invalid("basis.n_ho_cut must be >= 2"));
    }
    if b.n_dvr < 3 {
        return Err(Error::invalid("basis.n_dvr must be >= 3"));
    }
    if b.n_po_dvr < 3 {
        return Err(Error::invalid("basis.n_po_dvr must be >= 3"));
    }
    if b.n_zak_q == 0 || b.n_zak_p == 0 {
        return Err(Error::invalid("basis.n_zak_q and basis.n_zak_p must be >= 1"));
    }
    if b.extended_basis == ExtendedBasis::ZakModular && (b.n_zak_q < 2 || b.n_zak_p < 2) {
        return Err(Error::invalid("basis.n_zak_q and basis.n_zak_p must both be >= 2 for zak_modular"));
    }
    if !b.phi_grid_range.is_finite() || b.phi_grid_range <= 0.0 {
        return Err(Error::invalid("basis.phi_grid_range must be finite and > 0"));
    }
    if b.n_evals == 0 {
        return Err(Error::invalid("basis.n_evals must be >= 1"));
    }
    if !b.tol.is_finite() || b.tol <= 0.0 {
        return Err(Error::invalid("basis.tol must be finite and > 0"));
    }
    if let Some(target_hz) = b.target_energy_hz {
        if !target_hz.is_finite() {
            return Err(Error::invalid("basis.target_energy_hz must be finite"));
        }
    }
    for (&m, &dim) in &b.mode_cutoffs {
        if dim < 2 {
            return Err(Error::invalid(format!("basis.mode_cutoffs[{m}] must be >= 2")));
        }
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn circuit_spec_validates_and_round_trips_serde() {
        let spec = CircuitSpec {
            name: Some("transmon".into()),
            branches: vec![
                CircuitBranch {
                    name: "C_s".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 70.0e-15 },
                },
                CircuitBranch {
                    name: "JJ1".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 15.0e9, c_j_f: 2.0e-15, harmonics: vec![(2, -0.3e9)] },
                },
            ],
            ..Default::default()
        };
        validate_circuit_spec(&spec).unwrap();
        let json_txt = serde_json::to_string(&spec).unwrap();
        let back: CircuitSpec = serde_json::from_str(&json_txt).unwrap();
        assert_eq!(back, spec);
    }

    #[test]
    fn circuit_spec_rejects_disconnected_and_invalid_branches() {
        let disconnected = CircuitSpec {
            branches: vec![
                CircuitBranch {
                    name: "C1".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 50e-15 },
                },
                CircuitBranch {
                    name: "C2".into(),
                    node_a: "2".into(),
                    node_b: "3".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 50e-15 },
                },
            ],
            ..Default::default()
        };
        assert!(validate_circuit_spec(&disconnected).is_err());

        let neg_cap = CircuitSpec {
            branches: vec![CircuitBranch {
                name: "C1".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Capacitor { c_f: -1.0 },
            }],
            ..Default::default()
        };
        assert!(validate_circuit_spec(&neg_cap).is_err());
    }

    #[test]
    fn resistor_and_port_branches_validate_and_round_trip() {
        let valid = CircuitSpec {
            branches: vec![
                CircuitBranch {
                    name: "C_r".into(),
                    node_a: "res".into(),
                    node_b: "gnd".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 300.0e-15 },
                },
                CircuitBranch {
                    name: "L_r".into(),
                    node_a: "res".into(),
                    node_b: "gnd".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 2.0e-9 },
                },
                CircuitBranch {
                    name: "R_loss".into(),
                    node_a: "res".into(),
                    node_b: "gnd".into(),
                    kind: CircuitBranchKind::Resistor { r_ohm: 1.0e5 },
                },
                CircuitBranch {
                    name: "P_out".into(),
                    node_a: "res".into(),
                    node_b: "gnd".into(),
                    kind: CircuitBranchKind::Port { z0_ohm: 50.0 },
                },
            ],
            ..Default::default()
        };
        validate_circuit_spec(&valid).unwrap();
        let js = serde_json::to_string(&valid).unwrap();
        let back: CircuitSpec = serde_json::from_str(&js).unwrap();
        assert_eq!(back.branches[2].kind, CircuitBranchKind::Resistor { r_ohm: 1.0e5 });
        assert_eq!(back.branches[3].kind, CircuitBranchKind::Port { z0_ohm: 50.0 });

        for bad in [0.0, -50.0, f64::NAN, f64::INFINITY] {
            let bad_r = CircuitSpec {
                branches: vec![
                    CircuitBranch {
                        name: "C_r".into(),
                        node_a: "res".into(),
                        node_b: "gnd".into(),
                        kind: CircuitBranchKind::Capacitor { c_f: 300.0e-15 },
                    },
                    CircuitBranch {
                        name: "R_bad".into(),
                        node_a: "res".into(),
                        node_b: "gnd".into(),
                        kind: CircuitBranchKind::Resistor { r_ohm: bad },
                    },
                ],
                ..Default::default()
            };
            assert!(validate_circuit_spec(&bad_r).is_err());

            let bad_p = CircuitSpec {
                branches: vec![
                    CircuitBranch {
                        name: "C_r".into(),
                        node_a: "res".into(),
                        node_b: "gnd".into(),
                        kind: CircuitBranchKind::Capacitor { c_f: 300.0e-15 },
                    },
                    CircuitBranch {
                        name: "P_bad".into(),
                        node_a: "res".into(),
                        node_b: "gnd".into(),
                        kind: CircuitBranchKind::Port { z0_ohm: bad },
                    },
                ],
                ..Default::default()
            };
            assert!(validate_circuit_spec(&bad_p).is_err());
        }
    }
}
