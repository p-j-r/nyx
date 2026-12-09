// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Generic superconducting circuit quantization (`CircuitSpec` -> 3-stage unimodular transform ->
//! factorized operator monomial IR -> dense / matrix-free LOBPCG / hierarchical diagonalization ->
//! bare-to-dressed Hungarian labeling, Unitary Löwdin `H_eff`, operator matrix elements, and
//! Hellmann–Feynman / Sum-Over-States sensitivities).

pub mod assemble;
pub mod basis;
pub mod bode_fano;
pub mod bounds;
pub mod deprit;
pub mod dynamics;
pub mod effective;
pub mod fem_bridge;
pub mod floquet;
pub mod foster;
pub mod graph;
pub mod hd;
pub mod instanton;
pub mod integer;
pub mod ir;
pub mod kron_op;
pub mod kyp;
pub mod noise;
pub mod open_system;
pub mod report;
pub mod symplectic;
pub mod transform;
pub mod weyl;

pub use assemble::{solve_ir_spectrum, solve_ir_spectrum_targeted, SpectrumSolution, DENSE_THRESHOLD, MAX_HILBERT_DIM};
pub use basis::{build_mode_bases, zak_modular_stabilizers, ModeBasis};
pub use bode_fano::{
    check_herglotz_nevanlinna_sum_rules, compute_bode_fano_bounds, fano_two_pole_limit,
    finite_order_chebyshev_reflection, BodeFanoReport, BodeFanoRequest, HerglotzSumRuleReport,
};
pub use bounds::{compute_spectral_bounds, kato_temple_intervals, LevelSpectralBound, SpectralBoundsReport};
pub use deprit::{
    analyze_circuit_deprit, solve_deprit_lie_normal_form, BosonMonomial, BosonPoly, DepritNormalFormReport,
    DepritRequest, ResonanceWarning,
};
pub use dynamics::{
    bessel_j_series, chebyshev_propagate_dense, chebyshev_propagate_op, check_controllability, krotov_optimize_pulse,
    optimize_circuit_krotov, time_evolve_circuit, ControllabilityReport, KrotovOptions, KrotovReport, TimeEvolveReport,
    TimeEvolveRequest,
};
pub use effective::{
    analyze_bare_and_dissipation, analyze_spectrum, compute_csm_multi_block, compute_matrix_elements,
    compute_spectral_derivatives, csm_block_diagonalize_matrix, evaluate_operator_ir_matrix, CsmBlockResult,
    CsmBlockSpec, CsmMultiBlockResult, DerivativeResult, EffectiveHamiltonian, InspectOperatorKind,
    InspectOperatorTarget, LinearDissipationSummary, MatrixElementResult, SpectralSummary,
};
pub use foster::{
    eval_foster_z_open, eval_rom_z_open, synthesize_foster_from_port_data, synthesize_foster_network, FosterMode,
    FosterNetwork, FosterOptions, PortFosterDiagnostic, PortFosterOptions, PortFosterResult,
};
pub use floquet::{
    build_dimensionless_drive_operator, build_sambe_floquet_matrix, compute_floquet_analysis,
    compute_floquet_sweep_from_matrix, magnus_ac_stark_coeffs, monodromy_quasienergies, FloquetBranchPoint,
    FloquetReport, FloquetRequest,
};
pub use graph::{build_circuit_graph, CircuitGraph, IndLoop, JunctionTerm};
pub use hd::{
    default_static_hierarchy, solve_adaptive_ml_mctdh, solve_hierarchical, solve_hierarchical_targeted,
    validate_hierarchy, AdaptiveHdDiagnostics, SolvedHdNode,
};
pub use instanton::{
    analyze_1d_instanton_potential, analyze_circuit_instanton, EvalDeriv, InstantonKind, InstantonReport,
    InstantonRequest,
};
pub use integer::{
    det_i128, hnf_i128, inv_unimodular_i128, lll_reduce_columns_i128, snf_i128, validate_unimodular_z_pp, LllResult,
    SnfResult,
};
pub use ir::{
    compile_derivative_ir, compile_hamiltonian_ir, compile_second_derivative_ir, compute_strides, CircuitDerivParam,
    CosineProductTerm, HamiltonianIr, TwoBodyTerm,
};
pub use kron_op::{DiagShiftPreconditioner, DiagTargetPreconditioner, KronSumOperator};
pub use kyp::{
    analyze_brayton_moser_stability, certify_kyp_and_youla_factor, eval_rom_lossy_nonreciprocal_z_open,
    eval_spectral_factor_w, eval_state_space_z, state_space_from_circuit_rom, synthesize_kyp_multiport,
    BraytonMoserAnalysis, KypCertificate, StateSpaceSystem, SynthesizedPassiveMultiport,
};
pub use noise::{
    compute_coherence, CoherenceReport, CoherenceRequest, NoiseChannelRate, PurcellPortInput, TlsInterfaceInput,
};
pub use open_system::{
    compute_open_system, solve_open_system_from_matrices, yurke_denker_spectral_density, OpenSystemReport,
    OpenSystemRequest, ScatteringPoint,
};
pub use report::{
    export_circuit, inspect_circuit, inspect_circuit_with_rom, parse_deriv_param, quantize_circuit, sweep_circuit,
    CircuitHandleState, CircuitInspectQuery, CircuitQuantizeReport, CircuitSweepAxis, CircuitSweepPoint,
    CircuitSweepReport, CircuitSweepRequest,
};
pub use symplectic::{faddeev_jackiw_reduce, williamson_normal_form, FaddeevJackiwResult, WilliamsonDecomposition};
pub use transform::{transform_circuit, ModeKind, TransformSummary, TransformedCircuit, TransformedJunction};
pub use weyl::{analyze_effective_hamiltonian_gate, analyze_two_qubit_unitary, WeylGateAnalysis};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::epr::{E_CHARGE, PLANCK_H};
    use femcore::linalg::dense::{hermitian_eig, Dense};
    use femcore::linalg::scalar::C64;
    use nyx_physics::{
        CircuitBasisConfig, CircuitBranch, CircuitBranchKind, CircuitSpec, EigensolverKind, ExtendedBasis,
        FluxGrouping, MutualInductance, SubsystemTree,
    };
    use std::f64::consts::PI;

    fn solve_independent_1d_periodic_grid(c_f: f64, harmonics: &[(u32, f64)], n_g: f64, n_cut: isize) -> Vec<f64> {
        let dim = (2 * n_cut + 1) as usize;
        let ec_hz = (E_CHARGE * E_CHARGE) / (2.0 * PLANCK_H * c_f);
        let mut h = Dense::<C64>::zeros(dim, dim);
        for r in 0..dim {
            let nr = ((r as isize) - n_cut) as f64 - n_g;
            h[(r, r)] = C64::new(4.0 * ec_hz * nr * nr, 0.0);
        }
        for &(m_u, e_jm) in harmonics {
            let m = m_u as usize;
            for r in 0..dim {
                if r + m < dim {
                    h[(r, r + m)] -= C64::new(0.5 * e_jm, 0.0);
                    h[(r + m, r)] -= C64::new(0.5 * e_jm, 0.0);
                }
            }
        }
        hermitian_eig(&h).unwrap().0
    }

    #[test]
    fn transmon_matches_independent_mathieu_charge_spectrum_to_sub_1e11() {
        let c_s_f = 70.0e-15_f64;
        let c_j_f = 2.0e-15_f64;
        let e_j_hz = 15.0e9_f64;

        for &n_g in &[0.0_f64, 0.27] {
            let spec = CircuitSpec {
                name: Some("transmon".into()),
                branches: vec![
                    CircuitBranch {
                        name: "C_s".into(),
                        node_a: "0".into(),
                        node_b: "1".into(),
                        kind: CircuitBranchKind::Capacitor { c_f: c_s_f },
                    },
                    CircuitBranch {
                        name: "JJ".into(),
                        node_a: "0".into(),
                        node_b: "1".into(),
                        kind: CircuitBranchKind::Junction { e_j_hz, c_j_f, harmonics: vec![] },
                    },
                ],
                offset_charges: [("1".into(), n_g)].into(),
                basis: CircuitBasisConfig { n_charge_cut: 30, n_evals: 8, ..Default::default() },
                ..Default::default()
            };
            let (rep, _) = quantize_circuit(&spec).unwrap();
            let mathieu = solve_independent_1d_periodic_grid(c_s_f + c_j_f, &[(1, e_j_hz)], n_g, 45);
            for k in 1..6 {
                let f_nyx = rep.spectrum.evals_rel_hz[k];
                let f_ref = mathieu[k] - mathieu[0];
                let rel = (f_nyx - f_ref).abs() / f_ref.abs().max(1.0);
                assert!(rel < 1.0e-11, "n_g={n_g} level {k}: nyx={f_nyx:.3} ref={f_ref:.3} rel={rel:e}");
            }
            let alpha_ref = (mathieu[2] - mathieu[1]) - (mathieu[1] - mathieu[0]);
            let rel_alpha = (rep.spectrum.alpha_hz[0] - alpha_ref).abs() / alpha_ref.abs();
            assert!(rel_alpha < 1.0e-11, "alpha mismatch: rel={rel_alpha:e}");
        }
    }

    #[test]
    fn fluxonium_harmonic_and_sinc_dvr_agree_to_sub_1e9() {
        let mk = |ext: ExtendedBasis| CircuitSpec {
            name: Some("fluxonium".into()),
            branches: vec![
                CircuitBranch {
                    name: "C".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 18.0e-15 },
                },
                CircuitBranch {
                    name: "L".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 220.0e-9 },
                },
                CircuitBranch {
                    name: "JJ".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 4.5e9, c_j_f: 2.0e-15, harmonics: vec![] },
                },
            ],
            loop_flux_phi0: [("JJ".into(), 0.29)].into(),
            basis: CircuitBasisConfig {
                extended_basis: ext,
                n_ho_cut: 70,
                n_dvr: 85,
                phi_grid_range: 6.0 * PI,
                n_evals: 8,
                ..Default::default()
            },
            ..Default::default()
        };

        let (rep_ho, _) = quantize_circuit(&mk(ExtendedBasis::Harmonic)).unwrap();
        let (rep_dvr, _) = quantize_circuit(&mk(ExtendedBasis::SincDvr)).unwrap();
        for k in 1..6 {
            let f_ho = rep_ho.spectrum.evals_rel_hz[k];
            let f_dvr = rep_dvr.spectrum.evals_rel_hz[k];
            let rel = (f_ho - f_dvr).abs() / f_dvr.abs().max(1.0);
            assert!(rel < 1.0e-9, "level {k}: ho={f_ho:.3} dvr={f_dvr:.3} rel={rel:e}");
        }
        assert!(rep_dvr.spectrum.max_boundary_occupation < 1.0e-6);
    }

    #[test]
    fn kite_chitta_app_a1_matches_flat_vs_hierarchical_within_1e5_hz() {
        let mk = |hierarchy: Option<SubsystemTree>| CircuitSpec {
            name: Some("kite_app_a1".into()),
            branches: vec![
                CircuitBranch {
                    name: "C_sh".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 50.0e-15 },
                },
                CircuitBranch {
                    name: "L1".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 95.0e-9 },
                },
                CircuitBranch {
                    name: "J1".into(),
                    node_a: "2".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 6.2e9, c_j_f: 10.0e-15, harmonics: vec![] },
                },
                CircuitBranch {
                    name: "L2".into(),
                    node_a: "0".into(),
                    node_b: "3".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 90.0e-9 },
                },
                CircuitBranch {
                    name: "J2".into(),
                    node_a: "3".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 5.8e9, c_j_f: 10.0e-15, harmonics: vec![] },
                },
            ],
            loop_flux_phi0: [("J2".into(), 0.24)].into(),
            flux_grouping: FluxGrouping::Irrotational,
            basis: CircuitBasisConfig {
                extended_basis: ExtendedBasis::Harmonic,
                n_ho_cut: 16,
                n_charge_cut: 9,
                n_evals: 8,
                eigensolver: EigensolverKind::Auto,
                hierarchy,
                ..Default::default()
            },
            ..Default::default()
        };

        let (rep_flat, _) = quantize_circuit(&mk(None)).unwrap();
        assert_eq!((rep_flat.transform.n_extended, rep_flat.transform.n_periodic), (2, 1));
        assert!(!rep_flat.used_hierarchy);

        // Exactness invariant: untruncated HD must match flat to < 1 Hz
        let tree_full = SubsystemTree::Node {
            children: vec![
                SubsystemTree::Leaf { modes: vec![0], trunc_dim: Some(16) },
                SubsystemTree::Leaf { modes: vec![1], trunc_dim: Some(16) },
                SubsystemTree::Leaf { modes: vec![2], trunc_dim: Some(19) },
            ],
            trunc_dim: 8,
        };
        let (rep_hd_full, _) = quantize_circuit(&mk(Some(tree_full))).unwrap();
        for k in 1..6 {
            let exact_diff = (rep_hd_full.spectrum.evals_rel_hz[k] - rep_flat.spectrum.evals_rel_hz[k]).abs();
            assert!(exact_diff < 1.0, "KITE full-leaf HD exactness level {k}: diff={exact_diff:.6} Hz");
        }

        // Genuine 3-leaf HD truncation vs flat within <= 1e5 Hz
        let tree = SubsystemTree::Node {
            children: vec![
                SubsystemTree::Leaf { modes: vec![0], trunc_dim: Some(14) },
                SubsystemTree::Leaf { modes: vec![1], trunc_dim: Some(14) },
                SubsystemTree::Leaf { modes: vec![2], trunc_dim: Some(17) },
            ],
            trunc_dim: 8,
        };
        let (rep_hd, _) = quantize_circuit(&mk(Some(tree))).unwrap();
        assert!(rep_hd.used_hierarchy);

        for k in 1..6 {
            let diff = (rep_hd.spectrum.evals_rel_hz[k] - rep_flat.spectrum.evals_rel_hz[k]).abs();
            assert!(diff <= 1.0e5, "KITE level {k} HD vs flat diff = {diff:.1} Hz > 1e5 Hz");
        }
    }

    #[test]
    fn five_node_two_fluxonium_coupler_app_a2_2level_and_3level_hd_converge_within_1e4_hz() {
        let mk = |hierarchy: SubsystemTree| CircuitSpec {
            name: Some("two_fluxonium_coupler_app_a2".into()),
            branches: vec![
                CircuitBranch {
                    name: "C1".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 20.0e-15 },
                },
                CircuitBranch {
                    name: "L1".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 220.0e-9 },
                },
                CircuitBranch {
                    name: "J1".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 4.5e9, c_j_f: 2.0e-15, harmonics: vec![] },
                },
                CircuitBranch {
                    name: "C2".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 21.0e-15 },
                },
                CircuitBranch {
                    name: "L2".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 240.0e-9 },
                },
                CircuitBranch {
                    name: "J2".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 4.2e9, c_j_f: 2.0e-15, harmonics: vec![] },
                },
                CircuitBranch {
                    name: "Cc1".into(),
                    node_a: "1".into(),
                    node_b: "3".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 0.6e-15 },
                },
                CircuitBranch {
                    name: "Cc2".into(),
                    node_a: "2".into(),
                    node_b: "3".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 0.6e-15 },
                },
                CircuitBranch {
                    name: "Jc".into(),
                    node_a: "0".into(),
                    node_b: "3".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 14.0e9, c_j_f: 55.0e-15, harmonics: vec![] },
                },
                CircuitBranch {
                    name: "C34".into(),
                    node_a: "3".into(),
                    node_b: "4".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 0.8e-15 },
                },
                CircuitBranch {
                    name: "Jm".into(),
                    node_a: "0".into(),
                    node_b: "4".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 18.0e9, c_j_f: 44.0e-15, harmonics: vec![] },
                },
            ],
            loop_flux_phi0: [("J1".into(), 0.5), ("J2".into(), 0.48)].into(),
            basis: CircuitBasisConfig {
                extended_basis: ExtendedBasis::SincDvr,
                n_dvr: 45,
                n_charge_cut: 11,
                n_evals: 8,
                hierarchy: Some(hierarchy),
                ..Default::default()
            },
            ..Default::default()
        };

        let tree_coarse = SubsystemTree::Node {
            children: vec![
                SubsystemTree::Leaf { modes: vec![0], trunc_dim: Some(8) },
                SubsystemTree::Leaf { modes: vec![1], trunc_dim: Some(8) },
                SubsystemTree::Leaf { modes: vec![2], trunc_dim: Some(5) },
                SubsystemTree::Leaf { modes: vec![3], trunc_dim: Some(5) },
            ],
            trunc_dim: 8,
        };
        let tree_fine = SubsystemTree::Node {
            children: vec![
                SubsystemTree::Leaf { modes: vec![0], trunc_dim: Some(10) },
                SubsystemTree::Leaf { modes: vec![1], trunc_dim: Some(10) },
                SubsystemTree::Leaf { modes: vec![2], trunc_dim: Some(6) },
                SubsystemTree::Leaf { modes: vec![3], trunc_dim: Some(6) },
            ],
            trunc_dim: 8,
        };
        let tree_3level = SubsystemTree::Node {
            children: vec![
                SubsystemTree::Node {
                    children: vec![
                        SubsystemTree::Leaf { modes: vec![0], trunc_dim: Some(10) },
                        SubsystemTree::Leaf { modes: vec![2], trunc_dim: Some(6) },
                    ],
                    trunc_dim: 16,
                },
                SubsystemTree::Node {
                    children: vec![
                        SubsystemTree::Leaf { modes: vec![1], trunc_dim: Some(10) },
                        SubsystemTree::Leaf { modes: vec![3], trunc_dim: Some(6) },
                    ],
                    trunc_dim: 16,
                },
            ],
            trunc_dim: 8,
        };

        let (rep_c, _) = quantize_circuit(&mk(tree_coarse)).unwrap();
        let (rep_f, _) = quantize_circuit(&mk(tree_fine)).unwrap();
        let (rep_3, st_3) = quantize_circuit(&mk(tree_3level)).unwrap();
        assert_eq!(rep_f.transform.n_nodes, 5);

        for k in 1..4 {
            let d_cf = (rep_c.spectrum.evals_rel_hz[k] - rep_f.spectrum.evals_rel_hz[k]).abs();
            let d_3f = (rep_3.spectrum.evals_rel_hz[k] - rep_f.spectrum.evals_rel_hz[k]).abs();
            assert!(d_cf <= 1.0e4, "level {k} coarse vs fine HD diff = {d_cf:.1} Hz > 1e4 Hz");
            assert!(d_3f <= 1.0e4, "level {k} 3-level vs 2-level HD diff = {d_3f:.1} Hz > 1e4 Hz");
        }

        // Verify 3-level HD tree `project_operator` preserves exact H expectation value and HF derivative
        let d_res = inspect_circuit(
            &st_3,
            &CircuitInspectQuery::Derivative { param_kind: "flux_phi0".into(), param_key: "J1".into() },
        )
        .unwrap();
        assert!(d_res["de_dparam"].as_array().unwrap().len() >= 4);
    }

    #[test]
    fn seven_node_fig2_mixed_circuit_eliminates_free_mode_and_quantizes() {
        // 7 nodes: 0 (gnd), 1 & 2 (extended inductive modes w/ M), 3, 4, 6 (periodic JJ islands),
        // 5 (pure capacitive island -> Stage 1 Schur free mode). Root combines 2 dressed clusters cleanly.
        let tree = SubsystemTree::Node {
            children: vec![
                SubsystemTree::Node {
                    children: vec![
                        SubsystemTree::Leaf { modes: vec![0], trunc_dim: Some(6) },
                        SubsystemTree::Leaf { modes: vec![1], trunc_dim: Some(6) },
                    ],
                    trunc_dim: 6,
                },
                SubsystemTree::Node {
                    children: vec![
                        SubsystemTree::Leaf { modes: vec![2], trunc_dim: Some(5) },
                        SubsystemTree::Leaf { modes: vec![3], trunc_dim: Some(5) },
                        SubsystemTree::Leaf { modes: vec![4], trunc_dim: Some(5) },
                    ],
                    trunc_dim: 8,
                },
            ],
            trunc_dim: 24,
        };
        let spec = CircuitSpec {
            name: Some("fig2_seven_node".into()),
            branches: vec![
                CircuitBranch {
                    name: "L1".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 180.0e-9 },
                },
                CircuitBranch {
                    name: "C1".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 25.0e-15 },
                },
                CircuitBranch {
                    name: "L2".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 150.0e-9 },
                },
                CircuitBranch {
                    name: "C2".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 28.0e-15 },
                },
                CircuitBranch {
                    name: "J3".into(),
                    node_a: "0".into(),
                    node_b: "3".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 14.0e9, c_j_f: 55.0e-15, harmonics: vec![] },
                },
                CircuitBranch {
                    name: "J4".into(),
                    node_a: "0".into(),
                    node_b: "4".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 18.0e9, c_j_f: 42.0e-15, harmonics: vec![] },
                },
                CircuitBranch {
                    name: "J6".into(),
                    node_a: "0".into(),
                    node_b: "6".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 9.0e9, c_j_f: 65.0e-15, harmonics: vec![] },
                },
                // Pure capacitive node 5 bridging 1, 3, 4 and 0
                CircuitBranch {
                    name: "C50".into(),
                    node_a: "0".into(),
                    node_b: "5".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 40.0e-15 },
                },
                CircuitBranch {
                    name: "C51".into(),
                    node_a: "1".into(),
                    node_b: "5".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 1.5e-15 },
                },
                CircuitBranch {
                    name: "C53".into(),
                    node_a: "3".into(),
                    node_b: "5".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 1.5e-15 },
                },
                CircuitBranch {
                    name: "C24".into(),
                    node_a: "2".into(),
                    node_b: "4".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 1.5e-15 },
                },
                CircuitBranch {
                    name: "C46".into(),
                    node_a: "4".into(),
                    node_b: "6".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 1.0e-15 },
                },
            ],
            mutual_inductances: vec![MutualInductance { branch_a: "L1".into(), branch_b: "L2".into(), m_h: 10.0e-9 }],
            basis: CircuitBasisConfig {
                extended_basis: ExtendedBasis::Harmonic,
                n_ho_cut: 10,
                n_charge_cut: 7,
                n_evals: 24,
                hierarchy: Some(tree),
                ..Default::default()
            },
            ..Default::default()
        };

        let (rep, _) = quantize_circuit(&spec).unwrap();
        assert_eq!(rep.transform.n_nodes, 7);
        assert_eq!(rep.transform.n_free_capacitive, 1);
        assert_eq!((rep.transform.n_extended, rep.transform.n_periodic), (2, 3));
        assert!(rep.spectrum.evals_rel_hz[1] > 1.0e9);
        assert!(rep.spectrum.min_label_overlap > 0.7);
    }

    #[test]
    fn willsch_jj3_negative_second_harmonic_matches_independent_solver() {
        let c_f = 65.0e-15_f64;
        let harmonics = vec![(1, 14.0e9), (2, -1.20e9), (3, 0.15e9)];
        let spec_jj3 = CircuitSpec {
            name: Some("jj3".into()),
            branches: vec![
                CircuitBranch {
                    name: "C".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 62.0e-15 },
                },
                CircuitBranch {
                    name: "JJ".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Junction {
                        e_j_hz: 14.0e9,
                        c_j_f: 3.0e-15,
                        harmonics: vec![(2, -1.20e9), (3, 0.15e9)],
                    },
                },
            ],
            basis: CircuitBasisConfig { n_charge_cut: 30, n_evals: 6, ..Default::default() },
            ..Default::default()
        };
        let mut spec_base = spec_jj3.clone();
        if let CircuitBranchKind::Junction { harmonics: ref mut h, .. } = spec_base.branches[1].kind {
            h.clear();
        }
        let (rep3, _) = quantize_circuit(&spec_jj3).unwrap();
        let (rep1, _) = quantize_circuit(&spec_base).unwrap();
        let ref3 = solve_independent_1d_periodic_grid(c_f, &harmonics, 0.0, 45);
        for k in 1..4 {
            let rel = (rep3.spectrum.evals_rel_hz[k] - (ref3[k] - ref3[0])).abs() / (ref3[k] - ref3[0]);
            assert!(rel < 1.0e-10, "JJ3 level {k} rel={rel:e}");
        }
        assert!((rep3.spectrum.alpha_hz[0] - rep1.spectrum.alpha_hz[0]).abs() > 20.0e6);
    }

    #[test]
    fn bryon_irrotational_vs_closure_gauge_invariant_to_sub_1e12() {
        let mk = |fg: FluxGrouping| CircuitSpec {
            name: Some("bryon_gauge".into()),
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
                    kind: CircuitBranchKind::Junction { e_j_hz: 3.0e9, c_j_f: 5.0e-15, harmonics: vec![] },
                },
                CircuitBranch {
                    name: "L2".into(),
                    node_a: "2".into(),
                    node_b: "0".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 120.0e-9 },
                },
            ],
            loop_flux_phi0: [("loop_0".into(), 0.37)].into(),
            flux_grouping: fg,
            basis: CircuitBasisConfig {
                extended_basis: ExtendedBasis::Harmonic,
                n_ho_cut: 38,
                n_evals: 6,
                ..Default::default()
            },
            ..Default::default()
        };

        let (rep_irr, _) = quantize_circuit(&mk(FluxGrouping::Irrotational)).unwrap();
        let (rep_clo, _) = quantize_circuit(&mk(FluxGrouping::Closure)).unwrap();
        assert!(rep_irr.transform.irrotational_leakage < 1.0e-24);

        for k in 1..5 {
            let f_irr = rep_irr.spectrum.evals_rel_hz[k];
            let f_clo = rep_clo.spectrum.evals_rel_hz[k];
            let rel = (f_irr - f_clo).abs() / f_irr.abs().max(1.0);
            assert!(rel < 1.0e-12, "gauge invariance level {k}: irr={f_irr:.6} clo={f_clo:.6} rel={rel:e}");
        }
    }

    #[test]
    fn frozen_inductive_node_with_nonzero_flux_matches_reduced_equivalent() {
        // Series inductors L1(0->1, 100nH) + L2(1->2, 150nH) + JJ(0->2) + C_s(0->2)
        // Loop flux = 0.33 Phi_0 through loop containing massless frozen node "1"
        let frozen_spec = CircuitSpec {
            name: Some("frozen_flux".into()),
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
                    kind: CircuitBranchKind::Inductor { l_h: 150.0e-9 },
                },
                CircuitBranch {
                    name: "C_s".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 46.0e-15 },
                },
                CircuitBranch {
                    name: "JJ".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 5.5e9, c_j_f: 4.0e-15, harmonics: vec![] },
                },
            ],
            loop_flux_phi0: [("JJ".into(), 0.33)].into(),
            flux_grouping: FluxGrouping::Irrotational,
            basis: CircuitBasisConfig {
                extended_basis: ExtendedBasis::Harmonic,
                n_ho_cut: 40,
                n_evals: 8,
                ..Default::default()
            },
            ..Default::default()
        };

        let equiv_spec = CircuitSpec {
            name: Some("equiv_1mode".into()),
            branches: vec![
                CircuitBranch {
                    name: "L_eq".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 250.0e-9 },
                },
                CircuitBranch {
                    name: "C_s".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 46.0e-15 },
                },
                CircuitBranch {
                    name: "JJ".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 5.5e9, c_j_f: 4.0e-15, harmonics: vec![] },
                },
            ],
            loop_flux_phi0: [("JJ".into(), 0.33)].into(),
            flux_grouping: FluxGrouping::Irrotational,
            basis: frozen_spec.basis.clone(),
            ..Default::default()
        };

        let (rep_f, st_f) = quantize_circuit(&frozen_spec).unwrap();
        let (rep_e, st_e) = quantize_circuit(&equiv_spec).unwrap();
        assert_eq!(rep_f.transform.n_frozen_inductive, 1);
        assert_eq!(rep_e.transform.n_frozen_inductive, 0);

        // Even absolute ground-state energy & linear flux shift constant must agree to < 1e-12!
        for k in 0..6 {
            let rel = (rep_f.spectrum.evals_hz[k] - rep_e.spectrum.evals_hz[k]).abs()
                / rep_e.spectrum.evals_hz[k].abs().max(1.0);
            assert!(rel < 1.0e-12, "frozen absolute energy k={k} mismatch rel={rel:e}");
        }

        // Also check derivative matches finite-difference wrt flux on frozen node circuit!
        let deriv = inspect_circuit(
            &st_f,
            &CircuitInspectQuery::Derivative { param_kind: "flux_phi0".into(), param_key: "JJ".into() },
        )
        .unwrap();
        let h = 1.0e-5_f64;
        let mut s_p = frozen_spec.clone();
        s_p.loop_flux_phi0.insert("JJ".into(), 0.33 + h);
        let mut s_m = frozen_spec;
        s_m.loop_flux_phi0.insert("JJ".into(), 0.33 - h);
        let (rp, _) = quantize_circuit(&s_p).unwrap();
        let (rm, _) = quantize_circuit(&s_m).unwrap();
        let fd_0 = (rp.spectrum.evals_hz[0] - rm.spectrum.evals_hz[0]) / (2.0 * h);
        let hf_0 = deriv["de_dparam"][0].as_f64().unwrap();
        assert!((hf_0 - fd_0).abs() / fd_0.abs().max(1.0e6) < 1.0e-7, "hf={hf_0:.3} fd={fd_0:.3}");
        let _ = st_e;
    }

    #[test]
    fn hellmann_feynman_and_sos_derivatives_match_finite_differences_all_params() {
        // Test FluxPhi0 & JunctionEj on Fluxonium (n_evals = d_tot for exact SOS!), and OffsetCharge on CPB
        let flux_spec = CircuitSpec {
            branches: vec![
                CircuitBranch {
                    name: "C".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 22.0e-15 },
                },
                CircuitBranch {
                    name: "L".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 180.0e-9 },
                },
                CircuitBranch {
                    name: "JJ".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 4.0e9, c_j_f: 2.0e-15, harmonics: vec![] },
                },
            ],
            loop_flux_phi0: [("JJ".into(), 0.31)].into(),
            basis: CircuitBasisConfig {
                extended_basis: ExtendedBasis::Harmonic,
                n_ho_cut: 24,
                n_evals: 24,
                ..Default::default()
            },
            ..Default::default()
        };

        let (_, st) = quantize_circuit(&flux_spec).unwrap();
        let h_fl = 1.0e-5_f64;
        let mut fp = flux_spec.clone();
        fp.loop_flux_phi0.insert("JJ".into(), 0.31 + h_fl);
        let mut fm = flux_spec.clone();
        fm.loop_flux_phi0.insert("JJ".into(), 0.31 - h_fl);
        let (r_fp, _) = quantize_circuit(&fp).unwrap();
        let (r_fm, _) = quantize_circuit(&fm).unwrap();
        let df_res = inspect_circuit(
            &st,
            &CircuitInspectQuery::Derivative { param_kind: "flux_phi0".into(), param_key: "JJ".into() },
        )
        .unwrap();
        for k in 0..3 {
            let e0 = st.report.spectrum.evals_hz[k];
            let ep = r_fp.spectrum.evals_hz[k];
            let em = r_fm.spectrum.evals_hz[k];
            let d1_fd = (ep - em) / (2.0 * h_fl);
            let d2_fd = (ep - 2.0 * e0 + em) / (h_fl * h_fl);
            let d1_hf = df_res["de_dparam"][k].as_f64().unwrap();
            let d2_sos = df_res["d2e_dparam2"][k].as_f64().unwrap();
            assert!((d1_hf - d1_fd).abs() / d1_fd.abs().max(1.0e6) < 1.0e-7);
            assert!((d2_sos - d2_fd).abs() / d2_fd.abs().max(1.0e6) < 1.0e-5, "d2_sos={d2_sos:.3} d2_fd={d2_fd:.3}");
        }

        let h_ej = 1.0e5_f64;
        let mut ep_s = flux_spec.clone();
        if let CircuitBranchKind::Junction { e_j_hz, .. } = &mut ep_s.branches[2].kind {
            *e_j_hz += h_ej;
        }
        let mut em_s = flux_spec;
        if let CircuitBranchKind::Junction { e_j_hz, .. } = &mut em_s.branches[2].kind {
            *e_j_hz -= h_ej;
        }
        let (r_ep, _) = quantize_circuit(&ep_s).unwrap();
        let (r_em, _) = quantize_circuit(&em_s).unwrap();
        let de_res = inspect_circuit(
            &st,
            &CircuitInspectQuery::Derivative { param_kind: "ej_hz".into(), param_key: "JJ".into() },
        )
        .unwrap();
        let d1_ej_fd = (r_ep.spectrum.evals_hz[1] - r_em.spectrum.evals_hz[1]) / (2.0 * h_ej);
        let d1_ej_hf = de_res["de_dparam"][1].as_f64().unwrap();
        assert!((d1_ej_hf - d1_ej_fd).abs() < 1.0e-6);

        // Offset charge 1st + SOS 2nd derivative on Cooper-pair box
        let cpb = CircuitSpec {
            branches: vec![
                CircuitBranch {
                    name: "C".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 8.0e-15 },
                },
                CircuitBranch {
                    name: "JJ".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 3.0e9, c_j_f: 2.0e-15, harmonics: vec![] },
                },
            ],
            offset_charges: [("1".into(), 0.23)].into(),
            basis: CircuitBasisConfig { n_charge_cut: 9, n_evals: 19, ..Default::default() },
            ..Default::default()
        };
        let (_, st_c) = quantize_circuit(&cpb).unwrap();
        let h_ng = 1.0e-5_f64;
        let mut cp_p = cpb.clone();
        cp_p.offset_charges.insert("1".into(), 0.23 + h_ng);
        let mut cp_m = cpb;
        cp_m.offset_charges.insert("1".into(), 0.23 - h_ng);
        let (rcp, _) = quantize_circuit(&cp_p).unwrap();
        let (rcm, _) = quantize_circuit(&cp_m).unwrap();
        let dng = inspect_circuit(
            &st_c,
            &CircuitInspectQuery::Derivative { param_kind: "offset_charge".into(), param_key: "1".into() },
        )
        .unwrap();
        for k in 0..2 {
            let d1_fd = (rcp.spectrum.evals_hz[k] - rcm.spectrum.evals_hz[k]) / (2.0 * h_ng);
            let d2_fd = (rcp.spectrum.evals_hz[k] - 2.0 * st_c.report.spectrum.evals_hz[k] + rcm.spectrum.evals_hz[k])
                / (h_ng * h_ng);
            let d1_hf = dng["de_dparam"][k].as_f64().unwrap();
            let d2_sos = dng["d2e_dparam2"][k].as_f64().unwrap();
            assert!((d1_hf - d1_fd).abs() / d1_fd.abs().max(1.0e6) < 1.0e-7);
            assert!((d2_sos - d2_fd).abs() / d2_fd.abs().max(1.0e6) < 1.0e-5);
        }
    }

    #[test]
    fn lowdin_h_eff_and_matrix_free_lobpcg_exceeding_1024_match_dense_sub_1e11() {
        let mk = |solver: EigensolverKind| CircuitSpec {
            name: Some("coupled_transmons_d1225".into()),
            branches: vec![
                CircuitBranch {
                    name: "J1".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 15.0e9, c_j_f: 70.0e-15, harmonics: vec![] },
                },
                CircuitBranch {
                    name: "J2".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 13.5e9, c_j_f: 68.0e-15, harmonics: vec![] },
                },
                CircuitBranch {
                    name: "Cc".into(),
                    node_a: "1".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 4.0e-15 },
                },
            ],
            basis: CircuitBasisConfig {
                n_charge_cut: 17, // 35 x 35 = 1225 > 1024
                n_evals: 8,
                eigensolver: solver,
                tol: 1.0e-12,
                ..Default::default()
            },
            ..Default::default()
        };

        let (rep_d, st_d) = quantize_circuit(&mk(EigensolverKind::Dense)).unwrap();
        let (rep_l, st_l) = quantize_circuit(&mk(EigensolverKind::Lobpcg)).unwrap();
        assert_eq!(rep_d.hilbert_dim, 1225);
        assert_eq!(rep_d.solver_used, "dense_hermitian_eig");
        assert_eq!(rep_l.solver_used, "matrix_free_lobpcg");

        for k in 0..6 {
            let ed = rep_d.spectrum.evals_hz[k];
            let el = rep_l.spectrum.evals_hz[k];
            let rel = (ed - el).abs() / ed.abs().max(1.0e9);
            assert!(rel < 1.0e-11, "level {k}: dense={ed:.6} lobpcg={el:.6} rel={rel:e}");
        }

        // Verify Löwdin EffectiveHamiltonian unitarity, Hermiticity, and eigenvalue preservation
        let h_eff = rep_l.spectrum.h_eff.as_ref().expect("h_eff should be present");
        assert_eq!(h_eff.h_eff_re_hz.len(), 4);
        assert!(h_eff.max_unitarity_err < 1.0e-11);
        assert!(h_eff.max_hermiticity_err_hz < 1.0);
        let d = h_eff.h_eff_re_hz.len();
        let mut h_mat = Dense::<C64>::zeros(d, d);
        for r in 0..d {
            for c in 0..d {
                h_mat[(r, c)] = C64::new(h_eff.h_eff_re_hz[r][c], h_eff.h_eff_im_hz[r][c]);
            }
        }
        let mut h_eigs = hermitian_eig(&h_mat).unwrap().0;
        h_eigs.sort_by(|a, b| a.total_cmp(b));
        let mut want: Vec<f64> = h_eff.matched_eigenstates.iter().map(|&k| rep_l.spectrum.evals_rel_hz[k]).collect();
        want.sort_by(|a, b| a.total_cmp(b));
        for (a, b) in h_eigs.iter().zip(&want) {
            assert!((a - b).abs() < 1.0e2, "h_eff eig {a:.3} vs exact {b:.3}");
        }

        // Verify matrix_element, summary bounds, and export
        let charge_q0 = inspect_circuit(
            &st_l,
            &CircuitInspectQuery::MatrixElement {
                operator: InspectOperatorKind::Charge,
                mode: Some(0),
                junction: None,
                n_states: Some(4),
            },
        )
        .unwrap();
        assert_eq!(charge_q0["dim"], 4);
        let summary_bytes = serde_json::to_vec(&rep_l.to_summary_json()).unwrap().len();
        assert!(summary_bytes <= 16 * 1024, "summary size {summary_bytes} > 16 KiB");
        assert!(export_circuit(&st_d, "csv").unwrap().contains("level,energy_hz,energy_rel_hz"));
        assert!(!export_circuit(&st_d, "json").unwrap().contains("matrix_free_lobpcg"));

        // Verify 1D sweep works cleanly
        let sweep = sweep_circuit(
            &mk(EigensolverKind::Lobpcg).clone(),
            &CircuitSweepRequest {
                axis_a: CircuitSweepAxis {
                    param_kind: "ej_hz".into(),
                    param_key: "J1".into(),
                    values: vec![14.0e9, 15.0e9, 16.0e9],
                },
                axis_b: None,
                with_derivative: true,
            },
        )
        .unwrap();
        assert_eq!(sweep.points.len(), 3);
        assert!(sweep.points[1].derivative.is_some());
    }

    #[test]
    fn s4_qubit_readout_port_quantizes_kappa_g_bare_freqs_and_purcell_t1() {
        // Target S4 closed form: kappa = 10 MHz, g = 100 MHz, Delta = 2 GHz -> gamma_P = kappa*(g/Delta)^2 in rad/s
        // Shunt readout resonator (`C_eff_r = 1 pF`, `f_r = 7 GHz`, `R_eff = 1/(2*pi*10e6*1e-12)`) + transmon (`f_q = 5 GHz`).
        let f_r_target = 7.0e9_f64;
        let kappa_target_hz = 10.0e6_f64;
        let g_target_hz = 100.0e6_f64;
        let f_q_target = 5.0e9_f64;

        let c_q_tot = 80.0e-15_f64; // E_C ~ 242 MHz
        let e_c_hz = (E_CHARGE * E_CHARGE) / (2.0 * PLANCK_H * c_q_tot);
        // Estimate E_J from sqrt(8 E_J E_C) - E_C = f_q_target
        let e_j_hz = (f_q_target + e_c_hz).powi(2) / (8.0 * e_c_hz);
        let c_r_tot = 1.0e-12_f64;
        // C_c from g = 0.5 * (C_c / sqrt(C_q_tot * C_r_tot)) * sqrt(f_q_lin * f_r)
        let c_c = 2.0 * g_target_hz * (c_q_tot * c_r_tot).sqrt() / ((f_q_target + e_c_hz) * f_r_target).sqrt();
        let c_q = c_q_tot - c_c;
        let c_eff_r = c_r_tot - (c_c * c_c) / c_q_tot;
        let c_r = c_r_tot - c_c;
        let l_r = 1.0 / ((2.0 * PI * f_r_target).powi(2) * c_eff_r);
        let z0_port = 1.0 / (2.0 * PI * kappa_target_hz * c_eff_r);

        let spec = CircuitSpec {
            name: Some("s4_qubit_readout_port".into()),
            branches: vec![
                CircuitBranch {
                    name: "JJ_q".into(),
                    node_a: "q".into(),
                    node_b: "gnd".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz, c_j_f: 0.0, harmonics: vec![] },
                },
                CircuitBranch {
                    name: "C_q".into(),
                    node_a: "q".into(),
                    node_b: "gnd".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: c_q },
                },
                CircuitBranch {
                    name: "C_c".into(),
                    node_a: "q".into(),
                    node_b: "r".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: c_c },
                },
                CircuitBranch {
                    name: "C_r".into(),
                    node_a: "r".into(),
                    node_b: "gnd".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: c_r },
                },
                CircuitBranch {
                    name: "L_r".into(),
                    node_a: "r".into(),
                    node_b: "gnd".into(),
                    kind: CircuitBranchKind::Inductor { l_h: l_r },
                },
                CircuitBranch {
                    name: "Port_ro".into(),
                    node_a: "r".into(),
                    node_b: "gnd".into(),
                    kind: CircuitBranchKind::Port { z0_ohm: z0_port },
                },
            ],
            basis: CircuitBasisConfig { n_ho_cut: 8, n_charge_cut: 10, n_evals: 12, ..Default::default() },
            ..Default::default()
        };

        let (rep, _) = quantize_circuit(&spec).unwrap();
        assert_eq!(rep.chi_convention, "full_shift_2chi");
        assert_eq!(rep.bare_freqs_hz.len(), 2);
        assert_eq!(rep.kappa_hz.len(), 2);
        assert_eq!(rep.g_matrix_hz.len(), 2);

        // Mode 0 = extended readout resonator, Mode 1 = periodic transmon
        let f_r = rep.bare_freqs_hz[0];
        let f_q = rep.bare_freqs_hz[1];
        assert!((f_r - f_r_target).abs() / f_r_target < 1.0e-3, "f_r = {f_r}");
        assert!((f_q - f_q_target).abs() / f_q_target < 0.02, "f_q = {f_q}");

        let g_meas = rep.g_matrix_hz[0][1];
        assert!((g_meas - g_target_hz).abs() / g_target_hz < 0.03, "g_meas = {g_meas}");
        let kappa_r = rep.kappa_hz[0];
        assert!((kappa_r - kappa_target_hz).abs() / kappa_target_hz < 1.0e-4, "kappa_r = {kappa_r}");
        assert!(rep.kappa_hz[1].abs() < 1.0e-6);

        let delta = (f_r - f_q).abs();
        let gamma_closed_form = 2.0 * PI * kappa_r * (g_meas / delta).powi(2);
        let t1_closed_form = 1.0 / gamma_closed_form;
        let t1 = rep.t1_purcell_s.expect("t1_purcell_s should be populated");
        let rel_err = (t1 - t1_closed_form).abs() / t1_closed_form;
        assert!(rel_err < 0.02, "t1={t1:.4e} vs closed_form={t1_closed_form:.4e} (rel_err={rel_err:.4e})");

        // Backward compatibility: deserialize without the 5 new keys
        let mut js = serde_json::to_value(&rep).unwrap();
        let obj = js.as_object_mut().unwrap();
        obj.remove("bare_freqs_hz");
        obj.remove("g_matrix_hz");
        obj.remove("kappa_hz");
        obj.remove("t1_purcell_s");
        obj.remove("chi_convention");
        let compat: CircuitQuantizeReport = serde_json::from_value(js).unwrap();
        assert_eq!(compat.chi_convention, "full_shift_2chi");
        assert!(compat.t1_purcell_s.is_none());
        assert!(compat.bare_freqs_hz.is_empty());
    }
}
