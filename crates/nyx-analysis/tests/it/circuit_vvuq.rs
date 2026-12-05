// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! ASME V&V 20 strict `AND` benchmark suite & Tier A `0-ULP` determinism verification for pure-Rust
//! circuit quantization, Hierarchical Diagonalization, Foster/FEM bridge, and dressed-state coherence.

#![allow(clippy::needless_range_loop)]

use femcore::linalg::dense::{hermitian_eig, Dense};
use femcore::linalg::scalar::C64;
use nyx_analysis::circuit::deprit::power_of_linear_form;
use nyx_analysis::circuit::foster::{eval_foster_z_open, eval_rom_z_open, synthesize_foster_network, FosterOptions};
use nyx_analysis::circuit::yurke_denker_spectral_density;
use nyx_analysis::circuit::{
    analyze_1d_instanton_potential, analyze_brayton_moser_stability, analyze_circuit_deprit, analyze_circuit_instanton,
    build_circuit_graph, build_dimensionless_drive_operator, chebyshev_propagate_dense, check_controllability,
    check_herglotz_nevanlinna_sum_rules, compute_bode_fano_bounds, compute_coherence, compute_csm_multi_block,
    compute_floquet_analysis, compute_open_system, compute_spectral_bounds, compute_spectral_derivatives,
    csm_block_diagonalize_matrix, eval_rom_lossy_nonreciprocal_z_open, fano_two_pole_limit,
    finite_order_chebyshev_reflection, inspect_circuit, inspect_circuit_with_rom, kato_temple_intervals,
    krotov_optimize_pulse, monodromy_quasienergies, quantize_circuit, snf_i128, solve_adaptive_ml_mctdh,
    solve_deprit_lie_normal_form, solve_open_system_from_matrices, sweep_circuit, synthesize_kyp_multiport,
    time_evolve_circuit, zak_modular_stabilizers, BodeFanoReport, BodeFanoRequest, BosonPoly, CircuitDerivParam,
    CircuitInspectQuery, CircuitQuantizeReport, CircuitSweepAxis, CircuitSweepRequest, CoherenceRequest, CsmBlockSpec,
    CsmMultiBlockResult, DepritNormalFormReport, DepritRequest, EvalDeriv, FloquetReport, FloquetRequest,
    InspectOperatorKind, InspectOperatorTarget, InstantonReport, InstantonRequest, KrotovOptions, OpenSystemReport,
    OpenSystemRequest, SpectralBoundsReport, SynthesizedPassiveMultiport, TimeEvolveReport, TimeEvolveRequest,
    WeylGateAnalysis,
};
use nyx_analysis::epr::{jj_flux_scale, EPS0, E_CHARGE, MU0, PLANCK_H};
use nyx_analysis::hamiltonian_with_params;
use nyx_physics::{
    CircuitBasisConfig, CircuitBranch, CircuitBranchKind, CircuitRom, CircuitSpec, EigensolverKind, ExtendedBasis,
    FluxGrouping, GyratorCoupling, ModeEnergyRow, MutualInductance, RomPort, SolveResult, SubsystemTree,
};
use serde_json::{json, Value};
use std::f64::consts::PI;

fn load_vvuq_spec() -> Value {
    serde_json::from_str(include_str!("../../../../benchmarks/validation/circuit_chitta2022.json"))
        .expect("benchmarks/validation/circuit_chitta2022.json must parse as valid JSON")
}

/// Enforces ASME V&V 20 strict `AND` gate: solver residual AND boundary occupation AND label overlap.
fn assert_strict_health(spec: &Value, rep: &CircuitQuantizeReport, ctx: &str, check_overlap: bool) {
    let gate = &spec["strict_health_gate"];
    let max_res = gate["max_residual_hz_norm"].as_f64().unwrap();
    let max_bocc = gate["max_boundary_occupation"].as_f64().unwrap();
    let min_ov = gate["min_label_overlap"].as_f64().unwrap();

    assert!(
        rep.max_residual <= max_res,
        "[{ctx}] ASME AND gate failed: residual {:e} > {:e}",
        rep.max_residual,
        max_res
    );
    assert!(
        rep.spectrum.max_boundary_occupation <= max_bocc,
        "[{ctx}] ASME AND gate failed: boundary_occ {:e} > {:e}",
        rep.spectrum.max_boundary_occupation,
        max_bocc
    );
    if check_overlap {
        assert!(
            rep.spectrum.min_label_overlap >= min_ov,
            "[{ctx}] ASME AND gate failed: min_label_overlap {:.4} < {:.4}",
            rep.spectrum.min_label_overlap,
            min_ov
        );
    }
}

fn independent_1d_charge_grid(c_tot_f: f64, harmonics: &[(u32, f64)], n_g: f64, n_cut: isize) -> Vec<f64> {
    let dim = (2 * n_cut + 1) as usize;
    let ec_hz = (E_CHARGE * E_CHARGE) / (2.0 * PLANCK_H * c_tot_f);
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

fn fluxonium_spec(
    ec_hz: f64,
    el_hz: f64,
    ej_hz: f64,
    phi_ext_phi0: f64,
    ext: ExtendedBasis,
    cut: usize,
) -> CircuitSpec {
    let c_tot = (E_CHARGE * E_CHARGE) / (2.0 * PLANCK_H * ec_hz);
    let l_h = jj_flux_scale() / el_hz;
    let basis = match ext {
        ExtendedBasis::Harmonic => {
            CircuitBasisConfig { extended_basis: ext, n_ho_cut: cut, n_evals: 8, ..Default::default() }
        }
        ExtendedBasis::SincDvr => {
            CircuitBasisConfig { extended_basis: ext, n_dvr: cut, n_evals: 8, ..Default::default() }
        }
        ExtendedBasis::PoDvr => {
            CircuitBasisConfig { extended_basis: ext, n_po_dvr: cut, n_evals: 8, ..Default::default() }
        }
        ExtendedBasis::ZakModular => {
            let q = 2usize.max((cut as f64).sqrt().round() as usize);
            let p = (cut / q).max(2);
            CircuitBasisConfig {
                extended_basis: ext,
                n_dvr: cut,
                n_zak_q: q,
                n_zak_p: p,
                n_evals: 8,
                ..Default::default()
            }
        }
    };
    CircuitSpec {
        name: Some("fluxonium".into()),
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
                kind: CircuitBranchKind::Junction { e_j_hz: ej_hz, c_j_f: 0.0, harmonics: vec![] },
            },
        ],
        loop_flux_phi0: [("JJ".into(), phi_ext_phi0)].into(),
        basis,
        ..Default::default()
    }
}

fn zero_pi_spec(c_shunt_f: f64, c_j_f: f64, l_h: f64, ej_hz: f64, asym_frac: f64, use_hd: bool) -> CircuitSpec {
    CircuitSpec {
        name: Some("zero_pi".into()),
        branches: vec![
            CircuitBranch {
                name: "C_02".into(),
                node_a: "0".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Capacitor { c_f: c_shunt_f },
            },
            CircuitBranch {
                name: "C_13".into(),
                node_a: "1".into(),
                node_b: "3".into(),
                kind: CircuitBranchKind::Capacitor { c_f: c_shunt_f * (1.0 + asym_frac) },
            },
            CircuitBranch {
                name: "L_03".into(),
                node_a: "0".into(),
                node_b: "3".into(),
                kind: CircuitBranchKind::Inductor { l_h },
            },
            CircuitBranch {
                name: "L_12".into(),
                node_a: "1".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Inductor { l_h: l_h * (1.0 - asym_frac) },
            },
            CircuitBranch {
                name: "JJ_01".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Junction { e_j_hz: ej_hz, c_j_f, harmonics: vec![] },
            },
            CircuitBranch {
                name: "JJ_23".into(),
                node_a: "2".into(),
                node_b: "3".into(),
                kind: CircuitBranchKind::Junction { e_j_hz: ej_hz * (1.0 + asym_frac), c_j_f, harmonics: vec![] },
            },
        ],
        basis: CircuitBasisConfig {
            extended_basis: ExtendedBasis::Harmonic,
            n_ho_cut: 10,
            n_charge_cut: 10,
            n_evals: 8,
            hierarchy: use_hd.then(|| SubsystemTree::Node {
                children: vec![
                    SubsystemTree::Leaf { modes: vec![0, 1], trunc_dim: Some(24) },
                    SubsystemTree::Leaf { modes: vec![2], trunc_dim: Some(15) },
                ],
                trunc_dim: 24,
            }),
            ..Default::default()
        },
        ..Default::default()
    }
}

fn five_node_coupled_fluxonia_spec(use_3level: bool) -> CircuitSpec {
    let hierarchy = if use_3level {
        SubsystemTree::Node {
            children: vec![
                SubsystemTree::Node {
                    children: vec![
                        SubsystemTree::Leaf { modes: vec![0], trunc_dim: Some(8) },
                        SubsystemTree::Leaf { modes: vec![2], trunc_dim: Some(6) },
                    ],
                    trunc_dim: 12,
                },
                SubsystemTree::Node {
                    children: vec![
                        SubsystemTree::Leaf { modes: vec![1], trunc_dim: Some(8) },
                        SubsystemTree::Leaf { modes: vec![3], trunc_dim: Some(6) },
                    ],
                    trunc_dim: 12,
                },
            ],
            trunc_dim: 16,
        }
    } else {
        SubsystemTree::Node {
            children: vec![
                SubsystemTree::Leaf { modes: vec![0, 2], trunc_dim: Some(12) },
                SubsystemTree::Leaf { modes: vec![1, 3], trunc_dim: Some(12) },
            ],
            trunc_dim: 16,
        }
    };
    CircuitSpec {
        name: Some("two_fluxonium_coupler_app_a2".into()),
        branches: vec![
            CircuitBranch {
                name: "C1".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Capacitor { c_f: 30.0e-15 },
            },
            CircuitBranch {
                name: "L1".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Inductor { l_h: 60.0e-9 },
            },
            CircuitBranch {
                name: "J1".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Junction { e_j_hz: 2.0e9, c_j_f: 2.0e-15, harmonics: vec![] },
            },
            CircuitBranch {
                name: "C2".into(),
                node_a: "0".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Capacitor { c_f: 32.0e-15 },
            },
            CircuitBranch {
                name: "L2".into(),
                node_a: "0".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Inductor { l_h: 75.0e-9 },
            },
            CircuitBranch {
                name: "J2".into(),
                node_a: "0".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Junction { e_j_hz: 2.2e9, c_j_f: 2.0e-15, harmonics: vec![] },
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
                kind: CircuitBranchKind::Junction { e_j_hz: 11.0e9, c_j_f: 55.0e-15, harmonics: vec![] },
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
                kind: CircuitBranchKind::Junction { e_j_hz: 13.0e9, c_j_f: 44.0e-15, harmonics: vec![] },
            },
        ],
        loop_flux_phi0: [("J1".into(), 0.25), ("J2".into(), 0.18)].into(),
        basis: CircuitBasisConfig {
            extended_basis: ExtendedBasis::Harmonic,
            n_ho_cut: 10,
            n_charge_cut: 8,
            n_evals: 16,
            hierarchy: Some(hierarchy),
            ..Default::default()
        },
        ..Default::default()
    }
}

#[test]
fn vvuq_transmon_mathieu_benchmark() {
    let spec = load_vvuq_spec();
    let cfg = &spec["cases"]["transmon_mathieu"];
    let c_s_f = cfg["c_s_f"].as_f64().unwrap();
    let c_j_f = cfg["c_j_f"].as_f64().unwrap();
    let e_j_hz = cfg["e_j_hz"].as_f64().unwrap();
    let n_charge_cut = cfg["n_charge_cut"].as_u64().unwrap() as usize;
    let max_rel = cfg["max_rel_err"].as_f64().unwrap();

    for ng_v in cfg["offset_charges_n_g"].as_array().unwrap() {
        let n_g = ng_v.as_f64().unwrap();
        let cspec = CircuitSpec {
            name: Some("transmon_vvuq".into()),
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
            basis: CircuitBasisConfig { n_charge_cut, n_evals: 8, ..Default::default() },
            ..Default::default()
        };
        let (rep, _) = quantize_circuit(&cspec).unwrap();
        assert_strict_health(&spec, &rep, "transmon_mathieu", true);

        let mathieu = independent_1d_charge_grid(c_s_f + c_j_f, &[(1, e_j_hz)], n_g, 45);
        for k in 1..6 {
            let rel =
                (rep.spectrum.evals_rel_hz[k] - (mathieu[k] - mathieu[0])).abs() / (mathieu[k] - mathieu[0]).abs();
            assert!(rel < max_rel, "n_g={n_g} level {k}: rel={rel:e} >= {max_rel:e}");
        }
        let alpha_ref = (mathieu[2] - mathieu[1]) - (mathieu[1] - mathieu[0]);
        let rel_a = (rep.spectrum.alpha_hz[0] - alpha_ref).abs() / alpha_ref.abs();
        assert!(rel_a < max_rel, "alpha rel={rel_a:e}");
    }
}

#[test]
fn vvuq_fluxonium_cross_basis_benchmark() {
    let spec = load_vvuq_spec();
    let cfg = &spec["cases"]["fluxonium_cross_basis"];
    let ec = cfg["ec_hz"].as_f64().unwrap();
    let el = cfg["el_hz"].as_f64().unwrap();
    let ej = cfg["ej_hz"].as_f64().unwrap();
    let n_ho = cfg["n_ho_cut"].as_u64().unwrap() as usize;
    let n_dvr = cfg["n_dvr"].as_u64().unwrap() as usize;
    let max_rel = cfg["max_rel_err"].as_f64().unwrap();

    for fv in cfg["flux_points_phi0"].as_array().unwrap() {
        let phi_ext = fv.as_f64().unwrap();
        let (rep_ho, _) =
            quantize_circuit(&fluxonium_spec(ec, el, ej, phi_ext, ExtendedBasis::Harmonic, n_ho)).unwrap();
        let (rep_dvr, _) =
            quantize_circuit(&fluxonium_spec(ec, el, ej, phi_ext, ExtendedBasis::SincDvr, n_dvr)).unwrap();
        assert_strict_health(&spec, &rep_ho, "fluxonium_ho", true);
        assert_strict_health(&spec, &rep_dvr, "fluxonium_sinc_dvr", true);

        for k in 1..6 {
            let rel = (rep_ho.spectrum.evals_rel_hz[k] - rep_dvr.spectrum.evals_rel_hz[k]).abs()
                / rep_ho.spectrum.evals_rel_hz[k].abs().max(1.0);
            assert!(rel < max_rel, "phi={phi_ext} level {k}: rel={rel:e}");
        }
    }
}

#[test]
fn vvuq_zero_pi_four_node_benchmark() {
    let spec = load_vvuq_spec();
    let cfg = &spec["cases"]["zero_pi_four_node"];
    let c_shunt = cfg["c_shunt_f"].as_f64().unwrap();
    let c_j = cfg["c_j_f"].as_f64().unwrap();
    let l_h = cfg["l_h"].as_f64().unwrap();
    let ej_hz = cfg["ej_hz"].as_f64().unwrap();
    let asym = cfg["asymmetry_frac"].as_f64().unwrap();

    let (rep_sym, _) = quantize_circuit(&zero_pi_spec(c_shunt, c_j, l_h, ej_hz, 0.0, true)).unwrap();
    let (rep_asym, _) = quantize_circuit(&zero_pi_spec(c_shunt, c_j, l_h, ej_hz, asym, true)).unwrap();

    assert_eq!((rep_sym.transform.n_extended, rep_sym.transform.n_periodic), (2, 1));
    assert!(rep_sym.used_hierarchy && rep_asym.used_hierarchy);
    assert_strict_health(&spec, &rep_sym, "zero_pi_sym", false);
    assert_strict_health(&spec, &rep_asym, "zero_pi_asym", false);

    // Verify HD reduction and finite transition levels
    assert!(rep_sym.reduced_dim < rep_sym.hilbert_dim);
    assert!(rep_sym.spectrum.f01_hz.iter().any(|&f| f > 1.0e5));
}

#[test]
fn vvuq_five_node_2level_and_3level_hd_and_lowdin_benchmark() {
    let spec = load_vvuq_spec();
    let cfg = &spec["cases"]["five_node_hd"];
    let max_diff = cfg["max_freq_diff_hz"].as_f64().unwrap();
    let max_u_err = cfg["max_unitarity_err"].as_f64().unwrap();

    let (rep2, _) = quantize_circuit(&five_node_coupled_fluxonia_spec(false)).unwrap();
    let (rep3, _) = quantize_circuit(&five_node_coupled_fluxonia_spec(true)).unwrap();
    assert_strict_health(&spec, &rep2, "5node_2level", true);
    assert_strict_health(&spec, &rep3, "5node_3level", true);
    assert!(rep2.used_hierarchy && rep3.used_hierarchy);
    assert!(rep3.reduced_dim < rep3.hilbert_dim);

    for k in 1..6 {
        let diff = (rep2.spectrum.evals_rel_hz[k] - rep3.spectrum.evals_rel_hz[k]).abs();
        assert!(diff < max_diff, "level {k}: diff={diff:.3e} Hz");
    }
    let he2 = rep2.spectrum.h_eff.as_ref().unwrap();
    let he3 = rep3.spectrum.h_eff.as_ref().unwrap();
    assert!(he2.max_unitarity_err < max_u_err && he3.max_unitarity_err < max_u_err);
}

#[test]
fn vvuq_seven_node_free_capacitive_and_mutual_inductance_benchmark() {
    let spec = load_vvuq_spec();
    let cfg = &spec["cases"]["seven_node_free_mutual"];
    let expected_free = cfg["expected_n_free"].as_u64().unwrap() as usize;

    // 7 nodes: 0 (gnd), 1 & 2 (extended inductive modes w/ mutual M), 3, 4, 6 (periodic JJ islands),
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
    let cspec = CircuitSpec {
        name: Some("seven_node".into()),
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

    let (rep, _) = quantize_circuit(&cspec).unwrap();
    assert_eq!(rep.transform.n_free_capacitive, expected_free);
    assert_eq!((rep.transform.n_extended, rep.transform.n_periodic), (2, 3));
    assert_strict_health(&spec, &rep, "seven_node_free_mutual", true);
}

#[test]
fn vvuq_irrotational_flux_gauge_invariance_benchmark() {
    let spec = load_vvuq_spec();
    let cfg = &spec["cases"]["irrotational_gauge"];
    let flux = cfg["flux_phi0"].as_f64().unwrap();
    let max_rel = cfg["max_rel_diff"].as_f64().unwrap();
    let max_leak = cfg["max_irrotational_leakage"].as_f64().unwrap();

    let mk = |grouping: FluxGrouping| CircuitSpec {
        name: Some("gauge_inv".into()),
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
                kind: CircuitBranchKind::Capacitor { c_f: 10.0e-15 },
            },
            CircuitBranch {
                name: "C_g".into(),
                node_a: "0".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Capacitor { c_f: 50.0e-15 },
            },
            CircuitBranch {
                name: "L1".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Inductor { l_h: 50.0e-9 },
            },
            CircuitBranch {
                name: "JJ".into(),
                node_a: "1".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Junction { e_j_hz: 1.5e9, c_j_f: 3.0e-15, harmonics: vec![] },
            },
            CircuitBranch {
                name: "L2".into(),
                node_a: "2".into(),
                node_b: "0".into(),
                kind: CircuitBranchKind::Inductor { l_h: 35.0e-9 },
            },
        ],
        loop_flux_phi0: [("loop_0".into(), flux)].into(),
        flux_grouping: grouping,
        basis: CircuitBasisConfig { n_ho_cut: 24, n_evals: 12, ..Default::default() },
        ..Default::default()
    };

    let (rep_irr, _) = quantize_circuit(&mk(FluxGrouping::Irrotational)).unwrap();
    let (rep_clo, _) = quantize_circuit(&mk(FluxGrouping::Closure)).unwrap();
    assert_strict_health(&spec, &rep_irr, "gauge_irrotational", true);
    assert_strict_health(&spec, &rep_clo, "gauge_closure", true);
    assert!(rep_irr.transform.irrotational_leakage < max_leak);

    for k in 1..6 {
        let rel = (rep_irr.spectrum.evals_rel_hz[k] - rep_clo.spectrum.evals_rel_hz[k]).abs()
            / rep_clo.spectrum.evals_rel_hz[k].abs().max(1.0);
        assert!(rel < max_rel, "gauge level {k}: rel={rel:e}");
    }
}

#[test]
fn vvuq_willsch_higher_harmonic_jj_benchmark() {
    let spec = load_vvuq_spec();
    let cfg = &spec["cases"]["willsch_harmonics"];
    let c_f = cfg["c_f"].as_f64().unwrap();
    let ej1 = cfg["e_j1_hz"].as_f64().unwrap();
    let ej2 = cfg["e_j2_hz"].as_f64().unwrap();
    let ej3 = cfg["e_j3_hz"].as_f64().unwrap();
    let n_g = cfg["n_g"].as_f64().unwrap();
    let max_rel = cfg["max_rel_err"].as_f64().unwrap();

    let cspec = CircuitSpec {
        name: Some("willsch_jj3".into()),
        branches: vec![
            CircuitBranch {
                name: "C_s".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Capacitor { c_f },
            },
            CircuitBranch {
                name: "JJ".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Junction { e_j_hz: ej1, c_j_f: 0.0, harmonics: vec![(2, ej2), (3, ej3)] },
            },
        ],
        offset_charges: [("1".into(), n_g)].into(),
        basis: CircuitBasisConfig { n_charge_cut: 30, n_evals: 8, ..Default::default() },
        ..Default::default()
    };
    let (rep, _) = quantize_circuit(&cspec).unwrap();
    assert_strict_health(&spec, &rep, "willsch_harmonics", true);

    let ref_e = independent_1d_charge_grid(c_f, &[(1, ej1), (2, ej2), (3, ej3)], n_g, 45);
    for k in 1..6 {
        let rel = (rep.spectrum.evals_rel_hz[k] - (ref_e[k] - ref_e[0])).abs() / (ref_e[k] - ref_e[0]).abs();
        assert!(rel < max_rel, "willsch level {k}: rel={rel:e}");
    }
}

#[test]
fn vvuq_kite_dual_jj_loop_and_hellmann_feynman_benchmark() {
    let spec = load_vvuq_spec();
    let cfg = &spec["cases"]["kite_loop_hf"];
    let flux = cfg["flux_phi0"].as_f64().unwrap();
    let max_deriv_rel = cfg["max_deriv_rel_err"].as_f64().unwrap();

    let mk_kite = |f: f64| CircuitSpec {
        name: Some("kite_loop".into()),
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
        loop_flux_phi0: [("J2".into(), f)].into(),
        flux_grouping: FluxGrouping::Irrotational,
        basis: CircuitBasisConfig { n_ho_cut: 14, n_charge_cut: 8, n_evals: 20, ..Default::default() },
        ..Default::default()
    };

    let (rep, st) = quantize_circuit(&mk_kite(flux)).unwrap();
    // Genuine Chitta App A.1 KITE non-perturbatively hybridizes extended + periodic wells; enforce residual & boundary occ
    assert_strict_health(&spec, &rep, "kite_loop", false);

    let deriv = compute_spectral_derivatives(
        &st.spec,
        &st.tc,
        &st.bases,
        &st.solution,
        st.hd_root.as_ref(),
        &st.report.spectrum,
        &CircuitDerivParam::FluxPhi0("J2".into()),
    )
    .unwrap();
    let h = 1.0e-5_f64;
    let (r_p, _) = quantize_circuit(&mk_kite(flux + h)).unwrap();
    let (r_m, _) = quantize_circuit(&mk_kite(flux - h)).unwrap();
    let fd_1 = (r_p.spectrum.f01_hz[0] - r_m.spectrum.f01_hz[0]) / (2.0 * h);
    let rel1 = (deriv.df01_dparam[0] - fd_1).abs() / fd_1.abs().max(1.0);
    assert!(rel1 < max_deriv_rel, "KITE Hellmann-Feynman rel1={rel1:e} >= {max_deriv_rel:e}");

    // Also verify full-manifold SOS 2nd derivative curvature d^2 f01 / dPhi^2 against 3-point FD on 1D Fluxonium
    let mut fl_full = fluxonium_spec(1.0e9, 0.5e9, 4.0e9, 0.25, ExtendedBasis::Harmonic, 32);
    fl_full.basis.n_evals = 32;
    let (r_fl, st_fl) = quantize_circuit(&fl_full).unwrap();
    let d_fl = compute_spectral_derivatives(
        &st_fl.spec,
        &st_fl.tc,
        &st_fl.bases,
        &st_fl.solution,
        st_fl.hd_root.as_ref(),
        &st_fl.report.spectrum,
        &CircuitDerivParam::FluxPhi0("JJ".into()),
    )
    .unwrap();
    let fl_p = fluxonium_spec(1.0e9, 0.5e9, 4.0e9, 0.25 + h, ExtendedBasis::Harmonic, 32);
    let fl_m = fluxonium_spec(1.0e9, 0.5e9, 4.0e9, 0.25 - h, ExtendedBasis::Harmonic, 32);
    let (rf_p, _) = quantize_circuit(&fl_p).unwrap();
    let (rf_m, _) = quantize_circuit(&fl_m).unwrap();
    let fd_2 = (rf_p.spectrum.f01_hz[0] - 2.0 * r_fl.spectrum.f01_hz[0] + rf_m.spectrum.f01_hz[0]) / (h * h);
    let rel2 = (d_fl.d2f01_dparam2[0] - fd_2).abs() / fd_2.abs().max(1.0);
    assert!(rel2 < 1.0e-6, "Fluxonium SOS d2f01/dPhi2 rel2={rel2:e}");
}

#[test]
fn vvuq_fem_rom_foster_circuit_hd_roundtrip_benchmark() {
    let spec = load_vvuq_spec();
    let cfg = &spec["cases"]["fem_foster_circuit_hd"];
    let scale = jj_flux_scale();
    let e_j_hz = 16.0e9_f64;
    let c_sigma = 80.0e-15_f64;
    let c_r = 50.0e-15_f64;
    let c_g = 2.0e-15_f64;
    let omega_r = 2.0 * PI * 6.8e9;
    let l_r_inv = omega_r * omega_r * (c_r + c_g);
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
        m_r: vec![vec![(c_sigma + c_g * c_g / (c_r + c_g)) / EPS0, -c_g / EPS0], vec![-c_g / EPS0, (c_r + c_g) / EPS0]],
        b_r: vec![vec![1.0], vec![0.0]],
        c_port_f: Vec::new(),
        modes: Vec::new(),
    };

    let foster = synthesize_foster_network(&rom, &FosterOptions::default()).unwrap();
    assert_eq!(foster.passivity_residual, 0.0);
    for &f_ghz in &[3.5_f64, 5.2, 8.1] {
        let om = 2.0 * PI * f_ghz * 1.0e9;
        let z_f = eval_foster_z_open(&foster, om);
        let z_r = eval_rom_z_open(&rom, om).unwrap();
        let rel = (z_f[0][0] - z_r[0][0]).norm() / z_r[0][0].norm().max(1.0);
        assert!(rel < cfg["max_foster_z_open_rel_err"].as_f64().unwrap(), "f={f_ghz} GHz: rel={rel:e}");
    }

    let res = SolveResult { scalars: vec![rom.scalar()], ..Default::default() };
    let cb = hamiltonian_with_params(&res, &json!({ "basis": "craig_bampton", "port_trunc": 8, "fock_trunc": [6] }))
        .unwrap();
    let hd =
        hamiltonian_with_params(&res, &json!({ "basis": "circuit_hd", "n_charge_cut": 15, "n_ho_cut": 8 })).unwrap();
    assert!((hd.f01_hz[0] - cb.f01_hz[0]).abs() < cfg["max_f01_diff_hz"].as_f64().unwrap());
    assert!((hd.alpha_hz[0] - cb.alpha_hz[0]).abs() < cfg["max_alpha_diff_hz"].as_f64().unwrap());
    assert!((hd.f_cav_hz[0] - cb.f_cav_hz[0]).abs() < cfg["max_fcav_diff_hz"].as_f64().unwrap());
}

#[test]
fn vvuq_dressed_state_coherence_benchmark() {
    let spec = load_vvuq_spec();
    let cfg = &spec["cases"]["dressed_coherence"];
    let q_cap = cfg["q_cap"].as_f64().unwrap();

    // 1. Exact LC capacitive T1
    let lc_spec = CircuitSpec {
        name: Some("lc".into()),
        branches: vec![
            CircuitBranch {
                name: "C".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Capacitor { c_f: 80.0e-15 },
            },
            CircuitBranch {
                name: "L".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Inductor { l_h: 12.665e-9 },
            },
        ],
        basis: CircuitBasisConfig { n_ho_cut: 8, n_evals: 4, ..Default::default() },
        ..Default::default()
    };
    let (rep_lc, st_lc) = quantize_circuit(&lc_spec).unwrap();
    assert_strict_health(&spec, &rep_lc, "coherence_lc", true);
    let coh_lc = compute_coherence(
        &st_lc,
        &CoherenceRequest { q_cap: Some(q_cap), temperature_k: 0.010, ..Default::default() },
        None,
    )
    .unwrap();
    let t1_exact = q_cap / (2.0 * PI * coh_lc.freq_ij_hz);
    assert!((coh_lc.t1_s.unwrap() - t1_exact).abs() / t1_exact < cfg["lc_rel_tol"].as_f64().unwrap());

    // 2. Fluxonium sweet-spot 1/f suppression & QP selection rule
    let (_, st0) = quantize_circuit(&fluxonium_spec(1.0e9, 0.5e9, 4.0e9, 0.0, ExtendedBasis::Harmonic, 38)).unwrap();
    let (_, st_off) =
        quantize_circuit(&fluxonium_spec(1.0e9, 0.5e9, 4.0e9, 0.25, ExtendedBasis::Harmonic, 38)).unwrap();
    let (_, st_half) =
        quantize_circuit(&fluxonium_spec(1.0e9, 0.5e9, 4.0e9, 0.5, ExtendedBasis::Harmonic, 38)).unwrap();
    let req = CoherenceRequest { a_flux_phi0: 1.0e-6, x_qp: 1.0e-6, ..Default::default() };
    let coh_off = compute_coherence(&st_off, &req, None).unwrap();
    let coh_half = compute_coherence(&st_half, &req, None).unwrap();
    let coh_0 = compute_coherence(&st0, &req, None).unwrap();
    assert!(
        coh_off.gamma_phi_s_inv > cfg["sweet_spot_suppression_min_ratio"].as_f64().unwrap() * coh_half.gamma_phi_s_inv
    );
    assert!(
        coh_0.gamma_1_s_inv > cfg["qp_flux_selection_min_ratio"].as_f64().unwrap() * coh_half.gamma_1_s_inv.max(1e-12)
    );
}

fn compute_determinism_bitstream() -> Vec<(String, Vec<u64>)> {
    let mut rows = Vec::new();

    let tr = CircuitSpec {
        name: Some("det_tr".into()),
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
                kind: CircuitBranchKind::Junction { e_j_hz: 15.0e9, c_j_f: 2.0e-15, harmonics: vec![(2, -0.5e9)] },
            },
        ],
        offset_charges: [("1".into(), 0.19)].into(),
        basis: CircuitBasisConfig { n_charge_cut: 16, n_evals: 6, ..Default::default() },
        ..Default::default()
    };
    let (r_tr, _) = quantize_circuit(&tr).unwrap();
    rows.push(("tr_evals".into(), r_tr.spectrum.evals_hz.iter().map(|v| v.to_bits()).collect()));

    let fl = fluxonium_spec(1.0e9, 0.5e9, 4.0e9, 0.37, ExtendedBasis::SincDvr, 51);
    let (r_fl, st_fl) = quantize_circuit(&fl).unwrap();
    rows.push(("fl_evals".into(), r_fl.spectrum.evals_hz.iter().map(|v| v.to_bits()).collect()));

    let coh = compute_coherence(
        &st_fl,
        &CoherenceRequest { q_cap: Some(1.0e6), a_flux_phi0: 1.0e-6, x_qp: 1.0e-6, ..Default::default() },
        None,
    )
    .unwrap();
    rows.push((
        "coh_bits".into(),
        vec![coh.gamma_1_s_inv.to_bits(), coh.gamma_phi_s_inv.to_bits(), coh.gamma_2_s_inv.to_bits()],
    ));

    let sw = sweep_circuit(
        &fl,
        &CircuitSweepRequest {
            axis_a: CircuitSweepAxis {
                param_kind: "flux_phi0".into(),
                param_key: "JJ".into(),
                values: vec![0.0, 0.125, 0.25, 0.5],
            },
            axis_b: None,
            with_derivative: true,
        },
    )
    .unwrap();
    let sw_bits: Vec<u64> = sw
        .points
        .iter()
        .flat_map(|p| {
            p.evals_rel_hz
                .iter()
                .map(|v| v.to_bits())
                .chain(p.derivative.as_ref().into_iter().flat_map(|d| d.df01_dparam.iter().map(|v| v.to_bits())))
        })
        .collect();
    rows.push(("sweep_bits".into(), sw_bits));

    let (r_hd5, _) = quantize_circuit(&five_node_coupled_fluxonia_spec(false)).unwrap();
    rows.push(("hd5_evals".into(), r_hd5.spectrum.evals_hz.iter().map(|v| v.to_bits()).collect()));

    let det_2q = CircuitSpec {
        name: Some("det_2q_weyl".into()),
        branches: vec![
            CircuitBranch {
                name: "J1".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Junction { e_j_hz: 16.0e9, c_j_f: 70.0e-15, harmonics: vec![] },
            },
            CircuitBranch {
                name: "J2".into(),
                node_a: "0".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Junction { e_j_hz: 11.0e9, c_j_f: 68.0e-15, harmonics: vec![] },
            },
            CircuitBranch {
                name: "Cc".into(),
                node_a: "1".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Capacitor { c_f: 1.2e-15 },
            },
        ],
        basis: CircuitBasisConfig { n_charge_cut: 9, n_evals: 8, ..Default::default() },
        ..Default::default()
    };
    let (_, st_2q) = quantize_circuit(&det_2q).unwrap();
    let weyl_val = inspect_circuit(&st_2q, &CircuitInspectQuery::GateInvariants { gate_time_s: None }).unwrap();
    let weyl: WeylGateAnalysis = serde_json::from_value(weyl_val).unwrap();
    rows.push((
        "weyl_2q".into(),
        vec![
            weyl.makhlin_g1.to_bits(),
            weyl.makhlin_g2.to_bits(),
            weyl.makhlin_g3.to_bits(),
            weyl.weyl_coords_rad[0].to_bits(),
            weyl.weyl_coords_rad[1].to_bits(),
            weyl.weyl_coords_rad[2].to_bits(),
        ],
    ));

    let fl_po = fluxonium_spec(1.0e9, 0.5e9, 4.0e9, 0.5, ExtendedBasis::PoDvr, 16);
    let (r_po, st_po) = quantize_circuit(&fl_po).unwrap();
    rows.push(("po_fl_evals".into(), r_po.spectrum.evals_hz.iter().map(|v| v.to_bits()).collect()));

    let kb_val = inspect_circuit(&st_po, &CircuitInspectQuery::SpectralBounds { max_levels: Some(6) }).unwrap();
    let kb: SpectralBoundsReport = serde_json::from_value(kb_val).unwrap();
    let mut kb_bits = Vec::new();
    for lvl in &kb.levels {
        kb_bits.push(lvl.rayleigh_hz.to_bits());
        kb_bits.push(lvl.residual_hz.to_bits());
        if let Some(lo) = lvl.kato_lower_hz {
            kb_bits.push(lo.to_bits());
        }
        if let Some(hi) = lvl.kato_upper_hz {
            kb_bits.push(hi.to_bits());
        }
    }
    rows.push(("kato_bounds".into(), kb_bits));

    let csm_val = inspect_circuit(
        &st_2q,
        &CircuitInspectQuery::BlockDiagonalize {
            blocks: vec![
                CsmBlockSpec { label: "vac".into(), bare_labels: vec!["|0,0>".into()] },
                CsmBlockSpec { label: "single".into(), bare_labels: vec!["|0,1>".into(), "|1,0>".into()] },
                CsmBlockSpec { label: "two".into(), bare_labels: vec!["|0,2>".into(), "|1,1>".into(), "|2,0>".into()] },
            ],
        },
    )
    .unwrap();
    let csm: CsmMultiBlockResult = serde_json::from_value(csm_val).unwrap();
    let csm_bits: Vec<u64> = csm
        .blocks
        .iter()
        .flat_map(|b| {
            b.h_eff_re_hz
                .iter()
                .flatten()
                .chain(b.h_eff_im_hz.iter().flatten())
                .chain(b.singular_values.iter())
                .map(|v| v.to_bits())
        })
        .collect();
    rows.push(("csm_2q".into(), csm_bits));

    // Wave B determinism fingerprints: gyrator, Floquet, Bode-Fano, and KYP
    let gyr_spec = CircuitSpec {
        name: Some("det_gyr_lc".into()),
        branches: vec![
            CircuitBranch {
                name: "C1".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Capacitor { c_f: 50.0e-15 },
            },
            CircuitBranch {
                name: "L1".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Inductor { l_h: 15.0e-9 },
            },
            CircuitBranch {
                name: "C2".into(),
                node_a: "0".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Capacitor { c_f: 50.0e-15 },
            },
            CircuitBranch {
                name: "L2".into(),
                node_a: "0".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Inductor { l_h: 15.0e-9 },
            },
        ],
        gyrators: vec![GyratorCoupling {
            name: "G12".into(),
            port1_a: "0".into(),
            port1_b: "1".into(),
            port2_a: "0".into(),
            port2_b: "2".into(),
            g_s: 3.0e-4,
        }],
        basis: CircuitBasisConfig { n_ho_cut: 4, n_evals: 6, ..Default::default() },
        ..Default::default()
    };
    let (r_gyr, st_gyr) = quantize_circuit(&gyr_spec).unwrap();
    let mut gyr_bits: Vec<u64> = r_gyr.spectrum.evals_hz.iter().map(|v| v.to_bits()).collect();
    gyr_bits.push(r_gyr.transform.symplectic_err.to_bits());
    rows.push(("wave_b_gyr".into(), gyr_bits));

    let fl_val = inspect_circuit(
        &st_gyr,
        &CircuitInspectQuery::Floquet {
            request: Box::new(FloquetRequest {
                drive_freq_hz: 5.2e9,
                drive_amplitudes_hz: vec![0.0, 2.5e8, 5.0e8],
                n_harmonics: 4,
                n_states: Some(5),
                ..Default::default()
            }),
        },
    )
    .unwrap();
    let fl: FloquetReport = serde_json::from_value(fl_val).unwrap();
    let mut fl_bits = Vec::new();
    for a in &fl.points {
        fl_bits.push(a.bgs_spacing_ratio.to_bits());
        fl_bits.extend(a.quasienergies_hz.iter().map(|v| v.to_bits()));
    }
    rows.push(("wave_b_floquet".into(), fl_bits));

    let bf_val = inspect_circuit(
        &st_gyr,
        &CircuitInspectQuery::BodeFano {
            request: Box::new(BodeFanoRequest {
                load_r_ohm: Some(50.0),
                load_c_f: Some(150.0e-15),
                load_l_series_h: Some(1.0e-9),
                bandwidth_hz: 800.0e6,
                matching_order_n: 3,
                ..Default::default()
            }),
        },
    )
    .unwrap();
    let bf: BodeFanoReport = serde_json::from_value(bf_val).unwrap();
    rows.push((
        "wave_b_bode_fano".into(),
        vec![
            bf.ideal_min_reflection.to_bits(),
            bf.finite_order_min_reflection.to_bits(),
            bf.two_pole_min_reflection.unwrap_or(0.0).to_bits(),
        ],
    ));

    let det_rom = CircuitRom {
        ports: vec![
            RomPort {
                name: "p0".into(),
                kind: "lumped_port".into(),
                l_j_h: None,
                e_j_hz: None,
                c_j_f: 0.0,
                e_l_hz: None,
                phi_ext_rad: 0.0,
                n_g: 0.0,
                squid_asymmetry: None,
                z0_ohm: Some(50.0),
                direction: [0.0, 0.0, 1.0],
                formulation: "rank1".into(),
                dc_shunted: None,
            },
            RomPort {
                name: "p1".into(),
                kind: "lumped_port".into(),
                l_j_h: None,
                e_j_hz: None,
                c_j_f: 0.0,
                e_l_hz: None,
                phi_ext_rad: 0.0,
                n_g: 0.0,
                squid_asymmetry: None,
                z0_ohm: Some(50.0),
                direction: [0.0, 0.0, 1.0],
                formulation: "rank1".into(),
                dc_shunted: None,
            },
        ],
        r_static: 0,
        r_dyn: 2,
        k_r: vec![
            vec![(2.0 * PI * 4.8e9).powi(2) * 100.0e-15 * MU0, 0.0],
            vec![0.0, (2.0 * PI * 6.2e9).powi(2) * 120.0e-15 * MU0],
        ],
        c_r: vec![
            vec![(2.0 * PI * 4.8e9 * 100.0e-15 / 50.0) * MU0 * 299_792_458.0, 0.0],
            vec![0.0, (2.0 * PI * 6.2e9 * 120.0e-15 / 50.0) * MU0 * 299_792_458.0],
        ],
        m_r: vec![vec![100.0e-15 / EPS0, 0.0], vec![0.0, 120.0e-15 / EPS0]],
        b_r: vec![vec![1.0, 0.15], vec![-0.1, 1.0]],
        c_port_f: vec![vec![100.0e-15, 0.0], vec![0.0, 120.0e-15]],
        modes: vec![
            ModeEnergyRow {
                freq_hz: 4.8e9,
                q_factor: Some(50.0),
                u_elec_j: 1.0,
                u_mag_vol_j: 1.0,
                u_kin_ibc_j: 0.0,
                u_ind_jj_j: Vec::new(),
                v_mj: Vec::new(),
                i_mj: Vec::new(),
            },
            ModeEnergyRow {
                freq_hz: 6.2e9,
                q_factor: Some(50.0),
                u_elec_j: 1.0,
                u_mag_vol_j: 1.0,
                u_kin_ibc_j: 0.0,
                u_ind_jj_j: Vec::new(),
                v_mj: Vec::new(),
                i_mj: Vec::new(),
            },
        ],
    };
    let gyr_m = vec![vec![0.0, 4.0e-5], vec![-4.0e-5, 0.0]];
    let kyp_val =
        inspect_circuit_with_rom(&st_gyr, &CircuitInspectQuery::KypSynthesis { g_gyr_r: Some(gyr_m) }, Some(&det_rom))
            .unwrap();
    let kyp_rep: SynthesizedPassiveMultiport = serde_json::from_value(kyp_val).unwrap();
    rows.push((
        "wave_b_kyp".into(),
        vec![
            kyp_rep.kyp.min_lmi_eig.to_bits(),
            kyp_rep.kyp.max_youla_factorization_err.to_bits(),
            kyp_rep.max_impedance_fit_rel_err.to_bits(),
        ],
    ));

    let bm_det = analyze_brayton_moser_stability(
        &Dense::from_fn(1, 1, |_, _| 10.0e-9),
        &Dense::from_fn(1, 1, |_, _| 100.0e-15),
        &Dense::from_fn(1, 1, |_, _| 50.0),
        &Dense::from_fn(1, 1, |_, _| 1.0e-3),
        &Dense::from_fn(1, 1, |_, _| 1.0),
        &[1.0e-3],
        &[2.0e-3],
        &[10.0e-9],
    )
    .unwrap();
    rows.push((
        "wave_b_brayton_moser".into(),
        vec![
            bm_det.mixed_potential_p_w.to_bits(),
            bm_det.mu_stability_margin.to_bits(),
            u64::from(bm_det.is_globally_stable),
        ],
    ));

    // Wave C determinism bitstreams (ZakModular, Chebyshev evolution, open_system, instanton, Deprit)
    let zak_spec = fluxonium_spec(1.0e9, 0.5e9, 4.0e9, 0.5, ExtendedBasis::SincDvr, 24);
    let mut zak_cfg = zak_spec;
    zak_cfg.basis.extended_basis = ExtendedBasis::ZakModular;
    zak_cfg.basis.n_zak_q = 6;
    zak_cfg.basis.n_zak_p = 6;
    let (_, st_zak) = quantize_circuit(&zak_cfg).unwrap();
    rows.push((
        "wave_c_zak".into(),
        vec![st_zak.report.spectrum.evals_hz[0].to_bits(), st_zak.report.spectrum.evals_hz[1].to_bits()],
    ));

    let te_val = inspect_circuit(
        &st_zak,
        &CircuitInspectQuery::TimeEvolve {
            request: Box::new(TimeEvolveRequest {
                duration_s: 5.0e-9,
                initial_state: 1,
                n_sample_steps: 4,
                ..Default::default()
            }),
        },
    )
    .unwrap();
    let te_rep: TimeEvolveReport = serde_json::from_value(te_val).unwrap();
    rows.push((
        "wave_c_chebyshev".into(),
        vec![
            te_rep.norm_drift.to_bits(),
            te_rep.final_dressed_probs[0].to_bits(),
            te_rep.final_dressed_probs[1].to_bits(),
        ],
    ));

    let os_val = inspect_circuit(
        &st_zak,
        &CircuitInspectQuery::OpenSystem {
            request: Box::new(OpenSystemRequest { temp_k: 0.05, ..Default::default() }),
        },
    )
    .unwrap();
    let os_rep: OpenSystemReport = serde_json::from_value(os_val).unwrap();
    rows.push((
        "wave_c_open_system".into(),
        vec![
            os_rep.max_gibbs_err.to_bits(),
            os_rep.steady_state_pops[0].to_bits(),
            os_rep.max_passivity_violation.to_bits(),
        ],
    ));

    let inst_val =
        inspect_circuit(&st_zak, &CircuitInspectQuery::Instanton { request: Box::new(InstantonRequest::default()) })
            .unwrap();
    let inst_rep: InstantonReport = serde_json::from_value(inst_val).unwrap();
    rows.push((
        "wave_c_instanton".into(),
        vec![inst_rep.euclidean_action_hbar.to_bits(), inst_rep.tunnel_splitting_hz.unwrap_or(0.0).to_bits()],
    ));

    let dep_spec = fluxonium_spec(1.0e9, 0.5e9, 4.0e9, 0.0, ExtendedBasis::Harmonic, 16);
    let (_, st_dep) = quantize_circuit(&dep_spec).unwrap();
    let dep_val = inspect_circuit(
        &st_dep,
        &CircuitInspectQuery::DepritNormalForm { request: Box::new(DepritRequest::default()) },
    )
    .unwrap();
    let dep_rep: DepritNormalFormReport = serde_json::from_value(dep_val).unwrap();
    rows.push(("wave_c_deprit".into(), vec![dep_rep.self_kerr_hz[0].to_bits(), dep_rep.dressed_freqs_hz[0].to_bits()]));

    rows
}

fn format_bitstream(rows: &[(String, Vec<u64>)]) -> Vec<String> {
    rows.iter()
        .map(|(k, vals)| {
            let hex: Vec<String> = vals.iter().map(|u| format!("{u:016x}")).collect();
            format!("BITSTREAM:{k}:{}", hex.join(","))
        })
        .collect()
}

#[test]
fn tier_a_determinism_worker() {
    if std::env::var_os("NYX_CIRCUIT_DET_WORKER").is_none() {
        return;
    }
    for line in format_bitstream(&compute_determinism_bitstream()) {
        println!("{line}");
    }
}

#[test]
fn tier_a_zero_ulp_determinism_across_runs_and_threads() {
    // 1. In-process repeat check: exact 0-ULP bit identity
    let b1 = compute_determinism_bitstream();
    let b2 = compute_determinism_bitstream();
    assert_eq!(b1, b2, "in-process repeated execution drifted from 0-ULP bit identity");

    // 2. Child subprocess cross-thread comparison: NYX_THREADS=1 vs NYX_THREADS=4 (NYX_FACTOR_THREADS=1)
    let exe = std::env::current_exe().unwrap();
    let run_worker = |n_threads: &str| -> Vec<String> {
        let out = std::process::Command::new(&exe)
            .args(["--exact", "circuit_vvuq::tier_a_determinism_worker", "--nocapture"])
            .env("NYX_CIRCUIT_DET_WORKER", "1")
            .env("NYX_THREADS", n_threads)
            .env("NYX_FACTOR_THREADS", "1")
            .output()
            .expect("failed spawning tier_a_determinism_worker subprocess");
        assert!(
            out.status.success(),
            "tier_a_determinism_worker (NYX_THREADS={n_threads}) failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8_lossy(&out.stdout)
            .lines()
            .filter(|l| l.starts_with("BITSTREAM:"))
            .map(str::to_string)
            .collect()
    };

    let t1 = run_worker("1");
    let t4 = run_worker("4");
    assert!(!t1.is_empty(), "worker produced zero BITSTREAM lines");
    assert_eq!(t1, t4, "0-ULP determinism violated between NYX_THREADS=1 and NYX_THREADS=4");
}

#[test]
fn vvuq_lll_periodic_basis_reduction_and_spectrum_invariance() {
    let spec_lll = CircuitSpec {
        name: Some("lll_3island".into()),
        branches: vec![
            CircuitBranch {
                name: "C1".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Capacitor { c_f: 8.0e-15 },
            },
            CircuitBranch {
                name: "C2".into(),
                node_a: "0".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Capacitor { c_f: 9.0e-15 },
            },
            CircuitBranch {
                name: "C3".into(),
                node_a: "0".into(),
                node_b: "3".into(),
                kind: CircuitBranchKind::Capacitor { c_f: 10.0e-15 },
            },
            CircuitBranch {
                name: "J12".into(),
                node_a: "1".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Junction { e_j_hz: 2.5e9, c_j_f: 0.5e-15, harmonics: vec![] },
            },
            CircuitBranch {
                name: "J23".into(),
                node_a: "2".into(),
                node_b: "3".into(),
                kind: CircuitBranchKind::Junction { e_j_hz: 2.2e9, c_j_f: 0.5e-15, harmonics: vec![] },
            },
            CircuitBranch {
                name: "J03".into(),
                node_a: "0".into(),
                node_b: "3".into(),
                kind: CircuitBranchKind::Junction { e_j_hz: 2.6e9, c_j_f: 0.5e-15, harmonics: vec![] },
            },
            CircuitBranch {
                name: "J01".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Junction { e_j_hz: 2.8e9, c_j_f: 0.5e-15, harmonics: vec![] },
            },
            CircuitBranch {
                name: "J02".into(),
                node_a: "0".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Junction { e_j_hz: 2.4e9, c_j_f: 0.5e-15, harmonics: vec![] },
            },
        ],
        basis: CircuitBasisConfig {
            n_charge_cut: 4, // 9^3 = 729 <= 1024 (Dense exact reference)
            n_evals: 6,
            eigensolver: EigensolverKind::Dense,
            ..Default::default()
        },
        ..Default::default()
    };

    let (rep_lll, st_lll) = quantize_circuit(&spec_lll).unwrap();
    assert!(rep_lll.transform.lll_reduced, "expected LLL reduction on 3-island JJ mesh");
    assert_eq!(rep_lll.transform.max_periodic_jj_weight, 1);
    assert!(
        rep_lll.spectrum.max_boundary_occupation < 1.0e-6,
        "boundary_occ={:e}",
        rep_lll.spectrum.max_boundary_occupation
    );

    // Compare converged spectrum against raw unreduced SNF via explicit custom_z
    let g = build_circuit_graph(&spec_lll).unwrap();
    let m_jj: Vec<Vec<i128>> = g.junctions.iter().map(|j| j.edge_vec.clone()).collect();
    let snf = snf_i128(&m_jj).unwrap();
    let raw_z: Vec<Vec<i64>> = snf.v.iter().map(|r| r.iter().map(|&v| v as i64).collect()).collect();
    let mut spec_snf = spec_lll.clone();
    spec_snf.custom_z = Some(raw_z);
    let (rep_snf, st_snf) = quantize_circuit(&spec_snf).unwrap();
    assert!(!rep_snf.transform.lll_reduced);
    assert!(
        rep_lll.spectrum.max_boundary_occupation <= rep_snf.spectrum.max_boundary_occupation,
        "expected LLL boundary occ ({:e}) <= raw SNF ({:e})",
        rep_lll.spectrum.max_boundary_occupation,
        rep_snf.spectrum.max_boundary_occupation
    );

    let lll_frob: i64 = st_lll.tc.junctions.iter().flat_map(|j| j.coeff_per.iter()).map(|&w| w * w).sum();
    let snf_frob: i64 = st_snf.tc.junctions.iter().flat_map(|j| j.coeff_per.iter()).map(|&w| w * w).sum();
    assert!(lll_frob < snf_frob, "expected LLL ||W_p||_F^2 ({lll_frob}) < raw SNF ({snf_frob})");
    // Variational Rayleigh-Ritz optimality at coarse n_charge_cut=4: LLL attains lower or equal ground energy
    assert!(rep_lll.spectrum.evals_hz[0] <= rep_snf.spectrum.evals_hz[0] + 1.0e-3);

    // At converged cutoff (n_charge_cut = 6, 13^3 = 2197), LLL and raw SNF spectra match to < 1e-11.
    let mut conv_lll = spec_lll.clone();
    conv_lll.basis.n_charge_cut = 6;
    conv_lll.basis.eigensolver = EigensolverKind::Auto;
    conv_lll.basis.tol = 1.0e-12;
    let mut conv_snf = spec_snf.clone();
    conv_snf.basis.n_charge_cut = 6;
    conv_snf.basis.eigensolver = EigensolverKind::Auto;
    conv_snf.basis.tol = 1.0e-12;
    let (rep_lll_c, _) = quantize_circuit(&conv_lll).unwrap();
    let (rep_snf_c, _) = quantize_circuit(&conv_snf).unwrap();
    for k in 0..6 {
        let e_l = rep_lll_c.spectrum.evals_hz[k];
        let e_s = rep_snf_c.spectrum.evals_hz[k];
        let rel = (e_l - e_s).abs() / e_s.abs().max(1.0e9);
        assert!(rel < 1.0e-11, "converged level {k}: LLL={e_l:.3} SNF={e_s:.3} rel={rel:e}");
    }
}

#[test]
fn vvuq_jacobi_davidson_lowest_and_interior_d1225() {
    let mk = |solver: EigensolverKind, n_evals: usize, target_energy_hz: Option<f64>| CircuitSpec {
        name: Some("coupled_transmons_jd_vvuq".into()),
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
            n_charge_cut: 17, // 35 x 35 = 1225 > 1024 (DENSE_THRESHOLD)
            n_evals,
            eigensolver: solver,
            target_energy_hz,
            tol: 1.0e-11,
            ..Default::default()
        },
        ..Default::default()
    };

    let (rep_dense, _) = quantize_circuit(&mk(EigensolverKind::Dense, 12, None)).unwrap();
    assert_eq!(rep_dense.hilbert_dim, 1225);

    // 1. Lowest eigenpairs via matrix-free Jacobi-Davidson
    let (rep_jd_low, _) = quantize_circuit(&mk(EigensolverKind::JacobiDavidson, 6, None)).unwrap();
    assert_eq!(rep_jd_low.solver_used, "matrix_free_jacobi_davidson");
    for k in 0..6 {
        let g = rep_jd_low.spectrum.evals_hz[k];
        let w = rep_dense.spectrum.evals_hz[k];
        let rel = (g - w).abs() / w.abs().max(1.0e9);
        assert!(rel < 1.0e-10, "JD lowest k={k}: got={g:.3} want={w:.3} rel={rel:e}");
    }

    // 2. Interior excited manifold targeting between levels 7 and 8 via Auto/Harmonic JD
    let tau = 0.5 * (rep_dense.spectrum.evals_hz[7] + rep_dense.spectrum.evals_hz[8]);
    let mut want_int = rep_dense.spectrum.evals_hz.clone();
    want_int.sort_by(|a, b| (a - tau).abs().total_cmp(&(b - tau).abs()));
    want_int.truncate(4);
    want_int.sort_by(|a, b| a.total_cmp(b));

    let (rep_jd_int, _) = quantize_circuit(&mk(EigensolverKind::JacobiDavidson, 4, Some(tau))).unwrap();
    assert_eq!(rep_jd_int.solver_used, "matrix_free_jacobi_davidson");
    for k in 0..4 {
        let g = rep_jd_int.spectrum.evals_hz[k];
        let w = want_int[k];
        let rel = (g - w).abs() / w.abs().max(1.0e9);
        assert!(rel < 1.0e-10, "JD interior k={k}: got={g:.3} want={w:.3} rel={rel:e}");
    }
}

#[test]
fn vvuq_makhlin_weyl_two_qubit_gate_invariants() {
    let spec = CircuitSpec {
        name: Some("dispersive_cz_pair".into()),
        branches: vec![
            CircuitBranch {
                name: "J1".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Junction { e_j_hz: 16.0e9, c_j_f: 70.0e-15, harmonics: vec![] },
            },
            CircuitBranch {
                name: "J2".into(),
                node_a: "0".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Junction { e_j_hz: 11.0e9, c_j_f: 68.0e-15, harmonics: vec![] },
            },
            CircuitBranch {
                name: "Cc".into(),
                node_a: "1".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Capacitor { c_f: 1.2e-15 },
            },
        ],
        basis: CircuitBasisConfig { n_charge_cut: 10, n_evals: 8, ..Default::default() },
        ..Default::default()
    };
    let (rep, st) = quantize_circuit(&spec).unwrap();
    assert_strict_health(&load_vvuq_spec(), &rep, "makhlin_weyl_2q", true);

    let val = inspect_circuit(&st, &CircuitInspectQuery::GateInvariants { gate_time_s: None }).unwrap();
    let w: WeylGateAnalysis = serde_json::from_value(val).unwrap();
    assert!(w.is_perfect_entangler);
    assert!(w.gate_distances_rad["cnot_cz"] < 5.0e-2);
    assert!(w.invariant_check_err < 1.0e-11);
    assert!(w.gate_time_s.is_some_and(|t| t > 0.0 && t.is_finite()));
    let pauli = w.pauli_hz.as_ref().expect("pauli decomposition present");
    assert_eq!(pauli.len(), 16);
}

#[test]
fn vvuq_po_dvr_fluxonium_compression_and_accuracy() {
    let vvuq = load_vvuq_spec();

    // 1D heavy fluxonium at half-flux frustration: PO-DVR(N=14) matches SincDvr(N=101) to < 1 Hz.
    let spec_ref = fluxonium_spec(1.0e9, 0.5e9, 4.0e9, 0.5, ExtendedBasis::SincDvr, 101);
    let spec_po = fluxonium_spec(1.0e9, 0.5e9, 4.0e9, 0.5, ExtendedBasis::PoDvr, 14);
    let (rep_ref, _) = quantize_circuit(&spec_ref).unwrap();
    let (rep_po, _) = quantize_circuit(&spec_po).unwrap();
    assert_eq!(rep_po.hilbert_dim, 14);
    assert_eq!(rep_ref.hilbert_dim, 101);
    assert_strict_health(&vvuq, &rep_po, "po_dvr_fluxonium_1d", false);
    for k in 1..6 {
        let err = (rep_po.spectrum.evals_rel_hz[k] - rep_ref.spectrum.evals_rel_hz[k]).abs();
        assert!(err < 1.0, "1D PO-DVR(14) vs SincDvr(101) level {k}: err={err:.6} Hz");
    }

    // 2-mode fluxonium capacitively coupled to a harmonic resonator: PO-DVR compresses total D by >4x.
    let c_fl = (E_CHARGE * E_CHARGE) / (2.0 * PLANCK_H * 1.0e9);
    let l_fl = jj_flux_scale() / 0.5e9;
    let base_2m = CircuitSpec {
        name: Some("fluxonium_resonator_po".into()),
        branches: vec![
            CircuitBranch {
                name: "C_fl".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Capacitor { c_f: c_fl },
            },
            CircuitBranch {
                name: "L_fl".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Inductor { l_h: l_fl },
            },
            CircuitBranch {
                name: "JJ".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Junction { e_j_hz: 4.0e9, c_j_f: 0.0, harmonics: vec![] },
            },
            CircuitBranch {
                name: "C_res".into(),
                node_a: "0".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Capacitor { c_f: 50.0e-15 },
            },
            CircuitBranch {
                name: "L_res".into(),
                node_a: "0".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Inductor { l_h: 12.0e-9 },
            },
            CircuitBranch {
                name: "C_c".into(),
                node_a: "1".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Capacitor { c_f: 2.5e-15 },
            },
        ],
        loop_flux_phi0: [("JJ".into(), 0.5)].into(),
        ..Default::default()
    };
    let tc = nyx_analysis::circuit::transform_circuit(&base_2m).unwrap();
    let max_jj_coeff = |a: usize| tc.junctions.iter().map(|j| j.coeff_ext[a].abs()).fold(0.0_f64, f64::max);
    let res_mode = (0..tc.n_extended)
        .min_by(|&a, &b| max_jj_coeff(a).total_cmp(&max_jj_coeff(b)))
        .expect("two extended normal modes exist");

    let mut sp_2m_sinc = base_2m.clone();
    sp_2m_sinc.basis =
        CircuitBasisConfig { extended_basis: ExtendedBasis::SincDvr, n_dvr: 45, n_evals: 6, ..Default::default() };
    sp_2m_sinc.basis.mode_cutoffs.insert(res_mode, 21);

    let mut sp_2m_po = base_2m;
    sp_2m_po.basis =
        CircuitBasisConfig { extended_basis: ExtendedBasis::PoDvr, n_po_dvr: 18, n_evals: 6, ..Default::default() };
    sp_2m_po.basis.mode_cutoffs.insert(res_mode, 14);

    let (rep_2m_sinc, _) = quantize_circuit(&sp_2m_sinc).unwrap();
    let (rep_2m_po, _) = quantize_circuit(&sp_2m_po).unwrap();
    assert_eq!(rep_2m_sinc.hilbert_dim, 945);
    assert_eq!(rep_2m_po.hilbert_dim, 252);
    assert_strict_health(&vvuq, &rep_2m_po, "po_dvr_fluxonium_resonator_2m", false);
    for k in 1..6 {
        let err = (rep_2m_po.spectrum.evals_rel_hz[k] - rep_2m_sinc.spectrum.evals_rel_hz[k]).abs();
        let rel = err / rep_2m_sinc.spectrum.evals_rel_hz[k].abs().max(1.0);
        assert!(
            rel < 5.0e-4 && err < 1.0e6,
            "2-mode PO-DVR(18x14) vs SincDvr(45x21) level {k}: err={err:.1} Hz (rel={rel:.3e})"
        );
    }
}

#[test]
fn vvuq_kato_temple_certified_two_sided_bounds() {
    let vvuq = load_vvuq_spec();
    let mut fl = fluxonium_spec(1.0e9, 0.5e9, 4.0e9, 0.37, ExtendedBasis::PoDvr, 18);
    fl.basis.n_evals = 7;
    let (rep, st) = quantize_circuit(&fl).unwrap();
    assert_strict_health(&vvuq, &rep, "kato_temple_fl", false);

    let val = inspect_circuit(&st, &CircuitInspectQuery::SpectralBounds { max_levels: Some(6) }).unwrap();
    let bounds: SpectralBoundsReport = serde_json::from_value(val).unwrap();
    assert_eq!(bounds.n_levels, 6);
    assert_eq!(bounds.n_certified, 6);
    assert!(bounds.max_certified_half_width_hz < 1.0);
    for (k, b) in bounds.levels.iter().enumerate() {
        assert!(b.kato_certified);
        let lo = b.kato_lower_hz.unwrap();
        let hi = b.kato_upper_hz.unwrap();
        let ev = rep.spectrum.evals_hz[k];
        assert!(lo - 1.0 <= ev && ev <= hi + 1.0, "level {k}: {ev} outside [{lo}, {hi}]");
    }

    // Synthetic perturbation check via KronSumOperator vs exact eigenvalues: quadratic O(eps^2) tightening.
    let (ref_rep, ref_st) =
        quantize_circuit(&fluxonium_spec(1.0e9, 0.5e9, 4.0e9, 0.37, ExtendedBasis::SincDvr, 35)).unwrap();
    let d = ref_st.ir.d_tot;
    let mut widths_1e2 = Vec::new();
    let mut widths_1e4 = Vec::new();
    for (delta, out_vec) in [(1.0e-2_f64, &mut widths_1e2), (1.0e-4_f64, &mut widths_1e4)] {
        let mut pert_sol = ref_st.solution.clone();
        for k in 0..5 {
            let mut w: Vec<C64> =
                (0..d).map(|r| ref_st.solution.evecs[k][r] + ref_st.solution.evecs[k + 1][r].scale(delta)).collect();
            let inv = 1.0 / (1.0 + delta * delta).sqrt();
            for x in &mut w {
                *x = x.scale(inv);
            }
            pert_sol.evecs[k] = w;
        }
        let b_rep = compute_spectral_bounds(&ref_st.ir, &pert_sol, Some(4)).unwrap();
        assert_eq!(b_rep.n_certified, 4);
        for k in 0..4 {
            let b = &b_rep.levels[k];
            let lo = b.kato_lower_hz.unwrap();
            let hi = b.kato_upper_hz.unwrap();
            let exact = ref_rep.spectrum.evals_hz[k];
            assert!(lo <= exact + 1.0e-3 && exact <= hi + 1.0e-3, "delta={delta} k={k}: {exact} not in [{lo},{hi}]");
            out_vec.push(b.half_width_hz);
        }
    }
    for k in 0..4 {
        assert!(widths_1e4[k] / widths_1e2[k] < 2.0e-4, "level {k} O(delta^2) scaling failed");
    }
    // Check direct interval helper edge behavior on well-separated inputs
    let direct = kato_temple_intervals(&[1.0e9, 2.0e9, 3.0e9], &[1.0e5, 2.0e5, 1.0e5]);
    assert_eq!(direct.n_certified, 2);
}

#[test]
fn vvuq_csm_multi_block_schucan_weidenmuller_and_coupled_qubits() {
    // 1. Exact CSM (1989) Section 3 Eqs. (29)-(33) verification on complex 3x3 Hamiltonian.
    let e1 = 0.0_f64;
    let e2 = 1.0_f64;
    let e3 = 5.0_f64;
    let v1 = C64::new(0.4, -0.2);
    let v2 = C64::new(0.3, 0.25);
    let mut h3 = Dense::<C64>::zeros(3, 3);
    h3[(0, 0)] = C64::new(e1, 0.0);
    h3[(1, 1)] = C64::new(e2, 0.0);
    h3[(2, 2)] = C64::new(e3, 0.0);
    h3[(0, 2)] = v1;
    h3[(2, 0)] = v1.conj();
    h3[(1, 2)] = v2;
    h3[(2, 1)] = v2.conj();

    let csm3 = csm_block_diagonalize_matrix(&h3, &[2, 1]).unwrap();
    assert!(csm3.max_unitarity_err < 1e-13);
    assert!(csm3.max_isospectral_err_hz < 1e-13);
    let lam = csm3.blocks[1].h_eff_re_hz[0][0];
    let x1 = v1.scale(1.0 / (lam - e1));
    let x2 = v2.scale(1.0 / (lam - e2));
    let q = (1.0 + x1.norm_sqr() + x2.norm_sqr()).sqrt();
    let c01 = (x1 * x2.conj()).scale(0.5 * (x2.norm_sqr() - x1.norm_sqr()));
    let want_01 = ((v1 * v2.conj()).scale(1.0 / (e2 - lam)) + (v1 * v2.conj()).scale(1.0 / (e1 - lam))).scale(0.5)
        + c01.scale((e2 - e1) / ((1.0 + q) * (1.0 + q)));
    let got_01 = C64::new(csm3.blocks[0].h_eff_re_hz[0][1], csm3.blocks[0].h_eff_im_hz[0][1]);
    assert!((got_01 - want_01).norm() < 1e-13);

    // 2. Coupled two-transmon multi-manifold block diagonalization across [0-exc, 1-exc, 2-exc].
    let spec = CircuitSpec {
        name: Some("csm_two_transmon".into()),
        branches: vec![
            CircuitBranch {
                name: "J1".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Junction { e_j_hz: 16.0e9, c_j_f: 70.0e-15, harmonics: vec![] },
            },
            CircuitBranch {
                name: "J2".into(),
                node_a: "0".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Junction { e_j_hz: 11.0e9, c_j_f: 68.0e-15, harmonics: vec![] },
            },
            CircuitBranch {
                name: "Cc".into(),
                node_a: "1".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Capacitor { c_f: 1.2e-15 },
            },
        ],
        basis: CircuitBasisConfig { n_charge_cut: 10, n_evals: 8, ..Default::default() },
        ..Default::default()
    };
    let (rep, st) = quantize_circuit(&spec).unwrap();
    assert_strict_health(&load_vvuq_spec(), &rep, "csm_2q", true);

    let val = inspect_circuit(
        &st,
        &CircuitInspectQuery::BlockDiagonalize {
            blocks: vec![
                CsmBlockSpec { label: "0-exc".into(), bare_labels: vec!["|0,0>".into()] },
                CsmBlockSpec { label: "1-exc".into(), bare_labels: vec!["|0,1>".into(), "|1,0>".into()] },
                CsmBlockSpec {
                    label: "2-exc".into(),
                    bare_labels: vec!["|0,2>".into(), "|1,1>".into(), "|2,0>".into()],
                },
            ],
        },
    )
    .unwrap();
    let res: CsmMultiBlockResult = serde_json::from_value(val).unwrap();
    assert_eq!(res.n_blocks, 3);
    assert_eq!(res.total_dim, 6);
    assert!(res.max_unitarity_err < 1e-12);
    assert!(res.max_hermiticity_err_hz < 1e-2);
    assert!(res.max_isospectral_err_hz < 1.0);
    assert!(res.global_mean_overlap > 0.99);
    // Disjoint eigenstates covering indices 0..6
    let mut all_k: Vec<usize> = res.blocks.iter().flat_map(|b| b.matched_eigenstates.iter().copied()).collect();
    all_k.sort_unstable();
    assert_eq!(all_k, vec![0, 1, 2, 3, 4, 5]);
    // Also exercise direct compute_csm_multi_block API cleanly
    let direct = compute_csm_multi_block(
        &st.tc,
        &st.bases,
        &st.ir,
        &st.solution,
        &[CsmBlockSpec { label: "1-exc".into(), bare_labels: vec!["|0,1>".into(), "|1,0>".into()] }],
    )
    .unwrap();
    assert_eq!(direct.blocks[0].matched_eigenstates, res.blocks[1].matched_eigenstates);
}

#[test]
fn vvuq_wave_b_gyrator_williamson_floquet_bode_fano_and_kyp() {
    // 1. Gyrator + Williamson analytical normal-mode splitting verification
    let c = 45.0e-15_f64;
    let l = 18.0e-9_f64;
    let g = 3.5e-4_f64;
    let gyr_spec = CircuitSpec {
        name: Some("vvuq_gyr_split".into()),
        branches: vec![
            CircuitBranch {
                name: "C1".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Capacitor { c_f: c },
            },
            CircuitBranch {
                name: "L1".into(),
                node_a: "0".into(),
                node_b: "1".into(),
                kind: CircuitBranchKind::Inductor { l_h: l },
            },
            CircuitBranch {
                name: "C2".into(),
                node_a: "0".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Capacitor { c_f: c },
            },
            CircuitBranch {
                name: "L2".into(),
                node_a: "0".into(),
                node_b: "2".into(),
                kind: CircuitBranchKind::Inductor { l_h: l },
            },
        ],
        gyrators: vec![GyratorCoupling {
            name: "G12".into(),
            port1_a: "0".into(),
            port1_b: "1".into(),
            port2_a: "0".into(),
            port2_b: "2".into(),
            g_s: g,
        }],
        basis: CircuitBasisConfig { n_ho_cut: 4, n_evals: 4, ..Default::default() },
        ..Default::default()
    };
    let (rep, st) = quantize_circuit(&gyr_spec).unwrap();
    assert!(rep.transform.has_gyrators);
    assert!(rep.transform.symplectic_err < 1.0e-12);
    let w0 = 1.0 / (l * c).sqrt();
    let gamma = g / c;
    let disc = (w0 * w0 + 0.25 * gamma * gamma).sqrt();
    let f_minus = (disc - 0.5 * gamma) / (2.0 * PI);
    let f_plus = (disc + 0.5 * gamma) / (2.0 * PI);
    let mut freqs = rep.transform.extended_freqs_hz.clone();
    freqs.sort_by(|a, b| a.total_cmp(b));
    assert!((freqs[0] - f_minus).abs() < 1.0 && (freqs[1] - f_plus).abs() < 1.0);
    let f01 = rep.spectrum.f01_hz[0];
    let f02 = rep.spectrum.f01_hz[1];
    assert!((f01 - f_minus).abs() < 1.0 && (f02 - f_plus).abs() < 1.0, "got ({f01}, {f02}) vs ({f_minus}, {f_plus})");

    // 2. Floquet Sambe vs CF4 Magnus monodromy on fluxonium
    let fl_spec = fluxonium_spec(1.0e9, 0.5e9, 4.0e9, 0.25, ExtendedBasis::SincDvr, 24);
    let (_, st_fl) = quantize_circuit(&fl_spec).unwrap();
    let fl_res = compute_floquet_analysis(
        &st_fl,
        &FloquetRequest {
            drive_freq_hz: 4.5e9,
            drive_amplitudes_hz: vec![0.0, 2.0e8],
            n_harmonics: 8,
            n_states: Some(5),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(fl_res.points.len(), 2);

    // Build H0 + dimensionless drive op to cross-check CF4 monodromy directly at A = 2e8
    let d_fl = 5usize;
    let evals_fl: Vec<f64> = st_fl.solution.evals_hz[..d_fl].to_vec();
    let v_op =
        build_dimensionless_drive_operator(&st_fl, InspectOperatorKind::Charge, &InspectOperatorTarget::Mode(0), d_fl)
            .unwrap();
    let q_mono = monodromy_quasienergies(&evals_fl, &v_op, 4.5e9, 2.0e8, 0.0, 256).unwrap();
    let mut q_sambe = fl_res.points[1].quasienergies_hz.clone();
    let mut q_mono_s = q_mono;
    q_sambe.sort_by(|a, b| a.total_cmp(b));
    q_mono_s.sort_by(|a, b| a.total_cmp(b));
    for (s, m) in q_sambe.iter().zip(&q_mono_s) {
        assert!((s - m).abs() < 100.0, "Sambe {s} vs CF4 monodromy {m} mismatch");
    }

    // 3. Bode-Fano finite-order Chebyshev + two-pole Fano + Herglotz check
    let bf = compute_bode_fano_bounds(
        None,
        &BodeFanoRequest {
            load_r_ohm: Some(50.0),
            load_c_f: Some(120.0e-15),
            load_l_series_h: Some(1.5e-9),
            bandwidth_hz: 1.5e9,
            matching_order_n: 4,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(bf.finite_order_min_reflection >= bf.ideal_min_reflection);
    assert!(bf.two_pole_min_reflection.unwrap() >= bf.ideal_min_reflection - 1.0e-12);

    // 4. Lossy non-reciprocal ROM KYP + Youla spectral factorization
    let mu0 = MU0;
    let eps0 = EPS0;
    let w1 = 2.0 * PI * 4.8e9;
    let rom = CircuitRom {
        ports: vec![RomPort {
            name: "p0".into(),
            kind: "lumped_port".into(),
            l_j_h: None,
            e_j_hz: None,
            c_j_f: 0.0,
            e_l_hz: None,
            phi_ext_rad: 0.0,
            n_g: 0.0,
            squid_asymmetry: None,
            z0_ohm: Some(50.0),
            direction: [0.0, 0.0, 1.0],
            formulation: "rank1".into(),
            dc_shunted: None,
        }],
        r_static: 0,
        r_dyn: 1,
        k_r: vec![vec![w1 * w1 * 100.0e-15 * mu0]],
        c_r: vec![vec![(w1 * 100.0e-15 / 40.0) * mu0 * 299_792_458.0]],
        m_r: vec![vec![100.0e-15 / eps0]],
        b_r: vec![vec![1.0]],
        c_port_f: vec![vec![100.0e-15]],
        modes: vec![ModeEnergyRow {
            freq_hz: 4.8e9,
            q_factor: Some(40.0),
            u_elec_j: 1.0,
            u_mag_vol_j: 1.0,
            u_kin_ibc_j: 0.0,
            u_ind_jj_j: Vec::new(),
            v_mj: Vec::new(),
            i_mj: Vec::new(),
        }],
    };
    let kyp = synthesize_kyp_multiport(&rom, None).unwrap();
    assert!(kyp.kyp.is_passive);
    assert!(kyp.kyp.max_youla_factorization_err < 1.0e-8);
    assert!(kyp.max_impedance_fit_rel_err < 1.0e-10);

    // 5. Brayton–Moser (1964) mixed-potential global stability vs active self-oscillation
    let bm_stable = analyze_brayton_moser_stability(
        &Dense::from_fn(1, 1, |_, _| 10.0e-9),
        &Dense::from_fn(1, 1, |_, _| 100.0e-15),
        &Dense::from_fn(1, 1, |_, _| 50.0),
        &Dense::from_fn(1, 1, |_, _| 1.0e-3),
        &Dense::from_fn(1, 1, |_, _| 1.0),
        &[1.0e-3],
        &[2.0e-3],
        &[10.0e-9],
    )
    .unwrap();
    assert!(bm_stable.is_globally_stable && bm_stable.mu_stability_margin > 0.0);
    let bm_osc = analyze_brayton_moser_stability(
        &Dense::from_fn(1, 1, |_, _| 10.0e-9),
        &Dense::from_fn(1, 1, |_, _| 100.0e-15),
        &Dense::from_fn(1, 1, |_, _| 10.0),
        &Dense::from_fn(1, 1, |_, _| -2.0e-3),
        &Dense::from_fn(1, 1, |_, _| 1.0),
        &[1.0e-3],
        &[2.0e-3],
        &[],
    )
    .unwrap();
    assert!(!bm_osc.is_globally_stable && bm_osc.mu_stability_margin < 0.0);

    let _ = (
        st,
        check_herglotz_nevanlinna_sum_rules,
        eval_rom_lossy_nonreciprocal_z_open,
        fano_two_pole_limit,
        finite_order_chebyshev_reflection,
    );
}

#[test]
fn vvuq_wave_c_dynamics_open_system_zak_instanton_adaptive_hd_and_deprit() {
    // 1. Chebyshev matrix-free time evolution + Jurdjevic-Sussmann Lie rank + Krotov pi-pulse
    let fl_spec = fluxonium_spec(1.0e9, 0.5e9, 4.0e9, 0.5, ExtendedBasis::SincDvr, 24);
    let (_, st_fl) = quantize_circuit(&fl_spec).unwrap();
    let te = time_evolve_circuit(
        &st_fl,
        &TimeEvolveRequest {
            duration_s: 10.0e-9,
            initial_dressed_amplitudes: vec![[0.6, 0.0], [0.8, 0.0]],
            n_sample_steps: 5,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(te.norm_drift < 1.0e-12);
    assert!((te.final_dressed_probs[0] - 0.36).abs() < 1.0e-10);
    assert!((te.final_dressed_probs[1] - 0.64).abs() < 1.0e-10);

    let mut sz = Dense::<C64>::zeros(2, 2);
    sz[(0, 0)] = C64::ONE;
    sz[(1, 1)] = C64::new(-1.0, 0.0);
    let mut sx = Dense::<C64>::zeros(2, 2);
    sx[(0, 1)] = C64::ONE;
    sx[(1, 0)] = C64::ONE;
    assert!(check_controllability(&sz, &[sx.clone()], 1.0e-11).is_fully_controllable);
    assert!(!check_controllability(&sz, &[sz.clone()], 1.0e-11).is_fully_controllable);

    let mut h0_kr = Dense::<C64>::zeros(3, 3);
    h0_kr[(1, 1)] = C64::new(5.0e9, 0.0);
    h0_kr[(2, 2)] = C64::new(9.75e9, 0.0);
    let mut hx_kr = Dense::<C64>::zeros(3, 3);
    hx_kr[(0, 1)] = C64::ONE;
    hx_kr[(1, 0)] = C64::ONE;
    let s2 = 2.0_f64.sqrt();
    hx_kr[(1, 2)] = C64::new(s2, 0.0);
    hx_kr[(2, 1)] = C64::new(s2, 0.0);
    let kr = krotov_optimize_pulse(
        &h0_kr,
        &[hx_kr],
        &[vec![C64::ONE, C64::ZERO, C64::ZERO]],
        &[vec![C64::ZERO, C64::ONE, C64::ZERO]],
        None,
        &KrotovOptions {
            duration_s: 15.0e-9,
            n_steps: 300,
            max_iters: 35,
            target_fidelity: 0.995,
            step_penalty: 0.04,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(kr.is_monotonic && kr.final_fidelity > 0.99);

    // 2. Yurke-Denker KMS FDT + secular Davies Gibbs + Gardiner-Collett 2-port unitarity
    let os_sec = compute_open_system(
        &st_fl,
        &OpenSystemRequest {
            n_states: Some(4),
            temp_k: 0.15,
            coupling_hz: 5.0e6,
            secular: true,
            duration_s: 200.0e-9,
            n_time_points: 8,
            kappa_in_hz: 2.0e6,
            kappa_out_hz: 2.0e6,
            kappa_int_hz: 0.0,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(os_sec.max_gibbs_err < 1.0e-10);
    assert!(os_sec.max_trace_drift < 1.0e-12);
    assert!(os_sec.steady_state_min_eig >= -1.0e-12);
    assert!(os_sec.max_passivity_violation < 1.0e-12);
    for pt in &os_sec.scattering {
        assert!((pt.s11_mag2_plus_s21_mag2 - 1.0).abs() < 1.0e-12);
    }

    // 3. ZakModular exact unitary equivalence to SincDvr + GKP stabilizers
    let mut zak_spec = fluxonium_spec(1.0e9, 0.5e9, 4.0e9, 0.25, ExtendedBasis::ZakModular, 36);
    zak_spec.basis.n_zak_q = 6;
    zak_spec.basis.n_zak_p = 6;
    zak_spec.basis.n_evals = 6;
    let mut sinc36_spec = fluxonium_spec(1.0e9, 0.5e9, 4.0e9, 0.25, ExtendedBasis::SincDvr, 36);
    sinc36_spec.basis.n_evals = 6;
    let (rep_zak, st_zak) = quantize_circuit(&zak_spec).unwrap();
    let (rep_sinc36, _) = quantize_circuit(&sinc36_spec).unwrap();
    for k in 0..6 {
        assert!((rep_zak.spectrum.evals_hz[k] - rep_sinc36.spectrum.evals_hz[k]).abs() < 1.0);
    }
    let (sq, sp) = zak_modular_stabilizers(&st_zak.bases[0]).unwrap();
    assert!((sq.adjoint().matmul(&sq)[(0, 0)] - C64::ONE).norm() < 1.0e-12);
    assert!((sp.adjoint().matmul(&sp)[(0, 0)] - C64::ONE).norm() < 1.0e-12);

    // 4. 1-loop Callan-Coleman Mathieu instanton vs Koch asymptotic + adaptive ML-MCTDH
    let ej_inst = 50.0e9_f64;
    let ec_inst = 0.5e9_f64;
    let inst =
        analyze_1d_instanton_potential("mathieu_vvuq".into(), 0.125 / ec_inst, -PI, PI, true, 0.02, 1.0e7, 301, |x| {
            EvalDeriv { v: ej_inst * (1.0 - x.cos()), dv: ej_inst * x.sin(), d2v: ej_inst * x.cos() }
        })
        .unwrap();
    let s_exact = (8.0 * ej_inst / ec_inst).sqrt();
    let eps0_koch = 32.0 * (2.0 / PI).sqrt() * (ej_inst / (2.0 * ec_inst)).powf(0.75) * ec_inst * (-s_exact).exp();
    let rel_inst = (inst.tunnel_splitting_hz.unwrap() - eps0_koch).abs() / eps0_koch;
    assert!(rel_inst < 0.02, "Mathieu instanton vs Koch rel={rel_inst:.4}");

    let ahd_spec = CircuitSpec {
        name: Some("ahd_2q_vvuq".into()),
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
            n_ho_cut: 8,
            n_evals: 4,
            adaptive_hd: true,
            hierarchy: Some(SubsystemTree::Node {
                children: vec![
                    SubsystemTree::Leaf { modes: vec![0], trunc_dim: Some(3) },
                    SubsystemTree::Leaf { modes: vec![1], trunc_dim: Some(3) },
                ],
                trunc_dim: 4,
            }),
            ..Default::default()
        },
        ..Default::default()
    };
    let (rep_ahd, st_ahd) = quantize_circuit(&ahd_spec).unwrap();
    assert!(rep_ahd.used_hierarchy);
    let (_, ahd_diag) = solve_adaptive_ml_mctdh(
        &st_ahd.ir,
        ahd_spec.basis.hierarchy.as_ref().unwrap(),
        4,
        EigensolverKind::Dense,
        1.0e-11,
        None,
        1.0e-4,
        4,
    )
    .unwrap();
    assert!(ahd_diag.converged && ahd_diag.iterations >= 2);

    // 5. Deprit-Hori-Kamel 2nd-order Lie normal form exact Kerr check
    let w0 = 5.0e9_f64;
    let ec_d = 0.25e9_f64;
    let mut h1 = BosonPoly::zero();
    h1.add_scaled(&power_of_linear_form(&[1.0], &[], 4), C64::new(-ec_d / 12.0, 0.0));
    let dep = solve_deprit_lie_normal_form(&[w0], vec![0.0], &h1, &BosonPoly::zero(), None, &DepritRequest::default())
        .unwrap();
    let alpha_exact_2nd = -ec_d - (17.0 / 4.0) * ec_d * ec_d / w0;
    assert!((dep.self_kerr_hz[0] - alpha_exact_2nd).abs() < 1.0);
    assert!(dep.max_nonsecular_residual_hz < 1.0e-6);

    let _ = (
        analyze_circuit_deprit,
        analyze_circuit_instanton,
        chebyshev_propagate_dense,
        solve_open_system_from_matrices,
        yurke_denker_spectral_density,
    );
}
