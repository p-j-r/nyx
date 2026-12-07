// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Consolidated PR 2 verification suite for all 7 new / extended `nyx-analysis` capabilities:
//! 1. **FR-S4-1 & FR-S4-2**: Circuit `Resistor` / `Port` loss channels, linearized normal-mode
//!    dissipation, bare frequencies, coupling matrix `g_matrix_Hz`, Purcell `T1`, and `chi_convention`
//!    (`circuit_quantize`).
//! 2. **FR-S1-2**: 2D `dfs` `electrostatic` transmission-line RLGC / impedance / phase-velocity /
//!    half-wave resonance analysis (`TransmissionLineAnalysis`, `id = "transmission_line"`).
//! 3. **FR-S2-2 / O3-2 / O1-6**: 2D axisymmetric & 3D `ems` cavity wall loss accounting (`WallLossAnalysis`,
//!    `id = "wall_loss"`) and accelerator / haloscope cavity metrics (`CavityMetricsAnalysis`,
//!    `id = "cavity_metrics"`, geometry factor `G` independent of `R_s`, wall-restricted `E_pk`/`B_pk`).
//! 4. **FR-S7-2 & UX-S3-4**: Radial `distance_profile` and explicit `tagged_layers` volumetric
//!    dielectric energy integration in `TlsParticipationAnalysis` (`id = "tls_participation"`).
//! 5. **FR-S9-1**: Direct tabulated `Y(w)` and Touchstone `.s1p` Nigg Black-Box Quantization
//!    (`NetworkAnalysis`, `bbq_from_tabulated_admittance`, `bbq_from_touchstone_s1p`).
//! 6. **O5-6**: Coupled piezoelectric eigenfrequency `k_eff^2` / `k_t^2` alongside 6-parameter
//!    Larson mBVD driven extraction (`PiezoResonatorAnalysis`, `id = "piezo_resonator"`).
//! 7. **O4-4**: Levin fluctuation-dissipation mechanical loss and Brownian thermal-noise PSD
//!    (`DissipationAnalysis`, `id = "dissipation"`, factor-8 half-space oracle).

use femcore::mesh::cells::{CellMesh, CellType};
use femcore::meshing::geomdrive::{evaluate, mesh_geom_2d, GeomMeshOpts};
use geom::model::Model;
use nyx_analysis::epr::{jj_flux_scale, C0, EPS0, E_CHARGE, MU0, PLANCK_H};
use nyx_analysis::farfield::gauss_legendre;
use nyx_analysis::{
    bbq_from_tabulated_admittance, bbq_from_touchstone_s1p, cavity_metrics_with_params, dissipation_with_params,
    network_with_params, piezo_resonator_with_params, quantize_circuit, tls_participation_with_params,
    transmission_line_with_vacuum_and_params, wall_loss_with_params, Analysis, CavityMetricsAnalysis,
    CircuitQuantizeReport, DissipationAnalysis, NetworkAnalysis, PiezoResonatorAnalysis, TlsParticipationAnalysis,
    TransmissionLineAnalysis, WallLossAnalysis, K_B,
};
use nyx_dfs::{solve_electrostatics, Bc, BcKind, Problem as DfsProblem, Study as DfsStudy};
use nyx_ems::{solve_axisymmetric_mixed, Problem as EmsProblem, Study as EmsStudy};
use nyx_physics::{
    discretise_mixed, validate_circuit_spec, CircuitBasisConfig, CircuitBranch, CircuitBranchKind, CircuitSpec,
    DrivenPortData, Field, Mesh, ModeScalarMeta, Scalar, Solution, SolveResult,
};
use serde_json::json;
use std::f64::consts::PI;

fn empty_mesh() -> Mesh {
    Mesh::D2(CellMesh::<2>::new())
}

#[test]
fn fr_s4_circuit_dissipation_purcell_t1_and_bare_couplings() {
    // S4 transmon-resonator-port benchmark: f_q ~ 5 GHz, f_r = 7 GHz, Delta = 2 GHz, g = 100 MHz, kappa = 10 MHz.
    let f_q0 = 5.0e9_f64;
    let f_r0 = 7.0e9_f64;
    let g_target = 100.0e6_f64;
    let kappa_target = 10.0e6_f64;
    let c_q_tot = 80.0e-15_f64;
    let e_c_hz = (E_CHARGE * E_CHARGE) / (2.0 * PLANCK_H * c_q_tot);
    let e_j_hz = (f_q0 + e_c_hz).powi(2) / (8.0 * e_c_hz);
    let c_r_tot = 1.0e-12_f64;
    let c_g = 2.0 * g_target * (c_q_tot * c_r_tot).sqrt() / ((f_q0 + e_c_hz) * f_r0).sqrt();
    let c_q = c_q_tot - c_g;
    let c_r = c_r_tot - c_g;
    let c_eff_r = c_r_tot - (c_g * c_g) / c_q_tot;
    let l_r = 1.0 / ((2.0 * PI * f_r0).powi(2) * c_eff_r);
    let r_port = 1.0 / (2.0 * PI * kappa_target * c_eff_r);
    let spec = CircuitSpec {
        name: Some("s4_qubit_readout".into()),
        ground_node: Some("gnd".into()),
        basis: CircuitBasisConfig { n_ho_cut: 6, n_charge_cut: 10, n_evals: 10, ..Default::default() },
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
                name: "C_g".into(),
                node_a: "q".into(),
                node_b: "r".into(),
                kind: CircuitBranchKind::Capacitor { c_f: c_g },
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
                name: "P_out".into(),
                node_a: "r".into(),
                node_b: "gnd".into(),
                kind: CircuitBranchKind::Port { z0_ohm: r_port },
            },
        ],
        ..Default::default()
    };
    validate_circuit_spec(&spec).unwrap();

    // Validation rejects negative / non-finite Resistor or Port impedances
    let bad_spec = CircuitSpec {
        ground_node: Some("gnd".into()),
        branches: vec![
            CircuitBranch {
                name: "L_bad".into(),
                node_a: "a".into(),
                node_b: "gnd".into(),
                kind: CircuitBranchKind::Inductor { l_h: 1.0e-9 },
            },
            CircuitBranch {
                name: "C_bad".into(),
                node_a: "a".into(),
                node_b: "gnd".into(),
                kind: CircuitBranchKind::Capacitor { c_f: 1.0e-12 },
            },
            CircuitBranch {
                name: "R_bad".into(),
                node_a: "a".into(),
                node_b: "gnd".into(),
                kind: CircuitBranchKind::Resistor { r_ohm: -1.0 },
            },
        ],
        ..Default::default()
    };
    assert!(validate_circuit_spec(&bad_spec).is_err());

    // JSON serde round-trip preserves Resistor/Port & backward-compatible CircuitQuantizeReport deserialization
    let round: CircuitSpec = serde_json::from_str(&serde_json::to_string(&spec).unwrap()).unwrap();
    let (rep, _state) = quantize_circuit(&round).unwrap();

    assert_eq!(rep.bare_freqs_hz.len(), 2);
    // Mode 0 = extended readout resonator, Mode 1 = periodic transmon
    let f_r = rep.bare_freqs_hz[0];
    let f_q = rep.bare_freqs_hz[1];
    assert!((f_r - f_r0).abs() / f_r0 < 1.0e-3, "f_r={f_r:e} vs {f_r0:e}");
    assert!((f_q - f_q0).abs() / f_q0 < 0.02, "f_q={f_q:e} vs {f_q0:e}");
    let g_ext = rep.g_matrix_hz[0][1].abs();
    assert!((g_ext - g_target).abs() / g_target < 0.03, "g={g_ext:e} vs {g_target:e}");
    assert!((rep.kappa_hz[0] - kappa_target).abs() / kappa_target < 1.0e-3, "kappa={:e}", rep.kappa_hz[0]);

    let gamma_p_closed = (2.0 * PI * rep.kappa_hz[0]) * (g_ext / (f_r - f_q)).powi(2);
    let t1_closed = 1.0 / gamma_p_closed;
    let t1_got = rep.t1_purcell_s.expect("t1_purcell_s must be computed");
    assert!((t1_got - t1_closed).abs() / t1_closed < 0.02, "T1={t1_got:e} vs {t1_closed:e}");
    assert_eq!(rep.chi_convention, "full_shift_2chi");

    // Legacy fixture without FR-S4 fields deserializes cleanly via serde(default)
    let mut legacy_val = serde_json::to_value(&rep).unwrap();
    let obj = legacy_val.as_object_mut().unwrap();
    for k in ["bare_freqs_hz", "g_matrix_hz", "kappa_hz", "t1_purcell_s", "chi_convention"] {
        obj.remove(k);
    }
    let decoded_legacy: CircuitQuantizeReport = serde_json::from_value(legacy_val).unwrap();
    assert!(decoded_legacy.bare_freqs_hz.is_empty());
    assert!(decoded_legacy.t1_purcell_s.is_none());
    assert_eq!(decoded_legacy.chi_convention, "full_shift_2chi");
}

#[test]
fn fr_s1_2_transmission_line_from_real_2d_dfs_electrostatics() {
    // 2D microstrip/parallel-plate layered transmission line solved with nyx_dfs:
    // width W = 100 um, height H = 20 um, two 10 um layers (eps_1 = 9.0, eps_2 = 3.0) => series eps_eff = 4.5
    let w = 100.0e-6_f64;
    let h = 20.0e-6_f64;
    let h1 = 10.0e-6_f64;

    let build_solve = |eps1: f64, eps2: f64| -> (Mesh, SolveResult) {
        let mut m = Model::new_2d();
        let bot = m.rect("bot", (0.0, 0.0), (w, h1));
        let top = m.rect("top", (0.0, h1), (w, h));
        m.overlay(&[("bot", bot), ("top", top)]);
        let g = mesh_geom_2d(evaluate(&m.list).unwrap(), &GeomMeshOpts::new(4.0e-6)).unwrap();
        let d_bot = g.domain("bot").unwrap();
        let d_top = g.domain("top").unwrap();
        let gnd_b = g.boundary("bot.bottom");
        let sig_b = g.boundary("top.top");

        let mut prob = DfsProblem::new(DfsStudy::Electrostatic, 2);
        prob.materials.set(d_bot, "eps_r", eps1);
        prob.materials.set(d_top, "eps_r", eps2);
        prob.bcs = vec![
            Bc { labels: sig_b, kind: BcKind::Terminal("sig".into()) },
            Bc { labels: gnd_b, kind: BcKind::Ground },
        ];
        let mut res = solve_electrostatics(&g.mesh, &prob).unwrap();
        res.physics = "dfs".into();
        res.study = "electrostatic".into();
        (Mesh::from_solver_mesh(&g.mesh).unwrap(), res)
    };

    let (mesh, res_diel) = build_solve(9.0, 3.0);
    let (_, res_vac) = build_solve(1.0, 1.0);
    let len_m = 5.0e-3_f64;

    assert!(TransmissionLineAnalysis.applies_to(&res_diel));
    let rep = transmission_line_with_vacuum_and_params(&mesh, &res_diel, Some(&res_vac), &json!({ "length_m": len_m }))
        .unwrap();

    let c0_exact = EPS0 * (w / h);
    let eps_eff_exact = 4.5_f64;
    let c_exact = eps_eff_exact * c0_exact;
    let l_exact = MU0 * EPS0 / c0_exact;
    let z0_exact = (l_exact / c_exact).sqrt();
    let v_exact = C0 / eps_eff_exact.sqrt();
    let f_hw_exact = v_exact / (2.0 * len_m);

    assert!((rep.c0_per_m - c0_exact).abs() / c0_exact < 1.0e-5);
    assert!((rep.c_per_m - c_exact).abs() / c_exact < 1.0e-5);
    assert!((rep.eps_eff - eps_eff_exact).abs() / eps_eff_exact < 1.0e-5);
    assert!((rep.l_per_m - l_exact).abs() / l_exact < 1.0e-5);
    assert!((rep.z0_ohm - z0_exact).abs() / z0_exact < 1.0e-5);
    assert!((rep.v_phase_m_s - v_exact).abs() / v_exact < 1.0e-5);
    assert!((rep.f_halfwave_hz.unwrap() - f_hw_exact).abs() / f_hw_exact < 1.0e-5);

    // Also run via Analysis trait passing explicit c0_per_m parameter
    let json_rep = TransmissionLineAnalysis
        .run_with_params(&mesh, &res_diel, &json!({ "c0_per_m": rep.c0_per_m, "length_m": len_m }))
        .unwrap();
    assert!((json_rep["z0_ohm"].as_f64().unwrap() - z0_exact).abs() / z0_exact < 1.0e-5);
}

#[test]
fn fr_s2_2_wall_loss_and_cavity_metrics_on_real_ems_axisymmetric_tm010() {
    // Solve real TM010 cylindrical pillbox cavity (R = 0.05 m, d = 0.04 m) with nyx_ems::solve_axisymmetric_mixed
    let r_rad = 0.05_f64;
    let d_len = 0.04_f64;
    let x01 = 2.404_825_557_695_773_f64;
    let f_exact = x01 * C0 / (2.0 * PI * r_rad);

    let (nr, nz) = (16usize, 10usize);
    let mut points = Vec::with_capacity((nr + 1) * (nz + 1) * 2);
    for j in 0..=nz {
        let z = d_len * (j as f64) / (nz as f64);
        for i in 0..=nr {
            let r = r_rad * (i as f64) / (nr as f64);
            points.push(r);
            points.push(z);
        }
    }
    let vid = |i: usize, j: usize| (j * (nr + 1) + i) as u32;
    let mut tris = Vec::new();
    for j in 0..nz {
        for i in 0..nr {
            let (v00, v10, v01, v11) = (vid(i, j), vid(i + 1, j), vid(i, j + 1), vid(i + 1, j + 1));
            tris.extend_from_slice(&[v00, v10, v11, v00, v11, v01]);
        }
    }
    let domains = vec![1; tris.len() / 3];
    let mut facets = Vec::new();
    let mut flabels = Vec::new();
    for i in 0..nr {
        facets.extend_from_slice(&[vid(i, 0), vid(i + 1, 0)]);
        flabels.push(1); // bottom endcap (PEC)
        facets.extend_from_slice(&[vid(i + 1, nz), vid(i, nz)]);
        flabels.push(2); // top endcap (PEC)
    }
    for j in 0..nz {
        facets.extend_from_slice(&[vid(nr, j), vid(nr, j + 1)]);
        flabels.push(3); // outer barrel (PEC)
        facets.extend_from_slice(&[vid(0, j + 1), vid(0, j)]);
        flabels.push(4); // symmetry axis r=0 (auto-excluded by wall_loss/cavity_metrics)
    }
    let mesh = Mesh::new(2, points, tris, domains, facets, flabels);
    let mixed = discretise_mixed(&mesh).unwrap();

    let mut prob =
        EmsProblem::new(EmsStudy::AxisymmetricModes { f_search: f_exact * 0.98, azimuthal_order: 0, n_modes: 1 }, 2);
    prob.materials.set(1, "eps_r", 1.0);
    prob.materials.set(1, "mu_r", 1.0);
    prob.pec = vec![1, 2, 3];
    let mut res = solve_axisymmetric_mixed(&mesh, &mixed, &prob).unwrap();
    res.physics = "ems".into();
    res.study = "axisymmetric_modes".into();

    assert!(WallLossAnalysis.applies_to(&res));
    assert!(CavityMetricsAnalysis.applies_to(&res));

    let eta0 = (MU0 / EPS0).sqrt();
    let g_exact = eta0 * x01 * d_len / (2.0 * (r_rad + d_len));
    let c010_exact = 4.0 / (x01 * x01);
    let rs = 0.020_f64;

    let wl = wall_loss_with_params(
        &mesh,
        &res,
        &json!({
            "boundaries": {
                "1": { "name": "bottom", "r_s_ohm": rs },
                "2": { "name": "top", "r_s_ohm": rs },
                "3": { "name": "barrel", "r_s_ohm": 2.0 * rs }
            }
        }),
    )
    .unwrap();
    assert!((wl.freq_hz - f_exact).abs() / f_exact < 2.0e-3);
    assert!((wl.g_ohm - g_exact).abs() / g_exact < 5.0e-3, "G={} vs {g_exact}", wl.g_ohm);
    assert_eq!(wl.boundaries.len(), 3);
    let sum_p: f64 = wl.boundaries.iter().map(|b| b.participation).sum();
    assert!((sum_p - 1.0).abs() < 1.0e-12);

    // O1-6: geometry factor G must not depend on r_s_ohm!
    let cm_no_rs = CavityMetricsAnalysis.run(&mesh, &res).unwrap();
    let cm_with_rs = cavity_metrics_with_params(&mesh, &res, &json!({ "r_s_ohm": rs, "beta": 1.0 })).unwrap();
    assert!((cm_no_rs["g_ohm"].as_f64().unwrap() - cm_with_rs.g_ohm).abs() < 1.0e-12);
    assert!((cm_with_rs.form_factor - c010_exact).abs() / c010_exact < 5.0e-3);
    assert!((cm_with_rs.q0.unwrap() - cm_with_rs.g_ohm / rs).abs() / cm_with_rs.q0.unwrap() < 5.0e-3);

    let omega = 2.0 * PI * cm_with_rs.freq_hz;
    let theta = omega * d_len / C0;
    let ttf_exact = (0.5 * theta).sin().abs() / (0.5 * theta);
    assert!((cm_with_rs.transit_time_factor - ttf_exact).abs() < 1.0e-3);
    assert!((cm_with_rs.r_over_q_circuit_ohm - 0.5 * cm_with_rs.r_over_q_linac_ohm).abs() < 1.0e-12);
}

#[test]
fn fr_s7_2_and_ux_s3_4_tls_distance_profile_and_tagged_regions_on_dfs_2d() {
    // Layered 2D capacitor (ma_film = 0.05 um eps=10, sa_film = 0.05 um eps=5, substrate = 0.90 um eps=11.45)
    // solved natively via nyx_dfs::solve_electrostatics + TlsParticipationAnalysis
    let w = 2.0e-6_f64;
    let mut m = Model::new_2d();
    let ma = m.rect("ma_film", (0.0, 0.0), (w, 0.05e-6));
    let sa = m.rect("sa_film", (0.0, 0.05e-6), (w, 0.10e-6));
    let sub = m.rect("substrate", (0.0, 0.10e-6), (w, 1.00e-6));
    m.overlay(&[("ma_film", ma), ("sa_film", sa), ("substrate", sub)]);
    let g = mesh_geom_2d(evaluate(&m.list).unwrap(), &GeomMeshOpts::new(0.05e-6)).unwrap();
    let d_ma = g.domain("ma_film").unwrap();
    let d_sa = g.domain("sa_film").unwrap();
    let d_sub = g.domain("substrate").unwrap();
    let sig_b = g.boundary("substrate.top");
    let gnd_b = g.boundary("ma_film.bottom");

    let mut prob = DfsProblem::new(DfsStudy::Electrostatic, 2);
    prob.materials.set(d_ma, "eps_r", 10.0);
    prob.materials.set(d_sa, "eps_r", 5.0);
    prob.materials.set(d_sub, "eps_r", 11.45);
    prob.bcs =
        vec![Bc { labels: sig_b, kind: BcKind::Terminal("sig".into()) }, Bc { labels: gnd_b, kind: BcKind::Ground }];
    let mut res = solve_electrostatics(&g.mesh, &prob).unwrap();
    res.physics = "dfs".into();
    res.study = "electrostatic".into();
    let mesh = Mesh::from_solver_mesh(&g.mesh).unwrap();

    let e_ma = 0.05 / 10.0;
    let e_sa = 0.05 / 5.0;
    let e_sub = 0.90 / 11.45;
    let e_tot = e_ma + e_sa + e_sub;

    assert!(TlsParticipationAnalysis.applies_to(&res));
    let rep = tls_participation_with_params(
        &mesh,
        &res,
        &json!({
            "domain_names": {
                d_ma.to_string(): "ma_film",
                d_sa.to_string(): "sa_film",
                d_sub.to_string(): "substrate"
            },
            "domains": {
                "ma_film": { "eps_r": 10.0 },
                "sa_film": { "eps_r": 5.0 },
                "substrate": { "eps_r": 11.45 }
            },
            "tagged_layers": {
                "ma_regions": ["ma_film"],
                "ms_regions": [],
                "sa_regions": [d_sa]
            },
            "distance_profile": {
                "origin": [0.0, 0.0],
                "radii_m": [0.5e-6, 1.5e-6, 10.0e-6]
            }
        }),
    )
    .unwrap();

    assert!((rep.p_ma - e_ma / e_tot).abs() < 1.0e-6);
    assert!(rep.p_ms == 0.0);
    assert!((rep.p_sa - e_sa / e_tot).abs() < 1.0e-6);
    let dp = rep.distance_profile.as_ref().unwrap();
    assert_eq!(dp.len(), 3);
    assert!(dp[0].p_total <= dp[1].p_total && dp[1].p_total <= dp[2].p_total);
    assert!((dp[2].p_ma - rep.p_ma).abs() < 1.0e-12);
    assert!((dp[2].p_sa - rep.p_sa).abs() < 1.0e-12);
}

#[test]
fn fr_s9_1_tabulated_and_touchstone_s1p_bbq_matches_circuit_quantization() {
    let c_q = 80.0e-15_f64;
    let e_j_hz = 15.0e9_f64;
    let l_j = jj_flux_scale() / e_j_hz;
    let f_q_est = 1.0 / (2.0 * PI * (l_j * c_q).sqrt());
    let e_c_hz = E_CHARGE * E_CHARGE / (2.0 * PLANCK_H * c_q);
    let freqs: Vec<f64> = (0..301).map(|k| 0.85 * f_q_est + 0.30 * f_q_est * (k as f64) / 300.0).collect();

    let g_loss = 1.0 / 500_000.0;
    let mut y_re = Vec::with_capacity(freqs.len());
    let mut y_im = Vec::with_capacity(freqs.len());
    let mut s1p = String::from("# Hz S DB R 50\n");
    for &f in &freqs {
        let w = 2.0 * PI * f;
        let yr = g_loss;
        let yi = w * c_q - 1.0 / (w * l_j);
        y_re.push(yr);
        y_im.push(yi);
        let num = (1.0 - 50.0 * yr) - femcore::linalg::scalar::C64::new(0.0, 50.0 * yi);
        let den = (1.0 + 50.0 * yr) + femcore::linalg::scalar::C64::new(0.0, 50.0 * yi);
        let s11 = num / den;
        let db = 20.0 * s11.norm().log10();
        let deg = s11.im.atan2(s11.re).to_degrees();
        s1p.push_str(&format!("{f:.15e} {db:.15e} {deg:.15e}\n"));
    }

    let rep_y = bbq_from_tabulated_admittance(&freqs, &y_re, &y_im, Some(e_j_hz), None, Some("Q")).unwrap();
    let rep_s = bbq_from_touchstone_s1p(&s1p, None, None, Some(l_j), Some("Q")).unwrap();
    let rep_net =
        network_with_params(&SolveResult::default(), &json!({ "touchstone": s1p, "e_j_hz": e_j_hz })).unwrap();

    assert_eq!(rep_y.f_m_hz.len(), 1);
    assert!((rep_y.f_m_hz[0] - f_q_est).abs() / f_q_est < 1.0e-6);
    assert!((rep_y.alpha_hz[0] + e_c_hz).abs() / e_c_hz < 1.0e-4);
    assert!((rep_y.f_m_hz[0] - rep_s.f_m_hz[0]).abs() / rep_y.f_m_hz[0] < 1.0e-9);
    assert!((rep_net.nu_hz[0] - rep_y.nu_hz[0]).abs() / rep_y.nu_hz[0] < 1.0e-9);
    let net_js = NetworkAnalysis
        .run_with_params(
            &empty_mesh(),
            &SolveResult::default(),
            &json!({ "freqs_hz": freqs, "y_re": y_re, "y_im": y_im, "e_j_hz": e_j_hz }),
        )
        .unwrap();
    assert!((net_js["alpha_Hz"][0].as_f64().unwrap() - rep_y.alpha_hz[0]).abs() < 1.0);
}

#[test]
fn o5_6_piezo_eigenfrequency_and_driven_mbvd_agree_on_keff2() {
    let (c0, cm, lm, rm) = (1.5e-12_f64, 9.0e-14_f64, 3.2e-6_f64, 2.0_f64);
    let fs_true = 1.0 / (2.0 * PI * (lm * cm).sqrt());
    let fp_true = fs_true * (1.0 + cm / c0).sqrt();
    let ke2_true = (fp_true * fp_true - fs_true * fs_true) / (fp_true * fp_true);

    let res_eig = SolveResult {
        physics: "sms".into(),
        study: "eigenfrequency".into(),
        solutions: vec![Solution {
            label: "thickness mode".into(),
            value: Some(fs_true),
            eigenvalue: Some([fs_true, 0.0]),
            ..Default::default()
        }],
        scalars: vec![("electrical energy share 1".into(), Scalar::Num(ke2_true))],
        mode_scalars: vec![ModeScalarMeta {
            name: "electrical energy share 1".into(),
            base: "electrical energy share".into(),
            unit: "".into(),
            mode_index: Some(0),
        }],
        ..Default::default()
    };
    assert!(PiezoResonatorAnalysis.applies_to(&res_eig));
    let r_eig = piezo_resonator_with_params(&res_eig, &json!({ "c0_f": c0 })).unwrap();

    let freqs: Vec<f64> =
        (0..301).map(|k| 0.96 * fs_true + (1.04 * fp_true - 0.96 * fs_true) * (k as f64) / 300.0).collect();
    let (mut ym, mut zm, mut sm) = (Vec::new(), Vec::new(), Vec::new());
    for &f in &freqs {
        let y = nyx_analysis::mbvd_admittance(2.0 * PI * f, c0, 0.2, 0.5, cm, lm, rm);
        let z = femcore::linalg::scalar::C64::ONE / y;
        let z0y = y.scale(50.0);
        let s = (femcore::linalg::scalar::C64::ONE - z0y) / (femcore::linalg::scalar::C64::ONE + z0y);
        ym.push(vec![vec![[y.re, y.im]]]);
        zm.push(vec![vec![[z.re, z.im]]]);
        sm.push(vec![vec![[s.re, s.im]]]);
    }
    let drv = DrivenPortData {
        ports: vec!["el".into()],
        freqs_hz: freqs,
        y_matrix: ym,
        z_matrix: zm,
        s_matrix: sm,
        z0_ohm: vec![],
        hdm_solves: 301,
        rom_dim: 0,
        anchor_freqs_hz: vec![],
        max_residual: 0.0,
    };
    let res_drv = SolveResult {
        physics: "sms".into(),
        study: "driven".into(),
        scalars: vec![drv.scalar(), ("C_0 (F)".into(), Scalar::Num(c0))],
        ..Default::default()
    };
    let r_drv = PiezoResonatorAnalysis.run(&empty_mesh(), &res_drv).unwrap();

    assert!((r_eig.k_eff2 - ke2_true).abs() < 1.0e-12);
    assert!((r_eig.k_eff2 - r_drv["k_eff2"].as_f64().unwrap()).abs() / ke2_true < 2.0e-3);
    assert!((r_eig.k_t2_ieee - r_drv["k_t2_ieee"].as_f64().unwrap()).abs() / r_eig.k_t2_ieee < 2.0e-3);
}

#[test]
fn o4_4_levin_dissipation_and_gaussian_half_space_factor_8_oracle() {
    let e_pa = 72.0e9_f64;
    let sigma = 0.17_f64;
    let phi = 5.0e-7_f64;
    let temp_k = 295.0_f64;
    let freq_hz = 120.0_f64;
    let f0_n = 1.0_f64;
    let w_beam = 1.0e-3_f64;
    let a_beam = w_beam / 2.0_f64.sqrt();

    let (nr, nz) = (40usize, 40usize);
    let r_max = 30.0 * w_beam;
    let coords: Vec<f64> = (0..=nr)
        .map(|i| {
            let s = (i as f64) / (nr as f64);
            r_max * (0.04 * s + 0.96 * s.powi(3))
        })
        .collect();
    let mut cm = CellMesh::<2>::new();
    for j in 0..=nz {
        for i in 0..=nr {
            cm.points.push([coords[i], coords[j]]);
        }
    }
    let vid = |i: usize, j: usize| (j * (nr + 1) + i) as u32;
    for j in 0..nz {
        for i in 0..nr {
            cm.push_cell(CellType::Quad, &[vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1)], 1);
        }
    }

    let j0_j1 = |x: f64| -> (f64, f64) {
        if x < 1.0e-8 {
            return (1.0 - 0.25 * x * x, 0.5 * x * (1.0 - x * x / 8.0));
        }
        if x < 8.0 {
            let (mut j0, mut t0, mut j1, mut t1) = (1.0, 1.0, 0.5 * x, 0.5 * x);
            let x2 = -0.25 * x * x;
            for n in 1..40 {
                let nf = n as f64;
                t0 *= x2 / (nf * nf);
                j0 += t0;
                t1 *= x2 / (nf * (nf + 1.0));
                j1 += t1;
            }
            (j0, j1)
        } else {
            let z = 8.0 / x;
            let z2 = z * z;
            let (xx0, xx1) = (x - 0.25 * PI, x - 0.75 * PI);
            let p0 = 1.0 - 0.109_862_862_7e-2 * z2 + 0.273_451_040_7e-4 * z2 * z2;
            let q0 = -0.156_249_999_5e-1 * z + 0.143_048_876_5e-3 * z * z2;
            let p1 = 1.0 + 0.183_105e-2 * z2 - 0.351_639_649_6e-4 * z2 * z2;
            let q1 = 0.046_874_999_95 * z - 0.200_269_087_3e-3 * z * z2;
            let s = (2.0 / (PI * x)).sqrt();
            (s * (p0 * xx0.cos() - q0 * xx0.sin()), s * (p1 * xx1.cos() - q1 * xx1.sin()))
        }
    };

    let (gl_t, gl_w) = gauss_legendre(96);
    let k_max = 12.0 / w_beam;
    let half_k = 0.5 * k_max;
    let pre = (1.0 + sigma) * f0_n / (2.0 * PI * e_pa);
    let mut ur = vec![0.0_f64; cm.points.len()];
    let mut uz = vec![0.0_f64; cm.points.len()];
    for (idx, pt) in cm.points.iter().enumerate() {
        let (r, z) = (pt[0], pt[1]);
        let (mut sr, mut sz) = (0.0_f64, 0.0_f64);
        for (&t, &wt) in gl_t.iter().zip(&gl_w) {
            let k = half_k * (t + 1.0);
            let pk = half_k * wt * (-0.25 * k * k * a_beam * a_beam - k * z).exp();
            let (j0, j1) = j0_j1(k * r);
            sr += pk * (-(1.0 - 2.0 * sigma) + k * z) * j1;
            sz += pk * (2.0 * (1.0 - sigma) + k * z) * j0;
        }
        ur[idx] = pre * sr;
        uz[idx] = pre * sz;
    }

    let mesh = Mesh::D2(cm);
    let res = SolveResult {
        physics: "sms".into(),
        study: "axisymmetric_static".into(),
        order: 1,
        dim: 2,
        solutions: vec![Solution {
            label: "static".into(),
            fields: vec![Field::vector("u", "m", &["x", "z"], &[ur, uz])],
            ..Default::default()
        }],
        ..Default::default()
    };
    assert!(DissipationAnalysis.applies_to(&res));
    let rep = dissipation_with_params(
        &mesh,
        &res,
        &json!({ "temperature_k": temp_k, "freq_hz": freq_hz, "force_n": f0_n, "phi": phi, "e_pa": e_pa, "nu": sigma }),
    )
    .unwrap();

    let sx_closed = 2.0 * K_B * temp_k * phi * (1.0 - sigma * sigma) / (PI.powf(1.5) * freq_hz * e_pa * w_beam);
    assert!((rep.s_x_m2_hz - sx_closed).abs() / sx_closed < 0.03, "S_x={} vs {sx_closed}", rep.s_x_m2_hz);
    let rep_json = DissipationAnalysis
        .run_with_params(
            &mesh,
            &res,
            &json!({ "temperature_k": temp_k, "freq_hz": freq_hz, "force_n": f0_n, "phi": phi, "e_pa": e_pa, "nu": sigma }),
        )
        .unwrap();
    assert!((rep_json["s_x_m2_Hz"].as_f64().unwrap() - rep.s_x_m2_hz).abs() < 1.0e-35);
}

#[test]
fn ux_s5_3_normal_fock_convergence_check() {
    use nyx_analysis::epr::project_rom_modes;
    use nyx_analysis::hamiltonian_with_params;
    use nyx_physics::{CircuitRom, RomPort};
    // Transmon matching C_j = 32.308 fF, alpha ~ -344.77 MHz (E_J/h = 15 GHz, C_shunt = 30.0 fF -> C_tot ~ 62.308 fF)
    let ej_hz = 15.0e9_f64;
    let c_q = 62.308e-15_f64;
    let c_r = 70.0e-15_f64;
    let c_g = 3.0e-15_f64;
    let omega_r = 2.0 * PI * 6.8e9_f64;
    let l_r_inv = omega_r * omega_r * (c_r + c_g);
    let scale = jj_flux_scale();
    let mut rom = CircuitRom {
        ports: vec![RomPort {
            name: "jj1".into(),
            kind: "lumped_jj".into(),
            l_j_h: Some(scale / ej_hz),
            e_j_hz: Some(ej_hz),
            c_j_f: 32.308e-15,
            e_l_hz: None,
            phi_ext_rad: 0.0,
            n_g: 0.0,
            squid_asymmetry: None,
            z0_ohm: None,
            direction: [0.0, 1.0, 0.0],
            formulation: "rank1".into(),
            dc_shunted: None,
        }],
        r_static: 0,
        r_dyn: 2,
        k_r: vec![vec![0.0, 0.0], vec![0.0, MU0 * l_r_inv]],
        c_r: vec![],
        m_r: vec![vec![(c_q + c_g) / EPS0, -c_g / EPS0], vec![-c_g / EPS0, (c_r + c_g) / EPS0]],
        b_r: vec![vec![1.0], vec![0.0]],
        c_port_f: vec![],
        modes: vec![],
    };
    rom.modes = project_rom_modes(&rom, &rom.ports).unwrap();
    let res = SolveResult { scalars: vec![rom.scalar()], ..Default::default() };
    let mut alphas = Vec::new();
    for &n in &[4usize, 5, 6, 7, 8, 10, 12, 14, 16, 20] {
        let rep = hamiltonian_with_params(&res, &json!({ "basis": "normal_fock", "fock_trunc": [n, 5] })).unwrap();
        eprintln!(
            "UX-S5-3 N={n:2}: f01={:.6} GHz, alpha={:.4} MHz, bnd_occ={:.3e}, warn={:?}",
            rep.f01_hz[0] / 1e9,
            rep.alpha_hz[0] / 1e6,
            rep.max_fock_boundary_occupation,
            rep.fock_truncation_warning
        );
        alphas.push((n, rep.alpha_hz[0], rep.max_fock_boundary_occupation));
    }
    let alpha_12 = alphas.iter().find(|x| x.0 == 12).unwrap().1;
    let alpha_20 = alphas.iter().find(|x| x.0 == 20).unwrap().1;
    assert!(
        (alpha_12 - alpha_20).abs() / alpha_20.abs() < 1e-3,
        "normal_fock N=12 vs N=20 diverged: {alpha_12} vs {alpha_20}"
    );
}
