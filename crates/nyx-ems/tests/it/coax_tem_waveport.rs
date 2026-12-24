// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! End-to-end verification of conformal annular/holed waveports, 2D electrostatic Laplace TEM
//! mode extraction (`tem = true`, $Z_0 = \sqrt{L'/C'}$), modal port diagnostics (`waveport_modes`),
//! and actionable coplanarity diagnostics.

use crate::common;
use femcore::linalg::csr::c;
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::meshing::{mesh_model, MeshPlan};
use femcore::optical::{C0, MU0};
use geom::model::Model;
use nyx_ems::mixed_ops::assemble_waveports_3d_mixed;
use nyx_ems::{solve_driven, solve_driven_mixed, Problem, Study, WavePortBc};
use nyx_physics::{DrivenPortData, Mesh, Scalar, SolveResult};
use std::f64::consts::PI;

fn driven_study_1pt(freq_hz: f64) -> Study {
    Study::Driven {
        f_min: freq_hz,
        f_max: freq_hz,
        n_points: 1,
        freqs_hz: Some(vec![freq_hz]),
        prom_tol: None,
        max_hdm_solves: 2,
        strict_prom_tol: false,
        seed_freqs_hz: Vec::new(),
        store_fields_at: Vec::new(),
        solver: "auto".into(),
        blr_tol: 1e-6,
        sweep_mode: "auto".into(),
        aaa_tol: 1e-3,
    }
}

fn square_coax_problem(
    g: &femcore::meshing::geomdrive::MeshedGeom,
    order: usize,
    freq_hz: f64,
    p1_name: &str,
    p2_name: &str,
    tem: bool,
    eps_r: f64,
) -> Problem {
    let mut p = Problem::new(driven_study_1pt(freq_hz), order);
    p.materials.default.insert("eps_r".into(), eps_r);
    let b1 = g.boundary(p1_name);
    let b2 = g.boundary(p2_name);
    assert!(
        !b1.is_empty(),
        "missing boundary '{p1_name}'; available: {:?}",
        g.labels.boundaries.iter().map(|b| &b.name).collect::<Vec<_>>()
    );
    assert!(
        !b2.is_empty(),
        "missing boundary '{p2_name}'; available: {:?}",
        g.labels.boundaries.iter().map(|b| &b.name).collect::<Vec<_>>()
    );
    p.waveports.push(WavePortBc {
        labels: b1,
        name: "p1".into(),
        mode: 1,
        n_eff_guess: None,
        z0_ohm: None,
        tem,
        interior: false,
        direction: None,
    });
    p.waveports.push(WavePortBc {
        labels: b2,
        name: "p2".into(),
        mode: 1,
        n_eff_guess: None,
        z0_ohm: None,
        tem,
        interior: false,
        direction: None,
    });
    p
}

fn wrap_phase_deg(diff_rad: f64) -> f64 {
    let mut d = diff_rad % (2.0 * PI);
    if d > PI {
        d -= 2.0 * PI;
    } else if d < -PI {
        d += 2.0 * PI;
    }
    d.to_degrees()
}

fn parse_waveport_modes(res: &SolveResult) -> serde_json::Value {
    let raw = res
        .scalars
        .iter()
        .find_map(|(k, v)| {
            if k == "waveport_modes" {
                if let Scalar::Text(s) = v {
                    Some(s.as_str())
                } else {
                    None
                }
            } else {
                None
            }
        })
        .expect("SolveResult must emit 'waveport_modes' scalar");
    serde_json::from_str(raw).expect("valid waveport_modes JSON")
}

#[test]
fn square_coax_repro_solves_at_coarse_and_medium_meshes_with_tem_and_guided() {
    let build_square_coax = || {
        let mut m = Model::new_3d();
        let outer = m.box_("outer", (-0.75e-3, -0.75e-3, 0.0), (0.75e-3, 0.75e-3, 5.0e-3));
        let inner = m.box_("inner", (-0.33e-3, -0.33e-3, 0.0), (0.33e-3, 0.33e-3, 5.0e-3));
        let coax = m.difference("coax", outer, &[inner]);
        m.overlay(&[("coax", coax)]);
        m
    };

    let m = build_square_coax();
    let freq = 10.0e9;
    let k0 = 2.0 * PI * freq / C0;
    let expected_phase = -k0 * 5.0e-3;

    // 1. Coarse h = 0.25 mm (exact NYX_ISSUE.md repro that failed coplanarity), order=2, tem=true
    let g_25 = mesh_model(&m.list, &MeshPlan::simple(0.25e-3)).expect("mesh h=0.25 mm");
    let p_25_tem = square_coax_problem(&g_25, 2, freq, "outer.zmin", "outer.zmax", true, 1.0);
    let res_25_tem = solve_driven(&g_25.mesh, &p_25_tem).expect("square coax h=0.25mm tem=true solves");
    let d_25 = DrivenPortData::of(&res_25_tem).expect("DrivenPortData");
    let s11_25 = c(d_25.s_matrix[0][0][0][0], d_25.s_matrix[0][0][0][1]).norm();
    let s21_25 = c(d_25.s_matrix[0][1][0][0], d_25.s_matrix[0][1][0][1]);
    let ph_err_25 = wrap_phase_deg(s21_25.arg() - expected_phase).abs();
    let z0_25 = d_25.z0_ohm[0][0][0];
    assert!(s11_25 < 1e-2, "h=0.25mm |S11| = {s11_25:.3e}");
    assert!(s21_25.norm() > 0.99, "h=0.25mm |S21| = {:.6}", s21_25.norm());
    assert!(ph_err_25 < 1.0, "h=0.25mm phase error = {ph_err_25:.3} deg");
    assert!((41.0..=45.0).contains(&z0_25), "square coax Z0 = {z0_25:.3} Ohm outside [41, 45]");

    let wpm_25 = parse_waveport_modes(&res_25_tem);
    let ports = wpm_25["ports"].as_array().unwrap();
    assert_eq!(ports.len(), 2);
    for wp in ports {
        assert_eq!(wp["kind"].as_str(), Some("tem"));
        assert_eq!(wp["conductor_loops"].as_u64(), Some(2));
        assert_eq!(wp["z0_source"].as_str(), Some("tem_laplace"));
        let neff = wp["n_eff"].as_f64().unwrap();
        assert!((neff - 1.0).abs() < 1e-3, "air TEM n_eff = {neff}");
        assert!(wp["c_per_m"].as_f64().unwrap() > 0.0);
        assert!(wp["l_per_m"].as_f64().unwrap() > 0.0);
    }
    assert!(
        res_25_tem.log.iter().any(|l| l.contains("waveport 'p1' [tem") && l.contains("Z0=")),
        "log missing TEM summary: {:?}",
        res_25_tem.log
    );

    // 2. Medium h = 0.15 mm (also failed coplanarity before fix), verify Z0 convergence
    let g_15 = mesh_model(&m.list, &MeshPlan::simple(0.15e-3)).expect("mesh h=0.15 mm");
    let p_15_tem = square_coax_problem(&g_15, 2, freq, "outer.zmin", "outer.zmax", true, 1.0);
    let res_15_tem = solve_driven(&g_15.mesh, &p_15_tem).expect("square coax h=0.15mm tem=true solves");
    let d_15 = DrivenPortData::of(&res_15_tem).unwrap();
    let z0_15 = d_15.z0_ohm[0][0][0];
    let s21_15 = c(d_15.s_matrix[0][1][0][0], d_15.s_matrix[0][1][0][1]);
    assert!(s21_15.norm() > 0.99, "h=0.15mm |S21| = {:.6}", s21_15.norm());
    assert!((41.0..=45.0).contains(&z0_15) && (z0_15 - z0_25).abs() < 2.0, "z0_15={z0_15:.2}, z0_25={z0_25:.2}");

    // 3. With tem = false on h = 0.25 mm: solves cleanly without coplanarity failure and emits info guidance
    let p_25_guided = square_coax_problem(&g_25, 2, freq, "outer.zmin", "outer.zmax", false, 1.0);
    let res_25_guided = solve_driven(&g_25.mesh, &p_25_guided).expect("square coax h=0.25mm tem=false solves");
    let d_guided = DrivenPortData::of(&res_25_guided).unwrap();
    let s21_g = c(d_guided.s_matrix[0][1][0][0], d_guided.s_matrix[0][1][0][1]);
    assert!(s21_g.norm() > 0.99, "tem=false |S21| = {:.6}", s21_g.norm());
    assert!(d_guided.z0_ohm[0][0][0] > 300.0, "guided mode defaults to wave impedance");
    let diag = res_25_guided.diagnostics.as_ref().expect("diagnostics present");
    assert!(
        diag.warnings.iter().any(|w| w.code == "waveport_tem_available"),
        "expected 'waveport_tem_available' warning when tem=false on 2-conductor coax: {:?}",
        diag.warnings
    );
    let wpm_g = parse_waveport_modes(&res_25_guided);
    assert_eq!(wpm_g["ports"][0]["kind"].as_str(), Some("guided"));
    assert_eq!(wpm_g["ports"][0]["z0_source"].as_str(), Some("wave_impedance"));
}

#[test]
fn circular_coax_air_and_ptfe_match_analytic_impedance_and_phase() {
    let mut m = Model::new_3d();
    let (r_in, r_out, len) = (0.33e-3, 0.75e-3, 5.0e-3);
    let outer = m.cylinder("outer", (0.0, 0.0, 0.0), r_out, len);
    let inner = m.cylinder("inner", (0.0, 0.0, 0.0), r_in, len);
    let coax = m.difference("coax", outer, &[inner]);
    m.overlay(&[("coax", coax)]);

    let g = mesh_model(&m.list, &MeshPlan::simple(0.18e-3)).expect("mesh circular coax");
    let freq = 10.0e9;
    let k0 = 2.0 * PI * freq / C0;
    let eta0 = (MU0 * C0).abs();

    for eps_r in [1.0, 2.1] {
        let p = square_coax_problem(&g, 2, freq, "outer.bottom", "outer.top", true, eps_r);
        let res = solve_driven(&g.mesh, &p).expect("circular coax TEM solves");
        let data = DrivenPortData::of(&res).unwrap();
        let z0_num = data.z0_ohm[0][0][0];
        let z0_exact = (eta0 / (2.0 * PI * eps_r.sqrt())) * (r_out / r_in).ln();
        let z0_rel = ((z0_num - z0_exact) / z0_exact).abs();
        assert!(z0_rel < 0.02, "eps_r={eps_r}: Z0={z0_num:.3} vs exact {z0_exact:.3} (rel {z0_rel:.3e})");

        let s11 = c(data.s_matrix[0][0][0][0], data.s_matrix[0][0][0][1]).norm();
        let s21 = c(data.s_matrix[0][1][0][0], data.s_matrix[0][1][0][1]);
        let ph_err = wrap_phase_deg(s21.arg() - (-eps_r.sqrt() * k0 * len)).abs();
        assert!(s11 < 0.02 && s21.norm() > 0.99, "eps_r={eps_r}: S11={s11:.3e}, |S21|={:.5}", s21.norm());
        assert!(ph_err < 1.5, "eps_r={eps_r}: phase err {ph_err:.3} deg");

        let wpm = parse_waveport_modes(&res);
        let neff = wpm["ports"][0]["n_eff"].as_f64().unwrap();
        assert!((neff - eps_r.sqrt()).abs() / eps_r.sqrt() < 0.01, "eps_r={eps_r}: n_eff={neff}");
    }
}

#[test]
fn inhomogeneous_half_filled_coax_quasi_tem_matches_exact_split_permittivity() {
    // Symmetric split dielectric: bottom y < 0 has eps_r = 4.0, top y > 0 has eps_r = 1.0.
    // Exact conformal symmetry gives eps_eff = (4.0 + 1.0) / 2 = 2.5 => n_eff = sqrt(2.5).
    let mut m = Model::new_3d();
    let bot = m.box_("bot", (-0.75e-3, -0.75e-3, 0.0), (0.75e-3, 0.0, 4.0e-3));
    let top = m.box_("top", (-0.75e-3, 0.0, 0.0), (0.75e-3, 0.75e-3, 4.0e-3));
    let inner = m.box_("inner", (-0.33e-3, -0.33e-3, 0.0), (0.33e-3, 0.33e-3, 4.0e-3));
    let diel = m.difference("diel", bot, &[inner]);
    let air = m.difference("air", top, &[inner]);
    m.overlay(&[("diel", diel), ("air", air)]);

    let g = mesh_model(&m.list, &MeshPlan::simple(0.20e-3)).expect("mesh half-filled coax");
    let mut p = Problem::new(driven_study_1pt(10.0e9), 2);
    let diel_id = g.domain("diel").expect("diel domain");
    let air_id = g.domain("air").expect("air domain");
    p.materials.set(diel_id, "eps_r", 4.0);
    p.materials.set(air_id, "eps_r", 1.0);

    let mut p1_lbls = g.boundary("bot.zmin");
    p1_lbls.extend(g.boundary("top.zmin"));
    let mut p2_lbls = g.boundary("bot.zmax");
    p2_lbls.extend(g.boundary("top.zmax"));
    assert!(
        !p1_lbls.is_empty() && !p2_lbls.is_empty(),
        "boundaries: {:?}",
        g.labels.boundaries.iter().map(|b| &b.name).collect::<Vec<_>>()
    );

    p.waveports.push(WavePortBc {
        labels: p1_lbls,
        name: "p1".into(),
        mode: 1,
        n_eff_guess: None,
        z0_ohm: None,
        tem: true,
        interior: false,
        direction: None,
    });
    p.waveports.push(WavePortBc {
        labels: p2_lbls,
        name: "p2".into(),
        mode: 1,
        n_eff_guess: None,
        z0_ohm: None,
        tem: true,
        interior: false,
        direction: None,
    });

    let res = solve_driven(&g.mesh, &p).expect("inhomogeneous quasi-TEM solves");
    let data = DrivenPortData::of(&res).unwrap();
    let s11 = c(data.s_matrix[0][0][0][0], data.s_matrix[0][0][0][1]).norm();
    let s21 = c(data.s_matrix[0][1][0][0], data.s_matrix[0][1][0][1]).norm();
    assert!(s11 < 0.02 && s21 > 0.98, "quasi-TEM S11={s11:.3e}, |S21|={s21:.5}");

    let wpm = parse_waveport_modes(&res);
    let neff = wpm["ports"][0]["n_eff"].as_f64().unwrap();
    let neff_exact = 2.5_f64.sqrt();
    assert!(
        neff > 1.0 && neff < 2.0 && (neff - neff_exact).abs() < 0.02,
        "half-filled quasi-TEM n_eff={neff:.5} vs exact {neff_exact:.5}"
    );
    let z0 = data.z0_ohm[0][0][0];
    assert!(z0 > 25.0 && z0 < 40.0, "half-filled quasi-TEM Z0={z0:.3} Ohm");
}

#[test]
fn horizontal_x_axis_square_coax_routes_conformally_and_solves() {
    let mut m = Model::new_3d();
    let outer = m.box_("outer", (0.0, -0.75e-3, -0.75e-3), (5.0e-3, 0.75e-3, 0.75e-3));
    let inner = m.box_("inner", (0.0, -0.33e-3, -0.33e-3), (5.0e-3, 0.33e-3, 0.33e-3));
    let coax = m.difference("coax", outer, &[inner]);
    m.overlay(&[("coax", coax)]);

    let g = mesh_model(&m.list, &MeshPlan::simple(0.25e-3)).expect("mesh X-axis coax");
    let p = square_coax_problem(&g, 2, 10.0e9, "outer.xmin", "outer.xmax", true, 1.0);
    let res = solve_driven(&g.mesh, &p).expect("horizontal X-axis square coax solves");
    let data = DrivenPortData::of(&res).unwrap();
    let s11 = c(data.s_matrix[0][0][0][0], data.s_matrix[0][0][0][1]).norm();
    let s21 = c(data.s_matrix[0][1][0][0], data.s_matrix[0][1][0][1]).norm();
    let z0 = data.z0_ohm[0][0][0];
    assert!(s11 < 1e-2 && s21 > 0.99, "X-coax S11={s11:.3e}, |S21|={s21:.5}");
    assert!((41.0..=45.0).contains(&z0), "X-coax Z0={z0:.3} Ohm");
    let wpm = parse_waveport_modes(&res);
    let n_out = wpm["ports"][0]["n_out"].as_array().unwrap();
    assert!(n_out[0].as_f64().unwrap().abs() > 0.999, "expected X-normal port, got {n_out:?}");
}

#[test]
fn stepped_multilayer_coax_transition_non_swept_3d_passivity_and_reciprocity() {
    let mut m = Model::new_3d();
    let b1 = m.box_("b1", (-0.75e-3, -0.75e-3, 0.0), (0.75e-3, 0.75e-3, 3.0e-3));
    let in1 = m.cylinder("in1", (0.0, 0.0, 0.0), 0.25e-3, 3.0e-3);
    let s1 = m.difference("s1", b1, &[in1]);

    let b2 = m.box_("b2", (-0.75e-3, -0.75e-3, 3.0e-3), (0.75e-3, 0.75e-3, 6.0e-3));
    let in2 = m.cylinder("in2", (0.0, 0.0, 3.0e-3), 0.48e-3, 3.0e-3);
    let s2 = m.difference("s2", b2, &[in2]);
    m.overlay(&[("s1", s1), ("s2", s2)]);

    let g = mesh_model(&m.list, &MeshPlan::simple(0.22e-3)).expect("mesh stepped coax");
    let p = square_coax_problem(&g, 2, 10.0e9, "b1.zmin", "b2.zmax", true, 1.0);
    let res = solve_driven(&g.mesh, &p).expect("stepped multilayer coax solves");
    let data = DrivenPortData::of(&res).unwrap();
    let z0_1 = data.z0_ohm[0][0][0];
    let z0_2 = data.z0_ohm[0][1][0];
    assert!(z0_1 > z0_2 + 15.0, "expected impedance step Z0_1={z0_1:.2} > Z0_2={z0_2:.2} + 15");

    let s11 = c(data.s_matrix[0][0][0][0], data.s_matrix[0][0][0][1]);
    let s21 = c(data.s_matrix[0][1][0][0], data.s_matrix[0][1][0][1]);
    let s12 = c(data.s_matrix[0][0][1][0], data.s_matrix[0][0][1][1]);
    let power_sum = s11.norm_sqr() + s21.norm_sqr();
    assert!((0.98..=1.002).contains(&power_sum), "stepped coax power sum |S11|^2+|S21|^2 = {power_sum:.6}");
    assert!((s12 - s21).norm() < 2e-3, "reciprocity |S12 - S21| = {:.3e}", (s12 - s21).norm());
}

#[test]
fn mixed_cell_coax_tem_parity_with_simplex() {
    let mut m = Model::new_3d();
    let outer = m.box_("outer", (-0.75e-3, -0.75e-3, 0.0), (0.75e-3, 0.75e-3, 4.0e-3));
    let inner = m.box_("inner", (-0.33e-3, -0.33e-3, 0.0), (0.33e-3, 0.33e-3, 4.0e-3));
    let coax = m.difference("coax", outer, &[inner]);
    m.overlay(&[("coax", coax)]);

    let g = mesh_model(&m.list, &MeshPlan::simple(0.25e-3)).expect("mesh coax");
    let p = square_coax_problem(&g, 1, 10.0e9, "outer.zmin", "outer.zmax", true, 1.0);
    let res_s = solve_driven(&g.mesh, &p).expect("simplex coax TEM");
    let md = MixedDiscretisation::from_simplex_mesh(&g.mesh).unwrap();
    let ex = Mesh::from_solver_mesh(&g.mesh).unwrap();
    let res_m = solve_driven_mixed(&ex, &md, &p).expect("mixed coax TEM");

    let ds = DrivenPortData::of(&res_s).unwrap();
    let dm = DrivenPortData::of(&res_m).unwrap();
    assert!((ds.z0_ohm[0][0][0] - dm.z0_ohm[0][0][0]).abs() < 1e-9);
    for r in 0..2 {
        for q in 0..2 {
            let a = c(ds.s_matrix[0][r][q][0], ds.s_matrix[0][r][q][1]);
            let b = c(dm.s_matrix[0][r][q][0], dm.s_matrix[0][r][q][1]);
            assert!((a - b).norm() < 1e-8, "mixed parity mismatch S[{r}][{q}]: {a:?} vs {b:?}");
        }
    }
    let wpm_s = parse_waveport_modes(&res_s);
    let wpm_m = parse_waveport_modes(&res_m);
    assert_eq!(wpm_m["ports"][0]["kind"].as_str(), Some("tem"));
    assert_eq!(wpm_s["ports"][0]["conductor_loops"], wpm_m["ports"][0]["conductor_loops"]);
}

#[test]
fn waveport_tem_and_coplanarity_error_guards() {
    // 1. tem=true on single-conductor hollow rectangular waveguide fails clearly
    let wg = common::block(22.86e-3, 12.0e-3, 10.16e-3, 3, 2, 2);
    let mut p_wg = Problem::new(driven_study_1pt(10.0e9), 1);
    p_wg.materials.default.insert("eps_r".into(), 1.0);
    p_wg.waveports = vec![
        WavePortBc {
            labels: vec![2],
            name: "p1".into(),
            mode: 1,
            n_eff_guess: None,
            z0_ohm: None,
            tem: true,
            interior: false,
            direction: None,
        },
        WavePortBc {
            labels: vec![5],
            name: "p2".into(),
            mode: 1,
            n_eff_guess: None,
            z0_ohm: None,
            tem: true,
            interior: false,
            direction: None,
        },
    ];
    let err_tem = solve_driven(&wg, &p_wg).unwrap_err();
    assert!(
        err_tem.contains("at least 2 disjoint conductor") && err_tem.contains("set tem=false"),
        "unexpected single-conductor tem=true error: {err_tem}"
    );

    // 2. tem=true with mode=2 on 2-conductor coax fails clearly
    let mut m = Model::new_3d();
    let outer = m.box_("outer", (-0.75e-3, -0.75e-3, 0.0), (0.75e-3, 0.75e-3, 4.0e-3));
    let inner = m.box_("inner", (-0.33e-3, -0.33e-3, 0.0), (0.33e-3, 0.33e-3, 4.0e-3));
    let coax = m.difference("coax", outer, &[inner]);
    m.overlay(&[("coax", coax)]);
    let g = mesh_model(&m.list, &MeshPlan::simple(0.35e-3)).unwrap();
    let mut p_m2 = square_coax_problem(&g, 1, 10.0e9, "outer.zmin", "outer.zmax", true, 1.0);
    p_m2.waveports[0].mode = 2;
    let err_m2 = solve_driven(&g.mesh, &p_m2).unwrap_err();
    assert!(err_m2.contains("at most 1 TEM mode(s)"), "unexpected mode=2 error: {err_m2}");

    // 3. Actionable non-coplanar diagnostic on both simplex and mixed
    let mut p_copl = Problem::new(driven_study_1pt(10.0e9), 1);
    p_copl.materials.default.insert("eps_r".into(), 1.0);
    p_copl.waveports = vec![WavePortBc {
        labels: vec![2, 3],
        name: "bent".into(),
        mode: 1,
        n_eff_guess: None,
        z0_ohm: None,
        tem: false,
        interior: false,
        direction: None,
    }];
    let err_s = solve_driven(&wg, &p_copl).unwrap_err();
    for needle in ["facets are not coplanar", "/", "mean normal =", "worst facet #", "deg", "tol"] {
        assert!(err_s.contains(needle), "simplex coplanarity error missing '{needle}': {err_s}");
    }
    let md_wg = MixedDiscretisation::from_simplex_mesh(&wg).unwrap();
    let ned_wg = femcore::edge_mixed::NedMixed::new(&md_wg, 1);
    let err_m = assemble_waveports_3d_mixed(&md_wg, &ned_wg, &p_copl, 10.0e9, 10.0e9).unwrap_err();
    for needle in ["facets are not coplanar", "/", "mean normal =", "worst facet #", "deg", "tol"] {
        assert!(err_m.contains(needle), "mixed coplanarity error missing '{needle}': {err_m}");
    }
}
