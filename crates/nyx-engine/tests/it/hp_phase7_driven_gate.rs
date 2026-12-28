// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 7.4 arbitrary-order (`p = 3..=8`) 3D electromagnetic driven optics (`ems::driven`) gate tests.

use nyx_engine::Engine;
use nyx_physics::{DrivenPortData, HpFieldSpace, HpModalData, Scalar, SolveResult};
use serde_json::{json, Value};
use std::f64::consts::PI;

const C0: f64 = 299_792_458.0;
const ETA0: f64 = 376.730_313_461_770_66;

fn call(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("command `{name}` failed: {err}"))
}

fn scalar_num(res: &SolveResult, name: &str) -> Option<f64> {
    res.scalars.iter().find(|(n, _)| n == name).and_then(|(_, v)| match v {
        Scalar::Num(x) => Some(*x),
        Scalar::Text(_) => None,
    })
}

fn wrap_phase_diff(got: f64, want: f64) -> f64 {
    let mut d = got - want;
    while d > PI {
        d -= 2.0 * PI;
    }
    while d < -PI {
        d += 2.0 * PI;
    }
    d.abs()
}

fn s2x2_sigma_max(s: &[Vec<[f64; 2]>]) -> f64 {
    if s.len() == 1 {
        return s[0][0][0].hypot(s[0][0][1]);
    }
    assert_eq!(s.len(), 2);
    // Eigenvalues of Hermitian 2x2 matrix S^H S.
    let dot_col = |c1: usize, c2: usize| -> (f64, f64) {
        let mut re = 0.0;
        let mut im = 0.0;
        for row in s {
            let (ar, ai) = (row[c1][0], row[c1][1]);
            let (br, bi) = (row[c2][0], row[c2][1]);
            re += ar * br + ai * bi;
            im += ar * bi - ai * br;
        }
        (re, im)
    };
    let (a, _) = dot_col(0, 0);
    let (d, _) = dot_col(1, 1);
    let (br, bi) = dot_col(0, 1);
    let tr = a + d;
    let diff = a - d;
    let disc = (diff * diff + 4.0 * (br * br + bi * bi)).sqrt();
    (0.5 * (tr + disc)).max(0.0).sqrt()
}

type SMatrixSweep = Vec<Vec<Vec<[f64; 2]>>>;

fn s_reciprocity(s: &[Vec<[f64; 2]>]) -> f64 {
    let p = s.len();
    let mut num2 = 0.0;
    let mut den2 = 0.0;
    for (i, row) in s.iter().enumerate().take(p) {
        for (j, sij) in row.iter().enumerate().take(p) {
            den2 += sij[0] * sij[0] + sij[1] * sij[1];
            let dr = sij[0] - s[j][i][0];
            let di = sij[1] - s[j][i][1];
            num2 += dr * dr + di * di;
        }
    }
    num2.sqrt() / den2.sqrt().max(1.0)
}

fn c_dist(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

#[test]
fn wr90_waveguide_two_port_p3_p4_vs_p2() {
    let a = 0.02286_f64;
    let b = 0.01016_f64;
    let l = 0.030_f64;
    let f = 10.0e9_f64;
    let k0 = 2.0 * PI * f / C0;
    let kc = PI / a;
    let beta_exact = (k0 * k0 - kc * kc).sqrt();
    let phase_exact = -beta_exact * l;

    let run = |order: u8, h_xy: f64, n_y: usize| -> ([f64; 2], [f64; 2]) {
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "title": format!("WR90 driven p{order}"), "dim": 2 }));
        call(&mut e, "add_rect", json!({ "name": "wg", "min": [0.0, 0.0], "max": [a, b] }));
        call(&mut e, "add_overlay", json!({ "regions": [{ "name": "air", "input": "wg" }] }));
        call(&mut e, "set_mesh", json!({ "h": h_xy, "sweep": [{ "thickness": l, "n": n_y }], "sweep_axis": "Y" }));
        call(
            &mut e,
            "add_physics",
            json!({
                "physics": "ems",
                "study": "driven",
                "order": order,
                "study_params": {
                    "f_min": f,
                    "f_max": f,
                    "n_points": 1,
                    "solver": "direct",
                    "sweep_mode": "uniform"
                }
            }),
        );
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": "ymin", "kind": "waveport", "params": { "name": "P1", "mode": 1 } }),
        );
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": "ymax", "kind": "waveport", "params": { "name": "P2", "mode": 1 } }),
        );
        call(&mut e, "mesh_build", json!({}));
        call(&mut e, "solve_run", json!({ "physics": "ems", "wait": true }));

        let (res, _) = e.result("ems").expect("ems driven result");
        assert_eq!(res.physics, "ems");
        assert_eq!(res.study, "driven");
        assert_eq!(res.order, order);
        assert_eq!(res.dim, 3);
        let d = DrivenPortData::of(res).expect("DrivenPortData");
        assert_eq!(d.ports, vec!["P1", "P2"]);
        assert_eq!(d.freqs_hz.len(), 1);
        assert_eq!(d.z_matrix.len(), 1);
        assert_eq!(d.y_matrix.len(), 1);
        assert!(d.z_matrix[0].iter().flatten().all(|z| z[0].is_finite() && z[1].is_finite()));
        assert!(d.y_matrix[0].iter().flatten().all(|y| y[0].is_finite() && y[1].is_finite()));

        if order >= 3 {
            let hp = HpModalData::of(res).expect("hp_modes attached");
            assert_eq!(hp.space, HpFieldSpace::HCurl);
            assert_eq!(hp.order, order);
            assert_eq!(hp.n_comp, 1);
            assert_eq!(hp.solutions.len(), res.solutions.len());
            for fld in &res.solutions[0].fields {
                assert_eq!(fld.sample_order, Some(2), "p={order} field {} missing sample_order=2", fld.name);
            }
            let sigma_max = s2x2_sigma_max(&d.s_matrix[0]);
            let recip = s_reciprocity(&d.s_matrix[0]);
            let s11 = d.s_matrix[0][0][0];
            let s21 = d.s_matrix[0][1][0];
            let s11_mag = s11[0].hypot(s11[1]);
            let s21_mag = s21[0].hypot(s21[1]);
            let phase_err = wrap_phase_diff(s21[1].atan2(s21[0]), phase_exact);
            eprintln!(
                "WR-90 gate p={order} (ny={n_y}): |S11|={s11_mag:.3e}, |S21|={s21_mag:.8}, phase_err={phase_err:.3e}, sigma_max={sigma_max:.10}, recip={recip:.3e}"
            );
            assert!(s21_mag > 0.999, "p={order}: |S21|={s21_mag}");
            assert!(s11_mag < 1e-3, "p={order}: |S11|={s11_mag}");
            assert!(phase_err < 1e-5, "p={order}: phase_err={phase_err:.3e} rad");
            assert!(sigma_max <= 1.0 + 1e-8, "p={order}: passivity violated sigma_max={sigma_max}");
            assert!(recip < 1e-8, "p={order}: reciprocity violated recip={recip:.3e}");
        }
        (d.s_matrix[0][0][0], d.s_matrix[0][1][0])
    };

    let (_, s21_p2) = run(2, 0.004, 12);
    let (_, s21_p3) = run(3, 0.004, 8);
    let (_, s21_p4) = run(4, 0.006, 4);
    assert!(c_dist(s21_p3, s21_p2) < 5e-3, "p=3 vs p=2 S21 diff={:.3e}", c_dist(s21_p3, s21_p2));
    assert!(c_dist(s21_p4, s21_p2) < 5e-3, "p=4 vs p=2 S21 diff={:.3e}", c_dist(s21_p4, s21_p2));
}

#[test]
fn dielectric_waveguide_and_lumped_port_sweep_p3_p4_vs_p2() {
    // A. Dielectric-loaded WR-90 waveguide 2-port waveport sweep (3 frequencies)
    let a = 0.02286_f64;
    let b = 0.01016_f64;
    let l1 = 0.010_f64;
    let l_slab = 0.010_f64;
    let l_tot = 0.030_f64;

    let run_diel_wg = |order: u8, h_tet: f64| -> SMatrixSweep {
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "title": format!("Diel WG p{order}"), "dim": 3 }));
        call(&mut e, "add_box", json!({ "name": "wg", "min": [0.0, 0.0, 0.0], "max": [a, l_tot, b] }));
        call(&mut e, "add_box", json!({ "name": "slab_b", "min": [0.0, l1, 0.0], "max": [a, l1 + l_slab, b] }));
        call(
            &mut e,
            "add_overlay",
            json!({ "regions": [{ "name": "air", "input": "wg" }, { "name": "slab", "input": "slab_b" }] }),
        );
        call(&mut e, "set_mesh", json!({ "h": h_tet }));
        call(
            &mut e,
            "add_physics",
            json!({
                "physics": "ems",
                "study": "driven",
                "order": order,
                "study_params": {
                    "f_min": 8.5e9,
                    "f_max": 10.5e9,
                    "n_points": 3,
                    "solver": "direct",
                    "sweep_mode": "uniform"
                }
            }),
        );
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "slab", "material": { "eps_r": 2.25 } }));
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": "outer & plane(y = 0)", "kind": "waveport", "params": { "name": "P1", "mode": 1 } }),
        );
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": format!("outer & plane(y = {l_tot:e})"), "kind": "waveport", "params": { "name": "P2", "mode": 1 } }),
        );
        call(&mut e, "mesh_build", json!({}));
        call(&mut e, "solve_run", json!({ "physics": "ems", "wait": true }));
        let (res, _) = e.result("ems").expect("diel wg result");
        let d = DrivenPortData::of(res).expect("DrivenPortData");
        assert_eq!(d.freqs_hz.len(), 3);
        if order >= 3 {
            assert_eq!(HpModalData::of(res).expect("hp_modes").order, order);
            for (k, sk) in d.s_matrix.iter().enumerate() {
                let sm = s2x2_sigma_max(sk);
                let rc = s_reciprocity(sk);
                assert!(sm <= 1.0 + 1e-8, "diel wg p={order} k={k}: sigma_max={sm}");
                assert!(rc < 1e-8, "diel wg p={order} k={k}: recip={rc:.3e}");
            }
        }
        d.s_matrix.clone()
    };

    let s_wg2 = run_diel_wg(2, 0.005);
    let s_wg3 = run_diel_wg(3, 0.008);
    let s_wg4 = run_diel_wg(4, 0.009);
    for k in 0..3 {
        let d3 = c_dist(s_wg3[k][0][0], s_wg2[k][0][0]).max(c_dist(s_wg3[k][1][0], s_wg2[k][1][0]));
        let d4 = c_dist(s_wg4[k][0][0], s_wg2[k][0][0]).max(c_dist(s_wg4[k][1][0], s_wg2[k][1][0]));
        eprintln!("diel_wg k={k}: |S_p3 - S_p2|={d3:.3e}, |S_p4 - S_p2|={d4:.3e}");
        assert!(d3 < 1e-2, "diel_wg p=3 vs p=2 mismatch at k={k}: {d3:.3e}");
        assert!(d4 < 1e-2, "diel_wg p=4 vs p=2 mismatch at k={k}: {d4:.3e}");
    }

    // B. 2-port lumped_port parallel-plate TEM line sweep (PEC top/bottom, PMC sidewalls)
    let w = 0.010_f64;
    let h = 0.005_f64;
    let len = 0.020_f64;
    let z0 = ETA0 * h / w;

    let run_lp = |order: u8, n_y: usize, loss_im: f64| -> (SMatrixSweep, Option<f64>) {
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "title": format!("Lumped TEM p{order}"), "dim": 2 }));
        call(&mut e, "add_rect", json!({ "name": "line", "min": [0.0, 0.0], "max": [w, h] }));
        call(&mut e, "add_overlay", json!({ "regions": [{ "name": "air", "input": "line" }] }));
        call(&mut e, "set_mesh", json!({ "h": 0.005, "sweep": [{ "thickness": len, "n": n_y }], "sweep_axis": "Y" }));
        call(
            &mut e,
            "add_physics",
            json!({
                "physics": "ems",
                "study": "driven",
                "order": order,
                "study_params": {
                    "f_min": 6.0e9,
                    "f_max": 10.0e9,
                    "n_points": 3,
                    "solver": "direct",
                    "sweep_mode": "uniform"
                }
            }),
        );
        let mat = if loss_im > 0.0 { json!({ "eps_r": 1.0, "tan_delta": loss_im }) } else { json!({ "eps_r": 1.0 }) };
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "air", "material": mat }));
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": "outer & plane(x = 0)", "kind": "pmc", "params": {} }),
        );
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": format!("outer & plane(x = {w:e})"), "kind": "pmc", "params": {} }),
        );
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": "ymin", "kind": "lumped_port", "params": { "name": "LP1", "Z_0": z0, "direction": [0.0, 0.0, 1.0] } }),
        );
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": "ymax", "kind": "lumped_port", "params": { "name": "LP2", "Z_0": z0, "direction": [0.0, 0.0, 1.0] } }),
        );
        call(&mut e, "mesh_build", json!({}));
        call(&mut e, "solve_run", json!({ "physics": "ems", "wait": true }));
        let (res, _) = e.result("ems").expect("lumped_port result");
        let d = DrivenPortData::of(res).expect("DrivenPortData");
        for (k, sk) in d.s_matrix.iter().enumerate() {
            let sm = s2x2_sigma_max(sk);
            let rc = s_reciprocity(sk);
            assert!(sm <= 1.0 + 1e-8, "lp p={order} k={k}: sigma_max={sm}");
            assert!(rc < 1e-8, "lp p={order} k={k}: recip={rc:.3e}");
        }
        if order >= 3 {
            assert_eq!(HpModalData::of(res).expect("hp_modes").order, order);
        }
        (d.s_matrix.clone(), scalar_num(res, "P_loss (W)"))
    };

    let (s_lp2, _) = run_lp(2, 12, 0.0);
    let (s_lp3, _) = run_lp(3, 4, 0.0);
    let (s_lp4, _) = run_lp(4, 4, 0.0);
    let lp_freqs = [6.0e9_f64, 8.0e9_f64, 10.0e9_f64];
    for (k, &f_hz) in lp_freqs.iter().enumerate() {
        let d3 = c_dist(s_lp3[k][0][0], s_lp2[k][0][0]).max(c_dist(s_lp3[k][1][0], s_lp2[k][1][0]));
        let d4 = c_dist(s_lp4[k][0][0], s_lp2[k][0][0]).max(c_dist(s_lp4[k][1][0], s_lp2[k][1][0]));
        let d34 = c_dist(s_lp3[k][0][0], s_lp4[k][0][0]).max(c_dist(s_lp3[k][1][0], s_lp4[k][1][0]));
        let s21_4 = s_lp4[k][1][0];
        let s21_mag = s21_4[0].hypot(s21_4[1]);
        let phase_err_4 = wrap_phase_diff(s21_4[1].atan2(s21_4[0]), -(2.0 * PI * f_hz / C0) * len);
        eprintln!(
            "lumped_tem k={k}: |S21_p4|={s21_mag:.8}, phase_err_p4={phase_err_4:.3e}, |S_p3-S_p2|={d3:.3e}, |S_p4-S_p2|={d4:.3e}, |S_p3-S_p4|={d34:.3e}"
        );
        assert!(s21_mag > 0.999, "matched TEM line should transmit cleanly, got |S21|={s21_mag}");
        assert!(phase_err_4 < 1e-5, "lumped_port p=4 TEM phase err k={k}: {phase_err_4:.3e} rad");
        assert!(d3 < 2e-4, "lumped_port p=3 vs p=2 mismatch k={k}: {d3:.3e}");
        assert!(d4 < 2e-4, "lumped_port p=4 vs p=2 mismatch k={k}: {d4:.3e}");
        assert!(d34 < 1e-5, "lumped_port p=3 vs p=4 mismatch k={k}: {d34:.3e}");
    }
    let (s_loss, p_loss) = run_lp(3, 4, 0.05);
    let p_loss = p_loss.expect("P_loss (W) scalar for lossy sweep");
    assert!(p_loss.is_finite() && p_loss > 0.0, "expected positive P_loss, got {p_loss}");
    assert!(s2x2_sigma_max(&s_loss[1]) < 0.999, "lossy sweep should attenuate |S| below unity");
}

#[test]
fn radiation_abc_pml_scattering_and_unsupported_checks() {
    // A. Matched parallel-plate TEM line terminated with Silver-Muller radiation ABC
    let w = 0.010_f64;
    let h = 0.005_f64;
    let len = 0.015_f64;
    let z0 = ETA0 * h / w;
    let run_rad = |order: u8, n_y: usize| -> Vec<[f64; 2]> {
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "title": format!("Rad ABC p{order}"), "dim": 2 }));
        call(&mut e, "add_rect", json!({ "name": "line", "min": [0.0, 0.0], "max": [w, h] }));
        call(&mut e, "add_overlay", json!({ "regions": [{ "name": "air", "input": "line" }] }));
        call(&mut e, "set_mesh", json!({ "h": 0.005, "sweep": [{ "thickness": len, "n": n_y }], "sweep_axis": "Y" }));
        call(
            &mut e,
            "add_physics",
            json!({
                "physics": "ems",
                "study": "driven",
                "order": order,
                "study_params": { "f_min": 8.0e9, "f_max": 10.0e9, "n_points": 2, "solver": "direct", "sweep_mode": "uniform" }
            }),
        );
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": "outer & plane(x = 0)", "kind": "pmc", "params": {} }),
        );
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": format!("outer & plane(x = {w:e})"), "kind": "pmc", "params": {} }),
        );
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": "ymin", "kind": "lumped_port", "params": { "name": "LP1", "Z_0": z0, "direction": [0.0, 0.0, 1.0] } }),
        );
        call(&mut e, "add_condition", json!({ "physics": "ems", "on": "ymax", "kind": "radiation", "params": {} }));
        call(&mut e, "mesh_build", json!({}));
        call(&mut e, "solve_run", json!({ "physics": "ems", "wait": true }));
        let (res, _) = e.result("ems").expect("rad abc result");
        let d = DrivenPortData::of(res).expect("DrivenPortData");
        d.s_matrix.iter().map(|sk| sk[0][0]).collect()
    };
    let s_r2 = run_rad(2, 6);
    let s_r3 = run_rad(3, 3);
    for k in 0..2 {
        let r2m = s_r2[k][0].hypot(s_r2[k][1]);
        let r3m = s_r3[k][0].hypot(s_r3[k][1]);
        eprintln!("rad_abc k={k}: |S11_p2|={r2m:.3e}, |S11_p3|={r3m:.3e}, diff={:.3e}", c_dist(s_r3[k], s_r2[k]));
        assert!(r3m < 1e-4, "matched radiation ABC |S11| should vanish: {:?}", s_r3[k]);
        assert!(c_dist(s_r3[k], s_r2[k]) < 1e-4, "radiation ABC p=3 vs p=2 mismatch: {:.3e}", c_dist(s_r3[k], s_r2[k]));
    }

    // B. Curved lossy dielectric sphere with Cartesian PML + plane_wave scattered-field at p=3
    let mut e_sc = Engine::new();
    call(&mut e_sc, "project_new", json!({ "title": "Curved sphere PML scattering p3", "dim": 3 }));
    call(
        &mut e_sc,
        "add_box",
        json!({ "name": "air_box", "min": [-0.030, -0.030, -0.030], "max": [0.030, 0.030, 0.030] }),
    );
    call(&mut e_sc, "add_sphere", json!({ "name": "sph", "center": [0.0, 0.0, 0.0], "r": 0.015 }));
    call(
        &mut e_sc,
        "add_overlay",
        json!({ "regions": [{ "name": "air", "input": "air_box" }, { "name": "diel", "input": "sph" }] }),
    );
    call(&mut e_sc, "add_absorbing_layer", json!({ "name": "pml", "thickness": 0.015, "layers": 1 }));
    call(&mut e_sc, "add_size", json!({ "sel": "region(diel)", "h": 0.010 }));
    call(&mut e_sc, "set_mesh", json!({ "h": 0.025, "curved": true }));
    call(
        &mut e_sc,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "driven",
            "order": 3,
            "study_params": { "f_min": 5.0e9, "f_max": 5.0e9, "n_points": 1, "solver": "direct", "sweep_mode": "uniform" }
        }),
    );
    call(&mut e_sc, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
    call(
        &mut e_sc,
        "set_material",
        json!({ "physics": "ems", "region": "diel", "material": { "eps_r": 4.0, "tan_delta": 0.05 } }),
    );
    call(&mut e_sc, "add_pml_conditions", json!({ "physics": "ems", "strength": 2.0, "auto_scale": false }));
    call(
        &mut e_sc,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "diel",
            "kind": "plane_wave",
            "params": { "name": "inc", "direction": [0.0, 0.0, -1.0], "polarization": [1.0, 0.0, 0.0], "amplitude": 1.0 }
        }),
    );
    let built = call(&mut e_sc, "mesh_build", json!({}));
    assert!(built["mesh"]["report"]["curved"]["geom_order"].as_u64().unwrap_or(0) >= 2, "{built}");
    assert!(built["mesh"]["report"]["curved"]["cells"].as_u64().unwrap_or(0) > 0, "{built}");
    call(&mut e_sc, "solve_run", json!({ "physics": "ems", "wait": true }));
    let (res_sc, _) = e_sc.result("ems").expect("curved sphere scattering result");
    let hp_sc = HpModalData::of(res_sc).expect("hp_modes on scattering");
    assert_eq!(hp_sc.order, 3);
    assert_eq!(hp_sc.space, HpFieldSpace::HCurl);
    assert_eq!(res_sc.solutions[0].fields[0].sample_order, Some(2));
    let p_abs = scalar_num(res_sc, "inc: P_abs (W)").expect("inc: P_abs (W)");
    let p_ext = scalar_num(res_sc, "inc: P_ext (W)").expect("inc: P_ext (W)");
    let p_sca_pml = scalar_num(res_sc, "inc: P_sca_pml (W)").expect("inc: P_sca_pml (W)");
    eprintln!("Curved sphere PML p=3: P_abs={p_abs:.4e}, P_ext={p_ext:.4e}, P_sca_pml={p_sca_pml:.4e}");
    assert!(p_abs.is_finite() && p_abs > 0.0, "P_abs={p_abs}");
    assert!(p_ext.is_finite() && p_ext > p_abs, "P_ext={p_ext} <= P_abs={p_abs}");
    assert!(p_sca_pml.is_finite() && p_sca_pml > 0.0, "P_sca_pml={p_sca_pml}");
    let opt_thm_err = (p_abs + p_sca_pml - p_ext).abs() / p_ext;
    assert!(opt_thm_err < 1e-3, "optical theorem balance error {opt_thm_err:.3e} >= 1e-3");

    // C. Explicit unsupported feature rejections
    let assert_unsupported = |label: &str, err: nyx_physics::Error| {
        assert_eq!(err.code(), "unsupported", "{label}: expected unsupported, got ({}) {err}", err.code());
    };
    let make_box = |order: u8, study_params: Value| -> Engine {
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "title": format!("bad_driven_o{order}"), "dim": 3 }));
        call(&mut e, "add_box", json!({ "name": "box", "min": [0.0, 0.0, 0.0], "max": [0.02, 0.02, 0.01] }));
        call(&mut e, "add_overlay", json!({ "regions": [{ "name": "air", "input": "box" }] }));
        call(&mut e, "set_mesh", json!({ "h": 0.01 }));
        call(
            &mut e,
            "add_physics",
            json!({ "physics": "ems", "study": "driven", "order": order, "study_params": study_params }),
        );
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
        e
    };
    for bad_solver in ["ams_fgmres", "blr"] {
        let mut e_s = make_box(3, json!({ "f_min": 8.0e9, "f_max": 10.0e9, "n_points": 2, "solver": bad_solver }));
        call(&mut e_s, "mesh_build", json!({}));
        assert_unsupported(&format!("solver={bad_solver}"), e_s.call("solve_run", &json!({})).unwrap_err());
    }
    let mut e_o9 = make_box(9, json!({ "f_min": 8.0e9, "f_max": 10.0e9, "n_points": 2 }));
    call(&mut e_o9, "mesh_build", json!({}));
    assert_unsupported("order=9", e_o9.call("solve_run", &json!({})).unwrap_err());

    for (kind, params) in [
        ("surface_impedance", json!({ "R_s": 1.0e-3 })),
        ("sheet_2d", json!({ "model": "constant", "sigma_uu_re": 1.0e-3, "sigma_vv_re": 1.0e-3 })),
        ("lumped_jj", json!({ "name": "J1", "L_j": 10e-9, "direction": [0.0, 0.0, 1.0] })),
        ("lumped_element", json!({ "name": "R1", "r_ohm": 50.0, "direction": [0.0, 0.0, 1.0] })),
        ("diffraction_port", json!({ "name": "DP1" })),
        ("waveport", json!({ "name": "WP_int", "mode": 1, "interior": true, "direction": [0.0, 1.0, 0.0] })),
    ] {
        let mut e_bc = make_box(3, json!({ "f_min": 8.0e9, "f_max": 10.0e9, "n_points": 2 }));
        call(
            &mut e_bc,
            "add_condition",
            json!({ "physics": "ems", "on": "outer & plane(x = 0)", "kind": kind, "params": params }),
        );
        call(&mut e_bc, "mesh_build", json!({}));
        assert_unsupported(&format!("bc={kind}"), e_bc.call("solve_run", &json!({})).unwrap_err());
    }
    let mut s_fp = nyx_physics::ProblemSpec::new("ems", 3, "driven");
    s_fp.bcs.push(nyx_physics::BcSpec { on: "ymin".into(), kind: "floquet_port".into(), params: json!({}) });
    assert_unsupported("bc=floquet_port", nyx_ems::hp_cavity::check_ems_hp_spec(3, &s_fp).unwrap_err());
}
