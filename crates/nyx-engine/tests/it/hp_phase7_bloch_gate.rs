// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 7.3 arbitrary-order (`p = 3..=8`) 3D electromagnetic Floquet-Bloch (`ems::bloch`) gate tests.

use nyx_engine::Engine;
use nyx_physics::{HpFieldSpace, HpModalData, Scalar, SolveResult};
use serde_json::{json, Value};

/// Exact SI speed of light in vacuum (m/s).
const C0: f64 = 299_792_458.0;

fn call(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("command `{name}` failed: {err}"))
}

fn scalar_num(res: &SolveResult, name: &str) -> Option<f64> {
    res.scalars.iter().find(|(n, _)| n == name).and_then(|(_, v)| match v {
        Scalar::Num(x) => Some(*x),
        Scalar::Text(_) => None,
    })
}

#[test]
fn pec_waveguide_te10_bloch_p3_p4_exact() {
    let a = 0.02286_f64;
    let b = 0.01016_f64;
    let ly = 0.010_f64;
    let freq = 10.0e9_f64;
    let eps_r = 2.25_f64;
    let nb_exact = (eps_r - (C0 / (2.0 * a * freq)).powi(2)).sqrt();
    let ng_exact = eps_r / nb_exact;

    for order in [3u8, 4u8] {
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "title": format!("WR90 Bloch TE10 p{order}"), "dim": 2 }));
        call(&mut e, "add_rect", json!({ "name": "wg", "min": [0.0, 0.0], "max": [a, b] }));
        call(&mut e, "add_overlay", json!({ "regions": [{ "name": "diel", "input": "wg" }] }));
        call(
            &mut e,
            "set_mesh",
            json!({
                "h": 0.004,
                "sweep": [{ "thickness": ly, "n": 1 }]
            }),
        );
        call(
            &mut e,
            "add_physics",
            json!({
                "physics": "ems",
                "study": "bloch",
                "order": order,
                "study_params": {
                    "freq": freq,
                    "n_target": nb_exact * 0.99,
                    "n_modes": 1,
                    "brillouin_zone": 1
                }
            }),
        );
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "diel", "material": { "eps_r": eps_r } }));
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": "ymin", "kind": "periodic", "params": { "dest": "ymax", "phase": 0.0 } }),
        );
        call(&mut e, "mesh_build", json!({}));
        call(&mut e, "solve_run", json!({ "physics": "ems", "wait": true }));

        let (res, _) = e.result("ems").expect("ems bloch result");
        assert_eq!(res.study, "bloch");
        assert_eq!(res.order, order);
        assert_eq!(res.dim, 3);
        let hp = HpModalData::of(res).expect("hp_modes attached");
        assert_eq!(hp.space, HpFieldSpace::HCurl);
        assert_eq!(hp.order, order);
        assert_eq!(hp.n_comp, 1);
        assert!(!hp.vkey.is_empty());
        assert_eq!(hp.solutions.len(), 1);
        assert_eq!(res.solutions.len(), 1);
        for f in &res.solutions[0].fields {
            assert_eq!(f.sample_order, Some(2), "p={order} field {} missing sample_order=2", f.name);
        }
        assert!(res.solutions[0].cell_fields.len() >= 6, "expected Ex..Ez and Hx..Hz cell fields");

        let nb_re = scalar_num(res, "n_B re 1").expect("n_B re 1");
        let nb_im = scalar_num(res, "n_B im 1").expect("n_B im 1");
        let ng = scalar_num(res, "n_g 1").expect("n_g 1");
        let ez_share = scalar_num(res, "Ez share 1").expect("Ez share 1");
        let nb_err = (nb_re - nb_exact).abs() / nb_exact;
        let ng_err = (ng - ng_exact).abs() / ng_exact;
        eprintln!(
            "WR90 TE10 Bloch p={order}: dofs={}, n_B={nb_re:.12} (err={nb_err:.3e}), im={nb_im:.3e}, n_g={ng:.12} (err={ng_err:.3e}), Ez={ez_share:.8}",
            res.dofs
        );
        assert!(nb_err < 1e-8, "p={order} n_B rel err {nb_err:.3e} >= 1e-8");
        assert!(nb_im.abs() < 1e-9, "p={order} lossless mode has nonzero im={nb_im:.3e}");
        assert!(ng_err < 1e-8, "p={order} n_g rel err {ng_err:.3e} >= 1e-8");
        assert!(ez_share > 0.999_999, "p={order} expected TE10 Ez share ~1, got {ez_share}");
    }
}

#[test]
fn dielectric_and_curved_fiber_bloch_p3_p4_vs_p2() {
    let lambda0 = 1.55e-6_f64;
    let freq = C0 / lambda0;
    let pitch = 0.24e-6_f64;

    // A. Quarter-symmetry Si/SiO2 rectangular waveguide Bloch cell (PEC on x=0, PMC on z=0 for quasi-TE0).
    let solve_rect = |order: u8, h_clad: f64, h_core: f64| -> (f64, f64, f64, f64) {
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "title": format!("Si rib Bloch p{order}"), "dim": 2 }));
        call(&mut e, "add_rect", json!({ "name": "clad", "min": [0.0, 0.0], "max": [0.95e-6, 0.75e-6] }));
        call(&mut e, "add_rect", json!({ "name": "core", "min": [0.0, 0.0], "max": [0.225e-6, 0.11e-6] }));
        call(
            &mut e,
            "add_overlay",
            json!({
                "regions": [
                    { "name": "sio2", "input": "clad" },
                    { "name": "si", "input": "core" }
                ]
            }),
        );
        call(&mut e, "add_size", json!({ "sel": "region(si)", "h": h_core }));
        call(&mut e, "set_mesh", json!({ "h": h_clad, "sweep": [{ "thickness": pitch, "n": 1 }] }));
        call(
            &mut e,
            "add_physics",
            json!({
                "physics": "ems",
                "study": "bloch",
                "order": order,
                "study_params": { "freq": freq, "n_target": 2.38, "n_modes": 1, "brillouin_zone": 1 }
            }),
        );
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "sio2", "material": { "eps_r": 2.085136 } }));
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "si", "material": { "eps_r": 12.08 } }));
        // Quarter symmetry of quasi-TE0: Ex even & Ez odd => x=0 is PEC (default), z=0 is PMC.
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": "outer & plane(z = 0)", "kind": "pmc", "params": {} }),
        );
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": "ymin", "kind": "periodic", "params": { "dest": "ymax", "phase": 0.0 } }),
        );
        call(&mut e, "mesh_build", json!({}));
        call(&mut e, "solve_run", json!({ "physics": "ems", "wait": true }));
        let (res, _) = e.result("ems").expect("ems rect bloch result");
        let model = e.model().expect("model");
        let core_label = model.labels().domains.iter().find(|d| d.name == "si").expect("si domain").id;
        let nb = scalar_num(res, "n_B re 1").unwrap();
        let ng = scalar_num(res, "n_g 1").unwrap();
        let sh_core = scalar_num(res, "share in si 1")
            .or_else(|| scalar_num(res, &format!("share in domain {core_label} 1")))
            .expect("share in si 1");
        let ex_sh = scalar_num(res, "Ex share 1").unwrap();
        let ey_sh = scalar_num(res, "Ey share 1").unwrap();
        let ez_sh = scalar_num(res, "Ez share 1").unwrap();
        assert!(((ex_sh + ey_sh + ez_sh) - 1.0).abs() < 1e-10, "component shares must sum to 1");
        if order >= 3 {
            let hp = HpModalData::of(res).expect("hp_modes attached");
            assert_eq!(hp.space, HpFieldSpace::HCurl);
            assert_eq!(hp.order, order);
        }
        (nb, ng, sh_core, ex_sh)
    };

    let (nb2_ref, ng2_ref, sh2_ref, _) = solve_rect(2, 0.14e-6, 0.055e-6);
    let (nb3, ng3, sh3, ex3) = solve_rect(3, 0.22e-6, 0.09e-6);
    let (nb4, ng4, sh4, ex4) = solve_rect(4, 0.22e-6, 0.09e-6);
    let err3 = (nb3 - nb2_ref).abs() / nb2_ref;
    let err4 = (nb4 - nb2_ref).abs() / nb2_ref;
    let ng_diff4 = (ng4 - ng2_ref).abs() / ng2_ref;
    eprintln!(
        "Si/SiO2 Bloch: p2_ref n_B={nb2_ref:.8} n_g={ng2_ref:.6} core={sh2_ref:.4} | \
         p3 n_B={nb3:.8} (diff={err3:.3e}) n_g={ng3:.6} core={sh3:.4} Ex={ex3:.4} | \
         p4 n_B={nb4:.8} (diff={err4:.3e}) n_g={ng4:.6} (diff={ng_diff4:.3e}) core={sh4:.4} Ex={ex4:.4}"
    );
    assert!(nb4 > 1.5 && nb4 < 3.48 && ng4 > nb4 && sh4 > 0.65 && ex4 > 0.5);
    assert!(err3 < 5e-3 && err4 < 3e-3, "p=3,4 should closely match refined p=2: err3={err3:.3e}, err4={err4:.3e}");
    assert!(ng_diff4 < 1e-2, "p=4 n_g should match refined p=2: diff={ng_diff4:.3e}");

    // B. Curved circular Si fiber Bloch unit cell (geom_order == order) with p = 2, 3, 4.
    // Use n=3 axial layers so h_y <= h_core/2, avoiding the first-kind Nedelec y-bubble spurious
    // branch that appears when h_y > h_perp at large n_target / n_clad.
    let solve_fiber = |order: u8| -> (f64, f64, f64) {
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "title": format!("Curved Si fiber Bloch p{order}"), "dim": 2 }));
        call(&mut e, "add_circle", json!({ "name": "clad_c", "center": [0.0, 0.0], "r": 0.90e-6 }));
        call(&mut e, "add_circle", json!({ "name": "core_c", "center": [0.0, 0.0], "r": 0.25e-6 }));
        call(
            &mut e,
            "add_overlay",
            json!({
                "regions": [
                    { "name": "sio2", "input": "clad_c" },
                    { "name": "si", "input": "core_c" }
                ]
            }),
        );
        call(&mut e, "add_size", json!({ "sel": "region(si)", "h": 0.14e-6 }));
        call(
            &mut e,
            "set_mesh",
            json!({
                "h": 0.30e-6,
                "curved": true,
                "sweep": [{ "thickness": 0.20e-6, "n": 3 }]
            }),
        );
        call(
            &mut e,
            "add_physics",
            json!({
                "physics": "ems",
                "study": "bloch",
                "order": order,
                "study_params": { "freq": freq, "n_target": 2.80, "n_modes": 1, "brillouin_zone": 1 }
            }),
        );
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "sio2", "material": { "eps_r": 2.085136 } }));
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "si", "material": { "eps_r": 12.08 } }));
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": "ymin", "kind": "periodic", "params": { "dest": "ymax", "phase": 0.0 } }),
        );
        let built = call(&mut e, "mesh_build", json!({}));
        assert!(
            built["mesh"]["report"]["curved"]["cells"].as_u64().unwrap_or(0) > 0,
            "expected curved cells for fiber p={order}: {built}"
        );
        if order >= 3 {
            assert_eq!(built["mesh"]["report"]["curved"]["geom_order"], json!(order), "{built}");
        }
        call(&mut e, "solve_run", json!({ "physics": "ems", "wait": true }));
        let (res, _) = e.result("ems").expect("ems fiber bloch result");
        let model = e.model().expect("model");
        let core_label = model.labels().domains.iter().find(|d| d.name == "si").expect("si domain").id;
        if order >= 3 {
            let hp = HpModalData::of(res).expect("hp_modes attached");
            assert_eq!(hp.space, HpFieldSpace::HCurl);
            assert_eq!(hp.order, order);
        }
        (
            scalar_num(res, "n_B re 1").unwrap(),
            scalar_num(res, "n_g 1").unwrap(),
            scalar_num(res, "share in si 1")
                .or_else(|| scalar_num(res, &format!("share in domain {core_label} 1")))
                .expect("share in si 1"),
        )
    };

    let (fb2, fg2, fs2) = solve_fiber(2);
    let (fb3, fg3, fs3) = solve_fiber(3);
    let (fb4, fg4, fs4) = solve_fiber(4);
    let ferr3 = (fb3 - fb2).abs() / fb2;
    let ferr4 = (fb4 - fb2).abs() / fb2;
    eprintln!(
        "Curved Si fiber Bloch: p2 n_B={fb2:.8} n_g={fg2:.6} core={fs2:.4} | \
         p3 n_B={fb3:.8} (diff={ferr3:.3e}) n_g={fg3:.6} core={fs3:.4} | \
         p4 n_B={fb4:.8} (diff={ferr4:.3e}) n_g={fg4:.6} core={fs4:.4}"
    );
    assert!(fb4 > 2.0 && fb4 < 3.48 && fg4 > fb4 && fs4 > 0.75);
    assert!(ferr3 < 5e-2 && ferr4 < 5e-2, "curved fiber p=3,4 should agree with p=2: {ferr3:.3e}, {ferr4:.3e}");
    assert!((fb4 - fb3).abs() / fb4 < 5e-3, "curved fiber p=3 vs p=4 mismatch: {fb3} vs {fb4}");

    // C. Hybrid Prism+Hex circular Si fiber Bloch unit cell with outward cylindrical PML annulus around y.
    // Request 4 modes and select the core-guided HE11 mode (share_core > 0.75), matching the cavity PML gate.
    let solve_fiber_pml = |order: u8| -> (f64, f64, f64, f64) {
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "title": format!("Curved Si fiber PML Bloch p{order}"), "dim": 2 }));
        call(&mut e, "add_circle", json!({ "name": "clad_c", "center": [0.0, 0.0], "r": 0.85e-6 }));
        call(&mut e, "add_circle", json!({ "name": "core_c", "center": [0.0, 0.0], "r": 0.25e-6 }));
        call(
            &mut e,
            "add_overlay",
            json!({
                "regions": [
                    { "name": "sio2", "input": "clad_c" },
                    { "name": "si", "input": "core_c" }
                ]
            }),
        );
        call(
            &mut e,
            "add_absorbing_layer",
            json!({
                "name": "pml",
                "coord": "Cylindrical",
                "thickness": 0.40e-6,
                "layers": 2.0,
                "grading": 2.0,
                "layer_grading": 1.0
            }),
        );
        call(&mut e, "add_size", json!({ "sel": "region(si)", "h": 0.14e-6 }));
        call(
            &mut e,
            "set_mesh",
            json!({
                "h": 0.30e-6,
                "curved": true,
                "sweep": [{ "thickness": 0.20e-6, "n": 3 }]
            }),
        );
        call(
            &mut e,
            "add_physics",
            json!({
                "physics": "ems",
                "study": "bloch",
                "order": order,
                "study_params": { "freq": freq, "n_target": 2.80, "n_modes": 4, "brillouin_zone": 1 }
            }),
        );
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "sio2*", "material": { "eps_r": 2.085136 } }));
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "si", "material": { "eps_r": 12.08 } }));
        call(&mut e, "add_pml_conditions", json!({ "physics": "ems", "auto_scale": true }));
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": "ymin", "kind": "periodic", "params": { "dest": "ymax", "phase": 0.0 } }),
        );
        call(&mut e, "mesh_build", json!({}));
        call(&mut e, "solve_run", json!({ "physics": "ems", "wait": true }));
        let (res, _) = e.result("ems").expect("ems fiber pml bloch result");
        let model = e.model().expect("model");
        let core_label = model.labels().domains.iter().find(|d| d.name == "si").expect("si domain").id;
        for j in 0..res.solutions.len() {
            let nb = scalar_num(res, &format!("n_B re {}", j + 1)).unwrap();
            let ng = scalar_num(res, &format!("n_g {}", j + 1)).unwrap();
            let sh = scalar_num(res, &format!("share in si {}", j + 1))
                .or_else(|| scalar_num(res, &format!("share in domain {core_label} {}", j + 1)))
                .expect("share in si");
            let lf = scalar_num(res, &format!("layer fraction {}", j + 1)).unwrap();
            if sh > 0.75 && lf < 0.05 {
                return (nb, ng, sh, lf);
            }
        }
        panic!("no core-guided HE11 mode found in fiber PML Bloch p={order}");
    };

    let (pb2, pg2, ps2, plf2) = solve_fiber_pml(2);
    let (pb3, pg3, ps3, plf3) = solve_fiber_pml(3);
    let perr3 = (pb3 - pb2).abs() / pb2;
    eprintln!(
        "Curved Si fiber PML Bloch: p2 n_B={pb2:.8} n_g={pg2:.6} core={ps2:.4} lf={plf2:.4e} | \
         p3 n_B={pb3:.8} (diff={perr3:.3e}) n_g={pg3:.6} core={ps3:.4} lf={plf3:.4e}"
    );
    assert!(pb3 > 2.0 && pb3 < 3.48 && pg3 > pb3 && ps3 > 0.90 && plf3 < 1e-3);
    assert!(perr3 < 1e-2, "fiber PML p=3 vs p=2 mismatch: {perr3:.3e}");
}

#[test]
fn ems_hp_bloch_unsupported_requests_rejected_cleanly() {
    let assert_unsupported = |label: &str, err: nyx_physics::Error| {
        assert_eq!(err.code(), "unsupported", "{label}: expected unsupported error, got ({}) {err}", err.code());
    };

    let make_bloch_ems = |study: &str, order: u8, study_params: Value| -> Engine {
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "title": format!("bad_{study}_o{order}"), "dim": 2 }));
        call(&mut e, "add_rect", json!({ "name": "box", "min": [0.0, 0.0], "max": [0.02, 0.01] }));
        call(&mut e, "add_overlay", json!({ "regions": [{ "name": "air", "input": "box" }] }));
        call(&mut e, "set_mesh", json!({ "h": 0.01, "sweep": [{ "thickness": 0.01, "n": 1 }] }));
        call(
            &mut e,
            "add_physics",
            json!({ "physics": "ems", "study": study, "order": order, "study_params": study_params }),
        );
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
        if study == "bloch" {
            call(
                &mut e,
                "add_condition",
                json!({ "physics": "ems", "on": "ymin", "kind": "periodic", "params": { "dest": "ymax", "phase": 0.0 } }),
            );
        }
        e
    };

    let mut e_bands = make_bloch_ems("bloch_bands", 4, json!({ "n_modes": 2 }));
    call(&mut e_bands, "mesh_build", json!({}));
    assert_unsupported("bloch_bands order=4", e_bands.call("solve_run", &json!({})).unwrap_err());

    let mut e_ibc = make_bloch_ems("bloch", 4, json!({ "freq": 10.0e9, "n_target": 0.8, "n_modes": 1 }));
    call(
        &mut e_ibc,
        "add_condition",
        json!({ "physics": "ems", "on": "outer & plane(x = 0)", "kind": "surface_impedance", "params": { "R_s": 1.0e-3 } }),
    );
    call(&mut e_ibc, "mesh_build", json!({}));
    assert_unsupported("bloch order=4 surface_impedance", e_ibc.call("solve_run", &json!({})).unwrap_err());

    let mut e_o9 = make_bloch_ems("bloch", 9, json!({ "freq": 10.0e9, "n_target": 0.8, "n_modes": 1 }));
    call(&mut e_o9, "mesh_build", json!({}));
    assert_unsupported("bloch order=9", e_o9.call("solve_run", &json!({})).unwrap_err());
}
