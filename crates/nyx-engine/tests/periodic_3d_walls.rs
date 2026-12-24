// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! End-to-end 3D periodic surface-mesh matching tests with thin sheets crossing periodic walls (M3)
//! and interior 3D holes in photonic Bloch cells (PH10), without requiring manual `add_periodic`.

use nyx_engine::Engine;
use serde_json::{json, Value};

fn run(e: &mut Engine, cmd: &str, args: Value) -> Value {
    e.call(cmd, &args).unwrap_or_else(|err| panic!("{cmd}({args}) failed: {err}"))
}

fn solve_m3_cavity(case: &str, h_um: f64, wall: &str) -> Vec<f64> {
    let u = 1e-6;
    let (d, b, t) = (200.0 * u, 200.0 * u, 300.0 * u);
    let mut e = Engine::new();
    run(&mut e, "project_new", json!({ "dim": 3, "title": "m3_cell" }));
    if case != "no sheet" {
        run(&mut e, "add_rect", json!({ "name": "strip", "min": [-d / 2.0, 0.0], "max": [d / 2.0, 5.0 * u] }));
        run(&mut e, "add_sheet", json!({ "name": "s_strip", "input": "strip", "z": 0.0 }));
    }
    if case == "strip + ground" {
        run(&mut e, "add_rect", json!({ "name": "gnd", "min": [-d / 2.0, 11.0 * u], "max": [d / 2.0, b] }));
        run(&mut e, "add_sheet", json!({ "name": "s_gnd", "input": "gnd", "z": 0.0 }));
    }
    run(
        &mut e,
        "add_chip_stack",
        json!({ "bbox": [-d / 2.0, 0.0, d / 2.0, b], "t_sub": t, "h_vac_top": t, "h_vac_bot": 0.0 }),
    );
    run(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "cavity",
            "order": 1,
            "study_params": { "n_modes": 2, "f_search": 1.5e11, "f_min": 1e9 }
        }),
    );
    run(&mut e, "set_material", json!({ "physics": "ems", "region": "Si", "material": { "eps_r": 10.0 } }));
    run(&mut e, "set_material", json!({ "physics": "ems", "region": "VacTop", "material": { "eps_r": 1.0 } }));
    let sheets: &[&str] = match case {
        "strip only" => &["s_strip"],
        "strip + ground" => &["s_strip", "s_gnd"],
        _ => &[],
    };
    for &s in sheets {
        run(&mut e, "add_condition", json!({ "physics": "ems", "on": s, "kind": "pec" }));
    }
    for w in ["y = 0".to_string(), format!("y = {b:e}")] {
        run(&mut e, "add_condition", json!({ "physics": "ems", "on": format!("outer & plane({w})"), "kind": "pmc" }));
    }
    for z in [-t, t] {
        run(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": format!("outer & plane(z = {z:e})"), "kind": "pec" }),
        );
    }
    if wall == "periodic" {
        run(
            &mut e,
            "add_condition",
            json!({
                "physics": "ems",
                "on": format!("outer & plane(x = {:e})", -d / 2.0),
                "kind": "periodic",
                "params": {
                    "dest": format!("outer & plane(x = {:e})", d / 2.0),
                    "phase": std::f64::consts::FRAC_PI_2
                }
            }),
        );
    } else {
        run(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": format!("outer & plane(x = {:e})", -d / 2.0), "kind": "pmc" }),
        );
        run(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": format!("outer & plane(x = {:e})", d / 2.0), "kind": "pec" }),
        );
    }
    run(
        &mut e,
        "set_mesh",
        json!({
            "h": h_um * u,
            "gap_cells": 2.5,
            "z_coarsen": true,
            "max_cells": 3_000_000,
            "dz_min": 5.0 * u,
            "max_z_slabs": 24,
            "z_growth_ratio": 1.5
        }),
    );
    run(&mut e, "solve_run", json!({ "physics": "ems", "wait": true }));
    let info = run(&mut e, "result_info", json!({ "physics": "ems" }));
    let sols = info[0]["solutions"].as_array().expect("solutions array");
    assert_eq!(sols.len(), 2, "expected 2 cavity eigenmodes for {case} h={h_um} um ({wall})");
    sols.iter()
        .map(|s| {
            let v = &s["value"];
            v.as_f64().or_else(|| v[0].as_f64()).expect("finite mode frequency")
        })
        .collect()
}

#[test]
fn m3_periodic_sheet_walls_match_mirror_eigenfrequencies() {
    for (case, h_um, rel_tol) in [
        ("no sheet", 40.0, 1e-3),
        ("strip only", 40.0, 1.2e-2),
        ("strip only", 20.0, 2e-3),
        ("strip + ground", 40.0, 5e-3),
        ("strip + ground", 20.0, 2e-3),
    ] {
        let f_per = solve_m3_cavity(case, h_um, "periodic");
        let f_mir = solve_m3_cavity(case, h_um, "mirror");
        for i in 0..2 {
            let rel = (f_per[i] - f_mir[i]).abs() / f_mir[i];
            assert!(
                rel <= rel_tol,
                "M3 {case:?} h={h_um} um mode {i} mismatch: periodic={:.3} GHz vs mirror={:.3} GHz (rel={rel:.4e} > {rel_tol})",
                f_per[i] / 1e9,
                f_mir[i] / 1e9
            );
        }
    }
}

fn solve_ph10_bloch(square_hole: bool, h: f64, local_si_h: Option<f64>) -> Vec<f64> {
    let c0 = 299_792_458.0_f64;
    let (a, r, t, lam, xb, zb, w) = (0.33e-6, 0.10e-6, 0.22e-6, 1.55e-6, 1.0e-6, 1.0e-6, 0.70e-6);
    let mut e = Engine::new();
    run(&mut e, "project_new", json!({ "dim": 3, "h": h, "title": "ph10_nanobeam" }));
    run(&mut e, "add_box", json!({ "name": "air", "min": [0.0, 0.0, t / 2.0], "max": [xb, a, t + zb] }));
    run(&mut e, "add_box", json!({ "name": "beam", "min": [0.0, 0.0, t / 2.0], "max": [w / 2.0, a, t] }));
    if square_hole {
        let hs = r * std::f64::consts::PI.sqrt() / 2.0;
        run(
            &mut e,
            "add_box",
            json!({
                "name": "hole",
                "min": [0.0, a / 2.0 - hs, t / 2.0 - 0.01e-6],
                "max": [hs, a / 2.0 + hs, t + 0.01e-6]
            }),
        );
    } else {
        run(
            &mut e,
            "add_cylinder",
            json!({
                "name": "hole",
                "base": [0.0, a / 2.0, t / 2.0 - 0.01e-6],
                "axis": "Z",
                "r": r,
                "h": t / 2.0 + 0.02e-6
            }),
        );
    }
    run(&mut e, "add_difference", json!({ "name": "si", "a": "beam", "b": ["hole"] }));
    run(
        &mut e,
        "add_overlay",
        json!({
            "name": "regions",
            "regions": [{ "name": "Air", "input": "air" }, { "name": "Si", "input": "si" }]
        }),
    );
    if let Some(hs) = local_si_h {
        run(&mut e, "add_size", json!({ "sel": "region(Si)", "h": hs }));
    }
    run(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "bloch",
            "order": 2,
            "study_params": { "freq": c0 / lam, "n_target": lam / (2.0 * a), "n_modes": 4 }
        }),
    );
    run(&mut e, "set_material", json!({ "physics": "ems", "region": "Si", "material": { "eps_r": 12.08 } }));
    run(&mut e, "set_material", json!({ "physics": "ems", "region": "Air", "material": { "eps_r": 1.0 } }));
    run(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": "extreme(-y)", "kind": "periodic", "params": { "dest": "extreme(+y)" } }),
    );
    run(&mut e, "add_condition", json!({ "physics": "ems", "on": "extreme(-x)", "kind": "pec" }));
    run(&mut e, "add_condition", json!({ "physics": "ems", "on": "extreme(-z)", "kind": "pmc" }));

    let res = run(&mut e, "solve_run", json!({ "physics": "ems", "wait": true }));
    let sc = res["results"][0]["scalars"].as_array().expect("bloch scalars");
    (1..=4)
        .map(|i| {
            let key = format!("n_B re {i}");
            sc.iter()
                .find(|p| p[0] == json!(key))
                .and_then(|p| p[1].as_f64())
                .unwrap_or_else(|| panic!("missing scalar {key}"))
        })
        .collect()
}

#[test]
fn ph10_bloch_periodic_with_round_and_square_holes() {
    let nb_round_local = solve_ph10_bloch(false, 0.08e-6, Some(0.04e-6));
    let nb_square_uniform = solve_ph10_bloch(true, 0.08e-6, None);
    for nb in [&nb_round_local, &nb_square_uniform] {
        assert_eq!(nb.len(), 4);
        // Zone-edge Bragg pair near `n_target = 1.55 / (2 * 0.33) = 2.34848`.
        assert!((nb[0] - 2.3485).abs() < 0.02, "unexpected Bloch index n_B[0]={}", nb[0]);
        assert!((nb[1] - 2.3485).abs() < 0.02, "unexpected Bloch index n_B[1]={}", nb[1]);
    }
}
