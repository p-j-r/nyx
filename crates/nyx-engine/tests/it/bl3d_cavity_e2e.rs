// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Milestone 8 Part 8B end-to-end tests:
//! - 3D RF cavity `ems` eigenfrequency + skin-depth BL prisms (`add_size` & `set_mesh`) + `wall_loss` /
//!   `cavity_metrics` Q-factor, `MeshReport::{metric_dihedrals, bl_clamped_fraction}`, and `project_script` round-trip
//! - Filleted 3D curved (`curved: true`) BL cavity verifying `CurvedSummary::min_scaled_jacobian > 0.10`

use nyx_engine::Engine;
use serde_json::{json, Value};

const C0: f64 = 299_792_458.0;

fn cmd(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("{name}({args}) failed: {err}"))
}

#[test]
fn ems_3d_rf_cavity_skin_depth_bl_prisms_q_factor_and_project_script() {
    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "dim": 3, "title": "CavityBL" }));

    let (lx, ly, lz) = (0.04_f64, 0.03_f64, 0.02_f64);
    cmd(&mut e, "add_box", json!({ "name": "cav", "min": [0.0, 0.0, 0.0], "max": [lx, ly, lz] }));
    cmd(
        &mut e,
        "add_overlay",
        json!({
            "name": "ol",
            "regions": [{ "name": "cavity", "input": "cav", "kind": "Material" }]
        }),
    );
    cmd(
        &mut e,
        "add_size",
        json!({
            "name": "bl_skin",
            "sel": "outer",
            "boundary_layers": 3,
            "first_layer": 3.0e-5,
            "growth_ratio": 1.4
        }),
    );
    cmd(&mut e, "set_mesh", json!({ "h": 0.008, "curved": false }));

    let mrep = cmd(&mut e, "mesh_build", json!({}));
    let rep = &mrep["mesh"]["report"];
    let counts = &rep["element_counts"];
    assert!(counts["prism"].as_u64().unwrap_or(0) > 0, "expected BL prism elements: {mrep}");
    assert!(counts["tet"].as_u64().unwrap_or(0) > 0);
    assert_eq!(rep["bl_clamped_fraction"], json!(0.0));
    assert_eq!(rep["metric_dihedrals"]["sliver_count"], json!(0));

    // Solve 3D RF cavity TE110 eigenmode + wall_loss + cavity_metrics
    cmd(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "cavity",
            "order": 2,
            "study_params": { "f_search": 6.2e9, "n_modes": 1 }
        }),
    );
    cmd(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "cavity", "material": { "eps_r": 1.0, "mu_r": 1.0 } }),
    );
    cmd(&mut e, "solve_run", json!({ "physics": "ems" }));

    let (ems_res, stale) = e.result("ems").unwrap();
    assert!(!stale);
    let f_te110 = 0.5 * C0 * ((1.0 / lx).powi(2) + (1.0 / ly).powi(2)).sqrt();
    let got_f = ems_res.solutions[0].value.expect("cavity mode frequency");
    assert!(
        (got_f - f_te110).abs() / f_te110 < 0.01,
        "expected TE110 near {f_te110:.4e} Hz on Tet+Prism BL mesh, got {got_f:.4e}"
    );

    let wl =
        cmd(&mut e, "analyse", json!({ "physics": "ems", "analysis": "wall_loss", "params": { "r_s_ohm": 0.02 } }));
    assert!(wl["p_total_w"].as_f64().is_some_and(|v| v > 0.0 && v.is_finite()), "{wl}");
    assert!(wl["q_c"].as_f64().is_some_and(|v| v > 100.0 && v.is_finite()), "{wl}");

    let cmet = cmd(
        &mut e,
        "analyse",
        json!({ "physics": "ems", "analysis": "cavity_metrics", "params": { "r_s_ohm": 0.02, "beta": 1.0 } }),
    );
    assert!(cmet["g_ohm"].as_f64().is_some_and(|v| v > 0.0 && v.is_finite()), "{cmet}");
    assert!((cmet["cavity_volume_m3"].as_f64().unwrap() - lx * ly * lz).abs() < 1e-8, "{cmet}");

    // Also test global BL settings in `set_mesh` and `project_script` round-trip
    cmd(&mut e, "set_mesh", json!({ "boundary_layers": 2, "first_layer": 5.0e-5, "growth_ratio": 1.3 }));
    let scr = cmd(&mut e, "project_script", json!({ "form": "commands" }));
    let script_txt = scr["script"].as_str().expect("script string");
    assert!(script_txt.contains("boundary_layers"), "{script_txt}");
    assert!(script_txt.contains("first_layer"), "{script_txt}");
    assert!(script_txt.contains("growth_ratio"), "{script_txt}");
}

#[test]
fn filleted_3d_curved_bl_cavity_min_scaled_jacobian_above_threshold() {
    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "dim": 3, "title": "FilletedCavityBL" }));
    cmd(&mut e, "add_box", json!({ "name": "cav", "min": [0.0, 0.0, 0.0], "max": [0.04, 0.03, 0.02] }));
    cmd(
        &mut e,
        "add_fillet3d",
        json!({
            "name": "fil",
            "target": "cav",
            "edges": "creases(outer) - (creases(extreme(+z)) | creases(extreme(-z)))",
            "radius": 0.004
        }),
    );
    cmd(
        &mut e,
        "add_overlay",
        json!({
            "name": "ol",
            "regions": [{ "name": "cavity", "input": "fil", "kind": "Material" }]
        }),
    );
    cmd(
        &mut e,
        "set_mesh",
        json!({
            "h": 0.004,
            "adapt_scale": 1.0,
            "max_dev": 2.5e-4,
            "curved": true,
            "boundary_layers": 3,
            "first_layer": 1.5e-4,
            "growth_ratio": 1.3
        }),
    );
    let build = cmd(&mut e, "mesh_build", json!({}));
    let info = &build["mesh"]["report"];
    assert!(info["element_counts"]["prism"].as_u64().unwrap_or(0) > 0, "{info}");
    assert!(info["element_counts"]["tet"].as_u64().unwrap_or(0) > 0, "{info}");
    assert_eq!(info["metric_dihedrals"]["sliver_count"], json!(0), "{info}");
    assert!(info["curved"]["edges"].as_u64().unwrap_or(0) > 0, "expected curved edges: {info}");
    let min_j = info["curved"]["min_scaled_jacobian"].as_f64().expect("min_scaled_jacobian");
    assert!(min_j > 0.10, "expected curved P2 untangling min_scaled_jacobian > 0.10, got {min_j}: {info}");
}
