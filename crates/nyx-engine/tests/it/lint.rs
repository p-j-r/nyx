// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Integration tests for unified geometry & physics linting (`lint.rs`), `geometry_clearance`, `geometry_probe`,
//! zero-token clean omission, `figure(focus="lint")` camera zoom + marker rendering, and example false-positive checks.

use nyx_engine::Engine;
use serde_json::{json, Value};
use std::path::PathBuf;

fn temp_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("nyx_lint_it_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn find_code<'a>(reply: &'a Value, code: &str) -> Option<&'a Value> {
    reply
        .get("lint")
        .and_then(|l| l.get("findings"))
        .and_then(Value::as_array)?
        .iter()
        .find(|f| f.get("code").and_then(Value::as_str) == Some(code))
}

#[test]
fn healthy_project_omits_lint_and_critique_across_check_names_mesh() {
    let mut e = Engine::new();
    e.call("project_new", &json!({ "dim": 2, "h": 0.05e-6 })).unwrap();
    e.call("add_rect", &json!({ "name": "core", "min": [-0.25e-6, -0.11e-6], "max": [0.25e-6, 0.11e-6] })).unwrap();
    e.call("add_rect", &json!({ "name": "box", "min": [-2e-6, -2e-6], "max": [2e-6, 2e-6] })).unwrap();
    e.call(
        "add_overlay",
        &json!({ "regions": [
        { "name": "air", "input": "box" },
        { "name": "core", "input": "core" }
    ] }),
    )
    .unwrap();
    e.call(
        "add_physics",
        &json!({ "physics": "ems", "study": "modes", "study_params": { "freq": 299792458.0 / 1.55e-6 }, "order": 1 }),
    )
    .unwrap();
    e.call("set_material", &json!({ "physics": "ems", "region": "core", "material": "silicon" })).unwrap();
    e.call("set_material", &json!({ "physics": "ems", "region": "air", "material": "air" })).unwrap();
    e.call("add_condition", &json!({ "physics": "ems", "on": "outer", "kind": "pec" })).unwrap();

    let names = e.call("geometry_names", &json!({})).unwrap();
    assert!(names.get("lint").is_none(), "clean geometry_names must omit 'lint': {names}");
    assert!(names.get("critique").is_none(), "clean geometry_names must omit 'critique': {names}");

    let chk = e.call("check_project", &json!({})).unwrap();
    assert!(chk.get("lint").is_none(), "clean check_project must omit 'lint': {chk}");
    assert!(chk.get("critique").is_none(), "clean check_project must omit 'critique': {chk}");

    let mesh = e.call("mesh_build", &json!({})).unwrap();
    assert!(mesh.get("lint").is_none(), "clean mesh_build must omit 'lint': {mesh}");
    assert!(mesh.get("critique").is_none(), "clean mesh_build must omit 'critique': {mesh}");
}

#[test]
fn physics_lint_detects_empty_bc_overlap_unassigned_non_planar_pml_and_lambda_h() {
    // 1. PORT_OR_BC_EMPTY + BC_OVERLAP + UNASSIGNED_REGION + LAMBDA_PER_H
    let mut e = Engine::new();
    e.call("project_new", &json!({ "dim": 2, "h": 0.4e-6 })).unwrap();
    e.call("add_rect", &json!({ "name": "core", "min": [-0.3e-6, -0.3e-6], "max": [0.3e-6, 0.3e-6] })).unwrap();
    e.call("add_rect", &json!({ "name": "clad", "min": [-2e-6, -2e-6], "max": [2e-6, 2e-6] })).unwrap();
    e.call(
        "add_overlay",
        &json!({ "regions": [
        { "name": "clad", "input": "clad" },
        { "name": "core", "input": "core" }
    ] }),
    )
    .unwrap();
    e.call(
        "add_physics",
        &json!({ "physics": "ems", "study": "modes", "study_params": { "freq": 299792458.0 / 1.55e-6 }, "order": 1 }),
    )
    .unwrap();
    // Partial assignment: assign core only, omit clad -> UNASSIGNED_REGION
    e.call("set_material", &json!({ "physics": "ems", "region": "core", "material": { "eps_r": 12.25 } })).unwrap();
    // Overlapping PEC + waveport on identical boundary ("outer & plane(x = 2e-6)")
    e.call("add_condition", &json!({ "physics": "ems", "on": "outer & plane(x = 2e-6)", "kind": "pec" })).unwrap();
    e.call(
        "add_condition",
        &json!({ "physics": "ems", "on": "outer & plane(x = 2e-6)", "kind": "waveport", "params": { "name": "p1" } }),
    )
    .unwrap();

    let chk = e.call("check_project", &json!({})).unwrap();
    assert!(find_code(&chk, "BC_OVERLAP").is_some(), "{chk}");
    assert!(find_code(&chk, "UNASSIGNED_REGION").is_some(), "{chk}");
    assert!(find_code(&chk, "LAMBDA_PER_H").is_some(), "{chk}");
    assert!(chk.get("critique").and_then(Value::as_str).is_some(), "{chk}");

    // PORT_OR_BC_EMPTY direct physics_lint verification on a selector resolving to 0 boundaries
    let pj_str = e.call("project_json", &json!({})).unwrap()["json"].as_str().unwrap().to_string();
    let mut pj_val: Value = serde_json::from_str(&pj_str).unwrap();
    pj_val["physics"][0]["bcs"]
        .as_array_mut()
        .unwrap()
        .push(json!({ "on": "plane(x = 999e-6)", "kind": "pec", "params": null }));
    let pj = nyx_engine::project::Project::from_json(&pj_val.to_string()).unwrap();
    let ev_empty = nyx_engine::facade::geom::eval::Evaluator::new()
        .eval(&pj.geometry, nyx_engine::facade::geom::eval::Tier::Complex)
        .unwrap();
    let phys_findings = nyx_engine::lint::physics_lint(&pj, &ev_empty, e.registry(), None);
    assert!(
        phys_findings.iter().any(|f| f.code_label() == "PORT_OR_BC_EMPTY"),
        "expected PORT_OR_BC_EMPTY in {phys_findings:?}"
    );

    // Also test dfs (ground + potential) and sms (fixed + load) BC_OVERLAP, plus compatible non-conflicting pair
    let mut e_dfs = Engine::new();
    e_dfs.call("project_new", &json!({ "dim": 2, "h": 0.5 })).unwrap();
    e_dfs.call("add_rect", &json!({ "name": "d", "min": [0.0, 0.0], "max": [1.0, 1.0] })).unwrap();
    e_dfs.call("add_overlay", &json!({ "regions": [{ "name": "d", "input": "d" }] })).unwrap();
    e_dfs.call("add_physics", &json!({ "physics": "dfs", "study": "electrostatic" })).unwrap();
    e_dfs.call("set_material", &json!({ "physics": "dfs", "region": "d", "material": { "eps_r": 2.0 } })).unwrap();
    e_dfs.call("add_condition", &json!({ "physics": "dfs", "on": "d.left", "kind": "ground" })).unwrap();
    e_dfs
        .call(
            "add_condition",
            &json!({ "physics": "dfs", "on": "d.left", "kind": "potential", "params": { "value": 5.0 } }),
        )
        .unwrap();
    let chk_dfs = e_dfs.call("check_project", &json!({})).unwrap();
    assert!(find_code(&chk_dfs, "BC_OVERLAP").is_some(), "{chk_dfs}");

    // Compatible distinct physics / boundaries produce 0 BC_OVERLAP
    let mut e_sms = Engine::new();
    e_sms.call("project_new", &json!({ "dim": 2, "h": 0.5 })).unwrap();
    e_sms.call("add_rect", &json!({ "name": "d", "min": [0.0, 0.0], "max": [1.0, 1.0] })).unwrap();
    e_sms.call("add_overlay", &json!({ "regions": [{ "name": "d", "input": "d" }] })).unwrap();
    e_sms.call("add_physics", &json!({ "physics": "sms", "study": "static" })).unwrap();
    e_sms.call("set_material", &json!({ "physics": "sms", "region": "d", "material": "silicon" })).unwrap();
    e_sms.call("add_condition", &json!({ "physics": "sms", "on": "d.left", "kind": "fixed" })).unwrap();
    e_sms
        .call(
            "add_condition",
            &json!({ "physics": "sms", "on": "d.right", "kind": "load", "params": { "traction": [1.0, 0.0, 0.0] } }),
        )
        .unwrap();
    let chk_sms_ok = e_sms.call("check_project", &json!({})).unwrap();
    assert!(chk_sms_ok.get("lint").is_none(), "clean sms should omit lint: {chk_sms_ok}");
    e_sms
        .call(
            "add_condition",
            &json!({ "physics": "sms", "on": "d.left", "kind": "load", "params": { "traction": [1.0, 0.0, 0.0] } }),
        )
        .unwrap();
    let chk_sms_bad = e_sms.call("check_project", &json!({})).unwrap();
    assert!(find_code(&chk_sms_bad, "BC_OVERLAP").is_some(), "{chk_sms_bad}");

    // 2. PML_TOO_CLOSE (< lambda/4)
    let mut e_pml = Engine::new();
    e_pml.call("project_new", &json!({ "dim": 2, "h": 0.05e-6 })).unwrap();
    e_pml.call("add_rect", &json!({ "name": "core", "min": [-0.2e-6, -0.2e-6], "max": [0.95e-6, 0.2e-6] })).unwrap();
    e_pml.call("add_rect", &json!({ "name": "clad", "min": [-1.0e-6, -1.0e-6], "max": [1.1e-6, 1.0e-6] })).unwrap();
    e_pml
        .call(
            "add_overlay",
            &json!({ "regions": [
        { "name": "clad", "input": "clad" },
        { "name": "core", "input": "core" }
    ] }),
        )
        .unwrap();
    e_pml.call("add_pml", &json!({ "name": "pml", "sides": ["XMax"], "thickness": 0.5e-6 })).unwrap();
    e_pml
        .call(
            "add_physics",
            &json!({ "physics": "ems", "study": "modes", "study_params": { "freq": 299792458.0 / 1.55e-6 }, "order": 1 }),
        )
        .unwrap();
    e_pml.call("set_material", &json!({ "physics": "ems", "region": "core", "material": "silicon" })).unwrap();
    e_pml.call("set_material", &json!({ "physics": "ems", "region": "clad*", "material": "silica" })).unwrap();
    e_pml.call("add_pml_conditions", &json!({ "physics": "ems" })).unwrap();
    let chk_pml = e_pml.call("check_project", &json!({})).unwrap();
    assert!(find_code(&chk_pml, "PML_TOO_CLOSE").is_some(), "{chk_pml}");

    // 3. NON_PLANAR_WAVE_PORT on 3D cylinder side wall
    let mut e3 = Engine::new();
    e3.call("project_new", &json!({ "dim": 3, "h": 0.2 })).unwrap();
    e3.call("add_cylinder", &json!({ "name": "cyl", "base": [0.0, 0.0, 0.0], "axis": "Z", "r": 0.5, "h": 1.0 }))
        .unwrap();
    e3.call("add_overlay", &json!({ "regions": [{ "name": "cyl", "input": "cyl" }] })).unwrap();
    e3.call(
        "add_physics",
        &json!({ "physics": "ems", "study": "modes", "study_params": { "freq": 299792458.0 / 2.0 }, "order": 1 }),
    )
    .unwrap();
    e3.call("set_material", &json!({ "physics": "ems", "region": "cyl", "material": { "eps_r": 2.0 } })).unwrap();
    e3.call(
        "add_condition",
        &json!({ "physics": "ems", "on": "kind(cylinder)", "kind": "waveport", "params": { "name": "cyl_port" } }),
    )
    .unwrap();
    let chk3 = e3.call("check_project", &json!({})).unwrap();
    assert!(find_code(&chk3, "NON_PLANAR_WAVE_PORT").is_some(), "{chk3}");
}

#[test]
fn examples_have_no_false_positive_structural_or_physics_lint_errors() {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples");
    for entry in std::fs::read_dir(&dir).unwrap() {
        let p = entry.unwrap().path();
        if !p.to_string_lossy().ends_with(".nyx.json") {
            continue;
        }
        let mut e = Engine::new();
        e.call("project_open", &json!({ "path": p.to_str().unwrap() })).unwrap();
        let chk = e.call("check_project", &json!({})).unwrap();
        if let Some(arr) = chk.get("lint").and_then(|l| l.get("findings")).and_then(Value::as_array) {
            for f in arr {
                let code = f.get("code").and_then(Value::as_str).unwrap_or("");
                assert!(
                    !matches!(
                        code,
                        "PORT_OR_BC_EMPTY"
                            | "BC_OVERLAP"
                            | "UNASSIGNED_REGION"
                            | "NON_PLANAR_WAVE_PORT"
                            | "PML_TOO_CLOSE"
                            | "PINCH_VERTEX"
                            | "THIN_SLIVER"
                            | "SILENT_OVERLAY_CLIP"
                    ),
                    "unexpected lint finding {code} in example {}: {f}",
                    p.display()
                );
            }
        }
    }
}

#[test]
fn geometry_clearance_and_probe_and_figure_focus_lint() {
    let tmp = temp_dir("fig");
    let mut e = Engine::new();
    e.call("project_new", &json!({ "dim": 2, "h": 0.5 })).unwrap();
    // Two disjoint rectangles with a narrow grazing gap (threshold < 1e-6 * diag -> say diag ~ 10, gap = 5e-7)
    e.call("add_rect", &json!({ "name": "left", "min": [0.0, 0.0], "max": [5.0, 5.0] })).unwrap();
    e.call("add_rect", &json!({ "name": "right", "min": [5.0 + 1e-6, 0.0], "max": [10.0 + 1e-6, 5.0] })).unwrap();
    e.call(
        "add_overlay",
        &json!({ "regions": [
        { "name": "left", "input": "left" },
        { "name": "right", "input": "right" }
    ] }),
    )
    .unwrap();

    // geometry_clearance between left and right (bare names and selector syntax)
    let clr = e.call("geometry_clearance", &json!({ "sel_a": "left", "sel_b": "right" })).unwrap();
    let dist = clr["distance"].as_f64().unwrap();
    assert!((dist - 1e-6).abs() < 1e-12, "expected gap 1e-6, got {clr}");
    assert_eq!(clr["status"], "Disjoint");
    assert!(clr["witness_a"].as_array().unwrap().len() == 3);
    assert!(clr["witness_b"].as_array().unwrap().len() == 3);

    // Flush clearance when two regions share an interface
    let mut e_flush = Engine::new();
    e_flush.call("project_new", &json!({ "dim": 2, "h": 0.5 })).unwrap();
    e_flush.call("add_rect", &json!({ "name": "a", "min": [0.0, 0.0], "max": [5.0, 5.0] })).unwrap();
    e_flush.call("add_rect", &json!({ "name": "b", "min": [5.0, 0.0], "max": [10.0, 5.0] })).unwrap();
    e_flush
        .call("add_overlay", &json!({ "regions": [{ "name": "a", "input": "a" }, { "name": "b", "input": "b" }] }))
        .unwrap();
    let clr_flush = e_flush.call("geometry_clearance", &json!({ "sel_a": "region(a)", "sel_b": "region(b)" })).unwrap();
    assert_eq!(clr_flush["status"], "Flush", "{clr_flush}");
    assert_eq!(clr_flush["distance"], 0.0, "{clr_flush}");

    // geometry_clearance with sharp(45) corner selector
    let clr_sharp = e.call("geometry_clearance", &json!({ "sel_a": "sharp(45)", "sel_b": "right" })).unwrap();
    assert!(clr_sharp["distance"].as_f64().unwrap().is_finite(), "{clr_sharp}");

    // geometry_probe ([x, z] 2D fallback -> [x, 0, z])
    let pr = e.call("geometry_probe", &json!({ "points": [[2.5, 2.5], [7.5, 2.5], [20.0, 20.0]] })).unwrap();
    let pts = pr["points"].as_array().unwrap();
    assert_eq!(pts.len(), 3);
    assert_eq!(pts[0]["region"], "left");
    assert!(pts[0]["region_id"].is_u64());
    assert!((pts[0]["sdf_bound"].as_f64().unwrap() - 2.5).abs() < 1e-9, "{pr}");
    assert_eq!(pts[1]["region"], "right");
    assert!(pts[2]["region"].is_null(), "{pr}");
    assert!(pts[2]["sdf_bound"].as_f64().unwrap() > 15.0, "{pr}");

    // figure(focus="lint") zooms tighter than focus="all" and draws fault markers in SVG
    let full = e.call("figure", &json!({ "source": "geometry", "focus": "all", "inline": false })).unwrap();
    let full_win = full["window"].as_array().unwrap();
    let full_dx = full_win[1].as_f64().unwrap() - full_win[0].as_f64().unwrap();

    let svg_path = tmp.join("lint_focus.svg");
    let focused = e
        .call(
            "figure",
            &json!({
                "source": "geometry",
                "focus": "lint",
                "path": svg_path.to_str().unwrap()
            }),
        )
        .unwrap();
    let foc_win = focused["window"].as_array().unwrap();
    let foc_dx = foc_win[1].as_f64().unwrap() - foc_win[0].as_f64().unwrap();
    assert!(foc_dx < full_dx, "focus='lint' should zoom tighter than 'all': foc={foc_dx} full={full_dx}");
    assert!(focused.get("lint").is_some(), "focused lint figure should include lint payload: {focused}");
    let svg = std::fs::read_to_string(&svg_path).unwrap();
    assert!(svg.contains("GRAZING_GAP"), "expected GRAZING_GAP marker in SVG");

    // Clean geometry fallback for focus="lint"
    let mut e_clean = Engine::new();
    e_clean.call("project_new", &json!({ "dim": 2, "h": 0.5 })).unwrap();
    e_clean.call("add_rect", &json!({ "name": "solo", "min": [0.0, 0.0], "max": [2.0, 2.0] })).unwrap();
    e_clean.call("add_overlay", &json!({ "regions": [{ "name": "solo", "input": "solo" }] })).unwrap();
    let fig_clean = e_clean.call("figure", &json!({ "source": "geometry", "focus": "lint", "inline": false })).unwrap();
    assert!(fig_clean.get("lint").is_none(), "clean focus='lint' must omit lint: {fig_clean}");
    assert!(fig_clean.get("critique").is_none(), "clean focus='lint' must omit critique: {fig_clean}");
    assert!(fig_clean.get("note").is_some(), "clean focus='lint' should include note: {fig_clean}");

    let _ = std::fs::remove_dir_all(&tmp);
}
