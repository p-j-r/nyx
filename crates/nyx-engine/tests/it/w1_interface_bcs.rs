// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! 2D interior material-interface boundary conditions (PH8, M4): `boundary(region(X))` of a region embedded in
//! (or touching the wall of) another region keeps all of its faces in the solver mesh, and a condition that loses
//! some of its faces is reported instead of silently dropped.

use nyx_engine::Engine;
use serde_json::{json, Value};

fn call(e: &mut Engine, cmd: &str, args: Value) -> Value {
    e.call(cmd, &args).unwrap_or_else(|err| panic!("{cmd} failed: {err}"))
}

#[test]
fn ph8_potential_on_interior_interface_of_embedded_electrode_solves() {
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "dim": 2, "h": 0.5e-6, "title": "ph8", "ephemeral": true }));
    call(&mut e, "add_rect", json!({ "name": "dom", "min": [-10e-6, -5e-6], "max": [10e-6, 5e-6] }));
    call(&mut e, "add_rect", json!({ "name": "el", "min": [1e-6, 0.0], "max": [3e-6, 0.5e-6] }));
    call(
        &mut e,
        "add_overlay",
        json!({ "name": "regions", "regions": [{ "name": "Air", "input": "dom" }, { "name": "El", "input": "el" }] }),
    );
    call(&mut e, "add_physics", json!({ "physics": "dfs", "study": "electrostatic", "order": 2 }));
    call(&mut e, "set_material", json!({ "physics": "dfs", "region": "Air", "material": "air" }));
    call(&mut e, "set_material", json!({ "physics": "dfs", "region": "El", "material": "air" }));
    call(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "boundary(region(El))", "kind": "potential", "params": { "value": 1.0 } }),
    );
    call(&mut e, "add_condition", json!({ "physics": "dfs", "on": "extreme(-x)", "kind": "ground" }));
    call(&mut e, "solve_run", json!({ "physics": "dfs" }));
    // every point of the electrode outline (and its inside, which is enclosed by it) is held at 1 V
    let v = call(
        &mut e,
        "probe",
        json!({ "expr": "V", "physics": "dfs", "points": [[2e-6, 0.25e-6], [1e-6, 0.25e-6], [2e-6, 0.5e-6], [3e-6, 0.0]] }),
    );
    for x in v["values"].as_array().unwrap() {
        let x = x.as_f64().unwrap();
        assert!((x - 1.0).abs() < 1e-6, "V on/in the electrode = {x}, expected 1 V ({v})");
    }
}

/// `C'` (pF/m) and the potential just under bar 1, for the M4 model: (a) bars as regions, terminal on
/// `boundary(region(M*))`; (b) bars cut out, terminal on the faces of the holes.
fn m4_run(cut: bool) -> (f64, f64) {
    let (u, ee) = (1e-6, 1e-9);
    let (q, w, t, hh) = (4.0 * u, 1.0 * u, 0.2 * u, 14.0 * u);
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "dim": 2, "title": "bars", "ephemeral": true }));
    call(&mut e, "add_rect", json!({ "name": "sub", "min": [0.0, -hh], "max": [q, 0.0] }));
    call(&mut e, "add_rect", json!({ "name": "up", "min": [0.0, 0.0], "max": [q, hh] }));
    call(&mut e, "add_rect", json!({ "name": "m1", "min": [0.0, 0.0], "max": [w, t] }));
    call(&mut e, "add_rect", json!({ "name": "m2", "min": [q - w, 0.0], "max": [q, t] }));
    let mut regs = vec![json!({ "name": "Sub", "input": "sub" })];
    let sel: Vec<String> = if cut {
        call(&mut e, "add_difference", json!({ "name": "air", "a": "up", "b": ["m1", "m2"] }));
        regs.push(json!({ "name": "Air", "input": "air" }));
        [0.0, q - w]
            .iter()
            .map(|&x0| format!("outer & in_box([{:e},0,{:e}],[{:e},0,{:e}])", x0 - ee, -ee, x0 + w + ee, t + ee))
            .collect()
    } else {
        regs.push(json!({ "name": "Air", "input": "up" }));
        regs.push(json!({ "name": "M1", "input": "m1" }));
        regs.push(json!({ "name": "M2", "input": "m2" }));
        vec!["boundary(region(M1))".into(), "boundary(region(M2))".into()]
    };
    call(&mut e, "add_overlay", json!({ "regions": regs }));
    call(&mut e, "add_physics", json!({ "physics": "dfs", "study": "electrostatic", "order": 2 }));
    for r in &regs {
        call(&mut e, "set_material", json!({ "physics": "dfs", "region": r["name"], "material": { "eps_r": 1.0 } }));
    }
    for (n, s) in ["A", "B"].iter().zip(&sel) {
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "dfs", "on": s, "kind": "terminal", "params": { "name": n } }),
        );
    }
    call(&mut e, "set_mesh", json!({ "h": 0.4 * u }));
    call(&mut e, "add_size", json!({ "sel": sel.join(" | "), "h": 0.03 * u }));
    call(&mut e, "solve_run", json!({ "physics": "dfs" }));
    let m = call(&mut e, "analyse", json!({ "analysis": "capacitance_matrix", "physics": "dfs" }));
    let c = -m["maxwell_matrix_F"][0][1].as_f64().unwrap() * 1e12;
    let v = call(&mut e, "probe", json!({ "expr": "V", "physics": "dfs", "points": [[0.5 * w, -1e-9]] }));
    (c, v["values"][0].as_f64().unwrap())
}

#[test]
fn m4_terminal_on_boundary_of_wall_touching_region_keeps_interior_faces() {
    let (c_region, v_region) = m4_run(false);
    let (c_cut, v_cut) = m4_run(true);
    assert!((c_cut - 10.08).abs() < 0.3, "cut-out C' = {c_cut} pF/m");
    assert!(
        (c_region - c_cut).abs() < 0.02 * c_cut,
        "region-terminal C' = {c_region} pF/m differs from cut-out C' = {c_cut} pF/m"
    );
    assert!((v_cut - 1.0).abs() < 0.02, "V under the cut-out bar = {v_cut}");
    assert!((v_region - 1.0).abs() < 0.02, "V under the region bar = {v_region}");
}

#[test]
fn condition_losing_some_faces_under_active_domains_emits_named_warning() {
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "dim": 2, "h": 0.5, "title": "partial_bc", "ephemeral": true }));
    call(&mut e, "add_rect", json!({ "name": "left", "min": [0.0, 0.0], "max": [1.0, 1.0] }));
    call(&mut e, "add_rect", json!({ "name": "right", "min": [1.0, 0.0], "max": [2.0, 1.0] }));
    call(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "Left", "input": "left" }, { "name": "Right", "input": "right" }] }),
    );
    call(&mut e, "add_physics", json!({ "physics": "dfs", "study": "electrostatic", "order": 1 }));
    call(&mut e, "set_material", json!({ "physics": "dfs", "region": "Left", "material": "air" }));
    call(
        &mut e,
        "set_mesh",
        json!({ "physics": "dfs", "h": 0.5, "active_domains": ["Left"], "exclude_domains": ["Right"] }),
    );
    // `plane(z = 0)` selects BOTH `left.bottom` (in mesh) and `right.bottom` (dropped with `Right`)
    call(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "plane(z = 0)", "kind": "potential", "params": { "value": 1.0 } }),
    );
    call(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "plane(z = 1) & boundary(region(Left))", "kind": "ground" }),
    );
    call(&mut e, "solve_run", json!({ "physics": "dfs" }));
    let info = call(&mut e, "result_info", json!({ "physics": "dfs" }));
    let warnings = info[0]["diagnostics"]["warnings"].as_array().expect("warnings array");
    assert!(
        warnings.iter().any(|w| {
            w["code"] == "condition_faces_not_in_mesh"
                && w["message"].as_str().is_some_and(|m| m.contains("plane(z = 0)") && m.contains("right.bottom"))
        }),
        "expected named partial-face loss warning, got {warnings:?}"
    );
}

#[test]
fn c6_and_la6_2_and_la4_end_to_end_via_engine() {
    // 1. C6 exact repro via Engine commands (add_difference with 2 polygon holes + sweep_axis="Z")
    for h_nm in [150.0, 100.0, 80.0, 60.0, 50.0, 40.0, 30.0, 20.0] {
        let h = h_nm * 1e-9;
        let t = 100e-9;
        let hh = 147.25e-9;
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "dim": 3, "h": h, "title": "c6", "ephemeral": true }));
        call(&mut e, "add_rect", json!({ "name": "cell", "min": [-hh, -hh], "max": [hh, hh] }));
        call(
            &mut e,
            "add_polygon",
            json!({ "name": "v0", "pts": [[17.46e-9, 17.46e-9], [26.49e-9, 0.0], [17.46e-9, -17.46e-9], [-17.46e-9, -17.46e-9]] }),
        );
        call(
            &mut e,
            "add_polygon",
            json!({ "name": "v1", "pts": [[100.97e-9, 0.0], [118.59e-9, 37.16e-9], [147.25e-9, 71.05e-9]] }),
        );
        call(&mut e, "add_difference", json!({ "name": "f2", "a": "cell", "b": ["v0", "v1"] }));
        call(&mut e, "add_extrude", json!({ "name": "film", "profile": "f2", "axis": "Z", "from": 0.0, "to": t }));
        call(&mut e, "add_extrude", json!({ "name": "sub", "profile": "cell", "axis": "Z", "from": -t, "to": 0.0 }));
        call(
            &mut e,
            "add_overlay",
            json!({ "regions": [{ "name": "Sub", "input": "sub" }, { "name": "Film", "input": "film" }] }),
        );
        call(
            &mut e,
            "set_mesh",
            json!({ "h": h, "sweep_axis": "Z", "sweep": [{ "thickness": t, "n": 1 }, { "thickness": t, "n": 1 }] }),
        );
        let m = call(&mut e, "mesh_build", json!({}));
        assert!(m["mesh"]["cells"].as_u64().unwrap_or(0) > 0, "h={h_nm} nm: {m}");
    }

    // 2. LA6.2: add_polygon with repeated edge names selected as one shared boundary in dfs
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "dim": 2, "h": 0.25, "title": "la6_2", "ephemeral": true }));
    call(
        &mut e,
        "add_polygon",
        json!({
            "name": "tank",
            "pts": [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.5, 1.3], [0.0, 1.0]],
            "names": ["bot", "wall", "roof", "roof", "wall"]
        }),
    );
    call(&mut e, "add_overlay", json!({ "regions": [{ "name": "Tank", "input": "tank" }] }));
    call(&mut e, "add_physics", json!({ "physics": "dfs", "study": "electrostatic", "order": 1 }));
    call(&mut e, "set_material", json!({ "physics": "dfs", "region": "Tank", "material": "air" }));
    call(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "tank.roof", "kind": "potential", "params": { "value": 1.0 } }),
    );
    call(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "tank.wall", "kind": "potential", "params": { "value": 1.0 } }),
    );
    call(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "tank.bot", "kind": "potential", "params": { "value": 1.0 } }),
    );
    call(&mut e, "solve_run", json!({ "physics": "dfs" }));
    let v = call(&mut e, "probe", json!({ "expr": "V", "physics": "dfs", "points": [[0.5, 0.5]] }));
    assert!((v["values"][0].as_f64().unwrap() - 1.0).abs() < 1e-9, "{v}");

    // 3. V3 & LA4 default Steiner budget succeed via Engine, and explicit low max_steiner_multiplier names the fix
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "dim": 2, "h": 10e-9, "title": "v3", "ephemeral": true }));
    call(&mut e, "add_rect", json!({ "name": "sq", "min": [0.0, 0.0], "max": [2.6e-6, 2.6e-6] }));
    call(&mut e, "add_overlay", json!({ "regions": [{ "name": "Sq", "input": "sq" }] }));
    let mv3 = call(&mut e, "mesh_build", json!({}));
    assert!(mv3["mesh"]["cells"].as_u64().unwrap_or(0) > 200_000, "{mv3}");

    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "dim": 2, "h": 1e-3, "title": "la4", "ephemeral": true }));
    call(&mut e, "add_circle", json!({ "name": "outer", "center": [0.0, 0.0], "r": 0.603 }));
    call(&mut e, "add_circle", json!({ "name": "inner", "center": [0.0, 0.0], "r": 0.6 }));
    call(&mut e, "add_difference", json!({ "name": "ring", "a": "outer", "b": ["inner"] }));
    call(&mut e, "add_rect", json!({ "name": "quad", "min": [0.0, 0.0], "max": [1.0, 1.0] }));
    call(&mut e, "add_intersect", json!({ "name": "shell", "ids": ["ring", "quad"] }));
    call(&mut e, "add_overlay", json!({ "regions": [{ "name": "Shell", "input": "shell" }] }));
    let mla4 = call(&mut e, "mesh_build", json!({}));
    assert!(mla4["mesh"]["cells"].as_u64().unwrap_or(0) > 1_000, "{mla4}");

    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "dim": 2, "h": 0.02, "title": "v3_err", "ephemeral": true }));
    call(&mut e, "add_rect", json!({ "name": "sq", "min": [0.0, 0.0], "max": [1.0, 1.0] }));
    call(&mut e, "add_overlay", json!({ "regions": [{ "name": "Sq", "input": "sq" }] }));
    call(&mut e, "set_mesh", json!({ "h": 0.02, "max_steiner_multiplier": 1, "strict_mesh": true }));
    let err = e.call("mesh_build", &json!({})).unwrap_err().to_string();
    assert!(
        err.contains("max_steiner_multiplier") && err.contains("added_vertices == max_additional_vertices"),
        "unexpected error: {err}"
    );
}
