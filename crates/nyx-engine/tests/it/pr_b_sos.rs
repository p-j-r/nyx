// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! PR B (`WS-2.1`, `WS-2.2`, `WS-2.3`) verification tests:
//! - Embedded material library availability, silence on missing disk dirs, and overlay precedence.
//! - `active_domains` pre-solve error detection (`unintentional_inactive_hole`, `material_on_inactive_domain`),
//!   wildcard prefix matching (`Si*` vs `SiO2`, `Sapphire*` vs `SapphireP`), explicit `exclude_domains`,
//!   and `result_info` `active_regions` / `pml_regions`.
//! - Active-domain-filtered PML diagnostics/conditions, mandatory `add_pml_conditions` on wave physics
//!   (with `allow_orphan_pml` / `auto_pml` opt-ins), and 2D/3D cross-domain PML meshing.

use nyx_engine::materials::{embedded_count, load_library, material_paths_report};
use nyx_engine::Engine;
use serde_json::{json, Value};
use std::path::PathBuf;

fn scratch_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("nyx-prb-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn ok(e: &mut Engine, cmd: &str, args: Value) -> Value {
    e.call(cmd, &args).unwrap_or_else(|er| panic!("{cmd}: {er}"))
}

#[test]
fn ws21_embedded_materials_cover_air_silicon_sapphire_with_no_missing_dir_noise_and_strict_precedence() {
    assert!(embedded_count() >= 47);
    let embedded_names: Vec<&str> = nyx_materials::EMBEDDED_MATERIALS.iter().map(|(n, _)| *n).collect();
    for req in ["air", "silicon", "sapphire"] {
        assert!(embedded_names.contains(&req), "missing embedded material '{req}' in {embedded_names:?}");
    }

    let missing_dir = std::env::temp_dir().join(format!("nyx-nonexistent-mats-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&missing_dir);
    let (lib, notes) = load_library(&[missing_dir]);
    assert!(
        notes.iter().all(|n| !n.contains("does not exist")),
        "missing material directories should stay silent when embedded library loaded cleanly: {notes:?}"
    );
    for req in ["air", "silicon", "sapphire"] {
        assert!(lib.get(req).is_some(), "library must resolve embedded '{req}'");
    }

    let dir = scratch_dir("mat-precedence");
    let low = dir.join("01_low");
    let high = dir.join("02_high");
    std::fs::create_dir_all(&low).unwrap();
    std::fs::create_dir_all(&high).unwrap();
    std::fs::write(low.join("silicon.toml"), "format = 2\nname = \"silicon\"\n[dielectric]\neps_r = 11.11\n").unwrap();
    std::fs::write(high.join("silicon.toml"), "format = 2\nname = \"silicon\"\n[dielectric]\neps_r = 22.22\n").unwrap();

    let (overlaid, _) = load_library(&[high, low]);
    let si = overlaid.get("silicon").expect("overlaid silicon");
    let eps = si.dielectric.as_ref().and_then(|d| d.eps_r.as_ref()).and_then(|v| v.as_scalar()).expect("scalar eps_r");
    assert!((eps - 22.22).abs() < 1e-9, "higher-priority dir must override lower: got {eps}");

    let report = material_paths_report();
    assert!(report.embedded_count >= 47);
    assert!(report.precedence.starts_with("embedded <"), "unexpected precedence format: {}", report.precedence);

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn ws22_sapphire_star_and_sapphire_p_hole_fail_fast_pre_solve_until_excluded() {
    let mut e = Engine::new();
    ok(&mut e, "project_new", json!({ "title": "sapphire-hole", "dim": 2, "h": 2e-7 }));
    ok(&mut e, "add_rect", json!({ "name": "sub", "min": [-2e-6, -1e-6], "max": [2e-6, 0.0] }));
    ok(&mut e, "add_rect", json!({ "name": "ridge", "min": [-3e-7, 0.0], "max": [3e-7, 3e-7] }));
    ok(&mut e, "add_rect", json!({ "name": "stub", "min": [5e-7, -4e-7], "max": [1e-6, 0.0] }));
    ok(
        &mut e,
        "add_overlay",
        json!({
            "name": "regions",
            "regions": [
                { "name": "Sapphire", "input": "sub" },
                { "name": "SapphireP", "input": "stub" },
                { "name": "Si", "input": "ridge" }
            ]
        }),
    );
    ok(&mut e, "add_physics", json!({ "physics": "dfs", "study": "electrostatic", "order": 1 }));
    // Wildcard "Sapphire*" in BOTH set_material and active_domains matches Sapphire but skips SapphireP!
    ok(&mut e, "set_material", json!({ "physics": "dfs", "region": "Sapphire*", "material": { "eps_r": 9.4 } }));
    ok(&mut e, "set_material", json!({ "physics": "dfs", "region": "Si", "material": { "eps_r": 12.1 } }));
    ok(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "ridge.top", "kind": "terminal", "params": { "name": "t" } }),
    );
    ok(&mut e, "add_condition", json!({ "physics": "dfs", "on": "sub.bottom", "kind": "ground" }));
    ok(&mut e, "set_mesh", json!({ "active_domains": ["Si", "Sapphire*"] }));

    let chk = ok(&mut e, "check_project", json!({}));
    let lint_errs = chk["lint"]["findings"]
        .as_array()
        .map(|a| {
            a.iter()
                .filter(|item| item["severity"] == "error")
                .map(|item| item["code"].as_str().unwrap_or("").to_string())
                .collect::<Vec<_>>()
        })
        .unwrap_or_default();
    assert!(
        lint_errs.iter().any(|k| k == "UNINTENTIONAL_INACTIVE_HOLE"),
        "expected UNINTENTIONAL_INACTIVE_HOLE lint error, got: {chk}"
    );

    let solve_err =
        e.call("solve_run", &json!({})).expect_err("solve_run must fail pre-solve on SapphireP hole").to_string();
    assert!(
        solve_err.contains("SapphireP") && solve_err.contains("exclude_domains"),
        "unexpected pre-solve error: {solve_err}"
    );
    assert!(solve_err.contains("Sapphire*"), "error should name the prefix pattern 'Sapphire*': {solve_err}");

    // Negative check: excluding an unrelated name does not silence SapphireP.
    ok(&mut e, "set_mesh", json!({ "active_domains": ["Si", "Sapphire*"], "exclude_domains": ["Air"] }));
    let err_wrong_exclude =
        e.call("solve_run", &json!({})).expect_err("excluding Air must not silence SapphireP").to_string();
    assert!(err_wrong_exclude.contains("SapphireP"), "{err_wrong_exclude}");

    // Opting out via exclude_domains allows clean solve and keeps SapphireP out of active_regions.
    ok(&mut e, "set_mesh", json!({ "active_domains": ["Si", "Sapphire*"], "exclude_domains": ["SapphireP"] }));
    ok(&mut e, "solve_run", json!({}));
    let info = ok(&mut e, "result_info", json!({ "physics": "dfs" }));
    let active_regions: Vec<&str> = info[0]["active_regions"]
        .as_array()
        .expect("active_regions in result_info")
        .iter()
        .filter_map(|v| v.as_str())
        .collect();
    assert_eq!(active_regions, vec!["Sapphire", "Si"]);
}

#[test]
fn ws22_wildcard_si_star_excludes_sio2_and_catches_material_on_inactive_domain() {
    let mut e = Engine::new();
    ok(&mut e, "project_new", json!({ "title": "si-star", "dim": 2, "h": 2e-7 }));
    ok(&mut e, "add_rect", json!({ "name": "box", "min": [-2e-6, -1e-6], "max": [2e-6, 1e-6] }));
    ok(&mut e, "add_rect", json!({ "name": "oxide", "min": [-2e-6, -1e-6], "max": [2e-6, 0.0] }));
    ok(&mut e, "add_rect", json!({ "name": "core", "min": [-3e-7, 0.0], "max": [3e-7, 3e-7] }));
    ok(
        &mut e,
        "add_overlay",
        json!({
            "name": "regions",
            "regions": [
                { "name": "Air", "input": "box" },
                { "name": "SiO2", "input": "oxide" },
                { "name": "Si", "input": "core" }
            ]
        }),
    );
    ok(&mut e, "add_physics", json!({ "physics": "dfs", "study": "electrostatic", "order": 1 }));
    ok(&mut e, "set_material", json!({ "physics": "dfs", "region": "Si*", "material": { "eps_r": 12.1 } }));
    ok(&mut e, "set_material", json!({ "physics": "dfs", "region": "Air", "material": { "eps_r": 1.0 } }));
    // Assign material directly to SiO2 even though active_domains omits SiO2.
    ok(&mut e, "set_material", json!({ "physics": "dfs", "region": "SiO2", "material": { "eps_r": 2.1 } }));
    ok(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "box.top", "kind": "terminal", "params": { "name": "p1" } }),
    );
    ok(&mut e, "add_condition", json!({ "physics": "dfs", "on": "box.left", "kind": "ground" }));
    ok(&mut e, "set_mesh", json!({ "active_domains": ["Si*", "Air"], "exclude_domains": ["SiO2"] }));

    let err_mat = e
        .call("solve_run", &json!({}))
        .expect_err("material on inactive SiO2 must error unless allow_inactive_materials=true")
        .to_string();
    assert!(err_mat.contains("SiO2") && err_mat.contains("allow_inactive_materials"), "unexpected error: {err_mat}");

    // Explicit opt-in solves cleanly; Si* resolves only Si (not SiO2).
    ok(
        &mut e,
        "set_mesh",
        json!({
            "active_domains": ["Si*", "Air"],
            "exclude_domains": ["SiO2"],
            "allow_inactive_materials": true
        }),
    );
    ok(&mut e, "solve_run", json!({}));
    let info = ok(&mut e, "result_info", json!({ "physics": "dfs" }));
    let active: Vec<&str> = info[0]["active_regions"].as_array().unwrap().iter().filter_map(|v| v.as_str()).collect();
    assert_eq!(active, vec!["Air", "Si"]);
}

#[test]
fn ws22_invalid_active_domains_pattern_returns_immediate_error() {
    let mut e = Engine::new();
    ok(&mut e, "project_new", json!({ "title": "bad-active", "dim": 2, "h": 0.25 }));
    ok(&mut e, "add_rect", json!({ "name": "box", "min": [-1.0, -1.0], "max": [1.0, 1.0] }));
    ok(&mut e, "add_overlay", json!({ "regions": [{ "name": "Air", "input": "box" }] }));
    ok(&mut e, "set_mesh", json!({ "active_domains": ["NoSuchDomain"] }));

    let err = e
        .call("mesh_build", &json!({}))
        .expect_err("invalid active_domains pattern must error immediately")
        .to_string();
    assert!(err.contains("NoSuchDomain"), "expected unresolved pattern in error: {err}");
}

#[test]
fn ws23_sms_excludes_air_pml_without_missing_air_error_and_enforces_wave_pml_conditions() {
    let mut e = Engine::new();
    ok(&mut e, "project_new", json!({ "title": "sos-pml-split", "dim": 2, "h": 1.2e-7 }));
    ok(&mut e, "add_rect", json!({ "name": "clad", "min": [-2e-6, -1.5e-6], "max": [2e-6, 1.5e-6] }));
    ok(&mut e, "add_rect", json!({ "name": "sub", "min": [-2e-6, -1.5e-6], "max": [2e-6, 0.0] }));
    ok(&mut e, "add_rect", json!({ "name": "core", "min": [-3e-7, 0.0], "max": [3e-7, 2.5e-7] }));
    ok(
        &mut e,
        "add_overlay",
        json!({
            "name": "regions",
            "regions": [
                { "name": "Air", "input": "clad" },
                { "name": "Sapphire", "input": "sub" },
                { "name": "Si", "input": "core" }
            ]
        }),
    );
    ok(&mut e, "add_absorbing_layer", json!({ "name": "pml", "thickness": 5e-7, "layers": 3.0 }));
    ok(
        &mut e,
        "add_physics",
        json!({
            "physics": "sms",
            "study": "eigenfrequency",
            "study_params": { "f_search": 9.5e9, "n_modes": 1 },
            "order": 1
        }),
    );
    ok(&mut e, "set_material", json!({ "physics": "sms", "region": "Si*", "material": "silicon" }));
    ok(&mut e, "set_material", json!({ "physics": "sms", "region": "Sapphire*", "material": "sapphire" }));
    ok(
        &mut e,
        "set_mesh",
        json!({
            "physics": "sms",
            "active_domains": ["Si*", "Sapphire*"],
            "exclude_domains": ["Air*"]
        }),
    );

    // Without add_pml_conditions, active wave physics must fail pre-solve!
    let err_orphan = e
        .call("solve_run", &json!({}))
        .expect_err("wave physics with active PML and zero BCs must fail pre-solve")
        .to_string();
    assert!(
        err_orphan.contains("add_pml_conditions(physics=\"sms\""),
        "expected actionable add_pml_conditions error: {err_orphan}"
    );

    // Now add PML conditions: must cover active Sapphire.pml_* without failing on inactive Air.pml_*!
    let pml_reply = ok(&mut e, "add_pml_conditions", json!({ "physics": "sms", "auto_scale": true }));
    let added = pml_reply["added"].as_array().expect("added list");
    assert!(
        added.iter().all(|v| !v.as_str().unwrap_or("").starts_with("Air")),
        "inactive Air PML regions must be excluded from add_pml_conditions: {added:?}"
    );
    assert!(
        added.iter().any(|v| v.as_str().unwrap_or("").starts_with("Sapphire.pml_")),
        "expected Sapphire.pml_* conditions to be added: {added:?}"
    );

    let chk = ok(&mut e, "check_project", json!({}));
    let lint_errors: Vec<_> = chk["lint"]["findings"]
        .as_array()
        .map(|a| a.iter().filter(|x| x["severity"] == "error").cloned().collect())
        .unwrap_or_default();
    assert!(lint_errors.is_empty(), "expected zero lint errors after active PML conditions, got: {lint_errors:?}");

    ok(&mut e, "solve_run", json!({}));
    let info = ok(&mut e, "result_info", json!({ "physics": "sms" }));
    let pml_regs: Vec<&str> = info[0]["pml_regions"]
        .as_array()
        .expect("pml_regions in result_info")
        .iter()
        .filter_map(|v| v.as_str())
        .collect();
    assert!(
        !pml_regs.is_empty() && pml_regs.iter().all(|r| !r.starts_with("Air")),
        "expected active Sapphire PML regions without Air: {pml_regs:?}"
    );
}

#[test]
fn ws23_ems_allow_orphan_pml_and_auto_pml_opt_ins_work() {
    let mut e = Engine::new();
    ok(&mut e, "project_new", json!({ "title": "ems-pml-optins", "dim": 2, "h": 1.5e-7 }));
    ok(&mut e, "add_rect", json!({ "name": "box", "min": [-1.5e-6, -1.5e-6], "max": [1.5e-6, 1.5e-6] }));
    ok(&mut e, "add_rect", json!({ "name": "core", "min": [-2.5e-7, -1.1e-7], "max": [2.5e-7, 1.1e-7] }));
    ok(
        &mut e,
        "add_overlay",
        json!({
            "name": "regions",
            "regions": [
                { "name": "Air", "input": "box" },
                { "name": "Si", "input": "core" }
            ]
        }),
    );
    ok(&mut e, "add_absorbing_layer", json!({ "name": "pml", "thickness": 4e-7, "layers": 3.0 }));
    ok(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "modes",
            "study_params": { "freq": 1.934e14, "n_modes": 1, "n_target": 2.5 },
            "order": 1
        }),
    );
    ok(&mut e, "set_material", json!({ "physics": "ems", "region": "Air*", "material": "air" }));
    ok(&mut e, "set_material", json!({ "physics": "ems", "region": "Si*", "material": "silicon" }));

    // 1. Default without add_pml_conditions or auto_pml errors pre-solve.
    let err = e.call("solve_run", &json!({})).unwrap_err().to_string();
    assert!(err.contains("add_pml_conditions(physics=\"ems\""), "{err}");

    // 2. Explicit auto_pml=true populates active PML conditions and solves cleanly.
    ok(&mut e, "set_physics_params", json!({ "physics": "ems", "params": { "auto_pml": true } }));
    ok(&mut e, "solve_run", json!({}));

    // 3. Explicit allow_orphan_pml=true downgrades zero-BC error to warning rather than error.
    ok(
        &mut e,
        "set_physics_params",
        json!({ "physics": "ems", "params": { "auto_pml": false, "allow_orphan_pml": true } }),
    );
    let chk = ok(&mut e, "check_project", json!({}));
    let orphan_warns: Vec<_> = chk["lint"]["findings"]
        .as_array()
        .map(|a| a.iter().filter(|x| x["code"] == "orphan_pml_regions").cloned().collect())
        .unwrap_or_default();
    assert!(
        orphan_warns.iter().all(|w| w["severity"] != "error"),
        "allow_orphan_pml must downgrade orphan_pml_regions from error to warning: {orphan_warns:?}"
    );
}
