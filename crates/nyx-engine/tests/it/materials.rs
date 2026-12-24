// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Materials, analysis and a sized mesh through engine commands alone: a silicon wire in oxide is built from geometry commands, its
//! materials are named library files (silicon and silica, Sellmeier or tabulated models evaluated at the study wavelength), it is solved
//! with the real `ems` physics and its modes are analysed. Nothing here names a physics type or a solver.

use nyx_engine::Engine;
use serde_json::{json, Value};

fn wire(e: &mut Engine) {
    for (cmd, args) in [
        ("project_new", json!({ "title": "wire", "h": 1.0e-7 })),
        ("add_rect", json!({ "name": "box", "min": [-2.5e-6, -2e-6], "max": [2.5e-6, 0.0] })),
        ("add_rect", json!({ "name": "clad", "min": [-2.5e-6, 0.0], "max": [2.5e-6, 1.5e-6] })),
        ("add_rect", json!({ "name": "core", "min": [-2.5e-7, 0.0], "max": [2.5e-7, 3e-7] })),
        (
            "add_overlay",
            json!({ "name": "regions", "regions": [
            { "name": "BOX", "input": "box" }, { "name": "clad", "input": "clad" }, { "name": "Si", "input": "core" } ] }),
        ),
        (
            "add_physics",
            json!({ "physics": "ems", "study": "modes", "study_params": { "freq": 299792458.0 / 1.55e-6, "n_target": 2.9, "n_modes": 3 }, "order": 2 }),
        ),
        ("set_material", json!({ "physics": "ems", "region": "BOX", "material": "silica" })),
        ("set_material", json!({ "physics": "ems", "region": "clad", "material": "silica" })),
        ("set_material", json!({ "physics": "ems", "region": "Si", "material": "silicon" })),
    ] {
        e.call(cmd, &args).unwrap_or_else(|err| panic!("{cmd}: {err}"));
    }
}

#[test]
fn a_wire_with_library_materials_solves_and_its_modes_are_analysed() {
    let mut e = Engine::new();
    assert!(
        e.library().unwrap().names().contains(&"silicon".to_string()),
        "the library of the repository is found: {:?}",
        e.library_notes
    );
    wire(&mut e);
    e.call("set_mesh", &json!({ "h": 1.2e-7, "adapt_scale": 0.4 })).unwrap();
    let r = e.call("solve_run", &json!({})).unwrap_or_else(|err| panic!("solve: {err}"));
    assert_eq!(r["results"][0]["physics"], "ems", "{r}");
    let info = e.call("result_info", &json!({ "physics": "ems" })).unwrap();
    let neff = info[0]["solutions"][0]["eigenvalue"][0].as_f64().expect("a mode with an effective index");
    // 500 x 300 nm silicon wire in oxide at 1550 nm: the documented TE0 index is 2.67 (silicon 3.4757, silica 1.444)
    assert!((neff - 2.67).abs() < 0.03, "TE0 effective index {neff}");

    let a = e.call("analyse", &json!({ "analysis": "polarization", "physics": "ems" })).unwrap();
    assert_eq!(a["analysis"], "polarization");
    let first = &a["rows"][0]["report"];
    assert!(first["class"].as_str().unwrap().contains("TE"), "the fundamental mode is quasi-TE: {first}");
    let typed = e.polarization("ems").unwrap();
    assert_eq!(typed.rows.len(), a["rows"].as_array().unwrap().len());
}

#[test]
fn a_material_the_project_carries_can_extend_a_library_material() {
    let mut e = Engine::new();
    let text = "extends = \"silica\"\nname = \"doped\"\n[optical]\nmodel = \"constant\"\nn = 1.50\n";
    let m = e.add_material("doped", text).unwrap();
    assert_eq!(m["name"], "doped");
    assert!(e.library().unwrap().names().contains(&"doped".to_string()));
    assert!(e.add_material("bad", "[optical]\nmodel = \"nonsense\"\n").is_err());
    e.remove_material("doped").unwrap();
    assert!(!e.library().unwrap().names().contains(&"doped".to_string()));
}

#[test]
fn a_physics_sized_mesh_is_finer_where_the_waves_are_short() {
    let mut e = Engine::new();
    wire(&mut e);
    e.call("set_mesh", &json!({ "h": 4e-7 })).unwrap();
    let coarse = e.call("mesh_build", &json!({})).unwrap()["mesh"]["cells"].as_u64().unwrap();
    e.call("set_mesh", &json!({ "physics_sizing": true })).unwrap();
    let sized: Value = e.call("mesh_build", &json!({})).unwrap();
    assert!(sized["mesh"]["cells"].as_u64().unwrap() > coarse, "sizing from the waves refines the mesh: {sized}");
}

#[test]
fn library_list_and_describe_expose_comparative_descriptions() {
    let mut e = Engine::new();
    let list = e.call("list_materials", &json!({})).unwrap();
    let rows = list.as_array().unwrap();
    let si = rows.iter().find(|r| r["name"] == "silicon").expect("silicon in list");
    assert!(si["description"].as_str().is_some_and(|s| !s.is_empty()), "{si}");
    let si_desc = e.call("describe_material", &json!({ "name": "silicon" })).unwrap();
    assert_eq!(si["thermal"], si_desc["thermal"], "{si}");
    assert_eq!(si["electrical"], si_desc["electrical"], "{si}");
    assert!(si["thermal"].is_boolean(), "{si}");
    assert!(si["electrical"].is_boolean(), "{si}");
    let salz = e.call("describe_material", &json!({ "name": "silicon_salzberg" })).unwrap();
    assert!(salz["description"].as_str().is_some_and(|s| s.contains("Salzberg")), "{salz}");
}

#[test]
fn remote_catalog_and_offline_import_material_work_and_respect_path_guard() {
    let mut e = Engine::new();
    let all = e.call("list_remote_materials", &json!({})).unwrap();
    let items = all.as_array().unwrap();
    assert!(items.len() >= 20, "expected curated catalog entries: {items:?}");
    let photonics = e.call("list_remote_materials", &json!({ "domain": "photonics" })).unwrap();
    assert!(photonics.as_array().unwrap().iter().all(|r| r["domain"] == "photonics"));
    assert!(e.call("list_remote_materials", &json!({ "domain": "nonsense" })).is_err());

    let root = std::env::temp_dir().join(format!("nyx-engine-import-test-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    let save_dir = root.join("saved");
    std::fs::create_dir_all(&save_dir).unwrap();
    e.set_path_root(Some(&root)).unwrap();

    // Escaping folder must be refused by path_guard before any file is written.
    let rii = "REFERENCES: \"Synthetic test\"\nDATA:\n  - type: formula 1\n    wavelength_range: 1.0 2.0\n    coefficients: 0 10.6684293 0.301516485 0.0030434748 1.13475115\n";
    assert!(
        e.call(
            "import_material",
            &json!({ "name": "si_synth", "format": "rii", "content": rii, "extends": "silicon", "folder": "../escaped" }),
        )
        .is_err()
    );

    // Valid import extending `silicon`, added to project and written inside `root`.
    let out = e
        .call(
            "import_material",
            &json!({
                "name": "si_synth",
                "format": "rii",
                "content": rii,
                "description": "Synthetic Sellmeier Si variant extending silicon",
                "extends": "silicon",
                "add_to_project": true,
                "folder": "saved"
            }),
        )
        .unwrap();
    assert_eq!(out["name"], "si_synth");
    assert_eq!(out["added_to_project"], true);
    assert!(save_dir.join("si_synth.toml").is_file(), "TOML should be written into root/saved");
    assert!(e.library().unwrap().names().contains(&"si_synth".to_string()));
    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn user_workspace_materials_overlay_bundled_library_without_hiding_it() {
    let ws = std::env::temp_dir().join(format!("nyx-engine-mat-overlay-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&ws);
    let user_mats = ws.join("materials");
    std::fs::create_dir_all(&user_mats).unwrap();
    std::fs::write(
        user_mats.join("custom_si.toml"),
        "extends = \"silicon\"\nname = \"custom_si\"\ndescription = \"User workspace overlay material\"\n",
    )
    .unwrap();

    // Point NYX_WORKSPACE at our scratch workspace and reload default dirs.
    let prev = std::env::var_os("NYX_WORKSPACE");
    std::env::set_var("NYX_WORKSPACE", &ws);
    let (lib, notes) = nyx_engine::materials::load_library(&nyx_engine::materials::default_dirs());
    match prev {
        Some(v) => std::env::set_var("NYX_WORKSPACE", v),
        None => std::env::remove_var("NYX_WORKSPACE"),
    }

    assert!(lib.get("silicon").is_some(), "bundled silicon must remain visible: {notes:?}");
    assert!(lib.get("silica").is_some(), "bundled silica must remain visible: {notes:?}");
    let custom = lib.get("custom_si").expect("user overlay material custom_si should load");
    assert_eq!(custom.description.as_deref(), Some("User workspace overlay material"));
    let _ = std::fs::remove_dir_all(&ws);
}

#[test]
fn evaluate_material_rotates_piezoelectric_tensors_by_bunge_euler_angles() {
    let e = Engine::new();
    let v0 = e.evaluate_material("aluminum_nitride", None, None, None, None, None, None, None).unwrap();
    let vr =
        e.evaluate_material("aluminum_nitride", None, None, None, None, None, None, Some([0.0, 90.0, 0.0])).unwrap();
    // 90 deg rotation around X maps crystal Z (index 2) -> global -Y (index 1).
    let ce0_33 = v0["piezoelectric"]["c_e_pa"][2][2].as_f64().unwrap();
    let cer_22 = vr["piezoelectric"]["c_e_pa"][1][1].as_f64().unwrap();
    assert!((ce0_33 - cer_22).abs() / ce0_33 < 1e-12, "rotated C^E mismatch: {ce0_33} vs {cer_22}");

    let e0_33 = v0["piezoelectric"]["e_c_m2"][2][2].as_f64().unwrap();
    let er_22 = vr["piezoelectric"]["e_c_m2"][1][1].as_f64().unwrap();
    assert!((er_22 + e0_33).abs() < 1e-12, "expected rotated e_22 = -e_33 ({e0_33}), got {er_22}");
}

#[test]
fn mp_ssrf_with_env_key_probe() {
    if std::env::var_os("NYX_TEST_MP_SSRF_PROBE").is_none() {
        return;
    }
    let mut e = Engine::new();
    let err_mp = e
        .fetch_material_with_key("mp", Some("https://evil.example/"), Some("bad_mp"), None, None, false, None, None)
        .unwrap_err()
        .to_string();
    assert!(err_mp.contains("arbitrary URL targets are not allowed"), "{err_mp}");

    let err_rii_env = e
        .fetch_material_with_key(
            "rii",
            Some("https://raw.githubusercontent.com/polyanskiy/refractiveindex.info-database/main/database/data/main/Si/nk/Green-2008.yml"),
            Some("si_env"),
            None,
            None,
            false,
            None,
            None,
        )
        .unwrap_err()
        .to_string();
    assert!(err_rii_env.contains("MP_API_KEY"), "{err_rii_env}");
}

#[test]
fn material_fetch_blocks_ssrf_exfiltration_script_network_and_windows_reserved_names() {
    let mut e = Engine::new();
    let rii = "REFERENCES: \"Synthetic test\"\nDATA:\n  - type: formula 1\n    wavelength_range: 1.0 2.0\n    coefficients: 0 10.6684293 0.301516485 0.0030434748 1.13475115\n";

    // Reserved Windows device names & colons rejected across import and fetch
    for bad in ["CON", "con", "NUL", "PRN", "AUX", "COM1", "LPT9", "foo:bar", "../escape"] {
        let err = e.import_material(bad, "rii", rii, None, None, false, None).unwrap_err().to_string();
        assert!(err.contains("reserved") || err.contains("[A-Za-z0-9_-]+"), "{bad}: {err}");
        let err = e
            .fetch_material("rii", Some("main/Si/Salzberg"), Some(bad), None, None, false, None)
            .unwrap_err()
            .to_string();
        assert!(err.contains("reserved") || err.contains("[A-Za-z0-9_-]+"), "{bad}: {err}");
    }

    // Arbitrary URL rejected for `source = "mp"` or when `api_key` is present, and host allowlist enforced
    let err = e
        .fetch_material_with_key(
            "mp",
            Some("https://evil.example/"),
            Some("evil_mp"),
            None,
            None,
            false,
            None,
            Some("k"),
        )
        .unwrap_err()
        .to_string();
    assert!(err.contains("arbitrary URL"), "{err}");

    let err = e
        .fetch_material_with_key(
            "rii",
            Some("https://evil.example/si.yml"),
            Some("evil_rii"),
            None,
            None,
            false,
            None,
            None,
        )
        .unwrap_err()
        .to_string();
    assert!(err.contains("allowlist"), "{err}");

    let err = e
        .fetch_material_with_key(
            "rii",
            Some("https://raw.githubusercontent.com/polyanskiy/refractiveindex.info-database/main/database/data/main/Si/nk/Green-2008.yml"),
            Some("si_keyed"),
            None,
            None,
            false,
            None,
            Some("secret-key"),
        )
        .unwrap_err()
        .to_string();
    assert!(err.contains("API key"), "{err}");

    // Subprocess probe with MP_API_KEY set in env
    let out = std::process::Command::new(std::env::current_exe().unwrap())
        .args(["--exact", "materials::mp_ssrf_with_env_key_probe", "--nocapture"])
        .env("NYX_TEST_MP_SSRF_PROBE", "1")
        .env("MP_API_KEY", "secret-mp-env-key")
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "MP_API_KEY SSRF probe failed:\nstdout: {}\nstderr: {}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );

    // Sandboxed script mode (`path_root` set) denies outbound network commands while offline catalog search still works
    let root = std::env::temp_dir().join(format!("nyx-mat-fetch-sandbox-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).unwrap();
    e.set_path_root(Some(&root)).unwrap();

    let err_fetch = e.call("fetch_material", &json!({ "source": "si_green_2008" })).unwrap_err().to_string();
    assert!(err_fetch.contains("sandboxed") || err_fetch.contains("path_root"), "{err_fetch}");

    let err_live = e.call("search_remote_materials", &json!({ "query": "Si", "live": true })).unwrap_err().to_string();
    assert!(err_live.contains("sandboxed") || err_live.contains("path_root"), "{err_live}");

    let offline = e.call("search_remote_materials", &json!({ "query": "si_green", "live": false })).unwrap();
    assert!(!offline["catalog_matches"].as_array().unwrap().is_empty());

    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn nyx_materials_env_and_default_dirs_work_in_cargo_tree_while_rejecting_symlink_saves() {
    let root = nyx_engine::path_guard::create_private_temp_dir("nyx-mat-integ").unwrap();
    let custom = root.join("env_mats");
    std::fs::create_dir_all(&custom).unwrap();
    std::fs::write(
        custom.join("env_test_mat.toml"),
        "format = 2\nname = \"env_test_mat\"\ndescription = \"Loaded via NYX_MATERIALS\"\n[optical]\nmodel = \"constant\"\nn = 1.50\n",
    )
    .unwrap();
    let (lib, notes) = nyx_engine::materials::load_library(std::slice::from_ref(&custom));
    assert!(lib.get("env_test_mat").is_some(), "notes: {notes:?}");

    // End-to-end check that import_material refuses writing into a symlink/junction folder.
    let outside = root.join("outside");
    std::fs::create_dir_all(&outside).unwrap();
    let linked = root.join("linked_mats");
    #[cfg(unix)]
    std::os::unix::fs::symlink(&outside, &linked).unwrap();
    #[cfg(windows)]
    {
        let st =
            std::process::Command::new("cmd").args(["/C", "mklink", "/J"]).arg(&linked).arg(&outside).output().unwrap();
        assert!(st.status.success(), "mklink failed: {}", String::from_utf8_lossy(&st.stdout));
    }
    let mut e = Engine::new();
    let rii = "REFERENCES: \"Synthetic test\"\nDATA:\n  - type: formula 1\n    wavelength_range: 1.0 2.0\n    coefficients: 0 10.6684293 0.301516485 0.0030434748 1.13475115\n";
    let err = e.import_material("si_link_test", "rii", rii, None, None, false, Some(&linked)).unwrap_err().to_string();
    assert!(err.contains("symbolic link") || err.contains("link"), "{err}");
    assert!(!outside.join("si_link_test.toml").exists());

    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn load_library_overlays_higher_priority_dirs_without_hiding_bundled_and_survives_broken_file() {
    let root = nyx_engine::path_guard::create_private_temp_dir("nyx-mat-dir-overlay").unwrap();
    let bundled = root.join("bundled");
    let custom = root.join("custom");
    std::fs::create_dir_all(&bundled).unwrap();
    std::fs::create_dir_all(&custom).unwrap();

    std::fs::write(
        bundled.join("silicon.toml"),
        "format = 2\nkind = \"semiconductor\"\ndensity = \"2329 kg/m^3\"\n[optical]\nmodel = \"constant\"\nn = 3.48\n",
    )
    .unwrap();
    std::fs::write(
        bundled.join("silica.toml"),
        "format = 2\nkind = \"dielectric\"\ndensity = \"2203 kg/m^3\"\n[optical]\nmodel = \"constant\"\nn = 1.44\n",
    )
    .unwrap();
    std::fs::write(bundled.join("bad_bundled.toml"), "format = 2\ndensity = 123\n").unwrap();

    std::fs::write(
        custom.join("my_si.toml"),
        "format = 2\nextends = \"silicon\"\ndescription = \"Custom overlay silicon\"\n",
    )
    .unwrap();
    std::fs::write(custom.join("bad_custom.toml"), "not = [valid toml").unwrap();

    let (lib, notes) = nyx_engine::materials::load_library(&[custom.clone(), bundled.clone()]);
    assert!(lib.get("silicon").is_some(), "bundled silicon must remain visible: {notes:?}");
    assert!(lib.get("silica").is_some(), "bundled silica must remain visible: {notes:?}");
    let custom_mat = lib.get("my_si").expect("custom overlay extending bundled silicon should load");
    assert_eq!(custom_mat.density, Some(2329.0));
    assert_eq!(custom_mat.description.as_deref(), Some("Custom overlay silicon"));
    assert!(notes.iter().any(|n| n.contains("bad_bundled")), "notes: {notes:?}");
    assert!(notes.iter().any(|n| n.contains("bad_custom")), "notes: {notes:?}");

    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn library_resilient_and_save_material_toml_work() {
    let mut e = Engine::new();
    let mut proj = e.project().clone();
    proj.materials.insert("good_proj".into(), "format = 2\nextends = \"silicon\"\ndescription = \"ok\"\n".into());
    proj.materials.insert("bad_proj".into(), "format = 2\ndensity = 100\n".into());
    e.set_project(proj);

    assert!(e.library().is_err(), "strict library() still rejects invalid project material");
    let (rows, errs) = e.list_materials_resilient();
    let arr = rows.as_array().unwrap();
    assert!(arr.iter().any(|r| r["name"] == "silicon"), "bundled silicon remains listed");
    assert!(arr.iter().any(|r| r["name"] == "good_proj"), "valid project material remains listed");
    assert!(!arr.iter().any(|r| r["name"] == "bad_proj"), "broken project material excluded");
    assert_eq!(errs.len(), 1, "{errs:?}");
    assert!(errs[0].contains("bad_proj") || errs[0].contains("density"), "{}", errs[0]);

    let root = nyx_engine::path_guard::create_private_temp_dir("nyx-mat-save-toml").unwrap();
    let save_dir = root.join("saved");
    std::fs::create_dir_all(&save_dir).unwrap();
    let saved_path = e
        .save_material_toml(
            "saved_custom",
            "format = 2\nextends = \"silicon\"\ndescription = \"Saved TOML\"\n",
            &save_dir,
        )
        .unwrap();
    assert_eq!(saved_path, save_dir.join("saved_custom.toml"));
    assert!(saved_path.is_file());

    let bad_err = e.save_material_toml("bad_save", "format = 2\ndensity = 42\n", &save_dir).unwrap_err().to_string();
    assert!(bad_err.contains("no unit"), "{bad_err}");
    assert!(!save_dir.join("bad_save.toml").exists());

    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn wave4_packaging_and_ferroelectric_materials_evaluate_and_missing_notes_surface() {
    let mut e = Engine::new();
    for name in ["molybdenum", "tungsten", "ruthenium", "fr4", "mold_compound", "sac305_solder"] {
        let desc = e.call("describe_material", &json!({ "name": name })).unwrap_or_else(|err| panic!("{name}: {err}"));
        assert_eq!(desc["name"], name);
        let ev = e
            .call("evaluate_material", &json!({ "name": name, "temperature": 293.15, "frequency": 1.0e9 }))
            .unwrap_or_else(|err| panic!("eval {name}: {err}"));
        assert!(ev.is_object(), "{name}: {ev}");
    }

    let bto = e
        .call("evaluate_material", &json!({ "name": "barium_titanate", "wavelength": 1.55e-6, "temperature": 298.15 }))
        .unwrap();
    assert!(bto["optical"].is_object(), "{bto}");
    assert!(bto["piezoelectric"].is_object(), "{bto}");
    assert!(bto["electro_optic"].is_object(), "{bto}");

    let mut broken = Engine::new();
    broken.library_notes.push("broken_custom.toml: expected unit for density".to_string());
    let err_desc = broken.call("describe_material", &json!({ "name": "broken_custom" })).unwrap_err().to_string();
    assert!(err_desc.contains("broken_custom.toml") && err_desc.contains("expected unit"), "{err_desc}");

    let err_eval = broken.call("evaluate_material", &json!({ "name": "broken_custom" })).unwrap_err().to_string();
    assert!(err_eval.contains("broken_custom.toml") && err_eval.contains("expected unit"), "{err_eval}");
}

#[test]
fn set_material_names_the_property_it_cannot_read() {
    let mut e = Engine::new();
    e.call("project_new", &json!({ "title": "t", "dim": 2 })).unwrap();
    e.call("add_rect", &json!({ "name": "r", "min": [0, 0], "max": [1, 1] })).unwrap();
    e.call("add_physics", &json!({ "physics": "sms", "study": "static" })).unwrap();
    let c = vec![vec![1.0; 6]; 6];
    let err = e
        .call("set_material", &json!({ "physics": "sms", "region": "r", "material": { "rho": 2330.0, "C": c } }))
        .unwrap_err()
        .to_string();
    assert!(err.contains("'C'") && err.contains("add_material"), "{err}");
}
