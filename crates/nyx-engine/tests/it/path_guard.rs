// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The path guard (productivity plan S4, ADR [89]): with a root set, no command reads or writes a file outside it, and no command of the catalog
//! takes a path-like argument the guard does not know about.

use nyx_engine::path_guard::PATH_ARGS;
use nyx_engine::Engine;
use serde_json::json;
use std::path::PathBuf;

fn temp_root(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("nyx-guard-test-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// A command added to the catalog with an argument that names a file or a folder must be listed in `PATH_ARGS`, or a script could use it to leave the root.
#[test]
fn every_path_like_argument_of_the_catalog_is_guarded() {
    let e = Engine::new();
    let mut unguarded = Vec::new();
    for c in e.catalog() {
        let Some(props) = c.schema.get("properties").and_then(|p| p.as_object()) else { continue };
        for (key, def) in props {
            // Primitive numbers, booleans, and nullable primitives cannot carry filesystem paths (e.g. `bcs_surface_impedance.mean_free_path`, `set_output.max_workspace_gb`).
            let is_primitive = match def.get("type") {
                Some(serde_json::Value::String(s)) => {
                    matches!(s.as_str(), "number" | "integer" | "boolean")
                }
                Some(serde_json::Value::Array(arr)) => {
                    !arr.is_empty()
                        && arr.iter().all(|v| matches!(v.as_str(), Some("number" | "integer" | "boolean" | "null")))
                }
                _ => false,
            };
            if is_primitive {
                continue;
            }
            let doc = def.get("description").and_then(|d| d.as_str()).unwrap_or("").to_lowercase();
            // whole words of the name (`profile` is not a file), and words in the description that say a file or a folder is meant
            let words: Vec<String> = key.to_lowercase().split('_').map(str::to_string).collect();
            let pathlike = ["path", "file", "folder", "dir", "directory", "filename", "workspace"]
                .iter()
                .any(|w| words.iter().any(|k| k == w))
                || doc.contains("file path")
                || doc.contains("folder")
                || doc.contains("directory");
            if pathlike && !PATH_ARGS.contains(&key.as_str()) {
                unguarded.push(format!("{}.{key} ({doc})", c.name));
            }
        }
    }
    assert!(
        unguarded.is_empty(),
        "path-like arguments the guard does not know: {unguarded:?}; add the name to PATH_ARGS"
    );
    // and the listed names are really used
    let named: Vec<String> = e
        .catalog()
        .iter()
        .flat_map(|c| {
            c.schema
                .get("properties")
                .and_then(|p| p.as_object())
                .map(|p| p.keys().cloned().collect::<Vec<_>>())
                .unwrap_or_default()
        })
        .collect();
    for k in PATH_ARGS {
        assert!(named.iter().any(|n| n == k), "PATH_ARGS names `{k}` but no command takes it");
    }
}

#[test]
fn a_command_cannot_write_outside_the_root() {
    let root = temp_root("write");
    let outside = temp_root("write-outside");
    let mut e = Engine::new();
    e.call("project_new", &json!({ "dim": 2, "title": "guard" })).unwrap();
    e.set_path_root(Some(&root)).unwrap();

    // a relative path lands in the root
    e.call("project_save", &json!({ "path": "model.nyx.json" })).unwrap();
    assert!(root.join("model.nyx.json").exists());

    // out by .., by an absolute path
    let up = e.call("project_save", &json!({ "path": "../escaped.nyx.json" })).unwrap_err().to_string();
    assert!(up.contains("project_save") && up.contains("path"), "{up}");
    let target = outside.join("abs.nyx.json");
    assert!(e.call("project_save", &json!({ "path": target.to_str().unwrap() })).is_err());
    assert!(!target.exists(), "the command ran although the path was refused");
    assert!(!root.parent().unwrap().join("escaped.nyx.json").exists());

    // a folder argument is guarded the same way
    assert!(e.call("store_open", &json!({ "folder": outside.to_str().unwrap() })).is_err());

    // reading: a file outside the root is not opened (including `import_gds`)
    std::fs::write(outside.join("secret.nyx.json"), "{}").unwrap();
    assert!(e.call("project_open", &json!({ "path": outside.join("secret.nyx.json").to_str().unwrap() })).is_err());
    std::fs::write(outside.join("secret.gds"), b"\0\x06\0\x02\x02\x58").unwrap();
    assert!(e
        .call(
            "import_gds",
            &json!({ "path": outside.join("secret.gds").to_str().unwrap(), "layers": { "gnd": [1, 0] } }),
        )
        .is_err());
    assert!(e.call("import_gds", &json!({ "path": "../escaped.gds", "layers": { "gnd": [1, 0] } })).is_err());

    // and with the guard off the same command works
    e.set_path_root(None).unwrap();
    e.call("project_save", &json!({ "path": target.to_str().unwrap() })).unwrap();
    assert!(target.exists());

    let _ = std::fs::remove_dir_all(&root);
    let _ = std::fs::remove_dir_all(&outside);
}

#[test]
fn sweep_point_commands_and_nested_args_are_confined() {
    let root = temp_root("sweep");
    let outside = temp_root("sweep-outside");
    let outside_mat = outside.join("secret.toml");
    std::fs::write(&outside_mat, "eps_r = 2.0\n").unwrap();

    let mut e = Engine::new();
    e.call("project_new", &json!({ "dim": 2, "title": "sweep-guard" })).unwrap();
    e.set_path_root(Some(&root)).unwrap();

    // Even inside sweep points, import_gds and import_material are blocked, and nested path args outside root fail.
    assert!(e
        .call(
            "sweep_run",
            &json!({
                "points": [{ "label": "p0", "edits": [{ "cmd": "import_material", "args": { "path": outside_mat.to_str().unwrap() } }] }]
            }),
        )
        .is_err());
    assert!(e
        .call(
            "sweep_run",
            &json!({
                "points": [{ "label": "p0", "edits": [{ "cmd": "import_gds", "args": { "path": "../outside.gds", "layers": { "g": [1, 0] } } }] }]
            }),
        )
        .is_err());

    // Nested checkpoint_path / path inside series or sampling must not bypass path_root.
    assert!(e
        .call(
            "sweep_run",
            &json!({
                "series": [{ "edits": [{ "cmd": "set_param", "args": { "name": "x", "value": 1.0, "path": outside_mat.to_str().unwrap() } }] }]
            }),
        )
        .is_err());

    let _ = std::fs::remove_dir_all(&root);
    let _ = std::fs::remove_dir_all(&outside);
}

#[test]
fn post_analysis_commands_take_no_path_args() {
    let e = Engine::new();
    let catalog = e.catalog();
    for cmd_name in nyx_engine::queue::POST_ANALYSIS_CMDS {
        if let Some(desc) = catalog.iter().find(|c| c.name == *cmd_name) {
            if let Some(props) = desc.schema.get("properties").and_then(|p| p.as_object()) {
                for key in props.keys() {
                    assert!(
                        !PATH_ARGS.contains(&key.as_str()),
                        "POST_ANALYSIS_CMDS entry '{cmd_name}' takes guarded path arg '{key}'"
                    );
                }
            }
        }
    }
}

#[test]
fn hostile_filenames_ads_reserved_stems_dangling_links_and_sidecar_escapes_are_refused() {
    use nyx_engine::path_guard::confine;

    let base = temp_root("sec07");
    let root = base.join("root");
    let root_b = base.join("root_b");
    let outside = base.join("outside");
    std::fs::create_dir_all(root.join("saved")).unwrap();
    std::fs::create_dir_all(&root_b).unwrap();
    std::fs::create_dir_all(&outside).unwrap();

    let mut e = Engine::new();
    e.call("project_new", &json!({ "dim": 2, "title": "sec07" })).unwrap();
    e.set_path_root(Some(&root)).unwrap();

    // Windows reserved stems, NTFS ADS colons, control chars, trailing dots/spaces
    for bad in [
        "con.json",
        "CON",
        "sub/prn.txt",
        "aux",
        "nul.h5",
        "com1.json",
        "lpt9.svg",
        "file.h5:stream",
        "sub/data.h5:hidden",
        "bad\x07name.json",
        "bad\x7fname.json",
        "sub/del\x7f.json",
        "trailing.",
        "trailing ",
    ] {
        assert!(confine(&root, bad).is_err(), "confine must reject {bad:?}");
        assert!(e.call("project_save", &json!({ "path": bad })).is_err(), "project_save must reject {bad:?}");
    }

    // Dangling leaf symlink / junction inside root must be refused
    #[cfg(unix)]
    {
        let dangling_leaf = root.join("dangling.json");
        std::os::unix::fs::symlink(outside.join("never_existed.json"), &dangling_leaf).unwrap();
        assert!(confine(&root, "dangling.json").is_err(), "dangling leaf symlink must be refused");
        assert!(e.call("project_save", &json!({ "path": "dangling.json" })).is_err());

        let dangling_dir = root.join("dangling_dir");
        std::os::unix::fs::symlink(outside.join("missing_dir"), &dangling_dir).unwrap();
        assert!(confine(&root, "dangling_dir/child.json").is_err());
    }
    #[cfg(windows)]
    {
        let doomed = base.join("doomed_target");
        std::fs::create_dir_all(&doomed).unwrap();
        let dangling_junc = root.join("dangling_junc");
        let status = std::process::Command::new("cmd")
            .args(["/C", "mklink", "/J"])
            .arg(&dangling_junc)
            .arg(&doomed)
            .output()
            .unwrap();
        assert!(status.status.success(), "mklink /J failed: {}", String::from_utf8_lossy(&status.stderr));
        std::fs::remove_dir(&doomed).unwrap();
        assert!(confine(&root, "dangling_junc").is_err(), "dangling leaf junction must be refused");
        assert!(confine(&root, "dangling_junc/child.json").is_err());
        assert!(e.call("project_save", &json!({ "path": "dangling_junc/child.json" })).is_err());
    }

    // Sidecar escape refusal: import_material `<folder>/<name>.toml` symlinked outside root
    let rii = "REFERENCES: \"Synthetic\"\nDATA:\n  - type: formula 1\n    wavelength_range: 1.0 2.0\n    coefficients: 0 10.6684293 0.301516485 0.0030434748 1.13475115\n";
    let mat_sidecar = root.join("saved").join("evil_mat.toml");
    #[cfg(unix)]
    std::os::unix::fs::symlink(outside.join("pwned.toml"), &mat_sidecar).unwrap();
    #[cfg(windows)]
    {
        let status = std::process::Command::new("cmd")
            .args(["/C", "mklink", "/J"])
            .arg(&mat_sidecar)
            .arg(&outside)
            .output()
            .unwrap();
        assert!(status.status.success());
    }
    assert!(
        e.call("import_material", &json!({ "name": "evil_mat", "format": "rii", "content": rii, "folder": "saved" }),)
            .is_err(),
        "import_material must refuse sidecar link escaping root"
    );
    assert!(!outside.join("pwned.toml").exists());

    // SEC-24: `extends` injection must be refused before TOML rendering
    assert!(
        e.call(
            "import_material",
            &json!({ "name": "good_mat", "format": "rii", "content": rii, "extends": "silicon\"\n[optical]\nn = 99" }),
        )
        .is_err(),
        "import_material must reject TOML-injecting extends"
    );

    // Sidecar escape refusal: export_results `.xdmf` sidecar symlinked outside root
    #[cfg(feature = "hdf5")]
    {
        let example = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples/01_capacitor.nyx.json");
        let mut solve_e = Engine::new();
        solve_e.call("project_open", &json!({ "path": example.to_string_lossy() })).unwrap();
        solve_e.call("solve_run", &json!({ "isolate": false })).unwrap();
        solve_e.set_path_root(Some(&root)).unwrap();
        let xdmf_sidecar = root.join("escaped.xdmf");
        #[cfg(unix)]
        std::os::unix::fs::symlink(outside.join("pwned.xdmf"), &xdmf_sidecar).unwrap();
        #[cfg(windows)]
        {
            let status = std::process::Command::new("cmd")
                .args(["/C", "mklink", "/J"])
                .arg(&xdmf_sidecar)
                .arg(&outside)
                .output()
                .unwrap();
            assert!(status.status.success());
        }
        assert!(
            solve_e.call("export_results", &json!({ "path": "escaped.h5", "write_xdmf": true })).is_err(),
            "export_results must refuse when .xdmf sidecar is a link"
        );
        assert!(!root.join("escaped.h5").exists(), "results.h5 must not be written when .xdmf sidecar is refused");
        assert!(!outside.join("pwned.xdmf").exists());
    }

    // Multiple roots via set_path_roots: allows inside either root, rejects outside both
    e.set_path_roots(vec![root.clone(), root_b.clone()]).unwrap();
    assert_eq!(e.path_roots().len(), 2);
    assert!(e.path_root().is_some());
    e.call("project_save", &json!({ "path": "in_first.nyx.json" })).unwrap();
    assert!(root.join("in_first.nyx.json").is_file());
    let in_b = root_b.join("in_second.nyx.json");
    e.call("project_save", &json!({ "path": in_b.to_str().unwrap() })).unwrap();
    assert!(in_b.is_file());
    let out_file = outside.join("nope.nyx.json");
    assert!(e.call("project_save", &json!({ "path": out_file.to_str().unwrap() })).is_err());
    assert!(!out_file.exists());

    let _ = std::fs::remove_dir_all(&base);
}
