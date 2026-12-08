// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Integration tests for `export_step`, `export_vtu`, `export_glb`, and `export_gds`.

use femcore::mesh::io::vtu::decode_vtk_zlib_base64;
use geom::gds::{import_gds_bytes, GdsImportOptions};
use geom::step_export::validate_step_bytes;
use nyx_engine::path_guard::PATH_ARGS;
use nyx_engine::{Access, Engine};
use serde_json::{json, Value};
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};

fn temp_dir(tag: &str) -> PathBuf {
    static NEXT: AtomicU64 = AtomicU64::new(0);
    let id = NEXT.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!("nyx_export_interop_{}_{}_{}", std::process::id(), id, tag));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn poly_area(ring: &[[f64; 2]]) -> f64 {
    let mut s = 0.0;
    for i in 0..ring.len() {
        let a = ring[i];
        let b = ring[(i + 1) % ring.len()];
        s += a[0] * b[1] - b[0] * a[1];
    }
    0.5 * s
}

fn extract_tag_content<'a>(xml: &'a str, marker: &str) -> &'a str {
    let start = xml.find(marker).expect("VTU marker missing") + marker.len();
    let close = xml[start..].find('>').expect("VTU tag close missing") + start + 1;
    let end = xml[close..].find("</DataArray>").expect("VTU DataArray close missing") + close;
    &xml[close..end]
}

#[test]
fn export_step_validates_ap242_and_ap214_outputs() {
    let dir = temp_dir("step");
    let mut e = Engine::new();
    e.call("project_new", &json!({ "dim": 3, "title": "StepDemo" })).unwrap();
    e.call("add_box", &json!({ "name": "block", "min": [0.0, 0.0, 0.0], "max": [0.02, 0.01, 0.005] })).unwrap();
    e.call("add_cylinder", &json!({ "name": "pin", "base": [0.01, 0.005, 0.0], "axis": "z", "r": 0.002, "h": 0.01 }))
        .unwrap();
    e.call(
        "add_overlay",
        &json!({
            "regions": [
                { "name": "block", "input": "block" },
                { "name": "pin", "input": "pin" }
            ]
        }),
    )
    .unwrap();

    for schema in ["ap242", "ap214"] {
        let out_path = dir.join(format!("model_{schema}.step"));
        let res = e
            .call(
                "export_step",
                &json!({
                    "path": out_path.to_string_lossy(),
                    "schema": schema,
                    "product_name": "res_block"
                }),
            )
            .unwrap();
        assert_eq!(res["schema"], schema);
        assert!(res["solid_count"].as_u64().unwrap() >= 2);
        assert!(res["analytic_faces"].as_u64().unwrap() >= 1);
        assert!(res["euler_chars"].is_object());

        let bytes = std::fs::read(&out_path).unwrap();
        assert_eq!(res["bytes"].as_u64().unwrap() as usize, bytes.len());
        let report = validate_step_bytes(&bytes).expect("exported STEP must validate");
        assert!(report.solid_count >= 2);
        assert_eq!(report.open_loops, 0);
        assert_eq!(report.non_opposite_shared_edges, 0);
    }

    assert!(e
        .call("export_step", &json!({ "path": dir.join("bad.step").to_string_lossy(), "schema": "ap203" }))
        .is_err());

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn export_vtu_compressed_ascii_p1_p2_and_fields_match() {
    let dir = temp_dir("vtu");
    let mut e = Engine::new();
    e.call("project_new", &json!({ "dim": 2, "title": "CapVtu", "h": 0.002 })).unwrap();
    e.call("add_rect", &json!({ "name": "box", "min": [0.0, 0.0], "max": [0.01, 0.005] })).unwrap();
    e.call("add_overlay", &json!({ "regions": [{ "name": "diel", "input": "box" }] })).unwrap();
    e.call("add_physics", &json!({ "physics": "dfs", "study": "electrostatic", "order": 1 })).unwrap();
    e.call("set_material", &json!({ "physics": "dfs", "region": "diel", "material": { "eps_r": 4.0 } })).unwrap();
    e.call("add_condition", &json!({ "physics": "dfs", "on": "plane(x = 0.0)", "kind": "ground", "params": {} }))
        .unwrap();
    e.call(
        "add_condition",
        &json!({ "physics": "dfs", "on": "plane(x = 0.01)", "kind": "potential", "params": { "value": 1.0 } }),
    )
    .unwrap();
    e.call("solve_run", &json!({ "isolate": false })).unwrap();

    let vtu_bin = dir.join("cap_bin.vtu");
    let vtu_asc = dir.join("cap_ascii.vtu");
    let vtu_p2 = dir.join("cap_p2.vtu");

    let r_bin = e
        .call(
            "export_vtu",
            &json!({
                "path": vtu_bin.to_string_lossy(),
                "physics": "dfs",
                "compressed": true,
                "p2": false,
                "include_quality": true
            }),
        )
        .unwrap();
    let r_asc = e
        .call(
            "export_vtu",
            &json!({
                "path": vtu_asc.to_string_lossy(),
                "physics": "dfs",
                "compressed": false,
                "p2": false,
                "include_quality": true
            }),
        )
        .unwrap();
    let r_p2 = e
        .call(
            "export_vtu",
            &json!({
                "path": vtu_p2.to_string_lossy(),
                "physics": "dfs",
                "compressed": false,
                "p2": true,
                "include_quality": true
            }),
        )
        .unwrap();

    assert_eq!(r_bin["compressed"], true);
    assert_eq!(r_asc["compressed"], false);
    assert_eq!(r_bin["p2"], false);
    assert_eq!(r_p2["p2"], true);
    assert!(r_p2["points"].as_u64().unwrap() > r_bin["points"].as_u64().unwrap());

    let fields: Vec<&str> = r_bin["fields"].as_array().unwrap().iter().filter_map(Value::as_str).collect();
    assert!(fields.contains(&"domain"));
    assert!(fields.contains(&"quality"));
    assert!(fields.contains(&"V"));

    let xml_bin = std::fs::read_to_string(&vtu_bin).unwrap();
    let xml_asc = std::fs::read_to_string(&vtu_asc).unwrap();
    assert!(xml_bin.contains("compressor=\"vtkZLibDataCompressor\""));

    // Verify compressed zlib round-trip matches ASCII for domain & V point data.
    let dom_bin_raw = decode_vtk_zlib_base64(extract_tag_content(&xml_bin, "Name=\"domain\"")).unwrap();
    let dom_bin: Vec<i32> = dom_bin_raw.as_chunks::<4>().0.iter().map(|&c| i32::from_le_bytes(c)).collect();
    let dom_asc: Vec<i32> =
        extract_tag_content(&xml_asc, "Name=\"domain\"").split_whitespace().map(|s| s.parse().unwrap()).collect();
    assert_eq!(dom_bin, dom_asc);

    let v_bin_raw = decode_vtk_zlib_base64(extract_tag_content(&xml_bin, "Name=\"V\"")).unwrap();
    let v_bin: Vec<f64> = v_bin_raw.as_chunks::<8>().0.iter().map(|&c| f64::from_le_bytes(c)).collect();
    let v_asc: Vec<f64> =
        extract_tag_content(&xml_asc, "Name=\"V\"").split_whitespace().map(|s| s.parse().unwrap()).collect();
    assert_eq!(v_bin, v_asc);
    assert!(v_bin.iter().all(|v| v.is_finite()));

    // 3D P2 ems cavity solve -> export_vtu verifies QuadraticTetra(24) + modal fields
    let mut e_ems = Engine::new();
    e_ems.call("project_new", &json!({ "dim": 3, "title": "CavVtu", "h": 0.04 })).unwrap();
    e_ems.call("add_box", &json!({ "name": "cav", "min": [0.0, 0.0, 0.0], "max": [0.1, 0.08, 0.05] })).unwrap();
    e_ems.call("add_overlay", &json!({ "regions": [{ "name": "fr4", "input": "cav" }] })).unwrap();
    e_ems
        .call(
            "add_physics",
            &json!({ "physics": "ems", "study": "cavity", "order": 2, "study_params": { "f_search": 1.5e9, "n_modes": 1 } }),
        )
        .unwrap();
    e_ems.call("set_material", &json!({ "physics": "ems", "region": "fr4", "material": { "eps_r": 4.3 } })).unwrap();
    e_ems.call("add_condition", &json!({ "physics": "ems", "on": "outer", "kind": "pec", "params": {} })).unwrap();
    e_ems.call("solve_run", &json!({ "isolate": false })).unwrap();

    let vtu_ems = dir.join("cavity_p2.vtu");
    let r_ems = e_ems
        .call(
            "export_vtu",
            &json!({ "path": vtu_ems.to_string_lossy(), "physics": "ems", "solution": 1, "compressed": false }),
        )
        .unwrap();
    assert_eq!(r_ems["p2"], true);
    let xml_ems = std::fs::read_to_string(&vtu_ems).unwrap();
    let types_ems: Vec<u8> =
        extract_tag_content(&xml_ems, "Name=\"types\"").split_whitespace().map(|s| s.parse().unwrap()).collect();
    assert!(!types_ems.is_empty());
    assert!(types_ems.iter().all(|&t| t == 24)); // VTK_QUADRATIC_TETRA = 24

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn export_glb_validates_binary_header_chunks_json_and_yup_transform() {
    let dir = temp_dir("glb");
    let mut e = Engine::new();
    e.call("project_new", &json!({ "dim": 3, "title": "GlbDemo", "h": 0.005 })).unwrap();
    e.call("add_box", &json!({ "name": "sub", "min": [0.0, 0.0, 0.0], "max": [0.01, 0.02, 0.005] })).unwrap();
    e.call("add_box", &json!({ "name": "air", "min": [-0.005, -0.005, 0.005], "max": [0.015, 0.025, 0.01] })).unwrap();
    e.call(
        "add_overlay",
        &json!({
            "regions": [
                { "name": "substrate", "input": "sub", "kind": "Material" },
                { "name": "air", "input": "air", "kind": "Void" }
            ]
        }),
    )
    .unwrap();

    for source in ["geometry", "mesh"] {
        let out_path = dir.join(format!("scene_{source}.glb"));
        let res = e
            .call(
                "export_glb",
                &json!({
                    "path": out_path.to_string_lossy(),
                    "source": source,
                    "z_scale": 1.0
                }),
            )
            .unwrap();
        assert!(res["triangles"].as_u64().unwrap() >= 12);
        assert_eq!(res["nodes"].as_u64().unwrap(), 1, "Void air should be filtered out");

        let bytes = std::fs::read(&out_path).unwrap();
        assert_eq!(res["bytes"].as_u64().unwrap() as usize, bytes.len());
        assert_eq!(bytes.len() % 4, 0, "GLB length must be 4-byte aligned");
        assert!(bytes.len() >= 28);

        let magic = u32::from_le_bytes(bytes[0..4].try_into().unwrap());
        let version = u32::from_le_bytes(bytes[4..8].try_into().unwrap());
        let total_len = u32::from_le_bytes(bytes[8..12].try_into().unwrap()) as usize;
        assert_eq!(magic, 0x4654_6C67);
        assert_eq!(version, 2);
        assert_eq!(total_len, bytes.len());

        let json_len = u32::from_le_bytes(bytes[12..16].try_into().unwrap()) as usize;
        let json_type = u32::from_le_bytes(bytes[16..20].try_into().unwrap());
        assert_eq!(json_type, 0x4E4F_534A);
        assert_eq!(json_len % 4, 0);
        let json_slice = &bytes[20..20 + json_len];
        let gltf: Value =
            serde_json::from_str(std::str::from_utf8(json_slice).unwrap().trim_end()).expect("valid glTF JSON chunk");

        assert_eq!(gltf["asset"]["version"], "2.0");
        assert_eq!(gltf["asset"]["generator"], "nyx");
        assert_eq!(gltf["nodes"][0]["name"], "substrate");

        let bin_hdr = 20 + json_len;
        let bin_len = u32::from_le_bytes(bytes[bin_hdr..bin_hdr + 4].try_into().unwrap()) as usize;
        let bin_type = u32::from_le_bytes(bytes[bin_hdr + 4..bin_hdr + 8].try_into().unwrap());
        assert_eq!(bin_type, 0x004E_4942);
        assert_eq!(bin_len % 4, 0);
        assert_eq!(bin_hdr + 8 + bin_len, total_len);
        assert_eq!(gltf["buffers"][0]["byteLength"].as_u64().unwrap() as usize, bin_len);

        let bin_data = &bytes[bin_hdr + 8..bin_hdr + 8 + bin_len];
        let accessors = gltf["accessors"].as_array().unwrap();
        let buffer_views = gltf["bufferViews"].as_array().unwrap();

        // Check POSITION bounds match glTF Y-up box [0..0.01, 0..0.005, -0.02..0.0]
        let pos_acc = &accessors[0];
        let pos_bv = &buffer_views[pos_acc["bufferView"].as_u64().unwrap() as usize];
        let pos_off = pos_bv["byteOffset"].as_u64().unwrap() as usize;
        let pos_cnt = pos_acc["count"].as_u64().unwrap() as usize;
        let min_v = pos_acc["min"].as_array().unwrap();
        let max_v = pos_acc["max"].as_array().unwrap();
        assert!((min_v[0].as_f64().unwrap() - 0.0).abs() < 1e-6);
        assert!((max_v[0].as_f64().unwrap() - 0.01).abs() < 1e-6);
        assert!((min_v[1].as_f64().unwrap() - 0.0).abs() < 1e-6);
        assert!((max_v[1].as_f64().unwrap() - 0.005).abs() < 1e-6);
        assert!((min_v[2].as_f64().unwrap() - (-0.02)).abs() < 1e-6);
        assert!((max_v[2].as_f64().unwrap() - 0.0).abs() < 1e-6);

        for i in 0..pos_cnt {
            for k in 0..3 {
                let s = pos_off + (i * 3 + k) * 4;
                let v = f32::from_le_bytes(bin_data[s..s + 4].try_into().unwrap()) as f64;
                assert!(v.is_finite());
                assert!(v >= min_v[k].as_f64().unwrap() - 1e-6);
                assert!(v <= max_v[k].as_f64().unwrap() + 1e-6);
            }
        }

        // Check NORMAL unit length.
        let nrm_acc = &accessors[1];
        let nrm_bv = &buffer_views[nrm_acc["bufferView"].as_u64().unwrap() as usize];
        let nrm_off = nrm_bv["byteOffset"].as_u64().unwrap() as usize;
        let nrm_cnt = nrm_acc["count"].as_u64().unwrap() as usize;
        for i in 0..nrm_cnt {
            let mut l2 = 0.0f64;
            for k in 0..3 {
                let s = nrm_off + (i * 3 + k) * 4;
                let n = f32::from_le_bytes(bin_data[s..s + 4].try_into().unwrap()) as f64;
                assert!(n.is_finite());
                l2 += n * n;
            }
            assert!((l2.sqrt() - 1.0).abs() < 1e-4);
        }
    }

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn export_gds_area_roundtrip_and_topology_density_contours() {
    let dir = temp_dir("gds");

    // 1. 2D polygon geometry export -> import_gds_bytes area round-trip (< 1e-10 m^2)
    let mut e = Engine::new();
    e.call("project_new", &json!({ "dim": 2, "title": "GdsLayout" })).unwrap();
    e.call("add_rect", &json!({ "name": "outer", "min": [0.0, 0.0], "max": [20e-6, 10e-6] })).unwrap();
    e.call("add_rect", &json!({ "name": "cut", "min": [5e-6, 2e-6], "max": [9e-6, 6e-6] })).unwrap();
    e.call("add_difference", &json!({ "name": "slotted", "a": "outer", "b": ["cut"] })).unwrap();
    e.call("add_overlay", &json!({ "regions": [{ "name": "core", "input": "slotted" }] })).unwrap();

    let gds_geom = dir.join("layout.gds");
    let r_geom =
        e.call("export_gds", &json!({ "path": gds_geom.to_string_lossy(), "lib_name": "TOP", "dbu_m": 1e-9 })).unwrap();
    assert_eq!(r_geom["topology_contours"], 0);
    assert_eq!(r_geom["polygons"], 1);
    let gds_bytes = std::fs::read(&gds_geom).unwrap();
    let imp = import_gds_bytes(
        &gds_bytes,
        &GdsImportOptions { layers: vec![("core".into(), (1, 0))], pin_layer: Some((0, 0)), ..Default::default() },
    )
    .unwrap();
    let area: f64 = imp.sheets.iter().flat_map(|s| s.outers.iter().chain(s.holes.iter())).map(|r| poly_area(r)).sum();
    let expected = 20e-6 * 10e-6 - 4e-6 * 4e-6;
    assert!((area - expected).abs() < 1e-10, "export_gds -> import_gds area mismatch: got {area}, expected {expected}");

    // 2. Real 2D topology_density optimize_run -> export_gds(rho=0.5) & export_vtu
    let mut e2 = Engine::new();
    e2.call("project_new", &json!({ "title": "TopoGds", "dim": 2, "h": 0.14 })).unwrap();
    e2.call("add_rect", &json!({ "name": "design", "min": [0.0, -0.5], "max": [1.0, 0.5] })).unwrap();
    e2.call("add_overlay", &json!({ "regions": [{ "name": "design", "input": "design" }] })).unwrap();
    e2.call("add_physics", &json!({ "physics": "dfs", "study": "heat_stationary", "order": 1 })).unwrap();
    e2.call("set_material", &json!({ "physics": "dfs", "region": "design", "material": { "k": 1.0, "Q": 1.0e4 } }))
        .unwrap();
    e2.call(
        "add_condition",
        &json!({
            "physics": "dfs",
            "on": "plane(x = 1.0)",
            "kind": "temperature",
            "params": { "value": 300.0 }
        }),
    )
    .unwrap();
    e2.call(
        "optimize_run",
        &json!({
            "physics": "dfs",
            "algorithm": "mma",
            "sense": "minimize",
            "move_limit": 0.25,
            "xtol": 1e-5,
            "objective": { "kind": "compliance" },
            "params": [{
                "kind": "topology_density",
                "domain": "design",
                "filter_radius": 0.16,
                "simp_penalty": 3.0,
                "beta": 8.0,
                "eta": 0.5,
                "val_min": 0.05,
                "val_max": 20.0,
                "property": "k"
            }],
            "constraints": [{
                "kind": "volume_fraction",
                "param_index": 0,
                "max_fraction": 0.45
            }],
            "continuation_schedule": [{ "beta": 8.0, "max_iters": 6 }]
        }),
    )
    .unwrap();

    let topo_vtu = dir.join("topo.vtu");
    let vtu_res = e2.call("export_vtu", &json!({ "path": topo_vtu.to_string_lossy(), "physics": "dfs" })).unwrap();
    assert!(vtu_res["fields"].as_array().unwrap().iter().any(|f| f == "topology_density"));

    let topo_gds = dir.join("topo.gds");
    let topo_res = e2
        .call(
            "export_gds",
            &json!({
                "path": topo_gds.to_string_lossy(),
                "lib_name": "TOPO",
                "dbu_m": 1e-6,
                "physics": "dfs",
                "threshold": 0.5,
                "topology_layer": 100,
                "topology_datatype": 0
            }),
        )
        .unwrap();
    let n_contours = topo_res["topology_contours"].as_u64().unwrap();
    assert!(n_contours >= 1, "expected topology iso-contours in GDS");

    let topo_bytes = std::fs::read(&topo_gds).unwrap();
    let topo_imp = import_gds_bytes(
        &topo_bytes,
        &GdsImportOptions { layers: vec![("topo".into(), (100, 0))], ..Default::default() },
    )
    .unwrap();
    let topo_area: f64 =
        topo_imp.sheets.iter().flat_map(|s| s.outers.iter().chain(s.holes.iter())).map(|r| poly_area(r)).sum();
    assert!(
        topo_area > 0.05 && topo_area <= 1.0 + 1e-6,
        "imported topology GDS area {topo_area} must stay within [0.05, 1.0]"
    );

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn export_commands_enforce_path_guard_and_non_read_access() {
    let base = temp_dir("guard");
    let sandbox = base.join("sandbox");
    let outside = base.join("outside");
    std::fs::create_dir_all(&sandbox).unwrap();
    std::fs::create_dir_all(&outside).unwrap();

    let mut e = Engine::new();
    e.call("project_new", &json!({ "dim": 3, "title": "Guard3d" })).unwrap();
    e.call("add_box", &json!({ "name": "b", "min": [0.0, 0.0, 0.0], "max": [1.0, 1.0, 1.0] })).unwrap();
    e.call("add_overlay", &json!({ "regions": [{ "name": "b", "input": "b" }] })).unwrap();
    e.set_path_root(Some(&sandbox)).unwrap();

    for cmd in ["export_step", "export_vtu", "export_glb", "export_gds"] {
        let desc = e.catalog().into_iter().find(|c| c.name == cmd).expect("command registered");
        assert_eq!(desc.access, Access::Expensive, "{cmd} must be Access::Expensive (blocked in --read-only)");
        assert!(PATH_ARGS.contains(&"path"));

        // Traversal refusal
        let trav = e.call(cmd, &json!({ "path": "../escaped.out" }));
        assert!(trav.is_err(), "{cmd} must reject traversal");
        assert!(!base.join("escaped.out").exists());

        // Outside absolute path refusal
        let abs = outside.join("escaped.out");
        let ext = e.call(cmd, &json!({ "path": abs.to_string_lossy() }));
        assert!(ext.is_err(), "{cmd} must reject outside path");
        assert!(!abs.exists());
    }

    let _ = std::fs::remove_dir_all(&base);
}
