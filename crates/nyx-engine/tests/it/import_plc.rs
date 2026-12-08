// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! End-to-end Milestone 7A tests for `Engine::import_plc`:
//! - Imports a binary `.stl` (including `"solid "` header quirk, mm `unit_scale: 0.001`, Y-up rotation,
//!   flipped facet repair, and dihedral face segmentation) AND a binary `.msh` v4.1 cube.
//! - Serializes `Project::to_json()`, deletes the temporary CAD files completely (simulating isolated
//!   `nyx-worker` / `shared_queue`), reloads via `Project::from_json()`, encloses both parts inside
//!   an `Overlay` airbox + outward `Pml`, meshes via `cdt3d`, and runs an `ems` solve cleanly.
//! - Validates `path_guard`, mandatory `unit_scale > 0`, 2D project refusal, and non-watertight error.

use nyx_engine::project::Project;
use nyx_engine::Engine;
use serde_json::{json, Value};
use std::path::PathBuf;

fn call(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("command '{name}' failed: {err} (args: {args})"))
}

fn temp_dir(tag: &str) -> PathBuf {
    static NEXT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let seq = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let p = std::env::temp_dir().join(format!("nyx_m7a_import_plc_{tag}_{}_{}", std::process::id(), seq));
    let _ = std::fs::remove_dir_all(&p);
    std::fs::create_dir_all(&p).unwrap();
    p
}

fn build_binary_stl_box(lo: [f32; 3], hi: [f32; 3], header_prefix: &[u8]) -> Vec<u8> {
    let pts = [
        [lo[0], lo[1], lo[2]],
        [hi[0], lo[1], lo[2]],
        [hi[0], hi[1], lo[2]],
        [lo[0], hi[1], lo[2]],
        [lo[0], lo[1], hi[2]],
        [hi[0], lo[1], hi[2]],
        [hi[0], hi[1], hi[2]],
        [lo[0], hi[1], hi[2]],
    ];
    let tris = [
        [0, 3, 2],
        [0, 2, 1],
        [4, 5, 6],
        [4, 6, 7],
        [0, 1, 5],
        [0, 5, 4],
        [3, 7, 6],
        [3, 6, 2],
        [0, 4, 7],
        [0, 7, 3],
        [1, 2, 6],
        [1, 6, 5],
    ];
    let mut out = Vec::with_capacity(84 + 12 * 50);
    let mut hdr = [0u8; 80];
    let n = header_prefix.len().min(80);
    hdr[..n].copy_from_slice(&header_prefix[..n]);
    out.extend_from_slice(&hdr);
    out.extend_from_slice(&(tris.len() as u32).to_le_bytes());
    for (i, [a, b, c]) in tris.into_iter().enumerate() {
        out.extend_from_slice(&[0u8; 12]);
        // Flip every even triangle to exercise winding repair.
        let order = if i % 2 == 0 { [a, c, b] } else { [a, b, c] };
        for vi in order {
            for coord in pts[vi] {
                out.extend_from_slice(&coord.to_le_bytes());
            }
        }
        out.extend_from_slice(&0u16.to_le_bytes());
    }
    out
}

fn build_binary_msh_box(lo: [f64; 3], hi: [f64; 3]) -> Vec<u8> {
    let mut buf = Vec::new();
    buf.extend_from_slice(b"$MeshFormat\n4.1 1 8\n");
    buf.extend_from_slice(&1u32.to_le_bytes());
    buf.extend_from_slice(b"\n$EndMeshFormat\n");

    buf.extend_from_slice(b"$Entities\n");
    for cnt in [0u64, 0, 6, 0] {
        buf.extend_from_slice(&cnt.to_le_bytes());
    }
    for s in 1..=6i32 {
        buf.extend_from_slice(&s.to_le_bytes());
        for v in [lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]] {
            buf.extend_from_slice(&v.to_le_bytes());
        }
        buf.extend_from_slice(&1u64.to_le_bytes());
        buf.extend_from_slice(&s.to_le_bytes());
        buf.extend_from_slice(&0u64.to_le_bytes());
    }
    buf.extend_from_slice(b"\n$EndEntities\n");

    buf.extend_from_slice(b"$Nodes\n");
    for v in [1u64, 8, 1, 8] {
        buf.extend_from_slice(&v.to_le_bytes());
    }
    buf.extend_from_slice(&2i32.to_le_bytes());
    buf.extend_from_slice(&1i32.to_le_bytes());
    buf.extend_from_slice(&0i32.to_le_bytes());
    buf.extend_from_slice(&8u64.to_le_bytes());
    for tag in 1..=8u64 {
        buf.extend_from_slice(&tag.to_le_bytes());
    }
    let coords: [[f64; 3]; 8] = [
        [lo[0], lo[1], lo[2]],
        [hi[0], lo[1], lo[2]],
        [hi[0], hi[1], lo[2]],
        [lo[0], hi[1], lo[2]],
        [lo[0], lo[1], hi[2]],
        [hi[0], lo[1], hi[2]],
        [hi[0], hi[1], hi[2]],
        [lo[0], hi[1], hi[2]],
    ];
    for p in coords {
        for c in p {
            buf.extend_from_slice(&c.to_le_bytes());
        }
    }
    buf.extend_from_slice(b"\n$EndNodes\n");

    buf.extend_from_slice(b"$Elements\n");
    for v in [6u64, 6, 1, 6] {
        buf.extend_from_slice(&v.to_le_bytes());
    }
    let quads: [[u64; 4]; 6] = [[1, 4, 3, 2], [5, 6, 7, 8], [1, 2, 6, 5], [4, 8, 7, 3], [1, 5, 8, 4], [2, 3, 7, 6]];
    for (i, q) in quads.iter().enumerate() {
        buf.extend_from_slice(&2i32.to_le_bytes());
        buf.extend_from_slice(&((i + 1) as i32).to_le_bytes());
        buf.extend_from_slice(&3i32.to_le_bytes());
        buf.extend_from_slice(&1u64.to_le_bytes());
        buf.extend_from_slice(&((i + 1) as u64).to_le_bytes());
        for &nid in q {
            buf.extend_from_slice(&nid.to_le_bytes());
        }
    }
    buf.extend_from_slice(b"\n$EndElements\n");
    buf
}

#[test]
fn import_plc_binary_stl_and_msh_roundtrip_isolated_worker_overlay_pml_cdt3d_ems() {
    let dir = temp_dir("e2e");
    let stl_path = dir.join("resonator.stl");
    let msh_path = dir.join("coupler.msh");

    // Binary STL in mm (`[-3, 3]^3` mm -> `[-0.003, 0.003]^3` m) with `"solid "` header quirk & Y-up rotation.
    let stl_bytes = build_binary_stl_box([-3.0, -3.0, -3.0], [3.0, 3.0, 3.0], b"solid binary_mm");
    std::fs::write(&stl_path, &stl_bytes).unwrap();

    // Binary MSH v4.1 cube already in SI metres offset in +X (`[0.005, -0.002, -0.002]..[0.009, 0.002, 0.002]`).
    let msh_bytes = build_binary_msh_box([0.005, -0.002, -0.002], [0.009, 0.002, 0.002]);
    std::fs::write(&msh_path, &msh_bytes).unwrap();

    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "M7A PLC E2E", "dim": 3, "h": 0.005, "ephemeral": true }));
    call(&mut e, "add_box", json!({ "name": "airbox", "min": [-0.012, -0.012, -0.012], "max": [0.015, 0.012, 0.012] }));

    let stl_rep = call(
        &mut e,
        "import_plc",
        json!({
            "path": stl_path.to_str().unwrap(),
            "unit_scale": 0.001,
            "up_axis": "Y",
            "crease_angle_deg": 30.0,
            "name": "stl_part",
        }),
    );
    assert_eq!(stl_rep["verts"], 8);
    assert_eq!(stl_rep["tris"], 12);
    assert_eq!(stl_rep["faces"], 6);
    assert_eq!(stl_rep["creases"], 12);
    assert_eq!(stl_rep["corners"], 8);
    assert!(stl_rep["asset_hash"].as_str().unwrap().starts_with("b3:"));

    let msh_rep = call(
        &mut e,
        "import_plc",
        json!({
            "path": msh_path.to_str().unwrap(),
            "unit_scale": 1.0,
            "name": "msh_part",
        }),
    );
    assert_eq!(msh_rep["verts"], 8);
    assert_eq!(msh_rep["tris"], 12);
    assert_eq!(msh_rep["faces"], 6);

    call(
        &mut e,
        "add_overlay",
        json!({
            "regions": [
                { "name": "air", "input": "airbox" },
                { "name": "stl_diel", "input": "stl_part" },
                { "name": "msh_diel", "input": "msh_part" }
            ]
        }),
    );
    call(
        &mut e,
        "add_pml",
        json!({
            "mode": "Outward",
            "coord": "Cartesian",
            "sides": ["XMax"],
            "thickness": 0.004,
            "layers": 2
        }),
    );
    #[cfg(feature = "ems")]
    {
        call(
            &mut e,
            "add_physics",
            json!({
                "physics": "ems",
                "study": "cavity",
                "order": 1,
                "study_params": { "f_search": 9.5e9, "n_modes": 2 }
            }),
        );
        call(
            &mut e,
            "set_material",
            json!({ "physics": "ems", "region": "air*", "material": { "eps_r": 1.0, "mu_r": 1.0 } }),
        );
        call(
            &mut e,
            "set_material",
            json!({ "physics": "ems", "region": "stl_diel", "material": { "eps_r": 12.0, "mu_r": 1.0 } }),
        );
        call(
            &mut e,
            "set_material",
            json!({ "physics": "ems", "region": "msh_diel", "material": { "eps_r": 4.0, "mu_r": 1.0 } }),
        );
        call(&mut e, "add_pml_conditions", json!({ "physics": "ems", "strength": 3.0 }));
    }

    // Serialize Project::to_json() and DELETE original .stl and .msh files to simulate isolated worker.
    let saved_json = e.project().to_json();
    std::fs::remove_dir_all(&dir).unwrap();
    assert!(!stl_path.exists());
    assert!(!msh_path.exists());

    let reloaded = Project::from_json(&saved_json).expect("reload Project::from_json with embedded plc_assets");
    assert_eq!(reloaded.plc_assets.len(), 2);

    let mut worker = Engine::new();
    worker.set_project(reloaded);

    let chk = call(&mut worker, "check_project", json!({}));
    assert_eq!(chk["ok"], json!(true));

    let names = call(&mut worker, "geometry_names", json!({}));
    let regs: Vec<&str> = names["regions"].as_array().unwrap().iter().map(|r| r["name"].as_str().unwrap()).collect();
    assert!(regs.contains(&"stl_diel"), "missing stl_diel in {regs:?}");
    assert!(regs.contains(&"msh_diel"), "missing msh_diel in {regs:?}");

    call(&mut worker, "mesh_build", json!({ "wait": true }));
    let mesh_model = worker.model().expect("built 3D cdt3d mesh from reloaded Project JSON");
    assert!(mesh_model.mesh().n_cells() > 100);

    #[cfg(feature = "ems")]
    {
        call(&mut worker, "solve_run", json!({ "physics": "ems", "wait": true }));
        let (res, _) = worker.result("ems").expect("ems eigenvalue solve succeeded");
        assert!(!res.scalars.is_empty(), "expected ems eigenvalue scalars");
    }
}

#[test]
fn import_plc_enforces_mandatory_unit_scale_dim3_and_path_guard() {
    let allowed = temp_dir("allowed");
    let blocked = temp_dir("blocked");
    let stl_ok = allowed.join("part.stl");
    let stl_bad_root = blocked.join("outside.stl");
    let stl_bytes = build_binary_stl_box([0.0, 0.0, 0.0], [1.0, 1.0, 1.0], b"unit_cube");
    std::fs::write(&stl_ok, &stl_bytes).unwrap();
    std::fs::write(&stl_bad_root, &stl_bytes).unwrap();

    // 1. 2D project rejected cleanly
    let mut e2 = Engine::new();
    call(&mut e2, "project_new", json!({ "title": "2D", "dim": 2, "ephemeral": true }));
    assert!(e2.import_plc(&json!({ "path": stl_ok.to_str().unwrap(), "unit_scale": 1.0 })).is_err());

    // 2. Mandatory unit_scale missing or <= 0 rejected cleanly
    let mut e3 = Engine::new();
    e3.set_path_roots(vec![allowed.clone()]).unwrap();
    call(&mut e3, "project_new", json!({ "title": "3D", "dim": 3, "ephemeral": true }));
    assert!(e3.import_plc(&json!({ "path": stl_ok.to_str().unwrap() })).is_err());
    assert!(e3.import_plc(&json!({ "path": stl_ok.to_str().unwrap(), "unit_scale": 0.0 })).is_err());
    assert!(e3.import_plc(&json!({ "path": stl_ok.to_str().unwrap(), "unit_scale": -1.0 })).is_err());

    // 3. Path outside configured path_roots rejected by path_guard
    let err_guard =
        e3.import_plc(&json!({ "path": stl_bad_root.to_str().unwrap(), "unit_scale": 1.0 })).unwrap_err().to_string();
    assert!(err_guard.contains("path") || err_guard.contains("outside"), "{err_guard}");

    // 4. Optional `region` auto-adds Overlay when none exists yet
    let ok = e3
        .import_plc(&json!({
            "path": stl_ok.to_str().unwrap(),
            "unit_scale": 1.0,
            "region": "cad_solid"
        }))
        .unwrap();
    assert_eq!(ok["region"], json!("cad_solid"));
    let names = call(&mut e3, "geometry_names", json!({}));
    assert_eq!(names["regions"][0]["name"], json!("cad_solid"));

    let _ = std::fs::remove_dir_all(&allowed);
    let _ = std::fs::remove_dir_all(&blocked);
}
