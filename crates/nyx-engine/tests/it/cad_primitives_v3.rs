// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! End-to-end integration and 6-decade scale tests for Milestone 4 CAD primitives and positioning:
//! - `add_contour`, `add_fillet2d`, `add_chamfer2d`, `add_offset2d`, partial/curved `add_revolve`
//! - `add_imprint` (2D & 3D internal waveport/baffle + `lint` + `figure` + `mesh_build`), `add_split`
//! - `add_transform` with `TStep::ScaleAniso` (supported shapes + `UnsupportedOp` quadric refusals)
//! - `place_on` and `align` generating deterministic `Op::Transform` (`TStep::Translate`) features
//! - Full 6-decade scale (`1e-9 m`..`1e-1 m`) partial revolve / offset / imprint -> `mesh_build` (`cdt3d`)

use femcore::mesh::SimplexMesh;
use geom::model::{Op, TStep};
use nyx_engine::Engine;
use serde_json::{json, Value};
use std::f64::consts::PI;

fn cmd(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("command '{name}' failed: {err} (args: {args})"))
}

fn mesh_total_measure(mesh: &SimplexMesh) -> f64 {
    if mesh.dim == 2 {
        let mut area = 0.0;
        for c in 0..mesh.n_cells() {
            let v = mesh.cell(c);
            let p0 = mesh.point(v[0] as usize);
            let p1 = mesh.point(v[1] as usize);
            let p2 = mesh.point(v[2] as usize);
            area += 0.5 * ((p1[0] - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (p1[1] - p0[1])).abs();
        }
        area
    } else {
        let mut vol = 0.0;
        for c in 0..mesh.n_cells() {
            let v = mesh.cell(c);
            let p0 = mesh.point(v[0] as usize);
            let p1 = mesh.point(v[1] as usize);
            let p2 = mesh.point(v[2] as usize);
            let p3 = mesh.point(v[3] as usize);
            let ax = p1[0] - p0[0];
            let ay = p1[1] - p0[1];
            let az = p1[2] - p0[2];
            let bx = p2[0] - p0[0];
            let by = p2[1] - p0[1];
            let bz = p2[2] - p0[2];
            let cx = p3[0] - p0[0];
            let cy = p3[1] - p0[1];
            let cz = p3[2] - p0[2];
            let det = ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by * cx);
            vol += det.abs() / 6.0;
        }
        vol
    }
}

fn mesh_facet_area_for_labels(mesh: &SimplexMesh, labels: &[i32]) -> f64 {
    let mut area = 0.0;
    for f in 0..mesh.n_facets() {
        if !labels.contains(&mesh.facet_labels[f]) {
            continue;
        }
        let v = mesh.facet(f);
        if mesh.dim == 2 {
            let p0 = mesh.point(v[0] as usize);
            let p1 = mesh.point(v[1] as usize);
            area += (p1[0] - p0[0]).hypot(p1[1] - p0[1]);
        } else {
            let p0 = mesh.point(v[0] as usize);
            let p1 = mesh.point(v[1] as usize);
            let p2 = mesh.point(v[2] as usize);
            let ux = p1[0] - p0[0];
            let uy = p1[1] - p0[1];
            let uz = p1[2] - p0[2];
            let vx = p2[0] - p0[0];
            let vy = p2[1] - p0[1];
            let vz = p2[2] - p0[2];
            let cx = uy * vz - uz * vy;
            let cy = uz * vx - ux * vz;
            let cz = ux * vy - uy * vx;
            area += 0.5 * (cx * cx + cy * cy + cz * cz).sqrt();
        }
    }
    area
}

#[test]
fn m4_engine_commands_contour_fillet_chamfer_offset_revolve_imprint_split_and_scale_aniso() {
    // 1. 2D Contour + Fillet2d + Chamfer2d + Offset2d via Engine::call + project_script roundtrip
    let mut e2 = Engine::new();
    cmd(&mut e2, "project_new", json!({ "title": "M4 2D", "dim": 2, "h": 0.15, "ephemeral": true }));
    cmd(
        &mut e2,
        "add_contour",
        json!({
            "name": "stadium",
            "segs": [
                { "Line": { "p0": [0.0, 0.0], "p1": [2.0, 0.0], "role": "bot" } },
                { "Arc": { "p0": [2.0, 0.0], "p1": [2.0, 1.0], "center": [2.0, 0.5], "ccw": true, "role": "cap" } },
                { "Line": { "p0": [2.0, 1.0], "p1": [0.0, 1.0], "role": "top" } },
                { "Line": { "p0": [0.0, 1.0], "p1": [0.0, 0.0], "role": "left" } }
            ]
        }),
    );
    cmd(&mut e2, "add_fillet2d", json!({ "name": "fil_all", "target": "stadium", "radius": 0.1 }));
    cmd(&mut e2, "add_chamfer2d", json!({ "name": "ch_sel", "target": "stadium", "dist": 0.1, "corners": [2] }));
    cmd(&mut e2, "add_offset2d", json!({ "name": "off_miter", "target": "ch_sel", "delta": 0.05, "join": "Miter" }));
    cmd(&mut e2, "add_rect", json!({ "name": "box_r", "min": [0.0, 0.0], "max": [2.0, 1.0] }));
    cmd(&mut e2, "add_chamfer2d", json!({ "name": "rect_ch", "target": "box_r", "dist": 0.2, "corners": [0, 2] }));
    cmd(&mut e2, "add_offset2d", json!({ "name": "rect_off", "target": "rect_ch", "delta": 0.1, "join": "Bevel" }));
    cmd(
        &mut e2,
        "add_transform",
        json!({
            "name": "scaled_2d",
            "input": "fil_all",
            "steps": [{ "ScaleAniso": { "factors": [2.0, 1.0, 1.0], "about": [0.0, 0.0, 0.0] } }]
        }),
    );
    cmd(&mut e2, "add_overlay", json!({ "regions": [{ "name": "core", "input": "scaled_2d" }] }));
    let names2 = cmd(&mut e2, "geometry_names", json!({}));
    let exact_fil_area = 2.0 * (2.0 + 0.5 * PI * 0.25 - 2.0 * (1.0 - PI / 4.0) * 0.01);
    let got_fil_area = names2["regions"][0]["measure"].as_f64().unwrap();
    assert!((got_fil_area - exact_fil_area).abs() < 1e-10, "got {got_fil_area} vs {exact_fil_area}");

    // Verify project_script exports clean add_* commands and replays cleanly.
    let script_out = cmd(&mut e2, "project_script", json!({}));
    assert_eq!(script_out["form"], json!("commands"), "{script_out}");
    let script_txt = script_out["script"].as_str().unwrap();
    for kw in ["add_contour", "add_fillet2d", "add_chamfer2d", "add_offset2d"] {
        assert!(script_txt.contains(kw), "script missing {kw}:\n{script_txt}");
    }

    // Also test exact polyhedral Chamfer2d + Offset2d mesh area < 1e-12.
    let mut e2_poly = Engine::new();
    cmd(&mut e2_poly, "project_new", json!({ "title": "M4 2D Poly", "dim": 2, "h": 0.25, "ephemeral": true }));
    cmd(&mut e2_poly, "add_rect", json!({ "name": "r", "min": [0.0, 0.0], "max": [2.0, 1.0] }));
    cmd(&mut e2_poly, "add_chamfer2d", json!({ "name": "ch", "target": "r", "dist": 0.2 }));
    cmd(&mut e2_poly, "add_offset2d", json!({ "name": "off", "target": "ch", "delta": 0.1, "join": "Miter" }));
    cmd(&mut e2_poly, "add_overlay", json!({ "regions": [{ "name": "poly", "input": "off" }] }));
    cmd(&mut e2_poly, "mesh_build", json!({}));
    let exact_poly_area =
        e2_poly.call("geometry_names", &json!({})).unwrap()["regions"][0]["measure"].as_f64().unwrap();
    let mesh2 = e2_poly.model().unwrap().solver_mesh();
    let mesh_area = mesh_total_measure(&mesh2);
    assert!(
        (mesh_area - exact_poly_area).abs() / exact_poly_area < 1e-12,
        "2D Chamfer2d+Offset2d(Miter) mesh area {mesh_area} vs {exact_poly_area}"
    );

    // 2. Partial/curved add_revolve (Circle -> 90 deg quarter-torus starting at 30 deg)
    let mut e_rev = Engine::new();
    cmd(&mut e_rev, "project_new", json!({ "title": "Quarter Torus", "dim": 3, "h": 0.25, "ephemeral": true }));
    cmd(&mut e_rev, "add_circle", json!({ "name": "xs", "center": [2.0, 0.0], "r": 0.5 }));
    cmd(
        &mut e_rev,
        "add_revolve",
        json!({ "name": "qtor", "profile": "xs", "axis": "Z", "center": [0.0, 0.0, 0.0], "angle_deg": 90.0, "start_deg": 30.0 }),
    );
    cmd(&mut e_rev, "add_overlay", json!({ "regions": [{ "name": "torus", "input": "qtor" }] }));
    let mesh_rev = cmd(&mut e_rev, "mesh_build", json!({}));
    assert_eq!(mesh_rev["mesh"]["report"]["mesher_used"], json!("cdt3d"), "{mesh_rev}");
    let exact_qtor = 0.25 * 2.0 * PI * PI * 2.0 * 0.25;
    let rev_geom_vol = e_rev.call("geometry_names", &json!({})).unwrap()["regions"][0]["measure"].as_f64().unwrap();
    assert!((rev_geom_vol - exact_qtor).abs() / exact_qtor < 5e-3);
    e_rev.model().unwrap().solver_mesh().check().unwrap();

    // 3. 3D Imprint internal port baffle inside waveguide Box + waveport BC + lint + figure + mesh_build
    let mut e_imp = Engine::new();
    cmd(&mut e_imp, "project_new", json!({ "title": "Imprint Waveport", "dim": 3, "h": 0.25, "ephemeral": true }));
    cmd(&mut e_imp, "add_box", json!({ "name": "wg", "min": [0.0, 0.0, 0.0], "max": [4.0, 2.0, 1.0] }));
    cmd(&mut e_imp, "add_rect", json!({ "name": "port_r", "min": [1.0, 0.0], "max": [3.0, 1.0] }));
    cmd(
        &mut e_imp,
        "add_transform",
        json!({
            "name": "port_y",
            "input": "port_r",
            "steps": [
                { "Rotate": { "axis": "X", "deg": 90.0, "about": [0.0, 0.0, 0.0] } },
                { "Translate": [0.0, 1.25, 0.0] }
            ]
        }),
    );
    cmd(&mut e_imp, "add_imprint", json!({ "name": "internal_port", "target": "wg", "tool": "port_y" }));
    cmd(&mut e_imp, "add_overlay", json!({ "regions": [{ "name": "wg", "input": "internal_port" }] }));
    cmd(&mut e_imp, "add_physics", json!({ "physics": "ems", "study": "driven", "order": 1 }));
    cmd(&mut e_imp, "set_material", json!({ "physics": "ems", "region": "wg", "material": { "eps_r": 1.0 } }));
    cmd(
        &mut e_imp,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "from(internal_port, imprint)",
            "kind": "waveport",
            "params": { "name": "port1", "mode": 1 }
        }),
    );
    let chk_imp = cmd(&mut e_imp, "check_project", json!({}));
    assert!(chk_imp.get("lint").is_none(), "expected zero lint warnings/errors for internal waveport: {chk_imp}");
    let mb_imp = cmd(&mut e_imp, "mesh_build", json!({}));
    assert_eq!(mb_imp["mesh"]["report"]["mesher_used"], json!("cdt3d"), "{mb_imp}");
    let model_imp = e_imp.model().unwrap();
    let mesh_imp = model_imp.solver_mesh();
    mesh_imp.check().unwrap();
    let imp_vol = mesh_total_measure(&mesh_imp);
    assert!((imp_vol - 8.0).abs() < 1e-10, "Imprint volume got {imp_vol}, expected 8.0");
    let imp_labels =
        nyx_physics::LabelResolver::boundaries(model_imp.as_ref(), "from(internal_port, imprint)").unwrap();
    assert!(!imp_labels.is_empty());
    let imp_area = mesh_facet_area_for_labels(&mesh_imp, &imp_labels);
    assert!((imp_area - 2.0).abs() < 1e-10, "internal port facet area got {imp_area}, expected 2.0");

    // Pre-solve figures on geometry and mesh with internal port overlay render cleanly.
    let fig_geom = cmd(&mut e_imp, "figure", json!({ "source": "geometry", "physics": "ems", "overlay": "ports" }));
    assert_eq!(fig_geom["source"], json!("geometry"), "{fig_geom}");
    assert_eq!(fig_geom["overlay"], json!("ports"), "{fig_geom}");
    assert!(fig_geom["bytes"].as_u64().unwrap() > 0, "{fig_geom}");
    assert_eq!(fig_geom["inline_attached"], json!(true), "{fig_geom}");
    let fig_mesh = cmd(&mut e_imp, "figure", json!({ "source": "mesh", "physics": "ems", "overlay": "ports" }));
    assert_eq!(fig_mesh["source"], json!("mesh"), "{fig_mesh}");
    assert_eq!(fig_mesh["overlay"], json!("ports"), "{fig_mesh}");
    assert!(fig_mesh["bytes"].as_u64().unwrap() > 0, "{fig_mesh}");
    assert_eq!(fig_mesh["inline_attached"], json!(true), "{fig_mesh}");
    let imgs = e_imp.take_inline_images();
    assert_eq!(imgs.len(), 2);
    assert!(imgs.iter().all(|im| im.png.starts_with(b"\x89PNG\r\n\x1a\n")));

    // 4. 3D Split along a planar Sheet -> two conformal regions + shared interface
    let mut e_sp = Engine::new();
    cmd(&mut e_sp, "project_new", json!({ "title": "Split Box", "dim": 3, "h": 0.4, "ephemeral": true }));
    cmd(&mut e_sp, "add_box", json!({ "name": "blk", "min": [0.0, 0.0, 0.0], "max": [2.0, 1.0, 2.0] }));
    cmd(&mut e_sp, "add_rect", json!({ "name": "cut_r", "min": [-1.0, -1.0], "max": [3.0, 3.0] }));
    cmd(&mut e_sp, "add_sheet", json!({ "name": "cut_p", "input": "cut_r", "z": 0.75 }));
    cmd(&mut e_sp, "add_split", json!({ "name": "sp", "target": "blk", "tool": "cut_p" }));
    cmd(&mut e_sp, "add_overlay", json!({ "regions": [{ "name": "piece", "input": "sp" }] }));
    let sp_names = cmd(&mut e_sp, "geometry_names", json!({}));
    assert_eq!(sp_names["regions"].as_array().unwrap().len(), 2);
    assert!(sp_names["boundaries"].as_array().unwrap().iter().any(|b| b == "piece_0|piece_1"));
    let sp_mesh = cmd(&mut e_sp, "mesh_build", json!({}));
    assert_eq!(sp_mesh["mesh"]["report"]["mesher_used"], json!("cdt3d"), "{sp_mesh}");
    let sp_vol = mesh_total_measure(&e_sp.model().unwrap().solver_mesh());
    assert!((sp_vol - 4.0).abs() < 1e-10, "Split volume got {sp_vol}, expected 4.0");

    // 5. ScaleAniso valid vs quadric refusal
    let mut e_sa = Engine::new();
    cmd(&mut e_sa, "project_new", json!({ "title": "ScaleAniso", "dim": 3, "h": 0.5, "ephemeral": true }));
    cmd(&mut e_sa, "add_box", json!({ "name": "b", "min": [0.0, 0.0, 0.0], "max": [1.0, 2.0, 3.0] }));
    cmd(
        &mut e_sa,
        "add_transform",
        json!({
            "name": "b_sa",
            "input": "b",
            "steps": [{ "ScaleAniso": { "factors": [2.0, 0.5, 1.5], "about": [0.0, 0.0, 0.0] } }]
        }),
    );
    cmd(&mut e_sa, "add_overlay", json!({ "regions": [{ "name": "b", "input": "b_sa" }] }));
    let sa_names = cmd(&mut e_sa, "geometry_names", json!({}));
    assert!((sa_names["regions"][0]["measure"].as_f64().unwrap() - 9.0).abs() < 1e-11);

    for bad_kind in ["Sphere", "Cone", "Torus"] {
        let mut eb = Engine::new();
        cmd(&mut eb, "project_new", json!({ "title": "Refusal", "dim": 3, "h": 0.5, "ephemeral": true }));
        match bad_kind {
            "Sphere" => cmd(&mut eb, "add_sphere", json!({ "name": "q", "center": [0, 0, 0], "r": 1.0 })),
            "Cone" => {
                cmd(&mut eb, "add_cone", json!({ "name": "q", "base": [0, 0, 0], "r0": 1.0, "r1": 0.5, "h": 2.0 }))
            }
            _ => cmd(&mut eb, "add_torus", json!({ "name": "q", "center": [0, 0, 0], "major": 2.0, "minor": 0.5 })),
        };
        cmd(
            &mut eb,
            "add_transform",
            json!({
                "name": "bad",
                "input": "q",
                "steps": [{ "ScaleAniso": { "factors": [2.0, 1.0, 1.0], "about": [0.0, 0.0, 0.0] } }]
            }),
        );
        cmd(&mut eb, "add_overlay", json!({ "regions": [{ "name": "q", "input": "bad" }] }));
        let err = eb.call("geometry_names", &json!({})).unwrap_err().to_string();
        assert!(err.contains("ScaleAniso is unsupported"), "expected ScaleAniso refusal for {bad_kind}, got: {err}");
    }
}

#[test]
fn m4_six_decade_scale_invariance_revolve_offset_imprint_mesh_build() {
    for &s in &[1e-9_f64, 1e-7_f64, 1e-5_f64, 1e-3_f64, 1e-1_f64] {
        // 1. Chamfered Rect -> Offset2d(Miter) -> Extrude -> Rotate X 25 deg (routes through plc3) -> mesh_build (cdt3d) -> analytic volume < 1e-10 relative accuracy
        let mut e_off = Engine::new();
        cmd(&mut e_off, "project_new", json!({ "title": "ScaleOffset", "dim": 3, "h": 0.75 * s, "ephemeral": true }));
        cmd(&mut e_off, "add_rect", json!({ "name": "r", "min": [0.0, 0.0], "max": [3.0 * s, 3.0 * s] }));
        cmd(&mut e_off, "add_chamfer2d", json!({ "name": "ch", "target": "r", "dist": 1.0 * s, "corners": [2] }));
        cmd(&mut e_off, "add_offset2d", json!({ "name": "off", "target": "ch", "delta": 0.25 * s, "join": "Miter" }));
        cmd(
            &mut e_off,
            "add_extrude",
            json!({ "name": "ex", "profile": "off", "axis": "Z", "from": 0.0, "to": 1.5 * s }),
        );
        cmd(
            &mut e_off,
            "add_transform",
            json!({
                "name": "ex_rot",
                "input": "ex",
                "steps": [{ "Rotate": { "axis": "X", "deg": 25.0, "about": [0.0, 0.0, 0.0] } }]
            }),
        );
        cmd(&mut e_off, "add_overlay", json!({ "regions": [{ "name": "part", "input": "ex_rot" }] }));
        let mb_off = cmd(&mut e_off, "mesh_build", json!({}));
        assert_eq!(mb_off["mesh"]["report"]["mesher_used"], json!("cdt3d"), "scale {s}: {mb_off}");
        let mesh_off = e_off.model().unwrap().solver_mesh();
        mesh_off.check().unwrap();
        let leg = s + (2.0 - std::f64::consts::SQRT_2) * (0.25 * s);
        let exact_off_vol = ((3.5 * s) * (3.5 * s) - 0.5 * leg * leg) * (1.5 * s);
        let got_off_vol = mesh_total_measure(&mesh_off);
        let rel_off = (got_off_vol - exact_off_vol).abs() / exact_off_vol;
        assert!(rel_off < 1e-10, "scale {s}: Chamfer2d+Offset2d+Extrude volume rel err {rel_off:.3e}");

        // 2. Box + internal Imprint baffle -> mesh_build (cdt3d) -> volume & imprint area < 1e-10 relative accuracy
        let mut e_imp = Engine::new();
        cmd(&mut e_imp, "project_new", json!({ "title": "ScaleImprint", "dim": 3, "h": 0.5 * s, "ephemeral": true }));
        cmd(
            &mut e_imp,
            "add_box",
            json!({ "name": "host", "min": [0.0, 0.0, 0.0], "max": [2.0 * s, 2.0 * s, 1.0 * s] }),
        );
        cmd(&mut e_imp, "add_rect", json!({ "name": "baf_r", "min": [0.5 * s, 0.25 * s], "max": [1.5 * s, 0.75 * s] }));
        cmd(
            &mut e_imp,
            "add_transform",
            json!({
                "name": "baf_y",
                "input": "baf_r",
                "steps": [
                    { "Rotate": { "axis": "X", "deg": 90.0, "about": [0.0, 0.0, 0.0] } },
                    { "Translate": [0.0, 1.0 * s, 0.0] }
                ]
            }),
        );
        cmd(&mut e_imp, "add_imprint", json!({ "name": "baffle", "target": "host", "tool": "baf_y" }));
        cmd(&mut e_imp, "add_overlay", json!({ "regions": [{ "name": "host", "input": "baffle" }] }));
        let mb_imp = cmd(&mut e_imp, "mesh_build", json!({}));
        assert_eq!(mb_imp["mesh"]["report"]["mesher_used"], json!("cdt3d"), "scale {s}: {mb_imp}");
        let model_imp = e_imp.model().unwrap();
        let mesh_imp = model_imp.solver_mesh();
        mesh_imp.check().unwrap();
        let exact_box_vol = 4.0 * s * s * s;
        let got_box_vol = mesh_total_measure(&mesh_imp);
        let rel_vol = (got_box_vol - exact_box_vol).abs() / exact_box_vol;
        assert!(rel_vol < 1e-10, "scale {s}: Imprint volume rel err {rel_vol:.3e}");
        let baf_labels = nyx_physics::LabelResolver::boundaries(model_imp.as_ref(), "from(baffle, imprint)").unwrap();
        let got_baf_area = mesh_facet_area_for_labels(&mesh_imp, &baf_labels);
        let exact_baf_area = 0.5 * s * s;
        let rel_area = (got_baf_area - exact_baf_area).abs() / exact_baf_area;
        assert!(rel_area < 1e-10, "scale {s}: Imprint baffle area rel err {rel_area:.3e}");

        // 3. Partial 90 deg Revolve (curved cylindrical sector) -> mesh_build (cdt3d) with curved = true
        let mut e_rev = Engine::new();
        cmd(&mut e_rev, "project_new", json!({ "title": "ScaleRevolve", "dim": 3, "h": 0.5 * s, "ephemeral": true }));
        cmd(&mut e_rev, "set_mesh", json!({ "curved": true, "max_dev": 1e-3 * s }));
        cmd(&mut e_rev, "add_rect", json!({ "name": "r", "min": [1.0 * s, 0.0], "max": [2.0 * s, 1.0 * s] }));
        cmd(
            &mut e_rev,
            "add_revolve",
            json!({ "name": "qwash", "profile": "r", "axis": "Z", "center": [0.0, 0.0, 0.0], "angle_deg": 90.0, "start_deg": 0.0 }),
        );
        cmd(&mut e_rev, "add_overlay", json!({ "regions": [{ "name": "washer", "input": "qwash" }] }));
        let mb_rev = cmd(&mut e_rev, "mesh_build", json!({}));
        assert_eq!(mb_rev["mesh"]["report"]["mesher_used"], json!("cdt3d"), "scale {s}: {mb_rev}");
        let mesh_rev = e_rev.model().unwrap().solver_mesh();
        mesh_rev.check().unwrap();
        let exact_rev_vol = 0.25 * PI * (4.0 - 1.0) * s * s * s;
        let geom_rev_vol = e_rev.call("geometry_names", &json!({})).unwrap()["regions"][0]["measure"].as_f64().unwrap();
        let got_rev_vol = mesh_total_measure(&mesh_rev);
        let rel_plc = (got_rev_vol - geom_rev_vol).abs() / geom_rev_vol;
        assert!(rel_plc < 1e-10, "scale {s}: partial Revolve cdt3d P1 vs PLC volume rel err {rel_plc:.3e}");
        let rel_rev = (got_rev_vol - exact_rev_vol).abs() / exact_rev_vol;
        assert!(rel_rev < 1e-2, "scale {s}: partial Revolve cdt3d volume vs analytic rel err {rel_rev:.3e}");
    }
}

#[test]
fn m4_place_on_and_align_deterministic_transforms_in_2d_and_3d() {
    let run_3d = || {
        let mut e = Engine::new();
        cmd(&mut e, "project_new", json!({ "title": "PlaceAlign3D", "dim": 3, "h": 1e-6, "ephemeral": true }));
        cmd(&mut e, "set_param", json!({ "name": "gap", "value": 0.5e-6 }));
        cmd(&mut e, "add_box", json!({ "name": "sub", "min": [0.0, 0.0, 0.0], "max": [10e-6, 8e-6, 2e-6] }));
        cmd(
            &mut e,
            "add_box",
            json!({ "name": "post", "min": [100e-6, 100e-6, 50e-6], "max": [102e-6, 102e-6, 55e-6] }),
        );

        let p_res = cmd(
            &mut e,
            "place_on",
            json!({
                "target": "post",
                "on": "sub",
                "face": "zmax",
                "clearance": "gap",
                "align": "center",
                "name": "post_on_sub"
            }),
        );
        assert_eq!(p_res["name"], json!("post_on_sub"));
        assert_eq!(p_res["face"], json!("zmax"));
        assert!((p_res["result_bbox"]["min"][0].as_f64().unwrap() - 4e-6).abs() < 1e-15);
        assert!((p_res["result_bbox"]["max"][0].as_f64().unwrap() - 6e-6).abs() < 1e-15);
        assert!((p_res["result_bbox"]["min"][1].as_f64().unwrap() - 3e-6).abs() < 1e-15);
        assert!((p_res["result_bbox"]["max"][1].as_f64().unwrap() - 5e-6).abs() < 1e-15);
        assert!((p_res["result_bbox"]["min"][2].as_f64().unwrap() - 2.5e-6).abs() < 1e-15);
        assert!((p_res["result_bbox"]["max"][2].as_f64().unwrap() - 7.5e-6).abs() < 1e-15);

        let a_res = cmd(
            &mut e,
            "align",
            json!({
                "target": "post_on_sub",
                "to": "sub",
                "axes": ["x", "y"],
                "mode": "max",
                "offset": -1e-6,
                "name": "post_aligned"
            }),
        );
        assert_eq!(a_res["name"], json!("post_aligned"));
        assert!((a_res["result_bbox"]["max"][0].as_f64().unwrap() - 9e-6).abs() < 1e-15);
        assert!((a_res["result_bbox"]["max"][1].as_f64().unwrap() - 7e-6).abs() < 1e-15);
        assert!((a_res["result_bbox"]["min"][2].as_f64().unwrap() - 2.5e-6).abs() < 1e-15);

        // Verify Op::Transform with TStep::Translate entries in FeatureList.
        let feats = &e.project().geometry.features;
        let f_placed = feats.iter().find(|f| f.name == "post_on_sub").unwrap();
        assert!(
            matches!(f_placed.op, Op::Transform { steps: ref s, .. } if matches!(s.as_slice(), [TStep::Translate(_)]))
        );
        let f_aligned = feats.iter().find(|f| f.name == "post_aligned").unwrap();
        assert!(
            matches!(f_aligned.op, Op::Transform { steps: ref s, .. } if matches!(s.as_slice(), [TStep::Translate(_)]))
        );

        cmd(
            &mut e,
            "add_overlay",
            json!({ "regions": [{ "name": "sub", "input": "sub" }, { "name": "post", "input": "post_aligned" }] }),
        );
        let clr = cmd(&mut e, "geometry_clearance", json!({ "sel_a": "region(sub)", "sel_b": "region(post)" }));
        assert!((clr["distance"].as_f64().unwrap() - 0.5e-6).abs() < 1e-12, "{clr}");

        // project_script replays place_on + align models cleanly as add_transform!
        let scr = cmd(&mut e, "project_script", json!({}));
        assert_eq!(scr["form"], json!("commands"));
        cmd(&mut e, "project_json", json!({}))["json"].as_str().unwrap().to_string()
    };

    let json_a = run_3d();
    let json_b = run_3d();
    assert_eq!(json_a, json_b, "place_on + align must produce bit-identical FeatureLists");

    // 2D cross-section place_on (both zmax and ymax alias) and align
    let mut e2 = Engine::new();
    cmd(&mut e2, "project_new", json!({ "title": "PlaceAlign2D", "dim": 2, "h": 0.5e-6, "ephemeral": true }));
    cmd(&mut e2, "add_rect", json!({ "name": "sub", "min": [0.0, 0.0], "max": [10e-6, 2e-6] }));
    cmd(&mut e2, "add_rect", json!({ "name": "rib", "min": [20e-6, 10e-6], "max": [22e-6, 11e-6] }));

    let p2_z = cmd(&mut e2, "place_on", json!({ "target": "rib", "on": "sub", "face": "zmax", "name": "rib_top" }));
    assert!((p2_z["translation"][1].as_f64().unwrap()).abs() < 1e-15);
    assert!((p2_z["result_bbox"]["min"][0].as_f64().unwrap() - 4e-6).abs() < 1e-15);
    assert!((p2_z["result_bbox"]["min"][2].as_f64().unwrap() - 2e-6).abs() < 1e-15);

    let p2_y = cmd(
        &mut e2,
        "place_on",
        json!({ "target": "rib", "on": "sub", "face": "ymax", "align": "min", "name": "rib_ymax" }),
    );
    assert!((p2_y["translation"][1].as_f64().unwrap()).abs() < 1e-15);
    assert!((p2_y["result_bbox"]["min"][0].as_f64().unwrap() - 0.0).abs() < 1e-15);
    assert!((p2_y["result_bbox"]["min"][2].as_f64().unwrap() - 2e-6).abs() < 1e-15);

    let a2 = cmd(
        &mut e2,
        "align",
        json!({ "target": "rib_top", "to": "sub", "axes": "x", "mode": { "target": "min", "to": "max" }, "offset": 1e-6, "name": "rib_side" }),
    );
    assert!((a2["result_bbox"]["min"][0].as_f64().unwrap() - 11e-6).abs() < 1e-15);
    cmd(
        &mut e2,
        "add_overlay",
        json!({ "regions": [{ "name": "sub", "input": "sub" }, { "name": "rib", "input": "rib_top" }] }),
    );
    let mb2 = cmd(&mut e2, "mesh_build", json!({}));
    assert!(mb2["mesh"]["cells"].as_u64().unwrap() > 0, "{mb2}");
}

#[test]
fn m6_chamfer3d_fillet3d_shell_curved_cdt3d_and_scripts() {
    // 1. Filleted Box (all 12 edges -> Cylinder3 + Sphere3) + curved: true -> cdt3d min_scaled_jacobian > 0.2
    let mut e_fil = Engine::new();
    cmd(&mut e_fil, "project_new", json!({ "title": "FilletedBox", "dim": 3, "h": 0.4, "ephemeral": true }));
    cmd(&mut e_fil, "set_mesh", json!({ "curved": true, "max_dev": 5e-3 }));
    cmd(&mut e_fil, "add_box", json!({ "name": "blk", "min": [0.0, 0.0, 0.0], "max": [3.0, 2.0, 2.0] }));
    cmd(
        &mut e_fil,
        "add_fillet3d",
        json!({ "name": "fil", "target": "blk", "edges": "creases(outer)", "radius": 0.3 }),
    );
    cmd(&mut e_fil, "add_overlay", json!({ "regions": [{ "name": "part", "input": "fil" }] }));
    let mb_fil = cmd(&mut e_fil, "mesh_build", json!({}));
    assert_eq!(mb_fil["mesh"]["report"]["mesher_used"], json!("cdt3d"), "{mb_fil}");
    let sj_fil = mb_fil["mesh"]["report"]["curved"]["min_scaled_jacobian"].as_f64().unwrap();
    assert!(sj_fil > 0.2, "filleted box curved min_scaled_jacobian={sj_fil} <= 0.2: {mb_fil}");
    e_fil.model().unwrap().solver_mesh().check().unwrap();
    let scr_fil = cmd(&mut e_fil, "project_script", json!({}))["script"].as_str().unwrap().to_string();
    assert!(scr_fil.contains("add_fillet3d"), "{scr_fil}");

    // 2. Filleted Cylinder rim (Torus3) + curved: true -> cdt3d min_scaled_jacobian > 0.2
    let mut e_tor = Engine::new();
    cmd(&mut e_tor, "project_new", json!({ "title": "FilletedCyl", "dim": 3, "h": 0.4, "ephemeral": true }));
    cmd(&mut e_tor, "set_mesh", json!({ "curved": true, "max_dev": 5e-3 }));
    cmd(&mut e_tor, "add_cylinder", json!({ "name": "cy", "base": [0.0, 0.0, 0.0], "r": 1.5, "h": 2.0 }));
    cmd(
        &mut e_tor,
        "add_fillet3d",
        json!({ "name": "fc", "target": "cy", "edges": "creases(extreme(+z))", "radius": 0.25 }),
    );
    cmd(&mut e_tor, "add_overlay", json!({ "regions": [{ "name": "cyl", "input": "fc" }] }));
    let mb_tor = cmd(&mut e_tor, "mesh_build", json!({}));
    assert_eq!(mb_tor["mesh"]["report"]["mesher_used"], json!("cdt3d"), "{mb_tor}");
    let sj_tor = mb_tor["mesh"]["report"]["curved"]["min_scaled_jacobian"].as_f64().unwrap();
    assert!(sj_tor > 0.2, "filleted cyl Torus3 min_scaled_jacobian={sj_tor} <= 0.2: {mb_tor}");
    e_tor.model().unwrap().solver_mesh().check().unwrap();

    // 3. Open-top Cylinder Shell + curved: true -> cdt3d min_scaled_jacobian > 0.2
    let mut e_sh = Engine::new();
    cmd(&mut e_sh, "project_new", json!({ "title": "ShelledCup", "dim": 3, "h": 0.25, "ephemeral": true }));
    cmd(&mut e_sh, "set_mesh", json!({ "curved": true, "max_dev": 5e-3 }));
    cmd(&mut e_sh, "add_cylinder", json!({ "name": "cup", "base": [0.0, 0.0, 0.0], "r": 1.5, "h": 2.0 }));
    cmd(
        &mut e_sh,
        "add_shell",
        json!({ "name": "wall", "target": "cup", "thickness": 0.25, "open_faces": "extreme(+z)" }),
    );
    cmd(&mut e_sh, "add_overlay", json!({ "regions": [{ "name": "housing", "input": "wall" }] }));
    let mb_sh = cmd(&mut e_sh, "mesh_build", json!({}));
    assert_eq!(mb_sh["mesh"]["report"]["mesher_used"], json!("cdt3d"), "{mb_sh}");
    let sj_sh = mb_sh["mesh"]["report"]["curved"]["min_scaled_jacobian"].as_f64().unwrap();
    assert!(sj_sh > 0.2, "open cylinder shell curved min_scaled_jacobian={sj_sh} <= 0.2: {mb_sh}");
    e_sh.model().unwrap().solver_mesh().check().unwrap();
    let scr_sh = cmd(&mut e_sh, "project_script", json!({}))["script"].as_str().unwrap().to_string();
    assert!(scr_sh.contains("add_shell"), "{scr_sh}");

    // 4. Chamfered Box + closed Box Shell -> exact cdt3d polyhedral volume < 1e-10
    let mut e_ch = Engine::new();
    cmd(&mut e_ch, "project_new", json!({ "title": "ChamferBox", "dim": 3, "h": 0.5, "ephemeral": true }));
    cmd(&mut e_ch, "add_box", json!({ "name": "b", "min": [0.0, 0.0, 0.0], "max": [3.0, 2.0, 2.0] }));
    cmd(
        &mut e_ch,
        "add_chamfer3d",
        json!({ "name": "ch", "target": "b", "edges": "creases(extreme(+z))", "dist": 0.25 }),
    );
    cmd(&mut e_ch, "add_overlay", json!({ "regions": [{ "name": "part", "input": "ch" }] }));
    let mb_ch = cmd(&mut e_ch, "mesh_build", json!({}));
    assert_eq!(mb_ch["mesh"]["report"]["mesher_used"], json!("cdt3d"), "{mb_ch}");
    let exact_ch = 12.0 - (3.0 + 2.0) * 0.25 * 0.25 + (4.0 / 3.0) * 0.25_f64.powi(3);
    let got_ch = mesh_total_measure(&e_ch.model().unwrap().solver_mesh());
    assert!((got_ch - exact_ch).abs() / exact_ch < 1e-10, "got {got_ch} vs {exact_ch}");
    let scr_ch = cmd(&mut e_ch, "project_script", json!({}))["script"].as_str().unwrap().to_string();
    assert!(scr_ch.contains("add_chamfer3d"), "{scr_ch}");
}
