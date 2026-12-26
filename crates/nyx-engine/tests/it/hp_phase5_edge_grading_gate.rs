// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 5 sharp-edge / material+halo `hp` grading (`set_mesh.edge_grading`) end-to-end gate tests.

use femcore::mesh::cells::CellType;
use nyx_engine::Engine;
use nyx_physics::{HpFieldSpace, HpModalData, Mesh, SolveResult};
use serde_json::{json, Value};
use std::collections::BTreeSet;
use std::f64::consts::PI;
#[cfg(feature = "hdf5")]
use std::path::PathBuf;

/// Exact SI speed of light in vacuum (m/s).
const C0: f64 = 299_792_458.0;

/// Dielectric block cavity geometry and converged Phase 5 Step 1 reference wavenumber (`+/- ~1e-6`).
const BLOCK_OUTER_HALF: f64 = 1.0;
const BLOCK_INNER_HALF: f64 = 0.5;
const BLOCK_EPS_R: f64 = 12.1;
const BLOCK_K0_REF: f64 = 1.4672957;

fn call(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("command `{name}` failed: {err}"))
}

#[cfg(feature = "hdf5")]
fn tmp_path(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("nyx-hp-phase5-{}-{name}", std::process::id()))
}

fn sorted_mode_k0s(res: &SolveResult) -> Vec<f64> {
    let mut k0s: Vec<f64> = res
        .solutions
        .iter()
        .filter_map(|s| s.value.or_else(|| s.eigenvalue.map(|ev| ev[0])))
        .map(|f| 2.0 * PI * f / C0)
        .collect();
    k0s.sort_by(f64::total_cmp);
    k0s
}

fn parse_free_dofs(res: &SolveResult) -> Option<usize> {
    // Log line format: "hierarchical H(curl) order 4, 43332 dofs (38040 after constraints), ..."
    for line in &res.log {
        if let Some((_, rest)) = line.split_once("dofs (") {
            if let Some((num_str, _)) = rest.split_once(" after constraints") {
                if let Ok(v) = num_str.trim().parse::<usize>() {
                    return Some(v);
                }
            }
        }
    }
    None
}

fn build_swept_block_engine(order: u8, edge_grading: Option<bool>) -> Engine {
    let f_ref = C0 * BLOCK_K0_REF / (2.0 * PI);
    let f_search = 0.9 * f_ref;
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "Dielectric block swept", "dim": 2 }));
    call(
        &mut e,
        "add_rect",
        json!({
            "name": "outer_rect",
            "min": [-BLOCK_OUTER_HALF, -BLOCK_OUTER_HALF],
            "max": [BLOCK_OUTER_HALF, BLOCK_OUTER_HALF]
        }),
    );
    call(
        &mut e,
        "add_rect",
        json!({
            "name": "diel_rect",
            "min": [-BLOCK_INNER_HALF, -BLOCK_INNER_HALF],
            "max": [BLOCK_INNER_HALF, BLOCK_INNER_HALF]
        }),
    );
    call(
        &mut e,
        "add_overlay",
        json!({
            "regions": [
                { "name": "air", "input": "outer_rect" },
                { "name": "dielectric", "input": "diel_rect" }
            ]
        }),
    );
    let mut mesh_args = json!({
        "h": 0.85,
        "sweep_axis": "Z",
        "sweep": [
            { "thickness": 0.5, "n": 2, "fill": "air" },
            { "thickness": 1.0, "n": 3 },
            { "thickness": 0.5, "n": 2, "fill": "air" }
        ]
    });
    if let Some(eg) = edge_grading {
        mesh_args["edge_grading"] = json!(eg);
    }
    call(&mut e, "set_mesh", mesh_args);
    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "cavity",
            "order": order,
            "study_params": { "f_search": f_search, "n_modes": 4 }
        }),
    );
    call(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0, "mu_r": 1.0 } }),
    );
    call(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "dielectric", "material": { "eps_r": BLOCK_EPS_R, "mu_r": 1.0 } }),
    );
    e
}

fn build_uniform_tet_block_engine(order: u8, h: f64) -> Engine {
    let f_ref = C0 * BLOCK_K0_REF / (2.0 * PI);
    let f_search = 0.9 * f_ref;
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "Dielectric block uniform tet", "dim": 3 }));
    call(
        &mut e,
        "add_box",
        json!({
            "name": "outer_box",
            "min": [-BLOCK_OUTER_HALF, -BLOCK_OUTER_HALF, -BLOCK_OUTER_HALF],
            "max": [BLOCK_OUTER_HALF, BLOCK_OUTER_HALF, BLOCK_OUTER_HALF]
        }),
    );
    call(
        &mut e,
        "add_box",
        json!({
            "name": "diel_box",
            "min": [-BLOCK_INNER_HALF, -BLOCK_INNER_HALF, -BLOCK_INNER_HALF],
            "max": [BLOCK_INNER_HALF, BLOCK_INNER_HALF, BLOCK_INNER_HALF]
        }),
    );
    call(
        &mut e,
        "add_overlay",
        json!({
            "regions": [
                { "name": "air", "input": "outer_box" },
                { "name": "dielectric", "input": "diel_box" }
            ]
        }),
    );
    call(&mut e, "set_mesh", json!({ "h": h }));
    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "cavity",
            "order": order,
            "study_params": { "f_search": f_search, "n_modes": 4 }
        }),
    );
    call(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0, "mu_r": 1.0 } }),
    );
    call(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "dielectric", "material": { "eps_r": BLOCK_EPS_R, "mu_r": 1.0 } }),
    );
    e
}

#[cfg(feature = "hdf5")]
fn cell_centroids_for_label(mesh: &femcore::mesh::MixedDiscretisation, label: i32, limit: usize) -> Vec<[f64; 3]> {
    let mut pts = Vec::new();
    for ci in 0..mesh.n_cells() {
        if mesh.cell_labels[ci] != label {
            continue;
        }
        let verts = mesh.cell(ci);
        let mut c = [0.0; 3];
        for &v in verts {
            let p = mesh.point(v as usize);
            c[0] += p[0];
            c[1] += p[1];
            c[2] += p[2];
        }
        let inv = 1.0 / (verts.len() as f64);
        pts.push([c[0] * inv, c[1] * inv, c[2] * inv]);
        if pts.len() >= limit {
            break;
        }
    }
    pts
}

#[test]
fn dielectric_block_edge_graded_hits_gate_under_50k_dofs() {
    let mut e = build_swept_block_engine(4, Some(true));
    call(&mut e, "mesh_build", json!({}));
    let model = e.model().expect("built graded model").clone();
    let Mesh::D3(cm) = model.mesh().as_ref() else { panic!("expected 3D mesh") };
    assert_eq!(cm.n_cells(), 343);
    assert!(cm.types.iter().all(|&t| t == CellType::Hex));

    call(&mut e, "solve_run", json!({}));
    let (res, _) = e.result("ems").expect("ems graded p=4 result");
    let total_dofs = res.dofs;
    let free_dofs = parse_free_dofs(res).expect("free dofs in solver log");
    assert!(total_dofs <= 50_000, "total dofs {total_dofs} > 50,000 gate");
    assert!(free_dofs <= 50_000, "free dofs {free_dofs} > 50,000 gate");
    assert!(res.scalar("static_dc_modes").is_none(), "unexpected static_dc_modes: {:?}", res.scalars);

    let k0s = sorted_mode_k0s(res);
    assert_eq!(k0s.len(), 4);
    assert!(k0s[0] > 1.4, "spurious low mode detected: {k0s:?}");
    assert!(k0s[0] <= BLOCK_K0_REF, "unexpected overshoot above reference: {} > {BLOCK_K0_REF}", k0s[0]);
    let rel_err = (k0s[0] - BLOCK_K0_REF).abs() / BLOCK_K0_REF;
    assert!(rel_err <= 1e-4, "rel_err {rel_err:.3e} > 1e-4 (k0={k0s:?})");

    let hp = HpModalData::of(res).expect("hp_modes payload").clone();
    assert_eq!(hp.space, HpFieldSpace::HCurl);
    assert_eq!(hp.order, 4);
    assert_eq!(hp.cell_orders.len(), cm.n_cells());
    let unique_orders: BTreeSet<u8> = hp.cell_orders.iter().copied().collect();
    assert_eq!(unique_orders, BTreeSet::from([3u8, 4u8]), "expected variable p={{3, 4}} orders");

    #[cfg(feature = "hdf5")]
    {
        let diel_label = model.labels().domains.iter().find(|d| d.name == "dielectric").unwrap().id;
        let pts = cell_centroids_for_label(&model.mixed_mesh(), diel_label, 3);
        let pr0 = call(&mut e, "probe", json!({ "physics": "ems", "expr": "Ex", "points": pts }));
        let int0 = call(&mut e, "integrate", json!({ "physics": "ems", "expr": "norm2(E)", "region": "dielectric" }));
        let int0_v = int0["value"].as_f64().unwrap();
        assert!(int0_v.is_finite() && int0_v > 0.0, "int0={int0}");

        let h5_path = tmp_path("dielectric_block_graded_p4.h5");
        let _ = std::fs::remove_file(&h5_path);
        call(&mut e, "export_results", json!({ "path": h5_path.to_str().unwrap() }));

        let rt_st = nyx_engine::h5io::read_results(&h5_path).expect("read graded h5");
        let rt_res = rt_st.results.iter().find(|(k, _)| k == "ems").map(|(_, r)| r).unwrap();
        let rt_hp = HpModalData::of(rt_res).expect("hp_modes after h5 reload");
        assert_eq!(rt_hp.space, hp.space);
        assert_eq!(rt_hp.order, hp.order);
        assert_eq!(rt_hp.cell_orders, hp.cell_orders, "cell_orders lost in HDF5 roundtrip");
        assert_eq!(rt_hp.solutions.len(), hp.solutions.len());
        for (sa, sb) in rt_hp.solutions.iter().zip(&hp.solutions) {
            for (x, y) in sa.re.iter().zip(&sb.re) {
                assert_eq!(x.to_bits(), y.to_bits(), "re bit mismatch");
            }
            for (x, y) in sa.im.iter().zip(&sb.im) {
                assert_eq!(x.to_bits(), y.to_bits(), "im bit mismatch");
            }
        }

        let mut e2 = Engine::new();
        call(&mut e2, "open_results", json!({ "path": h5_path.to_str().unwrap() }));
        let pr1 = call(&mut e2, "probe", json!({ "physics": "ems", "expr": "Ex", "points": pts }));
        let int1 = call(&mut e2, "integrate", json!({ "physics": "ems", "expr": "norm2(E)", "region": "dielectric" }));
        for i in 0..pts.len() {
            let v0 = pr0["values"][i].as_f64().unwrap();
            let v1 = pr1["values"][i].as_f64().unwrap();
            let scale = v0.abs().max(1e-30);
            assert!((v1 - v0).abs() <= 1e-11 * scale, "probe mismatch at {i}: {v0} vs {v1}");
        }
        let int1_v = int1["value"].as_f64().unwrap();
        assert!((int1_v - int0_v).abs() <= 1e-11 * int0_v, "integrate mismatch: {int0_v} vs {int1_v}");
        let _ = std::fs::remove_file(&h5_path);
    }

    eprintln!(
        "dielectric_block_graded_p4: cells={}, dofs={total_dofs}, free_dofs={free_dofs}, k0={:.9}, rel_err={rel_err:.3e}",
        cm.n_cells(),
        k0s[0]
    );
}

#[test]
fn dielectric_block_edge_grading_cuts_dofs_over_3x_at_1e3() {
    let mut e_graded = build_swept_block_engine(3, Some(true));
    call(&mut e_graded, "mesh_build", json!({}));
    call(&mut e_graded, "solve_run", json!({}));
    let (res_g, _) = e_graded.result("ems").expect("graded p=3 result");
    let free_g = parse_free_dofs(res_g).expect("graded free dofs");
    let k0_g = sorted_mode_k0s(res_g);
    assert!(res_g.scalar("static_dc_modes").is_none());
    assert!(k0_g[0] > 1.4, "spurious low mode in graded p=3: {k0_g:?}");
    let err_g = (k0_g[0] - BLOCK_K0_REF).abs() / BLOCK_K0_REF;
    assert!(err_g <= 1e-3, "graded p=3 err {err_g:.3e} > 1e-3");

    let mut e_base = build_uniform_tet_block_engine(3, 0.25);
    call(&mut e_base, "mesh_build", json!({}));
    call(&mut e_base, "solve_run", json!({}));
    let (res_b, _) = e_base.result("ems").expect("uniform tet p=3 result");
    let free_b = parse_free_dofs(res_b).expect("baseline free dofs");
    let k0_b = sorted_mode_k0s(res_b);
    assert!(res_b.scalar("static_dc_modes").is_none());
    assert!(k0_b[0] > 1.4, "spurious low mode in baseline p=3: {k0_b:?}");
    let err_b = (k0_b[0] - BLOCK_K0_REF).abs() / BLOCK_K0_REF;
    assert!(err_b <= 1e-3, "baseline p=3 err {err_b:.3e} > 1e-3");

    let total_ratio = res_b.dofs as f64 / res_g.dofs as f64;
    let free_ratio = free_b as f64 / free_g as f64;
    assert!(total_ratio >= 3.0, "total DOF reduction {total_ratio:.2}x < 3x ({} vs {})", res_b.dofs, res_g.dofs);
    assert!(free_ratio >= 3.0, "free DOF reduction {free_ratio:.2}x < 3x ({free_b} vs {free_g})");
    eprintln!(
        "stop_rule_p3: graded=({}/{free_g}, err={err_g:.3e}) vs tet_h0.25=({}/{free_b}, err={err_b:.3e}) -> {total_ratio:.2}x total / {free_ratio:.2}x free",
        res_g.dofs, res_b.dofs
    );
}

#[test]
fn edge_grading_general_2d_outline_swept_prism_works() {
    let f_search = 0.9 * C0 * 1.47 / (2.0 * PI);
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "Curved outer + square core swept prism", "dim": 2 }));
    call(&mut e, "add_circle", json!({ "name": "outer_cyl", "center": [0.0, 0.0], "r": 1.0 }));
    call(&mut e, "add_rect", json!({ "name": "core_sq", "min": [-0.4, -0.4], "max": [0.4, 0.4] }));
    call(
        &mut e,
        "add_overlay",
        json!({
            "regions": [
                { "name": "air", "input": "outer_cyl" },
                { "name": "core", "input": "core_sq" }
            ]
        }),
    );
    call(
        &mut e,
        "set_mesh",
        json!({
            "h": 0.70,
            "curved": true,
            "edge_grading": true,
            "sweep_axis": "Z",
            "sweep": [
                { "thickness": 0.5, "n": 1, "fill": "air" },
                { "thickness": 1.0, "n": 1 },
                { "thickness": 0.5, "n": 1, "fill": "air" }
            ]
        }),
    );
    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "cavity",
            "order": 3,
            "study_params": { "f_search": f_search, "n_modes": 3 }
        }),
    );
    call(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0, "mu_r": 1.0 } }),
    );
    call(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "core", "material": { "eps_r": 12.1, "mu_r": 1.0 } }),
    );

    let built = call(&mut e, "mesh_build", json!({}));
    let inv = built["mesh"]["report"]["curved"]["inverted_cells"].as_u64().unwrap_or(0);
    assert_eq!(inv, 0, "expected zero inverted cells: {built}");
    let model = e.model().expect("prism model").clone();
    let Mesh::D3(cm) = model.mesh().as_ref() else { panic!("expected 3D mesh") };
    assert!(cm.n_cells() > 0);
    assert!(cm.types.iter().all(|&t| t == CellType::Prism), "expected pure Prism sweep");
    assert!(cm.geom_order() >= 2, "expected curved geometry preserved, got order {}", cm.geom_order());

    call(&mut e, "solve_run", json!({}));
    let (res, _) = e.result("ems").expect("prism hp solve result");
    assert!(res.scalar("static_dc_modes").is_none(), "unexpected static_dc_modes");
    let hp = HpModalData::of(res).expect("hp_modes payload");
    assert_eq!(hp.cell_orders.len(), cm.n_cells());
    let k0s = sorted_mode_k0s(res);
    assert_eq!(k0s.len(), 3);
    assert!(k0s.iter().all(|k| k.is_finite() && *k > 1.0), "unexpected prism k0s: {k0s:?}");
    eprintln!(
        "prism_fallback_p3: cells={}, dofs={}, geom_order={}, k0s={k0s:?}",
        cm.n_cells(),
        res.dofs,
        cm.geom_order()
    );
}

#[test]
fn edge_grading_off_by_default_preserves_legacy_mesh() {
    let mut e_default = build_swept_block_engine(3, None);
    let pj: Value =
        serde_json::from_str(call(&mut e_default, "project_json", json!({}))["json"].as_str().unwrap()).unwrap();
    assert!(
        pj["mesh"].get("edge_grading").is_none() || pj["mesh"]["edge_grading"] == json!(false),
        "edge_grading must default to false/omitted: {}",
        pj["mesh"]
    );
    call(&mut e_default, "mesh_build", json!({}));

    let mut e_false = build_swept_block_engine(3, Some(false));
    call(&mut e_false, "mesh_build", json!({}));

    let m_def = e_default.model().unwrap();
    let m_off = e_false.model().unwrap();
    let (Mesh::D3(c0), Mesh::D3(c1)) = (m_def.mesh().as_ref(), m_off.mesh().as_ref()) else {
        panic!("expected 3D swept meshes");
    };
    assert_eq!(c0.points, c1.points);
    assert_eq!(c0.types, c1.types);
    assert_eq!(c0.conn, c1.conn);
    assert_eq!(c0.label, c1.label);
    assert_eq!(c0.facet_conn, c1.facet_conn);
    assert_eq!(c0.facet_label, c1.facet_label);
    assert!(c0.types.iter().all(|&t| t == CellType::Tet), "legacy uncurved sweep stays Tet");

    let mut e_on = build_swept_block_engine(3, Some(true));
    call(&mut e_on, "mesh_build", json!({}));
    let Mesh::D3(c_on) = e_on.model().unwrap().mesh().as_ref() else { panic!("expected 3D mesh") };
    assert!(c_on.types.iter().all(|&t| t == CellType::Hex));
    assert_ne!(c0.n_cells(), c_on.n_cells());
}
