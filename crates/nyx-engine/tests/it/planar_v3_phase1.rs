// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 1 Stage 1.2 (`1B-engine` + `1B-dfs`) end-to-end verification tests for mesh-free
//! `planar_bem` / `planar_stream` (`PlanarModel` bypass, zero 3D tets, enclosed PEC box walls,
//! generalized $M$-layer stacks, and `thickness > 0` / `etch_depth > 0` rejection).

use nyx_engine::{Engine, MeshSettings, MeshedModel, Mesher};
use nyx_physics::{CapacitanceMatrixData, Error, InductanceMatrixData};
use serde_json::json;
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

struct CountingMesher {
    inner: nyx_engine::FemcoreMesher,
    calls: AtomicUsize,
}

impl CountingMesher {
    fn new() -> Arc<Self> {
        Arc::new(Self { inner: nyx_engine::FemcoreMesher, calls: AtomicUsize::new(0) })
    }

    fn count(&self) -> usize {
        self.calls.load(Ordering::SeqCst)
    }
}

impl Mesher for CountingMesher {
    fn mesh(
        &self,
        geometry: &geom::model::FeatureList,
        settings: &MeshSettings,
        sizing: Option<&nyx_physics::Sizing>,
    ) -> Result<MeshedModel, Error> {
        self.calls.fetch_add(1, Ordering::SeqCst);
        self.inner.mesh(geometry, settings, sizing)
    }

    fn mesh_with_assets(
        &self,
        geometry: &geom::model::FeatureList,
        plc_assets: &BTreeMap<String, geom::surface3::TaggedPlc>,
        settings: &MeshSettings,
        sizing: Option<&nyx_physics::Sizing>,
    ) -> Result<MeshedModel, Error> {
        self.calls.fetch_add(1, Ordering::SeqCst);
        self.inner.mesh_with_assets(geometry, plc_assets, settings, sizing)
    }
}

#[test]
fn phase1_mesh_free_planar_bem_and_planar_stream_build_zero_tets() {
    // 1. Electrostatic `planar_bem` on 3D chip stack without `mesh_build`: zero `Mesher` calls, 0 cells.
    let mut e_bem = Engine::new();
    let spy_bem = CountingMesher::new();
    e_bem.set_mesher(spy_bem.clone());
    e_bem.call("project_new", &json!({ "title": "Phase1 ZeroTet BEM", "dim": 3 })).unwrap();
    e_bem
        .call("add_rect", &json!({ "name": "pad_a_2d", "min": [-110.0e-6, -50.0e-6], "max": [-20.0e-6, 50.0e-6] }))
        .unwrap();
    e_bem
        .call("add_rect", &json!({ "name": "pad_b_2d", "min": [20.0e-6, -50.0e-6], "max": [110.0e-6, 50.0e-6] }))
        .unwrap();
    e_bem.call("add_sheet", &json!({ "name": "pad_a", "input": "pad_a_2d", "z": 0.0 })).unwrap();
    e_bem.call("add_sheet", &json!({ "name": "pad_b", "input": "pad_b_2d", "z": 0.0 })).unwrap();
    e_bem
        .call(
            "add_chip_stack",
            &json!({ "lateral_pad": 160.0e-6, "t_sub": 120.0e-6, "h_vac_top": 150.0e-6, "h_vac_bot": 150.0e-6 }),
        )
        .unwrap();
    e_bem.call("set_mesh", &json!({ "h": 24.0e-6 })).unwrap();
    e_bem
        .call(
            "add_physics",
            &json!({
                "physics": "dfs",
                "study": "electrostatic",
                "order": 1,
                "study_params": { "formulation": "planar_bem", "richardson": false }
            }),
        )
        .unwrap();
    e_bem.call("set_material", &json!({ "physics": "dfs", "region": "Si", "material": { "eps_r": 11.45 } })).unwrap();
    e_bem.call("set_material", &json!({ "physics": "dfs", "region": "VacTop", "material": { "eps_r": 1.0 } })).unwrap();
    e_bem.call("set_material", &json!({ "physics": "dfs", "region": "VacBot", "material": { "eps_r": 1.0 } })).unwrap();
    e_bem.call("add_condition", &json!({ "physics": "dfs", "on": "vac_top.zmax", "kind": "ground" })).unwrap();
    e_bem.call("add_condition", &json!({ "physics": "dfs", "on": "vac_bot.zmin", "kind": "ground" })).unwrap();
    e_bem
        .call(
            "add_condition",
            &json!({ "physics": "dfs", "on": "pad_a", "kind": "terminal", "params": { "name": "a" } }),
        )
        .unwrap();
    e_bem
        .call(
            "add_condition",
            &json!({ "physics": "dfs", "on": "pad_b", "kind": "terminal", "params": { "name": "b" } }),
        )
        .unwrap();

    e_bem.call("solve_run", &json!({})).unwrap();
    assert_eq!(spy_bem.count(), 0, "planar_bem must bypass 3D volumetric meshing completely");
    assert_eq!(e_bem.model().expect("model present").mesh().n_cells(), 0, "planar_bem placeholder must hold 0 cells");
    let cap = CapacitanceMatrixData::of(e_bem.result("dfs").unwrap().0).expect("capacitance matrix");
    assert_eq!(cap.terminals, vec!["a", "b"]);
    assert!(cap.maxwell_matrix_f[0][0] > 0.0 && cap.maxwell_matrix_f[0][1] < 0.0, "matrix: {:?}", cap.maxwell_matrix_f);

    // 2. Magnetostatic `planar_stream` on 3D superconducting strip without `mesh_build`: zero `Mesher` calls, 0 cells.
    let mut e_ps = Engine::new();
    let spy_ps = CountingMesher::new();
    e_ps.set_mesher(spy_ps.clone());
    e_ps.call("project_new", &json!({ "title": "Phase1 ZeroTet Stream", "dim": 3 })).unwrap();
    e_ps.call(
        "add_box",
        &json!({ "name": "sub_box", "min": [-120.0e-6, -80.0e-6, -80.0e-6], "max": [120.0e-6, 80.0e-6, 0.0] }),
    )
    .unwrap();
    e_ps.call(
        "add_box",
        &json!({ "name": "vac_box", "min": [-120.0e-6, -80.0e-6, 0.0], "max": [120.0e-6, 80.0e-6, 80.0e-6] }),
    )
    .unwrap();
    e_ps.call("add_rect", &json!({ "name": "strip_poly", "min": [-60.0e-6, -15.0e-6], "max": [60.0e-6, 15.0e-6] }))
        .unwrap();
    e_ps.call("add_sheet", &json!({ "name": "strip", "input": "strip_poly", "z": 0.0 })).unwrap();
    e_ps.call(
        "add_overlay",
        &json!({ "regions": [{ "name": "sub", "input": "sub_box" }, { "name": "vac", "input": "vac_box" }] }),
    )
    .unwrap();
    e_ps.call("set_mesh", &json!({ "h": 10.0e-6 })).unwrap();
    e_ps.call(
        "add_physics",
        &json!({
            "physics": "dfs",
            "study": "magnetostatic",
            "order": 1,
            "study_params": { "formulation": "planar_stream" }
        }),
    )
    .unwrap();
    e_ps.call("set_material", &json!({ "physics": "dfs", "region": "sub", "material": { "mu_r": 1.0 } })).unwrap();
    e_ps.call("set_material", &json!({ "physics": "dfs", "region": "vac", "material": { "mu_r": 1.0 } })).unwrap();
    e_ps.call(
        "add_condition",
        &json!({ "physics": "dfs", "on": "strip", "kind": "london_sheet", "params": { "L_k_sq": 2.0e-12 } }),
    )
    .unwrap();
    e_ps.call(
        "add_condition",
        &json!({
            "physics": "dfs",
            "on": "strip",
            "kind": "current_terminal",
            "params": { "name": "strip_port", "current": 1.0, "direction": [1.0, 0.0, 0.0] }
        }),
    )
    .unwrap();

    e_ps.call("solve_run", &json!({})).unwrap();
    assert_eq!(spy_ps.count(), 0, "planar_stream must bypass 3D volumetric meshing completely");
    assert_eq!(e_ps.model().expect("model present").mesh().n_cells(), 0, "planar_stream placeholder must hold 0 cells");
    let ind = InductanceMatrixData::of(e_ps.result("dfs").unwrap().0).expect("inductance matrix");
    assert_eq!(ind.terminals, vec!["strip_port"]);
    let l_strip = ind.inductance_matrix_h[0][0];
    assert!(l_strip.is_finite() && l_strip > 0.0, "expected positive finite inductance, got {l_strip:e}");
}

#[test]
fn phase1_grounded_pec_box_planar_bem_matches_3d_fem_under_0_5_percent() {
    let build_pec_box_pad = |e: &mut Engine| {
        e.call("project_new", &json!({ "title": "PEC Box Parity", "dim": 3 })).unwrap();
        e.call("add_rect", &json!({ "name": "pad_2d", "min": [-45.0e-6, -45.0e-6], "max": [45.0e-6, 45.0e-6] }))
            .unwrap();
        e.call("add_sheet", &json!({ "name": "pad", "input": "pad_2d", "z": 0.0 })).unwrap();
        e.call(
            "add_chip_stack",
            &json!({ "lateral_pad": 40.0e-6, "t_sub": 50.0e-6, "h_vac_top": 50.0e-6, "h_vac_bot": 50.0e-6 }),
        )
        .unwrap();
        e.call("add_physics", &json!({ "physics": "dfs", "study": "electrostatic", "order": 1 })).unwrap();
        e.call("set_material", &json!({ "physics": "dfs", "region": "Si", "material": { "eps_r": 11.45 } })).unwrap();
        e.call("set_material", &json!({ "physics": "dfs", "region": "VacTop", "material": { "eps_r": 1.0 } })).unwrap();
        e.call("set_material", &json!({ "physics": "dfs", "region": "VacBot", "material": { "eps_r": 1.0 } })).unwrap();
        e.call("add_condition", &json!({ "physics": "dfs", "on": "outer", "kind": "ground" })).unwrap();
        e.call(
            "add_condition",
            &json!({ "physics": "dfs", "on": "pad", "kind": "terminal", "params": { "name": "pad" } }),
        )
        .unwrap();
    };

    // 1. Mesh-free `planar_bem` with grounded PEC enclosure (`outer = ground`)
    let mut e_bem = Engine::new();
    let spy = CountingMesher::new();
    e_bem.set_mesher(spy.clone());
    build_pec_box_pad(&mut e_bem);
    e_bem.call("add_size", &json!({ "name": "sz_edge", "sel": "pad:edge", "h": 4.0e-6 })).unwrap();
    e_bem.call("set_mesh", &json!({ "h": 9.0e-6 })).unwrap();
    e_bem
        .call(
            "set_study",
            &json!({
                "physics": "dfs",
                "kind": "electrostatic",
                "order": 1,
                "params": { "formulation": "planar_bem", "richardson": true }
            }),
        )
        .unwrap();
    e_bem.call("solve_run", &json!({})).unwrap();
    assert_eq!(spy.count(), 0);
    assert_eq!(e_bem.model().unwrap().mesh().n_cells(), 0);
    let c_bem = CapacitanceMatrixData::of(e_bem.result("dfs").unwrap().0).unwrap().maxwell_matrix_f[0][0];

    // 2. Reference enclosed-box 3D `volumetric_fem` (`order = 2`, quarter-point singular edges)
    let mut e_fem = Engine::new();
    build_pec_box_pad(&mut e_fem);
    e_fem.call("add_size", &json!({ "name": "sz_edge", "sel": "pad:edge", "h": 6.0e-6 })).unwrap();
    e_fem
        .call("set_mesh", &json!({ "h": 11.0e-6, "singular_edges": "quarter_point", "quarter_point_xi": 0.25 }))
        .unwrap();
    e_fem
        .call(
            "set_study",
            &json!({
                "physics": "dfs",
                "kind": "electrostatic",
                "order": 2,
                "params": { "formulation": "volumetric_fem" }
            }),
        )
        .unwrap();
    e_fem.call("solve_run", &json!({})).unwrap();
    let c_fem = CapacitanceMatrixData::of(e_fem.result("dfs").unwrap().0).unwrap().maxwell_matrix_f[0][0];

    let rel = ((c_bem - c_fem) / c_fem).abs();
    assert!(
        rel < 0.005,
        "PEC-enclosed planar_bem ({c_bem:e} F) diverged from 3D FEM ({c_fem:e} F): rel={:.3}%",
        rel * 100.0
    );
}

#[test]
fn phase1_planar_bem_multi_layer_and_unsupported_thick_etch_audit() {
    // 1. 4-layer dielectric stack solves cleanly (`<= 2` layer limit lifted, zero tets)
    let mut e_ml = Engine::new();
    let spy = CountingMesher::new();
    e_ml.set_mesher(spy.clone());
    e_ml.call("project_new", &json!({ "title": "Phase1 4Layer Stack", "dim": 3 })).unwrap();
    for (name, z0, z1) in
        [("b1", -120.0e-6, -60.0e-6), ("b2", -60.0e-6, 0.0), ("b3", 0.0, 60.0e-6), ("b4", 60.0e-6, 120.0e-6)]
    {
        e_ml.call(
            "add_box",
            &json!({ "name": name, "min": [-150.0e-6, -150.0e-6, z0], "max": [150.0e-6, 150.0e-6, z1] }),
        )
        .unwrap();
    }
    e_ml.call("add_rect", &json!({ "name": "pad_2d", "min": [-35.0e-6, -35.0e-6], "max": [35.0e-6, 35.0e-6] }))
        .unwrap();
    e_ml.call("add_sheet", &json!({ "name": "pad", "input": "pad_2d", "z": 0.0 })).unwrap();
    e_ml.call(
        "add_overlay",
        &json!({
            "regions": [
                { "name": "VacBot", "input": "b1" },
                { "name": "Si", "input": "b2" },
                { "name": "SiO2", "input": "b3" },
                { "name": "Sapphire", "input": "b4" }
            ]
        }),
    )
    .unwrap();
    e_ml.call("set_mesh", &json!({ "h": 15.0e-6 })).unwrap();
    e_ml.call(
        "add_physics",
        &json!({
            "physics": "dfs",
            "study": "electrostatic",
            "order": 1,
            "study_params": { "formulation": "planar_bem", "richardson": false }
        }),
    )
    .unwrap();
    e_ml.call("set_material", &json!({ "physics": "dfs", "region": "VacBot", "material": { "eps_r": 1.0 } })).unwrap();
    e_ml.call("set_material", &json!({ "physics": "dfs", "region": "Si", "material": { "eps_r": 11.45 } })).unwrap();
    e_ml.call("set_material", &json!({ "physics": "dfs", "region": "SiO2", "material": { "eps_r": 3.9 } })).unwrap();
    e_ml.call("set_material", &json!({ "physics": "dfs", "region": "Sapphire", "material": { "eps_r": 9.8 } }))
        .unwrap();
    e_ml.call("add_condition", &json!({ "physics": "dfs", "on": "outer", "kind": "ground" })).unwrap();
    e_ml.call(
        "add_condition",
        &json!({ "physics": "dfs", "on": "pad", "kind": "terminal", "params": { "name": "p" } }),
    )
    .unwrap();

    e_ml.call("solve_run", &json!({})).unwrap();
    assert_eq!(spy.count(), 0);
    assert_eq!(e_ml.model().unwrap().mesh().n_cells(), 0);
    let cap_ml = CapacitanceMatrixData::of(e_ml.result("dfs").unwrap().0).unwrap();
    assert!(cap_ml.maxwell_matrix_f[0][0].is_finite() && cap_ml.maxwell_matrix_f[0][0] > 0.0);

    // 2. Reject `thickness > 0` and `etch_depth > 0` cleanly with `Error::Unsupported`.
    for (label, extra) in [("thick", json!({ "thickness": 200.0e-9 })), ("etch", json!({ "etch_depth": 150.0e-9 }))] {
        let mut e_bad = Engine::new();
        e_bad.call("project_new", &json!({ "title": format!("Phase1 Audit {label}"), "dim": 3 })).unwrap();
        e_bad
            .call("add_rect", &json!({ "name": "pad_2d", "min": [-30.0e-6, -30.0e-6], "max": [30.0e-6, 30.0e-6] }))
            .unwrap();
        let mut sheet_args = json!({ "name": "pad", "input": "pad_2d", "z": 0.0 });
        for (k, v) in extra.as_object().unwrap() {
            sheet_args[k] = v.clone();
        }
        e_bad.call("add_sheet", &sheet_args).unwrap();
        e_bad
            .call(
                "add_chip_stack",
                &json!({ "lateral_pad": 50.0e-6, "t_sub": 60.0e-6, "h_vac_top": 60.0e-6, "h_vac_bot": 0.0 }),
            )
            .unwrap();
        e_bad.call("set_mesh", &json!({ "h": 20.0e-6 })).unwrap();
        e_bad
            .call(
                "add_physics",
                &json!({
                    "physics": "dfs",
                    "study": "electrostatic",
                    "order": 1,
                    "study_params": { "formulation": "planar_bem" }
                }),
            )
            .unwrap();
        e_bad
            .call("set_material", &json!({ "physics": "dfs", "region": "Si", "material": { "eps_r": 11.45 } }))
            .unwrap();
        e_bad
            .call("set_material", &json!({ "physics": "dfs", "region": "VacTop", "material": { "eps_r": 1.0 } }))
            .unwrap();
        e_bad.call("add_condition", &json!({ "physics": "dfs", "on": "outer", "kind": "ground" })).unwrap();
        e_bad
            .call(
                "add_condition",
                &json!({ "physics": "dfs", "on": "pad", "kind": "terminal", "params": { "name": "p" } }),
            )
            .unwrap();

        let err = e_bad.call("solve_run", &json!({})).unwrap_err();
        assert_eq!(err.code(), "unsupported", "{label} must return Error::Unsupported, got {err:?}");
    }
}
