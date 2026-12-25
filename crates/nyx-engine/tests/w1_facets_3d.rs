// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Facet labelling of planar walls in swept (C5) and free (C3) 3D meshes: a drawn planar face only labels mesh facets that lie in
//! its plane, so `symmetry` on an `outer & plane(..)` selection sees a single axis-aligned normal and the selected area is the drawn one.

use nyx_engine::Engine;
use nyx_physics::LabelResolver;
use serde_json::{json, Value};

fn c(e: &mut Engine, cmd: &str, args: Value) -> Value {
    e.call(cmd, &args).unwrap_or_else(|err| panic!("{cmd} failed: {err}"))
}

/// Facets of the meshed model whose label is selected by `sel`: (total area, area-weighted |n_axis| for each axis, worst
/// off-plane deviation of the facet normal from `axis`).
fn facet_stats(e: &Engine, sel: &str, axis: usize) -> (f64, [f64; 3], f64) {
    let model = e.model().unwrap();
    let labs = model.boundaries(sel).unwrap();
    let m = model.solver_mesh();
    let (mut area, mut wn, mut worst) = (0.0, [0.0; 3], 0.0f64);
    for f in 0..m.n_facets() {
        if !labs.contains(&m.facet_labels[f]) {
            continue;
        }
        let v = m.facet(f);
        let p = [m.point(v[0] as usize), m.point(v[1] as usize), m.point(v[2] as usize)];
        let a = [p[1][0] - p[0][0], p[1][1] - p[0][1], p[1][2] - p[0][2]];
        let b = [p[2][0] - p[0][0], p[2][1] - p[0][1], p[2][2] - p[0][2]];
        let n = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
        let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        let ar = 0.5 * len;
        area += ar;
        for k in 0..3 {
            wn[k] += ar * (n[k] / len).abs();
        }
        worst = worst.max(1.0 - (n[axis] / len).abs());
        if 1.0 - (n[axis] / len).abs() > 1e-9 {
            let cen = [0, 1, 2].map(|k| (p[0][k] + p[1][k] + p[2][k]) / 3.0);
            let name = model.labels().boundaries.iter().find(|b| b.id == m.facet_labels[f]).map(|b| b.name.clone());
            eprintln!(
                "  off-plane facet {f} label {} {name:?} n={:?} cen={cen:?} area={ar:e}",
                m.facet_labels[f],
                n.map(|x| x / len)
            );
        }
    }
    (area, wn, worst)
}

const C5_T: f64 = 100e-9;
const C5_D: f64 = 247.487e-9;
const C5_YE: f64 = 483.103e-9;
const C5_YM: f64 = 763.103e-9;

fn c5_engine(h: f64) -> Engine {
    let t = C5_T;
    let mut e = Engine::new();
    c(&mut e, "project_new", json!({ "title": "c5", "dim": 3, "h": h, "ephemeral": true }));
    c(&mut e, "add_rect", json!({ "name": "strip_r", "min": [0.0, -C5_YE], "max": [C5_D, C5_YE] }));
    c(&mut e, "add_rect", json!({ "name": "mid_r", "min": [0.0, -C5_YM], "max": [C5_D, C5_YM] }));
    let pts: Vec<[f64; 2]> =
        [[66.82, 24.75], [51.97, 32.17], [0.0, 185.62], [0.0, -185.62], [66.82, -24.75], [185.62, 0.0]]
            .iter()
            .map(|p| [p[0] * 1e-9, p[1] * 1e-9])
            .collect();
    c(&mut e, "add_polygon", json!({ "name": "hole", "pts": pts }));
    c(&mut e, "add_difference", json!({ "name": "strip_h", "a": "strip_r", "b": ["hole"] }));
    c(&mut e, "add_extrude", json!({ "name": "film", "profile": "strip_h", "axis": "Z", "from": 0.0, "to": t }));
    c(&mut e, "add_extrude", json!({ "name": "sub", "profile": "mid_r", "axis": "Z", "from": -t, "to": 0.0 }));
    c(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "Sub", "input": "sub" }, { "name": "Film", "input": "film" }] }),
    );
    c(
        &mut e,
        "set_mesh",
        json!({ "h": h, "sweep_axis": "Z", "sweep": [{ "thickness": t, "n": 1 }, { "thickness": t, "n": 1 }] }),
    );
    c(&mut e, "mesh_build", json!({}));
    e
}

fn sms_setup(e: &mut Engine, regions: &[&str], fixed_on: &str) {
    c(
        e,
        "add_physics",
        json!({ "physics": "sms", "study": "eigenfrequency", "order": 1, "study_params": { "n_modes": 2, "f_search": 5e9 } }),
    );
    for r in regions {
        c(e, "set_material", json!({ "physics": "sms", "region": r, "material": "silicon" }));
    }
    c(e, "add_condition", json!({ "physics": "sms", "on": fixed_on, "kind": "fixed", "params": {} }));
}

#[test]
fn c5_wall_label_never_lands_on_hole_floor_facet() {
    let drawn = {
        // x = 0 wall: the substrate wall (2 ym x t) plus the film wall outside the hole opening (2 (ye - 185.62 nm) x t)
        2.0 * C5_YM * C5_T + 2.0 * (C5_YE - 185.62e-9) * C5_T
    };
    for h_nm in [100.0, 84.0, 77.0, 70.0, 60.0, 50.0] {
        let mut e = c5_engine(h_nm * 1e-9);
        let (area, wn, worst) = facet_stats(&e, "outer & plane(x = 0.0)", 0);
        eprintln!(
            "h={h_nm} area={area:e} drawn={drawn:e} |nx|={:e} |ny|={:e} |nz|={:e} worst={worst:e}",
            wn[0], wn[1], wn[2]
        );
        assert!(wn[2] == 0.0 && wn[1] == 0.0, "h = {h_nm} nm: tilted/horizontal facets on x = 0: {wn:?}");
        assert!((area - drawn).abs() <= 1e-9 * drawn, "h = {h_nm} nm: area {area:e} != drawn {drawn:e}");
        sms_setup(&mut e, &["Film", "Sub"], "outer & plane(z = -1e-7)");
        c(
            &mut e,
            "add_condition",
            json!({ "physics": "sms", "on": "outer & plane(x = 0.0)", "kind": "symmetry", "params": {} }),
        );
        c(&mut e, "solve_run", json!({ "physics": "sms" }));
        let int_nz = c(
            &mut e,
            "integrate",
            json!({ "physics": "sms", "expr": "abs(nz)", "boundary": "outer & plane(x = 0.0)" }),
        )["value"]
            .as_f64()
            .unwrap();
        let int_area =
            c(&mut e, "integrate", json!({ "physics": "sms", "expr": "1.0", "boundary": "outer & plane(x = 0.0)" }))
                ["value"]
                .as_f64()
                .unwrap();
        assert_eq!(int_nz, 0.0, "h = {h_nm} nm: integrate abs(nz) = {int_nz:e}");
        assert!(
            (int_area - drawn).abs() <= 1e-9 * drawn,
            "h = {h_nm} nm: integrate area {int_area:e} != drawn {drawn:e}"
        );
    }
}

fn c3_engine(h: f64) -> (Engine, Value) {
    let mut e = Engine::new();
    c(&mut e, "project_new", json!({ "title": "c3", "dim": 3, "h": h, "ephemeral": true }));
    c(&mut e, "add_box", json!({ "name": "sub", "min": [0.0, 0.0, -3e-6], "max": [0.5e-6, 0.5e-6, 0.0] }));
    c(&mut e, "add_box", json!({ "name": "film", "min": [0.0, 0.0, 0.0], "max": [0.5e-6, 0.5e-6, 0.6e-6] }));
    c(&mut e, "add_box", json!({ "name": "arm1", "min": [-0.1e-6, -0.1e-6, 0.0], "max": [0.4e-6, 0.1e-6, 0.7e-6] }));
    c(&mut e, "add_box", json!({ "name": "arm2", "min": [-0.1e-6, -0.1e-6, 0.0], "max": [0.1e-6, 0.4e-6, 0.7e-6] }));
    c(&mut e, "add_union", json!({ "name": "arms", "ids": ["arm1", "arm2"] }));
    c(&mut e, "add_difference", json!({ "name": "slab", "a": "film", "b": ["arms"] }));
    c(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "Sub", "input": "sub" }, { "name": "Film", "input": "slab" }] }),
    );
    c(&mut e, "set_mesh", json!({ "h": h }));
    let mb = c(&mut e, "mesh_build", json!({}));
    (e, mb)
}

#[test]
fn c3_symmetry_on_free_3d_mesh_planar_walls() {
    let (mut e, mb) = c3_engine(0.15e-6);
    eprintln!("mesher_used={} warnings={}", mb["mesh"]["report"]["mesher_used"], mb["mesh"]["report"]["warnings"]);
    let walls = [
        ("outer & plane(x = 0)", 0usize, 0.5e-6 * 3.0e-6 + 0.1e-6 * 0.6e-6),
        ("outer & plane(x = 5e-7)", 0, 0.5e-6 * 3.6e-6),
        ("outer & plane(y = 0)", 1, 0.5e-6 * 3.0e-6 + 0.1e-6 * 0.6e-6),
        ("outer & plane(y = 5e-7)", 1, 0.5e-6 * 3.6e-6),
    ];
    for (sel, axis, drawn) in walls {
        let (area, wn, worst) = facet_stats(&e, sel, axis);
        eprintln!("{sel}: area={area:e} drawn={drawn:e} wn={wn:?} worst={worst:e}");
        assert!(worst <= 1e-9, "{sel}: a facet tilts off the wall plane by {worst:e}");
        assert!((area - drawn).abs() <= 1e-9 * drawn, "{sel}: area {area:e} != drawn {drawn:e}");
    }
    sms_setup(&mut e, &["Film", "Sub"], "outer & plane(z = -3e-6)");
    for (sel, _, _) in walls {
        c(&mut e, "add_condition", json!({ "physics": "sms", "on": sel, "kind": "symmetry", "params": {} }));
    }
    c(&mut e, "solve_run", json!({ "physics": "sms" }));
    for expr in ["abs(ny)", "abs(nz)"] {
        let v =
            c(&mut e, "integrate", json!({ "physics": "sms", "expr": expr, "boundary": "outer & plane(x = 5e-7)" }))
                ["value"]
                .as_f64()
                .unwrap();
        assert_eq!(v, 0.0, "integrate {expr} on x = 5e-7: {v:e}");
    }
    let x_hi_area =
        c(&mut e, "integrate", json!({ "physics": "sms", "expr": "1.0", "boundary": "outer & plane(x = 5e-7)" }))
            ["value"]
            .as_f64()
            .unwrap();
    assert!((x_hi_area - 1.8e-12).abs() <= 1e-21, "x = 5e-7 area {x_hi_area:e} != 1.8e-12");
}
