// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 7.8 integration gate: `order = "auto"`, unconditional discretization error reporting,
//! and strict command argument validation without altering `ValidationTier::Exploratory`.

use nyx_engine::validated::{Validation, ValidationTier};
use nyx_engine::Engine;
use nyx_physics::{CapacitanceMatrixData, Error};
use serde_json::{json, Value};
use std::f64::consts::PI;

const C0: f64 = 299_792_458.0;
const EPS0: f64 = 8.854_187_812_8e-12;
const SPHERE_TM11_X: f64 = 2.743_707_269_992_269;

fn call(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("command `{name}` failed: {err}"))
}

fn exact_elastic_box_modes(lx: f64, ly: f64, lz: f64, e_pa: f64, nu: f64, rho: f64, count: usize) -> Vec<f64> {
    let mu = e_pa / (2.0 * (1.0 + nu));
    let lam = e_pa * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let c_l = ((lam + 2.0 * mu) / rho).sqrt();
    let c_t = (mu / rho).sqrt();
    let mut freqs = Vec::new();
    for nx in 0..=6usize {
        for ny in 0..=6usize {
            for nz in 0..=6usize {
                let active = usize::from(nx > 0) + usize::from(ny > 0) + usize::from(nz > 0);
                if active == 0 {
                    continue;
                }
                let k_over_pi = ((nx as f64 / lx).powi(2) + (ny as f64 / ly).powi(2) + (nz as f64 / lz).powi(2)).sqrt();
                freqs.push(0.5 * c_l * k_over_pi);
                for _ in 0..(active - 1) {
                    freqs.push(0.5 * c_t * k_over_pi);
                }
            }
        }
    }
    freqs.sort_by(f64::total_cmp);
    freqs.truncate(count);
    freqs
}

fn assert_exploratory_with_estimate(e: &Engine, physics: &str, expected_method: Option<&str>) {
    let (res, _) = e.result(physics).unwrap_or_else(|| panic!("missing result for {physics}"));
    let eb = res.error_budget.as_ref().expect("error_budget must be populated unconditionally");
    let sp = eb.spatial_discretization.as_ref().expect("spatial_discretization must be populated unconditionally");
    assert!(!sp.is_epistemic_bound, "unconditional estimate must not claim epistemic bound");
    assert!(sp.rel_bound.is_finite() && sp.rel_bound > 0.0, "bad rel_bound: {sp:?}");
    assert!(
        !sp.method.contains("indicator") && !sp.method.contains("residual"),
        "unconditional method '{}' must not upgrade ValidationTier",
        sp.method
    );
    if let Some(m) = expected_method {
        assert_eq!(sp.method, m, "unexpected error estimate method: {sp:?}");
    }
    let val = e.validated(physics);
    assert_eq!(val.state, Validation::Exploratory, "{physics} should remain exploratory: {val:?}");
    assert_eq!(val.tier, ValidationTier::Exploratory, "{physics} tier should remain exploratory: {val:?}");
}

#[test]
fn order_auto_smooth_3d_elastic_eigenfrequency_meets_target() {
    let (lx, ly, lz) = (1.0e-6, 0.85e-6, 0.70e-6);
    let (e_pa, nu, rho) = (169.0e9, 0.28, 2329.0);
    let target = 2.0e-4;

    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "auto_elastic", "dim": 3 }));
    call(&mut e, "add_box", json!({ "name": "box", "min": [0.0, 0.0, 0.0], "max": [lx, ly, lz] }));
    call(&mut e, "add_overlay", json!({ "regions": [{ "name": "solid", "input": "box" }] }));
    call(&mut e, "set_mesh", json!({ "h": 0.28e-6 }));
    let rep = call(
        &mut e,
        "add_physics",
        json!({
            "physics": "sms",
            "study": "eigenfrequency",
            "order": "auto",
            "target_error": target,
            "study_params": { "n_modes": 6, "f_search": 0.0 }
        }),
    );
    assert_eq!(rep["order"], json!("auto"));
    assert_eq!(rep["target_error"], json!(target));
    call(
        &mut e,
        "set_material",
        json!({ "physics": "sms", "region": "solid", "material": { "E": e_pa, "nu": nu, "rho": rho } }),
    );
    for face in [
        "outer & plane(x = 0)".to_string(),
        format!("outer & plane(x = {lx:e})"),
        "outer & plane(y = 0)".to_string(),
        format!("outer & plane(y = {ly:e})"),
        "outer & plane(z = 0)".to_string(),
        format!("outer & plane(z = {lz:e})"),
    ] {
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "sms", "on": face, "kind": "symmetry", "params": { "parity": "even" } }),
        );
    }
    call(&mut e, "mesh_build", json!({}));
    call(&mut e, "solve_run", json!({}));

    let (res, _) = e.result("sms").unwrap();
    assert!(res.order >= 3, "expected auto to pick hp order >= 3, got {}", res.order);
    let mut freqs: Vec<f64> =
        res.solutions.iter().filter_map(|s| s.value.or_else(|| s.eigenvalue.map(|ev| ev[0]))).collect();
    freqs.sort_by(f64::total_cmp);
    let exact = exact_elastic_box_modes(lx, ly, lz, e_pa, nu, rho, 6);
    let max_err = freqs.iter().zip(&exact).map(|(c, r)| (c - r).abs() / r.abs()).fold(0.0_f64, f64::max);
    eprintln!(
        "auto_elastic: chosen p={}, max_rel_err={max_err:.3e}, est={:?}",
        res.order,
        res.error_budget.as_ref().and_then(|b| b.spatial_discretization.as_ref())
    );
    assert!(max_err <= target, "auto elastic error {max_err:.3e} > target {target:.3e}");
    assert_exploratory_with_estimate(&e, "sms", None);
    assert!(res.log.iter().any(|l| l.starts_with("auto_order:")), "missing auto_order trace log: {:?}", res.log);
}

#[test]
fn order_auto_smooth_static_electrostatic_and_cavity_meet_target() {
    // 1. sms::static uniaxial tension (exact at p >= 2 -> early stop at p = 3).
    let (lx, ly, lz): (f64, f64, f64) = (1.0e-6, 0.5e-6, 0.5e-6);
    let (e_pa, nu, rho, sigma0): (f64, f64, f64, f64) = (169.0e9, 0.28, 2329.0, 1.0e7);
    let umax_ex = (sigma0 / e_pa) * (lx * lx + (nu * ly).powi(2) + (nu * lz).powi(2)).sqrt();
    let mut e_stat = Engine::new();
    call(&mut e_stat, "project_new", json!({ "title": "auto_static", "dim": 3 }));
    call(&mut e_stat, "add_box", json!({ "name": "box", "min": [0.0, 0.0, 0.0], "max": [lx, ly, lz] }));
    call(&mut e_stat, "add_overlay", json!({ "regions": [{ "name": "solid", "input": "box" }] }));
    call(&mut e_stat, "set_mesh", json!({ "h": 0.4e-6 }));
    call(
        &mut e_stat,
        "add_physics",
        json!({ "physics": "sms", "study": "static", "order": "auto", "target_error": 1e-4 }),
    );
    call(
        &mut e_stat,
        "set_material",
        json!({ "physics": "sms", "region": "solid", "material": { "E": e_pa, "nu": nu, "rho": rho } }),
    );
    for face in ["outer & plane(x = 0)", "outer & plane(y = 0)", "outer & plane(z = 0)"] {
        call(
            &mut e_stat,
            "add_condition",
            json!({ "physics": "sms", "on": face, "kind": "symmetry", "params": { "parity": "even" } }),
        );
    }
    call(
        &mut e_stat,
        "add_condition",
        json!({ "physics": "sms", "on": format!("outer & plane(x = {lx:e})"), "kind": "load", "params": { "traction": [sigma0, 0.0, 0.0] } }),
    );
    call(&mut e_stat, "mesh_build", json!({}));
    call(&mut e_stat, "solve_run", json!({}));
    let r_stat = e_stat.result("sms").unwrap().0;
    let err_u = (r_stat.scalar("max |u| (m)").unwrap() - umax_ex).abs() / umax_ex;
    assert_eq!(r_stat.order, 3, "linear static field should early-stop at p=3");
    assert!(err_u < 1e-9, "static u error {err_u:.3e}");
    assert_exploratory_with_estimate(&e_stat, "sms", Some("hp_auto_two_order_comparison"));

    // 2. dfs::electrostatic curved spherical capacitor.
    let (r_a, r_b, eps_r) = (0.01_f64, 0.025_f64, 3.9_f64);
    let c_exact = 0.125 * 4.0 * PI * EPS0 * eps_r * r_a * r_b / (r_b - r_a);
    let mut e_dfs = Engine::new();
    call(&mut e_dfs, "project_new", json!({ "title": "auto_electro", "dim": 3 }));
    call(&mut e_dfs, "add_box", json!({ "name": "oct_box", "min": [0.0, 0.0, 0.0], "max": [0.03, 0.03, 0.03] }));
    call(&mut e_dfs, "add_sphere", json!({ "name": "outer_sph", "center": [0.0, 0.0, 0.0], "r": r_b }));
    call(&mut e_dfs, "add_sphere", json!({ "name": "inner_sph", "center": [0.0, 0.0, 0.0], "r": r_a }));
    call(&mut e_dfs, "add_difference", json!({ "name": "shell", "a": "outer_sph", "b": ["inner_sph"] }));
    call(&mut e_dfs, "add_intersect", json!({ "name": "shell_oct", "ids": ["shell", "oct_box"] }));
    call(&mut e_dfs, "add_overlay", json!({ "regions": [{ "name": "diel", "input": "shell_oct" }] }));
    call(&mut e_dfs, "set_mesh", json!({ "h": 0.008, "curved": true }));
    call(
        &mut e_dfs,
        "add_physics",
        json!({ "physics": "dfs", "study": "electrostatic", "order": "auto", "target_error": 5e-4 }),
    );
    call(&mut e_dfs, "set_material", json!({ "physics": "dfs", "region": "diel", "material": { "eps_r": eps_r } }));
    call(
        &mut e_dfs,
        "add_condition",
        json!({
            "physics": "dfs",
            "on": "outer & kind(sphere) & in_box([0, 0, 0], [0.015, 0.015, 0.015], within)",
            "kind": "terminal",
            "params": { "name": "inner" }
        }),
    );
    call(
        &mut e_dfs,
        "add_condition",
        json!({
            "physics": "dfs",
            "on": "outer & kind(sphere) & !in_box([0, 0, 0], [0.015, 0.015, 0.015], within)",
            "kind": "ground",
            "params": {}
        }),
    );
    call(&mut e_dfs, "mesh_build", json!({}));
    call(&mut e_dfs, "solve_run", json!({}));
    let r_dfs = e_dfs.result("dfs").unwrap().0;
    let c_num = CapacitanceMatrixData::of(r_dfs).expect("cap matrix").maxwell_matrix_f[0][0];
    let err_c = (c_num - c_exact).abs() / c_exact;
    eprintln!("auto_electro: chosen p={}, err_c={err_c:.3e}", r_dfs.order);
    assert!(r_dfs.order >= 3);
    assert!(err_c <= 5e-4, "auto electro error {err_c:.3e} > 5e-4");
    assert_exploratory_with_estimate(&e_dfs, "dfs", None);

    // 3. ems::cavity curved PEC sphere TM11.
    let r_sph = 0.025_f64;
    let f_tm11 = C0 * SPHERE_TM11_X / (2.0 * PI * r_sph);
    let mut e_ems = Engine::new();
    call(&mut e_ems, "project_new", json!({ "title": "auto_sphere", "dim": 3 }));
    call(&mut e_ems, "add_sphere", json!({ "name": "cavity", "center": [0.0, 0.0, 0.0], "r": r_sph }));
    call(&mut e_ems, "add_overlay", json!({ "regions": [{ "name": "air", "input": "cavity" }] }));
    call(&mut e_ems, "set_mesh", json!({ "h": 0.011, "curved": true }));
    call(
        &mut e_ems,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "cavity",
            "order": "auto",
            "target_error": 1e-4,
            "study_params": { "f_search": 0.9 * f_tm11, "n_modes": 4 }
        }),
    );
    call(
        &mut e_ems,
        "set_material",
        json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0, "mu_r": 1.0 } }),
    );
    call(&mut e_ems, "mesh_build", json!({}));
    call(&mut e_ems, "solve_run", json!({}));
    let r_ems = e_ems.result("ems").unwrap().0;
    let mut freqs: Vec<f64> =
        r_ems.solutions.iter().filter_map(|s| s.value.or_else(|| s.eigenvalue.map(|ev| ev[0]))).collect();
    freqs.sort_by(f64::total_cmp);
    let err_f = freqs.iter().take(3).map(|f| (f - f_tm11).abs() / f_tm11).fold(0.0_f64, f64::max);
    eprintln!("auto_sphere: chosen p={}, err_f={err_f:.3e}", r_ems.order);
    assert!(r_ems.order >= 3);
    assert!(err_f <= 1e-4, "auto sphere error {err_f:.3e} > 1e-4");
    assert_exploratory_with_estimate(&e_ems, "ems", None);
}

#[test]
fn order_auto_swept_dielectric_block_triggers_edge_grading() {
    let k0_ref = 1.4672957_f64;
    let f_ref = C0 * k0_ref / (2.0 * PI);
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "auto_diel_block_swept", "dim": 2 }));
    call(&mut e, "add_rect", json!({ "name": "outer_rect", "min": [-1.0, -1.0], "max": [1.0, 1.0] }));
    call(&mut e, "add_rect", json!({ "name": "diel_rect", "min": [-0.5, -0.5], "max": [0.5, 0.5] }));
    call(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "air", "input": "outer_rect" }, { "name": "dielectric", "input": "diel_rect" }] }),
    );
    call(
        &mut e,
        "set_mesh",
        json!({
            "h": 0.85,
            "sweep_axis": "Z",
            "sweep": [
                { "thickness": 0.5, "n": 2, "fill": "air" },
                { "thickness": 1.0, "n": 3 },
                { "thickness": 0.5, "n": 2, "fill": "air" }
            ]
        }),
    );
    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "cavity",
            "order": "auto",
            "target_error": 1e-3,
            "study_params": { "f_search": 0.9 * f_ref, "n_modes": 4 }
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
        json!({ "physics": "ems", "region": "dielectric", "material": { "eps_r": 12.1, "mu_r": 1.0 } }),
    );
    call(&mut e, "mesh_build", json!({}));
    call(&mut e, "solve_run", json!({}));

    let (res, _) = e.result("ems").unwrap();
    let mut freqs: Vec<f64> =
        res.solutions.iter().filter_map(|s| s.value.or_else(|| s.eigenvalue.map(|ev| ev[0]))).collect();
    freqs.sort_by(f64::total_cmp);
    let k0_err = (2.0 * PI * freqs[0] / C0 - k0_ref).abs() / k0_ref;
    eprintln!("auto_diel_block_swept: p={}, k0_err={k0_err:.3e}, log={:?}", res.order, res.log);
    assert!(
        res.log.iter().any(|l| l.contains("edge_grading=true")),
        "expected singularity branch to enable edge_grading=true, log={:?}",
        res.log
    );
    assert!(k0_err <= 1e-3, "swept dielectric block error {k0_err:.3e} > 1e-3");
    assert_exploratory_with_estimate(&e, "ems", None);
}

#[test]
fn unconditional_error_budget_on_manual_orders_and_2d_keeps_exploratory() {
    // Manual orders 2, 3, 4 on 3D sms::eigenfrequency.
    for order in [2u8, 3u8, 4u8] {
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "title": format!("manual_p{order}"), "dim": 3 }));
        call(&mut e, "add_box", json!({ "name": "box", "min": [0.0, 0.0, 0.0], "max": [1.0e-6, 0.85e-6, 0.70e-6] }));
        call(&mut e, "add_overlay", json!({ "regions": [{ "name": "solid", "input": "box" }] }));
        call(&mut e, "set_mesh", json!({ "h": 0.45e-6 }));
        call(
            &mut e,
            "add_physics",
            json!({
                "physics": "sms",
                "study": "eigenfrequency",
                "order": order,
                "study_params": { "n_modes": 3, "f_search": 0.0 }
            }),
        );
        call(
            &mut e,
            "set_material",
            json!({ "physics": "sms", "region": "solid", "material": { "E": 169.0e9, "nu": 0.28, "rho": 2329.0 } }),
        );
        for face in ["outer & plane(x = 0)", "outer & plane(y = 0)", "outer & plane(z = 0)"] {
            call(
                &mut e,
                "add_condition",
                json!({ "physics": "sms", "on": face, "kind": "symmetry", "params": { "parity": "even" } }),
            );
        }
        call(&mut e, "mesh_build", json!({}));
        call(&mut e, "solve_run", json!({}));
        let expected = if order <= 2 { "apriori_mesh_order_estimate" } else { "hp_modal_tail_estimate" };
        assert_exploratory_with_estimate(&e, "sms", Some(expected));
    }

    // 2D electrostatic study (order 2).
    let mut e2 = Engine::new();
    call(&mut e2, "project_new", json!({ "title": "manual_2d", "dim": 2, "h": 2.5e-5 }));
    call(&mut e2, "add_rect", json!({ "name": "box", "min": [-1e-4, -1e-4], "max": [1e-4, 1e-4] }));
    call(&mut e2, "add_overlay", json!({ "regions": [{ "name": "vac", "input": "box" }] }));
    call(&mut e2, "add_physics", json!({ "physics": "dfs", "study": "electrostatic", "order": 2 }));
    call(&mut e2, "set_material", json!({ "physics": "dfs", "region": "vac", "material": { "eps_r": 1.0 } }));
    call(&mut e2, "add_condition", json!({ "physics": "dfs", "on": "outer & plane(z = -1e-4)", "kind": "ground" }));
    call(
        &mut e2,
        "add_condition",
        json!({ "physics": "dfs", "on": "outer & plane(z = 1e-4)", "kind": "terminal", "params": { "name": "top" } }),
    );
    call(&mut e2, "solve_run", json!({}));
    assert_exploratory_with_estimate(&e2, "dfs", Some("apriori_mesh_order_estimate"));
}

#[test]
fn invalid_order_and_target_error_rejected_and_set_study_preserves_order() {
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "validation", "dim": 3 }));

    for bad_order in [json!("fast"), json!(true), json!(2.5), json!(-1), json!(null)] {
        let err = e
            .call("add_physics", &json!({ "physics": "sms", "study": "static", "order": bad_order }))
            .expect_err("invalid order must fail");
        assert!(matches!(err, Error::Invalid(_)), "expected Error::Invalid for {bad_order}, got {err:?}");
    }

    for bad_tol in [json!(0.0), json!(-1e-4), json!("1e-4"), json!(false)] {
        let err = e
            .call(
                "add_physics",
                &json!({ "physics": "sms", "study": "static", "order": "auto", "target_error": bad_tol }),
            )
            .expect_err("invalid target_error must fail");
        assert!(matches!(err, Error::Invalid(_)), "expected Error::Invalid for {bad_tol}, got {err:?}");
    }

    let rep = call(&mut e, "add_physics", json!({ "physics": "sms", "study": "static", "order": 4 }));
    assert_eq!(rep["order"], json!(4));
    assert!(rep.get("target_error").is_none());

    // Omitting order in set_study preserves order=4, auto_order=false.
    call(
        &mut e,
        "set_study",
        json!({ "physics": "sms", "kind": "eigenfrequency", "params": { "n_modes": 3, "f_search": 0.0 } }),
    );
    assert_eq!(e.project().spec("sms").unwrap().order, 4);
    assert!(!e.project().spec("sms").unwrap().auto_order);

    // Setting order="auto" and target_error, then clearing target_error with null.
    call(
        &mut e,
        "set_study",
        json!({ "physics": "sms", "kind": "eigenfrequency", "order": "auto", "target_error": 5e-5 }),
    );
    assert!(e.project().spec("sms").unwrap().auto_order);
    assert_eq!(e.project().spec("sms").unwrap().order, 2);
    assert_eq!(e.project().spec("sms").unwrap().target_error, Some(5e-5));

    call(&mut e, "set_study", json!({ "physics": "sms", "kind": "eigenfrequency", "target_error": null }));
    assert!(e.project().spec("sms").unwrap().auto_order);
    assert_eq!(e.project().spec("sms").unwrap().target_error, None);

    // set_problem normalizes order="auto" -> order=2, auto_order=true.
    call(
        &mut e,
        "set_problem",
        json!({
            "physics": "sms",
            "problem": {
                "format": 1,
                "physics": "sms",
                "order": "auto",
                "target_error": 1e-4,
                "study": { "kind": "static" },
                "materials": {},
                "bcs": []
            }
        }),
    );
    assert!(e.project().spec("sms").unwrap().auto_order);
    assert_eq!(e.project().spec("sms").unwrap().order, 2);
    assert_eq!(e.project().spec("sms").unwrap().target_error, Some(1e-4));

    // Out-of-range integer order 0 is rejected as Invalid by envelope validation;
    // order 9 passes envelope validation (1..=9) and is rejected as Unsupported by Sms::validate_prepared on solve.
    let err0 = e
        .call(
            "set_problem",
            &json!({
                "physics": "sms",
                "problem": {
                    "format": 1,
                    "physics": "sms",
                    "order": 0,
                    "study": { "kind": "static" },
                    "materials": {},
                    "bcs": []
                }
            }),
        )
        .expect_err("order=0 must fail");
    assert!(matches!(err0, Error::Invalid(_)), "expected Error::Invalid for order=0, got {err0:?}");

    call(&mut e, "add_box", json!({ "name": "box", "min": [0.0, 0.0, 0.0], "max": [1.0, 1.0, 1.0] }));
    call(&mut e, "add_overlay", json!({ "regions": [{ "name": "solid", "input": "box" }] }));
    call(&mut e, "set_mesh", json!({ "h": 0.5 }));
    call(
        &mut e,
        "set_problem",
        json!({
            "physics": "sms",
            "problem": {
                "format": 1,
                "physics": "sms",
                "order": 9,
                "study": { "kind": "static" },
                "materials": { "solid": { "E": 1.0e11, "nu": 0.3, "rho": 2000.0 } },
                "bcs": [{ "on": "outer & plane(x = 0)", "kind": "fixed", "params": {} }]
            }
        }),
    );
    call(&mut e, "mesh_build", json!({}));
    let err9 = e.call("solve_run", &json!({})).expect_err("order=9 must fail on solve");
    assert!(matches!(err9, Error::Unsupported(_)), "expected Error::Unsupported for order=9, got {err9:?}");
}
