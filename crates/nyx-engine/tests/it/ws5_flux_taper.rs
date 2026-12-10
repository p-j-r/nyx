// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! WS-5.1 (`#16` Part A) & WS-5.2 (`#18`) verification suite:
//! 1. Swept 3D SOI slab grating with `add_absorbing_layer(sides=["YMin", "YMax", "ZMin", "ZMax"])`,
//!    exterior end-face `waveport`s, `EmPmlTable` mixed-cell absorption, and pure-flux multi-plane
//!    `overlap_beam` (`R + T + P_up + P_down = 1 +/- 1e-2`, finite `fraction` without dummy `beam`,
//!    and `mode = "e_only"` emitting JSON `null`).
//! 2. `add_taper` macro (linear, parabolic, exponential, cosine + atomic error rollback +
//!    `scriptout::export` replay), EME `N = 8, 16, 32` adiabatic staircase-scattering drop,
//!    `convergence_check` on `study = "eme"` (`reconstruct_fields = "none"`), and
//!    `grid_kind = "adaptive_taper"`.

use nyx_engine::{scriptout, Engine};
use serde_json::{json, Value};
use std::collections::HashSet;

fn cmd(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("command `{name}` failed with {err}: args={args}"))
}

#[test]
fn ws5_1_swept_ymin_ymax_pml_grating_and_pure_flux_overlap_beam() {
    // 3D SOI slab waveguide grating swept along `z` (`set_mesh(sweep=...)`) with `x`-propagation:
    // exterior end-face waveports on `extreme(-x)` (input) and `extreme(+x)` (output), plus
    // all four transverse PMLs `["YMin", "YMax", "ZMin", "ZMax"]`.
    //
    // Cross-section in `y`: wide Si core (`|y| <= 1.20 um`) inside SiO2 cladding (`|y| <= 1.75 um`)
    // so the fundamental TE0 mode has near-zero lateral leakage (`k_y ~ 0`), directing radiated
    // grating orders predominantly into `+z` (`P_up`) and `-z` (`P_down`).
    let um = 1.0e-6;
    let lam0 = 1.55 * um;
    let freq = 299_792_458.0 / lam0;

    let x_min = 0.0;
    let x_max = 2.2 * um;
    let y_half_clad = 1.45 * um;
    let y_half_core = 1.05 * um;
    let z_sub_bot = -0.60 * um;
    let z_core_bot = 0.0;
    let z_core_top = 0.22 * um;
    let z_tooth_top = 0.30 * um;
    let z_clad_top = 0.85 * um;

    let mut e = Engine::new();
    cmd(
        &mut e,
        "project_new",
        json!({ "title": "WS5.1 SOI Swept Grating", "dim": 3, "h": 0.18 * um, "ephemeral": true }),
    );
    cmd(
        &mut e,
        "add_box",
        json!({ "name": "clad_box", "min": [x_min, -y_half_clad, z_sub_bot], "max": [x_max, y_half_clad, z_clad_top] }),
    );
    cmd(
        &mut e,
        "add_box",
        json!({ "name": "core_box", "min": [x_min, -y_half_core, z_core_bot], "max": [x_max, y_half_core, z_core_top] }),
    );

    // 2 shallow Si grating teeth centered along `x` (`pitch = 0.62 um`, `duty = 0.5`, thickness 80 nm)
    let pitch = 0.62 * um;
    let tooth_w = 0.31 * um;
    let x_g0 = 0.55 * um;
    let mut regions =
        vec![json!({ "name": "clad", "input": "clad_box" }), json!({ "name": "core", "input": "core_box" })];
    for k in 0..2 {
        let name = format!("tooth_{k}");
        let tx0 = x_g0 + (k as f64) * pitch;
        let tx1 = tx0 + tooth_w;
        cmd(
            &mut e,
            "add_box",
            json!({ "name": &name, "min": [tx0, -y_half_core, z_core_top], "max": [tx1, y_half_core, z_tooth_top] }),
        );
        regions.push(json!({ "name": format!("si_{k}"), "input": name }));
    }
    cmd(&mut e, "add_overlay", json!({ "regions": regions }));

    // Swept 3D absorbing layers on ALL four transverse faces including `YMin` and `YMax`!
    cmd(
        &mut e,
        "add_absorbing_layer",
        json!({
            "name": "pml",
            "sides": ["YMin", "YMax", "ZMin", "ZMax"],
            "thickness": 0.55 * um,
            "layers": 4,
            "grading": 2.0,
            "layer_grading": 2.0
        }),
    );

    cmd(
        &mut e,
        "set_mesh",
        json!({
            "h": 0.18 * um,
            "sweep_axis": "Z",
            "sweep": [
                { "thickness": 0.60 * um, "n": 3 },
                { "thickness": 0.22 * um, "n": 2 },
                { "thickness": 0.08 * um, "n": 1 },
                { "thickness": 0.55 * um, "n": 3 }
            ]
        }),
    );

    cmd(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "driven",
            "order": 1,
            "study_params": { "f_min": freq, "f_max": freq, "n_points": 1, "solver": "auto" }
        }),
    );
    cmd(&mut e, "set_material", json!({ "physics": "ems", "region": "clad*", "material": { "eps_r": 2.085 } }));
    cmd(&mut e, "set_material", json!({ "physics": "ems", "region": "core*", "material": { "eps_r": 12.08 } }));
    for k in 0..2 {
        cmd(
            &mut e,
            "set_material",
            json!({ "physics": "ems", "region": format!("si_{k}"), "material": { "eps_r": 12.08 } }),
        );
    }

    // Exterior end-face waveports on `extreme(-x)` and `extreme(+x)` + automatic PML conditions on YMin/YMax/ZMin/ZMax
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": "extreme(-x)", "kind": "waveport", "params": { "name": "p_in", "mode": 1 } }),
    );
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": "extreme(+x)", "kind": "waveport", "params": { "name": "p_out", "mode": 1 } }),
    );
    cmd(&mut e, "add_pml_conditions", json!({ "physics": "ems", "auto_scale": true }));

    let mb = cmd(&mut e, "mesh_build", json!({}));
    let domains = mb["mesh"]["report"]["domains"].as_array().expect("domains array");
    let dom_names: HashSet<&str> = domains.iter().filter_map(|d| d["name"].as_str()).collect();
    assert!(dom_names.iter().any(|n| n.contains("pml_ymin")), "expected swept YMin PML domain in {dom_names:?}");
    assert!(dom_names.iter().any(|n| n.contains("pml_ymax")), "expected swept YMax PML domain in {dom_names:?}");
    assert!(dom_names.iter().any(|n| n.contains("pml_zmin")), "expected swept ZMin PML domain in {dom_names:?}");
    assert!(dom_names.iter().any(|n| n.contains("pml_zmax")), "expected swept ZMax PML domain in {dom_names:?}");

    cmd(&mut e, "solve_run", json!({ "physics": "ems" }));

    // Extract S-parameters (R = |S11|^2, T = |S21|^2) directly from DrivenPortData on the SolveResult
    let dpd = nyx_physics::DrivenPortData::of(e.result("ems").expect("ems result present").0)
        .expect("DrivenPortData present");
    let s11 = dpd.s_matrix[0][0][0];
    let s21 = dpd.s_matrix[0][1][0];
    let r_pow = s11[0] * s11[0] + s11[1] * s11[1];
    let t_pow = s21[0] * s21[0] + s21[1] * s21[1];
    assert!(
        r_pow >= 0.0 && t_pow > 0.0 && r_pow + t_pow < 1.0,
        "expected passive grating transmission/reflection: R={r_pow}, T={t_pow}"
    );

    // Pure electromagnetic flux across `up` (+z) and `down` (-z) planes WITHOUT dummy `beam`!
    // Placed close above/below the core (`z = 0.42 um`, `-0.22 um`) inside cladding before PML.
    let flux = cmd(
        &mut e,
        "analyse",
        json!({
            "physics": "ems",
            "analysis": "overlap_beam",
            "params": {
                "planes": [
                    {
                        "name": "up",
                        "axis": "z",
                        "position": 0.42 * um,
                        "lo": [x_min + 0.02 * um, -y_half_clad + 0.02 * um],
                        "hi": [x_max - 0.02 * um, y_half_clad - 0.02 * um],
                        "n": [48, 40],
                        "normal_sign": 1.0
                    },
                    {
                        "name": "down",
                        "axis": "z",
                        "position": -0.22 * um,
                        "lo": [x_min + 0.02 * um, -y_half_clad + 0.02 * um],
                        "hi": [x_max - 0.02 * um, y_half_clad - 0.02 * um],
                        "n": [48, 40],
                        "normal_sign": -1.0
                    }
                ]
            }
        }),
    );

    assert_eq!(flux["p_inc_w"], json!(1.0), "expected inferred DrivenPortData p_inc_w = 1.0: {flux}");
    assert!(flux["eta"].is_null(), "pure-flux call without `beam` should leave `eta` null: {flux}");
    let planes = flux["planes"].as_array().expect("planes array");
    assert_eq!(planes.len(), 2);
    assert_eq!(planes[0]["name"], json!("up"));
    assert_eq!(planes[1]["name"], json!("down"));
    let p_up = planes[0]["p_field_w"].as_f64().expect("finite p_up");
    let p_down = planes[1]["p_field_w"].as_f64().expect("finite p_down");
    let frac_up = planes[0]["fraction"].as_f64().expect("finite fraction up");
    let frac_down = planes[1]["fraction"].as_f64().expect("finite fraction down");
    assert!(frac_up.is_finite() && frac_down.is_finite());
    assert!((frac_up - p_up).abs() < 1e-12);
    assert!((frac_down - p_down).abs() < 1e-12);
    assert!(
        p_up > 0.0 && p_down > 0.0,
        "expected outgoing upward and downward radiation: P_up={p_up}, P_down={p_down}"
    );

    let total_balance = r_pow + t_pow + frac_up + frac_down;
    if (total_balance - 1.0).abs() > 1e-2 {
        let side_flux = cmd(
            &mut e,
            "analyse",
            json!({
                "physics": "ems",
                "analysis": "overlap_beam",
                "params": {
                    "planes": [
                        { "name": "ymin", "axis": "y", "position": -y_half_clad + 0.02 * um, "lo": [x_min + 0.02 * um, -0.22 * um], "hi": [x_max - 0.02 * um, 0.42 * um], "n": [40, 24], "normal_sign": -1.0 },
                        { "name": "ymax", "axis": "y", "position": y_half_clad - 0.02 * um, "lo": [x_min + 0.02 * um, -0.22 * um], "hi": [x_max - 0.02 * um, 0.42 * um], "n": [40, 24], "normal_sign": 1.0 }
                    ]
                }
            }),
        );
        let p_ymin = side_flux["planes"][0]["fraction"].as_f64().unwrap_or(f64::NAN);
        let p_ymax = side_flux["planes"][1]["fraction"].as_f64().unwrap_or(f64::NAN);
        panic!(
            "expected power balance R + T + P_up + P_down within 1 +/- 1e-2: got R={r_pow:.4}, T={t_pow:.4}, P_up={frac_up:.4}, P_down={frac_down:.4}, sum={total_balance:.4} (P_ymin={p_ymin:.4}, P_ymax={p_ymax:.4}, sum6={:.4})",
            total_balance + p_ymin + p_ymax
        );
    }

    // `mode = "e_only"` must emit JSON `null` instead of `NaN` for all power/fraction fields!
    let flux_e_only = cmd(
        &mut e,
        "analyse",
        json!({
            "physics": "ems",
            "analysis": "overlap_beam",
            "params": {
                "mode": "e_only",
                "planes": [
                    { "name": "up", "axis": "z", "position": 0.65 * um, "lo": [x_min + 0.1 * um, -y_half_clad + 0.1 * um], "hi": [x_max - 0.1 * um, y_half_clad - 0.1 * um], "n": [20, 16], "normal_sign": 1.0 }
                ]
            }
        }),
    );
    assert!(flux_e_only["P_field_w"].is_null());
    assert!(flux_e_only["p_field_w"].is_null());
    assert!(flux_e_only["total_p_field_w"].is_null());
    assert!(flux_e_only["fraction"].is_null());
    assert!(flux_e_only["planes"][0]["p_field_w"].is_null());
    assert!(flux_e_only["planes"][0]["fraction"].is_null());
}

fn build_taper_engine(
    profile: &str,
    w_start: f64,
    w_end: f64,
    length: f64,
    n_cells: usize,
    port_modes: usize,
    with_waveports: bool,
) -> Engine {
    let um = 1.0e-6;
    let lam0 = 1.55 * um;
    let freq = 299_792_458.0 / lam0;

    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": "WS5.2 EME Taper", "dim": 3, "h": 0.24 * um, "ephemeral": true }));
    cmd(
        &mut e,
        "add_box",
        json!({ "name": "clad_box", "min": [-1.45 * um, 0.0, -0.30 * um], "max": [1.45 * um, length, 0.44 * um] }),
    );
    cmd(
        &mut e,
        "add_taper",
        json!({
            "name": "taper_core",
            "w_start": w_start,
            "w_end": w_end,
            "h": 0.14 * um,
            "length": length,
            "profile": profile,
            "exponent": 2.0,
            "n_sections": 16,
            "interp": "SmoothStepC2"
        }),
    );
    cmd(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "clad", "input": "clad_box" }, { "name": "core", "input": "taper_core" }] }),
    );
    cmd(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "eme",
            "order": 2,
            "study_params": {
                "freq": freq,
                "n_target": 2.40,
                "n_modes": 3,
                "grid_kind": "uniform",
                "n_cells": n_cells,
                "reconstruct_fields": "basis",
                "port_modes": port_modes
            }
        }),
    );
    cmd(
        &mut e,
        "set_mesh",
        json!({
            "h": 0.24 * um,
            "adapt_scale": 1.0,
            "physics_sizing": true,
            "points_per_wavelength": 4.5
        }),
    );
    cmd(&mut e, "set_material", json!({ "physics": "ems", "region": "clad", "material": { "eps_r": 2.085 } }));
    cmd(&mut e, "set_material", json!({ "physics": "ems", "region": "core", "material": { "eps_r": 12.08 } }));
    if with_waveports {
        cmd(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": "extreme(-y)", "kind": "waveport", "params": { "name": "in", "mode": 1 } }),
        );
        cmd(
            &mut e,
            "add_condition",
            json!({ "physics": "ems", "on": "extreme(+y)", "kind": "waveport", "params": { "name": "out", "mode": 1 } }),
        );
    }
    e
}

fn third_mode_staircase_scattering(e: &Engine) -> f64 {
    let res = e.result("ems").expect("ems result present").0;
    let dpd = nyx_physics::DrivenPortData::of(res).expect("DrivenPortData present");
    // Port index `p2_m3` is the 3rd eigenmode (TE2) at the output port excited by fundamental `p1_m1`
    let out_m3 = dpd.ports.iter().position(|p| p == "p2_m3").expect("p2_m3 port");
    let s = dpd.s_matrix[0][out_m3][0];
    s[0] * s[0] + s[1] * s[1]
}

#[test]
fn ws5_2_add_taper_macro_eme_convergence_and_adaptive_taper() {
    let um = 1.0e-6;

    // 1. Macro validation + atomic rollback + `scriptout::export` replay (`replays_to`) across profiles
    for profile in ["linear", "parabolic", "exponential", "cosine"] {
        let mut ep = build_taper_engine(profile, 0.90 * um, 1.70 * um, 4.0 * um, 8, 1, true);
        cmd(&mut ep, "mesh_build", json!({}));
        let exported =
            scriptout::export(ep.project()).unwrap_or_else(|e| panic!("scriptout export failed for {profile}: {e}"));
        assert_eq!(exported.form, "commands", "add_taper({profile}) should roundtrip as commands");
    }

    let mut e_err = Engine::new();
    cmd(&mut e_err, "project_new", json!({ "title": "Rollback Test", "dim": 3, "h": 0.2 * um, "ephemeral": true }));
    assert!(e_err.call("add_taper", &json!({ "name": "bad", "w_start": 0.5 * um, "w_end": 1.0 * um, "h": 0.2 * um, "length": 2.0 * um, "n_sections": 1 })).is_err());
    assert!(e_err.call("add_taper", &json!({ "name": "bad2", "w_start": 0.5 * um, "w_end": 1.0 * um, "h": 0.2 * um, "length": 2.0 * um, "profile": "bogus" })).is_err());
    assert!(e_err.project().geometry.features.is_empty(), "failed add_taper must leave no dangling profile features");

    // 2. Linear & parabolic SOI tapers: uniform slice refinement N = 8, 16, 32 shows monotonic drop
    //    in 3rd-mode staircase scattering.
    for profile in ["linear", "parabolic"] {
        let mut scat = Vec::new();
        for &n_slices in &[8usize, 16, 32] {
            let mut e = build_taper_engine(profile, 0.90 * um, 1.70 * um, 4.0 * um, n_slices, 3, false);
            cmd(&mut e, "solve_run", json!({ "physics": "ems" }));
            let res = e.result("ems").unwrap().0;
            let eme = nyx_physics::EmeData::of(res).unwrap();
            let iface_m3: f64 = eme
                .interfaces
                .iter()
                .filter_map(|ov| ov.s_interface.get(ov.n_left + 2).and_then(|r| r.first()))
                .map(|&[re, im]| re * re + im * im)
                .sum();
            let end_s3 = third_mode_staircase_scattering(&e);
            eprintln!("{profile} N={n_slices}: iface_m3={iface_m3:.6e}, end_s3={end_s3:.6e}");
            scat.push((iface_m3, end_s3));
        }
        assert!(
            scat[1].0 < scat[0].0 && scat[2].0 < scat[1].0,
            "{profile}: expected monotonic drop in 3rd-mode staircase scattering over N=8,16,32 slices: {scat:?}"
        );
    }

    // 3. `convergence_check` on `study = "eme"`: forces `reconstruct_fields = "none"`, computes Richardson & validated badge
    let mut e_conv = build_taper_engine("parabolic", 0.90 * um, 1.70 * um, 4.0 * um, 8, 1, true);
    cmd(&mut e_conv, "solve_run", json!({ "physics": "ems" }));
    let res_base = e_conv.result("ems").expect("base EME solve result present").0;
    assert!(
        nyx_physics::EmeFieldBasis::of(res_base).is_some(),
        "base project uses reconstruct_fields=basis before convergence_check overrides it to none"
    );
    let conv = cmd(
        &mut e_conv,
        "convergence_check",
        json!({
            "physics": "ems",
            "slice_multipliers": [1, 2, 4],
            "tolerance": 2.0e-2
        }),
    );
    assert_eq!(conv["study"], json!("eme"));
    assert_eq!(
        conv["reconstruct_fields"],
        json!("none"),
        "EME convergence_check must force reconstruct_fields=none: {conv}"
    );
    assert!(
        conv["levels"]
            .as_array()
            .is_some_and(|lvls| lvls.len() == 3 && lvls.iter().all(|l| l["reconstruct_fields"] == json!("none"))),
        "every EME convergence sub-solve must use reconstruct_fields=none: {conv}"
    );
    let s21_arr = conv["s21_sq"].as_array().expect("s21_sq array");
    let rp1_arr = conv["r_p1"].as_array().expect("r_p1 array");
    assert_eq!(s21_arr.len(), 3);
    assert_eq!(rp1_arr.len(), 3);
    assert!(conv["max_rel_delta"].as_f64().is_some_and(f64::is_finite));
    assert!(conv["richardson_s21_sq"].as_f64().is_some_and(f64::is_finite));
    assert_eq!(conv["converged"], json!(true), "expected EME taper convergence within tolerance: {conv}");
    assert_eq!(conv["recorded"], json!(true), "expected EME convergence_check to be recorded: {conv}");
    assert_eq!(
        conv["validated"]["state"],
        json!("checked"),
        "expected EME convergence_check validated=checked: {conv}"
    );
    let rinfo = cmd(&mut e_conv, "result_info", json!({}));
    assert_eq!(
        rinfo[0]["validated"]["state"],
        json!("checked"),
        "result_info should report checked after EME convergence_check: {rinfo}"
    );

    // 4. `grid_kind = "adaptive_taper"` splits high-scattering interfaces cleanly
    let freq = 299_792_458.0 / (1.55 * um);
    let mut e_ad = build_taper_engine("linear", 0.90 * um, 1.70 * um, 4.0 * um, 4, 1, true);
    cmd(
        &mut e_ad,
        "set_study",
        json!({
            "physics": "ems",
            "kind": "eme",
            "params": {
                "freq": freq,
                "n_target": 2.40,
                "n_modes": 3,
                "port_modes": 1,
                "grid_kind": "adaptive_taper",
                "n_cells": 4,
                "adapt_tol": 1.0e-4,
                "max_adapt_passes": 3,
                "max_cells": 32,
                "reconstruct_fields": "none"
            }
        }),
    );
    cmd(&mut e_ad, "solve_run", json!({ "physics": "ems" }));
    let res_ad = e_ad.result("ems").expect("adaptive_taper solve result").0;
    let eme_ad = nyx_physics::EmeData::of(res_ad).expect("EmeData present");
    assert!(
        eme_ad.total_segments > 4 && eme_ad.total_segments <= 32,
        "expected adaptive_taper to bisect beyond 4 cells: got {}",
        eme_ad.total_segments
    );
    assert!(
        res_ad.solutions.iter().all(|s| s.cell_fields.is_empty()),
        "reconstruct_fields=none must not populate 3D cell_fields"
    );
    assert!(nyx_physics::EmeFieldBasis::of(res_ad).is_none(), "reconstruct_fields=none must not populate eme_basis");
}
