// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Integration tests for PR D (`WS-4.1`, `WS-4.2`, `WS-4.3`, `WS-4.4`):
//! * `WS-4.1`: Backward SBS 3-branch routing (uncoupled flip-Ey, coupled reciprocal transpose
//!   `P(+beta)^T = P(-beta)` with 0 extra eigensolves & tilted sapphire + 4-sided PML, and
//!   nonreciprocal/Bloch read-only `-n_target` solve with modal field overlap matching).
//! * `WS-4.2`: `q_leak` PML dissipation normalization (`damping="auto"` within 5% of `"off"`),
//!   closed-box `q_leak == None`, and tightened noise guard behavior.
//! * `WS-4.3`: `FieldFrame::scalar()` emissions on 2D/3D `sms` PML studies, non-PML `u_max`/`x_cm`,
//!   `core_domains` + `m_eff_normalization` + `interface_boundaries` + `layer_fraction`, and zero
//!   phantom keys in `commands.rs` `optomechanics:` docs.
//! * `WS-4.4`: Sapphire/Si/LiNbO3 Bunge Z-X-Z cut tables, `crystal_euler`, `set_material` &
//!   `evaluate_material` (`cut`/`guide_along`), and `project_script` export.

use nyx_analysis::{BackwardScatteringRoute, OptomechanicsDomainMat, OptomechanicsOptions};
use nyx_engine::Engine;
use nyx_physics::{FieldFrame, SolveResult};
use serde_json::{json, Value};
use std::f64::consts::PI;

const C0: f64 = 299_792_458.0;

fn ok(e: &mut Engine, cmd: &str, args: Value) -> Value {
    e.call(cmd, &args).unwrap_or_else(|err| panic!("{cmd}: {err}\nargs: {args}"))
}

fn eval_mat_at(eng: &Engine, name: &str, euler: [f64; 3], wl_m: f64) -> [[f64; 3]; 3] {
    let lib = eng.library().expect("material library");
    let spec = lib.get(name).unwrap_or_else(|| panic!("missing material {name}"));
    let m3 =
        spec.optical_permittivity(wl_m, Some(293.15), euler).unwrap_or_else(|e| panic!("eval optical {name}: {e}"));
    [
        [m3[0][0].re, m3[0][1].re, m3[0][2].re],
        [m3[1][0].re, m3[1][1].re, m3[1][2].re],
        [m3[2][0].re, m3[2][1].re, m3[2][2].re],
    ]
}

fn scalar_val(res: &SolveResult, name: &str) -> Option<f64> {
    res.scalar(name)
}

fn find_coupled_mode(eng: &Engine, base_params: Value, n_mech: usize) -> (usize, Value) {
    let mut best_idx = 0usize;
    let mut best_gb = -1.0_f64;
    let mut best_rep = Value::Null;
    for m in 1..=n_mech {
        let mut p = base_params.clone();
        p.as_object_mut().unwrap().insert("mechanical_mode".into(), json!(m));
        let rep = eng.analyse_with("optomechanics", "ems", &p).expect("optomechanics");
        let f_m = rep["mechanical_freq_hz"].as_f64().unwrap_or(0.0);
        let gb = rep["sbs_gain_w_inv_m_inv"].as_f64().unwrap_or(-1.0);
        if f_m > 1.0e9 && gb > best_gb {
            best_gb = gb;
            best_idx = m;
            best_rep = rep;
        }
    }
    assert!(best_gb > 0.0, "expected coupled BSBS mechanical mode with G_B > 0");
    (best_idx, best_rep)
}

#[test]
fn ws41_coupled_reciprocal_tilted_sapphire_pml_transpose_matches_stashed_bwd() {
    let freq = C0 / 1.55e-6;
    let k0 = 2.0 * PI / 1.55e-6;
    let mut e = Engine::new();

    ok(&mut e, "project_new", json!({ "title": "tilted-sapphire-pml-bsbs", "dim": 2, "h": 0.16e-6 }));
    ok(&mut e, "add_rect", json!({ "name": "clad", "min": [-1.4e-6, -1.1e-6], "max": [1.4e-6, 1.1e-6] }));
    ok(&mut e, "add_rect", json!({ "name": "sub", "min": [-1.4e-6, -1.1e-6], "max": [1.4e-6, 0.0] }));
    ok(&mut e, "add_rect", json!({ "name": "core", "min": [-0.225e-6, 0.0], "max": [0.225e-6, 0.22e-6] }));
    ok(
        &mut e,
        "add_overlay",
        json!({
            "name": "regions",
            "regions": [
                { "name": "Air", "input": "clad" },
                { "name": "Sapphire", "input": "sub" },
                { "name": "Si", "input": "core" }
            ]
        }),
    );
    ok(&mut e, "add_size", json!({ "sel": "region(Si)", "h": 0.075e-6 }));
    ok(&mut e, "add_absorbing_layer", json!({ "name": "pml", "thickness": 0.45e-6, "layers": 3.0 }));

    // Coupled optical modes on tilted r-plane sapphire [0, 57.6, 0] + 4-sided PML
    ok(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "modes",
            "order": 2,
            "study_params": { "freq": freq, "n_modes": 1, "n_target": 2.35 }
        }),
    );
    ok(&mut e, "set_material", json!({ "physics": "ems", "region": "Air*", "material": "air" }));
    ok(&mut e, "set_material", json!({ "physics": "ems", "region": "Si*", "material": "silicon" }));
    ok(
        &mut e,
        "set_material",
        json!({
            "physics": "ems",
            "region": "Sapphire*",
            "material": { "material": "sapphire", "cut": "r-plane", "guide_along": "c_proj" }
        }),
    );
    ok(&mut e, "add_pml_conditions", json!({ "physics": "ems", "auto_scale": true }));

    // Forward pump solve must populate exact backward transpose fields with residual <= 1e-8 (0 extra eigensolves)
    ok(&mut e, "solve_run", json!({ "physics": "ems" }));
    let res_fwd = e.result("ems").expect("ems result").0.clone();
    let n_eff_fwd = res_fwd.solutions[0].eigenvalue.expect("n_eff")[0];
    assert!(n_eff_fwd > 1.7 && n_eff_fwd < 3.4, "unexpected n_eff = {n_eff_fwd}");
    assert!(
        res_fwd.solutions[0].cell_fields.iter().any(|cf| cf.name == "Ex_bwd"),
        "expected Ex_bwd transpose cell field for coupled r-plane sapphire + PML"
    );
    let log_line = res_fwd
        .log
        .iter()
        .find(|l| l.contains("coupled reciprocal backward transpose solve"))
        .expect("expected coupled reciprocal backward transpose log entry");
    assert!(log_line.contains("(0 extra eigensolves)"), "expected 0 extra eigensolves in log: {log_line}");
    let res_str = log_line.rsplit("max residual = ").next().unwrap().split_whitespace().next().unwrap();
    let max_res: f64 = res_str.parse().expect("parse max transpose residual");
    assert!(max_res <= 1e-8, "transpose residual {max_res:e} exceeded 1e-8");
    ok(&mut e, "stash_result", json!({ "physics": "ems", "name": "pump_fwd" }));

    // Explicit backward solve at -n_target for machine-precision ground-truth comparison
    ok(
        &mut e,
        "set_study",
        json!({ "physics": "ems", "kind": "modes", "params": { "freq": freq, "n_modes": 1, "n_target": -2.35 } }),
    );
    ok(&mut e, "solve_run", json!({ "physics": "ems" }));
    let res_bwd = e.result("ems").unwrap().0.clone();
    let ev_fwd = res_fwd.solutions[0].eigenvalue.unwrap();
    let ev_bwd = res_bwd.solutions[0].eigenvalue.unwrap();
    let n_eff_bwd = ev_bwd[0];
    assert!((n_eff_bwd + n_eff_fwd).abs() / n_eff_fwd < 1e-10, "n_eff_bwd={n_eff_bwd} vs -n_eff_fwd={n_eff_fwd}");
    assert!((ev_fwd[1] + ev_bwd[1]).abs() < 1e-10, "Im(neff) mismatch: fwd={} bwd={}", ev_fwd[1], ev_bwd[1]);
    ok(&mut e, "stash_result", json!({ "physics": "ems", "name": "stokes_bwd" }));

    // Mechanical BSBS solve (Sapphire + Si, exclude Air*)
    let q_bsbs = 2.0 * k0 * n_eff_fwd;
    ok(
        &mut e,
        "add_physics",
        json!({
            "physics": "sms",
            "study": "modes",
            "order": 1,
            "study_params": { "n_modes": 6, "f_search": 14.0e9, "wavevector": q_bsbs, "damping": "off" }
        }),
    );
    ok(&mut e, "set_material", json!({ "physics": "sms", "region": "Si*", "material": "silicon" }));
    ok(
        &mut e,
        "set_material",
        json!({
            "physics": "sms",
            "region": "Sapphire*",
            "material": { "material": "sapphire", "cut": "r-plane", "guide_along": "c_proj" }
        }),
    );
    ok(
        &mut e,
        "set_mesh",
        json!({ "physics": "sms", "active_domains": ["Si*", "Sapphire*"], "exclude_domains": ["Air*"] }),
    );
    ok(&mut e, "add_pml_conditions", json!({ "physics": "sms", "auto_scale": true }));
    ok(&mut e, "solve_run", json!({ "physics": "sms" }));

    let (m_idx, rep_single) = find_coupled_mode(
        &e,
        json!({ "optical_slot": "pump_fwd", "optical_mode": 1, "scattering": "backward", "length_m": 1.0 }),
        6,
    );
    let rep_slot = e
        .analyse_with(
            "optomechanics",
            "ems",
            &json!({
                "optical_slot": "pump_fwd",
                "stokes_slot": "stokes_bwd",
                "optical_mode": 1,
                "stokes_mode": 1,
                "mechanical_mode": m_idx,
                "length_m": 1.0
            }),
        )
        .expect("optomechanics with stokes_slot");

    for key in ["g_pe_abs_hz", "g_mb_abs_hz", "g_0_abs_hz", "sbs_gain_w_inv_m_inv"] {
        let a = rep_single[key].as_f64().unwrap();
        let b = rep_slot[key].as_f64().unwrap();
        assert!(a > 0.0, "expected positive {key}, got {a}");
        let rel = (a - b).abs() / a.max(1e-30);
        assert!(rel < 1e-10, "WS-4.1 tilted sapphire + PML {key} rel diff {rel:e}: single={a:.12e} slot={b:.12e}");
    }
}

#[test]
fn ws41_uncoupled_reciprocal_pml_flip_ey_matches_stashed_bwd() {
    let freq = C0 / 1.55e-6;
    let k0 = 2.0 * PI / 1.55e-6;
    let mut e = Engine::new();

    ok(&mut e, "project_new", json!({ "title": "uncoupled-pml-bsbs", "dim": 2, "h": 0.16e-6 }));
    ok(&mut e, "add_rect", json!({ "name": "clad", "min": [-1.2e-6, -1.0e-6], "max": [1.2e-6, 1.0e-6] }));
    ok(&mut e, "add_rect", json!({ "name": "core", "min": [-0.225e-6, -0.11e-6], "max": [0.225e-6, 0.11e-6] }));
    ok(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "Air", "input": "clad" }, { "name": "Si", "input": "core" }] }),
    );
    ok(&mut e, "add_size", json!({ "sel": "region(Si)", "h": 0.075e-6 }));
    ok(&mut e, "add_absorbing_layer", json!({ "name": "pml", "thickness": 0.4e-6, "layers": 3.0 }));

    ok(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "modes",
            "order": 2,
            "study_params": { "freq": freq, "n_modes": 1, "n_target": 2.4 }
        }),
    );
    ok(&mut e, "set_material", json!({ "physics": "ems", "region": "Air*", "material": "air" }));
    ok(&mut e, "set_material", json!({ "physics": "ems", "region": "Si*", "material": "silicon" }));
    ok(&mut e, "add_pml_conditions", json!({ "physics": "ems", "auto_scale": true }));

    ok(&mut e, "solve_run", json!({ "physics": "ems" }));
    let res_fwd = e.result("ems").unwrap().0.clone();
    assert!(
        !res_fwd.solutions[0].cell_fields.iter().any(|cf| cf.name == "Ex_bwd"),
        "uncoupled isotropic waveguide with diagonal PML must use Branch 1 Flip Ey (no Ex_bwd)"
    );
    let n_eff_fwd = res_fwd.solutions[0].eigenvalue.unwrap()[0];
    ok(&mut e, "stash_result", json!({ "physics": "ems", "name": "pump_fwd" }));

    ok(
        &mut e,
        "set_study",
        json!({ "physics": "ems", "kind": "modes", "params": { "freq": freq, "n_modes": 1, "n_target": -2.4 } }),
    );
    ok(&mut e, "solve_run", json!({ "physics": "ems" }));
    ok(&mut e, "stash_result", json!({ "physics": "ems", "name": "stokes_bwd" }));

    let q_bsbs = 2.0 * k0 * n_eff_fwd;
    ok(
        &mut e,
        "add_physics",
        json!({
            "physics": "sms",
            "study": "modes",
            "order": 1,
            "study_params": { "n_modes": 6, "f_search": 14.0e9, "wavevector": q_bsbs, "damping": "off" }
        }),
    );
    ok(&mut e, "set_material", json!({ "physics": "sms", "region": "Si", "material": "silicon" }));
    ok(&mut e, "set_mesh", json!({ "physics": "sms", "active_domains": ["Si"], "exclude_domains": ["Air*"] }));
    ok(&mut e, "solve_run", json!({ "physics": "sms" }));

    let (m_idx, rep_single) = find_coupled_mode(
        &e,
        json!({ "optical_slot": "pump_fwd", "optical_mode": 1, "scattering": "backward", "length_m": 1.0 }),
        6,
    );
    let rep_slot = e
        .analyse_with(
            "optomechanics",
            "ems",
            &json!({
                "optical_slot": "pump_fwd",
                "stokes_slot": "stokes_bwd",
                "optical_mode": 1,
                "stokes_mode": 1,
                "mechanical_mode": m_idx,
                "length_m": 1.0
            }),
        )
        .expect("optomechanics slot");
    for key in ["g_pe_abs_hz", "g_mb_abs_hz", "g_0_abs_hz", "sbs_gain_w_inv_m_inv"] {
        let a = rep_single[key].as_f64().unwrap();
        let b = rep_slot[key].as_f64().unwrap();
        assert!((a - b).abs() / a.max(1e-30) < 1e-10, "Branch 1 {key}: single={a:e} slot={b:e}");
    }
}

#[test]
fn ws41_nonreciprocal_bloch_auto_solves_stokes_and_classify_routing() {
    // 1. End-to-end Branch 3 read-only solve via nonreciprocal Hall-biased graphene `sheet_2d`
    let freq = C0 / 1.55e-6;
    let k0 = 2.0 * PI / 1.55e-6;
    let mut e = Engine::new();
    ok(&mut e, "project_new", json!({ "title": "hall-sheet-bsbs", "dim": 2, "h": 0.14e-6 }));
    ok(&mut e, "add_rect", json!({ "name": "box", "min": [-0.9e-6, -0.7e-6], "max": [0.9e-6, 0.7e-6] }));
    ok(&mut e, "add_rect", json!({ "name": "core_bot", "min": [-0.225e-6, -0.11e-6], "max": [0.225e-6, 0.0] }));
    ok(&mut e, "add_rect", json!({ "name": "core_top", "min": [-0.225e-6, 0.0], "max": [0.225e-6, 0.11e-6] }));
    ok(
        &mut e,
        "add_overlay",
        json!({
            "regions": [
                { "name": "Air", "input": "box" },
                { "name": "Si_bot", "input": "core_bot" },
                { "name": "Si_top", "input": "core_top" }
            ]
        }),
    );
    ok(&mut e, "add_size", json!({ "sel": "region(Si_bot) | region(Si_top)", "h": 0.075e-6 }));
    ok(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "modes",
            "order": 2,
            "study_params": { "freq": freq, "n_modes": 2, "n_target": 2.4 }
        }),
    );
    ok(&mut e, "set_material", json!({ "physics": "ems", "region": "Air", "material": "air" }));
    ok(&mut e, "set_material", json!({ "physics": "ems", "region": "Si_bot", "material": "silicon" }));
    ok(&mut e, "set_material", json!({ "physics": "ems", "region": "Si_top", "material": "silicon" }));
    ok(
        &mut e,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "interface(Si_bot, Si_top)",
            "kind": "sheet_2d",
            "params": {
                "material": "graphene",
                "mu_c_eV": 0.35,
                "tau_s": 0.5e-12,
                "temperature": 300.0,
                "b_0": 6.0
            }
        }),
    );
    ok(&mut e, "solve_run", json!({ "physics": "ems" }));

    // Also unit-test all 3 BackwardScatteringRoute variants against the solved MixedDiscretisation
    {
        let disc = e.result_model("ems").unwrap().mesh().discretise_mixed().expect("discretise_mixed");
        let dom_id = disc.cell_labels[0];
        let no_outside = std::collections::BTreeSet::new();

        let iso = OptomechanicsDomainMat {
            eps_r: [[12.0, 0.0, 0.0], [0.0, 12.0, 0.0], [0.0, 0.0, 12.0]],
            is_pml: true,
            ..Default::default()
        };
        let mut opts_iso = OptomechanicsOptions::default();
        opts_iso.domain_materials_by_id.insert(dom_id, iso);
        assert_eq!(
            opts_iso.classify_backward_scattering_route(&disc, &no_outside).0,
            BackwardScatteringRoute::ReciprocalUncoupledFlipEy
        );

        let coupled = OptomechanicsDomainMat {
            eps_r: [[9.0, 0.0, 0.0], [0.0, 9.2, 0.3], [0.0, 0.3, 9.1]],
            is_pml: true,
            ..Default::default()
        };
        let mut opts_coupled = opts_iso.clone();
        opts_coupled.domain_materials_by_id.insert(dom_id, coupled);
        assert_eq!(
            opts_coupled.classify_backward_scattering_route(&disc, &no_outside).0,
            BackwardScatteringRoute::ReciprocalCoupledTranspose
        );

        let mut opts_gyro = OptomechanicsOptions::default();
        opts_gyro.domain_materials_by_id.insert(
            dom_id,
            OptomechanicsDomainMat {
                eps_r: [[12.0, 0.0, 0.0], [0.0, 12.0, 0.0], [0.0, 0.0, 12.0]],
                eps_im: [[0.0, 0.08, 0.0], [-0.08, 0.0, 0.0], [0.0, 0.0, 0.0]],
                ..Default::default()
            },
        );
        assert_eq!(
            opts_gyro.classify_backward_scattering_route(&disc, &no_outside).0,
            BackwardScatteringRoute::NonreciprocalOrBlochSolve
        );
        let opts_kt = OptomechanicsOptions { opt_k_t_nonzero: true, ..opts_iso.clone() };
        assert_eq!(
            opts_kt.classify_backward_scattering_route(&disc, &no_outside).0,
            BackwardScatteringRoute::NonreciprocalOrBlochSolve
        );
        let opts_sheet = OptomechanicsOptions { opt_sheet_2d_nonreciprocal: true, ..opts_iso };
        assert_eq!(
            opts_sheet.classify_backward_scattering_route(&disc, &no_outside).0,
            BackwardScatteringRoute::NonreciprocalOrBlochSolve
        );
    }

    let n_eff_fwd = e.result("ems").unwrap().0.solutions[0].eigenvalue.unwrap()[0];
    ok(&mut e, "stash_result", json!({ "physics": "ems", "name": "pump_fwd" }));

    // Explicit -n_target solve stashed to verify Branch 3 read-only solve + overlap match
    ok(
        &mut e,
        "set_study",
        json!({ "physics": "ems", "kind": "modes", "params": { "freq": freq, "n_modes": 2, "n_target": -n_eff_fwd } }),
    );
    ok(&mut e, "solve_run", json!({ "physics": "ems" }));
    ok(&mut e, "stash_result", json!({ "physics": "ems", "name": "stokes_bwd" }));

    let q_bsbs = 2.0 * k0 * n_eff_fwd;
    ok(
        &mut e,
        "add_physics",
        json!({
            "physics": "sms",
            "study": "modes",
            "order": 1,
            "study_params": { "n_modes": 6, "f_search": 14.0e9, "wavevector": q_bsbs, "damping": "off" }
        }),
    );
    ok(&mut e, "set_material", json!({ "physics": "sms", "region": "Si_bot", "material": "silicon" }));
    ok(&mut e, "set_material", json!({ "physics": "sms", "region": "Si_top", "material": "silicon" }));
    ok(
        &mut e,
        "set_mesh",
        json!({ "physics": "sms", "active_domains": ["Si_bot", "Si_top"], "exclude_domains": ["Air"] }),
    );
    ok(&mut e, "solve_run", json!({ "physics": "sms" }));

    let (m_idx, rep_single) = find_coupled_mode(
        &e,
        json!({ "optical_slot": "pump_fwd", "optical_mode": 1, "scattering": "backward", "length_m": 1.0 }),
        6,
    );
    // Branch 3 must keep "pump_fwd" positive & unchanged (read-only solve, repeatable)
    let rep_single_2 = e
        .analyse_with(
            "optomechanics",
            "ems",
            &json!({ "optical_slot": "pump_fwd", "optical_mode": 1, "mechanical_mode": m_idx, "scattering": "backward", "length_m": 1.0 }),
        )
        .expect("repeat Branch 3 read-only solve");
    assert!(
        (rep_single["sbs_gain_w_inv_m_inv"].as_f64().unwrap() - rep_single_2["sbs_gain_w_inv_m_inv"].as_f64().unwrap())
            .abs()
            < 1e-12
    );

    let rep_slot = e
        .analyse_with(
            "optomechanics",
            "ems",
            &json!({
                "optical_slot": "pump_fwd",
                "stokes_slot": "stokes_bwd",
                "optical_mode": 1,
                "stokes_mode": 1,
                "mechanical_mode": m_idx,
                "length_m": 1.0
            }),
        )
        .expect("optomechanics slot");
    for key in ["g_pe_abs_hz", "g_mb_abs_hz", "g_0_abs_hz", "sbs_gain_w_inv_m_inv"] {
        let a = rep_single[key].as_f64().unwrap();
        let b = rep_slot[key].as_f64().unwrap();
        assert!((a - b).abs() / a.max(1e-30) < 1e-8, "Branch 3 {key}: auto={a:e} vs slot={b:e}");
    }
}

#[test]
fn ws42_q_leak_pml_damping_auto_matches_damping_off_within_5pct_and_closed_box_is_none() {
    let freq = C0 / 1.55e-6;
    let mut e = Engine::new();

    ok(&mut e, "project_new", json!({ "title": "leaky-si-sapphire-pml", "dim": 2, "h": 0.16e-6 }));
    ok(&mut e, "add_rect", json!({ "name": "clad", "min": [-1.4e-6, -1.1e-6], "max": [1.4e-6, 1.1e-6] }));
    ok(&mut e, "add_rect", json!({ "name": "sub", "min": [-1.4e-6, -1.1e-6], "max": [1.4e-6, 0.0] }));
    ok(&mut e, "add_rect", json!({ "name": "core", "min": [-0.30e-6, 0.0], "max": [0.30e-6, 0.25e-6] }));
    ok(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "Air", "input": "clad" }, { "name": "Sapphire", "input": "sub" }, { "name": "Si", "input": "core" }] }),
    );
    ok(&mut e, "add_size", json!({ "sel": "region(Si)", "h": 0.07e-6 }));
    ok(&mut e, "add_absorbing_layer", json!({ "name": "pml", "thickness": 0.45e-6, "layers": 3.0 }));

    // Optical solve for optomechanics call
    ok(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "modes",
            "order": 2,
            "study_params": { "freq": freq, "n_modes": 1, "n_target": 2.4 }
        }),
    );
    ok(&mut e, "set_material", json!({ "physics": "ems", "region": "Air*", "material": "air" }));
    ok(&mut e, "set_material", json!({ "physics": "ems", "region": "Si*", "material": "silicon" }));
    ok(&mut e, "set_material", json!({ "physics": "ems", "region": "Sapphire*", "material": "sapphire" }));
    ok(&mut e, "add_pml_conditions", json!({ "physics": "ems", "auto_scale": true }));
    ok(&mut e, "solve_run", json!({ "physics": "ems" }));

    // Mechanical FSBS solve (q = 0 radiates into Sapphire substrate -> real leaky radiation into PML!)
    ok(
        &mut e,
        "add_physics",
        json!({
            "physics": "sms",
            "study": "modes",
            "order": 1,
            "study_params": { "n_modes": 6, "f_search": 8.0e9, "wavevector": 0.0, "damping": "off" }
        }),
    );
    // Use finite intrinsic structural loss factor eta on Si to verify damping="auto" mixes material loss into lambda_im while q_leak isolates PML radiation!
    ok(
        &mut e,
        "set_material",
        json!({
            "physics": "sms",
            "region": "Si*",
            "material": { "material": "silicon", "eta": 0.001 }
        }),
    );
    ok(&mut e, "set_material", json!({ "physics": "sms", "region": "Sapphire*", "material": "sapphire" }));
    ok(
        &mut e,
        "set_mesh",
        json!({ "physics": "sms", "active_domains": ["Si*", "Sapphire*"], "exclude_domains": ["Air*"] }),
    );
    ok(&mut e, "add_pml_conditions", json!({ "physics": "sms", "auto_scale": true }));
    ok(&mut e, "solve_run", json!({ "physics": "sms" }));

    let res_off = e.result("sms").unwrap().0.clone();
    // Pick a well-resolved leaky mode (eigenvalue[1] from PML radiation is substantial)
    let mut ref_idx = None;
    let mut f_ref = 0.0;
    let mut q_off_ref = 0.0;
    for (idx, sol) in res_off.solutions.iter().enumerate() {
        let ev = sol.eigenvalue.expect("sms eigenvalue");
        if ev[0] > 2.0e9 && ev[1].abs() > 1.0e-5 * ev[0] {
            let q = 0.5 * ev[0] / ev[1].abs();
            if q > 2.0 && q < 1.0e5 {
                ref_idx = Some(idx + 1);
                f_ref = ev[0];
                q_off_ref = q;
                break;
            }
        }
    }
    let m_off = ref_idx.expect("expected a well-resolved leaky mode under damping=off");
    assert!(scalar_val(&res_off, &format!("pml dissipation ratio {m_off}")).is_some());

    // Now switch to damping="auto" without re-solving damping="off" internally
    ok(
        &mut e,
        "set_study",
        json!({ "physics": "sms", "kind": "modes", "params": { "n_modes": 6, "f_search": 8.0e9, "wavevector": 0.0, "damping": "auto" } }),
    );
    ok(&mut e, "solve_run", json!({ "physics": "sms" }));
    let res_auto = e.result("sms").unwrap().0.clone();
    let m_auto = res_auto
        .solutions
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| {
            let da = (a.eigenvalue.unwrap()[0] - f_ref).abs();
            let db = (b.eigenvalue.unwrap()[0] - f_ref).abs();
            da.partial_cmp(&db).unwrap()
        })
        .unwrap()
        .0
        + 1;

    let rep = e
        .analyse_with("optomechanics", "ems", &json!({ "optical_mode": 1, "mechanical_mode": m_auto, "length_m": 1.0 }))
        .expect("optomechanics damping=auto");
    assert_eq!(rep["q_leak_source"].as_str(), Some("pml_dissipation"));
    let q_leak = rep["q_leak"].as_f64().expect("q_leak populated");
    let rel_err = (q_leak - q_off_ref).abs() / q_off_ref;
    assert!(
        rel_err < 0.05,
        "WS-4.2 damping=auto q_leak={q_leak:.6e} must match damping=off Q_off={q_off_ref:.6e} within 5% (got {rel_err:.4})"
    );

    // Closed-box undamped check: no PML -> q_leak must be None
    let mut e_closed = Engine::new();
    ok(&mut e_closed, "project_new", json!({ "title": "closed-box-si", "dim": 2, "h": 0.08e-6 }));
    ok(&mut e_closed, "add_rect", json!({ "name": "core", "min": [-0.225e-6, -0.11e-6], "max": [0.225e-6, 0.11e-6] }));
    ok(&mut e_closed, "add_overlay", json!({ "regions": [{ "name": "Si", "input": "core" }] }));
    ok(
        &mut e_closed,
        "add_physics",
        json!({ "physics": "ems", "study": "modes", "order": 2, "study_params": { "freq": freq, "n_modes": 1, "n_target": 2.4 } }),
    );
    ok(&mut e_closed, "set_material", json!({ "physics": "ems", "region": "Si", "material": "silicon" }));
    ok(
        &mut e_closed,
        "add_physics",
        json!({ "physics": "sms", "study": "modes", "order": 1, "study_params": { "n_modes": 4, "f_search": 12.0e9, "wavevector": 1.0e7, "damping": "off" } }),
    );
    ok(&mut e_closed, "set_material", json!({ "physics": "sms", "region": "Si", "material": "silicon" }));
    ok(&mut e_closed, "solve_run", json!({}));
    let rep_closed = e_closed
        .analyse_with("optomechanics", "ems", &json!({ "optical_mode": 1, "mechanical_mode": 2, "length_m": 1.0 }))
        .unwrap();
    assert!(rep_closed["q_leak"].is_null(), "closed box must report q_leak = null, got: {}", rep_closed["q_leak"]);
    assert!(rep_closed["q_leak_pml"].is_null());
    assert!(rep_closed["q_leak_source"].is_null());
}

#[test]
fn ws43_scalar_frames_core_normalization_interface_filter_and_zero_phantom_keys() {
    // 1. Verify FieldFrame::scalar() emissions across sms PML solvers (2D eigenfrequency, 2D modes, 3D eigenfrequency)
    for (study, study_params, dim, thickness) in [
        ("eigenfrequency", json!({ "f_search": 8.0e9, "n_modes": 1 }), 2i64, 0.4e-6),
        ("modes", json!({ "f_search": 8.0e9, "n_modes": 1, "wavevector": 1.0e6 }), 2i64, 0.4e-6),
        ("eigenfrequency", json!({ "f_search": 5.0e9, "n_modes": 1 }), 3i64, 0.35e-6),
    ] {
        let mut e = Engine::new();
        ok(&mut e, "project_new", json!({ "title": format!("sms-frame-{dim}d-{study}"), "dim": 2, "h": 0.25e-6 }));
        ok(&mut e, "add_rect", json!({ "name": "box", "min": [-0.6e-6, -0.5e-6], "max": [0.6e-6, 0.5e-6] }));
        ok(&mut e, "add_overlay", json!({ "regions": [{ "name": "Si", "input": "box" }] }));
        if dim == 3 {
            ok(&mut e, "set_mesh", json!({ "h": 0.30e-6, "sweep": [{ "thickness": 0.4e-6, "n": 2 }] }));
        }
        ok(&mut e, "add_absorbing_layer", json!({ "name": "pml", "thickness": thickness, "layers": 2.0 }));
        ok(
            &mut e,
            "add_physics",
            json!({ "physics": "sms", "study": study, "order": 1, "study_params": study_params }),
        );
        ok(&mut e, "set_material", json!({ "physics": "sms", "region": "Si*", "material": "silicon" }));
        ok(&mut e, "add_pml_conditions", json!({ "physics": "sms", "auto_scale": true }));
        ok(&mut e, "solve_run", json!({ "physics": "sms" }));
        let res = &e.result("sms").unwrap().0;
        let frame = FieldFrame::of(res).unwrap_or_else(|| panic!("missing FieldFrame::scalar() on {dim}D {study} PML"));
        assert!(!frame.outside.is_empty(), "expected non-empty outside PML IDs on {dim}D {study}");
    }

    // 2. Verify core_domains, m_eff_normalization ("physical" vs "core"), and interface_boundaries filtering
    let freq = C0 / 1.55e-6;
    let mut e = Engine::new();
    ok(&mut e, "project_new", json!({ "title": "core-norm-and-iface", "dim": 2, "h": 0.16e-6 }));
    ok(&mut e, "add_rect", json!({ "name": "clad", "min": [-1.2e-6, -0.9e-6], "max": [1.2e-6, 0.9e-6] }));
    ok(&mut e, "add_rect", json!({ "name": "sub", "min": [-1.2e-6, -0.9e-6], "max": [1.2e-6, 0.0] }));
    ok(&mut e, "add_rect", json!({ "name": "core", "min": [-0.25e-6, 0.0], "max": [0.25e-6, 0.22e-6] }));
    ok(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "Air", "input": "clad" }, { "name": "Sapphire", "input": "sub" }, { "name": "Si", "input": "core" }] }),
    );
    ok(&mut e, "add_size", json!({ "sel": "region(Si)", "h": 0.075e-6 }));
    ok(&mut e, "add_absorbing_layer", json!({ "name": "pml", "thickness": 0.4e-6, "layers": 3.0 }));
    ok(
        &mut e,
        "add_physics",
        json!({ "physics": "ems", "study": "modes", "order": 2, "study_params": { "freq": freq, "n_modes": 1, "n_target": 2.4 } }),
    );
    ok(&mut e, "set_material", json!({ "physics": "ems", "region": "Air*", "material": "air" }));
    ok(&mut e, "set_material", json!({ "physics": "ems", "region": "Si*", "material": "silicon" }));
    ok(&mut e, "set_material", json!({ "physics": "ems", "region": "Sapphire*", "material": "sapphire" }));
    ok(&mut e, "add_pml_conditions", json!({ "physics": "ems", "auto_scale": true }));
    ok(
        &mut e,
        "add_physics",
        json!({ "physics": "sms", "study": "modes", "order": 1, "study_params": { "n_modes": 4, "f_search": 8.5e9, "wavevector": 0.0, "damping": "off" } }),
    );
    ok(&mut e, "set_material", json!({ "physics": "sms", "region": "Si*", "material": "silicon" }));
    ok(&mut e, "set_material", json!({ "physics": "sms", "region": "Sapphire*", "material": "sapphire" }));
    ok(
        &mut e,
        "set_mesh",
        json!({ "physics": "sms", "active_domains": ["Si*", "Sapphire*"], "exclude_domains": ["Air*"] }),
    );
    ok(&mut e, "add_pml_conditions", json!({ "physics": "sms", "auto_scale": true }));
    ok(&mut e, "solve_run", json!({}));

    let rep_phys = e
        .analyse_with(
            "optomechanics",
            "ems",
            &json!({ "optical_mode": 1, "mechanical_mode": 1, "core_domains": ["Si"], "m_eff_normalization": "physical", "length_m": 1.0 }),
        )
        .unwrap();
    let rep_core = e
        .analyse_with(
            "optomechanics",
            "ems",
            &json!({ "optical_mode": 1, "mechanical_mode": 1, "core_domains": ["Si"], "m_eff_normalization": "core", "length_m": 1.0 }),
        )
        .unwrap();
    assert_eq!(rep_phys["m_eff_normalization"].as_str(), Some("physical"));
    assert_eq!(rep_core["m_eff_normalization"].as_str(), Some("core"));
    let ce_frac = rep_phys["core_energy_fraction"].as_f64().expect("core_energy_fraction");
    assert!(ce_frac > 0.0 && ce_frac < 1.0, "expected partial energy in Si core, got {ce_frac}");
    assert!(rep_phys["layer_fraction"].as_f64().is_some(), "expected layer_fraction");
    assert!(rep_core["m_eff_kg"].as_f64().unwrap() < rep_phys["m_eff_kg"].as_f64().unwrap());

    let err_missing_core = e
        .analyse_with(
            "optomechanics",
            "ems",
            &json!({ "optical_mode": 1, "mechanical_mode": 1, "m_eff_normalization": "core" }),
        )
        .expect_err("m_eff_normalization='core' without core_domains must error")
        .to_string();
    assert!(err_missing_core.contains("core_domains"), "{err_missing_core}");

    let rep_iface_empty = e
        .analyse_with(
            "optomechanics",
            "ems",
            &json!({ "optical_mode": 1, "mechanical_mode": 1, "interface_boundaries": ["__none__"], "length_m": 1.0 }),
        )
        .unwrap();
    assert!(rep_iface_empty["g_mb_abs_hz"].as_f64().unwrap().abs() < 1e-12);

    // 3. Zero phantom keys in commands.rs `analyse` doc description + schema parity
    let eng = Engine::new();
    let catalog = eng.catalog();
    let analyse_desc = catalog.iter().find(|c| c.name == "analyse").expect("analyse cmd");
    let params_desc =
        analyse_desc.schema["properties"]["params"]["description"].as_str().expect("analyse params description");
    let opt_start = params_desc.find("optomechanics:").expect("optomechanics params list in docs");
    let opt_tail = &params_desc[opt_start + "optomechanics:".len()..];
    let opt_end = opt_tail.find(';').expect("optomechanics section terminator");
    let opt_section = &opt_tail[..opt_end];

    for phantom in [
        "sweep_q_m",
        "q_m_axis",
        "sweep_mode",
        "modes_slot",
        "polarization",
        "n_points",
        "q_max_m_inv",
        "surface_area_m2",
        "volume_m3",
    ] {
        assert!(
            !opt_section.contains(phantom),
            "phantom key '{phantom}' must not appear in optomechanics docs: {opt_section}"
        );
    }

    // Verify every documented parameter name in `optomechanics:` is accepted by OptomechanicsOptions / analyse.rs
    let engine_only_keys: std::collections::BTreeSet<&str> = [
        "optical_physics",
        "mechanical_physics",
        "optical_slot",
        "optical_slots",
        "stokes_slot",
        "mechanical_slot",
        "mechanical_slots",
        "scan_triple",
        "optical_results",
        "mechanical_results",
    ]
    .into_iter()
    .collect();

    let mut documented_keys = Vec::new();
    for raw_tok in opt_section.split(',') {
        let tok = raw_tok.trim();
        for piece in tok.split(" or ") {
            let name = piece.split_whitespace().next().unwrap_or("");
            if !name.is_empty() {
                documented_keys.push(name.to_string());
            }
        }
    }
    assert!(documented_keys.len() >= 35, "expected complete optomechanics key list, got: {documented_keys:?}");
    for key in &documented_keys {
        if engine_only_keys.contains(key.as_str()) {
            continue;
        }
        let sample = match key.as_str() {
            "require_stokes_downshift"
            | "skip_rigid_body"
            | "only_phase_matched"
            | "allow_same_mode"
            | "scan_modes"
            | "axisymmetric"
            | "check_phase_matching"
            | "average_photoelastic_axisym" => json!(true),
            "optical_mode" | "stokes_mode" | "mechanical_mode" | "max_candidates" | "stokes_orders"
            | "propagation_steps" => json!(1),
            "optical_mode_index"
            | "stokes_mode_index"
            | "mechanical_mode_index"
            | "optical_azimuthal_order"
            | "stokes_azimuthal_order"
            | "mechanical_azimuthal_order" => json!(0),
            "scattering" => json!("backward"),
            "m_eff_normalization" => json!("physical"),
            "bloch_wavevector" => json!([1.0, 2.0, 3.0]),
            "temperature_field" | "opt_temperature_field" => json!([293.15]),
            "core_domains" | "interface_boundaries" => json!(["Si"]),
            "domain_materials" => json!({}),
            _ => json!(1.0),
        };
        let mut p = serde_json::Map::new();
        p.insert(key.clone(), sample);
        OptomechanicsOptions::from_params(&Value::Object(p))
            .unwrap_or_else(|err| panic!("documented key '{key}' failed OptomechanicsOptions::from_params: {err}"));
    }
}

#[test]
fn ws44_sapphire_cuts_crystal_euler_set_material_evaluate_material_and_scriptout() {
    let mut e = Engine::new();

    // Verify byte-for-byte sapphire.toml parity directly as well
    let root_sapphire = include_str!("../../../../materials/sapphire.toml");
    let crate_sapphire = include_str!("../../../nyx-materials/materials/sapphire.toml");
    assert_eq!(root_sapphire, crate_sapphire, "sapphire.toml files must stay byte-identical");
    assert!(root_sapphire.contains("r-plane") && root_sapphire.contains("[0, 57.6, 0]"));

    // crystal_euler command resolutions
    let r_cproj =
        ok(&mut e, "crystal_euler", json!({ "material": "sapphire", "cut": "r-plane", "guide_along": "c_proj" }));
    assert_eq!(r_cproj["euler_deg"], json!([0.0, 57.6, 0.0]));

    let r_a = ok(&mut e, "crystal_euler", json!({ "material": "sapphire", "cut": "r-plane", "guide_along": "a" }));
    assert_eq!(r_a["euler_deg"], json!([90.0, 57.6, 0.0]));

    let si_110 = ok(&mut e, "crystal_euler", json!({ "material": "silicon", "cut": "(001)", "guide_along": "[110]" }));
    assert_eq!(si_110["euler_deg"], json!([45.0, 0.0, 0.0]));

    let ln_x =
        ok(&mut e, "crystal_euler", json!({ "material": "lithium_niobate", "cut": "x-cut", "guide_along": "z" }));
    assert!(ln_x["euler_deg"].as_array().unwrap().len() == 3);

    // evaluate_material with cut/guide_along vs explicit euler_deg
    let ev_cut = ok(
        &mut e,
        "evaluate_material",
        json!({ "name": "sapphire", "wavelength": 1.55e-6, "cut": "r-plane", "guide_along": "c_proj" }),
    );
    let ev_eul = ok(
        &mut e,
        "evaluate_material",
        json!({ "name": "sapphire", "wavelength": 1.55e-6, "euler_deg": [0.0, 57.6, 0.0] }),
    );
    assert_eq!(ev_cut["optical"], ev_eul["optical"]);

    // Verify Bunge tensor physics of c_proj [0, 57.6, 0] (eps_yz != 0, eps_xz == 0) vs a [90, 57.6, 0] (eps_xz != 0, eps_yz == 0)
    let eps_cproj = eval_mat_at(&e, "sapphire", [0.0, 57.6, 0.0], 1.55e-6);
    assert!(eps_cproj[1][2].abs() > 1e-2 && eps_cproj[0][2].abs() < 1e-10, "c_proj tensor: {eps_cproj:?}");
    let eps_a = eval_mat_at(&e, "sapphire", [90.0, 57.6, 0.0], 1.55e-6);
    assert!(eps_a[0][2].abs() > 1e-2 && eps_a[1][2].abs() < 1e-10, "a-axis tensor: {eps_a:?}");

    // Mutual exclusivity of cut + euler_deg in evaluate_material and set_material
    assert!(e
        .call(
            "evaluate_material",
            &json!({ "name": "sapphire", "wavelength": 1.55e-6, "cut": "r-plane", "euler_deg": [0.0, 57.6, 0.0] })
        )
        .is_err());

    ok(&mut e, "project_new", json!({ "title": "sapphire-cut-test", "dim": 2, "h": 0.2e-6 }));
    ok(&mut e, "add_rect", json!({ "name": "sub", "min": [-1.0e-6, -1.0e-6], "max": [1.0e-6, 1.0e-6] }));
    ok(&mut e, "add_overlay", json!({ "regions": [{ "name": "Sapphire", "input": "sub" }] }));
    ok(
        &mut e,
        "add_physics",
        json!({ "physics": "ems", "study": "modes", "study_params": { "freq": 1.934e14, "n_modes": 1, "n_target": 1.7 } }),
    );
    assert!(
        e.call(
            "set_material",
            &json!({ "physics": "ems", "region": "Sapphire", "material": { "material": "sapphire", "cut": "r-plane", "euler_deg": [0.0, 57.6, 0.0] } })
        )
        .is_err()
    );
    ok(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "Sapphire", "material": { "material": "sapphire", "cut": "r-plane", "guide_along": "c_proj" } }),
    );
    let script = ok(&mut e, "project_script", json!({}))["script"].as_str().unwrap().to_string();
    assert!(script.contains("sapphire") && (script.contains("57.6") || script.contains("r-plane")), "{script}");
}
