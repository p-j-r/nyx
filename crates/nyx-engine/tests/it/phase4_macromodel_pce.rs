// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

use femcore::linalg::dense::Dense;
use femcore::linalg::scalar::C64;
use nyx_analysis::macromodel::{verify_spice_subcircuit_s_matrix, MacromodelReport};
use nyx_engine::Engine;
use serde_json::{json, Value};
use std::f64::consts::PI;
use std::path::PathBuf;

fn call(e: &mut Engine, cmd: &str, args: Value) -> Value {
    e.call(cmd, &args).unwrap_or_else(|err| panic!("{cmd}: {err}"))
}

fn temp_dir_clean(tag: &str) -> PathBuf {
    let p = std::env::temp_dir().join(format!("nyx-phase4-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&p);
    std::fs::create_dir_all(&p).unwrap();
    p
}

#[test]
fn macromodel_export_e2e_spice_veriloga_kyp_and_path_guard() {
    // 1. Solve a real 3D lossy-dielectric FEM cavity with two 50-Ohm lumped ports -> CircuitRom
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "Phase4Cavity2Port", "dim": 3, "h": 0.005 }));
    call(&mut e, "add_box", json!({ "name": "cav", "min": [0.0, 0.0, 0.0], "max": [0.022, 0.012, 0.008] }));
    call(&mut e, "add_overlay", json!({ "regions": [{ "name": "diel", "input": "cav" }] }));
    call(&mut e, "set_mesh", json!({ "h": 0.005 }));
    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "cavity",
            "order": 1,
            "study_params": { "f_search": 8.0e9, "n_modes": 3 }
        }),
    );
    call(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "diel", "material": { "eps_r": 2.2, "loss_tangent": 0.015, "mu_r": 1.0 } }),
    );
    call(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": "outer & plane(z = 0)", "kind": "pec", "params": {} }),
    );
    call(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": "outer & plane(z = 0.008)", "kind": "pec", "params": {} }),
    );
    call(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": "outer & plane(y = 0)", "kind": "pmc", "params": {} }),
    );
    call(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": "outer & plane(y = 0.012)", "kind": "pmc", "params": {} }),
    );
    call(
        &mut e,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "outer & plane(x = 0)",
            "kind": "lumped_port",
            "params": { "name": "p1", "Z_0": 50.0, "direction": [0.0, 0.0, 1.0] }
        }),
    );
    call(
        &mut e,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "outer & plane(x = 0.022)",
            "kind": "lumped_port",
            "params": { "name": "p2", "Z_0": 50.0, "direction": [0.0, 0.0, 1.0] }
        }),
    );
    call(&mut e, "solve_run", json!({ "isolate": false }));

    let base = temp_dir_clean("mm");
    let root = base.join("root");
    let outside = base.join("outside");
    std::fs::create_dir_all(&root).unwrap();
    std::fs::create_dir_all(&outside).unwrap();
    e.set_path_root(Some(&root)).unwrap();

    // Refuse escaping output path
    assert!(
        e.call("macromodel_export", &json!({ "path": outside.join("escape.sp").to_string_lossy() })).is_err(),
        "macromodel_export must refuse paths outside path_root"
    );
    assert!(!outside.join("escape.sp").exists());

    // Refuse sibling .va symlink escaping root BEFORE writing main .sp
    #[cfg(unix)]
    std::os::unix::fs::symlink(outside.join("pwn.va"), root.join("sym_test.va")).unwrap();
    #[cfg(windows)]
    {
        let st = std::process::Command::new("cmd")
            .args(["/C", "mklink", "/J"])
            .arg(root.join("sym_test.va"))
            .arg(&outside)
            .output()
            .unwrap();
        assert!(st.status.success());
    }
    assert!(
        e.call("macromodel_export", &json!({ "path": "sym_test.sp", "format": "both" })).is_err(),
        "macromodel_export must refuse escaping .va sidecar link"
    );
    assert!(!root.join("sym_test.sp").exists(), "must not write .sp when sibling .va check fails");

    let freqs_hz: Vec<f64> = (0..61).map(|i| 5.0e9 + (i as f64) * 7.0e9 / 60.0).collect();
    let export_rep = call(
        &mut e,
        "macromodel_export",
        json!({
            "path": "cavity_2p.sp",
            "format": "both",
            "order": 8,
            "model_name": "cavity_2p",
            "enforce_passivity": true,
            "network_params": { "freqs_hz": freqs_hz }
        }),
    );

    assert_eq!(export_rep["format"], json!("both"));
    assert_eq!(export_rep["ports"].as_array().unwrap().len(), 2);
    assert_eq!(export_rep["passivity"]["is_globally_passive"], json!(true), "{export_rep}");
    assert!(export_rep["passivity"]["max_sigma_after"].as_f64().unwrap() <= 1.0 + 1.0e-9);
    assert_eq!(export_rep["passivity"]["kyp_certificate"]["is_passive"], json!(true), "{export_rep}");
    assert!(export_rep["final_rms_err"].as_f64().unwrap() < 1.0e-3, "{export_rep}");

    let sp_text = std::fs::read_to_string(root.join("cavity_2p.sp")).unwrap();
    let va_text = std::fs::read_to_string(root.join("cavity_2p.va")).unwrap();
    assert!(sp_text.contains(".subckt cavity_2p"));
    assert!(va_text.contains("module cavity_2p("));

    // Verify independent SPICE MNA S-matrix matches NetworkAnalysis macromodel evaluation < 1e-6
    let net_json = call(
        &mut e,
        "analyse",
        json!({
            "analysis": "network",
            "physics": "ems",
            "params": { "freqs_hz": freqs_hz, "macromodel": { "order": 8, "model_name": "cavity_2p" } }
        }),
    );
    let mm: MacromodelReport = serde_json::from_value(net_json["macromodel"].clone()).unwrap();
    let check_freqs: Vec<f64> = (0..13).map(|i| 5.5e9 + (i as f64) * 6.0e9 / 12.0).collect();
    let s_spice = verify_spice_subcircuit_s_matrix(&sp_text, &check_freqs, &mm.z0_ohm).unwrap();
    let s_eval = nyx_analysis::eval_macromodel_s(&mm, &check_freqs).unwrap();
    let mut max_diff = 0.0_f64;
    for (sd, ss) in s_eval.iter().zip(&s_spice) {
        let mut sq = 0.0_f64;
        for i in 0..2 {
            for j in 0..2 {
                sq += (sd[(i, j)] - ss[(i, j)]).norm_sqr();
            }
        }
        max_diff = max_diff.max(sq.sqrt());
    }
    assert!(max_diff < 1.0e-6, "SPICE MNA vs macromodel diff = {max_diff}");

    let _ = Dense::<C64>::zeros(1, 1);
    let _ = std::fs::remove_dir_all(&base);
}

#[test]
fn pce_surrogate_ishigami_and_high_q_lorentzian_refusal() {
    let mut e = Engine::new();

    // 1. Inline Ishigami via deterministic Halton/grid-like quasi-random samples -> certified == true & Sobol accurate
    let n = 1024usize;
    let params = json!([
        { "name": "x1", "dist": { "kind": "uniform", "min": -PI, "max": PI } },
        { "name": "x2", "dist": { "kind": "uniform", "min": -PI, "max": PI } },
        { "name": "x3", "dist": { "kind": "uniform", "min": -PI, "max": PI } }
    ]);
    let van_der_corput = |mut idx: usize, base: usize| -> f64 {
        let mut f = 1.0;
        let mut r = 0.0;
        while idx > 0 {
            f /= base as f64;
            r += f * (idx % base) as f64;
            idx /= base;
        }
        r
    };
    let mut samples = Vec::with_capacity(n);
    let mut values = Vec::with_capacity(n);
    for k in 1..=n {
        let u1 = van_der_corput(k, 2);
        let u2 = van_der_corput(k, 3);
        let u3 = van_der_corput(k, 5);
        let x1 = -PI + 2.0 * PI * u1;
        let x2 = -PI + 2.0 * PI * u2;
        let x3 = -PI + 2.0 * PI * u3;
        samples.push(vec![x1, x2, x3]);
        values.push(x1.sin() + 7.0 * x2.sin().powi(2) + 0.1 * x3.powi(4) * x1.sin());
    }

    let rep = call(
        &mut e,
        "pce_surrogate",
        json!({
            "parameters": params,
            "samples": samples,
            "values": values,
            "max_degree": 14,
            "q_norm": 0.75,
            "min_q2_loo": 0.99,
            "strict_guard": true,
            "qoi_name": "ishigami"
        }),
    );
    assert_eq!(rep["certified"], json!(true), "{rep}");
    assert!(rep["q2_loo"].as_f64().unwrap() >= 0.999, "{rep}");
    assert!((rep["mean"].as_f64().unwrap() - 3.5).abs() < 1.0e-3);
    assert!((rep["variance"].as_f64().unwrap() - 13.844588).abs() < 1.0e-2);
    assert!((rep["sobol_first"]["x1"].as_f64().unwrap() - 0.3139).abs() < 1.0e-2);
    assert!((rep["sobol_first"]["x2"].as_f64().unwrap() - 0.4424).abs() < 1.0e-2);
    assert!(rep["sobol_total"]["x1"].as_f64().unwrap() > 0.54);
    assert!(rep["epistemic_surrogate"]["half_width"].as_f64().unwrap() >= 0.0);
    assert_eq!(rep["uq_quantity"]["epistemic"], rep["epistemic_surrogate"]);

    // 2. Sharp high-Q Lorentzian (Q = 80 centered at a sampled peak) refuses under strict_guard=true and reports epistemic interval when strict_guard=false
    let n_lor = 49usize;
    let lor_samples: Vec<Vec<f64>> = (0..n_lor).map(|i| vec![-1.0 + 2.0 * (i as f64 / (n_lor - 1) as f64)]).collect();
    let lor_values: Vec<f64> = lor_samples.iter().map(|s| 1.0 / (1.0 + (80.0 * (s[0] - 0.125)).powi(2))).collect();
    let refused_err = e
        .call(
            "pce_surrogate",
            &json!({
                "parameters": [{ "name": "detuning", "dist": { "kind": "uniform", "min": -1.0, "max": 1.0 } }],
                "samples": lor_samples,
                "values": lor_values,
                "max_degree": 6,
                "min_q2_loo": 0.99,
                "strict_guard": true,
                "qoi_name": "lorentz_q400"
            }),
        )
        .unwrap_err();
    assert!(refused_err.to_string().contains("refused"), "{refused_err}");

    let refused = call(
        &mut e,
        "pce_surrogate",
        json!({
            "parameters": [{ "name": "detuning", "dist": { "kind": "uniform", "min": -1.0, "max": 1.0 } }],
            "samples": lor_samples,
            "values": lor_values,
            "max_degree": 6,
            "min_q2_loo": 0.99,
            "strict_guard": false,
            "qoi_name": "lorentz_q400"
        }),
    );
    assert_eq!(refused["certified"], json!(false), "{refused}");
    assert!(refused["q2_loo"].as_f64().unwrap() < 0.99);
    assert!(refused["refusal_reason"].as_str().is_some());
    assert!(refused["epistemic_surrogate"]["half_width"].as_f64().unwrap() > 0.05);
}

#[test]
fn sobol_qmc_sweep_to_pce_surrogate_and_sobol_sensitivity_e2e() {
    let example = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples/15_soi_wire.nyx.json");
    let mut e = Engine::new();
    call(&mut e, "project_open", json!({ "path": example.to_string_lossy() }));

    let sw = call(
        &mut e,
        "sweep_run",
        json!({
            "name": "soi_wire_sobol",
            "sampling": {
                "method": "sobol",
                "n_samples": 16,
                "seed": 42,
                "parameters": [
                    { "name": "w", "cmd": "set_param", "args": { "name": "w" }, "field": "value", "distribution": "uniform", "min": 4.5e-7, "max": 5.5e-7 },
                    { "name": "t", "cmd": "set_param", "args": { "name": "t" }, "field": "value", "distribution": "uniform", "min": 2.6e-7, "max": 3.4e-7 }
                ]
            }
        }),
    );
    let sweep_id = sw["sweep"].as_u64().unwrap();

    let tbl = call(&mut e, "sweep_table", json!({ "sweep": sweep_id, "wait_s": 300.0 }));
    assert_eq!(tbl["complete"], json!(true), "{tbl}");

    let pce = call(
        &mut e,
        "pce_surrogate",
        json!({
            "sweep": sweep_id,
            "quantity": "eigenvalue[0].re",
            "max_degree": 3,
            "min_q2_loo": 0.99,
            "strict_guard": true,
            "unit": "1"
        }),
    );
    assert_eq!(pce["certified"], json!(true), "{pce}");
    assert!(pce["q2_loo"].as_f64().unwrap() >= 0.99);
    assert_eq!(pce["n_samples"], json!(16));
    let s1_w = pce["sobol_first"]["w"].as_f64().unwrap();
    let s1_t = pce["sobol_first"]["t"].as_f64().unwrap();
    assert!(s1_w > 0.0 && s1_t > 0.0 && (s1_w + s1_t) <= 1.05, "w={s1_w} t={s1_t}");
    assert!(pce["mean"].as_f64().unwrap() > 2.0);
}
