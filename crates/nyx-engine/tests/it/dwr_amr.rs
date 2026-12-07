// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Integration verification for goal-oriented Dual-Weighted Residual (DWR) AMR including PML domains (`ADR 0152`):
//! 1. `examples/17_disk_anchor_loss.nyx.json` (`sms::axisymmetric_eigenfrequency`, `q_factor` goal on unmodified `Outward` PML):
//!    - `CellErrorIndicator { includes_pml: true, pml_share > 0.0 }`
//!    - effectivity index `I_eff = |est_error| / |Q_ref - Q_h| in [0.5, 2.0]` across the refinement ladder
//!    - `>= 2x` fewer DOFs than uniform refinement at matched or better `|Q - Q_ref|` accuracy
//!    - `0-ULP` determinism across `NYX_THREADS=1` vs `8`, and `retain_amr_data: false` stripping
//! 2. 3D `ems::cavity` open dielectric well with inline `+Z` PML (`q_factor` goal)
//! 3. 3D `ems::driven` parallel-plate scatterer with inline `+X` PML & lumped ports (`s21` goal)

use nyx_engine::{Engine, Project};
use nyx_physics::{CellErrorIndicator, DrivenPortData, Scalar, SolveResult};
use serde_json::{json, Value};
use std::path::PathBuf;
use std::process::Command;
use std::sync::Arc;

fn c(e: &mut Engine, cmd: &str, args: Value) -> Value {
    e.call(cmd, &args).unwrap_or_else(|err| panic!("{cmd}({args}) failed: {err}"))
}

fn scalar_num(res: &SolveResult, name: &str) -> Option<f64> {
    res.scalars.iter().find_map(|(k, v)| match v {
        Scalar::Num(x) if k == name => Some(*x),
        _ => None,
    })
}

fn disk_anchor_loss_project_json() -> Value {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples/17_disk_anchor_loss.nyx.json");
    let raw = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("read {}: {e}", path.display()));
    serde_json::from_str(&raw).unwrap_or_else(|e| panic!("parse {}: {e}", path.display()))
}

fn extract_disk_contour_mode(res: &SolveResult) -> (usize, f64, f64, f64) {
    let f_want = 4.6e8_f64;
    let (idx, sol) = res
        .solutions
        .iter()
        .enumerate()
        .filter(|(j, _)| {
            let lf = scalar_num(res, &format!("layer fraction {}", j + 1)).unwrap_or(1.0);
            let sd = scalar_num(res, &format!("share in disk {}", j + 1)).unwrap_or(0.0);
            lf < 0.25 && sd > 0.45
        })
        .min_by(|a, b| {
            (a.1.eigenvalue.unwrap()[0] - f_want).abs().total_cmp(&(b.1.eigenvalue.unwrap()[0] - f_want).abs())
        })
        .expect("confined radial contour mode in disk");
    let [fr, fi] = sol.eigenvalue.expect("complex frequency");
    assert!(fi > 0.0, "passive PML mode must have Im(f) > 0: got {fi}");
    let q = fr / (2.0 * fi);
    (idx, fr, fi, q)
}

fn setup_disk_anchor_engine(h: f64, size_disk: f64, adapt_passes: Option<usize>) -> Engine {
    let mut proj: Project = serde_json::from_value(disk_anchor_loss_project_json()).expect("disk project");
    proj.mesh.h = h;
    for f in &mut proj.geometry.features {
        if f.name == "size_disk" {
            let mut v = serde_json::to_value(&f.op).unwrap();
            if let Some(obj) = v.get_mut("Size").and_then(Value::as_object_mut) {
                obj.insert("h".into(), json!(size_disk));
            }
            f.op = serde_json::from_value(v).unwrap();
        }
    }
    let mut e = Engine::new();
    e.set_project(proj);
    if let Some(passes) = adapt_passes {
        c(
            &mut e,
            "set_mesh",
            json!({
                "adapt_passes": passes,
                "adapt_growth": 1.5,
                "adapt_rel_tol": 1e-6,
                "adapt_goal": "q_factor",
                "retain_amr_data": true
            }),
        );
    }
    e
}

fn extract_cavity_physical_q(res: &SolveResult, f_want: f64) -> (f64, f64, f64) {
    let (_idx, sol) = res
        .solutions
        .iter()
        .enumerate()
        .filter(|(j, s)| {
            let lf = scalar_num(res, &format!("layer fraction {}", j + 1)).unwrap_or(0.0);
            lf < 0.10 && s.eigenvalue.is_some_and(|[fr, fi]| fr > 1e8 && fi > 0.0)
        })
        .min_by(|a, b| {
            (a.1.eigenvalue.unwrap()[0] - f_want).abs().total_cmp(&(b.1.eigenvalue.unwrap()[0] - f_want).abs())
        })
        .expect("physical leaky cavity mode");
    let [fr, fi] = sol.eigenvalue.unwrap();
    (fr, fi, fr / (2.0 * fi))
}

fn setup_ems_cavity_pml_engine(h: f64, adapt_passes: Option<usize>) -> Engine {
    let mut e = Engine::new();
    c(&mut e, "project_new", json!({ "title": "DielectricWellPmlDWR", "dim": 3, "h": h }));
    c(&mut e, "add_box", json!({ "name": "outer_box", "min": [0.0, 0.0, 0.0], "max": [0.014, 0.014, 0.014] }));
    c(&mut e, "add_box", json!({ "name": "diel_box", "min": [0.002, 0.002, 0.002], "max": [0.010, 0.010, 0.010] }));
    c(&mut e, "add_box", json!({ "name": "air_win", "min": [0.0, 0.0, 0.0], "max": [0.010, 0.014, 0.010] }));
    c(
        &mut e,
        "add_overlay",
        json!({
            "regions": [
                { "name": "air", "input": "outer_box" },
                { "name": "diel", "input": "diel_box" }
            ]
        }),
    );
    c(
        &mut e,
        "add_absorbing_layer",
        json!({
            "name": "pml",
            "window": "air_win",
            "mode": "Inward",
            "sides": ["XMax", "ZMax"],
            "thickness": 0.004,
            "layers": 2.0,
            "grading": 2.0,
            "regions": ["air"]
        }),
    );
    let mut mesh_args = json!({ "h": h, "pml_mode": "inline" });
    if let Some(passes) = adapt_passes {
        mesh_args = json!({
            "h": h,
            "pml_mode": "inline",
            "adapt_passes": passes,
            "adapt_growth": 1.25,
            "adapt_rel_tol": 1e-6,
            "adapt_goal": "q_factor",
            "retain_amr_data": true
        });
    }
    c(&mut e, "set_mesh", mesh_args);
    c(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "cavity",
            "order": 1,
            "study_params": { "f_search": 9.5e9, "n_modes": 4 }
        }),
    );
    c(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "diel", "material": { "eps_r": 12.0, "mu_r": 1.0 } }),
    );
    c(&mut e, "set_material", json!({ "physics": "ems", "region": "air*", "material": { "eps_r": 1.0, "mu_r": 1.0 } }));
    c(&mut e, "add_pml_conditions", json!({ "physics": "ems", "strength": 3.0 }));
    e
}

fn setup_ems_driven_pml_engine_with(h: f64, order: usize, adapt_passes: Option<usize>) -> Engine {
    let mut e = Engine::new();
    c(&mut e, "project_new", json!({ "title": "ScattererPmlDrivenDWR", "dim": 3, "h": h }));
    c(&mut e, "add_box", json!({ "name": "cav", "min": [0.0, 0.0, 0.0], "max": [0.020, 0.024, 0.008] }));
    c(&mut e, "add_box", json!({ "name": "post", "min": [0.004, 0.009, 0.0], "max": [0.010, 0.015, 0.008] }));
    c(&mut e, "add_box", json!({ "name": "pml_win", "min": [0.0, 0.0, 0.0], "max": [0.013, 0.024, 0.008] }));
    c(
        &mut e,
        "add_overlay",
        json!({
            "naming": "Numbered",
            "regions": [
                { "name": "wg", "input": "cav" },
                { "name": "post", "input": "post" }
            ]
        }),
    );
    c(
        &mut e,
        "add_absorbing_layer",
        json!({
            "name": "pml",
            "window": "pml_win",
            "mode": "Inward",
            "sides": ["XMax"],
            "thickness": 0.007,
            "layers": 2.0,
            "grading": 2.0,
            "regions": ["wg"]
        }),
    );
    let mut mesh_args = json!({ "h": h, "pml_mode": "inline" });
    if let Some(passes) = adapt_passes {
        mesh_args = json!({
            "h": h,
            "pml_mode": "inline",
            "adapt_passes": passes,
            "adapt_growth": 1.35,
            "adapt_rel_tol": 1e-6,
            "adapt_goal": "s21",
            "retain_amr_data": true
        });
    }
    c(&mut e, "set_mesh", mesh_args);
    c(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "driven",
            "order": order,
            "study_params": { "freqs_hz": [9.0e9], "prom_tol": 0.0 }
        }),
    );
    c(&mut e, "set_material", json!({ "physics": "ems", "region": "wg*", "material": { "eps_r": 1.0, "mu_r": 1.0 } }));
    c(&mut e, "set_material", json!({ "physics": "ems", "region": "post", "material": { "eps_r": 6.0, "mu_r": 1.0 } }));
    c(&mut e, "add_condition", json!({ "physics": "ems", "on": "outer & plane(x = 0)", "kind": "pmc" }));
    c(
        &mut e,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "boundary(region(wg)) & plane(y = 0)",
            "kind": "lumped_port",
            "params": { "name": "p1", "Z_0": 50.0, "direction": [0.0, 0.0, 1.0] }
        }),
    );
    c(
        &mut e,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "boundary(region(wg)) & plane(y = 0.024)",
            "kind": "lumped_port",
            "params": { "name": "p2", "Z_0": 50.0, "direction": [0.0, 0.0, 1.0] }
        }),
    );
    c(&mut e, "add_pml_conditions", json!({ "physics": "ems", "strength": 3.0 }));
    e
}

fn s21_mag(res: &SolveResult) -> f64 {
    let dp = DrivenPortData::of(res).expect("DrivenPortData");
    let s21 = dp.s_matrix[0][1][0];
    s21[0].hypot(s21[1])
}

#[test]
fn disk_anchor_loss_dwr_amr_effectivity_dof_reduction_and_determinism() {
    if std::env::var_os("NYX_DWR_DET_CHILD").is_some() {
        let mut e = setup_disk_anchor_engine(1.0e-6, 0.4e-6, Some(2));
        c(&mut e, "solve_run", json!({ "retain_amr_data": true }));
        let res = e.result("sms").unwrap().0;
        let (_idx, fr, fi, q) = extract_disk_contour_mode(res);
        let ind = CellErrorIndicator::of(res).expect("CellErrorIndicator retained in child");
        let mut bits = vec![
            format!("{:016x}", fr.to_bits()),
            format!("{:016x}", fi.to_bits()),
            format!("{:016x}", q.to_bits()),
            format!("{:016x}", ind.est_error.to_bits()),
            format!("{:016x}", ind.pml_share.to_bits()),
            format!("{:016x}", (res.dofs as f64).to_bits()),
        ];
        for &v in ind.eta.iter().take(16) {
            bits.push(format!("{:016x}", v.to_bits()));
        }
        println!("DWR_AMR_BITS={}", bits.join(","));
        return;
    }

    // Fine reference solve (~80k DOFs) on unmodified structured Outward PML example mesh;
    // native mixed DWR AMR at ~7k DOFs already outperforms a 42k-DOF (0.28 um, 0.12 um) uniform mesh.
    let mut e_ref = setup_disk_anchor_engine(0.20e-6, 0.08e-6, None);
    c(&mut e_ref, "solve_run", json!({}));
    let res_ref = e_ref.result("sms").unwrap().0;
    let (_, _, _, q_ref) = extract_disk_contour_mode(res_ref);

    // Verify DWR effectivity index I_eff in [0.5, 2.0] and non-zero PML share across refinement ladder.
    let lib = Arc::new(femcore::material::Library::default());
    for (h0, sd0) in [(1.4e-6, 0.55e-6), (1.0e-6, 0.4e-6), (0.65e-6, 0.25e-6)] {
        let mut e_u = setup_disk_anchor_engine(h0, sd0, None);
        c(&mut e_u, "solve_run", json!({}));
        let ru = e_u.result("sms").unwrap().0;
        let (_, _, _, qu) = extract_disk_contour_mode(ru);
        let mdl = e_u.model().unwrap();
        let spec = e_u.project().spec("sms").unwrap();
        let mm = mdl.mixed_mesh();
        let mut ctx = nyx_physics::Ctx::new(mdl.as_ref());
        ctx.library = Some(lib.clone());
        let prob = nyx_sms::decode(spec, &ctx).unwrap();
        let ind = nyx_sms::dwr::compute_sms_dwr_indicator_mixed(&mm, &prob, ru, "q_factor").unwrap();
        assert!(ind.includes_pml, "DWR indicator must include PML cells");
        assert!(ind.pml_share > 0.0 && ind.pml_share <= 1.0, "pml_share={}", ind.pml_share);
        assert_eq!(ind.eta.len(), mm.n_cells());
        let q_err = (q_ref - qu).abs();
        let i_eff = ind.est_error.abs() / q_err.max(1e-12);
        eprintln!(
            "[disk ladder h={h0:.2e}] dofs={}, Q={qu:.3}, Q_ref={q_ref:.3}, |dQ|={q_err:.3}, est_err={:.3}, I_eff={i_eff:.3}, pml_share={:.3}",
            ru.dofs, ind.est_error, ind.pml_share
        );
        assert!(
            (0.5..=2.0).contains(&i_eff),
            "DWR effectivity index must lie in [0.5, 2.0] at h={h0:.2e}: I_eff={i_eff:.3}, est={:.3}, true_err={q_err:.3}",
            ind.est_error
        );
    }

    // Multi-pass Engine DWR AMR from unmodified baseline (1.0e-6, 0.4e-6) vs >= 2x DOF uniform mesh.
    let mut e_amr = setup_disk_anchor_engine(1.0e-6, 0.4e-6, Some(2));
    c(&mut e_amr, "solve_run", json!({ "retain_amr_data": true }));
    let res_amr = e_amr.result("sms").unwrap().0;
    let ind_amr = CellErrorIndicator::of(res_amr).expect("CellErrorIndicator retained");
    assert!(ind_amr.includes_pml && ind_amr.pml_share > 0.0);
    assert_eq!(ind_amr.eta.len(), e_amr.model().unwrap().mesh().n_cells());
    assert!(res_amr.log.iter().any(|l| l.contains("SMS DWR AMR pass")), "{:?}", res_amr.log);
    let (_, _, _, q_amr) = extract_disk_contour_mode(res_amr);
    let err_amr = (q_amr - q_ref).abs();

    let mut e_uni = setup_disk_anchor_engine(0.48e-6, 0.19e-6, None);
    c(&mut e_uni, "solve_run", json!({}));
    let res_uni = e_uni.result("sms").unwrap().0;
    let (_, _, _, q_uni) = extract_disk_contour_mode(res_uni);
    let err_uni = (q_uni - q_ref).abs();
    eprintln!(
        "[disk AMR vs uni] amr_dofs={}, uni_dofs={}, Q_amr={q_amr:.3} (err={err_amr:.3}), Q_uni={q_uni:.3} (err={err_uni:.3}), ratio={:.2}",
        res_amr.dofs,
        res_uni.dofs,
        (res_uni.dofs as f64) / (res_amr.dofs as f64)
    );
    assert!(
        err_amr <= err_uni,
        "DWR AMR error ({err_amr:.3}) must not exceed uniform ({err_uni:.3}) at smaller DOF count"
    );
    assert!(
        res_uni.dofs >= 2 * res_amr.dofs,
        "expected >= 2x fewer DOFs for DWR AMR: amr={}, uni={}",
        res_amr.dofs,
        res_uni.dofs
    );

    // Stripping behavior when retain_amr_data is false.
    let mut e_strip = setup_disk_anchor_engine(1.0e-6, 0.4e-6, Some(2));
    c(&mut e_strip, "set_mesh", json!({ "retain_amr_data": false }));
    c(&mut e_strip, "solve_run", json!({ "retain_amr_data": false }));
    let res_strip = e_strip.result("sms").unwrap().0;
    assert!(
        CellErrorIndicator::of(res_strip).is_none(),
        "CellErrorIndicator must be stripped when retain_amr_data is false"
    );

    // 0-ULP determinism across NYX_THREADS=1 vs 8.
    let exe = std::env::current_exe().unwrap();
    let run_with = |threads: &str| -> String {
        let out = Command::new(&exe)
            .arg("--exact")
            .arg("dwr_amr::disk_anchor_loss_dwr_amr_effectivity_dof_reduction_and_determinism")
            .arg("--nocapture")
            .env("NYX_DWR_DET_CHILD", "1")
            .env("NYX_THREADS", threads)
            .env("RAYON_NUM_THREADS", threads)
            .output()
            .unwrap();
        assert!(out.status.success(), "child failed ({threads}): {}", String::from_utf8_lossy(&out.stderr));
        String::from_utf8_lossy(&out.stdout)
            .lines()
            .find_map(|l| l.strip_prefix("DWR_AMR_BITS="))
            .expect("DWR_AMR_BITS")
            .to_string()
    };
    let b1 = run_with("1");
    let b8 = run_with("8");
    assert_eq!(b1, b8, "SMS DWR AMR must be 0-ULP deterministic across NYX_THREADS=1 vs 8");
}

#[test]
fn ems_cavity_pml_dwr_amr_reduces_q_error_with_pml_share() {
    let mut e_ref = setup_ems_cavity_pml_engine(0.00135, None);
    c(&mut e_ref, "solve_run", json!({}));
    let res_ref = e_ref.result("ems").unwrap().0;
    let (_, _, q_ref) = extract_cavity_physical_q(res_ref, 9.55e9);

    let mut e_amr = setup_ems_cavity_pml_engine(0.0042, Some(3));
    c(&mut e_amr, "solve_run", json!({ "retain_amr_data": true }));
    let res_amr = e_amr.result("ems").unwrap().0;
    let ind = CellErrorIndicator::of(res_amr).expect("cavity DWR CellErrorIndicator");
    let (_, _, q_amr) = extract_cavity_physical_q(res_amr, 9.55e9);
    let err_amr = (q_amr - q_ref).abs();
    assert!(ind.includes_pml && ind.pml_share > 0.0, "expected PML DWR contribution: {ind:?}");
    assert!(res_amr.log.iter().any(|l| l.contains("Maxwell cavity DWR AMR pass")), "{:?}", res_amr.log);

    let mut e_uni = setup_ems_cavity_pml_engine(0.00155, None);
    c(&mut e_uni, "solve_run", json!({}));
    let res_uni = e_uni.result("ems").unwrap().0;
    let (_, _, q_uni) = extract_cavity_physical_q(res_uni, 9.55e9);
    let err_uni = (q_uni - q_ref).abs();
    eprintln!(
        "[ems cavity] amr_dofs={}, uni_dofs={}, Q_amr={q_amr:.3} (err={err_amr:.3}), Q_uni={q_uni:.3} (err={err_uni:.3}), Q_ref={q_ref:.3}, pml_share={:.3}",
        res_amr.dofs, res_uni.dofs, ind.pml_share
    );
    assert!(res_amr.dofs <= res_uni.dofs, "expected AMR DOFs ({}) <= uniform DOFs ({})", res_amr.dofs, res_uni.dofs);
    assert!(err_amr < err_uni, "expected DWR Q error ({err_amr:.3}) < uniform ({err_uni:.3})");
}

fn setup_ems_driven_pml_engine(h: f64, adapt_passes: Option<usize>) -> Engine {
    setup_ems_driven_pml_engine_with(h, 1, adapt_passes)
}

#[test]
fn ems_driven_pml_dwr_amr_reduces_s21_error_with_pml_share() {
    // Use order-2 Nédélec elements for the reference solve so |S21|_ref is free of
    // order-1 discretization bias around the sharp 90-degree dielectric post corners.
    let mut e_ref = setup_ems_driven_pml_engine_with(0.0022, 2, None);
    c(&mut e_ref, "solve_run", json!({}));
    let res_ref = e_ref.result("ems").unwrap().0;
    let s21_ref = s21_mag(res_ref);

    let mut e_amr = setup_ems_driven_pml_engine(0.0026, Some(3));
    c(&mut e_amr, "solve_run", json!({ "retain_amr_data": true }));
    let res_amr = e_amr.result("ems").unwrap().0;
    let ind = CellErrorIndicator::of(res_amr).expect("driven DWR CellErrorIndicator");
    let s21_amr = s21_mag(res_amr);
    let err_amr = (s21_amr - s21_ref).abs();
    assert!(ind.includes_pml && ind.pml_share > 0.0, "expected PML DWR contribution: {ind:?}");
    assert!(res_amr.log.iter().any(|l| l.contains("Maxwell driven DWR AMR pass")), "{:?}", res_amr.log);

    let mut e_uni = setup_ems_driven_pml_engine(0.0016, None);
    c(&mut e_uni, "solve_run", json!({}));
    let res_uni = e_uni.result("ems").unwrap().0;
    let s21_uni = s21_mag(res_uni);
    let err_uni = (s21_uni - s21_ref).abs();
    eprintln!(
        "[ems driven] amr_dofs={}, uni_dofs={}, |S21|_amr={s21_amr:.5} (err={err_amr:.5}), |S21|_uni={s21_uni:.5} (err={err_uni:.5}), |S21|_ref={s21_ref:.5}, pml_share={:.3}",
        res_amr.dofs, res_uni.dofs, ind.pml_share
    );
    assert!(res_amr.dofs <= res_uni.dofs, "expected AMR DOFs ({}) <= uniform DOFs ({})", res_amr.dofs, res_uni.dofs);
    assert!(err_amr < err_uni, "expected DWR |S21| error ({err_amr:.5}) < uniform ({err_uni:.5})");
}
