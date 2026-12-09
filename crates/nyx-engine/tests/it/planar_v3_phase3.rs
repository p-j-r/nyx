// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! End-to-end integration tests for Phase 3 Stage 3.3 (`nyx-engine` zero-tet `ems::planar_ie` bypass):
//! 1. `phase3_planar_ie_mesh_free_bypass_determinism_and_unsupported_audit`:
//!    - `CountingMesher` confirms `ems::planar_ie` bypasses 3D meshing completely (`spy.count() == 0`,
//!      `model.mesh().n_cells() == 0`), `vvuq_report` succeeds on 0-cell results, multi-thread execution
//!      (`NYX_THREADS=1` vs `4`) is bit-exact (`0 ULP`), and unsupported features (`thickness > 0`,
//!      `etch_depth > 0`, `radiation`, `adapt_passes > 1`, `order = 2`) fail fast with
//!      `Error::Unsupported` without invoking the 3D mesher.
//! 2. `phase3_planar_ie_vs_3d_driven_cqed_parity_and_quantization_closure`:
//!    - Compares 2.5D `ems::planar_ie` (`adaptive_aaa`) against 3D `ems::driven` (`adaptive_aaa`) on
//!      an identical enclosed 2-port Si/Vac microstrip half-wave cQED resonator, logging 2.5D vs 3D
//!      DOFs, wall times, and resonance parity, plus closing Phase 0A `epr`, `hamiltonian`, and
//!      `circuit_quantize(from_fem)` directly on `planar_ie`'s `DrivenPortData`.
//! 3. `phase3_planar_ie_lumped_pi_network_vs_3d_stepped_airbridge_comparison`:
//!    - Compares 2.5D `ems::planar_ie` baseline (`Nb = 0`) and calibrated `lumped_branch`
//!      `model = "pi_network"` (`mode = "cpw_even"`, `Nb = 2`) airbridges against 3D `nyx-ems`
//!      explicit `Model::stepped_airbridge` geometry (`Hole` posts + elevated bridge decks,
//!      `Nb = 0` vs `Nb = 2`), checking both absolute resonance parity and downward airbridge pull.

use geom::model::Model;
use nyx_engine::{Engine, FemcoreMesher, MeshSettings, MeshedModel, Mesher};
use nyx_physics::lumped::{calibrate_airbridge_pi_network, AirbridgeCalibrationParams, BranchModel};
use nyx_physics::{DrivenPortData, Error, Sizing};
use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use std::time::Instant;

const DET_WORKER_ENV: &str = "NYX_PHASE3_DETERMINISM_WORKER";
const DET_OUT_ENV: &str = "NYX_PHASE3_DET_OUT";

#[derive(Clone, Default)]
struct CountingMesher {
    calls: Arc<AtomicUsize>,
}

impl CountingMesher {
    fn count(&self) -> usize {
        self.calls.load(Ordering::SeqCst)
    }

    fn reset(&self) {
        self.calls.store(0, Ordering::SeqCst);
    }
}

impl Mesher for CountingMesher {
    fn mesh(
        &self,
        geometry: &geom::model::FeatureList,
        settings: &MeshSettings,
        sizing: Option<&Sizing>,
    ) -> Result<MeshedModel, Error> {
        self.calls.fetch_add(1, Ordering::SeqCst);
        FemcoreMesher.mesh(geometry, settings, sizing)
    }

    fn mesh_with_assets(
        &self,
        geometry: &geom::model::FeatureList,
        plc_assets: &BTreeMap<String, geom::surface3::TaggedPlc>,
        settings: &MeshSettings,
        sizing: Option<&Sizing>,
    ) -> Result<MeshedModel, Error> {
        self.calls.fetch_add(1, Ordering::SeqCst);
        FemcoreMesher.mesh_with_assets(geometry, plc_assets, settings, sizing)
    }
}

fn call(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("command '{name}' failed: {err} (args: {args})"))
}

fn c_norm(z: [f64; 2]) -> f64 {
    z[0].hypot(z[1])
}

/// Extracts the fundamental resonance frequency from a 2-port `|S21(f)|` spectrum using quadratic
/// parabolic interpolation around the discrete maximum.
fn s21_peak_freq_hz(pd: &DrivenPortData, f_lo_hz: f64, f_hi_hz: f64) -> f64 {
    let mut best_k: Option<usize> = None;
    let mut best_mag = -1.0_f64;
    for (k, &f) in pd.freqs_hz.iter().enumerate() {
        if f < f_lo_hz || f > f_hi_hz {
            continue;
        }
        let mag = c_norm(pd.s_matrix[k][1][0]);
        if mag > best_mag {
            best_mag = mag;
            best_k = Some(k);
        }
    }
    let k = best_k.expect("non-empty frequency window for S21 peak");
    if k > 0 && k + 1 < pd.freqs_hz.len() {
        let y0 = c_norm(pd.s_matrix[k - 1][1][0]);
        let y1 = c_norm(pd.s_matrix[k][1][0]);
        let y2 = c_norm(pd.s_matrix[k + 1][1][0]);
        let denom = y0 - 2.0 * y1 + y2;
        if denom < -1e-18 {
            let delta = (0.5 * (y0 - y2) / denom).clamp(-0.5, 0.5);
            let f_step = 0.5 * (pd.freqs_hz[k + 1] - pd.freqs_hz[k - 1]);
            return pd.freqs_hz[k] + delta * f_step;
        }
    }
    pd.freqs_hz[k]
}

/// Builds an enclosed 2-port end-coupled microstrip half-wave cQED resonator on a 2-layer
/// Si (`eps_r = 11.45`) / Vac (`eps_r = 1.0`) stack. Identical `Engine` specification works for
/// both 2.5D `ems::planar_ie` (`thevenin_port` via explicit coordinates) and 3D `ems::driven`.
fn build_microstrip_resonator_engine(
    mesher: Option<CountingMesher>,
    sweep_study_kind: &str,
    f_min: f64,
    f_max: f64,
    n_points: usize,
    sheet_thickness: f64,
    sheet_etch: f64,
) -> Engine {
    let mut e = match mesher {
        Some(spy) => Engine::with(nyx_engine::registry(), Arc::new(spy)),
        None => Engine::new(),
    };

    let wx = 2.4e-3_f64;
    let ly = 9.0e-3_f64;
    let h_sub = 300.0e-6_f64;
    let h_air = 700.0e-6_f64;
    let w_strip = 240.0e-6_f64;

    call(&mut e, "project_new", json!({ "title": "Microstrip cQED", "dim": 3, "h": 340.0e-6, "ephemeral": true }));
    call(
        &mut e,
        "add_box",
        json!({ "name": "si_box", "min": [-wx * 0.5, -ly * 0.5, -h_sub], "max": [wx * 0.5, ly * 0.5, 0.0] }),
    );
    call(
        &mut e,
        "add_box",
        json!({ "name": "vac_box", "min": [-wx * 0.5, -ly * 0.5, 0.0], "max": [wx * 0.5, ly * 0.5, h_air] }),
    );

    let sheets: [(&str, f64, f64); 7] = [
        ("gnd_in", -4.5e-3, -4.3e-3),
        ("port_in_gap", -4.3e-3, -4.1e-3),
        ("feed_in", -4.1e-3, -3.65e-3),
        ("res_strip", -3.50e-3, 3.50e-3),
        ("feed_out", 3.65e-3, 4.1e-3),
        ("port_out_gap", 4.1e-3, 4.3e-3),
        ("gnd_out", 4.3e-3, 4.5e-3),
    ];
    for (name, y0, y1) in sheets {
        let rname = format!("{name}_rect");
        call(&mut e, "add_rect", json!({ "name": rname, "min": [-w_strip * 0.5, y0], "max": [w_strip * 0.5, y1] }));
        let thk = if name == "res_strip" { sheet_thickness } else { 0.0 };
        call(
            &mut e,
            "add_sheet",
            json!({ "name": name, "input": rname, "z": 0.0, "thickness": thk, "etch_depth": sheet_etch }),
        );
    }

    call(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "si", "input": "si_box" }, { "name": "vac", "input": "vac_box" }] }),
    );
    let is_3d_driven = sweep_study_kind == "driven";
    let (h_glob, h_edge, dz_min, max_z_slabs, max_cells, order) = if is_3d_driven {
        (560.0e-6, 190.0e-6, 95.0e-6, 4, 25000, 2u8)
    } else {
        (220.0e-6, 85.0e-6, 140.0e-6, 5, 35000, 1u8)
    };
    for sh in ["gnd_in", "feed_in", "res_strip", "feed_out", "gnd_out"] {
        call(&mut e, "add_size", json!({ "sel": format!("{sh}:edge"), "h": h_edge }));
    }
    if is_3d_driven {
        call(&mut e, "add_size", json!({ "sel": "name(res_strip)", "h": 210.0e-6 }));
    }
    call(
        &mut e,
        "set_mesh",
        json!({ "h": h_glob, "dz_min": dz_min, "max_z_slabs": max_z_slabs, "z_growth_ratio": 2.2, "z_coarsen": true, "max_cells": max_cells }),
    );

    let study_params = if sweep_study_kind == "planar_ie" {
        json!({
            "f_min": f_min,
            "f_max": f_max,
            "n_points": n_points,
            "sweep_mode": "adaptive_aaa",
            "aaa_tol": 2.0e-4,
            "max_hdm_solves": 12
        })
    } else {
        json!({
            "f_min": f_min,
            "f_max": f_max,
            "n_points": n_points,
            "sweep_mode": "adaptive_aaa",
            "aaa_tol": 8.0e-4,
            "max_hdm_solves": 10
        })
    };
    call(
        &mut e,
        "add_physics",
        json!({ "physics": "ems", "study": sweep_study_kind, "order": order, "study_params": study_params }),
    );
    call(&mut e, "set_material", json!({ "physics": "ems", "region": "si", "material": { "eps_r": 11.45 } }));
    call(&mut e, "set_material", json!({ "physics": "ems", "region": "vac", "material": { "eps_r": 1.0 } }));

    for sh in ["gnd_in", "feed_in", "res_strip", "feed_out", "gnd_out"] {
        call(&mut e, "add_condition", json!({ "physics": "ems", "on": sh, "kind": "pec", "params": {} }));
    }
    call(
        &mut e,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "port_in_gap",
            "kind": "lumped_branch",
            "params": {
                "name": "p1",
                "model": "thevenin_port",
                "Z_0": 50.0,
                "v_source": 1.0,
                "z_source": 50.0,
                "direction": [0.0, 1.0, 0.0],
                "start": [0.0, -4.3e-3, 0.0],
                "end": [0.0, -4.1e-3, 0.0],
                "width_m": w_strip
            }
        }),
    );
    call(
        &mut e,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "port_out_gap",
            "kind": "lumped_branch",
            "params": {
                "name": "p2",
                "model": "thevenin_port",
                "Z_0": 50.0,
                "v_source": 0.0,
                "z_source": 50.0,
                "direction": [0.0, 1.0, 0.0],
                "start": [0.0, 4.1e-3, 0.0],
                "end": [0.0, 4.3e-3, 0.0],
                "width_m": w_strip
            }
        }),
    );
    e
}

fn serialize_port_data_bits(pd: &DrivenPortData) -> Vec<u8> {
    let mut bytes = Vec::new();
    let push_f64 = |buf: &mut Vec<u8>, v: f64| buf.extend_from_slice(&v.to_bits().to_le_bytes());
    bytes.extend_from_slice(&(pd.freqs_hz.len() as u64).to_le_bytes());
    for &f in &pd.freqs_hz {
        push_f64(&mut bytes, f);
    }
    for mat in [&pd.s_matrix, &pd.y_matrix, &pd.z_matrix] {
        for row in mat {
            for r2 in row {
                for &[re, im] in r2 {
                    push_f64(&mut bytes, re);
                    push_f64(&mut bytes, im);
                }
            }
        }
    }
    bytes
}

fn run_determinism_worker() {
    let spy = CountingMesher::default();
    let mut e = build_microstrip_resonator_engine(Some(spy.clone()), "planar_ie", 5.5e9, 9.5e9, 21, 0.0, 0.0);
    call(&mut e, "solve_run", json!({ "physics": "ems", "isolate": false }));
    assert_eq!(spy.count(), 0, "determinism worker must not invoke 3D mesher");
    assert_eq!(e.result_model("ems").expect("result_model").mesh().n_cells(), 0);
    let (res, stale) = e.result("ems").expect("ems result");
    assert!(!stale);
    let pd = DrivenPortData::of(res).expect("DrivenPortData");
    let bits = serialize_port_data_bits(&pd);
    let out_path = PathBuf::from(std::env::var(DET_OUT_ENV).expect("DET_OUT_ENV set"));
    std::fs::write(&out_path, bits).expect("write determinism fingerprint");
}

#[test]
fn phase3_planar_ie_mesh_free_bypass_determinism_and_unsupported_audit() {
    if std::env::var(DET_WORKER_ENV).as_deref() == Ok("1") {
        run_determinism_worker();
        return;
    }

    // 1. CountingMesher spy verifies zero 3D meshing + 0-cell model + vvuq_report works cleanly.
    let spy = CountingMesher::default();
    let mut e = build_microstrip_resonator_engine(Some(spy.clone()), "planar_ie", 5.5e9, 9.5e9, 21, 0.0, 0.0);
    call(&mut e, "solve_run", json!({ "physics": "ems", "isolate": false }));

    assert_eq!(spy.count(), 0, "ems::planar_ie must never invoke Mesher::mesh");
    assert_eq!(e.model().expect("model present").mesh().n_cells(), 0, "placeholder mesh must have 0 cells");
    assert_eq!(e.result_model("ems").expect("result_model").mesh().n_cells(), 0);

    let (res, stale) = e.result("ems").expect("ems result");
    assert!(!stale);
    assert!(res.dofs > 0, "expected positive planar_ie DOFs, got {}", res.dofs);
    let pd = DrivenPortData::of(res).expect("DrivenPortData on planar_ie result");
    assert_eq!(pd.freqs_hz.len(), 21);
    pd.validate_finite().expect("finite DrivenPortData");

    let vvuq = e.vvuq_report(None).expect("vvuq_report succeeds on 0-cell planar_ie solve");
    assert_eq!(vvuq.format, "vvuq_report.v1");

    // 2. 0-ULP bitwise determinism across NYX_THREADS=1 vs NYX_THREADS=4.
    let exe = std::env::current_exe().expect("current_exe");
    let tmp = std::env::temp_dir();
    let p1 = tmp.join(format!("nyx_phase3_det1_{}.bin", std::process::id()));
    let p4 = tmp.join(format!("nyx_phase3_det4_{}.bin", std::process::id()));
    for (threads, path) in [("1", &p1), ("4", &p4)] {
        let out = Command::new(&exe)
            .arg("--exact")
            .arg("planar_v3_phase3::phase3_planar_ie_mesh_free_bypass_determinism_and_unsupported_audit")
            .arg("--nocapture")
            .env(DET_WORKER_ENV, "1")
            .env(DET_OUT_ENV, path)
            .env("NYX_THREADS", threads)
            .output()
            .expect("spawn determinism subprocess");
        assert!(
            out.status.success(),
            "determinism subprocess NYX_THREADS={threads} failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
    }
    let bytes_1 = std::fs::read(&p1).expect("read NYX_THREADS=1 bits");
    let bytes_4 = std::fs::read(&p4).expect("read NYX_THREADS=4 bits");
    let _ = std::fs::remove_file(&p1);
    let _ = std::fs::remove_file(&p4);
    assert_eq!(bytes_1, bytes_4, "0-ULP bitwise determinism violated between NYX_THREADS=1 and 4");

    // 3. Hard Error::Unsupported (never falls back to 3D meshing!): thickness > 0, etch_depth > 0,
    //    radiation BC, adapt_passes > 1, order = 2.
    {
        let spy_t = CountingMesher::default();
        let mut et = build_microstrip_resonator_engine(Some(spy_t.clone()), "planar_ie", 5.5e9, 9.5e9, 11, 2.0e-6, 0.0);
        let err = et.call("solve_run", &json!({ "physics": "ems", "isolate": false })).unwrap_err();
        assert!(matches!(err, Error::Unsupported(_)), "thickness > 0 must return Error::Unsupported, got {err:?}");
        assert_eq!(spy_t.count(), 0, "thickness > 0 must fail without invoking 3D mesher");
    }
    {
        let spy_e = CountingMesher::default();
        let mut ee = build_microstrip_resonator_engine(Some(spy_e.clone()), "planar_ie", 5.5e9, 9.5e9, 11, 0.0, 4.0e-6);
        let err = ee.call("solve_run", &json!({ "physics": "ems", "isolate": false })).unwrap_err();
        assert!(matches!(err, Error::Unsupported(_)), "etch_depth > 0 must return Error::Unsupported, got {err:?}");
        assert_eq!(spy_e.count(), 0, "etch_depth > 0 must fail without invoking 3D mesher");
    }
    {
        let spy_r = CountingMesher::default();
        let mut er = build_microstrip_resonator_engine(Some(spy_r.clone()), "planar_ie", 5.5e9, 9.5e9, 11, 0.0, 0.0);
        call(
            &mut er,
            "add_condition",
            json!({ "physics": "ems", "on": "vac_box.zmax", "kind": "radiation", "params": {} }),
        );
        let err = er.call("solve_run", &json!({ "physics": "ems", "isolate": false })).unwrap_err();
        assert!(matches!(err, Error::Unsupported(_)), "radiation BC must return Error::Unsupported, got {err:?}");
        assert_eq!(spy_r.count(), 0, "radiation BC must fail without invoking 3D mesher");
    }
    {
        let mut ea = build_microstrip_resonator_engine(Some(spy.clone()), "planar_ie", 5.5e9, 9.5e9, 11, 0.0, 0.0);
        spy.reset();
        call(
            &mut ea,
            "set_study",
            json!({
                "physics": "ems",
                "kind": "planar_ie",
                "order": 1,
                "params": { "f_min": 5.5e9, "f_max": 9.5e9, "n_points": 11, "adapt_passes": 2 }
            }),
        );
        let err = ea.call("solve_run", &json!({ "physics": "ems", "isolate": false })).unwrap_err();
        assert!(matches!(err, Error::Unsupported(_)), "adapt_passes > 1 must return Error::Unsupported, got {err:?}");
        assert_eq!(spy.count(), 0, "adapt_passes > 1 must fail without invoking 3D mesher");
    }
    {
        let mut eo = build_microstrip_resonator_engine(Some(spy.clone()), "planar_ie", 5.5e9, 9.5e9, 11, 0.0, 0.0);
        spy.reset();
        let err = match eo.call(
            "set_study",
            &json!({
                "physics": "ems",
                "kind": "planar_ie",
                "order": 2,
                "params": { "f_min": 5.5e9, "f_max": 9.5e9, "n_points": 11 }
            }),
        ) {
            Err(err) => err,
            Ok(_) => eo.call("solve_run", &json!({ "physics": "ems", "isolate": false })).unwrap_err(),
        };
        assert!(matches!(err, Error::Unsupported(_)), "order = 2 must return Error::Unsupported, got {err:?}");
        assert_eq!(spy.count(), 0, "order = 2 must fail without invoking 3D mesher");
    }
}

#[test]
fn phase3_planar_ie_vs_3d_driven_cqed_parity_and_quantization_closure() {
    // Same enclosed microstrip half-wave cQED resonator solved via 2.5D planar_ie vs 3D ems::driven.
    let (f_min, f_max, n_pts) = (6.5e9, 9.0e9, 121usize);

    let t_25d_start = Instant::now();
    let spy = CountingMesher::default();
    let mut e25 = build_microstrip_resonator_engine(Some(spy.clone()), "planar_ie", f_min, f_max, n_pts, 0.0, 0.0);
    call(&mut e25, "solve_run", json!({ "physics": "ems", "isolate": false }));
    let dt_25d = t_25d_start.elapsed().as_secs_f64();
    assert_eq!(spy.count(), 0);
    assert_eq!(e25.result_model("ems").unwrap().mesh().n_cells(), 0);

    let res25 = e25.result("ems").unwrap().0;
    let dofs_25d = res25.dofs;
    let pd25 = DrivenPortData::of(res25).expect("2.5D DrivenPortData");
    let f_res_25d = s21_peak_freq_hz(&pd25, f_min, f_max);

    // Phase 0A closure directly on 2.5D planar_ie DrivenPortData: epr -> hamiltonian -> circuit_quantize.
    // Symmetric capacitive end-ports p1, p2 each carry a Josephson shunt in EPR/Hamiltonian so
    // neither DC static capacitor subspace remains unshunted (eliminating spurious zero-frequency modes).
    let epr = call(
        &mut e25,
        "analyse",
        json!({
            "analysis": "epr",
            "physics": "ems",
            "params": { "ej_hz_override": { "p1": 15.0e9, "p2": 15.0e9 }, "vf_order": 8 }
        }),
    );
    let eq_err = epr["equipartition_error"].as_f64().expect("equipartition_error");
    assert!(eq_err < 1.0e-8, "expected equipartition_error < 1e-8, got {eq_err:e} ({epr})");
    let epr_modes: Vec<f64> = epr["modes_Hz"].as_array().expect("modes_Hz").iter().filter_map(Value::as_f64).collect();
    assert!(!epr_modes.is_empty() && epr_modes.iter().any(|&f| f > 1.0e9));

    let ham = call(
        &mut e25,
        "analyse",
        json!({
            "analysis": "hamiltonian",
            "physics": "ems",
            "params": {
                "basis": "normal_fock",
                "ej_hz_override": { "p1": 15.0e9, "p2": 15.0e9 },
                "vf_order": 8,
                "max_modes": 1
            }
        }),
    );
    let f01_ham = ham["f01_Hz"].as_array().expect("hamiltonian f01_Hz")[0].as_f64().expect("f01_Hz[0]");
    assert!(f01_ham.is_finite() && f01_ham > 1.0e9, "expected positive hamiltonian f01_Hz, got {ham}");

    let quant = call(
        &mut e25,
        "circuit_quantize",
        json!({
            "from_fem": {
                "em_slot": "ems",
                "junctions": [
                    { "name": "JJ1", "node_a": "p1", "e_j_GHz": 15.0, "c_j_fF": 2.0 },
                    { "name": "JJ2", "node_a": "p2", "e_j_GHz": 15.0, "c_j_fF": 2.0 }
                ],
                "vf_order": 8,
                "max_modes": 1
            },
            "basis": { "n_charge_cut": 7, "n_ho_cut": 5, "n_evals": 4 }
        }),
    );
    let f01_cq = quant["spectrum"]["f01_hz"].as_array().expect("spectrum.f01_hz")[0].as_f64().expect("f01_hz[0]");
    assert!(f01_cq.is_finite() && f01_cq > 1.0e9, "expected positive circuit_quantize f01_hz, got {quant}");

    // Solve 3D reference with ems::driven (adaptive_aaa) on the identical geometry.
    let t_3d_start = Instant::now();
    let mut e3d = build_microstrip_resonator_engine(None, "driven", f_min, f_max, n_pts, 0.0, 0.0);
    call(&mut e3d, "solve_run", json!({ "physics": "ems", "isolate": false }));
    let dt_3d = t_3d_start.elapsed().as_secs_f64();

    let n_cells_3d = e3d.result_model("ems").unwrap().mesh().n_cells();
    assert!(n_cells_3d > 0);
    let res3d = e3d.result("ems").unwrap().0;
    let dofs_3d = res3d.dofs;
    let pd3d = DrivenPortData::of(res3d).expect("3D DrivenPortData");
    let f_res_3d = s21_peak_freq_hz(&pd3d, f_min, f_max);

    let rel_diff = (f_res_25d - f_res_3d).abs() / f_res_3d;
    eprintln!(
        "Phase3 2.5D vs 3D Microstrip cQED Parity:\n  \
         2.5D planar_ie: f_res = {:.4} GHz, DOFs = {}, hdm_solves = {}, wall = {:.2} s\n  \
         3D   driven:    f_res = {:.4} GHz, DOFs = {}, cells = {}, hdm_solves = {}, wall = {:.2} s\n  \
         Rel diff |f_25d - f_3d|/f_3d = {:.3}% | EPR eq_err = {:.2e} | Ham f01 = {:.4} GHz | CQ f01 = {:.4} GHz",
        f_res_25d * 1e-9,
        dofs_25d,
        pd25.hdm_solves,
        dt_25d,
        f_res_3d * 1e-9,
        dofs_3d,
        n_cells_3d,
        pd3d.hdm_solves,
        dt_3d,
        rel_diff * 100.0,
        eq_err,
        f01_ham * 1e-9,
        f01_cq * 1e-9,
    );
    assert!(
        rel_diff < 0.02,
        "2.5D planar_ie ({:.4} GHz) vs 3D driven ({:.4} GHz) parity exceeded 2%: {:.3}%",
        f_res_25d * 1e-9,
        f_res_3d * 1e-9,
        rel_diff * 100.0
    );
}

#[derive(Clone, Copy)]
struct CpwAirbridgeGeom {
    wx: f64,
    ly: f64,
    h_sub: f64,
    h_air: f64,
    w_sig: f64,
    gap: f64,
    l_res: f64,
    yc_bridges: [f64; 2],
    bridge_width_m: f64,
    deck_height_m: f64,
    span_m: f64,
    pad_len_m: f64,
}

impl Default for CpwAirbridgeGeom {
    fn default() -> Self {
        Self {
            wx: 900.0e-6,
            ly: 5.0e-3,
            h_sub: 200.0e-6,
            h_air: 200.0e-6,
            w_sig: 80.0e-6,
            gap: 40.0e-6,
            l_res: 4.4e-3,
            yc_bridges: [-1.35e-3, 1.35e-3],
            bridge_width_m: 60.0e-6,
            deck_height_m: 5.0e-6,
            span_m: 200.0e-6,
            pad_len_m: 50.0e-6,
        }
    }
}

fn solve_cpw_25d(g: &CpwAirbridgeGeom, with_bridges: bool, pi_params: &BranchModel) -> (f64, usize, f64) {
    let t0 = Instant::now();
    let spy = CountingMesher::default();
    let mut e = Engine::with(nyx_engine::registry(), Arc::new(spy.clone()));
    call(&mut e, "project_new", json!({ "title": "CPW 2.5D Airbridge", "dim": 3, "h": 240.0e-6, "ephemeral": true }));
    call(
        &mut e,
        "add_box",
        json!({ "name": "si_box", "min": [-g.wx * 0.5, -g.ly * 0.5, -g.h_sub], "max": [g.wx * 0.5, g.ly * 0.5, 0.0] }),
    );
    call(
        &mut e,
        "add_box",
        json!({ "name": "vac_box", "min": [-g.wx * 0.5, -g.ly * 0.5, 0.0], "max": [g.wx * 0.5, g.ly * 0.5, g.h_air] }),
    );

    let x_slot_out = g.w_sig * 0.5 + g.gap;
    let half_res = g.l_res * 0.5;
    let gnd_sheets = [
        ("gnd_l", (-g.wx * 0.5, -g.ly * 0.5), (-x_slot_out, g.ly * 0.5)),
        ("gnd_r", (x_slot_out, -g.ly * 0.5), (g.wx * 0.5, g.ly * 0.5)),
        ("gnd_in", (-g.w_sig * 0.5, -g.ly * 0.5), (g.w_sig * 0.5, -2.44e-3)),
        ("feed_in", (-g.w_sig * 0.5, -2.38e-3), (g.w_sig * 0.5, -2.30e-3)),
        ("cpw_sig", (-g.w_sig * 0.5, -half_res), (g.w_sig * 0.5, half_res)),
        ("feed_out", (-g.w_sig * 0.5, 2.30e-3), (g.w_sig * 0.5, 2.38e-3)),
        ("gnd_out", (-g.w_sig * 0.5, 2.44e-3), (g.w_sig * 0.5, g.ly * 0.5)),
    ];
    for (name, min2, max2) in gnd_sheets {
        let rname = format!("{name}_rect");
        call(&mut e, "add_rect", json!({ "name": rname, "min": [min2.0, min2.1], "max": [max2.0, max2.1] }));
        call(&mut e, "add_sheet", json!({ "name": name, "input": rname, "z": 0.0 }));
    }
    call(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "si", "input": "si_box" }, { "name": "vac", "input": "vac_box" }] }),
    );
    call(&mut e, "add_size", json!({ "sel": "name(cpw_sig)", "h": 40.0e-6 }));
    call(&mut e, "add_size", json!({ "sel": "gnd_l:edge", "h": 85.0e-6 }));
    call(&mut e, "add_size", json!({ "sel": "gnd_r:edge", "h": 85.0e-6 }));
    call(&mut e, "set_mesh", json!({ "h": 240.0e-6 }));
    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "planar_ie",
            "order": 1,
            "study_params": {
                "f_min": 11.5e9,
                "f_max": 14.5e9,
                "n_points": 151,
                "sweep_mode": "adaptive_aaa",
                "aaa_tol": 3.0e-4,
                "max_hdm_solves": 12
            }
        }),
    );
    call(&mut e, "set_material", json!({ "physics": "ems", "region": "si", "material": { "eps_r": 11.45 } }));
    call(&mut e, "set_material", json!({ "physics": "ems", "region": "vac", "material": { "eps_r": 1.0 } }));

    for sh in ["gnd_l", "gnd_r", "gnd_in", "feed_in", "cpw_sig", "feed_out", "gnd_out"] {
        call(&mut e, "add_condition", json!({ "physics": "ems", "on": sh, "kind": "pec", "params": {} }));
    }
    call(
        &mut e,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "cpw_sig",
            "kind": "lumped_branch",
            "params": {
                "name": "p1",
                "model": "thevenin_port",
                "Z_0": 50.0,
                "v_source": 1.0,
                "z_source": 50.0,
                "direction": [0.0, 1.0, 0.0],
                "start": [0.0, -2.44e-3, 0.0],
                "end": [0.0, -2.38e-3, 0.0],
                "width_m": g.w_sig
            }
        }),
    );
    call(
        &mut e,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "cpw_sig",
            "kind": "lumped_branch",
            "params": {
                "name": "p2",
                "model": "thevenin_port",
                "Z_0": 50.0,
                "v_source": 0.0,
                "z_source": 50.0,
                "direction": [0.0, 1.0, 0.0],
                "start": [0.0, 2.38e-3, 0.0],
                "end": [0.0, 2.44e-3, 0.0],
                "width_m": g.w_sig
            }
        }),
    );

    if with_bridges {
        let BranchModel::PiNetwork {
            r_series_ohm,
            l_series_h,
            c_series_f,
            g_shunt_start_s,
            c_shunt_start_f,
            g_shunt_end_s,
            c_shunt_end_f,
        } = *pi_params
        else {
            panic!("expected PiNetwork calibration model");
        };
        let dx = 0.25 * g.w_sig;
        for (i, &yc) in g.yc_bridges.iter().enumerate() {
            call(
                &mut e,
                "add_condition",
                json!({
                    "physics": "ems",
                    "on": "cpw_sig",
                    "kind": "lumped_branch",
                    "params": {
                        "name": format!("ab_{i}"),
                        "model": "pi_network",
                        "mode": "cpw_even",
                        "direction": [1.0, 0.0, 0.0],
                        "start": [-dx, yc, 0.0],
                        "end": [dx, yc, 0.0],
                        "width_m": g.bridge_width_m,
                        "r_series_ohm": r_series_ohm,
                        "l_series_h": l_series_h,
                        "c_series_f": c_series_f,
                        "g_shunt_start_s": g_shunt_start_s,
                        "c_shunt_start_f": c_shunt_start_f,
                        "g_shunt_end_s": g_shunt_end_s,
                        "c_shunt_end_f": c_shunt_end_f
                    }
                }),
            );
        }
    }

    call(&mut e, "solve_run", json!({ "physics": "ems", "isolate": false }));
    assert_eq!(spy.count(), 0);
    assert_eq!(e.result_model("ems").unwrap().mesh().n_cells(), 0);
    let res = e.result("ems").unwrap().0;
    let pd = DrivenPortData::of(res).expect("2.5D CPW DrivenPortData");
    let f_res = s21_peak_freq_hz(&pd, 11.5e9, 14.5e9);
    (f_res, res.dofs, t0.elapsed().as_secs_f64())
}

fn solve_cpw_3d_cavity(g: &CpwAirbridgeGeom, with_bridges: bool) -> (f64, usize, usize, f64) {
    let t0 = Instant::now();
    let mut m = Model::new_3d();
    let si = m.box_("si_box", (-g.wx * 0.5, -g.ly * 0.5, -g.h_sub), (g.wx * 0.5, g.ly * 0.5, 0.0));
    let vac = m.box_("vac_box", (-g.wx * 0.5, -g.ly * 0.5, 0.0), (g.wx * 0.5, g.ly * 0.5, g.h_air));

    let x_slot_out = g.w_sig * 0.5 + g.gap;
    let half_res = g.l_res * 0.5;
    let r_gl = m.rect("gnd_l_r", (-g.wx * 0.5, -g.ly * 0.5), (-x_slot_out, g.ly * 0.5));
    let r_gr = m.rect("gnd_r_r", (x_slot_out, -g.ly * 0.5), (g.wx * 0.5, g.ly * 0.5));
    let r_sig = m.rect("cpw_sig_r", (-g.w_sig * 0.5, -half_res), (g.w_sig * 0.5, half_res));
    m.sheet("gnd_l", r_gl, 0.0);
    m.sheet("gnd_r", r_gr, 0.0);
    m.sheet("cpw_sig", r_sig, 0.0);

    m.overlay(&[("si", si), ("vac", vac)]);

    let mut ab_names = Vec::new();
    if with_bridges {
        let half_span = 0.5 * g.span_m;
        for (i, &yc) in g.yc_bridges.iter().enumerate() {
            let name = format!("ab_{i}");
            m.stepped_airbridge(
                &name,
                (-half_span, yc),
                (half_span, yc),
                g.bridge_width_m,
                g.pad_len_m,
                0.0,
                g.deck_height_m,
            );
            ab_names.push(name);
        }
    }

    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "CPW 3D Airbridge", "dim": 3, "h": 260.0e-6, "ephemeral": true }));
    call(&mut e, "set_geometry", json!({ "geometry": m.list }));
    call(&mut e, "add_size", json!({ "sel": "cpw_sig:edge", "h": 45.0e-6 }));
    call(&mut e, "add_size", json!({ "sel": "gnd_l:edge", "h": 65.0e-6 }));
    call(&mut e, "add_size", json!({ "sel": "gnd_r:edge", "h": 65.0e-6 }));
    for ab in &ab_names {
        call(&mut e, "add_size", json!({ "sel": format!("name({ab})"), "h": 25.0e-6 }));
    }
    call(
        &mut e,
        "set_mesh",
        json!({ "h": 260.0e-6, "dz_min": 40.0e-6, "max_z_slabs": 5, "z_growth_ratio": 2.4, "z_coarsen": true, "max_cells": 65000 }),
    );
    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "cavity",
            "order": 2,
            "study_params": { "n_modes": 1, "f_search": 11.0e9, "f_min": 6.0e9 }
        }),
    );
    call(&mut e, "set_material", json!({ "physics": "ems", "region": "si", "material": { "eps_r": 11.45 } }));
    call(&mut e, "set_material", json!({ "physics": "ems", "region": "vac", "material": { "eps_r": 1.0 } }));

    for sh in ["gnd_l", "gnd_r", "cpw_sig"] {
        call(&mut e, "add_condition", json!({ "physics": "ems", "on": sh, "kind": "pec", "params": {} }));
    }
    for ab in &ab_names {
        call(&mut e, "add_condition", json!({ "physics": "ems", "on": ab, "kind": "pec", "params": {} }));
    }

    call(&mut e, "solve_run", json!({ "physics": "ems", "isolate": false }));
    let n_cells = e.result_model("ems").unwrap().mesh().n_cells();
    let res = e.result("ems").unwrap().0;
    let f0 = res.solutions[0].value.expect("cavity fundamental frequency");
    (f0, res.dofs, n_cells, t0.elapsed().as_secs_f64())
}

#[test]
fn phase3_planar_ie_lumped_pi_network_vs_3d_stepped_airbridge_comparison() {
    let g = CpwAirbridgeGeom::default();
    let pi_params = calibrate_airbridge_pi_network(&AirbridgeCalibrationParams::from_stepped_geometry(
        g.bridge_width_m,
        g.deck_height_m,
        g.w_sig,
        g.gap,
        g.span_m,
    ))
    .expect("valid AirbridgeCalibrationParams");

    let (f_25d_0, dofs_25d_0, t_25d_0) = solve_cpw_25d(&g, false, &pi_params);
    let (f_25d_bridge, dofs_25d_br, t_25d_br) = solve_cpw_25d(&g, true, &pi_params);
    let df_25d = f_25d_bridge - f_25d_0;

    let (f_3d_0, dofs_3d_0, cells_3d_0, t_3d_0) = solve_cpw_3d_cavity(&g, false);
    let (f_3d_bridge, dofs_3d_br, cells_3d_br, t_3d_br) = solve_cpw_3d_cavity(&g, true);
    let df_3d = f_3d_bridge - f_3d_0;

    let rel_0 = (f_25d_0 - f_3d_0).abs() / f_3d_0;
    let rel_bridge = (f_25d_bridge - f_3d_bridge).abs() / f_3d_bridge;
    let pull_ratio = df_25d / df_3d;

    eprintln!(
        "Phase3 Airbridge Comparison (2.5D planar_ie PiNetwork vs 3D stepped_airbridge, Nb=2):\n  \
         2.5D Nb=0: f = {:.4} GHz (DOFs={}, {:.2} s) | Nb=2: f = {:.4} GHz (DOFs={}, {:.2} s) | df_25d = {:.2} MHz\n  \
         3D   Nb=0: f = {:.4} GHz (DOFs={}, cells={}, {:.2} s) | Nb=2: f = {:.4} GHz (DOFs={}, cells={}, {:.2} s) | df_3d = {:.2} MHz\n  \
         Abs parity Nb=0: {:.2}% | Abs parity Nb=2: {:.2}% | Pull ratio df_25d / df_3d = {:.3}",
        f_25d_0 * 1e-9,
        dofs_25d_0,
        t_25d_0,
        f_25d_bridge * 1e-9,
        dofs_25d_br,
        t_25d_br,
        df_25d * 1e-6,
        f_3d_0 * 1e-9,
        dofs_3d_0,
        cells_3d_0,
        t_3d_0,
        f_3d_bridge * 1e-9,
        dofs_3d_br,
        cells_3d_br,
        t_3d_br,
        df_3d * 1e-6,
        rel_0 * 100.0,
        rel_bridge * 100.0,
        pull_ratio,
    );

    assert!(df_25d < 0.0, "expected 2.5D PiNetwork airbridges to pull downward, got df_25d = {df_25d}");
    assert!(df_3d < 0.0, "expected 3D stepped_airbridge to pull downward, got df_3d = {df_3d}");
    assert!(rel_bridge < 0.03, "2.5D vs 3D bridged CPW resonance mismatch too large: {:.2}%", rel_bridge * 100.0);
    assert!(
        (0.5..=1.6).contains(&pull_ratio),
        "2.5D vs 3D airbridge frequency pull ratio out of expected quantitative agreement: {pull_ratio:.3}"
    );
}
