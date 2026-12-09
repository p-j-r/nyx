// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 2 Stage 2.3 (`2C-engine`) end-to-end `Engine::call` verification suite:
//! - 3D explicit stepped airbridges (`Nb = 2`) vs. mesh-free lumped `PiNetwork` (`cpw_even`)
//!   calibrated via `nyx_physics::lumped::calibrate_airbridge_pi_network`.
//! - Driven `ems::driven` with passive `"parallel"` RLC `lumped_element` + `"pi_network"`
//!   `lumped_branch` unlocking `CircuitRom::of(res).is_some()` and closing `epr`, `hamiltonian`,
//!   and `circuit_quantize(from_fem)` alongside `adaptive_aaa` Foster closure.
//! - `TabulatedSParam` (`.s1p` `# GHz S RI R 50`) in 3D `ems::driven` (`adaptive_aaa`) with passive
//!   `|S11| <= 1 + 1e-6`, finite `p_delivered_w >= 0.0`, and `Error::Unsupported` in `ems::cavity`.

use geom::model::{Model, RegionKind};
use geom::select::Selector;
use nyx_engine::Engine;
use nyx_physics::lumped::{calibrate_airbridge_pi_network, AirbridgeCalibrationParams, BranchModel};
use nyx_physics::{CircuitRom, DrivenPortData, Error};
use serde_json::{json, Value};
use std::f64::consts::PI;

fn call(e: &mut Engine, cmd: &str, args: Value) -> Value {
    e.call(cmd, &args).unwrap_or_else(|err| panic!("{cmd}({args}): {err}"))
}

#[test]
fn phase2_stepped_airbridge_3d_vs_lumped_pi_network_cpw_comparison() {
    // Companion geometry check: instantiate `Model::stepped_airbridge` matching S3.4 dimensions
    let width_m = 40.0e-6;
    let h_bridge_m = 4.0e-6;
    let center_width_m = 40.0e-6;
    let gap_width_m = 25.0e-6;
    let span_m = 150.0e-6;
    let pad_len_m = 40.0e-6;
    let bridge_ys = [-350.0e-6, 350.0e-6];

    {
        let mut gm = Model::new_3d();
        let si = gm.box_("si_box", (-250.0e-6, -1.2e-3, -200.0e-6), (250.0e-6, 1.2e-3, 0.0));
        let air = gm.box_("air_box", (-250.0e-6, -1.2e-3, 0.0), (250.0e-6, 1.2e-3, 200.0e-6));
        let sig_2d = gm.rect("sig_2d", (-20.0e-6, -900.0e-6), (20.0e-6, 900.0e-6));
        gm.sheet("cpw_sig", sig_2d, 0.0);
        gm.overlay(&[("si", si), ("air", air)]);
        for (idx, &yc) in bridge_ys.iter().enumerate() {
            let ab = gm.stepped_airbridge(
                &format!("ab_{idx}"),
                (-0.5 * span_m, yc),
                (0.5 * span_m, yc),
                width_m,
                pad_len_m,
                0.0,
                h_bridge_m,
            );
            assert_eq!(ab.hole_region(&format!("ab_{idx}_pads")).kind, RegionKind::Hole);
        }
        assert!(
            !geom::planar::needs_planar(&gm.list),
            "stepped_airbridge must keep 3D CPW model non-planar (needs_planar == false)"
        );
        let ev = gm.eval(geom::eval::Tier::Complex).expect("evaluate stepped_airbridge model");
        ev.complex().check().expect("valid stepped_airbridge complex");
        let ab0_area: f64 = ev.faces().iter().filter(|f| f.name == "ab_0").map(|f| f.area).sum();
        assert!((ab0_area - span_m * width_m).abs() < 1e-18, "unexpected deck area: {ab0_area:e}");
        let ab0_edges = ev.resolve(&Selector::parse("ab_0:edge").unwrap()).unwrap().set;
        assert!(!ab0_edges.ids.is_empty());
    }

    let cal_model = calibrate_airbridge_pi_network(&AirbridgeCalibrationParams::from_stepped_geometry(
        width_m,
        h_bridge_m,
        center_width_m,
        gap_width_m,
        span_m,
    ))
    .expect("valid airbridge calibration");
    let BranchModel::PiNetwork {
        r_series_ohm,
        l_series_h,
        c_series_f,
        g_shunt_start_s,
        c_shunt_start_f,
        g_shunt_end_s,
        c_shunt_end_f,
    } = cal_model
    else {
        panic!("calibrate_airbridge_pi_network must return BranchModel::PiNetwork");
    };

    #[derive(Clone, Copy)]
    enum AirbridgeMode {
        None,
        Explicit3d,
        LumpedPiNetwork,
    }

    let run_cpw_cavity = |mode: AirbridgeMode| -> (f64, Engine) {
        let mut e = Engine::new();
        call(
            &mut e,
            "project_new",
            json!({ "title": "Phase2 Airbridge Compare", "dim": 3, "h": 180.0e-6, "ephemeral": true }),
        );
        let (w_box, l_box, h_sub, h_air) = (500.0e-6, 2.4e-3, 200.0e-6, 200.0e-6);
        call(
            &mut e,
            "add_box",
            json!({ "name": "si_box", "min": [-w_box / 2.0, -l_box / 2.0, -h_sub], "max": [w_box / 2.0, l_box / 2.0, 0.0] }),
        );
        call(
            &mut e,
            "add_box",
            json!({ "name": "air_box", "min": [-w_box / 2.0, -l_box / 2.0, 0.0], "max": [w_box / 2.0, l_box / 2.0, h_air] }),
        );

        // Open-ended lambda/2 CPW center trace ([-20, 20] um x [-900, 900] um) + ground planes at |x| >= 45 um
        call(&mut e, "add_rect", json!({ "name": "sig_2d", "min": [-20.0e-6, -900.0e-6], "max": [20.0e-6, 900.0e-6] }));
        call(&mut e, "add_sheet", json!({ "name": "cpw_sig", "input": "sig_2d", "z": 0.0 }));
        call(&mut e, "add_rect", json!({ "name": "gl_2d", "min": [-250.0e-6, -1.2e-3], "max": [-45.0e-6, 1.2e-3] }));
        call(&mut e, "add_sheet", json!({ "name": "gnd_l", "input": "gl_2d", "z": 0.0 }));
        call(&mut e, "add_rect", json!({ "name": "gr_2d", "min": [45.0e-6, -1.2e-3], "max": [250.0e-6, 1.2e-3] }));
        call(&mut e, "add_sheet", json!({ "name": "gnd_r", "input": "gr_2d", "z": 0.0 }));

        let mut regions = vec![
            json!({ "name": "si", "input": "si_box", "kind": "Material" }),
            json!({ "name": "air", "input": "air_box", "kind": "Material" }),
        ];

        match mode {
            AirbridgeMode::None => {}
            AirbridgeMode::Explicit3d => {
                // Stepped 3D bridges matching span_m = 150 um (inner posts at |x| = 75 um), pad_len = 40 um,
                // width = 40 um, h_bridge = 4 um
                let x_in = 0.5 * span_m;
                let x_out = x_in + pad_len_m;
                let hw = 0.5 * width_m;
                for (idx, &yc) in bridge_ys.iter().enumerate() {
                    let pl = format!("post_l_{idx}");
                    let pr = format!("post_r_{idx}");
                    let bd = format!("bridge_{idx}");
                    let bd_2d = format!("bridge_2d_{idx}");
                    call(
                        &mut e,
                        "add_box",
                        json!({ "name": pl, "min": [-x_out, yc - hw, 0.0], "max": [-x_in, yc + hw, h_bridge_m] }),
                    );
                    call(
                        &mut e,
                        "add_box",
                        json!({ "name": pr, "min": [x_in, yc - hw, 0.0], "max": [x_out, yc + hw, h_bridge_m] }),
                    );
                    call(
                        &mut e,
                        "add_rect",
                        json!({ "name": bd_2d, "min": [-x_out, yc - hw], "max": [x_out, yc + hw] }),
                    );
                    call(&mut e, "add_sheet", json!({ "name": bd, "input": bd_2d, "z": h_bridge_m }));
                    regions.push(json!({ "name": pl, "input": pl, "kind": "Hole" }));
                    regions.push(json!({ "name": pr, "input": pr, "kind": "Hole" }));
                }
            }
            AirbridgeMode::LumpedPiNetwork => {
                // Mesh-free flat 2D sheets across left+right CPW gaps only: ZERO Hole posts, ZERO elevated decks
                let hw = 0.5 * width_m;
                for (idx, &yc) in bridge_ys.iter().enumerate() {
                    let al_2d = format!("ab_l_2d_{idx}");
                    let ar_2d = format!("ab_r_2d_{idx}");
                    call(
                        &mut e,
                        "add_rect",
                        json!({ "name": al_2d, "min": [-45.0e-6, yc - hw], "max": [-20.0e-6, yc + hw] }),
                    );
                    call(&mut e, "add_sheet", json!({ "name": format!("ab_l_{idx}"), "input": al_2d, "z": 0.0 }));
                    call(
                        &mut e,
                        "add_rect",
                        json!({ "name": ar_2d, "min": [20.0e-6, yc - hw], "max": [45.0e-6, yc + hw] }),
                    );
                    call(&mut e, "add_sheet", json!({ "name": format!("ab_r_{idx}"), "input": ar_2d, "z": 0.0 }));
                }
            }
        }

        call(&mut e, "add_overlay", json!({ "regions": regions }));
        call(&mut e, "add_size", json!({ "sel": "cpw_sig:edge", "h": 35.0e-6 }));
        for &yc in &bridge_ys {
            call(
                &mut e,
                "add_size",
                json!({
                    "sel": format!("in_box([-140e-6, {:.6e}, -10e-6], [140e-6, {:.6e}, 20e-6], touching)", yc - 50.0e-6, yc + 50.0e-6),
                    "h": 25.0e-6
                }),
            );
        }
        call(
            &mut e,
            "set_mesh",
            json!({
                "h": 180.0e-6,
                "dz_min": 4.0e-6,
                "max_z_slabs": 14,
                "z_growth_ratio": 1.65,
                "structured_pml": false
            }),
        );

        call(
            &mut e,
            "add_physics",
            json!({
                "physics": "ems",
                "study": "cavity",
                "order": 1,
                "study_params": { "n_modes": 2, "f_search": 30.0e9, "f_min": 2.0e9 }
            }),
        );
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "si", "material": { "eps_r": 11.45 } }));
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
        for s in ["cpw_sig", "gnd_l", "gnd_r"] {
            call(&mut e, "add_condition", json!({ "physics": "ems", "on": s, "kind": "pec", "params": {} }));
        }

        match mode {
            AirbridgeMode::None => {}
            AirbridgeMode::Explicit3d => {
                for idx in 0..bridge_ys.len() {
                    let bd = format!("bridge_{idx}");
                    call(&mut e, "add_condition", json!({ "physics": "ems", "on": bd, "kind": "pec", "params": {} }));
                    for side in ["l", "r"] {
                        let p = format!("post_{side}_{idx}");
                        let wall_sel = format!("(name({p}.xmin) | name({p}.xmax) | name({p}.ymin) | name({p}.ymax))");
                        call(
                            &mut e,
                            "add_condition",
                            json!({ "physics": "ems", "on": wall_sel, "kind": "pec", "params": {} }),
                        );
                    }
                }
            }
            AirbridgeMode::LumpedPiNetwork => {
                for idx in 0..bridge_ys.len() {
                    call(
                        &mut e,
                        "add_condition",
                        json!({
                            "physics": "ems",
                            "on": format!("name(ab_l_{idx}) | name(ab_r_{idx})"),
                            "kind": "lumped_element",
                            "params": {
                                "name": format!("ab_pi_{idx}"),
                                "topology": "pi_network",
                                "r_series_ohm": r_series_ohm,
                                "l_series_h": l_series_h,
                                "c_series_f": c_series_f,
                                "g_shunt_start_s": g_shunt_start_s,
                                "c_shunt_start_f": c_shunt_start_f,
                                "g_shunt_end_s": g_shunt_end_s,
                                "c_shunt_end_f": c_shunt_end_f,
                                "direction": [1.0, 0.0, 0.0],
                                "mode": "cpw_even"
                            }
                        }),
                    );
                }
            }
        }

        call(&mut e, "solve_run", json!({ "isolate": false }));
        let (res, _) = e.result("ems").unwrap();
        let ev0 = res.solutions[0].eigenvalue.expect("cavity eigenvalue");
        assert_eq!(ev0[1], 0.0, "lossless CPW airbridge cavity must have purely real eigenfrequency");
        (ev0[0], e)
    };

    let (f_0, e_0) = run_cpw_cavity(AirbridgeMode::None);
    let (f_3d, e_3d) = run_cpw_cavity(AirbridgeMode::Explicit3d);
    let (f_lumped, e_lumped) = run_cpw_cavity(AirbridgeMode::LumpedPiNetwork);

    let df_3d = f_3d - f_0;
    let df_lumped = f_lumped - f_0;
    let rel_diff = (f_lumped - f_3d).abs() / f_3d;
    let pull_ratio = df_lumped / df_3d;

    eprintln!(
        "Phase2 Airbridge Comparison (Nb=2): f_0 = {:.6} GHz, f_3d = {:.6} GHz, f_lumped = {:.6} GHz, \
         df_3d = {:.3} MHz, df_lumped = {:.3} MHz, rel_res_err = {:.4}%, pull_ratio = {:.4}, \
         cells(nb0={}, 3d={}, lumped={})",
        f_0 / 1e9,
        f_3d / 1e9,
        f_lumped / 1e9,
        df_3d / 1e6,
        df_lumped / 1e6,
        rel_diff * 100.0,
        pull_ratio,
        e_0.model().unwrap().mesh().n_cells(),
        e_3d.model().unwrap().mesh().n_cells(),
        e_lumped.model().unwrap().mesh().n_cells(),
    );

    assert!(df_3d < 0.0, "3D airbridges must pull CPW resonance downward: df_3d = {df_3d:e}");
    assert!(df_lumped < 0.0, "lumped PiNetwork airbridges must pull CPW resonance downward: df_lumped = {df_lumped:e}");
    assert!(
        rel_diff < 0.015,
        "lumped PiNetwork resonance {f_lumped:e} diverged from 3D {f_3d:e} by {:.3}% (>= 1.5%)",
        rel_diff * 100.0
    );
    assert!(
        (0.80..=1.20).contains(&pull_ratio),
        "pull_ratio = df_lumped / df_3d = {pull_ratio:.4} outside expected physical agreement [0.80, 1.20]"
    );
}

#[test]
fn phase2_lumped_element_circuit_rom_quantization_closure() {
    let build_two_pad_chip = |e: &mut Engine| {
        call(
            e,
            "project_new",
            json!({ "title": "Phase2 Lumped CircuitRom Closure", "dim": 3, "h": 420.0e-6, "ephemeral": true }),
        );
        call(
            e,
            "add_box",
            json!({ "name": "si_box", "min": [-1.4e-3, -1.4e-3, -300.0e-6], "max": [1.4e-3, 1.4e-3, 0.0] }),
        );
        call(
            e,
            "add_box",
            json!({ "name": "air_box", "min": [-1.4e-3, -1.4e-3, 0.0], "max": [1.4e-3, 1.4e-3, 300.0e-6] }),
        );
        call(e, "add_rect", json!({ "name": "pad1_2d", "min": [-600.0e-6, -900.0e-6], "max": [600.0e-6, -100.0e-6] }));
        call(e, "add_sheet", json!({ "name": "res_pad1", "input": "pad1_2d", "z": 0.0 }));
        call(e, "add_rect", json!({ "name": "pad2_2d", "min": [-600.0e-6, 100.0e-6], "max": [600.0e-6, 900.0e-6] }));
        call(e, "add_sheet", json!({ "name": "res_pad2", "input": "pad2_2d", "z": 0.0 }));

        // Non-overlapping gap bridges between res_pad1 and res_pad2 across y in [-100, 100] um
        call(e, "add_rect", json!({ "name": "p1_2d", "min": [-560.0e-6, -100.0e-6], "max": [-420.0e-6, 100.0e-6] }));
        call(e, "add_sheet", json!({ "name": "port1_sheet", "input": "p1_2d", "z": 0.0 }));
        call(e, "add_rect", json!({ "name": "p2_2d", "min": [-340.0e-6, -100.0e-6], "max": [-200.0e-6, 100.0e-6] }));
        call(e, "add_sheet", json!({ "name": "port2_sheet", "input": "p2_2d", "z": 0.0 }));
        call(e, "add_rect", json!({ "name": "rlc_2d", "min": [-120.0e-6, -100.0e-6], "max": [20.0e-6, 100.0e-6] }));
        call(e, "add_sheet", json!({ "name": "rlc_bridge", "input": "rlc_2d", "z": 0.0 }));
        call(e, "add_rect", json!({ "name": "pi_2d", "min": [100.0e-6, -100.0e-6], "max": [240.0e-6, 100.0e-6] }));
        call(e, "add_sheet", json!({ "name": "pi_bridge", "input": "pi_2d", "z": 0.0 }));
        call(e, "add_rect", json!({ "name": "jj_2d", "min": [320.0e-6, -100.0e-6], "max": [460.0e-6, 100.0e-6] }));
        call(e, "add_sheet", json!({ "name": "jj_bridge", "input": "jj_2d", "z": 0.0 }));

        call(
            e,
            "add_overlay",
            json!({ "regions": [{ "name": "si", "input": "si_box" }, { "name": "air", "input": "air_box" }] }),
        );
    };

    let build_feedline_chip = |e: &mut Engine| {
        call(
            e,
            "project_new",
            json!({ "title": "Phase2 AAA Foster Closure", "dim": 3, "h": 420.0e-6, "ephemeral": true }),
        );
        call(
            e,
            "add_box",
            json!({ "name": "si_box", "min": [-1.4e-3, -1.4e-3, -300.0e-6], "max": [1.4e-3, 1.4e-3, 0.0] }),
        );
        call(
            e,
            "add_box",
            json!({ "name": "air_box", "min": [-1.4e-3, -1.4e-3, 0.0], "max": [1.4e-3, 1.4e-3, 300.0e-6] }),
        );
        call(e, "add_rect", json!({ "name": "p1_2d", "min": [-520.0e-6, -1.4e-3], "max": [-340.0e-6, -0.9e-3] }));
        call(e, "add_sheet", json!({ "name": "port1_sheet", "input": "p1_2d", "z": 0.0 }));
        call(e, "add_rect", json!({ "name": "feed_2d", "min": [-520.0e-6, -0.9e-3], "max": [-340.0e-6, 0.9e-3] }));
        call(e, "add_sheet", json!({ "name": "feed_trace", "input": "feed_2d", "z": 0.0 }));
        call(e, "add_rect", json!({ "name": "p2_2d", "min": [-520.0e-6, 0.9e-3], "max": [-340.0e-6, 1.4e-3] }));
        call(e, "add_sheet", json!({ "name": "port2_sheet", "input": "p2_2d", "z": 0.0 }));
        call(e, "add_rect", json!({ "name": "pad1_2d", "min": [-100.0e-6, -0.9e-3], "max": [500.0e-6, -100.0e-6] }));
        call(e, "add_sheet", json!({ "name": "res_pad1", "input": "pad1_2d", "z": 0.0 }));
        call(e, "add_rect", json!({ "name": "pad2_2d", "min": [-100.0e-6, 100.0e-6], "max": [500.0e-6, 0.9e-3] }));
        call(e, "add_sheet", json!({ "name": "res_pad2", "input": "pad2_2d", "z": 0.0 }));
        call(e, "add_rect", json!({ "name": "rlc_2d", "min": [-60.0e-6, -100.0e-6], "max": [60.0e-6, 100.0e-6] }));
        call(e, "add_sheet", json!({ "name": "rlc_bridge", "input": "rlc_2d", "z": 0.0 }));
        call(e, "add_rect", json!({ "name": "pi_2d", "min": [120.0e-6, -100.0e-6], "max": [260.0e-6, 100.0e-6] }));
        call(e, "add_sheet", json!({ "name": "pi_bridge", "input": "pi_2d", "z": 0.0 }));
        call(
            e,
            "add_overlay",
            json!({ "regions": [{ "name": "si", "input": "si_box" }, { "name": "air", "input": "air_box" }] }),
        );
    };

    // 1. PROM driven sweep with BOTH lumped_port (p1, p2) + parallel RLC lumped_element + pi_network lumped_branch
    //    + josephson_junction lumped_branch: confirms `driven.rs` unlocks CircuitRom::is_some()!
    let mut e_prom = Engine::new();
    build_two_pad_chip(&mut e_prom);
    call(
        &mut e_prom,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "driven",
            "order": 1,
            "study_params": {
                "f_min": 3.0e9,
                "f_max": 9.0e9,
                "n_points": 41,
                "sweep_mode": "prom",
                "prom_tol": 1e-3,
                "max_hdm_solves": 4
            }
        }),
    );
    call(&mut e_prom, "set_material", json!({ "physics": "ems", "region": "si", "material": { "eps_r": 11.45 } }));
    call(&mut e_prom, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
    for s in ["res_pad1", "res_pad2"] {
        call(&mut e_prom, "add_condition", json!({ "physics": "ems", "on": s, "kind": "pec", "params": {} }));
    }
    call(
        &mut e_prom,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "port1_sheet",
            "kind": "lumped_port",
            "params": { "name": "p1", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0] }
        }),
    );
    call(
        &mut e_prom,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "port2_sheet",
            "kind": "lumped_port",
            "params": { "name": "p2", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0] }
        }),
    );
    call(
        &mut e_prom,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "rlc_bridge",
            "kind": "lumped_element",
            "params": {
                "name": "rlc_par",
                "topology": "parallel",
                "r_ohm": 5000.0,
                "l_h": 15.0e-9,
                "c_f": 50.0e-15,
                "direction": [0.0, 1.0, 0.0]
            }
        }),
    );
    call(
        &mut e_prom,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "pi_bridge",
            "kind": "lumped_branch",
            "params": {
                "name": "ab_pi",
                "model": "pi_network",
                "start": [190.0e-6, -100.0e-6, 0.0],
                "end": [190.0e-6, 100.0e-6, 0.0],
                "width_m": 140.0e-6,
                "l_series_h": 15.0e-9,
                "c_shunt_start_f": 25.0e-15,
                "c_shunt_end_f": 25.0e-15,
                "mode": "single"
            }
        }),
    );
    call(
        &mut e_prom,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "jj_bridge",
            "kind": "lumped_branch",
            "params": {
                "name": "jj1",
                "model": "josephson_junction",
                "E_j_Hz": 15.0e9,
                "C_j": 2.0e-15,
                "direction": [0.0, 1.0, 0.0]
            }
        }),
    );

    call(&mut e_prom, "solve_run", json!({ "physics": "ems", "isolate": false }));
    let res_prom = e_prom.result("ems").unwrap().0;
    let rom = CircuitRom::of(res_prom)
        .expect("CircuitRom::of must be Some when passive parallel RLC + PiNetwork lumped_element are present");
    assert!(rom.r_dyn > 0 && !rom.k_r.is_empty() && !rom.m_r.is_empty());

    let epr_prom = call(&mut e_prom, "analyse", json!({ "analysis": "epr", "physics": "ems", "params": {} }));
    let eq_err_prom = epr_prom["equipartition_error"].as_f64().unwrap();
    assert!(eq_err_prom < 1e-8, "PROM CircuitRom equipartition_error = {eq_err_prom:e} >= 1e-8");

    let ham_prom = call(
        &mut e_prom,
        "analyse",
        json!({
            "analysis": "hamiltonian",
            "physics": "ems",
            "params": { "basis": "craig_bampton", "port_trunc": 6, "fock_trunc": [3] }
        }),
    );
    let f01_prom = ham_prom["f01_Hz"].as_array().unwrap();
    assert!(!f01_prom.is_empty() && f01_prom[0].as_f64().unwrap().is_finite() && f01_prom[0].as_f64().unwrap() > 0.0);

    let cq_prom = call(
        &mut e_prom,
        "circuit_quantize",
        json!({
            "from_fem": {
                "em_slot": "ems",
                "c_j_included_in_fem": true,
                "f_min_ghz": 1.0,
                "f_max_ghz": 12.0,
                "max_modes": 1
            },
            "basis": { "n_ho_cut": 5, "n_charge_cut": 7, "n_evals": 4 }
        }),
    );
    let cq_f01_prom = cq_prom["spectrum"]["f01_hz"].as_array().unwrap();
    assert!(
        !cq_f01_prom.is_empty()
            && cq_f01_prom[0].as_f64().unwrap().is_finite()
            && cq_f01_prom[0].as_f64().unwrap() > 0.0,
        "{cq_prom}"
    );
    eprintln!(
        "Phase2 PROM CircuitRom closure: r_dyn={}, eq_err={:.3e}, ham_f01={:.4} GHz, cq_f01={:.4} GHz",
        rom.r_dyn,
        eq_err_prom,
        f01_prom[0].as_f64().unwrap() / 1e9,
        cq_f01_prom[0].as_f64().unwrap() / 1e9,
    );

    // 2. Adaptive AAA closure with parallel RLC lumped_element + pi_network lumped_branch -> Foster synthesis
    let mut e_aaa = Engine::new();
    build_feedline_chip(&mut e_aaa);
    call(
        &mut e_aaa,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "driven",
            "order": 1,
            "study_params": {
                "f_min": 3.0e9,
                "f_max": 10.0e9,
                "n_points": 61,
                "sweep_mode": "adaptive_aaa",
                "aaa_tol": 1e-3,
                "max_hdm_solves": 16
            }
        }),
    );
    call(&mut e_aaa, "set_material", json!({ "physics": "ems", "region": "si", "material": { "eps_r": 11.45 } }));
    call(&mut e_aaa, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
    for s in ["feed_trace", "res_pad1", "res_pad2"] {
        call(&mut e_aaa, "add_condition", json!({ "physics": "ems", "on": s, "kind": "pec", "params": {} }));
    }
    call(
        &mut e_aaa,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "port1_sheet",
            "kind": "lumped_port",
            "params": { "name": "p1", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0] }
        }),
    );
    call(
        &mut e_aaa,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "port2_sheet",
            "kind": "lumped_port",
            "params": { "name": "p2", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0] }
        }),
    );
    call(
        &mut e_aaa,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "rlc_bridge",
            "kind": "lumped_element",
            "params": {
                "name": "rlc_par",
                "topology": "parallel",
                "l_h": 15.0e-9,
                "c_f": 50.0e-15,
                "direction": [0.0, 1.0, 0.0]
            }
        }),
    );
    call(
        &mut e_aaa,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "pi_bridge",
            "kind": "lumped_branch",
            "params": {
                "name": "ab_pi",
                "model": "pi_network",
                "start": [190.0e-6, -100.0e-6, 0.0],
                "end": [190.0e-6, 100.0e-6, 0.0],
                "width_m": 140.0e-6,
                "l_series_h": 15.0e-9,
                "c_shunt_start_f": 25.0e-15,
                "c_shunt_end_f": 25.0e-15,
                "mode": "single"
            }
        }),
    );
    call(&mut e_aaa, "solve_run", json!({ "physics": "ems", "isolate": false }));
    let res_aaa = e_aaa.result("ems").unwrap().0;
    let pd = DrivenPortData::of(res_aaa).expect("DrivenPortData present");
    assert_eq!(pd.freqs_hz.len(), 61);
    assert!(pd.hdm_solves <= 16, "expected AAA <= 16 HDM solves, got {}", pd.hdm_solves);

    let epr_aaa = call(
        &mut e_aaa,
        "analyse",
        json!({
            "analysis": "epr",
            "physics": "ems",
            "params": { "ej_hz_override": { "p1": 15.0e9 }, "vf_order": 8 }
        }),
    );
    assert!(epr_aaa["equipartition_error"].as_f64().unwrap() < 1e-8, "{epr_aaa}");

    let ham_aaa = call(
        &mut e_aaa,
        "analyse",
        json!({
            "analysis": "hamiltonian",
            "physics": "ems",
            "params": { "basis": "normal_fock", "ej_hz_override": { "p1": 15.0e9 }, "vf_order": 8 }
        }),
    );
    let f01_aaa = ham_aaa["f01_Hz"].as_array().unwrap();
    assert!(!f01_aaa.is_empty() && f01_aaa[0].as_f64().unwrap() > 0.0, "{ham_aaa}");

    let cq_aaa = call(
        &mut e_aaa,
        "circuit_quantize",
        json!({
            "from_fem": {
                "em_slot": "ems",
                "junctions": [{ "name": "JJ1", "node_a": "p1", "e_j_GHz": 15.0, "c_j_fF": 2.0 }],
                "vf_order": 8,
                "max_modes": 1
            },
            "basis": { "n_charge_cut": 7, "n_ho_cut": 5, "n_evals": 4 }
        }),
    );
    let cq_f01_aaa = cq_aaa["spectrum"]["f01_hz"].as_array().unwrap();
    assert!(!cq_f01_aaa.is_empty() && cq_f01_aaa[0].as_f64().unwrap() > 0.0, "{cq_aaa}");
    eprintln!(
        "Phase2 AAA Foster closure: hdm_solves={}, eq_err={:.3e}, ham_f01={:.4} GHz, cq_f01={:.4} GHz",
        pd.hdm_solves,
        epr_aaa["equipartition_error"].as_f64().unwrap(),
        f01_aaa[0].as_f64().unwrap() / 1e9,
        cq_f01_aaa[0].as_f64().unwrap() / 1e9,
    );
}

#[test]
fn phase2_tabulated_sparam_touchstone_driven_aaa_and_cavity_reject() {
    // Passive 50-Ohm || 60 fF RC network in Touchstone `# GHz S RI R 50` format
    let r_load = 50.0_f64;
    let c_load = 60.0e-15_f64;
    let z0 = 50.0_f64;
    let y0 = 1.0 / z0;
    let mut touchstone = String::from("! Passive 50 Ohm || 60 fF load\n# GHz S RI R 50\n");
    for f_ghz in 1..=10 {
        let f_hz = (f_ghz as f64) * 1.0e9;
        let omega = 2.0 * PI * f_hz;
        let g = 1.0 / r_load;
        let b = omega * c_load;
        // S11 = (Y0 - Y) / (Y0 + Y)
        let num_re = y0 - g;
        let num_im = -b;
        let den_re = y0 + g;
        let den_im = b;
        let den2 = den_re * den_re + den_im * den_im;
        let s_re = (num_re * den_re + num_im * den_im) / den2;
        let s_im = (num_im * den_re - num_re * den_im) / den2;
        touchstone.push_str(&format!("{f_ghz}.0  {s_re:.12e}  {s_im:.12e}\n"));
    }

    let mut e = Engine::new();
    call(
        &mut e,
        "project_new",
        json!({ "title": "Phase2 TabulatedSParam AAA", "dim": 3, "h": 220.0e-6, "ephemeral": true }),
    );
    call(
        &mut e,
        "add_box",
        json!({ "name": "si_box", "min": [-600.0e-6, -600.0e-6, -250.0e-6], "max": [600.0e-6, 600.0e-6, 0.0] }),
    );
    call(
        &mut e,
        "add_box",
        json!({ "name": "air_box", "min": [-600.0e-6, -600.0e-6, 0.0], "max": [600.0e-6, 600.0e-6, 250.0e-6] }),
    );
    call(&mut e, "add_rect", json!({ "name": "pm_2d", "min": [-300.0e-6, -350.0e-6], "max": [300.0e-6, -50.0e-6] }));
    call(&mut e, "add_sheet", json!({ "name": "pad_minus", "input": "pm_2d", "z": 0.0 }));
    call(&mut e, "add_rect", json!({ "name": "pp_2d", "min": [-300.0e-6, 50.0e-6], "max": [300.0e-6, 350.0e-6] }));
    call(&mut e, "add_sheet", json!({ "name": "pad_plus", "input": "pp_2d", "z": 0.0 }));
    call(&mut e, "add_rect", json!({ "name": "port_2d", "min": [-240.0e-6, -50.0e-6], "max": [-60.0e-6, 50.0e-6] }));
    call(&mut e, "add_sheet", json!({ "name": "port_sheet", "input": "port_2d", "z": 0.0 }));
    call(&mut e, "add_rect", json!({ "name": "load_2d", "min": [60.0e-6, -50.0e-6], "max": [240.0e-6, 50.0e-6] }));
    call(&mut e, "add_sheet", json!({ "name": "load_sheet", "input": "load_2d", "z": 0.0 }));
    call(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "si", "input": "si_box" }, { "name": "air", "input": "air_box" }] }),
    );

    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "driven",
            "order": 1,
            "study_params": {
                "f_min": 2.0e9,
                "f_max": 8.0e9,
                "n_points": 13,
                "sweep_mode": "adaptive_aaa",
                "aaa_tol": 1e-3,
                "max_hdm_solves": 12
            }
        }),
    );
    call(&mut e, "set_material", json!({ "physics": "ems", "region": "si", "material": { "eps_r": 11.45 } }));
    call(&mut e, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
    call(&mut e, "add_condition", json!({ "physics": "ems", "on": "pad_minus", "kind": "pec", "params": {} }));
    call(&mut e, "add_condition", json!({ "physics": "ems", "on": "pad_plus", "kind": "pec", "params": {} }));
    call(
        &mut e,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "port_sheet",
            "kind": "lumped_port",
            "params": {
                "name": "p1",
                "Z_0": 50.0,
                "v_source": 1.0,
                "z_source": 50.0,
                "direction": [0.0, 1.0, 0.0]
            }
        }),
    );
    call(
        &mut e,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "load_sheet",
            "kind": "lumped_element",
            "params": {
                "name": "s1p_rc",
                "topology": "tabulated_sparam",
                "touchstone": touchstone,
                "direction": [0.0, 1.0, 0.0]
            }
        }),
    );

    call(&mut e, "solve_run", json!({ "physics": "ems", "isolate": false }));
    let res = e.result("ems").unwrap().0;
    assert!(CircuitRom::of(res).is_none(), "TabulatedSParam must keep CircuitRom disabled");
    let pd = DrivenPortData::of(res).expect("DrivenPortData present");
    assert_eq!(pd.freqs_hz.len(), 13);
    assert!(pd.hdm_solves <= 12, "expected AAA <= 12 HDM solves, got {}", pd.hdm_solves);
    for (k, row) in pd.s_matrix.iter().enumerate() {
        let s11_mag = row[0][0][0].hypot(row[0][0][1]);
        assert!(s11_mag <= 1.0 + 1e-6, "non-passive |S11| = {s11_mag} at freq idx {k}");
    }

    let exc_txt = res
        .scalars
        .iter()
        .find_map(|(k, v)| match v {
            nyx_physics::Scalar::Text(t) if k == "lumped_port_excitation" => Some(t.as_str()),
            _ => None,
        })
        .expect("lumped_port_excitation scalar present");
    let exc_json: Value = serde_json::from_str(exc_txt).expect("valid excitation JSON");
    let p_deliv = exc_json["ports"][0]["p_delivered_w"].as_f64().expect("p_delivered_w present");
    assert!(p_deliv.is_finite() && p_deliv >= 0.0, "expected finite passive p_delivered_w >= 0, got {p_deliv}");
    eprintln!("Phase2 TabulatedSParam (.s1p AAA): hdm_solves={}, p_delivered_w={:.4e}", pd.hdm_solves, p_deliv);

    // Verify `ems::cavity` with `tabulated_sparam` returns Error::Unsupported
    call(
        &mut e,
        "set_study",
        json!({
            "physics": "ems",
            "kind": "cavity",
            "order": 1,
            "params": { "n_modes": 1, "f_search": 5.0e9 }
        }),
    );
    let err = e.call("solve_run", &json!({ "physics": "ems", "isolate": false })).unwrap_err();
    assert!(
        matches!(err, Error::Unsupported(ref msg) if msg.contains("tabulated_sparam")),
        "cavity + tabulated_sparam must return Error::Unsupported, got {err:?}"
    );
}
