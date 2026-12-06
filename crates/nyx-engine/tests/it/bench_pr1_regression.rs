// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! PR 1 end-to-end Engine & Analysis regression tests against v0.5.0 benchmark findings:
//! - BUG-S3-1 / UX-S3-2: extreme-aspect 3 nm S4 oxide stack meshes & solves accurately.
//! - G2a-1 / G2a-6 / G2a-7: concentric 3D cylinder-in-cylinder cap + pure-Robin `far_field` AMG-CG.
//! - G7-1 / G7-2: scale-free 2D & 3D periodic EUV Mo/Si multilayer stacks.
//! - G5 / G4: corrected free-outer plane-strain TSV (+369.72 MPa) and negative-eigenstrain Stoney bow.
//! - O5-1 / O5-2 / H6-2: `add_tag` aliases + positive lossy `Q` and `Im f > 0` (`+i w t` sign).
//! - H2-1 / H2-2: 1D bilayer phononic crystal zone-edge gap via dense small-PBC fallback.
//! - H3-6: pre-stressed `K_sigma` flexural stiffening (`prestress: true` vs unstressed beam).
//! - O1-1 / O1-2 / G6-1: axisymmetric pillbox TM010 + axion form factor `C_010` + 3D cavity `f_min`.
//! - O2-7 / H4-2 / H4-3: `vacuum` material routing + all-insulated adiabatic nanosecond `heat_transient`.
//! - UX-S7-1 / UX-S5-2: under-resolved TLS corner warning + low Fock truncation warning.

use nyx_analysis::epr::{jj_flux_scale, project_rom_modes, C0, EPS0, MU0};
use nyx_engine::Engine;
use nyx_physics::{CircuitRom, RomPort, SolveResult};
use serde_json::{json, Value};
use std::collections::BTreeSet;
use std::f64::consts::PI;

fn cmd(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("command '{name}' failed with {err} (args: {args})"))
}

#[test]
fn bug_s3_1_and_ux_s3_2_thin_3nm_s4_capacitor_meshes_and_solves() {
    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": "S4 3nm Oxide Stack", "dim": 2, "h": 0.4e-6, "ephemeral": true }));
    cmd(&mut e, "add_rect", json!({ "name": "bot", "min": [0.0, 0.0], "max": [1.0e-6, 3.0e-9] }));
    cmd(&mut e, "add_rect", json!({ "name": "top", "min": [0.0, 3.0e-9], "max": [1.0e-6, 100.0e-9] }));
    cmd(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "oxide", "input": "bot" }, { "name": "vac", "input": "top" }] }),
    );
    cmd(&mut e, "add_size", json!({ "name": "thin_oxide", "sel": "region(oxide)", "h": 0.4e-6, "min_layers": 2 }));
    let m = cmd(&mut e, "mesh_build", json!({}));
    let cells = m["mesh"]["cells"].as_u64().unwrap_or(0);
    assert!(cells > 0 && cells < 50_000, "unexpected cell count for 3nm S4 stack: {cells}");

    cmd(&mut e, "add_physics", json!({ "physics": "dfs", "study": "electrostatic", "order": 2 }));
    cmd(&mut e, "set_material", json!({ "physics": "dfs", "region": "oxide", "material": { "eps_r": 10.0 } }));
    cmd(&mut e, "set_material", json!({ "physics": "dfs", "region": "vac", "material": { "eps_r": 1.0 } }));
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "outer & plane(z = 100e-9)", "kind": "potential", "params": { "value": 1.0 } }),
    );
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "outer & plane(z = 0)", "kind": "ground", "params": {} }),
    );
    let s = cmd(&mut e, "solve_run", json!({}));
    assert_eq!(s["results"][0]["diagnostics"]["converged"], json!(true), "{s}");

    let u_ox =
        cmd(&mut e, "integrate", json!({ "physics": "dfs", "region": "oxide", "expr": "0.5 * eps_r * norm2(E)" }))
            ["value"]
            .as_f64()
            .unwrap();
    let u_tot = cmd(&mut e, "integrate", json!({ "physics": "dfs", "expr": "0.5 * eps_r * norm2(E)" }))["value"]
        .as_f64()
        .unwrap();
    let p_got = u_ox / u_tot;
    let p_exact = (3.0 / 10.0) / (3.0 / 10.0 + 97.0 / 1.0);
    assert!((p_got - p_exact).abs() < 1e-4, "S4 3nm series participation mismatch: got {p_got:.8}, exact {p_exact:.8}");
}

#[test]
fn g2a_1_g2a_6_g2a_7_spreading_disk_and_farfield_amg_cg() {
    let mut e = Engine::new();
    let r_src = 5.0e-3;
    let h_src = 2.0e-3;
    let r_slab = 60.0e-3;
    let h_slab = 50.0e-3;
    cmd(
        &mut e,
        "project_new",
        json!({ "title": "G2a Concentric Spreading Disk", "dim": 3, "h": 0.025, "ephemeral": true }),
    );
    cmd(&mut e, "add_cylinder", json!({ "name": "slab", "base": [0.0, 0.0, -h_slab], "r": r_slab, "h": h_slab }));
    cmd(&mut e, "add_cylinder", json!({ "name": "src", "base": [0.0, 0.0, -h_src], "r": r_src, "h": h_src }));
    cmd(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "si", "input": "slab" }, { "name": "heater", "input": "src" }] }),
    );
    cmd(&mut e, "add_size", json!({ "name": "src_fine", "sel": "region(heater)", "h": 0.0018 }));
    cmd(&mut e, "set_mesh", json!({ "h": 0.025, "max_dev": 0.0004 }));
    let m = cmd(&mut e, "mesh_build", json!({}));
    assert!(m["mesh"]["cells"].as_u64().unwrap() > 0, "{m}");

    // Pure-Robin far_field heat_stationary solve (G2a-6 AMG-CG path with fixed.is_empty())
    cmd(&mut e, "add_physics", json!({ "physics": "dfs", "study": "heat_stationary", "order": 1 }));
    cmd(&mut e, "set_physics_params", json!({ "physics": "dfs", "params": { "solver": "iterative" } }));
    cmd(&mut e, "set_material", json!({ "physics": "dfs", "region": "si", "material": { "k": 148.0 } }));
    cmd(&mut e, "set_material", json!({ "physics": "dfs", "region": "heater", "material": { "k": 148.0 } }));
    cmd(
        &mut e,
        "add_condition",
        json!({
            "physics": "dfs",
            "on": "outer & plane(z = 0) & in_box([-0.0051, -0.0051, -1e-4], [0.0051, 0.0051, 1e-4])",
            "kind": "flux",
            "params": { "value": 1.0e5 }
        }),
    );
    cmd(
        &mut e,
        "add_condition",
        json!({
            "physics": "dfs",
            "on": "outer & !plane(z = 0)",
            "kind": "far_field",
            "params": { "order": 1, "decay_power": 1.0, "center": [0.0, 0.0, 0.0], "t_inf": 300.0 }
        }),
    );
    let s = cmd(&mut e, "solve_run", json!({}));
    assert_eq!(s["results"][0]["diagnostics"]["converged"], json!(true), "pure-Robin far_field failed: {s}");

    let v_heater = cmd(&mut e, "integrate", json!({ "physics": "dfs", "region": "heater", "expr": "1.0" }))["value"]
        .as_f64()
        .unwrap();
    let v_exact = PI * r_src * r_src * h_src;
    assert!(
        ((v_heater - v_exact) / v_exact).abs() < 0.05,
        "heater volume mismatch (G2a-1/G2a-7): got {v_heater:e}, exact {v_exact:e}"
    );

    let pr = cmd(&mut e, "probe", json!({ "physics": "dfs", "expr": "T", "points": [[0.0, 0.0, -1.0e-3]] }));
    let t_center = pr["values"][0].as_f64().unwrap();
    assert!(t_center.is_finite() && t_center > 300.0 && t_center < 350.0, "unexpected center T = {t_center}");
}

#[test]
fn g7_1_and_g7_2_euv_mosi_2d_and_3d_periodic_scale_free_mesh() {
    // 1. 2D periodic x1000 scaled EUV Mo/Si stack (G7-1 scale-relative stack tolerance & periodic sync)
    let mut e2 = Engine::new();
    let p = 2.0e-6;
    let d_mo = 2.76e-6;
    let d_si = 4.14e-6;
    cmd(&mut e2, "project_new", json!({ "title": "G7 2D EUV Mo/Si", "dim": 2, "h": 0.6e-6, "ephemeral": true }));
    let mut z = 0.0;
    let mut regs2 = Vec::new();
    cmd(&mut e2, "add_rect", json!({ "name": "sub_r", "min": [0.0, z], "max": [p, z + 4.0e-6] }));
    regs2.push(json!({ "name": "sub", "input": "sub_r" }));
    z += 4.0e-6;
    for k in 0..2 {
        let mo_n = format!("mo{k}");
        let si_n = format!("si{k}");
        cmd(&mut e2, "add_rect", json!({ "name": format!("{mo_n}_r"), "min": [0.0, z], "max": [p, z + d_mo] }));
        regs2.push(json!({ "name": mo_n, "input": format!("{mo_n}_r") }));
        z += d_mo;
        cmd(&mut e2, "add_rect", json!({ "name": format!("{si_n}_r"), "min": [0.0, z], "max": [p, z + d_si] }));
        regs2.push(json!({ "name": si_n, "input": format!("{si_n}_r") }));
        z += d_si;
    }
    cmd(&mut e2, "add_rect", json!({ "name": "vac_r", "min": [0.0, z], "max": [p, z + 4.0e-6] }));
    regs2.push(json!({ "name": "vac", "input": "vac_r" }));
    cmd(&mut e2, "add_overlay", json!({ "regions": regs2 }));
    cmd(
        &mut e2,
        "add_size",
        json!({ "name": "mo_layers", "sel": "region(mo0) | region(mo1)", "h": 0.6e-6, "min_layers": 2 }),
    );
    cmd(
        &mut e2,
        "add_periodic",
        json!({ "name": "px", "sel_a": "outer & plane(x = 0)", "sel_b": format!("outer & plane(x = {p:e})"), "translation": [p, 0.0, 0.0] }),
    );
    let m2 = cmd(&mut e2, "mesh_build", json!({}));
    assert!(m2["mesh"]["cells"].as_u64().unwrap() > 0, "{m2}");
    assert_eq!(m2["warnings"], json!([]), "unexpected 2D Mo/Si warnings: {m2}");

    // 2. 3D periodic x1000 scaled stack (G7-2 3D periodic cell along X & Y)
    let mut e3 = Engine::new();
    cmd(&mut e3, "project_new", json!({ "title": "G7 3D EUV Mo/Si", "dim": 3, "h": 0.8e-6, "ephemeral": true }));
    let mut z3 = 0.0;
    cmd(&mut e3, "add_box", json!({ "name": "sub_b", "min": [0.0, 0.0, z3], "max": [p, p, z3 + 4.0e-6] }));
    z3 += 4.0e-6;
    cmd(&mut e3, "add_box", json!({ "name": "mo_b", "min": [0.0, 0.0, z3], "max": [p, p, z3 + d_mo] }));
    z3 += d_mo;
    cmd(&mut e3, "add_box", json!({ "name": "si_b", "min": [0.0, 0.0, z3], "max": [p, p, z3 + d_si] }));
    z3 += d_si;
    cmd(&mut e3, "add_box", json!({ "name": "vac_b", "min": [0.0, 0.0, z3], "max": [p, p, z3 + 4.0e-6] }));
    cmd(
        &mut e3,
        "add_overlay",
        json!({ "regions": [
            { "name": "sub", "input": "sub_b" },
            { "name": "mo", "input": "mo_b" },
            { "name": "si", "input": "si_b" },
            { "name": "vac", "input": "vac_b" }
        ] }),
    );
    cmd(
        &mut e3,
        "add_periodic",
        json!({ "name": "px", "sel_a": "outer & plane(x = 0)", "sel_b": format!("outer & plane(x = {p:e})"), "translation": [p, 0.0, 0.0] }),
    );
    cmd(
        &mut e3,
        "add_periodic",
        json!({ "name": "py", "sel_a": "outer & plane(y = 0)", "sel_b": format!("outer & plane(y = {p:e})"), "translation": [0.0, p, 0.0] }),
    );
    let m3 = cmd(&mut e3, "mesh_build", json!({}));
    assert!(m3["mesh"]["cells"].as_u64().unwrap() > 0, "{m3}");
}

#[test]
fn g5_free_outer_tsv_and_g4_negative_eigenstrain_stoney() {
    // 1. Corrected G5: Plane-strain Cu TSV in isotropic Si with FREE outer boundary (target p = -369.72 MPa -> sxx = +369.72 MPa)
    let mut e5 = Engine::new();
    let a = 5.0e-6;
    let r_out = 20.0 * a; // 100 um
    cmd(
        &mut e5,
        "project_new",
        json!({ "title": "G5 Free-Outer TSV", "dim": 2, "h": 10.0e-6, "max_dev": 0.2e-6, "ephemeral": true }),
    );
    cmd(&mut e5, "add_rect", json!({ "name": "sq", "min": [0.0, 0.0], "max": [r_out, r_out] }));
    cmd(&mut e5, "add_circle", json!({ "name": "si_c", "center": [0.0, 0.0], "r": r_out }));
    cmd(&mut e5, "add_intersect", json!({ "name": "si_q", "ids": ["sq", "si_c"] }));
    cmd(&mut e5, "add_circle", json!({ "name": "cu_c", "center": [0.0, 0.0], "r": a }));
    cmd(&mut e5, "add_intersect", json!({ "name": "cu_q", "ids": ["sq", "cu_c"] }));
    cmd(
        &mut e5,
        "add_overlay",
        json!({ "regions": [{ "name": "si", "input": "si_q" }, { "name": "cu", "input": "cu_q" }] }),
    );
    cmd(&mut e5, "add_size", json!({ "name": "cu_sz", "sel": "region(cu)", "h": 0.7e-6 }));
    cmd(&mut e5, "set_mesh", json!({ "h": 10.0e-6, "max_dev": 0.25e-6 }));
    cmd(&mut e5, "add_physics", json!({ "physics": "sms", "study": "static", "order": 2 }));
    cmd(
        &mut e5,
        "set_physics_params",
        json!({ "physics": "sms", "params": { "plane": "strain", "thermal": "uniform", "t_ref": 293.15, "temperature": 43.15 } }),
    );
    cmd(
        &mut e5,
        "set_material",
        json!({ "physics": "sms", "region": "cu", "material": { "E": 110.0e9, "nu": 0.35, "alpha": 17.0e-6 } }),
    );
    cmd(
        &mut e5,
        "set_material",
        json!({ "physics": "sms", "region": "si", "material": { "E": 130.0e9, "nu": 0.28, "alpha": 2.3e-6 } }),
    );
    // Symmetry only; outer arc r = R_out MUST remain free!
    cmd(
        &mut e5,
        "add_condition",
        json!({ "physics": "sms", "on": "outer & plane(x = 0)", "kind": "fixed", "params": { "ux": 0.0 } }),
    );
    cmd(
        &mut e5,
        "add_condition",
        json!({ "physics": "sms", "on": "outer & plane(z = 0)", "kind": "fixed", "params": { "uz": 0.0 } }),
    );
    cmd(&mut e5, "solve_run", json!({}));

    let pr5 = cmd(&mut e5, "probe", json!({ "physics": "sms", "expr": "sxx", "points": [[1.5e-6, 1.5e-6]] }));
    let sxx_cu = pr5["values"][0].as_f64().unwrap();
    let sxx_exact = 369.715430e6; // Lamé plane-strain free outer tension (+p)
    let rel5 = (sxx_cu - sxx_exact).abs() / sxx_exact;
    assert!(
        rel5 < 0.015,
        "G5 free-outer plane-strain TSV sxx = {sxx_cu:.3e} Pa (exact {sxx_exact:.3e} Pa, err={:.2}%)",
        rel5 * 100.0
    );

    // 2. Corrected G4: Stoney wafer bow requires NEGATIVE thermal eigenstrain eps* = -sigma_f / E_f (uniaxial beam)
    let run_stoney_2d = |sign: f64| -> f64 {
        let mut e4 = Engine::new();
        let len = 10.0e-3;
        let hs = 775.0e-6;
        let hf = 1.0e-6;
        let e_mod = 130.0e9;
        let sig_f = 1.0e9;
        let eps_mag = sig_f / e_mod;
        cmd(&mut e4, "project_new", json!({ "title": "G4 Stoney", "dim": 2, "h": 0.4e-3, "ephemeral": true }));
        cmd(&mut e4, "add_rect", json!({ "name": "sub_r", "min": [0.0, 0.0], "max": [len, hs] }));
        cmd(&mut e4, "add_rect", json!({ "name": "film_r", "min": [0.0, hs], "max": [len, hs + hf] }));
        cmd(
            &mut e4,
            "add_overlay",
            json!({ "regions": [{ "name": "sub", "input": "sub_r" }, { "name": "film", "input": "film_r" }] }),
        );
        cmd(&mut e4, "add_size", json!({ "name": "film_sz", "sel": "region(film)", "h": 0.4e-3, "min_layers": 2 }));
        cmd(&mut e4, "add_physics", json!({ "physics": "sms", "study": "static", "order": 2 }));
        cmd(
            &mut e4,
            "set_physics_params",
            json!({ "physics": "sms", "params": { "plane": "stress", "thermal": "uniform", "t_ref": 293.15, "temperature": 293.15 + sign * 10.0 } }),
        );
        cmd(
            &mut e4,
            "set_material",
            json!({ "physics": "sms", "region": "sub", "material": { "E": e_mod, "nu": 0.28, "alpha": 0.0 } }),
        );
        cmd(
            &mut e4,
            "set_material",
            json!({ "physics": "sms", "region": "film", "material": { "E": e_mod, "nu": 0.28, "alpha": eps_mag / 10.0 } }),
        );
        cmd(
            &mut e4,
            "add_condition",
            json!({ "physics": "sms", "on": "outer & plane(x = 0)", "kind": "fixed", "params": { "ux": 0.0, "uz": 0.0 } }),
        );
        cmd(&mut e4, "solve_run", json!({}));
        let pr4 = cmd(&mut e4, "probe", json!({ "physics": "sms", "expr": "uz", "points": [[len, 0.5 * hs]] }));
        pr4["values"][0].as_f64().unwrap()
    };

    let uz_tensile = run_stoney_2d(-1.0);
    let uz_wrong_pos = run_stoney_2d(1.0);
    // Beam Stoney: R = E_s h_s^2 / (6 sigma_f h_f) = 13.0135 m, uz(L) = L^2 / (2 R) = 3.84215e-6 m > 0
    let r_beam = 130.0e9 * (775.0e-6f64).powi(2) / (6.0 * 1.0e9 * 1.0e-6);
    let uz_exact = (10.0e-3f64).powi(2) / (2.0 * r_beam);
    assert!(uz_tensile > 0.0, "tensile film (negative eigenstrain) must bow upward (+z), got {uz_tensile:e}");
    assert!(uz_wrong_pos < 0.0, "positive eigenstrain gives opposite compressive bow, got {uz_wrong_pos:e}");
    assert!(
        (uz_tensile - uz_exact).abs() / uz_exact < 0.02,
        "G4 2D Stoney bow mismatch: got {uz_tensile:e}, exact {uz_exact:e}"
    );
}

#[test]
fn o5_1_o5_2_h6_2_tag_sign_consistency_and_positive_lossy_q() {
    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": "O5-1 / O5-2 / H6-2", "dim": 2, "h": 15.0e-6, "ephemeral": true }));
    cmd(&mut e, "add_rect", json!({ "name": "beam_r", "min": [0.0, -5.0e-6], "max": [120.0e-6, 5.0e-6] }));
    cmd(&mut e, "add_rect", json!({ "name": "base_r", "min": [-40.0e-6, -40.0e-6], "max": [0.0, 40.0e-6] }));
    cmd(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "beam", "input": "beam_r" }, { "name": "base", "input": "base_r" }] }),
    );
    // O5-1: both `name` and `tag` alias deliver the boundary tag cleanly
    cmd(&mut e, "add_tag", json!({ "name": "absorb_bot", "sel": "outer & plane(z = -40e-6)" }));
    cmd(&mut e, "add_tag", json!({ "tag": "absorb_left", "sel": "outer & plane(x = -40e-6)" }));

    cmd(
        &mut e,
        "add_physics",
        json!({ "physics": "sms", "study": "eigenfrequency", "order": 2, "study_params": { "n_modes": 4, "f_search": 5.0e6 } }),
    );
    cmd(&mut e, "set_material", json!({ "physics": "sms", "region": "beam", "material": "silicon" }));
    cmd(&mut e, "set_material", json!({ "physics": "sms", "region": "base", "material": "silicon" }));
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "sms", "on": "tag(absorb_bot) | tag(absorb_left) | (outer & plane(z = 40e-6))", "kind": "low_reflecting", "params": {} }),
    );
    let s = cmd(&mut e, "solve_run", json!({}));
    assert_eq!(s["results"][0]["diagnostics"]["converged"], json!(true), "{s}");

    let sms_res = e.result("sms").expect("sms result").0;
    assert!(!sms_res.solutions.is_empty());
    // O5-2 / H6-2: +i omega t damping convention => f_im > 0 and Q > 0
    let mut found_damped = false;
    for sol in &sms_res.solutions {
        let [f_re, f_im] = sol.eigenvalue.expect("eigenvalue");
        if f_re > 1e3 {
            found_damped = true;
            assert!(f_im > 0.0, "expected positive Im f under +i*w*t lossy anchor BC: {f_re} + {f_im}i");
            let q = f_re / (2.0 * f_im);
            assert!(q > 0.0 && q.is_finite(), "expected positive anchor-loss Q: {q}");
        }
    }
    assert!(found_damped, "expected at least one positive-frequency damped mode");
}

#[test]
fn h2_1_and_h2_2_phononic_bilayer_pbc_dense_fallback() {
    let mut e = Engine::new();
    let d1 = 5.0e-3;
    let d2 = 5.0e-3;
    let a = d1 + d2;
    let w = 2.0e-3;
    cmd(
        &mut e,
        "project_new",
        json!({ "title": "H2 1D Bilayer Phononic Crystal", "dim": 2, "h": 2.0e-3, "ephemeral": true }),
    );
    cmd(&mut e, "add_rect", json!({ "name": "l1_r", "min": [0.0, 0.0], "max": [d1, w] }));
    cmd(&mut e, "add_rect", json!({ "name": "l2_r", "min": [d1, 0.0], "max": [a, w] }));
    cmd(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "steel", "input": "l1_r" }, { "name": "epoxy", "input": "l2_r" }] }),
    );
    cmd(
        &mut e,
        "add_periodic",
        json!({ "name": "px", "sel_a": "outer & plane(x = 0)", "sel_b": format!("outer & plane(x = {a:e})"), "translation": [a, 0.0, 0.0] }),
    );
    cmd(
        &mut e,
        "add_physics",
        json!({ "physics": "sms", "study": "eigenfrequency", "order": 2, "study_params": { "n_modes": 6, "f_search": 80.0e3 } }),
    );
    cmd(&mut e, "set_physics_params", json!({ "physics": "sms", "params": { "plane": "strain" } }));
    cmd(
        &mut e,
        "set_material",
        json!({ "physics": "sms", "region": "steel", "material": { "E": 200.0e9, "nu": 0.0, "rho": 7800.0 } }),
    );
    cmd(
        &mut e,
        "set_material",
        json!({ "physics": "sms", "region": "epoxy", "material": { "E": 3.0e9, "nu": 0.0, "rho": 1200.0 } }),
    );
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "sms", "on": "outer & plane(x = 0)", "kind": "periodic", "params": { "dest": format!("outer & plane(x = {a:e})"), "phase": PI } }),
    );
    // Keep strictly 1D longitudinal motion by constraining uz = 0 on top & bottom (nu = 0 means zero Poisson penalty)
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "sms", "on": "outer & (plane(z = 0) | plane(z = 2e-3))", "kind": "fixed", "params": { "uz": 0.0 } }),
    );

    let s = cmd(&mut e, "solve_run", json!({}));
    assert_eq!(s["results"][0]["diagnostics"]["converged"], json!(true), "H2-2 small PBC solve failed: {s}");
    let sms_res = e.result("sms").expect("sms result").0;
    let freqs: Vec<f64> = sms_res.solutions.iter().map(|sol| sol.eigenvalue.expect("eigenvalue")[0]).collect();
    // Exact 1D transfer-matrix X-point longitudinal edges: 38.41 kHz and 155.58 kHz
    assert!(
        freqs.iter().any(|&f| (f - 38.41e3).abs() / 38.41e3 < 0.01),
        "missing gap 1 lower edge ~38.41 kHz: {freqs:?}"
    );
    assert!(
        freqs.iter().any(|&f| (f - 155.58e3).abs() / 155.58e3 < 0.01),
        "missing gap 1 upper edge ~155.58 kHz: {freqs:?}"
    );
}

#[test]
fn h3_6_prestressed_string_k_sigma_stiffening() {
    let run_string = |prestress: bool| -> f64 {
        let mut e = Engine::new();
        let len = 1.0e-3;
        let thick = 0.2e-6;
        cmd(
            &mut e,
            "project_new",
            json!({ "title": "H3 Prestressed String", "dim": 2, "h": 6.0e-6, "ephemeral": true }),
        );
        cmd(&mut e, "add_rect", json!({ "name": "str_r", "min": [0.0, 0.0], "max": [len, thick] }));
        cmd(&mut e, "add_overlay", json!({ "regions": [{ "name": "sin", "input": "str_r" }] }));
        cmd(&mut e, "add_size", json!({ "name": "thin", "sel": "region(sin)", "h": 6.0e-6, "min_layers": 2 }));
        cmd(
            &mut e,
            "add_physics",
            json!({ "physics": "sms", "study": "eigenfrequency", "order": 2, "study_params": { "prestress": prestress, "n_modes": 4 } }),
        );
        cmd(&mut e, "set_physics_params", json!({ "physics": "sms", "params": { "plane": "stress" } }));
        cmd(
            &mut e,
            "set_material",
            json!({
                "physics": "sms",
                "region": "sin",
                "material": { "E": 250.0e9, "nu": 0.25, "rho": 3100.0, "residual_stress": [1.0e9, 0.0, 0.0, 0.0, 0.0, 0.0] }
            }),
        );
        cmd(
            &mut e,
            "add_condition",
            json!({ "physics": "sms", "on": "outer & (plane(x = 0) | plane(x = 1e-3))", "kind": "fixed", "params": { "ux": 0.0, "uz": 0.0 } }),
        );
        let s = cmd(&mut e, "solve_run", json!({}));
        assert_eq!(s["results"][0]["diagnostics"]["converged"], json!(true), "{s}");
        e.result("sms").expect("sms result").0.solutions[0].eigenvalue.expect("eigenvalue")[0]
    };

    let f_unstressed = run_string(false);
    let f_stressed = run_string(true);
    let f_string_exact = 0.5 / 1.0e-3 * (1.0e9 / 3100.0f64).sqrt(); // 283.981 kHz
                                                                    // Clamped-clamped bending mode of 200 nm SiN beam: f1 ~ 1.85 kHz << 284 kHz; tension boundary layer 2/(k_b L) ~ 0.18%
    assert!(f_unstressed < 4.0e3, "unstressed thin beam f1 expected << 284 kHz, got {f_unstressed:.1}");
    assert!(
        (f_stressed - f_string_exact).abs() / f_string_exact < 0.01,
        "H3-6 prestressed string f1 mismatch: got {f_stressed:.1} Hz, exact {f_string_exact:.1} Hz"
    );
}

#[test]
fn o1_1_o1_2_g6_1_pillbox_axisym_form_factor_and_cavity_f_min() {
    // 1. O1 Pillbox TM010: axisym modes sorted ascending, lossless, + axion form factor C_010 = 4/x01^2 = 0.69166
    let mut e1 = Engine::new();
    let a = 88.263e-3;
    let len = 100.0e-3;
    cmd(&mut e1, "project_new", json!({ "title": "O1 Pillbox Cavity", "dim": 2, "h": 6.0e-3, "ephemeral": true }));
    cmd(&mut e1, "add_rect", json!({ "name": "cav_r", "min": [0.0, 0.0], "max": [a, len] }));
    cmd(&mut e1, "add_overlay", json!({ "regions": [{ "name": "vac", "input": "cav_r" }] }));
    cmd(
        &mut e1,
        "add_physics",
        json!({ "physics": "ems", "study": "axisymmetric_modes", "order": 2, "study_params": { "f_search": 1.3e9, "azimuthal_order": 0, "n_modes": 3 } }),
    );
    cmd(&mut e1, "set_material", json!({ "physics": "ems", "region": "vac", "material": "vacuum" }));
    // PEC outer walls (axisymmetric r=0 natural/PMC/axis; PEC on r=a, z=0, z=L)
    cmd(
        &mut e1,
        "add_condition",
        json!({ "physics": "ems", "on": format!("outer & (plane(x = {a:e}) | plane(z = 0) | plane(z = {len:e}))"), "kind": "pec", "params": {} }),
    );
    let s1 = cmd(&mut e1, "solve_run", json!({}));
    assert_eq!(s1["results"][0]["diagnostics"]["converged"], json!(true), "{s1}");
    let ems_res1 = e1.result("ems").expect("ems result").0;
    let mode_freq = |sol: &nyx_physics::Solution| sol.eigenvalue.map(|[r, _]| r).or(sol.value).expect("mode frequency");
    let f0 = mode_freq(&ems_res1.solutions[0]);
    let f1 = mode_freq(&ems_res1.solutions[1]);
    assert!(
        (f0 - 1.3e9).abs() <= (f1 - 1.3e9).abs(),
        "axisymmetric_modes must be sorted by distance to f_search: {f0} vs {f1}"
    );
    assert!((f0 - 1.300e9).abs() / 1.300e9 < 0.002, "pillbox TM010 freq {f0:.6e} Hz vs 1.300 GHz");

    let int_ez = cmd(&mut e1, "integrate", json!({ "physics": "ems", "expr": "`Re Ez`", "revolution": true }))["value"]
        .as_f64()
        .unwrap();
    let int_e2 = cmd(&mut e1, "integrate", json!({ "physics": "ems", "expr": "norm2(E)", "revolution": true }))
        ["value"]
        .as_f64()
        .unwrap();
    let vol = cmd(&mut e1, "integrate", json!({ "physics": "ems", "expr": "1.0", "revolution": true }))["value"]
        .as_f64()
        .unwrap();
    let c_010 = (int_ez * int_ez) / (vol * int_e2);
    let c_exact = 0.69166;
    assert!((c_010 - c_exact).abs() / c_exact < 0.005, "O1 axion form factor C_010 = {c_010:.5} vs {c_exact:.5}");

    // 2. G6-1: 3D power-plane cavity with PEC walls and f_min filtering DC modes
    let mut e6 = Engine::new();
    cmd(&mut e6, "project_new", json!({ "title": "G6 Power Plane Cavity", "dim": 3, "h": 15.0e-3, "ephemeral": true }));
    cmd(&mut e6, "add_box", json!({ "name": "die_b", "min": [0.0, 0.0, 0.0], "max": [100.0e-3, 60.0e-3, 3.0e-3] }));
    cmd(&mut e6, "add_overlay", json!({ "regions": [{ "name": "fr4", "input": "die_b" }] }));
    cmd(
        &mut e6,
        "add_physics",
        json!({ "physics": "ems", "study": "cavity", "order": 2, "study_params": { "f_search": 1.5e9, "f_min": 5.0e8, "n_modes": 4 } }),
    );
    cmd(&mut e6, "set_material", json!({ "physics": "ems", "region": "fr4", "material": { "eps_r": 4.3 } }));
    cmd(&mut e6, "add_condition", json!({ "physics": "ems", "on": "outer", "kind": "pec", "params": {} }));
    let s6 = cmd(&mut e6, "solve_run", json!({}));
    assert_eq!(s6["results"][0]["diagnostics"]["converged"], json!(true), "{s6}");
    let ems_res6 = e6.result("ems").expect("ems result").0;
    let modes6: Vec<f64> = ems_res6.solutions.iter().map(mode_freq).collect();
    assert!(modes6.iter().all(|&f| f >= 5.0e8), "f_min failed to filter DC modes: {modes6:?}");
    let f_tm110 = modes6[0];
    assert!((f_tm110 - 1.404995e9).abs() / 1.404995e9 < 0.005, "G6 TM110 freq {f_tm110:.6e} vs 1.4050e9");
}

#[test]
fn o2_7_h4_2_h4_3_vacuum_and_adiabatic_transient_heat() {
    // 1. O2-7: `vacuum` library material succeeds in dfs::electrostatic, rejects cleanly in dfs::heat_stationary
    let mut e_es = Engine::new();
    cmd(&mut e_es, "project_new", json!({ "title": "O2-7 ES", "dim": 2, "h": 0.25e-3, "ephemeral": true }));
    cmd(&mut e_es, "add_rect", json!({ "name": "vac_r", "min": [0.0, 0.0], "max": [1.0e-3, 0.5e-3] }));
    cmd(&mut e_es, "add_overlay", json!({ "regions": [{ "name": "vac", "input": "vac_r" }] }));
    cmd(&mut e_es, "add_physics", json!({ "physics": "dfs", "study": "electrostatic", "order": 2 }));
    cmd(&mut e_es, "set_material", json!({ "physics": "dfs", "region": "vac", "material": "vacuum" }));
    cmd(
        &mut e_es,
        "add_condition",
        json!({ "physics": "dfs", "on": "outer & plane(z = 0.5e-3)", "kind": "potential", "params": { "value": 1.0 } }),
    );
    cmd(
        &mut e_es,
        "add_condition",
        json!({ "physics": "dfs", "on": "outer & plane(z = 0)", "kind": "ground", "params": {} }),
    );
    let ses = cmd(&mut e_es, "solve_run", json!({}));
    assert_eq!(ses["results"][0]["diagnostics"]["converged"], json!(true), "{ses}");

    let mut e_ht = Engine::new();
    cmd(&mut e_ht, "project_new", json!({ "title": "O2-7 Heat", "dim": 2, "h": 0.25e-3, "ephemeral": true }));
    cmd(&mut e_ht, "add_rect", json!({ "name": "vac_r", "min": [0.0, 0.0], "max": [1.0e-3, 0.5e-3] }));
    cmd(&mut e_ht, "add_overlay", json!({ "regions": [{ "name": "vac", "input": "vac_r" }] }));
    cmd(&mut e_ht, "add_physics", json!({ "physics": "dfs", "study": "heat_stationary", "order": 1 }));
    cmd(&mut e_ht, "set_material", json!({ "physics": "dfs", "region": "vac", "material": "vacuum" }));
    cmd(
        &mut e_ht,
        "add_condition",
        json!({ "physics": "dfs", "on": "outer & plane(z = 0.5e-3)", "kind": "temperature", "params": { "value": 350.0 } }),
    );
    cmd(
        &mut e_ht,
        "add_condition",
        json!({ "physics": "dfs", "on": "outer & plane(z = 0)", "kind": "temperature", "params": { "value": 300.0 } }),
    );
    let err = e_ht.call("solve_run", &json!({})).expect_err("dfs::heat must reject 'vacuum'");
    let emsg = err.to_string();
    assert!(emsg.contains("'k'") || emsg.contains("conductivity"), "unexpected vacuum heat error: {emsg}");

    // 2. H4-2 / H4-3: All-insulated adiabatic nanosecond heat_transient via Engine
    let mut e_tr = Engine::new();
    let tau = 1.1357e-9;
    let q_vol = 1.631e14;
    let rho = 2330.0;
    let cp = 700.0;
    cmd(&mut e_tr, "project_new", json!({ "title": "H4 Adiabatic", "dim": 2, "h": 2.0e-6, "ephemeral": true }));
    cmd(&mut e_tr, "add_rect", json!({ "name": "si_r", "min": [0.0, 0.0], "max": [10.0e-6, 4.0e-6] }));
    cmd(&mut e_tr, "add_overlay", json!({ "regions": [{ "name": "si", "input": "si_r" }] }));
    cmd(
        &mut e_tr,
        "add_physics",
        json!({ "physics": "dfs", "study": "heat_transient", "order": 1, "study_params": { "t_end": tau, "n_out": 4, "t0": "300.0" } }),
    );
    cmd(
        &mut e_tr,
        "set_material",
        json!({ "physics": "dfs", "region": "si", "material": { "k": 148.0, "rho": rho, "Cp": cp, "Q": q_vol } }),
    );
    cmd(
        &mut e_tr,
        "add_condition",
        json!({ "physics": "dfs", "on": "outer & plane(x = 0)", "kind": "flux", "params": { "value": 0.0 } }),
    );
    let str_res = cmd(&mut e_tr, "solve_run", json!({}));
    assert_eq!(str_res["results"][0]["diagnostics"]["converged"], json!(true), "{str_res}");
    let info = cmd(&mut e_tr, "result_info", json!({ "physics": "dfs" }));
    let sols = info[0]["solutions"].as_array().unwrap();
    assert_eq!(sols.len(), 5, "{info}");
    let labels: BTreeSet<String> = sols.iter().map(|s| s["label"].as_str().unwrap().to_string()).collect();
    assert_eq!(labels.len(), 5, "H4-2 nanosecond time labels collided: {sols:?}");

    let t_final =
        cmd(&mut e_tr, "probe", json!({ "physics": "dfs", "expr": "T", "points": [[5.0e-6, 2.0e-6]], "solution": 4 }))
            ["values"][0]
            .as_f64()
            .unwrap();
    let t_exact = 300.0 + (q_vol / (rho * cp)) * tau;
    assert!((t_final - t_exact).abs() / t_exact < 1e-6, "H4-3 adiabatic T = {t_final:.8} vs {t_exact:.8}");
}

#[test]
fn ux_s7_1_and_ux_s5_2_tls_and_fock_truncation_warnings() {
    // 1. UX-S7-1: coarse 2D CPW warns on under-resolved corner singularity without altering participation values
    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": "UX-S7-1 Coarse TLS", "dim": 2, "h": 15.0e-6, "ephemeral": true }));
    cmd(&mut e, "add_rect", json!({ "name": "sub", "min": [-80.0e-6, -60.0e-6], "max": [80.0e-6, 0.0] }));
    cmd(&mut e, "add_rect", json!({ "name": "air", "min": [-80.0e-6, 0.0], "max": [80.0e-6, 60.0e-6] }));
    cmd(&mut e, "add_rect", json!({ "name": "sig", "min": [-5.0e-6, 0.0], "max": [5.0e-6, 0.2e-6] }));
    cmd(&mut e, "add_rect", json!({ "name": "gnd_l", "min": [-60.0e-6, 0.0], "max": [-11.0e-6, 0.2e-6] }));
    cmd(&mut e, "add_rect", json!({ "name": "gnd_r", "min": [11.0e-6, 0.0], "max": [60.0e-6, 0.2e-6] }));
    cmd(
        &mut e,
        "add_overlay",
        json!({ "regions": [
            { "name": "si", "input": "sub", "kind": "Material" },
            { "name": "vac", "input": "air", "kind": "Material" },
            { "name": "sig_c", "input": "sig", "kind": "Hole" },
            { "name": "gnd_lc", "input": "gnd_l", "kind": "Hole" },
            { "name": "gnd_rc", "input": "gnd_r", "kind": "Hole" }
        ] }),
    );
    cmd(&mut e, "add_physics", json!({ "physics": "dfs", "study": "electrostatic", "order": 1 }));
    cmd(&mut e, "set_material", json!({ "physics": "dfs", "region": "si", "material": { "eps_r": 11.45 } }));
    cmd(&mut e, "set_material", json!({ "physics": "dfs", "region": "vac", "material": { "eps_r": 1.0 } }));
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "outer & in_box([-5.1e-6, -1.0e-6, -1.0e-7], [5.1e-6, 1.0e-6, 0.3e-6])", "kind": "terminal", "params": { "name": "trace" } }),
    );
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "outer & (in_box([-60.1e-6, -1.0e-6, -1.0e-7], [-10.9e-6, 1.0e-6, 0.3e-6]) | in_box([10.9e-6, -1.0e-6, -1.0e-7], [60.1e-6, 1.0e-6, 0.3e-6]))", "kind": "ground", "params": {} }),
    );
    cmd(&mut e, "solve_run", json!({}));

    let tls = cmd(
        &mut e,
        "analyse",
        json!({
            "analysis": "tls_participation",
            "physics": "dfs",
            "params": { "t_ma": 2.0e-9, "t_ms": 2.0e-9, "t_sa": 2.0e-9, "eps_ma": 10.0, "eps_ms": 11.45, "eps_sa": 10.0 }
        }),
    );
    assert!(tls["p_ma"].as_f64().unwrap() >= 0.0, "{tls}");
    let warn_str = tls["convergence_check"]["warning"].as_str().unwrap_or("");
    assert!(warn_str.contains("under-resolves"), "UX-S7-1 warning missing on coarse CPW: {tls}");

    // 2. UX-S5-2: HamiltonianAnalysis emits `fock_truncation_warning` on low Fock cutoff without re-solving
    let scale = jj_flux_scale();
    let ej_q = 12.0e9;
    let c_q = 80.0e-15;
    let c_r = 400.0e-15;
    let c_qr = 2.0e-15;
    let w_r = 2.0 * PI * 7.0e9;
    let inv_l_r = w_r * w_r * (c_r + c_qr);
    let z0 = 50.0;
    let b_ro = (2.0 * PI * 1.0e6 * (c_r + c_qr) * z0).sqrt();
    let damp_scale = MU0 * C0 / z0;
    let mut rom = CircuitRom {
        ports: vec![
            RomPort {
                name: "jj".into(),
                kind: "lumped_jj".into(),
                l_j_h: Some(scale / ej_q),
                e_j_hz: Some(ej_q),
                c_j_f: 0.0,
                e_l_hz: None,
                phi_ext_rad: 0.0,
                n_g: 0.0,
                squid_asymmetry: None,
                z0_ohm: None,
                direction: [0.0, 0.0, 1.0],
                formulation: "rank1".into(),
                dc_shunted: None,
            },
            RomPort {
                name: "ro".into(),
                kind: "lumped_port".into(),
                l_j_h: None,
                e_j_hz: None,
                c_j_f: 0.0,
                e_l_hz: None,
                phi_ext_rad: 0.0,
                n_g: 0.0,
                squid_asymmetry: None,
                z0_ohm: Some(z0),
                direction: [1.0, 0.0, 0.0],
                formulation: "rank1".into(),
                dc_shunted: None,
            },
        ],
        r_static: 0,
        r_dyn: 2,
        k_r: vec![vec![0.0, 0.0], vec![0.0, MU0 * inv_l_r]],
        c_r: vec![vec![0.0, 0.0], vec![0.0, damp_scale * b_ro * b_ro]],
        m_r: vec![vec![(c_q + c_qr) / EPS0, -c_qr / EPS0], vec![-c_qr / EPS0, (c_r + c_qr) / EPS0]],
        b_r: vec![vec![1.0, 0.0], vec![0.0, b_ro]],
        c_port_f: vec![],
        modes: vec![],
    };
    rom.modes = project_rom_modes(&rom, &rom.ports).unwrap();
    let dummy = SolveResult { scalars: vec![rom.scalar()], ..Default::default() };
    let out = nyx_analysis::hamiltonian_with_params(&dummy, &json!({ "basis": "normal_fock", "fock_trunc": [4, 4] }))
        .expect("hamiltonian analysis");
    let v = out.to_json();
    assert_eq!(v["fock_truncation_adequate"], json!(false), "{v}");
    assert!(
        out.fock_truncation_warning.as_deref().is_some_and(|s| s.contains("fock_trunc")),
        "UX-S5-2 warning missing: {v}"
    );
}
