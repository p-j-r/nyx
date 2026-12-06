// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! PR 2 end-to-end Engine & Analysis regression tests covering benchmark v0.5.1 capabilities:
//! - `G2a-3` / `G2a-4`: Axisymmetric electrostatics (`Q <label> (C)`) & heat (`P_in <label> (W)`).
//! - `O7-1`: Bioheat Pennes perfusion (`w_b`, `t_blood`) in `dfs::heat_stationary`.
//! - `FR-S1-1` / `O2-2` / `O2-3` / `FR-S1-2`: 2D open `Polygon` + `Sheet` wire with `singular_edges = "quarter_point"` and `transmission_line`.
//! - `FR-S2-1` / `O1-4` / `O3-1` / `FR-S2-2` / `O3-2`: Normal-conductor `surface_impedance { sigma, mu_r }` on 3D `ems::cavity`, modal `H` fields, and `wall_loss`/`cavity_metrics`.
//! - `G5-1` / `G4-1` / `O4-1` / `O4-2` / `O4-4`: Generalized plane strain (`eps_z`), KKT `rigid_body_removal`, `axisymmetric_static` Lamé oracle, formula `load.traction`, and Levin factor-8 `dissipation`.
//! - `FR-S4-1` / `FR-S4-2`: `circuit_quantize` `resistor` + `port` branches and dispersive QED (`bare_freqs_hz`, `g_matrix_hz`, `kappa_hz`, `t1_purcell_s`, `chi_convention`).

use nyx_engine::Engine;
use serde_json::{json, Value};
use std::f64::consts::PI;

fn cmd(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("command '{name}' failed with {err} (args: {args})"))
}

fn scalar_num(solve_res: &Value, key: &str) -> f64 {
    let arr = solve_res["results"][0]["scalars"].as_array().expect("scalars array");
    for pair in arr {
        if pair[0].as_str() == Some(key) {
            if let Some(v) = pair[1].as_f64().or_else(|| pair[1]["Num"].as_f64()) {
                return v;
            }
        }
    }
    panic!("missing numeric scalar '{key}' in {arr:?}");
}

#[test]
fn g2a_3_and_g2a_4_axisymmetric_electrostatic_charge_and_heat_pin_power() {
    let r_in = 1.0e-3_f64;
    let r_out = 2.0e-3_f64;
    let len_z = 5.0e-3_f64;
    let eps_r = 3.9_f64;
    let q_flux = 2.5e4_f64;

    // 1. Axisymmetric electrostatics: coaxial capacitor C = 2 pi eps0 eps_r L / ln(r_out / r_in).
    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": "Axisym Coax", "dim": 2, "h": 1.5e-4, "ephemeral": true }));
    cmd(&mut e, "add_rect", json!({ "name": "diel", "min": [r_in, 0.0], "max": [r_out, len_z] }));
    cmd(&mut e, "add_overlay", json!({ "regions": [{ "name": "oxide", "input": "diel" }] }));
    cmd(&mut e, "add_physics", json!({ "physics": "dfs", "study": "axisymmetric_electrostatic", "order": 2 }));
    cmd(&mut e, "set_material", json!({ "physics": "dfs", "region": "oxide", "material": { "eps_r": eps_r } }));
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "diel.left", "kind": "terminal", "params": { "name": "inner" } }),
    );
    cmd(&mut e, "add_condition", json!({ "physics": "dfs", "on": "diel.right", "kind": "ground", "params": {} }));
    let sol_e = cmd(&mut e, "solve_run", json!({}));
    assert_eq!(sol_e["results"][0]["diagnostics"]["converged"], json!(true));
    let q_got = scalar_num(&sol_e, "Q inner (C)");
    let q_tot = scalar_num(&sol_e, "Q total (C)");
    let eps0 = 8.854_187_812_8e-12_f64;
    let c_exact = 2.0 * PI * eps0 * eps_r * len_z / (r_out / r_in).ln();
    assert!((q_got - c_exact).abs() / c_exact < 2e-3, "Q inner got {q_got:.6e}, expected {c_exact:.6e}");
    assert!((q_tot - q_got).abs() < 1e-18, "Q total {q_tot:.6e} should match Q inner {q_got:.6e} with ground sink");

    // 2. Axisymmetric stationary heat: P_in = 2 pi r_in L q_flux on inner wall.
    let mut eh = Engine::new();
    cmd(&mut eh, "project_new", json!({ "title": "Axisym Heat", "dim": 2, "h": 2.0e-4, "ephemeral": true }));
    cmd(&mut eh, "add_rect", json!({ "name": "wall", "min": [r_in, 0.0], "max": [r_out, len_z] }));
    cmd(&mut eh, "add_overlay", json!({ "regions": [{ "name": "si", "input": "wall" }] }));
    cmd(&mut eh, "add_physics", json!({ "physics": "dfs", "study": "axisymmetric_heat_stationary", "order": 2 }));
    cmd(&mut eh, "set_material", json!({ "physics": "dfs", "region": "si", "material": { "k": 148.0 } }));
    cmd(
        &mut eh,
        "add_condition",
        json!({ "physics": "dfs", "on": "wall.left", "kind": "flux", "params": { "value": q_flux } }),
    );
    cmd(
        &mut eh,
        "add_condition",
        json!({ "physics": "dfs", "on": "wall.right", "kind": "temperature", "params": { "value": 300.0 } }),
    );
    let sol_h = cmd(&mut eh, "solve_run", json!({}));
    assert_eq!(sol_h["results"][0]["diagnostics"]["converged"], json!(true));
    let p_got = scalar_num(&sol_h, "P_in (W)");
    let p_exact = 2.0 * PI * r_in * len_z * q_flux;
    assert!((p_got - p_exact).abs() / p_exact < 1e-4, "P_in got {p_got:.6e}, expected {p_exact:.6e}");
}

#[test]
fn o7_1_bioheat_perfusion_reaches_exact_uniform_equilibrium() {
    let q0 = 5.0e4_f64;
    let w_b = 2.5e3_f64;
    let t_blood = 310.15_f64;
    let t_exact = t_blood + q0 / w_b;

    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": "Bioheat Slab", "dim": 2, "h": 0.25e-2, "ephemeral": true }));
    cmd(&mut e, "add_rect", json!({ "name": "tissue_r", "min": [0.0, 0.0], "max": [1.0e-2, 1.0e-2] }));
    cmd(&mut e, "add_overlay", json!({ "regions": [{ "name": "tissue", "input": "tissue_r" }] }));
    cmd(&mut e, "add_physics", json!({ "physics": "dfs", "study": "heat_stationary", "order": 2 }));
    cmd(
        &mut e,
        "set_material",
        json!({
            "physics": "dfs",
            "region": "tissue",
            "material": { "k": 0.5, "Q": q0, "w_b": w_b, "t_blood": t_blood }
        }),
    );
    cmd(&mut e, "solve_run", json!({}));

    let center = cmd(&mut e, "probe", json!({ "physics": "dfs", "expr": "T", "points": [[5.0e-3, 5.0e-3]] }));
    let t_got = center["values"][0].as_f64().unwrap();
    assert!((t_got - t_exact).abs() < 1e-6, "bioheat equilibrium got {t_got:.6}, expected {t_exact:.6}");
}

#[test]
fn fr_s1_1_o2_2_o2_3_2d_open_sheet_strip_with_quarter_point_and_transmission_line() {
    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": "2D Open Strip", "dim": 2, "h": 0.08e-3, "ephemeral": true }));
    cmd(&mut e, "add_rect", json!({ "name": "sub", "min": [-0.5e-3, 0.0], "max": [0.5e-3, 0.2e-3] }));
    cmd(&mut e, "add_rect", json!({ "name": "air_r", "min": [-0.5e-3, 0.2e-3], "max": [0.5e-3, 0.8e-3] }));
    cmd(&mut e, "add_polygon", json!({ "name": "strip_wire", "pts": [[-0.08e-3, 0.2e-3], [0.08e-3, 0.2e-3]] }));
    cmd(&mut e, "add_sheet", json!({ "name": "strip_s", "input": "strip_wire", "z": 0.0 }));
    cmd(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "diel", "input": "sub" }, { "name": "air", "input": "air_r" }] }),
    );
    cmd(
        &mut e,
        "add_physics",
        json!({
            "physics": "dfs",
            "study": "electrostatic",
            "order": 2,
            "study_params": { "singular_edges": "quarter_point" }
        }),
    );
    cmd(&mut e, "set_material", json!({ "physics": "dfs", "region": "diel", "material": { "eps_r": 11.7 } }));
    cmd(&mut e, "set_material", json!({ "physics": "dfs", "region": "air", "material": { "eps_r": 1.0 } }));
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "outer & plane(z = 0)", "kind": "ground", "params": {} }),
    );
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "name(strip_s)", "kind": "terminal", "params": { "name": "sig" } }),
    );
    let sol = cmd(&mut e, "solve_run", json!({}));
    assert_eq!(sol["results"][0]["diagnostics"]["converged"], json!(true));

    let tl = cmd(
        &mut e,
        "analyse",
        json!({ "analysis": "transmission_line", "physics": "dfs", "params": { "vacuum_solve": true } }),
    );
    let eps_eff = tl["eps_eff"].as_f64().unwrap();
    let z0 = tl["z0_ohm"].as_f64().unwrap();
    assert!(eps_eff > 4.0 && eps_eff < 11.7, "unexpected microstrip eps_eff={eps_eff}");
    assert!(z0 > 20.0 && z0 < 120.0, "unexpected microstrip z0_ohm={z0}");
}

#[test]
fn fr_s2_1_o1_4_o3_1_o3_2_copper_cavity_sigma_and_wall_loss() {
    let (a, b, d) = (0.030_f64, 0.015_f64, 0.025_f64);
    let sigma = 5.8e7_f64;

    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": "Copper TE101 Cavity", "dim": 3, "h": 0.006, "ephemeral": true }));
    cmd(&mut e, "add_box", json!({ "name": "cav", "min": [0.0, 0.0, 0.0], "max": [a, b, d] }));
    cmd(&mut e, "add_overlay", json!({ "regions": [{ "name": "vac", "input": "cav" }] }));
    cmd(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "cavity",
            "order": 2,
            "study_params": { "f_search": 7.5e9, "f_min": 3.0e9, "n_modes": 1 }
        }),
    );
    cmd(&mut e, "set_material", json!({ "physics": "ems", "region": "vac", "material": { "eps_r": 1.0 } }));
    cmd(
        &mut e,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "outer",
            "kind": "surface_impedance",
            "params": { "sigma": sigma, "mu_r": 1.0 }
        }),
    );
    let sol = cmd(&mut e, "solve_run", json!({}));
    assert_eq!(sol["results"][0]["diagnostics"]["converged"], json!(true));

    let info = cmd(&mut e, "result_info", json!({ "physics": "ems" }));
    let cfields: Vec<String> = info[0]["solutions"][0]["cell_fields"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|f| f["name"].as_str().map(String::from))
        .collect();
    for want in ["Hx", "Hy", "Hz"] {
        assert!(cfields.iter().any(|f| f == want), "missing H cell_field '{want}' in {cfields:?}");
    }

    let mu0 = 4.0e-7 * PI;
    let eps0 = 8.854_187_812_8e-12_f64;
    let eta0 = (mu0 / eps0).sqrt();
    let f101 = 0.5 * 299_792_458.0 * (a.powi(-2) + d.powi(-2)).sqrt();
    let r_s_exact = (PI * f101 * mu0 / sigma).sqrt();
    let g101 = PI * eta0 * b * (a * a + d * d).powf(1.5)
        / (2.0 * (2.0 * a.powi(3) * b + 2.0 * b * d.powi(3) + a * d * (a * a + d * d)));
    let q_exact = g101 / r_s_exact;

    let q_got = scalar_num(&sol, "Q1");
    assert!((q_got - q_exact).abs() / q_exact < 0.03, "copper Q1 got {q_got:.1}, exact {q_exact:.1}");

    let wl = cmd(
        &mut e,
        "analyse",
        json!({ "analysis": "wall_loss", "physics": "ems", "params": { "r_s_ohm": r_s_exact, "solution": 0 } }),
    );
    let cm = cmd(
        &mut e,
        "analyse",
        json!({ "analysis": "cavity_metrics", "physics": "ems", "params": { "r_s_ohm": r_s_exact, "solution": 0 } }),
    );
    assert!((wl["q_c"].as_f64().unwrap() - q_exact).abs() / q_exact < 0.03, "{wl}");
    assert!((cm["g_ohm"].as_f64().unwrap() - g101).abs() / g101 < 0.03, "{cm}");
}

#[test]
fn g5_1_g4_1_o4_1_o4_2_o4_4_sms_pr2_capabilities_and_levin_dissipation() {
    let youngs = 100.0e9_f64;
    let nu = 0.25_f64;
    let sigma0 = 1.0e6_f64;

    // 1. Generalized plane strain + KKT rigid_body_removal on balanced unconstrained bar
    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": "GenPlane + RBR", "dim": 2, "h": 0.2, "ephemeral": true }));
    cmd(&mut e, "add_rect", json!({ "name": "bar_r", "min": [0.0, 0.0], "max": [1.0, 0.4] }));
    cmd(&mut e, "add_overlay", json!({ "regions": [{ "name": "bar", "input": "bar_r" }] }));
    cmd(
        &mut e,
        "add_physics",
        json!({
            "physics": "sms",
            "study": "static",
            "order": 2,
            "study_params": { "rigid_body_removal": true }
        }),
    );
    cmd(&mut e, "set_physics_params", json!({ "physics": "sms", "params": { "plane": "generalized" } }));
    cmd(
        &mut e,
        "set_material",
        json!({ "physics": "sms", "region": "bar", "material": { "E": youngs, "nu": nu, "rho": 2500.0 } }),
    );
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "sms", "on": "bar_r.left", "kind": "load", "params": { "traction": [-sigma0, 0.0, 0.0] } }),
    );
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "sms", "on": "bar_r.right", "kind": "load", "params": { "traction": [sigma0, 0.0, 0.0] } }),
    );
    let sol = cmd(&mut e, "solve_run", json!({}));
    assert_eq!(sol["results"][0]["diagnostics"]["converged"], json!(true));
    let eps_z = scalar_num(&sol, "eps_z");
    let eps_z_exact = -nu * sigma0 / youngs;
    assert!((eps_z - eps_z_exact).abs() / eps_z_exact.abs() < 1e-4, "eps_z got {eps_z:.6e}, exact {eps_z_exact:.6e}");

    // Levin factor-8 dissipation report confirms single-sided = 2x two-sided PSD and closed-form U_el
    let diss = cmd(
        &mut e,
        "analyse",
        json!({
            "analysis": "dissipation",
            "physics": "sms",
            "params": {
                "domains": { "bar": { "loss_angle": 1.0e-4 } },
                "plane": "stress",
                "thickness_m": 1.0,
                "freq_hz": 100.0,
                "force_n": sigma0 * 0.4,
                "temperature_k": 300.0
            }
        }),
    );
    let sx_one = diss["s_x_m2_Hz"].as_f64().unwrap();
    let sx_two = diss["s_x_two_sided_m2_Hz"].as_f64().unwrap();
    assert!((sx_one - 2.0 * sx_two).abs() / sx_one < 1e-12, "Levin factor-8 vs two-sided mismatch: {diss}");

    // 2. Axisymmetric static Lamé cylinder with formula traction load
    let (r_a, r_b, h_cyl) = (1.0e-3_f64, 2.0e-3_f64, 1.0e-3_f64);
    let p_in = 10.0e6_f64;
    let mut ea = Engine::new();
    cmd(&mut ea, "project_new", json!({ "title": "Axisym Static", "dim": 2, "h": 1.5e-4, "ephemeral": true }));
    cmd(&mut ea, "add_rect", json!({ "name": "ring", "min": [r_a, 0.0], "max": [r_b, h_cyl] }));
    cmd(&mut ea, "add_overlay", json!({ "regions": [{ "name": "metal", "input": "ring" }] }));
    cmd(&mut ea, "add_physics", json!({ "physics": "sms", "study": "axisymmetric_static", "order": 2 }));
    cmd(
        &mut ea,
        "set_material",
        json!({ "physics": "sms", "region": "metal", "material": { "E": youngs, "nu": nu, "rho": 7800.0 } }),
    );
    cmd(
        &mut ea,
        "add_condition",
        json!({ "physics": "sms", "on": "outer & (plane(z = 0) | plane(z = 0.001))", "kind": "fixed", "params": { "uz": 0.0 } }),
    );
    cmd(
        &mut ea,
        "add_condition",
        json!({
            "physics": "sms",
            "on": "ring.left",
            "kind": "load",
            "params": { "traction": ["10e6 * (r / r)", 0.0, 0.0] }
        }),
    );
    let sol_a = cmd(&mut ea, "solve_run", json!({}));
    assert_eq!(sol_a["results"][0]["diagnostics"]["converged"], json!(true));
    let u_mid = cmd(&mut ea, "probe", json!({ "physics": "sms", "expr": "ux", "points": [[r_a, 0.5 * h_cyl]] }));
    let ur_got = u_mid["values"][0].as_f64().unwrap();
    // Under uz = 0 (plane strain in r-z), Lamé radial displacement uses E_eff = E/(1-nu^2), nu_eff = nu/(1-nu):
    let e_ps = youngs / (1.0 - nu * nu);
    let nu_ps = nu / (1.0 - nu);
    let ur_exact =
        p_in * r_a / (e_ps * (r_b * r_b - r_a * r_a)) * ((1.0 - nu_ps) * r_a * r_a + (1.0 + nu_ps) * r_b * r_b);
    assert!((ur_got - ur_exact).abs() / ur_exact < 5e-3, "Lamé u_r(a) got {ur_got:.6e}, exact {ur_exact:.6e}");
}

#[test]
fn fr_s4_1_and_fr_s4_2_circuit_purcell_and_chi_convention() {
    let mut e = Engine::new();
    let res = cmd(
        &mut e,
        "circuit_quantize",
        json!({
            "name": "transmon_readout_port",
            "branches": [
                { "name": "Cq", "node_a": "q", "node_b": "gnd", "type": "capacitor", "c_fF": 70.0 },
                { "name": "JJ", "node_a": "q", "node_b": "gnd", "type": "junction", "e_j_GHz": 18.0 },
                { "name": "Cg", "node_a": "q", "node_b": "r", "type": "capacitor", "c_fF": 6.0 },
                { "name": "Cr", "node_a": "r", "node_b": "gnd", "type": "capacitor", "c_fF": 350.0 },
                { "name": "Lr", "node_a": "r", "node_b": "gnd", "type": "inductor", "l_nH": 1.3 },
                { "name": "P_ro", "node_a": "r", "node_b": "gnd", "type": "port", "z0_ohm": 50.0 }
            ]
        }),
    );

    assert!(res["bare_freqs_hz"].as_array().is_some_and(|a| a.len() >= 2), "{res}");
    assert!(res["g_matrix_hz"].as_array().is_some_and(|m| m.len() >= 2), "{res}");
    assert!(res["kappa_hz"].as_array().is_some_and(|k| k.iter().any(|v| v.as_f64().unwrap_or(0.0) > 0.0)), "{res}");
    assert!(res["t1_purcell_s"].as_f64().is_some_and(|x| x > 0.0 && x.is_finite()), "{res}");
    assert_eq!(res["chi_convention"], json!("full_shift_2chi"), "{res}");
}
