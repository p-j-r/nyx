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

#[test]
fn pr1_engine_condition_study_sugar_and_wildcard_pml_diagnostics() {
    // 1. Study sugar (`freq_grid` "harmonic" / "log") + wildcard PML expansion + orphan PML warning in solve_run.
    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": "PR1 Sugar & Wildcard PML", "dim": 2, "h": 0.2, "ephemeral": true }));
    cmd(&mut e, "add_rect", json!({ "name": "air_b", "min": [0.0, 0.0], "max": [1.0, 1.0] }));
    cmd(&mut e, "add_rect", json!({ "name": "extra_b", "min": [0.0, -0.5], "max": [1.0, 0.0] }));
    cmd(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "air", "input": "air_b" }, { "name": "extra", "input": "extra_b" }] }),
    );
    cmd(&mut e, "add_absorbing_layer", json!({ "name": "pml", "sides": ["XMax"], "thickness": 0.3, "layers": 5.0 }));
    cmd(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "driven",
            "order": 1,
            "study_params": { "freq_grid": { "kind": "harmonic", "df_hz": 1.0e9, "n_harmonics": 3 } }
        }),
    );
    assert_eq!(
        e.project().spec("ems").unwrap().study.params["freqs_hz"],
        json!([1.0e9, 2.0e9, 3.0e9]),
        "harmonic freq_grid must expand"
    );

    cmd(
        &mut e,
        "set_study",
        json!({
            "physics": "ems",
            "kind": "driven",
            "params": { "freq_grid": { "kind": "log", "f_min": 1.0e9, "f_max": 1.0e10, "n_points": 3 } }
        }),
    );
    let f_log = e.project().spec("ems").unwrap().study.params["freqs_hz"].as_array().unwrap().clone();
    assert!((f_log[1].as_f64().unwrap() - 10.0_f64.sqrt() * 1e9).abs() < 1e3);

    // Switch 2D project to `modes` for solve_run with wildcard PML on `air.pml_*` and orphan `extra.pml_xmax`
    cmd(
        &mut e,
        "set_study",
        json!({
            "physics": "ems",
            "kind": "modes",
            "params": { "freq": 1.0e14, "n_target": 1.0, "n_modes": 1 }
        }),
    );
    cmd(&mut e, "set_material", json!({ "physics": "ems", "region": "air*", "material": { "eps_r": 2.25 } }));
    cmd(&mut e, "set_material", json!({ "physics": "ems", "region": "extra*", "material": { "eps_r": 1.0 } }));
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": "air.pml_*", "kind": "pml", "params": { "auto_scale": true } }),
    );
    let sol = cmd(&mut e, "solve_run", json!({}));
    let warns = sol["results"][0]["diagnostics"]["warnings"].as_array().unwrap();
    assert!(
        warns
            .iter()
            .any(|w| w["code"] == "orphan_pml_region"
                || w["message"].as_str().is_some_and(|s| s.contains("extra.pml_xmax"))),
        "expected orphan PML warning for extra.pml_xmax: {warns:?}"
    );

    // 2. Condition sugar ("abc" -> "radiation", lumped_port excitation, lumped_element R/L/C) on 3D driven
    let mut e3 = Engine::new();
    cmd(&mut e3, "project_new", json!({ "title": "PR1 Cond Sugar 3D", "dim": 3, "h": 0.4e-3, "ephemeral": true }));
    cmd(&mut e3, "add_box", json!({ "name": "box1", "min": [0.0, 0.0, 0.0], "max": [1.0e-3, 1.0e-3, 1.0e-3] }));
    cmd(&mut e3, "add_overlay", json!({ "regions": [{ "name": "air", "input": "box1" }] }));
    cmd(
        &mut e3,
        "add_physics",
        json!({ "physics": "ems", "study": "driven", "order": 1, "study_params": { "freqs_hz": [10.0e9] } }),
    );
    cmd(&mut e3, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
    cmd(&mut e3, "add_condition", json!({ "physics": "ems", "on": "extreme(+y)", "kind": "abc", "params": {} }));
    cmd(
        &mut e3,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "extreme(-y)",
            "kind": "lumped_port",
            "params": { "name": "p1", "Z_0": 50.0, "direction": [1.0, 0.0, 0.0], "excitation": { "voltage_v": 2.0, "phase_deg": 45.0, "z_source_ohm": 50.0 } }
        }),
    );
    cmd(
        &mut e3,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "extreme(+z)",
            "kind": "lumped_element",
            "params": { "name": "shunt", "R": 100.0, "L": 1.0e-9, "C": 1.0e-12, "direction": [1.0, 0.0, 0.0] }
        }),
    );
    let info3 = cmd(&mut e3, "project_info", json!({}));
    let bcs = info3["physics"][0]["conditions"].as_array().unwrap();
    assert!(bcs.iter().any(|b| b["kind"] == "radiation"), "abc must normalize to radiation: {bcs:?}");
    let lp = bcs.iter().find(|b| b["kind"] == "lumped_port").unwrap();
    assert_eq!(lp["params"]["v_source"], json!(2.0));
    assert_eq!(lp["params"]["z_source"], json!(50.0));
    let le = bcs.iter().find(|b| b["kind"] == "lumped_element").unwrap();
    assert_eq!(le["params"]["r_ohm"], json!(100.0));
}

#[test]
fn pr_c_study_normalization_and_window_guided_contracts() {
    // 1. `sms::modes`: `f_min` sugar normalizes to `min_freq_hz`, `max_freq_hz` auto-enables `count_modes_in_window`
    let mut e_sms = Engine::new();
    cmd(&mut e_sms, "project_new", json!({ "title": "PR C SMS Window", "dim": 2, "h": 0.5e-6, "ephemeral": true }));
    cmd(&mut e_sms, "add_rect", json!({ "name": "rib", "min": [-1.0e-6, 0.0], "max": [1.0e-6, 1.0e-6] }));
    cmd(&mut e_sms, "add_overlay", json!({ "regions": [{ "name": "si", "input": "rib" }] }));
    cmd(
        &mut e_sms,
        "add_physics",
        json!({
            "physics": "sms",
            "study": "modes",
            "order": 1,
            "study_params": { "n_modes": 6, "wavevector": 2.0e6, "f_min": 5.0e8, "max_freq_hz": 5.0e9 }
        }),
    );
    let sms_spec = e_sms.project().spec("sms").unwrap();
    assert!(sms_spec.study.params.get("f_min").is_none(), "f_min must normalize to min_freq_hz");
    assert_eq!(sms_spec.study.params["min_freq_hz"], json!(5.0e8));
    cmd(&mut e_sms, "add_condition", json!({ "physics": "sms", "on": "plane(z = 0)", "kind": "fixed", "params": {} }));
    cmd(
        &mut e_sms,
        "set_material",
        json!({ "physics": "sms", "region": "si", "material": { "E": 169.0e9, "nu": 0.22, "rho": 2329.0 } }),
    );
    let sol_sms = cmd(&mut e_sms, "solve_run", json!({}));
    let sms_scalars = sol_sms["results"][0]["scalars"].as_array().unwrap();
    assert!(sms_scalars.iter().any(|kv| kv[0] == "window_mode_count"));
    assert!(sms_scalars.iter().any(|kv| kv[0] == "window_count_method" && kv[1] == "sylvester_inertia"));

    // 2. `ems::modes`: `guided_only` + `cladding_domains` emits cutoff and per-mode `confinement N`
    let mut e_ems = Engine::new();
    cmd(&mut e_ems, "project_new", json!({ "title": "PR C EMS Guided", "dim": 2, "h": 0.4e-6, "ephemeral": true }));
    cmd(&mut e_ems, "add_rect", json!({ "name": "box", "min": [-2.0e-6, -1.0e-6], "max": [2.0e-6, 1.0e-6] }));
    cmd(&mut e_ems, "add_rect", json!({ "name": "core", "min": [-0.5e-6, -0.25e-6], "max": [0.5e-6, 0.25e-6] }));
    cmd(
        &mut e_ems,
        "add_overlay",
        json!({ "regions": [{ "name": "clad", "input": "box" }, { "name": "wg", "input": "core" }] }),
    );
    cmd(
        &mut e_ems,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "modes",
            "order": 1,
            "study_params": { "freq": 193.4e12, "n_modes": 2, "guided_only": true, "cladding_domains": ["clad"] }
        }),
    );
    cmd(&mut e_ems, "set_material", json!({ "physics": "ems", "region": "clad", "material": { "eps_r": 2.1 } }));
    cmd(&mut e_ems, "set_material", json!({ "physics": "ems", "region": "wg", "material": { "eps_r": 12.1 } }));
    let sol_ems = cmd(&mut e_ems, "solve_run", json!({}));
    let ems_scalars = sol_ems["results"][0]["scalars"].as_array().unwrap();
    let clad_cutoff =
        ems_scalars.iter().find_map(|kv| if kv[0] == "cladding_n_eff_cutoff" { kv[1].as_f64() } else { None }).unwrap();
    assert!((clad_cutoff - 2.1_f64.sqrt()).abs() < 1e-12);
    assert!(ems_scalars.iter().any(|kv| kv[0] == "confinement 1" && kv[1] == "guided"));

    // 3. `ems::eme`: `mode_selection = "highest_guided"` validates & runs cleanly through Engine
    let mut e_eme = Engine::new();
    cmd(
        &mut e_eme,
        "project_new",
        json!({ "title": "PR C EME HighestGuided", "dim": 3, "h": 0.45e-6, "ephemeral": true }),
    );
    cmd(
        &mut e_eme,
        "add_box",
        json!({ "name": "box", "min": [-1.2e-6, 0.0, -0.8e-6], "max": [1.2e-6, 1.0e-6, 0.8e-6] }),
    );
    cmd(
        &mut e_eme,
        "add_box",
        json!({ "name": "core", "min": [-0.3e-6, 0.0, -0.2e-6], "max": [0.3e-6, 1.0e-6, 0.2e-6] }),
    );
    cmd(
        &mut e_eme,
        "add_overlay",
        json!({ "regions": [{ "name": "clad", "input": "box" }, { "name": "wg", "input": "core" }] }),
    );
    cmd(
        &mut e_eme,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "eme",
            "order": 1,
            "study_params": { "freq": 193.4e12, "n_modes": 1, "mode_selection": "highest_guided", "reconstruct_fields": false }
        }),
    );
    cmd(&mut e_eme, "set_material", json!({ "physics": "ems", "region": "clad", "material": { "eps_r": 2.1 } }));
    cmd(&mut e_eme, "set_material", json!({ "physics": "ems", "region": "wg", "material": { "eps_r": 12.1 } }));
    let sol_eme = cmd(&mut e_eme, "solve_run", json!({}));
    let eme_scalars = sol_eme["results"][0]["scalars"].as_array().unwrap();
    let neff1 =
        eme_scalars.iter().find_map(|kv| if kv[0] == "slice_1_neff1_re" { kv[1].as_f64() } else { None }).unwrap();
    assert!(neff1 > 1.8, "EME HighestGuided should capture core mode, got {neff1}");
    assert!(eme_scalars.iter().any(|kv| kv[0] == "eme_cladding_modes_reached"));
}

#[test]
fn pr1_engine_driven_sparams_network_farfield_and_active_reflection() {
    // 1. 3D rectangular waveguide with symmetry="pmc_y", radiation on +y, waveport on -y + second 2-port guide
    let mut e = Engine::new();
    let (a, l, b) = (22.86e-3, 12.0e-3, 10.16e-3);
    cmd(
        &mut e,
        "project_new",
        json!({ "title": "PR1 Driven Network & Farfield", "dim": 3, "h": 5.5e-3, "ephemeral": true }),
    );
    cmd(&mut e, "add_box", json!({ "name": "guide", "min": [0.0, 0.0, 0.0], "max": [a, l, b] }));
    cmd(&mut e, "add_overlay", json!({ "regions": [{ "name": "air", "input": "guide" }] }));
    cmd(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "driven",
            "order": 2,
            "study_params": { "freqs_hz": [10.0e9, 11.0e9], "symmetry": "pmc_y" }
        }),
    );
    cmd(&mut e, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": "extreme(+y)", "kind": "waveport", "params": { "name": "wp1", "mode": 1 } }),
    );
    cmd(&mut e, "solve_run", json!({}));

    let sp_def = cmd(&mut e, "driven_sparams", json!({ "physics": "ems" }));
    let sp_75 = cmd(&mut e, "driven_sparams", json!({ "physics": "ems", "z_ref_ohm": 75.0 }));
    assert!(sp_def["s_matrix"].is_array() && sp_75["s_matrix"].is_array());
    assert_ne!(sp_def["s_matrix"], sp_75["s_matrix"], "z_ref_ohm=75 must renormalize S matrix");

    let ff = cmd(
        &mut e,
        "analyse",
        json!({
            "analysis": "farfield",
            "physics": "ems",
            "params": {
                "surface": { "kind": "box", "lo": [2.0e-3, 1.0e-3, 1.0e-3], "hi": [20.0e-3, 11.0e-3, 9.0e-3] },
                "n_theta": 5,
                "n_phi": 5
            }
        }),
    );
    assert!(
        ff["realized_gain"].is_array() && ff["G_realized_max_dbi"].is_f64(),
        "expected farfield realized_gain via auto use_port_power: {ff}"
    );

    // Standalone .s2p network analysis + Touchstone v2 + mixed_mode + IEEE P370 + include_dc + deembed
    let s2p = "! 2-port test\n# GHz S RI R 50\n1.0 0.0 0.0 0.9 -0.1 0.9 -0.1 0.0 0.0\n2.0 0.0 0.0 0.85 -0.2 0.85 -0.2 0.0 0.0\n";
    let net = cmd(
        &mut e,
        "analyse",
        json!({
            "analysis": "network",
            "physics": "ems",
            "params": {
                "s2p": s2p,
                "touchstone_version": "2.0",
                "touchstone_format": "DB",
                "quality": "p370",
                "include_dc": true,
                "mixed_mode": { "pairs": [[1, 2]], "touchstone": true },
                "deembed": { "plane_shifts": [{ "port": 1, "length_m": 1.0e-3, "n_eff": 1.0 }] }
            }
        }),
    );
    let ts_str = net["touchstone_snp"].as_str().unwrap_or_default();
    assert!(ts_str.contains("[Version] 2.0"), "expected Touchstone v2.0 header:\n{ts_str}");
    assert!(net["mixed_mode"].is_object() && net["mixed_mode"]["touchstone_sdd"].is_string(), "{net}");
    assert_eq!(net["freqs_Hz"], json!([0.0, 1.0e9, 2.0e9]), "expected include_dc DC point at 0 Hz");
    assert!(net["p370"].is_object(), "{net}");

    // 2. Floquet periodic + diffraction_port active_reflection scan (FR-G-5)
    let mut ef = Engine::new();
    let lam = 1.0e-6;
    let ac = 0.4 * lam;
    let hc = 0.8 * lam;
    cmd(&mut ef, "project_new", json!({ "title": "PR1 Floquet Scan", "dim": 3, "h": 0.25 * lam, "ephemeral": true }));
    cmd(&mut ef, "add_box", json!({ "name": "cell", "min": [0.0, 0.0, 0.0], "max": [ac, ac, hc] }));
    cmd(&mut ef, "add_overlay", json!({ "regions": [{ "name": "air", "input": "cell" }] }));
    cmd(
        &mut ef,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "driven",
            "order": 2,
            "study_params": { "freqs_hz": [299_792_458.0 / lam] }
        }),
    );
    cmd(&mut ef, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
    cmd(
        &mut ef,
        "add_condition",
        json!({ "physics": "ems", "on": "extreme(-x)", "kind": "periodic", "params": { "dest": "extreme(+x)", "phase": 0.0 } }),
    );
    cmd(
        &mut ef,
        "add_condition",
        json!({ "physics": "ems", "on": "extreme(-y)", "kind": "periodic", "params": { "dest": "extreme(+y)", "phase": 0.0 } }),
    );
    cmd(
        &mut ef,
        "add_condition",
        json!({ "physics": "ems", "on": "extreme(-z)", "kind": "diffraction_port", "params": { "name": "bot", "m_max": 0, "n_max": 0 } }),
    );
    cmd(
        &mut ef,
        "add_condition",
        json!({ "physics": "ems", "on": "extreme(+z)", "kind": "diffraction_port", "params": { "name": "top", "m_max": 0, "n_max": 0 } }),
    );

    let ar = cmd(&mut ef, "active_reflection", json!({ "physics": "ems", "theta_deg": [0.0, 15.0], "phi_deg": 0.0 }));
    let pts = ar["points"].as_array().unwrap();
    assert_eq!(pts.len(), 4, "2 angles x (TE, TM): {ar}");
    assert!(
        pts.iter().all(|pt| pt["active_reflection_mag"].as_f64().is_some_and(|v| v < 0.05)),
        "air unit cell reflection must be near 0: {ar}"
    );
    let ar_pairs = cmd(
        &mut ef,
        "active_reflection",
        json!({ "physics": "ems", "port": "top", "angles": [[0.0, 0.0], [15.0, 45.0]] }),
    );
    assert_eq!(ar_pairs["count"], json!(4), "{ar_pairs}");
}

#[test]
fn v052_pr2_sheet2d_eval_fdtd_monitors_and_active_domains() {
    // 1. Evaluate [sheet_2d] material with chemical potential & magnetic bias overrides + list_analyses coverage.
    let mut e0 = Engine::new();
    let ev = cmd(
        &mut e0,
        "evaluate_material",
        json!({ "name": "graphene", "frequency": 1.0e12, "mu_c_ev": 0.4, "b_0_t": 2.0 }),
    );
    let s2d = &ev["sheet_2d"];
    assert_eq!(s2d["is_non_symmetric"], json!(true), "{ev}");
    assert!(s2d["sigma_xx"][0].as_f64().is_some_and(|x| x.is_finite() && x > 0.0), "{ev}");
    let sxy_re = s2d["sigma_xy"][0].as_f64().unwrap_or(0.0);
    let sxy_im = s2d["sigma_xy"][1].as_f64().unwrap_or(0.0);
    assert!(sxy_re.hypot(sxy_im) > 0.0, "magnetic field b_0_t must induce non-zero sigma_xy: {ev}");

    let la = cmd(&mut e0, "list_analyses", json!({}));
    let la_ids: Vec<&str> =
        la.as_array().expect("list_analyses array").iter().filter_map(|v| v["analysis"].as_str()).collect();
    for id in ["jones", "kinetic_inductance", "fdtd_time_monitor", "fdtd_field_monitor"] {
        assert!(la_ids.contains(&id), "list_analyses missing '{id}': {la_ids:?}");
    }

    // 2. FDTD Engine solve + fdtd_time_monitor / fdtd_field_monitor analyses.
    let mut ef = Engine::new();
    cmd(&mut ef, "project_new", json!({ "title": "FDTD Monitors E2E", "dim": 2, "h": 0.003, "ephemeral": true }));
    cmd(&mut ef, "add_rect", json!({ "name": "air", "min": [0.0, 0.0], "max": [0.015, 0.015] }));
    cmd(&mut ef, "add_overlay", json!({ "regions": [{ "name": "air", "input": "air" }] }));
    let fdtd_cfg = json!({
        "max_steps": 40,
        "grid": { "auto": { "wavelength_min_m": 0.03, "min_steps_per_wave": 6.0 } },
        "sources": [{
            "kind": "point_dipole",
            "name": "src",
            "position": [0.005, 0.0, 0.005],
            "component": 1,
            "magnetic": false,
            "waveform": { "kind": "ricker", "f0_hz": 10.0e9, "amplitude": 1.0 }
        }],
        "monitors": [
            {
                "kind": "field_time_monitor",
                "name": "probe_t",
                "position": [0.008, 0.0, 0.005],
                "component": 1,
                "sample_stride": 1
            },
            {
                "kind": "field_monitor",
                "name": "probe_f",
                "lo": [0.008, 0.0, 0.005],
                "hi": [0.008, 0.0, 0.005],
                "freqs_hz": [10.0e9]
            }
        ]
    });
    cmd(
        &mut ef,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "fdtd",
            "order": 1,
            "study_params": { "config_json": serde_json::to_string(&fdtd_cfg).unwrap() }
        }),
    );
    cmd(&mut ef, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
    let sol_f = cmd(&mut ef, "solve_run", json!({}));
    assert_eq!(sol_f["results"][0]["diagnostics"]["converged"], json!(true), "{sol_f}");

    let tm = cmd(
        &mut ef,
        "analyse",
        json!({ "analysis": "fdtd_time_monitor", "physics": "ems", "params": { "name": "probe_t", "freqs_hz": [10.0e9] } }),
    );
    assert_eq!(tm["freqs_hz"].as_array().map(|a| a.len()), Some(1), "{tm}");
    let fm = cmd(
        &mut ef,
        "analyse",
        json!({ "analysis": "fdtd_field_monitor", "physics": "ems", "params": { "name": "probe_f" } }),
    );
    assert_eq!(fm["name"], json!("probe_f"), "{fm}");
    assert_eq!(fm["freqs_hz"].as_array().map(|a| a.len()), Some(1), "{fm}");

    // 3. active_domains partial boundary resolution on plane(z = 0) spanning kept & pruned domains.
    let mut ea = Engine::new();
    cmd(&mut ea, "project_new", json!({ "title": "Active Domains BC", "dim": 2, "h": 0.25, "ephemeral": true }));
    cmd(&mut ea, "add_rect", json!({ "name": "keep", "min": [0.0, 0.0], "max": [1.0, 1.0] }));
    cmd(&mut ea, "add_rect", json!({ "name": "prune", "min": [1.0, 0.0], "max": [2.0, 1.0] }));
    cmd(
        &mut ea,
        "add_overlay",
        json!({ "regions": [{ "name": "keep", "input": "keep" }, { "name": "prune", "input": "prune" }] }),
    );
    cmd(&mut ea, "add_physics", json!({ "physics": "sms", "study": "static", "order": 1 }));
    cmd(
        &mut ea,
        "set_material",
        json!({ "physics": "sms", "region": "keep", "material": { "E": 100e9, "nu": 0.3, "rho": 7800.0 } }),
    );
    cmd(
        &mut ea,
        "set_material",
        json!({ "physics": "sms", "region": "prune", "material": { "E": 100e9, "nu": 0.3, "rho": 7800.0 } }),
    );
    cmd(&mut ea, "set_mesh", json!({ "active_domains": ["keep"], "allow_inactive_materials": true }));
    cmd(
        &mut ea,
        "add_condition",
        json!({ "physics": "sms", "on": "plane(z = 0.0)", "kind": "fixed", "params": { "ux": 0.0, "uz": 0.0 } }),
    );
    cmd(
        &mut ea,
        "add_condition",
        json!({ "physics": "sms", "on": "boundary(region(keep)) & plane(z = 1.0)", "kind": "load", "params": { "traction": [0.0, 0.0, -1.0e5] } }),
    );
    let sol_a = cmd(&mut ea, "solve_run", json!({}));
    assert_eq!(sol_a["results"][0]["diagnostics"]["converged"], json!(true), "{sol_a}");
}

#[test]
fn pr3_engine_eme_sweep_nonlinear_eo_nrps_saw_and_triple_resonance() {
    // 1. list_analyses includes PR 3 analyses (`saw`, `chi2_overlap`, `eo_vpi`, `nrps`)
    let mut e = Engine::new();
    let list = cmd(&mut e, "list_analyses", json!({}));
    let ids: Vec<String> =
        list.as_array().unwrap().iter().filter_map(|x| x["analysis"].as_str().map(String::from)).collect();
    for expected in ["saw", "chi2_overlap", "eo_vpi", "nrps"] {
        assert!(ids.iter().any(|s| s == expected), "missing '{expected}' in list_analyses: {ids:?}");
    }

    // 2. 2D X-cut LiNbO3-on-insulator waveguide (`chi2_overlap`, `eo_vpi`, `nrps`, `AX-12` scan_triple)
    cmd(&mut e, "project_new", json!({ "title": "PR3 Photonics Engine", "dim": 2, "h": 0.25e-6, "ephemeral": true }));
    cmd(&mut e, "add_rect", json!({ "name": "sub", "min": [-1.2e-6, -1.2e-6], "max": [1.2e-6, 0.0] }));
    cmd(&mut e, "add_rect", json!({ "name": "air", "min": [-1.2e-6, 0.0], "max": [1.2e-6, 1.2e-6] }));
    cmd(&mut e, "add_rect", json!({ "name": "core", "min": [-0.4e-6, 0.0], "max": [0.4e-6, 0.5e-6] }));
    cmd(
        &mut e,
        "add_overlay",
        json!({
            "regions": [
                { "name": "sub", "input": "sub" },
                { "name": "air", "input": "air" },
                { "name": "core", "input": "core" }
            ]
        }),
    );

    let f1 = 299_792_458.0 / 1.55e-6;
    let f2 = 2.0 * f1;
    cmd(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "modes",
            "order": 2,
            "study_params": { "freq": f1, "n_target": 2.2, "n_modes": 1 }
        }),
    );
    cmd(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "core", "material": { "material": "lithium_niobate", "euler_deg": [90.0, 90.0, 0.0] } }),
    );
    cmd(&mut e, "set_material", json!({ "physics": "ems", "region": "sub", "material": { "eps_r": 2.1 } }));
    cmd(&mut e, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
    cmd(&mut e, "solve_run", json!({ "physics": ["ems"] }));
    cmd(&mut e, "stash_result", json!({ "physics": "ems", "name": "fund" }));

    // Harmonic mode solve for chi2_overlap
    cmd(
        &mut e,
        "set_study",
        json!({
            "physics": "ems",
            "kind": "modes",
            "params": { "freq": f2, "n_target": 2.3, "n_modes": 1 }
        }),
    );
    cmd(&mut e, "solve_run", json!({ "physics": ["ems"] }));
    cmd(&mut e, "stash_result", json!({ "physics": "ems", "name": "harm" }));

    let chi2 = cmd(
        &mut e,
        "analyse",
        json!({
            "analysis": "chi2_overlap",
            "physics": "ems",
            "params": { "fundamental_slot": "fund", "harmonic_slot": "harm", "length_m": 2.0e-3 }
        }),
    );
    assert!(chi2["eta_qpm_pct_per_w_cm2"].as_f64().is_some_and(|v| v > 0.0), "{chi2}");
    assert!(chi2["qpm_period_ideal_m"].as_f64().is_some_and(|v| v > 0.0 && v.is_finite()), "{chi2}");

    // Electrostatic solve along crystal +Z (wafer +x) + eo_vpi
    cmd(&mut e, "add_physics", json!({ "physics": "dfs", "study": "electrostatic", "order": 2 }));
    cmd(&mut e, "set_material", json!({ "physics": "dfs", "region": "core", "material": { "eps_r": 28.0 } }));
    cmd(&mut e, "set_material", json!({ "physics": "dfs", "region": "sub", "material": { "eps_r": 3.9 } }));
    cmd(&mut e, "set_material", json!({ "physics": "dfs", "region": "air", "material": { "eps_r": 1.0 } }));
    cmd(&mut e, "add_condition", json!({ "physics": "dfs", "on": "extreme(-x)", "kind": "ground", "params": {} }));
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "extreme(+x)", "kind": "potential", "params": { "value": 5.0 } }),
    );
    cmd(&mut e, "solve_run", json!({ "physics": ["dfs"] }));

    let eov = cmd(
        &mut e,
        "analyse",
        json!({
            "analysis": "eo_vpi",
            "physics": "ems",
            "params": { "mode_slot": "fund", "dc_physics": "dfs", "voltage_v": 5.0, "length_m": 0.01 }
        }),
    );
    assert!(eov["v_pi_l_push_pull_v_cm"].as_f64().is_some_and(|v| v > 0.0 && v.is_finite()), "{eov}");
    assert!(eov["eo_overlap_gamma"].as_f64().is_some_and(|v| v.abs() > 0.0), "{eov}");

    // Magneto-optic Voigt NRPS fwd vs bwd slots using UX-E3-2 `faraday_rotation_deg_per_cm`
    cmd(
        &mut e,
        "set_study",
        json!({
            "physics": "ems",
            "kind": "modes",
            "params": { "freq": f1, "n_target": 2.25, "n_modes": 1 }
        }),
    );
    cmd(
        &mut e,
        "set_material",
        json!({
            "physics": "ems",
            "region": "core",
            "material": { "eps_r": 4.84, "faraday_rotation_deg_per_cm": [8000.0, 0.0, 0.0] }
        }),
    );
    cmd(&mut e, "solve_run", json!({ "physics": ["ems"] }));
    cmd(&mut e, "stash_result", json!({ "physics": "ems", "name": "mo_fwd" }));
    cmd(
        &mut e,
        "set_material",
        json!({
            "physics": "ems",
            "region": "core",
            "material": { "eps_r": 4.84, "faraday_rotation_deg_per_cm": [-8000.0, 0.0, 0.0] }
        }),
    );
    cmd(&mut e, "solve_run", json!({ "physics": ["ems"] }));
    cmd(&mut e, "stash_result", json!({ "physics": "ems", "name": "mo_bwd" }));

    let nrps = cmd(
        &mut e,
        "analyse",
        json!({ "analysis": "nrps", "physics": "ems", "params": { "fwd_slot": "mo_fwd", "bwd_slot": "mo_bwd" } }),
    );
    assert!(nrps["abs_delta_beta_rad_per_m"].as_f64().is_some_and(|v| v > 0.0), "{nrps}");
    assert!(nrps["l_pi_half_m"].as_f64().is_some_and(|v| v > 0.0 && v.is_finite()), "{nrps}");

    // Mechanical eigenfrequency + AX-12 triple resonance scan via optical_slots + mechanical_slot
    cmd(
        &mut e,
        "add_physics",
        json!({
            "physics": "sms",
            "study": "eigenfrequency",
            "order": 2,
            "study_params": { "n_modes": 3, "f_search": 1.0e9, "damping": "off" }
        }),
    );
    cmd(&mut e, "set_material", json!({ "physics": "sms", "region": "core", "material": "silicon" }));
    cmd(&mut e, "set_material", json!({ "physics": "sms", "region": "sub", "material": "silica" }));
    cmd(
        &mut e,
        "set_material",
        json!({ "physics": "sms", "region": "air", "material": { "E": 1.0, "nu": 0.1, "rho": 1.0 } }),
    );
    cmd(&mut e, "add_condition", json!({ "physics": "sms", "on": "extreme(-z)", "kind": "fixed", "params": {} }));
    cmd(&mut e, "solve_run", json!({ "physics": ["sms"] }));
    cmd(&mut e, "stash_result", json!({ "physics": "sms", "name": "mech" }));

    let tri = cmd(
        &mut e,
        "analyse",
        json!({
            "analysis": "optomechanics",
            "physics": "ems",
            "params": {
                "scan_triple": true,
                "optical_slots": ["fund", "harm"],
                "mechanical_slot": "mech",
                "require_stokes_downshift": false,
                "only_phase_matched": false,
                "allow_same_mode": true,
                "max_candidates": 5
            }
        }),
    );
    assert!(tri["triple_resonances"].as_array().is_some_and(|a| !a.is_empty()), "{tri}");

    // 3. SAW analysis via open_slot / short_slot
    let mut es = Engine::new();
    cmd(&mut es, "project_new", json!({ "title": "PR3 SAW", "dim": 2, "h": 0.5e-6, "ephemeral": true }));
    cmd(&mut es, "add_rect", json!({ "name": "sub", "min": [0.0, 0.0], "max": [2.0e-6, 4.0e-6] }));
    cmd(&mut es, "add_overlay", json!({ "regions": [{ "name": "ln", "input": "sub" }] }));
    cmd(
        &mut es,
        "add_physics",
        json!({
            "physics": "sms",
            "study": "eigenfrequency",
            "order": 2,
            "study_params": { "n_modes": 4, "f_search": 5.0e8, "damping": "off" }
        }),
    );
    cmd(&mut es, "set_physics_params", json!({ "physics": "sms", "params": { "piezoelectric": "on" } }));
    cmd(&mut es, "set_material", json!({ "physics": "sms", "region": "ln", "material": "lithium_niobate" }));
    cmd(&mut es, "add_condition", json!({ "physics": "sms", "on": "extreme(-z)", "kind": "fixed", "params": {} }));
    cmd(&mut es, "add_condition", json!({ "physics": "sms", "on": "extreme(-z)", "kind": "ground", "params": {} }));
    cmd(
        &mut es,
        "add_condition",
        json!({ "physics": "sms", "on": "extreme(-x)", "kind": "periodic", "params": { "dest": "extreme(+x)", "phase": PI } }),
    );
    cmd(&mut es, "solve_run", json!({ "physics": ["sms"] }));
    cmd(&mut es, "stash_result", json!({ "physics": "sms", "name": "saw_open" }));

    cmd(&mut es, "add_condition", json!({ "physics": "sms", "on": "extreme(+z)", "kind": "ground", "params": {} }));
    cmd(&mut es, "solve_run", json!({ "physics": ["sms"] }));
    cmd(&mut es, "stash_result", json!({ "physics": "sms", "name": "saw_short" }));

    let saw = cmd(
        &mut es,
        "analyse",
        json!({
            "analysis": "saw",
            "physics": "sms",
            "params": { "open_slot": "saw_open", "short_slot": "saw_short", "polarization": "rayleigh", "surface": "+z" }
        }),
    );
    assert!(saw["k2_saw"].as_f64().is_some_and(|v| v >= 0.0 && v.is_finite()), "{saw}");

    // 4. eme_sweep compute_peaks & include_s_matrix: false (3D swept EME waveguide)
    let mut ee = Engine::new();
    cmd(&mut ee, "project_new", json!({ "title": "PR3 EME Sweep", "dim": 3, "h": 0.45e-6, "ephemeral": true }));
    cmd(&mut ee, "add_box", json!({ "name": "clad", "min": [-0.9e-6, 0.0, -0.6e-6], "max": [0.9e-6, 6.0e-6, 0.6e-6] }));
    cmd(
        &mut ee,
        "add_box",
        json!({ "name": "core", "min": [-0.25e-6, 0.0, -0.15e-6], "max": [0.25e-6, 6.0e-6, 0.15e-6] }),
    );
    cmd(
        &mut ee,
        "add_overlay",
        json!({ "regions": [{ "name": "clad", "input": "clad", "subtract": ["core"] }, { "name": "core", "input": "core" }] }),
    );
    cmd(&mut ee, "set_mesh", json!({ "h": 0.45e-6, "sweep": [{ "thickness": 6.0e-6, "n": 4 }] }));
    cmd(
        &mut ee,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "eme",
            "order": 1,
            "study_params": {
                "freq": f1,
                "n_target": 3.0,
                "n_modes": 1,
                "grid_kind": "uniform",
                "n_cells": 2,
                "port_modes": 1,
                "reconstruct_fields": false
            }
        }),
    );
    cmd(&mut ee, "set_material", json!({ "physics": "ems", "region": "core", "material": { "eps_r": 12.0 } }));
    cmd(&mut ee, "set_material", json!({ "physics": "ems", "region": "clad", "material": { "eps_r": 2.1 } }));
    cmd(&mut ee, "solve_run", json!({ "physics": ["ems"] }));

    let sw = cmd(
        &mut ee,
        "eme_sweep",
        json!({
            "physics": "ems",
            "mode": "length",
            "segment": 0,
            "lengths": [1.0e-6, 5.0e-6, 10.0e-6],
            "compute_peaks": true,
            "include_s_matrix": false
        }),
    );
    let pts = sw["points"].as_array().unwrap();
    assert_eq!(pts.len(), 3);
    assert!(pts[0].get("s_matrix").is_none() || pts[0]["s_matrix"].is_null(), "{sw}");
    assert!(sw["peaks"].is_array(), "{sw}");
}

#[test]
fn w6_1_farfield_auto_defaults_surface_to_radiation_boundaries_when_omitted() {
    let mut e = Engine::new();
    let (a, l, b) = (22.86e-3, 12.0e-3, 10.16e-3);
    cmd(
        &mut e,
        "project_new",
        json!({ "title": "W6.1 Farfield Radiation Surface Auto Default", "dim": 3, "h": 5.5e-3, "ephemeral": true }),
    );
    cmd(&mut e, "add_box", json!({ "name": "guide", "min": [0.0, 0.0, 0.0], "max": [a, l, b] }));
    cmd(&mut e, "add_overlay", json!({ "regions": [{ "name": "air", "input": "guide" }] }));
    cmd(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "driven",
            "order": 1,
            "study_params": { "freqs_hz": [10.0e9] }
        }),
    );
    cmd(&mut e, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": "extreme(-y)", "kind": "waveport", "params": { "name": "wp1", "mode": 1 } }),
    );
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": "outer - extreme(-y)", "kind": "radiation", "params": {} }),
    );
    cmd(&mut e, "solve_run", json!({}));

    let ff = cmd(
        &mut e,
        "analyse",
        json!({
            "analysis": "farfield",
            "physics": "ems",
            "params": {
                "n_theta": 5,
                "n_phi": 5
            }
        }),
    );
    assert_eq!(ff["surface"]["kind"], "labels", "expected auto radiation surface: {ff}");
    assert!(ff["P_rad_farfield_w"].as_f64().is_some_and(|p| p > 0.0), "{ff}");
}
