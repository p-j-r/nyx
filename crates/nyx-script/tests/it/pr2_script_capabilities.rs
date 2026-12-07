// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Script-level (`.nys`) integration tests for PR 2 Wave 1 capabilities and condition/analysis formula tracing.

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use nyx_engine::Engine;
use nyx_script::{highlight, host, lint, stubs, trace, Limits, Options};
use serde_json::json;

fn worker() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_nyx-script-worker"))
}

fn temp_root(name: &str) -> PathBuf {
    static N: AtomicU32 = AtomicU32::new(0);
    let d = std::env::temp_dir().join(format!(
        "nyx-pr2-script-{name}-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::SeqCst)
    ));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn run_checked(name: &str, src: &str) -> serde_json::Value {
    let root = temp_root(name);
    let mut e = Engine::new();
    let opts = Options {
        root: root.clone(),
        worker: Some(worker()),
        on_print: None,
    };
    let limits = Limits {
        seconds: 120.0,
        ..Limits::default()
    };
    host::check(&mut e, name, src, &limits, &opts)
        .unwrap_or_else(|err| panic!("{name} failed static check:\n{err}"));
    let out = host::run(&mut e, name, src, &limits, &opts)
        .unwrap_or_else(|err| panic!("{name} failed runtime:\n{err}"));
    let _ = std::fs::remove_dir_all(&root);
    out.value
}

fn scalar_num(info: &serde_json::Value, key: &str) -> f64 {
    info["scalars"]
        .as_array()
        .expect("scalars array")
        .iter()
        .find_map(|pair| {
            let arr = pair.as_array()?;
            if arr.first()?.as_str()? == key {
                arr.get(1)?.as_f64()
            } else {
                None
            }
        })
        .unwrap_or_else(|| panic!("missing numeric scalar '{key}' in {}", info["scalars"]))
}

#[test]
fn pr2_axisymmetric_electrostatic_and_heat_pin_q_via_nys() {
    let script = r#"
import math

EPS0 = 8.8541878128e-12
A = 1.0e-3
B = 4.0e-3
LEN = 2.0e-3
EPS_R = 3.5

# 1. G2a-3 & G2a-4: Axisymmetric electrostatic coax capacitance + terminal charge scalars
nyx.project_new(dim=2, title="PR2 Axisym Coax")
nyx.add_rect(name="diel_r", min=[A, 0.0], max=[B, LEN])
nyx.add_overlay(regions=[{"name": "diel", "input": "diel_r"}])
nyx.add_physics(physics="dfs", study="axisymmetric_electrostatic", order=2)
nyx.set_material(physics="dfs", region="diel", material={"eps_r": EPS_R})
nyx.add_condition(physics="dfs", on="diel_r.left", kind="terminal", params={"name": "inner"})
nyx.add_condition(physics="dfs", on="diel_r.right", kind="ground")
nyx.set_mesh(h=0.25e-3)
nyx.solve_run(physics="dfs")
el_info = nyx.result_info(physics="dfs")[0]

# Axisymmetric revolution energy integral via traced function and hand-written formula
u_traced = nyx.integrate(
    expr=lambda p: 0.5 * p["eps_r"] * EPS0 * norm2(p["E"]),
    revolution=True,
    physics="dfs",
)["value"]
u_written = nyx.integrate(
    expr=f"0.5 * eps_r * {EPS0} * norm2(E)",
    revolution=True,
    physics="dfs",
)["value"]

# 2. G2a-4: Axisymmetric heat_stationary inward flux power P_in (W)
Q_R = 500.0
AX_A = 0.01
AX_B = 0.02
AX_LEN = 0.03
nyx.project_new(dim=2, title="PR2 Axisym Heat Pin")
nyx.add_rect(name="ann_r", min=[AX_A, 0.0], max=[AX_B, AX_LEN])
nyx.add_overlay(regions=[{"name": "solid", "input": "ann_r"}])
nyx.add_physics(physics="dfs", study="axisymmetric_heat_stationary", order=2)
nyx.set_material(physics="dfs", region="solid", material={"k": 20.0})
nyx.add_condition(physics="dfs", on="ann_r.left", kind="flux", params={"value": Q_R})
nyx.add_condition(physics="dfs", on="ann_r.right", kind="convection", params={"h": 25.0, "t_ext": 300.0})
nyx.set_mesh(h=0.002)
nyx.solve_run(physics="dfs")
heat_info = nyx.result_info(physics="dfs")[0]

{
    "el": el_info,
    "u_traced": u_traced,
    "u_written": u_written,
    "heat": heat_info,
}
"#;

    let v = run_checked("pr2_axisym_dfs.nys", script);
    let el = &v["el"];
    assert_eq!(el["study"], "axisymmetric_electrostatic");
    assert_eq!(el["dim"], 2);

    let (a, b, len, eps_r) = (1.0e-3_f64, 4.0e-3_f64, 2.0e-3_f64, 3.5_f64);
    let c_exact = 2.0 * std::f64::consts::PI * 8.8541878128e-12 * eps_r * len / (b / a).ln();
    let c_num = scalar_num(el, "C_inner_inner (F)");
    let c_energy = scalar_num(el, "capacitance C = 2 W_e / dV^2 (F; per metre in 2D)");
    let q_inner = scalar_num(el, "Q inner (C)");
    let q_total = scalar_num(el, "Q total (C)");
    assert!(
        (c_num - c_exact).abs() / c_exact < 1e-4,
        "axisym coax C_num={c_num:.6e} vs C_exact={c_exact:.6e}"
    );
    assert!(
        (c_energy - c_num).abs() / c_exact < 1e-10,
        "energy C={c_energy:.6e} vs C_inner_inner={c_num:.6e}"
    );
    assert!(
        (q_inner - c_num).abs() / c_exact < 1e-10,
        "Q inner={q_inner:.6e} vs C_num={c_num:.6e}"
    );
    assert!(
        (q_total - c_num).abs() / c_exact < 1e-10,
        "Q total={q_total:.6e} vs C_num={c_num:.6e}"
    );

    let u_traced = v["u_traced"].as_f64().unwrap();
    let u_written = v["u_written"].as_f64().unwrap();
    assert_eq!(u_traced.to_bits(), u_written.to_bits());
    assert!(
        (u_traced - 0.5 * c_exact).abs() / (0.5 * c_exact) < 1e-4,
        "revolution energy {u_traced:.6e} vs {:.6e}",
        0.5 * c_exact
    );

    let heat = &v["heat"];
    assert_eq!(heat["study"], "axisymmetric_heat_stationary");
    let p_exact = 500.0 * 2.0 * std::f64::consts::PI * 0.01 * 0.03;
    let p_tot = scalar_num(heat, "P_in (W)");
    assert!(
        (p_tot - p_exact).abs() / p_exact < 1e-10,
        "P_in={p_tot:.6e} vs exact={p_exact:.6e}"
    );
    let has_per_boundary_pin = heat["scalars"].as_array().unwrap().iter().any(|pair| {
        let Some(k) = pair[0].as_str() else {
            return false;
        };
        k.starts_with("P_in ")
            && k != "P_in (W)"
            && pair[1]
                .as_f64()
                .is_some_and(|p| (p - p_exact).abs() / p_exact < 1e-10)
    });
    assert!(
        has_per_boundary_pin,
        "missing per-boundary P_in <label> (W) scalar in {}",
        heat["scalars"]
    );
}

#[test]
fn pr2_ems_o3_1_hx_and_formula_helpers_tracing() {
    let script = r#"
nyx.project_new(dim=2, title="PR2 EMS O3-1 Hx")
nyx.set_param(name="w", value=5e-7)
nyx.set_param(name="t", value=2.2e-7)
nyx.add_rect(name="box", min=[-2.0e-6, -2.0e-6], max=[2.0e-6, 0.0])
nyx.add_rect(name="clad", min=[-2.0e-6, 0.0], max=[2.0e-6, 2.0e-6])
nyx.add_rect(name="core", min=["-w/2", 0.0], max=["w/2", "t"])
nyx.add_overlay(regions=[{"name": "BOX", "input": "box"}, {"name": "Clad", "input": "clad"}, {"name": "Si", "input": "core"}])
nyx.add_physics(physics="ems", study="modes", order=2, study_params={"freq": 299792458.0 / 1.55e-6, "n_target": 2.9, "n_modes": 2})
for reg, mat in [("BOX", "silica"), ("Clad", "silica"), ("Si", "silicon")]:
    nyx.set_material(physics="ems", region=reg, material=mat)
nyx.set_mesh(h=4e-7, adapt_scale=0.4)
nyx.solve_run(physics="ems")
info = nyx.result_info(physics="ems")[0]

cases = [
    ["abs2_hx", lambda p: abs2(p["Hx"]), "abs2(Hx)"],
    ["re_conj_hx", lambda p: re(p["Hx"] * conj(p["Hx"])), "re(Hx * conj(Hx))"],
    ["im_hx", lambda p: im(p["Hx"]), "im(Hx)"],
    ["sqrt_hx", lambda p: sqrt(abs2(p["Hx"]) + 1e-30), "sqrt(abs2(Hx) + 1e-30)"],
    ["where_norm2_mat_reg", lambda p: where(gt(p.z, 0), norm2(p["H"]) * material("eps_r") * region("Si"), 0), 'where(z > 0, norm2(H) * material("eps_r") * region("Si"), 0)'],
    ["dot_eh_coords", lambda p: re(dot(p["E"], p["H"])) + 0.0 * (p.x + p.y + p.z), "re(dot(E, H)) + 0.0 * (x + y + z)"],
    ["poynting_sy", lambda p: 0.5 * re(p["Ez"] * conj(p["Hx"]) - p["Ex"] * conj(p["Hz"])), "0.5 * re(Ez * conj(Hx) - Ex * conj(Hz))"],
]

pairs = []
for label, f, text in cases:
    a = nyx.integrate(expr=f, physics="ems")["value"]
    b = nyx.integrate(expr=text, physics="ems")["value"]
    pairs.append([label, a, b])

pr_a = nyx.probe(expr=lambda p: abs2(p["Hx"]), points=[[0.0, 1.1e-7]], physics="ems")["values"]
pr_b = nyx.probe(expr="abs2(Hx)", points=[[0.0, 1.1e-7]], physics="ems")["values"]
ex_a = nyx.extremum(expr=lambda p: abs(p["Hx"]), physics="ems")["value"]
ex_b = nyx.extremum(expr="abs(Hx)", physics="ems")["value"]

{
    "info": info,
    "pairs": pairs,
    "probe": [pr_a, pr_b],
    "extremum": [ex_a, ex_b],
}
"#;

    let v = run_checked("pr2_ems_o3_1.nys", script);
    let sol0 = &v["info"]["solutions"][0];
    let cell_names: Vec<&str> = sol0["cell_fields"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|f| f["name"].as_str())
        .collect();
    for h_comp in ["Hx", "Hy", "Hz"] {
        assert!(
            cell_names.contains(&h_comp),
            "missing O3-1 cell field {h_comp}: {cell_names:?}"
        );
    }
    let flat_names: Vec<&str> = sol0["fields"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|f| f["name"].as_str())
        .collect();
    for h_flat in ["|H|", "Hx", "Hy", "Hz"] {
        assert!(
            flat_names.contains(&h_flat),
            "missing O3-1 flat field {h_flat}: {flat_names:?}"
        );
    }

    let pairs = v["pairs"].as_array().unwrap();
    assert_eq!(pairs.len(), 7);
    let mut abs2_val = 0.0_f64;
    let mut re_conj_val = 0.0_f64;
    for pair in pairs {
        let label = pair[0].as_str().unwrap();
        let a = pair[1].as_f64().unwrap();
        let b = pair[2].as_f64().unwrap();
        assert_eq!(a.to_bits(), b.to_bits(), "{label}: traced vs written");
        if label == "abs2_hx" {
            abs2_val = a;
            assert!(a > 0.0, "expected positive Hx energy");
        } else if label == "re_conj_hx" {
            re_conj_val = a;
        } else if label == "where_norm2_mat_reg" || label == "poynting_sy" {
            assert!(a > 0.0, "expected positive {label}, got {a}");
        }
    }
    assert!(
        (abs2_val - re_conj_val).abs() / abs2_val < 1e-12,
        "abs2(Hx)={abs2_val} vs re(Hx * conj(Hx))={re_conj_val}"
    );
    assert_eq!(v["probe"][0], v["probe"][1]);
    assert_eq!(
        v["extremum"][0].as_f64().unwrap().to_bits(),
        v["extremum"][1].as_f64().unwrap().to_bits()
    );
}

#[test]
fn pr2_sms_generalized_plane_strain_rbr_and_load_expr_tracing() {
    // Verify static trace::guard catches point-dependent branching inside load.traction
    for bad in [
        "nyx.add_condition(physics='sms', on='beam.top', kind='load', params={'traction': [0.0, 0.0, lambda p: 1.0 if p.x > 0 else 0.0]})",
        "nyx.set_condition(physics='sms', on='beam.top', kind='load', params={'traction': [0.0, 0.0, lambda p: 1.0 if p.r > 0 else 0.0]})",
    ] {
        let err = trace::guard("bad_load.nys", bad)
            .expect_err("trace::guard must reject branch in load.traction");
        assert!(err.contains("where(cond, a, b)"), "{err}");
    }

    let script = r#"
# 1. G5-1 (plane="generalized") + G4-1 (rigid_body_removal=True) on unconstrained Cu-in-Si TSV
nyx.project_new(dim=2, title="PR2 SMS G5-1 + G4-1")
nyx.add_circle(name="si_c", center=[0.0, 0.0], r=12.0e-6)
nyx.add_circle(name="cu_c", center=[0.0, 0.0], r=4.0e-6)
nyx.add_overlay(regions=[{"name": "si", "input": "si_c"}, {"name": "cu", "input": "cu_c"}])
nyx.add_physics(physics="sms", study="static", order=2, study_params={"rigid_body_removal": True})
nyx.set_physics_params(physics="sms", params={"plane": "generalized", "thermal": "uniform", "temperature": 293.15 - 250.0, "t_ref": 293.15})
nyx.set_material(physics="sms", region="cu", material={"E": 120.0e9, "nu": 0.34, "alpha": 16.5e-6})
nyx.set_material(physics="sms", region="si", material={"E": 165.0e9, "nu": 0.22, "alpha": 2.6e-6})
nyx.set_mesh(h=1.2e-6)
nyx.solve_run(physics="sms")
gen_info = nyx.result_info(physics="sms")[0]
gen_net_syy = nyx.integrate(expr=lambda p: p["syy"], physics="sms")["value"]
gen_abs_syy = nyx.integrate(expr=lambda p: abs(p["syy"]), physics="sms")["value"]

# Contrast against ordinary plane strain (retains non-zero net axial force)
nyx.set_physics_params(physics="sms", params={"plane": "strain", "thermal": "uniform", "temperature": 293.15 - 250.0, "t_ref": 293.15})
nyx.solve_run(physics="sms")
ps_net_syy = nyx.integrate(expr=lambda p: p["syy"], physics="sms")["value"]
ps_abs_syy = nyx.integrate(expr=lambda p: abs(p["syy"]), physics="sms")["value"]

# 2. O4-2 expression load tracing on 2D cantilever (+ p.r formula tracing)
traced_r = trace(lambda p: -1.0e6 * exp(-(p.r / 1.0) ** 2))
nyx.project_new(dim=2, title="PR2 SMS O4-2 Load Expr")
nyx.add_rect(name="beam_r", min=[0.0, 0.0], max=[2.0, 0.1])
nyx.add_overlay(regions=[{"name": "beam", "input": "beam_r"}])
nyx.add_physics(physics="sms", study="static", order=2)
nyx.set_physics_params(physics="sms", params={"plane": "stress", "thickness": 1.0})
nyx.set_material(physics="sms", region="beam", material={"E": 200.0e9, "nu": 0.25})
nyx.add_condition(physics="sms", on="beam_r.left", kind="fixed", params={"ux": 0.0, "uz": 0.0})
nyx.add_condition(
    physics="sms",
    on="beam_r.top",
    kind="load",
    params={"traction": [0.0, 0.0, lambda p: -1.0e4 * (p.x / 2.0)]},
)
load_proj = nyx.project_info()
nyx.set_mesh(h=0.05)

load_solved = False
load_err = ""
tip_uz = None
try:
    nyx.solve_run(physics="sms")
    load_solved = True
    tip_uz = nyx.extremum(expr=lambda p: abs(p["uz"]), physics="sms")["value"]
except RuntimeError as ex:
    load_err = str(ex)

{
    "gen_info": gen_info,
    "gen_ratio": abs(gen_net_syy) / gen_abs_syy,
    "ps_ratio": abs(ps_net_syy) / ps_abs_syy,
    "traced_r": traced_r,
    "load_proj": load_proj,
    "load_solved": load_solved,
    "load_err": load_err,
    "tip_uz": tip_uz,
}
"#;

    let v = run_checked("pr2_sms.nys", script);

    // Closed-form Lamé + generalized plane strain oracle
    let (a, b) = (4.0e-6_f64, 12.0e-6_f64);
    let (e1, nu1, alpha1) = (120.0e9_f64, 0.34_f64, 16.5e-6_f64);
    let (e2, nu2, alpha2) = (165.0e9_f64, 0.22_f64, 2.6e-6_f64);
    let dt = -250.0_f64;
    let gamma = (a / b).powi(2);
    let a11 = (1.0 + nu1) * (1.0 - 2.0 * nu1) / e1
        + (1.0 + gamma + nu2 * (1.0 - gamma) - 2.0 * nu2 * nu2 * gamma) / (e2 * (1.0 - gamma));
    let a12 = nu1 - nu2;
    let rhs1 = ((1.0 + nu1) * alpha1 - (1.0 + nu2) * alpha2) * dt;
    let a21 = 2.0 * gamma * (nu2 - nu1);
    let a22 = gamma * e1 + (1.0 - gamma) * e2;
    let rhs2 = (gamma * e1 * alpha1 + (1.0 - gamma) * e2 * alpha2) * dt;
    let eps_z_exact = (a11 * rhs2 - a21 * rhs1) / (a11 * a22 - a12 * a21);

    let eps_z = scalar_num(&v["gen_info"], "eps_z");
    let rel_ez = (eps_z - eps_z_exact).abs() / eps_z_exact.abs();
    assert!(
        rel_ez < 5e-3,
        "generalized plane strain eps_z={eps_z:.6e} vs exact={eps_z_exact:.6e} (rel {rel_ez:.3e})"
    );
    let gen_ratio = v["gen_ratio"].as_f64().unwrap();
    let ps_ratio = v["ps_ratio"].as_f64().unwrap();
    assert!(
        gen_ratio < 1e-9,
        "net axial force must vanish under plane='generalized', ratio={gen_ratio:.3e}"
    );
    assert!(
        ps_ratio > 0.5,
        "ordinary plane='strain' must retain net axial force, ratio={ps_ratio:.3e}"
    );

    assert_eq!(v["traced_r"], "((-1000000.0) * exp((-((r / 1.0) ^ 2))))");
    let conds = v["load_proj"]["physics"][0]["conditions"]
        .as_array()
        .unwrap();
    assert_eq!(conds[1]["kind"], "load");
    assert_eq!(
        conds[1]["params"]["traction"],
        json!([0.0, 0.0, "((-10000.0) * (x / 2.0))"])
    );

    if v["load_solved"].as_bool().unwrap() {
        let (l, h_b, e_b, nu_b, q0) = (2.0_f64, 0.1_f64, 200.0e9_f64, 0.25_f64, 1.0e4_f64);
        let i_beam = h_b.powi(3) / 12.0;
        let g_mod = e_b / (2.0 * (1.0 + nu_b));
        let exact_tip = 11.0 * q0 * l.powi(4) / (120.0 * e_b * i_beam)
            + q0 * l * l / (3.0 * (5.0 / 6.0) * g_mod * h_b);
        let tip = v["tip_uz"].as_f64().unwrap();
        assert!(
            (tip / exact_tip - 1.0).abs() < 0.03,
            "O4-2 cantilever tip={tip:.4e} vs exact={exact_tip:.4e}"
        );
    } else {
        // Pre-Wave-2 nyx-engine solve.rs calls nyx_physics::validate_spec directly on ParamKind::Vector
        let err = v["load_err"].as_str().unwrap();
        assert!(
            err.contains("condition 'load': parameter 'traction': must be 3 finite numbers"),
            "unexpected O4-2 solve error: {err}"
        );
    }
}

#[test]
fn pr2_circuit_quantize_resistor_and_port_script_contract() {
    let script = r#"
import math

E_CHARGE = 1.602176634e-19
PLANCK_H = 6.62607015e-34
F_Q0 = 5.0e9
F_R0 = 7.0e9
G_TARGET = 100.0e6
KAPPA_TARGET = 10.0e6

c_q_tot = 80.0e-15
e_c_hz = (E_CHARGE * E_CHARGE) / (2.0 * PLANCK_H * c_q_tot)
e_j_hz = (F_Q0 + e_c_hz) ** 2 / (8.0 * e_c_hz)
c_r_tot = 1.0e-12
c_g = 2.0 * G_TARGET * math.sqrt(c_q_tot * c_r_tot) / math.sqrt((F_Q0 + e_c_hz) * F_R0)
c_q = c_q_tot - c_g
c_r = c_r_tot - c_g
c_eff_r = c_r_tot - (c_g * c_g) / c_q_tot
l_r = 1.0 / ((2.0 * math.pi * F_R0) ** 2 * c_eff_r)
r_port = 1.0 / (2.0 * math.pi * KAPPA_TARGET * c_eff_r)

core_branches = [
    {"name": "JJ_q", "node_a": "q", "node_b": "gnd", "type": "junction", "e_j_hz": e_j_hz},
    {"name": "C_q", "node_a": "q", "node_b": "gnd", "type": "capacitor", "c_f": c_q},
    {"name": "C_g", "node_a": "q", "node_b": "r", "type": "capacitor", "c_f": c_g},
    {"name": "C_r", "node_a": "r", "node_b": "gnd", "type": "capacitor", "c_f": c_r},
    {"name": "L_r", "node_a": "r", "node_b": "gnd", "type": "inductor", "l_h": l_r},
]

# Lossless baseline quantizes and inspects end-to-end
lossless = nyx.circuit_quantize(
    name="s4_lossless",
    ground_node="gnd",
    basis={"n_ho_cut": 6, "n_charge_cut": 10, "n_evals": 10},
    branches=core_branches,
)
levels = nyx.circuit_inspect(handle=lossless["handle"], query="levels")

# FR-S4-1 / FR-S4-2: Port and Resistor dissipative branches
port_ok = False
port_res = None
port_err = ""
try:
    port_res = nyx.circuit_quantize(
        name="s4_port",
        ground_node="gnd",
        basis={"n_ho_cut": 6, "n_charge_cut": 10, "n_evals": 10},
        branches=core_branches + [{"name": "P_out", "node_a": "r", "node_b": "gnd", "type": "port", "z0_ohm": r_port}],
    )
    port_ok = True
except RuntimeError as ex:
    port_err = str(ex)

res_ok = False
res_res = None
res_err = ""
try:
    res_res = nyx.circuit_quantize(
        name="s4_resistor",
        ground_node="gnd",
        basis={"n_ho_cut": 6, "n_charge_cut": 10, "n_evals": 10},
        branches=core_branches + [{"name": "R_loss", "node_a": "q", "node_b": "gnd", "type": "resistor", "r_ohm": 1.0e5}],
    )
    res_ok = True
except RuntimeError as ex:
    res_err = str(ex)

{
    "lossless_handle": lossless["handle"],
    "n_levels": len(levels["evals_hz"]),
    "port_ok": port_ok,
    "port_res": port_res,
    "port_err": port_err,
    "res_ok": res_ok,
    "res_res": res_res,
    "res_err": res_err,
}
"#;

    let v = run_checked("pr2_circuit.nys", script);
    assert!(v["lossless_handle"].as_str().unwrap().starts_with("circ_"));
    assert_eq!(v["n_levels"], 10);

    if v["port_ok"].as_bool().unwrap() {
        let rep = &v["port_res"];
        let bare = rep["bare_freqs_hz"].as_array().unwrap();
        assert_eq!(bare.len(), 2);
        let f_r = bare[0].as_f64().unwrap();
        let f_q = bare[1].as_f64().unwrap();
        assert!((f_r - 7.0e9).abs() / 7.0e9 < 1e-3);
        assert!((f_q - 5.0e9).abs() / 5.0e9 < 0.02);
        let g = rep["g_matrix_hz"][0][1].as_f64().unwrap().abs();
        let kappa = rep["kappa_hz"][0].as_f64().unwrap();
        assert!((g - 100.0e6).abs() / 100.0e6 < 0.03);
        assert!((kappa - 10.0e6).abs() / 10.0e6 < 1e-3);
        let t1_closed = 1.0 / ((2.0 * std::f64::consts::PI * kappa) * (g / (f_r - f_q)).powi(2));
        let t1_got = rep["t1_purcell_s"].as_f64().unwrap();
        assert!((t1_got - t1_closed).abs() / t1_closed < 0.02);
        assert_eq!(rep["chi_convention"], "full_shift_2chi");
    } else {
        let err = v["port_err"].as_str().unwrap();
        assert!(
            err.contains("unknown type 'port'"),
            "unexpected port error: {err}"
        );
    }

    if v["res_ok"].as_bool().unwrap() {
        let rep = &v["res_res"];
        assert!(rep["kappa_hz"].as_array().unwrap().len() >= 2);
    } else {
        let err = v["res_err"].as_str().unwrap();
        assert!(
            err.contains("unknown type 'resistor'"),
            "unexpected resistor error: {err}"
        );
    }
}

#[test]
fn pr2_dynamic_binding_and_condition_analysis_tracing() {
    let mut e = Engine::new();
    let root = temp_root("dyn");
    let opts = Options {
        root: root.clone(),
        worker: Some(worker()),
        on_print: None,
    };

    // 1. Dynamic binding check: prelude, stubs, highlight, and lint derive directly from Engine::catalog()
    let prelude = trace::prelude(&e);
    let pyi = stubs::nyx_pyi(&e);
    let cmds = highlight::command_names(&e);
    for c in e.catalog() {
        assert!(
            prelude.contains(&format!("def {}(self", c.name)),
            "prelude missing {}",
            c.name
        );
        assert!(
            pyi.contains(&format!("def {}(self", c.name)),
            "stub missing {}",
            c.name
        );
        assert!(cmds.contains(&c.name), "highlight missing {}", c.name);
    }

    // 2. Lint + static check accept new PR 2 analysis IDs dynamically (no hardcoded analysis allowlist)
    let analysis_script = r#"
for aid in ["wall_loss", "cavity_metrics", "dissipation", "transmission_line"]:
    pass
if False:
    nyx.analyse(analysis="wall_loss", physics="ems")
    nyx.analyse(analysis="cavity_metrics", physics="ems")
    nyx.analyse(analysis="dissipation", physics="sms")
    nyx.analyse(analysis="transmission_line", physics="dfs")
"#;
    lint::check("analyses.nys", analysis_script, &e).unwrap();
    host::check(
        &mut e,
        "analyses.nys",
        analysis_script,
        &Limits::default(),
        &opts,
    )
    .unwrap();

    // 3. Nested condition/study/analysis formula tracing + rejection of non-formula functions
    for bad in [
        "nyx.analyse(analysis='polarization', physics='ems', params={'expr': lambda p: 1 if p.x > 0 else 0})",
        "nyx.set_study(physics='dfs', kind='heat_transient', params={'t0': lambda p: 293.15 if p.z > 0 else 300.0})",
        "nyx.aio.solve_run(physics=lambda p: 1 if p.x > 0 else 0)",
    ] {
        let err = trace::guard("bad_nested.nys", bad)
            .expect_err(&format!("trace::guard must reject branch in:\n{bad}"));
        assert!(err.contains("where(cond, a, b)"), "{err}");
    }

    let tracing_script = r#"
nyx.project_new(dim=2, title="Condition and analysis tracing")
nyx.add_rect(name="r", min=[0.0, 0.0], max=[1.0, 1.0])
nyx.add_overlay(regions=[{"name": "dom", "input": "r"}])
nyx.add_physics(physics="sms", study="static", order=2)

# Direct kwargs, set_condition, nyx.call positional dict, and nyx.call kwargs all trace traction inside params
nyx.add_condition(physics="sms", on="r.top", kind="load", params={"traction": [0.0, 0.0, lambda p: -5.0 * p.x]})
set_cond_ok = False
set_cond_err = ""
try:
    nyx.set_condition(physics="sms", on="r.top", kind="load", index=0, params={"traction": [0.0, 0.0, lambda p: -6.0 * p.x]})
    set_cond_ok = True
except RuntimeError as ex:
    set_cond_err = str(ex)
nyx.call("add_condition", {"physics": "sms", "on": "r.top", "kind": "load", "params": {"traction": [lambda p: p.z, 0.0, 0.0]}})
nyx.call("add_condition", physics="sms", on="r.top", kind="load", params={"traction": [0.0, 0.0, lambda p: -2.0 * p.r]})
conds = nyx.project_info()["physics"][0]["conditions"]

# Study params (`t0` in heat_transient) trace through both add_physics and set_study
nyx.add_physics(physics="dfs", study="heat_transient", study_params={"t_end": 1.0, "t0": lambda p: 293.15 + 5.0 * exp(-(p.x ** 2))})
t0_add = nyx.project_json()["json"]
nyx.set_study(physics="dfs", kind="heat_transient", params={"t_end": 2.0, "t0": lambda p: 300.0 + p.z})
t0_set = nyx.project_json()["json"]

# Nested formula args inside analyse(params=...) trace too, while non-formula params still reject lambdas
def msg(thunk):
    try:
        thunk()
    except Exception as ex:
        return str(ex)
    return "no error"

err_param = msg(lambda: nyx.add_condition(physics="sms", on="r.left", kind="fixed", params={"ux": lambda p: 1.0}))
err_scalar = msg(lambda: nyx.set_param(name="w", value=lambda p: 1.0))
err_analyse = msg(lambda: nyx.analyse(analysis="polarization", physics="ems", params={"expr": lambda p: abs2(p["Ex"])}))

{
    "conds": [c["params"]["traction"] for c in conds],
    "set_cond_ok": set_cond_ok,
    "set_cond_err": set_cond_err,
    "t0_add": t0_add,
    "t0_set": t0_set,
    "err_param": err_param,
    "err_scalar": err_scalar,
    "err_analyse": err_analyse,
}
"#;
    let out = host::run(
        &mut e,
        "trace_cond.nys",
        tracing_script,
        &Limits::default(),
        &opts,
    )
    .unwrap()
    .value;
    let expected_first = if out["set_cond_ok"].as_bool().unwrap() {
        json!([0.0, 0.0, "((-6.0) * x)"])
    } else {
        assert!(
            out["set_cond_err"]
                .as_str()
                .unwrap()
                .contains("must be 3 finite numbers"),
            "unexpected set_condition error: {}",
            out["set_cond_err"]
        );
        json!([0.0, 0.0, "((-5.0) * x)"])
    };
    assert_eq!(
        out["conds"],
        json!([expected_first, ["z", 0.0, 0.0], [0.0, 0.0, "((-2.0) * r)"]])
    );
    assert!(
        out["t0_add"]
            .as_str()
            .unwrap()
            .contains("(293.15 + (5.0 * exp((-(x ^ 2)))))"),
        "{}",
        out["t0_add"]
    );
    assert!(
        out["t0_set"].as_str().unwrap().contains("(300.0 + z)"),
        "{}",
        out["t0_set"]
    );
    assert!(
        out["err_param"]
            .as_str()
            .unwrap()
            .contains("cannot be sent to the engine"),
        "{}",
        out["err_param"]
    );
    assert!(
        out["err_scalar"]
            .as_str()
            .unwrap()
            .contains("cannot be sent to the engine"),
        "{}",
        out["err_scalar"]
    );
    // Notice analyse traced `expr` to "abs2(Ex)" and reached Engine::analyse ("there is no result for 'ems' yet")
    assert!(
        out["err_analyse"]
            .as_str()
            .unwrap()
            .contains("no result for 'ems'"),
        "{}",
        out["err_analyse"]
    );

    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn g7_4_complex_helpers_in_prelude_work_and_pass_typecheck() {
    let script = r#"
import math

z1 = cplx(3.0, 4.0)
z2 = [1.0, -2.0]
add_r = cplx_add(z1, 2.0)
sub_r = cplx_sub(z1, z2)
mul_r = cplx_mul(z1, z2)       # (3+4j)(1-2j) = 11 - 2j
div_r = cplx_div(mul_r, z2)    # should recover 3 + 4j
abs_r = cplx_abs(z1)
arg_r = cplx_arg(cplx(-1.0, 1.0))
conj_r = cplx_conj(z1)
exp_r = cplx_exp([0.0, math.pi]) # e^(i pi) = -1 + 0j
sqrt_r = cplx_sqrt([0.0, 2.0])  # sqrt(2j) = 1 + 1j
sqrt_neg = cplx_sqrt(-4.0)      # sqrt(-4) = 0 + 2j

{
    "add": add_r,
    "sub": sub_r,
    "mul": mul_r,
    "div": div_r,
    "re": cplx_re(z1),
    "im": cplx_im(z1),
    "abs": abs_r,
    "arg": arg_r,
    "conj": conj_r,
    "exp": exp_r,
    "sqrt": sqrt_r,
    "sqrt_neg": sqrt_neg,
}
"#;
    let out = run_checked("g7_4_cplx", script);
    let pair = |key: &str| -> [f64; 2] {
        let arr = out[key].as_array().unwrap();
        [arr[0].as_f64().unwrap(), arr[1].as_f64().unwrap()]
    };
    assert_eq!(pair("add"), [5.0, 4.0]);
    assert_eq!(pair("sub"), [2.0, 6.0]);
    assert_eq!(pair("mul"), [11.0, -2.0]);
    let div = pair("div");
    assert!(
        (div[0] - 3.0).abs() < 1e-12 && (div[1] - 4.0).abs() < 1e-12,
        "div={div:?}"
    );
    assert_eq!(out["re"].as_f64().unwrap(), 3.0);
    assert_eq!(out["im"].as_f64().unwrap(), 4.0);
    assert!((out["abs"].as_f64().unwrap() - 5.0).abs() < 1e-12);
    assert!((out["arg"].as_f64().unwrap() - 0.75 * std::f64::consts::PI).abs() < 1e-12);
    assert_eq!(pair("conj"), [3.0, -4.0]);
    let exp = pair("exp");
    assert!(
        (exp[0] + 1.0).abs() < 1e-12 && exp[1].abs() < 1e-12,
        "exp={exp:?}"
    );
    let sq = pair("sqrt");
    assert!(
        (sq[0] - 1.0).abs() < 1e-12 && (sq[1] - 1.0).abs() < 1e-12,
        "sqrt={sq:?}"
    );
    let sqn = pair("sqrt_neg");
    assert!(
        sqn[0].abs() < 1e-12 && (sqn[1] - 2.0).abs() < 1e-12,
        "sqrt_neg={sqn:?}"
    );
}
