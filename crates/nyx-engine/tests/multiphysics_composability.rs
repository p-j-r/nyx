// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Multiphysics composability integration tests (ADR 156):
//! 1. Study-aware `study_imports` / `study_exports` (`fdtd` empty imports, `sms` non-export of `heat_source`,
//!    `axisymmetric_modes` export of `heat_source`, acyclic `fdtd -> dfs` ordering).
//! 2. Multi-source additive `heat_source` superposition (`Q_opt + Q_joule` linearity in `dfs::heat_stationary`).
//! 3. Cross-mesh `{ems, sms} <-> dfs` Brillouin-thermal coupling with distinct per-physics meshes and `integrate("Q_sbs")`.
//! 4. Damped Picard (`anderson_m = 0, picard_damping`) convergence and `set_coupled_loop` / `project_script` round-trip.

use femcore::optical::C0;
use geom::model::Model;
use nyx_engine::project::{MeshSettings, Project};
use nyx_engine::{registry, BrillouinLoopConfig, CoupledLoopConfig, Engine};
use nyx_physics::{MaterialAssign, ProblemSpec};
use serde_json::{json, Value};
use std::f64::consts::PI;

fn call(e: &mut Engine, cmd: &str, args: Value) -> Value {
    e.call(cmd, &args).unwrap_or_else(|err| panic!("{cmd}({args}) failed: {err}"))
}

fn scalar_num(e: &Engine, physics: &str, name: &str) -> f64 {
    let res = &e.result(physics).expect("result exists").0;
    for (k, v) in &res.scalars {
        if k == name {
            if let nyx_physics::Scalar::Num(x) = v {
                return *x;
            }
        }
    }
    panic!("scalar '{name}' not found on '{physics}': {:?}", res.scalars);
}

#[test]
fn study_aware_imports_and_exports_enforce_physical_boundaries() {
    let reg = registry();
    let ems = reg.get("ems").expect("ems registered");
    let sms = reg.get("sms").expect("sms registered");

    // Time-domain FDTD must never claim harmonic temperature/potential imports, whereas DGTD and harmonic modes import temperature.
    assert!(ems.study_imports("fdtd").is_empty(), "fdtd study_imports must be empty");
    for study in ["modes", "dgtd", "axisymmetric_modes"] {
        assert!(
            ems.study_imports(study).iter().any(|l| l.role == "temperature"),
            "ems::{study} must import temperature"
        );
    }

    // Solid mechanics must NEVER export heat_source, while eigenfrequency/modes/axisym export strain (First slot).
    for study in ["static", "eigenfrequency", "modes", "axisymmetric_eigenfrequency", "driven"] {
        assert!(
            !sms.study_exports(study).iter().any(|l| l.role == "heat_source"),
            "sms::{study} must not export heat_source"
        );
    }
    for study in ["modes", "axisymmetric_eigenfrequency"] {
        assert!(
            sms.study_exports(study).iter().any(|l| l.role == "strain"),
            "sms::{study} must export strain for optical photoelastic coupling"
        );
    }

    // Axisymmetric optical modes export Q_opt under heat_source.
    assert!(
        ems.study_exports("axisymmetric_modes").iter().any(|l| l.role == "heat_source"),
        "ems::axisymmetric_modes must export heat_source"
    );

    // Solving ems::fdtd + dfs::heat_stationary + sms::modes together is strictly acyclic when fdtd does not import T.
    let order = reg
        .solve_order_for_studies(&[
            ("ems", Some("fdtd")),
            ("dfs", Some("heat_stationary")),
            ("sms", Some("eigenfrequency")),
        ])
        .expect("fdtd + heat_stationary + eigenfrequency must be acyclic");
    assert_eq!(order.len(), 3);
}

#[test]
fn multi_source_heat_superposition_and_picard_damping_work_in_dfs() {
    // 2D rectangular lossy semiconductor slab with constant thermal conductivity k = 10 W/(m*K)
    // and fixed outer Dirichlet boundary T = 300 K:
    // Verify linear superposition: Delta T(Q_opt + Q_joule) == Delta T(Q_opt) + Delta T(Q_joule)!
    let slab_toml = r#"
format = 2
name = "const_lossy_slab"
kind = "semiconductor"
reference_temperature = "300 K"
density = "3000 kg/m^3"

[thermal]
conductivity = "10.0 W/(m*K)"
specific_heat = "700 J/(kg*K)"

[electrical]
conductivity = "2.0e4 S/m"

[dielectric]
eps_free = 9.0
loss_tangent = 0.05
"#;

    let (lx, ly, lz) = (6.0e-3, 6.0e-3, 3.0e-3);
    let build_base = |use_ems: bool, aux_opt: Option<&ProblemSpec>, anderson_m: usize, picard_damping: Option<f64>| {
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "title": "superpos", "dim": 3, "h": 3.2e-3 }));
        call(&mut e, "add_box", json!({ "name": "slab", "min": [0.0, 0.0, 0.0], "max": [lx, ly, lz] }));
        call(&mut e, "add_overlay", json!({ "regions": [{ "name": "core", "input": "slab" }] }));
        call(&mut e, "add_material", json!({ "name": "const_lossy_slab", "toml": slab_toml }));

        call(&mut e, "add_physics", json!({ "physics": "dfs", "study": "heat_stationary", "order": 1 }));
        call(&mut e, "set_material", json!({ "physics": "dfs", "region": "core", "material": "const_lossy_slab" }));
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "dfs", "on": "outer", "kind": "temperature", "params": { "value": 300.0 } }),
        );

        if use_ems {
            call(
                &mut e,
                "add_physics",
                json!({ "physics": "ems", "study": "driven", "order": 1, "study_params": { "freqs_hz": [1.0e10], "prom_tol": 0.0 } }),
            );
            call(&mut e, "set_material", json!({ "physics": "ems", "region": "core", "material": "const_lossy_slab" }));
            call(&mut e, "add_condition", json!({ "physics": "ems", "on": "outer & plane(x = 0)", "kind": "pmc" }));
            call(
                &mut e,
                "add_condition",
                json!({ "physics": "ems", "on": format!("outer & plane(x = {lx})"), "kind": "pmc" }),
            );
            call(
                &mut e,
                "add_condition",
                json!({
                    "physics": "ems",
                    "on": "outer & plane(y = 0)",
                    "kind": "lumped_port",
                    "params": { "name": "p1", "Z_0": 50.0, "direction": [0.0, 0.0, 1.0] }
                }),
            );
        }

        let mut loop_args = json!({
            "max_iters": 20,
            "rtol": 1e-8,
            "anderson_m": anderson_m,
            "source_scale": 100.0,
        });
        if let Some(aux) = aux_opt {
            loop_args.as_object_mut().unwrap().insert("auxiliary".into(), serde_json::to_value(aux).unwrap());
        }
        if let Some(beta) = picard_damping {
            loop_args.as_object_mut().unwrap().insert("picard_damping".into(), json!(beta));
        }
        call(&mut e, "set_coupled_loop", loop_args);
        e
    };

    let mut cond_spec = ProblemSpec::new("dfs", 1, "conduction");
    cond_spec.materials.insert("core".into(), MaterialAssign::Named("const_lossy_slab".into()));
    cond_spec.bcs.push(nyx_physics::BcSpec {
        on: "outer & plane(x = 0)".into(),
        kind: "ground".into(),
        params: json!({}),
    });
    cond_spec.bcs.push(nyx_physics::BcSpec {
        on: format!("outer & plane(x = {lx})"),
        kind: "voltage".into(),
        params: json!({ "value": 0.05 }),
    });

    // Case 1: EM source only
    let mut e1 = build_base(true, None, 5, None);
    call(&mut e1, "solve_run", json!({ "physics": ["ems", "dfs"] }));
    let t1_vals = e1.result("dfs").unwrap().0.solutions[0].field("T").unwrap().values.clone();

    // Case 2: Joule auxiliary source only
    let mut e2 = build_base(false, Some(&cond_spec), 5, None);
    call(&mut e2, "solve_run", json!({ "physics": "dfs" }));
    let t2_vals = e2.result("dfs").unwrap().0.solutions[0].field("T").unwrap().values.clone();

    // Case 3: Both EM + Joule sources summed additively in `dfs::heat_stationary`, solved via damped Picard (`anderson_m = 0, picard_damping = 0.85`)
    let mut e12 = build_base(true, Some(&cond_spec), 0, Some(0.85));
    call(&mut e12, "solve_run", json!({ "physics": ["ems", "dfs"] }));
    assert!(scalar_num(&e12, "dfs", "coupled_rel_residual") <= 1e-8);
    let t12_vals = e12.result("dfs").unwrap().0.solutions[0].field("T").unwrap().values.clone();

    assert_eq!(t1_vals.len(), t12_vals.len());
    let mut max_dt1 = 0.0_f64;
    let mut max_dt2 = 0.0_f64;
    let mut max_err = 0.0_f64;
    for ((&t1, &t2), &t12) in t1_vals.iter().zip(&t2_vals).zip(&t12_vals) {
        let dt1 = t1 - 300.0;
        let dt2 = t2 - 300.0;
        let dt12 = t12 - 300.0;
        max_dt1 = max_dt1.max(dt1);
        max_dt2 = max_dt2.max(dt2);
        max_err = max_err.max((dt12 - (dt1 + dt2)).abs());
    }
    assert!(max_dt1 > 1e-3 && max_dt2 > 1e-3, "both heat sources must heat slab: dt1={max_dt1}, dt2={max_dt2}");
    let rel_err = max_err / (max_dt1 + max_dt2);
    assert!(
        rel_err < 1e-8,
        "multi-source heat_source superposition violated: rel_err={rel_err:.3e} (max_err={max_err:.3e})"
    );
}

#[test]
fn cross_mesh_ems_sms_dfs_brillouin_thermal_loop_and_script_roundtrip() {
    let si_toml = r#"
format = 2
name = "si_cross_brillouin"
kind = "semiconductor"
point_group = "isotropic"
reference_temperature = "300 K"
density = "2329 kg/m^3"

[elastic]
unit = "GPa"
E = 170.0
nu = 0.28

[viscoelastic]
unit = "Pa*s"
eta11 = 0.0
eta12 = 0.0
eta44 = 0.0
cryo_qm_floor = 400.0

[photoelastic]
wavelength = "1.55 um"
p11 = -0.094
p12 = 0.017
p44 = -0.0555

[optical]
model = "constant"
n = 3.476

[thermal]
conductivity = "15.0 W/(m*K)"
specific_heat = "700 J/(kg*K)"
"#;

    let (w_core, h_core) = (0.45e-6, 0.22e-6);
    let (w_clad, h_clad) = (1.6e-6, 1.2e-6);
    let mut m = Model::new_2d();
    let clad = m.rect("clad_r", (-0.5 * w_clad, -0.5 * h_clad), (0.5 * w_clad, 0.5 * h_clad));
    let core = m.rect("core_r", (-0.5 * w_core, -0.5 * h_core), (0.5 * w_core, 0.5 * h_core));
    m.overlay(&[("clad", clad), ("core", core)]);
    m.size("core_fine", geom::select::Selector::parse("region(core)").unwrap(), Some(0.05e-6.into()), None, None);

    let mut proj = Project::new("Cross-Mesh Brillouin Thermal", 2);
    proj.geometry = m.list;
    proj.materials.insert("si_cross_brillouin".into(), si_toml.trim().into());
    // Distinct per-physics meshes across ems, sms, and dfs!
    proj.mesh = MeshSettings { h: 0.14e-6, ..Default::default() };
    proj.mesh_by_physics.insert(
        "sms".into(),
        MeshSettings { h: 0.055e-6, active_domains: Some(vec!["core".into()]), ..Default::default() },
    );
    proj.mesh_by_physics.insert("dfs".into(), MeshSettings { h: 0.12e-6, ..Default::default() });

    let freq = C0 / 1.55e-6;
    let k0 = 2.0 * PI / 1.55e-6;

    let mut ems = ProblemSpec::new("ems", 2, "modes");
    ems.study.params = json!({ "freq": freq, "n_modes": 1, "n_target": 2.4 });
    ems.materials.insert("core".into(), MaterialAssign::Named("si_cross_brillouin".into()));
    ems.materials.insert("clad".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));

    let q_bsbs = 2.0 * k0 * 2.3;
    let mut sms = ProblemSpec::new("sms", 2, "modes");
    sms.study.params = json!({ "n_modes": 8, "f_search": 14.0e9, "wavevector": q_bsbs });
    sms.materials.insert("core".into(), MaterialAssign::Named("si_cross_brillouin".into()));

    let mut dfs = ProblemSpec::new("dfs", 2, "heat_stationary");
    dfs.order = 1;
    dfs.materials.insert("core".into(), MaterialAssign::Named("si_cross_brillouin".into()));
    dfs.materials.insert("clad".into(), MaterialAssign::Props([("k".into(), 0.5)].into()));
    dfs.bcs.push(nyx_physics::BcSpec {
        on: "outer".into(),
        kind: "temperature".into(),
        params: json!({ "value": 300.0 }),
    });

    proj.physics = vec![ems, sms, dfs];
    proj.active = Some("ems".into());

    let mut eng = Engine::new();
    eng.set_project(proj);

    // Cold reference run to select the strongly coupled acoustic BSBS mode index
    call(&mut eng, "solve_run", json!({ "physics": ["ems", "sms"] }));
    let mut best_m = 1usize;
    let mut best_gb = -1.0_f64;
    for idx in 1..=8 {
        let rep = eng
            .analyse_with(
                "optomechanics",
                "ems",
                &json!({ "optical_mode": 1, "mechanical_mode": idx, "scattering": "backward" }),
            )
            .unwrap();
        let gb = rep["sbs_gain_w_inv_m_inv"].as_f64().unwrap_or(0.0);
        if gb > best_gb {
            best_gb = gb;
            best_m = idx;
        }
    }
    assert!(best_gb > 100.0, "expected strong SBS mode, got {best_gb}");

    // Enable cross-mesh Brillouin-thermal coupled loop via set_coupled_loop command
    call(
        &mut eng,
        "set_coupled_loop",
        json!({
            "max_iters": 10,
            "rtol": 1e-7,
            "anderson_m": 4,
            "picard_damping": 0.5,
            "brillouin": {
                "pump_power_w": 0.5,
                "stokes_power_w": 0.2,
                "length_m": 1.0e-3,
                "optical_mode": 1,
                "mechanical_mode": best_m,
                "scattering": "backward",
                "track_mode": true
            }
        }),
    );

    // Check Project JSON + scriptout replay round-trip (per-physics `mesh_by_physics` preserves JSON roundtrip,
    // and without `mesh_by_physics` `project_script` replays cleanly via `commands` form including `set_coupled_loop` + `brillouin`)
    let p_rt = Project::from_json(&eng.project().to_json()).unwrap();
    assert_eq!(&p_rt, eng.project());
    let mut p_shared = p_rt.clone();
    p_shared.mesh_by_physics.clear();
    let mut eng_shared = Engine::new();
    eng_shared.set_project(p_shared);
    let script_out = call(&mut eng_shared, "project_script", json!({ "form": "commands" }));
    assert_eq!(script_out["form"].as_str(), Some("commands"), "project_script must replay via commands form");
    let script = script_out["script"].as_str().expect("project_script string");
    assert!(
        script.contains("set_coupled_loop") && script.contains("brillouin"),
        "project_script replay must preserve coupled_loop + brillouin: {script}"
    );

    // Suppress unused helper warnings cleanly
    let _cfg = CoupledLoopConfig {
        brillouin: Some(BrillouinLoopConfig::default()),
        picard_damping: Some(0.5),
        ..Default::default()
    };

    call(&mut eng, "solve_run", json!({ "physics": ["ems", "sms", "dfs"] }));

    let p_sbs = scalar_num(&eng, "dfs", "coupled_brillouin_p_sbs_w");
    let p_heat = scalar_num(&eng, "dfs", "coupled_brillouin_p_heat_w");
    let p_heat_per_m = scalar_num(&eng, "dfs", "coupled_brillouin_p_heat_w_per_m");
    let f_visc = scalar_num(&eng, "dfs", "coupled_brillouin_f_visc");
    let t_max = scalar_num(&eng, "dfs", "T max (K)");
    assert!(p_sbs > 0.0 && p_heat > 0.0 && p_heat_per_m > 0.0);
    assert!((f_visc - 1.0).abs() < 1e-6, "pure material cryo_qm_floor must yield f_visc == 1, got {f_visc}");
    assert!(t_max > 300.0, "Brillouin phonon heating must raise core T_max > 300 K (got {t_max})");

    // Cross-mesh integrated heat on dfs mesh vs conservative Manley-Rowe linear power (W/m)
    let q_int = call(&mut eng, "integrate", json!({ "physics": "dfs", "expr": "Q_sbs" }))["value"].as_f64().unwrap();
    let rel_diff = (q_int - p_heat_per_m).abs() / p_heat_per_m;
    assert!(
        rel_diff < 1e-4,
        "cross-mesh Q_sbs integral {q_int:.6e} vs p_heat_per_m {p_heat_per_m:.6e} (rel={rel_diff:.3e})"
    );
}
