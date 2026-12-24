// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! End-to-end Engine verification of backward Brillouin scattering (`FR-BRI-1`),
//! cylindrical axisymmetric whispering-gallery Brillouin (`FR-BRI-2`), `stash_result` slot
//! pairing, and the large-radius microring -> straight waveguide physics convergence oracle (ADR 148).

use femcore::optical::C0;
use geom::model::Model;
use nyx_engine::project::{MeshSettings, Project};
use nyx_engine::Engine;
use nyx_physics::{MaterialAssign, ProblemSpec};
use serde_json::{json, Value};
use std::f64::consts::PI;

const SI_OPTOMECH_TOML: &str = r#"
format = 2
name = "si_optomech"
kind = "semiconductor"
point_group = "isotropic"
density = "2329 kg/m^3"

[elastic]
unit = "GPa"
E = 170.0
nu = 0.28

[photoelastic]
wavelength = "1.55 um"
p11 = -0.094
p12 = 0.017
p44 = -0.0555

[optical]
model = "constant"
n = 3.476
"#;

fn build_nanowire_project(w_core: f64, h_core: f64, n_target: f64, q_ac: f64, f_search_mech: f64) -> Project {
    let (w_clad, h_clad) = (1.6e-6, 1.2e-6);
    let mut m = Model::new_2d();
    let clad = m.rect("clad_r", (-0.5 * w_clad, -0.5 * h_clad), (0.5 * w_clad, 0.5 * h_clad));
    let core = m.rect("core_r", (-0.5 * w_core, -0.5 * h_core), (0.5 * w_core, 0.5 * h_core));
    m.overlay(&[("clad", clad), ("core", core)]);
    m.size("core_fine", geom::select::Selector::parse("region(core)").unwrap(), Some(0.045e-6.into()), None, None);

    let mut proj = Project::new("Suspended Si Nanowire SBS", 2);
    proj.geometry = m.list;
    proj.materials.insert("si_optomech".into(), SI_OPTOMECH_TOML.trim().into());
    proj.mesh = MeshSettings { h: 0.11e-6, ..Default::default() };
    proj.mesh_by_physics.insert(
        "sms".into(),
        MeshSettings { h: 0.04e-6, active_domains: Some(vec!["core".into()]), ..Default::default() },
    );

    let freq = C0 / 1.55e-6;
    let mut ems = ProblemSpec::new("ems", 2, "modes");
    ems.study.params = json!({ "freq": freq, "n_modes": 2, "n_target": n_target });
    ems.materials.insert("core".into(), MaterialAssign::Named("si_optomech".into()));
    ems.materials.insert("clad".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));

    let mut sms = ProblemSpec::new("sms", 2, "modes");
    sms.study.params = json!({ "n_modes": 10, "f_search": f_search_mech, "wavevector": q_ac });
    sms.materials.insert("core".into(), MaterialAssign::Named("si_optomech".into()));

    proj.physics = vec![ems, sms];
    proj
}

fn build_microring_project(
    r_center: f64,
    w_core: f64,
    h_core: f64,
    m_opt: i64,
    m_mech: i64,
    f_search_mech: f64,
) -> Project {
    let (r_in_clad, r_out_clad) = (r_center - 0.8e-6, r_center + 0.8e-6);
    let h_clad = 1.2e-6;
    let mut m = Model::new_2d();
    let clad = m.rect("clad_r", (r_in_clad, -0.5 * h_clad), (r_out_clad, 0.5 * h_clad));
    let core = m.rect("core_r", (r_center - 0.5 * w_core, -0.5 * h_core), (r_center + 0.5 * w_core, 0.5 * h_core));
    m.overlay(&[("clad", clad), ("core", core)]);
    m.size("core_fine", geom::select::Selector::parse("region(core)").unwrap(), Some(0.045e-6.into()), None, None);

    let mut proj = Project::new("Axisym Si Microring SBS", 2);
    proj.geometry = m.list;
    proj.materials.insert("si_optomech".into(), SI_OPTOMECH_TOML.trim().into());
    proj.mesh = MeshSettings { h: 0.11e-6, ..Default::default() };
    proj.mesh_by_physics.insert(
        "sms".into(),
        MeshSettings { h: 0.04e-6, active_domains: Some(vec!["core".into()]), ..Default::default() },
    );

    let f_opt = C0 / 1.55e-6;
    let mut ems = ProblemSpec::new("ems", 2, "axisymmetric_modes");
    ems.study.params = json!({ "f_search": f_opt, "azimuthal_order": m_opt, "n_modes": 2 });
    ems.materials.insert("core".into(), MaterialAssign::Named("si_optomech".into()));
    ems.materials.insert("clad".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));

    let mut sms = ProblemSpec::new("sms", 2, "axisymmetric_eigenfrequency");
    sms.study.params = json!({ "n_modes": 10, "f_search": f_search_mech, "azimuthal_order": m_mech });
    sms.materials.insert("core".into(), MaterialAssign::Named("si_optomech".into()));

    proj.physics = vec![ems, sms];
    proj
}

fn best_coupled_mode(eng: &Engine, params_base: Value, n_mech: usize) -> (usize, Value) {
    let mut best_idx = 0usize;
    let mut best_gb = -1.0_f64;
    let mut best_rep = Value::Null;
    let mut dbg = Vec::new();
    for idx in 1..=n_mech {
        let mut p = params_base.clone();
        p.as_object_mut().unwrap().insert("mechanical_mode".into(), json!(idx));
        let r = eng.analyse_with("optomechanics", "ems", &p).expect("optomechanics");
        let f_m = r["mechanical_freq_hz"].as_f64().unwrap_or(0.0);
        let gb = r["sbs_gain_w_inv_m_inv"].as_f64().unwrap_or(-1.0);
        let g0 = r["g_0_abs_hz"].as_f64().unwrap_or(-1.0);
        dbg.push(format!("m={idx}: f={f_m:.3e} g0={g0:.3e} gb={gb:.3e}"));
        if f_m < 1e9 {
            continue;
        }
        if gb > best_gb {
            best_gb = gb;
            best_idx = idx;
            best_rep = r;
        }
    }
    assert!(best_gb > 0.0, "no coupled mechanical mode found: {:?}", dbg);
    (best_idx, best_rep)
}

#[test]
fn oracle_a_and_b_nanowire_backward_sbs_matches_stashed_negative_ntarget_and_large_radius_ring_limit() {
    let (w_core, h_core) = (0.45e-6, 0.22e-6);
    let k0 = 2.0 * PI / 1.55e-6;

    // Step 1: Solve forward TE0 mode on suspended Si nanowire
    let mut eng = Engine::new();
    eng.set_project(build_nanowire_project(w_core, h_core, 2.5, 0.0, 9.0e9));
    let j_ems = eng.start_solve(Some(vec!["ems".into()])).unwrap();
    eng.wait(j_ems).unwrap();
    let n_eff_fwd = eng.result("ems").unwrap().0.solutions[0].eigenvalue.unwrap()[0];
    assert!(n_eff_fwd > 1.8 && n_eff_fwd < 3.4, "unexpected n_eff = {n_eff_fwd}");
    eng.stash_result("ems", "pump_fwd").unwrap();

    // Solve explicit backward mode with negative n_target and stash as "stokes_bwd"
    eng.call(
        "set_study",
        &json!({ "physics": "ems", "kind": "modes", "params": { "freq": C0 / 1.55e-6, "n_modes": 2, "n_target": -2.5 } }),
    )
    .unwrap();
    let j_bwd = eng.start_solve(Some(vec!["ems".into()])).unwrap();
    eng.wait(j_bwd).unwrap();
    let n_eff_bwd = eng.result("ems").unwrap().0.solutions[0].eigenvalue.unwrap()[0];
    assert!((n_eff_bwd + n_eff_fwd).abs() / n_eff_fwd < 1e-12);
    eng.stash_result("ems", "stokes_bwd").unwrap();

    // Solve FSBS at q = 0
    let j_sms_fsbs = eng.start_solve(Some(vec!["sms".into()])).unwrap();
    eng.wait(j_sms_fsbs).unwrap();
    let (_, rep_fsbs) =
        best_coupled_mode(&eng, json!({ "optical_slot": "pump_fwd", "optical_mode": 1, "length_y_m": 1.0 }), 10);
    assert!(rep_fsbs["sbs_gain_w_inv_m_inv"].as_f64().unwrap() > 100.0);

    // Solve BSBS at q = 2 * k0 * n_eff around ~12-16 GHz
    let q_bsbs = 2.0 * k0 * n_eff_fwd;
    eng.call(
        "set_study",
        &json!({ "physics": "sms", "kind": "modes", "params": { "n_modes": 10, "f_search": 14.0e9, "wavevector": q_bsbs } }),
    )
    .unwrap();
    let j_sms_bsbs = eng.start_solve(Some(vec!["sms".into()])).unwrap();
    eng.wait(j_sms_bsbs).unwrap();
    let (m_idx, rep_bsbs_single) = best_coupled_mode(
        &eng,
        json!({ "optical_slot": "pump_fwd", "optical_mode": 1, "scattering": "backward", "length_y_m": 1.0 }),
        10,
    );
    let rep_bsbs_slot = eng
        .analyse_with(
            "optomechanics",
            "ems",
            &json!({
                "optical_slot": "pump_fwd",
                "stokes_slot": "stokes_bwd",
                "optical_mode": 1,
                "stokes_mode": 1,
                "mechanical_mode": m_idx,
                "length_y_m": 1.0
            }),
        )
        .unwrap();

    // Oracle A assertion: single-solve scattering="backward" vs stashed n_target < 0 matches to < 1e-10!
    for key in ["g_pe_abs_hz", "g_mb_abs_hz", "g_0_abs_hz", "sbs_gain_w_inv_m_inv"] {
        let a = rep_bsbs_single[key].as_f64().unwrap();
        let b = rep_bsbs_slot[key].as_f64().unwrap();
        assert!((a - b).abs() / a.max(1e-30) < 1e-10, "Oracle A {key} mismatch: single={a:.12e} vs slot={b:.12e}");
    }

    // Oracle B: Large-radius axisymmetric microring (R = 500 um) at m = round(R * k0 * n_eff) and M = 2*m
    let r_ring = 500.0e-6;
    let l_ring = 2.0 * PI * r_ring;
    let m_opt = (r_ring * k0 * n_eff_fwd).round() as i64;
    let m_mech = 2 * m_opt;
    let f_bsbs_wg = rep_bsbs_single["mechanical_freq_hz"].as_f64().unwrap();

    let mut eng_ring = Engine::new();
    eng_ring.set_project(build_microring_project(r_ring, w_core, h_core, m_opt, m_mech, f_bsbs_wg));
    let jr = eng_ring.start_solve(None).unwrap();
    eng_ring.wait(jr).unwrap();
    eng_ring.stash_result("ems", "ring_p").unwrap();

    // Pick mechanical mode closest in frequency to waveguide BSBS mode with strong G_B
    let (_, rep_ring) = best_coupled_mode(
        &eng_ring,
        json!({ "optical_slot": "ring_p", "optical_mode": 1, "scattering": "backward" }),
        10,
    );

    // Cross-check stashed -m Stokes solve vs single-solve scattering="backward" on the ring!
    eng_ring
        .call(
            "set_study",
            &json!({ "physics": "ems", "kind": "axisymmetric_modes", "params": { "f_search": C0 / 1.55e-6, "azimuthal_order": -m_opt, "n_modes": 2 } }),
        )
        .unwrap();
    let jrs = eng_ring.start_solve(Some(vec!["ems".into()])).unwrap();
    eng_ring.wait(jrs).unwrap();
    eng_ring.stash_result("ems", "ring_s").unwrap();
    let ring_mech_idx = rep_ring["mechanical_mode"].as_u64().unwrap();
    let rep_ring_stashed = eng_ring
        .analyse_with(
            "optomechanics",
            "ems",
            &json!({
                "optical_slot": "ring_p",
                "stokes_slot": "ring_s",
                "optical_mode": 1,
                "stokes_mode": 1,
                "mechanical_mode": ring_mech_idx
            }),
        )
        .unwrap();
    assert!(
        (rep_ring["g_0_abs_hz"].as_f64().unwrap() - rep_ring_stashed["g_0_abs_hz"].as_f64().unwrap()).abs()
            / rep_ring["g_0_abs_hz"].as_f64().unwrap()
            < 1e-10
    );

    // Oracle B scaling check: ring g_0 * sqrt(2*pi*R) matches 1m waveguide g_0 (L=1m), and G_B matches!
    let scale_l = l_ring.sqrt();
    let f_ring = rep_ring["mechanical_freq_hz"].as_f64().unwrap();
    let gpe_wg = rep_bsbs_single["g_pe_abs_hz"].as_f64().unwrap();
    let gmb_wg = rep_bsbs_single["g_mb_abs_hz"].as_f64().unwrap();
    let g0_wg = rep_bsbs_single["g_0_abs_hz"].as_f64().unwrap();
    let gb_wg = rep_bsbs_single["sbs_gain_w_inv_m_inv"].as_f64().unwrap();

    let gpe_ring_scaled = rep_ring["g_pe_abs_hz"].as_f64().unwrap() * scale_l;
    let gmb_ring_scaled = rep_ring["g_mb_abs_hz"].as_f64().unwrap() * scale_l;
    let g0_ring_scaled = rep_ring["g_0_abs_hz"].as_f64().unwrap() * scale_l;
    let gb_ring = rep_ring["sbs_gain_w_inv_m_inv"].as_f64().unwrap();

    assert!((f_ring - f_bsbs_wg).abs() / f_bsbs_wg < 0.02, "f_mech: ring={f_ring:e} vs wg={f_bsbs_wg:e}");
    assert!((gpe_ring_scaled - gpe_wg).abs() / gpe_wg < 0.02, "g_PE: ring={gpe_ring_scaled:e} vs wg={gpe_wg:e}");
    assert!((gmb_ring_scaled - gmb_wg).abs() / gmb_wg < 0.02, "g_MB: ring={gmb_ring_scaled:e} vs wg={gmb_wg:e}");
    assert!((g0_ring_scaled - g0_wg).abs() / g0_wg < 0.02, "g_0: ring={g0_ring_scaled:e} vs wg={g0_wg:e}");
    assert!((gb_ring - gb_wg).abs() / gb_wg < 0.03, "G_B: ring={gb_ring:e} vs wg={gb_wg:e}");
}

#[test]
fn c4_optomechanics_rejects_out_of_range_optical_library_material() {
    let mut eng = Engine::new();
    // Solve with inline `si_optomech`, then switch the optical region to library `silicon`
    // (1.2-14 um optical range) and evaluate optomechanics at 258 THz (~1.16 um, outside 1.2-14 um).
    eng.set_project(build_nanowire_project(0.45e-6, 0.22e-6, 2.4, 1.8e7, 1.0e10));
    let jr = eng.start_solve(None).unwrap();
    eng.wait(jr).unwrap();

    // Update the optical material assignment to library `silicon` and evaluate optomechanics at 258 THz.
    eng.call("set_material", &json!({ "physics": "ems", "region": "core", "material": "silicon" })).unwrap();
    let err = eng
        .analyse_with(
            "optomechanics",
            "ems",
            &json!({ "optical_freq_hz": 258.0e12, "optical_mode": 1, "mechanical_mode": 1 }),
        )
        .unwrap_err();
    let msg = err.to_string();
    assert!(
        msg.contains("optomechanics: failed to evaluate optical materials") && msg.contains("range"),
        "expected explicit out-of-range optical material error, got: {msg}"
    );
}
