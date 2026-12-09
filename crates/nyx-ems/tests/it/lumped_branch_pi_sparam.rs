// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 2 Stage 2.2 integration verification: `PiNetwork` (CPW airbridges in cavity & driven),
//! `TabulatedSParam` (`.s1p` & `.s2p` in driven, `Error::Unsupported` in cavity, non-reciprocal LU
//! fallback), `lumped_branch` end-to-end solve, mixed-mesh `PiNetwork`, and unlocked Phase 0A
//! `CircuitRom` extraction alongside passive `lumped_element`s.

use femcore::meshing::geomdrive::MeshedGeom;
use femcore::meshing::{mesh_model, MeshPlan};
use geom::model::Model;
use nyx_ems::{solve_cavity_mixed, solve_driven_mixed, Ems, Problem, Study};
use nyx_physics::lumped::{calibrate_airbridge_pi_network, AirbridgeCalibrationParams};
use nyx_physics::{
    BcSpec, CircuitRom, Ctx, DrivenPortData, Error, LabelResolver, MaterialAssign, Mesh, Physics, ProblemSpec,
};
use serde_json::json;
use std::f64::consts::PI;

struct MultiGeomResolver {
    geom: MeshedGeom,
    groups: Vec<(String, Vec<String>)>,
}

impl MultiGeomResolver {
    fn new(geom: MeshedGeom, groups: Vec<(&str, Vec<&str>)>) -> Self {
        Self {
            geom,
            groups: groups
                .into_iter()
                .map(|(k, vs)| (k.to_string(), vs.into_iter().map(str::to_string).collect()))
                .collect(),
        }
    }
}

impl LabelResolver for MultiGeomResolver {
    fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
        let v = self.geom.domains(region);
        if v.is_empty() {
            Err(Error::invalid(format!("no region '{region}'")))
        } else {
            Ok(v)
        }
    }

    fn boundaries(&self, selector: &str) -> Result<Vec<i32>, Error> {
        if let Some((_, members)) = self.groups.iter().find(|(k, _)| k == selector) {
            let mut labels = Vec::new();
            for m in members {
                labels.extend(self.geom.boundary(m));
            }
            if !labels.is_empty() {
                return Ok(labels);
            }
        }
        let v = self.geom.boundary(selector);
        if !v.is_empty() {
            return Ok(v);
        }
        Err(Error::invalid(format!("no boundary '{selector}'")))
    }
}

/// Builds a grounded 3D quarter-wave CPW resonator (`cpw_trace` grounded at `y = 0` and open at `y = 1.95 mm`)
/// with lateral ground planes and a two-slot central airbridge sheet near the open-end voltage antinode.
fn build_cpw_airbridge_mesh() -> MultiGeomResolver {
    let mut m = Model::new_3d();
    let (w_box, l_box, h_sub, h_air) = (1.6e-3, 2.2e-3, 300e-6, 300e-6);
    let si = m.box_("si_box", (-w_box / 2.0, 0.0, -h_sub), (w_box / 2.0, l_box, 0.0));
    let air = m.box_("air_box", (-w_box / 2.0, 0.0, 0.0), (w_box / 2.0, l_box, h_air));

    let trace = m.rect("trace_2d", (-60e-6, 0.0), (60e-6, l_box - 250e-6));
    m.sheet("cpw_trace", trace, 0.0);

    let gnd_l = m.rect("gnd_l_2d", (-w_box / 2.0, 0.0), (-160e-6, l_box));
    m.sheet("cpw_gnd_l", gnd_l, 0.0);

    let gnd_r = m.rect("gnd_r_2d", (160e-6, 0.0), (w_box / 2.0, l_box));
    m.sheet("cpw_gnd_r", gnd_r, 0.0);

    // Place airbridge near the open-end voltage antinode where E_even is maximal.
    let ab_l = m.rect("ab_l_2d", (-160e-6, 1.5e-3), (-60e-6, 1.85e-3));
    m.sheet("ab_left", ab_l, 0.0);

    let ab_r = m.rect("ab_r_2d", (60e-6, 1.5e-3), (160e-6, 1.85e-3));
    m.sheet("ab_right", ab_r, 0.0);

    m.overlay(&[("si", si), ("air", air)]);
    let g = mesh_model(&m.list, &MeshPlan::simple(220e-6)).expect("3D CPW airbridge mesh");
    MultiGeomResolver::new(g, vec![("ab_sheet", vec!["ab_left", "ab_right"])])
}

/// Builds a 3D CPW structure with isolated left/right ground islands to directly measure
/// slotline-mode stiffening from the `PiNetwork` series arch `(b_1 - b_2)`.
fn build_isolated_gnd_cpw_mesh() -> MultiGeomResolver {
    let mut m = Model::new_3d();
    let (w_box, l_box, h_sub, h_air) = (1.6e-3, 2.2e-3, 300e-6, 300e-6);
    let si = m.box_("si_box", (-w_box / 2.0, 0.0, -h_sub), (w_box / 2.0, l_box, 0.0));
    let air = m.box_("air_box", (-w_box / 2.0, 0.0, 0.0), (w_box / 2.0, l_box, h_air));

    let trace = m.rect("trace_2d", (-60e-6, 150e-6), (60e-6, l_box - 150e-6));
    m.sheet("cpw_trace", trace, 0.0);

    let gnd_l = m.rect("gnd_l_2d", (-600e-6, 150e-6), (-160e-6, l_box - 150e-6));
    m.sheet("cpw_gnd_l", gnd_l, 0.0);

    let gnd_r = m.rect("gnd_r_2d", (160e-6, 150e-6), (600e-6, l_box - 150e-6));
    m.sheet("cpw_gnd_r", gnd_r, 0.0);

    let ab_l = m.rect("ab_l_2d", (-160e-6, 250e-6), (-60e-6, 550e-6));
    m.sheet("ab_left", ab_l, 0.0);

    let ab_r = m.rect("ab_r_2d", (60e-6, 250e-6), (160e-6, 550e-6));
    m.sheet("ab_right", ab_r, 0.0);

    m.overlay(&[("si", si), ("air", air)]);
    let g = mesh_model(&m.list, &MeshPlan::simple(220e-6)).expect("3D isolated-ground CPW mesh");
    MultiGeomResolver::new(g, vec![("ab_sheet", vec!["ab_left", "ab_right"])])
}

/// Builds a compact two-pad sub-mm 3D test fixture with two parallel gap sheets (`port_sheet` and `load_sheet`)
/// bridging `pad_minus` and `pad_plus`, plus a `cpw_even` two-slot sheet for `.s2p` / `PiNetwork` parity tests.
fn build_two_pad_port_and_load_mesh() -> MultiGeomResolver {
    let mut m = Model::new_3d();
    let (w_box, l_box, h_sub, h_air) = (1.2e-3, 1.2e-3, 250e-6, 250e-6);
    let si = m.box_("si_box", (-w_box / 2.0, -l_box / 2.0, -h_sub), (w_box / 2.0, l_box / 2.0, 0.0));
    let air = m.box_("air_box", (-w_box / 2.0, -l_box / 2.0, 0.0), (w_box / 2.0, l_box / 2.0, h_air));

    let pad_m = m.rect("pad_m_2d", (-300e-6, -350e-6), (300e-6, -50e-6));
    m.sheet("pad_minus", pad_m, 0.0);

    let pad_p = m.rect("pad_p_2d", (-300e-6, 50e-6), (300e-6, 350e-6));
    m.sheet("pad_plus", pad_p, 0.0);

    let port_2d = m.rect("port_2d", (-240e-6, -50e-6), (-60e-6, 50e-6));
    m.sheet("port_sheet", port_2d, 0.0);

    let load_2d = m.rect("load_2d", (60e-6, -50e-6), (240e-6, 50e-6));
    m.sheet("load_sheet", load_2d, 0.0);

    m.overlay(&[("si", si), ("air", air)]);
    let g = mesh_model(&m.list, &MeshPlan::simple(200e-6)).expect("3D two-pad port/load mesh");
    MultiGeomResolver::new(g, vec![])
}

fn c(re: f64, im: f64) -> femcore::linalg::csr::C {
    femcore::linalg::csr::c(re, im)
}

#[test]
fn pi_network_cpw_even_airbridge_cavity_shift_slotline_and_loss() {
    let resolver = build_cpw_airbridge_mesh();
    let ex = Mesh::from_solver_mesh(&resolver.geom.mesh).unwrap();

    let make_cav = |extra_bcs: Vec<BcSpec>| {
        let mut s = ProblemSpec::new("ems", 2, "cavity");
        s.study.params = json!({ "n_modes": 2, "f_search": 14.0e9, "f_min": 2.0e9 });
        s.materials.insert("si".into(), MaterialAssign::Props([("eps_r".into(), 11.45)].into()));
        s.materials.insert("air".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
        for sh in ["cpw_trace", "cpw_gnd_l", "cpw_gnd_r"] {
            s.bcs.push(BcSpec { on: sh.into(), kind: "pec".into(), params: json!({}) });
        }
        s.bcs.extend(extra_bcs);
        s
    };

    let mode_eig = |res: &nyx_physics::SolveResult, idx: usize| -> [f64; 2] {
        res.solutions[idx].eigenvalue.unwrap_or_else(|| [res.solutions[idx].value.unwrap(), 0.0])
    };

    // Baseline unloaded CPW cavity: extract fundamental quarter-wave even resonance frequency.
    let res_base = Ems.solve(&ex, &make_cav(vec![]), &mut Ctx::new(&resolver)).expect("baseline CPW cavity");
    let [f_base, f_base_im] = mode_eig(&res_base, 0);
    assert!(f_base_im.abs() < 1e-3, "lossless baseline cavity must have real eigenvalue (f_im={f_base_im})");

    // 1. Calibrated lossless airbridge PiNetwork (cpw_even): C_br = c_shunt_start + c_shunt_end lowers f_even,
    // doubling C_br approximately doubles the downward shift, and eigenvalue stays purely real.
    let cal_1 = calibrate_airbridge_pi_network(&AirbridgeCalibrationParams::from_stepped_geometry(
        100.0e-6, 3.0e-6, 120.0e-6, 100.0e-6, 320.0e-6,
    ))
    .unwrap();
    let cal_2 = calibrate_airbridge_pi_network(&AirbridgeCalibrationParams::from_stepped_geometry(
        100.0e-6, 1.5e-6, // half deck height -> larger C_br, smaller L_arch
        120.0e-6, 100.0e-6, 320.0e-6,
    ))
    .unwrap();
    let (r1, c1_a, c2_a) = match cal_1 {
        nyx_physics::lumped::BranchModel::PiNetwork { r_series_ohm, c_shunt_start_f, c_shunt_end_f, .. } => {
            (r_series_ohm, c_shunt_start_f, c_shunt_end_f)
        }
        _ => panic!("expected PiNetwork"),
    };
    let c1_b = match cal_2 {
        nyx_physics::lumped::BranchModel::PiNetwork { c_shunt_start_f, .. } => c_shunt_start_f,
        _ => panic!("expected PiNetwork"),
    };
    assert!(r1.abs() < 1e-18 && (c1_a - c2_a).abs() < 1e-24 && c1_b > 1.5 * c1_a);

    let pi_bc = |c1: f64, c2: f64, g1: f64, g2: f64, l_ser: f64, r_ser: f64| BcSpec {
        on: "ab_sheet".into(),
        kind: "lumped_element".into(),
        params: json!({
            "name": "airbridge",
            "topology": "pi_network",
            "r_series_ohm": r_ser,
            "l_series_h": l_ser,
            "g_shunt_start_s": g1,
            "c_shunt_start_f": c1,
            "g_shunt_end_s": g2,
            "c_shunt_end_f": c2,
            "direction": [1.0, 0.0, 0.0],
            "mode": "cpw_even"
        }),
    };

    // Scale C_br cleanly into the fF regime to see crisp downward resonance shifts above discretization noise.
    let c_half = 40.0e-15;
    let res_pi1 = Ems
        .solve(&ex, &make_cav(vec![pi_bc(c_half, c_half, 0.0, 0.0, 2.0e-11, 0.0)]), &mut Ctx::new(&resolver))
        .expect("lossless PiNetwork cavity (C_br)");
    let res_pi2 = Ems
        .solve(
            &ex,
            &make_cav(vec![pi_bc(2.0 * c_half, 2.0 * c_half, 0.0, 0.0, 2.0e-11, 0.0)]),
            &mut Ctx::new(&resolver),
        )
        .expect("lossless PiNetwork cavity (2*C_br)");
    let [f1, f1_im] = mode_eig(&res_pi1, 0);
    let [f2, _] = mode_eig(&res_pi2, 0);
    let df1 = f_base - f1;
    let df2 = f_base - f2;
    assert!(df1 > 0.2e9, "capacitive PiNetwork bridge must lower even CPW resonance (df1={df1:.3e} Hz)");
    assert!(df2 > df1 * 1.4 && f2 < f1, "doubling C_br must increase downward shift (df1={df1:.3e}, df2={df2:.3e})");
    assert!(f1_im.abs() < 1e-3, "lossless PiNetwork cavity eigenvalue must stay purely real (f_im={f1_im})");

    // 2. Varying l_series_h across (b_1 - b_2) must NOT short the symmetric even CPW mode,
    // while dramatically shifting the slotline ground-to-ground mode on isolated ground planes!
    let res_l_low = Ems
        .solve(&ex, &make_cav(vec![pi_bc(c_half, c_half, 0.0, 0.0, 5.0e-10, 0.0)]), &mut Ctx::new(&resolver))
        .unwrap();
    let res_l_high = Ems
        .solve(&ex, &make_cav(vec![pi_bc(c_half, c_half, 0.0, 0.0, 1.0e-12, 0.0)]), &mut Ctx::new(&resolver))
        .unwrap();
    let even_diff = (mode_eig(&res_l_low, 0)[0] - mode_eig(&res_l_high, 0)[0]).abs();
    assert!(
        even_diff < 1e-3 * f1,
        "series arch L_series must preserve even CPW mode (diff={even_diff:.3e} Hz vs f1={f1:.3e} Hz)"
    );

    let iso_res = build_isolated_gnd_cpw_mesh();
    let iso_ex = Mesh::from_solver_mesh(&iso_res.geom.mesh).unwrap();
    let make_iso = |f_search_hz: f64, l_ser: f64| {
        let mut s = ProblemSpec::new("ems", 2, "cavity");
        s.study.params = json!({ "n_modes": 1, "f_search": f_search_hz, "f_min": 2.0e9 });
        s.materials.insert("si".into(), MaterialAssign::Props([("eps_r".into(), 11.45)].into()));
        s.materials.insert("air".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
        for sh in ["cpw_trace", "cpw_gnd_l", "cpw_gnd_r"] {
            s.bcs.push(BcSpec { on: sh.into(), kind: "pec".into(), params: json!({}) });
        }
        s.bcs.push(pi_bc(c_half, c_half, 0.0, 0.0, l_ser, 0.0));
        s
    };
    let f_slot_500 =
        mode_eig(&Ems.solve(&iso_ex, &make_iso(10.0e9, 500.0e-12), &mut Ctx::new(&iso_res)).unwrap(), 0)[0];
    let f_slot_100 =
        mode_eig(&Ems.solve(&iso_ex, &make_iso(13.0e9, 100.0e-12), &mut Ctx::new(&iso_res)).unwrap(), 0)[0];
    let f_slot_25 = mode_eig(&Ems.solve(&iso_ex, &make_iso(14.0e9, 25.0e-12), &mut Ctx::new(&iso_res)).unwrap(), 0)[0];
    assert!(
        f_slot_25 > f_slot_100 + 0.5e9 && f_slot_100 > f_slot_500 + 2.0e9,
        "smaller L_series must monotonically stiffen slotline mode upward against strip inductance (f(500pH)={f_slot_500:.3e}, f(100pH)={f_slot_100:.3e}, f(25pH)={f_slot_25:.3e})"
    );

    // 3. Lossy PiNetwork (g_shunt > 0) produces finite complex Q and smaller Q for larger conductance.
    let res_loss_lo = Ems
        .solve(&ex, &make_cav(vec![pi_bc(c_half, c_half, 5e-4, 5e-4, 2.0e-11, 0.0)]), &mut Ctx::new(&resolver))
        .unwrap();
    let res_loss_hi = Ems
        .solve(&ex, &make_cav(vec![pi_bc(c_half, c_half, 2e-3, 2e-3, 2.0e-11, 0.0)]), &mut Ctx::new(&resolver))
        .unwrap();
    let q_lo = res_loss_lo.scalar("Q1").expect("lossy PiNetwork must yield finite Q1");
    let q_hi = res_loss_hi.scalar("Q1").expect("lossy PiNetwork must yield finite Q1");
    assert!(
        q_lo > 0.0 && q_hi > 0.0 && q_hi < q_lo,
        "higher shunt conductance must reduce Q (q_lo={q_lo}, q_hi={q_hi})"
    );
    assert!(mode_eig(&res_loss_lo, 0)[1] > 0.0);
}

#[test]
fn pi_network_driven_circuit_rom_unlocked_and_psd() {
    let resolver = build_cpw_airbridge_mesh();
    let ex = Mesh::from_solver_mesh(&resolver.geom.mesh).unwrap();

    // Place a lumped_port at one end of the trace (wait: add a lumped_port across left/right slot at port sheet
    // by using ab_left as a gap? Better: use two-pad mesh where port_sheet is lumped_port and load_sheet is PiNetwork!).
    drop((resolver, ex));
    let resolver = build_two_pad_port_and_load_mesh();
    let ex = Mesh::from_solver_mesh(&resolver.geom.mesh).unwrap();

    // 21-point PROM sweep with a passive lossy single-mode PiNetwork lumped_element + lumped_port ->
    // MUST unlock CircuitRom::of(&res).is_some() with PSD k_r, m_r, c_r!
    let mut spec = ProblemSpec::new("ems", 1, "driven");
    spec.study.params = json!({
        "f_min": 4.0e9,
        "f_max": 12.0e9,
        "n_points": 21,
        "sweep_mode": "prom",
        "prom_tol": 1e-4
    });
    spec.materials.insert("si".into(), MaterialAssign::Props([("eps_r".into(), 11.45)].into()));
    spec.materials.insert("air".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
    spec.bcs.push(BcSpec { on: "pad_minus".into(), kind: "pec".into(), params: json!({}) });
    spec.bcs.push(BcSpec { on: "pad_plus".into(), kind: "pec".into(), params: json!({}) });
    spec.bcs.push(BcSpec {
        on: "port_sheet".into(),
        kind: "lumped_port".into(),
        params: json!({ "name": "p1", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0] }),
    });
    spec.bcs.push(BcSpec {
        on: "load_sheet".into(),
        kind: "lumped_element".into(),
        params: json!({
            "name": "pi_load",
            "topology": "pi_network",
            "r_series_ohm": 200.0,
            "c_shunt_start_f": 50.0e-15,
            "c_shunt_end_f": 50.0e-15,
            "direction": [0.0, 1.0, 0.0]
        }),
    });

    let res_prom = Ems.solve(&ex, &spec, &mut Ctx::new(&resolver)).expect("PROM with PiNetwork lumped_element");
    let rom = CircuitRom::of(&res_prom)
        .expect("Phase 0A CircuitRom must be extracted when passive lumped_element is present");
    assert!(rom.r_dyn > 0 && !rom.k_r.is_empty() && !rom.m_r.is_empty());
    assert!(!rom.c_r.is_empty(), "resistive PiNetwork loss must populate passive c_r in CircuitRom");
    // Check symmetry + diagonal non-negativity of c_r, k_r, m_r
    let r = rom.r_dyn;
    for i in 0..r {
        assert!(rom.m_r[i][i] > 0.0 && rom.k_r[i][i] >= 0.0 && rom.c_r[i][i] >= 0.0);
        for j in 0..r {
            assert!((rom.k_r[i][j] - rom.k_r[j][i]).abs() <= 1e-10 * rom.k_r[i][i].max(1.0));
            assert!((rom.c_r[i][j] - rom.c_r[j][i]).abs() <= 1e-10 * rom.c_r[i][i].max(1.0));
        }
    }

    // Verify end-to-end `lumped_branch` `rlc` + `thevenin_port` + `Parallel` `lumped_element` CircuitRom unlock
    let mut spec_par = spec.clone();
    spec_par.bcs[2] = BcSpec {
        on: "port_sheet".into(),
        kind: "lumped_branch".into(),
        params: json!({
            "name": "p1",
            "model": "thevenin_port",
            "Z_0": 50.0,
            "v_source": 1.0,
            "z_source": 50.0,
            "direction": [0.0, 1.0, 0.0]
        }),
    };
    spec_par.bcs[3] = BcSpec {
        on: "load_sheet".into(),
        kind: "lumped_branch".into(),
        params: json!({
            "name": "par_rlc",
            "model": "rlc",
            "topology": "parallel",
            "r_ohm": 500.0,
            "l_h": 5.0e-9,
            "c_f": 60.0e-15,
            "direction": [0.0, 1.0, 0.0]
        }),
    };
    let res_par_rom =
        Ems.solve(&ex, &spec_par, &mut Ctx::new(&resolver)).expect("PROM with parallel RLC lumped_branch");
    assert!(
        CircuitRom::of(&res_par_rom).is_some_and(|r| r.r_dyn > 0 && !r.c_r.is_empty()),
        "CircuitRom must unlock for passive parallel RLC lumped_element/lumped_branch"
    );

    // Cross-validate PROM S11 against uniform HDM and check passivity |S11| <= 1 + 1e-9.
    let mut spec_uni = spec.clone();
    spec_uni.study.params = json!({ "f_min": 4.0e9, "f_max": 12.0e9, "n_points": 21, "sweep_mode": "uniform" });
    let res_uni = Ems.solve(&ex, &spec_uni, &mut Ctx::new(&resolver)).unwrap();
    let d_prom = DrivenPortData::of(&res_prom).unwrap();
    let d_uni = DrivenPortData::of(&res_uni).unwrap();
    for k in 0..21 {
        let sp = c(d_prom.s_matrix[k][0][0][0], d_prom.s_matrix[k][0][0][1]);
        let su = c(d_uni.s_matrix[k][0][0][0], d_uni.s_matrix[k][0][0][1]);
        assert!(sp.norm() <= 1.0 + 1e-9, "passive S11 violated bound: {}", sp.norm());
        assert!((sp - su).norm() < 5e-4, "PROM vs uniform mismatch at k={k}: |sp-su|={}", (sp - su).norm());
    }
}

#[test]
fn tabulated_sparam_driven_s1p_s2p_nonrecip_and_cavity_unsupported() {
    let resolver = build_two_pad_port_and_load_mesh();
    let ex = Mesh::from_solver_mesh(&resolver.geom.mesh).unwrap();

    // 1. Cavity study MUST reject tabulated_sparam with Error::Unsupported(...)
    let mut cav_spec = ProblemSpec::new("ems", 1, "cavity");
    cav_spec.study.params = json!({ "n_modes": 1, "f_search": 5.0e9 });
    cav_spec.materials.insert("si".into(), MaterialAssign::Props([("eps_r".into(), 11.45)].into()));
    cav_spec.materials.insert("air".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
    cav_spec.bcs.push(BcSpec { on: "pad_minus".into(), kind: "pec".into(), params: json!({}) });
    cav_spec.bcs.push(BcSpec { on: "pad_plus".into(), kind: "pec".into(), params: json!({}) });
    cav_spec.bcs.push(BcSpec {
        on: "load_sheet".into(),
        kind: "lumped_element".into(),
        params: json!({
            "name": "tab_cav",
            "topology": "tabulated_sparam",
            "touchstone": "# GHz S RI R 50\n5.0 0.0 0.0\n",
            "direction": [0.0, 1.0, 0.0]
        }),
    });
    let cav_err = Ems.solve(&ex, &cav_spec, &mut Ctx::new(&resolver)).unwrap_err();
    assert!(matches!(cav_err, Error::Unsupported(ref msg) if msg.contains("tabulated_sparam")), "got {cav_err:?}");

    // 2. .s1p TabulatedSParam vs exact analytical parallel R=50||C=80fF load over adaptive_aaa AND uniform
    let r_load = 50.0_f64;
    let c_load = 80.0e-15_f64;
    let z0 = 50.0_f64;
    let freqs: Vec<f64> = (0..=10).map(|i| 1.0e9 + (i as f64) * 0.5e9).collect();
    let mut s1p = String::from("# Hz S RI R 50\n");
    for &f in &freqs {
        let w = 2.0 * PI * f;
        let y = c(1.0 / r_load, w * c_load);
        let y0 = c(1.0 / z0, 0.0);
        let s11 = (y0 - y) / (y0 + y);
        assert!(s11.norm() <= 1.0 + 1e-12);
        s1p.push_str(&format!("{f:.6e} {:.12e} {:.12e}\n", s11.re, s11.im));
    }

    let make_load_driven = |sweep_mode: &str, load_bc: BcSpec| {
        let mut s = ProblemSpec::new("ems", 1, "driven");
        s.study.params = json!({
            "f_min": 1.0e9,
            "f_max": 6.0e9,
            "n_points": 11,
            "sweep_mode": sweep_mode,
            "aaa_tol": 1e-4
        });
        s.materials.insert("si".into(), MaterialAssign::Props([("eps_r".into(), 11.45)].into()));
        s.materials.insert("air".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
        s.bcs.push(BcSpec { on: "pad_minus".into(), kind: "pec".into(), params: json!({}) });
        s.bcs.push(BcSpec { on: "pad_plus".into(), kind: "pec".into(), params: json!({}) });
        s.bcs.push(BcSpec {
            on: "port_sheet".into(),
            kind: "lumped_port".into(),
            params: json!({ "name": "p1", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0] }),
        });
        s.bcs.push(load_bc);
        s
    };

    let bc_par = BcSpec {
        on: "load_sheet".into(),
        kind: "lumped_element".into(),
        params: json!({
            "name": "ref_rc",
            "topology": "parallel",
            "r_ohm": r_load,
            "c_f": c_load,
            "direction": [0.0, 1.0, 0.0]
        }),
    };
    let bc_tab = BcSpec {
        on: "load_sheet".into(),
        kind: "lumped_element".into(),
        params: json!({
            "name": "tab_rc",
            "topology": "tabulated_sparam",
            "touchstone": s1p,
            "direction": [0.0, 1.0, 0.0]
        }),
    };

    let d_ref =
        DrivenPortData::of(&Ems.solve(&ex, &make_load_driven("uniform", bc_par), &mut Ctx::new(&resolver)).unwrap())
            .unwrap();
    let d_tab_uni = DrivenPortData::of(
        &Ems.solve(&ex, &make_load_driven("uniform", bc_tab.clone()), &mut Ctx::new(&resolver)).unwrap(),
    )
    .unwrap();
    let d_tab_aaa = DrivenPortData::of(
        &Ems.solve(&ex, &make_load_driven("adaptive_aaa", bc_tab), &mut Ctx::new(&resolver)).unwrap(),
    )
    .unwrap();
    for k in 0..11 {
        let s_r = c(d_ref.s_matrix[k][0][0][0], d_ref.s_matrix[k][0][0][1]);
        let s_tu = c(d_tab_uni.s_matrix[k][0][0][0], d_tab_uni.s_matrix[k][0][0][1]);
        let s_ta = c(d_tab_aaa.s_matrix[k][0][0][0], d_tab_aaa.s_matrix[k][0][0][1]);
        assert!(s_tu.norm() <= 1.0 + 1e-9 && s_ta.norm() <= 1.0 + 1e-9);
        assert!(
            (s_r - s_tu).norm() < 1e-8,
            "TabulatedSParam .s1p vs analytical parallel RC mismatch at k={k}: |d|={}",
            (s_r - s_tu).norm()
        );
        assert!((s_r - s_ta).norm() < 5e-4, "adaptive_aaa .s1p mismatch at k={k}: |d|={}", (s_r - s_ta).norm());
    }

    // Also verify closed-form S11 on a 100-um scale (sub-wavelength low-freq limit) is close to analytical S11 = (Y0 - Y)/(Y0 + Y)
    let w0 = 2.0 * PI * 1.0e9;
    let y_tot = c(1.0 / r_load, w0 * c_load);
    let s11_analytic = (c(1.0 / z0, 0.0) - y_tot) / (c(1.0 / z0, 0.0) + y_tot);
    let s11_fem = c(d_tab_uni.s_matrix[0][0][0][0], d_tab_uni.s_matrix[0][0][0][1]);
    assert!(
        (s11_fem - s11_analytic).norm() < 0.05,
        "FEM S11 at 1 GHz ({s11_fem:?}) should match analytical termination ({s11_analytic:?})"
    );

    // 3. 2-port .s2p on cpw_even (both reciprocal Pi-equivalent AND non-reciprocal isolator) + mixed mesh sanity
    let cpw = build_cpw_airbridge_mesh();
    let cpw_ex = Mesh::from_solver_mesh(&cpw.geom.mesh).unwrap();
    // Place a lumped_port across one gap? On CPW mesh, ab_left/ab_right are at y in [1.0, 1.2 mm]; add a driven port at ab_sheet and 2-port at load?
    // Even simpler: use a dedicated CPW with port at y_p and bridge at y_b!
    let mut m2 = Model::new_3d();
    let si2 = m2.box_("si_box", (-600e-6, 0.0, -250e-6), (600e-6, 1.4e-3, 0.0));
    let air2 = m2.box_("air_box", (-600e-6, 0.0, 0.0), (600e-6, 1.4e-3, 250e-6));
    let tr2 = m2.rect("tr", (-60e-6, 100e-6), (60e-6, 1.3e-3));
    m2.sheet("cpw_trace", tr2, 0.0);
    let gl2 = m2.rect("gl", (-500e-6, 100e-6), (-160e-6, 1.3e-3));
    m2.sheet("cpw_gnd_l", gl2, 0.0);
    let gr2 = m2.rect("gr", (160e-6, 100e-6), (500e-6, 1.3e-3));
    m2.sheet("cpw_gnd_r", gr2, 0.0);
    let pl2 = m2.rect("pl", (-160e-6, 250e-6), (-60e-6, 400e-6));
    m2.sheet("p_l", pl2, 0.0);
    let pr2 = m2.rect("pr", (60e-6, 250e-6), (160e-6, 400e-6));
    m2.sheet("p_r", pr2, 0.0);
    let al2 = m2.rect("al", (-160e-6, 850e-6), (-60e-6, 1000e-6));
    m2.sheet("ab_l", al2, 0.0);
    let ar2 = m2.rect("ar", (60e-6, 850e-6), (160e-6, 1000e-6));
    m2.sheet("ab_r", ar2, 0.0);
    m2.overlay(&[("si", si2), ("air", air2)]);
    let g2 = mesh_model(&m2.list, &MeshPlan::simple(220e-6)).expect("2-slot .s2p CPW mesh");
    let cpw2_res = MultiGeomResolver::new(g2, vec![("port_cpw", vec!["p_l", "p_r"]), ("ab_cpw", vec!["ab_l", "ab_r"])]);
    let cpw2_ex = Mesh::from_solver_mesh(&cpw2_res.geom.mesh).unwrap();
    drop((cpw, cpw_ex));

    // Exact reciprocal 2-port Pi network Y(5 GHz) converted to S2p at Z0 = 50 Ohm
    let f2 = 5.0e9_f64;
    let y_s1 = c(2e-3, 2.0 * PI * f2 * 30e-15);
    let y_s2 = c(4e-3, 2.0 * PI * f2 * 50e-15);
    let y_ser = c(5e-3, -1.0 / (2.0 * PI * f2 * 2e-9));
    let y00 = y_s1 + y_ser;
    let y11 = y_s2 + y_ser;
    let y01 = -y_ser;
    // S = (I - Z0 Y)(I + Z0 Y)^-1
    let a00 = c(1.0, 0.0) + y00.scale(z0);
    let a11 = c(1.0, 0.0) + y11.scale(z0);
    let a01 = y01.scale(z0);
    let det = a00 * a11 - a01 * a01;
    let inv = [[a11 / det, (-a01) / det], [(-a01) / det, a00 / det]];
    let b00 = c(1.0, 0.0) - y00.scale(z0);
    let b11 = c(1.0, 0.0) - y11.scale(z0);
    let b01 = -y01.scale(z0);
    let s2_00 = b00 * inv[0][0] + b01 * inv[1][0];
    let s2_01 = b00 * inv[0][1] + b01 * inv[1][1];
    let s2_10 = b01 * inv[0][0] + b11 * inv[1][0];
    let s2_11 = b01 * inv[0][1] + b11 * inv[1][1];
    let s2p_recip = format!(
        "# Hz S RI R 50\n{f2:.6e} {:.12e} {:.12e} {:.12e} {:.12e} {:.12e} {:.12e} {:.12e} {:.12e}\n",
        s2_00.re, s2_00.im, s2_01.re, s2_01.im, s2_10.re, s2_10.im, s2_11.re, s2_11.im
    );

    let mut spec_cpw_pi = ProblemSpec::new("ems", 1, "driven");
    spec_cpw_pi.study.params = json!({ "freqs_hz": [f2], "sweep_mode": "uniform" });
    spec_cpw_pi.materials.insert("si".into(), MaterialAssign::Props([("eps_r".into(), 11.45)].into()));
    spec_cpw_pi.materials.insert("air".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
    for sh in ["cpw_trace", "cpw_gnd_l", "cpw_gnd_r"] {
        spec_cpw_pi.bcs.push(BcSpec { on: sh.into(), kind: "pec".into(), params: json!({}) });
    }
    spec_cpw_pi.bcs.push(BcSpec {
        on: "port_cpw".into(),
        kind: "lumped_port".into(),
        params: json!({ "name": "p1", "Z_0": 50.0, "direction": [1.0, 0.0, 0.0], "mode": "cpw_even" }),
    });
    spec_cpw_pi.bcs.push(BcSpec {
        on: "ab_cpw".into(),
        kind: "lumped_branch".into(),
        params: json!({
            "name": "ab_pi",
            "model": "pi_network",
            "r_series_ohm": 200.0,
            "l_series_h": 2.0e-9,
            "g_shunt_start_s": 2.0e-3,
            "c_shunt_start_f": 30.0e-15,
            "g_shunt_end_s": 4.0e-3,
            "c_shunt_end_f": 50.0e-15,
            "direction": [1.0, 0.0, 0.0],
            "mode": "cpw_even"
        }),
    });
    // Wait: exact same series (r=200, l=2e-9) has Y_ser != (5e-3 - i/(w*2e-9)) unless pure single element;
    // compare against pure l_series = 2e-9 (r_series=0) in both Pi and .s2p!
    let y_ser_pure = c(0.0, -1.0 / (2.0 * PI * f2 * 2e-9));
    let y00_p = y_s1 + y_ser_pure;
    let y11_p = y_s2 + y_ser_pure;
    let y01_p = -y_ser_pure;
    let a00_p = c(1.0, 0.0) + y00_p.scale(z0);
    let a11_p = c(1.0, 0.0) + y11_p.scale(z0);
    let a01_p = y01_p.scale(z0);
    let det_p = a00_p * a11_p - a01_p * a01_p;
    let inv_p = [[a11_p / det_p, (-a01_p) / det_p], [(-a01_p) / det_p, a00_p / det_p]];
    let b00_p = c(1.0, 0.0) - y00_p.scale(z0);
    let b11_p = c(1.0, 0.0) - y11_p.scale(z0);
    let b01_p = -y01_p.scale(z0);
    let sp00 = b00_p * inv_p[0][0] + b01_p * inv_p[1][0];
    let sp01 = b00_p * inv_p[0][1] + b01_p * inv_p[1][1];
    let sp10 = b01_p * inv_p[0][0] + b11_p * inv_p[1][0];
    let sp11 = b01_p * inv_p[0][1] + b11_p * inv_p[1][1];
    let s2p_exact = format!(
        "# Hz S RI R 50\n{f2:.6e} {:.12e} {:.12e} {:.12e} {:.12e} {:.12e} {:.12e} {:.12e} {:.12e}\n",
        sp00.re, sp00.im, sp01.re, sp01.im, sp10.re, sp10.im, sp11.re, sp11.im
    );
    spec_cpw_pi.bcs[4].params = json!({
        "name": "ab_pi",
        "model": "pi_network",
        "l_series_h": 2.0e-9,
        "g_shunt_start_s": 2.0e-3,
        "c_shunt_start_f": 30.0e-15,
        "g_shunt_end_s": 4.0e-3,
        "c_shunt_end_f": 50.0e-15,
        "direction": [1.0, 0.0, 0.0],
        "mode": "cpw_even"
    });
    let mut spec_cpw_s2p = spec_cpw_pi.clone();
    spec_cpw_s2p.bcs[4] = BcSpec {
        on: "ab_cpw".into(),
        kind: "lumped_element".into(),
        params: json!({
            "name": "ab_s2p",
            "topology": "tabulated_sparam",
            "touchstone": s2p_exact,
            "direction": [1.0, 0.0, 0.0],
            "mode": "cpw_even"
        }),
    };
    let d_pi = DrivenPortData::of(&Ems.solve(&cpw2_ex, &spec_cpw_pi, &mut Ctx::new(&cpw2_res)).unwrap()).unwrap();
    let d_s2p = DrivenPortData::of(&Ems.solve(&cpw2_ex, &spec_cpw_s2p, &mut Ctx::new(&cpw2_res)).unwrap()).unwrap();
    let spi = c(d_pi.s_matrix[0][0][0][0], d_pi.s_matrix[0][0][0][1]);
    let ss2 = c(d_s2p.s_matrix[0][0][0][0], d_s2p.s_matrix[0][0][0][1]);
    assert!((spi - ss2).norm() < 1e-10, "2-port .s2p vs PiNetwork S11 mismatch: |d|={}", (spi - ss2).norm());

    // Non-reciprocal passive .s2p isolator (S11=0, S12=0, S21=0.8, S22=0): rejects lblt, succeeds with auto LU!
    let _ = s2p_recip;
    let s2p_nonrecip = "# GHz S RI R 50\n5.0 0.0 0.0 0.0 0.0 0.8 0.0 0.0 0.0\n";
    let mut spec_nr = spec_cpw_s2p.clone();
    spec_nr.bcs[4].params["touchstone"] = json!(s2p_nonrecip);
    spec_nr.study.params = json!({ "freqs_hz": [5.0e9], "solver": "lblt" });
    assert!(Ems.solve(&cpw2_ex, &spec_nr, &mut Ctx::new(&cpw2_res)).is_err(), "lblt must reject non-reciprocal .s2p");
    spec_nr.study.params = json!({ "freqs_hz": [5.0e9], "solver": "auto" });
    let r_nr = Ems.solve(&cpw2_ex, &spec_nr, &mut Ctx::new(&cpw2_res)).expect("auto LU must solve non-reciprocal .s2p");
    let d_nr = DrivenPortData::of(&r_nr).unwrap();
    assert!(c(d_nr.s_matrix[0][0][0][0], d_nr.s_matrix[0][0][0][1]).norm() <= 1.0 + 1e-9);

    // 4. Mixed-mesh sanity test with PiNetwork in cavity and driven
    let mixed = femcore::mesh::MixedDiscretisation::from_simplex_mesh(&cpw2_res.geom.mesh).unwrap();
    let prob_mix_cav = nyx_ems::decode(
        &{
            let mut sc = ProblemSpec::new("ems", 1, "cavity");
            sc.study.params = json!({ "n_modes": 1, "f_search": 10.0e9 });
            sc.materials = spec_cpw_pi.materials.clone();
            sc.bcs = spec_cpw_pi.bcs.clone();
            sc.bcs.retain(|b| b.kind != "lumped_port");
            sc
        },
        &Ctx::new(&cpw2_res),
    )
    .unwrap();
    let res_mc = solve_cavity_mixed(&cpw2_ex, &mixed, &prob_mix_cav).expect("mixed cavity PiNetwork");
    assert!(res_mc.scalar("Q1").is_some_and(|q| q > 0.0));
    let mut prob_mix_drv = nyx_ems::decode(&spec_cpw_pi, &Ctx::new(&cpw2_res)).unwrap();
    if let Study::Driven { ref mut sweep_mode, .. } = prob_mix_drv.study {
        *sweep_mode = "uniform".into();
    }
    let res_md = solve_driven_mixed(&cpw2_ex, &mixed, &prob_mix_drv).expect("mixed driven PiNetwork");
    let d_md = DrivenPortData::of(&res_md).unwrap();
    let s_md = c(d_md.s_matrix[0][0][0][0], d_md.s_matrix[0][0][0][1]);
    assert!((s_md - spi).norm() < 1e-8, "mixed driven PiNetwork must match simplex");

    // 5. Mixed floating-RC single-mode PiNetwork (g1 != 0, c1 != 0, g2 = 0, c2 != 0 -> dispersive floating node)
    // cross-validated against its exact BranchModel::PiNetwork::admittance_1port TabulatedSParam equivalent!
    let bm_float = nyx_physics::lumped::BranchModel::PiNetwork {
        r_series_ohm: 0.0,
        l_series_h: 4.0e-9,
        c_series_f: 0.0,
        g_shunt_start_s: 1.0e-2,
        c_shunt_start_f: 120.0e-15,
        g_shunt_end_s: 0.0,
        c_shunt_end_f: 80.0e-15,
    };
    let [g_f, b_f] = bm_float.admittance_1port(2.0 * PI * 4.5e9).unwrap();
    let y_fl = c(g_f, b_f);
    let y0_fl = c(1.0 / 50.0, 0.0);
    let s11_fl = (y0_fl - y_fl) / (y0_fl + y_fl);
    let mut s_fl_pi = ProblemSpec::new("ems", 1, "driven");
    s_fl_pi.study.params = json!({ "freqs_hz": [4.5e9], "sweep_mode": "uniform" });
    s_fl_pi.materials.insert("si".into(), MaterialAssign::Props([("eps_r".into(), 11.45)].into()));
    s_fl_pi.materials.insert("air".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
    s_fl_pi.bcs.push(BcSpec { on: "pad_minus".into(), kind: "pec".into(), params: json!({}) });
    s_fl_pi.bcs.push(BcSpec { on: "pad_plus".into(), kind: "pec".into(), params: json!({}) });
    s_fl_pi.bcs.push(BcSpec {
        on: "port_sheet".into(),
        kind: "lumped_port".into(),
        params: json!({ "name": "p1", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0] }),
    });
    s_fl_pi.bcs.push(BcSpec {
        on: "load_sheet".into(),
        kind: "lumped_element".into(),
        params: json!({
            "name": "float_rc_pi",
            "topology": "pi_network",
            "l_series_h": 4.0e-9,
            "g_shunt_start_s": 1.0e-2,
            "c_shunt_start_f": 120.0e-15,
            "g_shunt_end_s": 0.0,
            "c_shunt_end_f": 80.0e-15,
            "direction": [0.0, 1.0, 0.0]
        }),
    });
    let mut s_fl_tab = s_fl_pi.clone();
    s_fl_tab.bcs[3] = BcSpec {
        on: "load_sheet".into(),
        kind: "lumped_element".into(),
        params: json!({
            "name": "float_rc_tab",
            "topology": "tabulated_sparam",
            "touchstone": format!("# Hz S RI R 50\n4.5e9 {:.12e} {:.12e}\n", s11_fl.re, s11_fl.im),
            "direction": [0.0, 1.0, 0.0]
        }),
    };
    let d_fl_pi = DrivenPortData::of(&Ems.solve(&ex, &s_fl_pi, &mut Ctx::new(&resolver)).unwrap()).unwrap();
    let d_fl_tab = DrivenPortData::of(&Ems.solve(&ex, &s_fl_tab, &mut Ctx::new(&resolver)).unwrap()).unwrap();
    let z_pi = c(d_fl_pi.s_matrix[0][0][0][0], d_fl_pi.s_matrix[0][0][0][1]);
    let z_tab = c(d_fl_tab.s_matrix[0][0][0][0], d_fl_tab.s_matrix[0][0][0][1]);
    assert!(
        (z_pi - z_tab).norm() < 1e-10,
        "floating-RC PiNetwork vs 1-port S11 mismatch: |d|={}",
        (z_pi - z_tab).norm()
    );

    let _: &Problem = &prob_mix_drv;
}
