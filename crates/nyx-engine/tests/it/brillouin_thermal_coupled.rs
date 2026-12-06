// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Brillouin-thermal multiphysics verification tests (ADR 156):
//! 1. 2nd-law zero-power check: `P_p = 0` or `P_s = 0` produces `Q_sbs == 0` and zero `Delta T` (no spontaneous self-heating).
//! 2. Lossless zero-heating check: zero `loss_factor` and `eta6` (without `q_mech_override`) yields `Q_sbs == 0` (never silent `Q_m = 1000`).
//! 3. Exact Manley-Rowe conservation `\int Q_sbs dOmega = f_visc * P_sbs` (`< 1e-10` relative), PML isolation,
//!    pump-depletion cap, and axisymmetric `2*pi*R_eff` scaling.
//! 4. Anti-Stokes ground-state clamp (`n_mech >= 0`: bounded by `hbar * Omega_m * Gamma_B * n_th`, zero at `T = 0`).
//! 5. Self-consistent `ems + sms + dfs` Brillouin-thermal coupled loop convergence with thermo-optic shift & `track_mode`.

use femcore::material::iso_tensor;
use femcore::optical::C0;
use femcore::testkit::rect;
use geom::model::Model;
use nyx_analysis::{
    compute_brillouin_phonon_heating, BrillouinHeatingParams, OptomechanicsDomainMat, OptomechanicsOptions,
    ScatteringDirection, HBAR, KB,
};
use nyx_engine::project::{MeshSettings, Project};
use nyx_engine::Engine;
use nyx_physics::{discretise, CellField, MaterialAssign, Mesh, ProblemSpec, Scalar, Solution, SolveResult};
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

fn synthetic_2d_wg_fixture(
    w: f64,
    h: f64,
    q_ac: f64,
    f_mech: f64,
    q_mech_scalar: Option<f64>,
    mat: OptomechanicsDomainMat,
    temp_k: Option<f64>,
) -> (Mesh, SolveResult, SolveResult, OptomechanicsOptions) {
    let sm = rect(w, h, 8, 6);
    let mesh = Mesh::from_solver_mesh(&sm).unwrap();
    let disc = discretise(&mesh).unwrap();
    let nc = disc.n_cells();
    let order = 2usize;
    let nloc = disc.nloc(order);

    let zero = vec![0.0_f64; nc * nloc];
    let ex_c = vec![1.0_f64; nc * nloc];
    let mut ux_re = Vec::with_capacity(nc * nloc);
    for ci in 0..nc {
        let cv = disc.cell(ci);
        let p0 = disc.point(cv[0] as usize);
        let p1 = disc.point(cv[1] as usize);
        let p2 = disc.point(cv[2] as usize);
        let verts = [p0, p1, p2];
        let edges = [[0usize, 1], [1, 2], [2, 0]];
        for p in verts {
            ux_re.push((PI * p[0] / w).sin());
        }
        for [a, b] in edges {
            let x_mid = 0.5 * (verts[a][0] + verts[b][0]);
            ux_re.push((PI * x_mid / w).sin());
        }
    }

    let opt_res = SolveResult {
        physics: "ems".into(),
        study: "modes".into(),
        order: order as u8,
        dim: 2,
        dofs: disc.n_dofs(order),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "TE0".into(),
            eigenvalue: Some([1.45, 0.0]),
            cell_fields: vec![
                CellField { name: "Ex".into(), unit: "V/m".into(), nloc, re: ex_c, im: vec![], sample_order: None },
                CellField {
                    name: "Ey".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: zero.clone(),
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: zero.clone(),
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        scalars: vec![("v_g 1 (m/s)".into(), Scalar::Num(2.0e8))],
        ..Default::default()
    };

    let mut mech_scalars = vec![("wavevector".into(), Scalar::Num(q_ac))];
    if let Some(q) = q_mech_scalar {
        mech_scalars.push(("Q1".into(), Scalar::Num(q)));
    }
    let mech_res = SolveResult {
        physics: "sms".into(),
        study: "modes".into(),
        order: order as u8,
        dim: 2,
        dofs: disc.n_dofs(order),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "mech 1".into(),
            value: Some(f_mech),
            cell_fields: vec![
                CellField { name: "ux".into(), unit: "m".into(), nloc, re: ux_re, im: vec![], sample_order: None },
                CellField {
                    name: "uy".into(),
                    unit: "m".into(),
                    nloc,
                    re: zero.clone(),
                    im: zero.clone(),
                    sample_order: None,
                },
                CellField { name: "uz".into(), unit: "m".into(), nloc, re: zero, im: vec![], sample_order: None },
            ],
            ..Default::default()
        }],
        scalars: mech_scalars,
        ..Default::default()
    };

    let mut opts =
        OptomechanicsOptions { scattering: ScatteringDirection::Backward, temperature_k: temp_k, ..Default::default() };
    opts.domain_materials_by_id.insert(1, mat);
    (mesh, opt_res, mech_res, opts)
}

fn integrate_p1_phys_2d(mesh: &Mesh, q_p1: &[f64], phys_label: i32) -> f64 {
    let disc = discretise(mesh).unwrap();
    let geo = femcore::fem::geometry(&disc);
    let mut tot = 0.0_f64;
    for ci in 0..disc.n_cells() {
        if disc.cell_labels[ci] != phys_label {
            continue;
        }
        let cv = disc.cell(ci);
        let avg = (q_p1[cv[0] as usize] + q_p1[cv[1] as usize] + q_p1[cv[2] as usize]) / 3.0;
        tot += geo.vol[ci] * avg;
    }
    tot
}

fn integrate_cell_p1_2d(mesh: &Mesh, q_cell_p1: &[f64]) -> f64 {
    let disc = discretise(mesh).unwrap();
    let geo = femcore::fem::geometry(&disc);
    let mut tot = 0.0_f64;
    for (ci, &vol) in geo.vol.iter().enumerate().take(disc.n_cells()) {
        let base = ci * 3;
        let avg = (q_cell_p1[base] + q_cell_p1[base + 1] + q_cell_p1[base + 2]) / 3.0;
        tot += vol * avg;
    }
    tot
}

#[test]
fn second_law_lossless_and_zero_power_produce_exact_zero_brillouin_heating() {
    let c6 = femcore::material::isotropic_stiffness(73.1e9, 0.17);
    let lossless_mat = OptomechanicsDomainMat {
        eps_r: iso_tensor(2.10),
        photoelastic: Some([
            [0.121, 0.270, 0.270, 0.0, 0.0, 0.0],
            [0.270, 0.121, 0.270, 0.0, 0.0, 0.0],
            [0.270, 0.270, 0.121, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, -0.0745, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, -0.0745, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, -0.0745],
        ]),
        rho: 2203.0,
        c6: Some(c6),
        eta6: None,
        loss_factor: 0.0,
        is_pml: false,
        ..Default::default()
    };

    // Case 1: Completely lossless solve & material (`q_mech_scalar = None`, `loss_factor = 0`)
    // Must NOT fall back to silent Q_m = 1000!
    let (mesh, opt_res, mech_res, opts) =
        synthetic_2d_wg_fixture(1.0e-6, 0.5e-6, 1.2e7, 10.5e9, None, lossless_mat.clone(), Some(300.0));
    let hf_lossless = compute_brillouin_phonon_heating(
        &mesh,
        &opt_res,
        None,
        &mesh,
        &mech_res,
        &opts,
        &BrillouinHeatingParams { pump_power_w: 0.5, stokes_power_w: 0.2, ..Default::default() },
    )
    .unwrap();
    assert_eq!(hf_lossless.p_sbs_w, 0.0);
    assert_eq!(hf_lossless.p_heat_w, 0.0);
    assert_eq!(hf_lossless.f_visc, 0.0);
    assert!(hf_lossless.q_sbs_p1.iter().all(|&q| q == 0.0));
    assert!(hf_lossless.n_th_phonons.unwrap() > 100.0, "telemetry n_th must still be populated");

    // Case 2: Lossy material (`loss_factor = 1e-3`), ZERO optical pump or Stokes power -> zero heating!
    let lossy_mat = OptomechanicsDomainMat { loss_factor: 1.0e-3, ..lossless_mat };
    let (mesh2, opt2, mech2, opts2) =
        synthetic_2d_wg_fixture(1.0e-6, 0.5e-6, 1.2e7, 10.5e9, Some(1000.0), lossy_mat, Some(300.0));
    for (pp, ps) in [(0.0, 0.5), (0.5, 0.0)] {
        let hf_zero = compute_brillouin_phonon_heating(
            &mesh2,
            &opt2,
            None,
            &mesh2,
            &mech2,
            &opts2,
            &BrillouinHeatingParams { pump_power_w: pp, stokes_power_w: ps, ..Default::default() },
        )
        .unwrap();
        assert_eq!(hf_zero.p_sbs_w, 0.0);
        assert_eq!(hf_zero.p_heat_w, 0.0);
        assert!(hf_zero.q_sbs_p1.iter().all(|&q| q == 0.0));
    }
}

#[test]
fn manley_rowe_conservation_f_visc_partition_and_pml_isolation() {
    // 2D domain [0, W] x [0, H] split into physical core (dom 1, loss_factor = 1/1000) and exterior anchor (dom 2, is_pml = true).
    let (w, h) = (1.0e-6, 0.5e-6);
    let mut sm = rect(w, h, 8, 6);
    for ci in 0..sm.n_cells() {
        let cv = sm.cell(ci);
        let xc = (sm.point(cv[0] as usize)[0] + sm.point(cv[1] as usize)[0] + sm.point(cv[2] as usize)[0]) / 3.0;
        sm.cell_labels[ci] = if xc > 0.75 * w { 2 } else { 1 };
    }
    let mesh = Mesh::from_solver_mesh(&sm).unwrap();
    let disc = discretise(&mesh).unwrap();
    let nc = disc.n_cells();
    let order = 2usize;
    let nloc = disc.nloc(order);

    let zero = vec![0.0_f64; nc * nloc];
    let ex_c = vec![1.0_f64; nc * nloc];
    let mut ux_re = Vec::with_capacity(nc * nloc);
    for ci in 0..nc {
        let cv = disc.cell(ci);
        let p0 = disc.point(cv[0] as usize);
        let p1 = disc.point(cv[1] as usize);
        let p2 = disc.point(cv[2] as usize);
        let verts = [p0, p1, p2];
        let edges = [[0usize, 1], [1, 2], [2, 0]];
        for p in verts {
            ux_re.push((PI * p[0] / w).sin());
        }
        for [a, b] in edges {
            ux_re.push((PI * 0.5 * (verts[a][0] + verts[b][0]) / w).sin());
        }
    }

    let opt_res = SolveResult {
        physics: "ems".into(),
        study: "modes".into(),
        order: order as u8,
        dim: 2,
        dofs: disc.n_dofs(order),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "TE0".into(),
            eigenvalue: Some([1.45, 0.0]),
            cell_fields: vec![
                CellField { name: "Ex".into(), unit: "V/m".into(), nloc, re: ex_c, im: vec![], sample_order: None },
                CellField {
                    name: "Ey".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: zero.clone(),
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: zero.clone(),
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        scalars: vec![("v_g 1 (m/s)".into(), Scalar::Num(2.0e8))],
        ..Default::default()
    };

    // Total Q_m = 400 (anchor radiation + material viscosity), while material loss_factor = 1e-3 -> Q_visc = 1000, f_visc = 0.4!
    let mech_res = SolveResult {
        physics: "sms".into(),
        study: "modes".into(),
        order: order as u8,
        dim: 2,
        dofs: disc.n_dofs(order),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "mech 1".into(),
            value: Some(10.0e9),
            cell_fields: vec![
                CellField { name: "ux".into(), unit: "m".into(), nloc, re: ux_re, im: vec![], sample_order: None },
                CellField {
                    name: "uy".into(),
                    unit: "m".into(),
                    nloc,
                    re: zero.clone(),
                    im: zero.clone(),
                    sample_order: None,
                },
                CellField { name: "uz".into(), unit: "m".into(), nloc, re: zero, im: vec![], sample_order: None },
            ],
            ..Default::default()
        }],
        scalars: vec![("wavevector".into(), Scalar::Num(1.2e7)), ("Q1".into(), Scalar::Num(400.0))],
        ..Default::default()
    };

    let c6 = femcore::material::isotropic_stiffness(73.1e9, 0.17);
    let pe = [
        [0.121, 0.270, 0.270, 0.0, 0.0, 0.0],
        [0.270, 0.121, 0.270, 0.0, 0.0, 0.0],
        [0.270, 0.270, 0.121, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, -0.0745, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, -0.0745, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, -0.0745],
    ];
    let phys_mat = OptomechanicsDomainMat {
        eps_r: iso_tensor(2.10),
        photoelastic: Some(pe),
        rho: 2203.0,
        c6: Some(c6),
        eta6: None,
        loss_factor: 1.0e-3,
        is_pml: false,
        ..Default::default()
    };
    let pml_mat = OptomechanicsDomainMat { is_pml: true, loss_factor: 0.5, ..phys_mat.clone() };

    let mut opts = OptomechanicsOptions::default();
    opts.domain_materials_by_id.insert(1, phys_mat);
    opts.domain_materials_by_id.insert(2, pml_mat);
    opts.temperature_k = Some(300.0);

    let hf = compute_brillouin_phonon_heating(
        &mesh,
        &opt_res,
        None,
        &mesh,
        &mech_res,
        &opts,
        &BrillouinHeatingParams { pump_power_w: 0.2, stokes_power_w: 0.05, ..Default::default() },
    )
    .unwrap();

    // Check Q_visc == 1000 and f_visc == 400 / 1000 = 0.4!
    assert!((hf.q_visc.unwrap() - 1000.0).abs() / 1000.0 < 1e-10, "Q_visc = {:?}", hf.q_visc);
    assert!((hf.f_visc - 0.4).abs() < 1e-10, "f_visc = {}", hf.f_visc);

    // Check strict Manley-Rowe conservation:
    // (a) nodal P1 integral over physical domain == f_visc * P_sbs_per_m to < 1e-12
    // (b) discontinuous cell-P1 integral over ENTIRE mesh (including PML) == f_visc * P_sbs_per_m to < 1e-12
    let p_heat_expected = hf.f_visc * hf.p_sbs_w_per_m.unwrap();
    let int_phys = integrate_p1_phys_2d(&mesh, &hf.q_sbs_p1, 1);
    let rel_err_phys = (int_phys - p_heat_expected).abs() / p_heat_expected;
    assert!(
        rel_err_phys < 1e-12,
        "Manley-Rowe physical-domain integral mismatch: {int_phys:.12e} vs {p_heat_expected:.12e} (rel={rel_err_phys:.3e})"
    );
    let int_all_cells = integrate_cell_p1_2d(&mesh, &hf.q_sbs_cell_p1);
    let rel_err_cells = (int_all_cells - p_heat_expected).abs() / p_heat_expected;
    assert!(
        rel_err_cells < 1e-12,
        "Manley-Rowe whole-mesh cell-P1 integral mismatch: {int_all_cells:.12e} vs {p_heat_expected:.12e} (rel={rel_err_cells:.3e})"
    );
    for ci in 0..disc.n_cells() {
        if disc.cell_labels[ci] == 2 {
            assert!(
                hf.q_sbs_cell_p1[ci * 3..ci * 3 + 3].iter().all(|&q| q == 0.0),
                "PML cell {ci} received non-zero cell-P1 heat"
            );
        }
    }

    // Check vertices exclusively belonging to PML domain 2 have exact zero Q_sbs!
    let mut phys_verts = vec![false; disc.n_points()];
    for ci in 0..disc.n_cells() {
        if disc.cell_labels[ci] == 1 {
            for &v in disc.cell(ci) {
                phys_verts[v as usize] = true;
            }
        }
    }
    for (vid, &q) in hf.q_sbs_p1.iter().enumerate() {
        if !phys_verts[vid] {
            assert_eq!(q, 0.0, "pure PML vertex {vid} received non-zero Brillouin heat {q}");
        }
    }

    // Check pump-depletion cap at extreme Stokes power
    let hf_depl = compute_brillouin_phonon_heating(
        &mesh,
        &opt_res,
        None,
        &mesh,
        &mech_res,
        &opts,
        &BrillouinHeatingParams {
            pump_power_w: 1.0e-3,
            stokes_power_w: 1.0e8,
            length_m: Some(1.0),
            ..Default::default()
        },
    )
    .unwrap();
    let p_cap = (hf_depl.report.mechanical_freq_hz / hf_depl.report.optical_freq_hz) * 1.0e-3;
    assert!(hf_depl.p_sbs_w <= p_cap * (1.0 + 1e-12), "pump depletion cap violated");
}

#[test]
fn anti_stokes_cooling_clamps_phonon_occupation_above_zero() {
    let c6 = femcore::material::isotropic_stiffness(73.1e9, 0.17);
    let mat = OptomechanicsDomainMat {
        eps_r: iso_tensor(2.10),
        photoelastic: Some([
            [0.121, 0.270, 0.270, 0.0, 0.0, 0.0],
            [0.270, 0.121, 0.270, 0.0, 0.0, 0.0],
            [0.270, 0.270, 0.121, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, -0.0745, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, -0.0745, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, -0.0745],
        ]),
        rho: 2203.0,
        c6: Some(c6),
        eta6: None,
        loss_factor: 1.0e-3,
        is_pml: false,
        ..Default::default()
    };

    // At T = 0 K, n_th = 0 -> anti-Stokes cooling must be identically 0 (cannot cool below ground state).
    let (mesh, opt0, mech0, opts0) =
        synthetic_2d_wg_fixture(1.0e-6, 0.5e-6, 1.2e7, 10.5e9, Some(1000.0), mat.clone(), Some(0.0));
    let hf_zero_t = compute_brillouin_phonon_heating(
        &mesh,
        &opt0,
        None,
        &mesh,
        &mech0,
        &opts0,
        &BrillouinHeatingParams { pump_power_w: 1.0, stokes_power_w: 1.0, anti_stokes: true, ..Default::default() },
    )
    .unwrap();
    assert_eq!(hf_zero_t.p_sbs_w, 0.0);
    assert_eq!(hf_zero_t.p_heat_w, 0.0);

    // At T = 300 K with high anti-Stokes optical power, extracted cooling power is negative and bounded by
    // hbar * Omega_m * Gamma_B * n_th(300 K), preserving n_mech >= 0!
    let (mesh3, opt3, mech3, opts3) =
        synthetic_2d_wg_fixture(1.0e-6, 0.5e-6, 1.2e7, 10.5e9, Some(1000.0), mat, Some(300.0));
    let hf_cool = compute_brillouin_phonon_heating(
        &mesh3,
        &opt3,
        None,
        &mesh3,
        &mech3,
        &opts3,
        &BrillouinHeatingParams {
            pump_power_w: 500.0,
            stokes_power_w: 500.0,
            length_m: Some(1.0),
            anti_stokes: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(hf_cool.p_sbs_w < 0.0 && hf_cool.p_heat_w < 0.0, "anti-Stokes must cool");
    let omega_m = 2.0 * PI * hf_cool.report.mechanical_freq_hz;
    let n_th = 1.0 / ((HBAR * omega_m) / (KB * 300.0)).exp_m1();
    let p_cool_cap = HBAR * omega_m * hf_cool.gamma_b_rad_s * n_th;
    assert!(
        (-hf_cool.p_sbs_w) <= p_cool_cap * (1.0 + 1e-12),
        "anti-Stokes extracted {} W > ground-state bound {} W",
        -hf_cool.p_sbs_w,
        p_cool_cap
    );
}

#[test]
fn full_ems_sms_dfs_brillouin_thermal_loop_with_zero_power_and_hot_thermo_shift() {
    let thermo_si_toml = r#"
format = 2
name = "si_thermo_brillouin"
kind = "semiconductor"
point_group = "isotropic"
reference_temperature = "300 K"
density = "2329 kg/m^3"

[elastic]
unit = "GPa"
E = 170.0
nu = 0.28
c_T = { form = "tabulated_T", T = [250.0, 300.0, 600.0], values = [1.01, 1.00, 0.94] }

[viscoelastic]
unit = "Pa*s"
eta11 = 0.0
eta12 = 0.0
eta44 = 0.0
cryo_qm_floor = 250.0

[photoelastic]
wavelength = "1.55 um"
p11 = -0.094
p12 = 0.017
p44 = -0.0555

[optical]
wavelength_unit = "um"
range = [1.2, 1.7]
model = "constant"
n = 3.476
k = 0.0
dn_dT = "1.86e-4 1/K"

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

    let mut proj = Project::new("Hot Thermo-Optic Si Brillouin", 2);
    proj.geometry = m.list;
    proj.materials.insert("si_thermo_brillouin".into(), thermo_si_toml.trim().into());
    proj.mesh = MeshSettings { h: 0.13e-6, ..Default::default() };

    let freq = C0 / 1.55e-6;
    let k0 = 2.0 * PI / 1.55e-6;

    let mut ems = ProblemSpec::new("ems", 2, "modes");
    ems.study.params = json!({ "freq": freq, "n_modes": 1, "n_target": 2.4 });
    ems.materials.insert("core".into(), MaterialAssign::Named("si_thermo_brillouin".into()));
    ems.materials.insert("clad".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));

    let q_bsbs = 2.0 * k0 * 2.3;
    let mut sms = ProblemSpec::new("sms", 2, "modes");
    sms.study.params = json!({ "n_modes": 8, "f_search": 14.0e9, "wavevector": q_bsbs });
    sms.params = json!({ "inactive": ["clad"] });
    sms.materials.insert("core".into(), MaterialAssign::Named("si_thermo_brillouin".into()));

    let mut dfs = ProblemSpec::new("dfs", 2, "heat_stationary");
    dfs.order = 2;
    dfs.materials.insert("core".into(), MaterialAssign::Named("si_thermo_brillouin".into()));
    dfs.materials.insert("clad".into(), MaterialAssign::Props([("k".into(), 0.025)].into()));
    dfs.bcs.push(nyx_physics::BcSpec {
        on: "outer".into(),
        kind: "temperature".into(),
        params: json!({ "value": 300.0 }),
    });

    proj.physics = vec![ems, sms, dfs];

    let mut eng = Engine::new();
    eng.set_project(proj);

    // Cold solve to record cold n_eff and strongest SBS mechanical mode index
    call(&mut eng, "solve_run", json!({ "physics": ["ems", "sms"] }));
    let cold_neff = eng.result("ems").unwrap().0.solutions[0].eigenvalue.unwrap()[0];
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
    assert!(best_gb > 100.0);
    let cold_f_mech = eng.result("sms").unwrap().0.solutions[best_m - 1].eigenvalue.unwrap()[0];

    // 1. Coupled run at ZERO optical pump power (`pump_power_w = 0.0`): 2nd law => zero heating, T_max == 300 K!
    call(
        &mut eng,
        "set_coupled_loop",
        json!({
            "max_iters": 8,
            "rtol": 1e-8,
            "anderson_m": 4,
            "brillouin": {
                "pump_power_w": 0.0,
                "stokes_power_w": 0.1,
                "length_m": 1.0e-4,
                "optical_mode": 1,
                "mechanical_mode": best_m,
                "scattering": "backward",
                "track_mode": true
            }
        }),
    );
    call(&mut eng, "solve_run", json!({ "physics": ["ems", "sms", "dfs"] }));
    assert_eq!(scalar_num(&eng, "dfs", "coupled_brillouin_p_sbs_w"), 0.0);
    assert_eq!(scalar_num(&eng, "dfs", "coupled_brillouin_p_heat_w"), 0.0);
    let t_zero = scalar_num(&eng, "dfs", "T max (K)");
    assert!((t_zero - 300.0).abs() < 1e-6, "zero pump must yield 300 K within FEM solver roundoff, got {t_zero}");

    // 2. Coupled run at finite pump + Stokes power (`P_p = 8.0 W, P_s = 2.0 W, L = 0.1 mm`) with thermo-optic + thermo-elastic shift!
    call(
        &mut eng,
        "set_coupled_loop",
        json!({
            "max_iters": 15,
            "rtol": 1e-7,
            "anderson_m": 5,
            "brillouin": {
                "pump_power_w": 8.0,
                "stokes_power_w": 2.0,
                "length_m": 1.0e-4,
                "optical_mode": 1,
                "mechanical_mode": best_m,
                "scattering": "backward",
                "track_mode": true
            }
        }),
    );
    call(&mut eng, "solve_run", json!({ "physics": ["ems", "sms", "dfs"] }));

    let p_heat = scalar_num(&eng, "dfs", "coupled_brillouin_p_heat_w");
    let p_heat_per_m = scalar_num(&eng, "dfs", "coupled_brillouin_p_heat_w_per_m");
    let rel_res = scalar_num(&eng, "dfs", "coupled_rel_residual");
    let t_hot = scalar_num(&eng, "dfs", "T max (K)");
    let t_eff = scalar_num(&eng, "dfs", "coupled_brillouin_t_eff_k");
    let n_th = scalar_num(&eng, "dfs", "coupled_brillouin_n_th_phonons");
    let hot_opt_mode = scalar_num(&eng, "dfs", "coupled_brillouin_optical_mode") as usize;
    let hot_mech_mode = scalar_num(&eng, "dfs", "coupled_brillouin_mechanical_mode") as usize;
    let hot_neff = eng.result("ems").unwrap().0.solutions[hot_opt_mode - 1].eigenvalue.unwrap()[0];
    let hot_f_mech = eng.result("sms").unwrap().0.solutions[hot_mech_mode - 1].eigenvalue.unwrap()[0];

    assert!(rel_res <= 1e-7);
    assert!(p_heat > 0.0 && p_heat_per_m > 0.0);
    assert!(t_hot > 302.0, "expected substantial self-heating T_max > 302 K, got {t_hot}");
    assert!(t_eff > 300.0 && t_eff <= t_hot + 1e-9, "T_eff = {t_eff} vs T_hot = {t_hot}");
    assert!(n_th > 100.0);
    assert!(
        hot_neff > cold_neff + 1e-4,
        "expected positive thermo-optic n_eff shift from Brillouin self-heating: cold={cold_neff}, hot={hot_neff}"
    );
    assert!(
        hot_f_mech < cold_f_mech - 1.0e5,
        "expected thermal softening f_mech shift from c_T(T): cold={cold_f_mech:.6e}, hot={hot_f_mech:.6e}"
    );

    // Check exact Q_sbs energy conservation on same-mesh P2 thermal solve via integrate("Q_sbs")!
    let q_int = call(&mut eng, "integrate", json!({ "physics": "dfs", "expr": "Q_sbs" }))["value"].as_f64().unwrap();
    let rel_int_err = (q_int - p_heat_per_m).abs() / p_heat_per_m;
    assert!(
        rel_int_err < 1e-10,
        "same-mesh Q_sbs integral {q_int:.12e} vs p_heat_per_m {p_heat_per_m:.12e} (rel={rel_int_err:.3e})"
    );

    // Check `Engine::analyse_with("optomechanics")` automatically inherits dfs temperature_field and damping metrics
    let post_rep = eng
        .analyse_with(
            "optomechanics",
            "ems",
            &json!({ "optical_mode": hot_opt_mode, "mechanical_mode": hot_mech_mode, "scattering": "backward" }),
        )
        .unwrap();
    assert!(post_rep["q_visc"].as_f64().unwrap() > 0.0);
    assert!(post_rep["f_visc"].as_f64().unwrap() > 0.0);
    assert!(post_rep["t_eff_k"].as_f64().unwrap() > 300.0);
}

#[test]
fn l3_coupled_brillouin_loop_stokes_problem_and_dynamic_wavevector() {
    // Self-consistent Brillouin-thermal loop with `update_wavevector: true` (dynamically updating `sms`
    // acoustic wavevector `q_ac(T)` from solved optical modes on every iteration) AND a distinct `stokes_problem`
    // solved alongside pump `ems`, verifying shifted `sms` wavevector `2 * beta(T)` and Stokes-problem validation.
    let thermo_si_toml = r#"
format = 2
name = "si_stokes_loop"
kind = "semiconductor"
point_group = "isotropic"
reference_temperature = "300 K"
density = "2329 kg/m^3"

[elastic]
unit = "GPa"
E = 170.0
nu = 0.28
c_T = { form = "tabulated_T", T = [250.0, 300.0, 600.0], values = [1.01, 1.00, 0.94] }

[viscoelastic]
unit = "Pa*s"
eta11 = 0.0
eta12 = 0.0
eta44 = 0.0
cryo_qm_floor = 250.0

[photoelastic]
wavelength = "1.55 um"
p11 = -0.094
p12 = 0.017
p44 = -0.0555

[optical]
wavelength_unit = "um"
range = [1.2, 1.7]
model = "constant"
n = 3.476
k = 0.0
dn_dT = "1.86e-4 1/K"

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

    let mut proj = Project::new("Stokes Problem + Dynamic Wavevector Loop", 2);
    proj.geometry = m.list;
    proj.materials.insert("si_stokes_loop".into(), thermo_si_toml.trim().into());
    proj.mesh = MeshSettings { h: 0.13e-6, ..Default::default() };

    let freq_p = C0 / 1.55e-6;
    let k0_p = 2.0 * PI * freq_p / C0;

    let mut ems = ProblemSpec::new("ems", 2, "modes");
    ems.study.params = json!({ "freq": freq_p, "n_modes": 1, "n_target": 2.4 });
    ems.materials.insert("core".into(), MaterialAssign::Named("si_stokes_loop".into()));
    ems.materials.insert("clad".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));

    let mut sms = ProblemSpec::new("sms", 2, "modes");
    sms.study.params = json!({ "n_modes": 8, "f_search": 14.0e9, "wavevector": 2.0 * k0_p * 2.3 });
    sms.params = json!({ "inactive": ["clad"] });
    sms.materials.insert("core".into(), MaterialAssign::Named("si_stokes_loop".into()));

    let mut dfs = ProblemSpec::new("dfs", 2, "heat_stationary");
    dfs.order = 2;
    dfs.materials.insert("core".into(), MaterialAssign::Named("si_stokes_loop".into()));
    dfs.materials.insert("clad".into(), MaterialAssign::Props([("k".into(), 0.025)].into()));
    dfs.bcs.push(nyx_physics::BcSpec {
        on: "outer".into(),
        kind: "temperature".into(),
        params: json!({ "value": 300.0 }),
    });

    proj.physics = vec![ems.clone(), sms, dfs];

    let mut eng = Engine::new();
    eng.set_project(proj);

    // Invalid `stokes_problem` must be rejected eagerly by `set_coupled_loop`.
    let bad_err = eng
        .call(
            "set_coupled_loop",
            &json!({
                "brillouin": {
                    "pump_power_w": 1.0,
                    "stokes_power_w": 0.1,
                    "stokes_problem": {
                        "physics": "ems",
                        "dim": 2,
                        "study": { "kind": "nonexistent_study", "params": {} },
                        "materials": {}
                    }
                }
            }),
        )
        .expect_err("invalid stokes_problem study must fail set_coupled_loop validation");
    assert!(bad_err.to_string().contains("nonexistent_study") || !bad_err.to_string().is_empty());

    // Part A: Cold reference wavevector vs self-consistent BSBS `update_wavevector: true` (single optical solve).
    call(&mut eng, "solve_run", json!({ "physics": ["ems", "sms"] }));
    let cold_neff = eng.result("ems").unwrap().0.solutions[0].eigenvalue.unwrap()[0];
    let mut best_m = 1usize;
    let mut best_gb = -1.0_f64;
    for idx in 1..=8 {
        let rep = eng
            .analyse_with(
                "optomechanics",
                "ems",
                &json!({ "optical_mode": 1, "mechanical_mode": idx, "scattering": "backward", "check_phase_matching": false }),
            )
            .unwrap();
        let gb = rep["sbs_gain_w_inv_m_inv"].as_f64().unwrap_or(0.0);
        if gb > best_gb {
            best_gb = gb;
            best_m = idx;
        }
    }
    assert!(best_gb > 100.0, "expected strong SBS mode near 14 GHz, got best_gb={best_gb}");

    // Explicitly detune `wavevector` before coupled loop; `update_wavevector: true` must dynamically restore 2*beta(T).
    call(
        &mut eng,
        "set_study",
        json!({ "physics": "sms", "kind": "modes", "params": { "n_modes": 8, "f_search": 14.0e9, "wavevector": 2.0 * k0_p * 2.1 } }),
    );

    call(
        &mut eng,
        "set_coupled_loop",
        json!({
            "max_iters": 15,
            "rtol": 1e-7,
            "anderson_m": 5,
            "brillouin": {
                "pump_power_w": 8.0,
                "stokes_power_w": 2.0,
                "length_m": 1.0e-4,
                "optical_mode": 1,
                "mechanical_mode": best_m,
                "scattering": "backward",
                "track_mode": true,
                "update_wavevector": true,
                "kappa_opt_hz": 1.0e9
            }
        }),
    );
    call(&mut eng, "solve_run", json!({ "physics": ["ems", "sms", "dfs"] }));

    let hot_opt_mode = scalar_num(&eng, "dfs", "coupled_brillouin_optical_mode") as usize;
    let hot_neff = eng.result("ems").unwrap().0.solutions[hot_opt_mode - 1].eigenvalue.unwrap()[0];
    let solved_q = scalar_num(&eng, "sms", "wavevector");
    let expected_hot_q = 2.0 * (2.0 * PI * freq_p * hot_neff.abs() / C0);
    assert!(
        (solved_q - expected_hot_q).abs() / expected_hot_q < 1e-10,
        "dynamic sms wavevector {solved_q:.8e} must match converged 2*beta(T) {expected_hot_q:.8e}"
    );
    assert!(hot_neff > cold_neff + 1e-4);

    // Part B: Distinct `stokes_problem` solved inside the coupled loop alongside `ems` (inter-frequency FSBS).
    let mut stokes_ems = ems;
    let freq_s = freq_p - 10.0e9;
    stokes_ems.study.params = json!({ "freq": freq_s, "n_modes": 1, "n_target": 2.4 });
    // Find the strongest FSBS mechanical mode near q -> 0 around the ~10 GHz width-breathing band.
    call(
        &mut eng,
        "set_study",
        json!({ "physics": "sms", "kind": "modes", "params": { "n_modes": 8, "f_search": 10.0e9, "wavevector": 1000.0 } }),
    );
    call(&mut eng, "solve_run", json!({ "physics": ["ems", "sms"] }));
    let mut best_fsbs_m = 1usize;
    let mut best_fsbs_gb = -1.0_f64;
    for idx in 1..=8 {
        let rep = eng
            .analyse_with(
                "optomechanics",
                "ems",
                &json!({ "optical_mode": 1, "mechanical_mode": idx, "scattering": "forward", "check_phase_matching": false }),
            )
            .unwrap();
        let gb = rep["sbs_gain_w_inv_m_inv"].as_f64().unwrap_or(0.0);
        if gb > best_fsbs_gb {
            best_fsbs_gb = gb;
            best_fsbs_m = idx;
        }
    }
    assert!(best_fsbs_gb > 1.0, "expected FSBS-active mechanical mode near 10 GHz, got best_fsbs_gb={best_fsbs_gb}");

    call(
        &mut eng,
        "set_coupled_loop",
        json!({
            "max_iters": 12,
            "rtol": 1e-7,
            "anderson_m": 4,
            "brillouin": {
                "pump_power_w": 6.0,
                "stokes_power_w": 1.5,
                "length_m": 1.0e-4,
                "optical_mode": 1,
                "stokes_mode": 1,
                "mechanical_mode": best_fsbs_m,
                "scattering": "forward",
                "track_mode": true,
                "update_wavevector": true,
                "stokes_problem": stokes_ems
            }
        }),
    );
    call(&mut eng, "solve_run", json!({ "physics": ["ems", "sms", "dfs"] }));
    let fsbs_rel_res = scalar_num(&eng, "dfs", "coupled_rel_residual");
    let fsbs_q = scalar_num(&eng, "sms", "wavevector");
    assert!(fsbs_rel_res <= 1e-7);
    assert!(
        fsbs_q < 0.05 * expected_hot_q && fsbs_q >= 0.0,
        "distinct stokes_problem FSBS must dynamically update wavevector to small |beta_p - beta_s| = {fsbs_q:.4e}"
    );
    assert!(scalar_num(&eng, "dfs", "coupled_brillouin_p_heat_w") > 0.0);
}
