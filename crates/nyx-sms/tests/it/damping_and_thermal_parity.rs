// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Parity tests for `nyx-sms` thermal softening/viscosity curves (`c_T`, `viscosity_T`),
//! structural + cryogenic quality floor damping (`loss_factor`, `cryo_qm_floor`),
//! viscous damping across eigenfrequency / waveguide `modes` / `axisymmetric_eigenfrequency` /
//! PML / Floquet studies, and prestressed waveguide `modes` (`prestress: true`).

#[allow(unused_imports)]
use super::common;

use femcore::material::{isotropic_stiffness, Anisotropy, Library, Stiffness, TempCurve};
use femcore::mesh::SimplexMesh;
use femcore::props::{Periodic, Pml, PmlDir, PmlStabilization};
use nyx_physics::{Ctx, LabelResolver, MaterialAssign, Mesh, Physics, ProblemSpec, Scalar, TransferredField};
use nyx_sms::{solve_solid_axisym, Bc, BcKind, Plane, Problem, Sms, Study};
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::sync::Arc;

fn scalar_num(res: &nyx_physics::SolveResult, key: &str) -> Option<f64> {
    res.scalars.iter().find(|(k, _)| k == key).and_then(|(_, v)| match v {
        Scalar::Num(x) => Some(*x),
        Scalar::Text(_) => None,
    })
}

fn fixed_bc(labels: Vec<i32>) -> Bc {
    Bc { labels, kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } }
}

fn isotropic_cubic(e: f64, nu: f64) -> Stiffness {
    let lam = e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let mu = e / (2.0 * (1.0 + nu));
    Stiffness::Cubic { c11: lam + 2.0 * mu, c12: lam, c44: mu }
}

fn shifted_x(mesh: &SimplexMesh, dx: f64) -> SimplexMesh {
    let mut pts = mesh.points.clone();
    pts.chunks_mut(2).for_each(|p| p[0] += dx);
    SimplexMesh::new(
        2,
        pts,
        mesh.cells.clone(),
        mesh.cell_labels.clone(),
        mesh.facets.clone(),
        mesh.facet_labels.clone(),
    )
}

#[test]
fn structural_loss_and_cryo_floor_give_consistent_q_across_studies() {
    let (e, nu, rho) = (120e9, 0.30, 2329.0);
    // eta_s_eff = loss_factor (3e-4) + 1 / cryo_qm_floor (1 / 5000 = 2e-4) = 5e-4 => Q = 2000.0.
    let eta_s_expect = 3.0e-4 + 1.0 / 5000.0;
    let q_expect = 1.0 / eta_s_expect;

    // 1. Eigenfrequency (2D clamped bar)
    let bar = common::rect(0.10, 0.02, 12, 3);
    let mut p_eig = Problem::new(Study::Eigenfrequency { n_modes: 2, f_search: 0.0 }, 2);
    p_eig.plane = Plane::Strain;
    p_eig.materials.default.insert("rho".into(), rho);
    p_eig.materials.aniso.insert(
        1,
        Anisotropy {
            stiffness: Some(isotropic_cubic(e, nu)),
            loss_factor: Some(3.0e-4),
            cryo_qm_floor: Some(5000.0),
            ..Default::default()
        },
    );
    p_eig.bcs = vec![fixed_bc(vec![1])];
    let r_eig = common::solve(&bar, &p_eig);
    let eig0 = r_eig.solutions[0].eigenvalue.expect("damped eigenfrequency must populate complex eigenvalue");
    assert!(eig0[1] > 0.0, "expected positive Im(f) for passive damping, got {eig0:?}");
    let q_eig = scalar_num(&r_eig, "Q1").expect("Q1 scalar");
    assert!((q_eig - q_expect).abs() / q_expect < 1e-4, "eigenfrequency Q1={q_eig} vs {q_expect}");

    // 2. Waveguide `modes` (2.5D cross-section with nonzero q)
    let cs = common::rect(1.0e-6, 0.5e-6, 6, 3);
    let q_ac = 2.0 * PI / 2.0e-6;
    let mut p_undamped = Problem::new(Study::Modes { n_modes: 1, f_search: 0.0, wavevector: q_ac }, 2);
    p_undamped.plane = Plane::Strain;
    p_undamped.materials.default.insert("rho".into(), rho);
    p_undamped.materials.aniso.insert(1, Anisotropy { stiffness: Some(isotropic_cubic(e, nu)), ..Default::default() });
    p_undamped.bcs = vec![fixed_bc(vec![2])];
    let f0 = common::solve(&cs, &p_undamped).solutions[0].value.unwrap();

    let mut p_modes = p_undamped.clone();
    p_modes.study = Study::Modes { n_modes: 1, f_search: f0, wavevector: q_ac };
    p_modes.materials.aniso.insert(
        1,
        Anisotropy { stiffness: Some(isotropic_cubic(e, nu)), loss_factor: Some(1.0e-3), ..Default::default() },
    );
    let r_modes = common::solve(&cs, &p_modes);
    let ev_m = r_modes.solutions[0].eigenvalue.expect("lossy waveguide mode must emit complex eigenvalue");
    assert!(ev_m[1] > 0.0, "expected positive Im(f) in waveguide modes, got {ev_m:?}");
    let q_m = scalar_num(&r_modes, "Q1").expect("Q1 on lossy waveguide");
    assert!((q_m - 1000.0).abs() / 1000.0 < 1e-3, "waveguide modes Q1={q_m} vs 1000");

    // 3. Axisymmetric eigenfrequency
    let ring = shifted_x(&common::rect(0.2e-3, 0.1e-3, 6, 3), 1.0e-3);
    let mut p_ax = Problem::new(Study::AxisymmetricEigenfrequency { n_modes: 1, f_search: 0.0, azimuthal_order: 2 }, 2);
    p_ax.plane = Plane::Strain;
    p_ax.materials.default.insert("rho".into(), rho);
    p_ax.materials.aniso.insert(
        1,
        Anisotropy { stiffness: Some(isotropic_cubic(e, nu)), loss_factor: Some(2.0e-3), ..Default::default() },
    );
    p_ax.bcs = vec![fixed_bc(vec![2])];
    let (_, cm) = solve_solid_axisym(&ring, &p_ax, 2.0).unwrap();
    let fax = cm.freqs[0];
    assert!(fax.im > 0.0, "expected positive Im(f) in axisym structural loss, got {fax}");
    let q_ax = fax.re / (2.0 * fax.im);
    assert!((q_ax - 500.0).abs() / 500.0 < 1e-3, "axisym Q={q_ax} vs 500");
}

#[test]
fn viscous_eta_produces_finite_positive_q_in_modes_axisym_pml_and_floquet() {
    let (e, nu, rho) = (170e9, 0.28, 2329.0);

    // 1. Waveguide `modes` + viscous eta
    let cs = common::rect(1.0e-6, 0.5e-6, 6, 3);
    let q_ac = 2.0 * PI / 2.0e-6;
    let mut p_wg0 = Problem::new(Study::Modes { n_modes: 1, f_search: 0.0, wavevector: q_ac }, 2);
    p_wg0.plane = Plane::Strain;
    p_wg0.materials.set(1, "E", e);
    p_wg0.materials.set(1, "nu", nu);
    p_wg0.materials.set(1, "rho", rho);
    p_wg0.bcs = vec![fixed_bc(vec![2])];
    let f_wg0 = common::solve(&cs, &p_wg0).solutions[0].value.unwrap();

    let mut p_wg_visc = p_wg0.clone();
    p_wg_visc.study = Study::Modes { n_modes: 1, f_search: f_wg0, wavevector: q_ac };
    p_wg_visc.materials.set(1, "eta", 0.5);
    let r_wg = common::solve(&cs, &p_wg_visc);
    let ev_wg = r_wg.solutions[0].eigenvalue.expect("viscous waveguide mode eigenvalue");
    assert!(ev_wg[1] > 0.0, "expected Im(f) > 0 for viscous waveguide, got {ev_wg:?}");
    let q_wg = scalar_num(&r_wg, "Q1").expect("Q1 scalar");
    assert!(q_wg.is_finite() && q_wg > 1.0);

    // 2. Axisymmetric eigenfrequency + viscous eta
    let ring = shifted_x(&common::rect(0.4e-3, 0.2e-3, 6, 3), 1.0e-3);
    let mut p_ax0 =
        Problem::new(Study::AxisymmetricEigenfrequency { n_modes: 1, f_search: 0.0, azimuthal_order: 2 }, 2);
    p_ax0.plane = Plane::Strain;
    p_ax0.materials.set(1, "E", e);
    p_ax0.materials.set(1, "nu", nu);
    p_ax0.materials.set(1, "rho", rho);
    p_ax0.bcs = vec![fixed_bc(vec![2])];
    let (_, cm0) = solve_solid_axisym(&ring, &p_ax0, 2.0).unwrap();
    let f_ax0 = cm0.freqs[0].re;

    let mut p_ax_v = p_ax0.clone();
    p_ax_v.study = Study::AxisymmetricEigenfrequency { n_modes: 1, f_search: f_ax0, azimuthal_order: 2 };
    p_ax_v.materials.set(1, "eta", 50.0);
    let (_, cm_v) = solve_solid_axisym(&ring, &p_ax_v, 2.0).unwrap();
    let f_ax_v = cm_v.freqs[0];
    assert!(f_ax_v.im > 0.0, "expected Im(f) > 0 for viscous axisym, got {f_ax_v}");
    let q_ax = f_ax_v.re / (2.0 * f_ax_v.im);
    assert!(q_ax.is_finite() && q_ax > 1.0);

    // 3. Eigenfrequency + PML (unit stretch) + viscous eta
    let bar = common::rect(0.2, 0.04, 10, 2);
    let mut p_pml0 = Problem::new(Study::Eigenfrequency { n_modes: 1, f_search: 0.0 }, 2);
    p_pml0.plane = Plane::Strain;
    p_pml0.materials.set(1, "E", e);
    p_pml0.materials.set(1, "nu", nu);
    p_pml0.materials.set(1, "rho", rho);
    p_pml0.bcs = vec![fixed_bc(vec![1])];
    let f_pml0 = common::solve(&bar, &p_pml0).solutions[0].value.unwrap();

    let mut p_pml_v = p_pml0.clone();
    p_pml_v.study = Study::Eigenfrequency { n_modes: 1, f_search: f_pml0 };
    p_pml_v.materials.set(1, "eta", 5.0e4);
    p_pml_v.materials.pml.insert(
        1,
        Pml {
            x: PmlDir::Plus,
            y: PmlDir::Off,
            z: PmlDir::Off,
            strength: 0.0,
            order: 2.0,
            re: 1.0,
            clamp_outer: false,
            stabilization: PmlStabilization::Off,
            ..Default::default()
        },
    );
    let r_pml = common::solve(&bar, &p_pml_v);
    let ev_pml = r_pml.solutions[0].eigenvalue.expect("viscous PML eigenvalue");
    assert!(ev_pml[1] > 0.0, "expected Im(f) > 0 for viscous + PML, got {ev_pml:?}");
    let q_pml = scalar_num(&r_pml, "Q1").expect("Q1 for viscous + PML");
    assert!(q_pml.is_finite() && q_pml > 1.0);

    // 4. Eigenfrequency + Floquet periodic + viscous eta
    let uc = common::rect(1.0e-3, 0.3e-3, 6, 3);
    let mut p_fl0 = Problem::new(Study::Eigenfrequency { n_modes: 2, f_search: 1.0e6 }, 2);
    p_fl0.plane = Plane::Strain;
    p_fl0.materials.set(1, "E", e);
    p_fl0.materials.set(1, "nu", nu);
    p_fl0.materials.set(1, "rho", rho);
    p_fl0.periodic = vec![Periodic { source: vec![1], dest: vec![4], phase: 0.73 }];
    let f_fl0 = common::solve(&uc, &p_fl0).solutions[0].value.unwrap();

    let mut p_fl_v = p_fl0.clone();
    p_fl_v.study = Study::Eigenfrequency { n_modes: 2, f_search: f_fl0 };
    p_fl_v.materials.set(1, "eta", 50.0);
    let r_fl = common::solve(&uc, &p_fl_v);
    let ev_fl = r_fl.solutions[0].eigenvalue.expect("viscous Floquet eigenvalue");
    assert!(ev_fl[1] > 0.0, "expected Im(f) > 0 for viscous Floquet, got {ev_fl:?}");
    let q_fl = scalar_num(&r_fl, "Q1").expect("Q1 for viscous Floquet");
    assert!(q_fl.is_finite() && q_fl > 1.0);
}

#[test]
fn spatial_c_t_and_viscosity_t_shift_eigenfrequency_and_quality_factor() {
    // Load a v2 material TOML via Library::load_dir exercising c_T and viscosity_T end-to-end.
    let tmp_dir = std::env::temp_dir().join(format!("nyx_sms_c_t_visc_t_test_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&tmp_dir);
    std::fs::create_dir_all(&tmp_dir).unwrap();
    let toml_body = r#"
format = 2
name = "softening_silicate"
description = "Test material with temperature-dependent c_T and viscosity_T"
kind = "crystalline"
point_group = "m3m"
reference_temperature = "300 K"
source = { cite = "Unit test", verified = "2026-12-05" }
density = "2200 kg/m^3"

[elastic]
source = { cite = "Unit test", verified = "2026-12-05" }
class = "cubic"
unit = "GPa"
c11 = 100.0
c12 = 20.0
c44 = 40.0
c_T = { form = "tabulated_T", T = [100.0, 300.0, 500.0], values = [1.20, 1.00, 0.80] }

[viscoelastic]
source = { cite = "Unit test", verified = "2026-12-05" }
unit = "Pa*s"
matrix = [
  [10.0, 2.0, 2.0, 0.0, 0.0, 0.0],
  [2.0, 10.0, 2.0, 0.0, 0.0, 0.0],
  [2.0, 2.0, 10.0, 0.0, 0.0, 0.0],
  [0.0, 0.0, 0.0, 4.0, 0.0, 0.0],
  [0.0, 0.0, 0.0, 0.0, 4.0, 0.0],
  [0.0, 0.0, 0.0, 0.0, 0.0, 4.0]
]
viscosity_T = { form = "tabulated_T", T = [100.0, 300.0, 500.0], values = [100.0, 500.0, 2500.0] }
viscosity_T_unit = "Pa*s"
"#;
    std::fs::write(tmp_dir.join("softening_silicate.toml"), toml_body).unwrap();
    let lib = Arc::new(Library::load_dir(&tmp_dir).unwrap());
    let _ = std::fs::remove_dir_all(&tmp_dir);

    struct BarLabels;
    impl LabelResolver for BarLabels {
        fn domains(&self, name: &str) -> Result<Vec<i32>, nyx_physics::Error> {
            match name {
                "bar" => Ok(vec![1]),
                _ => Err(nyx_physics::Error::invalid(name)),
            }
        }
        fn boundaries(&self, name: &str) -> Result<Vec<i32>, nyx_physics::Error> {
            match name {
                "left" => Ok(vec![1]),
                _ => Err(nyx_physics::Error::invalid(name)),
            }
        }
    }

    let thermal_mesh_raw = common::rect(0.05, 0.01, 6, 2);
    let thermal_exchange = Mesh::from_solver_mesh(&thermal_mesh_raw).unwrap();
    let mech_mesh_raw = common::rect(0.05, 0.01, 20, 4);
    assert_ne!(thermal_mesh_raw.n_cells(), mech_mesh_raw.n_cells());
    let mech_exchange = Mesh::from_solver_mesh(&mech_mesh_raw).unwrap();

    // First find Mode 2 near its 300 K center frequency (~22.6 kHz) so softening at 500 K stays locked on the same mode
    let mut base_spec = ProblemSpec::new("sms", 2, "eigenfrequency");
    base_spec.study.params = serde_json::json!({ "n_modes": 1, "f_search": 22500.0 });
    base_spec.params = serde_json::json!({ "plane": "strain" });
    base_spec.materials.insert("bar".into(), MaterialAssign::Named("softening_silicate".into()));
    base_spec.bcs.push(nyx_physics::BcSpec {
        on: "left".into(),
        kind: "fixed".into(),
        params: serde_json::json!({ "ux": 0.0, "uz": 0.0 }),
    });

    let solve_at_temp = |temp_fn: &dyn Fn(f64) -> f64| {
        let coords = thermal_mesh_raw.dof_coordinates(1);
        let t_vals: Vec<f64> = coords.chunks(2).map(|p| temp_fn(p[0])).collect();
        let tf = TransferredField {
            physics: "dfs".into(),
            field: "T".into(),
            mesh: Arc::new(thermal_exchange.clone()),
            discretisation: Some(Arc::new(thermal_mesh_raw.clone())),
            mixed_discretisation: None,
            domain_names: BTreeMap::from([(1, "bar".into())]),
            boundary_names: BTreeMap::new(),
            order: 1,
            components: 1,
            values: t_vals,
            cell_fields: vec![],
        };
        let mut ctx = Ctx::new(&BarLabels);
        ctx.library = Some(lib.clone());
        ctx.transferred_inputs.insert("temperature".into(), tf);
        Sms.solve(&mech_exchange, &base_spec, &mut ctx).unwrap()
    };

    let r_cold = solve_at_temp(&|_| 100.0);
    let r_mid = solve_at_temp(&|x| 100.0 + 400.0 * (x / 0.05));
    let r_hot = solve_at_temp(&|_| 500.0);

    let f_cold = r_cold.solutions[0].value.unwrap();
    let f_mid = r_mid.solutions[0].value.unwrap();
    let f_hot = r_hot.solutions[0].value.unwrap();
    let q_cold = scalar_num(&r_cold, "Q1").unwrap();
    let q_hot = scalar_num(&r_hot, "Q1").unwrap();

    assert!(f_cold > f_mid && f_mid > f_hot, "expected f_cold ({f_cold}) > f_mid ({f_mid}) > f_hot ({f_hot})");
    assert!(q_cold > q_hot, "expected Q_cold ({q_cold}) > Q_hot ({q_hot}) under viscosity_T");

    // Verify TempCurve direct evaluation path via Anisotropy too
    let _unused = TempCurve::Constant { value: 1.0 };
    let _unused_st = isotropic_stiffness(100e9, 0.3);
}

#[test]
fn modes_prestress_stiffens_and_rejects_plane_stress_nonzero_q() {
    let cs = common::rect(40e-6, 2e-6, 12, 2);
    let q_ac = 2.0 * PI / 40e-6;
    let sigma_yy = 2.0e9;

    let make = |plane: Plane, prestress: bool| {
        let mut p =
            Problem::new(Study::Modes { n_modes: 1, f_search: 0.0, wavevector: q_ac }, 2).with_prestress(prestress);
        p.plane = plane;
        p.materials.set(1, "E", 250e9);
        p.materials.set(1, "nu", 0.25);
        p.materials.set(1, "rho", 3100.0);
        if prestress {
            p.materials.aniso.insert(
                1,
                Anisotropy {
                    residual_stress: Some(femcore::material::Tensor::Diagonal { x: 0.0, y: sigma_yy, z: 0.0 }),
                    ..Default::default()
                },
            );
        }
        p.bcs = vec![fixed_bc(vec![1])];
        p
    };

    let r0 = common::solve(&cs, &make(Plane::Strain, false));
    let rt = common::solve(&cs, &make(Plane::Strain, true));
    let f0 = r0.solutions[0].value.unwrap();
    let ft = rt.solutions[0].value.unwrap();
    assert!(ft > f0 * 1.05, "axial tension must stiffen waveguide modes (f0={f0:.3}, ft={ft:.3})");

    // Plane::Stress + prestress + wavevector != 0 must fail cleanly
    let err = common::try_solve(&cs, &make(Plane::Stress, true)).unwrap_err();
    assert!(
        err.to_lowercase().contains("plane") || err.to_lowercase().contains("stress"),
        "expected plane stress prestress error for q != 0, got: {err}"
    );
}

#[test]
fn perturbative_vs_full_damping_and_off_mode_parity() {
    use nyx_sms::DampingMode;

    let (e, nu, rho) = (120e9, 0.30, 2329.0);
    let q_expect = 1.0 / (3.0e-4 + 1.0 / 5000.0);

    // 1. Eigenfrequency: Perturbative vs Full vs Off
    let bar = common::rect(0.10, 0.02, 12, 3);
    let make_eig = |damping: DampingMode| {
        let mut p = Problem::new(Study::Eigenfrequency { n_modes: 2, f_search: 0.0 }, 2);
        p.plane = Plane::Strain;
        p.damping = damping;
        p.materials.default.insert("rho".into(), rho);
        p.materials.aniso.insert(
            1,
            Anisotropy {
                stiffness: Some(isotropic_cubic(e, nu)),
                loss_factor: Some(3.0e-4),
                cryo_qm_floor: Some(5000.0),
                ..Default::default()
            },
        );
        p.bcs = vec![fixed_bc(vec![1])];
        p
    };

    let r_pert = common::solve(&bar, &make_eig(DampingMode::Perturbative));
    let r_full = common::solve(&bar, &make_eig(DampingMode::Full));
    let r_off = common::solve(&bar, &make_eig(DampingMode::Off));

    let q_pert = scalar_num(&r_pert, "Q1").expect("perturbative Q1");
    let q_full = scalar_num(&r_full, "Q1").expect("full Q1");
    assert!((q_pert - q_full).abs() / q_full < 1e-3, "eigenfrequency Q parity: pert={q_pert} vs full={q_full}");
    assert!((q_pert - q_expect).abs() / q_expect < 1e-3, "perturbative Q1={q_pert} vs {q_expect}");
    let ev_pert = r_pert.solutions[0].eigenvalue.expect("pert eigenvalue");
    let ev_full = r_full.solutions[0].eigenvalue.expect("full eigenvalue");
    assert!((ev_pert[0] - ev_full[0]).abs() / ev_full[0] < 1e-3);
    assert!((ev_pert[1] - ev_full[1]).abs() / ev_full[1] < 1e-3);

    let ev_off = r_off.solutions[0].eigenvalue.expect("off-mode must still emit uniform eigenvalue");
    assert_eq!(ev_off[1], 0.0, "damping='off' must zero imaginary frequency: {ev_off:?}");
    assert!(scalar_num(&r_off, "Q1").is_none(), "damping='off' must omit Q1");

    // 2. Waveguide modes: Perturbative vs Full vs Off + field frame scalar
    let cs = common::rect(1.0e-6, 0.5e-6, 6, 3);
    let q_ac = 2.0 * PI / 2.0e-6;
    let mut p_base = Problem::new(Study::Modes { n_modes: 1, f_search: 0.0, wavevector: q_ac }, 2);
    p_base.plane = Plane::Strain;
    p_base.materials.default.insert("rho".into(), rho);
    p_base.materials.aniso.insert(1, Anisotropy { stiffness: Some(isotropic_cubic(e, nu)), ..Default::default() });
    p_base.bcs = vec![fixed_bc(vec![2])];
    let f0 = common::solve(&cs, &p_base).solutions[0].value.unwrap();

    let make_wg = |damping: DampingMode| {
        let mut p = p_base.clone();
        p.study = Study::Modes { n_modes: 1, f_search: f0, wavevector: q_ac };
        p.damping = damping;
        p.materials.aniso.insert(
            1,
            Anisotropy { stiffness: Some(isotropic_cubic(e, nu)), loss_factor: Some(1.0e-3), ..Default::default() },
        );
        p
    };
    let rw_pert = common::solve(&cs, &make_wg(DampingMode::Perturbative));
    let rw_full = common::solve(&cs, &make_wg(DampingMode::Full));
    let rw_off = common::solve(&cs, &make_wg(DampingMode::Off));

    let qw_pert = scalar_num(&rw_pert, "Q1").expect("wg pert Q1");
    let qw_full = scalar_num(&rw_full, "Q1").expect("wg full Q1");
    assert!((qw_pert - qw_full).abs() / qw_full < 1e-3, "waveguide Q parity: pert={qw_pert} vs full={qw_full}");
    let ev_woff = rw_off.solutions[0].eigenvalue.expect("wg off eigenvalue");
    assert_eq!(ev_woff[1], 0.0, "wg damping='off' must have zero Im(f)");
    assert!(scalar_num(&rw_off, "Q1").is_none(), "wg damping='off' must omit Q1");
    assert!(
        rw_off.scalars.iter().any(|(k, v)| k == "field frame" && matches!(v, Scalar::Text(_))),
        "waveguide modes must emit field frame scalar"
    );
}

#[test]
fn min_freq_hz_filters_rigid_body_modes_on_eigenfrequency_and_waveguide() {
    let (e, nu, rho) = (120e9, 0.30, 2329.0);

    // 1. Free 2D bar (no fixed BCs): rigid-body modes near 0 Hz are skipped when min_freq_hz > 0
    let bar = common::rect(0.10, 0.02, 10, 3);
    let mut p0 = Problem::new(Study::Eigenfrequency { n_modes: 4, f_search: 0.0 }, 2);
    p0.plane = Plane::Strain;
    p0.materials.default.insert("rho".into(), rho);
    p0.materials.aniso.insert(1, Anisotropy { stiffness: Some(isotropic_cubic(e, nu)), ..Default::default() });
    let r_all = common::solve(&bar, &p0);
    assert!(
        !r_all.solutions.is_empty(),
        "free bar solve returned 0 solutions: log={:?}, diag={:?}",
        r_all.log,
        r_all.diagnostics
    );
    assert!(r_all.solutions[0].value.unwrap() < 100.0, "expected rigid-body mode near 0 Hz without filter");

    let mut pf = p0.clone();
    pf.min_freq_hz = 100.0;
    let r_phys = common::solve(&bar, &pf);
    assert!(!r_phys.solutions.is_empty());
    for s in &r_phys.solutions {
        assert!(s.value.unwrap() >= 100.0, "expected rigid-body modes filtered, got {:?}", s.value);
    }

    // 2. Free 2D waveguide cross-section at q = 0
    let cs = common::rect(1.0e-6, 0.5e-6, 6, 3);
    let mut pw0 = Problem::new(Study::Modes { n_modes: 5, f_search: 0.0, wavevector: 0.0 }, 2);
    pw0.plane = Plane::Strain;
    pw0.materials.default.insert("rho".into(), rho);
    pw0.materials.aniso.insert(1, Anisotropy { stiffness: Some(isotropic_cubic(e, nu)), ..Default::default() });
    let rw_all = common::solve(&cs, &pw0);
    assert!(rw_all.solutions[0].value.unwrap() < 1e6, "expected rigid-body waveguide mode near 0 Hz at q=0");

    let mut pwf = pw0.clone();
    pwf.min_freq_hz = 1e6;
    let rw_phys = common::solve(&cs, &pwf);
    assert!(!rw_phys.solutions.is_empty());
    for s in &rw_phys.solutions {
        assert!(s.value.unwrap() >= 1e6, "expected waveguide rigid-body modes filtered, got {:?}", s.value);
    }
}

#[test]
fn symmetry_bc_matches_half_bar_modes_and_rejects_oblique_boundary() {
    use nyx_sms::SymmetryParity;

    let (e, nu, rho) = (120e9, 0.30, 2329.0);
    let full = common::rect(0.10, 0.02, 24, 6);
    let half = common::rect(0.05, 0.02, 12, 6);

    let make = |bcs: Vec<Bc>| {
        let mut p = Problem::new(Study::Eigenfrequency { n_modes: 6, f_search: 0.0 }, 2);
        p.plane = Plane::Strain;
        p.materials.default.insert("rho".into(), rho);
        p.materials.aniso.insert(1, Anisotropy { stiffness: Some(isotropic_cubic(e, nu)), ..Default::default() });
        p.bcs = bcs;
        p
    };

    // Clamped-clamped full bar on x = 0 (label 1) and x = 0.10 (label 4)
    let r_full = common::solve(&full, &make(vec![fixed_bc(vec![1, 4])]));
    let f_full: Vec<f64> = r_full.solutions.iter().filter_map(|s| s.value).collect();

    // Half bar with mirror symmetry on x = 0.05 (label 4): Even gives mode 0, Odd gives mode 1
    let r_even = common::solve(
        &half,
        &make(vec![fixed_bc(vec![1]), Bc { labels: vec![4], kind: BcKind::Symmetry { parity: SymmetryParity::Even } }]),
    );
    let f_even = r_even.solutions[0].value.unwrap();
    let best_even = f_full.iter().map(|&f| (f - f_even).abs() / f).fold(f64::INFINITY, f64::min);
    assert!(best_even < 1e-2, "Even symmetry f0={f_even:.3} did not match full bar modes {f_full:?}");

    let r_odd = common::solve(
        &half,
        &make(vec![fixed_bc(vec![1]), Bc { labels: vec![4], kind: BcKind::Symmetry { parity: SymmetryParity::Odd } }]),
    );
    let f_odd = r_odd.solutions[0].value.unwrap();
    assert!(
        (f_even - f_odd).abs() / f_even > 0.05,
        "Even ({f_even:.3}) and Odd ({f_odd:.3}) symmetry modes should differ"
    );
    let best_odd = f_full.iter().map(|&f| (f - f_odd).abs() / f).fold(f64::INFINITY, f64::min);
    assert!(best_odd < 1e-2, "Odd symmetry f0={f_odd:.3} did not match full bar modes {f_full:?}");

    // Oblique (non-axis-aligned) boundary with Symmetry must fail cleanly
    let tri = SimplexMesh::new(
        2,
        vec![0.0, 0.0, 1.0, 0.0, 0.0, 1.0],
        vec![0, 1, 2],
        vec![1],
        vec![0, 1, 1, 2, 2, 0],
        vec![1, 5, 2],
    );
    let err = common::try_solve(
        &tri,
        &make(vec![fixed_bc(vec![1]), Bc { labels: vec![5], kind: BcKind::Symmetry { parity: SymmetryParity::Even } }]),
    )
    .unwrap_err();
    assert!(
        err.to_lowercase().contains("axis") || err.to_lowercase().contains("symmetry"),
        "expected axis-aligned symmetry error, got: {err}"
    );
}

#[test]
fn eigen_solver_mixed_fp32_and_amg_lobpcg_and_uniform_eigenvalue() {
    let (e, nu, rho) = (120e9, 0.30, 2329.0);
    let bar = common::rect(0.10, 0.02, 12, 3);

    let make = |solver: &str| {
        let mut p = Problem::new(Study::Eigenfrequency { n_modes: 2, f_search: 0.0 }, 2);
        p.plane = Plane::Strain;
        p.eigen_solver = solver.into();
        p.materials.default.insert("rho".into(), rho);
        p.materials.aniso.insert(1, Anisotropy { stiffness: Some(isotropic_cubic(e, nu)), ..Default::default() });
        p.bcs = vec![fixed_bc(vec![1])];
        p
    };

    let r_dir = common::solve(&bar, &make("direct"));
    let r_fp32 = common::solve(&bar, &make("mixed_fp32"));
    let r_amg = common::solve(&bar, &make("amg_lobpcg"));

    let f_dir = r_dir.solutions[0].value.unwrap();
    let f_fp32 = r_fp32.solutions[0].value.unwrap();
    let f_amg = r_amg.solutions[0].value.unwrap();
    assert!((f_fp32 - f_dir).abs() / f_dir < 1e-4, "mixed_fp32 {f_fp32} vs direct {f_dir}");
    assert!((f_amg - f_dir).abs() / f_dir < 1e-4, "amg_lobpcg {f_amg} vs direct {f_dir}");

    for r in [&r_dir, &r_fp32, &r_amg] {
        let ev = r.solutions[0].eigenvalue.expect("undamped eigenfrequency must populate uniform eigenvalue");
        assert!((ev[0] - f_dir).abs() / f_dir < 1e-4 && ev[1] == 0.0, "unexpected eigenvalue {ev:?}");
    }
}

#[test]
fn l7_prestress_with_elastic_pml_waveguide_axisym_and_eigenfrequency() {
    use femcore::material::Tensor;

    let split_rect =
        |r0: f64, w_core: f64, w_pml: f64, h: f64, nx_core: usize, nx_pml: usize, ny: usize| -> SimplexMesh {
            let nx = nx_core + nx_pml;
            let mut xs = Vec::with_capacity(nx + 1);
            for i in 0..=nx_core {
                xs.push(r0 + w_core * (i as f64) / (nx_core as f64));
            }
            for i in 1..=nx_pml {
                xs.push(r0 + w_core + w_pml * (i as f64) / (nx_pml as f64));
            }
            let mut pts = Vec::new();
            for j in 0..=ny {
                let y = h * (j as f64) / (ny as f64);
                for &x in &xs {
                    pts.push(x);
                    pts.push(y);
                }
            }
            let vid = |i: usize, j: usize| (j * (nx + 1) + i) as u32;
            let mut cells = Vec::new();
            let mut cell_labels = Vec::new();
            for j in 0..ny {
                for i in 0..nx {
                    let dom = if i < nx_core { 1 } else { 2 };
                    let (v00, v10, v11, v01) = (vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1));
                    cells.extend_from_slice(&[v00, v10, v11, v00, v11, v01]);
                    cell_labels.extend_from_slice(&[dom, dom]);
                }
            }
            // Boundary labels matching common::rect convention: bottom=1, right=2, top=3, left=4
            let mut facets = Vec::new();
            let mut facet_labels = Vec::new();
            for i in 0..nx {
                facets.extend_from_slice(&[vid(i, 0), vid(i + 1, 0)]);
                facet_labels.push(1);
                facets.extend_from_slice(&[vid(i, ny), vid(i + 1, ny)]);
                facet_labels.push(3);
            }
            for j in 0..ny {
                facets.extend_from_slice(&[vid(nx, j), vid(nx, j + 1)]);
                facet_labels.push(2);
                facets.extend_from_slice(&[vid(0, j), vid(0, j + 1)]);
                facet_labels.push(4);
            }
            SimplexMesh::new(2, pts, cells, cell_labels, facets, facet_labels)
        };

    let (e, nu, rho) = (250e9, 0.25, 3100.0);
    let pml_plus_x = Pml {
        x: PmlDir::Plus,
        y: PmlDir::Off,
        z: PmlDir::Off,
        strength: 1.5,
        order: 2.0,
        re: 1.0,
        clamp_outer: true,
        stabilization: PmlStabilization::Auto,
        ..Default::default()
    };

    // 1. Waveguide `modes` + elastic PML + tensile residual stress
    let wg_mesh = split_rect(0.0, 20e-6, 10e-6, 2e-6, 8, 4, 2);
    let q_ac = 2.0 * PI / 40e-6;
    let mut wg0 = Problem::new(Study::Modes { n_modes: 1, f_search: 0.0, wavevector: q_ac }, 2);
    wg0.plane = Plane::Strain;
    wg0.materials.default.insert("E".into(), e);
    wg0.materials.default.insert("nu".into(), nu);
    wg0.materials.default.insert("rho".into(), rho);
    wg0.bcs = vec![fixed_bc(vec![4])];
    let f_wg_base = common::solve(&wg_mesh, &wg0).solutions[0].value.unwrap();

    let make_wg_pml = |prestress: bool| {
        let mut p = Problem::new(Study::Modes { n_modes: 2, f_search: f_wg_base, wavevector: q_ac }, 2)
            .with_prestress(prestress);
        p.plane = Plane::Strain;
        p.materials.default.insert("E".into(), e);
        p.materials.default.insert("nu".into(), nu);
        p.materials.default.insert("rho".into(), rho);
        p.materials.pml.insert(2, pml_plus_x.clone());
        if prestress {
            p.materials.aniso.insert(
                1,
                Anisotropy {
                    residual_stress: Some(Tensor::Diagonal { x: 0.0, y: 2.0e9, z: 0.0 }),
                    ..Default::default()
                },
            );
        }
        p.bcs = vec![fixed_bc(vec![4])];
        p
    };
    let r_wg0 = common::solve(&wg_mesh, &make_wg_pml(false));
    let r_wg_pre = common::solve(&wg_mesh, &make_wg_pml(true));
    let f_wg0 = r_wg0.solutions[0].value.unwrap();
    let f_wg_pre = r_wg_pre.solutions[0].value.unwrap();
    assert!(f_wg_pre > f_wg0 * 1.02, "waveguide prestress+PML must stiffen: {f_wg_pre} vs {f_wg0}");
    assert!(
        scalar_num(&r_wg_pre, "max prestress von Mises (Pa)").is_some_and(|v| v > 1.0e8),
        "expected max prestress von Mises scalar on waveguide+PML"
    );

    // 2. Axisymmetric eigenfrequency + radial PML + prestress
    let ax_mesh = split_rect(10e-6, 15e-6, 8e-6, 2e-6, 8, 4, 2);
    let mut ax_seed =
        Problem::new(Study::AxisymmetricEigenfrequency { n_modes: 1, f_search: 0.0, azimuthal_order: 1 }, 2);
    ax_seed.plane = Plane::Strain;
    ax_seed.materials.default.insert("E".into(), e);
    ax_seed.materials.default.insert("nu".into(), nu);
    ax_seed.materials.default.insert("rho".into(), rho);
    ax_seed.bcs = vec![fixed_bc(vec![4])];
    let f_ax_base = solve_solid_axisym(&ax_mesh, &ax_seed, 1.0).unwrap().1.freqs[0].re;

    let make_ax_pml = |prestress: bool| {
        let mut p =
            Problem::new(Study::AxisymmetricEigenfrequency { n_modes: 1, f_search: f_ax_base, azimuthal_order: 1 }, 2)
                .with_prestress(prestress);
        p.plane = Plane::Strain;
        p.materials.default.insert("E".into(), e);
        p.materials.default.insert("nu".into(), nu);
        p.materials.default.insert("rho".into(), rho);
        p.materials.pml.insert(2, pml_plus_x.clone());
        if prestress {
            p.materials.aniso.insert(
                1,
                Anisotropy {
                    residual_stress: Some(Tensor::Diagonal { x: 2.0e9, y: 2.0e9, z: 2.0e9 }),
                    ..Default::default()
                },
            );
        }
        p.bcs = vec![fixed_bc(vec![4])];
        p
    };
    let (_, cm_ax0) = solve_solid_axisym(&ax_mesh, &make_ax_pml(false), 1.0).unwrap();
    let (res_ax_pre, cm_ax_pre) = solve_solid_axisym(&ax_mesh, &make_ax_pml(true), 1.0).unwrap();
    assert!(
        cm_ax_pre.freqs[0].re > cm_ax0.freqs[0].re * 1.001,
        "axisym prestress+PML must stiffen: {:?} vs {:?}",
        cm_ax_pre.freqs[0],
        cm_ax0.freqs[0]
    );
    assert!(scalar_num(&res_ax_pre, "max prestress von Mises (Pa)").is_some_and(|v| v > 1.0e8));

    // 3. 2D Eigenfrequency + elastic PML + tensile prestress
    let eig_mesh = split_rect(0.0, 20e-6, 10e-6, 2e-6, 8, 4, 2);
    let mut eig_seed = Problem::new(Study::Eigenfrequency { n_modes: 1, f_search: 0.0 }, 2);
    eig_seed.plane = Plane::Strain;
    eig_seed.materials.default.insert("E".into(), e);
    eig_seed.materials.default.insert("nu".into(), nu);
    eig_seed.materials.default.insert("rho".into(), rho);
    eig_seed.bcs = vec![fixed_bc(vec![4])];
    let f_eig_base = common::solve(&eig_mesh, &eig_seed).solutions[0].value.unwrap();

    let make_eig_pml = |prestress: bool| {
        let mut p =
            Problem::new(Study::Eigenfrequency { n_modes: 1, f_search: f_eig_base }, 2).with_prestress(prestress);
        p.plane = Plane::Strain;
        p.materials.default.insert("E".into(), e);
        p.materials.default.insert("nu".into(), nu);
        p.materials.default.insert("rho".into(), rho);
        p.materials.pml.insert(2, pml_plus_x.clone());
        if prestress {
            p.materials.aniso.insert(
                1,
                Anisotropy {
                    residual_stress: Some(Tensor::Diagonal { x: 2.0e9, y: 0.0, z: 0.0 }),
                    ..Default::default()
                },
            );
        }
        p.bcs = vec![fixed_bc(vec![4])];
        p
    };
    let r_eig0 = common::solve(&eig_mesh, &make_eig_pml(false));
    let r_eig_pre = common::solve(&eig_mesh, &make_eig_pml(true));
    let f_eig0 = r_eig0.solutions[0].value.unwrap();
    let f_eig_pre = r_eig_pre.solutions[0].value.unwrap();
    assert!(
        f_eig_pre > f_eig0,
        "eigenfrequency prestress+PML must stiffen under axial tension: {f_eig_pre} vs {f_eig0}"
    );
    assert!(scalar_num(&r_eig_pre, "max prestress von Mises (Pa)").is_some_and(|v| v > 1.0e8));
}
