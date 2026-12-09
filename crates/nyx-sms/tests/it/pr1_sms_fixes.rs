// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Regression tests for PR 1 `nyx-sms` fixes:
//! - O5-2: `SolveResult.physics == "sms"` & `.study` populated across `run` and `piezo`
//! - H2-1 & H3-7a: Floquet `f_search = 0` shift scaling, rigid-body warning, and EGM-safe real congruence
//! - H3-6: `ignored_residual_stress` warning when `prestress == false`
//! - H6-2 / O5-5: uniform `solutions[i].eigenvalue` population and `lrb` `f re` / `f im` scalars
//! - H2-2: small-DOF (`n <= 256`) dense eigensolver fallback in `piezo` and `floquet`

use crate::common;

use femcore::fem::assemble_mass;
use femcore::linalg::csr::RCsr as Csr;
use femcore::material::{Anisotropy, Library, Tensor};
use femcore::mesh::cells::{CellMesh, CellType};
use femcore::mesh::SimplexMesh;
use femcore::progress::Progress;
use femcore::props::{Periodic, Pml, PmlDir};
use nyx_physics::{DiagnosticSeverity, Mesh};
use nyx_sms::{
    floquet, lrb, piezo, pml, run, solid, solve_axisymmetric, solve_solid, solve_waveguide_modes, Bc, BcKind,
    PiezoMode, Problem, Study,
};
use std::f64::consts::PI;
use std::path::Path;

fn wurtzite_piezo_aniso() -> Anisotropy {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../materials");
    let lib = Library::load_dir(&dir).expect("load materials library");
    let mut an = lib.get("aluminum_nitride").unwrap().anisotropy([0.0; 3]);
    an.permittivity_im = None;
    an.viscosity = None;
    an
}

fn assemble_km_2d(mesh: &SimplexMesh, p: &Problem, st: &solid::Setup, rho_val: f64) -> (Csr, Csr) {
    let k = solid::assemble_solid(mesh, &st.c6, p.order, p.plane, p.thickness);
    let rho_cells = vec![rho_val * p.thickness; mesh.n_cells()];
    let m1 = assemble_mass(mesh, p.order, &rho_cells);
    let m = Csr::block_diag(&[&m1, &m1]);
    (k, m)
}

fn has_warning(res: &nyx_physics::SolveResult, code: &str) -> bool {
    res.diagnostics
        .as_ref()
        .is_some_and(|d| d.warnings.iter().any(|w| w.code == code && w.severity == DiagnosticSeverity::Warning))
}

fn quad_bilayer_unit_cell(lx: f64, lz: f64, nx: usize, nz_half: usize) -> Mesh {
    let nz = 2 * nz_half;
    let mut cm = CellMesh::<2>::new();
    let vid = |i: usize, j: usize| (j * (nx + 1) + i) as u32;
    for j in 0..=nz {
        let z = lz * (j as f64) / (nz as f64);
        for i in 0..=nx {
            cm.points.push([lx * (i as f64) / (nx as f64), z]);
        }
    }
    for j in 0..nz {
        let dom = if j < nz_half { 1 } else { 2 };
        for i in 0..nx {
            cm.push_cell(CellType::Quad, &[vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1)], dom);
        }
    }
    for j in 0..nz {
        cm.push_facet(&[vid(0, j), vid(0, j + 1)], 1);
        cm.push_facet(&[vid(nx, j), vid(nx, j + 1)], 4);
    }
    for i in 0..nx {
        cm.push_facet(&[vid(i, 0), vid(i + 1, 0)], 2);
        cm.push_facet(&[vid(i, nz), vid(i + 1, nz)], 3);
    }
    Mesh::D2(cm)
}

#[test]
fn o5_2_piezo_and_stage_solvers_populate_physics_and_study() {
    let mesh = common::rect(1.0e-3, 0.2e-3, 6, 2);
    let raw = Mesh::from_solver_mesh(&mesh).unwrap();

    // 1. Piezo eigenfrequency via direct `piezo::solve_piezo` and `nyx_sms::run`
    let mut p_eig = Problem::new(Study::Eigenfrequency { n_modes: 2, f_search: 0.0 }, 2);
    p_eig.piezoelectric = PiezoMode::On;
    p_eig.materials.set(1, "E", 320e9);
    p_eig.materials.set(1, "nu", 0.24);
    p_eig.materials.set(1, "rho", 3260.0);
    p_eig.materials.aniso.insert(1, wurtzite_piezo_aniso());
    p_eig.bcs = vec![
        Bc { labels: vec![1], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } },
        Bc { labels: vec![2], kind: BcKind::Ground },
    ];

    let r_direct = piezo::solve_piezo(&mesh, &p_eig).unwrap();
    assert_eq!(r_direct.physics, "sms");
    assert_eq!(r_direct.study, "eigenfrequency");

    let r_run = run(&raw, &p_eig, &Progress::new()).unwrap();
    assert_eq!(r_run.physics, "sms");
    assert_eq!(r_run.study, "eigenfrequency");

    // 2. Piezo static via direct `piezo::solve_piezo` and `nyx_sms::run`
    let mut p_stat = p_eig.clone();
    p_stat.study = Study::Static;
    p_stat.bcs.push(Bc { labels: vec![3], kind: BcKind::Potential(5.0) });

    let rs_direct = piezo::solve_piezo(&mesh, &p_stat).unwrap();
    assert_eq!(rs_direct.physics, "sms");
    assert_eq!(rs_direct.study, "static");

    let rs_run = run(&raw, &p_stat, &Progress::new()).unwrap();
    assert_eq!(rs_run.physics, "sms");
    assert_eq!(rs_run.study, "static");

    // 3. Piezo driven via `nyx_sms::run`
    let mut p_drv = p_eig.clone();
    p_drv.study = Study::Driven {
        f_min: 1.0e5,
        f_max: 2.0e5,
        n_points: 2,
        freqs_hz: Some(vec![1.0e5, 2.0e5]),
        prom_tol: None,
        max_hdm_solves: 4,
        strict_prom_tol: false,
        seed_freqs_hz: Vec::new(),
        solver: "auto".into(),
        blr_tol: 1e-6,
        sweep_mode: "auto".into(),
        aaa_tol: 1e-3,
    };
    p_drv.bcs = vec![
        Bc { labels: vec![1], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } },
        Bc { labels: vec![2], kind: BcKind::Ground },
        Bc { labels: vec![3], kind: BcKind::Terminal { name: "P1".into(), z0_ohm: 50.0 } },
    ];
    let rd_run = run(&raw, &p_drv, &Progress::new()).unwrap();
    assert_eq!(rd_run.physics, "sms");
    assert_eq!(rd_run.study, "driven");
}

#[test]
fn h2_1_and_h3_7a_floquet_bilayer_phase_zero_returns_all_eight_modes_and_guards_real_path() {
    // Micro-scale GHz bilayer (SiO2 + Si, Lx = 1 um, Lz = 0.6 um) where omega^2 ~ 1e20..1e22:
    // previously unscaled sigma = -1.0 crushed theta_elastic ~ 1e-21 < 1e-15 * theta_rigid.
    let lx = 1.0e-6;
    let lz = 0.6e-6;
    let mut tri = common::rect(lx, lz, 6, 4);
    for ci in 0..tri.n_cells() {
        let vs = tri.cell(ci);
        let cz = (tri.point(vs[0] as usize)[1] + tri.point(vs[1] as usize)[1] + tri.point(vs[2] as usize)[1]) / 3.0;
        tri.cell_labels[ci] = if cz < 0.5 * lz { 1 } else { 2 };
    }
    let quad_raw = quad_bilayer_unit_cell(lx, lz, 6, 2);

    let mut p = Problem::new(Study::Eigenfrequency { n_modes: 8, f_search: 0.0 }, 2);
    // Domain 1: SiO2
    p.materials.set(1, "E", 70e9);
    p.materials.set(1, "nu", 0.17);
    p.materials.set(1, "rho", 2200.0);
    // Domain 2: Si
    p.materials.set(2, "E", 170e9);
    p.materials.set(2, "nu", 0.28);
    p.materials.set(2, "rho", 2329.0);
    p.periodic = vec![Periodic { source: vec![1], dest: vec![4], phase: 0.0 }];

    let r_tri = solve_solid(&tri, &p).unwrap();
    assert_eq!(
        r_tri.solutions.len(),
        8,
        "phase=0 unconstrained bilayer must return all 8 requested modes, got {}",
        r_tri.solutions.len()
    );
    let freqs_tri: Vec<f64> = r_tri.solutions.iter().map(|s| s.value.unwrap()).collect();
    // In 2D with periodic x (phase=0) and traction-free top/bottom, there are 2 rigid translations (ux, uz) at ~0 Hz
    // and 6 genuine elastic modes at GHz frequencies (> 1e8 Hz).
    let n_zero = freqs_tri.iter().filter(|&&f| f < 1.0e4).count();
    let n_elastic = freqs_tri.iter().filter(|&&f| f > 1.0e8).count();
    assert_eq!(n_zero, 2, "expected 2 rigid-body zero modes in 2D at phase=0, got freqs={freqs_tri:?}");
    assert_eq!(n_elastic, 6, "expected 6 positive GHz elastic modes, got freqs={freqs_tri:?}");
    assert!(
        has_warning(&r_tri, "floquet_rigid_body_modes"),
        "expected floquet_rigid_body_modes warning when phase=0 and fixed is empty"
    );
    assert_eq!(
        r_tri.diagnostics.as_ref().unwrap().solver_kind,
        "shift_invert_lanczos",
        "lossless symmetric Floquet at phase=0 must take real congruence path"
    );

    // Mixed Quad mesh must also return all 8 modes on the real congruence path and agree on elastic modes
    let r_quad = run(&quad_raw, &p, &Progress::new()).unwrap();
    assert_eq!(r_quad.solutions.len(), 8);
    assert_eq!(r_quad.diagnostics.as_ref().unwrap().solver_kind, "shift_invert_lanczos");
    assert!(has_warning(&r_quad, "floquet_rigid_body_modes"));
    let f3_tri = freqs_tri[2];
    let f3_quad = r_quad.solutions[2].value.unwrap();
    assert!((f3_tri - f3_quad).abs() / f3_tri < 2e-2, "simplex vs quad bilayer f3 mismatch: {f3_tri} vs {f3_quad}");

    // At phase = pi, sin(pi) ~ 0 ALSO takes real congruence path, with no rigid-body zero modes
    let mut p_pi = p.clone();
    p_pi.periodic[0].phase = PI;
    let r_pi = solve_solid(&tri, &p_pi).unwrap();
    assert!(r_pi.solutions.len() >= 8, "expected at least 8 modes at phase=pi, got {}", r_pi.solutions.len());
    assert_eq!(r_pi.diagnostics.as_ref().unwrap().solver_kind, "shift_invert_lanczos");
    assert!(r_pi.solutions.iter().all(|s| s.value.unwrap() > 1.0e8));
    assert!(!has_warning(&r_pi, "floquet_rigid_body_modes"));

    // EGM safety predicate (H3-7a): NEVER take real path when structural loss, viscosity, or PML is active!
    let mut p_loss = p_pi.clone();
    p_loss.study = Study::Eigenfrequency { n_modes: 3, f_search: 0.0 };
    p_loss.materials.set(1, "eta_s", 0.04);
    let r_loss = solve_solid(&tri, &p_loss).unwrap();
    assert_eq!(r_loss.diagnostics.as_ref().unwrap().solver_kind, "shift_invert_complex");
    assert!(r_loss.solutions[0].eigenvalue.unwrap()[1] > 0.0, "structural loss must produce Im(f) > 0");

    let mut p_visc = p_pi.clone();
    p_visc.study = Study::Eigenfrequency { n_modes: 3, f_search: 2.0e9 };
    p_visc.materials.set(1, "eta", 1.0e-2);
    let r_visc = solve_solid(&tri, &p_visc).unwrap();
    assert_eq!(r_visc.diagnostics.as_ref().unwrap().solver_kind, "shift_invert_qep");
    assert!(r_visc.solutions[0].eigenvalue.unwrap()[1] > 0.0, "viscoelasticity must produce Im(f) > 0");

    let mut p_pml = p.clone();
    p_pml.study = Study::Eigenfrequency { n_modes: 3, f_search: 2.0e9 };
    p_pml.bcs = vec![Bc { labels: vec![2], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } }];
    p_pml.materials.pml.insert(2, Pml { z: PmlDir::Plus, strength: 0.5, order: 1.0, ..Default::default() });
    let r_pml = solve_solid(&tri, &p_pml).unwrap();
    assert_eq!(r_pml.diagnostics.as_ref().unwrap().solver_kind, "shift_invert_complex");
    assert!(r_pml.solutions[0].eigenvalue.unwrap()[1].abs() > 0.0, "PML must take complex solver path");
}

#[test]
fn h3_6_ignored_residual_stress_warns_whenever_prestress_inactive() {
    let mesh = common::rect(1.0e-3, 0.2e-3, 6, 2);
    let raw = Mesh::from_solver_mesh(&mesh).unwrap();

    let with_res_stress = |mut p: Problem| -> Problem {
        p.materials.set(1, "E", 200e9);
        p.materials.set(1, "nu", 0.3);
        p.materials.set(1, "rho", 7850.0);
        p.materials.aniso.entry(1).or_default().residual_stress = Some(Tensor::Diagonal { x: 250e6, y: 0.0, z: 0.0 });
        p
    };

    // 1. Static -> warns
    let mut p_stat = with_res_stress(Problem::new(Study::Static, 2));
    p_stat.bcs = vec![
        Bc { labels: vec![1], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } },
        Bc { labels: vec![4], kind: BcKind::Load([0.0, 0.0, -1e4]) },
    ];
    assert!(has_warning(&run(&raw, &p_stat, &Progress::new()).unwrap(), "ignored_residual_stress"));

    // 2. Eigenfrequency with prestress = false -> warns; with prestress = true -> NO warning
    let mut p_eig = with_res_stress(Problem::new(Study::Eigenfrequency { n_modes: 2, f_search: 0.0 }, 2));
    p_eig.bcs = vec![Bc { labels: vec![1, 4], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } }];
    assert!(has_warning(&run(&raw, &p_eig, &Progress::new()).unwrap(), "ignored_residual_stress"));

    let p_eig_on = p_eig.clone().with_prestress(true);
    assert!(!has_warning(&run(&raw, &p_eig_on, &Progress::new()).unwrap(), "ignored_residual_stress"));

    // 3. Waveguide Modes with prestress = false -> warns; with prestress = true -> NO warning
    let mut p_wg = with_res_stress(Problem::new(Study::Modes { n_modes: 2, f_search: 0.0, wavevector: 100.0 }, 2));
    p_wg.bcs = vec![Bc { labels: vec![1], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } }];
    assert!(has_warning(&solve_waveguide_modes(&mesh, &p_wg).unwrap(), "ignored_residual_stress"));

    let p_wg_on = p_wg.clone().with_prestress(true);
    assert!(!has_warning(&solve_waveguide_modes(&mesh, &p_wg_on).unwrap(), "ignored_residual_stress"));

    // 4. Axisymmetric eigenfrequency -> warns
    let ring = {
        let mut pts = mesh.points.clone();
        for i in 0..mesh.n_points() {
            pts[2 * i] += 1.0e-3;
        }
        SimplexMesh::new(
            2,
            pts,
            mesh.cells.clone(),
            mesh.cell_labels.clone(),
            mesh.facets.clone(),
            mesh.facet_labels.clone(),
        )
    };
    let mut p_ax = with_res_stress(Problem::new(
        Study::AxisymmetricEigenfrequency { n_modes: 2, f_search: 0.0, azimuthal_order: 0 },
        2,
    ));
    p_ax.bcs = vec![Bc { labels: vec![1], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } }];
    assert!(has_warning(&solve_axisymmetric(&ring, &p_ax).unwrap(), "ignored_residual_stress"));

    // 5. Coupled Piezo (prestress = false) -> warns
    let mut p_pz = with_res_stress(Problem::new(Study::Eigenfrequency { n_modes: 2, f_search: 0.0 }, 2));
    p_pz.piezoelectric = PiezoMode::On;
    let mut an = wurtzite_piezo_aniso();
    an.residual_stress = Some(Tensor::Diagonal { x: 250e6, y: 0.0, z: 0.0 });
    p_pz.materials.aniso.insert(1, an);
    p_pz.bcs = vec![
        Bc { labels: vec![1], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } },
        Bc { labels: vec![2], kind: BcKind::Ground },
    ];
    assert!(has_warning(&piezo::solve_piezo(&mesh, &p_pz).unwrap(), "ignored_residual_stress"));

    // 6. PML (prestress = false) -> warns
    let mut p_pml = p_eig.clone();
    p_pml.materials.pml.insert(1, Pml { x: PmlDir::Plus, strength: 0.2, order: 1.0, ..Default::default() });
    assert!(has_warning(&run(&raw, &p_pml, &Progress::new()).unwrap(), "ignored_residual_stress"));
}

#[test]
fn h6_2_uniform_eigenvalue_population_and_lrb_frequency_scalars() {
    let mesh = common::rect(0.4, 0.1, 6, 2);
    let raw = Mesh::from_solver_mesh(&mesh).unwrap();

    let mut base = Problem::new(Study::Eigenfrequency { n_modes: 2, f_search: 0.0 }, 2);
    base.materials.set(1, "E", 200e9);
    base.materials.set(1, "nu", 0.3);
    base.materials.set(1, "rho", 7850.0);
    base.bcs = vec![Bc { labels: vec![1], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } }];

    // 1. Real solid
    let r_real = run(&raw, &base, &Progress::new()).unwrap();
    for s in &r_real.solutions {
        assert_eq!(s.eigenvalue, Some([s.value.unwrap(), 0.0]));
    }

    // 2. Damped solid (structural loss)
    let mut p_damped = base.clone();
    p_damped.materials.set(1, "eta_s", 0.02);
    let r_damped = run(&raw, &p_damped, &Progress::new()).unwrap();
    for s in &r_damped.solutions {
        let ev = s.eigenvalue.expect("damped solid eigenvalue");
        assert!((ev[0] - s.value.unwrap()).abs() < 1e-12);
        assert!(ev[1] > 0.0);
    }

    // 3. Floquet (real phase=0 and complex phase=0.7)
    for phase in [0.0, 0.7] {
        let mut p_fl = base.clone();
        p_fl.bcs = vec![Bc { labels: vec![2], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } }];
        p_fl.periodic = vec![Periodic { source: vec![1], dest: vec![4], phase }];
        let r_fl = run(&raw, &p_fl, &Progress::new()).unwrap();
        for s in &r_fl.solutions {
            assert_eq!(s.eigenvalue, Some([s.value.unwrap(), 0.0]));
        }
    }

    // 4. PML (stage and run)
    let mut p_pml = base.clone();
    p_pml.materials.pml.insert(1, Pml { x: PmlDir::Plus, strength: 0.2, order: 1.0, ..Default::default() });
    let asm_pml = pml::assemble_solid_pml(&mesh, &p_pml).unwrap();
    let sol_pml = pml::solve_pml_modes(&asm_pml).unwrap();
    let r_pml = pml::pml_fields(&mesh, &asm_pml, &sol_pml).unwrap();
    for s in &r_pml.solutions {
        let ev = s.eigenvalue.expect("pml eigenvalue");
        assert!((ev[0] - s.value.unwrap()).abs() < 1e-12);
        assert!(ev[1] > 0.0);
    }

    // 5. Piezo (lossless and lossy)
    let mut p_pz = base.clone();
    p_pz.piezoelectric = PiezoMode::On;
    p_pz.materials.aniso.insert(1, wurtzite_piezo_aniso());
    p_pz.bcs.push(Bc { labels: vec![2], kind: BcKind::Ground });
    let r_pz = piezo::solve_piezo(&mesh, &p_pz).unwrap();
    for s in &r_pz.solutions {
        assert_eq!(s.eigenvalue, Some([s.value.unwrap(), 0.0]));
    }
    let mut p_pz_loss = p_pz.clone();
    p_pz_loss.materials.set(1, "eta_s", 0.03);
    let r_pz_loss = piezo::solve_piezo(&mesh, &p_pz_loss).unwrap();
    for s in &r_pz_loss.solutions {
        let ev = s.eigenvalue.expect("lossy piezo eigenvalue");
        assert!((ev[0] - s.value.unwrap()).abs() < 1e-12);
        assert!(ev[1] > 0.0);
    }

    // 6. LRB stage (`lrb::lrb_fields`) -> `eigenvalue` + `f re` / `f im` scalars
    let mut p_lrb = base.clone();
    p_lrb.study = Study::Eigenfrequency { n_modes: 2, f_search: 2.5e3 };
    p_lrb.bcs.push(Bc { labels: vec![4], kind: BcKind::LowReflecting });
    let st = solid::setup(&mesh, &p_lrb).unwrap();
    let (k, m) = assemble_km_2d(&mesh, &p_lrb, &st, 7850.0);
    let rho_cells = vec![7850.0; mesh.n_cells()];
    let asm_lrb = lrb::assemble_lrb(&mesh, &p_lrb, &st, &k, &m, &rho_cells, &[4], 2, 2.5e3).unwrap();
    let sol_lrb = lrb::solve_lrb_modes(&asm_lrb).unwrap();
    let r_lrb = lrb::lrb_fields(&mesh, &asm_lrb, &sol_lrb).unwrap();
    assert_eq!(r_lrb.solutions.len(), 2);
    for (idx, s) in r_lrb.solutions.iter().enumerate() {
        let ev = s.eigenvalue.expect("lrb eigenvalue");
        let f_re = r_lrb.scalar(&format!("f re {}", idx + 1)).expect("lrb f re scalar");
        let f_im = r_lrb.scalar(&format!("f im {}", idx + 1)).expect("lrb f im scalar");
        assert!((ev[0] - f_re).abs() < 1e-12);
        assert!((ev[1] - f_im).abs() < 1e-12);
        assert!(f_im > 0.0);
    }
}

#[test]
fn h2_2_small_dof_dense_fallback_succeeds_for_piezo_and_floquet() {
    // 1x1 P1 rectangle: 4 vertices total -> with periodic x (left=right) and bottom fixed, only 1 free node (nred = 2)!
    // Requesting n_modes = 2 (n_modes == nred, so n_modes + 1 >= nred!) exercises the small-DOF dense fallback.
    let tiny = common::rect(1.0e-3, 1.0e-3, 1, 1);

    for phase in [0.0, 0.9] {
        let mut p_fl = Problem::new(Study::Eigenfrequency { n_modes: 2, f_search: 0.0 }, 1);
        p_fl.materials.set(1, "E", 150e9);
        p_fl.materials.set(1, "nu", 0.25);
        p_fl.materials.set(1, "rho", 2500.0);
        p_fl.bcs = vec![Bc { labels: vec![2], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } }];
        p_fl.periodic = vec![Periodic { source: vec![1], dest: vec![4], phase }];
        let st = solid::setup(&tiny, &p_fl).unwrap();
        let (k, m) = assemble_km_2d(&tiny, &p_fl, &st, 2500.0);
        let asm = floquet::assemble_floquet(&tiny, &p_fl, &st, &k, &m, 2, 0.0).unwrap();
        assert_eq!(asm.nred, 2);
        let r = solve_solid(&tiny, &p_fl).unwrap();
        assert_eq!(r.solutions.len(), 2);
        assert!(r.solutions.iter().all(|s| s.value.unwrap() > 0.0));
    }

    // Tiny coupled piezo: 1x1 P1 rectangle with bottom clamped & grounded -> 2 free top nodes -> n_u = 4!
    // Request n_modes = 4 (n_modes == n_u!) across real lossless, lossy complex, and viscous QEP Schur paths.
    let mut p_pz = Problem::new(Study::Eigenfrequency { n_modes: 4, f_search: 0.0 }, 1);
    p_pz.piezoelectric = PiezoMode::On;
    p_pz.materials.set(1, "E", 300e9);
    p_pz.materials.set(1, "nu", 0.24);
    p_pz.materials.set(1, "rho", 3260.0);
    p_pz.materials.aniso.insert(1, wurtzite_piezo_aniso());
    p_pz.bcs = vec![
        Bc { labels: vec![2], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } },
        Bc { labels: vec![2], kind: BcKind::Ground },
    ];

    let r_pz_real = piezo::solve_piezo(&tiny, &p_pz).unwrap();
    assert_eq!(r_pz_real.solutions.len(), 4);
    assert!(r_pz_real.solutions.iter().all(|s| s.value.unwrap() > 0.0));

    let mut p_pz_loss = p_pz.clone();
    p_pz_loss.materials.set(1, "eta_s", 0.02);
    let r_pz_loss = piezo::solve_piezo(&tiny, &p_pz_loss).unwrap();
    assert_eq!(r_pz_loss.solutions.len(), 4);
    assert!(r_pz_loss.solutions.iter().all(|s| s.eigenvalue.unwrap()[1] > 0.0));

    let mut p_pz_qep = p_pz.clone();
    p_pz_qep.study = Study::Eigenfrequency { n_modes: 4, f_search: 1.0e6 };
    p_pz_qep.materials.set(1, "eta", 1.0e-2);
    let r_pz_qep = piezo::solve_piezo(&tiny, &p_pz_qep).unwrap();
    assert_eq!(r_pz_qep.solutions.len(), 4);
    assert!(r_pz_qep.solutions.iter().all(|s| s.eigenvalue.unwrap()[1] > 0.0));
}
