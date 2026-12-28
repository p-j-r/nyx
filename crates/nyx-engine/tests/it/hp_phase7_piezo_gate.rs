// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 7.5 arbitrary-order (`p = 3..=8`) 3D coupled piezoelectric `sms` (`static` &
//! `eigenfrequency`) end-to-end gate tests.

use femcore::material::{coupled::EPSILON_0, Anisotropy, Stiffness, Tensor};
use femcore::mesh::cells::{CellMesh, CellType};
use femcore::progress::Progress;
use femcore::props::{Periodic, Pml, PmlDir};
use nyx_engine::Engine;
use nyx_physics::{HpFieldSpace, HpModalData, Mesh, PreparedMesh};
use nyx_sms::problem::{Bc, BcKind, PiezoMode, Problem, Study};
use nyx_sms::run_prepared;
use serde_json::{json, Value};
use std::f64::consts::PI;

const ALN_C11: f64 = 410.0e9;
const ALN_C12: f64 = 149.0e9;
const ALN_C13: f64 = 99.0e9;
const ALN_C33: f64 = 389.0e9;
const ALN_C44: f64 = 125.0e9;
const ALN_E31: f64 = -0.58;
const ALN_E33: f64 = 1.55;
const ALN_E15: f64 = -0.48;
const ALN_EPS11_R: f64 = 9.0;
const ALN_EPS33_R: f64 = 10.7;
const ALN_RHO: f64 = 3260.0;

fn call(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("command `{name}` failed: {err}"))
}

fn aln_aniso(euler_deg: [f64; 3]) -> Anisotropy {
    Anisotropy {
        stiffness: Some(Stiffness::Hexagonal { c11: ALN_C11, c12: ALN_C12, c13: ALN_C13, c33: ALN_C33, c44: ALN_C44 }),
        permittivity: Some(Tensor::Diagonal { x: ALN_EPS11_R, y: ALN_EPS11_R, z: ALN_EPS33_R }),
        piezo_e: Some([
            [0.0, 0.0, 0.0, 0.0, ALN_E15, 0.0],
            [0.0, 0.0, 0.0, ALN_E15, 0.0, 0.0],
            [ALN_E31, ALN_E31, ALN_E33, 0.0, 0.0, 0.0],
        ]),
        euler_deg,
        ..Default::default()
    }
}

fn aln_toml() -> String {
    format!(
        "format = 2\nname = \"gate_aln\"\nkind = \"dielectric\"\npoint_group = \"6mm\"\ndensity = \"{ALN_RHO} kg/m^3\"\nsource = \"gate\"\n\
         [elastic]\nclass = \"hexagonal\"\nunit = \"Pa\"\nc11 = {ALN_C11}\nc12 = {ALN_C12}\nc13 = {ALN_C13}\nc33 = {ALN_C33}\nc44 = {ALN_C44}\nsource = \"gate\"\n\
         [dielectric]\neps_clamped = {{ perp = {ALN_EPS11_R}, par = {ALN_EPS33_R} }}\nsource = \"gate\"\n\
         [piezoelectric]\nform = \"stress_charge\"\nunit = \"C/m^2\"\ne31 = {ALN_E31}\ne33 = {ALN_E33}\ne15 = {ALN_E15}\nsource = \"gate\"\n"
    )
}

/// Builds a conforming `nx x ny x nz` hex box `[0, lx] x [0, ly] x [0, lz]` with face labels
/// `1: -x, 2: +x, 3: -y, 4: +y, 5: -z, 6: +z`.
fn hex_box_mesh(nx: usize, ny: usize, nz: usize, lx: f64, ly: f64, lz: f64) -> Mesh {
    let mut cm = CellMesh::<3>::new();
    let idx = |i: usize, j: usize, k: usize| -> u32 { ((k * (ny + 1) + j) * (nx + 1) + i) as u32 };
    for k in 0..=nz {
        for j in 0..=ny {
            for i in 0..=nx {
                cm.points.push([lx * (i as f64 / nx as f64), ly * (j as f64 / ny as f64), lz * (k as f64 / nz as f64)]);
            }
        }
    }
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                cm.push_cell(
                    CellType::Hex,
                    &[
                        idx(i, j, k),
                        idx(i + 1, j, k),
                        idx(i + 1, j + 1, k),
                        idx(i, j + 1, k),
                        idx(i, j, k + 1),
                        idx(i + 1, j, k + 1),
                        idx(i + 1, j + 1, k + 1),
                        idx(i, j + 1, k + 1),
                    ],
                    1,
                );
            }
        }
    }
    for k in 0..nz {
        for j in 0..ny {
            cm.push_facet(&[idx(0, j, k), idx(0, j, k + 1), idx(0, j + 1, k + 1), idx(0, j + 1, k)], 1);
            cm.push_facet(&[idx(nx, j, k), idx(nx, j + 1, k), idx(nx, j + 1, k + 1), idx(nx, j, k + 1)], 2);
        }
    }
    for k in 0..nz {
        for i in 0..nx {
            cm.push_facet(&[idx(i, 0, k), idx(i + 1, 0, k), idx(i + 1, 0, k + 1), idx(i, 0, k + 1)], 3);
            cm.push_facet(&[idx(i, ny, k), idx(i, ny, k + 1), idx(i + 1, ny, k + 1), idx(i + 1, ny, k)], 4);
        }
    }
    for j in 0..ny {
        for i in 0..nx {
            cm.push_facet(&[idx(i, j, 0), idx(i, j + 1, 0), idx(i + 1, j + 1, 0), idx(i + 1, j, 0)], 5);
            cm.push_facet(&[idx(i, j, nz), idx(i + 1, j, nz), idx(i + 1, j + 1, nz), idx(i, j + 1, nz)], 6);
        }
    }
    Mesh::D3(cm)
}

fn exact_aln_baw_fs_fp_kt2(lz: f64) -> (f64, f64, f64) {
    let eps33_s = ALN_EPS33_R * EPSILON_0;
    let c33_d = ALN_C33 + ALN_E33 * ALN_E33 / eps33_s;
    let kt2 = ALN_E33 * ALN_E33 / (c33_d * eps33_s);
    let fp = (c33_d / ALN_RHO).sqrt() / (2.0 * lz);
    let mut fs = fp * 0.96;
    for _ in 0..40 {
        let phi = 0.5 * PI * (fs / fp);
        let t = phi.tan();
        let f = phi / t - kt2;
        let df = (t - phi / phi.cos().powi(2)) / (t * t);
        fs -= (f / df) * (2.0 * fp / PI);
    }
    (fs, fp, kt2)
}

#[test]
fn aln_thickness_extensional_resonator_p3_p4_exact() {
    let (lx, ly, lz) = (0.2e-6, 0.2e-6, 1.0e-6);
    let (fs_ex, fp_ex, kt2_ex) = exact_aln_baw_fs_fp_kt2(lz);
    let mesh = hex_box_mesh(1, 1, 4, lx, ly, lz);
    let prep = PreparedMesh::from_mesh(mesh);
    let mixed = prep.check_and_mixed().unwrap();

    for (order, freq_tol, kt2_tol) in [(3usize, 1e-5, 1e-4), (4usize, 1e-7, 1e-6)] {
        let base_bcs = vec![
            Bc { labels: vec![1, 2], kind: BcKind::Fixed { fixed: [true, false, false], values: [0.0; 3] } },
            Bc { labels: vec![3, 4], kind: BcKind::Fixed { fixed: [false, true, false], values: [0.0; 3] } },
            Bc { labels: vec![5], kind: BcKind::Ground },
        ];
        let mut p_oc = Problem::new(Study::Eigenfrequency { n_modes: 1, f_search: fp_ex * 0.99 }, order);
        p_oc.materials.aniso.insert(1, aln_aniso([0.0; 3]));
        p_oc.materials.set(1, "rho", ALN_RHO);
        p_oc.bcs = base_bcs.clone();
        p_oc.bcs.push(Bc { labels: vec![6], kind: BcKind::FloatingPotential { charge: 0.0 } });
        let r_oc = run_prepared(&prep, &p_oc, &Progress::new()).unwrap();
        let fp = r_oc.solutions[0].value.unwrap();

        let mut p_sc = p_oc;
        p_sc.study = Study::Eigenfrequency { n_modes: 1, f_search: fs_ex * 0.99 };
        p_sc.bcs.pop();
        p_sc.bcs.push(Bc { labels: vec![6], kind: BcKind::Ground });
        let r_sc = run_prepared(&prep, &p_sc, &Progress::new()).unwrap();
        let fs = r_sc.solutions[0].value.unwrap();

        let phi = 0.5 * PI * (fs / fp);
        let kt2 = phi / phi.tan();
        let err_fp = (fp - fp_ex).abs() / fp_ex;
        let err_fs = (fs - fs_ex).abs() / fs_ex;
        let err_kt2 = (kt2 - kt2_ex).abs() / kt2_ex;
        eprintln!(
            "aln_baw p={order}: fs={fs:.6e} (err={err_fs:.3e}), fp={fp:.6e} (err={err_fp:.3e}), kt2={kt2:.6} (err={err_kt2:.3e})"
        );
        assert!(err_fp < freq_tol, "p={order} fp err={err_fp:e} >= {freq_tol:e}");
        assert!(err_fs < freq_tol, "p={order} fs err={err_fs:e} >= {freq_tol:e}");
        assert!(err_kt2 < kt2_tol, "p={order} kt2 err={err_kt2:e} >= {kt2_tol:e}");

        // Verify HpModalData and P2-sampled fields.
        let hp = HpModalData::of(&r_oc).expect("hp_modes payload");
        assert_eq!(hp.space, HpFieldSpace::H1);
        assert_eq!(hp.order, order as u8);
        assert_eq!(hp.n_comp, 4);
        let dm = hp.reconstruct_dof_map(&mixed);
        assert_eq!(hp.solutions[0].re.len(), 4 * dm.n_dofs);
        assert_eq!(hp.solutions[0].names, vec!["ux", "uy", "uz", "phi"]);
        for f in &r_oc.solutions[0].fields {
            assert_eq!(f.sample_order, Some(2));
        }
        let share_sum =
            r_oc.scalar("mechanical energy share 1").unwrap() + r_oc.scalar("electrical energy share 1").unwrap();
        assert!((share_sum - 1.0).abs() < 1e-12);
        assert!(r_oc.scalar("electrical energy share 1").unwrap() > 0.01);
        assert!(r_oc.scalar("z share 1").unwrap() > 0.999);
    }

    // End-to-end Engine path check for p = 4 static converse piezoelectric actuator.
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "aln_piezo_p4", "dim": 3 }));
    call(&mut e, "add_box", json!({ "name": "slab", "min": [0.0, 0.0, 0.0], "max": [lx, ly, lz] }));
    call(&mut e, "add_overlay", json!({ "regions": [{ "name": "aln", "input": "slab" }] }));
    call(&mut e, "set_mesh", json!({ "h": 0.5e-6 }));
    call(&mut e, "add_material", json!({ "name": "gate_aln", "toml": aln_toml() }));
    call(&mut e, "add_physics", json!({ "physics": "sms", "study": "static", "order": 4 }));
    call(&mut e, "set_material", json!({ "physics": "sms", "region": "aln", "material": "gate_aln" }));
    for sel in ["outer & plane(x = 0)", &format!("outer & plane(x = {lx:e})")] {
        call(&mut e, "add_condition", json!({ "physics": "sms", "on": sel, "kind": "fixed", "params": { "ux": 0.0 } }));
    }
    for sel in ["outer & plane(y = 0)", &format!("outer & plane(y = {ly:e})")] {
        call(&mut e, "add_condition", json!({ "physics": "sms", "on": sel, "kind": "fixed", "params": { "uy": 0.0 } }));
    }
    call(
        &mut e,
        "add_condition",
        json!({ "physics": "sms", "on": "outer & plane(z = 0)", "kind": "fixed", "params": { "uz": 0.0 } }),
    );
    call(&mut e, "add_condition", json!({ "physics": "sms", "on": "outer & plane(z = 0)", "kind": "ground" }));
    call(
        &mut e,
        "add_condition",
        json!({
            "physics": "sms",
            "on": format!("outer & plane(z = {lz:e})"),
            "kind": "potential",
            "params": { "value": 3.0 }
        }),
    );
    call(&mut e, "mesh_build", json!({}));
    call(&mut e, "solve_run", json!({}));
    let (res, _) = e.result("sms").expect("engine p=4 piezo static result");
    assert_eq!(res.order, 4);
    let uz_ex = ALN_E33 * 3.0 / ALN_C33;
    let e_ex = 3.0 / lz;
    assert!((res.scalar("max |u| (m)").unwrap() - uz_ex).abs() / uz_ex < 1e-10);
    assert!((res.scalar("max |E| (V/m)").unwrap() - e_ex).abs() / e_ex < 1e-10);
    assert!(res.scalar("min phi (V)").unwrap().abs() < 1e-12);
    assert!((res.scalar("max phi (V)").unwrap() - 3.0).abs() / 3.0 < 1e-12);
    assert!(res.scalar("max von Mises (Pa)").unwrap() > 0.0);
    let sig_zz = res.solutions[0].fields.iter().find(|f| f.name == "szz").unwrap();
    let max_sig_zz = sig_zz.values.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    assert!(max_sig_zz < 1e-3, "stress-free top actuator should have sigma_zz ~ 0, got {max_sig_zz:e}");
}

#[test]
fn static_converse_and_surface_charge_actuator_p3_p4_exact() {
    let (lx, ly, lz) = (1.0e-6, 0.8e-6, 2.0e-6);
    let area = lx * ly;
    let eps33_s = ALN_EPS33_R * EPSILON_0;
    let eps33_free = eps33_s + ALN_E33 * ALN_E33 / ALN_C33;
    let v_app = 4.0;
    let mesh = hex_box_mesh(1, 1, 2, lx, ly, lz);
    let prep = PreparedMesh::from_mesh(mesh);

    for order in [3usize, 4] {
        // Converse (voltage-driven)
        let mut p = Problem::new(Study::Static, order);
        p.piezoelectric = PiezoMode::On;
        p.materials.aniso.insert(1, aln_aniso([0.0; 3]));
        p.bcs = vec![
            Bc { labels: vec![1, 2], kind: BcKind::Fixed { fixed: [true, false, false], values: [0.0; 3] } },
            Bc { labels: vec![3, 4], kind: BcKind::Fixed { fixed: [false, true, false], values: [0.0; 3] } },
            Bc { labels: vec![5], kind: BcKind::Fixed { fixed: [false, false, true], values: [0.0; 3] } },
            Bc { labels: vec![5], kind: BcKind::Ground },
            Bc { labels: vec![6], kind: BcKind::Potential(v_app) },
        ];
        let r = run_prepared(&prep, &p, &Progress::new()).unwrap();
        let uz_ex = ALN_E33 * v_app / ALN_C33;
        let e_ex = v_app / lz;
        let cap_ex = area * eps33_free / lz;
        assert!((r.scalar("max |u| (m)").unwrap() - uz_ex).abs() / uz_ex < 1e-10);
        assert!((r.scalar("max |E| (V/m)").unwrap() - e_ex).abs() / e_ex < 1e-10);
        assert!((r.scalar("min phi (V)").unwrap()).abs() < 1e-12);
        assert!((r.scalar("max phi (V)").unwrap() - v_app).abs() / v_app < 1e-12);
        assert!((r.scalar("capacitance (F)").unwrap() - cap_ex).abs() / cap_ex < 1e-10);

        // Direct (surface-charge-driven) matching the exact same state: sigma_s = eps33_free * V / L.
        let sigma_s = eps33_free * v_app / lz;
        let mut p_sc = p.clone();
        p_sc.bcs.pop();
        p_sc.bcs.push(Bc { labels: vec![6], kind: BcKind::SurfaceCharge(sigma_s) });
        let r_sc = run_prepared(&prep, &p_sc, &Progress::new()).unwrap();
        assert!((r_sc.scalar("max phi (V)").unwrap() - v_app).abs() / v_app < 1e-10);
        assert!((r_sc.scalar("max |u| (m)").unwrap() - uz_ex).abs() / uz_ex < 1e-10);
        assert!((r_sc.scalar("max |E| (V/m)").unwrap() - e_ex).abs() / e_ex < 1e-10);
    }
}

#[test]
fn rotated_anisotropic_flexural_resonator_parity_and_unsupported_rejections() {
    let (lx, ly, lz) = (2.0e-6, 0.8e-6, 0.6e-6);
    let mesh = hex_box_mesh(3, 1, 1, lx, ly, lz);
    let prep = PreparedMesh::from_mesh(mesh);

    // Free-free rotated anisotropic piezoelectric flexural resonator: compare coarse p = 3, 4 (3x1x1)
    // against 2x-refined p = 2 (6x2x2, avoiding Hex20 1-cell-thick bending shear locking).
    let fine_mesh = hex_box_mesh(6, 2, 2, lx, ly, lz);
    let fine_prep = PreparedMesh::from_mesh(fine_mesh);
    let make_rot = |order: usize| {
        let mut p = Problem::new(Study::Eigenfrequency { n_modes: 3, f_search: 1.5e9 }, order);
        p.materials.aniso.insert(1, aln_aniso([25.0, 35.0, 15.0]));
        p.materials.set(1, "rho", ALN_RHO);
        p.bcs = vec![
            Bc { labels: vec![5], kind: BcKind::Ground },
            Bc { labels: vec![6], kind: BcKind::FloatingPotential { charge: 0.0 } },
        ];
        p
    };

    let r2 = run_prepared(&fine_prep, &make_rot(2), &Progress::new()).unwrap();
    let r3 = run_prepared(&prep, &make_rot(3), &Progress::new()).unwrap();
    let r4 = run_prepared(&prep, &make_rot(4), &Progress::new()).unwrap();
    let r5 = run_prepared(&prep, &make_rot(5), &Progress::new()).unwrap();
    let r3_fine = run_prepared(&fine_prep, &make_rot(3), &Progress::new()).unwrap();
    for j in 0..3 {
        let f2 = r2.solutions[j].value.unwrap();
        let f3 = r3.solutions[j].value.unwrap();
        let f4 = r4.solutions[j].value.unwrap();
        let f5 = r5.solutions[j].value.unwrap();
        let f3f = r3_fine.solutions[j].value.unwrap();
        let rel34 = (f3 - f4).abs() / f4;
        let rel45 = (f4 - f5).abs() / f5;
        let rel24 = (f2 - f4).abs() / f4;
        eprintln!(
            "rot_flex mode {}: f2_fine={f2:.8e}, f3={f3:.8e}, f4={f4:.8e}, f5={f5:.8e}, f3_fine={f3f:.8e}, rel34={rel34:.3e}, rel45={rel45:.3e}, rel24={rel24:.3e}",
            j + 1
        );
    }
    // Check mode 1..3 monotonic convergence and tight parity across orders.
    for j in 0..3 {
        let f2 = r2.solutions[j].value.unwrap();
        let f3 = r3.solutions[j].value.unwrap();
        let f4 = r4.solutions[j].value.unwrap();
        let f5 = r5.solutions[j].value.unwrap();
        let f3f = r3_fine.solutions[j].value.unwrap();
        assert!(f5 <= f4 * (1.0 + 1e-9), "mode {} f5 > f4", j + 1);
        assert!(f4 <= f3 * (1.0 + 1e-9), "mode {} f4 > f3", j + 1);
        assert!(f3f <= f2 * (1.0 + 1e-9), "mode {} f3_fine > f2_fine", j + 1);
        assert!((f4 - f5).abs() / f5 < 1e-3, "mode {} p4 vs p5 rel={:e}", j + 1, (f4 - f5).abs() / f5);
        assert!((f3f - f5).abs() / f5 < 1e-3, "mode {} p3_fine vs p5 rel={:e}", j + 1, (f3f - f5).abs() / f5);
        assert!((f2 - f4).abs() / f4 < 1e-2, "mode {} p2_fine vs p4 rel={:e}", j + 1, (f2 - f4).abs() / f4);
    }

    // Unsupported high-order piezo requests must return Error::Unsupported.
    let assert_unsup = |label: &str, err: nyx_physics::Error| {
        assert_eq!(err.code(), "unsupported", "{label}: expected unsupported, got ({}) {err}", err.code());
    };

    let mut p_ord9 = make_rot(9);
    p_ord9.order = 9;
    assert_unsup("order 9 piezo", run_prepared(&prep, &p_ord9, &Progress::new()).unwrap_err());

    let mut p_pml = make_rot(4);
    p_pml.materials.pml.insert(1, Pml::auto_cartesian(PmlDir::Plus, PmlDir::Off, PmlDir::Off));
    assert_unsup("pml piezo p=4", run_prepared(&prep, &p_pml, &Progress::new()).unwrap_err());

    let mut p_pre = make_rot(4);
    p_pre.prestress = true;
    assert_unsup("prestress piezo p=4", run_prepared(&prep, &p_pre, &Progress::new()).unwrap_err());

    let mut p_loss = make_rot(4);
    p_loss.materials.set(1, "tan_delta", 1e-3);
    assert_unsup("tan_delta piezo p=4", run_prepared(&prep, &p_loss, &Progress::new()).unwrap_err());

    let mut p_phase = make_rot(4);
    p_phase.periodic = vec![Periodic { source: vec![1], dest: vec![2], phase: 0.5 }];
    assert_unsup("nonzero phase piezo p=4", run_prepared(&prep, &p_phase, &Progress::new()).unwrap_err());

    let mut p_drv = make_rot(4);
    p_drv.study = Study::Driven {
        f_min: 1.0e9,
        f_max: 2.0e9,
        n_points: 2,
        freqs_hz: Some(vec![1.0e9, 2.0e9]),
        prom_tol: None,
        max_hdm_solves: 4,
        strict_prom_tol: false,
        seed_freqs_hz: Vec::new(),
        solver: "auto".into(),
        blr_tol: 1e-6,
        sweep_mode: "auto".into(),
        aaa_tol: 1e-3,
    };
    assert_unsup("driven piezo p=4", run_prepared(&prep, &p_drv, &Progress::new()).unwrap_err());
}
