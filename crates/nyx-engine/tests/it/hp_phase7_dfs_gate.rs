// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 7.2 arbitrary-order (`p = 3..=8`) 3D heat & electrostatics (`dfs`) gate tests.

use femcore::hp::assemble::assemble_h1_scalar_mass;
use femcore::hp::dofmap::HpDofMap;
use femcore::hp::h1::eval_h1_into;
use femcore::hp::quad::hp_quad_rule;
use femcore::hp::{CellOrders, HpSpace};
use femcore::linalg::driver::DirectSolver;
use femcore::mesh::cells::{CellMesh, CellType};
use femcore::progress::Progress;
use nyx_dfs::problem::{Bc, BcKind, Problem, Study};
use nyx_dfs::{run_prepared, Dfs, EPS0};
use nyx_engine::Engine;
use nyx_physics::{CapacitanceMatrixData, Error, HpFieldSpace, HpModalData, Mesh, Physics, PreparedMesh, ProblemSpec};
use serde_json::{json, Value};
use std::f64::consts::PI;

fn call(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("command `{name}` failed: {err}"))
}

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

#[test]
fn curved_spherical_capacitor_p4_p6_vs_p2() {
    let r_a = 0.01_f64;
    let r_b = 0.025_f64;
    let eps_r = 3.9_f64;
    let c_exact = 0.125 * 4.0 * PI * EPS0 * eps_r * r_a * r_b / (r_b - r_a);

    let solve_order = |order: u8, h: f64| -> (f64, nyx_physics::SolveResult) {
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "title": format!("sph_cap_p{order}"), "dim": 3 }));
        call(&mut e, "add_box", json!({ "name": "oct_box", "min": [0.0, 0.0, 0.0], "max": [0.03, 0.03, 0.03] }));
        call(&mut e, "add_sphere", json!({ "name": "outer_sph", "center": [0.0, 0.0, 0.0], "r": r_b }));
        call(&mut e, "add_sphere", json!({ "name": "inner_sph", "center": [0.0, 0.0, 0.0], "r": r_a }));
        call(&mut e, "add_difference", json!({ "name": "shell", "a": "outer_sph", "b": ["inner_sph"] }));
        call(&mut e, "add_intersect", json!({ "name": "shell_oct", "ids": ["shell", "oct_box"] }));
        call(&mut e, "add_overlay", json!({ "regions": [{ "name": "diel", "input": "shell_oct" }] }));
        call(&mut e, "set_mesh", json!({ "h": h, "curved": true }));
        call(&mut e, "add_physics", json!({ "physics": "dfs", "study": "electrostatic", "order": order }));
        call(&mut e, "set_material", json!({ "physics": "dfs", "region": "diel", "material": { "eps_r": eps_r } }));
        call(
            &mut e,
            "add_condition",
            json!({
                "physics": "dfs",
                "on": "outer & kind(sphere) & in_box([0, 0, 0], [0.015, 0.015, 0.015], within)",
                "kind": "terminal",
                "params": { "name": "inner" }
            }),
        );
        call(
            &mut e,
            "add_condition",
            json!({
                "physics": "dfs",
                "on": "outer & kind(sphere) & !in_box([0, 0, 0], [0.015, 0.015, 0.015], within)",
                "kind": "ground",
                "params": {}
            }),
        );
        let built = call(&mut e, "mesh_build", json!({}));
        assert!(
            built["mesh"]["report"]["curved"]["cells"].as_u64().unwrap_or(0) > 0,
            "expected curved cells for p={order}: {built}"
        );
        if order >= 3 {
            assert_eq!(built["mesh"]["report"]["curved"]["geom_order"], json!(order), "{built}");
        }
        call(&mut e, "solve_run", json!({}));
        let res = e.result("dfs").expect("dfs result").0.clone();
        let cap = CapacitanceMatrixData::of(&res).expect("capacitance matrix");
        (cap.maxwell_matrix_f[0][0], (*res).clone())
    };

    let (c2, _) = solve_order(2, 0.008);
    let (c4, r4) = solve_order(4, 0.008);
    let (c6, r6) = solve_order(6, 0.008);
    let err2 = (c2 - c_exact).abs() / c_exact;
    let err4 = (c4 - c_exact).abs() / c_exact;
    let err6 = (c6 - c_exact).abs() / c_exact;
    eprintln!(
        "spherical_cap (h=0.008): exact={c_exact:.12e} F | p=2 err={err2:.3e} | p=4 err={err4:.3e} | p=6 err={err6:.3e}"
    );
    // At h=0.008 (coarse octant shell), p=4 is already ~3.5e-5 (355x better than p=2) and p=6 is ~1.0e-7 (< 1e-5).
    assert!(err4 < 5e-5, "p=4 relative capacitance error too high: {err4:.3e} (c4={c4:.12e} vs {c_exact:.12e})");
    assert!(err6 < 1e-5, "p=6 relative capacitance error too high: {err6:.3e} (c6={c6:.12e} vs {c_exact:.12e})");
    assert!(
        err4 < err2 * 0.01 && err6 < err4 * 0.01,
        "expected rapid p-convergence: err2={err2:.3e}, err4={err4:.3e}, err6={err6:.3e}"
    );

    for (order, res, c_val) in [(4u8, &r4, c4), (6u8, &r6, c6)] {
        let hp = HpModalData::of(res).expect("hp_modes attached");
        assert_eq!(hp.space, HpFieldSpace::H1);
        assert_eq!(hp.order, order);
        let q_in = res.scalar("Q inner (C)").unwrap();
        assert!((q_in - c_val).abs() / c_val < 1e-12, "p={order}: Q_inner={q_in:.12e} vs C={c_val:.12e}");
        for f in &res.solutions[0].fields {
            assert_eq!(f.sample_order, Some(2), "p={order} field {} missing sample_order=2", f.name);
        }
    }
}

#[test]
fn heat_stationary_3d_mms_p3_p4_p5() {
    let mesh = hex_box_mesh(2, 2, 2, 1.0, 1.0, 1.0);
    let prepared = PreparedMesh::from_mesh(mesh);
    let mixed = prepared.check_and_mixed().unwrap();
    let progress = Progress::new();

    let k_val = 2.0_f64;
    let w_b = 5.0_f64;
    let t_base = 300.0_f64;
    let t_exact = |x: [f64; 3]| -> f64 { t_base + (PI * x[0]).sin() * (PI * x[1]).sin() * (PI * x[2]).sin() };
    let q_exact = |x: [f64; 3]| -> f64 {
        (3.0 * PI * PI * k_val + w_b) * (PI * x[0]).sin() * (PI * x[1]).sin() * (PI * x[2]).sin()
    };

    let mut errs = Vec::new();
    for order in [3u8, 4u8, 5u8, 6u8] {
        let dm = HpDofMap::uniform(&mixed, HpSpace::H1, order);
        let ord = CellOrders::uniform(order);
        let nc = mixed.n_cells();
        let m1 = assemble_h1_scalar_mass(&mixed, &dm, &vec![1.0; nc]);
        let mut b_q = vec![0.0; dm.n_dofs];
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        let mut vals = Vec::new();
        let mut grads = Vec::new();
        let rule = hp_quad_rule(CellType::Hex, 2 * order as usize + 6);
        for c in 0..nc {
            let iso = femcore::fem_mixed::IsoparametricCell::from_mesh(&mixed, c);
            let orient = dm.cell_orientation(c);
            let dofs = dm.cell_dofs(c);
            vals.resize(dofs.len(), 0.0);
            grads.resize(dofs.len(), [0.0; 3]);
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                eval_h1_into(CellType::Hex, &ord, orient, *xi, &mut vals, &mut grads);
                let wq_val = wq * jac.det.abs() * q_exact(jac.x);
                for (a, &gd) in dofs.iter().enumerate() {
                    b_q[gd] += wq_val * vals[a];
                }
            }
        }
        let m1_solver = DirectSolver::new(&m1, true).unwrap();
        let (q_hp, _) = m1_solver.try_solve_checked(&m1, &b_q).unwrap();

        let mut prob = Problem::new(Study::HeatStationary, order as usize);
        prob.materials.set(1, "k", k_val);
        prob.materials.set(1, "w_b", w_b);
        prob.materials.set(1, "t_blood", t_base);
        prob.bcs.push(Bc { labels: vec![1, 2, 3, 4, 5, 6], kind: BcKind::Temperature(t_base) });
        prob.heat_source = Some(q_hp);

        let res = run_prepared(&prepared, &prob, &progress).expect("hp heat MMS solve");
        let hp = HpModalData::of(&res).expect("hp_modes attached");
        assert_eq!(hp.order, order);
        let t_hp = &hp.solutions[0].re;

        let mut err2 = 0.0_f64;
        let mut ref2 = 0.0_f64;
        for c in 0..nc {
            let iso = femcore::fem_mixed::IsoparametricCell::from_mesh(&mixed, c);
            let orient = dm.cell_orientation(c);
            let dofs = dm.cell_dofs(c);
            vals.resize(dofs.len(), 0.0);
            grads.resize(dofs.len(), [0.0; 3]);
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                eval_h1_into(CellType::Hex, &ord, orient, *xi, &mut vals, &mut grads);
                let th: f64 = dofs.iter().enumerate().map(|(a, &gd)| vals[a] * t_hp[gd]).sum();
                let te = t_exact(jac.x);
                let dw = wq * jac.det.abs();
                err2 += dw * (th - te) * (th - te);
                ref2 += dw * (te - t_base) * (te - t_base);
            }
        }
        errs.push((err2 / ref2).sqrt());
    }
    eprintln!("heat_3d_mms: p=3 {:.3e}, p=4 {:.3e}, p=5 {:.3e}, p=6 {:.3e}", errs[0], errs[1], errs[2], errs[3]);
    assert!(
        errs[0] < 1e-2 && errs[1] < 1e-3 && errs[2] < 5e-5 && errs[3] < 2e-6,
        "expected rapid p-convergence: {errs:?}"
    );
    assert!(
        errs[1] < errs[0] * 0.2 && errs[2] < errs[1] * 0.2 && errs[3] < errs[2] * 0.2,
        "non-spectral decay: {errs:?}"
    );
}

#[test]
fn conduction_3d_block_p3_p4_exact_resistance_and_joule() {
    let (lx, ly, lz) = (0.02_f64, 0.005_f64, 0.004_f64);
    let sigma = 5.8e7_f64;
    let v0 = 0.25_f64;
    let r_exact = lx / (sigma * ly * lz);
    let p_exact = v0 * v0 / r_exact;

    for order in [3u8, 4u8] {
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "title": format!("cond_p{order}"), "dim": 3 }));
        call(&mut e, "add_box", json!({ "name": "bar", "min": [0.0, 0.0, 0.0], "max": [lx, ly, lz] }));
        call(&mut e, "add_overlay", json!({ "regions": [{ "name": "cu", "input": "bar" }] }));
        call(&mut e, "set_mesh", json!({ "h": 0.004 }));
        call(&mut e, "add_physics", json!({ "physics": "dfs", "study": "conduction", "order": order }));
        call(&mut e, "set_material", json!({ "physics": "dfs", "region": "cu", "material": { "sigma": sigma } }));
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "dfs", "on": "outer & plane(x = 0)", "kind": "voltage", "params": { "value": v0 } }),
        );
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "dfs", "on": "outer & plane(x = 0.02)", "kind": "ground", "params": {} }),
        );
        call(&mut e, "mesh_build", json!({}));
        call(&mut e, "solve_run", json!({}));
        let res = e.result("dfs").expect("dfs conduction result").0;
        let p_joule = res.scalar("P_joule (W)").unwrap();
        let rel = (p_joule - p_exact).abs() / p_exact;
        assert!(rel < 1e-12, "p={order}: P_joule={p_joule:.12e} vs exact={p_exact:.12e} (rel={rel:.3e})");
        assert!((res.scalar("V min (V)").unwrap()).abs() < 1e-12);
        assert!((res.scalar("V max (V)").unwrap() - v0).abs() < 1e-12);
        let hp = HpModalData::of(res).expect("hp_modes attached");
        assert_eq!(hp.space, HpFieldSpace::H1);
        assert_eq!(hp.order, order);
    }
}

#[test]
fn unsupported_high_order_dfs_requests_rejected() {
    let mesh_3d = hex_box_mesh(1, 1, 1, 1.0, 1.0, 1.0);
    let mut cm2 = CellMesh::<2>::new();
    cm2.points = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    cm2.push_cell(CellType::Quad, &[0, 1, 2, 3], 1);
    let mesh_2d = Mesh::D2(cm2);
    let dfs = Dfs;

    // 2D order=4
    let spec_2d = ProblemSpec::new("dfs", 4, "electrostatic");
    assert!(matches!(dfs.validate(&spec_2d, &mesh_2d), Err(Error::Unsupported(_))));

    // heat_transient order=4
    let spec_tr = ProblemSpec::new("dfs", 4, "heat_transient");
    assert!(matches!(dfs.validate(&spec_tr, &mesh_3d), Err(Error::Unsupported(_))));

    // planar_bem order=4
    let mut spec_bem = ProblemSpec::new("dfs", 4, "electrostatic");
    spec_bem.study.params = json!({ "formulation": "planar_bem" });
    assert!(matches!(dfs.validate(&spec_bem, &mesh_3d), Err(Error::Unsupported(_))));

    // flux_bounds = "report" order=4
    let mut spec_fb = ProblemSpec::new("dfs", 4, "electrostatic");
    spec_fb.study.params = json!({ "flux_bounds": "report" });
    assert!(matches!(dfs.validate(&spec_fb, &mesh_3d), Err(Error::Unsupported(_))));

    // adapt_passes > 1 order=4
    let mut spec_amr = ProblemSpec::new("dfs", 4, "electrostatic");
    spec_amr.study.params = json!({ "adapt_passes": 2 });
    assert!(matches!(dfs.validate(&spec_amr, &mesh_3d), Err(Error::Unsupported(_))));
}
