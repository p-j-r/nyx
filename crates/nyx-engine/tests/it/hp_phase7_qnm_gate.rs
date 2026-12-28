// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 7.6 arbitrary-order (`p = 3..=8`) 3D dispersive Quasinormal Modes (`ems` `cavity`
//! `dispersive = true`) end-to-end gate tests.

use femcore::linalg::scalar::C64;
use femcore::mesh::cells::{CellMesh, CellType};
use femcore::mesh::mixed::MixedDiscretisation;
use nyx_ems::hp_cavity::check_ems_hp_problem;
use nyx_ems::hp_qnm::solve_dispersive_qnm_hp;
use nyx_ems::{DispersiveQnmConfig, DomainDispersion, Problem, Study};
use nyx_engine::Engine;
use nyx_physics::{HpFieldSpace, HpModalData, Mesh, Scalar, SolveResult};
use serde_json::{json, Value};
use std::f64::consts::PI;

const C0: f64 = 299_792_458.0;

fn c(re: f64, im: f64) -> C64 {
    C64::new(re, im)
}

fn call(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("command `{name}` failed: {err}"))
}

fn scalar_num(res: &SolveResult, name: &str) -> Option<f64> {
    res.scalars.iter().find(|(n, _)| n == name).and_then(|(_, v)| match v {
        Scalar::Num(x) => Some(*x),
        Scalar::Text(_) => None,
    })
}

fn newton_complex_root(mut z: C64, f: impl Fn(C64) -> C64) -> C64 {
    for _ in 0..60 {
        let fz = f(z);
        if fz.norm() <= 1e-14 * (1.0 + z.norm()) {
            break;
        }
        let h = c(1e-7 * z.norm().max(1.0), 0.0);
        let df = (f(z + h) - f(z - h)) / h.scale(2.0);
        if df.norm() == 0.0 {
            break;
        }
        z -= fz / df;
    }
    z
}

fn hex_box_mesh(nx: usize, ny: usize, nz: usize, lx: f64, ly: f64, lz: f64) -> (Mesh, MixedDiscretisation) {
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
    let mixed = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
    (Mesh::D3(cm), mixed)
}

#[allow(clippy::too_many_arguments)]
fn build_hex_box_engine(
    title: &str,
    lx: f64,
    ly: f64,
    lz: f64,
    hx: f64,
    nz: usize,
    order: u8,
    mat_name: &str,
    mat_toml: &str,
    f_search: f64,
    probe: [f64; 3],
    dipole: [f64; 3],
) -> Engine {
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": title, "dim": 2 }));
    call(&mut e, "add_rect", json!({ "name": "box", "min": [0.0, 0.0], "max": [lx, ly] }));
    call(&mut e, "add_overlay", json!({ "regions": [{ "name": "core", "input": "box" }] }));
    call(&mut e, "add_material", json!({ "name": mat_name, "toml": mat_toml }));
    call(
        &mut e,
        "set_mesh",
        json!({
            "h": hx,
            "sweep": [{ "thickness": lz, "n": nz }],
            "sweep_axis": "Z"
        }),
    );
    call(&mut e, "add_physics", json!({ "physics": "ems", "study": "cavity", "order": order }));
    call(
        &mut e,
        "set_study",
        json!({
            "physics": "ems",
            "kind": "cavity",
            "order": order,
            "params": {
                "n_modes": 1,
                "f_search": f_search,
                "dispersive": true,
                "qnm_radius_frac": 0.25,
                "qnm_probe": probe,
                "qnm_dipole": dipole
            }
        }),
    );
    call(&mut e, "set_material", json!({ "physics": "ems", "region": "core", "material": mat_name }));
    e
}

#[test]
fn analytical_drude_and_lorentz_cavity_p3_p4_exact() {
    let (lx, ly, lz) = (0.03, 0.015, 0.02);
    let k101 = ((PI / lx).powi(2) + (PI / lz).powi(2)).sqrt();
    let w_cav = C0 * k101;
    let probe = [0.5 * lx, 0.5 * ly, 0.5 * lz];
    let dipole = [0.0, 1.0, 0.0];

    // 1. Drude PEC cavity (TE_101)
    let wp_d = 2.0 * PI * 4.0e9;
    let gamma_d = 2.0 * PI * 0.4e9;
    let drude =
        DomainDispersion::DrudeLorentz { eps_inf: 1.0, plasma: wp_d, drude: Some([1.0, gamma_d]), lorentz: Vec::new() };
    let w_d_exact = newton_complex_root(c((w_cav * w_cav + wp_d * wp_d).sqrt(), 0.25 * gamma_d), |w| {
        w * w * drude.eval_scalar(w) - c(w_cav * w_cav, 0.0)
    });
    let f_d_exact = w_d_exact.scale(1.0 / (2.0 * PI));
    let q_d_exact = f_d_exact.re / (2.0 * f_d_exact.im);
    let eps_d = drude.eval_scalar(w_d_exact);
    let deps_d = drude.deriv_scalar(w_d_exact);
    let veff_d_exact = ((eps_d.scale(2.0) + w_d_exact * deps_d) / eps_d.scale(2.0)).scale(0.25 * lx * ly * lz);
    let nb_d = eps_d.sqrt().re.abs();
    let lam0_d = C0 / f_d_exact.re;
    let fp_d_exact = (3.0 / (4.0 * PI * PI)) * (lam0_d / nb_d).powi(3) * (c(q_d_exact, 0.0) / veff_d_exact).re;
    let drude_toml = format!(
        "format = 2\nname = \"qnm_drude\"\nkind = \"metal\"\nsource = \"analytical\"\n\
         [optical]\nwavelength_unit = \"m\"\nrange = [0.001, 1.0]\nmodel = \"drude\"\nfrequency_unit = \"rad/s\"\n\
         eps_inf = 1.0\nplasma_frequency = {wp_d:.17e}\ndrude_weight = 1.0\ndamping = {gamma_d:.17e}\n\
         source = \"analytical\"\n"
    );

    // 2. Lorentz PEC cavity (TE_101)
    let eps_inf_l = 2.25;
    let wp_l = 2.0 * PI * 3.5e9;
    let w0_l = 2.0 * PI * 14.0e9;
    let gamma_l = 2.0 * PI * 0.8e9;
    let lorentz = DomainDispersion::DrudeLorentz {
        eps_inf: eps_inf_l,
        plasma: wp_l,
        drude: None,
        lorentz: vec![[0.6, w0_l, gamma_l]],
    };
    let w_l_exact = newton_complex_root(c(w_cav / eps_inf_l.sqrt(), 0.05 * gamma_l), |w| {
        w * w * lorentz.eval_scalar(w) - c(w_cav * w_cav, 0.0)
    });
    let f_l_exact = w_l_exact.scale(1.0 / (2.0 * PI));
    let q_l_exact = f_l_exact.re / (2.0 * f_l_exact.im);
    let eps_l = lorentz.eval_scalar(w_l_exact);
    let deps_l = lorentz.deriv_scalar(w_l_exact);
    let veff_l_exact = ((eps_l.scale(2.0) + w_l_exact * deps_l) / eps_l.scale(2.0)).scale(0.25 * lx * ly * lz);
    let nb_l = eps_l.sqrt().re.abs();
    let lam0_l = C0 / f_l_exact.re;
    let fp_l_exact = (3.0 / (4.0 * PI * PI)) * (lam0_l / nb_l).powi(3) * (c(q_l_exact, 0.0) / veff_l_exact).re;
    let lorentz_toml = format!(
        "format = 2\nname = \"qnm_lorentz\"\nkind = \"dielectric\"\nsource = \"analytical\"\n\
         [optical]\nwavelength_unit = \"m\"\nrange = [0.001, 1.0]\nmodel = \"lorentz\"\nfrequency_unit = \"rad/s\"\n\
         eps_inf = {eps_inf_l:.17e}\nplasma_frequency = {wp_l:.17e}\n\
         oscillators = [[0.6, {w0_l:.17e}, {gamma_l:.17e}]]\n\
         source = \"analytical\"\n"
    );

    for (label, disp, f_exact, q_exact, veff_exact, fp_exact) in [
        ("drude", &drude, f_d_exact, q_d_exact, veff_d_exact, fp_d_exact),
        ("lorentz", &lorentz, f_l_exact, q_l_exact, veff_l_exact, fp_l_exact),
    ] {
        // Pure-Hex mesh with ny = 1 (TE_101 is exact constant along y): p = 3 (10x1x8) verifies
        // high-order accuracy (~1e-8) and p = 4 (8x1x6) reaches < 1e-9 on both f_tilde and Q.
        for (order, nx, nz) in [(3u8, 10usize, 8usize), (4u8, 8usize, 6usize)] {
            let (mesh, mixed) = hex_box_mesh(nx, 1, nz, lx, ly, lz);
            let mut prob = Problem::new(Study::Cavity { n_modes: 1, f_search: f_exact.re }, order as usize);
            prob.domain_dispersions.insert(1, disp.clone());
            prob.dispersive_qnm = Some(DispersiveQnmConfig {
                radius_frac: 0.25,
                probe: Some(probe),
                dipole: Some(dipole),
                nev_extra: 4,
                polish: true,
                rational_pml: true,
                nleigs_tol: 1e-11,
            });
            let res = solve_dispersive_qnm_hp(&mesh, &mixed, &prob).expect("solve_dispersive_qnm_hp");
            assert_eq!(res.study, "cavity");
            assert_eq!(res.order, order);
            assert_eq!(res.dim, 3);
            assert_eq!(res.solutions.len(), 1, "{label} p={order}: expected 1 mode, no spurious modes");

            let hp = HpModalData::of(&res).expect("hp_modes attached");
            assert_eq!(hp.space, HpFieldSpace::HCurl);
            assert_eq!(hp.order, order);
            assert_eq!(hp.n_comp, 1);
            assert_eq!(hp.solutions.len(), 1);
            for fld in &res.solutions[0].fields {
                assert_eq!(fld.sample_order, Some(2), "{label} p={order}: field {} sample_order", fld.name);
            }

            let ev = res.solutions[0].eigenvalue.expect("complex eigenvalue");
            let f_got = c(ev[0], ev[1]);
            let q_got = scalar_num(&res, "Q1").expect("Q1");
            let amp = scalar_num(&res, "QNM amplifying 1").expect("QNM amplifying 1");
            let veff_re = scalar_num(&res, "QNM V_eff re 1 (m^3)").expect("QNM V_eff re 1 (m^3)");
            let veff_im = scalar_num(&res, "QNM V_eff im 1 (m^3)").expect("QNM V_eff im 1 (m^3)");
            let veff_got = c(veff_re, veff_im);
            let fp_got = scalar_num(&res, "QNM Purcell F_P 1").expect("QNM Purcell F_P 1");
            let resid = scalar_num(&res, "QNM residual 1").expect("QNM residual 1");

            let f_err = (f_got - f_exact).norm() / f_exact.norm();
            let q_err = (q_got - q_exact).abs() / q_exact.abs();
            let v_err = (veff_got - veff_exact).norm() / veff_exact.norm();
            let fp_err = (fp_got - fp_exact).abs() / fp_exact.abs();
            eprintln!(
                "qnm_gate {label} p={order} ({nx}x1x{nz}): dofs={}, f_err={f_err:.3e}, q_err={q_err:.3e}, v_err={v_err:.3e}, fp_err={fp_err:.3e}, resid={resid:.3e}",
                res.dofs
            );
            assert_eq!(amp, 0.0);
            assert!(q_got > 0.0);
            let (f_tol, q_tol) = if order == 3 { (5e-8, 1e-7) } else { (1e-9, 1e-9) };
            assert!(f_err < f_tol, "{label} p={order} f_err={f_err:.3e} >= {f_tol:.3e}");
            assert!(q_err < q_tol, "{label} p={order} q_err={q_err:.3e} >= {q_tol:.3e}");
            assert!(v_err < 1e-4, "{label} p={order} v_err={v_err:.3e} >= 1e-4");
            assert!(fp_err < 1e-4, "{label} p={order} fp_err={fp_err:.3e} >= 1e-4");
            assert!(resid < 1e-10, "{label} p={order} resid={resid:.3e} >= 1e-10");
        }
    }

    // Also verify the full Engine JSON path (TOML [optical] + add_physics + set_study dispersive=true)
    // for both Drude and Lorentz cavities at p = 4.
    for (label, mat_name, mat_toml, f_exact, q_exact, veff_exact, fp_exact) in [
        ("drude_json", "qnm_drude", drude_toml.as_str(), f_d_exact, q_d_exact, veff_d_exact, fp_d_exact),
        ("lorentz_json", "qnm_lorentz", lorentz_toml.as_str(), f_l_exact, q_l_exact, veff_l_exact, fp_l_exact),
    ] {
        let mut e = build_hex_box_engine(
            &format!("{label} p4"),
            lx,
            ly,
            lz,
            0.01,
            3,
            4,
            mat_name,
            mat_toml,
            f_exact.re,
            probe,
            dipole,
        );
        call(&mut e, "mesh_build", json!({}));
        call(&mut e, "solve_run", json!({}));
        let (res, _) = e.result("ems").expect("ems JSON dispersive QNM result");
        assert_eq!(res.order, 4);
        assert_eq!(res.solutions.len(), 1);
        let ev = res.solutions[0].eigenvalue.expect("complex eigenvalue");
        let f_got = c(ev[0], ev[1]);
        let q_got = scalar_num(res, "Q1").expect("Q1");
        let veff_got = c(
            scalar_num(res, "QNM V_eff re 1 (m^3)").expect("V_eff re"),
            scalar_num(res, "QNM V_eff im 1 (m^3)").expect("V_eff im"),
        );
        let fp_got = scalar_num(res, "QNM Purcell F_P 1").expect("Purcell F_P");
        let f_err = (f_got - f_exact).norm() / f_exact.norm();
        let q_err = (q_got - q_exact).abs() / q_exact.abs();
        let v_err = (veff_got - veff_exact).norm() / veff_exact.norm();
        let fp_err = (fp_got - fp_exact).abs() / fp_exact.abs();
        eprintln!(
            "qnm_gate {label} p=4: dofs={}, f_err={f_err:.3e}, q_err={q_err:.3e}, v_err={v_err:.3e}, fp_err={fp_err:.3e}",
            res.dofs
        );
        assert!(f_err < 1e-6, "{label} f_err={f_err:.3e}");
        assert!(q_err < 1e-5, "{label} q_err={q_err:.3e}");
        assert!(v_err < 1e-3, "{label} v_err={v_err:.3e}");
        assert!(fp_err < 1e-3, "{label} fp_err={fp_err:.3e}");
    }
}

#[test]
fn open_lorentz_slab_rational_pml_p3_p4_vs_p2_and_engine_json() {
    // Open Lorentz dispersive slab (0 < z < z_slab) radiating into rational +z PML (z_slab < z < lz_tot)
    // with exact 1D Fabry-Perot TE_10 dispersion equation.
    let (lx, ly, z_slab, z_pml) = (0.022, 0.0030, 0.0030, 0.0140);
    let lz_tot = z_slab + z_pml;
    let eps_inf = 8.8;
    let wp = 2.0 * PI * 4.0e9;
    let w0 = 2.0 * PI * 24.0e9;
    let gamma = 2.0 * PI * 1.2e9;
    let lorentz = DomainDispersion::DrudeLorentz { eps_inf, plasma: wp, drude: None, lorentz: vec![[0.5, w0, gamma]] };
    let kx = PI / lx;
    let w_fp_exact = newton_complex_root(c(2.0 * PI * 9.0e9, 2.0 * PI * 0.8e9), |w| {
        let k02 = (w / C0) * (w / C0);
        let kz1 = (k02 * lorentz.eval_scalar(w) - c(kx * kx, 0.0)).sqrt();
        let kz2 = (k02 - c(kx * kx, 0.0)).sqrt();
        let kz2_out = if kz2.re < 0.0 { -kz2 } else { kz2 };
        kz1 * (kz1 * z_slab).cos() + c(0.0, 1.0) * kz2_out * (kz1 * z_slab).sin()
    });
    let f_exact = w_fp_exact.scale(1.0 / (2.0 * PI));
    let q_exact = f_exact.re / (2.0 * f_exact.im);
    let lorentz_toml = format!(
        "format = 2\nname = \"slab_lorentz\"\nkind = \"dielectric\"\nsource = \"analytical\"\n\
         [optical]\nwavelength_unit = \"m\"\nrange = [0.001, 1.0]\nmodel = \"lorentz\"\nfrequency_unit = \"rad/s\"\n\
         eps_inf = {eps_inf:.17e}\nplasma_frequency = {wp:.17e}\n\
         oscillators = [[0.5, {w0:.17e}, {gamma:.17e}]]\n\
         source = \"analytical\"\n"
    );

    let run_order = |order: u8| -> (C64, f64, C64, f64, usize) {
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "title": format!("Open Lorentz FP p{order}"), "dim": 2 }));
        call(&mut e, "add_rect", json!({ "name": "cross", "min": [0.0, 0.0], "max": [lx, ly] }));
        call(
            &mut e,
            "add_overlay",
            json!({ "regions": [{ "name": "pml_air", "input": "cross" }, { "name": "slab", "input": "cross" }] }),
        );
        call(&mut e, "add_material", json!({ "name": "slab_lorentz", "toml": lorentz_toml }));
        call(
            &mut e,
            "set_mesh",
            json!({
                "h": 0.0055,
                "sweep": [
                    { "thickness": z_slab, "n": 2 },
                    { "thickness": z_pml, "n": 4, "fill": "pml_air" }
                ],
                "sweep_axis": "Z"
            }),
        );
        call(&mut e, "add_physics", json!({ "physics": "ems", "study": "cavity", "order": order }));
        call(
            &mut e,
            "set_study",
            json!({
                "physics": "ems",
                "kind": "cavity",
                "order": order,
                "params": {
                    "n_modes": 1,
                    "f_search": f_exact.re,
                    "dispersive": true,
                    "qnm_radius_frac": 0.18,
                    "qnm_probe": [0.5 * lx, 0.5 * ly, 0.5 * z_slab],
                    "qnm_dipole": [0.0, 1.0, 0.0]
                }
            }),
        );
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "slab", "material": "slab_lorentz" }));
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "pml_air", "material": { "eps_r": 1.0 } }));
        call(
            &mut e,
            "add_condition",
            json!({
                "physics": "ems",
                "on": "pml_air",
                "kind": "pml",
                "params": {
                    "z": "plus",
                    "strength": 8.0,
                    "order": 2.0,
                    "auto_scale": false
                }
            }),
        );
        let _ = lz_tot;
        call(&mut e, "mesh_build", json!({}));
        call(&mut e, "solve_run", json!({}));
        let (res, _) = e.result("ems").expect("ems open Lorentz QNM result");
        assert_eq!(res.order, order);
        assert_eq!(res.solutions.len(), 1);
        if order >= 3 {
            let hp = HpModalData::of(res).expect("hp_modes attached");
            assert_eq!(hp.space, HpFieldSpace::HCurl);
            assert_eq!(hp.order, order);
            for fld in &res.solutions[0].fields {
                assert_eq!(fld.sample_order, Some(2));
            }
        }
        let ev = res.solutions[0].eigenvalue.expect("complex eigenvalue");
        let f_got = c(ev[0], ev[1]);
        let q_got = scalar_num(res, "Q1").expect("Q1");
        let veff = c(
            scalar_num(res, "QNM V_eff re 1 (m^3)").expect("V_eff re"),
            scalar_num(res, "QNM V_eff im 1 (m^3)").expect("V_eff im"),
        );
        let fp = scalar_num(res, "QNM Purcell F_P 1").expect("Purcell F_P");
        let resid = scalar_num(res, "QNM residual 1").expect("QNM residual");
        assert!(resid < 1e-9, "p={order} resid={resid:.3e}");
        assert!(q_got > 0.0 && veff.is_finite() && fp.is_finite());
        assert_eq!(scalar_num(res, "QNM amplifying 1"), Some(0.0));
        (f_got, q_got, veff, fp, res.dofs)
    };

    let (f2, q2, v2, fp2, d2) = run_order(2);
    let (f3, q3, v3, fp3, d3) = run_order(3);
    let (f4, q4, v4, fp4, d4) = run_order(4);

    let err_f = |f: C64| (f - f_exact).norm() / f_exact.norm();
    let err_q = |q: f64| (q - q_exact).abs() / q_exact.abs();
    eprintln!(
        "open_lorentz_fp: exact=({:.6e} + {:.6e}i Hz, Q={q_exact:.6})\n\
         \tp=2 (dofs={d2}): f_err={:.3e}, q_err={:.3e}, V={v2}, F_P={fp2:.6}\n\
         \tp=3 (dofs={d3}): f_err={:.3e}, q_err={:.3e}, V={v3}, F_P={fp3:.6}\n\
         \tp=4 (dofs={d4}): f_err={:.3e}, q_err={:.3e}, V={v4}, F_P={fp4:.6}",
        f_exact.re,
        f_exact.im,
        err_f(f2),
        err_q(q2),
        err_f(f3),
        err_q(q3),
        err_f(f4),
        err_q(q4),
    );
    assert!(err_f(f3) < 2e-3, "p=3 f_err={:.3e}", err_f(f3));
    assert!(err_f(f4) < 5e-4, "p=4 f_err={:.3e}", err_f(f4));
    assert!(err_q(q4) < 5e-3, "p=4 q_err={:.3e}", err_q(q4));
    assert!(err_f(f4) <= err_f(f2), "p=4 should be at least as accurate as p=2");
    assert!((v4 - v3).norm() / v4.norm() < 0.01, "V_eff p3 vs p4 mismatch: {v3} vs {v4}");
    assert!((v4 - v2).norm() / v4.norm() < 0.05, "V_eff p2 vs p4 mismatch: {v2} vs {v4}");
    assert!((fp4 - fp3).abs() / fp4.abs() < 0.01, "F_P p3 vs p4 mismatch: {fp3} vs {fp4}");
    assert!((fp4 - fp2).abs() / fp4.abs() < 0.05, "F_P p2 vs p4 mismatch: {fp2} vs {fp4}");
}

#[test]
fn dispersive_qnm_hp_unsupported_rejected() {
    let assert_unsupported = |label: &str, err: nyx_physics::Error| {
        assert_eq!(err.code(), "unsupported", "{label}: got ({}) {err}", err.code());
    };

    let make_box = |study: &str, order: u8, study_params: Value| -> Engine {
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "title": format!("bad_qnm_{study}_{order}"), "dim": 3 }));
        call(&mut e, "add_box", json!({ "name": "box", "min": [0.0, 0.0, 0.0], "max": [0.03, 0.02, 0.015] }));
        call(&mut e, "add_overlay", json!({ "regions": [{ "name": "air", "input": "box" }] }));
        call(&mut e, "set_mesh", json!({ "h": 0.015 }));
        call(
            &mut e,
            "add_physics",
            json!({ "physics": "ems", "study": study, "order": order, "study_params": study_params }),
        );
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
        e
    };

    for study in ["bloch", "driven"] {
        let mut spec = nyx_physics::ProblemSpec::new("ems", 4, study);
        spec.study.params = json!({ "dispersive": true });
        assert_unsupported(
            &format!("spec study={study} dispersive"),
            nyx_ems::hp_cavity::check_ems_hp_spec(3, &spec).unwrap_err(),
        );
    }

    let mut e_o9 = make_box("cavity", 9, json!({ "n_modes": 1, "f_search": 5.0e9, "dispersive": true }));
    call(&mut e_o9, "mesh_build", json!({}));
    assert_unsupported("order=9 dispersive", e_o9.call("solve_run", &json!({})).unwrap_err());

    let mut e_ams =
        make_box("cavity", 3, json!({ "n_modes": 1, "f_search": 5.0e9, "dispersive": true, "solver": "ams_jd" }));
    call(&mut e_ams, "mesh_build", json!({}));
    assert_unsupported("ams_jd dispersive", e_ams.call("solve_run", &json!({})).unwrap_err());

    for (bc_kind, params) in [
        ("waveport", json!({ "name": "wp1", "mode": 1 })),
        ("lumped_port", json!({ "name": "p1", "Z_0": 50.0, "direction": [0.0, 0.0, 1.0] })),
        ("surface_impedance", json!({ "R_s": 1.0e-3 })),
        ("sheet_2d", json!({ "model": "constant", "sigma_uu_re": 1.0e-3, "sigma_vv_re": 1.0e-3 })),
        ("radiation", json!({})),
    ] {
        let mut e_bc = make_box("cavity", 4, json!({ "n_modes": 1, "f_search": 5.0e9, "dispersive": true }));
        call(
            &mut e_bc,
            "add_condition",
            json!({ "physics": "ems", "on": "outer & plane(x = 0)", "kind": bc_kind, "params": params }),
        );
        call(&mut e_bc, "mesh_build", json!({}));
        assert_unsupported(&format!("bc={bc_kind} dispersive"), e_bc.call("solve_run", &json!({})).unwrap_err());
    }

    // Direct typed Problem checks: non-3D, domain_dispersions without dispersive_qnm, d_omega_eps.
    let mut p_2d = Problem::new(Study::Cavity { n_modes: 1, f_search: 5.0e9 }, 3);
    p_2d.dispersive_qnm = Some(DispersiveQnmConfig::default());
    assert_unsupported("dim=2 dispersive", check_ems_hp_problem(2, &p_2d).unwrap_err());

    let mut p_nodisp = Problem::new(Study::Cavity { n_modes: 1, f_search: 5.0e9 }, 3);
    p_nodisp.domain_dispersions.insert(1, DomainDispersion::Constant(c(2.0, 0.0)));
    assert_unsupported("domain_dispersions without dispersive_qnm", check_ems_hp_problem(3, &p_nodisp).unwrap_err());

    let mut p_dw = Problem::new(Study::Cavity { n_modes: 1, f_search: 5.0e9 }, 3);
    p_dw.dispersive_qnm = Some(DispersiveQnmConfig::default());
    p_dw.d_omega_eps.insert(1, [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
    assert_unsupported("d_omega_eps dispersive", check_ems_hp_problem(3, &p_dw).unwrap_err());
}
