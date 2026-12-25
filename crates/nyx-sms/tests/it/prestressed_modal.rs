// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Verification and VVUQ tests for linearized prestressed modal analysis (`(K + K_sigma) phi = omega^2 M phi`).

use femcore::fem::{geometry, shape_gradients, RefElement};
use femcore::material::Tensor;
use nyx_physics::{Ctx, LabelResolver, MaterialAssign, Mesh, Physics, ProblemSpec, Scalar};
use nyx_sms::solid::{assemble_solid, setup};
use nyx_sms::{assemble_geometric_stiffness, solve_solid, solve_solid_mixed, Bc, BcKind, Plane, Problem, Sms, Study};
use std::f64::consts::PI;

fn clamped_beam_transcendental_freq(l: f64, h: f64, e: f64, rho: f64, sigma_xx: f64) -> f64 {
    // Exact clamped-clamped Euler-Bernoulli characteristic equation for axial stress sigma_xx:
    //   EI w'''' - sigma_xx A w'' - rho A omega^2 w = 0,  beta^2 - alpha^2 = sigma_xx A / (EI) = k_t.
    let i_over_a = h * h / 12.0;
    let k_t = sigma_xx / (e * i_over_a);
    let eval_char = |lambda_bm: f64| -> f64 {
        // lambda_bm = rho A omega^2 / (EI) = alpha^2 * beta^2 = alpha^2 * (alpha^2 + k_t)
        let alpha2 = 0.5 * (-k_t + (k_t * k_t + 4.0 * lambda_bm).sqrt());
        let beta2 = alpha2 + k_t;
        let al = alpha2.sqrt() * l;
        let bl = beta2.sqrt() * l;
        al.cos() * bl.cosh() + ((alpha2 - beta2) / (2.0 * (alpha2 * beta2).sqrt())) * al.sin() * bl.sinh() - 1.0
    };
    // Bracket the first positive root above lambda_bm > 0 (valid when sigma_xx > sigma_cr).
    let scale = (4.730_040_744_862_704 / l).powi(4) + (PI / l).powi(2) * k_t.max(0.0);
    let mut lo = 1e-6 * scale;
    let mut hi = lo * 1.1;
    let f_lo = eval_char(lo);
    for _ in 0..400 {
        if eval_char(hi) * f_lo <= 0.0 {
            break;
        }
        hi *= 1.08;
    }
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if eval_char(mid) * f_lo <= 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let lambda_bm = 0.5 * (lo + hi);
    let omega = (lambda_bm * e * i_over_a / rho).sqrt();
    omega / (2.0 * PI)
}

#[test]
fn geometric_stiffness_matches_green_lagrange_fd_tangent() {
    let mesh = femcore::testkit::rect(0.20, 0.10, 4, 2);
    let order = 2usize;
    let mut spec = Problem::new(Study::Static, order);
    spec.plane = Plane::Stress;
    spec.thickness = 0.05;
    spec.materials.set(1, "E", 120e9);
    spec.materials.set(1, "nu", 0.30);
    spec.bcs = vec![Bc { labels: vec![1], kind: BcKind::Fixed { fixed: [true, false, true], values: [0.0; 3] } }];

    let st = setup(&mesh, &spec).unwrap();
    let k_lin = assemble_solid(&mesh, &st.c6, order, spec.plane, spec.thickness);

    // Non-uniform per-cell prestress tensor including non-zero shear sigma_xz.
    let nc = mesh.n_cells();
    let geo = geometry(&mesh);
    let mut sigma0 = Vec::with_capacity(nc);
    for c in 0..nc {
        let cv = mesh.cell(c);
        let cx = (0..3).map(|i| mesh.point(cv[i] as usize)[0]).sum::<f64>() / 3.0;
        let cz = (0..3).map(|i| mesh.point(cv[i] as usize)[1]).sum::<f64>() / 3.0;
        let sxx = 4.0e9 * (1.0 + 3.0 * cx - 2.0 * cz);
        let szz = 2.0e9 * (0.5 + 4.0 * cz);
        let sxz = 1.5e9 * (0.4 + 2.5 * cx + 1.5 * cz);
        sigma0.push([[sxx, sxz, 0.0], [sxz, szz, 0.0], [0.0, 0.0, 0.0]]);
    }
    let k_sigma = assemble_geometric_stiffness(&mesh, order, &sigma0, spec.thickness);
    let k_tan = k_lin.add_scaled(&k_sigma, 1.0);

    // Deterministic smooth perturbation field v satisfying zero Dirichlet on left edge.
    let d = 2usize;
    let n1 = mesh.n_dofs(order);
    let n = d * n1;
    let coords = mesh.dof_coordinates(order);
    let mut v = vec![0.0; n];
    for a in 0..n1 {
        let x = coords[2 * a];
        let z = coords[2 * a + 1];
        v[a] = x * (0.3 + 2.0 * z);
        v[n1 + a] = x * x * 1.7 + x * (0.5 - 3.0 * z);
    }

    // Nonlinear Total-Lagrangian Green-Lagrange internal force:
    //   f_int(u)_ia = int_Omega sum_q (F(u) * (sigma0 + C : E_GL(u)))_iq * dN_a/dx_q h dOmega.
    let re = RefElement::new(d, order, 2 * (order - 1));
    let nloc = re.nloc;
    let (e_iso, nu_iso) = (120e9_f64, 0.30_f64);
    let fac_ps = e_iso / (1.0 - nu_iso * nu_iso);
    let dm = [fac_ps, fac_ps * nu_iso, 0.0, fac_ps * nu_iso, fac_ps, 0.0, 0.0, 0.0, e_iso / (2.0 * (1.0 + nu_iso))];
    let eval_f_int = |u: &[f64]| -> Vec<f64> {
        let mut f = vec![0.0; n];
        let mut dofs = Vec::new();
        let mut grad = vec![0.0; nloc * d];
        for (c, sr) in sigma0.iter().enumerate() {
            mesh.cell_dofs(c, order, &mut dofs);
            let mut fe_x = vec![0.0; nloc];
            let mut fe_z = vec![0.0; nloc];
            for q in 0..re.w.len() {
                shape_gradients(&re, &geo, c, q, &mut grad);
                let mut f_mat = [[1.0, 0.0], [0.0, 1.0]];
                for (a, &gd) in dofs.iter().enumerate() {
                    for comp in 0..2 {
                        let uc = u[comp * n1 + gd];
                        for col in 0..2 {
                            f_mat[comp][col] += uc * grad[a * 2 + col];
                        }
                    }
                }
                // E = 0.5 * (F^T F - I) in 2D Voigt [E_xx, E_zz, 2*E_xz]
                let exx = 0.5 * (f_mat[0][0] * f_mat[0][0] + f_mat[1][0] * f_mat[1][0] - 1.0);
                let ezz = 0.5 * (f_mat[0][1] * f_mat[0][1] + f_mat[1][1] * f_mat[1][1] - 1.0);
                let gxz = f_mat[0][0] * f_mat[0][1] + f_mat[1][0] * f_mat[1][1];
                let e_v = [exx, ezz, gxz];
                let mut s_v = [sr[0][0], sr[1][1], sr[0][1]];
                for r in 0..3 {
                    s_v[r] += (0..3).map(|col| dm[r * 3 + col] * e_v[col]).sum::<f64>();
                }
                let s_mat = [[s_v[0], s_v[2]], [s_v[2], s_v[1]]];
                // 1st PK stress P = F * S
                let mut p_mat = [[0.0; 2]; 2];
                for i in 0..2 {
                    for j in 0..2 {
                        p_mat[i][j] = f_mat[i][0] * s_mat[0][j] + f_mat[i][1] * s_mat[1][j];
                    }
                }
                let w = re.w[q] * geo.vol[c] * spec.thickness;
                for a in 0..nloc {
                    fe_x[a] += w * (p_mat[0][0] * grad[a * 2] + p_mat[0][1] * grad[a * 2 + 1]);
                    fe_z[a] += w * (p_mat[1][0] * grad[a * 2] + p_mat[1][1] * grad[a * 2 + 1]);
                }
            }
            for (a, &gd) in dofs.iter().enumerate() {
                f[gd] += fe_x[a];
                f[n1 + gd] += fe_z[a];
            }
        }
        f
    };

    let eps = 1e-6;
    let u_p: Vec<f64> = v.iter().map(|&vi| eps * vi).collect();
    let u_m: Vec<f64> = v.iter().map(|&vi| -eps * vi).collect();
    let f_p = eval_f_int(&u_p);
    let f_m = eval_f_int(&u_m);
    let fd_tang: Vec<f64> = f_p.iter().zip(&f_m).map(|(a, b)| (a - b) / (2.0 * eps)).collect();
    let mat_tang = k_tan.matvec(&v);

    let diff2: f64 = fd_tang.iter().zip(&mat_tang).map(|(a, b)| (a - b).powi(2)).sum();
    let ref2: f64 = mat_tang.iter().map(|a| a * a).sum();
    let rel_err = (diff2 / ref2.max(1e-300)).sqrt();
    assert!(rel_err < 1e-7, "K + K_sigma FD tangent mismatch rel_err = {rel_err:.3e}");
}

#[test]
fn tensioned_slender_beam_frequency_shift_and_buckling() {
    let l = 200e-6_f64;
    let h = 2.0e-6_f64;
    let e = 250.0e9_f64;
    let nu = 0.25_f64;
    let rho = 3100.0_f64;
    let sigma_tens = 1.0e9_f64;

    let mesh = femcore::testkit::rect(l, h, 48, 2);
    let raw = Mesh::from_solver_mesh(&mesh).unwrap();
    let mixed_tri = nyx_physics::discretise_mixed(&raw).unwrap();

    // Mixed Quad mesh on the same geometry for mixed-cell parity check.
    let mut cm_quad = femcore::mesh::cells::CellMesh::<2>::new();
    let nx = 48usize;
    let nz = 2usize;
    for j in 0..=nz {
        for i in 0..=nx {
            cm_quad.points.push([l * (i as f64) / (nx as f64), h * (j as f64) / (nz as f64)]);
        }
    }
    let vid = |i: usize, j: usize| (j * (nx + 1) + i) as u32;
    for j in 0..nz {
        for i in 0..nx {
            cm_quad.push_cell(
                femcore::mesh::cells::CellType::Quad,
                &[vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1)],
                1,
            );
        }
    }
    for j in 0..nz {
        cm_quad.push_facet(&[vid(0, j), vid(0, j + 1)], 1);
        cm_quad.push_facet(&[vid(nx, j), vid(nx, j + 1)], 4);
    }
    for i in 0..nx {
        cm_quad.push_facet(&[vid(i, 0), vid(i + 1, 0)], 2);
        cm_quad.push_facet(&[vid(i, nz), vid(i + 1, nz)], 3);
    }
    let mixed_raw = Mesh::D2(cm_quad);
    let mixed_quad = nyx_physics::discretise_mixed(&mixed_raw).unwrap();

    let make_prob = |prestress: bool, s_res: Option<f64>, disp_ux: Option<f64>| -> Problem {
        let mut p = Problem::new(Study::Eigenfrequency { n_modes: 2, f_search: 0.0 }, 2).with_prestress(prestress);
        p.plane = Plane::Stress;
        p.thickness = 10e-6;
        p.materials.set(1, "E", e);
        p.materials.set(1, "nu", nu);
        p.materials.set(1, "rho", rho);
        if let Some(sx) = s_res {
            p.materials.aniso.insert(
                1,
                femcore::material::Anisotropy {
                    residual_stress: Some(Tensor::Diagonal { x: sx, y: 0.0, z: 0.0 }),
                    ..Default::default()
                },
            );
        }
        let ux_r = disp_ux.unwrap_or(0.0);
        p.bcs = vec![
            Bc { labels: vec![1], kind: BcKind::Fixed { fixed: [true, false, true], values: [0.0; 3] } },
            Bc { labels: vec![4], kind: BcKind::Fixed { fixed: [true, false, true], values: [ux_r, 0.0, 0.0] } },
        ];
        p
    };

    // Unstressed reference
    let r0 = solve_solid(&mesh, &make_prob(false, None, None)).unwrap();
    let f1_zero = r0.solutions[0].value.unwrap();
    let f_ref0 = clamped_beam_transcendental_freq(l, h, e, rho, 0.0);
    assert!((f1_zero - f_ref0).abs() / f_ref0 < 5e-3, "unstressed f1={f1_zero} vs ref={f_ref0}");

    // 1. Residual-stress tensioned beam on simplex AND mixed Quad
    let p_tens = make_prob(true, Some(sigma_tens), None);
    let rt_simp = solve_solid(&mesh, &p_tens).unwrap();
    let f1_tens = rt_simp.solutions[0].value.unwrap();
    let f_ref_tens = clamped_beam_transcendental_freq(l, h, e, rho, sigma_tens);
    let err_tens = (f1_tens - f_ref_tens).abs() / f_ref_tens;
    assert!(
        err_tens < 5e-3,
        "residual_stress tensioned beam simplex error {err_tens:.3e} >= 0.5% (got {f1_tens:.3}, ref {f_ref_tens:.3})"
    );
    let rt_mixed = solve_solid_mixed(&mixed_raw, &mixed_quad, &p_tens).unwrap();
    let f1_tens_q = rt_mixed.solutions[0].value.unwrap();
    let err_tens_q = (f1_tens_q - f_ref_tens).abs() / f_ref_tens;
    assert!(
        err_tens_q < 5e-3,
        "residual_stress tensioned beam mixed Quad error {err_tens_q:.3e} >= 0.5% (got {f1_tens_q:.3}, ref {f_ref_tens:.3})"
    );
    let vm = rt_simp.scalar("max prestress von Mises").unwrap();
    assert!((vm - sigma_tens).abs() / sigma_tens < 1e-6);

    // 2. Prescribed axial displacement tension via static equilibrium pre-solve (`ux = (sigma/E)*L`)
    let p_disp = make_prob(true, None, Some((sigma_tens / e) * l));
    let rt_disp = solve_solid(&mesh, &p_disp).unwrap();
    let f1_disp = rt_disp.solutions[0].value.unwrap();
    let err_disp = (f1_disp - f_ref_tens).abs() / f_ref_tens;
    assert!(
        err_disp < 0.015,
        "axial displacement tensioned beam error {err_disp:.3e} (got {f1_disp:.3}, ref {f_ref_tens:.3})"
    );

    // 3. Decode envelope route checks `prestress` + `residual_stress`
    struct BeamTable;
    impl LabelResolver for BeamTable {
        fn domains(&self, name: &str) -> Result<Vec<i32>, nyx_physics::Error> {
            match name {
                "beam" => Ok(vec![1]),
                _ => Err(nyx_physics::Error::invalid(name)),
            }
        }
        fn boundaries(&self, name: &str) -> Result<Vec<i32>, nyx_physics::Error> {
            match name {
                "left" => Ok(vec![1]),
                "right" => Ok(vec![4]),
                _ => Err(nyx_physics::Error::invalid(name)),
            }
        }
    }
    let mut env = ProblemSpec::new("sms", 2, "eigenfrequency");
    env.study.params = serde_json::json!({ "n_modes": 2, "f_search": 0.0, "prestress": true });
    env.params = serde_json::json!({ "plane": "stress", "thickness": 10e-6 });
    env.materials.insert(
        "beam".into(),
        MaterialAssign::PropsTensor(
            [
                ("E".to_string(), nyx_physics::PropValue::Scalar(e)),
                ("nu".to_string(), nyx_physics::PropValue::Scalar(nu)),
                ("rho".to_string(), nyx_physics::PropValue::Scalar(rho)),
                ("residual_stress".to_string(), nyx_physics::PropValue::Diag([sigma_tens, 0.0, 0.0])),
            ]
            .into(),
        ),
    );
    env.bcs = vec![
        nyx_physics::BcSpec {
            on: "left".into(),
            kind: "fixed".into(),
            params: serde_json::json!({ "ux": 0.0, "uz": 0.0 }),
        },
        nyx_physics::BcSpec {
            on: "right".into(),
            kind: "fixed".into(),
            params: serde_json::json!({ "ux": 0.0, "uz": 0.0 }),
        },
    ];
    let r_env = Sms.solve(&mixed_raw, &env, &mut Ctx::new(&BeamTable)).unwrap();
    let f1_env = r_env.solutions[0].value.unwrap();
    assert!((f1_env - f1_tens_q).abs() / f1_tens_q < 1e-10);
    let _ = mixed_tri;

    // 4. Compressive buckling past Euler critical stress -pi^2 E (H/L)^2 / 3 (~ -82.25 MPa)
    let sigma_buckle = -150.0e6;
    let p_buck = make_prob(true, Some(sigma_buckle), None);
    let rb = solve_solid(&mesh, &p_buck).unwrap();
    assert_eq!(rb.solutions[0].value.unwrap(), 0.0);
    assert!(rb.solutions[0].value.unwrap().is_finite());
    let nbuck = match rb.scalars.iter().find(|(k, _)| k == "buckled_modes").map(|(_, v)| v) {
        Some(Scalar::Num(n)) => *n,
        other => panic!("expected buckled_modes scalar, got {other:?}"),
    };
    assert!(nbuck >= 1.0);
    assert!(
        rb.diagnostics.as_ref().is_some_and(|d| d.warnings.iter().any(|w| w.code == "prestressed_buckling")),
        "expected prestressed_buckling warning"
    );
}

#[test]
fn prestressed_modal_3d_stiffens_under_tension() {
    let m3 = femcore::testkit::block(40e-6, 4e-6, 2e-6, 10, 2, 1);
    let make = |prestress: bool| {
        let mut p = Problem::new(Study::Eigenfrequency { n_modes: 1, f_search: 0.0 }, 2).with_prestress(prestress);
        p.materials.set(1, "E", 250e9);
        p.materials.set(1, "nu", 0.25);
        p.materials.set(1, "rho", 3100.0);
        if prestress {
            p.materials.aniso.insert(
                1,
                femcore::material::Anisotropy {
                    residual_stress: Some(Tensor::Diagonal { x: 2.0e9, y: 0.0, z: 0.0 }),
                    ..Default::default()
                },
            );
        }
        p.bcs = vec![Bc { labels: vec![1, 6], kind: BcKind::Fixed { fixed: [true, true, true], values: [0.0; 3] } }];
        p
    };
    let r0 = solve_solid(&m3, &make(false)).unwrap();
    let rt = solve_solid(&m3, &make(true)).unwrap();
    let f0 = r0.solutions[0].value.unwrap();
    let ft = rt.solutions[0].value.unwrap();
    assert!(ft > f0 * 1.10, "3D tension must stiffen fundamental mode (f0={f0:.3}, ft={ft:.3})");
}

fn axisym_cylinder_ring(r0: f64, thickness: f64, height: f64, nr: usize, nz: usize) -> femcore::mesh::SimplexMesh {
    let flat = femcore::testkit::rect(thickness, height, nr, nz);
    let mut pts = flat.points.clone();
    for i in 0..flat.n_points() {
        pts[2 * i] += r0;
    }
    femcore::mesh::SimplexMesh::new(
        2,
        pts,
        flat.cells.clone(),
        flat.cell_labels.clone(),
        flat.facets.clone(),
        flat.facet_labels.clone(),
    )
}

#[test]
fn axisymmetric_residual_stress_effects_and_warnings() {
    let mesh = Mesh::from_solver_mesh(&axisym_cylinder_ring(0.098, 0.004, 0.20, 2, 10)).unwrap();
    let prog = femcore::progress::Progress::new();
    let make_prob = |prestress: bool, top_fixed: bool, res_tensor: Option<Tensor>| {
        let mut p =
            Problem::new(Study::AxisymmetricEigenfrequency { n_modes: 4, f_search: 0.0, azimuthal_order: 8 }, 2)
                .with_prestress(prestress);
        for (k, v) in [("E", 70e9), ("nu", 0.33), ("rho", 2700.0)] {
            p.materials.set(1, k, v);
        }
        if let Some(t) = res_tensor {
            p.materials
                .aniso
                .insert(1, femcore::material::Anisotropy { residual_stress: Some(t), ..Default::default() });
        }
        let fixed_labels = if top_fixed { vec![2, 3] } else { vec![2] };
        p.bcs.push(Bc { labels: fixed_labels, kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } });
        p
    };

    let r0 = nyx_sms::run(&mesh, &make_prob(false, true, None), &prog).unwrap();
    let f0_unstressed = r0.solutions[0].value.unwrap();

    // 1. Axially restrained compressive residual_stress lowers f0 cleanly without relaxation/averaging warnings.
    let res_ax = Tensor::Diagonal { x: 0.0, y: 0.0, z: -800e6 };
    let r_rest = nyx_sms::run(&mesh, &make_prob(true, true, Some(res_ax.clone())), &prog).unwrap();
    let f0_rest = r_rest.solutions[0].value.unwrap();
    assert!(f0_rest < f0_unstressed * 0.98, "axial compression must lower f0: {f0_rest} vs {f0_unstressed}");
    let w_rest = &r_rest.diagnostics.as_ref().unwrap().warnings;
    assert!(
        !w_rest.iter().any(|w| w.code == "residual_stress_relaxed" || w.code == "residual_stress_axisym_averaged"),
        "unexpected residual_stress warnings on axisymmetric restrained run: {w_rest:?}"
    );

    // 2. Frictionless axially-supported free-top cylinder relaxes statically to ~0 and warns "residual_stress_relaxed".
    let mut p_rel = make_prob(true, false, Some(res_ax));
    p_rel.bcs = vec![Bc { labels: vec![2], kind: BcKind::Fixed { fixed: [false, false, true], values: [0.0; 3] } }];
    let r_rel = nyx_sms::run(&mesh, &p_rel, &prog).unwrap();
    let w_rel = &r_rel.diagnostics.as_ref().unwrap().warnings;
    assert!(
        w_rel.iter().any(|w| w.code == "residual_stress_relaxed"),
        "expected residual_stress_relaxed warning when cylinder relaxes freely, got {w_rel:?}"
    );

    // 3. Non-axisymmetric residual_stress tensor warns "residual_stress_axisym_averaged".
    let res_nonax = Tensor::Symmetric { xx: 100e6, yy: -100e6, zz: -400e6, xy: 80e6, yz: 0.0, xz: 0.0 };
    let r_nonax = nyx_sms::run(&mesh, &make_prob(true, true, Some(res_nonax)), &prog).unwrap();
    let w_nonax = &r_nonax.diagnostics.as_ref().unwrap().warnings;
    assert!(
        w_nonax.iter().any(|w| w.code == "residual_stress_axisym_averaged"),
        "expected residual_stress_axisym_averaged warning, got {w_nonax:?}"
    );
}

#[test]
fn axisymmetric_prestressed_buckling_monotonic_omega_sq_and_inertia() {
    let mesh = Mesh::from_solver_mesh(&axisym_cylinder_ring(0.098, 0.004, 0.20, 2, 10)).unwrap();
    let prog = femcore::progress::Progress::new();
    let solve_sigma = |sigma_zz: f64| {
        let mut p =
            Problem::new(Study::AxisymmetricEigenfrequency { n_modes: 4, f_search: 0.0, azimuthal_order: 8 }, 2)
                .with_prestress(true);
        for (k, v) in [("E", 70e9), ("nu", 0.33), ("rho", 2700.0)] {
            p.materials.set(1, k, v);
        }
        p.materials.aniso.insert(
            1,
            femcore::material::Anisotropy {
                residual_stress: Some(Tensor::Diagonal { x: 0.0, y: 0.0, z: sigma_zz }),
                ..Default::default()
            },
        );
        p.bcs.push(Bc { labels: vec![2, 3], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } });
        nyx_sms::run(&mesh, &p, &prog).unwrap()
    };

    let r_sub = solve_sigma(-2.2e9);
    let r_b1 = solve_sigma(-3.5e9);
    let r_b2 = solve_sigma(-6.0e9);

    let w2_sub = r_sub.scalar("lowest_omega_sq ((rad/s)^2)").expect("lowest_omega_sq sub");
    let w2_b1 = r_b1.scalar("lowest_omega_sq ((rad/s)^2)").expect("lowest_omega_sq b1");
    let w2_b2 = r_b2.scalar("lowest_omega_sq ((rad/s)^2)").expect("lowest_omega_sq b2");
    assert!(w2_sub > 0.0, "expected sub-critical positive omega_sq, got {w2_sub}");
    assert_eq!(r_sub.scalar("negative_eigenvalues_inertia"), Some(0.0));
    assert!(w2_b1 < 0.0, "expected buckled negative omega_sq at -3.5 GPa, got {w2_b1}");
    assert!(w2_b2 < w2_b1, "expected monotonic drop past buckling: w2(-6.0 GPa)={w2_b2} vs w2(-3.5 GPa)={w2_b1}");
    assert_eq!(r_b2.scalar("omega_sq1 ((rad/s)^2)"), Some(w2_b2));
    assert!(r_b1.scalar("negative_eigenvalues_inertia").unwrap_or(0.0) >= 1.0);
    assert!(r_b2.scalar("negative_eigenvalues_inertia").unwrap_or(0.0) >= 1.0);
    assert!(r_b1.scalar("buckled_modes").unwrap_or(0.0) >= 1.0);
    assert!(
        r_b1.diagnostics.as_ref().unwrap().warnings.iter().any(|w| w.code == "prestressed_buckling"),
        "expected prestressed_buckling warning"
    );
}

#[test]
fn axisymmetric_m8_residuals_within_1e10_do_not_warn_unconverged() {
    let mesh = Mesh::from_solver_mesh(&axisym_cylinder_ring(0.098, 0.004, 0.20, 2, 10)).unwrap();
    let prog = femcore::progress::Progress::new();
    let mut p = Problem::new(Study::AxisymmetricEigenfrequency { n_modes: 4, f_search: 0.0, azimuthal_order: 8 }, 2);
    for (k, v) in [("E", 70e9), ("nu", 0.33), ("rho", 2700.0)] {
        p.materials.set(1, k, v);
    }
    p.bcs.push(Bc { labels: vec![2, 3], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } });
    let r = nyx_sms::run(&mesh, &p, &prog).unwrap();
    let dg = r.diagnostics.as_ref().expect("diagnostics");
    assert!(dg.converged, "expected converged m=8 diagnostics, got {:?}", dg);
    assert!(
        !dg.warnings.iter().any(|w| w.message.contains("did not converge")),
        "unexpected non-convergence warning on m=8: {:?}",
        dg.warnings
    );
}

#[test]
fn axisymmetric_thin_clamped_disk_prestress_tension_and_buckling_inertia() {
    let mesh = Mesh::from_solver_mesh(&femcore::testkit::rect(1e-3, 8e-6, 16, 2)).unwrap();
    let prog = femcore::progress::Progress::new();
    let run_disk = |sigma0: f64| {
        let mut p =
            Problem::new(Study::AxisymmetricEigenfrequency { n_modes: 2, f_search: 0.0, azimuthal_order: 0 }, 2)
                .with_prestress(true);
        for (k, v) in [("E", 200e9), ("nu", 0.28), ("rho", 2330.0)] {
            p.materials.set(1, k, v);
        }
        p.materials.aniso.insert(
            1,
            femcore::material::Anisotropy {
                residual_stress: Some(femcore::material::Tensor::Diagonal { x: sigma0, y: sigma0, z: 0.0 }),
                ..Default::default()
            },
        );
        p.bcs.push(Bc { labels: vec![4], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } });
        nyx_sms::run(&mesh, &p, &prog).unwrap()
    };

    let r_ten = run_disk(400e6);
    assert_eq!(r_ten.scalar("negative_eigenvalues_inertia"), Some(0.0));
    assert!(
        !r_ten.diagnostics.as_ref().unwrap().warnings.iter().any(|w| w.code == "prestressed_buckling"),
        "tensile thin disk must not flag buckling"
    );

    let r_cmp = run_disk(-400e6);
    assert!(r_cmp.scalar("negative_eigenvalues_inertia").unwrap_or(0.0) >= 1.0);
    assert!(r_cmp.scalar("lowest_omega_sq ((rad/s)^2)").unwrap_or(0.0) < 0.0);
    assert!(
        r_cmp.diagnostics.as_ref().unwrap().warnings.iter().any(|w| w.code == "prestressed_buckling"),
        "buckled thin disk must flag prestressed_buckling"
    );
}
