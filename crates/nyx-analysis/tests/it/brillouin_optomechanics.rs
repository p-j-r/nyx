// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Analytical & closed-form verification suite for backward Brillouin scattering (`FR-BRI-1`)
//! and cylindrical axisymmetric optomechanics (`FR-BRI-2`, ADR 148) in `nyx-analysis::optomechanics`.

use femcore::linalg::csr::c;
use femcore::material::iso_tensor;
use femcore::mesh::cells::{CellMesh, CellType};
use femcore::optical::{C0, EPS0};
use nyx_analysis::{
    average_photoelastic_about_z, optomechanics_with_meshes, optomechanics_with_stokes_meshes, OptomechanicsDomainMat,
    OptomechanicsOptions, ScatteringDirection, HBAR,
};
use nyx_physics::{discretise, CellField, Discretisation, Mesh, Scalar, Solution, SolveResult};
use std::collections::BTreeMap;
use std::f64::consts::PI;

fn cell_node_r_coords(disc: &Discretisation, ci: usize) -> [f64; 6] {
    let v = disc.cell(ci);
    let r0 = disc.point(v[0] as usize)[0];
    let r1 = disc.point(v[1] as usize)[0];
    let r2 = disc.point(v[2] as usize)[0];
    [r0, r1, r2, 0.5 * (r0 + r1), 0.5 * (r0 + r2), 0.5 * (r1 + r2)]
}

fn rect_2d_mesh(r0: f64, r1: f64, z0: f64, z1: f64, nr: usize, nz: usize, outer_r_clad: Option<f64>) -> Mesh {
    let mut rs = Vec::new();
    for i in 0..=nr {
        rs.push(r0 + (r1 - r0) * (i as f64) / (nr as f64));
    }
    let ir_core_hi = rs.len() - 1;
    if let Some(rc) = outer_r_clad {
        let np = 3usize;
        for i in 1..=np {
            rs.push(r1 + (rc - r1) * (i as f64) / (np as f64));
        }
    }
    let nx = rs.len() - 1;
    let mut zs = Vec::with_capacity(nz + 1);
    for j in 0..=nz {
        zs.push(z0 + (z1 - z0) * (j as f64) / (nz as f64));
    }

    let mut cm = CellMesh::<2>::new();
    let vid = |i: usize, j: usize| (j * (nx + 1) + i) as u32;
    for &z in &zs {
        for &r in &rs {
            cm.points.push([r, z]);
        }
    }
    for j in 0..nz {
        for i in 0..nx {
            let dom = if i < ir_core_hi { 1 } else { 2 };
            let (v00, v10, v11, v01) = (vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1));
            cm.push_cell(CellType::Tri, &[v00, v10, v11], dom);
            cm.push_cell(CellType::Tri, &[v00, v11, v01], dom);
        }
    }
    if outer_r_clad.is_some() {
        for j in 0..nz {
            cm.push_facet(&[vid(ir_core_hi, j), vid(ir_core_hi, j + 1)], 10);
        }
    } else {
        for i in 0..nx {
            cm.push_facet(&[vid(i, 0), vid(i + 1, 0)], 1);
            cm.push_facet(&[vid(i, nz), vid(i + 1, nz)], 1);
        }
        for j in 0..nz {
            cm.push_facet(&[vid(0, j), vid(0, j + 1)], 1);
            cm.push_facet(&[vid(nx, j), vid(nx, j + 1)], 1);
        }
    }
    Mesh::D2(cm)
}

fn isotropic_pe(p11: f64, p12: f64, p44: f64) -> [[f64; 6]; 6] {
    let mut p = [[0.0; 6]; 6];
    for (i, row) in p.iter_mut().enumerate().take(3) {
        for (j, cell) in row.iter_mut().enumerate().take(3) {
            *cell = if i == j { p11 } else { p12 };
        }
    }
    p[3][3] = p44;
    p[4][4] = p44;
    p[5][5] = p44;
    p
}

#[test]
fn bulk_silica_plane_wave_backward_sbs_matches_boyd_agrawal_exact_formula() {
    // Pure longitudinal backward acoustic wave u = (0, u_0, 0) exp(-j q y) in bulk silica of cross-section
    // A_eff = W * H, q = 2 * k_0 * n, backward EM plane wave E = (E_0, 0, 0), v_g = c / n, Omega = q * V_l.
    // Exact coupled-mode G_B must equal Boyd Eq. (9.3.18) / Agrawal Eq. (9.1.7):
    //   G_B = g_B / A_eff = (2 * pi * n^7 * p12^2) / (c * lambda^2 * rho * V_l * DeltaNu_B * A_eff)
    // where DeltaNu_B = f_mech / Q_m.
    let (w, h) = (2.0e-6, 1.5e-6);
    let a_eff = w * h;
    let ly = 1.0_f64;
    let lambda0 = 1.55e-6;
    let f_opt = C0 / lambda0;
    let n = 1.45_f64;
    let eps_r = n * n;
    let rho = 2203.0_f64;
    let v_l = 5968.0_f64;
    let p11 = 0.121_f64;
    let p12 = 0.270_f64;
    let p44 = 0.5 * (p11 - p12);
    let q_mech = 1000.0_f64;
    let v_g = C0 / n;

    let k0 = 2.0 * PI / lambda0;
    let q_ac = 2.0 * k0 * n;
    let omega_mech = q_ac * v_l;
    let f_mech = omega_mech / (2.0 * PI);

    let mesh = rect_2d_mesh(-0.5 * w, 0.5 * w, -0.5 * h, 0.5 * h, 4, 3, None);
    let disc = discretise(&mesh).unwrap();
    let nc = disc.n_cells();
    let order = 2usize;
    let nloc = disc.nloc(order);

    let ex_vals = vec![1.0_f64; nc * nloc];
    let zero_vals = vec![0.0_f64; nc * nloc];
    let uy_vals = vec![1.0_f64; nc * nloc];

    let opt_res = SolveResult {
        physics: "ems".into(),
        study: "modes".into(),
        order: order as u8,
        dim: 2,
        dofs: disc.n_dofs(order),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "plane_wave".into(),
            eigenvalue: Some([n, 0.0]),
            cell_fields: vec![
                CellField { name: "Ex".into(), unit: "V/m".into(), nloc, re: ex_vals, im: vec![], sample_order: None },
                CellField {
                    name: "Ey".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: zero_vals.clone(),
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: zero_vals.clone(),
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        scalars: vec![("v_g 1 (m/s)".into(), Scalar::Num(v_g)), ("n_eff 1".into(), Scalar::Num(n))],
        ..Default::default()
    };

    let mech_res = SolveResult {
        physics: "sms".into(),
        study: "modes".into(),
        order: order as u8,
        dim: 2,
        dofs: disc.n_dofs(order),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "longitudinal".into(),
            value: Some(f_mech),
            cell_fields: vec![
                CellField {
                    name: "ux".into(),
                    unit: "m".into(),
                    nloc,
                    re: zero_vals.clone(),
                    im: vec![],
                    sample_order: None,
                },
                CellField { name: "uy".into(), unit: "m".into(), nloc, re: uy_vals, im: vec![], sample_order: None },
                CellField { name: "uz".into(), unit: "m".into(), nloc, re: zero_vals, im: vec![], sample_order: None },
            ],
            ..Default::default()
        }],
        scalars: vec![("wavevector".into(), Scalar::Num(q_ac))],
        ..Default::default()
    };

    let mut opts = OptomechanicsOptions {
        optical_freq_hz: Some(f_opt),
        length_m: ly,
        q_mech: Some(q_mech),
        scattering: ScatteringDirection::Backward,
        opt_domain_names: BTreeMap::from([(1, "silica".into())]),
        mech_domain_names: BTreeMap::from([(1, "silica".into())]),
        ..Default::default()
    };
    opts.domain_materials.insert(
        "silica".into(),
        OptomechanicsDomainMat { eps_r: iso_tensor(eps_r), photoelastic: Some(isotropic_pe(p11, p12, p44)), rho },
    );

    let rep = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &mech_res, &opts).unwrap();
    let delta_nu_b = f_mech / q_mech;
    let gb_boyd_agrawal =
        (2.0 * PI * n.powi(7) * p12.powi(2)) / (C0 * lambda0.powi(2) * rho * v_l * delta_nu_b * a_eff);
    let gb_nyx = rep.sbs_gain_w_inv_m_inv.expect("G_B");
    assert!(
        (gb_nyx - gb_boyd_agrawal).abs() / gb_boyd_agrawal < 1e-12,
        "Bulk silica G_B ({gb_nyx:.12e}) vs Boyd/Agrawal exact ({gb_boyd_agrawal:.12e})"
    );
}

#[test]
fn waveguide_bsbs_complex_u_q_strain_and_ey_flip_match_closed_form() {
    // 2D core [0, W] x [0, H] with complex displacement u(x) = (x / W, i * 0.6, 0) and q != 0,
    // plus nonzero longitudinal Ey: exercises complex S_yy = -j q u_y, shear gamma_xy = -j q u_x,
    // and Ey -> -Ey sign flip under ScatteringDirection::Backward.
    let (w, h, ly) = (0.5e-6, 0.3e-6, 1.0);
    let f_opt = C0 / 1.55e-6;
    let omega_opt = 2.0 * PI * f_opt;
    let f_mech = 11.0e9;
    let omega_mech = 2.0 * PI * f_mech;
    let q_ac = 1.2e7;
    let v_g = 1.8e8;
    let q_mech = 500.0;
    let (eps_r, rho) = (12.0, 2329.0);
    let (p11, p12, p44) = (-0.094, 0.017, -0.051);

    let mesh = rect_2d_mesh(0.0, w, 0.0, h, 4, 3, None);
    let disc = discretise(&mesh).unwrap();
    let nc = disc.n_cells();
    let order = 2usize;
    let nloc = disc.nloc(order);

    let ex_0 = 1.0_f64;
    let ey_0 = 0.45_f64;
    let uy_im_0 = 0.6_f64;

    let mut ux_re = Vec::with_capacity(nc * nloc);
    let mut uy_im = Vec::with_capacity(nc * nloc);
    let mut uz_re = Vec::with_capacity(nc * nloc);
    for ci in 0..nc {
        for r_n in cell_node_r_coords(&disc, ci) {
            ux_re.push(r_n / w);
            uy_im.push(uy_im_0);
            uz_re.push(0.0);
        }
    }
    let zero = vec![0.0_f64; nc * nloc];
    let ex_c = vec![ex_0; nc * nloc];
    let ey_c = vec![ey_0; nc * nloc];

    let opt_res = SolveResult {
        physics: "ems".into(),
        study: "modes".into(),
        order: order as u8,
        dim: 2,
        dofs: disc.n_dofs(order),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "mode 1".into(),
            eigenvalue: Some([2.5, 0.0]),
            cell_fields: vec![
                CellField { name: "Ex".into(), unit: "V/m".into(), nloc, re: ex_c, im: vec![], sample_order: None },
                CellField { name: "Ey".into(), unit: "V/m".into(), nloc, re: ey_c, im: vec![], sample_order: None },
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
        scalars: vec![("v_g 1 (m/s)".into(), Scalar::Num(v_g))],
        ..Default::default()
    };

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
                    im: uy_im,
                    sample_order: None,
                },
                CellField { name: "uz".into(), unit: "m".into(), nloc, re: uz_re, im: vec![], sample_order: None },
            ],
            ..Default::default()
        }],
        scalars: vec![("wavevector".into(), Scalar::Num(q_ac))],
        ..Default::default()
    };

    let mut opts = OptomechanicsOptions {
        optical_freq_hz: Some(f_opt),
        length_m: ly,
        q_mech: Some(q_mech),
        opt_domain_names: BTreeMap::from([(1, "si".into())]),
        mech_domain_names: BTreeMap::from([(1, "si".into())]),
        ..Default::default()
    };
    opts.domain_materials.insert(
        "si".into(),
        OptomechanicsDomainMat { eps_r: iso_tensor(eps_r), photoelastic: Some(isotropic_pe(p11, p12, p44)), rho },
    );

    opts.scattering = ScatteringDirection::Backward;
    let rep_bwd = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &mech_res, &opts).unwrap();
    opts.scattering = ScatteringDirection::Forward;
    let rep_fwd = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &mech_res, &opts).unwrap();

    // Closed-form integrals over [0, W] x [0, H]:
    // int u_x^2 + |u_y|^2 = W * H * (1/3 + uy_im_0^2), u_max = sqrt(1 + uy_im_0^2)
    let area = w * h;
    let u_max = (1.0 + uy_im_0 * uy_im_0).sqrt();
    let int_u2 = area * ly * (1.0 / 3.0 + uy_im_0 * uy_im_0);
    let m_eff_exact = rho * int_u2 / (1.0 + uy_im_0 * uy_im_0);
    let x_zpf_exact = (HBAR / (2.0 * m_eff_exact * omega_mech)).sqrt();
    let u_opt_exact = EPS0 * eps_r * (ex_0 * ex_0 + ey_0 * ey_0) * area * ly;

    // Normalize u by u_max identically to optomechanics.rs:
    // S_xx = 1/(W * u_max), S_yy = -j q * (i * uy_im_0) / u_max = +q * uy_im_0 / u_max, S_zz = 0
    // Shear: gamma_xy = -j q * u_x / u_max (average x = W/2 => -j q * 0.5 / u_max)
    let s_xx = c(1.0 / (w * u_max), 0.0);
    let s_yy = c(q_ac * uy_im_0 / u_max, 0.0);
    let gamma_xy_avg = c(0.0, -0.5 * q_ac / u_max);

    // Note conjugated strain S* in Delta eps: (gamma_xy_avg)* = +j * 0.5 * q_ac / u_max
    let d_eps_xx = -eps_r * eps_r * (p11 * s_xx.conj() + p12 * s_yy.conj());
    let d_eps_yy = -eps_r * eps_r * (p12 * s_xx.conj() + p11 * s_yy.conj());
    let d_eps_xy = -eps_r * eps_r * (p44 * gamma_xy_avg.conj());

    // In lossless `study="modes"` with real stored Ey cell field (`Ey.im` empty), Ey = +j * Ey_re.
    let e1_x = c(ex_0, 0.0);
    let e1_y = c(0.0, ey_0);
    let compute_exact_g0 = |ey_stokes_sign: f64| -> (f64, f64) {
        let e2_x = c(ex_0, 0.0);
        let e2_y = c(0.0, ey_0 * ey_stokes_sign);
        let integrand = d_eps_xx * (e2_x.conj() * e1_x)
            + d_eps_yy * (e2_y.conj() * e1_y)
            + d_eps_xy * (e2_x.conj() * e1_y + e2_y.conj() * e1_x);
        let pe_int = integrand * (EPS0 * area * ly);
        let g_om = pe_int * (-omega_opt / (2.0 * u_opt_exact));
        let g0_abs_hz = (g_om * x_zpf_exact).norm() / (2.0 * PI);
        let gb = (4.0 * q_mech * ly * (g_om * x_zpf_exact).norm_sqr()) / (HBAR * omega_opt * omega_mech * v_g * v_g);
        (g0_abs_hz, gb)
    };

    let (g0_bwd_exact, gb_bwd_exact) = compute_exact_g0(-1.0);
    let (g0_fwd_exact, gb_fwd_exact) = compute_exact_g0(1.0);

    assert!((rep_bwd.m_eff_kg - m_eff_exact).abs() / m_eff_exact < 1e-12);
    assert!((rep_bwd.u_opt_j - u_opt_exact).abs() / u_opt_exact < 1e-12);
    assert!(
        (rep_bwd.g_0_abs_hz - g0_bwd_exact).abs() / g0_bwd_exact < 1e-12,
        "bwd g0_abs={:.12e} vs exact={g0_bwd_exact:.12e}, pe={:.12e}, mb={:.12e}",
        rep_bwd.g_0_abs_hz,
        rep_bwd.g_pe_abs_hz,
        rep_bwd.g_mb_abs_hz
    );
    assert!((rep_bwd.sbs_gain_w_inv_m_inv.unwrap() - gb_bwd_exact).abs() / gb_bwd_exact < 1e-12);
    assert!((rep_fwd.g_0_abs_hz - g0_fwd_exact).abs() / g0_fwd_exact < 1e-12);
    assert!((rep_fwd.sbs_gain_w_inv_m_inv.unwrap() - gb_fwd_exact).abs() / gb_fwd_exact < 1e-12);
    // Forward and backward differ significantly due to both Ey^2 flip and complex shear p44 coupling!
    assert!((gb_bwd_exact - gb_fwd_exact).abs() / gb_bwd_exact > 0.25);
}

#[test]
fn axisym_on_axis_disk_m0_breathing_avoids_r0_singularity_and_matches_exact() {
    // On-axis disk r in [0, R_disk], z in [-H/2, H/2], with air cladding r in [R_disk, R_clad],
    // M = 0 radial breathing mode u_r(r, z) = r / R_disk (touching r = 0!), u_theta = 0, u_z = 0.
    // Uniform azimuthal E_theta = E_0 in both core & clad (tangential to r = R_disk!).
    let (r_disk, r_clad, h) = (2.0e-6, 3.0e-6, 0.25e-6);
    let f_opt = C0 / 1.55e-6;
    let omega_opt = 2.0 * PI * f_opt;
    let f_mech = 6.0e9;
    let omega_mech = 2.0 * PI * f_mech;
    let (eps1, eps2, rho) = (12.25, 1.0, 2329.0);
    let (p11, p12, p44) = (-0.094, 0.017, -0.051);

    let opt_mesh = rect_2d_mesh(0.0, r_disk, -0.5 * h, 0.5 * h, 4, 2, Some(r_clad));
    let mech_mesh = rect_2d_mesh(0.0, r_disk, -0.5 * h, 0.5 * h, 3, 2, None);
    let opt_disc = discretise(&opt_mesh).unwrap();
    let mech_disc = discretise(&mech_mesh).unwrap();
    let order = 2usize;
    let nloc_opt = opt_disc.nloc(order);
    let nloc_mech = mech_disc.nloc(order);

    let nc_opt = opt_disc.n_cells();
    let opt_zero = vec![0.0_f64; nc_opt * nloc_opt];
    let etheta = vec![1.0_f64; nc_opt * nloc_opt];
    let opt_res = SolveResult {
        physics: "ems".into(),
        study: "axisymmetric_modes".into(),
        order: order as u8,
        dim: 2,
        dofs: opt_disc.n_dofs(order),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "TE_axisym".into(),
            value: Some(f_opt),
            cell_fields: vec![
                CellField {
                    name: "Ex".into(),
                    unit: "V/m".into(),
                    nloc: nloc_opt,
                    re: opt_zero.clone(),
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ey".into(),
                    unit: "V/m".into(),
                    nloc: nloc_opt,
                    re: etheta,
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc: nloc_opt,
                    re: opt_zero,
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        scalars: vec![("azimuthal_order".into(), Scalar::Num(20.0))],
        ..Default::default()
    };

    let nc_mech = mech_disc.n_cells();
    let mut ur = Vec::with_capacity(nc_mech * nloc_mech);
    for ci in 0..nc_mech {
        for r_n in cell_node_r_coords(&mech_disc, ci) {
            ur.push(r_n / r_disk);
        }
    }
    let m_zero = vec![0.0_f64; nc_mech * nloc_mech];
    let mech_res = SolveResult {
        physics: "sms".into(),
        study: "axisymmetric_eigenfrequency".into(),
        order: order as u8,
        dim: 2,
        dofs: mech_disc.n_dofs(order),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "radial_M0".into(),
            value: Some(f_mech),
            cell_fields: vec![
                CellField {
                    name: "ux".into(),
                    unit: "m".into(),
                    nloc: nloc_mech,
                    re: ur,
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "uy".into(),
                    unit: "m".into(),
                    nloc: nloc_mech,
                    re: m_zero.clone(),
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "uz".into(),
                    unit: "m".into(),
                    nloc: nloc_mech,
                    re: m_zero,
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        scalars: vec![("azimuthal_order".into(), Scalar::Num(0.0))],
        ..Default::default()
    };

    let mut opts = OptomechanicsOptions {
        opt_domain_names: BTreeMap::from([(1, "core".into()), (2, "clad".into())]),
        mech_domain_names: BTreeMap::from([(1, "core".into())]),
        opt_boundary_names: BTreeMap::from([(10, "wall".into())]),
        mech_boundary_names: BTreeMap::from([(10, "wall".into())]),
        ..Default::default()
    };
    opts.domain_materials.insert(
        "core".into(),
        OptomechanicsDomainMat { eps_r: iso_tensor(eps1), photoelastic: Some(isotropic_pe(p11, p12, p44)), rho },
    );
    opts.domain_materials
        .insert("clad".into(), OptomechanicsDomainMat { eps_r: iso_tensor(eps2), photoelastic: None, rho: 0.0 });

    let rep = optomechanics_with_meshes(&opt_mesh, &opt_res, &mech_mesh, &mech_res, &opts).unwrap();
    assert!(rep.axisymmetric && rep.phase_matched && rep.m_eff_kg.is_finite());

    // Exact cylindrical integrals for M=0 radial expansion u_r = r/R_disk:
    // m_eff = int_0^R (r/R)^2 * 2*pi*r dr * rho * h = rho * h * 2*pi * R^2 / 4 = 0.5 * pi * R^2 * h * rho
    let m_eff_exact = 0.5 * PI * r_disk * r_disk * h * rho;
    let x_zpf_exact = (HBAR / (2.0 * m_eff_exact * omega_mech)).sqrt();
    let v_core = PI * r_disk * r_disk * h;
    let v_clad = PI * (r_clad * r_clad - r_disk * r_disk) * h;
    let u_opt_exact = EPS0 * (eps1 * v_core + eps2 * v_clad);

    // Strain everywhere: S_rr = 1/R_disk, S_thetatheta = u_r/r = 1/R_disk, S_zz = 0!
    // Delta eps_thetatheta = -eps1^2 * (p12 + p11) / R_disk
    let d_eps_tt = -eps1 * eps1 * (p11 + p12) / r_disk;
    let pe_int_exact = EPS0 * d_eps_tt * v_core;
    let g_om_pe_exact = -omega_opt * pe_int_exact / (2.0 * u_opt_exact);

    // Moving boundary on r = R_disk (area = 2 * pi * R_disk * h): u . n = +1, E_par = E_theta = 1
    let mb_int_exact = EPS0 * (eps1 - eps2) * (2.0 * PI * r_disk * h);
    let g_om_mb_exact = -omega_opt * mb_int_exact / (2.0 * u_opt_exact);

    // Expanding radius increases disk cavity volume => red-shift => G_OM < 0 (for positive (eps1 - eps2) moving boundary!)
    assert!(rep.g_om_mb_rad_s_per_m < 0.0, "expected physical red-shift G_OM_MB < 0, got {}", rep.g_om_mb_rad_s_per_m);
    assert!((rep.m_eff_kg - m_eff_exact).abs() / m_eff_exact < 1e-12);
    assert!((rep.g_pe_hz - (g_om_pe_exact * x_zpf_exact) / (2.0 * PI)).abs() / rep.g_pe_hz.abs() < 1e-12);
    assert!((rep.g_mb_hz - (g_om_mb_exact * x_zpf_exact) / (2.0 * PI)).abs() / rep.g_mb_hz.abs() < 1e-12);
}

#[test]
fn axisym_ring_m2m_backward_matches_explicit_stokes_and_enforces_guardrails() {
    // Axisymmetric annulus r in [4 um, 5 um], z in [-0.125 um, 0.125 um]:
    // Nonzero (E_r, E_theta, E_z) and complex (u_r, u_theta, u_z), pump m_p = 50, M = 100 (= 2*m_p).
    // Verify:
    // 1. Single-solve `scattering: Backward` matches explicit `optomechanics_with_stokes_meshes` with m_s = -50
    //    and E_theta -> -E_theta to < 1e-12 (exercising -j M / r strain terms!).
    // 2. Azimuthal phase-matching mismatch (m_p = 50, m_s = 50, M = 100 with Forward) returns an error mentioning `backward`.
    // 3. Reciprocity guard rejects single-solve Backward when eps_xy != 0.
    // 4. `average_photoelastic_about_z` preserves isotropic tensors and rotationally averages cubic Si exactly.
    let (r0, r1, h) = (4.0e-6, 5.0e-6, 0.25e-6);
    let f_opt = C0 / 1.55e-6;
    let f_mech = 18.0e9;
    let m_p = 50_i64;
    let m_mech = 100_i64;
    let (eps_r, rho) = (12.25, 2329.0);
    let pe_iso = isotropic_pe(-0.094, 0.017, -0.051);

    let mesh = rect_2d_mesh(r0, r1, -0.5 * h, 0.5 * h, 4, 2, None);
    let disc = discretise(&mesh).unwrap();
    let order = 2usize;
    let nloc = disc.nloc(order);
    let n = disc.n_cells() * nloc;

    let make_opt = |m_order: i64, etheta_sign: f64| SolveResult {
        physics: "ems".into(),
        study: "axisymmetric_modes".into(),
        order: order as u8,
        dim: 2,
        dofs: disc.n_dofs(order),
        seconds: 0.0,
        solutions: vec![Solution {
            label: format!("m={m_order}"),
            value: Some(f_opt),
            cell_fields: vec![
                CellField {
                    name: "Ex".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![0.8; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ey".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![],
                    im: vec![0.4 * etheta_sign; n],
                    sample_order: None,
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![0.25; n],
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        scalars: vec![
            ("azimuthal_order".into(), Scalar::Num(m_order as f64)),
            ("v_g 1 (m/s)".into(), Scalar::Num(1.2e8)),
        ],
        ..Default::default()
    };

    let pump_res = make_opt(m_p, 1.0);
    let stokes_res = make_opt(-m_p, -1.0);

    let mut ur = Vec::with_capacity(n);
    for ci in 0..disc.n_cells() {
        for r_n in cell_node_r_coords(&disc, ci) {
            ur.push((r_n - r0) / (r1 - r0));
        }
    }
    let mech_res = SolveResult {
        physics: "sms".into(),
        study: "axisymmetric_eigenfrequency".into(),
        order: order as u8,
        dim: 2,
        dofs: disc.n_dofs(order),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "M=100".into(),
            value: Some(f_mech),
            cell_fields: vec![
                CellField { name: "ux".into(), unit: "m".into(), nloc, re: ur, im: vec![], sample_order: None },
                CellField {
                    name: "uy".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![],
                    im: vec![0.35; n],
                    sample_order: None,
                },
                CellField {
                    name: "uz".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![0.15; n],
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        scalars: vec![("azimuthal_order".into(), Scalar::Num(m_mech as f64))],
        ..Default::default()
    };

    let mut opts = OptomechanicsOptions {
        scattering: ScatteringDirection::Backward,
        opt_domain_names: BTreeMap::from([(1, "si".into())]),
        mech_domain_names: BTreeMap::from([(1, "si".into())]),
        ..Default::default()
    };
    opts.domain_materials
        .insert("si".into(), OptomechanicsDomainMat { eps_r: iso_tensor(eps_r), photoelastic: Some(pe_iso), rho });

    let rep_single = optomechanics_with_meshes(&mesh, &pump_res, &mesh, &mech_res, &opts).unwrap();
    let opts_stokes = OptomechanicsOptions { scattering: ScatteringDirection::Forward, ..opts.clone() };
    let rep_pair =
        optomechanics_with_stokes_meshes(&mesh, &pump_res, Some((&mesh, &stokes_res)), &mesh, &mech_res, &opts_stokes)
            .unwrap();

    assert_eq!(rep_single.optical_azimuthal_order, Some(50));
    assert_eq!(rep_single.stokes_azimuthal_order, Some(-50));
    assert_eq!(rep_single.mechanical_azimuthal_order, Some(100));
    assert!(rep_single.g_pe_abs_hz > 1.0);
    assert!((rep_single.g_pe_abs_hz - rep_pair.g_pe_abs_hz).abs() / rep_pair.g_pe_abs_hz < 1e-12);
    assert!((rep_single.g_0_abs_hz - rep_pair.g_0_abs_hz).abs() / rep_pair.g_0_abs_hz < 1e-12);
    assert!(
        (rep_single.sbs_gain_w_inv_m_inv.unwrap() - rep_pair.sbs_gain_w_inv_m_inv.unwrap()).abs()
            / rep_pair.sbs_gain_w_inv_m_inv.unwrap()
            < 1e-12
    );

    // 2. Azimuthal mismatch error check
    let err_mismatch =
        optomechanics_with_meshes(&mesh, &pump_res, &mesh, &mech_res, &opts_stokes).unwrap_err().to_string();
    assert!(err_mismatch.contains("backward"), "expected hint mentioning backward, got: {err_mismatch}");

    // 3. Reciprocity guard for tilted permittivity eps_xy != 0
    let mut opts_tilt = opts.clone();
    opts_tilt.domain_materials.get_mut("si").unwrap().eps_r = [[12.0, 0.5, 0.0], [0.5, 12.0, 0.0], [0.0, 0.0, 12.0]];
    let err_tilt = optomechanics_with_meshes(&mesh, &pump_res, &mesh, &mech_res, &opts_tilt).unwrap_err().to_string();
    assert!(
        err_tilt.contains("non-zero") || err_tilt.contains("stokes"),
        "expected reciprocity guard error: {err_tilt}"
    );

    // 4. `average_photoelastic_about_z` mathematical invariants
    let p_cubic = isotropic_pe(-0.094, 0.017, -0.051);
    let mut p_aniso = p_cubic;
    // Cubic m-3m has c_ani where p44 != (p11 - p12)/2 (-0.051 vs -0.0555):
    let p_avg = average_photoelastic_about_z(&p_aniso);
    // Azimuthally averaged tensor must satisfy planar isotropy p_avg[5][5] == 0.5 * (p_avg[0][0] - p_avg[0][1])!
    let planar_iso_diff = (p_avg[5][5] - 0.5 * (p_avg[0][0] - p_avg[0][1])).abs();
    assert!(planar_iso_diff < 1e-13, "averaged p_66 must equal (p_rr - p_rtheta)/2, diff={planar_iso_diff:e}");
    // Wait: exact isotropic tensor (p44 = 0.5*(p11-p12)) is invariant under averaging:
    let p_exact_iso = isotropic_pe(0.121, 0.270, 0.5 * (0.121 - 0.270));
    let p_exact_iso_avg = average_photoelastic_about_z(&p_exact_iso);
    for i in 0..6 {
        for j in 0..6 {
            assert!((p_exact_iso[i][j] - p_exact_iso_avg[i][j]).abs() < 1e-14);
        }
    }
    let _ = &mut p_aniso;
}
