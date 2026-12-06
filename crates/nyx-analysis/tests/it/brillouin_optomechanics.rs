// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Analytical & closed-form verification suite for backward Brillouin scattering (`FR-BRI-1`)
//! and cylindrical axisymmetric optomechanics (`FR-BRI-2`, ADR 148) in `nyx-analysis::optomechanics`.

use femcore::linalg::csr::c;
use femcore::material::{iso_tensor, isotropic_stiffness, TempCurve};
use femcore::mesh::cells::{CellMesh, CellType};
use femcore::optical::{C0, EPS0};
use nyx_analysis::{
    average_electro_optic_about_z, average_photoelastic_about_z, compute_brillouin_phonon_heating,
    optomechanics_with_meshes, optomechanics_with_stokes_meshes, propagate_sbs_envelope, BrillouinHeatingParams,
    OptomechanicsDomainMat, OptomechanicsOptions, SbsPropagationParams, ScatteringDirection, HBAR,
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
        OptomechanicsDomainMat {
            eps_r: iso_tensor(eps_r),
            photoelastic: Some(isotropic_pe(p11, p12, p44)),
            rho,
            ..Default::default()
        },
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
        OptomechanicsDomainMat {
            eps_r: iso_tensor(eps_r),
            photoelastic: Some(isotropic_pe(p11, p12, p44)),
            rho,
            ..Default::default()
        },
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
        OptomechanicsDomainMat {
            eps_r: iso_tensor(eps1),
            photoelastic: Some(isotropic_pe(p11, p12, p44)),
            rho,
            ..Default::default()
        },
    );
    opts.domain_materials.insert(
        "clad".into(),
        OptomechanicsDomainMat { eps_r: iso_tensor(eps2), photoelastic: None, rho: 0.0, ..Default::default() },
    );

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
    opts.domain_materials.insert(
        "si".into(),
        OptomechanicsDomainMat { eps_r: iso_tensor(eps_r), photoelastic: Some(pe_iso), rho, ..Default::default() },
    );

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

#[test]
fn p9_14_waveguide_phase_matching_checks_q_expected_and_opt_out() {
    let (w, h, ly) = (2.0e-6, 1.5e-6, 1.0);
    let lambda0 = 1.55e-6;
    let f_opt = C0 / lambda0;
    let n_eff = 1.45_f64;
    let f_mech = 11.0e9;
    let q_expected = 2.0 * (2.0 * PI * f_opt * n_eff / C0);

    let mesh = rect_2d_mesh(-0.5 * w, 0.5 * w, -0.5 * h, 0.5 * h, 2, 2, None);
    let disc = discretise(&mesh).unwrap();
    let nloc = disc.nloc(2);
    let n = disc.n_cells() * nloc;

    let opt_res = SolveResult {
        physics: "ems".into(),
        study: "modes".into(),
        order: 2,
        dim: 2,
        dofs: disc.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "te0".into(),
            eigenvalue: Some([n_eff, 0.0]),
            cell_fields: vec![
                CellField {
                    name: "Ex".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![1.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ey".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        scalars: vec![("v_g 1 (m/s)".into(), Scalar::Num(C0 / n_eff))],
        ..Default::default()
    };
    let make_mech = |q_ac: f64| SolveResult {
        physics: "sms".into(),
        study: "modes".into(),
        order: 2,
        dim: 2,
        dofs: disc.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "ac".into(),
            value: Some(f_mech),
            cell_fields: vec![
                CellField {
                    name: "ux".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "uy".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![1.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "uz".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        scalars: vec![("wavevector".into(), Scalar::Num(q_ac))],
        ..Default::default()
    };

    let mut opts = OptomechanicsOptions {
        optical_freq_hz: Some(f_opt),
        length_m: ly,
        q_mech: Some(1000.0),
        scattering: ScatteringDirection::Backward,
        opt_domain_names: BTreeMap::from([(1, "silica".into())]),
        mech_domain_names: BTreeMap::from([(1, "silica".into())]),
        ..Default::default()
    };
    opts.domain_materials.insert(
        "silica".into(),
        OptomechanicsDomainMat {
            eps_r: iso_tensor(n_eff * n_eff),
            photoelastic: Some(isotropic_pe(0.121, 0.270, 0.5 * (0.121 - 0.270))),
            rho: 2203.0,
            ..Default::default()
        },
    );

    let rep_bad = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &make_mech(0.0), &opts).unwrap();
    assert!(!rep_bad.phase_matched, "expected phase_matched=false when q_ac=0 vs backward 2*beta");
    let q_exp_got = rep_bad.q_expected_rad_per_m.expect("q_expected_rad_per_m");
    assert!((q_exp_got - q_expected).abs() / q_expected < 1e-12);
    assert!(
        rep_bad.warning.as_deref().is_some_and(|w| w.contains("phase-matching mismatch")),
        "expected phase-matching warning, got {:?}",
        rep_bad.warning
    );

    let mut opts_no_check = opts.clone();
    opts_no_check.check_phase_matching = false;
    let rep_suppressed = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &make_mech(0.0), &opts_no_check).unwrap();
    assert!(!rep_suppressed.phase_matched);
    assert!(
        !rep_suppressed.warning.as_deref().unwrap_or("").contains("phase-matching"),
        "check_phase_matching=false must suppress mismatch warning, got {:?}",
        rep_suppressed.warning
    );

    let rep_ok = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &make_mech(q_expected), &opts).unwrap();
    assert!(rep_ok.phase_matched);
    assert!(
        !rep_ok.warning.as_deref().unwrap_or("").contains("phase-matching"),
        "matched backward wavevector should emit no phase-matching warning, got {:?}",
        rep_ok.warning
    );
}

#[test]
fn ax_mech_10_11_14_vg_fallback_frequency_matching_and_stable_json_keys() {
    use std::collections::BTreeSet;

    let (r0, r1, h) = (4.0e-6, 5.0e-6, 0.25e-6);
    let f_opt = C0 / 1.55e-6;
    let f_mech = 18.0e9;
    let q_opt = 1.0e7;
    let (eps_r, rho) = (12.25, 2329.0);
    let pe_iso = isotropic_pe(-0.094, 0.017, -0.051);

    let mesh = rect_2d_mesh(r0, r1, -0.5 * h, 0.5 * h, 3, 2, None);
    let disc = discretise(&mesh).unwrap();
    let nloc = disc.nloc(2);
    let n = disc.n_cells() * nloc;

    let make_axisym_opt = |f_re: f64, m_order: i64, etheta_sign: f64| SolveResult {
        physics: "ems".into(),
        study: "axisymmetric_modes".into(),
        order: 2,
        dim: 2,
        dofs: disc.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: format!("m={m_order}"),
            value: Some(f_re),
            eigenvalue: Some([f_re, -f_re / (2.0 * q_opt)]),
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
        // Deliberately omit `v_g`/`n_g` scalars to exercise AX-MECH-10 azimuthal fallback.
        scalars: vec![("azimuthal_order".into(), Scalar::Num(m_order as f64))],
        ..Default::default()
    };

    let pump_res = make_axisym_opt(f_opt, 50, 1.0);
    let stokes_res_matched = make_axisym_opt(f_opt - f_mech, -50, -1.0);
    let mech_res = SolveResult {
        physics: "sms".into(),
        study: "axisymmetric_eigenfrequency".into(),
        order: 2,
        dim: 2,
        dofs: disc.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "M=100".into(),
            value: Some(f_mech),
            cell_fields: vec![
                CellField {
                    name: "ux".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![1.0; n],
                    im: vec![],
                    sample_order: None,
                },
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
        scalars: vec![("azimuthal_order".into(), Scalar::Num(100.0))],
        ..Default::default()
    };

    let mut opts_back = OptomechanicsOptions {
        scattering: ScatteringDirection::Backward,
        q_mech: Some(1000.0),
        opt_domain_names: BTreeMap::from([(1, "si".into())]),
        mech_domain_names: BTreeMap::from([(1, "si".into())]),
        ..Default::default()
    };
    opts_back.domain_materials.insert(
        "si".into(),
        OptomechanicsDomainMat { eps_r: iso_tensor(eps_r), photoelastic: Some(pe_iso), rho, ..Default::default() },
    );

    // [AX-MECH-10] & [AX-MECH-11]: degenerate pump/stokes still emits sbs_gain via vg fallback and flags frequency_matched=false
    let rep_back = optomechanics_with_meshes(&mesh, &pump_res, &mesh, &mech_res, &opts_back).unwrap();
    assert!(
        rep_back.sbs_gain_w_inv_m_inv.is_some_and(|g| g > 0.0 && g.is_finite()),
        "expected azimuthal vg fallback gain"
    );
    assert!(rep_back.phase_matched);
    assert!(!rep_back.frequency_matched, "degenerate f_pump==f_stokes should not be frequency_matched");
    assert!((rep_back.freq_detuning_hz - f_mech).abs() < 1e-3);
    assert!(rep_back.freq_detuning_over_linewidth.is_some_and(|r| r > 1.0));

    // Resonant pump - stokes == f_mech is frequency_matched
    let opts_fwd = OptomechanicsOptions { scattering: ScatteringDirection::Forward, ..opts_back.clone() };
    let rep_res = optomechanics_with_stokes_meshes(
        &mesh,
        &pump_res,
        Some((&mesh, &stokes_res_matched)),
        &mesh,
        &mech_res,
        &opts_fwd,
    )
    .unwrap();
    assert!(rep_res.frequency_matched, "resonant f_pump - f_stokes = f_mech must set frequency_matched=true");
    assert!(rep_res.freq_detuning_over_linewidth.is_some_and(|r| r < 1e-9));

    // [AX-MECH-14]: 2D waveguide forward, 2D axisym backward, and 3D cavity produce identical JSON key sets
    let keys_of =
        |v: serde_json::Value| -> BTreeSet<String> { v.as_object().expect("JSON object").keys().cloned().collect() };
    let wg_pump = SolveResult {
        physics: "ems".into(),
        study: "modes".into(),
        order: 2,
        dim: 2,
        dofs: disc.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "wg".into(),
            eigenvalue: Some([1.45, 0.0]),
            cell_fields: pump_res.solutions[0].cell_fields.clone(),
            ..Default::default()
        }],
        scalars: vec![("v_g 1 (m/s)".into(), Scalar::Num(C0 / 1.45))],
        ..Default::default()
    };
    let wg_mech = SolveResult {
        physics: "sms".into(),
        study: "modes".into(),
        order: 2,
        dim: 2,
        dofs: disc.n_dofs(2),
        seconds: 0.0,
        solutions: mech_res.solutions.clone(),
        scalars: vec![("wavevector".into(), Scalar::Num(0.0))],
        ..Default::default()
    };
    let rep_wg = optomechanics_with_meshes(
        &mesh,
        &wg_pump,
        &mesh,
        &wg_mech,
        &OptomechanicsOptions { optical_freq_hz: Some(f_opt), length_m: 1.0, ..opts_fwd.clone() },
    )
    .unwrap();

    // Minimal 5-tet 3D unit cube cavity (positively oriented tets + 12 conforming boundary faces)
    let mut cm3 = CellMesh::<3>::new();
    cm3.points = vec![
        [0.0, 0.0, 0.0],
        [1e-6, 0.0, 0.0],
        [0.0, 1e-6, 0.0],
        [1e-6, 1e-6, 0.0],
        [0.0, 0.0, 1e-6],
        [1e-6, 0.0, 1e-6],
        [0.0, 1e-6, 1e-6],
        [1e-6, 1e-6, 1e-6],
    ];
    for mut tet in [[0, 1, 3, 5], [0, 3, 2, 6], [0, 5, 4, 6], [3, 5, 7, 6], [0, 3, 5, 6]] {
        let p = tet.map(|i| cm3.points[i as usize]);
        let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        let (a, b, cv) = (sub(p[1], p[0]), sub(p[2], p[0]), sub(p[3], p[0]));
        let det = a[0] * (b[1] * cv[2] - b[2] * cv[1]) - a[1] * (b[0] * cv[2] - b[2] * cv[0])
            + a[2] * (b[0] * cv[1] - b[1] * cv[0]);
        if det < 0.0 {
            tet.swap(2, 3);
        }
        cm3.push_cell(CellType::Tet, &tet, 1);
    }
    for tri in [
        [0, 1, 3],
        [0, 3, 2],
        [4, 5, 6],
        [5, 7, 6],
        [0, 2, 6],
        [0, 6, 4],
        [1, 3, 5],
        [3, 7, 5],
        [0, 1, 5],
        [0, 5, 4],
        [2, 3, 6],
        [3, 7, 6],
    ] {
        cm3.push_facet(&tri, 1);
    }
    let mesh3 = Mesh::D3(cm3);
    let disc3 = discretise(&mesh3).unwrap();
    let n3 = disc3.n_cells() * disc3.nloc(2);
    let cav_opt = SolveResult {
        physics: "ems".into(),
        study: "cavity".into(),
        order: 2,
        dim: 3,
        dofs: disc3.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "cav".into(),
            eigenvalue: Some([f_opt, -f_opt / (2.0 * q_opt)]),
            cell_fields: vec![
                CellField {
                    name: "Ex".into(),
                    unit: "V/m".into(),
                    nloc: disc3.nloc(2),
                    re: vec![1.0; n3],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ey".into(),
                    unit: "V/m".into(),
                    nloc: disc3.nloc(2),
                    re: vec![0.0; n3],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc: disc3.nloc(2),
                    re: vec![0.0; n3],
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        ..Default::default()
    };
    let cav_mech = SolveResult {
        physics: "sms".into(),
        study: "eigenfrequency".into(),
        order: 2,
        dim: 3,
        dofs: disc3.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "m0".into(),
            value: Some(f_mech),
            cell_fields: vec![
                CellField {
                    name: "ux".into(),
                    unit: "m".into(),
                    nloc: disc3.nloc(2),
                    re: vec![1.0; n3],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "uy".into(),
                    unit: "m".into(),
                    nloc: disc3.nloc(2),
                    re: vec![0.0; n3],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "uz".into(),
                    unit: "m".into(),
                    nloc: disc3.nloc(2),
                    re: vec![0.0; n3],
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        ..Default::default()
    };
    let rep_3d = optomechanics_with_meshes(&mesh3, &cav_opt, &mesh3, &cav_mech, &opts_fwd).unwrap();

    let k_back = keys_of(rep_back.to_json());
    assert_eq!(k_back, keys_of(rep_res.to_json()));
    assert_eq!(k_back, keys_of(rep_wg.to_json()));
    assert_eq!(k_back, keys_of(rep_3d.to_json()));
}

#[test]
fn l1_sbs_envelope_propagation_fsbs_logistic_bsbs_bvp_and_cascade() {
    let f_opt = C0 / 1.55e-6;
    let f_mech = 10.0e9;
    let omega_p = 2.0 * PI * f_opt;
    let omega_s = 2.0 * PI * (f_opt - f_mech);
    let omega_m = 2.0 * PI * f_mech;
    let g_b = 500.0;
    let length_m = 0.02;
    let p_p0 = 0.5;
    let p_s0 = 1.0e-3;

    // 1. Lossless Forward SBS two-wave analytic Manley-Rowe & logistic check
    let fsbs = propagate_sbs_envelope(&SbsPropagationParams {
        scattering: ScatteringDirection::Forward,
        g_b_w_inv_m_inv: g_b,
        length_m,
        pump_power_w: p_p0,
        stokes_power_w: p_s0,
        alpha_p_per_m: 0.0,
        alpha_s_per_m: 0.0,
        omega_pump: omega_p,
        omega_stokes: omega_s,
        stokes_orders: 1,
        cascade_seed_w: None,
        n_steps: 400,
    })
    .unwrap();
    assert!(fsbs.converged);
    let n_tot_0 = p_p0 / omega_p + p_s0 / omega_s;
    let p_p_end = *fsbs.pump_power_w.last().unwrap();
    let p_s_end = *fsbs.stokes_power_w.last().unwrap();
    let n_tot_end = p_p_end / omega_p + p_s_end / omega_s;
    assert!((n_tot_end - n_tot_0).abs() / n_tot_0 < 1e-10, "Manley-Rowe photon conservation violated");
    // Analytical logistic check (degenerate-frequency limit omega_p/omega_s ~ 1):
    let p_tot = p_p0 + p_s0;
    let r_exact = (p_s0 / p_p0) * (g_b * p_tot * length_m).exp();
    let p_s_analytic = p_tot * r_exact / (1.0 + r_exact);
    assert!((p_s_end - p_s_analytic).abs() / p_s_analytic < 1e-3, "FSBS P_s(L)={p_s_end} vs logistic {p_s_analytic}");
    let phonon_mr = (omega_m / omega_s) * (p_s_end - p_s0);
    assert!(
        (fsbs.total_phonon_power_w - phonon_mr).abs() / phonon_mr.max(1e-30) < 1e-5,
        "phonon power {} vs {}",
        fsbs.total_phonon_power_w,
        phonon_mr
    );

    // 2. Cascaded Forward SBS (`stokes_orders = 3`) populates second/third Stokes channels and conserves photons
    let casc = propagate_sbs_envelope(&SbsPropagationParams {
        scattering: ScatteringDirection::Forward,
        g_b_w_inv_m_inv: 800.0,
        length_m: 0.03,
        pump_power_w: 1.0,
        stokes_power_w: 1.0e-2,
        alpha_p_per_m: 0.0,
        alpha_s_per_m: 0.0,
        omega_pump: omega_p,
        omega_stokes: omega_s,
        stokes_orders: 3,
        cascade_seed_w: Some(1.0e-4),
        n_steps: 400,
    })
    .unwrap();
    assert_eq!(casc.cascade_powers_w.len(), 4);
    assert!(*casc.cascade_powers_w[2].last().unwrap() > 1.0e-3, "2nd Stokes order must grow in cascade");
    let sum_photons = |step: usize| -> f64 {
        (0..=3).map(|k| casc.cascade_powers_w[k][step] / (omega_p - (k as f64) * omega_m)).sum()
    };
    let ph0 = sum_photons(0);
    let ph_end = sum_photons(casc.y_m.len() - 1);
    assert!((ph_end - ph0).abs() / ph0 < 1e-8, "cascade Manley-Rowe photon sum mismatch: {ph0} vs {ph_end}");

    // 3. Backward SBS shooting-BVP converges cleanly under pump depletion and attaches to OptomechanicsReport
    let bsbs = propagate_sbs_envelope(&SbsPropagationParams {
        scattering: ScatteringDirection::Backward,
        g_b_w_inv_m_inv: 500.0,
        length_m: 0.05,
        pump_power_w: 0.25,
        stokes_power_w: 1.0e-3,
        alpha_p_per_m: 0.0,
        alpha_s_per_m: 0.0,
        omega_pump: omega_p,
        omega_stokes: omega_s,
        stokes_orders: 1,
        cascade_seed_w: None,
        n_steps: 200,
    })
    .unwrap();
    assert!(bsbs.converged && bsbs.bvp_residual < 1e-9, "BSBS BVP did not converge: {:?}", bsbs.bvp_residual);
    let bs_dp_p = (bsbs.pump_power_w[0] - *bsbs.pump_power_w.last().unwrap()) / omega_p;
    let bs_dp_s = (bsbs.stokes_power_w[0] - *bsbs.stokes_power_w.last().unwrap()) / omega_s;
    assert!((bs_dp_p - bs_dp_s).abs() / bs_dp_p.max(1e-30) < 1e-6);
    assert!(bsbs.stokes_power_w[0] > *bsbs.stokes_power_w.last().unwrap());

    // Integration via OptomechanicsOptions
    let mesh = rect_2d_mesh(-1e-6, 1e-6, -0.75e-6, 0.75e-6, 2, 2, Some(2e-6));
    let disc = discretise(&mesh).unwrap();
    let nloc = disc.nloc(2);
    let n = disc.n_cells() * nloc;
    let n_eff = 1.45;
    let q_exp = 2.0 * (2.0 * PI * f_opt * n_eff / C0);
    let opt_res = SolveResult {
        physics: "ems".into(),
        study: "modes".into(),
        order: 2,
        dim: 2,
        dofs: disc.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "te0".into(),
            eigenvalue: Some([n_eff, 0.0]),
            cell_fields: vec![
                CellField {
                    name: "Ex".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![1.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ey".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        scalars: vec![("v_g 1 (m/s)".into(), Scalar::Num(C0 / n_eff))],
        ..Default::default()
    };
    let mech_res = SolveResult {
        physics: "sms".into(),
        study: "modes".into(),
        order: 2,
        dim: 2,
        dofs: disc.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "ac".into(),
            value: Some(f_mech),
            cell_fields: vec![
                CellField {
                    name: "ux".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "uy".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![1.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "uz".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        scalars: vec![("wavevector".into(), Scalar::Num(q_exp))],
        ..Default::default()
    };
    let mut opts = OptomechanicsOptions {
        optical_freq_hz: Some(f_opt),
        q_mech: Some(1000.0),
        scattering: ScatteringDirection::Backward,
        opt_domain_names: BTreeMap::from([(1, "core".into()), (2, "clad".into())]),
        mech_domain_names: BTreeMap::from([(1, "core".into())]),
        propagation_length_m: Some(0.05),
        pump_power_w: Some(0.5),
        stokes_power_w: Some(1.0e-4),
        ..Default::default()
    };
    opts.domain_materials.insert(
        "core".into(),
        OptomechanicsDomainMat {
            eps_r: iso_tensor(n_eff * n_eff),
            photoelastic: Some(isotropic_pe(0.121, 0.270, 0.5 * (0.121 - 0.270))),
            rho: 2203.0,
            ..Default::default()
        },
    );
    let rep = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &mech_res, &opts).unwrap();
    let prop = rep.propagation.as_ref().expect("OptomechanicsReport.propagation must be populated");
    assert!(prop.stokes_gain_db > 0.0 && rep.to_json()["propagation"]["converged"] == true);
}

#[test]
fn l2_piezo_pockels_indirect_eo_coupling_matches_analytic() {
    let (w, h, ly) = (2.0e-6, 1.0e-6, 1.0);
    let n_ref = 2.2_f64;
    let eps_val = n_ref * n_ref;
    let r_13 = 10.0e-12_f64;
    let r_33 = 30.0e-12_f64;
    let e_p0 = 1.0e5_f64; // V/m for u_z = 1.0 m
    let rho = 4640.0_f64;
    let f_opt = C0 / 1.55e-6;
    let omega_opt = 2.0 * PI * f_opt;
    let f_mech = 5.0e9_f64;

    let mesh = rect_2d_mesh(0.0, w, 0.0, h, 2, 2, None);
    let disc = discretise(&mesh).unwrap();
    let nloc = disc.nloc(2);
    let n = disc.n_cells() * nloc;

    // Linear potential phi(x, z) = -E_p0 * z gives uniform E_piezo = (0, 0, E_p0) and zero strain S = 0.
    let mut phi_re = Vec::with_capacity(n);
    for ci in 0..disc.n_cells() {
        let v = disc.cell(ci);
        let z0 = disc.point(v[0] as usize)[1];
        let z1 = disc.point(v[1] as usize)[1];
        let z2 = disc.point(v[2] as usize)[1];
        let zs = [z0, z1, z2, 0.5 * (z0 + z1), 0.5 * (z0 + z2), 0.5 * (z1 + z2)];
        phi_re.extend(zs.into_iter().map(|z| -e_p0 * z));
    }

    let opt_res = SolveResult {
        physics: "ems".into(),
        study: "modes".into(),
        order: 2,
        dim: 2,
        dofs: disc.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "te0".into(),
            eigenvalue: Some([n_ref, 0.0]),
            cell_fields: vec![
                CellField {
                    name: "Ex".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![1.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ey".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        ..Default::default()
    };
    let mech_res = SolveResult {
        physics: "sms".into(),
        study: "modes".into(),
        order: 2,
        dim: 2,
        dofs: disc.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "pz".into(),
            value: Some(f_mech),
            cell_fields: vec![
                CellField {
                    name: "ux".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "uy".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "uz".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![1.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField { name: "phi".into(), unit: "V".into(), nloc, re: phi_re, im: vec![], sample_order: None },
            ],
            ..Default::default()
        }],
        scalars: vec![("wavevector".into(), Scalar::Num(0.0))],
        ..Default::default()
    };

    let mut r_mat = [[0.0; 3]; 6];
    r_mat[0][2] = r_13;
    r_mat[1][2] = r_13 * 0.6;
    r_mat[2][2] = r_33;

    // Verify azimuthal z-averaging of r_{Ik}
    let r_avg = average_electro_optic_about_z(&r_mat);
    assert!((r_avg[0][2] - 0.5 * (r_mat[0][2] + r_mat[1][2])).abs() < 1e-24);
    assert!((r_avg[1][2] - r_avg[0][2]).abs() < 1e-24);
    assert!((r_avg[2][2] - r_33).abs() < 1e-24);

    let mut opts = OptomechanicsOptions {
        optical_freq_hz: Some(f_opt),
        length_m: ly,
        q_mech: Some(1000.0),
        opt_domain_names: BTreeMap::from([(1, "ln".into())]),
        mech_domain_names: BTreeMap::from([(1, "ln".into())]),
        ..Default::default()
    };
    opts.domain_materials.insert(
        "ln".into(),
        OptomechanicsDomainMat {
            eps_r: iso_tensor(eps_val),
            photoelastic: None,
            electro_optic: Some(r_mat),
            rho,
            ..Default::default()
        },
    );

    let rep = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &mech_res, &opts).unwrap();
    let g_om_eo_expected = 0.5 * omega_opt * eps_val * r_13 * e_p0;
    assert!(
        (rep.g_om_eo_rad_s_per_m - g_om_eo_expected).abs() / g_om_eo_expected < 1e-10,
        "G_EO mismatch: got {}, expected {g_om_eo_expected}",
        rep.g_om_eo_rad_s_per_m
    );
    assert_eq!(rep.g_om_pe_rad_s_per_m, 0.0);
    assert!((rep.g_0_rad_s - rep.g_eo_rad_s).abs() < 1e-12 * rep.g_0_abs_rad_s);
    assert!(rep.to_json()["g_eo_abs_hz"].as_f64().unwrap() > 0.0);
}

#[test]
fn l4_pointwise_temperature_gradient_updates_optomechanics_integrals() {
    let (w, h, ly) = (2.0e-6, 1.0e-6, 1.0);
    let n_ref = 3.48_f64;
    let dn_dt = 1.8e-4_f64;
    let f_opt = C0 / 1.55e-6;
    let f_mech = 10.0e9_f64;
    let q_ac = 1.0e7_f64;

    let mesh = rect_2d_mesh(0.0, w, 0.0, h, 4, 2, Some(3.0e-6));
    let disc = discretise(&mesh).unwrap();
    let nloc = disc.nloc(2);
    let n = disc.n_cells() * nloc;

    let opt_res = SolveResult {
        physics: "ems".into(),
        study: "modes".into(),
        order: 2,
        dim: 2,
        dofs: disc.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "te0".into(),
            eigenvalue: Some([n_ref, 0.0]),
            cell_fields: vec![
                CellField {
                    name: "Ex".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![1.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ey".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        scalars: vec![("v_g 1 (m/s)".into(), Scalar::Num(C0 / n_ref))],
        ..Default::default()
    };
    let mech_res = SolveResult {
        physics: "sms".into(),
        study: "modes".into(),
        order: 2,
        dim: 2,
        dofs: disc.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "ac".into(),
            value: Some(f_mech),
            cell_fields: vec![
                CellField {
                    name: "ux".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "uy".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![1.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "uz".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        scalars: vec![("wavevector".into(), Scalar::Num(q_ac))],
        ..Default::default()
    };

    // Linear T(x) = 300 + 100 * (x / w) on vertices of core [0, w] -> spatial mean in core = 350 K
    let t_p1: Vec<f64> = (0..disc.n_points()).map(|i| 300.0 + 100.0 * (disc.point(i)[0] / w)).collect();
    let c6 = isotropic_stiffness(1.6e11, 0.22);
    let eta6 = isotropic_stiffness(1.0e-3, 0.0);
    let c_curve =
        TempCurve::Tabulated { t: vec![300.0, 400.0], values: vec![1.0, 0.8], t_ref: Some(300.0), source: vec![] };
    let v_curve = TempCurve::Tabulated {
        t: vec![300.0, 400.0],
        values: vec![1.0e-3, 3.0e-3],
        t_ref: Some(300.0),
        source: vec![],
    };

    let mut base_opts = OptomechanicsOptions {
        optical_freq_hz: Some(f_opt),
        length_m: ly,
        opt_domain_names: BTreeMap::from([(1, "si".into()), (2, "air".into())]),
        mech_domain_names: BTreeMap::from([(1, "si".into())]),
        temperature_k: Some(300.0),
        ..Default::default()
    };
    base_opts.domain_materials.insert(
        "si".into(),
        OptomechanicsDomainMat {
            eps_r: iso_tensor(n_ref * n_ref),
            photoelastic: Some(isotropic_pe(-0.09, 0.017, -0.05)),
            rho: 2329.0,
            c6: Some(c6),
            eta6: Some(eta6),
            loss_factor: 1.0e-4,
            t_ref_k: 300.0,
            dn_dt_per_k: Some(dn_dt),
            c_temp_curve: Some(c_curve),
            viscosity_temp_curve: Some(v_curve),
            ..Default::default()
        },
    );

    let rep_300 = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &mech_res, &base_opts).unwrap();
    let mut grad_opts = base_opts.clone();
    grad_opts.temperature_field = Some(t_p1.clone());
    grad_opts.opt_temperature_field = Some(t_p1);
    let rep_grad = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &mech_res, &grad_opts).unwrap();

    // T_eff on uniform u(x) over [0, w] equals 350 K
    assert!((rep_grad.t_eff_k.unwrap() - 350.0).abs() < 1e-6, "T_eff = {:?}", rep_grad.t_eff_k);
    // Higher temperature softens c(T) and doubles viscosity -> lower Q_visc (which also becomes q_mech via viscous_intrinsic!)
    assert!(rep_grad.q_visc.unwrap() < rep_300.q_visc.unwrap(), "Q_visc should drop under heating");
    assert_eq!(rep_grad.q_mech_source, "viscous_intrinsic");
    // Positive dn/dT increases eps(T) across core -> larger U_opt and shifted G_PE
    assert!(rep_grad.u_opt_j > rep_300.u_opt_j, "U_opt must increase under positive dn/dT");
    assert!(
        (rep_grad.g_om_pe_rad_s_per_m - rep_300.g_om_pe_rad_s_per_m).abs() > 1e-6 * rep_300.g_om_pe_rad_s_per_m.abs()
    );
}

#[test]
fn l5_3d_bloch_strain_and_3d_cavity_phonon_heating() {
    let n_ref = 1.45_f64;
    let p11 = 0.121_f64;
    let p12 = 0.270_f64;
    let rho = 2203.0_f64;
    let f_opt = C0 / 1.55e-6;
    let omega_opt = 2.0 * PI * f_opt;
    let f_mech = 10.0e9_f64;
    let omega_mech = 2.0 * PI * f_mech;
    let q_opt = 1.0e4_f64;
    let q_y = 2.0e7_f64;

    let mut cm3 = CellMesh::<3>::new();
    cm3.points = vec![
        [0.0, 0.0, 0.0],
        [1e-6, 0.0, 0.0],
        [0.0, 1e-6, 0.0],
        [1e-6, 1e-6, 0.0],
        [0.0, 0.0, 1e-6],
        [1e-6, 0.0, 1e-6],
        [0.0, 1e-6, 1e-6],
        [1e-6, 1e-6, 1e-6],
    ];
    for mut tet in [[0, 1, 3, 5], [0, 3, 2, 6], [0, 5, 4, 6], [3, 5, 7, 6], [0, 3, 5, 6]] {
        let p = tet.map(|i| cm3.points[i as usize]);
        let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        let (a, b, cv) = (sub(p[1], p[0]), sub(p[2], p[0]), sub(p[3], p[0]));
        let det = a[0] * (b[1] * cv[2] - b[2] * cv[1]) - a[1] * (b[0] * cv[2] - b[2] * cv[0])
            + a[2] * (b[0] * cv[1] - b[1] * cv[0]);
        if det < 0.0 {
            tet.swap(2, 3);
        }
        cm3.push_cell(CellType::Tet, &tet, 1);
    }
    for tri in [
        [0, 1, 3],
        [0, 3, 2],
        [4, 5, 6],
        [5, 7, 6],
        [0, 2, 6],
        [0, 6, 4],
        [1, 3, 5],
        [3, 7, 5],
        [0, 1, 5],
        [0, 5, 4],
        [2, 3, 6],
        [3, 7, 6],
    ] {
        cm3.push_facet(&tri, 1);
    }
    let mesh3 = Mesh::D3(cm3);
    let disc3 = discretise(&mesh3).unwrap();
    let nloc = disc3.nloc(2);
    let n3 = disc3.n_cells() * nloc;

    let cav_opt = SolveResult {
        physics: "ems".into(),
        study: "cavity".into(),
        order: 2,
        dim: 3,
        dofs: disc3.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "cav".into(),
            eigenvalue: Some([f_opt, -f_opt / (2.0 * q_opt)]),
            cell_fields: vec![
                CellField {
                    name: "Ex".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![1.0; n3],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ey".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![0.0; n3],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![0.0; n3],
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        ..Default::default()
    };
    let q_mech = 500.0_f64;
    let cav_mech = SolveResult {
        physics: "sms".into(),
        study: "eigenfrequency".into(),
        order: 2,
        dim: 3,
        dofs: disc3.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "m0".into(),
            eigenvalue: Some([f_mech, f_mech / (2.0 * q_mech)]),
            cell_fields: vec![
                CellField {
                    name: "ux".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![0.0; n3],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "uy".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![1.0; n3],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "uz".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![0.0; n3],
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        ..Default::default()
    };

    let c6 = isotropic_stiffness(7.3e10, 0.17);
    let mut opts = OptomechanicsOptions {
        opt_domain_names: BTreeMap::from([(1, "si".into())]),
        mech_domain_names: BTreeMap::from([(1, "si".into())]),
        temperature_k: Some(300.0),
        ..Default::default()
    };
    opts.domain_materials.insert(
        "si".into(),
        OptomechanicsDomainMat {
            eps_r: iso_tensor(n_ref * n_ref),
            photoelastic: Some(isotropic_pe(p11, p12, 0.5 * (p11 - p12))),
            rho,
            c6: Some(c6),
            loss_factor: 1.0 / 1000.0,
            ..Default::default()
        },
    );

    // Without 3D Bloch wavevector: uniform u has zero strain
    let rep_q0 = optomechanics_with_meshes(&mesh3, &cav_opt, &mesh3, &cav_mech, &opts).unwrap();
    assert!(rep_q0.g_pe_abs_hz < 1e-6);

    // With Bloch wavevector q_3d = [0, q_y, 0]: |G_PE| = 0.5 * omega * n^2 * p12 * q_y
    opts.bloch_wavevector_rad_per_m = Some([0.0, q_y, 0.0]);
    let rep = optomechanics_with_meshes(&mesh3, &cav_opt, &mesh3, &cav_mech, &opts).unwrap();
    let g_om_pe_expected = 0.5 * omega_opt * n_ref * n_ref * p12 * q_y;
    let g_pe_abs_rad_s = 2.0 * PI * rep.g_pe_abs_hz;
    let g_om_pe_got = g_pe_abs_rad_s / rep.x_zpf_m;
    assert!(
        (g_om_pe_got - g_om_pe_expected).abs() / g_om_pe_expected < 1e-6,
        "3D Bloch |G_PE| mismatch: got {g_om_pe_got}, expected {g_om_pe_expected}"
    );
    let kappa_opt = 2.0 * PI * (f_opt / q_opt);
    let gamma_b = omega_mech / q_mech;
    let g_0 = 2.0 * PI * rep.g_0_abs_hz;
    let c0_expected = (4.0 * g_0 * g_0) / (kappa_opt * gamma_b);
    assert!((rep.cooperativity_c0.unwrap() - c0_expected).abs() / c0_expected < 1e-8);

    // 3D cavity Brillouin phonon heating matches P_raw = hbar * Omega * (4 g_0^2 / Gamma_B) * n_p * n_s * f_visc
    let p_p = 1.0e-3;
    let p_s = 1.0e-6;
    let hf = compute_brillouin_phonon_heating(
        &mesh3,
        &cav_opt,
        None,
        &mesh3,
        &cav_mech,
        &opts,
        &BrillouinHeatingParams { pump_power_w: p_p, stokes_power_w: p_s, ..Default::default() },
    )
    .unwrap();
    assert!(hf.p_sbs_w_per_m.is_none() && hf.p_heat_w_per_m.is_none());
    let n_p = p_p / (HBAR * omega_opt * kappa_opt);
    let n_s = p_s / (HBAR * omega_opt * kappa_opt);
    let p_sbs_expected = HBAR * omega_mech * (4.0 * g_0 * g_0 / gamma_b) * n_p * n_s;
    let f_visc_expected = (q_mech / hf.q_visc.unwrap()).clamp(0.0, 1.0);
    assert!((hf.p_sbs_w - p_sbs_expected).abs() / p_sbs_expected < 1e-6);
    assert!((hf.p_heat_w - f_visc_expected * p_sbs_expected).abs() / hf.p_heat_w < 1e-6);

    // Anti-Stokes cooling cap scales linearly with n_acoustic_modes under saturation
    let h_cool_1 = compute_brillouin_phonon_heating(
        &mesh3,
        &cav_opt,
        None,
        &mesh3,
        &cav_mech,
        &opts,
        &BrillouinHeatingParams {
            pump_power_w: 1.0,
            stokes_power_w: 0.5,
            anti_stokes: true,
            n_acoustic_modes: Some(1.0),
            ..Default::default()
        },
    )
    .unwrap();
    let h_cool_3 = compute_brillouin_phonon_heating(
        &mesh3,
        &cav_opt,
        None,
        &mesh3,
        &cav_mech,
        &opts,
        &BrillouinHeatingParams {
            pump_power_w: 1.0,
            stokes_power_w: 0.5,
            anti_stokes: true,
            n_acoustic_modes: Some(3.0),
            ..Default::default()
        },
    )
    .unwrap();
    assert!(h_cool_1.p_sbs_w < 0.0);
    assert!((h_cool_3.p_sbs_w / h_cool_1.p_sbs_w - 3.0).abs() < 1e-6);
}

#[test]
fn l6_oblique_anisotropic_mb_schur_jump_and_missing_cladding_warning() {
    let (w_core, w_tot, h, ly) = (0.5e-6, 1.0e-6, 1.0e-6, 1.0);
    let f_opt = C0 / 1.55e-6;
    let omega_opt = 2.0 * PI * f_opt;
    let f_mech = 10.0e9_f64;
    let rho = 2200.0_f64;

    // 2-domain mesh: dom 1 (core) x in [0, 0.5 um], dom 2 (air cladding) x in [0.5 um, 1.0 um]
    let mesh = rect_2d_mesh(0.0, w_core, 0.0, h, 2, 2, Some(w_tot));
    let disc = discretise(&mesh).unwrap();
    let nloc = disc.nloc(2);
    let n = disc.n_cells() * nloc;

    // Anisotropic core eps1 with oblique xz coupling: [[5, 0, 2], [0, 4, 0], [2, 0, 5]], cladding eps2 = 1.
    // Continuous tangential Ez = 0.5 and continuous normal Dx/eps0 = 5*1 + 2*0.5 = 6.0 (Ex_clad = 6.0)!
    let eps1 = [[5.0, 0.0, 2.0], [0.0, 4.0, 0.0], [2.0, 0.0, 5.0]];
    let mut ex_re = Vec::with_capacity(n);
    for ci in 0..disc.n_cells() {
        let val = if disc.cell_labels[ci] == 1 { 1.0 } else { 6.0 };
        ex_re.extend(std::iter::repeat_n(val, nloc));
    }
    let opt_res = SolveResult {
        physics: "ems".into(),
        study: "modes".into(),
        order: 2,
        dim: 2,
        dofs: disc.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "aniso".into(),
            eigenvalue: Some([1.8, 0.0]),
            cell_fields: vec![
                CellField { name: "Ex".into(), unit: "V/m".into(), nloc, re: ex_re, im: vec![], sample_order: None },
                CellField {
                    name: "Ey".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![0.5; n],
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        ..Default::default()
    };
    let mech_res = SolveResult {
        physics: "sms".into(),
        study: "modes".into(),
        order: 2,
        dim: 2,
        dofs: disc.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "ux".into(),
            value: Some(f_mech),
            cell_fields: vec![
                CellField {
                    name: "ux".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![1.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "uy".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "uz".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![0.0; n],
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        scalars: vec![("wavevector".into(), Scalar::Num(0.0))],
        ..Default::default()
    };
    let mut opts = OptomechanicsOptions {
        optical_freq_hz: Some(f_opt),
        length_m: ly,
        q_mech: Some(1000.0),
        opt_domain_names: BTreeMap::from([(1, "core".into()), (2, "air".into())]),
        mech_domain_names: BTreeMap::from([(1, "core".into())]),
        ..Default::default()
    };
    opts.domain_materials
        .insert("core".into(), OptomechanicsDomainMat { eps_r: eps1, photoelastic: None, rho, ..Default::default() });
    opts.domain_materials.insert("air".into(), OptomechanicsDomainMat { eps_r: iso_tensor(1.0), ..Default::default() });

    let rep = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &mech_res, &opts).unwrap();
    // Exact Schur surface density / EPS0 = (5 - 4/5 - 1)*0.25 + 2*(2/5)*0.5*6 - (1/5 - 1)*36 = 32.0
    let e_dens_1 = eps1[0][0] * 1.0 + 2.0 * eps1[0][2] * 0.5 + eps1[2][2] * 0.25;
    let e_dens_2 = 1.0 * 36.0 + 0.25;
    let u_opt_exact = EPS0 * ((w_core * h * ly) * e_dens_1 + ((w_tot - w_core) * h * ly) * e_dens_2);
    let mb_exact = EPS0 * (h * ly) * 32.0;
    let g_om_mb_expected = (omega_opt / (2.0 * u_opt_exact)) * mb_exact;
    assert!(
        (rep.g_om_mb_rad_s_per_m.abs() - g_om_mb_expected).abs() / g_om_mb_expected < 1e-8,
        "oblique Schur MB mismatch: got {}, expected {g_om_mb_expected}",
        rep.g_om_mb_rad_s_per_m
    );

    // Missing cladding mesh (only dom 1, active core cells > 0, interface_facets == 0) emits warning
    let core_mesh = rect_2d_mesh(0.0, w_core, 0.0, h, 2, 2, None);
    let core_disc = discretise(&core_mesh).unwrap();
    let nc_c = core_disc.n_cells() * core_disc.nloc(2);
    let core_opt = SolveResult {
        physics: "ems".into(),
        study: "modes".into(),
        order: 2,
        dim: 2,
        dofs: core_disc.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "c0".into(),
            eigenvalue: Some([1.8, 0.0]),
            cell_fields: vec![
                CellField {
                    name: "Ex".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![1.0; nc_c],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ey".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![0.0; nc_c],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![0.0; nc_c],
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        ..Default::default()
    };
    let core_mech = SolveResult {
        physics: "sms".into(),
        study: "modes".into(),
        order: 2,
        dim: 2,
        dofs: core_disc.n_dofs(2),
        seconds: 0.0,
        solutions: vec![Solution {
            label: "m0".into(),
            value: Some(f_mech),
            cell_fields: vec![
                CellField {
                    name: "ux".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![1.0; nc_c],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "uy".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![0.0; nc_c],
                    im: vec![],
                    sample_order: None,
                },
                CellField {
                    name: "uz".into(),
                    unit: "m".into(),
                    nloc,
                    re: vec![0.0; nc_c],
                    im: vec![],
                    sample_order: None,
                },
            ],
            ..Default::default()
        }],
        scalars: vec![("wavevector".into(), Scalar::Num(0.0))],
        ..Default::default()
    };
    let mut core_opts = OptomechanicsOptions {
        optical_freq_hz: Some(f_opt),
        length_m: ly,
        q_mech: Some(1000.0),
        opt_domain_names: BTreeMap::from([(1, "core".into())]),
        mech_domain_names: BTreeMap::from([(1, "core".into())]),
        ..Default::default()
    };
    core_opts.domain_materials.insert(
        "core".into(),
        OptomechanicsDomainMat {
            eps_r: eps1,
            photoelastic: Some(isotropic_pe(0.1, 0.2, -0.05)),
            rho,
            ..Default::default()
        },
    );
    let rep_no_clad = optomechanics_with_meshes(&core_mesh, &core_opt, &core_mesh, &core_mech, &core_opts).unwrap();
    assert_eq!(rep_no_clad.interface_facets, 0);
    assert!(rep_no_clad.active_core_cells > 0);
    assert_eq!(rep_no_clad.g_mb_abs_hz, 0.0);
    assert!(
        rep_no_clad.warning.as_deref().is_some_and(|w| w.contains("g_MB = 0")),
        "expected missing-cladding g_MB=0 warning, got {:?}",
        rep_no_clad.warning
    );
}
