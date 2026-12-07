// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! End-to-end physics verification of split-term dispersive and radiative Quasinormal Modes (QNM)
//! in `nyx-ems`: Drude cavity (`\tilde{ω}`, complex `V_eff`, Purcell `F_P`), Sellmeier cavity,
//! open Lorentz slab with rational PML (Fabry–Pérot closed form + gain signed `Q < 0`),
//! cross-verification against Beyn contour integration (`< 1e-9`), and `0-ULP` thread determinism.
#[allow(unused_imports)]
use crate::common;

use femcore::linalg::contour::Ellipse;
use femcore::linalg::nep::{beyn_contour, BeynOptions};
use femcore::linalg::scalar::C64;
use femcore::props::{Pml, PmlDir, PmlProfile, PmlStabilization};
use nyx_ems::{
    assemble_dispersive_qnm, solve_dispersive_qnm, solve_dispersive_qnm_modes, DispersiveQnmConfig, DomainDispersion,
    Ems, Problem, Study,
};
use nyx_physics::{Ctx, Error, LabelResolver, MaterialAssign, Mesh, Physics, ProblemSpec, Scalar};
use serde_json::json;
use std::f64::consts::PI;

fn c(re: f64, im: f64) -> C64 {
    C64::new(re, im)
}

fn c0() -> f64 {
    299_792_458.0
}

fn newton_complex_root(mut z: C64, f: impl Fn(C64) -> C64) -> C64 {
    for _ in 0..40 {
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

#[test]
fn drude_pec_cavity_exact_omega_veff_purcell_and_beyn_match() {
    let (lx, ly, lz) = (0.03, 0.015, 0.02);
    let mesh = common::block(lx, ly, lz, 6, 1, 6);

    // TE_101 wave number and closed-form Drude root under e^{+j omega t}:
    // w^2 (1 - wp^2 / (w^2 - j gamma w)) = w_cav^2
    let k101 = ((PI / lx).powi(2) + (PI / lz).powi(2)).sqrt();
    let w_cav = c0() * k101;
    let wp = 2.0 * PI * 4.0e9;
    let gamma = 2.0 * PI * 0.4e9;
    let disp =
        DomainDispersion::DrudeLorentz { eps_inf: 1.0, plasma: wp, drude: Some([1.0, gamma]), lorentz: Vec::new() };
    let w_init = c((w_cav * w_cav + wp * wp).sqrt(), 0.25 * gamma);
    let w_exact = newton_complex_root(w_init, |w| w * w * disp.eval_scalar(w) - c(w_cav * w_cav, 0.0));
    assert!(w_exact.re > 0.0 && w_exact.im > 0.0, "expected passive decaying Drude root, got {w_exact}");

    let f_exact = w_exact.scale(1.0 / (2.0 * PI));
    let eps_w = disp.eval_scalar(w_exact);
    let deps_w = disp.deriv_scalar(w_exact);
    // Exact TE_101 complex mode volume including dispersive Brillouin/Sauvan factor (2*eps + w*eps')/(2*eps)
    let v_box = lx * ly * lz;
    let v_eff_exact = ((eps_w.scale(2.0) + w_exact * deps_w) / eps_w.scale(2.0)).scale(0.25 * v_box);
    let q_exact = w_exact.re / (2.0 * w_exact.im);
    let n_b = eps_w.sqrt().re.abs();
    let lam0 = c0() / f_exact.re;
    let fp_exact = (3.0 / (4.0 * PI * PI)) * (lam0 / n_b).powi(3) * (c(q_exact, 0.0) / v_eff_exact).re;

    let probe = [0.5 * lx, 0.5 * ly, 0.5 * lz];
    let mut prob = Problem::new(Study::Cavity { n_modes: 1, f_search: f_exact.re }, 2);
    prob.domain_dispersions.insert(1, disp);
    prob.dispersive_qnm = Some(DispersiveQnmConfig {
        radius_frac: 0.25,
        probe: Some(probe),
        dipole: Some([0.0, 1.0, 0.0]),
        nev_extra: 4,
        polish: true,
        rational_pml: true,
        nleigs_tol: 1e-11,
    });

    let asm = assemble_dispersive_qnm(&mesh, &prob).unwrap();
    let solved = solve_dispersive_qnm_modes(&mesh, &asm).unwrap();
    assert_eq!(solved.modes.len(), 1);
    let m = &solved.modes[0];

    let rel_w = (m.omega - w_exact).norm() / w_exact.norm();
    let rel_v = (m.v_eff - v_eff_exact).norm() / v_eff_exact.norm();
    let rel_fp = (m.purcell_fp - fp_exact).abs() / fp_exact.abs();
    assert!(rel_w < 0.005, "complex omega rel error {rel_w:.4e} >= 0.5%: got {} vs {}", m.omega, w_exact);
    assert!(rel_v < 0.01, "V_eff rel error {rel_v:.4e} >= 1%: got {} vs {}", m.v_eff, v_eff_exact);
    assert!(rel_fp < 0.01, "Purcell F_P rel error {rel_fp:.4e} >= 1%: got {} vs {}", m.purcell_fp, fp_exact);
    assert!(m.nonlinear_residual < 1e-10, "nonlinear residual {:.3e} >= 1e-10", m.nonlinear_residual);
    assert!(m.q_signed > 0.0 && !m.amplifying, "passive Drude mode must have signed Q > 0 and !amplifying");

    // Cross-check TOAR-NLEIGS vs Beyn contour on identical saddle-point NEP (< 1e-9)
    let contour = Ellipse::circle(m.omega, 0.04 * asm.omega_0);
    let mut bopts = BeynOptions::new(contour);
    bopts.nodes = 32;
    bopts.block = 4;
    bopts.moments = 3;
    let beyn = beyn_contour(&asm.saddle_nep, &bopts).unwrap();
    let closest = beyn.values.iter().map(|z| (*z - m.omega).norm() / m.omega.norm()).fold(f64::INFINITY, f64::min);
    assert!(closest < 1e-9, "TOAR-NLEIGS vs Beyn relative discrepancy {closest:.3e} >= 1e-9");
}

#[test]
fn sellmeier_and_lorentz_cavity_with_rational_pml_and_signed_q() {
    // (a) Sellmeier dielectric PEC cavity in NIR (n^2 = a + sum b_i lam^2 / (lam^2 - c_i))
    let (lx, ly, lz) = (0.8e-6, 0.4e-6, 0.6e-6);
    let mesh_s = common::block(lx, ly, lz, 4, 2, 3);
    let sellmeier = DomainDispersion::Sellmeier {
        a: 1.0,
        b: vec![0.6961663, 0.4079426, 0.8974794],
        c_m2: vec![(0.0684043e-6_f64).powi(2), (0.1162414e-6_f64).powi(2), (9.896161e-6_f64).powi(2)],
    };
    let k101 = ((PI / lx).powi(2) + (PI / lz).powi(2)).sqrt();
    let w_cav = c0() * k101;
    let w_s_init = c(w_cav / 1.445, 0.0);
    let w_s_exact = newton_complex_root(w_s_init, |w| w * w * sellmeier.eval_scalar(w) - c(w_cav * w_cav, 0.0));
    let mut p_sell = Problem::new(Study::Cavity { n_modes: 1, f_search: w_s_exact.re / (2.0 * PI) }, 2);
    p_sell.domain_dispersions.insert(1, sellmeier);
    p_sell.dispersive_qnm = Some(DispersiveQnmConfig::default());
    let asm_s = assemble_dispersive_qnm(&mesh_s, &p_sell).unwrap();
    let sol_s = solve_dispersive_qnm_modes(&mesh_s, &asm_s).unwrap();
    assert_eq!(sol_s.modes.len(), 1);
    let ms = &sol_s.modes[0];
    let rel_ws = (ms.omega - w_s_exact).norm() / w_s_exact.norm();
    assert!(rel_ws < 0.005, "Sellmeier omega rel error {rel_ws:.4e} >= 0.5%");
    assert!(ms.nonlinear_residual < 1e-10, "Sellmeier residual {:.3e}", ms.nonlinear_residual);

    let contour_s = Ellipse::circle(ms.omega, 0.04 * asm_s.omega_0);
    let mut bopts_s = BeynOptions::new(contour_s);
    bopts_s.nodes = 32;
    bopts_s.block = 4;
    bopts_s.moments = 3;
    let beyn_s = beyn_contour(&asm_s.saddle_nep, &bopts_s).unwrap();
    let closest_s =
        beyn_s.values.iter().map(|z| (*z - ms.omega).norm() / ms.omega.norm()).fold(f64::INFINITY, f64::min);
    assert!(closest_s < 1e-9, "Sellmeier TOAR-NLEIGS vs Beyn discrepancy {closest_s:.3e}");

    // (b) Open Lorentz dispersive slab radiating into air + rational PML (1D Fabry-Perot TE_10)
    // Domain 1: 0 < z < z_slab (Lorentz dielectric, eps ~ 9); Domain 2: z_slab < z < lz_tot (rational +z PML).
    let (lx_fp, ly_fp, z_slab, lz_tot) = (0.022, 0.0030, 0.0030, 0.0170);
    let mesh_fp = common::block_split_z(lx_fp, ly_fp, lz_tot, z_slab, 0.0028, 1);
    let lorentz = DomainDispersion::DrudeLorentz {
        eps_inf: 8.8,
        plasma: 2.0 * PI * 4.0e9,
        drude: None,
        lorentz: vec![[0.5, 2.0 * PI * 24.0e9, 2.0 * PI * 1.2e9]],
    };
    let kx = PI / lx_fp;
    let fp_fn = |w: C64| -> C64 {
        let k02 = (w / c0()) * (w / c0());
        let kz1 = (k02 * lorentz.eval_scalar(w) - c(kx * kx, 0.0)).sqrt();
        let kz2 = (k02 - c(kx * kx, 0.0)).sqrt();
        let kz2_out = if kz2.re < 0.0 { -kz2 } else { kz2 };
        kz1 * (kz1 * z_slab).cos() + c(0.0, 1.0) * kz2_out * (kz1 * z_slab).sin()
    };
    let w_fp_exact = newton_complex_root(c(2.0 * PI * 9.0e9, 2.0 * PI * 0.8e9), fp_fn);
    assert!(w_fp_exact.re > 2.0 * PI * 7.0e9 && w_fp_exact.im > 0.0, "bad FP guess: {w_fp_exact}");

    let mut p_fp0 = Problem::new(Study::Cavity { n_modes: 1, f_search: w_fp_exact.re / (2.0 * PI) }, 2);
    p_fp0.materials.set(1, "eps_r", 9.0);
    p_fp0.materials.set(2, "eps_r", 1.0);
    p_fp0.pmc = vec![]; // WR-type PEC walls on x=0,lx and y=0,ly support TE_10 (E_y constant in y) with zero perturbation!
    p_fp0.domain_dispersions.insert(1, lorentz);
    p_fp0.materials.pml.insert(
        2,
        Pml {
            z: PmlDir::Plus,
            strength: 2.5,
            order: 0.0,
            re: 1.0,
            profile: PmlProfile::KappaPolynomial { kappa_max: 1.0 },
            stabilization: PmlStabilization::Off,
            ..Default::default()
        },
    );
    p_fp0.dispersive_qnm = Some(DispersiveQnmConfig {
        radius_frac: 0.18,
        probe: Some([0.5 * lx_fp, 0.5 * ly_fp, 0.5 * z_slab]),
        dipole: Some([0.0, 1.0, 0.0]),
        nev_extra: 0,
        polish: true,
        rational_pml: true,
        nleigs_tol: 1e-11,
    });
    let asm_fp0 = assemble_dispersive_qnm(&mesh_fp, &p_fp0).unwrap();
    let sol_fp0 = solve_dispersive_qnm_modes(&mesh_fp, &asm_fp0).unwrap();
    assert!(!sol_fp0.modes.is_empty(), "expected order=0 open Lorentz+PML Fabry-Perot QNM");
    let mfp0 = sol_fp0
        .modes
        .iter()
        .min_by(|a, b| (a.omega - w_fp_exact).norm().total_cmp(&(b.omega - w_fp_exact).norm()))
        .unwrap();
    let rel_fp0 = (mfp0.omega - w_fp_exact).norm() / w_fp_exact.norm();
    assert!(rel_fp0 < 0.005, "order=0 Lorentz+PML Fabry-Perot QNM rel err {rel_fp0:.4e} >= 0.5%");
    assert!(mfp0.nonlinear_residual < 1e-10, "order=0 rational PML residual {:.3e}", mfp0.nonlinear_residual);
    assert!(mfp0.q_signed > 0.0 && !mfp0.amplifying);
    assert!(mfp0.v_eff.is_finite() && mfp0.purcell_fp.is_finite());

    // Also test graded polynomial rational PML (order = 2.0) + Beyn cross-check
    let mut p_fp = p_fp0.clone();
    p_fp.materials.pml.insert(
        2,
        Pml {
            z: PmlDir::Plus,
            strength: 8.0,
            order: 2.0,
            re: 1.0,
            profile: PmlProfile::KappaPolynomial { kappa_max: 1.0 },
            stabilization: PmlStabilization::Off,
            ..Default::default()
        },
    );
    let asm_fp = assemble_dispersive_qnm(&mesh_fp, &p_fp).unwrap();
    let sol_fp = solve_dispersive_qnm_modes(&mesh_fp, &asm_fp).unwrap();
    assert!(!sol_fp.modes.is_empty(), "expected open Lorentz+PML Fabry-Perot QNM");
    let mfp = sol_fp
        .modes
        .iter()
        .min_by(|a, b| (a.omega - w_fp_exact).norm().total_cmp(&(b.omega - w_fp_exact).norm()))
        .unwrap();
    let rel_fp = (mfp.omega - w_fp_exact).norm() / w_fp_exact.norm();
    assert!(
        rel_fp < 0.005,
        "Lorentz+PML Fabry-Perot QNM rel err {rel_fp:.4e} >= 0.5%: {} vs {}",
        mfp.omega,
        w_fp_exact
    );
    assert!(mfp.nonlinear_residual < 1e-10, "Lorentz+PML residual {:.3e}", mfp.nonlinear_residual);
    assert!(mfp.q_signed > 0.0 && !mfp.amplifying);
    assert!(mfp.v_eff.is_finite() && mfp.purcell_fp.is_finite());

    let contour_fp = Ellipse::circle(mfp.omega, 0.05 * asm_fp.omega_0);
    let mut bopts_fp = BeynOptions::new(contour_fp);
    bopts_fp.nodes = 32;
    bopts_fp.block = 4;
    bopts_fp.moments = 3;
    let beyn_fp = beyn_contour(&asm_fp.saddle_nep, &bopts_fp).unwrap();
    let closest_fp =
        beyn_fp.values.iter().map(|z| (*z - mfp.omega).norm() / mfp.omega.norm()).fold(f64::INFINITY, f64::min);
    assert!(closest_fp < 1e-9, "Lorentz+PML TOAR-NLEIGS vs Beyn discrepancy {closest_fp:.3e}");

    // (c) Amplifying gain medium (eps_r_im < 0 => eps = re + j|im| under e^{+j omega t}) -> signed Q < 0!
    let k101_gain = ((PI / 0.03_f64).powi(2) + (PI / 0.02_f64).powi(2)).sqrt();
    let f_gain_est = (c0() * k101_gain / 2.0) / (2.0 * PI);
    let mut p_gain = Problem::new(Study::Cavity { n_modes: 1, f_search: f_gain_est }, 2);
    p_gain.materials.set(1, "eps_r", 4.0);
    p_gain.materials.set(1, "eps_r_im", -0.25);
    p_gain.dispersive_qnm = Some(DispersiveQnmConfig::default());
    let mesh_gain = common::block(0.03, 0.015, 0.02, 3, 2, 2);
    let r_gain = solve_dispersive_qnm(&mesh_gain, &p_gain).unwrap();
    let f_im = r_gain
        .scalars
        .iter()
        .find_map(|(k, v)| (k == "f im 1 (Hz)").then_some(v))
        .and_then(|s| if let Scalar::Num(x) = s { Some(*x) } else { None })
        .unwrap();
    let q_signed = r_gain
        .scalars
        .iter()
        .find_map(|(k, v)| (k == "Q1").then_some(v))
        .and_then(|s| if let Scalar::Num(x) = s { Some(*x) } else { None })
        .unwrap();
    let amp_flag = r_gain
        .scalars
        .iter()
        .find_map(|(k, v)| (k == "QNM amplifying 1").then_some(v))
        .and_then(|s| if let Scalar::Num(x) = s { Some(*x) } else { None })
        .unwrap();
    assert!(f_im < 0.0, "amplifying mode must have Im(f) < 0 under e^{{+jwt}}, got {f_im}");
    assert!(q_signed < 0.0, "signed Q must preserve negative sign for amplifying modes, got {q_signed}");
    assert_eq!(amp_flag, 1.0, "QNM amplifying flag must be 1.0");
}

#[test]
fn dispersive_qnm_is_0_ulp_deterministic_across_threads() {
    let (lx, ly, lz) = (0.03, 0.015, 0.02);
    let mesh = common::block(lx, ly, lz, 4, 2, 3);
    let k101 = ((PI / lx).powi(2) + (PI / lz).powi(2)).sqrt();
    let f_search = ((k101 * c0()).powi(2) + (2.0 * PI * 4.0e9_f64).powi(2)).sqrt() / (2.0 * PI);
    let run_with_threads = |nt: usize| {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(nt).build().unwrap();
        pool.install(|| {
            let mut prob = Problem::new(Study::Cavity { n_modes: 1, f_search }, 2);
            prob.domain_dispersions.insert(
                1,
                DomainDispersion::DrudeLorentz {
                    eps_inf: 1.0,
                    plasma: 2.0 * PI * 4.0e9,
                    drude: Some([1.0, 2.0 * PI * 0.4e9]),
                    lorentz: Vec::new(),
                },
            );
            prob.dispersive_qnm = Some(DispersiveQnmConfig {
                probe: Some([0.5 * lx, 0.5 * ly, 0.5 * lz]),
                dipole: Some([0.0, 1.0, 0.0]),
                ..DispersiveQnmConfig::default()
            });
            let asm = assemble_dispersive_qnm(&mesh, &prob).unwrap();
            let s = solve_dispersive_qnm_modes(&mesh, &asm).unwrap();
            let m = &s.modes[0];
            (
                m.freq_hz.re.to_bits(),
                m.freq_hz.im.to_bits(),
                m.q_signed.to_bits(),
                m.v_eff.re.to_bits(),
                m.v_eff.im.to_bits(),
                m.purcell_fp.to_bits(),
                m.nonlinear_residual.to_bits(),
                s.basis_rank,
            )
        })
    };
    let t1 = run_with_threads(1);
    let t8 = run_with_threads(8);
    assert_eq!(t1, t8, "dispersive QNM outputs must be 0-ULP bitwise identical across 1 vs 8 threads");
}

struct BoxTable;
impl LabelResolver for BoxTable {
    fn domains(&self, r: &str) -> Result<Vec<i32>, Error> {
        match r {
            "core" => Ok(vec![1]),
            _ => Err(Error::invalid(format!("unknown region {r}"))),
        }
    }
    fn boundaries(&self, _s: &str) -> Result<Vec<i32>, Error> {
        Err(Error::invalid("no boundaries"))
    }
}

#[test]
fn dispersive_qnm_envelope_solve_via_ems_trait() {
    let mesh = common::block(0.03, 0.015, 0.02, 3, 2, 2);
    let exchange = Mesh::from_solver_mesh(&mesh).unwrap();
    let mut spec = ProblemSpec::new("ems", 2, "cavity");
    spec.study.params = json!({
        "n_modes": 1,
        "f_search": 4.5e9,
        "dispersive": true,
        "qnm_radius_frac": 0.25,
        "qnm_probe": [0.015, 0.0075, 0.01],
        "qnm_dipole": [0.0, 1.0, 0.0]
    });
    spec.materials
        .insert("core".into(), MaterialAssign::Props([("eps_r".into(), 4.0), ("eps_r_im".into(), 0.04)].into()));
    let mut ctx = Ctx::new(&BoxTable);
    let res = Ems.solve(&exchange, &spec, &mut ctx).unwrap();
    assert_eq!(res.study, "cavity");
    assert_eq!(res.solutions.len(), 1);
    assert!(res.scalars.iter().any(|(k, _)| k == "Q1"), "missing Q1 in {:?}", res.scalars);
    assert!(res.scalars.iter().any(|(k, _)| k == "QNM V_eff re 1 (m^3)"));
    assert!(res.scalars.iter().any(|(k, _)| k == "QNM Purcell F_P 1"));
    assert!(res.scalars.iter().any(|(k, _)| k == "QNM amplifying 1"));
    assert!(res.scalars.iter().any(|(k, _)| k == "QNM residual 1"));
}

#[test]
fn ax_1_axisym_drude_cavity_gradient_exactness_veff_and_determinism() {
    use femcore::testkit::rect;
    use nyx_ems::axisym::{
        assemble_axisym_dispersive_qnm, solve_axisym_dispersive_qnm, solve_axisym_dispersive_qnm_modes,
    };

    // Cylindrical Drude cavity r in [0, R], z in [0, h], pmc on r=0 (label 1 in rect), PEC on walls (2,3,4).
    // TM010 obeys omega^2 * eps(omega) = (chi_01 * c_0 / R)^2.
    let (r_max, h) = (0.04, 0.03);
    let chi_01 = 2.404_825_557_695_773;
    let mesh = rect(r_max, h, 8, 6);

    let eps_inf = 2.1;
    let wp = 2.0 * PI * 3.0e9;
    let gamma = 2.0 * PI * 0.25e9;
    let wc = c0() * chi_01 / r_max;
    let disp = DomainDispersion::DrudeLorentz { eps_inf, plasma: wp, drude: Some([1.0, gamma]), lorentz: Vec::new() };
    let eps_eval = |w: C64| -> C64 {
        let j = c(0.0, 1.0);
        c(eps_inf, 0.0) - c(wp * wp, 0.0) / (w * w - j * (w * gamma))
    };
    let w_guess = ((wc * wc + wp * wp) / eps_inf).sqrt();
    let w_exact = newton_complex_root(c(w_guess, 0.5 * gamma), |w| w * w * eps_eval(w) - c(wc * wc, 0.0));
    let f_exact = w_exact.scale(1.0 / (2.0 * PI));

    let mut prob = Problem::new(Study::AxisymmetricModes { f_search: f_exact.re, azimuthal_order: 0, n_modes: 1 }, 2);
    prob.pmc = vec![1];
    prob.domain_dispersions.insert(1, disp);
    prob.dispersive_qnm = Some(DispersiveQnmConfig {
        radius_frac: 0.25,
        probe: Some([0.0, 0.0, 0.5 * h]),
        dipole: Some([0.0, 0.0, 1.0]),
        ..DispersiveQnmConfig::default()
    });

    let asm = assemble_axisym_dispersive_qnm(&mesh, &prob).unwrap();
    assert!(asm.g_red.ncols() > 0 && asm.g_red.nrows() == asm.nred);
    // Exact de Rham nullspace verification: (T(w2)/c2 - T(w1)/c1) is proportional to K_phys, or K_0 * G_0 = 0
    // Verify saddle-point NEP eliminates static DC nullspace and K_phys * G_red = 0.
    let k_phys = &asm.phys_nep.terms[0].matrix;
    let g_col = femcore::periodic::ccsr_mul(k_phys, &asm.g_red);
    let max_kg = g_col.values().iter().fold(0.0_f64, |acc, v| acc.max(v.norm()));
    let max_k = k_phys.values().iter().fold(0.0_f64, |acc, v| acc.max(v.norm())).max(1e-30);
    assert!(max_kg / max_k < 1e-13, "discrete curl(grad phi) must vanish: rel={:.3e}", max_kg / max_k);

    let solved_a = solve_axisym_dispersive_qnm_modes(&mesh, &asm).unwrap();
    let solved_b = solve_axisym_dispersive_qnm_modes(&mesh, &asm).unwrap();
    assert_eq!(solved_a.modes.len(), 1);
    let m0 = &solved_a.modes[0];
    let rel_f = (m0.freq_hz - f_exact).norm() / f_exact.norm();
    assert!(rel_f < 2e-3, "axisym Drude TM010 QNM {:.6e} vs exact {:.6e} (rel {rel_f:.2e})", m0.freq_hz, f_exact);
    assert!(m0.q_signed > 0.0 && !m0.amplifying);
    assert!(m0.v_eff.re > 0.0 && m0.v_eff.norm().is_finite());
    assert!(m0.purcell_fp > 0.0 && m0.purcell_fp.is_finite());
    // 0-ULP determinism check
    assert_eq!(m0.freq_hz.re.to_bits(), solved_b.modes[0].freq_hz.re.to_bits());
    assert_eq!(m0.freq_hz.im.to_bits(), solved_b.modes[0].freq_hz.im.to_bits());

    // End-to-end solve_axisym_dispersive_qnm SolveResult check
    let res = solve_axisym_dispersive_qnm(&mesh, &prob).unwrap();
    assert_eq!(res.study, "axisymmetric_modes");
    assert_eq!(res.solutions.len(), 1);
    assert!(res.scalars.iter().any(|(k, _)| k == "QNM V_eff re 1 (m^3)"));
    assert!(res.scalars.iter().any(|(k, _)| k == "QNM Purcell F_P 1"));
    assert!(res.scalars.iter().any(|(k, _)| k == "E_meridian share 1"));
    assert!(res.solutions[0].fields.iter().any(|f| f.name == "|H|" && f.unit == "A/m"));

    // Verify m = 1 axisym dispersive QNM (with r = 0 regularized E_z = 0 & Psi = 0) also solves & satisfies K G_1 = 0
    let mut prob_m1 = prob.clone();
    prob_m1.pmc.clear();
    prob_m1.study = Study::AxisymmetricModes { f_search: 4.0e9, azimuthal_order: 1, n_modes: 1 };
    prob_m1.dispersive_qnm = Some(DispersiveQnmConfig {
        radius_frac: 0.35,
        probe: Some([0.5 * r_max, 0.0, 0.5 * h]),
        dipole: Some([0.0, 0.0, 1.0]),
        ..DispersiveQnmConfig::default()
    });
    let asm_m1 = assemble_axisym_dispersive_qnm(&mesh, &prob_m1).unwrap();
    let solved_m1 = solve_axisym_dispersive_qnm_modes(&mesh, &asm_m1).unwrap();
    assert!(!solved_m1.modes.is_empty(), "m=1 dispersive QNM should converge");
}

#[test]
fn ax_1_axisym_open_lorentz_with_rational_pml_and_amplifying_gain() {
    use nyx_ems::axisym::solve_axisym_dispersive_qnm;

    // Dielectric core + Lorentz dispersion (domain 1) inside air buffer (domain 2) and rational PML (domain 3)
    let r_rod = 0.04;
    let r_air = 0.08;
    let r_pml = 0.13;
    let h = 0.04;
    let mesh = common::parts_mesh(
        &[
            common::part(0.0, 0.0, r_rod, h, 1, Some(0.01)),
            common::part(r_rod, 0.0, r_air, h, 2, Some(0.01)),
            common::part(r_air, 0.0, r_pml, h, 3, Some(0.012)),
        ],
        0.012,
    );

    let wp = 2.0 * PI * 2.0e9;
    let w0 = 2.0 * PI * 2.5e9;
    let gamma = 2.0 * PI * 0.2e9;
    let pml_spec = Pml {
        coord: femcore::props::PmlCoord::Cartesian,
        x: PmlDir::Plus,
        strength: 4.0,
        order: 2.0,
        re: 1.0,
        profile: PmlProfile::KappaPolynomial { kappa_max: 1.0 },
        stabilization: PmlStabilization::Off,
        ..Pml::default()
    };

    // Seed search frequency directly on the open dielectric cylinder's static TM_010 QNM
    let mut p_seed = Problem::new(Study::AxisymmetricModes { f_search: 0.78e9, azimuthal_order: 0, n_modes: 1 }, 2);
    p_seed.materials.set(1, "eps_r", 9.6);
    p_seed.materials.set(2, "eps_r", 1.0);
    p_seed.materials.set(3, "eps_r", 1.0);
    p_seed.materials.pml.insert(3, pml_spec.clone());
    let f_seed = common::solve(&mesh, &p_seed).unwrap().solutions[0].value.unwrap();

    let mut p = Problem::new(Study::AxisymmetricModes { f_search: f_seed, azimuthal_order: 0, n_modes: 1 }, 2);
    p.materials.set(2, "eps_r", 1.0);
    p.materials.set(3, "eps_r", 1.0);
    p.materials.pml.insert(3, pml_spec);
    p.domain_dispersions.insert(
        1,
        DomainDispersion::DrudeLorentz { eps_inf: 9.0, plasma: wp, drude: None, lorentz: vec![[0.6, w0, gamma]] },
    );
    p.dispersive_qnm = Some(DispersiveQnmConfig {
        radius_frac: 0.45,
        probe: Some([0.5 * r_rod, 0.0, 0.5 * h]),
        dipole: Some([0.0, 0.0, 1.0]),
        rational_pml: true,
        ..DispersiveQnmConfig::default()
    });

    let res = solve_axisym_dispersive_qnm(&mesh, &p).unwrap();
    assert_eq!(res.solutions.len(), 1);
    let q_val = match res.scalars.iter().find(|(k, _)| k == "Q1") {
        Some((_, Scalar::Num(q))) => *q,
        other => panic!("missing Q1 in {:?}", other),
    };
    assert!(q_val > 0.0 && q_val.is_finite(), "passive Lorentz + rational PML QNM must have Q > 0, got {q_val}");

    // Negative imaginary permittivity (gain in closed cavity) produces amplifying QNM with signed Q < 0
    let mut p_gain = p.clone();
    p_gain.materials.pml.clear();
    p_gain.domain_dispersions.clear();
    p_gain.materials.set(1, "eps_r", 9.0);
    p_gain.materials.set(1, "eps_r_im", -0.5);
    let res_g = solve_axisym_dispersive_qnm(&mesh, &p_gain).unwrap();
    assert_eq!(res_g.solutions.len(), 1);
    let q_g = match res_g.scalars.iter().find(|(k, _)| k == "Q1") {
        Some((_, Scalar::Num(q))) => *q,
        other => panic!("missing Q1 in {:?}", other),
    };
    assert!(q_g < 0.0 && q_g.is_finite(), "gain QNM must have signed Q < 0, got {q_g}");
    let amp = match res_g.scalars.iter().find(|(k, _)| k == "QNM amplifying 1") {
        Some((_, Scalar::Num(a))) => *a,
        _ => 0.0,
    };
    assert_eq!(amp, 1.0, "gain domain must yield amplifying QNM");
}
