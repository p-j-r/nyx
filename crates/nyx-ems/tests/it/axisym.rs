// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The axisymmetric kernel (bodies of revolution on the (r, z) half plane) against closed forms (gate G1: paul asked that its implementation be
//! checked; ADR 46) and the direction of the azimuthal wave.
#[allow(unused_imports)]
use crate::common;
use nyx_ems::{solve_axisym_modes, AxiMaterial};

const C0: f64 = 299_792_458.0;

/// A PEC cylinder of radius `R` (a thin conducting rod of radius `a << R` on the axis keeps the mesh off the axis) and height `h`: its
/// `TM_{m,1,0}` modes have `E_z = J_m(x_{m,1} r / R) exp(-j m theta)`, uniform in `z`, and the frequency `f = c x_{m,1} / (2 pi R)` with
/// `x_{m,1}` the first zero of the Bessel function `J_m` (`x_{1,1} = 3.8317`, `x_{2,1} = 5.1356`, `x_{3,1} = 6.3802`). Unlike the coaxial
/// TEM modes this exercises the azimuthal terms of the curl (`m / r`) and the `E_theta` unknown at `m` of 1, 2 and 3. The rod perturbs the
/// frequency by about `(a/R)^2` (4e-4 here).
#[test]
fn a_pec_cylinder_cavity_has_the_bessel_zero_frequencies_at_nonzero_azimuthal_order() {
    let (rr, a, h) = (0.10, 0.002, 0.12);
    let mesh = common::parts_mesh(&[common::part(a, 0.0, rr, h, 1, Some(0.015))], 0.015);
    let mat = AxiMaterial::from_indices(&mesh, &Default::default());
    for (m, x) in [(1.0, 3.8317060), (2.0, 5.1356223), (3.0, 6.3801619)] {
        let exact = C0 * x / (2.0 * std::f64::consts::PI * rr);
        let modes = solve_axisym_modes(&mesh, &mat, m, exact * 1.002, 1, 2).unwrap();
        let rel = (modes.freqs[0] - exact).abs() / exact;
        println!("PEC cylinder TM_{m}10: {:.6e} Hz against {exact:.6e} Hz, relative error {rel:.2e}", modes.freqs[0]);
        assert!(rel < 2e-3, "m = {m}: {} against {exact}", modes.freqs[0]);
    }
}

/// A coaxial cavity with perfectly conducting walls, `a < r < b`, `0 < z < h`, vacuum: its TEM modes (E_r ~ sin(p pi z / h) / r, H_theta ~
/// cos(p pi z / h) / r, azimuthal order m = 0) have `f = p c / (2 h)` whatever `a` and `b` are.
#[test]
fn coaxial_cavity_tem_modes_have_the_closed_form_frequencies() {
    let (a, b, h) = (0.10, 0.20, 0.15);
    let mesh = common::parts_mesh(&[common::part(a, 0.0, b, h, 1, Some(0.02))], 0.02);
    let mat = nyx_ems::AxiMaterial::from_indices(&mesh, &Default::default());
    for p in [1.0, 2.0] {
        let exact = p * C0 / (2.0 * h);
        let modes = nyx_ems::solve_axisym_modes(&mesh, &mat, 0.0, exact * 1.001, 1, 2).unwrap();
        let rel = (modes.freqs[0] - exact).abs() / exact;
        println!("coax TEM p={p}: {:.6e} Hz against {exact:.6e} Hz, relative error {rel:.2e}", modes.freqs[0]);
        assert!(rel < 2e-4, "p = {p}: {} against {exact}", modes.freqs[0]);
    }
    // the same cavity at azimuthal order 1 has no TEM mode: nothing of it may sit at the TEM frequency
    let m1 = nyx_ems::solve_axisym_modes(&mesh, &mat, 1.0, C0 / (2.0 * h), 1, 2).unwrap();
    assert!((m1.freqs[0] - C0 / (2.0 * h)).abs() > 1e-3 * C0 / (2.0 * h), "{}", m1.freqs[0]);
}

/// The m = 1 error of the cylinder test is the rod, not the discretisation: halving the rod radius takes it to about a quarter.
#[test]
fn the_remaining_error_of_the_cylinder_mode_at_m_1_is_the_rod_on_the_axis() {
    let (rr, h, x) = (0.10, 0.12, 3.8317060);
    let exact = C0 * x / (2.0 * std::f64::consts::PI * rr);
    let err = |a: f64| {
        let mesh = common::parts_mesh(&[common::part(a, 0.0, rr, h, 1, Some(0.015))], 0.015);
        let mat = AxiMaterial::from_indices(&mesh, &Default::default());
        let f = solve_axisym_modes(&mesh, &mat, 1.0, exact * 1.002, 1, 2).unwrap().freqs[0];
        (f - exact).abs() / exact
    };
    let (e1, e2) = (err(0.002), err(0.001));
    println!("rod 2 mm: {e1:.2e}, rod 1 mm: {e2:.2e}");
    assert!(e2 < 0.45 * e1, "{e1:e} then {e2:e}");
}

#[test]
fn a_whispering_gallery_mode_with_positive_azimuthal_order_carries_power_along_plus_y() {
    // the silicon wire in silica on a ring of 20 mm radius: exp(-i m theta) with the time convention e^{j omega t} is a wave along +theta
    let um = 1e-6;
    let radius = 20e-3;
    let rect = |x0: f64, z0: f64, x1: f64, z1: f64, d: i32, h: Option<f64>| {
        common::part(radius + x0 * um, z0 * um, radius + x1 * um, z1 * um, d, h.map(|v| v * um))
    };
    let mesh = common::parts_mesh(
        &[rect(-1.2, -1.0, 1.2, 1.0, 1, None), rect(-0.225, -0.11, 0.225, 0.11, 2, Some(0.04))],
        0.3 * um,
    );
    let mut idx = std::collections::BTreeMap::new();
    idx.insert(1, 1.444);
    idx.insert(2, 3.476);
    let mat = nyx_ems::AxiMaterial::from_indices(&mesh, &idx);
    let f0 = 299_792_458.0 / 1.55e-6;
    let m = (2.35 * 2.0 * std::f64::consts::PI * f0 / 299_792_458.0 * radius).round();
    let (plus, minus) = (
        nyx_ems::solve_axisym_modes(&mesh, &mat, m, f0, 1, 2).unwrap(),
        nyx_ems::solve_axisym_modes(&mesh, &mat, -m, f0, 1, 2).unwrap(),
    );
    let (pp, pm) =
        (nyx_ems::power_along_theta(&mesh, &mat, &plus, 0), nyx_ems::power_along_theta(&mesh, &mat, &minus, 0));
    // the same ring both ways: the frequencies agree, the powers are opposite
    assert!(
        (plus.freqs[0] - minus.freqs[0]).abs() < 1e-6 * plus.freqs[0],
        "{} against {}",
        plus.freqs[0],
        minus.freqs[0]
    );
    assert!(pp > 0.0 && pm < 0.0 && (pp + pm).abs() < 1e-3 * pp.abs(), "P(m) = {pp:e}, P(-m) = {pm:e}");
}

/// O1-1 & O1-2: Lossless PEC pillbox cavity (`m = 0`, `f_search = 1.3e9`, `n_modes = 5`) returns 5 modes
/// deterministically sorted by distance to `f_search` (`Re(f)` tie-breaker) via the Hermitian shift-invert path,
/// and recovers all 5 sorted modes even when `f_search` sits directly on a discrete cavity eigenvalue.
#[test]
fn pillbox_axisym_modes_at_1p3ghz_returns_five_sorted_modes_and_survives_eigenvalue_hit() {
    let (rr, h) = (0.12, 0.18);
    let mesh = common::parts_mesh(&[common::part(0.0, 0.0, rr, h, 1, Some(0.015))], 0.015);
    let pi = std::f64::consts::PI;
    // Exact m = 0 PEC pillbox modes around 1.3 GHz (note 1.3 GHz is closer to TM_011 = 1.268 GHz than TM_010 = 0.956 GHz!):
    // TM_0np: f = (c/2) sqrt((x_0n / (pi R))^2 + (p / h)^2), p >= 0
    // TE_0np: f = (c/2) sqrt((x'_0n / (pi R))^2 + (p / h)^2), p >= 1
    let mut exact = Vec::new();
    for &x0n in &[2.404_825_557_7_f64, 5.520_078_110_3] {
        for p in 0..=3 {
            exact.push(0.5 * C0 * ((x0n / (pi * rr)).powi(2) + (p as f64 / h).powi(2)).sqrt());
        }
    }
    for &xp0n in &[3.831_705_970_2_f64, 7.015_586_669_8] {
        for p in 1..=3 {
            exact.push(0.5 * C0 * ((xp0n / (pi * rr)).powi(2) + (p as f64 / h).powi(2)).sqrt());
        }
    }
    exact.sort_by(|a, b| a.total_cmp(b));
    let expected_5: Vec<f64> = {
        let mut by_dist = exact.clone();
        by_dist.sort_by(|a, b| (a - 1.3e9).abs().total_cmp(&(b - 1.3e9).abs()).then_with(|| a.total_cmp(b)));
        by_dist.truncate(5);
        by_dist
    };

    let mut prob =
        nyx_ems::Problem::new(nyx_ems::Study::AxisymmetricModes { azimuthal_order: 0, f_search: 1.3e9, n_modes: 5 }, 2);
    prob.materials.default.insert("eps_r".into(), 1.0);
    prob.materials.default.insert("mu_r".into(), 1.0);

    let res = common::solve(&mesh, &prob).unwrap();
    assert_eq!(res.solutions.len(), 5, "expected 5 modes, got {}", res.solutions.len());
    let diag = res.diagnostics.as_ref().expect("solver diagnostics");
    assert_eq!(diag.solver_kind, "shift_invert_hermitian");

    let got: Vec<f64> = res.solutions.iter().map(|s| s.value.unwrap()).collect();
    for w in got.windows(2) {
        assert!(
            (w[0] - 1.3e9).abs() <= (w[1] - 1.3e9).abs(),
            "axisymmetric modes must be sorted by distance to f_search: {got:?}"
        );
    }
    for (&g, &e) in got.iter().zip(&expected_5) {
        let rel = (g - e).abs() / e;
        assert!(rel < 2e-3, "got {got:?} vs expected {expected_5:?} (rel {rel:.2e})");
    }

    // O1-2: Place f_search directly on the exact discrete eigenfrequency got[0] (~1.268 GHz) so (A - sigma B) is singular.
    let f_hit = got[0];
    prob.study = nyx_ems::Study::AxisymmetricModes { azimuthal_order: 0, f_search: f_hit, n_modes: 5 };
    let res_hit = common::solve(&mesh, &prob).unwrap();
    assert_eq!(res_hit.solutions.len(), 5, "eigenvalue-hit retry must still return all 5 modes");
    let got_hit: Vec<f64> = res_hit.solutions.iter().map(|s| s.value.unwrap()).collect();
    for w in got_hit.windows(2) {
        assert!(
            (w[0] - f_hit).abs() <= (w[1] - f_hit).abs(),
            "retried modes must be sorted by distance to f_search: {got_hit:?}"
        );
    }
    assert!((got_hit[0] - f_hit).abs() / f_hit < 1e-6, "eigenvalue-hit nearest mode mismatch: {got_hit:?} vs {f_hit}");
    let expected_hit: Vec<f64> = {
        let mut by_dist = exact;
        by_dist.sort_by(|a, b| (a - f_hit).abs().total_cmp(&(b - f_hit).abs()).then_with(|| a.total_cmp(b)));
        by_dist.truncate(5);
        by_dist
    };
    for (&gh, &eh) in got_hit.iter().zip(&expected_hit) {
        let rel = (gh - eh).abs() / eh;
        assert!(rel < 2e-3, "retried mode mismatch: {got_hit:?} vs {expected_hit:?}");
    }
}

#[test]
fn axisym_allow_empty_and_fewer_modes_warnings_and_eigenvalues() {
    let (a, b, h) = (0.10, 0.20, 0.15);
    let mesh = common::parts_mesh(&[common::part(a, 0.0, b, h, 1, Some(0.03))], 0.03);

    // 1. Returned axisymmetric modes carry `eigenvalue: Some([re, im])` even when lossless
    let mut p_ok = nyx_ems::Problem::new(
        nyx_ems::Study::AxisymmetricModes { f_search: C0 / (2.0 * h) * 1.001, azimuthal_order: 0, n_modes: 1 },
        2,
    );
    p_ok.materials.set(1, "eps_r", 1.0);
    p_ok.materials.set(1, "mu_r", 1.0);
    let res_ok = common::solve(&mesh, &p_ok).unwrap();
    let ev = res_ok.solutions[0].eigenvalue.expect("axisymmetric_modes must populate eigenvalue");
    assert!((ev[0] - C0 / (2.0 * h)).abs() / (C0 / (2.0 * h)) < 5e-3);
    assert!(ev[1].abs() <= 1e-6 * ev[0], "lossless mode Im(f) too large: {}", ev[1]);

    // 2. Request more modes near f ~ 0 so static filtered mode yields either empty or fewer_modes_found:
    // Use n_modes = 1 at very low frequency where shift-invert picks the curl-free zero mode -> empty!
    let mut p_empty =
        nyx_ems::Problem::new(nyx_ems::Study::AxisymmetricModes { f_search: 1.0e5, azimuthal_order: 1, n_modes: 1 }, 2);
    p_empty.materials.set(1, "eps_r", 1.0);
    p_empty.materials.set(1, "mu_r", 1.0);
    // allow_empty = false gives an error (with nearest candidate hint if a raw candidate was finite)
    p_empty.axisym_allow_empty = false;
    let err = common::solve(&mesh, &p_empty).unwrap_err();
    assert!(err.contains("no mode converged near the target frequency"), "unexpected err: {err}");

    // allow_empty = true returns empty solutions with `"no_modes_found"` warning
    p_empty.axisym_allow_empty = true;
    let res_empty = common::solve(&mesh, &p_empty).unwrap();
    assert!(res_empty.solutions.is_empty(), "expected 0 modes at f=1e5 Hz, got {}", res_empty.solutions.len());
    let warns = res_empty.diagnostics.as_ref().map(|d| d.warnings.as_slice()).unwrap_or(&[]);
    assert!(warns.iter().any(|w| w.code == "no_modes_found"), "warnings: {warns:?}");
}

#[test]
fn ax_mech_7_axisym_em_emits_normalized_per_domain_energy_shares() {
    let (r0, r_core, r_out, h) = (0.01, 0.05, 0.09, 0.04);
    let mesh = common::parts_mesh(
        &[common::part(r0, 0.0, r_core, h, 1, Some(0.01)), common::part(r_core, 0.0, r_out, h, 2, Some(0.01))],
        0.01,
    );
    let mut p =
        nyx_ems::Problem::new(nyx_ems::Study::AxisymmetricModes { f_search: 1.2e9, azimuthal_order: 2, n_modes: 1 }, 2);
    p.materials.set(1, "eps_r", 12.0);
    p.materials.set(1, "mu_r", 1.0);
    p.materials.set(2, "eps_r", 1.0);
    p.materials.set(2, "mu_r", 1.0);
    let res = common::solve(&mesh, &p).unwrap();
    assert_eq!(res.solutions.len(), 1);
    let s1 = res.scalar("share in domain 1 1").expect("share in domain 1 1 scalar");
    let s2 = res.scalar("share in domain 2 1").expect("share in domain 2 1 scalar");
    assert!((0.0..=1.0).contains(&s1) && (0.0..=1.0).contains(&s2), "shares out of [0,1]: {s1}, {s2}");
    assert!(((s1 + s2) - 1.0).abs() < 1e-6, "domain shares must sum to 1.0, got {s1} + {s2} = {}", s1 + s2);
    assert!(s1 > 0.5, "expected fundamental dielectric mode localized in domain 1, got s1={s1}, s2={s2}");
}
