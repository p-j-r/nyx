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

#[test]
fn ax_8_10_17_axisym_b_field_summary_scalars_and_mixed_vg() {
    use femcore::mesh::cells::{CellMesh, CellType};
    use nyx_ems::axisym::{assemble_axisym_mixed, axisym_fields_cells, axisym_magnetic_flux_b, solve_axisym_pairs};
    use nyx_ems::mixed_ops::{iso_mu_inv_c3, MixedCellMaterials};
    use nyx_physics::{discretise_mixed, Mesh, Scalar};

    let (r0, r_out, h) = (0.01, 0.06, 0.04);
    let mesh = common::parts_mesh(&[common::part(r0, 0.0, r_out, h, 1, Some(0.01))], 0.01);
    let mut p =
        nyx_ems::Problem::new(nyx_ems::Study::AxisymmetricModes { f_search: 2.5e9, azimuthal_order: 2, n_modes: 2 }, 2);
    p.materials.set(1, "eps_r", 4.0);
    p.materials.set(1, "mu_r", 2.0);
    let res = common::solve(&mesh, &p).unwrap();
    assert_eq!(res.solutions.len(), 2);

    // Check AX-10/AX-17 modal summary & AX-11 telemetry scalars
    for j in 1..=2 {
        let eth = res.scalar(&format!("E_theta share {j}")).expect("E_theta share");
        let em = res.scalar(&format!("E_meridian share {j}")).expect("E_meridian share");
        assert!((0.0..=1.0).contains(&eth) && (0.0..=1.0).contains(&em));
        assert!((eth + em - 1.0).abs() < 1e-9, "shares must sum to 1: {eth} + {em}");
        let pol = res.scalars.iter().find_map(|(k, v)| (k == &format!("pol {j}")).then_some(v));
        assert!(matches!(pol, Some(Scalar::Text(s)) if matches!(s.as_str(), "TE" | "TM" | "hybrid")));
        let veff = res.scalar(&format!("V_eff {j} (m^3)")).expect("V_eff");
        assert!(veff > 0.0 && veff.is_finite());
    }
    let conv = res.scalar("converged_modes").expect("converged_modes");
    assert_eq!(conv, 2.0);
    let smin = res.scalar("search_min_hz").expect("search_min_hz");
    let smax = res.scalar("search_max_hz").expect("search_max_hz");
    assert!(smin < 2.5e9 && smax > 2.5e9, "span [{smin}, {smax}] should bracket f_search");
    assert!(res.scalar("nullspace_filtered").is_some());

    // Check AX-8 magnetic flux density B = mu_0 * mu_r * H helper
    let mat = AxiMaterial::from_problem_at_freq(&mesh, &p, 2.5e9).unwrap();
    let asm = nyx_ems::assemble_axisym(&mesh, &mat, 2.0, 2).unwrap();
    let modes = solve_axisym_pairs(&asm, 2.5e9, 1).unwrap();
    let (_, h_cells) = axisym_fields_cells(&mesh, &mat, &modes, 0);
    let (b_fields, b_cells) = axisym_magnetic_flux_b(&mesh, &mat, &modes, 0);
    assert!(b_fields.iter().any(|f| f.name == "|B|" && f.unit == "T"));
    let mu0 = femcore::optical::MU0;
    let hx = h_cells.get("Hx").unwrap();
    let bx = b_cells.get("Bx").unwrap();
    let ratio = bx.re.iter().zip(&hx.re).map(|(b, h)| (b - 2.0 * mu0 * h).abs()).fold(0.0, f64::max);
    let b_max = bx.re.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    assert!(ratio <= 1e-13 * b_max.max(1e-30), "B_x must equal mu_0 mu_r H_x, max diff {ratio} (b_max {b_max})");

    // Check AX-10/17 mixed parity (v_g, n_g, E_theta share, pol, V_eff) on Tri+Quad mesh
    let (nx, ny) = (8usize, 4usize);
    let mut cm = CellMesh::<2>::new();
    let idx = |ix: usize, iy: usize| -> u32 { (iy * (nx + 1) + ix) as u32 };
    for iy in 0..=ny {
        for ix in 0..=nx {
            cm.points.push([r0 + (ix as f64 / nx as f64) * (r_out - r0), (iy as f64 / ny as f64) * h]);
        }
    }
    for iy in 0..ny {
        for ix in 0..nx {
            let (v00, v10, v11, v01) = (idx(ix, iy), idx(ix + 1, iy), idx(ix + 1, iy + 1), idx(ix, iy + 1));
            if ix < 4 {
                cm.push_cell(CellType::Tri, &[v00, v10, v11], 1);
                cm.push_cell(CellType::Tri, &[v00, v11, v01], 1);
            } else {
                cm.push_cell(CellType::Quad, &[v00, v10, v11, v01], 1);
            }
        }
    }
    for ix in 0..nx {
        cm.push_facet(&[idx(ix, 0), idx(ix + 1, 0)], 2);
        cm.push_facet(&[idx(ix, ny), idx(ix + 1, ny)], 3);
    }
    for iy in 0..ny {
        cm.push_facet(&[idx(0, iy), idx(0, iy + 1)], 1);
        cm.push_facet(&[idx(nx, iy), idx(nx, iy + 1)], 4);
    }
    let mixed_mesh = Mesh::D2(cm);
    let mixed = discretise_mixed(&mixed_mesh).unwrap();
    let res_mix = nyx_ems::solve_axisymmetric_mixed(&mixed_mesh, &mixed, &p).unwrap();
    assert!(res_mix.scalar("v_g 1 (m/s)").is_some(), "mixed must emit v_g scalar");
    assert!(res_mix.scalar("n_g 1").is_some(), "mixed must emit n_g scalar");
    assert!(res_mix.scalar("E_theta share 1").is_some());
    assert!(res_mix.scalar("E_meridian share 1").is_some());
    assert!(res_mix.scalar("V_eff 1 (m^3)").is_some());

    // Exercise mixed B-field helper cleanly
    let (asm_m, ned_m, phi_m) = assemble_axisym_mixed(&mixed, &p, 2.0, 2.5e9).unwrap();
    let modes_m = solve_axisym_pairs(&asm_m, 2.5e9, 1).unwrap();
    let mats_m = MixedCellMaterials::from_problem(&mixed, &p).unwrap();
    let mui_m = vec![iso_mu_inv_c3(2.0); mixed.n_cells()];
    let mur_m = vec![2.0; mixed.n_cells()];
    let (bf_m, _) =
        nyx_ems::axisym::axisym_mixed_magnetic_flux_b(&mixed, &ned_m, &phi_m, &mui_m, &mur_m, None, &modes_m, 0);
    assert!(bf_m.iter().any(|f| f.name == "|B|" && f.unit == "T"));
    let _ = mats_m;
}

#[test]
fn ax_16_off_axis_cylindrical_pml_absorbs_ring_radiation() {
    use femcore::props::{Pml, PmlCoord, PmlDir};
    // Off-axis dielectric ring (r in [0.06, 0.09], z in [0, 0.02]) with radial Cylindrical PML outer shell
    // (r in [0.11, 0.15]) where axis=[0,0,0] defaults cleanly to symmetry z=[0,0,1] (AX-16).
    // Thin height h = 0.02 keeps p = 1 cutoff far above 1.2 GHz so the target mode is the radially
    // propagating TM_{2,1,0} ring mode.
    let (r_in, r_ring_out, r_air_out, r_pml_out, h) = (0.06, 0.09, 0.11, 0.15, 0.02);
    let mesh = common::parts_mesh(
        &[
            common::part(r_in, 0.0, r_ring_out, h, 1, Some(0.01)),
            common::part(r_ring_out, 0.0, r_air_out, h, 2, Some(0.01)),
            common::part(r_air_out, 0.0, r_pml_out, h, 3, Some(0.01)),
        ],
        0.01,
    );
    let mut p =
        nyx_ems::Problem::new(nyx_ems::Study::AxisymmetricModes { f_search: 1.2e9, azimuthal_order: 2, n_modes: 1 }, 2);
    p.materials.set(1, "eps_r", 9.0);
    p.materials.set(2, "eps_r", 1.0);
    p.materials.set(3, "eps_r", 1.0);
    p.materials.pml.insert(
        3,
        Pml {
            coord: PmlCoord::Cylindrical {
                center: [0.0, 0.0, 0.0],
                axis: [0.0, 0.0, 0.0],
                r_in: r_air_out,
                r_thickness: r_pml_out - r_air_out,
                radial_on: true,
                axial: PmlDir::Off,
                z_in: 0.0,
                z_thickness: 0.0,
            },
            strength: 4.0,
            order: 2.0,
            ..Pml::default()
        },
    );
    let res = common::solve(&mesh, &p).unwrap();
    assert_eq!(res.solutions.len(), 1);
    let [re, im] = res.solutions[0].eigenvalue.expect("eigenvalue present");
    assert!(re > 0.0 && im > 1e-8 * re, "Cylindrical PML must induce radiative damping: {re} + {im}i");
}
