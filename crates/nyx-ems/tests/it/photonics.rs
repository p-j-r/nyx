// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Nanophotonic scale: a 450 nm x 230 nm silicon strip (n = 3.45) on sapphire (n = 1.746) under air at 1550 nm with PML on
//! all sides. The guided mode must lie between the cladding and core indices, be lossless, and be converged under mesh
//! refinement (the finest meshes of the convergence study give neff = 2.3175).
#[allow(unused_imports)]
use crate::common;
use femcore::props::*;
use nyx_ems::{Problem, Study};

fn sos_mesh(h_coarse: f64, h_zone: f64, h_fine: f64) -> femcore::mesh::SimplexMesh {
    let um = 1e-6;
    let (w_sapph, h_sapph, h_air, w_pml) = (12.0 * um, 10.0 * um, 3.0 * um, 1.0 * um);
    let (w_si, h_si) = (450e-9, 230e-9);
    let (x0, x1, y0, y1) = (-w_sapph / 2.0, w_sapph / 2.0, -h_sapph / 2.0, h_sapph / 2.0 + h_air);
    let ys = h_sapph / 2.0;
    let rect = common::part;
    let zone = 1.5 * um;
    let parts = [
        rect(x0 - w_pml, y0 - w_pml, x1 + w_pml, y1 + w_pml, 3, None),
        rect(x0, y0, x1, ys, 1, None),
        rect(-zone, ys - zone, zone, ys, 1, Some(h_zone)),
        rect(-zone, ys, zone, ys + zone, 3, Some(h_zone)),
        rect(-w_si / 2.0, ys, w_si / 2.0, ys + h_si, 2, Some(h_fine)),
        rect(x0 - w_pml, y0, x0, y1, 4, None),
        rect(x1, y0, x1 + w_pml, y1, 5, None),
        rect(x0, y0 - w_pml, x1, y0, 6, None),
        rect(x0, y1, x1, y1 + w_pml, 7, None),
        rect(x0 - w_pml, y0 - w_pml, x0, y0, 8, None),
        rect(x1, y0 - w_pml, x1 + w_pml, y0, 9, None),
        rect(x0 - w_pml, y1, x0, y1 + w_pml, 10, None),
        rect(x1, y1, x1 + w_pml, y1 + w_pml, 11, None),
    ];
    common::parts_mesh(&parts, h_coarse)
}

fn optical_spec() -> Problem {
    let mut spec = common::emw();
    spec.order = 2;
    for d in 1..=11 {
        let n: f64 = match d {
            1 | 4 | 5 | 6 | 8 | 9 => 1.746,
            2 => 3.45,
            _ => 1.0,
        };
        spec.materials.set(d, "eps_r", n * n);
        spec.materials.set(d, "mu_r", 1.0);
    }
    let pml = |x, z| Pml { x, y: PmlDir::Off, z, strength: 3.0, order: 2.0, re: 1.0, ..Default::default() };
    for (d, p) in [
        (4, pml(PmlDir::Minus, PmlDir::Off)),
        (5, pml(PmlDir::Plus, PmlDir::Off)),
        (6, pml(PmlDir::Off, PmlDir::Minus)),
        (7, pml(PmlDir::Off, PmlDir::Plus)),
        (8, pml(PmlDir::Minus, PmlDir::Minus)),
        (9, pml(PmlDir::Plus, PmlDir::Minus)),
        (10, pml(PmlDir::Minus, PmlDir::Plus)),
        (11, pml(PmlDir::Plus, PmlDir::Plus)),
    ] {
        spec.materials.pml.insert(d, p);
    }
    spec.study = Study::Modes { freq: 299792458.0 / 1550e-9, n_target: 2.4, evanescent: false, n_modes: 4 };
    spec
}

#[test]
fn a_mesh_of_overlapping_rectangles_has_no_degenerate_cells() {
    // the layers touch the substrate and the strip at coincident edges; rounding must not leave slivers
    let mesh = sos_mesh(0.5e-6, 0.12e-6, 40e-9);
    for c in 0..mesh.n_cells() {
        let v = mesh.cell(c);
        let (p0, p1, p2) = (mesh.point(v[0] as usize), mesh.point(v[1] as usize), mesh.point(v[2] as usize));
        let area = 0.5 * ((p1[0] - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (p1[1] - p0[1])).abs();
        let longest2 = (0..3)
            .map(|i| {
                let (a, b) = (mesh.point(v[i] as usize), mesh.point(v[(i + 1) % 3] as usize));
                (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)
            })
            .fold(0.0, f64::max);
        assert!(
            area > 1e-3 * longest2.max(1e-300) * 1e-3,
            "cell {c} is degenerate: area {area:e}, longest edge^2 {longest2:e}"
        );
    }
}

#[test]
fn silicon_strip_on_sapphire_guided_mode_is_converged() {
    let neff = |h_coarse, h_zone, h_fine| {
        let mesh = sos_mesh(h_coarse, h_zone, h_fine);
        common::neff(&common::solve(&mesh, &optical_spec()).unwrap().solutions[0])
    };
    let coarse = neff(0.5e-6, 0.12e-6, 40e-9);
    let fine = neff(0.5e-6, 0.06e-6, 20e-9);
    assert!(coarse.0 > 1.746 && coarse.0 < 3.45, "neff = {coarse:?}");
    assert!(coarse.1.abs() < 1e-5 && fine.1.abs() < 1e-5, "the guided mode is lossless: {coarse:?} {fine:?}");
    assert!((coarse.0 - fine.0).abs() < 1e-3, "coarse {coarse:?} against fine {fine:?}");
    assert!((fine.0 - 2.3175).abs() < 1e-3, "fine neff = {fine:?}");
}

#[test]
fn the_complex_mode_solver_with_pml_returns_the_polarization_of_the_guided_mode() {
    // the strip is x polarized (quasi-TE): the analysis comes from the complex field and leaves the absorbing layers out
    let (r, a) = common::try_solve_analysed(&sos_mesh(0.5e-6, 0.12e-6, 40e-9), &optical_spec()).unwrap();
    let a = &a;
    let m = a.rows[0].report.as_ref().unwrap();
    assert!(m.te_fraction > 0.9 && m.dop > 0.9 && m.sphere[0] > 0.8, "{m:?}");
    assert!(m.sphere[2].abs() < 0.05, "a lossless guided mode of a mirror-symmetric strip is not circular: {m:?}");
    assert_eq!(m.class.label(), "quasi-TE (x)");
    // the result states the frame and the absorbing domains the analysis leaves out, and carries no polarization of its own
    let frame = nyx_physics::FieldFrame::of(&r).expect("the result states its field frame");
    assert_eq!((frame.lateral, frame.normal, frame.propagation), (0, 2, 1));
    assert!(!frame.outside.is_empty(), "the absorbing layers are left out of the analysis: {frame:?}");
    assert!(!r.scalars.iter().any(|(n, _)| n.starts_with("polarization")));
}

/// `P1`: a refined lossless SOI strip waveguide (> 40,000 free unknowns, exercising the `n > 40_000`
/// basis cap and thick-Ritz restart path in `arnoldi_real`) must converge in bounded cycles with
/// clean algebraic residuals instead of thrashing.
#[test]
fn lossless_soi_strip_over_40k_unknowns_converges_cleanly_in_arnoldi_real() {
    let um = 1e-6;
    let rect = common::part;
    let parts = [
        rect(-2.0 * um, -2.0 * um, 2.0 * um, 0.0, 1, None),
        rect(-2.0 * um, 0.0, 2.0 * um, 2.0 * um, 2, None),
        rect(-0.25 * um, 0.0, 0.25 * um, 0.22 * um, 3, Some(40e-9)),
    ];
    let mesh = common::parts_mesh(&parts, 100e-9);
    let mut spec = common::emw();
    spec.order = 2;
    spec.materials.set(1, "eps_r", 1.444_f64.powi(2));
    spec.materials.set(1, "mu_r", 1.0);
    spec.materials.set(2, "eps_r", 1.444_f64.powi(2));
    spec.materials.set(2, "mu_r", 1.0);
    spec.materials.set(3, "eps_r", 3.475_f64.powi(2));
    spec.materials.set(3, "mu_r", 1.0);
    spec.study = Study::Modes { freq: 299_792_458.0 / 1.55e-6, n_target: 2.9, evanescent: false, n_modes: 4 };
    let r = common::solve(&mesh, &spec).unwrap();
    let diag = r.diagnostics.as_ref().expect("solver diagnostics");
    assert!(diag.converged, "arnoldi_real did not converge: {diag:?}");
    assert!(diag.restarts.unwrap_or(usize::MAX) <= 80, "too many cycles: {:?}", diag.restarts);
    assert!(
        diag.max_algebraic_residual < 1e-8,
        "max_algebraic_residual {:.3e} too high: {:?}",
        diag.max_algebraic_residual,
        diag.per_mode_residuals
    );
    assert!(
        diag.per_mode_residuals.iter().take(3).all(|&res| res < 1e-9),
        "leading mode residuals too high: {:?}",
        diag.per_mode_residuals
    );
    let te0 = common::neff(&r.solutions[0]).0;
    assert!((te0 - 2.438).abs() < 0.02, "unexpected TE0 neff = {te0}");
}

/// `V1`: a subwavelength silicon strip with `guided_only = true` and `n_modes = 4` must return only
/// converged guided modes (2 modes above air cladding), dropping any unconverged continuum Ritz estimates.
#[test]
fn v1_subwavelength_strip_guided_only_returns_only_converged_modes() {
    let um = 1e-6;
    let rect = common::part;
    let parts = [
        rect(-1.5 * um, -1.5 * um, 1.5 * um, 1.5 * um, 1, None),
        rect(-0.15 * um, -0.1275 * um, 0.15 * um, 0.1275 * um, 2, Some(35e-9)),
    ];
    let mesh = common::parts_mesh(&parts, 90e-9);
    let mut spec = common::emw();
    spec.order = 2;
    spec.guided_only = true;
    spec.materials.set(1, "eps_r", 1.0);
    spec.materials.set(1, "mu_r", 1.0);
    spec.materials.set(2, "eps_r", 3.42_f64.powi(2));
    spec.materials.set(2, "mu_r", 1.0);
    spec.study = Study::Modes { freq: 299_792_458.0 / 1.55e-6, n_target: 1.0, evanescent: false, n_modes: 4 };
    let r = common::solve(&mesh, &spec).unwrap();
    let diag = r.diagnostics.as_ref().expect("solver diagnostics");
    assert_eq!(
        r.solutions.len(),
        2,
        "expected exactly 2 guided modes (no spurious continuum modes), got {:?} (warnings: {:?})",
        r.solutions.iter().map(|s| s.eigenvalue).collect::<Vec<_>>(),
        diag.warnings
    );
    assert!(
        diag.per_mode_residuals.iter().all(|&res| res.is_finite() && res <= 1e-6),
        "kept mode residuals exceed 1e-6: {:?}",
        diag.per_mode_residuals
    );
    let n0 = common::neff(&r.solutions[0]).0;
    let n1 = common::neff(&r.solutions[1]).0;
    assert!((n0 - 1.474).abs() < 0.03, "unexpected mode 0 neff = {n0}");
    assert!((n1 - 1.194).abs() < 0.03, "unexpected mode 1 neff = {n1}");
}

/// `PH11`: wide multimode Si waveguide with `guided_only = true` and `n_modes > 18` must not panic
/// in `arnoldi_real::max_dim_for`.
#[test]
fn ph11_wide_mmi_guided_only_large_nmodes_does_not_panic() {
    let um = 1e-6;
    let rect = common::part;
    let parts = [
        rect(-3.0 * um, -1.2 * um, 3.0 * um, 1.2 * um, 1, None),
        rect(-1.5 * um, 0.0, 1.5 * um, 0.22 * um, 2, Some(30e-9)),
    ];
    let mesh = common::parts_mesh(&parts, 120e-9);
    let mut spec = common::emw();
    spec.order = 2;
    spec.guided_only = true;
    spec.materials.set(1, "eps_r", 1.447_f64.powi(2));
    spec.materials.set(1, "mu_r", 1.0);
    spec.materials.set(2, "eps_r", 3.50_f64.powi(2));
    spec.materials.set(2, "mu_r", 1.0);
    spec.study = Study::Modes { freq: 299_792_458.0 / 1.31e-6, n_target: 2.9, evanescent: false, n_modes: 30 };
    let r = common::solve(&mesh, &spec).unwrap();
    assert!(!r.solutions.is_empty(), "expected guided modes in 3 um MMI");
    let top_n = common::neff(&r.solutions[0]).0;
    assert!(top_n > 2.7 && top_n < 3.5, "unexpected highest index {top_n}");
}
