// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Backward waveguide mode verification (`FR-BRI-1`, ADR 148):
//! Verifies that negative `n_target` in `nyx-ems::modes` (both simplex and mixed meshes, and parity with
//! `modes_complex`) yields `-|neff|`, opposite group velocity `v_g`, unchanged transverse `(Ex, Ez)`, and
//! sign-flipped longitudinal `Ey` relative to the forward (`+n_target`) mode.

#[allow(unused_imports)]
use crate::common;

use femcore::mesh::mixed::MixedDiscretisation;
use femcore::optical::C0;
use nyx_ems::{solve_waveguide_complex, solve_waveguide_mixed, Problem, Study};
use nyx_physics::{Mesh, Scalar, SolveResult};

fn dielectric_waveguide_mesh() -> femcore::mesh::SimplexMesh {
    // 2D rectangular dielectric core centered in air cladding:
    // domain 1 = cladding (eps_r = 1.0), domain 2 = Si core (eps_r = 12.0).
    let (w_clad, h_clad) = (1.6e-6, 1.2e-6);
    let (w_core, h_core) = (0.45e-6, 0.22e-6);
    common::parts_mesh(
        &[
            common::part(-0.5 * w_clad, -0.5 * h_clad, 0.5 * w_clad, 0.5 * h_clad, 1, Some(0.14e-6)),
            common::part(-0.5 * w_core, -0.5 * h_core, 0.5 * w_core, 0.5 * h_core, 2, Some(0.06e-6)),
        ],
        0.14e-6,
    )
}

fn scalar_num(res: &SolveResult, key: &str) -> f64 {
    res.scalars
        .iter()
        .find(|(k, _)| k == key)
        .and_then(|(_, v)| match v {
            Scalar::Num(x) => Some(*x),
            _ => None,
        })
        .unwrap_or_else(|| panic!("missing numeric scalar '{key}' in SolveResult"))
}

fn get_cell_field<'a>(cfs: &'a [nyx_physics::CellField], name: &str) -> &'a nyx_physics::CellField {
    cfs.iter().find(|c| c.name == name).unwrap_or_else(|| panic!("missing CellField '{name}'"))
}

/// Checks normalized transverse agreement (`Ex`, `Ez`) and sign-flipped longitudinal `Ey` between forward and backward solutions.
fn assert_backward_field_parity(fwd: &SolveResult, bwd: &SolveResult, label: &str) {
    let cf_fwd = &fwd.solutions[0].cell_fields;
    let cf_bwd = &bwd.solutions[0].cell_fields;
    let ex_f = get_cell_field(cf_fwd, "Ex");
    let ey_f = get_cell_field(cf_fwd, "Ey");
    let ez_f = get_cell_field(cf_fwd, "Ez");
    let ex_b = get_cell_field(cf_bwd, "Ex");
    let ey_b = get_cell_field(cf_bwd, "Ey");
    let ez_b = get_cell_field(cf_bwd, "Ez");

    // Pick peak magnitude point of |Ex|^2 + |Ez|^2 to align global eigenvector +/-1 phase cleanly.
    let mut max_idx = 0usize;
    let mut max_e2 = -1.0_f64;
    for i in 0..ex_f.re.len() {
        let e2 = ex_f.re[i].powi(2) + ez_f.re[i].powi(2);
        if e2 > max_e2 {
            max_e2 = e2;
            max_idx = i;
        }
    }
    assert!(max_e2 > 1e-12, "{label}: transverse field unexpectedly zero");
    let dot_at_peak = ex_f.re[max_idx] * ex_b.re[max_idx] + ez_f.re[max_idx] * ez_b.re[max_idx];
    let phase = if dot_at_peak < 0.0 { -1.0 } else { 1.0 };

    let mut diff_t = 0.0_f64;
    let mut norm_t = 0.0_f64;
    let mut diff_y_flip = 0.0_f64;
    let mut norm_y = 0.0_f64;
    for i in 0..ex_f.re.len() {
        let dx = ex_f.re[i] - phase * ex_b.re[i];
        let dz = ez_f.re[i] - phase * ez_b.re[i];
        diff_t += dx * dx + dz * dz;
        norm_t += ex_f.re[i].powi(2) + ez_f.re[i].powi(2);

        // With global phase aligned via transverse (Ex, Ez), Ey_back must equal -Ey_fwd!
        let dy = ey_f.re[i] + phase * ey_b.re[i];
        diff_y_flip += dy * dy;
        norm_y += ey_f.re[i].powi(2);
    }
    assert!(norm_y > 1e-6 * norm_t, "{label}: Ey too small ({norm_y:e} vs {norm_t:e}) to test Ey flip");
    assert!(
        diff_t.sqrt() / norm_t.sqrt() < 1e-9,
        "{label}: transverse (Ex, Ez) mismatch: rel {:.3e}",
        diff_t.sqrt() / norm_t.sqrt()
    );
    assert!(
        diff_y_flip.sqrt() / norm_y.sqrt() < 1e-9,
        "{label}: longitudinal Ey did not flip sign relative to (Ex, Ez): rel {:.3e}",
        diff_y_flip.sqrt() / norm_y.sqrt()
    );
}

#[test]
fn lossless_simplex_and_mixed_backward_modes_flip_neff_ey_and_vg() {
    let mesh = dielectric_waveguide_mesh();
    let freq = C0 / 1.55e-6;
    let make_prob = |n_target: f64| {
        let mut p = Problem::new(Study::Modes { freq, n_target, evanescent: false, n_modes: 1 }, 2);
        p.materials.set(1, "eps_r", 1.0);
        p.materials.set(1, "mu_r", 1.0);
        p.materials.set(2, "eps_r", 12.0);
        p.materials.set(2, "mu_r", 1.0);
        p
    };

    // 1. Simplex forward vs backward
    let fwd = common::solve(&mesh, &make_prob(2.5)).expect("simplex forward");
    let bwd = common::solve(&mesh, &make_prob(-2.5)).expect("simplex backward");

    let nf = fwd.solutions[0].eigenvalue.unwrap()[0];
    let nb = bwd.solutions[0].eigenvalue.unwrap()[0];
    assert!(nf > 1.5 && (nf + nb).abs() / nf < 1e-12, "neff mismatch: fwd={nf}, bwd={nb}");

    let vgf = scalar_num(&fwd, "v_g 1 (m/s)");
    let vgb = scalar_num(&bwd, "v_g 1 (m/s)");
    assert!(vgf > 0.0 && vgb < 0.0 && (vgf + vgb).abs() / vgf < 1e-10, "v_g mismatch: fwd={vgf}, bwd={vgb}");
    assert_backward_field_parity(&fwd, &bwd, "simplex");

    // 2. MixedDiscretisation forward vs backward
    let ex_mesh = Mesh::from_solver_mesh(&mesh).unwrap();
    let mdisc = MixedDiscretisation::from_simplex_mesh(&mesh).unwrap();
    let mfwd = solve_waveguide_mixed(&ex_mesh, &mdisc, &make_prob(2.5)).expect("mixed forward");
    let mbwd = solve_waveguide_mixed(&ex_mesh, &mdisc, &make_prob(-2.5)).expect("mixed backward");

    let mnf = mfwd.solutions[0].eigenvalue.unwrap()[0];
    let mnb = mbwd.solutions[0].eigenvalue.unwrap()[0];
    assert!((mnf - nf).abs() / nf < 1e-4, "mixed vs simplex neff: {mnf} vs {nf}");
    assert!((mnf + mnb).abs() / mnf < 1e-12, "mixed neff mismatch: fwd={mnf}, bwd={mnb}");
    let mvgf = scalar_num(&mfwd, "v_g 1 (m/s)");
    let mvgb = scalar_num(&mbwd, "v_g 1 (m/s)");
    assert!(mvgf > 0.0 && mvgb < 0.0 && (mvgf + mvgb).abs() / mvgf < 1e-10);
    assert_backward_field_parity(&mfwd, &mbwd, "mixed");

    // 3. Parity with complex solver (`modes_complex`) for negative n_target
    let cbwd = solve_waveguide_complex(&mesh, &make_prob(-2.5)).expect("complex backward");
    let cnb = cbwd.solutions[0].eigenvalue.unwrap()[0];
    let cnim = cbwd.solutions[0].eigenvalue.unwrap()[1];
    assert!((cnb - nb).abs() / nb.abs() < 1e-6 && cnim.abs() < 1e-7, "complex neff: ({cnb}, {cnim}) vs {nb}");
    let cvgb = scalar_num(&cbwd, "v_g 1 (m/s)");
    assert!((cvgb - vgb).abs() / vgb.abs() < 1e-5, "complex v_g: {cvgb} vs {vgb}");
}
