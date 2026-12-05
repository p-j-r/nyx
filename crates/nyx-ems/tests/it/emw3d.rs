// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Electromagnetic eigenmodes of 3D cavities.
#[allow(unused_imports)]
use crate::common;
use femcore::props::*;
use nyx_ems::{Problem, Study};

const C0: f64 = 299_792_458.0;

fn cavity_modes(a: f64, b: f64, d: f64, fmax: f64) -> Vec<f64> {
    // PEC box: f = c/2 sqrt((m/a)^2 + (n/b)^2 + (p/d)^2), at least two indices non-zero, none negative
    let mut out = vec![];
    for m in 0..5 {
        for n in 0..5 {
            for p in 0..5 {
                let nonzero = (m > 0) as usize + (n > 0) as usize + (p > 0) as usize;
                if nonzero < 2 {
                    continue;
                }
                let f = 0.5 * C0 * ((m as f64 / a).powi(2) + (n as f64 / b).powi(2) + (p as f64 / d).powi(2)).sqrt();
                if f <= fmax {
                    // TE/TM degeneracy: modes with all three indices non-zero appear twice
                    out.push(f);
                    if nonzero == 3 {
                        out.push(f);
                    }
                }
            }
        }
    }
    out.sort_by(|x, y| x.partial_cmp(y).unwrap());
    out
}

fn spec(order: usize, f_search: f64, n: usize) -> Problem {
    let mut s = common::emw();
    s.order = order;
    s.materials.default.insert("eps_r".into(), 1.0);
    s.materials.default.insert("mu_r".into(), 1.0);
    s.study = Study::Cavity { n_modes: n, f_search };
    s
}

#[test]
fn box_cavity_modes_match_the_analytic_frequencies() {
    let (a, b, d) = (0.04, 0.03, 0.02);
    let mesh = common::block(a, b, d, 5, 4, 3);
    let exact = cavity_modes(a, b, d, 20e9);
    // quadratic Nedelec elements on 60 cells: all of the first six modes within about 1e-3, and no
    // spurious (gradient) modes below the first physical one
    let r = common::solve(&mesh, &spec(2, 0.9 * exact[0], 6)).unwrap();
    let got: Vec<f64> = r.solutions.iter().map(|s| s.value.unwrap()).collect();
    for (g, e) in got.iter().zip(&exact) {
        assert!((g / e - 1.0).abs() < 2e-3, "{g} vs {e}: all {got:?} vs {exact:?}");
    }
    assert!(got[0] > 0.95 * exact[0]);
    // a finer mesh improves them
    let fine = common::block(a, b, d, 8, 6, 4);
    let r = common::solve(&fine, &spec(2, 0.9 * exact[0], 6)).unwrap();
    for (s, e) in r.solutions.iter().zip(&exact) {
        assert!((s.value.unwrap() / e - 1.0).abs() < 6e-4, "{} vs {e}", s.value.unwrap());
    }
}

#[test]
fn first_order_elements_converge_more_slowly() {
    let (a, b, d) = (0.04, 0.03, 0.02);
    let exact = cavity_modes(a, b, d, 20e9);
    let mut errs = vec![];
    for (nx, ny, nz) in [(4, 3, 2), (8, 6, 4)] {
        let mesh = common::block(a, b, d, nx, ny, nz);
        let r = common::solve(&mesh, &spec(1, 0.9 * exact[0], 1)).unwrap();
        errs.push((r.solutions[0].value.unwrap() / exact[0] - 1.0).abs());
    }
    assert!(errs[1] < 0.4 * errs[0], "second-order convergence expected: {errs:?}");
}

#[test]
fn spherical_cavity_lowest_mode_on_a_stuffed_mesh() {
    // TM mode of a PEC sphere: k R = 2.7437 (three-fold degenerate); the mesh follows the sphere to O(h^2). The sphere is a geom model
    // (a sphere in a hole box); the mesh is made by the 3D adapter (ADR 40)
    let r = 0.05;
    let mesh = femcore::meshing::geomdrive3::sphere_cavity(r, 0.012).unwrap().mesh;
    let exact = C0 * 2.7437 / (2.0 * std::f64::consts::PI * r);
    let res = common::solve(&mesh, &spec(2, exact, 4)).unwrap();
    let f: Vec<f64> = res.solutions.iter().map(|s| s.value.unwrap()).collect();
    assert!(f.iter().take(3).all(|v| (v / exact - 1.0).abs() < 0.01), "{f:?} vs {exact}");
    // three modes of the degenerate triplet, then a clearly higher one
    assert!(f[3] > 1.2 * exact || f.len() == 3, "{f:?}");
}

#[test]
fn a_real_stretch_makes_the_cavity_longer() {
    // PML machinery with a real stretch of 2 over the upper half in z equals a cavity 1.5 times as long
    let (a, b, d) = (0.04, 0.03, 0.02);
    let mesh = common::block_split_z(a, b, d, 0.5 * d, d / 6.0, 4);
    let mut s = spec(2, 0.0, 4);
    s.study =
        Study::Cavity { n_modes: 4, f_search: 0.9 * C0 / 2.0 * ((1.0 / a).powi(2) + (1.0 / (1.5 * d)).powi(2)).sqrt() };
    s.materials.set(1, "eps_r", 1.0);
    s.materials.set(2, "eps_r", 1.0);
    s.materials.set(1, "mu_r", 1.0);
    s.materials.set(2, "mu_r", 1.0);
    s.materials.pml.insert(
        2,
        Pml {
            x: PmlDir::Off,
            y: PmlDir::Off,
            z: PmlDir::Plus,
            strength: 0.0,
            order: 0.0,
            re: 2.0,
            ..Default::default()
        },
    );
    let res = common::solve(&mesh, &s).unwrap();
    let exact = cavity_modes(a, b, 1.5 * d, 20e9);
    let got: Vec<f64> = res.solutions.iter().map(|x| x.value.unwrap()).collect();
    for (g, e) in got.iter().zip(&exact) {
        assert!((g / e - 1.0).abs() < 3e-3, "{got:?} vs {exact:?}");
    }
}

/// Periodic cell of a rectangular PEC waveguide (cross-section a x b in the x-z plane, length l along y, the propagation axis): boundary
/// numbers of `common::block`: 1 x=0, 2 y=0, 3 z=0, 4 z=lz, 5 y=ly, 6 x=lx. Periodic y faces 2 -> 5; `nz` counts the elements along y.
fn guide_cell(order: usize, phase: f64, nx: usize, ny: usize, nz: usize, l: f64) -> Vec<f64> {
    let (a, b) = (0.03, 0.015);
    let mesh = common::block(a, l, b, nx, nz, ny);
    let mut s = spec(order, 0.0, 3);
    s.periodic = vec![Periodic { source: vec![2], dest: vec![5], phase }];
    // TE10: f = c / 2 sqrt((1/a)^2 + (beta/pi)^2), beta = (phase + 2 pi m) / l
    let beta = phase / l;
    let f_te10 = 0.5 * C0 * ((1.0 / a).powi(2) + (beta / std::f64::consts::PI).powi(2)).sqrt();
    s.study = Study::Cavity { n_modes: 3, f_search: 0.95 * f_te10 };
    let r = common::solve(&mesh, &s).unwrap();
    r.solutions.iter().map(|x| x.value.unwrap()).collect()
}

#[test]
fn floquet_periodic_waveguide_cell_gives_the_guided_dispersion() {
    let l = 0.01;
    for phase in [0.8f64, 2.0] {
        let beta = phase / l;
        let a: f64 = 0.03;
        let f_te10 = 0.5 * C0 * ((1.0 / a).powi(2) + (beta / std::f64::consts::PI).powi(2)).sqrt();
        let got = guide_cell(2, phase, 4, 2, 2, l);
        assert!(got.iter().any(|f| (f / f_te10 - 1.0).abs() < 3e-3), "phase {phase}: {got:?} vs TE10 {f_te10}");
    }
}

#[test]
fn cavity_modes_carry_a_polarization_analysis() {
    // the lowest mode of the 40 x 30 x 20 mm box has E along z only (the surface normal of the wafer frame: quasi-TM), the second one (indices
    // 1, 0, 1) has E along y only (the propagation axis: all of its field is "longitudinal"); the lateral axis is x
    let (a, b, d) = (0.04, 0.03, 0.02);
    let mesh = common::block(a, b, d, 5, 4, 3);
    let exact = cavity_modes(a, b, d, 20e9);
    let (r, an) = common::try_solve_analysed(&mesh, &spec(2, 0.9 * exact[0], 3)).unwrap();
    let (r, an) = (&r, &an);
    assert_eq!(an.value_label, "f (THz)");
    let zero = an.rows[0].report.as_ref().unwrap();
    assert!(zero.sphere[0] < -0.99 && zero.te_fraction < 0.01 && zero.long_fraction < 0.01, "{zero:?}");
    assert_eq!(zero.class.label(), "quasi-TM (z)");
    let first = an.rows[1].report.as_ref().unwrap();
    assert!(first.long_fraction > 0.99, "{first:?}");
    // a standing wave of a closed cavity has real fields: no handedness
    assert!(first.sphere[2].abs() < 1e-6);
    assert!(r.log.iter().any(|l| l.contains("polarization axes: lateral x, normal z, propagation y")));
}

/// Modes of the PEC box with its upper wall (z = d, boundary 4 of `common::block`) turned into a magnetic wall. The magnetic wall is
/// the mirror plane of a box of height 2 d: the modes left are those of that box that are even under the reflection, `p` odd in
/// `sin(p pi z / 2 d)`: TE (m, n not both zero) and TM (m, n >= 1), one each.
fn half_box_modes(a: f64, b: f64, d: f64, fmax: f64) -> Vec<f64> {
    let mut out = vec![];
    for m in 0..5 {
        for n in 0..5 {
            for p in [1, 3, 5] {
                let f = 0.5
                    * C0
                    * ((m as f64 / a).powi(2) + (n as f64 / b).powi(2) + (p as f64 / (2.0 * d)).powi(2)).sqrt();
                if f > fmax || (m == 0 && n == 0) {
                    continue;
                }
                out.push(f);
                if m > 0 && n > 0 {
                    out.push(f);
                }
            }
        }
    }
    out.sort_by(|x, y| x.partial_cmp(y).unwrap());
    out
}

#[test]
fn a_magnetic_wall_is_the_mirror_plane_of_the_doubled_box() {
    let (a, b, d) = (0.04, 0.03, 0.02);
    let mesh = common::block(a, b, d, 6, 5, 3);
    let exact = half_box_modes(a, b, d, 25e9);
    let mut s = spec(2, 0.9 * exact[0], 6);
    s.pmc = vec![4];
    let r = common::solve(&mesh, &s).unwrap();
    let got: Vec<f64> = r.solutions.iter().map(|x| x.value.unwrap()).collect();
    for (g, e) in got.iter().zip(&exact) {
        assert!((g / e - 1.0).abs() < 3e-3, "{g} vs {e}: all {got:?} vs {exact:?}");
    }
    // with the wall electric the lowest mode is the box's own, a different one
    let plain = common::solve(&mesh, &spec(2, 0.9 * exact[0], 1)).unwrap();
    assert!(
        (plain.solutions[0].value.unwrap() / got[0] - 1.0).abs() > 0.02,
        "the magnetic wall must change the spectrum: {} vs {}",
        plain.solutions[0].value.unwrap(),
        got[0]
    );
}

/// G6-1: Parallel-plate / patch cavity (`PEC` at `z = 0, d` and `PMC` at `x = 0, a, y = 0, b`) has `k = 2`
/// disconnected PEC conductor components and 1 static `0 Hz` `TM00` cohomology mode below `[TM10, TM01, TM11, TM20]`.
/// Without `f_min`, the retained DC mode is flagged with `static_dc_cohomology_mode` warning and `static_dc_modes = 1`;
/// with `f_min = 1e8`, `solve_emw_modes` oversamples `n_ask` by `k - 1 = 1`, filters `TM00`, and recovers all 4 physical
/// `TM10..TM20` modes.
#[test]
fn parallel_plate_cavity_dc_cohomology_warning_and_f_min_recovers_tm10_to_tm20() {
    use nyx_ems::Ems;
    use nyx_physics::{BcSpec, Ctx, Error, LabelResolver, MaterialAssign, Mesh, Physics, ProblemSpec, Scalar};
    use serde_json::json;

    let (a, b, d) = (0.12, 0.08, 0.02);
    let mesh = common::block(a, b, d, 6, 4, 2);
    let expected = [
        0.5 * C0 / a,                                              // TM10 = 1.2491 GHz
        0.5 * C0 / b,                                              // TM01 = 1.8737 GHz
        0.5 * C0 * ((1.0 / a).powi(2) + (1.0 / b).powi(2)).sqrt(), // TM11 = 2.2519 GHz
        C0 / a,                                                    // TM20 = 2.4983 GHz
    ];

    // 1. Without f_min: retains static DC TM00 mode (~0 Hz) and flags it clearly
    let mut prob = spec(2, 1.2e9, 4);
    prob.pmc = vec![1, 2, 5, 6];
    let asm = nyx_ems::assemble_emw_eigen(&mesh, &prob).unwrap();
    assert_eq!(asm.pec_components, 2, "top and bottom PEC plates must form 2 disconnected components");

    let r_no_fmin = common::solve(&mesh, &prob).unwrap();
    assert_eq!(r_no_fmin.solutions.len(), 4);
    assert!(r_no_fmin.solutions[0].value.unwrap() < 1e6, "expected ~0 Hz TM00 DC mode first");
    let diag_no_fmin = r_no_fmin.diagnostics.as_ref().expect("diagnostics");
    assert!(
        diag_no_fmin.warnings.iter().any(|w| w.code == "static_dc_cohomology_mode"),
        "expected static_dc_cohomology_mode warning, got {:?}",
        diag_no_fmin.warnings
    );
    assert!(
        r_no_fmin.scalars.iter().any(|(k, v)| k == "static_dc_modes" && *v == Scalar::Num(1.0)),
        "expected static_dc_modes = 1 scalar, got {:?}",
        r_no_fmin.scalars
    );

    // 2. With f_min = 100 MHz (typed API): oversamples by (k - 1) = 1, filters TM00, returns TM10..TM20
    let prob_fmin = prob.with_f_min(1.0e8);
    let r_fmin = common::solve(&mesh, &prob_fmin).unwrap();
    assert_eq!(r_fmin.solutions.len(), 4);
    let got: Vec<f64> = r_fmin.solutions.iter().map(|s| s.value.unwrap()).collect();
    for (&g, &e) in got.iter().zip(&expected) {
        let rel = (g - e).abs() / e;
        assert!(rel < 2e-3, "got {got:?} vs expected TM10..TM20 {expected:?} (rel {rel:.2e})");
    }
    assert!(
        !r_fmin.diagnostics.as_ref().unwrap().warnings.iter().any(|w| w.code == "static_dc_cohomology_mode"),
        "filtered DC mode must not emit retained-DC warning"
    );

    // 3. Also verify ProblemSpec JSON decoding of additive `f_min` parameter
    struct PatchResolver;
    impl LabelResolver for PatchResolver {
        fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
            match region {
                "air" => Ok(vec![1]),
                _ => Err(Error::invalid(region)),
            }
        }
        fn boundaries(&self, selector: &str) -> Result<Vec<i32>, Error> {
            match selector {
                "sides" => Ok(vec![1, 2, 5, 6]),
                _ => Err(Error::invalid(selector)),
            }
        }
    }
    let exchange = Mesh::from_solver_mesh(&mesh).unwrap();
    let mut ps = ProblemSpec::new("ems", 2, "cavity");
    ps.study.params = json!({ "n_modes": 4, "f_search": 1.2e9, "f_min": 1.0e8 });
    ps.materials.insert("air".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
    ps.bcs.push(BcSpec { on: "sides".into(), kind: "pmc".into(), params: json!({}) });
    let r_json = Ems.solve(&exchange, &ps, &mut Ctx::new(&PatchResolver)).unwrap();
    let got_json: Vec<f64> = r_json.solutions.iter().map(|s| s.value.unwrap()).collect();
    assert_eq!(got_json.len(), 4);
    for (&gj, &gt) in got_json.iter().zip(&got) {
        assert!((gj - gt).abs() <= 1e-9 * gt, "{got_json:?} vs {got:?}");
    }
}

#[test]
fn cavity_exclude_static_mixed_fp32_ams_jd_and_symmetry_bc() {
    use nyx_physics::{BcSpec, Ctx, Error, LabelResolver, MaterialAssign, Mesh, Physics, ProblemSpec};
    use serde_json::json;

    let (a, b, d) = (0.04, 0.03, 0.02);
    let mesh = common::block(a, b, d, 5, 4, 3);
    let exact_full = cavity_modes(a, b, d, 20e9);
    let exact_half = half_box_modes(a, b, d, 25e9);

    // 1. solver = "mixed_fp32" and "ams_jd"
    for solver_name in ["mixed_fp32", "ams_jd"] {
        let mut p = spec(1, 0.9 * exact_full[0], 2);
        p.cavity_solver = solver_name.into();
        let r = common::solve(&mesh, &p).unwrap();
        assert!(!r.solutions.is_empty(), "{solver_name}: no modes returned");
        let f0 = r.solutions[0].value.unwrap();
        assert!((f0 / exact_full[0] - 1.0).abs() < 3e-2, "{solver_name}: f0={f0:.4e} vs exact {:.4e}", exact_full[0]);
    }

    // 2. exclude_static = true filters DC modes on periodic phase=0 guide_cell
    let guide_mesh = common::block(0.03, 0.01, 0.015, 4, 2, 2);
    let f_te10 = 0.5 * C0 / 0.03;
    let mut p_static = spec(1, 0.9 * f_te10, 2);
    p_static.periodic = vec![Periodic { source: vec![2], dest: vec![5], phase: 0.0 }];
    p_static.cavity_exclude_static = true;
    let r_st = common::solve(&guide_mesh, &p_static).unwrap();
    assert!(
        r_st.solutions.iter().all(|s| s.value.unwrap() > 0.1 * f_te10),
        "exclude_static must drop DC f~0 modes: {:?}",
        r_st.solutions.iter().map(|s| s.value).collect::<Vec<_>>()
    );

    // 3. "symmetry" BC via ProblemSpec (`even` -> PMC matching half_box_modes, `odd` -> PEC matching exact_full)
    struct BoxRes;
    impl LabelResolver for BoxRes {
        fn domains(&self, r: &str) -> Result<Vec<i32>, Error> {
            match r {
                "box" => Ok(vec![1]),
                _ => Ok(vec![]),
            }
        }
        fn boundaries(&self, b: &str) -> Result<Vec<i32>, Error> {
            match b {
                "top" => Ok(vec![4]),
                _ => Ok(vec![]),
            }
        }
    }
    let ex = Mesh::from_solver_mesh(&mesh).unwrap();
    let mut sp_even = ProblemSpec::new("ems", 2, "cavity");
    sp_even.study.params = json!({ "n_modes": 3, "f_search": 0.9 * exact_half[0] });
    sp_even.materials.insert("box".into(), MaterialAssign::Props([("eps_r".into(), 1.0), ("mu_r".into(), 1.0)].into()));
    sp_even.bcs.push(BcSpec { kind: "symmetry".into(), on: "top".into(), params: json!({ "parity": "even" }) });
    let r_even = nyx_ems::Ems.solve(&ex, &sp_even, &mut Ctx::new(&BoxRes)).unwrap();
    assert!((r_even.solutions[0].value.unwrap() / exact_half[0] - 1.0).abs() < 3e-3);

    let mut sp_odd = ProblemSpec::new("ems", 2, "cavity");
    sp_odd.study.params = json!({ "n_modes": 2, "f_search": 0.9 * exact_full[0] });
    sp_odd.materials.insert("box".into(), MaterialAssign::Props([("eps_r".into(), 1.0), ("mu_r".into(), 1.0)].into()));
    sp_odd.bcs.push(BcSpec { kind: "symmetry".into(), on: "top".into(), params: json!({ "parity": "odd" }) });
    let r_odd = nyx_ems::Ems.solve(&ex, &sp_odd, &mut Ctx::new(&BoxRes)).unwrap();
    assert!((r_odd.solutions[0].value.unwrap() / exact_full[0] - 1.0).abs() < 3e-3);
}
