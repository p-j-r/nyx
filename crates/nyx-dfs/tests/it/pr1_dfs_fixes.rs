// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Verification tests for PR 1 `nyx-dfs` & `materials/vacuum.toml` fixes:
//! - H4-2: `heat_transient` nanosecond / scientific-notation / trimmed time labels (`format_time_label`).
//! - H4-3: All-insulated `heat_transient` adiabatic heating `T(t) = T_0 + (Q / (rho * Cp)) * t` across
//!   adaptive BDF, dense `gen_eigh` (`lambda_0 == 0` safe), fixed BDF2, and `solve_heat_mixed` (adaptive,
//!   dense `gen_eigh`, and fixed BDF2 > 2500 DOFs), while keeping `HeatStationary` and `prager_synge` strictly guarded.
//! - G2a-6: Pure-Robin `far_field` AMG-CG (`fixed.is_empty()`) and `farfield_robin_ill_conditioned` conductance warning.
//! - O2-7: `materials/vacuum.toml` solving cleanly in `dfs::electro` and rejecting cleanly in `dfs::heat`.

use crate::common;

use femcore::material::Library;
use femcore::mesh::cells::{CellMesh, CellType};
use femcore::props::LinearSolver;
use femcore::vvuq::UniformSource;
use nyx_dfs::heat::{solve_heat_bdf2_with_source, TransientHeatOptions};
use nyx_dfs::{assemble_heat, solve_heat, solve_heat_mixed, solve_heat_states, Bc, BcKind, Dfs, Problem, Study, EPS0};
use nyx_physics::{BcSpec, Ctx, DiagnosticSeverity, Error, LabelResolver, MaterialAssign, Mesh, Physics, ProblemSpec};
use serde_json::json;
use std::path::Path;
use std::sync::Arc;

fn build_hex_box_mesh(lx: f64, ly: f64, lz: f64, nx: usize, ny: usize, nz: usize) -> Mesh {
    let mut cm = CellMesh::<3>::new();
    for k in 0..=nz {
        let z = -0.5 * lz + lz * (k as f64 / nz as f64);
        for j in 0..=ny {
            let y = -0.5 * ly + ly * (j as f64 / ny as f64);
            for i in 0..=nx {
                let x = -0.5 * lx + lx * (i as f64 / nx as f64);
                cm.points.push([x, y, z]);
            }
        }
    }
    let vid = |i: usize, j: usize, k: usize| -> u32 { ((k * (ny + 1) + j) * (nx + 1) + i) as u32 };
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                cm.push_cell(
                    CellType::Hex,
                    &[
                        vid(i, j, k),
                        vid(i + 1, j, k),
                        vid(i + 1, j + 1, k),
                        vid(i, j + 1, k),
                        vid(i, j, k + 1),
                        vid(i + 1, j, k + 1),
                        vid(i + 1, j + 1, k + 1),
                        vid(i, j + 1, k + 1),
                    ],
                    1,
                );
            }
        }
    }
    // Exterior facets: 1=-X, 2=+X, 3=-Y, 4=+Y, 5=-Z, 6=+Z
    for k in 0..nz {
        for j in 0..ny {
            cm.push_facet(&[vid(0, j, k), vid(0, j, k + 1), vid(0, j + 1, k + 1), vid(0, j + 1, k)], 1);
            cm.push_facet(&[vid(nx, j, k), vid(nx, j + 1, k), vid(nx, j + 1, k + 1), vid(nx, j, k + 1)], 2);
        }
    }
    for k in 0..nz {
        for i in 0..nx {
            cm.push_facet(&[vid(i, 0, k), vid(i + 1, 0, k), vid(i + 1, 0, k + 1), vid(i, 0, k + 1)], 3);
            cm.push_facet(&[vid(i, ny, k), vid(i, ny, k + 1), vid(i + 1, ny, k + 1), vid(i + 1, ny, k)], 4);
        }
    }
    for j in 0..ny {
        for i in 0..nx {
            cm.push_facet(&[vid(i, j, 0), vid(i, j + 1, 0), vid(i + 1, j + 1, 0), vid(i + 1, j, 0)], 5);
            cm.push_facet(&[vid(i, j, nz), vid(i + 1, j, nz), vid(i + 1, j + 1, nz), vid(i, j + 1, nz)], 6);
        }
    }
    Mesh::D3(cm)
}

fn split_hex_mesh_to_tets(mesh: &Mesh) -> femcore::mesh::SimplexMesh {
    const HEX_FACES: [[usize; 4]; 6] =
        [[0, 2, 4, 6], [1, 3, 5, 7], [0, 1, 4, 5], [2, 3, 6, 7], [0, 1, 2, 3], [4, 5, 6, 7]];
    let Mesh::D3(cm) = mesh else {
        panic!("expected 3D Hex mesh");
    };
    let quad_tris = |cyc: [u32; 4]| -> [[u32; 3]; 2] {
        let m = (0..4).min_by_key(|&i| cyc[i]).unwrap();
        let c = |k: usize| cyc[(m + k) % 4];
        [[c(0), c(1), c(2)], [c(0), c(2), c(3)]]
    };
    let orient_tet = |pts: &[f64], mut tet: [u32; 4]| -> [u32; 4] {
        let p = |v: u32| [pts[v as usize * 3], pts[v as usize * 3 + 1], pts[v as usize * 3 + 2]];
        let (p0, p1, p2, p3) = (p(tet[0]), p(tet[1]), p(tet[2]), p(tet[3]));
        let (u, v, w) = (
            [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]],
            [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]],
            [p3[0] - p0[0], p3[1] - p0[1], p3[2] - p0[2]],
        );
        let det = u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0]);
        if det < 0.0 {
            tet.swap(2, 3);
        }
        tet
    };
    let points: Vec<f64> = cm.points.iter().flat_map(|p| p.iter().copied()).collect();
    let (mut cells, mut cell_labels) = (Vec::new(), Vec::new());
    for c in 0..cm.n_cells() {
        assert_eq!(cm.types[c], CellType::Hex);
        let vs = cm.cell(c);
        let r = [vs[0], vs[1], vs[3], vs[2], vs[4], vs[5], vs[7], vs[6]];
        let v0 = (0..r.len()).min_by_key(|&k| r[k]).unwrap();
        for f in &HEX_FACES {
            if !f.contains(&v0) {
                for tr in quad_tris([r[f[0]], r[f[1]], r[f[3]], r[f[2]]]) {
                    cells.extend_from_slice(&orient_tet(&points, [r[v0], tr[0], tr[1], tr[2]]));
                    cell_labels.push(cm.label[c]);
                }
            }
        }
    }
    let (mut facets, mut facet_labels) = (Vec::new(), Vec::new());
    for f in 0..cm.n_facets() {
        let fv = cm.facet(f);
        for tr in quad_tris([fv[0], fv[1], fv[2], fv[3]]) {
            facets.extend_from_slice(&tr);
            facet_labels.push(cm.facet_label[f]);
        }
    }
    femcore::mesh::SimplexMesh::new(3, points, cells, cell_labels, facets, facet_labels)
}

#[test]
fn h4_2_and_h4_3_all_insulated_transient_adiabatic_heating_and_nanosecond_labels() {
    let mesh = common::rect(10e-6, 4e-6, 6, 3);
    let rho = 2330.0; // silicon-like kg/m^3
    let cp = 700.0; // J/(kg*K)
    let k_cond = 148.0; // W/(m*K)
    let q_vol = 1.631e14; // W/m^3 -> dT/dt = 1.0e8 K/s (~0.11357 K over 1.1357 ns)
    let t0_val = 300.0;
    let tau = 1.1357e-9; // 1.1357 ns
    let n_out = 4usize;
    let rate = q_vol / (rho * cp);

    let mut base_spec = Problem::new(Study::HeatTransient { t_end: tau, n_out, t0: format!("{t0_val}") }, 2);
    base_spec.materials.default.insert("k".into(), k_cond);
    base_spec.materials.default.insert("rho".into(), rho);
    base_spec.materials.default.insert("Cp".into(), cp);
    base_spec.materials.default.insert("Q".into(), q_vol);
    // All-insulated: no Temperature, Convection, or Radiation BCs (explicit zero Flux on one side, natural zero flux elsewhere)
    base_spec.bcs = vec![Bc { labels: vec![1], kind: BcKind::Flux(0.0) }];

    let check_adiabatic = |res: &nyx_physics::SolveResult, ctx_name: &str, tol_rel: f64| {
        assert_eq!(res.solutions.len(), n_out + 1, "{ctx_name}: expected {} steps", n_out + 1);
        assert_eq!(res.solutions[0].label, "t = 0 s", "{ctx_name}: t=0 label");
        assert_eq!(res.solutions[n_out].label, "t = 1.1357e-9 s", "{ctx_name}: final ns label");
        for (j, sol) in res.solutions.iter().enumerate() {
            let t_j = tau * (j as f64) / (n_out as f64);
            if j > 0 {
                assert!(
                    sol.label.contains('e'),
                    "{ctx_name}: sub-millisecond time {t_j:e} must format in scientific notation, got '{}'",
                    sol.label
                );
            }
            let t_exact = t0_val + rate * t_j;
            let t_vals = &sol.field("T").expect("T field").values;
            for &tv in t_vals {
                assert!(tv.is_finite(), "{ctx_name}: non-finite T at step {j}");
                let rel = (tv - t_exact).abs() / t_exact;
                assert!(
                    rel < tol_rel,
                    "{ctx_name} step {j} (t={t_j:e}): T={tv:.9} vs exact {t_exact:.9} (rel={rel:.3e})"
                );
            }
        }
        let diag = res.diagnostics.as_ref().expect("diagnostics present");
        assert!(diag.converged, "{ctx_name}: solver must report converged");
        assert!(
            diag.max_algebraic_residual < 1e-3,
            "{ctx_name}: max_algebraic_residual = {:.3e}, per_mode = {:?}",
            diag.max_algebraic_residual,
            diag.per_mode_residuals
        );
        if let Some(&r0) = diag.per_mode_residuals.first() {
            assert!(r0 < 1e-12, "{ctx_name}: zero-mode residual r0 = {r0:.3e} must not suffer 0/0 blowup");
        }
    };

    // 1. Branch 1: Adaptive BDF (`solve_linear_heat_adaptive_bdf_uniform`)
    let res_adapt = solve_heat(&mesh, &base_spec.clone().with_time_stepper("adaptive").with_tol(1e-6))
        .expect("all-insulated adaptive heat_transient");
    assert_eq!(res_adapt.diagnostics.as_ref().map(|d| d.solver_kind.as_str()), Some("ts_bdf_adaptive"));
    check_adiabatic(&res_adapt, "simplex adaptive BDF", 1e-8);

    // 2. Branch 2: Dense `gen_eigh` (`time_stepper = "fixed"`, `free <= 2500`, `lambda_0 == 0` nullspace mode)
    let res_eigh = solve_heat(&mesh, &base_spec).expect("all-insulated dense gen_eigh heat_transient");
    assert_eq!(res_eigh.diagnostics.as_ref().map(|d| d.solver_kind.as_str()), Some("dense_eigh"));
    check_adiabatic(&res_eigh, "simplex dense gen_eigh", 1e-12);

    // Also verify spatially varying T0(x) = 300 + 20*cos(pi * x / L) on all-insulated body:
    // spatial mean rises as 300 + rate * t while cosine mode decays smoothly without NaN/div0!
    let mut cos_spec = base_spec.clone();
    cos_spec.study = Study::HeatTransient { t_end: 5.0e-7, n_out: 4, t0: "300.0 + 20.0 * cos(pi * x / 10e-6)".into() };
    let res_cos = solve_heat(&mesh, &cos_spec).expect("spatially varying all-insulated dense gen_eigh");
    let m_unit = femcore::fem::assemble_mass(&mesh, 2, &vec![1.0; mesh.n_cells()]);
    let vol: f64 = m_unit.matvec(&vec![1.0; mesh.n_dofs(2)]).iter().sum();
    let mean_t0: f64 = m_unit.matvec(&res_cos.solutions[0].field("T").unwrap().values).iter().sum::<f64>() / vol;
    assert!(((mean_t0 - 300.0) / 300.0).abs() < 1e-6, "initial P2 mean T {mean_t0}");
    for (j, sol) in res_cos.solutions.iter().enumerate() {
        let tj = 5.0e-7 * (j as f64) / 4.0;
        let tv = &sol.field("T").unwrap().values;
        let mean_t: f64 = m_unit.matvec(tv).iter().sum::<f64>() / vol;
        let exact_mean = mean_t0 + rate * tj;
        assert!(
            ((mean_t - exact_mean) / exact_mean).abs() < 1e-12,
            "energy conservation mean T at step {j}: {mean_t} vs {exact_mean}"
        );
    }

    // 3. Branch 3: Fixed BDF2 uniform source (`force_bdf2 = true`, both Direct and Iterative AMG-CG)
    for solver in [LinearSolver::Direct, LinearSolver::Iterative] {
        let mut bdf_spec = base_spec.clone();
        bdf_spec.solver = solver;
        let res_bdf = solve_heat_bdf2_with_source::<2, _>(
            &mesh,
            &bdf_spec,
            &UniformSource,
            TransientHeatOptions { bdf2_substeps: 4, force_bdf2: true },
        )
        .expect("all-insulated fixed BDF2 heat_transient");
        check_adiabatic(&res_bdf, &format!("simplex fixed BDF2 ({solver:?})"), 1e-11);
    }

    // 4. Branch 4: `solve_heat_mixed` on native Hex meshes (adaptive, dense gen_eigh <= 2500, and fixed BDF2 > 2500 DOFs)
    let hex_small = build_hex_box_mesh(10e-6, 10e-6, 10e-6, 3, 3, 3);
    assert!(!hex_small.is_pure_simplex());
    let mut mixed_spec = base_spec.clone();
    mixed_spec.order = 1;
    mixed_spec.bcs.clear(); // completely empty BCs (pure natural Neumann)

    let res_mixed_adapt =
        solve_heat_mixed(&hex_small, &mixed_spec.clone().with_time_stepper("adaptive").with_tol(1e-6))
            .expect("mixed adaptive all-insulated");
    assert_eq!(res_mixed_adapt.diagnostics.as_ref().map(|d| d.solver_kind.as_str()), Some("ts_bdf_adaptive"));
    check_adiabatic(&res_mixed_adapt, "mixed Hex adaptive BDF", 1e-8);

    let res_mixed_eigh = solve_heat_mixed(&hex_small, &mixed_spec).expect("mixed dense gen_eigh all-insulated");
    assert_eq!(res_mixed_eigh.diagnostics.as_ref().map(|d| d.solver_kind.as_str()), Some("dense_eigh"));
    check_adiabatic(&res_mixed_eigh, "mixed Hex dense gen_eigh", 1e-12);

    // 14 x 14 x 14 Hex P1 mesh has 15^3 = 3375 > 2500 free DOFs -> exercises fixed BDF2 branch in solve_heat_mixed!
    let hex_large = build_hex_box_mesh(10e-6, 10e-6, 10e-6, 14, 14, 14);
    let res_mixed_bdf2 = solve_heat_mixed(&hex_large, &mixed_spec).expect("mixed >2500 DOFs fixed BDF2 all-insulated");
    assert!(
        res_mixed_bdf2.log.iter().any(|l| l.contains("BDF2")),
        "expected mixed fixed BDF2 path for 3375 DOFs, got {:?}",
        res_mixed_bdf2.log
    );
    check_adiabatic(&res_mixed_bdf2, "mixed Hex fixed BDF2 (3375 DOFs)", 1e-11);

    // Verify mid-range (.000000 trimmed / {:.6} contract-compatible) and large scientific time labels as well
    let mut mid_spec = base_spec.clone();
    mid_spec.study = Study::HeatTransient { t_end: 1.0, n_out: 2, t0: "300.0".into() };
    mid_spec.materials.default.insert("Q".into(), 0.0);
    let res_mid = solve_heat(&mesh, &mid_spec).unwrap();
    assert_eq!(res_mid.solutions[0].label, "t = 0 s");
    assert_eq!(res_mid.solutions[1].label, "t = 0.500000 s");
    assert_eq!(res_mid.solutions[2].label, "t = 1 s");

    let mut big_spec = mid_spec.clone();
    big_spec.study = Study::HeatTransient { t_end: 2.0e4, n_out: 2, t0: "300.0".into() };
    let res_big = solve_heat(&mesh, &big_spec).unwrap();
    assert_eq!(res_big.solutions[1].label, "t = 1.0000e4 s");
    assert_eq!(res_big.solutions[2].label, "t = 2.0000e4 s");

    // 5. Strict guards preserved on `HeatStationary` (simplex, mixed, and stage-level) and `prager_synge`
    let mut stat_spec = Problem::new(Study::HeatStationary, 1);
    stat_spec.materials.default.insert("k".into(), k_cond);
    stat_spec.materials.default.insert("Q".into(), 100.0);
    let err_stat = solve_heat(&mesh, &stat_spec).expect_err("all-insulated HeatStationary must fail");
    assert!(err_stat.contains("needs a fixed-temperature, convection, or radiation boundary"), "{err_stat}");
    let err_stat_mixed =
        solve_heat_mixed(&hex_small, &stat_spec).expect_err("mixed all-insulated HeatStationary must fail");
    assert!(
        err_stat_mixed.contains("needs a fixed-temperature, convection, or radiation boundary"),
        "{err_stat_mixed}"
    );
    // Even if assembled with HeatTransient and passed to solve_heat_states with HeatStationary:
    let tr_sys = assemble_heat(&mesh, &mid_spec).expect("assemble_heat succeeds for HeatTransient");
    let err_stage = match solve_heat_states(&mesh, &stat_spec, &tr_sys) {
        Ok(_) => panic!("solve_heat_states must still reject all-insulated HeatStationary"),
        Err(e) => e,
    };
    assert!(err_stage.contains("needs a fixed-temperature, convection, or radiation boundary"), "{err_stage}");

    // Prager-Synge guard in electrostatics remains strictly enforced when rho_v != 0
    let mut es_ps = Problem::new(Study::Electrostatic, 1).with_flux_bounds("report");
    es_ps.materials.default.insert("eps_r".into(), 1.0);
    es_ps.materials.default.insert("rho_v".into(), 1.0e-3);
    es_ps.bcs =
        vec![Bc { labels: vec![1], kind: BcKind::Potential(1.0) }, Bc { labels: vec![4], kind: BcKind::Ground }];
    let err_ps = common::try_solve(&mesh, &es_ps).expect_err("prager_synge must reject non-zero rho_v");
    assert!(err_ps.contains("source-free electrostatics"), "{err_ps}");
}

#[test]
fn g2a_6_pure_robin_farfield_amg_cg_and_thin_geometry_conductance_warning() {
    // 1. Well-proportioned 3D cube [-0.05, 0.05]^3 with pure-Robin `far_field` (NO fixed-temperature Dirichlet BCs!)
    //    solved via AMG-CG (`LinearSolver::Iterative`) vs `LinearSolver::Direct` on both simplex and mixed Hex meshes.
    let hex_cube = build_hex_box_mesh(0.10, 0.10, 0.10, 8, 8, 8);
    let simplex_cube = split_hex_mesh_to_tets(&hex_cube);

    let mut prob_dir = Problem::new(Study::HeatStationary, 1).with_farfield_t_inf(300.0).with_tol(1e-10);
    prob_dir.solver = LinearSolver::Direct;
    prob_dir.materials.default.insert("k".into(), 100.0);
    prob_dir.materials.default.insert("Q".into(), 5.0e5);
    prob_dir.bcs = vec![Bc {
        labels: vec![1, 2, 3, 4, 5, 6],
        kind: BcKind::FarField { order: 1, decay_power: 1.0, center: None },
    }];

    let mut prob_it = prob_dir.clone();
    prob_it.solver = LinearSolver::Iterative;

    let res_s_dir = solve_heat(&simplex_cube, &prob_dir).expect("simplex pure-Robin direct solve");
    let res_s_it = solve_heat(&simplex_cube, &prob_it).expect("simplex pure-Robin AMG-CG solve");
    let d_s_it = res_s_it.diagnostics.as_ref().unwrap();
    assert_eq!(d_s_it.solver_kind, "amg_pcg", "pure-Robin Iterative must use AMG-CG, not skip on fixed.is_empty()");
    assert!(d_s_it.converged && d_s_it.iterations.is_some_and(|it| it > 0));
    assert!(
        !d_s_it.warnings.iter().any(|w| w.code == "farfield_robin_ill_conditioned"),
        "well-proportioned cube must not emit ill-conditioned far_field warning: {:?}",
        d_s_it.warnings
    );
    let diff_s = common::maxdiff(
        &res_s_dir.solutions[0].field("T").unwrap().values,
        &res_s_it.solutions[0].field("T").unwrap().values,
    );
    assert!(diff_s < 1e-6, "simplex pure-Robin AMG-CG vs Direct diff = {diff_s:e}");

    let res_m_dir = solve_heat_mixed(&hex_cube, &prob_dir).expect("mixed pure-Robin direct solve");
    let res_m_it = solve_heat_mixed(&hex_cube, &prob_it).expect("mixed pure-Robin AMG-CG solve");
    let d_m_it = res_m_it.diagnostics.as_ref().unwrap();
    assert_eq!(d_m_it.solver_kind, "amg_pcg", "mixed pure-Robin Iterative must use AMG-CG");
    assert!(d_m_it.converged);
    let diff_m = common::maxdiff(
        &res_m_dir.solutions[0].field("T").unwrap().values,
        &res_m_it.solutions[0].field("T").unwrap().values,
    );
    assert!(diff_m < 1e-6, "mixed pure-Robin AMG-CG vs Direct diff = {diff_m:e}");

    // 2. Thin / high-aspect-ratio 3D wafer (10 mm x 10 mm x 100 um -> aspect ratio 100:1) with pure-Robin `far_field`
    //    and no `ref_labels`: must emit `farfield_robin_ill_conditioned` warning on both simplex and mixed paths!
    let thin_hex = build_hex_box_mesh(10.0e-3, 10.0e-3, 100.0e-6, 6, 6, 2);
    let thin_simplex = split_hex_mesh_to_tets(&thin_hex);
    let res_thin_s = solve_heat(&thin_simplex, &prob_it).expect("thin wafer simplex pure-Robin solve");
    let d_thin_s = res_thin_s.diagnostics.as_ref().unwrap();
    assert!(
        d_thin_s
            .warnings
            .iter()
            .any(|w| w.code == "farfield_robin_ill_conditioned" && w.severity == DiagnosticSeverity::Warning),
        "expected farfield_robin_ill_conditioned warning on 100:1 thin wafer without ref_labels, got {:?}",
        d_thin_s.warnings
    );

    let res_thin_m = solve_heat_mixed(&thin_hex, &prob_it).expect("thin wafer mixed pure-Robin solve");
    let d_thin_m = res_thin_m.diagnostics.as_ref().unwrap();
    assert!(
        d_thin_m
            .warnings
            .iter()
            .any(|w| w.code == "farfield_robin_ill_conditioned" && w.severity == DiagnosticSeverity::Warning),
        "expected farfield_robin_ill_conditioned warning on mixed thin wafer, got {:?}",
        d_thin_m.warnings
    );
}

#[test]
fn o2_7_vacuum_material_solves_in_electro_and_rejects_cleanly_in_heat() {
    let lib = Arc::new(
        Library::load_dir(&Path::new(env!("CARGO_MANIFEST_DIR")).join("../../materials"))
            .expect("load shipped materials library"),
    );
    let vac = lib.get("vacuum").expect("materials/vacuum.toml must exist in library");
    assert_eq!(vac.format, 2);
    let scalars = vac.legacy_scalars();
    assert_eq!(scalars.get("eps_r").copied(), Some(1.0));
    assert_eq!(scalars.get("mu_r").copied(), Some(1.0));
    assert_eq!(scalars.get("sigma").copied(), Some(0.0));
    assert!(!scalars.contains_key("k"), "vacuum must not define nonzero or zero Fourier conductivity k");
    let nk = vac.optical.as_ref().expect("vacuum [optical]").nk(0, 1.55e-6, None).expect("vacuum n(1550 nm)");
    assert_eq!((nk.0, nk.1), (1.0, 0.0));

    struct SimpleLabels;
    impl LabelResolver for SimpleLabels {
        fn domains(&self, name: &str) -> Result<Vec<i32>, Error> {
            match name {
                "gap" => Ok(vec![1]),
                _ => Err(Error::invalid(format!("unknown domain '{name}'"))),
            }
        }
        fn boundaries(&self, name: &str) -> Result<Vec<i32>, Error> {
            match name {
                "bot" => Ok(vec![2]),
                "top" => Ok(vec![3]),
                _ => Err(Error::invalid(format!("unknown boundary '{name}'"))),
            }
        }
    }

    let (w, d) = (2.0e-3, 0.5e-3);
    let mesh = Mesh::from_solver_mesh(&common::rect(w, d, 8, 4)).unwrap();

    // 1. `dfs::electro` solves cleanly with `"vacuum"` and reproduces exact parallel-plate capacitance C = eps0 * w / d
    let mut es_spec = ProblemSpec::new("dfs", 2, "electrostatic");
    es_spec.materials.insert("gap".into(), MaterialAssign::Named("vacuum".into()));
    es_spec.bcs = vec![
        BcSpec { on: "top".into(), kind: "potential".into(), params: json!({ "value": 1.0 }) },
        BcSpec { on: "bot".into(), kind: "ground".into(), params: json!({}) },
    ];
    let mut ctx = Ctx::new(&SimpleLabels);
    ctx.library = Some(Arc::clone(&lib));
    let es_res = Dfs.solve(&mesh, &es_spec, &mut ctx).expect("dfs::electro with 'vacuum' must solve cleanly");
    let c_got = es_res.scalar("capacitance").expect("capacitance scalar");
    let c_exact = EPS0 * w / d;
    assert!(((c_got - c_exact) / c_exact).abs() < 1e-10, "vacuum capacitor {c_got:e} vs {c_exact:e}");

    // 2. `dfs::heat` (`heat_stationary` and `heat_transient`) rejects `"vacuum"` cleanly without NaN or div0
    for (study, params) in
        [("heat_stationary", json!({})), ("heat_transient", json!({ "t_end": 1.0e-6, "n_out": 2, "t0": "300.0" }))]
    {
        let mut h_spec = ProblemSpec::new("dfs", 1, study);
        h_spec.materials.insert("gap".into(), MaterialAssign::Named("vacuum".into()));
        h_spec.bcs = vec![
            BcSpec { on: "top".into(), kind: "temperature".into(), params: json!({ "value": 350.0 }) },
            BcSpec { on: "bot".into(), kind: "temperature".into(), params: json!({ "value": 300.0 }) },
        ];
        h_spec.study.params = params;
        let mut h_ctx = Ctx::new(&SimpleLabels);
        h_ctx.library = Some(Arc::clone(&lib));
        let err = Dfs.solve(&mesh, &h_spec, &mut h_ctx).expect_err("dfs::heat must reject 'vacuum' cleanly");
        let msg = err.to_string();
        assert!(
            msg.contains("'k'") || msg.contains("conductivity"),
            "{study} with 'vacuum' should report missing thermal conductivity 'k', got: {msg}"
        );
    }
}

#[test]
fn ux_s1_3_uncertified_coarse_electro_emits_non_fatal_warning() {
    let mesh = common::block(1.0e-3, 1.0e-3, 1.0e-3, 3, 3, 3);
    let mut prob = Problem::new(Study::Electrostatic, 1);
    prob.bcs = vec![
        Bc { labels: vec![1], kind: BcKind::Terminal("top".into()) },
        Bc { labels: vec![6], kind: BcKind::Ground },
    ];

    // Default `adapt_passes == 1` and `flux_bounds == "none"`: emits non-fatal Warning, stays `converged == true`.
    let res_uncert = nyx_dfs::solve_electrostatics(&mesh, &prob).expect("electrostatics solve");
    let diag_uncert = res_uncert.diagnostics.as_ref().expect("electrostatics diagnostics");
    assert!(diag_uncert.converged, "UX-S1-3 warning must not flip converged to false");
    assert!(
        diag_uncert
            .warnings
            .iter()
            .any(|w| w.code == "uncertified_spatial_discretization" && w.severity == DiagnosticSeverity::Warning),
        "expected uncertified_spatial_discretization Warning when adapt_passes=1 & flux_bounds=none, got {:?}",
        diag_uncert.warnings
    );

    // Enabling `flux_bounds = "report"` certifies spatial discretization and suppresses the warning.
    let prob_cert = prob.clone().with_flux_bounds("report");
    let res_cert = nyx_dfs::solve_electrostatics(&mesh, &prob_cert).expect("certified electrostatics solve");
    let diag_cert = res_cert.diagnostics.as_ref().expect("certified diagnostics");
    assert!(diag_cert.converged);
    assert!(
        !diag_cert.warnings.iter().any(|w| w.code == "uncertified_spatial_discretization"),
        "flux_bounds='report' must suppress uncertified_spatial_discretization warning: {:?}",
        diag_cert.warnings
    );

    // Mixed-cell path (`solve_electrostatics_mixed`) also emits the non-fatal Warning when uncertified.
    let hex_mesh = build_hex_box_mesh(1.0e-3, 1.0e-3, 1.0e-3, 2, 2, 2);
    let res_mixed = nyx_dfs::solve_electrostatics_mixed(&hex_mesh, &prob).expect("mixed electrostatics solve");
    let diag_mixed = res_mixed.diagnostics.as_ref().expect("mixed diagnostics");
    assert!(diag_mixed.converged);
    assert!(
        diag_mixed
            .warnings
            .iter()
            .any(|w| w.code == "uncertified_spatial_discretization" && w.severity == DiagnosticSeverity::Warning),
        "expected uncertified_spatial_discretization Warning on mixed electrostatics, got {:?}",
        diag_mixed.warnings
    );
}
