// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Verification suite for cQED electrostatic solvers (QFR-2, QFR-3 part 2, QFR-4):
//! * QFR-2: Two-level P1-iso-P2 + Thomas vertical-line AMG smoother + simultaneous multi-RHS Block-CG,
//!   matching Direct Cholesky to `< 1e-8` rel and bit-identical (`0.0` drift) across `NYX_THREADS=1` vs `4`.
//! * QFR-3: Barsoum quarter-point P2 mid-edge node enrichment (`singular_edges = "quarter_point"`) on
//!   3D tetrahedra meeting open conductor sheet perimeter edges, with positive `CurvedTet` Jacobian validation.
//! * QFR-4: 2D layered-dielectric boundary-element solver (`formulation = "planar_bem"`, `richardson = true`),
//!   exact layered Green's function limits (`t -> inf`, `t -> 0`, grounded backplane `k23 = -1`), analytical
//!   isolated disk `C = 8 eps0 eps_eff R` (`< 0.5%`), and `< 2%` agreement with 3D `volumetric_fem`.

use femcore::fem::{quad_rule_collapsed, CurvedTet};
use femcore::linalg::driver::dense_eigh;
use femcore::meshing::geomdrive::{evaluate, mesh_geom_2d, GeomMeshOpts, MeshedGeom};
use femcore::meshing::{mesh_model, MeshPlan};
use femcore::props::LinearSolver;
use femcore::vvuq::assert_convergence_rate;
use geom::expr::Expr;
use geom::model::{Model, RegionKind};
use geom::select::Selector;
use nyx_dfs::ac_loss::solve_electrostatics_with_ac_loss;
use nyx_dfs::electro::enrich_quarter_point_mesh;
use nyx_dfs::planar_bem::{layered_greens_function, solve_planar_bem_with_stack, LayeredStack};
use nyx_dfs::{solve_electrostatics, Bc, BcKind, Dfs, Problem, Study, EPS0};
use nyx_physics::{CapacitanceMatrixData, Ctx, LabelResolver, MaterialAssign, Mesh, Physics, ProblemSpec, TlsMeta};
use serde_json::json;
use std::collections::BTreeSet;
use std::f64::consts::PI;

fn pt(x: f64, y: f64) -> [Expr; 2] {
    [Expr::Num(x), Expr::Num(y)]
}

/// Builds a 3-terminal planar transmon + coupler 3D sheet-stack model on a layered Si/Vacuum box.
fn build_transmon_3port_model(global_h: f64, pad_edge_h: f64, z_box: f64) -> (MeshedGeom, Problem) {
    let mut m = Model::new_3d();
    let sub = m.box_("substrate", (-300e-6, -300e-6, -z_box), (300e-6, 300e-6, 0.0));
    let vac = m.box_("vacuum", (-300e-6, -300e-6, 0.0), (300e-6, 300e-6, z_box));

    let p1 = m.polygons(
        "p1_poly",
        vec![vec![pt(-160e-6, -50e-6), pt(-60e-6, -50e-6), pt(-60e-6, 50e-6), pt(-160e-6, 50e-6)]],
        vec![],
    );
    let p2 = m.polygons(
        "p2_poly",
        vec![vec![pt(-20e-6, -50e-6), pt(80e-6, -50e-6), pt(80e-6, 50e-6), pt(-20e-6, 50e-6)]],
        vec![],
    );
    let c = m.polygons(
        "c_poly",
        vec![vec![pt(120e-6, -50e-6), pt(180e-6, -50e-6), pt(180e-6, 50e-6), pt(120e-6, 50e-6)]],
        vec![],
    );

    m.sheet("pad_1", p1, 0.0);
    m.sheet("pad_2", p2, 0.0);
    m.sheet("coupler", c, 0.0);
    m.overlay(&[("substrate", sub), ("vacuum", vac)]);

    for s in ["pad_1:edge", "pad_2:edge", "coupler:edge"] {
        m.size(
            &format!("sz_{}", s.replace(':', "_")),
            Selector::parse(s).unwrap(),
            Some(Expr::Num(pad_edge_h)),
            None,
            None,
        );
    }
    for s in ["pad_1", "pad_2", "coupler"] {
        m.size(&format!("sz_face_{s}"), Selector::Name(s.into()), Some(Expr::Num(pad_edge_h * 1.5)), None, None);
    }

    let g = mesh_model(&m.list, &MeshPlan::simple(global_h)).unwrap();
    let sub_dom = g.domain("substrate").unwrap();
    let vac_dom = g.domain("vacuum").unwrap();

    let mut prob = Problem::new(Study::Electrostatic, 2);
    prob.materials.set(sub_dom, "eps_r", 11.45);
    prob.materials.set(vac_dom, "eps_r", 1.0);
    prob.domain_names.insert(sub_dom, "substrate".into());
    prob.domain_names.insert(vac_dom, "vacuum".into());

    let p1_labs = g.boundary("pad_1");
    let p2_labs = g.boundary("pad_2");
    let c_labs = g.boundary("coupler");
    let sheet_set: BTreeSet<i32> = p1_labs.iter().chain(&p2_labs).chain(&c_labs).copied().collect();
    let ext = g.mesh.exterior_facets();
    let mut ground_labs = Vec::new();
    for (f, &is_ext) in ext.iter().enumerate() {
        let lab = g.mesh.facet_labels[f];
        if is_ext && !sheet_set.contains(&lab) && !ground_labs.contains(&lab) {
            ground_labs.push(lab);
        }
    }

    prob.bcs = vec![
        Bc { labels: p1_labs, kind: BcKind::Terminal("pad_1".into()) },
        Bc { labels: p2_labs, kind: BcKind::Terminal("pad_2".into()) },
        Bc { labels: c_labs, kind: BcKind::Terminal("coupler".into()) },
        Bc { labels: ground_labs, kind: BcKind::Ground },
    ];
    (g, prob)
}

#[test]
fn test_qfr2_block_cg_line_amg_matches_direct_and_is_bit_deterministic_across_threads() {
    // Subprocess worker mode for multi-process NYX_THREADS=1 vs 4 bit-identity verification:
    if let Ok(mode) = std::env::var("NYX_QFR2_SUBPROC_CHECK") {
        let (g, mut prob) = build_transmon_3port_model(85e-6, 20e-6, 120e-6);
        prob.solver = if mode == "direct" { LinearSolver::Direct } else { LinearSolver::Iterative };
        prob.tol = 1e-11;
        prob.amg_line_smooth = true;
        let res = solve_electrostatics(&g.mesh, &prob).unwrap();
        let cap = CapacitanceMatrixData::of(&res).unwrap();
        let mut bits: Vec<u64> = Vec::new();
        for row in &cap.maxwell_matrix_f {
            for &v in row {
                bits.push(v.to_bits());
            }
        }
        // Also include potential field checksums from all 3 terminal solutions
        for sol in &res.solutions {
            for &v in sol.fields[0].values.iter().step_by(7) {
                bits.push(v.to_bits());
            }
        }
        println!("NYX_QFR2_BITS:{}", serde_json::to_string(&bits).unwrap());
        return;
    }

    // 1. In-process test on both standard and thin-layer (high-z-aspect-ratio) 3D sheet meshes:
    for &z_box in &[120e-6, 25e-6] {
        let (g, mut prob_direct) = build_transmon_3port_model(85e-6, 20e-6, z_box);
        let (p1_cols, p2_cols) = femcore::fem::detect_vertical_columns(&g.mesh, 2);
        assert!(
            !p1_cols.is_empty() && !p2_cols.is_empty(),
            "expected vertical prismatic columns to be auto-detected on 3D sheet mesh"
        );

        prob_direct.solver = LinearSolver::Direct;
        let res_direct = solve_electrostatics(&g.mesh, &prob_direct).unwrap();
        let cap_direct = CapacitanceMatrixData::of(&res_direct).unwrap();

        let mut prob_amg = prob_direct.clone();
        prob_amg.solver = LinearSolver::Iterative;
        prob_amg.tol = 1e-12;
        prob_amg.amg_line_smooth = true;
        let res_amg = solve_electrostatics(&g.mesh, &prob_amg).unwrap();
        let cap_amg = CapacitanceMatrixData::of(&res_amg).unwrap();

        assert!(
            res_amg.log.iter().any(|l| l.contains("vertical-line columns") && l.contains("block iterations")),
            "expected vertical-line smoother and block iterations in AMG log, got {:?}",
            res_amg.log
        );

        let mut max_rel_err = 0.0_f64;
        for i in 0..3 {
            for j in 0..3 {
                let cd = cap_direct.maxwell_matrix_f[i][j];
                let ca = cap_amg.maxwell_matrix_f[i][j];
                let rel = (ca - cd).abs() / cd.abs().max(1e-30);
                max_rel_err = max_rel_err.max(rel);
            }
        }
        eprintln!(
            "QFR-2 (z_box={z_box:.1e} m): Block-CG + line-AMG vs Direct Cholesky max_rel_err = {max_rel_err:.3e}"
        );
        assert!(
            max_rel_err < 1e-8,
            "Block-CG + line-AMG vs Direct Cholesky relative error {max_rel_err:e} exceeds 1e-8"
        );
    }

    // 2. Spawn child processes with NYX_THREADS=1 and NYX_THREADS=4 to verify 0.0 bit drift:
    let exe = std::env::current_exe().unwrap();
    let run_subproc = |threads: &str, mode: &str| -> Vec<u64> {
        let out = std::process::Command::new(&exe)
            .arg("--exact")
            .arg("qcap_solvers::test_qfr2_block_cg_line_amg_matches_direct_and_is_bit_deterministic_across_threads")
            .arg("--nocapture")
            .env("NYX_THREADS", threads)
            .env("NYX_QFR2_SUBPROC_CHECK", mode)
            .output()
            .expect("failed to spawn child test process");
        assert!(out.status.success(), "child process failed: {}", String::from_utf8_lossy(&out.stderr));
        let stdout = String::from_utf8_lossy(&out.stdout);
        let line = stdout
            .lines()
            .find_map(|l| l.strip_prefix("NYX_QFR2_BITS:"))
            .expect("missing NYX_QFR2_BITS line in child stdout");
        serde_json::from_str(line).unwrap()
    };

    let bits_amg_t1 = run_subproc("1", "amg");
    let bits_amg_t4 = run_subproc("4", "amg");
    assert_eq!(
        bits_amg_t1, bits_amg_t4,
        "Block-CG + line-AMG solutions must be 100% bit-identical (0.0 drift) between NYX_THREADS=1 and NYX_THREADS=4"
    );

    let bits_dir_t1 = run_subproc("1", "direct");
    let bits_dir_t4 = run_subproc("4", "direct");
    assert_eq!(
        bits_dir_t1, bits_dir_t4,
        "Direct Cholesky solutions must be 100% bit-identical (0.0 drift) between NYX_THREADS=1 and NYX_THREADS=4"
    );
}

/// Builds a 3D coplanar strip capacitor on a Si/Vacuum stack for quarter-point singularity testing.
fn build_coplanar_strip_mesh(global_h: f64, edge_h: f64) -> (MeshedGeom, Problem) {
    let mut m = Model::new_3d();
    let sub = m.box_("substrate", (-180e-6, -120e-6, -100e-6), (180e-6, 120e-6, 0.0));
    let vac = m.box_("vacuum", (-180e-6, -120e-6, 0.0), (180e-6, 120e-6, 100e-6));

    let s1 = m.polygons(
        "s1_poly",
        vec![vec![pt(-90e-6, -40e-6), pt(-15e-6, -40e-6), pt(-15e-6, 40e-6), pt(-90e-6, 40e-6)]],
        vec![],
    );
    let s2 = m.polygons(
        "s2_poly",
        vec![vec![pt(15e-6, -40e-6), pt(90e-6, -40e-6), pt(90e-6, 40e-6), pt(15e-6, 40e-6)]],
        vec![],
    );
    m.sheet("strip_1", s1, 0.0);
    m.sheet("strip_2", s2, 0.0);
    m.overlay(&[("substrate", sub), ("vacuum", vac)]);

    for s in ["strip_1:edge", "strip_2:edge"] {
        m.size(
            &format!("sz_{}", s.replace(':', "_")),
            Selector::parse(s).unwrap(),
            Some(Expr::Num(edge_h)),
            None,
            None,
        );
    }
    let g = mesh_model(&m.list, &MeshPlan::simple(global_h)).unwrap();
    let sub_dom = g.domain("substrate").unwrap();
    let vac_dom = g.domain("vacuum").unwrap();

    let mut prob = Problem::new(Study::Electrostatic, 2);
    prob.materials.set(sub_dom, "eps_r", 11.45);
    prob.materials.set(vac_dom, "eps_r", 1.0);
    prob.domain_names.insert(sub_dom, "substrate".into());
    prob.domain_names.insert(vac_dom, "vacuum".into());

    let s1_labs = g.boundary("strip_1");
    let s2_labs = g.boundary("strip_2");
    let sheet_set: BTreeSet<i32> = s1_labs.iter().chain(&s2_labs).copied().collect();
    let ext = g.mesh.exterior_facets();
    let mut ground_labs = Vec::new();
    for (f, &is_ext) in ext.iter().enumerate() {
        let lab = g.mesh.facet_labels[f];
        if is_ext && !sheet_set.contains(&lab) && !ground_labs.contains(&lab) {
            ground_labs.push(lab);
        }
    }
    prob.bcs = vec![
        Bc { labels: s1_labs, kind: BcKind::Terminal("strip_1".into()) },
        Bc { labels: s2_labs, kind: BcKind::Ground },
        Bc { labels: ground_labs, kind: BcKind::Ground },
    ];
    (g, prob)
}

#[test]
fn test_qfr3_quarter_point_singular_edge_enrichment_improves_p2_accuracy() {
    let (g_coarse, mut prob_none) = build_coplanar_strip_mesh(55e-6, 18e-6);
    let mut prob_qp = prob_none.clone().with_singular_edges("quarter_point");

    // 1. Verify `enrich_quarter_point_mesh` shifts rim-incident edges and every curved tet has det(J) * det0 > 0:
    let (enriched, n_rim, n_shifted) =
        enrich_quarter_point_mesh(&g_coarse.mesh, &prob_qp).expect("quarter-point enrichment must activate");
    assert!(n_rim > 0 && n_shifted > 0);
    assert!(enriched.has_curved());
    let cquad = quad_rule_collapsed(6);
    let mut curved_cells = 0usize;
    for c in 0..enriched.n_cells() {
        if enriched.cell_is_curved(c) {
            curved_cells += 1;
            let cv = enriched.cell(c);
            let mut v4 = [[0.0; 3]; 4];
            for i in 0..4 {
                let p = enriched.point(cv[i] as usize);
                v4[i] = [p[0], p[1], p[2]];
            }
            let det0 = CurvedTet::straight(v4).jacobian(&[0.25, 0.25, 0.25, 0.25]).1;
            let ct = CurvedTet::new(enriched.cell_geometry_nodes(c));
            for lam in &cquad.lam {
                let (_, det) = ct.jacobian(&[lam[0], lam[1], lam[2], lam[3]]);
                assert!(
                    det * det0 > 0.0,
                    "inverted or singular CurvedTet Jacobian on cell {c}: det={det:e}, det0={det0:e}"
                );
            }
        }
    }
    assert!(curved_cells > 0);

    // 2. Compare coarse standard P2 vs coarse quarter-point P2 against a fine P2 reference mesh:
    prob_none.singular_edges = "none".into();
    let res_none = solve_electrostatics(&g_coarse.mesh, &prob_none).unwrap();
    let c_none = CapacitanceMatrixData::of(&res_none).unwrap().maxwell_matrix_f[0][0];

    prob_qp.singular_edges = "quarter_point".into();
    let res_qp = solve_electrostatics(&g_coarse.mesh, &prob_qp).unwrap();
    assert!(
        res_qp.log.iter().any(|l| l.contains("singular_edges=quarter_point")),
        "expected quarter-point log entry, got {:?}",
        res_qp.log
    );
    let c_qp = CapacitanceMatrixData::of(&res_qp).unwrap().maxwell_matrix_f[0][0];

    let (g_fine, prob_fine) = build_coplanar_strip_mesh(36e-6, 8.0e-6);
    let res_fine = solve_electrostatics(&g_fine.mesh, &prob_fine).unwrap();
    let c_fine = CapacitanceMatrixData::of(&res_fine).unwrap().maxwell_matrix_f[0][0];

    let err_none = (c_none - c_fine).abs() / c_fine;
    let err_qp = (c_qp - c_fine).abs() / c_fine;
    eprintln!(
        "QFR-3 quarter-point enrichment: C_none={c_none:.6e} F (err {:.3}%), C_qp={c_qp:.6e} F (err {:.3}%), C_fine={c_fine:.6e} F",
        err_none * 100.0,
        err_qp * 100.0
    );
    assert!(
        err_qp < err_none,
        "quarter-point enrichment must reduce single-grid error against fine reference (err_qp={err_qp:.4e} vs err_none={err_none:.4e})"
    );
}

#[test]
fn test_qfr4_layered_greens_function_limits_and_isolated_disk_analytic() {
    let rho = 50.0e-6;
    let eps1 = 1.0;
    let eps2 = 11.45;
    let eps3 = 2.1;

    // Limit 1: t_sub -> inf (thick substrate half-space limit)
    let stack_inf =
        LayeredStack { eps_top: eps1, eps_sub: eps2, eps_bot: eps3, t_sub: 1.0e6, grounded_backplane: false };
    let g_inf = layered_greens_function(rho, &stack_inf);
    let g_inf_exact = 1.0 / (4.0 * PI * EPS0 * 0.5 * (eps1 + eps2) * rho);
    let rel_inf = (g_inf - g_inf_exact).abs() / g_inf_exact;
    assert!(rel_inf < 1e-10, "t -> inf Green's function limit failed: rel_err = {rel_inf:e}");

    // Limit 2: t_sub -> 0 (vanishing substrate slab limit -> interface between eps1 and eps3)
    let stack_zero =
        LayeredStack { eps_top: eps1, eps_sub: eps2, eps_bot: eps3, t_sub: 1.0e-13, grounded_backplane: false };
    let g_zero = layered_greens_function(rho, &stack_zero);
    let g_zero_exact = 1.0 / (4.0 * PI * EPS0 * 0.5 * (eps1 + eps3) * rho);
    let rel_zero = (g_zero - g_zero_exact).abs() / g_zero_exact;
    assert!(rel_zero < 1e-10, "t -> 0 Green's function limit failed: rel_err = {rel_zero:e}");

    // Limit 3: Grounded backplane (k23 = -1, eps1 = eps2 = eps_r -> single image at 2*t_sub)
    let t_gp = 40.0e-6;
    let stack_gp = LayeredStack { eps_top: eps2, eps_sub: eps2, eps_bot: 1.0, t_sub: t_gp, grounded_backplane: true };
    let g_gp = layered_greens_function(rho, &stack_gp);
    let g_gp_exact = (1.0 / (4.0 * PI * EPS0 * eps2)) * (1.0 / rho - 1.0 / (rho * rho + (2.0 * t_gp).powi(2)).sqrt());
    let rel_gp = (g_gp - g_gp_exact).abs() / g_gp_exact;
    assert!(rel_gp < 1e-14, "grounded backplane Green's function limit failed: rel_err = {rel_gp:e}");

    // Isolated circular disk of radius R = 100 um on interface between eps1 = 1.0 and eps2 = 11.45:
    // Exact analytical capacitance: C_exact = 8 * eps0 * eps_eff * R
    let r_disk = 100.0e-6;
    let eps_eff = 0.5 * (eps1 + eps2);
    let c_disk_exact = 8.0 * EPS0 * eps_eff * r_disk;

    let mut m2 = Model::new_2d();
    let d_id = m2.circle("disk", (0.0, 0.0), r_disk);
    m2.overlay_full(&[("disk", d_id, RegionKind::Material, None)], &[]);
    let mut opts = GeomMeshOpts::new(14.0e-6);
    opts.max_dev = Some(14.0e-6 / 60.0);
    let g2 = mesh_geom_2d(evaluate(&m2.list).unwrap(), &opts).unwrap();
    let disk_bnds = g2.mesh.boundary_labels();

    let mut prob_disk = Problem::new(Study::Electrostatic, 1).with_formulation("planar_bem").with_richardson(true);
    prob_disk.materials.default.insert("eps_r".into(), eps_eff);
    prob_disk.bcs = vec![Bc { labels: disk_bnds, kind: BcKind::Terminal("disk".into()) }];

    let res_disk = solve_planar_bem_with_stack(
        &g2.mesh,
        &prob_disk,
        Some(LayeredStack {
            eps_top: eps1,
            eps_sub: eps2,
            eps_bot: eps2,
            t_sub: f64::INFINITY,
            grounded_backplane: false,
        }),
    )
    .unwrap();
    let cap_disk = CapacitanceMatrixData::of(&res_disk).unwrap();
    let c_bem = cap_disk.maxwell_matrix_f[0][0];
    let rel_err_disk = (c_bem - c_disk_exact).abs() / c_disk_exact;
    eprintln!(
        "QFR-4 isolated circular disk (R=100 um, eps_eff={eps_eff}): C_bem = {c_bem:.6e} F, C_exact = {c_disk_exact:.6e} F, rel_err = {:.4}%",
        rel_err_disk * 100.0
    );
    assert!(
        rel_err_disk < 0.005,
        "planar_bem isolated disk relative error {:.4}% exceeds 0.5% threshold",
        rel_err_disk * 100.0
    );
}

#[test]
fn test_qfr4_planar_bem_agrees_with_3d_volumetric_fem_on_coplanar_strip_on_si() {
    // 3D coplanar strip on a Silicon substrate (eps_2 = 11.45, thickness t_sub = 40 um) with Vacuum above (eps_1 = 1.0)
    // and a grounded backplane at z = -40 um (`substrate.zmin`).
    let t_sub = 40.0e-6;
    let mut m = Model::new_3d();
    let sub = m.box_("substrate", (-240e-6, -240e-6, -t_sub), (240e-6, 240e-6, 0.0));
    let vac = m.box_("vacuum", (-240e-6, -240e-6, 0.0), (240e-6, 240e-6, 160e-6));

    let strip_poly = m.polygons(
        "strip_poly",
        vec![vec![pt(-60e-6, -60e-6), pt(60e-6, -60e-6), pt(60e-6, 60e-6), pt(-60e-6, 60e-6)]],
        vec![],
    );
    m.sheet("strip", strip_poly, 0.0);
    m.overlay(&[("substrate", sub), ("vacuum", vac)]);
    m.size("sz_strip_edge", Selector::parse("strip:edge").unwrap(), Some(Expr::Num(11.0e-6)), None, None);
    m.size("sz_strip_face", Selector::Name("strip".into()), Some(Expr::Num(15.0e-6)), None, None);

    let g = mesh_model(&m.list, &MeshPlan::simple(48.0e-6)).unwrap();
    let sub_dom = g.domain("substrate").unwrap();
    let vac_dom = g.domain("vacuum").unwrap();
    let strip_labs = g.boundary("strip");

    // Identify bottom backplane facets at z = -t_sub
    let mut bot_labs = Vec::new();
    for f in 0..g.mesh.n_facets() {
        let fv = g.mesh.facet(f);
        if fv.iter().all(|&v| (g.mesh.point(v as usize)[2] + t_sub).abs() < 1e-9) {
            let lab = g.mesh.facet_labels[f];
            if !bot_labs.contains(&lab) {
                bot_labs.push(lab);
            }
        }
    }
    assert!(!bot_labs.is_empty(), "expected bottom backplane facets at z = -t_sub");

    let mut prob_fem =
        Problem::new(Study::Electrostatic, 2).with_formulation("volumetric_fem").with_singular_edges("quarter_point");
    prob_fem.materials.set(sub_dom, "eps_r", 11.45);
    prob_fem.materials.set(vac_dom, "eps_r", 1.0);
    prob_fem.domain_names.insert(sub_dom, "substrate".into());
    prob_fem.domain_names.insert(vac_dom, "vacuum".into());
    prob_fem.bcs = vec![
        Bc { labels: strip_labs.clone(), kind: BcKind::Terminal("strip".into()) },
        Bc { labels: bot_labs.clone(), kind: BcKind::Ground },
    ];

    let res_fem = solve_electrostatics(&g.mesh, &prob_fem).unwrap();
    let c_fem = CapacitanceMatrixData::of(&res_fem).unwrap().maxwell_matrix_f[0][0];

    let prob_bem = prob_fem.clone().with_formulation("planar_bem").with_richardson(true);
    let res_bem = solve_electrostatics(&g.mesh, &prob_bem).unwrap();
    let cap_bem = CapacitanceMatrixData::of(&res_bem).unwrap();
    let c_bem = cap_bem.maxwell_matrix_f[0][0];
    assert!(TlsMeta::of(&res_bem).is_some());

    let rel_diff = (c_bem - c_fem).abs() / c_fem;
    eprintln!(
        "QFR-4 strip-on-Si stack (t_sub=40 um, eps_sub=11.45): C_bem = {c_bem:.6e} F, C_fem = {c_fem:.6e} F, rel_diff = {:.3}%",
        rel_diff * 100.0
    );
    assert!(
        rel_diff < 0.02,
        "planar_bem vs 3D volumetric_fem relative difference {:.3}% exceeds 2.0% threshold",
        rel_diff * 100.0
    );

    // Also verify `ProblemSpec` envelope validation and decoding of the new study and physics parameters
    struct SimpleResolver {
        sub_dom: i32,
        vac_dom: i32,
        strip_labs: Vec<i32>,
        bot_labs: Vec<i32>,
    }
    impl LabelResolver for SimpleResolver {
        fn domains(&self, r: &str) -> Result<Vec<i32>, nyx_physics::Error> {
            match r {
                "substrate" => Ok(vec![self.sub_dom]),
                "vacuum" => Ok(vec![self.vac_dom]),
                _ => Err(nyx_physics::Error::invalid(format!("unknown domain {r}"))),
            }
        }
        fn boundaries(&self, s: &str) -> Result<Vec<i32>, nyx_physics::Error> {
            match s {
                "strip" => Ok(self.strip_labs.clone()),
                "backplane" => Ok(self.bot_labs.clone()),
                _ => Err(nyx_physics::Error::invalid(format!("unknown boundary {s}"))),
            }
        }
    }
    let mut spec = ProblemSpec::new("dfs", 2, "electrostatic");
    spec.study.params = json!({
        "formulation": "planar_bem",
        "singular_edges": "quarter_point",
        "richardson": true
    });
    spec.params = json!({
        "solver": "iterative",
        "tol": 1e-10,
        "amg_line_smooth": true
    });
    spec.materials.insert("substrate".into(), MaterialAssign::Props([("eps_r".into(), 11.45)].into()));
    spec.materials.insert("vacuum".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
    spec.bcs.push(nyx_physics::BcSpec {
        on: "strip".into(),
        kind: "terminal".into(),
        params: json!({ "name": "strip" }),
    });
    spec.bcs.push(nyx_physics::BcSpec {
        on: "backplane".into(),
        kind: "ground".into(),
        params: serde_json::Value::Null,
    });

    let resolver = SimpleResolver { sub_dom, vac_dom, strip_labs, bot_labs };
    let mut ctx = Ctx::new(&resolver);
    let res_env = Dfs.solve(&Mesh::from_solver_mesh(&g.mesh).unwrap(), &spec, &mut ctx).unwrap();
    let c_env = CapacitanceMatrixData::of(&res_env).unwrap().maxwell_matrix_f[0][0];
    assert_eq!(c_env.to_bits(), c_bem.to_bits());
}

#[test]
fn test_fr19_3d_isolated_disk_open_robin_bc_vs_analytic() {
    // 3D isolated conducting circular disk of radius a = 100 um at z = 0 in free space (eps_r = 1.0)
    // inside a compact box [-R_box, R_box]^3 with half-width R_box = 3*a = 300 um.
    // Exact free-space capacitance: C_exact = 8 * eps_0 * a = 7.08335025 fF.
    let a = 100.0e-6;
    let r_box = 3.0 * a;
    let c_exact = 8.0 * EPS0 * a;

    let mut m = Model::new_3d();
    let lower = m.box_("lower", (-r_box, -r_box, -r_box), (r_box, r_box, 0.0));
    let upper = m.box_("upper", (-r_box, -r_box, 0.0), (r_box, r_box, r_box));
    let disk_c = m.circle("disk_c", (0.0, 0.0), a);
    m.sheet("disk", disk_c, 0.0);
    m.overlay(&[("lower", lower), ("upper", upper)]);
    m.size("sz_disk_edge", Selector::parse("disk:edge").unwrap(), Some(Expr::Num(9.0e-6)), None, None);
    m.size("sz_disk_face", Selector::Name("disk".into()), Some(Expr::Num(16.0e-6)), None, None);

    let g = mesh_model(&m.list, &MeshPlan::simple(55.0e-6)).unwrap();
    let disk_labs = g.boundary("disk");
    assert!(!disk_labs.is_empty());
    let disk_set: BTreeSet<i32> = disk_labs.iter().copied().collect();
    let ext = g.mesh.exterior_facets();
    let mut outer_labs = Vec::new();
    for (f, &is_ext) in ext.iter().enumerate() {
        let lab = g.mesh.facet_labels[f];
        if is_ext && !disk_set.contains(&lab) && !outer_labs.contains(&lab) {
            outer_labs.push(lab);
        }
    }
    assert!(!outer_labs.is_empty());

    // 1. Solve with spherical 1/r asymptotic Robin open boundary (and NO ground reference BC!)
    let mut prob_open = Problem::new(Study::Electrostatic, 2).with_singular_edges("quarter_point");
    prob_open.materials.default.insert("eps_r".into(), 1.0);
    prob_open.bcs = vec![
        Bc { labels: disk_labs.clone(), kind: BcKind::Terminal("disk".into()) },
        Bc { labels: outer_labs.clone(), kind: BcKind::Open { origin: None } },
    ];
    let res_open = solve_electrostatics(&g.mesh, &prob_open).unwrap();
    let cap_open = CapacitanceMatrixData::of(&res_open).unwrap();
    let c_open = cap_open.maxwell_matrix_f[0][0];
    let rel_err_open = (c_open - c_exact).abs() / c_exact;
    eprintln!(
        "FR-19 3D isolated disk (a=100 um, R_box=3a) with open Robin BC: C_open = {c_open:.6e} F, C_exact = {c_exact:.6e} F, rel_err = {:.4}%",
        rel_err_open * 100.0
    );
    assert!(
        rel_err_open < 0.008,
        "FR-19 3D isolated disk open-boundary capacitance relative error {:.4}% exceeds 0.8% threshold (C_open={c_open:e}, C_exact={c_exact:e})",
        rel_err_open * 100.0
    );
    assert_eq!(res_open.scalar("maxwell_raw_asymmetry_rel"), Some(0.0));

    // Compare against grounded outer box walls at R_box = 3a (which suffers ~23% artificial wall capacitance):
    let mut prob_gnd = prob_open.clone();
    prob_gnd.bcs = vec![
        Bc { labels: disk_labs.clone(), kind: BcKind::Terminal("disk".into()) },
        Bc { labels: outer_labs.clone(), kind: BcKind::Ground },
    ];
    let res_gnd = solve_electrostatics(&g.mesh, &prob_gnd).unwrap();
    let c_gnd = CapacitanceMatrixData::of(&res_gnd).unwrap().maxwell_matrix_f[0][0];
    let rel_err_gnd = (c_gnd - c_exact).abs() / c_exact;
    assert!(rel_err_gnd > 0.15, "grounded box at R_box=3a should overestimate C by >15%, got {rel_err_gnd}");

    // 2. Verify envelope decoding of `kind: "open"` with default origin and explicit origin [0, 0, 0]:
    struct DiskResolver {
        lower_dom: i32,
        upper_dom: i32,
        disk_labs: Vec<i32>,
        outer_labs: Vec<i32>,
    }
    impl LabelResolver for DiskResolver {
        fn domains(&self, r: &str) -> Result<Vec<i32>, nyx_physics::Error> {
            match r {
                "lower" => Ok(vec![self.lower_dom]),
                "upper" => Ok(vec![self.upper_dom]),
                _ => Err(nyx_physics::Error::invalid(format!("unknown domain {r}"))),
            }
        }
        fn boundaries(&self, s: &str) -> Result<Vec<i32>, nyx_physics::Error> {
            match s {
                "disk" => Ok(self.disk_labs.clone()),
                "outer" => Ok(self.outer_labs.clone()),
                _ => Err(nyx_physics::Error::invalid(format!("unknown boundary {s}"))),
            }
        }
    }
    let resolver = DiskResolver {
        lower_dom: g.domain("lower").unwrap(),
        upper_dom: g.domain("upper").unwrap(),
        disk_labs: disk_labs.clone(),
        outer_labs: outer_labs.clone(),
    };
    let ex_mesh = Mesh::from_solver_mesh(&g.mesh).unwrap();
    let mut spec = ProblemSpec::new("dfs", 2, "electrostatic");
    spec.study.params = json!({ "singular_edges": "quarter_point" });
    spec.materials.insert("lower".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
    spec.materials.insert("upper".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
    spec.bcs.push(nyx_physics::BcSpec {
        on: "disk".into(),
        kind: "terminal".into(),
        params: json!({ "name": "disk" }),
    });
    spec.bcs.push(nyx_physics::BcSpec {
        on: "outer".into(),
        kind: "open".into(),
        params: json!({ "origin": [0.0, 0.0, 0.0] }),
    });
    let res_env = Dfs.solve(&ex_mesh, &spec, &mut Ctx::new(&resolver)).unwrap();
    let c_env = CapacitanceMatrixData::of(&res_env).unwrap().maxwell_matrix_f[0][0];
    assert!((c_env - c_open).abs() <= 1e-14 * c_open);

    // 3. Reject coincident/non-finite origin on an open boundary face and accept 2D cylindrical open BC:
    let mut prob_bad_origin = prob_open.clone();
    prob_bad_origin.bcs[1].kind = BcKind::Open { origin: Some([r_box, 0.0, 0.0]) };
    let err_origin = solve_electrostatics(&g.mesh, &prob_bad_origin).unwrap_err();
    assert!(err_origin.contains("origin coincides"), "unexpected error for coincident origin: {err_origin}");

    let mut prob_nan_origin = prob_open.clone();
    prob_nan_origin.bcs[1].kind = BcKind::Open { origin: Some([f64::NAN, 0.0, 0.0]) };
    let err_nan = solve_electrostatics(&g.mesh, &prob_nan_origin).unwrap_err();
    assert!(err_nan.contains("finite"), "unexpected error for non-finite origin: {err_nan}");

    let mesh2d = femcore::testkit::rect(1.0, 1.0, 2, 2);
    let mut prob_2d = Problem::new(Study::Electrostatic, 1);
    prob_2d.bcs = vec![
        Bc { labels: vec![1], kind: BcKind::Terminal("t".into()) },
        Bc { labels: vec![4], kind: BcKind::Open { origin: None } },
    ];
    let res_2d = solve_electrostatics(&mesh2d, &prob_2d).expect("2D cylindrical open BC must succeed");
    assert!(CapacitanceMatrixData::of(&res_2d).unwrap().maxwell_matrix_f[0][0] > 0.0);
}

fn assert_maxwell_spd_sym_rowsum(label: &str, c: &[Vec<f64>]) {
    let n = c.len();
    assert!(n >= 3, "{label}: expected at least 3 terminals, got {n}");
    let mut frob2 = 0.0_f64;
    let mut max_asym = 0.0_f64;
    let mut flat = vec![0.0_f64; n * n];
    for i in 0..n {
        assert_eq!(c[i].len(), n);
        let row_sum: f64 = c[i].iter().sum();
        for j in 0..n {
            frob2 += c[i][j] * c[i][j];
            max_asym = max_asym.max((c[i][j] - c[j][i]).abs());
            flat[i * n + j] = 0.5 * (c[i][j] + c[j][i]);
        }
        assert!(row_sum >= -1.0e-12 * frob2.sqrt().max(1e-30), "{label}: row {i} sum negative ({row_sum:e})");
    }
    let frob = frob2.sqrt().max(1e-30);
    assert!(max_asym / frob < 1.0e-12, "{label}: symmetry rel err {:e} >= 1e-12", max_asym / frob);
    let (eigs, _) = dense_eigh(&flat, n).expect("dense_eigh must succeed on symmetric Maxwell C");
    assert!(eigs[0] > 0.0, "{label}: expected strictly positive lambda_min > 0, got {:e}", eigs[0]);
    for (i, row) in c.iter().enumerate() {
        let row_sum: f64 = row.iter().sum();
        assert!(row_sum >= -1.0e-12 * frob, "{label}: row {i} sum {row_sum:e} violated lower bound");
    }
}

#[test]
fn test_fr19_and_fr23_raw_asymmetry_scalar_and_silicon_4k_tls_interfaces() {
    // 1. Multi-terminal P2 AMG-PCG solve emits "maxwell_raw_asymmetry_rel" < 1e-7
    let (g, mut prob_amg) = build_transmon_3port_model(85e-6, 20e-6, 120e-6);
    prob_amg.solver = LinearSolver::Iterative;
    prob_amg.tol = 1e-10;
    prob_amg.amg_line_smooth = true;
    let res_amg = solve_electrostatics(&g.mesh, &prob_amg).unwrap();
    let cap_amg = CapacitanceMatrixData::of(&res_amg).expect("3-terminal AMG must attach CapacitanceMatrixData");
    assert_maxwell_spd_sym_rowsum("FR-19 P2 AMG-PCG 3-terminal", &cap_amg.maxwell_matrix_f);
    let raw_asym = res_amg
        .scalar("maxwell_raw_asymmetry_rel")
        .expect("multi-terminal electrostatic solve must emit maxwell_raw_asymmetry_rel");
    eprintln!("FR-19 3-terminal P2 AMG-PCG maxwell_raw_asymmetry_rel = {raw_asym:.3e}");
    assert!((0.0..1.0e-7).contains(&raw_asym), "expected maxwell_raw_asymmetry_rel in [0, 1e-7), got {raw_asym:e}");

    // 2. FR-23: Solving through Dfs::solve with named material "silicon_4k" populates TlsMeta::interfaces (ms and sa)
    struct TransmonResolver<'a> {
        g: &'a MeshedGeom,
        outer_labs: Vec<i32>,
    }
    impl LabelResolver for TransmonResolver<'_> {
        fn domains(&self, r: &str) -> Result<Vec<i32>, nyx_physics::Error> {
            self.g.domain(r).map(|d| vec![d]).ok_or_else(|| nyx_physics::Error::invalid(r))
        }
        fn boundaries(&self, s: &str) -> Result<Vec<i32>, nyx_physics::Error> {
            if s == "outer" {
                return Ok(self.outer_labs.clone());
            }
            let v = self.g.boundary(s);
            if v.is_empty() {
                Err(nyx_physics::Error::invalid(s))
            } else {
                Ok(v)
            }
        }
    }
    let outer_labs = prob_amg.bcs[3].labels.clone();

    let mut spec = ProblemSpec::new("dfs", 2, "electrostatic");
    spec.materials.insert("substrate".into(), MaterialAssign::Named("silicon_4k".into()));
    spec.materials.insert("vacuum".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
    for name in ["pad_1", "pad_2", "coupler"] {
        spec.bcs.push(nyx_physics::BcSpec {
            on: name.into(),
            kind: "terminal".into(),
            params: json!({ "name": name }),
        });
    }
    spec.bcs.push(nyx_physics::BcSpec { on: "outer".into(), kind: "open".into(), params: serde_json::Value::Null });
    let resolver = TransmonResolver { g: &g, outer_labs };
    let mut ctx = Ctx::new(&resolver);
    let mat_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../materials");
    ctx.library = Some(std::sync::Arc::new(femcore::material::Library::load_dir(&mat_dir).unwrap()));

    let ex_mesh = Mesh::from_solver_mesh(&g.mesh).unwrap();
    let res = Dfs.solve(&ex_mesh, &spec, &mut ctx).unwrap();
    let cap_fem = CapacitanceMatrixData::of(&res).expect("3-terminal FEM Dfs::solve must attach CapacitanceMatrixData");
    assert_maxwell_spd_sym_rowsum("Dfs::solve FEM 3-terminal", &cap_fem.maxwell_matrix_f);
    let tls = TlsMeta::of(&res).expect("TlsMeta must be attached to SolveResult::scalars");
    let ifaces = tls.interfaces.expect("TlsMeta::interfaces must be auto-populated from silicon_4k.toml");
    let ms = ifaces.ms.expect("silicon_4k must populate [interfaces.ms]");
    let sa = ifaces.sa.expect("silicon_4k must populate [interfaces.sa]");
    assert!((ms.thickness_m - 2.0e-9).abs() < 1e-18);
    assert!((ms.eps_r - 9.8).abs() < 1e-12);
    assert!((ms.tan_delta - 1.5e-3).abs() < 1e-12);
    assert!((sa.thickness_m - 2.0e-9).abs() < 1e-18);
    assert!((sa.eps_r - 3.9).abs() < 1e-12);
    assert!((sa.tan_delta - 1.5e-3).abs() < 1e-12);

    // Also verify planar_bem rejects volumetric 'open' and, without it, populates TlsMeta::interfaces and produces SPD symmetric Maxwell C:
    spec.study.params = json!({ "formulation": "planar_bem" });
    let err_bem_open = Dfs.solve(&ex_mesh, &spec, &mut ctx).unwrap_err();
    assert_eq!(
        err_bem_open.code(),
        "unsupported",
        "expected Error::Unsupported for planar_bem + open, got {err_bem_open:?}"
    );
    spec.bcs.retain(|bc| bc.kind != "open");
    let res_bem = Dfs.solve(&ex_mesh, &spec, &mut ctx).unwrap();
    let cap_bem = CapacitanceMatrixData::of(&res_bem).expect("3-terminal planar_bem must attach CapacitanceMatrixData");
    assert_maxwell_spd_sym_rowsum("Dfs::solve planar_bem 3-terminal", &cap_bem.maxwell_matrix_f);
    let tls_bem = TlsMeta::of(&res_bem).expect("planar_bem TlsMeta must be attached");
    assert_eq!(tls_bem.interfaces.as_ref().and_then(|i| i.ms.clone()), Some(ms));
    assert_eq!(tls_bem.interfaces.as_ref().and_then(|i| i.sa.clone()), Some(sa));
}

fn elliptic_k(k: f64) -> f64 {
    let mut a = 1.0_f64;
    let mut b = (1.0 - k * k).sqrt();
    for _ in 0..16 {
        let an = 0.5 * (a + b);
        let bn = (a * b).sqrt();
        a = an;
        b = bn;
        if (a - b).abs() < 1e-15 {
            break;
        }
    }
    0.5 * PI / a
}

#[test]
fn test_planar_bem_panel_refinement_and_coplanar_strip_elliptic() {
    // 1. Panel refinement order p_obs in [0.85, 1.25] (w_1 = 2.0) and Richardson error < 0.5 * err_fine
    let radius = 100.0e-6;
    let c_disk_exact = 8.0 * EPS0 * radius;
    let stack_vac =
        LayeredStack { eps_top: 1.0, eps_sub: 1.0, eps_bot: 1.0, t_sub: f64::INFINITY, grounded_backplane: false };

    let solve_disk = |edge_h: f64, richardson: bool| -> f64 {
        let mut m = Model::new_2d();
        let disk = m.circle("disk", (0.0, 0.0), radius);
        m.overlay_full(&[("disk", disk, RegionKind::Material, None)], &[]);
        let mut opts = GeomMeshOpts::new(edge_h);
        opts.max_dev = Some(edge_h / 60.0);
        let g = mesh_geom_2d(evaluate(&m.list).unwrap(), &opts).unwrap();
        let disk_labs = g.mesh.boundary_labels();
        let mut prob = Problem::new(Study::Electrostatic, 1).with_formulation("planar_bem").with_richardson(richardson);
        prob.bcs = vec![Bc { labels: disk_labs, kind: BcKind::Terminal("disk".into()) }];
        let res = solve_planar_bem_with_stack(&g.mesh, &prob, Some(stack_vac)).unwrap();
        CapacitanceMatrixData::of(&res).unwrap().maxwell_matrix_f[0][0]
    };

    let hs = [24.0e-6, 12.0e-6, 6.0e-6];
    let errs: Vec<f64> = hs.iter().map(|&h| ((solve_disk(h, false) - c_disk_exact) / c_disk_exact).abs()).collect();
    let rep = assert_convergence_rate(&hs, &errs, 1.0, (0.85, 1.25));
    eprintln!(
        "planar_bem panel refinement: asymptotic_slope = {:.3}, ols = {:.3}, errs = {errs:?}",
        rep.asymptotic_slope, rep.ols_slope
    );

    // Subdividing a single mesh 1 -> 4 at h = 12 um uses 12 um -> 6 um panel refinement with w_1 = 2.0
    let c_rich = solve_disk(12.0e-6, true);
    let err_rich = ((c_rich - c_disk_exact) / c_disk_exact).abs();
    let err_fine = errs[2];
    eprintln!("planar_bem Richardson w1=2.0: err_rich = {err_rich:.5}, err_fine = {err_fine:.5}");
    assert!(
        err_rich < 0.5 * err_fine,
        "Richardson error {err_rich:.5} must be < 0.5 * fine error ({:.5})",
        0.5 * err_fine
    );

    // 2. Analytic elliptic-integral coplanar strips: C' = eps0 * eps_eff * K(k') / K(k) (< 2%)
    // Two long symmetric coplanar strips in x in [-b, -a] and [a, b] on Si/Vac half-space (eps_eff = (1 + 11.45)/2).
    let a = 10.0e-6;
    let b = 30.0e-6;
    let length = 1400.0e-6;
    let eps_sub = 11.45;
    let eps_eff = 0.5 * (1.0 + eps_sub);
    let k: f64 = a / b;
    let kp = (1.0_f64 - k * k).sqrt();
    let c_prime_exact = EPS0 * eps_eff * elliptic_k(kp) / elliptic_k(k);

    let mut m = Model::new_2d();
    let s1 = m.rect("s1", (-b, -0.5 * length), (-a, 0.5 * length));
    let s2 = m.rect("s2", (a, -0.5 * length), (b, 0.5 * length));
    m.overlay_full(&[("s1", s1, RegionKind::Material, None), ("s2", s2, RegionKind::Material, None)], &[]);
    let g = mesh_geom_2d(evaluate(&m.list).unwrap(), &GeomMeshOpts::new(8.0e-6)).unwrap();
    let mut s1_labs = Vec::new();
    let mut s2_labs = Vec::new();
    for f in 0..g.mesh.n_facets() {
        let fv = g.mesh.facet(f);
        let xm = 0.5 * (g.mesh.point(fv[0] as usize)[0] + g.mesh.point(fv[1] as usize)[0]);
        let lab = g.mesh.facet_labels[f];
        if xm < 0.0 {
            if !s1_labs.contains(&lab) {
                s1_labs.push(lab);
            }
        } else if !s2_labs.contains(&lab) {
            s2_labs.push(lab);
        }
    }
    let mut prob = Problem::new(Study::Electrostatic, 2).with_formulation("planar_bem").with_richardson(false);
    prob.bcs = vec![
        Bc { labels: s1_labs, kind: BcKind::Terminal("s1".into()) },
        Bc { labels: s2_labs, kind: BcKind::Terminal("s2".into()) },
    ];
    let stack_half =
        LayeredStack { eps_top: 1.0, eps_sub, eps_bot: eps_sub, t_sub: f64::INFINITY, grounded_backplane: false };
    let res_cpw = solve_planar_bem_with_stack(&g.mesh, &prob, Some(stack_half)).unwrap();
    let cmat = CapacitanceMatrixData::of(&res_cpw).unwrap().maxwell_matrix_f;
    let c_diff_per_m = 0.5 * (cmat[0][0] - cmat[0][1]) / length;
    let rel_err = (c_diff_per_m - c_prime_exact).abs() / c_prime_exact;
    eprintln!(
        "coplanar strips elliptic integral: C'_num = {c_diff_per_m:.6e} F/m, C'_exact = {c_prime_exact:.6e} F/m, rel_err = {:.3}%",
        rel_err * 100.0
    );
    assert!(rel_err < 0.02, "coplanar strip C' relative error {:.3}% exceeds 2%", rel_err * 100.0);
}

#[test]
fn test_ac_loss_rotated_anisotropic_invariance() {
    type AcLossMatrices = (Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<Vec<Option<f64>>>, Vec<Vec<f64>>);
    fn run_rotated(euler: Option<[f64; 3]>) -> AcLossMatrices {
        let mut mesh = femcore::testkit::block(1.0, 0.8, 0.5, 3, 3, 3);
        let dom = mesh.cell_labels[0];
        if let Some(ang) = euler {
            let r = femcore::material::rotation(ang);
            let pts: Vec<f64> = mesh
                .points
                .chunks(3)
                .flat_map(|p| {
                    [
                        r[0][0] * p[0] + r[0][1] * p[1] + r[0][2] * p[2],
                        r[1][0] * p[0] + r[1][1] * p[1] + r[1][2] * p[2],
                        r[2][0] * p[0] + r[2][1] * p[1] + r[2][2] * p[2],
                    ]
                })
                .collect();
            let bnd = mesh.facets.clone();
            let blab = mesh.facet_labels.clone();
            mesh = femcore::mesh::SimplexMesh::new(3, pts, mesh.cells.clone(), mesh.cell_labels.clone(), bnd, blab);
        }
        let mut prob = Problem::new(Study::Electrostatic, 2).with_freq(10.0e9);
        let mut an = femcore::material::Anisotropy {
            permittivity: Some(femcore::material::Tensor::Diagonal { x: 9.4, y: 10.2, z: 11.6 }),
            permittivity_im: Some(femcore::material::Tensor::Diagonal {
                x: 9.4 * 0.02,
                y: 10.2 * 0.035,
                z: 11.6 * 0.05,
            }),
            conductivity: Some(femcore::material::Tensor::Diagonal { x: 1.0e-3, y: 2.5e-3, z: 4.0e-3 }),
            euler_deg: euler.unwrap_or([0.0; 3]),
            ..Default::default()
        };
        if let Some(ang) = euler {
            an.euler_deg = ang;
        }
        prob.materials.aniso.insert(dom, an);
        // Bottom face label 5, top face label 6 on testkit::block
        prob.bcs = vec![
            Bc { labels: vec![5], kind: BcKind::Terminal("bot".into()) },
            Bc { labels: vec![6], kind: BcKind::Terminal("top".into()) },
        ];
        let (_res, ac) = solve_electrostatics_with_ac_loss(&mesh, &prob, Some(10.0e9)).unwrap();
        (
            ac.corrected_maxwell_matrix_f,
            ac.conductance_matrix_s.unwrap(),
            ac.q_dielectric_matrix.unwrap(),
            ac.delta_c_second_order_f.unwrap(),
        )
    }
    let (c0, g0, q0, dc0) = run_rotated(None);
    let (cr, gr, qr, dcr) = run_rotated(Some([35.0, 48.0, 22.0]));
    for i in 0..2 {
        for j in 0..2 {
            assert!(((cr[i][j] - c0[i][j]) / c0[i][j].abs().max(1e-30)).abs() < 1e-10);
            assert!(((gr[i][j] - g0[i][j]) / g0[i][j].abs().max(1e-30)).abs() < 1e-10);
            assert!(((dcr[i][j] - dc0[i][j]) / dc0[i][j].abs().max(1e-30)).abs() < 1e-10);
            if let (Some(a), Some(b)) = (q0[i][j], qr[i][j]) {
                assert!(((b - a) / a.abs().max(1e-30)).abs() < 1e-10);
            }
        }
    }
}

struct PlanarModelTestResolver {
    pm: std::sync::Arc<femcore::planar::PlanarModel>,
    extra_bnds: std::collections::BTreeMap<String, Vec<i32>>,
}

impl PlanarModelTestResolver {
    fn from_model(pm: std::sync::Arc<femcore::planar::PlanarModel>) -> Self {
        Self { pm, extra_bnds: std::collections::BTreeMap::new() }
    }
}

impl LabelResolver for PlanarModelTestResolver {
    fn domains(&self, name: &str) -> Result<Vec<i32>, nyx_physics::Error> {
        let mut labs = Vec::new();
        for (&d, n) in &self.pm.domain_names {
            if n == name {
                labs.push(d);
            }
        }
        if labs.is_empty() {
            for l in &self.pm.stack.layers {
                if l.name == name {
                    if let Some(d) = l.label {
                        labs.push(d);
                    }
                }
            }
        }
        if labs.is_empty() {
            Err(nyx_physics::Error::invalid(format!("unknown domain '{name}'")))
        } else {
            Ok(labs)
        }
    }

    fn boundaries(&self, name: &str) -> Result<Vec<i32>, nyx_physics::Error> {
        if let Some(v) = self.extra_bnds.get(name) {
            return Ok(v.clone());
        }
        let mut labs = Vec::new();
        for (&b, n) in &self.pm.sheet_names {
            if n == name {
                labs.push(b);
            }
        }
        if labs.is_empty() {
            Err(nyx_physics::Error::invalid(format!("unknown boundary '{name}'")))
        } else {
            Ok(labs)
        }
    }
}

fn layer_props_from_labels(
    labels: &geom::labels::LabelMap,
    entries: &[(&str, f64, f64)],
) -> std::collections::BTreeMap<i32, femcore::planar::LayerPropInput> {
    let mut map = std::collections::BTreeMap::new();
    for &(name, eps_r, tan_delta) in entries {
        let dom = labels.domain(name).unwrap_or_else(|| panic!("missing domain '{name}'"));
        map.insert(dom, femcore::planar::LayerPropInput { eps_r, mu_r: 1.0, tan_delta, sigma: 0.0, eps_tensor: None });
    }
    map
}

#[test]
fn planar_bem_multilayer_5_layer_from_evaluated_and_dfs_0cell_validation() {
    use femcore::mesh::cells::CellMesh;
    use femcore::planar::{PlanarModel, PlanarModelOptions};
    use nyx_physics::BcSpec;

    let mut m = Model::new_3d();
    let half = 360.0e-6;
    let l0 = m.box_("si", (-half, -half, -150.0e-6), (half, half, -50.0e-6));
    let l1 = m.box_("sio2", (-half, -half, -50.0e-6), (half, half, -15.0e-6));
    let l2 = m.box_("al2o3", (-half, -half, -15.0e-6), (half, half, 0.0));
    let l3 = m.box_("bcb", (-half, -half, 0.0), (half, half, 20.0e-6));
    let l4 = m.box_("air", (-half, -half, 20.0e-6), (half, half, 150.0e-6));

    let p1 = m.rect("pad_a_r", (-70.0e-6, -40.0e-6), (-10.0e-6, 40.0e-6));
    let p2 = m.rect("pad_b_r", (10.0e-6, -40.0e-6), (70.0e-6, 40.0e-6));
    m.sheet("pad_a", p1, 0.0);
    m.sheet("pad_b", p2, 0.0);
    m.overlay(&[("si", l0), ("sio2", l1), ("al2o3", l2), ("bcb", l3), ("air", l4)]);
    for sel in ["pad_a:edge", "pad_b:edge"] {
        m.size(
            &format!("sz_{}", sel.replace(':', "_")),
            Selector::parse(sel).unwrap(),
            Some(Expr::Num(4.0e-6)),
            None,
            None,
        );
    }
    for sel in ["pad_a", "pad_b"] {
        m.size(&format!("sz_{sel}"), Selector::Name(sel.into()), Some(Expr::Num(7.0e-6)), None, None);
    }

    let ev = evaluate(&m.list).unwrap();
    let labels = ev.label_map().unwrap();
    let plan = MeshPlan::simple(30.0e-6);
    let layer_props = layer_props_from_labels(
        &labels,
        &[("si", 11.45, 0.0), ("sio2", 3.9, 1.0e-3), ("al2o3", 9.8, 5.0e-4), ("bcb", 2.65, 2.0e-4), ("air", 1.0, 0.0)],
    );
    let mut sheet_labels = BTreeSet::new();
    sheet_labels.extend(labels.boundary("pad_a"));
    sheet_labels.extend(labels.boundary("pad_b"));

    let pm = std::sync::Arc::new(
        PlanarModel::from_evaluated(
            &ev,
            &labels,
            &plan,
            None,
            &layer_props,
            &sheet_labels,
            true,
            true,
            false,
            &PlanarModelOptions::default(),
        )
        .unwrap(),
    );
    assert_eq!(pm.stack.layers.len(), 5);

    let empty_mesh = Mesh::D3(CellMesh::<3>::new());
    let mut spec = ProblemSpec::new("dfs", 2, "electrostatic");
    spec.study.params = json!({ "formulation": "planar_bem", "freq": 5.0e9, "richardson": true });
    spec.materials.insert("si".into(), MaterialAssign::Props([("eps_r".into(), 11.45)].into()));
    spec.materials
        .insert("sio2".into(), MaterialAssign::Props([("eps_r".into(), 3.9), ("tan_delta".into(), 1.0e-3)].into()));
    spec.bcs = vec![
        BcSpec { on: "pad_a".into(), kind: "terminal".into(), params: json!({ "name": "pad_a" }) },
        BcSpec { on: "pad_b".into(), kind: "terminal".into(), params: json!({ "name": "pad_b" }) },
    ];
    // 0-cell mesh must pass validate & validate_prepared for planar_bem
    Dfs.validate(&spec, &empty_mesh).expect("0-cell mesh should validate for planar_bem");

    // Verify Error::Unsupported checks on 0-cell planar_bem
    let mut bad_adapt = spec.clone();
    bad_adapt.study.params = json!({ "formulation": "planar_bem", "adapt_passes": 2 });
    assert_eq!(Dfs.validate(&bad_adapt, &empty_mesh).unwrap_err().code(), "unsupported");

    let mut bad_fb = spec.clone();
    bad_fb.study.params = json!({ "formulation": "planar_bem", "flux_bounds": "report" });
    assert_eq!(Dfs.validate(&bad_fb, &empty_mesh).unwrap_err().code(), "unsupported");

    let mut bad_ie = spec.clone();
    bad_ie.bcs.push(BcSpec {
        on: "pad_a".into(),
        kind: "infinite_element".into(),
        params: json!({ "coord": "spherical", "kind": "rational", "pole": 1.0 }),
    });
    assert_eq!(Dfs.validate(&bad_ie, &empty_mesh).unwrap_err().code(), "unsupported");

    // Solve cleanly via Dfs::solve with 0-cell mesh and ctx.planar_model
    let resolver = PlanarModelTestResolver::from_model(pm.clone());
    let mut ctx = Ctx::new(&resolver);
    ctx.planar_model = Some(pm.clone());
    let res = Dfs.solve(&empty_mesh, &spec, &mut ctx).unwrap();
    let cap = CapacitanceMatrixData::of(&res).unwrap();
    assert_eq!(cap.maxwell_matrix_f.len(), 2);
    assert!(cap.maxwell_matrix_f[0][0] > 0.0 && cap.maxwell_matrix_f[1][1] > 0.0);
    assert!(cap.maxwell_matrix_f[0][1] < 0.0);
    assert!((cap.maxwell_matrix_f[0][1] - cap.maxwell_matrix_f[1][0]).abs() < 1e-12 * cap.maxwell_matrix_f[0][0]);
    assert!(cap.maxwell_matrix_f[0][0] + cap.maxwell_matrix_f[0][1] > 0.0);
    assert!(cap.conductance_matrix_s.as_ref().is_some_and(|g| g[0][0] > 0.0 && g[1][1] > 0.0));
    let tls = TlsMeta::of(&res).expect("PlanarModel solve must emit TlsMeta");
    assert_eq!(tls.domain_eps_r.len(), 5);

    // Cross-check 5-layer PlanarModel C against full 3D conforming volumetric FEM
    let g3 = mesh_model(&m.list, &MeshPlan::simple(12.0e-6)).unwrap();
    let mut prob_fem = Problem::new(Study::Electrostatic, 2);
    prob_fem.singular_edges = "quarter_point".into();
    for (name, eps_r, _) in
        [("si", 11.45, 0.0), ("sio2", 3.9, 1e-3), ("al2o3", 9.8, 5e-4), ("bcb", 2.65, 2e-4), ("air", 1.0, 0.0)]
    {
        prob_fem.materials.set(g3.domain(name).unwrap(), "eps_r", eps_r);
    }
    let pa_labs = g3.boundary("pad_a");
    let pb_labs = g3.boundary("pad_b");
    let top_bot_labs: Vec<i32> = {
        let mut labs = Vec::new();
        let ext = g3.mesh.exterior_facets();
        for (f, &is_ext) in ext.iter().enumerate() {
            if !is_ext {
                continue;
            }
            let fv = g3.mesh.facet(f);
            let zavg = (g3.mesh.point(fv[0] as usize)[2]
                + g3.mesh.point(fv[1] as usize)[2]
                + g3.mesh.point(fv[2] as usize)[2])
                / 3.0;
            if (zavg + 150.0e-6).abs() < 1e-8 || (zavg - 150.0e-6).abs() < 1e-8 {
                let lab = g3.mesh.facet_labels[f];
                if !labs.contains(&lab) {
                    labs.push(lab);
                }
            }
        }
        labs
    };
    prob_fem.bcs = vec![
        Bc { labels: pa_labs, kind: BcKind::Terminal("pad_a".into()) },
        Bc { labels: pb_labs, kind: BcKind::Terminal("pad_b".into()) },
        Bc { labels: top_bot_labs, kind: BcKind::Ground },
    ];
    let res_fem = solve_electrostatics(&g3.mesh, &prob_fem).unwrap();
    let c_fem = CapacitanceMatrixData::of(&res_fem).unwrap().maxwell_matrix_f;
    eprintln!("DIAG 5-layer: c_fem={c_fem:?}\n c_bem={:?}", cap.maxwell_matrix_f);
    let rel_c00 = (cap.maxwell_matrix_f[0][0] - c_fem[0][0]).abs() / c_fem[0][0];
    let rel_cm = (cap.maxwell_matrix_f[0][1].abs() - c_fem[0][1].abs()).abs() / c_fem[0][1].abs();
    eprintln!("5-layer PlanarModel vs 3D FEM: C00 err = {:.2}%, |C01| err = {:.2}%", rel_c00 * 100.0, rel_cm * 100.0);
    assert!(rel_c00 < 0.03 && rel_cm < 0.03, "5-layer BEM vs 3D FEM exceeded 3%");
}

#[test]
fn planar_bem_grounded_pec_box_walls_match_3d_fem_within_half_percent() {
    use femcore::mesh::cells::CellMesh;
    use femcore::planar::{PlanarModel, PlanarModelOptions};
    use nyx_physics::BcSpec;

    // Grounded PEC package cavity parity: PlanarModel (0 3D tets) vs converged 3D FEM-QP (< 0.5%)
    let mut m = Model::new_3d();
    let sub = m.box_("sub", (0.0, 0.0, -50.0e-6), (90.0e-6, 90.0e-6, 0.0));
    let air = m.box_("air", (0.0, 0.0, 0.0), (90.0e-6, 90.0e-6, 50.0e-6));
    let s1 = m.rect("s1_r", (20.0e-6, 25.0e-6), (40.0e-6, 65.0e-6));
    let s2 = m.rect("s2_r", (50.0e-6, 25.0e-6), (70.0e-6, 65.0e-6));
    m.sheet("strip_a", s1, 0.0);
    m.sheet("strip_b", s2, 0.0);
    m.overlay(&[("sub", sub), ("air", air)]);
    for sel in ["strip_a:edge", "strip_b:edge"] {
        m.size(
            &format!("sz_{}", sel.replace(':', "_")),
            Selector::parse(sel).unwrap(),
            Some(Expr::Num(1.5e-6)),
            None,
            None,
        );
    }
    for sel in ["strip_a", "strip_b"] {
        m.size(&format!("sz_{sel}"), Selector::Name(sel.into()), Some(Expr::Num(2.5e-6)), None, None);
    }

    // 1. Converged 3D boxed volumetric FEM reference (order = 2, quarter_point edges, all 6 cavity faces grounded)
    let g3 = mesh_model(&m.list, &MeshPlan::simple(4.5e-6)).unwrap();
    let mut prob_fem = Problem::new(Study::Electrostatic, 2);
    prob_fem.singular_edges = "quarter_point".into();
    prob_fem.materials.set(g3.domain("sub").unwrap(), "eps_r", 11.45);
    prob_fem.materials.set(g3.domain("air").unwrap(), "eps_r", 1.0);
    let sa_labs = g3.boundary("strip_a");
    let sb_labs = g3.boundary("strip_b");
    let sheet_set: BTreeSet<i32> = sa_labs.iter().chain(&sb_labs).copied().collect();
    let mut box_gnd_labs = Vec::new();
    for (f, &is_ext) in g3.mesh.exterior_facets().iter().enumerate() {
        let lab = g3.mesh.facet_labels[f];
        if is_ext && !sheet_set.contains(&lab) && !box_gnd_labs.contains(&lab) {
            box_gnd_labs.push(lab);
        }
    }
    prob_fem.bcs = vec![
        Bc { labels: sa_labs, kind: BcKind::Terminal("strip_a".into()) },
        Bc { labels: sb_labs, kind: BcKind::Terminal("strip_b".into()) },
        Bc { labels: box_gnd_labs, kind: BcKind::Ground },
    ];
    let res_fem = solve_electrostatics(&g3.mesh, &prob_fem).unwrap();
    let c_fem_fine = CapacitanceMatrixData::of(&res_fem).unwrap().maxwell_matrix_f;

    // 2. Mesh-free PlanarModel (0 3D tets) with bottom_pec=true, top_pec=true, side_walls_pec=true
    let ev = evaluate(&m.list).unwrap();
    let labels = ev.label_map().unwrap();
    let layer_props = layer_props_from_labels(&labels, &[("sub", 11.45, 0.0), ("air", 1.0, 0.0)]);
    let mut pm_sheets = BTreeSet::new();
    pm_sheets.extend(labels.boundary("strip_a"));
    pm_sheets.extend(labels.boundary("strip_b"));

    let pm_fine = std::sync::Arc::new(
        PlanarModel::from_evaluated(
            &ev,
            &labels,
            &MeshPlan::simple(12.0e-6),
            None,
            &layer_props,
            &pm_sheets,
            true,
            true,
            true,
            &PlanarModelOptions::default(),
        )
        .unwrap(),
    );
    let pm_open_sides = std::sync::Arc::new(
        PlanarModel::from_evaluated(
            &ev,
            &labels,
            &MeshPlan::simple(12.0e-6),
            None,
            &layer_props,
            &pm_sheets,
            true,
            true,
            false,
            &PlanarModelOptions::default(),
        )
        .unwrap(),
    );
    assert!(!pm_fine.wall_panels.is_empty());

    let empty_mesh = Mesh::D3(CellMesh::<3>::new());
    let mut spec = ProblemSpec::new("dfs", 2, "electrostatic");
    spec.study.params = json!({ "formulation": "planar_bem", "richardson": true });
    spec.bcs = vec![
        BcSpec { on: "strip_a".into(), kind: "terminal".into(), params: json!({ "name": "strip_a" }) },
        BcSpec { on: "strip_b".into(), kind: "terminal".into(), params: json!({ "name": "strip_b" }) },
    ];

    let r_f = PlanarModelTestResolver::from_model(pm_fine.clone());
    let mut ctx_f = Ctx::new(&r_f);
    ctx_f.planar_model = Some(pm_fine.clone());
    let c_boxed_fine =
        CapacitanceMatrixData::of(&Dfs.solve(&empty_mesh, &spec, &mut ctx_f).unwrap()).unwrap().maxwell_matrix_f;

    let resolver_open = PlanarModelTestResolver::from_model(pm_open_sides.clone());
    let mut ctx_open = Ctx::new(&resolver_open);
    ctx_open.planar_model = Some(pm_open_sides.clone());
    let res_open = Dfs.solve(&empty_mesh, &spec, &mut ctx_open).unwrap();
    let c_open = CapacitanceMatrixData::of(&res_open).unwrap().maxwell_matrix_f;

    let rel_self_0 = (c_boxed_fine[0][0] - c_fem_fine[0][0]).abs() / c_fem_fine[0][0];
    let rel_self_1 = (c_boxed_fine[1][1] - c_fem_fine[1][1]).abs() / c_fem_fine[1][1];
    let rel_mut = (c_boxed_fine[0][1].abs() - c_fem_fine[0][1].abs()).abs() / c_fem_fine[0][1].abs();
    let open_err_0 = (c_open[0][0] - c_fem_fine[0][0]).abs() / c_fem_fine[0][0];
    eprintln!(
        "Grounded PEC box parity (sheet={}, wall={}, fem_dofs={}): C00 err={:.3}%, C11 err={:.3}%, |C01| err={:.3}% (vs open-sides {:.3}%)",
        pm_fine.panels.len(),
        pm_fine.wall_panels.len(),
        res_fem.dofs,
        rel_self_0 * 100.0,
        rel_self_1 * 100.0,
        rel_mut * 100.0,
        open_err_0 * 100.0
    );
    assert!(rel_self_0 < open_err_0, "side-wall PEC panels must substantially improve boxed C00 parity");
    assert!(rel_self_0 < 0.005, "boxed C00 parity {:.3}% >= 0.5%", rel_self_0 * 100.0);
    assert!(rel_self_1 < 0.005, "boxed C11 parity {:.3}% >= 0.5%", rel_self_1 * 100.0);
    assert!(rel_mut < 0.005, "boxed |C01| parity {:.3}% >= 0.5%", rel_mut * 100.0);
}

#[test]
fn planar_bem_squadds_3terminal_qcap_from_planar_model_under_2s() {
    use femcore::mesh::cells::CellMesh;
    use femcore::planar::{PlanarModel, PlanarModelOptions};
    use nyx_physics::BcSpec;
    use std::time::Instant;

    // SQuADDS S1.4 / Ref.0 style 3-terminal QCap capacitor (pad_a, pad_b, coplanar gnd pocket) on Si/Vac cavity
    let mut m = Model::new_3d();
    let box_xy = 350.0e-6;
    let sub = m.box_("sub", (-box_xy, -box_xy, -280.0e-6), (box_xy, box_xy, 0.0));
    let air = m.box_("air", (-box_xy, -box_xy, 0.0), (box_xy, box_xy, 300.0e-6));

    // Pocket hole [-170..170] x [-110..110] inside outer ground frame [-350..350]^2
    let gnd_poly = m.polygons(
        "gnd_poly",
        vec![vec![pt(-box_xy, -box_xy), pt(box_xy, -box_xy), pt(box_xy, box_xy), pt(-box_xy, box_xy)]],
        vec![vec![pt(-170.0e-6, -110.0e-6), pt(170.0e-6, -110.0e-6), pt(170.0e-6, 110.0e-6), pt(-170.0e-6, 110.0e-6)]],
    );
    let pad_a_poly = m.polygons(
        "pad_a_poly",
        vec![vec![
            pt(-135.0e-6, -65.0e-6),
            pt(-45.0e-6, -65.0e-6),
            pt(-45.0e-6, -32.0e-6),
            pt(-10.0e-6, -32.0e-6),
            pt(-10.0e-6, -18.0e-6),
            pt(-45.0e-6, -18.0e-6),
            pt(-45.0e-6, 18.0e-6),
            pt(-10.0e-6, 18.0e-6),
            pt(-10.0e-6, 32.0e-6),
            pt(-45.0e-6, 32.0e-6),
            pt(-45.0e-6, 65.0e-6),
            pt(-135.0e-6, 65.0e-6),
        ]],
        vec![],
    );
    let pad_b_poly = m.polygons(
        "pad_b_poly",
        vec![vec![
            pt(135.0e-6, 65.0e-6),
            pt(45.0e-6, 65.0e-6),
            pt(45.0e-6, 10.0e-6),
            pt(-6.0e-6, 10.0e-6),
            pt(-6.0e-6, -10.0e-6),
            pt(45.0e-6, -10.0e-6),
            pt(45.0e-6, -65.0e-6),
            pt(135.0e-6, -65.0e-6),
        ]],
        vec![],
    );
    m.sheet("gnd", gnd_poly, 0.0);
    m.sheet("pad_a", pad_a_poly, 0.0);
    m.sheet("pad_b", pad_b_poly, 0.0);
    m.overlay(&[("sub", sub), ("air", air)]);
    for sel in ["pad_a", "pad_b"] {
        m.size(&format!("sz_{sel}"), Selector::Name(sel.into()), Some(Expr::Num(16.0e-6)), None, None);
    }
    m.size("sz_gnd", Selector::Name("gnd".into()), Some(Expr::Num(60.0e-6)), None, None);

    let ev = evaluate(&m.list).unwrap();
    let labels = ev.label_map().unwrap();
    let layer_props = layer_props_from_labels(&labels, &[("sub", 11.45, 1.0e-5), ("air", 1.0, 0.0)]);
    let mut pm_sheets = BTreeSet::new();
    for s in ["pad_a", "pad_b", "gnd"] {
        pm_sheets.extend(labels.boundary(s));
    }
    let pm = std::sync::Arc::new(
        PlanarModel::from_evaluated(
            &ev,
            &labels,
            &MeshPlan::simple(80.0e-6),
            None,
            &layer_props,
            &pm_sheets,
            true,
            true,
            true,
            &PlanarModelOptions::default(),
        )
        .unwrap(),
    );

    let empty_mesh = Mesh::D3(CellMesh::<3>::new());
    let mut spec = ProblemSpec::new("dfs", 2, "electrostatic");
    spec.study.params = json!({ "formulation": "planar_bem", "freq": 5.0e9 });
    spec.bcs = vec![
        BcSpec { on: "pad_a".into(), kind: "terminal".into(), params: json!({ "name": "pad_a" }) },
        BcSpec { on: "pad_b".into(), kind: "terminal".into(), params: json!({ "name": "pad_b" }) },
        BcSpec { on: "gnd".into(), kind: "terminal".into(), params: json!({ "name": "gnd" }) },
    ];
    let resolver = PlanarModelTestResolver::from_model(pm.clone());
    let mut ctx = Ctx::new(&resolver);
    ctx.planar_model = Some(pm.clone());

    let t0 = Instant::now();
    let res = Dfs.solve(&empty_mesh, &spec, &mut ctx).unwrap();
    let dt = t0.elapsed().as_secs_f64();
    let cap = CapacitanceMatrixData::of(&res).unwrap();
    assert_maxwell_spd_sym_rowsum("SQuADDS 3-terminal QCap PlanarModel", &cap.maxwell_matrix_f);
    let c_ab = -cap.maxwell_matrix_f[0][1];
    eprintln!(
        "SQuADDS 3-terminal QCap PlanarModel: sheet={}, wall={}, time={dt:.3} s, C_a_b={c_ab:.3e} F, C_aa={:.3e} F",
        pm.panels.len(),
        pm.wall_panels.len(),
        cap.maxwell_matrix_f[0][0]
    );
    assert!(c_ab > 5.0e-15 && c_ab < 200.0e-15, "unphysical SQuADDS coupling C_a_b = {c_ab:.3e}");
    let max_secs = if std::env::var_os("CI").is_some() { 90.0 } else { 2.0 };
    assert!(dt < max_secs, "SQuADDS 3-terminal PlanarModel solve took {dt:.3} s (>= {max_secs:.1} s)");
    assert!(TlsMeta::of(&res).is_some());
}

#[test]
fn m2_planar_bem_r_plane_sapphire_orientation_anisotropy() {
    use femcore::material::{tensor_global, Anisotropy, Tensor};
    use femcore::planar::stack::{aniso_equiv_eps, LayeredStack as CoreLayeredStack};
    use femcore::planar::{DielectricLayer, LayerPropInput, PlanarModel, PlanarModelOptions};
    use nyx_dfs::{solve_planar_bem, solve_planar_bem_with_planar_model};

    // Long parallel coplanar capacitor strips along x (gap along y) over thick R-plane sapphire
    // (eps_o = 9.40, eps_e = 11.58, theta = 57.6 deg):
    //   euler = [0, 57.6, 0]  => E across y probes c_proj (eps_eff = (1 + sqrt(9.40 * 11.58))/2 = 5.7166)
    //   euler = [90, 57.6, 0] => E across y probes a-axis (eps_eff = (1 + sqrt(9.40 * 10.0259))/2 = 5.3540)
    // Exact 2D half-space ratio C(c_proj) / C(a) = 1.06774 (~6.77%).
    let (eps_o, eps_e) = (9.40_f64, 11.58_f64);
    let sap_tensor = Tensor::Uniaxial { perp: eps_o, par: eps_e };
    let theta_r = 57.6_f64.to_radians();
    let eps_zz = eps_o * theta_r.sin().powi(2) + eps_e * theta_r.cos().powi(2);
    let eps_eff_cproj = 0.5 * (1.0 + (eps_o * eps_e).sqrt());
    let eps_eff_a = 0.5 * (1.0 + (eps_o * eps_zz).sqrt());
    let exact_ratio_2d = eps_eff_cproj / eps_eff_a;

    let mut m = Model::new_3d();
    let sub = m.box_("sapphire", (-400e-6, -200e-6, -500e-6), (400e-6, 200e-6, 0.0));
    let air = m.box_("air", (-400e-6, -200e-6, 0.0), (400e-6, 200e-6, 500e-6));
    let s1 = m.rect("s1", (-300e-6, -50e-6), (300e-6, -10e-6));
    let s2 = m.rect("s2", (-300e-6, 10e-6), (300e-6, 50e-6));
    m.sheet("pad_a", s1, 0.0);
    m.sheet("pad_b", s2, 0.0);
    m.overlay(&[("sapphire", sub), ("air", air)]);
    for sel in ["pad_a", "pad_b"] {
        m.size(&format!("sz_{sel}"), Selector::Name(sel.into()), Some(Expr::Num(28e-6)), None, None);
    }

    // 1. 3D-mesh planar_bem path
    let g = mesh_model(&m.list, &MeshPlan::simple(120e-6)).unwrap();
    let sub_dom = g.domain("sapphire").unwrap();
    let air_dom = g.domain("air").unwrap();
    let run_3d = |euler: [f64; 3]| {
        let mut p = Problem::new(Study::Electrostatic, 1).with_formulation("planar_bem");
        p.materials.set(air_dom, "eps_r", 1.0);
        p.materials.aniso.insert(
            sub_dom,
            Anisotropy { permittivity: Some(sap_tensor.clone()), euler_deg: euler, ..Default::default() },
        );
        p.bcs = vec![
            Bc { labels: g.boundary("pad_a"), kind: BcKind::Terminal("a".into()) },
            Bc { labels: g.boundary("pad_b"), kind: BcKind::Terminal("b".into()) },
        ];
        solve_planar_bem(&g.mesh, &p).unwrap()
    };
    let res_3d_c = run_3d([0.0, 57.6, 0.0]);
    let res_3d_a = run_3d([90.0, 57.6, 0.0]);
    let cm_3d_c = -CapacitanceMatrixData::of(&res_3d_c).unwrap().maxwell_matrix_f[0][1];
    let cm_3d_a = -CapacitanceMatrixData::of(&res_3d_a).unwrap().maxwell_matrix_f[0][1];
    let ratio_3d = cm_3d_c / cm_3d_a;
    eprintln!(
        "M2 3D-mesh planar_bem R-plane sapphire: C_m(c_proj)={cm_3d_c:.4e}, C_m(a)={cm_3d_a:.4e}, ratio={ratio_3d:.4} (2D ref={exact_ratio_2d:.4})"
    );
    assert!(
        (ratio_3d - exact_ratio_2d).abs() / exact_ratio_2d < 0.03,
        "3D-mesh planar_bem R-plane ratio {ratio_3d:.4} diverged > 3% from 2D ref {exact_ratio_2d:.4}"
    );
    assert!(
        res_3d_c.diagnostics.as_ref().unwrap().warnings.iter().any(|w| w.code == "planar_bem_anisotropic_substrate"),
        "expected planar_bem_anisotropic_substrate info diagnostic on 3D-mesh path"
    );

    // 2. Mesh-free PlanarModel path (with extracted global permittivity tensor -> LayerPropInput -> DielectricLayer)
    let ev = evaluate(&m.list).unwrap();
    let labels = ev.label_map().unwrap();
    let sap_id = labels.domain("sapphire").unwrap();
    let air_id = labels.domain("air").unwrap();
    let mut sheets = BTreeSet::new();
    sheets.extend(labels.boundary("pad_a"));
    sheets.extend(labels.boundary("pad_b"));

    let run_pm = |euler: [f64; 3]| {
        let m_glob = tensor_global(&sap_tensor, euler);
        let mut lprops = std::collections::BTreeMap::new();
        lprops.insert(
            sap_id,
            LayerPropInput {
                eps_r: aniso_equiv_eps(m_glob),
                mu_r: 1.0,
                tan_delta: 0.0,
                sigma: 0.0,
                eps_tensor: Some(m_glob),
            },
        );
        lprops.insert(air_id, LayerPropInput::default());
        let pm = PlanarModel::from_evaluated(
            &ev,
            &labels,
            &MeshPlan::simple(120e-6),
            None,
            &lprops,
            &sheets,
            false,
            false,
            false,
            &PlanarModelOptions::default(),
        )
        .unwrap();
        let mut p = Problem::new(Study::Electrostatic, 1).with_formulation("planar_bem");
        p.bcs = vec![
            Bc { labels: labels.boundary("pad_a"), kind: BcKind::Terminal("a".into()) },
            Bc { labels: labels.boundary("pad_b"), kind: BcKind::Terminal("b".into()) },
        ];
        solve_planar_bem_with_planar_model(&pm, &p).unwrap()
    };
    let res_pm_c = run_pm([0.0, 57.6, 0.0]);
    let res_pm_a = run_pm([90.0, 57.6, 0.0]);
    let cm_pm_c = -CapacitanceMatrixData::of(&res_pm_c).unwrap().maxwell_matrix_f[0][1];
    let cm_pm_a = -CapacitanceMatrixData::of(&res_pm_a).unwrap().maxwell_matrix_f[0][1];
    let ratio_pm = cm_pm_c / cm_pm_a;
    eprintln!(
        "M2 PlanarModel planar_bem R-plane sapphire: C_m(c_proj)={cm_pm_c:.4e}, C_m(a)={cm_pm_a:.4e}, ratio={ratio_pm:.4}"
    );
    assert!(
        (ratio_pm - exact_ratio_2d).abs() / exact_ratio_2d < 0.03,
        "PlanarModel planar_bem R-plane ratio {ratio_pm:.4} diverged > 3% from 2D ref {exact_ratio_2d:.4}"
    );
    assert!(
        (ratio_pm - ratio_3d).abs() / ratio_3d < 0.015,
        "PlanarModel ({ratio_pm:.4}) vs 3D-mesh ({ratio_3d:.4}) anisotropic ratio mismatch"
    );
    assert!(
        res_pm_c.diagnostics.as_ref().unwrap().warnings.iter().any(|w| w.code == "planar_bem_anisotropic_substrate"),
        "expected planar_bem_anisotropic_substrate info diagnostic on PlanarModel path"
    );

    // 3. Buried non-adjacent anisotropic layer triggers planar_bem_anisotropic_averaged warning.
    let m_buried = tensor_global(&sap_tensor, [0.0, 57.6, 0.0]);
    let m_2d = femcore::testkit::rect(100e-6, 40e-6, 4, 2);
    let mut sheets_2d = BTreeSet::new();
    for l in &m_2d.cell_labels {
        sheets_2d.insert(*l);
    }
    let stack_buried = CoreLayeredStack {
        layers: vec![
            DielectricLayer {
                name: "buried_sap".into(),
                label: Some(1),
                z0: -500e-6,
                z1: -50e-6,
                eps_r: aniso_equiv_eps(m_buried),
                mu_r: 1.0,
                tan_delta: 0.0,
                sigma: 0.0,
                eps_tensor: Some(m_buried),
            },
            DielectricLayer {
                name: "sio2_cap".into(),
                label: Some(2),
                z0: -50e-6,
                z1: 0.0,
                eps_r: 3.9,
                mu_r: 1.0,
                tan_delta: 0.0,
                sigma: 0.0,
                eps_tensor: None,
            },
            DielectricLayer {
                name: "air".into(),
                label: Some(3),
                z0: 0.0,
                z1: 500e-6,
                eps_r: 1.0,
                mu_r: 1.0,
                tan_delta: 0.0,
                sigma: 0.0,
                eps_tensor: None,
            },
        ],
        z_sheet: 0.0,
        bottom_pec: true,
        top_pec: false,
        bot_eps_r: 1.0,
        bot_tan_delta: 0.0,
        bot_sigma: 0.0,
        top_eps_r: 1.0,
        top_tan_delta: 0.0,
        top_sigma: 0.0,
        top_eps_tensor: None,
        bot_eps_tensor: None,
        box_bounds: None,
    };
    let pm_buried =
        PlanarModel::from_mesh_2d(&m_2d, &sheets_2d, stack_buried, false, &PlanarModelOptions::default()).unwrap();
    let mut p_b = Problem::new(Study::Electrostatic, 1).with_formulation("planar_bem");
    p_b.bcs = vec![Bc { labels: sheets_2d.into_iter().collect(), kind: BcKind::Terminal("pad".into()) }];
    let res_buried = solve_planar_bem_with_planar_model(&pm_buried, &p_b).unwrap();
    assert!(
        res_buried.diagnostics.as_ref().unwrap().warnings.iter().any(|w| w.code == "planar_bem_anisotropic_averaged"),
        "expected planar_bem_anisotropic_averaged warning when buried non-adjacent layer is anisotropic"
    );
}
