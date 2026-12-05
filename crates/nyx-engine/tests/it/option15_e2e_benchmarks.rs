// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Full `geom -> femcore -> solver` end-to-end benchmarks for Option 1.5 (`FEMCORE_3D_MESHING_SPEC.md` §5):
//! B1. cQED cylindrical cavity + orthogonal X-axis coax port + center PEC pin (`nyx_ems::solve_cavity`, curved)
//! B2. Non-Manhattan 45-degree arched CPW airbridge + `Op::Sheet` strips (`nyx_dfs::solve_electrostatics`)
//! B3. 500 x 220 nm SOI tapered waveguide + 15-degree angled OMC nanobeam (`nyx_ems::solve_cavity`, curved)
//! B4. WGM microtoroid on conical pedestal + 5-layer cylindrical PML (`nyx_dfs::solve_electrostatics_mixed`)
//! B5. KOH slanted-wall MEMS cavity + circular release holes + `top_elec` sheet (`nyx_dfs::solve_electrostatics`)

use femcore::mesh::SimplexMesh;
use femcore::meshing::geomdrive::{GeomMeshOpts, MeshedGeom};
use femcore::meshing::request::{mesh_request, MeshRequest};
use femcore::meshing::{mesh_model, MeshPlan};
use geom::expr::Expr;
use geom::model::{Axis, Model, PmlCoordKind, TStep};
use nyx_dfs::{solve_electrostatics, solve_electrostatics_mixed, Bc, BcKind, Problem as DfsProblem, Study as DfsStudy};
use nyx_ems::{solve_cavity, Problem as EmsProblem, Study as EmsStudy};
use nyx_physics::{check_result_finite, discretise, discretise_mixed, Mesh, SolveResult};
use std::collections::BTreeSet;

fn assert_no_cdt_fallback(warnings: &[String]) {
    assert!(
        !warnings.iter().any(|w| w.contains("cdt3d fallback to lattice mesher")),
        "expected direct cdt3d without lattice fallback, got warnings: {warnings:?}"
    );
}

fn rot(axis: Axis, deg: f64, about: [f64; 3]) -> TStep {
    TStep::Rotate { axis, deg: Expr::Num(deg), about: [Expr::Num(about[0]), Expr::Num(about[1]), Expr::Num(about[2])] }
}

fn build_b1_model() -> Model {
    let mut m = Model::new_3d();
    let r_cav = 0.015;
    let r_coax_out = 0.015;
    let r_pin = 0.004;
    let cavity = m.cylinder("cavity", (0.0, 0.0, -0.016), r_cav, 0.032);
    let coax_port = m.cylinder_along("coax_port", Axis::X, (0.0, 0.0, 0.0), r_coax_out, 0.021);
    let vacuum_space = m.union("cavity_vac", &[cavity, coax_port]);
    let center_pin = m.cylinder_along("center_pin", Axis::X, (0.004, 0.0, 0.0), r_pin, 0.017);
    let vac_with_hole = m.difference("vac_diff", vacuum_space, &[center_pin]);
    m.overlay(&[("vacuum", vac_with_hole), ("pin", center_pin)]);
    m
}

fn build_b2_model() -> Model {
    let mut m = Model::new_3d();
    let sub = m.box_("sub", (-200e-6, -200e-6, -150e-6), (200e-6, 200e-6, 0.0));
    let air = m.box_("air", (-200e-6, -200e-6, 0.0), (200e-6, 200e-6, 150e-6));

    let gnd_l = m.rect("gnd_l", (-120e-6, -120e-6), (-20e-6, 120e-6));
    let sig = m.rect("sig", (-10e-6, -120e-6), (10e-6, 120e-6));
    let gnd_r = m.rect("gnd_r", (20e-6, -120e-6), (120e-6, 120e-6));
    m.sheet("sh_gnd_l", gnd_l, 0.0);
    m.sheet("sh_sig", sig, 0.0);
    m.sheet("sh_gnd_r", gnd_r, 0.0);

    let leg_l = m.box_("leg_l", (-40e-6, -12e-6, 0.0), (-25e-6, 12e-6, 18e-6));
    let leg_r = m.box_("leg_r", (25e-6, -12e-6, 0.0), (40e-6, 12e-6, 18e-6));
    let span_raw = m.box_("span", (-32e-6, -12e-6, 16e-6), (32e-6, 12e-6, 26e-6));
    let span_tilted = m.transform("span_tilted", span_raw, vec![rot(Axis::Y, 12.0, [0.0, 0.0, 21e-6])]);
    let bridge_raw = m.union("bridge_raw", &[leg_l, leg_r, span_tilted]);
    let bridge_45 = m.transform("bridge_45", bridge_raw, vec![rot(Axis::Z, 45.0, [0.0, 0.0, 0.0])]);

    m.overlay(&[("sub", sub), ("air", air), ("bridge", bridge_45)]);
    m
}

fn build_b3_model() -> Model {
    let mut m = Model::new_3d();
    let clad = m.box_("clad", (-4e-6, -2e-6, -1e-6), (4e-6, 2e-6, 1.2e-6));
    let wg_base = m.rounded_rect("wg_base", (-3.5e-6, -250e-9), (-0.8e-6, 250e-9), 50e-9);
    let wg_taper = m.extrude_tapered("wg_taper", wg_base, 0.0, 220e-9, 8.0);

    let beam = m.box_("beam", (-1.0e-6, -300e-9, 0.0), (3.2e-6, 300e-9, 220e-9));
    let h1 = m.cylinder("h1", (0.2e-6, 0.0, -50e-9), 110e-9, 320e-9);
    let h2 = m.cylinder("h2", (1.2e-6, 0.0, -50e-9), 120e-9, 320e-9);
    let pierced = m.difference("pierced", beam, &[h1, h2]);
    let omc = m.transform("omc", pierced, vec![rot(Axis::Z, 15.0, [0.0, 0.0, 110e-9])]);

    let si_core = m.union("si_core", &[wg_taper, omc]);
    m.overlay(&[("clad", clad), ("Si", si_core)]);
    m
}

fn build_b4_model() -> Model {
    let mut m = Model::new_3d();
    let air = m.cylinder("air", (0.0, 0.0, -10e-6), 40e-6, 40e-6);
    let pedestal = m.cone("pedestal", (0.0, 0.0, 0.0), 16e-6, 23e-6, 13.5e-6);
    let toroid = m.torus("toroid", (0.0, 0.0, 13.0e-6), 24e-6, 4.0e-6);
    let fused = m.union("device", &[pedestal, toroid]);

    m.overlay(&[("air", air), ("device", fused)]);
    m.absorbing_layer("pml", PmlCoordKind::Cylindrical, 10e-6, 5.0);
    m
}

fn build_b5_model() -> Model {
    let mut m = Model::new_3d();
    let wafer = m.box_("wafer", (-5.0, -5.0, -2.0), (5.0, 5.0, 1.0));
    let pit_prof = m.rect("pit_prof", (-3.0, -3.0), (3.0, 3.0));
    let pit = m.extrude_tapered("pit", pit_prof, -0.5, 1.05, 35.0);
    let h1 = m.cylinder("rel1", (-1.5, 0.0, -1.0), 0.45, 2.2);
    let h2 = m.cylinder("rel2", (1.5, 0.0, -1.0), 0.45, 2.2);
    let mems = m.difference("mems", wafer, &[pit, h1, h2]);

    let el = m.rect("elec", (-3.5, -1.2), (3.5, 1.2));
    m.sheet("top_elec", el, 0.4);
    let air = m.box_("air", (-5.0, -5.0, -2.0), (5.0, 5.0, 2.0));
    m.overlay(&[("air", air), ("mems", mems)]);
    m
}

fn interface_labels_present(g: &MeshedGeom, a: &str, b: &str, facet_labels: &[i32]) -> Vec<i32> {
    let present: BTreeSet<i32> = facet_labels.iter().copied().collect();
    let ab = format!("{a}|{b}");
    let ba = format!("{b}|{a}");
    let mut raw = g.boundary(&ab);
    if raw.is_empty() {
        raw = g.boundary(&ba);
    }
    let out: Vec<i32> = raw.into_iter().filter(|l| present.contains(l)).collect();
    if out.is_empty() {
        let avail: Vec<&str> = g.labels.boundaries.iter().map(|b| b.name.as_str()).collect();
        panic!("expected non-empty interface labels for '{ab}' / '{ba}', available boundaries: {avail:?}");
    }
    out
}

fn boundary_labels_present(g: &MeshedGeom, name: &str, facet_labels: &[i32]) -> Vec<i32> {
    let present: BTreeSet<i32> = facet_labels.iter().copied().collect();
    let out: Vec<i32> = g.boundary(name).into_iter().filter(|l| present.contains(l)).collect();
    assert!(!out.is_empty(), "expected non-empty facet labels for '{name}'");
    out
}

fn exterior_labels_excluding(mesh: &SimplexMesh, exclude: &[i32]) -> Vec<i32> {
    let ext = mesh.exterior_facets();
    let excl: BTreeSet<i32> = exclude.iter().copied().collect();
    let mut out = BTreeSet::new();
    for (f, &is_ext) in ext.iter().enumerate() {
        if is_ext && !excl.contains(&mesh.facet_labels[f]) {
            out.insert(mesh.facet_labels[f]);
        }
    }
    assert!(!out.is_empty(), "expected non-empty exterior facet labels");
    out.into_iter().collect()
}

fn assert_tet_mesh_quality(tag: &str, mesh: &SimplexMesh, min_q_floor: f64) {
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let cross =
        |a: [f64; 3], b: [f64; 3]| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let pt = |v: u32| {
        let i = (v as usize) * 3;
        [mesh.points[i], mesh.points[i + 1], mesh.points[i + 2]]
    };
    let mut min_q = f64::INFINITY;
    for c in 0..mesh.n_cells() {
        let base = c * 4;
        let tv = [mesh.cells[base], mesh.cells[base + 1], mesh.cells[base + 2], mesh.cells[base + 3]];
        let p = [pt(tv[0]), pt(tv[1]), pt(tv[2]), pt(tv[3])];
        let det6 = dot(sub(p[1], p[0]), cross(sub(p[2], p[0]), sub(p[3], p[0])));
        assert!(det6 > 0.0 && det6.is_finite(), "{tag}: cell {c} non-positive det6 {det6}");
        let mut sum_l2 = 0.0f64;
        for &(i, j) in &[(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)] {
            let d = sub(p[i], p[j]);
            sum_l2 += dot(d, d);
        }
        assert!(sum_l2 > 0.0 && sum_l2.is_finite(), "{tag}: cell {c} degenerate edge length sum");
        let q = (12.0 * (0.5 * det6).cbrt().powi(2) / sum_l2).clamp(0.0, 1.0);
        min_q = min_q.min(q);
    }
    assert!(min_q >= min_q_floor, "{tag}: min tet mean-ratio quality {min_q:.3e} below floor {min_q_floor:.3e}");
}

fn assert_dfs_electrostatic_valid(tag: &str, res: &SolveResult) {
    check_result_finite(res).unwrap_or_else(|e| panic!("{tag}: non-finite SolveResult: {e}"));
    let vmin = res.scalar("V min").expect("V min scalar");
    let vmax = res.scalar("V max").expect("V max scalar");
    let energy = res.scalar("stored energy W_e").expect("stored energy W_e scalar");
    let cap = res.scalar("capacitance C").expect("capacitance C scalar");
    // 3D unstructured Delaunay and curved mixed meshes with dielectric jumps do not guarantee the
    // 2D M-matrix discrete maximum principle to 1e-9; bound extrema against gross artifacts instead.
    assert!((-0.25..=1e-6).contains(&vmin), "{tag}: unexpected V min {vmin}");
    assert!((1.0 - 1e-6..=1.25).contains(&vmax), "{tag}: unexpected V max {vmax}");
    assert!(energy.is_finite() && energy > 0.0, "{tag}: expected W_e > 0, got {energy}");
    assert!(cap.is_finite() && cap > 0.0, "{tag}: expected C > 0, got {cap}");
    assert!((cap - 2.0 * energy).abs() <= 1e-10 * cap, "{tag}: energy-capacitance mismatch W_e={energy} C={cap}");
    if let Some(diag) = &res.diagnostics {
        assert!(diag.converged, "{tag}: linear solver did not converge");
        assert!(
            diag.max_algebraic_residual < 1e-8,
            "{tag}: excessive algebraic residual {}",
            diag.max_algebraic_residual
        );
    }
}

#[test]
fn e2e_b1_cqed_cylindrical_cavity_x_coax_pin_ems() {
    let m = build_b1_model();
    let plan =
        MeshPlan { opts: GeomMeshOpts { curved: true, ..GeomMeshOpts::new(0.0045) }, ..MeshPlan::simple(0.0045) };
    let g = mesh_model(&m.list, &plan).expect("B1 mesh_model");
    assert_no_cdt_fallback(&g.warnings);
    assert!(g.mesh.has_curved(), "B1 expected curved P2 edge nodes");

    let exchange = Mesh::from_solver_mesh(&g.mesh).expect("B1 exchange mesh");
    let disc = discretise(&exchange).expect("B1 discretise");
    let vac = g.domain("vacuum").expect("vacuum domain");
    let pin = g.domain("pin").expect("pin domain");
    let pin_labs = interface_labels_present(&g, "vacuum", "pin", &disc.facet_labels);

    let mut prob = EmsProblem::new(EmsStudy::Cavity { n_modes: 3, f_search: 6.5e9 }, 1);
    prob.materials.set(vac, "eps_r", 1.0);
    prob.materials.set(pin, "eps_r", 1.0);
    prob.materials.default.insert("mu_r".into(), 1.0);
    prob.pec = pin_labs;

    let res = solve_cavity(&disc, &prob).expect("B1 solve_cavity");
    check_result_finite(&res).expect("B1 finite SolveResult");
    assert!(!res.solutions.is_empty(), "B1 expected >= 1 cavity eigenmode");
    for (i, sol) in res.solutions.iter().enumerate() {
        let freq = sol.value.expect("B1 mode frequency");
        assert!(freq.is_finite() && freq > 1.0e9, "B1 mode {i} frequency out of range: {freq}");
    }
}

#[test]
fn e2e_b2_cpw_airbridge_45deg_sheets_dfs() {
    let m = build_b2_model();
    let g = mesh_model(&m.list, &MeshPlan::simple(35e-6)).expect("B2 mesh_model");
    assert_no_cdt_fallback(&g.warnings);

    let exchange = Mesh::from_solver_mesh(&g.mesh).expect("B2 exchange mesh");
    let disc = discretise(&exchange).expect("B2 discretise");
    let mut prob = DfsProblem::new(DfsStudy::Electrostatic, 1);
    prob.materials.set(g.domain("sub").expect("sub"), "eps_r", 11.45);
    prob.materials.set(g.domain("air").expect("air"), "eps_r", 1.0);
    prob.materials.set(g.domain("bridge").expect("bridge"), "eps_r", 1.0);

    let sig_labs = boundary_labels_present(&g, "sh_sig", &disc.facet_labels);
    let mut gnd_labs = boundary_labels_present(&g, "sh_gnd_l", &disc.facet_labels);
    gnd_labs.extend(boundary_labels_present(&g, "sh_gnd_r", &disc.facet_labels));
    prob.bcs =
        vec![Bc { labels: sig_labs, kind: BcKind::Potential(1.0) }, Bc { labels: gnd_labs, kind: BcKind::Ground }];

    let res = solve_electrostatics(&disc, &prob).expect("B2 solve_electrostatics");
    assert_tet_mesh_quality("B2", &g.mesh, 5e-3);
    assert_dfs_electrostatic_valid("B2", &res);
}

#[test]
fn e2e_b3_soi_taper_omc_nanobeam_curved_ems() {
    let m = build_b3_model();
    let plan =
        MeshPlan { opts: GeomMeshOpts { curved: true, ..GeomMeshOpts::new(0.45e-6) }, ..MeshPlan::simple(0.45e-6) };
    let g = mesh_model(&m.list, &plan).expect("B3 mesh_model");
    assert_no_cdt_fallback(&g.warnings);
    assert!(g.mesh.has_curved(), "B3 expected curved P2 edge nodes");

    let exchange = Mesh::from_solver_mesh(&g.mesh).expect("B3 exchange mesh");
    let disc = discretise(&exchange).expect("B3 discretise");
    let mut prob = EmsProblem::new(EmsStudy::Cavity { n_modes: 2, f_search: 80.0e12 }, 1);
    prob.materials.set(g.domain("Si").expect("Si"), "eps_r", 12.11);
    prob.materials.set(g.domain("clad").expect("clad"), "eps_r", 2.085);
    prob.materials.default.insert("mu_r".into(), 1.0);

    let res = solve_cavity(&disc, &prob).expect("B3 solve_cavity");
    check_result_finite(&res).expect("B3 finite SolveResult");
    assert!(!res.solutions.is_empty(), "B3 expected >= 1 optical eigenmode");
    for (i, sol) in res.solutions.iter().enumerate() {
        let freq = sol.value.expect("B3 mode frequency");
        assert!(freq.is_finite() && freq > 1.0e13, "B3 mode {i} frequency out of range: {freq}");
    }
}

#[test]
fn e2e_b4_wgm_toroid_pedestal_cylindrical_pml_mixed() {
    let m = build_b4_model();
    let req = MeshRequest { h: 8.0e-6, max_dev: Some(1.5e-6), curved: true, ..MeshRequest::default() };
    let (g, rep) = mesh_request(&m.list, &req).expect("B4 mesh_request");
    assert_no_cdt_fallback(&g.warnings);
    assert!(rep.pml_warnings.is_empty(), "unexpected pml_warnings: {:?}", rep.pml_warnings);
    assert!(rep.element_counts.get("tet").copied().unwrap_or(0) > 0, "expected tet cells in B4");
    assert!(rep.element_counts.get("prism").copied().unwrap_or(0) > 0, "expected prism PML cells in B4");
    assert!(rep.element_counts.get("hex").copied().unwrap_or(0) > 0, "expected hex PML cells in B4");

    let cells = g.cells.as_ref().expect("B4 uncut CellMesh<3>").clone();
    let mixed = discretise_mixed(&cells).expect("B4 discretise_mixed");
    let mut outer_set = BTreeSet::new();
    for (f, &is_ext) in mixed.exterior_facets.iter().enumerate() {
        if is_ext {
            outer_set.insert(mixed.facet_labels[f]);
        }
    }
    let outer_labs: Vec<i32> = outer_set.iter().copied().collect();
    assert!(!outer_labs.is_empty(), "B4 expected exterior PML facets");
    let dev_labs: Vec<i32> = interface_labels_present(&g, "air", "device", &mixed.facet_labels)
        .into_iter()
        .filter(|l| !outer_set.contains(l))
        .collect();
    assert!(!dev_labs.is_empty(), "B4 expected interior device facets");

    let mut prob = DfsProblem::new(DfsStudy::Electrostatic, 1);
    prob.materials.default.insert("eps_r".into(), 1.0);
    prob.materials.set(g.domain("device").expect("device"), "eps_r", 2.085);
    prob.bcs =
        vec![Bc { labels: dev_labs, kind: BcKind::Potential(1.0) }, Bc { labels: outer_labs, kind: BcKind::Ground }];

    let res = solve_electrostatics_mixed(&cells, &prob).expect("B4 solve_electrostatics_mixed");
    assert_dfs_electrostatic_valid("B4", &res);
}

#[test]
fn e2e_b5_koh_mems_cavity_sheet_electrode_dfs() {
    let m = build_b5_model();
    let g = mesh_model(&m.list, &MeshPlan::simple(1.2)).expect("B5 mesh_model");
    assert_no_cdt_fallback(&g.warnings);

    let exchange = Mesh::from_solver_mesh(&g.mesh).expect("B5 exchange mesh");
    let disc = discretise(&exchange).expect("B5 discretise");
    let mut prob = DfsProblem::new(DfsStudy::Electrostatic, 1);
    prob.materials.set(g.domain("mems").expect("mems"), "eps_r", 11.7);
    prob.materials.set(g.domain("air").expect("air"), "eps_r", 1.0);

    let elec_labs = boundary_labels_present(&g, "top_elec", &disc.facet_labels);
    let gnd_labs = exterior_labels_excluding(&g.mesh, &elec_labs);
    prob.bcs =
        vec![Bc { labels: elec_labs, kind: BcKind::Potential(1.0) }, Bc { labels: gnd_labs, kind: BcKind::Ground }];

    let res = solve_electrostatics(&disc, &prob).expect("B5 solve_electrostatics");
    assert_tet_mesh_quality("B5", &g.mesh, 5e-3);
    assert_dfs_electrostatic_valid("B5", &res);
}
