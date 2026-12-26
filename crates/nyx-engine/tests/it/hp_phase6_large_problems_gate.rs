// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 6 large-problem high-order (`hp`) end-to-end gate tests:
//! - Static condensation (`CondensedShiftedSolver`) for `p = 6` 3D `H(curl)` cavities and swept `H¹` elasticity.
//! - Matrix-free `p`-multigrid + elastic AMG `LOBPCG` (`lobpcg_pmg`) for `p = 4` microscale mechanics
//!   (both symmetry-constrained SPD and free-free with mass shift + 6 rigid-body modes).
//! - Analytical cold-start memory admission for `>= 1M`-DOF `p = 4` mechanics on `p-MG + LOBPCG`.

use femcore::hp::assemble::{assemble_h1_elastic_3d, assemble_hcurl_3d, free_dofs};
use femcore::hp::condense::{collect_cell_interior_blocks_from_free, CondensedShiftedSolver};
use femcore::hp::dofmap::HpDofMap;
use femcore::hp::HpSpace;
use femcore::linalg::direct::{Definiteness, ShiftedFactorization, ShiftedSolver};
use femcore::linalg::driver::{eigs_sym_with_solver, EigOpts};
use femcore::linalg::problem::Symmetry;
use femcore::material::isotropic_stiffness;
use femcore::mesh::cells::{CellMesh, CellType};
use femcore::mesh::mixed::{cell_local_quad_faces, cell_local_tri_faces, MixedDiscretisation};
use femcore::progress::Progress;
use nyx_engine::estimate::{admit_cold_start, analytical_cold_start_estimate_for_cells};
use nyx_engine::project::Project;
use nyx_engine::Engine;
use nyx_physics::{ProblemSpec, SolveResult};
use serde_json::{json, Value};
use std::f64::consts::PI;

/// Exact SI speed of light in vacuum (m/s).
const C0: f64 = 299_792_458.0;

/// Microscale isotropic silicon box dimensions and material parameters (matching Phase 3 gates).
const BOX_LX: f64 = 1.0e-6;
const BOX_LY: f64 = 0.85e-6;
const BOX_LZ: f64 = 0.70e-6;
const BOX_E_PA: f64 = 169.0e9;
const BOX_NU: f64 = 0.28;
const BOX_RHO: f64 = 2329.0;

fn call(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("command `{name}` failed: {err}"))
}

fn sorted_mode_freqs(res: &SolveResult) -> Vec<f64> {
    let mut freqs: Vec<f64> =
        res.solutions.iter().filter_map(|s| s.value.or_else(|| s.eigenvalue.map(|ev| ev[0]))).collect();
    freqs.sort_by(f64::total_cmp);
    freqs
}

fn max_rel_error(computed: &[f64], reference: &[f64]) -> f64 {
    assert_eq!(computed.len(), reference.len(), "mode count mismatch: {} vs {}", computed.len(), reference.len());
    computed.iter().zip(reference.iter()).map(|(c, r)| (c - r).abs() / r.abs()).fold(0.0_f64, f64::max)
}

/// Exact sorted eigenfrequencies (Hz) of an empty PEC rectangular cavity `[0, a] x [0, b] x [0, c]`.
fn exact_pec_box_modes(a: f64, b: f64, c: f64, count: usize) -> Vec<f64> {
    let mut freqs = Vec::new();
    for m in 0..=4usize {
        for n in 0..=4usize {
            for l in 0..=4usize {
                let active = usize::from(m > 0) + usize::from(n > 0) + usize::from(l > 0);
                if active < 2 {
                    continue;
                }
                let mult = if active == 3 { 2 } else { 1 };
                let f = 0.5 * C0 * ((m as f64 / a).powi(2) + (n as f64 / b).powi(2) + (l as f64 / c).powi(2)).sqrt();
                for _ in 0..mult {
                    freqs.push(f);
                }
            }
        }
    }
    freqs.sort_by(f64::total_cmp);
    freqs.truncate(count);
    freqs
}

/// Exact sorted eigenfrequencies (Hz) of an isotropic elastic box `[0, Lx] x [0, Ly] x [0, Lz]`
/// with even symmetry (`u . n = 0`, zero tangential traction) on all 6 faces.
fn exact_elastic_box_modes(lx: f64, ly: f64, lz: f64, e_pa: f64, nu: f64, rho: f64, count: usize) -> Vec<f64> {
    let mu = e_pa / (2.0 * (1.0 + nu));
    let lam = e_pa * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let c_l = ((lam + 2.0 * mu) / rho).sqrt();
    let c_t = (mu / rho).sqrt();

    let mut freqs = Vec::new();
    for nx in 0..=8usize {
        for ny in 0..=8usize {
            for nz in 0..=8usize {
                let active = usize::from(nx > 0) + usize::from(ny > 0) + usize::from(nz > 0);
                if active == 0 {
                    continue;
                }
                let k_over_pi = ((nx as f64 / lx).powi(2) + (ny as f64 / ly).powi(2) + (nz as f64 / lz).powi(2)).sqrt();
                freqs.push(0.5 * c_l * k_over_pi);
                for _ in 0..(active - 1) {
                    freqs.push(0.5 * c_t * k_over_pi);
                }
            }
        }
    }
    freqs.sort_by(f64::total_cmp);
    freqs.truncate(count);
    freqs
}

fn add_swept_box_even_symmetry(e: &mut Engine) {
    // 2D profiles lie in the (x, z) plane; sweep end-caps are named `zmin` / `zmax` for sweep_axis "Z".
    let faces = [
        "outer & plane(x = 0)".to_string(),
        format!("outer & plane(x = {BOX_LX:e})"),
        "outer & plane(z = 0)".to_string(),
        format!("outer & plane(z = {BOX_LY:e})"),
        "zmin".to_string(),
        "zmax".to_string(),
    ];
    for face in &faces {
        call(
            e,
            "add_condition",
            json!({ "physics": "sms", "on": face, "kind": "symmetry", "params": { "parity": "even" } }),
        );
    }
}

fn add_box_even_symmetry(e: &mut Engine) {
    let faces = [
        "outer & plane(x = 0)".to_string(),
        format!("outer & plane(x = {BOX_LX:e})"),
        "outer & plane(y = 0)".to_string(),
        format!("outer & plane(y = {BOX_LY:e})"),
        "outer & plane(z = 0)".to_string(),
        format!("outer & plane(z = {BOX_LZ:e})"),
    ];
    for face in &faces {
        call(
            e,
            "add_condition",
            json!({ "physics": "sms", "on": face, "kind": "symmetry", "params": { "parity": "even" } }),
        );
    }
}

/// Pushes all boundary (single-incident) triangular and quadrilateral faces of `cm` with label `1`.
fn push_exterior_facets(cm: &mut CellMesh<3>) {
    use std::collections::BTreeMap;
    let mut seen: BTreeMap<Vec<u32>, (usize, Vec<u32>)> = BTreeMap::new();
    for ci in 0..cm.n_cells() {
        let ct = cm.types[ci];
        let vs = cm.cell(ci);
        for lf in cell_local_tri_faces(ct) {
            let verts = vec![vs[lf[0]], vs[lf[1]], vs[lf[2]]];
            let mut key = verts.clone();
            key.sort_unstable();
            seen.entry(key).and_modify(|e| e.0 += 1).or_insert((1, verts));
        }
        for lq in cell_local_quad_faces(ct) {
            let verts = vec![vs[lq[0]], vs[lq[1]], vs[lq[2]], vs[lq[3]]];
            let mut key = verts.clone();
            key.sort_unstable();
            seen.entry(key).and_modify(|e| e.0 += 1).or_insert((1, verts));
        }
    }
    for (count, verts) in seen.into_values() {
        if count == 1 {
            cm.push_facet(&verts, 1);
        }
    }
}

/// Builds a conforming structured Kuhn-tetrahedral box mesh `[0, lx] x [0, ly] x [0, lz]`
/// with `nx x ny x nz` cube subdivisions (6 positively oriented tets per cube).
fn build_kuhn_tet_box(lx: f64, ly: f64, lz: f64, nx: usize, ny: usize, nz: usize) -> MixedDiscretisation {
    let idx = |i: usize, j: usize, k: usize| -> u32 { ((k * (ny + 1) + j) * (nx + 1) + i) as u32 };
    let mut cm = CellMesh::<3>::new();
    for k in 0..=nz {
        let z = lz * (k as f64) / (nz as f64);
        for j in 0..=ny {
            let y = ly * (j as f64) / (ny as f64);
            for i in 0..=nx {
                let x = lx * (i as f64) / (nx as f64);
                cm.points.push([x, y, z]);
            }
        }
    }
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let v000 = idx(i, j, k);
                let v100 = idx(i + 1, j, k);
                let v010 = idx(i, j + 1, k);
                let v110 = idx(i + 1, j + 1, k);
                let v001 = idx(i, j, k + 1);
                let v101 = idx(i + 1, j, k + 1);
                let v011 = idx(i, j + 1, k + 1);
                let v111 = idx(i + 1, j + 1, k + 1);
                let tets = [
                    [v000, v100, v110, v111],
                    [v000, v101, v100, v111],
                    [v000, v110, v010, v111],
                    [v000, v010, v011, v111],
                    [v000, v001, v101, v111],
                    [v000, v011, v001, v111],
                ];
                for tet in tets {
                    cm.push_cell(CellType::Tet, &tet, 1);
                }
            }
        }
    }
    push_exterior_facets(&mut cm);
    let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
    md.validate_conforming().unwrap();
    md
}

/// Builds a conforming structured hexahedral box mesh `[0, lx] x [0, ly] x [0, lz]`.
fn build_hex_box(lx: f64, ly: f64, lz: f64, nx: usize, ny: usize, nz: usize) -> MixedDiscretisation {
    let idx = |i: usize, j: usize, k: usize| -> u32 { ((k * (ny + 1) + j) * (nx + 1) + i) as u32 };
    let mut cm = CellMesh::<3>::new();
    for k in 0..=nz {
        let z = lz * (k as f64) / (nz as f64);
        for j in 0..=ny {
            let y = ly * (j as f64) / (ny as f64);
            for i in 0..=nx {
                let x = lx * (i as f64) / (nx as f64);
                cm.points.push([x, y, z]);
            }
        }
    }
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                cm.push_cell(
                    CellType::Hex,
                    &[
                        idx(i, j, k),
                        idx(i + 1, j, k),
                        idx(i + 1, j + 1, k),
                        idx(i, j + 1, k),
                        idx(i, j, k + 1),
                        idx(i + 1, j, k + 1),
                        idx(i + 1, j + 1, k + 1),
                        idx(i, j + 1, k + 1),
                    ],
                    1,
                );
            }
        }
    }
    push_exterior_facets(&mut cm);
    let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
    md.validate_conforming().unwrap();
    md
}

fn build_microscale_box_engine(order: u8, h: f64, n_modes: usize, solver: &str, with_symmetry: bool) -> Engine {
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": format!("pmg_box_p{order}_{solver}"), "dim": 3 }));
    call(&mut e, "add_box", json!({ "name": "box", "min": [0.0, 0.0, 0.0], "max": [BOX_LX, BOX_LY, BOX_LZ] }));
    call(&mut e, "add_overlay", json!({ "regions": [{ "name": "solid", "input": "box" }] }));
    call(&mut e, "set_mesh", json!({ "h": h }));
    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "sms",
            "study": "eigenfrequency",
            "order": order,
            "study_params": { "n_modes": n_modes, "f_search": 0.0, "solver": solver }
        }),
    );
    call(
        &mut e,
        "set_material",
        json!({
            "physics": "sms",
            "region": "solid",
            "material": { "E": BOX_E_PA, "nu": BOX_NU, "rho": BOX_RHO }
        }),
    );
    if with_symmetry {
        add_box_even_symmetry(&mut e);
    }
    e
}

#[test]
fn phase6_1_static_condensation_ems_p6_matches_uncondensed() {
    let (a, b, c) = (0.04_f64, 0.03_f64, 0.025_f64);
    let exact = exact_pec_box_modes(a, b, c, 3);
    let f_floor = 0.5 * C0 * ((1.0 / a).powi(2) + (1.0 / b).powi(2)).sqrt();

    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "ems_condense_p6", "dim": 3 }));
    call(&mut e, "add_box", json!({ "name": "cavity", "min": [0.0, 0.0, 0.0], "max": [a, b, c] }));
    call(&mut e, "add_overlay", json!({ "regions": [{ "name": "air", "input": "cavity" }] }));
    call(&mut e, "set_mesh", json!({ "h": 0.025 }));
    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "cavity",
            "order": 6,
            "study_params": { "n_modes": 3, "f_search": 5.5e9 }
        }),
    );
    call(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0, "mu_r": 1.0 } }),
    );
    call(&mut e, "mesh_build", json!({}));
    call(&mut e, "solve_run", json!({}));

    let (res, _) = e.result("ems").expect("ems p=6 result");
    let diag = res.diagnostics.as_ref().expect("ems diagnostics");
    assert_eq!(diag.solver_kind, "projected_shift_invert_real");
    assert!(
        res.log.iter().any(|l| l.contains("static condensation: eliminated")),
        "missing static condensation log line: {:?}",
        res.log
    );
    assert!(
        res.log.iter().any(|l| l.contains("condensed factor_nnz=")),
        "missing condensed factor_nnz log line: {:?}",
        res.log
    );

    let freqs = sorted_mode_freqs(res);
    assert_eq!(freqs.len(), 3);
    assert!(freqs.iter().all(|&f| f > 0.9999 * f_floor), "false mode below PEC cutoff {f_floor:.6e} Hz: {freqs:?}");
    let rel_err = max_rel_error(&freqs, &exact);
    assert!(rel_err < 1e-4, "ems p=6 cavity rel_err {rel_err:.3e} >= 1e-4 ({freqs:?} vs {exact:?})");

    // Direct femcore comparison: CondensedShiftedSolver vs ShiftedFactorization on p = 6 H(curl) tet mesh.
    let (lx, ly, lz) = (1.0_f64, 0.9_f64, 0.8_f64);
    let md = build_kuhn_tet_box(lx, ly, lz, 2, 2, 1);
    let dm = HpDofMap::uniform(&md, HpSpace::HCurl, 6);
    let inv_mu = vec![1.0; md.n_cells()];
    let eps = vec![1.0; md.n_cells()];
    let (k, m) = assemble_hcurl_3d(&md, &dm, &inv_mu, &eps);
    let fixed = dm.exterior_boundary_dofs(&md);
    assert!(!fixed.is_empty(), "expected non-empty PEC exterior boundary DOFs");
    let free = free_dofs(dm.n_dofs, &fixed);
    let kff = k.submatrix(&free, &free);
    let mff = m.submatrix(&free, &free);
    let blocks = collect_cell_interior_blocks_from_free(&dm, 1, &free);

    // Shift just below the lowest physical mode k_110^2 = pi^2 * (1/1.0^2 + 1/0.9^2) ~= 22.054.
    let sigma = 21.0_f64;
    assert!(sigma < PI * PI * ((1.0 / lx).powi(2) + (1.0 / ly).powi(2)));
    let mut cond =
        CondensedShiftedSolver::new(&kff, Some(&mff), blocks, Definiteness::General).expect("condensed H(curl) solver");
    let mut uncond =
        ShiftedFactorization::new(&kff, Some(&mff), Definiteness::General).expect("uncondensed H(curl) solver");

    let p_cond = eigs_sym_with_solver(&kff, &mff, sigma, 3, Symmetry::Hermitian, &EigOpts::default(), None, &mut cond)
        .expect("condensed H(curl) eigen solve");
    let p_uncond =
        eigs_sym_with_solver(&kff, &mff, sigma, 3, Symmetry::Hermitian, &EigOpts::default(), None, &mut uncond)
            .expect("uncondensed H(curl) eigen solve");

    assert!(cond.n_eliminated() > 0, "expected cell-interior H(curl) DOFs eliminated");
    let cond_nnz = cond.stats().factor_nnz;
    let uncond_nnz = uncond.stats().factor_nnz;
    assert!(
        cond_nnz > 0 && cond_nnz < uncond_nnz,
        "expected condensed factor_nnz ({cond_nnz}) < uncondensed factor_nnz ({uncond_nnz})"
    );

    let mut ev_c = p_cond.values;
    let mut ev_u = p_uncond.values;
    ev_c.sort_by(f64::total_cmp);
    ev_u.sort_by(f64::total_cmp);
    assert!(ev_c.iter().all(|&lam| lam > 1.0), "expected 3 nonzero H(curl) modes, got {ev_c:?}");
    let eig_rel = max_rel_error(&ev_c, &ev_u);
    assert!(eig_rel < 1e-11, "H(curl) p=6 condensed vs uncondensed rel diff {eig_rel:.3e} >= 1e-11");

    eprintln!(
        "phase6_1_ems_p6: engine rel_err={rel_err:.3e}, direct n_elim={}, factor_nnz {cond_nnz} < {uncond_nnz}, eig_rel={eig_rel:.3e}",
        cond.n_eliminated()
    );
}

#[test]
fn phase6_1_static_condensation_sms_p6_swept_matches_uncondensed() {
    let exact = exact_elastic_box_modes(BOX_LX, BOX_LY, BOX_LZ, BOX_E_PA, BOX_NU, BOX_RHO, 6);

    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "sms_swept_condense_p6", "dim": 2 }));
    call(&mut e, "add_rect", json!({ "name": "rect", "min": [0.0, 0.0], "max": [BOX_LX, BOX_LY] }));
    call(&mut e, "add_overlay", json!({ "regions": [{ "name": "solid", "input": "rect" }] }));
    call(
        &mut e,
        "set_mesh",
        json!({
            "h": 0.5e-6,
            "curved": true,
            "sweep_axis": "Z",
            "sweep": [{ "thickness": BOX_LZ, "n": 2 }]
        }),
    );
    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "sms",
            "study": "eigenfrequency",
            "order": 6,
            "study_params": { "n_modes": 6, "f_search": 0.0, "solver": "direct" }
        }),
    );
    call(
        &mut e,
        "set_material",
        json!({
            "physics": "sms",
            "region": "solid",
            "material": { "E": BOX_E_PA, "nu": BOX_NU, "rho": BOX_RHO }
        }),
    );
    add_swept_box_even_symmetry(&mut e);

    call(&mut e, "mesh_build", json!({}));
    let mixed = e.model().expect("swept model").mixed_mesh();
    assert!(!mixed.is_pure_simplex(), "expected non-simplex swept mesh to trigger sms p=6 condensation");
    call(&mut e, "solve_run", json!({}));

    let (res, _) = e.result("sms").expect("sms swept p=6 result");
    assert!(
        res.log.iter().any(|l| l.contains("static condensation: eliminated")),
        "missing static condensation log line: {:?}",
        res.log
    );
    assert!(
        res.log.iter().any(|l| l.contains("condensed factor_nnz=")),
        "missing condensed factor_nnz log line: {:?}",
        res.log
    );

    let freqs = sorted_mode_freqs(res);
    assert_eq!(freqs.len(), 6);
    let rel_err = max_rel_error(&freqs, &exact);
    assert!(rel_err < 1e-7, "sms swept p=6 rel_err {rel_err:.3e} >= 1e-7 ({freqs:?} vs {exact:?})");

    // Direct femcore comparison: CondensedShiftedSolver vs ShiftedFactorization on 2x2x2 p = 6 Hex elasticity.
    let md = build_hex_box(BOX_LX, BOX_LY, BOX_LZ, 2, 2, 2);
    let dm = HpDofMap::uniform(&md, HpSpace::H1, 6);
    let c_voigt = vec![isotropic_stiffness(BOX_E_PA, BOX_NU); md.n_cells()];
    let rho = vec![BOX_RHO; md.n_cells()];
    let (k, m) = assemble_h1_elastic_3d(&md, &dm, &c_voigt, &rho);
    let scalar_bd = dm.exterior_boundary_dofs(&md);
    assert!(!scalar_bd.is_empty(), "expected non-empty exterior boundary DOFs");
    let mut fixed = Vec::with_capacity(scalar_bd.len() * 3);
    for d in scalar_bd {
        fixed.push(3 * d);
        fixed.push(3 * d + 1);
        fixed.push(3 * d + 2);
    }
    let free = free_dofs(3 * dm.n_dofs, &fixed);
    let kff = k.submatrix(&free, &free);
    let mff = m.submatrix(&free, &free);
    let blocks = collect_cell_interior_blocks_from_free(&dm, 3, &free);

    let sigma = -1.0_f64;
    let mut cond = CondensedShiftedSolver::new(&kff, Some(&mff), blocks, Definiteness::PositiveDefinite)
        .expect("condensed Hex elasticity solver");
    let mut uncond = ShiftedFactorization::new(&kff, Some(&mff), Definiteness::PositiveDefinite)
        .expect("uncondensed Hex elasticity solver");

    let p_cond = eigs_sym_with_solver(&kff, &mff, sigma, 4, Symmetry::Hermitian, &EigOpts::default(), None, &mut cond)
        .expect("condensed Hex elasticity eigen solve");
    let p_uncond =
        eigs_sym_with_solver(&kff, &mff, sigma, 4, Symmetry::Hermitian, &EigOpts::default(), None, &mut uncond)
            .expect("uncondensed Hex elasticity eigen solve");

    assert!(cond.n_eliminated() > 0, "expected cell-interior H1 Hex DOFs eliminated");
    let cond_nnz = cond.stats().factor_nnz;
    let uncond_nnz = uncond.stats().factor_nnz;
    assert!(
        cond_nnz > 0 && cond_nnz < uncond_nnz,
        "expected condensed factor_nnz ({cond_nnz}) < uncondensed factor_nnz ({uncond_nnz})"
    );

    let mut ev_c = p_cond.values;
    let mut ev_u = p_uncond.values;
    ev_c.sort_by(f64::total_cmp);
    ev_u.sort_by(f64::total_cmp);
    let eig_rel = max_rel_error(&ev_c, &ev_u);
    assert!(eig_rel < 1e-11, "Hex p=6 elasticity condensed vs uncondensed rel diff {eig_rel:.3e} >= 1e-11");

    eprintln!(
        "phase6_1_sms_p6_swept: engine cells={}, rel_err={rel_err:.3e}, direct hex n_elim={}, factor_nnz {cond_nnz} < {uncond_nnz}, eig_rel={eig_rel:.3e}",
        mixed.n_cells(),
        cond.n_eliminated()
    );
}

#[test]
fn phase6_2_pmg_lobpcg_p4_microscale_constrained_and_free_matches_direct() {
    // Case A: Symmetry-constrained SPD (even symmetry on all 6 outer faces).
    let mut e_sym_amg = build_microscale_box_engine(4, 0.42e-6, 4, "amg_lobpcg", true);
    let mut e_sym_dir = build_microscale_box_engine(4, 0.42e-6, 4, "direct", true);
    call(&mut e_sym_amg, "mesh_build", json!({}));
    call(&mut e_sym_amg, "solve_run", json!({}));
    call(&mut e_sym_dir, "mesh_build", json!({}));
    call(&mut e_sym_dir, "solve_run", json!({}));

    let (res_sym_amg, _) = e_sym_amg.result("sms").expect("sym amg_lobpcg result");
    let (res_sym_dir, _) = e_sym_dir.result("sms").expect("sym direct result");
    assert_eq!(res_sym_amg.diagnostics.as_ref().expect("sym amg diagnostics").solver_kind, "lobpcg_pmg");
    assert!(
        res_sym_amg.log.iter().any(|l| l.contains("LOBPCG with p-multigrid + elastic AMG:")),
        "missing p-MG LOBPCG log line (case A): {:?}",
        res_sym_amg.log
    );
    assert!(
        !res_sym_amg.log.iter().any(|l| l.contains("used shift-invert factorisation instead")),
        "unexpected LU fallback (case A): {:?}",
        res_sym_amg.log
    );
    let f_sym_amg = sorted_mode_freqs(res_sym_amg);
    let f_sym_dir = sorted_mode_freqs(res_sym_dir);
    let rel_sym = max_rel_error(&f_sym_amg, &f_sym_dir);
    assert!(rel_sym < 1e-7, "case A p-MG vs direct rel_err {rel_sym:.3e} >= 1e-7 ({f_sym_amg:?} vs {f_sym_dir:?})");

    // Case B: Free-free with neg_sigma > 0.0 mass shift + 6 rigid-body modes.
    let mut e_free_amg = build_microscale_box_engine(4, 0.42e-6, 8, "amg_lobpcg", false);
    let mut e_free_dir = build_microscale_box_engine(4, 0.42e-6, 8, "direct", false);
    call(&mut e_free_amg, "mesh_build", json!({}));
    call(&mut e_free_amg, "solve_run", json!({}));
    call(&mut e_free_dir, "mesh_build", json!({}));
    call(&mut e_free_dir, "solve_run", json!({}));

    let (res_free_amg, _) = e_free_amg.result("sms").expect("free amg_lobpcg result");
    let (res_free_dir, _) = e_free_dir.result("sms").expect("free direct result");
    assert_eq!(res_free_amg.diagnostics.as_ref().expect("free amg diagnostics").solver_kind, "lobpcg_pmg");
    assert!(
        res_free_amg.log.iter().any(|l| l.contains("LOBPCG with p-multigrid + elastic AMG:")),
        "missing p-MG LOBPCG log line (case B): {:?}",
        res_free_amg.log
    );
    assert!(
        !res_free_amg.log.iter().any(|l| l.contains("used shift-invert factorisation instead")),
        "unexpected LU fallback (case B): {:?}",
        res_free_amg.log
    );
    let f_free_amg = sorted_mode_freqs(res_free_amg);
    let f_free_dir = sorted_mode_freqs(res_free_dir);
    assert_eq!(f_free_amg.len(), 8);
    assert_eq!(f_free_dir.len(), 8);
    // In f64 at ~2.34 GHz (omega^2 ~ 2.16e20), O(eps_mach) eigenvalue roundoff (~1e-14 * omega_1^2)
    // yields sqrt(lambda_rbm) / (2*pi) ~ O(10^2 Hz) (~1.3e-7 * f_1), so check relative to f_1.
    assert!(
        f_free_amg[..6].iter().all(|&f| f.abs() < 1e-6 * f_free_amg[6]),
        "expected 6 rigid-body modes << elastic mode ({:.3e} Hz), got {:?} (direct: {:?})",
        f_free_amg[6],
        &f_free_amg[..6],
        &f_free_dir[..6]
    );
    let rel_free = max_rel_error(&f_free_amg[6..8], &f_free_dir[6..8]);
    assert!(
        rel_free < 1e-7,
        "case B elastic modes p-MG vs direct rel_err {rel_free:.3e} >= 1e-7 ({:?} vs {:?})",
        &f_free_amg[6..8],
        &f_free_dir[6..8]
    );

    eprintln!(
        "phase6_2_pmg_lobpcg_p4: case_a rel_err={rel_sym:.3e}, case_b rbm_max={:.3e} Hz, elastic rel_err={rel_free:.3e}",
        f_free_amg[..6].iter().copied().fold(0.0_f64, |acc, f| acc.max(f.abs()))
    );
}

#[test]
fn phase6_2_estimate_allows_1m_p4_mechanics_pmg() {
    let mut p = Project::new("pmg_1m_gate", 3);
    let mut spec = ProblemSpec::new("sms", 4, "eigenfrequency");
    spec.study.params = json!({ "n_modes": 6, "f_search": 0.0, "solver": "auto" });
    p.physics.push(spec);

    let est = analytical_cold_start_estimate_for_cells(&p, &["sms".into()], 3, 31_000)
        .expect("cold-start estimate for 31k p=4 tet cells");
    assert!(!est.is_direct_lu, "expected iterative p-MG path, got direct LU: {est:?}");
    assert!(est.dofs >= 1_000_000, "expected >= 1M DOFs, got {}", est.dofs);
    assert!(
        est.solver_path.contains("p-MG + LOBPCG"),
        "expected solver_path to mention 'p-MG + LOBPCG', got '{}'",
        est.solver_path
    );
    assert!(
        est.typical_bytes < 16_u64 * 1024 * 1024 * 1024,
        "expected typical_bytes < 16 GiB, got {}",
        est.typical_bytes
    );

    let prog = Progress::new();
    let probe: nyx_engine::estimate::MemoryProbe = std::sync::Arc::new(|| Some((16_u64 << 30, 14_u64 << 30)));
    admit_cold_start(&est, false, &probe, &prog, None)
        .expect("1M-DOF p=4 mechanics p-MG should be admitted on 16 GiB host");

    p.physics[0].study.params = json!({ "n_modes": 6, "f_search": 3.0e9, "solver": "auto" });
    let est_shifted =
        analytical_cold_start_estimate_for_cells(&p, &["sms".into()], 3, 31_000).expect("shifted cold-start estimate");
    assert!(est_shifted.is_direct_lu, "expected f_search > 0 to stay on direct LU: {est_shifted:?}");

    eprintln!(
        "phase6_2_estimate: dofs={}, solver_path='{}', typical_bytes={}, conservative_bytes={}",
        est.dofs, est.solver_path, est.typical_bytes, est.conservative_bytes
    );
}
