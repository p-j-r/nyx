// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Fixed-frequency 3D Floquet-Bloch waveguide and periodic grating eigenmodes (`Study::Bloch`) on tetrahedral Nedelec
//! elements (`Ned3`), with optional transverse perfectly matched layers (`x`/`z` PML), transverse Floquet periodicity,
//! midplane `symmetry`, magnetic walls (`pmc`), and dispersive single-solve Poynting group index `n_g`.
//!
//! Writing the physical electric field as `E(x, y, z) = e_tilde(x, y, z) exp(-j k_y y)` with `e_tilde` periodic along `+y`
//! over the unit-cell pitch `Lambda` (`phase = 0` on the `y`-periodic pair) and testing against `N_a exp(+j k_y y)` yields
//! the dimensionless complex quadratic eigenproblem `(A0 + nu A1 + nu^2 A2) u = 0` in the Bloch index `nu = k_y / k_0 = n_B`,
//! solved directly near `sigma = n_target + (m - 1) * (lambda_0 / Lambda)` via `eigs_quadratic_complex`.

use crate::cavity::{
    assemble_static_multi, basis3_keyed, compute_3d_mode_metrics, compute_3d_mode_metrics_mixed, ned_relations,
    vertex_keys, Ned3, C3, CURVED_QUAD_DEGREE,
};
use crate::ibc::{assemble_ibc_and_jj_3d, MU0};
use crate::mixed_ops::{
    add_bloch_point_c3, assemble_bloch_matrices_mixed_ref, assemble_ibc_and_jj_3d_mixed, match_vertices_mixed,
    mixed_output_space, sample_mixed_cell_nodes, symmetry_facet_flags_mixed, vertex_keys_mixed, EmPmlTable,
    MixedCellMaterials,
};
use crate::modes::C0;
use crate::problem::{symmetry_facet_flags, Problem, Study};
use femcore::edge_mixed::{eval_cell_basis_3d, ned_mixed_periodic_relations, NedEvalScratch, NedMixed};
use femcore::fem::{geometry, quad_rule, quad_rule_collapsed, shape, CurvedTet};
use femcore::fem_mixed::{lagrange_nloc, IsoparametricCell};
use femcore::fields::{local_bary, node_average, node_average_mixed, CellFields};
use femcore::linalg::csr::{c, CCsr, C};
use femcore::linalg::driver::eigs_quadratic_complex;
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::props::{CellProp, CellRef, PmlCoord, PmlDir};
use nyx_physics::{Discretisation, Field, Mesh, Scalar, Solution, SolveResult};
use std::f64::consts::PI;
use std::time::Instant;

fn lap(t: &mut Instant, what: &str) {
    femcore::progress::lap(what, t.elapsed().as_secs_f64());
    *t = Instant::now();
}

/// Emits P6-1 extended Bloch scalars (`alpha_db_per_um`, `Q_rad`, `coupling_angle_deg`) identically for simplex & mixed solves.
#[allow(clippy::too_many_arguments)]
pub(crate) fn push_bloch_extra_scalars(
    scalars: &mut Vec<(String, Scalar)>,
    mode_scalars: &mut Vec<nyx_physics::ModeScalarMeta>,
    mode_index: usize,
    mode_num: usize,
    freq_hz: f64,
    period_y: f64,
    n_b: C,
    k_y: C,
    alpha_db_cm: f64,
    vg: f64,
) {
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        mode_index,
        "alpha_db_per_um",
        "dB/um",
        format!("alpha_db_per_um {mode_num} (dB/um)"),
        Scalar::Num(alpha_db_cm * 1e-4),
    );
    if k_y.im.abs() > 1e-12 * k_y.re.abs().max(1e-30) && n_b.re.abs() > 1e-12 {
        let q_rad = if vg.abs() > 1e-9 * C0 {
            let n_g = C0 / vg;
            if n_g.is_finite() && n_g > 0.0 {
                0.5 * (k_y.re.abs() / k_y.im.abs()) * (n_g / n_b.re.abs())
            } else {
                0.5 * n_b.re.abs() / n_b.im.abs()
            }
        } else {
            0.5 * n_b.re.abs() / n_b.im.abs()
        };
        nyx_physics::push_mode_scalar(
            scalars,
            mode_scalars,
            mode_index,
            "Q_rad",
            "",
            format!("Q_rad {mode_num}"),
            Scalar::Num(q_rad),
        );
    }
    if freq_hz > 0.0 && period_y > 0.0 {
        let lam0 = C0 / freq_hz;
        let sin_theta = n_b.re - lam0 / period_y;
        if sin_theta.abs() <= 1.0 && sin_theta.is_finite() {
            nyx_physics::push_mode_scalar(
                scalars,
                mode_scalars,
                mode_index,
                "coupling_angle_deg",
                "deg",
                format!("coupling_angle_deg {mode_num} (deg)"),
                Scalar::Num(sin_theta.asin().to_degrees()),
            );
        }
    }
}

/// Conversion factor `20 / (100 * ln 10)` turning `-Im(k_y)` (`1/m` amplitude decay) into power attenuation in `dB/cm`.
pub(crate) const ALPHA_DB_PER_CM_FROM_NEG_IM_KY: f64 = 0.086_858_896_380_650_36;

/// Stage 1 of the 3D fixed-frequency Bloch kernel: Nedelec numbering, reduced quadratic pencil `(A0, A1, A2)` in `nu = k_y / k_0`,
/// unit-cell pitch `period_y`, reference origin `y_min`, and unstretched material data for Poynting `v_g`/`n_g` and energy shares.
pub struct BlochAssembly {
    pub order: usize,
    pub n: usize,
    pub nred: usize,
    pub ned: Ned3,
    pub red: femcore::periodic::Reduction,
    pub a0_red: CCsr,
    pub a1_red: CCsr,
    pub a2_red: CCsr,
    pub freq: f64,
    pub k0: f64,
    pub lambda0: f64,
    pub period_y: f64,
    pub y_min: f64,
    pub n_target: f64,
    pub brillouin_zone: i64,
    pub sigma: f64,
    pub n_modes: usize,
    pub mu_inv: CellProp<C3>,
    pub pml_cells: Vec<bool>,
    pub eps_phys_re: CellProp<[[f64; 3]; 3]>,
    pub d_omega_eps: CellProp<[[f64; 3]; 3]>,
    pub mur_phys: CellProp<f64>,
    pub is_non_symmetric: bool,
}

/// Stage 2 output: converged complex Bloch indices `(n_B, vec_index)` sorted by distance to `sigma`.
pub struct BlochSolve {
    pub modes: Vec<(C, usize)>,
    pub vectors: Vec<Vec<C>>,
    pub residuals: Vec<f64>,
    pub restarts: usize,
    pub matvecs: usize,
    pub dim: usize,
    pub converged: bool,
}

/// Solves a 3D `Study::Bloch` problem through its three stages (`assemble_bloch`, `solve_bloch_eigen`, `bloch_fields_cells`).
pub fn solve_bloch(mesh: &Discretisation, problem: &Problem) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    let prob_eff;
    let problem = if problem.materials.has_conductive_loss() {
        prob_eff = problem.with_conductive_loss_at(problem.study.reference_freq());
        &prob_eff
    } else {
        problem
    };
    let asm = assemble_bloch(mesh, problem)?;
    let solved = solve_bloch_eigen(&asm)?;
    let mut r = bloch_fields_cells(mesh, problem, &asm, &solved)?;
    r.seconds = t0.elapsed().as_secs_f64();
    Ok(r)
}

/// Assembles `(A0, A1, A2)` over all full Nedelec DOFs on straight and curved tetrahedra with quadrature-point PML pullback.
fn assemble_bloch_matrices(
    mesh: &Discretisation,
    ned: &Ned3,
    k0: f64,
    eps: CellRef<'_, C3>,
    mu_inv: CellRef<'_, C3>,
    pml: Option<&EmPmlTable>,
) -> (CCsr, CCsr, CCsr) {
    let geo = geometry(mesh);
    let quad = quad_rule(3, 4);
    let curved_cell: Vec<bool> = (0..mesh.n_cells()).map(|ci| mesh.cell_is_curved(ci)).collect();
    let cquad = quad_rule_collapsed(CURVED_QUAD_DEGREE);
    let cshape2: Vec<(Vec<f64>, Vec<f64>)> = cquad.lam.iter().map(|l| shape(&[l[0], l[1], l[2], l[3]], 2)).collect();
    let nb = ned.nb();
    let n = ned.n_dofs();
    let nc = mesh.n_cells();
    let inv_k0 = 1.0 / k0;
    let inv_k0_2 = inv_k0 * inv_k0;
    let [a0, a1, a2] = assemble_static_multi::<3, _, _, _, _, _>(
        n,
        nc,
        nb,
        |ci| ned.cell_dofs(ci),
        |_| true,
        || (Vec::new(), Vec::new()),
        |ci, mats, (w, cu)| {
            let gid = ned.key_pairs(mesh, ci);
            let mut gs = [[0.0; 3]; 4];
            for b in 0..4 {
                for k in 0..3 {
                    gs[b][k] = geo.g[ci * 12 + b * 3 + k];
                }
            }
            let is_pml = pml.is_some_and(|p| p.is_pml(ci));
            let eps_c = *eps.get_cell(&mesh.cell_labels, ci);
            let mui_c = *mu_inv.get_cell(&mesh.cell_labels, ci);
            let [ke0, ke1, ke2] = mats;
            if curved_cell[ci] {
                let nodes10 = mesh.cell_geometry_nodes(ci);
                let ct = CurvedTet::new(nodes10);
                for q in 0..cquad.w.len() {
                    let lam = [cquad.lam[q][0], cquad.lam[q][1], cquad.lam[q][2], cquad.lam[q][3]];
                    let (gq, det) = ct.jacobian(&lam);
                    basis3_keyed(ned.order, &lam, &gq, &gid, w, cu);
                    let wq = cquad.w[q] * det.abs() / 6.0;
                    let (ep, mui) = if let Some(p) = pml.filter(|_| is_pml) {
                        let nv10 = &cshape2[q].0;
                        let mut xq = [0.0; 3];
                        for a in 0..10 {
                            for k in 0..3 {
                                xq[k] += nv10[a] * nodes10[a][k];
                            }
                        }
                        p.eval_3d(ci, eps_c, mui_c, xq)
                    } else {
                        (eps_c, mui_c)
                    };
                    add_bloch_point_c3(0, nb, ke0, w, cu, wq, inv_k0, inv_k0_2, &ep, &mui);
                    add_bloch_point_c3(1, nb, ke1, w, cu, wq, inv_k0, inv_k0_2, &ep, &mui);
                    add_bloch_point_c3(2, nb, ke2, w, cu, wq, inv_k0, inv_k0_2, &ep, &mui);
                }
            } else if let Some(p) = pml.filter(|_| is_pml) {
                let vs = mesh.cell(ci);
                let pts = [
                    mesh.point(vs[0] as usize),
                    mesh.point(vs[1] as usize),
                    mesh.point(vs[2] as usize),
                    mesh.point(vs[3] as usize),
                ];
                for q in 0..cquad.w.len() {
                    let lam = [cquad.lam[q][0], cquad.lam[q][1], cquad.lam[q][2], cquad.lam[q][3]];
                    basis3_keyed(ned.order, &lam, &gs, &gid, w, cu);
                    let wq = cquad.w[q] * geo.vol[ci];
                    let mut xq = [0.0; 3];
                    for b in 0..4 {
                        for k in 0..3 {
                            xq[k] += lam[b] * pts[b][k];
                        }
                    }
                    let (ep, mui) = p.eval_3d(ci, eps_c, mui_c, xq);
                    add_bloch_point_c3(0, nb, ke0, w, cu, wq, inv_k0, inv_k0_2, &ep, &mui);
                    add_bloch_point_c3(1, nb, ke1, w, cu, wq, inv_k0, inv_k0_2, &ep, &mui);
                    add_bloch_point_c3(2, nb, ke2, w, cu, wq, inv_k0, inv_k0_2, &ep, &mui);
                }
            } else {
                for q in 0..quad.w.len() {
                    let lam = [quad.lam[q][0], quad.lam[q][1], quad.lam[q][2], quad.lam[q][3]];
                    basis3_keyed(ned.order, &lam, &gs, &gid, w, cu);
                    let wq = quad.w[q] * geo.vol[ci];
                    add_bloch_point_c3(0, nb, ke0, w, cu, wq, inv_k0, inv_k0_2, &eps_c, &mui_c);
                    add_bloch_point_c3(1, nb, ke1, w, cu, wq, inv_k0, inv_k0_2, &eps_c, &mui_c);
                    add_bloch_point_c3(2, nb, ke2, w, cu, wq, inv_k0, inv_k0_2, &eps_c, &mui_c);
                }
            }
        },
    );
    (a0, a1, a2)
}

/// Stage 1: validates `y`-periodicity and transverse PMLs, assembles `(A0, A1, A2)` on `Ned3`, and reduces them via `P^H (.) P`
/// with `phase = 0` forced on the `y`-periodic pair (periodic envelope `e_tilde`) and user `phase` preserved on transverse pairs.
pub fn assemble_bloch(mesh: &Discretisation, problem: &Problem) -> Result<BlochAssembly, String> {
    if mesh.dim != 3 {
        return Err("the bloch study of EM waves needs a 3D mesh".into());
    }
    let Study::Bloch { freq, n_target, n_modes, brillouin_zone } = problem.study.clone() else {
        return Err("assemble_bloch requires a Bloch study".into());
    };
    if !(freq > 0.0 && freq.is_finite()) {
        return Err("bloch frequency must be positive and finite".into());
    }
    if n_modes < 1 {
        return Err("at least one mode is needed".into());
    }
    if let Some((dom, _)) = problem.materials.pml.iter().find(|(_, p)| {
        p.y != PmlDir::Off || matches!(p.coord, PmlCoord::Spherical { thickness, .. } if thickness > 0.0)
    }) {
        return Err(format!(
            "the bloch study is periodic along y and cannot use a y-absorbing PML (domain {dom}); use x or z (or a cylindrical radial shell around y) for transverse radiation"
        ));
    }

    let mut matches = Vec::with_capacity(problem.periodic.len());
    let mut is_y_pair = Vec::with_capacity(problem.periodic.len());
    let mut period_y: Option<f64> = None;
    for p in &problem.periodic {
        let mt = femcore::periodic::match_vertices(mesh, p)?;
        let sn = (mt.shift[0] * mt.shift[0] + mt.shift[1] * mt.shift[1] + mt.shift[2] * mt.shift[2]).sqrt();
        if sn <= 0.0 {
            return Err("periodic pair has zero translation vector".into());
        }
        if mt.shift[1].abs() > 0.99 * sn {
            let ly = mt.shift[1].abs();
            if let Some(prev) = period_y {
                if (ly - prev).abs() > 1e-6 * prev.max(1e-30) {
                    return Err(format!("conflicting y-periodic pitches in bloch study ({prev:.6e} m vs {ly:.6e} m)"));
                }
            } else {
                period_y = Some(ly);
            }
            is_y_pair.push(true);
        } else {
            if mt.shift[1].abs() > 1e-6 * sn {
                return Err(
                    "transverse periodic pairs in the bloch study must have zero translation along the y propagation axis"
                        .into(),
                );
            }
            is_y_pair.push(false);
        }
        matches.push(mt);
    }
    let period_y = period_y.ok_or_else(|| {
        "the bloch study requires a periodic boundary condition along the y propagation axis".to_string()
    })?;

    let order = if problem.order == 1 { 1 } else { 2 };
    let prob_eff;
    let problem = if problem.materials.has_conductive_loss() {
        prob_eff = problem.with_conductive_loss_at(freq);
        &prob_eff
    } else {
        problem
    };
    let mats = MixedCellMaterials::from_simplex_3d(mesh, problem)?;
    let mut is_non_symmetric = mats.is_non_symmetric;
    let pml_table = EmPmlTable::from_simplex(mesh, &problem.materials, freq, true, false);
    let pml_cells = pml_table.pml_cells_mask();

    let mut tl = Instant::now();
    let vkey = vertex_keys(mesh, &matches);
    let ned = Ned3::new(mesh, order, vkey);
    let n = ned.n_dofs();
    let k0 = 2.0 * PI * freq / C0;
    let lambda0 = C0 / freq;
    let (mut a0_full, a1_full, a2_full) = assemble_bloch_matrices(
        mesh,
        &ned,
        k0,
        mats.eps_0.as_ref(),
        mats.mu_inv_0.as_ref(),
        pml_table.has_any().then_some(&pml_table),
    );
    lap(&mut tl, "bloch3d: numbering and assembly");

    let has_sheets = !problem.pec.is_empty() || !problem.surface_impedance.is_empty() || !problem.sheet_2d.is_empty();
    let ibc_jj = if has_sheets {
        let mut ij = assemble_ibc_and_jj_3d(mesh, &ned, &problem.pec, &problem.surface_impedance, &[], freq)?;
        if !problem.sheet_2d.is_empty() {
            let has_non_sym_sheets = crate::ibc::assemble_sheet2d_3d_with_temp(
                mesh,
                &ned,
                &problem.pec,
                &problem.sheet_2d,
                problem.imported_potential.as_deref(),
                problem.sheet2d_temperature(),
                problem.cell_temperatures.as_deref(),
                freq,
                &mut ij,
            )?;
            is_non_symmetric |= has_non_sym_sheets;
        }
        Some(ij)
    } else {
        None
    };
    if let Some(ref ij) = ibc_jj {
        if ij.kc_ibc_full.nnz() > 0 {
            a0_full = a0_full.add_scaled(&ij.kc_ibc_full, c(1.0 / (k0 * k0), 0.0));
        }
    }

    let exterior = mesh.exterior_facets();
    let periodic_labels: Vec<i32> =
        problem.periodic.iter().flat_map(|p| p.source.iter().chain(p.dest.iter()).copied()).collect();
    let ibc_labels: Vec<i32> = problem
        .surface_impedance
        .iter()
        .flat_map(|b| b.labels.iter().copied())
        .chain(problem.sheet_2d.iter().flat_map(|b| b.labels.iter().copied()))
        .collect();
    let (sym_pec_facets, sym_pmc_facets) = symmetry_facet_flags(mesh, problem.symmetry)?;

    let mut fixed_set = std::collections::BTreeSet::new();
    for f in 0..mesh.n_facets() {
        let label = mesh.facet_labels[f];
        let is_ext_pec = exterior[f]
            && !periodic_labels.contains(&label)
            && (sym_pec_facets[f]
                || (!problem.pmc.contains(&label) && !sym_pmc_facets[f] && !ibc_labels.contains(&label)));
        if is_ext_pec {
            let fv = mesh.facet(f);
            for d in ned.boundary_dofs(mesh, [fv[0], fv[1], fv[2]]) {
                fixed_set.insert(d);
            }
        }
    }
    if let Some(ref ij) = ibc_jj {
        for &fv in &ij.pec_tris {
            for d in ned.boundary_dofs(mesh, fv) {
                fixed_set.insert(d);
            }
        }
    }
    let fixed: Vec<usize> = fixed_set.into_iter().collect();

    let mut relations = vec![];
    for ((p, mt), &y_axis) in problem.periodic.iter().zip(&matches).zip(&is_y_pair) {
        let phase_eff = if y_axis { 0.0 } else { p.phase };
        relations.extend(ned_relations(mesh, &ned, mt, phase_eff)?);
    }
    let red = femcore::periodic::Reduction::build(n, &relations, &fixed);
    let pmat = red.prolong();
    let nred = red.n_reduced();
    if nred == 0 || n_modes >= 2 * nred {
        return Err("number of modes exceeds the reduced Bloch degree-of-freedom count".into());
    }

    let a0_red = femcore::periodic::congruence(&pmat, &a0_full);
    let a1_red = femcore::periodic::congruence(&pmat, &a1_full);
    let a2_red = femcore::periodic::congruence(&pmat, &a2_full);
    lap(&mut tl, "bloch3d: periodic congruence reduction");

    let (lo, _hi) = mesh.bbox();
    let y_min = lo[1];
    let sigma = n_target + (brillouin_zone - 1) as f64 * (lambda0 / period_y);

    Ok(BlochAssembly {
        order,
        n,
        nred,
        ned,
        red,
        a0_red,
        a1_red,
        a2_red,
        freq,
        k0,
        lambda0,
        period_y,
        y_min,
        n_target,
        brillouin_zone,
        sigma,
        n_modes,
        mu_inv: mats.mu_inv_0,
        pml_cells,
        eps_phys_re: mats.eps_phys_re,
        d_omega_eps: mats.d_omega_eps,
        mur_phys: mats.mur_phys,
        is_non_symmetric,
    })
}

/// Stage 2: solves `(A0 + nu A1 + nu^2 A2) u = 0` near `sigma`, filters true QEP relative residuals `< 1e-5`,
/// and sorts converged Bloch modes nearest `sigma`.
pub fn solve_bloch_eigen(asm: &BlochAssembly) -> Result<BlochSolve, String> {
    let mut tl = Instant::now();
    let sigma_c = c(asm.sigma, 0.0);
    let pairs = eigs_quadratic_complex(&asm.a0_red, &asm.a1_red, &asm.a2_red, sigma_c, asm.n_modes, 1e-9)?;
    lap(&mut tl, "bloch3d: quadratic eigenvalue iteration");

    let mut modes: Vec<(C, usize)> = Vec::new();
    for (i, &nu) in pairs.values.iter().enumerate() {
        if pairs.residuals.get(i).is_some_and(|&r| r >= 1e-5) {
            continue;
        }
        modes.push((nu, i));
    }
    modes.sort_by(|a, b| (a.0 - sigma_c).norm().total_cmp(&(b.0 - sigma_c).norm()));
    Ok(BlochSolve {
        modes,
        vectors: pairs.vectors,
        residuals: pairs.residuals,
        restarts: pairs.restarts,
        matvecs: pairs.matvecs,
        dim: pairs.dim,
        converged: pairs.converged,
    })
}

/// Stage 3: reconstructs physical `E = e_tilde exp(-j k_y (y - y_min))` and
/// `H = (j / (omega mu_0)) mu_r^-1 (curl e_tilde - j k_y y_hat x e_tilde) exp(-j k_y (y - y_min))`
/// at all 10 P2 nodes per tetrahedron, builds plot & cell fields, and computes `v_g`, `n_g`, attenuation `alpha`,
/// energy shares, and `FieldFrame`.
pub fn bloch_fields_cells(
    mesh: &Discretisation,
    problem: &Problem,
    asm: &BlochAssembly,
    solved: &BlochSolve,
) -> Result<SolveResult, String> {
    if solved.modes.is_empty() {
        return Err("no Bloch modes converged near the target index".into());
    }
    let geo = geometry(mesh);
    let lamn = local_bary(3, 2);
    let nloc = lamn.len();
    let nc = mesh.n_cells();
    let nb = asm.ned.nb();
    let omega = (2.0 * PI * asm.freq).max(1e-300);

    let mut solutions = Vec::with_capacity(solved.modes.len());
    let mut scalars = Vec::new();
    let mut mode_scalars = Vec::new();
    let so = (asm.order != 2).then_some(2);

    for (j, &(n_b, vec_idx)) in solved.modes.iter().enumerate() {
        let x = asm.red.expand(&solved.vectors[vec_idx]);
        let k_y = n_b * asm.k0;
        let j_ky = c(0.0, 1.0) * k_y;

        let mut e_phys = vec![[c(0.0, 0.0); 3]; nc * nloc];
        let mut curl_k_phys = vec![[c(0.0, 0.0); 3]; nc * nloc];
        let (mut w, mut cu) = (Vec::new(), Vec::new());
        let mut gs = [[0.0; 3]; 4];

        for ci in 0..nc {
            let gid = asm.ned.key_pairs(mesh, ci);
            let v_cell = mesh.cell(ci);
            for b in 0..4 {
                for kk in 0..3 {
                    gs[b][kk] = geo.g[ci * 12 + b * 3 + kk];
                }
            }
            let curved = mesh.cell_is_curved(ci).then(|| CurvedTet::new(mesh.cell_geometry_nodes(ci)));
            for (a, l) in lamn.iter().enumerate() {
                let lam = [l[0], l[1], l[2], l[3]];
                let y_node = match &curved {
                    Some(ct) => {
                        let (gq, _) = ct.jacobian(&lam);
                        basis3_keyed(asm.order, &lam, &gq, &gid, &mut w, &mut cu);
                        ct.position(&lam)[1]
                    }
                    None => {
                        basis3_keyed(asm.order, &lam, &gs, &gid, &mut w, &mut cu);
                        (0..4).map(|b| lam[b] * mesh.point(v_cell[b] as usize)[1]).sum()
                    }
                };
                let mut val = [c(0.0, 0.0); 3];
                let mut cval = [c(0.0, 0.0); 3];
                let cdofs = asm.ned.cell_dofs(ci);
                for s in 0..nb {
                    let coef = x[cdofs[s] as usize];
                    for kk in 0..3 {
                        val[kk] += coef * w[s][kk];
                        cval[kk] += coef * cu[s][kk];
                    }
                }
                let dy = y_node - asm.y_min;
                let phase_y = (-j_ky * dy).exp();
                let idx = ci * nloc + a;
                e_phys[idx] = [val[0] * phase_y, val[1] * phase_y, val[2] * phase_y];
                curl_k_phys[idx] =
                    [(cval[0] - j_ky * val[2]) * phase_y, cval[1] * phase_y, (cval[2] + j_ky * val[0]) * phase_y];
            }
        }

        // Require a clear margin (> 1e-7 rel) before replacing `big` so symmetric twin maxima in
        // periodic unit cells deterministically select the first node across x86_64 and arm64.
        let big = e_phys.iter().flat_map(|v| v.iter()).cloned().fold(c(0.0, 0.0), |m, z| {
            if z.norm() > m.norm() * (1.0 + 1e-7) {
                z
            } else {
                m
            }
        });
        let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
        let mag: Vec<f64> =
            e_phys.iter().map(|v| (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt()).collect();
        let mag_xz: Vec<f64> = e_phys.iter().map(|v| (v[0].norm_sqr() + v[2].norm_sqr()).sqrt()).collect();
        let mag_y: Vec<f64> = e_phys.iter().map(|v| v[1].norm()).collect();
        let s = 1.0 / mag.iter().cloned().fold(0.0, f64::max).max(1e-300);
        let avg = |vals: Vec<f64>| node_average(mesh, &vals.iter().map(|v| v * s).collect::<Vec<f64>>(), 1, 2);

        let mut fields = vec![
            Field::scalar("|E|", "a.u.", avg(mag)),
            Field::scalar("|Exz|", "a.u.", avg(mag_xz)),
            Field::scalar("|Ey|", "a.u.", avg(mag_y)),
            Field::scalar("Re Ex", "a.u.", avg(e_phys.iter().map(|v| (v[0] * rot).re).collect())),
            Field::scalar("Re Ey", "a.u.", avg(e_phys.iter().map(|v| (v[1] * rot).re).collect())),
            Field::scalar("Re Ez", "a.u.", avg(e_phys.iter().map(|v| (v[2] * rot).re).collect())),
        ];
        if let Some(o) = so {
            for f in &mut fields {
                f.sample_order = Some(o);
            }
        }

        let e_scale = rot * s;
        let mut cells = CellFields::new(mesh, 2);
        for (k, name) in ["Ex", "Ey", "Ez"].iter().enumerate() {
            let z: Vec<C> = e_phys.iter().map(|v| v[k] * e_scale).collect();
            cells.push_complex(*name, "a.u.", z.iter().map(|v| v.re).collect(), z.iter().map(|v| v.im).collect());
        }

        let h_prefactor = c(0.0, 1.0 / (omega * MU0)) * e_scale;
        let mut h_phys = vec![[c(0.0, 0.0); 3]; nc * nloc];
        for ci in 0..nc {
            let mui = c(1.0 / *asm.mur_phys.get_cell(&mesh.cell_labels, ci), 0.0);
            for a in 0..nloc {
                let idx = ci * nloc + a;
                let ck = curl_k_phys[idx];
                h_phys[idx] = if asm.is_non_symmetric {
                    let mck = crate::mixed_ops::c3_mul_vec(asm.mu_inv.get_cell(&mesh.cell_labels, ci), ck);
                    [mck[0] * h_prefactor, mck[1] * h_prefactor, mck[2] * h_prefactor]
                } else {
                    [ck[0] * mui * h_prefactor, ck[1] * mui * h_prefactor, ck[2] * mui * h_prefactor]
                };
            }
        }
        for (k, name) in ["Hx", "Hy", "Hz"].iter().enumerate() {
            let z: Vec<C> = h_phys.iter().map(|v| v[k]).collect();
            cells.push_complex(*name, "A/m", z.iter().map(|v| v.re).collect(), z.iter().map(|v| v.im).collect());
        }
        let h_mag: Vec<f64> =
            h_phys.iter().map(|v| (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt()).collect();
        let h_avg = |vals: Vec<f64>| node_average(mesh, &vals, 1, 2);
        let mut h_fields = vec![
            Field::scalar("|H|", "A/m", h_avg(h_mag)),
            Field::scalar("Re Hx", "A/m", h_avg(h_phys.iter().map(|v| v[0].re).collect())),
            Field::scalar("Re Hy", "A/m", h_avg(h_phys.iter().map(|v| v[1].re).collect())),
            Field::scalar("Re Hz", "A/m", h_avg(h_phys.iter().map(|v| v[2].re).collect())),
        ];
        if let Some(o) = so {
            for f in &mut h_fields {
                f.sample_order = Some(o);
            }
        }
        fields.extend(h_fields);

        let m_metrics = compute_3d_mode_metrics(
            mesh,
            &asm.ned,
            &geo,
            &x,
            k_y,
            omega,
            &asm.pml_cells,
            asm.eps_phys_re.as_ref(),
            asm.d_omega_eps.as_ref(),
            asm.mur_phys.as_ref(),
            true,
        );

        let mode_num = j + 1;
        let lossy = n_b.im.abs() > 1e-12 * n_b.re.abs().max(1.0);
        let label = if lossy {
            format!("mode {mode_num}: n_B = {:.6} {:+.3e}i", n_b.re, n_b.im)
        } else {
            format!("mode {mode_num}: n_B = {:.6}", n_b.re)
        };
        solutions.push(Solution {
            label,
            fields,
            cell_fields: nyx_physics::cell_fields_of_with_order(&cells, so),
            value: Some(n_b.re),
            eigenvalue: Some([n_b.re, n_b.im]),
        });

        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "n_B re",
            "",
            format!("n_B re {mode_num}"),
            Scalar::Num(n_b.re),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "n_B im",
            "",
            format!("n_B im {mode_num}"),
            Scalar::Num(n_b.im),
        );
        if lossy {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "n_B",
                "",
                format!("n_B {mode_num}"),
                Scalar::Text(format!("{:.8} {:+.4e}i", n_b.re, n_b.im)),
            );
        } else {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "n_B",
                "",
                format!("n_B {mode_num}"),
                Scalar::Num(n_b.re),
            );
        }
        let alpha_db_cm = ALPHA_DB_PER_CM_FROM_NEG_IM_KY * (-k_y.im);
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "alpha",
            "dB/cm",
            format!("alpha {mode_num} (dB/cm)"),
            Scalar::Num(alpha_db_cm),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "k_y re",
            "rad/m",
            format!("k_y re {mode_num} (rad/m)"),
            Scalar::Num(k_y.re),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "k_y im",
            "rad/m",
            format!("k_y im {mode_num} (rad/m)"),
            Scalar::Num(k_y.im),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "phase",
            "rad",
            format!("phase {mode_num} (rad)"),
            Scalar::Num(k_y.re * asm.period_y),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "v_g",
            "m/s",
            format!("v_g {mode_num} (m/s)"),
            Scalar::Num(m_metrics.vg),
        );
        if m_metrics.vg.abs() > 1e-9 * C0 {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "n_g",
                "",
                format!("n_g {mode_num}"),
                Scalar::Num(C0 / m_metrics.vg),
            );
        }
        push_bloch_extra_scalars(
            &mut scalars,
            &mut mode_scalars,
            j,
            mode_num,
            asm.freq,
            asm.period_y,
            n_b,
            k_y,
            alpha_db_cm,
            m_metrics.vg,
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "Ex share",
            "",
            format!("Ex share {mode_num}"),
            Scalar::Num(m_metrics.comp_shares[0]),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "Ey share",
            "",
            format!("Ey share {mode_num}"),
            Scalar::Num(m_metrics.comp_shares[1]),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "Ez share",
            "",
            format!("Ez share {mode_num}"),
            Scalar::Num(m_metrics.comp_shares[2]),
        );
        for &(dom_label, share) in &m_metrics.domain_shares {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "share in domain",
                "",
                format!("share in domain {dom_label} {mode_num}"),
                Scalar::Num(share),
            );
        }
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "layer fraction",
            "",
            format!("layer fraction {mode_num}"),
            Scalar::Num(m_metrics.layer_fraction),
        );
    }

    scalars.push(
        nyx_physics::FieldFrame {
            lateral: 0,
            normal: 2,
            propagation: 1,
            left_handed: true,
            outside: crate::optical::absorbing_domains(problem),
        }
        .scalar(),
    );

    let log = vec![
        format!(
            "3D Bloch Nedelec order {}, {} dofs ({} after constraints), f = {:.4e} Hz, pitch = {:.4e} m, shift n_B = {:.6} (BZ {}), Krylov dim {}{}",
            asm.order,
            asm.n,
            asm.nred,
            asm.freq,
            asm.period_y,
            asm.sigma,
            asm.brillouin_zone,
            solved.dim,
            if solved.converged { "" } else { " (not every pair converged; those are omitted)" }
        ),
        "polarization axes: lateral x, normal z, propagation y".into(),
    ];

    let mode_residuals: Vec<f64> =
        solved.modes.iter().map(|&(_, idx)| solved.residuals.get(idx).copied().unwrap_or(0.0)).collect();
    let mut diag = crate::diag::EmsDiag::new("shift_invert_qep");
    diag.record_mode_residuals("shift_invert_qep", mode_residuals, solved.converged, Some(solved.restarts));
    let (diagnostics, error_budget) = diag.finish();

    Ok(SolveResult {
        physics: "ems".into(),
        study: "bloch".into(),
        order: asm.order as u8,
        dim: 3,
        solutions,
        scalars,
        mode_scalars,
        log,
        dofs: asm.n,
        seconds: 0.0,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    })
}

// ------------------------------------------------------------------ Native 3D MixedDiscretisation (`Tet + Prism + Hex`) Bloch solver

/// Solves a 3D `Study::Bloch` problem natively on `Tet + Prism + Hex` (`MixedDiscretisation`).
pub fn solve_bloch_mixed(_mesh: &Mesh, mixed: &MixedDiscretisation, problem: &Problem) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    let prob_eff;
    let problem = if problem.materials.has_conductive_loss() {
        prob_eff = problem.with_conductive_loss_at(problem.study.reference_freq());
        &prob_eff
    } else {
        problem
    };
    let (asm, ned_mixed) = assemble_bloch_mixed(mixed, problem)?;
    let solved = solve_bloch_eigen(&asm)?;
    let mut r = bloch_fields_cells_mixed(mixed, &ned_mixed, problem, &asm, &solved)?;
    r.seconds = t0.elapsed().as_secs_f64();
    Ok(r)
}

pub fn assemble_bloch_mixed(
    mesh: &MixedDiscretisation,
    problem: &Problem,
) -> Result<(BlochAssembly, NedMixed), String> {
    if mesh.dim != 3 {
        return Err("the bloch study of EM waves needs a 3D mesh".into());
    }
    let Study::Bloch { freq, n_target, n_modes, brillouin_zone } = problem.study.clone() else {
        return Err("assemble_bloch_mixed requires a Bloch study".into());
    };
    if !(freq > 0.0 && freq.is_finite()) {
        return Err("bloch frequency must be positive and finite".into());
    }
    if n_modes < 1 {
        return Err("at least one mode is needed".into());
    }
    if let Some((dom, _)) = problem.materials.pml.iter().find(|(_, p)| {
        p.y != PmlDir::Off || matches!(p.coord, PmlCoord::Spherical { thickness, .. } if thickness > 0.0)
    }) {
        return Err(format!(
            "the bloch study is periodic along y and cannot use a y-absorbing PML (domain {dom}); use x or z (or a cylindrical radial shell around y) for transverse radiation"
        ));
    }

    let mut matches = Vec::with_capacity(problem.periodic.len());
    let mut is_y_pair = Vec::with_capacity(problem.periodic.len());
    let mut period_y: Option<f64> = None;
    for p in &problem.periodic {
        let mt = match_vertices_mixed(mesh, p)?;
        let sn = (mt.shift[0] * mt.shift[0] + mt.shift[1] * mt.shift[1] + mt.shift[2] * mt.shift[2]).sqrt();
        if sn <= 0.0 {
            return Err("periodic pair has zero translation vector".into());
        }
        if mt.shift[1].abs() > 0.99 * sn {
            let ly = mt.shift[1].abs();
            if let Some(prev) = period_y {
                if (ly - prev).abs() > 1e-6 * prev.max(1e-30) {
                    return Err(format!("conflicting y-periodic pitches in bloch study ({prev:.6e} m vs {ly:.6e} m)"));
                }
            } else {
                period_y = Some(ly);
            }
            is_y_pair.push(true);
        } else {
            if mt.shift[1].abs() > 1e-6 * sn {
                return Err(
                    "transverse periodic pairs in the bloch study must have zero translation along the y propagation axis"
                        .into(),
                );
            }
            is_y_pair.push(false);
        }
        matches.push(mt);
    }
    let period_y = period_y.ok_or_else(|| {
        "the bloch study requires a periodic boundary condition along the y propagation axis".to_string()
    })?;

    let order = if problem.order == 1 { 1 } else { 2 };
    let prob_eff;
    let problem = if problem.materials.has_conductive_loss() {
        prob_eff = problem.with_conductive_loss_at(freq);
        &prob_eff
    } else {
        problem
    };
    let mats = MixedCellMaterials::from_problem(mesh, problem)?;
    let pml_table = EmPmlTable::from_mixed(mesh, &problem.materials, freq, true, false);
    let pml_cells = pml_table.pml_cells_mask();

    let mut tl = Instant::now();
    let vkey = vertex_keys_mixed(mesh, &matches);
    let ned = NedMixed::with_vkey(mesh, order, vkey);
    let n = ned.n_dofs;
    let k0 = 2.0 * PI * freq / C0;
    let lambda0 = C0 / freq;
    let (mut a0_full, a1_full, a2_full) = assemble_bloch_matrices_mixed_ref(
        mesh,
        &ned,
        k0,
        mats.eps_0.as_ref(),
        mats.mu_inv_0.as_ref(),
        pml_table.has_any().then_some(&pml_table),
    );
    lap(&mut tl, "bloch3d(mixed): numbering and assembly");

    let has_sheets = !problem.pec.is_empty() || !problem.surface_impedance.is_empty() || !problem.sheet_2d.is_empty();
    let mut has_non_sym_sheets = false;
    let ibc_jj = if has_sheets {
        let mut ij_tuple =
            assemble_ibc_and_jj_3d_mixed(mesh, &ned, &problem.pec, &problem.surface_impedance, &[], freq)?;
        if !problem.sheet_2d.is_empty() {
            has_non_sym_sheets = crate::mixed_ops::assemble_sheet2d_3d_mixed_with_temp(
                mesh,
                &ned,
                &problem.pec,
                &problem.sheet_2d,
                problem.imported_potential.as_deref(),
                problem.sheet2d_temperature(),
                problem.cell_temperatures.as_deref(),
                freq,
                &mut ij_tuple.0,
            )?;
        }
        Some(ij_tuple)
    } else {
        None
    };
    if let Some((ref ij, _, _, _)) = ibc_jj {
        if ij.kc_ibc_full.nnz() > 0 {
            a0_full = a0_full.add_scaled(&ij.kc_ibc_full, c(1.0 / (k0 * k0), 0.0));
        }
    }

    let periodic_labels: Vec<i32> =
        problem.periodic.iter().flat_map(|p| p.source.iter().chain(p.dest.iter()).copied()).collect();
    let ibc_labels: Vec<i32> = problem
        .surface_impedance
        .iter()
        .flat_map(|b| b.labels.iter().copied())
        .chain(problem.sheet_2d.iter().flat_map(|b| b.labels.iter().copied()))
        .collect();
    let (sym_pec_facets, sym_pmc_facets) = symmetry_facet_flags_mixed(mesh, problem.symmetry)?;

    let mut fixed_set = std::collections::BTreeSet::new();
    for f in 0..mesh.n_facets() {
        let label = mesh.facet_labels[f];
        let is_ext_pec = mesh.exterior_facets[f]
            && !periodic_labels.contains(&label)
            && (sym_pec_facets[f]
                || (!problem.pmc.contains(&label) && !sym_pmc_facets[f] && !ibc_labels.contains(&label)));
        if is_ext_pec {
            for d in ned.facet_dofs(mesh, f) {
                fixed_set.insert(d);
            }
        }
    }
    if let Some((_, ref pec_fcs, _, _)) = ibc_jj {
        for &f in pec_fcs {
            for d in ned.facet_dofs(mesh, f) {
                fixed_set.insert(d);
            }
        }
    }
    let fixed: Vec<usize> = fixed_set.into_iter().collect();

    let mut relations = Vec::new();
    for ((p, mt), &y_axis) in problem.periodic.iter().zip(&matches).zip(&is_y_pair) {
        let phase_eff = if y_axis { 0.0 } else { p.phase };
        relations.extend(ned_mixed_periodic_relations(mesh, &ned, &mt.src_facets, &mt.map, phase_eff)?);
    }
    let red = femcore::periodic::Reduction::build(n, &relations, &fixed);
    let pmat = red.prolong();
    let nred = red.n_reduced();
    if nred == 0 || n_modes >= 2 * nred {
        return Err("number of modes exceeds the reduced Bloch degree-of-freedom count".into());
    }

    let a0_red = femcore::periodic::congruence(&pmat, &a0_full);
    let a1_red = femcore::periodic::congruence(&pmat, &a1_full);
    let a2_red = femcore::periodic::congruence(&pmat, &a2_full);
    lap(&mut tl, "bloch3d(mixed): periodic congruence reduction");

    let (lo, _) = mesh.bbox();
    let y_min = lo[1];
    let sigma = n_target + (brillouin_zone - 1) as f64 * (lambda0 / period_y);

    Ok((
        BlochAssembly {
            order,
            n,
            nred,
            ned: Ned3::empty(order),
            red,
            a0_red,
            a1_red,
            a2_red,
            freq,
            k0,
            lambda0,
            period_y,
            y_min,
            n_target,
            brillouin_zone,
            sigma,
            n_modes,
            mu_inv: mats.mu_inv_0,
            pml_cells,
            eps_phys_re: mats.eps_phys_re,
            d_omega_eps: mats.d_omega_eps,
            mur_phys: mats.mur_phys,
            is_non_symmetric: mats.is_non_symmetric || has_non_sym_sheets,
        },
        ned,
    ))
}

pub fn bloch_fields_cells_mixed(
    mixed: &MixedDiscretisation,
    ned: &NedMixed,
    problem: &Problem,
    asm: &BlochAssembly,
    solved: &BlochSolve,
) -> Result<SolveResult, String> {
    if solved.modes.is_empty() {
        return Err("no Bloch modes converged near the target index".into());
    }
    let space = mixed_output_space(2);
    let isos: Vec<IsoparametricCell> = (0..mixed.n_cells()).map(|ci| IsoparametricCell::from_mesh(mixed, ci)).collect();
    let nc = mixed.n_cells();
    let omega = (2.0 * PI * asm.freq).max(1e-300);

    let mut solutions = Vec::with_capacity(solved.modes.len());
    let mut scalars = Vec::new();
    let mut mode_scalars = Vec::new();
    let so = (asm.order != 2).then_some(2);

    for (j, &(n_b, vec_idx)) in solved.modes.iter().enumerate() {
        let x = asm.red.expand(&solved.vectors[vec_idx]);
        let k_y = n_b * asm.k0;
        let j_ky = c(0.0, 1.0) * k_y;

        let mut scratch = NedEvalScratch::new();
        let mut w = Vec::new();
        let mut cu = Vec::new();
        let (stride, sampled) = sample_mixed_cell_nodes(
            mixed,
            space,
            ([c(f64::NAN, f64::NAN); 3], [c(f64::NAN, f64::NAN); 3]),
            |mc, iso, refs, dst| {
                let cdofs = ned.cell_dofs(mc);
                for (loc_i, xi) in refs.iter().enumerate() {
                    let jac = eval_cell_basis_3d(mixed, ned, mc, iso, xi, &mut scratch, &mut w, &mut cu);
                    let mut val = [c(0.0, 0.0); 3];
                    let mut cval = [c(0.0, 0.0); 3];
                    for (s, &gd) in cdofs.iter().enumerate() {
                        let coef = x[gd];
                        for kk in 0..3 {
                            val[kk] += coef * w[s][kk];
                            cval[kk] += coef * cu[s][kk];
                        }
                    }
                    let dy = jac.x[1] - asm.y_min;
                    let phase_y = (-j_ky * dy).exp();
                    let ep = [val[0] * phase_y, val[1] * phase_y, val[2] * phase_y];
                    let ck =
                        [(cval[0] - j_ky * val[2]) * phase_y, cval[1] * phase_y, (cval[2] + j_ky * val[0]) * phase_y];
                    dst[loc_i] = (ep, ck);
                }
            },
        );
        let e_phys: Vec<[C; 3]> = sampled.iter().map(|p| p.0).collect();
        let curl_k_phys: Vec<[C; 3]> = sampled.iter().map(|p| p.1).collect();

        // Require a clear margin (> 1e-7 rel) before replacing `big` so symmetric twin maxima in
        // periodic unit cells deterministically select the first node across x86_64 and arm64.
        let big = e_phys.iter().flat_map(|v| v.iter()).copied().filter(|z| z.is_finite()).fold(c(0.0, 0.0), |m, z| {
            if z.norm() > m.norm() * (1.0 + 1e-7) {
                z
            } else {
                m
            }
        });
        let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
        let mag: Vec<f64> =
            e_phys
                .iter()
                .map(|v| {
                    if v[0].is_finite() {
                        (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt()
                    } else {
                        f64::NAN
                    }
                })
                .collect();
        let mag_xz: Vec<f64> = e_phys
            .iter()
            .map(|v| if v[0].is_finite() { (v[0].norm_sqr() + v[2].norm_sqr()).sqrt() } else { f64::NAN })
            .collect();
        let mag_y: Vec<f64> = e_phys.iter().map(|v| if v[1].is_finite() { v[1].norm() } else { f64::NAN }).collect();
        let s = 1.0 / mag.iter().copied().filter(|x| x.is_finite()).fold(0.0, f64::max).max(1e-300);
        let avg = |vals: Vec<f64>| {
            let scaled: Vec<f64> = vals.iter().map(|&v| if v.is_finite() { v * s } else { f64::NAN }).collect();
            node_average_mixed(mixed, &scaled, 1, space)
        };
        let rot_re = |k: usize| -> Vec<f64> {
            e_phys.iter().map(|v| if v[k].is_finite() { (v[k] * rot).re } else { f64::NAN }).collect()
        };

        let mut fields = vec![
            Field::scalar("|E|", "a.u.", avg(mag)),
            Field::scalar("|Exz|", "a.u.", avg(mag_xz)),
            Field::scalar("|Ey|", "a.u.", avg(mag_y)),
            Field::scalar("Re Ex", "a.u.", avg(rot_re(0))),
            Field::scalar("Re Ey", "a.u.", avg(rot_re(1))),
            Field::scalar("Re Ez", "a.u.", avg(rot_re(2))),
        ];
        if let Some(o) = so {
            for f in &mut fields {
                f.sample_order = Some(o);
            }
        }

        let e_scale = rot * s;
        let mut cells = CellFields::new_mixed(mixed, 2);
        for (k, name) in ["Ex", "Ey", "Ez"].iter().enumerate() {
            let z: Vec<C> =
                e_phys.iter().map(|v| if v[k].is_finite() { v[k] * e_scale } else { c(f64::NAN, f64::NAN) }).collect();
            cells.push_complex(*name, "a.u.", z.iter().map(|v| v.re).collect(), z.iter().map(|v| v.im).collect());
        }

        let h_prefactor = c(0.0, 1.0 / (omega * MU0)) * e_scale;
        let mut h_phys = vec![[c(f64::NAN, f64::NAN); 3]; nc * stride];
        for mc in 0..nc {
            let cell_nloc = lagrange_nloc(mixed.cell_type(mc), space);
            let mui = c(1.0 / *asm.mur_phys.get_cell(&mixed.cell_labels, mc), 0.0);
            for a in 0..cell_nloc {
                let idx = mc * stride + a;
                let ck = curl_k_phys[idx];
                h_phys[idx] = if asm.is_non_symmetric {
                    let mck = crate::mixed_ops::c3_mul_vec(asm.mu_inv.get_cell(&mixed.cell_labels, mc), ck);
                    [mck[0] * h_prefactor, mck[1] * h_prefactor, mck[2] * h_prefactor]
                } else {
                    [ck[0] * mui * h_prefactor, ck[1] * mui * h_prefactor, ck[2] * mui * h_prefactor]
                };
            }
        }
        for (k, name) in ["Hx", "Hy", "Hz"].iter().enumerate() {
            let z: Vec<C> = h_phys.iter().map(|v| v[k]).collect();
            cells.push_complex(*name, "A/m", z.iter().map(|v| v.re).collect(), z.iter().map(|v| v.im).collect());
        }
        let h_mag: Vec<f64> =
            h_phys
                .iter()
                .map(|v| {
                    if v[0].is_finite() {
                        (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt()
                    } else {
                        f64::NAN
                    }
                })
                .collect();
        let h_avg = |vals: Vec<f64>| node_average_mixed(mixed, &vals, 1, space);
        let h_re = |k: usize| -> Vec<f64> {
            h_phys.iter().map(|v| if v[k].is_finite() { v[k].re } else { f64::NAN }).collect()
        };
        let mut h_fields = vec![
            Field::scalar("|H|", "A/m", h_avg(h_mag)),
            Field::scalar("Re Hx", "A/m", h_avg(h_re(0))),
            Field::scalar("Re Hy", "A/m", h_avg(h_re(1))),
            Field::scalar("Re Hz", "A/m", h_avg(h_re(2))),
        ];
        if let Some(o) = so {
            for f in &mut h_fields {
                f.sample_order = Some(o);
            }
        }
        fields.extend(h_fields);

        let m_metrics = compute_3d_mode_metrics_mixed(
            mixed,
            ned,
            &isos,
            &x,
            k_y,
            omega,
            &asm.pml_cells,
            asm.eps_phys_re.as_ref(),
            asm.d_omega_eps.as_ref(),
            asm.mur_phys.as_ref(),
            true,
        );

        let mode_num = j + 1;
        let lossy = n_b.im.abs() > 1e-12 * n_b.re.abs().max(1.0);
        let label = if lossy {
            format!("mode {mode_num}: n_B = {:.6} {:+.3e}i", n_b.re, n_b.im)
        } else {
            format!("mode {mode_num}: n_B = {:.6}", n_b.re)
        };
        solutions.push(Solution {
            label,
            fields,
            cell_fields: nyx_physics::cell_fields_of_with_order(&cells, so),
            value: Some(n_b.re),
            eigenvalue: Some([n_b.re, n_b.im]),
        });

        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "n_B re",
            "",
            format!("n_B re {mode_num}"),
            Scalar::Num(n_b.re),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "n_B im",
            "",
            format!("n_B im {mode_num}"),
            Scalar::Num(n_b.im),
        );
        if lossy {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "n_B",
                "",
                format!("n_B {mode_num}"),
                Scalar::Text(format!("{:.8} {:+.4e}i", n_b.re, n_b.im)),
            );
        } else {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "n_B",
                "",
                format!("n_B {mode_num}"),
                Scalar::Num(n_b.re),
            );
        }
        let alpha_db_cm = ALPHA_DB_PER_CM_FROM_NEG_IM_KY * (-k_y.im);
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "alpha",
            "dB/cm",
            format!("alpha {mode_num} (dB/cm)"),
            Scalar::Num(alpha_db_cm),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "k_y re",
            "rad/m",
            format!("k_y re {mode_num} (rad/m)"),
            Scalar::Num(k_y.re),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "k_y im",
            "rad/m",
            format!("k_y im {mode_num} (rad/m)"),
            Scalar::Num(k_y.im),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "phase",
            "rad",
            format!("phase {mode_num} (rad)"),
            Scalar::Num(k_y.re * asm.period_y),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "v_g",
            "m/s",
            format!("v_g {mode_num} (m/s)"),
            Scalar::Num(m_metrics.vg),
        );
        if m_metrics.vg.abs() > 1e-9 * C0 {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "n_g",
                "",
                format!("n_g {mode_num}"),
                Scalar::Num(C0 / m_metrics.vg),
            );
        }
        push_bloch_extra_scalars(
            &mut scalars,
            &mut mode_scalars,
            j,
            mode_num,
            asm.freq,
            asm.period_y,
            n_b,
            k_y,
            alpha_db_cm,
            m_metrics.vg,
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "Ex share",
            "",
            format!("Ex share {mode_num}"),
            Scalar::Num(m_metrics.comp_shares[0]),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "Ey share",
            "",
            format!("Ey share {mode_num}"),
            Scalar::Num(m_metrics.comp_shares[1]),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "Ez share",
            "",
            format!("Ez share {mode_num}"),
            Scalar::Num(m_metrics.comp_shares[2]),
        );
        for &(dom_label, share) in &m_metrics.domain_shares {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "share in domain",
                "",
                format!("share in domain {dom_label} {mode_num}"),
                Scalar::Num(share),
            );
        }
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "layer fraction",
            "",
            format!("layer fraction {mode_num}"),
            Scalar::Num(m_metrics.layer_fraction),
        );
    }

    scalars.push(
        nyx_physics::FieldFrame {
            lateral: 0,
            normal: 2,
            propagation: 1,
            left_handed: true,
            outside: crate::optical::absorbing_domains(problem),
        }
        .scalar(),
    );

    let log = vec![
        format!(
            "3D Bloch Nedelec mixed order {}, {} dofs ({} after constraints), f = {:.4e} Hz, pitch = {:.4e} m, shift n_B = {:.6} (BZ {}), Krylov dim {}{}",
            asm.order,
            asm.n,
            asm.nred,
            asm.freq,
            asm.period_y,
            asm.sigma,
            asm.brillouin_zone,
            solved.dim,
            if solved.converged { "" } else { " (not every pair converged; those are omitted)" }
        ),
        "polarization axes: lateral x, normal z, propagation y".into(),
    ];

    let mode_residuals: Vec<f64> =
        solved.modes.iter().map(|&(_, idx)| solved.residuals.get(idx).copied().unwrap_or(0.0)).collect();
    let mut diag = crate::diag::EmsDiag::new("shift_invert_qep");
    diag.record_mode_residuals("shift_invert_qep", mode_residuals, solved.converged, Some(solved.restarts));
    let (diagnostics, error_budget) = diag.finish();

    Ok(SolveResult {
        physics: "ems".into(),
        study: "bloch".into(),
        order: asm.order as u8,
        dim: 3,
        solutions,
        scalars,
        mode_scalars,
        log,
        dofs: asm.n,
        seconds: 0.0,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    })
}
