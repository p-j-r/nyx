// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Arbitrary-order (`p = 3..=8`) 3D split-term dispersive and radiative Quasinormal Mode (QNM)
//! solver backed by `femcore::hp` oriented hierarchical `H(curl)` and matching exact-sequence `H¹`
//! elements (`e^{+jωt}` time convention, ADR 0154).
//!
//! All `order <= 2` code paths in [`crate::qnm`] remain untouched. Shared nonlinear eigenproblem
//! construction, TOAR-NLEIGS solve, unconjugated Sauvan/Lalanne normalization, `V_eff`, Purcell
//! `F_P`, and scalar recording helpers are reused directly from [`crate::qnm`], while constraint
//! construction, periodic keys, and P2 field sampling are reused from [`crate::hp_cavity`].

use crate::cavity::domain_sigma_prop;
use crate::diag::EmsDiag;
use crate::hp_cavity::{
    build_hp_cavity_constraints, build_hp_order_spec, build_hp_periodic_matches_and_vkey, check_ems_hp_problem,
    extract_reduced_grad_complex, lap, P2HCurlSampler,
};
use crate::ibc::MU0;
use crate::mixed_ops::{axes_of_3d_periodic_mixed, c3_mul_vec, complex_eps_c3, EmPmlTable, MixedCellMaterials, C3};
use crate::modes::C0;
use crate::problem::{Problem, Study};
use crate::qnm::{
    append_circle_dft_terms, collect_pml_rational_singularities, format_qnm_mode_label, is_uniform_cartesian_pml,
    pml_dft_disk_params, record_qnm_mode_scalars, solve_qnm_nep_modes, uniform_pml_kappas_psis, DispersiveQnmConfig,
    DispersiveQnmSolve, DomainDispersion, NepDerivTerm, SplitNepTerms,
};
use femcore::fem_mixed::{lagrange_nloc, IsoparametricCell};
use femcore::fields::{node_average_mixed, CellFields};
use femcore::hp::assemble::{assemble_hcurl_3d, assemble_hcurl_3d_complex_masked};
use femcore::hp::dofmap::HpDofMap;
use femcore::hp::hcurl::eval_hcurl_into;
use femcore::hp::quad::hp_quad_rule;
use femcore::hp::{hcurl_entity_counts, HpSpace};
use femcore::linalg::contour::Ellipse;
use femcore::linalg::csr::{c, CCsr, C};
use femcore::linalg::nep::NonlinearEigenProblem;
use femcore::material;
use femcore::mesh::cells::CellType;
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::periodic::{ccsr_adjoint, congruence_fast, Reduction};
use femcore::props::CellProp;
use nyx_physics::{
    cell_fields_of_with_order, Field, FieldFrame, HpFieldSpace, HpModalData, HpModalSolution, Mesh, Scalar, Solution,
    SolveExtensions, SolveResult,
};
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::time::Instant;

/// Assembled high-order (`p = 3..=8`) split-term dispersive Maxwell QNM system ready for
/// TOAR-NLEIGS.
pub struct DispersiveQnmHpAssembly {
    pub config: DispersiveQnmConfig,
    pub order: u8,
    pub n: usize,
    pub nred: usize,
    pub hc_dm: HpDofMap,
    pub vkey: Vec<u32>,
    pub red: Reduction,
    pub g_red: CCsr,
    pub g_h: CCsr,
    pub m_spd_red: CCsr,
    pub phys_nep: NonlinearEigenProblem,
    pub deriv_terms: Vec<NepDerivTerm>,
    pub saddle_nep: NonlinearEigenProblem,
    pub singularities: Vec<C>,
    pub region: Ellipse,
    pub omega_0: f64,
    pub f0: f64,
    pub n_modes: usize,
    pub f_search: f64,
    pub pml_cells: Vec<bool>,
    pub eps_static_re: CellProp<material::M3>,
    pub eps_static_im: CellProp<material::M3>,
    pub sigma_phys: Option<CellProp<material::M3>>,
    pub domain_dispersions: BTreeMap<i32, DomainDispersion>,
    pub mu_inv: CellProp<C3>,
    pub is_non_symmetric: bool,
}

#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn ref_center_3d(ct: CellType) -> [f64; 3] {
    match ct {
        CellType::Tet => [0.25, 0.25, 0.25],
        CellType::Prism => [1.0 / 3.0, 1.0 / 3.0, 0.0],
        CellType::Hex => [0.0, 0.0, 0.0],
        CellType::Tri => [1.0 / 3.0, 1.0 / 3.0, 0.0],
        CellType::Quad => [0.0, 0.0, 0.0],
    }
}

#[inline]
fn ref_violation_3d(ct: CellType, xi: [f64; 3]) -> f64 {
    match ct {
        CellType::Tet => (-xi[0]).max(-xi[1]).max(-xi[2]).max(xi[0] + xi[1] + xi[2] - 1.0).max(0.0),
        CellType::Prism => (-xi[0]).max(-xi[1]).max(xi[0] + xi[1] - 1.0).max(xi[2].abs() - 1.0).max(0.0),
        CellType::Hex => (xi[0].abs() - 1.0).max(xi[1].abs() - 1.0).max(xi[2].abs() - 1.0).max(0.0),
        _ => f64::INFINITY,
    }
}

fn locate_in_iso_cell_3d(
    iso: &IsoparametricCell,
    pt: [f64; 3],
    sn: &mut Vec<f64>,
    sdn: &mut Vec<[f64; 3]>,
) -> Option<[f64; 3]> {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    let mut cell_h = 0.0_f64;
    let n0 = iso.nodes[0];
    for q in &iso.nodes {
        for k in 0..3 {
            lo[k] = lo[k].min(q[k]);
            hi[k] = hi[k].max(q[k]);
        }
        let d = sub3(*q, n0);
        cell_h = cell_h.max(dot3(d, d).sqrt());
    }
    let cell_h = cell_h.max(1e-300);
    let pad = 0.35 * cell_h;
    if pt[0] < lo[0] - pad
        || pt[0] > hi[0] + pad
        || pt[1] < lo[1] - pad
        || pt[1] > hi[1] + pad
        || pt[2] < lo[2] - pad
        || pt[2] > hi[2] + pad
    {
        return None;
    }

    if !iso.curved && iso.cell_type == CellType::Tet {
        let e1 = sub3(iso.nodes[1], n0);
        let e2 = sub3(iso.nodes[2], n0);
        let e3 = sub3(iso.nodes[3], n0);
        let r = sub3(pt, n0);
        let det = dot3(e1, cross3(e2, e3));
        if !(det.is_finite() && det.abs() > 1e-300) {
            return None;
        }
        return Some([dot3(r, cross3(e2, e3)) / det, dot3(e1, cross3(r, e3)) / det, dot3(e1, cross3(e2, r)) / det]);
    }

    let coord_scale = iso.nodes.iter().map(|q| q[0].abs().max(q[1].abs()).max(q[2].abs())).fold(1.0_f64, f64::max);
    let eff_tol = 1e-12_f64.max((32.0 * f64::EPSILON * (coord_scale / cell_h)).min(1e-9));
    let mut xi = ref_center_3d(iso.cell_type);
    for _ in 0..24 {
        let jac = iso.eval_into(&xi, sn, sdn);
        if !jac.det.is_finite() || jac.det.abs() <= 1e-300 {
            return None;
        }
        let r = sub3(pt, jac.x);
        let r_norm = dot3(r, r).sqrt();
        if r_norm <= eff_tol * cell_h {
            return Some(xi);
        }
        let mut max_step = 0.0_f64;
        for k in 0..3 {
            let dxi = jac.j_inv_t[0][k] * r[0] + jac.j_inv_t[1][k] * r[1] + jac.j_inv_t[2][k] * r[2];
            xi[k] += dxi;
            max_step = max_step.max(dxi.abs());
        }
        if !xi.iter().all(|v| v.is_finite() && v.abs() < 100.0) {
            return None;
        }
        if max_step <= eff_tol {
            return Some(xi);
        }
    }
    let jac = iso.eval_into(&xi, sn, sdn);
    let r = sub3(pt, jac.x);
    if dot3(r, r).sqrt() <= 1e-4 * cell_h {
        Some(xi)
    } else {
        None
    }
}

fn eval_hp_cell_e_at_xi(
    mixed: &MixedDiscretisation,
    hc_dm: &HpDofMap,
    ci: usize,
    iso: &IsoparametricCell,
    xi: [f64; 3],
    x_full: &[C],
    sn: &mut Vec<f64>,
    sdn: &mut Vec<[f64; 3]>,
    vals: &mut Vec<[f64; 3]>,
    curls: &mut Vec<[f64; 3]>,
) -> [C; 3] {
    let ct = mixed.cell_type(ci);
    let ord = hc_dm.cell_orders(mixed, ci);
    let orient = hc_dm.cell_orientation(ci);
    let nloc = hcurl_entity_counts(ct, &ord).total;
    vals.resize(nloc, [0.0; 3]);
    curls.resize(nloc, [0.0; 3]);
    eval_hcurl_into(ct, &ord, orient, xi, &mut vals[..nloc], &mut curls[..nloc]);
    let jac = iso.eval_into(&xi, sn, sdn);
    let jit = &jac.j_inv_t;
    let cdofs = hc_dm.cell_dofs(ci);
    let mut e_ref = [c(0.0, 0.0); 3];
    for (a, &gd) in cdofs.iter().enumerate() {
        let coef = x_full[gd];
        let wr = vals[a];
        for k in 0..3 {
            e_ref[k] += coef * wr[k];
        }
    }
    [
        e_ref[0] * jit[0][0] + e_ref[1] * jit[0][1] + e_ref[2] * jit[0][2],
        e_ref[0] * jit[1][0] + e_ref[1] * jit[1][1] + e_ref[2] * jit[1][2],
        e_ref[0] * jit[2][0] + e_ref[1] * jit[2][1] + e_ref[2] * jit[2][2],
    ]
}

fn eval_hp_field_at_probe(
    mixed: &MixedDiscretisation,
    hc_dm: &HpDofMap,
    pml_cells: &[bool],
    x_full: &[C],
    probe: Option<[f64; 3]>,
) -> Result<(usize, [f64; 3], [C; 3]), String> {
    let (mut sn, mut sdn) = (Vec::new(), Vec::new());
    let (mut vals, mut curls) = (Vec::new(), Vec::new());
    if let Some(pt) = probe {
        let mut hit_count = 0usize;
        let mut hit_first_ci = 0usize;
        let mut hit_first_dom = 0i32;
        let mut hit_sum = [c(0.0, 0.0); 3];
        let mut best: Option<(f64, usize, [f64; 3])> = None;

        for ci in 0..mixed.n_cells() {
            if pml_cells[ci] {
                continue;
            }
            let iso = IsoparametricCell::from_mesh(mixed, ci);
            let Some(xi) = locate_in_iso_cell_3d(&iso, pt, &mut sn, &mut sdn) else {
                continue;
            };
            let vio = ref_violation_3d(iso.cell_type, xi);
            if vio <= 1e-7 {
                let dom = mixed.cell_labels[ci];
                if hit_count == 0 || dom == hit_first_dom {
                    let e_val = eval_hp_cell_e_at_xi(
                        mixed, hc_dm, ci, &iso, xi, x_full, &mut sn, &mut sdn, &mut vals, &mut curls,
                    );
                    if e_val.iter().all(|v| v.is_finite()) {
                        if hit_count == 0 {
                            hit_first_ci = ci;
                            hit_first_dom = dom;
                        }
                        for k in 0..3 {
                            hit_sum[k] += e_val[k];
                        }
                        hit_count += 1;
                    }
                }
            }
            if best.as_ref().is_none_or(|b| vio < b.0) {
                best = Some((vio, ci, xi));
            }
        }
        if hit_count > 0 {
            let inv_n = 1.0 / (hit_count as f64);
            let avg = [hit_sum[0].scale(inv_n), hit_sum[1].scale(inv_n), hit_sum[2].scale(inv_n)];
            return Ok((hit_first_ci, pt, avg));
        }
        if let Some((vio, ci, xi)) = best {
            if vio <= 1e-2 {
                let iso = IsoparametricCell::from_mesh(mixed, ci);
                let e_val =
                    eval_hp_cell_e_at_xi(mixed, hc_dm, ci, &iso, xi, x_full, &mut sn, &mut sdn, &mut vals, &mut curls);
                return Ok((ci, pt, e_val));
            }
        }
        return Err(format!("QNM probe point {pt:?} lies outside the physical mesh domain"));
    }

    // Deterministic scan for peak physical |E| across all non-PML cells.
    let mut best_mag2 = -1.0_f64;
    let mut best_ci = 0usize;
    let mut best_pt = [0.0; 3];
    let mut best_e = [c(0.0, 0.0); 3];
    for ci in 0..mixed.n_cells() {
        if pml_cells[ci] {
            continue;
        }
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let ord = hc_dm.cell_orders(mixed, ci);
        let qdeg = ((ord.cell as usize) + 1).clamp(4, 8);
        let rule = hp_quad_rule(ct, qdeg);
        for xi in [ref_center_3d(ct)].into_iter().chain(rule.pts) {
            let e_val =
                eval_hp_cell_e_at_xi(mixed, hc_dm, ci, &iso, xi, x_full, &mut sn, &mut sdn, &mut vals, &mut curls);
            let m2 = e_val[0].norm_sqr() + e_val[1].norm_sqr() + e_val[2].norm_sqr();
            if m2 > best_mag2 {
                let jac = iso.eval_into(&xi, &mut sn, &mut sdn);
                best_mag2 = m2;
                best_ci = ci;
                best_pt = jac.x;
                best_e = e_val;
            }
        }
    }
    Ok((best_ci, best_pt, best_e))
}

fn m3_has_nonzero(m: &material::M3) -> bool {
    m.iter().flatten().any(|&v| v != 0.0)
}

fn m3_to_c3(m: &material::M3) -> C3 {
    let mut out = [[c(0.0, 0.0); 3]; 3];
    for a in 0..3 {
        for b in 0..3 {
            out[a][b] = c(m[a][b], 0.0);
        }
    }
    out
}

/// Assembles Stage 1 of the high-order (`p = 3..=8`) 3D split-term dispersive Maxwell + rational-PML
/// nonlinear eigenproblem on a `MixedDiscretisation`.
pub fn assemble_dispersive_qnm_hp(
    mixed: &MixedDiscretisation,
    problem: &Problem,
) -> Result<DispersiveQnmHpAssembly, String> {
    let mut tl = Instant::now();
    if mixed.dim != 3 {
        return Err("the cavity study of EM waves needs a 3D mesh".into());
    }
    let Study::Cavity { n_modes, f_search } = problem.study.clone() else {
        return Err("EM waves on a 3D mesh use the cavity study".into());
    };
    check_ems_hp_problem(mixed.dim, problem).map_err(|e| e.to_string())?;
    let Some(config) = problem.dispersive_qnm.clone() else {
        return Err("dispersive QNM solver requires problem.dispersive_qnm to be set".into());
    };
    if !(config.radius_frac > 0.0 && config.radius_frac < 0.95 && config.radius_frac.is_finite()) {
        return Err(format!("dispersive QNM radius_frac must lie in (0, 0.95), got {}", config.radius_frac));
    }
    if !(config.nleigs_tol > 0.0 && config.nleigs_tol.is_finite()) {
        return Err(format!("dispersive QNM nleigs_tol must be finite and positive, got {}", config.nleigs_tol));
    }

    let order = problem.order as u8;
    let mats = MixedCellMaterials::from_problem(mixed, problem)?;
    let is_non_symmetric = mats.is_non_symmetric;
    let sigma_prop = domain_sigma_prop(&mixed.cell_labels, &problem.materials);
    let has_conductive_loss = problem.materials.has_conductive_loss();

    let (lo, hi) = mixed.bbox();
    let size = (0..3).map(|a| hi[a] - lo[a]).fold(0.0, f64::max).max(1e-300);
    let f0 = if f_search > 0.0 { f_search } else { C0 / (2.0 * size) };
    let omega_0 = 2.0 * PI * f0;
    let region = Ellipse::circle(c(omega_0, 0.0), config.radius_frac * omega_0);

    let pml_table = EmPmlTable::from_mixed(mixed, &problem.materials, f0, true, false);
    if !pml_table.inactive_domains.is_empty() {
        return Err(format!(
            "pml domain(s) {:?} have no active absorbing directions (set x/y/z or coord='spherical'/'cylindrical')",
            pml_table.inactive_domains
        ));
    }
    let pml_cells = pml_table.pml_cells_mask();
    let nc = mixed.n_cells();
    let no_pml = vec![false; nc];

    let (matches, vkey) = build_hp_periodic_matches_and_vkey(mixed, problem)?;
    let ord_spec = build_hp_order_spec(mixed, problem, order)?;
    let h1_dm = HpDofMap::with_vkey(mixed, HpSpace::H1, ord_spec.clone(), vkey.clone());
    let hc_dm = HpDofMap::with_vkey(mixed, HpSpace::HCurl, ord_spec, vkey.clone());
    let n = hc_dm.n_dofs;

    let bc = build_hp_cavity_constraints(mixed, &hc_dm, &h1_dm, &matches, problem, false)?;
    let nred = bc.hc_red.n_reduced();
    if n_modes < 1 || n_modes + 1 >= nred {
        return Err("number of modes must be between 1 and the number of free dofs".into());
    }
    let g_red = extract_reduced_grad_complex(&bc.g_full, &bc.hc_red, &bc.h1_red);
    let g_h = ccsr_adjoint(&g_red);
    lap(&mut tl, "qnm3d(hp): dofmaps, constraints, gradient");

    let reduce_if_nz = |m: CCsr| -> CCsr {
        if m.nnz() == 0 {
            CCsr::zeros(nred, nred)
        } else {
            congruence_fast(&bc.hc_red, &m)
        }
    };

    let zero_c3 = [[c(0.0, 0.0); 3]; 3];
    let eye_c3 = [
        [c(1.0, 0.0), c(0.0, 0.0), c(0.0, 0.0)],
        [c(0.0, 0.0), c(1.0, 0.0), c(0.0, 0.0)],
        [c(0.0, 0.0), c(0.0, 0.0), c(1.0, 0.0)],
    ];

    let mut terms = SplitNepTerms::new();
    let disp_map = &problem.domain_dispersions;

    // 1. Non-PML physical curl-curl matrix K_phys (frequency-independent)
    let phys_mask: Vec<bool> = (0..nc).map(|ci| !pml_cells[ci]).collect();
    if phys_mask.iter().any(|&on| on) {
        let (k_phys_full, _) =
            assemble_hcurl_3d_complex_masked(mixed, &hc_dm, Some(&phys_mask), &no_pml, 0, |ci, _| {
                (*mats.mu_inv_0.get_cell(&mixed.cell_labels, ci), zero_c3)
            });
        terms.push_const_k(reduce_if_nz(k_phys_full));
    }

    // 2. Non-PML static permittivity mass matrix M_static (domains absent from domain_dispersions)
    let static_mask: Vec<bool> =
        (0..nc).map(|ci| !pml_cells[ci] && !disp_map.contains_key(&mixed.cell_labels[ci])).collect();
    if static_mask.iter().any(|&on| on) {
        let (_, m_stat_full) =
            assemble_hcurl_3d_complex_masked(mixed, &hc_dm, Some(&static_mask), &no_pml, 0, |ci, _| {
                (
                    zero_c3,
                    complex_eps_c3(
                        mats.eps_phys_re.get_cell(&mixed.cell_labels, ci),
                        mats.eps_phys_im.get_cell(&mixed.cell_labels, ci),
                    ),
                )
            });
        terms.push_static_m(reduce_if_nz(m_stat_full));
    }

    // 2b. Non-PML conductive loss mass matrix M_sigma (domains absent from domain_dispersions)
    if has_conductive_loss {
        let sig_mask: Vec<bool> = (0..nc)
            .map(|ci| {
                !pml_cells[ci]
                    && !disp_map.contains_key(&mixed.cell_labels[ci])
                    && m3_has_nonzero(sigma_prop.get_cell(&mixed.cell_labels, ci))
            })
            .collect();
        if sig_mask.iter().any(|&on| on) {
            let (_, m_sig_full) =
                assemble_hcurl_3d_complex_masked(mixed, &hc_dm, Some(&sig_mask), &no_pml, 0, |ci, _| {
                    (zero_c3, m3_to_c3(sigma_prop.get_cell(&mixed.cell_labels, ci)))
                });
            terms.push_conductive_m(reduce_if_nz(m_sig_full));
        }
    }

    // 3. Per-domain dispersive non-PML mass terms
    for (&dom, disp) in disp_map {
        let dom_mask: Vec<bool> = (0..nc).map(|ci| !pml_cells[ci] && mixed.cell_labels[ci] == dom).collect();
        if !dom_mask.iter().any(|&on| on) {
            continue;
        }
        terms.singularities.extend(disp.poles());
        match disp {
            DomainDispersion::AnisotropicAxes { axes, euler_deg } => {
                let rot = material::rotation(*euler_deg);
                for axis_idx in 0..3 {
                    let v = [rot[0][axis_idx], rot[1][axis_idx], rot[2][axis_idx]];
                    let mut proj = zero_c3;
                    for a in 0..3 {
                        for b in 0..3 {
                            proj[a][b] = c(v[a] * v[b], 0.0);
                        }
                    }
                    let (_, m_ax_full) =
                        assemble_hcurl_3d_complex_masked(mixed, &hc_dm, Some(&dom_mask), &no_pml, 0, |_, _| {
                            (zero_c3, proj)
                        });
                    terms.push_dispersive_m(reduce_if_nz(m_ax_full), &axes[axis_idx]);
                }
            }
            scalar_disp => {
                let (_, m_dom_full) =
                    assemble_hcurl_3d_complex_masked(mixed, &hc_dm, Some(&dom_mask), &no_pml, 0, |_, _| {
                        (zero_c3, eye_c3)
                    });
                terms.push_dispersive_m(reduce_if_nz(m_dom_full), scalar_disp);
            }
        }
    }

    // 4. PML domains (frequency-dependent rational PML vs fixed coordinate stretch)
    if pml_table.has_any() {
        if !config.rational_pml {
            let (k_pml_full, m_pml_full) =
                assemble_hcurl_3d_complex_masked(mixed, &hc_dm, Some(&pml_cells), &pml_cells, 4, |ci, xq| {
                    let eps0 = *mats.eps_0.get_cell(&mixed.cell_labels, ci);
                    let mui0 = *mats.mu_inv_0.get_cell(&mixed.cell_labels, ci);
                    let (ep, mui) = pml_table.eval_3d_scaled(ci, eps0, mui0, xq, c(1.0, 0.0));
                    (mui, ep)
                });
            terms.push_const_k(reduce_if_nz(k_pml_full));
            terms.push_static_m(reduce_if_nz(m_pml_full));
        } else if is_uniform_cartesian_pml(&pml_table, disp_map) {
            for (&dom, rp) in pml_table.resolved_domains() {
                let (kappas, psis) = uniform_pml_kappas_psis(rp);
                for u in 0..3 {
                    if psis[u] > 0.0 {
                        terms.singularities.push(c(0.0, 0.0));
                        terms.singularities.push(c(0.0, omega_0 * psis[u] / kappas[u]));
                    }
                }
                let dom_pml_mask: Vec<bool> = (0..nc).map(|ci| pml_cells[ci] && mixed.cell_labels[ci] == dom).collect();
                if !dom_pml_mask.iter().any(|&on| on) {
                    continue;
                }
                for a in 0..3 {
                    let (ka_full, ma_full) =
                        assemble_hcurl_3d_complex_masked(mixed, &hc_dm, Some(&dom_pml_mask), &no_pml, 0, |ci, _| {
                            let mui = *mats.mu_inv_0.get_cell(&mixed.cell_labels, ci);
                            let ec = *mats.eps_0.get_cell(&mixed.cell_labels, ci);
                            let mut mk = zero_c3;
                            let mut mm = zero_c3;
                            mk[a][a] = mui[a][a];
                            mm[a][a] = ec[a][a];
                            (mk, mm)
                        });
                    terms.push_uniform_pml_axis(reduce_if_nz(ka_full), reduce_if_nz(ma_full), kappas, psis, a, omega_0);
                }
            }
        } else {
            // General graded / curvilinear / dispersive PML: circle DFT-Taylor expansion on
            // |ω - ω_0| <= radius_frac * ω_0 (poles lie at |ξ_pole| >= 1 / radius_frac > 1).
            let (r_disk, tol_taylor, n_nodes) = pml_dft_disk_params(&config, omega_0);
            collect_pml_rational_singularities(&pml_table, disp_map, omega_0, &mut terms.singularities);

            let mut xi_nodes = Vec::with_capacity(n_nodes);
            let mut k_samples = Vec::with_capacity(n_nodes);
            let mut m_samples = Vec::with_capacity(n_nodes);
            for p_idx in 0..n_nodes {
                let th = 2.0 * PI * (p_idx as f64) / (n_nodes as f64);
                let xi = c(th.cos(), th.sin());
                let omega_p = c(omega_0, 0.0) + xi.scale(r_disk);
                let freq_scale = c(omega_0, 0.0) / omega_p;
                let (kp_full, mp_full) =
                    assemble_hcurl_3d_complex_masked(mixed, &hc_dm, Some(&pml_cells), &pml_cells, 4, |ci, xq| {
                        let dom = mixed.cell_labels[ci];
                        let eps0 = if let Some(d) = disp_map.get(&dom) {
                            d.eval_tensor(omega_p)
                        } else {
                            *mats.eps_0.get_cell(&mixed.cell_labels, ci)
                        };
                        let mui0 = *mats.mu_inv_0.get_cell(&mixed.cell_labels, ci);
                        let (ep, mui) = pml_table.eval_3d_scaled(ci, eps0, mui0, xq, freq_scale);
                        (mui, ep)
                    });
                xi_nodes.push(xi);
                k_samples.push(reduce_if_nz(kp_full));
                m_samples.push(reduce_if_nz(mp_full));
            }
            append_circle_dft_terms(
                &xi_nodes,
                &k_samples,
                &m_samples,
                omega_0,
                r_disk,
                tol_taylor,
                &mut terms.phys_terms,
                &mut terms.deriv_terms,
                &mut terms.k_terms,
                &mut terms.m_terms,
            );
        }
    }

    let (_, m_spd_real) = assemble_hcurl_3d(mixed, &hc_dm, &vec![0.0; nc], &vec![1.0; nc]);
    let m_spd_red = congruence_fast(&bc.hc_red, &m_spd_real.to_complex());
    let (phys_nep, deriv_terms, saddle_nep, singularities) =
        terms.finalize(&g_red, &g_h, &m_spd_red, &region, omega_0)?;
    lap(&mut tl, "qnm3d(hp): split-term assembly");

    Ok(DispersiveQnmHpAssembly {
        config,
        order,
        n,
        nred,
        hc_dm,
        vkey,
        red: bc.hc_red,
        g_red,
        g_h,
        m_spd_red,
        phys_nep,
        deriv_terms,
        saddle_nep,
        singularities,
        region,
        omega_0,
        f0,
        n_modes,
        f_search,
        pml_cells,
        eps_static_re: mats.eps_phys_re,
        eps_static_im: mats.eps_phys_im,
        sigma_phys: has_conductive_loss.then_some(sigma_prop),
        domain_dispersions: problem.domain_dispersions.clone(),
        mu_inv: mats.mu_inv_0,
        is_non_symmetric,
    })
}

/// Solves Stage 2 of the high-order dispersive QNM pipeline: computes complex modes `\tilde{ω}_m`,
/// unconjugated Sauvan/Lalanne normalization `N_m`, complex `Ṽ_eff`, signed `Q`, and Purcell `F_P`.
pub fn solve_dispersive_qnm_modes_hp(
    mixed: &MixedDiscretisation,
    asm: &DispersiveQnmHpAssembly,
) -> Result<DispersiveQnmSolve, String> {
    solve_qnm_nep_modes(
        &mixed.cell_labels,
        &asm.pml_cells,
        &asm.config,
        asm.nred,
        asm.n_modes,
        asm.f0,
        asm.omega_0,
        asm.region,
        &asm.singularities,
        &asm.phys_nep,
        &asm.deriv_terms,
        &asm.saddle_nep,
        &asm.red,
        &asm.eps_static_re,
        &asm.eps_static_im,
        asm.sigma_phys.as_ref(),
        &asm.domain_dispersions,
        asm.is_non_symmetric,
        |x_full, probe| eval_hp_field_at_probe(mixed, &asm.hc_dm, &asm.pml_cells, x_full, probe),
    )
}

/// End-to-end arbitrary-order (`p = 3..=8`) 3D dispersive QNM solver producing a standard 3D
/// `cavity` [`SolveResult`] with attached [`HpModalData`] (`HpFieldSpace::HCurl`) and P2-sampled
/// plot and cell fields (`sample_order: Some(2)`).
pub fn solve_dispersive_qnm_hp(
    _mesh: &Mesh,
    mixed: &MixedDiscretisation,
    problem: &Problem,
) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    let asm = assemble_dispersive_qnm_hp(mixed, problem)?;
    let mut tl = Instant::now();
    let solved = solve_dispersive_qnm_modes_hp(mixed, &asm)?;
    lap(&mut tl, "qnm3d(hp): TOAR-NLEIGS eigensolve");
    if solved.modes.is_empty() {
        return Err("no dispersive quasinormal modes converged inside search region".into());
    }

    let (axes, left_handed) = axes_of_3d_periodic_mixed(&problem.periodic, mixed);
    let sampler = P2HCurlSampler::new(mixed, &asm.hc_dm);
    let p2_space = sampler.space;
    let stride = sampler.stride;
    let nc = mixed.n_cells();

    let xs: Vec<Vec<C>> = solved.vectors.iter().map(|vr| asm.red.expand(vr)).collect();
    let sampled_all = sampler.sample_all_modes(mixed, &asm.hc_dm, &xs);

    let mut solutions = Vec::with_capacity(solved.modes.len());
    let mut hp_solutions = Vec::with_capacity(solved.modes.len());
    let mut scalars = Vec::new();
    let mut mode_scalars = Vec::new();
    let mut diag = EmsDiag::new("toar_nleigs");
    let mut res_list = Vec::with_capacity(solved.modes.len());

    for (j, ((mode, x), (e, curl_e))) in solved.modes.iter().zip(xs).zip(sampled_all).enumerate() {
        res_list.push(mode.nonlinear_residual);

        let big = e.iter().flat_map(|v| v.iter()).copied().filter(|z| z.is_finite()).fold(c(0.0, 0.0), |m, z| {
            if z.norm() > m.norm() {
                z
            } else {
                m
            }
        });
        let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
        let mag: Vec<f64> =
            e.iter()
                .map(|v| {
                    if v[0].is_finite() {
                        (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt()
                    } else {
                        f64::NAN
                    }
                })
                .collect();
        let s = 1.0 / mag.iter().copied().filter(|v| v.is_finite()).fold(0.0, f64::max).max(1e-300);
        let e_scale = rot * s;

        let avg = |vals: Vec<f64>| {
            let scaled: Vec<f64> = vals.iter().map(|&v| if v.is_finite() { v * s } else { f64::NAN }).collect();
            node_average_mixed(mixed, &scaled, 1, p2_space)
        };
        let rot_re = |k: usize| -> Vec<f64> {
            e.iter().map(|v| if v[k].is_finite() { (v[k] * rot).re } else { f64::NAN }).collect()
        };
        let mut fields = vec![
            Field::scalar("|E|", "a.u.", avg(mag)),
            Field::scalar("Re Ex", "a.u.", avg(rot_re(0))),
            Field::scalar("Re Ey", "a.u.", avg(rot_re(1))),
            Field::scalar("Re Ez", "a.u.", avg(rot_re(2))),
        ];
        for fld in &mut fields {
            fld.sample_order = Some(2);
        }

        let cell_fields = if problem.compute_cell_fields {
            let mut cells = CellFields::new_mixed(mixed, 2);
            for (k, name) in ["Ex", "Ey", "Ez"].iter().enumerate() {
                let z: Vec<C> =
                    e.iter().map(|v| if v[k].is_finite() { v[k] * e_scale } else { c(f64::NAN, f64::NAN) }).collect();
                cells.push_complex(*name, "a.u.", z.iter().map(|v| v.re).collect(), z.iter().map(|v| v.im).collect());
            }
            let h_pref = if (mode.omega * MU0).norm() >= 1e-100 {
                (c(0.0, 1.0) / (mode.omega * MU0)) * e_scale
            } else {
                c(0.0, 0.0)
            };
            let mut h_field = vec![[c(f64::NAN, f64::NAN); 3]; nc * stride];
            for ci in 0..nc {
                let cell_nloc = lagrange_nloc(mixed.cell_type(ci), p2_space);
                let mui = asm.mu_inv.get_cell(&mixed.cell_labels, ci);
                for a in 0..cell_nloc {
                    let idx = ci * stride + a;
                    let ce = curl_e[idx];
                    let mce = c3_mul_vec(mui, ce);
                    h_field[idx] = [mce[0] * h_pref, mce[1] * h_pref, mce[2] * h_pref];
                }
            }
            for (k, name) in ["Hx", "Hy", "Hz"].iter().enumerate() {
                let z: Vec<C> = h_field.iter().map(|v| v[k]).collect();
                cells.push_complex(*name, "A/m", z.iter().map(|v| v.re).collect(), z.iter().map(|v| v.im).collect());
            }
            cell_fields_of_with_order(&cells, Some(2))
        } else {
            Vec::new()
        };

        let x_scaled: Vec<C> = x.iter().map(|&z| z * e_scale).collect();
        let has_im = x_scaled.iter().any(|z| z.im.abs() > 1e-15);
        hp_solutions.push(HpModalSolution {
            names: vec!["E".into()],
            unit: "a.u.".into(),
            re: x_scaled.iter().map(|z| z.re).collect(),
            im: if has_im { x_scaled.iter().map(|z| z.im).collect() } else { Vec::new() },
        });

        let f = mode.freq_hz;
        solutions.push(Solution {
            label: format_qnm_mode_label(j, mode),
            fields,
            cell_fields,
            value: Some(f.re),
            eigenvalue: Some([f.re, f.im]),
        });

        record_qnm_mode_scalars(mode, j, &mut scalars, &mut mode_scalars);
    }

    scalars.push(
        FieldFrame {
            lateral: axes[0],
            normal: axes[1],
            propagation: axes[2],
            left_handed,
            outside: crate::optical::absorbing_domains(problem),
        }
        .scalar(),
    );
    scalars.push(("toar_degree".into(), Scalar::Num(solved.degree as f64)));
    scalars.push(("toar_basis_rank".into(), Scalar::Num(solved.basis_rank as f64)));

    diag.record_mode_residuals("toar_nleigs", res_list, !solved.modes.is_empty(), Some(solved.restarts));
    let (diagnostics, error_budget) = diag.finish();
    let hp_modes = HpModalData {
        space: HpFieldSpace::HCurl,
        order: asm.order,
        n_comp: 1,
        cell_orders: problem.cell_orders.clone(),
        vkey: if problem.periodic.is_empty() { Vec::new() } else { asm.vkey.clone() },
        solutions: hp_solutions,
    };
    let log = vec![format!(
        "Dispersive QNM TOAR-NLEIGS (hp): H(curl) order {}, {} dofs ({} free), center {:.4e} Hz, degree {}, spatial rank {}, matvecs {}",
        asm.order, asm.n, asm.nred, asm.f0, solved.degree, solved.basis_rank, solved.matvecs
    )];
    lap(&mut tl, "qnm3d(hp): postprocess");

    Ok(SolveResult {
        physics: "ems".into(),
        study: "cavity".into(),
        order: asm.order,
        dim: 3,
        solutions,
        scalars,
        mode_scalars,
        log,
        dofs: asm.n,
        seconds: t0.elapsed().as_secs_f64(),
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: Some(SolveExtensions { hp_modes: Some(hp_modes), ..Default::default() }),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hp_cavity::check_ems_hp_spec;
    use crate::ibc::EPS0;
    use crate::problem::{SurfaceImpedanceBc, WavePortBc};
    use femcore::mesh::cells::CellMesh;
    use femcore::periodic::ccsr_mul;
    use nyx_physics::{BcSpec, ProblemSpec};
    use serde_json::json;

    fn hex_box_mesh(nx: usize, ny: usize, nz: usize, lx: f64, ly: f64, lz: f64) -> (Mesh, MixedDiscretisation) {
        let mut cm = CellMesh::<3>::new();
        let idx = |i: usize, j: usize, k: usize| -> u32 { ((k * (ny + 1) + j) * (nx + 1) + i) as u32 };
        for k in 0..=nz {
            for j in 0..=ny {
                for i in 0..=nx {
                    cm.points.push([
                        lx * (i as f64 / nx as f64),
                        ly * (j as f64 / ny as f64),
                        lz * (k as f64 / nz as f64),
                    ]);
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
        for k in 0..nz {
            for j in 0..ny {
                cm.push_facet(&[idx(0, j, k), idx(0, j, k + 1), idx(0, j + 1, k + 1), idx(0, j + 1, k)], 1);
                cm.push_facet(&[idx(nx, j, k), idx(nx, j + 1, k), idx(nx, j + 1, k + 1), idx(nx, j, k + 1)], 2);
            }
        }
        for k in 0..nz {
            for i in 0..nx {
                cm.push_facet(&[idx(i, 0, k), idx(i + 1, 0, k), idx(i + 1, 0, k + 1), idx(i, 0, k + 1)], 3);
                cm.push_facet(&[idx(i, ny, k), idx(i, ny, k + 1), idx(i + 1, ny, k + 1), idx(i + 1, ny, k)], 4);
            }
        }
        for j in 0..ny {
            for i in 0..nx {
                cm.push_facet(&[idx(i, j, 0), idx(i, j + 1, 0), idx(i + 1, j + 1, 0), idx(i + 1, j, 0)], 5);
                cm.push_facet(&[idx(i, j, nz), idx(i + 1, j, nz), idx(i + 1, j + 1, nz), idx(i, j + 1, nz)], 6);
            }
        }
        let mixed = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        (Mesh::D3(cm), mixed)
    }

    fn newton_complex_root(mut z: C, f: impl Fn(C) -> C) -> C {
        for _ in 0..50 {
            let fz = f(z);
            if fz.norm() <= 1e-14 * (1.0 + z.norm()) {
                break;
            }
            let h = c(1e-7 * z.norm().max(1.0), 0.0);
            let df = (f(z + h) - f(z - h)) / h.scale(2.0);
            if df.norm() == 0.0 {
                break;
            }
            z -= fz / df;
        }
        z
    }

    #[test]
    fn drude_pec_box_p3_p4_exact_veff_nullspace_and_p2_parity() {
        let (lx, ly, lz) = (0.03, 0.015, 0.02);
        let (mesh, mixed) = hex_box_mesh(2, 2, 2, lx, ly, lz);
        let k101 = ((PI / lx).powi(2) + (PI / lz).powi(2)).sqrt();
        let w_cav = C0 * k101;
        let wp = 2.0 * PI * 4.0e9;
        let gamma = 2.0 * PI * 0.4e9;
        let disp =
            DomainDispersion::DrudeLorentz { eps_inf: 1.0, plasma: wp, drude: Some([1.0, gamma]), lorentz: Vec::new() };
        let w_init = c((w_cav * w_cav + wp * wp).sqrt(), 0.25 * gamma);
        let w_exact = newton_complex_root(w_init, |w| w * w * disp.eval_scalar(w) - c(w_cav * w_cav, 0.0));
        let f_exact = w_exact.scale(1.0 / (2.0 * PI));
        let eps_w = disp.eval_scalar(w_exact);
        let deps_w = disp.deriv_scalar(w_exact);
        let v_eff_exact = ((eps_w.scale(2.0) + w_exact * deps_w) / eps_w.scale(2.0)).scale(0.25 * lx * ly * lz);
        let q_exact = w_exact.re / (2.0 * w_exact.im);
        let probe = [0.5 * lx, 0.5 * ly, 0.5 * lz];

        for order in [3usize, 4usize] {
            let mut prob = Problem::new(Study::Cavity { n_modes: 1, f_search: f_exact.re }, order);
            prob.domain_dispersions.insert(1, disp.clone());
            prob.dispersive_qnm = Some(DispersiveQnmConfig {
                radius_frac: 0.25,
                probe: Some(probe),
                dipole: Some([0.0, 1.0, 0.0]),
                nev_extra: 4,
                polish: true,
                rational_pml: true,
                nleigs_tol: 1e-11,
            });

            let asm = assemble_dispersive_qnm_hp(&mixed, &prob).unwrap();
            let k_phys = &asm.phys_nep.terms[0].matrix;
            let kg = ccsr_mul(k_phys, &asm.g_red);
            let kg_rel = kg.frobenius() / (k_phys.frobenius() * asm.g_red.frobenius()).max(1e-30);
            assert!(kg_rel < 1e-12, "p={order}: ||K_phys G_red|| rel = {kg_rel:.3e}");

            let solved = solve_dispersive_qnm_modes_hp(&mixed, &asm).unwrap();
            assert_eq!(solved.modes.len(), 1);
            let m = &solved.modes[0];
            let rel_w = (m.omega - w_exact).norm() / w_exact.norm();
            let rel_q = (m.q_signed - q_exact).abs() / q_exact;
            let rel_v = (m.v_eff - v_eff_exact).norm() / v_eff_exact.norm();
            let tol = if order == 3 { 5e-4 } else { 1e-6 };
            let q_tol = if order == 3 { 5e-4 } else { 5e-6 };
            assert!(rel_w < tol, "p={order}: rel_w={rel_w:.3e} >= {tol:.3e} (got {}, exact {w_exact})", m.omega);
            assert!(
                rel_q < q_tol,
                "p={order}: rel_q={rel_q:.3e} >= {q_tol:.3e} (got {:.9}, exact {q_exact:.9}, rel_w={rel_w:.3e}, resid={:.3e})",
                m.q_signed,
                m.nonlinear_residual
            );
            let v_tol = if order == 3 { 5e-3 } else { 5e-5 };
            assert!(rel_v < v_tol, "p={order}: rel_v={rel_v:.3e} >= {v_tol:.3e}");
            assert!(m.nonlinear_residual < 1e-10);
            assert!(!m.amplifying && m.q_signed > 0.0);

            let res = solve_dispersive_qnm_hp(&mesh, &mixed, &prob).unwrap();
            assert_eq!(res.order, order as u8);
            for fld in &res.solutions[0].fields {
                assert_eq!(fld.sample_order, Some(2));
            }
            let hp = HpModalData::of(&res).expect("hp_modes attached");
            assert_eq!(hp.space, HpFieldSpace::HCurl);
            assert_eq!(hp.order, order as u8);
            let dm = hp.reconstruct_dof_map(&mixed);
            let sampler = P2HCurlSampler::new(&mixed, &dm);
            let hps = &hp.solutions[0];
            let x: Vec<C> = if hps.im.is_empty() {
                hps.re.iter().map(|&r| c(r, 0.0)).collect()
            } else {
                hps.re.iter().zip(&hps.im).map(|(&r, &im)| c(r, im)).collect()
            };
            let sampled = sampler.sample_all_modes(&mixed, &dm, &[x]);
            let (e_eval, _) = &sampled[0];
            for (comp, cname) in ["Ex", "Ey", "Ez"].iter().enumerate() {
                let cf = res.solutions[0].cell_fields.iter().find(|f| f.name == *cname).unwrap();
                let mut max_err = 0.0_f64;
                for ci in 0..mixed.n_cells() {
                    let nloc = lagrange_nloc(mixed.cell_type(ci), sampler.space);
                    for a in 0..nloc {
                        let idx = ci * sampler.stride + a;
                        let ev = e_eval[idx][comp];
                        max_err = max_err
                            .max((ev.re - cf.re[idx]).abs())
                            .max((ev.im - cf.im.get(idx).copied().unwrap_or(0.0)).abs());
                    }
                }
                assert!(max_err < 1e-12, "p={order} {cname}: HpModalData vs P2 cell_fields mismatch {max_err:.3e}");
            }
        }
    }

    #[test]
    fn conductive_pec_box_p3_matches_exact_damped_root() {
        let (lx, ly, lz) = (0.03, 0.015, 0.02);
        let (_, mixed) = hex_box_mesh(2, 2, 2, lx, ly, lz);
        let k101 = ((PI / lx).powi(2) + (PI / lz).powi(2)).sqrt();
        let w_cav = C0 * k101;
        let sigma = 0.02_f64;
        let alpha = sigma / (2.0 * EPS0);
        let w_exact = c((w_cav * w_cav - alpha * alpha).sqrt(), alpha);
        let q_exact = w_exact.re / (2.0 * w_exact.im);

        let mut prob = Problem::new(Study::Cavity { n_modes: 1, f_search: w_exact.re / (2.0 * PI) }, 3);
        prob.materials.set(1, "eps_r", 1.0);
        prob.materials.set(1, "sigma", sigma);
        prob.dispersive_qnm = Some(DispersiveQnmConfig {
            probe: Some([0.5 * lx, 0.5 * ly, 0.5 * lz]),
            dipole: Some([0.0, 1.0, 0.0]),
            ..DispersiveQnmConfig::default()
        });
        let asm = assemble_dispersive_qnm_hp(&mixed, &prob).unwrap();
        let solved = solve_dispersive_qnm_modes_hp(&mixed, &asm).unwrap();
        assert_eq!(solved.modes.len(), 1);
        let m = &solved.modes[0];
        let rel_w = (m.omega - w_exact).norm() / w_exact.norm();
        let rel_q = (m.q_signed - q_exact).abs() / q_exact;
        assert!(rel_w < 1e-4, "conductive box p=3 rel_w={rel_w:.3e}");
        assert!(rel_q < 5e-4, "conductive box p=3 rel_q={rel_q:.3e}");
        assert!(m.q_signed > 0.0 && !m.amplifying);
    }

    #[test]
    fn rejects_unsupported_dispersive_qnm_hp_configs() {
        for study in ["bloch", "driven"] {
            let mut spec = ProblemSpec::new("ems", 3, study);
            spec.study.params = json!({ "dispersive": true, "freq": 1e9, "f_min": 1e9, "f_max": 2e9 });
            assert_eq!(check_ems_hp_spec(3, &spec).unwrap_err().code(), "unsupported");
        }
        for bc in ["waveport", "diffraction_port", "floquet_port", "lumped_port", "surface_impedance", "sheet_2d"] {
            let mut spec = ProblemSpec::new("ems", 4, "cavity");
            spec.study.params = json!({ "dispersive": true, "n_modes": 1, "f_search": 1e9 });
            spec.bcs.push(BcSpec { on: "wall".into(), kind: bc.into(), params: json!({}) });
            assert_eq!(check_ems_hp_spec(3, &spec).unwrap_err().code(), "unsupported", "bc={bc}");
        }

        let mut p_nodisp = Problem::new(Study::Cavity { n_modes: 1, f_search: 1e9 }, 3);
        p_nodisp.domain_dispersions.insert(1, DomainDispersion::Constant(c(2.0, 0.0)));
        assert_eq!(check_ems_hp_problem(3, &p_nodisp).unwrap_err().code(), "unsupported");

        let mut p_wp = Problem::new(Study::Cavity { n_modes: 1, f_search: 1e9 }, 3);
        p_wp.dispersive_qnm = Some(DispersiveQnmConfig::default());
        p_wp.waveports.push(WavePortBc {
            labels: vec![1],
            name: "p1".into(),
            mode: 1,
            n_eff_guess: None,
            z0_ohm: None,
            tem: false,
            interior: false,
            direction: None,
        });
        assert_eq!(check_ems_hp_problem(3, &p_wp).unwrap_err().code(), "unsupported");

        let mut p_ibc = Problem::new(Study::Cavity { n_modes: 1, f_search: 1e9 }, 3);
        p_ibc.dispersive_qnm = Some(DispersiveQnmConfig::default());
        p_ibc.surface_impedance.push(SurfaceImpedanceBc::default());
        assert_eq!(check_ems_hp_problem(3, &p_ibc).unwrap_err().code(), "unsupported");
    }
}
