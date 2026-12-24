// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Complex-valued mode analysis of a 2D cross-section: lossy or absorbing media and perfectly
//! matched layers (PML) by complex coordinate stretching.
//!
//! The formulation is that of `ems`, with complex tensors: permittivity `eps = [[xx, xy], [xy, yy]]`,
//! `zz` and the couplings `xz`, `yz` to the propagation axis (a crystal with its axes tilted against the
//! guide, such as sapphire), permeability `diag(mu_x, mu_y, mu_z)`. The curl-curl
//! equation becomes (with `mu_t^-1` rotated by 90 degrees to `diag(1/mu_y, 1/mu_x)` in the terms
//! that couple to the transverse curl)
//!
//!   S = int (1/mu_z) curl w curl w',  Tm = int w . diag(1/mu_y, 1/mu_x) w',
//!   G = int w . diag(1/mu_y, 1/mu_x) grad(phi),  Kp = int grad(phi) . diag(1/mu_y, 1/mu_x) grad(phi'),
//!   Te = int w . eps_t w',  Tp = int eps_zz phi phi',
//!
//! and the pencil  [S - k0^2 Te, 0; 0, 0] x = -b^2 [Tm, G; G^T, Kp - k0^2 Tp] x  is complex
//! symmetric. A PML along x or y with stretch factors `sx`, `sy` (and `sz = 1`) is the material
//! `eps_ij = det(S) eps_ij / (s_i s_j)`, `mu = mu0 diag(sy/sx, sx/sy, sx sy)`.
//!
//! With `xz`, `yz` different from zero the longitudinal field couples to the transverse one in the
//! electric term and the pencil becomes quadratic in the propagation constant,
//! `(A0 + j b A1 + b^2 B) x = 0` with `A1 = k0^2 [[0, -Mg], [Mg^T, 0]]`, `Mg = int w . (xz, yz) N`.
//! It is solved by fixed-point iteration on `b` in `A1`: each step is the linear pencil
//! `(A0 + j b_prev A1) x = -b^2 B x`, and the iteration stops when `b` changes by less than
//! `COUPLED_BETA_TOL` (relative) between two steps.

use crate::ibc::{
    add_ibc_2d_waveguide, add_ibc_2d_waveguide_mixed, add_open_2d_waveguide, add_open_2d_waveguide_mixed,
    pec_edges_and_nodes_2d, pec_edges_and_nodes_2d_mixed, EPS0, MU0,
};
use crate::mixed_ops::{mixed_output_space, sample_mixed_cell_nodes, EmPmlTable, MixedCellMaterials, C3};
use crate::modes::C0;
use crate::problem::{
    pec_edges_and_nodes_2d_with_symmetry, OpenBc, Problem, Sheet2dBc, Study, SurfaceImpedanceBc, Symmetry,
};
use femcore::edge::{cell_data, edge_basis, tri_g};
use femcore::edge_mixed::{eval_cell_basis_2d, nedelec_nloc, NedEvalScratch, NedMixed};
use femcore::fem::*;
use femcore::fem_mixed::{
    lagrange_ref_nodes, lagrange_shape_into, quad_rule_mixed, IsoparametricCell, LagrangeSpace, MixedLagrangeDofMap,
};
use femcore::fields::{local_bary, node_average, node_average_mixed, CellFields};
use femcore::linalg::csr::{c, CCoo, CCsr, C};
use femcore::linalg::direct::{Definiteness, ShiftedFactorization, ShiftedSolver};
use femcore::linalg::driver::{eigs_complex, ComplexEigsSession, QuadraticComplexEigsSession};
use femcore::linalg::ksp::{Gmres, GmresOptions, PcSide, Tolerances};
use femcore::linalg::linop::{FnOperator, Preconditioner};
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::optical::{cell_materials, EpsC, MuC};
use femcore::props::Pml;
use femcore::section::local_component;
use nyx_physics::{cell_fields_of, DiagnosticSeverity, Discretisation, Field, Mesh, Scalar, Solution, SolveResult};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::time::Instant;

/// Relative change of the propagation constant at which the coupled (tilted-crystal) fixed-point iteration stops.
///
/// Each step solves the linear pencil with a tight eigensolver tolerance (1e-11), but the Krylov solution of a
/// 160,000-unknown complex system carries a noise floor of about 1e-9 in `b`, so two successive values never agree
/// better than that: a tolerance of 1e-10 was never met and the loop always ran its full 10 steps (10 factorisations
/// of ~13 s each on the 300TE chip). The iteration is a strong contraction (the coupling `A1` is a small
/// correction), so the value after the first step is already within the noise floor of the fixed point; 1e-8 stops
/// after one or two steps without changing the result beyond ~1e-9.
const COUPLED_BETA_TOL: f64 = 1e-8;

pub struct ModesC {
    pub neff: Vec<C>,
    pub et: Vec<Vec<C>>,
    pub phi: Vec<Vec<C>>,
    /// True left-eigenvector transverse edge DOFs (`A^H y = conj(lambda) B^H y` when `is_non_symmetric`,
    /// or `y = conj(x)` complex-symmetric shortcut when reciprocal).
    pub et_left: Vec<Vec<C>>,
    /// True left-eigenvector longitudinal scalar potential DOFs.
    pub phi_left: Vec<Vec<C>>,
    /// Biorthogonal inner product `y^H B x` on reduced free DOFs (`x^T B x` when complex-symmetric).
    pub biorth_norms: Vec<C>,
    /// Whether the mode pencil is non-symmetric (`eps_{ij} != eps_{ji}` or `mu_{ij} != mu_{ji}`).
    pub is_non_symmetric: bool,
    /// Exact backward-propagating (`-beta`) transpose eigenvector edge DOFs `P(+beta)^T w = 0` for
    /// coupled reciprocal waveguides (`a1 != None && !is_non_symmetric`, zero extra eigensolves).
    pub et_bwd: Vec<Vec<C>>,
    /// Exact backward-propagating (`-beta`) transpose longitudinal scalar potential DOFs `Ey = -j beta phi_bwd`.
    pub phi_bwd: Vec<Vec<C>>,
    /// Unshifted backward quadratic pencil residual `||P(-beta) w||` for each coupled reciprocal mode.
    pub bwd_residuals: Vec<f64>,
    pub residuals: Vec<f64>,
    pub restarts: usize,
    pub matvecs: usize,
    pub converged: bool,
}

/// Modes with complex effective index nearest `n_target` (complex).
pub fn solve_modes_complex(
    mesh: &Discretisation,
    freq: f64,
    eps: &[EpsC],
    mu: &[MuC],
    n_target: C,
    k: usize,
    order: usize,
) -> Result<ModesC, String> {
    let asm = assemble_modes_complex(mesh, freq, eps, mu, order)?;
    solve_mode_pairs_complex(&asm, n_target, k)
}

/// Stage 1 of the complex mode solver: `A x = lambda B x` (`lambda = -beta^2`) on the free dofs, plus the part of `A`
/// that is linear in `beta` when the permittivity couples the transverse and the longitudinal field (tilted crystal or Voigt gyrotropy).
pub struct ModeAssemblyC {
    pub a: CCsr,
    pub b: CCsr,
    /// `A1` of `(A + j beta A1) x = -beta^2 B x`, present when longitudinal-transverse coupling exists
    pub a1: Option<CCsr>,
    pub free: Vec<usize>,
    pub n_tot: usize,
    pub net: usize,
    pub k0: f64,
    pub is_non_symmetric: bool,
}

pub fn assemble_modes_complex(
    mesh: &Discretisation,
    freq: f64,
    eps: &[EpsC],
    mu: &[MuC],
    order: usize,
) -> Result<ModeAssemblyC, String> {
    assemble_modes_complex_with_bcs(mesh, freq, eps, mu, order, &[], &[], &[])
}

pub fn assemble_modes_complex_with_bcs(
    mesh: &Discretisation,
    freq: f64,
    eps: &[EpsC],
    mu: &[MuC],
    order: usize,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    pmc_labels: &[i32],
) -> Result<ModeAssemblyC, String> {
    assemble_modes_complex_with_bcs_and_symmetry(
        mesh,
        freq,
        eps,
        mu,
        order,
        pec_labels,
        ibc_bcs,
        pmc_labels,
        Symmetry::None,
    )
}

pub(crate) fn assemble_modes_complex_with_bcs_and_symmetry(
    mesh: &Discretisation,
    freq: f64,
    eps: &[EpsC],
    mu: &[MuC],
    order: usize,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    pmc_labels: &[i32],
    symmetry: Symmetry,
) -> Result<ModeAssemblyC, String> {
    assemble_modes_complex_with_bcs_and_symmetry_and_sheets(
        mesh,
        freq,
        eps,
        mu,
        order,
        pec_labels,
        ibc_bcs,
        &[],
        None,
        pmc_labels,
        symmetry,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_modes_complex_with_bcs_and_symmetry_and_sheets(
    mesh: &Discretisation,
    freq: f64,
    eps: &[EpsC],
    mu: &[MuC],
    order: usize,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    sheet_bcs: &[crate::problem::Sheet2dBc],
    imported_potential: Option<&[f64]>,
    pmc_labels: &[i32],
    symmetry: Symmetry,
) -> Result<ModeAssemblyC, String> {
    assemble_modes_complex_with_bcs_and_symmetry_and_sheets_with_temp(
        mesh,
        freq,
        eps,
        mu,
        order,
        pec_labels,
        ibc_bcs,
        sheet_bcs,
        imported_potential,
        None,
        None,
        pmc_labels,
        symmetry,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_modes_complex_with_bcs_and_symmetry_and_sheets_with_temp(
    mesh: &Discretisation,
    freq: f64,
    eps: &[EpsC],
    mu: &[MuC],
    order: usize,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    sheet_bcs: &[crate::problem::Sheet2dBc],
    imported_potential: Option<&[f64]>,
    temperature_field: Option<&[f64]>,
    cell_temperatures: Option<&[f64]>,
    pmc_labels: &[i32],
    symmetry: Symmetry,
) -> Result<ModeAssemblyC, String> {
    assemble_modes_complex_with_bcs_and_symmetry_and_sheets_with_temp_and_open(
        mesh,
        freq,
        eps,
        mu,
        order,
        pec_labels,
        ibc_bcs,
        sheet_bcs,
        imported_potential,
        temperature_field,
        cell_temperatures,
        pmc_labels,
        &[],
        symmetry,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_modes_complex_with_bcs_and_symmetry_and_sheets_with_temp_and_open(
    mesh: &Discretisation,
    freq: f64,
    eps: &[EpsC],
    mu: &[MuC],
    order: usize,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    sheet_bcs: &[crate::problem::Sheet2dBc],
    imported_potential: Option<&[f64]>,
    temperature_field: Option<&[f64]>,
    cell_temperatures: Option<&[f64]>,
    pmc_labels: &[i32],
    open_bcs: &[OpenBc],
    symmetry: Symmetry,
) -> Result<ModeAssemblyC, String> {
    if mesh.has_curved() {
        return Err(
            "curved meshes are not supported by simplex 2D complex mode kernels; use mixed/isoparametric path or a straight mesh"
                .into(),
        );
    }
    if mesh.dim != 2 {
        return Err("mode analysis needs a 2D cross-section mesh".into());
    }
    let (nc, nv, ne) = (mesh.n_cells(), mesh.n_points(), mesh.n_edges());
    let k0 = 2.0 * std::f64::consts::PI * freq / C0;
    let geo = geometry(mesh);
    let cd = cell_data(mesh, order);
    let net = cd.net;
    let nphi = mesh.n_dofs(order);
    let nl = mesh.nloc(order);
    let nloc_e = if order == 1 { 3 } else { 8 };
    let quad = quad_rule(2, 4);
    let tab: Vec<(Vec<f64>, Vec<f64>)> = quad.lam.iter().map(|l| shape(l, order)).collect();
    let n_tot = net + nphi;
    let is_non_symmetric =
        femcore::optical::is_non_symmetric_cells(eps, mu) || sheet_bcs.iter().any(Sheet2dBc::is_non_symmetric);
    let has_off_diag_mu = mu.iter().any(MuC::has_off_diagonal);
    let mut a_coo = CCoo::new(n_tot, n_tot);
    let mut a1_coo = CCoo::new(n_tot, n_tot);
    let mut has_coupling = false;
    let mut b_coo = CCoo::new(n_tot, n_tot);
    let mut w = vec![[0.0; 2]; nloc_e];
    let mut curl = vec![0.0; nloc_e];
    let mut pd = Vec::new();
    for ci in 0..nc {
        let g = tri_g(&geo, ci);
        let area = geo.vol[ci];
        let (e, m) = (eps[ci], mu[ci]);
        if !is_non_symmetric && !has_off_diag_mu {
            let (m1, m2) = (c(1.0, 0.0) / m.y, c(1.0, 0.0) / m.x); // rotated mu_t^-1
            let imz = c(1.0, 0.0) / m.z;
            let n2 = nloc_e * nloc_e;
            let (mut wxx, mut wyy, mut wxy, mut wyx, mut se) =
                (vec![0.0; n2], vec![0.0; n2], vec![0.0; n2], vec![0.0; n2], vec![0.0; n2]);
            let (mut gx, mut gy) = (vec![0.0; nloc_e * nl], vec![0.0; nloc_e * nl]);
            let (mut kxx, mut kyy, mut tp) = (vec![0.0; nl * nl], vec![0.0; nl * nl], vec![0.0; nl * nl]);
            let (mut nxm, mut nym) = (vec![0.0; nloc_e * nl], vec![0.0; nloc_e * nl]);
            for (q, l) in quad.lam.iter().enumerate() {
                edge_basis(l, &g, &cd.sign[ci], order, &mut w, &mut curl);
                let (nv_, dn) = &tab[q];
                let mut gn = vec![[0.0; 2]; nl];
                for a in 0..nl {
                    for kk in 0..2 {
                        gn[a][kk] = (0..3).map(|b| dn[a * 3 + b] * g[b][kk]).sum();
                    }
                }
                let wq = quad.w[q];
                for s in 0..nloc_e {
                    for t in 0..nloc_e {
                        wxx[s * nloc_e + t] += wq * w[s][0] * w[t][0];
                        wyy[s * nloc_e + t] += wq * w[s][1] * w[t][1];
                        wxy[s * nloc_e + t] += wq * w[s][0] * w[t][1];
                        wyx[s * nloc_e + t] += wq * w[s][1] * w[t][0];
                        se[s * nloc_e + t] += wq * curl[s] * curl[t];
                    }
                    for a in 0..nl {
                        gx[s * nl + a] += wq * w[s][0] * gn[a][0];
                        gy[s * nl + a] += wq * w[s][1] * gn[a][1];
                        nxm[s * nl + a] += wq * w[s][0] * nv_[a];
                        nym[s * nl + a] += wq * w[s][1] * nv_[a];
                    }
                }
                for a in 0..nl {
                    for b in 0..nl {
                        kxx[a * nl + b] += wq * gn[a][0] * gn[b][0];
                        kyy[a * nl + b] += wq * gn[a][1] * gn[b][1];
                        tp[a * nl + b] += wq * nv_[a] * nv_[b];
                    }
                }
            }
            mesh.cell_dofs(ci, order, &mut pd);
            let rows_e = &cd.gdofs[ci];
            let cols_p: Vec<usize> = pd.iter().map(|&p| net + p).collect();
            let ar = c(area, 0.0);
            let k2 = c(k0 * k0, 0.0);
            let amat: Vec<C> = (0..n2)
                .map(|i| (imz * se[i] - k2 * (e.xx * wxx[i] + e.yy * wyy[i] + e.xy * (wxy[i] + wyx[i]))) * ar)
                .collect();
            a_coo.push_block(rows_e, rows_e, &amat);
            let tm: Vec<C> = (0..n2).map(|i| (m1 * wxx[i] + m2 * wyy[i]) * ar).collect();
            b_coo.push_block(rows_e, rows_e, &tm);
            let gm: Vec<C> = (0..nloc_e * nl).map(|i| (m1 * gx[i] + m2 * gy[i]) * ar).collect();
            b_coo.push_block(rows_e, &cols_p, &gm);
            let gt: Vec<C> = (0..nl * nloc_e).map(|i| gm[(i % nloc_e) * nl + i / nloc_e]).collect();
            b_coo.push_block(&cols_p, rows_e, &gt);
            let pp: Vec<C> = (0..nl * nl).map(|i| (m1 * kxx[i] + m2 * kyy[i] - k2 * e.zz * tp[i]) * ar).collect();
            b_coo.push_block(&cols_p, &cols_p, &pp);
            if e.xz.norm() > 0.0 || e.yz.norm() > 0.0 {
                has_coupling = true;
                // A1 = k0^2 [[0, -Mg], [Mg^T, 0]]
                let mg: Vec<C> = (0..nloc_e * nl).map(|i| (e.xz * nxm[i] + e.yz * nym[i]) * ar * k2).collect();
                let neg: Vec<C> = mg.iter().map(|v| -*v).collect();
                a1_coo.push_block(rows_e, &cols_p, &neg);
                let mgt: Vec<C> = (0..nl * nloc_e).map(|i| mg[(i % nloc_e) * nl + i / nloc_e]).collect();
                a1_coo.push_block(&cols_p, rows_e, &mgt);
            }
        } else {
            let ep = e.to_matrix();
            let mui = m.inv_matrix();
            let k2 = c(k0 * k0, 0.0);
            let mut amat = vec![c(0.0, 0.0); nloc_e * nloc_e];
            let mut tm = vec![c(0.0, 0.0); nloc_e * nloc_e];
            let mut gm = vec![c(0.0, 0.0); nloc_e * nl];
            let mut gt = vec![c(0.0, 0.0); nl * nloc_e];
            let mut pp = vec![c(0.0, 0.0); nl * nl];
            let mut a1_ee = vec![c(0.0, 0.0); nloc_e * nloc_e];
            let mut mg = vec![c(0.0, 0.0); nloc_e * nl];
            let mut mgt = vec![c(0.0, 0.0); nl * nloc_e];
            let mut cell_cpl = false;
            let mut cell_mu_cpl = false;
            let mut gn = vec![[0.0; 2]; nl];
            for (q, l) in quad.lam.iter().enumerate() {
                edge_basis(l, &g, &cd.sign[ci], order, &mut w, &mut curl);
                let (nv_, dn) = &tab[q];
                for a in 0..nl {
                    for kk in 0..2 {
                        gn[a][kk] = (0..3).map(|b| dn[a * 3 + b] * g[b][kk]).sum();
                    }
                }
                add_waveguide_complex_point_full(
                    nloc_e,
                    nl,
                    &w,
                    &curl,
                    nv_,
                    &gn,
                    quad.w[q] * area,
                    k2,
                    &ep,
                    &mui,
                    &mut amat,
                    &mut tm,
                    &mut gm,
                    &mut gt,
                    &mut pp,
                    &mut a1_ee,
                    &mut mg,
                    &mut mgt,
                    &mut cell_cpl,
                    &mut cell_mu_cpl,
                );
            }
            mesh.cell_dofs(ci, order, &mut pd);
            let rows_e = &cd.gdofs[ci];
            let cols_p: Vec<usize> = pd.iter().map(|&p| net + p).collect();
            a_coo.push_block(rows_e, rows_e, &amat);
            b_coo.push_block(rows_e, rows_e, &tm);
            b_coo.push_block(rows_e, &cols_p, &gm);
            b_coo.push_block(&cols_p, rows_e, &gt);
            b_coo.push_block(&cols_p, &cols_p, &pp);
            if cell_cpl || cell_mu_cpl {
                has_coupling = true;
                if cell_mu_cpl {
                    a1_coo.push_block(rows_e, rows_e, &a1_ee);
                }
                let neg: Vec<C> = mg.iter().map(|v| -*v).collect();
                a1_coo.push_block(rows_e, &cols_p, &neg);
                a1_coo.push_block(&cols_p, rows_e, &mgt);
            }
        }
    }
    add_ibc_2d_waveguide(mesh, order, freq, pec_labels, ibc_bcs, &mut a_coo, &mut b_coo)?;
    if !open_bcs.is_empty() {
        let mu_z_re: Vec<f64> = mu.iter().map(|m| m.z.re).collect();
        add_open_2d_waveguide(mesh, order, pec_labels, open_bcs, Some(&mu_z_re), &mut a_coo, &mut b_coo)?;
    }
    let sheet_cpl = crate::ibc::add_sheet2d_2d_waveguide_with_temp(
        mesh,
        order,
        freq,
        pec_labels,
        sheet_bcs,
        imported_potential,
        temperature_field,
        cell_temperatures,
        &mut a_coo,
        &mut b_coo,
        &mut a1_coo,
    )?;
    has_coupling |= sheet_cpl;
    let a_full = a_coo.to_csr();
    let mut b_full = b_coo.to_csr();
    let mut non_pec_labels: Vec<i32> = pmc_labels.to_vec();
    for sb in sheet_bcs {
        non_pec_labels.extend(sb.labels.iter().copied());
    }
    for ob in open_bcs {
        non_pec_labels.extend(ob.labels.iter().copied());
    }
    // PEC walls
    let (be, bn) =
        if pec_labels.is_empty() && ibc_bcs.is_empty() && non_pec_labels.is_empty() && symmetry == Symmetry::None {
            // walls are the exterior facets only: facets on interfaces between domains are not conductors
            let exterior = mesh.exterior_facets();
            let mut be: Vec<usize> = (0..mesh.n_facets())
                .filter(|&f| exterior[f])
                .map(|f| mesh.edge_index(mesh.facet(f)[0], mesh.facet(f)[1]))
                .collect();
            be.sort_unstable();
            be.dedup();
            let mut bn: Vec<usize> = (0..mesh.n_facets())
                .filter(|&f| exterior[f])
                .flat_map(|f| mesh.facet(f).iter().map(|&v| v as usize).collect::<Vec<_>>())
                .collect();
            bn.sort_unstable();
            bn.dedup();
            (be, bn)
        } else if symmetry == Symmetry::None {
            pec_edges_and_nodes_2d(mesh, pec_labels, ibc_bcs, &non_pec_labels)
        } else {
            pec_edges_and_nodes_2d_with_symmetry(mesh, pec_labels, ibc_bcs, &non_pec_labels, symmetry)?
        };
    let mut fixed: Vec<usize> = be.clone();
    if order == 2 {
        fixed.extend(be.iter().map(|&e| ne + e));
    }
    fixed.extend(bn.iter().map(|&v| net + v));
    if order == 2 {
        fixed.extend(be.iter().map(|&e| net + nv + e));
    }
    let free = free_dofs(n_tot, &fixed);
    // scale the phi block by 1/k0
    let scale: Vec<f64> = (0..n_tot).map(|i| if i < net { 1.0 } else { 1.0 / k0 }).collect();
    for r in 0..b_full.nrows() {
        for p in b_full.indptr()[r]..b_full.indptr()[r + 1] {
            let s = scale[r] * scale[b_full.indices()[p] as usize];
            b_full.values_mut()[p] *= s;
        }
    }
    let af = a_full.submatrix(&free, &free);
    let bf = b_full.submatrix(&free, &free);
    let a1 = if has_coupling {
        let mut a1 = a1_coo.to_csr();
        for r in 0..a1.nrows() {
            for p in a1.indptr()[r]..a1.indptr()[r + 1] {
                let s = scale[r] * scale[a1.indices()[p] as usize];
                a1.values_mut()[p] *= s;
            }
        }
        Some(a1.submatrix(&free, &free))
    } else {
        None
    };
    Ok(ModeAssemblyC { a: af, b: bf, a1, free, n_tot, net, k0, is_non_symmetric })
}

fn scale_csr_balanced(m: &CCsr, d_diag: &[f64], alpha: C) -> CCsr {
    let nrows = m.nrows();
    let ncols = m.ncols();
    let mut vals = Vec::with_capacity(m.values().len());
    for r in 0..nrows {
        let dr = d_diag[r];
        let (cols, rvals) = m.row(r);
        for (&col, &val) in cols.iter().zip(rvals) {
            vals.push(val * alpha * (dr * d_diag[col as usize]));
        }
    }
    CCsr::try_new(nrows, ncols, m.indptr().to_vec(), m.indices().to_vec(), vals)
        .expect("balanced CSR preserves valid sorted sparsity structure")
}

fn conj_transpose_csr(m: &CCsr) -> CCsr {
    m.transpose().map(|z| z.conj())
}

#[inline]
fn csr_transpose_spmv(m: &CCsr, x: &[C], y: &mut [C]) {
    y.fill(c(0.0, 0.0));
    for (r, &xr) in x.iter().enumerate().take(m.nrows()) {
        if xr == c(0.0, 0.0) {
            continue;
        }
        let (cols, vals) = m.row(r);
        for (&col, &val) in cols.iter().zip(vals) {
            y[col as usize] += val * xr;
        }
    }
}

struct QepTransposePc<'a>(&'a QuadraticComplexEigsSession);

impl Preconditioner<C> for QepTransposePc<'_> {
    fn apply(&self, r: &[C], z: &mut [C]) {
        z.copy_from_slice(r);
        if self.0.solve_shifted_transpose_block_in_place(z, 1).is_err() {
            z.copy_from_slice(r);
        }
    }
}

fn left_inverse_iter_with_fac(
    fac: &mut ShiftedFactorization<C>,
    bh: Option<&CCsr>,
    sigma_conj: C,
    start: &[C],
    iterations: usize,
) -> Result<Vec<C>, String> {
    fac.force_general_lu = true;
    fac.set_shift(sigma_conj).map_err(|e| e.to_string())?;
    let n = start.len();
    let mut y = start.to_vec();
    let mut rhs = vec![c(0.0, 0.0); n];
    for _ in 0..iterations.max(1) {
        if let Some(bm) = bh {
            bm.spmv(&y, &mut rhs);
        } else {
            rhs.copy_from_slice(&y);
        }
        fac.solve_block_in_place(&mut rhs, 1).map_err(|e| e.to_string())?;
        let nr = rhs.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
        if nr > 1e-300 && nr.is_finite() {
            let inv = 1.0 / nr;
            for (yi, &ri) in y.iter_mut().zip(&rhs) {
                *yi = ri * inv;
            }
        }
    }
    Ok(y)
}

/// Resumable complex waveguide mode solver session hoisting `scale_csr_balanced` and keeping
/// the underlying linear/quadratic shift-and-invert LU factorisation and locked Krylov-Schur
/// basis alive across `n_ask` continuation retries (`WS-3.1`).
pub(crate) enum ModeComplexBackend {
    Empty,
    Linear(ComplexEigsSession),
    Quadratic(QuadraticComplexEigsSession),
}

pub(crate) struct ModeComplexSession<'a> {
    asm: &'a ModeAssemblyC,
    n_target: C,
    d_diag: Vec<f64>,
    a0_hat: CCsr,
    b_hat: CCsr,
    a1_hat_opt: Option<CCsr>,
    norm_a0: f64,
    norm_a1: f64,
    norm_b: f64,
    backend: ModeComplexBackend,
}

impl<'a> ModeComplexSession<'a> {
    pub(crate) fn new(asm: &'a ModeAssemblyC, n_target: C) -> Result<Self, String> {
        let (af, bf, free, net, k0) = (&asm.a, &asm.b, &asm.free, asm.net, asm.k0);
        let n_dof = af.nrows();
        let frob = |m: &CCsr| m.values().iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
        let norm_a0 = frob(af);
        let norm_a1 = asm.a1.as_ref().map(frob).unwrap_or(0.0);
        let norm_b = frob(bf);
        if n_dof == 0 {
            return Ok(Self {
                asm,
                n_target,
                d_diag: Vec::new(),
                a0_hat: CCsr::zeros(0, 0),
                b_hat: CCsr::zeros(0, 0),
                a1_hat_opt: None,
                norm_a0,
                norm_a1,
                norm_b,
                backend: ModeComplexBackend::Empty,
            });
        }

        // Symmetrically equilibrate phi DOFs (`u_orig = D u_hat`, `D = diag(I_e, k0 I_phi)`) and scale
        // by `1 / k0^2` once per session outside any `n_ask` retry loop (`WS-3.1`).
        let k_scale = if k0 > 0.0 && k0.is_finite() { k0 } else { 1.0 };
        let d_diag: Vec<f64> = if free.len() == n_dof && k0 > 0.0 && k0.is_finite() {
            free.iter().map(|&gd| if gd >= net { k0 } else { 1.0 }).collect()
        } else {
            vec![1.0; n_dof]
        };
        let a0_hat = scale_csr_balanced(af, &d_diag, c(1.0 / (k_scale * k_scale), 0.0));
        let b_hat = scale_csr_balanced(bf, &d_diag, c(1.0, 0.0));
        let a1_hat_opt = asm.a1.as_ref().map(|a1f| scale_csr_balanced(a1f, &d_diag, c(0.0, 1.0 / k_scale)));

        let backend = if let Some(ref a1_hat) = a1_hat_opt {
            ModeComplexBackend::Quadratic(QuadraticComplexEigsSession::new(
                a0_hat.clone(),
                a1_hat.clone(),
                b_hat.clone(),
                n_target,
                1e-10,
            )?)
        } else {
            let sigma_hat = -(n_target * n_target);
            ModeComplexBackend::Linear(ComplexEigsSession::new(a0_hat.clone(), b_hat.clone(), sigma_hat, 1e-10, 0)?)
        };

        Ok(Self { asm, n_target, d_diag, a0_hat, b_hat, a1_hat_opt, norm_a0, norm_a1, norm_b, backend })
    }

    #[allow(dead_code)]
    pub(crate) fn factor_numeric_count(&self) -> usize {
        match &self.backend {
            ModeComplexBackend::Empty => 0,
            ModeComplexBackend::Linear(s) => s.factor_numeric_count(),
            ModeComplexBackend::Quadratic(s) => s.factor_numeric_count(),
        }
    }

    pub(crate) fn solve(&mut self, k: usize, compute_left: bool) -> Result<ModesC, String> {
        let (af, bf, free, n_tot, net, k0) =
            (&self.asm.a, &self.asm.b, &self.asm.free, self.asm.n_tot, self.asm.net, self.asm.k0);
        let n_dof = af.nrows();
        if k == 0 || n_dof == 0 {
            return Ok(ModesC {
                neff: Vec::new(),
                et: Vec::new(),
                phi: Vec::new(),
                et_left: Vec::new(),
                phi_left: Vec::new(),
                biorth_norms: Vec::new(),
                is_non_symmetric: self.asm.is_non_symmetric,
                et_bwd: Vec::new(),
                phi_bwd: Vec::new(),
                bwd_residuals: Vec::new(),
                residuals: Vec::new(),
                restarts: 0,
                matvecs: 0,
                converged: k == 0,
            });
        }

        let recover_u = |u_hat: &[C]| -> Vec<C> {
            let mut u: Vec<C> = u_hat.iter().zip(&self.d_diag).map(|(&z, &d)| z * d).collect();
            let nr = u.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt().max(1e-300);
            let inv = 1.0 / nr;
            for z in &mut u {
                *z *= inv;
            }
            u
        };
        let check_true_residual = |nf: C, u: &[C]| -> (Vec<C>, f64) {
            let beta = nf * k0;
            let lam = -(beta * beta);
            let ax = if let Some(a1f) = &self.asm.a1 {
                let a0u = af.matvec(u);
                let a1u = a1f.matvec(u);
                let jb = c(0.0, 1.0) * beta;
                a0u.into_iter().zip(a1u).map(|(x, y)| x + jb * y).collect::<Vec<C>>()
            } else {
                af.matvec(u)
            };
            let bx = bf.matvec(u);
            let res_num: f64 = ax.iter().zip(&bx).map(|(&a, &b)| (a - lam * b).norm_sqr()).sum::<f64>().sqrt();
            let norm_u: f64 = u.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt().max(1e-300);
            let res_true =
                res_num / ((self.norm_a0 + beta.norm() * self.norm_a1 + lam.norm() * self.norm_b) * norm_u + 1e-300);
            (bx, res_true)
        };

        let mut total_restarts = 0usize;
        let mut total_matvecs = 0usize;
        let mut solver_converged;
        let mut raw_modes: Vec<(C, Vec<C>, Vec<C>, f64)> = Vec::new();
        let n_target = self.n_target;

        match &mut self.backend {
            ModeComplexBackend::Empty => unreachable!(),
            ModeComplexBackend::Quadratic(qep_sess) => {
                let k_qep = k.clamp(1, (2 * n_dof).saturating_sub(1).max(1));
                let mut qep = qep_sess.solve(k_qep)?;
                total_restarts += qep.restarts;
                total_matvecs += qep.matvecs;
                if !qep.converged && qep.values.len() < k {
                    if let Ok(qep_loose) = qep_sess.solve_with_tol(k_qep, 1e-8) {
                        total_restarts += qep_loose.restarts;
                        total_matvecs += qep_loose.matvecs;
                        if qep_loose.values.len() > qep.values.len() || qep_loose.converged {
                            qep = qep_loose;
                        }
                    }
                }
                solver_converged = qep.converged;
                for (i, &nu) in qep.values.iter().enumerate() {
                    let u = recover_u(&qep.vectors[i]);
                    let (bx, res_true) = check_true_residual(nu, &u);
                    if res_true.is_finite() && res_true <= 1e-6 {
                        raw_modes.push((nu, u, bx, res_true));
                    }
                }
                // Targeted fixed-point fallback only if QEP returned no usable modes on an unusual pencil.
                if raw_modes.is_empty() && n_dof > 1 {
                    if let Some(ref a1_hat) = self.a1_hat_opt {
                        let sigma_hat = -(n_target * n_target);
                        let sign_re = if n_target.re < 0.0 { -1.0 } else { 1.0 };
                        let cmat0 = self.a0_hat.add_scaled(a1_hat, n_target);
                        let mut pairs = eigs_complex(&cmat0, &self.b_hat, sigma_hat, k, 1e-10, 400)?;
                        total_restarts += pairs.restarts;
                        total_matvecs += pairs.matvecs;
                        for i in 0..pairs.values.len() {
                            let pick = |z: C| -> C {
                                if z.re.abs() < 1e-9 * z.norm() {
                                    if z.im * sign_re > 0.0 {
                                        -z
                                    } else {
                                        z
                                    }
                                } else if z.re * sign_re < 0.0 {
                                    -z
                                } else {
                                    z
                                }
                            };
                            let mut nu = pick((-pairs.values[i]).sqrt());
                            if nu.re.abs() >= 0.1 * nu.im.abs() {
                                for _it in 0..4 {
                                    femcore::progress::check()?;
                                    let cmat = self.a0_hat.add_scaled(a1_hat, nu);
                                    let shift = -(nu * nu) + c(1e-7 * nu.norm_sqr().max(1.0), 0.0);
                                    let one = eigs_complex(&cmat, &self.b_hat, shift, 1, 1e-9, 400)?;
                                    total_restarts += one.restarts;
                                    total_matvecs += one.matvecs;
                                    let n_next = pick((-one.values[0]).sqrt());
                                    let change = (n_next - nu).norm() / nu.norm().max(1e-300);
                                    nu = n_next;
                                    pairs.vectors[i] = one.vectors[0].clone();
                                    if change < COUPLED_BETA_TOL {
                                        break;
                                    }
                                }
                            }
                            let u = recover_u(&pairs.vectors[i]);
                            let (bx, res_true) = check_true_residual(nu, &u);
                            if res_true.is_finite() && res_true <= 1e-6 {
                                raw_modes.push((nu, u, bx, res_true));
                            }
                        }
                        solver_converged = raw_modes.len() >= k && raw_modes.iter().take(k).all(|m| m.3 <= 1e-8);
                    }
                }
            }
            ModeComplexBackend::Linear(lin_sess) => {
                let sign_re = if n_target.re < 0.0 { -1.0 } else { 1.0 };
                let pairs = lin_sess.solve(k)?;
                total_restarts += pairs.restarts;
                total_matvecs += pairs.matvecs;
                solver_converged = pairs.converged;
                for (i, &lam_hat) in pairs.values.iter().enumerate() {
                    let mut nf = (-lam_hat).sqrt();
                    if nf.re * sign_re < 0.0 {
                        nf = -nf;
                    }
                    let u = recover_u(&pairs.vectors[i]);
                    let (bx, res_true) = check_true_residual(nf, &u);
                    if res_true.is_finite() && res_true <= 1e-6 {
                        raw_modes.push((nf, u, bx, res_true));
                    }
                }
            }
        }

        raw_modes.sort_by(|a, b| {
            let da = (a.0 - n_target).norm();
            let db = (b.0 - n_target).norm();
            da.total_cmp(&db).then_with(|| b.0.re.total_cmp(&a.0.re))
        });

        let mut bh_hat_opt: Option<CCsr> = None;
        let mut shared_fac_opt: Option<ShiftedFactorization<C>> = None;
        if compute_left && self.asm.is_non_symmetric {
            let bh_hat = conj_transpose_csr(&self.b_hat);
            if self.a1_hat_opt.is_none() {
                let ah_hat = conj_transpose_csr(&self.a0_hat);
                if let Ok(mut fac) = ShiftedFactorization::new(&ah_hat, Some(&bh_hat), Definiteness::General) {
                    fac.force_general_lu = true;
                    shared_fac_opt = Some(fac);
                }
            }
            bh_hat_opt = Some(bh_hat);
        }

        let mut neff = Vec::with_capacity(raw_modes.len());
        let mut et_all = Vec::with_capacity(raw_modes.len());
        let mut phi_all = Vec::with_capacity(raw_modes.len());
        let mut et_left_all = if compute_left { Vec::with_capacity(raw_modes.len()) } else { Vec::new() };
        let mut phi_left_all = if compute_left { Vec::with_capacity(raw_modes.len()) } else { Vec::new() };
        let mut biorth_all = if compute_left { Vec::with_capacity(raw_modes.len()) } else { Vec::new() };
        let mut res_all = Vec::with_capacity(raw_modes.len());

        for (nf, u, bx, res_true) in raw_modes {
            if compute_left {
                let (u_left, biorth_ip) = if self.asm.is_non_symmetric {
                    let u_hat: Vec<C> = u.iter().zip(&self.d_diag).map(|(&z, &d)| z / d).collect();
                    let lam_hat = -(nf * nf);
                    let eps_s = 1e-6 * lam_hat.norm().max(1.0);
                    let shift_hat = lam_hat + c(eps_s, eps_s);
                    let y_hat_res = if let Some(ref mut shared_fac) = shared_fac_opt {
                        left_inverse_iter_with_fac(shared_fac, bh_hat_opt.as_ref(), shift_hat.conj(), &u_hat, 3)
                    } else if let Some(ref a1_hat) = self.a1_hat_opt {
                        let cmat_hat = self.a0_hat.add_scaled(a1_hat, nf);
                        let ah_hat = conj_transpose_csr(&cmat_hat);
                        match ShiftedFactorization::new(&ah_hat, bh_hat_opt.as_ref(), Definiteness::General) {
                            Ok(mut fac) => {
                                left_inverse_iter_with_fac(&mut fac, bh_hat_opt.as_ref(), shift_hat.conj(), &u_hat, 3)
                            }
                            Err(e) => Err(e.to_string()),
                        }
                    } else {
                        Err("missing non-symmetric factorization".into())
                    };
                    let mut y: Vec<C> = match y_hat_res {
                        Ok(yh) => yh.into_iter().zip(&self.d_diag).map(|(z, &d)| z * d).collect(),
                        Err(_) => u.iter().map(|z| z.conj()).collect(),
                    };
                    let ip: C = y.iter().zip(&bx).map(|(&yi, &bxi)| yi.conj() * bxi).sum();
                    if ip.norm() > 1e-30 && ip.re.is_finite() && ip.im.is_finite() {
                        let scale_y = c(1.0, 0.0) / ip.conj();
                        for yi in &mut y {
                            *yi *= scale_y;
                        }
                        (y, c(1.0, 0.0))
                    } else {
                        (y, ip)
                    }
                } else {
                    let y: Vec<C> = u.iter().map(|z| z.conj()).collect();
                    let ip: C = u.iter().zip(&bx).map(|(&ui, &bxi)| ui * bxi).sum();
                    (y, ip)
                };
                let mut x_left = vec![c(0.0, 0.0); n_tot];
                for (a, &dof) in free.iter().enumerate() {
                    x_left[dof] = u_left[a];
                }
                et_left_all.push(x_left[..net].to_vec());
                phi_left_all.push(x_left[net..].iter().map(|v| *v / k0).collect::<Vec<C>>());
                biorth_all.push(biorth_ip);
            }

            neff.push(nf);
            res_all.push(res_true);
            let mut x = vec![c(0.0, 0.0); n_tot];
            for (a, &dof) in free.iter().enumerate() {
                x[dof] = u[a];
            }
            et_all.push(x[..net].to_vec());
            phi_all.push(x[net..].iter().map(|v| *v / k0).collect::<Vec<C>>());
        }

        let converged = if self.asm.a1.is_some() {
            solver_converged || (neff.len() >= k && res_all.iter().take(k).all(|&r| r.is_finite() && r <= 1e-8))
        } else {
            solver_converged
        };
        Ok(ModesC {
            neff,
            et: et_all,
            phi: phi_all,
            et_left: et_left_all,
            phi_left: phi_left_all,
            biorth_norms: biorth_all,
            is_non_symmetric: self.asm.is_non_symmetric,
            et_bwd: Vec::new(),
            phi_bwd: Vec::new(),
            bwd_residuals: Vec::new(),
            residuals: res_all,
            restarts: total_restarts,
            matvecs: total_matvecs,
            converged,
        })
    }

    /// Computes exact backward-propagating (`-beta`) eigenvectors for coupled reciprocal waveguides
    /// (`a1 != None && !is_non_symmetric`) by solving `P(+beta)^T w = P(-beta) w = 0` via shifted
    /// inverse iteration on transposed linear factors with zero extra eigensolves (`WS-4.1`).
    pub(crate) fn populate_backward_transpose(&self, modes: &mut ModesC) -> Result<(), String> {
        let Some(ref a1_hat) = self.a1_hat_opt else {
            return Ok(());
        };
        if self.asm.is_non_symmetric || modes.neff.is_empty() {
            return Ok(());
        }
        let (af, bf, free, n_tot, net, k0) =
            (&self.asm.a, &self.asm.b, &self.asm.free, self.asm.n_tot, self.asm.net, self.asm.k0);
        let n_dof = free.len();
        if n_dof == 0 {
            return Ok(());
        }
        let a1f = self.asm.a1.as_ref().ok_or("missing A1 for backward transpose solve")?;

        let bwd_true_residual = |nf: C, w_orig: &[C]| -> f64 {
            let beta_bwd = -nf * k0;
            let lam = -(beta_bwd * beta_bwd);
            let a0u = af.matvec(w_orig);
            let a1u = a1f.matvec(w_orig);
            let jb = c(0.0, 1.0) * beta_bwd;
            let bx = bf.matvec(w_orig);
            let res_num: f64 = a0u
                .into_iter()
                .zip(a1u)
                .zip(&bx)
                .map(|((a0i, a1i), &bi)| ((a0i + jb * a1i) - lam * bi).norm_sqr())
                .sum::<f64>()
                .sqrt();
            let norm_w = w_orig.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt().max(1e-300);
            res_num / ((self.norm_a0 + beta_bwd.norm() * self.norm_a1 + lam.norm() * self.norm_b) * norm_w + 1e-300)
        };

        let to_orig_unit = |w_hat: &[C]| -> Vec<C> {
            let mut w: Vec<C> = w_hat.iter().zip(&self.d_diag).map(|(&z, &d)| z * d).collect();
            let nr = w.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt().max(1e-300);
            let inv = 1.0 / nr;
            for z in &mut w {
                *z *= inv;
            }
            w
        };

        let m_count = modes.neff.len();
        modes.et_bwd = Vec::with_capacity(m_count);
        modes.phi_bwd = Vec::with_capacity(m_count);
        modes.bwd_residuals = Vec::with_capacity(m_count);

        let mut rhs_a1 = vec![c(0.0, 0.0); n_dof];
        let mut rhs_b = vec![c(0.0, 0.0); n_dof];
        let mut rhs = vec![c(0.0, 0.0); n_dof];
        let tmp_a1 = std::cell::RefCell::new(vec![c(0.0, 0.0); n_dof]);
        let tmp_b = std::cell::RefCell::new(vec![c(0.0, 0.0); n_dof]);

        for j in 0..m_count {
            let nu = modes.neff[j];
            let mut w_hat = Vec::with_capacity(n_dof);
            for (a, &dof) in free.iter().enumerate() {
                let u_val = if dof < net { modes.et[j][dof] } else { modes.phi[j][dof - net] * k0 };
                w_hat.push(u_val / self.d_diag[a]);
            }
            let w0_norm = w_hat.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt().max(1e-300);
            for z in &mut w_hat {
                *z /= w0_norm;
            }

            let scale = nu.norm().max(1.0);
            let min_gap =
                (0..m_count).filter(|&m| m != j).map(|m| (nu - modes.neff[m]).norm()).fold(f64::INFINITY, f64::min);
            let delta_mag = (1e-8 * scale).min(0.05 * min_gap).max(1e-11 * scale);
            let mut sigma_j = nu + c(delta_mag, 0.05 * delta_mag);

            let mut best_w_orig = to_orig_unit(&w_hat);
            let mut best_res = bwd_true_residual(nu, &best_w_orig);

            let build_rhs = |w_cur: &[C], r_a1: &mut [C], r_b: &mut [C], r_out: &mut [C]| {
                csr_transpose_spmv(a1_hat, w_cur, r_a1);
                csr_transpose_spmv(&self.b_hat, w_cur, r_b);
                let two_nu = c(2.0, 0.0) * nu;
                for i in 0..n_dof {
                    r_out[i] = r_a1[i] + two_nu * r_b[i];
                }
            };

            let vec_diff = |a: &[C], b: &[C]| -> f64 {
                let mut ip = c(0.0, 0.0);
                for (&x, &y) in a.iter().zip(b.iter()) {
                    ip += x * y.conj();
                }
                let ph = if ip.norm() > 1e-30 { ip / ip.norm() } else { c(1.0, 0.0) };
                a.iter().zip(b.iter()).map(|(&x, &y)| (x - ph * y).norm_sqr()).sum::<f64>().sqrt()
            };
            let mut prev_w_hat = w_hat.clone();

            if best_res > 1e-15 {
                if let ModeComplexBackend::Quadratic(ref qep) = self.backend {
                    if qep.has_factorization() && (sigma_j - qep.eff_sigma()).norm() <= 5e-3 * scale {
                        let pc = QepTransposePc(qep);
                        let mut z_buf = vec![c(0.0, 0.0); n_dof];
                        for _it in 0..4 {
                            femcore::progress::check().map_err(|_| "cancelled".to_string())?;
                            build_rhs(&w_hat, &mut rhs_a1, &mut rhs_b, &mut rhs);
                            let rhs_norm = rhs.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt().max(1e-300);
                            let mut gmres = Gmres::new(GmresOptions {
                                tol: Tolerances { rtol: 1e-13, atol: 1e-30 * rhs_norm, dtol: 1e4, max_it: 40 },
                                restart: 25,
                                side: PcSide::Right,
                                ..GmresOptions::default()
                            });
                            let op = FnOperator::new(n_dof, |x: &[C], y: &mut [C]| {
                                csr_transpose_spmv(&self.a0_hat, x, y);
                                let mut t1 = tmp_a1.borrow_mut();
                                let mut t2 = tmp_b.borrow_mut();
                                csr_transpose_spmv(a1_hat, x, &mut t1);
                                csr_transpose_spmv(&self.b_hat, x, &mut t2);
                                let s2 = sigma_j * sigma_j;
                                for i in 0..n_dof {
                                    y[i] += sigma_j * t1[i] + s2 * t2[i];
                                }
                            });
                            let _info = gmres.solve(&op, &pc, &rhs, &mut z_buf);
                            let zn = z_buf.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
                            if !(zn > 1e-300 && zn.is_finite()) {
                                break;
                            }
                            let inv = 1.0 / zn;
                            for i in 0..n_dof {
                                w_hat[i] = z_buf[i] * inv;
                            }
                            let step_chg = vec_diff(&w_hat, &prev_w_hat);
                            prev_w_hat.copy_from_slice(&w_hat);
                            let cand = to_orig_unit(&w_hat);
                            let r_cand = bwd_true_residual(nu, &cand);
                            if r_cand < best_res {
                                best_res = r_cand;
                                best_w_orig = cand;
                            }
                            if best_res <= 1e-15 && step_chg <= 1e-13 {
                                break;
                            }
                        }
                    }
                }
            }

            if best_res > 1e-14 {
                for attempt in 0..2 {
                    if attempt == 1 {
                        let d2 = (1e-9 * scale).min(0.05 * min_gap).max(1e-12 * scale);
                        sigma_j = nu + c(d2, 0.1 * d2);
                    }
                    let p_sig = self.a0_hat.add_scaled(a1_hat, sigma_j).add_scaled(&self.b_hat, sigma_j * sigma_j);
                    let mut fac_j = ShiftedFactorization::new(&p_sig, None, Definiteness::General)
                        .map_err(|e| format!("backward transpose sparse factorisation failed: {e}"))?;
                    fac_j.recovery = femcore::linalg::direct::SingularRecovery::PerturbShift;
                    fac_j.accept_perturbed_shift = true;
                    fac_j
                        .set_shift(c(0.0, 0.0))
                        .map_err(|e| format!("backward transpose shift factorisation failed: {e}"))?;
                    let mut w_cur = w_hat.clone();
                    let mut prev_cur = w_cur.clone();
                    let mut last_step_chg = f64::INFINITY;
                    for _it in 0..5 {
                        femcore::progress::check().map_err(|_| "cancelled".to_string())?;
                        build_rhs(&w_cur, &mut rhs_a1, &mut rhs_b, &mut rhs);
                        if fac_j.solve_transpose_block_in_place(&mut rhs, 1).is_err() {
                            break;
                        }
                        let rn = rhs.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
                        if !(rn > 1e-300 && rn.is_finite()) {
                            break;
                        }
                        let inv = 1.0 / rn;
                        for i in 0..n_dof {
                            w_cur[i] = rhs[i] * inv;
                        }
                        last_step_chg = vec_diff(&w_cur, &prev_cur);
                        prev_cur.copy_from_slice(&w_cur);
                        let cand = to_orig_unit(&w_cur);
                        let r_cand = bwd_true_residual(nu, &cand);
                        if r_cand < best_res {
                            best_res = r_cand;
                            best_w_orig = cand;
                            w_hat.copy_from_slice(&w_cur);
                        }
                        if best_res <= 1e-15 && last_step_chg <= 1e-13 {
                            break;
                        }
                    }
                    if best_res <= 1e-14 && last_step_chg <= 1e-12 {
                        break;
                    }
                }
            }

            if !(best_res.is_finite() && best_res <= 1e-6) {
                return Err(format!(
                    "coupled reciprocal backward transpose solve failed to converge for mode {}: residual {:.3e}",
                    j + 1,
                    best_res
                ));
            }
            let mut x_b = vec![c(0.0, 0.0); n_tot];
            for (a, &dof) in free.iter().enumerate() {
                x_b[dof] = best_w_orig[a];
            }
            modes.et_bwd.push(x_b[..net].to_vec());
            modes.phi_bwd.push(x_b[net..].iter().map(|v| *v / k0).collect());
            modes.bwd_residuals.push(best_res);
        }
        Ok(())
    }
}

/// Stage 2: the `k` eigenpairs nearest the complex effective index `n_target`, as effective indices, edge coefficients
/// and `phi = Ez / (j beta)`, sorted by closeness to it. Pairs the Krylov process could not converge are dropped.
pub fn solve_mode_pairs_complex(asm: &ModeAssemblyC, n_target: C, k: usize) -> Result<ModesC, String> {
    solve_mode_pairs_complex_with_left(asm, n_target, k, true)
}

fn solve_mode_pairs_complex_with_left(
    asm: &ModeAssemblyC,
    n_target: C,
    k: usize,
    compute_left: bool,
) -> Result<ModesC, String> {
    ModeComplexSession::new(asm, n_target)?.solve(k, compute_left)
}

/// Nodal magnitude fields of a complex mode, scaled to max |E| = 1, under wafer names: `|E|, |Exz|, |Ey|, Re Ex,
/// Re Ez, Re Ey` (real parts after rotating the phase so that the largest component is real).
pub fn mode_fields_complex(mesh: &Discretisation, modes: &ModesC, j: usize, freq: f64, order: usize) -> Vec<Field> {
    mode_fields_complex_cells(mesh, modes, j, freq, order).0
}

/// Stage 3: `mode_fields_complex` and, next to them, the complex components `Ex`, `Ez`, `Ey` (a.u.) and `Hx`, `Hz`, `Hy` (A/m)
/// at the local dofs of every cell, in the phase of the plot fields and with their scale.
pub fn mode_fields_complex_cells(
    mesh: &Discretisation,
    modes: &ModesC,
    j: usize,
    freq: f64,
    order: usize,
) -> (Vec<Field>, CellFields) {
    mode_fields_complex_cells_with_mu(mesh, modes, j, freq, order, None)
}

fn mode_fields_complex_cells_with_mu(
    mesh: &Discretisation,
    modes: &ModesC,
    j: usize,
    freq: f64,
    order: usize,
    mur: Option<&[f64]>,
) -> (Vec<Field>, CellFields) {
    let omega = (2.0 * std::f64::consts::PI * freq).max(1e-300);
    let k0 = omega / C0;
    let (nc, nloc) = (mesh.n_cells(), mesh.nloc(order));
    let geo = geometry(mesh);
    let cd = cell_data(mesh, order);
    let lam = local_bary(2, order);
    let nloc_e = if order == 1 { 3 } else { 8 };
    let mut w = vec![[0.0; 2]; nloc_e];
    let mut curl = vec![0.0; nloc_e];
    let mut ex = vec![c(0.0, 0.0); nc * nloc];
    let mut ey = vec![c(0.0, 0.0); nc * nloc];
    let mut ez = vec![c(0.0, 0.0); nc * nloc];
    let mut hx = vec![c(0.0, 0.0); nc * nloc];
    let mut hz = vec![c(0.0, 0.0); nc * nloc];
    let mut hy = vec![c(0.0, 0.0); nc * nloc];
    let beta = modes.neff[j] * k0;
    let jb = c(0.0, 1.0) * beta;
    let mut pd = Vec::new();
    for ci in 0..nc {
        let g = tri_g(&geo, ci);
        let gb = ci * 6;
        mesh.cell_dofs(ci, order, &mut pd);
        let mu_r = mur.map_or(1.0, |m| m[ci]);
        let inv_om_mu = 1.0 / (omega * MU0 * mu_r);
        for (a, l) in lam.iter().enumerate() {
            edge_basis(l, &g, &cd.sign[ci], order, &mut w, &mut curl);
            let (_, dn) = shape(l, order);
            let (mut x, mut y, mut curl_2d) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
            for s in 0..nloc_e {
                let cf = modes.et[j][cd.gdofs[ci][s]];
                x += cf * w[s][0];
                y += cf * w[s][1];
                curl_2d += cf * curl[s];
            }
            let (mut dphi_dx, mut dphi_dz) = (c(0.0, 0.0), c(0.0, 0.0));
            for b_i in 0..pd.len() {
                let pf = modes.phi[j][pd[b_i]];
                let mut gx = 0.0;
                let mut gz = 0.0;
                for k in 0..3 {
                    gx += dn[b_i * 3 + k] * geo.g[gb + k * 2];
                    gz += dn[b_i * 3 + k] * geo.g[gb + k * 2 + 1];
                }
                dphi_dx += pf * gx;
                dphi_dz += pf * gz;
            }
            let idx = ci * nloc + a;
            ex[idx] = x;
            ey[idx] = y;
            ez[idx] = jb * modes.phi[j][pd[a]];
            hx[idx] = beta * (y + dphi_dz) * inv_om_mu;
            hz[idx] = -beta * (x + dphi_dx) * inv_om_mu;
            hy[idx] = -c(0.0, 1.0) * curl_2d * inv_om_mu;
        }
    }
    let big =
        ex.iter()
            .chain(ey.iter())
            .chain(ez.iter())
            .cloned()
            .fold(c(0.0, 0.0), |m, z| if z.norm() > m.norm() { z } else { m });
    let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
    let n = mesh.n_dofs(order);
    let avg = |v: &[f64]| node_average(mesh, v, 1, order);
    let mag = |a: &[C]| -> Vec<f64> { a.iter().map(|z| z.norm()).collect() };
    let re = |a: &[C]| -> Vec<f64> { a.iter().map(|z| (*z * rot).re).collect() };
    let (axm, aym, azm) = (avg(&mag(&ex)), avg(&mag(&ey)), avg(&mag(&ez)));
    let etn: Vec<f64> = (0..nc * nloc).map(|i| (ex[i].norm_sqr() + ey[i].norm_sqr()).sqrt()).collect();
    let etn = avg(&etn);
    let _ = (axm, aym);
    let ezn = azm;
    let tot: Vec<f64> = (0..n).map(|i| etn[i].hypot(ezn[i])).collect();
    let s = 1.0 / tot.iter().cloned().fold(0.0, f64::max).max(1e-300);
    let f = |name: &str, v: Vec<f64>| Field::scalar(name, "a.u.", v.iter().map(|x| x * s).collect());
    let fh = |name: &str, v: Vec<f64>| Field::scalar(name, "A/m", v.iter().map(|x| x * s).collect());
    let (lat, nor, prop) = (local_component(0), local_component(1), local_component(2));
    let signed = |c: &[C], sign: f64| -> Vec<f64> { avg(&re(c)).iter().map(|x| x * sign).collect() };
    let mut cells = CellFields::new(mesh, order);
    for (comp, v, sign) in [(lat, &ex, lat.1), (nor, &ey, nor.1), (prop, &ez, prop.1)] {
        let rotated: Vec<C> = v.iter().map(|z| *z * rot * s * sign).collect();
        cells.push_complex(
            format!("E{}", comp.0),
            "a.u.",
            rotated.iter().map(|z| z.re).collect(),
            rotated.iter().map(|z| z.im).collect(),
        );
    }
    for (comp, v, sign) in [(lat, &hx, lat.1), (nor, &hz, nor.1), (prop, &hy, prop.1)] {
        let rotated: Vec<C> = v.iter().map(|z| *z * rot * s * sign).collect();
        cells.push_complex(
            format!("H{}", comp.0),
            "A/m",
            rotated.iter().map(|z| z.re).collect(),
            rotated.iter().map(|z| z.im).collect(),
        );
    }
    let hmag_c: Vec<f64> =
        (0..nc * nloc).map(|i| (hx[i].norm_sqr() + hy[i].norm_sqr() + hz[i].norm_sqr()).sqrt()).collect();
    let fields = vec![
        f("|E|", tot.clone()),
        f("|Exz|", etn),
        f(&format!("|E{}|", prop.0), ezn),
        f(&format!("Re E{}", lat.0), signed(&ex, lat.1)),
        f(&format!("Re E{}", nor.0), signed(&ey, nor.1)),
        f(&format!("Re E{}", prop.0), signed(&ez, prop.1)),
        fh("|H|", avg(&hmag_c)),
        fh(&format!("Re H{}", lat.0), signed(&hx, lat.1)),
        fh(&format!("Re H{}", nor.0), signed(&hz, nor.1)),
        fh(&format!("Re H{}", prop.0), signed(&hy, prop.1)),
    ];
    if let (Some(et_b), Some(phi_b)) = (modes.et_bwd.get(j), modes.phi_bwd.get(j)) {
        let mut ex_b = vec![c(0.0, 0.0); nc * nloc];
        let mut ey_b = vec![c(0.0, 0.0); nc * nloc];
        let mut ez_b = vec![c(0.0, 0.0); nc * nloc];
        let mut hx_b = vec![c(0.0, 0.0); nc * nloc];
        let mut hz_b = vec![c(0.0, 0.0); nc * nloc];
        let mut hy_b = vec![c(0.0, 0.0); nc * nloc];
        let beta_bwd = -beta;
        let jb_bwd = -jb;
        for ci in 0..nc {
            let g = tri_g(&geo, ci);
            let gb = ci * 6;
            mesh.cell_dofs(ci, order, &mut pd);
            let mu_r = mur.map_or(1.0, |m| m[ci]);
            let inv_om_mu = 1.0 / (omega * MU0 * mu_r);
            for (a, l) in lam.iter().enumerate() {
                edge_basis(l, &g, &cd.sign[ci], order, &mut w, &mut curl);
                let (_, dn) = shape(l, order);
                let (mut x, mut y, mut curl_2d) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
                for s_i in 0..nloc_e {
                    let cf = et_b[cd.gdofs[ci][s_i]];
                    x += cf * w[s_i][0];
                    y += cf * w[s_i][1];
                    curl_2d += cf * curl[s_i];
                }
                let (mut dphi_dx, mut dphi_dz) = (c(0.0, 0.0), c(0.0, 0.0));
                for b_i in 0..pd.len() {
                    let pf = phi_b[pd[b_i]];
                    let mut gx = 0.0;
                    let mut gz = 0.0;
                    for k in 0..3 {
                        gx += dn[b_i * 3 + k] * geo.g[gb + k * 2];
                        gz += dn[b_i * 3 + k] * geo.g[gb + k * 2 + 1];
                    }
                    dphi_dx += pf * gx;
                    dphi_dz += pf * gz;
                }
                let idx = ci * nloc + a;
                ex_b[idx] = x;
                ey_b[idx] = y;
                ez_b[idx] = jb_bwd * phi_b[pd[a]];
                hx_b[idx] = beta_bwd * (y + dphi_dz) * inv_om_mu;
                hz_b[idx] = -beta_bwd * (x + dphi_dx) * inv_om_mu;
                hy_b[idx] = -c(0.0, 1.0) * curl_2d * inv_om_mu;
            }
        }
        let big_b = ex_b.iter().chain(ey_b.iter()).chain(ez_b.iter()).cloned().fold(c(0.0, 0.0), |m, z| {
            if z.norm() > m.norm() {
                z
            } else {
                m
            }
        });
        let rot_b = if big_b.norm() > 0.0 { big_b.conj() / big_b.norm() } else { c(1.0, 0.0) };
        let azm_b = avg(&mag(&ez_b));
        let etn_b_raw: Vec<f64> = (0..nc * nloc).map(|i| (ex_b[i].norm_sqr() + ey_b[i].norm_sqr()).sqrt()).collect();
        let etn_b = avg(&etn_b_raw);
        let tot_b: Vec<f64> = (0..n).map(|i| etn_b[i].hypot(azm_b[i])).collect();
        let s_b = 1.0 / tot_b.iter().cloned().fold(0.0, f64::max).max(1e-300);
        for (comp, v, sign) in [(lat, &ex_b, lat.1), (nor, &ey_b, nor.1), (prop, &ez_b, prop.1)] {
            let rotated: Vec<C> = v.iter().map(|z| *z * rot_b * s_b * sign).collect();
            cells.push_complex(
                format!("E{}_bwd", comp.0),
                "a.u.",
                rotated.iter().map(|z| z.re).collect(),
                rotated.iter().map(|z| z.im).collect(),
            );
        }
        for (comp, v, sign) in [(lat, &hx_b, lat.1), (nor, &hz_b, nor.1), (prop, &hy_b, prop.1)] {
            let rotated: Vec<C> = v.iter().map(|z| *z * rot_b * s_b * sign).collect();
            cells.push_complex(
                format!("H{}_bwd", comp.0),
                "A/m",
                rotated.iter().map(|z| z.re).collect(),
                rotated.iter().map(|z| z.im).collect(),
            );
        }
    }
    (fields, cells)
}

/// Diagonalizes a real symmetric 3x3 matrix and returns sorted eigenvalues `[e_min, e_mid, e_max]`.
pub(crate) fn sym3x3_eigenvalues(m: &[[f64; 3]; 3]) -> [f64; 3] {
    let mut a = [
        [m[0][0], 0.5 * (m[0][1] + m[1][0]), 0.5 * (m[0][2] + m[2][0])],
        [0.5 * (m[0][1] + m[1][0]), m[1][1], 0.5 * (m[1][2] + m[2][1])],
        [0.5 * (m[0][2] + m[2][0]), 0.5 * (m[1][2] + m[2][1]), m[2][2]],
    ];
    let scale = a.iter().flatten().map(|x| x.abs()).fold(0.0_f64, f64::max).max(1e-300);
    for _ in 0..12 {
        let mut converged = true;
        for (p, q) in [(0usize, 1usize), (0, 2), (1, 2)] {
            let apq = a[p][q];
            if apq.abs() <= 1e-14 * scale {
                continue;
            }
            converged = false;
            let tau = (a[q][q] - a[p][p]) / (2.0 * apq);
            let t = if tau >= 0.0 {
                1.0 / (tau + (1.0 + tau * tau).sqrt())
            } else {
                -1.0 / (-tau + (1.0 + tau * tau).sqrt())
            };
            let c = 1.0 / (1.0 + t * t).sqrt();
            let s = t * c;
            let app = a[p][p];
            let aqq = a[q][q];
            a[p][p] = app - t * apq;
            a[q][q] = aqq + t * apq;
            a[p][q] = 0.0;
            a[q][p] = 0.0;
            let r = 3 - p - q;
            let arp = a[r][p];
            let arq = a[r][q];
            a[r][p] = c * arp - s * arq;
            a[p][r] = a[r][p];
            a[r][q] = s * arp + c * arq;
            a[q][r] = a[r][q];
        }
        if converged {
            break;
        }
    }
    let mut e = [a[0][0], a[1][1], a[2][2]];
    e.sort_by(|x, y| x.total_cmp(y));
    e
}

#[inline]
pub(crate) fn cell_dielectric_n_and_metal(eps_re: &[[f64; 3]; 3], mu_r: f64, hy: f64) -> (f64, bool) {
    let diag_min = eps_re[0][0].min(eps_re[1][1]).min(eps_re[2][2]);
    let eigs = sym3x3_eigenvalues(eps_re);
    let eps_max = eigs[2];
    if !diag_min.is_finite() || !eps_max.is_finite() || diag_min <= 0.0 || eps_max <= 0.0 {
        return (0.0, true);
    }
    let mu_eff = mu_r.max(0.0) * hy.max(1e-3);
    ((eps_max * mu_eff).sqrt(), false)
}

/// Shared cross-section cladding cutoff & core index bounds (`WS-3.1`, `WS-3.3`).
#[derive(Clone, Debug)]
pub(crate) struct CladdingCutoffInfo {
    pub n_clad_cutoff: f64,
    pub n_max_core: f64,
    pub cell_n_mat: Vec<f64>,
    pub cell_is_metal: Vec<bool>,
    domain_n_max: BTreeMap<i32, f64>,
    metal_domains: BTreeSet<i32>,
    isolated_wafers: BTreeSet<i32>,
}

impl CladdingCutoffInfo {
    #[inline]
    pub(crate) fn is_metal_domain(&self, dom: i32) -> bool {
        self.metal_domains.contains(&dom)
    }

    #[inline]
    pub(crate) fn domain_n(&self, dom: i32) -> f64 {
        self.domain_n_max.get(&dom).copied().unwrap_or(0.0)
    }

    #[inline]
    pub(crate) fn is_isolated_wafer(&self, dom: i32) -> bool {
        self.isolated_wafers.contains(&dom)
    }

    #[inline]
    pub(crate) fn is_core_cell(&self, ci: usize, dom: i32, is_pml: bool) -> bool {
        !is_pml
            && !self.cell_is_metal[ci]
            && !self.isolated_wafers.contains(&dom)
            && (self.n_clad_cutoff == 0.0 || self.cell_n_mat[ci] > self.n_clad_cutoff + 1e-4)
    }
}

pub(crate) fn compute_cladding_cutoff_core<FCell, FMat>(
    nc: usize,
    cell_labels: &[i32],
    pml_cells: &[bool],
    cladding_domains: &[i32],
    guided_domains: &[i32],
    cell_verts: FCell,
    cell_mat: FMat,
) -> CladdingCutoffInfo
where
    FCell: Fn(usize) -> Vec<u32>,
    FMat: Fn(usize) -> ([[f64; 3]; 3], f64, f64),
{
    let mut cell_n_mat = vec![0.0_f64; nc];
    let mut cell_is_metal = vec![false; nc];
    let mut domain_n_max: BTreeMap<i32, f64> = BTreeMap::new();
    let mut metal_domains: BTreeSet<i32> = BTreeSet::new();
    let mut any_metal = false;

    let mut edge_cells: HashMap<(u32, u32), (usize, Option<usize>)> = HashMap::with_capacity(nc.saturating_mul(2));
    for ci in 0..nc {
        let dom = cell_labels[ci];
        let (eps_re, mu_r, hy) = cell_mat(ci);
        let (nm, is_metal) = cell_dielectric_n_and_metal(&eps_re, mu_r, hy);
        cell_n_mat[ci] = nm;
        cell_is_metal[ci] = is_metal;
        if !pml_cells[ci] {
            if is_metal {
                any_metal = true;
                metal_domains.insert(dom);
            } else {
                let entry = domain_n_max.entry(dom).or_insert(0.0);
                if nm > *entry {
                    *entry = nm;
                }
            }
        }
        let vs = cell_verts(ci);
        let nv = vs.len();
        for e in 0..nv {
            let a = vs[e];
            let b = vs[(e + 1) % nv];
            let key = if a < b { (a, b) } else { (b, a) };
            edge_cells
                .entry(key)
                .and_modify(|slot| {
                    if slot.1.is_none() && slot.0 != ci {
                        slot.1 = Some(ci);
                    }
                })
                .or_insert((ci, None));
        }
    }

    let mut touches_outer: BTreeSet<i32> = BTreeSet::new();
    let mut phys_adj: BTreeMap<i32, BTreeSet<i32>> = BTreeMap::new();
    for &dom in domain_n_max.keys() {
        phys_adj.entry(dom).or_default();
    }
    for (_key, (c1, c2_opt)) in edge_cells {
        match c2_opt {
            None => {
                if !pml_cells[c1] {
                    touches_outer.insert(cell_labels[c1]);
                }
            }
            Some(c2) => {
                if pml_cells[c1] != pml_cells[c2] {
                    let phys = if pml_cells[c1] { c2 } else { c1 };
                    touches_outer.insert(cell_labels[phys]);
                } else if !pml_cells[c1] && !pml_cells[c2] {
                    let d1 = cell_labels[c1];
                    let d2 = cell_labels[c2];
                    if d1 != d2 && domain_n_max.contains_key(&d1) && domain_n_max.contains_key(&d2) {
                        phys_adj.entry(d1).or_default().insert(d2);
                        phys_adj.entry(d2).or_default().insert(d1);
                    }
                }
            }
        }
    }

    if domain_n_max.is_empty() {
        return CladdingCutoffInfo {
            n_clad_cutoff: 0.0,
            n_max_core: 1.0,
            cell_n_mat,
            cell_is_metal,
            domain_n_max,
            metal_domains,
            isolated_wafers: BTreeSet::new(),
        };
    }

    let mut n_min_all = f64::INFINITY;
    let mut n_max_all = 0.0_f64;
    for &n in domain_n_max.values() {
        n_min_all = n_min_all.min(n);
        n_max_all = n_max_all.max(n);
    }

    if !cladding_domains.is_empty() {
        let mut n_clad = 0.0_f64;
        for &d in cladding_domains {
            if let Some(&nd) = domain_n_max.get(&d) {
                n_clad = n_clad.max(nd);
            }
        }
        let mut n_core = 0.0_f64;
        for (&d, &nd) in &domain_n_max {
            if !cladding_domains.contains(&d) {
                n_core = n_core.max(nd);
            }
        }
        if n_core == 0.0 {
            n_core = n_max_all;
        }
        return CladdingCutoffInfo {
            n_clad_cutoff: n_clad,
            n_max_core: n_core,
            cell_n_mat,
            cell_is_metal,
            domain_n_max,
            metal_domains,
            isolated_wafers: BTreeSet::new(),
        };
    }

    if n_max_all - n_min_all <= 1e-4 {
        let n_clad = if any_metal { n_max_all } else { 0.0 };
        return CladdingCutoffInfo {
            n_clad_cutoff: n_clad,
            n_max_core: n_max_all,
            cell_n_mat,
            cell_is_metal,
            domain_n_max,
            metal_domains,
            isolated_wafers: BTreeSet::new(),
        };
    }

    let core_seeds: BTreeSet<i32> = if !guided_domains.is_empty() {
        guided_domains.iter().copied().filter(|d| domain_n_max.contains_key(d)).collect()
    } else {
        domain_n_max.keys().copied().filter(|d| !touches_outer.contains(d)).collect()
    };

    // Exclude deep high-index wafers isolated beneath contiguous lower-index cladding (e.g. Si wafer beneath SiO2/SiN).
    let mut isolated_wafers: BTreeSet<i32> = BTreeSet::new();
    if !core_seeds.is_empty() {
        for (&d, &nd) in &domain_n_max {
            if core_seeds.contains(&d) || !touches_outer.contains(&d) {
                continue;
            }
            let touches_core_seed = phys_adj.get(&d).is_some_and(|nbrs| nbrs.iter().any(|nb| core_seeds.contains(nb)));
            if touches_core_seed {
                continue;
            }
            let all_nbrs_strictly_lower = phys_adj.get(&d).is_some_and(|nbrs| {
                !nbrs.is_empty() && nbrs.iter().all(|nb| domain_n_max.get(nb).copied().unwrap_or(0.0) < nd - 1e-4)
            });
            let exists_lower_outer_clad = touches_outer
                .iter()
                .any(|&od| od != d && domain_n_max.get(&od).copied().is_some_and(|nod| nod < nd - 1e-4));
            if all_nbrs_strictly_lower && exists_lower_outer_clad {
                isolated_wafers.insert(d);
            }
        }
    }

    let mut n_core_eff = 0.0_f64;
    if !guided_domains.is_empty() {
        for &d in guided_domains {
            if let Some(&nd) = domain_n_max.get(&d) {
                n_core_eff = n_core_eff.max(nd);
            }
        }
    }
    if n_core_eff == 0.0 {
        for (&d, &nd) in &domain_n_max {
            if !isolated_wafers.contains(&d) {
                n_core_eff = n_core_eff.max(nd);
            }
        }
    }
    if n_core_eff == 0.0 {
        n_core_eff = n_max_all;
    }

    let mut n_ext_clad = 0.0_f64;
    for &d in &touches_outer {
        if isolated_wafers.contains(&d) || (!guided_domains.is_empty() && guided_domains.contains(&d)) {
            continue;
        }
        if let Some(&nd) = domain_n_max.get(&d) {
            if nd < n_core_eff - 1e-4 {
                n_ext_clad = n_ext_clad.max(nd);
            }
        }
    }
    let n_clad_cutoff = if n_ext_clad > 0.0 {
        n_ext_clad
    } else {
        domain_n_max
            .iter()
            .filter(|&(&d, &nd)| !isolated_wafers.contains(&d) && nd < n_core_eff - 1e-4)
            .map(|(_, &nd)| nd)
            .fold(0.0_f64, f64::max)
    };

    CladdingCutoffInfo {
        n_clad_cutoff,
        n_max_core: n_core_eff,
        cell_n_mat,
        cell_is_metal,
        domain_n_max,
        metal_domains,
        isolated_wafers,
    }
}

pub(crate) fn compute_cladding_cutoff_simplex(
    mesh: &Discretisation,
    problem: &Problem,
) -> Result<CladdingCutoffInfo, String> {
    let nc = mesh.n_cells();
    let tens_re: Vec<[[f64; 3]; 3]> = problem.cell_complex_permittivity(mesh)?.into_iter().map(|(re, _)| re).collect();
    let mur = problem.materials.cell_values(mesh, "mu_r", Some(1.0))?;
    let pml_cells: Vec<bool> =
        (0..nc).map(|ci| problem.materials.pml.get(&mesh.cell_labels[ci]).is_some_and(Pml::is_active)).collect();
    let clad = problem.cladding_domains.as_deref().unwrap_or(&[]);
    Ok(compute_cladding_cutoff_core(
        nc,
        &mesh.cell_labels,
        &pml_cells,
        clad,
        &problem.guided_domains,
        |ci| mesh.cell(ci).to_vec(),
        |ci| {
            let hy = problem.bend_radius.map_or(1.0, |r| {
                let cv = mesh.cell(ci);
                let xc =
                    (mesh.point(cv[0] as usize)[0] + mesh.point(cv[1] as usize)[0] + mesh.point(cv[2] as usize)[0])
                        / 3.0;
                (1.0 + xc / r).max(1e-3)
            });
            (tens_re[ci], mur[ci], hy)
        },
    ))
}

pub(crate) fn compute_cladding_cutoff_mixed(
    mesh: &MixedDiscretisation,
    problem: &Problem,
    mats: &MixedCellMaterials,
) -> CladdingCutoffInfo {
    let nc = mesh.n_cells();
    let pml_cells: Vec<bool> =
        (0..nc).map(|ci| problem.materials.pml.get(&mesh.cell_labels[ci]).is_some_and(Pml::is_active)).collect();
    let clad = problem.cladding_domains.as_deref().unwrap_or(&[]);
    compute_cladding_cutoff_core(
        nc,
        &mesh.cell_labels,
        &pml_cells,
        clad,
        &problem.guided_domains,
        |ci| mesh.cell(ci).to_vec(),
        |ci| {
            let hy = problem.bend_radius.map_or(1.0, |r| {
                let cv = mesh.cell(ci);
                let xc = cv.iter().map(|&v| mesh.point(v as usize)[0]).sum::<f64>() / (cv.len().max(1) as f64);
                (1.0 + xc / r).max(1e-3)
            });
            (*mats.eps_phys_re.get_cell(&mesh.cell_labels, ci), *mats.mur_phys.get_cell(&mesh.cell_labels, ci), hy)
        },
    )
}

pub(crate) fn mode_confinement_label(
    neff_re: f64,
    neff_im: f64,
    cutoff: &CladdingCutoffInfo,
    domain_shares: &[(i32, f64)],
) -> &'static str {
    let norm = neff_re.hypot(neff_im).max(1e-30);
    let is_evanescent = neff_re.abs() < 1e-5 * norm || neff_im.abs() > 20.0 * neff_re.abs();
    if is_evanescent {
        return "evanescent";
    }
    if cutoff.n_clad_cutoff > 0.0 {
        if neff_re.abs() <= cutoff.n_clad_cutoff + 1e-4 {
            return "cladding_box";
        }
        let has_core_domains = cutoff.n_max_core > cutoff.n_clad_cutoff + 1e-4;
        if has_core_domains {
            let core_share: f64 = domain_shares
                .iter()
                .filter(|&&(d, _)| {
                    !cutoff.is_metal_domain(d)
                        && !cutoff.is_isolated_wafer(d)
                        && cutoff.domain_n(d) > cutoff.n_clad_cutoff + 1e-4
                })
                .map(|&(_, s)| s)
                .sum();
            if core_share < 0.15 {
                return "cladding_box";
            }
        }
    }
    "guided"
}

pub(crate) fn resolve_guided_filter(
    problem: &Problem,
    cutoff: &CladdingCutoffInfo,
    n_target: f64,
    evanescent: bool,
) -> (f64, Option<f64>, Option<f64>) {
    let mut eff_target = n_target;
    if problem.guided_only && !evanescent && (n_target - 1.0).abs() <= 1e-12 && cutoff.n_max_core > 1.0 + 1e-4 {
        eff_target = cutoff.n_max_core;
    }
    let (min_neff, max_neff) = if eff_target < 0.0 {
        let max_n = problem.max_neff.or(if problem.guided_only && cutoff.n_clad_cutoff > 0.0 {
            Some(-(cutoff.n_clad_cutoff + 1e-4))
        } else {
            None
        });
        (problem.min_neff, max_n)
    } else {
        let min_n = problem.min_neff.or(if problem.guided_only && cutoff.n_clad_cutoff > 0.0 {
            Some(cutoff.n_clad_cutoff + 1e-4)
        } else {
            None
        });
        (min_n, problem.max_neff)
    };
    (eff_target, min_neff, max_neff)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn push_waveguide_cutoff_and_warnings(
    problem: &Problem,
    cutoff: &CladdingCutoffInfo,
    requested_n_modes: usize,
    neff: &[(f64, f64)],
    mode_metrics: &[WaveguideModeMetrics],
    scalars: &mut Vec<(String, Scalar)>,
    mode_scalars: &mut Vec<nyx_physics::ModeScalarMeta>,
    log: &mut Vec<String>,
    diag: &mut crate::diag::EmsDiag,
) {
    scalars.push(("cladding_n_eff_cutoff".into(), Scalar::Num(cutoff.n_clad_cutoff)));
    for (j, &(re, im)) in neff.iter().enumerate() {
        let shares = mode_metrics.get(j).map_or(&[][..], |m| &m.domain_shares);
        let label = mode_confinement_label(re, im, cutoff, shares);
        nyx_physics::push_mode_scalar(
            scalars,
            mode_scalars,
            j,
            "confinement",
            "",
            format!("confinement {}", j + 1),
            Scalar::Text(label.into()),
        );
    }
    let guided_filter_active = problem.guided_only || problem.min_neff.is_some() || problem.max_neff.is_some();
    if guided_filter_active {
        if neff.is_empty() {
            let msg = format!(
                "no guided modes survived cutoff filter (cladding_n_eff_cutoff = {:.6}, min_neff = {:?}, max_neff = {:?})",
                cutoff.n_clad_cutoff, problem.min_neff, problem.max_neff
            );
            log.push(format!("warning [no_guided_modes_above_cutoff]: {msg}"));
            diag.push_warning("no_guided_modes_above_cutoff", DiagnosticSeverity::Warning, &msg);
        } else if neff.len() < requested_n_modes {
            let msg = format!(
                "fewer guided modes than requested: returned {} of {} mode(s) above cladding cutoff ({:.6})",
                neff.len(),
                requested_n_modes,
                cutoff.n_clad_cutoff
            );
            log.push(format!("warning [fewer_guided_modes_than_requested]: {msg}"));
            diag.push_warning("fewer_guided_modes_than_requested", DiagnosticSeverity::Warning, &msg);
        }
    }
}

const COMPLEX_MODE_RESIDUAL_REJECT: f64 = 1e-6;

struct PrunedComplexModesInfo {
    dropped_unconverged: usize,
    worst_dropped_residual: f64,
}

fn retain_complex_mode_indices(modes: &mut ModesC, mode_metrics: &mut Vec<WaveguideModeMetrics>, keep: &[usize]) {
    modes.neff = keep.iter().map(|&i| modes.neff[i]).collect();
    modes.et = keep.iter().map(|&i| modes.et[i].clone()).collect();
    modes.phi = keep.iter().map(|&i| modes.phi[i].clone()).collect();
    if !modes.et_left.is_empty() {
        modes.et_left = keep.iter().map(|&i| modes.et_left[i].clone()).collect();
    }
    if !modes.phi_left.is_empty() {
        modes.phi_left = keep.iter().map(|&i| modes.phi_left[i].clone()).collect();
    }
    if !modes.biorth_norms.is_empty() {
        modes.biorth_norms = keep.iter().map(|&i| modes.biorth_norms[i]).collect();
    }
    modes.residuals = keep.iter().map(|&i| modes.residuals[i]).collect();
    *mode_metrics = keep
        .iter()
        .map(|&i| {
            std::mem::replace(
                &mut mode_metrics[i],
                WaveguideModeMetrics { vg: 0.0, comp_shares: [0.0; 3], domain_shares: Vec::new(), layer_fraction: 1.0 },
            )
        })
        .collect();
}

fn record_complex_mode_prune_diag(
    modes: &ModesC,
    prune: &PrunedComplexModesInfo,
    diag: &mut crate::diag::EmsDiag,
    log: &mut Vec<String>,
) {
    if prune.dropped_unconverged > 0 {
        let sev = if modes.neff.is_empty() { DiagnosticSeverity::Error } else { DiagnosticSeverity::Warning };
        let msg = format!(
            "dropped {} unconverged mode estimate(s) with residual > {COMPLEX_MODE_RESIDUAL_REJECT:.0e} (worst residual = {:.3e})",
            prune.dropped_unconverged, prune.worst_dropped_residual
        );
        log.push(format!("warning [unconverged_modes_dropped]: {msg}"));
        diag.push_warning("unconverged_modes_dropped", sev, &msg);
    }
    let kept_converged = !modes.residuals.is_empty()
        && modes.residuals.iter().all(|&r| r.is_finite() && r <= COMPLEX_MODE_RESIDUAL_REJECT);
    let diag_converged = if modes.neff.is_empty() && prune.dropped_unconverged > 0 {
        false
    } else if prune.dropped_unconverged > 0 {
        kept_converged
    } else {
        modes.converged
    };
    diag.record_mode_residuals("shift_invert_complex", modes.residuals.clone(), diag_converged, Some(modes.restarts));
}

#[allow(clippy::too_many_arguments)]
fn solve_modes_with_pml_expansion<F>(
    asm: &ModeAssemblyC,
    target: C,
    n_modes: usize,
    has_pml: bool,
    guided_filter_active: bool,
    min_neff: Option<f64>,
    max_neff: Option<f64>,
    mut compute_metrics: F,
) -> Result<(ModesC, Vec<WaveguideModeMetrics>, PrunedComplexModesInfo), String>
where
    F: FnMut(&ModesC) -> Result<Vec<WaveguideModeMetrics>, String>,
{
    let max_dof = asm.a.nrows().saturating_sub(1).max(1);
    let min_ask = n_modes.min(max_dof);
    let need_expansion = has_pml || guided_filter_active;
    let cap = (n_modes * 4).max(n_modes + 16).min(max_dof).max(min_ask);
    let mut n_ask = if need_expansion { (n_modes + 4).min(cap).max(min_ask) } else { min_ask };
    let mut sess = ModeComplexSession::new(asm, target)?;
    let mut modes = sess.solve(n_ask, false)?;
    let mut mode_metrics = compute_metrics(&modes)?;
    let res_ok = |r: f64| r.is_finite() && r <= COMPLEX_MODE_RESIDUAL_REJECT;
    let filter_pass = |i: usize, m: &ModesC, met: &[WaveguideModeMetrics]| {
        (!has_pml || met[i].layer_fraction < 0.25)
            && min_neff.is_none_or(|mn| m.neff[i].re >= mn)
            && max_neff.is_none_or(|mx| m.neff[i].re <= mx)
    };
    if need_expansion && !modes.neff.is_empty() {
        let keep_indices = |m: &ModesC, met: &[WaveguideModeMetrics]| -> Vec<usize> {
            (0..m.neff.len())
                .filter(|&i| res_ok(m.residuals.get(i).copied().unwrap_or(0.0)) && filter_pass(i, m, met))
                .take(n_modes)
                .collect()
        };
        let mut keep = keep_indices(&modes, &mode_metrics);
        while keep.len() < n_modes && n_ask < cap && modes.neff.len() >= n_ask {
            let next_ask = (n_ask * 2).min(cap);
            if next_ask <= n_ask {
                break;
            }
            n_ask = next_ask;
            modes = sess.solve(n_ask, false)?;
            mode_metrics = compute_metrics(&modes)?;
            keep = keep_indices(&modes, &mode_metrics);
        }
        let mut dropped_unconverged = 0usize;
        let mut worst_dropped_residual = 0.0_f64;
        for i in 0..modes.neff.len() {
            let r = modes.residuals.get(i).copied().unwrap_or(0.0);
            if !res_ok(r) && (filter_pass(i, &modes, &mode_metrics) || !guided_filter_active) {
                dropped_unconverged += 1;
                if !r.is_finite() {
                    worst_dropped_residual = f64::INFINITY;
                } else if worst_dropped_residual.is_finite() {
                    worst_dropped_residual = worst_dropped_residual.max(r);
                }
            }
        }
        if !keep.is_empty() || guided_filter_active {
            retain_complex_mode_indices(&mut modes, &mut mode_metrics, &keep);
        } else {
            let conv_keep: Vec<usize> = (0..modes.neff.len())
                .filter(|&i| res_ok(modes.residuals.get(i).copied().unwrap_or(0.0)))
                .take(n_modes)
                .collect();
            retain_complex_mode_indices(&mut modes, &mut mode_metrics, &conv_keep);
        }
        if asm.a1.is_some() && !asm.is_non_symmetric && !modes.neff.is_empty() {
            sess.populate_backward_transpose(&mut modes)?;
        }
        return Ok((modes, mode_metrics, PrunedComplexModesInfo { dropped_unconverged, worst_dropped_residual }));
    }
    let mut dropped_unconverged = 0usize;
    let mut worst_dropped_residual = 0.0_f64;
    let mut conv_keep = Vec::with_capacity(modes.neff.len());
    for i in 0..modes.neff.len() {
        let r = modes.residuals.get(i).copied().unwrap_or(0.0);
        if res_ok(r) {
            if conv_keep.len() < n_modes {
                conv_keep.push(i);
            }
        } else {
            dropped_unconverged += 1;
            if !r.is_finite() {
                worst_dropped_residual = f64::INFINITY;
            } else if worst_dropped_residual.is_finite() {
                worst_dropped_residual = worst_dropped_residual.max(r);
            }
        }
    }
    if dropped_unconverged > 0 || conv_keep.len() < modes.neff.len() {
        retain_complex_mode_indices(&mut modes, &mut mode_metrics, &conv_keep);
    }
    if asm.a1.is_some() && !asm.is_non_symmetric && !modes.neff.is_empty() {
        sess.populate_backward_transpose(&mut modes)?;
    }
    Ok((modes, mode_metrics, PrunedComplexModesInfo { dropped_unconverged, worst_dropped_residual }))
}

/// The modes of a `Modes` study in the complex solver: absorbing layers, lossy or complex materials, a crystal tilted against the guide.
pub fn solve_waveguide_complex(mesh: &Discretisation, problem: &Problem) -> Result<SolveResult, String> {
    if mesh.has_curved() {
        return Err(
            "curved meshes are not supported by simplex 2D complex mode kernels; use mixed/isoparametric path or a straight mesh"
                .into(),
        );
    }
    let t0 = Instant::now();
    let Study::Modes { freq, n_target, evanescent, n_modes } = problem.study.clone() else {
        return Err("mode analysis needs a Modes study".into());
    };
    if freq <= 0.0 || n_modes < 1 {
        return Err("frequency must be positive and at least one mode is needed".into());
    }
    let prob_eff;
    let problem = if problem.materials.has_conductive_loss() {
        prob_eff = problem.with_conductive_loss_at(freq);
        &prob_eff
    } else {
        problem
    };
    let (eps, mu) = cell_materials(mesh, &problem.materials)?;
    let pml_table = EmPmlTable::from_simplex(mesh, &problem.materials, freq, true, false);
    let needs_quad_pml = pml_table.has_any()
        && problem.materials.pml.values().any(|p| {
            p.is_active()
                && (p.coord != femcore::props::PmlCoord::Cartesian
                    || p.bounds.is_some()
                    || p.auto_scale
                    || matches!(p.stabilization, femcore::props::PmlStabilization::Mpml { ratio } if ratio != 0.0)
                    || p.profile != femcore::props::PmlProfile::KappaPolynomial { kappa_max: 1.0 })
        });
    let cutoff = compute_cladding_cutoff_simplex(mesh, problem)?;
    let (eff_n_target, min_neff, max_neff) = resolve_guided_filter(problem, &cutoff, n_target, evanescent);
    let guided_filter_active = problem.guided_only || min_neff.is_some() || max_neff.is_some();
    let target = if evanescent { c(0.0, eff_n_target) } else { c(eff_n_target, 0.0) };
    let has_pml = pml_table.has_any();
    let asm = if needs_quad_pml || problem.has_cell_material_perturbation() || problem.bend_radius.is_some() {
        assemble_modes_complex_quad_pml(mesh, problem, freq, &pml_table)?
    } else if problem.pec.is_empty()
        && problem.surface_impedance.is_empty()
        && problem.sheet_2d.is_empty()
        && problem.pmc.is_empty()
        && problem.open.is_empty()
        && problem.symmetry == Symmetry::None
    {
        let (ep_loc, mu_loc) = femcore::optical::cell_materials(mesh, &problem.materials)?;
        assemble_modes_complex(mesh, freq, &ep_loc, &mu_loc, problem.order)?
    } else {
        assemble_modes_complex_with_bcs_and_symmetry_and_sheets_with_temp_and_open(
            mesh,
            freq,
            &eps,
            &mu,
            problem.order,
            &problem.pec,
            &problem.surface_impedance,
            &problem.sheet_2d,
            problem.imported_potential.as_deref(),
            problem.sheet2d_temperature(),
            problem.cell_temperatures.as_deref(),
            &problem.pmc,
            &problem.open,
            problem.symmetry,
        )?
    };
    let (modes, mode_metrics, prune) = solve_modes_with_pml_expansion(
        &asm,
        target,
        n_modes,
        has_pml,
        guided_filter_active,
        min_neff,
        max_neff,
        |m| compute_waveguide_2d_metrics(mesh, problem, freq, &m.neff, &m.et, &m.phi),
    )?;
    let mut solutions = vec![];
    let mut scalars = vec![];
    let mut mode_scalars = vec![];
    let q_opt_modes = if problem.has_loss() && !modes.neff.is_empty() {
        Some(crate::heat_source::compute_2d_waveguide_heat_source_simplex(
            mesh,
            problem,
            freq,
            &modes.neff,
            &modes.et,
            &modes.phi,
        )?)
    } else {
        None
    };
    let mur_phys = problem.materials.cell_values(mesh, "mu_r", Some(1.0))?;
    for j in 0..modes.neff.len() {
        let z = modes.neff[j];
        let txt = format!("{:.6} {:+.3e}i", z.re, z.im);
        let (mut fields, cell_fields) =
            mode_fields_complex_cells_with_mu(mesh, &modes, j, freq, problem.order, Some(&mur_phys));
        if let Some(ref qs) = q_opt_modes {
            fields.push(Field::scalar("Q_opt", "W/m^3", qs[j].0.clone()));
        }
        solutions.push(Solution {
            label: format!("mode {}: neff = {txt}", j + 1),
            fields,
            cell_fields: cell_fields_of(&cell_fields),
            eigenvalue: Some([z.re, z.im]),
            ..Default::default()
        });
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "neff",
            "",
            format!("neff {}", j + 1),
            Scalar::Text(txt),
        );
        let q = if z.im.abs() > 0.0 && z.re > 0.0 { z.re / (2.0 * z.im.abs()) } else { f64::INFINITY };
        if q.is_finite() {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "Q",
                "",
                format!("Q {} = Re/(2|Im|) of neff", j + 1),
                Scalar::Num(q),
            );
        }
        mode_metrics[j].push_scalars(j + 1, &mut scalars, &mut mode_scalars);
    }
    let mut log = vec!["complex mode analysis (PML or complex materials)".to_string()];
    if let Some(r_bend) = problem.bend_radius {
        log.push(format!("conformal cylindrical bend metric active (R_bend = {r_bend:.6e} m)"));
        scalars.push(("bend_radius (m)".into(), Scalar::Num(r_bend)));
    }
    if !modes.converged {
        log.push("warning: the eigensolver did not converge every mode to the requested tolerance".into());
    }
    if !modes.bwd_residuals.is_empty() {
        let max_bwd_res = modes.bwd_residuals.iter().copied().fold(0.0_f64, f64::max);
        log.push(format!(
            "coupled reciprocal backward transpose solve P(+beta)^T w = 0: max residual = {max_bwd_res:.2e} (0 extra eigensolves)"
        ));
    }
    scalars.push(("freq (Hz)".into(), Scalar::Num(freq)));
    scalars.push(crate::optical::mode_frame(problem).scalar());
    let mut diag = crate::diag::EmsDiag::new("shift_invert_complex");
    let neff_pairs: Vec<(f64, f64)> = modes.neff.iter().map(|z| (z.re, z.im)).collect();
    push_waveguide_cutoff_and_warnings(
        problem,
        &cutoff,
        n_modes,
        &neff_pairs,
        &mode_metrics,
        &mut scalars,
        &mut mode_scalars,
        &mut log,
        &mut diag,
    );
    record_complex_mode_prune_diag(&modes, &prune, &mut diag, &mut log);
    let (diagnostics, error_budget) = diag.finish();
    let result = SolveResult {
        physics: "ems".into(),
        study: "modes".into(),
        order: problem.order as u8,
        dim: 2,
        solutions,
        scalars,
        mode_scalars,
        log,
        seconds: t0.elapsed().as_secs_f64(),
        dofs: mesh.n_dofs(problem.order),
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    };
    Ok(result)
}

/// Polarization classification of a 2D waveguide eigenmode from its `Ex`, `Ey`, `Ez` energy shares.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum WaveguideModeClass {
    QuasiTe,
    QuasiTm,
    Longitudinal,
    Hybrid,
}

impl WaveguideModeClass {
    /// Canonical human-readable label (`"quasi-TE"`, `"quasi-TM"`, `"longitudinal"`, or `"hybrid"`).
    pub fn as_str(self) -> &'static str {
        match self {
            Self::QuasiTe => "quasi-TE",
            Self::QuasiTm => "quasi-TM",
            Self::Longitudinal => "longitudinal",
            Self::Hybrid => "hybrid",
        }
    }
}

/// Classifies a 2D waveguide mode from its `[Ex, Ey, Ez]` non-PML electric-energy shares.
pub fn classify_mode_class(comp_shares: [f64; 3]) -> WaveguideModeClass {
    let [ex, ey, ez] = comp_shares;
    let trans_tot = ex + ez;
    if ey >= 0.5 && ey >= ex && ey >= ez {
        WaveguideModeClass::Longitudinal
    } else if trans_tot > 0.0 && ex / trans_tot >= 0.65 && ex >= ey {
        WaveguideModeClass::QuasiTe
    } else if trans_tot > 0.0 && ez / trans_tot >= 0.65 && ez >= ey {
        WaveguideModeClass::QuasiTm
    } else {
        WaveguideModeClass::Hybrid
    }
}

/// Poynting group velocity / group index and non-PML electric energy shares for a 2D waveguide mode.
pub(crate) struct WaveguideModeMetrics {
    pub vg: f64,
    pub comp_shares: [f64; 3],
    pub domain_shares: Vec<(i32, f64)>,
    pub layer_fraction: f64,
}

impl WaveguideModeMetrics {
    pub fn push_scalars(
        &self,
        mode_num: usize,
        scalars: &mut Vec<(String, Scalar)>,
        mode_scalars: &mut Vec<nyx_physics::ModeScalarMeta>,
    ) {
        let mode_index = mode_num.saturating_sub(1);
        nyx_physics::push_mode_scalar(
            scalars,
            mode_scalars,
            mode_index,
            "v_g",
            "m/s",
            format!("v_g {mode_num} (m/s)"),
            Scalar::Num(self.vg),
        );
        if self.vg.abs() > 1e-9 * C0 {
            nyx_physics::push_mode_scalar(
                scalars,
                mode_scalars,
                mode_index,
                "n_g",
                "",
                format!("n_g {mode_num}"),
                Scalar::Num(C0 / self.vg),
            );
        }
        nyx_physics::push_mode_scalar(
            scalars,
            mode_scalars,
            mode_index,
            "Ex share",
            "",
            format!("Ex share {mode_num}"),
            Scalar::Num(self.comp_shares[0]),
        );
        nyx_physics::push_mode_scalar(
            scalars,
            mode_scalars,
            mode_index,
            "Ey share",
            "",
            format!("Ey share {mode_num}"),
            Scalar::Num(self.comp_shares[1]),
        );
        nyx_physics::push_mode_scalar(
            scalars,
            mode_scalars,
            mode_index,
            "Ez share",
            "",
            format!("Ez share {mode_num}"),
            Scalar::Num(self.comp_shares[2]),
        );
        nyx_physics::push_mode_scalar(
            scalars,
            mode_scalars,
            mode_index,
            "mode class",
            "",
            format!("mode class {mode_num}"),
            Scalar::Text(classify_mode_class(self.comp_shares).as_str().into()),
        );
        for &(label, share) in &self.domain_shares {
            nyx_physics::push_mode_scalar(
                scalars,
                mode_scalars,
                mode_index,
                "share in domain",
                "",
                format!("share in domain {label} {mode_num}"),
                Scalar::Num(share),
            );
        }
        nyx_physics::push_mode_scalar(
            scalars,
            mode_scalars,
            mode_index,
            "layer fraction",
            "",
            format!("layer fraction {mode_num}"),
            Scalar::Num(self.layer_fraction),
        );
    }
}

/// Evaluates `P_y`, dispersive `U_EM`, `v_g`, `n_g`, component shares (`Ex`, `Ey`, `Ez`), domain shares,
/// and PML `layer fraction` at `quad_rule(2, 4)` using unstretched physical `eps_r`, `d(omega eps_r)/domega`, and `mu_r`.
pub(crate) fn compute_waveguide_2d_metrics(
    mesh: &Discretisation,
    problem: &Problem,
    freq: f64,
    neff: &[C],
    et: &[Vec<C>],
    phi: &[Vec<C>],
) -> Result<Vec<WaveguideModeMetrics>, String> {
    let n_modes = neff.len();
    if n_modes == 0 {
        return Ok(Vec::new());
    }
    let omega = (2.0 * std::f64::consts::PI * freq).max(1e-300);
    let k0 = omega / C0;
    let eps_phys_re: Vec<femcore::material::M3> =
        problem.cell_complex_permittivity(mesh)?.into_iter().map(|(re, _)| re).collect();
    let d_omega_eps = problem.cell_d_omega_eps(mesh)?;
    let mur_phys = problem.materials.cell_values(mesh, "mu_r", Some(1.0))?;
    let pml_cells: Vec<bool> = (0..mesh.n_cells())
        .map(|ci| problem.materials.pml.get(&mesh.cell_labels[ci]).is_some_and(Pml::is_active))
        .collect();
    let any_pml = pml_cells.iter().any(|&p| p);
    let mut domains: Vec<i32> =
        (0..mesh.n_cells()).filter(|&ci| !pml_cells[ci]).map(|ci| mesh.cell_labels[ci]).collect();
    domains.sort_unstable();
    domains.dedup();
    let cell_dom_idx: Vec<usize> = (0..mesh.n_cells())
        .map(|ci| {
            if pml_cells[ci] {
                usize::MAX
            } else {
                domains.binary_search(&mesh.cell_labels[ci]).unwrap_or(usize::MAX)
            }
        })
        .collect();

    let geo = geometry(mesh);
    let cd = cell_data(mesh, problem.order);
    let quad = quad_rule(2, 4);
    let tab: Vec<(Vec<f64>, Vec<f64>)> = quad.lam.iter().map(|l| shape(l, problem.order)).collect();
    let nl = mesh.nloc(problem.order);
    let nloc_e = if problem.order == 1 { 3 } else { 8 };

    let mut p_y = vec![0.0_f64; n_modes];
    let mut u_em = vec![0.0_f64; n_modes];
    let mut comp_e = vec![[0.0_f64; 3]; n_modes];
    let mut dom_e = vec![vec![0.0_f64; domains.len()]; n_modes];
    let mut u_e_phys = vec![0.0_f64; n_modes];
    let mut u_e_pml = vec![0.0_f64; n_modes];

    let mut w = vec![[0.0; 2]; nloc_e];
    let mut curl = vec![0.0; nloc_e];
    let mut pd = Vec::new();
    let mut gn = vec![[0.0; 2]; nl];

    for ci in 0..mesh.n_cells() {
        let g = tri_g(&geo, ci);
        let area = geo.vol[ci];
        let er = &eps_phys_re[ci];
        let de = &d_omega_eps[ci];
        let mur = mur_phys[ci];
        let inv_om_mu = 1.0 / (omega * MU0 * mur);
        let d_idx = cell_dom_idx[ci];
        mesh.cell_dofs(ci, problem.order, &mut pd);
        for (q, l) in quad.lam.iter().enumerate() {
            edge_basis(l, &g, &cd.sign[ci], problem.order, &mut w, &mut curl);
            let (nv_, dn) = &tab[q];
            for a in 0..nl {
                gn[a][0] = (0..3).map(|b| dn[a * 3 + b] * g[b][0]).sum();
                gn[a][1] = (0..3).map(|b| dn[a * 3 + b] * g[b][1]).sum();
            }
            let wq_area = quad.w[q] * area;
            for j in 0..n_modes {
                let beta = neff[j] * k0;
                let j_beta = c(0.0, 1.0) * beta;
                let (mut ex, mut ez, mut curl_2d) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
                for s in 0..nloc_e {
                    let cf = et[j][cd.gdofs[ci][s]];
                    ex += cf * w[s][0];
                    ez += cf * w[s][1];
                    curl_2d += cf * curl[s];
                }
                let (mut phi_q, mut dphi_dx, mut dphi_dz) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
                for a in 0..nl {
                    let pf = phi[j][pd[a]];
                    phi_q += pf * nv_[a];
                    dphi_dx += pf * gn[a][0];
                    dphi_dz += pf * gn[a][1];
                }
                let ey = j_beta * phi_q;
                let e_w = [ex, ey, ez];
                let mut e_eps_e = 0.0_f64;
                for a in 0..3 {
                    for b in 0..3 {
                        e_eps_e += er[a][b] * (e_w[a].conj() * e_w[b]).re;
                    }
                }
                if pml_cells[ci] {
                    u_e_pml[j] += e_eps_e * wq_area;
                } else {
                    u_e_phys[j] += e_eps_e * wq_area;
                    for k in 0..3 {
                        comp_e[j][k] += er[k][k].abs() * e_w[k].norm_sqr() * wq_area;
                    }
                    if d_idx != usize::MAX {
                        dom_e[j][d_idx] += e_eps_e * wq_area;
                    }
                    // Wafer right-handed (x, y, z) magnetic field H = (j / (omega mu0 mu_r)) curl E:
                    // (curl E)_x = -j beta (e_z + dphi/dz)  => H_x = +(beta / (omega mu)) (e_z + dphi/dz)
                    // (curl E)_y = -(de_z/dx - de_x/dz)     => H_y = -(j / (omega mu)) curl_2d
                    // (curl E)_z = +j beta (e_x + dphi/dx)  => H_z = -(beta / (omega mu)) (e_x + dphi/dx)
                    let hx = beta * (ez + dphi_dz) * inv_om_mu;
                    let hy = -c(0.0, 1.0) * curl_2d * inv_om_mu;
                    let hz = -beta * (ex + dphi_dx) * inv_om_mu;
                    p_y[j] += 0.5 * (ez.conj() * hx - ex.conj() * hz).re * wq_area;
                    let mut e_de_e = 0.0_f64;
                    for a in 0..3 {
                        for b in 0..3 {
                            e_de_e += de[a][b] * (e_w[a].conj() * e_w[b]).re;
                        }
                    }
                    let h_mu_h = mur * (hx.norm_sqr() + hy.norm_sqr() + hz.norm_sqr());
                    u_em[j] += 0.25 * (EPS0 * e_de_e + MU0 * h_mu_h) * wq_area;
                }
            }
        }
    }

    let mut out = Vec::with_capacity(n_modes);
    for j in 0..n_modes {
        let vg_raw = if u_em[j] > 0.0 { p_y[j] / u_em[j] } else { 0.0 };
        let vg = if vg_raw.abs() <= 1e-9 * C0 { 0.0 } else { vg_raw };
        let comp_tot = comp_e[j][0] + comp_e[j][1] + comp_e[j][2];
        let comp_shares = if comp_tot > 0.0 {
            [comp_e[j][0] / comp_tot, comp_e[j][1] / comp_tot, comp_e[j][2] / comp_tot]
        } else {
            [0.0; 3]
        };
        let dom_tot: f64 = dom_e[j].iter().sum();
        let domain_shares = domains
            .iter()
            .enumerate()
            .map(|(d, &label)| (label, if dom_tot > 0.0 { dom_e[j][d] / dom_tot } else { 0.0 }))
            .collect();
        let u_all = u_e_phys[j] + u_e_pml[j];
        let layer_fraction = if any_pml && u_all > 0.0 { (u_e_pml[j] / u_all).clamp(0.0, 1.0) } else { 0.0 };
        out.push(WaveguideModeMetrics { vg, comp_shares, domain_shares, layer_fraction });
    }
    Ok(out)
}

// ------------------------------------------------------------------ Quadrature-point PML & Native 2D MixedDiscretisation (`Tri + Quad`)

#[inline]
#[allow(clippy::too_many_arguments)]
pub(crate) fn add_waveguide_complex_point_full(
    nloc_e: usize,
    nl: usize,
    w: &[[f64; 2]],
    curl: &[f64],
    nv: &[f64],
    gn: &[[f64; 2]],
    wq: f64,
    k2: C,
    ep: &C3,
    mui: &C3,
    amat: &mut [C],
    tm: &mut [C],
    gm: &mut [C],
    gt: &mut [C],
    pp: &mut [C],
    a1_ee: &mut [C],
    mg: &mut [C],
    mgt: &mut [C],
    has_coupling: &mut bool,
    has_mu_coupling: &mut bool,
) {
    // Rotated transverse inverse permeability M_mu = R_90^T [[nu00, nu01], [nu10, nu11]] R_90 = [[nu11, -nu10], [-nu01, nu00]]
    let m00 = mui[1][1];
    let m01 = -mui[1][0];
    let m10 = -mui[0][1];
    let m11 = mui[0][0];
    let imz = mui[2][2];
    let cpl = ep[0][2].norm_sqr() + ep[1][2].norm_sqr() + ep[2][0].norm_sqr() + ep[2][1].norm_sqr() > 0.0;
    if cpl {
        *has_coupling = true;
    }
    let mu_cpl = mui[0][2].norm_sqr() + mui[1][2].norm_sqr() + mui[2][0].norm_sqr() + mui[2][1].norm_sqr() > 0.0;
    if mu_cpl {
        *has_mu_coupling = true;
    }

    for s in 0..nloc_e {
        let ws = w[s];
        // Row s (test function ws): ws^T M_mu = [ws0*m00 + ws1*m10, ws0*m01 + ws1*m11]
        let mw_s = [m00 * ws[0] + m10 * ws[1], m01 * ws[0] + m11 * ws[1]];
        // Row s (test function ws): ws^T eps_t = [ws0*ep00 + ws1*ep10, ws0*ep01 + ws1*ep11]
        let ew_s = [ep[0][0] * ws[0] + ep[1][0] * ws[1], ep[0][1] * ws[0] + ep[1][1] * ws[1]];
        for t in 0..nloc_e {
            let wt = w[t];
            let idx = s * nloc_e + t;
            amat[idx] += (imz * (curl[s] * curl[t]) - k2 * (ew_s[0] * wt[0] + ew_s[1] * wt[1])) * wq;
            tm[idx] += (mw_s[0] * wt[0] + mw_s[1] * wt[1]) * wq;
            if mu_cpl {
                let t1 = curl[s] * (mui[2][0] * (-wt[1]) + mui[2][1] * wt[0]);
                let t2 = ((-ws[1]) * mui[0][2] + ws[0] * mui[1][2]) * curl[t];
                a1_ee[idx] += (t1 - t2) * wq;
            }
        }
        for a in 0..nl {
            let ga = gn[a];
            gm[s * nl + a] += (mw_s[0] * ga[0] + mw_s[1] * ga[1]) * wq;
            if cpl {
                mg[s * nl + a] += k2 * (ep[0][2] * ws[0] + ep[1][2] * ws[1]) * (nv[a] * wq);
            }
            if mu_cpl {
                // Note: mg is pushed into A1 with a minus sign (-mg), so subtract the +j beta curl[s]*(nu_z . R90 grad phi_a) term
                mg[s * nl + a] -= curl[s] * (mui[2][0] * (-ga[1]) + mui[2][1] * ga[0]) * wq;
            }
        }
    }
    for a in 0..nl {
        let ga = gn[a];
        let mga = [m00 * ga[0] + m10 * ga[1], m01 * ga[0] + m11 * ga[1]];
        for t in 0..nloc_e {
            let wt = w[t];
            gt[a * nloc_e + t] += (mga[0] * wt[0] + mga[1] * wt[1]) * wq;
            if cpl {
                mgt[a * nloc_e + t] += k2 * (ep[2][0] * wt[0] + ep[2][1] * wt[1]) * (nv[a] * wq);
            }
            if mu_cpl {
                mgt[a * nloc_e + t] -= ((-ga[1]) * mui[0][2] + ga[0] * mui[1][2]) * (curl[t] * wq);
            }
        }
        for b in 0..nl {
            let gb = gn[b];
            pp[a * nl + b] += (mga[0] * gb[0] + mga[1] * gb[1] - k2 * ep[2][2] * (nv[a] * nv[b])) * wq;
        }
    }
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn add_waveguide_complex_point(
    nloc_e: usize,
    nl: usize,
    w: &[[f64; 2]],
    curl: &[f64],
    nv: &[f64],
    gn: &[[f64; 2]],
    wq: f64,
    k2: C,
    ep: &C3,
    mui: &C3,
    amat: &mut [C],
    tm: &mut [C],
    gm: &mut [C],
    gt: &mut [C],
    pp: &mut [C],
    a1_ee: &mut [C],
    mg: &mut [C],
    mgt: &mut [C],
    has_coupling: &mut bool,
    has_mu_coupling: &mut bool,
) {
    add_waveguide_complex_point_full(
        nloc_e,
        nl,
        w,
        curl,
        nv,
        gn,
        wq,
        k2,
        ep,
        mui,
        amat,
        tm,
        gm,
        gt,
        pp,
        a1_ee,
        mg,
        mgt,
        has_coupling,
        has_mu_coupling,
    );
}

/// Quadrature-point curvilinear PML assembly on a 2D `SimplexMesh` (`Discretisation`).
pub(crate) fn assemble_modes_complex_quad_pml(
    mesh: &Discretisation,
    problem: &Problem,
    freq: f64,
    pml: &EmPmlTable,
) -> Result<ModeAssemblyC, String> {
    if mesh.has_curved() {
        return Err(
            "curved meshes are not supported by simplex 2D complex mode kernels; use mixed/isoparametric path or a straight mesh"
                .into(),
        );
    }
    if mesh.dim != 2 {
        return Err("mode analysis needs a 2D cross-section mesh".into());
    }
    let order = problem.order;
    if let Some(r_bend) = problem.bend_radius {
        crate::eme::validate_bend_mesh_2d(mesh, r_bend)?;
    }
    let (nc, nv, ne) = (mesh.n_cells(), mesh.n_points(), mesh.n_edges());
    let k0 = 2.0 * std::f64::consts::PI * freq / C0;
    let k2 = c(k0 * k0, 0.0);
    let geo = geometry(mesh);
    let cd = cell_data(mesh, order);
    let net = cd.net;
    let nphi = mesh.n_dofs(order);
    let nl = mesh.nloc(order);
    let nloc_e = if order == 1 { 3 } else { 8 };
    let quad4 = quad_rule(2, 4);
    let quad6 = quad_rule(2, 6);
    let tab4: Vec<(Vec<f64>, Vec<f64>)> = quad4.lam.iter().map(|l| shape(l, order)).collect();
    let tab6: Vec<(Vec<f64>, Vec<f64>)> = quad6.lam.iter().map(|l| shape(l, order)).collect();

    let mut eps_w = problem.materials.cell_full_complex_permittivity(mesh, Some(1.0))?;
    if problem.has_cell_material_perturbation() {
        let tens = problem.cell_complex_permittivity(mesh)?;
        let eo_pe = problem.domain_eo_pe_global();
        for ci in 0..nc {
            let dom = mesh.cell_labels[ci];
            if problem.thermo_optic_domains.contains_key(&dom) || eo_pe.contains_key(&dom) {
                eps_w[ci] = crate::mixed_ops::apply_thermo_optic_to_c3(eps_w[ci], &tens[ci].0, &tens[ci].1);
            }
        }
    }
    let mui_w = problem.materials.cell_full_complex_permeability_inv(mesh, Some(1.0))?;
    let mut eps_loc = Vec::with_capacity(nc);
    let mut mui_loc = Vec::with_capacity(nc);
    let perm_loc = |t: &C3| -> C3 {
        let axes = [0usize, 2, 1];
        let mut r = [[c(0.0, 0.0); 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                r[i][j] = t[axes[i]][axes[j]];
            }
        }
        r
    };
    for ci in 0..nc {
        eps_loc.push(perm_loc(&eps_w[ci]));
        mui_loc.push(perm_loc(&mui_w[ci]));
    }
    let is_non_symmetric = problem.materials.is_non_symmetric()
        || crate::mixed_ops::is_c3_slice_non_symmetric(&eps_loc, &mui_loc)
        || problem.sheet_2d.iter().any(Sheet2dBc::is_non_symmetric);

    let n_tot = net + nphi;
    let mut a_coo = CCoo::new(n_tot, n_tot);
    let mut a1_coo = CCoo::new(n_tot, n_tot);
    let mut b_coo = CCoo::new(n_tot, n_tot);
    let mut has_coupling = false;

    let mut w = vec![[0.0; 2]; nloc_e];
    let mut curl = vec![0.0; nloc_e];
    let mut pd = Vec::new();
    let mut gn = vec![[0.0; 2]; nl];

    for ci in 0..nc {
        let g = tri_g(&geo, ci);
        let area = geo.vol[ci];
        let is_pml = pml.is_pml(ci);
        let vs = mesh.cell(ci);
        let pts = [mesh.point(vs[0] as usize), mesh.point(vs[1] as usize), mesh.point(vs[2] as usize)];
        let (qrule, tab) = if is_pml || problem.bend_radius.is_some() { (&quad6, &tab6) } else { (&quad4, &tab4) };

        let mut amat = vec![c(0.0, 0.0); nloc_e * nloc_e];
        let mut tm = vec![c(0.0, 0.0); nloc_e * nloc_e];
        let mut gm = vec![c(0.0, 0.0); nloc_e * nl];
        let mut gt = vec![c(0.0, 0.0); nl * nloc_e];
        let mut pp = vec![c(0.0, 0.0); nl * nl];
        let mut a1_ee = vec![c(0.0, 0.0); nloc_e * nloc_e];
        let mut mg = vec![c(0.0, 0.0); nloc_e * nl];
        let mut mgt = vec![c(0.0, 0.0); nl * nloc_e];
        let mut cell_cpl = false;
        let mut cell_mu_cpl = false;

        for (q, l) in qrule.lam.iter().enumerate() {
            edge_basis(l, &g, &cd.sign[ci], order, &mut w, &mut curl);
            let (nv_, dn) = &tab[q];
            for a in 0..nl {
                gn[a][0] = (0..3).map(|b| dn[a * 3 + b] * g[b][0]).sum();
                gn[a][1] = (0..3).map(|b| dn[a * 3 + b] * g[b][1]).sum();
            }
            let xq = [
                l[0] * pts[0][0] + l[1] * pts[1][0] + l[2] * pts[2][0],
                l[0] * pts[0][1] + l[1] * pts[1][1] + l[2] * pts[2][1],
            ];
            let (ep_raw, mui_raw) = if let Some(r_bend) = problem.bend_radius {
                let hy = (1.0 + xq[0] / r_bend).max(1e-3);
                (
                    perm_loc(&crate::eme::apply_bend_metric_wafer(&eps_w[ci], hy)),
                    perm_loc(&crate::eme::apply_bend_metric_inv_wafer(&mui_w[ci], hy)),
                )
            } else {
                (eps_loc[ci], mui_loc[ci])
            };
            let (ep, mui, _) = pml.eval_2d(ci, ep_raw, mui_raw, xq, false);
            add_waveguide_complex_point(
                nloc_e,
                nl,
                &w,
                &curl,
                nv_,
                &gn,
                qrule.w[q] * area,
                k2,
                &ep,
                &mui,
                &mut amat,
                &mut tm,
                &mut gm,
                &mut gt,
                &mut pp,
                &mut a1_ee,
                &mut mg,
                &mut mgt,
                &mut cell_cpl,
                &mut cell_mu_cpl,
            );
        }

        mesh.cell_dofs(ci, order, &mut pd);
        let rows_e = &cd.gdofs[ci];
        let cols_p: Vec<usize> = pd.iter().map(|&p| net + p).collect();
        a_coo.push_block(rows_e, rows_e, &amat);
        b_coo.push_block(rows_e, rows_e, &tm);
        b_coo.push_block(rows_e, &cols_p, &gm);
        b_coo.push_block(&cols_p, rows_e, &gt);
        b_coo.push_block(&cols_p, &cols_p, &pp);
        if cell_cpl || cell_mu_cpl {
            has_coupling = true;
            if cell_mu_cpl {
                a1_coo.push_block(rows_e, rows_e, &a1_ee);
            }
            let neg: Vec<C> = mg.iter().map(|v| -*v).collect();
            a1_coo.push_block(rows_e, &cols_p, &neg);
            a1_coo.push_block(&cols_p, rows_e, &mgt);
        }
    }

    add_ibc_2d_waveguide(mesh, order, freq, &problem.pec, &problem.surface_impedance, &mut a_coo, &mut b_coo)?;
    if !problem.open.is_empty() {
        let mu_z_re: Vec<f64> =
            mui_loc.iter().map(|m| if m[2][2].re.abs() > 1e-30 { 1.0 / m[2][2].re } else { 1.0 }).collect();
        add_open_2d_waveguide(mesh, order, &problem.pec, &problem.open, Some(&mu_z_re), &mut a_coo, &mut b_coo)?;
    }
    let sheet_cpl = crate::ibc::add_sheet2d_2d_waveguide_with_temp(
        mesh,
        order,
        freq,
        &problem.pec,
        &problem.sheet_2d,
        problem.imported_potential.as_deref(),
        problem.sheet2d_temperature(),
        problem.cell_temperatures.as_deref(),
        &mut a_coo,
        &mut b_coo,
        &mut a1_coo,
    )?;
    has_coupling |= sheet_cpl;
    let a_full = a_coo.to_csr();
    let mut b_full = b_coo.to_csr();
    let mut non_pec_labels: Vec<i32> = problem.pmc.clone();
    for sb in &problem.sheet_2d {
        non_pec_labels.extend(sb.labels.iter().copied());
    }
    for ob in &problem.open {
        non_pec_labels.extend(ob.labels.iter().copied());
    }
    let (be, bn) = if problem.pec.is_empty()
        && problem.surface_impedance.is_empty()
        && non_pec_labels.is_empty()
        && problem.symmetry == Symmetry::None
    {
        let exterior = mesh.exterior_facets();
        let mut be: Vec<usize> = (0..mesh.n_facets())
            .filter(|&f| exterior[f])
            .map(|f| mesh.edge_index(mesh.facet(f)[0], mesh.facet(f)[1]))
            .collect();
        be.sort_unstable();
        be.dedup();
        let mut bn: Vec<usize> = (0..mesh.n_facets())
            .filter(|&f| exterior[f])
            .flat_map(|f| mesh.facet(f).iter().map(|&v| v as usize).collect::<Vec<_>>())
            .collect();
        bn.sort_unstable();
        bn.dedup();
        (be, bn)
    } else if problem.symmetry == Symmetry::None {
        pec_edges_and_nodes_2d(mesh, &problem.pec, &problem.surface_impedance, &non_pec_labels)
    } else {
        pec_edges_and_nodes_2d_with_symmetry(
            mesh,
            &problem.pec,
            &problem.surface_impedance,
            &non_pec_labels,
            problem.symmetry,
        )?
    };

    let mut fixed: Vec<usize> = be.clone();
    if order == 2 {
        fixed.extend(be.iter().map(|&e| ne + e));
    }
    fixed.extend(bn.iter().map(|&v| net + v));
    if order == 2 {
        fixed.extend(be.iter().map(|&e| net + nv + e));
    }
    let free = free_dofs(n_tot, &fixed);
    let scale: Vec<f64> = (0..n_tot).map(|i| if i < net { 1.0 } else { 1.0 / k0 }).collect();
    for r in 0..b_full.nrows() {
        for p in b_full.indptr()[r]..b_full.indptr()[r + 1] {
            let s = scale[r] * scale[b_full.indices()[p] as usize];
            b_full.values_mut()[p] *= s;
        }
    }
    let af = a_full.submatrix(&free, &free);
    let bf = b_full.submatrix(&free, &free);
    let a1 = if has_coupling {
        let mut a1 = a1_coo.to_csr();
        for r in 0..a1.nrows() {
            for p in a1.indptr()[r]..a1.indptr()[r + 1] {
                let s = scale[r] * scale[a1.indices()[p] as usize];
                a1.values_mut()[p] *= s;
            }
        }
        Some(a1.submatrix(&free, &free))
    } else {
        None
    };
    Ok(ModeAssemblyC { a: af, b: bf, a1, free, n_tot, net, k0, is_non_symmetric })
}

/// Solves a 2D complex `Modes` study natively on `Tri + Quad` (`MixedDiscretisation`).
pub fn solve_waveguide_complex_mixed(
    _mesh: &Mesh,
    mixed: &MixedDiscretisation,
    problem: &Problem,
) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    let Study::Modes { freq, n_target, evanescent, n_modes } = problem.study.clone() else {
        return Err("mode analysis needs a Modes study".into());
    };
    if freq <= 0.0 || n_modes < 1 {
        return Err("frequency must be positive and at least one mode is needed".into());
    }
    let prob_eff;
    let problem = if problem.materials.has_conductive_loss() {
        prob_eff = problem.with_conductive_loss_at(freq);
        &prob_eff
    } else {
        problem
    };
    let mats_f = MixedCellMaterials::from_problem(mixed, problem)?;
    let cutoff = compute_cladding_cutoff_mixed(mixed, problem, &mats_f);
    let (eff_n_target, min_neff, max_neff) = resolve_guided_filter(problem, &cutoff, n_target, evanescent);
    let guided_filter_active = problem.guided_only || min_neff.is_some() || max_neff.is_some();
    let (asm, ned, phi_map) = assemble_modes_complex_mixed(mixed, problem, freq)?;
    let target = if evanescent { c(0.0, eff_n_target) } else { c(eff_n_target, 0.0) };
    let has_pml = problem.materials.has_pml();
    let (modes, mode_metrics, prune) = solve_modes_with_pml_expansion(
        &asm,
        target,
        n_modes,
        has_pml,
        guided_filter_active,
        min_neff,
        max_neff,
        |m| compute_waveguide_2d_metrics_mixed(mixed, &ned, &phi_map, problem, freq, &m.neff, &m.et, &m.phi),
    )?;

    let q_opt_modes = if problem.has_loss() && !modes.neff.is_empty() {
        let mats_q = MixedCellMaterials::from_problem(mixed, problem)?;
        Some(crate::heat_source::compute_2d_waveguide_heat_source_mixed(
            mixed,
            &ned,
            &phi_map,
            problem,
            freq,
            &modes.neff,
            &modes.et,
            &modes.phi,
            &mats_q,
        )?)
    } else {
        None
    };
    let mur_phys = mats_f.mur_phys.to_cell_vec(&mixed.cell_labels);
    let mut solutions = Vec::with_capacity(modes.neff.len());
    let mut scalars = Vec::new();
    let mut mode_scalars = Vec::new();
    for j in 0..modes.neff.len() {
        let z = modes.neff[j];
        let txt = format!("{:.6} {:+.3e}i", z.re, z.im);
        let (mut fields, cell_fields) =
            mode_fields_complex_cells_mixed(mixed, &ned, &phi_map, &mur_phys, &modes, j, freq, problem.order);
        if let Some(ref qs) = q_opt_modes {
            fields.push(Field::scalar("Q_opt", "W/m^3", qs[j].0.clone()));
        }
        solutions.push(Solution {
            label: format!("mode {}: neff = {txt}", j + 1),
            fields,
            cell_fields: cell_fields_of(&cell_fields),
            eigenvalue: Some([z.re, z.im]),
            ..Default::default()
        });
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "neff",
            "",
            format!("neff {}", j + 1),
            Scalar::Text(txt),
        );
        let q = if z.im.abs() > 0.0 && z.re > 0.0 { z.re / (2.0 * z.im.abs()) } else { f64::INFINITY };
        if q.is_finite() {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "Q",
                "",
                format!("Q {} = Re/(2|Im|) of neff", j + 1),
                Scalar::Num(q),
            );
        }
        mode_metrics[j].push_scalars(j + 1, &mut scalars, &mut mode_scalars);
    }

    let mut log = vec!["complex mixed mode analysis (Tri+Quad, PML or complex materials)".to_string()];
    if let Some(r_bend) = problem.bend_radius {
        log.push(format!("conformal cylindrical bend metric active (R_bend = {r_bend:.6e} m)"));
        scalars.push(("bend_radius (m)".into(), Scalar::Num(r_bend)));
    }
    if !modes.converged {
        log.push("warning: the eigensolver did not converge every mode to the requested tolerance".into());
    }
    if !modes.bwd_residuals.is_empty() {
        let max_bwd_res = modes.bwd_residuals.iter().copied().fold(0.0_f64, f64::max);
        log.push(format!(
            "coupled reciprocal backward transpose solve P(+beta)^T w = 0: max residual = {max_bwd_res:.2e} (0 extra eigensolves)"
        ));
    }
    scalars.push(("freq (Hz)".into(), Scalar::Num(freq)));
    scalars.push(crate::optical::mode_frame(problem).scalar());
    let mut diag = crate::diag::EmsDiag::new("shift_invert_complex");
    let neff_pairs: Vec<(f64, f64)> = modes.neff.iter().map(|z| (z.re, z.im)).collect();
    push_waveguide_cutoff_and_warnings(
        problem,
        &cutoff,
        n_modes,
        &neff_pairs,
        &mode_metrics,
        &mut scalars,
        &mut mode_scalars,
        &mut log,
        &mut diag,
    );
    record_complex_mode_prune_diag(&modes, &prune, &mut diag, &mut log);
    let (diagnostics, error_budget) = diag.finish();
    Ok(SolveResult {
        physics: "ems".into(),
        study: "modes".into(),
        order: problem.order as u8,
        dim: 2,
        solutions,
        scalars,
        mode_scalars,
        log,
        seconds: t0.elapsed().as_secs_f64(),
        dofs: asm.n_tot,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    })
}

pub fn assemble_modes_complex_mixed(
    mesh: &MixedDiscretisation,
    problem: &Problem,
    freq: f64,
) -> Result<(ModeAssemblyC, NedMixed, MixedLagrangeDofMap), String> {
    if mesh.dim != 2 {
        return Err("mode analysis needs a 2D cross-section mesh".into());
    }
    let order = problem.order;
    if let Some(r_bend) = problem.bend_radius {
        for v in 0..mesh.n_points() {
            let _ = crate::eme::conformal_bend_coord(mesh.point(v)[0], r_bend)?;
        }
    }
    let ned = NedMixed::new(mesh, order);
    let phi_space = if order == 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Tensor };
    let phi_map = MixedLagrangeDofMap::new(mesh, phi_space);
    let net = ned.n_dofs;
    let nphi = phi_map.n_dofs;
    let n_tot = net + nphi;
    let k0 = 2.0 * std::f64::consts::PI * freq / C0;
    let k2 = c(k0 * k0, 0.0);

    let mats = if problem.materials.has_conductive_loss() {
        let p_eff = problem.with_conductive_loss_at(freq);
        MixedCellMaterials::from_problem(mesh, &p_eff)?
    } else {
        MixedCellMaterials::from_problem(mesh, problem)?
    };
    let pml_table = EmPmlTable::from_mixed(mesh, &problem.materials, freq, true, false);
    let nc = mesh.n_cells();
    let mut eps_loc = Vec::with_capacity(nc);
    let mut mui_loc = Vec::with_capacity(nc);
    let perm_loc = |t: &C3| -> C3 {
        let axes = [0usize, 2, 1];
        let mut r = [[c(0.0, 0.0); 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                r[i][j] = t[axes[i]][axes[j]];
            }
        }
        r
    };
    for ci in 0..nc {
        eps_loc.push(perm_loc(mats.eps_0.get_cell(&mesh.cell_labels, ci)));
        mui_loc.push(perm_loc(mats.mu_inv_0.get_cell(&mesh.cell_labels, ci)));
    }
    let is_non_symmetric = mats.is_non_symmetric || problem.sheet_2d.iter().any(Sheet2dBc::is_non_symmetric);

    let mut a_coo = CCoo::new(n_tot, n_tot);
    let mut a1_coo = CCoo::new(n_tot, n_tot);
    let mut b_coo = CCoo::new(n_tot, n_tot);
    let mut has_coupling = false;

    let mut scratch = NedEvalScratch::new();
    let mut w = Vec::new();
    let mut curl = Vec::new();
    let mut nv_s = Vec::new();
    let mut dxi_s = Vec::new();
    let mut gn = Vec::new();

    for ci in 0..nc {
        let iso = IsoparametricCell::from_mesh(mesh, ci);
        let is_pml = pml_table.is_pml(ci);
        let deg =
            crate::mixed_ops::mixed_cell_quad_degree(mesh, ci, iso.curved, is_pml || problem.bend_radius.is_some());
        let rule = quad_rule_mixed(iso.cell_type, deg);
        let nloc_e = nedelec_nloc(iso.cell_type, order);
        let pd = phi_map.cell_dofs(ci);
        let nl = pd.len();
        gn.resize(nl, [0.0; 2]);

        let mut amat = vec![c(0.0, 0.0); nloc_e * nloc_e];
        let mut tm = vec![c(0.0, 0.0); nloc_e * nloc_e];
        let mut gm = vec![c(0.0, 0.0); nloc_e * nl];
        let mut gt = vec![c(0.0, 0.0); nl * nloc_e];
        let mut pp = vec![c(0.0, 0.0); nl * nl];
        let mut a1_ee = vec![c(0.0, 0.0); nloc_e * nloc_e];
        let mut mg = vec![c(0.0, 0.0); nloc_e * nl];
        let mut mgt = vec![c(0.0, 0.0); nl * nloc_e];
        let mut cell_cpl = false;
        let mut cell_mu_cpl = false;

        for (xi, &w_ref) in rule.pts.iter().zip(&rule.w) {
            let jac = eval_cell_basis_2d(mesh, &ned, ci, &iso, xi, &mut scratch, &mut w, &mut curl);
            lagrange_shape_into(iso.cell_type, phi_space, xi, &mut nv_s, &mut dxi_s);
            for a in 0..nl {
                let g3 = jac.map_grad(dxi_s[a]);
                gn[a] = [g3[0], g3[1]];
            }
            let (ep_raw, mui_raw) = if let Some(r_bend) = problem.bend_radius {
                let hy = (1.0 + jac.x[0] / r_bend).max(1e-3);
                (
                    perm_loc(&crate::eme::apply_bend_metric_wafer(mats.eps_0.get_cell(&mesh.cell_labels, ci), hy)),
                    perm_loc(&crate::eme::apply_bend_metric_inv_wafer(
                        mats.mu_inv_0.get_cell(&mesh.cell_labels, ci),
                        hy,
                    )),
                )
            } else {
                (eps_loc[ci], mui_loc[ci])
            };
            let (ep, mui, _) = pml_table.eval_2d(ci, ep_raw, mui_raw, [jac.x[0], jac.x[1]], false);
            add_waveguide_complex_point(
                nloc_e,
                nl,
                &w,
                &curl,
                &nv_s,
                &gn,
                w_ref * jac.det.abs(),
                k2,
                &ep,
                &mui,
                &mut amat,
                &mut tm,
                &mut gm,
                &mut gt,
                &mut pp,
                &mut a1_ee,
                &mut mg,
                &mut mgt,
                &mut cell_cpl,
                &mut cell_mu_cpl,
            );
        }

        let rows_e = ned.cell_dofs(ci);
        let cols_p: Vec<usize> = pd.iter().map(|&p| net + p).collect();
        a_coo.push_block(rows_e, rows_e, &amat);
        b_coo.push_block(rows_e, rows_e, &tm);
        b_coo.push_block(rows_e, &cols_p, &gm);
        b_coo.push_block(&cols_p, rows_e, &gt);
        b_coo.push_block(&cols_p, &cols_p, &pp);
        if cell_cpl || cell_mu_cpl {
            has_coupling = true;
            if cell_mu_cpl {
                a1_coo.push_block(rows_e, rows_e, &a1_ee);
            }
            let neg: Vec<C> = mg.iter().map(|v| -*v).collect();
            a1_coo.push_block(rows_e, &cols_p, &neg);
            a1_coo.push_block(&cols_p, rows_e, &mgt);
        }
    }

    add_ibc_2d_waveguide_mixed(
        mesh,
        &ned,
        &phi_map,
        freq,
        &problem.pec,
        &problem.surface_impedance,
        &mut a_coo,
        &mut b_coo,
    )?;
    if !problem.open.is_empty() {
        let mur_phys = mats.mur_phys.to_cell_vec(&mesh.cell_labels);
        add_open_2d_waveguide_mixed(
            mesh,
            &ned,
            &phi_map,
            &problem.pec,
            &problem.open,
            Some(&mur_phys),
            &mut a_coo,
            &mut b_coo,
        )?;
    }
    let sheet_cpl = crate::ibc::add_sheet2d_2d_waveguide_mixed_with_temp(
        mesh,
        &ned,
        &phi_map,
        freq,
        &problem.pec,
        &problem.sheet_2d,
        problem.imported_potential.as_deref(),
        problem.sheet2d_temperature(),
        problem.cell_temperatures.as_deref(),
        &mut a_coo,
        &mut b_coo,
        &mut a1_coo,
    )?;
    has_coupling |= sheet_cpl;
    let a_full = a_coo.to_csr();
    let mut b_full = b_coo.to_csr();

    let mut non_pec_labels: Vec<i32> = problem.pmc.clone();
    for sb in &problem.sheet_2d {
        non_pec_labels.extend(sb.labels.iter().copied());
    }
    for ob in &problem.open {
        non_pec_labels.extend(ob.labels.iter().copied());
    }
    let (be, bn) = pec_edges_and_nodes_2d_mixed(
        mesh,
        &problem.pec,
        &problem.surface_impedance,
        &non_pec_labels,
        problem.symmetry,
    )?;
    let nv = mesh.n_points();
    let mut fixed = Vec::new();
    if order == 1 {
        fixed.extend(be.iter().copied());
    } else {
        for &e in &be {
            fixed.push(2 * e);
            fixed.push(2 * e + 1);
        }
    }
    fixed.extend(bn.iter().map(|&v| net + v));
    if order == 2 {
        fixed.extend(be.iter().map(|&e| net + nv + e));
    }
    let free = free_dofs(n_tot, &fixed);
    let scale: Vec<f64> = (0..n_tot).map(|i| if i < net { 1.0 } else { 1.0 / k0 }).collect();
    for r in 0..b_full.nrows() {
        for p in b_full.indptr()[r]..b_full.indptr()[r + 1] {
            let s = scale[r] * scale[b_full.indices()[p] as usize];
            b_full.values_mut()[p] *= s;
        }
    }
    let af = a_full.submatrix(&free, &free);
    let bf = b_full.submatrix(&free, &free);
    let a1 = if has_coupling {
        let mut a1 = a1_coo.to_csr();
        for r in 0..a1.nrows() {
            for p in a1.indptr()[r]..a1.indptr()[r + 1] {
                let s = scale[r] * scale[a1.indices()[p] as usize];
                a1.values_mut()[p] *= s;
            }
        }
        Some(a1.submatrix(&free, &free))
    } else {
        None
    };
    Ok((ModeAssemblyC { a: af, b: bf, a1, free, n_tot, net, k0, is_non_symmetric }, ned, phi_map))
}

#[allow(clippy::too_many_arguments)]
fn mode_fields_complex_cells_mixed(
    mixed: &MixedDiscretisation,
    ned: &NedMixed,
    phi_map: &MixedLagrangeDofMap,
    mur_phys: &[f64],
    modes: &ModesC,
    j: usize,
    freq: f64,
    order: usize,
) -> (Vec<Field>, CellFields) {
    let space = mixed_output_space(order);
    let omega = (2.0 * std::f64::consts::PI * freq).max(1e-300);
    let k0 = omega / C0;
    let beta = modes.neff[j] * k0;
    let jb = c(0.0, 1.0) * beta;
    let mut scratch = NedEvalScratch::new();
    let mut w = Vec::new();
    let mut curl = Vec::new();
    let mut nv_s = Vec::new();
    let mut dxi_s = Vec::new();

    let (_, sampled) = sample_mixed_cell_nodes(mixed, space, [[c(f64::NAN, f64::NAN); 3]; 2], |mc, iso, refs, dst| {
        let cdofs = ned.cell_dofs(mc);
        let pd = phi_map.cell_dofs(mc);
        let inv_om_mu = 1.0 / (omega * MU0 * mur_phys[mc]);
        for (loc_i, xi) in refs.iter().enumerate() {
            let jac = eval_cell_basis_2d(mixed, ned, mc, iso, xi, &mut scratch, &mut w, &mut curl);
            lagrange_shape_into(iso.cell_type, phi_map.space, xi, &mut nv_s, &mut dxi_s);
            let (mut x, mut y, mut curl_2d) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
            for (s, &gd) in cdofs.iter().enumerate() {
                let cf = modes.et[j][gd];
                x += cf * w[s][0];
                y += cf * w[s][1];
                curl_2d += cf * curl[s];
            }
            let (mut pval, mut dphi_dx, mut dphi_dz) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
            for (a, &gp) in pd.iter().enumerate() {
                let pf = modes.phi[j][gp];
                pval += pf * nv_s[a];
                let g3 = jac.map_grad(dxi_s[a]);
                dphi_dx += pf * g3[0];
                dphi_dz += pf * g3[1];
            }
            let hx = beta * (y + dphi_dz) * inv_om_mu;
            let hz = -beta * (x + dphi_dx) * inv_om_mu;
            let hy = -c(0.0, 1.0) * curl_2d * inv_om_mu;
            dst[loc_i] = [[x, y, jb * pval], [hx, hz, hy]];
        }
    });

    let ex: Vec<C> = sampled.iter().map(|v| v[0][0]).collect();
    let ey: Vec<C> = sampled.iter().map(|v| v[0][1]).collect();
    let ez: Vec<C> = sampled.iter().map(|v| v[0][2]).collect();
    let hx: Vec<C> = sampled.iter().map(|v| v[1][0]).collect();
    let hz: Vec<C> = sampled.iter().map(|v| v[1][1]).collect();
    let hy: Vec<C> = sampled.iter().map(|v| v[1][2]).collect();

    let big = ex
        .iter()
        .chain(ey.iter())
        .chain(ez.iter())
        .copied()
        .filter(|z| z.is_finite())
        .fold(c(0.0, 0.0), |m, z| if z.norm() > m.norm() { z } else { m });
    let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
    let avg = |v: &[f64]| node_average_mixed(mixed, v, 1, space);
    let mag = |a: &[C]| -> Vec<f64> { a.iter().map(|&z| if z.is_finite() { z.norm() } else { f64::NAN }).collect() };
    let re = |a: &[C]| -> Vec<f64> { a.iter().map(|&z| if z.is_finite() { (z * rot).re } else { f64::NAN }).collect() };
    let ezn = avg(&mag(&ez));
    let etn_c: Vec<f64> = (0..ex.len())
        .map(|i| if ex[i].is_finite() { (ex[i].norm_sqr() + ey[i].norm_sqr()).sqrt() } else { f64::NAN })
        .collect();
    let etn = avg(&etn_c);
    let n = etn.len();
    let tot: Vec<f64> = (0..n).map(|i| etn[i].hypot(ezn[i])).collect();
    let s = 1.0 / tot.iter().copied().fold(0.0, f64::max).max(1e-300);
    let f = |name: &str, v: Vec<f64>| Field::scalar(name, "a.u.", v.iter().map(|x| x * s).collect());
    let fh = |name: &str, v: Vec<f64>| Field::scalar(name, "A/m", v.iter().map(|x| x * s).collect());
    let (lat, nor, prop) = (local_component(0), local_component(1), local_component(2));
    let signed = |c_arr: &[C], sign: f64| -> Vec<f64> { avg(&re(c_arr)).iter().map(|x| x * sign).collect() };

    let mut cells = CellFields::new_mixed(mixed, order);
    for (comp, v, sign) in [(lat, &ex, lat.1), (nor, &ey, nor.1), (prop, &ez, prop.1)] {
        let rotated: Vec<C> =
            v.iter().map(|&z| if z.is_finite() { z * rot * s * sign } else { c(f64::NAN, f64::NAN) }).collect();
        cells.push_complex(
            format!("E{}", comp.0),
            "a.u.",
            rotated.iter().map(|z| z.re).collect(),
            rotated.iter().map(|z| z.im).collect(),
        );
    }
    for (comp, v, sign) in [(lat, &hx, lat.1), (nor, &hz, nor.1), (prop, &hy, prop.1)] {
        let rotated: Vec<C> =
            v.iter().map(|&z| if z.is_finite() { z * rot * s * sign } else { c(f64::NAN, f64::NAN) }).collect();
        cells.push_complex(
            format!("H{}", comp.0),
            "A/m",
            rotated.iter().map(|z| z.re).collect(),
            rotated.iter().map(|z| z.im).collect(),
        );
    }
    let hmag_c: Vec<f64> =
        (0..hx.len())
            .map(|i| {
                if hx[i].is_finite() {
                    (hx[i].norm_sqr() + hy[i].norm_sqr() + hz[i].norm_sqr()).sqrt()
                } else {
                    f64::NAN
                }
            })
            .collect();
    let fields = vec![
        f("|E|", tot),
        f("|Exz|", etn),
        f(&format!("|E{}|", prop.0), ezn),
        f(&format!("Re E{}", lat.0), signed(&ex, lat.1)),
        f(&format!("Re E{}", nor.0), signed(&ey, nor.1)),
        f(&format!("Re E{}", prop.0), signed(&ez, prop.1)),
        fh("|H|", avg(&hmag_c)),
        fh(&format!("Re H{}", lat.0), signed(&hx, lat.1)),
        fh(&format!("Re H{}", nor.0), signed(&hz, nor.1)),
        fh(&format!("Re H{}", prop.0), signed(&hy, prop.1)),
    ];
    if let (Some(et_b), Some(phi_b)) = (modes.et_bwd.get(j), modes.phi_bwd.get(j)) {
        let beta_bwd = -beta;
        let jb_bwd = -jb;
        let (_, sampled_b) =
            sample_mixed_cell_nodes(mixed, space, [[c(f64::NAN, f64::NAN); 3]; 2], |mc, iso, refs, dst| {
                let cdofs = ned.cell_dofs(mc);
                let pd = phi_map.cell_dofs(mc);
                let inv_om_mu = 1.0 / (omega * MU0 * mur_phys[mc]);
                for (loc_i, xi) in refs.iter().enumerate() {
                    let jac = eval_cell_basis_2d(mixed, ned, mc, iso, xi, &mut scratch, &mut w, &mut curl);
                    lagrange_shape_into(iso.cell_type, phi_map.space, xi, &mut nv_s, &mut dxi_s);
                    let (mut x, mut y, mut curl_2d) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
                    for (s_i, &gd) in cdofs.iter().enumerate() {
                        let cf = et_b[gd];
                        x += cf * w[s_i][0];
                        y += cf * w[s_i][1];
                        curl_2d += cf * curl[s_i];
                    }
                    let (mut pval, mut dphi_dx, mut dphi_dz) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
                    for (a, &gp) in pd.iter().enumerate() {
                        let pf = phi_b[gp];
                        pval += pf * nv_s[a];
                        let g3 = jac.map_grad(dxi_s[a]);
                        dphi_dx += pf * g3[0];
                        dphi_dz += pf * g3[1];
                    }
                    let hx_b = beta_bwd * (y + dphi_dz) * inv_om_mu;
                    let hz_b = -beta_bwd * (x + dphi_dx) * inv_om_mu;
                    let hy_b = -c(0.0, 1.0) * curl_2d * inv_om_mu;
                    dst[loc_i] = [[x, y, jb_bwd * pval], [hx_b, hz_b, hy_b]];
                }
            });
        let ex_b: Vec<C> = sampled_b.iter().map(|v| v[0][0]).collect();
        let ey_b: Vec<C> = sampled_b.iter().map(|v| v[0][1]).collect();
        let ez_b: Vec<C> = sampled_b.iter().map(|v| v[0][2]).collect();
        let hx_b: Vec<C> = sampled_b.iter().map(|v| v[1][0]).collect();
        let hz_b: Vec<C> = sampled_b.iter().map(|v| v[1][1]).collect();
        let hy_b: Vec<C> = sampled_b.iter().map(|v| v[1][2]).collect();
        let big_b = ex_b
            .iter()
            .chain(ey_b.iter())
            .chain(ez_b.iter())
            .copied()
            .filter(|z| z.is_finite())
            .fold(c(0.0, 0.0), |m, z| if z.norm() > m.norm() { z } else { m });
        let rot_b = if big_b.norm() > 0.0 { big_b.conj() / big_b.norm() } else { c(1.0, 0.0) };
        let ezn_b = avg(&mag(&ez_b));
        let etn_b_raw: Vec<f64> = (0..ex_b.len())
            .map(|i| if ex_b[i].is_finite() { (ex_b[i].norm_sqr() + ey_b[i].norm_sqr()).sqrt() } else { f64::NAN })
            .collect();
        let etn_b = avg(&etn_b_raw);
        let tot_b: Vec<f64> = (0..n).map(|i| etn_b[i].hypot(ezn_b[i])).collect();
        let s_b = 1.0 / tot_b.iter().copied().fold(0.0, f64::max).max(1e-300);
        for (comp, v, sign) in [(lat, &ex_b, lat.1), (nor, &ey_b, nor.1), (prop, &ez_b, prop.1)] {
            let rotated: Vec<C> =
                v.iter().map(|&z| if z.is_finite() { z * rot_b * s_b * sign } else { c(f64::NAN, f64::NAN) }).collect();
            cells.push_complex(
                format!("E{}_bwd", comp.0),
                "a.u.",
                rotated.iter().map(|z| z.re).collect(),
                rotated.iter().map(|z| z.im).collect(),
            );
        }
        for (comp, v, sign) in [(lat, &hx_b, lat.1), (nor, &hz_b, nor.1), (prop, &hy_b, prop.1)] {
            let rotated: Vec<C> =
                v.iter().map(|&z| if z.is_finite() { z * rot_b * s_b * sign } else { c(f64::NAN, f64::NAN) }).collect();
            cells.push_complex(
                format!("H{}_bwd", comp.0),
                "A/m",
                rotated.iter().map(|z| z.re).collect(),
                rotated.iter().map(|z| z.im).collect(),
            );
        }
    }
    (fields, cells)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn compute_waveguide_2d_metrics_mixed(
    mesh: &MixedDiscretisation,
    ned: &NedMixed,
    phi_map: &MixedLagrangeDofMap,
    problem: &Problem,
    freq: f64,
    neff: &[C],
    et: &[Vec<C>],
    phi: &[Vec<C>],
) -> Result<Vec<WaveguideModeMetrics>, String> {
    let n_modes = neff.len();
    if n_modes == 0 {
        return Ok(Vec::new());
    }
    let omega = (2.0 * std::f64::consts::PI * freq).max(1e-300);
    let k0 = omega / C0;
    let mats = if problem.materials.has_conductive_loss() {
        let p_eff = problem.with_conductive_loss_at(freq);
        MixedCellMaterials::from_problem(mesh, &p_eff)?
    } else {
        MixedCellMaterials::from_problem(mesh, problem)?
    };
    let pml_cells: Vec<bool> = (0..mesh.n_cells())
        .map(|ci| problem.materials.pml.get(&mesh.cell_labels[ci]).is_some_and(Pml::is_active))
        .collect();
    let any_pml = pml_cells.iter().any(|&p| p);
    let mut domains: Vec<i32> =
        (0..mesh.n_cells()).filter(|&ci| !pml_cells[ci]).map(|ci| mesh.cell_labels[ci]).collect();
    domains.sort_unstable();
    domains.dedup();
    let cell_dom_idx: Vec<usize> = (0..mesh.n_cells())
        .map(|ci| {
            if pml_cells[ci] {
                usize::MAX
            } else {
                domains.binary_search(&mesh.cell_labels[ci]).unwrap_or(usize::MAX)
            }
        })
        .collect();

    let mut p_y = vec![0.0_f64; n_modes];
    let mut u_em = vec![0.0_f64; n_modes];
    let mut comp_e = vec![[0.0_f64; 3]; n_modes];
    let mut dom_e = vec![vec![0.0_f64; domains.len()]; n_modes];
    let mut u_e_phys = vec![0.0_f64; n_modes];
    let mut u_e_pml = vec![0.0_f64; n_modes];

    let mut scratch = NedEvalScratch::new();
    let mut w = Vec::new();
    let mut curl = Vec::new();
    let mut nv_s = Vec::new();
    let mut dxi_s = Vec::new();
    let mut gn = Vec::new();

    for ci in 0..mesh.n_cells() {
        let iso = IsoparametricCell::from_mesh(mesh, ci);
        let deg = crate::mixed_ops::mixed_cell_quad_degree(mesh, ci, iso.curved, false);
        let rule = quad_rule_mixed(iso.cell_type, deg);
        let cdofs = ned.cell_dofs(ci);
        let pd = phi_map.cell_dofs(ci);
        let nloc_e = cdofs.len();
        let nl = pd.len();
        gn.resize(nl, [0.0; 2]);

        let er = mats.eps_phys_re.get_cell(&mesh.cell_labels, ci);
        let de = mats.d_omega_eps.get_cell(&mesh.cell_labels, ci);
        let mur = *mats.mur_phys.get_cell(&mesh.cell_labels, ci);
        let inv_om_mu = 1.0 / (omega * MU0 * mur);
        let d_idx = cell_dom_idx[ci];

        for (xi, &w_ref) in rule.pts.iter().zip(&rule.w) {
            let jac = eval_cell_basis_2d(mesh, ned, ci, &iso, xi, &mut scratch, &mut w, &mut curl);
            lagrange_shape_into(iso.cell_type, phi_map.space, xi, &mut nv_s, &mut dxi_s);
            for a in 0..nl {
                let g3 = jac.map_grad(dxi_s[a]);
                gn[a] = [g3[0], g3[1]];
            }
            let wq_area = w_ref * jac.det.abs();
            for j in 0..n_modes {
                let beta = neff[j] * k0;
                let j_beta = c(0.0, 1.0) * beta;
                let (mut ex, mut ez, mut curl_2d) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
                for s in 0..nloc_e {
                    let cf = et[j][cdofs[s]];
                    ex += cf * w[s][0];
                    ez += cf * w[s][1];
                    curl_2d += cf * curl[s];
                }
                let (mut phi_q, mut dphi_dx, mut dphi_dz) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
                for a in 0..nl {
                    let pf = phi[j][pd[a]];
                    phi_q += pf * nv_s[a];
                    dphi_dx += pf * gn[a][0];
                    dphi_dz += pf * gn[a][1];
                }
                let ey = j_beta * phi_q;
                let e_w = [ex, ey, ez];
                let mut e_eps_e = 0.0_f64;
                for a in 0..3 {
                    for b in 0..3 {
                        e_eps_e += er[a][b] * (e_w[a].conj() * e_w[b]).re;
                    }
                }
                if pml_cells[ci] {
                    u_e_pml[j] += e_eps_e * wq_area;
                } else {
                    u_e_phys[j] += e_eps_e * wq_area;
                    for k in 0..3 {
                        comp_e[j][k] += er[k][k].abs() * e_w[k].norm_sqr() * wq_area;
                    }
                    if d_idx != usize::MAX {
                        dom_e[j][d_idx] += e_eps_e * wq_area;
                    }
                    let hx = beta * (ez + dphi_dz) * inv_om_mu;
                    let hy = -c(0.0, 1.0) * curl_2d * inv_om_mu;
                    let hz = -beta * (ex + dphi_dx) * inv_om_mu;
                    p_y[j] += 0.5 * (ez.conj() * hx - ex.conj() * hz).re * wq_area;
                    let mut e_de_e = 0.0_f64;
                    for a in 0..3 {
                        for b in 0..3 {
                            e_de_e += de[a][b] * (e_w[a].conj() * e_w[b]).re;
                        }
                    }
                    let h_mu_h = mur * (hx.norm_sqr() + hy.norm_sqr() + hz.norm_sqr());
                    u_em[j] += 0.25 * (EPS0 * e_de_e + MU0 * h_mu_h) * wq_area;
                }
            }
        }
    }

    let mut out = Vec::with_capacity(n_modes);
    for j in 0..n_modes {
        let vg_raw = if u_em[j] > 0.0 { p_y[j] / u_em[j] } else { 0.0 };
        let vg = if vg_raw.abs() <= 1e-9 * C0 { 0.0 } else { vg_raw };
        let comp_tot = comp_e[j][0] + comp_e[j][1] + comp_e[j][2];
        let comp_shares = if comp_tot > 0.0 {
            [comp_e[j][0] / comp_tot, comp_e[j][1] / comp_tot, comp_e[j][2] / comp_tot]
        } else {
            [0.0; 3]
        };
        let dom_tot: f64 = dom_e[j].iter().sum();
        let domain_shares = domains
            .iter()
            .enumerate()
            .map(|(d, &label)| (label, if dom_tot > 0.0 { dom_e[j][d] / dom_tot } else { 0.0 }))
            .collect();
        let u_all = u_e_phys[j] + u_e_pml[j];
        let layer_fraction = if any_pml && u_all > 0.0 { (u_e_pml[j] / u_all).clamp(0.0, 1.0) } else { 0.0 };
        out.push(WaveguideModeMetrics { vg, comp_shares, domain_shares, layer_fraction });
    }
    Ok(out)
}

/// Computes the biorthogonal cross-section Poynting inner product
/// `1/2 int_Omega (E_{t,left}^* x H_{t,right}) . y_hat dOmega` between left mode `left_idx`
/// (`modes.et_left[left_idx]`) and right mode `right_idx` (`modes.et[right_idx]`, `modes.phi[right_idx]`)
/// with full 3x3 inverse permeability tensors `mu[ci].inv_matrix()`.
pub fn biorthogonal_poynting_overlap(
    mesh: &Discretisation,
    freq: f64,
    _eps: &[EpsC],
    mu: &[MuC],
    order: usize,
    modes: &ModesC,
    left_idx: usize,
    right_idx: usize,
) -> C {
    if left_idx >= modes.et_left.len() || right_idx >= modes.et.len() {
        return c(0.0, 0.0);
    }
    let geo = geometry(mesh);
    let cd = cell_data(mesh, order);
    let quad = quad_rule(2, 4);
    let tab: Vec<(Vec<f64>, Vec<f64>)> = quad.lam.iter().map(|l| shape(l, order)).collect();
    let nl = mesh.nloc(order);
    let nloc_e = if order == 1 { 3 } else { 8 };
    let omega = (2.0 * std::f64::consts::PI * freq).max(1e-300);
    let k0 = omega / C0;
    let beta_r = modes.neff[right_idx] * k0;
    let j_beta = c(0.0, 1.0) * beta_r;
    let h_pref = c(0.0, 1.0 / (omega * MU0));
    let ps = femcore::section::PROP_SIGN;
    let et_l = &modes.et_left[left_idx];
    let et_r = &modes.et[right_idx];
    let phi_r = &modes.phi[right_idx];

    let mut w = vec![[0.0; 2]; nloc_e];
    let mut curl = vec![0.0; nloc_e];
    let mut pd = Vec::new();
    let mut gn = vec![[0.0; 2]; nl];

    let mut total = c(0.0, 0.0);
    for ci in 0..mesh.n_cells() {
        let g = tri_g(&geo, ci);
        let area = geo.vol[ci];
        mesh.cell_dofs(ci, order, &mut pd);
        let mui = mu[ci].inv_matrix();
        let mui_local: C3 = [
            [mui[0][0], mui[0][1], mui[0][2] * ps],
            [mui[1][0], mui[1][1], mui[1][2] * ps],
            [mui[2][0] * ps, mui[2][1] * ps, mui[2][2]],
        ];
        for (q, l) in quad.lam.iter().enumerate() {
            edge_basis(l, &g, &cd.sign[ci], order, &mut w, &mut curl);
            let (_, dn) = &tab[q];
            for a in 0..nl {
                gn[a][0] = (0..3).map(|b| dn[a * 3 + b] * g[b][0]).sum();
                gn[a][1] = (0..3).map(|b| dn[a * 3 + b] * g[b][1]).sum();
            }
            let wq = quad.w[q] * area;
            let (mut el0, mut el1) = (c(0.0, 0.0), c(0.0, 0.0));
            let (mut er0, mut er1, mut curl_2d) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
            for s in 0..nloc_e {
                let dof = cd.gdofs[ci][s];
                let cl = et_l[dof];
                let cr = et_r[dof];
                el0 += cl * w[s][0];
                el1 += cl * w[s][1];
                er0 += cr * w[s][0];
                er1 += cr * w[s][1];
                curl_2d += cr * curl[s];
            }
            let (mut dp0, mut dp1) = (c(0.0, 0.0), c(0.0, 0.0));
            for a in 0..nl {
                let pr = phi_r[pd[a]];
                dp0 += pr * gn[a][0];
                dp1 += pr * gn[a][1];
            }
            let curl_e = [j_beta * (dp1 + er1), -j_beta * (dp0 + er0), curl_2d];
            let mce = crate::mixed_ops::c3_mul_vec(&mui_local, curl_e);
            let h0 = mce[0] * h_pref;
            let h1 = mce[1] * h_pref;
            total += c(0.5 * wq, 0.0) * (el1.conj() * h0 - el0.conj() * h1);
        }
    }
    total
}

// =============================================================================================
// Guided-mode filtering/sorting (UX-E2-1), NRPS analysis (FR-E3-1), and shared field helpers
// =============================================================================================

/// Options for filtering and sorting 2D waveguide eigenmodes by spatial confinement (`UX-E2-1`).
#[derive(Clone, Debug, Default)]
pub struct GuidedModeFilter {
    /// Domain labels summing the guided power/energy fraction (`empty` skips domain filtering).
    pub guided_domains: Vec<i32>,
    /// Minimum electric-energy fraction required in `guided_domains` (`0.0` keeps all non-PML modes).
    pub min_fraction: f64,
    /// Optional maximum PML layer energy fraction allowed (default `None` keeps existing filter).
    pub max_layer_fraction: Option<f64>,
    /// Sort kept modes by descending `Re(n_eff)` (then ascending `|Im(n_eff)|`).
    pub sort_by_neff: bool,
    /// Optional cap on the number of kept modes after filtering and sorting.
    pub max_modes: Option<usize>,
}

/// Reads the operating optical frequency (Hz) from a 2D `ems::modes` `SolveResult` when present.
pub fn read_mode_freq_hz(result: &SolveResult) -> Option<f64> {
    ["freq (Hz)", "freq_hz", "freq"]
        .iter()
        .find_map(|&key| mode_scalar_num(result, key))
        .filter(|&f| f.is_finite() && f > 0.0)
}

pub(crate) fn solution_neff_c(result: &SolveResult, idx: usize) -> Result<C, String> {
    let sol = result
        .solutions
        .get(idx)
        .ok_or_else(|| format!("mode solution index {idx} out of range ({} solutions)", result.solutions.len()))?;
    if let Some([re, im]) = sol.eigenvalue {
        return Ok(c(re, im));
    }
    let key = format!("neff {}", idx + 1);
    if let Some((_, Scalar::Text(txt))) = result.scalars.iter().find(|(k, _)| k == &key) {
        let parts: Vec<&str> = txt.split_whitespace().collect();
        if let Some(re_s) = parts.first() {
            if let Ok(re) = re_s.parse::<f64>() {
                let im =
                    parts.get(1).and_then(|s| s.strip_suffix('i')).and_then(|s| s.parse::<f64>().ok()).unwrap_or(0.0);
                return Ok(c(re, im));
            }
        }
    }
    Err(format!("solution {idx} has no effective-index eigenvalue"))
}

fn rename_mode_scalar(orig_name: &str, orig_num: usize, new_num: usize) -> String {
    let old_suffix = format!(" {orig_num}");
    if let Some(prefix) = orig_name.strip_suffix(&old_suffix) {
        return format!("{prefix} {new_num}");
    }
    let old_mid = format!(" {orig_num} ");
    if let Some(pos) = orig_name.find(&old_mid) {
        let mut out = String::with_capacity(orig_name.len() + 4);
        out.push_str(&orig_name[..pos]);
        out.push_str(&format!(" {new_num} "));
        out.push_str(&orig_name[pos + old_mid.len()..]);
        return out;
    }
    format!("{orig_name} {new_num}")
}

fn mode_scalar_num(result: &SolveResult, name: &str) -> Option<f64> {
    result.scalars.iter().find(|(k, _)| k == name).and_then(|(_, v)| match v {
        Scalar::Num(x) if x.is_finite() => Some(*x),
        _ => None,
    })
}

/// Filters a 2D `ems::modes` [`SolveResult`] by minimum electric-energy fraction inside `guided_domains`,
/// annotates `mode class N` and `guided fraction N`, and optionally sorts kept modes by descending `Re(n_eff)`.
pub fn filter_and_sort_guided_modes(result: &mut SolveResult, filter: &GuidedModeFilter) -> Result<(), String> {
    let n_sol = result.solutions.len();
    if n_sol == 0 {
        return Ok(());
    }
    let min_frac = filter.min_fraction.clamp(0.0, 1.0);
    let mut rows: Vec<(usize, C, f64, WaveguideModeClass)> = Vec::with_capacity(n_sol);
    let mut max_seen_frac = 0.0_f64;

    for j in 0..n_sol {
        let m_num = j + 1;
        let neff = solution_neff_c(result, j)?;
        let lf = mode_scalar_num(result, &format!("layer fraction {m_num}")).unwrap_or(0.0);
        if filter.max_layer_fraction.is_some_and(|cap| lf > cap) {
            continue;
        }
        let ex_s = mode_scalar_num(result, &format!("Ex share {m_num}")).unwrap_or(0.0);
        let ey_s = mode_scalar_num(result, &format!("Ey share {m_num}")).unwrap_or(0.0);
        let ez_s = mode_scalar_num(result, &format!("Ez share {m_num}")).unwrap_or(0.0);
        let cls = classify_mode_class([ex_s, ey_s, ez_s]);

        let guided_frac = if filter.guided_domains.is_empty() {
            1.0
        } else {
            let mut sum = 0.0_f64;
            for &dom in &filter.guided_domains {
                if let Some(s) = mode_scalar_num(result, &format!("share in domain {dom} {m_num}")) {
                    sum += s;
                }
            }
            sum
        };
        max_seen_frac = max_seen_frac.max(guided_frac);
        if !filter.guided_domains.is_empty() && guided_frac < min_frac {
            continue;
        }
        rows.push((j, neff, guided_frac, cls));
    }

    if rows.is_empty() {
        return Err(format!(
            "no modes matched guided_domains {:?} with min_fraction >= {:.3} (best observed fraction across {n_sol} mode(s) was {:.4}; increase n_modes or adjust n_target)",
            filter.guided_domains, min_frac, max_seen_frac
        ));
    }

    if filter.sort_by_neff {
        rows.sort_by(|a, b| {
            b.1.re
                .total_cmp(&a.1.re)
                .then_with(|| a.1.im.abs().total_cmp(&b.1.im.abs()))
                .then_with(|| b.2.total_cmp(&a.2))
                .then_with(|| a.0.cmp(&b.0))
        });
    }
    if let Some(cap) = filter.max_modes {
        rows.truncate(cap.max(1));
    }

    // Partition non-mode global scalars and per-mode scalars
    let mut scalar_mode_map: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
    let mut meta_by_orig: Vec<Vec<(String, nyx_physics::ModeScalarMeta, Scalar)>> = vec![Vec::new(); n_sol];
    let scalar_lookup: std::collections::HashMap<String, Scalar> = result.scalars.iter().cloned().collect();
    for ms in &result.mode_scalars {
        if let Some(mi) = ms.mode_index {
            if mi < n_sol {
                scalar_mode_map.insert(ms.name.clone(), mi);
                if let Some(val) = scalar_lookup.get(&ms.name) {
                    meta_by_orig[mi].push((ms.name.clone(), ms.clone(), val.clone()));
                }
            }
        }
    }
    let mut global_scalars: Vec<(String, Scalar)> = Vec::new();
    for (k, v) in &result.scalars {
        if !scalar_mode_map.contains_key(k) {
            global_scalars.push((k.clone(), v.clone()));
        }
    }

    let old_solutions = std::mem::take(&mut result.solutions);
    let mut old_sols_opt: Vec<Option<Solution>> = old_solutions.into_iter().map(Some).collect();
    let mut new_solutions = Vec::with_capacity(rows.len());
    let mut new_scalars = Vec::new();
    let mut new_mode_scalars = Vec::new();

    for (new_idx, &(orig_idx, _neff, guided_frac, cls)) in rows.iter().enumerate() {
        let orig_num = orig_idx + 1;
        let new_num = new_idx + 1;
        let mut sol = old_sols_opt[orig_idx].take().unwrap();
        let old_prefix = format!("mode {orig_num}:");
        if let Some(rest) = sol.label.strip_prefix(&old_prefix) {
            sol.label = format!("mode {new_num}:{rest}");
        }
        new_solutions.push(sol);

        let mut has_mode_class = false;
        let mut has_guided_frac = false;
        for (orig_name, meta, val) in &meta_by_orig[orig_idx] {
            let new_name = rename_mode_scalar(orig_name, orig_num, new_num);
            if meta.base == "mode class" {
                has_mode_class = true;
            }
            if meta.base == "guided fraction" {
                has_guided_frac = true;
            }
            nyx_physics::push_mode_scalar(
                &mut new_scalars,
                &mut new_mode_scalars,
                new_idx,
                &meta.base,
                &meta.unit,
                new_name,
                val.clone(),
            );
        }
        if !has_mode_class {
            nyx_physics::push_mode_scalar(
                &mut new_scalars,
                &mut new_mode_scalars,
                new_idx,
                "mode class",
                "",
                format!("mode class {new_num}"),
                Scalar::Text(cls.as_str().into()),
            );
        }
        if !filter.guided_domains.is_empty() && !has_guided_frac {
            nyx_physics::push_mode_scalar(
                &mut new_scalars,
                &mut new_mode_scalars,
                new_idx,
                "guided fraction",
                "",
                format!("guided fraction {new_num}"),
                Scalar::Num(guided_frac),
            );
        }
    }
    new_scalars.extend(global_scalars);
    result.solutions = new_solutions;
    result.scalars = new_scalars;
    result.mode_scalars = new_mode_scalars;
    Ok(())
}

pub(crate) fn cell_field_lagrange_space(order: u8, nloc: usize) -> LagrangeSpace {
    if nloc <= 4 && order <= 1 {
        LagrangeSpace::Order1
    } else if nloc == 9 {
        LagrangeSpace::Order2Tensor
    } else {
        LagrangeSpace::Order2Serendipity
    }
}

/// Complex cell-field triple extracted on a common Lagrange cell stride (`order_eff` and `nloc`).
pub(crate) struct ComplexCellVec<'a> {
    pub x: &'a nyx_physics::CellField,
    pub y: &'a nyx_physics::CellField,
    pub z: &'a nyx_physics::CellField,
    /// When `true` (real propagating mode solver), longitudinal `y` in `CellField.re` holds `Im(E_y)` or `Im(H_y)` (i.e. `+j * re`).
    pub y_is_quadrature: bool,
}

impl ComplexCellVec<'_> {
    #[inline]
    pub fn sample_at(&self, idx: usize) -> [C; 3] {
        let vx = c(self.x.re[idx], self.x.im.get(idx).copied().unwrap_or(0.0));
        let vz = c(self.z.re[idx], self.z.im.get(idx).copied().unwrap_or(0.0));
        let vy = if self.y_is_quadrature && self.y.im.is_empty() {
            c(0.0, self.y.re[idx])
        } else {
            c(self.y.re[idx], self.y.im.get(idx).copied().unwrap_or(0.0))
        };
        [vx, vy, vz]
    }
}

pub(crate) fn find_complex_e_cell_fields(sol: &Solution) -> Result<ComplexCellVec<'_>, String> {
    let x = sol.cell_fields.iter().find(|f| f.name == "Ex").ok_or("missing cell field 'Ex'")?;
    let y = sol.cell_fields.iter().find(|f| f.name == "Ey").ok_or("missing cell field 'Ey'")?;
    let z = sol.cell_fields.iter().find(|f| f.name == "Ez").ok_or("missing cell field 'Ez'")?;
    let y_is_quadrature = x.im.is_empty() && y.im.is_empty() && z.im.is_empty();
    Ok(ComplexCellVec { x, y, z, y_is_quadrature })
}

pub(crate) fn find_complex_h_cell_fields(sol: &Solution) -> Option<ComplexCellVec<'_>> {
    let x = sol.cell_fields.iter().find(|f| f.name == "Hx")?;
    let y = sol.cell_fields.iter().find(|f| f.name == "Hy")?;
    let z = sol.cell_fields.iter().find(|f| f.name == "Hz")?;
    let y_is_quadrature = x.im.is_empty() && y.im.is_empty() && z.im.is_empty();
    Some(ComplexCellVec { x, y, z, y_is_quadrature })
}

#[inline]
pub(crate) fn eval_cvec3_at_quad(cv: &ComplexCellVec<'_>, base: usize, nv: &[f64]) -> [C; 3] {
    let mut out = [c(0.0, 0.0); 3];
    for (a, &na) in nv.iter().enumerate() {
        let s = cv.sample_at(base + a);
        out[0] += s[0] * na;
        out[1] += s[1] * na;
        out[2] += s[2] * na;
    }
    out
}

fn eval_cell_field_inner_products(
    mixed: &MixedDiscretisation,
    sol_a: &Solution,
    sol_b: &Solution,
    order: u8,
    flip_longitudinal: bool,
) -> Result<(f64, f64), String> {
    let ea = find_complex_e_cell_fields(sol_a)?;
    let eb = find_complex_e_cell_fields(sol_b)?;
    let sa = cell_field_lagrange_space(ea.x.sample_order.unwrap_or(order), ea.x.nloc);
    let sb = cell_field_lagrange_space(eb.x.sample_order.unwrap_or(order), eb.x.nloc);
    let nc = mixed.n_cells();
    if ea.x.re.len() < nc * ea.x.nloc || eb.x.re.len() < nc * eb.x.nloc {
        return Err("cell_fields length does not match 2D mesh cell count".into());
    }
    let sign_y = if flip_longitudinal { -1.0 } else { 1.0 };
    let mut nv_a = Vec::new();
    let mut nv_b = Vec::new();
    let mut dxi = Vec::new();
    let mut jac_n = Vec::new();
    let mut jac_dn = Vec::new();
    let (mut ip, mut na_sq, mut nb_sq) = (c(0.0, 0.0), 0.0_f64, 0.0_f64);
    for ci in 0..nc {
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let rule = quad_rule_mixed(iso.cell_type, 6);
        let la = lagrange_ref_nodes(iso.cell_type, sa).len();
        let lb = lagrange_ref_nodes(iso.cell_type, sb).len();
        let ba = ci * ea.x.nloc;
        let bb = ci * eb.x.nloc;
        for (xi, &w_ref) in rule.pts.iter().zip(&rule.w) {
            let jac = iso.eval_into(xi, &mut jac_n, &mut jac_dn);
            let wq = w_ref * jac.det.abs();
            lagrange_shape_into(iso.cell_type, sa, xi, &mut nv_a, &mut dxi);
            lagrange_shape_into(iso.cell_type, sb, xi, &mut nv_b, &mut dxi);
            let va = eval_cvec3_at_quad(&ea, ba, &nv_a[..la]);
            let vb = eval_cvec3_at_quad(&eb, bb, &nv_b[..lb]);
            ip += (va[0].conj() * vb[0] + va[1].conj() * (vb[1] * sign_y) + va[2].conj() * vb[2]) * wq;
            na_sq += (va[0].norm_sqr() + va[1].norm_sqr() + va[2].norm_sqr()) * wq;
            nb_sq += (vb[0].norm_sqr() + vb[1].norm_sqr() + vb[2].norm_sqr()) * wq;
        }
    }
    let overlap = if na_sq > 0.0 && nb_sq > 0.0 { (ip.norm_sqr() / (na_sq * nb_sq)).clamp(0.0, 1.0) } else { 0.0 };
    Ok((overlap, (1.0 - overlap).clamp(0.0, 1.0)))
}

/// Selects the 0-based solution index in backward `SolveResult` `bwd` that maximizes modal field
/// overlap against forward solution `fwd.solutions[fwd_idx]` (preferring normalized Poynting
/// cross-overlap `|int (E_bwd x H_fwd^*) . y_hat dA|` and falling back to electric inner product).
pub fn best_backward_mode_overlap_index(
    mesh: &Mesh,
    fwd: &SolveResult,
    fwd_idx: usize,
    bwd: &SolveResult,
) -> Result<usize, String> {
    let fsol = fwd
        .solutions
        .get(fwd_idx)
        .ok_or_else(|| format!("forward solution index {fwd_idx} out of range ({} solutions)", fwd.solutions.len()))?;
    if bwd.solutions.is_empty() {
        return Err("backward waveguide solve returned 0 solutions".into());
    }
    let mixed = mesh.discretise_mixed().map_err(|e| format!("backward overlap discretise_mixed: {e}"))?;
    let nf = solution_neff_c(fwd, fwd_idx).ok();
    let ef = find_complex_e_cell_fields(fsol).ok();
    let hf = find_complex_h_cell_fields(fsol);
    let nc = mixed.n_cells();

    let mut best_bi = 0usize;
    let mut best_score = f64::NEG_INFINITY;
    for (bi, bsol) in bwd.solutions.iter().enumerate() {
        let nb = solution_neff_c(bwd, bi).ok();
        let flip_y = match (nf, nb) {
            (Some(a), Some(b)) => a.re * b.re < 0.0,
            _ => true,
        };
        let poynting_ov =
            match (ef.as_ref(), hf.as_ref(), find_complex_e_cell_fields(bsol).ok(), find_complex_h_cell_fields(bsol)) {
                (Some(ea), Some(ha), Some(eb), Some(hb))
                    if ea.x.re.len() >= nc * ea.x.nloc && eb.x.re.len() >= nc * eb.x.nloc =>
                {
                    let sa = cell_field_lagrange_space(ea.x.sample_order.unwrap_or(fwd.order), ea.x.nloc);
                    let sb = cell_field_lagrange_space(eb.x.sample_order.unwrap_or(bwd.order), eb.x.nloc);
                    let mut nv_a = Vec::new();
                    let mut nv_b = Vec::new();
                    let mut dxi = Vec::new();
                    let mut jac_n = Vec::new();
                    let mut jac_dn = Vec::new();
                    let (mut cross, mut pa, mut pb) = (c(0.0, 0.0), 0.0_f64, 0.0_f64);
                    for ci in 0..nc {
                        let iso = IsoparametricCell::from_mesh(&mixed, ci);
                        let rule = quad_rule_mixed(iso.cell_type, 6);
                        let la = lagrange_ref_nodes(iso.cell_type, sa).len();
                        let lb = lagrange_ref_nodes(iso.cell_type, sb).len();
                        let ba = ci * ea.x.nloc;
                        let bb = ci * eb.x.nloc;
                        for (xi, &w_ref) in rule.pts.iter().zip(&rule.w) {
                            let jac = iso.eval_into(xi, &mut jac_n, &mut jac_dn);
                            let wq = w_ref * jac.det.abs();
                            lagrange_shape_into(iso.cell_type, sa, xi, &mut nv_a, &mut dxi);
                            lagrange_shape_into(iso.cell_type, sb, xi, &mut nv_b, &mut dxi);
                            let e_fwd = eval_cvec3_at_quad(ea, ba, &nv_a[..la]);
                            let h_fwd = eval_cvec3_at_quad(ha, ba, &nv_a[..la]);
                            let e_bwd = eval_cvec3_at_quad(&eb, bb, &nv_b[..lb]);
                            let h_bwd = eval_cvec3_at_quad(&hb, bb, &nv_b[..lb]);
                            // (E_bwd x H_fwd^*) . y_hat = E_bwd_z H_fwd_x^* - E_bwd_x H_fwd_z^*
                            cross += (e_bwd[2] * h_fwd[0].conj() - e_bwd[0] * h_fwd[2].conj()) * wq;
                            pa += (e_fwd[2] * h_fwd[0].conj() - e_fwd[0] * h_fwd[2].conj()).norm() * wq;
                            pb += (e_bwd[2] * h_bwd[0].conj() - e_bwd[0] * h_bwd[2].conj()).norm() * wq;
                        }
                    }
                    if pa > 0.0 && pb > 0.0 {
                        Some((cross.norm() / (pa * pb).sqrt()).clamp(0.0, 1.0))
                    } else {
                        None
                    }
                }
                _ => None,
            };
        let ov = match poynting_ov {
            Some(v) => v,
            None => {
                eval_cell_field_inner_products(&mixed, fsol, bsol, fwd.order, flip_y).map(|(eov, _)| eov).unwrap_or(0.0)
            }
        };
        let idx_pen = match (nf, nb) {
            (Some(a), Some(b)) => 0.05 * (a.re.abs() - b.re.abs()).abs(),
            _ => 0.0,
        };
        let score = ov - idx_pen;
        if score > best_score {
            best_score = score;
            best_bi = bi;
        }
    }
    Ok(best_bi)
}

/// Parameters for [`compute_nrps_report`] (`FR-E3-1`).
#[derive(Clone, Debug, Default)]
pub struct NrpsOptions {
    /// 0-based solution index in the forward `SolveResult` (`None` uses `0`).
    pub fwd_solution: Option<usize>,
    /// 0-based solution index in the backward `SolveResult` (`None` pairs automatically by modal overlap / index).
    pub bwd_solution: Option<usize>,
    /// Optional operating frequency (Hz) when not stored as `"freq (Hz)"` on either `SolveResult`.
    pub freq_hz: Option<f64>,
    /// Optional phase-shifter / isolator active device length $L$ (m). Defaults to `l_pi_half_m`.
    pub length_m: Option<f64>,
    /// Optional passive reciprocal MZI excess insertion loss (dB, default `0.0`).
    pub excess_loss_db: f64,
}

/// Detailed non-reciprocal metrics for one paired forward/backward waveguide mode (`FR-E3-1`).
#[derive(Clone, Debug, Serialize)]
pub struct NrpsModePair {
    pub fwd_mode: usize,
    pub bwd_mode: usize,
    pub fwd_class: WaveguideModeClass,
    pub bwd_class: WaveguideModeClass,
    pub neff_fwd_re: f64,
    pub neff_fwd_im: f64,
    pub neff_bwd_signed_re: f64,
    pub neff_bwd_abs_re: f64,
    pub neff_bwd_im: f64,
    pub beta_fwd_rad_per_m: f64,
    pub beta_bwd_rad_per_m: f64,
    pub delta_beta_rad_per_m: f64,
    pub abs_delta_beta_rad_per_m: f64,
    pub delta_neff: f64,
    pub l_pi_m: f64,
    pub l_pi_half_m: f64,
    pub loss_fwd_db_per_cm: f64,
    pub loss_bwd_db_per_cm: f64,
    pub nonreciprocal_loss_diff_db_per_cm: f64,
    pub mode_overlap: f64,
    pub mode_converted_fraction: f64,
    pub polarization_conversion_fwd: f64,
    pub polarization_conversion_bwd: f64,
}

/// Complete non-reciprocal phase-shifter and isolator report (`analyse(analysis="nrps")`, `FR-E3-1`).
#[derive(Clone, Debug, Serialize)]
pub struct NrpsReport {
    pub freq_hz: f64,
    pub wavelength_m: f64,
    pub fwd_mode: usize,
    pub bwd_mode: usize,
    pub fwd_class: WaveguideModeClass,
    pub bwd_class: WaveguideModeClass,
    pub neff_fwd_re: f64,
    pub neff_fwd_im: f64,
    pub neff_bwd_abs_re: f64,
    pub neff_bwd_im: f64,
    pub beta_fwd_rad_per_m: f64,
    pub beta_bwd_rad_per_m: f64,
    pub delta_beta_rad_per_m: f64,
    pub abs_delta_beta_rad_per_m: f64,
    pub delta_neff: f64,
    pub l_pi_m: f64,
    pub l_pi_half_m: f64,
    pub length_m: f64,
    pub phase_shift_single_arm_rad: f64,
    pub phase_shift_push_pull_rad: f64,
    pub loss_fwd_db_per_cm: f64,
    pub loss_bwd_db_per_cm: f64,
    pub insertion_loss_db: f64,
    pub isolation_single_arm_db: f64,
    pub isolation_push_pull_db: f64,
    pub mode_overlap: f64,
    pub mode_converted_fraction: f64,
    pub polarization_conversion_fwd: f64,
    pub polarization_conversion_bwd: f64,
    pub pairs: Vec<NrpsModePair>,
}

/// Evaluates non-reciprocal phase shift ($\Delta\beta_{\text{NR}}$), $L_{\pi}$, $L_{\pi/2}$,
/// mode-converted fraction, and MZI isolator isolation for a pair of forward/backward 2D mode solves (`FR-E3-1`).
pub fn compute_nrps_report(
    fwd: &SolveResult,
    bwd: &SolveResult,
    mesh: Option<&Mesh>,
    opts: &NrpsOptions,
) -> Result<NrpsReport, String> {
    if fwd.solutions.is_empty() || bwd.solutions.is_empty() {
        return Err("nrps analysis requires both forward and backward SolveResults to have at least one mode".into());
    }
    let freq_hz = opts
        .freq_hz
        .filter(|f| f.is_finite() && *f > 0.0)
        .or_else(|| read_mode_freq_hz(fwd))
        .or_else(|| read_mode_freq_hz(bwd))
        .ok_or_else(|| {
            "nrps analysis could not determine operating frequency: pass params.freq_hz or solve with `freq (Hz)` exported".to_string()
        })?;
    let wavelength_m = C0 / freq_hz;
    let k0 = 2.0 * std::f64::consts::PI * freq_hz / C0;

    let fwd_idx = opts.fwd_solution.unwrap_or(0);
    if fwd_idx >= fwd.solutions.len() {
        return Err(format!(
            "fwd_solution {} out of bounds (forward result has {} mode(s))",
            fwd_idx,
            fwd.solutions.len()
        ));
    }
    if let Some(bi) = opts.bwd_solution {
        if bi >= bwd.solutions.len() {
            return Err(format!(
                "bwd_solution {} out of bounds (backward result has {} mode(s))",
                bi,
                bwd.solutions.len()
            ));
        }
    }

    let mixed_opt = mesh.and_then(|m| nyx_physics::discretise_mixed(m).ok());
    let mode_props = |res: &SolveResult, j: usize| -> Result<(C, [f64; 3], WaveguideModeClass, f64), String> {
        let neff = solution_neff_c(res, j)?;
        let m_num = j + 1;
        let ex = mode_scalar_num(res, &format!("Ex share {m_num}")).unwrap_or(0.0);
        let ey = mode_scalar_num(res, &format!("Ey share {m_num}")).unwrap_or(0.0);
        let ez = mode_scalar_num(res, &format!("Ez share {m_num}")).unwrap_or(0.0);
        let shares = [ex, ey, ez];
        let cls = classify_mode_class(shares);
        let t_tot = ex + ez;
        let pol_conv = if t_tot > 1e-30 { ex.min(ez) / t_tot } else { 0.0 };
        Ok((neff, shares, cls, pol_conv))
    };

    let build_pair = |fi: usize, bi: usize| -> Result<NrpsModePair, String> {
        let (nf, _sf, cls_f, pol_conv_f) = mode_props(fwd, fi)?;
        let (nb, _sb, cls_b, pol_conv_b) = mode_props(bwd, bi)?;
        let n_fwd_abs = nf.re.abs();
        let n_bwd_abs = nb.re.abs();
        let beta_fwd = k0 * nf.re.abs();
        let beta_bwd = k0 * n_bwd_abs;
        let delta_beta = beta_fwd - beta_bwd;
        let abs_db = delta_beta.abs();
        let l_pi = if abs_db > 1e-30 { std::f64::consts::PI / abs_db } else { f64::INFINITY };
        let l_pi_half = if abs_db > 1e-30 { 0.5 * std::f64::consts::PI / abs_db } else { f64::INFINITY };

        // Power attenuation coefficient alpha_p = 2 * k0 * |Im(neff)| (m^-1), in dB/cm = 10/ln(10) * alpha_p / 100
        let db_per_np_cm = 10.0 / (10.0_f64.ln() * 100.0);
        let alpha_f = 2.0 * k0 * nf.im.abs();
        let alpha_b = 2.0 * k0 * nb.im.abs();
        let loss_f_db_cm = alpha_f * db_per_np_cm;
        let loss_b_db_cm = alpha_b * db_per_np_cm;

        let (mode_overlap, mode_conv) = match &mixed_opt {
            Some(md) => {
                let flip_y = nf.re * nb.re < 0.0;
                if let Ok((ov, mc)) =
                    eval_cell_field_inner_products(md, &fwd.solutions[fi], &bwd.solutions[bi], fwd.order, flip_y)
                {
                    (ov, mc)
                } else {
                    (1.0 - (pol_conv_f - pol_conv_b).abs(), pol_conv_f.max(pol_conv_b))
                }
            }
            None => (1.0 - (pol_conv_f - pol_conv_b).abs(), pol_conv_f.max(pol_conv_b)),
        };

        Ok(NrpsModePair {
            fwd_mode: fi + 1,
            bwd_mode: bi + 1,
            fwd_class: cls_f,
            bwd_class: cls_b,
            neff_fwd_re: n_fwd_abs,
            neff_fwd_im: nf.im,
            neff_bwd_signed_re: nb.re,
            neff_bwd_abs_re: n_bwd_abs,
            neff_bwd_im: nb.im,
            beta_fwd_rad_per_m: beta_fwd,
            beta_bwd_rad_per_m: beta_bwd,
            delta_beta_rad_per_m: delta_beta,
            abs_delta_beta_rad_per_m: abs_db,
            delta_neff: n_fwd_abs - n_bwd_abs,
            l_pi_m: l_pi,
            l_pi_half_m: l_pi_half,
            loss_fwd_db_per_cm: loss_f_db_cm,
            loss_bwd_db_per_cm: loss_b_db_cm,
            nonreciprocal_loss_diff_db_per_cm: loss_b_db_cm - loss_f_db_cm,
            mode_overlap,
            mode_converted_fraction: mode_conv,
            polarization_conversion_fwd: pol_conv_f,
            polarization_conversion_bwd: pol_conv_b,
        })
    };

    let best_bwd_for = |fi: usize, used: &[bool]| -> Result<usize, String> {
        let (nf, sf, _cf, _) = mode_props(fwd, fi)?;
        let mut best_bi = None;
        let mut best_score = f64::NEG_INFINITY;
        for bi in 0..bwd.solutions.len() {
            if used.get(bi).copied().unwrap_or(false) {
                continue;
            }
            let (nb, sb, _cb, _) = mode_props(bwd, bi)?;
            let idx_diff = (nf.re.abs() - nb.re.abs()).abs();
            let pol_diff = (sf[0] - sb[0]).powi(2) + (sf[2] - sb[2]).powi(2);
            let score = match &mixed_opt {
                Some(md) => {
                    let flip_y = nf.re * nb.re < 0.0;
                    if let Ok((ov, _)) =
                        eval_cell_field_inner_products(md, &fwd.solutions[fi], &bwd.solutions[bi], fwd.order, flip_y)
                    {
                        ov - 0.1 * idx_diff
                    } else {
                        -pol_diff - 0.1 * idx_diff
                    }
                }
                None => -pol_diff - 0.1 * idx_diff,
            };
            if score > best_score {
                best_score = score;
                best_bi = Some(bi);
            }
        }
        best_bi.ok_or_else(|| format!("no backward mode candidate found to pair with forward mode {}", fi + 1))
    };

    let bwd_idx = match opts.bwd_solution {
        Some(bi) => bi,
        None => best_bwd_for(fwd_idx, &[])?,
    };
    let primary = build_pair(fwd_idx, bwd_idx)?;

    let mut pairs = vec![primary.clone()];
    let mut used_bwd = vec![false; bwd.solutions.len()];
    used_bwd[bwd_idx] = true;
    for fi in 0..fwd.solutions.len() {
        if fi == fwd_idx {
            continue;
        }
        if let Ok(bi) = best_bwd_for(fi, &used_bwd) {
            used_bwd[bi] = true;
            if let Ok(p) = build_pair(fi, bi) {
                pairs.push(p);
            }
        }
    }

    let length_m = opts.length_m.filter(|l| l.is_finite() && *l >= 0.0).unwrap_or_else(|| {
        if primary.l_pi_half_m.is_finite() {
            primary.l_pi_half_m
        } else {
            1.0e-3
        }
    });
    let dphi_single = primary.abs_delta_beta_rad_per_m * length_m;
    let dphi_push_pull = 2.0 * dphi_single;
    let diff_alpha_lin = ((primary.loss_bwd_db_per_cm - primary.loss_fwd_db_per_cm) * (length_m * 100.0)).max(-60.0);
    let mzi_iso_db = |dphi: f64| -> f64 {
        let ratio = (0.5 * dphi).cos().powi(2).max(1e-16);
        (-10.0 * ratio.log10() + diff_alpha_lin).max(0.0)
    };
    let insertion_loss_db = primary.loss_fwd_db_per_cm * (length_m * 100.0) + opts.excess_loss_db.max(0.0);

    Ok(NrpsReport {
        freq_hz,
        wavelength_m,
        fwd_mode: primary.fwd_mode,
        bwd_mode: primary.bwd_mode,
        fwd_class: primary.fwd_class,
        bwd_class: primary.bwd_class,
        neff_fwd_re: primary.neff_fwd_re,
        neff_fwd_im: primary.neff_fwd_im,
        neff_bwd_abs_re: primary.neff_bwd_abs_re,
        neff_bwd_im: primary.neff_bwd_im,
        beta_fwd_rad_per_m: primary.beta_fwd_rad_per_m,
        beta_bwd_rad_per_m: primary.beta_bwd_rad_per_m,
        delta_beta_rad_per_m: primary.delta_beta_rad_per_m,
        abs_delta_beta_rad_per_m: primary.abs_delta_beta_rad_per_m,
        delta_neff: primary.delta_neff,
        l_pi_m: primary.l_pi_m,
        l_pi_half_m: primary.l_pi_half_m,
        length_m,
        phase_shift_single_arm_rad: dphi_single,
        phase_shift_push_pull_rad: dphi_push_pull,
        loss_fwd_db_per_cm: primary.loss_fwd_db_per_cm,
        loss_bwd_db_per_cm: primary.loss_bwd_db_per_cm,
        insertion_loss_db,
        isolation_single_arm_db: mzi_iso_db(dphi_single),
        isolation_push_pull_db: mzi_iso_db(dphi_push_pull),
        mode_overlap: primary.mode_overlap,
        mode_converted_fraction: primary.mode_converted_fraction,
        polarization_conversion_fwd: primary.polarization_conversion_fwd,
        polarization_conversion_bwd: primary.polarization_conversion_bwd,
        pairs,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::meshing::pml_box::{build_pml, PmlSpec};
    use femcore::props::{PmlCoord, PmlDir, PmlProfile};
    use nyx_physics::{discretise, discretise_mixed};

    #[test]
    fn iterative_pml_core_mode_expansion_returns_requested_core_modes() {
        let rect = femcore::testkit::rect(16.0e-3, 8.0e-3, 4, 3);
        let rect_work = femcore::adapt::work::SimplexMesh::<2> {
            points: (0..rect.n_points())
                .map(|i| {
                    let p = rect.point(i);
                    [p[0], p[1]]
                })
                .collect(),
            cells: rect.cells.clone(),
            cell_label: rect.cell_labels.clone(),
            facets: rect.facets.clone(),
            facet_label: rect.facet_labels.clone(),
        };
        let mut spec = PmlSpec::<2>::uniform(0.0, 0);
        spec.thickness = [[0.0, 4.0e-3], [0.0, 4.0e-3]];
        spec.layers = [[0, 2], [0, 2]];
        spec.outer_label = Some(20);
        let built = build_pml(&rect_work, &spec).unwrap();
        let sm = {
            use femcore::mesh::cells::CellType;
            let cm = &built.mesh;
            let pts: Vec<f64> = cm.points.iter().flat_map(|p| p.iter().copied()).collect();
            let mut cells = Vec::new();
            let mut cell_labels = Vec::new();
            for ci in 0..cm.n_cells() {
                let v = cm.cell(ci);
                let lab = cm.label[ci];
                match cm.types[ci] {
                    CellType::Tri => {
                        cells.extend_from_slice(v);
                        cell_labels.push(lab);
                    }
                    CellType::Quad => {
                        let tris = if v[0].min(v[2]) < v[1].min(v[3]) {
                            [[v[0], v[1], v[2]], [v[0], v[2], v[3]]]
                        } else {
                            [[v[1], v[2], v[3]], [v[1], v[3], v[0]]]
                        };
                        for [a, b, c] in tris {
                            let (pa, pb, pc) = (cm.points[a as usize], cm.points[b as usize], cm.points[c as usize]);
                            let area2 = (pb[0] - pa[0]) * (pc[1] - pa[1]) - (pb[1] - pa[1]) * (pc[0] - pa[0]);
                            if area2 >= 0.0 {
                                cells.extend_from_slice(&[a, b, c]);
                            } else {
                                cells.extend_from_slice(&[a, c, b]);
                            }
                            cell_labels.push(lab);
                        }
                    }
                    other => panic!("unexpected 2D cell type {other:?}"),
                }
            }
            let mut facets = Vec::new();
            let mut facet_labels = Vec::new();
            for fi in 0..cm.n_facets() {
                facets.extend_from_slice(cm.facet(fi));
                facet_labels.push(cm.facet_label[fi]);
            }
            let mesh_2d = femcore::mesh::SimplexMesh::new(2, pts, cells, cell_labels, facets, facet_labels);
            mesh_2d.check().unwrap();
            mesh_2d
        };
        let ex = Mesh::D2(built.mesh);
        assert!(discretise(&ex).is_err(), "strict pure-simplex discretise must reject Quad cells");
        let md = discretise_mixed(&ex).unwrap();

        let make_prob = |domains: &[i32]| -> Problem {
            let mut prob = Problem::new(Study::Modes { freq: 15.0e9, n_target: 1.5, evanescent: false, n_modes: 2 }, 1);
            prob.materials.set(1, "eps_r", 4.0);
            prob.materials.default.insert("eps_r".into(), 1.0);
            prob.materials.default.insert("mu_r".into(), 1.0);
            let dir_of = |c: i8| match c {
                -1 => PmlDir::Minus,
                1 => PmlDir::Plus,
                _ => PmlDir::Off,
            };
            for &dom in domains {
                if let Some((code, _)) = spec.decode(dom) {
                    prob.materials.pml.insert(
                        dom,
                        Pml {
                            x: dir_of(code[0]),
                            y: dir_of(code[1]),
                            z: PmlDir::Off,
                            coord: PmlCoord::Cartesian,
                            profile: PmlProfile::Rational { curvature: 0.85 },
                            order: 2.0,
                            strength: 3.5,
                            ..Default::default()
                        },
                    );
                }
            }
            prob
        };

        let res_s = solve_waveguide_complex(&sm, &make_prob(&sm.domain_labels())).unwrap();
        assert_eq!(res_s.solutions.len(), 2, "simplex iterative PML expansion should return 2 core modes");
        for m in 0..2 {
            let lf = res_s.scalar(&format!("layer fraction {}", m + 1)).unwrap_or(1.0);
            assert!(lf < 0.25, "simplex mode {} has excessive PML fraction {lf}", m + 1);
        }

        let res_m = solve_waveguide_complex_mixed(&ex, &md, &make_prob(&md.domain_labels())).unwrap();
        assert_eq!(res_m.solutions.len(), 2, "mixed iterative PML expansion should return 2 core modes");
        for m in 0..2 {
            let lf = res_m.scalar(&format!("layer fraction {}", m + 1)).unwrap_or(1.0);
            assert!(lf < 0.25, "mixed mode {} has excessive PML fraction {lf}", m + 1);
        }
    }

    #[test]
    fn c1_1_bent_waveguide_modes_shift_and_converge_to_straight() {
        let mut rect_s = femcore::testkit::rect(12.0e-3, 6.0e-3, 6, 4);
        for k in 0..rect_s.n_points() {
            rect_s.points[k * 2] -= 6.0e-3;
        }
        let mesh_c = Mesh::from_solver_mesh(&rect_s).unwrap();
        let mixed = discretise_mixed(&mesh_c).unwrap();

        let make_prob = |bend_radius: Option<f64>| {
            let mut p = Problem::new(Study::Modes { freq: 20.0e9, n_target: 1.8, evanescent: false, n_modes: 1 }, 2);
            p.materials.default.insert("eps_r".into(), 4.0);
            p.materials.default.insert("mu_r".into(), 1.0);
            p.bend_radius = bend_radius;
            p
        };

        let r_straight = crate::modes::solve_waveguide(&rect_s, &make_prob(None)).unwrap();
        let neff_str = r_straight.solutions[0].eigenvalue.unwrap()[0];

        let r_large = crate::modes::solve_waveguide(&rect_s, &make_prob(Some(10.0))).unwrap();
        let neff_large = r_large.solutions[0].eigenvalue.unwrap()[0];
        assert!((neff_large - neff_str).abs() < 1e-4, "large R must match straight: {neff_large} vs {neff_str}");

        let p_tight = make_prob(Some(25.0e-3));
        let r_tight = crate::modes::solve_waveguide(&rect_s, &p_tight).unwrap();
        let neff_tight = r_tight.solutions[0].eigenvalue.unwrap()[0];
        assert!(
            (neff_tight - neff_str).abs() > 1e-3,
            "conformal bend R=25mm must noticeably perturb TE10 neff: tight={neff_tight} vs str={neff_str}"
        );
        let r_tight_mixed = crate::modes::solve_waveguide_mixed(&mesh_c, &mixed, &p_tight).unwrap();
        let neff_tight_m = r_tight_mixed.solutions[0].eigenvalue.unwrap()[0];
        assert!((neff_tight_m - neff_tight).abs() < 1e-5);

        assert!(crate::modes::solve_waveguide(&rect_s, &make_prob(Some(2.0e-3))).is_err());
    }

    fn build_4sided_pml_waveguide_mesh(
        core_bounds: [f64; 4],
        wafer_bounds: Option<[f64; 4]>,
        metal_bounds: Option<[f64; 4]>,
    ) -> (Mesh, MixedDiscretisation, PmlSpec<2>) {
        let mut rect = femcore::testkit::rect(16.0e-3, 12.0e-3, 10, 8);
        for k in 0..rect.n_points() {
            rect.points[k * 2] -= 8.0e-3;
            rect.points[k * 2 + 1] -= 6.0e-3;
        }
        let mut labels = Vec::with_capacity(rect.n_cells());
        for ci in 0..rect.n_cells() {
            let v = rect.cell(ci);
            let p0 = rect.point(v[0] as usize);
            let p1 = rect.point(v[1] as usize);
            let p2 = rect.point(v[2] as usize);
            let cx = (p0[0] + p1[0] + p2[0]) / 3.0;
            let cz = (p0[1] + p1[1] + p2[1]) / 3.0;
            let in_box = |b: [f64; 4]| cx >= b[0] && cx <= b[1] && cz >= b[2] && cz <= b[3];
            let dom = if in_box(core_bounds) {
                2
            } else if metal_bounds.is_some_and(in_box) {
                3
            } else if wafer_bounds.is_some_and(in_box) {
                4
            } else {
                1
            };
            labels.push(dom);
        }
        let rect_work = femcore::adapt::work::SimplexMesh::<2> {
            points: (0..rect.n_points())
                .map(|i| {
                    let p = rect.point(i);
                    [p[0], p[1]]
                })
                .collect(),
            cells: rect.cells.clone(),
            cell_label: labels,
            facets: rect.facets.clone(),
            facet_label: rect.facet_labels.clone(),
        };
        let mut spec = PmlSpec::<2>::uniform(0.0, 0);
        spec.thickness = [[3.0e-3, 3.0e-3], [3.0e-3, 3.0e-3]];
        spec.layers = [[2, 2], [2, 2]];
        spec.outer_label = Some(20);
        let built = build_pml(&rect_work, &spec).unwrap();
        let ex = Mesh::D2(built.mesh);
        let md = discretise_mixed(&ex).unwrap();
        (ex, md, spec)
    }

    fn apply_pml_spec_to_problem(prob: &mut Problem, spec: &PmlSpec<2>, domains: &[i32]) {
        let dir_of = |d: i8| match d {
            -1 => PmlDir::Minus,
            1 => PmlDir::Plus,
            _ => PmlDir::Off,
        };
        for &dom in domains {
            if let Some((code, _)) = spec.decode(dom) {
                prob.materials.pml.insert(
                    dom,
                    Pml {
                        x: dir_of(code[0]),
                        y: dir_of(code[1]),
                        z: PmlDir::Off,
                        coord: PmlCoord::Cartesian,
                        profile: PmlProfile::Rational { curvature: 0.85 },
                        order: 2.0,
                        strength: 3.5,
                        ..Default::default()
                    },
                );
            }
        }
    }

    #[test]
    fn ws3_1_retry_expansion_reuses_single_lu_factorization() {
        let (_ex, md, spec) = build_4sided_pml_waveguide_mesh([-3.2e-3, 3.2e-3, -2.0e-3, 2.0e-3], None, None);

        // 1. Linear complex pencil (`a1 == None`): incremental expansions k=2 -> 6 -> 10 perform 0 extra LUs
        let mut prob_lin = Problem::new(Study::Modes { freq: 20.0e9, n_target: 2.5, evanescent: false, n_modes: 2 }, 1);
        prob_lin.materials.set(1, "eps_r", 2.1);
        prob_lin.materials.set(2, "eps_r", 9.0);
        prob_lin.materials.default.insert("eps_r".into(), 2.1);
        prob_lin.materials.default.insert("mu_r".into(), 1.0);
        apply_pml_spec_to_problem(&mut prob_lin, &spec, &md.domain_labels());

        let (asm_lin, _, _) = assemble_modes_complex_mixed(&md, &prob_lin, 20.0e9).unwrap();
        assert!(asm_lin.a1.is_none(), "isotropic waveguide should use linear complex pencil");
        let mut sess_lin = ModeComplexSession::new(&asm_lin, c(2.5, 0.0)).unwrap();
        let m2 = sess_lin.solve(2, false).unwrap();
        assert_eq!(m2.neff.len(), 2);
        assert_eq!(sess_lin.factor_numeric_count(), 1, "initial solve must use 1 LU factorization");
        let m6 = sess_lin.solve(6, false).unwrap();
        assert!(m6.neff.len() >= 6);
        assert_eq!(sess_lin.factor_numeric_count(), 1, "first expansion must execute 0 extra LU factorizations");
        let m10 = sess_lin.solve(10, true).unwrap();
        assert!(m10.neff.len() >= 10);
        assert_eq!(sess_lin.factor_numeric_count(), 1, "second expansion must execute 0 extra LU factorizations");
        assert!(
            m10.residuals.iter().all(|&r| r <= 1e-6),
            "linear session residuals must satisfy <= 1e-6: {:?}",
            m10.residuals
        );

        // 2. Quadratic complex pencil (`a1.is_some()` via non-zero transverse-longitudinal anisotropy):
        // incremental expansions k=2 -> 6 -> 10 also execute 0 extra LU factorizations.
        let mut prob_qep = prob_lin.clone();
        let th = 0.45_f64;
        let (ct, st) = (th.cos(), th.sin());
        // Rotate diag(9.0, 9.0, 6.25) in the x-y plane (indices [0] and [1] in NYX wafer coords) -> eps[0][1] != 0 -> QEP
        let eps_00 = c(9.0 * ct * ct + 6.25 * st * st, 0.0);
        let eps_11 = c(9.0 * st * st + 6.25 * ct * ct, 0.0);
        let eps_01 = c((9.0 - 6.25) * st * ct, 0.0);
        prob_qep.materials.set_permittivity_tensor_c(
            2,
            [[eps_00, eps_01, c(0.0, 0.0)], [eps_01, eps_11, c(0.0, 0.0)], [c(0.0, 0.0), c(0.0, 0.0), c(9.0, 0.0)]],
        );
        let (asm_qep, _, _) = assemble_modes_complex_mixed(&md, &prob_qep, 20.0e9).unwrap();
        assert!(asm_qep.a1.is_some(), "off-diagonal eps_xy must trigger QEP a1");
        let mut sess_qep = ModeComplexSession::new(&asm_qep, c(2.5, 0.0)).unwrap();
        let q2 = sess_qep.solve(2, false).unwrap();
        assert_eq!(q2.neff.len(), 2);
        assert_eq!(sess_qep.factor_numeric_count(), 1, "QEP initial solve must use 1 LU factorization");
        let q6 = sess_qep.solve(6, false).unwrap();
        assert!(q6.neff.len() >= 6);
        assert_eq!(sess_qep.factor_numeric_count(), 1, "QEP first expansion must execute 0 extra LU factorizations");
        let q10 = sess_qep.solve(10, true).unwrap();
        assert!(q10.neff.len() >= 10);
        assert_eq!(sess_qep.factor_numeric_count(), 1, "QEP second expansion must execute 0 extra LU factorizations");
        assert!(
            q10.residuals.iter().all(|&r| r <= 1e-6),
            "QEP session residuals must satisfy <= 1e-6: {:?}",
            q10.residuals
        );
    }

    #[test]
    fn ws3_1_mixed_pml_drude_au_wafer_cladding_cutoff_and_guided_only() {
        // Mixed Tri + Quad 4-sided PML with:
        // - core (domain 2, eps=12.0)
        // - deep isolated Si wafer (domain 4, eps=12.0) surrounded entirely by cladding 1
        // - Drude/metal Au patch (domain 3, eps=-115.0)
        // - outer crystal-rotated cladding (domain 1) with principal eps diag(2.1, 2.25, 2.1) -> n_clad = sqrt(2.25) = 1.5
        let (_ex, md, spec) = build_4sided_pml_waveguide_mesh(
            [-1.6e-3, 1.6e-3, 1.5e-3, 3.0e-3],
            Some([-3.2e-3, 3.2e-3, -4.5e-3, -3.0e-3]),
            Some([-4.8e-3, -3.2e-3, 1.5e-3, 3.0e-3]),
        );
        let mut prob = Problem::new(Study::Modes { freq: 25.0e9, n_target: 1.0, evanescent: false, n_modes: 6 }, 1);
        let ang = 0.61_f64;
        let (ca, sa) = (ang.cos(), ang.sin());
        let e_xx = c(2.25 * ca * ca + 2.1 * sa * sa, 0.0);
        let e_zz = c(2.25 * sa * sa + 2.1 * ca * ca, 0.0);
        let e_xz = c((2.25 - 2.1) * sa * ca, 0.0);
        prob.materials.set_permittivity_tensor_c(
            1,
            [[e_xx, c(0.0, 0.0), e_xz], [c(0.0, 0.0), c(2.1, 0.0), c(0.0, 0.0)], [e_xz, c(0.0, 0.0), e_zz]],
        );
        prob.materials.set(2, "eps_r", 12.0);
        prob.materials.set(3, "eps_r", -115.0);
        prob.materials.set(4, "eps_r", 12.0);
        prob.materials.default.insert("eps_r".into(), 2.1);
        prob.materials.default.insert("mu_r".into(), 1.0);
        apply_pml_spec_to_problem(&mut prob, &spec, &md.domain_labels());

        let mats = crate::mixed_ops::MixedCellMaterials::from_problem(&md, &prob).unwrap();
        let cutoff = compute_cladding_cutoff_mixed(&md, &prob, &mats);
        assert!(
            (cutoff.n_clad_cutoff - 1.5).abs() < 1e-12,
            "cladding_n_eff_cutoff must extract 3x3 Re(eps) eigenvalue sqrt(2.25)=1.5 and exclude Drude Au (-115), PML, and isolated Si wafer: got {}",
            cutoff.n_clad_cutoff
        );

        // Explicit cladding_domains override selects domain 1 directly too
        let mut prob_ov = prob.clone();
        prob_ov.cladding_domains = Some(vec![1]);
        let cutoff_ov = compute_cladding_cutoff_mixed(&md, &prob_ov, &mats);
        assert!((cutoff_ov.n_clad_cutoff - 1.5).abs() < 1e-12);

        // Weakly guided step-index mixed-PML waveguide under `guided_only = true`:
        // Core eps = 4.0, Cladding eps = 2.1 (n_clad = sqrt(2.1) ~ 1.44914), at 32 GHz only 1..4 guided modes exist.
        // Requesting n_modes = 6 with default n_target = 1.0 must succeed cleanly, auto-raise target,
        // keep only guided modes (> n_clad + 1e-4), and log "fewer_guided_modes_than_requested".
        let (ex_w, md_w, spec_w) = build_4sided_pml_waveguide_mesh([-3.2e-3, 3.2e-3, -2.0e-3, 2.0e-3], None, None);
        let mut prob_w = Problem::new(Study::Modes { freq: 32.0e9, n_target: 1.0, evanescent: false, n_modes: 6 }, 1);
        prob_w.materials.set(1, "eps_r", 2.1);
        prob_w.materials.set(2, "eps_r", 4.0);
        prob_w.materials.default.insert("eps_r".into(), 2.1);
        prob_w.materials.default.insert("mu_r".into(), 1.0);
        prob_w.guided_only = true;
        apply_pml_spec_to_problem(&mut prob_w, &spec_w, &md_w.domain_labels());

        let res_partial = solve_waveguide_complex_mixed(&ex_w, &md_w, &prob_w).unwrap();
        let clad_sc = res_partial.scalar("cladding_n_eff_cutoff").unwrap();
        assert!((clad_sc - 2.1_f64.sqrt()).abs() < 1e-12);
        assert!(
            !res_partial.solutions.is_empty() && res_partial.solutions.len() < 6,
            "weakly guided core should return 1..5 guided modes (got {})",
            res_partial.solutions.len()
        );
        for (idx, sol) in res_partial.solutions.iter().enumerate() {
            assert!(sol.eigenvalue.unwrap()[0] > clad_sc + 1e-4, "mode {} has neff <= cutoff", idx + 1);
            let conf_key = format!("confinement {}", idx + 1);
            let conf_val = res_partial.scalars.iter().find_map(|(k, v)| match (k == &conf_key, v) {
                (true, nyx_physics::Scalar::Text(s)) => Some(s.as_str()),
                _ => None,
            });
            assert_eq!(conf_val, Some("guided"));
        }
        assert!(
            res_partial.log.iter().any(|l| l.contains("fewer_guided_modes_than_requested")),
            "expected fewer_guided_modes_than_requested warning, got {:?}",
            res_partial.log
        );
        assert!(res_partial
            .diagnostics
            .as_ref()
            .is_some_and(|d| { d.warnings.iter().any(|w| w.code == "fewer_guided_modes_than_requested") }));

        // Sub-cutoff (`freq = 2.0e9` with same weak core): 0 guided modes above cutoff, must NOT crash!
        let mut prob_zero = prob_w.clone();
        prob_zero.study = Study::Modes { freq: 2.0e9, n_target: 1.0, evanescent: false, n_modes: 4 };
        let res_zero = solve_waveguide_complex_mixed(&ex_w, &md_w, &prob_zero).unwrap();
        assert_eq!(res_zero.solutions.len(), 0, "below cutoff should return 0 guided modes cleanly");
        assert!(
            res_zero.log.iter().any(|l| l.contains("no_guided_modes_above_cutoff")),
            "expected no_guided_modes_above_cutoff warning, got {:?}",
            res_zero.log
        );
        assert!(res_zero
            .diagnostics
            .as_ref()
            .is_some_and(|d| { d.warnings.iter().any(|w| w.code == "no_guided_modes_above_cutoff") }));
    }

    #[test]
    fn ws4_1_micron_tilted_sapphire_pml_transpose_matches_machine_eps() {
        let mut rect = femcore::testkit::rect(1.6e-6, 1.2e-6, 10, 8);
        for k in 0..rect.n_points() {
            rect.points[k * 2] -= 0.8e-6;
            rect.points[k * 2 + 1] -= 0.6e-6;
        }
        let core_bounds = [-0.25e-6, 0.25e-6, -0.12e-6, 0.12e-6];
        let mut labels = Vec::with_capacity(rect.n_cells());
        for ci in 0..rect.n_cells() {
            let v = rect.cell(ci);
            let p0 = rect.point(v[0] as usize);
            let p1 = rect.point(v[1] as usize);
            let p2 = rect.point(v[2] as usize);
            let cx = (p0[0] + p1[0] + p2[0]) / 3.0;
            let cz = (p0[1] + p1[1] + p2[1]) / 3.0;
            let dom = if cx >= core_bounds[0] && cx <= core_bounds[1] && cz >= core_bounds[2] && cz <= core_bounds[3] {
                2
            } else {
                1
            };
            labels.push(dom);
        }
        let rect_work = femcore::adapt::work::SimplexMesh::<2> {
            points: (0..rect.n_points())
                .map(|i| {
                    let p = rect.point(i);
                    [p[0], p[1]]
                })
                .collect(),
            cells: rect.cells.clone(),
            cell_label: labels,
            facets: rect.facets.clone(),
            facet_label: rect.facet_labels.clone(),
        };
        let mut spec = PmlSpec::<2>::uniform(0.0, 0);
        spec.thickness = [[0.3e-6, 0.3e-6], [0.3e-6, 0.3e-6]];
        spec.layers = [[2, 2], [2, 2]];
        spec.outer_label = Some(20);
        let built = build_pml(&rect_work, &spec).unwrap();
        let ex_um = Mesh::D2(built.mesh);
        let md = discretise_mixed(&ex_um).unwrap();
        let freq = 299_792_458.0 / 1.55e-6;
        let mut prob = Problem::new(Study::Modes { freq, n_target: 2.35, evanescent: false, n_modes: 1 }, 2);
        prob.materials.set_permittivity_tensor_c(
            1,
            [
                [c(3.049, 0.0), c(0.0, 0.0), c(0.0, 0.0)],
                [c(0.0, 0.0), c(3.030, 0.0), c(0.012, 0.0)],
                [c(0.0, 0.0), c(0.012, 0.0), c(3.041, 0.0)],
            ],
        );
        prob.materials.set(2, "eps_r", 12.08);
        prob.materials.default.insert("eps_r".into(), 3.04);
        prob.materials.default.insert("mu_r".into(), 1.0);
        apply_pml_spec_to_problem(&mut prob, &spec, &md.domain_labels());

        let (asm, ned, phi_map) = assemble_modes_complex_mixed(&md, &prob, freq).unwrap();
        let mut sf = ModeComplexSession::new(&asm, c(2.35, 0.0)).unwrap();
        let mut mf = sf.solve(1, false).unwrap();
        sf.populate_backward_transpose(&mut mf).unwrap();
        assert!(mf.bwd_residuals[0] <= 1e-12, "bwd residual = {:e}", mf.bwd_residuals[0]);

        let mut sb = ModeComplexSession::new(&asm, c(-2.35, 0.0)).unwrap();
        let mb = sb.solve(1, false).unwrap();

        let cos_vec = |a: &[C], b: &[C]| -> f64 {
            let (mut ir, mut ii, mut n1, mut n2) = (0.0, 0.0, 0.0, 0.0);
            for (&x, &y) in a.iter().zip(b.iter()) {
                let p = x * y.conj();
                ir += p.re;
                ii += p.im;
                n1 += x.norm_sqr();
                n2 += y.norm_sqr();
            }
            (1.0 - ir.hypot(ii) / (n1.sqrt() * n2.sqrt()).max(1e-300)).abs()
        };
        assert!(cos_vec(&mf.et_bwd[0], &mb.et[0]) < 1e-12);
        assert!(cos_vec(&mf.phi_bwd[0], &mb.phi[0]) < 1e-12);

        let mur_phys = vec![1.0; md.n_cells()];
        let (_, cf_f) = mode_fields_complex_cells_mixed(&md, &ned, &phi_map, &mur_phys, &mf, 0, freq, 2);
        let (_, cf_b) = mode_fields_complex_cells_mixed(&md, &ned, &phi_map, &mur_phys, &mb, 0, freq, 2);
        let cf_cos = |n1_s: &str, n2_s: &str| -> f64 {
            let a = cf_f.fields.iter().find(|f| f.name == n1_s).unwrap();
            let b = cf_b.fields.iter().find(|f| f.name == n2_s).unwrap();
            let (mut ir, mut ii, mut n1, mut n2) = (0.0, 0.0, 0.0, 0.0);
            for i in 0..a.re.len() {
                if a.re[i].is_finite() && b.re[i].is_finite() {
                    let za = c(a.re[i], a.im[i]);
                    let zb = c(b.re[i], b.im[i]);
                    let p = za * zb.conj();
                    ir += p.re;
                    ii += p.im;
                    n1 += za.norm_sqr();
                    n2 += zb.norm_sqr();
                }
            }
            (1.0 - ir.hypot(ii) / (n1.sqrt() * n2.sqrt()).max(1e-300)).abs()
        };
        assert!(cf_cos("Ex_bwd", "Ex") < 1e-12);
        assert!(cf_cos("Ey_bwd", "Ey") < 1e-12);
        assert!(cf_cos("Ez_bwd", "Ez") < 1e-12);
    }
}
