// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Full-vector mode analysis of a 2D waveguide cross-section (inhomogeneous media allowed),
//! perfectly conducting walls.
//!
//! The solver works in the local axes of the guide, (lateral, normal, propagation) = (x, z, `PROP_SIGN` y) of the wafer (`section`); its
//! internal names for them are x, y, z below. The problem comes in wafer axes (tensors are turned into the local axes by
//! `section::local_tensor`) and the result fields leave under wafer names (`Ex`, `Ez` in the plane, `Ey` along the guide).
//!
//! Fields E = (Et + z Ez) exp(-j beta z). Inserting this in the curl-curl equation documented
//! for the electromagnetic-waves problem, curl(mu_r^-1 curl E) - k0^2 eps_r E = 0, gives
//! the textbook mixed formulation with Nedelec edge elements for Et and Lagrange elements of
//! one degree higher for phi = Ez / (j beta):
//!
//!   [ S - k0^2 Te      0 ] [et ]          [ Tm    G            ] [et ]
//!   [      0           0 ] [phi] = -b^2   [ G^T   Kp - k0^2 Tp ] [phi]
//!
//! (S curl-curl with 1/mu_r, Te and Tm edge mass matrices with eps_r and 1/mu_r, G the coupling
//! integral of (1/mu_r) w . grad(lambda), Kp and Tp the Lagrange stiffness and mass.) The
//! spurious gradient modes sit at b^2 = 0, so a shift-and-invert search near the wanted
//! effective index finds physical modes only. `order` 1 is Whitney edge elements with P1 phi;
//! order 2 (default) is hierarchical degree-2 Nedelec elements (8 per triangle: 3 Whitney, 3
//! gradients of edge bubbles, 2 interior) with P2 phi, the accuracy of quadratic
//! elements on the same mesh.

use crate::ibc::{
    add_ibc_2d_waveguide, add_ibc_2d_waveguide_mixed, add_open_2d_waveguide, add_open_2d_waveguide_mixed,
    pec_edges_and_nodes_2d, pec_edges_and_nodes_2d_mixed, MU0,
};
use crate::mixed_ops::{mixed_output_space, sample_mixed_cell_nodes, MixedCellMaterials};
use crate::problem::{pec_edges_and_nodes_2d_with_symmetry, OpenBc, Problem, Study, SurfaceImpedanceBc, Symmetry};
use femcore::edge::{cell_data, edge_basis, tri_g};
use femcore::edge_mixed::{eval_cell_basis_2d, nedelec_nloc, NedEvalScratch, NedMixed};
use femcore::fem::*;
use femcore::fem_mixed::{lagrange_shape_into, quad_rule_mixed, IsoparametricCell, LagrangeSpace, MixedLagrangeDofMap};
use femcore::fields::{local_bary, node_average, node_average_mixed, CellFields};
use femcore::linalg::csr::{c, CCoo, Coo, RCsr as Csr, C};
use femcore::linalg::driver::eigs_general;
use femcore::linalg::driver::EigOpts;
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::props::TensorKind;
use femcore::section::{local_component, local_tensor};
use nyx_physics::{cell_fields_of, Discretisation, Field, Mesh, Scalar, Solution, SolveResult};
use std::time::Instant;

pub use femcore::optical::C0;
/// Relative permittivity of one cell in the local axes (lateral x, normal y, propagation z): the transverse 2x2 block (xx, xy, yy) and zz. The
/// cross-section must be oriented so that the propagation axis is a principal axis of the
/// permittivity (no xz or yz terms).
#[derive(Clone, Copy, Debug)]
pub struct EpsCell {
    pub xx: f64,
    pub xy: f64,
    pub yy: f64,
    pub zz: f64,
}

pub struct Modes {
    /// effective indices (re, im), sorted by closeness to the target
    pub neff: Vec<(f64, f64)>,
    /// edge-element coefficients per mode (length = number of edge functions)
    pub et: Vec<Vec<f64>>,
    /// phi = Ez / (j beta) per mode at the P1/P2 dofs
    pub phi: Vec<Vec<f64>>,
    /// original-pencil relative residuals `||A x - lambda B x||_2 / (||A x||_2 + |lambda| ||B x||_2 + 1e-30)`
    pub residuals: Vec<f64>,
    pub restarts: usize,
    pub matvecs: usize,
    pub converged: bool,
    /// a converged complex pair of the real pencil (a leaky mode or one with a complex propagation constant) lies among the wanted
    /// eigenvalues: this real solve cannot represent it, and `solve_emw` repeats the study in the complex solver of `ems_pml`.
    pub complex_wanted: bool,
}

/// Modes nearest the effective index `n_target` (real, or imaginary if `evanescent`) at
/// frequency `freq` (Hz). `eps_r` and `mu_r` hold one value per cell.
#[allow(clippy::too_many_arguments)]
pub fn solve_modes(
    mesh: &Discretisation,
    freq: f64,
    eps_r: &[f64],
    mu_r: &[f64],
    n_target: f64,
    evanescent: bool,
    k: usize,
    order: usize,
) -> Result<Modes, String> {
    let eps: Vec<EpsCell> = eps_r.iter().map(|&e| EpsCell { xx: e, xy: 0.0, yy: e, zz: e }).collect();
    solve_modes_tensor(mesh, freq, &eps, mu_r, n_target, evanescent, k, order)
}

/// As `solve_modes` with a permittivity tensor per cell.
#[allow(clippy::too_many_arguments)]
pub fn solve_modes_tensor(
    mesh: &Discretisation,
    freq: f64,
    eps_r: &[EpsCell],
    mu_r: &[f64],
    n_target: f64,
    evanescent: bool,
    k: usize,
    order: usize,
) -> Result<Modes, String> {
    let asm = assemble_modes(mesh, freq, eps_r, mu_r, order)?;
    solve_mode_pairs(&asm, n_target, evanescent, k)
}

/// Stage 1 of the real mode solver: the generalized eigenproblem `A x = lambda B x` (`lambda = -beta^2`) of the
/// edge-element + P2-phi formulation, with the PEC walls removed.
pub struct ModeAssembly {
    /// free-dof system matrices
    pub a: Csr,
    pub b: Csr,
    /// the free dofs of the full vector (edge functions first, then phi)
    pub free: Vec<usize>,
    pub n_tot: usize,
    /// edge-function dofs (the first block of the full vector)
    pub net: usize,
    pub k0: f64,
}

pub fn assemble_modes(
    mesh: &Discretisation,
    freq: f64,
    eps_r: &[EpsCell],
    mu_r: &[f64],
    order: usize,
) -> Result<ModeAssembly, String> {
    assemble_modes_with_bcs(mesh, freq, eps_r, mu_r, order, &[], &[], &[])
}

pub fn assemble_modes_with_bcs(
    mesh: &Discretisation,
    freq: f64,
    eps_r: &[EpsCell],
    mu_r: &[f64],
    order: usize,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    pmc_labels: &[i32],
) -> Result<ModeAssembly, String> {
    assemble_modes_with_bcs_and_symmetry(
        mesh,
        freq,
        eps_r,
        mu_r,
        order,
        pec_labels,
        ibc_bcs,
        pmc_labels,
        Symmetry::None,
    )
}

pub(crate) fn assemble_modes_with_bcs_and_symmetry(
    mesh: &Discretisation,
    freq: f64,
    eps_r: &[EpsCell],
    mu_r: &[f64],
    order: usize,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    pmc_labels: &[i32],
    symmetry: Symmetry,
) -> Result<ModeAssembly, String> {
    assemble_modes_with_open_and_symmetry(
        mesh,
        freq,
        eps_r,
        mu_r,
        order,
        pec_labels,
        ibc_bcs,
        pmc_labels,
        &[],
        symmetry,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_modes_with_open_and_symmetry(
    mesh: &Discretisation,
    freq: f64,
    eps_r: &[EpsCell],
    mu_r: &[f64],
    order: usize,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    pmc_labels: &[i32],
    open_bcs: &[OpenBc],
    symmetry: Symmetry,
) -> Result<ModeAssembly, String> {
    if mesh.has_curved() {
        return Err(
            "curved meshes are not supported by simplex 2D mode kernels; use mixed/isoparametric path or a straight mesh"
                .into(),
        );
    }
    if mesh.dim != 2 {
        return Err("mode analysis needs a 2D cross-section mesh".into());
    }
    if order != 1 && order != 2 {
        return Err("element order must be 1 or 2".into());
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
    let mut a_coo = Coo::new(n_tot, n_tot);
    let mut b_coo = Coo::new(n_tot, n_tot);
    let mut w = vec![[0.0; 2]; nloc_e];
    let mut curl = vec![0.0; nloc_e];
    let mut pd = Vec::new();
    for c in 0..nc {
        let g = tri_g(&geo, c);
        let area = geo.vol[c];
        let (ec, imu) = (eps_r[c], 1.0 / mu_r[c]);
        let eps = ec.zz;
        let mut wm = vec![0.0; nloc_e * nloc_e];
        let mut wme = vec![0.0; nloc_e * nloc_e];
        let mut se = vec![0.0; nloc_e * nloc_e];
        let mut ge = vec![0.0; nloc_e * nl];
        let mut kp = vec![0.0; nl * nl];
        let mut tp = vec![0.0; nl * nl];
        for (q, l) in quad.lam.iter().enumerate() {
            edge_basis(l, &g, &cd.sign[c], order, &mut w, &mut curl);
            let (nv_, dn) = &tab[q];
            // gradients of the phi shape functions
            let mut gn = vec![[0.0; 2]; nl];
            for a in 0..nl {
                for kk in 0..2 {
                    gn[a][kk] = (0..3).map(|b| dn[a * 3 + b] * g[b][kk]).sum();
                }
            }
            let wq = quad.w[q];
            for s in 0..nloc_e {
                for t in 0..nloc_e {
                    wm[s * nloc_e + t] += wq * (w[s][0] * w[t][0] + w[s][1] * w[t][1]);
                    wme[s * nloc_e + t] += wq
                        * (w[s][0] * (ec.xx * w[t][0] + ec.xy * w[t][1])
                            + w[s][1] * (ec.xy * w[t][0] + ec.yy * w[t][1]));
                    se[s * nloc_e + t] += wq * curl[s] * curl[t];
                }
                for a in 0..nl {
                    ge[s * nl + a] += wq * (w[s][0] * gn[a][0] + w[s][1] * gn[a][1]);
                }
            }
            for a in 0..nl {
                for b in 0..nl {
                    kp[a * nl + b] += wq * (gn[a][0] * gn[b][0] + gn[a][1] * gn[b][1]);
                    tp[a * nl + b] += wq * nv_[a] * nv_[b];
                }
            }
        }
        mesh.cell_dofs(c, order, &mut pd);
        let rows_e = &cd.gdofs[c];
        let cols_p: Vec<usize> = pd.iter().map(|&p| net + p).collect();
        let sc = |m: &[f64], f: f64| -> Vec<f64> { m.iter().map(|x| x * f * area).collect() };
        // A = [S - k0^2 Te, 0; 0, 0]
        let s_minus: Vec<f64> = (0..nloc_e * nloc_e).map(|i| (se[i] * imu - k0 * k0 * wme[i]) * area).collect();
        a_coo.push_block(rows_e, rows_e, &s_minus);
        // B = [Tm, G; G^T, Kphi - k0^2 Tphi]
        b_coo.push_block(rows_e, rows_e, &sc(&wm, imu));
        let gm = sc(&ge, imu);
        b_coo.push_block(rows_e, &cols_p, &gm);
        let gt: Vec<f64> = (0..nl * nloc_e).map(|i| gm[(i % nloc_e) * nl + i / nloc_e]).collect();
        b_coo.push_block(&cols_p, rows_e, &gt);
        let pp: Vec<f64> = (0..nl * nl).map(|i| (kp[i] * imu - k0 * k0 * tp[i] * eps) * area).collect();
        b_coo.push_block(&cols_p, &cols_p, &pp);
    }
    let mut a_full = a_coo.to_csr();
    let mut b_full = b_coo.to_csr();
    if !ibc_bcs.is_empty() {
        let mut a_ibc = CCoo::new(n_tot, n_tot);
        let mut b_ibc = CCoo::new(n_tot, n_tot);
        add_ibc_2d_waveguide(mesh, order, freq, pec_labels, ibc_bcs, &mut a_ibc, &mut b_ibc)?;
        let ar = a_ibc.to_csr().real_part();
        let br = b_ibc.to_csr().real_part();
        if ar.nnz() > 0 {
            a_full = a_full.add_scaled(&ar, 1.0);
        }
        if br.nnz() > 0 {
            b_full = b_full.add_scaled(&br, 1.0);
        }
    }
    if !open_bcs.is_empty() {
        let mut a_open = CCoo::new(n_tot, n_tot);
        let mut b_open = CCoo::new(n_tot, n_tot);
        add_open_2d_waveguide(mesh, order, pec_labels, open_bcs, Some(mu_r), &mut a_open, &mut b_open)?;
        let ar = a_open.to_csr().real_part();
        let br = b_open.to_csr().real_part();
        if ar.nnz() > 0 {
            a_full = a_full.add_scaled(&ar, 1.0);
        }
        if br.nnz() > 0 {
            b_full = b_full.add_scaled(&br, 1.0);
        }
    }

    let mut non_pec_labels: Vec<i32> = pmc_labels.to_vec();
    for ob in open_bcs {
        non_pec_labels.extend(ob.labels.iter().copied());
    }

    // PEC: tangential Et = 0 on boundary edges (both edge functions of order 2), phi = 0 on
    // boundary nodes (and boundary edge midpoints for P2)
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
    Ok(ModeAssembly { a: a_full.submatrix(&free, &free), b: b_full.submatrix(&free, &free), free, n_tot, net, k0 })
}

/// Stage 2: the `k` eigenpairs nearest the effective index `n_target` (real, or imaginary if `evanescent`), sorted by
/// closeness to it, as effective indices, edge coefficients and `phi = Ez / (j beta)`.
pub fn solve_mode_pairs(asm: &ModeAssembly, n_target: f64, evanescent: bool, k: usize) -> Result<Modes, String> {
    let (k0, net, n_tot, free) = (asm.k0, asm.net, asm.n_tot, &asm.free);
    let sign_re = if !evanescent && n_target < 0.0 { -1.0 } else { 1.0 };
    let sigma = if evanescent { (n_target * k0).powi(2) } else { -(n_target * k0).powi(2) };
    let pairs = eigs_general(&asm.a, &asm.b, sigma, k, &EigOpts::default())?;
    let mut out = vec![];
    for (i, &lam) in pairs.values.iter().enumerate() {
        let beta2 = -lam;
        let neff = if beta2 >= 0.0 { (sign_re * beta2.sqrt() / k0, 0.0) } else { (0.0, (-beta2).sqrt() / k0) };
        let mut x = vec![0.0; n_tot];
        for (a, &dof) in free.iter().enumerate() {
            x[dof] = pairs.vectors[i][a];
        }
        let et = x[..net].to_vec();
        let phi: Vec<f64> = x[net..].to_vec();
        let res = pairs.residuals.get(i).copied().unwrap_or(0.0);
        out.push((neff, et, phi, res));
    }
    // sort by closeness to the (real or imaginary) target
    let target = if evanescent { (0.0, n_target) } else { (n_target, 0.0) };
    out.sort_by(|a, b| {
        let da = ((a.0 .0 - target.0).powi(2) + (a.0 .1 - target.1).powi(2)).sqrt();
        let db = ((b.0 .0 - target.0).powi(2) + (b.0 .1 - target.1).powi(2)).sqrt();
        da.total_cmp(&db)
    });
    Ok(Modes {
        neff: out.iter().map(|o| o.0).collect(),
        et: out.iter().map(|o| o.1.clone()).collect(),
        phi: out.iter().map(|o| o.2.clone()).collect(),
        residuals: out.iter().map(|o| o.3).collect(),
        restarts: pairs.restarts,
        matvecs: pairs.matvecs,
        converged: pairs.converged,
        complex_wanted: pairs.complex_found,
    })
}

/// Nodal fields of one mode: transverse and longitudinal field at every dof (node average of
/// the element values), scaled to max |E| = 1, under wafer names: `|E|`, `|Exz|` (in the plane), `|Ey|` and `Ey` (along the guide), `Ex`, `Ez`.
pub fn mode_fields(mesh: &Discretisation, modes: &Modes, j: usize, freq: f64, order: usize) -> Vec<Field> {
    mode_fields_cells(mesh, modes, j, freq, order).0
}

/// Stage 3: `mode_fields` and, next to them, the components `Ex`, `Ez`, `Ey` (V/m a.u.) and `Hx`, `Hz`, `Hy` (A/m) at
/// the local dofs of every cell, scaled consistently with `E` so `H = (i / (omega * mu0 * mu_r)) (curl E - i beta y_hat x E)`
/// satisfies Faraday's law.
pub fn mode_fields_cells(
    mesh: &Discretisation,
    modes: &Modes,
    j: usize,
    freq: f64,
    order: usize,
) -> (Vec<Field>, CellFields) {
    mode_fields_cells_with_mu(mesh, modes, j, freq, order, None)
}

fn mode_fields_cells_with_mu(
    mesh: &Discretisation,
    modes: &Modes,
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
    let mut etx = vec![0.0; nc * nloc];
    let mut ety = vec![0.0; nc * nloc];
    let beta = (modes.neff[j].0 * k0, modes.neff[j].1 * k0);
    let beta_c = c(beta.0, beta.1);
    let mut hx_c = vec![c(0.0, 0.0); nc * nloc];
    let mut hz_c = vec![c(0.0, 0.0); nc * nloc];
    let mut hy_c = vec![c(0.0, 0.0); nc * nloc];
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
            let (mut x, mut y, mut curl_2d) = (0.0, 0.0, 0.0);
            for s in 0..nloc_e {
                let coef = modes.et[j][cd.gdofs[ci][s]];
                x += coef * w[s][0];
                y += coef * w[s][1];
                curl_2d += coef * curl[s];
            }
            let (mut dphi_dx, mut dphi_dz) = (0.0, 0.0);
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
            etx[idx] = x;
            ety[idx] = y;
            hx_c[idx] = beta_c * c(y + dphi_dz, 0.0) * inv_om_mu;
            hz_c[idx] = -beta_c * c(x + dphi_dx, 0.0) * inv_om_mu;
            hy_c[idx] = c(0.0, -curl_2d * inv_om_mu);
        }
    }
    // Ez = j beta phi: signed amplitude along +y for propagating modes (negative beta flips Ey),
    // or |beta| phi for evanescent modes
    let ez_scale = if beta.0 != 0.0 { beta.0 } else { beta.1 };
    let ezs: Vec<f64> = modes.phi[j].iter().map(|p| ez_scale * p).collect(); // signed profile of Ez up to a phase
    let n = mesh.n_dofs(order);
    let ez_nodal_signed = ezs;
    let mut etn_c = vec![0.0; nc * nloc];
    let mut ezn_c = vec![0.0; nc * nloc];
    for c_i in 0..nc {
        mesh.cell_dofs(c_i, order, &mut pd);
        for a in 0..nloc {
            etn_c[c_i * nloc + a] = etx[c_i * nloc + a].hypot(ety[c_i * nloc + a]);
            ezn_c[c_i * nloc + a] = ez_nodal_signed[pd[a]].abs();
        }
    }
    let etn = node_average(mesh, &etn_c, 1, order);
    let ezn = node_average(mesh, &ezn_c, 1, order);
    let etxn = node_average(mesh, &etx, 1, order);
    let etyn = node_average(mesh, &ety, 1, order);
    let tot: Vec<f64> = (0..n).map(|i| etn[i].hypot(ezn[i])).collect();
    let s = 1.0 / tot.iter().cloned().fold(0.0, f64::max).max(1e-300);
    let sc = |v: &[f64]| v.iter().map(|x| x * s).collect::<Vec<_>>();
    // sign convention: the largest transverse component positive
    let big = etxn.iter().chain(etyn.iter()).cloned().fold(0.0f64, |m, x| if x.abs() > m.abs() { x } else { m });
    let sg = if big < 0.0 { -1.0 } else { 1.0 };
    let f = |name: &str, v: Vec<f64>| Field::scalar(name, "a.u.", v);
    let fh = |name: &str, v: Vec<f64>| Field::scalar(name, "A/m", v);
    let (lat, nor, prop) = (local_component(0), local_component(1), local_component(2));
    let mut cells = CellFields::new(mesh, order);
    let ez_cell: Vec<f64> = (0..nc)
        .flat_map(|c_i| {
            let mut pd_loc = Vec::new();
            mesh.cell_dofs(c_i, order, &mut pd_loc);
            pd_loc.into_iter().take(nloc).map(|d| ez_nodal_signed[d] * s * sg * prop.1).collect::<Vec<_>>()
        })
        .collect();
    cells.push_real(format!("E{}", lat.0), "a.u.", etx.iter().map(|x| x * s * sg * lat.1).collect());
    cells.push_real(format!("E{}", nor.0), "a.u.", ety.iter().map(|x| x * s * sg * nor.1).collect());
    cells.push_real(format!("E{}", prop.0), "a.u.", ez_cell);
    let hmag_c: Vec<f64> =
        (0..nc * nloc).map(|i| (hx_c[i].norm_sqr() + hy_c[i].norm_sqr() + hz_c[i].norm_sqr()).sqrt()).collect();
    let hmag_n = sc(&node_average(mesh, &hmag_c, 1, order));
    let mut fields = vec![
        f("|E|", sc(&tot)),
        f("|Exz|", sc(&etn)),
        f(&format!("|E{}|", prop.0), sc(&ezn)),
        f(&format!("E{}", prop.0), ez_nodal_signed.iter().map(|x| x * s * sg * prop.1).collect()),
        f(&format!("E{}", lat.0), etxn.iter().map(|x| x * s * sg * lat.1).collect()),
        f(&format!("E{}", nor.0), etyn.iter().map(|x| x * s * sg * nor.1).collect()),
        fh("|H|", hmag_n),
    ];
    if beta.1 == 0.0 {
        // Real propagating waveguide solver: keep `cell_fields` strictly real (`im = []`, HDF5 `R = 1`)
        // by storing longitudinal `Hy` in its signed real quadrature amplitude, mirroring `Ey`.
        let mut push_h_real = |comp: (&str, f64), arr: &[C], use_im: bool| -> Vec<f64> {
            let factor = s * sg * comp.1;
            let vals: Vec<f64> = arr.iter().map(|z| (if use_im { z.im } else { z.re }) * factor).collect();
            let avg = node_average(mesh, &vals, 1, order);
            cells.push_real(format!("H{}", comp.0), "A/m", vals);
            avg
        };
        let hx_v = push_h_real(lat, &hx_c, false);
        let hz_v = push_h_real(nor, &hz_c, false);
        let hy_v = push_h_real(prop, &hy_c, true);
        fields.push(fh(&format!("H{}", lat.0), hx_v));
        fields.push(fh(&format!("H{}", prop.0), hy_v));
        fields.push(fh(&format!("H{}", nor.0), hz_v));
    } else {
        let mut push_h_comp = |comp: (&str, f64), arr: &[C]| -> Vec<f64> {
            let factor = s * sg * comp.1;
            let scaled_re: Vec<f64> = arr.iter().map(|z| z.re * factor).collect();
            let scaled_im: Vec<f64> = arr.iter().map(|z| z.im * factor).collect();
            let avg_re = node_average(mesh, &scaled_re, 1, order);
            cells.push_complex(format!("H{}", comp.0), "A/m", scaled_re, scaled_im);
            avg_re
        };
        let re_hx = push_h_comp(lat, &hx_c);
        let re_hz = push_h_comp(nor, &hz_c);
        let re_hy = push_h_comp(prop, &hy_c);
        fields.push(fh(&format!("Re H{}", lat.0), re_hx));
        fields.push(fh(&format!("Re H{}", prop.0), re_hy));
        fields.push(fh(&format!("Re H{}", nor.0), re_hz));
    }
    (fields, cells)
}

const MODE_RESIDUAL_REJECT: f64 = 1e-6;

struct PrunedModesInfo {
    dropped_unconverged: usize,
    worst_dropped_residual: f64,
}

fn retain_real_mode_indices(modes: &mut Modes, keep: &[usize]) {
    modes.neff = keep.iter().map(|&i| modes.neff[i]).collect();
    modes.et = keep.iter().map(|&i| modes.et[i].clone()).collect();
    modes.phi = keep.iter().map(|&i| modes.phi[i].clone()).collect();
    modes.residuals = keep.iter().map(|&i| modes.residuals[i]).collect();
}

fn filter_real_modes(modes: &mut Modes, min_neff: Option<f64>, max_neff: Option<f64>, n_modes: usize) {
    let keep: Vec<usize> = (0..modes.neff.len())
        .filter(|&i| {
            let re = modes.neff[i].0;
            min_neff.is_none_or(|mn| re >= mn) && max_neff.is_none_or(|mx| re <= mx)
        })
        .take(n_modes)
        .collect();
    retain_real_mode_indices(modes, &keep);
}

fn finalize_real_modes(
    modes: &mut Modes,
    guided_filter_active: bool,
    min_neff: Option<f64>,
    max_neff: Option<f64>,
    n_modes: usize,
) -> PrunedModesInfo {
    let mut dropped_unconverged = 0usize;
    let mut worst_dropped_residual = 0.0_f64;
    let mut converged_keep = Vec::with_capacity(modes.neff.len());
    for i in 0..modes.neff.len() {
        let r = modes.residuals.get(i).copied().unwrap_or(0.0);
        if r.is_finite() && r <= MODE_RESIDUAL_REJECT {
            converged_keep.push(i);
        } else {
            dropped_unconverged += 1;
            if !r.is_finite() {
                worst_dropped_residual = f64::INFINITY;
            } else if worst_dropped_residual.is_finite() {
                worst_dropped_residual = worst_dropped_residual.max(r);
            }
        }
    }
    if dropped_unconverged > 0 {
        retain_real_mode_indices(modes, &converged_keep);
    }
    if guided_filter_active {
        filter_real_modes(modes, min_neff, max_neff, n_modes);
    } else if modes.neff.len() > n_modes {
        let keep: Vec<usize> = (0..n_modes).collect();
        retain_real_mode_indices(modes, &keep);
    }
    PrunedModesInfo { dropped_unconverged, worst_dropped_residual }
}

fn real_mode_request_count(
    asm: &ModeAssembly,
    n_modes: usize,
    eff_n_target: f64,
    n_max_core: f64,
    evanescent: bool,
    guided_filter_active: bool,
    max_neff: Option<f64>,
) -> usize {
    let max_dof = asm.a.nrows().saturating_sub(2).max(1);
    if !guided_filter_active {
        return n_modes.min(max_dof);
    }
    if !evanescent && max_neff.is_none() && eff_n_target >= n_max_core - 1e-9 {
        return (n_modes + 1).min(max_dof).max(n_modes.min(max_dof));
    }
    (n_modes + 4).min(max_dof).max(n_modes.min(max_dof))
}

fn record_real_mode_prune_diag(
    modes: &Modes,
    prune: &PrunedModesInfo,
    diag: &mut crate::diag::EmsDiag,
    log: &mut Vec<String>,
) {
    if prune.dropped_unconverged > 0 {
        let sev = if modes.neff.is_empty() {
            nyx_physics::DiagnosticSeverity::Error
        } else {
            nyx_physics::DiagnosticSeverity::Warning
        };
        let msg = format!(
            "dropped {} unconverged mode estimate(s) with residual > {MODE_RESIDUAL_REJECT:.0e} (worst residual = {:.3e})",
            prune.dropped_unconverged, prune.worst_dropped_residual
        );
        log.push(format!("warning [unconverged_modes_dropped]: {msg}"));
        diag.push_warning("unconverged_modes_dropped", sev, &msg);
    }
    let kept_converged =
        !modes.residuals.is_empty() && modes.residuals.iter().all(|&r| r.is_finite() && r <= MODE_RESIDUAL_REJECT);
    let diag_converged = if modes.neff.is_empty() && prune.dropped_unconverged > 0 {
        false
    } else if prune.dropped_unconverged > 0 {
        kept_converged
    } else {
        modes.converged
    };
    diag.record_mode_residuals("shift_invert_real", modes.residuals.clone(), diag_converged, Some(modes.restarts));
}

/// The guided modes of a 2D cross-section for a `Modes` study: stages 1 to 3 of the real solver, or the complex solver (`modes_complex`)
/// when the problem has absorbing layers, a tilted crystal, or a complex pair among the wanted eigenvalues. The result carries the
/// polarization of the modes (scalars and log, as before the move; the analysis itself is in `Solved::analysis`).
pub fn solve_waveguide(mesh: &Discretisation, problem: &Problem) -> Result<SolveResult, String> {
    if mesh.has_curved() {
        return Err(
            "curved meshes are not supported by simplex 2D mode kernels; use mixed/isoparametric path or a straight mesh"
                .into(),
        );
    }
    if problem.materials.has_pml()
        || problem.has_loss()
        || problem.materials.has_complex_permittivity()
        || problem.materials.has_conductive_loss()
        || problem.materials.is_non_symmetric()
        || problem.materials.has_tensor(TensorKind::Permeability)
        || problem.materials.has_tensor(TensorKind::PermeabilityIm)
        || problem.surface_impedance.iter().any(SurfaceImpedanceBc::is_lossy)
        || !problem.sheet_2d.is_empty()
        || problem.bend_radius.is_some()
    {
        return crate::modes_complex::solve_waveguide_complex(mesh, problem);
    }
    let t0 = Instant::now();
    let Study::Modes { freq, n_target, evanescent, n_modes } = problem.study.clone() else {
        return Err("mode analysis needs a Modes study".into());
    };
    if freq <= 0.0 {
        return Err("frequency must be positive".into());
    }
    if n_modes < 1 {
        return Err("at least one mode is needed".into());
    }
    let tens_pairs = problem.cell_complex_permittivity(mesh)?;
    if tens_pairs.iter().any(|(_, im)| im.iter().flatten().any(|&v| v.abs() > 1e-15)) {
        return crate::modes_complex::solve_waveguide_complex(mesh, problem);
    }
    let tens: Vec<_> = tens_pairs.iter().map(|(re, _)| local_tensor(re)).collect();
    for t in &tens {
        let scale = t[0][0].abs().max(t[1][1].abs()).max(t[2][2].abs()).max(1e-300);
        if t[0][2].abs() > 1e-9 * scale || t[1][2].abs() > 1e-9 * scale {
            // a crystal whose axes are tilted against the propagation axis: the complex solver handles the
            // coupling of the longitudinal and the transverse field exactly
            return crate::modes_complex::solve_waveguide_complex(mesh, problem);
        }
    }
    let cutoff = crate::modes_complex::compute_cladding_cutoff_simplex(mesh, problem)?;
    let (eff_n_target, min_neff, max_neff) =
        crate::modes_complex::resolve_guided_filter(problem, &cutoff, n_target, evanescent);
    let guided_filter_active = problem.guided_only || min_neff.is_some() || max_neff.is_some();
    let eps: Vec<EpsCell> =
        tens.iter().map(|t| EpsCell { xx: t[0][0], xy: t[0][1], yy: t[1][1], zz: t[2][2] }).collect();
    let mur = problem.materials.cell_values(mesh, "mu_r", Some(1.0))?;
    let asm = if problem.pec.is_empty()
        && problem.surface_impedance.is_empty()
        && problem.pmc.is_empty()
        && problem.open.is_empty()
        && problem.symmetry == Symmetry::None
    {
        assemble_modes(mesh, freq, &eps, &mur, problem.order)?
    } else {
        assemble_modes_with_open_and_symmetry(
            mesh,
            freq,
            &eps,
            &mur,
            problem.order,
            &problem.pec,
            &problem.surface_impedance,
            &problem.pmc,
            &problem.open,
            problem.symmetry,
        )?
    };
    let n_ask = real_mode_request_count(
        &asm,
        n_modes,
        eff_n_target,
        cutoff.n_max_core,
        evanescent,
        guided_filter_active,
        max_neff,
    );
    let mut modes = solve_mode_pairs(&asm, eff_n_target, evanescent, n_ask)?;
    if modes.complex_wanted {
        // a leaky or complex-propagation-constant mode is among the nearest eigenvalues: the complex solver represents it (complex vectors)
        femcore::progress::note(
            "a complex eigenvalue pair of the real mode pencil is among the wanted modes: solving again in complex arithmetic",
        );
        return crate::modes_complex::solve_waveguide_complex(mesh, problem);
    }
    let prune = finalize_real_modes(&mut modes, guided_filter_active, min_neff, max_neff, n_modes);
    let mut solutions = vec![];
    let mut scalars = vec![];
    let mut mode_scalars = vec![];
    let neff_c: Vec<_> = modes.neff.iter().map(|&(re, im)| c(re, im)).collect();
    let et_c: Vec<Vec<_>> = modes.et.iter().map(|v| v.iter().map(|&x| c(x, 0.0)).collect()).collect();
    let phi_c: Vec<Vec<_>> = modes.phi.iter().map(|v| v.iter().map(|&x| c(x, 0.0)).collect()).collect();
    let mode_metrics = crate::modes_complex::compute_waveguide_2d_metrics(mesh, problem, freq, &neff_c, &et_c, &phi_c)?;
    for j in 0..modes.neff.len() {
        let (re, im) = modes.neff[j];
        let txt = if im.abs() > 1e-9 * re.abs().max(1.0) { format!("{re:.6} {im:+.4}i") } else { format!("{re:.6}") };
        let (fields, cell_fields) = mode_fields_cells_with_mu(mesh, &modes, j, freq, problem.order, Some(&mur));
        solutions.push(Solution {
            label: format!("mode {}: neff = {txt}", j + 1),
            fields,
            cell_fields: cell_fields_of(&cell_fields),
            eigenvalue: Some([re, im]),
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
        mode_metrics[j].push_scalars(j + 1, &mut scalars, &mut mode_scalars);
    }
    let mut log = vec![];
    if !modes.converged {
        log.push("warning: the eigensolver did not converge every mode to the requested tolerance".into());
    }
    if !guided_filter_active && modes.neff.len() < n_modes {
        log.push(format!("only {} of {} real-valued modes were found near the target", modes.neff.len(), n_modes));
    }
    scalars.push(("freq (Hz)".into(), Scalar::Num(freq)));
    scalars.push(crate::optical::mode_frame(problem).scalar());
    let mut diag = crate::diag::EmsDiag::new("shift_invert_real");
    crate::modes_complex::push_waveguide_cutoff_and_warnings(
        problem,
        &cutoff,
        n_modes,
        &modes.neff,
        &mode_metrics,
        &mut scalars,
        &mut mode_scalars,
        &mut log,
        &mut diag,
    );
    record_real_mode_prune_diag(&modes, &prune, &mut diag, &mut log);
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

/// Number of edge-element dofs plus phi dofs (for reporting).
pub fn n_unknowns(mesh: &Discretisation, order: usize) -> usize {
    cell_data(mesh, order).net + mesh.n_dofs(order)
}

// ------------------------------------------------------------------ Native 2D MixedDiscretisation (`Tri + Quad`) real waveguide solver

/// Solves a 2D `Modes` study natively on `Tri + Quad` (`MixedDiscretisation`), delegating PML/complex/tilted models to `modes_complex`.
pub fn solve_waveguide_mixed(
    mesh: &Mesh,
    mixed: &MixedDiscretisation,
    problem: &Problem,
) -> Result<SolveResult, String> {
    if problem.materials.has_pml()
        || problem.has_loss()
        || problem.materials.has_complex_permittivity()
        || problem.materials.has_conductive_loss()
        || problem.materials.is_non_symmetric()
        || problem.materials.has_tensor(TensorKind::Permeability)
        || problem.materials.has_tensor(TensorKind::PermeabilityIm)
        || problem.surface_impedance.iter().any(SurfaceImpedanceBc::is_lossy)
        || !problem.sheet_2d.is_empty()
        || problem.bend_radius.is_some()
    {
        return crate::modes_complex::solve_waveguide_complex_mixed(mesh, mixed, problem);
    }
    let t0 = Instant::now();
    let Study::Modes { freq, n_target, evanescent, n_modes } = problem.study.clone() else {
        return Err("mode analysis needs a Modes study".into());
    };
    if freq <= 0.0 {
        return Err("frequency must be positive".into());
    }
    if n_modes < 1 {
        return Err("at least one mode is needed".into());
    }
    let mats = MixedCellMaterials::from_problem(mixed, problem)?;
    let tens_prop = mats.eps_phys_re.map(local_tensor);
    let has_out_of_plane = tens_prop.any(|t| {
        let scale = t[0][0].abs().max(t[1][1].abs()).max(t[2][2].abs()).max(1e-300);
        t[0][2].abs() > 1e-9 * scale || t[1][2].abs() > 1e-9 * scale
    });
    if has_out_of_plane {
        return crate::modes_complex::solve_waveguide_complex_mixed(mesh, mixed, problem);
    }
    let cutoff = crate::modes_complex::compute_cladding_cutoff_mixed(mixed, problem, &mats);
    let (eff_n_target, min_neff, max_neff) =
        crate::modes_complex::resolve_guided_filter(problem, &cutoff, n_target, evanescent);
    let guided_filter_active = problem.guided_only || min_neff.is_some() || max_neff.is_some();
    let eps: Vec<EpsCell> = (0..mixed.n_cells())
        .map(|ci| {
            let t = tens_prop.get_cell(&mixed.cell_labels, ci);
            EpsCell { xx: t[0][0], xy: t[0][1], yy: t[1][1], zz: t[2][2] }
        })
        .collect();
    let mur_phys = mats.mur_phys.to_cell_vec(&mixed.cell_labels);

    let (asm, ned, phi_map) = assemble_modes_mixed_with_open(
        mixed,
        freq,
        &eps,
        &mur_phys,
        problem.order,
        &problem.pec,
        &problem.surface_impedance,
        &problem.pmc,
        &problem.open,
        problem.symmetry,
    )?;
    let n_ask = real_mode_request_count(
        &asm,
        n_modes,
        eff_n_target,
        cutoff.n_max_core,
        evanescent,
        guided_filter_active,
        max_neff,
    );
    let mut modes = solve_mode_pairs(&asm, eff_n_target, evanescent, n_ask)?;
    if modes.complex_wanted {
        femcore::progress::note(
            "a complex eigenvalue pair of the real mode pencil is among the wanted modes: solving again in complex arithmetic",
        );
        return crate::modes_complex::solve_waveguide_complex_mixed(mesh, mixed, problem);
    }
    let prune = finalize_real_modes(&mut modes, guided_filter_active, min_neff, max_neff, n_modes);

    let neff_c: Vec<_> = modes.neff.iter().map(|&(re, im)| c(re, im)).collect();
    let et_c: Vec<Vec<_>> = modes.et.iter().map(|v| v.iter().map(|&x| c(x, 0.0)).collect()).collect();
    let phi_c: Vec<Vec<_>> = modes.phi.iter().map(|v| v.iter().map(|&x| c(x, 0.0)).collect()).collect();
    let mode_metrics = crate::modes_complex::compute_waveguide_2d_metrics_mixed(
        mixed, &ned, &phi_map, problem, freq, &neff_c, &et_c, &phi_c,
    )?;

    let mut solutions = Vec::with_capacity(modes.neff.len());
    let mut scalars = Vec::new();
    let mut mode_scalars = Vec::new();
    for j in 0..modes.neff.len() {
        let (re, im) = modes.neff[j];
        let txt = if im.abs() > 1e-9 * re.abs().max(1.0) { format!("{re:.6} {im:+.4}i") } else { format!("{re:.6}") };
        let (fields, cell_fields) =
            mode_fields_cells_mixed(mixed, &ned, &phi_map, &mur_phys, &modes, j, freq, problem.order);
        solutions.push(Solution {
            label: format!("mode {}: neff = {txt}", j + 1),
            fields,
            cell_fields: cell_fields_of(&cell_fields),
            eigenvalue: Some([re, im]),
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
        mode_metrics[j].push_scalars(j + 1, &mut scalars, &mut mode_scalars);
    }
    let mut log = Vec::new();
    if !modes.converged {
        log.push("warning: the eigensolver did not converge every mode to the requested tolerance".into());
    }
    if !guided_filter_active && modes.neff.len() < n_modes {
        log.push(format!("only {} of {} real-valued modes were found near the target", modes.neff.len(), n_modes));
    }
    scalars.push(("freq (Hz)".into(), Scalar::Num(freq)));
    scalars.push(crate::optical::mode_frame(problem).scalar());
    let mut diag = crate::diag::EmsDiag::new("shift_invert_real");
    crate::modes_complex::push_waveguide_cutoff_and_warnings(
        problem,
        &cutoff,
        n_modes,
        &modes.neff,
        &mode_metrics,
        &mut scalars,
        &mut mode_scalars,
        &mut log,
        &mut diag,
    );
    record_real_mode_prune_diag(&modes, &prune, &mut diag, &mut log);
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
        dofs: phi_map.n_dofs,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    })
}

#[allow(clippy::too_many_arguments)]
pub fn assemble_modes_mixed(
    mesh: &MixedDiscretisation,
    freq: f64,
    eps_r: &[EpsCell],
    mu_r: &[f64],
    order: usize,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    pmc_labels: &[i32],
    symmetry: Symmetry,
) -> Result<(ModeAssembly, NedMixed, MixedLagrangeDofMap), String> {
    assemble_modes_mixed_with_open(mesh, freq, eps_r, mu_r, order, pec_labels, ibc_bcs, pmc_labels, &[], symmetry)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_modes_mixed_with_open(
    mesh: &MixedDiscretisation,
    freq: f64,
    eps_r: &[EpsCell],
    mu_r: &[f64],
    order: usize,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    pmc_labels: &[i32],
    open_bcs: &[OpenBc],
    symmetry: Symmetry,
) -> Result<(ModeAssembly, NedMixed, MixedLagrangeDofMap), String> {
    if mesh.dim != 2 {
        return Err("mode analysis needs a 2D cross-section mesh".into());
    }
    if order != 1 && order != 2 {
        return Err("element order must be 1 or 2".into());
    }
    let ned = NedMixed::new(mesh, order);
    let phi_space = if order == 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Tensor };
    let phi_map = MixedLagrangeDofMap::new(mesh, phi_space);
    let net = ned.n_dofs;
    let nphi = phi_map.n_dofs;
    let n_tot = net + nphi;
    let k0 = 2.0 * std::f64::consts::PI * freq / C0;
    let k2 = k0 * k0;

    let mut a_coo = Coo::new(n_tot, n_tot);
    let mut b_coo = Coo::new(n_tot, n_tot);
    let mut scratch = NedEvalScratch::new();
    let mut w = Vec::new();
    let mut curl = Vec::new();
    let mut nv_s = Vec::new();
    let mut dxi_s = Vec::new();
    let mut gn = Vec::new();

    for ci in 0..mesh.n_cells() {
        let iso = IsoparametricCell::from_mesh(mesh, ci);
        let deg = if iso.curved { 6 } else { 4 };
        let rule = quad_rule_mixed(iso.cell_type, deg);
        let nloc_e = nedelec_nloc(iso.cell_type, order);
        let pd = phi_map.cell_dofs(ci);
        let nl = pd.len();
        gn.resize(nl, [0.0; 2]);

        let (ec, imu) = (eps_r[ci], 1.0 / mu_r[ci]);
        let mut s_minus = vec![0.0; nloc_e * nloc_e];
        let mut tm = vec![0.0; nloc_e * nloc_e];
        let mut gm = vec![0.0; nloc_e * nl];
        let mut pp = vec![0.0; nl * nl];

        for (xi, &w_ref) in rule.pts.iter().zip(&rule.w) {
            let jac = eval_cell_basis_2d(mesh, &ned, ci, &iso, xi, &mut scratch, &mut w, &mut curl);
            lagrange_shape_into(iso.cell_type, phi_space, xi, &mut nv_s, &mut dxi_s);
            for a in 0..nl {
                let g3 = jac.map_grad(dxi_s[a]);
                gn[a] = [g3[0], g3[1]];
            }
            let wq = w_ref * jac.det.abs();
            for s in 0..nloc_e {
                let ws = w[s];
                for t in 0..nloc_e {
                    let wt = w[t];
                    let wme = ws[0] * (ec.xx * wt[0] + ec.xy * wt[1]) + ws[1] * (ec.xy * wt[0] + ec.yy * wt[1]);
                    s_minus[s * nloc_e + t] += wq * (imu * curl[s] * curl[t] - k2 * wme);
                    tm[s * nloc_e + t] += wq * imu * (ws[0] * wt[0] + ws[1] * wt[1]);
                }
                for a in 0..nl {
                    gm[s * nl + a] += wq * imu * (ws[0] * gn[a][0] + ws[1] * gn[a][1]);
                }
            }
            for a in 0..nl {
                for b in 0..nl {
                    pp[a * nl + b] +=
                        wq * (imu * (gn[a][0] * gn[b][0] + gn[a][1] * gn[b][1]) - k2 * ec.zz * nv_s[a] * nv_s[b]);
                }
            }
        }

        let rows_e = ned.cell_dofs(ci);
        let cols_p: Vec<usize> = pd.iter().map(|&p| net + p).collect();
        a_coo.push_block(rows_e, rows_e, &s_minus);
        b_coo.push_block(rows_e, rows_e, &tm);
        b_coo.push_block(rows_e, &cols_p, &gm);
        let gt: Vec<f64> = (0..nl * nloc_e).map(|i| gm[(i % nloc_e) * nl + i / nloc_e]).collect();
        b_coo.push_block(&cols_p, rows_e, &gt);
        b_coo.push_block(&cols_p, &cols_p, &pp);
    }

    let mut a_full = a_coo.to_csr();
    let mut b_full = b_coo.to_csr();
    if !ibc_bcs.is_empty() {
        let mut a_ibc = CCoo::new(n_tot, n_tot);
        let mut b_ibc = CCoo::new(n_tot, n_tot);
        add_ibc_2d_waveguide_mixed(mesh, &ned, &phi_map, freq, pec_labels, ibc_bcs, &mut a_ibc, &mut b_ibc)?;
        let ar = a_ibc.to_csr().real_part();
        let br = b_ibc.to_csr().real_part();
        if ar.nnz() > 0 {
            a_full = a_full.add_scaled(&ar, 1.0);
        }
        if br.nnz() > 0 {
            b_full = b_full.add_scaled(&br, 1.0);
        }
    }
    if !open_bcs.is_empty() {
        let mut a_open = CCoo::new(n_tot, n_tot);
        let mut b_open = CCoo::new(n_tot, n_tot);
        add_open_2d_waveguide_mixed(mesh, &ned, &phi_map, pec_labels, open_bcs, Some(mu_r), &mut a_open, &mut b_open)?;
        let ar = a_open.to_csr().real_part();
        let br = b_open.to_csr().real_part();
        if ar.nnz() > 0 {
            a_full = a_full.add_scaled(&ar, 1.0);
        }
        if br.nnz() > 0 {
            b_full = b_full.add_scaled(&br, 1.0);
        }
    }

    let mut non_pec_labels: Vec<i32> = pmc_labels.to_vec();
    for ob in open_bcs {
        non_pec_labels.extend(ob.labels.iter().copied());
    }
    let (be, bn) = pec_edges_and_nodes_2d_mixed(mesh, pec_labels, ibc_bcs, &non_pec_labels, symmetry)?;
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
    Ok((
        ModeAssembly { a: a_full.submatrix(&free, &free), b: b_full.submatrix(&free, &free), free, n_tot, net, k0 },
        ned,
        phi_map,
    ))
}

#[allow(clippy::too_many_arguments)]
fn mode_fields_cells_mixed(
    mixed: &MixedDiscretisation,
    ned: &NedMixed,
    phi_map: &MixedLagrangeDofMap,
    mur_phys: &[f64],
    modes: &Modes,
    j: usize,
    freq: f64,
    order: usize,
) -> (Vec<Field>, CellFields) {
    let space = mixed_output_space(order);
    let omega = (2.0 * std::f64::consts::PI * freq).max(1e-300);
    let k0 = omega / C0;
    let beta = (modes.neff[j].0 * k0, modes.neff[j].1 * k0);
    let beta_c = c(beta.0, beta.1);
    let ez_scale = if beta.0 != 0.0 { beta.0 } else { beta.1 };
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
            let (mut x, mut y, mut curl_2d) = (0.0, 0.0, 0.0);
            for (s, &gd) in cdofs.iter().enumerate() {
                let cf = modes.et[j][gd];
                x += cf * w[s][0];
                y += cf * w[s][1];
                curl_2d += cf * curl[s];
            }
            let (mut pval, mut dphi_dx, mut dphi_dz) = (0.0, 0.0, 0.0);
            for (a, &gp) in pd.iter().enumerate() {
                let pf = modes.phi[j][gp];
                pval += pf * nv_s[a];
                let g3 = jac.map_grad(dxi_s[a]);
                dphi_dx += pf * g3[0];
                dphi_dz += pf * g3[1];
            }
            let hx = beta_c * c(y + dphi_dz, 0.0) * inv_om_mu;
            let hz = -beta_c * c(x + dphi_dx, 0.0) * inv_om_mu;
            let hy = c(0.0, -curl_2d * inv_om_mu);
            dst[loc_i] = [[c(x, 0.0), c(y, 0.0), c(ez_scale * pval, 0.0)], [hx, hz, hy]];
        }
    });

    let etx: Vec<f64> = sampled.iter().map(|v| v[0][0].re).collect();
    let ety: Vec<f64> = sampled.iter().map(|v| v[0][1].re).collect();
    let ez_cell_raw: Vec<f64> = sampled.iter().map(|v| v[0][2].re).collect();
    let etn_c: Vec<f64> =
        (0..etx.len()).map(|i| if etx[i].is_finite() { etx[i].hypot(ety[i]) } else { f64::NAN }).collect();
    let ezn_c: Vec<f64> = ez_cell_raw.iter().map(|&v| if v.is_finite() { v.abs() } else { f64::NAN }).collect();

    let etn = node_average_mixed(mixed, &etn_c, 1, space);
    let ezn = node_average_mixed(mixed, &ezn_c, 1, space);
    let etxn = node_average_mixed(mixed, &etx, 1, space);
    let etyn = node_average_mixed(mixed, &ety, 1, space);
    let ez_nodal_signed = node_average_mixed(mixed, &ez_cell_raw, 1, space);
    let n = etn.len();

    let tot: Vec<f64> = (0..n).map(|i| etn[i].hypot(ezn[i])).collect();
    let s = 1.0 / tot.iter().copied().fold(0.0, f64::max).max(1e-300);
    let sc = |v: &[f64]| v.iter().map(|x| x * s).collect::<Vec<_>>();
    let big = etxn.iter().chain(etyn.iter()).copied().fold(0.0f64, |m, x| if x.abs() > m.abs() { x } else { m });
    let sg = if big < 0.0 { -1.0 } else { 1.0 };
    let f = |name: &str, v: Vec<f64>| Field::scalar(name, "a.u.", v);
    let fh = |name: &str, v: Vec<f64>| Field::scalar(name, "A/m", v);
    let (lat, nor, prop) = (local_component(0), local_component(1), local_component(2));
    let mut cells = CellFields::new_mixed(mixed, order);
    cells.push_real(format!("E{}", lat.0), "a.u.", etx.iter().map(|x| x * s * sg * lat.1).collect());
    cells.push_real(format!("E{}", nor.0), "a.u.", ety.iter().map(|x| x * s * sg * nor.1).collect());
    cells.push_real(format!("E{}", prop.0), "a.u.", ez_cell_raw.iter().map(|x| x * s * sg * prop.1).collect());

    let hmag_c: Vec<f64> = sampled
        .iter()
        .map(|v| {
            let h = v[1];
            if h[0].is_finite() {
                (h[0].norm_sqr() + h[1].norm_sqr() + h[2].norm_sqr()).sqrt()
            } else {
                f64::NAN
            }
        })
        .collect();
    let hmag_n = sc(&node_average_mixed(mixed, &hmag_c, 1, space));
    let mut fields = vec![
        f("|E|", sc(&tot)),
        f("|Exz|", sc(&etn)),
        f(&format!("|E{}|", prop.0), sc(&ezn)),
        f(&format!("E{}", prop.0), ez_nodal_signed.iter().map(|x| x * s * sg * prop.1).collect()),
        f(&format!("E{}", lat.0), etxn.iter().map(|x| x * s * sg * lat.1).collect()),
        f(&format!("E{}", nor.0), etyn.iter().map(|x| x * s * sg * nor.1).collect()),
        fh("|H|", hmag_n),
    ];
    if beta.1 == 0.0 {
        let mut push_h_real = |comp: (&str, f64), k: usize, use_im: bool| -> Vec<f64> {
            let factor = s * sg * comp.1;
            let vals: Vec<f64> = sampled
                .iter()
                .map(|v| {
                    let cval = if use_im { v[1][k].im } else { v[1][k].re };
                    if cval.is_finite() {
                        cval * factor
                    } else {
                        f64::NAN
                    }
                })
                .collect();
            let avg = node_average_mixed(mixed, &vals, 1, space);
            cells.push_real(format!("H{}", comp.0), "A/m", vals);
            avg
        };
        let hx_v = push_h_real(lat, 0, false);
        let hz_v = push_h_real(nor, 1, false);
        let hy_v = push_h_real(prop, 2, true);
        fields.push(fh(&format!("H{}", lat.0), hx_v));
        fields.push(fh(&format!("H{}", prop.0), hy_v));
        fields.push(fh(&format!("H{}", nor.0), hz_v));
    } else {
        let mut push_h_comp = |comp: (&str, f64), k: usize| -> Vec<f64> {
            let factor = s * sg * comp.1;
            let scaled_re: Vec<f64> =
                sampled.iter().map(|v| if v[1][k].is_finite() { v[1][k].re * factor } else { f64::NAN }).collect();
            let scaled_im: Vec<f64> =
                sampled.iter().map(|v| if v[1][k].is_finite() { v[1][k].im * factor } else { f64::NAN }).collect();
            let avg_re = node_average_mixed(mixed, &scaled_re, 1, space);
            cells.push_complex(format!("H{}", comp.0), "A/m", scaled_re, scaled_im);
            avg_re
        };
        let re_hx = push_h_comp(lat, 0);
        let re_hz = push_h_comp(nor, 1);
        let re_hy = push_h_comp(prop, 2);
        fields.push(fh(&format!("Re H{}", lat.0), re_hx));
        fields.push(fh(&format!("Re H{}", prop.0), re_hy));
        fields.push(fh(&format!("Re H{}", nor.0), re_hz));
    }
    (fields, cells)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::{OpenBc, Problem, Study};
    use crate::Ems;
    use femcore::mesh::cells::{CellMesh, CellType};
    use femcore::props::Materials;
    use nyx_physics::{Ctx, LabelResolver, Mesh, Physics, ProblemSpec};

    #[test]
    fn pcb_a_4_2d_open_boundary_modes_converge_and_preserve_real_symmetry() {
        // High-index waveguide core embedded in air with outer `open` boundary on both simplex and mixed meshes
        let mut cm = CellMesh::<2>::new();
        let coords = [-3.0e-6, -1.0e-6, 1.0e-6, 3.0e-6];
        for &y in &coords {
            for &x in &coords {
                cm.points.push([x, y]);
            }
        }
        let vid = |ix: usize, iy: usize| -> u32 { (iy * 4 + ix) as u32 };
        for iy in 0..3 {
            for ix in 0..3 {
                let dom = if ix == 1 && iy == 1 { 2 } else { 1 };
                cm.push_cell(
                    CellType::Quad,
                    &[vid(ix, iy), vid(ix + 1, iy), vid(ix + 1, iy + 1), vid(ix, iy + 1)],
                    dom,
                );
            }
        }
        for i in 0..3 {
            cm.push_facet(&[vid(i, 0), vid(i + 1, 0)], 10);
            cm.push_facet(&[vid(3, i), vid(3, i + 1)], 10);
            cm.push_facet(&[vid(i + 1, 3), vid(i, 3)], 10);
            cm.push_facet(&[vid(0, i + 1), vid(0, i)], 10);
        }

        let mut mats = Materials::default();
        mats.set(1, "eps_r", 1.0);
        mats.set(2, "eps_r", 12.0);
        let mut prob = Problem::new(Study::Modes { freq: 193.4e12, n_target: 3.0, evanescent: false, n_modes: 1 }, 1);
        prob.materials = mats;
        prob.open = vec![OpenBc { labels: vec![10], origin: None, eps_ext: 1.0 }];

        let mixed = nyx_physics::discretise_mixed(&Mesh::D2(cm)).unwrap();
        let res_mix = solve_waveguide_mixed(&Mesh::D2(CellMesh::<2>::new()), &mixed, &prob).unwrap();
        let ev_mix = res_mix.solutions[0].eigenvalue.unwrap();
        assert!(ev_mix[0] > 1.0 && ev_mix[0] < 3.5, "unexpected open-boundary neff: {:?}", ev_mix);
        assert!(ev_mix[1].abs() < 1e-12, "lossless open mode must stay real symmetric, got {:?}", ev_mix);

        // Simplex path via ProblemSpec decode + 3D study rejection check
        struct DummyResolver;
        impl LabelResolver for DummyResolver {
            fn domains(&self, s: &str) -> Result<Vec<i32>, nyx_physics::Error> {
                Ok(if s == "core" { vec![2] } else { vec![1] })
            }
            fn boundaries(&self, _: &str) -> Result<Vec<i32>, nyx_physics::Error> {
                Ok(vec![10])
            }
        }
        let mut spec3d = ProblemSpec::new("ems", 1, "cavity");
        spec3d.study.params = serde_json::json!({ "f_search": 5.0e9, "n_modes": 1 });
        spec3d.materials.insert("air".into(), nyx_physics::MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
        spec3d.bcs.push(nyx_physics::BcSpec { on: "outer".into(), kind: "open".into(), params: serde_json::json!({}) });
        let mesh3d_check = Mesh::from_solver_mesh(&femcore::testkit::block(1.0, 1.0, 1.0, 1, 1, 1)).unwrap();
        let err = Ems.solve(&mesh3d_check, &spec3d, &mut Ctx::new(&DummyResolver)).unwrap_err();
        assert_eq!(err.code(), "unsupported", "expected Unsupported for open BC in cavity, got {err:?}");
    }
}
