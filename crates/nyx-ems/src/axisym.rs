// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Electromagnetic eigenmodes of a body of revolution (ring resonators, disks, coaxial and spherical cavities)
//! with azimuthal dependence `exp(-i m theta)` on the `(r >= 0, z)` meridian half-plane (`mesh x = r`, `mesh z = z`;
//! `theta` is wafer `y`, so `m > 0` runs along `+y`).
//!
//! Unknowns: meridian `(E_r, E_z)` in Nedelec `H(curl)` (`order = 1` or `2`) paired with the covariant scaled
//! azimuthal potential `\Psi = i r E_theta` (`E_theta = -i \Psi / r`) in exact de Rham partner Lagrange `H^1`
//! (`P_1`/`P_2` on triangles, `Q_1`/`Q_2` `Order2Tensor` on quadrilaterals). Using `\Psi = i r E_theta`:
//! - eliminates `1/r` dipole locking at `|m| = 1` and keeps every discrete gradient `(grad phi, m phi)` strictly
//!   in `ker(curl_m)` at `\lambda = 0`,
//! - enforces exact `m`-dependent regularity on exterior `r = 0` symmetry-axis facets (`\Psi = 0` for all `m`;
//!   meridian tangential `E_z` free for `m = 0` and fixed to `0` for `|m| >= 1`),
//! - makes `A` and `B` real symmetric without PML and complex symmetric under Cylindrical / Spherical / Cartesian PMLs
//!   evaluated point-by-point via `femcore::pml::{pml_jacobian, pullback_maxwell}`.

use crate::ibc::{add_ibc_2d_axisym, add_ibc_2d_axisym_mixed, pec_edges_and_nodes_2d};
use crate::mixed_ops::{
    complex_eps_c3, iso_mu_inv_c3, mixed_output_space, sample_mixed_cell_nodes, EmPmlTable, MixedCellMaterials, C3,
};
use crate::modes::C0;
use crate::problem::{Problem, Study, SurfaceImpedanceBc};
use femcore::edge::{cell_data, edge_basis, tri_g, CellData};
use femcore::edge_mixed::{eval_cell_basis_2d, nedelec_nloc, NedEvalScratch, NedMixed};
use femcore::fem::*;
use femcore::fem_mixed::{lagrange_shape_into, quad_rule_mixed, IsoparametricCell, LagrangeSpace, MixedLagrangeDofMap};
use femcore::fields::{local_bary, node_average, node_average_mixed, CellFields};
use femcore::linalg::csr::{c, CCoo, CCsr, C};
use femcore::linalg::driver::eigs_complex;
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::optical::{fine_rule, EPS0, MU0};
use femcore::props::{Materials, Pml, TensorKind};
use femcore::section::plane_tensor;
use nyx_physics::{cell_fields_of, Discretisation, Field, Mesh, Scalar, Solution, SolveResult};
use std::time::Instant;

/// Material data of every cell of an axisymmetric problem in `(0 = r, 1 = z, 2 = theta)` order.
#[derive(Clone, Debug)]
pub struct AxiMaterial {
    pub eps: Vec<[C; 3]>,
    pub mu: Vec<[C; 3]>,
    pub eps_c3: Vec<C3>,
    pub mu_inv_c3: Vec<C3>,
    pub pml: Option<EmPmlTable>,
}

fn diag_to_c3(d: [C; 3]) -> C3 {
    let z = c(0.0, 0.0);
    [[d[0], z, z], [z, d[1], z], [z, z, d[2]]]
}

fn inv_diag_to_c3(d: [C; 3]) -> C3 {
    let one = c(1.0, 0.0);
    let z = c(0.0, 0.0);
    [[one / d[0], z, z], [z, one / d[1], z], [z, z, one / d[2]]]
}

impl AxiMaterial {
    /// Isotropic `eps_r = n^2` and `mu_r = 1` per domain (`index`: refractive index per domain label, default 1).
    pub fn from_indices(mesh: &Discretisation, index: &std::collections::BTreeMap<i32, f64>) -> AxiMaterial {
        let eps: Vec<[C; 3]> = (0..mesh.n_cells())
            .map(|ci| {
                let n = index.get(&mesh.cell_labels[ci]).copied().unwrap_or(1.0);
                [c(n * n, 0.0); 3]
            })
            .collect();
        let mu = vec![[c(1.0, 0.0); 3]; eps.len()];
        let eps_c3 = eps.iter().copied().map(diag_to_c3).collect();
        let mu_inv_c3 = mu.iter().copied().map(inv_diag_to_c3).collect();
        AxiMaterial { eps, mu, eps_c3, mu_inv_c3, pml: None }
    }

    /// `eps_r` and `mu_r` per domain from the problem's materials (default 1), absorbing layers (`Materials::pml`) included.
    pub fn from_materials(mesh: &Discretisation, m: &Materials) -> Result<AxiMaterial, String> {
        Self::from_materials_at_freq(mesh, m, 0.0)
    }

    /// Like [`Self::from_materials`], passing `f_ref` for `auto_scale` PML calibration.
    pub fn from_materials_at_freq(mesh: &Discretisation, m: &Materials, f_ref: f64) -> Result<AxiMaterial, String> {
        let nc = mesh.n_cells();
        let tens = m.cell_complex_permittivity(mesh, Some(1.0))?;
        let mur = m.cell_values(mesh, "mu_r", Some(1.0))?;
        let mut eps = Vec::with_capacity(nc);
        let mut mu = Vec::with_capacity(nc);
        let mut eps_c3 = Vec::with_capacity(nc);
        let mut mu_inv_c3 = Vec::with_capacity(nc);
        for ci in 0..nc {
            let re_rz = plane_tensor(&tens[ci].0, 2);
            let im_rz = plane_tensor(&tens[ci].1, 2);
            let ec = complex_eps_c3(&re_rz, &im_rz);
            eps.push([ec[0][0], ec[1][1], ec[2][2]]);
            mu.push([c(mur[ci], 0.0); 3]);
            eps_c3.push(ec);
            mu_inv_c3.push(iso_mu_inv_c3(mur[ci]));
        }
        let pml_table = EmPmlTable::from_simplex(mesh, m, f_ref, true, false);
        let pml = pml_table.has_any().then_some(pml_table);
        Ok(AxiMaterial { eps, mu, eps_c3, mu_inv_c3, pml })
    }

    /// Like [`Self::from_materials_at_freq`], evaluating cell-wise permittivity through [`Problem::cell_complex_permittivity`]
    /// so thermo-optic, electro-optic, and photoelastic perturbations are included.
    pub fn from_problem_at_freq(mesh: &Discretisation, problem: &Problem, f_ref: f64) -> Result<AxiMaterial, String> {
        let nc = mesh.n_cells();
        let tens = problem.cell_complex_permittivity(mesh)?;
        let mur = problem.materials.cell_values(mesh, "mu_r", Some(1.0))?;
        let mut eps = Vec::with_capacity(nc);
        let mut mu = Vec::with_capacity(nc);
        let mut eps_c3 = Vec::with_capacity(nc);
        let mut mu_inv_c3 = Vec::with_capacity(nc);
        for ci in 0..nc {
            let re_rz = plane_tensor(&tens[ci].0, 2);
            let im_rz = plane_tensor(&tens[ci].1, 2);
            let ec = complex_eps_c3(&re_rz, &im_rz);
            eps.push([ec[0][0], ec[1][1], ec[2][2]]);
            mu.push([c(mur[ci], 0.0); 3]);
            eps_c3.push(ec);
            mu_inv_c3.push(iso_mu_inv_c3(mur[ci]));
        }
        let pml_table = EmPmlTable::from_simplex(mesh, &problem.materials, f_ref, true, false);
        let pml = pml_table.has_any().then_some(pml_table);
        Ok(AxiMaterial { eps, mu, eps_c3, mu_inv_c3, pml })
    }

    /// Attaches a curvilinear/Cartesian PML table (`EmPmlTable`) so assembly and field evaluation
    /// sample `s_theta = r_tilde / r` at Gauss quadrature points (R6d).
    pub fn with_pml(mut self, mesh: &Discretisation, pml: &std::collections::BTreeMap<i32, Pml>) -> AxiMaterial {
        let m = Materials { pml: pml.clone(), ..Default::default() };
        let table = EmPmlTable::from_simplex(mesh, &m, 1e9, true, false);
        self.pml = table.has_any().then_some(table);
        self
    }
}

/// Modes of one azimuthal order.
pub struct AxiModes {
    pub m: f64,
    /// real parts of the frequencies (Hz), sorted by distance to `f_target` (ascending `Re(f)` tie-breaker)
    pub freqs: Vec<f64>,
    /// complex frequencies (Hz): the imaginary part is the radiation loss (with absorbing layers), `Q = Re / (2 |Im|)`
    pub freqs_c: Vec<C>,
    /// coefficient vectors over all dofs (`net` edge dofs for `(E_r, E_z)` then Lagrange dofs of `\Psi = i r E_theta`)
    pub vectors: Vec<Vec<C>>,
    pub residuals: Vec<f64>,
    pub restarts: usize,
    pub matvecs: usize,
    pub order: usize,
    pub converged: bool,
    /// nearest raw candidate real frequency (Hz) returned by the eigensolver even if filtered out (`P2-1`)
    pub nearest_candidate_hz: Option<f64>,
}

/// Fields of one mode at a point in `(0 = r, 1 = z, 2 = theta)` order.
#[derive(Clone, Copy, Debug, Default)]
pub struct Fields3 {
    pub e: [C; 3],
    pub d: [C; 3],
    pub h: [C; 3],
}

pub(crate) struct AxiCtx<'a> {
    pub mesh: &'a Discretisation,
    pub geo: Geometry,
    pub cd: CellData,
    pub order: usize,
    pub r_tol: f64,
}

impl<'a> AxiCtx<'a> {
    pub fn new(mesh: &'a Discretisation, order: usize) -> Self {
        let (lo, hi) = mesh.bbox();
        let extent = (hi[0] - lo[0]).max(hi[1] - lo[1]).max(1e-30);
        AxiCtx { mesh, geo: geometry(mesh), cd: cell_data(mesh, order), order, r_tol: 1e-11 * extent }
    }

    pub fn radius_and_z(&self, ci: usize, l: &[f64; 3]) -> [f64; 2] {
        let v = self.mesh.cell(ci);
        let r = (0..3).map(|k| l[k] * self.mesh.point(v[k] as usize)[0]).sum();
        let z = (0..3).map(|k| l[k] * self.mesh.point(v[k] as usize)[1]).sum();
        [r, z]
    }

    /// Evaluates `E`, `D`, and `H` in `(r, z, theta)` order from `(E_rz, \Psi = i r E_theta)` at barycentric point `l`.
    pub fn fields(&self, x: &[C], m: f64, omega: f64, mat: &AxiMaterial, ci: usize, l: &[f64; 3]) -> Fields3 {
        let nloc_e = if self.order == 1 { 3 } else { 8 };
        let mut w = [[0.0; 2]; 8];
        let mut curl = [0.0; 8];
        let g = tri_g(&self.geo, ci);
        edge_basis(l, &g, &self.cd.sign[ci], self.order, &mut w[..nloc_e], &mut curl[..nloc_e]);
        let (mut er, mut ez, mut cth) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
        for s in 0..nloc_e {
            let cf = x[self.cd.gdofs[ci][s]];
            er += cf * w[s][0];
            ez += cf * w[s][1];
            cth += cf * curl[s];
        }
        let (vals, dn) = shape(l, self.order);
        let mut pd = Vec::with_capacity(6);
        self.mesh.cell_dofs(ci, self.order, &mut pd);
        let (mut psi, mut dpsi_dr, mut dpsi_dz) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
        let gb = ci * 6;
        for a in 0..vals.len() {
            let cf = x[self.cd.net + pd[a]];
            psi += cf * vals[a];
            let (mut gx, mut gy) = (0.0, 0.0);
            for b in 0..3 {
                gx += dn[a * 3 + b] * self.geo.g[gb + b * 2];
                gy += dn[a * 3 + b] * self.geo.g[gb + b * 2 + 1];
            }
            dpsi_dr += cf * gx;
            dpsi_dz += cf * gy;
        }
        let rz = self.radius_and_z(ci, l);
        let r = rz[0];
        let m_abs_round = m.abs().round() as i64;
        let (et, cr, cz) = if r > self.r_tol {
            let et_v = c(0.0, -1.0) * psi / r;
            let cr_v = c(0.0, 1.0) * (dpsi_dz - ez * m) / r;
            let cz_v = c(0.0, 1.0) * (-dpsi_dr + er * m) / r;
            (et_v, cr_v, cz_v)
        } else {
            // Exact L'Hopital regularity limit on the symmetry axis `r = 0`:
            let et_axis = if m_abs_round == 1 { c(0.0, -1.0) * dpsi_dr } else { c(0.0, 0.0) };
            if m_abs_round != 1 {
                er = c(0.0, 0.0);
            }
            if m_abs_round != 0 {
                ez = c(0.0, 0.0);
            }
            (et_axis, c(0.0, 0.0), c(0.0, 0.0))
        };
        let ct = -cth;
        let (ep, mui) = match &mat.pml {
            Some(p) => {
                let (e_t, m_t, _) = p.eval_2d(ci, mat.eps_c3[ci], mat.mu_inv_c3[ci], rz, true);
                (e_t, m_t)
            }
            None => (mat.eps_c3[ci], mat.mu_inv_c3[ci]),
        };
        let q = c(0.0, 1.0) / (omega.max(1e-300) * MU0);
        let curl_vec = [cr, cz, ct];
        let mut h = [c(0.0, 0.0); 3];
        let e = [er, ez, et];
        let mut d = [c(0.0, 0.0); 3];
        for a in 0..3 {
            for b in 0..3 {
                h[a] += mui[a][b] * curl_vec[b] * q;
                d[a] += ep[a][b] * e[b] * EPS0;
            }
        }
        Fields3 { e, d, h }
    }
}

/// Modes with frequency nearest `f_target` at azimuthal order `m` (`nev` of them).
pub fn solve_axisym_modes(
    mesh: &Discretisation,
    mat: &AxiMaterial,
    m: f64,
    f_target: f64,
    nev: usize,
    order: usize,
) -> Result<AxiModes, String> {
    let asm = assemble_axisym(mesh, mat, m, order)?;
    solve_axisym_pairs(&asm, f_target, nev)
}

/// Stage 1: curl-curl matrix `A` and permittivity mass `B` of `A x = (omega/c)^2 B x` on free DOFs.
pub struct AxiAssembly {
    pub m: f64,
    pub order: usize,
    pub a: CCsr,
    pub b: CCsr,
    pub free: Vec<usize>,
    pub n_tot: usize,
}

pub fn assemble_axisym(mesh: &Discretisation, mat: &AxiMaterial, m: f64, order: usize) -> Result<AxiAssembly, String> {
    assemble_axisym_with_bcs(mesh, mat, m, order, 0.0, &[], &[], &[])
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn add_axisym_point(
    nloc_e: usize,
    nl: usize,
    m: f64,
    r: f64,
    wr: f64,
    w: &[[f64; 2]],
    curl: &[f64],
    vals: &[f64],
    gn: &[[f64; 2]],
    ep: &C3,
    mui: &C3,
    cb: &mut [[C; 3]],
    eb: &mut [[C; 3]],
    kl: &mut [C],
    ml: &mut [C],
) {
    let nb = nloc_e + nl;
    let inv_r = 1.0 / r;
    let m_inv_r = m * inv_r;
    for s in 0..nloc_e {
        cb[s] = [c(0.0, -m_inv_r * w[s][1]), c(0.0, m_inv_r * w[s][0]), c(-curl[s], 0.0)];
        eb[s] = [c(w[s][0], 0.0), c(w[s][1], 0.0), c(0.0, 0.0)];
    }
    for a in 0..nl {
        cb[nloc_e + a] = [c(0.0, gn[a][1] * inv_r), c(0.0, -gn[a][0] * inv_r), c(0.0, 0.0)];
        eb[nloc_e + a] = [c(0.0, 0.0), c(0.0, 0.0), c(0.0, -vals[a] * inv_r)];
    }
    for i in 0..nb {
        let ci_ = cb[i];
        let ei = eb[i];
        for j in 0..nb {
            let cj = cb[j];
            let ej = eb[j];
            let mut kk = c(0.0, 0.0);
            let mut mm = c(0.0, 0.0);
            for p in 0..3 {
                let cip = ci_[p].conj();
                let eip = ei[p].conj();
                for q in 0..3 {
                    kk += cip * mui[p][q] * cj[q];
                    mm += eip * ep[p][q] * ej[q];
                }
            }
            kl[i * nb + j] += kk * wr;
            ml[i * nb + j] += mm * wr;
        }
    }
}

pub fn assemble_axisym_with_bcs(
    mesh: &Discretisation,
    mat: &AxiMaterial,
    m: f64,
    order: usize,
    f_search: f64,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    pmc_labels: &[i32],
) -> Result<AxiAssembly, String> {
    assemble_axisym_with_bcs_and_sheets(mesh, mat, m, order, f_search, pec_labels, ibc_bcs, &[], None, pmc_labels)
}

#[allow(clippy::too_many_arguments)]
pub fn assemble_axisym_with_bcs_and_sheets(
    mesh: &Discretisation,
    mat: &AxiMaterial,
    m: f64,
    order: usize,
    f_search: f64,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    sheet_bcs: &[crate::problem::Sheet2dBc],
    imported_potential: Option<&[f64]>,
    pmc_labels: &[i32],
) -> Result<AxiAssembly, String> {
    assemble_axisym_with_bcs_and_sheets_with_temp(
        mesh,
        mat,
        m,
        order,
        f_search,
        pec_labels,
        ibc_bcs,
        sheet_bcs,
        imported_potential,
        None,
        None,
        pmc_labels,
    )
}

#[allow(clippy::too_many_arguments)]
pub fn assemble_axisym_with_bcs_and_sheets_with_temp(
    mesh: &Discretisation,
    mat: &AxiMaterial,
    m: f64,
    order: usize,
    f_search: f64,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    sheet_bcs: &[crate::problem::Sheet2dBc],
    imported_potential: Option<&[f64]>,
    temperature_field: Option<&[f64]>,
    cell_temperatures: Option<&[f64]>,
    pmc_labels: &[i32],
) -> Result<AxiAssembly, String> {
    if mesh.has_curved() {
        return Err(
            "curved meshes are not supported by simplex axisymmetric kernels; use mixed/isoparametric path or a straight mesh"
                .into(),
        );
    }
    if mesh.dim != 2 {
        return Err("an axisymmetric problem needs a 2D mesh in (r, z)".into());
    }
    if order != 1 && order != 2 {
        return Err("element order must be 1 or 2".into());
    }
    let (lo, hi) = mesh.bbox();
    let extent = (hi[0] - lo[0]).max(hi[1] - lo[1]).max(1e-30);
    let r_axis_tol = 1e-9 * extent;
    if lo[0] < -r_axis_tol {
        return Err(format!(
            "the mesh of an axisymmetric problem must lie in r >= 0 (found minimum r = {:.3e})",
            lo[0]
        ));
    }

    let ctx = AxiCtx::new(mesh, order);
    let (nc, nv, ne) = (mesh.n_cells(), mesh.n_points(), mesh.n_edges());
    let net = ctx.cd.net;
    let nth = mesh.n_dofs(order);
    let n_tot = net + nth;
    let nloc_e = if order == 1 { 3 } else { 8 };
    let nl = mesh.nloc(order);
    let nb = nloc_e + nl;
    let (pts, wts) = fine_rule();
    let tab: Vec<(Vec<f64>, Vec<f64>)> = pts.iter().map(|l| shape(l, order)).collect();

    let mut a_coo = CCoo::new(n_tot, n_tot);
    let mut b_coo = CCoo::new(n_tot, n_tot);
    let mut w = vec![[0.0; 2]; nloc_e];
    let mut curl = vec![0.0; nloc_e];
    let mut pd = Vec::new();
    let mut gn = vec![[0.0; 2]; nl];
    let mut kl = vec![c(0.0, 0.0); nb * nb];
    let mut ml = vec![c(0.0, 0.0); nb * nb];
    let mut cb = vec![[c(0.0, 0.0); 3]; nb];
    let mut eb = vec![[c(0.0, 0.0); 3]; nb];

    for ci in 0..nc {
        kl.iter_mut().for_each(|x| *x = c(0.0, 0.0));
        ml.iter_mut().for_each(|x| *x = c(0.0, 0.0));
        let g = tri_g(&ctx.geo, ci);
        let area = ctx.geo.vol[ci];
        let eps_0 = mat.eps_c3[ci];
        let mui_0 = mat.mu_inv_c3[ci];
        for (q, (l, &wq)) in pts.iter().zip(&wts).enumerate() {
            let rz = ctx.radius_and_z(ci, l);
            let r = rz[0];
            if r <= 0.0 {
                return Err("degenerate axisymmetric triangle with non-positive interior radius".into());
            }
            edge_basis(l, &g, &ctx.cd.sign[ci], order, &mut w, &mut curl);
            let (vals, dn) = &tab[q];
            for a in 0..nl {
                gn[a][0] = (0..3).map(|b| dn[a * 3 + b] * g[b][0]).sum();
                gn[a][1] = (0..3).map(|b| dn[a * 3 + b] * g[b][1]).sum();
            }
            let (ep, mui) = match &mat.pml {
                Some(p) => {
                    let (e_t, m_t, _) = p.eval_2d(ci, eps_0, mui_0, rz, true);
                    (e_t, m_t)
                }
                None => (eps_0, mui_0),
            };
            add_axisym_point(
                nloc_e,
                nl,
                m,
                r,
                wq * area * r,
                &w,
                &curl,
                vals,
                &gn,
                &ep,
                &mui,
                &mut cb,
                &mut eb,
                &mut kl,
                &mut ml,
            );
        }
        mesh.cell_dofs(ci, order, &mut pd);
        let mut dofs: Vec<usize> = ctx.cd.gdofs[ci].clone();
        dofs.extend(pd.iter().map(|&p| net + p));
        a_coo.push_block(&dofs, &dofs, &kl);
        b_coo.push_block(&dofs, &dofs, &ml);
    }

    add_ibc_2d_axisym(mesh, order, f_search, pec_labels, ibc_bcs, &mut a_coo)?;
    crate::ibc::add_sheet2d_2d_axisym_with_temp(
        mesh,
        order,
        f_search,
        pec_labels,
        sheet_bcs,
        imported_potential,
        temperature_field,
        cell_temperatures,
        &mut a_coo,
    )?;
    let a_full: CCsr = a_coo.to_csr();
    let b_full: CCsr = b_coo.to_csr();

    // Separate exterior symmetry-axis facets (`r = 0`) from exterior PEC walls!
    let exterior = mesh.exterior_facets();
    let ibc_labels: Vec<i32> = ibc_bcs
        .iter()
        .flat_map(|b| b.labels.iter().copied())
        .chain(sheet_bcs.iter().flat_map(|b| b.labels.iter().copied()))
        .collect();
    let mut pec_edges = Vec::new();
    let mut pec_nodes = Vec::new();
    let mut axis_edges = Vec::new();
    let mut axis_nodes = Vec::new();

    for f in 0..mesh.n_facets() {
        let l = mesh.facet_labels[f];
        let fv = mesh.facet(f);
        let on_axis =
            exterior[f] && !pec_labels.contains(&l) && fv.iter().all(|&v| mesh.point(v as usize)[0] <= r_axis_tol);
        if on_axis {
            axis_edges.push(mesh.edge_index(fv[0], fv[1]));
            axis_nodes.push(fv[0] as usize);
            axis_nodes.push(fv[1] as usize);
            continue;
        }
        let is_pec = pec_labels.contains(&l) || (exterior[f] && !ibc_labels.contains(&l) && !pmc_labels.contains(&l));
        if is_pec {
            pec_edges.push(mesh.edge_index(fv[0], fv[1]));
            pec_nodes.push(fv[0] as usize);
            pec_nodes.push(fv[1] as usize);
        }
    }
    let _ = pec_edges_and_nodes_2d;

    let mut fixed_set = std::collections::BTreeSet::new();
    // 1. PEC walls: tangential E_rz = 0 and Psi = i r E_theta = 0
    for &e in &pec_edges {
        fixed_set.insert(e);
        if order == 2 {
            fixed_set.insert(ne + e);
            fixed_set.insert(net + nv + e);
        }
    }
    for &v in &pec_nodes {
        fixed_set.insert(net + v);
    }
    // 2. Symmetry axis `r = 0`:
    //    - `\Psi = i r E_theta` vanishes on `r = 0` for EVERY `m`!
    //    - Meridian tangential `E_z` is FREE at `m = 0` and ZERO for `|m| >= 1`!
    for &v in &axis_nodes {
        fixed_set.insert(net + v);
    }
    for &e in &axis_edges {
        if order == 2 {
            fixed_set.insert(net + nv + e);
        }
        if m.abs() >= 0.5 {
            fixed_set.insert(e);
            if order == 2 {
                fixed_set.insert(ne + e);
            }
        }
    }
    // Also catch any isolated vertex touching `r = 0` (e.g. a single triangle apex on the axis):
    for v in 0..nv {
        if mesh.point(v)[0] <= r_axis_tol {
            fixed_set.insert(net + v);
        }
    }

    let fixed: Vec<usize> = fixed_set.into_iter().collect();
    let free = free_dofs(n_tot, &fixed);
    Ok(AxiAssembly { m, order, a: a_full.submatrix(&free, &free), b: b_full.submatrix(&free, &free), free, n_tot })
}

fn is_hermitian_ccsr(mat: &CCsr) -> bool {
    if mat.nrows() != mat.ncols() {
        return false;
    }
    let max_abs = mat.values().iter().fold(0.0_f64, |acc, z| acc.max(z.norm()));
    if max_abs == 0.0 {
        return true;
    }
    let tol = 1e-12 * max_abs;
    for r in 0..mat.nrows() {
        let (cols_r, vals_r) = mat.row(r);
        for (&col_u, &v_rc) in cols_r.iter().zip(vals_r) {
            let col = col_u as usize;
            if r == col {
                if v_rc.im.abs() > tol {
                    return false;
                }
            } else {
                let (cols_c, vals_c) = mat.row(col);
                let v_cr = match cols_c.binary_search(&(r as u32)) {
                    Ok(idx) => vals_c[idx],
                    Err(_) => c(0.0, 0.0),
                };
                if (v_rc - v_cr.conj()).norm() > tol {
                    return false;
                }
            }
        }
    }
    true
}

fn b_has_positive_real_diag(b: &CCsr) -> bool {
    if b.nrows() == 0 || b.nrows() != b.ncols() {
        return false;
    }
    for r in 0..b.nrows() {
        let (cols, vals) = b.row(r);
        match cols.binary_search(&(r as u32)) {
            Ok(idx) if vals[idx].re > 0.0 && vals[idx].re.is_finite() => {}
            _ => return false,
        }
    }
    true
}

#[inline]
fn is_lossless_hermitian_pencil(asm: &AxiAssembly) -> bool {
    is_hermitian_ccsr(&asm.a) && is_hermitian_ccsr(&asm.b) && b_has_positive_real_diag(&asm.b)
}

fn collect_valid_axisym_modes(
    pairs: &femcore::linalg::driver::CEigPairs,
    sigma_scale: f64,
    f_target: f64,
    nearest_raw: &mut Option<(f64, f64)>,
    free: &[usize],
    n_tot: usize,
) -> Vec<(C, Vec<C>, f64)> {
    let mut modes = Vec::new();
    for (i, lam) in pairs.values.iter().enumerate() {
        let f_cand = lam.sqrt() * (C0 / (2.0 * std::f64::consts::PI));
        let f = if f_cand.re < 0.0 { -f_cand } else { f_cand };
        if f.re.is_finite() {
            let dist = (f.re - f_target).abs();
            if nearest_raw.is_none_or(|(bd, _)| dist < bd) {
                *nearest_raw = Some((dist, f.re));
            }
        }
        let res_i = pairs.residuals.get(i).copied().unwrap_or(0.0);
        if !lam.is_finite() || lam.re <= 1e-6 * sigma_scale || res_i > 1e-5 {
            continue;
        }
        let mut x = vec![c(0.0, 0.0); n_tot];
        for (a, &dof) in free.iter().enumerate() {
            x[dof] = pairs.vectors[i][a];
        }
        modes.push((f, x, res_i));
    }
    modes
}

fn merge_axisym_modes(dst: &mut Vec<(C, Vec<C>, f64)>, incoming: Vec<(C, Vec<C>, f64)>) {
    if dst.is_empty() {
        *dst = incoming;
        return;
    }
    let base_len = dst.len();
    for (f_c, x_c, res_c) in incoming {
        let matches: Vec<usize> =
            (0..base_len).filter(|&k| (dst[k].0 - f_c).norm() <= 1e-4 * f_c.norm().max(1.0)).collect();
        if matches.is_empty() {
            dst.push((f_c, x_c, res_c));
            continue;
        }
        let nc = x_c.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
        let mut v = x_c.clone();
        let mut span: Vec<Vec<C>> = Vec::with_capacity(matches.len());
        for &k in &matches {
            let mut u = dst[k].1.clone();
            for q in &span {
                let dot: C = q.iter().zip(&u).map(|(qi, ui)| qi.conj() * ui).sum();
                for (ui, qi) in u.iter_mut().zip(q) {
                    *ui -= dot * *qi;
                }
            }
            let nu = u.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
            if nu > 1e-14 {
                let inv = 1.0 / nu;
                for ui in &mut u {
                    *ui *= inv;
                }
                span.push(u);
            }
        }
        for _pass in 0..2 {
            for q in &span {
                let dot: C = q.iter().zip(&v).map(|(qi, vi)| qi.conj() * vi).sum();
                for (vi, qi) in v.iter_mut().zip(q) {
                    *vi -= dot * *qi;
                }
            }
        }
        let rem = v.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
        if rem > 0.15 * nc.max(1e-300) {
            dst.push((f_c, x_c, res_c));
        } else {
            let best_k = matches
                .into_iter()
                .max_by(|&ka, &kb| {
                    let oa = dst[ka].1.iter().zip(&x_c).map(|(a, b)| a.conj() * b).sum::<C>().norm_sqr();
                    let ob = dst[kb].1.iter().zip(&x_c).map(|(a, b)| a.conj() * b).sum::<C>().norm_sqr();
                    oa.total_cmp(&ob)
                })
                .unwrap();
            if res_c < dst[best_k].2 {
                dst[best_k] = (f_c, x_c, res_c);
            }
        }
    }
}

/// Stage 2: the `nev` eigenpairs nearest `f_target` (Hz), sorted by distance to `f_target` (ascending `Re(f)` tie-breaker).
pub fn solve_axisym_pairs(asm: &AxiAssembly, f_target: f64, nev: usize) -> Result<AxiModes, String> {
    solve_axisym_pairs_with_allow_empty(asm, f_target, nev, false)
}

/// Variant of [`solve_axisym_pairs`] that can return an empty [`AxiModes`] instead of an error when `allow_empty` is `true` (`P2-1`).
pub fn solve_axisym_pairs_with_allow_empty(
    asm: &AxiAssembly,
    f_target: f64,
    nev: usize,
    allow_empty: bool,
) -> Result<AxiModes, String> {
    let (m, order, free, n_tot) = (asm.m, asm.order, &asm.free, asm.n_tot);
    let n_free = free.len();
    if nev == 0 || n_free < 2 {
        return Err("number of eigenvalues must be between 1 and n-1".into());
    }
    let k0 = 2.0 * std::f64::consts::PI * f_target / C0;
    let sigma = k0 * k0;
    let scale = sigma.abs().max(1e-30);
    let mut nearest_raw: Option<(f64, f64)> = None;

    let hermitian = is_lossless_hermitian_pencil(asm);
    let real_mats = (hermitian && asm.a.is_real() && asm.b.is_real()).then(|| (asm.a.real_part(), asm.b.real_part()));

    let run_eigs = |sigma_try: f64, ask: usize| -> Result<femcore::linalg::driver::CEigPairs, String> {
        let ask_capped = ask.clamp(1, n_free - 1);
        if let Some((ref ar, ref br)) = real_mats {
            let p = femcore::linalg::driver::eigs_sym_indefinite(
                ar,
                br,
                sigma_try,
                ask_capped,
                &femcore::linalg::driver::EigOpts { tol: 1e-9, ..femcore::linalg::driver::EigOpts::default() },
                None,
            )?;
            Ok(femcore::linalg::driver::CEigPairs {
                values: p.values.into_iter().map(|v| c(v, 0.0)).collect(),
                vectors: p.vectors.into_iter().map(|v| v.into_iter().map(|x| c(x, 0.0)).collect()).collect(),
                residuals: p.residuals,
                dim: p.dim,
                restarts: p.restarts,
                matvecs: p.matvecs,
                converged: p.converged,
            })
        } else if hermitian {
            let opts =
                femcore::linalg::driver::EigenOptions { tol: 1e-9, ..femcore::linalg::driver::EigenOptions::default() };
            let p = femcore::linalg::driver::eigs_near(
                &asm.a,
                &asm.b,
                c(sigma_try, 0.0),
                ask_capped,
                femcore::linalg::problem::Symmetry::Hermitian,
                femcore::linalg::direct::Definiteness::General,
                &opts,
                None,
            )?;
            Ok(femcore::linalg::driver::CEigPairs {
                values: p.values,
                vectors: p.vectors,
                residuals: p.residuals,
                dim: p.dim,
                restarts: p.restarts,
                matvecs: p.matvecs,
                converged: p.converged,
            })
        } else {
            eigs_complex(&asm.a, &asm.b, c(sigma_try, 0.0), ask_capped, 1e-9, 800)
        }
    };

    let ask0 = nev.min(n_free - 1);
    let (mut modes, mut restarts, mut matvecs, mut converged) = match run_eigs(sigma, ask0) {
        Ok(pairs) => {
            let ms = collect_valid_axisym_modes(&pairs, scale, f_target, &mut nearest_raw, free, n_tot);
            (ms, pairs.restarts, pairs.matvecs, pairs.converged)
        }
        Err(e) if e == femcore::progress::CANCELLED => return Err(e),
        Err(_) => (Vec::new(), 0, 0, false),
    };

    // O1-2: If the initial shift hit an eigenvalue (`!converged` or singular shifted factorisation),
    // retry with a slightly detuned real multiplicative shift (`|sigma_det| > 1e-12 * scale`).
    if !converged && modes.len() < nev && n_free > 2 {
        let ask_retry = (nev + 6).max(2 * nev).min(n_free - 1);
        for factor in [1.0 - 1e-4, 1.0 + 1.37e-4] {
            let f_det = f_target * factor;
            let k0_det = 2.0 * std::f64::consts::PI * f_det / C0;
            let sigma_det = (k0_det * k0_det).max(1e-11 * scale);
            match run_eigs(sigma_det, ask_retry) {
                Ok(pr) => {
                    restarts += pr.restarts;
                    matvecs += pr.matvecs;
                    let cand = collect_valid_axisym_modes(&pr, scale, f_target, &mut nearest_raw, free, n_tot);
                    merge_axisym_modes(&mut modes, cand);
                    if pr.converged || modes.len() >= nev {
                        converged = true;
                    }
                    if modes.len() >= nev {
                        break;
                    }
                }
                Err(e) if e == femcore::progress::CANCELLED => return Err(e),
                Err(_) => {}
            }
        }
    }

    // Because `(grad phi, m phi)` sits at `lambda = 0`, shift-invert at `sigma` sees `lambda = 0`
    // (`|0 - sigma| = sigma`) before any physical mode above `sqrt(2) * f_target` (`lambda > 2 * sigma`).
    // When fewer than `nev` positive modes exist below `sqrt(2) * f_target`, step the shift upward
    // to collect the remaining physical modes above `sqrt(2) * f_target`.
    if modes.len() < nev && n_free > 2 && f_target > 0.0 {
        let ask_step = (nev + 6).max(2 * nev).min(n_free - 1);
        for step_mul in [1.650_137, 2.700_173, 4.400_211] {
            let f_step = f_target * step_mul;
            let k0_step = 2.0 * std::f64::consts::PI * f_step / C0;
            let sigma_step = (k0_step * k0_step).max(1e-11 * scale);
            match run_eigs(sigma_step, ask_step) {
                Ok(pr) => {
                    restarts += pr.restarts;
                    matvecs += pr.matvecs;
                    let cand =
                        collect_valid_axisym_modes(&pr, sigma_step.max(scale), f_target, &mut nearest_raw, free, n_tot);
                    merge_axisym_modes(&mut modes, cand);
                    if pr.converged || modes.len() >= nev {
                        converged = true;
                    }
                    if modes.len() >= nev {
                        modes.sort_by(|a, b| (a.0.re - f_target).abs().total_cmp(&(b.0.re - f_target).abs()));
                        let nth_dist = (modes[nev - 1].0.re - f_target).abs();
                        let horizon_dist = (2.0_f64.sqrt() * step_mul - 1.0) * f_target;
                        if nth_dist <= 0.95 * horizon_dist {
                            break;
                        }
                    }
                }
                Err(e) if e == femcore::progress::CANCELLED => return Err(e),
                Err(_) => {}
            }
        }
    }

    modes.sort_by(|a, b| {
        (a.0.re - f_target).abs().total_cmp(&(b.0.re - f_target).abs()).then_with(|| a.0.re.total_cmp(&b.0.re))
    });
    modes.truncate(nev);
    let nearest_candidate_hz = nearest_raw.map(|x| x.1);
    if modes.is_empty() && !allow_empty {
        let hint = match nearest_candidate_hz {
            Some(fc) => {
                let df = fc - f_target;
                let rel_pct = 100.0 * df.abs() / f_target.max(1e-30);
                format!(" (nearest candidate at {fc:.6e} Hz, delta = {df:+.3e} Hz / {rel_pct:.2}%)")
            }
            None => String::new(),
        };
        return Err(format!("no mode converged near the target frequency{hint}"));
    }
    Ok(AxiModes {
        m,
        freqs: modes.iter().map(|x| x.0.re).collect(),
        freqs_c: modes.iter().map(|x| x.0).collect(),
        residuals: modes.iter().map(|x| x.2).collect(),
        vectors: modes.into_iter().map(|x| x.1).collect(),
        restarts,
        matvecs,
        order,
        converged,
        nearest_candidate_hz,
    })
}

fn push_axisym_mode_warnings(
    diag: &mut crate::diag::EmsDiag,
    log: &mut Vec<String>,
    modes: &AxiModes,
    f_search: f64,
    requested_n_modes: usize,
) {
    if modes.freqs_c.is_empty() {
        let msg = match modes.nearest_candidate_hz {
            Some(fc) => {
                let df = fc - f_search;
                format!(
                    "no axisymmetric modes converged near f_search = {f_search:.6e} Hz (nearest candidate at {fc:.6e} Hz, delta = {df:+.3e} Hz)"
                )
            }
            None => format!("no axisymmetric modes converged near f_search = {f_search:.6e} Hz"),
        };
        diag.push_warning("no_modes_found", nyx_physics::DiagnosticSeverity::Warning, &msg);
        log.push(format!("warning: {msg}"));
    } else if modes.freqs_c.len() < requested_n_modes {
        let msg = format!("requested {requested_n_modes} axisymmetric mode(s), found {}", modes.freqs_c.len());
        diag.push_warning("fewer_modes_found", nyx_physics::DiagnosticSeverity::Warning, &msg);
        log.push(format!("warning: {msg}"));
    }
}

/// Power `P = 2 Int Re(conj(E_z) H_r - conj(E_r) H_z) dA` of mode `j` along `+theta`.
pub fn power_along_theta(mesh: &Discretisation, mat: &AxiMaterial, modes: &AxiModes, j: usize) -> f64 {
    let ctx = AxiCtx::new(mesh, modes.order);
    let (pts, wts) = fine_rule();
    let omega = 2.0 * std::f64::consts::PI * modes.freqs[j];
    let mut p = 0.0;
    for ci in 0..mesh.n_cells() {
        for (l, w) in pts.iter().zip(&wts) {
            let f = ctx.fields(&modes.vectors[j], modes.m, omega, mat, ci, l);
            p += 2.0 * (f.e[1].conj() * f.h[0] - f.e[0].conj() * f.h[1]).re * w * ctx.geo.vol[ci];
        }
    }
    p
}

/// Computes azimuthal linear group velocity $v_g = 2\pi R_{\text{eff}} P_\theta / U_{\text{tot}}$ ($\text{m/s}$)
/// and effective group index $n_g = c_0 / v_g$ for mode `j` on non-PML cells.
fn axisym_mode_vg(mesh: &Discretisation, mat: &AxiMaterial, modes: &AxiModes, j: usize) -> Option<(f64, f64)> {
    if modes.m.abs() < 1e-9 {
        return None;
    }
    let ctx = AxiCtx::new(mesh, modes.order);
    let (pts, wts) = fine_rule();
    let omega = 2.0 * std::f64::consts::PI * modes.freqs[j];
    if !(omega > 0.0 && omega.is_finite()) {
        return None;
    }
    let mut p_theta = 0.0_f64;
    let mut u_tot = 0.0_f64;
    let mut r_u_tot = 0.0_f64;
    for ci in 0..mesh.n_cells() {
        if mat.pml.as_ref().is_some_and(|p| p.is_pml(ci)) {
            continue;
        }
        let area = ctx.geo.vol[ci];
        let v = mesh.cell(ci);
        let r0 = mesh.point(v[0] as usize)[0];
        let r1 = mesh.point(v[1] as usize)[0];
        let r2 = mesh.point(v[2] as usize)[0];
        for (l, &w) in pts.iter().zip(&wts) {
            let r = (l[0] * r0 + l[1] * r1 + l[2] * r2).max(0.0);
            let f = ctx.fields(&modes.vectors[j], modes.m, omega, mat, ci, l);
            let da = w * area;
            // S_theta = 0.5 Re(Ez* Hr - Er* Hz)
            p_theta += 0.5 * (f.e[1].conj() * f.h[0] - f.e[0].conj() * f.h[1]).re * da;
            let u_e = 0.25 * (f.e[0].conj() * f.d[0] + f.e[1].conj() * f.d[1] + f.e[2].conj() * f.d[2]).re;
            let u_m = 0.25 * MU0 * (f.h[0].norm_sqr() + f.h[1].norm_sqr() + f.h[2].norm_sqr());
            let dv = 2.0 * std::f64::consts::PI * r * da;
            let u_em = u_e + u_m;
            u_tot += dv * u_em;
            r_u_tot += dv * r * u_em;
        }
    }
    if !(u_tot > 0.0 && u_tot.is_finite() && p_theta.is_finite()) {
        return None;
    }
    let r_eff = r_u_tot / u_tot;
    let vg = (2.0 * std::f64::consts::PI * r_eff * p_theta) / u_tot;
    if vg.abs() > 1e-3 && vg.is_finite() {
        Some((vg, C0 / vg))
    } else {
        None
    }
}

fn push_axisym_vg_scalars(
    mode_num: usize,
    vg_ng: Option<(f64, f64)>,
    scalars: &mut Vec<(String, Scalar)>,
    mode_scalars: &mut Vec<nyx_physics::ModeScalarMeta>,
) {
    if let Some((vg, ng)) = vg_ng {
        let mode_index = mode_num.saturating_sub(1);
        nyx_physics::push_mode_scalar(
            scalars,
            mode_scalars,
            mode_index,
            "v_g",
            "m/s",
            format!("v_g {mode_num} (m/s)"),
            Scalar::Num(vg),
        );
        if ng.is_finite() {
            nyx_physics::push_mode_scalar(
                scalars,
                mode_scalars,
                mode_index,
                "n_g",
                "",
                format!("n_g {mode_num}"),
                Scalar::Num(ng),
            );
        }
    }
}

fn push_axisym_domain_share_scalars(
    mode_num: usize,
    shares: &[(i32, f64)],
    scalars: &mut Vec<(String, Scalar)>,
    mode_scalars: &mut Vec<nyx_physics::ModeScalarMeta>,
) {
    let mode_index = mode_num.saturating_sub(1);
    for &(label, share) in shares {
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
}

fn normalize_domain_energy_map(by_dom: std::collections::BTreeMap<i32, f64>) -> Vec<(i32, f64)> {
    let total: f64 = by_dom.values().copied().sum();
    if total > 0.0 && total.is_finite() {
        by_dom.into_iter().map(|(lab, u)| (lab, (u / total).clamp(0.0, 1.0))).collect()
    } else {
        by_dom.into_keys().map(|lab| (lab, 0.0)).collect()
    }
}

/// Computes normalized non-PML electric energy shares $\int_{\Omega_d} \mathrm{Re}(\mathbf{E}^* \cdot \mathbf{D})\,r\,dr\,dz / \sum_k$ per domain.
fn axisym_domain_energy_shares(
    mesh: &Discretisation,
    mat: &AxiMaterial,
    modes: &AxiModes,
    j: usize,
) -> Vec<(i32, f64)> {
    let ctx = AxiCtx::new(mesh, modes.order);
    let (pts, wts) = fine_rule();
    let omega = (2.0 * std::f64::consts::PI * modes.freqs[j]).max(1e-300);
    let mut by_dom = std::collections::BTreeMap::<i32, f64>::new();
    for ci in 0..mesh.n_cells() {
        if mat.pml.as_ref().is_some_and(|p| p.is_pml(ci)) {
            continue;
        }
        let lab = mesh.cell_labels[ci];
        let entry = by_dom.entry(lab).or_insert(0.0);
        let area = ctx.geo.vol[ci];
        let v = mesh.cell(ci);
        let (r0, r1, r2) = (mesh.point(v[0] as usize)[0], mesh.point(v[1] as usize)[0], mesh.point(v[2] as usize)[0]);
        for (l, &w) in pts.iter().zip(&wts) {
            let r = (l[0] * r0 + l[1] * r1 + l[2] * r2).max(0.0);
            let f = ctx.fields(&modes.vectors[j], modes.m, omega, mat, ci, l);
            let u_e = (f.e[0].conj() * f.d[0] + f.e[1].conj() * f.d[1] + f.e[2].conj() * f.d[2]).re.max(0.0);
            *entry += w * area * r * u_e;
        }
    }
    normalize_domain_energy_map(by_dom)
}

/// Mixed Tri+Quad counterpart of [`axisym_domain_energy_shares`].
fn axisym_mixed_domain_energy_shares(
    mixed: &MixedDiscretisation,
    ned: &NedMixed,
    phi_map: &MixedLagrangeDofMap,
    eps_rz: &[C3],
    pml: Option<&EmPmlTable>,
    modes: &AxiModes,
    j: usize,
) -> Vec<(i32, f64)> {
    let mut by_dom = std::collections::BTreeMap::<i32, f64>::new();
    let m = modes.m;
    let m_abs_round = m.abs().round() as i64;
    let (lo, hi) = mixed.bbox();
    let r_tol = 1e-11 * (hi[0] - lo[0]).max(hi[1] - lo[1]).max(1e-30);
    let net = ned.n_dofs;
    let x = &modes.vectors[j];

    let mut scratch = NedEvalScratch::new();
    let mut w = Vec::new();
    let mut curl = Vec::new();
    let mut vals = Vec::new();
    let mut dxi = Vec::new();

    for ci in 0..mixed.n_cells() {
        if pml.is_some_and(|p| p.is_pml(ci)) {
            continue;
        }
        let lab = mixed.cell_labels[ci];
        let entry = by_dom.entry(lab).or_insert(0.0);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let rule = quad_rule_mixed(iso.cell_type, 6);
        let cdofs = ned.cell_dofs(ci);
        let pd = phi_map.cell_dofs(ci);
        let ec = eps_rz[ci];
        for (xi, &w_ref) in rule.pts.iter().zip(&rule.w) {
            let jac = eval_cell_basis_2d(mixed, ned, ci, &iso, xi, &mut scratch, &mut w, &mut curl);
            lagrange_shape_into(iso.cell_type, phi_map.space, xi, &mut vals, &mut dxi);
            let (mut er, mut ez) = (c(0.0, 0.0), c(0.0, 0.0));
            for (s, &gd) in cdofs.iter().enumerate() {
                let cf = x[gd];
                er += cf * w[s][0];
                ez += cf * w[s][1];
            }
            let (mut psi, mut dpsi_dr) = (c(0.0, 0.0), c(0.0, 0.0));
            for (a, &gp) in pd.iter().enumerate() {
                let cf = x[net + gp];
                psi += cf * vals[a];
                dpsi_dr += cf * jac.map_grad(dxi[a])[0];
            }
            let r = jac.x[0].max(0.0);
            let et = if r > r_tol {
                c(0.0, -1.0) * psi / r
            } else {
                if m_abs_round != 1 {
                    er = c(0.0, 0.0);
                }
                if m_abs_round != 0 {
                    ez = c(0.0, 0.0);
                }
                if m_abs_round == 1 {
                    c(0.0, -1.0) * dpsi_dr
                } else {
                    c(0.0, 0.0)
                }
            };
            let e_loc = [er, ez, et];
            let mut u_e = 0.0;
            for a in 0..3 {
                let mut d_a = c(0.0, 0.0);
                for b in 0..3 {
                    d_a += ec[a][b] * e_loc[b];
                }
                u_e += (e_loc[a].conj() * d_a).re;
            }
            *entry += w_ref * jac.det.abs() * r * u_e.max(0.0);
        }
    }
    normalize_domain_energy_map(by_dom)
}

/// Stage 3 on `SimplexMesh`: plot fields (`|E|`, `Re Ex..Ez`, `|H|`, `Re Hx..Hz`) and complex cell fields (`Ex..Ez`, `Hx..Hz`).
pub fn axisym_fields_cells(
    mesh: &Discretisation,
    mat: &AxiMaterial,
    modes: &AxiModes,
    j: usize,
) -> (Vec<Field>, CellFields) {
    let order = modes.order;
    let ctx = AxiCtx::new(mesh, order);
    let (nc, nloc) = (mesh.n_cells(), mesh.nloc(order));
    let lam = local_bary(2, order);
    let omega = 2.0 * std::f64::consts::PI * modes.freqs[j];
    let mut e = vec![[c(0.0, 0.0); 3]; nc * nloc];
    let mut h = vec![[c(0.0, 0.0); 3]; nc * nloc];
    for ci in 0..nc {
        for (a, l) in lam.iter().enumerate() {
            let fl = ctx.fields(&modes.vectors[j], modes.m, omega, mat, ci, &[l[0], l[1], l[2]]);
            e[ci * nloc + a] = fl.e;
            h[ci * nloc + a] = fl.h;
        }
    }
    let big =
        e.iter().flat_map(|v| v.iter()).cloned().fold(c(0.0, 0.0), |m, z| if z.norm() > m.norm() { z } else { m });
    let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
    let mag: Vec<f64> = e.iter().map(|v| (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt()).collect();
    let mag_h: Vec<f64> = h.iter().map(|v| (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt()).collect();
    let s = 1.0 / mag.iter().cloned().fold(0.0, f64::max).max(1e-300);
    let avg = |vals: Vec<f64>| node_average(mesh, &vals.iter().map(|x| x * s).collect::<Vec<f64>>(), 1, order);
    let fields = vec![
        Field::scalar("|E|", "a.u.", avg(mag)),
        Field::scalar("Re Ex", "a.u.", avg(e.iter().map(|v| (v[0] * rot).re).collect())),
        Field::scalar("Re Ey", "a.u.", avg(e.iter().map(|v| (v[2] * rot).re).collect())),
        Field::scalar("Re Ez", "a.u.", avg(e.iter().map(|v| (v[1] * rot).re).collect())),
        Field::scalar("|H|", "A/m", avg(mag_h)),
        Field::scalar("Re Hx", "A/m", avg(h.iter().map(|v| (v[0] * rot).re).collect())),
        Field::scalar("Re Hy", "A/m", avg(h.iter().map(|v| (v[2] * rot).re).collect())),
        Field::scalar("Re Hz", "A/m", avg(h.iter().map(|v| (v[1] * rot).re).collect())),
    ];
    let mut cells = CellFields::new(mesh, order);
    for (k, name) in [(0, "Ex"), (2, "Ey"), (1, "Ez")] {
        let z: Vec<C> = e.iter().map(|v| v[k] * rot * s).collect();
        cells.push_complex(name, "a.u.", z.iter().map(|x| x.re).collect(), z.iter().map(|x| x.im).collect());
    }
    for (k, name) in [(0, "Hx"), (2, "Hy"), (1, "Hz")] {
        let z: Vec<C> = h.iter().map(|v| v[k] * rot * s).collect();
        cells.push_complex(name, "A/m", z.iter().map(|x| x.re).collect(), z.iter().map(|x| x.im).collect());
    }
    (fields, cells)
}

/// Solves an `AxisymmetricModes` study on a `SimplexMesh` (`Discretisation`).
pub fn solve_axisymmetric(mesh: &Discretisation, problem: &Problem) -> Result<SolveResult, String> {
    if mesh.has_curved() {
        return Err(
            "curved meshes are not supported by simplex axisymmetric kernels; use mixed/isoparametric path or a straight mesh"
                .into(),
        );
    }
    let t0 = Instant::now();
    let Study::AxisymmetricModes { f_search, azimuthal_order, n_modes } = problem.study.clone() else {
        return Err("an axisymmetric problem needs an AxisymmetricModes study".into());
    };
    if f_search <= 0.0 {
        return Err("the search frequency must be positive".into());
    }
    if n_modes < 1 {
        return Err("at least one mode is needed".into());
    }
    let mut mat = AxiMaterial::from_problem_at_freq(mesh, problem, f_search)?;
    let mut asm = assemble_axisym_with_bcs_and_sheets_with_temp(
        mesh,
        &mat,
        azimuthal_order as f64,
        problem.order,
        f_search,
        &problem.pec,
        &problem.surface_impedance,
        &problem.sheet_2d,
        problem.imported_potential.as_deref(),
        problem.sheet2d_temperature(),
        problem.cell_temperatures.as_deref(),
        &problem.pmc,
    )?;
    let mut modes = solve_axisym_pairs_with_allow_empty(&asm, f_search, n_modes, problem.axisym_allow_empty)?;
    if let Some(f_mode) = problem.fixed_point_ibc_freq(f_search, modes.freqs.iter().copied()) {
        mat = AxiMaterial::from_problem_at_freq(mesh, problem, f_mode)?;
        asm = assemble_axisym_with_bcs_and_sheets_with_temp(
            mesh,
            &mat,
            azimuthal_order as f64,
            problem.order,
            f_mode,
            &problem.pec,
            &problem.surface_impedance,
            &problem.sheet_2d,
            problem.imported_potential.as_deref(),
            problem.sheet2d_temperature(),
            problem.cell_temperatures.as_deref(),
            &problem.pmc,
        )?;
        modes = solve_axisym_pairs_with_allow_empty(&asm, f_mode, n_modes, problem.axisym_allow_empty)?;
    }
    let mut solutions = vec![];
    let mut scalars = vec![];
    let mut mode_scalars = vec![];
    let q_opt_modes = if problem.has_loss() && !modes.freqs_c.is_empty() {
        Some(crate::heat_source::compute_2d_axisym_heat_source_simplex(mesh, problem, &mat, &modes)?)
    } else {
        None
    };
    for (j, f) in modes.freqs_c.iter().enumerate() {
        let (mut fields, cells) = axisym_fields_cells(mesh, &mat, &modes, j);
        if let Some(ref qs) = q_opt_modes {
            fields.push(Field::scalar("Q_opt", "W/m^3", qs[j].0.clone()));
        }
        let lossy = f.im.abs() > 1e-12 * f.re.abs().max(1.0);
        let label = if lossy {
            format!("mode {}: {:.6e} {:+.3e}i Hz (Q = {:.3e})", j + 1, f.re, f.im, f.re / (2.0 * f.im.abs()))
        } else {
            format!("mode {}: {:.6} GHz", j + 1, f.re / 1e9)
        };
        solutions.push(Solution {
            label,
            fields,
            cell_fields: cell_fields_of(&cells),
            value: Some(f.re),
            eigenvalue: Some([f.re, f.im]),
        });
        if lossy {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "f",
                "Hz",
                format!("f{} (Hz)", j + 1),
                Scalar::Text(format!("{:.8e} {:+.4e}i", f.re, f.im)),
            );
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "Q",
                "",
                format!("Q{}", j + 1),
                Scalar::Num(f.re / (2.0 * f.im.abs())),
            );
        } else {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "f",
                "Hz",
                format!("f{} (Hz)", j + 1),
                Scalar::Num(f.re),
            );
        }
        push_axisym_vg_scalars(j + 1, axisym_mode_vg(mesh, &mat, &modes, j), &mut scalars, &mut mode_scalars);
        let shares = axisym_domain_energy_shares(mesh, &mat, &modes, j);
        push_axisym_domain_share_scalars(j + 1, &shares, &mut scalars, &mut mode_scalars);
    }
    scalars.push(("azimuthal_order".into(), Scalar::Num(azimuthal_order as f64)));
    let mut log = vec![format!("azimuthal order {azimuthal_order}, {} dofs, shift {:.4e} Hz", asm.n_tot, f_search)];
    if !modes.converged {
        log.push("warning: the eigensolver did not converge every mode to the requested tolerance".into());
    }
    let _ = TensorKind::Permittivity;
    let solver_kind =
        if is_lossless_hermitian_pencil(&asm) { "shift_invert_hermitian" } else { "shift_invert_complex" };
    let mut diag = crate::diag::EmsDiag::new(solver_kind);
    diag.record_mode_residuals(solver_kind, modes.residuals.clone(), modes.converged, Some(modes.restarts));
    push_axisym_mode_warnings(&mut diag, &mut log, &modes, f_search, n_modes);
    let (diagnostics, error_budget) = diag.finish();
    Ok(SolveResult {
        physics: "ems".into(),
        study: "axisymmetric_modes".into(),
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

// ------------------------------------------------------------------ Native 2D MixedDiscretisation (`Tri + Quad` + curved) axisymmetric solver

/// Solves a 2D `AxisymmetricModes` study natively on `Tri + Quad` (including curved 2D shells and `r = 0` Spherical PMLs).
pub fn solve_axisymmetric_mixed(
    _mesh: &Mesh,
    mixed: &MixedDiscretisation,
    problem: &Problem,
) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    let Study::AxisymmetricModes { f_search, azimuthal_order, n_modes } = problem.study.clone() else {
        return Err("an axisymmetric problem needs an AxisymmetricModes study".into());
    };
    if f_search <= 0.0 {
        return Err("the search frequency must be positive".into());
    }
    if n_modes < 1 {
        return Err("at least one mode is needed".into());
    }
    let m = azimuthal_order as f64;
    let mut f_eval = f_search;
    let (mut asm, mut ned, mut phi_map) = assemble_axisym_mixed(mixed, problem, m, f_eval)?;
    let mut modes = solve_axisym_pairs_with_allow_empty(&asm, f_eval, n_modes, problem.axisym_allow_empty)?;
    if let Some(f_mode) = problem.fixed_point_ibc_freq(f_search, modes.freqs.iter().copied()) {
        f_eval = f_mode;
        (asm, ned, phi_map) = assemble_axisym_mixed(mixed, problem, m, f_eval)?;
        modes = solve_axisym_pairs_with_allow_empty(&asm, f_eval, n_modes, problem.axisym_allow_empty)?;
    }

    let mats_f = MixedCellMaterials::from_problem(mixed, problem)?;
    let eps_rz: Vec<C3> = (0..mixed.n_cells())
        .map(|ci| {
            let re_rz = plane_tensor(mats_f.eps_phys_re.get_cell(&mixed.cell_labels, ci), 2);
            let im_rz = plane_tensor(mats_f.eps_phys_im.get_cell(&mixed.cell_labels, ci), 2);
            complex_eps_c3(&re_rz, &im_rz)
        })
        .collect();
    let mui_rz: Vec<C3> =
        (0..mixed.n_cells()).map(|ci| iso_mu_inv_c3(*mats_f.mur_phys.get_cell(&mixed.cell_labels, ci))).collect();
    let pml_table_f = EmPmlTable::from_mixed(mixed, &problem.materials, f_eval, true, false);
    let pml_f = pml_table_f.has_any().then_some(&pml_table_f);

    let mut solutions = Vec::with_capacity(modes.freqs_c.len());
    let mut scalars = Vec::new();
    let mut mode_scalars = Vec::new();
    let q_opt_modes = if problem.has_loss() && !modes.freqs_c.is_empty() {
        Some(crate::heat_source::compute_2d_axisym_heat_source_mixed(mixed, &ned, &phi_map, problem, &modes)?)
    } else {
        None
    };
    for (j, f) in modes.freqs_c.iter().enumerate() {
        let (mut fields, cells) = axisym_fields_cells_mixed(mixed, &ned, &phi_map, &mui_rz, pml_f, &modes, j);
        if let Some(ref qs) = q_opt_modes {
            fields.push(Field::scalar("Q_opt", "W/m^3", qs[j].0.clone()));
        }
        let lossy = f.im.abs() > 1e-12 * f.re.abs().max(1.0);
        let label = if lossy {
            format!("mode {}: {:.6e} {:+.3e}i Hz (Q = {:.3e})", j + 1, f.re, f.im, f.re / (2.0 * f.im.abs()))
        } else {
            format!("mode {}: {:.6} GHz", j + 1, f.re / 1e9)
        };
        solutions.push(Solution {
            label,
            fields,
            cell_fields: cell_fields_of(&cells),
            value: Some(f.re),
            eigenvalue: Some([f.re, f.im]),
        });
        if lossy {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "f",
                "Hz",
                format!("f{} (Hz)", j + 1),
                Scalar::Text(format!("{:.8e} {:+.4e}i", f.re, f.im)),
            );
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "Q",
                "",
                format!("Q{}", j + 1),
                Scalar::Num(f.re / (2.0 * f.im.abs())),
            );
        } else {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "f",
                "Hz",
                format!("f{} (Hz)", j + 1),
                Scalar::Num(f.re),
            );
        }
        let shares = axisym_mixed_domain_energy_shares(mixed, &ned, &phi_map, &eps_rz, pml_f, &modes, j);
        push_axisym_domain_share_scalars(j + 1, &shares, &mut scalars, &mut mode_scalars);
    }
    scalars.push(("azimuthal_order".into(), Scalar::Num(azimuthal_order as f64)));
    let mut log = vec![format!(
        "axisymmetric mixed order {}, azimuthal order {azimuthal_order}, {} dofs, shift {:.4e} Hz",
        problem.order, asm.n_tot, f_search
    )];
    if !modes.converged {
        log.push("warning: the eigensolver did not converge every mode to the requested tolerance".into());
    }
    let solver_kind =
        if is_lossless_hermitian_pencil(&asm) { "shift_invert_hermitian" } else { "shift_invert_complex" };
    let mut diag = crate::diag::EmsDiag::new(solver_kind);
    diag.record_mode_residuals(solver_kind, modes.residuals.clone(), modes.converged, Some(modes.restarts));
    push_axisym_mode_warnings(&mut diag, &mut log, &modes, f_search, n_modes);
    let (diagnostics, error_budget) = diag.finish();
    Ok(SolveResult {
        physics: "ems".into(),
        study: "axisymmetric_modes".into(),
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

pub fn assemble_axisym_mixed(
    mesh: &MixedDiscretisation,
    problem: &Problem,
    m: f64,
    f_search: f64,
) -> Result<(AxiAssembly, NedMixed, MixedLagrangeDofMap), String> {
    if mesh.dim != 2 {
        return Err("an axisymmetric problem needs a 2D mesh in (r, z)".into());
    }
    let order = problem.order;
    if order != 1 && order != 2 {
        return Err("element order must be 1 or 2".into());
    }
    let (lo, hi) = mesh.bbox();
    let extent = (hi[0] - lo[0]).max(hi[1] - lo[1]).max(1e-30);
    let r_axis_tol = 1e-9 * extent;
    if lo[0] < -r_axis_tol {
        return Err(format!(
            "the mesh of an axisymmetric problem must lie in r >= 0 (found minimum r = {:.3e})",
            lo[0]
        ));
    }

    let ned = NedMixed::new(mesh, order);
    let phi_space = if order == 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Tensor };
    let phi_map = MixedLagrangeDofMap::new(mesh, phi_space);
    let net = ned.n_dofs;
    let nth = phi_map.n_dofs;
    let n_tot = net + nth;

    let mats = MixedCellMaterials::from_problem(mesh, problem)?;
    let pml_table = EmPmlTable::from_mixed(mesh, &problem.materials, f_search, true, false);
    let nc = mesh.n_cells();
    let mut eps_rz = Vec::with_capacity(nc);
    let mut mui_rz = Vec::with_capacity(nc);
    for ci in 0..nc {
        let re_rz = plane_tensor(mats.eps_phys_re.get_cell(&mesh.cell_labels, ci), 2);
        let im_rz = plane_tensor(mats.eps_phys_im.get_cell(&mesh.cell_labels, ci), 2);
        eps_rz.push(complex_eps_c3(&re_rz, &im_rz));
        mui_rz.push(iso_mu_inv_c3(*mats.mur_phys.get_cell(&mesh.cell_labels, ci)));
    }

    let mut a_coo = CCoo::new(n_tot, n_tot);
    let mut b_coo = CCoo::new(n_tot, n_tot);
    let mut scratch = NedEvalScratch::new();
    let mut w = Vec::new();
    let mut curl = Vec::new();
    let mut vals = Vec::new();
    let mut dxi = Vec::new();
    let mut gn = Vec::new();
    let mut cb = Vec::new();
    let mut eb = Vec::new();
    let mut kl = Vec::new();
    let mut ml = Vec::new();

    for ci in 0..nc {
        let iso = IsoparametricCell::from_mesh(mesh, ci);
        let rule = quad_rule_mixed(iso.cell_type, 6);
        let nloc_e = nedelec_nloc(iso.cell_type, order);
        let pd = phi_map.cell_dofs(ci);
        let nl = pd.len();
        let nb = nloc_e + nl;
        gn.resize(nl, [0.0; 2]);
        cb.resize(nb, [c(0.0, 0.0); 3]);
        eb.resize(nb, [c(0.0, 0.0); 3]);
        kl.clear();
        kl.resize(nb * nb, c(0.0, 0.0));
        ml.clear();
        ml.resize(nb * nb, c(0.0, 0.0));

        for (xi, &w_ref) in rule.pts.iter().zip(&rule.w) {
            let jac = eval_cell_basis_2d(mesh, &ned, ci, &iso, xi, &mut scratch, &mut w, &mut curl);
            let r = jac.x[0];
            if r <= 0.0 {
                return Err("degenerate axisymmetric cell with non-positive interior radius".into());
            }
            lagrange_shape_into(iso.cell_type, phi_space, xi, &mut vals, &mut dxi);
            for a in 0..nl {
                let g3 = jac.map_grad(dxi[a]);
                gn[a] = [g3[0], g3[1]];
            }
            let (ep, mui, _) = pml_table.eval_2d(ci, eps_rz[ci], mui_rz[ci], [jac.x[0], jac.x[1]], true);
            add_axisym_point(
                nloc_e,
                nl,
                m,
                r,
                w_ref * jac.det.abs() * r,
                &w,
                &curl,
                &vals,
                &gn,
                &ep,
                &mui,
                &mut cb,
                &mut eb,
                &mut kl,
                &mut ml,
            );
        }

        let mut dofs = ned.cell_dofs(ci).to_vec();
        dofs.extend(pd.iter().map(|&p| net + p));
        a_coo.push_block(&dofs, &dofs, &kl);
        b_coo.push_block(&dofs, &dofs, &ml);
    }

    add_ibc_2d_axisym_mixed(mesh, &ned, &phi_map, f_search, &problem.pec, &problem.surface_impedance, &mut a_coo)?;
    crate::ibc::add_sheet2d_2d_axisym_mixed_with_temp(
        mesh,
        &ned,
        &phi_map,
        f_search,
        &problem.pec,
        &problem.sheet_2d,
        problem.imported_potential.as_deref(),
        problem.sheet2d_temperature(),
        problem.cell_temperatures.as_deref(),
        &mut a_coo,
    )?;
    let a_full = a_coo.to_csr();
    let b_full = b_coo.to_csr();

    let nv = mesh.n_points();
    let ibc_labels: Vec<i32> = problem
        .surface_impedance
        .iter()
        .flat_map(|b| b.labels.iter().copied())
        .chain(problem.sheet_2d.iter().flat_map(|b| b.labels.iter().copied()))
        .collect();
    let mut fixed_set = std::collections::BTreeSet::new();

    for f in 0..mesh.n_facets() {
        let l = mesh.facet_labels[f];
        let fv = mesh.facet(f);
        let e = mesh.edge_index(fv[0], fv[1]).expect("2D facet edge");
        let on_axis = mesh.exterior_facets[f]
            && !problem.pec.contains(&l)
            && fv.iter().all(|&v| mesh.point(v as usize)[0] <= r_axis_tol);
        if on_axis {
            fixed_set.insert(net + fv[0] as usize);
            fixed_set.insert(net + fv[1] as usize);
            if order == 2 {
                fixed_set.insert(net + nv + e);
            }
            if m.abs() >= 0.5 {
                if order == 1 {
                    fixed_set.insert(e);
                } else {
                    fixed_set.insert(2 * e);
                    fixed_set.insert(2 * e + 1);
                }
            }
            continue;
        }
        let is_pec = problem.pec.contains(&l)
            || (mesh.exterior_facets[f] && !ibc_labels.contains(&l) && !problem.pmc.contains(&l));
        if is_pec {
            if order == 1 {
                fixed_set.insert(e);
            } else {
                fixed_set.insert(2 * e);
                fixed_set.insert(2 * e + 1);
                fixed_set.insert(net + nv + e);
            }
            fixed_set.insert(net + fv[0] as usize);
            fixed_set.insert(net + fv[1] as usize);
        }
    }
    for v in 0..nv {
        if mesh.point(v)[0] <= r_axis_tol {
            fixed_set.insert(net + v);
        }
    }

    let fixed: Vec<usize> = fixed_set.into_iter().collect();
    let free = free_dofs(n_tot, &fixed);
    Ok((
        AxiAssembly { m, order, a: a_full.submatrix(&free, &free), b: b_full.submatrix(&free, &free), free, n_tot },
        ned,
        phi_map,
    ))
}

#[allow(clippy::too_many_arguments)]
fn axisym_fields_cells_mixed(
    mixed: &MixedDiscretisation,
    ned: &NedMixed,
    phi_map: &MixedLagrangeDofMap,
    mui_rz: &[C3],
    pml: Option<&EmPmlTable>,
    modes: &AxiModes,
    j: usize,
) -> (Vec<Field>, CellFields) {
    let order = modes.order;
    let space = mixed_output_space(order);
    let m = modes.m;
    let m_abs_round = m.abs().round() as i64;
    let omega = (2.0 * std::f64::consts::PI * modes.freqs[j]).max(1e-300);
    let q = c(0.0, 1.0) / (omega * MU0);
    let (lo, hi) = mixed.bbox();
    let r_tol = 1e-11 * (hi[0] - lo[0]).max(hi[1] - lo[1]).max(1e-30);
    let net = ned.n_dofs;
    let x = &modes.vectors[j];

    let mut scratch = NedEvalScratch::new();
    let mut w = Vec::new();
    let mut curl = Vec::new();
    let mut vals = Vec::new();
    let mut dxi = Vec::new();

    let (_, eh) = sample_mixed_cell_nodes(mixed, space, [[c(f64::NAN, f64::NAN); 3]; 2], |mc, iso, refs, dst| {
        let cdofs = ned.cell_dofs(mc);
        let pd = phi_map.cell_dofs(mc);
        for (loc_i, xi) in refs.iter().enumerate() {
            let jac = eval_cell_basis_2d(mixed, ned, mc, iso, xi, &mut scratch, &mut w, &mut curl);
            lagrange_shape_into(iso.cell_type, phi_map.space, xi, &mut vals, &mut dxi);
            let (mut er, mut ez, mut cth) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
            for (s, &gd) in cdofs.iter().enumerate() {
                let cf = x[gd];
                er += cf * w[s][0];
                ez += cf * w[s][1];
                cth += cf * curl[s];
            }
            let (mut psi, mut dpsi_dr, mut dpsi_dz) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
            for (a, &gp) in pd.iter().enumerate() {
                let cf = x[net + gp];
                psi += cf * vals[a];
                let g3 = jac.map_grad(dxi[a]);
                dpsi_dr += cf * g3[0];
                dpsi_dz += cf * g3[1];
            }
            let r = jac.x[0];
            let (et, cr, cz) = if r > r_tol {
                (c(0.0, -1.0) * psi / r, c(0.0, 1.0) * (dpsi_dz - ez * m) / r, c(0.0, 1.0) * (-dpsi_dr + er * m) / r)
            } else {
                let et_axis = if m_abs_round == 1 { c(0.0, -1.0) * dpsi_dr } else { c(0.0, 0.0) };
                if m_abs_round != 1 {
                    er = c(0.0, 0.0);
                }
                if m_abs_round != 0 {
                    ez = c(0.0, 0.0);
                }
                (et_axis, c(0.0, 0.0), c(0.0, 0.0))
            };
            let ct = -cth;
            let mui = match pml {
                Some(p) => p.eval_2d(mc, [[c(1.0, 0.0); 3]; 3], mui_rz[mc], [jac.x[0], jac.x[1]], true).1,
                None => mui_rz[mc],
            };
            let curl_vec = [cr, cz, ct];
            let mut h_loc = [c(0.0, 0.0); 3];
            for a in 0..3 {
                for b in 0..3 {
                    h_loc[a] += mui[a][b] * curl_vec[b] * q;
                }
            }
            dst[loc_i] = [[er, ez, et], h_loc];
        }
    });

    let e: Vec<[C; 3]> = eh.iter().map(|v| v[0]).collect();
    let h: Vec<[C; 3]> = eh.iter().map(|v| v[1]).collect();
    let big = e.iter().flat_map(|v| v.iter()).copied().filter(|z| z.is_finite()).fold(c(0.0, 0.0), |acc, z| {
        if z.norm() > acc.norm() {
            z
        } else {
            acc
        }
    });
    let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
    let vec_mag =
        |arr: &[[C; 3]]| -> Vec<f64> {
            arr.iter()
                .map(|v| {
                    if v[0].is_finite() {
                        (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt()
                    } else {
                        f64::NAN
                    }
                })
                .collect()
        };
    let mag = vec_mag(&e);
    let mag_h = vec_mag(&h);
    let s = 1.0 / mag.iter().copied().filter(|x| x.is_finite()).fold(0.0, f64::max).max(1e-300);
    let avg = |v: Vec<f64>| {
        let scaled: Vec<f64> = v.iter().map(|&x| if x.is_finite() { x * s } else { f64::NAN }).collect();
        node_average_mixed(mixed, &scaled, 1, space)
    };
    let rot_re = |arr: &[[C; 3]], k: usize| -> Vec<f64> {
        arr.iter().map(|v| if v[k].is_finite() { (v[k] * rot).re } else { f64::NAN }).collect()
    };
    let fields = vec![
        Field::scalar("|E|", "a.u.", avg(mag)),
        Field::scalar("Re Ex", "a.u.", avg(rot_re(&e, 0))),
        Field::scalar("Re Ey", "a.u.", avg(rot_re(&e, 2))),
        Field::scalar("Re Ez", "a.u.", avg(rot_re(&e, 1))),
        Field::scalar("|H|", "A/m", avg(mag_h)),
        Field::scalar("Re Hx", "A/m", avg(rot_re(&h, 0))),
        Field::scalar("Re Hy", "A/m", avg(rot_re(&h, 2))),
        Field::scalar("Re Hz", "A/m", avg(rot_re(&h, 1))),
    ];
    let mut cells = CellFields::new_mixed(mixed, order);
    for (k, name) in [(0, "Ex"), (2, "Ey"), (1, "Ez")] {
        let z: Vec<C> =
            e.iter().map(|v| if v[k].is_finite() { v[k] * rot * s } else { c(f64::NAN, f64::NAN) }).collect();
        cells.push_complex(name, "a.u.", z.iter().map(|x| x.re).collect(), z.iter().map(|x| x.im).collect());
    }
    for (k, name) in [(0, "Hx"), (2, "Hy"), (1, "Hz")] {
        let z: Vec<C> =
            h.iter().map(|v| if v[k].is_finite() { v[k] * rot * s } else { c(f64::NAN, f64::NAN) }).collect();
        cells.push_complex(name, "A/m", z.iter().map(|x| x.re).collect(), z.iter().map(|x| x.im).collect());
    }
    (fields, cells)
}
