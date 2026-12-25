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
    c3_dot_rr, complex_eps_c3, is_c3_slice_non_symmetric, iso_mu_inv_c3, mixed_output_space, sample_mixed_cell_nodes,
    EmPmlTable, MixedCellMaterials, C3,
};
use crate::modes::C0;
use crate::problem::{Problem, Study, SurfaceImpedanceBc};
use crate::qnm::{
    append_circle_dft_terms, collect_pml_rational_singularities, filter_and_dedup_singularities,
    left_eigenvector_transpose_nep, record_qnm_mode_scalars, resolve_qnm_dipole, DispersiveQnmConfig,
    DispersiveQnmSolve, DomainDispersion, NepDerivTerm, QnmModeMetrics,
};
use femcore::edge::{cell_data, edge_basis, tri_g, CellData};
use femcore::edge_mixed::{eval_cell_basis_2d, nedelec_nloc, NedEvalScratch, NedMixed};
use femcore::fem::*;
use femcore::fem_mixed::{lagrange_shape_into, quad_rule_mixed, IsoparametricCell, LagrangeSpace, MixedLagrangeDofMap};
use femcore::fields::{local_bary, node_average, node_average_mixed, CellFields};
use femcore::linalg::contour::Ellipse;
use femcore::linalg::csr::{c, CCoo, CCsr, C};
use femcore::linalg::driver::eigs_complex;
use femcore::linalg::nep::{NepTerm, NonlinearEigenProblem};
use femcore::linalg::nleigs::{curl_curl_saddle_point_nep, nleigs, NleigsOptions, SaddleMassTerm};
use femcore::linalg::vecops::{dotu, norm2};
use femcore::material;
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::optical::{fine_rule, EPS0, MU0};
use femcore::periodic::Reduction;
use femcore::pml::{pml_jacobian_scaled, pullback_maxwell};
use femcore::props::{Materials, Pml, TensorKind};
use femcore::section::plane_tensor;
use nyx_physics::{cell_fields_of, Discretisation, Field, Mesh, Scalar, Solution, SolveResult};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;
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
        let pml_table = EmPmlTable::from_simplex_axisym(mesh, m, f_ref, true, false);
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
        let pml_table = EmPmlTable::from_simplex_axisym(mesh, &problem.materials, f_ref, true, false);
        let pml = pml_table.has_any().then_some(pml_table);
        Ok(AxiMaterial { eps, mu, eps_c3, mu_inv_c3, pml })
    }

    /// Attaches a curvilinear/Cartesian PML table (`EmPmlTable`) so assembly and field evaluation
    /// sample `s_theta = r_tilde / r` at Gauss quadrature points (R6d).
    pub fn with_pml(mut self, mesh: &Discretisation, pml: &std::collections::BTreeMap<i32, Pml>) -> AxiMaterial {
        let m = Materials { pml: pml.clone(), ..Default::default() };
        let table = EmPmlTable::from_simplex_axisym(mesh, &m, 1e9, true, false);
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
    /// raw converged Krylov candidate count accumulated across initial + fallback shifts (`AX-11`)
    pub raw_converged: usize,
    /// count of raw near-zero / gradient-nullspace candidates deflated (`lam.re <= 1e-6 * scale`, `AX-11`)
    pub nullspace_filtered: usize,
    /// lower frequency bound (Hz) certified across the shift window (`AX-11`)
    pub search_min_hz: f64,
    /// upper frequency bound (Hz) certified across the shift window (`AX-11`)
    pub search_max_hz: f64,
}

/// Fields of one mode at a point in `(0 = r, 1 = z, 2 = theta)` order.
#[derive(Clone, Copy, Debug, Default)]
pub struct Fields3 {
    pub e: [C; 3],
    pub d: [C; 3],
    pub h: [C; 3],
}

pub struct AxiCtx<'a> {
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

    /// Evaluates `E`, `D`, and `H` in `(r, z, theta)` order from `(E_rz, \Psi = i r E_theta)` at barycentric point `l`
    /// for real or complex angular frequency `omega`.
    pub(crate) fn fields_at_omega(
        &self,
        x: &[C],
        m: f64,
        omega: C,
        mat: &AxiMaterial,
        ci: usize,
        l: &[f64; 3],
    ) -> Fields3 {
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
        let denom = omega * MU0;
        let q = if denom.norm() > 1e-300 { c(0.0, 1.0) / denom } else { c(0.0, 0.0) };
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

    /// Evaluates `E`, `D`, and `H` in `(r, z, theta)` order from `(E_rz, \Psi = i r E_theta)` at barycentric point `l`.
    pub fn fields(&self, x: &[C], m: f64, omega: f64, mat: &AxiMaterial, ci: usize, l: &[f64; 3]) -> Fields3 {
        self.fields_at_omega(x, m, c(omega.max(1e-300), 0.0), mat, ci, l)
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
) -> (Vec<(C, Vec<C>, f64)>, usize) {
    let mut modes = Vec::new();
    let mut nullspace_filtered = 0usize;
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
        if !lam.is_finite() || lam.re <= 1e-6 * sigma_scale {
            nullspace_filtered += 1;
            continue;
        }
        if res_i > 1e-5 {
            continue;
        }
        let mut x = vec![c(0.0, 0.0); n_tot];
        for (a, &dof) in free.iter().enumerate() {
            x[dof] = pairs.vectors[i][a];
        }
        modes.push((f, x, res_i));
    }
    (modes, nullspace_filtered)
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
    let mut raw_converged = 0usize;
    let mut nullspace_filtered = 0usize;
    let mut min_shift_hz = f_target;
    let mut max_shift_hz = f_target;
    let (mut modes, mut restarts, mut matvecs, mut converged) = match run_eigs(sigma, ask0) {
        Ok(pairs) => {
            raw_converged += pairs.values.len();
            let (ms, nf) = collect_valid_axisym_modes(&pairs, scale, f_target, &mut nearest_raw, free, n_tot);
            nullspace_filtered += nf;
            (ms, pairs.restarts, pairs.matvecs, pairs.converged)
        }
        Err(e) if e == femcore::progress::CANCELLED => return Err(e),
        Err(_) => (Vec::new(), 0, 0, false),
    };

    // AX-11: When the curl-curl zero-frequency gradient nullspace fills the initial Krylov slots,
    // immediately expand the subspace at f_target before jumping away in frequency.
    if modes.len() < nev && n_free > ask0 + 1 {
        let ask_wide = (3 * nev).max(nev + 24).min(n_free - 1);
        if ask_wide > ask0 {
            if let Ok(pr) = run_eigs(sigma, ask_wide) {
                restarts += pr.restarts;
                matvecs += pr.matvecs;
                raw_converged += pr.values.len();
                let (cand, nf) = collect_valid_axisym_modes(&pr, scale, f_target, &mut nearest_raw, free, n_tot);
                nullspace_filtered += nf;
                merge_axisym_modes(&mut modes, cand);
                if pr.converged || modes.len() >= nev {
                    converged = true;
                }
            }
        }
    }

    // O1-2: If the initial shift hit an eigenvalue (`!converged` or singular shifted factorisation),
    // retry with a slightly detuned real multiplicative shift (`|sigma_det| > 1e-12 * scale`).
    if !converged && modes.len() < nev && n_free > 2 {
        let ask_retry = (nev + 12).max(2 * nev).min(n_free - 1);
        for factor in [1.0 - 1e-4, 1.0 + 1.37e-4] {
            let f_det = f_target * factor;
            min_shift_hz = min_shift_hz.min(f_det);
            max_shift_hz = max_shift_hz.max(f_det);
            let k0_det = 2.0 * std::f64::consts::PI * f_det / C0;
            let sigma_det = (k0_det * k0_det).max(1e-11 * scale);
            match run_eigs(sigma_det, ask_retry) {
                Ok(pr) => {
                    restarts += pr.restarts;
                    matvecs += pr.matvecs;
                    raw_converged += pr.values.len();
                    let (cand, nf) = collect_valid_axisym_modes(&pr, scale, f_target, &mut nearest_raw, free, n_tot);
                    nullspace_filtered += nf;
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
    // Step bidirectionally around `f_target` (AX-11) when fewer than `nev` valid modes have converged.
    if modes.len() < nev && n_free > 2 && f_target > 0.0 {
        let ask_step = (2 * nev + 12).max(nev + 20).min(n_free - 1);
        for step_mul in [0.82_f64, 1.24, 0.62, 1.650_137, 0.45, 2.700_173, 4.400_211] {
            let f_step = f_target * step_mul;
            min_shift_hz = min_shift_hz.min(f_step);
            max_shift_hz = max_shift_hz.max(f_step);
            let k0_step = 2.0 * std::f64::consts::PI * f_step / C0;
            let sigma_step = (k0_step * k0_step).max(1e-11 * scale);
            match run_eigs(sigma_step, ask_step) {
                Ok(pr) => {
                    restarts += pr.restarts;
                    matvecs += pr.matvecs;
                    raw_converged += pr.values.len();
                    let (cand, nf) =
                        collect_valid_axisym_modes(&pr, sigma_step.max(scale), f_target, &mut nearest_raw, free, n_tot);
                    nullspace_filtered += nf;
                    merge_axisym_modes(&mut modes, cand);
                    if pr.converged || modes.len() >= nev {
                        converged = true;
                    }
                    if modes.len() >= nev && step_mul > 1.0 {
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
    let min_found_hz = modes.iter().map(|x| x.0.re).fold(f64::INFINITY, f64::min);
    let max_found_hz = modes.iter().map(|x| x.0.re).fold(0.0_f64, f64::max);
    let search_min_hz = (min_shift_hz / std::f64::consts::SQRT_2).min(min_found_hz);
    let search_max_hz = (max_shift_hz * std::f64::consts::SQRT_2).max(max_found_hz);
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
        raw_converged,
        nullspace_filtered,
        search_min_hz,
        search_max_hz,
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
                    "no axisymmetric modes converged in [{:.4e}, {:.4e}] Hz around f_search = {f_search:.6e} Hz (nearest candidate at {fc:.6e} Hz, delta = {df:+.3e} Hz; {} nullspace/static filtered)",
                    modes.search_min_hz, modes.search_max_hz, modes.nullspace_filtered
                )
            }
            None => format!(
                "no axisymmetric modes converged in [{:.4e}, {:.4e}] Hz around f_search = {f_search:.6e} Hz ({} nullspace/static filtered)",
                modes.search_min_hz, modes.search_max_hz, modes.nullspace_filtered
            ),
        };
        diag.push_warning("no_modes_found", nyx_physics::DiagnosticSeverity::Warning, &msg);
        log.push(format!("warning: {msg}"));
    } else if modes.freqs_c.len() < requested_n_modes {
        let msg = format!(
            "requested {requested_n_modes} axisymmetric mode(s), found {} in [{:.4e}, {:.4e}] Hz ({} raw candidates, {} nullspace/static filtered)",
            modes.freqs_c.len(),
            modes.search_min_hz,
            modes.search_max_hz,
            modes.raw_converged,
            modes.nullspace_filtered
        );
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

/// Per-mode axisymmetric modal summary metrics (`AX-10`, `AX-17`).
#[derive(Clone, Copy, Debug, Default)]
pub struct AxisymModeSummary {
    pub e_theta_share: f64,
    pub e_meridian_share: f64,
    pub pol: &'static str,
    pub v_eff_m3: f64,
    pub vg_ng: Option<(f64, f64)>,
}

#[derive(Default)]
struct AxisymStatsAcc {
    p_theta: f64,
    u_tot: f64,
    r_u_tot: f64,
    u_e_tot: f64,
    u_e_theta: f64,
    peak_u_e: f64,
}

impl AxisymStatsAcc {
    #[inline]
    fn push_qp(&mut self, r: f64, da: f64, e: [C; 3], d: [C; 3], h: [C; 3]) {
        let dv = 2.0 * PI * r * da;
        // Poynting flux along +theta: S_theta = 0.5 Re(Ez* Hr - Er* Hz)
        self.p_theta += 0.5 * (e[1].conj() * h[0] - e[0].conj() * h[1]).re * da;
        let u_e_th = (e[2].conj() * d[2]).re.max(0.0);
        let u_e_rz = ((e[0].conj() * d[0]).re + (e[1].conj() * d[1]).re).max(0.0);
        let u_e_dens = (e[0].conj() * d[0] + e[1].conj() * d[1] + e[2].conj() * d[2]).re.max(0.0);
        let u_e = 0.25 * u_e_dens;
        let u_m = 0.25 * MU0 * (h[0].norm_sqr() + h[1].norm_sqr() + h[2].norm_sqr());
        let u_em = u_e + u_m;
        self.u_tot += dv * u_em;
        self.r_u_tot += dv * r * u_em;
        self.u_e_tot += dv * (u_e_rz + u_e_th).max(u_e_dens);
        self.u_e_theta += dv * u_e_th;
        if u_e_dens.is_finite() && u_e_dens > self.peak_u_e {
            self.peak_u_e = u_e_dens;
        }
    }

    fn finish(self, m: f64) -> AxisymModeSummary {
        let (e_theta_share, e_meridian_share) = if self.u_e_tot > 0.0 && self.u_e_tot.is_finite() {
            let eth = (self.u_e_theta / self.u_e_tot).clamp(0.0, 1.0);
            (eth, (1.0 - eth).clamp(0.0, 1.0))
        } else {
            (0.0, 1.0)
        };
        let pol = if e_theta_share >= 0.85 {
            "TE"
        } else if e_theta_share <= 0.15 {
            "TM"
        } else {
            "hybrid"
        };
        let v_eff_m3 = if self.peak_u_e > 1e-300 && self.u_e_tot > 0.0 && self.u_e_tot.is_finite() {
            self.u_e_tot / self.peak_u_e
        } else {
            0.0
        };
        let vg_ng = if m.abs() >= 1e-9 && self.u_tot > 0.0 && self.u_tot.is_finite() && self.p_theta.is_finite() {
            let r_eff = self.r_u_tot / self.u_tot;
            let vg = (2.0 * PI * r_eff * self.p_theta) / self.u_tot;
            if vg.abs() > 1e-3 && vg.is_finite() {
                Some((vg, C0 / vg))
            } else {
                None
            }
        } else {
            None
        };
        AxisymModeSummary { e_theta_share, e_meridian_share, pol, v_eff_m3, vg_ng }
    }
}

/// Computes `v_g`/`n_g`, polarization shares `(E_theta, E_meridian)`, `pol`, and Oxborrow `V_eff` for simplex mode `j`.
fn axisym_mode_summary_and_vg(
    mesh: &Discretisation,
    mat: &AxiMaterial,
    modes: &AxiModes,
    j: usize,
) -> AxisymModeSummary {
    let ctx = AxiCtx::new(mesh, modes.order);
    let (pts, wts) = fine_rule();
    let omega = (2.0 * PI * modes.freqs[j]).max(1e-300);
    let mut acc = AxisymStatsAcc::default();
    for ci in 0..mesh.n_cells() {
        if mat.pml.as_ref().is_some_and(|p| p.is_pml(ci)) {
            continue;
        }
        let area = ctx.geo.vol[ci];
        let v = mesh.cell(ci);
        let (r0, r1, r2) = (mesh.point(v[0] as usize)[0], mesh.point(v[1] as usize)[0], mesh.point(v[2] as usize)[0]);
        for (l, &w) in pts.iter().zip(&wts) {
            let r = (l[0] * r0 + l[1] * r1 + l[2] * r2).max(0.0);
            let f = ctx.fields(&modes.vectors[j], modes.m, omega, mat, ci, l);
            acc.push_qp(r, w * area, f.e, f.d, f.h);
        }
    }
    acc.finish(modes.m)
}

/// Mixed Tri+Quad counterpart of [`axisym_mode_summary_and_vg`].
#[allow(clippy::too_many_arguments)]
fn axisym_mixed_mode_summary_and_vg(
    mixed: &MixedDiscretisation,
    ned: &NedMixed,
    phi_map: &MixedLagrangeDofMap,
    eps_rz: &[C3],
    mui_rz: &[C3],
    pml: Option<&EmPmlTable>,
    modes: &AxiModes,
    j: usize,
) -> AxisymModeSummary {
    let m = modes.m;
    let m_abs_round = m.abs().round() as i64;
    let omega = (2.0 * PI * modes.freqs[j]).max(1e-300);
    let q_fac = c(0.0, 1.0) / (omega * MU0);
    let (lo, hi) = mixed.bbox();
    let r_tol = 1e-11 * (hi[0] - lo[0]).max(hi[1] - lo[1]).max(1e-30);
    let net = ned.n_dofs;
    let x = &modes.vectors[j];

    let mut scratch = NedEvalScratch::new();
    let mut w = Vec::new();
    let mut curl = Vec::new();
    let mut vals = Vec::new();
    let mut dxi = Vec::new();
    let mut acc = AxisymStatsAcc::default();

    for ci in 0..mixed.n_cells() {
        if pml.is_some_and(|p| p.is_pml(ci)) {
            continue;
        }
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let rule = quad_rule_mixed(iso.cell_type, 6);
        let cdofs = ned.cell_dofs(ci);
        let pd = phi_map.cell_dofs(ci);
        let ec = eps_rz[ci];
        let mui = mui_rz[ci];
        for (xi, &w_ref) in rule.pts.iter().zip(&rule.w) {
            let jac = eval_cell_basis_2d(mixed, ned, ci, &iso, xi, &mut scratch, &mut w, &mut curl);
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
            let r = jac.x[0].max(0.0);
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
            let e_loc = [er, ez, et];
            let curl_vec = [cr, cz, ct];
            let mut d_loc = [c(0.0, 0.0); 3];
            let mut h_loc = [c(0.0, 0.0); 3];
            for a in 0..3 {
                for b in 0..3 {
                    d_loc[a] += ec[a][b] * e_loc[b] * EPS0;
                    h_loc[a] += mui[a][b] * curl_vec[b] * q_fac;
                }
            }
            acc.push_qp(r, w_ref * jac.det.abs(), e_loc, d_loc, h_loc);
        }
    }
    acc.finish(m)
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

fn push_axisym_summary_scalars(
    mode_num: usize,
    summary: &AxisymModeSummary,
    scalars: &mut Vec<(String, Scalar)>,
    mode_scalars: &mut Vec<nyx_physics::ModeScalarMeta>,
) {
    let mode_index = mode_num.saturating_sub(1);
    push_axisym_vg_scalars(mode_num, summary.vg_ng, scalars, mode_scalars);
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        mode_index,
        "E_theta share",
        "",
        format!("E_theta share {mode_num}"),
        Scalar::Num(summary.e_theta_share),
    );
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        mode_index,
        "E_meridian share",
        "",
        format!("E_meridian share {mode_num}"),
        Scalar::Num(summary.e_meridian_share),
    );
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        mode_index,
        "pol",
        "",
        format!("pol {mode_num}"),
        Scalar::Text(summary.pol.to_owned()),
    );
    if summary.v_eff_m3 > 0.0 && summary.v_eff_m3.is_finite() {
        nyx_physics::push_mode_scalar(
            scalars,
            mode_scalars,
            mode_index,
            "V_eff",
            "m^3",
            format!("V_eff {mode_num} (m^3)"),
            Scalar::Num(summary.v_eff_m3),
        );
    }
}

fn push_axisym_scan_telemetry(modes: &AxiModes, scalars: &mut Vec<(String, Scalar)>) {
    scalars.push(("converged_modes".into(), Scalar::Num(modes.freqs_c.len() as f64)));
    scalars.push(("search_min_hz".into(), Scalar::Num(modes.search_min_hz)));
    scalars.push(("search_max_hz".into(), Scalar::Num(modes.search_max_hz)));
    scalars.push(("nullspace_filtered".into(), Scalar::Num(modes.nullspace_filtered as f64)));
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

fn axisym_fields_cells_opt(
    mesh: &Discretisation,
    mat: &AxiMaterial,
    x: &[C],
    m: f64,
    order: usize,
    omega: C,
    include_b: bool,
) -> (Vec<Field>, CellFields) {
    let ctx = AxiCtx::new(mesh, order);
    let (nc, nloc) = (mesh.n_cells(), mesh.nloc(order));
    let lam = local_bary(2, order);
    let mut e = vec![[c(0.0, 0.0); 3]; nc * nloc];
    let mut h = vec![[c(0.0, 0.0); 3]; nc * nloc];
    let mut b = if include_b { vec![[c(0.0, 0.0); 3]; nc * nloc] } else { Vec::new() };
    for ci in 0..nc {
        let mu_cell = mat.mu[ci];
        for (a, l) in lam.iter().enumerate() {
            let fl = ctx.fields_at_omega(x, m, omega, mat, ci, &[l[0], l[1], l[2]]);
            let idx = ci * nloc + a;
            e[idx] = fl.e;
            h[idx] = fl.h;
            if include_b {
                b[idx] = [mu_cell[0] * MU0 * fl.h[0], mu_cell[1] * MU0 * fl.h[1], mu_cell[2] * MU0 * fl.h[2]];
            }
        }
    }
    let big =
        e.iter().flat_map(|v| v.iter()).cloned().fold(c(0.0, 0.0), |m, z| if z.norm() > m.norm() { z } else { m });
    let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
    let mag: Vec<f64> = e.iter().map(|v| (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt()).collect();
    let mag_h: Vec<f64> = h.iter().map(|v| (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt()).collect();
    let s = 1.0 / mag.iter().cloned().fold(0.0, f64::max).max(1e-300);
    let avg = |vals: Vec<f64>| node_average(mesh, &vals.iter().map(|v| v * s).collect::<Vec<f64>>(), 1, order);
    let mut fields = vec![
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
    if include_b {
        let mag_b: Vec<f64> = b.iter().map(|v| (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt()).collect();
        fields.push(Field::scalar("|B|", "T", avg(mag_b)));
        fields.push(Field::scalar("Re Bx", "T", avg(b.iter().map(|v| (v[0] * rot).re).collect())));
        fields.push(Field::scalar("Re By", "T", avg(b.iter().map(|v| (v[2] * rot).re).collect())));
        fields.push(Field::scalar("Re Bz", "T", avg(b.iter().map(|v| (v[1] * rot).re).collect())));
        for (k, name) in [(0, "Bx"), (2, "By"), (1, "Bz")] {
            let z: Vec<C> = b.iter().map(|v| v[k] * rot * s).collect();
            cells.push_complex(name, "T", z.iter().map(|x| x.re).collect(), z.iter().map(|x| x.im).collect());
        }
    }
    (fields, cells)
}

/// Stage 3 on `SimplexMesh`: plot fields (`|E|`, `Re Ex..Ez`, `|H|`, `Re Hx..Hz`) and complex cell fields (`Ex..Ez`, `Hx..Hz`).
pub fn axisym_fields_cells(
    mesh: &Discretisation,
    mat: &AxiMaterial,
    modes: &AxiModes,
    j: usize,
) -> (Vec<Field>, CellFields) {
    let omega = c((2.0 * PI * modes.freqs[j]).max(1e-300), 0.0);
    axisym_fields_cells_opt(mesh, mat, &modes.vectors[j], modes.m, modes.order, omega, false)
}

/// Magnetic flux density `B = \mu_0 \mu_r H` plot fields (`|B|`, `Re Bx..Bz`, `"T"`) and complex cell fields
/// (`Bx..Bz`, `"T"`) for axisymmetric mode `j` on `SimplexMesh` (`AX-8`), scaled identically to `E` and `H`.
pub fn axisym_magnetic_flux_b(
    mesh: &Discretisation,
    mat: &AxiMaterial,
    modes: &AxiModes,
    j: usize,
) -> (Vec<Field>, CellFields) {
    let (all_fields, all_cells) = axisym_fields_cells_opt(
        mesh,
        mat,
        &modes.vectors[j],
        modes.m,
        modes.order,
        c((2.0 * PI * modes.freqs[j]).max(1e-300), 0.0),
        true,
    );
    let b_fields = all_fields.into_iter().filter(|f| f.name.contains('B')).collect();
    let mut b_cells = CellFields::new(mesh, modes.order);
    for cf in all_cells.fields {
        if cf.name.starts_with('B') {
            b_cells.fields.push(cf);
        }
    }
    (b_fields, b_cells)
}

/// Solves an `AxisymmetricModes` study on a `SimplexMesh` (`Discretisation`).
pub fn solve_axisymmetric(mesh: &Discretisation, problem: &Problem) -> Result<SolveResult, String> {
    if mesh.has_curved() {
        return Err(
            "curved meshes are not supported by simplex axisymmetric kernels; use mixed/isoparametric path or a straight mesh"
                .into(),
        );
    }
    if problem.dispersive_qnm.is_some() {
        return solve_axisym_dispersive_qnm(mesh, problem);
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
    let eff0;
    let mut prob_eff = if problem.materials.has_conductive_loss() {
        eff0 = problem.with_conductive_loss_at(f_search);
        &eff0
    } else {
        problem
    };
    let mut mat = AxiMaterial::from_problem_at_freq(mesh, prob_eff, f_search)?;
    let mut asm = assemble_axisym_with_bcs_and_sheets_with_temp(
        mesh,
        &mat,
        azimuthal_order as f64,
        prob_eff.order,
        f_search,
        &prob_eff.pec,
        &prob_eff.surface_impedance,
        &prob_eff.sheet_2d,
        prob_eff.imported_potential.as_deref(),
        prob_eff.sheet2d_temperature(),
        prob_eff.cell_temperatures.as_deref(),
        &prob_eff.pmc,
    )?;
    let mut modes = solve_axisym_pairs_with_allow_empty(&asm, f_search, n_modes, prob_eff.axisym_allow_empty)?;
    let eff1;
    if let Some(f_mode) = prob_eff.fixed_point_ibc_freq(f_search, modes.freqs.iter().copied()) {
        if problem.materials.has_conductive_loss() {
            eff1 = problem.with_conductive_loss_at(f_mode);
            prob_eff = &eff1;
        }
        mat = AxiMaterial::from_problem_at_freq(mesh, prob_eff, f_mode)?;
        asm = assemble_axisym_with_bcs_and_sheets_with_temp(
            mesh,
            &mat,
            azimuthal_order as f64,
            prob_eff.order,
            f_mode,
            &prob_eff.pec,
            &prob_eff.surface_impedance,
            &prob_eff.sheet_2d,
            prob_eff.imported_potential.as_deref(),
            prob_eff.sheet2d_temperature(),
            prob_eff.cell_temperatures.as_deref(),
            &prob_eff.pmc,
        )?;
        modes = solve_axisym_pairs_with_allow_empty(&asm, f_mode, n_modes, prob_eff.axisym_allow_empty)?;
    }
    let mut solutions = vec![];
    let mut scalars = vec![];
    let mut mode_scalars = vec![];
    let q_opt_modes = if prob_eff.has_loss() && !modes.freqs_c.is_empty() {
        Some(crate::heat_source::compute_2d_axisym_heat_source_simplex(mesh, prob_eff, &mat, &modes)?)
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
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "f re",
            "Hz",
            format!("f re {} (Hz)", j + 1),
            Scalar::Num(f.re),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "f im",
            "Hz",
            format!("f im {} (Hz)", j + 1),
            Scalar::Num(f.im),
        );
        let summary = axisym_mode_summary_and_vg(mesh, &mat, &modes, j);
        push_axisym_summary_scalars(j + 1, &summary, &mut scalars, &mut mode_scalars);
        let shares = axisym_domain_energy_shares(mesh, &mat, &modes, j);
        push_axisym_domain_share_scalars(j + 1, &shares, &mut scalars, &mut mode_scalars);
    }
    scalars.push(("azimuthal_order".into(), Scalar::Num(azimuthal_order as f64)));
    push_axisym_scan_telemetry(&modes, &mut scalars);
    let mut log = vec![format!(
        "azimuthal order {azimuthal_order}, {} dofs, shift {:.4e} Hz, span [{:.4e}, {:.4e}] Hz",
        asm.n_tot, f_search, modes.search_min_hz, modes.search_max_hz
    )];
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
    if problem.dispersive_qnm.is_some() {
        return Err(
            "dispersive QNM axisymmetric solver currently requires a simplex (Tri) mesh; remesh with triangles".into(),
        );
    }
    let m = azimuthal_order as f64;
    let mut f_eval = f_search;
    let eff0;
    let mut prob_eff = if problem.materials.has_conductive_loss() {
        eff0 = problem.with_conductive_loss_at(f_search);
        &eff0
    } else {
        problem
    };
    let (mut asm, mut ned, mut phi_map) = assemble_axisym_mixed(mixed, prob_eff, m, f_eval)?;
    let mut modes = solve_axisym_pairs_with_allow_empty(&asm, f_eval, n_modes, prob_eff.axisym_allow_empty)?;
    let eff1;
    if let Some(f_mode) = prob_eff.fixed_point_ibc_freq(f_search, modes.freqs.iter().copied()) {
        f_eval = f_mode;
        if problem.materials.has_conductive_loss() {
            eff1 = problem.with_conductive_loss_at(f_eval);
            prob_eff = &eff1;
        }
        (asm, ned, phi_map) = assemble_axisym_mixed(mixed, prob_eff, m, f_eval)?;
        modes = solve_axisym_pairs_with_allow_empty(&asm, f_eval, n_modes, prob_eff.axisym_allow_empty)?;
    }

    let mats_f = MixedCellMaterials::from_problem(mixed, prob_eff)?;
    let eps_rz: Vec<C3> = (0..mixed.n_cells())
        .map(|ci| {
            let re_rz = plane_tensor(mats_f.eps_phys_re.get_cell(&mixed.cell_labels, ci), 2);
            let im_rz = plane_tensor(mats_f.eps_phys_im.get_cell(&mixed.cell_labels, ci), 2);
            complex_eps_c3(&re_rz, &im_rz)
        })
        .collect();
    let mui_rz: Vec<C3> =
        (0..mixed.n_cells()).map(|ci| iso_mu_inv_c3(*mats_f.mur_phys.get_cell(&mixed.cell_labels, ci))).collect();
    let pml_table_f = EmPmlTable::from_mixed_axisym(mixed, &prob_eff.materials, f_eval, true, false);
    let pml_f = pml_table_f.has_any().then_some(&pml_table_f);

    let mut solutions = Vec::with_capacity(modes.freqs_c.len());
    let mut scalars = Vec::new();
    let mut mode_scalars = Vec::new();
    let q_opt_modes = if prob_eff.has_loss() && !modes.freqs_c.is_empty() {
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
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "f re",
            "Hz",
            format!("f re {} (Hz)", j + 1),
            Scalar::Num(f.re),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "f im",
            "Hz",
            format!("f im {} (Hz)", j + 1),
            Scalar::Num(f.im),
        );
        let summary = axisym_mixed_mode_summary_and_vg(mixed, &ned, &phi_map, &eps_rz, &mui_rz, pml_f, &modes, j);
        push_axisym_summary_scalars(j + 1, &summary, &mut scalars, &mut mode_scalars);
        let shares = axisym_mixed_domain_energy_shares(mixed, &ned, &phi_map, &eps_rz, pml_f, &modes, j);
        push_axisym_domain_share_scalars(j + 1, &shares, &mut scalars, &mut mode_scalars);
    }
    scalars.push(("azimuthal_order".into(), Scalar::Num(azimuthal_order as f64)));
    push_axisym_scan_telemetry(&modes, &mut scalars);
    let mut log = vec![format!(
        "axisymmetric mixed order {}, azimuthal order {azimuthal_order}, {} dofs, shift {:.4e} Hz, span [{:.4e}, {:.4e}] Hz",
        problem.order, asm.n_tot, f_search, modes.search_min_hz, modes.search_max_hz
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
    let pml_table = EmPmlTable::from_mixed_axisym(mesh, &problem.materials, f_search, true, false);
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

/// Magnetic flux density `B = \mu_0 \mu_r H` plot fields (`|B|`, `Re Bx..Bz`, `"T"`) and complex cell fields
/// (`Bx..Bz`, `"T"`) for axisymmetric mode `j` on `MixedDiscretisation` (`AX-8`).
#[allow(clippy::too_many_arguments)]
pub fn axisym_mixed_magnetic_flux_b(
    mixed: &MixedDiscretisation,
    ned: &NedMixed,
    phi_map: &MixedLagrangeDofMap,
    mui_rz: &[C3],
    mu_r_phys: &[f64],
    pml: Option<&EmPmlTable>,
    modes: &AxiModes,
    j: usize,
) -> (Vec<Field>, CellFields) {
    let (_, base_cells) = axisym_fields_cells_mixed(mixed, ned, phi_map, mui_rz, pml, modes, j);
    let space = mixed_output_space(modes.order);
    let mut hx = Vec::new();
    let mut hy = Vec::new();
    let mut hz = Vec::new();
    for cf in base_cells.fields {
        let vec_c: Vec<C> = cf.re.into_iter().zip(cf.im).map(|(r, i)| c(r, i)).collect();
        match cf.name.as_str() {
            "Hx" => hx = vec_c,
            "Hy" => hy = vec_c,
            "Hz" => hz = vec_c,
            _ => {}
        }
    }
    let nc = mixed.n_cells();
    let nloc = hx.len().checked_div(nc).unwrap_or(0);
    let mut bx = Vec::with_capacity(hx.len());
    let mut by = Vec::with_capacity(hy.len());
    let mut bz = Vec::with_capacity(hz.len());
    let mut mag_b = Vec::with_capacity(hx.len());
    for ci in 0..nc {
        let mu = MU0 * mu_r_phys[ci];
        for a in 0..nloc {
            let idx = ci * nloc + a;
            let b0 = hx[idx].scale(mu);
            let b1 = hy[idx].scale(mu);
            let b2 = hz[idx].scale(mu);
            bx.push(b0);
            by.push(b1);
            bz.push(b2);
            mag_b.push(if b0.is_finite() { (b0.norm_sqr() + b1.norm_sqr() + b2.norm_sqr()).sqrt() } else { f64::NAN });
        }
    }
    let avg = |vals: Vec<f64>| node_average_mixed(mixed, &vals, 1, space);
    let fields = vec![
        Field::scalar("|B|", "T", avg(mag_b)),
        Field::scalar("Re Bx", "T", avg(bx.iter().map(|v| v.re).collect())),
        Field::scalar("Re By", "T", avg(by.iter().map(|v| v.re).collect())),
        Field::scalar("Re Bz", "T", avg(bz.iter().map(|v| v.re).collect())),
    ];
    let mut cells = CellFields::new_mixed(mixed, modes.order);
    for (name, vec_c) in [("Bx", bx), ("By", by), ("Bz", bz)] {
        cells.push_complex(name, "T", vec_c.iter().map(|v| v.re).collect(), vec_c.iter().map(|v| v.im).collect());
    }
    (fields, cells)
}

// ------------------------------------------------------------------ AX-1: 2D Axisymmetric Dispersive QNM Solver

#[inline]
fn plane_c3_rz(t: &C3) -> C3 {
    const AX: [usize; 3] = [0, 2, 1];
    let mut out = [[c(0.0, 0.0); 3]; 3];
    for (a, &ia) in AX.iter().enumerate() {
        for (b, &ib) in AX.iter().enumerate() {
            out[a][b] = t[ia][ib];
        }
    }
    out
}

#[inline]
fn has_meridian_azimuthal_coupling(t: &C3) -> bool {
    let max_v = t.iter().flatten().fold(0.0_f64, |acc, z| acc.max(z.norm()));
    let tol = 1e-13 * max_v.max(1e-30);
    t[0][2].norm() > tol || t[1][2].norm() > tol || t[2][0].norm() > tol || t[2][1].norm() > tol
}

/// Builds the exact discrete axisymmetric de Rham gradient operator `G_m` mapping scalar Lagrange
/// potentials `\phi` to `(\nabla_{rz} \phi, m \phi)` inside the reduced `(E_rz, \Psi = i r E_\theta)`
/// space (`K_k * G_m = 0` identically to machine precision for both `order = 1` and `order = 2`),
/// together with its adjoint `G_m^H` for saddle-point NEP nullspace elimination (`AX-1`).
#[allow(clippy::too_many_arguments)]
pub fn axisym_gradient_matrix(
    mesh: &Discretisation,
    ctx: &AxiCtx<'_>,
    m: f64,
    red: &Reduction,
    ext_pec_nodes: &BTreeSet<usize>,
    cond_nodes: &BTreeSet<usize>,
    cond_dsu_edges: &[(usize, usize)],
    pec_edges: &BTreeSet<usize>,
    axis_nodes: &BTreeSet<usize>,
    axis_edges: &BTreeSet<usize>,
    r_axis_tol: f64,
) -> Result<(CCsr, CCsr), String> {
    let order = ctx.order;
    let nv = mesh.n_points();
    let ne = mesh.n_edges();
    let n_phi = mesh.n_dofs(order);
    let net = ctx.cd.net;
    let n_tot = net + mesh.n_dofs(order);

    let mut g_coo = CCoo::new(n_tot, n_phi);
    for (e, &(a, b)) in mesh.edges().iter().enumerate() {
        let (lo, hi) = (a.min(b) as usize, a.max(b) as usize);
        g_coo.push(e, hi, c(1.0, 0.0));
        g_coo.push(e, lo, c(-1.0, 0.0));
        if order == 2 {
            g_coo.push(ne + e, nv + e, c(4.0, 0.0));
            g_coo.push(ne + e, lo, c(-2.0, 0.0));
            g_coo.push(ne + e, hi, c(-2.0, 0.0));
        }
    }
    if m.abs() > 0.0 {
        for a in 0..n_phi {
            g_coo.push(net + a, a, c(m, 0.0));
        }
    }

    let mut phi_fixed: BTreeSet<usize> = ext_pec_nodes.clone();
    let mut pec_edge_set: BTreeSet<usize> = pec_edges.clone();
    if m.abs() >= 0.5 {
        phi_fixed.extend(axis_nodes.iter().copied());
        for v in 0..nv {
            if mesh.point(v)[0] <= r_axis_tol {
                phi_fixed.insert(v);
            }
        }
        pec_edge_set.extend(axis_edges.iter().copied());
    }
    for &e in &pec_edge_set {
        let (va, vb) = mesh.edges()[e];
        let (ua, ub) = (va as usize, vb as usize);
        if ext_pec_nodes.contains(&ua) || ext_pec_nodes.contains(&ub) || (m.abs() >= 0.5 && axis_edges.contains(&e)) {
            phi_fixed.insert(ua);
            phi_fixed.insert(ub);
            if order == 2 {
                phi_fixed.insert(nv + e);
            }
        }
    }

    let mut phi_rel: Vec<(usize, usize, C)> = Vec::new();
    if !cond_nodes.is_empty() {
        let mut parent: Vec<usize> = (0..nv).collect();
        let find = |p: &mut [usize], mut i: usize| -> usize {
            while p[i] != i {
                p[i] = p[p[i]];
                i = p[i];
            }
            i
        };
        for &(a, b) in cond_dsu_edges {
            let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
            if ra != rb {
                let (lo, hi) = (ra.min(rb), ra.max(rb));
                parent[hi] = lo;
            }
        }
        let mut comp_grounded = BTreeSet::new();
        for &v in cond_nodes {
            if phi_fixed.contains(&v) {
                comp_grounded.insert(find(&mut parent, v));
            }
        }
        for &v in cond_nodes {
            let root = find(&mut parent, v);
            if comp_grounded.contains(&root) {
                phi_fixed.insert(v);
            } else if v != root {
                phi_rel.push((v, root, c(1.0, 0.0)));
            }
        }
        if order == 2 {
            for &e in pec_edges {
                let (va, vb) = mesh.edges()[e];
                let (ra, rb) = (find(&mut parent, va as usize), find(&mut parent, vb as usize));
                let root = ra.min(rb);
                if comp_grounded.contains(&ra) || comp_grounded.contains(&rb) {
                    phi_fixed.insert(nv + e);
                } else {
                    phi_rel.push((nv + e, root, c(1.0, 0.0)));
                }
            }
        }
    }

    if phi_fixed.is_empty() && nv > 0 && m.abs() < 0.5 {
        let mut comp_dsu: Vec<usize> = (0..nv).collect();
        let find_c = |p: &mut [usize], mut i: usize| -> usize {
            while p[i] != i {
                p[i] = p[p[i]];
                i = p[i];
            }
            i
        };
        for &(a, b) in mesh.edges() {
            let (ra, rb) = (find_c(&mut comp_dsu, a as usize), find_c(&mut comp_dsu, b as usize));
            if ra != rb {
                comp_dsu[ra.max(rb)] = ra.min(rb);
            }
        }
        let mut pinned = BTreeSet::new();
        for v in 0..nv {
            if pinned.insert(find_c(&mut comp_dsu, v)) {
                phi_fixed.insert(v);
            }
        }
    }

    let phi_fixed_vec: Vec<usize> = phi_fixed.into_iter().collect();
    let red_phi = Reduction::build(n_phi, &phi_rel, &phi_fixed_vec);
    let g_full = g_coo.to_csr();
    let g_nodes = femcore::periodic::ccsr_mul(&g_full, &red_phi.prolong());
    let g_red = {
        let (mut indptr, mut indices, mut data) = (vec![0usize], Vec::new(), Vec::new());
        for &r in &red.roots {
            for q in g_nodes.indptr()[r]..g_nodes.indptr()[r + 1] {
                indices.push(g_nodes.indices()[q] as usize);
                data.push(g_nodes.values()[q]);
            }
            indptr.push(indices.len());
        }
        CCsr::from_raw(red.n_reduced(), red_phi.n_reduced(), indptr, indices, data)
    };
    let g_h = femcore::periodic::ccsr_adjoint(&g_red);
    Ok((g_red, g_h))
}

#[allow(clippy::too_many_arguments)]
fn assemble_axisym_cell_subset_red(
    mesh: &Discretisation,
    ctx: &AxiCtx<'_>,
    pmat: &CCsr,
    m: f64,
    which: usize,
    eps_fn: &dyn Fn(usize, [f64; 2]) -> C3,
    mu_inv_fn: &dyn Fn(usize, [f64; 2]) -> C3,
    predicate: &dyn Fn(usize) -> bool,
) -> Result<CCsr, String> {
    let order = ctx.order;
    let nloc_e = if order == 1 { 3 } else { 8 };
    let nl = if order == 1 { 3 } else { 6 };
    let nb = nloc_e + nl;
    let net = ctx.cd.net;
    let n_tot = net + mesh.n_dofs(order);
    let (pts, wts) = fine_rule();
    let tab: Vec<(Vec<f64>, Vec<f64>)> = pts.iter().map(|l| shape(l, order)).collect();
    let mut w = vec![[0.0; 2]; nloc_e];
    let mut curl = vec![0.0; nloc_e];
    let mut gn = vec![[0.0; 2]; nl];
    let mut cb = vec![[c(0.0, 0.0); 3]; nb];
    let mut eb = vec![[c(0.0, 0.0); 3]; nb];
    let mut kl = vec![c(0.0, 0.0); nb * nb];
    let mut ml = vec![c(0.0, 0.0); nb * nb];
    let mut pd = Vec::with_capacity(nl);
    let mut coo = CCoo::new(n_tot, n_tot);

    for ci in 0..mesh.n_cells() {
        if !predicate(ci) {
            continue;
        }
        if which == 0 {
            kl.fill(c(0.0, 0.0));
        } else {
            ml.fill(c(0.0, 0.0));
        }
        let g = tri_g(&ctx.geo, ci);
        let area = ctx.geo.vol[ci];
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
            let ep = eps_fn(ci, rz);
            let mui = mu_inv_fn(ci, rz);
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
        if which == 0 {
            coo.push_block(&dofs, &dofs, &kl);
        } else {
            coo.push_block(&dofs, &dofs, &ml);
        }
    }
    Ok(femcore::periodic::congruence(pmat, &coo.to_csr()))
}

/// Assembled 2D axisymmetric split-term dispersive + rational-PML Maxwell nonlinear eigenproblem (`AX-1`).
pub struct AxiQnmAssembly {
    pub config: DispersiveQnmConfig,
    pub m: f64,
    pub order: usize,
    pub n_tot: usize,
    pub nred: usize,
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
    pub pml_cells: Vec<bool>,
    pub mat_static: AxiMaterial,
    pub eps_wafer_static_re: Vec<material::M3>,
    pub eps_wafer_static_im: Vec<material::M3>,
    pub mur_phys: Vec<f64>,
    pub domain_dispersions: BTreeMap<i32, DomainDispersion>,
    pub is_non_symmetric: bool,
}

/// Assembles Stage 1 of the 2D axisymmetric dispersive QNM solver (`AX-1`).
pub fn assemble_axisym_dispersive_qnm(mesh: &Discretisation, problem: &Problem) -> Result<AxiQnmAssembly, String> {
    if mesh.has_curved() {
        return Err(
            "curved meshes are not supported by simplex axisymmetric QNM; use a straight triangular mesh".into()
        );
    }
    let Study::AxisymmetricModes { f_search, azimuthal_order, n_modes } = problem.study else {
        return Err("assemble_axisym_dispersive_qnm requires Study::AxisymmetricModes".into());
    };
    if f_search <= 0.0 || !f_search.is_finite() {
        return Err("search frequency must be finite and positive".into());
    }
    if !problem.surface_impedance.is_empty() || !problem.sheet_2d.is_empty() {
        return Err(
            "dispersive QNM axisymmetric solver does not yet support surface_impedance or sheet_2d conditions".into()
        );
    }
    let config = problem.dispersive_qnm.clone().unwrap_or_default();
    if !(0.0 < config.radius_frac && config.radius_frac < 0.95) {
        return Err(format!("dispersive QNM radius_frac must lie in (0, 0.95), got {}", config.radius_frac));
    }

    let order = problem.order;
    let m = azimuthal_order as f64;
    let ctx = AxiCtx::new(mesh, order);
    let nc = mesh.n_cells();
    let nv = mesh.n_points();
    let ne = mesh.n_edges();
    let net = ctx.cd.net;
    let n_tot = net + mesh.n_dofs(order);
    let (b_lo, b_hi) = mesh.bbox();
    let r_axis_tol = 1e-9 * (b_hi[0] - b_lo[0]).max(b_hi[1] - b_lo[1]).max(1e-30);

    let f0 = f_search;
    let omega_0 = 2.0 * PI * f0;
    let region = Ellipse::circle(c(omega_0, 0.0), config.radius_frac * omega_0);

    let pml_table = EmPmlTable::from_simplex_axisym(mesh, &problem.materials, f0, true, false);
    let pml_cells = pml_table.pml_cells_mask();

    let tens = problem.cell_complex_permittivity(mesh)?;
    let mur_phys = problem.materials.cell_values(mesh, "mu_r", Some(1.0))?;
    let mut eps_wafer_static_re = Vec::with_capacity(nc);
    let mut eps_wafer_static_im = Vec::with_capacity(nc);
    let mut eps_c3 = Vec::with_capacity(nc);
    let mut eps = Vec::with_capacity(nc);
    let mut mu = Vec::with_capacity(nc);
    let mut mu_inv_c3 = Vec::with_capacity(nc);
    let mut is_non_symmetric = false;
    for ci in 0..nc {
        eps_wafer_static_re.push(tens[ci].0);
        eps_wafer_static_im.push(tens[ci].1);
        let ec = complex_eps_c3(&plane_tensor(&tens[ci].0, 2), &plane_tensor(&tens[ci].1, 2));
        let mi = iso_mu_inv_c3(mur_phys[ci]);
        if has_meridian_azimuthal_coupling(&ec) {
            is_non_symmetric = true;
        }
        eps.push([ec[0][0], ec[1][1], ec[2][2]]);
        mu.push([c(mur_phys[ci], 0.0); 3]);
        eps_c3.push(ec);
        mu_inv_c3.push(mi);
    }
    if is_c3_slice_non_symmetric(&eps_c3, &mu_inv_c3) {
        is_non_symmetric = true;
    }
    for (&dom, disp) in &problem.domain_dispersions {
        if (0..nc).any(|ci| mesh.cell_labels[ci] == dom) {
            let tc = plane_c3_rz(&disp.eval_tensor(c(omega_0, 0.0)));
            if has_meridian_azimuthal_coupling(&tc) || crate::mixed_ops::is_c3_non_symmetric(&tc) {
                is_non_symmetric = true;
            }
        }
    }
    let mat_static = AxiMaterial {
        eps,
        mu,
        eps_c3: eps_c3.clone(),
        mu_inv_c3: mu_inv_c3.clone(),
        pml: pml_table.has_any().then_some(pml_table.clone()),
    };

    let exterior = mesh.exterior_facets();
    let mut ext_pec_nodes = BTreeSet::new();
    let mut cond_nodes = BTreeSet::new();
    let mut cond_dsu_edges = Vec::new();
    let mut pec_edges = BTreeSet::new();
    let mut axis_edges = BTreeSet::new();
    let mut axis_nodes = BTreeSet::new();
    let mut fixed_set = BTreeSet::new();

    for f in 0..mesh.n_facets() {
        let l = mesh.facet_labels[f];
        let fv = mesh.facet(f);
        let e = mesh.edge_index(fv[0], fv[1]);
        let (ua, ub) = (fv[0] as usize, fv[1] as usize);
        let on_axis =
            exterior[f] && !problem.pec.contains(&l) && fv.iter().all(|&v| mesh.point(v as usize)[0] <= r_axis_tol);
        if on_axis {
            axis_edges.insert(e);
            axis_nodes.insert(ua);
            axis_nodes.insert(ub);
            fixed_set.insert(net + ua);
            fixed_set.insert(net + ub);
            if order == 2 {
                fixed_set.insert(net + nv + e);
            }
            if m.abs() >= 0.5 {
                fixed_set.insert(e);
                if order == 2 {
                    fixed_set.insert(ne + e);
                }
            }
            continue;
        }
        let is_ext_pec = exterior[f] && !problem.pmc.contains(&l);
        let is_int_pec = !exterior[f] && problem.pec.contains(&l);
        if is_ext_pec || (exterior[f] && problem.pec.contains(&l)) {
            fixed_set.insert(e);
            fixed_set.insert(net + ua);
            fixed_set.insert(net + ub);
            if order == 2 {
                fixed_set.insert(ne + e);
                fixed_set.insert(net + nv + e);
            }
            ext_pec_nodes.insert(ua);
            ext_pec_nodes.insert(ub);
            pec_edges.insert(e);
        } else if is_int_pec {
            fixed_set.insert(e);
            fixed_set.insert(net + ua);
            fixed_set.insert(net + ub);
            if order == 2 {
                fixed_set.insert(ne + e);
                fixed_set.insert(net + nv + e);
            }
            cond_nodes.insert(ua);
            cond_nodes.insert(ub);
            cond_dsu_edges.push((ua, ub));
            pec_edges.insert(e);
        }
    }
    for v in 0..nv {
        if mesh.point(v)[0] <= r_axis_tol {
            fixed_set.insert(net + v);
        }
    }
    let fixed: Vec<usize> = fixed_set.into_iter().collect();
    let red = Reduction::build(n_tot, &[], &fixed);
    let nred = red.n_reduced();
    let pmat = red.prolong();
    if n_modes < 1 || n_modes + 1 >= nred {
        return Err("number of modes must be between 1 and the number of free dofs".into());
    }

    let (g_red, g_h) = axisym_gradient_matrix(
        mesh,
        &ctx,
        m,
        &red,
        &ext_pec_nodes,
        &cond_nodes,
        &cond_dsu_edges,
        &pec_edges,
        &axis_nodes,
        &axis_edges,
        r_axis_tol,
    )?;

    let zero_c3 = [[c(0.0, 0.0); 3]; 3];
    let eye_c3 = [
        [c(1.0, 0.0), c(0.0, 0.0), c(0.0, 0.0)],
        [c(0.0, 0.0), c(1.0, 0.0), c(0.0, 0.0)],
        [c(0.0, 0.0), c(0.0, 0.0), c(1.0, 0.0)],
    ];

    let mut phys_terms: Vec<NepTerm> = Vec::new();
    let mut deriv_terms: Vec<NepDerivTerm> = Vec::new();
    let mut k_terms: Vec<NepTerm> = Vec::new();
    let mut m_terms: Vec<SaddleMassTerm> = Vec::new();
    let mut singularities: Vec<C> = Vec::new();
    let inv_c02 = 1.0 / (C0 * C0);

    // 1. Non-PML physical curl-curl matrix K_phys (frequency-independent)
    if pml_cells.iter().any(|&p| !p) {
        let k_phys_red =
            assemble_axisym_cell_subset_red(mesh, &ctx, &pmat, m, 0, &|_, _| zero_c3, &|ci, _| mu_inv_c3[ci], &|ci| {
                !pml_cells[ci]
            })?;
        if k_phys_red.nnz() > 0 {
            phys_terms.push(NepTerm { matrix: k_phys_red.clone(), f: Box::new(|_| c(1.0, 0.0)) });
            deriv_terms.push(NepDerivTerm { matrix: k_phys_red.clone(), df: Box::new(|_| c(0.0, 0.0)) });
            k_terms.push(NepTerm { matrix: k_phys_red, f: Box::new(|_| c(1.0, 0.0)) });
        }
    }

    // 2. Non-PML static mass matrix M_static
    let disp_map = &problem.domain_dispersions;
    if (0..nc).any(|ci| !pml_cells[ci] && !disp_map.contains_key(&mesh.cell_labels[ci])) {
        let m_stat_red =
            assemble_axisym_cell_subset_red(mesh, &ctx, &pmat, m, 1, &|ci, _| eps_c3[ci], &|_, _| zero_c3, &|ci| {
                !pml_cells[ci] && !disp_map.contains_key(&mesh.cell_labels[ci])
            })?;
        if m_stat_red.nnz() > 0 {
            phys_terms.push(NepTerm { matrix: m_stat_red.clone(), f: Box::new(move |w| -(w * w).scale(inv_c02)) });
            deriv_terms
                .push(NepDerivTerm { matrix: m_stat_red.clone(), df: Box::new(move |w| -w.scale(2.0 * inv_c02)) });
            m_terms.push(SaddleMassTerm {
                matrix: m_stat_red,
                f_mass: Box::new(move |w| -(w * w).scale(inv_c02)),
                f_div: Box::new(|_| c(1.0, 0.0)),
            });
        }
    }

    // 3. Per-domain dispersive non-PML mass terms
    for (&dom, disp) in disp_map {
        if !(0..nc).any(|ci| !pml_cells[ci] && mesh.cell_labels[ci] == dom) {
            continue;
        }
        singularities.extend(disp.poles());
        match disp {
            DomainDispersion::AnisotropicAxes { axes, euler_deg } => {
                let rot = material::rotation(*euler_deg);
                for (axis_idx, ax_disp) in axes.iter().enumerate() {
                    let v_w = [rot[0][axis_idx], rot[1][axis_idx], rot[2][axis_idx]];
                    let v_rz = [v_w[0], v_w[2], v_w[1]];
                    let mut proj = zero_c3;
                    for (a, &va) in v_rz.iter().enumerate() {
                        for (b, &vb) in v_rz.iter().enumerate() {
                            proj[a][b] = c(va * vb, 0.0);
                        }
                    }
                    let m_ax = assemble_axisym_cell_subset_red(
                        mesh,
                        &ctx,
                        &pmat,
                        m,
                        1,
                        &|_, _| proj,
                        &|_, _| zero_c3,
                        &|ci| !pml_cells[ci] && mesh.cell_labels[ci] == dom,
                    )?;
                    if m_ax.nnz() > 0 {
                        let d_ev = (*ax_disp).clone();
                        let d_der = (*ax_disp).clone();
                        let d_m = (*ax_disp).clone();
                        let d_div = (*ax_disp).clone();
                        phys_terms.push(NepTerm {
                            matrix: m_ax.clone(),
                            f: Box::new(move |w| -(w * w).scale(inv_c02) * d_ev.eval_scalar(w)),
                        });
                        deriv_terms.push(NepDerivTerm {
                            matrix: m_ax.clone(),
                            df: Box::new(move |w| {
                                -((w.scale(2.0) * d_der.eval_scalar(w) + w * w * d_der.deriv_scalar(w)).scale(inv_c02))
                            }),
                        });
                        m_terms.push(SaddleMassTerm {
                            matrix: m_ax,
                            f_mass: Box::new(move |w| -(w * w).scale(inv_c02) * d_m.eval_scalar(w)),
                            f_div: Box::new(move |w| d_div.eval_scalar(w)),
                        });
                    }
                }
            }
            scalar_disp => {
                let m_dom =
                    assemble_axisym_cell_subset_red(mesh, &ctx, &pmat, m, 1, &|_, _| eye_c3, &|_, _| zero_c3, &|ci| {
                        !pml_cells[ci] && mesh.cell_labels[ci] == dom
                    })?;
                if m_dom.nnz() > 0 {
                    let d_ev = scalar_disp.clone();
                    let d_der = scalar_disp.clone();
                    let d_m = scalar_disp.clone();
                    let d_div = scalar_disp.clone();
                    phys_terms.push(NepTerm {
                        matrix: m_dom.clone(),
                        f: Box::new(move |w| -(w * w).scale(inv_c02) * d_ev.eval_scalar(w)),
                    });
                    deriv_terms.push(NepDerivTerm {
                        matrix: m_dom.clone(),
                        df: Box::new(move |w| {
                            -((w.scale(2.0) * d_der.eval_scalar(w) + w * w * d_der.deriv_scalar(w)).scale(inv_c02))
                        }),
                    });
                    m_terms.push(SaddleMassTerm {
                        matrix: m_dom,
                        f_mass: Box::new(move |w| -(w * w).scale(inv_c02) * d_m.eval_scalar(w)),
                        f_div: Box::new(move |w| d_div.eval_scalar(w)),
                    });
                }
            }
        }
    }

    // 4. Axisymmetric PML domains via rational/curvilinear circle-DFT or fixed stretch
    if pml_table.has_any() {
        let pml_map = pml_table.resolved_domains();
        let eval_pml_cell = |ci: usize, rz: [f64; 2], omega_p: C, freq_scale: C| -> (C3, C3) {
            let dom = mesh.cell_labels[ci];
            let ep0 = if let Some(d) = disp_map.get(&dom) { plane_c3_rz(&d.eval_tensor(omega_p)) } else { eps_c3[ci] };
            let mui0 = mu_inv_c3[ci];
            if let Some(rp) = pml_map.get(&dom) {
                let jac =
                    pml_jacobian_scaled(&rp.spec, Some(rp.fallback_bounds), [rz[0], 0.0, rz[1]], 2, true, freq_scale);
                pullback_maxwell(ep0, mui0, &jac)
            } else {
                (ep0, mui0)
            }
        };
        if !config.rational_pml {
            let w0 = c(omega_0, 0.0);
            let k_pml_red = assemble_axisym_cell_subset_red(
                mesh,
                &ctx,
                &pmat,
                m,
                0,
                &|_, _| zero_c3,
                &|ci, rz| eval_pml_cell(ci, rz, w0, c(1.0, 0.0)).1,
                &|ci| pml_cells[ci],
            )?;
            let m_pml_red = assemble_axisym_cell_subset_red(
                mesh,
                &ctx,
                &pmat,
                m,
                1,
                &|ci, rz| eval_pml_cell(ci, rz, w0, c(1.0, 0.0)).0,
                &|_, _| zero_c3,
                &|ci| pml_cells[ci],
            )?;
            if k_pml_red.nnz() > 0 {
                phys_terms.push(NepTerm { matrix: k_pml_red.clone(), f: Box::new(|_| c(1.0, 0.0)) });
                deriv_terms.push(NepDerivTerm { matrix: k_pml_red.clone(), df: Box::new(|_| c(0.0, 0.0)) });
                k_terms.push(NepTerm { matrix: k_pml_red, f: Box::new(|_| c(1.0, 0.0)) });
            }
            if m_pml_red.nnz() > 0 {
                phys_terms.push(NepTerm { matrix: m_pml_red.clone(), f: Box::new(move |w| -(w * w).scale(inv_c02)) });
                deriv_terms
                    .push(NepDerivTerm { matrix: m_pml_red.clone(), df: Box::new(move |w| -w.scale(2.0 * inv_c02)) });
                m_terms.push(SaddleMassTerm {
                    matrix: m_pml_red,
                    f_mass: Box::new(move |w| -(w * w).scale(inv_c02)),
                    f_div: Box::new(|_| c(1.0, 0.0)),
                });
            }
        } else {
            let r_disk = config.radius_frac * omega_0;
            let tol_taylor = (config.nleigs_tol * 0.1).clamp(1e-13, 1e-8);
            let n_req = (tol_taylor.ln() / config.radius_frac.clamp(0.05, 0.94).ln()).ceil() as usize + 2;
            let n_nodes: usize = n_req.clamp(12, 24);
            collect_pml_rational_singularities(&pml_table, disp_map, omega_0, &mut singularities);

            let mut xi_nodes = Vec::with_capacity(n_nodes);
            let mut k_samples = Vec::with_capacity(n_nodes);
            let mut m_samples = Vec::with_capacity(n_nodes);
            for p_idx in 0..n_nodes {
                let th = 2.0 * PI * (p_idx as f64) / (n_nodes as f64);
                let xi = c(th.cos(), th.sin());
                let omega_p = c(omega_0, 0.0) + xi.scale(r_disk);
                let freq_scale = c(omega_0, 0.0) / omega_p;
                let kp = assemble_axisym_cell_subset_red(
                    mesh,
                    &ctx,
                    &pmat,
                    m,
                    0,
                    &|_, _| zero_c3,
                    &|ci, rz| eval_pml_cell(ci, rz, omega_p, freq_scale).1,
                    &|ci| pml_cells[ci],
                )?;
                let mp = assemble_axisym_cell_subset_red(
                    mesh,
                    &ctx,
                    &pmat,
                    m,
                    1,
                    &|ci, rz| eval_pml_cell(ci, rz, omega_p, freq_scale).0,
                    &|_, _| zero_c3,
                    &|ci| pml_cells[ci],
                )?;
                xi_nodes.push(xi);
                k_samples.push(kp);
                m_samples.push(mp);
            }
            append_circle_dft_terms(
                &xi_nodes,
                &k_samples,
                &m_samples,
                omega_0,
                r_disk,
                tol_taylor,
                &mut phys_terms,
                &mut deriv_terms,
                &mut k_terms,
                &mut m_terms,
            );
        }
    }

    let filtered_sings = filter_and_dedup_singularities(singularities, &region, omega_0);
    let phys_nep = NonlinearEigenProblem::new(phys_terms).map_err(|e| e.to_string())?;
    let m_spd_red =
        assemble_axisym_cell_subset_red(mesh, &ctx, &pmat, m, 1, &|_, _| eye_c3, &|_, _| zero_c3, &|_| true)?;
    let scale_k0_sq = (omega_0 / C0).powi(2);
    let saddle_nep = curl_curl_saddle_point_nep(k_terms, m_terms, &g_red, &g_h, &m_spd_red, scale_k0_sq)
        .map_err(|e| e.to_string())?;

    Ok(AxiQnmAssembly {
        config,
        m,
        order,
        n_tot,
        nred,
        red,
        g_red,
        g_h,
        m_spd_red,
        phys_nep,
        deriv_terms,
        saddle_nep,
        singularities: filtered_sings,
        region,
        omega_0,
        f0,
        n_modes,
        pml_cells,
        mat_static,
        eps_wafer_static_re,
        eps_wafer_static_im,
        mur_phys,
        domain_dispersions: problem.domain_dispersions.clone(),
        is_non_symmetric,
    })
}

fn eval_axisym_probe_wafer(
    mesh: &Discretisation,
    asm: &AxiQnmAssembly,
    x_full: &[C],
    omega: C,
    probe: Option<[f64; 3]>,
) -> Result<(usize, [f64; 3], [C; 3]), String> {
    let ctx = AxiCtx::new(mesh, asm.order);
    let to_wafer_e = |e_rz_th: [C; 3]| -> [C; 3] { [e_rz_th[0], e_rz_th[2], e_rz_th[1]] };
    if let Some(pt) = probe {
        let r_q = (pt[0] * pt[0] + pt[1] * pt[1]).sqrt();
        let z_q = pt[2];
        for ci in 0..mesh.n_cells() {
            let vs = mesh.cell(ci);
            let p0 = mesh.point(vs[0] as usize);
            let p1 = mesh.point(vs[1] as usize);
            let p2 = mesh.point(vs[2] as usize);
            let area2 = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0]);
            if area2.abs() <= 1e-30 {
                continue;
            }
            let l0 = ((p1[0] - r_q) * (p2[1] - z_q) - (p2[0] - r_q) * (p1[1] - z_q)) / area2;
            let l1 = ((p2[0] - r_q) * (p0[1] - z_q) - (p0[0] - r_q) * (p2[1] - z_q)) / area2;
            let l2 = 1.0 - l0 - l1;
            if l0 >= -1e-7 && l1 >= -1e-7 && l2 >= -1e-7 {
                let l = [l0.clamp(0.0, 1.0), l1.clamp(0.0, 1.0), l2.clamp(0.0, 1.0)];
                let sum = (l[0] + l[1] + l[2]).max(1e-30);
                let ln = [l[0] / sum, l[1] / sum, l[2] / sum];
                let fl = ctx.fields_at_omega(x_full, asm.m, omega, &asm.mat_static, ci, &ln);
                return Ok((ci, [r_q, 0.0, z_q], to_wafer_e(fl.e)));
            }
        }
        return Err(format!("QNM axisymmetric probe point {pt:?} (r={r_q:.4e}, z={z_q:.4e}) lies outside the mesh"));
    }

    let (pts, _) = fine_rule();
    let scan = |prefer_dielectric: bool| -> Option<(usize, [f64; 3], [C; 3])> {
        let mut best_mag2 = -1.0_f64;
        let mut best: Option<(usize, [f64; 3], [C; 3])> = None;
        for ci in 0..mesh.n_cells() {
            if asm.pml_cells[ci] {
                continue;
            }
            if prefer_dielectric {
                let dom = mesh.cell_labels[ci];
                let eps_r_re = if let Some(d) = asm.domain_dispersions.get(&dom) {
                    d.eval_scalar(omega).re
                } else {
                    asm.eps_wafer_static_re[ci][2][2]
                };
                if eps_r_re <= 0.0 {
                    continue;
                }
            }
            for &l_arr in [[1.0 / 3.0; 3]].iter().chain(pts.iter()) {
                let rz = ctx.radius_and_z(ci, &l_arr);
                let fl = ctx.fields_at_omega(x_full, asm.m, omega, &asm.mat_static, ci, &l_arr);
                let ew = to_wafer_e(fl.e);
                let m2 = ew[0].norm_sqr() + ew[1].norm_sqr() + ew[2].norm_sqr();
                if m2 > best_mag2 && m2.is_finite() {
                    best_mag2 = m2;
                    best = Some((ci, [rz[0], 0.0, rz[1]], ew));
                }
            }
        }
        best
    };
    scan(true)
        .or_else(|| scan(false))
        .ok_or_else(|| "QNM mesh contains no physical non-PML cells for probe evaluation".to_string())
}

/// Solves Stage 2 of the 2D axisymmetric dispersive QNM pipeline via TOAR-NLEIGS (`AX-1`).
pub fn solve_axisym_dispersive_qnm_modes(
    mesh: &Discretisation,
    asm: &AxiQnmAssembly,
) -> Result<DispersiveQnmSolve, String> {
    let nev = (asm.n_modes + asm.config.nev_extra).min(asm.saddle_nep.dim().saturating_sub(1)).max(1);
    let mut nopts = NleigsOptions::new(asm.region, nev);
    nopts.singularities = asm.singularities.clone();
    nopts.tol = asm.config.nleigs_tol;
    nopts.interpolation_tol = asm.config.nleigs_tol;
    nopts.polish = asm.config.polish;
    nopts.min_abs_lambda = Some(1e-3 * asm.omega_0);

    let res = nleigs(&asm.saddle_nep, &nopts).map_err(|e| format!("axisymmetric TOAR-NLEIGS failed: {e}"))?;
    let mut tmp = vec![c(0.0, 0.0); asm.nred];
    let mut tp_x = vec![c(0.0, 0.0); asm.nred];

    let mut pairs: Vec<(QnmModeMetrics, Vec<C>)> = Vec::new();
    for (&omega_m, v_full) in res.values.iter().zip(&res.vectors) {
        if omega_m.re <= 0.0 {
            continue;
        }
        let mut x_red = v_full[..asm.nred].to_vec();
        let nx = norm2(&x_red);
        if nx == 0.0 || !nx.is_finite() {
            continue;
        }
        for v in &mut x_red {
            *v = v.scale(1.0 / nx);
        }
        let phys_res = asm.phys_nep.relative_residual(omega_m, &x_red);
        if phys_res > 1e-6 {
            continue;
        }

        let y_red = if !asm.is_non_symmetric {
            x_red.clone()
        } else {
            left_eigenvector_transpose_nep(&asm.phys_nep, omega_m, &x_red)
        };
        tp_x.fill(c(0.0, 0.0));
        for dt in &asm.deriv_terms {
            dt.matrix.spmv(&x_red, &mut tmp);
            let f_d = (dt.df)(omega_m);
            for (dst, &tv) in tp_x.iter_mut().zip(&tmp) {
                *dst += f_d * tv;
            }
        }
        // Volume integration in `(r, z)` includes `2 * pi` revolution weight relative to unweighted matrix blocks.
        let y_tp_x = dotu(&y_red, &tp_x);
        let norm_sauvan = (-y_tp_x / (omega_m * MU0)).scale(2.0 * PI);

        let x_full = asm.red.expand(&x_red);
        let (ci_probe, probe_point, e_x_wafer) =
            eval_axisym_probe_wafer(mesh, asm, &x_full, omega_m, asm.config.probe)?;
        let e_y_raw = if !asm.is_non_symmetric {
            e_x_wafer
        } else {
            let y_full = asm.red.expand(&y_red);
            eval_axisym_probe_wafer(mesh, asm, &y_full, omega_m, Some(probe_point))?.2
        };
        // Unconjugated test basis `eb[n_edge + a].conj()` reverses the azimuthal `theta` (wafer `y`) sign!
        let e_y_wafer = [e_y_raw[0], -e_y_raw[1], e_y_raw[2]];

        let dipole = resolve_qnm_dipole(asm.config.dipole, &e_x_wafer)?;
        let e_x_u = e_x_wafer[0] * dipole[0] + e_x_wafer[1] * dipole[1] + e_x_wafer[2] * dipole[2];
        let e_y_u = e_y_wafer[0] * dipole[0] + e_y_wafer[1] * dipole[1] + e_y_wafer[2] * dipole[2];

        let dom_probe = mesh.cell_labels[ci_probe];
        let eps_r_tensor = if let Some(disp) = asm.domain_dispersions.get(&dom_probe) {
            disp.eval_tensor(omega_m)
        } else {
            complex_eps_c3(&asm.eps_wafer_static_re[ci_probe], &asm.eps_wafer_static_im[ci_probe])
        };
        let eps_r_uu = c3_dot_rr(&eps_r_tensor, dipole, dipole);

        let f_hz = omega_m.scale(1.0 / (2.0 * PI));
        let amplifying = f_hz.im < -1e-10 * f_hz.re.abs().max(1.0);
        let q_signed =
            if f_hz.im.abs() <= 1e-14 * f_hz.re.abs().max(1.0) { f64::INFINITY } else { f_hz.re / (2.0 * f_hz.im) };

        let denom = (e_y_u * e_x_u) * eps_r_uu * (2.0 * EPS0);
        let (v_eff, purcell_fp) = if denom.norm() <= 1e-300 || !denom.is_finite() {
            (c(f64::INFINITY, 0.0), 0.0)
        } else {
            let v_eff = norm_sauvan / denom;
            let lam0 = C0 / f_hz.re.abs().max(1e-30);
            let n_b = eps_r_uu.sqrt().re.abs().max(1e-12);
            let fp = if q_signed.is_finite() {
                (3.0 / (4.0 * PI * PI)) * (lam0 / n_b).powi(3) * (c(q_signed, 0.0) / v_eff).re
            } else {
                0.0
            };
            (v_eff, fp)
        };

        pairs.push((
            QnmModeMetrics {
                freq_hz: f_hz,
                omega: omega_m,
                q_signed,
                amplifying,
                norm_sauvan,
                v_eff,
                purcell_fp,
                probe_point,
                dipole,
                nonlinear_residual: phys_res,
            },
            x_red,
        ));
    }

    pairs.sort_by(|a, b| {
        (a.0.freq_hz.re - asm.f0)
            .abs()
            .total_cmp(&(b.0.freq_hz.re - asm.f0).abs())
            .then_with(|| a.0.freq_hz.re.total_cmp(&b.0.freq_hz.re))
            .then_with(|| a.0.freq_hz.im.total_cmp(&b.0.freq_hz.im))
    });
    pairs.truncate(asm.n_modes);

    let (modes, vectors): (Vec<_>, Vec<_>) = pairs.into_iter().unzip();
    Ok(DispersiveQnmSolve {
        modes,
        vectors,
        degree: res.degree,
        interpolation_error: res.interpolation_error,
        basis_rank: res.basis_rank,
        matvecs: res.matvecs,
        restarts: res.restarts,
    })
}

/// Solves a 2D axisymmetric split-term dispersive Drude/Lorentz/Sellmeier + rational-PML
/// quasinormal mode problem end-to-end (`AX-1`), returning `E`/`H` fields, complex `V_eff`,
/// signed `Q`, Purcell `F_P`, polarization fractions, and domain energy shares.
pub fn solve_axisym_dispersive_qnm(mesh: &Discretisation, problem: &Problem) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    let asm = assemble_axisym_dispersive_qnm(mesh, problem)?;
    let solved = solve_axisym_dispersive_qnm_modes(mesh, &asm)?;
    let n_out = solved.modes.len();

    let mut modes_eval = AxiModes {
        m: asm.m,
        freqs: solved.modes.iter().map(|m| m.freq_hz.re).collect(),
        freqs_c: solved.modes.iter().map(|m| m.freq_hz).collect(),
        vectors: solved.vectors.iter().map(|xr| asm.red.expand(xr)).collect(),
        residuals: solved.modes.iter().map(|m| m.nonlinear_residual).collect(),
        restarts: solved.restarts,
        matvecs: solved.matvecs,
        order: asm.order,
        converged: !solved.modes.is_empty(),
        nearest_candidate_hz: None,
        raw_converged: n_out,
        nullspace_filtered: 0,
        search_min_hz: (asm.f0 * (1.0 - asm.config.radius_frac)).max(0.0),
        search_max_hz: asm.f0 * (1.0 + asm.config.radius_frac),
    };

    let mut solutions = Vec::with_capacity(n_out);
    let mut scalars = Vec::new();
    let mut mode_scalars = Vec::new();
    let res_list: Vec<f64> = solved.modes.iter().map(|m| m.nonlinear_residual).collect();

    for (j, mode) in solved.modes.iter().enumerate() {
        let mut mat_mode = asm.mat_static.clone();
        if !asm.domain_dispersions.is_empty() {
            for ci in 0..mesh.n_cells() {
                if let Some(d) = asm.domain_dispersions.get(&mesh.cell_labels[ci]) {
                    let ec = plane_c3_rz(&d.eval_tensor(mode.omega));
                    mat_mode.eps_c3[ci] = ec;
                    mat_mode.eps[ci] = [ec[0][0], ec[1][1], ec[2][2]];
                }
            }
        }
        let (fields, cells) = axisym_fields_cells_opt(
            mesh,
            &mat_mode,
            modes_eval.vectors[j].as_slice(),
            asm.m,
            asm.order,
            mode.omega,
            false,
        );
        let f = mode.freq_hz;
        let label = if mode.q_signed.is_finite() {
            format!("mode {}: {:.6e} {:+.3e}i Hz (Q = {:.3e})", j + 1, f.re, f.im, mode.q_signed)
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

        record_qnm_mode_scalars(mode, j, &mut scalars, &mut mode_scalars);
        let summary = axisym_mode_summary_and_vg(mesh, &mat_mode, &modes_eval, j);
        push_axisym_summary_scalars(j + 1, &summary, &mut scalars, &mut mode_scalars);
        let shares = axisym_domain_energy_shares(mesh, &mat_mode, &modes_eval, j);
        push_axisym_domain_share_scalars(j + 1, &shares, &mut scalars, &mut mode_scalars);
    }
    modes_eval.converged = !solutions.is_empty();
    if solutions.is_empty() && !problem.axisym_allow_empty {
        return Err(format!(
            "no dispersive axisymmetric QNM converged inside [{:.4e}, {:.4e}] Hz around f_search = {:.6e} Hz",
            modes_eval.search_min_hz, modes_eval.search_max_hz, asm.f0
        ));
    }
    scalars.push(("azimuthal_order".into(), Scalar::Num(asm.m.round())));
    scalars.push(("toar_degree".into(), Scalar::Num(solved.degree as f64)));
    scalars.push(("toar_basis_rank".into(), Scalar::Num(solved.basis_rank as f64)));
    push_axisym_scan_telemetry(&modes_eval, &mut scalars);

    let mut diag = crate::diag::EmsDiag::new("toar_nleigs");
    diag.record_mode_residuals("toar_nleigs", res_list, !solutions.is_empty(), Some(solved.restarts));
    let mut log = vec![format!(
        "Axisymmetric dispersive QNM TOAR-NLEIGS: m={}, order {}, {} dofs ({} free), center {:.4e} Hz, degree {}, rank {}, matvecs {}",
        asm.m.round(), asm.order, asm.n_tot, asm.nred, asm.f0, solved.degree, solved.basis_rank, solved.matvecs
    )];
    push_axisym_mode_warnings(&mut diag, &mut log, &modes_eval, asm.f0, asm.n_modes);
    let (diagnostics, error_budget) = diag.finish();

    Ok(SolveResult {
        physics: "ems".into(),
        study: "axisymmetric_modes".into(),
        order: asm.order as u8,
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
