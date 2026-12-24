// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Kinetic-inductance surface-impedance boundary conditions (`surface_impedance`, KICQ IBC), explicit interior/exterior
//! `pec` sheets, rank-1 and distributed-sheet lumped Josephson junction (`lumped_jj`) operators, single-facet deduplication,
//! and symmetric Ruiz diagonal equilibration for 3D `cavity` and 2D `modes` / `axisymmetric_modes`.

use crate::cavity::{basis3_keyed, safe_curved_jacobian, Ned3, CURVED_QUAD_DEGREE};
use crate::modes::C0;
use crate::problem::{symmetry_facet_flags_mixed, LumpedJjBc, OpenBc, Sheet2dBc, SurfaceImpedanceBc, Symmetry};
use femcore::edge::{cell_data, edge_basis, tri_g};
use femcore::edge_mixed::{eval_cell_basis_2d, eval_cell_basis_3d, nedelec_nloc, NedEvalScratch, NedMixed};
use femcore::fem::{facet_rule, geometry, quad_rule, shape, CurvedTet};
use femcore::fem_mixed::{
    cell_corner_ref_coords, eval_facet_jacobian, facet_lagrange_shape, facet_rule_mixed, lagrange_shape_into,
    IsoparametricCell, LagrangeSpace, MixedLagrangeDofMap,
};
use femcore::linalg::csr::{c, CCoo, CCsr, Coo, RCsr, C};
use femcore::mesh::cells::CellType;
use femcore::mesh::mixed::{FacetType, MixedDiscretisation, PRISM_TRI_FACES, QUAD_EDGES, TET_TRI_FACES, TRI_EDGES};
use femcore::props::CellRef;
use nyx_physics::Discretisation;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::f64::consts::PI;

/// Vacuum magnetic permeability `mu_0` in H/m.
pub const MU0: f64 = 4.0 * PI * 1e-7;
/// Vacuum electric permittivity `eps_0 = 1 / (mu_0 c_0^2)` in F/m, consistent with `MU0` and `C0` to machine precision.
pub const EPS0: f64 = 1.0 / (MU0 * C0 * C0);
/// Vacuum wave impedance `eta_0 = mu_0 c_0` in Ohm.
pub const ETA0: f64 = MU0 * C0;
/// Superconducting magnetic flux quantum `Phi_0 = h / (2e)` in Wb.
pub const PHI0: f64 = 2.067_833_848_461_929_5e-15;
/// Planck constant `h` in J*s.
pub const PLANCK_H: f64 = 6.626_070_15e-34;

const FACES: [[usize; 3]; 4] = [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]];

/// Conversion scale `(Phi_0 / (2 pi))^2 / h` relating `L_J` (H) and `E_J / h` (Hz): `L_J * E_J_Hz = jj_flux_scale()`.
#[inline]
pub fn jj_flux_scale() -> f64 {
    let phi0_2pi = PHI0 / (2.0 * PI);
    (phi0_2pi * phi0_2pi) / PLANCK_H
}

/// Resolves `(L_j, E_j_Hz)` when one is given and the other is `<= 0.0`.
#[inline]
pub fn resolve_jj_l_and_ej(l_j: f64, e_j_hz: f64) -> (f64, f64) {
    let scale = jj_flux_scale();
    if l_j <= 0.0 && e_j_hz > 0.0 {
        (scale / e_j_hz, e_j_hz)
    } else if l_j > 0.0 && e_j_hz <= 0.0 {
        (l_j, scale / l_j)
    } else {
        (l_j, e_j_hz)
    }
}

/// Total inverse linear inductance `1 / L_tot = 1 / L_J + 1 / L_p` (1/H) of a lumped JJ port.
#[inline]
pub fn jj_inv_l_tot(l_j: f64, e_l_hz: f64) -> f64 {
    let inv_lj = if l_j > 0.0 { 1.0 / l_j } else { 0.0 };
    let inv_lp = if e_l_hz > 0.0 { e_l_hz / jj_flux_scale() } else { 0.0 };
    inv_lj + inv_lp
}

/// Series-to-parallel conversion of `Z_s(omega_ref) = R_s + i omega_ref L_k_sq`:
/// returns `(1 / L_eff, G_eff)` where `L_eff = L_k_sq + R_s^2 / (omega_ref^2 L_k_sq)` and
/// `G_eff = R_s / (R_s^2 + omega_ref^2 L_k_sq^2)`.
#[inline]
pub fn ibc_parallel_params(r_s: f64, l_k_sq: f64, omega_ref: f64) -> (f64, f64) {
    if l_k_sq > 0.0 {
        let wl = omega_ref * l_k_sq;
        let denom = r_s * r_s + wl * wl;
        let inv_l_eff = if denom > 0.0 { (omega_ref * wl) / denom } else { 1.0 / l_k_sq };
        let g_eff = if denom > 0.0 { r_s / denom } else { 0.0 };
        (inv_l_eff, g_eff)
    } else if r_s > 0.0 {
        (0.0, 1.0 / r_s)
    } else {
        (0.0, 0.0)
    }
}

#[inline]
pub fn sorted3(a: u32, b: u32, c: u32) -> [u32; 3] {
    let mut t = [a, b, c];
    t.sort_unstable();
    t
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
fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}

#[inline]
fn pt3(mesh: &Discretisation, v: u32) -> [f64; 3] {
    let p = mesh.point(v as usize);
    [p[0], p[1], p[2]]
}

/// Assembled operators and geometric metadata for one `lumped_jj` terminal port.
#[derive(Clone, Debug)]
pub struct AssembledJjPort {
    pub bc: LumpedJjBc,
    pub d_hat: [f64; 3],
    pub w_hat: [f64; 3],
    pub n_hat: [f64; 3],
    pub length_m: f64,
    pub width_m: f64,
    pub u_min: f64,
    pub u_max: f64,
    pub inv_l_tot: f64,
    pub triangles: Vec<[u32; 3]>,
    /// Terminal voltage functional `b_j` on all full Nedelec DOFs (`n`).
    pub b_full: Vec<f64>,
    /// Terminal voltage functional `b_j` on the reduced free Nedelec DOFs (`nred`).
    pub b_red: Vec<f64>,
    /// Reduced stiffness contribution `K_JJ,j` (`nred x nred`).
    pub k_jj_red: RCsr,
    /// Reduced mass contribution `M_JJ,j` (`nred x nred`).
    pub m_jj_red: RCsr,
}

/// Sheet surface-current evaluator rule attached to a 3D cell face.
#[derive(Clone, Copy, Debug)]
pub enum SheetCellKind {
    Ibc { inv_l_eff: f64, g_eff: f64, n_hat: [f64; 3] },
    Jj { port_index: usize, d_hat: [f64; 3], width_m: f64 },
    Pec { n_hat: [f64; 3] },
    Sheet2D { sigma_2d: [[C; 2]; 2], u_hat: [f64; 3], v_hat: [f64; 3], n_hat: [f64; 3] },
}

/// Builds a globally consistent right-handed orthonormal tangent frame `(u_hat, v_hat, n_canon)`
/// on a 3D facet with normal `n_raw`, independent of facet vertex permutation.
/// On horizontal wafer-plane sheets (`n = +/- z`), `u_hat = +x` and `v_hat = +y`.
pub fn sheet2d_tangent_frame_3d(n_raw: [f64; 3]) -> ([f64; 3], [f64; 3], [f64; 3]) {
    let nl = norm3(n_raw).max(1e-30);
    let mut n = [n_raw[0] / nl, n_raw[1] / nl, n_raw[2] / nl];
    let flip = if n[2].abs() > 1e-9 {
        n[2] < 0.0
    } else if n[1].abs() > 1e-9 {
        n[1] < 0.0
    } else {
        n[0] < 0.0
    };
    if flip {
        n = [-n[0], -n[1], -n[2]];
    }
    let ref_ax = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let rn = dot3(ref_ax, n);
    let u_proj = [ref_ax[0] - rn * n[0], ref_ax[1] - rn * n[1], ref_ax[2] - rn * n[2]];
    let ul = norm3(u_proj).max(1e-30);
    let u_hat = [u_proj[0] / ul, u_proj[1] / ul, u_proj[2] / ul];
    let v_raw = cross3(n, u_hat);
    let vl = norm3(v_raw).max(1e-30);
    let v_hat = [v_raw[0] / vl, v_raw[1] / vl, v_raw[2] / vl];
    (u_hat, v_hat, n)
}

/// One boundary triangle handled by perturbative surface-current IBC (`ibc_mode = "perturbative"` or `"auto"`, FR-30).
#[derive(Clone, Copy, Debug)]
pub struct PerturbativeIbcTri {
    pub tri: [u32; 3],
    pub l_k_sq: f64,
    pub r_s: f64,
    pub f_ref: f64,
}

/// Combined 3D assembly of `pec`, `surface_impedance`, and `lumped_jj` boundary conditions.
pub struct IbcJjAssembly3D {
    /// Unique sorted vertex triples of explicit `pec` facets.
    pub pec_tris: Vec<[u32; 3]>,
    /// Unique sorted vertex triples of direct `surface_impedance` facets (Nedelec DOFs free).
    pub ibc_tris: Vec<[u32; 3]>,
    /// Unique sorted vertex triples of perturbative `surface_impedance` facets (strong PEC in Stage 1/2).
    pub pert_ibc_tris: Vec<PerturbativeIbcTri>,
    /// Boundary labels belonging to direct (non-perturbative) `surface_impedance` conditions.
    pub direct_ibc_labels: Vec<i32>,
    /// Unique sorted vertex triples of all `lumped_jj` facets.
    pub jj_tris: Vec<[u32; 3]>,
    /// Full-DOF real kinetic inductance matrix `K_IBC` (`n x n`).
    pub k_ibc_full: RCsr,
    /// Full-DOF real surface loss matrix `C_IBC` (`n x n`).
    pub c_ibc_full: RCsr,
    /// Full-DOF complex IBC contribution `K_IBC + i k_{0,ref} C_IBC` (`n x n`).
    pub kc_ibc_full: CCsr,
    /// Full-DOF real JJ inductive matrix `sum_j K_JJ,j` (`n x n`).
    pub k_jj_full: RCsr,
    /// Full-DOF real JJ capacitive mass matrix `sum_j M_JJ,j` (`n x n`).
    pub m_jj_full: RCsr,
    /// Per-port assembled JJ data.
    pub jj_ports: Vec<AssembledJjPort>,
    /// Per cell `ci`, optional sheet face rule for exporting `Kx, Ky, Kz` in `"A/m"`.
    pub cell_sheet: Vec<Option<SheetCellKind>>,
    /// Diagnostic warnings generated during IBC assembly (e.g. coarse P1 direct IBC resolution).
    pub warnings: Vec<String>,
    /// Structured diagnostic warnings generated during IBC assembly.
    pub diag_warnings: Vec<nyx_physics::DiagnosticWarning>,
    /// Frequency-independent tangential Gramians `(bc_idx, G_b)` split out for dispersive
    /// frequency sweeps (`bc.f_ref <= 0 && bc.is_dispersive_eval()`).
    pub dispersive_ibc_grams: Vec<(usize, RCsr)>,
}

pub use femcore::fem::{build_face_to_cell_3d, build_face_to_cells_3d};

/// Returns the canonical `film_model` string (`"two_sided"`, `"thin_limit"`, or `"kerr"`) for `bc`.
pub(crate) fn resolved_film_model_str(bc: &SurfaceImpedanceBc) -> &'static str {
    femcore::material::FilmModel::parse(&bc.film_model).unwrap_or(femcore::material::FilmModel::TwoSided).as_str()
}

/// Formats provenance log lines recording each `surface_impedance` BC's resolved `film_model`.
pub(crate) fn surface_impedance_log_lines(ibc_bcs: &[SurfaceImpedanceBc]) -> Vec<String> {
    ibc_bcs
        .iter()
        .enumerate()
        .map(|(idx, bc)| {
            let fm = resolved_film_model_str(bc);
            let mat = if bc.material.trim().is_empty() {
                String::new()
            } else {
                format!(", material={:?}", bc.material.trim())
            };
            format!(
                "surface_impedance[{idx}] (labels {:?}, ibc_mode={:?}{mat}): film_model=\"{fm}\"",
                bc.labels, bc.ibc_mode
            )
        })
        .collect()
}

fn eps_c3_differ(a: &[[C; 3]; 3], b: &[[C; 3]; 3]) -> bool {
    let mut scale = 1.0_f64;
    for i in 0..3 {
        for j in 0..3 {
            scale = scale.max(a[i][j].norm()).max(b[i][j].norm());
        }
    }
    for i in 0..3 {
        for j in 0..3 {
            if (a[i][j] - b[i][j]).norm() > 1.0e-9 * scale {
                return true;
            }
        }
    }
    false
}

fn iso_re_eps(t: &[[C; 3]; 3]) -> f64 {
    (t[0][0].re + t[1][1].re + t[2][2].re) / 3.0
}

fn collect_asymmetric_two_sided_warnings<F>(
    ibc_bcs: &[SurfaceImpedanceBc],
    mut find_asymmetric_pair: F,
) -> Vec<nyx_physics::DiagnosticWarning>
where
    F: FnMut(&SurfaceImpedanceBc) -> Option<(i32, f64, f64)>,
{
    let mut warnings = Vec::new();
    for (idx, bc) in ibc_bcs.iter().enumerate() {
        if resolved_film_model_str(bc) != "two_sided" {
            continue;
        }
        if let Some((label, eps_a, eps_b)) = find_asymmetric_pair(bc) {
            warnings.push(nyx_physics::DiagnosticWarning {
                code: "surface_impedance_two_sided_asymmetric".into(),
                severity: nyx_physics::DiagnosticSeverity::Info,
                message: format!(
                    "surface_impedance[{idx}] (labels {:?}) uses film_model \"two_sided\" (default or explicit choice) on asymmetric dielectric interface label {label} (Re(eps_r) ~ {eps_a:.4} vs {eps_b:.4})",
                    bc.labels
                ),
            });
        }
    }
    warnings
}

/// Detects `"two_sided"` `surface_impedance` BCs applied to interior facets separating distinct
/// dielectric materials (`eps_side_a != eps_side_b`) on a 3D tetrahedral mesh.
pub(crate) fn check_surface_impedance_asymmetric_3d(
    mesh: &Discretisation,
    ibc_bcs: &[SurfaceImpedanceBc],
    pec_labels: &[i32],
    eps_0: CellRef<'_, [[C; 3]; 3]>,
) -> Vec<nyx_physics::DiagnosticWarning> {
    if !ibc_bcs.iter().any(|bc| resolved_film_model_str(bc) == "two_sided") {
        return Vec::new();
    }
    let face_to_cells = build_face_to_cells_3d(mesh);
    collect_asymmetric_two_sided_warnings(ibc_bcs, |bc| {
        for f in 0..mesh.n_facets() {
            let label = mesh.facet_labels[f];
            if pec_labels.contains(&label) || !bc.labels.contains(&label) {
                continue;
            }
            let fv = mesh.facet(f);
            let key = sorted3(fv[0], fv[1], fv[2]);
            let Some(adj) = face_to_cells.get(&key) else {
                continue;
            };
            if adj.len() < 2 {
                continue;
            }
            let eps_a = eps_0.get_cell(&mesh.cell_labels, adj[0].0);
            for &(cb, _) in &adj[1..] {
                let eps_b = eps_0.get_cell(&mesh.cell_labels, cb);
                if eps_c3_differ(eps_a, eps_b) {
                    return Some((label, iso_re_eps(eps_a), iso_re_eps(eps_b)));
                }
            }
        }
        None
    })
}

/// Detects `"two_sided"` `surface_impedance` BCs applied to interior facets separating distinct
/// dielectric materials (`eps_side_a != eps_side_b`) on a 3D mixed-cell mesh.
pub(crate) fn check_surface_impedance_asymmetric_3d_mixed(
    mesh: &MixedDiscretisation,
    ibc_bcs: &[SurfaceImpedanceBc],
    pec_labels: &[i32],
    eps_0: CellRef<'_, [[C; 3]; 3]>,
) -> Vec<nyx_physics::DiagnosticWarning> {
    if !ibc_bcs.iter().any(|bc| resolved_film_model_str(bc) == "two_sided") {
        return Vec::new();
    }
    let face_to_cells = crate::mixed_ops::build_face_to_cells_3d_mixed(mesh);
    collect_asymmetric_two_sided_warnings(ibc_bcs, |bc| {
        for f in 0..mesh.n_facets() {
            let label = mesh.facet_labels[f];
            if pec_labels.contains(&label) || !bc.labels.contains(&label) {
                continue;
            }
            let key = crate::mixed_ops::MixedFaceKey::from_slice(mesh.facet(f));
            let Some(adj) = face_to_cells.get(&key) else {
                continue;
            };
            if adj.len() < 2 {
                continue;
            }
            let eps_a = eps_0.get_cell(&mesh.cell_labels, adj[0]);
            for &cb in &adj[1..] {
                let eps_b = eps_0.get_cell(&mesh.cell_labels, cb);
                if eps_c3_differ(eps_a, eps_b) {
                    return Some((label, iso_re_eps(eps_a), iso_re_eps(eps_b)));
                }
            }
        }
        None
    })
}

/// Precomputed quadrature-point surface-current basis on perturbative `surface_impedance` triangles (FR-30).
/// Each quadrature point evaluates `K_tilde = n_hat x [mu_r^-1 curl E]` (jump across both sides on interior
/// 2-sided sheets, single-sided `n_in x (mu_r^-1 curl E)` on exterior boundary faces).
pub struct PerturbativeIbcEvaluator {
    /// Per quadrature point across all perturbative triangles: `(weight * l_k_sq / mu_0, weight * r_s, dof_vecs)`.
    points: Vec<(f64, f64, Vec<(usize, [f64; 3])>)>,
}

impl PerturbativeIbcEvaluator {
    pub fn new(
        mesh: &Discretisation,
        ned: &Ned3,
        geo: &femcore::fem::Geometry,
        mur_phys: CellRef<'_, f64>,
        pert_tris: &[PerturbativeIbcTri],
    ) -> Result<Self, String> {
        let face_to_cells = build_face_to_cells_3d(mesh);
        let quad2 = quad_rule(2, 4);
        let nq = quad2.w.len();
        let nb = ned.nb();
        let mut points = Vec::with_capacity(pert_tris.len() * nq);
        let (mut w, mut cu) = (Vec::new(), Vec::new());

        for pt in pert_tris {
            let adj = face_to_cells
                .get(&pt.tri)
                .ok_or_else(|| format!("perturbative IBC facet {:?} is not a face of any tetrahedron", pt.tri))?;
            let (p0, p1, p2) = (pt3(mesh, pt.tri[0]), pt3(mesh, pt.tri[1]), pt3(mesh, pt.tri[2]));
            let n_raw = cross3(sub3(p1, p0), sub3(p2, p0));
            let n_len = norm3(n_raw);
            let area = 0.5 * n_len;
            if area <= 0.0 {
                continue;
            }
            let n_hat = [n_raw[0] / n_len, n_raw[1] / n_len, n_raw[2] / n_len];

            // Precompute per-adjacent-cell geometry & orientation sign (`sign * n_hat` points INTO cell `ci`)
            struct AdjCell {
                ci: usize,
                lf: [usize; 3],
                sign_inv_mur: f64,
                gid: [(u32, u32); 4],
                gs: [[f64; 3]; 4],
                curved: Option<CurvedTet>,
            }
            let mut adj_cells = Vec::with_capacity(adj.len());
            for &(ci, lf) in adj {
                let v = mesh.cell(ci);
                let opp = 6 - lf[0] - lf[1] - lf[2];
                let p_opp = pt3(mesh, v[opp]);
                let sign = if dot3(sub3(p_opp, p0), n_hat) >= 0.0 { 1.0 } else { -1.0 };
                let gid = ned.key_pairs(mesh, ci);
                let mut gs = [[0.0; 3]; 4];
                for b in 0..4 {
                    for k in 0..3 {
                        gs[b][k] = geo.g[ci * 12 + b * 3 + k];
                    }
                }
                let curved = mesh.cell_is_curved(ci).then(|| CurvedTet::new(mesh.cell_geometry_nodes(ci)));
                adj_cells.push(AdjCell {
                    ci,
                    lf,
                    sign_inv_mur: sign / *mur_phys.get_cell(&mesh.cell_labels, ci),
                    gid,
                    gs,
                    curved,
                });
            }

            let lk_over_mu0 = pt.l_k_sq / MU0;
            for q in 0..nq {
                let l2 = &quad2.lam[q];
                let mut area_q = area;
                let mut n_q = n_hat;
                let mut dof_map: BTreeMap<usize, [f64; 3]> = BTreeMap::new();
                for (ac_idx, ac) in adj_cells.iter().enumerate() {
                    let mut lam4 = [0.0; 4];
                    lam4[ac.lf[0]] = l2[0];
                    lam4[ac.lf[1]] = l2[1];
                    lam4[ac.lf[2]] = l2[2];
                    match &ac.curved {
                        Some(ct) => {
                            let gq = safe_curved_jacobian(ct, &lam4, &ac.gs);
                            basis3_keyed(ned.order, &lam4, &gq, &ac.gid, &mut w, &mut cu);
                            if ac_idx == 0 {
                                let d = ct.dx_dlam(&lam4);
                                let nr = cross3(sub3(d[ac.lf[1]], d[ac.lf[0]]), sub3(d[ac.lf[2]], d[ac.lf[0]]));
                                let nl = norm3(nr);
                                if nl > 1e-30 {
                                    area_q = 0.5 * nl;
                                    n_q = [nr[0] / nl, nr[1] / nl, nr[2] / nl];
                                    if dot3(n_q, n_hat) < 0.0 {
                                        n_q = [-n_q[0], -n_q[1], -n_q[2]];
                                    }
                                }
                            }
                        }
                        None => basis3_keyed(ned.order, &lam4, &ac.gs, &ac.gid, &mut w, &mut cu),
                    }
                    let cdofs = ned.cell_dofs(ac.ci);
                    for s in 0..nb {
                        let kx = cross3(n_q, cu[s]);
                        let entry = dof_map.entry(cdofs[s] as usize).or_insert([0.0; 3]);
                        entry[0] += ac.sign_inv_mur * kx[0];
                        entry[1] += ac.sign_inv_mur * kx[1];
                        entry[2] += ac.sign_inv_mur * kx[2];
                    }
                }
                let wq = quad2.w[q] * area_q;
                let dof_vecs: Vec<(usize, [f64; 3])> = dof_map.into_iter().collect();
                points.push((wq * lk_over_mu0, wq * pt.r_s, dof_vecs));
            }
        }

        Ok(Self { points })
    }

    /// Mixed-cell (`Tet + Prism + Hex`) constructor for perturbative `surface_impedance` triangles.
    pub fn new_mixed(
        mesh: &MixedDiscretisation,
        ned: &NedMixed,
        mur_phys: CellRef<'_, f64>,
        pert_tris: &[PerturbativeIbcTri],
    ) -> Result<Self, String> {
        if pert_tris.is_empty() {
            return Ok(Self { points: Vec::new() });
        }
        let mut tri_to_cells: HashMap<[u32; 3], Vec<(usize, [usize; 3])>> = HashMap::new();
        for ci in 0..mesh.n_cells() {
            let cv = mesh.cell(ci);
            let faces: &[[usize; 3]] = match mesh.cell_type(ci) {
                CellType::Tet => &TET_TRI_FACES,
                CellType::Prism => &PRISM_TRI_FACES,
                _ => &[],
            };
            for f_loc in faces {
                let key = sorted3(cv[f_loc[0]], cv[f_loc[1]], cv[f_loc[2]]);
                let mut lf = [0usize; 3];
                for (k, &tv) in key.iter().enumerate() {
                    lf[k] = cv.iter().position(|&v| v == tv).expect("face vertex belongs to cell");
                }
                tri_to_cells.entry(key).or_default().push((ci, lf));
            }
        }
        let mut tri_to_facet: HashMap<[u32; 3], usize> = HashMap::new();
        for f in 0..mesh.n_facets() {
            if mesh.facet_type(f) == FacetType::Tri3 {
                let fv = mesh.facet(f);
                tri_to_facet.insert(sorted3(fv[0], fv[1], fv[2]), f);
            }
        }

        let mut points = Vec::new();
        let mut scratch = NedEvalScratch::new();
        let (mut w, mut cu) = (Vec::new(), Vec::new());

        for pt in pert_tris {
            let adj = tri_to_cells
                .get(&pt.tri)
                .ok_or_else(|| format!("perturbative IBC facet {:?} is not a face of any cell", pt.tri))?;
            let &f_id = tri_to_facet
                .get(&pt.tri)
                .ok_or_else(|| format!("perturbative IBC triangle {:?} is not a mesh facet", pt.tri))?;
            let fv = mesh.facet(f_id);
            let (p0, p1, p2) =
                (mesh.point3(pt.tri[0] as usize), mesh.point3(pt.tri[1] as usize), mesh.point3(pt.tri[2] as usize));
            let n_raw = cross3(sub3(p1, p0), sub3(p2, p0));
            let n_len = norm3(n_raw);
            if n_len <= 0.0 {
                continue;
            }
            let n_hat = [n_raw[0] / n_len, n_raw[1] / n_len, n_raw[2] / n_len];

            struct AdjMixed {
                ci: usize,
                lf_fv: [usize; 3],
                sign_inv_mur: f64,
                iso: IsoparametricCell,
                corners_ref: &'static [[f64; 3]],
                nb: usize,
            }
            let mut adj_cells = Vec::with_capacity(adj.len());
            let mut any_curved = false;
            for &(ci, _lf_sorted) in adj {
                let cv = mesh.cell(ci);
                let ct = mesh.cell_type(ci);
                let mut cent = [0.0; 3];
                for &v in cv {
                    let pv = mesh.point3(v as usize);
                    for k in 0..3 {
                        cent[k] += pv[k] / cv.len() as f64;
                    }
                }
                let sign = if dot3(sub3(cent, p0), n_hat) >= 0.0 { 1.0 } else { -1.0 };
                let lf_fv = [
                    cv.iter().position(|&v| v == fv[0]).expect("facet vertex belongs to cell"),
                    cv.iter().position(|&v| v == fv[1]).expect("facet vertex belongs to cell"),
                    cv.iter().position(|&v| v == fv[2]).expect("facet vertex belongs to cell"),
                ];
                let iso = IsoparametricCell::from_mesh(mesh, ci);
                any_curved |= iso.curved;
                adj_cells.push(AdjMixed {
                    ci,
                    lf_fv,
                    sign_inv_mur: sign / *mur_phys.get_cell(&mesh.cell_labels, ci),
                    iso,
                    corners_ref: cell_corner_ref_coords(ct),
                    nb: nedelec_nloc(ct, ned.order),
                });
            }

            let deg = if any_curved { CURVED_QUAD_DEGREE } else { 4 };
            let frule = facet_rule_mixed(FacetType::Tri3, deg);
            let lk_over_mu0 = pt.l_k_sq / MU0;
            for (xi_f, &wf) in frule.pts.iter().zip(&frule.w) {
                let (fn1, _) = facet_lagrange_shape(FacetType::Tri3, LagrangeSpace::Order1, xi_f);
                let (_xq, dsq, mut n_q) = eval_facet_jacobian(mesh, f_id, xi_f);
                if dsq <= 0.0 {
                    continue;
                }
                if dot3(n_q, n_hat) < 0.0 {
                    n_q = [-n_q[0], -n_q[1], -n_q[2]];
                }
                let mut dof_map: BTreeMap<usize, [f64; 3]> = BTreeMap::new();
                for ac in &adj_cells {
                    let mut xi_cell = [0.0; 3];
                    for (k, &li) in ac.lf_fv.iter().enumerate() {
                        let cr = ac.corners_ref[li];
                        for a in 0..3 {
                            xi_cell[a] += fn1[k] * cr[a];
                        }
                    }
                    eval_cell_basis_3d(mesh, ned, ac.ci, &ac.iso, &xi_cell, &mut scratch, &mut w, &mut cu);
                    let cdofs = ned.cell_dofs(ac.ci);
                    for s in 0..ac.nb {
                        let kx = cross3(n_q, cu[s]);
                        let entry = dof_map.entry(cdofs[s]).or_insert([0.0; 3]);
                        entry[0] += ac.sign_inv_mur * kx[0];
                        entry[1] += ac.sign_inv_mur * kx[1];
                        entry[2] += ac.sign_inv_mur * kx[2];
                    }
                }
                let wq = wf * dsq;
                let dof_vecs: Vec<(usize, [f64; 3])> = dof_map.into_iter().collect();
                points.push((wq * lk_over_mu0, wq * pt.r_s, dof_vecs));
            }
        }

        Ok(Self { points })
    }

    /// Evaluates `(sum_T (L_k_sq / mu_0) int_T |K_tilde|^2 dS, sum_T R_s int_T |K_tilde|^2 dS)`
    /// for a full-DOF complex electric field vector `x_full`.
    pub fn eval_mode(&self, x_full: &[C]) -> (f64, f64) {
        let mut sum_lk = 0.0_f64;
        let mut sum_rs = 0.0_f64;
        for (w_lk, w_rs, dof_vecs) in &self.points {
            let mut kt = [c(0.0, 0.0); 3];
            for &(d, kv) in dof_vecs {
                let xd = x_full[d];
                kt[0] += xd * kv[0];
                kt[1] += xd * kv[1];
                kt[2] += xd * kv[2];
            }
            let norm2 = kt[0].norm_sqr() + kt[1].norm_sqr() + kt[2].norm_sqr();
            sum_lk += w_lk * norm2;
            sum_rs += w_rs * norm2;
        }
        (sum_lk, sum_rs)
    }

    /// Evaluates the symmetric `r x r` Gram matrices `(dk_kin, g_r_mat)` on full-DOF real basis columns `q_full_cols`:
    /// - `dk_kin[a][b] = sum_T (L_k_sq / mu_0) int_T K_tilde_a . K_tilde_b dS`
    /// - `g_r_mat[a][b] = sum_T R_s int_T K_tilde_a . K_tilde_b dS`
    pub fn eval_rom_grams(&self, q_full_cols: &[Vec<f64>]) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
        let r = q_full_cols.len();
        let mut dk_kin = vec![vec![0.0_f64; r]; r];
        let mut g_r = vec![vec![0.0_f64; r]; r];
        if r == 0 || self.points.is_empty() {
            return (dk_kin, g_r);
        }
        let mut kts = vec![[0.0_f64; 3]; r];
        for (w_lk, w_rs, dof_vecs) in &self.points {
            if *w_lk == 0.0 && *w_rs == 0.0 {
                continue;
            }
            for (a, q_full) in q_full_cols.iter().enumerate() {
                let mut kt = [0.0_f64; 3];
                for &(d, kv) in dof_vecs {
                    let qd = q_full[d];
                    kt[0] += qd * kv[0];
                    kt[1] += qd * kv[1];
                    kt[2] += qd * kv[2];
                }
                kts[a] = kt;
            }
            for a in 0..r {
                for b in a..r {
                    let dp = dot3(kts[a], kts[b]);
                    let dlk = w_lk * dp;
                    let drs = w_rs * dp;
                    dk_kin[a][b] += dlk;
                    g_r[a][b] += drs;
                    if a != b {
                        dk_kin[b][a] += dlk;
                        g_r[b][a] += drs;
                    }
                }
            }
        }
        (dk_kin, g_r)
    }
}

/// Computes curved (quadratic edge) arc length using 3-point Gauss-Legendre quadrature on `[0, 1]`.
fn curved_edge_length(mesh: &Discretisation, curved_edges: &HashMap<(u32, u32), [f64; 3]>, a: u32, b: u32) -> f64 {
    let p0 = pt3(mesh, a);
    let p1 = pt3(mesh, b);
    let key = (a.min(b), a.max(b));
    let Some(&pm) = curved_edges.get(&key) else {
        return norm3(sub3(p1, p0));
    };
    const T: [f64; 3] = [0.112_701_665_379_258_3, 0.5, 0.887_298_334_620_741_7];
    const W: [f64; 3] = [5.0 / 18.0, 4.0 / 9.0, 5.0 / 18.0];
    let mut len = 0.0;
    for (&t, &w) in T.iter().zip(&W) {
        let dl0 = 4.0 * t - 3.0;
        let dl1 = 4.0 * t - 1.0;
        let dlm = 4.0 * (1.0 - 2.0 * t);
        let dx = [
            dl0 * p0[0] + dl1 * p1[0] + dlm * pm[0],
            dl0 * p0[1] + dl1 * p1[1] + dlm * pm[1],
            dl0 * p0[2] + dl1 * p1[2] + dlm * pm[2],
        ];
        len += w * norm3(dx);
    }
    len
}

/// Computes isoparametric triangle area and unit normal (pointing toward an adjacent cell centroid when
/// `orient_into_cell` is true) using `CurvedTet::dx_dlam` on curved elements.
fn curved_tri_area_and_normal(
    mesh: &Discretisation,
    face_to_cells: &BTreeMap<[u32; 3], Vec<(usize, [usize; 3])>>,
    tri_sorted: [u32; 3],
    orient_into_cell: bool,
) -> Option<(f64, [f64; 3])> {
    let adj = face_to_cells.get(&tri_sorted)?;
    let (ci, lf) = adj[0];
    let v = mesh.cell(ci);
    let (p0, p1, p2) = (pt3(mesh, v[lf[0]]), pt3(mesh, v[lf[1]]), pt3(mesh, v[lf[2]]));
    let mut n_flat = cross3(sub3(p1, p0), sub3(p2, p0));
    let n_len = norm3(n_flat);
    if n_len <= 0.0 {
        return None;
    }
    if orient_into_cell {
        let opp = 6 - lf[0] - lf[1] - lf[2];
        let p_opp = pt3(mesh, v[opp]);
        if dot3(n_flat, sub3(p_opp, p0)) < 0.0 {
            n_flat = [-n_flat[0], -n_flat[1], -n_flat[2]];
        }
    }
    let n_ref = [n_flat[0] / n_len, n_flat[1] / n_len, n_flat[2] / n_len];
    if !mesh.cell_is_curved(ci) {
        return Some((0.5 * n_len, n_ref));
    }
    let ct = CurvedTet::new(mesh.cell_geometry_nodes(ci));
    let quad2 = quad_rule(2, CURVED_QUAD_DEGREE);
    let mut area_acc = 0.0;
    let mut n_acc = [0.0; 3];
    for q in 0..quad2.w.len() {
        let l2 = &quad2.lam[q];
        let mut lam4 = [0.0; 4];
        lam4[lf[0]] = l2[0];
        lam4[lf[1]] = l2[1];
        lam4[lf[2]] = l2[2];
        let d = ct.dx_dlam(&lam4);
        let nr = cross3(sub3(d[lf[1]], d[lf[0]]), sub3(d[lf[2]], d[lf[0]]));
        let nl = norm3(nr);
        if nl > 1e-30 {
            let mut nq = [nr[0] / nl, nr[1] / nl, nr[2] / nl];
            if dot3(nq, n_ref) < 0.0 {
                nq = [-nq[0], -nq[1], -nq[2]];
            }
            let wq = quad2.w[q] * 0.5 * nl;
            area_acc += wq;
            n_acc[0] += wq * nq[0];
            n_acc[1] += wq * nq[1];
            n_acc[2] += wq * nq[2];
        }
    }
    let nl_tot = norm3(n_acc);
    if nl_tot > 1e-30 && area_acc > 0.0 {
        Some((area_acc, [n_acc[0] / nl_tot, n_acc[1] / nl_tot, n_acc[2] / nl_tot]))
    } else {
        Some((0.5 * n_len, n_ref))
    }
}

/// Evaluates the tangential Nedelec basis vectors `psi_{s,||} = w_s - (w_s . n) n` at the 6-point Dunavant
/// quadrature points on a single triangle `tri_sorted = [v0, v1, v2]`.
/// Returns `(area, n_hat, bnd_dofs, quad_weights, psi_parallel_at_q)` where `psi_parallel_at_q[q][k]` is the
/// tangential basis vector of `bnd_dofs[k]` at quadrature point `q`.
fn eval_triangle_tangential_basis(
    mesh: &Discretisation,
    ned: &Ned3,
    geo: &femcore::fem::Geometry,
    face_to_cell: &BTreeMap<[u32; 3], (usize, [usize; 3])>,
    tri_sorted: [u32; 3],
) -> Result<(f64, [f64; 3], Vec<usize>, Vec<f64>, Vec<Vec<[f64; 3]>>), String> {
    let &(ci, lf) = face_to_cell
        .get(&tri_sorted)
        .ok_or_else(|| format!("facet {:?} is not a face of any tetrahedron in the mesh", tri_sorted))?;
    let v = mesh.cell(ci);
    let (p0, p1, p2) = (pt3(mesh, v[lf[0]]), pt3(mesh, v[lf[1]]), pt3(mesh, v[lf[2]]));
    let n_raw = cross3(sub3(p1, p0), sub3(p2, p0));
    let n_len = norm3(n_raw);
    let area = 0.5 * n_len;
    if area <= 0.0 {
        return Err("degenerate zero-area boundary triangle".into());
    }
    let n_hat = [n_raw[0] / n_len, n_raw[1] / n_len, n_raw[2] / n_len];

    let bnd_dofs = ned.boundary_dofs(mesh, tri_sorted);
    let cell_dofs = ned.cell_dofs(ci);
    // Map each boundary dof to its local basis index `s` in cell `ci`
    let local_slots: Vec<usize> = bnd_dofs
        .iter()
        .map(|&gd| {
            cell_dofs
                .iter()
                .position(|&cd| cd as usize == gd)
                .expect("every boundary dof of a face belongs to its adjacent tetrahedron")
        })
        .collect();

    let gid = ned.key_pairs(mesh, ci);
    let mut gs = [[0.0; 3]; 4];
    for b in 0..4 {
        for k in 0..3 {
            gs[b][k] = geo.g[ci * 12 + b * 3 + k];
        }
    }
    let curved = mesh.cell_is_curved(ci).then(|| CurvedTet::new(mesh.cell_geometry_nodes(ci)));
    let quad2 = quad_rule(2, 4);
    let nq = quad2.w.len();
    let nb_face = bnd_dofs.len();
    let mut weights = Vec::with_capacity(nq);
    let mut psi_q = Vec::with_capacity(nq);
    let (mut w, mut cu) = (Vec::new(), Vec::new());

    let (mut area_acc, mut n_acc) = (0.0_f64, [0.0_f64; 3]);
    for q in 0..nq {
        let l2 = &quad2.lam[q];
        let mut lam4 = [0.0; 4];
        lam4[lf[0]] = l2[0];
        lam4[lf[1]] = l2[1];
        lam4[lf[2]] = l2[2];
        let (area_q, n_q) = match &curved {
            Some(ct) => {
                let gq = safe_curved_jacobian(ct, &lam4, &gs);
                basis3_keyed(ned.order, &lam4, &gq, &gid, &mut w, &mut cu);
                let d = ct.dx_dlam(&lam4);
                let nr = cross3(sub3(d[lf[1]], d[lf[0]]), sub3(d[lf[2]], d[lf[0]]));
                let nl = norm3(nr);
                if nl > 1e-30 {
                    let mut nq = [nr[0] / nl, nr[1] / nl, nr[2] / nl];
                    if dot3(nq, n_hat) < 0.0 {
                        nq = [-nq[0], -nq[1], -nq[2]];
                    }
                    (0.5 * nl, nq)
                } else {
                    (area, n_hat)
                }
            }
            None => {
                basis3_keyed(ned.order, &lam4, &gs, &gid, &mut w, &mut cu);
                (area, n_hat)
            }
        };
        let mut row = Vec::with_capacity(nb_face);
        for &s in &local_slots {
            let ws = w[s];
            let wn = dot3(ws, n_q);
            row.push([ws[0] - wn * n_q[0], ws[1] - wn * n_q[1], ws[2] - wn * n_q[2]]);
        }
        let wq = quad2.w[q] * area_q;
        area_acc += wq;
        n_acc[0] += wq * n_q[0];
        n_acc[1] += wq * n_q[1];
        n_acc[2] += wq * n_q[2];
        weights.push(wq);
        psi_q.push(row);
    }
    let n_len_acc = norm3(n_acc);
    let n_hat_curved =
        if n_len_acc > 1e-30 { [n_acc[0] / n_len_acc, n_acc[1] / n_len_acc, n_acc[2] / n_len_acc] } else { n_hat };

    Ok((area_acc, n_hat_curved, bnd_dofs, weights, psi_q))
}

/// Deduplicates and assembles all 3D `pec`, `surface_impedance`, and `lumped_jj` boundary conditions
/// following the Mandatory Single-Facet Assembly Rule (direct IBC assembly, for `driven` and `bloch`).
pub fn assemble_ibc_and_jj_3d(
    mesh: &Discretisation,
    ned: &Ned3,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    jj_bcs: &[LumpedJjBc],
    f0: f64,
) -> Result<IbcJjAssembly3D, String> {
    assemble_ibc_and_jj_3d_with_mode(mesh, ned, pec_labels, ibc_bcs, jj_bcs, f0, false, false)
}

/// Like [`assemble_ibc_and_jj_3d`], splitting dispersive (`f_ref <= 0`) normal-conductor and BCS
/// surface-impedance Gramians into `dispersive_ibc_grams` for exact multi-frequency driven evaluation.
pub fn assemble_ibc_and_jj_3d_driven(
    mesh: &Discretisation,
    ned: &Ned3,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    jj_bcs: &[LumpedJjBc],
    f0: f64,
) -> Result<IbcJjAssembly3D, String> {
    assemble_ibc_and_jj_3d_with_mode(mesh, ned, pec_labels, ibc_bcs, jj_bcs, f0, false, true)
}

/// Deduplicates and assembles all 3D `pec`, `surface_impedance`, and `lumped_jj` boundary conditions
/// for `cavity` studies, supporting `ibc_mode` (`"direct" | "perturbative" | "auto"`, FR-30).
pub fn assemble_ibc_and_jj_3d_cavity(
    mesh: &Discretisation,
    ned: &Ned3,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    jj_bcs: &[LumpedJjBc],
    f0: f64,
) -> Result<IbcJjAssembly3D, String> {
    assemble_ibc_and_jj_3d_with_mode(mesh, ned, pec_labels, ibc_bcs, jj_bcs, f0, true, false)
}

#[allow(clippy::too_many_arguments)]
fn assemble_ibc_and_jj_3d_with_mode(
    mesh: &Discretisation,
    ned: &Ned3,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    jj_bcs: &[LumpedJjBc],
    f0: f64,
    allow_perturbative: bool,
    split_dispersive: bool,
) -> Result<IbcJjAssembly3D, String> {
    let n = ned.n_dofs();
    let geo = geometry(mesh);
    let face_to_cell = build_face_to_cell_3d(mesh);

    let face_to_cells = build_face_to_cells_3d(mesh);
    let curved_edges: HashMap<(u32, u32), [f64; 3]> = if mesh.has_curved() {
        mesh.edge_node_list().into_iter().map(|(pr, p)| ((pr[0].min(pr[1]), pr[0].max(pr[1])), p)).collect()
    } else {
        HashMap::new()
    };

    let mut seen_pec = BTreeSet::new();
    let mut pec_tris = Vec::new();
    for f in 0..mesh.n_facets() {
        if pec_labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            let key = sorted3(fv[0], fv[1], fv[2]);
            if seen_pec.insert(key) {
                pec_tris.push(key);
            }
        }
    }

    let mut seen_ibc = BTreeSet::new();
    let mut ibc_tris = Vec::new();
    let mut pert_ibc_tris = Vec::new();
    let mut direct_ibc_labels = Vec::new();
    let mut warnings = Vec::new();
    let mut diag_warnings = Vec::new();
    let mut k_ibc_coo = Coo::new(n, n);
    let mut c_ibc_coo = Coo::new(n, n);
    let mut kc_ibc_coo = CCoo::new(n, n);
    let mut dispersive_ibc_grams: Vec<(usize, RCsr)> = Vec::new();
    let mut face_sheet_map: HashMap<[u32; 3], SheetCellKind> = HashMap::new();

    for &tri in &pec_tris {
        if let Some((_, n_hat)) = curved_tri_area_and_normal(mesh, &face_to_cells, tri, true) {
            face_sheet_map.insert(tri, SheetCellKind::Pec { n_hat });
        }
    }

    for (bc_idx, bc) in ibc_bcs.iter().enumerate() {
        let f_ref = if bc.f_ref > 0.0 { bc.f_ref } else { f0 };
        let omega_ref = 2.0 * PI * f_ref;
        let k0_ref = omega_ref / C0;
        let (r_s, l_k_sq) = bc.eval_zs_at(f_ref);
        let (inv_l_eff, g_eff) = ibc_parallel_params(r_s, l_k_sq, omega_ref);
        let alpha_k = MU0 * inv_l_eff;
        let alpha_c = MU0 * C0 * g_eff;

        // Collect unique triangles belonging to this surface_impedance BC first so we can measure
        // sheet mesh resolution for `ibc_mode = "auto"` and direct-mode diagnostics (FR-30).
        let mut bc_tris = Vec::new();
        for f in 0..mesh.n_facets() {
            if !bc.labels.contains(&mesh.facet_labels[f]) {
                continue;
            }
            let fv = mesh.facet(f);
            let key = sorted3(fv[0], fv[1], fv[2]);
            // Mandatory Single-Facet Rule: integrate each unique triangle at most once
            if seen_pec.contains(&key) || !seen_ibc.insert(key) {
                continue;
            }
            bc_tris.push(key);
        }
        if bc_tris.is_empty() {
            continue;
        }

        let mut edge_len_sum = 0.0_f64;
        let mut h_min_sum = 0.0_f64;
        let mut area_tot = 0.0_f64;
        let mut edge_counts: BTreeMap<(u32, u32), usize> = BTreeMap::new();
        for &tri in &bc_tris {
            let l01 = curved_edge_length(mesh, &curved_edges, tri[0], tri[1]);
            let l12 = curved_edge_length(mesh, &curved_edges, tri[1], tri[2]);
            let l20 = curved_edge_length(mesh, &curved_edges, tri[2], tri[0]);
            edge_len_sum += (l01 + l12 + l20) / 3.0;
            h_min_sum += l01.min(l12).min(l20);
            if let Some((area_t, _)) = curved_tri_area_and_normal(mesh, &face_to_cells, tri, false) {
                area_tot += area_t;
            }
            for (a, b) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[0], tri[2])] {
                *edge_counts.entry((a.min(b), a.max(b))).or_insert(0) += 1;
            }
        }
        let h_sheet_mean = edge_len_sum / (bc_tris.len() as f64);
        let h_min_mean = h_min_sum / (bc_tris.len() as f64);
        let perim_tot: f64 = edge_counts
            .iter()
            .filter(|(_, &cnt)| cnt == 1)
            .map(|(&(a, b), _)| curved_edge_length(mesh, &curved_edges, a, b))
            .sum();
        let est_cells_across_width =
            if perim_tot > 0.0 && h_min_mean > 0.0 { (2.0 * area_tot / perim_tot) / h_min_mean } else { f64::INFINITY };
        let lambda_k = l_k_sq / MU0;
        let z_s_mag = r_s.hypot(omega_ref * l_k_sq);
        let use_perturbative = allow_perturbative
            && match bc.ibc_mode.as_str() {
                "perturbative" => true,
                "auto" => ned.order == 1 && h_sheet_mean > 10.0 * lambda_k && z_s_mag < 0.05 * ETA0,
                _ => false,
            };

        if use_perturbative {
            for &key in &bc_tris {
                pert_ibc_tris.push(PerturbativeIbcTri { tri: key, l_k_sq, r_s, f_ref });
                if let Some((_, n_hat)) = curved_tri_area_and_normal(mesh, &face_to_cells, key, true) {
                    face_sheet_map.insert(key, SheetCellKind::Pec { n_hat });
                }
            }
            continue;
        }

        direct_ibc_labels.extend(bc.labels.iter().copied());
        let is_coarse_strip = l_k_sq > 0.0
            && ((ned.order == 1 && (h_sheet_mean > 20.0 * lambda_k || est_cells_across_width < 3.5))
                || (ned.order >= 2 && est_cells_across_width < 2.0));
        if is_coarse_strip {
            let msg = if allow_perturbative && ned.order == 1 {
                format!(
                    "warning: surface_impedance in 'direct' mode at order 1 has coarse strip resolution (h_tri = {h_sheet_mean:.3e} m, h_min = {h_min_mean:.3e} m, L_k_sq/mu_0 = {lambda_k:.3e} m, est_cells_across_width = {est_cells_across_width:.2}); resolve strip/gap width with >= 4 elements or consider ibc_mode = 'perturbative' or 'auto' or order = 2"
                )
            } else {
                format!(
                    "warning: surface_impedance with L_k_sq = {l_k_sq:.3e} H/sq in 'direct' mode at order {} has coarse transverse strip resolution (est_cells_across_width = {est_cells_across_width:.2}, h_min = {h_min_mean:.3e} m); resolve strip and gap width with >= 4 elements at order 1 (>= 2 at order 2) for accurate kinetic-inductance E_t representation",
                    ned.order
                )
            };
            warnings.push(msg.clone());
            diag_warnings.push(nyx_physics::DiagnosticWarning {
                code: "surface_impedance_coarse_strip_mesh".into(),
                severity: nyx_physics::DiagnosticSeverity::Warning,
                message: msg,
            });
        }

        let is_dispersive_split = split_dispersive && bc.f_ref <= 0.0 && bc.is_dispersive_eval();
        let mut g_disp_coo = is_dispersive_split.then(|| Coo::new(n, n));
        for key in bc_tris {
            ibc_tris.push(key);
            let (_, n_hat, bnd_dofs, weights, psi_q) =
                eval_triangle_tangential_basis(mesh, ned, &geo, &face_to_cell, key)?;
            face_sheet_map.insert(key, SheetCellKind::Ibc { inv_l_eff, g_eff, n_hat });

            let nb = bnd_dofs.len();
            let mut loc_g = vec![0.0; nb * nb];
            for (q, &wq) in weights.iter().enumerate() {
                let pq = &psi_q[q];
                for a in 0..nb {
                    for b in 0..nb {
                        loc_g[a * nb + b] += wq * dot3(pq[a], pq[b]);
                    }
                }
            }
            if let Some(ref mut g_coo) = g_disp_coo {
                g_coo.push_block(&bnd_dofs, &bnd_dofs, &loc_g);
            } else {
                if alpha_k > 0.0 {
                    let ke: Vec<f64> = loc_g.iter().map(|&g| alpha_k * g).collect();
                    k_ibc_coo.push_block(&bnd_dofs, &bnd_dofs, &ke);
                }
                if alpha_c > 0.0 {
                    let ce: Vec<f64> = loc_g.iter().map(|&g| alpha_c * g).collect();
                    c_ibc_coo.push_block(&bnd_dofs, &bnd_dofs, &ce);
                }
                if alpha_k > 0.0 || alpha_c > 0.0 {
                    let kce: Vec<C> = loc_g.iter().map(|&g| c(alpha_k * g, k0_ref * alpha_c * g)).collect();
                    kc_ibc_coo.push_block(&bnd_dofs, &bnd_dofs, &kce);
                }
            }
        }
        if let Some(g_coo) = g_disp_coo {
            let g_csr = g_coo.to_csr();
            if g_csr.nnz() > 0 {
                dispersive_ibc_grams.push((bc_idx, g_csr));
            }
        }
    }

    let mut seen_jj_all = BTreeSet::new();
    let mut jj_tris = Vec::new();
    let mut k_jj_coo = Coo::new(n, n);
    let mut m_jj_coo = Coo::new(n, n);
    let mut jj_ports = Vec::with_capacity(jj_bcs.len());

    for (port_index, bc) in jj_bcs.iter().enumerate() {
        let mut port_tris = Vec::new();
        let mut seen_port = BTreeSet::new();
        for f in 0..mesh.n_facets() {
            if !bc.labels.contains(&mesh.facet_labels[f]) {
                continue;
            }
            let fv = mesh.facet(f);
            let key = sorted3(fv[0], fv[1], fv[2]);
            if seen_pec.contains(&key) || !seen_port.insert(key) {
                continue;
            }
            port_tris.push(key);
            if seen_jj_all.insert(key) {
                jj_tris.push(key);
            }
        }
        if port_tris.is_empty() {
            return Err(format!("lumped_jj '{}' has no active boundary triangles", bc.name));
        }

        // Compute consistent sheet normal n_hat across the port triangles (curved isoparametric when present)
        let mut n_acc = [0.0; 3];
        let mut n_ref: Option<[f64; 3]> = None;
        let mut port_verts = BTreeSet::new();
        for &tri in &port_tris {
            for v in tri {
                port_verts.insert(v);
            }
            let Some((area_t, n_t)) = curved_tri_area_and_normal(mesh, &face_to_cells, tri, false) else {
                continue;
            };
            let mut nr = [area_t * n_t[0], area_t * n_t[1], area_t * n_t[2]];
            if let Some(r) = n_ref {
                if dot3(nr, r) < 0.0 {
                    nr = [-nr[0], -nr[1], -nr[2]];
                }
            } else if norm3(nr) > 0.0 {
                n_ref = Some(nr);
            }
            n_acc[0] += nr[0];
            n_acc[1] += nr[1];
            n_acc[2] += nr[2];
        }
        let nl = norm3(n_acc);
        if nl <= 0.0 {
            return Err(format!("lumped_jj '{}' triangles have zero normal", bc.name));
        }
        let n_hat = [n_acc[0] / nl, n_acc[1] / nl, n_acc[2] / nl];

        // Orthonormal in-plane frame (d_hat, w_hat = n_hat x d_hat) preserving the sign of bc.direction
        let dn = dot3(bc.direction, n_hat);
        let d_proj =
            [bc.direction[0] - dn * n_hat[0], bc.direction[1] - dn * n_hat[1], bc.direction[2] - dn * n_hat[2]];
        let dl = norm3(d_proj);
        if dl <= 1e-12 {
            return Err(format!(
                "lumped_jj '{}': direction {:?} is normal to the sheet plane (normal {:?})",
                bc.name, bc.direction, n_hat
            ));
        }
        let d_hat = [d_proj[0] / dl, d_proj[1] / dl, d_proj[2] / dl];
        let w_raw = cross3(n_hat, d_hat);
        let wl = norm3(w_raw).max(1e-300);
        let w_hat = [w_raw[0] / wl, w_raw[1] / wl, w_raw[2] / wl];

        let (mut u_min, mut u_max) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut v_min, mut v_max) = (f64::INFINITY, f64::NEG_INFINITY);
        for &v in &port_verts {
            let p = pt3(mesh, v);
            let u = dot3(p, d_hat);
            let w = dot3(p, w_hat);
            u_min = u_min.min(u);
            u_max = u_max.max(u);
            v_min = v_min.min(w);
            v_max = v_max.max(w);
        }
        let length_m = (u_max - u_min).max(1e-15);
        let width_m = (v_max - v_min).max(1e-15);

        let inv_l_tot = jj_inv_l_tot(bc.l_j, bc.e_l_hz);
        let alpha_k = MU0 * inv_l_tot;
        let alpha_m = bc.c_j / EPS0;

        let mut b_full = vec![0.0; n];
        let mut dist_k_coo = Coo::new(n, n);
        let mut dist_m_coo = Coo::new(n, n);

        for &tri in &port_tris {
            face_sheet_map.insert(tri, SheetCellKind::Jj { port_index, d_hat, width_m });
            let (_, _, bnd_dofs, weights, psi_q) = eval_triangle_tangential_basis(mesh, ned, &geo, &face_to_cell, tri)?;
            let nb = bnd_dofs.len();
            let mut loc_dd = vec![0.0; nb * nb];
            for (q, &wq) in weights.iter().enumerate() {
                let pq = &psi_q[q];
                for a in 0..nb {
                    let pa_d = dot3(pq[a], d_hat);
                    b_full[bnd_dofs[a]] += (wq / width_m) * pa_d;
                    if bc.formulation == "distributed_sheet" {
                        for b in 0..nb {
                            let pb_d = dot3(pq[b], d_hat);
                            loc_dd[a * nb + b] += wq * (length_m / width_m) * pa_d * pb_d;
                        }
                    }
                }
            }
            if bc.formulation == "distributed_sheet" {
                if alpha_k > 0.0 {
                    let ke: Vec<f64> = loc_dd.iter().map(|&g| alpha_k * g).collect();
                    dist_k_coo.push_block(&bnd_dofs, &bnd_dofs, &ke);
                    k_jj_coo.push_block(&bnd_dofs, &bnd_dofs, &ke);
                }
                if alpha_m > 0.0 {
                    let me: Vec<f64> = loc_dd.iter().map(|&g| alpha_m * g).collect();
                    dist_m_coo.push_block(&bnd_dofs, &bnd_dofs, &me);
                    m_jj_coo.push_block(&bnd_dofs, &bnd_dofs, &me);
                }
            }
        }

        let (k_port_full, m_port_full) = if bc.formulation == "rank1" {
            let nz: Vec<(usize, f64)> = b_full.iter().copied().enumerate().filter(|&(_, v)| v.abs() > 0.0).collect();
            let mut pk = Coo::new(n, n);
            let mut pm = Coo::new(n, n);
            for &(r, br) in &nz {
                for &(cc, bc_val) in &nz {
                    let bb = br * bc_val;
                    if alpha_k > 0.0 {
                        pk.push(r, cc, alpha_k * bb);
                        k_jj_coo.push(r, cc, alpha_k * bb);
                    }
                    if alpha_m > 0.0 {
                        pm.push(r, cc, alpha_m * bb);
                        m_jj_coo.push(r, cc, alpha_m * bb);
                    }
                }
            }
            (pk.to_csr(), pm.to_csr())
        } else {
            (dist_k_coo.to_csr(), dist_m_coo.to_csr())
        };

        jj_ports.push(AssembledJjPort {
            bc: bc.clone(),
            d_hat,
            w_hat,
            n_hat,
            length_m,
            width_m,
            u_min,
            u_max,
            inv_l_tot,
            triangles: port_tris,
            b_full,
            b_red: Vec::new(),
            k_jj_red: k_port_full,
            m_jj_red: m_port_full,
        });
    }

    let mut cell_sheet = vec![None; mesh.n_cells()];
    if !face_sheet_map.is_empty() {
        for ci in 0..mesh.n_cells() {
            let v = mesh.cell(ci);
            for f in FACES {
                let key = sorted3(v[f[0]], v[f[1]], v[f[2]]);
                if let Some(&kind) = face_sheet_map.get(&key) {
                    cell_sheet[ci] = Some(kind);
                    break;
                }
            }
        }
    }

    Ok(IbcJjAssembly3D {
        pec_tris,
        ibc_tris,
        pert_ibc_tris,
        direct_ibc_labels,
        jj_tris,
        k_ibc_full: k_ibc_coo.to_csr(),
        c_ibc_full: c_ibc_coo.to_csr(),
        kc_ibc_full: kc_ibc_coo.to_csr(),
        k_jj_full: k_jj_coo.to_csr(),
        m_jj_full: m_jj_coo.to_csr(),
        jj_ports,
        cell_sheet,
        warnings,
        diag_warnings,
        dispersive_ibc_grams,
    })
}

/// Evaluates an imported electrostatic potential `pot` (`P1` vertex or `P2` vertex+edge-midpoint) on a 3D triangle `tri` at barycentric `l2`.
#[inline]
pub(crate) fn eval_potential_tri_3d(
    mesh: &Discretisation,
    tri: [u32; 3],
    l2: &[f64],
    pot: Option<&[f64]>,
) -> Option<f64> {
    let pot = pot?;
    let nv = mesh.n_points();
    if pot.len() < nv {
        return None;
    }
    let (v0, v1, v2) = (tri[0], tri[1], tri[2]);
    let (b0, b1, b2) = (l2[0], l2[1], l2[2]);
    let ne = mesh.n_edges();
    if pot.len() == nv + ne && ne > 0 {
        let e01 = mesh.edge_index(v0, v1);
        let e12 = mesh.edge_index(v1, v2);
        let e02 = mesh.edge_index(v0, v2);
        Some(
            b0 * (2.0 * b0 - 1.0) * pot[v0 as usize]
                + b1 * (2.0 * b1 - 1.0) * pot[v1 as usize]
                + b2 * (2.0 * b2 - 1.0) * pot[v2 as usize]
                + 4.0 * b0 * b1 * pot[nv + e01]
                + 4.0 * b1 * b2 * pot[nv + e12]
                + 4.0 * b0 * b2 * pot[nv + e02],
        )
    } else {
        Some(b0 * pot[v0 as usize] + b1 * pot[v1 as usize] + b2 * pot[v2 as usize])
    }
}

/// Evaluates an imported electrostatic potential `pot` (`P1` vertex or `P2` vertex+edge-midpoint) on a 2D mesh edge `(va, vb)` at `(l0, l1)`.
#[inline]
pub(crate) fn eval_potential_edge_2d(
    mesh: &Discretisation,
    va: u32,
    vb: u32,
    l0: f64,
    l1: f64,
    pot: Option<&[f64]>,
) -> Option<f64> {
    let pot = pot?;
    let nv = mesh.n_points();
    if pot.len() < nv {
        return None;
    }
    let ne = mesh.n_edges();
    if pot.len() == nv + ne && ne > 0 {
        let eid = mesh.edge_index(va, vb);
        Some(
            l0 * (2.0 * l0 - 1.0) * pot[va as usize]
                + l1 * (2.0 * l1 - 1.0) * pot[vb as usize]
                + 4.0 * l0 * l1 * pot[nv + eid],
        )
    } else {
        Some(l0 * pot[va as usize] + l1 * pot[vb as usize])
    }
}

/// Evaluates an imported scalar temperature field (`P2`, `P1`, or cellwise) or per-cell transferred temperature
/// on a 3D triangle `tri` at barycentric coordinates `l2`, without confusing cellwise arrays (`len == nc`) with vertex IDs.
#[inline]
pub(crate) fn eval_temp_tri_3d(
    mesh: &Discretisation,
    tri: [u32; 3],
    l2: &[f64],
    owner_cell: Option<usize>,
    temp: Option<&[f64]>,
    cell_temps: Option<&[f64]>,
) -> Option<f64> {
    let nv = mesh.n_points();
    let ne = mesh.n_edges();
    let nc = mesh.n_cells();
    if let Some(arr) = temp {
        if (ne > 0 && arr.len() == nv + ne) || arr.len() == nv {
            return eval_potential_tri_3d(mesh, tri, l2, Some(arr));
        }
        if arr.len() == nc {
            if let Some(ci) = owner_cell {
                return arr.get(ci).copied();
            }
        }
    }
    owner_cell.and_then(|ci| cell_temps.and_then(|ct| ct.get(ci).copied()))
}

/// Evaluates an imported scalar temperature field (`P2`, `P1`, or cellwise) or per-cell transferred temperature
/// on a 2D mesh edge `(va, vb)` at `(l0, l1)`.
#[inline]
pub(crate) fn eval_temp_edge_2d(
    mesh: &Discretisation,
    va: u32,
    vb: u32,
    l0: f64,
    l1: f64,
    owner_cell: Option<usize>,
    temp: Option<&[f64]>,
    cell_temps: Option<&[f64]>,
) -> Option<f64> {
    let nv = mesh.n_points();
    let ne = mesh.n_edges();
    let nc = mesh.n_cells();
    if let Some(arr) = temp {
        if (ne > 0 && arr.len() == nv + ne) || arr.len() == nv {
            return eval_potential_edge_2d(mesh, va, vb, l0, l1, Some(arr));
        }
        if arr.len() == nc {
            if let Some(ci) = owner_cell {
                return arr.get(ci).copied();
            }
        }
    }
    owner_cell.and_then(|ci| cell_temps.and_then(|ct| ct.get(ci).copied()))
}

/// Evaluates an imported scalar temperature field (nodal `nv` / `nv + ne` or cellwise `nc`) or per-cell
/// transferred temperature on a `MixedDiscretisation` facet with shape weights `fvals` and corner vertices `fv`.
#[inline]
pub(crate) fn eval_temp_facet_mixed(
    mesh: &MixedDiscretisation,
    fvals: &[f64],
    fv: &[u32],
    owner_cell: Option<usize>,
    temp: Option<&[f64]>,
    cell_temps: Option<&[f64]>,
) -> Option<f64> {
    let nv = mesh.n_points();
    let ne = mesh.n_edges();
    let nc = mesh.n_cells();
    if let Some(arr) = temp {
        if arr.len() == nv || (ne > 0 && arr.len() == nv + ne) {
            return Some(fvals.iter().zip(fv).map(|(&sh, &vid)| sh * arr[vid as usize]).sum::<f64>());
        }
        if arr.len() == nc {
            if let Some(ci) = owner_cell {
                return arr.get(ci).copied();
            }
        }
    }
    owner_cell.and_then(|ci| cell_temps.and_then(|ct| ct.get(ci).copied()))
}

/// Assembles penetrable 3D `sheet_2d` boundary/interface conditions (`ADR 137`) into an existing [`IbcJjAssembly3D`]:
/// $$a_{2\text{D}}(\mathbf{w}, \mathbf{E}) = +i\omega\mu_0 \int_{\Gamma_{2\text{D}}} \mathbf{w}_t \cdot (\boldsymbol{\sigma}_{2\text{D}}(\mathbf{x})\,\mathbf{E}_t)\,\mathrm{d}S.$$
/// Deduplicates interior/exterior facets by sorted vertex triple, leaves all Nédélec DOFs free (never added to `ibc_tris`
/// or `pec_tris`), and interpolates any imported electrostatic potential $V(\mathbf{x})$ at the 6-point Dunavant nodes.
/// Returns `Ok(has_non_symmetric)` where `has_non_symmetric` is true when $\sigma_{uv} \neq \sigma_{vu}$ ($B_0 \neq 0$).
pub fn assemble_sheet2d_3d(
    mesh: &Discretisation,
    ned: &Ned3,
    pec_labels: &[i32],
    sheet_bcs: &[Sheet2dBc],
    imported_potential: Option<&[f64]>,
    f0: f64,
    ij: &mut IbcJjAssembly3D,
) -> Result<bool, String> {
    assemble_sheet2d_3d_with_temp(mesh, ned, pec_labels, sheet_bcs, imported_potential, None, None, f0, ij)
}

/// Like [`assemble_sheet2d_3d`], also evaluating spatially varying `temperature_field` / `cell_temperatures` on `sheet_2d` facets.
#[allow(clippy::too_many_arguments)]
pub fn assemble_sheet2d_3d_with_temp(
    mesh: &Discretisation,
    ned: &Ned3,
    pec_labels: &[i32],
    sheet_bcs: &[Sheet2dBc],
    imported_potential: Option<&[f64]>,
    temperature_field: Option<&[f64]>,
    cell_temperatures: Option<&[f64]>,
    f0: f64,
    ij: &mut IbcJjAssembly3D,
) -> Result<bool, String> {
    if sheet_bcs.is_empty() {
        return Ok(false);
    }
    let n = ned.n_dofs();
    let geo = geometry(mesh);
    let face_to_cell = build_face_to_cell_3d(mesh);
    let quad2 = quad_rule(2, 4);

    let mut seen: BTreeSet<[u32; 3]> =
        ij.pec_tris.iter().chain(ij.ibc_tris.iter()).chain(ij.jj_tris.iter()).copied().collect();
    for pt in &ij.pert_ibc_tris {
        seen.insert(pt.tri);
    }
    for f in 0..mesh.n_facets() {
        if pec_labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            seen.insert(sorted3(fv[0], fv[1], fv[2]));
        }
    }

    let mut k_coo = Coo::new(n, n);
    let mut c_coo = Coo::new(n, n);
    let mut kc_coo = CCoo::new(n, n);
    let mut face_sheet_map: HashMap<[u32; 3], SheetCellKind> = HashMap::new();
    let mut has_non_symmetric = false;

    for bc in sheet_bcs {
        let f_eval = if bc.f_ref > 0.0 { bc.f_ref } else { f0 };
        let omega_ref = (2.0 * PI * f0).max(1.0);
        let k0_ref = omega_ref / C0;
        if bc.is_non_symmetric() {
            has_non_symmetric = true;
        }
        ij.direct_ibc_labels.extend(bc.labels.iter().copied());

        for f in 0..mesh.n_facets() {
            if !bc.labels.contains(&mesh.facet_labels[f]) {
                continue;
            }
            let fv = mesh.facet(f);
            let key = sorted3(fv[0], fv[1], fv[2]);
            if !seen.insert(key) {
                continue;
            }
            let (_, n_hat, bnd_dofs, weights, psi_q) =
                eval_triangle_tangential_basis(mesh, ned, &geo, &face_to_cell, key)?;
            let owner_cell = face_to_cell.get(&key).map(|&(ci, _)| ci);
            let (u_hat, v_hat, n_canon) = sheet2d_tangent_frame_3d(n_hat);
            let nb = bnd_dofs.len();
            let mut loc_k = vec![0.0_f64; nb * nb];
            let mut loc_c = vec![0.0_f64; nb * nb];
            let mut loc_kc = vec![c(0.0, 0.0); nb * nb];
            let mut sigma_rep = [[c(0.0, 0.0); 2]; 2];

            for (q, &wq) in weights.iter().enumerate() {
                let l2 = &quad2.lam[q];
                let local_v = eval_potential_tri_3d(mesh, key, l2, imported_potential);
                let local_t = eval_temp_tri_3d(mesh, key, l2, owner_cell, temperature_field, cell_temperatures);
                let sig = bc.eval_tensor_at(f_eval, local_t, local_v)?;
                if q == 0 {
                    sigma_rep = sig;
                }
                if (sig[0][1] - sig[1][0]).norm() > 1e-18 * (sig[0][0].norm() + sig[1][1].norm()).max(1e-30) {
                    has_non_symmetric = true;
                }

                // +i * omega_ref * mu_0 * sig_ab = (-omega_ref * mu_0 * Im(sig_ab)) + i * k0_ref * (mu_0 * c_0 * Re(sig_ab))
                let ak = [
                    [-omega_ref * MU0 * sig[0][0].im, -omega_ref * MU0 * sig[0][1].im],
                    [-omega_ref * MU0 * sig[1][0].im, -omega_ref * MU0 * sig[1][1].im],
                ];
                let ac = [
                    [MU0 * C0 * sig[0][0].re, MU0 * C0 * sig[0][1].re],
                    [MU0 * C0 * sig[1][0].re, MU0 * C0 * sig[1][1].re],
                ];

                let pq = &psi_q[q];
                for a in 0..nb {
                    let pa_u = dot3(pq[a], u_hat);
                    let pa_v = dot3(pq[a], v_hat);
                    for b in 0..nb {
                        let pb_u = dot3(pq[b], u_hat);
                        let pb_v = dot3(pq[b], v_hat);
                        let gk =
                            pa_u * (ak[0][0] * pb_u + ak[0][1] * pb_v) + pa_v * (ak[1][0] * pb_u + ak[1][1] * pb_v);
                        let gc =
                            pa_u * (ac[0][0] * pb_u + ac[0][1] * pb_v) + pa_v * (ac[1][0] * pb_u + ac[1][1] * pb_v);
                        loc_k[a * nb + b] += wq * gk;
                        loc_c[a * nb + b] += wq * gc;
                        loc_kc[a * nb + b] += c(wq * gk, k0_ref * wq * gc);
                    }
                }
            }

            face_sheet_map.insert(key, SheetCellKind::Sheet2D { sigma_2d: sigma_rep, u_hat, v_hat, n_hat: n_canon });
            k_coo.push_block(&bnd_dofs, &bnd_dofs, &loc_k);
            c_coo.push_block(&bnd_dofs, &bnd_dofs, &loc_c);
            kc_coo.push_block(&bnd_dofs, &bnd_dofs, &loc_kc);
        }
    }

    let k_sh = k_coo.to_csr();
    let c_sh = c_coo.to_csr();
    let kc_sh = kc_coo.to_csr();
    if k_sh.nnz() > 0 {
        ij.k_ibc_full = if ij.k_ibc_full.nnz() > 0 { ij.k_ibc_full.add_scaled(&k_sh, 1.0) } else { k_sh };
    }
    if c_sh.nnz() > 0 {
        ij.c_ibc_full = if ij.c_ibc_full.nnz() > 0 { ij.c_ibc_full.add_scaled(&c_sh, 1.0) } else { c_sh };
    }
    if kc_sh.nnz() > 0 {
        ij.kc_ibc_full = if ij.kc_ibc_full.nnz() > 0 { ij.kc_ibc_full.add_scaled(&kc_sh, c(1.0, 0.0)) } else { kc_sh };
    }
    if !face_sheet_map.is_empty() {
        for ci in 0..mesh.n_cells() {
            if ij.cell_sheet[ci].is_some() {
                continue;
            }
            let v = mesh.cell(ci);
            for f in FACES {
                let key = sorted3(v[f[0]], v[f[1]], v[f[2]]);
                if let Some(&kind) = face_sheet_map.get(&key) {
                    ij.cell_sheet[ci] = Some(kind);
                    break;
                }
            }
        }
    }
    Ok(has_non_symmetric)
}

/// Cached quadrature-point geometry and local field samples of one 3D `sheet_2d` facet for
/// complex driven assembly into `C_tot` (so both `Re(sigma)` and `Im(sigma)` scale by `i * omega * mu_0`).
#[derive(Clone, Debug)]
pub struct DrivenSheet2dFacet {
    pub bc_idx: usize,
    pub bnd_dofs: Vec<usize>,
    pub weights: Vec<f64>,
    pub p_uv_q: Vec<Vec<[f64; 2]>>,
    pub local_t: Vec<Option<f64>>,
    pub local_v: Vec<Option<f64>>,
}

/// Evaluates the complex driven `sheet_2d` damping matrix `C_sheet(freq_hz) = int mu_0 c_0 N_t^T sigma(f_eval) N_t dS`
/// on pre-extracted simplex or mixed facets. Every `(nb x nb)` block is pushed unconditionally so
/// the CSR sparsity pattern stays invariant across frequency sweeps.
pub fn eval_sheet2d_driven_c_full(
    n: usize,
    sheet_bcs: &[Sheet2dBc],
    facets: &[DrivenSheet2dFacet],
    freq_hz: f64,
) -> Result<(CCsr, bool), String> {
    let mut c_coo = CCoo::new(n, n);
    let mut has_non_symmetric = sheet_bcs.iter().any(Sheet2dBc::is_non_symmetric);
    let mu0_c0 = MU0 * C0;
    for fc in facets {
        let bc = &sheet_bcs[fc.bc_idx];
        let f_eval = if bc.f_ref > 0.0 { bc.f_ref } else { freq_hz };
        let nb = fc.bnd_dofs.len();
        let mut loc_c = vec![c(0.0, 0.0); nb * nb];
        for (q, &wq) in fc.weights.iter().enumerate() {
            let sig = bc.eval_tensor_at(f_eval, fc.local_t[q], fc.local_v[q])?;
            if (sig[0][1] - sig[1][0]).norm() > 1e-18 * (sig[0][0].norm() + sig[1][1].norm()).max(1e-30) {
                has_non_symmetric = true;
            }
            let c00 = sig[0][0] * mu0_c0;
            let c01 = sig[0][1] * mu0_c0;
            let c10 = sig[1][0] * mu0_c0;
            let c11 = sig[1][1] * mu0_c0;
            let pq = &fc.p_uv_q[q];
            for a in 0..nb {
                let [au, av] = pq[a];
                for b in 0..nb {
                    let [bu, bv] = pq[b];
                    loc_c[a * nb + b] += (c00 * (au * bu) + c01 * (au * bv) + c10 * (av * bu) + c11 * (av * bv)) * wq;
                }
            }
        }
        c_coo.push_block(&fc.bnd_dofs, &fc.bnd_dofs, &loc_c);
    }
    Ok((c_coo.to_csr(), has_non_symmetric))
}

/// Extracts `sheet_2d` facets on a 3D simplex `Discretisation` and assembles `C_sheet(f0)` (`CCsr`)
/// for `driven` frequency sweeps, updating `ij.direct_ibc_labels` and `ij.cell_sheet`.
#[allow(clippy::too_many_arguments)]
pub fn assemble_sheet2d_driven_3d_with_temp(
    mesh: &Discretisation,
    ned: &Ned3,
    pec_labels: &[i32],
    sheet_bcs: &[Sheet2dBc],
    imported_potential: Option<&[f64]>,
    temperature_field: Option<&[f64]>,
    cell_temperatures: Option<&[f64]>,
    f0: f64,
    ij: &mut IbcJjAssembly3D,
) -> Result<(CCsr, Vec<DrivenSheet2dFacet>, bool), String> {
    if sheet_bcs.is_empty() {
        return Ok((CCsr::zeros(ned.n_dofs(), ned.n_dofs()), Vec::new(), false));
    }
    let n = ned.n_dofs();
    let geo = geometry(mesh);
    let face_to_cell = build_face_to_cell_3d(mesh);
    let quad2 = quad_rule(2, 4);

    let mut seen: BTreeSet<[u32; 3]> =
        ij.pec_tris.iter().chain(ij.ibc_tris.iter()).chain(ij.jj_tris.iter()).copied().collect();
    for pt in &ij.pert_ibc_tris {
        seen.insert(pt.tri);
    }
    for f in 0..mesh.n_facets() {
        if pec_labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            seen.insert(sorted3(fv[0], fv[1], fv[2]));
        }
    }

    let mut facets = Vec::new();
    let mut face_sheet_map: HashMap<[u32; 3], SheetCellKind> = HashMap::new();
    for (bc_idx, bc) in sheet_bcs.iter().enumerate() {
        ij.direct_ibc_labels.extend(bc.labels.iter().copied());
        let f_eval = if bc.f_ref > 0.0 { bc.f_ref } else { f0 };
        for f in 0..mesh.n_facets() {
            if !bc.labels.contains(&mesh.facet_labels[f]) {
                continue;
            }
            let fv = mesh.facet(f);
            let key = sorted3(fv[0], fv[1], fv[2]);
            if !seen.insert(key) {
                continue;
            }
            let (_, n_hat, bnd_dofs, weights, psi_q) =
                eval_triangle_tangential_basis(mesh, ned, &geo, &face_to_cell, key)?;
            let owner_cell = face_to_cell.get(&key).map(|&(ci, _)| ci);
            let (u_hat, v_hat, n_canon) = sheet2d_tangent_frame_3d(n_hat);
            let mut p_uv_q = Vec::with_capacity(weights.len());
            let mut local_t_vec = Vec::with_capacity(weights.len());
            let mut local_v_vec = Vec::with_capacity(weights.len());
            for (q, _) in weights.iter().enumerate() {
                let l2 = &quad2.lam[q];
                local_v_vec.push(eval_potential_tri_3d(mesh, key, l2, imported_potential));
                local_t_vec.push(eval_temp_tri_3d(mesh, key, l2, owner_cell, temperature_field, cell_temperatures));
                p_uv_q.push(psi_q[q].iter().map(|&p| [dot3(p, u_hat), dot3(p, v_hat)]).collect());
            }
            let sigma_rep = if !weights.is_empty() {
                bc.eval_tensor_at(f_eval, local_t_vec[0], local_v_vec[0])?
            } else {
                [[c(0.0, 0.0); 2]; 2]
            };
            face_sheet_map.insert(key, SheetCellKind::Sheet2D { sigma_2d: sigma_rep, u_hat, v_hat, n_hat: n_canon });
            facets.push(DrivenSheet2dFacet {
                bc_idx,
                bnd_dofs,
                weights,
                p_uv_q,
                local_t: local_t_vec,
                local_v: local_v_vec,
            });
        }
    }

    if !face_sheet_map.is_empty() {
        for ci in 0..mesh.n_cells() {
            if ij.cell_sheet[ci].is_some() {
                continue;
            }
            let v = mesh.cell(ci);
            for f in FACES {
                let key = sorted3(v[f[0]], v[f[1]], v[f[2]]);
                if let Some(&kind) = face_sheet_map.get(&key) {
                    ij.cell_sheet[ci] = Some(kind);
                    break;
                }
            }
        }
    }

    let (c_sh, has_non_symmetric) = eval_sheet2d_driven_c_full(n, sheet_bcs, &facets, f0)?;
    Ok((c_sh, facets, has_non_symmetric))
}

/// Real congruence transform `P^H A P` for a real matrix `A` under a periodic/Dirichlet reduction `red`.
pub fn reduce_real_csr(red: &femcore::periodic::Reduction, pmat: &CCsr, a: &RCsr) -> RCsr {
    if a.nnz() == 0 {
        return RCsr::zeros(red.n_reduced(), red.n_reduced());
    }
    femcore::periodic::congruence(pmat, &a.to_complex()).real_part()
}

/// Restricts a full real load vector `b_full` (`n`) to the reduced space `b_red = P^T b_full` (`nred`).
pub fn reduce_real_vec(red: &femcore::periodic::Reduction, b_full: &[f64]) -> Vec<f64> {
    let mut b_red = vec![0.0; red.n_reduced()];
    for (i, &val) in b_full.iter().enumerate() {
        let r = red.index_of[i];
        if r != usize::MAX && val != 0.0 {
            b_red[r] += red.ratio[i].re * val;
        }
    }
    b_red
}

/// Computes iterative symmetric Ruiz diagonal scaling factors `d` on `|K| + sigma |M|`,
/// returning `(d, K' = D K D, M' = D M D, G' = D^-1 G, G'^H)`.
///
/// Note on nullspace consistency: since `K G = 0` and `K' = D K D`, the nullspace of `K'` is
/// `G' = D^-1 G` (`K' G' = D K D D^-1 G = D K G = 0`), and `G'^H M' G' = G^H M G`.
pub fn ruiz_equilibrate(kc: &CCsr, mc: &CCsr, g_red: &CCsr, sigma: f64) -> (Vec<f64>, CCsr, CCsr, CCsr, CCsr) {
    let n = kc.nrows();
    let mut d = vec![1.0_f64; n];
    let sig = sigma.abs().max(1.0);
    for _ in 0..8 {
        let mut rmax = vec![0.0_f64; n];
        for i in 0..n {
            let di = d[i];
            let mut m = 0.0_f64;
            let (ck, vk) = kc.row(i);
            for (&j, &v) in ck.iter().zip(vk) {
                m = m.max(di * v.norm() * d[j as usize]);
            }
            let (cm, vm) = mc.row(i);
            for (&j, &v) in cm.iter().zip(vm) {
                m = m.max(di * sig * v.norm() * d[j as usize]);
            }
            rmax[i] = m;
        }
        for i in 0..n {
            if rmax[i] > 1e-300 {
                d[i] = (d[i] / rmax[i].sqrt()).clamp(1e-14, 1e14);
            }
        }
    }

    let scale_sym = |mat: &CCsr| -> CCsr {
        let mut out = mat.clone();
        for i in 0..n {
            let di = d[i];
            let range = out.row_range(i);
            let cols: Vec<u32> = out.indices()[range.clone()].to_vec();
            let vals = &mut out.values_mut()[range];
            for (v, &col) in vals.iter_mut().zip(&cols) {
                *v *= di * d[col as usize];
            }
        }
        out
    };

    let kc_scaled = scale_sym(kc);
    let mc_scaled = scale_sym(mc);

    let mut g_scaled = g_red.clone();
    for i in 0..g_scaled.nrows() {
        let inv_di = 1.0 / d[i];
        let range = g_scaled.row_range(i);
        for v in &mut g_scaled.values_mut()[range] {
            *v *= inv_di;
        }
    }
    let gh_scaled = femcore::periodic::ccsr_adjoint(&g_scaled);
    (d, kc_scaled, mc_scaled, g_scaled, gh_scaled)
}

#[inline]
fn ccsr_quad_form_compensated(mat: &CCsr, x: &[C]) -> C {
    let two_sum = |a: f64, b: f64| -> (f64, f64) {
        let s = a + b;
        let v = s - a;
        (s, (a - (s - v)) + (b - v))
    };
    let two_prod = |a: f64, b: f64| -> (f64, f64) {
        let p = a * b;
        (p, a.mul_add(b, -p))
    };
    let add_acc = |hi: &mut f64, lo: &mut f64, a: f64, b: f64| {
        let (p, pe) = two_prod(a, b);
        let (s, se) = two_sum(*hi, p);
        *hi = s;
        *lo += se + pe;
    };
    let (mut re_hi, mut re_lo) = (0.0_f64, 0.0_f64);
    let (mut im_hi, mut im_lo) = (0.0_f64, 0.0_f64);
    for i in 0..mat.nrows() {
        let xi = x[i];
        let (cols, vals) = mat.row(i);
        let (mut r_re_hi, mut r_re_lo) = (0.0_f64, 0.0_f64);
        let (mut r_im_hi, mut r_im_lo) = (0.0_f64, 0.0_f64);
        for (&col, &v) in cols.iter().zip(vals) {
            let xc = x[col as usize];
            add_acc(&mut r_re_hi, &mut r_re_lo, v.re, xc.re);
            add_acc(&mut r_re_hi, &mut r_re_lo, -v.im, xc.im);
            add_acc(&mut r_im_hi, &mut r_im_lo, v.re, xc.im);
            add_acc(&mut r_im_hi, &mut r_im_lo, v.im, xc.re);
        }
        let rr = r_re_hi + r_re_lo;
        let ri = r_im_hi + r_im_lo;
        // xi.conj() * (rr + i ri) = (xi.re * rr + xi.im * ri) + i (xi.re * ri - xi.im * rr)
        add_acc(&mut re_hi, &mut re_lo, xi.re, rr);
        add_acc(&mut re_hi, &mut re_lo, xi.im, ri);
        add_acc(&mut im_hi, &mut im_lo, xi.re, ri);
        add_acc(&mut im_hi, &mut im_lo, -xi.im, rr);
    }
    c(re_hi + re_lo, im_hi + im_lo)
}

/// Unscales a Ruiz-equilibrated eigenvector `x = D y` and computes its exact Rayleigh-quotient
/// complex frequency `f = (c_0 / (2 pi)) sqrt((x^H K x) / (x^H M x))` on the unscaled matrices `(kc, mc)`.
pub fn ruiz_unscale_and_rayleigh(d: &[f64], y: &[C], kc: &CCsr, mc: &CCsr) -> (Vec<C>, C) {
    let x: Vec<C> = y.iter().zip(d).map(|(&yi, &di)| yi * di).collect();
    let num = ccsr_quad_form_compensated(kc, &x);
    let den = ccsr_quad_form_compensated(mc, &x);
    let lam = if den.norm() > 1e-300 { num / den } else { c(0.0, 0.0) };
    let mut f = lam.sqrt() * (C0 / (2.0 * PI));
    if f.re < 0.0 {
        f = -f;
    }
    (x, f)
}

/// Unscales a Ruiz-equilibrated eigenvector `x = D y` and evaluates the mode-exact damped Rayleigh quotient
/// `k_R^2 = (x^H K_no_damp x) / (x^H M x)` and `gamma_C = (x^H C_damp x) / (x^H M x)`, returning
/// `f = (c_0 / (2 pi)) sqrt(k_R^2 + i k_R gamma_C)` so `Q_m = k_R / gamma_C` and `kappa_m / (2 pi) = (c_0 / (2 pi)) gamma_C`
/// are independent of `f_ref`/`f_search` and preserve `Re(k_0^2) = k_R^2` energy equipartition.
pub fn ruiz_unscale_and_rayleigh_damped(
    d: &[f64],
    y: &[C],
    kc_no_damp: &CCsr,
    c_damp: &RCsr,
    mc: &CCsr,
) -> (Vec<C>, C) {
    let x: Vec<C> = y.iter().zip(d).map(|(&yi, &di)| yi * di).collect();
    let num_k = ccsr_quad_form_compensated(kc_no_damp, &x);
    let den = ccsr_quad_form_compensated(mc, &x);
    if den.norm() <= 1e-300 {
        return (x, c(0.0, 0.0));
    }
    let q_k = num_k / den;
    let lam = if c_damp.nnz() > 0 {
        let mut num_c = c(0.0, 0.0);
        for i in 0..c_damp.nrows() {
            let xi_conj = x[i].conj();
            let (cols, vals) = c_damp.row(i);
            let mut rs = c(0.0, 0.0);
            for (&col, &v) in cols.iter().zip(vals) {
                rs += x[col as usize] * v;
            }
            num_c += xi_conj * rs;
        }
        let gamma_c = num_c / den;
        let k_r = q_k.re.max(0.0).sqrt();
        // Overdamped non-oscillatory RC relaxation pole (gamma_c > 2 k_r, e.g. floating feedline on lumped_port):
        // its exact QEP root k_0^2 - i gamma_c k_0 - k_r^2 = 0 is purely imaginary (Re(f) = 0).
        if gamma_c.re > 2.0 * k_r && q_k.im.abs() <= 1e-6 * q_k.re.abs().max(1.0) {
            let disc = (gamma_c.re * gamma_c.re - 4.0 * q_k.re.max(0.0)).max(0.0).sqrt();
            let k_im = 0.5 * (gamma_c.re + disc);
            return (x, c(0.0, k_im * (C0 / (2.0 * PI))));
        }
        q_k + c(0.0, 1.0) * (gamma_c * k_r)
    } else {
        q_k
    };
    let mut f = lam.sqrt() * (C0 / (2.0 * PI));
    if f.re < 0.0 {
        f = -f;
    }
    (x, f)
}

// ------------------------------------------------------------------ 2D PEC and surface_impedance assembly

/// Builds a map from each sorted 1D edge `(v0, v1)` in a 2D triangular mesh to one adjacent triangle `ci`
/// and its 2 local vertex indices `[la, lb]` in `0..3`.
fn build_edge_to_cell_2d(mesh: &Discretisation) -> HashMap<(u32, u32), (usize, [usize; 2])> {
    let mut map = HashMap::with_capacity(mesh.n_edges());
    for ci in 0..mesh.n_cells() {
        let v = mesh.cell(ci);
        for [la, lb] in [[0, 1], [1, 2], [0, 2]] {
            let key = (v[la].min(v[lb]), v[la].max(v[lb]));
            map.entry(key).or_insert((ci, [la, lb]));
        }
    }
    map
}

/// Collects PEC boundary edge indices `be` and vertex indices `bn` for a 2D mesh, honoring explicit `pec`
/// facets and excluding `surface_impedance` and `pmc` facets from exterior default PEC walls.
pub fn pec_edges_and_nodes_2d(
    mesh: &Discretisation,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    pmc_labels: &[i32],
) -> (Vec<usize>, Vec<usize>) {
    let exterior = mesh.exterior_facets();
    let ibc_labels: Vec<i32> = ibc_bcs.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let is_pec_facet = |f: usize| -> bool {
        let l = mesh.facet_labels[f];
        pec_labels.contains(&l) || (exterior[f] && !ibc_labels.contains(&l) && !pmc_labels.contains(&l))
    };
    let mut be: Vec<usize> = (0..mesh.n_facets())
        .filter(|&f| is_pec_facet(f))
        .map(|f| mesh.edge_index(mesh.facet(f)[0], mesh.facet(f)[1]))
        .collect();
    be.sort_unstable();
    be.dedup();
    let mut bn: Vec<usize> = (0..mesh.n_facets())
        .filter(|&f| is_pec_facet(f))
        .flat_map(|f| mesh.facet(f).iter().map(|&v| v as usize).collect::<Vec<_>>())
        .collect();
    bn.sort_unstable();
    bn.dedup();
    (be, bn)
}

/// Assembles 2D `surface_impedance` contributions into `(a_coo, b_coo)` for `modes` / `modes_complex`.
/// In the 2D mixed waveguide formulation:
/// - `A_{ee} = S - k0^2 T_e` gets `+(mu_0 / L_eff + i k0 mu_0 c0 G_eff) int_gamma (w_a . tau)(w_b . tau) dl`,
/// - `B_{phi,phi} = K_p - k0^2 T_p` gets `+(mu_0 / L_eff + i k0 mu_0 c0 G_eff) int_gamma phi_a phi_b dl`.
pub fn add_ibc_2d_waveguide(
    mesh: &Discretisation,
    order: usize,
    freq: f64,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    a_coo: &mut CCoo,
    b_coo: &mut CCoo,
) -> Result<(), String> {
    if ibc_bcs.is_empty() {
        return Ok(());
    }
    let geo = geometry(mesh);
    let cd = cell_data(mesh, order);
    let net = cd.net;
    let nl = mesh.nloc(order);
    let nloc_e = if order == 1 { 3 } else { 8 };
    let rule = facet_rule(1);
    let edge_to_cell = build_edge_to_cell_2d(mesh);

    let mut seen_pec = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        if pec_labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            seen_pec.insert((fv[0].min(fv[1]), fv[0].max(fv[1])));
        }
    }

    let mut seen_ibc = BTreeSet::new();
    let mut w = vec![[0.0; 2]; nloc_e];
    let mut curl = vec![0.0; nloc_e];
    let mut pd = Vec::new();

    for bc in ibc_bcs {
        let f_ref = if bc.f_ref > 0.0 { bc.f_ref } else { freq };
        let omega_ref = 2.0 * PI * f_ref;
        let k0_ref = omega_ref / C0;
        let (r_s, l_k_sq) = bc.eval_zs_at(f_ref);
        let (inv_l_eff, g_eff) = ibc_parallel_params(r_s, l_k_sq, omega_ref);
        let alpha = c(MU0 * inv_l_eff, k0_ref * MU0 * C0 * g_eff);
        if alpha.norm() == 0.0 {
            continue;
        }

        for f in 0..mesh.n_facets() {
            if !bc.labels.contains(&mesh.facet_labels[f]) {
                continue;
            }
            let fv = mesh.facet(f);
            let key = (fv[0].min(fv[1]), fv[0].max(fv[1]));
            if seen_pec.contains(&key) || !seen_ibc.insert(key) {
                continue;
            }
            let &(ci, [la, lb]) = edge_to_cell
                .get(&key)
                .ok_or_else(|| format!("1D facet {:?} is not an edge of any 2D triangle", key))?;
            let (p0, p1) = (mesh.point(fv[0] as usize), mesh.point(fv[1] as usize));
            let dx = p1[0] - p0[0];
            let dy = p1[1] - p0[1];
            let len = dx.hypot(dy);
            if len <= 0.0 {
                continue;
            }
            let tau = [dx / len, dy / len];
            let g = tri_g(&geo, ci);
            mesh.cell_dofs(ci, order, &mut pd);
            let rows_e = &cd.gdofs[ci];
            let cols_p: Vec<usize> = pd.iter().map(|&p| net + p).collect();

            let mut ke_e = vec![c(0.0, 0.0); nloc_e * nloc_e];
            let mut ke_p = vec![c(0.0, 0.0); nl * nl];
            for (q, l1) in rule.lam.iter().enumerate() {
                let mut l2 = [0.0; 3];
                l2[la] = l1[0];
                l2[lb] = l1[1];
                edge_basis(&l2, &g, &cd.sign[ci], order, &mut w, &mut curl);
                let (nv, _) = shape(&l2, order);
                let wq = rule.w[q] * len;
                for s in 0..nloc_e {
                    let ws_t = w[s][0] * tau[0] + w[s][1] * tau[1];
                    for t in 0..nloc_e {
                        let wt_t = w[t][0] * tau[0] + w[t][1] * tau[1];
                        ke_e[s * nloc_e + t] += alpha * (wq * ws_t * wt_t);
                    }
                }
                for a in 0..nl {
                    for b in 0..nl {
                        ke_p[a * nl + b] += alpha * (wq * nv[a] * nv[b]);
                    }
                }
            }
            a_coo.push_block(rows_e, rows_e, &ke_e);
            b_coo.push_block(&cols_p, &cols_p, &ke_p);
        }
    }
    Ok(())
}

/// Assembles 2D cylindrical asymptotic outer Robin boundary terms (`du/dn + (r . n / (2 r^2)) u = 0`)
/// into `(a_coo, b_coo)` for `modes` / `modes_complex` (`PCB-A-4`).
pub fn add_open_2d_waveguide(
    mesh: &Discretisation,
    order: usize,
    pec_labels: &[i32],
    open_bcs: &[OpenBc],
    mu_r: Option<&[f64]>,
    a_coo: &mut CCoo,
    b_coo: &mut CCoo,
) -> Result<(), String> {
    if open_bcs.is_empty() {
        return Ok(());
    }
    let geo = geometry(mesh);
    let cd = cell_data(mesh, order);
    let net = cd.net;
    let nl = mesh.nloc(order);
    let nloc_e = if order == 1 { 3 } else { 8 };
    let rule = facet_rule(1);
    let edge_to_cell = build_edge_to_cell_2d(mesh);
    let (lo, hi) = mesh.bbox();
    let default_origin = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.0];

    let mut seen_pec = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        if pec_labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            seen_pec.insert((fv[0].min(fv[1]), fv[0].max(fv[1])));
        }
    }

    let mut seen_open = BTreeSet::new();
    let mut matched_facets = 0usize;
    let mut positive_facets = 0usize;
    let mut w = vec![[0.0; 2]; nloc_e];
    let mut curl = vec![0.0; nloc_e];
    let mut pd = Vec::new();

    for bc in open_bcs {
        let r0 = bc.origin.unwrap_or(default_origin);
        for f in 0..mesh.n_facets() {
            if !bc.labels.contains(&mesh.facet_labels[f]) {
                continue;
            }
            let fv = mesh.facet(f);
            let key = (fv[0].min(fv[1]), fv[0].max(fv[1]));
            if seen_pec.contains(&key) || !seen_open.insert(key) {
                continue;
            }
            matched_facets += 1;
            let &(ci, [la, lb]) = edge_to_cell
                .get(&key)
                .ok_or_else(|| format!("1D facet {:?} is not an edge of any 2D triangle", key))?;
            let (p0, p1) = (mesh.point(fv[0] as usize), mesh.point(fv[1] as usize));
            let dx = p1[0] - p0[0];
            let dy = p1[1] - p0[1];
            let len = dx.hypot(dy);
            if len <= 0.0 {
                continue;
            }
            let tau = [dx / len, dy / len];
            let lc = 3 - la - lb;
            let p_opp = mesh.point(mesh.cell(ci)[lc] as usize);
            let p_mid = [0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1])];
            let mut n_hat = [-tau[1], tau[0]];
            if (p_mid[0] - p_opp[0]) * n_hat[0] + (p_mid[1] - p_opp[1]) * n_hat[1] < 0.0 {
                n_hat = [-n_hat[0], -n_hat[1]];
            }
            let inv_mu = mu_r.map_or(1.0, |m| 1.0 / m[ci]);
            let g = tri_g(&geo, ci);
            mesh.cell_dofs(ci, order, &mut pd);
            let rows_e = &cd.gdofs[ci];
            let cols_p: Vec<usize> = pd.iter().map(|&p| net + p).collect();

            let mut ke_e = vec![c(0.0, 0.0); nloc_e * nloc_e];
            let mut ke_p = vec![c(0.0, 0.0); nl * nl];
            let mut facet_pos = false;
            for (q, l1) in rule.lam.iter().enumerate() {
                let xq = [l1[0] * p0[0] + l1[1] * p1[0], l1[0] * p0[1] + l1[1] * p1[1]];
                let rx = xq[0] - r0[0];
                let ry = xq[1] - r0[1];
                let r2 = rx * rx + ry * ry;
                if r2 <= 1e-24 * len * len {
                    return Err("open boundary origin coincides with an open boundary facet".into());
                }
                let r_dot_n = (rx * n_hat[0] + ry * n_hat[1]).max(0.0);
                let alpha = inv_mu * 0.5 * (r_dot_n / r2);
                if alpha <= 0.0 {
                    continue;
                }
                facet_pos = true;
                let mut l2 = [0.0; 3];
                l2[la] = l1[0];
                l2[lb] = l1[1];
                edge_basis(&l2, &g, &cd.sign[ci], order, &mut w, &mut curl);
                let (nv, _) = shape(&l2, order);
                let w_alpha = c(alpha * rule.w[q] * len, 0.0);
                for s in 0..nloc_e {
                    let ws_t = w[s][0] * tau[0] + w[s][1] * tau[1];
                    for t in 0..nloc_e {
                        let wt_t = w[t][0] * tau[0] + w[t][1] * tau[1];
                        ke_e[s * nloc_e + t] += w_alpha * (ws_t * wt_t);
                    }
                }
                for a in 0..nl {
                    for b in 0..nl {
                        ke_p[a * nl + b] += w_alpha * (nv[a] * nv[b]);
                    }
                }
            }
            if facet_pos {
                positive_facets += 1;
                a_coo.push_block(rows_e, rows_e, &ke_e);
                b_coo.push_block(&cols_p, &cols_p, &ke_p);
            }
        }
    }
    if matched_facets > 0 && positive_facets == 0 {
        return Err("open boundary origin produced zero outward Robin weight on all open boundary facets".into());
    }
    Ok(())
}

/// Assembles 2D `surface_impedance` contributions into `a_coo` for `axisymmetric_modes` (`(r, z)` half-plane).
pub fn add_ibc_2d_axisym(
    mesh: &Discretisation,
    order: usize,
    f_search: f64,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    a_coo: &mut CCoo,
) -> Result<(), String> {
    if ibc_bcs.is_empty() {
        return Ok(());
    }
    let geo = geometry(mesh);
    let cd = cell_data(mesh, order);
    let net = cd.net;
    let nl = mesh.nloc(order);
    let nloc_e = if order == 1 { 3 } else { 8 };
    let rule = facet_rule(1);
    let edge_to_cell = build_edge_to_cell_2d(mesh);

    let mut seen_pec = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        if pec_labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            seen_pec.insert((fv[0].min(fv[1]), fv[0].max(fv[1])));
        }
    }

    let mut seen_ibc = BTreeSet::new();
    let mut w = vec![[0.0; 2]; nloc_e];
    let mut curl = vec![0.0; nloc_e];
    let mut pd = Vec::new();

    for bc in ibc_bcs {
        let f_ref = if bc.f_ref > 0.0 { bc.f_ref } else { f_search };
        let omega_ref = 2.0 * PI * f_ref;
        let k0_ref = omega_ref / C0;
        let (r_s, l_k_sq) = bc.eval_zs_at(f_ref);
        let (inv_l_eff, g_eff) = ibc_parallel_params(r_s, l_k_sq, omega_ref);
        let alpha = c(MU0 * inv_l_eff, k0_ref * MU0 * C0 * g_eff);
        if alpha.norm() == 0.0 {
            continue;
        }

        for f in 0..mesh.n_facets() {
            if !bc.labels.contains(&mesh.facet_labels[f]) {
                continue;
            }
            let fv = mesh.facet(f);
            let key = (fv[0].min(fv[1]), fv[0].max(fv[1]));
            if seen_pec.contains(&key) || !seen_ibc.insert(key) {
                continue;
            }
            let &(ci, [la, lb]) = edge_to_cell
                .get(&key)
                .ok_or_else(|| format!("1D facet {:?} is not an edge of any 2D triangle", key))?;
            let (p0, p1) = (mesh.point(fv[0] as usize), mesh.point(fv[1] as usize));
            let dx = p1[0] - p0[0];
            let dy = p1[1] - p0[1];
            let len = dx.hypot(dy);
            if len <= 0.0 {
                continue;
            }
            let tau = [dx / len, dy / len];
            let g = tri_g(&geo, ci);
            mesh.cell_dofs(ci, order, &mut pd);
            let rows_e = &cd.gdofs[ci];
            let cols_p: Vec<usize> = pd.iter().map(|&p| net + p).collect();
            let v_cell = mesh.cell(ci);

            let mut ke_e = vec![c(0.0, 0.0); nloc_e * nloc_e];
            let mut ke_p = vec![c(0.0, 0.0); nl * nl];
            for (q, l1) in rule.lam.iter().enumerate() {
                let mut l2 = [0.0; 3];
                l2[la] = l1[0];
                l2[lb] = l1[1];
                let r: f64 = (0..3).map(|k| l2[k] * mesh.point(v_cell[k] as usize)[0]).sum();
                edge_basis(&l2, &g, &cd.sign[ci], order, &mut w, &mut curl);
                let (nv, _) = shape(&l2, order);
                let wr = rule.w[q] * len * r;
                let w_inv_r = if r > 1e-30 { rule.w[q] * len / r } else { 0.0 };
                for s in 0..nloc_e {
                    let ws_t = w[s][0] * tau[0] + w[s][1] * tau[1];
                    for t in 0..nloc_e {
                        let wt_t = w[t][0] * tau[0] + w[t][1] * tau[1];
                        ke_e[s * nloc_e + t] += alpha * (wr * ws_t * wt_t);
                    }
                }
                for a in 0..nl {
                    for b in 0..nl {
                        ke_p[a * nl + b] += alpha * (w_inv_r * nv[a] * nv[b]);
                    }
                }
            }
            a_coo.push_block(rows_e, rows_e, &ke_e);
            a_coo.push_block(&cols_p, &cols_p, &ke_p);
        }
    }
    Ok(())
}

pub(crate) fn collect_sheet2d_edges_2d_simplex(
    mesh: &Discretisation,
    bc: &Sheet2dBc,
    seen: &mut BTreeSet<(u32, u32)>,
) -> Vec<(u32, u32)> {
    let mut out = Vec::new();
    for f in 0..mesh.n_facets() {
        if bc.labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            let key = (fv[0].min(fv[1]), fv[0].max(fv[1]));
            if seen.insert(key) {
                out.push(key);
            }
        }
    }
    if !bc.interface_domains.is_empty() {
        let mut edge_doms: BTreeMap<(u32, u32), Vec<i32>> = BTreeMap::new();
        for ci in 0..mesh.n_cells() {
            let cv = mesh.cell(ci);
            let dom = mesh.cell_labels[ci];
            for (a, b) in [(cv[0], cv[1]), (cv[1], cv[2]), (cv[2], cv[0])] {
                edge_doms.entry((a.min(b), a.max(b))).or_default().push(dom);
            }
        }
        for (key, doms) in edge_doms {
            if doms.len() == 2 {
                let (d0, d1) = (doms[0], doms[1]);
                let matches = bc
                    .interface_domains
                    .iter()
                    .any(|(da, db)| (da.contains(&d0) && db.contains(&d1)) || (da.contains(&d1) && db.contains(&d0)));
                if matches && seen.insert(key) {
                    out.push(key);
                }
            }
        }
    }
    out
}

pub(crate) fn collect_sheet2d_edges_2d_mixed(
    mesh: &MixedDiscretisation,
    bc: &Sheet2dBc,
    seen: &mut BTreeSet<(u32, u32)>,
) -> Vec<(u32, u32)> {
    let mut out = Vec::new();
    for f in 0..mesh.n_facets() {
        if bc.labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            let key = (fv[0].min(fv[1]), fv[0].max(fv[1]));
            if seen.insert(key) {
                out.push(key);
            }
        }
    }
    if !bc.interface_domains.is_empty() {
        let mut edge_doms: BTreeMap<(u32, u32), Vec<i32>> = BTreeMap::new();
        for ci in 0..mesh.n_cells() {
            let cv = mesh.cell(ci);
            let dom = mesh.cell_labels[ci];
            let le: &[(usize, usize)] = match mesh.cell_type(ci) {
                CellType::Tri => &TRI_EDGES,
                CellType::Quad => &QUAD_EDGES,
                _ => &[],
            };
            for &(i, j) in le {
                let (a, b) = (cv[i], cv[j]);
                edge_doms.entry((a.min(b), a.max(b))).or_default().push(dom);
            }
        }
        for (key, doms) in edge_doms {
            if doms.len() == 2 {
                let (d0, d1) = (doms[0], doms[1]);
                let matches = bc
                    .interface_domains
                    .iter()
                    .any(|(da, db)| (da.contains(&d0) && db.contains(&d1)) || (da.contains(&d1) && db.contains(&d0)));
                if matches && seen.insert(key) {
                    out.push(key);
                }
            }
        }
    }
    out
}

fn eval_edge2_jacobian_mixed(mesh: &MixedDiscretisation, fv: [u32; 2], xi: &[f64; 2]) -> ([f64; 3], f64, [f64; 3]) {
    let corners = [mesh.point3(fv[0] as usize), mesh.point3(fv[1] as usize)];
    let eid = mesh.edge_index(fv[0], fv[1]).expect("2D cell edge must exist");
    let (space, nodes) = if let Some(mid) = mesh.edge_node(eid) {
        (LagrangeSpace::Order2Serendipity, vec![corners[0], corners[1], mid])
    } else {
        (LagrangeSpace::Order1, vec![corners[0], corners[1]])
    };
    let (n, dn) = facet_lagrange_shape(FacetType::Edge2, space, xi);
    let mut x = [0.0; 3];
    let mut t = [0.0; 2];
    for (a, p) in nodes.iter().enumerate() {
        x[0] += n[a] * p[0];
        x[1] += n[a] * p[1];
        t[0] += dn[a][0] * p[0];
        t[1] += dn[a][0] * p[1];
    }
    let ds = t[0].hypot(t[1]);
    let n_hat = if ds > 0.0 { [t[1] / ds, -t[0] / ds, 0.0] } else { [0.0; 3] };
    (x, ds, n_hat)
}

/// Assembles 2D `sheet_2d` contributions into `(a_coo, b_coo, a1_coo)` for `modes` / `modes_complex`.
/// Covers both transverse $E_\tau$ (`a_coo`), longitudinal $E_y = j\beta\phi$ (`b_coo`), and off-diagonal
/// $(\tau, y)$ coupling (`a1_coo`, returning `Ok(true)` when off-diagonal coupling is non-zero).
#[allow(clippy::too_many_arguments)]
pub fn add_sheet2d_2d_waveguide(
    mesh: &Discretisation,
    order: usize,
    freq: f64,
    pec_labels: &[i32],
    sheet_bcs: &[Sheet2dBc],
    imported_potential: Option<&[f64]>,
    a_coo: &mut CCoo,
    b_coo: &mut CCoo,
    a1_coo: &mut CCoo,
) -> Result<bool, String> {
    add_sheet2d_2d_waveguide_with_temp(
        mesh,
        order,
        freq,
        pec_labels,
        sheet_bcs,
        imported_potential,
        None,
        None,
        a_coo,
        b_coo,
        a1_coo,
    )
}

/// Like [`add_sheet2d_2d_waveguide`], also evaluating spatially varying `temperature_field` / `cell_temperatures` on `sheet_2d` facets.
#[allow(clippy::too_many_arguments)]
pub fn add_sheet2d_2d_waveguide_with_temp(
    mesh: &Discretisation,
    order: usize,
    freq: f64,
    pec_labels: &[i32],
    sheet_bcs: &[Sheet2dBc],
    imported_potential: Option<&[f64]>,
    temperature_field: Option<&[f64]>,
    cell_temperatures: Option<&[f64]>,
    a_coo: &mut CCoo,
    b_coo: &mut CCoo,
    a1_coo: &mut CCoo,
) -> Result<bool, String> {
    if sheet_bcs.is_empty() {
        return Ok(false);
    }
    let geo = geometry(mesh);
    let cd = cell_data(mesh, order);
    let net = cd.net;
    let nl = mesh.nloc(order);
    let nloc_e = if order == 1 { 3 } else { 8 };
    let rule = facet_rule(1);
    let edge_to_cell = build_edge_to_cell_2d(mesh);
    let omega = 2.0 * PI * freq;

    let mut seen = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        if pec_labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            seen.insert((fv[0].min(fv[1]), fv[0].max(fv[1])));
        }
    }

    let mut w = vec![[0.0; 2]; nloc_e];
    let mut curl = vec![0.0; nloc_e];
    let mut pd = Vec::new();
    let mut has_coupling = false;

    for bc in sheet_bcs {
        let f_eval = if bc.f_ref > 0.0 { bc.f_ref } else { freq };
        for key in collect_sheet2d_edges_2d_simplex(mesh, bc, &mut seen) {
            let &(ci, [la, lb]) = edge_to_cell
                .get(&key)
                .ok_or_else(|| format!("1D facet {:?} is not an edge of any 2D triangle", key))?;
            let v_cell = mesh.cell(ci);
            let (p0, p1) = (mesh.point(v_cell[la] as usize), mesh.point(v_cell[lb] as usize));
            let dx = p1[0] - p0[0];
            let dz = p1[1] - p0[1];
            let len = dx.hypot(dz);
            if len <= 0.0 {
                continue;
            }
            // Canonical in-plane tangent tau (+x when horizontal, +z when vertical)
            let sign = if dx > 1e-12 || (dx.abs() <= 1e-12 && dz >= 0.0) { 1.0 } else { -1.0 };
            let tau = [sign * dx / len, sign * dz / len];

            let g = tri_g(&geo, ci);
            mesh.cell_dofs(ci, order, &mut pd);
            let rows_e = &cd.gdofs[ci];
            let cols_p: Vec<usize> = pd.iter().map(|&p| net + p).collect();

            let mut ke_e = vec![c(0.0, 0.0); nloc_e * nloc_e];
            let mut ke_p = vec![c(0.0, 0.0); nl * nl];
            let mut ke_ep = vec![c(0.0, 0.0); nloc_e * nl];
            let mut ke_pe = vec![c(0.0, 0.0); nl * nloc_e];
            let mut edge_cpl = false;

            for (q, l1) in rule.lam.iter().enumerate() {
                let mut l2 = [0.0; 3];
                l2[la] = l1[0];
                l2[lb] = l1[1];
                let local_v = eval_potential_edge_2d(mesh, v_cell[la], v_cell[lb], l1[0], l1[1], imported_potential);
                let local_t = eval_temp_edge_2d(
                    mesh,
                    v_cell[la],
                    v_cell[lb],
                    l1[0],
                    l1[1],
                    Some(ci),
                    temperature_field,
                    cell_temperatures,
                );
                let sig = bc.eval_tensor_at(f_eval, local_t, local_v)?;
                let i_om_mu0 = c(0.0, omega * MU0);
                let a_tt = i_om_mu0 * sig[0][0];
                let a_ty = i_om_mu0 * sig[0][1];
                let a_yt = i_om_mu0 * sig[1][0];
                let a_yy = i_om_mu0 * sig[1][1];
                let cpl = a_ty.norm_sqr() + a_yt.norm_sqr() > 0.0;
                if cpl {
                    edge_cpl = true;
                }

                edge_basis(&l2, &g, &cd.sign[ci], order, &mut w, &mut curl);
                let (nv, _) = shape(&l2, order);
                let wq = rule.w[q] * len;
                for s in 0..nloc_e {
                    let ws_t = w[s][0] * tau[0] + w[s][1] * tau[1];
                    for t in 0..nloc_e {
                        let wt_t = w[t][0] * tau[0] + w[t][1] * tau[1];
                        ke_e[s * nloc_e + t] += a_tt * (wq * ws_t * wt_t);
                    }
                    if cpl {
                        for a in 0..nl {
                            ke_ep[s * nl + a] += a_ty * (wq * ws_t * nv[a]);
                            ke_pe[a * nloc_e + s] -= a_yt * (wq * nv[a] * ws_t);
                        }
                    }
                }
                for a in 0..nl {
                    for b in 0..nl {
                        ke_p[a * nl + b] += a_yy * (wq * nv[a] * nv[b]);
                    }
                }
            }
            a_coo.push_block(rows_e, rows_e, &ke_e);
            b_coo.push_block(&cols_p, &cols_p, &ke_p);
            if edge_cpl {
                has_coupling = true;
                a1_coo.push_block(rows_e, &cols_p, &ke_ep);
                a1_coo.push_block(&cols_p, rows_e, &ke_pe);
            }
        }
    }
    Ok(has_coupling)
}

/// Assembles 2D `sheet_2d` contributions into `a_coo` for `axisymmetric_modes` (`(r, z)` half-plane).
pub fn add_sheet2d_2d_axisym(
    mesh: &Discretisation,
    order: usize,
    f_search: f64,
    pec_labels: &[i32],
    sheet_bcs: &[Sheet2dBc],
    imported_potential: Option<&[f64]>,
    a_coo: &mut CCoo,
) -> Result<(), String> {
    add_sheet2d_2d_axisym_with_temp(mesh, order, f_search, pec_labels, sheet_bcs, imported_potential, None, None, a_coo)
}

/// Like [`add_sheet2d_2d_axisym`], also evaluating spatially varying `temperature_field` / `cell_temperatures`.
#[allow(clippy::too_many_arguments)]
pub fn add_sheet2d_2d_axisym_with_temp(
    mesh: &Discretisation,
    order: usize,
    f_search: f64,
    pec_labels: &[i32],
    sheet_bcs: &[Sheet2dBc],
    imported_potential: Option<&[f64]>,
    temperature_field: Option<&[f64]>,
    cell_temperatures: Option<&[f64]>,
    a_coo: &mut CCoo,
) -> Result<(), String> {
    if sheet_bcs.is_empty() {
        return Ok(());
    }
    let geo = geometry(mesh);
    let cd = cell_data(mesh, order);
    let net = cd.net;
    let nl = mesh.nloc(order);
    let nloc_e = if order == 1 { 3 } else { 8 };
    let rule = facet_rule(1);
    let edge_to_cell = build_edge_to_cell_2d(mesh);
    let omega_search = 2.0 * PI * f_search;

    let mut seen = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        if pec_labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            seen.insert((fv[0].min(fv[1]), fv[0].max(fv[1])));
        }
    }

    let mut w = vec![[0.0; 2]; nloc_e];
    let mut curl = vec![0.0; nloc_e];
    let mut pd = Vec::new();

    for bc in sheet_bcs {
        let f_eval = if bc.f_ref > 0.0 { bc.f_ref } else { f_search };
        for key in collect_sheet2d_edges_2d_simplex(mesh, bc, &mut seen) {
            let &(ci, [la, lb]) = edge_to_cell
                .get(&key)
                .ok_or_else(|| format!("1D facet {:?} is not an edge of any 2D triangle", key))?;
            let v_cell = mesh.cell(ci);
            let (p0, p1) = (mesh.point(v_cell[la] as usize), mesh.point(v_cell[lb] as usize));
            let dx = p1[0] - p0[0];
            let dz = p1[1] - p0[1];
            let len = dx.hypot(dz);
            if len <= 0.0 {
                continue;
            }
            let sign = if dx > 1e-12 || (dx.abs() <= 1e-12 && dz >= 0.0) { 1.0 } else { -1.0 };
            let tau = [sign * dx / len, sign * dz / len];
            let g = tri_g(&geo, ci);
            mesh.cell_dofs(ci, order, &mut pd);
            let rows_e = &cd.gdofs[ci];
            let cols_p: Vec<usize> = pd.iter().map(|&p| net + p).collect();

            let mut ke_e = vec![c(0.0, 0.0); nloc_e * nloc_e];
            let mut ke_p = vec![c(0.0, 0.0); nl * nl];
            let mut ke_ep = vec![c(0.0, 0.0); nloc_e * nl];
            let mut ke_pe = vec![c(0.0, 0.0); nl * nloc_e];
            let mut has_cpl = false;

            for (q, l1) in rule.lam.iter().enumerate() {
                let mut l2 = [0.0; 3];
                l2[la] = l1[0];
                l2[lb] = l1[1];
                let r: f64 = (0..3).map(|k| l2[k] * mesh.point(v_cell[k] as usize)[0]).sum();
                let local_v = eval_potential_edge_2d(mesh, v_cell[la], v_cell[lb], l1[0], l1[1], imported_potential);
                let local_t = eval_temp_edge_2d(
                    mesh,
                    v_cell[la],
                    v_cell[lb],
                    l1[0],
                    l1[1],
                    Some(ci),
                    temperature_field,
                    cell_temperatures,
                );
                let sig = bc.eval_tensor_at(f_eval, local_t, local_v)?;
                let i_om_mu0 = c(0.0, omega_search * MU0);
                let a_tt = i_om_mu0 * sig[0][0];
                let a_ty = i_om_mu0 * sig[0][1];
                let a_yt = i_om_mu0 * sig[1][0];
                let a_yy = i_om_mu0 * sig[1][1];
                let cpl = a_ty.norm_sqr() + a_yt.norm_sqr() > 0.0;
                if cpl {
                    has_cpl = true;
                }

                edge_basis(&l2, &g, &cd.sign[ci], order, &mut w, &mut curl);
                let (nv, _) = shape(&l2, order);
                let wdl = rule.w[q] * len;
                let wr = wdl * r;
                let w_inv_r = if r > 1e-30 { wdl / r } else { 0.0 };
                for s in 0..nloc_e {
                    let ws_t = w[s][0] * tau[0] + w[s][1] * tau[1];
                    for t in 0..nloc_e {
                        let wt_t = w[t][0] * tau[0] + w[t][1] * tau[1];
                        ke_e[s * nloc_e + t] += a_tt * (wr * ws_t * wt_t);
                    }
                    if cpl {
                        for a in 0..nl {
                            // E_theta = -i Psi / r, w_theta^* = +i N_a / r, multiplied by r * dl
                            ke_ep[s * nl + a] += c(0.0, -1.0) * a_ty * (wdl * ws_t * nv[a]);
                            ke_pe[a * nloc_e + s] += c(0.0, 1.0) * a_yt * (wdl * nv[a] * ws_t);
                        }
                    }
                }
                for a in 0..nl {
                    for b in 0..nl {
                        ke_p[a * nl + b] += a_yy * (w_inv_r * nv[a] * nv[b]);
                    }
                }
            }
            a_coo.push_block(rows_e, rows_e, &ke_e);
            a_coo.push_block(&cols_p, &cols_p, &ke_p);
            if has_cpl {
                a_coo.push_block(rows_e, &cols_p, &ke_ep);
                a_coo.push_block(&cols_p, rows_e, &ke_pe);
            }
        }
    }
    Ok(())
}

// ------------------------------------------------------------------ 2D MixedDiscretisation (`Tri + Quad`) PEC & IBC

pub fn pec_edges_and_nodes_2d_mixed(
    mesh: &MixedDiscretisation,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    pmc_labels: &[i32],
    symmetry: Symmetry,
) -> Result<(Vec<usize>, Vec<usize>), String> {
    let (sym_pec, sym_pmc) = symmetry_facet_flags_mixed(mesh, symmetry)?;
    let ibc_labels: Vec<i32> = ibc_bcs.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let is_pec_facet = |f: usize| -> bool {
        let l = mesh.facet_labels[f];
        pec_labels.contains(&l)
            || sym_pec[f]
            || (mesh.exterior_facets[f] && !ibc_labels.contains(&l) && !pmc_labels.contains(&l) && !sym_pmc[f])
    };
    let mut be: Vec<usize> = (0..mesh.n_facets())
        .filter(|&f| is_pec_facet(f))
        .map(|f| mesh.edge_index(mesh.facet(f)[0], mesh.facet(f)[1]).expect("2D facet edge"))
        .collect();
    be.sort_unstable();
    be.dedup();
    let mut bn: Vec<usize> = (0..mesh.n_facets())
        .filter(|&f| is_pec_facet(f))
        .flat_map(|f| mesh.facet(f).iter().map(|&v| v as usize).collect::<Vec<_>>())
        .collect();
    bn.sort_unstable();
    bn.dedup();
    Ok((be, bn))
}

fn build_edge_to_cell_2d_mixed(mesh: &MixedDiscretisation) -> HashMap<(u32, u32), usize> {
    let mut map = HashMap::with_capacity(mesh.n_edges());
    for ci in 0..mesh.n_cells() {
        let cv = mesh.cell(ci);
        let le: &[(usize, usize)] = match mesh.cell_type(ci) {
            CellType::Tri => &TRI_EDGES,
            CellType::Quad => &QUAD_EDGES,
            _ => &[],
        };
        for &(i, j) in le {
            map.entry((cv[i].min(cv[j]), cv[i].max(cv[j]))).or_insert(ci);
        }
    }
    map
}

#[allow(clippy::too_many_arguments)]
pub fn add_ibc_2d_waveguide_mixed(
    mesh: &MixedDiscretisation,
    ned: &NedMixed,
    phi_map: &MixedLagrangeDofMap,
    freq: f64,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    a_coo: &mut CCoo,
    b_coo: &mut CCoo,
) -> Result<(), String> {
    if ibc_bcs.is_empty() {
        return Ok(());
    }
    let net = ned.n_dofs;
    let edge_to_cell = build_edge_to_cell_2d_mixed(mesh);

    let mut seen_pec = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        if pec_labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            seen_pec.insert((fv[0].min(fv[1]), fv[0].max(fv[1])));
        }
    }
    let mut seen_ibc = BTreeSet::new();
    let mut scratch = NedEvalScratch::new();
    let mut w = Vec::new();
    let mut curl = Vec::new();
    let mut nv = Vec::new();
    let mut dxi = Vec::new();

    for bc in ibc_bcs {
        let f_ref = if bc.f_ref > 0.0 { bc.f_ref } else { freq };
        let omega_ref = 2.0 * PI * f_ref;
        let k0_ref = omega_ref / C0;
        let (r_s, l_k_sq) = bc.eval_zs_at(f_ref);
        let (inv_l_eff, g_eff) = ibc_parallel_params(r_s, l_k_sq, omega_ref);
        let alpha = c(MU0 * inv_l_eff, k0_ref * MU0 * C0 * g_eff);
        if alpha.norm() == 0.0 {
            continue;
        }
        for f in 0..mesh.n_facets() {
            if !bc.labels.contains(&mesh.facet_labels[f]) {
                continue;
            }
            let fv = mesh.facet(f);
            let key = (fv[0].min(fv[1]), fv[0].max(fv[1]));
            if seen_pec.contains(&key) || !seen_ibc.insert(key) {
                continue;
            }
            let &ci =
                edge_to_cell.get(&key).ok_or_else(|| format!("1D facet {:?} is not an edge of any 2D cell", key))?;
            let iso = IsoparametricCell::from_mesh(mesh, ci);
            let cv = mesh.cell(ci);
            let corners_ref = cell_corner_ref_coords(iso.cell_type);
            let la = cv.iter().position(|&v| v == fv[0]).unwrap();
            let lb = cv.iter().position(|&v| v == fv[1]).unwrap();
            let deg = if iso.curved { 6 } else { 4 };
            let frule = facet_rule_mixed(FacetType::Edge2, deg);
            let rows_e = ned.cell_dofs(ci);
            let pd = phi_map.cell_dofs(ci);
            let cols_p: Vec<usize> = pd.iter().map(|&p| net + p).collect();
            let nloc_e = rows_e.len();
            let nl = cols_p.len();
            let mut ke_e = vec![c(0.0, 0.0); nloc_e * nloc_e];
            let mut ke_p = vec![c(0.0, 0.0); nl * nl];

            for (xi_f, &wf) in frule.pts.iter().zip(&frule.w) {
                let (fn1, _) = facet_lagrange_shape(FacetType::Edge2, LagrangeSpace::Order1, xi_f);
                let xi_cell = [
                    fn1[0] * corners_ref[la][0] + fn1[1] * corners_ref[lb][0],
                    fn1[0] * corners_ref[la][1] + fn1[1] * corners_ref[lb][1],
                ];
                let (_, ds, n_hat) = eval_facet_jacobian(mesh, f, xi_f);
                let tau = [-n_hat[1], n_hat[0]];
                eval_cell_basis_2d(mesh, ned, ci, &iso, &xi_cell, &mut scratch, &mut w, &mut curl);
                lagrange_shape_into(iso.cell_type, phi_map.space, &xi_cell, &mut nv, &mut dxi);
                let wq = wf * ds;
                for s in 0..nloc_e {
                    let ws_t = w[s][0] * tau[0] + w[s][1] * tau[1];
                    for t in 0..nloc_e {
                        let wt_t = w[t][0] * tau[0] + w[t][1] * tau[1];
                        ke_e[s * nloc_e + t] += alpha * (wq * ws_t * wt_t);
                    }
                }
                for a in 0..nl {
                    for b in 0..nl {
                        ke_p[a * nl + b] += alpha * (wq * nv[a] * nv[b]);
                    }
                }
            }
            a_coo.push_block(rows_e, rows_e, &ke_e);
            b_coo.push_block(&cols_p, &cols_p, &ke_p);
        }
    }
    Ok(())
}

/// Native mixed-mesh (`Tri + Quad`) 2D cylindrical asymptotic outer Robin assembly for `modes` / `modes_complex`.
#[allow(clippy::too_many_arguments)]
pub fn add_open_2d_waveguide_mixed(
    mesh: &MixedDiscretisation,
    ned: &NedMixed,
    phi_map: &MixedLagrangeDofMap,
    pec_labels: &[i32],
    open_bcs: &[OpenBc],
    mu_r: Option<&[f64]>,
    a_coo: &mut CCoo,
    b_coo: &mut CCoo,
) -> Result<(), String> {
    if open_bcs.is_empty() {
        return Ok(());
    }
    let net = ned.n_dofs;
    let edge_to_cell = build_edge_to_cell_2d_mixed(mesh);
    let (lo, hi) = mesh.bbox();
    let default_origin = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.0];

    let mut seen_pec = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        if pec_labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            seen_pec.insert((fv[0].min(fv[1]), fv[0].max(fv[1])));
        }
    }
    let mut seen_open = BTreeSet::new();
    let mut matched_facets = 0usize;
    let mut positive_facets = 0usize;
    let mut scratch = NedEvalScratch::new();
    let mut w = Vec::new();
    let mut curl = Vec::new();
    let mut nv = Vec::new();
    let mut dxi = Vec::new();

    for bc in open_bcs {
        let r0 = bc.origin.unwrap_or(default_origin);
        for f in 0..mesh.n_facets() {
            if !bc.labels.contains(&mesh.facet_labels[f]) {
                continue;
            }
            let fv = mesh.facet(f);
            let key = (fv[0].min(fv[1]), fv[0].max(fv[1]));
            if seen_pec.contains(&key) || !seen_open.insert(key) {
                continue;
            }
            matched_facets += 1;
            let &ci =
                edge_to_cell.get(&key).ok_or_else(|| format!("1D facet {:?} is not an edge of any 2D cell", key))?;
            let iso = IsoparametricCell::from_mesh(mesh, ci);
            let cv = mesh.cell(ci);
            let corners_ref = cell_corner_ref_coords(iso.cell_type);
            let la = cv.iter().position(|&v| v == fv[0]).unwrap();
            let lb = cv.iter().position(|&v| v == fv[1]).unwrap();
            let p0 = mesh.point(fv[0] as usize);
            let p1 = mesh.point(fv[1] as usize);
            let len2 = ((p1[0] - p0[0]).powi(2) + (p1[1] - p0[1]).powi(2)).max(1e-30);
            let mut c_mid = [0.0; 2];
            for &vi in cv {
                let pt = mesh.point(vi as usize);
                c_mid[0] += pt[0];
                c_mid[1] += pt[1];
            }
            c_mid[0] /= cv.len() as f64;
            c_mid[1] /= cv.len() as f64;
            let inv_mu = mu_r.map_or(1.0, |m| 1.0 / m[ci]);

            let deg = if iso.curved { 6 } else { 4 };
            let frule = facet_rule_mixed(FacetType::Edge2, deg);
            let rows_e = ned.cell_dofs(ci);
            let pd = phi_map.cell_dofs(ci);
            let cols_p: Vec<usize> = pd.iter().map(|&p| net + p).collect();
            let nloc_e = rows_e.len();
            let nl = cols_p.len();
            let mut ke_e = vec![c(0.0, 0.0); nloc_e * nloc_e];
            let mut ke_p = vec![c(0.0, 0.0); nl * nl];
            let mut facet_pos = false;

            for (xi_f, &wf) in frule.pts.iter().zip(&frule.w) {
                let (fn1, _) = facet_lagrange_shape(FacetType::Edge2, LagrangeSpace::Order1, xi_f);
                let xi_cell = [
                    fn1[0] * corners_ref[la][0] + fn1[1] * corners_ref[lb][0],
                    fn1[0] * corners_ref[la][1] + fn1[1] * corners_ref[lb][1],
                ];
                let (xq, ds, n_raw) = eval_facet_jacobian(mesh, f, xi_f);
                let mut n_hat = [n_raw[0], n_raw[1]];
                if (xq[0] - c_mid[0]) * n_hat[0] + (xq[1] - c_mid[1]) * n_hat[1] < 0.0 {
                    n_hat = [-n_hat[0], -n_hat[1]];
                }
                let rx = xq[0] - r0[0];
                let ry = xq[1] - r0[1];
                let r2 = rx * rx + ry * ry;
                if r2 <= 1e-24 * len2 {
                    return Err("open boundary origin coincides with an open boundary facet".into());
                }
                let r_dot_n = (rx * n_hat[0] + ry * n_hat[1]).max(0.0);
                let alpha = inv_mu * 0.5 * (r_dot_n / r2);
                if alpha <= 0.0 {
                    continue;
                }
                facet_pos = true;
                let tau = [-n_hat[1], n_hat[0]];
                eval_cell_basis_2d(mesh, ned, ci, &iso, &xi_cell, &mut scratch, &mut w, &mut curl);
                lagrange_shape_into(iso.cell_type, phi_map.space, &xi_cell, &mut nv, &mut dxi);
                let w_alpha = c(alpha * wf * ds, 0.0);
                for s in 0..nloc_e {
                    let ws_t = w[s][0] * tau[0] + w[s][1] * tau[1];
                    for t in 0..nloc_e {
                        let wt_t = w[t][0] * tau[0] + w[t][1] * tau[1];
                        ke_e[s * nloc_e + t] += w_alpha * (ws_t * wt_t);
                    }
                }
                for a in 0..nl {
                    for b in 0..nl {
                        ke_p[a * nl + b] += w_alpha * (nv[a] * nv[b]);
                    }
                }
            }
            if facet_pos {
                positive_facets += 1;
                a_coo.push_block(rows_e, rows_e, &ke_e);
                b_coo.push_block(&cols_p, &cols_p, &ke_p);
            }
        }
    }
    if matched_facets > 0 && positive_facets == 0 {
        return Err("open boundary origin produced zero outward Robin weight on all open boundary facets".into());
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
pub fn add_ibc_2d_axisym_mixed(
    mesh: &MixedDiscretisation,
    ned: &NedMixed,
    phi_map: &MixedLagrangeDofMap,
    f_search: f64,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    a_coo: &mut CCoo,
) -> Result<(), String> {
    if ibc_bcs.is_empty() {
        return Ok(());
    }
    let net = ned.n_dofs;
    let edge_to_cell = build_edge_to_cell_2d_mixed(mesh);

    let mut seen_pec = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        if pec_labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            seen_pec.insert((fv[0].min(fv[1]), fv[0].max(fv[1])));
        }
    }
    let mut seen_ibc = BTreeSet::new();
    let mut scratch = NedEvalScratch::new();
    let mut w = Vec::new();
    let mut curl = Vec::new();
    let mut nv = Vec::new();
    let mut dxi = Vec::new();

    for bc in ibc_bcs {
        let f_ref = if bc.f_ref > 0.0 { bc.f_ref } else { f_search };
        let omega_ref = 2.0 * PI * f_ref;
        let k0_ref = omega_ref / C0;
        let (r_s, l_k_sq) = bc.eval_zs_at(f_ref);
        let (inv_l_eff, g_eff) = ibc_parallel_params(r_s, l_k_sq, omega_ref);
        let alpha = c(MU0 * inv_l_eff, k0_ref * MU0 * C0 * g_eff);
        if alpha.norm() == 0.0 {
            continue;
        }
        for f in 0..mesh.n_facets() {
            if !bc.labels.contains(&mesh.facet_labels[f]) {
                continue;
            }
            let fv = mesh.facet(f);
            let key = (fv[0].min(fv[1]), fv[0].max(fv[1]));
            if seen_pec.contains(&key) || !seen_ibc.insert(key) {
                continue;
            }
            let &ci =
                edge_to_cell.get(&key).ok_or_else(|| format!("1D facet {:?} is not an edge of any 2D cell", key))?;
            let iso = IsoparametricCell::from_mesh(mesh, ci);
            let cv = mesh.cell(ci);
            let corners_ref = cell_corner_ref_coords(iso.cell_type);
            let la = cv.iter().position(|&v| v == fv[0]).unwrap();
            let lb = cv.iter().position(|&v| v == fv[1]).unwrap();
            let deg = if iso.curved { 6 } else { 4 };
            let frule = facet_rule_mixed(FacetType::Edge2, deg);
            let rows_e = ned.cell_dofs(ci);
            let pd = phi_map.cell_dofs(ci);
            let cols_p: Vec<usize> = pd.iter().map(|&p| net + p).collect();
            let nloc_e = rows_e.len();
            let nl = cols_p.len();
            let mut ke_e = vec![c(0.0, 0.0); nloc_e * nloc_e];
            let mut ke_p = vec![c(0.0, 0.0); nl * nl];

            for (xi_f, &wf) in frule.pts.iter().zip(&frule.w) {
                let (fn1, _) = facet_lagrange_shape(FacetType::Edge2, LagrangeSpace::Order1, xi_f);
                let xi_cell = [
                    fn1[0] * corners_ref[la][0] + fn1[1] * corners_ref[lb][0],
                    fn1[0] * corners_ref[la][1] + fn1[1] * corners_ref[lb][1],
                ];
                let (xq, ds, n_hat) = eval_facet_jacobian(mesh, f, xi_f);
                let r = xq[0];
                let tau = [-n_hat[1], n_hat[0]];
                eval_cell_basis_2d(mesh, ned, ci, &iso, &xi_cell, &mut scratch, &mut w, &mut curl);
                lagrange_shape_into(iso.cell_type, phi_map.space, &xi_cell, &mut nv, &mut dxi);
                let wr = wf * ds * r;
                let w_inv_r = if r > 1e-30 { wf * ds / r } else { 0.0 };
                for s in 0..nloc_e {
                    let ws_t = w[s][0] * tau[0] + w[s][1] * tau[1];
                    for t in 0..nloc_e {
                        let wt_t = w[t][0] * tau[0] + w[t][1] * tau[1];
                        ke_e[s * nloc_e + t] += alpha * (wr * ws_t * wt_t);
                    }
                }
                for a in 0..nl {
                    for b in 0..nl {
                        ke_p[a * nl + b] += alpha * (w_inv_r * nv[a] * nv[b]);
                    }
                }
            }
            a_coo.push_block(rows_e, rows_e, &ke_e);
            a_coo.push_block(&cols_p, &cols_p, &ke_p);
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
pub fn add_sheet2d_2d_waveguide_mixed(
    mesh: &MixedDiscretisation,
    ned: &NedMixed,
    phi_map: &MixedLagrangeDofMap,
    freq: f64,
    pec_labels: &[i32],
    sheet_bcs: &[Sheet2dBc],
    imported_potential: Option<&[f64]>,
    a_coo: &mut CCoo,
    b_coo: &mut CCoo,
    a1_coo: &mut CCoo,
) -> Result<bool, String> {
    add_sheet2d_2d_waveguide_mixed_with_temp(
        mesh,
        ned,
        phi_map,
        freq,
        pec_labels,
        sheet_bcs,
        imported_potential,
        None,
        None,
        a_coo,
        b_coo,
        a1_coo,
    )
}

/// Like [`add_sheet2d_2d_waveguide_mixed`], also evaluating spatially varying `temperature_field` / `cell_temperatures`.
#[allow(clippy::too_many_arguments)]
pub fn add_sheet2d_2d_waveguide_mixed_with_temp(
    mesh: &MixedDiscretisation,
    ned: &NedMixed,
    phi_map: &MixedLagrangeDofMap,
    freq: f64,
    pec_labels: &[i32],
    sheet_bcs: &[Sheet2dBc],
    imported_potential: Option<&[f64]>,
    temperature_field: Option<&[f64]>,
    cell_temperatures: Option<&[f64]>,
    a_coo: &mut CCoo,
    b_coo: &mut CCoo,
    a1_coo: &mut CCoo,
) -> Result<bool, String> {
    if sheet_bcs.is_empty() {
        return Ok(false);
    }
    let net = ned.n_dofs;
    let edge_to_cell = build_edge_to_cell_2d_mixed(mesh);
    let omega = 2.0 * PI * freq;

    let mut seen = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        if pec_labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            seen.insert((fv[0].min(fv[1]), fv[0].max(fv[1])));
        }
    }
    let mut scratch = NedEvalScratch::new();
    let mut w = Vec::new();
    let mut curl = Vec::new();
    let mut nv = Vec::new();
    let mut dxi = Vec::new();
    let mut has_coupling = false;

    for bc in sheet_bcs {
        let f_eval = if bc.f_ref > 0.0 { bc.f_ref } else { freq };
        for key in collect_sheet2d_edges_2d_mixed(mesh, bc, &mut seen) {
            let fv = [key.0, key.1];
            let &ci =
                edge_to_cell.get(&key).ok_or_else(|| format!("1D facet {:?} is not an edge of any 2D cell", key))?;
            let iso = IsoparametricCell::from_mesh(mesh, ci);
            let cv = mesh.cell(ci);
            let corners_ref = cell_corner_ref_coords(iso.cell_type);
            let la = cv.iter().position(|&v| v == fv[0]).unwrap();
            let lb = cv.iter().position(|&v| v == fv[1]).unwrap();
            let deg = if iso.curved { 6 } else { 4 };
            let frule = facet_rule_mixed(FacetType::Edge2, deg);
            let rows_e = ned.cell_dofs(ci);
            let pd = phi_map.cell_dofs(ci);
            let cols_p: Vec<usize> = pd.iter().map(|&p| net + p).collect();
            let nloc_e = rows_e.len();
            let nl = cols_p.len();
            let mut ke_e = vec![c(0.0, 0.0); nloc_e * nloc_e];
            let mut ke_p = vec![c(0.0, 0.0); nl * nl];
            let mut ke_ep = vec![c(0.0, 0.0); nloc_e * nl];
            let mut ke_pe = vec![c(0.0, 0.0); nl * nloc_e];
            let mut edge_cpl = false;

            for (xi_f, &wf) in frule.pts.iter().zip(&frule.w) {
                let (fn1, _) = facet_lagrange_shape(FacetType::Edge2, LagrangeSpace::Order1, xi_f);
                let xi_cell = [
                    fn1[0] * corners_ref[la][0] + fn1[1] * corners_ref[lb][0],
                    fn1[0] * corners_ref[la][1] + fn1[1] * corners_ref[lb][1],
                ];
                let (_, ds, n_hat) = eval_edge2_jacobian_mixed(mesh, fv, xi_f);
                let mut tau = [-n_hat[1], n_hat[0]];
                if tau[0] < -1e-12 || (tau[0].abs() <= 1e-12 && tau[1] < 0.0) {
                    tau = [-tau[0], -tau[1]];
                }
                let local_v = imported_potential.and_then(|pot| {
                    if pot.len() >= mesh.n_points() {
                        Some(fn1[0] * pot[fv[0] as usize] + fn1[1] * pot[fv[1] as usize])
                    } else {
                        None
                    }
                });
                let local_t = eval_temp_facet_mixed(mesh, &fn1, &fv, Some(ci), temperature_field, cell_temperatures);
                let sig = bc.eval_tensor_at(f_eval, local_t, local_v)?;
                let i_om_mu0 = c(0.0, omega * MU0);
                let a_tt = i_om_mu0 * sig[0][0];
                let a_ty = i_om_mu0 * sig[0][1];
                let a_yt = i_om_mu0 * sig[1][0];
                let a_yy = i_om_mu0 * sig[1][1];
                let cpl = a_ty.norm_sqr() + a_yt.norm_sqr() > 0.0;
                if cpl {
                    edge_cpl = true;
                }

                eval_cell_basis_2d(mesh, ned, ci, &iso, &xi_cell, &mut scratch, &mut w, &mut curl);
                lagrange_shape_into(iso.cell_type, phi_map.space, &xi_cell, &mut nv, &mut dxi);
                let wq = wf * ds;
                for s in 0..nloc_e {
                    let ws_t = w[s][0] * tau[0] + w[s][1] * tau[1];
                    for t in 0..nloc_e {
                        let wt_t = w[t][0] * tau[0] + w[t][1] * tau[1];
                        ke_e[s * nloc_e + t] += a_tt * (wq * ws_t * wt_t);
                    }
                    if cpl {
                        for a in 0..nl {
                            ke_ep[s * nl + a] += a_ty * (wq * ws_t * nv[a]);
                            ke_pe[a * nloc_e + s] -= a_yt * (wq * nv[a] * ws_t);
                        }
                    }
                }
                for a in 0..nl {
                    for b in 0..nl {
                        ke_p[a * nl + b] += a_yy * (wq * nv[a] * nv[b]);
                    }
                }
            }
            a_coo.push_block(rows_e, rows_e, &ke_e);
            b_coo.push_block(&cols_p, &cols_p, &ke_p);
            if edge_cpl {
                has_coupling = true;
                a1_coo.push_block(rows_e, &cols_p, &ke_ep);
                a1_coo.push_block(&cols_p, rows_e, &ke_pe);
            }
        }
    }
    Ok(has_coupling)
}

#[allow(clippy::too_many_arguments)]
pub fn add_sheet2d_2d_axisym_mixed(
    mesh: &MixedDiscretisation,
    ned: &NedMixed,
    phi_map: &MixedLagrangeDofMap,
    f_search: f64,
    pec_labels: &[i32],
    sheet_bcs: &[Sheet2dBc],
    imported_potential: Option<&[f64]>,
    a_coo: &mut CCoo,
) -> Result<(), String> {
    add_sheet2d_2d_axisym_mixed_with_temp(
        mesh,
        ned,
        phi_map,
        f_search,
        pec_labels,
        sheet_bcs,
        imported_potential,
        None,
        None,
        a_coo,
    )
}

/// Like [`add_sheet2d_2d_axisym_mixed`], also evaluating spatially varying `temperature_field` / `cell_temperatures`.
#[allow(clippy::too_many_arguments)]
pub fn add_sheet2d_2d_axisym_mixed_with_temp(
    mesh: &MixedDiscretisation,
    ned: &NedMixed,
    phi_map: &MixedLagrangeDofMap,
    f_search: f64,
    pec_labels: &[i32],
    sheet_bcs: &[Sheet2dBc],
    imported_potential: Option<&[f64]>,
    temperature_field: Option<&[f64]>,
    cell_temperatures: Option<&[f64]>,
    a_coo: &mut CCoo,
) -> Result<(), String> {
    if sheet_bcs.is_empty() {
        return Ok(());
    }
    let net = ned.n_dofs;
    let edge_to_cell = build_edge_to_cell_2d_mixed(mesh);
    let omega_search = 2.0 * PI * f_search;

    let mut seen = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        if pec_labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            seen.insert((fv[0].min(fv[1]), fv[0].max(fv[1])));
        }
    }
    let mut scratch = NedEvalScratch::new();
    let mut w = Vec::new();
    let mut curl = Vec::new();
    let mut nv = Vec::new();
    let mut dxi = Vec::new();

    for bc in sheet_bcs {
        let f_eval = if bc.f_ref > 0.0 { bc.f_ref } else { f_search };
        for key in collect_sheet2d_edges_2d_mixed(mesh, bc, &mut seen) {
            let fv = [key.0, key.1];
            let &ci =
                edge_to_cell.get(&key).ok_or_else(|| format!("1D facet {:?} is not an edge of any 2D cell", key))?;
            let iso = IsoparametricCell::from_mesh(mesh, ci);
            let cv = mesh.cell(ci);
            let corners_ref = cell_corner_ref_coords(iso.cell_type);
            let la = cv.iter().position(|&v| v == fv[0]).unwrap();
            let lb = cv.iter().position(|&v| v == fv[1]).unwrap();
            let deg = if iso.curved { 6 } else { 4 };
            let frule = facet_rule_mixed(FacetType::Edge2, deg);
            let rows_e = ned.cell_dofs(ci);
            let pd = phi_map.cell_dofs(ci);
            let cols_p: Vec<usize> = pd.iter().map(|&p| net + p).collect();
            let nloc_e = rows_e.len();
            let nl = cols_p.len();
            let mut ke_e = vec![c(0.0, 0.0); nloc_e * nloc_e];
            let mut ke_p = vec![c(0.0, 0.0); nl * nl];
            let mut ke_ep = vec![c(0.0, 0.0); nloc_e * nl];
            let mut ke_pe = vec![c(0.0, 0.0); nl * nloc_e];
            let mut has_cpl = false;

            for (xi_f, &wf) in frule.pts.iter().zip(&frule.w) {
                let (fn1, _) = facet_lagrange_shape(FacetType::Edge2, LagrangeSpace::Order1, xi_f);
                let xi_cell = [
                    fn1[0] * corners_ref[la][0] + fn1[1] * corners_ref[lb][0],
                    fn1[0] * corners_ref[la][1] + fn1[1] * corners_ref[lb][1],
                ];
                let (xq, ds, n_hat) = eval_edge2_jacobian_mixed(mesh, fv, xi_f);
                let r = xq[0];
                let mut tau = [-n_hat[1], n_hat[0]];
                if tau[0] < -1e-12 || (tau[0].abs() <= 1e-12 && tau[1] < 0.0) {
                    tau = [-tau[0], -tau[1]];
                }
                let local_v = imported_potential.and_then(|pot| {
                    if pot.len() >= mesh.n_points() {
                        Some(fn1[0] * pot[fv[0] as usize] + fn1[1] * pot[fv[1] as usize])
                    } else {
                        None
                    }
                });
                let local_t = eval_temp_facet_mixed(mesh, &fn1, &fv, Some(ci), temperature_field, cell_temperatures);
                let sig = bc.eval_tensor_at(f_eval, local_t, local_v)?;
                let i_om_mu0 = c(0.0, omega_search * MU0);
                let a_tt = i_om_mu0 * sig[0][0];
                let a_ty = i_om_mu0 * sig[0][1];
                let a_yt = i_om_mu0 * sig[1][0];
                let a_yy = i_om_mu0 * sig[1][1];
                let cpl = a_ty.norm_sqr() + a_yt.norm_sqr() > 0.0;
                if cpl {
                    has_cpl = true;
                }

                eval_cell_basis_2d(mesh, ned, ci, &iso, &xi_cell, &mut scratch, &mut w, &mut curl);
                lagrange_shape_into(iso.cell_type, phi_map.space, &xi_cell, &mut nv, &mut dxi);
                let wdl = wf * ds;
                let wr = wdl * r;
                let w_inv_r = if r > 1e-30 { wdl / r } else { 0.0 };
                for s in 0..nloc_e {
                    let ws_t = w[s][0] * tau[0] + w[s][1] * tau[1];
                    for t in 0..nloc_e {
                        let wt_t = w[t][0] * tau[0] + w[t][1] * tau[1];
                        ke_e[s * nloc_e + t] += a_tt * (wr * ws_t * wt_t);
                    }
                    if cpl {
                        for a in 0..nl {
                            ke_ep[s * nl + a] += c(0.0, -1.0) * a_ty * (wdl * ws_t * nv[a]);
                            ke_pe[a * nloc_e + s] += c(0.0, 1.0) * a_yt * (wdl * nv[a] * ws_t);
                        }
                    }
                }
                for a in 0..nl {
                    for b in 0..nl {
                        ke_p[a * nl + b] += a_yy * (w_inv_r * nv[a] * nv[b]);
                    }
                }
            }
            a_coo.push_block(rows_e, rows_e, &ke_e);
            a_coo.push_block(&cols_p, &cols_p, &ke_p);
            if has_cpl {
                a_coo.push_block(rows_e, &cols_p, &ke_ep);
                a_coo.push_block(&cols_p, rows_e, &ke_pe);
            }
        }
    }
    Ok(())
}
