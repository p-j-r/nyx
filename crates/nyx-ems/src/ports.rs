// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! 3D lumped sheet ports (`lumped_port`) and 2D boundary-mode waveguide ports (`waveport`) for the
//! driven frequency-domain solver (`Study::Driven`).
//!
//! * `lumped_port`: rank-1 sheet voltage/current terminal operator with characteristic impedance `Z_0`
//!   and current-flow direction `direction`.
//! * `waveport`: extracts a 2D `SimplexMesh` on the port boundary plane `(u_hat, v_hat, n_out)`,
//!   inherits adjacent 3D cell `eps_r` and `mu_r` and 1D PEC/PMC/IBC conductor edges, solves the 2D
//!   waveguide eigenvalue problem (`nyx_ems::modes`) to obtain the `mode`-th guided/TEM mode profile
//!   `e_{t,p}`, dispersive propagation constant `beta_p(omega)` (with smooth phase alignment across
//!   anchors), and modal wave impedance `Z_{0,p}(omega) = omega mu_0 / beta_p(omega)`, and assembles
//!   the sparse 3D waveport boundary matrix `W_p` and modal vector `b_p`.

use crate::cavity::{basis3_keyed, safe_curved_jacobian, Ned3};
use crate::ibc::{
    add_ibc_2d_waveguide, add_ibc_2d_waveguide_mixed, build_face_to_cell_3d, build_face_to_cells_3d,
    pec_edges_and_nodes_2d, pec_edges_and_nodes_2d_mixed, reduce_real_vec, sorted3, MU0,
};
use crate::mixed_ops::{add_maxwell_point_c3, c3_mul_vec, is_c3_non_symmetric, mixed_cell_quad_degree, EmPmlTable, C3};
use crate::modes::{assemble_modes_with_bcs, solve_mode_pairs, EpsCell};
use crate::modes_complex::{add_waveguide_complex_point_full, solve_mode_pairs_complex, ModeAssemblyC};
use crate::problem::{
    symmetry_facet_flags, LumpedElementBc, LumpedElementTopology, LumpedPortBc, Problem, SurfaceImpedanceBc, Symmetry,
    WavePortBc,
};
use femcore::edge::{cell_data, edge_basis, tri_g};
use femcore::edge_mixed::{eval_cell_basis_2d, nedelec_nloc, NedEvalScratch, NedMixed};
use femcore::fem::{
    assemble_laplace, assemble_laplace_tensor, dirichlet_constraints, free_dofs, geometry, quad_rule,
    quad_rule_collapsed, shape, solve_dirichlet, CurvedTet, Geometry,
};
use femcore::fem_mixed::{lagrange_shape_into, quad_rule_mixed, IsoparametricCell, LagrangeSpace, MixedLagrangeDofMap};
use femcore::linalg::csr::{c, CCoo, Coo, RCsr, C};
use femcore::linalg::direct::{Definiteness, ShiftedFactorization, ShiftedSolver};
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::mesh::SimplexMesh;
use femcore::optical::{C0, EPS0};
use femcore::props::CellRef;
use nyx_physics::lumped::BranchModel;
use nyx_physics::Discretisation;
use std::collections::{BTreeMap, BTreeSet, HashMap, VecDeque};
use std::f64::consts::PI;

pub(crate) const WAVEPORT_COPLANAR_MIN_DOT: f64 = 0.95;

/// Verifies that all waveport facets share a common planar normal within `WAVEPORT_COPLANAR_MIN_DOT`,
/// returning an actionable diagnostic identifying the failing facet count, worst facet index, centroid,
/// mean normal, worst facet normal, and tolerance when non-coplanar facets exist.
pub(crate) fn check_waveport_coplanarity(
    port_name: &str,
    n_out: [f64; 3],
    facet_normals_and_centroids: &[([f64; 3], [f64; 3])],
) -> Result<(), String> {
    let total = facet_normals_and_centroids.len();
    let mut bad_count = 0usize;
    let mut worst_idx = 0usize;
    let mut worst_dot = f64::INFINITY;
    let mut worst_normal = n_out;
    let mut worst_centroid = [0.0; 3];
    for (idx, &(n_f, centroid)) in facet_normals_and_centroids.iter().enumerate() {
        let d = dot3(n_out, n_f);
        if d < WAVEPORT_COPLANAR_MIN_DOT {
            bad_count += 1;
        }
        if d < worst_dot {
            worst_dot = d;
            worst_idx = idx;
            worst_normal = n_f;
            worst_centroid = centroid;
        }
    }
    if bad_count > 0 {
        let max_angle_deg = worst_dot.clamp(-1.0, 1.0).acos().to_degrees();
        let tol_angle_deg = WAVEPORT_COPLANAR_MIN_DOT.acos().to_degrees();
        return Err(format!(
            "waveport '{port_name}' facets are not coplanar: {bad_count}/{total} facet(s) exceed normal tolerance \
             (min dot = {worst_dot:.4}, max deviation = {max_angle_deg:.2} deg > tol {tol_angle_deg:.2} deg \
             [dot >= {WAVEPORT_COPLANAR_MIN_DOT:.2}]); mean normal = [{:.4}, {:.4}, {:.4}], worst facet #{worst_idx} \
             at [{:.6e}, {:.6e}, {:.6e}] m has normal [{:.4}, {:.4}, {:.4}]",
            n_out[0],
            n_out[1],
            n_out[2],
            worst_centroid[0],
            worst_centroid[1],
            worst_centroid[2],
            worst_normal[0],
            worst_normal[1],
            worst_normal[2],
        ));
    }
    Ok(())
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

/// Assembled operators and geometric metadata for one `lumped_port` terminal port.
#[derive(Clone, Debug)]
pub struct AssembledLumpedPort {
    pub bc: LumpedPortBc,
    pub d_hat: [f64; 3],
    pub w_hat: [f64; 3],
    pub n_hat: [f64; 3],
    pub length_m: f64,
    pub width_m: f64,
    pub u_min: f64,
    pub u_max: f64,
    pub triangles: Vec<[u32; 3]>,
    /// When `bc.mode == "cpw_even"`, the two disjoint lateral slot components `(comp_left, comp_right)` ordered along `d_hat`.
    pub cpw_slots: Option<(Vec<[u32; 3]>, Vec<[u32; 3]>)>,
    /// Terminal voltage functional `b_p` on all full Nedelec DOFs (`n`).
    pub b_full: Vec<f64>,
    /// Terminal voltage functional `b_p` on reduced free Nedelec DOFs (`nred`).
    pub b_red: Vec<f64>,
    /// Full-DOF rank-1 port damping contribution `C_port,p = (mu_0 c_0 / Z_{0,p}) b_full b_full^T` (`n x n`).
    pub c_port_full: RCsr,
}

/// Assembled gap voltage functional and geometric metadata for a passive 3D `lumped_element` sheet.
#[derive(Clone, Debug)]
pub struct AssembledLumpedElement {
    pub bc: LumpedElementBc,
    pub d_hat: [f64; 3],
    pub w_hat: [f64; 3],
    pub n_hat: [f64; 3],
    pub length_m: f64,
    pub width_m: f64,
    pub triangles: Vec<[u32; 3]>,
    pub b_full: Vec<f64>,
    /// Unit-slot gap vector across left CPW slot (`V_1 = V_gnd_L - V_sig`), empty in `single` mode.
    pub b_1_full: Vec<f64>,
    /// Unit-slot gap vector across right CPW slot (`V_2 = V_gnd_R - V_sig`), empty in `single` mode.
    pub b_2_full: Vec<f64>,
    pub b_red: Vec<f64>,
    pub b_1_red: Vec<f64>,
    pub b_2_red: Vec<f64>,
}

impl AssembledLumpedElement {
    /// Applies a DOF-reduction closure to `b_full` and, when present, both 2-slot vectors.
    pub(crate) fn set_reduced<F: FnMut(&[f64]) -> Vec<f64>>(&mut self, mut restrict: F) {
        self.b_red = restrict(&self.b_full);
        if !self.b_1_full.is_empty() {
            self.b_1_red = restrict(&self.b_1_full);
            self.b_2_red = restrict(&self.b_2_full);
        }
    }

    /// Slot-to-slot differential vector `b_1 - b_2` (`V_gnd_L - V_gnd_R`) on full DOFs (`cpw_even` only).
    pub(crate) fn b_diff_full(&self) -> Vec<f64> {
        if self.b_1_full.is_empty() {
            Vec::new()
        } else {
            self.b_1_full.iter().zip(&self.b_2_full).map(|(&a, &b)| a - b).collect()
        }
    }

    /// Slot-to-slot differential vector `b_1 - b_2` (`V_gnd_L - V_gnd_R`) on reduced DOFs (`cpw_even` only).
    pub(crate) fn b_diff_red(&self) -> Vec<f64> {
        if self.b_1_red.is_empty() {
            Vec::new()
        } else {
            self.b_1_red.iter().zip(&self.b_2_red).map(|(&a, &b)| a - b).collect()
        }
    }
}

/// Complex 2D guided eigenmode profile `(E^+, H^+, E^~, H^~)` normalized to 1 W forward power.
#[derive(Clone, Debug)]
pub struct ComplexPortMode2d {
    pub freq_mid_hz: f64,
    pub neff_mid: C,
    pub beta_mid: C,
    pub z_wave_mid_ohm: f64,
    pub beta2_poly_c: [C; 3],
    pub right_et: Vec<C>,
    pub right_phi: Vec<C>,
    pub dual_et: Vec<C>,
    pub dual_phi: Vec<C>,
    pub biorth_norm: C,
    pub is_non_symmetric: bool,
    pub residual: f64,
}

/// Preassembled unilateral Huygens excitation and biorthogonal modal extraction data for `interior = true`.
#[derive(Clone, Debug)]
pub struct InteriorHuygensPort {
    /// Unit propagation direction pointing into the downstream DUT (+d) half-space.
    pub d_hat: [f64; 3],
    pub freq_mid_hz: f64,
    pub beta_mid: C,
    pub beta2_poly_c: [C; 3],
    /// Sparse full-DOF vector `(K_{V_-} x_Gamma)` from the `-d` adjacent cell sheath.
    pub f_k_full: Vec<(usize, C)>,
    /// Sparse full-DOF vector `(C_{V_-} x_Gamma)` from any `-d` conductive sheet/sheath terms.
    pub f_c_full: Vec<(usize, C)>,
    /// Sparse full-DOF vector `(M_{V_-} x_Gamma)` from the `-d` adjacent cell sheath.
    pub f_m_full: Vec<(usize, C)>,
    /// Sparse full-DOF electric current source `-j omega_mid mu_0 int_{Gamma_p} psi . (d_hat x H_mid^+) dS`.
    pub f_js_full: Vec<(usize, C)>,
    /// Sparse full-DOF electric modal extraction `1/(2 N_m) int_{Gamma_p} psi . (H_mid^~ x d_hat) dS`.
    pub r_e_full: Vec<(usize, C)>,
    /// Sparse full-DOF consistent Galerkin boundary flux stiffness term `(+j / (2 N_m mu_0)) x_tilde^T K_{V_+}`.
    pub r_k_full: Vec<(usize, C)>,
    /// Sparse full-DOF consistent Galerkin boundary flux mass term `(+j / (2 N_m mu_0)) x_tilde^T M_{V_+}`.
    pub r_m_full: Vec<(usize, C)>,
}

/// Assembled operators, 2D modal dispersion, and geometric metadata for one `waveport`.
#[derive(Clone, Debug)]
pub struct AssembledWavePort {
    pub bc: WavePortBc,
    pub n_out: [f64; 3],
    pub u_hat: [f64; 3],
    pub v_hat: [f64; 3],
    pub triangles: Vec<[u32; 3]>,
    /// Modal excitation/projection functional `(b_p)_a = int_{Gamma_p} mu_r^-1 (psi_a)_|| . e_hat_{t,p} dS` on full DOFs (`n`).
    pub b_full: Vec<f64>,
    /// Modal excitation/projection functional `b_p` on reduced DOFs (`nred`).
    pub b_red: Vec<f64>,
    /// Full-DOF waveport tangential boundary matrix `(W_p)_{ab} = int_{Gamma_p} mu_r^-1 (psi_a)_|| . (psi_b)_|| dS` (`n x n`).
    pub w_full: RCsr,
    /// Reduced-DOF waveport tangential boundary matrix `W_{p,red}` (`nred x nred`).
    pub w_red: RCsr,
    /// Quadratic dispersion coefficients `[c0, c1, c2]` for `beta_p^2(k0^2) = c0 + c1 * k0^2 + c2 * k0^4`.
    pub beta2_poly: [f64; 3],
    /// Minimum tracked 2D modal overlap across sweep anchors (`1.0` for single-frequency solves).
    pub min_mode_overlap: f64,
    /// Maximum 2D eigenresidual observed during waveport modal assembly.
    pub max_eigen_residual: f64,
    /// Per-anchor 2D port eigenresiduals collected during waveport assembly.
    pub eigen_residuals: Vec<f64>,
    /// Structured waveport diagnostics (e.g. mode overlap drop, below-cutoff dispersion warnings).
    pub warnings: Vec<nyx_physics::DiagnosticWarning>,
    /// True when solved via 2D electrostatic Laplace TEM (`bc.tem == true`).
    pub is_tem: bool,
    /// Characteristic impedance $Z_0 = \sqrt{L'/C'}$ computed from the 2D electrostatic Laplace TEM solve, if `is_tem`.
    pub z0_tem_ohm: Option<f64>,
    /// TEM per-unit-length capacitance $C'$ (F/m), if `is_tem`.
    pub tem_c_per_m: Option<f64>,
    /// TEM per-unit-length inductance $L'$ (H/m), if `is_tem`.
    pub tem_l_per_m: Option<f64>,
    /// Number of disjoint 2D conductor boundary components detected on the port cross-section.
    pub conductor_loops: usize,
    /// Midband modal effective refractive index $n_{\text{eff}} = \beta(f_{\text{mid}}) / k_0$.
    pub n_eff_mid: f64,
    /// Midband modal wave impedance $Z_{\text{wave}} = \omega \mu_0 / \beta$ (Ohm).
    pub z_wave_mid_ohm: f64,
    /// Unilateral Huygens excitation and biorthogonal extraction data when `bc.interior == true`.
    pub interior_huygens: Option<InteriorHuygensPort>,
    /// Complex biorthogonal modal functional on full DOFs when an exterior waveport touches PML or complex/anisotropic tensors.
    pub b_complex_full: Option<Vec<C>>,
    /// Complex modal functional reduced to `nred` DOFs by the driven solver.
    pub b_complex_red: Option<Vec<C>>,
    /// Complex quadratic dispersion coefficients `[c0, c1, c2]` for $\beta_p^2(k_0^2)$ when the exterior waveport is complex.
    pub beta2_poly_c: Option<[C; 3]>,
}

impl AssembledWavePort {
    /// Evaluates `(beta_p(omega), d(beta_p)/d(omega), d^2(beta_p)/d(omega)^2, z0_p(omega))` at angular frequency `omega` (rad/s),
    /// plus an optional warning if the fitted dispersion drops below cutoff (`beta_p^2 <= 0`).
    #[inline]
    pub fn beta_and_derivs_checked(
        &self,
        omega: f64,
    ) -> ((f64, f64, f64, f64), Option<nyx_physics::DiagnosticWarning>) {
        let k0 = omega / C0;
        let s = k0 * k0;
        let ds_dw = 2.0 * omega / (C0 * C0);
        let d2s_dw2 = 2.0 / (C0 * C0);
        let [c0, c1, c2] = self.beta2_poly;
        let raw_beta2 = c0 + c1 * s + c2 * s * s;
        let warning = if raw_beta2 <= 0.0 {
            Some(nyx_physics::DiagnosticWarning {
                code: "waveport_below_cutoff".into(),
                severity: nyx_physics::DiagnosticSeverity::Warning,
                message: format!(
                    "waveport '{}' mode {} is below cutoff at {:.6} GHz (beta^2 = {:.3e} <= 0; clamped to 1e-12)",
                    self.bc.name,
                    self.bc.mode,
                    omega / (2.0 * std::f64::consts::PI * 1e9),
                    raw_beta2
                ),
            })
        } else {
            None
        };
        let beta2 = raw_beta2.max(1e-12);
        let dbeta2_ds = c1 + 2.0 * c2 * s;
        let d2beta2_ds2 = 2.0 * c2;
        let dbeta2_dw = dbeta2_ds * ds_dw;
        let d2beta2_dw2 = d2beta2_ds2 * ds_dw * ds_dw + dbeta2_ds * d2s_dw2;
        let beta = beta2.sqrt();
        let dbeta_dw = 0.5 * dbeta2_dw / beta;
        let d2beta_dw2 = 0.5 * d2beta2_dw2 / beta - (dbeta_dw * dbeta_dw) / beta;
        let z0 = (omega * MU0 / beta).max(1e-12);
        ((beta, dbeta_dw, d2beta_dw2, z0), warning)
    }

    /// Evaluates `(beta_p(omega), d(beta_p)/d(omega), d^2(beta_p)/d(omega)^2, z0_p(omega))` at angular frequency `omega` (rad/s).
    #[inline]
    pub fn beta_and_derivs(&self, omega: f64) -> (f64, f64, f64, f64) {
        self.beta_and_derivs_checked(omega).0
    }

    /// Evaluates complex `(beta_p(omega), d(beta_p)/d(omega), d^2(beta_p)/d(omega)^2, z0_p(omega))` at `omega`,
    /// delegating to `beta_and_derivs_checked` when `beta2_poly_c` is `None`.
    #[inline]
    pub fn beta_and_derivs_complex_checked(
        &self,
        omega: f64,
    ) -> ((C, C, C, C), Option<nyx_physics::DiagnosticWarning>) {
        if let Some([c0, c1, c2]) = self.beta2_poly_c {
            let k0 = omega / C0;
            let s = k0 * k0;
            let ds_dw = 2.0 * omega / (C0 * C0);
            let d2s_dw2 = 2.0 / (C0 * C0);
            let raw_beta2 = c0 + c1 * s + c2 * (s * s);
            let warning = if raw_beta2.re <= 0.0 && raw_beta2.im.abs() <= 1e-6 * raw_beta2.norm().max(1.0) {
                Some(nyx_physics::DiagnosticWarning {
                    code: "waveport_below_cutoff".into(),
                    severity: nyx_physics::DiagnosticSeverity::Warning,
                    message: format!(
                        "waveport '{}' mode {} is below cutoff at {:.6} GHz (Re(beta^2) = {:.3e} <= 0)",
                        self.bc.name,
                        self.bc.mode,
                        omega / (2.0 * std::f64::consts::PI * 1e9),
                        raw_beta2.re
                    ),
                })
            } else {
                None
            };
            let beta2 = if raw_beta2.norm() > 1e-12 { raw_beta2 } else { c(1e-12, 0.0) };
            let beta = c_sqrt_fwd(beta2);
            let dbeta2_ds = c1 + c2 * (2.0 * s);
            let d2beta2_ds2 = c2 * 2.0;
            let dbeta2_dw = dbeta2_ds * ds_dw;
            let d2beta2_dw2 = d2beta2_ds2 * (ds_dw * ds_dw) + dbeta2_ds * d2s_dw2;
            let dbeta_dw = (dbeta2_dw * 0.5) / beta;
            let d2beta_dw2 = (d2beta2_dw2 * 0.5) / beta - (dbeta_dw * dbeta_dw) / beta;
            let z0 = c(omega * MU0, 0.0) / beta;
            ((beta, dbeta_dw, d2beta_dw2, z0), warning)
        } else {
            let ((b, db, d2b, z0), warn) = self.beta_and_derivs_checked(omega);
            ((c(b, 0.0), c(db, 0.0), c(d2b, 0.0), c(z0, 0.0)), warn)
        }
    }

    /// Evaluates complex `(beta_p(omega), d(beta_p)/d(omega), d^2(beta_p)/d(omega)^2, z0_p(omega))` at `omega`.
    #[inline]
    pub fn beta_and_derivs_complex(&self, omega: f64) -> (C, C, C, C) {
        self.beta_and_derivs_complex_checked(omega).0
    }
}

/// Validates and unit-normalizes `bc.direction` when present, requiring it when `bc.interior == true`.
pub(crate) fn resolve_waveport_direction(bc: &WavePortBc) -> Result<Option<[f64; 3]>, String> {
    match (bc.interior, bc.direction) {
        (_, Some(d)) => {
            let n2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
            if !d[0].is_finite() || !d[1].is_finite() || !d[2].is_finite() || !n2.is_finite() || n2 <= 0.0 {
                return Err(format!(
                    "waveport '{}': direction must be a finite non-zero 3-vector (got {d:?})",
                    bc.name
                ));
            }
            let nl = n2.sqrt();
            Ok(Some([d[0] / nl, d[1] / nl, d[2] / nl]))
        }
        (true, None) => Err(format!(
            "waveport '{}': interior=true requires a finite non-zero 'direction' propagation vector [dx, dy, dz]",
            bc.name
        )),
        (false, None) => Ok(None),
    }
}

/// Constructs an orthonormal right-handed cross-section basis `(u_hat, v_hat)` around `d_hat`
/// such that `u_hat x v_hat = +d_hat`.
pub(crate) fn right_handed_plane_axes(d_hat: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let ref_vec = if d_hat[0].abs() < 0.85 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let u_raw = cross3(ref_vec, d_hat);
    let ul = norm3(u_raw).max(1e-30);
    let u_hat = [u_raw[0] / ul, u_raw[1] / ul, u_raw[2] / ul];
    let v_raw = cross3(d_hat, u_hat);
    let vl = norm3(v_raw).max(1e-30);
    let v_hat = [v_raw[0] / vl, v_raw[1] / vl, v_raw[2] / vl];
    (u_hat, v_hat)
}

#[inline]
pub(crate) fn transpose_c3(m: &C3) -> C3 {
    [[m[0][0], m[1][0], m[2][0]], [m[0][1], m[1][1], m[2][1]], [m[0][2], m[1][2], m[2][2]]]
}

/// Rotates a 3D wafer constitutive tensor `T` into frame `R = [u_hat, v_hat, d_hat]` (`R^T T R`).
pub(crate) fn rotate_tensor_to_frame(t3: &C3, u_hat: [f64; 3], v_hat: [f64; 3], d_hat: [f64; 3]) -> C3 {
    let axes = [u_hat, v_hat, d_hat];
    let mut out = [[c(0.0, 0.0); 3]; 3];
    for a in 0..3 {
        for b in 0..3 {
            let mut acc = c(0.0, 0.0);
            for i in 0..3 {
                for j in 0..3 {
                    acc += t3[i][j] * (axes[a][i] * axes[b][j]);
                }
            }
            out[a][b] = acc;
        }
    }
    out
}

#[inline]
fn real_vec_to_c3(v: [f64; 3]) -> [C; 3] {
    [c(v[0], 0.0), c(v[1], 0.0), c(v[2], 0.0)]
}

#[inline]
pub(crate) fn cross3_c_r(a: [C; 3], b: [f64; 3]) -> [C; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

#[inline]
pub(crate) fn cross3_r_c(a: [f64; 3], b: [C; 3]) -> [C; 3] {
    [b[2] * a[1] - b[1] * a[2], b[0] * a[2] - b[2] * a[0], b[1] * a[0] - b[0] * a[1]]
}

#[inline]
pub(crate) fn dot3_c_r(a: [C; 3], b: [f64; 3]) -> C {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
pub(crate) fn c_sqrt_fwd(z: C) -> C {
    let r = z.sqrt();
    if r.re < -1e-12 * r.norm() || (r.re.abs() <= 1e-12 * r.norm() && r.im > 0.0) {
        -r
    } else {
        r
    }
}

/// Evaluates complex 2D waveguide mode `beta(omega)`, `(s_e(omega), s_h(omega))` maintaining 1 W power normalization.
#[inline]
pub(crate) fn eval_huygens_freq_scales(beta2_poly_c: [C; 3], freq_mid_hz: f64, beta_mid: C, omega: f64) -> (C, C, C) {
    let omega_mid = (2.0 * PI * freq_mid_hz).max(1e-30);
    if (omega - omega_mid).abs() <= 1e-12 * omega_mid {
        return (beta_mid, c(1.0, 0.0), c(1.0, 0.0));
    }
    let s = (omega / C0).powi(2);
    let [c0, c1, c2] = beta2_poly_c;
    let beta_c = c_sqrt_fwd(c0 + c1 * s + c2 * s * s);
    let beta_safe = if beta_c.norm() > 1e-30 { beta_c } else { c(1e-30, 0.0) };
    let z_ratio = (beta_mid / beta_safe) * (omega / omega_mid);
    let s_e = c_sqrt_fwd(z_ratio);
    let s_e_safe = if s_e.norm() > 1e-30 { s_e } else { c(1.0, 0.0) };
    let s_h = c(1.0, 0.0) / s_e_safe;
    (beta_safe, s_e_safe, s_h)
}

/// Solves the small surface tangential $L^2$ projection `M_{Gamma_p} x_{Gamma_p} = r` on non-fixed port DOFs,
/// optionally solving a second dual RHS in the same Cholesky factorization for non-symmetric ports.
pub(crate) fn solve_spd_surface_projection(
    free_gamma_dofs: &[usize],
    dof_to_loc: &HashMap<usize, usize>,
    triplets: &[(usize, usize, f64)],
    rhs_loc: &[C],
    rhs_dual_loc: Option<&[C]>,
) -> Result<(Vec<(usize, C)>, Vec<(usize, C)>), String> {
    let m = free_gamma_dofs.len();
    if m == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let mut diag = vec![0.0_f64; m];
    let mut coo = Coo::new(m, m);
    for &(ga, gb, val) in triplets {
        if let (Some(&la), Some(&lb)) = (dof_to_loc.get(&ga), dof_to_loc.get(&gb)) {
            if la == lb {
                diag[la] += val;
            }
            coo.push(la, lb, val);
        }
    }
    let max_diag = diag.iter().copied().fold(0.0_f64, f64::max);
    if max_diag <= 0.0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let mut active_loc = Vec::with_capacity(m);
    let mut loc_to_act = vec![usize::MAX; m];
    for (i, &d) in diag.iter().enumerate() {
        if d > 1e-18 * max_diag {
            loc_to_act[i] = active_loc.len();
            active_loc.push(i);
        }
    }
    let ma = active_loc.len();
    if ma == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let mut coo_act = Coo::new(ma, ma);
    for &(ga, gb, val) in triplets {
        if let (Some(&la), Some(&lb)) = (dof_to_loc.get(&ga), dof_to_loc.get(&gb)) {
            let aa = loc_to_act[la];
            let ab = loc_to_act[lb];
            if aa != usize::MAX && ab != usize::MAX {
                coo_act.push(aa, ab, val);
            }
        }
    }
    let m_csr = coo_act.to_csr();
    let mut fac = ShiftedFactorization::<f64>::new(&m_csr, None, Definiteness::PositiveDefinite)
        .map_err(|e| format!("surface projection factor init failed: {e}"))?;
    fac.set_shift(0.0).map_err(|e| format!("surface projection Cholesky failed: {e}"))?;
    let ncols = if rhs_dual_loc.is_some() { 4 } else { 2 };
    let mut rhs_cols = vec![0.0_f64; ncols * ma];
    for (a_idx, &l_idx) in active_loc.iter().enumerate() {
        rhs_cols[a_idx] = rhs_loc[l_idx].re;
        rhs_cols[ma + a_idx] = rhs_loc[l_idx].im;
    }
    if let Some(d_loc) = rhs_dual_loc {
        for (a_idx, &l_idx) in active_loc.iter().enumerate() {
            rhs_cols[2 * ma + a_idx] = d_loc[l_idx].re;
            rhs_cols[3 * ma + a_idx] = d_loc[l_idx].im;
        }
    }
    fac.solve_block_in_place(&mut rhs_cols, ncols).map_err(|e| format!("surface projection solve failed: {e}"))?;
    let mut out = Vec::with_capacity(ma);
    let mut out_dual = Vec::with_capacity(if rhs_dual_loc.is_some() { ma } else { 0 });
    for (a_idx, &l_idx) in active_loc.iter().enumerate() {
        let z = c(rhs_cols[a_idx], rhs_cols[ma + a_idx]);
        if z.norm_sqr() > 0.0 {
            out.push((free_gamma_dofs[l_idx], z));
        }
        if rhs_dual_loc.is_some() {
            let zd = c(rhs_cols[2 * ma + a_idx], rhs_cols[3 * ma + a_idx]);
            if zd.norm_sqr() > 0.0 {
                out_dual.push((free_gamma_dofs[l_idx], zd));
            }
        }
    }
    if rhs_dual_loc.is_none() {
        out_dual = out.clone();
    }
    Ok((out, out_dual))
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn eval_complex_eh_from_components(
    u_hat: [f64; 3],
    v_hat: [f64; 3],
    d_hat: [f64; 3],
    omega: f64,
    beta: C,
    eu: C,
    ev: C,
    curl_e: C,
    gu: C,
    gv: C,
    mui_3d_eval: &C3,
    is_non_symmetric_dual: bool,
) -> ([C; 3], [C; 3]) {
    let mui_loc_raw = rotate_tensor_to_frame(mui_3d_eval, u_hat, v_hat, d_hat);
    let mui_loc = if is_non_symmetric_dual { transpose_c3(&mui_loc_raw) } else { mui_loc_raw };
    let jb = c(0.0, 1.0) * beta;
    let ce_loc = [jb * (ev + gv), -jb * (eu + gu), curl_e];
    let mce = c3_mul_vec(&mui_loc, ce_loc);
    let h_pref = c(0.0, 1.0 / omega.max(1e-300) / MU0);
    let h_loc = [mce[0] * h_pref, mce[1] * h_pref, mce[2] * h_pref];
    let e3 = [eu * u_hat[0] + ev * v_hat[0], eu * u_hat[1] + ev * v_hat[1], eu * u_hat[2] + ev * v_hat[2]];
    let h3 = [
        h_loc[0] * u_hat[0] + h_loc[1] * v_hat[0],
        h_loc[0] * u_hat[1] + h_loc[1] * v_hat[1],
        h_loc[0] * u_hat[2] + h_loc[1] * v_hat[2],
    ];
    (e3, h3)
}

/// Evaluates a complex 2D guided eigenmode `(e_loc, h_loc)` in right-handed `(u_hat, v_hat, d_hat)`
/// and returns 3D vectors `(e3, h3)` in wafer coordinates.
#[allow(clippy::too_many_arguments)]
pub(crate) fn eval_complex_port_mode_eh_in_tri(
    mesh_2d: &SimplexMesh,
    geo_2d: &Geometry,
    cd_2d: &femcore::edge::CellData,
    order: usize,
    u_hat: [f64; 3],
    v_hat: [f64; 3],
    d_hat: [f64; 3],
    origin_3d: [f64; 3],
    omega: f64,
    beta: C,
    et: &[C],
    phi: &[C],
    mui_3d_eval: &C3,
    is_non_symmetric_dual: bool,
    tri_2d: usize,
    lam_2d: &[f64; 3],
) -> ([C; 3], [C; 3]) {
    let nloc_e = if order == 1 { 3 } else { 8 };
    let mut w2 = vec![[0.0; 2]; nloc_e];
    let mut curl2 = vec![0.0; nloc_e];
    let g2 = tri_g(geo_2d, tri_2d);
    edge_basis(lam_2d, &g2, &cd_2d.sign[tri_2d], order, &mut w2, &mut curl2);
    let mut eu = c(0.0, 0.0);
    let mut ev = c(0.0, 0.0);
    let mut curl_e = c(0.0, 0.0);
    for s in 0..nloc_e {
        let coef = et[cd_2d.gdofs[tri_2d][s]];
        eu += coef * w2[s][0];
        ev += coef * w2[s][1];
        curl_e += coef * curl2[s];
    }
    let (_, dn) = shape(lam_2d, order);
    let mut pd = Vec::new();
    mesh_2d.cell_dofs(tri_2d, order, &mut pd);
    let mut gu = c(0.0, 0.0);
    let mut gv = c(0.0, 0.0);
    for (a, &dof) in pd.iter().enumerate() {
        let pf = phi[dof];
        let mut dnu = 0.0;
        let mut dnv = 0.0;
        for k in 0..3 {
            dnu += dn[a * 3 + k] * geo_2d.g[tri_2d * 6 + k * 2];
            dnv += dn[a * 3 + k] * geo_2d.g[tri_2d * 6 + k * 2 + 1];
        }
        gu += pf * dnu;
        gv += pf * dnv;
    }
    let _ = origin_3d;
    eval_complex_eh_from_components(
        u_hat,
        v_hat,
        d_hat,
        omega,
        beta,
        eu,
        ev,
        curl_e,
        gu,
        gv,
        mui_3d_eval,
        is_non_symmetric_dual,
    )
}

/// Evaluates a complex 2D guided eigenmode inside a native 2D `Tri`/`Quad` cell of `MixedDiscretisation`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn eval_complex_port_mode_eh_in_mixed_cell(
    mesh_2d: &MixedDiscretisation,
    ned_2d: &NedMixed,
    phi_map: &MixedLagrangeDofMap,
    phi_space: LagrangeSpace,
    u_hat: [f64; 3],
    v_hat: [f64; 3],
    d_hat: [f64; 3],
    origin_3d: [f64; 3],
    omega: f64,
    beta: C,
    et: &[C],
    phi: &[C],
    mui_3d_eval: &C3,
    is_non_symmetric_dual: bool,
    cell_2d: usize,
    xi_2d: [f64; 2],
) -> ([C; 3], [C; 3]) {
    let iso = IsoparametricCell::from_mesh(mesh_2d, cell_2d);
    let xi3 = [xi_2d[0], xi_2d[1], 0.0];
    let mut scratch = NedEvalScratch::new();
    let mut w2 = Vec::new();
    let mut curl2 = Vec::new();
    let jac = eval_cell_basis_2d(mesh_2d, ned_2d, cell_2d, &iso, &xi3, &mut scratch, &mut w2, &mut curl2);
    let cdofs = ned_2d.cell_dofs(cell_2d);
    let mut eu = c(0.0, 0.0);
    let mut ev = c(0.0, 0.0);
    let mut curl_e = c(0.0, 0.0);
    for (s, &dof) in cdofs.iter().enumerate() {
        let coef = et[dof];
        eu += coef * w2[s][0];
        ev += coef * w2[s][1];
        curl_e += coef * curl2[s];
    }
    let mut nv_s = Vec::new();
    let mut dxi_s = Vec::new();
    lagrange_shape_into(iso.cell_type, phi_space, &xi3, &mut nv_s, &mut dxi_s);
    let pd = phi_map.cell_dofs(cell_2d);
    let mut gu = c(0.0, 0.0);
    let mut gv = c(0.0, 0.0);
    for (a, &dof) in pd.iter().enumerate() {
        let pf = phi[dof];
        let g3 = jac.map_grad(dxi_s[a]);
        gu += pf * g3[0];
        gv += pf * g3[1];
    }
    let _ = origin_3d;
    eval_complex_eh_from_components(
        u_hat,
        v_hat,
        d_hat,
        omega,
        beta,
        eu,
        ev,
        curl_e,
        gu,
        gv,
        mui_3d_eval,
        is_non_symmetric_dual,
    )
}

/// Assembles the normalized complex-symmetric exterior waveport modal functional `b_{c,p}`
/// from pre-evaluated `(e_p, h_p, xq_3d)` quadrature samples in `d_inward` right-handed port coordinates.
#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_complex_exterior_b_from_eh_samples(
    n_dofs: usize,
    u_hat: [f64; 3],
    v_hat: [f64; 3],
    d_inward: [f64; 3],
    omega_mid: f64,
    beta_mid: C,
    bnd_dofs_all: &[Vec<usize>],
    weights_all: &[Vec<f64>],
    psi_q_all: &[Vec<Vec<[f64; 3]>>],
    eh_samples_all: &[Vec<([C; 3], [C; 3], [f64; 3])>],
) -> Vec<C> {
    let mut norm_c = c(0.0, 0.0);
    let mut uc = 0.0_f64;
    let mut vc = 0.0_f64;
    let mut area_tot = 0.0_f64;
    for (wqs, samples) in weights_all.iter().zip(eh_samples_all) {
        for (&wq, &(ep, hp, xq)) in wqs.iter().zip(samples) {
            norm_c += dot3_c_r(cross3_c(ep, hp), d_inward) * wq;
            uc += wq * dot3(xq, u_hat);
            vc += wq * dot3(xq, v_hat);
            area_tot += wq;
        }
    }
    uc /= area_tot.max(1e-300);
    vc /= area_tot.max(1e-300);
    let span = area_tot.sqrt().max(1e-12);
    let norm_safe = if norm_c.norm() > 1e-300 { norm_c } else { c(1e-300, 0.0) };
    let inv_sqrt_nc = c(1.0, 0.0) / c_sqrt_fwd(norm_safe);

    // Align canonical +/- sign along `u_hat + v_hat / pi` so parallel opposite exterior ports agree in phase.
    let pref_dir = [
        u_hat[0] + std::f64::consts::FRAC_1_PI * v_hat[0],
        u_hat[1] + std::f64::consts::FRAC_1_PI * v_hat[1],
        u_hat[2] + std::f64::consts::FRAC_1_PI * v_hat[2],
    ];
    let (mut m0, mut m1, mut peak_val, mut peak_mag2) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0), -1.0_f64);
    for (wqs, samples) in weights_all.iter().zip(eh_samples_all) {
        for (&wq, &(ep, _, xq)) in wqs.iter().zip(samples) {
            let e_norm = [ep[0] * inv_sqrt_nc, ep[1] * inv_sqrt_nc, ep[2] * inv_sqrt_nc];
            let proj = dot3_c_r(e_norm, pref_dir);
            let uq = (dot3(xq, u_hat) - uc) / span;
            let vq = (dot3(xq, v_hat) - vc) / span;
            m0 += proj * wq;
            m1 += proj * (wq * (uq + 0.2718281828 * vq));
            let mag2 = e_norm[0].norm_sqr() + e_norm[1].norm_sqr() + e_norm[2].norm_sqr();
            if mag2 > peak_mag2 + 1e-12 && proj.norm() > 1e-6 * mag2.sqrt() {
                peak_mag2 = mag2;
                peak_val = proj;
            }
        }
    }
    let sel = if m0.norm() > 1e-4 * span {
        m0
    } else if m1.norm() > 1e-5 * span {
        m1
    } else {
        peak_val
    };
    let sign =
        if sel.re < -1e-12 * sel.norm() || (sel.re.abs() <= 1e-12 * sel.norm() && sel.im < 0.0) { -1.0 } else { 1.0 };

    let beta_safe = if beta_mid.norm() > 1e-30 { beta_mid } else { c(1e-30, 0.0) };
    let z_wave_mid_c = c(omega_mid * MU0, 0.0) / beta_safe;
    let scale_w = c_sqrt_fwd(z_wave_mid_c) * inv_sqrt_nc * sign;

    let mut b_complex_full = vec![c(0.0, 0.0); n_dofs];
    for ((bnd_dofs, wqs), (psi_q, samples)) in
        bnd_dofs_all.iter().zip(weights_all).zip(psi_q_all.iter().zip(eh_samples_all))
    {
        for (q, &wq) in wqs.iter().enumerate() {
            let pq = &psi_q[q];
            let hp = samples[q].1;
            let wc = cross3_c_r(hp, d_inward);
            let wc_s = [wc[0] * scale_w, wc[1] * scale_w, wc[2] * scale_w];
            for (a, &dof) in bnd_dofs.iter().enumerate() {
                b_complex_full[dof] += dot3_c_r(wc_s, pq[a]) * wq;
            }
        }
    }
    b_complex_full
}

/// 2D port cross-section mesh representation (`Simplex` triangles or native `Mixed` Tri+Quad).
#[derive(Clone, Copy)]
pub(crate) enum PortMesh2d<'a> {
    Simplex(&'a SimplexMesh),
    Mixed(&'a MixedDiscretisation),
}

enum Port2dGeom<'a> {
    Simplex { mesh: &'a SimplexMesh, geo: Geometry, cd: femcore::edge::CellData },
    Mixed { mesh: &'a MixedDiscretisation, ned: NedMixed, phi_map: MixedLagrangeDofMap, phi_space: LagrangeSpace },
}

impl<'a> Port2dGeom<'a> {
    fn new(port_mesh: PortMesh2d<'a>, order: usize) -> Self {
        match port_mesh {
            PortMesh2d::Simplex(mesh) => Self::Simplex { mesh, geo: geometry(mesh), cd: cell_data(mesh, order) },
            PortMesh2d::Mixed(mesh) => {
                let phi_space = if order == 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Tensor };
                Self::Mixed {
                    mesh,
                    ned: NedMixed::new(mesh, order),
                    phi_map: MixedLagrangeDofMap::new(mesh, phi_space),
                    phi_space,
                }
            }
        }
    }

    fn n_cells(&self) -> usize {
        match self {
            Self::Simplex { mesh, .. } => mesh.n_cells(),
            Self::Mixed { mesh, .. } => mesh.n_cells(),
        }
    }

    fn for_each_et_qp(
        &self,
        is_pml_cell: &[bool],
        skip_pml: bool,
        et: &[C],
        order: usize,
        mut f: impl FnMut(usize, bool, [f64; 2], f64, C, C),
    ) {
        match self {
            Self::Simplex { mesh, geo, cd } => {
                let quad2 = quad_rule(2, 4);
                let nloc_e = if order == 1 { 3 } else { 8 };
                let mut w2 = vec![[0.0; 2]; nloc_e];
                let mut curl2 = vec![0.0; nloc_e];
                for ci in 0..mesh.n_cells() {
                    let is_pml = is_pml_cell[ci];
                    if skip_pml && is_pml {
                        continue;
                    }
                    let vs = mesh.cell(ci);
                    let (p0, p1, p2) =
                        (mesh.point(vs[0] as usize), mesh.point(vs[1] as usize), mesh.point(vs[2] as usize));
                    let g2 = tri_g(geo, ci);
                    for (q, l) in quad2.lam.iter().enumerate() {
                        edge_basis(l, &g2, &cd.sign[ci], order, &mut w2, &mut curl2);
                        let (mut eu, mut ev) = (c(0.0, 0.0), c(0.0, 0.0));
                        for s in 0..nloc_e {
                            let coef = et[cd.gdofs[ci][s]];
                            eu += coef * w2[s][0];
                            ev += coef * w2[s][1];
                        }
                        let xq =
                            [l[0] * p0[0] + l[1] * p1[0] + l[2] * p2[0], l[0] * p0[1] + l[1] * p1[1] + l[2] * p2[1]];
                        f(ci, is_pml, xq, quad2.w[q] * geo.vol[ci], eu, ev);
                    }
                }
            }
            Self::Mixed { mesh, ned, .. } => {
                let mut scratch = NedEvalScratch::new();
                let mut w2 = Vec::new();
                let mut curl2 = Vec::new();
                for ci in 0..mesh.n_cells() {
                    let is_pml = is_pml_cell[ci];
                    if skip_pml && is_pml {
                        continue;
                    }
                    let iso = IsoparametricCell::from_mesh(mesh, ci);
                    let deg = mixed_cell_quad_degree(mesh, ci, iso.curved, is_pml).max(4);
                    let rule = quad_rule_mixed(iso.cell_type, deg);
                    let cdofs = ned.cell_dofs(ci);
                    for (xi, &w_ref) in rule.pts.iter().zip(&rule.w) {
                        let jac = eval_cell_basis_2d(mesh, ned, ci, &iso, xi, &mut scratch, &mut w2, &mut curl2);
                        let (mut eu, mut ev) = (c(0.0, 0.0), c(0.0, 0.0));
                        for (s, &dof) in cdofs.iter().enumerate() {
                            let coef = et[dof];
                            eu += coef * w2[s][0];
                            ev += coef * w2[s][1];
                        }
                        f(ci, is_pml, [jac.x[0], jac.x[1]], w_ref * jac.det.abs(), eu, ev);
                    }
                }
            }
        }
    }
}

/// Shared input descriptor for solving complex anisotropic + `EmPmlTable` 2D port eigenmodes on Tet & Mixed meshes.
pub(crate) struct PortComplexSolveInput<'a> {
    pub bc: &'a WavePortBc,
    pub mesh_2d: PortMesh2d<'a>,
    pub order: usize,
    pub origin_3d: [f64; 3],
    pub u_hat: [f64; 3],
    pub v_hat: [f64; 3],
    pub d_hat: [f64; 3],
    pub tri_cell_3d: &'a [usize],
    pub cell_labels_3d: &'a [i32],
    pub eps_3d: CellRef<'a, C3>,
    pub mu_inv_3d: CellRef<'a, C3>,
    pub pml_3d: Option<&'a EmPmlTable>,
    pub ibc_2d: &'a [SurfaceImpedanceBc],
    pub f_min: f64,
    pub f_max: f64,
}

#[allow(clippy::too_many_arguments)]
fn finalize_complex_port_assembly(
    a_full: &femcore::linalg::csr::CCsr,
    b_coo: CCoo,
    a1_coo: CCoo,
    has_coupling: bool,
    free: Vec<usize>,
    n_tot: usize,
    net: usize,
    k0: f64,
    is_non_symmetric: bool,
    is_pml_tri: Vec<bool>,
) -> (ModeAssemblyC, bool, Vec<bool>) {
    let mut b_full = b_coo.to_csr();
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
    (ModeAssemblyC { a: af, b: bf, a1, free, n_tot, net, k0, is_non_symmetric }, is_non_symmetric, is_pml_tri)
}

#[allow(clippy::too_many_arguments)]
fn assemble_port_mode_complex_2d_at(
    geom: &Port2dGeom<'_>,
    inp: &PortComplexSolveInput<'_>,
    freq: f64,
) -> Result<(ModeAssemblyC, bool, Vec<bool>), String> {
    let order = inp.order;
    let nc = geom.n_cells();
    let k0 = 2.0 * PI * freq / C0;
    let k2 = c(k0 * k0, 0.0);

    let mut is_pml_tri = Vec::with_capacity(nc);
    let mut is_non_symmetric = false;
    for &c3 in inp.tri_cell_3d.iter().take(nc) {
        let pml_flag = inp.pml_3d.is_some_and(|p| p.is_pml(c3));
        is_pml_tri.push(pml_flag);
        let e0 = *inp.eps_3d.get_cell(inp.cell_labels_3d, c3);
        let m0 = *inp.mu_inv_3d.get_cell(inp.cell_labels_3d, c3);
        if is_c3_non_symmetric(&e0) || is_c3_non_symmetric(&m0) {
            is_non_symmetric = true;
        }
    }

    match geom {
        Port2dGeom::Simplex { mesh, geo, cd } => {
            let (nv, ne) = (mesh.n_points(), mesh.n_edges());
            let net = cd.net;
            let nphi = mesh.n_dofs(order);
            let nl = mesh.nloc(order);
            let nloc_e = if order == 1 { 3 } else { 8 };
            let quad4 = quad_rule(2, 4);
            let quad6 = quad_rule(2, 6);
            let tab4: Vec<(Vec<f64>, Vec<f64>)> = quad4.lam.iter().map(|l| shape(l, order)).collect();
            let tab6: Vec<(Vec<f64>, Vec<f64>)> = quad6.lam.iter().map(|l| shape(l, order)).collect();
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
                let c3 = inp.tri_cell_3d[ci];
                let is_pml = is_pml_tri[ci];
                let e0 = *inp.eps_3d.get_cell(inp.cell_labels_3d, c3);
                let m0 = *inp.mu_inv_3d.get_cell(inp.cell_labels_3d, c3);
                let g = tri_g(geo, ci);
                let area = geo.vol[ci];
                let vs = mesh.cell(ci);
                let pts = [mesh.point(vs[0] as usize), mesh.point(vs[1] as usize), mesh.point(vs[2] as usize)];
                let (qrule, tab) = if is_pml { (&quad6, &tab6) } else { (&quad4, &tab4) };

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
                    let xq_2d = [
                        l[0] * pts[0][0] + l[1] * pts[1][0] + l[2] * pts[2][0],
                        l[0] * pts[0][1] + l[1] * pts[1][1] + l[2] * pts[2][1],
                    ];
                    let xq_3d = [
                        inp.origin_3d[0] + xq_2d[0] * inp.u_hat[0] + xq_2d[1] * inp.v_hat[0],
                        inp.origin_3d[1] + xq_2d[0] * inp.u_hat[1] + xq_2d[1] * inp.v_hat[1],
                        inp.origin_3d[2] + xq_2d[0] * inp.u_hat[2] + xq_2d[1] * inp.v_hat[2],
                    ];
                    let (e3, m3) =
                        if is_pml { inp.pml_3d.expect("pml_3d set").eval_3d(c3, e0, m0, xq_3d) } else { (e0, m0) };
                    let ep = rotate_tensor_to_frame(&e3, inp.u_hat, inp.v_hat, inp.d_hat);
                    let mui = rotate_tensor_to_frame(&m3, inp.u_hat, inp.v_hat, inp.d_hat);
                    add_waveguide_complex_point_full(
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

            add_ibc_2d_waveguide(mesh, order, freq, &[1], inp.ibc_2d, &mut a_coo, &mut b_coo)?;
            let a_full = a_coo.to_csr();
            let (be, bn) = pec_edges_and_nodes_2d(mesh, &[1], inp.ibc_2d, &[2]);
            let mut fixed: Vec<usize> = be.clone();
            if order == 2 {
                fixed.extend(be.iter().map(|&e| ne + e));
            }
            fixed.extend(bn.iter().map(|&v| net + v));
            if order == 2 {
                fixed.extend(be.iter().map(|&e| net + nv + e));
            }
            let free = free_dofs(n_tot, &fixed);
            Ok(finalize_complex_port_assembly(
                &a_full,
                b_coo,
                a1_coo,
                has_coupling,
                free,
                n_tot,
                net,
                k0,
                is_non_symmetric,
                is_pml_tri,
            ))
        }
        Port2dGeom::Mixed { mesh, ned, phi_map, phi_space } => {
            let nv = mesh.n_points();
            let net = ned.n_dofs;
            let nphi = phi_map.n_dofs;
            let n_tot = net + nphi;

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
                let c3 = inp.tri_cell_3d[ci];
                let is_pml = is_pml_tri[ci];
                let e0 = *inp.eps_3d.get_cell(inp.cell_labels_3d, c3);
                let m0 = *inp.mu_inv_3d.get_cell(inp.cell_labels_3d, c3);
                let iso = IsoparametricCell::from_mesh(mesh, ci);
                let deg = mixed_cell_quad_degree(mesh, ci, iso.curved, is_pml);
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
                    let jac = eval_cell_basis_2d(mesh, ned, ci, &iso, xi, &mut scratch, &mut w, &mut curl);
                    lagrange_shape_into(iso.cell_type, *phi_space, xi, &mut nv_s, &mut dxi_s);
                    for a in 0..nl {
                        let g3 = jac.map_grad(dxi_s[a]);
                        gn[a] = [g3[0], g3[1]];
                    }
                    let xq_2d = [jac.x[0], jac.x[1]];
                    let xq_3d = [
                        inp.origin_3d[0] + xq_2d[0] * inp.u_hat[0] + xq_2d[1] * inp.v_hat[0],
                        inp.origin_3d[1] + xq_2d[0] * inp.u_hat[1] + xq_2d[1] * inp.v_hat[1],
                        inp.origin_3d[2] + xq_2d[0] * inp.u_hat[2] + xq_2d[1] * inp.v_hat[2],
                    ];
                    let (e3, m3) =
                        if is_pml { inp.pml_3d.expect("pml_3d set").eval_3d(c3, e0, m0, xq_3d) } else { (e0, m0) };
                    let ep = rotate_tensor_to_frame(&e3, inp.u_hat, inp.v_hat, inp.d_hat);
                    let mui = rotate_tensor_to_frame(&m3, inp.u_hat, inp.v_hat, inp.d_hat);
                    add_waveguide_complex_point_full(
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

            add_ibc_2d_waveguide_mixed(mesh, ned, phi_map, freq, &[1], inp.ibc_2d, &mut a_coo, &mut b_coo)?;
            let a_full = a_coo.to_csr();
            let (be, bn) = pec_edges_and_nodes_2d_mixed(mesh, &[1], inp.ibc_2d, &[2], Symmetry::None)?;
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
            Ok(finalize_complex_port_assembly(
                &a_full,
                b_coo,
                a1_coo,
                has_coupling,
                free,
                n_tot,
                net,
                k0,
                is_non_symmetric,
                is_pml_tri,
            ))
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn eval_port_cross_integrals(
    geom: &Port2dGeom<'_>,
    inp: &PortComplexSolveInput<'_>,
    is_pml_tri: &[bool],
    freq: f64,
    beta_left: C,
    et_left: &[C],
    phi_left: &[C],
    dual_left_nonsym: bool,
    beta_right: C,
    et_right: &[C],
    phi_right: &[C],
    only_physical: bool,
    conjugate_left_power: bool,
) -> C {
    let omega = (2.0 * PI * freq).max(1e-300);
    let any_phys = is_pml_tri.iter().any(|&p| !p);
    let skip_pml = only_physical && any_phys;
    let mut acc = c(0.0, 0.0);

    match geom {
        Port2dGeom::Simplex { mesh, geo, cd } => {
            let quad2 = quad_rule(2, 4);
            for ci in 0..mesh.n_cells() {
                let is_pml = is_pml_tri[ci];
                if skip_pml && is_pml {
                    continue;
                }
                let c3 = inp.tri_cell_3d[ci];
                let m0 = *inp.mu_inv_3d.get_cell(inp.cell_labels_3d, c3);
                let e0 = *inp.eps_3d.get_cell(inp.cell_labels_3d, c3);
                let vs = mesh.cell(ci);
                let pts = [mesh.point(vs[0] as usize), mesh.point(vs[1] as usize), mesh.point(vs[2] as usize)];
                let area = geo.vol[ci];
                for (q, l) in quad2.lam.iter().enumerate() {
                    let xq_2d = [
                        l[0] * pts[0][0] + l[1] * pts[1][0] + l[2] * pts[2][0],
                        l[0] * pts[0][1] + l[1] * pts[1][1] + l[2] * pts[2][1],
                    ];
                    let xq_3d = [
                        inp.origin_3d[0] + xq_2d[0] * inp.u_hat[0] + xq_2d[1] * inp.v_hat[0],
                        inp.origin_3d[1] + xq_2d[0] * inp.u_hat[1] + xq_2d[1] * inp.v_hat[1],
                        inp.origin_3d[2] + xq_2d[0] * inp.u_hat[2] + xq_2d[1] * inp.v_hat[2],
                    ];
                    let (_, m3) = if is_pml && !only_physical {
                        inp.pml_3d.expect("pml_3d set").eval_3d(c3, e0, m0, xq_3d)
                    } else {
                        (e0, m0)
                    };
                    let lam_arr = [l[0], l[1], l[2]];
                    let (e_l, _) = eval_complex_port_mode_eh_in_tri(
                        mesh,
                        geo,
                        cd,
                        inp.order,
                        inp.u_hat,
                        inp.v_hat,
                        inp.d_hat,
                        inp.origin_3d,
                        omega,
                        beta_left,
                        et_left,
                        phi_left,
                        &m3,
                        dual_left_nonsym,
                        ci,
                        &lam_arr,
                    );
                    let (_, h_r) = eval_complex_port_mode_eh_in_tri(
                        mesh,
                        geo,
                        cd,
                        inp.order,
                        inp.u_hat,
                        inp.v_hat,
                        inp.d_hat,
                        inp.origin_3d,
                        omega,
                        beta_right,
                        et_right,
                        phi_right,
                        &m3,
                        false,
                        ci,
                        &lam_arr,
                    );
                    let e_dot = cross3_c(
                        e_l,
                        if conjugate_left_power { [h_r[0].conj(), h_r[1].conj(), h_r[2].conj()] } else { h_r },
                    );
                    let wq = quad2.w[q] * area;
                    acc += dot3_c_r(e_dot, inp.d_hat) * wq;
                }
            }
        }
        Port2dGeom::Mixed { mesh, ned, phi_map, phi_space } => {
            let mut nv_s = Vec::new();
            let mut dxi_s = Vec::new();
            for ci in 0..mesh.n_cells() {
                let is_pml = is_pml_tri[ci];
                if skip_pml && is_pml {
                    continue;
                }
                let c3 = inp.tri_cell_3d[ci];
                let m0 = *inp.mu_inv_3d.get_cell(inp.cell_labels_3d, c3);
                let e0 = *inp.eps_3d.get_cell(inp.cell_labels_3d, c3);
                let iso = IsoparametricCell::from_mesh(mesh, ci);
                let deg = mixed_cell_quad_degree(mesh, ci, iso.curved, is_pml && !only_physical).max(4);
                let rule = quad_rule_mixed(iso.cell_type, deg);
                for (xi, &w_ref) in rule.pts.iter().zip(&rule.w) {
                    let jac = iso.eval_safe_into(xi, &mut nv_s, &mut dxi_s);
                    let xq_2d = [jac.x[0], jac.x[1]];
                    let xq_3d = [
                        inp.origin_3d[0] + xq_2d[0] * inp.u_hat[0] + xq_2d[1] * inp.v_hat[0],
                        inp.origin_3d[1] + xq_2d[0] * inp.u_hat[1] + xq_2d[1] * inp.v_hat[1],
                        inp.origin_3d[2] + xq_2d[0] * inp.u_hat[2] + xq_2d[1] * inp.v_hat[2],
                    ];
                    let (_, m3) = if is_pml && !only_physical {
                        inp.pml_3d.expect("pml_3d set").eval_3d(c3, e0, m0, xq_3d)
                    } else {
                        (e0, m0)
                    };
                    let xi2 = [xi[0], xi[1]];
                    let (e_l, _) = eval_complex_port_mode_eh_in_mixed_cell(
                        mesh,
                        ned,
                        phi_map,
                        *phi_space,
                        inp.u_hat,
                        inp.v_hat,
                        inp.d_hat,
                        inp.origin_3d,
                        omega,
                        beta_left,
                        et_left,
                        phi_left,
                        &m3,
                        dual_left_nonsym,
                        ci,
                        xi2,
                    );
                    let (_, h_r) = eval_complex_port_mode_eh_in_mixed_cell(
                        mesh,
                        ned,
                        phi_map,
                        *phi_space,
                        inp.u_hat,
                        inp.v_hat,
                        inp.d_hat,
                        inp.origin_3d,
                        omega,
                        beta_right,
                        et_right,
                        phi_right,
                        &m3,
                        false,
                        ci,
                        xi2,
                    );
                    let e_dot = cross3_c(
                        e_l,
                        if conjugate_left_power { [h_r[0].conj(), h_r[1].conj(), h_r[2].conj()] } else { h_r },
                    );
                    let wq = w_ref * jac.det.abs();
                    acc += dot3_c_r(e_dot, inp.d_hat) * wq;
                }
            }
        }
    }
    acc
}

#[inline]
pub(crate) fn cross3_c(a: [C; 3], b: [C; 3]) -> [C; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn canonical_port_mode_phase_c(
    geom: &Port2dGeom<'_>,
    order: usize,
    is_pml_tri: &[bool],
    u_hat: [f64; 3],
    v_hat: [f64; 3],
    et: &[C],
) -> (C, f64) {
    let any_phys = is_pml_tri.iter().any(|&p| !p);
    let (mut uc, mut vc, mut area_tot) = (0.0, 0.0, 0.0);
    geom.for_each_et_qp(is_pml_tri, any_phys, et, order, |_, _, xq, wq, _, _| {
        uc += wq * xq[0];
        vc += wq * xq[1];
        area_tot += wq;
    });
    uc /= area_tot.max(1e-300);
    vc /= area_tot.max(1e-300);
    let span = area_tot.sqrt().max(1e-12);
    let _ = (u_hat, v_hat);
    let (mut m0, mut m1, mut peak_val, mut peak_mag2) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0), -1.0);
    geom.for_each_et_qp(is_pml_tri, any_phys, et, order, |_, _, xq, wq, eu, ev| {
        let uq = (xq[0] - uc) / span;
        let vq = (xq[1] - vc) / span;
        let proj = eu + ev * std::f64::consts::FRAC_1_PI;
        m0 += proj * wq;
        m1 += proj * (wq * (uq + 0.2718281828 * vq));
        let mag2 = eu.norm_sqr() + ev.norm_sqr();
        if mag2 > peak_mag2 + 1e-12 && proj.norm() > 1e-6 * mag2.sqrt() {
            peak_mag2 = mag2;
            peak_val = proj;
        }
    });
    let sel = if m0.norm() > 1e-4 * area_tot.sqrt() {
        m0
    } else if m1.norm() > 1e-5 * area_tot.sqrt() {
        m1
    } else {
        peak_val
    };
    let rot = if sel.norm() > 1e-30 { sel.conj() / sel.norm() } else { c(1.0, 0.0) };
    (rot, (sel * rot).re.abs())
}

/// Solves complex anisotropic + `EmPmlTable` 2D cross-section eigenmodes, returning the 1 W-normalized
/// `bc.mode`-th forward mode and sweep dispersion fit.
pub(crate) fn solve_waveport_mode_complex_2d(
    inp: &PortComplexSolveInput<'_>,
) -> Result<(ComplexPortMode2d, f64, Vec<f64>, Vec<nyx_physics::DiagnosticWarning>), String> {
    let f_min = inp.f_min;
    let f_max = inp.f_max;
    let f_mid = 0.5 * (f_min + f_max);
    let geom_2d = Port2dGeom::new(inp.mesh_2d, inp.order);

    let mut n_max = 1.0_f64;
    for &c3 in inp.tri_cell_3d.iter().take(geom_2d.n_cells()) {
        let e0 = *inp.eps_3d.get_cell(inp.cell_labels_3d, c3);
        let m0 = *inp.mu_inv_3d.get_cell(inp.cell_labels_3d, c3);
        let er_max = e0[0][0].re.abs().max(e0[1][1].re.abs()).max(e0[2][2].re.abs());
        let inv_mu_min = m0[0][0].re.abs().min(m0[1][1].re.abs()).min(m0[2][2].re.abs()).max(1e-12);
        n_max = n_max.max((er_max / inv_mu_min).max(1.0).sqrt());
    }
    let (n_target, base_k) = if let Some(ng) = inp.bc.n_eff_guess {
        (c(ng, 0.0), (inp.bc.mode + 8).max(10))
    } else {
        (c(1.02 * n_max, 0.0), (inp.bc.mode + 6).max(8))
    };

    let solve_at =
        |freq: f64| -> Result<(Vec<(C, Vec<C>, Vec<C>, Vec<C>, Vec<C>, f64, f64)>, bool, Vec<bool>), String> {
            let (asm_c, is_non_sym, is_pml_tri) = assemble_port_mode_complex_2d_at(&geom_2d, inp, freq)?;
            let n_free = asm_c.free.len();
            if n_free < 2 {
                return Err(format!("waveport '{}' 2D cross-section has fewer than 2 free DOFs", inp.bc.name));
            }
            let any_pml = is_pml_tri.iter().any(|&p| p);
            let any_phys = is_pml_tri.iter().any(|&p| !p);
            let k_ask = (if any_pml { (base_k + 6).max(12) } else { base_k }).min(n_free.saturating_sub(2)).max(1);
            let mut mc = solve_mode_pairs_complex(&asm_c, n_target, k_ask)?;
            if mc.neff.is_empty() && n_free > 2 {
                let k_retry = (k_ask + 8).min(n_free.saturating_sub(2)).max(1);
                mc = solve_mode_pairs_complex(&asm_c, c(1.0, 0.0), k_retry)?;
            }
            if mc.neff.is_empty() {
                return Err(format!(
                    "waveport '{}': no 2D complex eigenmodes converged at {:.4} GHz",
                    inp.bc.name,
                    freq / 1e9
                ));
            }

            // Filter PML cladding/box modes when physical interior + lateral PML both exist.
            let keep_indices: Vec<usize> = if any_pml && any_phys && mc.neff.len() > 1 {
                let mut phys_indices = Vec::new();
                for m in 0..mc.neff.len() {
                    let (mut u_phys, mut u_pml) = (0.0_f64, 0.0_f64);
                    geom_2d.for_each_et_qp(&is_pml_tri, false, &mc.et[m], inp.order, |ci, is_pml, _, wq, eu, ev| {
                        let c3 = inp.tri_cell_3d[ci];
                        let e0 = *inp.eps_3d.get_cell(inp.cell_labels_3d, c3);
                        let er = e0[0][0].re.abs().max(e0[1][1].re.abs()).max(e0[2][2].re.abs()).max(1.0);
                        let e2 = er * (eu.norm_sqr() + ev.norm_sqr()) * wq;
                        if is_pml {
                            u_pml += e2;
                        } else {
                            u_phys += e2;
                        }
                    });
                    let tot = u_phys + u_pml;
                    let lf = if tot > 0.0 { u_pml / tot } else { 0.0 };
                    if lf < 0.35 {
                        phys_indices.push(m);
                    }
                }
                if phys_indices.len() >= inp.bc.mode {
                    phys_indices
                } else {
                    (0..mc.neff.len()).collect()
                }
            } else {
                (0..mc.neff.len()).collect()
            };

            let k0 = 2.0 * PI * freq / C0;
            let mut cands = Vec::with_capacity(keep_indices.len());
            for m in keep_indices {
                let mut nf = mc.neff[m];
                let is_evan = nf.re.abs() < 1e-4 * nf.norm().max(1e-30) || nf.im.abs() > 20.0 * nf.re.abs();
                if is_evan {
                    if nf.im > 0.0 {
                        nf = -nf;
                    }
                } else {
                    let p_raw = eval_port_cross_integrals(
                        &geom_2d,
                        inp,
                        &is_pml_tri,
                        freq,
                        nf * k0,
                        &mc.et[m],
                        &mc.phi[m],
                        false,
                        nf * k0,
                        &mc.et[m],
                        &mc.phi[m],
                        true,
                        true,
                    )
                    .re;
                    if p_raw < -1e-14 || (p_raw.abs() <= 1e-14 && nf.re < 0.0) {
                        nf = -nf;
                    }
                    if nf.im > 0.0 && nf.im < 1e-5 * nf.re.abs() {
                        nf.im = 0.0;
                    }
                }
                let (rot, score) =
                    canonical_port_mode_phase_c(&geom_2d, inp.order, &is_pml_tri, inp.u_hat, inp.v_hat, &mc.et[m]);
                let mut et_r: Vec<C> = mc.et[m].iter().map(|&v| v * rot).collect();
                let mut ph_r: Vec<C> = mc.phi[m].iter().map(|&v| v * rot).collect();
                let p_pos = 0.5
                    * eval_port_cross_integrals(
                        &geom_2d,
                        inp,
                        &is_pml_tri,
                        freq,
                        nf * k0,
                        &et_r,
                        &ph_r,
                        false,
                        nf * k0,
                        &et_r,
                        &ph_r,
                        true,
                        true,
                    )
                    .re;
                let inv_sqrt_p = 1.0 / p_pos.abs().max(1e-300).sqrt();
                for v in &mut et_r {
                    *v *= inv_sqrt_p;
                }
                for v in &mut ph_r {
                    *v *= inv_sqrt_p;
                }
                let (et_d, ph_d) = if is_non_sym {
                    (
                        mc.et_left[m].iter().map(|v| v.conj() * rot * inv_sqrt_p).collect(),
                        mc.phi_left[m].iter().map(|v| v.conj() * rot * inv_sqrt_p).collect(),
                    )
                } else {
                    (et_r.clone(), ph_r.clone())
                };
                let res = mc.residuals.get(m).copied().unwrap_or(0.0);
                cands.push((nf, et_r, ph_r, et_d, ph_d, score, res));
            }

            if let Some(ng) = inp.bc.n_eff_guess {
                cands.sort_by(|a, b| {
                    let pa = a.0.re > a.0.im.abs() && a.0.re > 1e-6;
                    let pb = b.0.re > b.0.im.abs() && b.0.re > 1e-6;
                    pb.cmp(&pa).then_with(|| match (pa, pb) {
                        (true, true) => {
                            let da = (a.0.re - ng).abs();
                            let db = (b.0.re - ng).abs();
                            if (da - db).abs() > 1e-5 * ng.max(1.0) {
                                da.total_cmp(&db)
                            } else {
                                b.5.total_cmp(&a.5)
                            }
                        }
                        _ => b.0.re.total_cmp(&a.0.re),
                    })
                });
            } else {
                cands.sort_by(|a, b| {
                    let pa = a.0.re > a.0.im.abs() && a.0.re > 1e-6;
                    let pb = b.0.re > b.0.im.abs() && b.0.re > 1e-6;
                    pb.cmp(&pa).then_with(|| {
                        if pa && pb {
                            let scale = a.0.re.abs().max(b.0.re.abs()).max(1.0);
                            if (a.0.re - b.0.re).abs() > 1e-5 * scale {
                                b.0.re.total_cmp(&a.0.re)
                            } else {
                                b.5.total_cmp(&a.5)
                            }
                        } else {
                            a.0.im.abs().total_cmp(&b.0.im.abs())
                        }
                    })
                });
            }
            Ok((cands, is_non_sym, is_pml_tri))
        };

    let (mid_cands, is_non_sym, is_pml_tri) = solve_at(f_mid)?;
    if inp.bc.mode > mid_cands.len() {
        return Err(format!(
            "waveport '{}' requested mode {}, but only {} modes converged",
            inp.bc.name,
            inp.bc.mode,
            mid_cands.len()
        ));
    }
    let (neff_mid, right_et, right_phi, dual_et, dual_phi, _, mid_res) = mid_cands[inp.bc.mode - 1].clone();
    if neff_mid.re <= 0.0 || neff_mid.im.abs() > neff_mid.re {
        return Err(format!(
            "waveport '{}' mode {} is evanescent (below cutoff) at midband {:.4} GHz (neff = {:.4e} + {:.4e}j)",
            inp.bc.name,
            inp.bc.mode,
            f_mid / 1e9,
            neff_mid.re,
            neff_mid.im
        ));
    }
    let omega_mid = (2.0 * PI * f_mid).max(1e-30);
    let k0_mid = omega_mid / C0;
    let beta_mid = neff_mid * k0_mid;
    let z_wave_mid_ohm = (omega_mid * MU0 / beta_mid.re.max(1e-30)).max(1e-12);
    let biorth_norm = eval_port_cross_integrals(
        &geom_2d,
        inp,
        &is_pml_tri,
        f_mid,
        beta_mid,
        &dual_et,
        &dual_phi,
        is_non_sym,
        beta_mid,
        &right_et,
        &right_phi,
        false,
        false,
    );
    if biorth_norm.norm() <= 1e-24 {
        return Err(format!(
            "waveport '{}' mode {} has degenerate near-zero biorthogonal norm ({:.3e})",
            inp.bc.name,
            inp.bc.mode,
            biorth_norm.norm()
        ));
    }

    let mut eigen_residuals = vec![mid_res];
    let mut min_mode_overlap = 1.0_f64;
    let beta2_poly_c = if (f_max - f_min).abs() <= 1e-9 * f_mid.max(1.0) {
        let s_mid = (2.0 * PI * f_mid / C0).powi(2);
        [c(0.0, 0.0), (beta_mid * beta_mid) / s_mid.max(1e-300), c(0.0, 0.0)]
    } else {
        let track_at = |freq: f64| -> Result<(C, f64, f64), String> {
            let (cands, _, pml_t) = solve_at(freq)?;
            let k0_a = 2.0 * PI * freq / C0;
            let mut best_ov = -1.0_f64;
            let mut best_b2 = beta_mid * beta_mid;
            let mut best_res = mid_res;
            for (nf_c, et_c, ph_c, _, _, _, res_c) in cands {
                let b_c = nf_c * k0_a;
                let ov_c = eval_port_cross_integrals(
                    &geom_2d, inp, &pml_t, freq, b_c, &et_c, &ph_c, false, beta_mid, &dual_et, &dual_phi, false, false,
                )
                .norm()
                    / biorth_norm.norm().max(1e-300);
                if ov_c > best_ov {
                    best_ov = ov_c;
                    best_b2 = b_c * b_c;
                    best_res = res_c;
                }
            }
            Ok((best_b2, best_ov.clamp(0.0, 1.0), best_res))
        };
        let (b2_min, ov_min, res_min) = track_at(f_min)?;
        let (b2_max, ov_max, res_max) = track_at(f_max)?;
        min_mode_overlap = ov_min.min(ov_max);
        eigen_residuals.push(res_min);
        eigen_residuals.push(res_max);
        let s0 = (2.0 * PI * f_min / C0).powi(2);
        let s1 = (2.0 * PI * f_mid / C0).powi(2);
        let s2 = (2.0 * PI * f_max / C0).powi(2);
        let w0 = b2_min / ((s0 - s1) * (s0 - s2));
        let w1 = (beta_mid * beta_mid) / ((s1 - s0) * (s1 - s2));
        let w2 = b2_max / ((s2 - s0) * (s2 - s1));
        let c2 = w0 + w1 + w2;
        let c1 = -(w0 * (s1 + s2) + w1 * (s0 + s2) + w2 * (s0 + s1));
        let c0 = w0 * (s1 * s2) + w1 * (s0 * s2) + w2 * (s0 * s1);
        [c0, c1, c2]
    };

    let mut warnings = Vec::new();
    if min_mode_overlap < 0.80 {
        warnings.push(nyx_physics::DiagnosticWarning {
            code: "waveport_mode_overlap_low".into(),
            severity: nyx_physics::DiagnosticSeverity::Error,
            message: format!(
                "waveport '{}' mode {} modal overlap dropped to {:.3} (< 0.80) across sweep endpoints",
                inp.bc.name, inp.bc.mode, min_mode_overlap
            ),
        });
    } else if min_mode_overlap < 0.90 {
        warnings.push(nyx_physics::DiagnosticWarning {
            code: "waveport_mode_overlap_low".into(),
            severity: nyx_physics::DiagnosticSeverity::Warning,
            message: format!(
                "waveport '{}' mode {} modal overlap dropped to {:.3} (< 0.90) across sweep endpoints",
                inp.bc.name, inp.bc.mode, min_mode_overlap
            ),
        });
    }

    Ok((
        ComplexPortMode2d {
            freq_mid_hz: f_mid,
            neff_mid,
            beta_mid,
            z_wave_mid_ohm,
            beta2_poly_c,
            right_et,
            right_phi,
            dual_et,
            dual_phi,
            biorth_norm,
            is_non_symmetric: is_non_sym,
            residual: mid_res,
        },
        min_mode_overlap,
        eigen_residuals,
        warnings,
    ))
}

/// Evaluates a TEM Laplace mode into an equivalent `ComplexPortMode2d`-like quadrature tuple `(e3_1w, h3_1w)`
/// normalized to 1 W forward power along `d_hat`.
pub(crate) fn scale_tem_mode_1w(
    tem: &TemPortMode2d,
    mesh_2d: &SimplexMesh,
    mur_2d: &[f64],
    tri_weights: &[Vec<f64>],
    z_wave_ohm: f64,
) -> f64 {
    let geo_2d = geometry(mesh_2d);
    let quad2 = quad_rule(2, 4);
    let mut dofs_buf = Vec::new();
    let mut power_acc = 0.0_f64;
    for (c_idx, wq_list) in tri_weights.iter().enumerate() {
        let imu = 1.0 / mur_2d[c_idx];
        for (q, l2) in quad2.lam.iter().enumerate() {
            let e2 = tem.eval_e_2d(mesh_2d, &geo_2d, c_idx, l2, &mut dofs_buf);
            power_acc += 0.5 * wq_list[q] * imu * (e2[0] * e2[0] + e2[1] * e2[1]) / z_wave_ohm.max(1e-30);
        }
    }
    1.0 / power_acc.abs().max(1e-300).sqrt()
}

/// Accumulates surface mass projection `x_Gamma`, `x_tilde_Gamma`, unilateral `f_Js`, and `r_E`
/// from pre-evaluated facet quadrature samples on `\Gamma_p`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn finalize_huygens_surface_integrals(
    d_hat: [f64; 3],
    omega_mid: f64,
    biorth_norm: C,
    is_non_symmetric: bool,
    fixed_dofs: Option<&BTreeSet<usize>>,
    bnd_dofs_all: &[Vec<usize>],
    weights_all: &[Vec<f64>],
    psi_q_all: &[Vec<Vec<[f64; 3]>>],
    eh_samples_all: &[Vec<([C; 3], [C; 3], [C; 3], [C; 3])>],
) -> Result<(Vec<(usize, C)>, Vec<(usize, C)>, Vec<(usize, C)>, Vec<(usize, C)>), String> {
    let mut free_set = BTreeSet::new();
    for bd in bnd_dofs_all {
        for &d in bd {
            if !fixed_dofs.is_some_and(|fs| fs.contains(&d)) {
                free_set.insert(d);
            }
        }
    }
    let free_gamma_dofs: Vec<usize> = free_set.into_iter().collect();
    let dof_to_loc: HashMap<usize, usize> = free_gamma_dofs.iter().enumerate().map(|(i, &d)| (d, i)).collect();
    let mut triplets = Vec::new();
    let mut proj_rhs = vec![c(0.0, 0.0); free_gamma_dofs.len()];
    let mut proj_dual_rhs = is_non_symmetric.then(|| vec![c(0.0, 0.0); free_gamma_dofs.len()]);
    let mut f_js_map: BTreeMap<usize, C> = BTreeMap::new();
    let mut r_e_map: BTreeMap<usize, C> = BTreeMap::new();

    let js_pref = c(0.0, -omega_mid * MU0);
    let re_pref = c(1.0, 0.0) / (biorth_norm * 2.0);

    for f_idx in 0..bnd_dofs_all.len() {
        let bd = &bnd_dofs_all[f_idx];
        let nb = bd.len();
        let wqs = &weights_all[f_idx];
        let psis = &psi_q_all[f_idx];
        let ehs = &eh_samples_all[f_idx];
        for q in 0..wqs.len() {
            let wq = wqs[q];
            let pq = &psis[q];
            let (e_plus, h_plus, e_dual, h_dual) = ehs[q];
            let d_cross_hp = cross3_r_c(d_hat, h_plus);
            let hd_cross_dh = cross3_c_r(h_dual, d_hat);

            for a in 0..nb {
                let da = bd[a];
                if let Some(&la) = dof_to_loc.get(&da) {
                    proj_rhs[la] += dot3_c_r(e_plus, pq[a]) * wq;
                    if let Some(ref mut dr) = proj_dual_rhs {
                        dr[la] += dot3_c_r(e_dual, pq[a]) * wq;
                    }
                    for b in 0..nb {
                        let db = bd[b];
                        if dof_to_loc.contains_key(&db) {
                            triplets.push((da, db, wq * dot3(pq[a], pq[b])));
                        }
                    }
                }
                *f_js_map.entry(da).or_insert_with(|| c(0.0, 0.0)) += dot3_c_r(d_cross_hp, pq[a]) * (js_pref * wq);
                *r_e_map.entry(da).or_insert_with(|| c(0.0, 0.0)) += dot3_c_r(hd_cross_dh, pq[a]) * (re_pref * wq);
            }
        }
    }

    let (x_gamma_full, x_dual_gamma_full) =
        solve_spd_surface_projection(&free_gamma_dofs, &dof_to_loc, &triplets, &proj_rhs, proj_dual_rhs.as_deref())?;
    let filter_nz =
        |m: BTreeMap<usize, C>| -> Vec<(usize, C)> { m.into_iter().filter(|(_, v)| v.norm_sqr() > 0.0).collect() };
    Ok((x_gamma_full, x_dual_gamma_full, filter_nz(f_js_map), filter_nz(r_e_map)))
}

/// Evaluates the 3D tangential Nedelec basis vectors `psi_{s,||} = w_s - (w_s . n) n` at the 6-point Dunavant
/// quadrature points on a single triangle `tri_sorted = [v0, v1, v2]` ($v_0 < v_1 < v_2$), with local tetrahedron
/// vertex indices ordered to match `[tri_sorted[0], tri_sorted[1], tri_sorted[2]]` so that 2D and 3D quadrature points
/// coincide point-for-point.
/// Returns `(adjacent_cell_ci, area, n_out, bnd_dofs, quad_weights, psi_parallel_at_q)`.
pub fn eval_triangle_tangential_basis_ordered(
    mesh: &Discretisation,
    ned: &Ned3,
    geo: &femcore::fem::Geometry,
    face_to_cell: &std::collections::BTreeMap<[u32; 3], (usize, [usize; 3])>,
    tri_sorted: [u32; 3],
) -> Result<(usize, f64, [f64; 3], Vec<usize>, Vec<f64>, Vec<Vec<[f64; 3]>>), String> {
    let &(ci, _) = face_to_cell
        .get(&tri_sorted)
        .ok_or_else(|| format!("facet {:?} is not a face of any tetrahedron in the mesh", tri_sorted))?;
    let (area, n_out, bnd_dofs, weights, psi_q, _) =
        eval_triangle_tangential_basis_for_cell(mesh, ned, geo, ci, tri_sorted, false)?;
    Ok((ci, area, n_out, bnd_dofs, weights, psi_q))
}

#[allow(clippy::type_complexity)]
pub(crate) fn eval_triangle_tangential_basis_for_cell(
    mesh: &Discretisation,
    ned: &Ned3,
    geo: &femcore::fem::Geometry,
    ci: usize,
    tri_sorted: [u32; 3],
    collect_curl: bool,
) -> Result<(f64, [f64; 3], Vec<usize>, Vec<f64>, Vec<Vec<[f64; 3]>>, Vec<(Vec<usize>, Vec<[f64; 3]>)>), String> {
    let v = mesh.cell(ci);
    let mut lf = [0usize; 3];
    for (k, &tv) in tri_sorted.iter().enumerate() {
        lf[k] = v
            .iter()
            .position(|&cv| cv == tv)
            .ok_or_else(|| format!("triangle vertex {tv} does not belong to adjacent tetrahedron {ci}"))?;
    }
    let opp = 6 - lf[0] - lf[1] - lf[2];
    let (p0, p1, p2, p_opp) = (pt3(mesh, v[lf[0]]), pt3(mesh, v[lf[1]]), pt3(mesh, v[lf[2]]), pt3(mesh, v[opp]));
    let mut n_raw = cross3(sub3(p1, p0), sub3(p2, p0));
    let n_len = norm3(n_raw);
    let area = 0.5 * n_len;
    if area <= 0.0 {
        return Err("degenerate zero-area boundary triangle".into());
    }
    if dot3(n_raw, sub3(p0, p_opp)) < 0.0 {
        n_raw = [-n_raw[0], -n_raw[1], -n_raw[2]];
    }
    let n_out = [n_raw[0] / n_len, n_raw[1] / n_len, n_raw[2] / n_len];

    let bnd_dofs = ned.boundary_dofs(mesh, tri_sorted);
    let cell_dofs: Vec<usize> = ned.cell_dofs(ci).iter().map(|&d| d as usize).collect();
    let local_slots: Vec<usize> = bnd_dofs
        .iter()
        .map(|&gd| {
            cell_dofs
                .iter()
                .position(|&cd| cd == gd)
                .ok_or_else(|| format!("boundary dof {gd} does not belong to adjacent tetrahedron {ci}"))
        })
        .collect::<Result<Vec<usize>, String>>()?;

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
    let mut curl_q = if collect_curl { Vec::with_capacity(nq) } else { Vec::new() };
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
                    if dot3(nq, n_out) < 0.0 {
                        nq = [-nq[0], -nq[1], -nq[2]];
                    }
                    (0.5 * nl, nq)
                } else {
                    (area, n_out)
                }
            }
            None => {
                basis3_keyed(ned.order, &lam4, &gs, &gid, &mut w, &mut cu);
                (area, n_out)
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
        if collect_curl {
            curl_q.push((cell_dofs.clone(), cu.clone()));
        }
    }
    let n_len_acc = norm3(n_acc);
    let n_out_curved =
        if n_len_acc > 1e-30 { [n_acc[0] / n_len_acc, n_acc[1] / n_len_acc, n_acc[2] / n_len_acc] } else { n_out };

    Ok((area_acc, n_out_curved, bnd_dofs, weights, psi_q, curl_q))
}

/// Partitions a slice of boundary triangles into vertex-connected components, ordered deterministically.
fn partition_tri_components(tris: &[[u32; 3]]) -> Vec<Vec<[u32; 3]>> {
    let m = tris.len();
    if m == 0 {
        return Vec::new();
    }
    let mut parent: Vec<usize> = (0..m).collect();
    fn find(p: &mut [usize], mut i: usize) -> usize {
        while p[i] != i {
            p[i] = p[p[i]];
            i = p[i];
        }
        i
    }
    let mut vert_owner: HashMap<u32, usize> = HashMap::new();
    for (ti, tri) in tris.iter().enumerate() {
        for &v in tri {
            if let Some(&prev) = vert_owner.get(&v) {
                let (ra, rb) = (find(&mut parent, prev), find(&mut parent, ti));
                if ra != rb {
                    parent[ra.max(rb)] = ra.min(rb);
                }
            } else {
                vert_owner.insert(v, ti);
            }
        }
    }
    let mut groups: BTreeMap<usize, Vec<[u32; 3]>> = BTreeMap::new();
    for (ti, &tri) in tris.iter().enumerate() {
        let r = find(&mut parent, ti);
        groups.entry(r).or_default().push(tri);
    }
    groups.into_values().collect()
}

/// Computes the orthonormal sheet frame `(n_hat, d_hat, w_hat)` for a set of port triangles and nominal `direction`.
fn sheet_frame(
    mesh: &Discretisation,
    tris: &[[u32; 3]],
    direction: [f64; 3],
    kind: &str,
    name: &str,
) -> Result<([f64; 3], [f64; 3], [f64; 3]), String> {
    let mut n_acc = [0.0; 3];
    let mut n_ref: Option<[f64; 3]> = None;
    for &tri in tris {
        let (p0, p1, p2) = (pt3(mesh, tri[0]), pt3(mesh, tri[1]), pt3(mesh, tri[2]));
        let mut nr = cross3(sub3(p1, p0), sub3(p2, p0));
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
        return Err(format!("{kind} '{name}' triangles have zero normal"));
    }
    let n_hat = [n_acc[0] / nl, n_acc[1] / nl, n_acc[2] / nl];
    let dn = dot3(direction, n_hat);
    let d_proj = [direction[0] - dn * n_hat[0], direction[1] - dn * n_hat[1], direction[2] - dn * n_hat[2]];
    let dl = norm3(d_proj);
    if dl <= 1e-12 {
        return Err(format!(
            "{kind} '{name}': direction {:?} is normal to the sheet plane (normal {:?})",
            direction, n_hat
        ));
    }
    let d_hat = [d_proj[0] / dl, d_proj[1] / dl, d_proj[2] / dl];
    let w_raw = cross3(n_hat, d_hat);
    let wl = norm3(w_raw).max(1e-300);
    let w_hat = [w_raw[0] / wl, w_raw[1] / wl, w_raw[2] / wl];
    Ok((n_hat, d_hat, w_hat))
}

/// Startup two-conductor contact validator for 3D `lumped_jj`, `lumped_port`, and `lumped_element` sheets.
///
/// Treats explicit `pec`, `surface_impedance`, and exterior default PEC walls as valid conductors.
/// Verifies that BOTH extreme `-d` and `+d` ends of every lumped sheet (and both lateral
/// slots of a `cpw_even` sheet) touch conductor vertices, and that no sheet is completely
/// shorted by PEC or bridged directly across PEC edges.
pub fn validate_port_contacts_3d(mesh: &Discretisation, problem: &Problem) -> Result<(), String> {
    if problem.lumped_jj.is_empty() && problem.lumped_ports.is_empty() && problem.lumped_elements.is_empty() {
        return Ok(());
    }
    if mesh.dim != 3 {
        return Ok(());
    }
    let nv = mesh.n_points();
    let exterior = mesh.exterior_facets();
    let (sym_pec_facets, sym_pmc_facets) = symmetry_facet_flags(mesh, problem.symmetry)?;

    let periodic_labels: Vec<i32> =
        problem.periodic.iter().flat_map(|p| p.source.iter().chain(p.dest.iter()).copied()).collect();
    let ibc_labels: Vec<i32> = problem.surface_impedance.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let jj_labels: Vec<i32> = problem.lumped_jj.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let lp_labels: Vec<i32> = problem.lumped_ports.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let le_labels: Vec<i32> = problem.lumped_elements.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let wp_labels: Vec<i32> = problem.waveports.iter().flat_map(|b| b.labels.iter().copied()).collect();

    let mut seen_pec_tris: BTreeSet<[u32; 3]> = BTreeSet::new();
    let mut conductor_vertex = vec![false; nv];
    let mut all_pec_edges: BTreeSet<(u32, u32)> = BTreeSet::new();
    let mut pec_adj: HashMap<u32, Vec<u32>> = HashMap::new();

    for f in 0..mesh.n_facets() {
        let l = mesh.facet_labels[f];
        let fv = mesh.facet(f);
        let tri = sorted3(fv[0], fv[1], fv[2]);
        let is_explicit_pec = problem.pec.contains(&l);
        let is_ibc = ibc_labels.contains(&l);
        let is_ext_pec = exterior[f]
            && !periodic_labels.contains(&l)
            && (sym_pec_facets[f]
                || (!problem.pmc.contains(&l)
                    && !sym_pmc_facets[f]
                    && !is_ibc
                    && !jj_labels.contains(&l)
                    && !lp_labels.contains(&l)
                    && !le_labels.contains(&l)
                    && !wp_labels.contains(&l)
                    && !problem.radiation.contains(&l)));

        if is_explicit_pec {
            seen_pec_tris.insert(tri);
        }
        if is_explicit_pec || is_ibc || is_ext_pec {
            for &v in fv {
                conductor_vertex[v as usize] = true;
            }
        }
        if is_explicit_pec || is_ext_pec {
            for (a, b) in [(fv[0], fv[1]), (fv[1], fv[2]), (fv[0], fv[2])] {
                all_pec_edges.insert((a.min(b), a.max(b)));
            }
        }
        if is_explicit_pec {
            for (a, b) in [(fv[0], fv[1]), (fv[1], fv[2]), (fv[0], fv[2])] {
                pec_adj.entry(a).or_default().push(b);
                pec_adj.entry(b).or_default().push(a);
            }
        }
    }

    let check_component = |kind: &str, name: &str, tris: &[[u32; 3]], direction: [f64; 3]| -> Result<(), String> {
        let (_, d_hat, _) = sheet_frame(mesh, tris, direction, kind, name)?;
        let mut verts = BTreeSet::new();
        let mut has_free_edge = false;
        for &tri in tris {
            for v in tri {
                verts.insert(v);
            }
            for (a, b) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[0], tri[2])] {
                if !all_pec_edges.contains(&(a.min(b), a.max(b))) {
                    has_free_edge = true;
                }
            }
        }
        if !has_free_edge {
            return Err(format!("{kind} '{name}' is shorted: all tangential edges of the sheet lie on PEC boundaries"));
        }

        let (mut u_min, mut u_max) = (f64::INFINITY, f64::NEG_INFINITY);
        for &v in &verts {
            let u = dot3(pt3(mesh, v), d_hat);
            u_min = u_min.min(u);
            u_max = u_max.max(u);
        }
        let len = u_max - u_min;
        if !(len > 1e-15 && len.is_finite()) {
            return Err(format!("{kind} '{name}' has degenerate zero length along direction {:?}", direction));
        }

        let end_tol = 1e-4 * len;
        let mut end_minus = BTreeSet::new();
        let mut end_plus = BTreeSet::new();
        for &v in &verts {
            let u = dot3(pt3(mesh, v), d_hat);
            if u <= u_min + end_tol {
                end_minus.insert(v);
            }
            if u >= u_max - end_tol {
                end_plus.insert(v);
            }
        }

        let minus_ok = end_minus.iter().any(|&v| conductor_vertex[v as usize]);
        let plus_ok = end_plus.iter().any(|&v| conductor_vertex[v as usize]);
        if !minus_ok || !plus_ok {
            let which = if !minus_ok && !plus_ok {
                "neither -d nor +d terminal end touches"
            } else if !minus_ok {
                "its -d terminal end does not touch"
            } else {
                "its +d terminal end does not touch"
            };
            return Err(format!(
                "{kind} '{name}' is disconnected: {which} any conductor (pec, surface_impedance, or exterior PEC wall)"
            ));
        }

        // Check whether explicit PEC edges restricted to the sheet's own vertices directly bridge -d to +d
        // (shorted across a single explicit PEC sheet). Exterior cavity/waveguide PEC walls are excluded so
        // waveguide/cavity aperture ports whose side edges touch exterior PEC walls remain valid.
        let mut visited: BTreeSet<u32> = BTreeSet::new();
        let mut queue: VecDeque<u32> = VecDeque::new();
        for &v in &end_minus {
            if pec_adj.contains_key(&v) && visited.insert(v) {
                queue.push_back(v);
            }
        }
        while let Some(curr) = queue.pop_front() {
            if end_plus.contains(&curr) {
                return Err(format!(
                    "{kind} '{name}' is shorted by PEC: explicit PEC edges directly connect its -d and +d ends"
                ));
            }
            if let Some(nbrs) = pec_adj.get(&curr) {
                for &nb in nbrs {
                    if verts.contains(&nb) && visited.insert(nb) {
                        queue.push_back(nb);
                    }
                }
            }
        }
        Ok(())
    };

    let collect_tris = |kind: &str, name: &str, labels: &[i32]| -> Result<Vec<[u32; 3]>, String> {
        let mut port_tris = Vec::new();
        let mut seen = BTreeSet::new();
        for f in 0..mesh.n_facets() {
            if !labels.contains(&mesh.facet_labels[f]) {
                continue;
            }
            let fv = mesh.facet(f);
            let key = sorted3(fv[0], fv[1], fv[2]);
            if seen_pec_tris.contains(&key) || !seen.insert(key) {
                continue;
            }
            port_tris.push(key);
        }
        if port_tris.is_empty() {
            return Err(format!(
                "{kind} '{name}' has no active non-PEC boundary triangles (shorted by PEC or empty selection)"
            ));
        }
        Ok(port_tris)
    };

    for jj in &problem.lumped_jj {
        let port_tris = collect_tris("lumped_jj", &jj.name, &jj.labels)?;
        check_component("lumped_jj", &jj.name, &port_tris, jj.direction)?;
    }

    let check_gap_item = |kind: &str,
                          name: &str,
                          labels: &[i32],
                          direction: [f64; 3],
                          mode: &str|
     -> Result<(), String> {
        let port_tris = collect_tris(kind, name, labels)?;
        if mode == "cpw_even" {
            let comps = partition_tri_components(&port_tris);
            if comps.len() != 2 {
                return Err(format!(
                    "{kind} '{name}' with mode='cpw_even' requires exactly 2 disjoint lateral slot components, found {}",
                    comps.len()
                ));
            }
            check_component(kind, name, &comps[0], direction)?;
            check_component(kind, name, &comps[1], direction)?;
        } else {
            check_component(kind, name, &port_tris, direction)?;
        }
        Ok(())
    };

    for lp in &problem.lumped_ports {
        check_gap_item("lumped_port", &lp.name, &lp.labels, lp.direction, &lp.mode)?;
    }
    for le in &problem.lumped_elements {
        check_gap_item("lumped_element", &le.name, &le.labels, le.direction, &le.mode)?;
    }

    Ok(())
}

struct GapSheetOperator {
    d_hat: [f64; 3],
    w_hat: [f64; 3],
    n_hat: [f64; 3],
    length_m: f64,
    width_m: f64,
    u_min: f64,
    u_max: f64,
    triangles: Vec<[u32; 3]>,
    cpw_slots: Option<(Vec<[u32; 3]>, Vec<[u32; 3]>)>,
    b_full: Vec<f64>,
    b_1_full: Vec<f64>,
    b_2_full: Vec<f64>,
}

fn assemble_gap_operator_3d(
    mesh: &Discretisation,
    ned: &Ned3,
    geo: &femcore::fem::Geometry,
    face_to_cell: &BTreeMap<[u32; 3], (usize, [usize; 3])>,
    seen_pec: &BTreeSet<[u32; 3]>,
    kind: &str,
    name: &str,
    labels: &[i32],
    direction: [f64; 3],
    mode: &str,
) -> Result<GapSheetOperator, String> {
    let n = ned.n_dofs();
    let mut port_tris = Vec::new();
    let mut seen_port = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        if !labels.contains(&mesh.facet_labels[f]) {
            continue;
        }
        let fv = mesh.facet(f);
        let key = sorted3(fv[0], fv[1], fv[2]);
        if seen_pec.contains(&key) || !seen_port.insert(key) {
            continue;
        }
        port_tris.push(key);
    }
    if port_tris.is_empty() {
        return Err(format!("{kind} '{name}' has no active boundary triangles"));
    }

    let (n_hat, d_hat, w_hat) = sheet_frame(mesh, &port_tris, direction, kind, name)?;
    let mut port_verts = BTreeSet::new();
    for &tri in &port_tris {
        for v in tri {
            port_verts.insert(v);
        }
    }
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
    let mut width_m = (v_max - v_min).max(1e-15);
    let mut b_full = vec![0.0; n];
    let mut b_1_full = Vec::new();
    let mut b_2_full = Vec::new();
    let mut cpw_slots = None;

    if mode == "cpw_even" {
        let comps = partition_tri_components(&port_tris);
        if comps.len() != 2 {
            return Err(format!(
                "{kind} '{name}' with mode='cpw_even' requires exactly 2 disjoint lateral slot components, found {}",
                comps.len()
            ));
        }
        let comp_stats = |tris: &[[u32; 3]]| -> (f64, f64) {
            let mut vs = BTreeSet::new();
            for &tri in tris {
                for v in tri {
                    vs.insert(v);
                }
            }
            let mut u_sum = 0.0;
            let (mut w_lo, mut w_hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for &v in &vs {
                let p = pt3(mesh, v);
                u_sum += dot3(p, d_hat);
                let w = dot3(p, w_hat);
                w_lo = w_lo.min(w);
                w_hi = w_hi.max(w);
            }
            (u_sum / (vs.len().max(1) as f64), (w_hi - w_lo).max(1e-15))
        };
        let (u0, w0) = comp_stats(&comps[0]);
        let (u1, w1) = comp_stats(&comps[1]);
        let ((comp_left, width_l), (comp_right, width_r)) = if u0 <= u1 {
            ((comps[0].clone(), w0), (comps[1].clone(), w1))
        } else {
            ((comps[1].clone(), w1), (comps[0].clone(), w0))
        };
        width_m = 0.5 * (width_l + width_r);

        // b_1 integrates +E.d_hat/w_L on left slot (gnd_L -> sig: V_1 = V_gnd_L - V_sig);
        // b_2 integrates -E.d_hat/w_R on right slot (gnd_R -> sig: V_2 = V_gnd_R - V_sig).
        // Combined even-mode functional b_full = -0.5 * b_1 - 0.5 * b_2 = V_sig - 0.5*(V_gnd_L + V_gnd_R).
        let mut b1 = vec![0.0_f64; n];
        let mut b2 = vec![0.0_f64; n];
        for (slot_idx, &(sign, comp_tris, w_slot)) in
            [(1.0_f64, &comp_left, width_l), (-1.0_f64, &comp_right, width_r)].iter().enumerate()
        {
            let scale = sign / w_slot;
            let dst = if slot_idx == 0 { &mut b1 } else { &mut b2 };
            for &tri in comp_tris {
                let (_, _, _, bnd_dofs, weights, psi_q) =
                    eval_triangle_tangential_basis_ordered(mesh, ned, geo, face_to_cell, tri)?;
                for (q, &wq) in weights.iter().enumerate() {
                    let pq = &psi_q[q];
                    for (a, &dof) in bnd_dofs.iter().enumerate() {
                        dst[dof] += (wq * scale) * dot3(pq[a], d_hat);
                    }
                }
            }
        }
        for i in 0..n {
            b_full[i] = -0.5 * b1[i] - 0.5 * b2[i];
        }
        b_1_full = b1;
        b_2_full = b2;
        cpw_slots = Some((comp_left, comp_right));
    } else {
        for &tri in &port_tris {
            let (_, _, _, bnd_dofs, weights, psi_q) =
                eval_triangle_tangential_basis_ordered(mesh, ned, geo, face_to_cell, tri)?;
            for (q, &wq) in weights.iter().enumerate() {
                let pq = &psi_q[q];
                for (a, &dof) in bnd_dofs.iter().enumerate() {
                    b_full[dof] += (wq / width_m) * dot3(pq[a], d_hat);
                }
            }
        }
    }

    Ok(GapSheetOperator {
        d_hat,
        w_hat,
        n_hat,
        length_m,
        width_m,
        u_min,
        u_max,
        triangles: port_tris,
        cpw_slots,
        b_full,
        b_1_full,
        b_2_full,
    })
}

/// Assembles all 3D `lumped_port` boundary conditions following the single-facet rule.
pub fn assemble_lumped_ports_3d(
    mesh: &Discretisation,
    ned: &Ned3,
    pec_labels: &[i32],
    lumped_bcs: &[LumpedPortBc],
) -> Result<Vec<AssembledLumpedPort>, String> {
    if lumped_bcs.is_empty() {
        return Ok(Vec::new());
    }
    let n = ned.n_dofs();
    let geo = geometry(mesh);
    let face_to_cell = build_face_to_cell_3d(mesh);

    let mut seen_pec = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        if pec_labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            seen_pec.insert(sorted3(fv[0], fv[1], fv[2]));
        }
    }

    let mut ports = Vec::with_capacity(lumped_bcs.len());
    for bc in lumped_bcs {
        let gap = assemble_gap_operator_3d(
            mesh,
            ned,
            &geo,
            &face_to_cell,
            &seen_pec,
            "lumped_port",
            &bc.name,
            &bc.labels,
            bc.direction,
            &bc.mode,
        )?;
        let alpha_c = MU0 * C0 / bc.z0;
        let nz: Vec<(usize, f64)> = gap.b_full.iter().copied().enumerate().filter(|&(_, v)| v.abs() > 0.0).collect();
        let mut c_coo = Coo::new(n, n);
        for &(r, br) in &nz {
            for &(cc, bc_val) in &nz {
                c_coo.push(r, cc, alpha_c * br * bc_val);
            }
        }

        ports.push(AssembledLumpedPort {
            bc: bc.clone(),
            d_hat: gap.d_hat,
            w_hat: gap.w_hat,
            n_hat: gap.n_hat,
            length_m: gap.length_m,
            width_m: gap.width_m,
            u_min: gap.u_min,
            u_max: gap.u_max,
            triangles: gap.triangles,
            cpw_slots: gap.cpw_slots,
            b_full: gap.b_full,
            b_red: Vec::new(),
            c_port_full: c_coo.to_csr(),
        });
    }
    Ok(ports)
}

/// Assembles all 3D passive `lumped_element` RLC boundary conditions following the single-facet rule (`PCBD-7`).
pub fn assemble_lumped_elements_3d(
    mesh: &Discretisation,
    ned: &Ned3,
    pec_labels: &[i32],
    element_bcs: &[LumpedElementBc],
) -> Result<Vec<AssembledLumpedElement>, String> {
    if element_bcs.is_empty() {
        return Ok(Vec::new());
    }
    let geo = geometry(mesh);
    let face_to_cell = build_face_to_cell_3d(mesh);
    let mut seen_pec = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        if pec_labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            seen_pec.insert(sorted3(fv[0], fv[1], fv[2]));
        }
    }
    let mut elems = Vec::with_capacity(element_bcs.len());
    for bc in element_bcs {
        if bc.topology == LumpedElementTopology::TabulatedSParam {
            let net = bc.effective_touchstone().ok_or_else(|| {
                format!("lumped_element '{}' with topology='tabulated_sparam' has no Touchstone network", bc.name)
            })?;
            bc.to_branch_model().validate().map_err(|e| e.to_string())?;
            if net.n_ports == 2 && bc.mode != "cpw_even" {
                return Err(format!(
                    "lumped_element '{}' with 2-port tabulated_sparam requires mode='cpw_even', got '{}'",
                    bc.name, bc.mode
                ));
            }
        } else {
            bc.to_branch_model().validate().map_err(|e| e.to_string())?;
        }
        let gap = assemble_gap_operator_3d(
            mesh,
            ned,
            &geo,
            &face_to_cell,
            &seen_pec,
            "lumped_element",
            &bc.name,
            &bc.labels,
            bc.direction,
            &bc.mode,
        )?;
        elems.push(AssembledLumpedElement {
            bc: bc.clone(),
            d_hat: gap.d_hat,
            w_hat: gap.w_hat,
            n_hat: gap.n_hat,
            length_m: gap.length_m,
            width_m: gap.width_m,
            triangles: gap.triangles,
            b_full: gap.b_full,
            b_1_full: gap.b_1_full,
            b_2_full: gap.b_2_full,
            b_red: Vec::new(),
            b_1_red: Vec::new(),
            b_2_red: Vec::new(),
        });
    }
    Ok(elems)
}

/// Converts a scalar complex admittance `Y(omega_ref) = G + i B` (in Siemens) at angular frequency
/// `omega_ref > 0` under `exp(+i omega t)` to `(alpha_k, alpha_c, alpha_m)` for `K + i k_0 C - k_0^2 M`.
#[inline]
pub(crate) fn admittance_to_kcm_scalars(g: f64, b: f64, omega_ref: f64) -> (f64, f64, f64) {
    let ak = if b < 0.0 { -b * omega_ref * MU0 } else { 0.0 };
    let ac = MU0 * C0 * g;
    let am = if b > 0.0 { (b / omega_ref) / EPS0 } else { 0.0 };
    (ak, ac, am)
}

/// Returns `(r_series, l_series, c_series)` for `Series` or `PiNetwork` elements, else `(0, 0, 0)`.
#[inline]
pub(crate) fn lumped_element_series_params(bc: &LumpedElementBc) -> (f64, f64, f64) {
    match bc.topology {
        LumpedElementTopology::Series => (bc.r_ohm, bc.l_h, bc.c_f),
        LumpedElementTopology::PiNetwork => (bc.r_series_ohm, bc.l_series_h, bc.c_series_f),
        LumpedElementTopology::Parallel | LumpedElementTopology::TabulatedSParam => (0.0, 0.0, 0.0),
    }
}

/// Returns effective `(alpha_k, alpha_c, alpha_m)` scalars for a `lumped_element` when representable without an
/// auxiliary frequency-rational DOF (parallel RLC, single-component series RLC, or `omega_ref` evaluation in `cavity`).
pub(crate) fn lumped_element_kcm_scalars(bc: &LumpedElementBc, omega_ref: Option<f64>) -> (f64, f64, f64) {
    if bc.topology == LumpedElementTopology::Parallel || bc.topology == LumpedElementTopology::Series {
        let n_active = (bc.r_ohm > 0.0) as usize + (bc.l_h > 0.0) as usize + (bc.c_f > 0.0) as usize;
        if bc.topology == LumpedElementTopology::Parallel || n_active <= 1 {
            let ak = if bc.l_h > 0.0 { MU0 / bc.l_h } else { 0.0 };
            let ac = if bc.r_ohm > 0.0 { MU0 * C0 / bc.r_ohm } else { 0.0 };
            let am = if bc.c_f > 0.0 { bc.c_f / EPS0 } else { 0.0 };
            return (ak, ac, am);
        }
    }
    let omega = omega_ref.unwrap_or(2.0 * PI * 1e9).max(1e-30);
    match bc.to_branch_model().admittance_1port(omega) {
        Ok([g_eff, b_eff]) => admittance_to_kcm_scalars(g_eff, b_eff, omega),
        Err(_) => (0.0, 0.0, 0.0),
    }
}

/// True when `bc` requires a dynamic 1-DOF bordered series branch in `driven` (multi-component series RLC or Pi arch).
#[inline]
pub(crate) fn lumped_element_needs_series_border(bc: &LumpedElementBc) -> bool {
    let (r, l, c) = lumped_element_series_params(bc);
    let n_active = (r > 0.0) as usize + (l > 0.0) as usize + (c > 0.0) as usize;
    matches!(bc.topology, LumpedElementTopology::Series | LumpedElementTopology::PiNetwork) && n_active >= 2
}

/// Returns the reduced voltage functional coupled to the 1-DOF bordered series branch (`b_1 - b_2` for
/// `cpw_even` `PiNetwork`, else `b_red`).
pub(crate) fn lumped_element_series_border_vec_red(el: &AssembledLumpedElement) -> Vec<f64> {
    if el.bc.topology == LumpedElementTopology::PiNetwork && !el.b_1_red.is_empty() {
        el.b_diff_red()
    } else {
        el.b_red.clone()
    }
}

/// Checks if the floating shunt network `(Y_s1 * Y_s2) / (Y_s1 + Y_s2)` on a `single`-mode `PiNetwork`
/// reduces exactly to frequency-independent `(0, alpha_c, alpha_m)` scalars, or `None` if mixed-pole dispersive.
pub(crate) fn lumped_element_single_pi_shunt_static(bc: &LumpedElementBc) -> Option<(f64, f64, f64)> {
    let (g1, c1) = (bc.g_shunt_start_s, bc.c_shunt_start_f);
    let (g2, c2) = (bc.g_shunt_end_s, bc.c_shunt_end_f);
    if (g1 == 0.0 && c1 == 0.0) || (g2 == 0.0 && c2 == 0.0) {
        return Some((0.0, 0.0, 0.0));
    }
    if c1 == 0.0 && c2 == 0.0 {
        let g_eq = (g1 * g2) / (g1 + g2);
        return Some((0.0, MU0 * C0 * g_eq, 0.0));
    }
    if g1 == 0.0 && g2 == 0.0 {
        let c_eq = (c1 * c2) / (c1 + c2);
        return Some((0.0, 0.0, c_eq / EPS0));
    }
    if (g1 * c2 - g2 * c1).abs() <= 1e-12 * (g1 * c2 + g2 * c1).max(1e-30) {
        let g_eq = (g1 * g2) / (g1 + g2);
        let c_eq = (c1 * c2) / (c1 + c2);
        return Some((0.0, MU0 * C0 * g_eq, c_eq / EPS0));
    }
    None
}

/// Evaluates the floating common-node shunt admittance `(Y_s1 * Y_s2) / (Y_s1 + Y_s2)`
/// for a `single`-mode `PiNetwork` element under `exp(+i omega t)`.
pub(crate) fn single_pi_floating_shunt_y(bc: &LumpedElementBc, omega: f64) -> C {
    let y1 = c(bc.g_shunt_start_s, omega * bc.c_shunt_start_f);
    let y2 = c(bc.g_shunt_end_s, omega * bc.c_shunt_end_f);
    let sum = y1 + y2;
    if sum.norm() <= 1e-300 {
        c(0.0, 0.0)
    } else {
        (y1 * y2) / sum
    }
}

/// Reduces voltage functionals on all `lumped_elements` and returns static `(K_le, C_le, M_le)` CSR matrices.
pub(crate) fn assemble_lumped_elements_driven_kcm(
    n: usize,
    red: &femcore::periodic::Reduction,
    elements: &mut [AssembledLumpedElement],
) -> (RCsr, RCsr, RCsr) {
    if elements.is_empty() {
        return (RCsr::zeros(0, 0), RCsr::zeros(0, 0), RCsr::zeros(0, 0));
    }
    let mut k_coo = Coo::new(n, n);
    let mut c_coo = Coo::new(n, n);
    let mut m_coo = Coo::new(n, n);
    for el in elements {
        el.set_reduced(|v| reduce_real_vec(red, v));
        add_lumped_element_driven_static_kcm(el, &mut k_coo, &mut c_coo, &mut m_coo);
    }
    (k_coo.to_csr(), c_coo.to_csr(), m_coo.to_csr())
}

/// Sparse outer-product matrix `alpha * u * v^T` from full-DOF vectors `u` and `v`.
pub(crate) fn add_outer_product_to_coo(coo: &mut Coo, u: &[f64], v: &[f64], alpha: f64) {
    if alpha == 0.0 {
        return;
    }
    let nz_u: Vec<(usize, f64)> = u.iter().copied().enumerate().filter(|&(_, val)| val.abs() > 0.0).collect();
    let nz_v: Vec<(usize, f64)> = v.iter().copied().enumerate().filter(|&(_, val)| val.abs() > 0.0).collect();
    for &(r, ur) in &nz_u {
        for &(c_idx, vc) in &nz_v {
            coo.push(r, c_idx, alpha * ur * vc);
        }
    }
}

/// Outer-product sparse matrix `alpha * b * b^T` from a full-DOF vector `b`.
pub(crate) fn add_rank1_b_to_coo(coo: &mut Coo, b: &[f64], alpha: f64) {
    add_outer_product_to_coo(coo, b, b, alpha);
}

/// Stamps frequency-independent `K, C, M` contributions of one `AssembledLumpedElement` in `Study::Driven`
/// (parallel/single-series RLC, `PiNetwork` shunts and single-component arch). Multi-component series branches
/// and frequency-dependent terms (`TabulatedSParam`, mixed floating-RC `single`-mode shunts) are handled separately.
pub(crate) fn add_lumped_element_driven_static_kcm(
    el: &AssembledLumpedElement,
    k_coo: &mut Coo,
    c_coo: &mut Coo,
    m_coo: &mut Coo,
) {
    let stamp_kcm = |k: &mut Coo, c: &mut Coo, m: &mut Coo, b: &[f64], (ak, ac, am): (f64, f64, f64)| {
        add_rank1_b_to_coo(k, b, ak);
        add_rank1_b_to_coo(c, b, ac);
        add_rank1_b_to_coo(m, b, am);
    };
    match el.bc.topology {
        LumpedElementTopology::Parallel | LumpedElementTopology::Series => {
            if !lumped_element_needs_series_border(&el.bc) {
                stamp_kcm(k_coo, c_coo, m_coo, &el.b_full, lumped_element_kcm_scalars(&el.bc, None));
            }
        }
        LumpedElementTopology::PiNetwork => {
            let (r_s, l_s, c_s) = (el.bc.r_series_ohm, el.bc.l_series_h, el.bc.c_series_f);
            let ser_static = if !lumped_element_needs_series_border(&el.bc) {
                (
                    if l_s > 0.0 { MU0 / l_s } else { 0.0 },
                    if r_s > 0.0 { MU0 * C0 / r_s } else { 0.0 },
                    if c_s > 0.0 { c_s / EPS0 } else { 0.0 },
                )
            } else {
                (0.0, 0.0, 0.0)
            };
            if !el.b_1_full.is_empty() {
                stamp_kcm(
                    k_coo,
                    c_coo,
                    m_coo,
                    &el.b_1_full,
                    (0.0, MU0 * C0 * el.bc.g_shunt_start_s, el.bc.c_shunt_start_f / EPS0),
                );
                stamp_kcm(
                    k_coo,
                    c_coo,
                    m_coo,
                    &el.b_2_full,
                    (0.0, MU0 * C0 * el.bc.g_shunt_end_s, el.bc.c_shunt_end_f / EPS0),
                );
                let b_diff = el.b_diff_full();
                stamp_kcm(k_coo, c_coo, m_coo, &b_diff, ser_static);
            } else {
                stamp_kcm(k_coo, c_coo, m_coo, &el.b_full, ser_static);
                if let Some(shunt_kcm) = lumped_element_single_pi_shunt_static(&el.bc) {
                    stamp_kcm(k_coo, c_coo, m_coo, &el.b_full, shunt_kcm);
                }
            }
        }
        LumpedElementTopology::TabulatedSParam => {}
    }
}

/// Assembles the first-order Silver-Müller radiation ABC surface operator
/// `C_rad = int_{Gamma_rad} sqrt(eps_r_iso / mu_r_iso) psi_|| . psi_|| dS` (`n x n`) on a 3D simplex mesh (`PCBF-14`).
pub(crate) fn assemble_radiation_abc_3d_ref(
    mesh: &Discretisation,
    ned: &Ned3,
    pec_labels: &[i32],
    rad_labels: &[i32],
    cell_eps_re: CellRef<'_, [[f64; 3]; 3]>,
    cell_mur: CellRef<'_, f64>,
) -> Result<RCsr, String> {
    let n = ned.n_dofs();
    if rad_labels.is_empty() {
        return Ok(RCsr::zeros(n, n));
    }
    let geo = geometry(mesh);
    let face_to_cell = build_face_to_cell_3d(mesh);
    let mut seen_pec = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        if pec_labels.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            seen_pec.insert(sorted3(fv[0], fv[1], fv[2]));
        }
    }
    let mut rad_tris = Vec::new();
    let mut seen_rad = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        if !rad_labels.contains(&mesh.facet_labels[f]) {
            continue;
        }
        let fv = mesh.facet(f);
        let key = sorted3(fv[0], fv[1], fv[2]);
        if seen_pec.contains(&key) || !seen_rad.insert(key) {
            continue;
        }
        rad_tris.push(key);
    }
    if rad_tris.is_empty() {
        return Err("radiation boundary selects no non-PEC triangles".into());
    }
    let mut coo = Coo::new(n, n);
    for tri in rad_tris {
        let (ci, _, _, bnd_dofs, weights, psi_q) =
            eval_triangle_tangential_basis_ordered(mesh, ned, &geo, &face_to_cell, tri)?;
        let eps3 = cell_eps_re.get_cell(&mesh.cell_labels, ci);
        let eps_iso = ((eps3[0][0] + eps3[1][1] + eps3[2][2]) / 3.0).max(1e-30);
        let mu_iso = (*cell_mur.get_cell(&mesh.cell_labels, ci)).max(1e-30);
        let eta_rel_inv = (eps_iso / mu_iso).sqrt();
        let nb = bnd_dofs.len();
        let mut loc = vec![0.0; nb * nb];
        for (q, &wq) in weights.iter().enumerate() {
            let pq = &psi_q[q];
            let s = wq * eta_rel_inv;
            for a in 0..nb {
                for b in 0..nb {
                    loc[a * nb + b] += s * dot3(pq[a], pq[b]);
                }
            }
        }
        coo.push_block(&bnd_dofs, &bnd_dofs, &loc);
    }
    Ok(coo.to_csr())
}

/// Builds `(K_le, C_le, M_le)` full-DOF contributions from passive `lumped_element` sheets for cavity eigensolves.
pub(crate) fn assemble_lumped_elements_cavity_kcm(
    n: usize,
    omega_ref: f64,
    elements: &[AssembledLumpedElement],
) -> Result<(RCsr, RCsr, RCsr), String> {
    if elements.is_empty() {
        return Ok((RCsr::zeros(0, 0), RCsr::zeros(0, 0), RCsr::zeros(0, 0)));
    }
    let mut k_coo = Coo::new(n, n);
    let mut c_coo = Coo::new(n, n);
    let mut m_coo = Coo::new(n, n);
    for el in elements {
        match el.bc.topology {
            LumpedElementTopology::TabulatedSParam => {
                return Err("tabulated_sparam lumped_element requires study='driven', not 'cavity'".to_string());
            }
            LumpedElementTopology::Parallel | LumpedElementTopology::Series => {
                let (ak, ac, am) = lumped_element_kcm_scalars(&el.bc, Some(omega_ref));
                add_rank1_b_to_coo(&mut k_coo, &el.b_full, ak);
                add_rank1_b_to_coo(&mut c_coo, &el.b_full, ac);
                add_rank1_b_to_coo(&mut m_coo, &el.b_full, am);
            }
            LumpedElementTopology::PiNetwork => {
                if !el.b_1_full.is_empty() {
                    add_rank1_b_to_coo(&mut c_coo, &el.b_1_full, MU0 * C0 * el.bc.g_shunt_start_s);
                    add_rank1_b_to_coo(&mut m_coo, &el.b_1_full, el.bc.c_shunt_start_f / EPS0);
                    add_rank1_b_to_coo(&mut c_coo, &el.b_2_full, MU0 * C0 * el.bc.g_shunt_end_s);
                    add_rank1_b_to_coo(&mut m_coo, &el.b_2_full, el.bc.c_shunt_end_f / EPS0);
                    if el.bc.r_series_ohm > 0.0 || el.bc.l_series_h > 0.0 || el.bc.c_series_f > 0.0 {
                        let [g_ser, b_ser] = BranchModel::PiNetwork {
                            r_series_ohm: el.bc.r_series_ohm,
                            l_series_h: el.bc.l_series_h,
                            c_series_f: el.bc.c_series_f,
                            g_shunt_start_s: 0.0,
                            c_shunt_start_f: 0.0,
                            g_shunt_end_s: 0.0,
                            c_shunt_end_f: 0.0,
                        }
                        .admittance_1port(omega_ref)
                        .map_err(|e| e.to_string())?;
                        let (ak, ac, am) = admittance_to_kcm_scalars(g_ser, b_ser, omega_ref);
                        let b_diff = el.b_diff_full();
                        add_rank1_b_to_coo(&mut k_coo, &b_diff, ak);
                        add_rank1_b_to_coo(&mut c_coo, &b_diff, ac);
                        add_rank1_b_to_coo(&mut m_coo, &b_diff, am);
                    }
                } else {
                    let [g_eff, b_eff] =
                        el.bc.to_branch_model().admittance_1port(omega_ref).map_err(|e| e.to_string())?;
                    let (ak, ac, am) = admittance_to_kcm_scalars(g_eff, b_eff, omega_ref);
                    add_rank1_b_to_coo(&mut k_coo, &el.b_full, ak);
                    add_rank1_b_to_coo(&mut c_coo, &el.b_full, ac);
                    add_rank1_b_to_coo(&mut m_coo, &el.b_full, am);
                }
            }
        }
    }
    Ok((k_coo.to_csr(), c_coo.to_csr(), m_coo.to_csr()))
}

/// Builds a canonical in-plane orthonormal frame `(u_hat, v_hat)` for a plane with unit normal `n_out`.
/// The frame depends only on the plane orientation (via `n_canon` with first dominant coordinate positive),
/// so parallel opposite port planes (e.g. `y = 0` and `y = L`) share identical `(u_hat, v_hat)` axes.
pub(crate) fn canonical_plane_axes(n_out: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let mut sign = 1.0;
    for k in 0..3 {
        if n_out[k].abs() > 1e-6 {
            if n_out[k] < 0.0 {
                sign = -1.0;
            }
            break;
        }
    }
    let n_canon = [sign * n_out[0], sign * n_out[1], sign * n_out[2]];
    let ref_axis = if n_canon[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let rn = dot3(ref_axis, n_canon);
    let u_raw = [ref_axis[0] - rn * n_canon[0], ref_axis[1] - rn * n_canon[1], ref_axis[2] - rn * n_canon[2]];
    let ul = norm3(u_raw).max(1e-300);
    let u_hat = [u_raw[0] / ul, u_raw[1] / ul, u_raw[2] / ul];
    let v_raw = cross3(n_canon, u_hat);
    let vl = norm3(v_raw).max(1e-300);
    let v_hat = [v_raw[0] / vl, v_raw[1] / vl, v_raw[2] / vl];
    (u_hat, v_hat)
}

/// Validates multi-waveport overlaps: identical faces with distinct mode indices are allowed,
/// while duplicate `(face, mode)` pairs or partial facet overlaps fail with a clear error (`PCBF-1`).
pub(crate) fn check_waveport_face_overlaps<T: Ord>(bcs: &[WavePortBc], key_sets: &[BTreeSet<T>]) -> Result<(), String> {
    for i in 0..bcs.len() {
        for j in (i + 1)..bcs.len() {
            let overlap = key_sets[i].intersection(&key_sets[j]).count();
            if overlap == 0 {
                continue;
            }
            if overlap != key_sets[i].len() || overlap != key_sets[j].len() {
                return Err(format!(
                    "waveport '{}' and '{}' partially overlap on {overlap} facet(s); multi-mode waveports must cover the exact same port face",
                    bcs[i].name, bcs[j].name
                ));
            }
            if bcs[i].tem == bcs[j].tem && bcs[i].mode == bcs[j].mode {
                return Err(format!(
                    "waveport '{}' and '{}' share the same port face and mode {} (use distinct 'mode' indices for multi-mode ports)",
                    bcs[i].name, bcs[j].name, bcs[i].mode
                ));
            }
        }
    }
    Ok(())
}

/// Evaluates the 3D transverse electric field `e_t(x_{c,q}) = E_u u_hat + E_v v_hat` and dual magnetic-flux
/// vector `h_t(x_{c,q}) = e_t + grad_t phi` at the 6 Dunavant quadrature points of every triangle `c` in `mesh_2d`
/// for a 2D guided eigenmode `(et, phi)`, biorthogonally normalizes `<e_t, mu_r^-1 h_t>_{Gamma_p} = 1`
/// (exact `x^T B x = 1` biorthogonality including the longitudinal potential gradient `grad_t phi`), and returns
/// `(e_t_at_cq, h_t_at_cq, canonical_orientation_score)`.
pub(crate) fn evaluate_and_normalize_2d_mode(
    mesh_2d: &SimplexMesh,
    order: usize,
    et: &[f64],
    phi: &[f64],
    u_hat: [f64; 3],
    v_hat: [f64; 3],
    mu_r_2d: &[f64],
    tri_weights: &[Vec<f64>],
) -> (Vec<Vec<[f64; 3]>>, Vec<Vec<[f64; 3]>>, f64) {
    let nc = mesh_2d.n_cells();
    let geo_2d = geometry(mesh_2d);
    let cd_2d = cell_data(mesh_2d, order);
    let quad2 = quad_rule(2, 4);
    let nq = quad2.w.len();
    let nloc_e = if order == 1 { 3 } else { 8 };
    let mut w2 = vec![[0.0; 2]; nloc_e];
    let mut curl2 = vec![0.0; nloc_e];
    let mut pd = Vec::new();
    let tab_phi: Vec<(Vec<f64>, Vec<f64>)> = quad2.lam.iter().map(|l| shape(l, order)).collect();

    let mut e_fields = Vec::with_capacity(nc);
    let mut h_fields = Vec::with_capacity(nc);
    let mut norm2_acc = 0.0;
    let mut u_c = 0.0;
    let mut v_c = 0.0;
    let mut area_tot = 0.0;

    for c in 0..nc {
        let v = mesh_2d.cell(c);
        let (p0, p1, p2) = (mesh_2d.point(v[0] as usize), mesh_2d.point(v[1] as usize), mesh_2d.point(v[2] as usize));
        let g2 = tri_g(&geo_2d, c);
        let imu = 1.0 / mu_r_2d[c];
        mesh_2d.cell_dofs(c, order, &mut pd);
        let nl = pd.len();
        let mut cell_eq = Vec::with_capacity(nq);
        let mut cell_hq = Vec::with_capacity(nq);
        for q in 0..nq {
            let l = &quad2.lam[q];
            let uq = l[0] * p0[0] + l[1] * p1[0] + l[2] * p2[0];
            let vq = l[0] * p0[1] + l[1] * p1[1] + l[2] * p2[1];
            let wq = tri_weights[c][q];
            u_c += wq * uq;
            v_c += wq * vq;
            area_tot += wq;

            edge_basis(l, &g2, &cd_2d.sign[c], order, &mut w2, &mut curl2);
            let (mut eu, mut ev) = (0.0, 0.0);
            for s in 0..nloc_e {
                let coef = et[cd_2d.gdofs[c][s]];
                eu += coef * w2[s][0];
                ev += coef * w2[s][1];
            }
            let (_, ref dn) = tab_phi[q];
            let (mut gu, mut gv) = (0.0, 0.0);
            for a in 0..nl {
                let pf = phi[pd[a]];
                let mut dnu = 0.0;
                let mut dnv = 0.0;
                for k in 0..3 {
                    dnu += dn[a * 3 + k] * geo_2d.g[c * 6 + k * 2];
                    dnv += dn[a * 3 + k] * geo_2d.g[c * 6 + k * 2 + 1];
                }
                gu += pf * dnu;
                gv += pf * dnv;
            }
            let e3 = [eu * u_hat[0] + ev * v_hat[0], eu * u_hat[1] + ev * v_hat[1], eu * u_hat[2] + ev * v_hat[2]];
            let hu = eu + gu;
            let hv = ev + gv;
            let h3 = [hu * u_hat[0] + hv * v_hat[0], hu * u_hat[1] + hv * v_hat[1], hu * u_hat[2] + hv * v_hat[2]];
            norm2_acc += wq * imu * dot3(e3, h3);
            cell_eq.push(e3);
            cell_hq.push(h3);
        }
        e_fields.push(cell_eq);
        h_fields.push(cell_hq);
    }

    let h_sign = if norm2_acc < 0.0 { -1.0 } else { 1.0 };
    let inv_norm = 1.0 / norm2_acc.abs().max(1e-300).sqrt();
    for (ceq, chq) in e_fields.iter_mut().zip(h_fields.iter_mut()) {
        for (e3, h3) in ceq.iter_mut().zip(chq.iter_mut()) {
            e3[0] *= inv_norm;
            e3[1] *= inv_norm;
            e3[2] *= inv_norm;
            h3[0] *= h_sign * inv_norm;
            h3[1] *= h_sign * inv_norm;
            h3[2] *= h_sign * inv_norm;
        }
    }

    u_c /= area_tot.max(1e-300);
    v_c /= area_tot.max(1e-300);
    let span = area_tot.sqrt().max(1e-12);

    // Deterministic orientation moment to fix the global +/- sign on parallel planes
    let pref_dir = [
        u_hat[0] + std::f64::consts::FRAC_1_PI * v_hat[0],
        u_hat[1] + std::f64::consts::FRAC_1_PI * v_hat[1],
        u_hat[2] + std::f64::consts::FRAC_1_PI * v_hat[2],
    ];
    let mut m0 = 0.0;
    let mut m1 = 0.0;
    let mut peak_val = 0.0;
    let mut peak_mag2 = -1.0;

    for c in 0..nc {
        let v = mesh_2d.cell(c);
        let (p0, p1, p2) = (mesh_2d.point(v[0] as usize), mesh_2d.point(v[1] as usize), mesh_2d.point(v[2] as usize));
        for q in 0..nq {
            let l = &quad2.lam[q];
            let uq = (l[0] * p0[0] + l[1] * p1[0] + l[2] * p2[0] - u_c) / span;
            let vq = (l[0] * p0[1] + l[1] * p1[1] + l[2] * p2[1] - v_c) / span;
            let wq = tri_weights[c][q];
            let e3 = e_fields[c][q];
            let proj = dot3(e3, pref_dir);
            m0 += wq * proj;
            m1 += wq * (uq + 0.2718281828 * vq) * proj;
            let mag2 = dot3(e3, e3);
            if mag2 > peak_mag2 + 1e-12 && proj.abs() > 1e-6 * mag2.sqrt() {
                peak_mag2 = mag2;
                peak_val = proj;
            }
        }
    }

    let score = if m0.abs() > 1e-4 * area_tot.sqrt() {
        m0
    } else if m1.abs() > 1e-5 * area_tot.sqrt() {
        m1
    } else {
        peak_val
    };

    if score < 0.0 {
        for (ceq, chq) in e_fields.iter_mut().zip(h_fields.iter_mut()) {
            for (e3, h3) in ceq.iter_mut().zip(chq.iter_mut()) {
                e3[0] = -e3[0];
                e3[1] = -e3[1];
                e3[2] = -e3[2];
                h3[0] = -h3[0];
                h3[1] = -h3[1];
                h3[2] = -h3[2];
            }
        }
    }

    (e_fields, h_fields, score.abs())
}

/// Computes the $\mu_r^{-1}$-weighted inner product $\langle \mathbf{e}_1, \mathbf{e}_2 \rangle_{\Gamma_p}$.
fn mode_overlap(e1: &[Vec<[f64; 3]>], e2: &[Vec<[f64; 3]>], mu_r_2d: &[f64], tri_weights: &[Vec<f64>]) -> f64 {
    let mut acc = 0.0;
    for (c, (c1, c2)) in e1.iter().zip(e2).enumerate() {
        let imu = 1.0 / mu_r_2d[c];
        for (q, (&v1, &v2)) in c1.iter().zip(c2).enumerate() {
            acc += tri_weights[c][q] * imu * dot3(v1, v2);
        }
    }
    acc
}

/// 2D electrostatic Laplace TEM mode solution on a waveport cross-section with $\ge 2$ disjoint
/// conductor boundary components.
#[derive(Clone, Debug)]
pub(crate) struct TemPortMode2d {
    pub phi: Vec<f64>,
    pub phi0: Vec<f64>,
    pub norm: f64,
    pub order: usize,
    pub n_eff: f64,
    pub z0_ohm: f64,
    pub c_per_m: f64,
    pub l_per_m: f64,
    pub residual: f64,
}

impl TemPortMode2d {
    fn eval_neg_grad_normalized(
        &self,
        pot: &[f64],
        mesh_2d: &SimplexMesh,
        geo_2d: &Geometry,
        cell: usize,
        lam: &[f64],
        dofs_buf: &mut Vec<usize>,
    ) -> [f64; 2] {
        mesh_2d.cell_dofs(cell, self.order, dofs_buf);
        let (_, dn) = shape(lam, self.order);
        let nloc = dofs_buf.len();
        let mut grad_phi = [0.0; 2];
        for a in 0..nloc {
            let coef = pot[dofs_buf[a]];
            for b in 0..3 {
                let dnab = dn[a * 3 + b];
                let gbase = cell * 6 + b * 2;
                grad_phi[0] += coef * dnab * geo_2d.g[gbase];
                grad_phi[1] += coef * dnab * geo_2d.g[gbase + 1];
            }
        }
        [-grad_phi[0] / self.norm, -grad_phi[1] / self.norm]
    }

    /// Evaluates the power-normalized transverse TEM electric field
    /// $\hat{\mathbf{e}}_t = -\nabla_t \phi / \sqrt{w_{\text{vac}}}$
    /// at barycentric point `lam` inside 2D triangle `cell`.
    #[inline]
    pub fn eval_e_2d(
        &self,
        mesh_2d: &SimplexMesh,
        geo_2d: &Geometry,
        cell: usize,
        lam: &[f64],
        dofs_buf: &mut Vec<usize>,
    ) -> [f64; 2] {
        self.eval_neg_grad_normalized(&self.phi, mesh_2d, geo_2d, cell, lam, dofs_buf)
    }

    /// Evaluates the biorthogonal dual TEM magnetic-flux vector
    /// $\hat{\mathbf{g}}_t = -\nabla_t \phi_0 / \sqrt{w_{\text{vac}}}$ (so $\langle \hat{\mathbf{e}}_t, \mu_r^{-1}\hat{\mathbf{g}}_t\rangle = 1$ even on inhomogeneous quasi-TEM cross-sections).
    #[inline]
    pub fn eval_g_2d(
        &self,
        mesh_2d: &SimplexMesh,
        geo_2d: &Geometry,
        cell: usize,
        lam: &[f64],
        dofs_buf: &mut Vec<usize>,
    ) -> [f64; 2] {
        self.eval_neg_grad_normalized(&self.phi0, mesh_2d, geo_2d, cell, lam, dofs_buf)
    }
}

/// Partitions 1D conductor boundary facets (`label == 1` PEC or `label >= 3` IBC; ignoring PMC `label == 2`)
/// into connected components, ordered deterministically with Component `0` as the reference ground conductor
/// (largest 2D bounding-box span) and Components `1..` as interior/signal conductors sorted by distance from
/// the 2D port centroid.
pub(crate) fn conductor_components_2d(mesh_2d: &SimplexMesh) -> Vec<Vec<usize>> {
    let nf = mesh_2d.n_facets();
    let mut cond_facets = Vec::new();
    let mut vert_to_facets: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for fi in 0..nf {
        let lbl = mesh_2d.facet_labels[fi];
        if lbl != 1 && lbl < 3 {
            continue;
        }
        let fv = mesh_2d.facet(fi);
        if fv.len() < 2 {
            continue;
        }
        cond_facets.push(fi);
        vert_to_facets.entry(fv[0]).or_default().push(fi);
        vert_to_facets.entry(fv[1]).or_default().push(fi);
    }
    if cond_facets.is_empty() {
        return Vec::new();
    }

    let mut visited = vec![false; nf];
    let mut comps_raw: Vec<Vec<usize>> = Vec::new();
    for &start_fi in &cond_facets {
        if visited[start_fi] {
            continue;
        }
        visited[start_fi] = true;
        let mut comp = Vec::new();
        let mut q = VecDeque::new();
        q.push_back(start_fi);
        while let Some(fi) = q.pop_front() {
            comp.push(fi);
            let fv = mesh_2d.facet(fi);
            for &v in fv {
                if let Some(nbrs) = vert_to_facets.get(&v) {
                    for &nfi in nbrs {
                        if !visited[nfi] {
                            visited[nfi] = true;
                            q.push_back(nfi);
                        }
                    }
                }
            }
        }
        comp.sort_unstable();
        comps_raw.push(comp);
    }

    // Area-weighted centroid and bounding span of the whole 2D port mesh
    let mut port_u_acc = 0.0;
    let mut port_v_acc = 0.0;
    let mut port_area = 0.0;
    let mut p_u_min = f64::INFINITY;
    let mut p_u_max = f64::NEG_INFINITY;
    let mut p_v_min = f64::INFINITY;
    let mut p_v_max = f64::NEG_INFINITY;
    for c in 0..mesh_2d.n_cells() {
        let cv = mesh_2d.cell(c);
        let p0 = mesh_2d.point(cv[0] as usize);
        let p1 = mesh_2d.point(cv[1] as usize);
        let p2 = mesh_2d.point(cv[2] as usize);
        let area = 0.5 * ((p1[0] - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (p1[1] - p0[1])).abs();
        port_area += area;
        port_u_acc += area * (p0[0] + p1[0] + p2[0]) / 3.0;
        port_v_acc += area * (p0[1] + p1[1] + p2[1]) / 3.0;
        for p in [p0, p1, p2] {
            p_u_min = p_u_min.min(p[0]);
            p_u_max = p_u_max.max(p[0]);
            p_v_min = p_v_min.min(p[1]);
            p_v_max = p_v_max.max(p[1]);
        }
    }
    let u_port = if port_area > 0.0 { port_u_acc / port_area } else { 0.0 };
    let v_port = if port_area > 0.0 { port_v_acc / port_area } else { 0.0 };
    let port_span = (p_u_max - p_u_min).hypot(p_v_max - p_v_min).max(1e-12);

    struct CompMeta {
        facets: Vec<usize>,
        diag: f64,
        u_c: f64,
        v_c: f64,
        min_v: u32,
        dist_port: f64,
    }

    let mut metas: Vec<CompMeta> = comps_raw
        .into_iter()
        .map(|facets| {
            let (mut u_min, mut u_max) = (f64::INFINITY, f64::NEG_INFINITY);
            let (mut v_min, mut v_max) = (f64::INFINITY, f64::NEG_INFINITY);
            let (mut len_sum, mut u_w, mut v_w) = (0.0, 0.0, 0.0);
            let mut min_v = u32::MAX;
            for &fi in &facets {
                let fv = mesh_2d.facet(fi);
                let pa = mesh_2d.point(fv[0] as usize);
                let pb = mesh_2d.point(fv[1] as usize);
                min_v = min_v.min(fv[0]).min(fv[1]);
                for p in [pa, pb] {
                    u_min = u_min.min(p[0]);
                    u_max = u_max.max(p[0]);
                    v_min = v_min.min(p[1]);
                    v_max = v_max.max(p[1]);
                }
                let seg_len = (pb[0] - pa[0]).hypot(pb[1] - pa[1]);
                len_sum += seg_len;
                u_w += seg_len * 0.5 * (pa[0] + pb[0]);
                v_w += seg_len * 0.5 * (pa[1] + pb[1]);
            }
            let diag = (u_max - u_min).hypot(v_max - v_min);
            let u_c = if len_sum > 0.0 { u_w / len_sum } else { 0.5 * (u_min + u_max) };
            let v_c = if len_sum > 0.0 { v_w / len_sum } else { 0.5 * (v_min + v_max) };
            let dist_port = (u_c - u_port).hypot(v_c - v_port);
            CompMeta { facets, diag, u_c, v_c, min_v, dist_port }
        })
        .collect();

    let tie_tol = 1e-9 * port_span;
    let quant = |x: f64| -> i64 { (x / tie_tol).round() as i64 };
    // Reference ground: largest bounding-box diagonal; break near-ties by smaller v_c, u_c, min_v.
    let ground_idx = metas
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| {
            (-quant(a.diag))
                .cmp(&(-quant(b.diag)))
                .then_with(|| quant(a.v_c).cmp(&quant(b.v_c)))
                .then_with(|| quant(a.u_c).cmp(&quant(b.u_c)))
                .then_with(|| a.min_v.cmp(&b.min_v))
        })
        .map_or(0, |(i, _)| i);

    let ground = metas.swap_remove(ground_idx);
    metas.sort_by(|a, b| {
        quant(a.dist_port)
            .cmp(&quant(b.dist_port))
            .then_with(|| quant(a.diag).cmp(&quant(b.diag)))
            .then_with(|| quant(a.u_c).cmp(&quant(b.u_c)))
            .then_with(|| quant(a.v_c).cmp(&quant(b.v_c)))
            .then_with(|| a.min_v.cmp(&b.min_v))
    });

    let mut ordered = Vec::with_capacity(1 + metas.len());
    ordered.push(ground.facets);
    for m in metas {
        ordered.push(m.facets);
    }
    ordered
}

#[inline]
fn dot_slice(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn free_dirichlet_rel_residual(k: &RCsr, u: &[f64], fixed: &[usize], vals: &[f64]) -> f64 {
    let n = u.len();
    let mut is_fixed = vec![false; n];
    for &i in fixed {
        is_fixed[i] = true;
    }
    let mut u_dir = vec![0.0; n];
    for (&i, &v) in fixed.iter().zip(vals) {
        u_dir[i] = v;
    }
    let ku = k.matvec(u);
    let kd = k.matvec(&u_dir);
    let mut r2 = 0.0;
    let mut b2 = 0.0;
    for i in 0..n {
        if !is_fixed[i] {
            r2 += ku[i] * ku[i];
            b2 += kd[i] * kd[i];
        }
    }
    r2.sqrt() / b2.sqrt().max(1e-30)
}

/// Solves the 2D electrostatic Laplace TEM mode between disjoint conductor components on `mesh_2d`,
/// returning normalized field potential `phi`, effective index `n_eff`, characteristic impedance
/// `Z_0 = sqrt(L'/C')`, `C'`, and `L'`.
pub(crate) fn solve_tem_port_mode_2d(
    port_name: &str,
    mesh_2d: &SimplexMesh,
    eps_2d: &[EpsCell],
    mur_2d: &[f64],
    order: usize,
    mode_idx: usize,
) -> Result<TemPortMode2d, String> {
    let comps = conductor_components_2d(mesh_2d);
    let conductor_loops = comps.len();
    if conductor_loops < 2 {
        return Err(format!(
            "waveport '{port_name}' with tem=true requires at least 2 disjoint conductor boundary components \
             on the 2D port cross-section, found {conductor_loops} (hollow single-conductor waveguides have no \
             TEM mode; set tem=false)"
        ));
    }
    let max_tem_modes = conductor_loops - 1;
    if mode_idx == 0 || mode_idx > max_tem_modes {
        return Err(format!(
            "waveport '{port_name}' with tem=true requested mode {mode_idx}, but {conductor_loops} disjoint \
             conductor components support at most {max_tem_modes} TEM mode(s)"
        ));
    }

    let mut tem_labels = mesh_2d.facet_labels.clone();
    for (ci, comp) in comps.iter().enumerate() {
        let tag = if ci == mode_idx { 101 } else { 100 };
        for &fi in comp {
            tem_labels[fi] = tag;
        }
    }
    let tem_mesh = SimplexMesh::new(
        2,
        mesh_2d.points.clone(),
        mesh_2d.cells.clone(),
        mesh_2d.cell_labels.clone(),
        mesh_2d.facets.clone(),
        tem_labels,
    );
    let dir_map = BTreeMap::from([(100, 0.0_f64), (101, 1.0_f64)]);
    let (fixed, vals) = dirichlet_constraints(&tem_mesh, &dir_map, order);
    let n_dofs = tem_mesh.n_dofs(order);
    let rhs_zero = vec![0.0; n_dofs];

    let eps_tensors: Vec<[[f64; 3]; 3]> =
        eps_2d.iter().map(|e| [[e.xx, e.xy, 0.0], [e.xy, e.yy, 0.0], [0.0, 0.0, e.zz]]).collect();
    let k_eps = assemble_laplace_tensor(&tem_mesh, order, &eps_tensors);
    let phi = solve_dirichlet(&k_eps, &rhs_zero, &fixed, &vals)?;
    let res_eps = free_dirichlet_rel_residual(&k_eps, &phi, &fixed, &vals);
    let w_eps = dot_slice(&phi, &k_eps.matvec(&phi));
    if !(w_eps > 0.0 && w_eps.is_finite()) {
        return Err(format!(
            "waveport '{port_name}' TEM Laplace solve yielded non-positive dielectric energy ({w_eps:.3e})"
        ));
    }
    let c_per_m = EPS0 * w_eps;

    let inv_mur: Vec<f64> = mur_2d.iter().map(|&m| 1.0 / m.max(1e-30)).collect();
    let k_vac = assemble_laplace(&tem_mesh, order, &inv_mur);
    let phi0 = solve_dirichlet(&k_vac, &rhs_zero, &fixed, &vals)?;
    let res_vac = free_dirichlet_rel_residual(&k_vac, &phi0, &fixed, &vals);
    let w_vac = dot_slice(&phi0, &k_vac.matvec(&phi0));
    if !(w_vac > 0.0 && w_vac.is_finite()) {
        return Err(format!(
            "waveport '{port_name}' TEM reference Laplace solve yielded non-positive magnetic energy ({w_vac:.3e})"
        ));
    }
    let l_per_m = MU0 / w_vac;

    let n_eff = C0 * (l_per_m * c_per_m).sqrt();
    let z0_ohm = (l_per_m / c_per_m).sqrt();
    let norm = w_vac.sqrt();
    let residual = res_eps.max(res_vac);

    Ok(TemPortMode2d { phi, phi0, norm, order, n_eff, z0_ohm, c_per_m, l_per_m, residual })
}

/// Assembles all 3D `waveport` boundary conditions by extracting the 2D boundary mesh on each waveport plane
/// and solving the 2D waveguide mode problem (`nyx_ems::modes`) with smooth phase alignment across anchor frequencies.
#[allow(clippy::too_many_arguments)]
pub fn assemble_waveports_3d(
    mesh: &Discretisation,
    ned: &Ned3,
    pec_labels: &[i32],
    pmc_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    waveport_bcs: &[WavePortBc],
    cell_eps_3d: &[[[f64; 3]; 3]],
    cell_mur_3d: &[f64],
    f_min: f64,
    f_max: f64,
) -> Result<Vec<AssembledWavePort>, String> {
    assemble_waveports_3d_ref(
        mesh,
        ned,
        pec_labels,
        pmc_labels,
        ibc_bcs,
        waveport_bcs,
        &[],
        CellRef::Slice(cell_eps_3d),
        CellRef::Slice(cell_mur_3d),
        f_min,
        f_max,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_waveports_3d_ref(
    mesh: &Discretisation,
    ned: &Ned3,
    pec_labels: &[i32],
    pmc_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    waveport_bcs: &[WavePortBc],
    rad_labels: &[i32],
    cell_eps_3d: CellRef<'_, [[f64; 3]; 3]>,
    cell_mur_3d: CellRef<'_, f64>,
    f_min: f64,
    f_max: f64,
) -> Result<Vec<AssembledWavePort>, String> {
    if waveport_bcs.is_empty() {
        return Ok(Vec::new());
    }
    let eps_c: Vec<C3> = (0..mesh.n_cells())
        .map(|ci| {
            let er = cell_eps_3d.get_cell(&mesh.cell_labels, ci);
            [
                [c(er[0][0], 0.0), c(er[0][1], 0.0), c(er[0][2], 0.0)],
                [c(er[1][0], 0.0), c(er[1][1], 0.0), c(er[1][2], 0.0)],
                [c(er[2][0], 0.0), c(er[2][1], 0.0), c(er[2][2], 0.0)],
            ]
        })
        .collect();
    let mui_c: Vec<C3> = (0..mesh.n_cells())
        .map(|ci| crate::mixed_ops::iso_mu_inv_c3(*cell_mur_3d.get_cell(&mesh.cell_labels, ci)))
        .collect();
    assemble_waveports_3d_complex_ref(
        mesh,
        ned,
        pec_labels,
        pmc_labels,
        ibc_bcs,
        waveport_bcs,
        rad_labels,
        cell_eps_3d,
        cell_mur_3d,
        CellRef::Slice(&eps_c),
        CellRef::Slice(&mui_c),
        None,
        None,
        f_min,
        f_max,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_waveports_3d_complex_ref(
    mesh: &Discretisation,
    ned: &Ned3,
    pec_labels: &[i32],
    pmc_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    waveport_bcs: &[WavePortBc],
    rad_labels: &[i32],
    cell_eps_3d: CellRef<'_, [[f64; 3]; 3]>,
    cell_mur_3d: CellRef<'_, f64>,
    eps_0_3d: CellRef<'_, C3>,
    mu_inv_0_3d: CellRef<'_, C3>,
    pml_table: Option<&EmPmlTable>,
    fixed_dofs: Option<&BTreeSet<usize>>,
    f_min: f64,
    f_max: f64,
) -> Result<Vec<AssembledWavePort>, String> {
    if waveport_bcs.is_empty() {
        return Ok(Vec::new());
    }
    let n = ned.n_dofs();
    let order = ned.order;
    let geo = geometry(mesh);
    let face_to_cell = build_face_to_cell_3d(mesh);
    let any_interior = waveport_bcs.iter().any(|w| w.interior);
    let face_to_cells = if any_interior { Some(build_face_to_cells_3d(mesh)) } else { None };
    let exterior = mesh.exterior_facets();

    let all_wp_labels: Vec<i32> = waveport_bcs.iter().flat_map(|w| w.labels.iter().copied()).collect();
    let all_ibc_labels: Vec<i32> = ibc_bcs.iter().flat_map(|b| b.labels.iter().copied()).collect();

    // Collect 3D edges belonging to explicit PEC facets, exterior default PEC walls, PMC walls, and IBC sheets
    let mut pec_edges_3d = BTreeSet::new();
    let mut pmc_edges_3d = BTreeSet::new();
    let mut ibc_edges_3d: Vec<BTreeSet<(u32, u32)>> = vec![BTreeSet::new(); ibc_bcs.len()];
    let mut seen_pec_tris = BTreeSet::new();

    for f in 0..mesh.n_facets() {
        let l = mesh.facet_labels[f];
        let fv = mesh.facet(f);
        let tri = sorted3(fv[0], fv[1], fv[2]);
        let is_explicit_pec = pec_labels.contains(&l);
        if is_explicit_pec {
            seen_pec_tris.insert(tri);
        }
        let is_ext_pec = exterior[f]
            && !pmc_labels.contains(&l)
            && !all_ibc_labels.contains(&l)
            && !all_wp_labels.contains(&l)
            && !rad_labels.contains(&l);
        let edges = [
            (fv[0].min(fv[1]), fv[0].max(fv[1])),
            (fv[1].min(fv[2]), fv[1].max(fv[2])),
            (fv[0].min(fv[2]), fv[0].max(fv[2])),
        ];
        if is_explicit_pec || is_ext_pec {
            for e in edges {
                pec_edges_3d.insert(e);
            }
        } else if pmc_labels.contains(&l) {
            for e in edges {
                pmc_edges_3d.insert(e);
            }
        }
        for (ibc_idx, ibc) in ibc_bcs.iter().enumerate() {
            if ibc.labels.contains(&l) {
                for e in edges {
                    ibc_edges_3d[ibc_idx].insert(e);
                }
            }
        }
    }

    let mut port_tris_all: Vec<Vec<[u32; 3]>> = Vec::with_capacity(waveport_bcs.len());
    let mut port_tri_sets: Vec<BTreeSet<[u32; 3]>> = Vec::with_capacity(waveport_bcs.len());
    for bc in waveport_bcs {
        resolve_waveport_direction(bc)?;
        let mut port_tris = Vec::new();
        let mut seen_port = BTreeSet::new();
        for f in 0..mesh.n_facets() {
            if !bc.labels.contains(&mesh.facet_labels[f]) {
                continue;
            }
            if !bc.interior && !exterior[f] {
                return Err(format!(
                    "waveport '{}' must sit on an exterior boundary face unless interior=true",
                    bc.name
                ));
            }
            let fv = mesh.facet(f);
            let key = sorted3(fv[0], fv[1], fv[2]);
            if seen_pec_tris.contains(&key) || !seen_port.insert(key) {
                continue;
            }
            port_tris.push(key);
        }
        if port_tris.is_empty() {
            return Err(format!("waveport '{}' has no active boundary triangles", bc.name));
        }
        port_tris_all.push(port_tris);
        port_tri_sets.push(seen_port);
    }
    check_waveport_face_overlaps(waveport_bcs, &port_tri_sets)?;

    let mut ports = Vec::with_capacity(waveport_bcs.len());
    let f_mid = 0.5 * (f_min + f_max);

    for (bc, port_tris) in waveport_bcs.iter().zip(port_tris_all) {
        let dir_opt = resolve_waveport_direction(bc)?;
        if bc.interior {
            let d_hat = dir_opt.expect("interior waveport requires direction");
            let ftc_all = face_to_cells.as_ref().expect("face_to_cells built");
            let curved_edge_set: BTreeSet<[u32; 2]> = if mesh.has_curved() {
                mesh.edge_node_list().into_iter().map(|(pr, _)| [pr[0].min(pr[1]), pr[0].max(pr[1])]).collect()
            } else {
                BTreeSet::new()
            };
            let mut verts_set = BTreeSet::new();
            let mut paired_cells: Vec<(usize, usize)> = Vec::with_capacity(port_tris.len());
            let mut plus_evals = Vec::with_capacity(port_tris.len());
            let mut aligned_geom = Vec::with_capacity(port_tris.len());
            let mut minus_sheath_set = BTreeSet::new();

            for &tri in &port_tris {
                if !curved_edge_set.is_empty()
                    && [(tri[0], tri[1]), (tri[1], tri[2]), (tri[0], tri[2])]
                        .iter()
                        .any(|&(a, b)| curved_edge_set.contains(&[a.min(b), a.max(b)]))
                {
                    return Err(format!("waveport '{}' does not support curved port facets", bc.name));
                }
                for v in tri {
                    verts_set.insert(v);
                }
                let adj =
                    ftc_all.get(&tri).ok_or_else(|| format!("waveport '{}' facet missing cell neighbors", bc.name))?;
                if adj.len() != 2 {
                    return Err(format!(
                        "interior waveport '{}' triangle {:?} has {} adjacent cells (expected 2; interior ports must lie strictly inside the domain mesh)",
                        bc.name, tri, adj.len()
                    ));
                }
                let (p0, p1, p2) = (pt3(mesh, tri[0]), pt3(mesh, tri[1]), pt3(mesh, tri[2]));
                let f_cen =
                    [(p0[0] + p1[0] + p2[0]) / 3.0, (p0[1] + p1[1] + p2[1]) / 3.0, (p0[2] + p1[2] + p2[2]) / 3.0];
                let opp_dot = |ci: usize| -> f64 {
                    let cv = mesh.cell(ci);
                    let (mut sum, mut cnt) = (0.0, 0usize);
                    for &v in cv {
                        if !tri.contains(&v) {
                            sum += dot3(sub3(pt3(mesh, v), f_cen), d_hat);
                            cnt += 1;
                        }
                    }
                    sum / (cnt.max(1) as f64)
                };
                let d0 = opp_dot(adj[0].0);
                let d1 = opp_dot(adj[1].0);
                let (c_minus, c_plus) = if d0 < 0.0 && d1 > 0.0 {
                    (adj[0].0, adj[1].0)
                } else if d1 < 0.0 && d0 > 0.0 {
                    (adj[1].0, adj[0].0)
                } else {
                    return Err(format!(
                        "interior waveport '{}' triangle {:?} has ambiguous +/- side vs direction {:?} (offsets {:.3e}, {:.3e})",
                        bc.name, tri, d_hat, d0, d1
                    ));
                };
                if mesh.cell_is_curved(c_plus) || mesh.cell_is_curved(c_minus) {
                    return Err(format!("waveport '{}' does not support curved adjacent cells", bc.name));
                }
                minus_sheath_set.insert(c_minus);
                paired_cells.push((c_minus, c_plus));
                let eval_p = eval_triangle_tangential_basis_for_cell(mesh, ned, &geo, c_plus, tri, true)?;
                let mut n_al = eval_p.1;
                if dot3(n_al, d_hat) < 0.0 {
                    n_al = [-n_al[0], -n_al[1], -n_al[2]];
                }
                aligned_geom.push((n_al, f_cen));
                plus_evals.push(eval_p);
            }
            check_waveport_coplanarity(&bc.name, d_hat, &aligned_geom)?;
            let (u_hat, v_hat) = right_handed_plane_axes(d_hat);
            let n_out = [-d_hat[0], -d_hat[1], -d_hat[2]];

            let verts_3d: Vec<u32> = verts_set.into_iter().collect();
            let origin_3d = pt3(mesh, verts_3d[0]);
            let mut points_2d = Vec::with_capacity(verts_3d.len() * 2);
            for &v3 in &verts_3d {
                let d = sub3(pt3(mesh, v3), origin_3d);
                points_2d.push(dot3(d, u_hat));
                points_2d.push(dot3(d, v_hat));
            }
            let v2d_of = |v3: u32| -> Result<u32, String> {
                verts_3d
                    .binary_search(&v3)
                    .map(|idx| idx as u32)
                    .map_err(|_| format!("waveport '{}' vertex {v3} missing from cross-section vertex list", bc.name))
            };

            let nc_2d = port_tris.len();
            let mut cells_2d = Vec::with_capacity(nc_2d * 3);
            let mut cell_labels_2d = Vec::with_capacity(nc_2d);
            let mut tri_cell_3d = Vec::with_capacity(nc_2d);
            let mut tri_swapped = Vec::with_capacity(nc_2d);
            let mut eps_2d_re = Vec::with_capacity(nc_2d);
            let mut mur_2d = Vec::with_capacity(nc_2d);
            let mut tri_weights = Vec::with_capacity(nc_2d);
            let mut edge_use_count: BTreeMap<(u32, u32), usize> = BTreeMap::new();

            for (c_idx, (&tri, (_, c_plus))) in port_tris.iter().zip(&paired_cells).enumerate() {
                let (i0, mut i1, mut i2) = (v2d_of(tri[0])?, v2d_of(tri[1])?, v2d_of(tri[2])?);
                let p0 = [points_2d[2 * i0 as usize], points_2d[2 * i0 as usize + 1]];
                let p1 = [points_2d[2 * i1 as usize], points_2d[2 * i1 as usize + 1]];
                let p2 = [points_2d[2 * i2 as usize], points_2d[2 * i2 as usize + 1]];
                let swapped = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0]) < 0.0;
                if swapped {
                    std::mem::swap(&mut i1, &mut i2);
                }
                tri_swapped.push(swapped);
                cells_2d.extend_from_slice(&[i0, i1, i2]);
                cell_labels_2d.push(c_idx as i32 + 1);
                tri_cell_3d.push(*c_plus);
                for (a, b) in [(i0, i1), (i1, i2), (i0, i2)] {
                    *edge_use_count.entry((a.min(b), a.max(b))).or_insert(0) += 1;
                }
                let er = cell_eps_3d.get_cell(&mesh.cell_labels, *c_plus);
                let project_eps =
                    |a: [f64; 3], b: [f64; 3]| -> f64 { dot3(a, [dot3(er[0], b), dot3(er[1], b), dot3(er[2], b)]) };
                eps_2d_re.push(EpsCell {
                    xx: project_eps(u_hat, u_hat),
                    xy: project_eps(u_hat, v_hat),
                    yy: project_eps(v_hat, v_hat),
                    zz: project_eps(d_hat, d_hat),
                });
                mur_2d.push(*cell_mur_3d.get_cell(&mesh.cell_labels, *c_plus));
                tri_weights.push(plus_evals[c_idx].3.clone());
            }

            let mut facets_2d = Vec::new();
            let mut facet_labels_2d = Vec::new();
            for (&(i_a, i_b), &count) in &edge_use_count {
                let (v_a, v_b) = (verts_3d[i_a as usize], verts_3d[i_b as usize]);
                let e3 = (v_a.min(v_b), v_a.max(v_b));
                let is_perim = count == 1;
                if pec_edges_3d.contains(&e3) || (is_perim && !pmc_edges_3d.contains(&e3)) {
                    facets_2d.extend_from_slice(&[i_a, i_b]);
                    facet_labels_2d.push(1);
                } else if is_perim && pmc_edges_3d.contains(&e3) {
                    facets_2d.extend_from_slice(&[i_a, i_b]);
                    facet_labels_2d.push(2);
                } else {
                    for (ibc_idx, set) in ibc_edges_3d.iter().enumerate() {
                        if set.contains(&e3) {
                            facets_2d.extend_from_slice(&[i_a, i_b]);
                            facet_labels_2d.push(3 + ibc_idx as i32);
                            break;
                        }
                    }
                }
            }
            let mesh_2d = SimplexMesh::new(2, points_2d, cells_2d, cell_labels_2d, facets_2d, facet_labels_2d);
            let mut ibc_2d = Vec::new();
            for (ibc_idx, ibc) in ibc_bcs.iter().enumerate() {
                let lbl = 3 + ibc_idx as i32;
                if mesh_2d.facet_labels.contains(&lbl) {
                    let mut b2 = ibc.clone();
                    b2.labels = vec![lbl];
                    ibc_2d.push(b2);
                }
            }
            let conductor_loops = conductor_components_2d(&mesh_2d).len();
            let quad2 = quad_rule(2, 4);
            let geo_2d = geometry(&mesh_2d);
            let omega_mid = (2.0 * PI * f_mid).max(1e-30);

            let (
                c_mode,
                min_mode_overlap,
                eigen_residuals,
                warnings,
                is_tem,
                z0_tem_ohm,
                tem_c_per_m,
                tem_l_per_m,
                eh_samples_all,
                mui_plus_q_all,
            ) = if bc.tem {
                let tem = solve_tem_port_mode_2d(&bc.name, &mesh_2d, &eps_2d_re, &mur_2d, order, bc.mode)?;
                let beta_mid_r = (omega_mid * tem.n_eff / C0).max(1e-30);
                let z_wave_mid = (omega_mid * MU0 / beta_mid_r).max(1e-12);
                let scale_1w = scale_tem_mode_1w(&tem, &mesh_2d, &mur_2d, &tri_weights, z_wave_mid);
                let mut dofs_buf = Vec::new();
                let mut eh_all = Vec::with_capacity(nc_2d);
                let mut mui_all = Vec::with_capacity(nc_2d);
                let mut norm_c = c(0.0, 0.0);
                for c_idx in 0..nc_2d {
                    let c3 = tri_cell_3d[c_idx];
                    let tri = port_tris[c_idx];
                    let (p0, p1, p2) = (pt3(mesh, tri[0]), pt3(mesh, tri[1]), pt3(mesh, tri[2]));
                    let m0 = *mu_inv_0_3d.get_cell(&mesh.cell_labels, c3);
                    let e0 = *eps_0_3d.get_cell(&mesh.cell_labels, c3);
                    let is_pml = pml_table.is_some_and(|p| p.is_pml(c3));
                    let mut eh_c = Vec::with_capacity(quad2.w.len());
                    let mut mui_c = Vec::with_capacity(quad2.w.len());
                    for (q, l) in quad2.lam.iter().enumerate() {
                        let l2 = if tri_swapped[c_idx] { [l[0], l[2], l[1]] } else { [l[0], l[1], l[2]] };
                        let e2 = tem.eval_e_2d(&mesh_2d, &geo_2d, c_idx, &l2, &mut dofs_buf);
                        let e3_r = [
                            (e2[0] * u_hat[0] + e2[1] * v_hat[0]) * scale_1w,
                            (e2[0] * u_hat[1] + e2[1] * v_hat[1]) * scale_1w,
                            (e2[0] * u_hat[2] + e2[1] * v_hat[2]) * scale_1w,
                        ];
                        let e3_c = real_vec_to_c3(e3_r);
                        let d_x_e = cross3_r_c(d_hat, e3_c);
                        let h3_c = [
                            d_x_e[0] / (z_wave_mid * mur_2d[c_idx]),
                            d_x_e[1] / (z_wave_mid * mur_2d[c_idx]),
                            d_x_e[2] / (z_wave_mid * mur_2d[c_idx]),
                        ];
                        let xq_3d = [
                            l[0] * p0[0] + l[1] * p1[0] + l[2] * p2[0],
                            l[0] * p0[1] + l[1] * p1[1] + l[2] * p2[1],
                            l[0] * p0[2] + l[1] * p1[2] + l[2] * p2[2],
                        ];
                        let (_, m3) =
                            if is_pml { pml_table.expect("pml set").eval_3d(c3, e0, m0, xq_3d) } else { (e0, m0) };
                        norm_c += dot3_c_r(cross3_c(e3_c, h3_c), d_hat) * tri_weights[c_idx][q];
                        eh_c.push((e3_c, h3_c, e3_c, h3_c));
                        mui_c.push(m3);
                    }
                    eh_all.push(eh_c);
                    mui_all.push(mui_c);
                }
                let cm = ComplexPortMode2d {
                    freq_mid_hz: f_mid,
                    neff_mid: c(tem.n_eff, 0.0),
                    beta_mid: c(beta_mid_r, 0.0),
                    z_wave_mid_ohm: z_wave_mid,
                    beta2_poly_c: [c(0.0, 0.0), c(tem.n_eff * tem.n_eff, 0.0), c(0.0, 0.0)],
                    right_et: Vec::new(),
                    right_phi: Vec::new(),
                    dual_et: Vec::new(),
                    dual_phi: Vec::new(),
                    biorth_norm: norm_c,
                    is_non_symmetric: false,
                    residual: tem.residual,
                };
                (
                    cm,
                    1.0,
                    vec![tem.residual],
                    Vec::new(),
                    true,
                    Some(tem.z0_ohm),
                    Some(tem.c_per_m),
                    Some(tem.l_per_m),
                    eh_all,
                    mui_all,
                )
            } else {
                let inp = PortComplexSolveInput {
                    bc,
                    mesh_2d: PortMesh2d::Simplex(&mesh_2d),
                    order,
                    origin_3d,
                    u_hat,
                    v_hat,
                    d_hat,
                    tri_cell_3d: &tri_cell_3d,
                    cell_labels_3d: &mesh.cell_labels,
                    eps_3d: eps_0_3d,
                    mu_inv_3d: mu_inv_0_3d,
                    pml_3d: pml_table,
                    ibc_2d: &ibc_2d,
                    f_min,
                    f_max,
                };
                let (cm, min_ov, eigen_res, warn_c) = solve_waveport_mode_complex_2d(&inp)?;
                let cd_2d = cell_data(&mesh_2d, order);
                let mut eh_all = Vec::with_capacity(nc_2d);
                let mut mui_all = Vec::with_capacity(nc_2d);
                for c_idx in 0..nc_2d {
                    let c3 = tri_cell_3d[c_idx];
                    let tri = port_tris[c_idx];
                    let (p0, p1, p2) = (pt3(mesh, tri[0]), pt3(mesh, tri[1]), pt3(mesh, tri[2]));
                    let m0 = *mu_inv_0_3d.get_cell(&mesh.cell_labels, c3);
                    let e0 = *eps_0_3d.get_cell(&mesh.cell_labels, c3);
                    let is_pml = pml_table.is_some_and(|p| p.is_pml(c3));
                    let mut eh_c = Vec::with_capacity(quad2.w.len());
                    let mut mui_c = Vec::with_capacity(quad2.w.len());
                    for l in quad2.lam.iter() {
                        let l2 = if tri_swapped[c_idx] { [l[0], l[2], l[1]] } else { [l[0], l[1], l[2]] };
                        let xq_3d = [
                            l[0] * p0[0] + l[1] * p1[0] + l[2] * p2[0],
                            l[0] * p0[1] + l[1] * p1[1] + l[2] * p2[1],
                            l[0] * p0[2] + l[1] * p1[2] + l[2] * p2[2],
                        ];
                        let (_, m3) =
                            if is_pml { pml_table.expect("pml set").eval_3d(c3, e0, m0, xq_3d) } else { (e0, m0) };
                        let (ep, hp) = eval_complex_port_mode_eh_in_tri(
                            &mesh_2d,
                            &geo_2d,
                            &cd_2d,
                            order,
                            u_hat,
                            v_hat,
                            d_hat,
                            origin_3d,
                            omega_mid,
                            cm.beta_mid,
                            &cm.right_et,
                            &cm.right_phi,
                            &m3,
                            false,
                            c_idx,
                            &l2,
                        );
                        let (ed, hd) = if cm.is_non_symmetric {
                            eval_complex_port_mode_eh_in_tri(
                                &mesh_2d,
                                &geo_2d,
                                &cd_2d,
                                order,
                                u_hat,
                                v_hat,
                                d_hat,
                                origin_3d,
                                omega_mid,
                                cm.beta_mid,
                                &cm.dual_et,
                                &cm.dual_phi,
                                &m3,
                                true,
                                c_idx,
                                &l2,
                            )
                        } else {
                            (ep, hp)
                        };
                        eh_c.push((ep, hp, ed, hd));
                        mui_c.push(m3);
                    }
                    eh_all.push(eh_c);
                    mui_all.push(mui_c);
                }
                (cm, min_ov, eigen_res, warn_c, false, None, None, None, eh_all, mui_all)
            };

            let bnd_dofs_all: Vec<Vec<usize>> = plus_evals.iter().map(|e| e.2.clone()).collect();
            let weights_all: Vec<Vec<f64>> = plus_evals.iter().map(|e| e.3.clone()).collect();
            let psi_q_all: Vec<Vec<Vec<[f64; 3]>>> = plus_evals.iter().map(|e| e.4.clone()).collect();
            let _ = &mui_plus_q_all;

            let (x_gamma_full, x_dual_gamma_full, f_js_full, r_e_full) = finalize_huygens_surface_integrals(
                d_hat,
                omega_mid,
                c_mode.biorth_norm,
                c_mode.is_non_symmetric,
                fixed_dofs,
                &bnd_dofs_all,
                &weights_all,
                &psi_q_all,
                &eh_samples_all,
            )?;

            // Assemble `-d` excitation sheath `(K_{V_-}, M_{V_-}) x_Gamma` and `+d` consistent
            // Galerkin boundary flux extraction `rk_pref * x_tilde_Gamma^T (K_{V_+}, M_{V_+})` across all
            // cells sharing any DOF on `\Gamma_p` (including edge/vertex-only neighbors on Tet meshes).
            let x_gamma_dense: HashMap<usize, C> = x_gamma_full.iter().copied().collect();
            let x_dual_dense: HashMap<usize, C> = x_dual_gamma_full.iter().copied().collect();
            let rk_pref = c(0.0, 1.0) / (c_mode.biorth_norm * (2.0 * MU0));
            let quad3 = quad_rule(3, 4);
            let cquad3 = quad_rule_collapsed(if mesh.has_qp() { 8 } else { crate::cavity::CURVED_QUAD_DEGREE });
            let nb3 = ned.nb();
            let mut f_k_map: BTreeMap<usize, C> = BTreeMap::new();
            let mut f_m_map: BTreeMap<usize, C> = BTreeMap::new();
            let mut r_k_map: BTreeMap<usize, C> = BTreeMap::new();
            let mut r_m_map: BTreeMap<usize, C> = BTreeMap::new();
            let mut w3 = Vec::new();
            let mut cu3 = Vec::new();
            let _ = &minus_sheath_set;
            for ci in 0..mesh.n_cells() {
                let cdofs = ned.cell_dofs(ci);
                if !cdofs
                    .iter()
                    .any(|d| x_gamma_dense.contains_key(&(*d as usize)) || x_dual_dense.contains_key(&(*d as usize)))
                {
                    continue;
                }
                let vs_chk = mesh.cell(ci);
                let mut cen = [0.0; 3];
                for &v in vs_chk {
                    let p = pt3(mesh, v);
                    cen[0] += 0.25 * p[0];
                    cen[1] += 0.25 * p[1];
                    cen[2] += 0.25 * p[2];
                }
                let side_dot = dot3(sub3(cen, origin_3d), d_hat);
                let is_minus = side_dot < 0.0;
                let mut x_loc = vec![c(0.0, 0.0); nb3];
                let mut any_nz = false;
                let src_dense = if is_minus { &x_gamma_dense } else { &x_dual_dense };
                for s in 0..nb3 {
                    if let Some(&val) = src_dense.get(&(cdofs[s] as usize)) {
                        x_loc[s] = val;
                        any_nz = true;
                    }
                }
                if !any_nz {
                    continue;
                }
                let gid = ned.key_pairs(mesh, ci);
                let mut gs = [[0.0; 3]; 4];
                for b in 0..4 {
                    for k in 0..3 {
                        gs[b][k] = geo.g[ci * 12 + b * 3 + k];
                    }
                }
                let is_pml = pml_table.is_some_and(|p| p.is_pml(ci));
                let e0 = *eps_0_3d.get_cell(&mesh.cell_labels, ci);
                let m0 = *mu_inv_0_3d.get_cell(&mesh.cell_labels, ci);
                let mut ke = vec![c(0.0, 0.0); nb3 * nb3];
                let mut me = vec![c(0.0, 0.0); nb3 * nb3];
                if is_pml {
                    let vs = mesh.cell(ci);
                    let pts = [pt3(mesh, vs[0]), pt3(mesh, vs[1]), pt3(mesh, vs[2]), pt3(mesh, vs[3])];
                    for q in 0..cquad3.w.len() {
                        let lam = [cquad3.lam[q][0], cquad3.lam[q][1], cquad3.lam[q][2], cquad3.lam[q][3]];
                        basis3_keyed(ned.order, &lam, &gs, &gid, &mut w3, &mut cu3);
                        let wq = cquad3.w[q] * geo.vol[ci];
                        let mut xq = [0.0; 3];
                        for b in 0..4 {
                            for k in 0..3 {
                                xq[k] += lam[b] * pts[b][k];
                            }
                        }
                        let (ep, mui) = pml_table.expect("pml set").eval_3d(ci, e0, m0, xq);
                        add_maxwell_point_c3(0, nb3, &mut ke, &w3, &cu3, wq, &ep, &mui);
                        add_maxwell_point_c3(1, nb3, &mut me, &w3, &cu3, wq, &ep, &mui);
                    }
                } else {
                    for q in 0..quad3.w.len() {
                        let lam = [quad3.lam[q][0], quad3.lam[q][1], quad3.lam[q][2], quad3.lam[q][3]];
                        basis3_keyed(ned.order, &lam, &gs, &gid, &mut w3, &mut cu3);
                        let wq = quad3.w[q] * geo.vol[ci];
                        add_maxwell_point_c3(0, nb3, &mut ke, &w3, &cu3, wq, &e0, &m0);
                        add_maxwell_point_c3(1, nb3, &mut me, &w3, &cu3, wq, &e0, &m0);
                    }
                }
                if is_minus {
                    for s in 0..nb3 {
                        let gs_dof = cdofs[s] as usize;
                        let mut acc_k = c(0.0, 0.0);
                        let mut acc_m = c(0.0, 0.0);
                        for t in 0..nb3 {
                            acc_k += ke[s * nb3 + t] * x_loc[t];
                            acc_m += me[s * nb3 + t] * x_loc[t];
                        }
                        if acc_k.norm_sqr() > 0.0 {
                            *f_k_map.entry(gs_dof).or_insert_with(|| c(0.0, 0.0)) += acc_k;
                        }
                        if acc_m.norm_sqr() > 0.0 {
                            *f_m_map.entry(gs_dof).or_insert_with(|| c(0.0, 0.0)) += acc_m;
                        }
                    }
                } else {
                    for t in 0..nb3 {
                        let gt_dof = cdofs[t] as usize;
                        let mut acc_k = c(0.0, 0.0);
                        let mut acc_m = c(0.0, 0.0);
                        for s in 0..nb3 {
                            acc_k += x_loc[s] * ke[s * nb3 + t];
                            acc_m += x_loc[s] * me[s * nb3 + t];
                        }
                        let vk = rk_pref * acc_k;
                        let vm = rk_pref * acc_m;
                        if vk.norm_sqr() > 0.0 {
                            *r_k_map.entry(gt_dof).or_insert_with(|| c(0.0, 0.0)) += vk;
                        }
                        if vm.norm_sqr() > 0.0 {
                            *r_m_map.entry(gt_dof).or_insert_with(|| c(0.0, 0.0)) += vm;
                        }
                    }
                }
            }

            let filter_nz = |m: BTreeMap<usize, C>| -> Vec<(usize, C)> {
                m.into_iter().filter(|(_, v)| v.norm_sqr() > 0.0).collect()
            };
            let max_eigen_residual = eigen_residuals.iter().copied().fold(0.0_f64, f64::max);
            let k0_mid = omega_mid / C0;
            let beta2_poly = [c_mode.beta2_poly_c[0].re, c_mode.beta2_poly_c[1].re, c_mode.beta2_poly_c[2].re];
            let n_eff_mid = c_mode.beta_mid.re / k0_mid.max(1e-30);
            let z_wave_mid_ohm = c_mode.z_wave_mid_ohm;

            ports.push(AssembledWavePort {
                bc: bc.clone(),
                n_out,
                u_hat,
                v_hat,
                triangles: port_tris,
                b_full: Vec::new(),
                b_red: Vec::new(),
                w_full: RCsr::zeros(n, n),
                w_red: RCsr::zeros(0, 0),
                beta2_poly,
                min_mode_overlap,
                max_eigen_residual,
                eigen_residuals,
                warnings,
                is_tem,
                z0_tem_ohm,
                tem_c_per_m,
                tem_l_per_m,
                conductor_loops,
                n_eff_mid,
                z_wave_mid_ohm,
                interior_huygens: Some(InteriorHuygensPort {
                    d_hat,
                    freq_mid_hz: f_mid,
                    beta_mid: c_mode.beta_mid,
                    beta2_poly_c: c_mode.beta2_poly_c,
                    f_k_full: filter_nz(f_k_map),
                    f_c_full: Vec::new(),
                    f_m_full: filter_nz(f_m_map),
                    f_js_full,
                    r_e_full,
                    r_k_full: filter_nz(r_k_map),
                    r_m_full: filter_nz(r_m_map),
                }),
                b_complex_full: None,
                b_complex_red: None,
                beta2_poly_c: None,
            });
            continue;
        }

        let mut verts_set = BTreeSet::new();
        // Evaluate 3D tangential basis and outward normals on every triangle of the waveport
        let curved_edge_set: BTreeSet<[u32; 2]> = if mesh.has_curved() {
            mesh.edge_node_list().into_iter().map(|(pr, _)| [pr[0].min(pr[1]), pr[0].max(pr[1])]).collect()
        } else {
            BTreeSet::new()
        };
        let mut tri_evals = Vec::with_capacity(port_tris.len());
        let mut n_acc = [0.0; 3];
        for &tri in &port_tris {
            if !curved_edge_set.is_empty()
                && [(tri[0], tri[1]), (tri[1], tri[2]), (tri[0], tri[2])]
                    .iter()
                    .any(|&(a, b)| curved_edge_set.contains(&[a.min(b), a.max(b)]))
            {
                return Err(format!("waveport '{}' does not support curved port facets", bc.name));
            }
            for v in tri {
                verts_set.insert(v);
            }
            let eval = eval_triangle_tangential_basis_ordered(mesh, ned, &geo, &face_to_cell, tri)?;
            if mesh.cell_is_curved(eval.0) {
                return Err(format!("waveport '{}' does not support curved adjacent cells", bc.name));
            }
            let area = eval.1;
            let n_tri = eval.2;
            n_acc[0] += area * n_tri[0];
            n_acc[1] += area * n_tri[1];
            n_acc[2] += area * n_tri[2];
            tri_evals.push(eval);
        }
        let nl = norm3(n_acc);
        if nl <= 0.0 {
            return Err(format!("waveport '{}' triangles have zero normal", bc.name));
        }
        let n_out = [n_acc[0] / nl, n_acc[1] / nl, n_acc[2] / nl];
        let facet_geom: Vec<([f64; 3], [f64; 3])> = port_tris
            .iter()
            .zip(&tri_evals)
            .map(|(&tri, eval)| {
                let p0 = pt3(mesh, tri[0]);
                let p1 = pt3(mesh, tri[1]);
                let p2 = pt3(mesh, tri[2]);
                let centroid =
                    [(p0[0] + p1[0] + p2[0]) / 3.0, (p0[1] + p1[1] + p2[1]) / 3.0, (p0[2] + p1[2] + p2[2]) / 3.0];
                (eval.2, centroid)
            })
            .collect();
        check_waveport_coplanarity(&bc.name, n_out, &facet_geom)?;

        let (u_hat, v_hat) = canonical_plane_axes(n_out);

        // Build 2D SimplexMesh of the waveport cross-section
        let verts_3d: Vec<u32> = verts_set.into_iter().collect();
        let mut points_2d = Vec::with_capacity(verts_3d.len() * 2);
        for &v3 in &verts_3d {
            let p = pt3(mesh, v3);
            points_2d.push(dot3(p, u_hat));
            points_2d.push(dot3(p, v_hat));
        }
        let v2d_of = |v3: u32| -> Result<u32, String> {
            verts_3d
                .binary_search(&v3)
                .map(|idx| idx as u32)
                .map_err(|_| format!("waveport '{}' vertex {v3} missing from cross-section vertex list", bc.name))
        };

        let nc_2d = port_tris.len();
        let mut cells_2d = Vec::with_capacity(nc_2d * 3);
        let mut cell_labels_2d = Vec::with_capacity(nc_2d);
        let mut eps_2d = Vec::with_capacity(nc_2d);
        let mut mur_2d = Vec::with_capacity(nc_2d);
        let mut tri_weights = Vec::with_capacity(nc_2d);
        let mut edge_use_count: BTreeMap<(u32, u32), usize> = BTreeMap::new();

        for (c_idx, (&tri, eval)) in port_tris.iter().zip(&tri_evals).enumerate() {
            let (i0, i1, i2) = (v2d_of(tri[0])?, v2d_of(tri[1])?, v2d_of(tri[2])?);
            cells_2d.extend_from_slice(&[i0, i1, i2]);
            cell_labels_2d.push(c_idx as i32 + 1);
            for (a, b) in [(i0, i1), (i1, i2), (i0, i2)] {
                *edge_use_count.entry((a.min(b), a.max(b))).or_insert(0) += 1;
            }

            let ci = eval.0;
            let t3 = cell_eps_3d.get_cell(&mesh.cell_labels, ci);
            // Project 3D permittivity tensor onto (u_hat, v_hat, n_out)
            let project_eps = |a: [f64; 3], b: [f64; 3]| -> f64 {
                let mut s = 0.0;
                for r in 0..3 {
                    for cc in 0..3 {
                        s += a[r] * t3[r][cc] * b[cc];
                    }
                }
                s
            };
            eps_2d.push(EpsCell {
                xx: project_eps(u_hat, u_hat),
                xy: project_eps(u_hat, v_hat),
                yy: project_eps(v_hat, v_hat),
                zz: project_eps(n_out, n_out),
            });
            mur_2d.push(*cell_mur_3d.get_cell(&mesh.cell_labels, ci));
            tri_weights.push(eval.4.clone());
        }

        // Build 1D facets of the 2D waveport mesh:
        // label 1 = PEC, label 2 = PMC, label (3 + ibc_idx) = surface_impedance
        let mut facets_2d = Vec::new();
        let mut facet_labels_2d = Vec::new();
        for (&(i_a, i_b), &count) in &edge_use_count {
            let (v_a, v_b) = (verts_3d[i_a as usize], verts_3d[i_b as usize]);
            let e3 = (v_a.min(v_b), v_a.max(v_b));
            let is_perim = count == 1;
            if pec_edges_3d.contains(&e3) || (is_perim && !pmc_edges_3d.contains(&e3)) {
                facets_2d.extend_from_slice(&[i_a, i_b]);
                facet_labels_2d.push(1);
            } else if is_perim && pmc_edges_3d.contains(&e3) {
                facets_2d.extend_from_slice(&[i_a, i_b]);
                facet_labels_2d.push(2);
            } else {
                for (ibc_idx, set) in ibc_edges_3d.iter().enumerate() {
                    if set.contains(&e3) {
                        facets_2d.extend_from_slice(&[i_a, i_b]);
                        facet_labels_2d.push(3 + ibc_idx as i32);
                        break;
                    }
                }
            }
        }

        let mesh_2d = SimplexMesh::new(2, points_2d, cells_2d, cell_labels_2d, facets_2d, facet_labels_2d);
        let mut ibc_2d = Vec::new();
        for (ibc_idx, ibc) in ibc_bcs.iter().enumerate() {
            let lbl = 3 + ibc_idx as i32;
            if mesh_2d.facet_labels.contains(&lbl) {
                let mut b2 = ibc.clone();
                b2.labels = vec![lbl];
                ibc_2d.push(b2);
            }
        }

        enum TetExteriorPortField {
            RealH(Vec<Vec<[f64; 3]>>),
            ComplexB { b_full: Vec<C>, beta2_poly_c: [C; 3] },
        }

        let conductor_loops = conductor_components_2d(&mesh_2d).len();
        let mut warnings = Vec::new();
        let (
            ref_port_field,
            beta2_poly,
            min_mode_overlap,
            max_eigen_residual,
            eigen_residuals,
            is_tem,
            z0_tem_ohm,
            tem_c_per_m,
            tem_l_per_m,
            n_eff_mid,
            z_wave_mid_ohm,
        ) = if bc.tem {
            let tem = solve_tem_port_mode_2d(&bc.name, &mesh_2d, &eps_2d, &mur_2d, order, bc.mode)?;
            let geo_2d = geometry(&mesh_2d);
            let quad2 = quad_rule(2, 4);
            let mut dofs_buf = Vec::new();
            let mut e_field = Vec::with_capacity(nc_2d);
            let mut h_field = Vec::with_capacity(nc_2d);
            let mut norm2_acc = 0.0;
            for c_idx in 0..nc_2d {
                let imu = 1.0 / mur_2d[c_idx];
                let mut cell_eq = Vec::with_capacity(quad2.w.len());
                let mut cell_hq = Vec::with_capacity(quad2.w.len());
                for (q, l2) in quad2.lam.iter().enumerate() {
                    let e2 = tem.eval_e_2d(&mesh_2d, &geo_2d, c_idx, l2, &mut dofs_buf);
                    let g2 = tem.eval_g_2d(&mesh_2d, &geo_2d, c_idx, l2, &mut dofs_buf);
                    let e3 = [
                        e2[0] * u_hat[0] + e2[1] * v_hat[0],
                        e2[0] * u_hat[1] + e2[1] * v_hat[1],
                        e2[0] * u_hat[2] + e2[1] * v_hat[2],
                    ];
                    let h3 = [
                        g2[0] * u_hat[0] + g2[1] * v_hat[0],
                        g2[0] * u_hat[1] + g2[1] * v_hat[1],
                        g2[0] * u_hat[2] + g2[1] * v_hat[2],
                    ];
                    norm2_acc += tri_weights[c_idx][q] * imu * dot3(e3, h3);
                    cell_eq.push(e3);
                    cell_hq.push(h3);
                }
                e_field.push(cell_eq);
                h_field.push(cell_hq);
            }
            let h_sign = if norm2_acc < 0.0 { -1.0 } else { 1.0 };
            let inv_norm = 1.0 / norm2_acc.abs().max(1e-300).sqrt();
            for chq in &mut h_field {
                for v in chq {
                    v[0] *= h_sign * inv_norm;
                    v[1] *= h_sign * inv_norm;
                    v[2] *= h_sign * inv_norm;
                }
            }
            let _ = e_field;
            let omega_mid = (2.0 * PI * f_mid).max(1e-30);
            let beta_mid = (omega_mid * tem.n_eff / C0).max(1e-30);
            let z_wave_mid = (omega_mid * MU0 / beta_mid).max(1e-12);
            (
                TetExteriorPortField::RealH(h_field),
                [0.0, tem.n_eff * tem.n_eff, 0.0],
                1.0,
                tem.residual,
                vec![tem.residual],
                true,
                Some(tem.z0_ohm),
                Some(tem.c_per_m),
                Some(tem.l_per_m),
                tem.n_eff,
                z_wave_mid,
            )
        } else {
            let pml_on_port = pml_table.is_some_and(|p| tri_evals.iter().any(|ev| p.is_pml(ev.0)));
            let is_complex_or_coupled = tri_evals.iter().any(|ev| {
                let c3 = ev.0;
                let e0 = eps_0_3d.get_cell(&mesh.cell_labels, c3);
                let m0 = mu_inv_0_3d.get_cell(&mesh.cell_labels, c3);
                (0..3).any(|i| (0..3).any(|j| e0[i][j].im.abs() > 1e-12 || m0[i][j].im.abs() > 1e-12))
                    || e0[0][2].norm_sqr() + e0[1][2].norm_sqr() + e0[2][0].norm_sqr() + e0[2][1].norm_sqr() > 1e-18
                    || is_c3_non_symmetric(e0)
                    || is_c3_non_symmetric(m0)
            });
            if pml_on_port || is_complex_or_coupled {
                let d_inward = [-n_out[0], -n_out[1], -n_out[2]];
                let (uh_rh, vh_rh) = right_handed_plane_axes(d_inward);
                let orig_3d = pt3(mesh, verts_3d[0]);
                let mut pts2_rh = Vec::with_capacity(verts_3d.len() * 2);
                for &v3 in &verts_3d {
                    let d = sub3(pt3(mesh, v3), orig_3d);
                    pts2_rh.push(dot3(d, uh_rh));
                    pts2_rh.push(dot3(d, vh_rh));
                }
                let mut cells2_rh = Vec::with_capacity(nc_2d * 3);
                let mut tri_cell_3d_rh = Vec::with_capacity(nc_2d);
                let mut tri_swapped_rh = Vec::with_capacity(nc_2d);
                let mut ec_rh: BTreeMap<(u32, u32), usize> = BTreeMap::new();
                for (&tri, eval) in port_tris.iter().zip(&tri_evals) {
                    let (i0, mut i1, mut i2) = (v2d_of(tri[0])?, v2d_of(tri[1])?, v2d_of(tri[2])?);
                    let p0 = [pts2_rh[2 * i0 as usize], pts2_rh[2 * i0 as usize + 1]];
                    let p1 = [pts2_rh[2 * i1 as usize], pts2_rh[2 * i1 as usize + 1]];
                    let p2 = [pts2_rh[2 * i2 as usize], pts2_rh[2 * i2 as usize + 1]];
                    let sw = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0]) < 0.0;
                    if sw {
                        std::mem::swap(&mut i1, &mut i2);
                    }
                    tri_swapped_rh.push(sw);
                    cells2_rh.extend_from_slice(&[i0, i1, i2]);
                    tri_cell_3d_rh.push(eval.0);
                    for (a, b) in [(i0, i1), (i1, i2), (i0, i2)] {
                        *ec_rh.entry((a.min(b), a.max(b))).or_insert(0) += 1;
                    }
                }
                let mut f2_rh = Vec::new();
                let mut fl2_rh = Vec::new();
                for (&(ia, ib), &cnt) in &ec_rh {
                    let (va, vb) = (verts_3d[ia as usize], verts_3d[ib as usize]);
                    let e3 = (va.min(vb), va.max(vb));
                    if pec_edges_3d.contains(&e3) || (cnt == 1 && !pmc_edges_3d.contains(&e3)) {
                        f2_rh.extend_from_slice(&[ia, ib]);
                        fl2_rh.push(1);
                    } else if cnt == 1 && pmc_edges_3d.contains(&e3) {
                        f2_rh.extend_from_slice(&[ia, ib]);
                        fl2_rh.push(2);
                    } else {
                        for (ibc_idx, set) in ibc_edges_3d.iter().enumerate() {
                            if set.contains(&e3) {
                                f2_rh.extend_from_slice(&[ia, ib]);
                                fl2_rh.push(3 + ibc_idx as i32);
                                break;
                            }
                        }
                    }
                }
                let m2_rh = SimplexMesh::new(2, pts2_rh, cells2_rh, (1..=nc_2d as i32).collect(), f2_rh, fl2_rh);
                let mut ibc2_rh = Vec::new();
                for (ibc_idx, ibc) in ibc_bcs.iter().enumerate() {
                    let lbl = 3 + ibc_idx as i32;
                    if m2_rh.facet_labels.contains(&lbl) {
                        let mut b2 = ibc.clone();
                        b2.labels = vec![lbl];
                        ibc2_rh.push(b2);
                    }
                }
                let inp = PortComplexSolveInput {
                    bc,
                    mesh_2d: PortMesh2d::Simplex(&m2_rh),
                    order,
                    origin_3d: orig_3d,
                    u_hat: uh_rh,
                    v_hat: vh_rh,
                    d_hat: d_inward,
                    tri_cell_3d: &tri_cell_3d_rh,
                    cell_labels_3d: &mesh.cell_labels,
                    eps_3d: eps_0_3d,
                    mu_inv_3d: mu_inv_0_3d,
                    pml_3d: pml_table,
                    ibc_2d: &ibc2_rh,
                    f_min,
                    f_max,
                };
                let (cm, min_ov, eigen_res, warn_c) = solve_waveport_mode_complex_2d(&inp)?;
                warnings.extend(warn_c);
                let g2_rh = geometry(&m2_rh);
                let cd2_rh = cell_data(&m2_rh, order);
                let quad2 = quad_rule(2, 4);
                let omega_mid = (2.0 * PI * f_mid).max(1e-30);
                let k0_mid = omega_mid / C0;
                let mut eh_samples_all = Vec::with_capacity(nc_2d);
                let mut bnd_dofs_all = Vec::with_capacity(nc_2d);
                let mut weights_all = Vec::with_capacity(nc_2d);
                let mut psi_q_all = Vec::with_capacity(nc_2d);
                for (c_idx, (&tri, eval)) in port_tris.iter().zip(&tri_evals).enumerate() {
                    let c3 = eval.0;
                    let (p0, p1, p2) = (pt3(mesh, tri[0]), pt3(mesh, tri[1]), pt3(mesh, tri[2]));
                    let m0 = *mu_inv_0_3d.get_cell(&mesh.cell_labels, c3);
                    let e0 = *eps_0_3d.get_cell(&mesh.cell_labels, c3);
                    let is_pml = pml_table.is_some_and(|p| p.is_pml(c3));
                    let mut samples_c = Vec::with_capacity(quad2.lam.len());
                    for l in &quad2.lam {
                        let l2 = if tri_swapped_rh[c_idx] { [l[0], l[2], l[1]] } else { [l[0], l[1], l[2]] };
                        let xq_3d = [
                            l[0] * p0[0] + l[1] * p1[0] + l[2] * p2[0],
                            l[0] * p0[1] + l[1] * p1[1] + l[2] * p2[1],
                            l[0] * p0[2] + l[1] * p1[2] + l[2] * p2[2],
                        ];
                        let (_, m3) =
                            if is_pml { pml_table.expect("pml set").eval_3d(c3, e0, m0, xq_3d) } else { (e0, m0) };
                        let (ep, hp) = eval_complex_port_mode_eh_in_tri(
                            &m2_rh,
                            &g2_rh,
                            &cd2_rh,
                            order,
                            uh_rh,
                            vh_rh,
                            d_inward,
                            orig_3d,
                            omega_mid,
                            cm.beta_mid,
                            &cm.right_et,
                            &cm.right_phi,
                            &m3,
                            false,
                            c_idx,
                            &l2,
                        );
                        samples_c.push((ep, hp, xq_3d));
                    }
                    eh_samples_all.push(samples_c);
                    bnd_dofs_all.push(eval.3.clone());
                    weights_all.push(eval.4.clone());
                    psi_q_all.push(eval.5.clone());
                }
                let b_complex_full = assemble_complex_exterior_b_from_eh_samples(
                    n,
                    u_hat,
                    v_hat,
                    d_inward,
                    omega_mid,
                    cm.beta_mid,
                    &bnd_dofs_all,
                    &weights_all,
                    &psi_q_all,
                    &eh_samples_all,
                );
                let max_res = eigen_res.iter().copied().fold(0.0_f64, f64::max);
                let b2p = [cm.beta2_poly_c[0].re, cm.beta2_poly_c[1].re, cm.beta2_poly_c[2].re];
                (
                    TetExteriorPortField::ComplexB { b_full: b_complex_full, beta2_poly_c: cm.beta2_poly_c },
                    b2p,
                    min_ov,
                    max_res,
                    eigen_res,
                    false,
                    None,
                    None,
                    None,
                    cm.beta_mid.re / k0_mid.max(1e-30),
                    cm.z_wave_mid_ohm,
                )
            } else {
                let n_max = eps_2d
                    .iter()
                    .zip(&mur_2d)
                    .map(|(e, &m)| ((e.xx.max(e.yy)) * m).max(1.0).sqrt())
                    .fold(1.0_f64, f64::max);
                let (n_search, k_ask) = if let Some(ng) = bc.n_eff_guess {
                    (ng, (bc.mode + 6).max(8))
                } else {
                    (1.02 * n_max, (bc.mode + 3).max(4))
                };

                let solve_2d_at =
                    |freq: f64| -> Result<Vec<(f64, Vec<Vec<[f64; 3]>>, Vec<Vec<[f64; 3]>>, f64)>, String> {
                        let asm2 =
                            assemble_modes_with_bcs(&mesh_2d, freq, &eps_2d, &mur_2d, order, &[1], &ibc_2d, &[2])?;
                        let k_actual = k_ask.min(asm2.free.len().saturating_sub(2)).max(1);
                        let modes = solve_mode_pairs(&asm2, n_search, false, k_actual)?;
                        if modes.neff.is_empty() {
                            return Err(format!(
                                "waveport '{}': no 2D guided modes converged at {:.4} GHz",
                                bc.name,
                                freq / 1e9
                            ));
                        }
                        let k0 = 2.0 * PI * freq / C0;
                        let mut candidates = Vec::with_capacity(modes.neff.len());
                        for (m_i, &(n_re, n_im)) in modes.neff.iter().enumerate() {
                            let beta2 = if n_re > 0.0 { (n_re * k0).powi(2) } else { -(n_im * k0).powi(2) };
                            let (e_field, h_field, score) = evaluate_and_normalize_2d_mode(
                                &mesh_2d,
                                order,
                                &modes.et[m_i],
                                &modes.phi[m_i],
                                u_hat,
                                v_hat,
                                &mur_2d,
                                &tri_weights,
                            );
                            let res = modes.residuals.get(m_i).copied().unwrap_or(0.0);
                            candidates.push((beta2, score, e_field, h_field, res));
                        }
                        if let Some(ng) = bc.n_eff_guess {
                            // Sort propagating modes (beta^2 > 0) by |n_eff - n_eff_guess| ascending, breaking ties by orientation score
                            candidates.sort_by(|a, b| match (a.0 > 0.0, b.0 > 0.0) {
                                (true, false) => std::cmp::Ordering::Less,
                                (false, true) => std::cmp::Ordering::Greater,
                                (true, true) => {
                                    let da = (a.0.sqrt() / k0 - ng).abs();
                                    let db = (b.0.sqrt() / k0 - ng).abs();
                                    if (da - db).abs() > 1e-6 * ng.max(1.0) {
                                        da.total_cmp(&db)
                                    } else {
                                        b.1.total_cmp(&a.1)
                                    }
                                }
                                (false, false) => b.0.total_cmp(&a.0),
                            });
                        } else {
                            // Sort by descending beta^2 (fundamental guided mode first), breaking ties deterministically by orientation score
                            candidates.sort_by(|a, b| {
                                let scale = a.0.abs().max(b.0.abs()).max(1.0);
                                if (a.0 - b.0).abs() > 1e-5 * scale {
                                    b.0.total_cmp(&a.0)
                                } else {
                                    b.1.total_cmp(&a.1)
                                }
                            });
                        }
                        Ok(candidates.into_iter().map(|(b2, _, ef, hf, r)| (b2, ef, hf, r)).collect())
                    };

                let mid_modes = solve_2d_at(f_mid)?;
                if bc.mode > mid_modes.len() {
                    return Err(format!(
                        "waveport '{}' requested mode {}, but only {} modes were found",
                        bc.name,
                        bc.mode,
                        mid_modes.len()
                    ));
                }
                let (beta2_mid, _, ref_h_field, mid_res) = mid_modes[bc.mode - 1].clone();
                if beta2_mid <= 0.0 {
                    return Err(format!(
                        "waveport '{}' mode {} is evanescent (below cutoff) at midband {:.4} GHz",
                        bc.name,
                        bc.mode,
                        f_mid / 1e9
                    ));
                }

                // Evaluate dispersion at f_min and f_max using biorthogonal <e_cand, h_ref> overlap against ref_h_field
                let track_beta2_at = |freq: f64| -> Result<(f64, f64, f64), String> {
                    let cands = solve_2d_at(freq)?;
                    let mut best_ov = -1.0_f64;
                    let mut best_b2 = beta2_mid;
                    let mut best_res = mid_res;
                    for (b2, ef, _, r) in cands {
                        let ov = mode_overlap(&ef, &ref_h_field, &mur_2d, &tri_weights).abs();
                        if ov > best_ov {
                            best_ov = ov;
                            best_b2 = b2;
                            best_res = r;
                        }
                    }
                    Ok((best_b2, best_ov.max(0.0), best_res))
                };

                let mut min_mode_overlap = 1.0_f64;
                let mut eigen_residuals = vec![mid_res];
                let beta2_poly = if (f_max - f_min).abs() <= 1e-9 * f_mid {
                    let s_mid = (2.0 * PI * f_mid / C0).powi(2);
                    [0.0, beta2_mid / s_mid.max(1e-300), 0.0]
                } else {
                    let (b2_min, ov_min, res_min) = track_beta2_at(f_min)?;
                    let (b2_max, ov_max, res_max) = track_beta2_at(f_max)?;
                    min_mode_overlap = ov_min.min(ov_max);
                    eigen_residuals.push(res_min);
                    eigen_residuals.push(res_max);
                    let s0 = (2.0 * PI * f_min / C0).powi(2);
                    let s1 = (2.0 * PI * f_mid / C0).powi(2);
                    let s2 = (2.0 * PI * f_max / C0).powi(2);
                    // 3-point Lagrange quadratic fit of beta^2(s) through (s0, b2_min), (s1, beta2_mid), (s2, b2_max)
                    let l0_denom = (s0 - s1) * (s0 - s2);
                    let l1_denom = (s1 - s0) * (s1 - s2);
                    let l2_denom = (s2 - s0) * (s2 - s1);
                    let w0 = b2_min / l0_denom;
                    let w1 = beta2_mid / l1_denom;
                    let w2 = b2_max / l2_denom;
                    let c2 = w0 + w1 + w2;
                    let c1 = -(w0 * (s1 + s2) + w1 * (s0 + s2) + w2 * (s0 + s1));
                    let c0 = w0 * s1 * s2 + w1 * s0 * s2 + w2 * s0 * s1;
                    [c0, c1, c2]
                };
                let max_eigen_residual = eigen_residuals.iter().copied().fold(0.0_f64, f64::max);
                if min_mode_overlap < 0.80 {
                    warnings.push(nyx_physics::DiagnosticWarning {
                        code: "waveport_mode_overlap_low".into(),
                        severity: nyx_physics::DiagnosticSeverity::Error,
                        message: format!(
                            "waveport '{}' mode {} modal overlap dropped to {:.3} (< 0.80) across sweep endpoints",
                            bc.name, bc.mode, min_mode_overlap
                        ),
                    });
                } else if min_mode_overlap < 0.90 {
                    warnings.push(nyx_physics::DiagnosticWarning {
                        code: "waveport_mode_overlap_low".into(),
                        severity: nyx_physics::DiagnosticSeverity::Warning,
                        message: format!(
                            "waveport '{}' mode {} modal overlap dropped to {:.3} (< 0.90) across sweep endpoints",
                            bc.name, bc.mode, min_mode_overlap
                        ),
                    });
                }
                let omega_mid = (2.0 * PI * f_mid).max(1e-30);
                let k0_mid = (omega_mid / C0).max(1e-30);
                let beta_mid = beta2_mid.sqrt();
                let n_eff_mid = beta_mid / k0_mid;
                let z_wave_mid = (omega_mid * MU0 / beta_mid).max(1e-12);
                if conductor_loops >= 2 && bc.z0_ohm.filter(|&z| z.is_finite() && z > 0.0).is_none() {
                    warnings.push(nyx_physics::DiagnosticWarning {
                        code: "waveport_tem_available".into(),
                        severity: nyx_physics::DiagnosticSeverity::Info,
                        message: format!(
                            "waveport '{}' cross-section has {conductor_loops} disjoint conductor components and \
                         defaults z0_ohm to modal wave impedance {z_wave_mid:.2} Ohm (set tem=true to use the \
                         2D Laplace TEM solver and compute Z_0 = sqrt(L'/C'))",
                            bc.name
                        ),
                    });
                }
                (
                    TetExteriorPortField::RealH(ref_h_field),
                    beta2_poly,
                    min_mode_overlap,
                    max_eigen_residual,
                    eigen_residuals,
                    false,
                    None,
                    None,
                    None,
                    n_eff_mid,
                    z_wave_mid,
                )
            }
        };

        // Assemble the exact biorthogonal modal functional `b_p = int_{Gamma_p} mu_r^-1 psi_|| . h_p dS`.
        // The driven solver borders the modal DtN term `+i beta_p h_p h_p^T` via 1 scalar DOF per port,
        // preserving exact lossless unitarity and avoiding dense O(N_port^2) fill-in.
        let (b_full, b_complex_full, beta2_poly_c) = match ref_port_field {
            TetExteriorPortField::RealH(ref_h_field) => {
                let mut b_full = vec![0.0; n];
                for (c_idx, eval) in tri_evals.iter().enumerate() {
                    let bnd_dofs = &eval.3;
                    let weights = &eval.4;
                    let psi_q = &eval.5;
                    let imu = 1.0 / mur_2d[c_idx];
                    let nb = bnd_dofs.len();
                    for (q, &wq) in weights.iter().enumerate() {
                        let pq = &psi_q[q];
                        let hq = ref_h_field[c_idx][q];
                        let w_imu = wq * imu;
                        for a in 0..nb {
                            b_full[bnd_dofs[a]] += w_imu * dot3(pq[a], hq);
                        }
                    }
                }
                (b_full, None, None)
            }
            TetExteriorPortField::ComplexB { b_full: b_c, beta2_poly_c } => (Vec::new(), Some(b_c), Some(beta2_poly_c)),
        };

        ports.push(AssembledWavePort {
            bc: bc.clone(),
            n_out,
            u_hat,
            v_hat,
            triangles: port_tris,
            b_full,
            b_red: Vec::new(),
            w_full: RCsr::zeros(n, n),
            w_red: RCsr::zeros(0, 0),
            beta2_poly,
            min_mode_overlap,
            max_eigen_residual,
            eigen_residuals,
            warnings,
            is_tem,
            z0_tem_ohm,
            tem_c_per_m,
            tem_l_per_m,
            conductor_loops,
            n_eff_mid,
            z_wave_mid_ohm,
            interior_huygens: None,
            b_complex_full,
            b_complex_red: None,
            beta2_poly_c,
        });
    }

    Ok(ports)
}
