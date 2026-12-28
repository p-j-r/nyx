// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Driven frequency-domain multi-port solver (`Study::Driven`) with lumped sheet ports (`lumped_port`),
//! 2D boundary-mode waveguide ports (`waveport`), kinetic-inductance surface impedance (`surface_impedance`),
//! linear Josephson junctions (`lumped_jj`), and greedy Hermite Tangential Galerkin projection-based
//! reduced-order modeling (PROM).
//!
//! At each frequency $\omega = 2\pi f$ ($k_0 = \omega / c_0$), the port-terminated 3D curl-curl system is:
//! $$\tilde{\mathbf{A}}(\omega)\,\mathbf{X}(\omega) = \text{RHS}(\omega),$$
//! $$\tilde{\mathbf{A}}(\omega) = \mathbf{K}_{\text{tot}} + i k_0\big(\mathbf{C}_{\text{IBC}} + \mu_0 c_0 \mathbf{B}\mathbf{Z}_0^{-1}\mathbf{B}^T\big) + \sum_{p\in\text{wave}} i\beta_p(\omega)\mathbf{W}_p - k_0^2\mathbf{M}_{\text{tot}},$$
//! where column $q \in \{0..P-1\}$ of $\text{RHS}(\omega)$ corresponds to a unit $1\,\text{W}^{1/2}$ incident
//! power wave on port $q$: $\text{RHS}_q(\omega) = 2 i \omega \mu_0 Z_{0,q}(\omega)^{-1/2} \mathbf{b}_q$.
//!
//! When `prom_tol = Some(tol)`, each greedy anchor frequency $\omega_a$ factorizes $\tilde{\mathbf{A}}(\omega_a)$
//! **once** via `DirectSolver::new(&a_anchor, false)` and solves for both the field $\mathbf{X}(\omega_a)$ and its
//! frequency derivative $\mathbf{X}'(\omega_a)$ (plus 2nd derivative $\mathbf{X}''(\omega_a)$) on the same LU
//! factorization, accumulating an orthonormal real projection basis $\mathbf{Q} \in \mathbb{R}^{n_{\text{red}}\times r}$
//! and an isometric QR image-space basis $\mathbf{U} \in \mathbb{R}^{n_{\text{red}}\times s}$ for microsecond
//! full-space residual certification across all sweep frequencies.

use crate::cavity::{
    assemble_maxwell_with_pml_ref, assemble_maxwell_with_pml_split_ref, basis3_keyed, gradient_full,
    safe_curved_jacobian, Ned3,
};
use crate::excitation::{assemble_scattered_rhs_ref, excitation_volume_powers_ref, ExcitationSpec, PreparedExcitation};
use crate::floquet_port::{assemble_floquet_ports_3d_ref, AssembledFloquetPort};
use crate::ibc::{
    assemble_ibc_and_jj_3d_driven, ibc_parallel_params, reduce_real_csr, reduce_real_vec, AssembledJjPort,
    SheetCellKind, MU0,
};
use crate::mixed_ops::{
    assemble_ibc_and_jj_3d_mixed_driven, assemble_lumped_elements_3d_mixed, assemble_lumped_ports_3d_mixed,
    assemble_maxwell_mixed_ref, assemble_maxwell_mixed_split_ref, assemble_radiation_abc_3d_mixed,
    assemble_waveports_3d_mixed_with_pml, axes_of_3d_periodic_mixed, iso_mu_inv_c3, match_vertices_mixed,
    mixed_output_space, sample_mixed_cell_nodes, symmetry_facet_flags_mixed, validate_port_contacts_3d_mixed,
    vertex_keys_mixed, EmPmlTable, MixedCellMaterials,
};
use crate::modes::C0;
use crate::ports::{
    assemble_lumped_elements_3d, assemble_lumped_elements_driven_kcm, assemble_lumped_ports_3d,
    assemble_radiation_abc_3d_ref, assemble_waveports_3d_complex_ref, c_sqrt_fwd, eval_huygens_freq_scales,
    lumped_element_needs_series_border, lumped_element_series_border_vec_red, lumped_element_series_params,
    lumped_element_single_pi_shunt_static, single_pi_floating_shunt_y, validate_port_contacts_3d,
    AssembledLumpedElement, AssembledLumpedPort, AssembledWavePort, InteriorHuygensPort,
};
use crate::problem::{
    symmetry_facet_flags, LumpedElementBc, LumpedElementTopology, LumpedPortSource, Problem, Study, SurfaceImpedanceBc,
};
use crate::qnm::DomainDispersion;
use crate::rom::{build_tls_meta, build_tls_meta_mixed};
use femcore::edge_mixed::{
    build_ams_p1_from_masks, build_ams_p2_from_masks, eval_cell_basis_3d, ned_mixed_periodic_relations, NedEvalScratch,
    NedMixed,
};
use femcore::fem::{geometry, CurvedTet};
use femcore::fem_mixed::lagrange_nloc;
use femcore::fields::{local_bary, node_average, node_average_mixed, CellFields};
use femcore::linalg::aaa::{adaptive_aaa_sample, AdaptiveAaaConfig};
use femcore::linalg::ams::{assemble_shifted_curl_curl, AmsFgmresOptions, AmsFgmresSolver, AmsP2Topology};
use femcore::linalg::csr::{c, CCsr, Coo, RCsr, C};
use femcore::linalg::driver::{backward_residual_many, dense_eigh, DirectSolveCheck};
use femcore::linalg::equilibrate::{ruiz_symmetric_terms, scale_symmetric, scale_vec, RuizTerm, DEFAULT_RUIZ_PASSES};
use femcore::linalg::ksp::{GcroDr, GcroDrOptions};
use femcore::linalg::prom::{
    run_greedy_prom_sweep, s_matrix_passivity_and_reciprocity, s_to_z_and_y_checked, y_to_z_and_s_checked, ImageProm,
    NetworkConversionReport, PromLinearSolver, PromOperator, SparseDrivenSolver,
};
use femcore::mesh::mixed::{FacetType, MixedDiscretisation, QUAD_EDGES, TRI_EDGES};
use femcore::props::CellProp;
use nyx_physics::{
    cell_fields_of, CircuitRom, DiagnosticSeverity, DiagnosticWarning, Discretisation, DrivenPortData, Field,
    FieldFrame, Mesh, RomPort, Scalar, Solution, SolveResult,
};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;
use std::time::Instant;

type C3 = [[C; 3]; 3];

/// Equivalence classes of vertices under Floquet-periodic boundaries.
fn vertex_keys(mesh: &Discretisation, matches: &[femcore::periodic::Match]) -> Vec<u32> {
    let n = mesh.n_points();
    let mut parent: Vec<u32> = (0..n as u32).collect();
    fn find(p: &mut [u32], mut i: u32) -> u32 {
        while p[i as usize] != i {
            p[i as usize] = p[p[i as usize] as usize];
            i = p[i as usize];
        }
        i
    }
    for m in matches {
        for (&s, &t) in &m.map {
            let (rs, rt) = (find(&mut parent, s), find(&mut parent, t));
            if rs != rt {
                let (lo, hi) = (rs.min(rt), rs.max(rt));
                parent[hi as usize] = lo;
            }
        }
    }
    (0..n as u32).map(|i| find(&mut parent, i)).collect()
}

/// Periodic Nedelec DOF relations between the two sides of a Floquet pair.
pub(crate) fn ned_relations(
    mesh: &Discretisation,
    ned: &Ned3,
    m: &femcore::periodic::Match,
    phase: f64,
) -> Result<Vec<(usize, usize, C)>, String> {
    let f = femcore::periodic::phase_factor(phase);
    let mut out = vec![];
    let mut done_edges = BTreeSet::new();
    for &fc in &m.src_facets {
        let v = mesh.facet(fc);
        let vs = [v[0], v[1], v[2]];
        let vt = [m.map[&vs[0]], m.map[&vs[1]], m.map[&vs[2]]];
        for (i, j) in [(0, 1), (1, 2), (0, 2)] {
            let key = (vs[i].min(vs[j]), vs[i].max(vs[j]));
            if !done_edges.insert(key) {
                continue;
            }
            let es = mesh.edge_index(vs[i], vs[j]);
            let et = mesh.edges().binary_search(&(vt[i].min(vt[j]), vt[i].max(vt[j]))).map_err(|_| {
                format!(
                    "periodic face triangles differ between source and destination boundary: vertices matched, edge ({}, {}) has no mapped counterpart; surface triangulations are not congruent",
                    key.0, key.1
                )
            })?;
            let src_fwd = (ned.vkey[vs[i] as usize], vs[i]) < (ned.vkey[vs[j] as usize], vs[j]);
            let dst_fwd = (ned.vkey[vt[i] as usize], vt[i]) < (ned.vkey[vt[j] as usize], vt[j]);
            let edge_sign = if src_fwd == dst_fwd { 1.0 } else { -1.0 };
            if ned.order == 1 {
                out.push((et, es, f * edge_sign));
            } else {
                out.push((2 * et, 2 * es, f * edge_sign));
                out.push((2 * et + 1, 2 * es + 1, f));
            }
        }
        if ned.order == 2 {
            let ds = ned.face_dofs(vs);
            let dt = ned.face_dofs(vt);
            out.push((dt[0], ds[0], f));
            out.push((dt[1], ds[1], f));
        }
    }
    Ok(out)
}

/// Kind of driven port in the unified port list `0..P`.
#[derive(Clone, Debug)]
pub enum DrivenPortKind {
    Lumped {
        z0: f64,
    },
    Wave {
        wave_index: usize,
    },
    /// Propagating Rayleigh-Floquet channel `harmonic` of diffraction port `port` (FR-36).
    Floquet {
        port: usize,
        harmonic: usize,
    },
}

/// Equilibrated sparse frequency-dependent RHS & biorthogonal modal extraction data for an `interior = true` waveport.
#[derive(Clone, Debug)]
pub struct EquilibratedHuygensPort {
    pub freq_mid_hz: f64,
    pub beta_mid: C,
    pub beta2_poly_c: [C; 3],
    pub f_k_hat: Vec<(usize, C)>,
    pub f_c_hat: Vec<(usize, C)>,
    pub f_m_hat: Vec<(usize, C)>,
    pub f_js_hat: Vec<(usize, C)>,
    pub r_e_hat: Vec<(usize, C)>,
    pub r_k_hat: Vec<(usize, C)>,
    pub r_m_hat: Vec<(usize, C)>,
}

/// Unified metadata for one driven port $p \in \{0..P-1\}$.
#[derive(Clone, Debug)]
pub struct DrivenPortEntry {
    pub name: String,
    pub kind: DrivenPortKind,
    /// Equilibrated reduced port functional $\hat{\mathbf{b}}_p = \mathbf{D} \mathbf{b}_{p,\text{red}}$ (`nred`; empty for Floquet/interior Huygens channels).
    pub b_hat: Vec<f64>,
    /// Complex drive / receive functionals `(D P^H c_h, D P^T conj(c_h))` of a Floquet channel.
    pub c_hat: Option<(Vec<C>, Vec<C>)>,
    /// Unilateral TFSF excitation + biorthogonal extraction data for `interior = true` waveports.
    pub huygens_hat: Option<EquilibratedHuygensPort>,
}

impl DrivenPortEntry {
    /// Equilibrated drive functional (complex).
    pub fn drive_hat(&self) -> Vec<C> {
        match &self.c_hat {
            Some((d, _)) => d.clone(),
            None => self.b_hat.iter().map(|&b| c(b, 0.0)).collect(),
        }
    }

    /// Port response $\hat{\mathbf{t}}_p^T \hat{\mathbf{y}}$ of an equilibrated solution `y_hat`.
    pub fn recv_dot(&self, y_hat: &[C]) -> C {
        match &self.c_hat {
            Some((_, r)) => r.iter().zip(y_hat).fold(c(0.0, 0.0), |acc, (&ri, &yi)| acc + ri * yi),
            None => self.b_hat.iter().zip(y_hat).fold(c(0.0, 0.0), |acc, (&bi, &yi)| acc + yi * bi),
        }
    }

    /// Assembles the equilibrated frequency-dependent RHS column vector for port excitation scaled by `scale`.
    pub fn build_rhs_hat(
        &self,
        n_sys: usize,
        omega: f64,
        scale: C,
        waveports: &[AssembledWavePort],
        floquet: &[AssembledFloquetPort],
    ) -> Vec<C> {
        if let Some(ref h) = self.huygens_hat {
            let (_, s_e, s_h) = eval_huygens_freq_scales(h.beta2_poly_c, h.freq_mid_hz, h.beta_mid, omega);
            let k0 = omega / C0;
            let omega_mid = (2.0 * PI * h.freq_mid_hz).max(1e-30);
            let s_k = scale * s_e;
            let s_c = scale * s_e * c(0.0, k0);
            let s_m = scale * s_e * c(-k0 * k0, 0.0);
            let s_js = scale * s_h * (omega / omega_mid);
            let mut rhs = vec![c(0.0, 0.0); n_sys];
            for &(idx, v) in &h.f_k_hat {
                rhs[idx] += s_k * v;
            }
            for &(idx, v) in &h.f_c_hat {
                rhs[idx] += s_c * v;
            }
            for &(idx, v) in &h.f_m_hat {
                rhs[idx] += s_m * v;
            }
            for &(idx, v) in &h.f_js_hat {
                rhs[idx] += s_js * v;
            }
            rhs
        } else {
            let (_, g0, _, _) = self.excitation_coeffs_complex(omega, waveports, floquet);
            self.drive_hat().into_iter().map(|b| scale * g0 * b).collect()
        }
    }

    /// Extracts scattering parameter entry `S_{pq}` from equilibrated solution `y_hat` at angular frequency `omega`.
    pub fn eval_s_entry(&self, p_is_q: bool, omega: f64, z_wave_p: C, y_hat: &[C]) -> C {
        if let Some(ref h) = self.huygens_hat {
            let (_, s_e, s_h) = eval_huygens_freq_scales(h.beta2_poly_c, h.freq_mid_hz, h.beta_mid, omega);
            let k0 = omega / C0;
            let s_rk = s_e / omega.max(1e-300);
            let s_rm = s_rk * (-k0 * k0);
            let dot_e = h.r_e_hat.iter().fold(c(0.0, 0.0), |acc, &(idx, v)| acc + v * y_hat[idx]);
            let dot_k = h.r_k_hat.iter().fold(c(0.0, 0.0), |acc, &(idx, v)| acc + v * y_hat[idx]);
            let dot_m = h.r_m_hat.iter().fold(c(0.0, 0.0), |acc, &(idx, v)| acc + v * y_hat[idx]);
            let term_e = s_h * dot_e;
            let term_h = s_rk * dot_k + s_rm * dot_m;
            if std::env::var_os("NYX_HUYGENS_DBG").is_some() {
                eprintln!(
                    "[HUYGENS_DBG port={} p_is_q={p_is_q} f={:.3e}] term_e=({:.4e},{:.4e}) term_h=({:.4e},{:.4e}) sum=({:.4e},{:.4e})",
                    self.name,
                    omega / (2.0 * PI),
                    term_e.re,
                    term_e.im,
                    term_h.re,
                    term_h.im,
                    (term_e + term_h).re,
                    (term_e + term_h).im
                );
            }
            term_e + term_h
        } else {
            let v_pq = self.recv_dot(y_hat);
            let delta = if p_is_q { c(1.0, 0.0) } else { c(0.0, 0.0) };
            v_pq * inv_sqrt_2z_c(z_wave_p) - delta
        }
    }

    /// Builds the linear output functional vector `t_hat(omega)` for adjoint solves (`t_hat^T y_hat = S_{pq} + delta_{pq}`).
    pub fn build_recv_hat(&self, n_sys: usize, omega: f64, z_wave_p: C) -> Vec<C> {
        if let Some(ref h) = self.huygens_hat {
            let (_, s_e, s_h) = eval_huygens_freq_scales(h.beta2_poly_c, h.freq_mid_hz, h.beta_mid, omega);
            let k0 = omega / C0;
            let s_rk = s_e / omega.max(1e-300);
            let s_rm = s_rk * (-k0 * k0);
            let mut out = vec![c(0.0, 0.0); n_sys];
            for &(idx, v) in &h.r_e_hat {
                out[idx] += s_h * v;
            }
            for &(idx, v) in &h.r_k_hat {
                out[idx] += s_rk * v;
            }
            for &(idx, v) in &h.r_m_hat {
                out[idx] += s_rm * v;
            }
            out
        } else {
            let sc = inv_sqrt_2z_c(z_wave_p);
            match &self.c_hat {
                Some((_, r)) => r.iter().map(|&ri| ri * sc).collect(),
                None => self.b_hat.iter().map(|&bi| sc * bi).collect(),
            }
        }
    }

    /// Whether the port carries power at `omega` (Floquet channels below their cutoff do not).
    pub fn is_active(&self, omega: f64, floquet: &[AssembledFloquetPort]) -> bool {
        match self.kind {
            DrivenPortKind::Floquet { port, harmonic } => floquet[port].propagating(harmonic, omega),
            _ => true,
        }
    }
}

/// Converts physical port wave impedance `z_wave` (Ohm) to the 1 W peak-phasor
/// wave-amplitude normalization factor `1 / sqrt(2 * z_wave)`.
#[inline]
pub(crate) fn inv_sqrt_2z(z_wave: f64) -> f64 {
    1.0 / (2.0 * z_wave.max(1e-30)).sqrt()
}

/// Complex extension of [`inv_sqrt_2z`] preserving exact real evaluation when `z_wave.im == 0.0`.
#[inline]
pub(crate) fn inv_sqrt_2z_c(z_wave: C) -> C {
    if z_wave.im == 0.0 {
        c(inv_sqrt_2z(z_wave.re), 0.0)
    } else {
        let z2 = z_wave * 2.0;
        let z2_safe = if z2.norm() > 1e-30 { z2 } else { c(1e-30, 0.0) };
        c(1.0, 0.0) / c_sqrt_fwd(z2_safe)
    }
}

/// Unconjugated periodic reduction `P^T v` matching `reduce_real_vec` linearly for complex exterior port functionals.
#[inline]
pub(crate) fn reduce_complex_vec_t(red: &femcore::periodic::Reduction, v: &[C]) -> Vec<C> {
    let mut out = vec![c(0.0, 0.0); red.n_reduced()];
    for (i, &vi) in v.iter().enumerate() {
        let p = red.index_of[i];
        if p != usize::MAX {
            out[p] += red.ratio[i] * vi;
        }
    }
    out
}

impl DrivenPortEntry {
    /// Complex port excitation multiplier and omega derivatives `(Z_wave_p, gamma_p, gamma_p', gamma_p'')`
    /// under the unified 1 W peak-phasor convention: $\gamma_p(\omega) = 2 i \omega \mu_0 \sqrt{2 / Z_{w,p}(\omega)}$.
    #[inline]
    pub fn excitation_coeffs_complex(
        &self,
        omega: f64,
        waveports: &[AssembledWavePort],
        floquet: &[AssembledFloquetPort],
    ) -> (C, C, C, C) {
        match self.kind {
            DrivenPortKind::Lumped { z0 } => {
                let c_scale = 2.0 * MU0 * z0.max(1e-30).sqrt().recip();
                let s2 = std::f64::consts::SQRT_2;
                (c(z0, 0.0), c(0.0, s2 * omega * c_scale), c(0.0, s2 * c_scale), c(0.0, 0.0))
            }
            DrivenPortKind::Floquet { port, harmonic } => {
                let (z0, g0, g1, g2) = floquet[port].excitation(harmonic, omega);
                (c(z0, 0.0), g0, g1, g2)
            }
            DrivenPortKind::Wave { wave_index } => {
                let wp = &waveports[wave_index];
                let two_s2 = 2.0 * std::f64::consts::SQRT_2;
                if wp.beta2_poly_c.is_some() {
                    let (beta, dbeta, d2beta, z0) = wp.beta_and_derivs_complex(omega);
                    let g = beta * (omega * MU0);
                    let g_safe = if g.norm() > 1e-30 { g } else { c(1e-30, 0.0) };
                    let dg = (beta + dbeta * omega) * MU0;
                    let d2g = (dbeta * 2.0 + d2beta * omega) * MU0;
                    let sqrt_g = c_sqrt_fwd(g_safe);
                    let d_sqrt_g = (dg * 0.5) / sqrt_g;
                    let d2_sqrt_g = (d2g * 0.5) / sqrt_g - (dg * dg * 0.25) / (g_safe * sqrt_g);
                    (z0, c(0.0, two_s2) * sqrt_g, c(0.0, two_s2) * d_sqrt_g, c(0.0, two_s2) * d2_sqrt_g)
                } else {
                    let (beta, dbeta, d2beta, z0) = wp.beta_and_derivs(omega);
                    let g = (omega * MU0 * beta).max(1e-30);
                    let dg = MU0 * (beta + omega * dbeta);
                    let d2g = MU0 * (2.0 * dbeta + omega * d2beta);
                    let sqrt_g = g.sqrt();
                    let d_sqrt_g = 0.5 * dg / sqrt_g;
                    let d2_sqrt_g = 0.5 * d2g / sqrt_g - 0.25 * dg * dg / (g * sqrt_g);
                    (c(z0, 0.0), c(0.0, two_s2 * sqrt_g), c(0.0, two_s2 * d_sqrt_g), c(0.0, two_s2 * d2_sqrt_g))
                }
            }
        }
    }

    /// Port excitation multiplier and omega derivatives `(Re(Z_wave_p), gamma_p, gamma_p', gamma_p'')`.
    #[inline]
    pub fn excitation_coeffs(
        &self,
        omega: f64,
        waveports: &[AssembledWavePort],
        floquet: &[AssembledFloquetPort],
    ) -> (f64, C, C, C) {
        let (zw, g0, g1, g2) = self.excitation_coeffs_complex(omega, waveports, floquet);
        (zw.re, g0, g1, g2)
    }
    /// Returns the physical wave or line characteristic impedance `Z_phys` before user `z0_ohm` circuit renormalization.
    #[inline]
    pub fn phys_z0(&self, z_wave: f64, waveports: &[AssembledWavePort]) -> f64 {
        match self.kind {
            DrivenPortKind::Lumped { z0 } => z0,
            DrivenPortKind::Wave { wave_index } => {
                let wp = &waveports[wave_index];
                wp.z0_tem_ohm.or_else(|| wp.bc.z0_ohm.filter(|&z| z.is_finite() && z > 0.0)).unwrap_or(z_wave)
            }
            DrivenPortKind::Floquet { .. } => {
                if z_wave.is_finite() {
                    z_wave
                } else {
                    1e30
                }
            }
        }
    }

    /// Returns the circuit reference impedance `Z_0` used for `DrivenPortData::z0_ohm`, `S`, and `S -> Z/Y` conversion.
    /// Precedence for `waveport`: explicit `bc.z0_ohm`, then TEM Laplace `z0_tem_ohm` (when `tem = true`), then
    /// modal wave impedance `z_wave = omega mu_0 / beta`.
    #[inline]
    pub fn circuit_z0(&self, z_wave: f64, waveports: &[AssembledWavePort]) -> f64 {
        match self.kind {
            DrivenPortKind::Lumped { z0 } => z0,
            DrivenPortKind::Wave { wave_index } => {
                let wp = &waveports[wave_index];
                wp.bc.z0_ohm.filter(|&z| z.is_finite() && z > 0.0).or(wp.z0_tem_ohm).unwrap_or(z_wave)
            }
            DrivenPortKind::Floquet { .. } => {
                if z_wave.is_finite() {
                    z_wave
                } else {
                    1e30
                }
            }
        }
    }
}

/// Pads an `m x m` complex CSR matrix with zero rows/columns up to `n_new x n_new` (`n_new >= m`).
pub(crate) fn pad_ccsr_to(mat: &CCsr, n_new: usize) -> CCsr {
    let m = mat.nrows();
    if n_new <= m || (mat.nrows() == 0 && mat.ncols() == 0) {
        if mat.nrows() == 0 && mat.ncols() == 0 {
            return CCsr::zeros(n_new, n_new);
        }
        return mat.clone();
    }
    let mut indptr = Vec::with_capacity(n_new + 1);
    indptr.extend_from_slice(mat.indptr());
    let nnz = *mat.indptr().last().unwrap_or(&0);
    indptr.resize(n_new + 1, nnz);
    let indices: Vec<usize> = mat.indices().iter().map(|&c_idx| c_idx as usize).collect();
    CCsr::from_raw(n_new, n_new, indptr, indices, mat.values().to_vec())
}

/// Auxiliary-space topology for `solver == "ams_fgmres"` on $P_1$ or $P_2$ Nedelec spaces (`FR-33`).
pub enum DrivenAmsTopology {
    P1 { g_red: RCsr, edge_vecs: Vec<[f64; 3]> },
    P2(AmsP2Topology),
}

#[allow(clippy::too_many_arguments)]
fn restrict_equilibrate_sparse_c(
    red: &femcore::periodic::Reduction,
    n_full: usize,
    d_nred: &[f64],
    entries: &[(usize, C)],
    is_receive: bool,
) -> Vec<(usize, C)> {
    if entries.is_empty() {
        return Vec::new();
    }
    let mut dense = vec![c(0.0, 0.0); n_full];
    for &(idx, v) in entries {
        dense[idx] += if is_receive { v.conj() } else { v };
    }
    let red_v = red.restrict_rhs(&dense);
    red_v
        .into_iter()
        .enumerate()
        .filter_map(|(i, v)| {
            let vr = if is_receive { v.conj() } else { v } * d_nred[i];
            (vr.norm_sqr() > 0.0).then_some((i, vr))
        })
        .collect()
}

fn equilibrate_interior_huygens(
    red: &femcore::periodic::Reduction,
    n_full: usize,
    d_nred: &[f64],
    ih: &InteriorHuygensPort,
) -> EquilibratedHuygensPort {
    EquilibratedHuygensPort {
        freq_mid_hz: ih.freq_mid_hz,
        beta_mid: ih.beta_mid,
        beta2_poly_c: ih.beta2_poly_c,
        f_k_hat: restrict_equilibrate_sparse_c(red, n_full, d_nred, &ih.f_k_full, false),
        f_c_hat: restrict_equilibrate_sparse_c(red, n_full, d_nred, &ih.f_c_full, false),
        f_m_hat: restrict_equilibrate_sparse_c(red, n_full, d_nred, &ih.f_m_full, false),
        f_js_hat: restrict_equilibrate_sparse_c(red, n_full, d_nred, &ih.f_js_full, false),
        r_e_hat: restrict_equilibrate_sparse_c(red, n_full, d_nred, &ih.r_e_full, true),
        r_k_hat: restrict_equilibrate_sparse_c(red, n_full, d_nred, &ih.r_k_full, true),
        r_m_hat: restrict_equilibrate_sparse_c(red, n_full, d_nred, &ih.r_m_full, true),
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn equilibrate_driven_system(
    red: &femcore::periodic::Reduction,
    n_full: usize,
    nred: usize,
    f0: f64,
    k_tot_red: &CCsr,
    c_tot_red: &CCsr,
    m_tot_red: &CCsr,
    lumped_ports: &[AssembledLumpedPort],
    waveports: &[AssembledWavePort],
    lumped_elements: &[AssembledLumpedElement],
    skip_ruiz: bool,
    allow_bordering: bool,
) -> (usize, Vec<f64>, Vec<CCsr>, Vec<DrivenPortEntry>, Option<CCsr>) {
    let omega_mid = 2.0 * PI * f0;
    let k0_mid = (omega_mid / C0).max(1.0);
    let k0_mid2 = k0_mid * k0_mid;

    let d_nred = if skip_ruiz {
        vec![1.0; nred]
    } else {
        let ruiz_terms = vec![
            RuizTerm::Complex(k_tot_red, 1.0),
            RuizTerm::Complex(c_tot_red, k0_mid),
            RuizTerm::Complex(m_tot_red, k0_mid2),
        ];
        ruiz_symmetric_terms(nred, &ruiz_terms, DEFAULT_RUIZ_PASSES)
    };

    let scale_mat = |m: &CCsr| -> CCsr {
        if skip_ruiz {
            m.clone()
        } else {
            scale_symmetric(m, &d_nred)
        }
    };
    let scale_b = |v: &[f64]| -> Vec<f64> {
        if skip_ruiz {
            v.to_vec()
        } else {
            scale_vec(v, &d_nred)
        }
    };

    let k_nred_hat = scale_mat(k_tot_red);
    let c_nred_hat = scale_mat(c_tot_red);
    let m_nred_hat = scale_mat(m_tot_red);

    let series_aux_indices: Vec<usize> = lumped_elements
        .iter()
        .enumerate()
        .filter_map(|(i, el)| lumped_element_needs_series_border(&el.bc).then_some(i))
        .collect();

    let ext_waveports_count = waveports.iter().filter(|wp| wp.interior_huygens.is_none()).count();
    let n_aux = if allow_bordering { ext_waveports_count + series_aux_indices.len() } else { 0 };
    let n_sys = nred + n_aux;

    let mut d_ruiz = Vec::with_capacity(n_sys);
    d_ruiz.extend_from_slice(&d_nred);
    d_ruiz.resize(n_sys, 1.0);

    let mut k_coo = femcore::linalg::csr::CCoo::new(n_sys, n_sys);
    let mut c_coo = femcore::linalg::csr::CCoo::new(n_sys, n_sys);
    let mut m_coo = femcore::linalg::csr::CCoo::new(n_sys, n_sys);
    let mut c_aux_coo = femcore::linalg::csr::CCoo::new(n_sys, n_sys);
    let push_ccsr = |dst: &mut femcore::linalg::csr::CCoo, src: &CCsr| {
        for r in 0..src.nrows() {
            let (cols, vals) = src.row(r);
            for (&col, &val) in cols.iter().zip(vals) {
                dst.push(r, col as usize, val);
            }
        }
    };
    push_ccsr(&mut k_coo, &k_nred_hat);
    push_ccsr(&mut c_coo, &c_nred_hat);
    push_ccsr(&mut m_coo, &m_nred_hat);

    let mut terms_hat = Vec::with_capacity(3 + ext_waveports_count);
    // Reserve slots 0..3 for padded/series-augmented K, C, M
    terms_hat.push(CCsr::zeros(n_sys, n_sys));
    terms_hat.push(CCsr::zeros(n_sys, n_sys));
    terms_hat.push(CCsr::zeros(n_sys, n_sys));

    let mut ext_aux_idx = 0usize;
    for wp in waveports {
        if wp.interior_huygens.is_some() {
            continue;
        }
        let mut w_coo = femcore::linalg::csr::CCoo::new(n_sys, n_sys);
        if let Some(ref b_c_red) = wp.b_complex_red {
            let bc_hat: Vec<C> = if skip_ruiz {
                b_c_red.clone()
            } else {
                b_c_red.iter().zip(&d_nred).map(|(&vi, &di)| vi * di).collect()
            };
            if allow_bordering {
                let a = nred + ext_aux_idx;
                for (i, &bi) in bc_hat.iter().enumerate() {
                    if bi.norm_sqr() > 0.0 {
                        w_coo.push(i, a, bi);
                        w_coo.push(a, i, bi);
                    }
                }
                w_coo.push(a, a, c(-1.0, 0.0));
            } else {
                let nz: Vec<(usize, C)> =
                    bc_hat.iter().copied().enumerate().filter(|&(_, v)| v.norm_sqr() > 0.0).collect();
                for &(r, br) in &nz {
                    for &(col, bc) in &nz {
                        w_coo.push(r, col, br * bc);
                    }
                }
            }
        } else {
            let bw_hat = scale_b(&wp.b_red);
            if allow_bordering {
                // 1-DOF bordered complex-symmetric modal DtN: (i, a) = (a, i) = b_w_hat[i], (a, a) = -1.
                let a = nred + ext_aux_idx;
                for (i, &bi) in bw_hat.iter().enumerate() {
                    if bi.abs() > 0.0 {
                        w_coo.push(i, a, c(bi, 0.0));
                        w_coo.push(a, i, c(bi, 0.0));
                    }
                }
                w_coo.push(a, a, c(-1.0, 0.0));
            } else {
                // Explicit rank-1 b_w b_w^T on 0..nred for unbordered iterative solver (`ams_fgmres`):
                let nz: Vec<(usize, f64)> =
                    bw_hat.iter().copied().enumerate().filter(|&(_, v)| v.abs() > 0.0).collect();
                for &(r, br) in &nz {
                    for &(col, bc) in &nz {
                        w_coo.push(r, col, c(br * bc, 0.0));
                    }
                }
            }
        }
        terms_hat.push(w_coo.to_csr());
        ext_aux_idx += 1;
    }

    if allow_bordering && !series_aux_indices.is_empty() {
        let sqrt_mu0 = MU0.sqrt();
        for (k_ser, &el_idx) in series_aux_indices.iter().enumerate() {
            let el = &lumped_elements[el_idx];
            let be_hat = scale_b(&lumped_element_series_border_vec_red(el));
            let b_norm = be_hat.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-12);
            let s_a = 1.0 / (k0_mid * sqrt_mu0 * b_norm).sqrt().max(1e-12);
            let a = nred + ext_waveports_count + k_ser;
            let (r_ser, l_ser, c_ser) = lumped_element_series_params(&el.bc);
            let vk = if c_ser > 0.0 { -1.0 / (c_ser * C0 * C0) } else { 0.0 };
            let vc = -r_ser / C0;
            let vm = -l_ser;
            if vk != 0.0 {
                k_coo.push(a, a, c(s_a * s_a * vk, 0.0));
            }
            for (i, &bi) in be_hat.iter().enumerate() {
                if bi.abs() > 0.0 {
                    let off = c(s_a * sqrt_mu0 * bi, 0.0);
                    c_coo.push(i, a, off);
                    c_coo.push(a, i, off);
                    c_aux_coo.push(i, a, off);
                    c_aux_coo.push(a, i, off);
                }
            }
            if vc != 0.0 {
                c_coo.push(a, a, c(s_a * s_a * vc, 0.0));
                c_aux_coo.push(a, a, c(s_a * s_a * vc, 0.0));
            }
            if vm != 0.0 {
                m_coo.push(a, a, c(s_a * s_a * vm, 0.0));
            }
        }
    }

    terms_hat[0] = k_coo.to_csr();
    terms_hat[1] = c_coo.to_csr();
    terms_hat[2] = m_coo.to_csr();

    let mut ports = Vec::with_capacity(lumped_ports.len() + waveports.len());
    for lp in lumped_ports {
        let mut b_hat = scale_b(&lp.b_red);
        b_hat.resize(n_sys, 0.0);
        ports.push(DrivenPortEntry {
            name: lp.bc.name.clone(),
            kind: DrivenPortKind::Lumped { z0: lp.bc.z0 },
            b_hat,
            c_hat: None,
            huygens_hat: None,
        });
    }
    for (wave_index, wp) in waveports.iter().enumerate() {
        if let Some(ref ih) = wp.interior_huygens {
            ports.push(DrivenPortEntry {
                name: wp.bc.name.clone(),
                kind: DrivenPortKind::Wave { wave_index },
                b_hat: Vec::new(),
                c_hat: None,
                huygens_hat: Some(equilibrate_interior_huygens(red, n_full, &d_nred, ih)),
            });
        } else if let Some(ref b_c_red) = wp.b_complex_red {
            let mut bc_hat: Vec<C> = if skip_ruiz {
                b_c_red.clone()
            } else {
                b_c_red.iter().zip(&d_nred).map(|(&vi, &di)| vi * di).collect()
            };
            bc_hat.resize(n_sys, c(0.0, 0.0));
            ports.push(DrivenPortEntry {
                name: wp.bc.name.clone(),
                kind: DrivenPortKind::Wave { wave_index },
                b_hat: Vec::new(),
                c_hat: Some((bc_hat.clone(), bc_hat)),
                huygens_hat: None,
            });
        } else {
            let mut b_hat = scale_b(&wp.b_red);
            b_hat.resize(n_sys, 0.0);
            ports.push(DrivenPortEntry {
                name: wp.bc.name.clone(),
                kind: DrivenPortKind::Wave { wave_index },
                b_hat,
                c_hat: None,
                huygens_hat: None,
            });
        }
    }

    let c_series_aux_hat = (allow_bordering && !series_aux_indices.is_empty()).then(|| c_aux_coo.to_csr());
    (n_aux, d_ruiz, terms_hat, ports, c_series_aux_hat)
}

/// Appends the Floquet DtN terms `c_hat t_hat^T` (one per harmonic, in `floquet_terms` order) and the propagating channels of every
/// diffraction port to `terms_hat` / `ports` (FR-36). Reduced functionals: drive `D P^H c`, receive `D P^T conj(c) = conj(drive)`.
fn append_floquet_terms(
    red: &femcore::periodic::Reduction,
    n_full: usize,
    nred: usize,
    n_sys: usize,
    d_ruiz: &[f64],
    floquet: &[AssembledFloquetPort],
    f_max: f64,
    terms_hat: &mut Vec<CCsr>,
    ports: &mut Vec<DrivenPortEntry>,
) -> Vec<(usize, usize)> {
    let mut floquet_terms = Vec::new();
    let omega_max = 2.0 * PI * f_max;
    for (pi, fp) in floquet.iter().enumerate() {
        for (hi, hm) in fp.harmonics.iter().enumerate() {
            let mut dense = vec![c(0.0, 0.0); n_full];
            for &(d, v) in &hm.c_full {
                dense[d] = v;
            }
            let c_red = red.restrict_rhs(&dense);
            let mut drive: Vec<C> = c_red.iter().zip(&d_ruiz[..nred]).map(|(&v, &d)| v * d).collect();
            let mut recv: Vec<C> = drive.iter().map(|v| v.conj()).collect();
            let nz: Vec<usize> = (0..nred).filter(|&i| drive[i].norm() > 0.0).collect();
            let mut coo = femcore::linalg::csr::CCoo::new(n_sys, n_sys);
            for &i in &nz {
                for &j in &nz {
                    coo.push(i, j, drive[i] * recv[j]);
                }
            }
            drive.resize(n_sys, c(0.0, 0.0));
            recv.resize(n_sys, c(0.0, 0.0));
            terms_hat.push(coo.to_csr());
            floquet_terms.push((pi, hi));
            if fp.propagating(hi, omega_max) {
                ports.push(DrivenPortEntry {
                    name: fp.channel_name(hi),
                    kind: DrivenPortKind::Floquet { port: pi, harmonic: hi },
                    b_hat: Vec::new(),
                    c_hat: Some((drive, recv)),
                    huygens_hat: None,
                });
            }
        }
    }
    floquet_terms
}

/// Equilibrates an `nred x nred` field-block operator with `d_ruiz[..nred]` and zero-pads to `d_ruiz.len()`.
#[inline]
fn scale_top_left_to_sys(mat: &CCsr, d_ruiz: &[f64]) -> CCsr {
    let nr = mat.nrows();
    let scaled = scale_symmetric(mat, &d_ruiz[..nr]);
    pad_ccsr_to(&scaled, d_ruiz.len())
}

/// Appends frequency-independent tangential Gramians for dispersive (`f_ref <= 0`, normal-metal or BCS)
/// `surface_impedance` sheets onto `terms_hat`, symmetric-scaled by `d_ruiz`.
fn append_dispersive_ibc_terms(
    pmat: &CCsr,
    d_ruiz: &[f64],
    dispersive_grams: &[(usize, RCsr)],
    ibc_bcs: &[SurfaceImpedanceBc],
    terms_hat: &mut Vec<CCsr>,
) -> Vec<SurfaceImpedanceBc> {
    let mut out = Vec::with_capacity(dispersive_grams.len());
    for (bc_idx, g_full) in dispersive_grams {
        if g_full.nnz() == 0 {
            continue;
        }
        let g_red = femcore::periodic::congruence(pmat, &g_full.to_complex());
        if g_red.nnz() == 0 {
            continue;
        }
        terms_hat.push(scale_top_left_to_sys(&g_red, d_ruiz));
        out.push(ibc_bcs[*bc_idx].clone());
    }
    out
}

#[inline]
fn dispersive_ibc_alpha(bc: &SurfaceImpedanceBc, omega: f64) -> C {
    let omega_eff = omega.max(1e-30);
    let freq_hz = omega_eff / (2.0 * PI);
    let (r_s, l_k_sq) = bc.eval_zs_at(freq_hz);
    let (inv_l_eff, g_eff) = ibc_parallel_params(r_s, l_k_sq, omega_eff);
    let k0 = omega_eff / C0;
    c(MU0 * inv_l_eff, k0 * MU0 * C0 * g_eff)
}

#[inline]
fn dispersive_ibc_alpha_and_derivs(bc: &SurfaceImpedanceBc, omega: f64) -> (C, C, C) {
    let a0 = dispersive_ibc_alpha(bc, omega);
    let h = 1e-4 * omega.abs().max(1.0);
    let ap = dispersive_ibc_alpha(bc, omega + h);
    let am = dispersive_ibc_alpha(bc, (omega - h).max(1e-12));
    let d1 = (ap - am) / (2.0 * h);
    let d2 = (ap - a0 * 2.0 + am) / (h * h);
    (a0, d1, d2)
}

#[derive(Clone)]
pub(crate) struct DispersiveDomainTerm {
    pub disp: DomainDispersion,
    pub eps_base: C,
}

fn build_dispersive_domain_terms_raw<F>(
    cell_labels: &[i32],
    pml_cells: &[bool],
    eps_0: &CellProp<C3>,
    domain_dispersions: &BTreeMap<i32, DomainDispersion>,
    mut assemble_proj: F,
) -> Vec<(DispersiveDomainTerm, CCsr)>
where
    F: FnMut(i32, C3) -> CCsr,
{
    let mut out = Vec::new();
    let z = c(0.0, 0.0);
    let eye = [[c(1.0, 0.0), z, z], [z, c(1.0, 0.0), z], [z, z, c(1.0, 0.0)]];
    let quad_form = |m: &C3, v: [f64; 3]| -> C {
        let mut s = c(0.0, 0.0);
        for a in 0..3 {
            for b in 0..3 {
                s += m[a][b].scale(v[a] * v[b]);
            }
        }
        s
    };
    for (&dom, disp) in domain_dispersions {
        let Some(first_ci) = (0..cell_labels.len()).find(|&ci| !pml_cells[ci] && cell_labels[ci] == dom) else {
            continue;
        };
        let eps_assembled = *eps_0.get_cell(cell_labels, first_ci);
        match disp {
            DomainDispersion::AnisotropicAxes { axes, euler_deg } => {
                let rot = femcore::material::rotation(*euler_deg);
                for axis_idx in 0..3 {
                    let v = [rot[0][axis_idx], rot[1][axis_idx], rot[2][axis_idx]];
                    let mut proj = [[z; 3]; 3];
                    for a in 0..3 {
                        for b in 0..3 {
                            proj[a][b] = c(v[a] * v[b], 0.0);
                        }
                    }
                    let m_ax = assemble_proj(dom, proj);
                    if m_ax.nnz() > 0 {
                        out.push((
                            DispersiveDomainTerm {
                                disp: (*axes[axis_idx]).clone(),
                                eps_base: quad_form(&eps_assembled, v),
                            },
                            m_ax,
                        ));
                    }
                }
            }
            _ => {
                let m_dom = assemble_proj(dom, eye);
                if m_dom.nnz() > 0 {
                    let eps_base = (eps_assembled[0][0] + eps_assembled[1][1] + eps_assembled[2][2]).scale(1.0 / 3.0);
                    out.push((DispersiveDomainTerm { disp: disp.clone(), eps_base }, m_dom));
                }
            }
        }
    }
    out
}

fn append_dispersive_domain_terms(
    d_ruiz: &[f64],
    raw: &[(DispersiveDomainTerm, CCsr)],
    terms_hat: &mut Vec<CCsr>,
) -> Vec<DispersiveDomainTerm> {
    let mut out = Vec::with_capacity(raw.len());
    for (desc, m_red) in raw {
        terms_hat.push(scale_top_left_to_sys(m_red, d_ruiz));
        out.push(desc.clone());
    }
    out
}

#[derive(Clone, Copy)]
pub(crate) enum FreqDepLumpedKind {
    OnePort,
    /// Reciprocal 2-port decomposition onto symmetric rank-1 stencils `(b_1, b_2, b_1 - b_2)`.
    TwoPortRecip(usize),
    /// General 2-port outer product `b_{r+1} b_{c+1}^T` for non-reciprocal Touchstone `.s2p`.
    TwoPortNonRecip(usize, usize),
}

#[derive(Clone, Copy)]
pub(crate) struct FreqDepLumpedTerm {
    pub elem_idx: usize,
    pub kind: FreqDepLumpedKind,
}

fn push_scaled_outer_term(nred: usize, d_ruiz: &[f64], u_red: &[f64], v_red: &[f64], terms_hat: &mut Vec<CCsr>) {
    let n_sys = d_ruiz.len();
    let d_sub = &d_ruiz[..nred];
    let u_hat = scale_vec(u_red, d_sub);
    let v_hat = scale_vec(v_red, d_sub);
    let nz_u: Vec<(usize, f64)> = u_hat.into_iter().enumerate().filter(|&(_, val)| val.abs() > 0.0).collect();
    let nz_v: Vec<(usize, f64)> = v_hat.into_iter().enumerate().filter(|&(_, val)| val.abs() > 0.0).collect();
    let mut coo = femcore::linalg::csr::CCoo::new(n_sys, n_sys);
    for &(r, ur) in &nz_u {
        for &(col, vc) in &nz_v {
            coo.push(r, col, c(ur * vc, 0.0));
        }
    }
    terms_hat.push(coo.to_csr());
}

fn problem_has_non_recip_sparam(elements: &[LumpedElementBc]) -> bool {
    elements.iter().any(|bc| {
        bc.topology == LumpedElementTopology::TabulatedSParam
            && bc
                .effective_touchstone()
                .is_some_and(|net| net.n_ports == 2 && net.freqs_hz.iter().any(|&f| !net.is_reciprocal_at(f, 1e-6)))
    })
}

fn append_freq_dep_lumped_terms(
    nred: usize,
    d_ruiz: &[f64],
    lumped_elements: &[AssembledLumpedElement],
    terms_hat: &mut Vec<CCsr>,
) -> (Vec<FreqDepLumpedTerm>, bool) {
    let mut out = Vec::new();
    let mut has_tabulated = false;
    for (el_idx, el) in lumped_elements.iter().enumerate() {
        match el.bc.topology {
            LumpedElementTopology::TabulatedSParam => {
                has_tabulated = true;
                let Some(net) = el.bc.effective_touchstone() else {
                    continue;
                };
                if net.n_ports == 1 {
                    push_scaled_outer_term(nred, d_ruiz, &el.b_red, &el.b_red, terms_hat);
                    out.push(FreqDepLumpedTerm { elem_idx: el_idx, kind: FreqDepLumpedKind::OnePort });
                } else {
                    let reciprocal = net.freqs_hz.iter().all(|&f| net.is_reciprocal_at(f, 1e-6));
                    if reciprocal {
                        let b_diff = el.b_diff_red();
                        push_scaled_outer_term(nred, d_ruiz, &el.b_1_red, &el.b_1_red, terms_hat);
                        out.push(FreqDepLumpedTerm { elem_idx: el_idx, kind: FreqDepLumpedKind::TwoPortRecip(0) });
                        push_scaled_outer_term(nred, d_ruiz, &el.b_2_red, &el.b_2_red, terms_hat);
                        out.push(FreqDepLumpedTerm { elem_idx: el_idx, kind: FreqDepLumpedKind::TwoPortRecip(1) });
                        push_scaled_outer_term(nred, d_ruiz, &b_diff, &b_diff, terms_hat);
                        out.push(FreqDepLumpedTerm { elem_idx: el_idx, kind: FreqDepLumpedKind::TwoPortRecip(2) });
                    } else {
                        for r in 0..2 {
                            let ur = if r == 0 { &el.b_1_red } else { &el.b_2_red };
                            for col in 0..2 {
                                let vr = if col == 0 { &el.b_1_red } else { &el.b_2_red };
                                push_scaled_outer_term(nred, d_ruiz, ur, vr, terms_hat);
                                out.push(FreqDepLumpedTerm {
                                    elem_idx: el_idx,
                                    kind: FreqDepLumpedKind::TwoPortNonRecip(r, col),
                                });
                            }
                        }
                    }
                }
            }
            LumpedElementTopology::PiNetwork => {
                if el.b_1_red.is_empty() && lumped_element_single_pi_shunt_static(&el.bc).is_none() {
                    push_scaled_outer_term(nred, d_ruiz, &el.b_red, &el.b_red, terms_hat);
                    out.push(FreqDepLumpedTerm { elem_idx: el_idx, kind: FreqDepLumpedKind::OnePort });
                }
            }
            LumpedElementTopology::Parallel | LumpedElementTopology::Series => {}
        }
    }
    (out, has_tabulated)
}

/// Stage 1 of the 3D driven frequency-domain solver: Nedelec numbering, PEC/periodic reduction,
/// Ruiz-equilibrated affine system matrices $(\hat{\mathbf{K}}_{\text{tot}}, \hat{\mathbf{C}}_{\text{tot}}, \hat{\mathbf{M}}_{\text{tot}}, \hat{\mathbf{W}}_w)$,
/// and assembled lumped/waveguide ports.
/// Pre-extracted reduced `sheet_2d` state for dispersive frequency sweeps where `bc.f_ref <= 0.0`.
#[derive(Clone)]
pub struct DispersiveSheet2dState {
    pub pmat: CCsr,
    pub c_bulk_red: CCsr,
    pub sheet_mask_red: CCsr,
    pub facets: Vec<crate::ibc::DrivenSheet2dFacet>,
    pub c_series_aux_hat: Option<CCsr>,
}

fn collect_sheet2d_fref_warnings(
    sheet_2d: &[crate::problem::Sheet2dBc],
    freqs_hz: Option<&Vec<f64>>,
    f_min: f64,
    f_max: f64,
    warnings: &mut Vec<DiagnosticWarning>,
) {
    for bc in sheet_2d {
        if bc.f_ref > 0.0 && bc.is_frequency_dependent() {
            let mismatch = if let Some(fs) = freqs_hz.filter(|v| !v.is_empty()) {
                fs.iter().any(|&f| (f - bc.f_ref).abs() > 1e-6 * bc.f_ref)
            } else {
                (f_min - bc.f_ref).abs() > 1e-6 * bc.f_ref || (f_max - bc.f_ref).abs() > 1e-6 * bc.f_ref
            };
            if mismatch {
                warnings.push(DiagnosticWarning {
                    code: "sheet2d_f_ref_mismatch".into(),
                    severity: DiagnosticSeverity::Warning,
                    message: format!(
                        "sheet_2d specifies fixed f_ref={:.4e} Hz on a dispersive model while driven sweeps [{:.4e}..{:.4e}] Hz; holding constant sigma(f_ref) across the band (omit f_ref to evaluate sigma(f) at each sweep frequency)",
                        bc.f_ref, f_min, f_max
                    ),
                });
            }
        }
    }
}

fn build_driven_c_tot_and_dispersive_state(
    n: usize,
    pmat: &CCsr,
    c_tot_r_full: &RCsr,
    sheet_2d: &[crate::problem::Sheet2dBc],
    sheet_driven: Option<(CCsr, Vec<crate::ibc::DrivenSheet2dFacet>)>,
) -> (CCsr, Option<DispersiveSheet2dState>) {
    let mut c_bulk_full = if c_tot_r_full.nnz() > 0 { c_tot_r_full.to_complex() } else { CCsr::zeros(n, n) };
    let nred = pmat.ncols();
    let any_dispersive = sheet_2d.iter().any(|bc| bc.f_ref <= 0.0 && bc.is_frequency_dependent());
    let Some((c_sh_full, facets)) = sheet_driven else {
        let c_tot_red = if c_bulk_full.nnz() > 0 {
            femcore::periodic::congruence(pmat, &c_bulk_full)
        } else {
            CCsr::zeros(nred, nred)
        };
        return (c_tot_red, None);
    };
    if any_dispersive && !facets.is_empty() {
        let mut mask_coo = femcore::linalg::csr::CCoo::new(n, n);
        for fc in &facets {
            let nb = fc.bnd_dofs.len();
            let block = vec![c(1.0, 0.0); nb * nb];
            mask_coo.push_block(&fc.bnd_dofs, &fc.bnd_dofs, &block);
        }
        let mask_full = mask_coo.to_csr();
        let c_bulk_red = if c_bulk_full.nnz() > 0 {
            femcore::periodic::congruence(pmat, &c_bulk_full)
        } else {
            CCsr::zeros(nred, nred)
        };
        let sheet_mask_red = femcore::periodic::congruence(pmat, &mask_full);
        let c_sh_red =
            if c_sh_full.nnz() > 0 { femcore::periodic::congruence(pmat, &c_sh_full) } else { CCsr::zeros(nred, nred) };
        let c_tot_red =
            sheet_mask_red.scaled(c(0.0, 0.0)).add_scaled(&c_bulk_red, c(1.0, 0.0)).add_scaled(&c_sh_red, c(1.0, 0.0));
        let disp =
            DispersiveSheet2dState { pmat: pmat.clone(), c_bulk_red, sheet_mask_red, facets, c_series_aux_hat: None };
        (c_tot_red, Some(disp))
    } else {
        if c_sh_full.nnz() > 0 {
            c_bulk_full = c_bulk_full.add_scaled(&c_sh_full, c(1.0, 0.0));
        }
        let c_tot_red = if c_bulk_full.nnz() > 0 {
            femcore::periodic::congruence(pmat, &c_bulk_full)
        } else {
            CCsr::zeros(nred, nred)
        };
        (c_tot_red, None)
    }
}

pub struct DrivenAssembly {
    pub order: usize,
    pub n: usize,
    pub nred: usize,
    /// Number of bordered auxiliary scalar DOFs (one per waveport and multi-component series RLC `lumped_element`).
    pub n_aux: usize,
    pub ned: Ned3,
    pub red: femcore::periodic::Reduction,
    pub f_min: f64,
    pub f_max: f64,
    pub n_points: usize,
    pub freqs_hz: Option<Vec<f64>>,
    pub prom_tol: Option<f64>,
    pub max_hdm_solves: usize,
    pub strict_prom_tol: bool,
    pub seed_freqs_hz: Vec<f64>,
    pub store_fields_at: Vec<f64>,
    pub solver: String,
    pub auto_ams_fallback: bool,
    pub(crate) init_warnings: Vec<DiagnosticWarning>,
    pub(crate) ams_max_it_override: Option<usize>,
    pub blr_tol: f64,
    pub sweep_mode: String,
    pub aaa_tol: f64,
    pub d_ruiz: Vec<f64>,
    /// Affine operator terms $\hat{\mathbf{A}}_m = \mathbf{D} \mathbf{A}_m \mathbf{D}$ ($m = 0 \dots 3 + P_{\text{wave}} - 1$):
    /// `[K_tot, C_tot, M_tot, W_0, ..., W_{P_wave - 1}]` (size `n_sys() x n_sys()`).
    pub terms_hat: Vec<CCsr>,
    /// Optional reduced interior gradient / prolongation topology for `solver == "ams_fgmres"` (`order == 1` or `2`).
    pub ams_data: Option<DrivenAmsTopology>,
    pub ports: Vec<DrivenPortEntry>,
    pub lumped_ports: Vec<AssembledLumpedPort>,
    pub lumped_elements: Vec<AssembledLumpedElement>,
    pub lumped_port_sources: BTreeMap<String, LumpedPortSource>,
    pub has_radiation: bool,
    pub waveports: Vec<AssembledWavePort>,
    pub jj_ports: Vec<AssembledJjPort>,
    pub cell_sheet: Vec<Option<SheetCellKind>>,
    pub mu_inv: CellProp<C3>,
    pub mur_phys: CellProp<f64>,
    pub eps_phys_im: CellProp<[[f64; 3]; 3]>,
    pub sigma_phys: CellProp<[[f64; 3]; 3]>,
    pub has_conductive_loss: bool,
    pub pml_cells: Vec<bool>,
    pub pec_labels: Vec<i32>,
    pub surface_impedance: Vec<crate::problem::SurfaceImpedanceBc>,
    pub sheet_2d: Vec<crate::problem::Sheet2dBc>,
    pub imported_potential: Option<Vec<f64>>,
    pub temperature_field: Option<Vec<f64>>,
    pub has_loss: bool,
    pub has_sheets: bool,
    pub has_non_symmetric_sheets: bool,
    pub has_pml: bool,
    pub is_non_symmetric: bool,
    pub k_pml_red: CCsr,
    pub m_pml_red: CCsr,
    pub m_phys_red: RCsr,
    pub m_pml_phys_red: RCsr,
    /// Unstretched complex permittivity tensor per cell (scattered-field contrast, FR-36).
    pub eps_cells: CellProp<C3>,
    /// Scattered-field analytical excitations (FR-36).
    pub excitations: Vec<ExcitationSpec>,
    /// Floquet diffraction ports and the `(port, harmonic)` of every DtN term after the waveport terms (FR-36).
    pub floquet_ports: Vec<AssembledFloquetPort>,
    pub floquet_terms: Vec<(usize, usize)>,
    /// Power multiplier of the midplane symmetry (2 per mirror plane) for whole-structure powers and cross-sections.
    pub symmetry_factor: f64,
    /// Optional dispersive `sheet_2d` state when at least one `sheet_2d` omits `f_ref` on a dispersive model.
    pub(crate) dispersive_sheet2d: Option<DispersiveSheet2dState>,
    /// Dispersive `surface_impedance` descriptors corresponding to extra Gramian terms in `terms_hat`.
    pub dispersive_ibc_terms: Vec<SurfaceImpedanceBc>,
    /// Dispersive dielectric domain models and raw cell-subset terms corresponding to extra mass terms in `terms_hat`.
    pub domain_dispersions: BTreeMap<i32, DomainDispersion>,
    pub(crate) dispersive_domain_terms: Vec<DispersiveDomainTerm>,
    /// Frequency-dependent passive lumped terms (`TabulatedSParam` and mixed floating-RC `PiNetwork`) in `terms_hat`.
    pub(crate) freq_dep_lumped_terms: Vec<FreqDepLumpedTerm>,
    /// True when at least one `TabulatedSParam` `lumped_element` is present (disables Hermite PROM & CircuitRom).
    pub(crate) has_tabulated_sparam: bool,
    /// True when at least one non-polynomial frequency-dependent lumped term is present (disables static CircuitRom).
    pub(crate) has_freq_dep_lumped: bool,
}

impl DrivenAssembly {
    /// Total reduced system dimension including bordered auxiliary port / series-RLC scalar DOFs (`nred + n_aux`).
    #[inline]
    pub fn n_sys(&self) -> usize {
        self.nred + self.n_aux
    }

    pub(crate) fn is_sheet2d_dispersive_multi(&self, freqs_hz: &[f64]) -> bool {
        self.dispersive_sheet2d.is_some()
            && freqs_hz.windows(2).any(|w| (w[1] - w[0]).abs() > 1e-12 * w[0].abs().max(1.0))
    }

    pub(crate) fn c_tot_hat_at(&self, freq_hz: f64) -> Result<Option<CCsr>, String> {
        let Some(ref d) = self.dispersive_sheet2d else {
            return Ok(None);
        };
        let (c_sheet_full, _) = crate::ibc::eval_sheet2d_driven_c_full(self.n, &self.sheet_2d, &d.facets, freq_hz)?;
        let c_sheet_red = femcore::periodic::congruence(&d.pmat, &c_sheet_full);
        let c_tot_red = d
            .sheet_mask_red
            .scaled(c(0.0, 0.0))
            .add_scaled(&d.c_bulk_red, c(1.0, 0.0))
            .add_scaled(&c_sheet_red, c(1.0, 0.0));
        let unit_ruiz = self.d_ruiz[..self.nred].iter().all(|&v| v == 1.0);
        let mut c_tot_hat = if unit_ruiz { c_tot_red } else { scale_symmetric(&c_tot_red, &self.d_ruiz[..self.nred]) };
        if self.n_aux > 0 {
            c_tot_hat = pad_ccsr_to(&c_tot_hat, self.n_sys());
            if let Some(ref aux) = d.c_series_aux_hat {
                c_tot_hat = c_tot_hat.add_scaled(aux, c(1.0, 0.0));
            }
        }
        Ok(Some(c_tot_hat))
    }

    /// True when at least one waveport is an interior unilateral Huygens port.
    #[inline]
    pub fn has_interior_waveports(&self) -> bool {
        self.waveports.iter().any(|wp| wp.interior_huygens.is_some())
    }

    /// Evaluates the complex scalar coefficients $(\alpha_m(\omega), \alpha_m'(\omega), \alpha_m''(\omega))$
    /// for each term $\hat{\mathbf{A}}_m$, returning an error if a tabulated S-parameter conversion is singular.
    pub fn term_coeffs_checked(&self, omega: f64) -> Result<Vec<(C, C, C)>, String> {
        let k0 = omega / C0;
        let dk0 = 1.0 / C0;
        let ext_wp_cnt = self.waveports.iter().filter(|wp| wp.interior_huygens.is_none()).count();
        let mut out = Vec::with_capacity(
            3 + ext_wp_cnt
                + self.floquet_terms.len()
                + self.dispersive_ibc_terms.len()
                + self.dispersive_domain_terms.len()
                + self.freq_dep_lumped_terms.len(),
        );
        // Term 0: K_tot * 1
        out.push((c(1.0, 0.0), c(0.0, 0.0), c(0.0, 0.0)));
        // Term 1: C_tot * (i k_0)
        out.push((c(0.0, k0), c(0.0, dk0), c(0.0, 0.0)));
        // Term 2: M_tot * (-k_0^2)
        out.push((c(-k0 * k0, 0.0), c(-2.0 * k0 * dk0, 0.0), c(-2.0 * dk0 * dk0, 0.0)));
        // Terms 3..: W_w * (i beta_w(omega)) for exterior waveports (omitted when interior=true)
        for wp in &self.waveports {
            if wp.interior_huygens.is_some() {
                continue;
            }
            let (beta, dbeta, d2beta, _) = wp.beta_and_derivs_complex(omega);
            out.push((c(0.0, 1.0) * beta, c(0.0, 1.0) * dbeta, c(0.0, 1.0) * d2beta));
        }
        // Floquet DtN terms: c_h t_h^T * gamma_h(omega)
        for &(p, h) in &self.floquet_terms {
            out.push(self.floquet_ports[p].gamma(h, omega));
        }
        // Dispersive surface_impedance sheet terms: G_b * alpha_b(omega)
        for bc in &self.dispersive_ibc_terms {
            out.push(dispersive_ibc_alpha_and_derivs(bc, omega));
        }
        // Dispersive dielectric domain terms: M_dom * (-k_0^2 * (eps(omega) - eps_base))
        let w_c = c(omega, 0.0);
        for dt in &self.dispersive_domain_terms {
            let delta = dt.disp.eval_scalar(w_c) - dt.eps_base;
            let d1_eps = dt.disp.deriv_scalar(w_c);
            let d2_eps = dt.disp.d2eval_scalar(w_c);
            let alpha = delta.scale(-k0 * k0);
            let d1 = delta.scale(-2.0 * k0 * dk0) + d1_eps.scale(-k0 * k0);
            let d2 = delta.scale(-2.0 * dk0 * dk0) + d1_eps.scale(-4.0 * k0 * dk0) + d2_eps.scale(-k0 * k0);
            out.push((alpha, d1, d2));
        }
        // Frequency-dependent passive lumped terms: +i * omega * MU0 * Y(omega)
        for term in &self.freq_dep_lumped_terms {
            let el = &self.lumped_elements[term.elem_idx];
            let eval_alpha = |omega_val: f64| -> Result<C, String> {
                let y = match el.bc.topology {
                    LumpedElementTopology::PiNetwork => single_pi_floating_shunt_y(&el.bc, omega_val),
                    LumpedElementTopology::TabulatedSParam => {
                        let net = el
                            .bc
                            .effective_touchstone()
                            .ok_or_else(|| format!("lumped_element '{}' has no Touchstone network", el.bc.name))?;
                        let f_hz = omega_val / (2.0 * PI);
                        match term.kind {
                            FreqDepLumpedKind::OnePort => net.y11_at(f_hz).map_err(|e| e.to_string())?,
                            FreqDepLumpedKind::TwoPortRecip(idx) => {
                                let y = net.y_matrix_at(f_hz).map_err(|e| e.to_string())?;
                                let y01 = (y[0][1] + y[1][0]).scale(0.5);
                                match idx {
                                    0 => y[0][0] + y01,
                                    1 => y[1][1] + y01,
                                    _ => -y01,
                                }
                            }
                            FreqDepLumpedKind::TwoPortNonRecip(r, col) => {
                                let y = net.y_matrix_at(f_hz).map_err(|e| e.to_string())?;
                                y[r][col]
                            }
                        }
                    }
                    LumpedElementTopology::Parallel | LumpedElementTopology::Series => c(0.0, 0.0),
                };
                Ok(c(0.0, omega_val * MU0) * y)
            };
            let a0 = eval_alpha(omega)?;
            if el.bc.topology == LumpedElementTopology::PiNetwork {
                let h = 1e-4 * omega.abs().max(1.0);
                let ap = eval_alpha(omega + h)?;
                let am = eval_alpha((omega - h).max(1e-12))?;
                let d1 = (ap - am) / (2.0 * h);
                let d2 = (ap - a0 * 2.0 + am) / (h * h);
                out.push((a0, d1, d2));
            } else {
                out.push((a0, c(0.0, 0.0), c(0.0, 0.0)));
            }
        }
        Ok(out)
    }

    /// Evaluates the complex scalar coefficients $(\alpha_m(\omega), \alpha_m'(\omega), \alpha_m''(\omega))$ for each term $\hat{\mathbf{A}}_m$.
    pub fn term_coeffs(&self, omega: f64) -> Vec<(C, C, C)> {
        self.term_coeffs_checked(omega).unwrap_or_default()
    }

    pub(crate) fn effective_eps_im_at(&self, cell_labels: &[i32], freq_hz: f64) -> Option<CellProp<[[f64; 3]; 3]>> {
        if self.domain_dispersions.is_empty() && !self.has_conductive_loss {
            return None;
        }
        let omega = 2.0 * PI * freq_hz.max(1.0);
        let w_c = c(omega, 0.0);
        let omega_eps0 = omega * crate::ibc::EPS0;
        let mut override_im: BTreeMap<i32, [[f64; 3]; 3]> = BTreeMap::new();
        for (&dom, disp) in &self.domain_dispersions {
            let t = disp.eval_tensor(w_c);
            let mut im = [[0.0_f64; 3]; 3];
            for a in 0..3 {
                for b in 0..3 {
                    im[a][b] = (-t[a][b].im).max(0.0);
                }
            }
            override_im.insert(dom, im);
        }
        let cells: Vec<[[f64; 3]; 3]> = cell_labels
            .iter()
            .enumerate()
            .map(|(ci, dom)| {
                let mut im =
                    override_im.get(dom).copied().unwrap_or_else(|| *self.eps_phys_im.get_cell(cell_labels, ci));
                if self.has_conductive_loss {
                    let sig = self.sigma_phys.get_cell(cell_labels, ci);
                    for a in 0..3 {
                        for b in 0..3 {
                            im[a][b] += sig[a][b] / omega_eps0;
                        }
                    }
                }
                im
            })
            .collect();
        Some(CellProp::from_cells(cells))
    }

    /// Assembles the full equilibrated matrix $\hat{\mathbf{A}}(\omega) = \sum_m \alpha_m(\omega) \hat{\mathbf{A}}_m$
    /// on the fixed union CSR sparsity pattern of all non-empty affine terms (preserving explicit zeros so
    /// `DirectSolver::update_matrix` can reuse its symbolic LU factorization across every anchor frequency).
    pub fn assemble_matrix_at(&self, omega: f64) -> CCsr {
        self.assemble_matrix_at_with_c(omega, None)
    }

    pub(crate) fn assemble_matrix_at_with_c_checked(
        &self,
        omega: f64,
        c_override: Option<&CCsr>,
    ) -> Result<CCsr, String> {
        let coeffs = self.term_coeffs_checked(omega)?;
        let mut mat = self.terms_hat[0].scaled(coeffs[0].0);
        for (m, &(alpha, _, _)) in coeffs.iter().enumerate().skip(1) {
            let term = if m == 1 { c_override.unwrap_or(&self.terms_hat[1]) } else { &self.terms_hat[m] };
            if term.nnz() > 0 {
                mat = mat.add_scaled(term, alpha);
            }
        }
        Ok(mat)
    }

    pub(crate) fn assemble_matrix_at_with_c(&self, omega: f64, c_override: Option<&CCsr>) -> CCsr {
        let coeffs = self.term_coeffs(omega);
        let mut mat = self.terms_hat[0].scaled(coeffs[0].0);
        for (m, &(alpha, _, _)) in coeffs.iter().enumerate().skip(1) {
            let term = if m == 1 { c_override.unwrap_or(&self.terms_hat[1]) } else { &self.terms_hat[m] };
            if term.nnz() > 0 {
                mat = mat.add_scaled(term, alpha);
            }
        }
        mat
    }

    /// Computes $\mathbf{y} = \hat{\mathbf{A}}'(\omega) \mathbf{x}$ or $\hat{\mathbf{A}}''(\omega) \mathbf{x}$.
    pub fn apply_matrix_deriv(&self, omega: f64, order_deriv: usize, x: &[C]) -> Vec<C> {
        let coeffs = self.term_coeffs(omega);
        let mut out = vec![c(0.0, 0.0); self.n_sys()];
        for (m, &(_, d1, d2)) in coeffs.iter().enumerate() {
            let coeff = if order_deriv == 1 { d1 } else { d2 };
            if (coeff.re == 0.0 && coeff.im == 0.0) || self.terms_hat[m].nnz() == 0 {
                continue;
            }
            let mx = self.terms_hat[m].matvec(x);
            for (yi, &mxi) in out.iter_mut().zip(&mx) {
                *yi += coeff * mxi;
            }
        }
        out
    }
}

impl PromOperator for DrivenAssembly {
    fn n_dofs(&self) -> usize {
        self.n_sys()
    }

    fn n_ports(&self) -> usize {
        self.ports.len()
    }

    fn terms_hat(&self) -> &[CCsr] {
        &self.terms_hat
    }

    fn term_coeffs(&self, omega: f64) -> Vec<(C, C, C)> {
        DrivenAssembly::term_coeffs(self, omega)
    }

    fn d_ruiz(&self) -> &[f64] {
        &self.d_ruiz
    }

    fn port_b_hat(&self, port: usize) -> Vec<C> {
        self.ports[port].drive_hat()
    }

    fn port_b_recv_hat(&self, port: usize) -> Option<Vec<C>> {
        if self.floquet_ports.is_empty() {
            None
        } else {
            Some(match &self.ports[port].c_hat {
                Some((_, r)) => r.clone(),
                None => self.ports[port].b_hat.iter().map(|&b| c(b, 0.0)).collect(),
            })
        }
    }

    fn port_gamma(&self, port: usize, omega: f64) -> (C, C, C) {
        let (_, g0, g1, g2) = self.ports[port].excitation_coeffs_complex(omega, &self.waveports, &self.floquet_ports);
        (g0, g1, g2)
    }

    fn is_symmetric(&self) -> bool {
        !self.is_non_symmetric && !self.has_non_symmetric_sheets && self.floquet_ports.is_empty()
    }
}

fn is_c3_real_part_spd(t: &C3) -> bool {
    let r00 = t[0][0].re;
    let r11 = t[1][1].re;
    let r22 = t[2][2].re;
    let r01 = 0.5 * (t[0][1].re + t[1][0].re);
    let r02 = 0.5 * (t[0][2].re + t[2][0].re);
    let r12 = 0.5 * (t[1][2].re + t[2][1].re);
    if !(r00.is_finite() && r11.is_finite() && r22.is_finite() && r01.is_finite() && r02.is_finite() && r12.is_finite())
    {
        return false;
    }
    if r00 <= 0.0 {
        return false;
    }
    let det2 = r00 * r11 - r01 * r01;
    if det2 <= 0.0 {
        return false;
    }
    let det3 = r00 * (r11 * r22 - r12 * r12) - r01 * (r01 * r22 - r12 * r02) + r02 * (r01 * r12 - r11 * r02);
    det3 > 0.0
}

/// EGM-safe gating for resolving `solver == "auto"` to `"ams_fgmres"` in 3D driven solves (`G8-1`):
/// requires 3D, `free > 50_000`, electrically compact domain (`<= 3.0` wavelengths at `f_max`),
/// no periodic BCs, no `diffraction_port`, symmetric materials/sheets,
/// and positive-definite `Re(eps_r) > 0` and `Re(mu_r) > 0`.
pub(crate) fn should_auto_select_ams_fgmres(
    dim: usize,
    free_dofs: usize,
    problem: &Problem,
    is_non_symmetric: bool,
    eps_cells: &CellProp<C3>,
    mu_inv_cells: &CellProp<C3>,
    mur_phys: &CellProp<f64>,
    max_extent_m: f64,
    f_max: f64,
) -> bool {
    let mut max_eps_re = 0.0_f64;
    eps_cells.any(|t| {
        max_eps_re = max_eps_re.max(t[0][0].re.max(t[1][1].re).max(t[2][2].re));
        false
    });
    let mut max_mu_re = 0.0_f64;
    mur_phys.any(|&m| {
        max_mu_re = max_mu_re.max(m);
        false
    });
    let n_max = (max_eps_re * max_mu_re).max(1.0).sqrt();
    let electrical_wavelengths = max_extent_m * n_max * f_max / C0;

    dim == 3
        && free_dofs > 50_000
        && max_extent_m.is_finite()
        && max_extent_m >= 0.0
        && f_max.is_finite()
        && f_max > 0.0
        && electrical_wavelengths.is_finite()
        && (0.02..=3.0).contains(&electrical_wavelengths)
        && problem.periodic.is_empty()
        && problem.diffraction_ports.is_empty()
        && !problem.lumped_elements.iter().any(lumped_element_needs_series_border)
        && !problem.lumped_elements.iter().any(|e| e.topology == LumpedElementTopology::TabulatedSParam)
        && !is_non_symmetric
        && !mur_phys.any(|&m| !m.is_finite() || m <= 0.0)
        && !eps_cells.any(|t| !is_c3_real_part_spd(t))
        && !mu_inv_cells.any(|t| !is_c3_real_part_spd(t))
}

pub(crate) fn collect_weak_contact_warnings(
    lumped_ports: &[AssembledLumpedPort],
    warnings: &mut Vec<DiagnosticWarning>,
) {
    for lp in lumped_ports {
        let full_norm = lp.b_full.iter().map(|v| v * v).sum::<f64>().sqrt();
        let red_norm = lp.b_red.iter().map(|v| v * v).sum::<f64>().sqrt();
        if full_norm > 0.0 && (red_norm / full_norm) < 0.05 {
            warnings.push(DiagnosticWarning {
                code: "lumped_port_weak_contact".into(),
                severity: DiagnosticSeverity::Warning,
                message: format!(
                    "lumped_port '{}' lost >95% of its terminal functional after PEC elimination (||b_red||/||b_full|| = {:.3e}); check whether the port face touches a trace rim or lies along a PEC edge",
                    lp.bc.name,
                    red_norm / full_norm
                ),
            });
        }
    }
}

fn format_ams_failure(prefix: &str, st: &femcore::linalg::ams::AmsFgmresStats) -> String {
    let stag = if st.stagnated { " [stagnated]" } else { "" };
    let rsn = st.reason.map(|r| format!(", reason={r}")).unwrap_or_default();
    format!(
        "{prefix} after {} total iterations (max relative residual {:.3e}{stag}{rsn})",
        st.total_iterations, st.max_relative_residual
    )
}

/// Assembles Stage 1 (`DrivenAssembly`) for a 3D `Study::Driven` problem.
pub fn assemble_emw_driven(mesh: &Discretisation, problem: &Problem) -> Result<DrivenAssembly, String> {
    if mesh.dim != 3 {
        return Err("the driven study of EM waves needs a 3D mesh".into());
    }
    let Study::Driven {
        f_min: study_f_min,
        f_max: study_f_max,
        n_points: study_n_points,
        freqs_hz,
        prom_tol,
        max_hdm_solves,
        strict_prom_tol,
        seed_freqs_hz,
        store_fields_at,
        solver,
        blr_tol,
        sweep_mode,
        aaa_tol,
    } = problem.study.clone()
    else {
        return Err("assemble_emw_driven requires a Driven study".into());
    };
    if !crate::problem::DRIVEN_SWEEP_MODE_CHOICES.contains(&sweep_mode.as_str()) {
        return Err(format!("driven study: unknown sweep_mode '{sweep_mode}'"));
    }
    if !aaa_tol.is_finite() || aaa_tol <= 0.0 {
        return Err(format!("driven study requires finite aaa_tol > 0 (got {aaa_tol})"));
    }
    let (f_min, f_max, n_points) = if let Some(fs) = freqs_hz.as_ref().filter(|v| !v.is_empty()) {
        (fs[0], fs[fs.len() - 1], fs.len())
    } else {
        (study_f_min, study_f_max, study_n_points)
    };
    if problem.lumped_ports.is_empty()
        && problem.waveports.is_empty()
        && problem.diffraction_ports.is_empty()
        && problem.excitations.is_empty()
    {
        return Err("driven study requires at least one 'lumped_port', 'waveport' or 'diffraction_port' boundary condition, or a scattered-field excitation".into());
    }
    validate_port_contacts_3d(mesh, problem)?;
    let order = if problem.order == 1 { 1 } else { 2 };
    let mats = MixedCellMaterials::from_simplex_3d(mesh, problem)?;
    let f0 = 0.5 * (f_min + f_max);
    let has_disp_loss = problem.domain_dispersions.values().any(|d| {
        (-d.eval_scalar(c(2.0 * PI * f_min, 0.0)).im) > 1e-15 || (-d.eval_scalar(c(2.0 * PI * f_max, 0.0)).im) > 1e-15
    });
    let has_loss = problem.has_loss() || mats.has_lossy_permittivity() || has_disp_loss;
    let has_non_recip_sparam = problem_has_non_recip_sparam(&problem.lumped_elements);
    let mut is_non_symmetric = mats.is_non_symmetric || has_non_recip_sparam;
    if solver == "ams_fgmres" && problem.lumped_elements.iter().any(lumped_element_needs_series_border) {
        return Err(
            "driven solver 'ams_fgmres' cannot be used with multi-component series lumped_element RLC branches; use 'auto', 'direct', 'lblt', or 'blr'"
                .into(),
        );
    }
    if is_non_symmetric && solver == "lblt" {
        return Err(
            "driven solver 'lblt' cannot be used with non-symmetric or gyrotropic material tensors or non-reciprocal networks (A != A^T); use 'auto', 'direct', 'blr', or 'ams_fgmres'"
                .into(),
        );
    }

    let mut matches = vec![];
    for p in &problem.periodic {
        matches.push(femcore::periodic::match_vertices(mesh, p)?);
    }
    let vkey = vertex_keys(mesh, &matches);
    let ned = Ned3::new(mesh, order, vkey);
    let n = ned.n_dofs();

    let has_sheets = !problem.pec.is_empty()
        || !problem.surface_impedance.is_empty()
        || !problem.lumped_jj.is_empty()
        || !problem.sheet_2d.is_empty();
    let mut has_non_symmetric_sheets = false;
    let mut sheet_driven: Option<(CCsr, Vec<crate::ibc::DrivenSheet2dFacet>)> = None;
    let mut ibc_jj = if has_sheets {
        let mut ij = assemble_ibc_and_jj_3d_driven(
            mesh,
            &ned,
            &problem.pec,
            &problem.surface_impedance,
            &problem.lumped_jj,
            f0,
        )?;
        if !problem.sheet_2d.is_empty() {
            let (c_sh, facets, non_sym) = crate::ibc::assemble_sheet2d_driven_3d_with_temp(
                mesh,
                &ned,
                &problem.pec,
                &problem.sheet_2d,
                problem.imported_potential.as_deref(),
                problem.sheet2d_temperature(),
                problem.cell_temperatures.as_deref(),
                f0,
                &mut ij,
            )?;
            has_non_symmetric_sheets = non_sym;
            sheet_driven = Some((c_sh, facets));
        }
        Some(ij)
    } else {
        None
    };
    is_non_symmetric = is_non_symmetric || has_non_symmetric_sheets;
    if (is_non_symmetric || !problem.diffraction_ports.is_empty()) && solver == "lblt" {
        return Err(
            "driven solver 'lblt' cannot be used with non-symmetric or gyrotropic material tensors, Hall sheets, or Floquet diffraction ports (A != A^T); use 'auto', 'direct', 'blr', 'mixed', or 'ams_fgmres'"
                .into(),
        );
    }
    // Exterior PEC walls exclude periodic, pmc, surface_impedance, sheet_2d, lumped_jj, lumped_port, waveport, and diffraction_port boundaries
    let exterior = mesh.exterior_facets();
    let periodic_labels: Vec<i32> =
        problem.periodic.iter().flat_map(|p| p.source.iter().chain(p.dest.iter()).copied()).collect();
    let ibc_labels: Vec<i32> = problem
        .surface_impedance
        .iter()
        .flat_map(|b| b.labels.iter().copied())
        .chain(problem.sheet_2d.iter().flat_map(|b| b.labels.iter().copied()))
        .collect();
    let jj_labels: Vec<i32> = problem.lumped_jj.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let lp_labels: Vec<i32> = problem.lumped_ports.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let le_labels: Vec<i32> = problem.lumped_elements.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let wp_labels: Vec<i32> = problem
        .waveports
        .iter()
        .flat_map(|b| b.labels.iter().copied())
        .chain(problem.diffraction_ports.iter().flat_map(|b| b.labels.iter().copied()))
        .collect();

    let (sym_pec, sym_pmc) = symmetry_facet_flags(mesh, problem.symmetry)?;
    let mut fixed_set = BTreeSet::new();
    let mut ext_pec_verts = BTreeSet::new();
    let mut cond_verts = BTreeSet::new();
    let mut cond_dsu_edges: Vec<(usize, usize)> = Vec::new();
    let mut default_pec_facets = 0usize;
    for f in 0..mesh.n_facets() {
        let label = mesh.facet_labels[f];
        if exterior[f]
            && !periodic_labels.contains(&label)
            && (sym_pec[f]
                || (!problem.pmc.contains(&label)
                    && !sym_pmc[f]
                    && !ibc_labels.contains(&label)
                    && !jj_labels.contains(&label)
                    && !lp_labels.contains(&label)
                    && !le_labels.contains(&label)
                    && !wp_labels.contains(&label)
                    && !problem.radiation.contains(&label)))
        {
            if !sym_pec[f] && !problem.pec.contains(&label) {
                default_pec_facets += 1;
            }
            let fv = mesh.facet(f);
            for d in ned.boundary_dofs(mesh, [fv[0], fv[1], fv[2]]) {
                fixed_set.insert(d);
            }
            for &v in fv {
                ext_pec_verts.insert(v as usize);
            }
        }
    }
    if let Some(ref ij) = ibc_jj {
        for &fv in &ij.pec_tris {
            for d in ned.boundary_dofs(mesh, fv) {
                fixed_set.insert(d);
            }
            for v in fv {
                cond_verts.insert(v as usize);
            }
            for (a, b) in [(fv[0], fv[1]), (fv[1], fv[2]), (fv[0], fv[2])] {
                cond_dsu_edges.push((a as usize, b as usize));
            }
        }
    }

    let fixed: Vec<usize> = fixed_set.into_iter().collect();
    let mut relations = vec![];
    for (p, mt) in problem.periodic.iter().zip(&matches) {
        relations.extend(ned_relations(mesh, &ned, mt, p.phase)?);
    }
    let red = femcore::periodic::Reduction::build(n, &relations, &fixed);
    let pmat = red.prolong();
    let nred = red.n_reduced();
    if nred == 0 {
        return Err("driven study has no free degrees of freedom after PEC constraints".into());
    }

    let mut init_warnings: Vec<DiagnosticWarning> = Vec::new();
    if default_pec_facets > 0 {
        init_warnings.push(DiagnosticWarning {
            code: "unassigned_outer_faces_pec".into(),
            severity: DiagnosticSeverity::Info,
            message: format!(
                "{default_pec_facets} unassigned exterior facet(s) defaulted to PEC; assign radiation, pml, pmc, or port boundaries explicitly if open boundaries are intended"
            ),
        });
    }
    collect_sheet2d_fref_warnings(&problem.sheet_2d, freqs_hz.as_ref(), f_min, f_max, &mut init_warnings);
    init_warnings.extend(crate::ibc::check_surface_impedance_asymmetric_3d(
        mesh,
        &problem.surface_impedance,
        &problem.pec,
        mats.eps_0.as_ref(),
    ));
    let mut auto_ams_fallback = false;
    let mut solver = solver;
    let (lo, hi) = mesh.bbox();
    let max_extent_m = (hi[0] - lo[0]).max(hi[1] - lo[1]).max(hi[2] - lo[2]).max(0.0);
    if solver == "auto"
        && should_auto_select_ams_fgmres(
            mesh.dim,
            nred,
            problem,
            is_non_symmetric,
            &mats.eps_0,
            &mats.mu_inv_0,
            &mats.mur_phys,
            max_extent_m,
            f_max,
        )
    {
        solver = "ams_fgmres".to_string();
        auto_ams_fallback = true;
    }

    let pml_table = EmPmlTable::from_simplex(mesh, &problem.materials, f0, false, solver == "ams_fgmres");
    if !pml_table.inactive_domains.is_empty() {
        return Err(format!(
            "pml domain(s) {:?} have no active absorbing directions (set x/y/z or coord='spherical'/'cylindrical')",
            pml_table.inactive_domains
        ));
    }
    let pml_cells = pml_table.pml_cells_mask();
    let has_pml = pml_table.has_any();
    let (k, m, pre_pml) = if has_pml {
        let (k, m, kp, mp, m_ph, m_pm_u) = assemble_maxwell_with_pml_split_ref(
            mesh,
            &ned,
            mats.eps_0.as_ref(),
            mats.mu_inv_0.as_ref(),
            mats.eps_phys_re.as_ref(),
            &pml_table,
        );
        (k, m, Some((kp, mp, m_ph, m_pm_u)))
    } else {
        let (k, m) = assemble_maxwell_with_pml_ref(mesh, &ned, mats.eps_0.as_ref(), mats.mu_inv_0.as_ref(), None);
        (k, m, None)
    };

    let mut lumped_ports = assemble_lumped_ports_3d(mesh, &ned, &problem.pec, &problem.lumped_ports)?;
    let mut lumped_elements = assemble_lumped_elements_3d(mesh, &ned, &problem.pec, &problem.lumped_elements)?;
    let c_rad_full = assemble_radiation_abc_3d_ref(
        mesh,
        &ned,
        &problem.pec,
        &problem.radiation,
        mats.eps_phys_re.as_ref(),
        mats.mur_phys.as_ref(),
    )?;
    let fixed_bset: BTreeSet<usize> = fixed.iter().copied().collect();
    let mut waveports = assemble_waveports_3d_complex_ref(
        mesh,
        &ned,
        &problem.pec,
        &problem.pmc,
        &problem.surface_impedance,
        &problem.waveports,
        &problem.radiation,
        mats.eps_phys_re.as_ref(),
        mats.mur_phys.as_ref(),
        mats.eps_0.as_ref(),
        mats.mu_inv_0.as_ref(),
        has_pml.then_some(&pml_table),
        Some(&fixed_bset),
        f_min,
        f_max,
    )?;
    let periodic_shifts: Vec<([f64; 3], f64)> = matches
        .iter()
        .zip(&problem.periodic)
        .map(|(m, p)| {
            let s = |k: usize| m.shift.get(k).copied().unwrap_or(0.0);
            ([s(0), s(1), s(2)], p.phase)
        })
        .collect();
    let floquet_ports = assemble_floquet_ports_3d_ref(
        mesh,
        &ned,
        &problem.diffraction_ports,
        &problem.pec,
        &periodic_shifts,
        mats.eps_phys_re.as_ref(),
        mats.eps_phys_im.as_ref(),
        mats.mur_phys.as_ref(),
        f_max,
    )?;

    let mut k_tot_full = k;
    let mut m_tot_full = m;
    let mut c_tot_r_full = RCsr::zeros(n, n);

    let (jj_ports, cell_sheet, dispersive_ibc_grams) = if let Some(ref mut ij) = ibc_jj {
        if ij.k_ibc_full.nnz() > 0 {
            k_tot_full = k_tot_full.add_scaled(&ij.k_ibc_full.to_complex(), c(1.0, 0.0));
        }
        if ij.k_jj_full.nnz() > 0 {
            k_tot_full = k_tot_full.add_scaled(&ij.k_jj_full.to_complex(), c(1.0, 0.0));
        }
        if ij.m_jj_full.nnz() > 0 {
            m_tot_full = m_tot_full.add_scaled(&ij.m_jj_full.to_complex(), c(1.0, 0.0));
        }
        if ij.c_ibc_full.nnz() > 0 {
            c_tot_r_full = c_tot_r_full.add_scaled(&ij.c_ibc_full, 1.0);
        }
        init_warnings.extend(ij.diag_warnings.iter().cloned());
        for port in &mut ij.jj_ports {
            port.b_red = reduce_real_vec(&red, &port.b_full);
            port.k_jj_red = reduce_real_csr(&red, &pmat, &port.k_jj_red);
            port.m_jj_red = reduce_real_csr(&red, &pmat, &port.m_jj_red);
        }
        (
            std::mem::take(&mut ij.jj_ports),
            std::mem::take(&mut ij.cell_sheet),
            std::mem::take(&mut ij.dispersive_ibc_grams),
        )
    } else {
        (Vec::new(), vec![None; mesh.n_cells()], Vec::new())
    };

    for lp in &mut lumped_ports {
        lp.b_red = reduce_real_vec(&red, &lp.b_full);
        if lp.c_port_full.nnz() > 0 {
            c_tot_r_full = c_tot_r_full.add_scaled(&lp.c_port_full, 1.0);
        }
    }
    collect_weak_contact_warnings(&lumped_ports, &mut init_warnings);
    if !lumped_elements.is_empty() {
        let (kr, cr, mr) = assemble_lumped_elements_driven_kcm(n, &red, &mut lumped_elements);
        if kr.nnz() > 0 {
            k_tot_full = k_tot_full.add_scaled(&kr.to_complex(), c(1.0, 0.0));
        }
        if cr.nnz() > 0 {
            c_tot_r_full = c_tot_r_full.add_scaled(&cr, 1.0);
        }
        if mr.nnz() > 0 {
            m_tot_full = m_tot_full.add_scaled(&mr.to_complex(), c(1.0, 0.0));
        }
    }
    if c_rad_full.nnz() > 0 {
        c_tot_r_full = c_tot_r_full.add_scaled(&c_rad_full, 1.0);
    }
    let c_sigma_full = crate::cavity::assemble_sigma_damp_simplex(mesh, &ned, &problem.materials, &pml_cells);
    if c_sigma_full.nnz() > 0 {
        c_tot_r_full = c_tot_r_full.add_scaled(&c_sigma_full, 1.0);
    }
    let sigma_phys = crate::cavity::domain_sigma_prop(&mesh.cell_labels, &problem.materials);
    let has_conductive_loss = problem.materials.has_conductive_loss();
    for wp in &mut waveports {
        if wp.interior_huygens.is_none() {
            if let Some(ref b_c_full) = wp.b_complex_full {
                wp.b_complex_red = Some(reduce_complex_vec_t(&red, b_c_full));
            } else {
                wp.b_red = reduce_real_vec(&red, &wp.b_full);
            }
        }
    }

    let k_tot_red = femcore::periodic::congruence(&pmat, &k_tot_full);
    let m_tot_red = femcore::periodic::congruence(&pmat, &m_tot_full);
    let (c_tot_red, mut dispersive_sheet2d) =
        build_driven_c_tot_and_dispersive_state(n, &pmat, &c_tot_r_full, &problem.sheet_2d, sheet_driven);

    // Compute iterative symmetric Ruiz diagonal equilibration at midband omega_mid (skipped for `ams_fgmres`)
    let allow_bordering = solver != "ams_fgmres";
    let (mut n_aux, mut d_ruiz, mut terms_hat, mut ports, mut c_series_aux_hat) = equilibrate_driven_system(
        &red,
        n,
        nred,
        f0,
        &k_tot_red,
        &c_tot_red,
        &m_tot_red,
        &lumped_ports,
        &waveports,
        &lumped_elements,
        solver == "ams_fgmres",
        allow_bordering,
    );
    let floquet_terms =
        append_floquet_terms(&red, n, nred, nred + n_aux, &d_ruiz, &floquet_ports, f_max, &mut terms_hat, &mut ports);
    let dispersive_ibc_terms =
        append_dispersive_ibc_terms(&pmat, &d_ruiz, &dispersive_ibc_grams, &problem.surface_impedance, &mut terms_hat);
    let disp_dom_raw = if problem.domain_dispersions.is_empty() {
        Vec::new()
    } else {
        let zero_c3 = [[c(0.0, 0.0); 3]; 3];
        build_dispersive_domain_terms_raw(
            &mesh.cell_labels,
            &pml_cells,
            &mats.eps_0,
            &problem.domain_dispersions,
            |dom, proj| {
                crate::qnm::assemble_cell_subset_red(mesh, &ned, &pmat, 1, &|_| proj, &|_| zero_c3, &|ci| {
                    !pml_cells[ci] && mesh.cell_labels[ci] == dom
                })
            },
        )
    };
    let dispersive_domain_terms = append_dispersive_domain_terms(&d_ruiz, &disp_dom_raw, &mut terms_hat);
    let (freq_dep_lumped_terms, has_tabulated_sparam) =
        append_freq_dep_lumped_terms(nred, &d_ruiz, &lumped_elements, &mut terms_hat);
    let has_freq_dep_lumped = !freq_dep_lumped_terms.is_empty();
    let symmetry_factor = problem.symmetry.power_factor();
    let has_radiation = !problem.radiation.is_empty();
    let lumped_port_sources = problem.lumped_port_sources.clone();

    let ams_data = if solver == "ams_fgmres" && problem.periodic.is_empty() {
        let nv = mesh.n_points();
        let mut pec_vertex = ext_pec_verts.clone();
        let mut node_rel = Vec::new();
        if !cond_verts.is_empty() {
            let mut parent: Vec<usize> = (0..nv).collect();
            let find = |p: &mut [usize], mut i: usize| -> usize {
                while p[i] != i {
                    p[i] = p[p[i]];
                    i = p[i];
                }
                i
            };
            for &(a, b) in &cond_dsu_edges {
                let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
                if ra != rb {
                    let (lo, hi) = (ra.min(rb), ra.max(rb));
                    parent[hi] = lo;
                }
            }
            let mut comp_touches_ext = BTreeSet::new();
            for &v in &cond_verts {
                if ext_pec_verts.contains(&v) {
                    comp_touches_ext.insert(find(&mut parent, v));
                }
            }
            for &v in &cond_verts {
                let root = find(&mut parent, v);
                if comp_touches_ext.contains(&root) {
                    pec_vertex.insert(v);
                } else if v != root {
                    node_rel.push((v, root, c(1.0, 0.0)));
                }
            }
        }
        let mut node_fixed: Vec<usize> = pec_vertex.into_iter().collect();
        if node_fixed.is_empty() && nv > 0 {
            node_fixed.push(0);
        }
        let nred_nodes = femcore::periodic::Reduction::build(nv, &node_rel, &node_fixed);
        let nn_p1 = nred_nodes.n_reduced();
        if nn_p1 == 0 {
            None
        } else if order == 1 {
            let g_full = gradient_full(mesh, &ned);
            let g_nodes = femcore::linalg::amg_elastic::spmm(&g_full, &nred_nodes.prolong().real_part());
            let (mut indptr, mut indices, mut data) = (vec![0usize], Vec::new(), Vec::new());
            let mut edge_vecs = Vec::with_capacity(nred);
            let edges = mesh.edges();
            for &r in &red.roots {
                for q in g_nodes.indptr()[r]..g_nodes.indptr()[r + 1] {
                    indices.push(g_nodes.indices()[q] as usize);
                    data.push(g_nodes.values()[q]);
                }
                indptr.push(indices.len());
                let (a, b) = edges[r];
                let (lo, hi) = if (ned.vkey[a as usize], a) < (ned.vkey[b as usize], b) { (a, b) } else { (b, a) };
                let plo = mesh.point(lo as usize);
                let phi = mesh.point(hi as usize);
                edge_vecs.push([phi[0] - plo[0], phi[1] - plo[1], phi[2] - plo[2]]);
            }
            let g_red = RCsr::from_raw(nred, nn_p1, indptr, indices, data);
            Some(DrivenAmsTopology::P1 { g_red, edge_vecs })
        } else {
            let mut red_of_full = vec![None; n];
            for (red_idx, &full_dof) in red.roots.iter().enumerate() {
                red_of_full[full_dof] = Some(red_idx);
            }
            let mut free_edges = Vec::new();
            for e in 0..ned.n_edges {
                if let Some(row_p2) = red_of_full[2 * e] {
                    free_edges.push((e, row_p2));
                }
            }
            if free_edges.is_empty() {
                None
            } else {
                let ne_p1 = free_edges.len();
                let p_nodes_p1 = nred_nodes.prolong().real_part();
                let vert_col: Vec<Option<usize>> =
                    (0..nv).map(|v| p_nodes_p1.row(v).0.first().map(|&col| col as usize)).collect();
                let mut coo_p = Coo::new(nred, ne_p1);
                let mut coo_g1 = Coo::new(ne_p1, nn_p1);
                let mut free_bubbles = Vec::new();
                for e in 0..ned.n_edges {
                    if let Some(row_bub) = red_of_full[2 * e + 1] {
                        free_bubbles.push(row_bub);
                    }
                }
                let nn_p2 = nn_p1 + free_bubbles.len();
                let mut coo_g2 = Coo::new(nred, nn_p2);
                let mut edge_vectors = Vec::with_capacity(ne_p1);
                let edges = mesh.edges();
                for (col_e, &(e, row_p2)) in free_edges.iter().enumerate() {
                    coo_p.push(row_p2, col_e, 1.0);
                    let (a, b) = edges[e];
                    let (lo, hi) = if (ned.vkey[a as usize], a) < (ned.vkey[b as usize], b) { (a, b) } else { (b, a) };
                    let (c_hi_opt, c_lo_opt) = (vert_col[hi as usize], vert_col[lo as usize]);
                    if c_hi_opt != c_lo_opt {
                        if let Some(c_hi) = c_hi_opt {
                            coo_g1.push(col_e, c_hi, 1.0);
                            coo_g2.push(row_p2, c_hi, 1.0);
                        }
                        if let Some(c_lo) = c_lo_opt {
                            coo_g1.push(col_e, c_lo, -1.0);
                            coo_g2.push(row_p2, c_lo, -1.0);
                        }
                    }
                    let plo = mesh.point(lo as usize);
                    let phi = mesh.point(hi as usize);
                    edge_vectors.push([phi[0] - plo[0], phi[1] - plo[1], phi[2] - plo[2]]);
                }
                for (bub_idx, &row_bub) in free_bubbles.iter().enumerate() {
                    coo_g2.push(row_bub, nn_p1 + bub_idx, 1.0);
                }
                let mut blocks = Vec::with_capacity(ned.n_edges + ned.n_faces);
                for e in 0..ned.n_edges {
                    let blk: Vec<usize> = [red_of_full[2 * e], red_of_full[2 * e + 1]].into_iter().flatten().collect();
                    if !blk.is_empty() {
                        blocks.push(blk);
                    }
                }
                for f in 0..ned.n_faces {
                    let base = 2 * ned.n_edges + 2 * f;
                    let blk: Vec<usize> = [red_of_full[base], red_of_full[base + 1]].into_iter().flatten().collect();
                    if !blk.is_empty() {
                        blocks.push(blk);
                    }
                }
                Some(DrivenAmsTopology::P2(AmsP2Topology {
                    p1_to_p2: coo_p.to_csr(),
                    gradient_p1: coo_g1.to_csr(),
                    gradient_p2: Some(coo_g2.to_csr()),
                    edge_vectors,
                    blocks,
                }))
            }
        }
    } else {
        None
    };

    if auto_ams_fallback && ams_data.is_none() {
        solver = "auto".to_string();
        auto_ams_fallback = false;
        let (na_eq, d_eq, mut t_eq, mut p_eq, cs_eq) = equilibrate_driven_system(
            &red,
            n,
            nred,
            f0,
            &k_tot_red,
            &c_tot_red,
            &m_tot_red,
            &lumped_ports,
            &waveports,
            &lumped_elements,
            false,
            true,
        );
        n_aux = na_eq;
        d_ruiz = d_eq;
        c_series_aux_hat = cs_eq;
        if let Some(ref mut ds) = dispersive_sheet2d {
            ds.c_series_aux_hat = c_series_aux_hat.clone();
        }
        let ft_eq =
            append_floquet_terms(&red, n, nred, nred + n_aux, &d_ruiz, &floquet_ports, f_max, &mut t_eq, &mut p_eq);
        let disp_ibc_eq =
            append_dispersive_ibc_terms(&pmat, &d_ruiz, &dispersive_ibc_grams, &problem.surface_impedance, &mut t_eq);
        let disp_dom_eq = append_dispersive_domain_terms(&d_ruiz, &disp_dom_raw, &mut t_eq);
        let (fd_lumped_eq, has_tab_eq) = append_freq_dep_lumped_terms(nred, &d_ruiz, &lumped_elements, &mut t_eq);
        let has_fd_lumped_eq = !fd_lumped_eq.is_empty();
        init_warnings.push(DiagnosticWarning {
            code: "ams_fgmres_fallback".into(),
            severity: DiagnosticSeverity::Warning,
            message: "auto-selected driven solver 'ams_fgmres' had no interior auxiliary-space topology; falling back to SparseDrivenSolver".into(),
        });
        let (k_pml_red, m_pml_red, m_phys_red, m_pml_phys_red) = if let Some((kp, mp, m_ph, m_pm_u)) = pre_pml {
            (
                femcore::periodic::congruence(&pmat, &kp),
                femcore::periodic::congruence(&pmat, &mp),
                femcore::periodic::congruence(&pmat, &m_ph).real_part(),
                femcore::periodic::congruence(&pmat, &m_pm_u).real_part(),
            )
        } else {
            (CCsr::zeros(0, 0), CCsr::zeros(0, 0), RCsr::zeros(0, 0), RCsr::zeros(0, 0))
        };
        return Ok(DrivenAssembly {
            order,
            n,
            nred,
            n_aux,
            ned,
            red,
            f_min,
            f_max,
            n_points,
            freqs_hz,
            prom_tol,
            max_hdm_solves,
            strict_prom_tol,
            seed_freqs_hz,
            store_fields_at,
            solver,
            auto_ams_fallback,
            init_warnings,
            ams_max_it_override: None,
            blr_tol,
            sweep_mode,
            aaa_tol,
            d_ruiz,
            terms_hat: t_eq,
            ams_data: None,
            ports: p_eq,
            lumped_ports,
            lumped_elements,
            lumped_port_sources,
            has_radiation,
            waveports,
            jj_ports,
            cell_sheet,
            mu_inv: mats.mu_inv_0,
            mur_phys: mats.mur_phys,
            eps_phys_im: mats.eps_phys_im,
            sigma_phys,
            has_conductive_loss,
            pml_cells,
            pec_labels: problem.pec.clone(),
            surface_impedance: problem.surface_impedance.clone(),
            sheet_2d: problem.sheet_2d.clone(),
            imported_potential: problem.imported_potential.clone(),
            temperature_field: problem.sheet2d_temperature().map(|v| v.to_vec()),
            has_loss,
            has_sheets,
            has_non_symmetric_sheets,
            has_pml,
            is_non_symmetric,
            k_pml_red,
            m_pml_red,
            m_phys_red,
            m_pml_phys_red,
            eps_cells: mats.eps_0,
            excitations: problem.excitations.clone(),
            floquet_ports,
            floquet_terms: ft_eq,
            symmetry_factor,
            dispersive_sheet2d: dispersive_sheet2d.clone(),
            dispersive_ibc_terms: disp_ibc_eq,
            domain_dispersions: problem.domain_dispersions.clone(),
            dispersive_domain_terms: disp_dom_eq,
            freq_dep_lumped_terms: fd_lumped_eq,
            has_tabulated_sparam: has_tab_eq,
            has_freq_dep_lumped: has_fd_lumped_eq,
        });
    }

    if let Some(ref mut ds) = dispersive_sheet2d {
        ds.c_series_aux_hat = c_series_aux_hat.clone();
    }
    let (k_pml_red, m_pml_red, m_phys_red, m_pml_phys_red) = if let Some((kp, mp, m_ph, m_pm_u)) = pre_pml {
        (
            femcore::periodic::congruence(&pmat, &kp),
            femcore::periodic::congruence(&pmat, &mp),
            femcore::periodic::congruence(&pmat, &m_ph).real_part(),
            femcore::periodic::congruence(&pmat, &m_pm_u).real_part(),
        )
    } else {
        (CCsr::zeros(0, 0), CCsr::zeros(0, 0), RCsr::zeros(0, 0), RCsr::zeros(0, 0))
    };
    Ok(DrivenAssembly {
        order,
        n,
        nred,
        n_aux,
        ned,
        red,
        f_min,
        f_max,
        n_points,
        freqs_hz,
        prom_tol,
        max_hdm_solves,
        strict_prom_tol,
        seed_freqs_hz,
        store_fields_at,
        solver,
        auto_ams_fallback,
        init_warnings,
        ams_max_it_override: None,
        blr_tol,
        sweep_mode,
        aaa_tol,
        d_ruiz,
        terms_hat,
        ams_data,
        ports,
        lumped_ports,
        lumped_elements,
        lumped_port_sources,
        has_radiation,
        waveports,
        jj_ports,
        cell_sheet,
        mu_inv: mats.mu_inv_0,
        mur_phys: mats.mur_phys,
        eps_phys_im: mats.eps_phys_im,
        sigma_phys,
        has_conductive_loss,
        pml_cells,
        pec_labels: problem.pec.clone(),
        surface_impedance: problem.surface_impedance.clone(),
        sheet_2d: problem.sheet_2d.clone(),
        imported_potential: problem.imported_potential.clone(),
        temperature_field: problem.sheet2d_temperature().map(|v| v.to_vec()),
        has_loss,
        has_sheets,
        has_non_symmetric_sheets,
        has_pml,
        is_non_symmetric,
        k_pml_red,
        m_pml_red,
        m_phys_red,
        m_pml_phys_red,
        eps_cells: mats.eps_0,
        excitations: problem.excitations.clone(),
        floquet_ports,
        floquet_terms,
        symmetry_factor,
        dispersive_sheet2d,
        dispersive_ibc_terms,
        domain_dispersions: problem.domain_dispersions.clone(),
        dispersive_domain_terms,
        freq_dep_lumped_terms,
        has_tabulated_sparam,
        has_freq_dep_lumped,
    })
}

/// Unified linear solver backend for 3D driven frequency-domain solves (FR-33).
enum DrivenLinearSolver {
    /// Sparse direct / LBLT / BLR / mixed-precision LU via shared `femcore::linalg::prom::SparseDrivenSolver`,
    /// with optional runtime symmetric Ruiz equilibration used on `ams_fgmres` -> sparse fallback.
    Sparse { solver: Box<SparseDrivenSolver>, ruiz_d: Option<Vec<f64>> },
    /// Auxiliary-space Maxwell (`Ams<C>` / `AmsP2<C>`) preconditioned deterministic FGMRES or
    /// recycled GCRO-DR (`ams_fgmres`) on the unscaled complex curl-curl operator (`order == 1` and `order == 2`).
    AmsFgmres {
        solver: Box<AmsFgmresSolver<C>>,
        d_ruiz: Vec<f64>,
        unit_ruiz: bool,
        symbolic_count: usize,
        gcrodr: Option<GcroDr<C>>,
        last_omega: Option<f64>,
    },
}

fn unscale_sym_c(mat: &CCsr, d_ruiz: &[f64]) -> CCsr {
    let mut out = mat.clone();
    let n = out.nrows();
    for i in 0..n {
        let inv_di = 1.0 / d_ruiz[i];
        let range = out.row_range(i);
        let cols: Vec<u32> = out.indices()[range.clone()].to_vec();
        let vals = &mut out.values_mut()[range];
        for (v, &col) in vals.iter_mut().zip(&cols) {
            *v *= inv_di / d_ruiz[col as usize];
        }
    }
    out
}

impl DrivenLinearSolver {
    fn fallback_to_sparse(
        slot: &mut Option<Self>,
        asm: &DrivenAssembly,
        a_mat: &CCsr,
        reason: &str,
        warnings: &mut Vec<DiagnosticWarning>,
    ) -> Result<(), String> {
        let msg = format!(
            "auto-selected driven solver 'ams_fgmres' failed ({reason}); automatically falling back to SparseDrivenSolver with Ruiz equilibration"
        );
        warnings.push(DiagnosticWarning {
            code: "ams_fgmres_fallback".into(),
            severity: DiagnosticSeverity::Warning,
            message: msg,
        });
        let non_sym = !PromOperator::is_symmetric(asm);
        let ruiz_d = if asm.d_ruiz.iter().all(|&d| (d - 1.0).abs() <= 1e-12) {
            Some(ruiz_symmetric_terms(a_mat.nrows(), &[RuizTerm::Complex(a_mat, 1.0)], DEFAULT_RUIZ_PASSES))
        } else {
            None
        };
        let a_scaled = ruiz_d.as_ref().map(|d| scale_symmetric(a_mat, d));
        let mut sp = SparseDrivenSolver::new_with_symmetry("auto", asm.blr_tol, non_sym);
        sp.update_matrix(a_scaled.as_ref().unwrap_or(a_mat))?;
        *slot = Some(Self::Sparse { solver: Box::new(sp), ruiz_d });
        Ok(())
    }

    fn build_or_update_with_fallback(
        slot: &mut Option<Self>,
        asm: &DrivenAssembly,
        omega: f64,
        a_mat: &CCsr,
        c_override: Option<&CCsr>,
        enable_recycle: bool,
        warnings: &mut Vec<DiagnosticWarning>,
    ) -> Result<(), String> {
        let was_blr = matches!(slot.as_ref(), Some(Self::Sparse { solver: sp, .. }) if sp.is_blr_active());
        let res = match Self::build_or_update_with_recycle(slot, asm, omega, a_mat, c_override, enable_recycle) {
            Ok(()) => Ok(()),
            Err(err) if asm.auto_ams_fallback => Self::fallback_to_sparse(slot, asm, a_mat, &err, warnings),
            Err(err) => Err(err),
        };
        if res.is_ok()
            && !was_blr
            && asm.solver == "auto"
            && matches!(slot.as_ref(), Some(Self::Sparse { solver: sp, .. }) if sp.is_blr_active())
            && !warnings.iter().any(|w| w.code == "auto_direct_oom_blr_fallback")
        {
            warnings.push(DiagnosticWarning {
                code: "auto_direct_oom_blr_fallback".into(),
                severity: DiagnosticSeverity::Warning,
                message: "auto-selected sparse direct solver exceeded factor memory budget; automatically falling back to BLR".into(),
            });
        }
        res
    }

    fn build_or_update_with_recycle(
        slot: &mut Option<Self>,
        asm: &DrivenAssembly,
        omega: f64,
        a_mat: &CCsr,
        c_override: Option<&CCsr>,
        enable_recycle: bool,
    ) -> Result<(), String> {
        // Once an auto-selected `ams_fgmres` run has fallen back to `SparseDrivenSolver`,
        // reuse the sparse solver across all subsequent frequencies in the sweep.
        if asm.auto_ams_fallback {
            if let Some(Self::Sparse { solver: sp, ruiz_d }) = slot.as_mut() {
                return match ruiz_d {
                    Some(d) => sp.update_matrix(&scale_symmetric(a_mat, d)),
                    None => sp.update_matrix(a_mat),
                };
            }
        }
        match asm.solver.as_str() {
            "ams_fgmres" => {
                let Some(ref ams_topo) = asm.ams_data else {
                    return Err(
                        "driven solver 'ams_fgmres' requires a 3D mesh with interior non-PEC vertices and no periodic boundaries (use 'blr', 'lblt', or 'auto' otherwise)"
                            .into(),
                    );
                };
                let k0 = omega / C0;
                let coeffs = asm.term_coeffs_checked(omega)?;
                let unit_ruiz = asm.d_ruiz.iter().all(|&d| d == 1.0);
                let has_extra_terms = coeffs.iter().enumerate().skip(3).any(|(m_idx, &(alpha, _, _))| {
                    asm.terms_hat[m_idx].nnz() > 0 && (alpha.re != 0.0 || alpha.im != 0.0)
                });
                let c_src = c_override.unwrap_or(&asm.terms_hat[1]);
                let k_owned;
                let c_owned;
                let m_owned;
                let (k_eff_ref, c_unscaled_ref, m_unscaled_ref): (&CCsr, Option<&CCsr>, &CCsr) = if unit_ruiz {
                    let k_ref = if has_extra_terms {
                        let mut k_acc = asm.terms_hat[0].clone();
                        for (m_idx, &(alpha, _, _)) in coeffs.iter().enumerate().skip(3) {
                            if asm.terms_hat[m_idx].nnz() > 0 && (alpha.re != 0.0 || alpha.im != 0.0) {
                                k_acc = k_acc.add_scaled(&asm.terms_hat[m_idx], alpha);
                            }
                        }
                        k_owned = k_acc;
                        &k_owned
                    } else {
                        &asm.terms_hat[0]
                    };
                    let c_ref = (c_src.nnz() > 0).then_some(c_src);
                    (k_ref, c_ref, &asm.terms_hat[2])
                } else {
                    let mut k_acc = unscale_sym_c(&asm.terms_hat[0], &asm.d_ruiz);
                    for (m_idx, &(alpha, _, _)) in coeffs.iter().enumerate().skip(3) {
                        if asm.terms_hat[m_idx].nnz() > 0 && (alpha.re != 0.0 || alpha.im != 0.0) {
                            let w_unscaled = unscale_sym_c(&asm.terms_hat[m_idx], &asm.d_ruiz);
                            k_acc = k_acc.add_scaled(&w_unscaled, alpha);
                        }
                    }
                    k_owned = k_acc;
                    c_owned = (c_src.nnz() > 0).then(|| unscale_sym_c(c_src, &asm.d_ruiz));
                    m_owned = unscale_sym_c(&asm.terms_hat[2], &asm.d_ruiz);
                    (&k_owned, c_owned.as_ref(), &m_owned)
                };

                match slot.as_mut() {
                    Some(Self::AmsFgmres { solver, gcrodr, last_omega, .. }) => {
                        let (a_sys, a_pc) = assemble_shifted_curl_curl(k_eff_ref, c_unscaled_ref, m_unscaled_ref, k0);
                        solver
                            .update_matrix(&a_sys, Some(&a_pc))
                            .map_err(|e| format!("AMS+FGMRES preconditioner update failed: {e}"))?;
                        if enable_recycle {
                            if let Some(g) = gcrodr.as_mut() {
                                if let Some(prev) = *last_omega {
                                    if (omega - prev).abs() / prev.abs().max(1e-30) > 0.15 {
                                        g.reset();
                                    } else {
                                        g.matrix_changed();
                                    }
                                }
                            } else {
                                *gcrodr = Some(GcroDr::new(GcroDrOptions { m: 30, k: 12, ..Default::default() }));
                            }
                            *last_omega = Some(omega);
                        } else if let Some(g) = gcrodr.as_mut() {
                            g.reset();
                            *last_omega = Some(omega);
                        }
                        Ok(())
                    }
                    _ => {
                        *slot = None;
                        let mut opts = AmsFgmresOptions {
                            rtol: 1e-8,
                            atol: 1e-30,
                            max_it: asm.ams_max_it_override.unwrap_or(if asm.auto_ams_fallback { 200 } else { 800 }),
                            restart: 100,
                            flexible: true,
                            ..AmsFgmresOptions::default()
                        };
                        opts.ams.smoother_sweeps = 2;
                        opts.ams_p2.smoother_sweeps = 2;
                        opts.ams_p2.coarse_sweeps = 2;
                        opts.ams_p2.coarse_ams.smoother_sweeps = 2;
                        let ams_solver = match ams_topo {
                            DrivenAmsTopology::P1 { g_red, edge_vecs } => AmsFgmresSolver::new_shifted_complex_p1(
                                k_eff_ref,
                                c_unscaled_ref,
                                m_unscaled_ref,
                                k0,
                                g_red,
                                edge_vecs,
                                opts,
                            ),
                            DrivenAmsTopology::P2(topo) => AmsFgmresSolver::new_shifted_complex_p2(
                                k_eff_ref,
                                c_unscaled_ref,
                                m_unscaled_ref,
                                k0,
                                topo,
                                opts,
                            ),
                        }
                        .map_err(|e| format!("AMS+FGMRES setup failed: {e}"))?;
                        *slot = Some(Self::AmsFgmres {
                            solver: Box::new(ams_solver),
                            d_ruiz: asm.d_ruiz.clone(),
                            unit_ruiz,
                            symbolic_count: 1,
                            gcrodr: enable_recycle
                                .then(|| GcroDr::new(GcroDrOptions { m: 30, k: 12, ..Default::default() })),
                            last_omega: Some(omega),
                        });
                        Ok(())
                    }
                }
            }
            _ => match slot.as_mut() {
                Some(Self::Sparse { solver: sp, ruiz_d }) => match ruiz_d {
                    Some(d) => sp.update_matrix(&scale_symmetric(a_mat, d)),
                    None => sp.update_matrix(a_mat),
                },
                _ => {
                    let non_sym = !PromOperator::is_symmetric(asm);
                    if non_sym && asm.solver == "lblt" {
                        return Err(
                            "driven solver 'lblt' cannot be used with non-symmetric or gyrotropic material tensors, Hall sheets, or Floquet diffraction ports (A != A^T); use 'auto', 'direct', 'blr', 'mixed', or 'ams_fgmres'"
                                .into(),
                        );
                    }
                    *slot = None;
                    let mut sp = SparseDrivenSolver::new_with_symmetry(&asm.solver, asm.blr_tol, non_sym);
                    sp.update_matrix(a_mat)?;
                    *slot = Some(Self::Sparse { solver: Box::new(sp), ruiz_d: None });
                    Ok(())
                }
            },
        }
    }

    fn symbolic_count(&self) -> usize {
        match self {
            Self::Sparse { solver: sp, .. } => sp.symbolic_count(),
            Self::AmsFgmres { symbolic_count, .. } => *symbolic_count,
        }
    }

    fn backend_name(&self) -> String {
        match self {
            Self::Sparse { solver: sp, .. } => sp.backend_name(),
            Self::AmsFgmres { gcrodr: Some(_), .. } => "AmsFgmres+GCRO-DR".to_string(),
            Self::AmsFgmres { .. } => "AmsFgmres".to_string(),
        }
    }

    fn solve_many(&self, rhs_cols: &[Vec<C>]) -> Result<Vec<Vec<C>>, String> {
        match self {
            Self::Sparse { solver: sp, ruiz_d } => match ruiz_d {
                None => sp.solve_many(rhs_cols),
                Some(d) => {
                    let rhs_sc: Vec<Vec<C>> =
                        rhs_cols.iter().map(|b| b.iter().zip(d).map(|(&bi, &di)| bi * di).collect()).collect();
                    let xs_sc = sp.solve_many(&rhs_sc)?;
                    Ok(xs_sc.into_iter().map(|y| y.into_iter().zip(d).map(|(yi, &di)| yi * di).collect()).collect())
                }
            },
            Self::AmsFgmres { solver, d_ruiz, unit_ruiz, .. } => {
                if *unit_ruiz {
                    let (xs, st) = solver.solve_many(rhs_cols);
                    if !st.all_converged {
                        return Err(format_ams_failure("driven solver 'ams_fgmres' failed to converge", &st));
                    }
                    return Ok(xs);
                }
                let rhs_unscaled: Vec<Vec<C>> =
                    rhs_cols.iter().map(|b_hat| b_hat.iter().zip(d_ruiz).map(|(&bi, &di)| bi / di).collect()).collect();
                let (xs_unscaled, st) = solver.solve_many(&rhs_unscaled);
                if !st.all_converged {
                    return Err(format_ams_failure("driven solver 'ams_fgmres' failed to converge", &st));
                }
                let out: Vec<Vec<C>> = xs_unscaled
                    .into_iter()
                    .map(|x_unscaled| x_unscaled.into_iter().zip(d_ruiz).map(|(xi, &di)| xi / di).collect())
                    .collect();
                Ok(out)
            }
        }
    }

    fn solve_many_checked_mut(
        &mut self,
        a_mat: &CCsr,
        rhs_cols: &[Vec<C>],
    ) -> Result<(Vec<Vec<C>>, DirectSolveCheck, Option<usize>), String> {
        match self {
            Self::Sparse { solver: sp, ruiz_d } => match ruiz_d {
                None => {
                    let (xs, chk) = sp.solve_many_checked(a_mat, rhs_cols)?;
                    Ok((xs, chk, None))
                }
                Some(d) => {
                    let a_sc = scale_symmetric(a_mat, d);
                    let rhs_sc: Vec<Vec<C>> =
                        rhs_cols.iter().map(|b| b.iter().zip(d.iter()).map(|(&bi, &di)| bi * di).collect()).collect();
                    let (xs_sc, mut chk) = sp.solve_many_checked(&a_sc, &rhs_sc)?;
                    let xs: Vec<Vec<C>> = xs_sc
                        .into_iter()
                        .map(|y| y.into_iter().zip(d.iter()).map(|(yi, &di)| yi * di).collect())
                        .collect();
                    chk.algebraic_residual = backward_residual_many(a_mat, rhs_cols, &xs);
                    chk.solver_kind = "direct_ruiz_fallback";
                    Ok((xs, chk, None))
                }
            },
            Self::AmsFgmres { solver, d_ruiz, unit_ruiz, gcrodr, .. } => {
                let mut solve_vec = |rhs_in: &[Vec<C>]| {
                    if let Some(g) = gcrodr.as_mut() {
                        solver.solve_many_gcrodr(rhs_in, g)
                    } else {
                        solver.solve_many(rhs_in)
                    }
                };
                let (out, st) = if *unit_ruiz {
                    let (xs, st) = solve_vec(rhs_cols);
                    if !st.all_converged {
                        return Err(format_ams_failure("driven solver 'ams_fgmres' failed to converge", &st));
                    }
                    (xs, st)
                } else {
                    let rhs_unscaled: Vec<Vec<C>> = rhs_cols
                        .iter()
                        .map(|b_hat| b_hat.iter().zip(d_ruiz.iter()).map(|(&bi, &di)| bi / di).collect())
                        .collect();
                    let (xs_unscaled, st) = solve_vec(&rhs_unscaled);
                    if !st.all_converged {
                        return Err(format_ams_failure("driven solver 'ams_fgmres' failed to converge", &st));
                    }
                    let out: Vec<Vec<C>> = xs_unscaled
                        .into_iter()
                        .map(|x_unscaled| x_unscaled.into_iter().zip(d_ruiz.iter()).map(|(xi, &di)| xi / di).collect())
                        .collect();
                    (out, st)
                };
                let alg = backward_residual_many(a_mat, rhs_cols, &out);
                let chk = DirectSolveCheck {
                    algebraic_residual: alg.max(st.max_relative_residual),
                    rcond_estimate: None,
                    stats: femcore::linalg::direct::FactorStats {
                        analyse_secs: 0.0,
                        symbolic_count: 0,
                        numeric_secs_total: 0.0,
                        numeric_secs_last: 0.0,
                        numeric_count: 1,
                        assemble_secs_last: 0.0,
                        used: femcore::linalg::direct::Used::None,
                        backend: femcore::linalg::direct::FactorBackend::None,
                        cholesky_fallbacks: 0,
                        solves: rhs_cols.len(),
                        factor_nnz: 0,
                        solve_secs_total: 0.0,
                    },
                    diagnostics: Default::default(),
                    cholesky_fallbacks: 0,
                    pivot_growth: 1.0,
                    solver_kind: if gcrodr.is_some() { "ams_gcrodr" } else { "ams_fgmres" },
                };
                Ok((out, chk, Some(st.total_iterations)))
            }
        }
    }

    fn solve_many_with_fallback(
        slot: &mut Option<Self>,
        asm: &DrivenAssembly,
        a_mat: &CCsr,
        rhs_cols: &[Vec<C>],
        warnings: &mut Vec<DiagnosticWarning>,
    ) -> Result<Vec<Vec<C>>, String> {
        let res = slot
            .as_ref()
            .ok_or_else(|| "driven linear solver missing before solve_many".to_string())?
            .solve_many(rhs_cols);
        match res {
            Ok(xs) => Ok(xs),
            Err(err) if asm.auto_ams_fallback && matches!(slot.as_ref(), Some(Self::AmsFgmres { .. })) => {
                Self::fallback_to_sparse(slot, asm, a_mat, &err, warnings)?;
                slot.as_ref().ok_or_else(|| "driven fallback sparse solver missing".to_string())?.solve_many(rhs_cols)
            }
            Err(err) => Err(err),
        }
    }

    fn solve_many_checked_with_fallback(
        slot: &mut Option<Self>,
        asm: &DrivenAssembly,
        a_mat: &CCsr,
        rhs_cols: &[Vec<C>],
        warnings: &mut Vec<DiagnosticWarning>,
    ) -> Result<(Vec<Vec<C>>, DirectSolveCheck, Option<usize>), String> {
        let res = slot
            .as_mut()
            .ok_or_else(|| "driven linear solver missing after build_or_update".to_string())?
            .solve_many_checked_mut(a_mat, rhs_cols);
        match res {
            Ok(ok) => Ok(ok),
            Err(err) if asm.auto_ams_fallback && matches!(slot.as_ref(), Some(Self::AmsFgmres { .. })) => {
                Self::fallback_to_sparse(slot, asm, a_mat, &err, warnings)?;
                slot.as_mut()
                    .ok_or_else(|| "driven fallback sparse solver missing".to_string())?
                    .solve_many_checked_mut(a_mat, rhs_cols)
            }
            Err(err) => Err(err),
        }
    }
}

struct EmsPromState {
    slot: Option<DrivenLinearSolver>,
    last_a_mat: Option<CCsr>,
    warnings: Vec<DiagnosticWarning>,
}

struct EmsPromSolver<'a> {
    asm: &'a DrivenAssembly,
    state: std::cell::RefCell<EmsPromState>,
}

impl<'a> EmsPromSolver<'a> {
    fn new(asm: &'a DrivenAssembly) -> Self {
        Self {
            asm,
            state: std::cell::RefCell::new(EmsPromState { slot: None, last_a_mat: None, warnings: Vec::new() }),
        }
    }
}

impl PromLinearSolver for EmsPromSolver<'_> {
    fn update_and_solve(&mut self, omega: f64, a_mat: &CCsr, rhs_cols: &[Vec<C>]) -> Result<Vec<Vec<C>>, String> {
        let st = self.state.get_mut();
        DrivenLinearSolver::build_or_update_with_fallback(
            &mut st.slot,
            self.asm,
            omega,
            a_mat,
            None,
            false,
            &mut st.warnings,
        )?;
        let xs =
            DrivenLinearSolver::solve_many_with_fallback(&mut st.slot, self.asm, a_mat, rhs_cols, &mut st.warnings)?;
        if self.asm.auto_ams_fallback && matches!(st.slot.as_ref(), Some(DrivenLinearSolver::AmsFgmres { .. })) {
            st.last_a_mat = Some(a_mat.clone());
        } else {
            st.last_a_mat = None;
        }
        Ok(xs)
    }

    fn solve_same_factor(&self, rhs_cols: &[Vec<C>]) -> Result<Vec<Vec<C>>, String> {
        let mut st = self.state.borrow_mut();
        let res = st
            .slot
            .as_ref()
            .ok_or_else(|| "driven linear solver not factored before solve_same_factor".to_string())?
            .solve_many(rhs_cols);
        match res {
            Ok(xs) => Ok(xs),
            Err(err)
                if self.asm.auto_ams_fallback
                    && matches!(st.slot.as_ref(), Some(DrivenLinearSolver::AmsFgmres { .. })) =>
            {
                let a_mat = st
                    .last_a_mat
                    .take()
                    .ok_or_else(|| format!("{err} (cached anchor matrix unavailable for sparse fallback)"))?;
                let EmsPromState { slot, warnings, .. } = &mut *st;
                DrivenLinearSolver::fallback_to_sparse(slot, self.asm, &a_mat, &err, warnings)?;
                st.slot
                    .as_ref()
                    .ok_or_else(|| "driven fallback sparse solver missing".to_string())?
                    .solve_many(rhs_cols)
            }
            Err(err) => Err(err),
        }
    }
}

/// Builds a `Solution` (`|E|, Re Ex, Re Ey, Re Ez` nodal fields + `Ex, Ey, Ez` `"V/m"` and `Hx, Hy, Hz` `"A/m"` cell fields)
/// from an unscaled reduced-DOF solution vector `x_red` at frequency `freq_hz`.
fn build_driven_solution(
    mesh: &Discretisation,
    asm: &DrivenAssembly,
    freq_hz: f64,
    x_red: &[C],
    label: String,
) -> Solution {
    let x = asm.red.expand(&x_red[..asm.nred.min(x_red.len())]);
    let geo = geometry(mesh);
    let lamn = local_bary(3, asm.order);
    let nloc = lamn.len();
    let nc = mesh.n_cells();
    let nb = asm.ned.nb();

    let mut e = vec![[c(0.0, 0.0); 3]; nc * nloc];
    let mut curl_e = vec![[c(0.0, 0.0); 3]; nc * nloc];
    let (mut w, mut cu) = (Vec::new(), Vec::new());
    let mut gs = [[0.0; 3]; 4];

    for ci in 0..nc {
        let gid = asm.ned.key_pairs(mesh, ci);
        for b in 0..4 {
            for kk in 0..3 {
                gs[b][kk] = geo.g[ci * 12 + b * 3 + kk];
            }
        }
        let curved = mesh.cell_is_curved(ci).then(|| CurvedTet::new(mesh.cell_geometry_nodes(ci)));
        for (a, l) in lamn.iter().enumerate() {
            let lam = [l[0], l[1], l[2], l[3]];
            match &curved {
                Some(ct) => {
                    let gq = safe_curved_jacobian(ct, &lam, &gs);
                    basis3_keyed(asm.order, &lam, &gq, &gid, &mut w, &mut cu);
                }
                None => basis3_keyed(asm.order, &lam, &gs, &gid, &mut w, &mut cu),
            }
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
            e[ci * nloc + a] = val;
            curl_e[ci * nloc + a] = cval;
        }
    }

    let big =
        e.iter().flat_map(|v| v.iter()).cloned().fold(c(0.0, 0.0), |m, z| if z.norm() > m.norm() { z } else { m });
    let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
    let mag: Vec<f64> = e.iter().map(|v| (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt()).collect();
    let s = 1.0 / mag.iter().cloned().fold(0.0, f64::max).max(1e-300);
    let avg = |vals: Vec<f64>| node_average(mesh, &vals.iter().map(|x| x * s).collect::<Vec<f64>>(), 1, asm.order);

    let fields = vec![
        Field::scalar("|E|", "a.u.", avg(mag)),
        Field::scalar("Re Ex", "a.u.", avg(e.iter().map(|v| (v[0] * rot).re).collect())),
        Field::scalar("Re Ey", "a.u.", avg(e.iter().map(|v| (v[1] * rot).re).collect())),
        Field::scalar("Re Ez", "a.u.", avg(e.iter().map(|v| (v[2] * rot).re).collect())),
    ];

    let mut cells = CellFields::new(mesh, asm.order);
    for (k, name) in ["Ex", "Ey", "Ez"].iter().enumerate() {
        let z: Vec<C> = e.iter().map(|v| v[k]).collect();
        cells.push_complex(*name, "V/m", z.iter().map(|x| x.re).collect(), z.iter().map(|x| x.im).collect());
    }

    let omega = (2.0 * PI * freq_hz).max(1e-300);
    let h_prefactor = c(0.0, 1.0 / (omega * MU0));
    let mut h_field = vec![[c(0.0, 0.0); 3]; nc * nloc];
    for ci in 0..nc {
        let mui = c(1.0 / *asm.mur_phys.get_cell(&mesh.cell_labels, ci), 0.0);
        for a in 0..nloc {
            let idx = ci * nloc + a;
            let ce = curl_e[idx];
            h_field[idx] = if asm.is_non_symmetric {
                let mce = crate::mixed_ops::c3_mul_vec(asm.mu_inv.get_cell(&mesh.cell_labels, ci), ce);
                [mce[0] * h_prefactor, mce[1] * h_prefactor, mce[2] * h_prefactor]
            } else {
                [ce[0] * mui * h_prefactor, ce[1] * mui * h_prefactor, ce[2] * mui * h_prefactor]
            };
        }
    }
    for (k, name) in ["Hx", "Hy", "Hz"].iter().enumerate() {
        let z: Vec<C> = h_field.iter().map(|v| v[k]).collect();
        cells.push_complex(*name, "A/m", z.iter().map(|x| x.re).collect(), z.iter().map(|x| x.im).collect());
    }

    Solution { label, fields, cell_fields: cell_fields_of(&cells), value: Some(freq_hz), eigenvalue: None }
}

/// Evaluates `(P_pml_watts, layer_fraction)` at `freq_hz` for unscaled reduced field `x_red`.
pub(crate) fn compute_driven_pml_metrics(asm: &DrivenAssembly, freq_hz: f64, x_red: &[C]) -> (f64, f64) {
    let x_red = &x_red[..asm.nred.min(x_red.len())];
    if !asm.has_pml || x_red.is_empty() {
        return (0.0, 0.0);
    }
    let omega = (2.0 * PI * freq_hz).max(1e-300);
    let k0_2 = (omega / C0).powi(2);
    let kx = asm.k_pml_red.matvec(x_red);
    let mx = asm.m_pml_red.matvec(x_red);
    let mut quad_im = 0.0_f64;
    for i in 0..x_red.len() {
        quad_im += (x_red[i].conj() * (kx[i] - mx[i] * k0_2)).im;
    }
    // Peak-phasor time-average absorbed power: P = 1/2 * Im(E^H (K - k0^2 M) E) / (omega * mu_0)
    let p_pml_w = (quad_im / (2.0 * omega * MU0)).max(0.0);

    let quad_real = |mat: &RCsr| -> f64 {
        let mut acc = 0.0;
        for i in 0..mat.nrows() {
            let xi = x_red[i];
            let (cols, vals) = mat.row(i);
            let mut rs = c(0.0, 0.0);
            for (&col, &v) in cols.iter().zip(vals) {
                rs += x_red[col as usize] * v;
            }
            acc += (xi.conj() * rs).re;
        }
        acc.max(0.0)
    };
    let u_phys = quad_real(&asm.m_phys_red);
    let u_pml = quad_real(&asm.m_pml_phys_red);
    let u_tot = u_phys + u_pml;
    let layer_fraction = if u_tot > 0.0 { (u_pml / u_tot).clamp(0.0, 1.0) } else { 0.0 };
    (p_pml_w, layer_fraction)
}

/// Optional sweep controls for [`solve_driven_with_options`] and [`solve_driven_mixed_with_options`].
#[derive(Clone, Debug)]
pub struct DrivenOptions {
    /// Enable adaptive midpoint frequency bisection to resolve sharp $|S_{pq}|$ dips and phase jumps.
    pub resonance_bisection: bool,
    /// Maximum adaptive bisection rounds (default `3`).
    pub bisection_max_depth: usize,
    /// Adjacent-point complex phase jump threshold in radians triggering bisection (default `0.35`).
    pub bisection_phase_jump_rad: f64,
    /// Adjacent-point $|S_{pq}|$ jump threshold triggering bisection (default `0.08`).
    pub bisection_s_dip_tol: f64,
}

impl Default for DrivenOptions {
    fn default() -> Self {
        Self {
            resonance_bisection: false,
            bisection_max_depth: 3,
            bisection_phase_jump_rad: 0.35,
            bisection_s_dip_tol: 0.08,
        }
    }
}

pub(crate) struct DrivenSweepCoreOut {
    pub(crate) driven_data: DrivenPortData,
    pub(crate) symbolic_count: usize,
    pub(crate) backend_name: String,
    pub(crate) rom_sweep_seconds: f64,
    pub(crate) s21_min_db: f64,
    pub(crate) f_res_hz: f64,
    pub(crate) rep_freq_idx: usize,
    pub(crate) rep_x_red: Vec<C>,
    /// All port-driven frequency solutions `(freq_idx, x_red)` retained when `n_ports > 0 && n_exc == 0 && n_freq <= 8`.
    pub(crate) port_fields: Vec<(usize, Vec<C>)>,
    pub(crate) diag: crate::diag::EmsDiag,
    /// `exc_records[freq][excitation]` (FR-36).
    pub(crate) exc_records: Vec<Vec<ExcitationRecord>>,
    /// Passive multi-port `CircuitRom` extracted from the final `ImageProm` band when eligible.
    pub(crate) circuit_rom: Option<CircuitRom>,
}

fn symmetrize_flat(mat: &[f64], n: usize) -> Vec<f64> {
    let mut out = vec![0.0; n * n];
    for i in 0..n {
        for j in i..n {
            let v = 0.5 * (mat[i * n + j] + mat[j * n + i]);
            out[i * n + j] = v;
            out[j * n + i] = v;
        }
    }
    out
}

fn project_basis_change(
    mat: &[f64],
    basis: &[Vec<f64>],
    r_old: usize,
    clamp_nonneg: bool,
) -> Result<Vec<Vec<f64>>, String> {
    let r_new = basis.len();
    let mut flat = vec![0.0; r_new * r_new];
    for (a, va) in basis.iter().enumerate() {
        let mut mv = vec![0.0; r_old];
        for i in 0..r_old {
            let mut acc = 0.0;
            for j in 0..r_old {
                acc += mat[i * r_old + j] * va[j];
            }
            mv[i] = acc;
        }
        for (b, vb) in basis.iter().enumerate().skip(a) {
            let val: f64 = vb.iter().zip(&mv).map(|(&x, &y)| x * y).sum();
            flat[a * r_new + b] = val;
            flat[b * r_new + a] = val;
        }
    }
    if clamp_nonneg && r_new > 0 {
        let (evals, evecs) = dense_eigh(&flat, r_new)?;
        let lam_max = evals.iter().copied().fold(0.0_f64, f64::max);
        let floor = -1e-12 * lam_max.max(1e-30);
        if evals.iter().any(|&v| v < 0.0 && v >= floor) || evals.iter().any(|&v| v < 0.0) {
            let mut out = vec![vec![0.0; r_new]; r_new];
            for (k, &lam) in evals.iter().enumerate() {
                let lam_pos = lam.max(0.0);
                if lam_pos == 0.0 {
                    continue;
                }
                let vk = &evecs[k];
                for i in 0..r_new {
                    for j in i..r_new {
                        let add = lam_pos * vk[i] * vk[j];
                        out[i][j] += add;
                        if i != j {
                            out[j][i] += add;
                        }
                    }
                }
            }
            return Ok(out);
        }
    }
    let mut out = vec![vec![0.0; r_new]; r_new];
    for i in 0..r_new {
        for j in 0..r_new {
            out[i][j] = flat[i * r_new + j];
        }
    }
    Ok(out)
}

/// Extracts a passive real `(K_r, C_r, M_r, B_r)` `CircuitRom` directly from the converged `ImageProm`
/// congruence operators (`a_r[0..3]` and `b_r_drive`) on reciprocal driven lumped-port systems without PML/waveports.
fn extract_driven_circuit_rom(asm: &DrivenAssembly, prom: &ImageProm<'_, DrivenAssembly>) -> Option<CircuitRom> {
    let r = prom.dim();
    if r == 0
        || asm.n_aux > 0
        || asm.has_radiation
        || asm.has_tabulated_sparam
        || asm.has_freq_dep_lumped
        || !asm.dispersive_ibc_terms.is_empty()
        || !asm.dispersive_domain_terms.is_empty()
        || asm.is_non_symmetric
        || asm.has_non_symmetric_sheets
        || !asm.waveports.is_empty()
        || !asm.floquet_ports.is_empty()
        || asm.has_pml
        || asm.ports.is_empty()
        || prom.a_r.len() < 3
        || asm.lumped_ports.len() != asm.ports.len()
    {
        return None;
    }

    let mut k_raw = symmetrize_flat(&prom.a_r[0].iter().map(|z| z.re).collect::<Vec<_>>(), r);
    let mut c_raw = symmetrize_flat(&prom.a_r[1].iter().map(|z| z.re).collect::<Vec<_>>(), r);
    let mut m_raw = symmetrize_flat(&prom.a_r[2].iter().map(|z| z.re).collect::<Vec<_>>(), r);

    if asm.has_loss {
        let k0_mid = 2.0 * PI * 0.5 * (asm.f_min + asm.f_max) / C0;
        let m_im = &prom.a_r[2];
        for i in 0..r {
            for j in i..r {
                let add = -k0_mid * 0.5 * (m_im[i * r + j].im + m_im[j * r + i].im);
                c_raw[i * r + j] += add;
                if i != j {
                    c_raw[j * r + i] += add;
                }
            }
        }
    }

    let n_jj = asm.jj_ports.len();
    let n_lp = asm.lumped_ports.len();
    let n_tot_ports = n_jj + n_lp;
    let mut b_raw = vec![vec![0.0; n_tot_ports]; r];

    if n_jj > 0 {
        let q_unscaled: Vec<Vec<f64>> =
            prom.q_cols.iter().map(|q| q.iter().zip(&asm.d_ruiz).map(|(&qi, &di)| qi * di).collect()).collect();
        for (jp_idx, jp) in asm.jj_ports.iter().enumerate() {
            for (a, qa) in q_unscaled.iter().enumerate() {
                b_raw[a][jp_idx] = qa.iter().zip(&jp.b_red).map(|(&x, &y)| x * y).sum();
            }
            if jp.k_jj_red.nnz() > 0 {
                let kq: Vec<Vec<f64>> = q_unscaled.iter().map(|q| jp.k_jj_red.matvec(q)).collect();
                for a in 0..r {
                    for b in a..r {
                        let sub = 0.5
                            * (q_unscaled[a].iter().zip(&kq[b]).map(|(&x, &y)| x * y).sum::<f64>()
                                + q_unscaled[b].iter().zip(&kq[a]).map(|(&x, &y)| x * y).sum::<f64>());
                        k_raw[a * r + b] -= sub;
                        if a != b {
                            k_raw[b * r + a] -= sub;
                        }
                    }
                }
            }
            if jp.m_jj_red.nnz() > 0 {
                let mq: Vec<Vec<f64>> = q_unscaled.iter().map(|q| jp.m_jj_red.matvec(q)).collect();
                for a in 0..r {
                    for b in a..r {
                        let sub = 0.5
                            * (q_unscaled[a].iter().zip(&mq[b]).map(|(&x, &y)| x * y).sum::<f64>()
                                + q_unscaled[b].iter().zip(&mq[a]).map(|(&x, &y)| x * y).sum::<f64>());
                        m_raw[a * r + b] -= sub;
                        if a != b {
                            m_raw[b * r + a] -= sub;
                        }
                    }
                }
            }
        }
    }

    for (a, row) in b_raw.iter_mut().enumerate().take(r) {
        for p in 0..n_lp {
            row[n_jj + p] = prom.b_r_drive[a][p].re;
        }
    }

    let (m_evals, m_evecs) = dense_eigh(&m_raw, r).ok()?;
    let m_max = m_evals.iter().copied().fold(0.0_f64, f64::max);
    if m_max <= 0.0 || !m_max.is_finite() {
        return None;
    }
    let m_tol = 1e-12 * m_max;
    let basis: Vec<Vec<f64>> =
        m_evals.into_iter().zip(m_evecs).filter(|&(lam, _)| lam > m_tol).map(|(_, v)| v).collect();
    if basis.is_empty() {
        return None;
    }

    let r_keep = basis.len();
    let m_r = project_basis_change(&m_raw, &basis, r, false).ok()?;
    let k_r = project_basis_change(&k_raw, &basis, r, true).ok()?;
    let c_r =
        if c_raw.iter().any(|&v| v != 0.0) { project_basis_change(&c_raw, &basis, r, true).ok()? } else { Vec::new() };

    let mut b_r = vec![vec![0.0; n_tot_ports]; r_keep];
    for (a_new, va) in basis.iter().enumerate() {
        for (p, dst) in b_r[a_new].iter_mut().enumerate().take(n_tot_ports) {
            *dst = (0..r).map(|i| va[i] * b_raw[i][p]).sum();
        }
    }

    let mut ports = Vec::with_capacity(n_tot_ports);
    for jp in &asm.jj_ports {
        let (l_j, e_j) = crate::ibc::resolve_jj_l_and_ej(jp.bc.l_j, jp.bc.e_j_hz);
        ports.push(RomPort {
            name: jp.bc.name.clone(),
            kind: "lumped_jj".into(),
            l_j_h: (l_j > 0.0).then_some(l_j),
            e_j_hz: (e_j > 0.0).then_some(e_j),
            c_j_f: jp.bc.c_j.max(0.0),
            e_l_hz: (jp.bc.e_l_hz > 0.0).then_some(jp.bc.e_l_hz),
            phi_ext_rad: jp.bc.phi_ext_rad,
            n_g: jp.bc.n_g,
            squid_asymmetry: jp.bc.squid_asymmetry,
            z0_ohm: None,
            direction: jp.d_hat,
            formulation: jp.bc.formulation.clone(),
            dc_shunted: None,
        });
    }
    for lp in &asm.lumped_ports {
        ports.push(RomPort {
            name: lp.bc.name.clone(),
            kind: "lumped_port".into(),
            l_j_h: None,
            e_j_hz: None,
            c_j_f: 0.0,
            e_l_hz: None,
            phi_ext_rad: 0.0,
            n_g: 0.0,
            squid_asymmetry: None,
            z0_ohm: Some(lp.bc.z0),
            direction: lp.d_hat,
            formulation: if lp.bc.mode == "cpw_even" { "cpw_even".into() } else { "rank1".into() },
            dc_shunted: None,
        });
    }

    Some(CircuitRom { ports, r_static: 0, r_dyn: r_keep, k_r, c_r, m_r, b_r, c_port_f: Vec::new(), modes: Vec::new() })
}

/// Outcome of one scattered-field excitation at one frequency (whole-structure powers, symmetry factor applied).
#[derive(Clone, Debug)]
pub(crate) struct ExcitationRecord {
    pub(crate) p_abs: f64,
    pub(crate) p_ext: f64,
    pub(crate) p_sca_pml: f64,
    pub(crate) intensity: Option<f64>,
    pub(crate) p_dipole_bg: Option<f64>,
    /// Unscaled reduced scattered field, kept for the frequencies that emit fields.
    pub(crate) x_red: Option<Vec<C>>,
}

/// Prepared excitations and their equilibrated reduced scattered-field right-hand sides `D P^H b_scat(omega)`.
fn excitation_rhs_hat(
    mesh: &Discretisation,
    asm: &DrivenAssembly,
    omega: f64,
) -> Result<(Vec<PreparedExcitation>, Vec<Vec<C>>), String> {
    let mut preps = Vec::with_capacity(asm.excitations.len());
    let mut cols = Vec::with_capacity(asm.excitations.len());
    for exc in &asm.excitations {
        let prep = exc
            .excitation
            .prepare(omega, exc.eps_bg, exc.mu_bg)
            .map_err(|e| format!("excitation '{}': {e}", exc.name))?;
        let b = assemble_scattered_rhs_ref(
            mesh,
            &asm.ned,
            exc,
            &prep,
            asm.eps_cells.as_ref(),
            asm.mu_inv.as_ref(),
            &asm.pml_cells,
        )?;
        let b_red = asm.red.restrict_rhs(&b);
        let mut col: Vec<C> = b_red.iter().zip(&asm.d_ruiz[..asm.nred]).map(|(&v, &d)| v * d).collect();
        col.resize(asm.n_sys(), c(0.0, 0.0));
        cols.push(col);
        preps.push(prep);
    }
    Ok((preps, cols))
}

/// Power absorbed by the PML from an (unscaled, reduced) field: `Im(x^H (K_pml - k0^2 M_pml) x) / (2 omega mu0)`.
pub(crate) fn pml_absorbed_power(asm: &DrivenAssembly, omega: f64, x_red: &[C]) -> f64 {
    let x_red = &x_red[..asm.nred.min(x_red.len())];
    if !asm.has_pml || x_red.is_empty() {
        return 0.0;
    }
    let k0_2 = (omega / C0).powi(2);
    let kx = asm.k_pml_red.matvec(x_red);
    let mx = asm.m_pml_red.matvec(x_red);
    let mut q = 0.0_f64;
    for i in 0..x_red.len() {
        q += (x_red[i].conj() * (kx[i] - mx[i] * k0_2)).im;
    }
    q / (2.0 * omega * MU0)
}

/// Post-processes the equilibrated scattered-field solutions `y_hat_cols` of every excitation at `omega`.
fn excitation_records(
    mesh: &Discretisation,
    asm: &DrivenAssembly,
    omega: f64,
    preps: &[PreparedExcitation],
    y_hat_cols: &[Vec<C>],
    keep_fields: bool,
) -> Vec<ExcitationRecord> {
    let sf = asm.symmetry_factor;
    asm.excitations
        .iter()
        .zip(preps)
        .zip(y_hat_cols)
        .map(|((exc, prep), y_hat)| {
            let x_red: Vec<C> =
                y_hat.iter().take(asm.nred).zip(&asm.d_ruiz[..asm.nred]).map(|(&y, &d)| y * d).collect();
            let x_full = asm.red.expand(&x_red);
            let (p_abs, p_ext) = excitation_volume_powers_ref(
                mesh,
                &asm.ned,
                exc,
                prep,
                asm.eps_cells.as_ref(),
                asm.mu_inv.as_ref(),
                &asm.pml_cells,
                &x_full,
            );
            let p_sca_pml = pml_absorbed_power(asm, omega, &x_red);
            ExcitationRecord {
                p_abs: sf * p_abs,
                p_ext: sf * p_ext,
                p_sca_pml: sf * p_sca_pml,
                intensity: prep.plane_wave_intensity(),
                p_dipole_bg: prep.dipole_power(),
                x_red: keep_fields.then_some(x_red),
            }
        })
        .collect()
}

/// Maps requested `store_fields_at` frequencies (Hz) to deduplicated nearest indices in `freqs_hz`.
pub(crate) fn resolve_store_field_indices(
    freqs_hz: &[f64],
    store_fields_at: &[f64],
) -> (BTreeSet<usize>, Vec<DiagnosticWarning>) {
    let mut out = BTreeSet::new();
    let mut warnings = Vec::new();
    if freqs_hz.is_empty() || store_fields_at.is_empty() {
        return (out, warnings);
    }
    let f_lo = freqs_hz.iter().copied().fold(f64::INFINITY, f64::min);
    let f_hi = freqs_hz.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    for &f_req in store_fields_at {
        if let Some((idx, &f_best)) =
            freqs_hz.iter().enumerate().min_by(|(_, a), (_, b)| (*a - f_req).abs().total_cmp(&(*b - f_req).abs()))
        {
            out.insert(idx);
            if f_req < f_lo * (1.0 - 1e-3) || f_req > f_hi * (1.0 + 1e-3) {
                warnings.push(DiagnosticWarning {
                    code: "driven_snapshot_freq_snapped".into(),
                    severity: DiagnosticSeverity::Info,
                    message: format!(
                        "store_fields_at frequency {f_req:.6e} Hz lies outside sweep range [{f_lo:.6e}, {f_hi:.6e}] Hz; storing nearest sweep frequency {f_best:.6e} Hz"
                    ),
                });
            }
        }
    }
    (out, warnings)
}

/// Frequency indices whose excitation fields are emitted: explicit `store_fields_at` if non-empty,
/// else all when `n_freq * n_exc <= 8`, else the one nearest midband.
pub(crate) fn excitation_field_freqs(freqs_hz: &[f64], n_exc: usize, store_fields_at: &[f64]) -> BTreeSet<usize> {
    if n_exc == 0 || freqs_hz.is_empty() {
        return BTreeSet::new();
    }
    if !store_fields_at.is_empty() {
        return resolve_store_field_indices(freqs_hz, store_fields_at).0;
    }
    if freqs_hz.len() * n_exc <= 8 {
        return (0..freqs_hz.len()).collect();
    }
    let mid = 0.5 * (freqs_hz[0] + freqs_hz[freqs_hz.len() - 1]);
    let best = (0..freqs_hz.len()).min_by(|&a, &b| (freqs_hz[a] - mid).abs().total_cmp(&(freqs_hz[b] - mid).abs()));
    best.into_iter().collect()
}

/// Zeroes the rows and columns of Floquet channels that are evanescent at `omega` (they carry no power there).
fn zero_inactive_channels(asm: &DrivenAssembly, omega: f64, s_k: &mut [Vec<C>]) {
    if asm.floquet_ports.is_empty() {
        return;
    }
    let active: Vec<bool> = asm.ports.iter().map(|p| p.is_active(omega, &asm.floquet_ports)).collect();
    for p in 0..s_k.len() {
        for q in 0..s_k[p].len() {
            if !active[p] || !active[q] {
                s_k[p][q] = c(0.0, 0.0);
            }
        }
    }
}

/// Converts modal/physical power-wave scattering `s_k` (referenced to `z_phys_k`) to circuit reference
/// impedances `z_circ_k` via `Y` when any port specifies a distinct `z0_ohm`, returning
/// `(passivity, reciprocity, s_out, z_out, y_out, report)`.
pub(crate) fn postprocess_port_matrices(
    s_k: &[Vec<C>],
    z_phys_k: &[f64],
    z_circ_k: &[f64],
) -> (f64, f64, Vec<Vec<[f64; 2]>>, Vec<Vec<[f64; 2]>>, Vec<Vec<[f64; 2]>>, NetworkConversionReport) {
    let need_renorm = z_circ_k.iter().zip(z_phys_k).any(|(&zc, &zp)| (zc - zp).abs() > 1e-12 * zc.max(zp).max(1e-30));
    if !need_renorm {
        let (pass_k, recip_k) = s_matrix_passivity_and_reciprocity(s_k);
        let (s_out, z_out, y_out, rep) = s_to_z_and_y_checked(s_k, z_circ_k);
        return (pass_k, recip_k, s_out, z_out, y_out, rep);
    }
    let (_, _, y_phys, rep_zy) = s_to_z_and_y_checked(s_k, z_phys_k);
    let y_c: Vec<Vec<C>> = y_phys.iter().map(|row| row.iter().map(|&[re, im]| c(re, im)).collect()).collect();
    let (s_out, z_out, y_out, rep_ys) = y_to_z_and_s_checked(&y_c, z_circ_k);
    let s_renorm: Vec<Vec<C>> = s_out.iter().map(|row| row.iter().map(|&[re, im]| c(re, im)).collect()).collect();
    let (pass_k, recip_k) = s_matrix_passivity_and_reciprocity(&s_renorm);
    let rep = NetworkConversionReport {
        used_regularization: rep_zy.used_regularization || rep_ys.used_regularization,
        singular_fallback: rep_zy.singular_fallback || rep_ys.singular_fallback,
        max_solve_residual: rep_zy.max_solve_residual.max(rep_ys.max_solve_residual),
        max_pivot_ratio: rep_zy.max_pivot_ratio.max(rep_ys.max_pivot_ratio),
        warning_messages: rep_zy.warning_messages.into_iter().chain(rep_ys.warning_messages).collect(),
    };
    (pass_k, recip_k, s_out, z_out, y_out, rep)
}

/// Solves a single-frequency driven field with user-specified Thevenin / Norton sources (`PCBD-8`).
///
/// For any `lumped_port` without an explicit `LumpedPortSource`, the port remains passively
/// terminated in its reference `Z_0`. Ideal voltage sources (`z_source == 0.0`) enforce
/// $\hat{\mathbf{b}}_p^T \hat{\mathbf{y}} = V_{\text{src}}$ via one bordered Lagrange multiplier.
fn solve_lumped_thevenin_field(asm: &DrivenAssembly, omega: f64) -> Result<(Vec<C>, serde_json::Value), String> {
    let f_hz = omega / (2.0 * PI);
    let n_sys = asm.n_sys();
    let c_ovr = asm.c_tot_hat_at(f_hz)?;
    let a_base = asm.assemble_matrix_at_with_c_checked(omega, c_ovr.as_ref())?;

    #[derive(Clone, Copy)]
    enum PortSolveMode {
        IdealVoltage { aux: usize, alpha: f64, v_src: C, z0: f64 },
        FiniteBordered { v_src: C, z_src: f64 },
        FiniteMatched { v_src: C, z_src: f64 },
        Passive { z0: f64 },
    }

    let mut modes = Vec::with_capacity(asm.ports.len());
    let mut n_ext = n_sys;
    for port in &asm.ports {
        let DrivenPortKind::Lumped { z0 } = port.kind else {
            continue;
        };
        let Some(src) = asm.lumped_port_sources.get(&port.name) else {
            modes.push((port, PortSolveMode::Passive { z0 }));
            continue;
        };
        let v_src = c(src.v_source[0], src.v_source[1]);
        let z_src = src.z_source.unwrap_or(z0);
        if !z_src.is_finite() || z_src < 0.0 {
            return Err(format!("lumped_port '{}' has invalid z_source {z_src}", port.name));
        }
        if z_src == 0.0 {
            let alpha = (omega * MU0 / z0.max(1e-30)).max(1.0);
            modes.push((port, PortSolveMode::IdealVoltage { aux: n_ext, alpha, v_src, z0 }));
            n_ext += 1;
        } else if (z_src - z0).abs() > 1e-12 * z0.max(1.0) {
            modes.push((port, PortSolveMode::FiniteBordered { v_src, z_src }));
            n_ext += 1;
        } else {
            modes.push((port, PortSolveMode::FiniteMatched { v_src, z_src }));
        }
    }

    let mut coo = femcore::linalg::csr::CCoo::new(n_ext, n_ext);
    for r in 0..a_base.nrows() {
        let (cols, vals) = a_base.row(r);
        for (&col, &val) in cols.iter().zip(vals) {
            coo.push(r, col as usize, val);
        }
    }
    let mut rhs = vec![c(0.0, 0.0); n_ext];
    let mut next_diff_aux =
        modes.iter().filter(|(_, m)| matches!(m, PortSolveMode::IdealVoltage { .. })).count() + n_sys;

    for &(port, mode) in &modes {
        let DrivenPortKind::Lumped { z0 } = port.kind else {
            continue;
        };
        match mode {
            PortSolveMode::IdealVoltage { aux, alpha, v_src, .. } => {
                for (i, &bi) in port.b_hat.iter().enumerate() {
                    if bi.abs() > 0.0 {
                        let e = c(alpha * bi, 0.0);
                        coo.push(i, aux, e);
                        coo.push(aux, i, e);
                    }
                }
                rhs[aux] = c(alpha, 0.0) * v_src;
            }
            PortSolveMode::FiniteMatched { v_src, z_src } => {
                let g = c(0.0, omega * MU0) * (v_src / z_src);
                for (i, &bi) in port.b_hat.iter().enumerate() {
                    if bi.abs() > 0.0 {
                        rhs[i] += g * bi;
                    }
                }
            }
            PortSolveMode::FiniteBordered { v_src, z_src } => {
                let aux = next_diff_aux;
                next_diff_aux += 1;
                let dy = 1.0 / z_src - 1.0 / z0;
                let alpha = (omega * MU0 * dy.abs()).max(1.0);
                for (i, &bi) in port.b_hat.iter().enumerate() {
                    if bi.abs() > 0.0 {
                        let e = c(alpha * bi, 0.0);
                        coo.push(i, aux, e);
                        coo.push(aux, i, e);
                    }
                }
                coo.push(aux, aux, c(0.0, alpha * alpha / (omega * MU0 * dy)));
                let g = c(0.0, omega * MU0) * (v_src / z_src);
                for (i, &bi) in port.b_hat.iter().enumerate() {
                    if bi.abs() > 0.0 {
                        rhs[i] += g * bi;
                    }
                }
            }
            PortSolveMode::Passive { .. } => {}
        }
    }

    let a_ext = coo.to_csr();
    let non_sym = !PromOperator::is_symmetric(asm);
    let mut sp = SparseDrivenSolver::new_with_symmetry("direct", asm.blr_tol, non_sym);
    sp.update_matrix(&a_ext)?;
    let ys = sp.solve_many(&[rhs])?;
    let y_ext = &ys[0];
    let x_red: Vec<C> = y_ext[..asm.nred].iter().zip(&asm.d_ruiz[..asm.nred]).map(|(&yi, &di)| yi * di).collect();

    let mut port_json = Vec::with_capacity(modes.len());
    for (port, mode) in modes {
        let v_term = port.recv_dot(&y_ext[..n_sys]);
        let (v_src_json, z_src_json, i_term) = match mode {
            PortSolveMode::IdealVoltage { aux, alpha, v_src, z0 } => {
                let i_in = -(c(alpha, 0.0) * y_ext[aux]) / c(0.0, omega * MU0) - v_src / z0;
                (serde_json::json!([v_src.re, v_src.im]), serde_json::json!(0.0), i_in)
            }
            PortSolveMode::FiniteBordered { v_src, z_src } | PortSolveMode::FiniteMatched { v_src, z_src } => {
                let i_in = (v_src - v_term) / z_src;
                (serde_json::json!([v_src.re, v_src.im]), serde_json::json!(z_src), i_in)
            }
            PortSolveMode::Passive { z0 } => {
                let i_in = -v_term / z0;
                (serde_json::Value::Null, serde_json::json!(z0), i_in)
            }
        };
        let p_deliv = 0.5 * (v_term * i_term.conj()).re * asm.symmetry_factor;
        port_json.push(serde_json::json!({
            "name": port.name,
            "v_source": v_src_json,
            "z_source_ohm": z_src_json,
            "v_terminal": [v_term.re, v_term.im],
            "i_terminal": [i_term.re, i_term.im],
            "p_delivered_w": p_deliv,
        }));
    }
    Ok((x_red, serde_json::json!({ "freq_hz": f_hz, "ports": port_json })))
}

fn eval_driven_sweep_pass(
    mesh: Option<&Discretisation>,
    asm: &DrivenAssembly,
    freqs_hz: &[f64],
    seed_override: Option<&[f64]>,
) -> Result<DrivenSweepCoreOut, String> {
    let n_points = freqs_hz.len();
    let omegas: Vec<f64> = freqs_hz.iter().map(|&f| 2.0 * PI * f).collect();
    let p_ports = asm.ports.len();

    let mut z0_ohm = Vec::with_capacity(n_points);
    let mut s_matrix = Vec::with_capacity(n_points);
    let mut z_matrix = Vec::with_capacity(n_points);
    let mut y_matrix = Vec::with_capacity(n_points);

    let mut hdm_solves = 0usize;
    let symbolic_count;
    let backend_name;
    let mut rom_dim = 0usize;
    let mut anchor_freqs_hz = Vec::new();
    let max_residual;
    let mut rom_sweep_seconds = 0.0_f64;
    let mut rep_freq_idx = n_points / 2;
    let mut rep_x_red: Vec<C> = vec![c(0.0, 0.0); asm.nred];

    enum DrivenSweepTier {
        Prom(f64),
        AdaptiveAaa(f64),
        UniformHdm,
    }
    let is_sheet2d_disp = asm.is_sheet2d_dispersive_multi(freqs_hz);
    let has_interior_wp = asm.has_interior_waveports();
    let is_dispersive_multi = is_sheet2d_disp
        || has_interior_wp
        || asm.has_tabulated_sparam
        || (asm.has_freq_dep_lumped && freqs_hz.windows(2).any(|w| (w[1] - w[0]).abs() > 1e-12 * w[0].abs().max(1.0)));
    let tier = match asm.sweep_mode.as_str() {
        "uniform" => DrivenSweepTier::UniformHdm,
        "prom" => {
            if p_ports == 0 {
                DrivenSweepTier::UniformHdm
            } else if !is_dispersive_multi {
                DrivenSweepTier::Prom(asm.prom_tol.unwrap_or(asm.aaa_tol))
            } else if n_points > 7 {
                DrivenSweepTier::AdaptiveAaa(asm.aaa_tol)
            } else {
                DrivenSweepTier::UniformHdm
            }
        }
        "adaptive_aaa" => {
            if p_ports > 0 && n_points > 7 {
                DrivenSweepTier::AdaptiveAaa(asm.aaa_tol)
            } else {
                DrivenSweepTier::UniformHdm
            }
        }
        "auto" => {
            if let Some(tol) = asm.prom_tol.filter(|_| p_ports > 0 && !is_dispersive_multi) {
                DrivenSweepTier::Prom(tol)
            } else if is_dispersive_multi && asm.prom_tol.is_some() && p_ports > 0 && n_points > 7 {
                DrivenSweepTier::AdaptiveAaa(asm.aaa_tol)
            } else {
                DrivenSweepTier::UniformHdm
            }
        }
        other => return Err(format!("unknown driven sweep_mode '{other}'")),
    };
    let init_solver_kind = match tier {
        DrivenSweepTier::Prom(_) => "prom_hermite_galerkin",
        DrivenSweepTier::AdaptiveAaa(_) => "adaptive_aaa_loewner",
        DrivenSweepTier::UniformHdm => "direct_lu",
    };
    let mut diag = crate::diag::EmsDiag::new(init_solver_kind);
    diag.warnings.extend(asm.init_warnings.iter().cloned());
    if matches!(tier, DrivenSweepTier::UniformHdm) && is_sheet2d_disp && asm.prom_tol.is_some() {
        diag.warnings.push(DiagnosticWarning {
            code: "sheet2d_dispersive_hdm_fallback".into(),
            severity: DiagnosticSeverity::Info,
            message: "dispersive sheet_2d without fixed f_ref requires per-frequency sigma(f) updates; solving sweep at full order (HDM) with symbolic LU reuse".into(),
        });
    }
    for wp in &asm.waveports {
        diag.max_algebraic_residual = diag.max_algebraic_residual.max(wp.max_eigen_residual);
        diag.warnings.extend(wp.warnings.iter().cloned());
    }
    let mut wp_cutoff_warn: Vec<Option<DiagnosticWarning>> = vec![None; asm.waveports.len()];
    for &w in &omegas {
        for (wi, wp) in asm.waveports.iter().enumerate() {
            if wp_cutoff_warn[wi].is_none() {
                if let (_, Some(warn)) = wp.beta_and_derivs_complex_checked(w) {
                    wp_cutoff_warn[wi] = Some(warn);
                }
            }
        }
    }
    for warn in wp_cutoff_warn.into_iter().flatten() {
        diag.warnings.push(warn);
    }

    let mut any_conv_reg = false;
    let mut any_conv_sing = false;
    let mut max_conv_res = 0.0_f64;
    let mut max_conv_pivot = 1.0_f64;
    let mut max_passivity = 0.0_f64;
    let mut max_reciprocity = 0.0_f64;
    let mut min_col_sum2 = f64::INFINITY;
    let mut saw_active_col = false;
    let mut min_lumped_s11 = f64::INFINITY;
    let mut saw_lumped_port = false;
    let mut circuit_rom: Option<CircuitRom> = None;

    let n_exc = asm.excitations.len();
    let has_explicit_snapshots = !asm.store_fields_at.is_empty();
    let (explicit_snapshot_indices, snapshot_warnings) = resolve_store_field_indices(freqs_hz, &asm.store_fields_at);
    diag.warnings.extend(snapshot_warnings);
    let field_freqs = excitation_field_freqs(freqs_hz, n_exc, &asm.store_fields_at);
    let keep_all_port_fields = !has_explicit_snapshots && p_ports > 0 && n_exc == 0 && n_points <= 8;
    let store_port_indices: BTreeSet<usize> = if p_ports > 0 && n_exc == 0 {
        if has_explicit_snapshots {
            explicit_snapshot_indices
        } else if keep_all_port_fields {
            (0..n_points).collect()
        } else {
            BTreeSet::new()
        }
    } else {
        BTreeSet::new()
    };
    let mut port_fields: Vec<(usize, Vec<C>)> = Vec::with_capacity(store_port_indices.len());
    let mut exc_records: Vec<Vec<ExcitationRecord>> = Vec::with_capacity(if n_exc > 0 { n_points } else { 0 });
    let exc_mesh = match (n_exc > 0, mesh) {
        (true, Some(m)) => Some(m),
        (true, None) => return Err("scattered-field excitations need the simplex discretisation".into()),
        _ => None,
    };

    if let DrivenSweepTier::Prom(tol) = tier {
        let mut solver = EmsPromSolver::new(asm);
        let mut min_s_metric = f64::INFINITY;
        const SWEEP_CHUNK: usize = 32;
        let seeds = seed_override.unwrap_or(&asm.seed_freqs_hz);
        let summary = run_greedy_prom_sweep(
            asm,
            &mut solver,
            freqs_hz,
            tol,
            asm.max_hdm_solves,
            asm.strict_prom_tol,
            seeds,
            |band, b_omegas, prom: &ImageProm<'_, DrivenAssembly>, xr_band| {
                let nb_pts = b_omegas.len();
                let t_post = Instant::now();
                let indices: Vec<usize> = (0..nb_pts).collect();
                let b_dim = prom.dim();
                let post_chunks = femcore::par::map_chunks(&indices, SWEEP_CHUNK, |chunk| {
                    chunk
                        .iter()
                        .map(|&k| {
                            let w = b_omegas[k];
                            let xr_k = &xr_band[k];
                            let mut z_wave_k = Vec::with_capacity(p_ports);
                            let mut z_phys_k = Vec::with_capacity(p_ports);
                            let mut z_circ_k = Vec::with_capacity(p_ports);
                            let mut z0_pairs_k = Vec::with_capacity(p_ports);
                            for port in &asm.ports {
                                let (z_wave_p, _, _, _) =
                                    port.excitation_coeffs_complex(w, &asm.waveports, &asm.floquet_ports);
                                let z_phys_p = port.phys_z0(z_wave_p.re, &asm.waveports);
                                let z_circ_p = port.circuit_z0(z_wave_p.re, &asm.waveports);
                                z_wave_k.push(z_wave_p);
                                z_phys_k.push(z_phys_p);
                                z_circ_k.push(z_circ_p);
                                z0_pairs_k.push([z_circ_p, 0.0]);
                            }
                            let b_recv = prom.b_r_recv();
                            let mut s_k = vec![vec![c(0.0, 0.0); p_ports]; p_ports];
                            for p in 0..p_ports {
                                let inv_sqrt_z_wave_p = inv_sqrt_2z_c(z_wave_k[p]);
                                for q in 0..p_ports {
                                    let mut v_pq = c(0.0, 0.0);
                                    for i in 0..b_dim {
                                        v_pq += xr_k[q][i] * b_recv[i][p];
                                    }
                                    let delta = if p == q { c(1.0, 0.0) } else { c(0.0, 0.0) };
                                    s_k[p][q] = v_pq * inv_sqrt_z_wave_p - delta;
                                }
                            }
                            zero_inactive_channels(asm, w, &mut s_k);
                            let mut k_col_min = f64::INFINITY;
                            let mut k_has_active = false;
                            for (q, port_q) in asm.ports.iter().enumerate() {
                                if port_q.is_active(w, &asm.floquet_ports) {
                                    let sum2: f64 = (0..p_ports).map(|p| s_k[p][q].norm_sqr()).sum();
                                    k_col_min = k_col_min.min(sum2);
                                    k_has_active = true;
                                }
                            }
                            let mut k_lp_min = f64::INFINITY;
                            let mut k_has_lp = false;
                            for (p, port_p) in asm.ports.iter().enumerate() {
                                if matches!(port_p.kind, DrivenPortKind::Lumped { .. }) {
                                    k_lp_min = k_lp_min.min(s_k[p][p].norm());
                                    k_has_lp = true;
                                }
                            }
                            let metric = if p_ports >= 2 { s_k[1][0].norm() } else { s_k[0][0].norm() };
                            let (pass_k, recip_k, s_out, z_out, y_out, rep) =
                                postprocess_port_matrices(&s_k, &z_phys_k, &z_circ_k);
                            (
                                z0_pairs_k,
                                s_out,
                                z_out,
                                y_out,
                                metric,
                                rep,
                                pass_k,
                                recip_k,
                                k_col_min,
                                k_has_active,
                                k_lp_min,
                                k_has_lp,
                            )
                        })
                        .collect::<Vec<_>>()
                });
                let mut band_best_local = None;
                for (
                    k_loc,
                    (
                        z0_pairs_k,
                        s_out,
                        z_out,
                        y_out,
                        metric,
                        rep,
                        pass_k,
                        recip_k,
                        k_col_min,
                        k_has_active,
                        k_lp_min,
                        k_has_lp,
                    ),
                ) in post_chunks.into_iter().flatten().enumerate()
                {
                    if k_has_active {
                        saw_active_col = true;
                        min_col_sum2 = min_col_sum2.min(k_col_min);
                    }
                    if k_has_lp {
                        saw_lumped_port = true;
                        min_lumped_s11 = min_lumped_s11.min(k_lp_min);
                    }
                    if metric < min_s_metric {
                        min_s_metric = metric;
                        rep_freq_idx = band.start + k_loc;
                        band_best_local = Some(k_loc);
                    }
                    if store_port_indices.contains(&(band.start + k_loc)) {
                        let mut x_k = prom.reconstruct_unscaled(&xr_band[k_loc][0]);
                        x_k.truncate(asm.nred);
                        port_fields.push((band.start + k_loc, x_k));
                    }
                    any_conv_reg |= rep.used_regularization;
                    any_conv_sing |= rep.singular_fallback;
                    max_conv_res = max_conv_res.max(rep.max_solve_residual);
                    max_conv_pivot = max_conv_pivot.max(rep.max_pivot_ratio);
                    max_passivity = max_passivity.max(pass_k);
                    max_reciprocity = max_reciprocity.max(recip_k);
                    z0_ohm.push(z0_pairs_k);
                    s_matrix.push(s_out);
                    z_matrix.push(z_out);
                    y_matrix.push(y_out);
                }
                if let Some(kl) = band_best_local {
                    rep_x_red = prom.reconstruct_unscaled(&xr_band[kl][0]);
                    rep_x_red.truncate(asm.nred);
                }
                if band.end == n_points {
                    circuit_rom = extract_driven_circuit_rom(asm, prom);
                }
                rom_sweep_seconds += t_post.elapsed().as_secs_f64();
                Ok(())
            },
        )?;
        let mut prom_state = solver.state.into_inner();
        symbolic_count = prom_state.slot.as_ref().map_or(0, DrivenLinearSolver::symbolic_count);
        backend_name = prom_state.slot.as_ref().map_or_else(|| "None".to_string(), DrivenLinearSolver::backend_name);
        diag.warnings.append(&mut prom_state.warnings);
        // FR-33: Drop sparse factor buffers immediately after anchor solves finish, before post-sweep & 3D CellFields.
        drop(prom_state.slot.take());
        hdm_solves = summary.hdm_solves;
        rom_dim = summary.rom_dim;
        anchor_freqs_hz = summary.anchor_freqs_hz;
        max_residual = summary.max_residual;
        rom_sweep_seconds += summary.rom_sweep_seconds;
        diag.solver_kind = format!("prom_{backend_name}");
        diag.per_mode_residuals = summary.prom_residuals;
        diag.max_algebraic_residual = diag.max_algebraic_residual.max(summary.max_hdm_residual).max(max_conv_res);
        diag.set_model_truncation_rel(max_residual);
        // Non-separable scattered-field right-hand sides are solved at full order on one factorization per frequency (FR-36).
        if let Some(m) = exc_mesh {
            let mut slot: Option<DrivenLinearSolver> = None;
            let monotonic = omegas.windows(2).all(|w| w[1] >= w[0]) || omegas.windows(2).all(|w| w[1] <= w[0]);
            for (k, &w) in omegas.iter().enumerate() {
                femcore::progress::check()?;
                let a_mat = asm.assemble_matrix_at_with_c_checked(w, None)?;
                DrivenLinearSolver::build_or_update_with_fallback(
                    &mut slot,
                    asm,
                    w,
                    &a_mat,
                    None,
                    monotonic,
                    &mut diag.warnings,
                )?;
                let (preps, cols) = excitation_rhs_hat(m, asm, w)?;
                let (y_cols, chk, _) = DrivenLinearSolver::solve_many_checked_with_fallback(
                    &mut slot,
                    asm,
                    &a_mat,
                    &cols,
                    &mut diag.warnings,
                )?;
                diag.max_algebraic_residual = diag.max_algebraic_residual.max(chk.algebraic_residual);
                exc_records.push(excitation_records(m, asm, w, &preps, &y_cols, field_freqs.contains(&k)));
            }
            hdm_solves += n_points;
        }
    } else if let DrivenSweepTier::AdaptiveAaa(aaa_tol) = tier {
        let mut solver: Option<DrivenLinearSolver> = None;
        let mut per_freq_res: Vec<f64> = Vec::new();
        let mut worst_bw = 0.0_f64;
        let mut sampled_x0: BTreeMap<u64, Vec<C>> = BTreeMap::new();
        let seeds = seed_override.unwrap_or(&asm.seed_freqs_hz);
        // Reserve 1 solve slot for rep_x_red recovery when the peak frequency wasn't directly sampled,
        // keeping total HDM solves <= asm.max_hdm_solves whenever budget >= 8.
        let aaa_max_samples =
            if !keep_all_port_fields && asm.max_hdm_solves >= 8 { asm.max_hdm_solves - 1 } else { asm.max_hdm_solves };
        let aaa_cfg =
            AdaptiveAaaConfig { tol: aaa_tol, max_samples: aaa_max_samples, n_seed: 7, seed_freqs_hz: seeds.to_vec() };
        let aaa_out = adaptive_aaa_sample(freqs_hz, p_ports, &aaa_cfg, |f_hz| {
            femcore::progress::check()?;
            let omega = 2.0 * PI * f_hz;
            let c_override = asm.c_tot_hat_at(f_hz)?;
            let a_mat = asm.assemble_matrix_at_with_c_checked(omega, c_override.as_ref())?;
            DrivenLinearSolver::build_or_update_with_fallback(
                &mut solver,
                asm,
                omega,
                &a_mat,
                c_override.as_ref(),
                false,
                &mut diag.warnings,
            )?;
            let mut z_wave_k = Vec::with_capacity(p_ports);
            let mut rhs_cols = Vec::with_capacity(p_ports);
            for port in &asm.ports {
                let (z_wave_p, _, _, _) = port.excitation_coeffs_complex(omega, &asm.waveports, &asm.floquet_ports);
                z_wave_k.push(z_wave_p);
                rhs_cols.push(port.build_rhs_hat(asm.n_sys(), omega, c(1.0, 0.0), &asm.waveports, &asm.floquet_ports));
            }
            let (y_cols, chk, it_opt) = DrivenLinearSolver::solve_many_checked_with_fallback(
                &mut solver,
                asm,
                &a_mat,
                &rhs_cols,
                &mut diag.warnings,
            )?;
            diag.absorb_direct(&chk);
            if let Some(its) = it_opt {
                diag.iterations = Some(diag.iterations.map_or(its, |prev| prev + its));
            }
            per_freq_res.push(chk.algebraic_residual);
            worst_bw = worst_bw.max(chk.algebraic_residual);
            hdm_solves += 1;

            let mut s_k = vec![vec![c(0.0, 0.0); p_ports]; p_ports];
            for p in 0..p_ports {
                for q in 0..p_ports {
                    s_k[p][q] = asm.ports[p].eval_s_entry(p == q, omega, z_wave_k[p], &y_cols[q]);
                }
            }
            zero_inactive_channels(asm, omega, &mut s_k);
            let x_red0: Vec<C> =
                y_cols[0].iter().take(asm.nred).zip(&asm.d_ruiz[..asm.nred]).map(|(&yi, &di)| yi * di).collect();
            sampled_x0.insert(f_hz.to_bits(), x_red0);
            Ok(s_k)
        })?;
        if asm.strict_prom_tol && aaa_out.max_rel_delta > aaa_tol && n_points > aaa_out.sample_count {
            return Err(format!(
                "Adaptive AAA max relative delta {:.3e} exceeded aaa_tol {:.3e} after {} HDM samples",
                aaa_out.max_rel_delta, aaa_tol, aaa_out.sample_count
            ));
        }

        let mut min_s_metric = f64::INFINITY;
        for (k, (&w, mut s_k)) in omegas.iter().zip(aaa_out.matrices).enumerate() {
            zero_inactive_channels(asm, w, &mut s_k);
            let mut z_phys_k = Vec::with_capacity(p_ports);
            let mut z_circ_k = Vec::with_capacity(p_ports);
            let mut z0_pairs_k = Vec::with_capacity(p_ports);
            for port in &asm.ports {
                let (z_wave_p, _, _, _) = port.excitation_coeffs(w, &asm.waveports, &asm.floquet_ports);
                let z_phys_p = port.phys_z0(z_wave_p, &asm.waveports);
                let z_circ_p = port.circuit_z0(z_wave_p, &asm.waveports);
                z_phys_k.push(z_phys_p);
                z_circ_k.push(z_circ_p);
                z0_pairs_k.push([z_circ_p, 0.0]);
            }
            z0_ohm.push(z0_pairs_k);
            for (q, port_q) in asm.ports.iter().enumerate() {
                if port_q.is_active(w, &asm.floquet_ports) {
                    let sum2: f64 = (0..p_ports).map(|p| s_k[p][q].norm_sqr()).sum();
                    min_col_sum2 = min_col_sum2.min(sum2);
                    saw_active_col = true;
                }
            }
            for (p, port_p) in asm.ports.iter().enumerate() {
                if matches!(port_p.kind, DrivenPortKind::Lumped { .. }) {
                    min_lumped_s11 = min_lumped_s11.min(s_k[p][p].norm());
                    saw_lumped_port = true;
                }
            }
            let metric = if p_ports >= 2 { s_k[1][0].norm() } else { s_k[0][0].norm() };
            if metric < min_s_metric {
                min_s_metric = metric;
                rep_freq_idx = k;
            }
            let (pass_k, recip_k, s_out, z_out, y_out, rep) = postprocess_port_matrices(&s_k, &z_phys_k, &z_circ_k);
            max_passivity = max_passivity.max(pass_k);
            max_reciprocity = max_reciprocity.max(recip_k);
            any_conv_reg |= rep.used_regularization;
            any_conv_sing |= rep.singular_fallback;
            max_conv_res = max_conv_res.max(rep.max_solve_residual);
            max_conv_pivot = max_conv_pivot.max(rep.max_pivot_ratio);
            s_matrix.push(s_out);
            z_matrix.push(z_out);
            y_matrix.push(y_out);
        }

        let mut fetch_port0_field = |f_hz: f64| -> Result<Vec<C>, String> {
            if let Some(x) = sampled_x0.get(&f_hz.to_bits()) {
                return Ok(x.clone());
            }
            let w = 2.0 * PI * f_hz;
            let c_override = asm.c_tot_hat_at(f_hz)?;
            let a_mat = asm.assemble_matrix_at_with_c_checked(w, c_override.as_ref())?;
            DrivenLinearSolver::build_or_update_with_fallback(
                &mut solver,
                asm,
                w,
                &a_mat,
                c_override.as_ref(),
                false,
                &mut diag.warnings,
            )?;
            let rhs0 = asm.ports[0].build_rhs_hat(asm.n_sys(), w, c(1.0, 0.0), &asm.waveports, &asm.floquet_ports);
            let (y_cols, chk, it_opt) = DrivenLinearSolver::solve_many_checked_with_fallback(
                &mut solver,
                asm,
                &a_mat,
                &[rhs0],
                &mut diag.warnings,
            )?;
            diag.absorb_direct(&chk);
            if let Some(its) = it_opt {
                diag.iterations = Some(diag.iterations.map_or(its, |prev| prev + its));
            }
            per_freq_res.push(chk.algebraic_residual);
            worst_bw = worst_bw.max(chk.algebraic_residual);
            hdm_solves += 1;
            let x_red0: Vec<C> =
                y_cols[0].iter().take(asm.nred).zip(&asm.d_ruiz[..asm.nred]).map(|(&yi, &di)| yi * di).collect();
            sampled_x0.insert(f_hz.to_bits(), x_red0.clone());
            Ok(x_red0)
        };
        if p_ports > 0 {
            rep_x_red = fetch_port0_field(freqs_hz[rep_freq_idx])?;
            for &k in &store_port_indices {
                port_fields.push((k, fetch_port0_field(freqs_hz[k])?));
            }
        }
        if let Some(m) = exc_mesh {
            let monotonic = omegas.windows(2).all(|w| w[1] >= w[0]) || omegas.windows(2).all(|w| w[1] <= w[0]);
            for (k, &w) in omegas.iter().enumerate() {
                femcore::progress::check()?;
                let c_override = asm.c_tot_hat_at(freqs_hz[k])?;
                let a_mat = asm.assemble_matrix_at_with_c_checked(w, c_override.as_ref())?;
                DrivenLinearSolver::build_or_update_with_fallback(
                    &mut solver,
                    asm,
                    w,
                    &a_mat,
                    c_override.as_ref(),
                    monotonic,
                    &mut diag.warnings,
                )?;
                let (preps, cols) = excitation_rhs_hat(m, asm, w)?;
                let (y_cols, chk, _) = DrivenLinearSolver::solve_many_checked_with_fallback(
                    &mut solver,
                    asm,
                    &a_mat,
                    &cols,
                    &mut diag.warnings,
                )?;
                diag.max_algebraic_residual = diag.max_algebraic_residual.max(chk.algebraic_residual);
                exc_records.push(excitation_records(m, asm, w, &preps, &y_cols, field_freqs.contains(&k)));
            }
            hdm_solves += n_points;
        }
        symbolic_count = solver.as_ref().map_or(0, DrivenLinearSolver::symbolic_count);
        backend_name = solver.as_ref().map_or_else(|| "None".to_string(), DrivenLinearSolver::backend_name);
        drop(solver);
        rom_dim = aaa_out.support_count;
        anchor_freqs_hz = aaa_out.sample_freqs_hz;
        max_residual = worst_bw.max(aaa_out.max_rel_delta);
        diag.solver_kind = format!("aaa_{backend_name}");
        diag.per_mode_residuals = per_freq_res;
        diag.max_algebraic_residual = diag.max_algebraic_residual.max(worst_bw).max(max_conv_res);
        diag.set_model_truncation_rel(aaa_out.max_rel_delta);
        diag.warnings.push(DiagnosticWarning {
            code: "adaptive_aaa_sweep".into(),
            severity: DiagnosticSeverity::Info,
            message: format!(
                "Adaptive AAA/Loewner sweep converged with {} HDM solves (support={}, max_rel_delta={:.2e}, tol={:.2e}, n_points={})",
                aaa_out.sample_count,
                aaa_out.support_count,
                aaa_out.max_rel_delta,
                aaa_tol,
                n_points,
            ),
        });
    } else {
        // Direct point-by-point HDM solve (prom_tol = None), reusing symbolic factorization across all frequencies
        let mut solver: Option<DrivenLinearSolver> = None;
        let monotonic = omegas.windows(2).all(|w| w[1] >= w[0]) || omegas.windows(2).all(|w| w[1] <= w[0]);
        let mut min_s_metric = f64::INFINITY;
        let mut per_freq_res = Vec::with_capacity(n_points);
        let mut worst_bw = 0.0_f64;
        for (k, &w) in omegas.iter().enumerate() {
            femcore::progress::check()?;
            let c_override = asm.c_tot_hat_at(freqs_hz[k])?;
            let a_mat = asm.assemble_matrix_at_with_c_checked(w, c_override.as_ref())?;
            DrivenLinearSolver::build_or_update_with_fallback(
                &mut solver,
                asm,
                w,
                &a_mat,
                c_override.as_ref(),
                monotonic,
                &mut diag.warnings,
            )?;
            hdm_solves += 1;
            anchor_freqs_hz.push(freqs_hz[k]);

            let mut z_wave_k = Vec::with_capacity(p_ports);
            let mut z_phys_k = Vec::with_capacity(p_ports);
            let mut z_circ_k = Vec::with_capacity(p_ports);
            let mut z0_pairs_k = Vec::with_capacity(p_ports);
            let mut rhs_cols = Vec::with_capacity(p_ports + n_exc);
            for port in &asm.ports {
                let (z_wave_p, _, _, _) = port.excitation_coeffs_complex(w, &asm.waveports, &asm.floquet_ports);
                let z_phys_p = port.phys_z0(z_wave_p.re, &asm.waveports);
                let z_circ_p = port.circuit_z0(z_wave_p.re, &asm.waveports);
                z_wave_k.push(z_wave_p);
                z_phys_k.push(z_phys_p);
                z_circ_k.push(z_circ_p);
                z0_pairs_k.push([z_circ_p, 0.0]);
                rhs_cols.push(port.build_rhs_hat(asm.n_sys(), w, c(1.0, 0.0), &asm.waveports, &asm.floquet_ports));
            }
            z0_ohm.push(z0_pairs_k);
            let preps = if let Some(m) = exc_mesh {
                let (preps, cols) = excitation_rhs_hat(m, asm, w)?;
                rhs_cols.extend(cols);
                preps
            } else {
                Vec::new()
            };

            let (mut y_cols, chk, it_opt) = DrivenLinearSolver::solve_many_checked_with_fallback(
                &mut solver,
                asm,
                &a_mat,
                &rhs_cols,
                &mut diag.warnings,
            )?;
            diag.absorb_direct(&chk);
            if let Some(its) = it_opt {
                diag.iterations = Some(diag.iterations.map_or(its, |prev| prev + its));
            }
            per_freq_res.push(chk.algebraic_residual);
            worst_bw = worst_bw.max(chk.algebraic_residual);
            if let Some(m) = exc_mesh {
                let exc_cols = y_cols.split_off(p_ports);
                exc_records.push(excitation_records(m, asm, w, &preps, &exc_cols, field_freqs.contains(&k)));
            }

            let mut s_k = vec![vec![c(0.0, 0.0); p_ports]; p_ports];
            for p in 0..p_ports {
                for q in 0..p_ports {
                    s_k[p][q] = asm.ports[p].eval_s_entry(p == q, w, z_wave_k[p], &y_cols[q]);
                }
            }
            zero_inactive_channels(asm, w, &mut s_k);
            for (q, port_q) in asm.ports.iter().enumerate() {
                if port_q.is_active(w, &asm.floquet_ports) {
                    let sum2: f64 = (0..p_ports).map(|p| s_k[p][q].norm_sqr()).sum();
                    min_col_sum2 = min_col_sum2.min(sum2);
                    saw_active_col = true;
                }
            }
            for (p, port_p) in asm.ports.iter().enumerate() {
                if matches!(port_p.kind, DrivenPortKind::Lumped { .. }) {
                    min_lumped_s11 = min_lumped_s11.min(s_k[p][p].norm());
                    saw_lumped_port = true;
                }
            }
            let metric = match p_ports {
                0 => 0.0,
                1 => s_k[0][0].norm(),
                _ => s_k[1][0].norm(),
            };
            let want_store_k = store_port_indices.contains(&k);
            if p_ports > 0 && (metric < min_s_metric || want_store_k) {
                let x_red_k: Vec<C> =
                    y_cols[0].iter().take(asm.nred).zip(&asm.d_ruiz[..asm.nred]).map(|(&yi, &di)| yi * di).collect();
                if metric < min_s_metric {
                    min_s_metric = metric;
                    rep_freq_idx = k;
                    rep_x_red = x_red_k.clone();
                }
                if want_store_k {
                    port_fields.push((k, x_red_k));
                }
            }
            let (pass_k, recip_k, s_out, z_out, y_out, rep) = postprocess_port_matrices(&s_k, &z_phys_k, &z_circ_k);
            max_passivity = max_passivity.max(pass_k);
            max_reciprocity = max_reciprocity.max(recip_k);
            any_conv_reg |= rep.used_regularization;
            any_conv_sing |= rep.singular_fallback;
            max_conv_res = max_conv_res.max(rep.max_solve_residual);
            max_conv_pivot = max_conv_pivot.max(rep.max_pivot_ratio);
            s_matrix.push(s_out);
            z_matrix.push(z_out);
            y_matrix.push(y_out);
        }
        symbolic_count = solver.as_ref().map_or(0, DrivenLinearSolver::symbolic_count);
        backend_name = solver.as_ref().map_or_else(|| "None".to_string(), DrivenLinearSolver::backend_name);
        max_residual = worst_bw;
        // FR-33: Drop sparse solver before `build_driven_solution` allocates 3D `CellFields`.
        drop(solver);
        diag.solver_kind = backend_name.clone();
        diag.per_mode_residuals = per_freq_res;
        diag.max_algebraic_residual = diag.max_algebraic_residual.max(worst_bw).max(max_conv_res);
    }

    if any_conv_sing {
        diag.warnings.push(DiagnosticWarning {
            code: "s_to_z_and_y_singular".into(),
            severity: DiagnosticSeverity::Warning,
            message: format!(
                "s_to_z_and_y_checked encountered singular (I - S) or (I + S) (max residual {max_conv_res:.2e}, max pivot ratio {max_conv_pivot:.2e})"
            ),
        });
    } else if any_conv_reg || max_conv_res > 1e-8 || max_conv_pivot > 1e8 {
        diag.warnings.push(DiagnosticWarning {
            code: "s_to_z_and_y_ill_conditioned".into(),
            severity: DiagnosticSeverity::Warning,
            message: format!(
                "s_to_z_and_y_checked detected ill-conditioning (max residual {max_conv_res:.2e}, max pivot ratio {max_conv_pivot:.2e})"
            ),
        });
    }
    diag.warnings.push(DiagnosticWarning {
        code: "s_matrix_passivity_reciprocity".into(),
        severity: DiagnosticSeverity::Info,
        message: format!(
            "passivity max sigma_max(S) = {max_passivity:.6}, reciprocity max ||S - S^T||_F / max(||S||_F, 1) = {max_reciprocity:.2e}"
        ),
    });
    if max_passivity > 1.0 + 1e-4 {
        diag.warnings.push(DiagnosticWarning {
            code: "non_passive_s_matrix".into(),
            severity: DiagnosticSeverity::Warning,
            message: format!("driven S-matrix sweep exceeds passivity bound: max sigma_max(S) = {max_passivity:.6}"),
        });
    }
    if max_reciprocity > 1e-5 {
        diag.warnings.push(DiagnosticWarning {
            code: "non_reciprocal_s_matrix".into(),
            severity: DiagnosticSeverity::Warning,
            message: format!(
                "driven S-matrix violates reciprocity: max ||S - S^T||_F / max(||S||_F, 1) = {max_reciprocity:.2e}"
            ),
        });
    }
    if saw_active_col && !asm.has_loss && !asm.has_pml && !asm.has_radiation && p_ports > 0 && min_col_sum2 < 0.995 {
        diag.warnings.push(DiagnosticWarning {
            code: "lossless_power_deficit".into(),
            severity: DiagnosticSeverity::Warning,
            message: format!(
                "lossless driven sweep without absorbers shows port power deficit: min column sum_p |S_pq|^2 = {min_col_sum2:.6}"
            ),
        });
    }
    if saw_lumped_port && min_lumped_s11 > 0.999 {
        diag.warnings.push(DiagnosticWarning {
            code: "lumped_port_high_reflection".into(),
            severity: DiagnosticSeverity::Warning,
            message: format!(
                "lumped_port reflection remains near unity across the entire sweep (min |S_pp| = {min_lumped_s11:.6}); check terminal contact with conductor/trace edges"
            ),
        });
    }

    let f_res_hz = freqs_hz[rep_freq_idx];
    let s_dip_mag = match p_ports {
        0 => 1.0,
        1 => {
            let s11 = s_matrix[rep_freq_idx][0][0];
            s11[0].hypot(s11[1])
        }
        _ => {
            let s21 = s_matrix[rep_freq_idx][1][0];
            s21[0].hypot(s21[1])
        }
    };
    let s21_min_db = 20.0 * s_dip_mag.max(1e-30).log10();

    let port_names: Vec<String> = asm.ports.iter().map(|p| p.name.clone()).collect();
    let driven_data = DrivenPortData {
        freqs_hz: freqs_hz.to_vec(),
        ports: port_names,
        z0_ohm,
        s_matrix,
        z_matrix,
        y_matrix,
        hdm_solves,
        rom_dim,
        anchor_freqs_hz,
        max_residual,
    };

    Ok(DrivenSweepCoreOut {
        driven_data,
        symbolic_count,
        backend_name,
        rom_sweep_seconds,
        s21_min_db,
        f_res_hz,
        rep_freq_idx,
        rep_x_red,
        port_fields,
        diag,
        exc_records,
        circuit_rom,
    })
}

pub(crate) fn run_driven_sweep_core(
    mesh: Option<&Discretisation>,
    asm: &DrivenAssembly,
    opts: &DrivenOptions,
) -> Result<DrivenSweepCoreOut, String> {
    let mut freqs_hz: Vec<f64> = if let Some(fs) = asm.freqs_hz.as_ref().filter(|v| !v.is_empty()) {
        fs.to_vec()
    } else {
        let n_pts = asm.n_points.max(1);
        if n_pts == 1 {
            vec![asm.f_min]
        } else {
            (0..n_pts).map(|k| asm.f_min + (asm.f_max - asm.f_min) * (k as f64) / ((n_pts - 1) as f64)).collect()
        }
    };
    let mut out = eval_driven_sweep_pass(mesh, asm, &freqs_hz, None)?;
    if opts.resonance_bisection && freqs_hz.len() >= 2 && !asm.ports.is_empty() {
        let p_ports = asm.ports.len();
        let tracked = |s_mat: &[Vec<[f64; 2]>]| -> C {
            let pair = if p_ports >= 2 { s_mat[1][0] } else { s_mat[0][0] };
            c(pair[0], pair[1])
        };
        for _depth in 0..opts.bisection_max_depth {
            let mut insert_mids = Vec::new();
            let s_vals: Vec<C> = out.driven_data.s_matrix.iter().map(|m| tracked(m)).collect();
            for k in 0..freqs_hz.len().saturating_sub(1) {
                let df = freqs_hz[k + 1] - freqs_hz[k];
                if df <= 1e-9 * freqs_hz[k].abs().max(1.0) {
                    continue;
                }
                let v0 = s_vals[k];
                let v1 = s_vals[k + 1];
                let mag_jump = (v1.norm() - v0.norm()).abs() > opts.bisection_s_dip_tol;
                let phase_jump = if v0.norm() > 1e-6 && v1.norm() > 1e-6 {
                    let ratio = v1 / v0;
                    ratio.im.atan2(ratio.re).abs() > opts.bisection_phase_jump_rad
                } else {
                    false
                };
                let dip_nbr = (k > 0
                    && s_vals[k].norm() < 0.9 * s_vals[k - 1].norm()
                    && s_vals[k].norm() <= s_vals[k + 1].norm())
                    || (k + 2 < s_vals.len()
                        && s_vals[k + 1].norm() < 0.9 * s_vals[k + 2].norm()
                        && s_vals[k + 1].norm() <= s_vals[k].norm());
                if mag_jump || phase_jump || dip_nbr {
                    insert_mids.push(0.5 * (freqs_hz[k] + freqs_hz[k + 1]));
                }
            }
            if insert_mids.is_empty() {
                break;
            }
            let mut seeds = asm.seed_freqs_hz.clone();
            for &af in &out.driven_data.anchor_freqs_hz {
                if !seeds.iter().any(|&s| (s - af).abs() <= 1e-9 * af.abs().max(1.0)) {
                    seeds.push(af);
                }
            }
            freqs_hz.extend(insert_mids);
            freqs_hz.sort_by(|a, b| a.total_cmp(b));
            freqs_hz.dedup_by(|a, b| (*a - *b).abs() <= 1e-12 * b.abs().max(1.0));
            out = eval_driven_sweep_pass(mesh, asm, &freqs_hz, Some(&seeds))?;
        }
    }
    Ok(out)
}

/// Solves a 3D `Study::Driven` frequency sweep via Hermite Tangential Galerkin PROM (`prom_tol = Some(tol)`)
/// or direct point-by-point HDM factorizations (`prom_tol = None`).
pub fn solve_driven(mesh: &Discretisation, problem: &Problem) -> Result<SolveResult, String> {
    solve_driven_with_options(mesh, problem, &DrivenOptions::default())
}

/// Like [`solve_driven`], with optional adaptive resonance-resolving frequency bisection.
pub(crate) fn resolve_driven_port_fields(
    asm: &DrivenAssembly,
    out: &DrivenSweepCoreOut,
    freqs_out: &[f64],
) -> Result<(Vec<C>, Vec<(usize, Vec<C>)>, Option<serde_json::Value>), String> {
    if asm.ports.is_empty() {
        return Ok((out.rep_x_red.clone(), Vec::new(), None));
    }
    if asm.lumped_port_sources.is_empty() {
        let port_list = if !out.port_fields.is_empty() {
            out.port_fields.clone()
        } else {
            vec![(out.rep_freq_idx, out.rep_x_red.clone())]
        };
        return Ok((out.rep_x_red.clone(), port_list, None));
    }
    let (rep_x_red, thev_meta) = solve_lumped_thevenin_field(asm, 2.0 * PI * out.f_res_hz)?;
    let port_list = if !out.port_fields.is_empty() {
        let mut out_fields = Vec::with_capacity(out.port_fields.len());
        for &(fk, _) in &out.port_fields {
            let (xk, _) = solve_lumped_thevenin_field(asm, 2.0 * PI * freqs_out[fk])?;
            out_fields.push((fk, xk));
        }
        out_fields
    } else {
        vec![(out.rep_freq_idx, rep_x_red.clone())]
    };
    Ok((rep_x_red, port_list, Some(thev_meta)))
}

/// Like [`solve_driven`], with optional adaptive resonance-resolving frequency bisection.
pub fn solve_driven_with_options(
    mesh: &Discretisation,
    problem: &Problem,
    opts: &DrivenOptions,
) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    let asm = assemble_emw_driven(mesh, problem)?;
    let out = run_driven_sweep_core(Some(mesh), &asm, opts)?;
    let freqs_out = out.driven_data.freqs_hz.clone();
    let (rep_x_red, port_list, thev_meta) = resolve_driven_port_fields(&asm, &out, &freqs_out)?;
    let (p_pml_w, layer_fraction) = compute_driven_pml_metrics(&asm, out.f_res_hz, &rep_x_red);

    let mut solutions = Vec::new();
    let mut p_loss_opt = None;
    for (fk, x_red) in &port_list {
        let f_hz = freqs_out[*fk];
        let mut sol = build_driven_solution(
            mesh,
            &asm,
            f_hz,
            x_red,
            format!("driven ({}): {:.6} GHz", asm.ports[0].name, f_hz / 1e9),
        );
        if asm.has_loss {
            let x_full = asm.red.expand(x_red);
            let eps_im_dyn = asm.effective_eps_im_at(&mesh.cell_labels, f_hz);
            let eps_im_ref = eps_im_dyn.as_ref().unwrap_or(&asm.eps_phys_im);
            let (q_opt, p_loss_w) = crate::heat_source::compute_3d_heat_source_simplex_ext(
                mesh,
                &asm.ned,
                &x_full,
                f_hz,
                &asm.pml_cells,
                eps_im_ref.as_ref(),
                asm.mur_phys.as_ref(),
                &asm.pec_labels,
                &asm.surface_impedance,
                f_hz,
                &[],
                0.0,
                &asm.sheet_2d,
                asm.imported_potential.as_deref(),
                asm.temperature_field.as_deref(),
                None,
                asm.order,
            )?;
            sol.fields.push(Field::scalar("Q_opt", "W/m^3", q_opt));
            if p_loss_opt.is_none() {
                p_loss_opt = Some(p_loss_w);
            }
        }
        solutions.push(sol);
    }
    for (k, recs) in out.exc_records.iter().enumerate() {
        for (e, rec) in recs.iter().enumerate() {
            if let Some(x_red) = &rec.x_red {
                let exc = &asm.excitations[e];
                let omega = 2.0 * PI * freqs_out[k];
                let prep = exc.excitation.prepare(omega, exc.eps_bg, exc.mu_bg)?;
                let mut exc_sol = build_excitation_solution(
                    mesh,
                    &asm,
                    exc,
                    &prep,
                    freqs_out[k],
                    x_red,
                    format!("excitation ({}): {:.6} GHz", exc.name, freqs_out[k] / 1e9),
                );
                if asm.has_loss {
                    let x_full = asm.red.expand(x_red);
                    let inc_fn = |xq: [f64; 3]| prep.field(xq).0;
                    let eps_im_dyn = asm.effective_eps_im_at(&mesh.cell_labels, freqs_out[k]);
                    let eps_im_ref = eps_im_dyn.as_ref().unwrap_or(&asm.eps_phys_im);
                    let (q_opt, p_loss_w) = crate::heat_source::compute_3d_heat_source_simplex_ext(
                        mesh,
                        &asm.ned,
                        &x_full,
                        freqs_out[k],
                        &asm.pml_cells,
                        eps_im_ref.as_ref(),
                        asm.mur_phys.as_ref(),
                        &asm.pec_labels,
                        &asm.surface_impedance,
                        freqs_out[k],
                        &[],
                        0.0,
                        &asm.sheet_2d,
                        asm.imported_potential.as_deref(),
                        asm.temperature_field.as_deref(),
                        Some(&inc_fn),
                        asm.order,
                    )?;
                    exc_sol.fields.push(Field::scalar("Q_opt", "W/m^3", q_opt));
                    if p_loss_opt.is_none() {
                        p_loss_opt = Some(p_loss_w);
                    }
                }
                solutions.push(exc_sol);
            }
        }
    }

    let n_points = out.driven_data.freqs_hz.len();
    let p_ports = asm.ports.len();
    let hdm_solves = out.driven_data.hdm_solves;
    let rom_dim = out.driven_data.rom_dim;
    let max_residual = out.driven_data.max_residual;

    let (axes, left_handed) = femcore::section::axes_of_3d_periodic(&problem.periodic, mesh);
    let mut scalars = vec![
        out.driven_data.scalar(),
        ("hdm_solves".into(), Scalar::Num(hdm_solves as f64)),
        ("symbolic_count".into(), Scalar::Num(out.symbolic_count as f64)),
        ("rom_dim".into(), Scalar::Num(rom_dim as f64)),
        ("max_prom_residual".into(), Scalar::Num(max_residual)),
        ("rom_sweep_seconds".into(), Scalar::Num(out.rom_sweep_seconds)),
        ("S21_min_dB".into(), Scalar::Num(out.s21_min_db)),
        ("f_res_Hz".into(), Scalar::Num(out.f_res_hz)),
        ("P_pml (W)".into(), Scalar::Num(p_pml_w)),
        ("layer fraction 1".into(), Scalar::Num(layer_fraction)),
        FieldFrame {
            lateral: axes[0],
            normal: axes[1],
            propagation: axes[2],
            left_handed,
            outside: crate::optical::absorbing_domains(problem),
        }
        .scalar(),
    ];
    if let Some(p_loss_w) = p_loss_opt {
        scalars.push(("P_loss (W)".into(), Scalar::Num(p_loss_w)));
    }
    if asm.has_sheets {
        scalars.push(build_tls_meta(mesh, problem).scalar());
    }
    if let Some(ref rom) = out.circuit_rom {
        scalars.push(rom.scalar());
    }
    scalars.extend(scattering_scalars(&asm, &freqs_out, &out.exc_records));
    if !asm.floquet_ports.is_empty() {
        scalars.push(diffraction_channels_scalar(&asm));
    }
    if !asm.waveports.is_empty() {
        scalars.push(waveport_modes_scalar(&asm));
    }
    if let Some(ref meta) = thev_meta {
        scalars.push(("lumped_port_excitation".into(), Scalar::Text(meta.to_string())));
    }

    let mut log = vec![format!(
        "driven sweep [{:.4}..{:.4} GHz, {} points, {} port(s), {} excitation(s), solver={}, backend={}]: {} HDM solve(s), ROM dim {}, max residual {:.2e}, ROM sweep {:.4} s",
        asm.f_min / 1e9,
        asm.f_max / 1e9,
        n_points,
        p_ports,
        asm.excitations.len(),
        asm.solver,
        out.backend_name,
        hdm_solves,
        rom_dim,
        max_residual,
        out.rom_sweep_seconds
    )];
    log.extend(waveport_log_lines(&asm));
    log.extend(crate::ibc::surface_impedance_log_lines(&asm.surface_impedance));
    for w in &out.diag.warnings {
        if matches!(
            w.code.as_str(),
            "ams_fgmres_fallback" | "auto_direct_oom_blr_fallback" | "surface_impedance_two_sided_asymmetric"
        ) {
            log.push(w.message.clone());
        }
    }
    let (diagnostics, error_budget) = out.diag.finish();

    Ok(SolveResult {
        physics: "ems".into(),
        study: "driven".into(),
        order: asm.order as u8,
        dim: 3,
        solutions,
        scalars,
        mode_scalars: Vec::new(),
        log,
        dofs: asm.n,
        seconds: t0.elapsed().as_secs_f64(),
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    })
}

/// JSON scalar `scattering` with per-excitation, per-frequency powers (W) and, for plane waves, cross-sections (m^2), plus
/// single-frequency numeric scalars `<name>: sigma_ext (m^2)` etc. (FR-36).
pub(crate) fn scattering_scalars(
    asm: &DrivenAssembly,
    freqs_hz: &[f64],
    recs: &[Vec<ExcitationRecord>],
) -> Vec<(String, Scalar)> {
    if asm.excitations.is_empty() || recs.is_empty() {
        return Vec::new();
    }
    let mut out = Vec::new();
    let mut items = Vec::with_capacity(asm.excitations.len());
    for (e, exc) in asm.excitations.iter().enumerate() {
        let col = |f: &dyn Fn(&ExcitationRecord) -> f64| -> Vec<f64> { recs.iter().map(|r| f(&r[e])).collect() };
        let p_abs = col(&|r| r.p_abs);
        let p_ext = col(&|r| r.p_ext);
        let p_sca = col(&|r| r.p_ext - r.p_abs);
        let p_pml = col(&|r| r.p_sca_pml);
        let intensity: Vec<Option<f64>> = recs.iter().map(|r| r[e].intensity).collect();
        let sig = |p: &[f64]| -> Option<Vec<f64>> {
            intensity.iter().zip(p).map(|(i, &pv)| i.filter(|&v| v > 0.0).map(|v| pv / v)).collect()
        };
        let mut item = serde_json::json!({
            "name": exc.name,
            "freqs_hz": freqs_hz,
            "P_abs_W": p_abs,
            "P_ext_W": p_ext,
            "P_sca_W": p_sca,
            "P_sca_pml_W": p_pml,
            "symmetry_factor": asm.symmetry_factor,
        });
        if let (Some(sa), Some(se), Some(ss), Some(sp)) = (sig(&p_abs), sig(&p_ext), sig(&p_sca), sig(&p_pml)) {
            item["sigma_abs_m2"] = serde_json::json!(sa);
            item["sigma_ext_m2"] = serde_json::json!(se);
            item["sigma_sca_m2"] = serde_json::json!(ss);
            item["sigma_sca_pml_m2"] = serde_json::json!(sp);
            if freqs_hz.len() == 1 {
                out.push((format!("{}: sigma_abs (m^2)", exc.name), Scalar::Num(sa[0])));
                out.push((format!("{}: sigma_ext (m^2)", exc.name), Scalar::Num(se[0])));
                out.push((format!("{}: sigma_sca (m^2)", exc.name), Scalar::Num(ss[0])));
                out.push((format!("{}: sigma_sca_pml (m^2)", exc.name), Scalar::Num(sp[0])));
            }
        }
        let p_dip: Vec<Option<f64>> = recs.iter().map(|r| r[e].p_dipole_bg).collect();
        if p_dip.iter().all(|p| p.is_some()) {
            item["P_dipole_background_W"] = serde_json::json!(p_dip);
        }
        if freqs_hz.len() == 1 {
            out.push((format!("{}: P_abs (W)", exc.name), Scalar::Num(p_abs[0])));
            out.push((format!("{}: P_ext (W)", exc.name), Scalar::Num(p_ext[0])));
            out.push((format!("{}: P_sca_pml (W)", exc.name), Scalar::Num(p_pml[0])));
        }
        items.push(item);
    }
    out.insert(0, ("scattering".into(), Scalar::Text(serde_json::json!({ "excitations": items }).to_string())));
    out
}

/// JSON scalar `diffraction_channels`: the Rayleigh-Floquet channel of every Floquet S-matrix port (FR-36).
fn diffraction_channels_scalar(asm: &DrivenAssembly) -> (String, Scalar) {
    let unit_axis = |ax: usize| -> [f64; 3] {
        let mut v = [0.0; 3];
        if ax < 3 {
            v[ax] = 1.0;
        }
        v
    };
    let cross3 = |a: [f64; 3], b: [f64; 3]| -> [f64; 3] {
        [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    };
    let mut chans = Vec::new();
    for (idx, p) in asm.ports.iter().enumerate() {
        if let DrivenPortKind::Floquet { port, harmonic } = p.kind {
            let fp = &asm.floquet_ports[port];
            let h = &fp.harmonics[harmonic];
            let a_n = unit_axis(fp.axis_n);
            let (tm_hat, te_hat) = if h.te { (cross3(h.u_hat, a_n), h.u_hat) } else { (h.u_hat, cross3(a_n, h.u_hat)) };
            chans.push(serde_json::json!({
                "index": idx,
                "name": p.name,
                "port": fp.bc.name,
                "m": h.m,
                "n": h.n,
                "pol": if h.te { "TE" } else { "TM" },
                "kt": h.kt,
                "u_hat": h.u_hat,
                "polarisation_axes": {
                    "tm_hat": tm_hat,
                    "te_hat": te_hat,
                    "axis_n": a_n,
                },
                "n_out": fp.n_out,
                "eps_r": fp.eps_r.re,
                "eps_r_im": -fp.eps_r.im,
            }));
        }
    }
    let ports: Vec<serde_json::Value> = asm
        .floquet_ports
        .iter()
        .map(|fp| {
            let a_n = unit_axis(fp.axis_n);
            let e1 = unit_axis(fp.axes_t[0]);
            let e2 = cross3(a_n, e1);
            serde_json::json!({
                "name": fp.bc.name,
                "lattice": fp.lattice,
                "kt0": fp.kt0,
                "n_harmonics": fp.harmonics.len(),
                "axis_n": fp.axis_n,
                "axes_t": fp.axes_t,
                "polarisation_axes": {
                    "normal_tm_hat": e1,
                    "normal_te_hat": e2,
                    "axis_n": a_n,
                    "basis_convention": "S[to][from]; tm_hat = kt/|kt| or axes_t[0] at normal incidence (kt=0), te_hat = axis_n x tm_hat",
                },
            })
        })
        .collect();
    ("diffraction_channels".into(), Scalar::Text(serde_json::json!({ "ports": ports, "channels": chans }).to_string()))
}

/// JSON scalar `waveport_modes`: per-waveport modal diagnostics (`kind`, `n_eff`, `z0_ohm`, `z_wave_ohm`,
/// `c_per_m`, `l_per_m`, `conductor_loops`, `facets`, `min_mode_overlap`, `max_eigen_residual`, axes).
pub(crate) fn waveport_modes_scalar(asm: &DrivenAssembly) -> (String, Scalar) {
    let omega_mid = PI * (asm.f_min + asm.f_max);
    let ports: Vec<serde_json::Value> = asm
        .waveports
        .iter()
        .map(|wp| {
            let z0_override = wp.bc.z0_ohm.filter(|&z| z.is_finite() && z > 0.0);
            let z0_ohm = z0_override.or(wp.z0_tem_ohm).unwrap_or(wp.z_wave_mid_ohm);
            let z0_source = if z0_override.is_some() {
                "override"
            } else if wp.z0_tem_ohm.is_some() {
                "tem_laplace"
            } else {
                "wave_impedance"
            };
            let beta_mid = wp.beta_and_derivs_complex(omega_mid).0.re;
            serde_json::json!({
                "name": wp.bc.name,
                "mode": wp.bc.mode,
                "kind": if wp.is_tem { "tem" } else { "guided" },
                "n_eff": wp.n_eff_mid,
                "beta_rad_per_m": beta_mid,
                "z_wave_ohm": wp.z_wave_mid_ohm,
                "z0_ohm": z0_ohm,
                "z0_source": z0_source,
                "c_per_m": wp.tem_c_per_m,
                "l_per_m": wp.tem_l_per_m,
                "conductor_loops": wp.conductor_loops,
                "facets": wp.triangles.len(),
                "min_mode_overlap": wp.min_mode_overlap,
                "max_eigen_residual": wp.max_eigen_residual,
                "n_out": wp.n_out,
                "u_hat": wp.u_hat,
                "v_hat": wp.v_hat,
            })
        })
        .collect();
    ("waveport_modes".into(), Scalar::Text(serde_json::json!({ "ports": ports }).to_string()))
}

pub(crate) fn waveport_log_lines(asm: &DrivenAssembly) -> Vec<String> {
    asm.waveports
        .iter()
        .map(|wp| {
            let kind = if wp.is_tem { "tem" } else { "guided" };
            let z0 = wp.bc.z0_ohm.filter(|&z| z.is_finite() && z > 0.0).or(wp.z0_tem_ohm).unwrap_or(wp.z_wave_mid_ohm);
            if let (Some(cp), Some(lp)) = (wp.tem_c_per_m, wp.tem_l_per_m) {
                format!(
                    "waveport '{}' [{kind}, mode={}, conductors={}, facets={}]: n_eff={:.4}, Z0={:.2} Ohm (Z_wave={:.2} Ohm), C'={:.2} pF/m, L'={:.1} nH/m",
                    wp.bc.name,
                    wp.bc.mode,
                    wp.conductor_loops,
                    wp.triangles.len(),
                    wp.n_eff_mid,
                    z0,
                    wp.z_wave_mid_ohm,
                    cp * 1e12,
                    lp * 1e9,
                )
            } else {
                format!(
                    "waveport '{}' [{kind}, mode={}, conductors={}, facets={}]: n_eff={:.4}, Z0={:.2} Ohm (Z_wave={:.2} Ohm), overlap={:.4}",
                    wp.bc.name,
                    wp.bc.mode,
                    wp.conductor_loops,
                    wp.triangles.len(),
                    wp.n_eff_mid,
                    z0,
                    wp.z_wave_mid_ohm,
                    wp.min_mode_overlap,
                )
            }
        })
        .collect()
}

/// Builds the field solution of one scattered-field excitation: total `Ex..Hz` cell fields (V/m, A/m), and, when
/// `keep_scattered`, the scattered `Esx..Hsz`; nodal `|E|`, `Re E*` of the total field (FR-36).
fn build_excitation_solution(
    mesh: &Discretisation,
    asm: &DrivenAssembly,
    exc: &ExcitationSpec,
    prep: &PreparedExcitation,
    freq_hz: f64,
    x_red: &[C],
    label: String,
) -> Solution {
    let x = asm.red.expand(&x_red[..asm.nred.min(x_red.len())]);
    let geo = geometry(mesh);
    let lamn = local_bary(3, asm.order);
    let nloc = lamn.len();
    let nc = mesh.n_cells();
    let nb = asm.ned.nb();
    let omega = (2.0 * PI * freq_hz).max(1e-300);
    let mut es = vec![[c(0.0, 0.0); 3]; nc * nloc];
    let mut et = vec![[c(0.0, 0.0); 3]; nc * nloc];
    let mut hs = vec![[c(0.0, 0.0); 3]; nc * nloc];
    let mut ht = vec![[c(0.0, 0.0); 3]; nc * nloc];
    let (mut w, mut cu) = (Vec::new(), Vec::new());
    let mut gs = [[0.0; 3]; 4];
    for ci in 0..nc {
        let gid = asm.ned.key_pairs(mesh, ci);
        for b in 0..4 {
            for kk in 0..3 {
                gs[b][kk] = geo.g[ci * 12 + b * 3 + kk];
            }
        }
        let curved = mesh.cell_is_curved(ci).then(|| CurvedTet::new(mesh.cell_geometry_nodes(ci)));
        let vs = mesh.cell(ci);
        let mui = 1.0 / *asm.mur_phys.get_cell(&mesh.cell_labels, ci);
        for (a, l) in lamn.iter().enumerate() {
            let lam = [l[0], l[1], l[2], l[3]];
            let xq = match &curved {
                Some(ct) => {
                    let gq = safe_curved_jacobian(ct, &lam, &gs);
                    basis3_keyed(asm.order, &lam, &gq, &gid, &mut w, &mut cu);
                    ct.position(&lam)
                }
                None => {
                    basis3_keyed(asm.order, &lam, &gs, &gid, &mut w, &mut cu);
                    let mut p = [0.0; 3];
                    for b in 0..4 {
                        let q = mesh.point(vs[b] as usize);
                        for kk in 0..3 {
                            p[kk] += lam[b] * q[kk];
                        }
                    }
                    p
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
            let (e_inc, curl_inc) = prep.field(xq);
            let h_inc = prep.h_field(curl_inc);
            let idx = ci * nloc + a;
            let pref = c(0.0, mui / (omega * MU0));
            for kk in 0..3 {
                et[idx][kk] = val[kk] + e_inc[kk];
                ht[idx][kk] = (cval[kk] + curl_inc[kk]) * pref;
                es[idx][kk] = val[kk];
                hs[idx][kk] = ht[idx][kk] - h_inc[kk];
            }
        }
    }
    let big =
        et.iter().flat_map(|v| v.iter()).cloned().fold(c(0.0, 0.0), |m, z| if z.norm() > m.norm() { z } else { m });
    let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
    let mag: Vec<f64> = et.iter().map(|v| (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt()).collect();
    let s = 1.0 / mag.iter().cloned().fold(0.0, f64::max).max(1e-300);
    let avg = |vals: Vec<f64>| node_average(mesh, &vals.iter().map(|v| v * s).collect::<Vec<f64>>(), 1, asm.order);
    let fields = vec![
        Field::scalar("|E|", "a.u.", avg(mag)),
        Field::scalar("Re Ex", "a.u.", avg(et.iter().map(|v| (v[0] * rot).re).collect())),
        Field::scalar("Re Ey", "a.u.", avg(et.iter().map(|v| (v[1] * rot).re).collect())),
        Field::scalar("Re Ez", "a.u.", avg(et.iter().map(|v| (v[2] * rot).re).collect())),
    ];
    let mut cells = CellFields::new(mesh, asm.order);
    let mut push = |prefix: &str, unit: &str, data: &[[C; 3]]| {
        for (k, comp) in ["x", "y", "z"].iter().enumerate() {
            cells.push_complex(
                format!("{prefix}{comp}"),
                unit,
                data.iter().map(|v| v[k].re).collect(),
                data.iter().map(|v| v[k].im).collect(),
            );
        }
    };
    push("E", "V/m", &et);
    push("H", "A/m", &ht);
    if exc.keep_scattered {
        push("Es", "V/m", &es);
        push("Hs", "A/m", &hs);
    }
    Solution { label, fields, cell_fields: cell_fields_of(&cells), value: Some(freq_hz), eigenvalue: None }
}

// ------------------------------------------------------------------ Native 3D MixedDiscretisation (`Tet + Prism + Hex`) driven solver

/// Solves a 3D `Study::Driven` sweep natively on `Tet + Prism + Hex` (`MixedDiscretisation`).
pub fn solve_driven_mixed(mesh: &Mesh, mixed: &MixedDiscretisation, problem: &Problem) -> Result<SolveResult, String> {
    solve_driven_mixed_with_options(mesh, mixed, problem, &DrivenOptions::default())
}

/// Like [`solve_driven_mixed`], with optional adaptive resonance-resolving frequency bisection.
pub fn solve_driven_mixed_with_options(
    _mesh: &Mesh,
    mixed: &MixedDiscretisation,
    problem: &Problem,
    opts: &DrivenOptions,
) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    let (asm, ned_mixed) = assemble_emw_driven_mixed(mixed, problem)?;
    let out = run_driven_sweep_core(None, &asm, opts)?;
    let freqs_out = out.driven_data.freqs_hz.clone();
    let (rep_x_red, port_list, thev_meta) = resolve_driven_port_fields(&asm, &out, &freqs_out)?;
    let (p_pml_w, layer_fraction) = compute_driven_pml_metrics(&asm, out.f_res_hz, &rep_x_red);

    let mut solutions = Vec::new();
    let mut p_loss_opt = None;
    for (fk, x_red) in &port_list {
        let f_hz = freqs_out[*fk];
        let mut sol = build_driven_solution_mixed(
            mixed,
            &ned_mixed,
            &asm,
            f_hz,
            x_red,
            format!("driven ({}): {:.6} GHz", asm.ports[0].name, f_hz / 1e9),
        );
        if asm.has_loss {
            let x_full = asm.red.expand(x_red);
            let eps_im_dyn = asm.effective_eps_im_at(&mixed.cell_labels, f_hz);
            let eps_im_ref = eps_im_dyn.as_ref().unwrap_or(&asm.eps_phys_im);
            let (q_opt, p_loss_w) = crate::heat_source::compute_3d_heat_source_mixed_ext(
                mixed,
                &ned_mixed,
                &x_full,
                f_hz,
                &asm.pml_cells,
                eps_im_ref.as_ref(),
                &asm.pec_labels,
                &asm.surface_impedance,
                f_hz,
                0.0,
                &[],
                &asm.sheet_2d,
                asm.imported_potential.as_deref(),
                asm.temperature_field.as_deref(),
                asm.order,
            )?;
            sol.fields.push(Field::scalar("Q_opt", "W/m^3", q_opt));
            if p_loss_opt.is_none() {
                p_loss_opt = Some(p_loss_w);
            }
        }
        solutions.push(sol);
    }

    let n_points = out.driven_data.freqs_hz.len();
    let p_ports = asm.ports.len();
    let hdm_solves = out.driven_data.hdm_solves;
    let rom_dim = out.driven_data.rom_dim;
    let max_residual = out.driven_data.max_residual;

    let (axes, left_handed) = axes_of_3d_periodic_mixed(&problem.periodic, mixed);
    let mut scalars = vec![
        out.driven_data.scalar(),
        ("hdm_solves".into(), Scalar::Num(hdm_solves as f64)),
        ("symbolic_count".into(), Scalar::Num(out.symbolic_count as f64)),
        ("rom_dim".into(), Scalar::Num(rom_dim as f64)),
        ("max_prom_residual".into(), Scalar::Num(max_residual)),
        ("rom_sweep_seconds".into(), Scalar::Num(out.rom_sweep_seconds)),
        ("S21_min_dB".into(), Scalar::Num(out.s21_min_db)),
        ("f_res_Hz".into(), Scalar::Num(out.f_res_hz)),
        ("P_pml (W)".into(), Scalar::Num(p_pml_w)),
        ("layer fraction 1".into(), Scalar::Num(layer_fraction)),
        FieldFrame {
            lateral: axes[0],
            normal: axes[1],
            propagation: axes[2],
            left_handed,
            outside: crate::optical::absorbing_domains(problem),
        }
        .scalar(),
    ];
    if let Some(p_loss_w) = p_loss_opt {
        scalars.push(("P_loss (W)".into(), Scalar::Num(p_loss_w)));
    }
    if asm.has_sheets {
        scalars.push(build_tls_meta_mixed(mixed, problem).scalar());
    }
    if let Some(ref rom) = out.circuit_rom {
        scalars.push(rom.scalar());
    }
    if !asm.waveports.is_empty() {
        scalars.push(waveport_modes_scalar(&asm));
    }
    if let Some(ref meta) = thev_meta {
        scalars.push(("lumped_port_excitation".into(), Scalar::Text(meta.to_string())));
    }

    let mut log = vec![format!(
        "driven mixed sweep [{:.4}..{:.4} GHz, {} points, {} port(s), solver={}, backend={}]: {} HDM solve(s), ROM dim {}, max residual {:.2e}, ROM sweep {:.4} s",
        asm.f_min / 1e9,
        asm.f_max / 1e9,
        n_points,
        p_ports,
        asm.solver,
        out.backend_name,
        hdm_solves,
        rom_dim,
        max_residual,
        out.rom_sweep_seconds
    )];
    log.extend(waveport_log_lines(&asm));
    log.extend(crate::ibc::surface_impedance_log_lines(&asm.surface_impedance));
    for w in &out.diag.warnings {
        if matches!(
            w.code.as_str(),
            "ams_fgmres_fallback" | "auto_direct_oom_blr_fallback" | "surface_impedance_two_sided_asymmetric"
        ) {
            log.push(w.message.clone());
        }
    }
    let (diagnostics, error_budget) = out.diag.finish();

    Ok(SolveResult {
        physics: "ems".into(),
        study: "driven".into(),
        order: asm.order as u8,
        dim: 3,
        solutions,
        scalars,
        mode_scalars: Vec::new(),
        log,
        dofs: asm.n,
        seconds: t0.elapsed().as_secs_f64(),
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    })
}

pub fn assemble_emw_driven_mixed(
    mesh: &MixedDiscretisation,
    problem: &Problem,
) -> Result<(DrivenAssembly, NedMixed), String> {
    if mesh.dim != 3 {
        return Err("the driven study of EM waves needs a 3D mesh".into());
    }
    let Study::Driven {
        f_min: study_f_min,
        f_max: study_f_max,
        n_points: study_n_points,
        freqs_hz,
        prom_tol,
        max_hdm_solves,
        strict_prom_tol,
        seed_freqs_hz,
        store_fields_at,
        solver,
        blr_tol,
        sweep_mode,
        aaa_tol,
    } = problem.study.clone()
    else {
        return Err("assemble_emw_driven_mixed requires a Driven study".into());
    };
    if !crate::problem::DRIVEN_SWEEP_MODE_CHOICES.contains(&sweep_mode.as_str()) {
        return Err(format!("driven study: unknown sweep_mode '{sweep_mode}'"));
    }
    if !aaa_tol.is_finite() || aaa_tol <= 0.0 {
        return Err(format!("driven study requires finite aaa_tol > 0 (got {aaa_tol})"));
    }
    let (f_min, f_max, n_points) = if let Some(fs) = freqs_hz.as_ref().filter(|v| !v.is_empty()) {
        (fs[0], fs[fs.len() - 1], fs.len())
    } else {
        (study_f_min, study_f_max, study_n_points)
    };
    if !problem.diffraction_ports.is_empty() || !problem.excitations.is_empty() {
        return Err(
            "diffraction_port and scattered-field excitations need a pure tetrahedral (straight or curved) mesh; prism/hex cells are not supported yet"
                .into(),
        );
    }
    if problem.lumped_ports.is_empty() && problem.waveports.is_empty() {
        return Err("driven study requires at least one 'lumped_port' or 'waveport' boundary condition".into());
    }
    validate_port_contacts_3d_mixed(mesh, problem)?;
    let order = if problem.order == 1 { 1 } else { 2 };
    let mats = MixedCellMaterials::from_problem(mesh, problem)?;
    if solver == "ams_fgmres" && problem.lumped_elements.iter().any(lumped_element_needs_series_border) {
        return Err(
            "driven solver 'ams_fgmres' cannot be used with multi-component series lumped_element RLC branches; use 'auto', 'direct', 'lblt', or 'blr'"
                .into(),
        );
    }
    let f0 = 0.5 * (f_min + f_max);

    let mut matches = Vec::with_capacity(problem.periodic.len());
    for p in &problem.periodic {
        matches.push(match_vertices_mixed(mesh, p)?);
    }
    let vkey = vertex_keys_mixed(mesh, &matches);
    let ned = NedMixed::with_vkey(mesh, order, vkey);
    let n = ned.n_dofs;

    let has_sheets = !problem.pec.is_empty()
        || !problem.surface_impedance.is_empty()
        || !problem.lumped_jj.is_empty()
        || !problem.sheet_2d.is_empty();
    let mut has_non_symmetric_sheets = false;
    let mut sheet_driven: Option<(CCsr, Vec<crate::ibc::DrivenSheet2dFacet>)> = None;
    let mut ibc_jj = if has_sheets {
        let mut ij_tuple = assemble_ibc_and_jj_3d_mixed_driven(
            mesh,
            &ned,
            &problem.pec,
            &problem.surface_impedance,
            &problem.lumped_jj,
            f0,
        )?;
        if !problem.sheet_2d.is_empty() {
            let (c_sh, facets, non_sym) = crate::mixed_ops::assemble_sheet2d_driven_3d_mixed_with_temp(
                mesh,
                &ned,
                &problem.pec,
                &problem.sheet_2d,
                problem.imported_potential.as_deref(),
                problem.sheet2d_temperature(),
                problem.cell_temperatures.as_deref(),
                f0,
                &mut ij_tuple.0,
            )?;
            has_non_symmetric_sheets = non_sym;
            sheet_driven = Some((c_sh, facets));
        }
        Some(ij_tuple)
    } else {
        None
    };
    let has_non_recip_sparam = problem_has_non_recip_sparam(&problem.lumped_elements);
    let is_non_symmetric_mixed = mats.is_non_symmetric || has_non_symmetric_sheets || has_non_recip_sparam;
    if is_non_symmetric_mixed && solver == "lblt" {
        return Err(
            "driven solver 'lblt' cannot be used with non-symmetric or gyrotropic material tensors, Hall sheets, non-reciprocal networks, or Floquet diffraction ports (A != A^T); use 'auto', 'direct', 'blr', 'mixed', or 'ams_fgmres'"
                .into(),
        );
    }

    let periodic_labels: Vec<i32> =
        problem.periodic.iter().flat_map(|p| p.source.iter().chain(p.dest.iter()).copied()).collect();
    let ibc_labels: Vec<i32> = problem
        .surface_impedance
        .iter()
        .flat_map(|b| b.labels.iter().copied())
        .chain(problem.sheet_2d.iter().flat_map(|b| b.labels.iter().copied()))
        .collect();
    let jj_labels: Vec<i32> = problem.lumped_jj.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let lp_labels: Vec<i32> = problem.lumped_ports.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let le_labels: Vec<i32> = problem.lumped_elements.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let wp_labels: Vec<i32> = problem.waveports.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let (sym_pec, sym_pmc) = symmetry_facet_flags_mixed(mesh, problem.symmetry)?;

    let nv = mesh.n_points();
    let ne = mesh.n_edges();
    let mut fixed_set = BTreeSet::new();
    let mut fixed_verts = vec![false; nv];
    let mut fixed_edges = vec![false; ne];
    let mut fixed_quad_faces = vec![false; mesh.n_quad_faces()];
    let mut mark_facet = |f: usize, fv: &[u32], ft: FacetType| {
        for &v in fv {
            fixed_verts[v as usize] = true;
        }
        let le: &[(usize, usize)] = match ft {
            FacetType::Edge2 => &[(0, 1)],
            FacetType::Tri3 => &TRI_EDGES,
            FacetType::Quad4 => &QUAD_EDGES,
        };
        for &(i, j) in le {
            if let Some(eid) = mesh.edge_index(fv[i], fv[j]) {
                fixed_edges[eid] = true;
            }
        }
        if ft == FacetType::Quad4 {
            if let Some(qf) = mesh.quad_face_index([fv[0], fv[1], fv[2], fv[3]]) {
                fixed_quad_faces[qf] = true;
            }
        }
        let _ = f;
    };
    let mut default_pec_facets = 0usize;
    for f in 0..mesh.n_facets() {
        let label = mesh.facet_labels[f];
        if mesh.exterior_facets[f]
            && !periodic_labels.contains(&label)
            && (sym_pec[f]
                || (!problem.pmc.contains(&label)
                    && !sym_pmc[f]
                    && !ibc_labels.contains(&label)
                    && !jj_labels.contains(&label)
                    && !lp_labels.contains(&label)
                    && !le_labels.contains(&label)
                    && !wp_labels.contains(&label)
                    && !problem.radiation.contains(&label)))
        {
            if !sym_pec[f] && !problem.pec.contains(&label) {
                default_pec_facets += 1;
            }
            for d in ned.facet_dofs(mesh, f) {
                fixed_set.insert(d);
            }
            mark_facet(f, mesh.facet(f), mesh.facet_type(f));
        }
    }
    if let Some((_, ref pec_fcs, _, _)) = ibc_jj {
        for &f in pec_fcs {
            for d in ned.facet_dofs(mesh, f) {
                fixed_set.insert(d);
            }
            mark_facet(f, mesh.facet(f), mesh.facet_type(f));
        }
    }

    let fixed: Vec<usize> = fixed_set.into_iter().collect();
    let mut relations = Vec::new();
    for (p, mt) in problem.periodic.iter().zip(&matches) {
        relations.extend(ned_mixed_periodic_relations(mesh, &ned, &mt.src_facets, &mt.map, p.phase)?);
    }
    let red = femcore::periodic::Reduction::build(n, &relations, &fixed);
    let pmat = red.prolong();
    let nred = red.n_reduced();
    if nred == 0 {
        return Err("driven study has no free degrees of freedom after PEC constraints".into());
    }

    let mut init_warnings: Vec<DiagnosticWarning> = Vec::new();
    if default_pec_facets > 0 {
        init_warnings.push(DiagnosticWarning {
            code: "unassigned_outer_faces_pec".into(),
            severity: DiagnosticSeverity::Info,
            message: format!(
                "{default_pec_facets} unassigned exterior facet(s) defaulted to PEC; assign radiation, pml, pmc, or port boundaries explicitly if open boundaries are intended"
            ),
        });
    }
    collect_sheet2d_fref_warnings(&problem.sheet_2d, freqs_hz.as_ref(), f_min, f_max, &mut init_warnings);
    init_warnings.extend(crate::ibc::check_surface_impedance_asymmetric_3d_mixed(
        mesh,
        &problem.surface_impedance,
        &problem.pec,
        mats.eps_0.as_ref(),
    ));
    let mut auto_ams_fallback = false;
    let mut solver = solver;
    let (lo, hi) = mesh.bbox();
    let max_extent_m = (hi[0] - lo[0]).max(hi[1] - lo[1]).max(hi[2] - lo[2]).max(0.0);
    if solver == "auto"
        && should_auto_select_ams_fgmres(
            mesh.dim,
            nred,
            problem,
            is_non_symmetric_mixed,
            &mats.eps_0,
            &mats.mu_inv_0,
            &mats.mur_phys,
            max_extent_m,
            f_max,
        )
    {
        solver = "ams_fgmres".to_string();
        auto_ams_fallback = true;
    }

    let pml_table = EmPmlTable::from_mixed(mesh, &problem.materials, f0, false, solver == "ams_fgmres");
    if !pml_table.inactive_domains.is_empty() {
        return Err(format!(
            "pml domain(s) {:?} have no active absorbing directions (set x/y/z or coord='spherical'/'cylindrical')",
            pml_table.inactive_domains
        ));
    }
    let pml_cells = pml_table.pml_cells_mask();
    let has_pml = pml_table.has_any();
    let (k, m, pre_pml) = if has_pml {
        let (k, m, kp, mp, m_ph, m_pm_u) = assemble_maxwell_mixed_split_ref(
            mesh,
            &ned,
            mats.eps_0.as_ref(),
            mats.mu_inv_0.as_ref(),
            mats.eps_phys_re.as_ref(),
            &pml_table,
        );
        (k, m, Some((kp, mp, m_ph, m_pm_u)))
    } else {
        let (k, m) = assemble_maxwell_mixed_ref(mesh, &ned, mats.eps_0.as_ref(), mats.mu_inv_0.as_ref(), None);
        (k, m, None)
    };

    let (mut lumped_ports, _) = assemble_lumped_ports_3d_mixed(mesh, &ned, &problem.pec, &problem.lumped_ports)?;
    let (mut lumped_elements, _) =
        assemble_lumped_elements_3d_mixed(mesh, &ned, &problem.pec, &problem.lumped_elements)?;
    let c_rad_full = assemble_radiation_abc_3d_mixed(mesh, &ned, &problem.pec, &problem.radiation, &mats)?;
    let fixed_bset: BTreeSet<usize> = fixed.iter().copied().collect();
    let (mut waveports, _) = assemble_waveports_3d_mixed_with_pml(
        mesh,
        &ned,
        problem,
        f_min,
        f_max,
        has_pml.then_some(&pml_table),
        Some(&fixed_bset),
    )?;

    let mut k_tot_full = k;
    let mut m_tot_full = m;
    let mut c_tot_r_full = RCsr::zeros(n, n);

    let (jj_ports, cell_sheet, dispersive_ibc_grams) = if let Some((ref mut ij, _, _, _)) = ibc_jj {
        if ij.k_ibc_full.nnz() > 0 {
            k_tot_full = k_tot_full.add_scaled(&ij.k_ibc_full.to_complex(), c(1.0, 0.0));
        }
        if ij.k_jj_full.nnz() > 0 {
            k_tot_full = k_tot_full.add_scaled(&ij.k_jj_full.to_complex(), c(1.0, 0.0));
        }
        if ij.m_jj_full.nnz() > 0 {
            m_tot_full = m_tot_full.add_scaled(&ij.m_jj_full.to_complex(), c(1.0, 0.0));
        }
        if ij.c_ibc_full.nnz() > 0 {
            c_tot_r_full = c_tot_r_full.add_scaled(&ij.c_ibc_full, 1.0);
        }
        init_warnings.extend(ij.diag_warnings.iter().cloned());
        for port in &mut ij.jj_ports {
            port.b_red = reduce_real_vec(&red, &port.b_full);
            port.k_jj_red = reduce_real_csr(&red, &pmat, &port.k_jj_red);
            port.m_jj_red = reduce_real_csr(&red, &pmat, &port.m_jj_red);
        }
        (
            std::mem::take(&mut ij.jj_ports),
            std::mem::take(&mut ij.cell_sheet),
            std::mem::take(&mut ij.dispersive_ibc_grams),
        )
    } else {
        (Vec::new(), vec![None; mesh.n_cells()], Vec::new())
    };

    for lp in &mut lumped_ports {
        lp.b_red = reduce_real_vec(&red, &lp.b_full);
        if lp.c_port_full.nnz() > 0 {
            c_tot_r_full = c_tot_r_full.add_scaled(&lp.c_port_full, 1.0);
        }
    }
    collect_weak_contact_warnings(&lumped_ports, &mut init_warnings);
    if !lumped_elements.is_empty() {
        let (kr, cr, mr) = assemble_lumped_elements_driven_kcm(n, &red, &mut lumped_elements);
        if kr.nnz() > 0 {
            k_tot_full = k_tot_full.add_scaled(&kr.to_complex(), c(1.0, 0.0));
        }
        if cr.nnz() > 0 {
            c_tot_r_full = c_tot_r_full.add_scaled(&cr, 1.0);
        }
        if mr.nnz() > 0 {
            m_tot_full = m_tot_full.add_scaled(&mr.to_complex(), c(1.0, 0.0));
        }
    }
    if c_rad_full.nnz() > 0 {
        c_tot_r_full = c_tot_r_full.add_scaled(&c_rad_full, 1.0);
    }
    let c_sigma_full = crate::cavity::assemble_sigma_damp_mixed(mesh, &ned, &problem.materials, &pml_cells);
    if c_sigma_full.nnz() > 0 {
        c_tot_r_full = c_tot_r_full.add_scaled(&c_sigma_full, 1.0);
    }
    let sigma_phys = crate::cavity::domain_sigma_prop(&mesh.cell_labels, &problem.materials);
    let has_conductive_loss = problem.materials.has_conductive_loss();
    for wp in &mut waveports {
        if wp.interior_huygens.is_none() {
            if let Some(ref b_c_full) = wp.b_complex_full {
                wp.b_complex_red = Some(reduce_complex_vec_t(&red, b_c_full));
            } else {
                wp.b_red = reduce_real_vec(&red, &wp.b_full);
                wp.w_red = reduce_real_csr(&red, &pmat, &wp.w_full);
            }
        }
    }

    let k_tot_red = femcore::periodic::congruence(&pmat, &k_tot_full);
    let m_tot_red = femcore::periodic::congruence(&pmat, &m_tot_full);
    let (c_tot_red, mut dispersive_sheet2d) =
        build_driven_c_tot_and_dispersive_state(n, &pmat, &c_tot_r_full, &problem.sheet_2d, sheet_driven);

    let (k_pml_red, m_pml_red, m_phys_red, m_pml_phys_red) = if let Some((kp, mp, m_ph, m_pm_u)) = pre_pml {
        (
            femcore::periodic::congruence(&pmat, &kp),
            femcore::periodic::congruence(&pmat, &mp),
            femcore::periodic::congruence(&pmat, &m_ph).real_part(),
            femcore::periodic::congruence(&pmat, &m_pm_u).real_part(),
        )
    } else {
        (CCsr::zeros(0, 0), CCsr::zeros(0, 0), RCsr::zeros(0, 0), RCsr::zeros(0, 0))
    };

    let allow_bordering = solver != "ams_fgmres";
    let (mut n_aux, mut d_ruiz, mut terms_hat, mut ports, c_series_aux_hat) = equilibrate_driven_system(
        &red,
        n,
        nred,
        f0,
        &k_tot_red,
        &c_tot_red,
        &m_tot_red,
        &lumped_ports,
        &waveports,
        &lumped_elements,
        solver == "ams_fgmres",
        allow_bordering,
    );
    if let Some(ref mut ds) = dispersive_sheet2d {
        ds.c_series_aux_hat = c_series_aux_hat;
    }
    let mut dispersive_ibc_terms =
        append_dispersive_ibc_terms(&pmat, &d_ruiz, &dispersive_ibc_grams, &problem.surface_impedance, &mut terms_hat);
    let disp_dom_raw = if problem.domain_dispersions.is_empty() {
        Vec::new()
    } else {
        build_dispersive_domain_terms_raw(
            &mesh.cell_labels,
            &pml_cells,
            &mats.eps_0,
            &problem.domain_dispersions,
            |dom, proj| {
                crate::mixed_ops::assemble_cell_subset_mass_mixed_red(mesh, &ned, &pmat, proj, &|ci| {
                    !pml_cells[ci] && mesh.cell_labels[ci] == dom
                })
            },
        )
    };
    let mut dispersive_domain_terms = append_dispersive_domain_terms(&d_ruiz, &disp_dom_raw, &mut terms_hat);
    let (mut freq_dep_lumped_terms, mut has_tabulated_sparam) =
        append_freq_dep_lumped_terms(nred, &d_ruiz, &lumped_elements, &mut terms_hat);

    let ams_data = if solver == "ams_fgmres" && problem.periodic.is_empty() {
        if !fixed_verts.iter().any(|&v| v) && nv > 0 {
            fixed_verts[0] = true;
        }
        if !fixed_verts.iter().all(|&v| v) {
            if order == 1 {
                let p1 = build_ams_p1_from_masks(mesh, &ned.vkey, &fixed_edges, &fixed_verts);
                (p1.free_edges == red.roots)
                    .then_some(DrivenAmsTopology::P1 { g_red: p1.gradient_p1, edge_vecs: p1.edge_vectors })
            } else {
                let mut fixed_dofs = vec![false; n];
                for &d in &fixed {
                    fixed_dofs[d] = true;
                }
                let p2 =
                    build_ams_p2_from_masks(mesh, &ned, &fixed_dofs, &fixed_edges, &fixed_verts, &fixed_quad_faces);
                (p2.free_dofs_p2 == red.roots).then_some(DrivenAmsTopology::P2(p2.topology))
            }
        } else {
            None
        }
    } else {
        None
    };

    if auto_ams_fallback && ams_data.is_none() {
        solver = "auto".to_string();
        auto_ams_fallback = false;
        let (na_eq, d_eq, mut t_eq, p_eq, cs_eq) = equilibrate_driven_system(
            &red,
            n,
            nred,
            f0,
            &k_tot_red,
            &c_tot_red,
            &m_tot_red,
            &lumped_ports,
            &waveports,
            &lumped_elements,
            false,
            true,
        );
        n_aux = na_eq;
        dispersive_ibc_terms =
            append_dispersive_ibc_terms(&pmat, &d_eq, &dispersive_ibc_grams, &problem.surface_impedance, &mut t_eq);
        dispersive_domain_terms = append_dispersive_domain_terms(&d_eq, &disp_dom_raw, &mut t_eq);
        let (fd_eq, tab_eq) = append_freq_dep_lumped_terms(nred, &d_eq, &lumped_elements, &mut t_eq);
        freq_dep_lumped_terms = fd_eq;
        has_tabulated_sparam = tab_eq;
        d_ruiz = d_eq;
        terms_hat = t_eq;
        ports = p_eq;
        if let Some(ref mut ds) = dispersive_sheet2d {
            ds.c_series_aux_hat = cs_eq;
        }
        init_warnings.push(DiagnosticWarning {
            code: "ams_fgmres_fallback".into(),
            severity: DiagnosticSeverity::Warning,
            message: "auto-selected driven solver 'ams_fgmres' had no interior auxiliary-space topology; falling back to SparseDrivenSolver".into(),
        });
    }

    let _ = iso_mu_inv_c3;
    let has_disp_loss = problem.domain_dispersions.values().any(|d| {
        (-d.eval_scalar(c(2.0 * PI * f_min, 0.0)).im) > 1e-15 || (-d.eval_scalar(c(2.0 * PI * f_max, 0.0)).im) > 1e-15
    });
    let has_loss = problem.has_loss() || mats.has_lossy_permittivity() || has_disp_loss;
    Ok((
        DrivenAssembly {
            order,
            n,
            nred,
            n_aux,
            ned: Ned3::empty(order),
            red,
            f_min,
            f_max,
            n_points,
            freqs_hz,
            prom_tol,
            max_hdm_solves,
            strict_prom_tol,
            seed_freqs_hz,
            store_fields_at,
            solver,
            auto_ams_fallback,
            init_warnings,
            ams_max_it_override: None,
            blr_tol,
            sweep_mode,
            aaa_tol,
            d_ruiz,
            terms_hat,
            ams_data,
            ports,
            lumped_ports,
            lumped_elements,
            lumped_port_sources: problem.lumped_port_sources.clone(),
            has_radiation: !problem.radiation.is_empty(),
            waveports,
            jj_ports,
            cell_sheet,
            mu_inv: mats.mu_inv_0,
            mur_phys: mats.mur_phys,
            eps_phys_im: mats.eps_phys_im,
            sigma_phys,
            has_conductive_loss,
            pml_cells,
            pec_labels: problem.pec.clone(),
            surface_impedance: problem.surface_impedance.clone(),
            sheet_2d: problem.sheet_2d.clone(),
            imported_potential: problem.imported_potential.clone(),
            temperature_field: problem.sheet2d_temperature().map(|v| v.to_vec()),
            has_loss,
            has_sheets,
            has_non_symmetric_sheets,
            has_pml,
            is_non_symmetric: is_non_symmetric_mixed,
            k_pml_red,
            m_pml_red,
            m_phys_red,
            m_pml_phys_red,
            eps_cells: CellProp::from_cells(Vec::new()),
            excitations: Vec::new(),
            floquet_ports: Vec::new(),
            floquet_terms: Vec::new(),
            symmetry_factor: problem.symmetry.power_factor(),
            dispersive_sheet2d,
            dispersive_ibc_terms,
            domain_dispersions: problem.domain_dispersions.clone(),
            dispersive_domain_terms,
            has_freq_dep_lumped: !freq_dep_lumped_terms.is_empty(),
            freq_dep_lumped_terms,
            has_tabulated_sparam,
        },
        ned,
    ))
}

#[allow(clippy::too_many_arguments)]
fn build_driven_solution_mixed(
    mixed: &MixedDiscretisation,
    ned: &NedMixed,
    asm: &DrivenAssembly,
    freq_hz: f64,
    x_red: &[C],
    label: String,
) -> Solution {
    let x = asm.red.expand(&x_red[..asm.nred.min(x_red.len())]);
    let order = asm.order;
    let space = mixed_output_space(order);
    let nc = mixed.n_cells();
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
                eval_cell_basis_3d(mixed, ned, mc, iso, xi, &mut scratch, &mut w, &mut cu);
                let mut val = [c(0.0, 0.0); 3];
                let mut cval = [c(0.0, 0.0); 3];
                for (s, &gd) in cdofs.iter().enumerate() {
                    let coef = x[gd];
                    for kk in 0..3 {
                        val[kk] += coef * w[s][kk];
                        cval[kk] += coef * cu[s][kk];
                    }
                }
                dst[loc_i] = (val, cval);
            }
        },
    );
    let e: Vec<[C; 3]> = sampled.iter().map(|p| p.0).collect();
    let curl_e: Vec<[C; 3]> = sampled.iter().map(|p| p.1).collect();

    let big = e.iter().flat_map(|v| v.iter()).copied().filter(|z| z.is_finite()).fold(c(0.0, 0.0), |m, z| {
        if z.norm() > m.norm() {
            z
        } else {
            m
        }
    });
    let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
    let mag: Vec<f64> = e
        .iter()
        .map(|v| if v[0].is_finite() { (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt() } else { f64::NAN })
        .collect();
    let s = 1.0 / mag.iter().copied().filter(|x| x.is_finite()).fold(0.0, f64::max).max(1e-300);
    let avg = |vals: Vec<f64>| {
        let scaled: Vec<f64> = vals.iter().map(|&v| if v.is_finite() { v * s } else { f64::NAN }).collect();
        node_average_mixed(mixed, &scaled, 1, space)
    };
    let rot_re = |k: usize| -> Vec<f64> {
        e.iter().map(|v| if v[k].is_finite() { (v[k] * rot).re } else { f64::NAN }).collect()
    };

    let fields = vec![
        Field::scalar("|E|", "a.u.", avg(mag)),
        Field::scalar("Re Ex", "a.u.", avg(rot_re(0))),
        Field::scalar("Re Ey", "a.u.", avg(rot_re(1))),
        Field::scalar("Re Ez", "a.u.", avg(rot_re(2))),
    ];

    let mut cells = CellFields::new_mixed(mixed, order);
    for (k, name) in ["Ex", "Ey", "Ez"].iter().enumerate() {
        let z: Vec<C> = e.iter().map(|v| v[k]).collect();
        cells.push_complex(*name, "V/m", z.iter().map(|v| v.re).collect(), z.iter().map(|v| v.im).collect());
    }

    let omega = (2.0 * PI * freq_hz).max(1e-300);
    let h_prefactor = c(0.0, 1.0 / (omega * MU0));
    let mut h_field = vec![[c(f64::NAN, f64::NAN); 3]; nc * stride];
    for mc in 0..nc {
        let cell_nloc = lagrange_nloc(mixed.cell_type(mc), space);
        let mui = c(1.0 / *asm.mur_phys.get_cell(&mixed.cell_labels, mc), 0.0);
        for a in 0..cell_nloc {
            let idx = mc * stride + a;
            let ce = curl_e[idx];
            h_field[idx] = if asm.is_non_symmetric {
                let mce = crate::mixed_ops::c3_mul_vec(asm.mu_inv.get_cell(&mixed.cell_labels, mc), ce);
                [mce[0] * h_prefactor, mce[1] * h_prefactor, mce[2] * h_prefactor]
            } else {
                [ce[0] * mui * h_prefactor, ce[1] * mui * h_prefactor, ce[2] * mui * h_prefactor]
            };
        }
    }
    for (k, name) in ["Hx", "Hy", "Hz"].iter().enumerate() {
        let z: Vec<C> = h_field.iter().map(|v| v[k]).collect();
        cells.push_complex(*name, "A/m", z.iter().map(|v| v.re).collect(), z.iter().map(|v| v.im).collect());
    }

    Solution { label, fields, cell_fields: cell_fields_of(&cells), value: Some(freq_hz), eigenvalue: None }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::{DiffractionPortBc, WavePortBc};
    use femcore::props::Periodic;

    fn diag_c3(d0: C, d1: C, d2: C) -> C3 {
        let z = c(0.0, 0.0);
        [[d0, z, z], [z, d1, z], [z, z, d2]]
    }

    fn base_driven_problem(solver: &str, prom_tol: Option<f64>) -> Problem {
        let mut p = Problem::new(
            Study::Driven {
                f_min: 8.0e9,
                f_max: 11.0e9,
                n_points: 3,
                freqs_hz: None,
                prom_tol,
                max_hdm_solves: 6,
                strict_prom_tol: false,
                seed_freqs_hz: Vec::new(),
                store_fields_at: Vec::new(),
                solver: solver.to_string(),
                blr_tol: 0.0,
                sweep_mode: "auto".into(),
                aaa_tol: 1e-3,
            },
            2,
        );
        p.materials.default.insert("eps_r".into(), 1.0);
        p.materials.default.insert("mu_r".into(), 1.0);
        p.waveports = vec![
            WavePortBc {
                labels: vec![2],
                name: "P1".into(),
                mode: 1,
                n_eff_guess: None,
                z0_ohm: None,
                tem: false,
                interior: false,
                direction: None,
            },
            WavePortBc {
                labels: vec![5],
                name: "P2".into(),
                mode: 1,
                n_eff_guess: None,
                z0_ohm: None,
                tem: false,
                interior: false,
                direction: None,
            },
        ];
        p
    }

    #[test]
    fn auto_ams_fgmres_egm_safe_gating() {
        let prob = base_driven_problem("auto", None);
        let eps_ok = CellProp::from_cells(vec![diag_c3(c(2.2, -0.01), c(2.2, -0.01), c(2.2, -0.01))]);
        let mu_inv_ok = CellProp::from_cells(vec![diag_c3(c(1.0, 0.0), c(1.0, 0.0), c(1.0, 0.0))]);
        let mur_ok = CellProp::from_cells(vec![1.0]);
        let mur_bad = CellProp::from_cells(vec![-1.0]);

        assert!(should_auto_select_ams_fgmres(3, 50_001, &prob, false, &eps_ok, &mu_inv_ok, &mur_ok, 0.03, 11.0e9));
        assert!(!should_auto_select_ams_fgmres(2, 60_000, &prob, false, &eps_ok, &mu_inv_ok, &mur_ok, 0.03, 11.0e9));
        assert!(!should_auto_select_ams_fgmres(3, 50_000, &prob, false, &eps_ok, &mu_inv_ok, &mur_ok, 0.03, 11.0e9));
        assert!(!should_auto_select_ams_fgmres(3, 60_000, &prob, true, &eps_ok, &mu_inv_ok, &mur_ok, 0.03, 11.0e9));
        // Electrically long domain (0.20 m * sqrt(2.2) * 11 GHz / c_0 ~ 10.9 wavelengths > 3.0) stays on sparse direct
        assert!(!should_auto_select_ams_fgmres(3, 60_000, &prob, false, &eps_ok, &mu_inv_ok, &mur_ok, 0.20, 11.0e9));

        let mut prob_per = prob.clone();
        prob_per.periodic.push(Periodic { source: vec![1], dest: vec![6], phase: 0.0 });
        assert!(!should_auto_select_ams_fgmres(
            3, 60_000, &prob_per, false, &eps_ok, &mu_inv_ok, &mur_ok, 0.03, 11.0e9
        ));

        let mut prob_diff = prob.clone();
        prob_diff.diffraction_ports.push(DiffractionPortBc {
            labels: vec![3],
            name: "FP1".into(),
            m_max: Some(0),
            n_max: Some(0),
        });
        assert!(!should_auto_select_ams_fgmres(
            3, 60_000, &prob_diff, false, &eps_ok, &mu_inv_ok, &mur_ok, 0.03, 11.0e9
        ));

        // Negative-permittivity plasmonic / hyperbolic metamaterials must stay on direct solver
        let eps_eng = CellProp::from_cells(vec![diag_c3(c(-2.0, -0.1), c(-2.0, -0.1), c(-2.0, -0.1))]);
        assert!(!should_auto_select_ams_fgmres(3, 60_000, &prob, false, &eps_eng, &mu_inv_ok, &mur_ok, 0.03, 11.0e9));
        let eps_hyp = CellProp::from_cells(vec![diag_c3(c(4.0, 0.0), c(4.0, 0.0), c(-0.5, 0.0))]);
        assert!(!should_auto_select_ams_fgmres(3, 60_000, &prob, false, &eps_hyp, &mu_inv_ok, &mur_ok, 0.03, 11.0e9));
        assert!(!should_auto_select_ams_fgmres(3, 60_000, &prob, false, &eps_ok, &mu_inv_ok, &mur_bad, 0.03, 11.0e9));

        // Verify real >50,000 free-DOF 3D waveguide assembly resolves "auto" -> "ams_fgmres"
        let big_mesh = femcore::testkit::block(0.02286, 0.03, 0.01016, 12, 10, 10);
        let asm_auto = assemble_emw_driven(&big_mesh, &prob).expect("assemble >50k driven");
        assert!(asm_auto.nred > 50_000, "expected >50k free DOFs, got {}", asm_auto.nred);
        assert_eq!(asm_auto.solver, "ams_fgmres");
        assert!(asm_auto.auto_ams_fallback);
        assert!(asm_auto.ams_data.is_some());

        // Same >50,000 DOF mesh with Re(eps_r) <= 0 keeps "auto" (sparse direct)
        let mut prob_neg_eps = prob;
        prob_neg_eps.materials.default.insert("eps_r".into(), -1.5);
        prob_neg_eps.waveports.clear();
        prob_neg_eps.lumped_ports.push(crate::problem::LumpedPortBc {
            labels: vec![2],
            name: "LP1".into(),
            z0: 50.0,
            direction: [0.0, 0.0, 1.0],
            complex_damping: false,
            mode: "rect".into(),
        });
        let asm_neg = assemble_emw_driven(&big_mesh, &prob_neg_eps).expect("assemble >50k negative eps");
        assert_eq!(asm_neg.solver, "auto");
        assert!(!asm_neg.auto_ams_fallback);
    }

    #[test]
    fn auto_ams_fgmres_fallback_to_sparse_on_nonconvergence() {
        let mesh = femcore::testkit::block(0.02286, 0.025, 0.01016, 3, 3, 2);

        // 1. Direct HDM sweep fallback
        let prob_ref = base_driven_problem("direct", None);
        let asm_ref = assemble_emw_driven(&mesh, &prob_ref).unwrap();
        let out_ref = run_driven_sweep_core(Some(&mesh), &asm_ref, &DrivenOptions::default()).unwrap();

        let mut asm_fb = assemble_emw_driven(&mesh, &base_driven_problem("ams_fgmres", None)).unwrap();
        asm_fb.auto_ams_fallback = true;
        asm_fb.ams_max_it_override = Some(0);
        let out_fb = run_driven_sweep_core(Some(&mesh), &asm_fb, &DrivenOptions::default()).unwrap();
        assert!(
            out_fb.diag.warnings.iter().any(|w| w.code == "ams_fgmres_fallback"),
            "expected ams_fgmres_fallback warning, got {:?}",
            out_fb.diag.warnings
        );
        for (s_got, s_exp) in out_fb.driven_data.s_matrix.iter().zip(&out_ref.driven_data.s_matrix) {
            for (rg, re) in s_got.iter().zip(s_exp) {
                for (cg, ce) in rg.iter().zip(re) {
                    let diff = (cg[0] - ce[0]).hypot(cg[1] - ce[1]);
                    assert!(diff < 1e-9, "HDM fallback S mismatch: {cg:?} vs {ce:?} (diff {diff:e})");
                }
            }
        }

        // 2. Greedy Hermite PROM sweep fallback
        let prob_prom_ref = base_driven_problem("direct", Some(1e-4));
        let asm_prom_ref = assemble_emw_driven(&mesh, &prob_prom_ref).unwrap();
        let out_prom_ref = run_driven_sweep_core(Some(&mesh), &asm_prom_ref, &DrivenOptions::default()).unwrap();

        let mut asm_prom_fb = assemble_emw_driven(&mesh, &base_driven_problem("ams_fgmres", Some(1e-4))).unwrap();
        asm_prom_fb.auto_ams_fallback = true;
        asm_prom_fb.ams_max_it_override = Some(0);
        let out_prom_fb = run_driven_sweep_core(Some(&mesh), &asm_prom_fb, &DrivenOptions::default()).unwrap();
        assert!(
            out_prom_fb.diag.warnings.iter().any(|w| w.code == "ams_fgmres_fallback"),
            "expected ams_fgmres_fallback warning in PROM, got {:?}",
            out_prom_fb.diag.warnings
        );
        for (s_got, s_exp) in out_prom_fb.driven_data.s_matrix.iter().zip(&out_prom_ref.driven_data.s_matrix) {
            for (rg, re) in s_got.iter().zip(s_exp) {
                for (cg, ce) in rg.iter().zip(re) {
                    let diff = (cg[0] - ce[0]).hypot(cg[1] - ce[1]);
                    assert!(diff < 1e-8, "PROM fallback S mismatch: {cg:?} vs {ce:?} (diff {diff:e})");
                }
            }
        }
    }

    #[test]
    fn pcbf12_copper_roughness_and_fr_g4_djordjevic_sarkar_driven_prom_match_hdm() {
        let mesh = femcore::testkit::block(0.02286, 0.025, 0.01016, 3, 3, 2);

        // 1. PCBF-12: rough copper walls increase driven insertion loss relative to smooth copper and PROM matches HDM.
        let mut p_smooth = base_driven_problem("direct", Some(1e-5));
        p_smooth.surface_impedance.push(SurfaceImpedanceBc {
            labels: vec![1, 3, 4, 6],
            sigma: Some(5.8e7),
            mu_r: 1.0,
            roughness_model: "none".into(),
            ..Default::default()
        });
        let mut p_rough = base_driven_problem("direct", Some(1e-5));
        p_rough.surface_impedance.push(SurfaceImpedanceBc {
            labels: vec![1, 3, 4, 6],
            sigma: Some(5.8e7),
            mu_r: 1.0,
            roughness_model: "hammerstad".into(),
            roughness_rq: 2.0e-6,
            ..Default::default()
        });
        let p_rough_hdm = {
            let mut q = base_driven_problem("direct", None);
            q.surface_impedance = p_rough.surface_impedance.clone();
            q
        };
        let r_sm = run_driven_sweep_core(
            Some(&mesh),
            &assemble_emw_driven(&mesh, &p_smooth).unwrap(),
            &DrivenOptions::default(),
        )
        .unwrap();
        let r_rg_prom = run_driven_sweep_core(
            Some(&mesh),
            &assemble_emw_driven(&mesh, &p_rough).unwrap(),
            &DrivenOptions::default(),
        )
        .unwrap();
        let r_rg_hdm = run_driven_sweep_core(
            Some(&mesh),
            &assemble_emw_driven(&mesh, &p_rough_hdm).unwrap(),
            &DrivenOptions::default(),
        )
        .unwrap();
        let s21_norm = |out: &DrivenSweepCoreOut, k: usize| {
            let v = out.driven_data.s_matrix[k][1][0];
            v[0].hypot(v[1])
        };
        for k in 0..r_rg_prom.driven_data.freqs_hz.len() {
            assert!(s21_norm(&r_rg_prom, k) < s21_norm(&r_sm, k));
            assert!((s21_norm(&r_rg_prom, k) - s21_norm(&r_rg_hdm, k)).abs() < 1e-4);
        }

        // 2. FR-G-4 / PCBF-11: causal Djordjevic-Sarkar dielectric domain dispersion in driven PROM matches direct HDM.
        let f_ref = 1.0e9;
        let w_ref = 2.0 * PI * f_ref;
        let omega1 = 2.0 * PI * 1.0e3;
        let omega2 = 2.0 * PI * 1.0e12;
        let tan_d = 0.025;
        let eps_ref = 4.4;
        let atan_ref = (w_ref / omega1).atan() - (w_ref / omega2).atan();
        let k_ds = (eps_ref * tan_d) / atan_ref;
        let log_term_ref = 0.5 * ((omega2 * omega2 + w_ref * w_ref) / (omega1 * omega1 + w_ref * w_ref)).ln();
        let disp = DomainDispersion::DjordjevicSarkar { eps_ref, k_ds, omega1, omega2, log_term_ref };

        let mut p_ds = base_driven_problem("direct", Some(1e-5));
        p_ds.materials.default.insert("eps_r".into(), eps_ref);
        p_ds.domain_dispersions.insert(1, disp.clone());
        let mut p_ds_hdm = base_driven_problem("direct", None);
        p_ds_hdm.materials.default.insert("eps_r".into(), eps_ref);
        p_ds_hdm.domain_dispersions.insert(1, disp.clone());
        let out_prom =
            run_driven_sweep_core(Some(&mesh), &assemble_emw_driven(&mesh, &p_ds).unwrap(), &DrivenOptions::default())
                .unwrap();
        let out_hdm = run_driven_sweep_core(
            Some(&mesh),
            &assemble_emw_driven(&mesh, &p_ds_hdm).unwrap(),
            &DrivenOptions::default(),
        )
        .unwrap();
        for k in 0..out_prom.driven_data.freqs_hz.len() {
            let a = out_prom.driven_data.s_matrix[k][1][0];
            let b = out_hdm.driven_data.s_matrix[k][1][0];
            assert!((a[0] - b[0]).hypot(a[1] - b[1]) < 1e-4);
        }
        // Check Djordjevic-Sarkar analytic derivatives match central finite differences.
        let w0 = 2.0 * PI * 10.0e9;
        let h = 2.0e7;
        let f_p = disp.eval_scalar(c(w0 + h, 0.0));
        let f_0 = disp.eval_scalar(c(w0, 0.0));
        let f_m = disp.eval_scalar(c(w0 - h, 0.0));
        let d1_fd = (f_p - f_m) / c(2.0 * h, 0.0);
        let d2_fd = (f_p - f_0.scale(2.0) + f_m) / c(h * h, 0.0);
        let d1_an = disp.deriv_scalar(c(w0, 0.0));
        let d2_an = disp.d2eval_scalar(c(w0, 0.0));
        assert!((d1_an - d1_fd).norm() < 1e-6 * d1_fd.norm());
        assert!((d2_an - d2_fd).norm() < 1e-5 * d2_fd.norm());
    }

    #[test]
    fn driven_logs_film_model_provenance_and_warns_two_sided_asymmetric_interface() {
        let base = femcore::testkit::block_split_z(0.02286, 0.025, 0.01016, 0.00508, 0.007, 2);
        let iface_label = 99i32;
        let face_to_cells = femcore::fem::build_face_to_cells_3d(&base);
        let mut facets = base.facets.clone();
        let mut facet_labels = base.facet_labels.clone();
        let mut iface_count = 0usize;
        for (key, adj) in &face_to_cells {
            if adj.len() == 2 && base.cell_labels[adj[0].0] != base.cell_labels[adj[1].0] {
                facets.extend_from_slice(key);
                facet_labels.push(iface_label);
                iface_count += 1;
            }
        }
        assert!(iface_count > 0, "split mesh has interior interface triangles");
        let mesh = femcore::mesh::SimplexMesh::new(3, base.points, base.cells, base.cell_labels, facets, facet_labels);

        let make_prob = |eps_dom1: f64, eps_dom2: f64, film_model: &str| {
            let mut p = base_driven_problem("direct", None);
            p.order = 1;
            p.materials.set(1, "eps_r", eps_dom1);
            p.materials.set(2, "eps_r", eps_dom2);
            p.surface_impedance.push(SurfaceImpedanceBc {
                labels: vec![iface_label],
                l_k_sq: 20.0e-12,
                r_s: 1.0e-3,
                f_ref: 9.5e9,
                film_model: film_model.to_string(),
                ..Default::default()
            });
            p
        };

        // 1. Asymmetric air/substrate with default "two_sided"
        let res_asym = solve_driven(&mesh, &make_prob(11.45, 1.0, "two_sided")).unwrap();
        assert!(
            res_asym.log.iter().any(|l| l.contains("surface_impedance") && l.contains("film_model=\"two_sided\"")),
            "expected film_model=\"two_sided\" in driven log, got {:?}",
            res_asym.log
        );
        let warns_asym = &res_asym.diagnostics.as_ref().unwrap().warnings;
        assert!(
            warns_asym.iter().any(|w| {
                w.code == "surface_impedance_two_sided_asymmetric" && w.severity == DiagnosticSeverity::Info
            }),
            "expected surface_impedance_two_sided_asymmetric Info diagnostic in driven, got {warns_asym:?}"
        );

        // 2. Asymmetric air/substrate with "thin_limit" emits provenance without asymmetric warning
        let res_thin = solve_driven(&mesh, &make_prob(11.45, 1.0, "thin_limit")).unwrap();
        assert!(
            res_thin.log.iter().any(|l| l.contains("surface_impedance") && l.contains("film_model=\"thin_limit\"")),
            "expected film_model=\"thin_limit\" in driven log, got {:?}",
            res_thin.log
        );
        let warns_thin = &res_thin.diagnostics.as_ref().unwrap().warnings;
        assert!(
            !warns_thin.iter().any(|w| w.code == "surface_impedance_two_sided_asymmetric"),
            "unexpected asymmetric warning for thin_limit: {warns_thin:?}"
        );
    }

    #[test]
    fn unassigned_outer_faces_defaulting_to_pec_emit_info_diagnostic() {
        let mesh = femcore::testkit::block_split_z(0.02286, 0.025, 0.01016, 0.00508, 0.007, 2);
        let mut p_default = base_driven_problem("direct", None);
        p_default.order = 1;
        let res_unassigned = solve_driven(&mesh, &p_default).unwrap();
        let warns = &res_unassigned.diagnostics.as_ref().unwrap().warnings;
        assert!(
            warns.iter().any(|w| w.code == "unassigned_outer_faces_pec" && w.severity == DiagnosticSeverity::Info),
            "expected unassigned_outer_faces_pec diagnostic, got {warns:?}"
        );

        let ext = mesh.exterior_facets();
        let mut other_labels: Vec<i32> = ext
            .iter()
            .enumerate()
            .filter_map(|(f, &is_ext)| is_ext.then_some(mesh.facet_labels[f]))
            .filter(|l| *l != 2 && *l != 5)
            .collect();
        other_labels.sort_unstable();
        other_labels.dedup();
        let mut p_explicit = p_default;
        p_explicit.pec = other_labels;
        let res_explicit = solve_driven(&mesh, &p_explicit).unwrap();
        let warns_explicit = &res_explicit.diagnostics.as_ref().unwrap().warnings;
        assert!(
            !warns_explicit.iter().any(|w| w.code == "unassigned_outer_faces_pec"),
            "did not expect unassigned_outer_faces_pec when all outer faces have explicit PEC: {warns_explicit:?}"
        );
    }
}
