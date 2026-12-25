// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! 2.5D full-wave layered planar Method of Moments (`Study::PlanarIe`, `"planar_ie"`) via:
//! - Qin-Zhang frequency-balanced complex-symmetric A-EFIE ($\hat{\mathbf{I}} = \sqrt{k_0}\mathbf{I}$,
//!   $\hat{\mathbf{q}} = \frac{c_0}{\sqrt{k_0}}\mathbf{q}_{\text{red}}$) under $\exp(+i\omega t)$ in SI units;
//! - 2D DST/DCT Precorrected-FFT in a grounded rectangular PEC box (`DD` for scalar potential $\phi$,
//!   `ND` for $J_x/A_x$, `DN` for $J_y/A_y$) with 3x3 quadratic Lagrange projection preserving moments $0,1,2$;
//! - One-time static layered tables (`StaticGreenTable`, `StaticGridGreenTable`) and Wilton analytical
//!   near-field precorrections;
//! - Weinstein-Aronszajn single-mode cavity box-pole deflation for smooth sweeps across enclosure modes;
//! - Adaptive AAA frequency sweeps and exact Bunch-Kaufman LBLT (`<= 4096`) / matrix-free right-preconditioned
//!   `GcroDr` (`> 4096`) with sparse local `DirectSolver` preconditioning.

use crate::diag::EmsDiag;
use crate::ibc::{jj_inv_l_tot, resolve_jj_l_and_ej, EPS0, ETA0, MU0};
use crate::ports::{lumped_element_series_params, single_pi_floating_shunt_y};
use crate::problem::{
    BranchTerminalGeom, LumpedElementBc, LumpedElementTopology, PlanarIeSpec, Problem, Study, SurfaceImpedanceBc,
    Symmetry,
};
use crate::C0;
use femcore::linalg::aaa::{adaptive_aaa_sample, AdaptiveAaaConfig};
use femcore::linalg::csr::{CCoo, Coo, RCsr, C};
use femcore::linalg::driver::DirectSolver;
use femcore::linalg::faer_glue::dense_sym_lblt_solve;
use femcore::linalg::fft2d::{transform_2d_c64, BoxParity2d, StaticGridGreenTable};
use femcore::linalg::ksp::{GcroDr, GcroDrOptions, Tolerances};
use femcore::linalg::linop::{LinearOperator, Preconditioner};
use femcore::linalg::par;
use femcore::linalg::prom::{s_matrix_passivity_and_reciprocity, s_to_z_and_y_checked};
use femcore::linalg::scalar::{Scalar, C64};
use femcore::par as fem_par;
use femcore::planar::{wilton, DielectricLayer, LayeredStack, PlanarModel, StaticGreenTable};
use femcore::progress;
use nyx_physics::lumped::{branch_divergence_column, compute_pad_weights, PadProjection, TouchstoneNetwork};
use nyx_physics::{
    DiagnosticSeverity, DiagnosticWarning, DrivenPortData, Field, FieldFrame, Scalar as PhysScalar, Solution,
    SolveResult,
};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;
use std::time::Instant;

const MAX_DENSE_LBLT_DOFS: usize = 4096;
const MAX_STENCIL_DENSITY: usize = 1024;
const MAX_ADAPTIVE_GRID_N: usize = 1024;
const DEFAULT_GRID_MIN_N: usize = 64;
const DEFAULT_GRID_MAX_N: usize = 512;

/// 7-point degree-5 Dunavant quadrature on a triangle: `([lambda0, lambda1, lambda2], weight)` with `sum(w) = 1`.
fn dunavant_7() -> [([f64; 3], f64); 7] {
    let s15 = 15.0_f64.sqrt();
    let a1 = (6.0 - s15) / 21.0;
    let b1 = (9.0 + 2.0 * s15) / 21.0;
    let w1 = (155.0 - s15) / 1200.0;
    let a2 = (6.0 + s15) / 21.0;
    let b2 = (9.0 - 2.0 * s15) / 21.0;
    let w2 = (155.0 + s15) / 1200.0;
    let c = 1.0 / 3.0;
    [
        ([c, c, c], 9.0 / 40.0),
        ([b1, a1, a1], w1),
        ([a1, b1, a1], w1),
        ([a1, a1, b1], w1),
        ([b2, a2, a2], w2),
        ([a2, b2, a2], w2),
        ([a2, a2, b2], w2),
    ]
}

/// 1D quadratic Lagrange weights on grid offsets `{-1, 0, +1}` for `u = (x - x_ic) / dx`.
#[inline]
fn lagrange3_1d(u: f64) -> [f64; 3] {
    [0.5 * u * (u - 1.0), 1.0 - u * u, 0.5 * u * (u + 1.0)]
}

#[derive(Clone, Debug)]
struct TriGeom2d {
    verts: [[f64; 2]; 3],
    centroid: [f64; 2],
    area: f64,
    sheet_label: Option<i32>,
}

#[derive(Clone, Debug)]
struct Stencil3x3 {
    icx: usize,
    icy: usize,
    /// Flattened `3x3` weights (`ax * 3 + ay`) on `[icx - 1 + ax, icy - 1 + ay]`.
    w: [f64; 9],
}

#[derive(Clone, Debug)]
struct EdgeHalfSlot {
    tri: usize,
    sign: f64,
    opp_xy: [f64; 2],
    area: f64,
    stencil_x: Stencil3x3,
    stencil_y: Stencil3x3,
}

#[derive(Clone, Debug)]
struct EdgeSlot {
    length: f64,
    halves: Vec<EdgeHalfSlot>,
}

#[derive(Clone, Debug)]
enum PlanarBranchKind {
    TheveninPort { z0_ohm: f64 },
    Rlc { r_ohm: f64, l_h: f64, c_f: f64, series: bool },
    PiSingle { bc: LumpedElementBc },
    ShuntRc { g_s: f64, c_f: f64 },
    Josephson { l_j_h: f64, c_j_f: f64 },
    Tabulated { net: TouchstoneNetwork, z0_ohm: f64, sub_port: usize, partner_col: Option<usize> },
}

#[derive(Clone, Debug)]
struct AssembledBranch {
    name: String,
    kind: PlanarBranchKind,
    /// Sparse `(full_tri_idx, w_end - w_start)` so `-(d_br)^T phi = phi_start - phi_end`.
    div_col: Vec<(usize, f64)>,
    /// Start/end triangles (for component graph union; empty side represents grounded wall).
    start_tris: Vec<usize>,
    end_tris: Vec<usize>,
    touches_ground_wall: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum PoleKind {
    Tm,
    Te,
}

#[derive(Clone, Debug)]
struct DetectedBoxPole {
    kind: PoleKind,
    mx_idx: usize,
    my_idx: usize,
    omega_p: f64,
    /// Residue `R` at `omega_p`: for TM `g_phi ~ R / (1 - (w/wp)^2 + i*gamma*(w/wp))`;
    /// for TE `g_a ~ R / (1 - (w/wp)^2 + i*gamma*(w/wp))`.
    residue: f64,
    gamma_loss: f64,
    /// Normalized triangle-space (`q_red`) mode vector (`||u_hat||_2 == 1`) for TM deflation on `DD`,
    /// or `(v_x_hat, v_y_hat)` on RWG DOFs for TE deflation on `(ND, DN)`.
    mode_u_hat: Vec<f64>,
    u_norm: f64,
    mode_vx_hat: Vec<f64>,
    vx_norm: f64,
    mode_vy_hat: Vec<f64>,
    vy_norm: f64,
}

/// Stage 1 assembled planar integral-equation model (`Study::PlanarIe`).
#[derive(Clone, Debug)]
pub struct PlanarIeAssembly {
    pub spec: PlanarIeSpec,
    pub stack: LayeredStack,
    pub lossless_boxed: bool,
    pub box_origin: [f64; 2],
    pub a: f64,
    pub b: f64,
    pub mx: usize,
    pub my: usize,
    pub dx: f64,
    pub dy: f64,
    pub h_ref: f64,
    tris: Vec<TriGeom2d>,
    edges: Vec<EdgeSlot>,
    tri_stencils_phi: Vec<Stencil3x3>,
    w_phi_to_grid: RCsr,
    w_ax_to_grid: RCsr,
    w_ay_to_grid: RCsr,
    w_p_stat: Vec<f64>,
    w_l_nd_stat: Vec<f64>,
    w_l_dn_stat: Vec<f64>,
    z_near_p: RCsr,
    z_near_l: RCsr,
    z_exact_near_p: RCsr,
    z_exact_near_l: RCsr,
    /// Connected components `(tris, ref_tri_if_floating)` of `(edges UNION branches)`.
    comp_refs: Vec<Option<usize>>,
    tri_comp: Vec<usize>,
    /// Reduced charge index for each kept triangle (`None` for the dropped reference triangle of floating islands).
    tri_to_qred: Vec<Option<usize>>,
    qred_to_tri: Vec<usize>,
    d_red: RCsr,
    d_br_red: RCsr,
    n_edges: usize,
    n_qred: usize,
    n_ports: usize,
    n_branches: usize,
    branches: Vec<AssembledBranch>,
    port_names: Vec<String>,
    port_z0: Vec<f64>,
    ibc_gramians: Vec<(SurfaceImpedanceBc, RCsr)>,
    poles: Vec<DetectedBoxPole>,
    deflated_dd_bins: BTreeMap<(usize, usize), Vec<usize>>,
    deflated_nd_bins: BTreeMap<(usize, usize), Vec<usize>>,
    deflated_dn_bins: BTreeMap<(usize, usize), Vec<usize>>,
    solver_choice: String,
    grid_density_bumped: bool,
    diag_warnings: Vec<DiagnosticWarning>,
}

impl PlanarIeAssembly {
    /// Exposes the precomputed static `(DD, ND, DN)` spectral bin weights.
    pub fn static_spectral_weights(&self) -> (&[f64], &[f64], &[f64]) {
        (&self.w_p_stat, &self.w_l_nd_stat, &self.w_l_dn_stat)
    }

    /// Returns `(box_origin, a, b, mx, my)`.
    pub fn box_params(&self) -> ([f64; 2], f64, f64, usize, usize) {
        (self.box_origin, self.a, self.b, self.mx, self.my)
    }

    /// Returns precorrected triangle `W_phi` moment discrepancy `[|dM0|, |dMx|, |dMy|, |dMxx|, |dMxy|, |dMyy|]`.
    pub fn debug_phi_moment_check(&self) -> Vec<[f64; 6]> {
        self.tris
            .iter()
            .zip(&self.tri_stencils_phi)
            .map(|(tri, st)| {
                let mut m_exact = [0.0_f64; 6];
                for (lam, w) in dunavant_7() {
                    let rx = lam[0] * tri.verts[0][0] + lam[1] * tri.verts[1][0] + lam[2] * tri.verts[2][0];
                    let ry = lam[0] * tri.verts[0][1] + lam[1] * tri.verts[1][1] + lam[2] * tri.verts[2][1];
                    m_exact[0] += w;
                    m_exact[1] += w * rx;
                    m_exact[2] += w * ry;
                    m_exact[3] += w * rx * rx;
                    m_exact[4] += w * rx * ry;
                    m_exact[5] += w * ry * ry;
                }
                let mut m_grid = [0.0_f64; 6];
                for ax in 0..3 {
                    let gx = (((st.icx - 1 + ax) as f64) + 0.5) * self.dx;
                    for ay in 0..3 {
                        let gy = (((st.icy - 1 + ay) as f64) + 0.5) * self.dy;
                        let wt = st.w[ax * 3 + ay];
                        m_grid[0] += wt;
                        m_grid[1] += wt * gx;
                        m_grid[2] += wt * gy;
                        m_grid[3] += wt * gx * gx;
                        m_grid[4] += wt * gx * gy;
                        m_grid[5] += wt * gy * gy;
                    }
                }
                [
                    (m_grid[0] - m_exact[0]).abs(),
                    (m_grid[1] - m_exact[1]).abs(),
                    (m_grid[2] - m_exact[2]).abs(),
                    (m_grid[3] - m_exact[3]).abs(),
                    (m_grid[4] - m_exact[4]).abs(),
                    (m_grid[5] - m_exact[5]).abs(),
                ]
            })
            .collect()
    }
    /// Total system dimension `n_edges + n_qred + n_branches + n_pole_dofs`.
    pub fn n_sys(&self) -> usize {
        self.n_edges + self.n_qred + self.n_branches + self.n_pole_dofs()
    }

    /// Number of bordered Weinstein-Aronszajn scalar DOFs across all deflated box poles.
    pub fn n_pole_dofs(&self) -> usize {
        let mut n = 0usize;
        for p in &self.poles {
            match p.kind {
                PoleKind::Tm => n += 1,
                PoleKind::Te => {
                    if p.vx_norm > 0.0 {
                        n += 1;
                    }
                    if p.vy_norm > 0.0 {
                        n += 1;
                    }
                }
            }
        }
        n
    }

    /// Number of interior + wall half-RWG current DOFs.
    pub fn n_edges(&self) -> usize {
        self.n_edges
    }

    /// Number of reduced triangle charge DOFs.
    pub fn n_qred(&self) -> usize {
        self.n_qred
    }

    /// Number of lumped ports exposed in `DrivenPortData`.
    pub fn n_ports(&self) -> usize {
        self.n_ports
    }

    /// Frequency-balanced scaling constants `(s_I, s_q, s_b, s_beta, s_gamma)` at `omega`.
    #[inline]
    fn scales(&self, omega: f64) -> (f64, f64, f64, f64, f64) {
        let k0 = (omega / C0).max(1e-30);
        let h = self.h_ref;
        let alpha_i = 1.0 / (ETA0 * h * h * h).sqrt();
        let alpha_q = (h * h * h / ETA0).sqrt();
        let alpha_b = alpha_i * h;
        let s_i = alpha_i / k0.sqrt();
        let s_q = k0.sqrt() * alpha_q / C0;
        let s_b = alpha_b / k0.sqrt();
        let s_beta = 1.0 / (s_i * h);
        let s_gamma = 1.0 / s_i;
        (s_i, s_q, s_b, s_beta, s_gamma)
    }

    /// Applies `F: R^{n_qred} -> R^{n_tris}` (reconstructing zero-sum floating island charges).
    fn expand_charge_c(&self, q_red: &[C64], out_full: &mut [C64]) {
        out_full.fill(C64::ZERO);
        for (r, &t) in self.qred_to_tri.iter().enumerate() {
            let v = q_red[r];
            out_full[t] = v;
            if let Some(ref_t) = self.comp_refs[self.tri_comp[t]] {
                out_full[ref_t] -= v;
            }
        }
    }

    /// Applies `F^T: C^{n_tris} -> C^{n_qred}` (`phi_red[t] = phi[t] - phi[ref_t]`).
    fn restrict_potential_c(&self, phi_full: &[C64], out_red: &mut [C64]) {
        for (r, &t) in self.qred_to_tri.iter().enumerate() {
            let mut v = phi_full[t];
            if let Some(ref_t) = self.comp_refs[self.tri_comp[t]] {
                v -= phi_full[ref_t];
            }
            out_red[r] = v;
        }
    }
}

/// Stage 2 frequency-sweep output of `Study::PlanarIe`.
#[derive(Clone, Debug)]
pub struct PlanarIeSweep {
    pub driven_data: DrivenPortData,
    pub backend_name: String,
    pub s21_min_db: f64,
    pub f_res_hz: f64,
    pub rep_freq_hz: f64,
    pub rep_x_scaled: Vec<C64>,
    pub sweep_seconds: f64,
    pub worst_rel_residual: f64,
    pub total_krylov_iters: usize,
    pub diag_warnings: Vec<DiagnosticWarning>,
}

/// Maps `LayeredStack` permeabilities `(1 / mu_r)` into a dual electrostatic `LayeredStack`
/// so `StaticGreenTable::new(&dual) * (MU0 * EPS0)` evaluates the exact $M$-layer magnetostatic
/// vector potential Green's function $G_A^{\text{stat}}(\rho)$ (`A_parallel = 0` on top/bottom PEC).
fn build_mu_dual_stack(stack: &LayeredStack) -> LayeredStack {
    let layers: Vec<DielectricLayer> = stack
        .layers
        .iter()
        .map(|l| DielectricLayer {
            z0: l.z0,
            z1: l.z1,
            eps_r: 1.0 / l.mu_r.max(1e-30),
            tan_delta: 0.0,
            sigma: 0.0,
            mu_r: 1.0,
            ..l.clone()
        })
        .collect();
    LayeredStack {
        layers,
        z_sheet: stack.z_sheet,
        bottom_pec: stack.bottom_pec,
        top_pec: stack.top_pec,
        bot_eps_r: 1.0,
        bot_tan_delta: 0.0,
        bot_sigma: 0.0,
        top_eps_r: 1.0,
        top_tan_delta: 0.0,
        top_sigma: 0.0,
        top_eps_tensor: None,
        bot_eps_tensor: None,
        box_bounds: stack.box_bounds,
    }
}

fn eval_g_a_stat_spectral(mu_dual: &LayeredStack, kt: f64) -> f64 {
    MU0 * EPS0 * mu_dual.spectral_static_green(kt, mu_dual.z_sheet, mu_dual.z_sheet)
}

fn validate_problem_for_planar_ie(pm: &PlanarModel, problem: &Problem) -> Result<PlanarIeSpec, String> {
    let Study::PlanarIe(ref cfg) = problem.study else {
        return Err(format!("planar_ie requires Study::PlanarIe, got '{}'", problem.study.kind()));
    };
    if cfg.adapt_passes > 1 {
        return Err(
            "unsupported: planar_ie is a fixed-panel 2.5D MoM solver and does not support 'adapt_passes > 1'".into()
        );
    }
    if problem.order != 1 {
        return Err(format!(
            "unsupported: planar_ie uses lowest-order RWG/pulse planar bases (order = 1), not order {}",
            problem.order
        ));
    }
    if !problem.radiation.is_empty() {
        return Err(
            "unsupported: planar_ie encloses the stack in grounded PEC walls and does not support 'radiation'".into()
        );
    }
    if !problem.materials.pml.is_empty() {
        return Err("unsupported: planar_ie does not support volumetric 'pml'".into());
    }
    if !problem.waveports.is_empty() {
        return Err("unsupported: planar_ie supports lumped ports/branches only, not 'waveport'".into());
    }
    if !problem.periodic.is_empty() {
        return Err("unsupported: planar_ie does not support Floquet 'periodic' boundaries".into());
    }
    if !problem.open.is_empty() {
        return Err(
            "unsupported: planar_ie requires a closed PEC package box and does not support 'open' boundaries".into()
        );
    }
    if !problem.pmc.is_empty() {
        return Err("unsupported: planar_ie encloses the stack in grounded PEC walls and does not support 'pmc'".into());
    }
    if !problem.sheet_2d.is_empty() {
        return Err("unsupported: planar_ie does not support 'sheet_2d' conditions".into());
    }
    if !problem.diffraction_ports.is_empty() || !problem.excitations.is_empty() {
        return Err("unsupported: planar_ie does not support free-space excitations or diffraction ports".into());
    }
    if problem.symmetry != Symmetry::None {
        return Err("unsupported: planar_ie does not support midplane symmetry planes".into());
    }
    let Some(([x0, x1], [y0, y1])) = pm.stack.box_bounds else {
        return Err(
            "unsupported: planar_ie requires a grounded rectangular PEC box enclosing the stack (LayeredStack::box_bounds = Some(...))".into(),
        );
    };
    if !pm.stack.bottom_pec || !pm.stack.top_pec {
        return Err("unsupported: planar_ie requires both bottom_pec = true and top_pec = true on LayeredStack".into());
    }
    if !(x1 > x0 && y1 > y0) {
        return Err(format!("invalid PEC box_bounds [{x0}, {x1}] x [{y0}, {y1}]"));
    }
    pm.verify_topology().map_err(|e| format!("invalid PlanarModel topology: {e}"))?;
    if pm.panels.is_empty() {
        return Err("planar_ie requires at least one sheet triangle panel in PlanarModel".into());
    }
    Ok(cfg.clone())
}

fn round_pow2_clamped(val: f64, lo: usize, hi: usize) -> usize {
    let target = val.ceil().max(lo as f64) as usize;
    let mut p = lo.max(4);
    while p < target && p < hi {
        p *= 2;
    }
    p.clamp(lo, hi)
}

fn choose_initial_grid_dims(a: f64, b: f64, tris: &[TriGeom2d], req_nx: usize, req_ny: usize) -> (usize, usize) {
    if req_nx > 0 && req_ny > 0 {
        return (req_nx, req_ny);
    }
    let mut areas: Vec<f64> = tris.iter().map(|t| t.area).collect();
    areas.sort_by(|x, y| x.total_cmp(y));
    let med_area = areas[areas.len() / 2].max(1e-30);
    let h_typ = (2.0 * med_area).sqrt();
    let base_cell = (h_typ * 1.35).max(a.min(b) / (DEFAULT_GRID_MAX_N as f64));
    let auto_nx = round_pow2_clamped(a / base_cell, DEFAULT_GRID_MIN_N, DEFAULT_GRID_MAX_N);
    let auto_ny = round_pow2_clamped(b / base_cell, DEFAULT_GRID_MIN_N, DEFAULT_GRID_MAX_N);
    (if req_nx > 0 { req_nx } else { auto_nx }, if req_ny > 0 { req_ny } else { auto_ny })
}

fn build_triangle_stencil(
    verts: [[f64; 2]; 3],
    centroid: [f64; 2],
    dx: f64,
    dy: f64,
    mx: usize,
    my: usize,
    weight_fn: impl Fn([f64; 2]) -> f64,
) -> Stencil3x3 {
    let icx = (((centroid[0] / dx) - 0.5).round() as isize).clamp(1, (mx - 2) as isize) as usize;
    let icy = (((centroid[1] / dy) - 0.5).round() as isize).clamp(1, (my - 2) as isize) as usize;
    let xc = (icx as f64 + 0.5) * dx;
    let yc = (icy as f64 + 0.5) * dy;
    let mut w = [0.0_f64; 9];
    for (lam, wq) in dunavant_7() {
        let p = [
            lam[0] * verts[0][0] + lam[1] * verts[1][0] + lam[2] * verts[2][0],
            lam[0] * verts[0][1] + lam[1] * verts[1][1] + lam[2] * verts[2][1],
        ];
        let val = wq * weight_fn(p);
        let lx = lagrange3_1d((p[0] - xc) / dx);
        let ly = lagrange3_1d((p[1] - yc) / dy);
        for ax in 0..3 {
            let vx = val * lx[ax];
            for ay in 0..3 {
                w[ax * 3 + ay] += vx * ly[ay];
            }
        }
    }
    Stencil3x3 { icx, icy, w }
}

fn assemble_stencil_csr(nrows: usize, ncols: usize, rows: impl Iterator<Item = Vec<(usize, f64)>>) -> RCsr {
    let mut coo = Coo::new(nrows, ncols);
    for (row_idx, entries) in rows.enumerate() {
        for (col_idx, val) in entries {
            if val != 0.0 {
                coo.push(row_idx, col_idx, val);
            }
        }
    }
    coo.to_csr()
}

fn stencil_to_grid_entries(st: &Stencil3x3, my: usize) -> Vec<(usize, f64)> {
    let mut out = Vec::with_capacity(9);
    for ax in 0..3 {
        let ix = st.icx - 1 + ax;
        for ay in 0..3 {
            let iy = st.icy - 1 + ay;
            let v = st.w[ax * 3 + ay];
            if v != 0.0 {
                out.push((ix * my + iy, v));
            }
        }
    }
    out
}

/// Evaluates `sum_{m in st_i} sum_{n in st_j} w_i[m] * table.eval(m, n) * w_j[n]`.
#[inline]
fn eval_grid_pair_bilinear(table: &StaticGridGreenTable, si: &Stencil3x3, sj: &Stencil3x3) -> f64 {
    let mut acc = 0.0;
    for axi in 0..3 {
        let ixi = si.icx - 1 + axi;
        for ayi in 0..3 {
            let wi = si.w[axi * 3 + ayi];
            if wi == 0.0 {
                continue;
            }
            let iyi = si.icy - 1 + ayi;
            let mut inner = 0.0;
            for axj in 0..3 {
                let ixj = sj.icx - 1 + axj;
                for ayj in 0..3 {
                    let wj = sj.w[axj * 3 + ayj];
                    if wj != 0.0 {
                        inner += table.eval(ixi, iyi, ixj, sj.icy - 1 + ayj) * wj;
                    }
                }
            }
            acc += wi * inner;
        }
    }
    acc
}

/// Squared Euclidean distance from 2D point `p` to triangle `[a, b, c]`.
fn dist_sq_point_to_tri_2d(p: [f64; 2], tri: [[f64; 2]; 3]) -> f64 {
    let [a, b, c] = tri;
    let ab = [b[0] - a[0], b[1] - a[1]];
    let ac = [c[0] - a[0], c[1] - a[1]];
    let ap = [p[0] - a[0], p[1] - a[1]];
    let d1 = ab[0] * ap[0] + ab[1] * ap[1];
    let d2 = ac[0] * ap[0] + ac[1] * ap[1];
    if d1 <= 0.0 && d2 <= 0.0 {
        return ap[0] * ap[0] + ap[1] * ap[1];
    }
    let bp = [p[0] - b[0], p[1] - b[1]];
    let d3 = ab[0] * bp[0] + ab[1] * bp[1];
    let d4 = ac[0] * bp[0] + ac[1] * bp[1];
    if d3 >= 0.0 && d4 <= d3 {
        return bp[0] * bp[0] + bp[1] * bp[1];
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        let q = [a[0] + v * ab[0] - p[0], a[1] + v * ab[1] - p[1]];
        return q[0] * q[0] + q[1] * q[1];
    }
    let cp = [p[0] - c[0], p[1] - c[1]];
    let d5 = ab[0] * cp[0] + ab[1] * cp[1];
    let d6 = ac[0] * cp[0] + ac[1] * cp[1];
    if d6 >= 0.0 && d5 <= d6 {
        return cp[0] * cp[0] + cp[1] * cp[1];
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        let q = [a[0] + w * ac[0] - p[0], a[1] + w * ac[1] - p[1]];
        return q[0] * q[0] + q[1] * q[1];
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        let q = [b[0] + w * (c[0] - b[0]) - p[0], b[1] + w * (c[1] - b[1]) - p[1]];
        return q[0] * q[0] + q[1] * q[1];
    }
    0.0
}

#[derive(Clone, Debug)]
struct LocalEdgeRef {
    edge_idx: usize,
    half_idx: usize,
}

fn active_wall_mirrors(
    ci: [f64; 2],
    cj: [f64; 2],
    a: f64,
    b: f64,
    r_cut_sq: f64,
) -> (Option<(f64, i8)>, Option<(f64, i8)>) {
    // Nearest x-wall mirror (either x = 0 or x = a).
    let mx = if ci[0] + cj[0] <= (a - ci[0]) + (a - cj[0]) {
        let dx_m = ci[0] + cj[0];
        (dx_m * dx_m <= r_cut_sq).then_some((0.0, -1i8))
    } else {
        let dx_m = (a - ci[0]) + (a - cj[0]);
        (dx_m * dx_m <= r_cut_sq).then_some((a, 1i8))
    };
    let my = if ci[1] + cj[1] <= (b - ci[1]) + (b - cj[1]) {
        let dy_m = ci[1] + cj[1];
        (dy_m * dy_m <= r_cut_sq).then_some((0.0, -1i8))
    } else {
        let dy_m = (b - ci[1]) + (b - cj[1]);
        (dy_m * dy_m <= r_cut_sq).then_some((b, 1i8))
    };
    (mx, my)
}

#[inline]
fn mirror_coord(v: f64, wall: Option<(f64, i8)>) -> f64 {
    match wall {
        None => v,
        Some((w, _)) => 2.0 * w - v,
    }
}

fn eval_tri_pair_exact_static(
    ti: &TriGeom2d,
    tj: &TriGeom2d,
    p_table: &StaticGreenTable,
    c_phi_sing_scale: f64,
    a_table: &StaticGreenTable,
    mu0_eps0: f64,
    c_a_sing_scale: f64,
    a_len: f64,
    b_len: f64,
    r_cut_sq: f64,
    edges_i: &[LocalEdgeRef],
    edges_j: &[LocalEdgeRef],
    all_edges: &[EdgeSlot],
) -> (f64, Vec<f64>) {
    let dun7 = dunavant_7();
    let (mx_wall, my_wall) = active_wall_mirrors(ti.centroid, tj.centroid, a_len, b_len, r_cut_sq);
    let mut mirrors: [(bool, bool, f64); 4] = [(false, false, 1.0); 4];
    let mut n_mirrors = 1usize;
    if mx_wall.is_some() {
        mirrors[n_mirrors] = (true, false, 1.0);
        n_mirrors += 1;
    }
    if my_wall.is_some() {
        mirrors[n_mirrors] = (false, true, 1.0);
        n_mirrors += 1;
    }
    if mx_wall.is_some() && my_wall.is_some() {
        mirrors[n_mirrors] = (true, true, 1.0);
        n_mirrors += 1;
    }

    let mut q_pts_j = [[0.0_f64; 2]; 7];
    let mut q_wts_j = [0.0_f64; 7];
    for (k, (lam, wq)) in dun7.iter().enumerate() {
        q_pts_j[k] = [
            lam[0] * tj.verts[0][0] + lam[1] * tj.verts[1][0] + lam[2] * tj.verts[2][0],
            lam[0] * tj.verts[0][1] + lam[1] * tj.verts[1][1] + lam[2] * tj.verts[2][1],
        ];
        q_wts_j[k] = *wq;
    }

    let mut p_val = 0.0_f64;
    let mut l_mat = vec![0.0_f64; edges_i.len() * edges_j.len()];
    let inv_area_j = 1.0 / tj.area;

    for (lam, wqi) in &dun7 {
        let p_orig = [
            lam[0] * ti.verts[0][0] + lam[1] * ti.verts[1][0] + lam[2] * ti.verts[2][0],
            lam[0] * ti.verts[0][1] + lam[1] * ti.verts[1][1] + lam[2] * ti.verts[2][1],
        ];

        for &(use_mx, use_my, _) in &mirrors[..n_mirrors] {
            let sx_dd = if use_mx { -1.0 } else { 1.0 };
            let sy_dd = if use_my { -1.0 } else { 1.0 };
            let sign_phi = sx_dd * sy_dd;
            let sign_ax = sy_dd; // ND: +x, -y
            let sign_ay = sx_dd; // DN: -x, +y

            let p_m = [
                if use_mx { mirror_coord(p_orig[0], mx_wall) } else { p_orig[0] },
                if use_my { mirror_coord(p_orig[1], my_wall) } else { p_orig[1] },
            ];

            let (i0, i1) = wilton::triangle_potentials_at(p_m, tj.verts, 0.0);

            // Regular kernels over T_j.
            let mut reg_p = 0.0_f64;
            let mut reg_ax_base = [0.0_f64; 2]; // int_{T_j} r' G_reg dA' / A_j
            let mut reg_a0 = 0.0_f64; // int_{T_j} G_reg dA' / A_j
            for k in 0..7 {
                let rk = q_pts_j[k];
                let rho = (p_m[0] - rk[0]).hypot(p_m[1] - rk[1]);
                let w = q_wts_j[k];
                reg_p += w * p_table.eval_sheet_reg(rho);
                let ga_r = w * mu0_eps0 * a_table.eval_sheet_reg(rho);
                reg_a0 += ga_r;
                reg_ax_base[0] += ga_r * rk[0];
                reg_ax_base[1] += ga_r * rk[1];
            }

            p_val += wqi * sign_phi * (c_phi_sing_scale * i0 * inv_area_j + reg_p);

            if !edges_i.is_empty() && !edges_j.is_empty() {
                for (ii, ei) in edges_i.iter().enumerate() {
                    let slot_i = &all_edges[ei.edge_idx];
                    let hi = &slot_i.halves[ei.half_idx];
                    let fi_scale = hi.sign * slot_i.length * 0.5 / hi.area;
                    // Physical observation point p_orig for test basis f_i(p_orig), scaled by reflection parity.
                    let fix = fi_scale * (p_orig[0] - hi.opp_xy[0]) * sign_ax;
                    let fiy = fi_scale * (p_orig[1] - hi.opp_xy[1]) * sign_ay;

                    for (jj, ej) in edges_j.iter().enumerate() {
                        let slot_j = &all_edges[ej.edge_idx];
                        let hj = &slot_j.halves[ej.half_idx];
                        let fj_scale = hj.sign * slot_j.length * 0.5;
                        // int_{T_j} (r' - opp_j) * G_A dA' / A_j:
                        // singular: c_a_sing * (I_1 + (p_m - opp_j) I_0) / A_j
                        let rwg_sing = [
                            c_a_sing_scale * (i1[0] + (p_m[0] - hj.opp_xy[0]) * i0) * inv_area_j,
                            c_a_sing_scale * (i1[1] + (p_m[1] - hj.opp_xy[1]) * i0) * inv_area_j,
                        ];
                        let rwg_reg = [reg_ax_base[0] - hj.opp_xy[0] * reg_a0, reg_ax_base[1] - hj.opp_xy[1] * reg_a0];
                        // Note ti.area cancels 1/hi.area in outer integral: dA_i = ti.area * wqi.
                        let contrib = (wqi * ti.area)
                            * fj_scale
                            * (fix * (rwg_sing[0] + rwg_reg[0]) + fiy * (rwg_sing[1] + rwg_reg[1]));
                        l_mat[ii * edges_j.len() + jj] += contrib;
                    }
                }
            }
        }
    }

    (p_val, l_mat)
}

/// Resolves a lumped branch's `[start, end]` pads onto sheet triangles (or PEC box ground wall if on wall).
fn resolve_branch_pads(
    name: &str,
    labels: &[i32],
    direction: [f64; 3],
    mode: &str,
    geom: Option<&BranchTerminalGeom>,
    tris: &[TriGeom2d],
    box_origin: [f64; 2],
    a: f64,
    b: f64,
) -> Result<(PadProjection, PadProjection, bool), String> {
    let n_tris = tris.len();
    let centroids3: Vec<[f64; 3]> = tris.iter().map(|t| [t.centroid[0], t.centroid[1], 0.0]).collect();
    let areas: Vec<f64> = tris.iter().map(|t| t.area).collect();
    let mut sorted_areas = areas.clone();
    sorted_areas.sort_by(|x, y| x.total_cmp(y));
    let h_typ = (2.0 * sorted_areas[sorted_areas.len() / 2].max(1e-30)).sqrt();

    let project_pt =
        |pt3: [f64; 3], u3: [f64; 3], radius_m: f64, width_m: f64| -> Result<(PadProjection, bool), String> {
            let p = [pt3[0] - box_origin[0], pt3[1] - box_origin[1]];
            let d_wall = p[0].abs().min((a - p[0]).abs()).min(p[1].abs()).min((b - p[1]).abs());
            let d_tri = tris.iter().map(|t| dist_sq_point_to_tri_2d(p, t.verts)).fold(f64::INFINITY, f64::min).sqrt();
            let wall_tol = (1e-6 * a.min(b)).max(1e-12);
            if d_wall <= wall_tol && d_tri > wall_tol {
                return Ok((PadProjection { tri_indices: Vec::new(), weights: Vec::new() }, true));
            }
            let pad = compute_pad_weights(&centroids3, &areas, [p[0], p[1], 0.0], u3, width_m, radius_m)
                .map_err(|e| e.to_string())?;
            Ok((pad, false))
        };

    if let Some(g) = geom {
        if let (Some(s), Some(e)) = (g.start, g.end) {
            let delta = [e[0] - s[0], e[1] - s[1], 0.0];
            let dnorm = delta[0].hypot(delta[1]).max(1e-12);
            let u3 = if delta[0].hypot(delta[1]) > 1e-15 {
                [delta[0] / dnorm, delta[1] / dnorm, 0.0]
            } else {
                [direction[0], direction[1], 0.0]
            };
            let w_eff = if g.width_m > 0.0 { g.width_m } else { h_typ };
            let rad_eff = (0.35 * dnorm).max(0.75 * h_typ).min(dnorm.max(h_typ));
            let (p_s, gw_s) = project_pt(s, u3, rad_eff, w_eff)?;
            let (p_e, gw_e) = project_pt(e, u3, rad_eff, w_eff)?;
            let _ = mode;
            if p_s.tri_indices.is_empty() && p_e.tri_indices.is_empty() {
                return Err(format!("lumped branch '{name}' connects wall ground to wall ground"));
            }
            return Ok((p_s, p_e, gw_s || gw_e));
        }
    }

    // Label-based resolution when explicit start/end coordinates are omitted.
    let mut matching_tris: Vec<usize> =
        (0..n_tris).filter(|&t| tris[t].sheet_label.is_some_and(|l| labels.contains(&l))).collect();
    if matching_tris.is_empty() {
        return Err(format!(
            "lumped condition '{name}' (labels {labels:?}) matched no sheet triangles in PlanarModel and has no explicit start/end coordinates"
        ));
    }
    matching_tris.sort_unstable();
    let dnorm2d = direction[0].hypot(direction[1]).max(1e-15);
    let u2 = [direction[0] / dnorm2d, direction[1] / dnorm2d];
    let proj: Vec<(f64, usize)> =
        matching_tris.iter().map(|&t| (tris[t].centroid[0] * u2[0] + tris[t].centroid[1] * u2[1], t)).collect();
    let s_min = proj.iter().map(|x| x.0).fold(f64::INFINITY, f64::min);
    let s_max = proj.iter().map(|x| x.0).fold(f64::NEG_INFINITY, f64::max);
    let span = s_max - s_min;

    if span <= 0.25 * h_typ || matching_tris.len() < 2 {
        // Small terminal patch: connect patch to nearest PEC box wall!
        let area_sum: f64 = matching_tris.iter().map(|&t| tris[t].area).sum();
        let weights = matching_tris.iter().map(|&t| tris[t].area / area_sum).collect();
        return Ok((
            PadProjection { tri_indices: matching_tris, weights },
            PadProjection { tri_indices: Vec::new(), weights: Vec::new() },
            true,
        ));
    }

    let s_mid = 0.5 * (s_min + s_max);
    let mut start_tris = Vec::new();
    let mut end_tris = Vec::new();
    for &(s, t) in &proj {
        if s <= s_mid {
            start_tris.push(t);
        } else {
            end_tris.push(t);
        }
    }
    if end_tris.is_empty() {
        if let Some(last) = start_tris.pop() {
            end_tris.push(last);
        }
    }
    let mk_pad = |ts: Vec<usize>| {
        let sum_a: f64 = ts.iter().map(|&t| tris[t].area).sum();
        let weights = ts.iter().map(|&t| tris[t].area / sum_a.max(1e-30)).collect();
        PadProjection { tri_indices: ts, weights }
    };
    Ok((mk_pad(start_tris), mk_pad(end_tris), false))
}

fn eval_series_rlc_z(r_ohm: f64, l_h: f64, c_f: f64, omega: f64) -> Result<C64, String> {
    let x_l = omega * l_h;
    let x_c = if c_f > 0.0 { -1.0 / (omega * c_f) } else { 0.0 };
    let z = C64::new(r_ohm, x_l + x_c);
    if !z.is_finite() {
        return Err(format!("series RLC impedance became non-finite at omega={omega}"));
    }
    Ok(z)
}

fn eval_branch_z(branch: &AssembledBranch, branches: &[AssembledBranch], omega: f64) -> Result<C64, String> {
    let freq_hz = omega / (2.0 * PI);
    match &branch.kind {
        PlanarBranchKind::TheveninPort { z0_ohm } => Ok(C64::new(*z0_ohm, 0.0)),
        PlanarBranchKind::Rlc { r_ohm, l_h, c_f, series } => {
            if *series {
                eval_series_rlc_z(*r_ohm, *l_h, *c_f, omega)
            } else {
                let mut y = C64::ZERO;
                if *r_ohm > 0.0 {
                    y += C64::new(1.0 / r_ohm, 0.0);
                }
                if *c_f > 0.0 {
                    y += C64::new(0.0, omega * c_f);
                }
                if *l_h > 0.0 {
                    y += C64::new(0.0, -1.0 / (omega * l_h));
                }
                if y.norm_sqr() <= 1e-60 {
                    return Err(format!("parallel RLC branch '{}' has zero admittance at f={freq_hz} Hz", branch.name));
                }
                Ok(C64::ONE / y)
            }
        }
        PlanarBranchKind::ShuntRc { g_s, c_f } => {
            let y = C64::new(*g_s, omega * c_f);
            if y.norm_sqr() <= 1e-60 {
                return Err(format!("shunt RC branch '{}' has zero admittance at f={freq_hz} Hz", branch.name));
            }
            Ok(C64::ONE / y)
        }
        PlanarBranchKind::PiSingle { bc } => {
            let (r_s, l_s, c_s) = lumped_element_series_params(bc);
            let y_ser = if r_s == 0.0 && l_s == 0.0 && c_s == 0.0 {
                C64::ZERO
            } else {
                let z_s = eval_series_rlc_z(r_s, l_s, c_s, omega)?;
                if z_s.norm_sqr() <= 1e-60 {
                    return Err(format!(
                        "pi_network branch '{}' series impedance shorted at f={freq_hz} Hz",
                        branch.name
                    ));
                }
                C64::ONE / z_s
            };
            let y_sh = single_pi_floating_shunt_y(bc, omega);
            let y_tot = y_ser + C64::new(y_sh.re, y_sh.im);
            if y_tot.norm_sqr() <= 1e-60 {
                return Err(format!("pi_network branch '{}' has zero total admittance at f={freq_hz} Hz", branch.name));
            }
            Ok(C64::ONE / y_tot)
        }
        PlanarBranchKind::Josephson { l_j_h, c_j_f } => {
            let mut y = C64::new(0.0, omega * c_j_f);
            if *l_j_h > 0.0 {
                y += C64::new(0.0, -1.0 / (omega * l_j_h));
            }
            if y.norm_sqr() <= 1e-60 {
                return Err(format!("JJ branch '{}' has zero admittance at f={freq_hz} Hz", branch.name));
            }
            Ok(C64::ONE / y)
        }
        PlanarBranchKind::Tabulated { net, z0_ohm, sub_port, partner_col: _ } => {
            let s = net.s_matrix_at(freq_hz);
            let z0 = if *z0_ohm > 0.0 { *z0_ohm } else { net.z0_ohm };
            let z0s = vec![z0; net.n_ports];
            let s_c: Vec<Vec<C64>> = s.iter().map(|row| row.iter().map(|&v| C64::new(v.re, v.im)).collect()).collect();
            let (_, z_mat, _, _) = s_to_z_and_y_checked(&s_c, &z0s);
            let z_p = z_mat[*sub_port][*sub_port];
            let _ = branches;
            Ok(C64::new(z_p[0], z_p[1]))
        }
    }
}

fn eval_branch_2x2_offdiag(branch: &AssembledBranch, omega: f64) -> Option<C64> {
    if let PlanarBranchKind::Tabulated { net, z0_ohm, sub_port, partner_col: Some(_) } = &branch.kind {
        let freq_hz = omega / (2.0 * PI);
        let s = net.s_matrix_at(freq_hz);
        let z0 = if *z0_ohm > 0.0 { *z0_ohm } else { net.z0_ohm };
        let z0s = [z0, z0];
        let s_c: Vec<Vec<C64>> = s.iter().map(|row| row.iter().map(|&v| C64::new(v.re, v.im)).collect()).collect();
        let (_, z_mat, _, _) = s_to_z_and_y_checked(&s_c, &z0s);
        let other = 1 - *sub_port;
        let z_off = z_mat[*sub_port][other];
        return Some(C64::new(z_off[0], z_off[1]));
    }
    None
}

/// Scans boxed `LayeredStack` modes `(mx, my)` for TE (`y_te -> 0`) and TM (`y_tm -> 0`) poles
/// inside `[f_lo, f_hi]` and extracts exact Weinstein-Aronszajn Foster residues.
fn detect_box_poles(
    stack: &LayeredStack,
    lossless_boxed: bool,
    a: f64,
    b: f64,
    mx_grid: usize,
    my_grid: usize,
    f_min: f64,
    f_max: f64,
    pole_margin_frac: f64,
    w_phi_to_grid: &RCsr,
    w_ax_to_grid: &RCsr,
    w_ay_to_grid: &RCsr,
    qred_to_tri: &[usize],
    tri_comp: &[usize],
    comp_refs: &[Option<usize>],
) -> Vec<DetectedBoxPole> {
    let f_lo = (f_min * (1.0 - pole_margin_frac)).max(1.0);
    let f_hi = f_max * (1.0 + pole_margin_frac);
    let n_max = stack.layers.iter().map(|l| (l.eps_r.max(1.0) * l.mu_r.max(1.0)).sqrt()).fold(1.0_f64, f64::max);
    let k_cutoff_max = (2.0 * PI * f_hi * n_max / C0) * 1.25;
    let mx_cap = ((k_cutoff_max * a / PI).ceil() as usize + 1).min(mx_grid.min(24));
    let my_cap = ((k_cutoff_max * b / PI).ceil() as usize + 1).min(my_grid.min(24));

    let n_scan = 48usize;
    let scan_freqs: Vec<f64> = (0..=n_scan).map(|i| f_lo + (f_hi - f_lo) * (i as f64) / (n_scan as f64)).collect();

    let n_tris = tri_comp.len();
    let dx = a / (mx_grid as f64);
    let dy = b / (my_grid as f64);
    let inv_cell_area_sqrt = 1.0 / (dx * dy).sqrt();
    let n_edges = w_ax_to_grid.nrows();
    let n_qred = qred_to_tri.len();

    let restrict_vec = |full: &[f64]| -> Vec<f64> {
        let mut out = vec![0.0_f64; n_qred];
        for (r, &t) in qred_to_tri.iter().enumerate() {
            let mut v = full[t];
            if let Some(ref_t) = comp_refs[tri_comp[t]] {
                v -= full[ref_t];
            }
            out[r] = v;
        }
        out
    };

    let build_dd_mode_u = |kx_idx: usize, ky_idx: usize| -> (Vec<f64>, f64) {
        let mut g = vec![C64::ZERO; mx_grid * my_grid];
        g[kx_idx * my_grid + ky_idx] = C64::ONE;
        transform_2d_c64(BoxParity2d::DD, mx_grid, my_grid, false, &mut g);
        let grid_vec: Vec<f64> = g.iter().map(|v| v.re * inv_cell_area_sqrt).collect();
        let mut full = vec![0.0_f64; n_tris];
        // u_full = W_phi^T * grid_vec
        for col in 0..n_tris {
            let mut acc = 0.0;
            let (cols, vals) = w_phi_to_grid.row(col);
            for (&c_idx, &v) in cols.iter().zip(vals) {
                acc += v * grid_vec[c_idx as usize];
            }
            full[col] = acc;
        }
        let mut u = restrict_vec(&full);
        let nrm = u.iter().map(|x| x * x).sum::<f64>().sqrt();
        if nrm > 1e-30 {
            for x in &mut u {
                *x /= nrm;
            }
            (u, nrm)
        } else {
            (u, 0.0)
        }
    };

    let build_edge_mode_v = |parity: BoxParity2d, w_to_grid: &RCsr, kx_idx: usize, ky_idx: usize| -> (Vec<f64>, f64) {
        let mut g = vec![C64::ZERO; mx_grid * my_grid];
        g[kx_idx * my_grid + ky_idx] = C64::ONE;
        transform_2d_c64(parity, mx_grid, my_grid, false, &mut g);
        let grid_vec: Vec<f64> = g.iter().map(|v| v.re * inv_cell_area_sqrt).collect();
        let mut v = vec![0.0_f64; n_edges];
        for col in 0..n_edges {
            let mut acc = 0.0;
            let (cols, vals) = w_to_grid.row(col);
            for (&c_idx, &val) in cols.iter().zip(vals) {
                acc += val * grid_vec[c_idx as usize];
            }
            v[col] = acc;
        }
        let nrm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if nrm > 1e-30 {
            for x in &mut v {
                *x /= nrm;
            }
            (v, nrm)
        } else {
            (v, 0.0)
        }
    };

    let refine_root = |kt: f64, mut f_a: f64, mut f_b: f64, is_te: bool| -> Option<f64> {
        let eval_im = |f: f64| -> f64 {
            let imp = stack.spectral_te_tm_impedances(kt, 2.0 * PI * f);
            if is_te {
                imp.y_te.im
            } else {
                imp.y_tm.im
            }
        };
        let mut ya = eval_im(f_a);
        let yb = eval_im(f_b);
        if ya == 0.0 {
            return Some(f_a);
        }
        if yb == 0.0 {
            return Some(f_b);
        }
        if ya * yb > 0.0 {
            return None;
        }
        for _ in 0..42 {
            let f_m = 0.5 * (f_a + f_b);
            let ym = eval_im(f_m);
            if ym == 0.0 || (f_b - f_a) <= 1e-13 * f_m {
                return Some(f_m);
            }
            if ya * ym <= 0.0 {
                f_b = f_m;
            } else {
                f_a = f_m;
                ya = ym;
            }
        }
        Some(0.5 * (f_a + f_b))
    };

    let mut out = Vec::new();
    for mx in 0..=mx_cap {
        for my in 0..=my_cap {
            if mx == 0 && my == 0 {
                continue;
            }
            let kx = (mx as f64) * PI / a;
            let ky = (my as f64) * PI / b;
            let kt = kx.hypot(ky);
            if kt > k_cutoff_max {
                continue;
            }

            let samples: Vec<_> =
                scan_freqs.iter().map(|&f| (f, stack.spectral_te_tm_impedances(kt, 2.0 * PI * f))).collect();

            let mut dd_freqs_seen: Vec<f64> = Vec::new();
            let mut try_push_dd_pole =
                |out_list: &mut Vec<DetectedBoxPole>, wp: f64, imp_0_y_re: f64, dy_dw_im: f64| {
                    if mx == 0 || my == 0 || (mx - 1) >= mx_grid || (my - 1) >= my_grid {
                        return;
                    }
                    if dd_freqs_seen.iter().any(|&seen_wp| (seen_wp - wp).abs() <= 1e-4 * wp) {
                        return;
                    }
                    let imp_m = stack.spectral_te_tm_impedances(kt, wp * (1.0 - 1e-4));
                    let imp_p = stack.spectral_te_tm_impedances(kt, wp * (1.0 + 1e-4));
                    let r_m = (1.0 - (1.0 - 1e-4_f64).powi(2)) * imp_m.g_phi.re;
                    let r_p = (1.0 - (1.0 + 1e-4_f64).powi(2)) * imp_p.g_phi.re;
                    let residue = 0.5 * (r_m + r_p);
                    if residue.is_finite() && residue.abs() > 1e-30 {
                        let (u_hat, u_norm) = build_dd_mode_u(mx - 1, my - 1);
                        if u_norm > 0.0 {
                            dd_freqs_seen.push(wp);
                            let gamma_loss = if lossless_boxed {
                                0.0
                            } else {
                                (imp_0_y_re / (0.5 * wp * dy_dw_im).abs().max(1e-30)).max(0.0)
                            };
                            out_list.push(DetectedBoxPole {
                                kind: PoleKind::Tm,
                                mx_idx: mx - 1,
                                my_idx: my - 1,
                                omega_p: wp,
                                residue,
                                gamma_loss,
                                mode_u_hat: u_hat,
                                u_norm,
                                mode_vx_hat: Vec::new(),
                                vx_norm: 0.0,
                                mode_vy_hat: Vec::new(),
                                vy_norm: 0.0,
                            });
                        }
                    }
                };

            // Check TE poles (`Im(y_te)` crosses upward `- -> +` cleanly without a `+-inf` pole jump).
            if (mx >= 1 && mx <= mx_grid && my >= 1 && my <= my_grid)
                || (mx == 0 && my >= 1 && my <= my_grid)
                || (my == 0 && mx >= 1 && mx <= mx_grid)
            {
                for w in samples.windows(2) {
                    let (f0, i0) = &w[0];
                    let (f1, i1) = &w[1];
                    if i0.y_te.im < 0.0
                        && i1.y_te.im > 0.0
                        && (i1.y_te.im - i0.y_te.im) < 10.0 * (i0.z_te.norm().min(i1.z_te.norm())).max(1.0)
                    {
                        if let Some(f_p) = refine_root(kt, *f0, *f1, true) {
                            let wp = 2.0 * PI * f_p;
                            let imp_m = stack.spectral_te_tm_impedances(kt, wp * (1.0 - 1e-4));
                            let imp_p = stack.spectral_te_tm_impedances(kt, wp * (1.0 + 1e-4));
                            let imp_0 = stack.spectral_te_tm_impedances(kt, wp);
                            if imp_0.y_te.norm() < 0.05 {
                                let g_m = imp_m.g_a.re;
                                let g_p = imp_p.g_a.re;
                                let r_m = (1.0 - (1.0 - 1e-4_f64).powi(2)) * g_m;
                                let r_p = (1.0 - (1.0 + 1e-4_f64).powi(2)) * g_p;
                                let residue = 0.5 * (r_m + r_p);
                                if residue.is_finite() && residue.abs() > 1e-30 {
                                    let dy_dw_im = (imp_p.y_te.im - imp_m.y_te.im) / (2e-4 * wp);
                                    let (vx, vx_norm) = if my >= 1 && mx < mx_grid && (my - 1) < my_grid {
                                        build_edge_mode_v(BoxParity2d::ND, w_ax_to_grid, mx, my - 1)
                                    } else {
                                        (Vec::new(), 0.0)
                                    };
                                    let (vy, vy_norm) = if mx >= 1 && (mx - 1) < mx_grid && my < my_grid {
                                        build_edge_mode_v(BoxParity2d::DN, w_ay_to_grid, mx - 1, my)
                                    } else {
                                        (Vec::new(), 0.0)
                                    };
                                    if vx_norm > 0.0 || vy_norm > 0.0 {
                                        let gamma_loss = if lossless_boxed {
                                            0.0
                                        } else {
                                            (imp_0.y_te.re / (0.5 * wp * dy_dw_im).abs().max(1e-30)).max(0.0)
                                        };
                                        out.push(DetectedBoxPole {
                                            kind: PoleKind::Te,
                                            mx_idx: mx,
                                            my_idx: my,
                                            omega_p: wp,
                                            residue,
                                            gamma_loss,
                                            mode_u_hat: Vec::new(),
                                            u_norm: 0.0,
                                            mode_vx_hat: vx,
                                            vx_norm,
                                            mode_vy_hat: vy,
                                            vy_norm,
                                        });
                                    }
                                    // TE pole also appears inside `g_phi = i*omega*(z_tm - z_te)/kt^2` on `DD`.
                                    try_push_dd_pole(&mut out, wp, imp_0.y_te.re, dy_dw_im);
                                }
                            }
                        }
                    }
                }
            }

            // Check TM poles (`mx >= 1 && my >= 1` -> `DD` grid).
            if mx >= 1 && my >= 1 && (mx - 1) < mx_grid && (my - 1) < my_grid {
                for w in samples.windows(2) {
                    let (f0, i0) = &w[0];
                    let (f1, i1) = &w[1];
                    if i0.y_tm.im < 0.0 && i1.y_tm.im > 0.0 && (i1.y_tm.im - i0.y_tm.im) < 5.0 {
                        if let Some(f_p) = refine_root(kt, *f0, *f1, false) {
                            let wp = 2.0 * PI * f_p;
                            let imp_m = stack.spectral_te_tm_impedances(kt, wp * (1.0 - 1e-4));
                            let imp_p = stack.spectral_te_tm_impedances(kt, wp * (1.0 + 1e-4));
                            let imp_0 = stack.spectral_te_tm_impedances(kt, wp);
                            if imp_0.y_tm.norm() < 0.05 {
                                let dy_dw_im = (imp_p.y_tm.im - imp_m.y_tm.im) / (2e-4 * wp);
                                try_push_dd_pole(&mut out, wp, imp_0.y_tm.re, dy_dw_im);
                            }
                        }
                    }
                }
            }
        }
    }
    out
}

/// Evaluates Foster pole weight `g_pole(omega)` and inverse `g_pole(omega)^{-1}` cleanly for a box pole.
#[inline]
fn pole_delta_and_inv(pole: &DetectedBoxPole, omega: f64) -> (C64, C64) {
    let r = omega / pole.omega_p;
    let denom = C64::new(1.0 - r * r, pole.gamma_loss * r);
    let inv = denom.scale(1.0 / pole.residue);
    let g_p = if denom.norm_sqr() > 1e-24 { C64::new(pole.residue, 0.0) / denom } else { C64::ZERO };
    (g_p, inv)
}

/// Computes `g_reg = g_total - g_pole` safely even directly at `omega == pole.omega_p`.
fn eval_spectral_bin_weights(asm: &PlanarIeAssembly, omega: f64) -> (Vec<C64>, Vec<C64>, Vec<C64>) {
    let inv_dx_dy = 1.0 / (asm.dx * asm.dy);
    let (mx, my) = (asm.mx, asm.my);
    let (a, b) = (asm.a, asm.b);
    let n_grid = mx * my;
    let mut w_dd = vec![C64::ZERO; n_grid];
    let mut w_nd = vec![C64::ZERO; n_grid];
    let mut w_dn = vec![C64::ZERO; n_grid];

    let subtract_poles = |kt: f64, pole_indices: &[usize], is_phi: bool, base: C64| -> C64 {
        let mut total_pole = C64::ZERO;
        let near_pole = pole_indices.iter().any(|&p_idx| {
            let wp = asm.poles[p_idx].omega_p;
            (omega - wp).abs() < 2e-4 * wp
        });
        if near_pole {
            // Evaluate linear-interpolated regular residual across the nearest pole neighborhood.
            let p_near = pole_indices
                .iter()
                .copied()
                .min_by(|&a, &b| (omega - asm.poles[a].omega_p).abs().total_cmp(&(omega - asm.poles[b].omega_p).abs()))
                .unwrap();
            let wp0 = asm.poles[p_near].omega_p;
            let wm = wp0 * (1.0 - 2e-4);
            let wp = wp0 * (1.0 + 2e-4);
            let eval_reg_at = |w: f64| {
                let imp = asm.stack.spectral_te_tm_impedances(kt, w);
                let g0 = if is_phi { imp.g_phi } else { imp.g_a };
                let psum: C64 = pole_indices.iter().map(|&idx| pole_delta_and_inv(&asm.poles[idx], w).0).sum();
                g0 - psum
            };
            let gm = eval_reg_at(wm);
            let gp = eval_reg_at(wp);
            let t = ((omega - wm) / (wp - wm)).clamp(0.0, 1.0);
            gm.scale(1.0 - t) + gp.scale(t)
        } else {
            for &p_idx in pole_indices {
                total_pole += pole_delta_and_inv(&asm.poles[p_idx], omega).0;
            }
            base - total_pole
        }
    };

    // DD grid (`kx = (ix + 1) * pi / a`, `ky = (iy + 1) * pi / b`).
    let parallel = par::worth_parallel_typed::<C64>(n_grid);
    par::for_chunks_mut(&mut w_dd, my, parallel, |ix, row| {
        let kx = ((ix + 1) as f64) * PI / a;
        for iy in 0..my {
            let ky = ((iy + 1) as f64) * PI / b;
            let kt = kx.hypot(ky);
            let mut val = if let Some(p_list) = asm.deflated_dd_bins.get(&(ix, iy)) {
                let g0 = asm.stack.spectral_te_tm_impedances(kt, omega).g_phi;
                subtract_poles(kt, p_list, true, g0)
            } else {
                asm.stack.spectral_te_tm_impedances(kt, omega).g_phi
            };
            if asm.lossless_boxed {
                val.im = 0.0;
            }
            row[iy] = val.scale(inv_dx_dy);
        }
    });

    // ND grid (`kx = ix * pi / a`, `ky = (iy + 1) * pi / b`).
    par::for_chunks_mut(&mut w_nd, my, parallel, |ix, row| {
        let kx = (ix as f64) * PI / a;
        for iy in 0..my {
            let ky = ((iy + 1) as f64) * PI / b;
            let kt = kx.hypot(ky);
            let mut val = if let Some(p_list) = asm.deflated_nd_bins.get(&(ix, iy)) {
                let g0 = asm.stack.spectral_te_tm_impedances(kt, omega).g_a;
                subtract_poles(kt, p_list, false, g0)
            } else {
                asm.stack.spectral_te_tm_impedances(kt, omega).g_a
            };
            if asm.lossless_boxed {
                val.im = 0.0;
            }
            row[iy] = val.scale(inv_dx_dy);
        }
    });

    // DN grid (`kx = (ix + 1) * pi / a`, `ky = iy * pi / b`).
    par::for_chunks_mut(&mut w_dn, my, parallel, |ix, row| {
        let kx = ((ix + 1) as f64) * PI / a;
        for iy in 0..my {
            let ky = (iy as f64) * PI / b;
            let kt = kx.hypot(ky);
            let mut val = if let Some(p_list) = asm.deflated_dn_bins.get(&(ix, iy)) {
                let g0 = asm.stack.spectral_te_tm_impedances(kt, omega).g_a;
                subtract_poles(kt, p_list, false, g0)
            } else {
                asm.stack.spectral_te_tm_impedances(kt, omega).g_a
            };
            if asm.lossless_boxed {
                val.im = 0.0;
            }
            row[iy] = val.scale(inv_dx_dy);
        }
    });

    (w_dd, w_nd, w_dn)
}

/// Evaluates `A_scaled(omega)` explicitly as a column-major dense `n_sys x n_sys` complex-symmetric
/// matrix (for `dense_sym_lblt_solve` and conditioning verification).
fn build_dense_system_matrix(asm: &PlanarIeAssembly, omega: f64) -> Result<Vec<C64>, String> {
    let freq_hz = omega / (2.0 * PI);
    let n_sys = asm.n_sys();
    let n_e = asm.n_edges;
    let n_q = asm.n_qred;
    let n_b = asm.n_branches;
    let k0 = (omega / C0).max(1e-30);
    let (s_i, s_q, s_b, s_beta, s_gamma) = asm.scales(omega);

    let (w_dd, w_nd, w_dn) = eval_spectral_bin_weights(asm, omega);
    let build_table_pair =
        |parity: BoxParity2d, weights: &[C64]| -> (StaticGridGreenTable, Option<StaticGridGreenTable>) {
            let re_w: Vec<f64> = weights.iter().map(|v| v.re).collect();
            let tab_re = StaticGridGreenTable::new(parity, asm.mx, asm.my, &re_w);
            let has_im = !asm.lossless_boxed && weights.iter().any(|v| v.im.abs() > 0.0);
            let tab_im = has_im.then(|| {
                let im_w: Vec<f64> = weights.iter().map(|v| v.im).collect();
                StaticGridGreenTable::new(parity, asm.mx, asm.my, &im_w)
            });
            (tab_re, tab_im)
        };
    let (tab_p_re, tab_p_im) = build_table_pair(BoxParity2d::DD, &w_dd);
    let (tab_nd_re, tab_nd_im) = build_table_pair(BoxParity2d::ND, &w_nd);
    let (tab_dn_re, tab_dn_im) = build_table_pair(BoxParity2d::DN, &w_dn);

    let eval_tab =
        |tre: &StaticGridGreenTable, tim: Option<&StaticGridGreenTable>, si: &Stencil3x3, sj: &Stencil3x3| -> C64 {
            let re = eval_grid_pair_bilinear(tre, si, sj);
            let im = tim.map_or(0.0, |t| eval_grid_pair_bilinear(t, si, sj));
            C64::new(re, im)
        };

    // Assemble dense `n_tris x n_tris` scalar potential P_other.
    let n_t = asm.tris.len();
    let mut p_full = vec![C64::ZERO; n_t * n_t];
    for i in 0..n_t {
        let si = &asm.tri_stencils_phi[i];
        for j in 0..=i {
            let v = eval_tab(&tab_p_re, tab_p_im.as_ref(), si, &asm.tri_stencils_phi[j]);
            p_full[i * n_t + j] = v;
            p_full[j * n_t + i] = v;
        }
    }
    for i in 0..n_t {
        let (cols, vals) = asm.z_near_p.row(i);
        for (&j, &v) in cols.iter().zip(vals) {
            p_full[i * n_t + j as usize] += C64::new(v, 0.0);
        }
    }

    // Reduce P_red = F^T * P_full * F (`n_q x n_q`).
    let mut p_red = vec![C64::ZERO; n_q * n_q];
    for r_i in 0..n_q {
        let ti = asm.qred_to_tri[r_i];
        let ref_i = asm.comp_refs[asm.tri_comp[ti]];
        for r_j in 0..=r_i {
            let tj = asm.qred_to_tri[r_j];
            let ref_j = asm.comp_refs[asm.tri_comp[tj]];
            let mut val = p_full[ti * n_t + tj];
            if let Some(ri) = ref_i {
                val -= p_full[ri * n_t + tj];
            }
            if let Some(rj) = ref_j {
                val -= p_full[ti * n_t + rj];
                if let Some(ri) = ref_i {
                    val += p_full[ri * n_t + rj];
                }
            }
            p_red[r_i * n_q + r_j] = val;
            p_red[r_j * n_q + r_i] = val;
        }
    }

    // Column-major `n_sys x n_sys` matrix `A`.
    let mut a = vec![C64::ZERO; n_sys * n_sys];
    let put = |mat: &mut [C64], r: usize, col: usize, val: C64| {
        mat[col * n_sys + r] = val;
        if r != col {
            mat[r * n_sys + col] = val;
        }
    };

    // 1. (1, 1) RWG block: `s_I^2 * (Z_s + i*omega * L_other)`.
    let scale_l = s_i * s_i * omega;
    let scale_zs = s_i * s_i;
    for m in 0..n_e {
        for n in 0..=m {
            let mut l_mn = C64::ZERO;
            for hm in &asm.edges[m].halves {
                for hn in &asm.edges[n].halves {
                    l_mn += eval_tab(&tab_nd_re, tab_nd_im.as_ref(), &hm.stencil_x, &hn.stencil_x);
                    l_mn += eval_tab(&tab_dn_re, tab_dn_im.as_ref(), &hm.stencil_y, &hn.stencil_y);
                }
            }
            // Note `Z_near_L` contains exact precorrection already.
            put(&mut a, m, n, l_mn * C64::new(0.0, scale_l));
        }
    }
    for m in 0..n_e {
        let (cols, vals) = asm.z_near_l.row(m);
        for (&nu, &val) in cols.iter().zip(vals) {
            let n = nu as usize;
            if n <= m {
                let add = C64::new(0.0, scale_l * val);
                a[n * n_sys + m] += add;
                if n != m {
                    a[m * n_sys + n] += add;
                }
            }
        }
    }
    for (ibc, gram) in &asm.ibc_gramians {
        let (r_s, l_k) = ibc.eval_zs_at(freq_hz);
        let zs = C64::new(r_s * scale_zs, omega * l_k * scale_zs);
        for m in 0..n_e {
            let (cols, vals) = gram.row(m);
            for (&nu, &val) in cols.iter().zip(vals) {
                let n = nu as usize;
                if n <= m {
                    let add = zs.scale(val);
                    a[n * n_sys + m] += add;
                    if n != m {
                        a[m * n_sys + n] += add;
                    }
                }
            }
        }
    }

    // 2. (1, 2) / (2, 1) block: `-s_I * s_q * D_red^T * P_red`.
    let scale_12 = -s_i * s_q;
    for m in 0..n_e {
        for q_col in 0..n_q {
            let mut sum = C64::ZERO;
            // Sum over nonzeros of column `m` of `D_red`: remember `D_red` is `n_q x n_e`, so we scan `edges[m].halves`.
            for h in &asm.edges[m].halves {
                if let Some(rq) = asm.tri_to_qred[h.tri] {
                    let d_val = h.sign * asm.edges[m].length;
                    sum += p_red[rq * n_q + q_col].scale(d_val);
                } else if let Some(ref_t) = asm.comp_refs[asm.tri_comp[h.tri]] {
                    // Since `t` IS `ref_t`, remember `F D_red = D`: the `ref_t` contribution was absorbed into kept rows!
                    // Wait: verify! `(D_red^T P_red)[m, q_col] = sum_{row r} (D_red)_{r, m} * P_red[r, q_col]` ONLY!
                    let _ = ref_t;
                }
            }
            put(&mut a, m, n_e + q_col, sum.scale(scale_12));
        }
    }

    // 3. (2, 2) block: `-i * omega * s_q^2 * P_red`.
    let scale_22 = C64::new(0.0, -omega * s_q * s_q);
    for r_i in 0..n_q {
        for r_j in 0..=r_i {
            put(&mut a, n_e + r_i, n_e + r_j, p_red[r_i * n_q + r_j] * scale_22);
        }
    }

    // 4. (2, 3) / (3, 2) block: `+s_q * s_b * P_red * D_br_red` and (3, 3) block: `+s_b^2 * Z_br`.
    let scale_23 = s_q * s_b;
    let scale_33 = s_b * s_b;
    let off_b = n_e + n_q;
    for (b_idx, branch) in asm.branches.iter().enumerate() {
        for q_row in 0..n_q {
            let mut sum = C64::ZERO;
            for rq in 0..n_q {
                let (cols, vals) = asm.d_br_red.row(rq);
                for (&col_u, &val) in cols.iter().zip(vals) {
                    if col_u as usize == b_idx {
                        sum += p_red[q_row * n_q + rq].scale(val);
                    }
                }
            }
            put(&mut a, n_e + q_row, off_b + b_idx, sum.scale(scale_23));
        }
        let zb = eval_branch_z(branch, &asm.branches, omega)?;
        put(&mut a, off_b + b_idx, off_b + b_idx, zb.scale(scale_33));
        if let Some(z_off) = eval_branch_2x2_offdiag(branch, omega) {
            if let PlanarBranchKind::Tabulated { partner_col: Some(partner), .. } = branch.kind {
                if partner < b_idx {
                    put(&mut a, off_b + b_idx, off_b + partner, z_off.scale(scale_33));
                }
            }
        }
    }

    // 5. Weinstein-Aronszajn box-pole border blocks.
    let mut p_dof = off_b + n_b;
    let _ = k0;
    for pole in &asm.poles {
        let (_, g_pole_inv) = pole_delta_and_inv(pole, omega);
        match pole.kind {
            PoleKind::Tm => {
                let scale_14 = -s_i * s_beta * pole.u_norm;
                for m in 0..n_e {
                    let mut d_u = 0.0;
                    for h in &asm.edges[m].halves {
                        if let Some(rq) = asm.tri_to_qred[h.tri] {
                            d_u += h.sign * asm.edges[m].length * pole.mode_u_hat[rq];
                        }
                    }
                    put(&mut a, m, p_dof, C64::new(scale_14 * d_u, 0.0));
                }
                let scale_34 = s_b * s_beta * pole.u_norm;
                for b_idx in 0..n_b {
                    let mut dbr_u = 0.0;
                    for rq in 0..n_q {
                        let (cols, vals) = asm.d_br_red.row(rq);
                        for (&col_u, &val) in cols.iter().zip(vals) {
                            if col_u as usize == b_idx {
                                dbr_u += val * pole.mode_u_hat[rq];
                            }
                        }
                    }
                    put(&mut a, off_b + b_idx, p_dof, C64::new(scale_34 * dbr_u, 0.0));
                }
                let diag_p = -C64::new(0.0, omega * s_beta * s_beta) * g_pole_inv;
                put(&mut a, p_dof, p_dof, diag_p);
                p_dof += 1;
            }
            PoleKind::Te => {
                // Physical g_a_pole(omega) * (v * v^T) with ||v_hat|| == 1.
                // Scaled Row 1: i * s_I^2 * omega * g_a_pole * v_norm^2 -> z_hat = i * omega * g_a_pole * v_norm^2.
                if pole.vx_norm > 0.0 {
                    let s_edge = s_i * s_gamma * pole.vx_norm;
                    for m in 0..n_e {
                        put(&mut a, m, p_dof, C64::new(s_edge * pole.mode_vx_hat[m], 0.0));
                    }
                    let diag_x = g_pole_inv * C64::new(0.0, (s_gamma * s_gamma) / omega);
                    put(&mut a, p_dof, p_dof, diag_x);
                    p_dof += 1;
                }
                if pole.vy_norm > 0.0 {
                    let s_edge = s_i * s_gamma * pole.vy_norm;
                    for m in 0..n_e {
                        put(&mut a, m, p_dof, C64::new(s_edge * pole.mode_vy_hat[m], 0.0));
                    }
                    let diag_y = g_pole_inv * C64::new(0.0, (s_gamma * s_gamma) / omega);
                    put(&mut a, p_dof, p_dof, diag_y);
                    p_dof += 1;
                }
            }
        }
    }

    Ok(a)
}

/// Matrix-free linear operator `y = A(omega) * x` via 2D DST/DCT P-FFT + sparse `Z_near` + poles.
struct PlanarIeOperator<'a> {
    asm: &'a PlanarIeAssembly,
    omega: f64,
    w_dd: Vec<C64>,
    w_nd: Vec<C64>,
    w_dn: Vec<C64>,
    zs_vals: Vec<(usize, C64)>,
    z_br_diag: Vec<C64>,
    z_br_off: Vec<(usize, usize, C64)>,
    pole_invs: Vec<C64>,
}

impl<'a> PlanarIeOperator<'a> {
    fn new(asm: &'a PlanarIeAssembly, omega: f64) -> Result<Self, String> {
        let freq_hz = omega / (2.0 * PI);
        let (w_dd, w_nd, w_dn) = eval_spectral_bin_weights(asm, omega);
        let zs_vals = asm
            .ibc_gramians
            .iter()
            .enumerate()
            .map(|(i, (ibc, _))| {
                let (r_s, l_k) = ibc.eval_zs_at(freq_hz);
                (i, C64::new(r_s, omega * l_k))
            })
            .collect();
        let mut z_br_diag = Vec::with_capacity(asm.n_branches);
        let mut z_br_off = Vec::new();
        for (i, b) in asm.branches.iter().enumerate() {
            z_br_diag.push(eval_branch_z(b, &asm.branches, omega)?);
            if let Some(z_off) = eval_branch_2x2_offdiag(b, omega) {
                if let PlanarBranchKind::Tabulated { partner_col: Some(j), .. } = b.kind {
                    z_br_off.push((i, j, z_off));
                }
            }
        }
        let pole_invs = asm.poles.iter().map(|p| pole_delta_and_inv(p, omega).1).collect();
        Ok(Self { asm, omega, w_dd, w_nd, w_dn, zs_vals, z_br_diag, z_br_off, pole_invs })
    }

    /// Evaluates `y = P_other * F * q_red` (`n_qred`), plus optionally `P_other` on any vector.
    fn apply_p_other(
        &self,
        x_q: &[C64],
        out_q: &mut [C64],
        buf_full: &mut [C64],
        buf_grid: &mut [C64],
        out_full: &mut [C64],
    ) {
        self.asm.expand_charge_c(x_q, buf_full);
        let n_t = self.asm.tris.len();
        let n_grid = self.asm.mx * self.asm.my;

        // 1. Grid projection W_phi * buf_full.
        buf_grid.fill(C64::ZERO);
        for t in 0..n_t {
            let xt = buf_full[t];
            if xt == C64::ZERO {
                continue;
            }
            let (cols, vals) = self.asm.w_phi_to_grid.row(t);
            for (&c_idx, &v) in cols.iter().zip(vals) {
                buf_grid[c_idx as usize] += xt.scale(v);
            }
        }
        transform_2d_c64(BoxParity2d::DD, self.asm.mx, self.asm.my, true, buf_grid);
        for k in 0..n_grid {
            buf_grid[k] *= self.w_dd[k];
        }
        transform_2d_c64(BoxParity2d::DD, self.asm.mx, self.asm.my, false, buf_grid);

        for t in 0..n_t {
            let mut acc = C64::ZERO;
            let (cols, vals) = self.asm.w_phi_to_grid.row(t);
            for (&c_idx, &v) in cols.iter().zip(vals) {
                acc += buf_grid[c_idx as usize].scale(v);
            }
            let (ncols, nvals) = self.asm.z_near_p.row(t);
            for (&c_idx, &v) in ncols.iter().zip(nvals) {
                acc += buf_full[c_idx as usize].scale(v);
            }
            out_full[t] = acc;
        }
        self.asm.restrict_potential_c(out_full, out_q);
    }

    fn apply_l_other(&self, x_e: &[C64], out_e: &mut [C64], gx: &mut [C64], gy: &mut [C64]) {
        let n_e = self.asm.n_edges;
        let n_grid = self.asm.mx * self.asm.my;
        gx.fill(C64::ZERO);
        gy.fill(C64::ZERO);
        for e in 0..n_e {
            let xe = x_e[e];
            if xe == C64::ZERO {
                continue;
            }
            let (xcols, xvals) = self.asm.w_ax_to_grid.row(e);
            for (&c_idx, &v) in xcols.iter().zip(xvals) {
                gx[c_idx as usize] += xe.scale(v);
            }
            let (ycols, yvals) = self.asm.w_ay_to_grid.row(e);
            for (&c_idx, &v) in ycols.iter().zip(yvals) {
                gy[c_idx as usize] += xe.scale(v);
            }
        }
        transform_2d_c64(BoxParity2d::ND, self.asm.mx, self.asm.my, true, gx);
        transform_2d_c64(BoxParity2d::DN, self.asm.mx, self.asm.my, true, gy);
        for k in 0..n_grid {
            gx[k] *= self.w_nd[k];
            gy[k] *= self.w_dn[k];
        }
        transform_2d_c64(BoxParity2d::ND, self.asm.mx, self.asm.my, false, gx);
        transform_2d_c64(BoxParity2d::DN, self.asm.mx, self.asm.my, false, gy);

        for e in 0..n_e {
            let mut acc = C64::ZERO;
            let (xcols, xvals) = self.asm.w_ax_to_grid.row(e);
            for (&c_idx, &v) in xcols.iter().zip(xvals) {
                acc += gx[c_idx as usize].scale(v);
            }
            let (ycols, yvals) = self.asm.w_ay_to_grid.row(e);
            for (&c_idx, &v) in ycols.iter().zip(yvals) {
                acc += gy[c_idx as usize].scale(v);
            }
            let (ncols, nvals) = self.asm.z_near_l.row(e);
            for (&c_idx, &v) in ncols.iter().zip(nvals) {
                acc += x_e[c_idx as usize].scale(v);
            }
            out_e[e] = acc;
        }
    }
}

impl<'a> LinearOperator<C64> for PlanarIeOperator<'a> {
    fn dim(&self) -> usize {
        self.asm.n_sys()
    }

    fn apply(&self, x: &[C64], y: &mut [C64]) {
        y.fill(C64::ZERO);
        let n_e = self.asm.n_edges;
        let n_q = self.asm.n_qred;
        let n_b = self.asm.n_branches;
        let n_t = self.asm.tris.len();
        let n_grid = self.asm.mx * self.asm.my;

        let x_e = &x[0..n_e];
        let x_q = &x[n_e..n_e + n_q];
        let x_b = &x[n_e + n_q..n_e + n_q + n_b];

        let (s_i, s_q, s_b, s_beta, s_gamma) = self.asm.scales(self.omega);

        let mut gx = vec![C64::ZERO; n_grid];
        let mut gy = vec![C64::ZERO; n_grid];
        let mut tmp_e = vec![C64::ZERO; n_e];
        self.apply_l_other(x_e, &mut tmp_e, &mut gx, &mut gy);
        let l_scale = C64::new(0.0, s_i * s_i * self.omega);
        for e in 0..n_e {
            y[e] = tmp_e[e] * l_scale;
        }

        // IBC contribution.
        let zs_scale = s_i * s_i;
        for &(i, zs) in &self.zs_vals {
            let gram = &self.asm.ibc_gramians[i].1;
            let zs_s = zs.scale(zs_scale);
            for m in 0..n_e {
                let mut acc = C64::ZERO;
                let (cols, vals) = gram.row(m);
                for (&c_idx, &v) in cols.iter().zip(vals) {
                    acc += x_e[c_idx as usize].scale(v);
                }
                y[m] += acc * zs_s;
            }
        }

        let mut buf_full = vec![C64::ZERO; n_t];
        let mut out_full = vec![C64::ZERO; n_t];
        let mut phi_q = vec![C64::ZERO; n_q];
        self.apply_p_other(x_q, &mut phi_q, &mut buf_full, &mut gx, &mut out_full);

        // (1, 2): -s_I * s_q * D_red^T * phi_q.
        let scale_12 = -s_i * s_q;
        for rq in 0..n_q {
            let ph = phi_q[rq].scale(scale_12);
            let (cols, vals) = self.asm.d_red.row(rq);
            for (&c_idx, &v) in cols.iter().zip(vals) {
                y[c_idx as usize] += ph.scale(v);
            }
        }

        // Row 2: -P_other * [s_q*s_I*(D_red x_e) - s_q*s_b*(D_br x_b) + i*omega*s_q^2 x_q].
        let mut cont_q = vec![C64::ZERO; n_q];
        for rq in 0..n_q {
            let mut sum_e = C64::ZERO;
            let (cols, vals) = self.asm.d_red.row(rq);
            for (&c_idx, &v) in cols.iter().zip(vals) {
                sum_e += x_e[c_idx as usize].scale(v);
            }
            let mut sum_b = C64::ZERO;
            let (bcols, bvals) = self.asm.d_br_red.row(rq);
            for (&c_idx, &v) in bcols.iter().zip(bvals) {
                sum_b += x_b[c_idx as usize].scale(v);
            }
            cont_q[rq] =
                sum_e.scale(-s_q * s_i) + sum_b.scale(s_q * s_b) + x_q[rq] * C64::new(0.0, -self.omega * s_q * s_q);
        }
        let mut p_cont = vec![C64::ZERO; n_q];
        self.apply_p_other(&cont_q, &mut p_cont, &mut buf_full, &mut gx, &mut out_full);
        y[n_e..n_e + n_q].copy_from_slice(&p_cont);

        // Row 3: +s_b * s_q * D_br_red^T phi_q + s_b^2 Z_br x_b.
        let off_b = n_e + n_q;
        let scale_32 = s_b * s_q;
        for rq in 0..n_q {
            let ph = phi_q[rq].scale(scale_32);
            let (bcols, bvals) = self.asm.d_br_red.row(rq);
            for (&c_idx, &v) in bcols.iter().zip(bvals) {
                y[off_b + c_idx as usize] += ph.scale(v);
            }
        }
        let scale_33 = s_b * s_b;
        for i in 0..n_b {
            y[off_b + i] += x_b[i] * self.z_br_diag[i].scale(scale_33);
        }
        for &(i, j, z_off) in &self.z_br_off {
            y[off_b + i] += x_b[j] * z_off.scale(scale_33);
        }

        // Bordered box poles.
        let mut p_dof = off_b + n_b;
        for (p_idx, pole) in self.asm.poles.iter().enumerate() {
            let g_pole_inv = self.pole_invs[p_idx];
            match pole.kind {
                PoleKind::Tm => {
                    let xp = x[p_dof];
                    let scale_14 = -s_i * s_beta * pole.u_norm;
                    let scale_34 = s_b * s_beta * pole.u_norm;
                    let mut d_u_dot_xe = C64::ZERO;
                    for rq in 0..n_q {
                        let ur = pole.mode_u_hat[rq];
                        if ur == 0.0 {
                            continue;
                        }
                        let (cols, vals) = self.asm.d_red.row(rq);
                        for (&col_u, &v) in cols.iter().zip(vals) {
                            let dval = v * ur;
                            let col = col_u as usize;
                            y[col] += xp.scale(scale_14 * dval);
                            d_u_dot_xe += x_e[col].scale(dval);
                        }
                    }
                    let mut dbr_u_dot_xb = C64::ZERO;
                    for rq in 0..n_q {
                        let ur = pole.mode_u_hat[rq];
                        if ur == 0.0 {
                            continue;
                        }
                        let (cols, vals) = self.asm.d_br_red.row(rq);
                        for (&col_u, &v) in cols.iter().zip(vals) {
                            let dval = v * ur;
                            let col = col_u as usize;
                            y[off_b + col] += xp.scale(scale_34 * dval);
                            dbr_u_dot_xb += x_b[col].scale(dval);
                        }
                    }
                    let diag_p = -C64::new(0.0, self.omega * s_beta * s_beta) * g_pole_inv;
                    y[p_dof] += d_u_dot_xe.scale(scale_14) + dbr_u_dot_xb.scale(scale_34) + xp * diag_p;
                    p_dof += 1;
                }
                PoleKind::Te => {
                    if pole.vx_norm > 0.0 {
                        let xp = x[p_dof];
                        let s_edge = s_i * s_gamma * pole.vx_norm;
                        let mut dot = C64::ZERO;
                        for e in 0..n_e {
                            let ve = pole.mode_vx_hat[e];
                            if ve != 0.0 {
                                y[e] += xp.scale(s_edge * ve);
                                dot += x_e[e].scale(ve);
                            }
                        }
                        let diag_x = g_pole_inv * C64::new(0.0, (s_gamma * s_gamma) / self.omega);
                        y[p_dof] += dot.scale(s_edge) + xp * diag_x;
                        p_dof += 1;
                    }
                    if pole.vy_norm > 0.0 {
                        let xp = x[p_dof];
                        let s_edge = s_i * s_gamma * pole.vy_norm;
                        let mut dot = C64::ZERO;
                        for e in 0..n_e {
                            let ve = pole.mode_vy_hat[e];
                            if ve != 0.0 {
                                y[e] += xp.scale(s_edge * ve);
                                dot += x_e[e].scale(ve);
                            }
                        }
                        let diag_y = g_pole_inv * C64::new(0.0, (s_gamma * s_gamma) / self.omega);
                        y[p_dof] += dot.scale(s_edge) + xp * diag_y;
                        p_dof += 1;
                    }
                }
            }
        }
    }
}

/// Local sparse preconditioner (`Z_exact_near` + `D_red` + `D_br` + `Z_br`) with exact Schur complement
/// handling of bordered Weinstein-Aronszajn box-pole vectors.
struct PlanarLocalPrecond {
    n_sp: usize,
    n_poles: usize,
    sp_solver: DirectSolver<C>,
    /// Pole coupling columns `B` (`n_sp x n_poles`), column-major per pole.
    b_cols: Vec<Vec<C64>>,
    /// `Y = M_sp^{-1} B`.
    y_cols: Vec<Vec<C64>>,
    /// `S_pole = C_pole - B^T Y` (`n_poles x n_poles`, column-major).
    s_pole: Vec<C64>,
}

impl PlanarLocalPrecond {
    fn build(asm: &PlanarIeAssembly, omega: f64) -> Result<Self, String> {
        let freq_hz = omega / (2.0 * PI);
        let n_e = asm.n_edges;
        let n_q = asm.n_qred;
        let n_b = asm.n_branches;
        let n_sp = n_e + n_q + n_b;
        let (s_i, s_q, s_b, s_beta, s_gamma) = asm.scales(omega);

        let n_t = asm.tris.len();
        let mut p_near_full = vec![0.0_f64; 0];
        let _ = &mut p_near_full;

        // Build reduced `F^T P_exact_near F` cleanly into sparse entries via Coo.
        let mut coo = CCoo::new(n_sp, n_sp);
        let scale_l = C64::new(0.0, s_i * s_i * omega);
        for m in 0..n_e {
            let (cols, vals) = asm.z_exact_near_l.row(m);
            for (&c_idx, &v) in cols.iter().zip(vals) {
                coo.push(m, c_idx as usize, scale_l.scale(v));
            }
        }
        let zs_scale = s_i * s_i;
        for (ibc, gram) in &asm.ibc_gramians {
            let (r_s, l_k) = ibc.eval_zs_at(freq_hz);
            let zs = C64::new(r_s * zs_scale, omega * l_k * zs_scale);
            for m in 0..n_e {
                let (cols, vals) = gram.row(m);
                for (&c_idx, &v) in cols.iter().zip(vals) {
                    coo.push(m, c_idx as usize, zs.scale(v));
                }
            }
        }

        // Compute `P_exact_near_red = F^T P_exact_near F` (`RCsr`), only touching neighbor triangles.
        let mut p_near_red_map: BTreeMap<(usize, usize), f64> = BTreeMap::new();
        for t in 0..n_t {
            let (cols, vals) = asm.z_exact_near_p.row(t);
            for (&t2_u, &val) in cols.iter().zip(vals) {
                let t2 = t2_u as usize;
                let c1 = asm.tri_comp[t];
                let c2 = asm.tri_comp[t2];
                // Expand F^T * (e_t e_t2^T * val) * F carefully.
                let rows1: Vec<(usize, f64)> = if let Some(r1) = asm.tri_to_qred[t] {
                    vec![(r1, 1.0)]
                } else {
                    (0..n_q).filter(|&r| asm.tri_comp[asm.qred_to_tri[r]] == c1).map(|r| (r, -1.0)).collect()
                };
                let cols2: Vec<(usize, f64)> = if let Some(r2) = asm.tri_to_qred[t2] {
                    vec![(r2, 1.0)]
                } else {
                    (0..n_q).filter(|&r| asm.tri_comp[asm.qred_to_tri[r]] == c2).map(|r| (r, -1.0)).collect()
                };
                if rows1.len() <= 8 && cols2.len() <= 8 {
                    for &(r1, s1) in &rows1 {
                        for &(r2, s2) in &cols2 {
                            *p_near_red_map.entry((r1, r2)).or_insert(0.0) += val * s1 * s2;
                        }
                    }
                } else if let (Some(r1), Some(r2)) = (asm.tri_to_qred[t], asm.tri_to_qred[t2]) {
                    *p_near_red_map.entry((r1, r2)).or_insert(0.0) += val;
                }
            }
        }
        // Build `P_near_red` CSR for multiplying `D_red` and `D_br_red` locally.
        let mut p_coo = Coo::new(n_q, n_q);
        let scale_22 = C64::new(0.0, -omega * s_q * s_q);
        for (&(r1, r2), &val) in &p_near_red_map {
            p_coo.push(r1, r2, val);
            coo.push(n_e + r1, n_e + r2, scale_22.scale(val));
        }
        let p_near_red_csr = p_coo.to_csr();

        // `A_{12} = -s_I * s_q * D_red^T P_near_red` (transpose = `A_{21}`).
        let scale_12 = -s_i * s_q;
        for rq in 0..n_q {
            let (dcols, dvals) = asm.d_red.row(rq);
            let (pcols, pvals) = p_near_red_csr.row(rq);
            for (&m_u, &dv) in dcols.iter().zip(dvals) {
                let m = m_u as usize;
                let d_val = dv * scale_12;
                for (&q_col_u, &p_val) in pcols.iter().zip(pvals) {
                    let q_col = q_col_u as usize;
                    let pv = C64::new(d_val * p_val, 0.0);
                    coo.push(m, n_e + q_col, pv);
                    coo.push(n_e + q_col, m, pv);
                }
            }
        }

        // Branches `(2, 3), (3, 2), (3, 3)`.
        let scale_23 = s_q * s_b;
        let scale_33 = s_b * s_b;
        let off_b = n_e + n_q;
        for rq in 0..n_q {
            let (bcols, bvals) = asm.d_br_red.row(rq);
            let (pcols, pvals) = p_near_red_csr.row(rq);
            for (&b_col_u, &bv) in bcols.iter().zip(bvals) {
                let b_col = b_col_u as usize;
                let dval = bv * scale_23;
                for (&q_row_u, &p_val) in pcols.iter().zip(pvals) {
                    let q_row = q_row_u as usize;
                    let pv = C64::new(dval * p_val, 0.0);
                    coo.push(n_e + q_row, off_b + b_col, pv);
                    coo.push(off_b + b_col, n_e + q_row, pv);
                }
            }
        }
        for (i, b) in asm.branches.iter().enumerate() {
            let zb = eval_branch_z(b, &asm.branches, omega)?;
            coo.push(off_b + i, off_b + i, zb.scale(scale_33));
            if let Some(z_off) = eval_branch_2x2_offdiag(b, omega) {
                if let PlanarBranchKind::Tabulated { partner_col: Some(j), .. } = b.kind {
                    coo.push(off_b + i, off_b + j, z_off.scale(scale_33));
                }
            }
        }

        let m_csr = coo.to_csr();
        let sp_solver = DirectSolver::new(&m_csr, false)?;

        // Build Schur border matrices for box poles.
        let mut b_cols: Vec<Vec<C64>> = Vec::new();
        let mut c_diag: Vec<C64> = Vec::new();
        for pole in &asm.poles {
            let (_, g_pole_inv) = pole_delta_and_inv(pole, omega);
            match pole.kind {
                PoleKind::Tm => {
                    let mut col = vec![C64::ZERO; n_sp];
                    let scale_14 = -s_i * s_beta * pole.u_norm;
                    let scale_34 = s_b * s_beta * pole.u_norm;
                    for rq in 0..n_q {
                        let ur = pole.mode_u_hat[rq];
                        if ur == 0.0 {
                            continue;
                        }
                        let (dcols, dvals) = asm.d_red.row(rq);
                        for (&c_idx, &v) in dcols.iter().zip(dvals) {
                            col[c_idx as usize] += C64::new(scale_14 * v * ur, 0.0);
                        }
                        let (bcols, bvals) = asm.d_br_red.row(rq);
                        for (&c_idx, &v) in bcols.iter().zip(bvals) {
                            col[off_b + c_idx as usize] += C64::new(scale_34 * v * ur, 0.0);
                        }
                    }
                    b_cols.push(col);
                    c_diag.push(-C64::new(0.0, omega * s_beta * s_beta) * g_pole_inv);
                }
                PoleKind::Te => {
                    if pole.vx_norm > 0.0 {
                        let mut col = vec![C64::ZERO; n_sp];
                        let s_edge = s_i * s_gamma * pole.vx_norm;
                        for m in 0..n_e {
                            col[m] = C64::new(s_edge * pole.mode_vx_hat[m], 0.0);
                        }
                        b_cols.push(col);
                        c_diag.push(g_pole_inv * C64::new(0.0, (s_gamma * s_gamma) / omega));
                    }
                    if pole.vy_norm > 0.0 {
                        let mut col = vec![C64::ZERO; n_sp];
                        let s_edge = s_i * s_gamma * pole.vy_norm;
                        for m in 0..n_e {
                            col[m] = C64::new(s_edge * pole.mode_vy_hat[m], 0.0);
                        }
                        b_cols.push(col);
                        c_diag.push(g_pole_inv * C64::new(0.0, (s_gamma * s_gamma) / omega));
                    }
                }
            }
        }
        let n_poles = b_cols.len();
        let y_cols = if n_poles > 0 { sp_solver.try_solve_many(&b_cols)? } else { Vec::new() };
        let mut s_pole = vec![C64::ZERO; n_poles * n_poles];
        for i in 0..n_poles {
            for j in 0..n_poles {
                let mut bty = C64::ZERO;
                for r in 0..n_sp {
                    bty += b_cols[i][r] * y_cols[j][r];
                }
                let val = if i == j { c_diag[i] - bty } else { -bty };
                s_pole[j * n_poles + i] = val;
            }
        }
        Ok(Self { n_sp, n_poles, sp_solver, b_cols, y_cols, s_pole })
    }
}

impl Preconditioner<C64> for PlanarLocalPrecond {
    fn apply(&self, r: &[C64], z: &mut [C64]) {
        let u = match self.sp_solver.try_solve(&r[..self.n_sp]) {
            Ok(v) => v,
            Err(_) => {
                z.copy_from_slice(r);
                return;
            }
        };
        if self.n_poles == 0 {
            z[..self.n_sp].copy_from_slice(&u);
            return;
        }
        let np = self.n_poles;
        let mut rhs_p = vec![C64::ZERO; np];
        for i in 0..np {
            let mut btu = C64::ZERO;
            for k in 0..self.n_sp {
                btu += self.b_cols[i][k] * u[k];
            }
            rhs_p[i] = r[self.n_sp + i] - btu;
        }
        if !dense_sym_lblt_solve(&self.s_pole, np, &mut rhs_p, 1) {
            z.copy_from_slice(r);
            return;
        }
        z[..self.n_sp].copy_from_slice(&u);
        for j in 0..np {
            let xp = rhs_p[j];
            for k in 0..self.n_sp {
                z[k] -= self.y_cols[j][k] * xp;
            }
            z[self.n_sp + j] = xp;
        }
    }
}

/// Stage 1: Assembles the 2.5D layered A-EFIE P-FFT model from `PlanarModel` and `Problem`.
pub fn assemble_planar_ie(pm: &PlanarModel, problem: &Problem) -> Result<PlanarIeAssembly, String> {
    let spec = validate_problem_for_planar_ie(pm, problem)?;
    let ([x0, x1], [y0, y1]) = pm.stack.box_bounds.unwrap();
    let a = x1 - x0;
    let b = y1 - y0;
    let box_origin = [x0, y0];
    let wall_tol = 1e-9 * a.min(b);

    // W3: Excise dedicated gap-port / lumped-branch sheet triangles when separate from conducting sheets
    // (multiple distinct sheet labels, referenced by a lumped port/branch without explicit branch_geoms,
    // and not annotated as pec or surface_impedance), wiring opposing touching rims into branch pads.
    let mut distinct_sheet_labs: BTreeSet<i32> = BTreeSet::new();
    for p in &pm.panels {
        if let Some(lab) = p.sheet_label {
            distinct_sheet_labs.insert(lab);
        }
    }
    let mut conductor_only_labs: BTreeSet<i32> = problem.pec.iter().copied().collect();
    for ibc in &problem.surface_impedance {
        conductor_only_labs.extend(ibc.labels.iter().copied());
    }
    let has_explicit_geom =
        |name: &str| -> bool { problem.branch_geoms.get(name).is_some_and(|g| g.start.is_some() && g.end.is_some()) };
    let mut gap_sheet_labs: BTreeSet<i32> = BTreeSet::new();
    if distinct_sheet_labs.len() >= 2 {
        let mut mark_candidate_labs = |name: &str, labels: &[i32]| {
            if !has_explicit_geom(name) {
                for &l in labels {
                    if distinct_sheet_labs.contains(&l) && !conductor_only_labs.contains(&l) {
                        gap_sheet_labs.insert(l);
                    }
                }
            }
        };
        for lp in &problem.lumped_ports {
            mark_candidate_labs(&lp.name, &lp.labels);
        }
        for le in &problem.lumped_elements {
            mark_candidate_labs(&le.name, &le.labels);
        }
        for jj in &problem.lumped_jj {
            mark_candidate_labs(&jj.name, &jj.labels);
        }
    }
    let kept_panel_count =
        pm.panels.iter().filter(|p| !p.sheet_label.is_some_and(|l| gap_sheet_labs.contains(&l))).count();
    if kept_panel_count == 0 {
        gap_sheet_labs.clear();
    }

    let mut tris: Vec<TriGeom2d> = Vec::with_capacity(pm.panels.len());
    let mut areas_sorted = Vec::with_capacity(pm.panels.len());
    let mut orig_to_kept: Vec<Option<usize>> = vec![None; pm.panels.len()];
    let mut kept_orig_indices: Vec<usize> = Vec::with_capacity(pm.panels.len());
    let mut gap_cent_sum: BTreeMap<i32, ([f64; 2], f64)> = BTreeMap::new();
    let mut gap_touches_wall: BTreeMap<i32, bool> = BTreeMap::new();
    let mut gap_edges: BTreeMap<i32, BTreeMap<(usize, usize), [f64; 2]>> = BTreeMap::new();
    let mut gap_verts: BTreeMap<i32, BTreeSet<usize>> = BTreeMap::new();

    for (ti, p) in pm.panels.iter().enumerate() {
        let v3 = pm.panel_vertices_2d(ti);
        let verts = [
            [(v3[0][0] - x0).clamp(0.0, a), (v3[0][1] - y0).clamp(0.0, b)],
            [(v3[1][0] - x0).clamp(0.0, a), (v3[1][1] - y0).clamp(0.0, b)],
            [(v3[2][0] - x0).clamp(0.0, a), (v3[2][1] - y0).clamp(0.0, b)],
        ];
        let centroid =
            [(verts[0][0] + verts[1][0] + verts[2][0]) / 3.0, (verts[0][1] + verts[1][1] + verts[2][1]) / 3.0];
        if let Some(lab) = p.sheet_label.filter(|l| gap_sheet_labs.contains(l)) {
            let entry = gap_cent_sum.entry(lab).or_insert(([0.0, 0.0], 0.0));
            entry.0[0] += centroid[0] * p.area;
            entry.0[1] += centroid[1] * p.area;
            entry.1 += p.area;
            let on_wall = verts.iter().any(|pt| {
                pt[0] <= wall_tol || (a - pt[0]).abs() <= wall_tol || pt[1] <= wall_tol || (b - pt[1]).abs() <= wall_tol
            });
            if on_wall {
                gap_touches_wall.insert(lab, true);
            }
            let e_map = gap_edges.entry(lab).or_default();
            let v_set = gap_verts.entry(lab).or_default();
            for k in 0..3 {
                let va = p.verts[k];
                let vb = p.verts[(k + 1) % 3];
                v_set.insert(va);
                let pa = verts[k];
                let pb = verts[(k + 1) % 3];
                e_map.insert((va.min(vb), va.max(vb)), [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])]);
            }
            continue;
        }
        let kept_idx = tris.len();
        orig_to_kept[ti] = Some(kept_idx);
        kept_orig_indices.push(ti);
        areas_sorted.push(p.area);
        tris.push(TriGeom2d { verts, centroid, area: p.area, sheet_label: p.sheet_label });
    }
    let mut gap_edge_touching: BTreeMap<i32, BTreeMap<usize, ([f64; 2], usize)>> = BTreeMap::new();
    let mut gap_vert_touching: BTreeMap<i32, BTreeSet<usize>> = BTreeMap::new();
    if !gap_sheet_labs.is_empty() {
        for (kept_idx, &orig_ti) in kept_orig_indices.iter().enumerate() {
            let vs = pm.panels[orig_ti].verts;
            for &lab in &gap_sheet_labs {
                if let Some(e_map) = gap_edges.get(&lab) {
                    for k in 0..3 {
                        let key = (vs[k].min(vs[(k + 1) % 3]), vs[k].max(vs[(k + 1) % 3]));
                        if let Some(&mid) = e_map.get(&key) {
                            let ent =
                                gap_edge_touching.entry(lab).or_default().entry(kept_idx).or_insert(([0.0, 0.0], 0));
                            ent.0[0] += mid[0];
                            ent.0[1] += mid[1];
                            ent.1 += 1;
                        }
                    }
                }
                if let Some(v_set) = gap_verts.get(&lab) {
                    if vs.iter().any(|v| v_set.contains(v)) {
                        gap_vert_touching.entry(lab).or_default().insert(kept_idx);
                    }
                }
            }
        }
    }
    areas_sorted.sort_by(|x, y| x.total_cmp(y));
    let h_ref = (2.0 * areas_sorted[areas_sorted.len() / 2].max(1e-30)).sqrt();

    // Auto-select grid (with high-density cell guard).
    let (mut mx, mut my) = choose_initial_grid_dims(a, b, &tris, spec.grid_nx, spec.grid_ny);
    let mut grid_density_bumped = false;
    loop {
        let dx = a / (mx as f64);
        let dy = b / (my as f64);
        let mut counts = vec![0usize; mx * my];
        for t in &tris {
            let icx = (((t.centroid[0] / dx) - 0.5).round() as isize).clamp(1, (mx - 2) as isize) as usize;
            let icy = (((t.centroid[1] / dy) - 0.5).round() as isize).clamp(1, (my - 2) as isize) as usize;
            for ax in 0..3 {
                for ay in 0..3 {
                    counts[(icx - 1 + ax) * my + (icy - 1 + ay)] += 1;
                }
            }
        }
        let max_cnt = counts.into_iter().max().unwrap_or(0);
        if max_cnt <= MAX_STENCIL_DENSITY
            || mx >= MAX_ADAPTIVE_GRID_N
            || my >= MAX_ADAPTIVE_GRID_N
            || (spec.grid_nx > 0 && spec.grid_ny > 0)
        {
            break;
        }
        mx = (mx * 2).min(MAX_ADAPTIVE_GRID_N);
        my = (my * 2).min(MAX_ADAPTIVE_GRID_N);
        grid_density_bumped = true;
    }
    let dx = a / (mx as f64);
    let dy = b / (my as f64);

    // Build scalar stencils `tri_stencils_phi`.
    let tri_stencils_phi: Vec<Stencil3x3> =
        tris.iter().map(|t| build_triangle_stencil(t.verts, t.centroid, dx, dy, mx, my, |_| 1.0)).collect();

    // Collect interior RWGs + PEC wall-touching half-RWGs cleanly.
    let mut edges: Vec<EdgeSlot> = Vec::new();
    let mut edge_to_tri_pair: Vec<(usize, Option<usize>)> = Vec::new();
    let mut tri_half_edges: Vec<Vec<LocalEdgeRef>> = vec![Vec::new(); tris.len()];
    let mut edge_vertices_seen: BTreeMap<(usize, usize), usize> = BTreeMap::new();

    for &orig_ti in &kept_orig_indices {
        let vs = pm.panels[orig_ti].verts;
        for k in 0..3 {
            let va = vs[k].min(vs[(k + 1) % 3]);
            let vb = vs[k].max(vs[(k + 1) % 3]);
            *edge_vertices_seen.entry((va, vb)).or_insert(0) += 1;
        }
    }

    let make_half = |tri_idx: usize, opp_vert_xy: [f64; 2], sign: f64, len: f64| -> EdgeHalfSlot {
        let tg = &tris[tri_idx];
        // Note `dunavant_7` weights sum to 1 (`(1/A_t) \int dS`), cancelling `1 / tg.area` in `f_n`.
        let sx = build_triangle_stencil(tg.verts, tg.centroid, dx, dy, mx, my, |r| {
            sign * len * 0.5 * (r[0] - opp_vert_xy[0])
        });
        let sy = build_triangle_stencil(tg.verts, tg.centroid, dx, dy, mx, my, |r| {
            sign * len * 0.5 * (r[1] - opp_vert_xy[1])
        });
        EdgeHalfSlot { tri: tri_idx, sign, opp_xy: opp_vert_xy, area: tg.area, stencil_x: sx, stencil_y: sy }
    };

    for e in &pm.edges {
        let (Some(tp), Some(tm)) = (orig_to_kept[e.t_plus], orig_to_kept[e.t_minus]) else {
            continue;
        };
        let opp_p = [(pm.vertices[e.opp_plus][0] - x0).clamp(0.0, a), (pm.vertices[e.opp_plus][1] - y0).clamp(0.0, b)];
        let opp_m =
            [(pm.vertices[e.opp_minus][0] - x0).clamp(0.0, a), (pm.vertices[e.opp_minus][1] - y0).clamp(0.0, b)];
        let e_idx = edges.len();
        let h_plus = make_half(tp, opp_p, 1.0, e.length);
        let h_minus = make_half(tm, opp_m, -1.0, e.length);
        tri_half_edges[tp].push(LocalEdgeRef { edge_idx: e_idx, half_idx: 0 });
        tri_half_edges[tm].push(LocalEdgeRef { edge_idx: e_idx, half_idx: 1 });
        edges.push(EdgeSlot { length: e.length, halves: vec![h_plus, h_minus] });
        edge_to_tri_pair.push((tp, Some(tm)));
    }

    // Wall-touching boundary half-RWG edges.
    let mut tri_touches_wall = vec![false; tris.len()];
    let mut wall_edges_cand: Vec<(usize, usize, usize, usize)> = Vec::new();
    for (ti, &orig_ti) in kept_orig_indices.iter().enumerate() {
        let p = &pm.panels[orig_ti];
        for k in 0..3 {
            let va = p.verts[k];
            let vb = p.verts[(k + 1) % 3];
            let vc = p.verts[(k + 2) % 3];
            let key = (va.min(vb), va.max(vb));
            if edge_vertices_seen.get(&key).copied() != Some(1) {
                continue;
            }
            let pa = [(pm.vertices[va][0] - x0).clamp(0.0, a), (pm.vertices[va][1] - y0).clamp(0.0, b)];
            let pb = [(pm.vertices[vb][0] - x0).clamp(0.0, a), (pm.vertices[vb][1] - y0).clamp(0.0, b)];
            let on_wall = (pa[0] <= wall_tol && pb[0] <= wall_tol)
                || ((a - pa[0]).abs() <= wall_tol && (a - pb[0]).abs() <= wall_tol)
                || (pa[1] <= wall_tol && pb[1] <= wall_tol)
                || ((b - pa[1]).abs() <= wall_tol && (b - pb[1]).abs() <= wall_tol);
            if on_wall {
                wall_edges_cand.push((ti, key.0, key.1, vc));
            }
        }
    }
    wall_edges_cand.sort_unstable();
    for (ti, va, vb, vc) in wall_edges_cand {
        let pa = [(pm.vertices[va][0] - x0).clamp(0.0, a), (pm.vertices[va][1] - y0).clamp(0.0, b)];
        let pb = [(pm.vertices[vb][0] - x0).clamp(0.0, a), (pm.vertices[vb][1] - y0).clamp(0.0, b)];
        let pc = [(pm.vertices[vc][0] - x0).clamp(0.0, a), (pm.vertices[vc][1] - y0).clamp(0.0, b)];
        let len = (pb[0] - pa[0]).hypot(pb[1] - pa[1]);
        if len <= 1e-14 * a.min(b) {
            continue;
        }
        let e_idx = edges.len();
        let h_plus = make_half(ti, pc, 1.0, len);
        tri_half_edges[ti].push(LocalEdgeRef { edge_idx: e_idx, half_idx: 0 });
        tri_touches_wall[ti] = true;
        edges.push(EdgeSlot { length: len, halves: vec![h_plus] });
        edge_to_tri_pair.push((ti, None));
    }

    let n_edges = edges.len();
    let n_tris = tris.len();
    let n_grid = mx * my;

    // Sparse projection matrices `w_*_to_grid` (`nrows = n_tris / n_edges`, `ncols = n_grid` for fast forward/adjoint!).
    let w_phi_to_grid =
        assemble_stencil_csr(n_tris, n_grid, tri_stencils_phi.iter().map(|st| stencil_to_grid_entries(st, my)));
    let w_ax_to_grid = assemble_stencil_csr(
        n_edges,
        n_grid,
        edges.iter().map(|slot| {
            let mut merged: BTreeMap<usize, f64> = BTreeMap::new();
            for h in &slot.halves {
                for (r, v) in stencil_to_grid_entries(&h.stencil_x, my) {
                    *merged.entry(r).or_insert(0.0) += v;
                }
            }
            merged.into_iter().collect()
        }),
    );
    let w_ay_to_grid = assemble_stencil_csr(
        n_edges,
        n_grid,
        edges.iter().map(|slot| {
            let mut merged: BTreeMap<usize, f64> = BTreeMap::new();
            for h in &slot.halves {
                for (r, v) in stencil_to_grid_entries(&h.stencil_y, my) {
                    *merged.entry(r).or_insert(0.0) += v;
                }
            }
            merged.into_iter().collect()
        }),
    );

    let resolve_branch_or_excised_gap = |name: &str,
                                         labels: &[i32],
                                         direction: [f64; 3],
                                         mode: &str|
     -> Result<(PadProjection, PadProjection, bool), String> {
        let explicit = problem.branch_geoms.get(name);
        let has_explicit = explicit.is_some_and(|g| g.start.is_some() && g.end.is_some());
        if !has_explicit && !labels.is_empty() && labels.iter().all(|l| gap_sheet_labs.contains(l)) {
            let mut anchors: BTreeMap<usize, [f64; 2]> = BTreeMap::new();
            for &lab in labels {
                if let Some(emap) = gap_edge_touching.get(&lab) {
                    for (&kt, &(sum_xy, cnt)) in emap {
                        let avg = [sum_xy[0] / (cnt as f64), sum_xy[1] / (cnt as f64)];
                        anchors.entry(kt).or_insert(avg);
                    }
                }
            }
            if anchors.is_empty() {
                for &lab in labels {
                    if let Some(vset) = gap_vert_touching.get(&lab) {
                        for &kt in vset {
                            anchors.entry(kt).or_insert(tris[kt].centroid);
                        }
                    }
                }
            }
            if anchors.is_empty() {
                return Err(format!(
                        "excised gap sheet for lumped branch '{name}' (labels {labels:?}) touches no conducting sheet triangles"
                    ));
            }
            let (mut cx_sum, mut cy_sum, mut area_sum) = (0.0, 0.0, 0.0);
            let mut any_wall = false;
            for &lab in labels {
                if let Some(&(cs, a_s)) = gap_cent_sum.get(&lab) {
                    cx_sum += cs[0];
                    cy_sum += cs[1];
                    area_sum += a_s;
                }
                if gap_touches_wall.get(&lab).copied().unwrap_or(false) {
                    any_wall = true;
                }
            }
            let gap_c = if area_sum > 0.0 {
                [cx_sum / area_sum, cy_sum / area_sum]
            } else {
                let k = anchors.len() as f64;
                let sx: f64 = anchors.values().map(|p| p[0]).sum();
                let sy: f64 = anchors.values().map(|p| p[1]).sum();
                [sx / k, sy / k]
            };
            let d2_len = direction[0].hypot(direction[1]);
            let u2 = if d2_len > 1e-12 {
                [direction[0] / d2_len, direction[1] / d2_len]
            } else {
                // Infer gap separation direction from connected touching rim clusters if available.
                let touched: Vec<usize> = anchors.keys().copied().collect();
                let touched_set: BTreeSet<usize> = touched.iter().copied().collect();
                let mut v_to_touched: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
                for &kt in &touched {
                    for &v in &pm.panels[kept_orig_indices[kt]].verts {
                        v_to_touched.entry(v).or_default().push(kt);
                    }
                }
                let mut seen_c = BTreeSet::new();
                let mut cluster_cents = Vec::new();
                for &root in &touched {
                    if !seen_c.insert(root) {
                        continue;
                    }
                    let mut q = vec![root];
                    let mut c_sum = [0.0, 0.0];
                    let mut c_cnt = 0usize;
                    while let Some(cur) = q.pop() {
                        let pt = anchors[&cur];
                        c_sum[0] += pt[0];
                        c_sum[1] += pt[1];
                        c_cnt += 1;
                        for &v in &pm.panels[kept_orig_indices[cur]].verts {
                            if let Some(nbrs) = v_to_touched.get(&v) {
                                for &nb in nbrs {
                                    if touched_set.contains(&nb) && seen_c.insert(nb) {
                                        q.push(nb);
                                    }
                                }
                            }
                        }
                    }
                    cluster_cents.push([c_sum[0] / (c_cnt as f64), c_sum[1] / (c_cnt as f64)]);
                }
                if cluster_cents.len() >= 2 {
                    let dv = [cluster_cents[1][0] - cluster_cents[0][0], cluster_cents[1][1] - cluster_cents[0][1]];
                    let nrm = dv[0].hypot(dv[1]);
                    if nrm > 1e-30 {
                        [dv[0] / nrm, dv[1] / nrm]
                    } else {
                        [1.0, 0.0]
                    }
                } else {
                    [1.0, 0.0]
                }
            };
            let mut start_tris = Vec::new();
            let mut end_tris = Vec::new();
            for (&kt, &pt) in &anchors {
                let s = (pt[0] - gap_c[0]) * u2[0] + (pt[1] - gap_c[1]) * u2[1];
                if s <= 0.0 {
                    start_tris.push(kt);
                } else {
                    end_tris.push(kt);
                }
            }
            let mk_pad = |ts: Vec<usize>| {
                let sum_a: f64 = ts.iter().map(|&t| tris[t].area).sum();
                let weights = if sum_a > 0.0 {
                    ts.iter().map(|&t| tris[t].area / sum_a).collect()
                } else {
                    vec![1.0 / (ts.len().max(1) as f64); ts.len()]
                };
                PadProjection { tri_indices: ts, weights }
            };
            if !start_tris.is_empty() && !end_tris.is_empty() {
                return Ok((mk_pad(start_tris), mk_pad(end_tris), false));
            } else if any_wall {
                let single = if !start_tris.is_empty() { start_tris } else { end_tris };
                return Ok((mk_pad(single), PadProjection { tri_indices: Vec::new(), weights: Vec::new() }, true));
            } else {
                let all_t: Vec<usize> = anchors.keys().copied().collect();
                return Ok((mk_pad(all_t), PadProjection { tri_indices: Vec::new(), weights: Vec::new() }, false));
            }
        }
        resolve_branch_pads(name, labels, direction, mode, explicit, &tris, box_origin, a, b)
    };

    // Assemble ports & passive lumped branches.
    let mut branches: Vec<AssembledBranch> = Vec::new();
    let mut port_names = Vec::with_capacity(problem.lumped_ports.len());
    let mut port_z0 = Vec::with_capacity(problem.lumped_ports.len());
    for lp in &problem.lumped_ports {
        let (p_s, p_e, gw) = resolve_branch_or_excised_gap(&lp.name, &lp.labels, lp.direction, &lp.mode)?;
        let div_col = branch_divergence_column(n_tris, &p_s, &p_e);
        port_names.push(lp.name.clone());
        port_z0.push(lp.z0);
        branches.push(AssembledBranch {
            name: lp.name.clone(),
            kind: PlanarBranchKind::TheveninPort { z0_ohm: lp.z0 },
            div_col,
            start_tris: p_s.tri_indices,
            end_tris: p_e.tri_indices,
            touches_ground_wall: gw,
        });
    }
    let n_ports = branches.len();

    for le in &problem.lumped_elements {
        let (p_s, p_e, gw) = resolve_branch_or_excised_gap(&le.name, &le.labels, le.direction, &le.mode)?;
        match le.topology {
            LumpedElementTopology::Parallel | LumpedElementTopology::Series => {
                let div_col = branch_divergence_column(n_tris, &p_s, &p_e);
                branches.push(AssembledBranch {
                    name: le.name.clone(),
                    kind: PlanarBranchKind::Rlc {
                        r_ohm: le.r_ohm,
                        l_h: le.l_h,
                        c_f: le.c_f,
                        series: le.topology == LumpedElementTopology::Series,
                    },
                    div_col,
                    start_tris: p_s.tri_indices,
                    end_tris: p_e.tri_indices,
                    touches_ground_wall: gw,
                });
            }
            LumpedElementTopology::PiNetwork => {
                if le.mode == "single" {
                    let div_col = branch_divergence_column(n_tris, &p_s, &p_e);
                    branches.push(AssembledBranch {
                        name: le.name.clone(),
                        kind: PlanarBranchKind::PiSingle { bc: le.clone() },
                        div_col,
                        start_tris: p_s.tri_indices,
                        end_tris: p_e.tri_indices,
                        touches_ground_wall: gw,
                    });
                } else {
                    // Explicit 2-port/3-node Pi network: series across (start, end) + shunts to box ground.
                    let div_col = branch_divergence_column(n_tris, &p_s, &p_e);
                    let (r_s, l_s, c_s) = lumped_element_series_params(le);
                    if r_s > 0.0 || l_s > 0.0 || c_s > 0.0 {
                        branches.push(AssembledBranch {
                            name: format!("{}_series", le.name),
                            kind: PlanarBranchKind::Rlc { r_ohm: r_s, l_h: l_s, c_f: c_s, series: true },
                            div_col,
                            start_tris: p_s.tri_indices.clone(),
                            end_tris: p_e.tri_indices.clone(),
                            touches_ground_wall: gw,
                        });
                    }
                    let empty_pad = PadProjection { tri_indices: Vec::new(), weights: Vec::new() };
                    if (le.g_shunt_start_s > 0.0 || le.c_shunt_start_f > 0.0) && !p_s.tri_indices.is_empty() {
                        let d_sh = branch_divergence_column(n_tris, &p_s, &empty_pad);
                        branches.push(AssembledBranch {
                            name: format!("{}_shunt_start", le.name),
                            kind: PlanarBranchKind::ShuntRc { g_s: le.g_shunt_start_s, c_f: le.c_shunt_start_f },
                            div_col: d_sh,
                            start_tris: p_s.tri_indices.clone(),
                            end_tris: Vec::new(),
                            touches_ground_wall: true,
                        });
                    }
                    if (le.g_shunt_end_s > 0.0 || le.c_shunt_end_f > 0.0) && !p_e.tri_indices.is_empty() {
                        let d_sh = branch_divergence_column(n_tris, &p_e, &empty_pad);
                        branches.push(AssembledBranch {
                            name: format!("{}_shunt_end", le.name),
                            kind: PlanarBranchKind::ShuntRc { g_s: le.g_shunt_end_s, c_f: le.c_shunt_end_f },
                            div_col: d_sh,
                            start_tris: p_e.tri_indices.clone(),
                            end_tris: Vec::new(),
                            touches_ground_wall: true,
                        });
                    }
                }
            }
            LumpedElementTopology::TabulatedSParam => {
                let net = le.touchstone.clone().ok_or_else(|| {
                    format!("tabulated_sparam element '{}' missing parsed TouchstoneNetwork", le.name)
                })?;
                if net.n_ports == 1 {
                    let div_col = branch_divergence_column(n_tris, &p_s, &p_e);
                    branches.push(AssembledBranch {
                        name: le.name.clone(),
                        kind: PlanarBranchKind::Tabulated { net, z0_ohm: le.z0_ohm, sub_port: 0, partner_col: None },
                        div_col,
                        start_tris: p_s.tri_indices,
                        end_tris: p_e.tri_indices,
                        touches_ground_wall: gw,
                    });
                } else {
                    let empty_pad = PadProjection { tri_indices: Vec::new(), weights: Vec::new() };
                    let b0 = branches.len();
                    let b1 = b0 + 1;
                    let d0 = branch_divergence_column(n_tris, &p_s, &empty_pad);
                    let d1 = branch_divergence_column(n_tris, &p_e, &empty_pad);
                    branches.push(AssembledBranch {
                        name: format!("{}_p1", le.name),
                        kind: PlanarBranchKind::Tabulated {
                            net: net.clone(),
                            z0_ohm: le.z0_ohm,
                            sub_port: 0,
                            partner_col: Some(b1),
                        },
                        div_col: d0,
                        start_tris: p_s.tri_indices.clone(),
                        end_tris: Vec::new(),
                        touches_ground_wall: true,
                    });
                    branches.push(AssembledBranch {
                        name: format!("{}_p2", le.name),
                        kind: PlanarBranchKind::Tabulated {
                            net,
                            z0_ohm: le.z0_ohm,
                            sub_port: 1,
                            partner_col: Some(b0),
                        },
                        div_col: d1,
                        start_tris: p_e.tri_indices.clone(),
                        end_tris: Vec::new(),
                        touches_ground_wall: true,
                    });
                }
            }
        }
    }

    for jj in &problem.lumped_jj {
        let (p_s, p_e, gw) = resolve_branch_or_excised_gap(&jj.name, &jj.labels, jj.direction, "single")?;
        let (l_j_res, _) = resolve_jj_l_and_ej(jj.l_j, jj.e_j_hz);
        let inv_l = jj_inv_l_tot(l_j_res, jj.e_l_hz);
        let l_j_h = if inv_l > 0.0 { 1.0 / inv_l } else { 0.0 };
        let div_col = branch_divergence_column(n_tris, &p_s, &p_e);
        branches.push(AssembledBranch {
            name: jj.name.clone(),
            kind: PlanarBranchKind::Josephson { l_j_h, c_j_f: jj.c_j.max(0.0) },
            div_col,
            start_tris: p_s.tri_indices,
            end_tris: p_e.tri_indices,
            touches_ground_wall: gw,
        });
    }
    let n_branches = branches.len();

    // Detect lumped ports/branches whose start & end terminals share kept conducting triangles or interior RWG edges.
    let mut kept_interior_edges: BTreeSet<(usize, usize)> = BTreeSet::new();
    for &(ta, tb_opt) in &edge_to_tri_pair {
        if let Some(tb) = tb_opt {
            kept_interior_edges.insert((ta.min(tb), ta.max(tb)));
        }
    }
    let mut diag_warnings: Vec<DiagnosticWarning> = Vec::new();
    for br in &branches {
        if br.start_tris.is_empty() || br.end_tris.is_empty() {
            continue;
        }
        let start_set: BTreeSet<usize> = br.start_tris.iter().copied().collect();
        let shorted = br.end_tris.iter().any(|t| start_set.contains(t))
            || br
                .start_tris
                .iter()
                .any(|&ts| br.end_tris.iter().any(|&te| kept_interior_edges.contains(&(ts.min(te), ts.max(te)))));
        if shorted {
            diag_warnings.push(DiagnosticWarning {
                code: "planar_ie_port_shorted_by_metal".into(),
                severity: DiagnosticSeverity::Warning,
                message: format!(
                    "lumped branch/port '{}' start and end terminals share conducting triangles or interior RWG edges; port is shorted by metal (place port on a dedicated gap sheet or across an open gap)",
                    br.name
                ),
            });
        }
    }

    // Qin-Zhang connected components over `(edges UNION branches)`.
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n_tris];
    for &(ta, tb_opt) in &edge_to_tri_pair {
        if let Some(tb) = tb_opt {
            adj[ta].push(tb);
            adj[tb].push(ta);
        }
    }
    for br in &branches {
        let mut all_t: Vec<usize> = br.start_tris.iter().chain(&br.end_tris).copied().collect();
        all_t.sort_unstable();
        all_t.dedup();
        if let Some(&anchor) = all_t.first() {
            for &other in &all_t[1..] {
                adj[anchor].push(other);
                adj[other].push(anchor);
            }
        }
    }
    for list in &mut adj {
        list.sort_unstable();
        list.dedup();
    }
    let mut comp_tris: Vec<Vec<usize>> = Vec::new();
    let mut tri_comp = vec![0usize; n_tris];
    let mut seen = vec![false; n_tris];
    for start in 0..n_tris {
        if seen[start] {
            continue;
        }
        let mut comp = Vec::new();
        let mut stack_dfs = vec![start];
        seen[start] = true;
        while let Some(u) = stack_dfs.pop() {
            comp.push(u);
            for &v in &adj[u] {
                if !seen[v] {
                    seen[v] = true;
                    stack_dfs.push(v);
                }
            }
        }
        comp.sort_unstable();
        let cid = comp_tris.len();
        for &t in &comp {
            tri_comp[t] = cid;
        }
        comp_tris.push(comp);
    }
    let mut comp_grounded = vec![false; comp_tris.len()];
    for (t, &tw) in tri_touches_wall.iter().enumerate() {
        if tw {
            comp_grounded[tri_comp[t]] = true;
        }
    }
    for br in &branches {
        if br.touches_ground_wall {
            for &t in br.start_tris.iter().chain(&br.end_tris) {
                comp_grounded[tri_comp[t]] = true;
            }
        }
    }
    let mut comp_refs: Vec<Option<usize>> = Vec::with_capacity(comp_tris.len());
    let mut tri_to_qred: Vec<Option<usize>> = vec![None; n_tris];
    let mut qred_to_tri: Vec<usize> = Vec::new();
    for (cid, comp) in comp_tris.iter().enumerate() {
        if comp_grounded[cid] {
            comp_refs.push(None);
            for &t in comp {
                tri_to_qred[t] = Some(qred_to_tri.len());
                qred_to_tri.push(t);
            }
        } else {
            let ref_t = comp[0];
            comp_refs.push(Some(ref_t));
            for &t in &comp[1..] {
                tri_to_qred[t] = Some(qred_to_tri.len());
                qred_to_tri.push(t);
            }
        }
    }
    let n_qred = qred_to_tri.len();

    // Build `D_red` (`n_qred x n_edges`) and `D_br_red` (`n_qred x n_branches`).
    let mut d_coo = Coo::new(n_qred, n_edges);
    for (e_idx, slot) in edges.iter().enumerate() {
        for h in &slot.halves {
            if let Some(rq) = tri_to_qred[h.tri] {
                d_coo.push(rq, e_idx, h.sign * slot.length);
            }
        }
    }
    let d_red = d_coo.to_csr();

    let mut dbr_coo = Coo::new(n_qred, n_branches);
    for (b_idx, br) in branches.iter().enumerate() {
        for &(t, w) in &br.div_col {
            if let Some(rq) = tri_to_qred[t] {
                dbr_coo.push(rq, b_idx, w);
            }
        }
    }
    let d_br_red = dbr_coo.to_csr();

    // Build `SurfaceImpedanceBc` RWG Gramians `G_rwg`.
    let mut ibc_gramians = Vec::new();
    for ibc in &problem.surface_impedance {
        let mut g_coo = Coo::new(n_edges, n_edges);
        let mut has_any = false;
        for (ti, tg) in tris.iter().enumerate() {
            if !tg.sheet_label.is_some_and(|l| ibc.labels.contains(&l)) {
                continue;
            }
            let loc_edges = &tri_half_edges[ti];
            if loc_edges.is_empty() {
                continue;
            }
            has_any = true;
            // Exact degree-2 integration: int_T (r - opp_a).(r - opp_b) dA / A
            // = (c - opp_a).(c - opp_b) + (1/12) * sum_k |v_k - c|^2.
            let var_r = ((tg.verts[0][0] - tg.centroid[0]).powi(2)
                + (tg.verts[0][1] - tg.centroid[1]).powi(2)
                + (tg.verts[1][0] - tg.centroid[0]).powi(2)
                + (tg.verts[1][1] - tg.centroid[1]).powi(2)
                + (tg.verts[2][0] - tg.centroid[0]).powi(2)
                + (tg.verts[2][1] - tg.centroid[1]).powi(2))
                / 12.0;
            for ea in loc_edges {
                let sa = &edges[ea.edge_idx];
                let ha = &sa.halves[ea.half_idx];
                let ca = [tg.centroid[0] - ha.opp_xy[0], tg.centroid[1] - ha.opp_xy[1]];
                for eb in loc_edges {
                    let sb = &edges[eb.edge_idx];
                    let hb = &sb.halves[eb.half_idx];
                    let cb = [tg.centroid[0] - hb.opp_xy[0], tg.centroid[1] - hb.opp_xy[1]];
                    let dot_mean = ca[0] * cb[0] + ca[1] * cb[1] + var_r;
                    let val = (ha.sign * hb.sign * sa.length * sb.length / (4.0 * tg.area)) * dot_mean;
                    g_coo.push(ea.edge_idx, eb.edge_idx, val);
                }
            }
        }
        if has_any {
            ibc_gramians.push((ibc.clone(), g_coo.to_csr()));
        }
    }

    // One-time static spectral weights and real `StaticGridGreenTable` / `StaticGreenTable`.
    let mu_dual = build_mu_dual_stack(&pm.stack);
    let inv_dx_dy = 1.0 / (dx * dy);
    let mut w_p_stat = vec![0.0_f64; n_grid];
    let mut w_l_nd_stat = vec![0.0_f64; n_grid];
    let mut w_l_dn_stat = vec![0.0_f64; n_grid];
    let z_s = pm.stack.z_sheet;
    for ix in 0..mx {
        let kx_d = ((ix + 1) as f64) * PI / a;
        let kx_n = (ix as f64) * PI / a;
        for iy in 0..my {
            let ky_d = ((iy + 1) as f64) * PI / b;
            let ky_n = (iy as f64) * PI / b;
            let idx = ix * my + iy;
            w_p_stat[idx] = pm.stack.spectral_static_green(kx_d.hypot(ky_d), z_s, z_s) * inv_dx_dy;
            w_l_nd_stat[idx] = eval_g_a_stat_spectral(&mu_dual, kx_n.hypot(ky_d)) * inv_dx_dy;
            w_l_dn_stat[idx] = eval_g_a_stat_spectral(&mu_dual, kx_d.hypot(ky_n)) * inv_dx_dy;
        }
    }

    let grid_p_stat = StaticGridGreenTable::new(BoxParity2d::DD, mx, my, &w_p_stat);
    let grid_nd_stat = StaticGridGreenTable::new(BoxParity2d::ND, mx, my, &w_l_nd_stat);
    let grid_dn_stat = StaticGridGreenTable::new(BoxParity2d::DN, mx, my, &w_l_dn_stat);

    let r_cut = ((spec.near_radius + 2) as f64) * dx.max(dy);
    let r_cut_sq = r_cut * r_cut;
    let (z_lo, z_hi) =
        pm.stack.layers.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), l| (lo.min(l.z0), hi.max(l.z1)));
    let h_tot = (z_hi - z_lo).abs().max(1e-12);
    let rho_min = 1e-6 * h_ref.min(h_tot).max(1e-12);
    let rho_max = r_cut.max(20.0 * h_tot).max(10.0 * rho_min);
    let p_table = pm.stack.static_green_table_with_range(rho_min, rho_max);
    let a_table = mu_dual.static_green_table_with_range(rho_min, rho_max);
    let c_phi_sing_scale = p_table.c_inf_sheet() / (4.0 * PI * EPS0);
    let mu0_eps0 = MU0 * EPS0;
    let c_a_sing_scale = a_table.c_inf_sheet() * mu0_eps0 / (4.0 * PI * EPS0);

    // Near-field triangle pairs `(i, j)` with `max(|icx_i - icx_j|, |icy_i - icy_j|) <= near_radius + 1`.
    let near_cell_rad = spec.near_radius + 1;
    let mut cell_to_tris: Vec<Vec<usize>> = vec![Vec::new(); mx * my];
    for (t, st) in tri_stencils_phi.iter().enumerate() {
        cell_to_tris[st.icx * my + st.icy].push(t);
    }
    let mut near_tri_neighbors: Vec<Vec<usize>> = vec![Vec::new(); n_tris];
    for ti in 0..n_tris {
        let st = &tri_stencils_phi[ti];
        let ix0 = st.icx.saturating_sub(near_cell_rad);
        let ix1 = (st.icx + near_cell_rad).min(mx - 1);
        let iy0 = st.icy.saturating_sub(near_cell_rad);
        let iy1 = (st.icy + near_cell_rad).min(my - 1);
        let mut nbrs = Vec::new();
        for cx in ix0..=ix1 {
            for cy in iy0..=iy1 {
                nbrs.extend_from_slice(&cell_to_tris[cx * my + cy]);
            }
        }
        nbrs.sort_unstable();
        nbrs.dedup();
        near_tri_neighbors[ti] = nbrs;
    }

    // Evaluate all upper-triangle pairs `(ti, tj)` deterministically in parallel chunks.
    let pairs_upper: Vec<(usize, usize)> = near_tri_neighbors
        .iter()
        .enumerate()
        .flat_map(|(ti, nbrs)| nbrs.iter().copied().filter(move |&tj| tj >= ti).map(move |tj| (ti, tj)))
        .collect();
    let n_threads = fem_par::threads().max(1);
    let chunk_sz = (pairs_upper.len() / n_threads / 4).clamp(8, 256);
    let n_chunks = pairs_upper.len().div_ceil(chunk_sz);
    let parallel = pairs_upper.len() >= 16 && n_chunks > 1;
    let chunk_results = par::chunk_map(n_chunks, parallel, |ci| {
        let lo = ci * chunk_sz;
        let hi = (lo + chunk_sz).min(pairs_upper.len());
        let chunk = &pairs_upper[lo..hi];
        let mut out_p = Vec::with_capacity(chunk.len());
        let mut out_l = Vec::new();
        for &(ti, tj) in chunk {
            let same_tri = ti == tj;
            let (p_exact, l_exact) = eval_tri_pair_exact_static(
                &tris[ti],
                &tris[tj],
                &p_table,
                c_phi_sing_scale,
                &a_table,
                mu0_eps0,
                c_a_sing_scale,
                a,
                b,
                r_cut_sq,
                &tri_half_edges[ti],
                &tri_half_edges[tj],
                &edges,
            );
            let p_grid = eval_grid_pair_bilinear(&grid_p_stat, &tri_stencils_phi[ti], &tri_stencils_phi[tj]);
            out_p.push((ti, tj, p_exact, p_exact - p_grid));
            let ej_len = tri_half_edges[tj].len();
            if same_tri {
                for ii in 0..ej_len {
                    let ei = &tri_half_edges[ti][ii];
                    let hi = &edges[ei.edge_idx].halves[ei.half_idx];
                    for jj in ii..ej_len {
                        let ej = &tri_half_edges[tj][jj];
                        let hj = &edges[ej.edge_idx].halves[ej.half_idx];
                        let l_ex = 0.5 * (l_exact[ii * ej_len + jj] + l_exact[jj * ej_len + ii]);
                        let l_gr = eval_grid_pair_bilinear(&grid_nd_stat, &hi.stencil_x, &hj.stencil_x)
                            + eval_grid_pair_bilinear(&grid_dn_stat, &hi.stencil_y, &hj.stencil_y);
                        // Push once for diagonal `ii == jj`, or symmetrically (`!same_tri` branch) for `jj > ii`.
                        out_l.push((ii == jj, ei.edge_idx, ej.edge_idx, l_ex, l_ex - l_gr));
                    }
                }
            } else {
                for (ii, ei) in tri_half_edges[ti].iter().enumerate() {
                    let hi = &edges[ei.edge_idx].halves[ei.half_idx];
                    for (jj, ej) in tri_half_edges[tj].iter().enumerate() {
                        let hj = &edges[ej.edge_idx].halves[ej.half_idx];
                        let l_ex = l_exact[ii * ej_len + jj];
                        let l_gr = eval_grid_pair_bilinear(&grid_nd_stat, &hi.stencil_x, &hj.stencil_x)
                            + eval_grid_pair_bilinear(&grid_dn_stat, &hi.stencil_y, &hj.stencil_y);
                        out_l.push((false, ei.edge_idx, ej.edge_idx, l_ex, l_ex - l_gr));
                    }
                }
            }
        }
        (out_p, out_l)
    });

    let mut zp_coo = Coo::new(n_tris, n_tris);
    let mut zpe_coo = Coo::new(n_tris, n_tris);
    let mut zl_coo = Coo::new(n_edges, n_edges);
    let mut zle_coo = Coo::new(n_edges, n_edges);
    for (out_p, out_l) in chunk_results {
        for (ti, tj, p_ex, p_corr) in out_p {
            zp_coo.push(ti, tj, p_corr);
            zpe_coo.push(ti, tj, p_ex);
            if ti != tj {
                zp_coo.push(tj, ti, p_corr);
                zpe_coo.push(tj, ti, p_ex);
            }
        }
        for (same_tri, ei, ej, l_ex, l_corr) in out_l {
            zl_coo.push(ei, ej, l_corr);
            zle_coo.push(ei, ej, l_ex);
            if !same_tri {
                zl_coo.push(ej, ei, l_corr);
                zle_coo.push(ej, ei, l_ex);
            }
        }
    }
    let z_near_p = zp_coo.to_csr();
    let z_exact_near_p = zpe_coo.to_csr();
    let z_near_l = zl_coo.to_csr();
    let z_exact_near_l = zle_coo.to_csr();

    let lossless_boxed = pm.stack.bottom_pec && pm.stack.top_pec && !pm.stack.is_lossy();
    let poles = if spec.enable_pole_deflation {
        detect_box_poles(
            &pm.stack,
            lossless_boxed,
            a,
            b,
            mx,
            my,
            spec.f_min,
            spec.f_max,
            spec.pole_margin_frac,
            &w_phi_to_grid,
            &w_ax_to_grid,
            &w_ay_to_grid,
            &qred_to_tri,
            &tri_comp,
            &comp_refs,
        )
    } else {
        Vec::new()
    };

    let mut deflated_dd_bins: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    let mut deflated_nd_bins: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    let mut deflated_dn_bins: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    for (p_idx, p) in poles.iter().enumerate() {
        match p.kind {
            PoleKind::Tm => {
                deflated_dd_bins.entry((p.mx_idx, p.my_idx)).or_default().push(p_idx);
            }
            PoleKind::Te => {
                if p.vx_norm > 0.0 && p.my_idx >= 1 {
                    deflated_nd_bins.entry((p.mx_idx, p.my_idx - 1)).or_default().push(p_idx);
                }
                if p.vy_norm > 0.0 && p.mx_idx >= 1 {
                    deflated_dn_bins.entry((p.mx_idx - 1, p.my_idx)).or_default().push(p_idx);
                }
            }
        }
    }

    let solver_choice = spec.solver.clone();
    Ok(PlanarIeAssembly {
        spec,
        stack: pm.stack.clone(),
        lossless_boxed,
        box_origin,
        a,
        b,
        mx,
        my,
        dx,
        dy,
        h_ref,
        tris,
        edges,
        tri_stencils_phi,
        w_phi_to_grid,
        w_ax_to_grid,
        w_ay_to_grid,
        w_p_stat,
        w_l_nd_stat,
        w_l_dn_stat,
        z_near_p,
        z_near_l,
        z_exact_near_p,
        z_exact_near_l,
        comp_refs,
        tri_comp,
        tri_to_qred,
        qred_to_tri,
        d_red,
        d_br_red,
        n_edges,
        n_qred,
        n_ports,
        n_branches,
        branches,
        port_names,
        port_z0,
        ibc_gramians,
        poles,
        deflated_dd_bins,
        deflated_nd_bins,
        deflated_dn_bins,
        solver_choice,
        grid_density_bumped,
        diag_warnings,
    })
}

/// Solves all `n_ports` excitations at `freq_hz`, returning `(S_matrix_pxp, rep_x_port0, rel_res, iters, backend)`.
fn solve_single_freq_ports(
    asm: &PlanarIeAssembly,
    freq_hz: f64,
    gcrodr_state: &mut Option<GcroDr<C64>>,
) -> Result<(Vec<Vec<C64>>, Vec<C64>, f64, usize, &'static str), String> {
    progress::check()?;
    let omega = 2.0 * PI * freq_hz;
    let n_sys = asm.n_sys();
    let n_e = asm.n_edges;
    let n_q = asm.n_qred;
    let off_b = n_e + n_q;
    let (_, _, s_b, _, _) = asm.scales(omega);

    let use_direct = match asm.solver_choice.as_str() {
        "direct" => {
            if n_sys > MAX_DENSE_LBLT_DOFS {
                return Err(format!(
                    "solver='direct' supports up to {MAX_DENSE_LBLT_DOFS} DOFs (got {n_sys}); use 'auto' or 'gcrodr'"
                ));
            }
            true
        }
        "gcrodr" => false,
        _ => n_sys <= MAX_DENSE_LBLT_DOFS,
    };

    let p_ports = asm.n_ports;
    let nrhs = p_ports.max(1);
    let mut rhs_cols = vec![C64::ZERO; n_sys * nrhs];
    for q in 0..p_ports {
        let v_th = 2.0 * asm.port_z0[q].sqrt();
        rhs_cols[q * n_sys + off_b + q] = C64::new(-s_b * v_th, 0.0);
    }

    let (sol_cols, worst_res, total_iters, backend) = if use_direct {
        let a = build_dense_system_matrix(asm, omega)?;
        let mut x = rhs_cols.clone();
        if !dense_sym_lblt_solve(&a, n_sys, &mut x, nrhs) {
            return Err(format!("dense_sym_lblt_solve failed at f = {:.6} GHz (singular system)", freq_hz / 1e9));
        }
        let mut worst = 0.0_f64;
        for col in 0..nrhs {
            let b_slice = &rhs_cols[col * n_sys..(col + 1) * n_sys];
            let x_slice = &x[col * n_sys..(col + 1) * n_sys];
            let b_norm = b_slice.iter().map(|v| v.norm_sqr()).sum::<f64>().sqrt();
            if b_norm > 0.0 {
                let mut res_norm2 = 0.0;
                for r in 0..n_sys {
                    let mut ax = C64::ZERO;
                    for c_idx in 0..n_sys {
                        ax += a[c_idx * n_sys + r] * x_slice[c_idx];
                    }
                    res_norm2 += (b_slice[r] - ax).norm_sqr();
                }
                worst = worst.max(res_norm2.sqrt() / b_norm);
            }
        }
        (x, worst, 1, "DenseSymLblt")
    } else {
        let op = PlanarIeOperator::new(asm, omega)?;
        let precond = PlanarLocalPrecond::build(asm, omega)?;
        let solver = gcrodr_state.get_or_insert_with(|| {
            GcroDr::new(GcroDrOptions {
                tol: Tolerances { rtol: asm.spec.tol, atol: 1e-30, dtol: 1e4, max_it: 400 },
                m: 40,
                k: 12,
                initial_guess_nonzero: false,
                record_history: false,
            })
        });
        solver.matrix_changed();
        let mut x = vec![C64::ZERO; n_sys * nrhs];
        let mut worst = 0.0_f64;
        let mut iters = 0usize;
        let mut tmp_ax = vec![C64::ZERO; n_sys];
        for col in 0..nrhs {
            let b_slice = &rhs_cols[col * n_sys..(col + 1) * n_sys];
            let x_slice = &mut x[col * n_sys..(col + 1) * n_sys];
            let b_norm = b_slice.iter().map(|v| v.norm_sqr()).sum::<f64>().sqrt();
            if b_norm == 0.0 {
                continue;
            }
            let info = solver.solve(&op, &precond, b_slice, x_slice);
            iters += info.iterations;
            op.apply(x_slice, &mut tmp_ax);
            let mut r2 = 0.0;
            for r in 0..n_sys {
                r2 += (b_slice[r] - tmp_ax[r]).norm_sqr();
            }
            let rel = r2.sqrt() / b_norm;
            worst = worst.max(rel);
            if !info.reason.is_converged() && rel > 100.0 * asm.spec.tol {
                return Err(format!(
                    "GcroDr failed to converge at f = {:.6} GHz ({}): rel_res = {rel:.3e}",
                    freq_hz / 1e9,
                    info.reason
                ));
            }
        }
        (x, worst, iters, "GcroDrPfft")
    };

    let mut s_mat = vec![vec![C64::ZERO; p_ports]; p_ports];
    for q in 0..p_ports {
        for p in 0..p_ports {
            let delta = if p == q { 1.0 } else { 0.0 };
            let x_bp = sol_cols[q * n_sys + off_b + p];
            s_mat[p][q] = C64::new(delta, 0.0) + x_bp.scale(s_b * asm.port_z0[p].sqrt());
        }
    }
    let rep_x = sol_cols[..n_sys].to_vec();
    Ok((s_mat, rep_x, worst_res, total_iters, backend))
}

/// Stage 2: Runs the frequency sweep (Adaptive AAA or Uniform) on an assembled 2.5D model.
pub fn solve_planar_ie_system(asm: &PlanarIeAssembly) -> Result<PlanarIeSweep, String> {
    let t0 = Instant::now();
    let freqs_hz: Vec<f64> = if let Some(fs) = asm.spec.freqs_hz.as_ref().filter(|v| !v.is_empty()) {
        fs.clone()
    } else if asm.spec.n_points <= 1 {
        vec![asm.spec.f_min]
    } else {
        (0..asm.spec.n_points)
            .map(|k| asm.spec.f_min + (asm.spec.f_max - asm.spec.f_min) * (k as f64) / ((asm.spec.n_points - 1) as f64))
            .collect()
    };

    let p_ports = asm.n_ports;
    let mut gcrodr_state: Option<GcroDr<C64>> = None;
    let mut worst_rel = 0.0_f64;
    let mut total_iters = 0usize;
    let mut backend_name =
        if asm.solver_choice == "gcrodr" || asm.n_sys() > MAX_DENSE_LBLT_DOFS { "GcroDrPfft" } else { "DenseSymLblt" }
            .to_string();

    let use_aaa = p_ports >= 1
        && asm.spec.sweep_mode != "uniform"
        && freqs_hz.len() > 7
        && (freqs_hz.last().unwrap() - freqs_hz[0]) > 1e-12 * freqs_hz[0].max(1.0);

    let mut rep_freq_hz = freqs_hz[freqs_hz.len() / 2];
    let mut rep_x_opt: Option<Vec<C64>> = None;

    let (s_grid_c, hdm_solves, rom_dim, anchor_freqs_hz, max_residual) = if use_aaa {
        let aaa_cfg = AdaptiveAaaConfig {
            tol: asm.spec.aaa_tol,
            max_samples: asm.spec.max_hdm_solves,
            n_seed: 7,
            seed_freqs_hz: Vec::new(),
        };
        let mut hdm_x_cache: BTreeMap<u64, Vec<C64>> = BTreeMap::new();
        let res = adaptive_aaa_sample(&freqs_hz, p_ports, &aaa_cfg, |f| {
            let (s_k, rx, rel, iters, bk) = solve_single_freq_ports(asm, f, &mut gcrodr_state)?;
            worst_rel = worst_rel.max(rel);
            total_iters += iters;
            backend_name = bk.to_string();
            hdm_x_cache.insert(f.to_bits(), rx);
            Ok(s_k)
        })?;
        let s_mats: Vec<Vec<Vec<C64>>> = res.matrices;
        // Pick closest anchor to midband/dip for field reconstruction.
        if let Some((best_bits, x_best)) = hdm_x_cache.iter().min_by(|(a_b, _), (b_b, _)| {
            let fa = f64::from_bits(**a_b);
            let fb = f64::from_bits(**b_b);
            (fa - rep_freq_hz).abs().total_cmp(&(fb - rep_freq_hz).abs())
        }) {
            rep_freq_hz = f64::from_bits(*best_bits);
            rep_x_opt = Some(x_best.clone());
        }
        (s_mats, res.sample_count, res.support_count, res.sample_freqs_hz, res.max_rel_delta)
    } else {
        let mut s_mats = Vec::with_capacity(freqs_hz.len());
        let rep_idx = freqs_hz.len() / 2;
        for (idx, &f) in freqs_hz.iter().enumerate() {
            let (s_k, rx, rel, iters, bk) = solve_single_freq_ports(asm, f, &mut gcrodr_state)?;
            worst_rel = worst_rel.max(rel);
            total_iters += iters;
            backend_name = bk.to_string();
            if idx == rep_idx {
                rep_freq_hz = f;
                rep_x_opt = Some(rx);
            }
            s_mats.push(s_k);
        }
        (s_mats, freqs_hz.len(), 0, freqs_hz.clone(), worst_rel)
    };

    let rep_x_scaled = rep_x_opt.unwrap_or_else(|| vec![C64::ZERO; asm.n_sys()]);
    let mut s_matrix = Vec::with_capacity(freqs_hz.len());
    let mut z_matrix = Vec::with_capacity(freqs_hz.len());
    let mut y_matrix = Vec::with_capacity(freqs_hz.len());
    let mut max_passivity = 0.0_f64;
    let mut max_reciprocity = 0.0_f64;
    for s_k in &s_grid_c {
        if p_ports > 0 {
            let (pass_k, recip_k) = s_matrix_passivity_and_reciprocity(s_k);
            max_passivity = max_passivity.max(pass_k);
            max_reciprocity = max_reciprocity.max(recip_k);
            let (s_out, z_out, y_out, _) = s_to_z_and_y_checked(s_k, &asm.port_z0);
            s_matrix.push(s_out);
            z_matrix.push(z_out);
            y_matrix.push(y_out);
        } else {
            s_matrix.push(Vec::new());
            z_matrix.push(Vec::new());
            y_matrix.push(Vec::new());
        }
    }

    let mut diag_warnings = asm.diag_warnings.clone();
    if p_ports > 0 {
        diag_warnings.push(DiagnosticWarning {
            code: "s_matrix_passivity_reciprocity".into(),
            severity: DiagnosticSeverity::Info,
            message: format!(
                "passivity max sigma_max(S) = {max_passivity:.6}, reciprocity max ||S - S^T||_F = {max_reciprocity:.2e}"
            ),
        });
        if max_passivity > 1.0 + 1e-4 {
            diag_warnings.push(DiagnosticWarning {
                code: "non_passive_s_matrix".into(),
                severity: DiagnosticSeverity::Warning,
                message: format!("planar_ie S-matrix exceeds passivity bound: sigma_max(S) = {max_passivity:.6}"),
            });
        }
    }
    if asm.grid_density_bumped {
        diag_warnings.push(DiagnosticWarning {
            code: "planar_ie_grid_density_bumped".into(),
            severity: DiagnosticSeverity::Info,
            message: format!("high-density panel guard refined FFT grid to {}x{}", asm.mx, asm.my),
        });
    }

    // Resonance / min-|S21| summary matching `driven`.
    let mut rep_idx = 0usize;
    let mut min_mag = f64::INFINITY;
    for (k, sk) in s_matrix.iter().enumerate() {
        if p_ports == 0 {
            continue;
        }
        let pair = if p_ports >= 2 { sk[1][0] } else { sk[0][0] };
        let mag = pair[0].hypot(pair[1]);
        if mag < min_mag {
            min_mag = mag;
            rep_idx = k;
        }
    }
    let f_res_hz = freqs_hz[rep_idx];
    let s21_min_db = if p_ports > 0 { 20.0 * min_mag.max(1e-30).log10() } else { 0.0 };

    let driven_data = DrivenPortData {
        freqs_hz,
        ports: asm.port_names.clone(),
        z0_ohm: vec![asm.port_z0.iter().map(|&z| [z, 0.0]).collect()],
        s_matrix,
        z_matrix,
        y_matrix,
        hdm_solves,
        rom_dim,
        anchor_freqs_hz,
        max_residual,
    };

    Ok(PlanarIeSweep {
        driven_data,
        backend_name,
        s21_min_db,
        f_res_hz,
        rep_freq_hz,
        rep_x_scaled,
        sweep_seconds: t0.elapsed().as_secs_f64(),
        worst_rel_residual: worst_rel,
        total_krylov_iters: total_iters,
        diag_warnings,
    })
}

/// Stage 3: Evaluates surface currents and potentials at representative frequency and packs `SolveResult`.
pub fn planar_ie_fields(asm: &PlanarIeAssembly, sweep: &PlanarIeSweep) -> Result<SolveResult, String> {
    let omega = 2.0 * PI * sweep.rep_freq_hz;
    let n_e = asm.n_edges;
    let n_q = asm.n_qred;
    let n_t = asm.tris.len();
    let (s_i, s_q, _, _, _) = asm.scales(omega);

    let mut js_x = vec![C64::ZERO; n_t];
    let mut js_y = vec![C64::ZERO; n_t];
    for (e, slot) in asm.edges.iter().enumerate() {
        let i_e = sweep.rep_x_scaled[e].scale(s_i);
        if i_e == C64::ZERO {
            continue;
        }
        for h in &slot.halves {
            let tg = &asm.tris[h.tri];
            let coeff = h.sign * slot.length / (2.0 * h.area);
            js_x[h.tri] += i_e.scale(coeff * (tg.centroid[0] - h.opp_xy[0]));
            js_y[h.tri] += i_e.scale(coeff * (tg.centroid[1] - h.opp_xy[1]));
        }
    }
    let js_mag: Vec<f64> = js_x.iter().zip(&js_y).map(|(x, y)| (x.norm_sqr() + y.norm_sqr()).sqrt()).collect();
    let js_max = js_mag.iter().copied().fold(0.0_f64, f64::max).max(1e-30);
    let e_mag: Vec<f64> = js_mag.iter().map(|v| v / js_max).collect();
    let re_jsx: Vec<f64> = js_x.iter().map(|v| v.re).collect();
    let re_jsy: Vec<f64> = js_y.iter().map(|v| v.re).collect();

    let mut q_red_phys = vec![C64::ZERO; n_q];
    for r in 0..n_q {
        q_red_phys[r] = sweep.rep_x_scaled[n_e + r].scale(s_q);
    }
    let mut q_full = vec![C64::ZERO; n_t];
    asm.expand_charge_c(&q_red_phys, &mut q_full);
    let re_q: Vec<f64> = q_full.iter().map(|v| v.re).collect();

    let mut diag = EmsDiag::new(sweep.backend_name.clone());
    diag.max_algebraic_residual = sweep.worst_rel_residual;
    diag.warnings.extend(sweep.diag_warnings.clone());
    let (diagnostics, error_budget) = diag.finish();

    let solution = Solution {
        label: format!("planar_ie {:.6} GHz", sweep.rep_freq_hz / 1e9),
        value: Some(sweep.rep_freq_hz),
        eigenvalue: None,
        fields: vec![
            Field::scalar("|E|", "a.u.", e_mag),
            Field::scalar("|J_s|", "A/m", js_mag),
            Field::scalar("Re Jsx", "A/m", re_jsx),
            Field::scalar("Re Jsy", "A/m", re_jsy),
            Field::scalar("Re q", "C", re_q),
        ],
        cell_fields: Vec::new(),
    };

    let n_pts = sweep.driven_data.freqs_hz.len();
    let p_ports = asm.n_ports;
    let scalars = vec![
        sweep.driven_data.scalar(),
        ("hdm_solves".into(), PhysScalar::Num(sweep.driven_data.hdm_solves as f64)),
        ("rom_dim".into(), PhysScalar::Num(sweep.driven_data.rom_dim as f64)),
        ("max_prom_residual".into(), PhysScalar::Num(sweep.driven_data.max_residual)),
        ("S21_min_dB".into(), PhysScalar::Num(sweep.s21_min_db)),
        ("f_res_Hz".into(), PhysScalar::Num(sweep.f_res_hz)),
        ("n_rwg_dofs".into(), PhysScalar::Num(asm.n_edges as f64)),
        ("n_charge_dofs".into(), PhysScalar::Num(asm.n_qred as f64)),
        ("n_pole_dofs".into(), PhysScalar::Num(asm.n_pole_dofs() as f64)),
        FieldFrame { lateral: 0, normal: 2, propagation: 1, left_handed: false, outside: Vec::new() }.scalar(),
    ];

    let mut log = vec![format!(
        "planar_ie [{:.4}..{:.4} GHz, {} points, {} port(s), grid {}x{}, backend={}]: {} HDM solve(s), {} total DOFs ({} RWG + {} charge + {} branch + {} pole), {} krylov iters, {:.4} s",
        asm.spec.f_min / 1e9,
        asm.spec.f_max / 1e9,
        n_pts,
        p_ports,
        asm.mx,
        asm.my,
        sweep.backend_name,
        sweep.driven_data.hdm_solves,
        asm.n_sys(),
        asm.n_edges,
        asm.n_qred,
        asm.n_branches,
        asm.n_pole_dofs(),
        sweep.total_krylov_iters,
        sweep.sweep_seconds,
    )];
    for w in &sweep.diag_warnings {
        if w.severity == DiagnosticSeverity::Warning {
            log.push(format!("warning [{}]: {}", w.code, w.message));
        }
    }

    Ok(SolveResult {
        physics: "ems".into(),
        study: "planar_ie".into(),
        order: 1,
        dim: 3,
        solutions: vec![solution],
        scalars,
        mode_scalars: Vec::new(),
        log,
        dofs: asm.n_sys(),
        seconds: sweep.sweep_seconds,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    })
}

/// One-call convenience entry running all three stages (`assemble_planar_ie`, `solve_planar_ie_system`, `planar_ie_fields`).
pub fn solve_planar_ie(pm: &PlanarModel, problem: &Problem) -> Result<SolveResult, String> {
    let asm = assemble_planar_ie(pm, problem)?;
    let sweep = solve_planar_ie_system(&asm)?;
    planar_ie_fields(&asm, &sweep)
}

/// Evaluates the explicit dense complex-symmetric A-EFIE matrix at `freq_hz` (`N_sys <= 4096`),
/// useful for condition-number, symmetry, and lossless-passivity verification.
pub fn assemble_planar_ie_dense_matrix_at(asm: &PlanarIeAssembly, freq_hz: f64) -> Result<Vec<C64>, String> {
    build_dense_system_matrix(asm, 2.0 * PI * freq_hz)
}

/// Evaluates the raw physical EFIE operator `Z_EFIE(f) = Z_s + i*omega*L + (1/(i*omega)) * D^T P D`
/// (`n_edges x n_edges`) explicitly at `freq_hz` for direct lossless passivity checks (`Re(Z) == 0`).
pub fn assemble_planar_ie_efie_matrix_at(asm: &PlanarIeAssembly, freq_hz: f64) -> Result<Vec<C64>, String> {
    let omega = 2.0 * PI * freq_hz;
    let n_e = asm.n_edges;
    let n_t = asm.tris.len();
    let (w_dd, w_nd, w_dn) = eval_spectral_bin_weights(asm, omega);
    let build_pair = |parity: BoxParity2d, weights: &[C64]| {
        let re_w: Vec<f64> = weights.iter().map(|v| v.re).collect();
        let tab_re = StaticGridGreenTable::new(parity, asm.mx, asm.my, &re_w);
        let tab_im = (!asm.lossless_boxed && weights.iter().any(|v| v.im.abs() > 0.0)).then(|| {
            let im_w: Vec<f64> = weights.iter().map(|v| v.im).collect();
            StaticGridGreenTable::new(parity, asm.mx, asm.my, &im_w)
        });
        (tab_re, tab_im)
    };
    let (tp_re, tp_im) = build_pair(BoxParity2d::DD, &w_dd);
    let (tnd_re, tnd_im) = build_pair(BoxParity2d::ND, &w_nd);
    let (tdn_re, tdn_im) = build_pair(BoxParity2d::DN, &w_dn);
    let eval_tab =
        |tre: &StaticGridGreenTable, tim: Option<&StaticGridGreenTable>, si: &Stencil3x3, sj: &Stencil3x3| {
            C64::new(eval_grid_pair_bilinear(tre, si, sj), tim.map_or(0.0, |t| eval_grid_pair_bilinear(t, si, sj)))
        };

    let mut p_full = vec![C64::ZERO; n_t * n_t];
    for i in 0..n_t {
        for j in 0..=i {
            let v = eval_tab(&tp_re, tp_im.as_ref(), &asm.tri_stencils_phi[i], &asm.tri_stencils_phi[j]);
            p_full[i * n_t + j] = v;
            p_full[j * n_t + i] = v;
        }
    }
    for i in 0..n_t {
        let (cols, vals) = asm.z_near_p.row(i);
        for (&j, &v) in cols.iter().zip(vals) {
            p_full[i * n_t + j as usize] += C64::new(v, 0.0);
        }
    }
    // Add deflated TM pole terms into `P_full` if active.
    for pole in &asm.poles {
        if pole.kind == PoleKind::Tm {
            let (gp, _) = pole_delta_and_inv(pole, omega);
            let gp_s = gp.scale(pole.u_norm * pole.u_norm);
            let mut u_full = vec![0.0_f64; n_t];
            for (r, &t) in asm.qred_to_tri.iter().enumerate() {
                u_full[t] = pole.mode_u_hat[r];
                if let Some(ref_t) = asm.comp_refs[asm.tri_comp[t]] {
                    u_full[ref_t] -= pole.mode_u_hat[r];
                }
            }
            for i in 0..n_t {
                for j in 0..n_t {
                    p_full[i * n_t + j] += gp_s.scale(u_full[i] * u_full[j]);
                }
            }
        }
    }

    let mut z = vec![C64::ZERO; n_e * n_e];
    for m in 0..n_e {
        for n in 0..=m {
            let mut l_mn = C64::ZERO;
            for hm in &asm.edges[m].halves {
                for hn in &asm.edges[n].halves {
                    l_mn += eval_tab(&tnd_re, tnd_im.as_ref(), &hm.stencil_x, &hn.stencil_x);
                    l_mn += eval_tab(&tdn_re, tdn_im.as_ref(), &hm.stencil_y, &hn.stencil_y);
                }
            }
            let mut dpd = C64::ZERO;
            for hm in &asm.edges[m].halves {
                let dm = hm.sign * asm.edges[m].length;
                for hn in &asm.edges[n].halves {
                    let dn = hn.sign * asm.edges[n].length;
                    dpd += p_full[hm.tri * n_t + hn.tri].scale(dm * dn);
                }
            }
            let val = l_mn * C64::new(0.0, omega) + dpd / C64::new(0.0, omega);
            z[n * n_e + m] = val;
            z[m * n_e + n] = val;
        }
    }
    for m in 0..n_e {
        let (cols, vals) = asm.z_near_l.row(m);
        for (&n, &v) in cols.iter().zip(vals) {
            let add = C64::new(0.0, omega * v);
            z[(n as usize) * n_e + m] += add;
        }
    }
    for (ibc, gram) in &asm.ibc_gramians {
        let (r_s, l_k) = ibc.eval_zs_at(freq_hz);
        let zs = C64::new(r_s, omega * l_k);
        for m in 0..n_e {
            let (cols, vals) = gram.row(m);
            for (&c, &v) in cols.iter().zip(vals) {
                z[(c as usize) * n_e + m] += zs.scale(v);
            }
        }
    }
    Ok(z)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BranchTerminalGeom, Problem, Study};
    use femcore::linalg::dense::Dense;
    use femcore::linalg::driver::svd_c64_dense;
    use femcore::linalg::fft2d::transform_2d_c64;
    use femcore::mesh::SimplexMesh;
    use femcore::planar::{DielectricLayer, LayeredStack, PlanarModelOptions};
    use femcore::testkit::rect;
    use nyx_physics::DrivenPortData;
    use std::collections::BTreeSet;

    fn make_shifted_rect_planar_model(
        x0_strip: f64,
        y0_strip: f64,
        lx: f64,
        ly: f64,
        nx: usize,
        ny: usize,
        box_a: f64,
        box_b: f64,
        layers: Vec<DielectricLayer>,
        z_sheet: f64,
    ) -> PlanarModel {
        let mut mesh2d = rect(lx, ly, nx, ny);
        for xy in mesh2d.points.as_chunks_mut::<2>().0 {
            xy[0] += x0_strip;
            xy[1] += y0_strip;
        }
        let stack = LayeredStack {
            layers,
            z_sheet,
            bottom_pec: true,
            top_pec: true,
            bot_eps_r: 1.0,
            bot_tan_delta: 0.0,
            bot_sigma: 0.0,
            top_eps_r: 1.0,
            top_tan_delta: 0.0,
            top_sigma: 0.0,
            top_eps_tensor: None,
            bot_eps_tensor: None,
            box_bounds: Some(([0.0, box_a], [0.0, box_b])),
        };
        let mut labels = BTreeSet::new();
        labels.insert(1);
        PlanarModel::from_mesh_2d(&mesh2d, &labels, stack, true, &PlanarModelOptions::default()).unwrap()
    }

    fn make_two_island_planar_model(
        x0_a: f64,
        x0_b: f64,
        y0: f64,
        lx_each: f64,
        ly: f64,
        nx_each: usize,
        ny: usize,
        box_a: f64,
        box_b: f64,
        layers: Vec<DielectricLayer>,
        z_sheet: f64,
    ) -> PlanarModel {
        let m_a = rect(lx_each, ly, nx_each, ny);
        let mut points = Vec::new();
        let mut cells = Vec::new();
        let mut cell_labels = Vec::new();
        for xy in m_a.points.as_chunks::<2>().0 {
            points.push(xy[0] + x0_a);
            points.push(xy[1] + y0);
        }
        for c in 0..m_a.n_cells() {
            let cv = m_a.cell(c);
            cells.extend_from_slice(&[cv[0], cv[1], cv[2]]);
            cell_labels.push(1);
        }
        let off = m_a.n_points() as u32;
        for xy in m_a.points.as_chunks::<2>().0 {
            points.push(xy[0] + x0_b);
            points.push(xy[1] + y0);
        }
        for c in 0..m_a.n_cells() {
            let cv = m_a.cell(c);
            cells.extend_from_slice(&[cv[0] + off, cv[1] + off, cv[2] + off]);
            cell_labels.push(2);
        }
        let mesh2d = SimplexMesh::new(2, points, cells, cell_labels, Vec::new(), Vec::new());
        let stack = LayeredStack {
            layers,
            z_sheet,
            bottom_pec: true,
            top_pec: true,
            bot_eps_r: 1.0,
            bot_tan_delta: 0.0,
            bot_sigma: 0.0,
            top_eps_r: 1.0,
            top_tan_delta: 0.0,
            top_sigma: 0.0,
            top_eps_tensor: None,
            bot_eps_tensor: None,
            box_bounds: Some(([0.0, box_a], [0.0, box_b])),
        };
        PlanarModel::from_mesh_2d(&mesh2d, &BTreeSet::from([1, 2]), stack, true, &PlanarModelOptions::default())
            .unwrap()
    }

    fn sapphire_microstrip_layers() -> (Vec<DielectricLayer>, f64) {
        let h_sub = 0.5e-3;
        let h_air = 4.5e-3;
        let layers = vec![
            DielectricLayer {
                name: "sapphire".into(),
                label: Some(1),
                z0: 0.0,
                z1: h_sub,
                eps_r: 9.8,
                mu_r: 1.0,
                tan_delta: 0.0,
                sigma: 0.0,
                eps_tensor: None,
            },
            DielectricLayer {
                name: "vacuum".into(),
                label: Some(2),
                z0: h_sub,
                z1: h_sub + h_air,
                eps_r: 1.0,
                mu_r: 1.0,
                tan_delta: 0.0,
                sigma: 0.0,
                eps_tensor: None,
            },
        ];
        (layers, h_sub)
    }

    fn default_planar_spec(f_min: f64, f_max: f64, n_points: usize) -> PlanarIeSpec {
        PlanarIeSpec {
            f_min,
            f_max,
            n_points,
            freqs_hz: None,
            sweep_mode: "uniform".into(),
            aaa_tol: 1e-3,
            max_hdm_solves: 24,
            solver: "direct".into(),
            grid_nx: 64,
            grid_ny: 64,
            pole_margin_frac: 0.20,
            enable_pole_deflation: true,
            near_radius: 2,
            tol: 1e-8,
            adapt_passes: 1,
        }
    }

    #[test]
    fn unit_1_moment_preservation_and_static_green_agreement() {
        let (layers, z_s) = sapphire_microstrip_layers();
        let (a, b) = (40e-3, 40e-3);
        let pm = make_shifted_rect_planar_model(12e-3, 18e-3, 16e-3, 4e-3, 6, 2, a, b, layers, z_s);
        let mut spec = default_planar_spec(1e9, 5e9, 3);
        spec.enable_pole_deflation = false;
        let prob = Problem::new(Study::PlanarIe(spec), 1);
        let asm = assemble_planar_ie(&pm, &prob).unwrap();

        // 1a. Verify 3x3 W_phi moment preservation (orders 0, 1, 2) to machine precision.
        let moment_errs = asm.debug_phi_moment_check();
        assert!(!moment_errs.is_empty());
        for (idx, err) in moment_errs.iter().enumerate() {
            assert!(err[0] < 1e-13, "tri {idx} moment 0 err={:e}", err[0]);
            assert!(err[1] < 1e-13 * a, "tri {idx} moment x err={:e}", err[1]);
            assert!(err[2] < 1e-13 * b, "tri {idx} moment y err={:e}", err[2]);
            assert!(err[3] < 1e-13 * a * a, "tri {idx} moment x^2 err={:e}", err[3]);
            assert!(err[4] < 1e-13 * a * b, "tri {idx} moment xy err={:e}", err[4]);
            assert!(err[5] < 1e-13 * b * b, "tri {idx} moment y^2 err={:e}", err[5]);
        }

        // 1b. Verify StaticGridGreenTable matches explicit 2D DST operator F^T diag(w) F (< 1e-13).
        let (w_p, w_l_nd, w_l_dn) = asm.static_spectral_weights();
        let (_, _, _, mx, my) = asm.box_params();
        let tab_p = StaticGridGreenTable::new(BoxParity2d::DD, mx, my, w_p);
        let mut max_fft_err = 0.0_f64;
        let test_pairs = [(10usize, 12usize, 28usize, 31usize), (15, 20, 15, 20), (19, 25, 42, 33)];
        for &(ix, iy, jx, jy) in &test_pairs {
            let mut vec = vec![C64::ZERO; mx * my];
            vec[jx * my + jy] = C64::new(1.0, 0.0);
            transform_2d_c64(BoxParity2d::DD, mx, my, true, &mut vec);
            for (v, &w) in vec.iter_mut().zip(w_p) {
                *v = v.scale(w);
            }
            transform_2d_c64(BoxParity2d::DD, mx, my, false, &mut vec);
            let got = tab_p.eval(ix, iy, jx, jy);
            let ref_v = vec[ix * my + iy].re;
            let op_diag = tab_p.eval(ix, iy, ix, iy).max(tab_p.eval(jx, jy, jx, jy)).max(1.0);
            max_fft_err = max_fft_err.max((got - ref_v).abs() / op_diag);
        }
        assert!(max_fft_err < 1e-13, "StaticGridGreenTable vs 2D DST operator err={max_fft_err:e}");

        // 1c. Verify low-frequency spectral g_phi & g_a match static layered Green's function (< 1e-12).
        let (w_dd_low, w_nd_low, w_dn_low) = eval_spectral_bin_weights(&asm, 2.0 * PI * 1.0);
        let mut max_phi_spec_err = 0.0_f64;
        let mut max_l_spec_err = 0.0_f64;
        for (idx, (&wd, &ws)) in w_dd_low.iter().zip(w_p).enumerate() {
            let rel = (wd.re - ws).abs() / ws.abs().max(1e-30);
            max_phi_spec_err = max_phi_spec_err.max(rel);
            assert!(wd.im.abs() <= 1e-15 * ws.abs().max(1.0), "lossless bin {idx} has Im={}", wd.im);
        }
        for (&wd, &ws) in w_nd_low.iter().zip(w_l_nd).chain(w_dn_low.iter().zip(w_l_dn)) {
            let rel = (wd.re - ws).abs() / ws.abs().max(1e-30);
            max_l_spec_err = max_l_spec_err.max(rel);
        }
        assert!(max_phi_spec_err < 1e-12, "g_phi(1 Hz) vs spectral_static_green rel err={max_phi_spec_err:e}");
        assert!(max_l_spec_err < 1e-12, "g_a(1 Hz) vs mu_dual spectral_static_green rel err={max_l_spec_err:e}");

        // 1d. Verify P-FFT `W^T G_grid_stat W + Z_near_P == Z_exact_near_P` to machine precision (< 1e-13).
        let n_t = asm.tris.len();
        let mut max_near_rec_err = 0.0_f64;
        for i in 0..n_t {
            let (cols, vals) = asm.z_exact_near_p.row(i);
            for (&j_u, &v_exact) in cols.iter().zip(vals) {
                let j = j_u as usize;
                let g_grid = eval_grid_pair_bilinear(&tab_p, &asm.tri_stencils_phi[i], &asm.tri_stencils_phi[j]);
                let mut z_near_ij = 0.0_f64;
                let (ncols, nvals) = asm.z_near_p.row(i);
                if let Ok(pos) = ncols.binary_search(&j_u) {
                    z_near_ij = nvals[pos];
                }
                let recon = g_grid + z_near_ij;
                let rel = (recon - v_exact).abs() / v_exact.abs().max(1.0);
                max_near_rec_err = max_near_rec_err.max(rel);
            }
        }
        assert!(
            max_near_rec_err < 1e-13,
            "Precorrected P-FFT W^T G W + Z_near vs exact layered integral rel err={max_near_rec_err:e}"
        );

        // 1e. Also check StaticGridGreenTable in wide vacuum+ground box matches layered StaticGreenTable
        // smoothly at separation rho >> dx when layer thickness h_gnd > dx.
        let big_box = 0.256;
        let h_gnd = 10.0e-3;
        let wide_layers = vec![
            DielectricLayer {
                name: "air_sub".into(),
                label: Some(1),
                z0: 0.0,
                z1: h_gnd,
                eps_r: 1.0,
                mu_r: 1.0,
                tan_delta: 0.0,
                sigma: 0.0,
                eps_tensor: None,
            },
            DielectricLayer {
                name: "air_top".into(),
                label: Some(2),
                z0: h_gnd,
                z1: 0.080,
                eps_r: 1.0,
                mu_r: 1.0,
                tan_delta: 0.0,
                sigma: 0.0,
                eps_tensor: None,
            },
        ];
        let pm_wide =
            make_shifted_rect_planar_model(0.118, 0.124, 0.02, 0.008, 2, 1, big_box, big_box, wide_layers, h_gnd);
        let mut spec_wide = default_planar_spec(1e9, 2e9, 2);
        spec_wide.grid_nx = 256;
        spec_wide.grid_ny = 256;
        spec_wide.enable_pole_deflation = false;
        let asm_wide = assemble_planar_ie(&pm_wide, &Problem::new(Study::PlanarIe(spec_wide), 1)).unwrap();
        let (wp_wide, _, _) = asm_wide.static_spectral_weights();
        let tab_wide = StaticGridGreenTable::new(BoxParity2d::DD, 256, 256, wp_wide);
        // Cell spacing is 1 mm; evaluate at separation rho = 24 mm near box center (outside spectral grid cutoff).
        let g_grid = tab_wide.eval(116, 128, 116 + 24, 128);
        let g_exact = pm_wide.stack.eval_static_green(24e-3, h_gnd, h_gnd);
        let rel_wide = (g_grid - g_exact).abs() / g_exact.abs();
        assert!(rel_wide < 3e-2, "Wide-box static grid Green vs analytical layered image Green rel={rel_wide:e}");
    }

    #[test]
    fn unit_2_low_frequency_aefie_condition_number_stable_down_to_10hz() {
        let (layers, z_s) = sapphire_microstrip_layers();
        let pm = make_shifted_rect_planar_model(12e-3, 18e-3, 16e-3, 4e-3, 8, 2, 40e-3, 40e-3, layers, z_s);
        let mut spec = default_planar_spec(10.0, 1e9, 2);
        spec.enable_pole_deflation = false;
        let asm = assemble_planar_ie(&pm, &Problem::new(Study::PlanarIe(spec), 1)).unwrap();
        let n = asm.n_sys();
        assert!(n > 10);

        for &freq_hz in &[10.0, 1e3, 1e6, 1e9] {
            let z = assemble_planar_ie_dense_matrix_at(&asm, freq_hz).unwrap();
            let dense = Dense::from_fn(n, n, |r, c| z[r * n + c]);
            let (_, s, _) = svd_c64_dense(&dense).unwrap();
            let kappa = s[0] / s[n - 1].max(1e-30);
            assert!(kappa < 1e4, "unloaded A-EFIE condition number blew up at {freq_hz} Hz: kappa_2 = {kappa:.3e}");
        }
    }

    #[test]
    fn unit_3_exact_lossless_passivity_and_port_unitarity() {
        let (layers, z_s) = sapphire_microstrip_layers();
        let pm = make_shifted_rect_planar_model(8e-3, 18e-3, 24e-3, 4e-3, 8, 2, 40e-3, 40e-3, layers, z_s);
        let spec = default_planar_spec(2e9, 8e9, 7);
        let mut prob = Problem::new(Study::PlanarIe(spec), 1);
        prob.lumped_ports.push(crate::LumpedPortBc {
            labels: Vec::new(),
            name: "p1".into(),
            z0: 50.0,
            direction: [0.0, 0.0, 1.0],
            complex_damping: false,
            mode: "single".into(),
        });
        prob.branch_geoms.insert(
            "p1".into(),
            BranchTerminalGeom { start: Some([8.5e-3, 20e-3, z_s]), end: Some([0.0, 20e-3, z_s]), width_m: 4e-3 },
        );
        prob.lumped_ports.push(crate::LumpedPortBc {
            labels: Vec::new(),
            name: "p2".into(),
            z0: 50.0,
            direction: [0.0, 0.0, 1.0],
            complex_damping: false,
            mode: "single".into(),
        });
        prob.branch_geoms.insert(
            "p2".into(),
            BranchTerminalGeom { start: Some([31.5e-3, 20e-3, z_s]), end: Some([40e-3, 20e-3, z_s]), width_m: 4e-3 },
        );

        let asm = assemble_planar_ie(&pm, &prob).unwrap();

        // 3a. Raw EFIE matrix Re(Z) == 0 and Z == Z^T to machine precision.
        let z_efie = assemble_planar_ie_efie_matrix_at(&asm, 6.0e9).unwrap();
        let n_e = asm.n_edges();
        let mut max_re = 0.0_f64;
        let mut max_abs = 0.0_f64;
        let mut max_asym = 0.0_f64;
        for r in 0..n_e {
            for c in 0..n_e {
                let v = z_efie[r * n_e + c];
                let vt = z_efie[c * n_e + r];
                max_re = max_re.max(v.re.abs());
                max_abs = max_abs.max(v.norm());
                max_asym = max_asym.max((v - vt).norm());
            }
        }
        assert!(max_re / max_abs < 1e-13, "lossless Re(Z_efie)/|Z| = {:e}", max_re / max_abs);
        assert!(max_asym / max_abs < 1e-13, "symmetry |Z-Z^T|/|Z| = {:e}", max_asym / max_abs);

        // 3b. Solved port Z matrix is lossless (Re(Z) ~ 0) and S is unitary (S^H S == I) & reciprocal.
        let res = solve_planar_ie(&pm, &prob).unwrap();
        let dp = DrivenPortData::of(&res).expect("DrivenPortData must be attached");
        assert_eq!(dp.freqs_hz.len(), 7);
        for (fi, (s_mat, z_mat)) in dp.s_matrix.iter().zip(&dp.z_matrix).enumerate() {
            let mut z_max = 0.0_f64;
            let mut z_re_max = 0.0_f64;
            for r in 0..2 {
                for c in 0..2 {
                    let zv = C64::new(z_mat[r][c][0], z_mat[r][c][1]);
                    z_max = z_max.max(zv.norm());
                    z_re_max = z_re_max.max(zv.re.abs());
                }
            }
            assert!(
                z_re_max / z_max.max(1e-30) < 1e-12,
                "freq[{fi}] lossless port Re(Z)/|Z| = {:e}",
                z_re_max / z_max.max(1e-30)
            );
            // S^H S - I
            for i in 0..2 {
                for j in 0..2 {
                    let mut sum = C64::ZERO;
                    for k in 0..2 {
                        let ski = C64::new(s_mat[k][i][0], -s_mat[k][i][1]);
                        let skj = C64::new(s_mat[k][j][0], s_mat[k][j][1]);
                        sum += ski * skj;
                    }
                    let target = if i == j { 1.0 } else { 0.0 };
                    let err = (sum - C64::new(target, 0.0)).norm();
                    assert!(err < 1e-12, "freq[{fi}] |S^H S - I|[{i},{j}] = {err:e}");
                }
            }
            let s12 = C64::new(s_mat[0][1][0], s_mat[0][1][1]);
            let s21 = C64::new(s_mat[1][0][0], s_mat[1][0][1]);
            assert!((s12 - s21).norm() < 1e-12, "freq[{fi}] nonreciprocal S12 vs S21");
        }
    }

    #[test]
    fn unit_4_gcrodr_matches_direct_lblt_and_aaa_matches_uniform() {
        let (layers, z_s) = sapphire_microstrip_layers();
        let pm = make_two_island_planar_model(6e-3, 22e-3, 18e-3, 10e-3, 4e-3, 5, 2, 40e-3, 40e-3, layers, z_s);
        let mut base_prob = Problem::new(Study::PlanarIe(default_planar_spec(3e9, 8e9, 11)), 1);
        base_prob.lumped_ports.push(crate::LumpedPortBc {
            labels: Vec::new(),
            name: "p1".into(),
            z0: 50.0,
            direction: [0.0, 0.0, 1.0],
            complex_damping: false,
            mode: "single".into(),
        });
        base_prob.branch_geoms.insert(
            "p1".into(),
            BranchTerminalGeom { start: Some([6.5e-3, 20e-3, z_s]), end: Some([0.0, 20e-3, z_s]), width_m: 4e-3 },
        );
        base_prob.lumped_ports.push(crate::LumpedPortBc {
            labels: Vec::new(),
            name: "p2".into(),
            z0: 50.0,
            direction: [0.0, 0.0, 1.0],
            complex_damping: false,
            mode: "single".into(),
        });
        base_prob.branch_geoms.insert(
            "p2".into(),
            BranchTerminalGeom { start: Some([31.5e-3, 20e-3, z_s]), end: Some([40e-3, 20e-3, z_s]), width_m: 4e-3 },
        );
        // Add a shunt-to-gap inductive element across the 6mm gap between the two islands.
        base_prob.lumped_elements.push(crate::LumpedElementBc {
            labels: Vec::new(),
            name: "gap_ind".into(),
            r_ohm: 0.25,
            l_h: 2.0e-9,
            c_f: 0.0,
            direction: [1.0, 0.0, 0.0],
            topology: crate::LumpedElementTopology::Parallel,
            ..Default::default()
        });
        base_prob.branch_geoms.insert(
            "gap_ind".into(),
            BranchTerminalGeom { start: Some([15.8e-3, 20e-3, z_s]), end: Some([22.2e-3, 20e-3, z_s]), width_m: 4e-3 },
        );

        let mut prob_dir = base_prob.clone();
        if let Study::PlanarIe(ref mut sp) = prob_dir.study {
            sp.solver = "direct".into();
            sp.tol = 1e-10;
        }
        let res_dir = solve_planar_ie(&pm, &prob_dir).unwrap();
        let dp_dir = DrivenPortData::of(&res_dir).unwrap();

        // Check matrix-free operator vs dense matrix to machine precision.
        {
            let asm_chk = assemble_planar_ie(&pm, &prob_dir).unwrap();
            let omega_chk = 2.0 * PI * 3.0e9;
            let a_dense = build_dense_system_matrix(&asm_chk, omega_chk).unwrap();
            let op_chk = PlanarIeOperator::new(&asm_chk, omega_chk).unwrap();
            let n_s = asm_chk.n_sys();
            let mut x_probe = vec![C64::ZERO; n_s];
            for (k, v) in x_probe.iter_mut().enumerate() {
                *v = C64::new(((k as f64) * 0.37).sin(), ((k as f64) * 0.53).cos());
            }
            let mut y_op = vec![C64::ZERO; n_s];
            op_chk.apply(&x_probe, &mut y_op);
            let mut max_ax_diff = 0.0_f64;
            let mut max_ax_norm = 0.0_f64;
            for r in 0..n_s {
                let mut y_d = C64::ZERO;
                for c in 0..n_s {
                    y_d += a_dense[c * n_s + r] * x_probe[c];
                }
                max_ax_norm = max_ax_norm.max(y_d.norm());
                max_ax_diff = max_ax_diff.max((y_d - y_op[r]).norm());
            }
            let op_rel = max_ax_diff / max_ax_norm.max(1e-30);
            assert!(op_rel < 1e-12, "PlanarIeOperator vs dense matrix rel={op_rel:e}");
        }

        let mut prob_kry = base_prob.clone();
        if let Study::PlanarIe(ref mut sp) = prob_kry.study {
            sp.solver = "gcrodr".into();
            sp.tol = 1e-10;
        }
        let res_kry = solve_planar_ie(&pm, &prob_kry).unwrap();
        let dp_kry = DrivenPortData::of(&res_kry).unwrap();

        let mut max_diff = 0.0_f64;
        for (sd, sk) in dp_dir.s_matrix.iter().zip(&dp_kry.s_matrix) {
            for r in 0..2 {
                for c in 0..2 {
                    let a = C64::new(sd[r][c][0], sd[r][c][1]);
                    let b = C64::new(sk[r][c][0], sk[r][c][1]);
                    max_diff = max_diff.max((a - b).norm());
                }
            }
        }
        assert!(max_diff < 1e-7, "GcroDr vs Direct S-parameter max diff = {max_diff:e}");

        // Also check adaptive_aaa matches uniform reference within aaa_tol.
        let mut prob_aaa = base_prob;
        if let Study::PlanarIe(ref mut sp) = prob_aaa.study {
            sp.sweep_mode = "adaptive_aaa".into();
            sp.aaa_tol = 1e-4;
            sp.solver = "direct".into();
        }
        let res_aaa = solve_planar_ie(&pm, &prob_aaa).unwrap();
        let dp_aaa = DrivenPortData::of(&res_aaa).unwrap();
        let mut max_aaa_diff = 0.0_f64;
        for (sd, sa) in dp_dir.s_matrix.iter().zip(&dp_aaa.s_matrix) {
            for r in 0..2 {
                for c in 0..2 {
                    let a = C64::new(sd[r][c][0], sd[r][c][1]);
                    let b = C64::new(sa[r][c][0], sa[r][c][1]);
                    max_aaa_diff = max_aaa_diff.max((a - b).norm());
                }
            }
        }
        assert!(max_aaa_diff < 5e-4, "Adaptive AAA vs Uniform max diff = {max_aaa_diff:e}");
    }

    #[test]
    fn unit_5_box_pole_deflation_smooth_across_tm111_cavity_resonance() {
        // Rectangular vacuum PEC cavity [0, 20mm] x [0, 15mm] x [0, 20mm], sheet at z = 10mm:
        // TM_{111} / TE_{111} cavity pole occurs at k_z = pi/d -> exact f = c0/2 * sqrt((1/20mm)^2 + (1/15mm)^2 + (1/20mm)^2).
        let (a, b, d) = (20e-3, 15e-3, 20e-3);
        let z_s = 10e-3;
        let layers = vec![
            DielectricLayer {
                name: "bot".into(),
                label: Some(1),
                z0: 0.0,
                z1: z_s,
                eps_r: 1.0,
                mu_r: 1.0,
                tan_delta: 0.0,
                sigma: 0.0,
                eps_tensor: None,
            },
            DielectricLayer {
                name: "top".into(),
                label: Some(2),
                z0: z_s,
                z1: d,
                eps_r: 1.0,
                mu_r: 1.0,
                tan_delta: 0.0,
                sigma: 0.0,
                eps_tensor: None,
            },
        ];
        let pm = make_shifted_rect_planar_model(5e-3, 6e-3, 10e-3, 3e-3, 5, 2, a, b, layers, z_s);
        let f_tm111 = 0.5 * C0 * ((1.0 / a).powi(2) + (1.0 / b).powi(2) + (1.0 / d).powi(2)).sqrt();
        assert!((f_tm111 - 14.567e9).abs() < 2e7);

        let mut spec = default_planar_spec(f_tm111 - 0.3e9, f_tm111 + 0.3e9, 7);
        spec.enable_pole_deflation = true;
        spec.pole_margin_frac = 0.25;
        let mut prob = Problem::new(Study::PlanarIe(spec), 1);
        prob.lumped_ports.push(crate::LumpedPortBc {
            labels: Vec::new(),
            name: "p1".into(),
            z0: 50.0,
            direction: [0.0, 0.0, 1.0],
            complex_damping: false,
            mode: "single".into(),
        });
        prob.branch_geoms.insert(
            "p1".into(),
            BranchTerminalGeom { start: Some([5.5e-3, 7.5e-3, z_s]), end: Some([0.0, 7.5e-3, z_s]), width_m: 3e-3 },
        );

        let asm = assemble_planar_ie(&pm, &prob).unwrap();
        assert!(asm.n_pole_dofs() > 0, "expected TM111/TE111 box pole to be deflated inside sweep");

        let res_dir = solve_planar_ie(&pm, &prob).unwrap();
        let dp_dir = DrivenPortData::of(&res_dir).unwrap();
        // Verify point index 3 is right on f_tm111 cavity pole!
        assert!((dp_dir.freqs_hz[3] - f_tm111).abs() < 1e3);
        for (fi, s_mat) in dp_dir.s_matrix.iter().enumerate() {
            let s11 = C64::new(s_mat[0][0][0], s_mat[0][0][1]);
            assert!(s11.is_finite(), "S11 non-finite at fi={fi}");
            assert!((s11.norm() - 1.0).abs() < 1e-12, "lossless |S11| != 1 at pole fi={fi}: {}", s11.norm());
        }
        // Matrix-free GcroDr also converges smoothly directly on top of f_tm110.
        let mut prob_kry = prob;
        if let Study::PlanarIe(ref mut sp) = prob_kry.study {
            sp.solver = "gcrodr".into();
            sp.tol = 1e-9;
        }
        let res_kry = solve_planar_ie(&pm, &prob_kry).unwrap();
        let dp_kry = DrivenPortData::of(&res_kry).unwrap();
        for (sd, sk) in dp_dir.s_matrix.iter().zip(&dp_kry.s_matrix) {
            let diff = C64::new(sd[0][0][0] - sk[0][0][0], sd[0][0][1] - sk[0][0][1]).norm();
            assert!(diff < 1e-7, "GcroDr vs Direct at cavity pole diff = {diff:e}");
        }
    }
}
