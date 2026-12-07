// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Two-pass Lorentz-reciprocal DFT discrete adjoint sensitivity for linear `Study::Fdtd` (`ADR 0152`).
//!
//! Solves Pass 1 (forward leapfrog Yee with staggered complex DFT capture over objective frequencies)
//! and Pass 2 (single adjoint Yee pass driven by exact multi-frequency reciprocal electric and
//! magnetic dipoles synthesized from the frequency-domain Yee reciprocity identity), contracting
//! against fixed-grid constitutive variations `(dL_E/dp, dL_H/dp)` in $O(N_{\text{param}})$ without
//! additional time-stepping runs and preserving `0-ULP` bit-identity across thread counts.

use super::ade_pml::{AdeAndAmpereCoeffs, DispersiveDomainSpec, FdtdBcFace, FdtdBoundaries};
use super::grid::{FdtdDim, Pol2d, YeeFields, YeeGrid, EPS0};
use super::modes_bridge::YeeModeProfile;
use super::sources_monitors::{householder_lstsq, PlanarDftAccumulator, VolumeFieldDft};
use super::stepper::{step_yee_with_adjoint_sources, AdjointEdgeInjection};
use super::subpixel::FdtdGeometryOracle;
use super::{
    assemble_fdtd, rebuild_fdtd_materials_and_coeffs_on_grid, FdtdStudyConfig, PreparedFluxMonitor, PreparedModeMonitor,
};
use crate::problem::{Problem, Study};
use femcore::linalg::csr::{c, C};
use femcore::topology::{displace_mesh, optical_eps_interpolate, OpticalInterpMode};
use nyx_physics::{
    discretise, Ctx, DesignParam, Error, EvaluatedTopologyParam, Mesh, SensitivityObjective, SensitivityReport,
    SensitivityRequest,
};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

const SLAB_CHUNK: usize = 4;

#[inline]
fn active_eh_masks(dim: FdtdDim) -> ([bool; 3], [bool; 3]) {
    match dim {
        FdtdDim::TwoD { polarization: Pol2d::TmEy } => ([false, true, false], [true, false, true]),
        FdtdDim::TwoD { polarization: Pol2d::TeHy } => ([true, false, true], [false, true, false]),
        FdtdDim::TwoD { polarization: Pol2d::Full } | FdtdDim::ThreeD => ([true; 3], [true; 3]),
    }
}

#[inline]
fn yee_e_pos(grid: &YeeGrid, comp: usize, ix: usize, iy: usize, iz: usize) -> [f64; 3] {
    let is_2d = matches!(grid.dim, FdtdDim::TwoD { .. });
    let y_v = if is_2d { 0.0 } else { grid.vy[iy] };
    let y_c = if is_2d { 0.0 } else { grid.cy[iy] };
    match comp {
        0 => [grid.cx[ix], y_v, grid.vz[iz]],
        1 => [grid.vx[ix], y_c, grid.vz[iz]],
        _ => [grid.vx[ix], y_v, grid.cz[iz]],
    }
}

/// Dual-box volume $V_E$ or primal-cell volume $V_H$ ensuring exact transpose symmetry
/// `V_E C_{H->E} == (V_H C_{E->H})^T` across non-uniform grids and PMC walls.
#[inline]
fn yee_dual_e_volume(grid: &YeeGrid, bcs: &FdtdBoundaries, comp: usize, ix: usize, iy: usize, iz: usize) -> f64 {
    let is_2d = matches!(grid.dim, FdtdDim::TwoD { .. });
    let ddx = || {
        let mut w = grid.dd_x[ix];
        if (ix == 0 && matches!(bcs.faces[0], FdtdBcFace::Pmc))
            || (ix == grid.nx && matches!(bcs.faces[1], FdtdBcFace::Pmc))
        {
            w *= 0.5;
        }
        w
    };
    let ddy = || {
        if is_2d {
            return 1.0;
        }
        let mut w = grid.dd_y[iy];
        if (iy == 0 && matches!(bcs.faces[2], FdtdBcFace::Pmc))
            || (iy == grid.ny && matches!(bcs.faces[3], FdtdBcFace::Pmc))
        {
            w *= 0.5;
        }
        w
    };
    let ddz = || {
        let mut w = grid.dd_z[iz];
        if (iz == 0 && matches!(bcs.faces[4], FdtdBcFace::Pmc))
            || (iz == grid.nz && matches!(bcs.faces[5], FdtdBcFace::Pmc))
        {
            w *= 0.5;
        }
        w
    };
    match comp {
        0 => grid.dp_x.get(ix).copied().unwrap_or(0.0) * ddy() * ddz(),
        1 => ddx() * (if is_2d { 1.0 } else { grid.dp_y.get(iy).copied().unwrap_or(0.0) }) * ddz(),
        _ => ddx() * ddy() * grid.dp_z.get(iz).copied().unwrap_or(0.0),
    }
}

#[inline]
fn yee_primal_h_volume(grid: &YeeGrid, bcs: &FdtdBoundaries, comp: usize, ix: usize, iy: usize, iz: usize) -> f64 {
    let is_2d = matches!(grid.dim, FdtdDim::TwoD { .. });
    let ddx = || {
        let mut w = grid.dd_x[ix];
        if (ix == 0 && matches!(bcs.faces[0], FdtdBcFace::Pmc))
            || (ix == grid.nx && matches!(bcs.faces[1], FdtdBcFace::Pmc))
        {
            w *= 0.5;
        }
        w
    };
    let ddy = || {
        if is_2d {
            return 1.0;
        }
        let mut w = grid.dd_y[iy];
        if (iy == 0 && matches!(bcs.faces[2], FdtdBcFace::Pmc))
            || (iy == grid.ny && matches!(bcs.faces[3], FdtdBcFace::Pmc))
        {
            w *= 0.5;
        }
        w
    };
    let ddz = || {
        let mut w = grid.dd_z[iz];
        if (iz == 0 && matches!(bcs.faces[4], FdtdBcFace::Pmc))
            || (iz == grid.nz && matches!(bcs.faces[5], FdtdBcFace::Pmc))
        {
            w *= 0.5;
        }
        w
    };
    let dpy = if is_2d { 1.0 } else { grid.dp_y.get(iy).copied().unwrap_or(0.0) };
    match comp {
        0 => ddx() * dpy * grid.dp_z.get(iz).copied().unwrap_or(0.0),
        1 => grid.dp_x.get(ix).copied().unwrap_or(0.0) * ddy() * grid.dp_z.get(iz).copied().unwrap_or(0.0),
        _ => grid.dp_x.get(ix).copied().unwrap_or(0.0) * dpy * ddz(),
    }
}

/// Complex frequency-domain 1D discrete CPML stretch factors `s(omega) = (1/kappa + c / (1 - b * z^-1))^-1`
/// along `x, y, z` for one frequency `omega_k`, making `V_E_tilde C_H^cpml == (V_H_tilde C_E^cpml)^T` exact
/// inside CPML absorbers and corners (`ADR 0152`).
struct CpmlFreqStretch {
    se_x: Vec<C>,
    sh_x: Vec<C>,
    se_y: Vec<C>,
    sh_y: Vec<C>,
    se_z: Vec<C>,
    sh_z: Vec<C>,
}

impl CpmlFreqStretch {
    fn build(grid: &YeeGrid, cpml: &super::ade_pml::CpmlState, freq_hz: f64, dt: f64) -> Self {
        let is_2d = matches!(grid.dim, FdtdDim::TwoD { .. });
        let omega = 2.0 * PI * freq_hz;
        let (sn, cs) = (omega * dt).sin_cos();
        let z_inv = c(cs, -sn);

        let build_axis = |ax: &super::ade_pml::CpmlAxis1d| -> (Vec<C>, Vec<C>) {
            let se = (0..ax.active_e.len())
                .map(|i| {
                    if ax.active_e[i] {
                        let denom = c(ax.inv_kappa_e[i], 0.0) + c(ax.c_e[i], 0.0) / (c(1.0, 0.0) - z_inv * ax.b_e[i]);
                        c(1.0, 0.0) / denom
                    } else {
                        c(1.0, 0.0)
                    }
                })
                .collect();
            let sh = (0..ax.active_h.len())
                .map(|i| {
                    if ax.active_h[i] {
                        let denom = c(ax.inv_kappa_h[i], 0.0) + c(ax.c_h[i], 0.0) / (c(1.0, 0.0) - z_inv * ax.b_h[i]);
                        c(1.0, 0.0) / denom
                    } else {
                        c(1.0, 0.0)
                    }
                })
                .collect();
            (se, sh)
        };

        let (se_x, sh_x) = build_axis(&cpml.x);
        let (se_y, sh_y) = if is_2d {
            (vec![c(1.0, 0.0); grid.ny + 1], vec![c(1.0, 0.0); grid.ny.max(1)])
        } else {
            build_axis(&cpml.y)
        };
        let (se_z, sh_z) = build_axis(&cpml.z);
        Self { se_x, sh_x, se_y, sh_y, se_z, sh_z }
    }

    #[inline]
    fn ve_tilde(&self, grid: &YeeGrid, bcs: &FdtdBoundaries, comp: usize, ix: usize, iy: usize, iz: usize) -> C {
        let s = match comp {
            0 => self.sh_x[ix] * self.se_y[iy] * self.se_z[iz],
            1 => self.se_x[ix] * self.sh_y[iy] * self.se_z[iz],
            _ => self.se_x[ix] * self.se_y[iy] * self.sh_z[iz],
        };
        s * yee_dual_e_volume(grid, bcs, comp, ix, iy, iz)
    }

    #[inline]
    fn vh_tilde(&self, grid: &YeeGrid, bcs: &FdtdBoundaries, comp: usize, ix: usize, iy: usize, iz: usize) -> C {
        let s = match comp {
            0 => self.se_x[ix] * self.sh_y[iy] * self.sh_z[iz],
            1 => self.sh_x[ix] * self.se_y[iy] * self.sh_z[iz],
            _ => self.sh_x[ix] * self.sh_y[iy] * self.se_z[iz],
        };
        s * yee_primal_h_volume(grid, bcs, comp, ix, iy, iz)
    }
}

#[inline]
fn for_each_e_edge(grid: &YeeGrid, comp: usize, mut f: impl FnMut(usize, usize, usize, usize)) {
    let is_2d = matches!(grid.dim, FdtdDim::TwoD { .. });
    let iy_hi = if is_2d { 0 } else { grid.ny };
    match comp {
        0 => {
            for ix in 0..grid.nx {
                for iy in 0..=iy_hi {
                    for iz in 0..=grid.nz {
                        f(ix, iy, iz, grid.idx(ix, iy, iz));
                    }
                }
            }
        }
        1 => {
            let iy_len = if is_2d { 1 } else { grid.ny };
            for ix in 0..=grid.nx {
                for iy in 0..iy_len {
                    for iz in 0..=grid.nz {
                        f(ix, iy, iz, grid.idx(ix, iy, iz));
                    }
                }
            }
        }
        _ => {
            for ix in 0..=grid.nx {
                for iy in 0..=iy_hi {
                    for iz in 0..grid.nz {
                        f(ix, iy, iz, grid.idx(ix, iy, iz));
                    }
                }
            }
        }
    }
}

#[inline]
fn for_each_h_face(grid: &YeeGrid, comp: usize, mut f: impl FnMut(usize, usize, usize, usize)) {
    let is_2d = matches!(grid.dim, FdtdDim::TwoD { .. });
    let iy_hi = if is_2d { 0 } else { grid.ny };
    match comp {
        0 => {
            let iy_len = if is_2d { 1 } else { grid.ny };
            for ix in 0..=grid.nx {
                for iy in 0..iy_len {
                    for iz in 0..grid.nz {
                        f(ix, iy, iz, grid.idx(ix, iy, iz));
                    }
                }
            }
        }
        1 => {
            for ix in 0..grid.nx {
                for iy in 0..=iy_hi {
                    for iz in 0..grid.nz {
                        f(ix, iy, iz, grid.idx(ix, iy, iz));
                    }
                }
            }
        }
        _ => {
            let iy_len = if is_2d { 1 } else { grid.ny };
            for ix in 0..grid.nx {
                for iy in 0..iy_len {
                    for iz in 0..=grid.nz {
                        f(ix, iy, iz, grid.idx(ix, iy, iz));
                    }
                }
            }
        }
    }
}

/// Full staggered Yee grid complex DFT accumulator over target frequencies `[E_0..2, H_0..2]`.
///
/// Only allocates slabs for components active in `grid.dim`.
struct StaggeredDft {
    freqs_hz: Vec<f64>,
    slab_len: usize,
    active_e: [bool; 3],
    active_h: [bool; 3],
    e_slabs: Vec<[Vec<C>; 3]>,
    h_slabs: Vec<[Vec<C>; 3]>,
}

impl StaggeredDft {
    fn new(grid: &YeeGrid, freqs_hz: Vec<f64>, capture_h: bool) -> Self {
        let slab_len = grid.slab_len();
        let (active_e, active_h) = active_eh_masks(grid.dim);
        let nf = freqs_hz.len();
        let alloc_comp = |on: bool| if on { vec![c(0.0, 0.0); slab_len] } else { Vec::new() };
        let e_slabs =
            (0..nf).map(|_| [alloc_comp(active_e[0]), alloc_comp(active_e[1]), alloc_comp(active_e[2])]).collect();
        let h_slabs = (0..nf)
            .map(|_| {
                [
                    alloc_comp(capture_h && active_h[0]),
                    alloc_comp(capture_h && active_h[1]),
                    alloc_comp(capture_h && active_h[2]),
                ]
            })
            .collect();
        Self { freqs_hz, slab_len, active_e, active_h, e_slabs, h_slabs }
    }

    fn accumulate(&mut self, grid: &YeeGrid, fields: &YeeFields, t_e: f64, t_h: f64, dt: f64) {
        let nx_lim = grid.nx + 1;
        let run_par = femcore::par::threads() > 1 && self.slab_len >= 16_384 && grid.nx >= 8;
        let chunk_sz = SLAB_CHUNK * grid.stride_x;
        let _ = nx_lim;
        let es = [fields.ex.as_slice(), fields.ey.as_slice(), fields.ez.as_slice()];
        let hs = [fields.hx.as_slice(), fields.hy.as_slice(), fields.hz.as_slice()];

        for (fi, &freq) in self.freqs_hz.iter().enumerate() {
            let w = 2.0 * PI * freq;
            let (sne, cse) = (w * t_e).sin_cos();
            let (snh, csh) = (w * t_h).sin_cos();
            let we = c(cse, -sne) * dt;
            let wh = c(csh, -snh) * dt;

            for comp in 0..3 {
                if self.active_e[comp] {
                    let f_slice = es[comp];
                    let dst = &mut self.e_slabs[fi][comp];
                    femcore::par::for_chunks_mut(dst, chunk_sz, run_par, |ci, chunk| {
                        let base = ci * chunk_sz;
                        for (loc, slot) in chunk.iter_mut().enumerate() {
                            let val = f_slice[base + loc];
                            if val != 0.0 {
                                *slot += we * val;
                            }
                        }
                    });
                }
                if !self.h_slabs[fi][comp].is_empty() && self.active_h[comp] {
                    let f_slice = hs[comp];
                    let dst = &mut self.h_slabs[fi][comp];
                    femcore::par::for_chunks_mut(dst, chunk_sz, run_par, |ci, chunk| {
                        let base = ci * chunk_sz;
                        for (loc, slot) in chunk.iter_mut().enumerate() {
                            let val = f_slice[base + loc];
                            if val != 0.0 {
                                *slot += wh * val;
                            }
                        }
                    });
                }
            }
        }
    }
}

/// Smooth causal Gaussian-modulated multi-frequency basis for synthesizing arbitrary
/// complex frequency-domain adjoint dipole amplitudes `J_adj(w_k)` & `M_adj(w_k)` in a single pass.
struct AdjointBasis {
    n_freqs: usize,
    freqs_hz: Vec<f64>,
    t0: f64,
    inv_two_sigma2: f64,
    pedestal: f64,
    inv_one_minus_ped: f64,
    t_src_end: f64,
    dc_corr_e: Vec<f64>,
    dc_corr_h: Vec<f64>,
    b_e_inv: Vec<Vec<f64>>,
    b_h_inv: Vec<Vec<f64>>,
}

impl AdjointBasis {
    fn build(freqs_hz: &[f64], dt: f64, n_steps: usize, pulse_end_s: f64) -> Result<Self, String> {
        let nf = freqs_hz.len();
        let m_dim = 2 * nf;
        let t_sim = (n_steps as f64) * dt;
        let f_min = freqs_hz.iter().copied().fold(f64::INFINITY, f64::min).max(1.0);
        let t_src = pulse_end_s.max(12.0 / f_min).min(0.35 * t_sim).max(8.0 * dt);
        let t0 = 0.5 * t_src;
        let sigma_t = t0 / 4.5;
        let inv_two_sigma2 = 0.5 / (sigma_t * sigma_t);
        let pedestal = (-0.5 * 4.5_f64 * 4.5_f64).exp();
        let inv_one_minus_ped = 1.0 / (1.0 - pedestal).max(1e-12);

        let env_and_raw = |t: f64, out: &mut [f64]| -> f64 {
            if t <= 0.0 || t >= t_src {
                out.fill(0.0);
                return 0.0;
            }
            let u = t - t0;
            let env = (((-u * u * inv_two_sigma2).exp() - pedestal) * inv_one_minus_ped).max(0.0);
            for (k, &f) in freqs_hz.iter().enumerate() {
                let (sn, cs) = (2.0 * PI * f * u).sin_cos();
                out[2 * k] = env * cs;
                out[2 * k + 1] = env * sn;
            }
            env
        };

        let step_hi = ((t_src / dt).ceil() as usize + 1).min(n_steps);
        let mut b_tmp = vec![0.0; m_dim];

        // Pass A: compute discrete zero-DC corrections so `sum_n b_e(t_{n+1/2}) == 0` and `sum_n b_h(t_n) == 0`
        // to machine precision, preventing non-decaying static charge/flux modes in finite-window DFTs.
        let mut sum_env_e = 0.0_f64;
        let mut sum_env_h = 0.0_f64;
        let mut sum_b_e = vec![0.0_f64; m_dim];
        let mut sum_b_h = vec![0.0_f64; m_dim];
        for step in 0..step_hi {
            let t_half = (step as f64 + 0.5) * dt;
            sum_env_e += env_and_raw(t_half, &mut b_tmp);
            for col in 0..m_dim {
                sum_b_e[col] += b_tmp[col];
            }

            let t_n = (step as f64) * dt;
            sum_env_h += env_and_raw(t_n, &mut b_tmp);
            for col in 0..m_dim {
                sum_b_h[col] += b_tmp[col];
            }
        }
        let dc_corr_e: Vec<f64> = sum_b_e.iter().map(|&sb| sb / sum_env_e.max(1e-30)).collect();
        let dc_corr_h: Vec<f64> = sum_b_h.iter().map(|&sb| sb / sum_env_h.max(1e-30)).collect();

        // Pass B: assemble spectral synthesis matrices using the exact zero-DC waveforms
        let mut mat_e = vec![0.0; m_dim * m_dim];
        let mut mat_h = vec![0.0; m_dim * m_dim];
        let inv_t_src = 1.0 / t_src.max(1e-30);
        for step in 0..step_hi {
            let t_half = (step as f64 + 0.5) * dt;
            let env_e = env_and_raw(t_half, &mut b_tmp);
            for (k, &fk) in freqs_hz.iter().enumerate() {
                let (sne, cse) = (2.0 * PI * fk * t_half).sin_cos();
                for col in 0..m_dim {
                    let v = (b_tmp[col] - dc_corr_e[col] * env_e) * (dt * inv_t_src);
                    mat_e[(2 * k) * m_dim + col] += cse * v;
                    mat_e[(2 * k + 1) * m_dim + col] += -sne * v;
                }
            }

            let t_n = (step as f64) * dt;
            let env_h = env_and_raw(t_n, &mut b_tmp);
            for (k, &fk) in freqs_hz.iter().enumerate() {
                let (snh, csh) = (2.0 * PI * fk * t_n).sin_cos();
                for col in 0..m_dim {
                    let v = (b_tmp[col] - dc_corr_h[col] * env_h) * (dt * inv_t_src);
                    mat_h[(2 * k) * m_dim + col] += csh * v;
                    mat_h[(2 * k + 1) * m_dim + col] += -snh * v;
                }
            }
        }

        let invert_small = |mat: &[f64], label: &str| -> Result<Vec<Vec<f64>>, String> {
            let mut inv_cols = Vec::with_capacity(m_dim);
            for col_idx in 0..m_dim {
                let mut rhs = vec![0.0; m_dim];
                rhs[col_idx] = 1.0;
                let mut sol = householder_lstsq(mat, &rhs, m_dim, m_dim);
                let mut max_err = 0.0_f64;
                for r in 0..m_dim {
                    let mut ax = 0.0;
                    for c_i in 0..m_dim {
                        ax += mat[r * m_dim + c_i] * sol[c_i];
                    }
                    max_err = max_err.max((ax - rhs[r]).abs());
                }
                if !max_err.is_finite() || max_err > 1e-6 {
                    return Err(format!(
                        "FDTD multi-frequency adjoint {label} synthesis ill-conditioned for {nf} frequencies (residual {max_err:.2e}); pass freq_index for closely spaced bins"
                    ));
                }
                for s in &mut sol {
                    *s *= inv_t_src;
                }
                inv_cols.push(sol);
            }
            Ok(inv_cols)
        };

        let b_e_inv = invert_small(&mat_e, "electric")?;
        let b_h_inv = invert_small(&mat_h, "magnetic")?;
        Ok(Self {
            n_freqs: nf,
            freqs_hz: freqs_hz.to_vec(),
            t0,
            inv_two_sigma2,
            pedestal,
            inv_one_minus_ped,
            t_src_end: t_src,
            dc_corr_e,
            dc_corr_h,
            b_e_inv,
            b_h_inv,
        })
    }

    #[inline]
    fn eval_with_dc(&self, t: f64, dc_corr: &[f64], out: &mut [f64]) {
        if t <= 0.0 || t >= self.t_src_end {
            out.fill(0.0);
            return;
        }
        let u = t - self.t0;
        let env = (((-u * u * self.inv_two_sigma2).exp() - self.pedestal) * self.inv_one_minus_ped).max(0.0);
        for (k, &f) in self.freqs_hz.iter().enumerate() {
            let (sn, cs) = (2.0 * PI * f * u).sin_cos();
            out[2 * k] = env * (cs - dc_corr[2 * k]);
            out[2 * k + 1] = env * (sn - dc_corr[2 * k + 1]);
        }
    }

    #[inline]
    fn eval_e(&self, t: f64, out: &mut [f64]) {
        self.eval_with_dc(t, &self.dc_corr_e, out);
    }

    #[inline]
    fn eval_h(&self, t: f64, out: &mut [f64]) {
        self.eval_with_dc(t, &self.dc_corr_h, out);
    }

    #[inline]
    fn weights_from_spectra(&self, inv_cols: &[Vec<f64>], spectra: &[C]) -> Vec<f64> {
        let m_dim = 2 * self.n_freqs;
        let mut w = vec![0.0; m_dim];
        for (k, &z) in spectra.iter().enumerate() {
            let (c_r, c_i) = (&inv_cols[2 * k], &inv_cols[2 * k + 1]);
            for j in 0..m_dim {
                w[j] += c_r[j] * z.re + c_i[j] * z.im;
            }
        }
        w
    }
}

/// Computes `L_E(omega) = (z^{1/2} - ca * z^{-1/2}) / cb` at one Yee edge.
#[inline]
fn eval_le(ca: f64, cb: f64, omega: f64, dt: f64) -> C {
    if cb <= 1e-30 {
        return c(0.0, 0.0);
    }
    let (sn, cs) = (0.5 * omega * dt).sin_cos();
    let zh = c(cs, sn);
    let zmh = c(cs, -sn);
    (zh - zmh * ca) / cb
}

/// Computes `L_H(omega) = (z^{1/2} - da * z^{-1/2}) / db` at one Yee face.
#[inline]
fn eval_lh(da: f64, db: f64, omega: f64, dt: f64) -> C {
    if db <= 1e-30 {
        return c(0.0, 0.0);
    }
    let (sn, cs) = (0.5 * omega * dt).sin_cos();
    let zh = c(cs, sn);
    let zmh = c(cs, -sn);
    (zh - zmh * da) / db
}

fn eval_source_spectrum(
    asm: &super::FdtdAssembly,
    inc_trace: Option<&[f64]>,
    freqs: &[f64],
    n_steps_run: usize,
) -> Vec<C> {
    if let Some(tr) = inc_trace {
        super::sources_monitors::spectrum_from_e_trace(tr, freqs, asm.dt)
    } else {
        asm.primary_waveform.spectrum(freqs, asm.dt, n_steps_run)
    }
}

#[inline]
fn accumulate_stencil_gradient(
    stencil: &super::sources_monitors::StaggeredStencil8,
    weight: C,
    dst: &mut [Vec<C>],
    fi: usize,
) {
    if dst.is_empty() || weight == c(0.0, 0.0) {
        return;
    }
    for r in 0..8 {
        let wr = stencil.w[r];
        if wr != 0.0 {
            dst[fi][stencil.idx[r]] += weight * wr;
        }
    }
}

/// Computes exact two-pass Lorentz-reciprocal DFT discrete adjoint sensitivities for linear `Study::Fdtd` (`ADR 0152`).
pub fn compute_fdtd_sensitivity(
    mesh: &Mesh,
    ctx: &mut Ctx,
    base_problem: &Problem,
    req: &SensitivityRequest,
) -> Result<SensitivityReport, Error> {
    let Study::Fdtd(ref base_cfg) = base_problem.study else {
        return Err(Error::invalid("compute_fdtd_sensitivity requires Study::Fdtd"));
    };
    if base_cfg.nonlinear {
        return Err(Error::Unsupported("fdtd adjoint sensitivity currently supports linear FDTD studies only".into()));
    }
    if !mesh.is_pure_simplex() {
        return Err(Error::unsupported(
            "FDTD adjoint sensitivity requires a pure-simplex mesh without Quad, Prism, or Hex cells",
        ));
    }

    // Clone base problem and force fixed step count (`shutoff = 0.0`) on CPU for exact reciprocal discrete match
    let mut fwd_problem = base_problem.clone();
    let mut fixed_cfg: FdtdStudyConfig = (**base_cfg).clone();
    fixed_cfg.shutoff_energy_ratio = 0.0;
    fixed_cfg.backend = crate::problem::TdBackend::Cpu;
    fwd_problem.study = Study::Fdtd(Box::new(fixed_cfg));

    let mut asm = assemble_fdtd(mesh, &fwd_problem).map_err(Error::from_kernel)?;
    if asm.is_complex_bloch {
        return Err(Error::Unsupported(
            "fdtd adjoint sensitivity does not support non-zero Bloch wavevector complex-twin FDTD".into(),
        ));
    }
    if asm.mats.has_offdiag() {
        return Err(Error::Unsupported(
            "fdtd adjoint sensitivity supports diagonal subpixel/anisotropic media without off-diagonal W_ab coupling"
                .into(),
        ));
    }

    let d_simplex = discretise(mesh)?;
    let topo_states = crate::sensitivity::build_topology_states(&d_simplex, ctx, req)?;
    let grid = &asm.grid;
    let bcs = &asm.config.boundaries;
    let slab_len = grid.slab_len();
    let (active_e, active_h) = active_eh_masks(grid.dim);
    let is_2d = matches!(grid.dim, FdtdDim::TwoD { .. });

    // Apply any TopologyDensity cellwise overrides onto `asm.mats` and `asm.coeffs` deterministically.
    // Record `(comp, slab_idx, design_slot)` for every active electric edge inside `design_cells`.
    let oracle_for_topo = FdtdGeometryOracle::from_simplex(
        &d_simplex,
        BTreeSet::new(),
        &BTreeSet::new(),
        false,
        bcs.periodic_axes(),
        grid.bounds(),
    );
    let mut topo_edge_maps: BTreeMap<usize, Vec<(usize, usize, usize, usize, usize, usize)>> = BTreeMap::new();
    let omega_ref = 2.0 * PI * asm.config.reference_freq_hz().max(1.0);
    for (idx, param) in req.params.iter().enumerate() {
        if let DesignParam::TopologyDensity {
            simp_penalty,
            ramp_q,
            val_min,
            val_max,
            val_min_im,
            val_max_im,
            plasmon_damping,
            ..
        } = param
        {
            let st = &topo_states[&idx];
            let mut cell_to_slot = BTreeMap::new();
            for (slot, &c_idx) in st.filter.design_cells().iter().enumerate() {
                cell_to_slot.insert(c_idx, slot);
            }
            let mut edges = Vec::new();
            let pec_slabs =
                [asm.mats.pec_len_x.as_slice(), asm.mats.pec_len_y.as_slice(), asm.mats.pec_len_z.as_slice()];
            let inv_slabs = [
                asm.mats.inv_eps_x.as_mut_slice(),
                asm.mats.inv_eps_y.as_mut_slice(),
                asm.mats.inv_eps_z.as_mut_slice(),
            ];
            let sig_slabs =
                [asm.mats.sigma_ex.as_mut_slice(), asm.mats.sigma_ey.as_mut_slice(), asm.mats.sigma_ez.as_mut_slice()];
            let ca_slabs = [&mut asm.coeffs.ca_x, &mut asm.coeffs.ca_y, &mut asm.coeffs.ca_z];
            let cb_slabs = [&mut asm.coeffs.cb_x, &mut asm.coeffs.cb_y, &mut asm.coeffs.cb_z];
            let in_cpml = |ax: &super::ade_pml::CpmlAxis1d, i: usize| ax.active_e[i] || ax.absorber_sigma_e[i] > 0.0;
            let in_cpml_c =
                |ax: &super::ade_pml::CpmlAxis1d, i: usize| ax.active_h[i] || ax.absorber_sigma_m_over_mu0[i] > 0.0;
            for comp in 0..3 {
                if !active_e[comp] {
                    continue;
                }
                for_each_e_edge(grid, comp, |ix, iy, iz, g| {
                    let cpml_hit = match comp {
                        0 => {
                            in_cpml_c(&asm.cpml.x, ix)
                                || (!is_2d && in_cpml(&asm.cpml.y, iy))
                                || in_cpml(&asm.cpml.z, iz)
                        }
                        1 => {
                            in_cpml(&asm.cpml.x, ix)
                                || (!is_2d && in_cpml_c(&asm.cpml.y, iy))
                                || in_cpml(&asm.cpml.z, iz)
                        }
                        _ => {
                            in_cpml(&asm.cpml.x, ix)
                                || (!is_2d && in_cpml(&asm.cpml.y, iy))
                                || in_cpml_c(&asm.cpml.z, iz)
                        }
                    };
                    if cpml_hit || pec_slabs[comp][g] <= 0.0 {
                        return;
                    }
                    let p = yee_e_pos(grid, comp, ix, iy, iz);
                    if let Some((ci, _)) = oracle_for_topo.locate_cell(p) {
                        if let Some(&slot) = cell_to_slot.get(&ci) {
                            let mode = match ramp_q {
                                Some(q) => OpticalInterpMode::DielectricRamp { q: *q },
                                None => {
                                    OpticalInterpMode::Auto { penalty: *simp_penalty, damping_floor: *plasmon_damping }
                                }
                            };
                            let (ec, _) = optical_eps_interpolate(
                                st.rho_bar[slot],
                                c(*val_min, *val_min_im),
                                c(*val_max, *val_max_im),
                                mode,
                            );
                            let eps_re = ec.re.max(1.0);
                            let sig = omega_ref * EPS0 * (-ec.im).max(0.0);
                            inv_slabs[comp][g] = 1.0 / eps_re;
                            sig_slabs[comp][g] = sig;
                            let eps_abs = EPS0 * eps_re;
                            let half = 0.5 * sig * asm.dt;
                            ca_slabs[comp][g] = (eps_abs - half) / (eps_abs + half);
                            cb_slabs[comp][g] = asm.dt / (eps_abs + half);
                            edges.push((comp, ix, iy, iz, g, slot));
                        }
                    }
                });
            }
            topo_edge_maps.insert(idx, edges);
        }
    }

    // Determine target frequency list and indices from `req.objective`
    let (all_freqs, sel_indices, use_mode_mon, use_flux_mon, use_field_pow_dom): (
        Vec<f64>,
        Vec<usize>,
        Option<usize>,
        Option<usize>,
        Option<String>,
    ) = match &req.objective {
        SensitivityObjective::Transmission { out_port, freq_index, .. } => {
            if !asm.mode_monitors.is_empty() {
                let mm = asm.mode_monitors.get(*out_port).ok_or_else(|| {
                    Error::invalid(format!(
                        "FDTD transmission out_port {out_port} out of range (have {} mode monitor(s))",
                        asm.mode_monitors.len()
                    ))
                })?;
                let idxs = match freq_index {
                    Some(fi) if *fi < mm.freqs_hz.len() => vec![*fi],
                    Some(fi) => {
                        return Err(Error::invalid(format!(
                            "freq_index {fi} out of range ({} frequencies)",
                            mm.freqs_hz.len()
                        )))
                    }
                    None => (0..mm.freqs_hz.len()).collect(),
                };
                (mm.freqs_hz.clone(), idxs, Some(*out_port), None, None)
            } else if !asm.flux_monitors.is_empty() {
                let fm = asm.flux_monitors.get(*out_port).ok_or_else(|| {
                    Error::invalid(format!(
                        "FDTD transmission out_port {out_port} out of range (have {} flux monitor(s))",
                        asm.flux_monitors.len()
                    ))
                })?;
                let freqs = &asm.planar_dfts[fm.dft_index].freqs_hz;
                let idxs = match freq_index {
                    Some(fi) if *fi < freqs.len() => vec![*fi],
                    Some(fi) => {
                        return Err(Error::invalid(format!(
                            "freq_index {fi} out of range ({} frequencies)",
                            freqs.len()
                        )))
                    }
                    None => (0..freqs.len()).collect(),
                };
                (freqs.clone(), idxs, None, Some(*out_port), None)
            } else {
                return Err(Error::invalid(
                    "FDTD Transmission sensitivity requires at least one ModeMonitor or FluxMonitor",
                ));
            }
        }
        SensitivityObjective::FieldPower { domain, freq_index, .. } => {
            let freqs = asm
                .vol_dfts
                .first()
                .map(|v| v.freqs_hz.clone())
                .filter(|v| !v.is_empty())
                .unwrap_or_else(|| vec![asm.config.reference_freq_hz()]);
            let idxs = match freq_index {
                Some(fi) if *fi < freqs.len() => vec![*fi],
                Some(fi) => {
                    return Err(Error::invalid(format!("freq_index {fi} out of range ({} frequencies)", freqs.len())))
                }
                None => (0..freqs.len()).collect(),
            };
            (freqs, idxs, None, None, Some(domain.clone()))
        }
        other => {
            return Err(Error::Unsupported(format!(
                "ems FDTD sensitivity supports Transmission and FieldPower objectives, got '{other:?}'"
            )))
        }
    };

    let obj_freqs: Vec<f64> = sel_indices.iter().map(|&i| all_freqs[i]).collect();
    let nf = obj_freqs.len();
    if nf == 0 {
        return Err(Error::invalid("FDTD sensitivity objective resolved to zero frequencies"));
    }

    // ------------------------------------------------------------------ Pass 1: Forward run + staggered DFT
    let mut fields_fwd = YeeFields::new(grid);
    let mut cpml_fwd = asm.cpml.clone();
    let mut coeffs_fwd = asm.coeffs.clone();
    let mut sources_fwd = asm.sources.clone();
    let mut planar_fwd = asm.planar_dfts.clone();
    let mut vol_fwd: Vec<VolumeFieldDft> = Vec::new();
    let need_mu_grad =
        req.params.iter().any(|p| matches!(p, DesignParam::MaterialScalar { property, .. } if property == "mu_r"));
    let mut fwd_dft = StaggeredDft::new(grid, obj_freqs.clone(), need_mu_grad);

    for step in 0..asm.n_steps {
        if step % 64 == 0 {
            ctx.check()?;
        }
        super::stepper::step_yee_once(
            step,
            asm.dt,
            grid,
            bcs,
            &asm.mats,
            &mut coeffs_fwd,
            &mut cpml_fwd,
            None,
            None,
            &mut fields_fwd,
            None,
            &mut sources_fwd,
            &mut planar_fwd,
            &mut vol_fwd,
        );
        let t_np1 = ((step + 1) as f64) * asm.dt;
        let t_half = (step as f64 + 0.5) * asm.dt;
        fwd_dft.accumulate(grid, &fields_fwd, t_np1, t_half, asm.dt);
    }

    let primary_inc_trace = sources_fwd.first().and_then(|s| match s {
        super::sources_monitors::CompiledSource::PlaneSheet { aux, .. }
        | super::sources_monitors::CompiledSource::TfsfBox { aux, .. }
            if !aux.inc_e_trace.is_empty() =>
        {
            Some(aux.inc_e_trace.clone())
        }
        _ => None,
    });
    let f_carrier = asm.primary_waveform.center_freq_hz();
    let s_carrier = eval_source_spectrum(&asm, primary_inc_trace.as_deref(), &[f_carrier], asm.n_steps)[0].norm();
    let obj_src_spec = eval_source_spectrum(&asm, primary_inc_trace.as_deref(), &obj_freqs, asm.n_steps);
    let peak_s = obj_src_spec.iter().map(|z| z.norm()).fold(s_carrier, f64::max);
    let floor_s = 1e-4 * peak_s;

    // ------------------------------------------------------------------ Objective evaluation & adjoint source assembly
    let mut g_e: [Vec<Vec<C>>; 3] =
        std::array::from_fn(|comp| if active_e[comp] { vec![vec![c(0.0, 0.0); slab_len]; nf] } else { Vec::new() });
    let mut g_h: [Vec<Vec<C>>; 3] =
        std::array::from_fn(|comp| if active_h[comp] { vec![vec![c(0.0, 0.0); slab_len]; nf] } else { Vec::new() });
    let mut aux_scalars = BTreeMap::new();
    let nf_f = nf as f64;

    let objective = if let Some(dom_name) = use_field_pow_dom {
        let doms: BTreeSet<i32> = ctx.resolver.domains(&dom_name)?.into_iter().collect();
        let dom_slabs = [&asm.mats.dom_ex, &asm.mats.dom_ey, &asm.mats.dom_ez];
        let pec_slabs = [asm.mats.pec_len_x.as_slice(), asm.mats.pec_len_y.as_slice(), asm.mats.pec_len_z.as_slice()];
        let in_cpml = |ax: &super::ade_pml::CpmlAxis1d, i: usize| ax.active_e[i] || ax.absorber_sigma_e[i] > 0.0;
        let in_cpml_c =
            |ax: &super::ade_pml::CpmlAxis1d, i: usize| ax.active_h[i] || ax.absorber_sigma_m_over_mu0[i] > 0.0;

        let mut target_edges: Vec<(usize, usize, f64)> = Vec::new();
        for comp in 0..3 {
            if !active_e[comp] {
                continue;
            }
            for_each_e_edge(grid, comp, |ix, iy, iz, g| {
                let cpml_hit = match comp {
                    0 => in_cpml_c(&asm.cpml.x, ix) || (!is_2d && in_cpml(&asm.cpml.y, iy)) || in_cpml(&asm.cpml.z, iz),
                    1 => in_cpml(&asm.cpml.x, ix) || (!is_2d && in_cpml_c(&asm.cpml.y, iy)) || in_cpml(&asm.cpml.z, iz),
                    _ => in_cpml(&asm.cpml.x, ix) || (!is_2d && in_cpml(&asm.cpml.y, iy)) || in_cpml_c(&asm.cpml.z, iz),
                };
                if !cpml_hit && pec_slabs[comp][g] > 0.0 && doms.contains(&dom_slabs[comp][g]) {
                    let ve = yee_dual_e_volume(grid, bcs, comp, ix, iy, iz);
                    if ve > 0.0 {
                        target_edges.push((comp, g, ve));
                    }
                }
            });
        }
        let mut total_pow = 0.0;
        for (k, &s_hat) in obj_src_spec.iter().enumerate() {
            let s2 = if s_hat.norm() >= floor_s && s_hat.norm() > 1e-30 {
                s_hat.norm_sqr()
            } else if peak_s > 1e-30 {
                peak_s * peak_s
            } else {
                1.0
            };
            let w_scale = 1.0 / (nf_f * s2);
            for &(comp, g, ve) in &target_edges {
                let e_val = fwd_dft.e_slabs[k][comp][g];
                total_pow += w_scale * ve * e_val.norm_sqr();
                g_e[comp][k][g] += e_val.conj() * (ve * w_scale);
            }
        }
        aux_scalars.insert("field_power".into(), total_pow);
        total_pow
    } else if let Some(out_port) = use_mode_mon {
        let SensitivityObjective::Transmission { target, .. } = &req.objective else { unreachable!() };
        let eval_mode_waves = |mm: &PreparedModeMonitor, orig_fi: usize, s_norm_c: C| -> (C, C) {
            let acc = &planar_fwd[mm.dft_index];
            let prof = &mm.profiles[orig_fi];
            let np = acc.patches.len();
            let row = &acc.dft_eh[orig_fi * np..(orig_fi + 1) * np];
            let mut int_eh_m = c(0.0, 0.0);
            let mut int_em_h = c(0.0, 0.0);
            for (mp, eh) in prof.monitor_patches.iter().zip(row) {
                let eu = eh[0] * s_norm_c;
                let ev = eh[1] * s_norm_c;
                let hu = eh[2] * s_norm_c;
                let hv = eh[3] * s_norm_c;
                int_eh_m += (eu * mp.h_v.conj() - ev * mp.h_u.conj()) * (prof.sign * mp.area_m2);
                int_em_h += (mp.e_u.conj() * hv - mp.e_v.conj() * hu) * (prof.sign * mp.area_m2);
            }
            ((int_eh_m + int_em_h) * 0.25, (int_eh_m - int_em_h) * 0.25)
        };
        let add_mode_wave_grad = |mm: &PreparedModeMonitor,
                                  orig_fi: usize,
                                  obj_k: usize,
                                  use_a_fwd: bool,
                                  coeff: C,
                                  inv_s: C,
                                  ge_arr: &mut [Vec<Vec<C>>; 3],
                                  gh_arr: &mut [Vec<Vec<C>>; 3]| {
            let acc = &planar_fwd[mm.dft_index];
            let prof: &YeeModeProfile = &mm.profiles[orig_fi];
            let sgn_h = if use_a_fwd { 1.0 } else { -1.0 };
            for (pt, mp) in acc.patches.iter().zip(&prof.monitor_patches) {
                let fac = coeff * inv_s * (0.25 * prof.sign * mp.area_m2);
                accumulate_stencil_gradient(&pt.stencils[0], fac * mp.h_v.conj(), &mut ge_arr[acc.u_ax], obj_k);
                accumulate_stencil_gradient(&pt.stencils[1], -fac * mp.h_u.conj(), &mut ge_arr[acc.v_ax], obj_k);
                accumulate_stencil_gradient(
                    &pt.stencils[2],
                    -fac * (mp.e_v.conj() * sgn_h),
                    &mut gh_arr[acc.u_ax],
                    obj_k,
                );
                accumulate_stencil_gradient(
                    &pt.stencils[3],
                    fac * (mp.e_u.conj() * sgn_h),
                    &mut gh_arr[acc.v_ax],
                    obj_k,
                );
            }
        };

        let mut inv_s_list = Vec::with_capacity(nf);
        for &s_hat in &obj_src_spec {
            let inv_s = if s_hat.norm() >= floor_s && s_hat.norm() > 1e-30 {
                c(1.0, 0.0) / s_hat
            } else if peak_s > 1e-30 {
                c(1.0 / peak_s, 0.0)
            } else {
                c(0.0, 0.0)
            };
            inv_s_list.push(inv_s);
        }

        if asm.mode_monitors.len() >= 2 {
            // Determine incident direction on monitor 0 and outgoing direction on monitor `out_port` identically to `build_driven_port_data_from_mode_monitors`
            let m0 = &asm.mode_monitors[0];
            let mut max_a0 = 0.0_f64;
            let mut max_b0 = 0.0_f64;
            for (fi, _) in m0.freqs_hz.iter().enumerate() {
                let sh = eval_source_spectrum(&asm, primary_inc_trace.as_deref(), &[m0.freqs_hz[fi]], asm.n_steps)[0];
                let inv_s = if sh.norm() > 1e-30 { c(1.0, 0.0) / sh } else { c(0.0, 0.0) };
                let (af, bb) = eval_mode_waves(m0, fi, inv_s);
                max_a0 = max_a0.max(af.norm());
                max_b0 = max_b0.max(bb.norm());
            }
            let port0_inc_is_a = max_a0 >= max_b0;
            let passive_uses_a = if out_port == 0 {
                !port0_inc_is_a
            } else {
                let mp = &asm.mode_monitors[out_port];
                let mut sum_a = 0.0_f64;
                let mut sum_b = 0.0_f64;
                for (fi, _) in mp.freqs_hz.iter().enumerate() {
                    let sh =
                        eval_source_spectrum(&asm, primary_inc_trace.as_deref(), &[mp.freqs_hz[fi]], asm.n_steps)[0];
                    let inv_s = if sh.norm() > 1e-30 { c(1.0, 0.0) / sh } else { c(0.0, 0.0) };
                    let (af, bb) = eval_mode_waves(mp, fi, inv_s);
                    sum_a += af.norm_sqr();
                    sum_b += bb.norm_sqr();
                }
                sum_a >= sum_b
            };

            let mut s_vals = Vec::with_capacity(nf);
            let mut a0_vals = Vec::with_capacity(nf);
            for (k, &orig_fi) in sel_indices.iter().enumerate() {
                let inv_s = inv_s_list[k];
                let (af0, bb0) = eval_mode_waves(m0, orig_fi, inv_s);
                let a0 = if port0_inc_is_a { af0 } else { bb0 };
                let bp = if out_port == 0 {
                    if port0_inc_is_a {
                        bb0
                    } else {
                        af0
                    }
                } else {
                    let (afp, bbp) = eval_mode_waves(&asm.mode_monitors[out_port], orig_fi, inv_s);
                    if passive_uses_a {
                        afp
                    } else {
                        bbp
                    }
                };
                let s_p0 = if a0.norm() > 1e-24 { bp / a0 } else { c(0.0, 0.0) };
                s_vals.push(s_p0);
                a0_vals.push(a0);
            }
            let mean_mag_sq: f64 = s_vals.iter().map(|z| z.norm_sqr()).sum::<f64>() / nf_f;
            aux_scalars.insert("S_mag_sq".into(), mean_mag_sq);
            let (obj, chain) = match target {
                None => (mean_mag_sq, 1.0),
                Some(t) => {
                    let diff = mean_mag_sq - t;
                    (0.5 * diff * diff, diff)
                }
            };
            for (k, &orig_fi) in sel_indices.iter().enumerate() {
                let inv_s = inv_s_list[k];
                let a0 = a0_vals[k];
                if a0.norm() <= 1e-24 {
                    continue;
                }
                let mu = s_vals[k].conj() * (chain / nf_f);
                add_mode_wave_grad(
                    &asm.mode_monitors[out_port],
                    orig_fi,
                    k,
                    passive_uses_a,
                    mu / a0,
                    inv_s,
                    &mut g_e,
                    &mut g_h,
                );
                add_mode_wave_grad(m0, orig_fi, k, port0_inc_is_a, -(mu * s_vals[k]) / a0, inv_s, &mut g_e, &mut g_h);
            }
            obj
        } else {
            // Single ModeMonitor at output port (`|a_+|^2`)
            let mm = &asm.mode_monitors[out_port];
            let mut a_vals = Vec::with_capacity(nf);
            for (k, &orig_fi) in sel_indices.iter().enumerate() {
                let (af, _) = eval_mode_waves(mm, orig_fi, inv_s_list[k]);
                a_vals.push(af);
            }
            let mean_pow: f64 = a_vals.iter().map(|z| z.norm_sqr()).sum::<f64>() / nf_f;
            aux_scalars.insert("S_mag_sq".into(), mean_pow);
            let (obj, chain) = match target {
                None => (mean_pow, 1.0),
                Some(t) => {
                    let diff = mean_pow - t;
                    (0.5 * diff * diff, diff)
                }
            };
            for (k, &orig_fi) in sel_indices.iter().enumerate() {
                let mu = a_vals[k].conj() * (chain / nf_f);
                add_mode_wave_grad(mm, orig_fi, k, true, mu, inv_s_list[k], &mut g_e, &mut g_h);
            }
            obj
        }
    } else {
        // FluxMonitor objective
        let out_port = use_flux_mon.expect("checked above");
        let SensitivityObjective::Transmission { target, .. } = &req.objective else { unreachable!() };
        let fm: &PreparedFluxMonitor = &asm.flux_monitors[out_port];
        let acc: &PlanarDftAccumulator = &planar_fwd[fm.dft_index];
        let np = acc.patches.len();
        let mut norm_flux = Vec::with_capacity(nf);
        let mut inv_s2_list = Vec::with_capacity(nf);
        for (k, &orig_fi) in sel_indices.iter().enumerate() {
            let s_hat = obj_src_spec[k];
            let s_eff = if s_hat.norm() >= floor_s { s_hat.norm() } else { peak_s };
            let s2 = (s_eff * s_eff).max(1e-60);
            let row = &acc.dft_eh[orig_fi * np..(orig_fi + 1) * np];
            let mut p = 0.0;
            for (pt, eh) in acc.patches.iter().zip(row) {
                let s_n = acc.sign * (eh[0] * eh[3].conj() - eh[1] * eh[2].conj()).re;
                p += 0.5 * s_n * pt.area_m2;
            }
            norm_flux.push(p / s2);
            inv_s2_list.push(1.0 / s2);
        }
        let mean_flux: f64 = norm_flux.iter().sum::<f64>() / nf_f;
        aux_scalars.insert("flux_w".into(), mean_flux);
        let (obj, chain) = match target {
            None => (mean_flux, 1.0),
            Some(t) => {
                let diff = mean_flux - t;
                (0.5 * diff * diff, diff)
            }
        };
        for (k, &orig_fi) in sel_indices.iter().enumerate() {
            let row = &acc.dft_eh[orig_fi * np..(orig_fi + 1) * np];
            let wf_base = 0.25 * acc.sign * inv_s2_list[k] * (chain / nf_f);
            for (pt, eh) in acc.patches.iter().zip(row) {
                let wf = c(wf_base * pt.area_m2, 0.0);
                accumulate_stencil_gradient(&pt.stencils[0], wf * eh[3].conj(), &mut g_e[acc.u_ax], k);
                accumulate_stencil_gradient(&pt.stencils[1], -wf * eh[2].conj(), &mut g_e[acc.v_ax], k);
                accumulate_stencil_gradient(&pt.stencils[2], -wf * eh[1].conj(), &mut g_h[acc.u_ax], k);
                accumulate_stencil_gradient(&pt.stencils[3], wf * eh[0].conj(), &mut g_h[acc.v_ax], k);
            }
        }
        obj
    };

    // ------------------------------------------------------------------ Synthesize sparse adjoint dipole injections
    let cpml_stretches: Vec<CpmlFreqStretch> =
        obj_freqs.iter().map(|&fk| CpmlFreqStretch::build(grid, &asm.cpml, fk, asm.dt)).collect();
    let basis = AdjointBasis::build(&obj_freqs, asm.dt, asm.n_steps, asm.pulse_end_s).map_err(Error::from_kernel)?;
    let mut adj_e = Vec::new();
    let mut adj_h = Vec::new();
    for comp in 0..3 {
        if active_e[comp] {
            for_each_e_edge(grid, comp, |ix, iy, iz, g| {
                let mut has_nz = false;
                for k in 0..nf {
                    if g_e[comp][k][g].norm_sqr() > 0.0 {
                        has_nz = true;
                        break;
                    }
                }
                if !has_nz {
                    return;
                }
                if yee_dual_e_volume(grid, bcs, comp, ix, iy, iz) <= 0.0 {
                    return;
                }
                // Reciprocity with complex CPML stretched volume: J_adj = -g_E / V_E_tilde
                let spec: Vec<C> = (0..nf)
                    .map(|k| {
                        let vt = cpml_stretches[k].ve_tilde(grid, bcs, comp, ix, iy, iz);
                        if vt.norm_sqr() > 0.0 {
                            -g_e[comp][k][g] / vt
                        } else {
                            c(0.0, 0.0)
                        }
                    })
                    .collect();
                let weights = basis.weights_from_spectra(&basis.b_e_inv, &spec);
                adj_e.push(AdjointEdgeInjection { comp, slab_idx: g, weights });
            });
        }
        if active_h[comp] {
            for_each_h_face(grid, comp, |ix, iy, iz, g| {
                let mut has_nz = false;
                for k in 0..nf {
                    if g_h[comp][k][g].norm_sqr() > 0.0 {
                        has_nz = true;
                        break;
                    }
                }
                if !has_nz {
                    return;
                }
                if yee_primal_h_volume(grid, bcs, comp, ix, iy, iz) <= 0.0 {
                    return;
                }
                // Reciprocity with complex CPML stretched volume: M_adj = +g_H / V_H_tilde
                let spec: Vec<C> = (0..nf)
                    .map(|k| {
                        let vt = cpml_stretches[k].vh_tilde(grid, bcs, comp, ix, iy, iz);
                        if vt.norm_sqr() > 0.0 {
                            g_h[comp][k][g] / vt
                        } else {
                            c(0.0, 0.0)
                        }
                    })
                    .collect();
                let weights = basis.weights_from_spectra(&basis.b_h_inv, &spec);
                adj_h.push(AdjointEdgeInjection { comp, slab_idx: g, weights });
            });
        }
    }

    // ------------------------------------------------------------------ Pass 2: Adjoint Yee run with complete ringdown
    let mut fields_adj = YeeFields::new(grid);
    let mut cpml_adj = asm.cpml.clone();
    let mut coeffs_adj = asm.coeffs.clone();
    let mut adj_dft = StaggeredDft::new(grid, obj_freqs.clone(), need_mu_grad);
    let mut basis_h_buf = vec![0.0; 2 * nf];
    let mut basis_e_buf = vec![0.0; 2 * nf];
    let mut empty_planar: Vec<PlanarDftAccumulator> = Vec::new();
    let mut empty_vol: Vec<VolumeFieldDft> = Vec::new();

    let max_adj_steps = 3 * asm.n_steps;
    let mut peak_adj_energy = 0.0_f64;
    let mut n_steps_adj = 0usize;
    for step in 0..max_adj_steps {
        let t_now = (step as f64) * asm.dt;
        if step % 16 == 0 && t_now <= basis.t_src_end * 1.5 {
            let e_now = super::stepper::total_field_energy_proxy(grid, &fields_adj, None);
            if e_now > peak_adj_energy {
                peak_adj_energy = e_now;
            }
        }
        if step % 64 == 0 {
            ctx.check()?;
            let e_now = super::stepper::total_field_energy_proxy(grid, &fields_adj, None);
            if e_now > peak_adj_energy {
                peak_adj_energy = e_now;
            }
            if step >= asm.n_steps && peak_adj_energy > 0.0 && e_now <= 1e-16 * peak_adj_energy {
                break;
            }
        }
        let t_n = t_now;
        let t_half = (step as f64 + 0.5) * asm.dt;
        let t_np1 = ((step + 1) as f64) * asm.dt;
        basis.eval_h(t_n, &mut basis_h_buf);
        basis.eval_e(t_half, &mut basis_e_buf);
        step_yee_with_adjoint_sources(
            step,
            asm.dt,
            grid,
            bcs,
            &asm.mats,
            &mut coeffs_adj,
            &mut cpml_adj,
            None,
            None,
            &mut fields_adj,
            None,
            &mut [],
            &adj_h,
            &basis_h_buf,
            &adj_e,
            &basis_e_buf,
            &mut empty_planar,
            &mut empty_vol,
        );
        adj_dft.accumulate(grid, &fields_adj, t_np1, t_half, asm.dt);
        n_steps_adj = step + 1;
    }

    let end_adj_energy = super::stepper::total_field_energy_proxy(grid, &fields_adj, None);
    let adj_ratio = end_adj_energy / peak_adj_energy.max(1e-300);

    // ------------------------------------------------------------------ Contraction wrt design parameters
    let disp_map: BTreeMap<i32, DispersiveDomainSpec> = asm.config.dispersive_domains.clone();
    let char_len = {
        let (lo, hi) = d_simplex.bbox();
        (0..d_simplex.dim).map(|a| hi[a] - lo[a]).fold(0.0f64, f64::max).max(1e-9)
    };

    let contract_coeff_diff = |cp: &AdeAndAmpereCoeffs, cm: &AdeAndAmpereCoeffs, inv_2h: f64| -> f64 {
        let ca_p = [&cp.ca_x, &cp.ca_y, &cp.ca_z];
        let cb_p = [&cp.cb_x, &cp.cb_y, &cp.cb_z];
        let ca_m = [&cm.ca_x, &cm.ca_y, &cm.ca_z];
        let cb_m = [&cm.cb_x, &cm.cb_y, &cm.cb_z];
        let da_p = [&cp.da_x, &cp.da_y, &cp.da_z];
        let db_p = [&cp.db_x, &cp.db_y, &cp.db_z];
        let da_m = [&cm.da_x, &cm.da_y, &cm.da_z];
        let db_m = [&cm.db_x, &cm.db_y, &cm.db_z];

        let mut total = 0.0;
        for (k, &fk) in obj_freqs.iter().enumerate() {
            let omega = 2.0 * PI * fk;
            let st = &cpml_stretches[k];
            for comp in 0..3 {
                if active_e[comp] {
                    for_each_e_edge(grid, comp, |ix, iy, iz, g| {
                        let (cap, cbp, cam, cbm) = (ca_p[comp][g], cb_p[comp][g], ca_m[comp][g], cb_m[comp][g]);
                        if cap == cam && cbp == cbm {
                            return;
                        }
                        let ve = st.ve_tilde(grid, bcs, comp, ix, iy, iz);
                        let dle = (eval_le(cap, cbp, omega, asm.dt) - eval_le(cam, cbm, omega, asm.dt)) * inv_2h;
                        total += -2.0 * (dle * ve * adj_dft.e_slabs[k][comp][g] * fwd_dft.e_slabs[k][comp][g]).re;
                    });
                }
                if need_mu_grad && active_h[comp] {
                    for_each_h_face(grid, comp, |ix, iy, iz, g| {
                        let (dap, dbp, dam, dbm) = (da_p[comp][g], db_p[comp][g], da_m[comp][g], db_m[comp][g]);
                        if dap == dam && dbp == dbm {
                            return;
                        }
                        let vh = st.vh_tilde(grid, bcs, comp, ix, iy, iz);
                        let dlh = (eval_lh(dap, dbp, omega, asm.dt) - eval_lh(dam, dbm, omega, asm.dt)) * inv_2h;
                        total += 2.0 * (dlh * vh * adj_dft.h_slabs[k][comp][g] * fwd_dft.h_slabs[k][comp][g]).re;
                    });
                }
            }
        }
        total
    };

    let mut gradients = Vec::with_capacity(req.params.len());
    let mut flat_gradient = Vec::new();
    let mut param_names = Vec::with_capacity(req.params.len());
    let mut projected_densities = BTreeMap::new();
    let mut volume_fractions = BTreeMap::new();
    let mut volume_fraction_gradients = BTreeMap::new();

    for (idx, param) in req.params.iter().enumerate() {
        param_names.push(param.label());
        match param {
            DesignParam::MaterialScalar { region, property, .. } => {
                let doms = ctx.resolver.domains(region)?;
                if doms.is_empty() {
                    return Err(Error::invalid(format!("region '{region}' resolved to no mesh domains")));
                }
                let p0 = base_problem
                    .materials
                    .get(doms[0], property)
                    .unwrap_or(if property == "eps_r" || property == "mu_r" { 1.0 } else { 0.0 });
                let h = 1e-6 * p0.abs().max(1.0);
                let mut prob_p = fwd_problem.clone();
                let mut prob_m = fwd_problem.clone();
                for &d in &doms {
                    prob_p.materials.domains.entry(d).or_default().insert(property.clone(), p0 + h);
                    prob_m.materials.domains.entry(d).or_default().insert(property.clone(), p0 - h);
                }
                let (_, cp) = rebuild_fdtd_materials_and_coeffs_on_grid(
                    mesh,
                    &prob_p,
                    grid,
                    asm.dt,
                    &asm.cpml,
                    &disp_map,
                    &asm.config,
                )
                .map_err(Error::from_kernel)?;
                let (_, cm) = rebuild_fdtd_materials_and_coeffs_on_grid(
                    mesh,
                    &prob_m,
                    grid,
                    asm.dt,
                    &asm.cpml,
                    &disp_map,
                    &asm.config,
                )
                .map_err(Error::from_kernel)?;
                let g = contract_coeff_diff(&cp, &cm, 1.0 / (2.0 * h));
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::ParamVar { name, .. } => {
                let Some(vel) = req.shape_velocities.get(name) else {
                    return Err(Error::invalid(format!("missing precomputed shape velocity for parameter '{name}'")));
                };
                if asm.config.geom_feature_list.is_some() {
                    return Err(Error::Unsupported(
                        "FDTD ParamVar adjoint currently requires mesh-backed FDTD models (geom_feature_list = None)"
                            .into(),
                    ));
                }
                let h = vel.optimal_step(char_len, 1e-6);
                let mp = displace_mesh(mesh, h, vel).map_err(Error::from_kernel)?;
                let mm = displace_mesh(mesh, -h, vel).map_err(Error::from_kernel)?;
                let (_, cp) = rebuild_fdtd_materials_and_coeffs_on_grid(
                    &mp,
                    &fwd_problem,
                    grid,
                    asm.dt,
                    &asm.cpml,
                    &disp_map,
                    &asm.config,
                )
                .map_err(Error::from_kernel)?;
                let (_, cm) = rebuild_fdtd_materials_and_coeffs_on_grid(
                    &mm,
                    &fwd_problem,
                    grid,
                    asm.dt,
                    &asm.cpml,
                    &disp_map,
                    &asm.config,
                )
                .map_err(Error::from_kernel)?;
                let g = contract_coeff_diff(&cp, &cm, 1.0 / (2.0 * h));
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::TopologyDensity {
                simp_penalty,
                ramp_q,
                val_min,
                val_max,
                val_min_im,
                val_max_im,
                plasmon_damping,
                ..
            } => {
                let st: &EvaluatedTopologyParam = &topo_states[&idx];
                let dcells = st.filter.design_cells();
                let mut dj_dbar = vec![0.0; dcells.len()];
                let edges = &topo_edge_maps[&idx];

                let mode = match ramp_q {
                    Some(q) => OpticalInterpMode::DielectricRamp { q: *q },
                    None => OpticalInterpMode::Auto { penalty: *simp_penalty, damping_floor: *plasmon_damping },
                };

                for (k, &fk) in obj_freqs.iter().enumerate() {
                    let omega = 2.0 * PI * fk;
                    let w_tilde = (2.0 / asm.dt) * (0.5 * omega * asm.dt).sin();
                    let cos_half = (0.5 * omega * asm.dt).cos();
                    let stretch = &cpml_stretches[k];
                    for &(comp, ix, iy, iz, g, slot) in edges {
                        let (ec, deps) = optical_eps_interpolate(
                            st.rho_bar[slot],
                            c(*val_min, *val_min_im),
                            c(*val_max, *val_max_im),
                            mode,
                        );
                        let dsig = if ec.im <= 0.0 { -omega_ref * EPS0 * deps.im } else { 0.0 };
                        let dl_dbar = c(cos_half * dsig, w_tilde * EPS0 * deps.re);
                        let ve = stretch.ve_tilde(grid, bcs, comp, ix, iy, iz);
                        dj_dbar[slot] +=
                            -2.0 * (dl_dbar * ve * adj_dft.e_slabs[k][comp][g] * fwd_dft.e_slabs[k][comp][g]).re;
                    }
                }

                let g_rho = st.pullback(&dj_dbar)?;
                let (vf, vf_grad) = st.volume_fraction_and_grad()?;
                aux_scalars.insert(format!("volume_fraction_{idx}"), vf);
                projected_densities.insert(idx, st.rho_bar.clone());
                volume_fractions.insert(idx, vf);
                volume_fraction_gradients.insert(idx, vf_grad);
                flat_gradient.extend_from_slice(&g_rho);
                gradients.push(g_rho);
            }
            DesignParam::EmeSegmentLength { .. } => {
                return Err(Error::invalid("eme_segment_length applies only to study 'eme'"));
            }
        }
    }

    let rep = SensitivityReport {
        objective,
        gradients,
        flat_gradient,
        param_names,
        aux_scalars,
        projected_densities,
        volume_fractions,
        volume_fraction_gradients,
        mode_basis: None,
        log: vec![format!(
            "FDTD two-pass Lorentz-reciprocal DFT adjoint: {}/{} step(s) (fwd/adj, end/pk={:.2e}), {} frequency(s), {} adjoint E / {} H source(s)",
            asm.n_steps,
            n_steps_adj,
            adj_ratio,
            nf,
            adj_e.len(),
            adj_h.len()
        )],
    };
    rep.check_finite()?;
    Ok(rep)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fdtd::ade_pml::FdtdBcFace;
    use crate::fdtd::grid::AlignedSlab;
    use crate::fdtd::subpixel::YeeMaterialCoeffs;
    use crate::fdtd::YeeGrid;

    #[test]
    fn yee_discrete_lorentz_reciprocity_holds_with_cpml() {
        let ones = |n: usize| -> AlignedSlab {
            let mut s = AlignedSlab::zeros(n);
            s.as_mut_slice().fill(1.0);
            s
        };
        for (pol, e_comp, h_comp) in [(Pol2d::TmEy, 1usize, 0usize), (Pol2d::TeHy, 0usize, 1usize)] {
            let bcs = FdtdBoundaries {
                faces: [
                    FdtdBcFace::default_cpml(6),
                    FdtdBcFace::default_cpml(6),
                    FdtdBcFace::Periodic { bloch_k: 0.0 },
                    FdtdBcFace::Periodic { bloch_k: 0.0 },
                    FdtdBcFace::default_cpml(6),
                    FdtdBcFace::default_cpml(6),
                ],
            };
            let vx: Vec<f64> = (0..=16).map(|i| -1.0e-6 + (i as f64) * 0.125e-6).collect();
            let vz: Vec<f64> = (0..=32).map(|i| -2.0e-6 + (i as f64) * 0.125e-6).collect();
            let grid = YeeGrid::from_vertices(
                FdtdDim::TwoD { polarization: pol },
                vx,
                vec![0.0, 1.0],
                vz,
                bcs.periodic_axes(),
            )
            .unwrap();
            let dt = grid.cfl_dt(0.9, 1.0, 1.0);
            let n_steps = 2500usize;
            let f0 = 2.0e14;
            let freq = [f0];
            let cpml = super::super::ade_pml::CpmlState::new(&grid, &bcs, dt);
            let n = grid.slab_len();
            let mats = YeeMaterialCoeffs {
                inv_eps_x: ones(n),
                inv_eps_y: ones(n),
                inv_eps_z: ones(n),
                sigma_ex: AlignedSlab::zeros(n),
                sigma_ey: AlignedSlab::zeros(n),
                sigma_ez: AlignedSlab::zeros(n),
                dom_ex: vec![1; n],
                dom_ey: vec![1; n],
                dom_ez: vec![1; n],
                disp_frac_x: Vec::new(),
                disp_frac_y: Vec::new(),
                disp_frac_z: Vec::new(),
                inv_mu_x: ones(n),
                inv_mu_y: ones(n),
                inv_mu_z: ones(n),
                pec_len_x: ones(n),
                pec_len_y: ones(n),
                pec_len_z: ones(n),
                has_conformal_pec: false,
                offdiag_x: Vec::new(),
                offdiag_y: Vec::new(),
                offdiag_z: Vec::new(),
                conformal_cfl_scale: 1.0,
                min_refractive_index: 1.0,
            };
            let stretch = CpmlFreqStretch::build(&grid, &cpml, f0, dt);
            let basis = AdjointBasis::build(&freq, dt, n_steps, 0.0).unwrap();

            let (ix1, iz1) = (4usize, 10usize); // Inside X-CPML!
            let (ix2, iz2) = (8usize, 22usize); // Outside X-CPML!
            let g1 = grid.idx(ix1, 0, iz1);
            let g2 = grid.idx(ix2, 0, iz2);
            let j1_val = c(1.0, 0.3);
            let m2_val = c(-0.7, 0.5) * 377.0;
            let inj_j1 = vec![AdjointEdgeInjection {
                comp: e_comp,
                slab_idx: g1,
                weights: basis.weights_from_spectra(&basis.b_e_inv, &[j1_val]),
            }];
            let inj_m2 = vec![AdjointEdgeInjection {
                comp: h_comp,
                slab_idx: g2,
                weights: basis.weights_from_spectra(&basis.b_h_inv, &[m2_val]),
            }];

            let run_one = |ae: &[AdjointEdgeInjection], ah: &[AdjointEdgeInjection]| -> StaggeredDft {
                let mut flds = YeeFields::new(&grid);
                let mut cp = cpml.clone();
                let mut co = AdeAndAmpereCoeffs::build(&grid, &mats, &cpml, &BTreeMap::new(), dt);
                let mut dft = StaggeredDft::new(&grid, vec![f0], true);
                let mut bh = vec![0.0; 2];
                let mut be = vec![0.0; 2];
                for step in 0..n_steps {
                    basis.eval_h((step as f64) * dt, &mut bh);
                    basis.eval_e((step as f64 + 0.5) * dt, &mut be);
                    step_yee_with_adjoint_sources(
                        step,
                        dt,
                        &grid,
                        &bcs,
                        &mats,
                        &mut co,
                        &mut cp,
                        None,
                        None,
                        &mut flds,
                        None,
                        &mut [],
                        ah,
                        &bh,
                        ae,
                        &be,
                        &mut [],
                        &mut [],
                    );
                    dft.accumulate(&grid, &flds, ((step + 1) as f64) * dt, (step as f64 + 0.5) * dt, dt);
                }
                dft
            };

            let dft_e1 = run_one(&inj_j1, &[]);
            let dft_h2 = run_one(&[], &inj_m2);
            let ve1 = stretch.ve_tilde(&grid, &bcs, e_comp, ix1, 0, iz1);
            let vh2 = stretch.vh_tilde(&grid, &bcs, h_comp, ix2, 0, iz2);
            let lhs = -vh2 * m2_val * dft_e1.h_slabs[0][h_comp][g2];
            let rhs = ve1 * j1_val * dft_h2.e_slabs[0][e_comp][g1];
            let rel = (lhs - rhs).norm() / rhs.norm().max(1e-30);
            assert!(rel < 1e-7, "E-H reciprocity pol={pol:?}: lhs={lhs:?}, rhs={rhs:?}, rel={rel:.3e}");

            // Same-sector in-plane E<->E and H<->H reciprocity across CPML interface
            let (e2_comp, h1_comp) = match pol {
                Pol2d::TmEy => (1usize, 2usize),
                _ => (2usize, 1usize),
            };
            let j2_val = c(0.6, -0.8);
            let inj_j2 = vec![AdjointEdgeInjection {
                comp: e2_comp,
                slab_idx: g2,
                weights: basis.weights_from_spectra(&basis.b_e_inv, &[j2_val]),
            }];
            let m1_val = c(0.4, -0.9) * 377.0;
            let inj_m1 = vec![AdjointEdgeInjection {
                comp: h1_comp,
                slab_idx: g1,
                weights: basis.weights_from_spectra(&basis.b_h_inv, &[m1_val]),
            }];
            let dft_e2 = run_one(&inj_j2, &[]);
            let dft_h1 = run_one(&[], &inj_m1);
            let ve2 = stretch.ve_tilde(&grid, &bcs, e2_comp, ix2, 0, iz2);
            let vh1 = stretch.vh_tilde(&grid, &bcs, h1_comp, ix1, 0, iz1);
            let ee_lhs = ve2 * j2_val * dft_e1.e_slabs[0][e2_comp][g2];
            let ee_rhs = ve1 * j1_val * dft_e2.e_slabs[0][e_comp][g1];
            let ee_rel = (ee_lhs - ee_rhs).norm() / ee_rhs.norm().max(1e-30);
            assert!(ee_rel < 1e-7, "E-E reciprocity pol={pol:?}: rel={ee_rel:.3e}");
            let hh_lhs = vh2 * m2_val * dft_h1.h_slabs[0][h_comp][g2];
            let hh_rhs = vh1 * m1_val * dft_h2.h_slabs[0][h1_comp][g1];
            let hh_rel = (hh_lhs - hh_rhs).norm() / hh_rhs.norm().max(1e-30);
            assert!(hh_rel < 1e-7, "H-H reciprocity pol={pol:?}: rel={hh_rel:.3e}");
        }
    }
}
