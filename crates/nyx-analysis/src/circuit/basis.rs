// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Single-mode spectral bases for superconducting circuit coordinates:
//! - Periodic islands (`Charge` basis `|-N_c .. +N_c>`)
//! - Extended modes (`Harmonic` Fock basis with `expm(i c phi)`, Colbert–Miller uniform `SincDvr`,
//!   and Echave–Clary (1992) Potential-Optimized DVR `PoDvr`)

use crate::circuit::assemble::scaled_hermitian_eig;
use crate::circuit::transform::{ModeKind, TransformedCircuit};
use femcore::linalg::dense::Dense;
use femcore::linalg::expm::expm;
use femcore::linalg::scalar::C64;
use nyx_physics::{CircuitBasisConfig, CircuitSpec, Error, ExtendedBasis};
use std::f64::consts::PI;

/// Prebuilt 1D operator representation for a single transformed circuit mode.
#[derive(Clone, Debug)]
pub enum ModeBasis {
    Periodic {
        dim: usize,
        n_cut: isize,
        n_g: f64,
        /// Conjugate charge diagonal entries `n_diag[r] = (r - n_cut) - n_g`.
        n_diag: Vec<f64>,
        /// Charge operator `n_op` (real diagonal).
        n_op: Dense<C64>,
        /// Diagonal quadratic kinetic term `4 * E_{C,pp} * n_op^2` (Hz).
        h0_diag_hz: Vec<f64>,
    },
    Harmonic {
        dim: usize,
        f_hz: f64,
        zpf: f64,
        h_flux_hz: f64,
        phi_op: Dense<C64>,
        n_op: Dense<C64>,
        h0_op_hz: Dense<C64>,
    },
    SincDvr {
        dim: usize,
        f_hz: f64,
        u_zpf: f64,
        coord_scale: f64,
        h_flux_hz: f64,
        u_grid: Vec<f64>,
        phi_op: Dense<C64>,
        n_op: Dense<C64>,
        h0_op_hz: Dense<C64>,
    },
    /// Echave–Clary (1992) Potential-Optimized DVR contracted from a fine Sinc-DVR 1D reference grid.
    PoDvr {
        dim: usize,
        n_prim: usize,
        f_hz: f64,
        u_zpf: f64,
        coord_scale: f64,
        h_flux_hz: f64,
        u_grid: Vec<f64>,
        phi_op: Dense<C64>,
        n_op: Dense<C64>,
        h0_op_hz: Dense<C64>,
    },
    /// Discrete Zak (1967) modular `(q_bar, p_bar)` unitary frame over a Sinc-DVR coordinate lattice.
    ZakModular {
        dim: usize,
        n_q: usize,
        n_p: usize,
        f_hz: f64,
        u_zpf: f64,
        coord_scale: f64,
        h_flux_hz: f64,
        phi_op: Dense<C64>,
        n_op: Dense<C64>,
        h0_op_hz: Dense<C64>,
        zak_u: Dense<C64>,
    },
}

impl ModeBasis {
    pub fn dim(&self) -> usize {
        match self {
            ModeBasis::Periodic { dim, .. }
            | ModeBasis::Harmonic { dim, .. }
            | ModeBasis::SincDvr { dim, .. }
            | ModeBasis::PoDvr { dim, .. }
            | ModeBasis::ZakModular { dim, .. } => *dim,
        }
    }

    pub fn kind(&self) -> ModeKind {
        match self {
            ModeBasis::Periodic { .. } => ModeKind::Periodic,
            ModeBasis::Harmonic { .. }
            | ModeBasis::SincDvr { .. }
            | ModeBasis::PoDvr { .. }
            | ModeBasis::ZakModular { .. } => ModeKind::Extended,
        }
    }

    pub fn n_operator(&self) -> &Dense<C64> {
        match self {
            ModeBasis::Periodic { n_op, .. }
            | ModeBasis::Harmonic { n_op, .. }
            | ModeBasis::SincDvr { n_op, .. }
            | ModeBasis::PoDvr { n_op, .. }
            | ModeBasis::ZakModular { n_op, .. } => n_op,
        }
    }

    pub fn phi_operator(&self) -> Option<&Dense<C64>> {
        match self {
            ModeBasis::Periodic { .. } => None,
            ModeBasis::Harmonic { phi_op, .. }
            | ModeBasis::SincDvr { phi_op, .. }
            | ModeBasis::PoDvr { phi_op, .. }
            | ModeBasis::ZakModular { phi_op, .. } => Some(phi_op),
        }
    }

    /// Free single-mode Hamiltonian matrix (Hz), excluding multi-mode off-diagonal `E_{C,ab}` and JJ cosines.
    pub fn h0_matrix(&self) -> Dense<C64> {
        match self {
            ModeBasis::Periodic { dim, h0_diag_hz, .. } => {
                let mut m = Dense::zeros(*dim, *dim);
                for (i, &v) in h0_diag_hz.iter().enumerate() {
                    m[(i, i)] = C64::new(v, 0.0);
                }
                m
            }
            ModeBasis::Harmonic { h0_op_hz, .. }
            | ModeBasis::SincDvr { h0_op_hz, .. }
            | ModeBasis::PoDvr { h0_op_hz, .. }
            | ModeBasis::ZakModular { h0_op_hz, .. } => h0_op_hz.clone(),
        }
    }

    /// Computes unitary exponential phase operator `exp(i * coeff * theta_op)` in this mode's basis.
    pub fn exp_i_phase_op(&self, coeff: f64) -> Result<Dense<C64>, Error> {
        match self {
            ModeBasis::Periodic { dim, .. } => {
                let shift_f = coeff.round();
                if (coeff - shift_f).abs() > 1.0e-9 {
                    return Err(Error::invalid(format!(
                        "periodic coordinate received non-integer charge shift coefficient {coeff:.6}"
                    )));
                }
                let shift = shift_f as isize;
                let mut u = Dense::zeros(*dim, *dim);
                for c in 0..*dim {
                    let r = c as isize + shift;
                    if r >= 0 && (r as usize) < *dim {
                        u[(r as usize, c)] = C64::ONE;
                    }
                }
                Ok(u)
            }
            ModeBasis::Harmonic { dim, phi_op, .. } | ModeBasis::ZakModular { dim, phi_op, .. } => {
                if coeff == 0.0 {
                    return Ok(Dense::identity(*dim));
                }
                let mut i_c_phi = Dense::<C64>::zeros(*dim, *dim);
                for r in 0..*dim {
                    for c in 0..*dim {
                        let v = phi_op[(r, c)] * C64::new(0.0, coeff);
                        if v.norm_sqr() > 0.0 {
                            i_c_phi[(r, c)] = v;
                        }
                    }
                }
                Ok(expm(&i_c_phi))
            }
            ModeBasis::SincDvr { dim, coord_scale, u_grid, .. } | ModeBasis::PoDvr { dim, coord_scale, u_grid, .. } => {
                if coeff == 0.0 {
                    return Ok(Dense::identity(*dim));
                }
                let mut u = Dense::<C64>::zeros(*dim, *dim);
                let factor = coeff / coord_scale;
                for (r, &ur) in u_grid.iter().enumerate() {
                    let ang = factor * ur;
                    u[(r, r)] = C64::new(ang.cos(), ang.sin());
                }
                Ok(u)
            }
        }
    }

    /// Computes unitary exponential phase operator `exp(i * (coeff_phi * theta_op + coeff_n * n_op))`.
    pub fn exp_i_linear_op(&self, coeff_phi: f64, coeff_n: f64) -> Result<Dense<C64>, Error> {
        if coeff_n.abs() <= 1.0e-14 {
            return self.exp_i_phase_op(coeff_phi);
        }
        let dim = self.dim();
        let phi_op = self
            .phi_operator()
            .ok_or_else(|| Error::invalid("non-zero conjugate momentum coefficient cannot act on Periodic mode"))?;
        let n_op = self.n_operator();
        let mut arg = Dense::<C64>::zeros(dim, dim);
        for r in 0..dim {
            for c in 0..dim {
                let lin = phi_op[(r, c)].scale(coeff_phi) + n_op[(r, c)].scale(coeff_n);
                arg[(r, c)] = C64::new(0.0, 1.0) * lin;
            }
        }
        Ok(expm(&arg))
    }

    /// Maximum norm of eigenstates / basis functions at boundary edges for truncation diagnostics.
    pub fn boundary_indices(&self) -> Vec<usize> {
        let d = self.dim();
        if d <= 1 {
            return Vec::new();
        }
        match self {
            ModeBasis::Periodic { .. } | ModeBasis::SincDvr { .. } | ModeBasis::PoDvr { .. } => vec![0, d - 1],
            ModeBasis::Harmonic { .. } => vec![d - 1],
            ModeBasis::ZakModular { .. } => Vec::new(),
        }
    }
}

struct SincDvrArrays {
    u_zpf: f64,
    coord_scale: f64,
    u_grid: Vec<f64>,
    phi_op: Dense<C64>,
    n_op: Dense<C64>,
    h0_op_hz: Dense<C64>,
}

fn build_sinc_dvr_arrays(
    tc: &TransformedCircuit,
    cfg: &CircuitBasisConfig,
    alpha: usize,
    dim: usize,
    f_hz: f64,
    zpf: f64,
    h_flux_hz: f64,
) -> SincDvrArrays {
    let max_jj_c = tc.junctions.iter().map(|j| j.coeff_ext[alpha].abs()).fold(0.0_f64, f64::max);
    let coord_scale = if max_jj_c > 1.0e-15 { max_jj_c } else { 1.0 / zpf };
    let u_zpf = coord_scale * zpf;
    let u_center = if f_hz > 0.0 { -2.0 * u_zpf * u_zpf * (h_flux_hz / (coord_scale * f_hz)) } else { 0.0 };
    // Cover [u_center - half_range, u_center + half_range] for multi-well fluxonium or shifted envelope
    let half_range = if u_zpf >= 0.25 {
        cfg.phi_grid_range.max(10.0 * u_zpf)
    } else {
        (12.0 * u_zpf).min(cfg.phi_grid_range).max(1.0e-6)
    };
    let dx = (2.0 * half_range) / ((dim - 1) as f64);
    let u_grid: Vec<f64> = (0..dim).map(|r| (u_center - half_range) + (r as f64) * dx).collect();

    let mut phi_op = Dense::<C64>::zeros(dim, dim);
    let mut n_op = Dense::<C64>::zeros(dim, dim);
    let mut h0_op_hz = Dense::<C64>::zeros(dim, dim);
    let diag_d2 = (PI * PI) / (3.0 * dx * dx);
    let inv_4uzpf2 = 0.25 / (u_zpf * u_zpf);
    let uzpf2 = u_zpf * u_zpf;

    for r in 0..dim {
        let ur = u_grid[r];
        let xi_r = ur / coord_scale;
        phi_op[(r, r)] = C64::new(xi_r, 0.0);
        let pot = f_hz * (ur * ur * inv_4uzpf2 + uzpf2 * diag_d2) + h_flux_hz * xi_r;
        h0_op_hz[(r, r)] = C64::new(pot, 0.0);
        for s in 0..dim {
            if r == s {
                continue;
            }
            let d = (r as isize) - (s as isize);
            let sgn = if d.abs() % 2 == 1 { -1.0 } else { 1.0 };
            let df = d as f64;
            let neg_d2_rs = 2.0 * sgn / (df * df * dx * dx);
            h0_op_hz[(r, s)] = C64::new(f_hz * uzpf2 * neg_d2_rs, 0.0);
            // n_xi = -i * coord_scale * d/du
            let d1_rs = sgn / (df * dx);
            n_op[(r, s)] = C64::new(0.0, -coord_scale * d1_rs);
        }
    }

    SincDvrArrays { u_zpf, coord_scale, u_grid, phi_op, n_op, h0_op_hz }
}

fn symmetrize_hermitian(m: &mut Dense<C64>) {
    let n = m.rows();
    for r in 0..n {
        m[(r, r)] = C64::new(m[(r, r)].re, 0.0);
        for c in (r + 1)..n {
            let avg = (m[(r, c)] + m[(c, r)].conj()).scale(0.5);
            m[(r, c)] = avg;
            m[(c, r)] = avg.conj();
        }
    }
}

/// Builds 1D mode bases `(0..n_e + n_p)` for a transformed circuit.
pub fn build_mode_bases(tc: &TransformedCircuit, spec: &CircuitSpec) -> Result<Vec<ModeBasis>, Error> {
    let cfg = &spec.basis;
    let n_e = tc.n_extended;
    let n_p = tc.n_periodic;
    let mut bases = Vec::with_capacity(n_e + n_p);

    // Compute natural coordinate scale per extended mode so SincDvr/PoDvr resolves both localized and multi-well states
    for alpha in 0..n_e {
        let dim = cfg.mode_cutoffs.get(&alpha).copied().unwrap_or(match cfg.extended_basis {
            ExtendedBasis::Harmonic => cfg.n_ho_cut,
            ExtendedBasis::SincDvr => cfg.n_dvr,
            ExtendedBasis::PoDvr => cfg.n_po_dvr,
            ExtendedBasis::ZakModular => cfg.n_zak_q * cfg.n_zak_p,
        });
        if dim < 2 {
            return Err(Error::invalid(format!("extended mode {alpha} cutoff {dim} must be >= 2")));
        }
        let f_hz = tc.extended_freqs_hz[alpha];
        let zpf = tc.extended_zpf[alpha];
        let h_flux_hz = tc.extended_h_flux_hz[alpha];

        match cfg.extended_basis {
            ExtendedBasis::Harmonic => {
                let mut phi_op = Dense::<C64>::zeros(dim, dim);
                let mut n_op = Dense::<C64>::zeros(dim, dim);
                let mut h0_op_hz = Dense::<C64>::zeros(dim, dim);
                for k in 0..dim {
                    h0_op_hz[(k, k)] = C64::new(f_hz * (k as f64 + 0.5), 0.0);
                    if k + 1 < dim {
                        let s = ((k + 1) as f64).sqrt();
                        let p_val = zpf * s;
                        let n_val = 0.5 * s / zpf;
                        phi_op[(k, k + 1)] = C64::new(p_val, 0.0);
                        phi_op[(k + 1, k)] = C64::new(p_val, 0.0);
                        n_op[(k, k + 1)] = C64::new(0.0, -n_val);
                        n_op[(k + 1, k)] = C64::new(0.0, n_val);
                        if h_flux_hz != 0.0 {
                            h0_op_hz[(k, k + 1)] = C64::new(h_flux_hz * p_val, 0.0);
                            h0_op_hz[(k + 1, k)] = C64::new(h_flux_hz * p_val, 0.0);
                        }
                    }
                }
                bases.push(ModeBasis::Harmonic { dim, f_hz, zpf, h_flux_hz, phi_op, n_op, h0_op_hz });
            }
            ExtendedBasis::SincDvr => {
                if dim < 3 {
                    return Err(Error::invalid("SincDvr extended mode cutoff must be >= 3"));
                }
                let arr = build_sinc_dvr_arrays(tc, cfg, alpha, dim, f_hz, zpf, h_flux_hz);
                bases.push(ModeBasis::SincDvr {
                    dim,
                    f_hz,
                    u_zpf: arr.u_zpf,
                    coord_scale: arr.coord_scale,
                    h_flux_hz,
                    u_grid: arr.u_grid,
                    phi_op: arr.phi_op,
                    n_op: arr.n_op,
                    h0_op_hz: arr.h0_op_hz,
                });
            }
            ExtendedBasis::PoDvr => {
                if dim < 3 {
                    return Err(Error::invalid("PoDvr extended mode cutoff must be >= 3"));
                }
                // Echave–Clary (1992) Eqs. (1)/(4)/(6): solve 1D reference H_ref on a fine Sinc-DVR grid,
                // form X_PO = Phi_PO^H xi Phi_PO -> (xi_PO, T), Q = Phi_PO T, and absorb the exact 1-body
                // potential into H_0^PO-DVR (cancelling compile_hamiltonian_ir's diagonal V_1body quadrature).
                let n_prim = ((dim * 4).clamp(101, 201).max(dim)) | 1;
                let prim = build_sinc_dvr_arrays(tc, cfg, alpha, n_prim, f_hz, zpf, h_flux_hz);
                let mut h_ref = prim.h0_op_hz.clone();
                let mut h_1body_prim = prim.h0_op_hz.clone();
                let mut v_1body_po = vec![0.0_f64; dim];
                let mut one_body_terms: Vec<(f64, f64, f64, f64)> = Vec::new();
                for jj in &tc.junctions {
                    let ce = jj.coeff_ext[alpha];
                    for &(m_order, e_jm_hz) in &jj.harmonics {
                        if e_jm_hz == 0.0 {
                            continue;
                        }
                        let m_f = f64::from(m_order);
                        if (m_f * ce).abs() <= 1.0e-14 {
                            continue;
                        }
                        let is_one_body_on_alpha = jj
                            .coeff_ext
                            .iter()
                            .enumerate()
                            .all(|(beta, &cb)| beta == alpha || (m_f * cb).abs() <= 1.0e-14)
                            && jj.coeff_ext_p.iter().all(|&cp| (m_f * cp).abs() <= 1.0e-14)
                            && jj.coeff_per.iter().all(|&cp| cp == 0);
                        for (r, &ur) in prim.u_grid.iter().enumerate() {
                            let xi_r = ur / prim.coord_scale;
                            let v = C64::new(-e_jm_hz * (m_f * (ce * xi_r + jj.phi_e_rad)).cos(), 0.0);
                            h_ref[(r, r)] += v;
                            if is_one_body_on_alpha {
                                h_1body_prim[(r, r)] += v;
                            }
                        }
                        if is_one_body_on_alpha {
                            one_body_terms.push((e_jm_hz, m_f, ce, m_f * jj.phi_e_rad));
                        }
                    }
                }
                let (_, ref_vecs) = scaled_hermitian_eig(&h_ref)?;
                let phi_po = Dense::from_fn(n_prim, dim, |r, c| ref_vecs[(r, c)]);
                let mut x_po = phi_po.adjoint().matmul(&prim.phi_op.matmul(&phi_po));
                symmetrize_hermitian(&mut x_po);
                let (xi_po, rot_t) = scaled_hermitian_eig(&x_po)?;

                let q = phi_po.matmul(&rot_t);
                let q_adj = q.adjoint();
                let u_grid: Vec<f64> = xi_po.iter().map(|&xi| prim.coord_scale * xi).collect();
                let mut phi_op = Dense::<C64>::zeros(dim, dim);
                for (r, &xi) in xi_po.iter().enumerate() {
                    phi_op[(r, r)] = C64::new(xi, 0.0);
                    let mut v_sum = 0.0_f64;
                    for &(e_jm_hz, m_f, ce, phase_rad) in &one_body_terms {
                        v_sum += -e_jm_hz * (m_f * ce * xi + phase_rad).cos();
                    }
                    v_1body_po[r] = v_sum;
                }
                let mut n_op = q_adj.matmul(&prim.n_op.matmul(&q));
                symmetrize_hermitian(&mut n_op);
                let mut h0_op_hz = q_adj.matmul(&h_1body_prim.matmul(&q));
                for (r, &v) in v_1body_po.iter().enumerate() {
                    h0_op_hz[(r, r)] -= C64::new(v, 0.0);
                }
                symmetrize_hermitian(&mut h0_op_hz);

                bases.push(ModeBasis::PoDvr {
                    dim,
                    n_prim,
                    f_hz,
                    u_zpf: prim.u_zpf,
                    coord_scale: prim.coord_scale,
                    h_flux_hz,
                    u_grid,
                    phi_op,
                    n_op,
                    h0_op_hz,
                });
            }
            ExtendedBasis::ZakModular => {
                let n_q = cfg.n_zak_q.max(2);
                let n_p = if cfg.mode_cutoffs.contains_key(&alpha) { (dim / n_q).max(2) } else { cfg.n_zak_p.max(2) };
                let eff_dim = n_q * n_p;
                let prim = build_sinc_dvr_arrays(tc, cfg, alpha, eff_dim, f_hz, zpf, h_flux_hz);
                let mut zak_u = Dense::<C64>::zeros(eff_dim, eff_dim);
                let norm = 1.0 / (n_p as f64).sqrt();
                for j_q in 0..n_q {
                    for j_p in 0..n_p {
                        let row_z = j_q * n_p + j_p;
                        for m in 0..n_p {
                            let col_s = m * n_q + j_q;
                            let ang = -2.0 * PI * ((m * j_p) as f64) / (n_p as f64);
                            zak_u[(row_z, col_s)] = C64::new(ang.cos(), ang.sin()).scale(norm);
                        }
                    }
                }
                let zak_adj = zak_u.adjoint();
                let mut phi_op = zak_u.matmul(&prim.phi_op.matmul(&zak_adj));
                let mut n_op = zak_u.matmul(&prim.n_op.matmul(&zak_adj));
                let mut h0_op_hz = zak_u.matmul(&prim.h0_op_hz.matmul(&zak_adj));
                symmetrize_hermitian(&mut phi_op);
                symmetrize_hermitian(&mut n_op);
                symmetrize_hermitian(&mut h0_op_hz);
                bases.push(ModeBasis::ZakModular {
                    dim: eff_dim,
                    n_q,
                    n_p,
                    f_hz,
                    u_zpf: prim.u_zpf,
                    coord_scale: prim.coord_scale,
                    h_flux_hz,
                    phi_op,
                    n_op,
                    h0_op_hz,
                    zak_u,
                });
            }
        }
    }

    for p in 0..n_p {
        let mode_idx = n_e + p;
        let dim = cfg.mode_cutoffs.get(&mode_idx).copied().unwrap_or(2 * cfg.n_charge_cut + 1);
        if dim < 3 || dim % 2 == 0 {
            let eff_dim = if cfg.mode_cutoffs.contains_key(&mode_idx) { dim } else { 2 * cfg.n_charge_cut + 1 };
            if eff_dim < 2 {
                return Err(Error::invalid(format!("periodic mode {mode_idx} cutoff must be >= 2")));
            }
        }
        let n_cut = (dim / 2) as isize;
        let n_g = tc.n_g_per[p];
        let mut n_diag = Vec::with_capacity(dim);
        let mut n_op = Dense::<C64>::zeros(dim, dim);
        let mut h0_diag_hz = Vec::with_capacity(dim);
        let ec_pp = tc.ec_pp_hz[p][p];
        for r in 0..dim {
            let nr = ((r as isize) - n_cut) as f64 - n_g;
            n_diag.push(nr);
            n_op[(r, r)] = C64::new(nr, 0.0);
            h0_diag_hz.push(4.0 * ec_pp * nr * nr);
        }
        bases.push(ModeBasis::Periodic { dim, n_cut, n_g, n_diag, n_op, h0_diag_hz });
    }

    Ok(bases)
}

/// Computes canonical unitary GKP modular displacement stabilizers
/// `S_q = exp(i 2 sqrt(pi) q)` and `S_p = exp(-i 2 sqrt(pi) p)` in `basis`,
/// using dimensionless quadratures `q = phi / (sqrt(2) * zpf)` and `p = sqrt(2) * zpf * n`
/// (`[q, p] = i`, continuum `[S_q, S_p] = 0`).
pub fn zak_modular_stabilizers(basis: &ModeBasis) -> Result<(Dense<C64>, Dense<C64>), Error> {
    let zpf = match basis {
        ModeBasis::ZakModular { u_zpf, coord_scale, .. }
        | ModeBasis::SincDvr { u_zpf, coord_scale, .. }
        | ModeBasis::PoDvr { u_zpf, coord_scale, .. } => (*u_zpf / *coord_scale).abs(),
        ModeBasis::Harmonic { zpf, .. } => zpf.abs(),
        ModeBasis::Periodic { .. } => {
            return Err(Error::invalid("zak_modular_stabilizers requires an extended (or ZakModular) mode basis"));
        }
    };
    if !zpf.is_finite() || zpf <= 0.0 {
        return Err(Error::invalid("zak_modular_stabilizers encountered non-positive zero-point fluctuation scale"));
    }
    let dim = basis.dim();
    let phi_op = basis.phi_operator().ok_or_else(|| Error::invalid("missing phi_operator for Zak stabilizers"))?;
    let n_op = basis.n_operator();
    let two_sqrt_pi = 2.0 * PI.sqrt();
    let q_scale = two_sqrt_pi / (2.0_f64.sqrt() * zpf);
    let p_scale = two_sqrt_pi * 2.0_f64.sqrt() * zpf;

    let mut arg_q = Dense::<C64>::zeros(dim, dim);
    let mut arg_p = Dense::<C64>::zeros(dim, dim);
    for r in 0..dim {
        for c in 0..dim {
            arg_q[(r, c)] = phi_op[(r, c)] * C64::new(0.0, q_scale);
            arg_p[(r, c)] = n_op[(r, c)] * C64::new(0.0, -p_scale);
        }
    }
    Ok((expm(&arg_q), expm(&arg_p)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circuit::ir::compile_hamiltonian_ir;
    use crate::circuit::transform::transform_circuit;
    use femcore::linalg::dense::hermitian_eig;
    use nyx_physics::{CircuitBasisConfig, CircuitBranch, CircuitBranchKind};

    #[test]
    fn sinc_dvr_reproduces_harmonic_oscillator_levels_to_machine_precision() {
        let spec = CircuitSpec {
            branches: vec![
                CircuitBranch {
                    name: "C".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 50.0e-15 },
                },
                CircuitBranch {
                    name: "L".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 20.0e-9 },
                },
            ],
            basis: CircuitBasisConfig { extended_basis: ExtendedBasis::SincDvr, n_dvr: 71, ..Default::default() },
            ..Default::default()
        };
        let tc = transform_circuit(&spec).unwrap();
        let bases = build_mode_bases(&tc, &spec).unwrap();
        let h0 = bases[0].h0_matrix();
        let (evals, _) = hermitian_eig(&h0).unwrap();
        let f_exact = tc.extended_freqs_hz[0];
        for (k, &ev) in evals.iter().enumerate().take(6) {
            let want = f_exact * (k as f64 + 0.5);
            assert!((ev - want).abs() / want < 1e-11, "level {k}: got {ev:.6} vs want {want:.6}");
        }
    }

    #[test]
    fn po_dvr_matches_sinc_dvr_fluxonium_at_frustration_with_far_fewer_states() {
        const H_PLANCK: f64 = 6.626_070_15e-34;
        const E_CHARGE: f64 = 1.602_176_634e-19;
        let ec_hz = 1.0e9;
        let el_hz = 0.5e9;
        let ej_hz = 4.0e9;
        let c_f = (E_CHARGE * E_CHARGE) / (2.0 * H_PLANCK * ec_hz);
        let phi0 = H_PLANCK / (2.0 * E_CHARGE);
        let l_h = (phi0 / (2.0 * PI)).powi(2) / (H_PLANCK * el_hz);

        let mk_spec = |ext: ExtendedBasis, cut: usize| CircuitSpec {
            branches: vec![
                CircuitBranch {
                    name: "C".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f },
                },
                CircuitBranch {
                    name: "L".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Inductor { l_h },
                },
                CircuitBranch {
                    name: "JJ".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: ej_hz, c_j_f: 0.0, harmonics: vec![] },
                },
            ],
            loop_flux_phi0: [("JJ".into(), 0.5)].into(),
            basis: CircuitBasisConfig { extended_basis: ext, n_dvr: cut, n_po_dvr: cut, ..Default::default() },
            ..Default::default()
        };

        let solve_gaps = |spec: &CircuitSpec| {
            let tc = transform_circuit(spec).unwrap();
            let bases = build_mode_bases(&tc, spec).unwrap();
            let ir = compile_hamiltonian_ir(&tc, &bases).unwrap();
            let (evals, _) = scaled_hermitian_eig(&ir.one_body[0]).unwrap();
            let gaps: Vec<f64> = evals.iter().take(6).map(|&e| e - evals[0]).collect();
            (bases, gaps)
        };

        let (_, ref_gaps) = solve_gaps(&mk_spec(ExtendedBasis::SincDvr, 101));
        let (_, sinc14_gaps) = solve_gaps(&mk_spec(ExtendedBasis::SincDvr, 14));
        let (po14_bases, po14_gaps) = solve_gaps(&mk_spec(ExtendedBasis::PoDvr, 14));
        assert_eq!(po14_bases[0].dim(), 14);
        if let ModeBasis::PoDvr { u_grid, phi_op, .. } = &po14_bases[0] {
            assert!(u_grid.windows(2).all(|w| w[0] < w[1]), "PO-DVR grid must be strictly increasing");
            for r in 0..14 {
                for c in 0..14 {
                    if r != c {
                        assert!(phi_op[(r, c)].norm() < 1e-13, "PO-DVR phi_op must be diagonal");
                    }
                }
            }
        } else {
            panic!("expected ModeBasis::PoDvr");
        }
        for k in 1..6 {
            let err_po14 = (po14_gaps[k] - ref_gaps[k]).abs();
            let err_sinc14 = (sinc14_gaps[k] - ref_gaps[k]).abs();
            assert!(
                err_po14 < 1.0 && err_po14 < 1.0e-6 * err_sinc14,
                "level {k} PO-DVR(N=14) vs SincDVR(N=101): po14={:.3} Hz sinc14={:.1} Hz ref={:.3} Hz err_po14={err_po14:.6} Hz",
                po14_gaps[k],
                sinc14_gaps[k],
                ref_gaps[k]
            );
        }
    }

    #[test]
    fn zak_modular_is_unitarily_isospectral_to_sinc_dvr_and_builds_commuting_gkp_stabilizers() {
        let mk_spec = |ext: ExtendedBasis, n_q: usize, n_p: usize| CircuitSpec {
            branches: vec![
                CircuitBranch {
                    name: "C".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 25.0e-15 },
                },
                CircuitBranch {
                    name: "L".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Inductor { l_h: 250.0e-9 },
                },
                CircuitBranch {
                    name: "JJ".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 4.0e9, c_j_f: 0.0, harmonics: vec![] },
                },
            ],
            loop_flux_phi0: [("JJ".into(), 0.25)].into(),
            basis: CircuitBasisConfig {
                extended_basis: ext,
                n_dvr: n_q * n_p,
                n_zak_q: n_q,
                n_zak_p: n_p,
                ..Default::default()
            },
            ..Default::default()
        };

        let spec_sinc = mk_spec(ExtendedBasis::SincDvr, 6, 6);
        let tc = transform_circuit(&spec_sinc).unwrap();
        let bases_sinc = build_mode_bases(&tc, &spec_sinc).unwrap();
        let ir_sinc = compile_hamiltonian_ir(&tc, &bases_sinc).unwrap();
        let (e_sinc, _) = scaled_hermitian_eig(&ir_sinc.one_body[0]).unwrap();

        let spec_zak = mk_spec(ExtendedBasis::ZakModular, 8, 8);
        let bases_zak = build_mode_bases(&tc, &spec_zak).unwrap();
        if let ModeBasis::ZakModular { zak_u, dim, .. } = &bases_zak[0] {
            assert_eq!(*dim, 64);
            let gram = zak_u.adjoint().matmul(zak_u);
            let mut unit_err = 0.0_f64;
            for r in 0..*dim {
                for c in 0..*dim {
                    let target = if r == c { C64::ONE } else { C64::ZERO };
                    unit_err = unit_err.max((gram[(r, c)] - target).norm());
                }
            }
            assert!(unit_err < 1.0e-13, "U_Zak not unitary: err={unit_err:.3e}");
        } else {
            panic!("expected ModeBasis::ZakModular");
        }

        // Exact 6x6 = 36 ZakModular vs 36 SincDVR spectrum
        let spec_zak36 = mk_spec(ExtendedBasis::ZakModular, 6, 6);
        let bases_zak36 = build_mode_bases(&tc, &spec_zak36).unwrap();
        let ir_zak36 = compile_hamiltonian_ir(&tc, &bases_zak36).unwrap();
        let (e_zak, _) = scaled_hermitian_eig(&ir_zak36.one_body[0]).unwrap();
        for k in 0..6 {
            assert!((e_zak[k] - e_sinc[k]).abs() < 1.0, "Zak vs SincDVR level {k} mismatch");
        }

        // GKP stabilizers on 64-pt ZakModular basis: unitary and near-commuting on low-energy subspace
        let (sq, sp) = zak_modular_stabilizers(&bases_zak[0]).unwrap();
        let ir_zak64 = compile_hamiltonian_ir(&tc, &bases_zak).unwrap();
        let (_, evecs64) = scaled_hermitian_eig(&ir_zak64.one_body[0]).unwrap();
        let sq_sp = sq.matmul(&sp);
        let sp_sq = sp.matmul(&sq);
        let comm = Dense::from_fn(64, 64, |r, c| sq_sp[(r, c)] - sp_sq[(r, c)]);
        let mut low_comm_norm = 0.0_f64;
        for c in 0..2 {
            let mut v = vec![C64::ZERO; 64];
            for r in 0..64 {
                for k in 0..64 {
                    v[r] += comm[(r, k)] * evecs64[(k, c)];
                }
            }
            low_comm_norm = low_comm_norm.max(v.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt());
        }
        assert!(low_comm_norm < 0.05, "GKP [S_q, S_p] on low-energy states too large: {low_comm_norm:.3e}");
    }
}
