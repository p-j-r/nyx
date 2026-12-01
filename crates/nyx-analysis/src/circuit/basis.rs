// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Single-mode spectral bases for superconducting circuit coordinates:
//! - Periodic islands (`Charge` basis `|-N_c .. +N_c>`)
//! - Extended modes (`Harmonic` Fock basis with `expm(i c phi)`, and Colbert–Miller uniform `SincDvr`)

use crate::circuit::transform::{ModeKind, TransformedCircuit};
use femcore::linalg::dense::Dense;
use femcore::linalg::expm::expm;
use femcore::linalg::scalar::C64;
use nyx_physics::{CircuitSpec, Error, ExtendedBasis};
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
}

impl ModeBasis {
    pub fn dim(&self) -> usize {
        match self {
            ModeBasis::Periodic { dim, .. } | ModeBasis::Harmonic { dim, .. } | ModeBasis::SincDvr { dim, .. } => *dim,
        }
    }

    pub fn kind(&self) -> ModeKind {
        match self {
            ModeBasis::Periodic { .. } => ModeKind::Periodic,
            ModeBasis::Harmonic { .. } | ModeBasis::SincDvr { .. } => ModeKind::Extended,
        }
    }

    pub fn n_operator(&self) -> &Dense<C64> {
        match self {
            ModeBasis::Periodic { n_op, .. } | ModeBasis::Harmonic { n_op, .. } | ModeBasis::SincDvr { n_op, .. } => {
                n_op
            }
        }
    }

    pub fn phi_operator(&self) -> Option<&Dense<C64>> {
        match self {
            ModeBasis::Periodic { .. } => None,
            ModeBasis::Harmonic { phi_op, .. } | ModeBasis::SincDvr { phi_op, .. } => Some(phi_op),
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
            ModeBasis::Harmonic { h0_op_hz, .. } | ModeBasis::SincDvr { h0_op_hz, .. } => h0_op_hz.clone(),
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
            ModeBasis::Harmonic { dim, phi_op, .. } => {
                if coeff == 0.0 {
                    return Ok(Dense::identity(*dim));
                }
                let mut i_c_phi = Dense::<C64>::zeros(*dim, *dim);
                for r in 0..*dim {
                    for c in 0..*dim {
                        let v = phi_op[(r, c)].re * coeff;
                        if v != 0.0 {
                            i_c_phi[(r, c)] = C64::new(0.0, v);
                        }
                    }
                }
                Ok(expm(&i_c_phi))
            }
            ModeBasis::SincDvr { dim, coord_scale, u_grid, .. } => {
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

    /// Maximum norm of eigenstates / basis functions at boundary edges for truncation diagnostics.
    pub fn boundary_indices(&self) -> Vec<usize> {
        let d = self.dim();
        if d <= 1 {
            return Vec::new();
        }
        match self {
            ModeBasis::Periodic { .. } | ModeBasis::SincDvr { .. } => vec![0, d - 1],
            ModeBasis::Harmonic { .. } => vec![d - 1],
        }
    }
}

/// Builds 1D mode bases `(0..n_e + n_p)` for a transformed circuit.
pub fn build_mode_bases(tc: &TransformedCircuit, spec: &CircuitSpec) -> Result<Vec<ModeBasis>, Error> {
    let cfg = &spec.basis;
    let n_e = tc.n_extended;
    let n_p = tc.n_periodic;
    let mut bases = Vec::with_capacity(n_e + n_p);

    // Compute natural coordinate scale per extended mode so SincDvr resolves both localized and multi-well states
    for alpha in 0..n_e {
        let dim = cfg.mode_cutoffs.get(&alpha).copied().unwrap_or(match cfg.extended_basis {
            ExtendedBasis::Harmonic => cfg.n_ho_cut,
            ExtendedBasis::SincDvr => cfg.n_dvr,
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
                bases.push(ModeBasis::SincDvr {
                    dim,
                    f_hz,
                    u_zpf,
                    coord_scale,
                    h_flux_hz,
                    u_grid,
                    phi_op,
                    n_op,
                    h0_op_hz,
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

#[cfg(test)]
mod tests {
    use super::*;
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
}
