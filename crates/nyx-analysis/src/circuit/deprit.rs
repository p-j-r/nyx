// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Birkhoff–Gustavson (1927/1966) & Deprit (1969) recursive Lie-transform normal forms in sparse
//! normal-ordered bosonic creation/annihilation monomials `(a_k^dagger, a_k)`.
//!
//! Computes dressed harmonic frequencies, self-Kerr anharmonicities, cross-Kerr dispersive shifts,
//! and near-resonance warnings on multi-mode extended circuits (scaling cleanly to 20–100 modes
//! without forming any tensor-product Hilbert matrix).

use crate::circuit::transform::TransformedCircuit;
use femcore::linalg::driver::dense_eigh;
use femcore::linalg::scalar::{Scalar, C64};
use nyx_physics::Error;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Normal-ordered bosonic operator monomial `prod_k (a_k^dagger)^{c_k} * prod_k (a_k)^{d_k}` stored sparsely.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct BosonMonomial {
    /// Sorted `(mode_index, power)` pairs with `power > 0` for `a_k^dagger`.
    pub create: Vec<(u16, u8)>,
    /// Sorted `(mode_index, power)` pairs with `power > 0` for `a_k`.
    pub destroy: Vec<(u16, u8)>,
}

impl BosonMonomial {
    pub fn identity() -> Self {
        Self { create: Vec::new(), destroy: Vec::new() }
    }

    pub fn adjoint(&self) -> Self {
        Self { create: self.destroy.clone(), destroy: self.create.clone() }
    }

    pub fn is_diagonal(&self) -> bool {
        self.create == self.destroy
    }

    pub fn total_degree(&self) -> usize {
        self.create.iter().map(|&(_, p)| p as usize).sum::<usize>()
            + self.destroy.iter().map(|&(_, p)| p as usize).sum::<usize>()
    }

    /// Frequency detuning `Delta E = sum_k omega_k * (c_k - d_k)` for `[H_0, M] = Delta E * M`.
    pub fn detuning_hz(&self, freqs_hz: &[f64]) -> f64 {
        let mut de = 0.0_f64;
        for &(m, p) in &self.create {
            if (m as usize) < freqs_hz.len() {
                de += (p as f64) * freqs_hz[m as usize];
            }
        }
        for &(m, p) in &self.destroy {
            if (m as usize) < freqs_hz.len() {
                de -= (p as f64) * freqs_hz[m as usize];
            }
        }
        de
    }
}

/// Sparse linear combination of normal-ordered bosonic monomials in Hz.
#[derive(Clone, Debug, Default)]
pub struct BosonPoly {
    pub terms: BTreeMap<BosonMonomial, C64>,
}

fn trim_eps() -> f64 {
    1.0e-18
}

fn falling_factorial(n: usize, k: usize) -> f64 {
    let mut out = 1.0_f64;
    for i in 0..k {
        out *= (n - i) as f64;
    }
    out
}

fn binom_f64(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.0;
    }
    let mut out = 1.0_f64;
    for i in 0..k {
        out = (out * ((n - i) as f64)) / ((i + 1) as f64);
    }
    out
}

fn add_exponent_vec(a: &[(u16, u8)], b: &[(u16, u8)]) -> Vec<(u16, u8)> {
    let mut res = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        if a[i].0 < b[j].0 {
            res.push(a[i]);
            i += 1;
        } else if b[j].0 < a[i].0 {
            res.push(b[j]);
            j += 1;
        } else {
            let sum = a[i].1.saturating_add(b[j].1);
            if sum > 0 {
                res.push((a[i].0, sum));
            }
            i += 1;
            j += 1;
        }
    }
    res.extend_from_slice(&a[i..]);
    res.extend_from_slice(&b[j..]);
    res
}

fn get_exp(v: &[(u16, u8)], mode: u16) -> u8 {
    v.iter().find(|&&(m, _)| m == mode).map_or(0, |&(_, p)| p)
}

/// Normal-orders product `(a_m^p) * (a_m^\dagger^q)` via exact CCR Wick contraction:
/// `a^p (a^\dagger)^q = sum_{r=0}^{min(p,q)} r! C(p,r) C(q,r) (a^\dagger)^{q-r} a^{p-r}`.
fn contract_single_mode(p: u8, q: u8) -> Vec<(u8, u8, f64)> {
    let pu = p as usize;
    let qu = q as usize;
    let r_max = pu.min(qu);
    let mut out = Vec::with_capacity(r_max + 1);
    for r in 0..=r_max {
        let coeff = falling_factorial(pu, r) * binom_f64(qu, r);
        out.push(((qu - r) as u8, (pu - r) as u8, coeff));
    }
    out
}

impl BosonPoly {
    pub fn zero() -> Self {
        Self { terms: BTreeMap::new() }
    }

    pub fn add_term(&mut self, mono: BosonMonomial, coeff: C64) {
        if coeff.norm_sqr() <= trim_eps() * trim_eps() {
            return;
        }
        let entry = self.terms.entry(mono).or_insert(C64::ZERO);
        *entry += coeff;
    }

    pub fn prune(&mut self, rel_tol: f64) {
        let max_c = self.terms.values().map(|c| c.norm()).fold(0.0_f64, f64::max);
        let thr = (max_c * rel_tol).max(1.0e-20);
        self.terms.retain(|_, v| v.norm() > thr);
    }

    pub fn add_scaled(&mut self, other: &Self, scale: C64) {
        for (m, &c) in &other.terms {
            self.add_term(m.clone(), c * scale);
        }
    }

    /// Multiplies two normal-ordered polynomials using exact multi-mode CCR Wick contractions.
    pub fn mul(&self, rhs: &Self, max_degree_cap: Option<usize>) -> Self {
        let mut out = Self::zero();
        for (ma, &ca) in &self.terms {
            for (mb, &cb) in &rhs.terms {
                let prod_c = ca * cb;
                if prod_c.norm() <= 1.0e-18 {
                    continue;
                }
                // ma = c_a * d_a, mb = c_b * d_b; need to normal-order d_a * c_b mode-by-mode!
                let mut shared_modes: Vec<u16> = Vec::new();
                for &(m, _) in &ma.destroy {
                    if get_exp(&mb.create, m) > 0 {
                        shared_modes.push(m);
                    }
                }
                if shared_modes.is_empty() {
                    let c_merged = add_exponent_vec(&ma.create, &mb.create);
                    let d_merged = add_exponent_vec(&ma.destroy, &mb.destroy);
                    let m = BosonMonomial { create: c_merged, destroy: d_merged };
                    if max_degree_cap.is_none_or(|cap| m.total_degree() <= cap) {
                        out.add_term(m, prod_c);
                    }
                    continue;
                }

                type PartialMonomial = (Vec<(u16, u8)>, Vec<(u16, u8)>, f64);
                let base_c = add_exponent_vec(&ma.create, &mb.create);
                let base_d = add_exponent_vec(&ma.destroy, &mb.destroy);
                let mut partials: Vec<PartialMonomial> = vec![(base_c, base_d, 1.0)];
                for &m in &shared_modes {
                    let pa = get_exp(&ma.destroy, m);
                    let qb = get_exp(&mb.create, m);
                    let contrs = contract_single_mode(pa, qb);
                    let mut next = Vec::with_capacity(partials.len() * contrs.len());
                    for (cur_c, cur_d, cur_w) in &partials {
                        for &(new_c, new_d, w) in &contrs {
                            // Remove the old uncontracted pa/qb contribution on mode m and add residual
                            let mut nc = cur_c.clone();
                            let mut nd = cur_d.clone();
                            let drop_c = qb - new_c;
                            let drop_d = pa - new_d;
                            if drop_c > 0 {
                                for item in &mut nc {
                                    if item.0 == m {
                                        item.1 -= drop_c;
                                    }
                                }
                                nc.retain(|&(_, p)| p > 0);
                            }
                            if drop_d > 0 {
                                for item in &mut nd {
                                    if item.0 == m {
                                        item.1 -= drop_d;
                                    }
                                }
                                nd.retain(|&(_, p)| p > 0);
                            }
                            next.push((nc, nd, cur_w * w));
                        }
                    }
                    partials = next;
                }
                for (c_vec, d_vec, w) in partials {
                    let mono = BosonMonomial { create: c_vec, destroy: d_vec };
                    if max_degree_cap.is_none_or(|cap| mono.total_degree() <= cap) {
                        out.add_term(mono, prod_c.scale(w));
                    }
                }
            }
        }
        out.prune(1.0e-15);
        out
    }

    /// Exact Lie bracket commutator `[self, rhs] = self * rhs - rhs * self`.
    pub fn commutator(&self, rhs: &Self, max_degree_cap: Option<usize>) -> Self {
        let mut ab = self.mul(rhs, max_degree_cap);
        let ba = rhs.mul(self, max_degree_cap);
        ab.add_scaled(&ba, C64::new(-1.0, 0.0));
        ab.prune(1.0e-14);
        ab
    }
}

/// Request options for Deprit Lie-transform normal form extraction.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DepritRequest {
    /// Perturbative Lie transform order (`1`, `2`, or `3`, default `2`).
    #[serde(default = "default_lie_order")]
    pub lie_order: usize,
    /// Include sextic (`phi^6`) Josephson expansion terms beyond quartic (`phi^4`, default `false`).
    #[serde(default)]
    pub include_sextic: bool,
    /// Relative detuning threshold `|Delta E| / omega_ref` below which non-diagonal terms stay resonant & warn.
    #[serde(default = "default_resonance_tol")]
    pub resonance_tol: f64,
}

fn default_lie_order() -> usize {
    2
}
fn default_resonance_tol() -> f64 {
    1.0e-3
}

impl Default for DepritRequest {
    fn default() -> Self {
        Self { lie_order: default_lie_order(), include_sextic: false, resonance_tol: default_resonance_tol() }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ResonanceWarning {
    pub description: String,
    pub detuning_hz: f64,
    pub coupling_hz: f64,
}

/// Extracted Deprit Birkhoff–Gustavson normal form observables across all extended modes.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DepritNormalFormReport {
    pub n_modes: usize,
    pub lie_order: usize,
    /// Minimum-potential equilibrium extended coordinates (rad in normalized coords).
    pub equilibrium_coords: Vec<f64>,
    /// Harmonic normal-mode frequencies evaluated at the equilibrium Hessian (Hz).
    pub equilibrium_harmonic_freqs_hz: Vec<f64>,
    /// Dressed fundamental frequencies `omega_k^(01)` including 1st/2nd-order anharmonic shifts (Hz).
    pub dressed_freqs_hz: Vec<f64>,
    /// Self-Kerr anharmonicities `alpha_k = E_{2,k} - 2 E_{1,k}` (Hz; negative for transmon).
    pub self_kerr_hz: Vec<f64>,
    /// Pairwise cross-Kerr dispersive shifts `chi_{jk}` (`n_modes x n_modes`, Hz; diagonal matches `self_kerr_hz`).
    pub cross_kerr_hz: Vec<Vec<f64>>,
    pub max_nonsecular_residual_hz: f64,
    pub resonance_warnings: Vec<ResonanceWarning>,
}

/// Raises linear form `sum_k w[k] (a_k^\dagger + a_k)` (or momentum-weighted if `w_p[k]` non-zero)
/// to integer power `deg` in normal-ordered sparse polynomial form.
pub fn power_of_linear_form(w_q: &[f64], w_p: &[f64], deg: usize) -> BosonPoly {
    let n = w_q.len();
    let mut lin = BosonPoly::zero();
    for k in 0..n {
        let cq = w_q[k];
        let cp = if k < w_p.len() { w_p[k] } else { 0.0 };
        if cq.abs() > 1.0e-15 || cp.abs() > 1.0e-15 {
            // x_k = w_q * (a + a^\dagger) + w_p * i * (a^\dagger - a) = (w_q + i w_p) a^\dagger + (w_q - i w_p) a
            let c_dag = C64::new(cq, cp);
            let c_ann = C64::new(cq, -cp);
            lin.add_term(BosonMonomial { create: vec![(k as u16, 1)], destroy: Vec::new() }, c_dag);
            lin.add_term(BosonMonomial { create: Vec::new(), destroy: vec![(k as u16, 1)] }, c_ann);
        }
    }
    let mut acc = BosonPoly::zero();
    acc.add_term(BosonMonomial::identity(), C64::ONE);
    for _ in 0..deg {
        acc = acc.mul(&lin, None);
    }
    acc
}

/// Splits a Hermitian polynomial `R` into `(K_diag_and_resonant, W_generator)` satisfying
/// `[H_0, W] + R_nonres = 0`, where `H_0 = sum_k freqs[k] n_k`.
fn homological_split(
    r: &BosonPoly,
    freqs_hz: &[f64],
    resonance_tol: f64,
    warnings: &mut Vec<ResonanceWarning>,
) -> (BosonPoly, BosonPoly) {
    let freq_scale = freqs_hz.iter().map(|v| v.abs()).fold(1.0_f64, f64::max);
    let mut k_part = BosonPoly::zero();
    let mut w_gen = BosonPoly::zero();
    for (mono, &coeff) in &r.terms {
        if mono.is_diagonal() {
            k_part.add_term(mono.clone(), coeff);
            continue;
        }
        let de = mono.detuning_hz(freqs_hz);
        if de.abs() <= resonance_tol * freq_scale {
            k_part.add_term(mono.clone(), coeff);
            warnings.push(ResonanceWarning {
                description: format!("near-resonant bosonic monomial {:?}", mono),
                detuning_hz: de,
                coupling_hz: coeff.norm(),
            });
        } else {
            // [H_0, W] = Delta E * W => choose W = -R / Delta E
            w_gen.add_term(mono.clone(), coeff.scale(-1.0 / de));
        }
    }
    (k_part, w_gen)
}

/// Runs Deprit Lie-transform normal forms on pre-computed normal-mode frequencies `freqs_hz`,
/// quadratic constant offset, and perturbation orders `h1`, `h2`, `h3`.
pub fn solve_deprit_lie_normal_form(
    freqs_hz: &[f64],
    equilibrium_coords: Vec<f64>,
    h1: &BosonPoly,
    h2: &BosonPoly,
    h3: Option<&BosonPoly>,
    req: &DepritRequest,
) -> Result<DepritNormalFormReport, Error> {
    let n_modes = freqs_hz.len();
    let order = req.lie_order.clamp(1, 3);
    let max_deg = Some(8usize);
    let mut warnings = Vec::new();

    // Order 1: K_1 = P_res(H_1), W_1 = -Q_nonres(H_1) / Delta E
    let (k1, w1) = homological_split(h1, freqs_hz, req.resonance_tol, &mut warnings);

    let mut k_total = BosonPoly::zero();
    for (m, &f) in freqs_hz.iter().enumerate() {
        k_total.add_term(BosonMonomial { create: vec![(m as u16, 1)], destroy: vec![(m as u16, 1)] }, C64::new(f, 0.0));
    }
    k_total.add_scaled(&k1, C64::ONE);

    let mut w2_opt = None;
    let mut k2_opt = None;
    if order >= 2 {
        // Order 2 remainder: R_2 = H_2 + 1/2 [H_1 + K_1, W_1]
        let mut h1_plus_k1 = h1.clone();
        h1_plus_k1.add_scaled(&k1, C64::ONE);
        let comm1 = h1_plus_k1.commutator(&w1, max_deg);
        let mut r2 = h2.clone();
        r2.add_scaled(&comm1, C64::new(0.5, 0.0));
        let (k2, w2) = homological_split(&r2, freqs_hz, req.resonance_tol, &mut warnings);
        k_total.add_scaled(&k2, C64::ONE);
        k2_opt = Some(k2);
        w2_opt = Some(w2);
    }

    if order >= 3 {
        let w2 = w2_opt.as_ref().unwrap();
        let k2 = k2_opt.as_ref().unwrap();
        // Order 3 Deprit remainder: R_3 = H_3 + 1/2 [H_2 + K_2, W_1] + 1/2 [H_1 + K_1, W_2]
        // + 1/12 [[H_1 - K_1, W_1], W_1]  (symmetric BCH form)
        let mut r3 = h3.cloned().unwrap_or_else(BosonPoly::zero);
        let mut h2_plus_k2 = h2.clone();
        h2_plus_k2.add_scaled(k2, C64::ONE);
        r3.add_scaled(&h2_plus_k2.commutator(&w1, max_deg), C64::new(0.5, 0.0));

        let mut h1_plus_k1 = h1.clone();
        h1_plus_k1.add_scaled(&k1, C64::ONE);
        r3.add_scaled(&h1_plus_k1.commutator(w2, max_deg), C64::new(0.5, 0.0));

        let mut h1_minus_k1 = h1.clone();
        h1_minus_k1.add_scaled(&k1, C64::new(-1.0, 0.0));
        let nested = h1_minus_k1.commutator(&w1, max_deg).commutator(&w1, max_deg);
        r3.add_scaled(&nested, C64::new(1.0 / 12.0, 0.0));

        let (k3, _) = homological_split(&r3, freqs_hz, req.resonance_tol, &mut warnings);
        k_total.add_scaled(&k3, C64::ONE);
    }

    // Extract diagonal polynomial K(n_0, ..., n_{N-1}) to compute E(n) at 0, 1_k, 2_k, 1_j+1_k states
    let eval_k_diag = |occ: &[usize]| -> f64 {
        let mut energy = 0.0_f64;
        for (mono, &coeff) in &k_total.terms {
            if !mono.is_diagonal() {
                continue;
            }
            let mut val = 1.0_f64;
            let mut ok = true;
            for &(m, p) in &mono.create {
                let nm = occ.get(m as usize).copied().unwrap_or(0);
                let pu = p as usize;
                if nm < pu {
                    ok = false;
                    break;
                }
                val *= falling_factorial(nm, pu);
            }
            if ok {
                energy += coeff.re * val;
            }
        }
        energy
    };

    let mut occ = vec![0usize; n_modes];
    let e0 = eval_k_diag(&occ);
    let mut dressed_freqs_hz = vec![0.0_f64; n_modes];
    let mut self_kerr_hz = vec![0.0_f64; n_modes];
    let mut cross_kerr_hz = vec![vec![0.0_f64; n_modes]; n_modes];
    for j in 0..n_modes {
        occ[j] = 1;
        let e1 = eval_k_diag(&occ);
        dressed_freqs_hz[j] = e1 - e0;
        occ[j] = 2;
        let e2 = eval_k_diag(&occ);
        self_kerr_hz[j] = (e2 - e1) - (e1 - e0);
        cross_kerr_hz[j][j] = self_kerr_hz[j];
        occ[j] = 0;
    }
    for j in 0..n_modes {
        for k in (j + 1)..n_modes {
            occ[j] = 1;
            occ[k] = 1;
            let ejk = eval_k_diag(&occ);
            occ[j] = 0;
            let ek = eval_k_diag(&occ);
            occ[j] = 1;
            occ[k] = 0;
            let ej = eval_k_diag(&occ);
            occ[j] = 0;
            let chi = ejk - ej - ek + e0;
            cross_kerr_hz[j][k] = chi;
            cross_kerr_hz[k][j] = chi;
        }
    }

    let max_nonsecular_residual_hz =
        k_total.terms.iter().filter(|(m, _)| !m.is_diagonal()).map(|(_, c)| c.norm()).fold(0.0_f64, f64::max);

    Ok(DepritNormalFormReport {
        n_modes,
        lie_order: order,
        equilibrium_coords,
        equilibrium_harmonic_freqs_hz: freqs_hz.to_vec(),
        dressed_freqs_hz,
        self_kerr_hz,
        cross_kerr_hz,
        max_nonsecular_residual_hz,
        resonance_warnings: warnings,
    })
}

/// Performs Newton potential minimization, quadratic normal-mode re-diagonalization, Taylor expansion
/// around equilibrium (cubic, quartic, optional quintic/sextic), and Deprit Lie-transform normal forms
/// directly on a `TransformedCircuit`'s extended modes.
pub fn analyze_circuit_deprit(tc: &TransformedCircuit, req: &DepritRequest) -> Result<DepritNormalFormReport, Error> {
    let n_e = tc.n_extended;
    if n_e == 0 {
        return Err(Error::invalid("Deprit normal form requires at least one extended mode"));
    }

    // Damped Newton minimization of classical static potential V(phi) over R^{n_e}
    let mut phi_eq = vec![0.0_f64; n_e];
    for (a, slot) in phi_eq.iter_mut().enumerate().take(n_e) {
        let k_a = 0.5 * tc.extended_freqs_hz[a] / (tc.extended_zpf[a] * tc.extended_zpf[a]);
        *slot = -tc.extended_h_flux_hz[a] / k_a.max(1.0);
    }
    for _iter in 0..35 {
        let mut grad = vec![0.0_f64; n_e];
        let mut hess = vec![0.0_f64; n_e * n_e];
        for a in 0..n_e {
            let k_a = 0.5 * tc.extended_freqs_hz[a] / (tc.extended_zpf[a] * tc.extended_zpf[a]);
            grad[a] = k_a * phi_eq[a] + tc.extended_h_flux_hz[a];
            hess[a * n_e + a] = k_a;
        }
        for j in &tc.junctions {
            let dot: f64 = j.coeff_ext.iter().zip(&phi_eq).map(|(&c, &x)| c * x).sum();
            for &(harm, ej) in &j.harmonics {
                let hf = harm as f64;
                let arg = hf * (dot + j.phi_e_rad);
                let s = arg.sin();
                let c = arg.cos();
                for a in 0..n_e {
                    let ca = j.coeff_ext[a] * hf;
                    grad[a] += ej * ca * s;
                    for b in 0..n_e {
                        let cb = j.coeff_ext[b] * hf;
                        hess[a * n_e + b] += ej * ca * cb * c;
                    }
                }
            }
        }
        let g_norm = grad.iter().map(|g| g * g).sum::<f64>().sqrt();
        let h_scale = hess.iter().map(|v| v.abs()).fold(1.0_f64, f64::max);
        if g_norm <= 1.0e-12 * h_scale {
            break;
        }
        let (h_eigs, h_vecs) = dense_eigh(&hess, n_e).map_err(Error::from_kernel)?;
        let h_max = h_eigs.iter().map(|v| v.abs()).fold(1.0_f64, f64::max);
        let mut step = vec![0.0_f64; n_e];
        for (lam, vec) in h_eigs.iter().zip(&h_vecs) {
            let safe_lam = if *lam > 1.0e-8 * h_max { *lam } else { 1.0e-3 * h_max };
            let dot_g: f64 = vec.iter().zip(&grad).map(|(v, g)| v * g).sum();
            let c = -dot_g / safe_lam;
            for a in 0..n_e {
                step[a] += c * vec[a];
            }
        }
        let s_norm = step.iter().map(|s| s * s).sum::<f64>().sqrt();
        let damping = if s_norm > 0.5 { 0.5 / s_norm } else { 1.0 };
        for a in 0..n_e {
            phi_eq[a] += damping * step[a];
        }
    }

    // Mass-weight kinetic matrix T_a = f_a * zpf_a^2 => sqrt(2 T_a) = sqrt(2 f_a) * zpf_a
    let mut sqrt_2t = vec![0.0_f64; n_e];
    for (a, slot) in sqrt_2t.iter_mut().enumerate().take(n_e) {
        *slot = (2.0 * tc.extended_freqs_hz[a]).sqrt() * tc.extended_zpf[a];
    }
    let mut dyn_mat = vec![0.0_f64; n_e * n_e];
    for a in 0..n_e {
        dyn_mat[a * n_e + a] = tc.extended_freqs_hz[a] * tc.extended_freqs_hz[a];
    }
    for j in &tc.junctions {
        let dot: f64 = j.coeff_ext.iter().zip(&phi_eq).map(|(&c, &x)| c * x).sum();
        for &(harm, ej) in &j.harmonics {
            let hf = harm as f64;
            let c_eq = (hf * (dot + j.phi_e_rad)).cos();
            for a in 0..n_e {
                for b in 0..n_e {
                    dyn_mat[a * n_e + b] +=
                        ej * hf * hf * j.coeff_ext[a] * j.coeff_ext[b] * sqrt_2t[a] * sqrt_2t[b] * c_eq;
                }
            }
        }
    }
    let dyn_scale = dyn_mat.iter().map(|v| v.abs()).fold(1.0_f64, f64::max);
    for v in &mut dyn_mat {
        *v /= dyn_scale;
    }
    let (mut om_sq_scaled, u_vecs) = dense_eigh(&dyn_mat, n_e).map_err(Error::from_kernel)?;
    for v in &mut om_sq_scaled {
        *v *= dyn_scale;
    }

    let mut eq_freqs_hz = Vec::with_capacity(n_e);
    for (k, &lam) in om_sq_scaled.iter().enumerate() {
        if lam <= 0.0 || !lam.is_finite() {
            return Err(Error::invalid(format!(
                "Deprit quadratic expansion has unstable/non-positive normal mode {k} (omega^2={lam:.3e})"
            )));
        }
        eq_freqs_hz.push(lam.sqrt());
    }

    // Normal mode transformation for flux shift: delta phi_a = sqrt(2 f_a) * zpf_a * sum_k U[k][a] * (a_k + a_k^\dagger) / sqrt(2 * omega_k)
    // Wait: exact canonical x_k = sqrt(1 / (2 omega_k)) (a_k + a_k^\dagger) so H_0 = sum_k omega_k a_k^\dagger a_k!
    let mut h1 = BosonPoly::zero();
    let mut h2 = BosonPoly::zero();
    let empty_p = vec![0.0_f64; n_e];

    for j in &tc.junctions {
        let dot: f64 = j.coeff_ext.iter().zip(&phi_eq).map(|(&c, &x)| c * x).sum();
        for &(harm, ej) in &j.harmonics {
            let hf = harm as f64;
            let arg = hf * (dot + j.phi_e_rad);
            let s_eq = arg.sin();
            let c_eq = arg.cos();
            let mut w_k = vec![0.0_f64; n_e];
            for k in 0..n_e {
                let mut sum_a = 0.0_f64;
                for a in 0..n_e {
                    sum_a += j.coeff_ext[a] * sqrt_2t[a] * u_vecs[k][a];
                }
                w_k[k] = hf * sum_a / (2.0 * eq_freqs_hz[k]).sqrt();
            }

            // Taylor expand -E_J * cos(arg + theta):
            // degree 3 (cubic): +(E_J * sin(arg) / 6) * theta^3  -> odd nonlinearity enters H_1 (so [H_1, S_1] shifts H_2)
            // degree 4 (quartic): -(E_J * cos(arg) / 24) * theta^4 -> main Kerr term!
            if (ej * s_eq).abs() > 1.0e-12 * ej {
                let p3 = power_of_linear_form(&w_k, &empty_p, 3);
                h1.add_scaled(&p3, C64::new(-ej * s_eq / 6.0, 0.0));
                if req.include_sextic {
                    let p5 = power_of_linear_form(&w_k, &empty_p, 5);
                    h2.add_scaled(&p5, C64::new(ej * s_eq / 120.0, 0.0));
                }
            }
            if (ej * c_eq).abs() > 1.0e-12 * ej {
                let p4 = power_of_linear_form(&w_k, &empty_p, 4);
                h1.add_scaled(&p4, C64::new(-ej * c_eq / 24.0, 0.0));
                if req.include_sextic {
                    let p6 = power_of_linear_form(&w_k, &empty_p, 6);
                    h2.add_scaled(&p6, C64::new(ej * c_eq / 720.0, 0.0));
                }
            }
        }
    }

    solve_deprit_lie_normal_form(&eq_freqs_hz, phi_eq, &h1, &h2, None, req)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn single_mode_quartic_kerr_matches_second_order_perturbation() {
        // H = w0 a^\dagger a - (ec / 12) * (a + a^\dagger)^4
        let w0 = 5.0e9_f64;
        let ec = 0.25e9_f64;
        let phi = power_of_linear_form(&[1.0], &[], 4);
        let mut h1 = BosonPoly::zero();
        h1.add_scaled(&phi, C64::new(-ec / 12.0, 0.0));
        let rep =
            solve_deprit_lie_normal_form(&[w0], vec![0.0], &h1, &BosonPoly::zero(), None, &DepritRequest::default())
                .unwrap();
        // Analytical 2nd-order perturbation of H = w0 a^\dagger a - (E_C/12)(a + a^\dagger)^4:
        // alpha^(1) = -E_C, alpha^(2) = -(17/4) E_C^2 / w0 (4-photon -36 eps^2/w0 + 2-photon -576 eps^2/w0)
        let alpha_exact_2nd = -ec - (17.0 / 4.0) * ec * ec / w0;
        assert!(
            (rep.self_kerr_hz[0] - alpha_exact_2nd).abs() < 1.0,
            "2nd-order Deprit Kerr mismatch: got {}, expected {alpha_exact_2nd}",
            rep.self_kerr_hz[0]
        );
        let rep1 = solve_deprit_lie_normal_form(
            &[w0],
            vec![0.0],
            &h1,
            &BosonPoly::zero(),
            None,
            &DepritRequest { lie_order: 1, ..Default::default() },
        )
        .unwrap();
        assert!((rep1.self_kerr_hz[0] - (-ec)).abs() < 1.0);
        assert!(rep.max_nonsecular_residual_hz < 1.0e-6);
    }

    #[test]
    fn twenty_mode_weakly_anharmonic_chain_runs_fast_without_hilbert_explosion() {
        let n = 20usize;
        let freqs: Vec<f64> = (0..n).map(|i| 4.5e9 + (i as f64) * 0.17e9).collect();
        let mut h1 = BosonPoly::zero();
        for i in 0..n {
            let mut w = vec![0.0; n];
            w[i] = 1.0;
            if i + 1 < n {
                w[i + 1] = 0.08;
            }
            let p4 = power_of_linear_form(&w, &[], 4);
            h1.add_scaled(&p4, C64::new(-0.18e9 / 12.0, 0.0));
        }
        let rep = solve_deprit_lie_normal_form(
            &freqs,
            vec![0.0; n],
            &h1,
            &BosonPoly::zero(),
            None,
            &DepritRequest { lie_order: 2, include_sextic: false, resonance_tol: 1.0e-4 },
        )
        .unwrap();
        assert_eq!(rep.n_modes, 20);
        assert!(rep.self_kerr_hz.iter().all(|&a| a < -1.0e8 && a > -3.0e8));
        assert!(rep.cross_kerr_hz[0][1].abs() > 1.0e5);
        assert!(rep.cross_kerr_hz[0][19].abs() < 1.0);
    }
}
