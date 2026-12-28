// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Split-term dispersive and radiative Quasinormal Mode (QNM) solver for 3D Maxwell cavities and
//! open resonators (`e^{+j \omega t}` time convention, ADR 0154).
//!
//! Assembles the frequency-dependent Maxwell system directly in split-term nonlinear eigenproblem form:
//!
//! ```text
//!   T(ω) x = [ K(ω) - (ω / c_0)^2 M(ω) ] x = 0
//! ```
//!
//! separating:
//! * static non-dispersive domains (`K_phys`, `M_static`),
//! * per-domain analytical Drude, Lorentz, and Sellmeier oscillator permittivities (`M_dom`), and
//! * frequency-dependent rational PML coordinate stretching `s_u(ω) = κ_u - j (ω_0 / ω) ψ_u`
//!   (closed-form 3-axis splitting for uniform Cartesian PMLs and circle-DFT Taylor expansion for
//!   graded/curvilinear/dispersive PMLs).
//!
//! The zero-frequency curl-curl gradient nullspace `E = ∇φ` is eliminated across inhomogeneous
//! dispersive media (`Re(ε_r) < 0` or `> 0`) and rational PMLs by augmenting `T(ω)` with
//! [`femcore::linalg::nleigs::curl_curl_saddle_point_nep`], solved via compact TOAR-NLEIGS.
//! Converged eigenmodes are normalized using the **unconjugated** Sauvan/Lalanne bilinear reaction
//! form:
//!
//! ```text
//!   N_m = -(1 / (ω_m μ_0)) y_m^T T'(ω_m) x_m,
//!   Ṽ_eff = N_m / (2 ε_0 ε_{r,uu}(r_0, ω_m) (E_m(r_0) · u)^2),
//!   F_P = (3 / (4π^2)) (λ_0 / n_b)^3 Re(Q / Ṽ_eff),   Q = Re(f̃) / (2 Im(f̃)).
//! ```

use crate::cavity::{
    assemble_static_multi, basis3_keyed, build_cavity_gradient_system, ned_relations, safe_curved_jacobian,
    vertex_keys, Ned3, CURVED_QUAD_DEGREE,
};
use crate::diag::EmsDiag;
use crate::ibc::{EPS0, MU0};
use crate::mixed_ops::{c3_dot_rr, complex_eps_c3, EmPmlTable, MixedCellMaterials, C3};
use crate::modes::C0;
use crate::problem::{symmetry_facet_flags, Problem, Study};
use femcore::fem::{geometry, quad_rule, quad_rule_collapsed, CurvedTet};
use femcore::fields::{local_bary, node_average, CellFields};
use femcore::linalg::contour::Ellipse;
use femcore::linalg::csr::{c, CCsr, C};
use femcore::linalg::direct::{Definiteness, ShiftedFactorization, ShiftedSolver};
use femcore::linalg::nep::{NepTerm, NonlinearEigenProblem};
use femcore::linalg::nleigs::{curl_curl_saddle_point_nep, nleigs, NleigsOptions, SaddleMassTerm};
use femcore::linalg::scalar::Scalar as LinScalar;
use femcore::linalg::vecops::{dotu, norm2};
use femcore::material::optics::{Axes, AxisModel, Dispersion, Optical};
use femcore::material::{self};
use femcore::periodic::Reduction;
use femcore::props::{CellProp, CellRef, PmlCoord, PmlDir, PmlProfile, PmlStabilization};
use nyx_physics::{Discretisation, Field, FieldFrame, Scalar, Solution, SolveResult};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::time::Instant;

/// Configuration for the split-term dispersive Maxwell QNM eigensolver.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DispersiveQnmConfig {
    /// Fractional search radius `Δω / ω_0` of the complex ellipse centered at `ω_0 = 2π f_search`.
    pub radius_frac: f64,
    /// Optional probe location `[x, y, z]` (m) for `V_eff` and `F_P` evaluation (`None` uses peak `|E|`).
    pub probe: Option<[f64; 3]>,
    /// Optional unit dipole polarization vector `u` (`None` aligns with the dominant field direction at `probe`).
    pub dipole: Option<[f64; 3]>,
    /// Oversampling count added to `n_modes` inside TOAR-NLEIGS.
    pub nev_extra: usize,
    /// Polish accepted nonlinear eigenpairs by residual inverse iteration.
    pub polish: bool,
    /// Enable frequency-dependent rational PML coordinate stretching `s_u(ω) = κ_u - j (ω_0 / ω) ψ_u`.
    pub rational_pml: bool,
    /// Target relative residual and rational interpolation tolerance for TOAR-NLEIGS.
    pub nleigs_tol: f64,
}

impl Default for DispersiveQnmConfig {
    fn default() -> Self {
        Self {
            radius_frac: 0.25,
            probe: None,
            dipole: None,
            nev_extra: 6,
            polish: true,
            rational_pml: true,
            nleigs_tol: 1e-11,
        }
    }
}

/// Analytic complex permittivity dispersion model under the `e^{+jωt}` time convention.
#[derive(Clone, Debug, PartialEq)]
pub enum DomainDispersion {
    /// Constant complex relative permittivity `ε' - j ε''` (`ε'' > 0` for passive loss).
    Constant(C),
    /// Drude and/or Lorentz oscillator permittivity in rad/s:
    /// `ε(ω) = ε_∞ - f_0 ω_p^2 / (ω^2 - j γ_0 ω) + Σ_k f_k ω_p^2 / (ω_{0,k}^2 - ω^2 + j γ_k ω)`.
    DrudeLorentz { eps_inf: f64, plasma: f64, drude: Option<[f64; 2]>, lorentz: Vec<[f64; 3]> },
    /// Sellmeier permittivity converted to angular frequency:
    /// `ε(ω) = a + Σ_i b_i ω_{s,i}^2 / (ω_{s,i}^2 - ω^2)`, `ω_{s,i} = 2π c_0 / √c_{m2,i}`.
    Sellmeier { a: f64, b: Vec<f64>, c_m2: Vec<f64> },
    /// Wideband causal Djordjevic-Sarkar dielectric dispersion under `exp(+i ω t)`:
    /// `ε(ω) = ε_ref + K_ds * (ln((ω_2 + i ω) / (ω_1 + i ω)) - L_ref)`.
    DjordjevicSarkar { eps_ref: f64, k_ds: f64, omega1: f64, omega2: f64, log_term_ref: f64 },
    /// Multi-pole Debye relaxation model under `exp(+i ω t)`:
    /// `ε(ω) = ε_∞ + Σ_k Δε_k / (1 + i ω τ_k)`.
    Debye { eps_inf: C, poles: Vec<[f64; 2]> },
    /// Three orthogonal principal crystal dispersions rotated to the wafer frame via `euler_deg`.
    AnisotropicAxes { axes: [Box<DomainDispersion>; 3], euler_deg: [f64; 3] },
}

impl DomainDispersion {
    /// Converts a causal library `[dielectric]` (`"djordjevic_sarkar"` or `"debye"`) specification
    /// to an analytic [`DomainDispersion`] model when frequency-dependent.
    pub fn from_dielectric(
        d: &material::Dielectric,
        euler_deg: [f64; 3],
        temperature_k: Option<f64>,
        e_field_v_per_m: Option<f64>,
        prefer_free: bool,
    ) -> Option<Self> {
        if !d.is_frequency_dependent() {
            return None;
        }
        let ((re_c0, _im_loss_c0), _) =
            d.complex_permittivity_checked(None, temperature_k, e_field_v_per_m, prefer_free)?;
        let model = d.model.as_deref().unwrap_or(if !d.debye_poles.is_empty() { "debye" } else { "constant" });
        let mut axes_disp: Vec<Self> = Vec::with_capacity(3);
        match model {
            "djordjevic_sarkar" => {
                let f_ref = d.loss_ref_freq.unwrap_or(1.0e9).max(1.0);
                let f_lo = d.f_low.unwrap_or(1.0e3).max(1e-6);
                let f_hi = d.f_high.unwrap_or(1.0e12).max(f_lo * 1.01);
                let w_ref = 2.0 * PI * f_ref;
                let omega1 = 2.0 * PI * f_lo;
                let omega2 = 2.0 * PI * f_hi;
                let den = ((w_ref / omega1).atan() - (w_ref / omega2).atan()).max(1e-18);
                let log_term_ref = 0.5 * ((omega2 * omega2 + w_ref * w_ref) / (omega1 * omega1 + w_ref * w_ref)).ln();
                // Evaluate constant reference point via checked helper at f_ref for base_re + static tan_d loss_ref.
                let ((base_re_at_ref, loss_at_ref), _) =
                    d.complex_permittivity_checked(Some(f_ref), temperature_k, e_field_v_per_m, prefer_free)?;
                let atan_ref = ((w_ref / omega1).atan() - (w_ref / omega2).atan()).max(1e-18);
                for a in 0..3 {
                    let eps_ref = base_re_at_ref[a][a];
                    let k_ds = loss_at_ref[a][a] / atan_ref;
                    let _ = den;
                    axes_disp.push(Self::DjordjevicSarkar { eps_ref, k_ds, omega1, omega2, log_term_ref });
                }
            }
            "debye" => {
                let d_sum: f64 = d.debye_poles.iter().map(|&[de, _]| de).sum();
                let eps_inf_mat = d.eps_inf.as_ref().map(material::TensorProp::matrix).unwrap_or_else(|| {
                    let mut m = re_c0;
                    for (i, row) in m.iter_mut().enumerate() {
                        row[i] = (row[i] - d_sum).max(1.0);
                    }
                    m
                });
                let ((_, loss_base), _) =
                    d.complex_permittivity_checked(Some(0.0), temperature_k, e_field_v_per_m, prefer_free)?;
                for a in 0..3 {
                    axes_disp.push(Self::Debye {
                        eps_inf: c(eps_inf_mat[a][a], -loss_base[a][a]),
                        poles: d.debye_poles.clone(),
                    });
                }
            }
            _ => return None,
        }
        if axes_disp[0] == axes_disp[1] && axes_disp[1] == axes_disp[2] {
            Some(axes_disp.into_iter().next().unwrap())
        } else {
            let [d0, d1, d2]: [Self; 3] = axes_disp.try_into().ok()?;
            Some(Self::AnisotropicAxes { axes: [Box::new(d0), Box::new(d1), Box::new(d2)], euler_deg })
        }
    }

    /// Converts a library `[optical]` specification to an analytic QNM dispersion model when supported.
    pub fn from_optical(opt: &Optical, euler_deg: [f64; 3]) -> Option<Self> {
        let cvt_axis = |ax: &AxisModel| -> Option<Self> {
            match &ax.dispersion {
                Dispersion::Constant { n, k } => Some(Self::Constant(c(n * n - k * k, -2.0 * n * k))),
                Dispersion::Oscillators { eps_inf, plasma, drude, lorentz, .. } => Some(Self::DrudeLorentz {
                    eps_inf: *eps_inf,
                    plasma: *plasma,
                    drude: *drude,
                    lorentz: lorentz.clone(),
                }),
                Dispersion::Sellmeier { a, b, c: c_vals } => {
                    let s2 = opt.unit_m * opt.unit_m;
                    Some(Self::Sellmeier { a: *a, b: b.clone(), c_m2: c_vals.iter().map(|&ci| ci * s2).collect() })
                }
                _ => None,
            }
        };
        let is_dispersive_model = |ax: &AxisModel| -> bool {
            matches!(ax.dispersion, Dispersion::Oscillators { .. } | Dispersion::Sellmeier { .. })
        };
        match &opt.axes {
            Axes::Isotropic(ax) => is_dispersive_model(ax).then(|| cvt_axis(ax)).flatten(),
            Axes::Uniaxial { ordinary, extraordinary } => {
                if !is_dispersive_model(ordinary) && !is_dispersive_model(extraordinary) {
                    return None;
                }
                let o = cvt_axis(ordinary)?;
                let e = cvt_axis(extraordinary)?;
                Some(Self::AnisotropicAxes { axes: [Box::new(o.clone()), Box::new(o), Box::new(e)], euler_deg })
            }
            Axes::Biaxial([ax, ay, az]) => {
                if !is_dispersive_model(ax) && !is_dispersive_model(ay) && !is_dispersive_model(az) {
                    return None;
                }
                Some(Self::AnisotropicAxes {
                    axes: [Box::new(cvt_axis(ax)?), Box::new(cvt_axis(ay)?), Box::new(cvt_axis(az)?)],
                    euler_deg,
                })
            }
        }
    }

    /// Evaluates complex scalar `ε_r(ω)` (for `AnisotropicAxes`, returns the mean diagonal trace).
    pub fn eval_scalar(&self, omega: C) -> C {
        match self {
            Self::Constant(v) => *v,
            Self::DrudeLorentz { eps_inf, plasma, drude, lorentz } => {
                let j = c(0.0, 1.0);
                let wp2 = plasma * plasma;
                let mut eps = c(*eps_inf, 0.0);
                if let Some([f0, g0]) = drude {
                    let denom = omega * omega - j * (omega * *g0);
                    eps -= c(f0 * wp2, 0.0) / denom;
                }
                for &[f, w0, g] in lorentz {
                    let denom = c(w0 * w0, 0.0) - omega * omega + j * (omega * g);
                    eps += c(f * wp2, 0.0) / denom;
                }
                eps
            }
            Self::Sellmeier { a, b, c_m2 } => {
                let twopi_c = 2.0 * PI * C0;
                let w2 = omega * omega;
                let mut eps = c(*a, 0.0);
                for (&bi, &ci) in b.iter().zip(c_m2) {
                    if ci > 0.0 {
                        let ws2 = (twopi_c * twopi_c) / ci;
                        eps += c(bi * ws2, 0.0) / (c(ws2, 0.0) - w2);
                    } else if ci == 0.0 {
                        eps += c(bi, 0.0);
                    }
                }
                eps
            }
            Self::DjordjevicSarkar { eps_ref, k_ds, omega1, omega2, log_term_ref } => {
                let z1 = c(*omega1, 0.0) + c(0.0, 1.0) * omega;
                let z2 = c(*omega2, 0.0) + c(0.0, 1.0) * omega;
                c(*eps_ref, 0.0) + ((z2 / z1).ln() - c(*log_term_ref, 0.0)).scale(*k_ds)
            }
            Self::Debye { eps_inf, poles } => {
                let j = c(0.0, 1.0);
                let mut eps = *eps_inf;
                for &[de, tau] in poles {
                    eps += c(de, 0.0) / (c(1.0, 0.0) + j * omega.scale(tau));
                }
                eps
            }
            Self::AnisotropicAxes { axes, .. } => {
                (axes[0].eval_scalar(omega) + axes[1].eval_scalar(omega) + axes[2].eval_scalar(omega)).scale(1.0 / 3.0)
            }
        }
    }

    /// Evaluates analytic frequency derivative `dε_r / dω` at complex `ω`.
    pub fn deriv_scalar(&self, omega: C) -> C {
        match self {
            Self::Constant(_) => c(0.0, 0.0),
            Self::DrudeLorentz { plasma, drude, lorentz, .. } => {
                let j = c(0.0, 1.0);
                let wp2 = plasma * plasma;
                let mut deps = c(0.0, 0.0);
                if let Some([f0, g0]) = drude {
                    let q = omega * omega - j * (omega * *g0);
                    let dq = omega.scale(2.0) - j * *g0;
                    deps += (dq * (f0 * wp2)) / (q * q);
                }
                for &[f, w0, g] in lorentz {
                    let dd = c(w0 * w0, 0.0) - omega * omega + j * (omega * g);
                    let ddd = omega.scale(2.0) - j * g;
                    deps += (ddd * (f * wp2)) / (dd * dd);
                }
                deps
            }
            Self::Sellmeier { b, c_m2, .. } => {
                let twopi_c = 2.0 * PI * C0;
                let w2 = omega * omega;
                let mut deps = c(0.0, 0.0);
                for (&bi, &ci) in b.iter().zip(c_m2) {
                    if ci > 0.0 {
                        let ws2 = (twopi_c * twopi_c) / ci;
                        let den = c(ws2, 0.0) - w2;
                        deps += (omega.scale(2.0 * bi * ws2)) / (den * den);
                    }
                }
                deps
            }
            Self::DjordjevicSarkar { k_ds, omega1, omega2, .. } => {
                let z1 = c(*omega1, 0.0) + c(0.0, 1.0) * omega;
                let z2 = c(*omega2, 0.0) + c(0.0, 1.0) * omega;
                c(0.0, *k_ds) * (c(1.0, 0.0) / z2 - c(1.0, 0.0) / z1)
            }
            Self::Debye { poles, .. } => {
                let j = c(0.0, 1.0);
                let mut deps = c(0.0, 0.0);
                for &[de, tau] in poles {
                    let den = c(1.0, 0.0) + j * omega.scale(tau);
                    deps += c(0.0, -de * tau) / (den * den);
                }
                deps
            }
            Self::AnisotropicAxes { axes, .. } => {
                (axes[0].deriv_scalar(omega) + axes[1].deriv_scalar(omega) + axes[2].deriv_scalar(omega))
                    .scale(1.0 / 3.0)
            }
        }
    }

    /// Evaluates analytic second frequency derivative `d^2 ε_r / dω^2` at complex `ω`.
    pub fn d2eval_scalar(&self, omega: C) -> C {
        match self {
            Self::Constant(_) => c(0.0, 0.0),
            Self::DrudeLorentz { plasma, drude, lorentz, .. } => {
                let j = c(0.0, 1.0);
                let wp2 = plasma * plasma;
                let mut d2 = c(0.0, 0.0);
                if let Some([f0, g0]) = drude {
                    let q = omega * omega - j * omega.scale(*g0);
                    let dq = omega.scale(2.0) - j * *g0;
                    // d/dw [ (dq * f0*wp2) / q^2 ] = f0*wp2 * (2*q - 2*dq^2) / q^3
                    d2 += ((q.scale(2.0) - dq * dq.scale(2.0)) / (q * q * q)).scale(f0 * wp2);
                }
                for &[f, w0, g] in lorentz {
                    let dd = c(w0 * w0, 0.0) - omega * omega + j * omega.scale(g);
                    let ddd = omega.scale(2.0) - j * g;
                    d2 += ((dd.scale(2.0) + ddd * ddd.scale(2.0)) / (dd * dd * dd)).scale(f * wp2);
                }
                d2
            }
            Self::Sellmeier { b, c_m2, .. } => {
                let twopi_c = 2.0 * PI * C0;
                let w2 = omega * omega;
                let mut d2 = c(0.0, 0.0);
                for (&bi, &ci) in b.iter().zip(c_m2) {
                    if ci > 0.0 {
                        let ws2 = (twopi_c * twopi_c) / ci;
                        let den = c(ws2, 0.0) - w2;
                        d2 += ((c(ws2, 0.0) + w2.scale(3.0)) / (den * den * den)).scale(2.0 * bi * ws2);
                    }
                }
                d2
            }
            Self::DjordjevicSarkar { k_ds, omega1, omega2, .. } => {
                let z1 = c(*omega1, 0.0) + c(0.0, 1.0) * omega;
                let z2 = c(*omega2, 0.0) + c(0.0, 1.0) * omega;
                c(*k_ds, 0.0) * (c(1.0, 0.0) / (z2 * z2) - c(1.0, 0.0) / (z1 * z1))
            }
            Self::Debye { poles, .. } => {
                let j = c(0.0, 1.0);
                let mut d2 = c(0.0, 0.0);
                for &[de, tau] in poles {
                    let den = c(1.0, 0.0) + j * omega.scale(tau);
                    d2 += c(-2.0 * de * tau * tau, 0.0) / (den * den * den);
                }
                d2
            }
            Self::AnisotropicAxes { axes, .. } => {
                (axes[0].d2eval_scalar(omega) + axes[1].d2eval_scalar(omega) + axes[2].d2eval_scalar(omega))
                    .scale(1.0 / 3.0)
            }
        }
    }

    /// Evaluates the full global-frame `3x3` complex permittivity tensor `ε_r(ω)`.
    pub fn eval_tensor(&self, omega: C) -> C3 {
        match self {
            Self::AnisotropicAxes { axes, euler_deg } => {
                let r = material::rotation(*euler_deg);
                let d = [axes[0].eval_scalar(omega), axes[1].eval_scalar(omega), axes[2].eval_scalar(omega)];
                rotate_c3_diag(&d, &r)
            }
            other => {
                let v = other.eval_scalar(omega);
                let z = c(0.0, 0.0);
                [[v, z, z], [z, v, z], [z, z, v]]
            }
        }
    }

    /// Evaluates the global-frame derivative tensor `dε_r / dω`.
    pub fn deriv_tensor(&self, omega: C) -> C3 {
        match self {
            Self::AnisotropicAxes { axes, euler_deg } => {
                let r = material::rotation(*euler_deg);
                let d = [axes[0].deriv_scalar(omega), axes[1].deriv_scalar(omega), axes[2].deriv_scalar(omega)];
                rotate_c3_diag(&d, &r)
            }
            other => {
                let v = other.deriv_scalar(omega);
                let z = c(0.0, 0.0);
                [[v, z, z], [z, v, z], [z, z, v]]
            }
        }
    }

    /// Returns all analytical pole singularities of this dispersion model in the complex `ω` plane.
    pub fn poles(&self) -> Vec<C> {
        let mut out = Vec::new();
        match self {
            Self::Constant(_) => {}
            Self::DrudeLorentz { plasma, drude, lorentz, .. } => {
                if *plasma == 0.0 {
                    return out;
                }
                if let Some([f0, g0]) = drude {
                    if *f0 != 0.0 {
                        out.push(c(0.0, 0.0));
                        out.push(c(0.0, *g0));
                    }
                }
                for &[f, w0, g] in lorentz {
                    if f != 0.0 {
                        // w0^2 - w^2 + j*g*w = 0  <=>  w = (j*g +- sqrt(4*w0^2 - g^2)) / 2
                        let disc = c(4.0 * w0 * w0 - g * g, 0.0).sqrt();
                        out.push((c(0.0, g) + disc).scale(0.5));
                        out.push((c(0.0, g) - disc).scale(0.5));
                    }
                }
            }
            Self::Sellmeier { b, c_m2, .. } => {
                let twopi_c = 2.0 * PI * C0;
                for (&bi, &ci) in b.iter().zip(c_m2) {
                    if bi != 0.0 && ci > 0.0 {
                        let ws = twopi_c / ci.sqrt();
                        out.push(c(ws, 0.0));
                        out.push(c(-ws, 0.0));
                    }
                }
            }
            Self::DjordjevicSarkar { omega1, omega2, .. } => {
                out.push(c(0.0, *omega1));
                out.push(c(0.0, *omega2));
            }
            Self::Debye { poles, .. } => {
                for &[de, tau] in poles {
                    if de != 0.0 && tau > 0.0 {
                        out.push(c(0.0, 1.0 / tau));
                    }
                }
            }
            Self::AnisotropicAxes { axes, .. } => {
                for ax in axes {
                    out.extend(ax.poles());
                }
            }
        }
        out
    }
}

fn rotate_c3_diag(diag: &[C; 3], rot: &material::M3) -> C3 {
    let mut out = [[c(0.0, 0.0); 3]; 3];
    for a in 0..3 {
        for b in 0..3 {
            let mut sum = c(0.0, 0.0);
            for k in 0..3 {
                sum += diag[k] * (rot[a][k] * rot[b][k]);
            }
            out[a][b] = sum;
        }
    }
    out
}

/// Derivative term `f'(ω) A` paired with [`NonlinearEigenProblem`] for exact unconjugated Sauvan/Lalanne
/// normalization `y^T T'(ω_m) x`.
pub struct NepDerivTerm {
    pub matrix: CCsr,
    pub df: Box<dyn Fn(C) -> C>,
}

/// Per-mode QNM summary metrics produced by [`solve_dispersive_qnm_modes`].
#[derive(Clone, Debug, PartialEq)]
pub struct QnmModeMetrics {
    pub freq_hz: C,
    pub omega: C,
    /// Signed quality factor `Re(f̃) / (2 Im(f̃))` (`e^{+jωt}`: positive = passive loss/radiation, negative = gain).
    pub q_signed: f64,
    /// True when `Im(f̃) < -1e-10 · max(|Re(f̃)|, 1)`.
    pub amplifying: bool,
    /// Unconjugated Sauvan/Lalanne normalization integral `-y^T T'(ω_m) x / (ω_m μ_0)`.
    pub norm_sauvan: C,
    /// Complex effective mode volume `Ṽ_eff` in `m^3`.
    pub v_eff: C,
    /// Purcell factor `F_P = (3 / (4π^2)) (λ_0 / n_b)^3 Re(Q / Ṽ_eff)`.
    pub purcell_fp: f64,
    pub probe_point: [f64; 3],
    pub dipole: [f64; 3],
    pub nonlinear_residual: f64,
}

/// Assembled split-term dispersive Maxwell QNM system ready for TOAR-NLEIGS.
pub struct DispersiveQnmAssembly {
    pub config: DispersiveQnmConfig,
    pub order: usize,
    pub n: usize,
    pub nred: usize,
    pub ned: Ned3,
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
    pub f_search: f64,
    pub pml_cells: Vec<bool>,
    pub eps_static_re: CellProp<material::M3>,
    pub eps_static_im: CellProp<material::M3>,
    pub domain_dispersions: BTreeMap<i32, DomainDispersion>,
    pub mur_phys: CellProp<f64>,
    pub mu_inv: CellProp<C3>,
    pub is_non_symmetric: bool,
    pub y_periodic_ky: Option<f64>,
    pub cell_has_sheet: bool,
}

/// Output of [`solve_dispersive_qnm_modes`] prior to field/scalar export.
pub struct DispersiveQnmSolve {
    pub modes: Vec<QnmModeMetrics>,
    pub vectors: Vec<Vec<C>>,
    pub degree: usize,
    pub interpolation_error: f64,
    pub basis_rank: usize,
    pub matvecs: usize,
    pub restarts: usize,
}

/// Helper to assemble a reduced Nédélec matrix over a subset of cells `predicate(ci)` with custom
/// per-cell `(eps_ci, mu_inv_ci)` evaluated via `which` (`0 = curl-curl`, `1 = mass`).
pub(crate) fn assemble_cell_subset_red(
    mesh: &Discretisation,
    ned: &Ned3,
    pmat: &CCsr,
    which: usize,
    eps_fn: &(dyn Fn(usize) -> C3 + Sync),
    mu_inv_fn: &(dyn Fn(usize) -> C3 + Sync),
    include_cell: &(dyn Fn(usize) -> bool + Sync),
) -> CCsr {
    let geo = geometry(mesh);
    let quad = quad_rule(3, 4);
    let curved_cell: Vec<bool> = (0..mesh.n_cells()).map(|ci| mesh.cell_is_curved(ci)).collect();
    let cquad = quad_rule_collapsed(if mesh.has_qp() { 8 } else { CURVED_QUAD_DEGREE });
    let nb = ned.nb();
    let n = ned.n_dofs();
    let nc = mesh.n_cells();
    let [full] = assemble_static_multi::<1, _, _, _, _, _>(
        n,
        nc,
        nb,
        |ci| ned.cell_dofs(ci),
        include_cell,
        || (Vec::new(), Vec::new()),
        |ci, mats, (w, cu)| {
            let gid = ned.key_pairs(mesh, ci);
            let mut gs = [[0.0; 3]; 4];
            for b in 0..4 {
                for k in 0..3 {
                    gs[b][k] = geo.g[ci * 12 + b * 3 + k];
                }
            }
            let ep = eps_fn(ci);
            let mui = mu_inv_fn(ci);
            let [ke] = mats;
            if curved_cell[ci] {
                let nodes10 = mesh.cell_geometry_nodes(ci);
                let ct = CurvedTet::new(nodes10);
                for q in 0..cquad.w.len() {
                    let lam = [cquad.lam[q][0], cquad.lam[q][1], cquad.lam[q][2], cquad.lam[q][3]];
                    let (gq, det) = ct.jacobian(&lam);
                    basis3_keyed(ned.order, &lam, &gq, &gid, w, cu);
                    let wq = cquad.w[q] * det.abs() / 6.0;
                    add_maxwell_pt(which, nb, ke, w, cu, wq, &ep, &mui);
                }
            } else {
                for q in 0..quad.w.len() {
                    let lam = [quad.lam[q][0], quad.lam[q][1], quad.lam[q][2], quad.lam[q][3]];
                    basis3_keyed(ned.order, &lam, &gs, &gid, w, cu);
                    let wq = quad.w[q] * geo.vol[ci];
                    add_maxwell_pt(which, nb, ke, w, cu, wq, &ep, &mui);
                }
            }
        },
    );
    femcore::periodic::congruence(pmat, &full)
}

#[inline]
fn add_maxwell_pt(which: usize, nb: usize, ke: &mut [C], w: &[[f64; 3]], cu: &[[f64; 3]], wq: f64, ep: &C3, mui: &C3) {
    crate::mixed_ops::add_maxwell_point_c3(which, nb, ke, w, cu, wq, ep, mui);
}

pub(crate) fn ccsr_max_abs(a: &CCsr) -> f64 {
    a.values().iter().fold(0.0f64, |m, v| m.max(v.norm()))
}

fn assemble_pml_at_freq_scale(
    mesh: &Discretisation,
    ned: &Ned3,
    pmat: &CCsr,
    pml: &EmPmlTable,
    eps_0_fn: &(dyn Fn(usize) -> C3 + Sync),
    mu_inv_0: CellRef<'_, C3>,
    freq_scale: C,
) -> (CCsr, CCsr) {
    let geo = geometry(mesh);
    let quad = quad_rule(3, 4);
    let curved_cell: Vec<bool> = (0..mesh.n_cells()).map(|ci| mesh.cell_is_curved(ci)).collect();
    let has_curved = curved_cell.iter().enumerate().any(|(ci, &c)| c && pml.is_pml(ci));
    let cquad = has_curved.then(|| quad_rule_collapsed(if mesh.has_qp() { 8 } else { CURVED_QUAD_DEGREE }));
    let cshape2: Vec<(Vec<f64>, Vec<f64>)> = cquad
        .as_ref()
        .map(|cq| cq.lam.iter().map(|l| femcore::fem::shape(&[l[0], l[1], l[2], l[3]], 2)).collect())
        .unwrap_or_default();
    let nb = ned.nb();
    let n = ned.n_dofs();
    let nc = mesh.n_cells();
    let [k_full, m_full] = assemble_static_multi::<2, _, _, _, _, _>(
        n,
        nc,
        nb,
        |ci| ned.cell_dofs(ci),
        |ci| pml.is_pml(ci),
        || (Vec::new(), Vec::new()),
        |ci, mats, (w, cu)| {
            let gid = ned.key_pairs(mesh, ci);
            let mut gs = [[0.0; 3]; 4];
            for b in 0..4 {
                for k in 0..3 {
                    gs[b][k] = geo.g[ci * 12 + b * 3 + k];
                }
            }
            let eps0 = eps_0_fn(ci);
            let mui0 = *mu_inv_0.get_cell(&mesh.cell_labels, ci);
            let [ke_k, ke_m] = mats;
            if curved_cell[ci] {
                let cq = cquad.as_ref().expect("has_curved implies cquad");
                let nodes10 = mesh.cell_geometry_nodes(ci);
                let ct = CurvedTet::new(nodes10);
                for q in 0..cq.w.len() {
                    let lam = [cq.lam[q][0], cq.lam[q][1], cq.lam[q][2], cq.lam[q][3]];
                    let (gq, det) = ct.jacobian(&lam);
                    basis3_keyed(ned.order, &lam, &gq, &gid, w, cu);
                    let wq = cq.w[q] * det.abs() / 6.0;
                    let nv10 = &cshape2[q].0;
                    let mut xq = [0.0; 3];
                    for a in 0..10 {
                        for k in 0..3 {
                            xq[k] += nv10[a] * nodes10[a][k];
                        }
                    }
                    let (ep, mui) = pml.eval_3d_scaled(ci, eps0, mui0, xq, freq_scale);
                    add_maxwell_pt(0, nb, ke_k, w, cu, wq, &ep, &mui);
                    add_maxwell_pt(1, nb, ke_m, w, cu, wq, &ep, &mui);
                }
            } else {
                let vs = mesh.cell(ci);
                let pts = [
                    mesh.point(vs[0] as usize),
                    mesh.point(vs[1] as usize),
                    mesh.point(vs[2] as usize),
                    mesh.point(vs[3] as usize),
                ];
                for q in 0..quad.w.len() {
                    let lam = [quad.lam[q][0], quad.lam[q][1], quad.lam[q][2], quad.lam[q][3]];
                    basis3_keyed(ned.order, &lam, &gs, &gid, w, cu);
                    let wq = quad.w[q] * geo.vol[ci];
                    let mut xq = [0.0; 3];
                    for b in 0..4 {
                        for k in 0..3 {
                            xq[k] += lam[b] * pts[b][k];
                        }
                    }
                    let (ep, mui) = pml.eval_3d_scaled(ci, eps0, mui0, xq, freq_scale);
                    add_maxwell_pt(0, nb, ke_k, w, cu, wq, &ep, &mui);
                    add_maxwell_pt(1, nb, ke_m, w, cu, wq, &ep, &mui);
                }
            }
        },
    );
    let k_red = femcore::periodic::congruence(pmat, &k_full);
    let m_red = femcore::periodic::congruence(pmat, &m_full);
    (k_red, m_red)
}

#[inline]
pub(crate) fn pml_s_and_deriv(w: C, kappa: f64, psi: f64, omega_0: f64) -> (C, C) {
    let inv_w = c(1.0, 0.0) / w;
    let s = c(kappa, 0.0) - c(0.0, omega_0 * psi) * inv_w;
    let ds = c(0.0, omega_0 * psi) * (inv_w * inv_w);
    (s, ds)
}

pub(crate) fn ccsr_weighted_sum(mats: &[CCsr], weights: &[C]) -> CCsr {
    let n = mats[0].nrows();
    let mut acc = CCsr::zeros(n, n);
    for (m, &w) in mats.iter().zip(weights) {
        if w != c(0.0, 0.0) {
            acc = CCsr::axpby(c(1.0, 0.0), &acc, w, m);
        }
    }
    acc
}

pub(crate) fn collect_pml_rational_singularities(
    pml_table: &EmPmlTable,
    disp_map: &BTreeMap<i32, DomainDispersion>,
    omega_0: f64,
    singularities: &mut Vec<C>,
) {
    singularities.push(c(0.0, 0.0));
    for (&dom, rp) in pml_table.resolved_domains() {
        if let Some(d) = disp_map.get(&dom) {
            singularities.extend(d.poles());
        }
        let kappa = match rp.spec.profile {
            PmlProfile::KappaPolynomial { kappa_max } if kappa_max > 1.0 => kappa_max,
            PmlProfile::Rational { curvature } => {
                let omc = (1.0 - curvature.min(0.999)).max(1e-3);
                1.0 / (omc * omc)
            }
            _ => rp.spec.re.max(1.0),
        };
        if rp.spec.strength > 0.0 {
            singularities.push(c(0.0, omega_0 * rp.spec.strength / kappa));
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn append_circle_dft_terms(
    xi_nodes: &[C],
    k_samples: &[CCsr],
    m_samples: &[CCsr],
    omega_0: f64,
    r_disk: f64,
    tol_taylor: f64,
    phys_terms: &mut Vec<NepTerm>,
    deriv_terms: &mut Vec<NepDerivTerm>,
    k_terms: &mut Vec<NepTerm>,
    m_terms: &mut Vec<SaddleMassTerm>,
) {
    let n_nodes = xi_nodes.len();
    let inv_c02 = 1.0 / (C0 * C0);
    let max_k0 = k_samples.first().map_or(0.0, ccsr_max_abs).max(1e-300);
    let max_m0 = m_samples.first().map_or(0.0, ccsr_max_abs).max(1e-300);
    let inv_p = 1.0 / (n_nodes as f64);
    let mut zero_k_run = 0usize;
    let mut zero_m_run = 0usize;
    for k_pow in 0..n_nodes {
        let wts: Vec<C> = xi_nodes
            .iter()
            .map(|&xi| {
                let inv_xi_k = if k_pow == 0 { c(1.0, 0.0) } else { xi.conj().powi(k_pow as i32) };
                inv_xi_k.scale(inv_p)
            })
            .collect();
        if zero_k_run < 2 {
            let ck = ccsr_weighted_sum(k_samples, &wts);
            if ccsr_max_abs(&ck) > tol_taylor * max_k0 {
                zero_k_run = 0;
                let f_k = move |w: C| {
                    if k_pow == 0 {
                        c(1.0, 0.0)
                    } else {
                        ((w - c(omega_0, 0.0)) / r_disk).powi(k_pow as i32)
                    }
                };
                let df_k = move |w: C| {
                    if k_pow == 0 {
                        c(0.0, 0.0)
                    } else {
                        let xi = (w - c(omega_0, 0.0)) / r_disk;
                        xi.powi((k_pow - 1) as i32).scale((k_pow as f64) / r_disk)
                    }
                };
                phys_terms.push(NepTerm { matrix: ck.clone(), f: Box::new(f_k) });
                deriv_terms.push(NepDerivTerm { matrix: ck.clone(), df: Box::new(df_k) });
                k_terms.push(NepTerm { matrix: ck, f: Box::new(f_k) });
            } else {
                zero_k_run += 1;
            }
        }
        if zero_m_run < 2 {
            let cm = ccsr_weighted_sum(m_samples, &wts);
            if ccsr_max_abs(&cm) > tol_taylor * max_m0 {
                zero_m_run = 0;
                let f_div = move |w: C| {
                    if k_pow == 0 {
                        c(1.0, 0.0)
                    } else {
                        ((w - c(omega_0, 0.0)) / r_disk).powi(k_pow as i32)
                    }
                };
                let df_div = move |w: C| {
                    if k_pow == 0 {
                        c(0.0, 0.0)
                    } else {
                        let xi = (w - c(omega_0, 0.0)) / r_disk;
                        xi.powi((k_pow - 1) as i32).scale((k_pow as f64) / r_disk)
                    }
                };
                let f_mass = move |w: C| -(w * w).scale(inv_c02) * f_div(w);
                let df_mass = move |w: C| -((w.scale(2.0) * f_div(w) + w * w * df_div(w)).scale(inv_c02));
                phys_terms.push(NepTerm { matrix: cm.clone(), f: Box::new(f_mass) });
                deriv_terms.push(NepDerivTerm { matrix: cm.clone(), df: Box::new(df_mass) });
                m_terms.push(SaddleMassTerm { matrix: cm, f_mass: Box::new(f_mass), f_div: Box::new(f_div) });
            } else {
                zero_m_run += 1;
            }
        }
        if zero_k_run >= 2 && zero_m_run >= 2 {
            break;
        }
    }
}

pub(crate) fn filter_and_dedup_singularities(singularities: Vec<C>, region: &Ellipse, omega_0: f64) -> Vec<C> {
    let min_margin = 1e-6 * omega_0;
    let mut filtered_sings: Vec<C> = Vec::new();
    for s in singularities {
        if !s.is_finite() {
            continue;
        }
        let dx = (s.re - region.center.re) / region.a;
        let dy = (s.im - region.center.im) / region.b;
        let norm_e = (dx * dx + dy * dy).sqrt();
        if norm_e <= 1.0 + 1e-6 || (s - region.center).norm() < min_margin {
            continue;
        }
        if !filtered_sings.iter().any(|existing| (*existing - s).norm() <= 1e-9 * omega_0) {
            filtered_sings.push(s);
        }
    }
    filtered_sings
}

pub(crate) fn resolve_qnm_dipole(dipole_opt: Option<[f64; 3]>, e_x_probe: &[C; 3]) -> Result<[f64; 3], String> {
    if let Some(d_in) = dipole_opt {
        let dn = (d_in[0] * d_in[0] + d_in[1] * d_in[1] + d_in[2] * d_in[2]).sqrt();
        if dn <= 1e-30 {
            return Err("QNM dipole vector must be non-zero".into());
        }
        Ok([d_in[0] / dn, d_in[1] / dn, d_in[2] / dn])
    } else {
        let re_v = [e_x_probe[0].re, e_x_probe[1].re, e_x_probe[2].re];
        let im_v = [e_x_probe[0].im, e_x_probe[1].im, e_x_probe[2].im];
        let re_n = (re_v[0] * re_v[0] + re_v[1] * re_v[1] + re_v[2] * re_v[2]).sqrt();
        let im_n = (im_v[0] * im_v[0] + im_v[1] * im_v[1] + im_v[2] * im_v[2]).sqrt();
        if re_n >= im_n && re_n > 1e-30 {
            Ok([re_v[0] / re_n, re_v[1] / re_n, re_v[2] / re_n])
        } else if im_n > 1e-30 {
            Ok([im_v[0] / im_n, im_v[1] / im_n, im_v[2] / im_n])
        } else {
            Ok([0.0, 1.0, 0.0])
        }
    }
}

pub(crate) fn is_uniform_cartesian_pml(pml_table: &EmPmlTable, disp_map: &BTreeMap<i32, DomainDispersion>) -> bool {
    pml_table.resolved_domains().iter().all(|(&dom, rp)| {
        matches!(rp.spec.coord, PmlCoord::Cartesian)
            && rp.spec.order == 0.0
            && matches!(rp.spec.profile, PmlProfile::KappaPolynomial { .. })
            && !matches!(rp.spec.stabilization, PmlStabilization::Mpml { .. })
            && !disp_map.contains_key(&dom)
    })
}

pub(crate) fn uniform_pml_kappas_psis(rp: &crate::mixed_ops::ResolvedDomainPml) -> ([f64; 3], [f64; 3]) {
    let s_re = match rp.spec.profile {
        PmlProfile::KappaPolynomial { kappa_max } if (kappa_max - 1.0).abs() > 0.0 => kappa_max,
        _ => rp.spec.re,
    };
    let axis_dir = [rp.spec.x, rp.spec.y, rp.spec.z];
    let kappas: [f64; 3] = axis_dir.map(|d| if d != PmlDir::Off { s_re } else { 1.0 });
    let psis: [f64; 3] = axis_dir.map(|d| if d != PmlDir::Off { rp.spec.strength } else { 0.0 });
    (kappas, psis)
}

pub(crate) fn pml_dft_disk_params(config: &DispersiveQnmConfig, omega_0: f64) -> (f64, f64, usize) {
    let r_disk = config.radius_frac * omega_0;
    let tol_taylor = (config.nleigs_tol * 0.1).clamp(1e-13, 1e-8);
    let n_req = (tol_taylor.ln() / config.radius_frac.clamp(0.05, 0.94).ln()).ceil() as usize + 2;
    let n_nodes: usize = n_req.clamp(12, 24);
    (r_disk, tol_taylor, n_nodes)
}

pub(crate) struct SplitNepTerms {
    pub(crate) phys_terms: Vec<NepTerm>,
    pub(crate) deriv_terms: Vec<NepDerivTerm>,
    pub(crate) k_terms: Vec<NepTerm>,
    pub(crate) m_terms: Vec<SaddleMassTerm>,
    pub(crate) singularities: Vec<C>,
}

impl SplitNepTerms {
    pub(crate) fn new() -> Self {
        Self {
            phys_terms: Vec::new(),
            deriv_terms: Vec::new(),
            k_terms: Vec::new(),
            m_terms: Vec::new(),
            singularities: Vec::new(),
        }
    }

    pub(crate) fn push_const_k(&mut self, k_mat: CCsr) {
        if k_mat.nnz() == 0 {
            return;
        }
        self.phys_terms.push(NepTerm { matrix: k_mat.clone(), f: Box::new(|_| c(1.0, 0.0)) });
        self.deriv_terms.push(NepDerivTerm { matrix: k_mat.clone(), df: Box::new(|_| c(0.0, 0.0)) });
        self.k_terms.push(NepTerm { matrix: k_mat, f: Box::new(|_| c(1.0, 0.0)) });
    }

    pub(crate) fn push_static_m(&mut self, m_mat: CCsr) {
        if m_mat.nnz() == 0 {
            return;
        }
        let inv_c02 = 1.0 / (C0 * C0);
        self.phys_terms.push(NepTerm { matrix: m_mat.clone(), f: Box::new(move |w| -(w * w).scale(inv_c02)) });
        self.deriv_terms.push(NepDerivTerm { matrix: m_mat.clone(), df: Box::new(move |w| -w.scale(2.0 * inv_c02)) });
        self.m_terms.push(SaddleMassTerm {
            matrix: m_mat,
            f_mass: Box::new(move |w| -(w * w).scale(inv_c02)),
            f_div: Box::new(|_| c(1.0, 0.0)),
        });
    }

    /// Appends conductive loss term corresponding to `ε_eff(ω) = ε_r - j σ / (ω ε_0)` under `e^{+jωt}`:
    /// `f_mass(ω) = +j ω μ_0`, `f_div(ω) = -j / (ω ε_0)`.
    pub(crate) fn push_conductive_m(&mut self, m_sig: CCsr) {
        if m_sig.nnz() == 0 {
            return;
        }
        self.singularities.push(c(0.0, 0.0));
        self.phys_terms.push(NepTerm { matrix: m_sig.clone(), f: Box::new(|w| c(0.0, MU0) * w) });
        self.deriv_terms.push(NepDerivTerm { matrix: m_sig.clone(), df: Box::new(|_| c(0.0, MU0)) });
        self.m_terms.push(SaddleMassTerm {
            matrix: m_sig,
            f_mass: Box::new(|w| c(0.0, MU0) * w),
            f_div: Box::new(|w| c(0.0, -1.0 / EPS0) / w),
        });
    }

    pub(crate) fn push_dispersive_m(&mut self, m_mat: CCsr, disp: &DomainDispersion) {
        if m_mat.nnz() == 0 {
            return;
        }
        let inv_c02 = 1.0 / (C0 * C0);
        let d_ev = disp.clone();
        let d_der = disp.clone();
        let d_m = disp.clone();
        let d_div = disp.clone();
        self.phys_terms.push(NepTerm {
            matrix: m_mat.clone(),
            f: Box::new(move |w| -(w * w).scale(inv_c02) * d_ev.eval_scalar(w)),
        });
        self.deriv_terms.push(NepDerivTerm {
            matrix: m_mat.clone(),
            df: Box::new(move |w| {
                -((w.scale(2.0) * d_der.eval_scalar(w) + w * w * d_der.deriv_scalar(w)).scale(inv_c02))
            }),
        });
        self.m_terms.push(SaddleMassTerm {
            matrix: m_mat,
            f_mass: Box::new(move |w| -(w * w).scale(inv_c02) * d_m.eval_scalar(w)),
            f_div: Box::new(move |w| d_div.eval_scalar(w)),
        });
    }

    pub(crate) fn push_uniform_pml_axis(
        &mut self,
        ka: CCsr,
        ma: CCsr,
        kappas: [f64; 3],
        psis: [f64; 3],
        a: usize,
        omega_0: f64,
    ) {
        let inv_c02 = 1.0 / (C0 * C0);
        let (b, c_ax) = ((a + 1) % 3, (a + 2) % 3);
        let (ka_kp, ka_ps) = (kappas[a], psis[a]);
        let (kb_kp, kb_ps) = (kappas[b], psis[b]);
        let (kc_kp, kc_ps) = (kappas[c_ax], psis[c_ax]);
        if ka.nnz() > 0 {
            let f_k = move |w: C| {
                let (sa, _) = pml_s_and_deriv(w, ka_kp, ka_ps, omega_0);
                let (sb, _) = pml_s_and_deriv(w, kb_kp, kb_ps, omega_0);
                let (sc, _) = pml_s_and_deriv(w, kc_kp, kc_ps, omega_0);
                sa / (sb * sc)
            };
            let df_k = move |w: C| {
                let (sa, dsa) = pml_s_and_deriv(w, ka_kp, ka_ps, omega_0);
                let (sb, dsb) = pml_s_and_deriv(w, kb_kp, kb_ps, omega_0);
                let (sc, dsc) = pml_s_and_deriv(w, kc_kp, kc_ps, omega_0);
                let den = sb * sc;
                let dden = dsb * sc + sb * dsc;
                (dsa * den - sa * dden) / (den * den)
            };
            self.phys_terms.push(NepTerm { matrix: ka.clone(), f: Box::new(f_k) });
            self.deriv_terms.push(NepDerivTerm { matrix: ka.clone(), df: Box::new(df_k) });
            self.k_terms.push(NepTerm { matrix: ka, f: Box::new(f_k) });
        }
        if ma.nnz() > 0 {
            let f_m_raw = move |w: C| {
                let (sa, _) = pml_s_and_deriv(w, ka_kp, ka_ps, omega_0);
                let (sb, _) = pml_s_and_deriv(w, kb_kp, kb_ps, omega_0);
                let (sc, _) = pml_s_and_deriv(w, kc_kp, kc_ps, omega_0);
                (sb * sc) / sa
            };
            let df_m_raw = move |w: C| {
                let (sa, dsa) = pml_s_and_deriv(w, ka_kp, ka_ps, omega_0);
                let (sb, dsb) = pml_s_and_deriv(w, kb_kp, kb_ps, omega_0);
                let (sc, dsc) = pml_s_and_deriv(w, kc_kp, kc_ps, omega_0);
                let num = sb * sc;
                let dnum = dsb * sc + sb * dsc;
                (dnum * sa - num * dsa) / (sa * sa)
            };
            let f_mass = move |w: C| -(w * w).scale(inv_c02) * f_m_raw(w);
            let df_mass = move |w: C| {
                let lam = f_m_raw(w);
                let dlam = df_m_raw(w);
                -((w.scale(2.0) * lam + w * w * dlam).scale(inv_c02))
            };
            self.phys_terms.push(NepTerm { matrix: ma.clone(), f: Box::new(f_mass) });
            self.deriv_terms.push(NepDerivTerm { matrix: ma.clone(), df: Box::new(df_mass) });
            self.m_terms.push(SaddleMassTerm { matrix: ma, f_mass: Box::new(f_mass), f_div: Box::new(f_m_raw) });
        }
    }

    pub(crate) fn finalize(
        self,
        g_red: &CCsr,
        g_h: &CCsr,
        m_spd_red: &CCsr,
        region: &Ellipse,
        omega_0: f64,
    ) -> Result<(NonlinearEigenProblem, Vec<NepDerivTerm>, NonlinearEigenProblem, Vec<C>), String> {
        let filtered_sings = filter_and_dedup_singularities(self.singularities, region, omega_0);
        let phys_nep = NonlinearEigenProblem::new(self.phys_terms).map_err(|e| e.to_string())?;
        let scale_k0_sq = (omega_0 / C0).powi(2);
        let saddle_nep = curl_curl_saddle_point_nep(self.k_terms, self.m_terms, g_red, g_h, m_spd_red, scale_k0_sq)
            .map_err(|e| e.to_string())?;
        Ok((phys_nep, self.deriv_terms, saddle_nep, filtered_sings))
    }
}

pub(crate) fn format_qnm_mode_label(j: usize, mode: &QnmModeMetrics) -> String {
    let f = mode.freq_hz;
    if mode.q_signed.is_finite() {
        format!("mode {}: {:.6e} {:+.3e}i Hz (Q = {:.3e})", j + 1, f.re, f.im, mode.q_signed)
    } else {
        format!("mode {}: {:.6} GHz", j + 1, f.re / 1e9)
    }
}

pub(crate) fn record_qnm_mode_scalars(
    mode: &QnmModeMetrics,
    j: usize,
    scalars: &mut Vec<(String, Scalar)>,
    mode_scalars: &mut Vec<nyx_physics::ModeScalarMeta>,
) {
    let f = mode.freq_hz;
    if mode.q_signed.is_finite() {
        nyx_physics::push_mode_scalar(
            scalars,
            mode_scalars,
            j,
            "f",
            "Hz",
            format!("f{} (Hz)", j + 1),
            Scalar::Text(format!("{:.8e} {:+.4e}i", f.re, f.im)),
        );
        nyx_physics::push_mode_scalar(
            scalars,
            mode_scalars,
            j,
            "Q",
            "",
            format!("Q{}", j + 1),
            Scalar::Num(mode.q_signed),
        );
    } else {
        nyx_physics::push_mode_scalar(
            scalars,
            mode_scalars,
            j,
            "f",
            "Hz",
            format!("f{} (Hz)", j + 1),
            Scalar::Num(f.re),
        );
    }
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        j,
        "f re",
        "Hz",
        format!("f re {} (Hz)", j + 1),
        Scalar::Num(f.re),
    );
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        j,
        "f im",
        "Hz",
        format!("f im {} (Hz)", j + 1),
        Scalar::Num(f.im),
    );
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        j,
        "QNM amplifying",
        "",
        format!("QNM amplifying {}", j + 1),
        Scalar::Num(if mode.amplifying { 1.0 } else { 0.0 }),
    );
    if mode.v_eff.is_finite() {
        nyx_physics::push_mode_scalar(
            scalars,
            mode_scalars,
            j,
            "QNM V_eff re",
            "m^3",
            format!("QNM V_eff re {} (m^3)", j + 1),
            Scalar::Num(mode.v_eff.re),
        );
        nyx_physics::push_mode_scalar(
            scalars,
            mode_scalars,
            j,
            "QNM V_eff im",
            "m^3",
            format!("QNM V_eff im {} (m^3)", j + 1),
            Scalar::Num(mode.v_eff.im),
        );
        nyx_physics::push_mode_scalar(
            scalars,
            mode_scalars,
            j,
            "QNM |V_eff|",
            "m^3",
            format!("QNM |V_eff| {} (m^3)", j + 1),
            Scalar::Num(mode.v_eff.norm()),
        );
    }
    if mode.purcell_fp.is_finite() {
        nyx_physics::push_mode_scalar(
            scalars,
            mode_scalars,
            j,
            "QNM Purcell F_P",
            "",
            format!("QNM Purcell F_P {}", j + 1),
            Scalar::Num(mode.purcell_fp),
        );
    }
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        j,
        "QNM residual",
        "",
        format!("QNM residual {}", j + 1),
        Scalar::Num(mode.nonlinear_residual),
    );
}

/// Assembles the split-term dispersive Maxwell + rational-PML nonlinear eigenproblem for `problem`.
pub fn assemble_dispersive_qnm(mesh: &Discretisation, problem: &Problem) -> Result<DispersiveQnmAssembly, String> {
    if mesh.dim != 3 {
        return Err("the cavity study of EM waves needs a 3D mesh".into());
    }
    let Study::Cavity { n_modes, f_search } = problem.study.clone() else {
        return Err("EM waves on a 3D mesh use the cavity study".into());
    };
    let config = problem.dispersive_qnm.clone().unwrap_or_default();
    if !(config.radius_frac > 0.0 && config.radius_frac < 0.95 && config.radius_frac.is_finite()) {
        return Err(format!("dispersive QNM radius_frac must lie in (0, 0.95), got {}", config.radius_frac));
    }
    let order = if problem.order == 1 { 1 } else { 2 };
    let mats = MixedCellMaterials::from_simplex_3d(mesh, problem)?;
    let is_non_symmetric = mats.is_non_symmetric;

    let (lo, hi) = mesh.bbox();
    let size = (0..3).map(|a| hi[a] - lo[a]).fold(0.0, f64::max).max(1e-300);
    let f0 = if f_search > 0.0 { f_search } else { C0 / (2.0 * size) };
    let omega_0 = 2.0 * PI * f0;
    let region = Ellipse::circle(c(omega_0, 0.0), config.radius_frac * omega_0);

    let pml_table = EmPmlTable::from_simplex(mesh, &problem.materials, f0, true, false);
    let pml_cells = pml_table.pml_cells_mask();

    let mut matches = vec![];
    let mut y_periodic_ky = None;
    for p in &problem.periodic {
        let mt = femcore::periodic::match_vertices(mesh, p)?;
        let sn = (mt.shift[0] * mt.shift[0] + mt.shift[1] * mt.shift[1] + mt.shift[2] * mt.shift[2]).sqrt();
        if sn > 0.0 && mt.shift[1].abs() > 0.99 * sn && y_periodic_ky.is_none() {
            y_periodic_ky = Some(p.phase / mt.shift[1]);
        }
        matches.push(mt);
    }
    let vkey = vertex_keys(mesh, &matches);
    let ned = Ned3::new(mesh, order, vkey);
    let n = ned.n_dofs();

    let exterior = mesh.exterior_facets();
    let periodic_labels: Vec<i32> =
        problem.periodic.iter().flat_map(|p| p.source.iter().chain(p.dest.iter()).copied()).collect();
    let (sym_pec_facets, sym_pmc_facets) = symmetry_facet_flags(mesh, problem.symmetry)?;
    let mut fixed_set = std::collections::BTreeSet::new();
    let mut ext_pec_vertex = std::collections::BTreeSet::new();
    let mut pec_edge = std::collections::BTreeSet::new();
    for f in 0..mesh.n_facets() {
        let label = mesh.facet_labels[f];
        let is_ext_pec = exterior[f]
            && !periodic_labels.contains(&label)
            && (sym_pec_facets[f] || (!problem.pmc.contains(&label) && !sym_pmc_facets[f]));
        if is_ext_pec {
            let fv = mesh.facet(f);
            for d in ned.boundary_dofs(mesh, [fv[0], fv[1], fv[2]]) {
                fixed_set.insert(d);
            }
            for &v in fv {
                ext_pec_vertex.insert(v as usize);
            }
            for (a, b) in [(fv[0], fv[1]), (fv[1], fv[2]), (fv[0], fv[2])] {
                pec_edge.insert(mesh.edge_index(a, b));
            }
        }
    }
    let mut cond_dsu_edges: Vec<(usize, usize)> = Vec::new();
    let mut cond_vertices = std::collections::BTreeSet::new();
    if !problem.pec.is_empty() {
        for f in 0..mesh.n_facets() {
            if !exterior[f] && problem.pec.contains(&mesh.facet_labels[f]) {
                let fv = mesh.facet(f);
                for d in ned.boundary_dofs(mesh, [fv[0], fv[1], fv[2]]) {
                    fixed_set.insert(d);
                }
                for &v in fv {
                    cond_vertices.insert(v as usize);
                }
                for (a, b) in [(fv[0], fv[1]), (fv[1], fv[2]), (fv[0], fv[2])] {
                    pec_edge.insert(mesh.edge_index(a, b));
                    cond_dsu_edges.push((a as usize, b as usize));
                }
            }
        }
    }
    let fixed: Vec<usize> = fixed_set.into_iter().collect();
    let mut relations = vec![];
    for (p, mt) in problem.periodic.iter().zip(&matches) {
        relations.extend(ned_relations(mesh, &ned, mt, p.phase)?);
    }
    let red = Reduction::build(n, &relations, &fixed);
    let pmat = red.prolong();
    let nred = red.n_reduced();
    if n_modes < 1 || n_modes + 1 >= nred {
        return Err("number of modes must be between 1 and the number of free dofs".into());
    }

    let (g_red, g_h, _) = build_cavity_gradient_system(
        mesh,
        problem,
        &ned,
        &red,
        &matches,
        &ext_pec_vertex,
        &cond_vertices,
        &cond_dsu_edges,
        &pec_edge,
    )?;

    let zero_c3 = [[c(0.0, 0.0); 3]; 3];
    let eye_c3 = [
        [c(1.0, 0.0), c(0.0, 0.0), c(0.0, 0.0)],
        [c(0.0, 0.0), c(1.0, 0.0), c(0.0, 0.0)],
        [c(0.0, 0.0), c(0.0, 0.0), c(1.0, 0.0)],
    ];

    let mut terms = SplitNepTerms::new();

    // 1. Non-PML physical curl-curl matrix K_phys (frequency-independent)
    let has_phys_cells = pml_cells.iter().any(|&p| !p);
    if has_phys_cells {
        let k_phys_red = assemble_cell_subset_red(
            mesh,
            &ned,
            &pmat,
            0,
            &|_| zero_c3,
            &|ci| *mats.mu_inv_0.get_cell(&mesh.cell_labels, ci),
            &|ci| !pml_cells[ci],
        );
        terms.push_const_k(k_phys_red);
    }

    // 2. Non-PML static mass matrix M_static (domains absent from domain_dispersions)
    let disp_map = &problem.domain_dispersions;
    let has_static_phys = (0..mesh.n_cells()).any(|ci| !pml_cells[ci] && !disp_map.contains_key(&mesh.cell_labels[ci]));
    if has_static_phys {
        let m_stat_red = assemble_cell_subset_red(
            mesh,
            &ned,
            &pmat,
            1,
            &|ci| {
                complex_eps_c3(
                    mats.eps_phys_re.get_cell(&mesh.cell_labels, ci),
                    mats.eps_phys_im.get_cell(&mesh.cell_labels, ci),
                )
            },
            &|_| zero_c3,
            &|ci| !pml_cells[ci] && !disp_map.contains_key(&mesh.cell_labels[ci]),
        );
        terms.push_static_m(m_stat_red);
    }

    // 3. Per-domain dispersive non-PML mass terms
    for (&dom, disp) in disp_map {
        let has_dom_phys = (0..mesh.n_cells()).any(|ci| !pml_cells[ci] && mesh.cell_labels[ci] == dom);
        if !has_dom_phys {
            continue;
        }
        terms.singularities.extend(disp.poles());
        match disp {
            DomainDispersion::AnisotropicAxes { axes, euler_deg } => {
                let rot = material::rotation(*euler_deg);
                for axis_idx in 0..3 {
                    let v = [rot[0][axis_idx], rot[1][axis_idx], rot[2][axis_idx]];
                    let mut proj = zero_c3;
                    for a in 0..3 {
                        for b in 0..3 {
                            proj[a][b] = c(v[a] * v[b], 0.0);
                        }
                    }
                    let m_ax = assemble_cell_subset_red(mesh, &ned, &pmat, 1, &|_| proj, &|_| zero_c3, &|ci| {
                        !pml_cells[ci] && mesh.cell_labels[ci] == dom
                    });
                    terms.push_dispersive_m(m_ax, &axes[axis_idx]);
                }
            }
            scalar_disp => {
                let m_dom = assemble_cell_subset_red(mesh, &ned, &pmat, 1, &|_| eye_c3, &|_| zero_c3, &|ci| {
                    !pml_cells[ci] && mesh.cell_labels[ci] == dom
                });
                terms.push_dispersive_m(m_dom, scalar_disp);
            }
        }
    }

    // 4. PML domains (frequency-dependent rational PML vs fixed coordinate stretch)
    if pml_table.has_any() {
        if !config.rational_pml {
            let (k_pml_red, m_pml_red) = assemble_pml_at_freq_scale(
                mesh,
                &ned,
                &pmat,
                &pml_table,
                &|ci| *mats.eps_0.get_cell(&mesh.cell_labels, ci),
                mats.mu_inv_0.as_ref(),
                c(1.0, 0.0),
            );
            terms.push_const_k(k_pml_red);
            terms.push_static_m(m_pml_red);
        } else {
            // Check if all PML domains qualify for exact 3-axis rational closed-form splitting
            let all_uniform_cart = is_uniform_cartesian_pml(&pml_table, disp_map);

            if all_uniform_cart {
                for (&dom, rp) in pml_table.resolved_domains() {
                    let (kappas, psis) = uniform_pml_kappas_psis(rp);
                    for u in 0..3 {
                        if psis[u] > 0.0 {
                            terms.singularities.push(c(0.0, 0.0));
                            terms.singularities.push(c(0.0, omega_0 * psis[u] / kappas[u]));
                        }
                    }
                    for a in 0..3 {
                        let ka = assemble_cell_subset_red(
                            mesh,
                            &ned,
                            &pmat,
                            0,
                            &|_| zero_c3,
                            &|ci| {
                                let mui = *mats.mu_inv_0.get_cell(&mesh.cell_labels, ci);
                                let mut m = zero_c3;
                                m[a][a] = mui[a][a];
                                m
                            },
                            &|ci| pml_cells[ci] && mesh.cell_labels[ci] == dom,
                        );
                        let ma = assemble_cell_subset_red(
                            mesh,
                            &ned,
                            &pmat,
                            1,
                            &|ci| {
                                let ec = *mats.eps_0.get_cell(&mesh.cell_labels, ci);
                                let mut m = zero_c3;
                                m[a][a] = ec[a][a];
                                m
                            },
                            &|_| zero_c3,
                            &|ci| pml_cells[ci] && mesh.cell_labels[ci] == dom,
                        );
                        terms.push_uniform_pml_axis(ka, ma, kappas, psis, a, omega_0);
                    }
                }
            } else {
                // General graded / curvilinear / dispersive PML: exact circle DFT-Taylor representation on
                // |\omega - \omega_0| <= radius_frac * \omega_0 (poles lie at |\xi_pole| >= 1/radius_frac > 1).
                let (r_disk, tol_taylor, n_nodes) = pml_dft_disk_params(&config, omega_0);
                collect_pml_rational_singularities(&pml_table, disp_map, omega_0, &mut terms.singularities);

                let mut xi_nodes = Vec::with_capacity(n_nodes);
                let mut k_samples = Vec::with_capacity(n_nodes);
                let mut m_samples = Vec::with_capacity(n_nodes);
                for p_idx in 0..n_nodes {
                    let th = 2.0 * PI * (p_idx as f64) / (n_nodes as f64);
                    let xi = c(th.cos(), th.sin());
                    let omega_p = c(omega_0, 0.0) + xi.scale(r_disk);
                    let freq_scale = c(omega_0, 0.0) / omega_p;
                    let (kp, mp) = assemble_pml_at_freq_scale(
                        mesh,
                        &ned,
                        &pmat,
                        &pml_table,
                        &|ci| {
                            if let Some(d) = disp_map.get(&mesh.cell_labels[ci]) {
                                d.eval_tensor(omega_p)
                            } else {
                                *mats.eps_0.get_cell(&mesh.cell_labels, ci)
                            }
                        },
                        mats.mu_inv_0.as_ref(),
                        freq_scale,
                    );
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
                    &mut terms.phys_terms,
                    &mut terms.deriv_terms,
                    &mut terms.k_terms,
                    &mut terms.m_terms,
                );
            }
        }
    }

    // Deduplicate singularities and keep strictly outside the search region (with safety margin)
    let m_spd_red = assemble_cell_subset_red(mesh, &ned, &pmat, 1, &|_| eye_c3, &|_| zero_c3, &|_| true);
    let (phys_nep, deriv_terms, saddle_nep, filtered_sings) =
        terms.finalize(&g_red, &g_h, &m_spd_red, &region, omega_0)?;

    Ok(DispersiveQnmAssembly {
        config,
        order,
        n,
        nred,
        ned,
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
        f_search,
        pml_cells,
        eps_static_re: mats.eps_phys_re,
        eps_static_im: mats.eps_phys_im,
        domain_dispersions: problem.domain_dispersions.clone(),
        mur_phys: mats.mur_phys,
        mu_inv: mats.mu_inv_0,
        is_non_symmetric,
        y_periodic_ky,
        cell_has_sheet: !problem.pec.is_empty(),
    })
}

fn eval_cell_field_at_bary(
    mesh: &Discretisation,
    ned: &Ned3,
    geo: &femcore::fem::Geometry,
    ci: usize,
    lam: &[f64; 4],
    x_full: &[C],
    w_buf: &mut Vec<[f64; 3]>,
    cu_buf: &mut Vec<[f64; 3]>,
) -> [C; 3] {
    let gid = ned.key_pairs(mesh, ci);
    if mesh.cell_is_curved(ci) {
        let ct = CurvedTet::new(mesh.cell_geometry_nodes(ci));
        let mut gs = [[0.0; 3]; 4];
        for b in 0..4 {
            for k in 0..3 {
                gs[b][k] = geo.g[ci * 12 + b * 3 + k];
            }
        }
        let gq = safe_curved_jacobian(&ct, lam, &gs);
        basis3_keyed(ned.order, lam, &gq, &gid, w_buf, cu_buf);
    } else {
        let mut gs = [[0.0; 3]; 4];
        for b in 0..4 {
            for k in 0..3 {
                gs[b][k] = geo.g[ci * 12 + b * 3 + k];
            }
        }
        basis3_keyed(ned.order, lam, &gs, &gid, w_buf, cu_buf);
    }
    let mut e_val = [c(0.0, 0.0); 3];
    let cdofs = ned.cell_dofs(ci);
    for s in 0..ned.nb() {
        let coef = x_full[cdofs[s] as usize];
        for k in 0..3 {
            e_val[k] += coef * w_buf[s][k];
        }
    }
    e_val
}

fn eval_field_at_probe(
    mesh: &Discretisation,
    ned: &Ned3,
    geo: &femcore::fem::Geometry,
    pml_cells: &[bool],
    x_full: &[C],
    probe: Option<[f64; 3]>,
) -> Result<(usize, [f64; 3], [C; 3]), String> {
    let (mut w_buf, mut cu_buf) = (Vec::new(), Vec::new());
    if let Some(pt) = probe {
        let mut hit_count = 0usize;
        let mut hit_first_ci = 0usize;
        let mut hit_first_dom = 0i32;
        let mut hit_sum = [c(0.0, 0.0); 3];
        let mut best: Option<(f64, usize, [f64; 4])> = None;
        for ci in 0..mesh.n_cells() {
            let vs = mesh.cell(ci);
            let mut gs = [[0.0; 3]; 4];
            for b in 0..4 {
                for k in 0..3 {
                    gs[b][k] = geo.g[ci * 12 + b * 3 + k];
                }
            }
            let pts = [
                mesh.point(vs[0] as usize),
                mesh.point(vs[1] as usize),
                mesh.point(vs[2] as usize),
                mesh.point(vs[3] as usize),
            ];
            let mut lam = [0.0; 4];
            for b in 0..4 {
                let opp = pts[(b + 1) % 4];
                let d = [pt[0] - opp[0], pt[1] - opp[1], pt[2] - opp[2]];
                lam[b] = gs[b][0] * d[0] + gs[b][1] * d[1] + gs[b][2] * d[2];
            }
            let min_l = lam.iter().copied().fold(f64::INFINITY, f64::min);
            if min_l >= -1e-7 && !pml_cells[ci] {
                let dom = mesh.cell_labels[ci];
                if hit_count == 0 || dom == hit_first_dom {
                    let e_val = eval_cell_field_at_bary(mesh, ned, geo, ci, &lam, x_full, &mut w_buf, &mut cu_buf);
                    if e_val.iter().all(|v| v.is_finite()) {
                        if hit_count == 0 {
                            hit_first_ci = ci;
                            hit_first_dom = dom;
                        }
                        for k in 0..3 {
                            hit_sum[k] += e_val[k];
                        }
                        hit_count += 1;
                    }
                }
            }
            let vio = if min_l < 0.0 { -min_l } else { 0.0 };
            if !pml_cells[ci] && best.as_ref().is_none_or(|b| vio < b.0) {
                best = Some((vio, ci, lam));
            }
        }
        if hit_count > 0 {
            let inv_n = 1.0 / (hit_count as f64);
            let avg = [hit_sum[0].scale(inv_n), hit_sum[1].scale(inv_n), hit_sum[2].scale(inv_n)];
            return Ok((hit_first_ci, pt, avg));
        }
        if let Some((vio, ci, lam)) = best {
            if vio <= 1e-2 {
                let e_val = eval_cell_field_at_bary(mesh, ned, geo, ci, &lam, x_full, &mut w_buf, &mut cu_buf);
                return Ok((ci, pt, e_val));
            }
        }
        return Err(format!("QNM probe point {pt:?} lies outside the physical mesh domain"));
    }

    // Deterministic scan for peak physical |E| across all non-PML cells
    let quad = quad_rule(3, 4);
    let mut best_mag2 = -1.0_f64;
    let mut best_ci = 0usize;
    let mut best_pt = [0.0; 3];
    let mut best_e = [c(0.0, 0.0); 3];
    for ci in 0..mesh.n_cells() {
        if pml_cells[ci] {
            continue;
        }
        let vs = mesh.cell(ci);
        let pts = [
            mesh.point(vs[0] as usize),
            mesh.point(vs[1] as usize),
            mesh.point(vs[2] as usize),
            mesh.point(vs[3] as usize),
        ];
        for l_arr in [[0.25, 0.25, 0.25, 0.25]].into_iter().chain(quad.lam.iter().map(|l| [l[0], l[1], l[2], l[3]])) {
            let e_val = eval_cell_field_at_bary(mesh, ned, geo, ci, &l_arr, x_full, &mut w_buf, &mut cu_buf);
            let m2 = e_val[0].norm_sqr() + e_val[1].norm_sqr() + e_val[2].norm_sqr();
            if m2 > best_mag2 {
                best_mag2 = m2;
                best_ci = ci;
                best_e = e_val;
                best_pt = [
                    (0..4).map(|b| l_arr[b] * pts[b][0]).sum(),
                    (0..4).map(|b| l_arr[b] * pts[b][1]).sum(),
                    (0..4).map(|b| l_arr[b] * pts[b][2]).sum(),
                ];
            }
        }
    }
    Ok((best_ci, best_pt, best_e))
}

pub(crate) fn left_eigenvector_transpose_nep(phys_nep: &NonlinearEigenProblem, omega_m: C, x_right: &[C]) -> Vec<C> {
    // Solve T(omega_m)^T y = 0 via shifted inverse iteration at omega_m on T(sigma)^T.
    let ts = phys_nep.assemble(omega_m).transpose();
    if let Ok(mut fac) = ShiftedFactorization::new(&ts, None, Definiteness::General) {
        if fac.set_shift(c(0.0, 0.0)).is_ok() {
            let mut y = x_right.to_vec();
            for _ in 0..3 {
                let mut rhs = y.clone();
                if fac.solve_block_in_place(&mut rhs, 1).is_err() {
                    break;
                }
                let nr = norm2(&rhs);
                if nr == 0.0 || !nr.is_finite() {
                    break;
                }
                for v in &mut rhs {
                    *v = v.scale(1.0 / nr);
                }
                y = rhs;
            }
            return y;
        }
    }
    x_right.to_vec()
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn solve_qnm_nep_modes<F>(
    cell_labels: &[i32],
    pml_cells: &[bool],
    config: &DispersiveQnmConfig,
    nred: usize,
    n_modes: usize,
    f0: f64,
    omega_0: f64,
    region: Ellipse,
    singularities: &[C],
    phys_nep: &NonlinearEigenProblem,
    deriv_terms: &[NepDerivTerm],
    saddle_nep: &NonlinearEigenProblem,
    red: &Reduction,
    eps_static_re: &CellProp<material::M3>,
    eps_static_im: &CellProp<material::M3>,
    sigma_phys: Option<&CellProp<material::M3>>,
    domain_dispersions: &BTreeMap<i32, DomainDispersion>,
    is_non_symmetric: bool,
    eval_probe: F,
) -> Result<DispersiveQnmSolve, String>
where
    F: Fn(&[C], Option<[f64; 3]>) -> Result<(usize, [f64; 3], [C; 3]), String>,
{
    let nev = (n_modes + config.nev_extra).min(saddle_nep.dim().saturating_sub(1)).max(1);
    let mut nopts = NleigsOptions::new(region, nev);
    nopts.singularities = singularities.to_vec();
    nopts.tol = config.nleigs_tol;
    nopts.interpolation_tol = config.nleigs_tol;
    nopts.polish = config.polish;
    nopts.min_abs_lambda = Some(1e-3 * omega_0);

    let res = nleigs(saddle_nep, &nopts).map_err(|e| format!("TOAR-NLEIGS failed: {e}"))?;
    let mut tmp = vec![c(0.0, 0.0); nred];
    let mut tp_x = vec![c(0.0, 0.0); nred];

    let mut pairs: Vec<(QnmModeMetrics, Vec<C>)> = Vec::new();
    for (&omega_m, v_full) in res.values.iter().zip(&res.vectors) {
        if omega_m.re <= 0.0 {
            continue;
        }
        let mut x_red = v_full[..nred].to_vec();
        let nx = norm2(&x_red);
        if nx == 0.0 || !nx.is_finite() {
            continue;
        }
        for v in &mut x_red {
            *v = v.scale(1.0 / nx);
        }
        let phys_res = phys_nep.relative_residual(omega_m, &x_red);
        if phys_res > 1e-6 {
            continue;
        }

        // Unconjugated left eigenvector y (y == x when reciprocal Lorentz symmetry holds)
        let y_red =
            if !is_non_symmetric { x_red.clone() } else { left_eigenvector_transpose_nep(phys_nep, omega_m, &x_red) };

        // Compute T'(omega_m) x_red
        tp_x.fill(c(0.0, 0.0));
        for dt in deriv_terms {
            dt.matrix.spmv(&x_red, &mut tmp);
            let f_d = (dt.df)(omega_m);
            for (dst, &tv) in tp_x.iter_mut().zip(&tmp) {
                *dst += f_d * tv;
            }
        }
        // Unconjugated reaction bilinear form y^T T'(omega_m) x (via dotu, NEVER dotc!)
        let y_tp_x = dotu(&y_red, &tp_x);
        let norm_sauvan = -y_tp_x / (omega_m * MU0);

        let x_full = red.expand(&x_red);
        let (ci_probe, probe_point, e_x_probe) = eval_probe(&x_full, config.probe)?;
        let e_y_probe = if !is_non_symmetric {
            e_x_probe
        } else {
            let y_full = red.expand(&y_red);
            eval_probe(&y_full, Some(probe_point))?.2
        };

        // Unit dipole orientation u
        let dipole = resolve_qnm_dipole(config.dipole, &e_x_probe)?;

        let e_x_u = e_x_probe[0] * dipole[0] + e_x_probe[1] * dipole[1] + e_x_probe[2] * dipole[2];
        let e_y_u = e_y_probe[0] * dipole[0] + e_y_probe[1] * dipole[1] + e_y_probe[2] * dipole[2];

        let dom_probe = cell_labels[ci_probe];
        let eps_r_tensor = if let Some(disp) = domain_dispersions.get(&dom_probe) {
            disp.eval_tensor(omega_m)
        } else {
            let mut ep = complex_eps_c3(
                eps_static_re.get_cell(cell_labels, ci_probe),
                eps_static_im.get_cell(cell_labels, ci_probe),
            );
            if let Some(sig_prop) = sigma_phys {
                if !pml_cells[ci_probe] {
                    let sig = sig_prop.get_cell(cell_labels, ci_probe);
                    for a in 0..3 {
                        for b in 0..3 {
                            if sig[a][b] != 0.0 {
                                ep[a][b] -= c(0.0, sig[a][b] / EPS0) / omega_m;
                            }
                        }
                    }
                }
            }
            ep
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
        (a.0.freq_hz.re - f0)
            .abs()
            .total_cmp(&(b.0.freq_hz.re - f0).abs())
            .then_with(|| a.0.freq_hz.re.total_cmp(&b.0.freq_hz.re))
            .then_with(|| a.0.freq_hz.im.total_cmp(&b.0.freq_hz.im))
    });
    pairs.truncate(n_modes);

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

/// Solves Stage 2 of the dispersive QNM pipeline: computes complex modes `\tilde{ω}_m`, unconjugated
/// Sauvan/Lalanne normalization `N_m`, complex `Ṽ_eff`, signed `Q`, and Purcell factor `F_P`.
pub fn solve_dispersive_qnm_modes(
    mesh: &Discretisation,
    asm: &DispersiveQnmAssembly,
) -> Result<DispersiveQnmSolve, String> {
    let geo = geometry(mesh);
    solve_qnm_nep_modes(
        &mesh.cell_labels,
        &asm.pml_cells,
        &asm.config,
        asm.nred,
        asm.n_modes,
        asm.f0,
        asm.omega_0,
        asm.region,
        &asm.singularities,
        &asm.phys_nep,
        &asm.deriv_terms,
        &asm.saddle_nep,
        &asm.red,
        &asm.eps_static_re,
        &asm.eps_static_im,
        None,
        &asm.domain_dispersions,
        asm.is_non_symmetric,
        |x_full, probe| eval_field_at_probe(mesh, &asm.ned, &geo, &asm.pml_cells, x_full, probe),
    )
}

/// End-to-end dispersive QNM solver producing a standard 3D `cavity` [`SolveResult`].
pub fn solve_dispersive_qnm(mesh: &Discretisation, problem: &Problem) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    let asm = assemble_dispersive_qnm(mesh, problem)?;
    let solved = solve_dispersive_qnm_modes(mesh, &asm)?;
    if solved.modes.is_empty() {
        return Err("no dispersive quasinormal modes converged inside search region".into());
    }

    let geo = geometry(mesh);
    let lamn = local_bary(3, 2);
    let nloc = lamn.len();
    let nc = mesh.n_cells();
    let nb = asm.ned.nb();
    let so = (asm.order != 2).then_some(2);
    let (axes, left_handed) = femcore::section::axes_of_3d_periodic(&problem.periodic, mesh);

    let mut solutions = Vec::with_capacity(solved.modes.len());
    let mut scalars = Vec::new();
    let mut mode_scalars = Vec::new();
    let mut diag = EmsDiag::new("toar_nleigs");
    let mut res_list = Vec::with_capacity(solved.modes.len());

    let (mut w_buf, mut cu_buf) = (Vec::new(), Vec::new());
    let mut gs = [[0.0; 3]; 4];

    for (j, (mode, x_red)) in solved.modes.iter().zip(&solved.vectors).enumerate() {
        res_list.push(mode.nonlinear_residual);
        let x = asm.red.expand(x_red);
        let mut e = vec![[c(0.0, 0.0); 3]; nc * nloc];
        let mut curl_e = vec![[c(0.0, 0.0); 3]; nc * nloc];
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
                        basis3_keyed(asm.order, &lam, &gq, &gid, &mut w_buf, &mut cu_buf);
                    }
                    None => basis3_keyed(asm.order, &lam, &gs, &gid, &mut w_buf, &mut cu_buf),
                }
                let mut val = [c(0.0, 0.0); 3];
                let mut cval = [c(0.0, 0.0); 3];
                let cdofs = asm.ned.cell_dofs(ci);
                for s in 0..nb {
                    let coef = x[cdofs[s] as usize];
                    for kk in 0..3 {
                        val[kk] += coef * w_buf[s][kk];
                        cval[kk] += coef * cu_buf[s][kk];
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
        let avg = |vals: Vec<f64>| node_average(mesh, &vals.iter().map(|v| v * s).collect::<Vec<f64>>(), 1, 2);
        let mut fields = vec![
            Field::scalar("|E|", "a.u.", avg(mag)),
            Field::scalar("Re Ex", "a.u.", avg(e.iter().map(|v| (v[0] * rot).re).collect())),
            Field::scalar("Re Ey", "a.u.", avg(e.iter().map(|v| (v[1] * rot).re).collect())),
            Field::scalar("Re Ez", "a.u.", avg(e.iter().map(|v| (v[2] * rot).re).collect())),
        ];
        if let Some(o) = so {
            for f in &mut fields {
                f.sample_order = Some(o);
            }
        }
        let mut cells = CellFields::new(mesh, 2);
        let e_scale = rot * s;
        for (k, name) in ["Ex", "Ey", "Ez"].iter().enumerate() {
            let z: Vec<C> = e.iter().map(|v| v[k] * e_scale).collect();
            cells.push_complex(*name, "a.u.", z.iter().map(|x| x.re).collect(), z.iter().map(|x| x.im).collect());
        }
        let h_pref = if (mode.omega * MU0).norm() >= 1e-100 {
            (c(0.0, 1.0) / (mode.omega * MU0)) * e_scale
        } else {
            c(0.0, 0.0)
        };
        let mut h_field = vec![[c(0.0, 0.0); 3]; nc * nloc];
        for ci in 0..nc {
            let mui = c(1.0 / *asm.mur_phys.get_cell(&mesh.cell_labels, ci), 0.0);
            for a in 0..nloc {
                let idx = ci * nloc + a;
                let ce = curl_e[idx];
                h_field[idx] = if asm.is_non_symmetric {
                    let mce = crate::mixed_ops::c3_mul_vec(asm.mu_inv.get_cell(&mesh.cell_labels, ci), ce);
                    [mce[0] * h_pref, mce[1] * h_pref, mce[2] * h_pref]
                } else {
                    [ce[0] * mui * h_pref, ce[1] * mui * h_pref, ce[2] * mui * h_pref]
                };
            }
        }
        for (k, name) in ["Hx", "Hy", "Hz"].iter().enumerate() {
            let z: Vec<C> = h_field.iter().map(|v| v[k]).collect();
            cells.push_complex(*name, "A/m", z.iter().map(|x| x.re).collect(), z.iter().map(|x| x.im).collect());
        }

        let f = mode.freq_hz;
        let label = format_qnm_mode_label(j, mode);
        solutions.push(Solution {
            label,
            fields,
            cell_fields: nyx_physics::cell_fields_of_with_order(&cells, so),
            value: Some(f.re),
            eigenvalue: Some([f.re, f.im]),
        });

        record_qnm_mode_scalars(mode, j, &mut scalars, &mut mode_scalars);
    }

    scalars.push(
        FieldFrame {
            lateral: axes[0],
            normal: axes[1],
            propagation: axes[2],
            left_handed,
            outside: crate::optical::absorbing_domains(problem),
        }
        .scalar(),
    );
    scalars.push(("toar_degree".into(), Scalar::Num(solved.degree as f64)));
    scalars.push(("toar_basis_rank".into(), Scalar::Num(solved.basis_rank as f64)));

    diag.record_mode_residuals("toar_nleigs", res_list, !solved.modes.is_empty(), Some(solved.restarts));
    let (diagnostics, error_budget) = diag.finish();
    let log = vec![format!(
        "Dispersive QNM TOAR-NLEIGS: Nedelec order {}, {} dofs ({} free), center {:.4e} Hz, degree {}, spatial rank {}, matvecs {}",
        asm.order, asm.n, asm.nred, asm.f0, solved.degree, solved.basis_rank, solved.matvecs
    )];

    Ok(SolveResult {
        physics: "ems".into(),
        study: "cavity".into(),
        order: asm.order as u8,
        dim: 3,
        solutions,
        scalars,
        mode_scalars,
        log,
        dofs: asm.n,
        seconds: t0.elapsed().as_secs_f64(),
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    })
}
