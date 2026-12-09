// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Unified lumped-element branch, Touchstone S-parameter, landing-pad projection,
//! complex-symmetric admittance stamp, and airbridge $\Pi$-network calibration models.
//!
//! Shared across both 3D tetrahedral FEM (`nyx-ems`) and 2.5D planar P-FFT/BEM solvers under the
//! time-harmonic convention $\exp(+i\omega t)$:
//!
//! * **Passive admittance signs ($\exp(+i\omega t)$):**
//!   - Capacitor: $Y_C(\omega) = +i\omega C$
//!   - Inductor: $Y_L(\omega) = \frac{1}{i\omega L} = -\frac{i}{\omega L}$
//!   - Resistor: $Y_R(\omega) = \frac{1}{R}$
//!   - Series RLC: $Z(\omega) = R + i\left(\omega L - \frac{1}{\omega C}\right)$, $Y(\omega) = 1 / Z(\omega)$
//!   - Josephson junction (linearized): $Y_{JJ}(\omega) = \frac{1}{R_J} + i\omega C_J + \frac{|\cos(\pi \Phi_{\text{ext}}/\Phi_0)|}{i\omega L_{J,0}}$
//! * **Scattering-to-admittance conversion ($\exp(+i\omega t)$):**
//!   $$Y(\omega) = Z_0^{-1} (I - S(\omega)) (I + S(\omega))^{-1}$$
//! * **Landing-pad projection & divergence column sign:**
//!   $$D^{\text{br}}_{t,b} = w_{\text{end}, t} - w_{\text{start}, t} \implies -\big(D^{\text{br}}\big)^T \boldsymbol{\phi} = \phi_{\text{start}} - \phi_{\text{end}}$$
//! * **Stepped airbridge calibration (`SQuADDS S3.4`):**
//!   Models a CPW crossover airbridge of deck width $W_{\text{br}}$, deck clearance height $h_{\text{br}}$,
//!   center conductor width $W_{\text{sig}}$, slot gap $g$, and arch span $\ell_{\text{span}}$ as a passive
//!   symmetric [`BranchModel::PiNetwork`] with crossover capacitance $C_{\text{br}} = C_{\text{pp}} + C_{\text{fringe}}$,
//!   arch inductance $L_{\text{arch}}$, and arch resistance $R_{\text{arch}}$.

use crate::error::Error;
use femcore::linalg::C64;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Vacuum electric permittivity $\varepsilon_0$ in F/m (`CODATA 2018`).
pub const EPS0: f64 = 8.854_187_812_8e-12;
/// Vacuum magnetic permeability $\mu_0 = 4\pi \times 10^{-7}$ in H/m.
pub const MU0: f64 = 4.0 * PI * 1.0e-7;
/// Planck constant $h$ in J*s.
pub const PLANCK_H: f64 = 6.626_070_15e-34;
/// Elementary charge $e$ in C.
pub const E_CHARGE: f64 = 1.602_176_634e-19;
/// Superconducting magnetic flux quantum $\Phi_0 = h / (2e)$ in Wb.
pub const PHI0: f64 = PLANCK_H / (2.0 * E_CHARGE);

/// Scale $(\Phi_0 / (2\pi))^2 / h$ in $\text{H}\cdot\text{Hz}$ relating $L_J$ and $E_J / h$.
#[inline]
pub fn jj_flux_scale() -> f64 {
    let phi0_2pi = PHI0 / (2.0 * PI);
    (phi0_2pi * phi0_2pi) / PLANCK_H
}

#[inline]
fn c64(re: f64, im: f64) -> C64 {
    C64::new(re, im)
}

#[inline]
fn check_finite(val: f64, ctx: &str) -> Result<(), Error> {
    if !val.is_finite() {
        return Err(Error::NonFinite(format!("{ctx} must be finite, got {val}")));
    }
    Ok(())
}

#[inline]
fn check_non_negative(val: f64, ctx: &str) -> Result<(), Error> {
    check_finite(val, ctx)?;
    if val < 0.0 {
        return Err(Error::invalid(format!("{ctx} must be >= 0, got {val}")));
    }
    Ok(())
}

#[inline]
fn check_positive(val: f64, ctx: &str) -> Result<(), Error> {
    check_finite(val, ctx)?;
    if val <= 0.0 {
        return Err(Error::invalid(format!("{ctx} must be > 0, got {val}")));
    }
    Ok(())
}

#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}

/// Physical model attached to a directed [`LumpedBranch`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum BranchModel {
    /// Thevenin port termination/source with characteristic impedance $Z_0 > 0$ ($\Omega$)
    /// and open-circuit phasor source voltage `[re, im]` (V).
    TheveninPort { z0_ohm: f64, source_v: [f64; 2] },
    /// Linearized Josephson junction or flux-tunable symmetric DC-SQUID branch.
    ///
    /// `r_j_ohm == 0.0` denotes a lossless/open resistive shunt ($G_J = 0$). At least one of
    /// `l_j_h > 0`, `e_j_hz > 0`, or `c_j_f > 0` must hold. `squid_flux_phi0` ($\Phi_{\text{ext}}/\Phi_0$)
    /// scales the effective inverse Josephson inductance by $|\cos(\pi \Phi_{\text{ext}}/\Phi_0)|$.
    JosephsonJunction { l_j_h: f64, c_j_f: f64, r_j_ohm: f64, e_j_hz: f64, squid_flux_phi0: f64 },
    /// Passive 1-port RLC branch in either series (`series = true`) or parallel (`series = false`) topology.
    ///
    /// Zero values indicate an absent component (shorted/bypassed in series, open in parallel), with at
    /// least one positive element among `r_ohm`, `l_h`, `c_f`.
    Rlc { r_ohm: f64, l_h: f64, c_f: f64, series: bool },
    /// Passive 2-port $\Pi$-network with series arm `(r_series_ohm, l_series_h, c_series_f)` between
    /// `start` and `end`, and parallel shunt arms `(g_shunt_*, c_shunt_*)` at `start` and `end` to ground.
    ///
    /// When all three series fields are `0.0`, the series arm is open ($Y_{\text{series}} = 0$);
    /// when any series field is positive, `c_series_f == 0.0` means no series blocking capacitor.
    PiNetwork {
        r_series_ohm: f64,
        l_series_h: f64,
        c_series_f: f64,
        g_shunt_start_s: f64,
        c_shunt_start_f: f64,
        g_shunt_end_s: f64,
        c_shunt_end_f: f64,
    },
    /// Tabulated 1-port or 2-port scattering network (`.s1p` / `.s2p`) with strictly ascending `freqs_hz`
    /// and row-major `[re, im]` scattering entries (`n_ports * n_ports` per frequency point).
    TabulatedSParam { name: String, z0_ohm: f64, n_ports: usize, freqs_hz: Vec<f64>, s_params: Vec<Vec<[f64; 2]>> },
}

impl BranchModel {
    /// Parses a Touchstone `.s1p` or `.s2p` string into [`BranchModel::TabulatedSParam`].
    pub fn from_touchstone(name: &str, text: &str) -> Result<Self, Error> {
        TouchstoneNetwork::parse_str(name, text).map(BranchModel::from)
    }

    /// Returns `true` when this branch is intrinsically a 2-port element (`PiNetwork` or 2-port `.s2p`).
    pub fn is_two_port(&self) -> bool {
        matches!(self, BranchModel::PiNetwork { .. } | BranchModel::TabulatedSParam { n_ports: 2, .. })
    }

    /// Returns `(z0_ohm, source_v)` when this branch is a [`BranchModel::TheveninPort`].
    pub fn thevenin_source(&self) -> Option<(f64, [f64; 2])> {
        match *self {
            BranchModel::TheveninPort { z0_ohm, source_v } => Some((z0_ohm, source_v)),
            _ => None,
        }
    }

    /// Validates parameter positivity, finiteness, and Touchstone passivity (`tol = 1e-9`).
    pub fn validate(&self) -> Result<(), Error> {
        match self {
            BranchModel::TheveninPort { z0_ohm, source_v } => {
                check_positive(*z0_ohm, "TheveninPort.z0_ohm")?;
                check_finite(source_v[0], "TheveninPort.source_v[0]")?;
                check_finite(source_v[1], "TheveninPort.source_v[1]")?;
                Ok(())
            }
            BranchModel::JosephsonJunction { l_j_h, c_j_f, r_j_ohm, e_j_hz, squid_flux_phi0 } => {
                check_non_negative(*l_j_h, "JosephsonJunction.l_j_h")?;
                check_non_negative(*c_j_f, "JosephsonJunction.c_j_f")?;
                check_non_negative(*r_j_ohm, "JosephsonJunction.r_j_ohm")?;
                check_non_negative(*e_j_hz, "JosephsonJunction.e_j_hz")?;
                check_finite(*squid_flux_phi0, "JosephsonJunction.squid_flux_phi0")?;
                if *l_j_h <= 0.0 && *e_j_hz <= 0.0 && *c_j_f <= 0.0 {
                    return Err(Error::invalid(
                        "JosephsonJunction requires at least one of l_j_h > 0, e_j_hz > 0, or c_j_f > 0",
                    ));
                }
                Ok(())
            }
            BranchModel::Rlc { r_ohm, l_h, c_f, .. } => {
                check_non_negative(*r_ohm, "Rlc.r_ohm")?;
                check_non_negative(*l_h, "Rlc.l_h")?;
                check_non_negative(*c_f, "Rlc.c_f")?;
                if *r_ohm <= 0.0 && *l_h <= 0.0 && *c_f <= 0.0 {
                    return Err(Error::invalid("Rlc requires at least one of r_ohm > 0, l_h > 0, or c_f > 0"));
                }
                Ok(())
            }
            BranchModel::PiNetwork {
                r_series_ohm,
                l_series_h,
                c_series_f,
                g_shunt_start_s,
                c_shunt_start_f,
                g_shunt_end_s,
                c_shunt_end_f,
            } => {
                check_non_negative(*r_series_ohm, "PiNetwork.r_series_ohm")?;
                check_non_negative(*l_series_h, "PiNetwork.l_series_h")?;
                check_non_negative(*c_series_f, "PiNetwork.c_series_f")?;
                check_non_negative(*g_shunt_start_s, "PiNetwork.g_shunt_start_s")?;
                check_non_negative(*c_shunt_start_f, "PiNetwork.c_shunt_start_f")?;
                check_non_negative(*g_shunt_end_s, "PiNetwork.g_shunt_end_s")?;
                check_non_negative(*c_shunt_end_f, "PiNetwork.c_shunt_end_f")?;
                let active = *r_series_ohm > 0.0
                    || *l_series_h > 0.0
                    || *c_series_f > 0.0
                    || *g_shunt_start_s > 0.0
                    || *c_shunt_start_f > 0.0
                    || *g_shunt_end_s > 0.0
                    || *c_shunt_end_f > 0.0;
                if !active {
                    return Err(Error::invalid("PiNetwork requires at least one positive series or shunt element"));
                }
                Ok(())
            }
            BranchModel::TabulatedSParam { name, z0_ohm, n_ports, freqs_hz, s_params } => {
                let net =
                    TouchstoneNetwork::from_tabulated(name, *z0_ohm, *n_ports, freqs_hz.clone(), s_params.clone())?;
                const PASSIVITY_TOL: f64 = 1.0e-9;
                for &f in &net.freqs_hz {
                    if !net.is_passive_at(f, PASSIVITY_TOL) {
                        let s = net.s_matrix_at(f);
                        let sigma = spectral_norm_s(&s, net.n_ports);
                        return Err(Error::invalid(format!(
                            "TabulatedSParam '{}' violates passivity at {f:.6e} Hz (||S||_2 = {sigma:.12} > 1 + {PASSIVITY_TOL:.1e})",
                            net.name
                        )));
                    }
                }
                Ok(())
            }
        }
    }

    /// Evaluates the 1-port driving-point admittance $Y(\omega)$ (`[re, im]` in S) at angular
    /// frequency `omega > 0` (rad/s) under the $\exp(+i\omega t)$ convention.
    ///
    /// * `TheveninPort`: $1 / Z_0$ (purely real passive admittance of the port termination)
    /// * `JosephsonJunction`: $1 / R_J + i\omega C_J + |\cos(\pi \Phi_{\text{ext}}/\Phi_0)| / (i\omega L_{J,0})$
    /// * `Rlc`: $1 / (R + i(\omega L - 1/(\omega C)))$ when `series`, else $1/R + i(\omega C - 1/(\omega L))$
    /// * `PiNetwork`: exact floating-common driving-point admittance between `start` and `end`,
    ///   $Y_{\text{1port}} = Y_{\text{series}} + \frac{Y_{\text{shunt,start}} Y_{\text{shunt,end}}}{Y_{\text{shunt,start}} + Y_{\text{shunt,end}}}$
    /// * `TabulatedSParam`: `.s1p` $Y_{11} = Z_0^{-1} (1 - S_{11}) / (1 + S_{11})$ (interpolated at $f = \omega / (2\pi)$)
    pub fn admittance_1port(&self, omega: f64) -> Result<[f64; 2], Error> {
        check_positive(omega, "omega")?;
        self.validate_params_light()?;
        match self {
            BranchModel::TheveninPort { z0_ohm, .. } => Ok([1.0 / *z0_ohm, 0.0]),
            BranchModel::JosephsonJunction { l_j_h, c_j_f, r_j_ohm, e_j_hz, squid_flux_phi0 } => {
                let g_j = if *r_j_ohm > 0.0 { 1.0 / *r_j_ohm } else { 0.0 };
                let l_j_base = if *l_j_h > 0.0 {
                    *l_j_h
                } else if *e_j_hz > 0.0 {
                    jj_flux_scale() / *e_j_hz
                } else {
                    0.0
                };
                let inv_lj_eff = if l_j_base > 0.0 {
                    let u = squid_flux_phi0 - squid_flux_phi0.round();
                    let cos_u = if (u.abs() - 0.5).abs() <= f64::EPSILON { 0.0 } else { (PI * u).cos().abs() };
                    cos_u / l_j_base
                } else {
                    0.0
                };
                let b = omega * *c_j_f - inv_lj_eff / omega;
                Ok([g_j, b])
            }
            BranchModel::Rlc { r_ohm, l_h, c_f, series } => {
                let y = eval_rlc_admittance(*r_ohm, *l_h, *c_f, *series, omega)?;
                Ok([y.re, y.im])
            }
            BranchModel::PiNetwork {
                r_series_ohm,
                l_series_h,
                c_series_f,
                g_shunt_start_s,
                c_shunt_start_f,
                g_shunt_end_s,
                c_shunt_end_f,
            } => {
                let y_ser = eval_pi_series(*r_series_ohm, *l_series_h, *c_series_f, omega)?;
                let y_s1 = c64(*g_shunt_start_s, omega * *c_shunt_start_f);
                let y_s2 = c64(*g_shunt_end_s, omega * *c_shunt_end_f);
                let y_sum = y_s1 + y_s2;
                let y_shunt_series = if y_sum.norm() <= 1.0e-300 { c64(0.0, 0.0) } else { (y_s1 * y_s2) / y_sum };
                let y = y_ser + y_shunt_series;
                Ok([y.re, y.im])
            }
            BranchModel::TabulatedSParam { name, z0_ohm, n_ports, freqs_hz, s_params } => {
                if *n_ports != 1 {
                    return Err(Error::invalid(format!(
                        "TabulatedSParam '{name}' has {n_ports} ports; use admittance_2port for 2-port networks"
                    )));
                }
                let net =
                    TouchstoneNetwork::from_tabulated(name, *z0_ohm, *n_ports, freqs_hz.clone(), s_params.clone())?;
                let y11 = net.y11_at(omega / (2.0 * PI))?;
                Ok([y11.re, y11.im])
            }
        }
    }

    /// Evaluates the complex-symmetric $2\times 2$ nodal admittance matrix $Y(\omega) = Y(\omega)^T$
    /// (`[[[re, im]; 2]; 2]` in S) at angular frequency `omega > 0` (rad/s) under $\exp(+i\omega t)$.
    ///
    /// * `PiNetwork`: exact nodal matrix $\begin{pmatrix} Y_{s1}+Y_{\text{ser}} & -Y_{\text{ser}} \\ -Y_{\text{ser}} & Y_{s2}+Y_{\text{ser}} \end{pmatrix}$
    /// * `TabulatedSParam` (`n_ports == 2`): exact $Y = Z_0^{-1}(I - S)(I + S)^{-1}$; rejects non-reciprocal
    ///   networks (`|Y_01 - Y_10| > 1e-6 * max(||Y||_F, 1/Z_0)`) and enforces exact $Y_{01} = Y_{10}$.
    /// * Two-terminal floating models (`Rlc`, `JosephsonJunction`, `TheveninPort`): $\begin{pmatrix} Y & -Y \\ -Y & Y \end{pmatrix}$
    pub fn admittance_2port(&self, omega: f64) -> Result<[[[f64; 2]; 2]; 2], Error> {
        check_positive(omega, "omega")?;
        self.validate_params_light()?;
        match self {
            BranchModel::PiNetwork {
                r_series_ohm,
                l_series_h,
                c_series_f,
                g_shunt_start_s,
                c_shunt_start_f,
                g_shunt_end_s,
                c_shunt_end_f,
            } => {
                let y_ser = eval_pi_series(*r_series_ohm, *l_series_h, *c_series_f, omega)?;
                let y_s1 = c64(*g_shunt_start_s, omega * *c_shunt_start_f);
                let y_s2 = c64(*g_shunt_end_s, omega * *c_shunt_end_f);
                let y00 = y_s1 + y_ser;
                let y11 = y_s2 + y_ser;
                let y01 = -y_ser;
                Ok([[[y00.re, y00.im], [y01.re, y01.im]], [[y01.re, y01.im], [y11.re, y11.im]]])
            }
            BranchModel::TabulatedSParam { name, z0_ohm, n_ports, freqs_hz, s_params } => {
                if *n_ports != 2 {
                    return Err(Error::invalid(format!(
                        "TabulatedSParam '{name}' has {n_ports} port(s); admittance_2port requires a 2-port network"
                    )));
                }
                let net =
                    TouchstoneNetwork::from_tabulated(name, *z0_ohm, *n_ports, freqs_hz.clone(), s_params.clone())?;
                let y = net.y_matrix_at(omega / (2.0 * PI))?;
                let y_fro = (y[0][0].norm_sqr() + y[0][1].norm_sqr() + y[1][0].norm_sqr() + y[1][1].norm_sqr()).sqrt();
                let scale = y_fro.max(1.0 / *z0_ohm).max(1.0e-12);
                let asym = (y[0][1] - y[1][0]).norm();
                if asym > 1.0e-6 * scale {
                    return Err(Error::invalid(format!(
                        "TabulatedSParam '{name}' is non-reciprocal at {:.6e} Hz (|Y_12 - Y_21| = {asym:.3e} > {:.3e}); cannot stamp into complex-symmetric system",
                        omega / (2.0 * PI),
                        1.0e-6 * scale
                    )));
                }
                let y_off = (y[0][1] + y[1][0]).scale(0.5);
                Ok([[[y[0][0].re, y[0][0].im], [y_off.re, y_off.im]], [[y_off.re, y_off.im], [y[1][1].re, y[1][1].im]]])
            }
            BranchModel::TheveninPort { .. } | BranchModel::JosephsonJunction { .. } | BranchModel::Rlc { .. } => {
                let y = self.admittance_1port(omega)?;
                Ok([[y, [-y[0], -y[1]]], [[-y[0], -y[1]], y]])
            }
        }
    }

    fn validate_params_light(&self) -> Result<(), Error> {
        match self {
            BranchModel::TabulatedSParam { name, z0_ohm, n_ports, freqs_hz, s_params } => {
                TouchstoneNetwork::from_tabulated(name, *z0_ohm, *n_ports, freqs_hz.clone(), s_params.clone())
                    .map(|_| ())
            }
            _ => self.validate(),
        }
    }
}

fn eval_rlc_admittance(r_ohm: f64, l_h: f64, c_f: f64, series: bool, omega: f64) -> Result<C64, Error> {
    if series {
        let xl = if l_h > 0.0 { omega * l_h } else { 0.0 };
        let xc = if c_f > 0.0 { 1.0 / (omega * c_f) } else { 0.0 };
        let z = c64(r_ohm, xl - xc);
        let z2 = z.norm_sqr();
        if !z2.is_finite() || z2 <= 1.0e-60 {
            return Err(Error::invalid(format!(
                "series RLC is at short-circuit resonance (Z = 0) at omega = {omega:.6e} rad/s"
            )));
        }
        Ok(c64(1.0, 0.0) / z)
    } else {
        let g = if r_ohm > 0.0 { 1.0 / r_ohm } else { 0.0 };
        let bc = omega * c_f;
        let bl = if l_h > 0.0 { 1.0 / (omega * l_h) } else { 0.0 };
        Ok(c64(g, bc - bl))
    }
}

fn eval_pi_series(r_series_ohm: f64, l_series_h: f64, c_series_f: f64, omega: f64) -> Result<C64, Error> {
    if r_series_ohm == 0.0 && l_series_h == 0.0 && c_series_f == 0.0 {
        return Ok(c64(0.0, 0.0));
    }
    eval_rlc_admittance(r_series_ohm, l_series_h, c_series_f, true, omega)
}

#[derive(Clone, Copy)]
enum TouchstoneFormat {
    Ri,
    Ma,
    Db,
}

/// Touchstone `.s1p` / `.s2p` network parser, interpolator, passivity checker, and $S \to Y$ converter.
///
/// Interpolation linearly blends real and imaginary entries across adjacent frequency samples
/// (preserving passivity via convexity of $\|S\|_2 \le 1$). The default accessors (`s_matrix_at`,
/// `s11_at`) clamp cleanly at `[freqs_hz[0], freqs_hz.last()]`, while `*_strict` variants return
/// `Error::Invalid` outside the tabulated frequency span.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TouchstoneNetwork {
    pub name: String,
    pub z0_ohm: f64,
    pub n_ports: usize,
    pub freqs_hz: Vec<f64>,
    /// Row-major `[re, im]` scattering entries per frequency (`len == n_ports * n_ports`).
    pub s_params: Vec<Vec<[f64; 2]>>,
}

impl TouchstoneNetwork {
    /// Parses a Touchstone v1.1 (or basic v2) `.s1p` or `.s2p` string.
    ///
    /// Supports `!` comments, option line `# [Hz|kHz|MHz|GHz] [S|Y|Z] [RI|MA|DB] R <z0>`,
    /// Touchstone v1.1 `freq S11 S21 S12 S22` ordering, single-line 9-float `.s2p` rows, and
    /// multi-line `.s2p` records.
    pub fn parse_str(name: &str, text: &str) -> Result<Self, Error> {
        if name.trim().is_empty() {
            return Err(Error::invalid("TouchstoneNetwork name must be non-empty"));
        }
        let mut freq_scale = 1.0e9_f64; // Touchstone v1.1 default: GHz
        let mut param_kind = 'S';
        let mut fmt = TouchstoneFormat::Ma;
        let mut z0_ohm = 50.0_f64;
        let mut hdr_n_ports: Option<usize> = None;
        let mut two_port_21_12 = true;
        let mut v2_refs: Vec<f64> = Vec::new();
        let mut in_reference = false;
        let mut data_lines: Vec<(usize, Vec<f64>)> = Vec::new();

        for (line_idx, raw_line) in text.lines().enumerate() {
            let line_no = line_idx + 1;
            let stripped = raw_line.split('!').next().unwrap_or("").trim();
            if stripped.is_empty() {
                continue;
            }
            if let Some(opt_rest) = stripped.strip_prefix('#') {
                in_reference = false;
                let toks: Vec<&str> = opt_rest.split_whitespace().collect();
                let mut i = 0;
                while i < toks.len() {
                    match toks[i].to_ascii_uppercase().as_str() {
                        "HZ" => freq_scale = 1.0,
                        "KHZ" => freq_scale = 1.0e3,
                        "MHZ" => freq_scale = 1.0e6,
                        "GHZ" => freq_scale = 1.0e9,
                        "S" => param_kind = 'S',
                        "Y" => param_kind = 'Y',
                        "Z" => param_kind = 'Z',
                        "RI" => fmt = TouchstoneFormat::Ri,
                        "MA" => fmt = TouchstoneFormat::Ma,
                        "DB" => fmt = TouchstoneFormat::Db,
                        "R" => {
                            let mut r_vals = Vec::new();
                            while i + 1 < toks.len() {
                                if let Ok(val) = toks[i + 1].parse::<f64>() {
                                    check_positive(val, &format!("Touchstone reference impedance on line {line_no}"))?;
                                    r_vals.push(val);
                                    i += 1;
                                } else {
                                    break;
                                }
                            }
                            if r_vals.is_empty() {
                                return Err(Error::invalid(format!(
                                    "Touchstone option 'R' requires reference impedance on line {line_no}"
                                )));
                            }
                            if r_vals.len() > 2 {
                                return Err(Error::invalid(format!(
                                    "TouchstoneNetwork supports at most 2 ports, got {} R values on line {line_no}",
                                    r_vals.len()
                                )));
                            }
                            if r_vals.len() == 2 && (r_vals[0] - r_vals[1]).abs() > 1.0e-12 * r_vals[0].max(r_vals[1]) {
                                return Err(Error::invalid(format!(
                                    "TouchstoneNetwork requires uniform port reference impedance z0_ohm, got {:?}",
                                    r_vals
                                )));
                            }
                            z0_ohm = r_vals[0];
                        }
                        other => {
                            return Err(Error::invalid(format!(
                                "unrecognized Touchstone option token '{other}' on line {line_no}"
                            )));
                        }
                    }
                    i += 1;
                }
                continue;
            }
            if let Some(after_open) = stripped.strip_prefix('[') {
                in_reference = false;
                let Some(close_pos) = after_open.find(']') else {
                    return Err(Error::invalid(format!("malformed Touchstone v2 keyword on line {line_no}")));
                };
                let kw = after_open[..close_pos].trim().to_ascii_lowercase();
                let rest = after_open[close_pos + 1..].trim();
                match kw.as_str() {
                    "version" | "number of frequencies" | "network data" | "matrix format" | "noise frequency" => {}
                    "end" => break,
                    "number of ports" => {
                        let p: usize = rest.parse().map_err(|_| {
                            Error::invalid(format!("invalid [Number of Ports] '{rest}' on line {line_no}"))
                        })?;
                        if p != 1 && p != 2 {
                            return Err(Error::invalid(format!(
                                "TouchstoneNetwork supports only 1 or 2 ports, got {p} on line {line_no}"
                            )));
                        }
                        hdr_n_ports = Some(p);
                    }
                    "two-port data order" => match rest.to_ascii_lowercase().as_str() {
                        "21_12" => two_port_21_12 = true,
                        "12_21" => two_port_21_12 = false,
                        _ => {
                            return Err(Error::invalid(format!(
                                "unsupported [Two-Port Data Order] '{rest}' on line {line_no}"
                            )));
                        }
                    },
                    "reference" => {
                        in_reference = true;
                        parse_touchstone_ref_tokens(rest.split_whitespace(), line_no, &mut v2_refs)?;
                    }
                    _ => {}
                }
                continue;
            }

            let toks: Vec<&str> = stripped.split_whitespace().collect();
            if in_reference {
                parse_touchstone_ref_tokens(toks.into_iter(), line_no, &mut v2_refs)?;
                continue;
            }
            let mut row = Vec::with_capacity(toks.len());
            for tok in toks {
                let val: f64 = tok.parse().map_err(|_| {
                    Error::invalid(format!("invalid Touchstone numeric token '{tok}' on line {line_no}"))
                })?;
                check_finite(val, &format!("Touchstone value on line {line_no}"))?;
                row.push(val);
            }
            data_lines.push((line_no, row));
        }

        if data_lines.is_empty() {
            return Err(Error::invalid("Touchstone file contains no data records"));
        }

        let n_ports = if let Some(p) = hdr_n_ports {
            p
        } else if data_lines.iter().all(|(_, r)| r.len() == 3) {
            1
        } else {
            2
        };

        if !v2_refs.is_empty() {
            if v2_refs.len() != n_ports {
                return Err(Error::invalid(format!(
                    "Touchstone [Reference] count ({}) does not match {n_ports} port(s)",
                    v2_refs.len()
                )));
            }
            if n_ports == 2 && (v2_refs[0] - v2_refs[1]).abs() > 1.0e-12 * v2_refs[0].max(v2_refs[1]) {
                return Err(Error::invalid(format!(
                    "TouchstoneNetwork requires uniform port reference impedance z0_ohm, got {:?}",
                    v2_refs
                )));
            }
            z0_ohm = v2_refs[0];
        }

        let stride = 1 + 2 * n_ports * n_ports;
        let mut records: Vec<(usize, Vec<f64>)> = Vec::new();
        let mut cur: Option<(usize, Vec<f64>)> = None;
        for (line_no, vals) in data_lines {
            match &mut cur {
                None => {
                    if vals.len() > stride {
                        return Err(Error::invalid(format!(
                            "Touchstone {n_ports}-port record on line {line_no} has {} tokens (expected <= {stride})",
                            vals.len()
                        )));
                    }
                    if vals.len() == stride {
                        records.push((line_no, vals));
                    } else {
                        cur = Some((line_no, vals));
                    }
                }
                Some((start_line, buf)) => {
                    buf.extend_from_slice(&vals);
                    if buf.len() > stride {
                        return Err(Error::invalid(format!(
                            "Touchstone {n_ports}-port record starting at line {start_line} exceeds stride {stride} (got {} values; check port count)",
                            buf.len()
                        )));
                    }
                    if buf.len() == stride {
                        let (_, done) = cur.take().unwrap();
                        records.push((line_no, done));
                    }
                }
            }
        }
        if let Some((start_line, buf)) = cur {
            return Err(Error::invalid(format!(
                "incomplete Touchstone {n_ports}-port record starting at line {start_line} (got {} of {stride} values)",
                buf.len()
            )));
        }

        let mut freqs_hz = Vec::with_capacity(records.len());
        let mut s_params = Vec::with_capacity(records.len());
        for (line_no, rec) in records {
            let f_hz = rec[0] * freq_scale;
            check_non_negative(f_hz, &format!("Touchstone frequency on line {line_no}"))?;
            if let Some(&prev) = freqs_hz.last() {
                if f_hz <= prev {
                    return Err(Error::invalid(format!(
                        "Touchstone frequencies must be strictly ascending (line {line_no}: {f_hz:e} <= {prev:e})"
                    )));
                }
            }
            freqs_hz.push(f_hz);

            let mat = match n_ports {
                1 => {
                    let v = decode_touchstone_pair(rec[1], rec[2], fmt, line_no)?;
                    let s11 = match param_kind {
                        'S' => v,
                        'Y' => y_to_s_1port(v, z0_ohm)?,
                        'Z' => {
                            if v.norm() <= 1.0e-30 {
                                c64(-1.0, 0.0)
                            } else {
                                y_to_s_1port(c64(1.0, 0.0) / v, z0_ohm)?
                            }
                        }
                        _ => unreachable!(),
                    };
                    vec![[s11.re, s11.im]]
                }
                2 => {
                    let p0 = decode_touchstone_pair(rec[1], rec[2], fmt, line_no)?;
                    let p1 = decode_touchstone_pair(rec[3], rec[4], fmt, line_no)?;
                    let p2 = decode_touchstone_pair(rec[5], rec[6], fmt, line_no)?;
                    let p3 = decode_touchstone_pair(rec[7], rec[8], fmt, line_no)?;
                    let (s12, s21) = if two_port_21_12 { (p2, p1) } else { (p1, p2) };
                    let raw = [[p0, s12], [s21, p3]];
                    let s = match param_kind {
                        'S' => raw,
                        'Y' => y_to_s_2port(raw, z0_ohm)?,
                        'Z' => z_to_s_2port(raw, z0_ohm)?,
                        _ => unreachable!(),
                    };
                    vec![
                        [s[0][0].re, s[0][0].im],
                        [s[0][1].re, s[0][1].im],
                        [s[1][0].re, s[1][0].im],
                        [s[1][1].re, s[1][1].im],
                    ]
                }
                _ => unreachable!(),
            };
            s_params.push(mat);
        }

        Self::from_tabulated(name, z0_ohm, n_ports, freqs_hz, s_params)
    }

    /// Constructs and validates a [`TouchstoneNetwork`] from tabulated frequencies and row-major S-parameters.
    pub fn from_tabulated(
        name: &str,
        z0_ohm: f64,
        n_ports: usize,
        freqs_hz: Vec<f64>,
        s_params: Vec<Vec<[f64; 2]>>,
    ) -> Result<Self, Error> {
        if name.trim().is_empty() {
            return Err(Error::invalid("TabulatedSParam name must be non-empty"));
        }
        check_positive(z0_ohm, "TabulatedSParam.z0_ohm")?;
        if n_ports != 1 && n_ports != 2 {
            return Err(Error::invalid(format!("TabulatedSParam.n_ports must be 1 or 2, got {n_ports}")));
        }
        if freqs_hz.is_empty() {
            return Err(Error::invalid("TabulatedSParam.freqs_hz must be non-empty"));
        }
        if s_params.len() != freqs_hz.len() {
            return Err(Error::invalid(format!(
                "TabulatedSParam freqs_hz length ({}) does not match s_params length ({})",
                freqs_hz.len(),
                s_params.len()
            )));
        }
        for (i, &f) in freqs_hz.iter().enumerate() {
            check_non_negative(f, &format!("TabulatedSParam.freqs_hz[{i}]"))?;
            if i > 0 && f <= freqs_hz[i - 1] {
                return Err(Error::invalid(format!(
                    "TabulatedSParam.freqs_hz must be strictly increasing (index {i}: {f:e} <= {:e})",
                    freqs_hz[i - 1]
                )));
            }
        }
        let expected_entries = n_ports * n_ports;
        for (i, row) in s_params.iter().enumerate() {
            if row.len() != expected_entries {
                return Err(Error::invalid(format!(
                    "TabulatedSParam.s_params[{i}] has {} entries, expected {expected_entries}",
                    row.len()
                )));
            }
            for (j, &[re, im]) in row.iter().enumerate() {
                check_finite(re, &format!("TabulatedSParam.s_params[{i}][{j}][0]"))?;
                check_finite(im, &format!("TabulatedSParam.s_params[{i}][{j}][1]"))?;
            }
        }
        Ok(Self { name: name.to_string(), z0_ohm, n_ports, freqs_hz, s_params })
    }

    /// Converts this network into [`BranchModel::TabulatedSParam`].
    pub fn to_branch_model(&self) -> BranchModel {
        BranchModel::TabulatedSParam {
            name: self.name.clone(),
            z0_ohm: self.z0_ohm,
            n_ports: self.n_ports,
            freqs_hz: self.freqs_hz.clone(),
            s_params: self.s_params.clone(),
        }
    }

    /// Consumes this network and converts it into [`BranchModel::TabulatedSParam`].
    pub fn into_branch_model(self) -> BranchModel {
        BranchModel::TabulatedSParam {
            name: self.name,
            z0_ohm: self.z0_ohm,
            n_ports: self.n_ports,
            freqs_hz: self.freqs_hz,
            s_params: self.s_params,
        }
    }

    /// Returns `(f_min_hz, f_max_hz)` of the tabulated frequency grid.
    pub fn freq_range_hz(&self) -> (f64, f64) {
        (self.freqs_hz[0], self.freqs_hz[self.freqs_hz.len() - 1])
    }

    /// Returns `true` when `freq_hz` lies within `[f_min_hz, f_max_hz]`.
    pub fn is_in_range(&self, freq_hz: f64) -> bool {
        let (lo, hi) = self.freq_range_hz();
        freq_hz.is_finite() && freq_hz >= lo && freq_hz <= hi
    }

    /// Evaluates the $2\times 2$ scattering matrix at `freq_hz` via linear complex interpolation,
    /// clamping cleanly to endpoint values outside `[f_min_hz, f_max_hz]`.
    ///
    /// For 1-port networks, returns `[[S11, 0], [0, 0]]`.
    pub fn s_matrix_at(&self, freq_hz: f64) -> [[C64; 2]; 2] {
        if !freq_hz.is_finite() {
            let nan = c64(f64::NAN, f64::NAN);
            return [[nan, nan], [nan, nan]];
        }
        let n = self.freqs_hz.len();
        if n == 1 || freq_hz <= self.freqs_hz[0] {
            return unpack_s_row(&self.s_params[0], self.n_ports);
        }
        if freq_hz >= self.freqs_hz[n - 1] {
            return unpack_s_row(&self.s_params[n - 1], self.n_ports);
        }
        let hi = self.freqs_hz.partition_point(|&f| f <= freq_hz).clamp(1, n - 1);
        let lo = hi - 1;
        let f_lo = self.freqs_hz[lo];
        let f_hi = self.freqs_hz[hi];
        let t = ((freq_hz - f_lo) / (f_hi - f_lo)).clamp(0.0, 1.0);
        let a = unpack_s_row(&self.s_params[lo], self.n_ports);
        let b = unpack_s_row(&self.s_params[hi], self.n_ports);
        [
            [a[0][0].scale(1.0 - t) + b[0][0].scale(t), a[0][1].scale(1.0 - t) + b[0][1].scale(t)],
            [a[1][0].scale(1.0 - t) + b[1][0].scale(t), a[1][1].scale(1.0 - t) + b[1][1].scale(t)],
        ]
    }

    /// Evaluates $S_{11}$ at `freq_hz` via linear complex interpolation (clamped at endpoints).
    pub fn s11_at(&self, freq_hz: f64) -> C64 {
        self.s_matrix_at(freq_hz)[0][0]
    }

    /// Strict-bounds variant of [`Self::s_matrix_at`] returning `Error::Invalid` outside `[f_min, f_max]`.
    pub fn s_matrix_at_strict(&self, freq_hz: f64) -> Result<[[C64; 2]; 2], Error> {
        check_finite(freq_hz, "freq_hz")?;
        if !self.is_in_range(freq_hz) {
            let (lo, hi) = self.freq_range_hz();
            return Err(Error::invalid(format!(
                "frequency {freq_hz:.6e} Hz is outside Touchstone '{}' range [{lo:.6e}, {hi:.6e}] Hz",
                self.name
            )));
        }
        Ok(self.s_matrix_at(freq_hz))
    }

    /// Strict-bounds variant of [`Self::s11_at`] returning `Error::Invalid` outside `[f_min, f_max]`.
    pub fn s11_at_strict(&self, freq_hz: f64) -> Result<C64, Error> {
        Ok(self.s_matrix_at_strict(freq_hz)?[0][0])
    }

    /// Exact passivity check at `freq_hz`: verifies $\|S\|_2 \le 1 + \text{tol}$ via the smallest
    /// eigenvalue of the Hermitian matrix $I - S^H S$ ($\lambda_{\min} = 1 - \sigma_{\max}(S)^2$).
    pub fn is_passive_at(&self, freq_hz: f64, tol: f64) -> bool {
        if !freq_hz.is_finite() || !tol.is_finite() {
            return false;
        }
        let s = self.s_matrix_at(freq_hz);
        let sigma = spectral_norm_s(&s, self.n_ports);
        sigma.is_finite() && sigma <= 1.0 + tol
    }

    /// Checks reciprocity $|S_{12} - S_{21}| \le \text{tol} \cdot \max(\|S\|_F, 1.0)$ at `freq_hz`.
    pub fn is_reciprocal_at(&self, freq_hz: f64, tol: f64) -> bool {
        if !freq_hz.is_finite() || !tol.is_finite() || tol < 0.0 {
            return false;
        }
        if self.n_ports == 1 {
            return true;
        }
        let s = self.s_matrix_at(freq_hz);
        let fro = (s[0][0].norm_sqr() + s[0][1].norm_sqr() + s[1][0].norm_sqr() + s[1][1].norm_sqr()).sqrt();
        (s[0][1] - s[1][0]).norm() <= tol * fro.max(1.0)
    }

    /// Converts 1-port $S_{11}(\text{freq\_hz})$ to admittance $Y_{11} = Z_0^{-1} (1 - S_{11}) / (1 + S_{11})$.
    pub fn y11_at(&self, freq_hz: f64) -> Result<C64, Error> {
        check_finite(freq_hz, "freq_hz")?;
        s_to_y_1port(self.s11_at(freq_hz), self.z0_ohm)
    }

    /// Converts 2-port $S(\text{freq\_hz})$ to exact $2\times 2$ nodal admittance
    /// $Y(\omega) = Z_0^{-1} (I - S)(I + S)^{-1}$ under $\exp(+i\omega t)$.
    pub fn y_matrix_at(&self, freq_hz: f64) -> Result<[[C64; 2]; 2], Error> {
        check_finite(freq_hz, "freq_hz")?;
        if self.n_ports != 2 {
            return Err(Error::invalid(format!(
                "TouchstoneNetwork '{}' has {} port(s); y_matrix_at requires a 2-port network",
                self.name, self.n_ports
            )));
        }
        s_to_y_2port(self.s_matrix_at(freq_hz), self.z0_ohm)
    }
}

impl From<TouchstoneNetwork> for BranchModel {
    fn from(net: TouchstoneNetwork) -> Self {
        net.into_branch_model()
    }
}

/// Converts a 1-port scattering coefficient $S_{11}$ to admittance $Y_{11} = Z_0^{-1} (1 - S_{11}) / (1 + S_{11})$.
pub fn s_to_y_1port(s11: C64, z0_ohm: f64) -> Result<C64, Error> {
    check_positive(z0_ohm, "z0_ohm")?;
    if !s11.is_finite() {
        return Err(Error::NonFinite("S11 must be finite".into()));
    }
    let denom = c64(1.0, 0.0) + s11;
    if denom.norm() <= 1.0e-13 * (1.0 + s11.norm()) {
        return Err(Error::invalid("singular 1-port S -> Y conversion: (1 + S11) is zero"));
    }
    Ok(((c64(1.0, 0.0) - s11) / denom).scale(1.0 / z0_ohm))
}

/// Converts a 1-port admittance $Y_{11}$ to scattering coefficient $S_{11} = (1 - Z_0 Y_{11}) / (1 + Z_0 Y_{11})$.
pub fn y_to_s_1port(y11: C64, z0_ohm: f64) -> Result<C64, Error> {
    check_positive(z0_ohm, "z0_ohm")?;
    if !y11.is_finite() {
        return Err(Error::NonFinite("Y11 must be finite".into()));
    }
    let yn = y11.scale(z0_ohm);
    let denom = c64(1.0, 0.0) + yn;
    if denom.norm() <= 1.0e-13 * (1.0 + yn.norm()) {
        return Err(Error::invalid("singular 1-port Y -> S conversion: (1 + Z0 * Y11) is zero"));
    }
    Ok((c64(1.0, 0.0) - yn) / denom)
}

/// Converts a $2\times 2$ scattering matrix $S$ at reference impedance $Z_0$ to admittance
/// $Y = Z_0^{-1} (I - S)(I + S)^{-1}$ under $\exp(+i\omega t)$.
pub fn s_to_y_2port(s: [[C64; 2]; 2], z0_ohm: f64) -> Result<[[C64; 2]; 2], Error> {
    check_positive(z0_ohm, "z0_ohm")?;
    let a = [[c64(1.0, 0.0) + s[0][0], s[0][1]], [s[1][0], c64(1.0, 0.0) + s[1][1]]];
    let b = [[c64(1.0, 0.0) - s[0][0], -s[0][1]], [-s[1][0], c64(1.0, 0.0) - s[1][1]]];
    let a_inv = inv_2x2(a, "singular 2-port S -> Y conversion: (I + S) is singular")?;
    let yn = mul_2x2(b, a_inv);
    let inv_z0 = 1.0 / z0_ohm;
    Ok([[yn[0][0].scale(inv_z0), yn[0][1].scale(inv_z0)], [yn[1][0].scale(inv_z0), yn[1][1].scale(inv_z0)]])
}

/// Converts a $2\times 2$ nodal admittance matrix $Y$ at reference impedance $Z_0$ to scattering
/// $S = (I - Z_0 Y)(I + Z_0 Y)^{-1}$ under $\exp(+i\omega t)$.
pub fn y_to_s_2port(y: [[C64; 2]; 2], z0_ohm: f64) -> Result<[[C64; 2]; 2], Error> {
    check_positive(z0_ohm, "z0_ohm")?;
    let yn = [[y[0][0].scale(z0_ohm), y[0][1].scale(z0_ohm)], [y[1][0].scale(z0_ohm), y[1][1].scale(z0_ohm)]];
    let a = [[c64(1.0, 0.0) + yn[0][0], yn[0][1]], [yn[1][0], c64(1.0, 0.0) + yn[1][1]]];
    let b = [[c64(1.0, 0.0) - yn[0][0], -yn[0][1]], [-yn[1][0], c64(1.0, 0.0) - yn[1][1]]];
    let a_inv = inv_2x2(a, "singular 2-port Y -> S conversion: (I + Z0 * Y) is singular")?;
    Ok(mul_2x2(b, a_inv))
}

fn z_to_s_2port(z: [[C64; 2]; 2], z0_ohm: f64) -> Result<[[C64; 2]; 2], Error> {
    check_positive(z0_ohm, "z0_ohm")?;
    let inv_z0 = 1.0 / z0_ohm;
    let zn = [[z[0][0].scale(inv_z0), z[0][1].scale(inv_z0)], [z[1][0].scale(inv_z0), z[1][1].scale(inv_z0)]];
    let a = [[zn[0][0] + c64(1.0, 0.0), zn[0][1]], [zn[1][0], zn[1][1] + c64(1.0, 0.0)]];
    let b = [[zn[0][0] - c64(1.0, 0.0), zn[0][1]], [zn[1][0], zn[1][1] - c64(1.0, 0.0)]];
    let a_inv = inv_2x2(a, "singular 2-port Z -> S conversion: (Z/Z0 + I) is singular")?;
    Ok(mul_2x2(b, a_inv))
}

fn inv_2x2(a: [[C64; 2]; 2], err_msg: &str) -> Result<[[C64; 2]; 2], Error> {
    for row in &a {
        for v in row {
            if !v.is_finite() {
                return Err(Error::NonFinite("2x2 complex matrix contains NaN or Inf".into()));
            }
        }
    }
    let det = a[0][0] * a[1][1] - a[0][1] * a[1][0];
    let a_fro2 = a[0][0].norm_sqr() + a[0][1].norm_sqr() + a[1][0].norm_sqr() + a[1][1].norm_sqr();
    if !det.is_finite() || det.norm() <= 1.0e-13 * a_fro2.max(1.0) {
        return Err(Error::invalid(err_msg));
    }
    let inv_det = c64(1.0, 0.0) / det;
    Ok([[a[1][1] * inv_det, -a[0][1] * inv_det], [-a[1][0] * inv_det, a[0][0] * inv_det]])
}

#[inline]
fn mul_2x2(a: [[C64; 2]; 2], b: [[C64; 2]; 2]) -> [[C64; 2]; 2] {
    [
        [a[0][0] * b[0][0] + a[0][1] * b[1][0], a[0][0] * b[0][1] + a[0][1] * b[1][1]],
        [a[1][0] * b[0][0] + a[1][1] * b[1][0], a[1][0] * b[0][1] + a[1][1] * b[1][1]],
    ]
}

fn parse_touchstone_ref_tokens<'a>(
    tokens: impl Iterator<Item = &'a str>,
    line_no: usize,
    out: &mut Vec<f64>,
) -> Result<(), Error> {
    for tok in tokens {
        let val: f64 =
            tok.parse().map_err(|_| Error::invalid(format!("invalid [Reference] value '{tok}' on line {line_no}")))?;
        check_positive(val, &format!("Touchstone [Reference] on line {line_no}"))?;
        out.push(val);
    }
    Ok(())
}

fn decode_touchstone_pair(v1: f64, v2: f64, fmt: TouchstoneFormat, line_no: usize) -> Result<C64, Error> {
    let val = match fmt {
        TouchstoneFormat::Ri => c64(v1, v2),
        TouchstoneFormat::Ma => {
            let (s, c) = v2.to_radians().sin_cos();
            c64(v1 * c, v1 * s)
        }
        TouchstoneFormat::Db => {
            let mag = 10.0_f64.powf(v1 / 20.0);
            let (s, c) = v2.to_radians().sin_cos();
            c64(mag * c, mag * s)
        }
    };
    if !val.is_finite() {
        return Err(Error::NonFinite(format!("decoded Touchstone entry on line {line_no} overflowed")));
    }
    Ok(val)
}

fn unpack_s_row(row: &[[f64; 2]], n_ports: usize) -> [[C64; 2]; 2] {
    if n_ports == 1 {
        [[c64(row[0][0], row[0][1]), c64(0.0, 0.0)], [c64(0.0, 0.0), c64(0.0, 0.0)]]
    } else {
        [[c64(row[0][0], row[0][1]), c64(row[1][0], row[1][1])], [c64(row[2][0], row[2][1]), c64(row[3][0], row[3][1])]]
    }
}

/// Exact spectral norm $\|S\|_2 = \sigma_{\max}(S)$ computed via the smallest eigenvalue of
/// Hermitian $H = I - S^H S$ ($\lambda_{\min} = 1 - \sigma_{\max}^2$).
fn spectral_norm_s(s: &[[C64; 2]; 2], n_ports: usize) -> f64 {
    if n_ports == 1 {
        return s[0][0].norm();
    }
    let h00 = 1.0 - (s[0][0].norm_sqr() + s[1][0].norm_sqr());
    let h11 = 1.0 - (s[0][1].norm_sqr() + s[1][1].norm_sqr());
    let h01 = -(s[0][0].conj() * s[0][1] + s[1][0].conj() * s[1][1]);
    let half_tr = 0.5 * (h00 + h11);
    let rad = (0.5 * (h00 - h11)).hypot(h01.norm());
    let lambda_min = half_tr - rad;
    (1.0 - lambda_min).max(0.0).sqrt()
}

/// Directed geometric lumped branch spanning from `start` to `end` with transverse footprint `width_m`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct LumpedBranch {
    pub name: String,
    pub start: [f64; 3],
    pub end: [f64; 3],
    pub width_m: f64,
    pub model: BranchModel,
}

impl LumpedBranch {
    /// Euclidean span $\|\text{end} - \text{start}\|_2$ in meters.
    pub fn length_m(&self) -> f64 {
        norm3(sub3(self.end, self.start))
    }

    /// Unit direction vector from `start` toward `end` (`[0.0; 3]` if degenerate zero length).
    pub fn direction(&self) -> [f64; 3] {
        let d = sub3(self.end, self.start);
        let len = norm3(d);
        if len > 0.0 && len.is_finite() {
            [d[0] / len, d[1] / len, d[2] / len]
        } else {
            [0.0; 3]
        }
    }

    /// Validates branch name, finite non-coincident endpoints (`length_m > 1e-12`), positive `width_m`,
    /// passive model parameters, and Touchstone passivity (`tol = 1e-9`).
    pub fn validate(&self) -> Result<(), Error> {
        if self.name.trim().is_empty() {
            return Err(Error::invalid("LumpedBranch.name must be non-empty"));
        }
        for (k, &v) in self.start.iter().enumerate() {
            check_finite(v, &format!("LumpedBranch '{}'.start[{k}]", self.name))?;
        }
        for (k, &v) in self.end.iter().enumerate() {
            check_finite(v, &format!("LumpedBranch '{}'.end[{k}]", self.name))?;
        }
        let len = self.length_m();
        if !len.is_finite() || len <= 1.0e-12 {
            return Err(Error::invalid(format!(
                "LumpedBranch '{}' endpoints must be distinct (distance = {len:e} m <= 1e-12 m)",
                self.name
            )));
        }
        check_positive(self.width_m, &format!("LumpedBranch '{}'.width_m", self.name))?;
        self.model.validate()
    }

    /// Convenience wrapper calling [`BranchModel::admittance_1port`] after validating geometry.
    pub fn admittance_1port(&self, omega: f64) -> Result<[f64; 2], Error> {
        self.validate()?;
        self.model.admittance_1port(omega)
    }

    /// Convenience wrapper calling [`BranchModel::admittance_2port`] after validating geometry.
    pub fn admittance_2port(&self, omega: f64) -> Result<[[[f64; 2]; 2]; 2], Error> {
        self.validate()?;
        self.model.admittance_2port(omega)
    }
}

/// Deterministic sparse landing-pad weight distribution over conductor triangles.
///
/// Indices in `tri_indices` are strictly ascending and `weights` are non-negative with $\sum w = 1.0$.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PadProjection {
    pub tri_indices: Vec<usize>,
    pub weights: Vec<f64>,
}

/// Projects a finite-width landing pad centered at `pad_center` with branch axis `u_dir`,
/// transverse width `width_m`, and longitudinal reach `radius_m` onto surface triangles.
///
/// Triangles whose centroids fall inside the rectangular pad footprint
/// (`|d_parallel| <= radius_m` and `d_perp <= 0.5 * width_m`) are weighted proportionally to
/// `tri_areas[t]`. If the mesh is too coarse for any centroid to fall inside that footprint,
/// the projection falls back deterministically to the nearest equidistant triangle(s) by
/// Euclidean distance to `pad_center`. Returned `tri_indices` are sorted strictly ascending and
/// `weights` are non-negative and normalized to $\sum w_{b,t} = 1.0$.
pub fn compute_pad_weights(
    tri_centroids: &[[f64; 3]],
    tri_areas: &[f64],
    pad_center: [f64; 3],
    u_dir: [f64; 3],
    width_m: f64,
    radius_m: f64,
) -> Result<PadProjection, Error> {
    if tri_centroids.is_empty() {
        return Err(Error::invalid("compute_pad_weights requires at least one triangle"));
    }
    if tri_centroids.len() != tri_areas.len() {
        return Err(Error::invalid(format!(
            "compute_pad_weights tri_centroids.len() ({}) != tri_areas.len() ({})",
            tri_centroids.len(),
            tri_areas.len()
        )));
    }
    for (k, &v) in pad_center.iter().enumerate() {
        check_finite(v, &format!("pad_center[{k}]"))?;
    }
    for (k, &v) in u_dir.iter().enumerate() {
        check_finite(v, &format!("u_dir[{k}]"))?;
    }
    check_positive(width_m, "width_m")?;
    check_non_negative(radius_m, "radius_m")?;

    let u_norm = norm3(u_dir);
    if u_norm <= 1.0e-12 {
        return Err(Error::invalid("u_dir must be a non-zero direction vector"));
    }
    let u_hat = [u_dir[0] / u_norm, u_dir[1] / u_norm, u_dir[2] / u_norm];

    for (t, (c, &area)) in tri_centroids.iter().zip(tri_areas.iter()).enumerate() {
        for (k, &v) in c.iter().enumerate() {
            check_finite(v, &format!("tri_centroids[{t}][{k}]"))?;
        }
        check_non_negative(area, &format!("tri_areas[{t}]"))?;
    }

    let half_w = 0.5 * width_m;
    let tol = 1.0e-12 * width_m.max(radius_m).max(1.0);
    let mut selected: Vec<usize> = Vec::new();
    let mut dists = Vec::with_capacity(tri_centroids.len());

    for (t, &c) in tri_centroids.iter().enumerate() {
        let dp = sub3(c, pad_center);
        let d_par = dot3(dp, u_hat);
        let perp = [dp[0] - d_par * u_hat[0], dp[1] - d_par * u_hat[1], dp[2] - d_par * u_hat[2]];
        let d_perp = norm3(perp);
        dists.push(norm3(dp));
        if d_par.abs() <= radius_m + tol && d_perp <= half_w + tol {
            selected.push(t);
        }
    }

    if selected.is_empty() {
        let min_d = dists.iter().copied().fold(f64::INFINITY, f64::min);
        let tie_tol = 1.0e-12 * min_d.max(width_m).max(1.0e-12);
        for (t, &d) in dists.iter().enumerate() {
            if d <= min_d + tie_tol {
                selected.push(t);
            }
        }
    }

    selected.sort_unstable();
    selected.dedup();

    let area_sum: f64 = selected.iter().map(|&t| tri_areas[t]).sum();
    let weights: Vec<f64> = if area_sum > 0.0 {
        let inv = 1.0 / area_sum;
        selected.iter().map(|&t| tri_areas[t] * inv).collect()
    } else {
        let w = 1.0 / (selected.len() as f64);
        vec![w; selected.len()]
    };

    Ok(PadProjection { tri_indices: selected, weights })
}

/// Builds the sparse sorted branch divergence column `(tri_idx, w_end - w_start)` so that
/// $-\big(D^{\text{br}}\big)^T \boldsymbol{\phi} = \phi_{\text{start}} - \phi_{\text{end}}$
/// (matching `nyx-ems` terminal polarity conventions).
pub fn branch_divergence_column(
    n_tris: usize,
    start_pad: &PadProjection,
    end_pad: &PadProjection,
) -> Vec<(usize, f64)> {
    assert_eq!(start_pad.tri_indices.len(), start_pad.weights.len(), "start_pad length mismatch");
    assert_eq!(end_pad.tri_indices.len(), end_pad.weights.len(), "end_pad length mismatch");

    let mut out = Vec::with_capacity(start_pad.tri_indices.len() + end_pad.tri_indices.len());
    let (si, sw) = (&start_pad.tri_indices, &start_pad.weights);
    let (ei, ew) = (&end_pad.tri_indices, &end_pad.weights);
    let (mut i, mut j) = (0usize, 0usize);

    while i < si.len() || j < ei.len() {
        let (idx, val) = match (si.get(i), ei.get(j)) {
            (Some(&ts), Some(&te)) if ts == te => {
                let v = ew[j] - sw[i];
                i += 1;
                j += 1;
                (ts, v)
            }
            (Some(&ts), Some(&te)) if ts < te => {
                let v = -sw[i];
                i += 1;
                (ts, v)
            }
            (_, Some(&te)) => {
                let v = ew[j];
                j += 1;
                (te, v)
            }
            (Some(&ts), None) => {
                let v = -sw[i];
                i += 1;
                (ts, v)
            }
            (None, None) => break,
        };
        assert!(idx < n_tris, "pad triangle index {idx} out of bounds (n_tris = {n_tris})");
        if val != 0.0 {
            out.push((idx, val));
        }
    }
    out
}

/// Verifies that a $2\times 2$ nodal admittance stamp $Y$ (`[[[re, im]; 2]; 2]`) is complex-symmetric
/// ($Y = Y^T$) and passive ($\operatorname{Re}(V^H Y V) \ge -\text{tol} \max(\|Y\|_F, 1)\|V\|^2$ for all
/// $V \in \mathbb{C}^2$, ensuring delivered power $P_{\text{deliv}} = \frac{1}{2}\operatorname{Re}(V_b I_b^*) \ge 0$).
pub fn verify_branch_stamp_passive(y_2x2: [[[f64; 2]; 2]; 2], tol: f64) -> bool {
    if !tol.is_finite() || tol < 0.0 {
        return false;
    }
    for row in &y_2x2 {
        for &[re, im] in row {
            if !re.is_finite() || !im.is_finite() {
                return false;
            }
        }
    }
    let y00 = c64(y_2x2[0][0][0], y_2x2[0][0][1]);
    let y01 = c64(y_2x2[0][1][0], y_2x2[0][1][1]);
    let y10 = c64(y_2x2[1][0][0], y_2x2[1][0][1]);
    let y11 = c64(y_2x2[1][1][0], y_2x2[1][1][1]);

    let y_fro = (y00.norm_sqr() + y01.norm_sqr() + y10.norm_sqr() + y11.norm_sqr()).sqrt();
    let scaled_tol = tol * y_fro.max(1.0);

    // Complex symmetry Y = Y^T
    if (y01 - y10).norm() > scaled_tol {
        return false;
    }

    // Hermitian dissipation matrix G_H = (Y + Y^H) / 2 must be positive semidefinite
    let g00 = y00.re;
    let g11 = y11.re;
    let g01 = (y01 + y10.conj()).scale(0.5);
    let half_tr = 0.5 * (g00 + g11);
    let rad = (0.5 * (g00 - g11)).hypot(g01.norm());
    let lambda_min = half_tr - rad;
    lambda_min >= -scaled_tol
}

/// Geometric and electrical parameters for calibrating a stepped 3D CPW airbridge crossover
/// (as constructed by `geom::model::Model::stepped_airbridge`, SQuADDS `S3.4`) into a lumped
/// [`BranchModel::PiNetwork`].
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct AirbridgeCalibrationParams {
    /// Width of the airbridge deck along the CPW propagation axis ($W_{\text{br}}$ in m).
    pub bridge_width_m: f64,
    /// Vertical clearance of the bridge deck above the CPW plane ($h_{\text{br}}$ in m).
    pub deck_height_m: f64,
    /// CPW center signal trace width beneath the bridge ($W_{\text{sig}}$ in m).
    pub center_width_m: f64,
    /// CPW lateral slot gap width ($g$ in m).
    pub gap_width_m: f64,
    /// Total inner bridge span between landing pads ($\ell_{\text{span}}$ in m).
    pub span_m: f64,
    /// Bridge sheet resistance ($R_s$ in $\Omega/\square$, `0.0` for lossless superconductor).
    pub r_sheet_ohm: f64,
    /// Dimensionless multiplier on the analytical perimeter fringing capacitance (`1.0` default, `0.0` for pure parallel-plate).
    pub fringing_factor: f64,
}

impl AirbridgeCalibrationParams {
    /// Constructs calibration parameters directly from `geom::model::Model::stepped_airbridge`
    /// dimensions (`width`, `h_bridge`) and CPW geometry (`center_width_m`, `gap_width_m`, `span_m`),
    /// defaulting to lossless `r_sheet_ohm = 0.0` and `fringing_factor = 1.0`.
    pub fn from_stepped_geometry(
        width: f64,
        h_bridge: f64,
        center_width_m: f64,
        gap_width_m: f64,
        span_m: f64,
    ) -> Self {
        Self {
            bridge_width_m: width,
            deck_height_m: h_bridge,
            center_width_m,
            gap_width_m,
            span_m,
            r_sheet_ohm: 0.0,
            fringing_factor: 1.0,
        }
    }
}

/// Calibrates a 3D stepped CPW airbridge crossover (`geom::model::Model::stepped_airbridge` / SQuADDS `S3.4`)
/// into a passive symmetric [`BranchModel::PiNetwork`].
///
/// # Formulas & Conventions ($\exp(+i\omega t)$)
///
/// 1. **Parallel-plate + perimeter fringing crossover capacitance $C_{\text{br}}$:**
///    $$C_{\text{pp}} = \varepsilon_0 \frac{W_{\text{br}} \, W_{\text{sig}}}{h_{\text{br}}},$$
///    $$C_{\text{fringe}} = f_{\text{fringe}} \, \frac{\varepsilon_0}{\pi} \, 2(W_{\text{br}} + W_{\text{sig}}) \ln\!\left(1 + \frac{2\pi \min(W_{\text{br}}, W_{\text{sig}})}{h_{\text{br}}}\right),$$
///    $$C_{\text{br}} = C_{\text{pp}} + C_{\text{fringe}}, \qquad C_{\text{shunt,start}} = C_{\text{shunt,end}} = \frac{1}{2} C_{\text{br}}.$$
///    Splitting $C_{\text{br}}$ equally across the start and end shunt arms reproduces the total
///    shunt crossover capacitance $C_{\text{br}}$ across the CPW gap and the downward capacitive resonance
///    pull $\Delta f \approx -\frac{1}{2}(C_{\text{br}} / C_{\text{res}}) f_r$ of the 3D stepped bridge.
///
/// 2. **Bridge arch inductance $L_{\text{arch}}$ and resistance $R_{\text{arch}}$:**
///    With total arch path length $\ell_{\text{arch}} = \ell_{\text{span}} + 2 h_{\text{br}}$:
///    $$L_{\text{arch}} = \frac{\mu_0 \, \ell_{\text{arch}}}{2\pi} \ln\!\left(1 + \frac{2\pi \, h_{\text{br}}}{W_{\text{br}}}\right), \qquad R_{\text{arch}} = R_s \frac{\ell_{\text{arch}}}{W_{\text{br}}}.$$
///    Note that for wide low-profile bridges ($h_{\text{br}} \ll W_{\text{br}}$), $L_{\text{arch}} \to \mu_0 \frac{h_{\text{br}}}{W_{\text{br}}} \ell_{\text{arch}}$.
pub fn calibrate_airbridge_pi_network(params: &AirbridgeCalibrationParams) -> Result<BranchModel, Error> {
    check_positive(params.bridge_width_m, "AirbridgeCalibrationParams.bridge_width_m")?;
    check_positive(params.deck_height_m, "AirbridgeCalibrationParams.deck_height_m")?;
    check_positive(params.center_width_m, "AirbridgeCalibrationParams.center_width_m")?;
    check_positive(params.gap_width_m, "AirbridgeCalibrationParams.gap_width_m")?;
    check_positive(params.span_m, "AirbridgeCalibrationParams.span_m")?;
    if params.span_m <= params.center_width_m {
        return Err(Error::invalid(format!(
            "AirbridgeCalibrationParams.span_m ({:e}) must exceed center_width_m ({:e})",
            params.span_m, params.center_width_m
        )));
    }
    check_non_negative(params.r_sheet_ohm, "AirbridgeCalibrationParams.r_sheet_ohm")?;
    check_non_negative(params.fringing_factor, "AirbridgeCalibrationParams.fringing_factor")?;

    let w_br = params.bridge_width_m;
    let h_br = params.deck_height_m;
    let w_sig = params.center_width_m;

    let c_pp = EPS0 * (w_br * w_sig) / h_br;
    let perimeter = 2.0 * (w_br + w_sig);
    let w_min = w_br.min(w_sig);
    let c_fringe = params.fringing_factor * (EPS0 / PI) * perimeter * (1.0 + (2.0 * PI * w_min) / h_br).ln();
    let c_br = c_pp + c_fringe;

    let l_arch_len = params.span_m + 2.0 * h_br;
    let l_arch = (MU0 * l_arch_len / (2.0 * PI)) * (1.0 + (2.0 * PI * h_br) / w_br).ln();
    let r_arch = params.r_sheet_ohm * (l_arch_len / w_br);

    Ok(BranchModel::PiNetwork {
        r_series_ohm: r_arch,
        l_series_h: l_arch,
        c_series_f: 0.0,
        g_shunt_start_s: 0.0,
        c_shunt_start_f: 0.5 * c_br,
        g_shunt_end_s: 0.0,
        c_shunt_end_f: 0.5 * c_br,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn approx_eq(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol
    }

    #[test]
    fn rlc_and_pi_network_exp_iwt_admittance_and_passivity() {
        let f_hz = 5.0e9;
        let omega = 2.0 * PI * f_hz;

        // Series RLC: Y(omega) = 1 / (R + i*(omega*L - 1/(omega*C)))
        let r = 50.0;
        let l = 2.0e-9;
        let c_val = 1.0 / (omega * omega * l); // exact resonance at 5 GHz
        let series_res = BranchModel::Rlc { r_ohm: r, l_h: l, c_f: c_val, series: true };
        let y_res = series_res.admittance_1port(omega).unwrap();
        assert!(approx_eq(y_res[0], 1.0 / r, 1e-14), "got {y_res:?}");
        assert!(y_res[1].abs() < 1e-14, "expected Im(Y)=0 at resonance, got {}", y_res[1]);

        // Off-resonance signs under exp(+i*omega*t): capacitive => Im(Y) > 0, inductive => Im(Y) < 0
        let pure_c = BranchModel::Rlc { r_ohm: 0.0, l_h: 0.0, c_f: 100.0e-15, series: false };
        let yc = pure_c.admittance_1port(omega).unwrap();
        assert_eq!(yc[0], 0.0);
        assert!(approx_eq(yc[1], omega * 100.0e-15, 1e-18));

        let pure_l = BranchModel::Rlc { r_ohm: 0.0, l_h: 10.0e-9, c_f: 0.0, series: false };
        let yl = pure_l.admittance_1port(omega).unwrap();
        assert_eq!(yl[0], 0.0);
        assert!(approx_eq(yl[1], -1.0 / (omega * 10.0e-9), 1e-18));

        // PiNetwork 2-port symmetry, delivered power >= 0, and 1-port Kron reduction
        let pi = BranchModel::PiNetwork {
            r_series_ohm: 12.0,
            l_series_h: 1.5e-9,
            c_series_f: 0.0,
            g_shunt_start_s: 1.0e-3,
            c_shunt_start_f: 30.0e-15,
            g_shunt_end_s: 2.0e-3,
            c_shunt_end_f: 45.0e-15,
        };
        let y2 = pi.admittance_2port(omega).unwrap();
        assert!(verify_branch_stamp_passive(y2, 1e-12));
        assert_eq!(y2[0][1], y2[1][0], "PiNetwork nodal matrix must be symmetric");

        // Delivered power P_deliv = 0.5 * Re(V^H * I) >= 0 for arbitrary complex V
        let v = [c64(1.2, -0.7), c64(-0.4, 0.9)];
        let y00 = c64(y2[0][0][0], y2[0][0][1]);
        let y01 = c64(y2[0][1][0], y2[0][1][1]);
        let y10 = c64(y2[1][0][0], y2[1][0][1]);
        let y11 = c64(y2[1][1][0], y2[1][1][1]);
        let i0 = y00 * v[0] + y01 * v[1];
        let i1 = y10 * v[0] + y11 * v[1];
        let p_deliv = 0.5 * (v[0] * i0.conj() + v[1] * i1.conj()).re;
        assert!(p_deliv > 0.0, "passive lossy PiNetwork must dissipate positive power, got {p_deliv}");

        // Verify 1-port driving-point Y between start and end: Y_ser + Y_s1*Y_s2 / (Y_s1 + Y_s2)
        let y1_pi = pi.admittance_1port(omega).unwrap();
        let y_ser = c64(1.0, 0.0) / c64(12.0, omega * 1.5e-9);
        let ys1 = c64(1.0e-3, omega * 30.0e-15);
        let ys2 = c64(2.0e-3, omega * 45.0e-15);
        let y1_exp = y_ser + (ys1 * ys2) / (ys1 + ys2);
        assert!(approx_eq(y1_pi[0], y1_exp.re, 1e-14));
        assert!(approx_eq(y1_pi[1], y1_exp.im, 1e-14));

        // verify_branch_stamp_passive rejects asymmetric and active stamps
        let asym = [[[0.01, 0.0], [0.02, 0.0]], [[-0.02, 0.0], [0.01, 0.0]]];
        assert!(!verify_branch_stamp_passive(asym, 1e-12));
        let active = [[[-0.01, 0.0], [0.0, 0.0]], [[0.0, 0.0], [0.02, 0.0]]];
        assert!(!verify_branch_stamp_passive(active, 1e-12));
    }

    #[test]
    fn josephson_junction_and_squid_flux_admittance() {
        let ej_hz = 20.0e9;
        let lj_expected = jj_flux_scale() / ej_hz;
        let jj = BranchModel::JosephsonJunction {
            l_j_h: 0.0,
            c_j_f: 2.0e-15,
            r_j_ohm: 0.0,
            e_j_hz: ej_hz,
            squid_flux_phi0: 0.0,
        };
        let omega = 2.0 * PI * 6.0e9;
        let y = jj.admittance_1port(omega).unwrap();
        assert_eq!(y[0], 0.0);
        assert!(approx_eq(y[1], omega * 2.0e-15 - 1.0 / (omega * lj_expected), 1e-14));

        // At 0.5 Phi0 (symmetric SQUID), inductive branch cancels and only C_J remains
        let jj_half = BranchModel::JosephsonJunction {
            l_j_h: lj_expected,
            c_j_f: 2.0e-15,
            r_j_ohm: 1.0e4,
            e_j_hz: 0.0,
            squid_flux_phi0: 0.5,
        };
        let y_half = jj_half.admittance_1port(omega).unwrap();
        assert!(approx_eq(y_half[0], 1.0e-4, 1e-15));
        assert!(approx_eq(y_half[1], omega * 2.0e-15, 1e-15));
    }

    #[test]
    fn touchstone_s1p_s2p_parsing_passivity_and_s_y_roundtrip() {
        // 1) .s1p in GHz S MA R 50 with comments
        let s1p_ma = "\
! 1-port passive capacitor reflection at 50 Ohm
# GHz S MA R 50
4.0  1.0  -45.0  ! magnitude 1, -45 deg
6.0  0.5  -90.0
";
        let net1 = TouchstoneNetwork::parse_str("cap1", s1p_ma).unwrap();
        assert_eq!(net1.n_ports, 1);
        assert_eq!(net1.z0_ohm, 50.0);
        assert!(net1.is_passive_at(4.0e9, 1e-9));
        assert!(net1.is_passive_at(5.0e9, 1e-9));
        let s_mid = net1.s11_at(5.0e9);
        let s_4 = c64((-45.0_f64).to_radians().cos(), (-45.0_f64).to_radians().sin());
        let s_6 = c64(0.5 * (-90.0_f64).to_radians().cos(), 0.5 * (-90.0_f64).to_radians().sin());
        assert!((s_mid - (s_4 + s_6).scale(0.5)).norm() < 1e-14);
        assert_eq!(net1.s11_at(1.0e9), s_4, "clamped below min frequency");
        assert!(net1.s11_at_strict(1.0e9).is_err(), "strict mode rejects out-of-range frequency");

        // 2) .s2p in MHz S RI R 50 derived analytically from a passive PiNetwork, plus multi-line wrapping
        let pi = BranchModel::PiNetwork {
            r_series_ohm: 25.0,
            l_series_h: 1.0e-9,
            c_series_f: 0.0,
            g_shunt_start_s: 2.0e-3,
            c_shunt_start_f: 80.0e-15,
            g_shunt_end_s: 3.0e-3,
            c_shunt_end_f: 50.0e-15,
        };
        let f_mhz = [1000.0, 5000.0];
        let mut s2p_ri = String::from("# MHz S RI R 50\n");
        let mut ref_y_5g = None;
        let mut ref_s_5g = None;
        for &fm in &f_mhz {
            let w = 2.0 * PI * (fm * 1.0e6);
            let y_arr = pi.admittance_2port(w).unwrap();
            let y = [
                [c64(y_arr[0][0][0], y_arr[0][0][1]), c64(y_arr[0][1][0], y_arr[0][1][1])],
                [c64(y_arr[1][0][0], y_arr[1][0][1]), c64(y_arr[1][1][0], y_arr[1][1][1])],
            ];
            let s = y_to_s_2port(y, 50.0).unwrap();
            if (fm - 5000.0).abs() < 1e-9 {
                ref_y_5g = Some(y);
                ref_s_5g = Some(s);
            }
            // Touchstone .s2p multi-line wrapping: freq S11 S21 / S12 S22
            s2p_ri.push_str(&format!(
                "{fm:.6} {:.16e} {:.16e} {:.16e} {:.16e}\n  {:.16e} {:.16e} {:.16e} {:.16e}\n",
                s[0][0].re, s[0][0].im, s[1][0].re, s[1][0].im, s[0][1].re, s[0][1].im, s[1][1].re, s[1][1].im
            ));
        }
        let net2 = TouchstoneNetwork::parse_str("pi2", &s2p_ri).unwrap();
        assert_eq!(net2.n_ports, 2);
        assert!(net2.is_passive_at(5.0e9, 1e-12));
        let y_rt = net2.y_matrix_at(5.0e9).unwrap();
        let y_exp = ref_y_5g.unwrap();
        let s_exp = ref_s_5g.unwrap();
        let mut y_err2 = 0.0;
        for i in 0..2 {
            for j in 0..2 {
                y_err2 += (y_rt[i][j] - y_exp[i][j]).norm_sqr();
            }
        }
        assert!(y_err2.sqrt() < 1e-13, "S->Y roundtrip error {:e} >= 1e-13", y_err2.sqrt());
        let s_rt = y_to_s_2port(y_rt, 50.0).unwrap();
        let mut s_err2 = 0.0;
        for i in 0..2 {
            for j in 0..2 {
                s_err2 += (s_rt[i][j] - s_exp[i][j]).norm_sqr();
            }
        }
        assert!(s_err2.sqrt() < 1e-13, "S<->Y roundtrip error {:e} >= 1e-13", s_err2.sqrt());

        // 3) Hz S DB R 50 + non-reciprocal check + active rejection + singular (I+S)
        let active_db = "\
# Hz S DB R 50
1.0e9  -20.0 0.0  2.5 -30.0  -15.0 10.0  -20.0 0.0
";
        let net_act = TouchstoneNetwork::parse_str("amp", active_db).unwrap();
        assert!(!net_act.is_passive_at(1.0e9, 1e-9), "active gain > 0 dB must fail passivity");
        assert!(!net_act.is_reciprocal_at(1.0e9, 1e-6), "S21 != S12 must fail reciprocity");

        let br_active = LumpedBranch {
            name: "amp_branch".into(),
            start: [0.0, 0.0, 0.0],
            end: [10.0e-6, 0.0, 0.0],
            width_m: 5.0e-6,
            model: BranchModel::from_touchstone("amp", active_db).unwrap(),
        };
        assert!(br_active.validate().is_err(), "LumpedBranch::validate must reject non-passive S-params");

        // Passive non-reciprocal isolator (S21 = 0.9, S12 = 0): passive, but rejected by symmetric admittance_2port
        let passive_nonrec = "\
# GHz S RI R 50
5.0  0.0 0.0  0.9 0.0  0.0 0.0  0.0 0.0
";
        let br_iso = LumpedBranch {
            name: "isolator".into(),
            start: [0.0, 0.0, 0.0],
            end: [10.0e-6, 0.0, 0.0],
            width_m: 5.0e-6,
            model: BranchModel::from_touchstone("iso", passive_nonrec).unwrap(),
        };
        assert!(br_iso.validate().is_ok());
        assert!(br_iso.admittance_2port(2.0 * PI * 5.0e9).is_err());

        // Singular (I + S): lossless short S11 = -1 and lossless thru S = [[0, 1], [1, 0]]
        let short_s1p = "# GHz S RI R 50\n5.0  -1.0 0.0\n";
        let net_short = TouchstoneNetwork::parse_str("short", short_s1p).unwrap();
        assert!(net_short.is_passive_at(5.0e9, 1e-12));
        assert!(matches!(net_short.y11_at(5.0e9), Err(Error::Invalid(_))));

        let thru_s2p = "# GHz S RI R 50\n5.0  0.0 0.0  1.0 0.0  1.0 0.0  0.0 0.0\n";
        let net_thru = TouchstoneNetwork::parse_str("thru", thru_s2p).unwrap();
        assert!(net_thru.is_passive_at(5.0e9, 1e-12));
        assert!(matches!(net_thru.y_matrix_at(5.0e9), Err(Error::Invalid(_))));
    }

    #[test]
    fn pad_projection_divergence_column_and_airbridge_calibration() {
        // 6 triangles along X; start pad around x=0 (width=10 um, radius=6 um), end pad around x=40 um
        let centroids = [
            [-4.0e-6, -2.0e-6, 0.0], // 0: start pad
            [4.0e-6, 3.0e-6, 0.0],   // 1: start pad
            [20.0e-6, 0.0, 0.0],     // 2: middle (excluded)
            [38.0e-6, -1.0e-6, 0.0], // 3: end pad
            [42.0e-6, 2.0e-6, 0.0],  // 4: end pad
            [2.0e-6, 12.0e-6, 0.0],  // 5: too far laterally in Y (excluded)
        ];
        let areas = [1.0e-11, 3.0e-11, 2.0e-11, 2.0e-11, 6.0e-11, 1.0e-11];
        let u_dir = [1.0, 0.0, 0.0];

        let start_pad = compute_pad_weights(&centroids, &areas, [0.0, 0.0, 0.0], u_dir, 10.0e-6, 6.0e-6).unwrap();
        let end_pad = compute_pad_weights(&centroids, &areas, [40.0e-6, 0.0, 0.0], u_dir, 10.0e-6, 6.0e-6).unwrap();

        assert_eq!(start_pad.tri_indices, vec![0, 1]);
        assert_eq!(end_pad.tri_indices, vec![3, 4]);
        assert!(approx_eq(start_pad.weights.iter().sum(), 1.0, 1e-15));
        assert!(approx_eq(end_pad.weights.iter().sum(), 1.0, 1e-15));
        assert!(approx_eq(start_pad.weights[0], 0.25, 1e-15));
        assert!(approx_eq(start_pad.weights[1], 0.75, 1e-15));

        let d_col = branch_divergence_column(centroids.len(), &start_pad, &end_pad);
        assert_eq!(d_col.len(), 4);
        assert!(d_col.windows(2).all(|w| w[0].0 < w[1].0), "divergence column must be sorted");

        // Verify -(D^br)^T * phi == phi_start - phi_end
        let phi = [2.5, 2.5, 1.1, -1.25, -1.25, 0.0];
        let d_t_phi: f64 = d_col.iter().map(|&(t, w)| w * phi[t]).sum();
        assert!(approx_eq(-d_t_phi, 2.5 - (-1.25), 1e-14));

        // Sparse fallback picks nearest equidistant subset deterministically
        let sparse_pad =
            compute_pad_weights(&centroids, &areas, [20.0e-6, 50.0e-6, 0.0], u_dir, 1.0e-6, 1.0e-6).unwrap();
        assert_eq!(sparse_pad.tri_indices, vec![5]);
        assert!(approx_eq(sparse_pad.weights.iter().sum(), 1.0, 1e-15));

        // Airbridge calibration (SQuADDS S3.4 dimensions)
        let p_base = AirbridgeCalibrationParams::from_stepped_geometry(20.0e-6, 3.0e-6, 10.0e-6, 6.0e-6, 22.0e-6);
        let m_base = calibrate_airbridge_pi_network(&p_base).unwrap();
        let BranchModel::PiNetwork { r_series_ohm, l_series_h, c_shunt_start_f, c_shunt_end_f, .. } = m_base else {
            panic!("expected PiNetwork");
        };
        let c_br_base = c_shunt_start_f + c_shunt_end_f;
        assert!(c_br_base > EPS0 * 20.0e-6 * 10.0e-6 / 3.0e-6);
        assert!(l_series_h > 0.0);
        assert_eq!(r_series_ohm, 0.0);
        assert!(verify_branch_stamp_passive(m_base.admittance_2port(2.0 * PI * 5.0e9).unwrap(), 1e-12));

        // Scales positively with bridge_width_m and 1 / deck_height_m
        let mut p_wide = p_base;
        p_wide.bridge_width_m = 40.0e-6;
        let BranchModel::PiNetwork { c_shunt_start_f: cw1, c_shunt_end_f: cw2, .. } =
            calibrate_airbridge_pi_network(&p_wide).unwrap()
        else {
            unreachable!();
        };
        assert!(cw1 + cw2 > c_br_base);

        let mut p_low = p_base;
        p_low.deck_height_m = 1.5e-6;
        let BranchModel::PiNetwork { c_shunt_start_f: cl1, c_shunt_end_f: cl2, .. } =
            calibrate_airbridge_pi_network(&p_low).unwrap()
        else {
            unreachable!();
        };
        assert!(cl1 + cl2 > c_br_base);

        // Pure parallel-plate check when fringing_factor == 0.0
        let mut p_pp = p_base;
        p_pp.fringing_factor = 0.0;
        let BranchModel::PiNetwork { c_shunt_start_f: cp1, c_shunt_end_f: cp2, .. } =
            calibrate_airbridge_pi_network(&p_pp).unwrap()
        else {
            unreachable!();
        };
        let c_pp_exact = EPS0 * 20.0e-6 * 10.0e-6 / 3.0e-6;
        assert!(approx_eq(cp1 + cp2, c_pp_exact, 1e-24));
    }

    #[test]
    fn serde_json_roundtrip_for_lumped_branch_and_all_models() {
        let s1p = "# GHz S RI R 50\n5.0  0.2 -0.3\n6.0  0.1 -0.4\n";
        let branches = vec![
            LumpedBranch {
                name: "port1".into(),
                start: [0.0, 0.0, 0.0],
                end: [0.0, 10.0e-6, 0.0],
                width_m: 10.0e-6,
                model: BranchModel::TheveninPort { z0_ohm: 50.0, source_v: [1.0, -0.25] },
            },
            LumpedBranch {
                name: "jj1".into(),
                start: [100.0e-6, 0.0, 0.0],
                end: [100.0e-6, 5.0e-6, 0.0],
                width_m: 2.0e-6,
                model: BranchModel::JosephsonJunction {
                    l_j_h: 8.5e-9,
                    c_j_f: 2.0e-15,
                    r_j_ohm: 0.0,
                    e_j_hz: 0.0,
                    squid_flux_phi0: 0.25,
                },
            },
            LumpedBranch {
                name: "rlc1".into(),
                start: [200.0e-6, 0.0, 0.0],
                end: [200.0e-6, 8.0e-6, 0.0],
                width_m: 4.0e-6,
                model: BranchModel::Rlc { r_ohm: 50.0, l_h: 1.0e-9, c_f: 50.0e-15, series: true },
            },
            LumpedBranch {
                name: "ab1".into(),
                start: [-30.0e-6, 0.0, 0.0],
                end: [30.0e-6, 0.0, 0.0],
                width_m: 20.0e-6,
                model: calibrate_airbridge_pi_network(&AirbridgeCalibrationParams::from_stepped_geometry(
                    20.0e-6, 3.0e-6, 10.0e-6, 6.0e-6, 22.0e-6,
                ))
                .unwrap(),
            },
            LumpedBranch {
                name: "snp1".into(),
                start: [300.0e-6, 0.0, 0.0],
                end: [310.0e-6, 0.0, 0.0],
                width_m: 5.0e-6,
                model: BranchModel::from_touchstone("snp1", s1p).unwrap(),
            },
        ];

        for br in &branches {
            br.validate().unwrap();
        }
        let json_txt = serde_json::to_string(&branches).unwrap();
        let back: Vec<LumpedBranch> = serde_json::from_str(&json_txt).unwrap();
        assert_eq!(back, branches);
    }

    #[test]
    fn validation_errors_and_overlapping_divergence_and_wrapped_s2p() {
        // Invalid branch geometries
        let bad_name = LumpedBranch {
            name: "  ".into(),
            start: [0.0, 0.0, 0.0],
            end: [1.0e-5, 0.0, 0.0],
            width_m: 1.0e-6,
            model: BranchModel::TheveninPort { z0_ohm: 50.0, source_v: [1.0, 0.0] },
        };
        assert!(bad_name.validate().is_err());

        let coincident = LumpedBranch {
            name: "zero_len".into(),
            start: [1.0e-5, 2.0e-5, 0.0],
            end: [1.0e-5, 2.0e-5, 0.0],
            width_m: 1.0e-6,
            model: BranchModel::TheveninPort { z0_ohm: 50.0, source_v: [0.0, 0.0] },
        };
        assert!(coincident.validate().is_err());

        let bad_width = LumpedBranch {
            name: "zero_w".into(),
            start: [0.0, 0.0, 0.0],
            end: [1.0e-5, 0.0, 0.0],
            width_m: 0.0,
            model: BranchModel::TheveninPort { z0_ohm: 50.0, source_v: [0.0, 0.0] },
        };
        assert!(bad_width.validate().is_err());

        let nan_coord = LumpedBranch {
            name: "nan_p".into(),
            start: [f64::NAN, 0.0, 0.0],
            end: [1.0e-5, 0.0, 0.0],
            width_m: 1.0e-6,
            model: BranchModel::TheveninPort { z0_ohm: 50.0, source_v: [0.0, 0.0] },
        };
        assert!(matches!(nan_coord.validate(), Err(Error::NonFinite(_))));

        // Thevenin 1-port & 2-port floating stamp
        let th = BranchModel::TheveninPort { z0_ohm: 50.0, source_v: [1.0, 0.5] };
        let w = 2.0 * PI * 5.0e9;
        assert_eq!(th.admittance_1port(w).unwrap(), [0.02, 0.0]);
        assert!(verify_branch_stamp_passive(th.admittance_2port(w).unwrap(), 1e-12));

        // 4-line wrapped Touchstone .s2p with dual R 50 50 option
        let wrapped_s2p = "\
! 4-line wrapped s2p with per-port R
# GHz S RI R 50 50
5.0  0.1 0.0
     0.8 -0.1
     0.8 -0.1
     0.1 0.0
";
        let net = TouchstoneNetwork::parse_str("wrapped", wrapped_s2p).unwrap();
        assert_eq!(net.n_ports, 2);
        assert_eq!(net.z0_ohm, 50.0);
        assert!(net.is_passive_at(5.0e9, 1e-12));

        // Purely shunt PiNetwork and kHz Touchstone frequency scaling
        let shunt_only_pi = BranchModel::PiNetwork {
            r_series_ohm: 0.0,
            l_series_h: 0.0,
            c_series_f: 0.0,
            g_shunt_start_s: 1.0e-3,
            c_shunt_start_f: 20.0e-15,
            g_shunt_end_s: 1.0e-3,
            c_shunt_end_f: 20.0e-15,
        };
        let y2_sh = shunt_only_pi.admittance_2port(w).unwrap();
        assert!(verify_branch_stamp_passive(y2_sh, 1e-12));
        assert_eq!(y2_sh[0][1], [0.0, 0.0]);

        let khz_s1p = "# kHz S RI R 75\n1000.0  0.2 -0.1\n";
        let net_khz = TouchstoneNetwork::parse_str("khz", khz_s1p).unwrap();
        assert!(approx_eq(net_khz.freqs_hz[0], 1.0e6, 1.0e-6));
        assert_eq!(net_khz.z0_ohm, 75.0);

        // Overlapping pads in branch_divergence_column preserve -(D^br)^T * phi = phi_start - phi_end
        let p_start = PadProjection { tri_indices: vec![0, 2, 4], weights: vec![0.25, 0.5, 0.25] };
        let p_end = PadProjection { tri_indices: vec![2, 4, 5], weights: vec![0.5, 0.25, 0.25] };
        let col = branch_divergence_column(6, &p_start, &p_end);
        // Expected entries: (0, -0.25), (2, 0.0 -> omitted), (4, 0.0 -> omitted), (5, +0.25)
        assert_eq!(col, vec![(0, -0.25), (5, 0.25)]);
        let phi = [3.0, 9.0, 1.5, 4.0, -2.0, -1.0];
        let phi_start: f64 = p_start.tri_indices.iter().zip(&p_start.weights).map(|(&t, &w)| w * phi[t]).sum();
        let phi_end: f64 = p_end.tri_indices.iter().zip(&p_end.weights).map(|(&t, &w)| w * phi[t]).sum();
        let d_t_phi: f64 = col.iter().map(|&(t, w)| w * phi[t]).sum();
        assert!(approx_eq(-d_t_phi, phi_start - phi_end, 1e-14));
    }
}
