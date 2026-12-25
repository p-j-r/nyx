// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! FDTD excitations (`ModeSource`, `PlaneWave`, `GaussianBeam`, `TFSF` total-field/scattered-field box, `PointDipole`),
//! running DFT monitors (`FieldMonitor`, `FluxMonitor`, `ModeMonitor`, `DiffractionMonitor`), `FieldTimeMonitor`,
//! and SVD-stabilized Matrix-Pencil / Prony `ResonanceFinder` extracting `(f_0, Q)` from cavity ringdown tails (ADR 145).

use super::grid::{sample_staggered, FdtdDim, YeeFields, YeeGrid, C0, EPS0, MU0};
use super::modes_bridge::{rh_uv_axes, solve_yee_plane_mode_with_mats, YeeModeProfile};
use super::subpixel::{DomainMedium, FdtdGeometryOracle, YeeMaterialCoeffs};
use crate::problem::Problem;
use femcore::linalg::csr::{c, C};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::f64::consts::PI;

// ------------------------------------------------------------------ Time Waveforms

/// Temporal excitation pulse envelope `s(t)`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum FdtdWaveform {
    /// Smoothly windowed broadband Gaussian-modulated carrier pulse centered at `f0_hz` with 1/e spectral half-width `fwidth_hz`.
    ///
    /// Note: when `f0_hz / fwidth_hz < ~3.7`, the residual DC component `exp(-0.5 * (f0_hz / fwidth_hz)^2) > 1e-3`
    /// injects a static charge offset into PEC enclosures; prefer [`FdtdWaveform::Ricker`] for zero-DC broadband excitation.
    GaussianPulse {
        f0_hz: f64,
        fwidth_hz: f64,
        #[serde(default = "default_one")]
        amplitude: f64,
        #[serde(default)]
        phase_rad: f64,
        #[serde(default = "default_peak_sigma")]
        peak_offset_sigma: f64,
    },
    /// Zero-DC Ricker (second-derivative Gaussian) wavelet with peak spectral frequency `f0_hz`.
    Ricker {
        f0_hz: f64,
        #[serde(default = "default_one")]
        amplitude: f64,
    },
    /// Smoothly ramped continuous-wave carrier `sin(2 pi freq_hz t + phase_rad)`.
    ContinuousWave {
        freq_hz: f64,
        #[serde(default = "default_one")]
        amplitude: f64,
        #[serde(default)]
        phase_rad: f64,
        #[serde(default = "default_ramp_cycles")]
        ramp_cycles: f64,
    },
}

fn default_one() -> f64 {
    1.0
}
fn default_peak_sigma() -> f64 {
    5.0
}
fn default_ramp_cycles() -> f64 {
    4.0
}

impl FdtdWaveform {
    pub fn broadband_for_range(f_min: f64, f_max: f64) -> Self {
        let f0 = 0.5 * (f_min + f_max);
        let fw = (0.65 * (f_max - f_min)).max(0.12 * f0);
        Self::GaussianPulse { f0_hz: f0, fwidth_hz: fw, amplitude: 1.0, phase_rad: 0.0, peak_offset_sigma: 5.0 }
    }

    pub fn center_freq_hz(&self) -> f64 {
        match *self {
            Self::GaussianPulse { f0_hz, .. } | Self::Ricker { f0_hz, .. } => f0_hz,
            Self::ContinuousWave { freq_hz, .. } => freq_hz,
        }
    }

    /// Returns the Gaussian-pulse DC spectral fraction `exp(-0.5 * (f0_hz / fwidth_hz)^2)` when `self` is
    /// [`FdtdWaveform::GaussianPulse`], or `None` for zero-DC [`FdtdWaveform::Ricker`] and CW carriers.
    pub fn gaussian_dc_fraction(&self) -> Option<f64> {
        match *self {
            Self::GaussianPulse { f0_hz, fwidth_hz, .. } if f0_hz > 0.0 && fwidth_hz > 0.0 => {
                let r = f0_hz / fwidth_hz;
                Some((-0.5 * r * r).exp())
            }
            _ => None,
        }
    }

    /// Time `t_end_pulse` (s) after which a finite pulse has decayed below `1e-8` of its peak (`0.0` for CW).
    pub fn pulse_end_time_s(&self) -> f64 {
        match *self {
            Self::GaussianPulse { fwidth_hz, peak_offset_sigma, .. } => {
                let sigma_t = 1.0 / (2.0 * PI * fwidth_hz.max(1.0));
                2.0 * peak_offset_sigma.max(4.5) * sigma_t
            }
            Self::Ricker { f0_hz, .. } => 2.7 / f0_hz.max(1.0),
            Self::ContinuousWave { .. } => 0.0,
        }
    }

    /// Evaluates real `s(t)` and Hilbert-quadrature `s_quad(t)` (so `s(t) + j s_quad(t) ~ env(t) exp(+j (w0 t + phi))`
    /// injects complex-valued modal profiles accurately!).
    #[inline]
    pub fn eval_analytic(&self, t: f64) -> (f64, f64) {
        if t <= 0.0 {
            return (0.0, 0.0);
        }
        match *self {
            Self::GaussianPulse { f0_hz, fwidth_hz, amplitude, phase_rad, peak_offset_sigma } => {
                let sigma_t = 1.0 / (2.0 * PI * fwidth_hz.max(1e-30));
                let t0 = peak_offset_sigma.max(4.0) * sigma_t;
                if t >= 2.0 * t0 {
                    return (0.0, 0.0);
                }
                let u = (t - t0) / sigma_t;
                // Subtract tiny pedestal exp(-0.5 * (t0/sigma_t)^2) so s(0) == s(2 t0) == 0 to machine precision!
                let ped = (-0.5 * (t0 / sigma_t).powi(2)).exp();
                let env = amplitude * (((-0.5 * u * u).exp() - ped) / (1.0 - ped).max(1e-12)).max(0.0);
                let arg = 2.0 * PI * f0_hz * (t - t0) + phase_rad;
                let (sn, cs) = arg.sin_cos();
                (env * cs, env * sn)
            }
            Self::Ricker { f0_hz, amplitude } => {
                let t0 = 1.35 / f0_hz.max(1e-30);
                let a = PI * f0_hz * (t - t0);
                let a2 = a * a;
                let val = amplitude * (1.0 - 2.0 * a2) * (-a2).exp();
                (val, 0.0)
            }
            Self::ContinuousWave { freq_hz, amplitude, phase_rad, ramp_cycles } => {
                let t_ramp = ramp_cycles.max(0.5) / freq_hz.max(1e-30);
                let env = if t >= t_ramp {
                    amplitude
                } else {
                    let s = (0.5 * PI * t / t_ramp).sin();
                    amplitude * s * s
                };
                let (sn, cs) = (2.0 * PI * freq_hz * t + phase_rad).sin_cos();
                (env * cs, env * sn)
            }
        }
    }

    #[inline]
    pub fn eval(&self, t: f64) -> f64 {
        self.eval_analytic(t).0
    }

    /// Computes exact discrete Fourier spectrum `\hat{s}(omega) = sum_{n=0}^{n_steps-1} s(n dt) exp(-j omega n dt) dt`.
    pub fn spectrum(&self, freqs_hz: &[f64], dt: f64, n_steps: usize) -> Vec<C> {
        freqs_hz
            .iter()
            .map(|&f| {
                let w = 2.0 * PI * f;
                let mut acc = c(0.0, 0.0);
                for n in 0..n_steps {
                    let t = (n as f64) * dt;
                    let s = self.eval(t);
                    if s != 0.0 {
                        let (sn, cs) = (w * t).sin_cos();
                        acc += c(cs, -sn) * (s * dt);
                    }
                }
                acc
            })
            .collect()
    }

    pub fn check_finite(&self) -> Result<(), String> {
        match *self {
            Self::GaussianPulse { f0_hz, fwidth_hz, amplitude, phase_rad, peak_offset_sigma } => {
                if !(f0_hz.is_finite()
                    && f0_hz > 0.0
                    && fwidth_hz.is_finite()
                    && fwidth_hz > 0.0
                    && amplitude.is_finite()
                    && phase_rad.is_finite()
                    && peak_offset_sigma.is_finite()
                    && peak_offset_sigma > 0.0)
                {
                    return Err("GaussianPulse waveform parameters must be finite and positive".into());
                }
            }
            Self::Ricker { f0_hz, amplitude } => {
                if !(f0_hz.is_finite() && f0_hz > 0.0 && amplitude.is_finite()) {
                    return Err("Ricker waveform parameters must be finite and f0_hz > 0".into());
                }
            }
            Self::ContinuousWave { freq_hz, amplitude, phase_rad, ramp_cycles } => {
                if !(freq_hz.is_finite()
                    && freq_hz > 0.0
                    && amplitude.is_finite()
                    && phase_rad.is_finite()
                    && ramp_cycles.is_finite()
                    && ramp_cycles >= 0.0)
                {
                    return Err("ContinuousWave parameters must be finite and freq_hz > 0".into());
                }
            }
        }
        Ok(())
    }
}

// ------------------------------------------------------------------ Source Specifications

/// Source specification in `Study::Fdtd`.
///
/// ## Point-Dipole Amplitude Convention (`PCBC-8`)
/// For [`FdtdSourceSpec::PointDipole`], `waveform.amplitude` directly specifies the physical dipole
/// moment independent of Yee cell volume `dV`:
/// - `magnetic = false` (electric Hertzian dipole): current moment `I * l` in `A * m`
///   (`amplitude = 1.0` means `I * l = 1 A * m`).
/// - `magnetic = true` (magnetic dipole): magnetic current moment `I_m * l` in `V * m`
///   (`amplitude = 1.0` means `I_m * l = 1 V * m`).
///
/// When `current_a` and/or `length_m` are provided (via JSON `"current_a"` / `"length_m"` on
/// `"kind": "point_dipole"`, [`FdtdSourceSpec::PointDipoleWithMoment`], or [`FdtdSourceSpec::point_dipole`]),
/// the injected dipole moment scales by `current_a.unwrap_or(1.0) * length_m.unwrap_or(1.0)`.
#[derive(Clone, Debug, PartialEq)]
pub enum FdtdSourceSpec {
    /// Unidirectional waveguide mode injector seeded by `nyx-ems::modes` / `modes_complex`.
    ModeSource {
        name: String,
        /// Propagation axis (`0 = x`, `1 = y`, `2 = z`).
        axis: usize,
        /// Coordinate along `axis` (m) of the injection plane.
        position_m: f64,
        /// `+1.0` for `+axis` injection, `-1.0` for `-axis` injection.
        direction: f64,
        mode_index: usize,
        n_eff_guess: Option<f64>,
        window_lo: Option<[f64; 2]>,
        window_hi: Option<[f64; 2]>,
        waveform: FdtdWaveform,
    },
    /// Planar TF/SF plane-wave source propagating along `direction * e_axis` in homogeneous background `(eps_bg, mu_bg)`.
    PlaneWave {
        name: String,
        axis: usize,
        position_m: f64,
        direction: f64,
        /// Polarization angle (rad) in the right-handed transverse `(u, v)` plane (`0` -> `E_u`, `pi/2` -> `E_v`).
        pol_angle_rad: f64,
        eps_bg: f64,
        mu_bg: f64,
        waveform: FdtdWaveform,
    },
    /// Focused Gaussian beam injected across a transverse TF/SF plane at `position_m`.
    GaussianBeam {
        name: String,
        axis: usize,
        position_m: f64,
        direction: f64,
        focus: [f64; 3],
        waist_m: f64,
        pol_angle_rad: f64,
        eps_bg: f64,
        mu_bg: f64,
        waveform: FdtdWaveform,
    },
    /// Closed 2D/3D Total-Field / Scattered-Field (`TFSF`) box backed by a dispersion-matched 1D auxiliary Yee line!
    Tfsf {
        name: String,
        lo: [f64; 3],
        hi: [f64; 3],
        /// Incident propagation axis (`0 = x`, `1 = y`, `2 = z`).
        axis: usize,
        /// `+1.0` (`+axis`) or `-1.0` (`-axis`).
        direction: f64,
        /// Polarization angle (rad) in `(u, v)` (`0` -> `E_u`, `pi/2` -> `E_v`).
        pol_angle_rad: f64,
        eps_bg: f64,
        mu_bg: f64,
        waveform: FdtdWaveform,
    },
    /// Soft electric or magnetic Hertzian point dipole at `position` (`amplitude = 1.0` -> `I*l = 1 A*m` or `1 V*m`).
    PointDipole {
        name: String,
        position: [f64; 3],
        /// Dipole component (`0 = x`, `1 = y`, `2 = z`).
        component: usize,
        magnetic: bool,
        waveform: FdtdWaveform,
    },
    /// Soft electric or magnetic Hertzian point dipole with explicit physical `current_a` (A or V) and `length_m` (m).
    ///
    /// Serializes identically to `"kind": "point_dipole"` with `"current_a"` and `"length_m"` optional fields.
    PointDipoleWithMoment {
        name: String,
        position: [f64; 3],
        /// Dipole component (`0 = x`, `1 = y`, `2 = z`).
        component: usize,
        magnetic: bool,
        current_a: Option<f64>,
        length_m: Option<f64>,
        waveform: FdtdWaveform,
    },
}

#[derive(Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
enum FdtdSourceSpecWire {
    ModeSource {
        name: String,
        axis: usize,
        position_m: f64,
        #[serde(default = "default_one")]
        direction: f64,
        #[serde(default = "default_mode_one")]
        mode_index: usize,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        n_eff_guess: Option<f64>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        window_lo: Option<[f64; 2]>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        window_hi: Option<[f64; 2]>,
        waveform: FdtdWaveform,
    },
    PlaneWave {
        name: String,
        axis: usize,
        position_m: f64,
        #[serde(default = "default_one")]
        direction: f64,
        #[serde(default)]
        pol_angle_rad: f64,
        #[serde(default = "default_one")]
        eps_bg: f64,
        #[serde(default = "default_one")]
        mu_bg: f64,
        waveform: FdtdWaveform,
    },
    GaussianBeam {
        name: String,
        axis: usize,
        position_m: f64,
        #[serde(default = "default_one")]
        direction: f64,
        focus: [f64; 3],
        waist_m: f64,
        #[serde(default)]
        pol_angle_rad: f64,
        #[serde(default = "default_one")]
        eps_bg: f64,
        #[serde(default = "default_one")]
        mu_bg: f64,
        waveform: FdtdWaveform,
    },
    Tfsf {
        name: String,
        lo: [f64; 3],
        hi: [f64; 3],
        axis: usize,
        #[serde(default = "default_one")]
        direction: f64,
        #[serde(default)]
        pol_angle_rad: f64,
        #[serde(default = "default_one")]
        eps_bg: f64,
        #[serde(default = "default_one")]
        mu_bg: f64,
        waveform: FdtdWaveform,
    },
    PointDipole {
        name: String,
        position: [f64; 3],
        component: usize,
        #[serde(default)]
        magnetic: bool,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        current_a: Option<f64>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        length_m: Option<f64>,
        waveform: FdtdWaveform,
    },
}

impl Serialize for FdtdSourceSpec {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let wire = match self {
            Self::ModeSource {
                name,
                axis,
                position_m,
                direction,
                mode_index,
                n_eff_guess,
                window_lo,
                window_hi,
                waveform,
            } => FdtdSourceSpecWire::ModeSource {
                name: name.clone(),
                axis: *axis,
                position_m: *position_m,
                direction: *direction,
                mode_index: *mode_index,
                n_eff_guess: *n_eff_guess,
                window_lo: *window_lo,
                window_hi: *window_hi,
                waveform: waveform.clone(),
            },
            Self::PlaneWave { name, axis, position_m, direction, pol_angle_rad, eps_bg, mu_bg, waveform } => {
                FdtdSourceSpecWire::PlaneWave {
                    name: name.clone(),
                    axis: *axis,
                    position_m: *position_m,
                    direction: *direction,
                    pol_angle_rad: *pol_angle_rad,
                    eps_bg: *eps_bg,
                    mu_bg: *mu_bg,
                    waveform: waveform.clone(),
                }
            }
            Self::GaussianBeam {
                name,
                axis,
                position_m,
                direction,
                focus,
                waist_m,
                pol_angle_rad,
                eps_bg,
                mu_bg,
                waveform,
            } => FdtdSourceSpecWire::GaussianBeam {
                name: name.clone(),
                axis: *axis,
                position_m: *position_m,
                direction: *direction,
                focus: *focus,
                waist_m: *waist_m,
                pol_angle_rad: *pol_angle_rad,
                eps_bg: *eps_bg,
                mu_bg: *mu_bg,
                waveform: waveform.clone(),
            },
            Self::Tfsf { name, lo, hi, axis, direction, pol_angle_rad, eps_bg, mu_bg, waveform } => {
                FdtdSourceSpecWire::Tfsf {
                    name: name.clone(),
                    lo: *lo,
                    hi: *hi,
                    axis: *axis,
                    direction: *direction,
                    pol_angle_rad: *pol_angle_rad,
                    eps_bg: *eps_bg,
                    mu_bg: *mu_bg,
                    waveform: waveform.clone(),
                }
            }
            Self::PointDipole { name, position, component, magnetic, waveform } => FdtdSourceSpecWire::PointDipole {
                name: name.clone(),
                position: *position,
                component: *component,
                magnetic: *magnetic,
                current_a: None,
                length_m: None,
                waveform: waveform.clone(),
            },
            Self::PointDipoleWithMoment { name, position, component, magnetic, current_a, length_m, waveform } => {
                FdtdSourceSpecWire::PointDipole {
                    name: name.clone(),
                    position: *position,
                    component: *component,
                    magnetic: *magnetic,
                    current_a: *current_a,
                    length_m: *length_m,
                    waveform: waveform.clone(),
                }
            }
        };
        wire.serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for FdtdSourceSpec {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        let wire = FdtdSourceSpecWire::deserialize(deserializer)?;
        Ok(match wire {
            FdtdSourceSpecWire::ModeSource {
                name,
                axis,
                position_m,
                direction,
                mode_index,
                n_eff_guess,
                window_lo,
                window_hi,
                waveform,
            } => Self::ModeSource {
                name,
                axis,
                position_m,
                direction,
                mode_index,
                n_eff_guess,
                window_lo,
                window_hi,
                waveform,
            },
            FdtdSourceSpecWire::PlaneWave {
                name,
                axis,
                position_m,
                direction,
                pol_angle_rad,
                eps_bg,
                mu_bg,
                waveform,
            } => Self::PlaneWave { name, axis, position_m, direction, pol_angle_rad, eps_bg, mu_bg, waveform },
            FdtdSourceSpecWire::GaussianBeam {
                name,
                axis,
                position_m,
                direction,
                focus,
                waist_m,
                pol_angle_rad,
                eps_bg,
                mu_bg,
                waveform,
            } => Self::GaussianBeam {
                name,
                axis,
                position_m,
                direction,
                focus,
                waist_m,
                pol_angle_rad,
                eps_bg,
                mu_bg,
                waveform,
            },
            FdtdSourceSpecWire::Tfsf { name, lo, hi, axis, direction, pol_angle_rad, eps_bg, mu_bg, waveform } => {
                Self::Tfsf { name, lo, hi, axis, direction, pol_angle_rad, eps_bg, mu_bg, waveform }
            }
            FdtdSourceSpecWire::PointDipole { name, position, component, magnetic, current_a, length_m, waveform } => {
                if current_a.is_some() || length_m.is_some() {
                    Self::PointDipoleWithMoment { name, position, component, magnetic, current_a, length_m, waveform }
                } else {
                    Self::PointDipole { name, position, component, magnetic, waveform }
                }
            }
        })
    }
}

fn default_mode_one() -> usize {
    1
}

impl FdtdSourceSpec {
    /// Constructs a calibrated Hertzian point dipole parameterized explicitly by drive current `current_a`
    /// and effective element length `length_m` (physical moment = `waveform.amplitude * current_a * length_m`).
    pub fn point_dipole(
        name: impl Into<String>,
        position: [f64; 3],
        component: usize,
        magnetic: bool,
        current_a: f64,
        length_m: f64,
        waveform: FdtdWaveform,
    ) -> Self {
        Self::PointDipoleWithMoment {
            name: name.into(),
            position,
            component,
            magnetic,
            current_a: Some(current_a),
            length_m: Some(length_m),
            waveform,
        }
    }

    pub fn name(&self) -> &str {
        spec_name(self)
    }

    pub fn dipole_moment_scale(&self) -> f64 {
        match self {
            Self::PointDipoleWithMoment { current_a, length_m, .. } => {
                current_a.unwrap_or(1.0) * length_m.unwrap_or(1.0)
            }
            _ => 1.0,
        }
    }

    pub fn waveform(&self) -> &FdtdWaveform {
        match self {
            Self::ModeSource { waveform, .. }
            | Self::PlaneWave { waveform, .. }
            | Self::GaussianBeam { waveform, .. }
            | Self::Tfsf { waveform, .. }
            | Self::PointDipole { waveform, .. }
            | Self::PointDipoleWithMoment { waveform, .. } => waveform,
        }
    }

    pub fn check_finite(&self) -> Result<(), String> {
        self.waveform().check_finite()?;
        match self {
            Self::ModeSource { axis, position_m, direction, n_eff_guess, window_lo, window_hi, .. } => {
                if *axis > 2
                    || !position_m.is_finite()
                    || !direction.is_finite()
                    || direction.abs() == 0.0
                    || n_eff_guess.is_some_and(|v| !v.is_finite() || v <= 0.0)
                    || window_lo.is_some_and(|w| !w[0].is_finite() || !w[1].is_finite())
                    || window_hi.is_some_and(|w| !w[0].is_finite() || !w[1].is_finite())
                {
                    return Err("ModeSource has invalid or non-finite parameters".into());
                }
            }
            Self::PlaneWave { axis, position_m, direction, pol_angle_rad, eps_bg, mu_bg, .. } => {
                if *axis > 2
                    || !position_m.is_finite()
                    || !direction.is_finite()
                    || !pol_angle_rad.is_finite()
                    || !(*eps_bg > 0.0 && eps_bg.is_finite())
                    || !(*mu_bg > 0.0 && mu_bg.is_finite())
                {
                    return Err("PlaneWave source has invalid or non-finite parameters".into());
                }
            }
            Self::GaussianBeam {
                axis, position_m, direction, focus, waist_m, pol_angle_rad, eps_bg, mu_bg, ..
            } => {
                if *axis > 2
                    || !position_m.is_finite()
                    || !direction.is_finite()
                    || focus.iter().any(|v| !v.is_finite())
                    || !(*waist_m > 0.0 && waist_m.is_finite())
                    || !pol_angle_rad.is_finite()
                    || !(*eps_bg > 0.0 && eps_bg.is_finite())
                    || !(*mu_bg > 0.0 && mu_bg.is_finite())
                {
                    return Err("GaussianBeam source has invalid or non-finite parameters".into());
                }
            }
            Self::Tfsf { lo, hi, axis, direction, pol_angle_rad, eps_bg, mu_bg, .. } => {
                if *axis > 2
                    || lo.iter().chain(hi).any(|v| !v.is_finite())
                    || !direction.is_finite()
                    || !pol_angle_rad.is_finite()
                    || !(*eps_bg > 0.0 && eps_bg.is_finite())
                    || !(*mu_bg > 0.0 && mu_bg.is_finite())
                {
                    return Err("TFSF source has invalid or non-finite parameters".into());
                }
            }
            Self::PointDipole { position, component, .. } => {
                if *component > 2 || position.iter().any(|v| !v.is_finite()) {
                    return Err("PointDipole source has invalid or non-finite parameters".into());
                }
            }
            Self::PointDipoleWithMoment { position, component, current_a, length_m, .. } => {
                if *component > 2
                    || position.iter().any(|v| !v.is_finite())
                    || current_a.is_some_and(|v| !v.is_finite())
                    || length_m.is_some_and(|v| !v.is_finite() || v <= 0.0)
                {
                    return Err("PointDipoleWithMoment source has invalid or non-finite parameters".into());
                }
            }
        }
        Ok(())
    }
}

/// 1D Auxiliary Yee propagator aligned with `grid`'s exact primal/dual coordinates along `axis`!
///
/// Stepping `e_1d` (`0..=n`) and `h_1d` (`0..n`) with the EXACT same `dt`, `inv_dp`, `inv_dd`, `eps_bg`, and `mu_bg`
/// as the 3D/2D interior produces algebraic `< 1e-14` empty-box TFSF cancellation!
#[derive(Clone, Debug)]
pub struct Aux1dYeeLine {
    pub axis: usize,
    pub dir_sign: f64,
    pub pad_left: usize,
    pub box_lo: usize,
    pub src_idx: usize,
    pub inject_vertex: usize,
    pub n: usize,
    pub e: Vec<f64>,
    pub h: Vec<f64>,
    pub inv_dp: Vec<f64>,
    pub inv_dd: Vec<f64>,
    pub ca: Vec<f64>,
    pub cb: Vec<f64>,
    pub da: Vec<f64>,
    pub db: Vec<f64>,
    pub dt_over_mu: f64,
    pub dt_over_eps: f64,
    pub waveform: FdtdWaveform,
    pub inc_e_trace: Vec<f64>,
}

impl Aux1dYeeLine {
    /// Builds a 1D auxiliary Yee line whose active window `grid_cell_lo .. grid_cell_hi` copies `grid`'s exact primal steps
    /// along `axis` (guaranteeing `< 1e-14` TFSF cancellation!), while extending uniformly on both sides into a 48-cell
    /// 4th-order impedance-matched 1D PML (`sigma_e / eps == sigma_m / mu`, `R_0 = 1e-12`) so zero echoes ever return!
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        grid: &YeeGrid,
        axis: usize,
        dir_sign: f64,
        inject_grid_vertex: usize,
        grid_cell_lo: usize,
        grid_cell_hi: usize,
        eps_bg: f64,
        mu_bg: f64,
        dt: f64,
        waveform: FdtdWaveform,
    ) -> Self {
        let pml_cells = 48usize;
        let lead_cells = 8usize;
        let pad_left = pml_cells + lead_cells;
        let pad_right = pml_cells + lead_cells;
        let dp_g = grid.axis_dp(axis);
        let n_g = dp_g.len();
        let c_lo = grid_cell_lo.min(n_g - 1);
        let c_hi = grid_cell_hi.clamp(c_lo + 1, n_g);
        let dl_l = dp_g[c_lo];
        let dl_r = dp_g[c_hi - 1];
        let n_win = c_hi - c_lo;
        let n = pad_left + n_win + pad_right;

        let mut dp = Vec::with_capacity(n);
        for _ in 0..pad_left {
            dp.push(dl_l);
        }
        dp.extend_from_slice(&dp_g[c_lo..c_hi]);
        for _ in 0..pad_right {
            dp.push(dl_r);
        }
        let inv_dp: Vec<f64> = dp.iter().map(|&d| 1.0 / d).collect();
        let mut dd = vec![0.0; n + 1];
        dd[0] = dp[0];
        dd[n] = dp[n - 1];
        for i in 1..n {
            dd[i] = 0.5 * (dp[i - 1] + dp[i]);
        }
        let inv_dd: Vec<f64> = dd.iter().map(|&d| 1.0 / d).collect();

        // Vertex coordinates on the 1D auxiliary line for smooth polynomial matched-absorber grading
        let mut x1d = vec![0.0; n + 1];
        for i in 0..n {
            x1d[i + 1] = x1d[i] + dp[i];
        }
        let vp = C0 / (eps_bg * mu_bg).sqrt();
        let d_pml_l = (x1d[pml_cells] - x1d[0]).max(1e-30);
        let d_pml_r = (x1d[n] - x1d[n - pml_cells]).max(1e-30);
        // Matched relaxation rate `nu = sigma_e / eps = sigma_m / mu` (`R(0) = exp(-2/(m+1) * nu_max * d / vp) = 1e-12`)
        let nu_max_l = -2.5 * vp * (1.0e-12_f64).ln() / d_pml_l;
        let nu_max_r = -2.5 * vp * (1.0e-12_f64).ln() / d_pml_r;
        let nu_at = |x: f64| -> f64 {
            if x < x1d[pml_cells] {
                let xi = ((x1d[pml_cells] - x) / d_pml_l).clamp(0.0, 1.0);
                nu_max_l * xi.powi(4)
            } else if x > x1d[n - pml_cells] {
                let xi = ((x - x1d[n - pml_cells]) / d_pml_r).clamp(0.0, 1.0);
                nu_max_r * xi.powi(4)
            } else {
                0.0
            }
        };

        let dt_over_eps = dt / (EPS0 * eps_bg);
        let dt_over_mu = dt / (MU0 * mu_bg);
        let mut ca = vec![1.0; n + 1];
        let mut cb = vec![dt_over_eps; n + 1];
        ca[0] = 0.0;
        cb[0] = 0.0;
        ca[n] = 0.0;
        cb[n] = 0.0;
        for i in 1..n {
            let half = 0.5 * nu_at(x1d[i]) * dt;
            ca[i] = (1.0 - half) / (1.0 + half);
            cb[i] = dt_over_eps / (1.0 + half);
        }
        let mut da = vec![1.0; n];
        let mut db = vec![dt_over_mu; n];
        for i in 0..n {
            let xc = 0.5 * (x1d[i] + x1d[i + 1]);
            let half = 0.5 * nu_at(xc) * dt;
            da[i] = (1.0 - half) / (1.0 + half);
            db[i] = dt_over_mu / (1.0 + half);
        }

        // Place unidirectional TF/SF source 4 cells upstream of the active window inside the uniform lossless lead!
        let g_clamped = inject_grid_vertex.clamp(c_lo, c_hi);
        let src_idx = if dir_sign >= 0.0 { pad_left - 4 } else { pad_left + n_win + 4 };

        Self {
            axis,
            dir_sign: if dir_sign >= 0.0 { 1.0 } else { -1.0 },
            pad_left,
            box_lo: c_lo,
            src_idx,
            inject_vertex: g_clamped,
            n,
            e: vec![0.0; n + 1],
            h: vec![0.0; n],
            inv_dp,
            inv_dd,
            ca,
            cb,
            da,
            db,
            dt_over_mu,
            dt_over_eps,
            waveform,
            inc_e_trace: Vec::new(),
        }
    }

    /// Reads `E_inc` at 3D grid primal vertex `iv` along `self.axis`.
    #[inline]
    pub fn e_at_vertex(&self, iv: usize) -> f64 {
        self.e[self.pad_left + iv.saturating_sub(self.box_lo)]
    }

    /// Reads `H_inc` at 3D grid cell `ic` along `self.axis`.
    #[inline]
    pub fn h_at_cell(&self, ic: usize) -> f64 {
        self.h[self.pad_left + ic.saturating_sub(self.box_lo)]
    }

    /// Advances `h` from `t_{n - 1/2}` to `t_{n + 1/2}` (`1D Faraday: mu dH_v/dt = - dE_u/ds`), including 1D TF/SF source at `t_n`.
    pub fn step_h(&mut self, t_n: f64, eta_bg: f64) {
        for i in 0..self.n {
            self.h[i] = self.da[i] * self.h[i] - self.db[i] * (self.e[i + 1] - self.e[i]) * self.inv_dp[i];
        }
        // Unidirectional 1D TF/SF injection of E_inc(src_idx, t_n)
        let e_src = self.waveform.eval(t_n);
        if self.dir_sign > 0.0 {
            let im = self.src_idx - 1;
            self.h[im] += self.dt_over_mu * e_src * self.inv_dp[im];
        } else {
            let ip = self.src_idx;
            self.h[ip] -= self.dt_over_mu * e_src * self.inv_dp[ip];
        }
        let _ = eta_bg;
    }

    /// Advances `e` from `t_n` to `t_{n + 1}` (`1D Ampere: eps dE_u/dt = - dH_v/ds`), including 1D TF/SF source at `t_{n + 1/2}`.
    pub fn step_e(&mut self, t_half: f64, eta_bg: f64, dt: f64) {
        for i in 1..self.n {
            self.e[i] = self.ca[i] * self.e[i] - self.cb[i] * (self.h[i] - self.h[i - 1]) * self.inv_dd[i];
        }
        // Unidirectional 1D TF/SF magnetic injection at adjacent cell center (spatial+temporal delay)
        let ds_src = 0.5 / self.inv_dp[if self.dir_sign > 0.0 { self.src_idx - 1 } else { self.src_idx }];
        let vp = (self.dt_over_eps * self.dt_over_mu).sqrt() / dt;
        let t_h = t_half + ds_src / vp.max(1e-30);
        // For +axis wave: H_v = +E_u / eta_bg; for -axis wave: H_v = -E_u / eta_bg
        let h_src = self.dir_sign * self.waveform.eval(t_h) / eta_bg;
        if self.dir_sign > 0.0 {
            self.e[self.src_idx] += self.dt_over_eps * h_src * self.inv_dd[self.src_idx];
        } else {
            self.e[self.src_idx] -= self.dt_over_eps * h_src * self.inv_dd[self.src_idx];
        }
        self.inc_e_trace.push(self.e_at_vertex(self.inject_vertex));
    }
}

/// Computes exact running-DFT spectrum `\sum_{n=0}^{N-1} trace[n] exp(-j omega (n + 1) dt) dt` of a recorded `E^{n+1}` trace.
pub fn spectrum_from_e_trace(trace: &[f64], freqs_hz: &[f64], dt: f64) -> Vec<C> {
    freqs_hz
        .iter()
        .map(|&f| {
            let w = 2.0 * PI * f;
            let mut acc = c(0.0, 0.0);
            for (n, &val) in trace.iter().enumerate() {
                if val != 0.0 {
                    let t_e = (n as f64 + 1.0) * dt;
                    let (sn, cs) = (w * t_e).sin_cos();
                    acc += c(cs, -sn) * (val * dt);
                }
            }
            acc
        })
        .collect()
}

/// Compiled runtime representation of an FDTD source.
#[derive(Clone, Debug)]
pub enum CompiledSource {
    Mode {
        name: String,
        profile: YeeModeProfile,
        waveform: FdtdWaveform,
        /// Group/phase delay `dt_h_shift` between `E(plane_idx, t_n)` and `H(h_cell_idx, t_{n+1/2})`.
        h_time_offset_s: f64,
        inv_dp_h: f64,
        inv_dd_e: f64,
    },
    PlaneSheet {
        name: String,
        axis: usize,
        dir_sign: f64,
        plane_idx: usize,
        h_cell_idx: usize,
        cos_pol: f64,
        sin_pol: f64,
        eta_bg: f64,
        aux: Aux1dYeeLine,
    },
    GaussianSheet {
        name: String,
        profile: YeeModeProfile,
        waveform: FdtdWaveform,
        h_time_offset_s: f64,
        inv_dp_h: f64,
        inv_dd_e: f64,
    },
    TfsfBox {
        name: String,
        /// Cell index box `[ix0..ix1, iy0..iy1, iz0..iz1]` of the total-field region (`ix0 >= 1, ix1 <= nx - 1`).
        i_lo: [usize; 3],
        i_hi: [usize; 3],
        axis: usize,
        cos_pol: f64,
        sin_pol: f64,
        eta_bg: f64,
        aux: Aux1dYeeLine,
    },
    Dipole {
        name: String,
        component: usize,
        magnetic: bool,
        /// `(slab_index, current_density_weight)` entries summing to `1 / dV`.
        weights: Vec<(usize, f64)>,
        waveform: FdtdWaveform,
    },
}

impl CompiledSource {
    #[allow(clippy::too_many_arguments)]
    pub fn compile(
        spec: &FdtdSourceSpec,
        grid: &YeeGrid,
        oracle: &FdtdGeometryOracle,
        problem: &Problem,
        boundaries: &super::ade_pml::FdtdBoundaries,
        media: &BTreeMap<i32, DomainMedium>,
        default_medium: DomainMedium,
        dt: f64,
    ) -> Result<Self, String> {
        let mut warnings = Vec::new();
        Self::compile_with_mats(spec, grid, oracle, problem, boundaries, media, default_medium, None, dt, &mut warnings)
    }

    #[allow(clippy::too_many_arguments)]
    pub fn compile_with_mats(
        spec: &FdtdSourceSpec,
        grid: &YeeGrid,
        oracle: &FdtdGeometryOracle,
        problem: &Problem,
        boundaries: &super::ade_pml::FdtdBoundaries,
        media: &BTreeMap<i32, DomainMedium>,
        default_medium: DomainMedium,
        mats: Option<&YeeMaterialCoeffs>,
        dt: f64,
        warnings: &mut Vec<(&'static str, String)>,
    ) -> Result<Self, String> {
        let is_2d = matches!(grid.dim, FdtdDim::TwoD { .. });
        match spec {
            FdtdSourceSpec::ModeSource {
                name,
                axis,
                position_m,
                direction,
                mode_index,
                n_eff_guess,
                window_lo,
                window_hi,
                waveform,
            } => {
                let f0 = waveform.center_freq_hz();
                let profile = solve_yee_plane_mode_with_mats(
                    grid,
                    oracle,
                    problem,
                    boundaries,
                    media,
                    default_medium,
                    mats,
                    *axis,
                    *position_m,
                    *direction,
                    *window_lo,
                    *window_hi,
                    f0,
                    *mode_index,
                    *n_eff_guess,
                    warnings,
                )?;
                // Distance from `plane_pos_m` to `h_cell_idx` center along `+sign * e_axis` is `-0.5 * dp[h_cell_idx]` (upstream!):
                // so `H(y_h, t_{n+1/2})` leads `E(y_e, t_n)` in phase by `+0.5 * dp_h * Re(neff) / C0`!
                let dp_h = grid.axis_dp(*axis)[profile.h_cell_idx];
                let dd_e = grid.axis_dd(*axis)[profile.plane_idx];
                let h_time_offset_s = 0.5 * dp_h * profile.neff.re / C0;
                Ok(Self::Mode {
                    name: name.clone(),
                    profile,
                    waveform: waveform.clone(),
                    h_time_offset_s,
                    inv_dp_h: 1.0 / dp_h,
                    inv_dd_e: 1.0 / dd_e,
                })
            }
            FdtdSourceSpec::PlaneWave { name, axis, position_m, direction, pol_angle_rad, eps_bg, mu_bg, waveform } => {
                if is_2d && *axis == 1 {
                    return Err("2D FDTD PlaneWave cannot propagate along out-of-plane axis y".into());
                }
                let n_ax = grid.axis_centers(*axis).len();
                let plane_idx = grid.nearest_vertex(*axis, *position_m).clamp(1, n_ax - 1);
                let dir_sign = if *direction >= 0.0 { 1.0 } else { -1.0 };
                let h_cell_idx = if dir_sign > 0.0 { plane_idx - 1 } else { plane_idx };
                let eta_bg = (MU0 * *mu_bg / (EPS0 * *eps_bg)).sqrt();
                let (sin_pol, cos_pol) = pol_angle_rad.sin_cos();
                let aux = Aux1dYeeLine::new(
                    grid,
                    *axis,
                    dir_sign,
                    plane_idx,
                    plane_idx - 1,
                    (plane_idx + 1).min(n_ax),
                    *eps_bg,
                    *mu_bg,
                    dt,
                    waveform.clone(),
                );
                Ok(Self::PlaneSheet {
                    name: name.clone(),
                    axis: *axis,
                    dir_sign,
                    plane_idx,
                    h_cell_idx,
                    cos_pol,
                    sin_pol,
                    eta_bg,
                    aux,
                })
            }
            FdtdSourceSpec::GaussianBeam {
                name,
                axis,
                position_m,
                direction,
                focus,
                waist_m,
                pol_angle_rad,
                eps_bg,
                mu_bg,
                waveform,
            } => {
                if is_2d && *axis == 1 {
                    return Err("2D FDTD GaussianBeam cannot propagate along out-of-plane axis y".into());
                }
                let n_ax = grid.axis_centers(*axis).len();
                let plane_idx = grid.nearest_vertex(*axis, *position_m).clamp(1, n_ax - 1);
                let plane_pos_m = grid.axis_vertices(*axis)[plane_idx];
                let dir_sign = if *direction >= 0.0 { 1.0 } else { -1.0 };
                let h_cell_idx = if dir_sign > 0.0 { plane_idx - 1 } else { plane_idx };
                let (u_ax, v_ax) = rh_uv_axes(*axis);
                let n_bg = (*eps_bg * *mu_bg).sqrt();
                let eta_bg = (MU0 * *mu_bg / (EPS0 * *eps_bg)).sqrt();
                let k = 2.0 * PI * waveform.center_freq_hz() * n_bg / C0;
                let zr = 0.5 * k * waist_m * waist_m;
                let zeta = dir_sign * (plane_pos_m - focus[*axis]);
                let q_z = c(zeta, zr);
                let q_0 = c(0.0, zr);
                let (sin_p, cos_p) = pol_angle_rad.sin_cos();

                let eval_beam = |u: f64, v: f64| -> (C, C, C, C) {
                    let du = u - focus[u_ax];
                    let dv = if is_2d && v_ax == 1 { 0.0 } else { v - focus[v_ax] };
                    let r2 = if is_2d && u_ax == 1 { dv * dv } else { du * du + dv * dv };
                    let amp = if is_2d { (q_0 / q_z).sqrt() } else { q_0 / q_z };
                    let ph = (c(0.0, -k * zeta) - c(0.0, k * r2) / (q_z * 2.0)).exp();
                    let g = amp * ph;
                    let eu = g * cos_p;
                    let ev = g * sin_p;
                    // Right-handed `(e_u, e_v, +dir_sign * e_axis)`:
                    // `(E x H^*) . (dir_sign * e_axis) > 0 => h_v = dir_sign * eu / eta, h_u = -dir_sign * ev / eta`!
                    let hu = -ev * (dir_sign / eta_bg);
                    let hv = eu * (dir_sign / eta_bg);
                    (eu, ev, hu, hv)
                };

                let to_grid_idx = |ia: usize, iu: usize, iv: usize| -> usize {
                    let mut ijk = [0usize; 3];
                    ijk[*axis] = ia;
                    ijk[u_ax] = iu;
                    ijk[v_ax] = iv;
                    grid.idx(ijk[0], ijk[1], ijk[2])
                };

                let nu = grid.axis_centers(u_ax).len();
                let nv = grid.axis_centers(v_ax).len();
                let iv_hi = if is_2d && v_ax == 1 { 0 } else { nv };
                let iu_hi = if is_2d && u_ax == 1 { 0 } else { nu };

                let mut e_u_samples = Vec::new();
                let mut e_v_samples = Vec::new();
                let mut h_u_samples = Vec::new();
                let mut h_v_samples = Vec::new();

                for iu in 0..nu {
                    let u = grid.axis_centers(u_ax)[iu];
                    for iv in 0..=iv_hi {
                        let v = if is_2d && v_ax == 1 { 0.0 } else { grid.axis_vertices(v_ax)[iv] };
                        let (eu, _, _, hv) = eval_beam(u, v);
                        if eu.norm() > 1e-15 {
                            e_u_samples.push((to_grid_idx(plane_idx, iu, iv), eu));
                        }
                        if hv.norm() > 1e-15 {
                            h_v_samples.push((to_grid_idx(h_cell_idx, iu, iv), hv));
                        }
                    }
                }
                for iu in 0..=iu_hi {
                    let u = if is_2d && u_ax == 1 { 0.0 } else { grid.axis_vertices(u_ax)[iu] };
                    for iv in 0..nv {
                        let v = grid.axis_centers(v_ax)[iv];
                        let (_, ev, hu, _) = eval_beam(u, v);
                        if ev.norm() > 1e-15 {
                            e_v_samples.push((to_grid_idx(plane_idx, iu, iv), ev));
                        }
                        if hu.norm() > 1e-15 {
                            h_u_samples.push((to_grid_idx(h_cell_idx, iu, iv), hu));
                        }
                    }
                }

                let dp_h = grid.axis_dp(*axis)[h_cell_idx];
                let dd_e = grid.axis_dd(*axis)[plane_idx];
                let profile = YeeModeProfile {
                    freq_hz: waveform.center_freq_hz(),
                    axis: *axis,
                    sign: dir_sign,
                    plane_idx,
                    plane_pos_m,
                    h_cell_idx,
                    neff: c(n_bg, 0.0),
                    beta: c(k, 0.0),
                    z_mode_ohm: eta_bg,
                    u_axis: u_ax,
                    v_axis: v_ax,
                    e_u_samples,
                    e_v_samples,
                    h_u_samples,
                    h_v_samples,
                    monitor_patches: Vec::new(),
                };
                Ok(Self::GaussianSheet {
                    name: name.clone(),
                    profile,
                    waveform: waveform.clone(),
                    h_time_offset_s: 0.5 * dp_h * n_bg / C0,
                    inv_dp_h: 1.0 / dp_h,
                    inv_dd_e: 1.0 / dd_e,
                })
            }
            FdtdSourceSpec::Tfsf { lo, hi, axis, direction, pol_angle_rad, eps_bg, mu_bg, waveform, .. } => {
                if is_2d && *axis == 1 {
                    return Err("2D FDTD TFSF source cannot propagate along out-of-plane axis y".into());
                }
                let mut i_lo = [0usize; 3];
                let mut i_hi = [0usize; 3];
                for a in 0..3 {
                    if is_2d && a == 1 {
                        i_lo[1] = 0;
                        i_hi[1] = 1;
                    } else {
                        let n_a = grid.axis_centers(a).len();
                        let a_lo = grid.nearest_vertex(a, lo[a].min(hi[a])).clamp(1, n_a.saturating_sub(2).max(1));
                        let a_hi = grid
                            .nearest_vertex(a, lo[a].max(hi[a]))
                            .clamp(a_lo + 1, n_a.saturating_sub(1).max(a_lo + 1));
                        if a_hi >= n_a {
                            return Err(format!(
                                "TFSF box along axis {a} needs at least 1 scattered-field cell outside it"
                            ));
                        }
                        i_lo[a] = a_lo;
                        i_hi[a] = a_hi;
                    }
                }
                let dir_sign = if *direction >= 0.0 { 1.0 } else { -1.0 };
                let inject_v = if dir_sign > 0.0 { i_lo[*axis] } else { i_hi[*axis] };
                let eta_bg = (MU0 * *mu_bg / (EPS0 * *eps_bg)).sqrt();
                let (sin_pol, cos_pol) = pol_angle_rad.sin_cos();
                let aux = Aux1dYeeLine::new(
                    grid,
                    *axis,
                    dir_sign,
                    inject_v,
                    i_lo[*axis].saturating_sub(1),
                    (i_hi[*axis] + 1).min(grid.axis_centers(*axis).len()),
                    *eps_bg,
                    *mu_bg,
                    dt,
                    waveform.clone(),
                );
                Ok(Self::TfsfBox {
                    name: spec_name(spec).to_string(),
                    i_lo,
                    i_hi,
                    axis: *axis,
                    cos_pol,
                    sin_pol,
                    eta_bg,
                    aux,
                })
            }
            FdtdSourceSpec::PointDipole { name, position, component, magnetic, waveform } => {
                let is_center = match (*magnetic, *component) {
                    (false, 0) => [true, false, false],
                    (false, 1) => [false, true, false],
                    (false, _) => [false, false, true],
                    (true, 0) => [false, true, true],
                    (true, 1) => [true, false, true],
                    (true, _) => [true, true, false],
                };
                let weights = trilinear_dipole_weights(grid, is_center, *position);
                Ok(Self::Dipole {
                    name: name.clone(),
                    component: *component,
                    magnetic: *magnetic,
                    weights,
                    waveform: waveform.clone(),
                })
            }
            FdtdSourceSpec::PointDipoleWithMoment {
                name,
                position,
                component,
                magnetic,
                current_a,
                length_m,
                waveform,
            } => {
                let is_center = match (*magnetic, *component) {
                    (false, 0) => [true, false, false],
                    (false, 1) => [false, true, false],
                    (false, _) => [false, false, true],
                    (true, 0) => [false, true, true],
                    (true, 1) => [true, false, true],
                    (true, _) => [true, true, false],
                };
                let scale = current_a.unwrap_or(1.0) * length_m.unwrap_or(1.0);
                let mut weights = trilinear_dipole_weights(grid, is_center, *position);
                for w in &mut weights {
                    w.1 *= scale;
                }
                Ok(Self::Dipole {
                    name: name.clone(),
                    component: *component,
                    magnetic: *magnetic,
                    weights,
                    waveform: waveform.clone(),
                })
            }
        }
    }
}

fn spec_name(s: &FdtdSourceSpec) -> &str {
    match s {
        FdtdSourceSpec::ModeSource { name, .. }
        | FdtdSourceSpec::PlaneWave { name, .. }
        | FdtdSourceSpec::GaussianBeam { name, .. }
        | FdtdSourceSpec::Tfsf { name, .. }
        | FdtdSourceSpec::PointDipole { name, .. }
        | FdtdSourceSpec::PointDipoleWithMoment { name, .. } => name,
    }
}

fn trilinear_dipole_weights(grid: &YeeGrid, is_center: [bool; 3], p: [f64; 3]) -> Vec<(usize, f64)> {
    let is_2d = matches!(grid.dim, FdtdDim::TwoD { .. });
    let bracket = |coords: &[f64], x: f64| -> [(usize, f64); 2] {
        let m = coords.len();
        if m <= 1 || x <= coords[0] {
            return [(0, 1.0), (0, 0.0)];
        }
        if x >= coords[m - 1] {
            return [(m - 1, 1.0), (m - 1, 0.0)];
        }
        let hi = match coords.binary_search_by(|v| v.total_cmp(&x)) {
            Ok(i) => return [(i, 1.0), (i, 0.0)],
            Err(i) => i.clamp(1, m - 1),
        };
        let lo = hi - 1;
        let t = ((x - coords[lo]) / (coords[hi] - coords[lo]).max(1e-30)).clamp(0.0, 1.0);
        [(lo, 1.0 - t), (hi, t)]
    };

    let wx = bracket(if is_center[0] { &grid.cx } else { &grid.vx }, p[0]);
    let wy = if is_2d { [(0, 1.0), (0, 0.0)] } else { bracket(if is_center[1] { &grid.cy } else { &grid.vy }, p[1]) };
    let wz = bracket(if is_center[2] { &grid.cz } else { &grid.vz }, p[2]);

    let mut map: BTreeMap<usize, f64> = BTreeMap::new();
    for &(ix, tx) in &wx {
        let dx = if is_center[0] { grid.dp_x[ix] } else { grid.dd_x[ix] };
        for &(iy, ty) in &wy {
            let dy = if is_2d {
                1.0
            } else if is_center[1] {
                grid.dp_y[iy]
            } else {
                grid.dd_y[iy]
            };
            for &(iz, tz) in &wz {
                let dz = if is_center[2] { grid.dp_z[iz] } else { grid.dd_z[iz] };
                let w = tx * ty * tz;
                if w > 1e-14 {
                    let dv = (dx * dy * dz).max(1e-36);
                    *map.entry(grid.idx(ix, iy, iz)).or_insert(0.0) += w / dv;
                }
            }
        }
    }
    map.into_iter().collect()
}

// ------------------------------------------------------------------ Monitor Specifications & Results

#[inline]
fn is_false(b: &bool) -> bool {
    !*b
}

pub(crate) fn validate_resonance_method(kind: &str) -> Result<(), String> {
    if matches!(kind, "prony" | "fdm" | "prony_stacked") {
        Ok(())
    } else {
        Err(format!("FDTD resonance_finder method must be 'prony', 'fdm', or 'prony_stacked', got '{kind}'"))
    }
}

pub(crate) fn validate_window_kind(kind: &str) -> Result<(), String> {
    if matches!(kind, "none" | "rect" | "rectangular" | "tukey" | "hann" | "hamming" | "blackman") {
        Ok(())
    } else {
        Err(format!(
            "FDTD resonance window must be 'none', 'rect', 'tukey', 'hann', 'hamming', or 'blackman', got '{kind}'"
        ))
    }
}

/// Global resonance-extraction configuration on [`super::FdtdStudyConfig`] (`PCBC-6`).
///
/// Controls model order, ringdown time window bounds/taper, multi-order stability filtering,
/// and stacked multi-probe Matrix-Pencil fitting across all `FieldTimeMonitor` probes.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ResonanceFinderConfig {
    /// Extraction algorithm (`"prony"` default, `"fdm"`, or `"prony_stacked"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
    /// Global search frequency window `[f_min_hz, f_max_hz]`. Used by stacked fits and as default for probes without an explicit range.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub freq_range_hz: Option<[f64; 2]>,
    /// Maximum number of modes retained per fit (defaults to `8` when unset; supports `130+` for dense cavities).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_modes: Option<usize>,
    /// Matrix-Pencil Hankel subspace order `L` (`>= 2 * max_modes + 16` recommended for dense spectra).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub order: Option<usize>,
    /// Optional ringdown analysis start time (s). Defaults to `1.15 * pulse_end_s` when unset.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub start_time_s: Option<f64>,
    /// Optional ringdown analysis end time (s) truncating the time trace.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub end_time_s: Option<f64>,
    /// Optional time window function applied to the ringdown segment (`"none"`/`"rect"` default, `"tukey"`, `"hann"`, `"hamming"`, `"blackman"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub window: Option<String>,
    /// When `true`, filters poles via two-order stabilization diagram consistency (`freq` and decay consistency).
    #[serde(default, skip_serializing_if = "is_false")]
    pub stability_filter: bool,
    /// When `true`, computes a joint vertically stacked Hankel Matrix-Pencil fit across all `FieldTimeMonitor` probes (`FdtdMonitorData::stacked_resonances`).
    #[serde(default, skip_serializing_if = "is_false")]
    pub stacked: bool,
    /// Minimum amplitude threshold relative to strongest extracted mode (defaults to `0.02` for `<= 16` modes, `1e-4` for high-order/stacked).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_amplitude_ratio: Option<f64>,
}

impl ResonanceFinderConfig {
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }

    pub fn check_finite(&self) -> Result<(), String> {
        if let Some(ref m) = self.method {
            validate_resonance_method(m)?;
        }
        if self.freq_range_hz.is_some_and(|r| !r[0].is_finite() || !r[1].is_finite() || r[0] <= 0.0 || r[1] <= r[0]) {
            return Err("ResonanceFinderConfig freq_range_hz must satisfy 0 < f_min < f_max".into());
        }
        if self.max_modes == Some(0) {
            return Err("ResonanceFinderConfig max_modes must be >= 1".into());
        }
        if self.order.is_some_and(|o| o < 4) {
            return Err("ResonanceFinderConfig order must be >= 4".into());
        }
        if self.start_time_s.is_some_and(|t| !t.is_finite() || t < 0.0)
            || self.end_time_s.is_some_and(|t| !t.is_finite() || t <= 0.0)
        {
            return Err("ResonanceFinderConfig start_time_s / end_time_s must be finite and valid".into());
        }
        if self.start_time_s.zip(self.end_time_s).is_some_and(|(ts, te)| te <= ts) {
            return Err("ResonanceFinderConfig end_time_s must exceed start_time_s".into());
        }
        if let Some(ref w) = self.window {
            validate_window_kind(w)?;
        }
        if self.min_amplitude_ratio.is_some_and(|v| !v.is_finite() || !(0.0..=1.0).contains(&v)) {
            return Err("ResonanceFinderConfig min_amplitude_ratio must lie in [0, 1]".into());
        }
        Ok(())
    }
}

/// Parameters controlling low-level Matrix-Pencil / Prony harmonic inversion.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ResonanceExtractionOpts {
    pub max_modes: usize,
    pub order: Option<usize>,
    pub window: Option<String>,
    pub stability_filter: bool,
    pub min_amplitude_ratio: Option<f64>,
}

/// Monitor specification in `Study::Fdtd`.
#[derive(Clone, Debug, PartialEq)]
pub enum FdtdMonitorSpec {
    /// On-the-fly complex DFT field monitor over `[lo, hi]` (`None` = entire simulation domain).
    ///
    /// When `lo == hi` (`Some(p), Some(p)`), evaluated directly at point `p` on the staggered Yee grid via
    /// [`StaggeredStencil8`] without geometry-mesh interpolation, and returned in [`FdtdMonitorData::field_monitors`].
    FieldMonitor { name: String, lo: Option<[f64; 3]>, hi: Option<[f64; 3]>, freqs_hz: Vec<f64> },
    /// Planar Poynting-flux spectrum monitor `P(omega) = 0.5 Re int (E x H^*) . (normal_sign * e_axis) dS`.
    FluxMonitor {
        name: String,
        axis: usize,
        position_m: f64,
        normal_sign: f64,
        window_lo: Option<[f64; 2]>,
        window_hi: Option<[f64; 2]>,
        freqs_hz: Vec<f64>,
    },
    /// Cross-sectional FEM-seeded (`nyx-ems::modes`) modal wave monitor decomposing forward/backward amplitudes `(a_+, b_-)`.
    ModeMonitor {
        name: String,
        axis: usize,
        position_m: f64,
        /// Inward forward wave direction (`+1.0` along `+axis`, `-1.0` along `-axis`).
        forward_sign: f64,
        mode_index: usize,
        n_eff_guess: Option<f64>,
        window_lo: Option<[f64; 2]>,
        window_hi: Option<[f64; 2]>,
        freqs_hz: Vec<f64>,
    },
    /// Planar Rayleigh-Floquet grating diffraction monitor over periodic transverse unit cell.
    DiffractionMonitor {
        name: String,
        axis: usize,
        position_m: f64,
        /// Outward propagation sign (`+1.0` for `+axis`, `-1.0` for `-axis`).
        normal_sign: f64,
        eps_bg: f64,
        mu_bg: f64,
        /// Maximum Rayleigh order `|m| <= m_max`, `|n| <= n_max` (`3` by default).
        max_order: i32,
        freqs_hz: Vec<f64>,
    },
    /// Time-domain point probe with optional SVD Matrix-Pencil / Prony `ResonanceFinder`.
    FieldTimeMonitor {
        name: String,
        position: [f64; 3],
        /// `0 = Ex, 1 = Ey, 2 = Ez, 3 = Hx, 4 = Hy, 5 = Hz`.
        component: usize,
        sample_stride: usize,
        /// Optional frequency search window `[f_min_hz, f_max_hz]` enabling Prony/Matrix-Pencil `(f_0, Q)` extraction.
        prony_freq_range_hz: Option<[f64; 2]>,
        /// Optional start time (s) for ringdown fitting (`None` automatically starts after all finite source pulses end!).
        prony_start_time_s: Option<f64>,
        /// Optional resonance extractor (`None` or `"prony"` uses Matrix-Pencil Prony; `"fdm"` uses Mandelshtam–Taylor Filter Diagonalization).
        resonance_finder: Option<String>,
    },
    /// Time-domain point probe with full per-probe resonance order, end-time, windowing, and stability controls (`PCBC-6`).
    ///
    /// Serializes/deserializes seamlessly as `"kind": "field_time_monitor"`.
    FieldTimeMonitorConfigured {
        name: String,
        position: [f64; 3],
        component: usize,
        sample_stride: usize,
        prony_freq_range_hz: Option<[f64; 2]>,
        prony_start_time_s: Option<f64>,
        prony_end_time_s: Option<f64>,
        resonance_finder: Option<String>,
        max_modes: Option<usize>,
        order: Option<usize>,
        window: Option<String>,
        stability_filter: bool,
        min_amplitude_ratio: Option<f64>,
    },
}

#[derive(Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
#[allow(clippy::enum_variant_names)] // Serde snake_case tag names require `*_monitor`.
enum FdtdMonitorSpecWire {
    FieldMonitor {
        name: String,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        lo: Option<[f64; 3]>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        hi: Option<[f64; 3]>,
        freqs_hz: Vec<f64>,
    },
    FluxMonitor {
        name: String,
        axis: usize,
        position_m: f64,
        #[serde(default = "default_one")]
        normal_sign: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        window_lo: Option<[f64; 2]>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        window_hi: Option<[f64; 2]>,
        freqs_hz: Vec<f64>,
    },
    ModeMonitor {
        name: String,
        axis: usize,
        position_m: f64,
        #[serde(default = "default_one")]
        forward_sign: f64,
        #[serde(default = "default_mode_one")]
        mode_index: usize,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        n_eff_guess: Option<f64>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        window_lo: Option<[f64; 2]>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        window_hi: Option<[f64; 2]>,
        freqs_hz: Vec<f64>,
    },
    DiffractionMonitor {
        name: String,
        axis: usize,
        position_m: f64,
        #[serde(default = "default_one")]
        normal_sign: f64,
        #[serde(default = "default_one")]
        eps_bg: f64,
        #[serde(default = "default_one")]
        mu_bg: f64,
        #[serde(default = "default_max_order")]
        max_order: i32,
        freqs_hz: Vec<f64>,
    },
    FieldTimeMonitor {
        name: String,
        position: [f64; 3],
        #[serde(default)]
        component: usize,
        #[serde(default = "default_stride_one")]
        sample_stride: usize,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        prony_freq_range_hz: Option<[f64; 2]>,
        #[serde(default, skip_serializing_if = "Option::is_none", alias = "start_time_s")]
        prony_start_time_s: Option<f64>,
        #[serde(default, skip_serializing_if = "Option::is_none", alias = "end_time_s")]
        prony_end_time_s: Option<f64>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        resonance_finder: Option<String>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        max_modes: Option<usize>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        order: Option<usize>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        window: Option<String>,
        #[serde(default, skip_serializing_if = "is_false")]
        stability_filter: bool,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        min_amplitude_ratio: Option<f64>,
    },
}

impl Serialize for FdtdMonitorSpec {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let wire = match self {
            Self::FieldMonitor { name, lo, hi, freqs_hz } => {
                FdtdMonitorSpecWire::FieldMonitor { name: name.clone(), lo: *lo, hi: *hi, freqs_hz: freqs_hz.clone() }
            }
            Self::FluxMonitor { name, axis, position_m, normal_sign, window_lo, window_hi, freqs_hz } => {
                FdtdMonitorSpecWire::FluxMonitor {
                    name: name.clone(),
                    axis: *axis,
                    position_m: *position_m,
                    normal_sign: *normal_sign,
                    window_lo: *window_lo,
                    window_hi: *window_hi,
                    freqs_hz: freqs_hz.clone(),
                }
            }
            Self::ModeMonitor {
                name,
                axis,
                position_m,
                forward_sign,
                mode_index,
                n_eff_guess,
                window_lo,
                window_hi,
                freqs_hz,
            } => FdtdMonitorSpecWire::ModeMonitor {
                name: name.clone(),
                axis: *axis,
                position_m: *position_m,
                forward_sign: *forward_sign,
                mode_index: *mode_index,
                n_eff_guess: *n_eff_guess,
                window_lo: *window_lo,
                window_hi: *window_hi,
                freqs_hz: freqs_hz.clone(),
            },
            Self::DiffractionMonitor { name, axis, position_m, normal_sign, eps_bg, mu_bg, max_order, freqs_hz } => {
                FdtdMonitorSpecWire::DiffractionMonitor {
                    name: name.clone(),
                    axis: *axis,
                    position_m: *position_m,
                    normal_sign: *normal_sign,
                    eps_bg: *eps_bg,
                    mu_bg: *mu_bg,
                    max_order: *max_order,
                    freqs_hz: freqs_hz.clone(),
                }
            }
            Self::FieldTimeMonitor {
                name,
                position,
                component,
                sample_stride,
                prony_freq_range_hz,
                prony_start_time_s,
                resonance_finder,
            } => FdtdMonitorSpecWire::FieldTimeMonitor {
                name: name.clone(),
                position: *position,
                component: *component,
                sample_stride: *sample_stride,
                prony_freq_range_hz: *prony_freq_range_hz,
                prony_start_time_s: *prony_start_time_s,
                prony_end_time_s: None,
                resonance_finder: resonance_finder.clone(),
                max_modes: None,
                order: None,
                window: None,
                stability_filter: false,
                min_amplitude_ratio: None,
            },
            Self::FieldTimeMonitorConfigured {
                name,
                position,
                component,
                sample_stride,
                prony_freq_range_hz,
                prony_start_time_s,
                prony_end_time_s,
                resonance_finder,
                max_modes,
                order,
                window,
                stability_filter,
                min_amplitude_ratio,
            } => FdtdMonitorSpecWire::FieldTimeMonitor {
                name: name.clone(),
                position: *position,
                component: *component,
                sample_stride: *sample_stride,
                prony_freq_range_hz: *prony_freq_range_hz,
                prony_start_time_s: *prony_start_time_s,
                prony_end_time_s: *prony_end_time_s,
                resonance_finder: resonance_finder.clone(),
                max_modes: *max_modes,
                order: *order,
                window: window.clone(),
                stability_filter: *stability_filter,
                min_amplitude_ratio: *min_amplitude_ratio,
            },
        };
        wire.serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for FdtdMonitorSpec {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        let wire = FdtdMonitorSpecWire::deserialize(deserializer)?;
        Ok(match wire {
            FdtdMonitorSpecWire::FieldMonitor { name, lo, hi, freqs_hz } => {
                Self::FieldMonitor { name, lo, hi, freqs_hz }
            }
            FdtdMonitorSpecWire::FluxMonitor {
                name,
                axis,
                position_m,
                normal_sign,
                window_lo,
                window_hi,
                freqs_hz,
            } => Self::FluxMonitor { name, axis, position_m, normal_sign, window_lo, window_hi, freqs_hz },
            FdtdMonitorSpecWire::ModeMonitor {
                name,
                axis,
                position_m,
                forward_sign,
                mode_index,
                n_eff_guess,
                window_lo,
                window_hi,
                freqs_hz,
            } => Self::ModeMonitor {
                name,
                axis,
                position_m,
                forward_sign,
                mode_index,
                n_eff_guess,
                window_lo,
                window_hi,
                freqs_hz,
            },
            FdtdMonitorSpecWire::DiffractionMonitor {
                name,
                axis,
                position_m,
                normal_sign,
                eps_bg,
                mu_bg,
                max_order,
                freqs_hz,
            } => Self::DiffractionMonitor { name, axis, position_m, normal_sign, eps_bg, mu_bg, max_order, freqs_hz },
            FdtdMonitorSpecWire::FieldTimeMonitor {
                name,
                position,
                component,
                sample_stride,
                prony_freq_range_hz,
                prony_start_time_s,
                prony_end_time_s,
                resonance_finder,
                max_modes,
                order,
                window,
                stability_filter,
                min_amplitude_ratio,
            } => {
                if prony_end_time_s.is_some()
                    || max_modes.is_some()
                    || order.is_some()
                    || window.is_some()
                    || stability_filter
                    || min_amplitude_ratio.is_some()
                {
                    Self::FieldTimeMonitorConfigured {
                        name,
                        position,
                        component,
                        sample_stride,
                        prony_freq_range_hz,
                        prony_start_time_s,
                        prony_end_time_s,
                        resonance_finder,
                        max_modes,
                        order,
                        window,
                        stability_filter,
                        min_amplitude_ratio,
                    }
                } else {
                    Self::FieldTimeMonitor {
                        name,
                        position,
                        component,
                        sample_stride,
                        prony_freq_range_hz,
                        prony_start_time_s,
                        resonance_finder,
                    }
                }
            }
        })
    }
}

fn default_max_order() -> i32 {
    3
}
fn default_stride_one() -> usize {
    1
}

/// Returns `true` when `lo` and `hi` both specify the exact same wafer point `[x, y, z]` (`PCBC-9`).
#[inline]
pub fn is_point_field_monitor(lo: Option<[f64; 3]>, hi: Option<[f64; 3]>) -> bool {
    let (Some(a), Some(b)) = (lo, hi) else {
        return false;
    };
    (0..3).all(|k| {
        let scale = a[k].abs().max(b[k].abs()).max(1e-12);
        (a[k] - b[k]).abs() <= 1e-12 * scale
    })
}

impl FdtdMonitorSpec {
    /// Constructs a `FieldTimeMonitor` with full resonance-finder controls (`max_modes`, `order`, `end_time_s`, `window`, `stability_filter`).
    #[allow(clippy::too_many_arguments)]
    pub fn field_time_monitor_configured(
        name: impl Into<String>,
        position: [f64; 3],
        component: usize,
        sample_stride: usize,
        prony_freq_range_hz: Option<[f64; 2]>,
        prony_start_time_s: Option<f64>,
        prony_end_time_s: Option<f64>,
        resonance_finder: Option<String>,
        max_modes: Option<usize>,
        order: Option<usize>,
        window: Option<String>,
        stability_filter: bool,
        min_amplitude_ratio: Option<f64>,
    ) -> Self {
        Self::FieldTimeMonitorConfigured {
            name: name.into(),
            position,
            component,
            sample_stride,
            prony_freq_range_hz,
            prony_start_time_s,
            prony_end_time_s,
            resonance_finder,
            max_modes,
            order,
            window,
            stability_filter,
            min_amplitude_ratio,
        }
    }

    pub fn check_finite(&self) -> Result<(), String> {
        let check_freqs = |fs: &[f64]| -> Result<(), String> {
            if fs.is_empty() || fs.iter().any(|&f| !f.is_finite() || f <= 0.0) {
                return Err("FDTD monitor freqs_hz must be non-empty positive finite numbers".into());
            }
            Ok(())
        };
        let check_time_common = |position: &[f64; 3],
                                 component: usize,
                                 frange: Option<[f64; 2]>,
                                 t_start: Option<f64>,
                                 t_end: Option<f64>,
                                 finder: Option<&str>,
                                 max_modes: Option<usize>,
                                 order: Option<usize>,
                                 window: Option<&str>,
                                 min_amp: Option<f64>|
         -> Result<(), String> {
            if component > 5
                || position.iter().any(|v| !v.is_finite())
                || frange.is_some_and(|r| !r[0].is_finite() || !r[1].is_finite() || r[1] <= r[0] || r[0] <= 0.0)
                || t_start.is_some_and(|t| !t.is_finite() || t < 0.0)
                || t_end.is_some_and(|t| !t.is_finite() || t <= 0.0)
                || max_modes == Some(0)
                || order.is_some_and(|o| o < 4)
                || min_amp.is_some_and(|v| !v.is_finite() || !(0.0..=1.0).contains(&v))
            {
                return Err("FieldTimeMonitor parameters must be finite and valid".into());
            }
            if t_start.zip(t_end).is_some_and(|(ts, te)| te <= ts) {
                return Err("FieldTimeMonitor prony_end_time_s must exceed prony_start_time_s".into());
            }
            if let Some(kind) = finder {
                validate_resonance_method(kind)?;
            }
            if let Some(w) = window {
                validate_window_kind(w)?;
            }
            Ok(())
        };
        match self {
            Self::FieldMonitor { lo, hi, freqs_hz, .. } => {
                check_freqs(freqs_hz)?;
                if lo.is_some_and(|v| v.iter().any(|x| !x.is_finite()))
                    || hi.is_some_and(|v| v.iter().any(|x| !x.is_finite()))
                {
                    return Err("FieldMonitor bounds must be finite".into());
                }
            }
            Self::FluxMonitor { axis, position_m, normal_sign, window_lo, window_hi, freqs_hz, .. } => {
                check_freqs(freqs_hz)?;
                if *axis > 2
                    || !position_m.is_finite()
                    || !normal_sign.is_finite()
                    || window_lo.is_some_and(|w| !w[0].is_finite() || !w[1].is_finite())
                    || window_hi.is_some_and(|w| !w[0].is_finite() || !w[1].is_finite())
                {
                    return Err("FluxMonitor parameters must be finite and valid".into());
                }
            }
            Self::ModeMonitor {
                axis, position_m, forward_sign, n_eff_guess, window_lo, window_hi, freqs_hz, ..
            } => {
                check_freqs(freqs_hz)?;
                if *axis > 2
                    || !position_m.is_finite()
                    || !forward_sign.is_finite()
                    || n_eff_guess.is_some_and(|v| !v.is_finite() || v <= 0.0)
                    || window_lo.is_some_and(|w| !w[0].is_finite() || !w[1].is_finite())
                    || window_hi.is_some_and(|w| !w[0].is_finite() || !w[1].is_finite())
                {
                    return Err("ModeMonitor parameters must be finite and valid".into());
                }
            }
            Self::DiffractionMonitor { axis, position_m, normal_sign, eps_bg, mu_bg, freqs_hz, .. } => {
                check_freqs(freqs_hz)?;
                if *axis > 2
                    || !position_m.is_finite()
                    || !normal_sign.is_finite()
                    || !(*eps_bg > 0.0 && eps_bg.is_finite())
                    || !(*mu_bg > 0.0 && mu_bg.is_finite())
                {
                    return Err("DiffractionMonitor parameters must be finite and valid".into());
                }
            }
            Self::FieldTimeMonitor {
                position,
                component,
                prony_freq_range_hz,
                prony_start_time_s,
                resonance_finder,
                ..
            } => {
                check_time_common(
                    position,
                    *component,
                    *prony_freq_range_hz,
                    *prony_start_time_s,
                    None,
                    resonance_finder.as_deref(),
                    None,
                    None,
                    None,
                    None,
                )?;
            }
            Self::FieldTimeMonitorConfigured {
                position,
                component,
                prony_freq_range_hz,
                prony_start_time_s,
                prony_end_time_s,
                resonance_finder,
                max_modes,
                order,
                window,
                min_amplitude_ratio,
                ..
            } => {
                check_time_common(
                    position,
                    *component,
                    *prony_freq_range_hz,
                    *prony_start_time_s,
                    *prony_end_time_s,
                    resonance_finder.as_deref(),
                    *max_modes,
                    *order,
                    window.as_deref(),
                    *min_amplitude_ratio,
                )?;
            }
        }
        Ok(())
    }
}

/// Extracted resonance mode from `ResonanceFinder` (SVD Matrix-Pencil / Prony harmonic inversion).
pub use nyx_physics::PronyResonance;

/// Output of one `FluxMonitor`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FluxMonitorResult {
    pub name: String,
    pub freqs_hz: Vec<f64>,
    /// Raw integrated DFT Poynting flux `0.5 Re int (E_hat x H_hat^*) . n dS` (`W / Hz^2`).
    pub raw_flux_w_s2: Vec<f64>,
    /// Source-spectrum-normalized continuous-wave flux `raw_flux / |s_hat(f)|^2` (`W`).
    pub flux_normalized: Vec<f64>,
}

/// Output of one `ModeMonitor`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ModeMonitorResult {
    pub name: String,
    pub freqs_hz: Vec<f64>,
    pub neff: Vec<[f64; 2]>,
    pub z_mode_ohm: Vec<f64>,
    /// Forward (`+forward_sign`) source-normalized modal wave amplitude `[re, im]` (`sqrt(W)`).
    pub a_forward: Vec<[f64; 2]>,
    /// Backward (`-forward_sign`) source-normalized modal wave amplitude `[re, im]` (`sqrt(W)`).
    pub b_backward: Vec<[f64; 2]>,
}

/// One Rayleigh-Floquet order entry at one frequency in `DiffractionMonitorResult`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DiffractionOrderRow {
    pub m: i32,
    pub n: i32,
    /// Power flux (`W`, normalized by `|s_hat(f)|^2`) carried by TE/s, TM/p, and total `(m, n)` order.
    pub power_te: f64,
    pub power_tm: f64,
    pub power_total: f64,
    /// Diffraction efficiency `P_{mn} / P_inc` when incident plane-wave power `P_inc > 0`.
    pub efficiency_total: f64,
}

/// Output of one `DiffractionMonitor`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DiffractionMonitorResult {
    pub name: String,
    pub freqs_hz: Vec<f64>,
    pub orders_by_freq: Vec<Vec<DiffractionOrderRow>>,
    pub total_power: Vec<f64>,
    pub total_efficiency: Vec<f64>,
}

/// Output of one `FieldTimeMonitor`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TimeMonitorResult {
    pub name: String,
    pub position: [f64; 3],
    pub component: usize,
    pub dt_sample_s: f64,
    pub times_s: Vec<f64>,
    pub values: Vec<f64>,
    pub resonances: Vec<PronyResonance>,
}

/// Exact Yee-grid complex phasor output of a point `FieldMonitor` (`lo == hi`) (`PCBC-9`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FieldMonitorResult {
    pub name: String,
    pub position: [f64; 3],
    pub freqs_hz: Vec<f64>,
    /// Source-normalized complex phasor `[re, im]` of `Ex` (`V/m`), interpolated via `StaggeredStencil8`.
    pub ex: Vec<[f64; 2]>,
    pub ey: Vec<[f64; 2]>,
    pub ez: Vec<[f64; 2]>,
    pub hx: Vec<[f64; 2]>,
    pub hy: Vec<[f64; 2]>,
    pub hz: Vec<[f64; 2]>,
}

/// Frequency-domain DFT evaluation of a recorded `FieldTimeMonitor` trace (`PCBC-7`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct TimeMonitorDftResult {
    pub name: String,
    pub component: usize,
    pub freqs_hz: Vec<f64>,
    /// Unnormalized trace DFT `sum y(t_k) w(t_k) exp(-j 2 pi f t_k) dt_sample` (`[re, im]`).
    pub raw_dft: Vec<[f64; 2]>,
    /// Source-spectrum-normalized complex phasor (`raw_dft / s_hat(f)`) matching `FieldMonitor` units (`[re, im]`).
    pub normalized: Vec<[f64; 2]>,
    /// Complex source spectrum `s_hat(f)` used for normalization (`[re, im]`).
    pub source_spectrum: Vec<[f64; 2]>,
}

/// Serialized FDTD monitor summary stored under `FDTD_DATA_KEY` in `SolveResult::scalars`.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct FdtdMonitorData {
    pub n_steps_run: usize,
    pub dt_s: f64,
    pub grid_shape: [usize; 3],
    pub flux_monitors: Vec<FluxMonitorResult>,
    pub mode_monitors: Vec<ModeMonitorResult>,
    pub diffraction_monitors: Vec<DiffractionMonitorResult>,
    pub time_monitors: Vec<TimeMonitorResult>,
    /// Exact Yee-grid point DFT monitors (`FieldMonitor` with `lo == hi`, `PCBC-9`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub field_monitors: Vec<FieldMonitorResult>,
    /// Joint stacked multi-probe resonance fit results when `ResonanceFinderConfig::stacked == true` (`PCBC-6`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub stacked_resonances: Vec<PronyResonance>,
    /// Primary excitation waveform recorded for post-solve source-spectrum DFT normalization (`PCBC-7`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub primary_waveform: Option<FdtdWaveform>,
    /// Optional incident field trace for `PlaneWave`/`TFSF` post-solve source-spectrum normalization (`PCBC-7`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub source_trace_e: Vec<f64>,
}

/// Scalar key carrying `FdtdMonitorData` on `Study::Fdtd` results.
pub const FDTD_DATA_KEY: &str = "fdtd monitor data";

impl FdtdMonitorData {
    /// Deserializes `FdtdMonitorData` from `SolveResult::scalars` when present.
    pub fn of(res: &nyx_physics::SolveResult) -> Option<Self> {
        res.scalars.iter().find_map(|(k, v)| match (k.as_str(), v) {
            (FDTD_DATA_KEY, nyx_physics::Scalar::Text(txt)) => serde_json::from_str(txt).ok(),
            _ => None,
        })
    }

    /// Looks up a recorded `FieldTimeMonitor` by name.
    pub fn time_monitor(&self, name: &str) -> Option<&TimeMonitorResult> {
        self.time_monitors.iter().find(|m| m.name == name)
    }

    /// Looks up an exact Yee-grid point `FieldMonitor` (`lo == hi`) by name.
    pub fn field_monitor(&self, name: &str) -> Option<&FieldMonitorResult> {
        self.field_monitors.iter().find(|m| m.name == name)
    }

    /// Evaluates the primary source spectrum `s_hat(f)` at arbitrary frequencies `freqs_hz` (`PCBC-7`).
    pub fn source_spectrum(&self, freqs_hz: &[f64]) -> Vec<C> {
        if !self.source_trace_e.is_empty() && self.dt_s > 0.0 {
            spectrum_from_e_trace(&self.source_trace_e, freqs_hz, self.dt_s)
        } else if let Some(ref wf) = self.primary_waveform {
            wf.spectrum(freqs_hz, self.dt_s, self.n_steps_run)
        } else {
            vec![c(1.0, 0.0); freqs_hz.len()]
        }
    }

    /// Computes DFT of named `FieldTimeMonitor` at `freqs_hz` with optional source-spectrum normalization and windowing (`PCBC-7`).
    pub fn dft_time_monitor(
        &self,
        name: &str,
        freqs_hz: &[f64],
        normalize_by_source: bool,
        start_time_s: Option<f64>,
        end_time_s: Option<f64>,
        window: Option<&str>,
    ) -> Result<TimeMonitorDftResult, String> {
        if freqs_hz.is_empty() || freqs_hz.iter().any(|f| !f.is_finite() || *f <= 0.0) {
            return Err("freqs_hz must be non-empty positive finite frequencies".into());
        }
        if let Some(w) = window {
            validate_window_kind(w)?;
        }
        let tm = self.time_monitor(name).ok_or_else(|| format!("FDTD time monitor '{name}' not found"))?;
        let src = if normalize_by_source { Some(self.source_spectrum(freqs_hz)) } else { None };
        let mut out = dft_trace_at_freqs(
            &tm.times_s,
            &tm.values,
            tm.dt_sample_s,
            freqs_hz,
            src.as_deref(),
            start_time_s,
            end_time_s,
            window,
        );
        out.name = tm.name.clone();
        out.component = tm.component;
        Ok(out)
    }
}

/// Evaluates the discrete Fourier transform `sum y(t_k) w(t_k) exp(-j 2 pi f t_k) dt` of a recorded time trace
/// at arbitrary `freqs_hz`, optionally normalizing by `src_spec` (`PCBC-7`).
#[allow(clippy::too_many_arguments)]
pub fn dft_trace_at_freqs(
    times_s: &[f64],
    values: &[f64],
    dt_sample_s: f64,
    freqs_hz: &[f64],
    src_spec: Option<&[C]>,
    start_time_s: Option<f64>,
    end_time_s: Option<f64>,
    window: Option<&str>,
) -> TimeMonitorDftResult {
    let n = times_s.len().min(values.len());
    let (start_idx, end_idx) = time_slice_bounds(&times_s[..n], start_time_s, end_time_s);
    let ts = &times_s[start_idx..end_idx];
    let vs = &values[start_idx..end_idx];
    let mut windowed = vs.to_vec();
    apply_window_in_place(&mut windowed, window);

    let dt_eff = if dt_sample_s > 0.0 && dt_sample_s.is_finite() {
        dt_sample_s
    } else if ts.len() >= 2 {
        (ts[1] - ts[0]).abs().max(1e-30)
    } else {
        1.0
    };

    let s_peak = src_spec.map_or(1.0, |ss| ss.iter().map(|z| z.norm()).fold(0.0_f64, f64::max));
    let s_floor = 1e-6 * s_peak;

    let mut raw_dft = Vec::with_capacity(freqs_hz.len());
    let mut normalized = Vec::with_capacity(freqs_hz.len());
    let mut src_out = Vec::with_capacity(freqs_hz.len());

    for (fi, &freq) in freqs_hz.iter().enumerate() {
        let w = 2.0 * PI * freq;
        let mut acc = c(0.0, 0.0);
        for (&t, &v) in ts.iter().zip(&windowed) {
            if v != 0.0 {
                let (sn, cs) = (w * t).sin_cos();
                acc += c(cs, -sn) * (v * dt_eff);
            }
        }
        raw_dft.push([acc.re, acc.im]);
        let s_hat = src_spec.and_then(|ss| ss.get(fi).copied()).unwrap_or(c(1.0, 0.0));
        src_out.push([s_hat.re, s_hat.im]);
        let denom = if src_spec.is_some() {
            if s_hat.norm() >= s_floor && s_hat.norm() > 1e-30 {
                s_hat
            } else if s_peak > 1e-30 {
                c(s_peak, 0.0)
            } else {
                c(1.0, 0.0)
            }
        } else {
            c(1.0, 0.0)
        };
        let norm_v = acc / denom;
        normalized.push([norm_v.re, norm_v.im]);
    }

    TimeMonitorDftResult {
        name: String::new(),
        component: 0,
        freqs_hz: freqs_hz.to_vec(),
        raw_dft,
        normalized,
        source_spectrum: src_out,
    }
}

// ------------------------------------------------------------------ Runtime DFT Accumulators

/// Precomputed 8-point trilinear (4-point in 2D) interpolation stencil on a staggered Yee slab.
#[derive(Clone, Copy, Debug)]
pub struct StaggeredStencil8 {
    pub idx: [usize; 8],
    pub w: [f64; 8],
}

impl StaggeredStencil8 {
    pub fn build(grid: &YeeGrid, is_center: [bool; 3], p: [f64; 3]) -> Self {
        let bracket = |coords: &[f64], x: f64| -> (usize, usize, f64) {
            let m = coords.len();
            if m <= 1 || x <= coords[0] {
                return (0, 0, 0.0);
            }
            if x >= coords[m - 1] {
                return (m - 1, m - 1, 0.0);
            }
            let hi = match coords.binary_search_by(|v| v.total_cmp(&x)) {
                Ok(i) => return (i, i, 0.0),
                Err(i) => i.clamp(1, m - 1),
            };
            let lo = hi - 1;
            let denom = coords[hi] - coords[lo];
            let t = if denom.abs() > 1e-30 { ((x - coords[lo]) / denom).clamp(0.0, 1.0) } else { 0.0 };
            (lo, hi, t)
        };
        let (ix0, ix1, tx) = bracket(if is_center[0] { &grid.cx } else { &grid.vx }, p[0]);
        let (iz0, iz1, tz) = bracket(if is_center[2] { &grid.cz } else { &grid.vz }, p[2]);
        if matches!(grid.dim, FdtdDim::TwoD { .. }) {
            return Self {
                idx: [
                    grid.idx(ix0, 0, iz0),
                    grid.idx(ix1, 0, iz0),
                    grid.idx(ix0, 0, iz1),
                    grid.idx(ix1, 0, iz1),
                    0,
                    0,
                    0,
                    0,
                ],
                w: [(1.0 - tx) * (1.0 - tz), tx * (1.0 - tz), (1.0 - tx) * tz, tx * tz, 0.0, 0.0, 0.0, 0.0],
            };
        }
        let (iy0, iy1, ty) = bracket(if is_center[1] { &grid.cy } else { &grid.vy }, p[1]);
        Self {
            idx: [
                grid.idx(ix0, iy0, iz0),
                grid.idx(ix1, iy0, iz0),
                grid.idx(ix0, iy1, iz0),
                grid.idx(ix1, iy1, iz0),
                grid.idx(ix0, iy0, iz1),
                grid.idx(ix1, iy0, iz1),
                grid.idx(ix0, iy1, iz1),
                grid.idx(ix1, iy1, iz1),
            ],
            w: [
                (1.0 - tx) * (1.0 - ty) * (1.0 - tz),
                tx * (1.0 - ty) * (1.0 - tz),
                (1.0 - tx) * ty * (1.0 - tz),
                tx * ty * (1.0 - tz),
                (1.0 - tx) * (1.0 - ty) * tz,
                tx * (1.0 - ty) * tz,
                (1.0 - tx) * ty * tz,
                tx * ty * tz,
            ],
        }
    }

    #[inline]
    pub fn eval(&self, slab: &[f64]) -> f64 {
        self.w[0] * slab[self.idx[0]]
            + self.w[1] * slab[self.idx[1]]
            + self.w[2] * slab[self.idx[2]]
            + self.w[3] * slab[self.idx[3]]
            + self.w[4] * slab[self.idx[4]]
            + self.w[5] * slab[self.idx[5]]
            + self.w[6] * slab[self.idx[6]]
            + self.w[7] * slab[self.idx[7]]
    }
}

/// Planar patch `(pos_3d, area_m2)` used by `FluxMonitor` and `DiffractionMonitor`.
#[derive(Clone, Copy, Debug)]
pub struct PlanePatch {
    pub u: f64,
    pub v: f64,
    pub pos_3d: [f64; 3],
    pub area_m2: f64,
    pub stencils: [StaggeredStencil8; 4],
}

/// Running DFT accumulator for a planar `FluxMonitor`, `ModeMonitor`, or `DiffractionMonitor`.
#[derive(Clone, Debug)]
pub struct PlanarDftAccumulator {
    pub axis: usize,
    pub u_ax: usize,
    pub v_ax: usize,
    pub sign: f64,
    pub freqs_hz: Vec<f64>,
    pub patches: Vec<PlanePatch>,
    /// `n_freqs * n_patches` complex `[eu, ev, hu, hv]`.
    pub dft_eh: Vec<[C; 4]>,
    step_sampled: Vec<(C, C, C, C)>,
}

impl PlanarDftAccumulator {
    pub fn new(
        grid: &YeeGrid,
        axis: usize,
        position_m: f64,
        sign: f64,
        window_lo: Option<[f64; 2]>,
        window_hi: Option<[f64; 2]>,
        freqs_hz: Vec<f64>,
    ) -> Self {
        let is_2d = matches!(grid.dim, FdtdDim::TwoD { .. });
        let p_pos = grid.axis_vertices(axis)[grid.nearest_vertex(axis, position_m)];
        let (u_ax, v_ax) = rh_uv_axes(axis);
        let vu = grid.axis_vertices(u_ax);
        let vv = grid.axis_vertices(v_ax);
        let cu = grid.axis_centers(u_ax);
        let cv = grid.axis_centers(v_ax);
        let dpu = grid.axis_dp(u_ax);
        let dpv = grid.axis_dp(v_ax);

        let calc_range = |v: &[f64], lo: Option<f64>, hi: Option<f64>| -> (usize, usize) {
            let n = v.len() - 1;
            let l = lo.unwrap_or(v[0]);
            let h = hi.unwrap_or(v[n]);
            let mut i0 = 0;
            while i0 + 1 < n && v[i0 + 1] <= l + 1e-15 {
                i0 += 1;
            }
            let mut i1 = n;
            while i1 > i0 + 1 && v[i1 - 1] >= h - 1e-15 {
                i1 -= 1;
            }
            (i0, i1.max(i0 + 1))
        };

        let (iu0, iu1, iv0, iv1) = if is_2d && u_ax == 1 {
            let (jv0, jv1) = calc_range(vv, window_lo.map(|w| w[0]), window_hi.map(|w| w[0]));
            (0, 1, jv0, jv1)
        } else if is_2d && v_ax == 1 {
            let (ju0, ju1) = calc_range(vu, window_lo.map(|w| w[0]), window_hi.map(|w| w[0]));
            (ju0, ju1, 0, 1)
        } else {
            let (ju0, ju1) = calc_range(vu, window_lo.map(|w| w[0]), window_hi.map(|w| w[0]));
            let (jv0, jv1) = calc_range(vv, window_lo.map(|w| w[1]), window_hi.map(|w| w[1]));
            (ju0, ju1, jv0, jv1)
        };

        let e_center = |comp: usize| match comp {
            0 => [true, false, false],
            1 => [false, true, false],
            _ => [false, false, true],
        };
        let h_center = |comp: usize| match comp {
            0 => [false, true, true],
            1 => [true, false, true],
            _ => [true, true, false],
        };

        let mut patches = Vec::with_capacity((iu1 - iu0) * (iv1 - iv0));
        for iu in iu0..iu1 {
            for iv in iv0..iv1 {
                let u = if is_2d && u_ax == 1 { 0.0 } else { cu[iu] };
                let v = if is_2d && v_ax == 1 { 0.0 } else { cv[iv] };
                let mut p3 = [0.0; 3];
                p3[axis] = p_pos;
                p3[u_ax] = u;
                p3[v_ax] = v;
                let stencils = [
                    StaggeredStencil8::build(grid, e_center(u_ax), p3),
                    StaggeredStencil8::build(grid, e_center(v_ax), p3),
                    StaggeredStencil8::build(grid, h_center(u_ax), p3),
                    StaggeredStencil8::build(grid, h_center(v_ax), p3),
                ];
                patches.push(PlanePatch { u, v, pos_3d: p3, area_m2: dpu[iu] * dpv[iv], stencils });
            }
        }
        let n_tot = freqs_hz.len() * patches.len();
        let n_patches = patches.len();
        Self {
            axis,
            u_ax,
            v_ax,
            sign: if sign >= 0.0 { 1.0 } else { -1.0 },
            freqs_hz,
            patches,
            dft_eh: vec![[c(0.0, 0.0); 4]; n_tot],
            step_sampled: Vec::with_capacity(n_patches),
        }
    }

    /// Accumulates `E(t_n)` and `H(t_{n+1/2})` (plus optional imaginary Bloch twin `fields_im`) into the running DFT!
    pub fn accumulate(
        &mut self,
        _grid: &YeeGrid,
        fields_re: &YeeFields,
        fields_im: Option<&YeeFields>,
        t_e: f64,
        t_h: f64,
        dt: f64,
    ) {
        let np = self.patches.len();
        if np == 0 || self.freqs_hz.is_empty() {
            return;
        }
        let eu_r = match self.u_ax {
            0 => fields_re.ex.as_slice(),
            1 => fields_re.ey.as_slice(),
            _ => fields_re.ez.as_slice(),
        };
        let ev_r = match self.v_ax {
            0 => fields_re.ex.as_slice(),
            1 => fields_re.ey.as_slice(),
            _ => fields_re.ez.as_slice(),
        };
        let hu_r = match self.u_ax {
            0 => fields_re.hx.as_slice(),
            1 => fields_re.hy.as_slice(),
            _ => fields_re.hz.as_slice(),
        };
        let hv_r = match self.v_ax {
            0 => fields_re.hx.as_slice(),
            1 => fields_re.hy.as_slice(),
            _ => fields_re.hz.as_slice(),
        };

        self.step_sampled.clear();
        if let Some(fim) = fields_im {
            let eu_i = match self.u_ax {
                0 => fim.ex.as_slice(),
                1 => fim.ey.as_slice(),
                _ => fim.ez.as_slice(),
            };
            let ev_i = match self.v_ax {
                0 => fim.ex.as_slice(),
                1 => fim.ey.as_slice(),
                _ => fim.ez.as_slice(),
            };
            let hu_i = match self.u_ax {
                0 => fim.hx.as_slice(),
                1 => fim.hy.as_slice(),
                _ => fim.hz.as_slice(),
            };
            let hv_i = match self.v_ax {
                0 => fim.hx.as_slice(),
                1 => fim.hy.as_slice(),
                _ => fim.hz.as_slice(),
            };
            self.step_sampled.extend(self.patches.iter().map(|pt| {
                (
                    c(pt.stencils[0].eval(eu_r), pt.stencils[0].eval(eu_i)),
                    c(pt.stencils[1].eval(ev_r), pt.stencils[1].eval(ev_i)),
                    c(pt.stencils[2].eval(hu_r), pt.stencils[2].eval(hu_i)),
                    c(pt.stencils[3].eval(hv_r), pt.stencils[3].eval(hv_i)),
                )
            }));
        } else {
            self.step_sampled.extend(self.patches.iter().map(|pt| {
                (
                    c(pt.stencils[0].eval(eu_r), 0.0),
                    c(pt.stencils[1].eval(ev_r), 0.0),
                    c(pt.stencils[2].eval(hu_r), 0.0),
                    c(pt.stencils[3].eval(hv_r), 0.0),
                )
            }));
        }

        for (fi, &freq) in self.freqs_hz.iter().enumerate() {
            let w = 2.0 * PI * freq;
            let (sne, cse) = (w * t_e).sin_cos();
            let (snh, csh) = (w * t_h).sin_cos();
            let we = c(cse, -sne) * dt;
            let wh = c(csh, -snh) * dt;
            let row = &mut self.dft_eh[fi * np..(fi + 1) * np];
            for (slot, &(eu, ev, hu, hv)) in row.iter_mut().zip(&self.step_sampled) {
                slot[0] += eu * we;
                slot[1] += ev * we;
                slot[2] += hu * wh;
                slot[3] += hv * wh;
            }
        }
    }
}

/// Full-volume or sub-box 3D/2D DFT `FieldMonitor` accumulator at cell centers `(cx, cy, cz)`.
#[derive(Clone, Debug)]
pub struct VolumeFieldDft {
    pub name: String,
    pub freqs_hz: Vec<f64>,
    pub i_range: (usize, usize),
    pub j_range: (usize, usize),
    pub k_range: (usize, usize),
    /// `n_freqs * n_pts` of `[Ex, Ey, Ez, Hx, Hy, Hz]`.
    pub eh_dft: Vec<[C; 6]>,
    step_eh: Vec<[C; 6]>,
    step_weights: Vec<(C, C)>,
}

impl VolumeFieldDft {
    pub fn new(name: String, grid: &YeeGrid, lo: Option<[f64; 3]>, hi: Option<[f64; 3]>, freqs_hz: Vec<f64>) -> Self {
        let is_2d = matches!(grid.dim, FdtdDim::TwoD { .. });
        let pick = |ax: usize| -> (usize, usize) {
            if is_2d && ax == 1 {
                return (0, 1);
            }
            let v = grid.axis_vertices(ax);
            let n = v.len() - 1;
            let a = lo.map_or(v[0], |b| b[ax]);
            let b = hi.map_or(v[n], |b| b[ax]);
            let i0 = grid.locate_cell(ax, a.min(b));
            let i1 = (grid.locate_cell(ax, a.max(b)) + 1).min(n).max(i0 + 1);
            (i0, i1)
        };
        let (ir, jr, kr) = (pick(0), pick(1), pick(2));
        let n_pts = (ir.1 - ir.0) * (jr.1 - jr.0) * (kr.1 - kr.0);
        let n_freqs = freqs_hz.len();
        Self {
            name,
            eh_dft: vec![[c(0.0, 0.0); 6]; n_freqs * n_pts],
            step_eh: Vec::with_capacity(n_pts),
            step_weights: Vec::with_capacity(n_freqs),
            freqs_hz,
            i_range: ir,
            j_range: jr,
            k_range: kr,
        }
    }

    pub fn n_pts(&self) -> usize {
        (self.i_range.1 - self.i_range.0) * (self.j_range.1 - self.j_range.0) * (self.k_range.1 - self.k_range.0)
    }

    pub fn accumulate(
        &mut self,
        grid: &YeeGrid,
        fields_re: &YeeFields,
        fields_im: Option<&YeeFields>,
        t_e: f64,
        t_h: f64,
        dt: f64,
    ) {
        let n_pts = self.n_pts();
        if n_pts == 0 || self.freqs_hz.is_empty() {
            return;
        }
        let is_2d = matches!(grid.dim, FdtdDim::TwoD { .. });
        let ex_r = fields_re.ex.as_slice();
        let ey_r = fields_re.ey.as_slice();
        let ez_r = fields_re.ez.as_slice();
        let hx_r = fields_re.hx.as_slice();
        let hy_r = fields_re.hy.as_slice();
        let hz_r = fields_re.hz.as_slice();

        self.step_eh.clear();
        for ix in self.i_range.0..self.i_range.1 {
            for iy in self.j_range.0..self.j_range.1 {
                for iz in self.k_range.0..self.k_range.1 {
                    let g000 = grid.idx(ix, iy, iz);
                    let g100 = grid.idx(ix + 1, iy, iz);
                    let g001 = grid.idx(ix, iy, iz + 1);
                    let g101 = grid.idx(ix + 1, iy, iz + 1);
                    let avg_cell =
                        |ex: &[f64], ey: &[f64], ez: &[f64], hx: &[f64], hy: &[f64], hz: &[f64]| -> [f64; 6] {
                            if is_2d {
                                [
                                    0.5 * (ex[g000] + ex[g001]),
                                    0.25 * (ey[g000] + ey[g100] + ey[g001] + ey[g101]),
                                    0.5 * (ez[g000] + ez[g100]),
                                    0.5 * (hx[g000] + hx[g100]),
                                    hy[g000],
                                    0.5 * (hz[g000] + hz[g001]),
                                ]
                            } else {
                                let g010 = grid.idx(ix, iy + 1, iz);
                                let g110 = grid.idx(ix + 1, iy + 1, iz);
                                let g011 = grid.idx(ix, iy + 1, iz + 1);
                                [
                                    0.25 * (ex[g000] + ex[g010] + ex[g001] + ex[g011]),
                                    0.25 * (ey[g000] + ey[g100] + ey[g001] + ey[g101]),
                                    0.25 * (ez[g000] + ez[g100] + ez[g010] + ez[g110]),
                                    0.5 * (hx[g000] + hx[g100]),
                                    0.5 * (hy[g000] + hy[g010]),
                                    0.5 * (hz[g000] + hz[g001]),
                                ]
                            }
                        };
                    let vr = avg_cell(ex_r, ey_r, ez_r, hx_r, hy_r, hz_r);
                    if let Some(fim) = fields_im {
                        let vi = avg_cell(
                            fim.ex.as_slice(),
                            fim.ey.as_slice(),
                            fim.ez.as_slice(),
                            fim.hx.as_slice(),
                            fim.hy.as_slice(),
                            fim.hz.as_slice(),
                        );
                        self.step_eh.push([
                            c(vr[0], vi[0]),
                            c(vr[1], vi[1]),
                            c(vr[2], vi[2]),
                            c(vr[3], vi[3]),
                            c(vr[4], vi[4]),
                            c(vr[5], vi[5]),
                        ]);
                    } else {
                        self.step_eh.push([
                            c(vr[0], 0.0),
                            c(vr[1], 0.0),
                            c(vr[2], 0.0),
                            c(vr[3], 0.0),
                            c(vr[4], 0.0),
                            c(vr[5], 0.0),
                        ]);
                    }
                }
            }
        }

        self.step_weights.clear();
        self.step_weights.extend(self.freqs_hz.iter().map(|&f| {
            let w = 2.0 * PI * f;
            let (sne, cse) = (w * t_e).sin_cos();
            let (snh, csh) = (w * t_h).sin_cos();
            (c(cse, -sne) * dt, c(csh, -snh) * dt)
        }));

        let run_par = femcore::par::threads() > 1 && self.eh_dft.len() >= 16_384;
        let step_eh = &self.step_eh;
        let weights = &self.step_weights;
        femcore::par::for_chunks_mut(&mut self.eh_dft, n_pts, run_par, |fi, slice| {
            let (we, wh) = weights[fi];
            for (slot, v) in slice.iter_mut().zip(step_eh) {
                slot[0] += v[0] * we;
                slot[1] += v[1] * we;
                slot[2] += v[2] * we;
                slot[3] += v[3] * wh;
                slot[4] += v[4] * wh;
                slot[5] += v[5] * wh;
            }
        });
    }

    /// Interpolates source-normalized complex `(E, H)` at wafer point `p` for frequency index `fi`.
    pub fn sample_point_eh(&self, grid: &YeeGrid, fi: usize, src_spec: C, p: [f64; 3]) -> ([C; 3], [C; 3]) {
        let n_pts = self.n_pts();
        if n_pts == 0 || src_spec.norm() <= 1e-30 {
            return ([c(0.0, 0.0); 3], [c(0.0, 0.0); 3]);
        }
        let inv_s = c(1.0, 0.0) / src_spec;
        let is_2d = matches!(grid.dim, FdtdDim::TwoD { .. });
        let nj = self.j_range.1 - self.j_range.0;
        let nk = self.k_range.1 - self.k_range.0;
        let base = fi * n_pts;

        let cx_sub = &grid.cx[self.i_range.0..self.i_range.1];
        let cz_sub = &grid.cz[self.k_range.0..self.k_range.1];

        let bracket = |coords: &[f64], x: f64| -> (usize, usize, f64) {
            let m = coords.len();
            if m <= 1 || x <= coords[0] {
                return (0, 0, 0.0);
            }
            if x >= coords[m - 1] {
                return (m - 1, m - 1, 0.0);
            }
            let hi = match coords.binary_search_by(|v| v.total_cmp(&x)) {
                Ok(i) => return (i, i, 0.0),
                Err(i) => i.clamp(1, m - 1),
            };
            let lo = hi - 1;
            let t = ((x - coords[lo]) / (coords[hi] - coords[lo]).max(1e-30)).clamp(0.0, 1.0);
            (lo, hi, t)
        };

        let (ix0, ix1, tx) = bracket(cx_sub, p[0]);
        let (iz0, iz1, tz) = bracket(cz_sub, p[2]);
        let (iy0, iy1, ty) = if is_2d { (0, 0, 0.0) } else { bracket(&grid.cy[self.j_range.0..self.j_range.1], p[1]) };

        let at = |ix: usize, iy: usize, iz: usize| -> [C; 6] { self.eh_dft[base + (ix * nj + iy) * nk + iz] };
        let lerp = |a: [C; 6], b: [C; 6], t: f64| -> [C; 6] { std::array::from_fn(|m| a[m] * (1.0 - t) + b[m] * t) };

        let v = if is_2d {
            let v0 = lerp(at(ix0, 0, iz0), at(ix0, 0, iz1), tz);
            let v1 = lerp(at(ix1, 0, iz0), at(ix1, 0, iz1), tz);
            lerp(v0, v1, tx)
        } else {
            let c00 = lerp(at(ix0, iy0, iz0), at(ix1, iy0, iz0), tx);
            let c01 = lerp(at(ix0, iy0, iz1), at(ix1, iy0, iz1), tx);
            let c10 = lerp(at(ix0, iy1, iz0), at(ix1, iy1, iz0), tx);
            let c11 = lerp(at(ix0, iy1, iz1), at(ix1, iy1, iz1), tx);
            let c0 = lerp(c00, c10, ty);
            let c1 = lerp(c01, c11, ty);
            lerp(c0, c1, tz)
        };

        ([v[0] * inv_s, v[1] * inv_s, v[2] * inv_s], [v[3] * inv_s, v[4] * inv_s, v[5] * inv_s])
    }
}

/// Exact staggered Yee-grid complex DFT point monitor (`FieldMonitor` with `lo == hi`, `PCBC-9`).
///
/// Unlike [`VolumeFieldDft`], evaluates all 6 components `(Ex, Ey, Ez, Hx, Hy, Hz)` directly at the
/// requested wafer point `p` using exact staggered trilinear [`StaggeredStencil8`] weights rather than
/// cell-center averaging followed by geometry-mesh projection.
#[derive(Clone, Debug)]
pub struct PointFieldDft {
    pub name: String,
    pub position: [f64; 3],
    pub freqs_hz: Vec<f64>,
    stencils: [StaggeredStencil8; 6],
    /// `n_freqs` complex `[Ex, Ey, Ez, Hx, Hy, Hz]` DFT sums.
    pub eh_dft: Vec<[C; 6]>,
}

impl PointFieldDft {
    pub fn new(name: String, grid: &YeeGrid, position: [f64; 3], freqs_hz: Vec<f64>) -> Self {
        let stencils = [
            StaggeredStencil8::build(grid, [true, false, false], position),
            StaggeredStencil8::build(grid, [false, true, false], position),
            StaggeredStencil8::build(grid, [false, false, true], position),
            StaggeredStencil8::build(grid, [false, true, true], position),
            StaggeredStencil8::build(grid, [true, false, true], position),
            StaggeredStencil8::build(grid, [true, true, false], position),
        ];
        let eh_dft = vec![[c(0.0, 0.0); 6]; freqs_hz.len()];
        Self { name, position, freqs_hz, stencils, eh_dft }
    }

    pub fn accumulate(&mut self, fields_re: &YeeFields, fields_im: Option<&YeeFields>, t_e: f64, t_h: f64, dt: f64) {
        if self.freqs_hz.is_empty() {
            return;
        }
        let ex_r = self.stencils[0].eval(fields_re.ex.as_slice());
        let ey_r = self.stencils[1].eval(fields_re.ey.as_slice());
        let ez_r = self.stencils[2].eval(fields_re.ez.as_slice());
        let hx_r = self.stencils[3].eval(fields_re.hx.as_slice());
        let hy_r = self.stencils[4].eval(fields_re.hy.as_slice());
        let hz_r = self.stencils[5].eval(fields_re.hz.as_slice());

        let vals = if let Some(fim) = fields_im {
            [
                c(ex_r, self.stencils[0].eval(fim.ex.as_slice())),
                c(ey_r, self.stencils[1].eval(fim.ey.as_slice())),
                c(ez_r, self.stencils[2].eval(fim.ez.as_slice())),
                c(hx_r, self.stencils[3].eval(fim.hx.as_slice())),
                c(hy_r, self.stencils[4].eval(fim.hy.as_slice())),
                c(hz_r, self.stencils[5].eval(fim.hz.as_slice())),
            ]
        } else {
            [c(ex_r, 0.0), c(ey_r, 0.0), c(ez_r, 0.0), c(hx_r, 0.0), c(hy_r, 0.0), c(hz_r, 0.0)]
        };

        for (fi, &f) in self.freqs_hz.iter().enumerate() {
            let w = 2.0 * PI * f;
            let (sne, cse) = (w * t_e).sin_cos();
            let (snh, csh) = (w * t_h).sin_cos();
            let we = c(cse, -sne) * dt;
            let wh = c(csh, -snh) * dt;
            let slot = &mut self.eh_dft[fi];
            slot[0] += vals[0] * we;
            slot[1] += vals[1] * we;
            slot[2] += vals[2] * we;
            slot[3] += vals[3] * wh;
            slot[4] += vals[4] * wh;
            slot[5] += vals[5] * wh;
        }
    }

    pub fn to_result(&self, src_spec: &[C], peak_fallback: f64) -> FieldMonitorResult {
        let s_peak = src_spec.iter().map(|z| z.norm()).fold(peak_fallback, f64::max);
        let floor = 1e-4 * s_peak;
        let nf = self.freqs_hz.len();
        let mut ex = Vec::with_capacity(nf);
        let mut ey = Vec::with_capacity(nf);
        let mut ez = Vec::with_capacity(nf);
        let mut hx = Vec::with_capacity(nf);
        let mut hy = Vec::with_capacity(nf);
        let mut hz = Vec::with_capacity(nf);
        for (fi, eh) in self.eh_dft.iter().enumerate() {
            let s_hat = src_spec.get(fi).copied().unwrap_or(c(1.0, 0.0));
            let denom = if s_hat.norm() >= floor && s_hat.norm() > 1e-30 {
                s_hat
            } else if s_peak > 1e-30 {
                c(s_peak, 0.0)
            } else {
                c(1.0, 0.0)
            };
            let norm = [0, 1, 2, 3, 4, 5].map(|k| eh[k] / denom);
            ex.push([norm[0].re, norm[0].im]);
            ey.push([norm[1].re, norm[1].im]);
            ez.push([norm[2].re, norm[2].im]);
            hx.push([norm[3].re, norm[3].im]);
            hy.push([norm[4].re, norm[4].im]);
            hz.push([norm[5].re, norm[5].im]);
        }
        FieldMonitorResult {
            name: self.name.clone(),
            position: self.position,
            freqs_hz: self.freqs_hz.clone(),
            ex,
            ey,
            ez,
            hx,
            hy,
            hz,
        }
    }
}

///Evaluates Rayleigh-Floquet orders from a completed `PlanarDftAccumulator`.
pub fn evaluate_diffraction_orders(
    grid: &YeeGrid,
    acc: &PlanarDftAccumulator,
    eps_bg: f64,
    mu_bg: f64,
    bloch_k: [f64; 3],
    max_order: i32,
    src_spectra: &[C],
    incident_flux_norm: Option<&[f64]>,
) -> DiffractionMonitorResult {
    let is_2d = matches!(grid.dim, FdtdDim::TwoD { .. });
    let (u_ax, v_ax) = (acc.u_ax, acc.v_ax);
    let vu = grid.axis_vertices(u_ax);
    let vv = grid.axis_vertices(v_ax);
    let lu = (vu[vu.len() - 1] - vu[0]).max(1e-30);
    let lv = if is_2d && v_ax == 1 { 1.0 } else { (vv[vv.len() - 1] - vv[0]).max(1e-30) };
    let area_cell = if is_2d && u_ax == 1 {
        lv
    } else if is_2d && v_ax == 1 {
        lu
    } else {
        lu * lv
    };

    let ku0 = if is_2d && u_ax == 1 { 0.0 } else { bloch_k[u_ax] };
    let kv0 = if is_2d && v_ax == 1 { 0.0 } else { bloch_k[v_ax] };
    let n_bg = (eps_bg * mu_bg).sqrt();
    let eta_bg = (MU0 * mu_bg / (EPS0 * eps_bg)).sqrt();

    let m_lim = if is_2d && u_ax == 1 { 0 } else { max_order.max(0) };
    let n_lim = if is_2d && v_ax == 1 { 0 } else { max_order.max(0) };
    let np = acc.patches.len();

    let mut orders_by_freq = Vec::with_capacity(acc.freqs_hz.len());
    let mut total_power = Vec::with_capacity(acc.freqs_hz.len());
    let mut total_efficiency = Vec::with_capacity(acc.freqs_hz.len());

    for (fi, &freq) in acc.freqs_hz.iter().enumerate() {
        let s_hat = src_spectra.get(fi).copied().unwrap_or(c(1.0, 0.0));
        let inv_s = if s_hat.norm() > 1e-30 { c(1.0, 0.0) / s_hat } else { c(0.0, 0.0) };
        let k_bg = 2.0 * PI * freq * n_bg / C0;
        let row_dft = &acc.dft_eh[fi * np..(fi + 1) * np];
        let p_inc = incident_flux_norm.and_then(|v| v.get(fi)).copied().unwrap_or(0.0);

        let mut rows = Vec::new();
        let mut p_sum = 0.0;

        for m in -m_lim..=m_lim {
            let ku = ku0 + 2.0 * PI * (m as f64) / lu;
            for n in -n_lim..=n_lim {
                let kv = kv0 + 2.0 * PI * (n as f64) / lv;
                let kt2 = ku * ku + kv * kv;
                if kt2 >= k_bg * k_bg {
                    // Evanescent Rayleigh order carries zero time-averaged real power
                    continue;
                }
                let kn = (k_bg * k_bg - kt2).sqrt();
                let cos_theta = (kn / k_bg).clamp(1e-12, 1.0);
                let dd_plane = acc
                    .patches
                    .first()
                    .map_or(0.0, |pt0| grid.axis_dd(acc.axis)[grid.nearest_vertex(acc.axis, pt0.pos_3d[acc.axis])]);
                let h_unstagger = 1.0 / (0.5 * kn * dd_plane).cos().max(0.5);
                // Fourier harmonic integral `(1 / A) int E_t(u, v) exp(+j (ku u + kv v)) dA`
                let mut eu_mn = c(0.0, 0.0);
                let mut ev_mn = c(0.0, 0.0);
                let mut hu_mn = c(0.0, 0.0);
                let mut hv_mn = c(0.0, 0.0);
                for (pt, eh) in acc.patches.iter().zip(row_dft) {
                    let ph_arg = ku * pt.u + kv * pt.v;
                    let (sn, cs) = ph_arg.sin_cos();
                    let w = c(cs, sn) * (pt.area_m2 / area_cell) * inv_s;
                    eu_mn += eh[0] * w;
                    ev_mn += eh[1] * w;
                    hu_mn += eh[2] * w * h_unstagger;
                    hv_mn += eh[3] * w * h_unstagger;
                }

                // Decompose into TE (`s`: perpendicular to k_t) and TM (`p`: parallel to k_t)
                let kt = kt2.sqrt();
                let (su, sv, pu, pv) =
                    if kt > 1e-12 { (-kv / kt, ku / kt, ku / kt, kv / kt) } else { (1.0, 0.0, 0.0, 1.0) };
                let e_s = eu_mn * su + ev_mn * sv;
                let e_p = eu_mn * pu + ev_mn * pv;
                // Exact Rayleigh-mode powers through `area_cell`:
                // For TE (`s`): |H_t| = |E_s| * cos_theta / eta_bg -> P_TE = 0.5 * area_cell * |E_s|^2 * cos_theta / eta_bg
                // For TM (`p`): |E_t| = |E_total_TM| * cos_theta, |H_s| = |E_total_TM| / eta_bg = |E_p| / (eta_bg * cos_theta)
                // -> P_TM = 0.5 * area_cell * |E_p|^2 / (eta_bg * cos_theta)!
                // Also verify forward sign using Poynting cross product so reflected vs transmitted waves are separated if bidirectional!
                let h_for_s = -(hu_mn * pu + hv_mn * pv) * acc.sign; // (s x n_sign) = (su, sv) x (0,0,sign) -> (-sv, su)? Use exact wave combination:
                let y_te = cos_theta / eta_bg;
                let y_tm = 1.0 / (eta_bg * cos_theta);
                // Directional wave extraction `a_s = 0.5 * (e_s + (n x H)_s / y_te)` where `(n_sign * e_axis) x H_t = sign * (-hv, hu)`:
                let n_cross_h_u = -acc.sign * hv_mn;
                let n_cross_h_v = acc.sign * hu_mn;
                // Wait: for +z wave `E = E_x x_hat`, `H = E_x / eta y_hat`, `z_hat x H = -H_y x_hat = -(E_x / eta) x_hat`!
                // So `H x n_out = + Y E_t` (`(H_t x (sign * e_axis)) = sign * (hv, -hu)`):
                let h_cross_n_u = acc.sign * hv_mn;
                let h_cross_n_v = -acc.sign * hu_mn;
                let hcn_s = h_cross_n_u * su + h_cross_n_v * sv;
                let hcn_p = h_cross_n_u * pu + h_cross_n_v * pv;
                let _ = (n_cross_h_u, n_cross_h_v, h_for_s);

                let a_te = (e_s + hcn_s / y_te) * 0.5;
                let a_tm = (e_p + hcn_p / y_tm) * 0.5;
                let p_te = 0.5 * area_cell * y_te * a_te.norm_sqr();
                let p_tm = 0.5 * area_cell * y_tm * a_tm.norm_sqr();
                let p_tot = p_te + p_tm;
                let eff = if p_inc > 1e-30 { p_tot / p_inc } else { 0.0 };
                p_sum += p_tot;
                rows.push(DiffractionOrderRow {
                    m,
                    n,
                    power_te: p_te,
                    power_tm: p_tm,
                    power_total: p_tot,
                    efficiency_total: eff,
                });
            }
        }

        let eff_tot = if p_inc > 1e-30 { p_sum / p_inc } else { 0.0 };
        orders_by_freq.push(rows);
        total_power.push(p_sum);
        total_efficiency.push(eff_tot);
    }

    DiffractionMonitorResult {
        name: String::new(),
        freqs_hz: acc.freqs_hz.clone(),
        orders_by_freq,
        total_power,
        total_efficiency,
    }
}

// ------------------------------------------------------------------ Time-Windowing & SVD Matrix-Pencil / Prony `ResonanceFinder`

/// Returns half-open sample slice `[start_idx, end_idx)` matching `start_s <= t <= end_s` on non-decreasing `times_s`.
pub(crate) fn time_slice_bounds(times_s: &[f64], start_s: Option<f64>, end_s: Option<f64>) -> (usize, usize) {
    if times_s.is_empty() {
        return (0, 0);
    }
    let start_idx = match start_s {
        Some(ts) => times_s.partition_point(|&t| t < ts),
        None => 0,
    };
    let end_idx = match end_s {
        Some(te) => times_s.partition_point(|&t| t <= te).max(start_idx),
        None => times_s.len(),
    };
    (start_idx, end_idx)
}

/// Applies optional taper window (`"none"`/`"rect"`, `"tukey"`, `"hann"`, `"hamming"`, `"blackman"`) in place.
pub(crate) fn apply_window_in_place(vals: &mut [f64], window: Option<&str>) {
    let n = vals.len();
    if n <= 2 {
        return;
    }
    match window.map(str::trim) {
        None | Some("" | "none" | "rect" | "rectangular") => {}
        Some("hann") => {
            let denom = (n - 1) as f64;
            for (k, v) in vals.iter_mut().enumerate() {
                *v *= 0.5 * (1.0 - (2.0 * PI * (k as f64) / denom).cos());
            }
        }
        Some("hamming") => {
            let denom = (n - 1) as f64;
            for (k, v) in vals.iter_mut().enumerate() {
                *v *= 0.54 - 0.46 * (2.0 * PI * (k as f64) / denom).cos();
            }
        }
        Some("blackman") => {
            let denom = (n - 1) as f64;
            for (k, v) in vals.iter_mut().enumerate() {
                let th = 2.0 * PI * (k as f64) / denom;
                *v *= 0.42 - 0.5 * th.cos() + 0.08 * (2.0 * th).cos();
            }
        }
        Some("tukey") => {
            // Cosine taper on outer 10% (`alpha = 0.2`), leaving inner 80% unattenuated to preserve Q.
            let taper = ((0.1 * (n as f64)).floor() as usize).max(1);
            for (k, v) in vals.iter_mut().enumerate() {
                if k < taper {
                    let w = 0.5 * (1.0 - (PI * (k as f64) / (taper as f64)).cos());
                    *v *= w;
                } else if k >= n - taper {
                    let rem = n - 1 - k;
                    let w = 0.5 * (1.0 - (PI * (rem as f64) / (taper as f64)).cos());
                    *v *= w;
                }
            }
        }
        _ => {}
    }
}

/// Extracts damped complex exponential modes `y(t_k) = sum_m Re(c_m exp((-alpha_m + j 2 pi f_m) k dt))`
/// from a real cavity ringdown time series using the SVD-filtered Matrix-Pencil method (Hua & Sarkar 1990).
pub fn find_resonances_prony(
    signal: &[f64],
    dt: f64,
    freq_range_hz: [f64; 2],
    max_modes: usize,
) -> Vec<PronyResonance> {
    let opts = ResonanceExtractionOpts { max_modes: max_modes.max(1), ..Default::default() };
    find_resonances_prony_with_opts(signal, dt, freq_range_hz, &opts)
}

/// Extracts damped modes from a single probe trace with full model-order, windowing, and stability filtering controls (`PCBC-6`).
pub fn find_resonances_prony_with_opts(
    signal: &[f64],
    dt: f64,
    freq_range_hz: [f64; 2],
    opts: &ResonanceExtractionOpts,
) -> Vec<PronyResonance> {
    find_resonances_prony_stacked(&[signal], dt, freq_range_hz, opts)
}

/// Joint vertically stacked Hankel Matrix-Pencil extraction across multiple synchronized probe traces (`PCBC-6`).
///
/// Stacking $Y_0 = [Y_0^{(1)}; \dots; Y_0^{(M)}]$ enforces a shared physical pole spectrum `(f_k, Q_k)`
/// across all probes while retaining modes even where individual probes lie near spatial field nodes.
pub fn find_resonances_prony_stacked(
    signals: &[&[f64]],
    dt: f64,
    freq_range_hz: [f64; 2],
    opts: &ResonanceExtractionOpts,
) -> Vec<PronyResonance> {
    let (f_min, f_max) = (freq_range_hz[0], freq_range_hz[1]);
    if signals.is_empty() || !(dt > 0.0 && dt.is_finite() && f_max > f_min && f_min > 0.0) {
        return Vec::new();
    }
    let min_len = signals.iter().map(|s| s.len()).min().unwrap_or(0);
    if min_len < 16 {
        return Vec::new();
    }

    let max_modes = opts.max_modes.max(1);
    let high_order = max_modes > 8 || opts.order.is_some();

    // Decimate oversampled FDTD traces while guaranteeing Nyquist margin (`2 pi f_max dt_eff <= 2.51`)
    let target_dt = 0.6 / (2.0 * PI * f_max);
    let nyq_dt = 1.0 / (2.5 * f_max);
    let stride_cap = if high_order {
        ((nyq_dt / dt).floor() as usize).clamp(1, (min_len / 64).max(1))
    } else {
        (min_len / 64).max(1)
    };
    let stride = ((target_dt / dt).floor() as usize).clamp(1, stride_cap);

    let mut traces: Vec<Vec<f64>> = Vec::with_capacity(signals.len());
    for &sig in signals {
        let mut y: Vec<f64> = sig[..min_len].iter().step_by(stride).copied().collect();
        apply_window_in_place(&mut y, opts.window.as_deref());
        traces.push(y);
    }
    let mut dt_eff = dt * (stride as f64);

    if !high_order {
        if traces[0].len() > 360 {
            let extra = traces[0].len().div_ceil(320);
            for y in &mut traces {
                *y = y.iter().step_by(extra).copied().collect();
            }
            dt_eff *= extra as f64;
        }
    } else {
        let band_scale_in = (0.5 / dt_eff / (f_max - f_min).max(1.0)).clamp(1.0, 3.0);
        let want_l =
            opts.order.unwrap_or_else(|| (((2 * max_modes) as f64) * band_scale_in).ceil() as usize + 32).max(4);
        let max_samples = (3 * want_l + 60).clamp(400, 2400);
        if traces[0].len() > max_samples {
            // Maximum decimation factor before hitting Nyquist at `f_max`
            let max_extra = ((nyq_dt / dt_eff).floor() as usize).max(1);
            let want_extra = traces[0].len().div_ceil(max_samples).max(1);
            let extra = want_extra.min(max_extra);
            if extra > 1 {
                for y in &mut traces {
                    *y = y.iter().step_by(extra).copied().collect();
                }
                dt_eff *= extra as f64;
            }
            if traces[0].len() > max_samples {
                for y in &mut traces {
                    y.truncate(max_samples);
                }
            }
        }
    }

    find_resonances_prony_stacked_decimated(&traces, dt_eff, f_min, f_max, opts)
}

fn find_resonances_prony_stacked_decimated(
    traces: &[Vec<f64>],
    dt: f64,
    f_min: f64,
    f_max: f64,
    opts: &ResonanceExtractionOpts,
) -> Vec<PronyResonance> {
    let mut active_norm: Vec<Vec<f64>> = Vec::new();
    let mut active_peaks: Vec<f64> = Vec::new();
    for tr in traces {
        if tr.len() < 12 {
            continue;
        }
        let peak = tr.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if peak > 1e-30 && peak.is_finite() {
            active_norm.push(tr.iter().map(|&v| v / peak).collect());
            active_peaks.push(peak);
        }
    }
    if active_norm.is_empty() {
        return Vec::new();
    }
    let n = active_norm.iter().map(|v| v.len()).min().unwrap_or(0);
    if n < 12 {
        return Vec::new();
    }
    for v in &mut active_norm {
        v.truncate(n);
    }

    let max_modes = opts.max_modes.max(1);
    let multi_probe = active_norm.len() > 1;
    let l1 = if let Some(ord) = opts.order {
        ord.clamp(4, n - 4)
    } else if max_modes <= 8 {
        (n / 3).clamp(4, 72).min(n - 4)
    } else {
        let band_scale = (0.5 / dt / (f_max - f_min).max(1.0)).clamp(1.0, 3.0);
        let want_l = (((2 * max_modes) as f64) * band_scale).ceil() as usize + 32;
        want_l.clamp(4, (n / 2).max(4)).min(n - 4)
    };

    let rank_cap = if let Some(ord) = opts.order {
        (2 * max_modes.max(4) + 16).max(ord).min(l1)
    } else if max_modes <= 8 {
        (2 * max_modes.max(4) + 8).min(l1)
    } else {
        (2 * max_modes + 24).min(l1)
    };

    let sv_tol = if max_modes > 16 || multi_probe { 1e-10 } else { 1e-7 };
    let amp_ratio = opts.min_amplitude_ratio.unwrap_or(if max_modes > 16 || multi_probe { 1e-4 } else { 0.02 });

    let mut primary = run_stacked_pencil_order(&active_norm, &active_peaks, n, dt, f_min, f_max, l1, rank_cap, sv_tol);

    if opts.stability_filter && l1 >= 10 && n > l1 + 6 {
        let l2 = (l1 * 5 / 6).clamp(4, l1 - 2);
        let aux =
            run_stacked_pencil_order(&active_norm, &active_peaks, n, dt, f_min, f_max, l2, rank_cap.min(l2), sv_tol);
        if !aux.is_empty() {
            primary.retain(|m1| {
                let omega1 = 2.0 * PI * m1.freq_hz;
                m1.q_factor >= 0.5
                    && aux.iter().any(|m2| {
                        let df = (m1.freq_hz - m2.freq_hz).abs() / m1.freq_hz.max(1.0);
                        let d_alpha = (m1.decay_rate_rad_s - m2.decay_rate_rad_s).abs();
                        let alpha_tol = 0.5 * (m1.decay_rate_rad_s + m2.decay_rate_rad_s) + 0.01 * omega1;
                        df <= 0.015 && d_alpha <= alpha_tol
                    })
            });
        }
    }

    let max_amp = primary.iter().map(|m| m.amplitude).fold(0.0_f64, f64::max);
    if max_amp > 0.0 {
        primary.retain(|m| m.amplitude >= amp_ratio * max_amp);
    }
    primary.sort_by(|a, b| b.amplitude.total_cmp(&a.amplitude));
    primary.truncate(max_modes);
    primary.sort_by(|a, b| a.freq_hz.total_cmp(&b.freq_hz));
    primary
}

#[allow(clippy::too_many_arguments)]
fn run_stacked_pencil_order(
    active_norm: &[Vec<f64>],
    active_peaks: &[f64],
    n: usize,
    dt: f64,
    f_min: f64,
    f_max: f64,
    l_pen: usize,
    rank_cap: usize,
    sv_tol: f64,
) -> Vec<PronyResonance> {
    let m_probes = active_norm.len();
    let n_rows_per = n - l_pen;
    let m_total = m_probes * n_rows_per;

    // Build vertically stacked Hankel blocks Y0 and Y1 (row-major m_total x l_pen)
    let mut y0 = vec![0.0; m_total * l_pen];
    let mut y1 = vec![0.0; m_total * l_pen];
    for (p_idx, y_norm) in active_norm.iter().enumerate() {
        let r_base = p_idx * n_rows_per;
        for r in 0..n_rows_per {
            let dst0 = &mut y0[(r_base + r) * l_pen..(r_base + r + 1) * l_pen];
            let dst1 = &mut y1[(r_base + r) * l_pen..(r_base + r + 1) * l_pen];
            dst0.copy_from_slice(&y_norm[r..r + l_pen]);
            dst1.copy_from_slice(&y_norm[r + 1..r + 1 + l_pen]);
        }
    }

    let (u_cols, s_diag, v_cols) = thin_qr_svd(&y0, m_total, l_pen);
    let s0 = s_diag.first().copied().unwrap_or(0.0);
    if s0 <= 1e-30 {
        return Vec::new();
    }

    let r_lim = rank_cap.min(s_diag.len());
    let mut m_rank = 0usize;
    for k in 0..r_lim {
        if s_diag[k] > sv_tol * s0 {
            m_rank += 1;
        } else {
            break;
        }
    }
    if m_rank == 0 {
        return Vec::new();
    }

    // Filtered shift matrix Z = Sigma_m^-1 * U_m^T * Y1 * V_m  (m_rank x m_rank)
    let mut w_mat = vec![0.0; m_total * m_rank];
    for r in 0..m_total {
        let y1_row = &y1[r * l_pen..(r + 1) * l_pen];
        let w_row = &mut w_mat[r * m_rank..(r + 1) * m_rank];
        for j in 0..m_rank {
            let vj = &v_cols[j];
            let mut sum = 0.0;
            for col in 0..l_pen {
                sum += y1_row[col] * vj[col];
            }
            w_row[j] = sum;
        }
    }
    let mut z_mat = vec![0.0; m_rank * m_rank];
    for i in 0..m_rank {
        let inv_si = 1.0 / s_diag[i];
        let ui = &u_cols[i];
        for r in 0..m_total {
            let uir = ui[r] * inv_si;
            let w_row = &w_mat[r * m_rank..(r + 1) * m_rank];
            let z_row = &mut z_mat[i * m_rank..(i + 1) * m_rank];
            for j in 0..m_rank {
                z_row[j] += uir * w_row[j];
            }
        }
    }

    let eigs = real_matrix_eigenvalues(&z_mat, m_rank);
    let mut poles: Vec<C> = Vec::new();
    for zc in eigs {
        let mag = zc.norm();
        if !(0.2..=1.02).contains(&mag) {
            continue;
        }
        let arg = zc.im.atan2(zc.re);
        if arg <= 0.0 {
            continue;
        }
        let freq = arg / (2.0 * PI * dt);
        if freq >= 0.85 * f_min && freq <= 1.15 * f_max {
            poles.push(zc);
        }
    }
    if poles.is_empty() {
        return Vec::new();
    }

    // Solve shared Vandermonde least squares simultaneously across all active probes (`m_probes` columns)
    let np = poles.len();
    let ncols = 2 * np;
    let mut a_ls = vec![0.0; n * ncols];
    for (p, &zp) in poles.iter().enumerate() {
        let mag = zp.norm();
        let zp_ls = if mag > 1.0005 { zp * (1.0005 / mag) } else { zp };
        let mut zk = c(1.0, 0.0);
        for k in 0..n {
            a_ls[k * ncols + 2 * p] = 2.0 * zk.re;
            a_ls[k * ncols + 2 * p + 1] = -2.0 * zk.im;
            zk *= zp_ls;
        }
    }

    let sols = householder_lstsq_multi(&a_ls, active_norm, n, ncols);
    let mut err2_tot = 0.0;
    let mut norm2_tot = 0.0;
    for (p_idx, y_norm) in active_norm.iter().enumerate() {
        let sol = &sols[p_idx];
        for k in 0..n {
            let mut rk = 0.0;
            let row = &a_ls[k * ncols..(k + 1) * ncols];
            for c_idx in 0..ncols {
                rk += row[c_idx] * sol[c_idx];
            }
            let diff = y_norm[k] - rk;
            err2_tot += diff * diff;
            norm2_tot += y_norm[k] * y_norm[k];
        }
    }
    let fit_rel_err = (err2_tot / norm2_tot.max(1e-30)).sqrt();

    let mut out = Vec::new();
    for (p, &zp) in poles.iter().enumerate() {
        let omega = zp.im.atan2(zp.re) / dt;
        let freq = omega / (2.0 * PI);
        if freq < f_min || freq > f_max {
            continue;
        }
        let alpha = (-zp.norm().ln() / dt).max(0.0);
        let q = if alpha > 1e-12 * omega { omega / (2.0 * alpha) } else { 1.0e12 };
        let mut amp_sq_sum = 0.0;
        let mut best_amp = -1.0_f64;
        let mut best_phase = 0.0;
        for (p_idx, &peak) in active_peaks.iter().enumerate() {
            let sol = &sols[p_idx];
            let cp = c(sol[2 * p], sol[2 * p + 1]);
            let a_p = 2.0 * cp.norm() * peak;
            amp_sq_sum += a_p * a_p;
            if a_p > best_amp {
                best_amp = a_p;
                best_phase = cp.im.atan2(cp.re);
            }
        }
        let amp_rms = (amp_sq_sum / (active_peaks.len() as f64)).sqrt();
        out.push(PronyResonance {
            freq_hz: freq,
            q_factor: q,
            decay_rate_rad_s: alpha,
            amplitude: amp_rms,
            phase_rad: best_phase,
            rel_error: fit_rel_err,
        });
    }
    out
}

/// Thin SVD via `femcore::linalg::driver::thin_svd_f64` (`faer`), returning `(u_cols, sigma, v_cols)`.
fn thin_qr_svd(a: &[f64], m: usize, n: usize) -> (Vec<Vec<f64>>, Vec<f64>, Vec<Vec<f64>>) {
    let k = m.min(n);
    if k == 0 {
        return (Vec::new(), Vec::new(), Vec::new());
    }
    let Ok((s_diag, u_row, vt_row)) = femcore::linalg::driver::thin_svd_f64(a, m, n) else {
        return (vec![vec![0.0; m]; k], vec![0.0; k], vec![vec![0.0; n]; k]);
    };
    let u_cols = (0..k).map(|c_idx| (0..m).map(|i| u_row[i * k + c_idx]).collect()).collect();
    let v_cols = (0..k).map(|c_idx| (0..n).map(|j| vt_row[c_idx * n + j]).collect()).collect();
    (u_cols, s_diag, v_cols)
}

/// Solves overdetermined real linear least squares simultaneously for multiple right-hand sides `b_cols`.
fn householder_lstsq_multi(a_in: &[f64], b_cols: &[Vec<f64>], m: usize, n: usize) -> Vec<Vec<f64>> {
    if b_cols.is_empty() {
        return Vec::new();
    }
    if n == 0 || m == 0 {
        return vec![Vec::new(); b_cols.len()];
    }
    if m < n {
        return b_cols.iter().map(|b| householder_lstsq(a_in, b, m, n)).collect();
    }

    let mut r_mat = a_in.to_vec();
    let mut qt_bs: Vec<Vec<f64>> = b_cols.iter().map(|b| b[..m].to_vec()).collect();

    for k in 0..n {
        let len = m - k;
        let mut v = vec![0.0; len];
        for i in 0..len {
            v[i] = r_mat[(k + i) * n + k];
        }
        let norm_x = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if norm_x <= 1e-300 {
            continue;
        }
        let alpha = if v[0] >= 0.0 { -norm_x } else { norm_x };
        v[0] -= alpha;
        let norm_v = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if norm_v <= 1e-300 {
            continue;
        }
        for vi in &mut v {
            *vi /= norm_v;
        }
        for col in k..n {
            let mut dot = 0.0;
            for i in 0..len {
                dot += v[i] * r_mat[(k + i) * n + col];
            }
            for i in 0..len {
                r_mat[(k + i) * n + col] -= 2.0 * v[i] * dot;
            }
        }
        for qt_b in &mut qt_bs {
            let mut dot_b = 0.0;
            for i in 0..len {
                dot_b += v[i] * qt_b[k + i];
            }
            for i in 0..len {
                qt_b[k + i] -= 2.0 * v[i] * dot_b;
            }
        }
    }

    let mut out = Vec::with_capacity(qt_bs.len());
    for qt_b in &qt_bs {
        let mut x = vec![0.0; n];
        for i in (0..n).rev() {
            let mut sum = qt_b[i];
            for j in (i + 1)..n {
                sum -= r_mat[i * n + j] * x[j];
            }
            let diag = r_mat[i * n + i];
            x[i] = if diag.abs() > 1e-14 { sum / diag } else { 0.0 };
        }
        out.push(x);
    }
    out
}

/// Computes all complex eigenvalues of a real `n x n` row-major matrix via `femcore::linalg::driver::dense_eig_f64`.
fn real_matrix_eigenvalues(a_in: &[f64], n: usize) -> Vec<C> {
    match femcore::linalg::driver::dense_eig_f64(a_in, n) {
        Ok(vals) => vals.into_iter().map(|z| c(z.re, z.im)).collect(),
        Err(_) => Vec::new(),
    }
}

/// Solves overdetermined real linear least squares `min_x ||A x - b||_2` (`m x n`, `m >= n`) via Householder QR with Tikhonov floor.
pub(crate) fn householder_lstsq(a_in: &[f64], b_in: &[f64], m: usize, n: usize) -> Vec<f64> {
    if n == 0 || m == 0 {
        return Vec::new();
    }
    if m < n {
        // Normal equations fallback with small ridge regularization when underdetermined
        let mut ata = vec![0.0; n * n];
        let mut atb = vec![0.0; n];
        for r in 0..m {
            for i in 0..n {
                atb[i] += a_in[r * n + i] * b_in[r];
                for j in 0..n {
                    ata[i * n + j] += a_in[r * n + i] * a_in[r * n + j];
                }
            }
        }
        for i in 0..n {
            ata[i * n + i] += 1e-12;
        }
        return householder_lstsq(&ata, &atb, n, n);
    }

    let mut r_mat = a_in.to_vec();
    let mut qt_b = b_in.to_vec();

    for k in 0..n {
        let len = m - k;
        let mut v = vec![0.0; len];
        for i in 0..len {
            v[i] = r_mat[(k + i) * n + k];
        }
        let norm_x = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if norm_x <= 1e-300 {
            continue;
        }
        let alpha = if v[0] >= 0.0 { -norm_x } else { norm_x };
        v[0] -= alpha;
        let norm_v = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if norm_v <= 1e-300 {
            continue;
        }
        for vi in &mut v {
            *vi /= norm_v;
        }
        for col in k..n {
            let mut dot = 0.0;
            for i in 0..len {
                dot += v[i] * r_mat[(k + i) * n + col];
            }
            for i in 0..len {
                r_mat[(k + i) * n + col] -= 2.0 * v[i] * dot;
            }
        }
        let mut dot_b = 0.0;
        for i in 0..len {
            dot_b += v[i] * qt_b[k + i];
        }
        for i in 0..len {
            qt_b[k + i] -= 2.0 * v[i] * dot_b;
        }
    }

    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut sum = qt_b[i];
        for j in (i + 1)..n {
            sum -= r_mat[i * n + j] * x[j];
        }
        let diag = r_mat[i * n + i];
        x[i] = if diag.abs() > 1e-14 { sum / diag } else { 0.0 };
    }
    x
}

/// Evaluates `FieldTimeMonitor` point probe component (`0..3` -> `Ex..Ez`, `3..6` -> `Hx..Hz`).
pub fn sample_probe_component(grid: &YeeGrid, fields: &YeeFields, component: usize, p: [f64; 3]) -> f64 {
    match component {
        0 => sample_staggered(grid, fields.ex.as_slice(), [true, false, false], p),
        1 => sample_staggered(grid, fields.ey.as_slice(), [false, true, false], p),
        2 => sample_staggered(grid, fields.ez.as_slice(), [false, false, true], p),
        3 => sample_staggered(grid, fields.hx.as_slice(), [false, true, true], p),
        4 => sample_staggered(grid, fields.hy.as_slice(), [true, false, true], p),
        _ => sample_staggered(grid, fields.hz.as_slice(), [true, true, false], p),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pcbc6_stacked_multiprobe_combines_nodal_modes_and_stability_filter_rejects_noise() {
        let dt = 2.0e-11; // f_nyq = 25 GHz
        let n = 420usize;
        let freqs = [1.0e9, 1.85e9, 2.70e9, 3.60e9];
        let qs = [250.0, 180.0, 400.0, 140.0];
        // Probe 1 has node on mode 2; Probe 2 has node on mode 0
        let amps1 = [1.0, 0.8, 0.0, 0.9];
        let amps2 = [0.0, 0.7, 1.1, 0.6];

        let mut p1 = vec![0.0; n];
        let mut p2 = vec![0.0; n];
        for k in 0..n {
            let t = (k as f64) * dt;
            for m in 0..freqs.len() {
                let w = 2.0 * PI * freqs[m];
                let alpha = w / (2.0 * qs[m]);
                let env = (-alpha * t).exp();
                p1[k] += amps1[m] * env * (w * t).cos();
                p2[k] += amps2[m] * env * (w * t + 0.3).cos();
            }
            // Inject tiny deterministic numerical perturbation
            let noise = 1e-4 * (((k * 37 + 13) % 101) as f64 / 50.0 - 1.0);
            p1[k] += noise;
            p2[k] -= noise;
        }

        // Single probe 1 alone misses mode 2 (`2.70 GHz`)
        let opts_single = ResonanceExtractionOpts {
            max_modes: 12,
            order: Some(64),
            window: Some("tukey".into()),
            stability_filter: true,
            min_amplitude_ratio: Some(1e-3),
        };
        let r1 = find_resonances_prony_with_opts(&p1, dt, [0.5e9, 4.5e9], &opts_single);
        assert!(!r1.iter().any(|m| (m.freq_hz - freqs[2]).abs() < 5e7));

        // Joint stacked fit recovers ALL 4 modes with accurate Q and rejects noise poles
        let r_stack = find_resonances_prony_stacked(&[&p1, &p2], dt, [0.5e9, 4.5e9], &opts_single);
        assert_eq!(r_stack.len(), freqs.len(), "expected all 4 modes from stacked fit, got {r_stack:?}");
        for (i, &f_exp) in freqs.iter().enumerate() {
            assert!(
                (r_stack[i].freq_hz - f_exp).abs() / f_exp < 2e-3,
                "mode {i} freq mismatch: got {} expected {f_exp}",
                r_stack[i].freq_hz
            );
            assert!(
                (r_stack[i].q_factor - qs[i]).abs() / qs[i] < 0.08,
                "mode {i} Q mismatch: got {} expected {}",
                r_stack[i].q_factor,
                qs[i]
            );
        }
    }

    #[test]
    fn pcbc6_high_order_extracts_over_130_poles_below_5ghz() {
        let dt = 8.0e-11; // 6.25 GHz Nyquist; omega_max * dt = 2 * pi * 5e9 * 8e-11 = 2.51 rad/sample
        let n = 1100usize; // 88.0 ns -> 11.4 MHz resolution; Slepian 2*B*T_col > 270
        let n_modes = 135usize;
        let mut p1 = vec![0.0; n];
        let mut p2 = vec![0.0; n];
        let f_start = 0.55e9;
        let f_step = (4.85e9 - f_start) / ((n_modes - 1) as f64); // ~ 31.8 MHz spacing

        for m in 0..n_modes {
            let f = f_start + (m as f64) * f_step;
            let w = 2.0 * PI * f;
            let alpha = w / 2000.0;
            let a1 = 0.6 + 0.4 * ((m as f64) * 1.37).sin().abs();
            let a2 = 0.6 + 0.4 * ((m as f64) * 2.19).cos().abs();
            for k in 0..n {
                let t = (k as f64) * dt;
                let env = (-alpha * t).exp();
                p1[k] += a1 * env * (w * t).cos();
                p2[k] += a2 * env * (w * t + 0.4).cos();
            }
        }

        let opts = ResonanceExtractionOpts {
            max_modes: 145,
            order: Some(440),
            window: None,
            stability_filter: false,
            min_amplitude_ratio: Some(1e-4),
        };
        let modes = find_resonances_prony_stacked(&[&p1, &p2], dt, [0.4e9, 5.0e9], &opts);
        assert!(modes.len() >= 130, "expected >= 130 extracted poles below 5 GHz, got {}", modes.len());
    }

    #[test]
    fn pcbc7_dft_trace_at_freqs_normalizes_by_source_spectrum() {
        let wf = FdtdWaveform::Ricker { f0_hz: 5.0e9, amplitude: 1.0 };
        let dt = 2.0e-12;
        let n_steps = 600usize;
        let f_test = [3.0e9, 5.0e9, 7.0e9];
        // Synthetic linear response with constant transfer factor 2.5 * exp(+j*0) -> E(t) = 2.5 * s(t)
        let times_s: Vec<f64> = (0..n_steps).map(|k| (k as f64) * dt).collect();
        let values: Vec<f64> = times_s.iter().map(|&t| 2.5 * wf.eval(t)).collect();
        let mdata = FdtdMonitorData {
            n_steps_run: n_steps,
            dt_s: dt,
            grid_shape: [4, 4, 4],
            time_monitors: vec![TimeMonitorResult {
                name: "probe".into(),
                position: [0.0; 3],
                component: 2,
                dt_sample_s: dt,
                times_s,
                values,
                resonances: Vec::new(),
            }],
            primary_waveform: Some(wf),
            ..Default::default()
        };
        let dft = mdata.dft_time_monitor("probe", &f_test, true, None, None, None).unwrap();
        for (fi, val) in dft.normalized.iter().enumerate() {
            let mag = val[0].hypot(val[1]);
            assert!((mag - 2.5).abs() < 1e-6, "freq[{fi}] transfer magnitude {mag} != 2.5");
        }
    }

    #[test]
    fn pcbc8_and_pcbc10_dipole_json_and_gaussian_dc_fraction() {
        let js = r#"{
            "kind": "point_dipole",
            "name": "dip",
            "position": [0.0, 0.0, 0.0],
            "component": 2,
            "current_a": 2.5,
            "length_m": 0.004,
            "waveform": { "kind": "ricker", "f0_hz": 5e9, "amplitude": 1.0 }
        }"#;
        let src: FdtdSourceSpec = serde_json::from_str(js).unwrap();
        assert!((src.dipole_moment_scale() - 0.01).abs() < 1e-12);
        let round = serde_json::to_string(&src).unwrap();
        assert!(round.contains("current_a") && round.contains("length_m"));

        let wf_bad = FdtdWaveform::GaussianPulse {
            f0_hz: 1.0e9,
            fwidth_hz: 0.5e9,
            amplitude: 1.0,
            phase_rad: 0.0,
            peak_offset_sigma: 5.0,
        };
        assert!(wf_bad.gaussian_dc_fraction().unwrap() > 1e-3);
        let wf_ok = FdtdWaveform::GaussianPulse {
            f0_hz: 5.0e9,
            fwidth_hz: 1.0e9,
            amplitude: 1.0,
            phase_rad: 0.0,
            peak_offset_sigma: 5.0,
        };
        assert!(wf_ok.gaussian_dc_fraction().unwrap() < 1e-3);
    }
}
