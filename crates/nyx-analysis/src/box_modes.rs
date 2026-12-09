// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Zero-mesh pre-flight analytical rectangular cavity / package mode solver (`id: "box_modes"`).
//!
//! Solves the exact pole-free $2 \times 2$ $M$-layer transmission-line dispersion relation for
//! TE$^z$ ($E_z \equiv 0$) and TM$^z$ ($H_z \equiv 0$) modes of an ideal PEC rectangular box
//! $[0, a_{\text{m}}] \times [0, b_{\text{m}}] \times [0, d_{\text{box}}]$ filled along $z$ with
//! planar isotropic layers (`exp(+i omega t)` convention), using monotonic Prüfer nodal-index
//! bracketing + Brent bisection (`< 1 ms` with zero meshing).
//!
//! Also evaluates:
//! - exact fundamental box resonance `cutoff_fundamental_hz` ($\min(\text{TE}_{101}/\text{TE}_{011}, \text{TM}_{110})$),
//! - perturbative conductor wall quality factor $Q_{\text{wall}} = \omega U / P_{\text{wall}}$ across all 6 faces
//!   when `wall_r_s_ohm > 0`,
//! - perturbative dielectric quality factor $Q_{\text{diel}} = U_e / \sum_\ell \tan\delta_\ell U_{e,\ell}$ when
//!   any layer has $\tan\delta_\ell > 0$,
//! - qubit / readout protection-band collisions (`band_hz`, `band_collisions`, `band_clear`, `warnings`).

use crate::epr::{C0, EPS0, MU0};
use crate::Analysis;
use nyx_physics::{Error, Mesh, SolveResult};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::cmp::Ordering;
use std::f64::consts::PI;
use std::time::Instant;

fn default_mu_r() -> f64 {
    1.0
}

fn default_f_max_hz() -> f64 {
    20.0e9
}

/// One planar homogeneous isotropic layer ordered bottom (`z = 0`) to top (`z = d_box`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BoxLayer {
    pub thickness_m: f64,
    pub eps_r: f64,
    #[serde(default = "default_mu_r")]
    pub mu_r: f64,
    #[serde(default)]
    pub tan_delta: f64,
}

impl BoxLayer {
    /// Creates a lossless non-magnetic dielectric layer (`mu_r = 1.0`, `tan_delta = 0.0`).
    pub fn new(thickness_m: f64, eps_r: f64) -> Self {
        Self { thickness_m, eps_r, mu_r: 1.0, tan_delta: 0.0 }
    }

    pub fn to_json(&self) -> Value {
        serde_json::to_value(self).expect("BoxLayer serialization")
    }
}

/// Input specification for [`box_modes`] / [`BoxModesAnalysis`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BoxModesParams {
    pub a_m: f64,
    pub b_m: f64,
    #[serde(default)]
    pub layers: Vec<BoxLayer>,
    #[serde(default)]
    pub f_min_hz: f64,
    #[serde(default = "default_f_max_hz")]
    pub f_max_hz: f64,
    #[serde(default)]
    pub band_hz: Option<[f64; 2]>,
    #[serde(default)]
    pub wall_r_s_ohm: Option<f64>,
    #[serde(default)]
    pub max_modes: Option<usize>,
}

impl BoxModesParams {
    /// Convenience constructor for a homogeneous rectangular cavity of size `[a_m, b_m, d_m]`.
    pub fn homogeneous(a_m: f64, b_m: f64, d_m: f64, eps_r: f64) -> Self {
        Self {
            a_m,
            b_m,
            layers: vec![BoxLayer::new(d_m, eps_r)],
            f_min_hz: 0.0,
            f_max_hz: default_f_max_hz(),
            band_hz: None,
            wall_r_s_ohm: None,
            max_modes: None,
        }
    }

    pub fn to_json(&self) -> Value {
        serde_json::to_value(self).expect("BoxModesParams serialization")
    }

    /// Parses [`BoxModesParams`] and optional `(m_max, n_max)` bounds from JSON parameters.
    pub fn from_json(params: &Value) -> Result<Self, Error> {
        Ok(parse_box_modes_json(params)?.0)
    }
}

/// One resonant TE or TM mode of the layered rectangular PEC cavity.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BoxMode {
    pub kind: String,
    pub m: usize,
    pub n: usize,
    pub p: usize,
    pub freq_hz: f64,
    pub q_wall: Option<f64>,
    pub q_diel: Option<f64>,
    pub q_total: Option<f64>,
    pub in_band: bool,
}

impl BoxMode {
    pub fn to_json(&self) -> Value {
        serde_json::to_value(self).expect("BoxMode serialization")
    }

    fn short_label(&self) -> String {
        format!("{}_{}{}{}", self.kind, self.m, self.n, self.p)
    }
}

/// Full pre-flight analytical box-mode screening report (`id: "box_modes"`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BoxModesReport {
    pub a_m: f64,
    pub b_m: f64,
    pub d_box_m: f64,
    pub f_min_hz: f64,
    pub f_max_hz: f64,
    pub cutoff_fundamental_hz: f64,
    pub modes: Vec<BoxMode>,
    pub band_collisions: Vec<BoxMode>,
    pub band_clear: bool,
    pub warnings: Vec<String>,
    pub elapsed_s: f64,
}

impl BoxModesReport {
    pub fn to_json(&self) -> Value {
        serde_json::to_value(self).expect("BoxModesReport serialization")
    }
}

#[derive(Clone, Copy, Debug)]
struct IndexBounds {
    m_max: Option<usize>,
    n_max: Option<usize>,
}

fn finite_pos(v: &Value, name: &str) -> Result<f64, Error> {
    let x = v
        .as_f64()
        .filter(|x| x.is_finite() && *x > 0.0)
        .ok_or_else(|| Error::invalid(format!("box_modes parameter '{name}' must be a finite positive number")))?;
    Ok(x)
}

fn finite_nonneg(v: &Value, name: &str) -> Result<f64, Error> {
    let x = v
        .as_f64()
        .filter(|x| x.is_finite() && *x >= 0.0)
        .ok_or_else(|| Error::invalid(format!("box_modes parameter '{name}' must be a finite number >= 0")))?;
    Ok(x)
}

fn parse_usize_opt(v: Option<&Value>, name: &str) -> Result<Option<usize>, Error> {
    let Some(val) = v.filter(|x| !x.is_null()) else {
        return Ok(None);
    };
    let n = val
        .as_u64()
        .ok_or_else(|| Error::invalid(format!("box_modes parameter '{name}' must be a non-negative integer")))?;
    Ok(Some(n as usize))
}

fn parse_box_modes_json(params: &Value) -> Result<(BoxModesParams, IndexBounds), Error> {
    if params.is_null() {
        return Err(Error::invalid(
            "box_modes requires 'params' with box dimensions (a_m, b_m, layers or box_size_m)",
        ));
    }
    let obj = params.as_object().ok_or_else(|| Error::invalid("box_modes 'params' must be a JSON object"))?;

    for k in obj.keys() {
        if !matches!(
            k.as_str(),
            "a_m"
                | "b_m"
                | "d_m"
                | "d_box_m"
                | "box_size_m"
                | "layers"
                | "eps_r"
                | "mu_r"
                | "tan_delta"
                | "f_min_hz"
                | "f_max_hz"
                | "band_hz"
                | "wall_r_s_ohm"
                | "r_s_ohm"
                | "max_modes"
                | "m_max"
                | "n_max"
        ) {
            return Err(Error::invalid(format!("unknown box_modes parameter '{k}'")));
        }
    }

    let box_size_opt = match obj.get("box_size_m").filter(|v| !v.is_null()) {
        Some(v) => {
            let arr = v
                .as_array()
                .filter(|a| a.len() == 3)
                .ok_or_else(|| Error::invalid("box_modes parameter 'box_size_m' must be [a_m, b_m, d_m]"))?;
            Some([
                finite_pos(&arr[0], "box_size_m[0]")?,
                finite_pos(&arr[1], "box_size_m[1]")?,
                finite_pos(&arr[2], "box_size_m[2]")?,
            ])
        }
        None => None,
    };

    let a_opt = obj.get("a_m").filter(|v| !v.is_null()).map(|v| finite_pos(v, "a_m")).transpose()?;
    let b_opt = obj.get("b_m").filter(|v| !v.is_null()).map(|v| finite_pos(v, "b_m")).transpose()?;
    let d_opt = obj
        .get("d_m")
        .or_else(|| obj.get("d_box_m"))
        .filter(|v| !v.is_null())
        .map(|v| finite_pos(v, "d_m"))
        .transpose()?;

    let a_m = match (a_opt, box_size_opt) {
        (Some(a), Some(sz)) => {
            if (a - sz[0]).abs() > 1.0e-12 * a.max(sz[0]) {
                return Err(Error::invalid(format!(
                    "conflicting 'a_m' ({a}) and 'box_size_m[0]' ({})",
                    sz[0]
                )));
            }
            a
        }
        (Some(a), None) => a,
        (None, Some(sz)) => sz[0],
        (None, None) => return Err(Error::invalid("box_modes requires 'a_m' or 'box_size_m'")),
    };
    let b_m = match (b_opt, box_size_opt) {
        (Some(b), Some(sz)) => {
            if (b - sz[1]).abs() > 1.0e-12 * b.max(sz[1]) {
                return Err(Error::invalid(format!(
                    "conflicting 'b_m' ({b}) and 'box_size_m[1]' ({})",
                    sz[1]
                )));
            }
            b
        }
        (Some(b), None) => b,
        (None, Some(sz)) => sz[1],
        (None, None) => return Err(Error::invalid("box_modes requires 'b_m' or 'box_size_m'")),
    };

    let d_expected = match (d_opt, box_size_opt) {
        (Some(d), Some(sz)) => {
            if (d - sz[2]).abs() > 1.0e-12 * d.max(sz[2]) {
                return Err(Error::invalid(format!(
                    "conflicting 'd_m' ({d}) and 'box_size_m[2]' ({})",
                    sz[2]
                )));
            }
            Some(d)
        }
        (Some(d), None) => Some(d),
        (None, Some(sz)) => Some(sz[2]),
        (None, None) => None,
    };

    let has_homog_mat = obj.get("eps_r").is_some_and(|v| !v.is_null())
        || obj.get("mu_r").is_some_and(|v| !v.is_null())
        || obj.get("tan_delta").is_some_and(|v| !v.is_null());

    let layers = if let Some(layers_val) = obj.get("layers").filter(|v| !v.is_null()) {
        if has_homog_mat {
            return Err(Error::invalid(
                "box_modes accepts either 'layers' or homogeneous 'eps_r'/'mu_r'/'tan_delta', not both",
            ));
        }
        let arr = layers_val
            .as_array()
            .ok_or_else(|| Error::invalid("box_modes parameter 'layers' must be a list of layer objects"))?;
        if arr.is_empty() {
            return Err(Error::invalid("box_modes parameter 'layers' must not be empty"));
        }
        let mut out = Vec::with_capacity(arr.len());
        for (idx, item) in arr.iter().enumerate() {
            let lobj = item
                .as_object()
                .ok_or_else(|| Error::invalid(format!("box_modes 'layers[{idx}]' must be an object")))?;
            for lk in lobj.keys() {
                if !matches!(lk.as_str(), "thickness_m" | "h_m" | "eps_r" | "mu_r" | "tan_delta") {
                    return Err(Error::invalid(format!("unknown box_modes layer parameter 'layers[{idx}].{lk}'")));
                }
            }
            let th_val = lobj
                .get("thickness_m")
                .or_else(|| lobj.get("h_m"))
                .filter(|v| !v.is_null())
                .ok_or_else(|| Error::invalid(format!("layers[{idx}] requires 'thickness_m'")))?;
            let thickness_m = finite_pos(th_val, &format!("layers[{idx}].thickness_m"))?;
            let eps_val = lobj
                .get("eps_r")
                .filter(|v| !v.is_null())
                .ok_or_else(|| Error::invalid(format!("layers[{idx}] requires 'eps_r'")))?;
            let eps_r = finite_pos(eps_val, &format!("layers[{idx}].eps_r"))?;
            let mu_r = match lobj.get("mu_r").filter(|v| !v.is_null()) {
                Some(v) => finite_pos(v, &format!("layers[{idx}].mu_r"))?,
                None => 1.0,
            };
            let tan_delta = match lobj.get("tan_delta").filter(|v| !v.is_null()) {
                Some(v) => finite_nonneg(v, &format!("layers[{idx}].tan_delta"))?,
                None => 0.0,
            };
            out.push(BoxLayer { thickness_m, eps_r, mu_r, tan_delta });
        }
        if let Some(d_exp) = d_expected {
            let d_sum: f64 = out.iter().map(|l| l.thickness_m).sum();
            if (d_sum - d_exp).abs() > 1.0e-9 * d_exp.max(1.0e-12) {
                return Err(Error::invalid(format!(
                    "sum of layer thicknesses ({d_sum} m) does not match box height ({d_exp} m)"
                )));
            }
        }
        out
    } else {
        let d_m = d_expected.ok_or_else(|| {
            Error::invalid("box_modes requires non-empty 'layers' or 'box_size_m' / 'd_m' height")
        })?;
        let eps_r = match obj.get("eps_r").filter(|v| !v.is_null()) {
            Some(v) => finite_pos(v, "eps_r")?,
            None => 1.0,
        };
        let mu_r = match obj.get("mu_r").filter(|v| !v.is_null()) {
            Some(v) => finite_pos(v, "mu_r")?,
            None => 1.0,
        };
        let tan_delta = match obj.get("tan_delta").filter(|v| !v.is_null()) {
            Some(v) => finite_nonneg(v, "tan_delta")?,
            None => 0.0,
        };
        vec![BoxLayer { thickness_m: d_m, eps_r, mu_r, tan_delta }]
    };

    let f_min_hz = match obj.get("f_min_hz").filter(|v| !v.is_null()) {
        Some(v) => finite_nonneg(v, "f_min_hz")?,
        None => 0.0,
    };
    let f_max_hz = match obj.get("f_max_hz").filter(|v| !v.is_null()) {
        Some(v) => finite_pos(v, "f_max_hz")?,
        None => default_f_max_hz(),
    };
    let band_hz = match obj.get("band_hz").filter(|v| !v.is_null()) {
        Some(v) => {
            let arr = v
                .as_array()
                .filter(|a| a.len() == 2)
                .ok_or_else(|| Error::invalid("box_modes parameter 'band_hz' must be [f_lo_hz, f_hi_hz]"))?;
            let lo = finite_nonneg(&arr[0], "band_hz[0]")?;
            let hi = finite_nonneg(&arr[1], "band_hz[1]")?;
            if hi < lo {
                return Err(Error::invalid(format!("box_modes 'band_hz' must satisfy f_lo <= f_hi, got [{lo}, {hi}]")));
            }
            Some([lo, hi])
        }
        None => None,
    };
    let wall_r_s_ohm = match obj.get("wall_r_s_ohm").or_else(|| obj.get("r_s_ohm")).filter(|v| !v.is_null()) {
        Some(v) => Some(finite_nonneg(v, "wall_r_s_ohm")?),
        None => None,
    };
    let max_modes = parse_usize_opt(obj.get("max_modes"), "max_modes")?;
    let m_max = parse_usize_opt(obj.get("m_max"), "m_max")?;
    let n_max = parse_usize_opt(obj.get("n_max"), "n_max")?;

    let parsed = BoxModesParams {
        a_m,
        b_m,
        layers,
        f_min_hz,
        f_max_hz,
        band_hz,
        wall_r_s_ohm,
        max_modes,
    };
    validate_params(&parsed)?;
    Ok((parsed, IndexBounds { m_max, n_max }))
}

fn validate_params(params: &BoxModesParams) -> Result<(), Error> {
    if !params.a_m.is_finite() || params.a_m <= 0.0 {
        return Err(Error::invalid("box_modes parameter 'a_m' must be finite and > 0"));
    }
    if !params.b_m.is_finite() || params.b_m <= 0.0 {
        return Err(Error::invalid("box_modes parameter 'b_m' must be finite and > 0"));
    }
    if params.layers.is_empty() {
        return Err(Error::invalid("box_modes requires at least one layer"));
    }
    for (i, l) in params.layers.iter().enumerate() {
        if !l.thickness_m.is_finite() || l.thickness_m <= 0.0 {
            return Err(Error::invalid(format!("layers[{i}].thickness_m must be finite and > 0")));
        }
        if !l.eps_r.is_finite() || l.eps_r <= 0.0 {
            return Err(Error::invalid(format!("layers[{i}].eps_r must be finite and > 0")));
        }
        if !l.mu_r.is_finite() || l.mu_r <= 0.0 {
            return Err(Error::invalid(format!("layers[{i}].mu_r must be finite and > 0")));
        }
        if !l.tan_delta.is_finite() || l.tan_delta < 0.0 {
            return Err(Error::invalid(format!("layers[{i}].tan_delta must be finite and >= 0")));
        }
    }
    if !params.f_min_hz.is_finite() || params.f_min_hz < 0.0 {
        return Err(Error::invalid("box_modes parameter 'f_min_hz' must be finite and >= 0"));
    }
    if !params.f_max_hz.is_finite() || params.f_max_hz <= params.f_min_hz {
        return Err(Error::invalid(format!(
            "box_modes 'f_max_hz' ({}) must be finite and > 'f_min_hz' ({})",
            params.f_max_hz, params.f_min_hz
        )));
    }
    if let Some([lo, hi]) = params.band_hz {
        if !lo.is_finite() || !hi.is_finite() || lo < 0.0 || hi < lo {
            return Err(Error::invalid("box_modes 'band_hz' must be finite with 0 <= lo <= hi"));
        }
    }
    if let Some(rs) = params.wall_r_s_ohm {
        if !rs.is_finite() || rs < 0.0 {
            return Err(Error::invalid("box_modes 'wall_r_s_ohm' must be finite and >= 0"));
        }
    }
    if params.max_modes == Some(0) {
        return Err(Error::invalid("box_modes parameter 'max_modes' must be >= 1"));
    }
    Ok(())
}

/// Smooth pole-free `(c, s_n)` layer propagator terms for `k_z2 = k0^2 * eps_r * mu_r - k_t^2`.
/// When `s_evan > 20`, returns values scaled by `exp(-s_evan)` so hyperbolic functions never overflow.
#[inline]
fn layer_trig_dispersion(k_z2: f64, h: f64) -> (f64, f64) {
    let x = k_z2 * h * h;
    if x.abs() < 1.0e-8 {
        let c = 1.0 - 0.5 * x + (x * x) / 24.0 - (x * x * x) / 720.0;
        let s_n = h * (1.0 - x / 6.0 + (x * x) / 120.0 - (x * x * x) / 5040.0);
        (c, s_n)
    } else if x > 0.0 {
        let s = x.sqrt();
        (s.cos(), h * (s.sin() / s))
    } else {
        let s = (-x).sqrt();
        if s > 20.0 {
            let e2 = (-2.0 * s).exp();
            (0.5 * (1.0 + e2), (0.5 * h * (1.0 - e2)) / s)
        } else {
            (s.cosh(), h * (s.sinh() / s))
        }
    }
}

/// Unscaled `(c, s_n)` and analytical integrals `int_0^h c(z)^2 dz`, `int_0^h s_n(z)^2 dz`,
/// and `int_0^h c(z)*s_n(z) dz` over a sub-slab of thickness `h` (requiring `(-k_z2).sqrt() * h <= 20`).
#[inline]
fn layer_trig_and_integrals(k_z2: f64, h: f64) -> (f64, f64, f64, f64, f64) {
    let x = k_z2 * h * h;
    let (c, s_n) = if x.abs() < 1.0e-8 {
        let c = 1.0 - 0.5 * x + (x * x) / 24.0 - (x * x * x) / 720.0;
        let s_n = h * (1.0 - x / 6.0 + (x * x) / 120.0 - (x * x * x) / 5040.0);
        (c, s_n)
    } else if x > 0.0 {
        let s = x.sqrt();
        (s.cos(), h * (s.sin() / s))
    } else {
        let s = (-x).sqrt();
        (s.cosh(), h * (s.sinh() / s))
    };

    let i_cs = 0.5 * s_n * s_n;
    let i_cc = 0.5 * (h + c * s_n);
    let i_ss = if x.abs() < 1.0e-4 {
        let h3 = h * h * h;
        h3 * ((1.0 / 3.0)
            - x / 15.0
            + (2.0 * x * x) / 315.0
            - (x * x * x) / 2835.0
            + (2.0 * x * x * x * x) / 155_925.0)
    } else {
        (h - c * s_n) / (2.0 * k_z2)
    };
    (c, s_n, i_cc, i_ss, i_cs)
}

#[inline]
fn wrap_pi(dtheta: f64) -> f64 {
    let two_pi = 2.0 * PI;
    let mut w = dtheta - two_pi * (dtheta / two_pi).round();
    if w <= -PI {
        w += two_pi;
    }
    w
}

/// Evaluates normalized TE end-wall voltage `V(d_box)` and monotonic Prüfer nodal index `nu_TE = theta_TE / pi`.
/// Roots `V(d_box) = 0` occur strictly at `nu_TE = p` for `p = 1, 2, 3, ...`.
fn eval_te_with_nu(layers: &[BoxLayer], kt2: f64, f_hz: f64) -> (f64, f64) {
    let k0 = 2.0 * PI * f_hz / C0;
    let k02 = k0 * k0;
    let mut v = 0.0_f64;
    let mut i_cur = 1.0_f64;
    let mut theta = 0.0_f64;

    for layer in layers {
        let h = layer.thickness_m;
        let k_z2 = k02 * layer.eps_r * layer.mu_r - kt2;
        let (c, s_n) = layer_trig_dispersion(k_z2, h);
        let v_next = c * v + layer.mu_r * s_n * i_cur;
        let i_next = -(k_z2 / layer.mu_r) * s_n * v + c * i_cur;

        let x = k_z2 * h * h;
        if x > 0.25 {
            let kz = k_z2.sqrt();
            let scale_i = layer.mu_r / kz;
            let alpha_in = v.atan2(i_cur);
            let tilde_in = v.atan2(scale_i * i_cur);
            let alpha_out = v_next.atan2(i_next);
            let tilde_out = v_next.atan2(scale_i * i_next);
            let tilde_theta = theta + wrap_pi(tilde_in - alpha_in) + x.sqrt();
            theta = tilde_theta + wrap_pi(alpha_out - tilde_out);
        } else {
            let alpha_in = v.atan2(i_cur);
            let alpha_out = v_next.atan2(i_next);
            theta += wrap_pi(alpha_out - alpha_in);
        }

        let norm = v_next.hypot(i_next);
        if norm > 0.0 {
            v = v_next / norm;
            i_cur = i_next / norm;
        } else {
            v = v_next;
            i_cur = i_next;
        }
    }
    (v, theta / PI)
}

/// Evaluates normalized TM end-wall transverse electric potential `u(d_box)` and monotonic Prüfer
/// nodal index `nu_TM = theta_TM / pi`. Roots `u(d_box) = 0` occur strictly at `nu_TM = p` for `p = 0, 1, 2, ...`.
fn eval_tm_with_nu(layers: &[BoxLayer], kt2: f64, f_hz: f64) -> (f64, f64) {
    let k0 = 2.0 * PI * f_hz / C0;
    let k02 = k0 * k0;
    let mut u = 0.0_f64;
    let mut w = 1.0_f64;
    let mut theta = 0.0_f64;

    for layer in layers {
        let h = layer.thickness_m;
        let k_z2 = k02 * layer.eps_r * layer.mu_r - kt2;
        let (c, s_n) = layer_trig_dispersion(k_z2, h);
        let u_next = c * u - (k_z2 / layer.eps_r) * s_n * w;
        let w_next = layer.eps_r * s_n * u + c * w;

        let x = k_z2 * h * h;
        if x > 0.25 {
            let kz = k_z2.sqrt();
            let scale_w = kz / layer.eps_r;
            let alpha_in = (-u).atan2(w);
            let tilde_in = (-u).atan2(scale_w * w);
            let alpha_out = (-u_next).atan2(w_next);
            let tilde_out = (-u_next).atan2(scale_w * w_next);
            let tilde_theta = theta + wrap_pi(tilde_in - alpha_in) + x.sqrt();
            theta = tilde_theta + wrap_pi(alpha_out - tilde_out);
        } else {
            let alpha_in = (-u).atan2(w);
            let alpha_out = (-u_next).atan2(w_next);
            theta += wrap_pi(alpha_out - alpha_in);
        }

        let norm = u_next.hypot(w_next);
        if norm > 0.0 {
            u = u_next / norm;
            w = w_next / norm;
        } else {
            u = u_next;
            w = w_next;
        }
    }
    (u, theta / PI)
}

fn brent_root<F>(mut a: f64, mut b: f64, mut fa: f64, mut fb: f64, eval: &F) -> f64
where
    F: Fn(f64) -> f64,
{
    if fa == 0.0 {
        return a;
    }
    if fb == 0.0 {
        return b;
    }
    let mut c = a;
    let mut fc = fa;
    let mut d = b - a;
    let mut e = d;
    for _ in 0..100 {
        if (fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0) {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if fc.abs() < fa.abs() {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        let tol = 2.0 * f64::EPSILON * b.abs() + 1.0e-14 * b.abs().max(1.0);
        let xm = 0.5 * (c - b);
        if xm.abs() <= tol || fb == 0.0 {
            return b;
        }
        if e.abs() >= tol && fa.abs() > fb.abs() {
            let s = fb / fa;
            let (mut p, mut q) = if a == c {
                (2.0 * xm * s, 1.0 - s)
            } else {
                let q_r = fa / fc;
                let r_r = fb / fc;
                let p_num = s * (2.0 * xm * q_r * (q_r - r_r) - (b - a) * (r_r - 1.0));
                let q_den = (q_r - 1.0) * (r_r - 1.0) * (s - 1.0);
                (p_num, q_den)
            };
            if p > 0.0 {
                q = -q;
            }
            p = p.abs();
            let min1 = 3.0 * xm * q - (tol * q).abs();
            let min2 = (e * q).abs();
            if q.abs() > 0.0 && 2.0 * p < min1.min(min2) {
                e = d;
                d = p / q;
            } else {
                d = xm;
                e = d;
            }
        } else {
            d = xm;
            e = d;
        }
        a = b;
        fa = fb;
        if d.abs() > tol {
            b += d;
        } else {
            b += if xm >= 0.0 { tol } else { -tol };
        }
        fb = eval(b);
    }
    b
}

#[derive(Clone, Copy, Debug)]
struct NuSample {
    f: f64,
    val: f64,
    nu: f64,
}

impl NuSample {
    #[inline]
    fn at<F: Fn(f64) -> (f64, f64)>(f: f64, eval: &F) -> Self {
        let (val, nu) = eval(f);
        Self { f, val, nu }
    }
}

/// Isolates and refines the unique root `nu(f) = p` inside `[a.f, b.f]`.
fn refine_single_p<F>(mut a: NuSample, mut b: NuSample, p: usize, eval: &F) -> f64
where
    F: Fn(f64) -> (f64, f64),
{
    let pf = p as f64;
    if a.val == 0.0 && (a.nu - pf).abs() < 1.0e-6 {
        return a.f;
    }
    if b.val == 0.0 && (b.nu - pf).abs() < 1.0e-6 {
        return b.f;
    }
    // Guarantee clean opposite signs isolated solely to integer crossing `p`.
    for _ in 0..64 {
        if a.val * b.val < 0.0 && a.nu < pf && pf < b.nu && (b.nu - a.nu) < 0.9 {
            break;
        }
        let f_mid = 0.5 * (a.f + b.f);
        if f_mid == a.f || f_mid == b.f {
            return f_mid;
        }
        let mid = NuSample::at(f_mid, eval);
        if mid.val == 0.0 && (mid.nu - pf).abs() < 1.0e-6 {
            return f_mid;
        }
        if mid.nu < pf {
            a = mid;
        } else {
            b = mid;
        }
    }
    if a.val * b.val <= 0.0 {
        brent_root(a.f, b.f, a.val, b.val, &|f| eval(f).0)
    } else {
        0.5 * (a.f + b.f)
    }
}

fn solve_nu_range<F>(
    a: NuSample,
    b: NuSample,
    p_lo: usize,
    p_hi: usize,
    eval: &F,
    out: &mut Vec<(usize, f64)>,
) where
    F: Fn(f64) -> (f64, f64),
{
    if p_lo > p_hi || b.f <= a.f {
        return;
    }
    if p_lo == p_hi {
        let f_root = refine_single_p(a, b, p_lo, eval);
        out.push((p_lo, f_root));
        return;
    }

    // Secant-guided split toward the midpoint between p_lo and p_hi.
    let target_nu = ((p_lo + p_hi) / 2) as f64 + 0.5;
    let frac = if (b.nu - a.nu).abs() > 1.0e-12 {
        ((target_nu - a.nu) / (b.nu - a.nu)).clamp(0.1, 0.9)
    } else {
        0.5
    };
    let f_mid = a.f + frac * (b.f - a.f);
    if f_mid <= a.f || f_mid >= b.f {
        return;
    }
    let mid = NuSample::at(f_mid, eval);

    let p_near = mid.nu.round() as isize;
    if (mid.nu - p_near as f64).abs() < 1.0e-11 && p_near >= p_lo as isize && p_near <= p_hi as isize {
        let p_hit = p_near as usize;
        if p_hit > p_lo {
            solve_nu_range(a, mid, p_lo, p_hit - 1, eval, out);
        }
        let f_root = refine_single_p(a, b, p_hit, eval);
        out.push((p_hit, f_root));
        if p_hit < p_hi {
            solve_nu_range(mid, b, p_hit + 1, p_hi, eval, out);
        }
        return;
    }

    let left_hi = (mid.nu.floor() as isize).min(p_hi as isize);
    if left_hi >= p_lo as isize {
        solve_nu_range(a, mid, p_lo, left_hi as usize, eval, out);
    }
    let right_lo = (left_hi + 1).max(p_lo as isize) as usize;
    if right_lo <= p_hi {
        solve_nu_range(mid, b, right_lo, p_hi, eval, out);
    }
}

fn find_roots_in_band<F>(
    f_min_hz: f64,
    f_max_hz: f64,
    f_cut_hz: f64,
    p_min_allowed: usize,
    eval: &F,
) -> Vec<(usize, f64)>
where
    F: Fn(f64) -> (f64, f64),
{
    let f_lo = if f_min_hz <= f_cut_hz {
        (f_cut_hz * (1.0 - 1.0e-6)).max(0.0)
    } else {
        (f_min_hz * (1.0 - 1.0e-10)).max(0.0)
    };
    let f_hi = f_max_hz * (1.0 + 1.0e-10);
    if f_hi <= f_lo {
        return Vec::new();
    }

    let lo = NuSample::at(f_lo, eval);
    let hi = NuSample::at(f_hi, eval);
    let p_start = ((lo.nu - 1.0e-11).ceil() as isize).max(p_min_allowed as isize) as usize;
    let p_end = (hi.nu + 1.0e-11).floor() as isize;
    if p_end < p_start as isize {
        return Vec::new();
    }

    let mut raw = Vec::new();
    solve_nu_range(lo, hi, p_start, p_end as usize, eval, &mut raw);

    let tol_min = f_min_hz * (1.0 - 1.0e-11);
    let tol_max = f_max_hz * (1.0 + 1.0e-11);
    let mut kept = Vec::with_capacity(raw.len());
    for (p, f_root) in raw {
        if f_root >= tol_min && f_root <= tol_max {
            kept.push((p, f_root.clamp(f_min_hz, f_max_hz)));
        }
    }
    kept
}

fn find_single_mode_above_cutoff<F>(f_cut_hz: f64, d_box_m: f64, n_min: f64, p_target: usize, eval: &F) -> f64
where
    F: Fn(f64) -> (f64, f64),
{
    let f_lo = (f_cut_hz * (1.0 - 1.0e-6)).max(0.0);
    let lo = NuSample::at(f_lo, eval);
    let mut f_hi = (f_cut_hz * 1.1).max(1.0) + C0 / (2.0 * d_box_m * n_min);
    let mut hi = NuSample::at(f_hi, eval);
    for _ in 0..64 {
        if hi.nu > (p_target as f64) + 0.05 {
            break;
        }
        f_hi *= 2.0;
        hi = NuSample::at(f_hi, eval);
    }
    refine_single_p(lo, hi, p_target, eval)
}

/// Computes perturbative `(q_wall, q_diel, q_total)` by analytically integrating the exact modal
/// profiles `(V, I)` (TE) or `(w, u)` (TM) across each layer with overflow-safe sub-slab log scaling.
fn compute_mode_quality_factors(
    params: &BoxModesParams,
    is_te: bool,
    m: usize,
    n: usize,
    f_hz: f64,
    need_wall: bool,
    need_diel: bool,
) -> (Option<f64>, Option<f64>, Option<f64>) {
    if !need_wall && !need_diel {
        return (None, None, None);
    }

    let omega = 2.0 * PI * f_hz;
    let k0 = omega / C0;
    let k02 = k0 * k0;
    let kx = (m as f64) * PI / params.a_m;
    let ky = (n as f64) * PI / params.b_m;
    let kt2 = kx * kx + ky * ky;

    struct SubSlabInt {
        layer_idx: usize,
        log_scale: f64,
        int_y0_sq: f64,
        int_y1_sq: f64,
    }

    let mut slabs: Vec<SubSlabInt> = Vec::with_capacity(params.layers.len());
    // Unified system:
    // TE: y0 = V, y1 = I, alpha = mu_r,  beta = k_z2 / mu_r,  start (0, 1)
    // TM: y0 = w, y1 = u, alpha = eps_r, beta = k_z2 / eps_r, start (1, 0)
    let (mut y0, mut y1) = if is_te { (0.0_f64, 1.0_f64) } else { (1.0_f64, 0.0_f64) };
    let y0_start = y0;
    let y1_start = y1;
    let log_start = 0.0_f64;
    let mut cur_log = 0.0_f64;
    let mut max_log = 0.0_f64;

    for (layer_idx, layer) in params.layers.iter().enumerate() {
        let h_tot = layer.thickness_m;
        let k_z2 = k02 * layer.eps_r * layer.mu_r - kt2;
        let alpha = if is_te { layer.mu_r } else { layer.eps_r };
        let beta = k_z2 / alpha;

        let n_sub = if k_z2 < 0.0 {
            let s_evan = (-k_z2).sqrt() * h_tot;
            if s_evan > 10.0 { (s_evan / 10.0).ceil() as usize } else { 1 }
        } else {
            1
        };
        let h = h_tot / (n_sub as f64);

        for _ in 0..n_sub {
            let (c, s_n, i_cc, i_ss, i_cs) = layer_trig_and_integrals(k_z2, h);
            let int_y0_sq = y0 * y0 * i_cc + 2.0 * alpha * y0 * y1 * i_cs + alpha * alpha * y1 * y1 * i_ss;
            let int_y1_sq = beta * beta * y0 * y0 * i_ss - 2.0 * beta * y0 * y1 * i_cs + y1 * y1 * i_cc;

            max_log = max_log.max(cur_log);
            slabs.push(SubSlabInt { layer_idx, log_scale: cur_log, int_y0_sq, int_y1_sq });

            let y0_next = c * y0 + alpha * s_n * y1;
            let y1_next = -beta * s_n * y0 + c * y1;
            let norm = y0_next.hypot(y1_next);
            if norm > 0.0 {
                y0 = y0_next / norm;
                y1 = y1_next / norm;
                cur_log += norm.ln();
                max_log = max_log.max(cur_log);
            } else {
                y0 = y0_next;
                y1 = y1_next;
            }
        }
    }
    let y0_end = y0;
    let y1_end = y1;
    let log_end = cur_log;

    let mut u_e_tot = 0.0_f64;
    let mut u_m_tot = 0.0_f64;
    let mut p_diel_over_omega = 0.0_f64;
    let mut ht2_sides = 0.0_f64;

    if is_te {
        let eps_m = if m == 0 { 1.0 } else { 2.0 };
        let eps_n = if n == 0 { 1.0 } else { 2.0 };
        let c_te = (params.a_m * params.b_m) / (eps_m * eps_n);
        let inv_w2_mu02 = 1.0 / (omega * omega * MU0 * MU0);

        for slab in &slabs {
            let layer = &params.layers[slab.layer_idx];
            let weight = (2.0 * (slab.log_scale - max_log)).exp();
            let int_v2 = slab.int_y0_sq * weight;
            let int_i2 = slab.int_y1_sq * weight;

            let u_e_ell = 0.25 * EPS0 * c_te * kt2 * layer.eps_r * int_v2;
            let u_m_ell = 0.25
                * c_te
                * inv_w2_mu02
                * MU0
                * (layer.mu_r * kt2 * int_i2 + (kt2 * kt2 / layer.mu_r) * int_v2);
            u_e_tot += u_e_ell;
            u_m_tot += u_m_ell;
            if layer.tan_delta > 0.0 {
                p_diel_over_omega += 2.0 * layer.tan_delta * u_e_ell;
            }
            if need_wall {
                let hz_factor = (kt2 * kt2 / (layer.mu_r * layer.mu_r)) * int_v2;
                let ht2_x = ((2.0 * params.b_m) / eps_n) * inv_w2_mu02 * (ky * ky * int_i2 + hz_factor);
                let ht2_y = ((2.0 * params.a_m) / eps_m) * inv_w2_mu02 * (kx * kx * int_i2 + hz_factor);
                ht2_sides += ht2_x + ht2_y;
            }
        }

        let u_tot = u_e_tot + u_m_tot;
        let q_wall = if need_wall {
            let r_s = params.wall_r_s_ohm.unwrap_or(0.0);
            let w_start = (2.0 * (log_start - max_log)).exp();
            let w_end = (2.0 * (log_end - max_log)).exp();
            let ht2_z = c_te * kt2 * inv_w2_mu02 * (y1_start * y1_start * w_start + y1_end * y1_end * w_end);
            let p_wall = 0.5 * r_s * (ht2_z + ht2_sides);
            if p_wall > 0.0 { Some((omega * u_tot) / p_wall) } else { None }
        } else {
            None
        };
        let q_diel = if need_diel && p_diel_over_omega > 0.0 { Some(u_tot / p_diel_over_omega) } else { None };
        let q_total = combine_q(q_wall, q_diel);
        (q_wall, q_diel, q_total)
    } else {
        let c_tm = 0.25 * params.a_m * params.b_m;
        let w2_eps02 = omega * omega * EPS0 * EPS0;

        for slab in &slabs {
            let layer = &params.layers[slab.layer_idx];
            let weight = (2.0 * (slab.log_scale - max_log)).exp();
            let int_w2 = slab.int_y0_sq * weight;
            let int_u2 = slab.int_y1_sq * weight;

            let u_e_ell =
                0.25 * EPS0 * c_tm * (layer.eps_r * kt2 * int_u2 + ((kt2 * kt2) / layer.eps_r) * int_w2);
            let u_m_ell = 0.25 * EPS0 * c_tm * k02 * kt2 * layer.mu_r * int_w2;
            u_e_tot += u_e_ell;
            u_m_tot += u_m_ell;
            if layer.tan_delta > 0.0 {
                p_diel_over_omega += 2.0 * layer.tan_delta * u_e_ell;
            }
            if need_wall {
                ht2_sides += w2_eps02 * (params.b_m * kx * kx + params.a_m * ky * ky) * int_w2;
            }
        }

        let u_tot = u_e_tot + u_m_tot;
        let q_wall = if need_wall {
            let r_s = params.wall_r_s_ohm.unwrap_or(0.0);
            let w_start = (2.0 * (log_start - max_log)).exp();
            let w_end = (2.0 * (log_end - max_log)).exp();
            let ht2_z = w2_eps02 * c_tm * kt2 * (y0_start * y0_start * w_start + y0_end * y0_end * w_end);
            let p_wall = 0.5 * r_s * (ht2_z + ht2_sides);
            if p_wall > 0.0 { Some((omega * u_tot) / p_wall) } else { None }
        } else {
            None
        };
        let q_diel = if need_diel && p_diel_over_omega > 0.0 { Some(u_tot / p_diel_over_omega) } else { None };
        let q_total = combine_q(q_wall, q_diel);
        (q_wall, q_diel, q_total)
    }
}

#[inline]
fn combine_q(q_wall: Option<f64>, q_diel: Option<f64>) -> Option<f64> {
    match (q_wall, q_diel) {
        (Some(qw), Some(qd)) => Some(1.0 / (1.0 / qw + 1.0 / qd)),
        (Some(qw), None) => Some(qw),
        (None, Some(qd)) => Some(qd),
        (None, None) => None,
    }
}

fn compare_modes(a: &BoxMode, b: &BoxMode) -> Ordering {
    a.freq_hz
        .total_cmp(&b.freq_hz)
        .then_with(|| a.kind.cmp(&b.kind))
        .then_with(|| a.m.cmp(&b.m))
        .then_with(|| a.n.cmp(&b.n))
        .then_with(|| a.p.cmp(&b.p))
}

fn run_box_modes_impl(params: &BoxModesParams, bounds: IndexBounds) -> Result<BoxModesReport, Error> {
    let t0 = Instant::now();
    validate_params(params)?;

    let d_box_m: f64 = params.layers.iter().map(|l| l.thickness_m).sum();
    let n_max_global = params.layers.iter().map(|l| (l.eps_r * l.mu_r).sqrt()).fold(0.0_f64, f64::max);
    let n_min_global =
        params.layers.iter().map(|l| (l.eps_r * l.mu_r).sqrt()).fold(f64::INFINITY, f64::min).max(1.0e-12);

    // Exact fundamental mode of the 3D layered box: min(TE_101 or TE_011, TM_110).
    let (m_te_fund, n_te_fund) = if params.a_m >= params.b_m { (1usize, 0usize) } else { (0usize, 1usize) };
    let kt2_te_fund = (PI / params.a_m.max(params.b_m)).powi(2);
    let f_cut_te_fund = (C0 * kt2_te_fund.sqrt()) / (2.0 * PI * n_max_global);
    let f_te_fund = find_single_mode_above_cutoff(f_cut_te_fund, d_box_m, n_min_global, 1, &|f| {
        eval_te_with_nu(&params.layers, kt2_te_fund, f)
    });

    let kt2_tm_fund = (PI / params.a_m).powi(2) + (PI / params.b_m).powi(2);
    let f_cut_tm_fund = (C0 * kt2_tm_fund.sqrt()) / (2.0 * PI * n_max_global);
    let f_tm_fund = find_single_mode_above_cutoff(f_cut_tm_fund, d_box_m, n_min_global, 0, &|f| {
        eval_tm_with_nu(&params.layers, kt2_tm_fund, f)
    });
    let cutoff_fundamental_hz = f_te_fund.min(f_tm_fund);

    let k_max = (2.0 * PI * params.f_max_hz * (1.0 + 1.0e-11) * n_max_global) / C0;
    let k_max2 = k_max * k_max;
    let mut m_lim = ((k_max * params.a_m) / PI).floor() as usize;
    let mut n_lim = ((k_max * params.b_m) / PI).floor() as usize;
    if let Some(m_cap) = bounds.m_max {
        m_lim = m_lim.min(m_cap);
    }
    if let Some(n_cap) = bounds.n_max {
        n_lim = n_lim.min(n_cap);
    }

    let est_pairs = (m_lim as u128).saturating_add(1) * (n_lim as u128).saturating_add(1);
    if est_pairs > 2_000_000 && params.max_modes.is_none() {
        return Err(Error::invalid(
            "box_modes (m, n) search space exceeds 2,000,000 lateral pairs; pass 'max_modes' or reduce 'f_max_hz'",
        ));
    }

    // If max_modes is set on a huge f_max_hz, bound lateral search conservatively via Weyl's law + safety margin
    // or iteratively expand k_max if needed; for normal dimensions (< 250k pairs), build sorted ellipse directly.
    let (m_search_lim, n_search_lim) = if est_pairs > 250_000 {
        let cap = params.max_modes.unwrap_or(64) as f64;
        let area_scale = (2.0 * cap + 64.0).sqrt();
        let ratio = (params.a_m / params.b_m).sqrt();
        let m_est = ((area_scale * ratio).ceil() as usize + 8).min(m_lim);
        let n_est = ((area_scale / ratio).ceil() as usize + 8).min(n_lim);
        (m_est, n_est)
    } else {
        (m_lim, n_lim)
    };

    let mut mn_pairs: Vec<(f64, usize, usize)> = Vec::new();
    for m in 0..=m_search_lim {
        let kx = (m as f64) * PI / params.a_m;
        let kx2 = kx * kx;
        if kx2 > k_max2 {
            break;
        }
        for n in 0..=n_search_lim {
            if m == 0 && n == 0 {
                continue;
            }
            let ky = (n as f64) * PI / params.b_m;
            let kt2 = kx2 + ky * ky;
            if kt2 > k_max2 {
                break;
            }
            mn_pairs.push((kt2, m, n));
        }
    }
    mn_pairs.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)).then_with(|| a.2.cmp(&b.2)));

    let need_wall = params.wall_r_s_ohm.is_some_and(|r| r > 0.0);
    let need_diel = params.layers.iter().any(|l| l.tan_delta > 0.0);

    let mut raw_modes: Vec<BoxMode> = Vec::new();
    let mut effective_f_max = params.f_max_hz;
    let mut kth_freqs: Vec<f64> = Vec::new();

    for &(kt2, m, n) in &mn_pairs {
        let f_cut = (C0 * kt2.sqrt()) / (2.0 * PI * n_max_global);
        if f_cut > effective_f_max * (1.0 + 1.0e-11) {
            break;
        }

        let te_roots = find_roots_in_band(params.f_min_hz, effective_f_max, f_cut, 1, &|f| {
            eval_te_with_nu(&params.layers, kt2, f)
        });
        for (p, freq_hz) in te_roots {
            let (q_wall, q_diel, q_total) =
                compute_mode_quality_factors(params, true, m, n, freq_hz, need_wall, need_diel);
            let in_band = params.band_hz.is_some_and(|[lo, hi]| freq_hz >= lo && freq_hz <= hi);
            raw_modes.push(BoxMode {
                kind: "TE".to_string(),
                m,
                n,
                p,
                freq_hz,
                q_wall,
                q_diel,
                q_total,
                in_band,
            });
            if params.max_modes.is_some() {
                kth_freqs.push(freq_hz);
            }
        }

        if m >= 1 && n >= 1 {
            let tm_roots = find_roots_in_band(params.f_min_hz, effective_f_max, f_cut, 0, &|f| {
                eval_tm_with_nu(&params.layers, kt2, f)
            });
            for (p, freq_hz) in tm_roots {
                let (q_wall, q_diel, q_total) =
                    compute_mode_quality_factors(params, false, m, n, freq_hz, need_wall, need_diel);
                let in_band = params.band_hz.is_some_and(|[lo, hi]| freq_hz >= lo && freq_hz <= hi);
                raw_modes.push(BoxMode {
                    kind: "TM".to_string(),
                    m,
                    n,
                    p,
                    freq_hz,
                    q_wall,
                    q_diel,
                    q_total,
                    in_band,
                });
                if params.max_modes.is_some() {
                    kth_freqs.push(freq_hz);
                }
            }
        }

        if let Some(cap) = params.max_modes {
            if kth_freqs.len() >= cap {
                kth_freqs.sort_by(f64::total_cmp);
                let f_cap = kth_freqs[cap - 1];
                effective_f_max = effective_f_max.min(f_cap * (1.0 + 1.0e-11));
            }
        }
    }

    raw_modes.sort_by(compare_modes);
    let mut truncated_at_hz: Option<f64> = None;
    if let Some(cap) = params.max_modes {
        if raw_modes.len() > cap {
            raw_modes.truncate(cap);
            truncated_at_hz = raw_modes.last().map(|m| m.freq_hz);
        }
    }

    let band_collisions: Vec<BoxMode> = raw_modes.iter().filter(|m| m.in_band).cloned().collect();
    let band_clear = band_collisions.is_empty();

    let mut warnings = Vec::new();
    if let Some([lo, hi]) = params.band_hz {
        if !band_collisions.is_empty() {
            let summary: Vec<String> = band_collisions
                .iter()
                .take(6)
                .map(|mode| format!("{} ({:.4} GHz)", mode.short_label(), mode.freq_hz * 1.0e-9))
                .collect();
            let suffix = if band_collisions.len() > 6 {
                format!(" (+{} more)", band_collisions.len() - 6)
            } else {
                String::new()
            };
            warnings.push(format!(
                "{} box mode(s) collide with protection band [{:.4}, {:.4}] GHz: {}{suffix}",
                band_collisions.len(),
                lo * 1.0e-9,
                hi * 1.0e-9,
                summary.join(", "),
            ));
        }
        if hi > params.f_max_hz {
            warnings.push(format!(
                "protection band upper bound {:.4} GHz exceeds f_max_hz {:.4} GHz; higher modes were not scanned",
                hi * 1.0e-9,
                params.f_max_hz * 1.0e-9
            ));
        }
        if let Some(f_trunc) = truncated_at_hz {
            if f_trunc < hi {
                warnings.push(format!(
                    "max_modes={} truncated scan at {:.4} GHz below protection band upper bound {:.4} GHz",
                    params.max_modes.unwrap_or(0),
                    f_trunc * 1.0e-9,
                    hi * 1.0e-9
                ));
            }
        }
    }

    let _ = (m_te_fund, n_te_fund);
    Ok(BoxModesReport {
        a_m: params.a_m,
        b_m: params.b_m,
        d_box_m,
        f_min_hz: params.f_min_hz,
        f_max_hz: params.f_max_hz,
        cutoff_fundamental_hz,
        modes: raw_modes,
        band_collisions,
        band_clear,
        warnings,
        elapsed_s: t0.elapsed().as_secs_f64(),
    })
}

/// Evaluates analytical layered-box TE/TM modes from typed [`BoxModesParams`].
pub fn box_modes(params: &BoxModesParams) -> Result<BoxModesReport, Error> {
    run_box_modes_impl(params, IndexBounds { m_max: None, n_max: None })
}

/// Evaluates analytical layered-box TE/TM modes from JSON `params`.
pub fn box_modes_with_params(params: &Value) -> Result<BoxModesReport, Error> {
    let (parsed, bounds) = parse_box_modes_json(params)?;
    run_box_modes_impl(&parsed, bounds)
}

/// `box_modes` is a zero-mesh pre-flight analysis driven by `params` rather than a `SolveResult`.
pub fn box_modes_applies(_result: &SolveResult) -> bool {
    false
}

/// Zero-mesh pre-flight analytical rectangular box-mode screening (`Analysis` id: `"box_modes"`).
pub struct BoxModesAnalysis;

impl Analysis for BoxModesAnalysis {
    fn id(&self) -> &'static str {
        "box_modes"
    }

    fn name(&self) -> &'static str {
        "Analytical multi-layer rectangular box modes and band collisions"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        box_modes_applies(result)
    }

    fn run(&self, _mesh: &Mesh, _result: &SolveResult) -> Result<Value, Error> {
        Err(Error::invalid(
            "box_modes requires 'params' with box dimensions (a_m, b_m, layers or box_size_m)",
        ))
    }

    fn run_with_params(&self, _mesh: &Mesh, _result: &SolveResult, params: &Value) -> Result<Value, Error> {
        Ok(box_modes_with_params(params)?.to_json())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn closed_form_rect_freq(dims: [f64; 3], eps_r: f64, mu_r: f64, mnp: [usize; 3]) -> f64 {
        let kx = (mnp[0] as f64) / dims[0];
        let ky = (mnp[1] as f64) / dims[1];
        let kz = (mnp[2] as f64) / dims[2];
        (C0 / (2.0 * (eps_r * mu_r).sqrt())) * (kx * kx + ky * ky + kz * kz).sqrt()
    }

    fn closed_form_te101_q_wall(a: f64, b: f64, d: f64, eps_r: f64, mu_r: f64, r_s: f64) -> f64 {
        let eta = (MU0 * mu_r / (EPS0 * eps_r)).sqrt();
        let k = PI * ((1.0 / (a * a)) + (1.0 / (d * d))).sqrt();
        let kad = k * a * d;
        (eta * kad * kad * kad * b)
            / (2.0 * PI * PI * r_s * (2.0 * a * a * a * b + 2.0 * b * d * d * d + a * a * a * d + a * d * d * d))
    }

    fn closed_form_tm110_q_wall(a: f64, b: f64, d: f64, eps_r: f64, mu_r: f64, r_s: f64) -> f64 {
        let eta = (MU0 * mu_r / (EPS0 * eps_r)).sqrt();
        let a2b2 = a * a + b * b;
        (eta * PI * d * a2b2.powf(1.5))
            / (2.0 * r_s * (a * b * a2b2 + 2.0 * d * (a * a * a + b * b * b)))
    }

    #[test]
    fn homogeneous_pec_box_matches_closed_form_frequencies_and_q_wall() {
        let a = 20.0e-3;
        let b = 12.0e-3;
        let d = 6.0e-3;
        let r_s = 1.0e-3;

        for eps_r in [1.0, 11.45] {
            let params = BoxModesParams {
                a_m: a,
                b_m: b,
                layers: vec![BoxLayer::new(d, eps_r)],
                f_min_hz: 0.0,
                f_max_hz: 40.0e9,
                band_hz: None,
                wall_r_s_ohm: Some(r_s),
                max_modes: None,
            };
            let rep = box_modes(&params).unwrap();
            assert!((rep.d_box_m - d).abs() < 1e-15);
            assert!(rep.elapsed_s < 0.05, "elapsed_s = {}", rep.elapsed_s);

            let find_mode = |kind: &str, m: usize, n: usize, p: usize| -> &BoxMode {
                rep.modes
                    .iter()
                    .find(|x| x.kind == kind && x.m == m && x.n == n && x.p == p)
                    .unwrap_or_else(|| panic!("missing {kind}_{m}{n}{p} for eps_r={eps_r}"))
            };

            let expected_modes = [
                ("TE", 1, 0, 1),
                ("TE", 0, 1, 1),
                ("TM", 1, 1, 0),
                ("TE", 1, 1, 1),
                ("TM", 1, 1, 1),
            ];
            for &(kind, m, n, p) in &expected_modes {
                let mode = find_mode(kind, m, n, p);
                let f_exact = closed_form_rect_freq([a, b, d], eps_r, 1.0, [m, n, p]);
                let rel_err = (mode.freq_hz - f_exact).abs() / f_exact;
                assert!(
                    rel_err < 1.0e-10,
                    "{kind}_{m}{n}{p} (eps_r={eps_r}): got {}, exact {f_exact}, rel_err {rel_err:.3e}",
                    mode.freq_hz
                );
            }

            let tm110 = find_mode("TM", 1, 1, 0);
            assert!(
                (rep.cutoff_fundamental_hz - tm110.freq_hz).abs() / tm110.freq_hz < 1.0e-12,
                "fundamental box mode for 20x12x6 mm box must be TM110"
            );

            let te101 = find_mode("TE", 1, 0, 1);
            let q_te101_exact = closed_form_te101_q_wall(a, b, d, eps_r, 1.0, r_s);
            let q_te_err = (te101.q_wall.unwrap() - q_te101_exact).abs() / q_te101_exact;
            assert!(
                q_te_err < 1.0e-6,
                "TE101 Q_wall (eps_r={eps_r}): got {:?}, exact {q_te101_exact}, rel_err {q_te_err:.3e}",
                te101.q_wall
            );

            let q_tm110_exact = closed_form_tm110_q_wall(a, b, d, eps_r, 1.0, r_s);
            let q_tm_err = (tm110.q_wall.unwrap() - q_tm110_exact).abs() / q_tm110_exact;
            assert!(
                q_tm_err < 1.0e-6,
                "TM110 Q_wall (eps_r={eps_r}): got {:?}, exact {q_tm110_exact}, rel_err {q_tm_err:.3e}",
                tm110.q_wall
            );
        }
    }

    #[test]
    fn cubic_box_te101_and_tm110_share_frequency_and_q_wall() {
        let side = 15.0e-3;
        let rep = box_modes_with_params(&json!({
            "box_size_m": [side, side, side],
            "f_max_hz": 20.0e9,
            "wall_r_s_ohm": 2.0e-3,
            "tan_delta": 1.0e-4,
        }))
        .unwrap();
        let te101 = rep.modes.iter().find(|m| m.kind == "TE" && m.m == 1 && m.n == 0 && m.p == 1).unwrap();
        let tm110 = rep.modes.iter().find(|m| m.kind == "TM" && m.m == 1 && m.n == 1 && m.p == 0).unwrap();
        assert!((te101.freq_hz - tm110.freq_hz).abs() / te101.freq_hz < 1.0e-12);
        assert!((te101.q_wall.unwrap() - tm110.q_wall.unwrap()).abs() / te101.q_wall.unwrap() < 1.0e-12);
        assert!((te101.q_diel.unwrap() - 1.0e4).abs() / 1.0e4 < 1.0e-12);
        assert!((tm110.q_diel.unwrap() - 1.0e4).abs() / 1.0e4 < 1.0e-12);
    }

    #[test]
    fn two_layer_si_vacuum_satisfies_exact_transcendental_equations() {
        let a = 14.0e-3;
        let b = 10.0e-3;
        let h1 = 0.5e-3;
        let h2 = 3.0e-3;
        let eps1 = 11.45;
        let eps2 = 1.0;

        let params = BoxModesParams {
            a_m: a,
            b_m: b,
            layers: vec![BoxLayer::new(h1, eps1), BoxLayer::new(h2, eps2)],
            f_min_hz: 0.0,
            f_max_hz: 45.0e9,
            band_hz: None,
            wall_r_s_ohm: Some(1.0e-3),
            max_modes: None,
        };
        let rep = box_modes(&params).unwrap();
        assert!(!rep.modes.is_empty());

        // Check every TE and TM mode in the 2-layer stack satisfies the exact transcendental equation:
        // TE: (k_z1 / mu1) * cot(k_z1 h1) + (k_z2 / mu2) * cot(k_z2 h2) = 0
        // TM: (eps1 / k_z1) * cot(k_z1 h1) + (eps2 / k_z2) * cot(k_z2 h2) = 0
        // (evaluating cot(i gamma h) = -i coth(gamma h) properly in the evanescent branch).
        let mut saw_tm_p0 = false;
        let mut saw_te_p1 = false;
        let mut saw_tm_p1 = false;
        for mode in &rep.modes {
            let k0 = 2.0 * PI * mode.freq_hz / C0;
            let kt2 = ((mode.m as f64) * PI / a).powi(2) + ((mode.n as f64) * PI / b).powi(2);
            let kz1_sq = k0 * k0 * eps1 - kt2;
            let kz2_sq = k0 * k0 * eps2 - kt2;

            // Compute k_z * cot(k_z h) = sqrt(k_z2) * cos / sin  (or gamma * cosh / sinh when k_z2 < 0)
            // and (1 / k_z) * cot(k_z h) = cos / (sqrt(k_z2) * sin)  (or -cosh / (gamma * sinh) when k_z2 < 0)
            // in cleared-denominator form for full precision across cutoffs.
            let cot_k_mul = |kz2: f64, h: f64| -> (f64, f64) {
                // Returns (k_z * cos(k_z h), sin(k_z h)) or evanescent equivalent (gamma * cosh(gamma h), sinh(gamma h))
                let (c, s_n) = layer_trig_dispersion(kz2, h);
                (c, s_n) // note: cot(kz h) * kz = c / s_n, and cot(kz h) / kz = c / (kz2 * s_n)!
            };

            let (c1, sn1) = cot_k_mul(kz1_sq, h1);
            let (c2, sn2) = cot_k_mul(kz2_sq, h2);
            if mode.kind == "TE" {
                saw_te_p1 |= mode.p == 1;
                // (c1 / sn1) + (c2 / sn2) = 0  <=>  c1 * sn2 + c2 * sn1 = 0
                let residual = (c1 * sn2 + c2 * sn1).abs() / (sn1.abs() * c2.abs() + sn2.abs() * c1.abs()).max(1e-30);
                assert!(
                    residual < 1.0e-9,
                    "2-layer TE_{}{}{}: residual {residual:.3e}",
                    mode.m,
                    mode.n,
                    mode.p
                );
            } else {
                saw_tm_p0 |= mode.p == 0;
                saw_tm_p1 |= mode.p == 1;
                // (eps1 * c1 / (kz1_sq * sn1)) + (eps2 * c2 / (kz2_sq * sn2)) = 0
                // <=> eps1 * c1 * kz2_sq * sn2 + eps2 * c2 * kz1_sq * sn1 = 0
                let t1 = eps1 * c1 * kz2_sq * sn2;
                let t2 = eps2 * c2 * kz1_sq * sn1;
                let scale = t1.abs() + t2.abs();
                let residual = (t1 + t2).abs() / scale.max(1e-30);
                assert!(
                    residual < 1.0e-9,
                    "2-layer TM_{}{}{} (f={:.4} GHz): residual {residual:.3e}",
                    mode.m,
                    mode.n,
                    mode.p,
                    mode.freq_hz * 1e-9
                );
            }
            assert!(mode.q_wall.is_some_and(|q| q.is_finite() && q > 0.0));
        }
        assert!(saw_te_p1 && saw_tm_p0 && saw_tm_p1, "expected TE_p1, TM_p0, TM_p1 in 2-layer scan");
    }

    #[test]
    fn three_layer_stack_and_band_collision_warnings() {
        // 3-layer stack: Al2O3 (eps_r=9.8, 430 um, tan_delta=1e-4) + Si (eps_r=11.45, 500 um, tan_delta=2e-5) + vacuum (4 mm)
        let rep = box_modes_with_params(&json!({
            "a_m": 26.0e-3,
            "b_m": 22.0e-3,
            "layers": [
                { "thickness_m": 430.0e-6, "eps_r": 9.8, "tan_delta": 1.0e-4 },
                { "thickness_m": 500.0e-6, "eps_r": 11.45, "tan_delta": 2.0e-5 },
                { "thickness_m": 4.0e-3, "eps_r": 1.0 }
            ],
            "f_min_hz": 0.0,
            "f_max_hz": 18.0e9,
            "band_hz": [5.0e9, 10.0e9],
            "wall_r_s_ohm": 1.5e-3
        }))
        .unwrap();

        assert!(!rep.modes.is_empty());
        assert!(!rep.band_clear, "expected mode collisions in 5-10 GHz band for 26x22 mm dielectric-loaded box");
        assert!(!rep.band_collisions.is_empty());
        assert!(!rep.warnings.is_empty());
        assert!(rep.warnings[0].contains("collide with protection band"));

        for mode in &rep.modes {
            let qw = mode.q_wall.unwrap();
            let qd = mode.q_diel.unwrap();
            let qt = mode.q_total.unwrap();
            assert!(qw > 0.0 && qd > 0.0 && qt > 0.0);
            assert!(((1.0 / qw + 1.0 / qd) - 1.0 / qt).abs() * qt < 1.0e-12);
            assert_eq!(mode.in_band, mode.freq_hz >= 5.0e9 && mode.freq_hz <= 10.0e9);
        }

        // Now shrink box to push all modes well above 10 GHz -> band_clear = true, no warnings
        let rep_clear = box_modes_with_params(&json!({
            "a_m": 6.0e-3,
            "b_m": 5.0e-3,
            "layers": [
                { "thickness_m": 430.0e-6, "eps_r": 9.8, "tan_delta": 1.0e-4 },
                { "thickness_m": 500.0e-6, "eps_r": 11.45, "tan_delta": 2.0e-5 },
                { "thickness_m": 3.0e-3, "eps_r": 1.0 }
            ],
            "f_min_hz": 0.0,
            "f_max_hz": 18.0e9,
            "band_hz": [5.0e9, 10.0e9],
        }))
        .unwrap();
        assert!(rep_clear.band_clear, "small box should clear 5-10 GHz band: {:?}", rep_clear.band_collisions);
        assert!(rep_clear.band_collisions.is_empty());
        assert!(rep_clear.warnings.is_empty());
        assert!(rep_clear.cutoff_fundamental_hz > 10.0e9);
    }

    #[test]
    fn f_min_preserves_harmonic_index_and_extreme_evanescent_is_finite() {
        let a = 20.0e-3;
        let b = 12.0e-3;
        let d = 6.0e-3;
        let mut full_p = BoxModesParams::homogeneous(a, b, d, 1.0);
        full_p.f_max_hz = 30.0e9;
        let full = box_modes(&full_p).unwrap();
        let windowed = box_modes(&BoxModesParams {
            a_m: a,
            b_m: b,
            layers: vec![BoxLayer::new(d, 1.0)],
            f_min_hz: 15.0e9,
            f_max_hz: 30.0e9,
            band_hz: None,
            wall_r_s_ohm: Some(1.0e-3),
            max_modes: None,
        })
        .unwrap();
        let expected_filtered: Vec<&BoxMode> =
            full.modes.iter().filter(|m| m.freq_hz >= 15.0e9 && m.freq_hz <= 30.0e9).collect();
        assert_eq!(windowed.modes.len(), expected_filtered.len());
        for (got, exp) in windowed.modes.iter().zip(expected_filtered.iter()) {
            assert_eq!((&got.kind, got.m, got.n, got.p), (&exp.kind, exp.m, exp.n, exp.p));
            assert!((got.freq_hz - exp.freq_hz).abs() < 1.0);
        }

        // Thick evanescent cladding (s >> 20): must stay finite without overflow.
        let thick = box_modes_with_params(&json!({
            "a_m": 15.0e-3,
            "b_m": 10.0e-3,
            "layers": [
                { "thickness_m": 2.0e-3, "eps_r": 11.45, "tan_delta": 1.0e-5 },
                { "thickness_m": 0.4, "eps_r": 1.0 }
            ],
            "f_max_hz": 12.0e9,
            "wall_r_s_ohm": 1.0e-3
        }))
        .unwrap();
        assert!(!thick.modes.is_empty());
        for mode in &thick.modes {
            assert!(mode.freq_hz.is_finite());
            assert!(mode.q_wall.is_some_and(|q| q.is_finite() && q > 0.0));
            assert!(mode.q_diel.is_some_and(|q| q.is_finite() && q > 0.0));
            assert!(mode.q_total.is_some_and(|q| q.is_finite() && q > 0.0));
        }
    }

    #[test]
    fn two_layer_q_wall_and_q_diel_match_direct_profile_quadrature() {
        let a = 16.0e-3;
        let b = 12.0e-3;
        let layers = vec![
            BoxLayer { thickness_m: 1.5e-3, eps_r: 9.8, mu_r: 1.0, tan_delta: 2.0e-4 },
            BoxLayer { thickness_m: 4.5e-3, eps_r: 2.2, mu_r: 1.0, tan_delta: 0.0 },
        ];
        let r_s = 1.5e-3;
        let params = BoxModesParams {
            a_m: a,
            b_m: b,
            layers: layers.clone(),
            f_min_hz: 0.0,
            f_max_hz: 25.0e9,
            band_hz: None,
            wall_r_s_ohm: Some(r_s),
            max_modes: None,
        };
        let rep = box_modes(&params).unwrap();
        let te = rep.modes.iter().find(|m| m.kind == "TE" && m.m >= 1 && m.n >= 1).unwrap();
        let tm = rep.modes.iter().find(|m| m.kind == "TM" && m.m >= 1 && m.n >= 1).unwrap();

        for mode in [te, tm] {
            let is_te = mode.kind == "TE";
            let omega = 2.0 * PI * mode.freq_hz;
            let k0 = omega / C0;
            let kx = (mode.m as f64) * PI / a;
            let ky = (mode.n as f64) * PI / b;
            let kt2 = kx * kx + ky * ky;

            let n_steps = 4000usize;
            let (mut y0, mut y1) = if is_te { (0.0_f64, 1.0_f64) } else { (1.0_f64, 0.0_f64) };
            let mut u_e = 0.0_f64;
            let mut u_m = 0.0_f64;
            let mut p_diel_w = 0.0_f64;
            let mut ht2_sides = 0.0_f64;

            let c_xy = 0.25 * a * b;
            let (y0_start, y1_start) = (y0, y1);
            for layer in &layers {
                let dz = layer.thickness_m / (n_steps as f64);
                let kz2 = k0 * k0 * layer.eps_r * layer.mu_r - kt2;
                let alpha = if is_te { layer.mu_r } else { layer.eps_r };
                let beta = kz2 / alpha;
                let (c, sn) = layer_trig_dispersion(kz2, dz);
                for _ in 0..n_steps {
                    let y0_n = c * y0 + alpha * sn * y1;
                    let y1_n = -beta * sn * y0 + c * y1;
                    let y0_mid = 0.5 * (y0 + y0_n);
                    let y1_mid = 0.5 * (y1 + y1_n);
                    if is_te {
                        let inv_w2_mu02 = 1.0 / (omega * omega * MU0 * MU0);
                        let de = 0.25 * EPS0 * c_xy * kt2 * layer.eps_r * y0_mid * y0_mid * dz;
                        let dm = 0.25
                            * c_xy
                            * inv_w2_mu02
                            * MU0
                            * (layer.mu_r * kt2 * y1_mid * y1_mid + (kt2 * kt2 / layer.mu_r) * y0_mid * y0_mid)
                            * dz;
                        u_e += de;
                        u_m += dm;
                        p_diel_w += 2.0 * layer.tan_delta * de;
                        let hz_f = (kt2 * kt2 / (layer.mu_r * layer.mu_r)) * y0_mid * y0_mid;
                        ht2_sides += b * inv_w2_mu02 * (ky * ky * y1_mid * y1_mid + hz_f) * dz;
                        ht2_sides += a * inv_w2_mu02 * (kx * kx * y1_mid * y1_mid + hz_f) * dz;
                    } else {
                        let w2_eps02 = omega * omega * EPS0 * EPS0;
                        let de = 0.25
                            * EPS0
                            * c_xy
                            * (layer.eps_r * kt2 * y1_mid * y1_mid + (kt2 * kt2 / layer.eps_r) * y0_mid * y0_mid)
                            * dz;
                        let dm = 0.25 * EPS0 * c_xy * k0 * k0 * kt2 * layer.mu_r * y0_mid * y0_mid * dz;
                        u_e += de;
                        u_m += dm;
                        p_diel_w += 2.0 * layer.tan_delta * de;
                        ht2_sides += w2_eps02 * (b * kx * kx + a * ky * ky) * y0_mid * y0_mid * dz;
                    }
                    y0 = y0_n;
                    y1 = y1_n;
                }
            }
            // Equipartition U_e == U_m
            assert!((u_e - u_m).abs() / (u_e + u_m) < 1.0e-5, "equipartition err for {}", mode.short_label());
            let ht2_z = if is_te {
                let inv_w2_mu02 = 1.0 / (omega * omega * MU0 * MU0);
                c_xy * kt2 * inv_w2_mu02 * (y1_start * y1_start + y1 * y1)
            } else {
                let w2_eps02 = omega * omega * EPS0 * EPS0;
                w2_eps02 * c_xy * kt2 * (y0_start * y0_start + y0 * y0)
            };
            let q_wall_num = (omega * (u_e + u_m)) / (0.5 * r_s * (ht2_z + ht2_sides));
            let q_diel_num = (u_e + u_m) / p_diel_w;
            assert!(
                (mode.q_wall.unwrap() - q_wall_num).abs() / q_wall_num < 1.0e-5,
                "{} Q_wall mismatch: got {:?}, num {q_wall_num}",
                mode.short_label(),
                mode.q_wall
            );
            assert!(
                (mode.q_diel.unwrap() - q_diel_num).abs() / q_diel_num < 1.0e-5,
                "{} Q_diel mismatch: got {:?}, num {q_diel_num}",
                mode.short_label(),
                mode.q_diel
            );
        }
    }

    #[test]
    fn coupled_symmetric_three_layer_nearly_degenerate_modes_are_all_found() {
        // Two 1.5 mm Si slabs separated by a 12 mm vacuum gap: evanescent coupling splits symmetric/antisymmetric
        // TE_101/TE_102 supermodes narrowly; Prüfer nodal counting must never jump over the pair.
        let rep = box_modes(&BoxModesParams {
            a_m: 18.0e-3,
            b_m: 10.0e-3,
            layers: vec![
                BoxLayer::new(1.5e-3, 11.45),
                BoxLayer::new(12.0e-3, 1.0),
                BoxLayer::new(1.5e-3, 11.45),
            ],
            f_min_hz: 0.0,
            f_max_hz: 15.0e9,
            band_hz: None,
            wall_r_s_ohm: None,
            max_modes: None,
        })
        .unwrap();

        let te10: Vec<&BoxMode> =
            rep.modes.iter().filter(|m| m.kind == "TE" && m.m == 1 && m.n == 0).collect();
        assert!(te10.len() >= 2, "expected both TE_101 and TE_102 supermodes, got {te10:?}");
        assert_eq!(te10[0].p, 1);
        assert_eq!(te10[1].p, 2);
        assert!(te10[1].freq_hz > te10[0].freq_hz);
    }
}
