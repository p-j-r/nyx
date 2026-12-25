// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Analytic beams and the vectorial beam overlap of 3D frequency-domain electromagnetic results (FR-36, ADR 138).
//!
//! * beams ([`Beam`]): paraxial Gaussian (complex beam parameter, Gouy phase), thin-lens focus (scalar Debye integral
//!   over the aperture cone `sin a = NA / n`) and weakly guiding step-index fiber modes `LP_lm` ([`solve_lp_mode`]:
//!   the scalar dispersion relation `u J_{l+1}(u) K_l(w) = w K_{l+1}(w) J_l(u)` with `u^2 + w^2 = V^2`, solved with
//!   pure-Rust Bessel functions [`bessel_j`], [`bessel_k_scaled`]). Conventions as the far-field module: `exp(+j w t)`,
//!   propagation `exp(-j beta s)` along the beam direction, `H = d x E / eta` for every beam.
//! * overlap ([`beam_overlap`]): on a plane of located points, the four-field Poynting coupling efficiency
//!   `eta = |A B| / |Re P_f Re P_b|` with `A = int (E x Hb*) . n`, `B = int (Eb x H*) . n`, `P_f = int (E x H*) . n`,
//!   `P_b = int (Eb x Hb*) . n`, and the E-only scalar version `|int E . Eb*|^2 / (int |E|^2 int |Eb|^2)` (used when the
//!   result carries no H).

#![allow(clippy::needless_range_loop)]

use crate::farfield::{
    axis_param, cconj, ccross, cnorm2, cross3, dot3, f64_param, gauss_legendre, medium_from_params, opt_f64, par_map,
    rcross, scale3, sub3, unit3, usize_param, uv_axes, vec2_param, vec3_param, CVec3, CellSampler, FieldSelection,
    Locator, Medium, SurfaceSample, AXIS_NAMES, C0, C64, EPS0, MU0,
};
use nyx_physics::{Error, Mesh, SolveResult};
use serde_json::{json, Value};
use std::f64::consts::PI;

// ------------------------------------------------------------------------------------------------ Bessel functions

fn bessel_j_series(n: usize, x: f64) -> f64 {
    let h = 0.5 * x;
    let mut t = 1.0;
    for i in 1..=n {
        t *= h / i as f64;
    }
    let mut s = t;
    let q = -h * h;
    for k in 1..500 {
        t *= q / (k as f64 * (k + n) as f64);
        s += t;
        if t.abs() <= 1e-17 * s.abs() {
            break;
        }
    }
    s
}

fn bessel_j_trapezoid(n: usize, x: f64) -> f64 {
    // J_n(x) = 1/(2 pi) int_0^{2 pi} cos(n t - x sin t) dt: the trapezoid rule on a periodic analytic integrand converges
    // exponentially once the node count exceeds |x| + n by a margin
    let m = 2 * (x.ceil() as usize + n) + 64;
    let h = 2.0 * PI / m as f64;
    let mut s = 0.0;
    for i in 0..m {
        let t = i as f64 * h;
        s += (n as f64 * t - x * t.sin()).cos();
    }
    s / m as f64
}

/// Bessel function of the first kind `J_n(x)` for integer `n` and real `x` (power series where it does not cancel,
/// exponentially convergent trapezoid rule on the Bessel integral otherwise; absolute accuracy ~1e-15).
pub fn bessel_j(n: i32, x: f64) -> f64 {
    if !x.is_finite() {
        return f64::NAN;
    }
    let na = n.unsigned_abs() as usize;
    let mut sign = if n < 0 && na % 2 == 1 { -1.0 } else { 1.0 };
    if x < 0.0 && na % 2 == 1 {
        sign = -sign;
    }
    let ax = x.abs();
    if ax == 0.0 {
        return if na == 0 { 1.0 } else { 0.0 };
    }
    let v = if ax * ax / 4.0 < (na + 1) as f64 || ax < na as f64 {
        bessel_j_series(na, ax)
    } else {
        bessel_j_trapezoid(na, ax)
    };
    sign * v
}

/// Exponentially scaled modified Bessel function of the second kind `exp(x) K_n(x)`, `x > 0`, from
/// `K_n(x) = int_0^inf exp(-x cosh t) cosh(n t) dt` by the (exponentially convergent) trapezoid rule.
pub fn bessel_k_scaled(n: i32, x: f64) -> f64 {
    if x.is_nan() || x <= 0.0 {
        return f64::NAN;
    }
    if x.is_infinite() {
        return 0.0;
    }
    let nn = n.unsigned_abs() as f64;
    let h = (0.5 / x.sqrt()).min(0.1);
    let f = |t: f64| {
        let s = (0.5 * t).sinh();
        (-2.0 * x * s * s + nn * t).exp() * 0.5 * (1.0 + (-2.0 * nn * t).exp())
    };
    let mut s = 0.5 * f(0.0);
    let mut k = 1usize;
    loop {
        let t = k as f64 * h;
        let v = f(t);
        s += v;
        if (v <= 1e-18 * s && t > 1.0) || k > 1_000_000 || !v.is_finite() {
            break;
        }
        k += 1;
    }
    s * h
}

/// Modified Bessel function of the second kind `K_n(x)`, `x > 0`.
pub fn bessel_k(n: i32, x: f64) -> f64 {
    (-x).exp() * bessel_k_scaled(n, x)
}

// ------------------------------------------------------------------------------------------------ LP fiber modes

/// A guided scalar mode `LP_lm` of a weakly guiding step-index fiber.
#[derive(Clone, Debug, PartialEq)]
pub struct LpMode {
    pub l: u32,
    pub m: u32,
    pub core_radius_m: f64,
    pub n_core: f64,
    pub n_clad: f64,
    pub wavelength_m: f64,
    /// normalized frequency `V = k0 a NA`
    pub v: f64,
    /// core and cladding parameters `u = a sqrt(k0^2 n_core^2 - beta^2)`, `w = a sqrt(beta^2 - k0^2 n_clad^2)`
    pub u: f64,
    pub w: f64,
    /// normalized propagation constant `b = 1 - u^2 / V^2`
    pub b: f64,
    pub n_eff: f64,
}

/// Solves the scalar LP dispersion relation for the `m`-th (1-based, by increasing `u`) root of azimuthal order `l`.
pub fn solve_lp_mode(
    l: u32,
    m: u32,
    core_radius_m: f64,
    n_core: f64,
    n_clad: f64,
    wavelength_m: f64,
) -> Result<LpMode, Error> {
    if !(core_radius_m > 0.0 && wavelength_m > 0.0 && n_clad > 0.0 && n_core > n_clad && m >= 1) {
        return Err(Error::invalid(format!(
            "an LP mode needs core_radius_m > 0, wavelength_m > 0, n_core > n_clad > 0 and m >= 1 (got a = {core_radius_m}, \
             lambda = {wavelength_m}, n_core = {n_core}, n_clad = {n_clad}, m = {m})"
        )));
    }
    let v = 2.0 * PI / wavelength_m * core_radius_m * (n_core * n_core - n_clad * n_clad).sqrt();
    let li = l as i32;
    let g = |u: f64| {
        let w = (v * v - u * u).max(0.0).sqrt();
        u * bessel_j(li + 1, u) * bessel_k_scaled(li, w) - w * bessel_k_scaled(li + 1, w) * bessel_j(li, u)
    };
    let (u0, u1) = (v * 1e-6, v * (1.0 - 1e-9));
    let nscan = ((400.0 * (v / PI + 1.0)).ceil() as usize).max(2000);
    let mut pu = u0;
    let mut pg = g(pu);
    let mut found = 0;
    for i in 1..=nscan {
        let u = u0 + (u1 - u0) * i as f64 / nscan as f64;
        let gv = g(u);
        if pg.is_finite() && gv.is_finite() && pg != 0.0 && (pg < 0.0) != (gv < 0.0) {
            found += 1;
            if found == m {
                let (mut a, mut b, mut ga) = (pu, u, pg);
                for _ in 0..200 {
                    let c = 0.5 * (a + b);
                    let gc = g(c);
                    if gc == 0.0 {
                        a = c;
                        b = c;
                        break;
                    }
                    if (gc < 0.0) == (ga < 0.0) {
                        a = c;
                        ga = gc;
                    } else {
                        b = c;
                    }
                    if b - a <= 1e-15 * v {
                        break;
                    }
                }
                let u = 0.5 * (a + b);
                let w = (v * v - u * u).max(0.0).sqrt();
                let bn = 1.0 - u * u / (v * v);
                let n_eff = (n_clad * n_clad + bn * (n_core * n_core - n_clad * n_clad)).sqrt();
                return Ok(LpMode { l, m, core_radius_m, n_core, n_clad, wavelength_m, v, u, w, b: bn, n_eff });
            }
        }
        pu = u;
        pg = gv;
    }
    Err(Error::invalid(format!("LP{l}{m} is not guided at V = {v:.6} (only {found} LP{l}x modes are)")))
}

impl LpMode {
    /// The scalar transverse profile at radius `r` and azimuth `phi` (1 at the core edge for `l = 0`, continuous with a
    /// continuous derivative at `r = a`).
    pub fn profile(&self, r: f64, phi: f64, sin_orientation: bool) -> f64 {
        let l = self.l as i32;
        let ang = if self.l == 0 {
            1.0
        } else if sin_orientation {
            (self.l as f64 * phi).sin()
        } else {
            (self.l as f64 * phi).cos()
        };
        let a = self.core_radius_m;
        let rad = if r < a {
            bessel_j(l, self.u * r / a) / bessel_j(l, self.u)
        } else {
            let x = self.w * r / a;
            (-(x - self.w)).exp() * bessel_k_scaled(l, x) / bessel_k_scaled(l, self.w)
        };
        rad * ang
    }

    /// Propagation constant `beta = k0 n_eff` (1/m).
    pub fn beta(&self) -> f64 {
        2.0 * PI / self.wavelength_m * self.n_eff
    }
}

// ------------------------------------------------------------------------------------------------ beams

/// The transverse shape of an analytic beam.
#[derive(Clone, Debug, PartialEq)]
pub enum BeamShape {
    /// paraxial Gaussian beam of waist radius (1/e field) `waist_m` at the origin
    Gaussian { waist_m: f64 },
    /// ideal thin-lens focus of numerical aperture `na` at the origin (uniform pupil, scalar Debye integral)
    ThinLens { na: f64 },
    /// LP fiber mode centred on the origin; `sin_orientation` picks `sin(l phi)` instead of `cos(l phi)`
    Lp { mode: LpMode, sin_orientation: bool },
}

/// An analytic beam: its shape, origin (focus or fiber centre), unit propagation direction and polarization (the
/// transverse unit vector; also the `phi = 0` reference of LP modes).
#[derive(Clone, Debug, PartialEq)]
pub struct Beam {
    pub shape: BeamShape,
    pub origin: [f64; 3],
    pub direction: [f64; 3],
    pub polarization: [f64; 3],
    e2: [f64; 3],
    gl: Vec<(f64, f64)>,
}

impl Beam {
    /// A beam; the polarization is made transverse to the direction.
    pub fn new(shape: BeamShape, origin: [f64; 3], direction: [f64; 3], polarization: [f64; 3]) -> Result<Beam, Error> {
        let d = unit3(direction).ok_or_else(|| Error::invalid("beam direction must be a non-zero vector"))?;
        let p = unit3(sub3(polarization, scale3(d, dot3(polarization, d))))
            .ok_or_else(|| Error::invalid("beam polarization must not be parallel to its direction"))?;
        match &shape {
            BeamShape::Gaussian { waist_m } if !waist_m.is_finite() || *waist_m <= 0.0 => {
                return Err(Error::invalid("gaussian beam needs waist_m > 0"));
            }
            BeamShape::ThinLens { na } if !na.is_finite() || *na <= 0.0 => {
                return Err(Error::invalid("thin_lens beam needs na > 0"));
            }
            _ => {}
        }
        let gl = match shape {
            BeamShape::ThinLens { .. } => {
                let (x, w) = gauss_legendre(64);
                x.iter().zip(&w).map(|(x, w)| (0.5 * (x + 1.0), 0.5 * w)).collect()
            }
            _ => Vec::new(),
        };
        Ok(Beam { shape, origin, direction: d, polarization: p, e2: cross3(d, p), gl })
    }

    /// `(E, H)` of the beam at `x` in `medium` (unit amplitude scale).
    pub fn fields(&self, medium: &Medium, x: [f64; 3]) -> (CVec3, CVec3) {
        let d = self.direction;
        let rel = sub3(x, self.origin);
        let s = dot3(rel, d);
        let t = sub3(rel, scale3(d, s));
        let rho2 = dot3(t, t);
        let (psi, eta) = match &self.shape {
            BeamShape::Gaussian { waist_m } => {
                let k = medium.k();
                let zr = 0.5 * k * waist_m * waist_m;
                let q = C64::new(s, zr);
                let amp = C64::new(0.0, zr) / q;
                let z = C64::new(0.0, -0.5 * k * rho2) / q;
                (amp * C64::cis(-k * s) * C64::cis(z.im) * z.re.exp(), medium.eta())
            }
            BeamShape::ThinLens { na } => {
                let k = medium.k();
                let alpha = (na / medium.index()).min(1.0).asin();
                let rho = rho2.sqrt();
                let mut acc = C64::ZERO;
                for &(xi, wi) in &self.gl {
                    let th = alpha * xi;
                    let (st, ct) = th.sin_cos();
                    acc += C64::cis(-k * s * ct) * (wi * alpha * st * bessel_j(0, k * rho * st));
                }
                (acc, medium.eta())
            }
            BeamShape::Lp { mode, sin_orientation } => {
                let r = rho2.sqrt();
                let phi = dot3(t, self.e2).atan2(dot3(t, self.polarization));
                let eta0 = (MU0 / EPS0).sqrt();
                (C64::cis(-mode.beta() * s) * mode.profile(r, phi, *sin_orientation), eta0 / mode.n_eff)
            }
        };
        let e = self.polarization.map(|p| psi * p);
        let h = rcross(d, &e).map(|z| z * (1.0 / eta));
        (e, h)
    }
}

/// The beam of a JSON object (`kind`: gaussian | thin_lens | lp); `default_origin`, `default_dir`, `default_pol` apply
/// when `focus`/`center`, `direction`, `polarization` are absent.
pub fn beam_from_params(
    v: &Value,
    medium: &Medium,
    default_origin: [f64; 3],
    default_dir: [f64; 3],
    default_pol: [f64; 3],
) -> Result<Beam, Error> {
    let kind = v.get("kind").and_then(Value::as_str).unwrap_or("gaussian");
    let origin = vec3_param(v, "focus")?.or(vec3_param(v, "center")?).unwrap_or(default_origin);
    let dir = vec3_param(v, "direction")?.unwrap_or(default_dir);
    let pol = vec3_param(v, "polarization")?.unwrap_or(default_pol);
    let shape = match kind {
        "gaussian" => BeamShape::Gaussian {
            waist_m: opt_f64(v, "waist_m")?.ok_or_else(|| Error::invalid("gaussian beam needs waist_m"))?,
        },
        "thin_lens" => {
            let na = opt_f64(v, "na")?.ok_or_else(|| Error::invalid("thin_lens beam needs na"))?;
            if na >= medium.index() {
                return Err(Error::invalid(format!(
                    "thin_lens na {na} must be below the medium index {}",
                    medium.index()
                )));
            }
            BeamShape::ThinLens { na }
        }
        "lp" | "fiber" => {
            let lambda = f64_param(v, "wavelength_m", C0 / medium.freq_hz)?;
            let mode = solve_lp_mode(
                usize_param(v, "l", 0)? as u32,
                usize_param(v, "m", 1)? as u32,
                opt_f64(v, "core_radius_m")?.ok_or_else(|| Error::invalid("lp beam needs core_radius_m"))?,
                opt_f64(v, "n_core")?.ok_or_else(|| Error::invalid("lp beam needs n_core"))?,
                opt_f64(v, "n_clad")?.ok_or_else(|| Error::invalid("lp beam needs n_clad"))?,
                lambda,
            )?;
            let sin_orientation = match v.get("orientation").and_then(Value::as_str) {
                None | Some("cos") => false,
                Some("sin") => true,
                Some(o) => return Err(Error::invalid(format!("lp orientation '{o}' is not cos or sin"))),
            };
            BeamShape::Lp { mode, sin_orientation }
        }
        _ => return Err(Error::invalid(format!("beam kind '{kind}' is not one of gaussian, thin_lens, lp"))),
    };
    Beam::new(shape, origin, dir, pol)
}

// ------------------------------------------------------------------------------------------------ overlap

/// The coupling of the sampled field into one beam.
#[derive(Clone, Debug, PartialEq)]
pub struct OverlapReport {
    /// four-field Poynting coupling efficiency (the E-only one when `uses_h` is false)
    pub eta: f64,
    /// E-only scalar overlap `|int E . Eb*|^2 / (int |E|^2 int |Eb|^2)`
    pub eta_e: f64,
    pub uses_h: bool,
    /// `int (E x Hb*) . n` and `int (Eb x H*) . n`
    pub a: C64,
    pub b: C64,
    /// `1/2 Re int (E x H*) . n` of the field (`None` when H is omitted) and of the beam (W)
    pub p_field_w: Option<f64>,
    pub p_beam_w: f64,
}

/// The overlap of the sampled fields with `beam` (`use_h`: the four-field Poynting form; E-only otherwise).
pub fn beam_overlap(
    samples: &[SurfaceSample],
    beam: &Beam,
    medium: &Medium,
    use_h: bool,
    threads: usize,
) -> OverlapReport {
    let bf = par_map(samples.len(), threads, |i| beam.fields(medium, samples[i].x));
    let dotn = |v: CVec3, n: [f64; 3]| v[0] * n[0] + v[1] * n[1] + v[2] * n[2];
    let (mut a, mut b, mut p1, mut p2, mut ee) = (C64::ZERO, C64::ZERO, C64::ZERO, C64::ZERO, C64::ZERO);
    let (mut e1, mut e2) = (0.0, 0.0);
    for (s, (eb, hb)) in samples.iter().zip(&bf) {
        a += dotn(ccross(&s.e, &cconj(hb)), s.n) * s.w;
        b += dotn(ccross(eb, &cconj(&s.h)), s.n) * s.w;
        p1 += dotn(ccross(&s.e, &cconj(&s.h)), s.n) * s.w;
        p2 += dotn(ccross(eb, &cconj(hb)), s.n) * s.w;
        for k in 0..3 {
            ee += s.e[k] * eb[k].conj() * s.w;
        }
        e1 += s.w * cnorm2(&s.e);
        e2 += s.w * cnorm2(eb);
    }
    let eta_e = if e1 > 0.0 && e2 > 0.0 { ee.norm_sqr() / (e1 * e2) } else { 0.0 };
    let den = (p1.re * p2.re).abs();
    let eta = if use_h {
        if den > 0.0 {
            (a * b).abs() / den
        } else {
            0.0
        }
    } else {
        eta_e
    };
    OverlapReport { eta, eta_e, uses_h: use_h, a, b, p_field_w: use_h.then_some(0.5 * p1.re), p_beam_w: 0.5 * p2.re }
}

struct PlaneSpec {
    name: String,
    axis: usize,
    pos: f64,
    lo: [f64; 2],
    hi: [f64; 2],
    nuv: [usize; 2],
    sign: f64,
    /// Pure 1D/2D sampling on a 2D mesh (`y = 0` slice) vs full 3D plane sampling
    is_1d_slice: bool,
    line_axis: usize,
}

fn parse_plane_spec_for_dim(
    pl: &Value,
    blo: [f64; 3],
    bhi: [f64; 3],
    default_h: f64,
    fallback_name: &str,
    is_2d: bool,
) -> Result<PlaneSpec, Error> {
    if !pl.is_null() && !pl.is_object() {
        return Err(Error::invalid("plane specification must be a JSON object"));
    }
    let name = pl
        .get("name")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_string)
        .unwrap_or_else(|| fallback_name.to_string());
    let default_axis = if is_2d { 1 } else { 2 };
    let axis = axis_param(pl, "axis", default_axis)?;
    let pos = f64_param(pl, "position", 0.0)?;
    let sign = if f64_param(pl, "normal_sign", 1.0)? < 0.0 { -1.0 } else { 1.0 };
    if is_2d {
        // 2D `MixedDiscretisation` stores `(x, z)` at indices `(0, 1)`; in wafer coordinates
        // `x` is index 0, `z` is index 1 of `blo`/`bhi`, and `y` is out-of-plane (`0.0`).
        let (x_lo, x_hi) = (blo[0], bhi[0]);
        let (z_lo, z_hi) = (blo[1], bhi[1]);
        let (def_lo, def_hi) = match axis {
            1 => ([z_lo, x_lo], [z_hi, x_hi]), // uv_axes(1) = (z, x)
            2 => ([x_lo, 0.0], [x_hi, 0.0]),   // uv_axes(2) = (x, y)
            _ => ([0.0, z_lo], [0.0, z_hi]),   // uv_axes(0) = (y, z)
        };
        let lo = vec2_param(pl, "lo")?.unwrap_or(def_lo);
        let hi = vec2_param(pl, "hi")?.unwrap_or(def_hi);
        if axis == 1 {
            if !(hi[0] > lo[0] && hi[1] > lo[1]) {
                return Err(Error::invalid(format!("plane '{name}' needs hi > lo on both in-plane axes")));
            }
            let nuv = match pl.get("n").and_then(Value::as_array) {
                Some(a) if a.len() == 2 => {
                    [a[0].as_u64().unwrap_or(1).max(1) as usize, a[1].as_u64().unwrap_or(1).max(1) as usize]
                }
                _ => {
                    let h = opt_f64(pl, "h")?.unwrap_or(default_h).max(1e-300);
                    [((hi[0] - lo[0]) / h).ceil() as usize, ((hi[1] - lo[1]) / h).ceil() as usize]
                }
            };
            return Ok(PlaneSpec { name, axis, pos, lo, hi, nuv, sign, is_1d_slice: false, line_axis: 0 });
        }
        // Horizontal (`axis = 2`, line along x) or vertical (`axis = 0`, line along z) slice in 2D:
        // use 2D sampling when an explicit non-zero y-span is supplied, else integrate the 1D line cut at y = 0.
        let (line_coord_idx, y_coord_idx, line_axis) = if axis == 2 { (0, 1, 0) } else { (1, 0, 2) };
        if !hi[line_coord_idx].is_finite()
            || !lo[line_coord_idx].is_finite()
            || hi[line_coord_idx] <= lo[line_coord_idx]
        {
            return Err(Error::invalid(format!("plane '{name}' needs hi > lo along its in-plane axis")));
        }
        let has_y_span = hi[y_coord_idx] > lo[y_coord_idx];
        let nuv = match pl.get("n").and_then(Value::as_array) {
            Some(a) if a.len() == 2 => {
                [a[0].as_u64().unwrap_or(1).max(1) as usize, a[1].as_u64().unwrap_or(1).max(1) as usize]
            }
            _ => {
                let h = opt_f64(pl, "h")?.unwrap_or(default_h).max(1e-300);
                let n0 =
                    if line_coord_idx == 0 || has_y_span { ((hi[0] - lo[0]) / h).ceil().max(1.0) as usize } else { 1 };
                let n1 =
                    if line_coord_idx == 1 || has_y_span { ((hi[1] - lo[1]) / h).ceil().max(1.0) as usize } else { 1 };
                [n0, n1]
            }
        };
        return Ok(PlaneSpec { name, axis, pos, lo, hi, nuv, sign, is_1d_slice: !has_y_span, line_axis });
    }
    let (iu, iv) = uv_axes(axis);
    let lo = vec2_param(pl, "lo")?.unwrap_or([blo[iu], blo[iv]]);
    let hi = vec2_param(pl, "hi")?.unwrap_or([bhi[iu], bhi[iv]]);
    if !(hi[0] > lo[0] && hi[1] > lo[1]) {
        return Err(Error::invalid(format!("plane '{name}' needs hi > lo on both in-plane axes")));
    }
    let nuv = match pl.get("n").and_then(Value::as_array) {
        Some(a) if a.len() == 2 => {
            [a[0].as_u64().unwrap_or(1).max(1) as usize, a[1].as_u64().unwrap_or(1).max(1) as usize]
        }
        _ => {
            let h = opt_f64(pl, "h")?.unwrap_or(default_h).max(1e-300);
            [((hi[0] - lo[0]) / h).ceil() as usize, ((hi[1] - lo[1]) / h).ceil() as usize]
        }
    };
    Ok(PlaneSpec { name, axis, pos, lo, hi, nuv, sign, is_1d_slice: false, line_axis: 0 })
}

/// Samples a plane or 1D line cut on a 2D `(x, z)` mesh (`disc.dim == 2`, wafer `y = 0` symmetry), mapping `(x, z)` -> 2D `[x, z, 0.0]` for field lookup and `[x, y, z]` for 3D beam evaluation.
fn sample_2d_overlap_plane(
    sampler: &CellSampler,
    loc: &Locator,
    ps: &PlaneSpec,
    out: &mut Vec<SurfaceSample>,
) -> (f64, usize, usize) {
    let mut n = [0.0; 3];
    n[ps.axis.min(2)] = ps.sign;
    let mut nf = Vec::with_capacity(sampler.scratch_cap());
    let mut dxi = Vec::with_capacity(sampler.scratch_cap());
    let mut area = 0.0;
    let mut outside = 0usize;

    if ps.is_1d_slice {
        let coord_idx = if ps.axis == 2 { 0 } else { 1 };
        let n_seg = ps.nuv[coord_idx].max(1);
        let (a, b) = (ps.lo[coord_idx], ps.hi[coord_idx]);
        let ds = (b - a) / n_seg as f64;
        let g = 0.5 / 3f64.sqrt();
        let w = ds.abs() * 0.5;
        for i in 0..n_seg {
            for gi in [-g, g] {
                let s = a + (i as f64 + 0.5 + gi) * ds;
                let (x3, q2) = if ps.line_axis == 0 {
                    ([s, 0.0, ps.pos], [s, ps.pos, 0.0])
                } else {
                    ([ps.pos, 0.0, s], [ps.pos, s, 0.0])
                };
                match loc.locate(q2) {
                    Some((c, xi)) => {
                        let (e, h) = sampler.eval_in_cell_with_scratch(c, &xi, &mut nf, &mut dxi);
                        out.push(SurfaceSample { x: x3, w, n, e, h });
                        area += w;
                    }
                    None => outside += 1,
                }
            }
        }
        return (area, n_seg, outside);
    }

    let pts = crate::farfield::plane_grid_points(ps.axis, ps.pos, ps.lo, ps.hi, ps.nuv);
    for (x3, w) in pts {
        // 2D `MixedDiscretisation` stores `[x, z, 0.0]` regardless of `y` invariance.
        let q2 = [x3[0], x3[2], 0.0];
        match loc.locate(q2) {
            Some((c, xi)) => {
                let (e, h) = sampler.eval_in_cell_with_scratch(c, &xi, &mut nf, &mut dxi);
                out.push(SurfaceSample { x: x3, w, n, e, h });
                area += w;
            }
            None => outside += 1,
        }
    }
    (area, ps.nuv[0] * ps.nuv[1], outside)
}

/// Whether `result` carries 2D or 3D per-cell `E` fields (including `modes`, `fdtd`, `driven`, `cavity`) or [`nyx_physics::EmeFieldBasis`].
pub fn overlap_beam_applies(result: &SolveResult) -> bool {
    matches!(result.dim, 2 | 3)
        && (nyx_physics::EmeFieldBasis::of(result).is_some()
            || result.solutions.iter().any(|s| s.cell_fields.iter().any(|f| f.name == "Ex" || f.name == "Esx")))
}

/// The beam-overlap and multi-plane Poynting flux analysis with JSON parameters (see [`BeamOverlapAnalysis`]).
pub fn overlap_beam_with_params(mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
    let beams_json: Vec<Value> =
        match (params.get("beams").filter(|v| !v.is_null()), params.get("beam").filter(|v| !v.is_null())) {
            (Some(Value::Array(a)), _) => {
                for b in a {
                    if !b.is_object() {
                        return Err(Error::invalid("each entry in params.beams must be a beam object"));
                    }
                }
                a.clone()
            }
            (Some(_), _) => return Err(Error::invalid("params.beams must be an array of beam objects")),
            (None, Some(b)) => {
                if !b.is_object() {
                    return Err(Error::invalid("params.beam must be a beam object"));
                }
                vec![b.clone()]
            }
            (None, None) => Vec::new(),
        };
    let has_plane = params.get("plane").is_some_and(|v| !v.is_null());
    let has_planes = params.get("planes").is_some_and(|v| !v.is_null());
    if has_plane && has_planes {
        return Err(Error::invalid("pass either params.plane or params.planes, not both"));
    }

    let sel = FieldSelection::from_params(params)?;
    let sampler = CellSampler::new_for_overlap(mesh, result, &sel)?;
    let is_2d = sampler.disc().dim == 2;
    let max_t = femcore::par::threads();
    let threads = usize_param(params, "threads", max_t)?.clamp(1, max_t);
    // In `ems::modes`, `sol.value` stores `n_eff` rather than optical frequency (Hz); resolve freq from
    // `wavelength` / `freq` scalars instead.
    let inferred_freq = if result.study == "modes" {
        result
            .scalar("freq")
            .filter(|&f| f > 0.0 && f.is_finite())
            .or_else(|| result.scalar("wavelength").filter(|&w| w > 0.0 && w.is_finite()).map(|w| C0 / w))
    } else {
        sampler
            .solution_value()
            .filter(|&f| f > 0.0 && f.is_finite())
            .or_else(|| result.scalar("freq").filter(|&f| f > 0.0 && f.is_finite()))
            .or_else(|| result.scalar("wavelength").filter(|&w| w > 0.0 && w.is_finite()).map(|w| C0 / w))
    };
    let medium = medium_from_params(params, inferred_freq)?;

    let (blo, bhi) = sampler.bbox();
    let default_h = sampler.default_h();
    let plane_specs = if let Some(pls) = params.get("planes").filter(|v| !v.is_null()) {
        let arr = pls.as_array().ok_or_else(|| Error::invalid("params.planes must be an array of plane objects"))?;
        if arr.is_empty() {
            return Err(Error::invalid("params.planes must not be empty"));
        }
        let mut out = Vec::with_capacity(arr.len());
        for (idx, pval) in arr.iter().enumerate() {
            out.push(parse_plane_spec_for_dim(pval, blo, bhi, default_h, &format!("plane_{}", idx + 1), is_2d)?);
        }
        out
    } else {
        let pl = params.get("plane").cloned().unwrap_or(Value::Null);
        vec![parse_plane_spec_for_dim(&pl, blo, bhi, default_h, "plane_1", is_2d)?]
    };

    let use_h = match params.get("mode").and_then(Value::as_str) {
        None | Some("auto") => sampler.has_h(),
        Some("poynting") => {
            if !sampler.has_h() {
                return Err(Error::invalid(format!("mode poynting needs the H fields {:?}", sel.h_names)));
            }
            true
        }
        Some("e_only") => false,
        Some(m) => return Err(Error::invalid(format!("mode '{m}' is not one of auto, poynting, e_only"))),
    };

    let p_inc_w = match opt_f64(params, "p_inc_w")?.or(opt_f64(params, "input_power_w")?) {
        Some(p) if p > 0.0 => Some(p),
        Some(p) => return Err(Error::invalid(format!("params.p_inc_w must be positive, got {p}"))),
        None => nyx_physics::DrivenPortData::of(result).filter(|dpd| !dpd.ports.is_empty()).map(|_| 1.0),
    };

    let loc = Locator::new(sampler.disc());
    let mut plane_reports = Vec::with_capacity(plane_specs.len());
    let mut plane_fluxes: Vec<Option<f64>> = Vec::with_capacity(plane_specs.len());
    let mut first_beams: Vec<Value> = Vec::new();
    let mut first_eta: Value = Value::Null;

    for (idx, ps) in plane_specs.iter().enumerate() {
        let mut samples = Vec::new();
        let (area, ncell, outside) = if is_2d {
            sample_2d_overlap_plane(&sampler, &loc, ps, &mut samples)
        } else {
            sampler.plane_grid(&loc, ps.axis, ps.pos, ps.lo, ps.hi, ps.nuv, ps.sign, &mut samples)
        };
        if samples.is_empty() {
            return Err(Error::invalid(format!("the overlap plane '{}' has no point inside the mesh", ps.name)));
        }

        let (iu, iv) = uv_axes(ps.axis);
        let mut centre = [0.0; 3];
        centre[ps.axis] = ps.pos;
        centre[iu] = 0.5 * (ps.lo[0] + ps.hi[0]);
        centre[iv] = 0.5 * (ps.lo[1] + ps.hi[1]);
        let mut ndir = [0.0; 3];
        ndir[ps.axis] = ps.sign;
        let pol = if ps.axis == 1 {
            [1.0, 0.0, 0.0]
        } else if ps.axis == 0 && is_2d {
            [0.0, 0.0, 1.0]
        } else {
            let mut p = [0.0; 3];
            p[iu] = 1.0;
            p
        };

        let mut reports = Vec::with_capacity(beams_json.len());
        for bj in &beams_json {
            let beam = beam_from_params(bj, &medium, centre, ndir, pol)?;
            let r = beam_overlap(&samples, &beam, &medium, use_h, threads);
            let mut o = json!({
                "kind": bj.get("kind").and_then(Value::as_str).unwrap_or("gaussian"),
                "eta": r.eta, "eta_db": 10.0 * r.eta.log10(), "eta_e": r.eta_e, "uses_h": r.uses_h,
                "A_re": r.a.re, "A_im": r.a.im, "B_re": r.b.re, "B_im": r.b.im,
                "P_beam_w": r.p_beam_w, "p_field_w": r.p_field_w,
                "origin_m": beam.origin, "direction": beam.direction, "polarization": beam.polarization
            });
            if let (BeamShape::Lp { mode, .. }, Some(m)) = (&beam.shape, o.as_object_mut()) {
                m.insert(
                    "lp".into(),
                    json!({ "l": mode.l, "m": mode.m, "V": mode.v, "u": mode.u, "w": mode.w, "b": mode.b, "n_eff": mode.n_eff,
                            "wavelength_m": mode.wavelength_m }),
                );
            }
            reports.push(o);
        }

        let p_field = use_h.then(|| crate::farfield::surface_flux(&samples));
        let fraction = p_field.zip(p_inc_w).map(|(pf, pin)| pf / pin);
        plane_fluxes.push(p_field);

        if idx == 0 {
            first_eta = reports.first().and_then(|r| r.get("eta")).cloned().unwrap_or(Value::Null);
            first_beams = reports.clone();
        }

        let mut entry = json!({
            "name": ps.name,
            "axis": AXIS_NAMES[ps.axis],
            "position_m": ps.pos,
            "lo_m": ps.lo,
            "hi_m": ps.hi,
            "n": ps.nuv,
            "normal_sign": ps.sign,
            "samples": samples.len(),
            "n_samples": samples.len(),
            "n_cells": ncell,
            "n_outside": outside,
            "area_m2": area,
            "p_field_w": p_field,
            "P_field_w": p_field,
            "fraction": fraction,
        });
        if !reports.is_empty() {
            if let Some(obj) = entry.as_object_mut() {
                obj.insert("beams".into(), Value::Array(reports));
            }
        }
        plane_reports.push(entry);
    }

    let total_p_field_w = if use_h { Some(plane_fluxes.iter().flatten().sum::<f64>()) } else { None };
    let total_fraction = total_p_field_w.zip(p_inc_w).map(|(pf, pin)| pf / pin);
    let mode_str = if use_h { "poynting" } else { "e_only" };
    let (en, hn) = sampler.field_names();
    Ok(json!({
        "analysis": "overlap_beam",
        "solution": sel.solution,
        "mode": mode_str,
        "e_fields": en,
        "h_fields": hn,
        "freq_hz": medium.freq_hz,
        "eps_r": medium.eps_r,
        "mu_r": medium.mu_r,
        "wavelength_m": medium.wavelength(),
        "p_inc_w": p_inc_w,
        "total_p_field_w": total_p_field_w,
        "fraction": total_fraction,
        "plane": plane_reports.first().cloned().unwrap_or(Value::Null),
        "planes": plane_reports,
        "P_field_w": total_p_field_w,
        "p_field_w": total_p_field_w,
        "eta": first_eta,
        "beams": first_beams
    }))
}

/// The vectorial beam-overlap and multi-plane Poynting flux analysis behind the `Analysis` trait.
///
/// Parameters: `solution`, `field_prefix`, `e_fields`/`h_fields`, `freq_hz`, `eps_r`, `mu_r` (as `farfield`),
/// `plane` (`{name?, axis (z), position (0), lo/hi (mesh extent), n: [nu, nv] or h, normal_sign (1)}`) or
/// `planes` (`[{name?, axis, position, lo?, hi?, n?, h?, normal_sign?}]`), optional `beam` or `beams`
/// (`{kind: gaussian, waist_m}` | `{kind: thin_lens, na}` | `{kind: lp, ...}`; omit for pure Poynting flux),
/// optional `p_inc_w` (defaults to `1.0 W` when `DrivenPortData` is present), `mode` (`auto` | `poynting` | `e_only`), `threads`.
pub struct BeamOverlapAnalysis;

impl crate::Analysis for BeamOverlapAnalysis {
    fn id(&self) -> &'static str {
        "overlap_beam"
    }
    fn name(&self) -> &'static str {
        "Vectorial overlap with Gaussian, thin-lens and fiber-mode beams"
    }
    fn applies_to(&self, result: &SolveResult) -> bool {
        overlap_beam_applies(result)
    }
    fn run(&self, mesh: &Mesh, result: &SolveResult) -> Result<Value, Error> {
        overlap_beam_with_params(mesh, result, &Value::Null)
    }
    fn run_with_params(&self, mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        overlap_beam_with_params(mesh, result, params)
    }
}

/// Field samples of an analytic beam on a plane grid (for tests and for beam-to-beam overlaps).
pub fn beam_plane_samples(
    beam: &Beam,
    medium: &Medium,
    axis: usize,
    position: f64,
    lo: [f64; 2],
    hi: [f64; 2],
    nuv: [usize; 2],
) -> Vec<SurfaceSample> {
    let mut n = [0.0; 3];
    n[axis.min(2)] = 1.0;
    crate::farfield::plane_grid_points(axis, position, lo, hi, nuv)
        .into_iter()
        .map(|(x, w)| {
            let (e, h) = beam.fields(medium, x);
            SurfaceSample { x, w, n, e, h }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bessel_values_match_tables() {
        // Abramowitz & Stegun table 9.1 / 9.8 values
        assert!((bessel_j(0, 1.0) - 0.765_197_686_557_966_6).abs() < 1e-14);
        assert!((bessel_j(1, 1.0) - 0.440_050_585_744_933_5).abs() < 1e-14);
        assert!((bessel_j(0, 10.0) - (-0.245_935_764_451_348_3)).abs() < 1e-14);
        assert!((bessel_j(2, 5.0) - 0.046_565_116_277_752_2).abs() < 1e-14);
        assert!(bessel_j(1, crate::farfield::AIRY_ZERO).abs() < 1e-12);
        assert!(bessel_j(0, 2.404_825_557_695_773).abs() < 1e-14);
        assert!((bessel_k(0, 1.0) - 0.421_024_438_240_708_3).abs() < 1e-13);
        assert!((bessel_k(1, 1.0) - 0.601_907_230_197_234_6).abs() < 1e-13);
        assert!((bessel_k(1, 0.1) - 9.853_844_780_870_606).abs() < 1e-11);
    }

    #[test]
    fn lp11_cutoff_is_the_first_zero_of_j0() {
        let a = 4.0e-6;
        let (nco, ncl) = (1.45f64, 1.44f64);
        let na = (nco * nco - ncl * ncl).sqrt();
        let lam_cut = 2.0 * PI * a * na / 2.404_825_557_695_773;
        assert!(solve_lp_mode(1, 1, a, nco, ncl, lam_cut * 1.01).is_err());
        assert!(solve_lp_mode(1, 1, a, nco, ncl, lam_cut * 0.99).is_ok());
        let m = solve_lp_mode(0, 1, a, nco, ncl, lam_cut * 1.2).unwrap();
        assert!(m.n_eff > ncl && m.n_eff < nco && m.b > 0.0 && m.b < 1.0);
    }

    #[test]
    fn overlap_beam_accepts_2d_modes_and_fdtd_slice() {
        use femcore::fem_mixed::{lagrange_ref_nodes, LagrangeSpace};
        use femcore::mesh::cells::{CellMesh, CellType};
        use femcore::mesh::mixed::MixedDiscretisation;
        use nyx_physics::{CellField, Scalar, Solution};

        // 1. 2D waveguide `modes` cross-section in wafer `(x, z)` matching a focused TE Gaussian at `(0, 0, 0)`
        let nx = 16usize;
        let nz = 16usize;
        let (xmin, xmax) = (-3.0e-6, 3.0e-6);
        let (zmin, zmax) = (-3.0e-6, 3.0e-6);
        let mut cm = CellMesh::<2>::new();
        for iz in 0..=nz {
            let z = zmin + (zmax - zmin) * iz as f64 / nz as f64;
            for ix in 0..=nx {
                let x = xmin + (xmax - xmin) * ix as f64 / nx as f64;
                cm.points.push([x, z]);
            }
        }
        for iz in 0..nz {
            for ix in 0..nx {
                let i0 = (iz * (nx + 1) + ix) as u32;
                let i1 = i0 + 1;
                let i2 = i0 + (nx as u32 + 1);
                let i3 = i2 + 1;
                cm.push_cell(CellType::Quad, &[i0, i1, i3, i2], 1);
            }
        }
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let refs = lagrange_ref_nodes(CellType::Quad, LagrangeSpace::Order1);
        let nloc = refs.len();
        let waist = 1.2e-6;
        let lam = 1.55e-6;
        let med = Medium::new(1.0, 1.0, C0 / lam).unwrap();
        let beam = Beam::new(BeamShape::Gaussian { waist_m: waist }, [0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0])
            .unwrap();
        let zero = vec![0.0; md.n_cells() * nloc];
        let mut ex = vec![0.0; md.n_cells() * nloc];
        let mut hz = vec![0.0; md.n_cells() * nloc];
        for ci in 0..md.n_cells() {
            let cv = md.cell(ci);
            for (a, _) in refs.iter().enumerate() {
                let pt = md.point(cv[a] as usize);
                let (eb, hb) = beam.fields(&med, [pt[0], 0.0, pt[1]]);
                ex[ci * nloc + a] = eb[0].re;
                hz[ci * nloc + a] = hb[2].re;
            }
        }
        let modes_res = SolveResult {
            physics: "ems".into(),
            study: "modes".into(),
            dim: 2,
            order: 1,
            solutions: vec![Solution {
                label: "TE0".into(),
                value: Some(2.4),
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc,
                        re: ex.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ey".into(),
                        unit: "V/m".into(),
                        nloc,
                        re: zero.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc,
                        re: zero.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Hx".into(),
                        unit: "A/m".into(),
                        nloc,
                        re: zero.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Hy".into(),
                        unit: "A/m".into(),
                        nloc,
                        re: zero.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Hz".into(),
                        unit: "A/m".into(),
                        nloc,
                        re: hz.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            scalars: vec![("wavelength".into(), Scalar::Num(lam))],
            ..Default::default()
        };
        assert!(overlap_beam_applies(&modes_res));
        let mesh = Mesh::D2(cm.clone());
        let rep = overlap_beam_with_params(
            &mesh,
            &modes_res,
            &json!({
                "plane": { "n": [24, 24] },
                "beam": { "kind": "gaussian", "waist_m": waist }
            }),
        )
        .unwrap();
        let eta = rep["eta"].as_f64().unwrap();
        assert!(eta > 0.99, "expected near-unity 2D mode overlap, got {eta}");

        // 2. 2D `fdtd` result sampled along a horizontal `z = 1.0 um` slice (1D line cut in `(x, z)`)
        let fdtd_res = SolveResult {
            physics: "ems".into(),
            study: "fdtd".into(),
            dim: 2,
            order: 1,
            solutions: vec![Solution {
                label: "fdtd: 193 THz".into(),
                value: Some(C0 / lam),
                cell_fields: modes_res.solutions[0].cell_fields.clone(),
                ..Default::default()
            }],
            ..Default::default()
        };
        assert!(overlap_beam_applies(&fdtd_res));
        let fdtd_rep = overlap_beam_with_params(
            &mesh,
            &fdtd_res,
            &json!({
                "plane": { "axis": "z", "position": 0.0, "n": [24, 1] },
                "beam": { "kind": "gaussian", "waist_m": waist, "focus": [0.0, 0.0, 0.0], "direction": [0.0, 0.0, 1.0], "polarization": [1.0, 0.0, 0.0] }
            }),
        )
        .unwrap();
        let eta_fdtd = fdtd_rep["beams"][0]["eta_e"].as_f64().unwrap();
        assert!(eta_fdtd > 0.99, "expected near-unity 2D FDTD horizontal slice overlap, got {eta_fdtd}");
    }
}
