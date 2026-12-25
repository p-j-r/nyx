// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Stratton-Chu near-to-far-field transformation (NFFFT) of 3D frequency-domain electromagnetic results (FR-36, ADR 138).
//!
//! The analysis works only on a [`SolveResult`] and the [`Mesh`] it was solved on: the per-cell complex nodal fields
//! `Ex, Ey, Ez` (V/m) and `Hx, Hy, Hz` (A/m) of one solution (P1 or P2 per-cell layout on `discretise(mesh)`, field names
//! selectable, e.g. the scattered `Esx .. Hsz`) are interpolated onto a closed (or planar) surface, turned into equivalent
//! surface currents `J_s = n x H`, `M_s = -n x E`, and radiated with the homogeneous-medium Green's function.
//!
//! Conventions: time dependence `exp(+j w t)`, outgoing waves `exp(-j k r)`, `H = j/(w mu) curl E`, SI units throughout,
//! background medium of real relative permittivity `eps_r` and permeability `mu_r`. Far fields are reported as `r E`
//! (volts) with the factor `exp(-j k r)` omitted.
//!
//! * surfaces ([`SurfaceSpec`]): labelled boundary facets, the boundary of a set of domains, an axis-aligned box or a
//!   single plane (half-space aperture); mesh faces lying on the surface are integrated with a 7-point degree-5 triangle
//!   rule, otherwise a 2x2 Gauss grid of located points is used.
//! * [`Radiator::far`]: radiation vectors `N`, `L` and `r E = (j k / 4 pi) (r^ x L - eta N_perp)`.
//! * [`Radiator::near`]: the full dyadic (Franz) kernel, valid at any distance from the surface (focal planes, PSF).
//! * totals: radiated power from the far field (Gauss-Legendre x uniform azimuth) and from the surface Poynting flux,
//!   directivity, gain, bistatic RCS, `(kx, ky)` maps, focal-plane intensity with Strehl ratio against the Airy reference,
//!   and a first-version planar-interface (Fresnel) projection.
//!
//! Every parallel loop computes independent outputs with a fixed sequential inner sum, so results are bit-identical for
//! any thread count.

#![allow(clippy::needless_range_loop)]

use femcore::fem_mixed::{
    facet_lagrange_shape, facet_rule_mixed, facet_vertices_to_cell_ref, lagrange_shape_into, LagrangeSpace,
};
use femcore::mesh::mixed::{cell_local_quad_faces, cell_local_tri_faces, FacetType, MixedDiscretisation, QUAD_EDGES};
use femcore::transfer::{SourceMesh, TransferIndex, TransferOptions};
use nyx_physics::eme_basis::{EmeFieldBasis, EmeFieldEvaluator};
use nyx_physics::{CellField, DrivenPortData, Error, FieldFrame, Mesh, SolveResult};
use serde_json::{json, Value};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::f64::consts::PI;
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub};

/// Vacuum permeability (H/m), the value the `ems` kernels use.
pub const MU0: f64 = 4.0 * PI * 1e-7;
/// Speed of light in vacuum (m/s).
pub const C0: f64 = 299_792_458.0;
/// Vacuum permittivity (F/m), `1 / (mu0 c0^2)`.
pub const EPS0: f64 = 1.0 / (MU0 * C0 * C0);

pub(crate) const AXIS_NAMES: [&str; 3] = ["x", "y", "z"];

// ------------------------------------------------------------------------------------------------ complex arithmetic

/// A complex number (the analysis crate has no complex dependency of its own).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct C64 {
    pub re: f64,
    pub im: f64,
}

impl C64 {
    pub const ZERO: C64 = C64 { re: 0.0, im: 0.0 };
    pub const fn new(re: f64, im: f64) -> C64 {
        C64 { re, im }
    }
    /// `exp(j phase)`.
    pub fn cis(phase: f64) -> C64 {
        let (s, c) = phase.sin_cos();
        C64 { re: c, im: s }
    }
    pub fn conj(self) -> C64 {
        C64 { re: self.re, im: -self.im }
    }
    pub fn norm_sqr(self) -> f64 {
        self.re * self.re + self.im * self.im
    }
    pub fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
    pub fn scale(self, s: f64) -> C64 {
        C64 { re: self.re * s, im: self.im * s }
    }
}

impl Add for C64 {
    type Output = C64;
    fn add(self, o: C64) -> C64 {
        C64 { re: self.re + o.re, im: self.im + o.im }
    }
}
impl Sub for C64 {
    type Output = C64;
    fn sub(self, o: C64) -> C64 {
        C64 { re: self.re - o.re, im: self.im - o.im }
    }
}
impl Mul for C64 {
    type Output = C64;
    fn mul(self, o: C64) -> C64 {
        C64 { re: self.re * o.re - self.im * o.im, im: self.re * o.im + self.im * o.re }
    }
}
impl Mul<f64> for C64 {
    type Output = C64;
    fn mul(self, s: f64) -> C64 {
        self.scale(s)
    }
}
impl Div for C64 {
    type Output = C64;
    fn div(self, o: C64) -> C64 {
        let d = o.norm_sqr();
        C64 { re: (self.re * o.re + self.im * o.im) / d, im: (self.im * o.re - self.re * o.im) / d }
    }
}
impl Neg for C64 {
    type Output = C64;
    fn neg(self) -> C64 {
        C64 { re: -self.re, im: -self.im }
    }
}
impl AddAssign for C64 {
    fn add_assign(&mut self, o: C64) {
        self.re += o.re;
        self.im += o.im;
    }
}

/// A complex Cartesian vector.
pub type CVec3 = [C64; 3];

pub(crate) fn rdot(a: [f64; 3], b: &CVec3) -> C64 {
    b[0] * a[0] + b[1] * a[1] + b[2] * a[2]
}
pub(crate) fn rcross(a: [f64; 3], b: &CVec3) -> CVec3 {
    [b[2] * a[1] - b[1] * a[2], b[0] * a[2] - b[2] * a[0], b[1] * a[0] - b[0] * a[1]]
}
pub(crate) fn ccross(a: &CVec3, b: &CVec3) -> CVec3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
pub(crate) fn cconj(a: &CVec3) -> CVec3 {
    [a[0].conj(), a[1].conj(), a[2].conj()]
}
pub(crate) fn cnorm2(a: &CVec3) -> f64 {
    a[0].norm_sqr() + a[1].norm_sqr() + a[2].norm_sqr()
}
pub(crate) fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub(crate) fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
pub(crate) fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
pub(crate) fn scale3(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}
pub(crate) fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}
pub(crate) fn unit3(a: [f64; 3]) -> Option<[f64; 3]> {
    let n = norm3(a);
    (n.is_finite() && n > 0.0).then(|| scale3(a, 1.0 / n))
}
/// Two unit vectors completing `p` to a right-handed orthonormal frame `(e1, e2, p)`.
pub(crate) fn frame_of(p: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let a = if p[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let e1 = unit3(sub3(a, scale3(p, dot3(a, p)))).unwrap_or([1.0, 0.0, 0.0]);
    (e1, cross3(p, e1))
}
/// The in-plane axes `(u, v)` of a plane normal to `axis`, with `e_u x e_v = e_axis`.
pub fn uv_axes(axis: usize) -> (usize, usize) {
    match axis {
        0 => (1, 2),
        1 => (2, 0),
        _ => (0, 1),
    }
}
fn unit_axis(axis: usize) -> [f64; 3] {
    let mut e = [0.0; 3];
    e[axis.min(2)] = 1.0;
    e
}

/// `f(0), .., f(n-1)` in order, computed on the shared `femcore::par` pool with fixed 64-item chunks.
/// Every output is computed by the same sequential code, so the result is bit-identical across thread counts.
pub(crate) fn par_map<R, F>(n: usize, threads: usize, f: F) -> Vec<R>
where
    R: Send + Default + Clone,
    F: Fn(usize) -> R + Sync,
{
    const CHUNK: usize = 64;
    if n == 0 {
        return Vec::new();
    }
    let indices: Vec<usize> = (0..n).collect();
    if threads <= 1 || n.div_ceil(CHUNK) < 2 {
        return indices.into_iter().map(f).collect();
    }
    femcore::par::map_chunks(&indices, CHUNK, |chunk| chunk.iter().map(|&i| f(i)).collect::<Vec<R>>())
        .into_iter()
        .flatten()
        .collect()
}

/// Gauss-Legendre nodes and weights on `[-1, 1]`, ascending.
pub fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    let n = n.max(1);
    let mut x = vec![0.0; n];
    let mut w = vec![0.0; n];
    for i in 0..n.div_ceil(2) {
        let mut z = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut pp = 1.0;
        for _ in 0..100 {
            let (mut p1, mut p2) = (1.0, 0.0);
            for j in 1..=n {
                let p3 = p2;
                p2 = p1;
                p1 = ((2 * j - 1) as f64 * z * p2 - (j - 1) as f64 * p3) / j as f64;
            }
            pp = n as f64 * (z * p1 - p2) / (z * z - 1.0);
            let z1 = z;
            z = z1 - p1 / pp;
            if (z - z1).abs() < 1e-15 {
                break;
            }
        }
        x[i] = -z;
        x[n - 1 - i] = z;
        let wi = 2.0 / ((1.0 - z * z) * pp * pp);
        w[i] = wi;
        w[n - 1 - i] = wi;
    }
    (x, w)
}

// ------------------------------------------------------------------------------------------------ medium

/// The homogeneous background medium the surface radiates into, at one frequency.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Medium {
    pub eps_r: f64,
    pub mu_r: f64,
    pub freq_hz: f64,
}

impl Medium {
    pub fn new(eps_r: f64, mu_r: f64, freq_hz: f64) -> Result<Medium, Error> {
        if !(eps_r.is_finite() && eps_r > 0.0 && mu_r.is_finite() && mu_r > 0.0 && freq_hz.is_finite() && freq_hz > 0.0)
        {
            return Err(Error::invalid(format!(
                "the background medium needs eps_r > 0, mu_r > 0 and freq_hz > 0 (got {eps_r}, {mu_r}, {freq_hz})"
            )));
        }
        Ok(Medium { eps_r, mu_r, freq_hz })
    }
    pub fn omega(&self) -> f64 {
        2.0 * PI * self.freq_hz
    }
    /// Refractive index `sqrt(eps_r mu_r)`.
    pub fn index(&self) -> f64 {
        (self.eps_r * self.mu_r).sqrt()
    }
    /// Vacuum wavenumber (1/m).
    pub fn k0(&self) -> f64 {
        self.omega() / C0
    }
    /// Wavenumber in the medium (1/m).
    pub fn k(&self) -> f64 {
        self.k0() * self.index()
    }
    /// Wave impedance of the medium (ohm).
    pub fn eta(&self) -> f64 {
        (MU0 * self.mu_r / (EPS0 * self.eps_r)).sqrt()
    }
    /// Wavelength in the medium (m).
    pub fn wavelength(&self) -> f64 {
        2.0 * PI / self.k()
    }
}

// ------------------------------------------------------------------------------------------------ field sampling

/// Which solution and which per-cell fields carry `E` and `H`.
#[derive(Clone, Debug, PartialEq)]
pub struct FieldSelection {
    pub solution: usize,
    pub e_names: [String; 3],
    pub h_names: [String; 3],
}

impl FieldSelection {
    /// `E{prefix}x .. H{prefix}z` of solution `solution` (`""` gives `Ex .. Hz`, `"s"` the scattered `Esx .. Hsz`).
    pub fn with_prefix(solution: usize, prefix: &str) -> FieldSelection {
        let n = |f: &str, c: &str| format!("{f}{prefix}{c}");
        FieldSelection {
            solution,
            e_names: [n("E", "x"), n("E", "y"), n("E", "z")],
            h_names: [n("H", "x"), n("H", "y"), n("H", "z")],
        }
    }

    /// Reads `solution`, `field_prefix`, `e_fields`, `h_fields` from analysis parameters.
    pub fn from_params(params: &Value) -> Result<FieldSelection, Error> {
        let solution = usize_param(params, "solution", 0)?;
        let prefix = match params.get("field_prefix") {
            None | Some(Value::Null) => "",
            Some(v) => v.as_str().ok_or_else(|| Error::invalid("params.field_prefix must be a string"))?,
        };
        let mut sel = FieldSelection::with_prefix(solution, prefix);
        for (key, slot) in [("e_fields", &mut sel.e_names), ("h_fields", &mut sel.h_names)] {
            if let Some(v) = params.get(key).filter(|v| !v.is_null()) {
                let names: Option<Vec<String>> =
                    v.as_array().map(|a| a.iter().filter_map(|s| s.as_str().map(str::to_string)).collect());
                match names {
                    Some(n) if n.len() == 3 => *slot = [n[0].clone(), n[1].clone(), n[2].clone()],
                    _ => return Err(Error::invalid(format!("params.{key} must be an array of three field names"))),
                }
            }
        }
        Ok(sel)
    }
}

enum SamplerSource<'a> {
    Cells { space: LagrangeSpace, nloc: usize, e: [&'a CellField; 3], h: Option<[&'a CellField; 3]> },
    EmeBasis { eval: EmeFieldEvaluator<'a> },
}

/// Interpolates the selected per-cell complex fields or analytical [`EmeFieldBasis`] at any point.
pub struct CellSampler<'a> {
    disc: MixedDiscretisation,
    source: SamplerSource<'a>,
    e_names: [String; 3],
    h_names: Vec<String>,
    value: Option<f64>,
}

impl<'a> CellSampler<'a> {
    /// The sampler of solution `sel.solution` of `result` on a 3D mesh; `H` is optional.
    pub fn new(mesh: &Mesh, result: &'a SolveResult, sel: &FieldSelection) -> Result<CellSampler<'a>, Error> {
        Self::new_impl(mesh, result, sel, false)
    }

    /// Sampler permitting 2D cross-section/planar results (`modes`, 2D `fdtd`) for [`crate::overlap_beam_with_params`].
    pub(crate) fn new_for_overlap(
        mesh: &Mesh,
        result: &'a SolveResult,
        sel: &FieldSelection,
    ) -> Result<CellSampler<'a>, Error> {
        Self::new_impl(mesh, result, sel, true)
    }

    fn new_impl(
        mesh: &Mesh,
        result: &'a SolveResult,
        sel: &FieldSelection,
        allow_2d: bool,
    ) -> Result<CellSampler<'a>, Error> {
        let basis_opt = (sel.solution == 0 && sel.e_names == ["Ex", "Ey", "Ez"])
            .then(|| result.extensions.as_ref().and_then(|ext| ext.eme_basis.as_ref()))
            .flatten();
        let dim_ok = if allow_2d {
            matches!(mesh.dim(), 2 | 3) || (result.dim == 3 && basis_opt.is_some())
        } else {
            mesh.dim() == 3 || (result.dim == 3 && basis_opt.is_some())
        };
        if !dim_ok {
            return Err(Error::Unsupported(if allow_2d {
                "the beam-overlap analysis needs a 2D or 3D result".into()
            } else {
                "the far-field analysis needs a 3D result".into()
            }));
        }
        let sol = result.solutions.get(sel.solution).ok_or_else(|| {
            Error::invalid(format!(
                "solution {} does not exist (the result has {})",
                sel.solution,
                result.solutions.len()
            ))
        })?;
        let names: Vec<&str> = sol.cell_fields.iter().map(|f| f.name.as_str()).collect();
        let find = |n: &str| sol.cell_fields.iter().find(|f| f.name == n);
        if find(&sel.e_names[0]).is_none() {
            if let Some(basis) = basis_opt {
                let eval = EmeFieldEvaluator::new(basis)?;
                let disc = if mesh.n_cells() > 0 && mesh.dim() == 3 {
                    crate::resolve_result_mixed(mesh, result)?
                } else {
                    MixedDiscretisation::empty(3)
                };
                return Ok(CellSampler {
                    disc,
                    source: SamplerSource::EmeBasis { eval },
                    e_names: sel.e_names.clone(),
                    h_names: sel.h_names.to_vec(),
                    value: sol.value,
                });
            }
        }
        let need = |n: &str| {
            find(n).ok_or_else(|| {
                Error::invalid(format!(
                    "solution {} has no per-cell field '{n}' (it has: {})",
                    sel.solution,
                    names.join(", ")
                ))
            })
        };
        let e = [need(&sel.e_names[0])?, need(&sel.e_names[1])?, need(&sel.e_names[2])?];
        let h = match (find(&sel.h_names[0]), find(&sel.h_names[1]), find(&sel.h_names[2])) {
            (Some(a), Some(b), Some(c)) => Some([a, b, c]),
            _ => None,
        };
        let disc = crate::resolve_result_mixed(mesh, result)?;
        let nloc = e[0].nloc;
        let space = crate::infer_cell_field_space(&disc, nloc)?;
        let want = disc.n_cells() * nloc;
        for f in e.iter().chain(h.iter().flatten()) {
            if f.nloc != nloc || f.re.len() != want || !(f.im.is_empty() || f.im.len() == want) {
                return Err(Error::invalid(format!(
                    "per-cell field '{}' does not match the mesh ({} cells x nloc {nloc} = {want} values, got {} with nloc {})",
                    f.name,
                    disc.n_cells(),
                    f.re.len(),
                    f.nloc
                )));
            }
        }
        let h_names = if h.is_some() { sel.h_names.to_vec() } else { Vec::new() };
        Ok(CellSampler {
            disc,
            source: SamplerSource::Cells { space, nloc, e, h },
            e_names: sel.e_names.clone(),
            h_names,
            value: sol.value,
        })
    }

    /// The discretised mesh the per-cell fields live on.
    pub fn disc(&self) -> &MixedDiscretisation {
        &self.disc
    }
    /// Bounding box `(min3, max3)` of the sampled volume (or [`EmeFieldBasis`] when `/mesh` is empty).
    pub fn bbox(&self) -> ([f64; 3], [f64; 3]) {
        if self.disc.n_cells() > 0 {
            return self.disc.bbox();
        }
        if let SamplerSource::EmeBasis { eval } = &self.source {
            if let Some(b) = eval.basis().bbox() {
                return b;
            }
        }
        self.disc.bbox()
    }
    fn scratch_nloc(&self) -> usize {
        match &self.source {
            SamplerSource::Cells { nloc, .. } => *nloc,
            SamplerSource::EmeBasis { .. } => 8,
        }
    }
    pub fn has_h(&self) -> bool {
        match &self.source {
            SamplerSource::Cells { h, .. } => h.is_some(),
            SamplerSource::EmeBasis { .. } => true,
        }
    }
    /// The real value of the solution (its frequency in Hz for a driven study).
    pub fn solution_value(&self) -> Option<f64> {
        self.value
    }
    /// The names of the E and H fields used.
    pub fn field_names(&self) -> (Vec<String>, Vec<String>) {
        (self.e_names.to_vec(), self.h_names.clone())
    }

    pub(crate) fn eval_in_cell_with_scratch(
        &self,
        cell: usize,
        xi: &[f64; 3],
        nf: &mut Vec<f64>,
        dxi: &mut Vec<[f64; 3]>,
    ) -> (CVec3, CVec3) {
        self.eval_with_scratch(cell, xi, nf, dxi)
    }

    pub(crate) fn scratch_cap(&self) -> usize {
        self.scratch_nloc()
    }

    /// `(E, H)` in cell `cell` at reference coordinates `xi` (H is zero when the result carries none).
    pub fn eval(&self, cell: usize, xi: &[f64; 3]) -> (CVec3, CVec3) {
        let cap = self.scratch_nloc();
        let mut nf = Vec::with_capacity(cap);
        let mut dxi = Vec::with_capacity(cap);
        self.eval_with_scratch(cell, xi, &mut nf, &mut dxi)
    }

    fn eval_with_scratch(
        &self,
        cell: usize,
        xi: &[f64; 3],
        nf: &mut Vec<f64>,
        dxi: &mut Vec<[f64; 3]>,
    ) -> (CVec3, CVec3) {
        match &self.source {
            SamplerSource::Cells { space, nloc, e, h } => {
                lagrange_shape_into(self.disc.cell_type(cell), *space, xi, nf, dxi);
                let base = cell * *nloc;
                let val = |f: &CellField| {
                    let mut z = C64::ZERO;
                    for (a, &na) in nf.iter().enumerate() {
                        let i = base + a;
                        z.re += na * f.re.get(i).copied().unwrap_or(0.0);
                        z.im += na * f.im.get(i).copied().unwrap_or(0.0);
                    }
                    z
                };
                let ev = [val(e[0]), val(e[1]), val(e[2])];
                let hv = match h {
                    Some(hf) => [val(hf[0]), val(hf[1]), val(hf[2])],
                    None => [C64::ZERO; 3],
                };
                (ev, hv)
            }
            SamplerSource::EmeBasis { eval } => {
                lagrange_shape_into(self.disc.cell_type(cell), LagrangeSpace::Order1, xi, nf, dxi);
                let v = self.disc.cell(cell);
                let mut x = [0.0; 3];
                for (a, &na) in nf.iter().enumerate() {
                    if let Some(&vi) = v.get(a) {
                        let p = self.vtx(vi);
                        for k in 0..3 {
                            x[k] += na * p[k];
                        }
                    }
                }
                match eval.eval_eh(x) {
                    Some((ev, hv)) => (
                        [C64::new(ev[0].re, ev[0].im), C64::new(ev[1].re, ev[1].im), C64::new(ev[2].re, ev[2].im)],
                        [C64::new(hv[0].re, hv[0].im), C64::new(hv[1].re, hv[1].im), C64::new(hv[2].re, hv[2].im)],
                    ),
                    None => ([C64::ZERO; 3], [C64::ZERO; 3]),
                }
            }
        }
    }

    fn vtx(&self, i: u32) -> [f64; 3] {
        self.disc.point3(i as usize)
    }
}

/// One quadrature point of the radiating surface: position, weight (m^2), unit normal (pointing to the radiation side)
/// and the fields there.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SurfaceSample {
    pub x: [f64; 3],
    pub w: f64,
    pub n: [f64; 3],
    pub e: CVec3,
    pub h: CVec3,
}

/// The surface the far field is computed from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Sampling {
    /// mesh faces on the surface when they cover it (within 0.1 %), otherwise the located grid
    Auto,
    /// mesh faces lying on the planes only
    Faces,
    /// a 2x2-Gauss grid of points located in the mesh
    Grid,
}

#[derive(Clone, Debug, PartialEq)]
pub enum SurfaceSpec {
    /// boundary facets carrying one of `labels`; the normal points out of the cells of `inside_domains` (or out of the
    /// mesh for exterior facets, or away from the surface centroid)
    Labels { labels: Vec<i32>, inside_domains: Vec<i32> },
    /// the boundary of the union of the cells of the domains `inside` (e.g. every non-absorbing domain)
    Domains { inside: Vec<i32> },
    /// the six faces of the axis-aligned box `[lo, hi]`, normals outward
    Box { lo: [f64; 3], hi: [f64; 3], sampling: Sampling, h: Option<f64> },
    /// one plane `x[axis] = position`, normal `normal_sign * e_axis`, over the rectangle `[lo, hi]` of its `(u, v)` axes
    /// (default: the mesh extent)
    Plane {
        axis: usize,
        position: f64,
        normal_sign: f64,
        lo: Option<[f64; 2]>,
        hi: Option<[f64; 2]>,
        sampling: Sampling,
        h: Option<f64>,
    },
}

/// The sampled surface.
#[derive(Clone, Debug, Default)]
pub struct SampledSurface {
    pub samples: Vec<SurfaceSample>,
    /// integrated area of the samples (m^2)
    pub area: f64,
    /// area the surface should have (box, plane), when known
    pub target_area: Option<f64>,
    /// `faces` or `grid`
    pub sampling: String,
    /// number of triangles or grid cells
    pub n_elements: usize,
    /// grid points that fell outside the mesh (left out)
    pub n_outside: usize,
    /// the plane normal of a planar aperture (the radiating half-space)
    pub half_space_normal: Option<[f64; 3]>,
}

/// Dunavant 7-point degree-5 triangle rule: barycentric point, weight (sum 1).
const TRI_Q: [([f64; 3], f64); 7] = [
    ([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0], 0.225),
    ([0.059715871789770, 0.470142064105115, 0.470142064105115], 0.132394152788506),
    ([0.470142064105115, 0.059715871789770, 0.470142064105115], 0.132394152788506),
    ([0.470142064105115, 0.470142064105115, 0.059715871789770], 0.132394152788506),
    ([0.797426985353087, 0.101286507323456, 0.101286507323456], 0.125939180544827),
    ([0.101286507323456, 0.797426985353087, 0.101286507323456], 0.125939180544827),
    ([0.101286507323456, 0.101286507323456, 0.797426985353087], 0.125939180544827),
];

const NONE: u32 = u32::MAX;

fn face_key(v: &[u32]) -> [u32; 4] {
    let mut k = [NONE; 4];
    k[..v.len()].copy_from_slice(v);
    k[..v.len()].sort_unstable();
    k
}

fn quad4_rule_deg5() -> &'static femcore::fem_mixed::MixedFacetRule {
    static RULE: std::sync::OnceLock<femcore::fem_mixed::MixedFacetRule> = std::sync::OnceLock::new();
    RULE.get_or_init(|| facet_rule_mixed(FacetType::Quad4, 5))
}

/// Cells sharing every 3D face (`NONE` for a missing second cell).
fn face_map(m: &MixedDiscretisation) -> HashMap<[u32; 4], [u32; 2]> {
    let mut map: HashMap<[u32; 4], [u32; 2]> = HashMap::with_capacity(m.n_cells() * 3);
    let mut push = |fv: &[u32], c: u32| {
        let e = map.entry(face_key(fv)).or_insert([NONE, NONE]);
        if e[0] == NONE {
            e[0] = c;
        } else if e[1] == NONE {
            e[1] = c;
        }
    };
    for c in 0..m.n_cells() {
        let ct = m.cell_type(c);
        let v = m.cell(c);
        for tf in cell_local_tri_faces(ct) {
            push(&[v[tf[0]], v[tf[1]], v[tf[2]]], c as u32);
        }
        for qf in cell_local_quad_faces(ct) {
            push(&[v[qf[0]], v[qf[1]], v[qf[2]], v[qf[3]]], c as u32);
        }
    }
    map
}

impl CellSampler<'_> {
    fn eval_face_fields_at(
        &self,
        verts: &[u32],
        cells: &[usize],
        uv: [f64; 2],
        nf: &mut Vec<f64>,
        dxi: &mut Vec<[f64; 3]>,
    ) -> (CVec3, CVec3) {
        let inv = 1.0 / (cells.len() as f64);
        let mut e = [C64::ZERO; 3];
        let mut h = [C64::ZERO; 3];
        for &c in cells {
            let Some(xi) = facet_vertices_to_cell_ref(&self.disc, c, verts, uv) else {
                continue;
            };
            let (ec, hc) = self.eval_with_scratch(c, &xi, nf, dxi);
            for k in 0..3 {
                e[k] += ec[k] * inv;
                h[k] += hc[k] * inv;
            }
        }
        (e, h)
    }

    /// Quadrature samples of face `verts` (`Tri3` or `Quad4`) with normal `n`, fields averaged over `cells`; returns the area.
    fn push_face(&self, out: &mut Vec<SurfaceSample>, verts: &[u32], cells: &[usize], n: [f64; 3]) -> f64 {
        let valid_cells: Vec<usize> = cells
            .iter()
            .copied()
            .filter(|&c| facet_vertices_to_cell_ref(&self.disc, c, verts, [0.0, 0.0]).is_some())
            .collect();
        if valid_cells.is_empty() {
            return 0.0;
        }
        let mut nf = Vec::with_capacity(self.scratch_nloc());
        let mut dxi = Vec::with_capacity(self.scratch_nloc());
        let mut area_acc = 0.0;

        if verts.len() == 3 {
            let p = [self.vtx(verts[0]), self.vtx(verts[1]), self.vtx(verts[2])];
            let flat_area = 0.5 * norm3(cross3(sub3(p[1], p[0]), sub3(p[2], p[0])));
            if flat_area <= 0.0 {
                return 0.0;
            }
            let e01 = self.disc.edge_index(verts[0], verts[1]).and_then(|eid| self.disc.edge_node(eid));
            let e02 = self.disc.edge_index(verts[0], verts[2]).and_then(|eid| self.disc.edge_node(eid));
            let e12 = self.disc.edge_index(verts[1], verts[2]).and_then(|eid| self.disc.edge_node(eid));
            let any_curved = e01.is_some() || e02.is_some() || e12.is_some();
            let cnodes = if any_curved {
                let mid = |opt: Option<[f64; 3]>, a: [f64; 3], b: [f64; 3]| {
                    opt.unwrap_or([0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])])
                };
                Some([p[0], p[1], p[2], mid(e01, p[0], p[1]), mid(e02, p[0], p[2]), mid(e12, p[1], p[2])])
            } else {
                None
            };

            for (lam, wq) in TRI_Q {
                let uv = [lam[1], lam[2]];
                let (x, area_q, n_q) = if let Some(nodes) = &cnodes {
                    let (phi, dphi) = facet_lagrange_shape(FacetType::Tri3, LagrangeSpace::Order2Serendipity, &uv);
                    let mut x = [0.0; 3];
                    let mut t0 = [0.0; 3];
                    let mut t1 = [0.0; 3];
                    for (a, node) in nodes.iter().enumerate() {
                        for k in 0..3 {
                            x[k] += phi[a] * node[k];
                            t0[k] += dphi[a][0] * node[k];
                            t1[k] += dphi[a][1] * node[k];
                        }
                    }
                    let nr = cross3(t0, t1);
                    let nl = norm3(nr);
                    if nl > 1e-30 {
                        let mut nq = [nr[0] / nl, nr[1] / nl, nr[2] / nl];
                        if dot3(nq, n) < 0.0 {
                            nq = scale3(nq, -1.0);
                        }
                        (x, 0.5 * nl, nq)
                    } else {
                        (x, flat_area, n)
                    }
                } else {
                    let mut x = [0.0; 3];
                    for i in 0..3 {
                        for k in 0..3 {
                            x[k] += lam[i] * p[i][k];
                        }
                    }
                    (x, flat_area, n)
                };
                let (e, h) = self.eval_face_fields_at(verts, &valid_cells, uv, &mut nf, &mut dxi);
                let w = wq * area_q;
                area_acc += w;
                out.push(SurfaceSample { x, w, n: n_q, e, h });
            }
            return area_acc;
        }

        if verts.len() == 4 {
            let p = [self.vtx(verts[0]), self.vtx(verts[1]), self.vtx(verts[2]), self.vtx(verts[3])];
            let flat_nr = cross3(sub3(p[2], p[0]), sub3(p[3], p[1]));
            let flat_norm = norm3(flat_nr);
            if flat_norm <= 0.0 {
                return 0.0;
            }
            let flat_area = 0.5 * flat_norm;
            let qf_id = self.disc.quad_face_index([verts[0], verts[1], verts[2], verts[3]]);
            let qfn = qf_id.and_then(|id| self.disc.quad_face_node(id));
            let emids = [
                self.disc.edge_index(verts[0], verts[1]).and_then(|e| self.disc.edge_node(e)),
                self.disc.edge_index(verts[1], verts[2]).and_then(|e| self.disc.edge_node(e)),
                self.disc.edge_index(verts[2], verts[3]).and_then(|e| self.disc.edge_node(e)),
                self.disc.edge_index(verts[3], verts[0]).and_then(|e| self.disc.edge_node(e)),
            ];
            let any_curved = qfn.is_some() || emids.iter().any(Option::is_some);
            let (f_space, qnodes) = if any_curved {
                let mut ns = p.to_vec();
                for (k, &(i, j)) in QUAD_EDGES.iter().enumerate() {
                    ns.push(emids[k].unwrap_or([
                        0.5 * (p[i][0] + p[j][0]),
                        0.5 * (p[i][1] + p[j][1]),
                        0.5 * (p[i][2] + p[j][2]),
                    ]));
                }
                if let Some(c) = qfn {
                    ns.push(c);
                    (LagrangeSpace::Order2Tensor, ns)
                } else {
                    (LagrangeSpace::Order2Serendipity, ns)
                }
            } else {
                (LagrangeSpace::Order1, p.to_vec())
            };

            let rule = quad4_rule_deg5();
            for (&uv, &wq) in rule.pts.iter().zip(&rule.w) {
                let (phi, dphi) = facet_lagrange_shape(FacetType::Quad4, f_space, &uv);
                let mut x = [0.0; 3];
                let mut t0 = [0.0; 3];
                let mut t1 = [0.0; 3];
                for (a, node) in qnodes.iter().enumerate() {
                    for k in 0..3 {
                        x[k] += phi[a] * node[k];
                        t0[k] += dphi[a][0] * node[k];
                        t1[k] += dphi[a][1] * node[k];
                    }
                }
                let nr = cross3(t0, t1);
                let ds = norm3(nr);
                let (ds_q, n_q) = if ds > 1e-30 {
                    let mut nq = [nr[0] / ds, nr[1] / ds, nr[2] / ds];
                    if dot3(nq, n) < 0.0 {
                        nq = scale3(nq, -1.0);
                    }
                    (ds, nq)
                } else {
                    (0.25 * flat_area, n)
                };
                let (e, h) = self.eval_face_fields_at(verts, &valid_cells, uv, &mut nf, &mut dxi);
                let w = wq * ds_q;
                area_acc += w;
                out.push(SurfaceSample { x, w, n: n_q, e, h });
            }
            return area_acc;
        }

        0.0
    }

    fn face_area_and_center(&self, verts: &[u32]) -> (f64, [f64; 3]) {
        if verts.len() == 3 {
            let p = [self.vtx(verts[0]), self.vtx(verts[1]), self.vtx(verts[2])];
            let a = 0.5 * norm3(cross3(sub3(p[1], p[0]), sub3(p[2], p[0])));
            let c = scale3(
                [p[0][0] + p[1][0] + p[2][0], p[0][1] + p[1][1] + p[2][1], p[0][2] + p[1][2] + p[2][2]],
                1.0 / 3.0,
            );
            (a, c)
        } else if verts.len() == 4 {
            let p = [self.vtx(verts[0]), self.vtx(verts[1]), self.vtx(verts[2]), self.vtx(verts[3])];
            let a = 0.5 * norm3(cross3(sub3(p[2], p[0]), sub3(p[3], p[1])));
            let c = scale3(
                [
                    p[0][0] + p[1][0] + p[2][0] + p[3][0],
                    p[0][1] + p[1][1] + p[2][1] + p[3][1],
                    p[0][2] + p[1][2] + p[2][2] + p[3][2],
                ],
                0.25,
            );
            (a, c)
        } else {
            (0.0, [0.0; 3])
        }
    }

    /// The unit normal of face `verts` (`Tri3` or `Quad4`) oriented so that it points away from `from`.
    fn oriented_normal(&self, verts: &[u32], from: [f64; 3]) -> [f64; 3] {
        let (n_raw, c) = if verts.len() == 3 {
            let p = [self.vtx(verts[0]), self.vtx(verts[1]), self.vtx(verts[2])];
            let n = unit3(cross3(sub3(p[1], p[0]), sub3(p[2], p[0]))).unwrap_or([0.0, 0.0, 1.0]);
            let c = scale3(
                [p[0][0] + p[1][0] + p[2][0], p[0][1] + p[1][1] + p[2][1], p[0][2] + p[1][2] + p[2][2]],
                1.0 / 3.0,
            );
            (n, c)
        } else {
            let p = [self.vtx(verts[0]), self.vtx(verts[1]), self.vtx(verts[2]), self.vtx(verts[3])];
            let n = unit3(cross3(sub3(p[2], p[0]), sub3(p[3], p[1]))).unwrap_or([0.0, 0.0, 1.0]);
            let c = scale3(
                [
                    p[0][0] + p[1][0] + p[2][0] + p[3][0],
                    p[0][1] + p[1][1] + p[2][1] + p[3][1],
                    p[0][2] + p[1][2] + p[2][2] + p[3][2],
                ],
                0.25,
            );
            (n, c)
        };
        if dot3(n_raw, sub3(c, from)) < 0.0 {
            scale3(n_raw, -1.0)
        } else {
            n_raw
        }
    }

    fn cell_centroid(&self, cell: usize) -> [f64; 3] {
        let v = self.disc.cell(cell);
        let mut cen = [0.0; 3];
        let inv = 1.0 / (v.len().max(1) as f64);
        for &vi in v {
            let p = self.vtx(vi);
            for k in 0..3 {
                cen[k] += p[k] * inv;
            }
        }
        cen
    }

    /// Mesh faces on the plane `x[axis] = pos` inside the rectangle `[lo, hi]` of `(u, v)`; returns (area, faces).
    #[allow(clippy::too_many_arguments)]
    fn plane_faces(
        &self,
        fm: &HashMap<[u32; 4], [u32; 2]>,
        axis: usize,
        pos: f64,
        lo: [f64; 2],
        hi: [f64; 2],
        n_sign: f64,
        tol: f64,
        out: &mut Vec<SurfaceSample>,
    ) -> (f64, usize) {
        let (iu, iv) = uv_axes(axis);
        let n = scale3(unit_axis(axis), n_sign);
        let mut seen: HashSet<[u32; 4]> = HashSet::new();
        let (mut area, mut count) = (0.0, 0);
        let mut check_face = |verts: &[u32]| {
            if verts.iter().any(|&vi| (self.vtx(vi)[axis] - pos).abs() > tol) {
                return;
            }
            let inv = 1.0 / (verts.len() as f64);
            let cu: f64 = verts.iter().map(|&vi| self.vtx(vi)[iu] * inv).sum();
            let cv: f64 = verts.iter().map(|&vi| self.vtx(vi)[iv] * inv).sum();
            if cu < lo[0] - tol || cu > hi[0] + tol || cv < lo[1] - tol || cv > hi[1] + tol {
                return;
            }
            let key = face_key(verts);
            if !seen.insert(key) {
                return;
            }
            let cells: Vec<usize> = fm
                .get(&key)
                .map(|e| e.iter().filter(|&&x| x != NONE).map(|&x| x as usize).collect())
                .unwrap_or_default();
            area += self.push_face(out, verts, &cells, n);
            count += 1;
        };
        for c in 0..self.disc.n_cells() {
            let ct = self.disc.cell_type(c);
            let v = self.disc.cell(c);
            for tf in cell_local_tri_faces(ct) {
                check_face(&[v[tf[0]], v[tf[1]], v[tf[2]]]);
            }
            for qf in cell_local_quad_faces(ct) {
                check_face(&[v[qf[0]], v[qf[1]], v[qf[2]], v[qf[3]]]);
            }
        }
        (area, count)
    }

    /// A 2x2-Gauss grid over the rectangle of a plane, points located in the mesh; returns (area, cells, outside).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn plane_grid(
        &self,
        loc: &Locator,
        axis: usize,
        pos: f64,
        lo: [f64; 2],
        hi: [f64; 2],
        nuv: [usize; 2],
        n_sign: f64,
        out: &mut Vec<SurfaceSample>,
    ) -> (f64, usize, usize) {
        let n = scale3(unit_axis(axis), n_sign);
        let pts = plane_grid_points(axis, pos, lo, hi, nuv);
        let mut outside = 0;
        let mut area = 0.0;
        let mut nf = Vec::with_capacity(self.scratch_nloc());
        let mut dxi = Vec::with_capacity(self.scratch_nloc());
        if let SamplerSource::EmeBasis { eval } = &self.source {
            for (x, w) in pts {
                match eval.eval_eh(x) {
                    Some((ev, hv)) => {
                        let e =
                            [C64::new(ev[0].re, ev[0].im), C64::new(ev[1].re, ev[1].im), C64::new(ev[2].re, ev[2].im)];
                        let h =
                            [C64::new(hv[0].re, hv[0].im), C64::new(hv[1].re, hv[1].im), C64::new(hv[2].re, hv[2].im)];
                        out.push(SurfaceSample { x, w, n, e, h });
                        area += w;
                    }
                    None => outside += 1,
                }
            }
            return (area, nuv[0] * nuv[1], outside);
        }
        for (x, w) in pts {
            match loc.locate(x) {
                Some((c, xi)) => {
                    let (e, h) = self.eval_with_scratch(c, &xi, &mut nf, &mut dxi);
                    out.push(SurfaceSample { x, w, n, e, h });
                    area += w;
                }
                None => outside += 1,
            }
        }
        (area, nuv[0] * nuv[1], outside)
    }

    /// A default grid spacing: half the mean edge length of the mesh (the P2 node spacing).
    pub(crate) fn default_h(&self) -> f64 {
        let edges = &self.disc.edges;
        if edges.is_empty() {
            if let SamplerSource::EmeBasis { eval } = &self.source {
                if let Some((lo, hi)) = eval.basis().bbox() {
                    return 0.05 * ((hi[0] - lo[0]).min(hi[2] - lo[2])).max(1e-9);
                }
            }
            return 1.0;
        }
        let mut s = 0.0;
        for &(a, b) in edges {
            s += norm3(sub3(self.vtx(a), self.vtx(b)));
        }
        0.5 * s / edges.len() as f64
    }
}

/// The 2x2-Gauss points `(x, weight)` of an `nu x nv` grid over the rectangle `[lo, hi]` of the plane `x[axis] = pos`.
pub fn plane_grid_points(axis: usize, pos: f64, lo: [f64; 2], hi: [f64; 2], nuv: [usize; 2]) -> Vec<([f64; 3], f64)> {
    let (iu, iv) = uv_axes(axis);
    let (nu, nv) = (nuv[0].max(1), nuv[1].max(1));
    let du = (hi[0] - lo[0]) / nu as f64;
    let dv = (hi[1] - lo[1]) / nv as f64;
    let g = 0.5 / 3f64.sqrt();
    let w = (du * dv).abs() / 4.0;
    let mut out = Vec::with_capacity(nu * nv * 4);
    for j in 0..nv {
        for gj in [-g, g] {
            let v = lo[1] + (j as f64 + 0.5 + gj) * dv;
            for i in 0..nu {
                for gi in [-g, g] {
                    let u = lo[0] + (i as f64 + 0.5 + gi) * du;
                    let mut x = [0.0; 3];
                    x[axis] = pos;
                    x[iu] = u;
                    x[iv] = v;
                    out.push((x, w));
                }
            }
        }
    }
    out
}

/// Point location in a 3D [`MixedDiscretisation`] via [`TransferIndex`].
pub(crate) struct Locator<'m> {
    index: Option<TransferIndex<'m>>,
}

impl<'m> Locator<'m> {
    pub(crate) fn new(m: &'m MixedDiscretisation) -> Locator<'m> {
        if m.n_cells() == 0 {
            return Locator { index: None };
        }
        let opts = TransferOptions { inside_tol: 1e-8, snap_rel: 0.0, ..Default::default() };
        Locator { index: TransferIndex::new(SourceMesh::Mixed(m), &BTreeMap::new(), opts).ok() }
    }

    /// The cell containing `x` and its reference coordinates `(xi, eta, zeta)`; `None` outside the mesh.
    pub(crate) fn locate(&self, x: [f64; 3]) -> Option<(usize, [f64; 3])> {
        let loc = self.index.as_ref()?.locate(&x, None)?;
        Some((loc.cell, [loc.coords[0], loc.coords[1], loc.coords[2]]))
    }
}

/// Samples the surface `spec` with the fields of `sampler`.
pub fn sample_surface(sampler: &CellSampler, spec: &SurfaceSpec) -> Result<SampledSurface, Error> {
    let disc = sampler.disc();
    let mut out = SampledSurface { sampling: "faces".into(), ..Default::default() };
    match spec {
        SurfaceSpec::Labels { labels, inside_domains } => {
            let fm = face_map(disc);
            let sel: HashSet<i32> = labels.iter().copied().collect();
            let inside: HashSet<i32> = inside_domains.iter().copied().collect();
            let facets: Vec<usize> = (0..disc.n_facets()).filter(|&f| sel.contains(&disc.facet_labels[f])).collect();
            if facets.is_empty() {
                return Err(Error::invalid(format!(
                    "no boundary facet carries the labels {labels:?} (the mesh has {:?})",
                    disc.boundary_labels()
                )));
            }
            let mut cen = [0.0; 3];
            let mut atot = 0.0;
            for &f in &facets {
                let (a, c) = sampler.face_area_and_center(disc.facet(f));
                for k in 0..3 {
                    cen[k] += a * c[k];
                }
                atot += a;
            }
            let cen = scale3(cen, 1.0 / atot.max(1e-300));
            for &f in &facets {
                let verts = disc.facet(f);
                let cells: Vec<usize> = fm
                    .get(&face_key(verts))
                    .map(|e| e.iter().filter(|&&x| x != NONE).map(|&x| x as usize).collect())
                    .unwrap_or_default();
                if cells.is_empty() {
                    return Err(Error::invalid(format!("boundary facet {f} is not a face of any cell")));
                }
                let in_cell = cells.iter().copied().find(|&c| inside.contains(&disc.cell_labels[c]));
                let reference = in_cell.or((cells.len() == 1).then_some(cells[0]));
                let n = match reference {
                    Some(c) => sampler.oriented_normal(verts, sampler.cell_centroid(c)),
                    None => sampler.oriented_normal(verts, cen),
                };
                out.area += sampler.push_face(&mut out.samples, verts, &cells, n);
                out.n_elements += 1;
            }
        }
        SurfaceSpec::Domains { inside } => {
            let fm = face_map(disc);
            let set: HashSet<i32> = inside.iter().copied().collect();
            for c in 0..disc.n_cells() {
                if !set.contains(&disc.cell_labels[c]) {
                    continue;
                }
                let ct = disc.cell_type(c);
                let v = disc.cell(c);
                let cen_c = sampler.cell_centroid(c);
                let mut check_domain_face = |verts: &[u32]| {
                    let on_surface = fm.get(&face_key(verts)).is_none_or(|e| {
                        e.iter().all(|&o| o == NONE || o as usize == c || !set.contains(&disc.cell_labels[o as usize]))
                    });
                    if on_surface {
                        let n = sampler.oriented_normal(verts, cen_c);
                        out.area += sampler.push_face(&mut out.samples, verts, &[c], n);
                        out.n_elements += 1;
                    }
                };
                for tf in cell_local_tri_faces(ct) {
                    check_domain_face(&[v[tf[0]], v[tf[1]], v[tf[2]]]);
                }
                for qf in cell_local_quad_faces(ct) {
                    check_domain_face(&[v[qf[0]], v[qf[1]], v[qf[2]], v[qf[3]]]);
                }
            }
            if out.samples.is_empty() {
                return Err(Error::invalid(format!("the domains {inside:?} have no boundary in the mesh")));
            }
        }
        SurfaceSpec::Box { lo, hi, sampling, h } => {
            if (0..3).any(|k| !lo[k].is_finite() || !hi[k].is_finite() || hi[k] <= lo[k]) {
                return Err(Error::invalid("surface box needs hi > lo on every axis"));
            }
            let ext = sub3(*hi, *lo);
            let target = 2.0 * (ext[0] * ext[1] + ext[1] * ext[2] + ext[2] * ext[0]);
            out.target_area = Some(target);
            let tol = 1e-8 * norm3(ext);
            let fm = if *sampling != Sampling::Grid && disc.n_cells() > 0 { face_map(disc) } else { HashMap::new() };
            let planes = |out: &mut SampledSurface, grid: Option<(&Locator, f64)>| {
                for axis in 0..3 {
                    let (iu, iv) = uv_axes(axis);
                    let (plo, phi) = ([lo[iu], lo[iv]], [hi[iu], hi[iv]]);
                    for (pos, sign) in [(lo[axis], -1.0), (hi[axis], 1.0)] {
                        match grid {
                            None => {
                                let (a, n) = sampler.plane_faces(&fm, axis, pos, plo, phi, sign, tol, &mut out.samples);
                                out.area += a;
                                out.n_elements += n;
                            }
                            Some((loc, hh)) => {
                                let nuv = [
                                    ((phi[0] - plo[0]) / hh).ceil() as usize,
                                    ((phi[1] - plo[1]) / hh).ceil() as usize,
                                ];
                                let (a, n, o) =
                                    sampler.plane_grid(loc, axis, pos, plo, phi, nuv, sign, &mut out.samples);
                                out.area += a;
                                out.n_elements += n;
                                out.n_outside += o;
                            }
                        }
                    }
                }
            };
            if *sampling != Sampling::Grid && disc.n_cells() > 0 {
                planes(&mut out, None);
            }
            let covered = (out.area - target).abs() <= 1e-3 * target;
            if *sampling == Sampling::Grid || (*sampling == Sampling::Auto && !covered) {
                out = SampledSurface { target_area: Some(target), sampling: "grid".into(), ..Default::default() };
                let loc = Locator::new(disc);
                let hh = h.unwrap_or_else(|| sampler.default_h()).max(1e-300);
                planes(&mut out, Some((&loc, hh)));
            }
        }
        SurfaceSpec::Plane { axis, position, normal_sign, lo, hi, sampling, h } => {
            let axis = (*axis).min(2);
            let (iu, iv) = uv_axes(axis);
            let (blo, bhi) = sampler.bbox();
            let plo = lo.unwrap_or([blo[iu], blo[iv]]);
            let phi = hi.unwrap_or([bhi[iu], bhi[iv]]);
            if !(phi[0] > plo[0] && phi[1] > plo[1]) {
                return Err(Error::invalid("surface plane needs hi > lo on both in-plane axes"));
            }
            let target = (phi[0] - plo[0]) * (phi[1] - plo[1]);
            let sign = if *normal_sign < 0.0 { -1.0 } else { 1.0 };
            out.target_area = Some(target);
            out.half_space_normal = Some(scale3(unit_axis(axis), sign));
            let tol = 1e-8 * norm3(sub3(bhi, blo));
            if *sampling != Sampling::Grid && disc.n_cells() > 0 {
                let (a, n) =
                    sampler.plane_faces(&face_map(disc), axis, *position, plo, phi, sign, tol, &mut out.samples);
                out.area = a;
                out.n_elements = n;
            }
            let covered = (out.area - target).abs() <= 1e-3 * target;
            if *sampling == Sampling::Grid || (*sampling == Sampling::Auto && !covered) {
                out.samples.clear();
                out.sampling = "grid".into();
                let loc = Locator::new(disc);
                let hh = h.unwrap_or_else(|| sampler.default_h()).max(1e-300);
                let nuv = [((phi[0] - plo[0]) / hh).ceil() as usize, ((phi[1] - plo[1]) / hh).ceil() as usize];
                let (a, n, o) = sampler.plane_grid(&loc, axis, *position, plo, phi, nuv, sign, &mut out.samples);
                out.area = a;
                out.n_elements = n;
                out.n_outside = o;
            }
        }
    }
    if out.samples.is_empty() {
        return Err(Error::invalid("the far-field surface has no quadrature point inside the mesh"));
    }
    Ok(out)
}

/// Time-averaged power through the samples, `1/2 Re sum w (E x H*) . n` (W).
pub fn surface_flux(samples: &[SurfaceSample]) -> f64 {
    let mut p = 0.0;
    for s in samples {
        let sv = ccross(&s.e, &cconj(&s.h));
        p += s.w * (sv[0].re * s.n[0] + sv[1].re * s.n[1] + sv[2].re * s.n[2]);
    }
    0.5 * p
}

// ------------------------------------------------------------------------------------------------ radiation

/// Which equivalent currents radiate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Equivalence {
    /// `J = n x H` and `M = -n x E` (Love; exact for a closed surface)
    Love,
    /// `2 M` only (PEC image of an infinite plane, radiating into the half-space of the normal)
    Magnetic,
    /// `2 J` only (PMC image of an infinite plane)
    Electric,
}

impl Equivalence {
    pub fn parse(s: &str) -> Result<Equivalence, Error> {
        match s {
            "love" => Ok(Equivalence::Love),
            "magnetic" => Ok(Equivalence::Magnetic),
            "electric" => Ok(Equivalence::Electric),
            _ => Err(Error::invalid(format!("equivalence '{s}' is not one of love, magnetic, electric"))),
        }
    }
    pub fn label(self) -> &'static str {
        match self {
            Equivalence::Love => "love",
            Equivalence::Magnetic => "magnetic",
            Equivalence::Electric => "electric",
        }
    }
}

/// Symmetry boundary wall type on a planar image plane.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SymmetryWall {
    Pec,
    Pmc,
}

/// Planar electromagnetic image symmetry specification (`x[axis] = position`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SymmetryPlane {
    pub axis: usize,
    pub position: f64,
    pub wall: SymmetryWall,
}

#[derive(Clone, Copy, Debug)]
struct Src {
    x: [f64; 3],
    j: CVec3,
    m: CVec3,
}

/// The equivalent surface currents of a sampled surface in a homogeneous medium, ready to radiate.
pub struct Radiator {
    k: f64,
    eta: f64,
    wmu: f64,
    weps: f64,
    srcs: Vec<Src>,
    half_space: Option<[f64; 3]>,
    threads: usize,
    min_r: f64,
}

impl Radiator {
    /// The radiator of `samples`; `half_space` limits the far field to the directions with `dir . n >= 0`.
    pub fn new(
        samples: &[SurfaceSample],
        medium: &Medium,
        equivalence: Equivalence,
        half_space: Option<[f64; 3]>,
        threads: usize,
    ) -> Radiator {
        let (fj, fm) = match equivalence {
            Equivalence::Love => (1.0, 1.0),
            Equivalence::Magnetic => (0.0, 2.0),
            Equivalence::Electric => (2.0, 0.0),
        };
        let srcs = samples
            .iter()
            .map(|s| {
                let j = rcross(s.n, &s.h);
                let m = rcross(s.n, &s.e);
                Src { x: s.x, j: j.map(|z| z * (fj * s.w)), m: m.map(|z| z * (-fm * s.w)) }
            })
            .collect();
        let k = medium.k();
        Radiator {
            k,
            eta: medium.eta(),
            wmu: medium.omega() * MU0 * medium.mu_r,
            weps: medium.omega() * EPS0 * medium.eps_r,
            srcs,
            half_space,
            threads: threads.max(1),
            min_r: 1e-9 * 2.0 * PI / k,
        }
    }

    /// Wavenumber of the medium.
    pub fn k(&self) -> f64 {
        self.k
    }
    /// Wave impedance of the medium.
    pub fn eta(&self) -> f64 {
        self.eta
    }

    /// Appends analytical mirror-image surface currents across `plane` for all existing sources.
    pub fn add_symmetry_plane(&mut self, plane: SymmetryPlane) {
        let axis = plane.axis.min(2);
        let pos = plane.position;
        let is_pec = plane.wall == SymmetryWall::Pec;
        let n_orig = self.srcs.len();
        self.srcs.reserve(n_orig);
        for i in 0..n_orig {
            let s = self.srcs[i];
            let mut x = s.x;
            x[axis] = 2.0 * pos - x[axis];
            let mut j = s.j;
            let mut m = s.m;
            if is_pec {
                for k in 0..3 {
                    if k != axis {
                        j[k] = -j[k];
                    } else {
                        m[k] = -m[k];
                    }
                }
            } else {
                for k in 0..3 {
                    if k == axis {
                        j[k] = -j[k];
                    } else {
                        m[k] = -m[k];
                    }
                }
            }
            self.srcs.push(Src { x, j, m });
        }
    }

    /// `r E(r^)` (V, Cartesian, the factor `exp(-j k r)` left out) in the unit direction `dir`.
    pub fn far(&self, dir: [f64; 3]) -> CVec3 {
        if let Some(n0) = self.half_space {
            if dot3(dir, n0) < 0.0 {
                return [C64::ZERO; 3];
            }
        }
        let mut n = [C64::ZERO; 3];
        let mut l = [C64::ZERO; 3];
        for s in &self.srcs {
            let ph = C64::cis(self.k * dot3(dir, s.x));
            for i in 0..3 {
                n[i] += s.j[i] * ph;
                l[i] += s.m[i] * ph;
            }
        }
        let rn = rdot(dir, &n);
        let rxl = rcross(dir, &l);
        let pref = C64::new(0.0, self.k / (4.0 * PI));
        let mut out = [C64::ZERO; 3];
        for i in 0..3 {
            let nperp = n[i] - rn * dir[i];
            out[i] = pref * (rxl[i] - nperp * self.eta);
        }
        out
    }

    /// `far` over many directions (parallel, order kept).
    pub fn far_many(&self, dirs: &[[f64; 3]]) -> Vec<CVec3> {
        par_map(dirs.len(), self.threads, |i| self.far(dirs[i]))
    }

    /// Radiation intensity `U = |r E|^2 / (2 eta)` (W/sr).
    pub fn intensity(&self, r_e: &CVec3) -> f64 {
        cnorm2(r_e) / (2.0 * self.eta)
    }

    /// `(E, H)` at the point `x` with the full dyadic kernel (any distance; `x` must not lie on the surface).
    pub fn near(&self, x: [f64; 3]) -> (CVec3, CVec3) {
        let k = self.k;
        let mut e = [C64::ZERO; 3];
        let mut h = [C64::ZERO; 3];
        let mjwmu = C64::new(0.0, -self.wmu);
        let mjweps = C64::new(0.0, -self.weps);
        for s in &self.srcs {
            let rv = sub3(x, s.x);
            let r = norm3(rv);
            if r < self.min_r {
                continue;
            }
            let rh = scale3(rv, 1.0 / r);
            let kr = k * r;
            let g = C64::cis(-kr) * (1.0 / (4.0 * PI * r));
            let a = C64::new(1.0 - 1.0 / (kr * kr), -1.0 / kr) * g;
            let b = C64::new(-1.0 + 3.0 / (kr * kr), 3.0 / kr) * g;
            let c = g * C64::new(1.0 / r, k);
            let rj = rdot(rh, &s.j);
            let rm = rdot(rh, &s.m);
            let rxm = rcross(rh, &s.m);
            let rxj = rcross(rh, &s.j);
            for i in 0..3 {
                let gj = a * s.j[i] + b * rj * rh[i];
                let gm = a * s.m[i] + b * rm * rh[i];
                e[i] += mjwmu * gj + c * rxm[i];
                h[i] += mjweps * gm - c * rxj[i];
            }
        }
        (e, h)
    }

    /// `near` at many points (parallel, order kept).
    pub fn near_many(&self, xs: &[[f64; 3]]) -> Vec<(CVec3, CVec3)> {
        par_map(xs.len(), self.threads, |i| self.near(xs[i]))
    }

    /// Radiated power (W): `U` integrated over the sphere (or the hemisphere around `pole`) with `n_theta` Gauss-Legendre
    /// nodes in `cos theta` and `n_phi` uniform azimuths.
    pub fn radiated_power(&self, pole: [f64; 3], hemisphere: bool, n_theta: usize, n_phi: usize) -> f64 {
        let pole = unit3(pole).unwrap_or([0.0, 0.0, 1.0]);
        let (e1, e2) = frame_of(pole);
        let (x, w) = gauss_legendre(n_theta);
        let n_phi = n_phi.max(1);
        let (mu, wmu): (Vec<f64>, Vec<f64>) = if hemisphere {
            (x.iter().map(|t| 0.5 * (t + 1.0)).collect(), w.iter().map(|t| 0.5 * t).collect())
        } else {
            (x, w)
        };
        let mut dirs = Vec::with_capacity(mu.len() * n_phi);
        for &m in &mu {
            let st = (1.0 - m * m).max(0.0).sqrt();
            for j in 0..n_phi {
                let (sp, cp) = (2.0 * PI * j as f64 / n_phi as f64).sin_cos();
                dirs.push([0, 1, 2].map(|k| st * (cp * e1[k] + sp * e2[k]) + m * pole[k]));
            }
        }
        let fields = self.far_many(&dirs);
        let dphi = 2.0 * PI / n_phi as f64;
        let mut p = 0.0;
        for (i, wi) in wmu.iter().enumerate() {
            for j in 0..n_phi {
                p += wi * dphi * self.intensity(&fields[i * n_phi + j]);
            }
        }
        p
    }
}

/// Spherical unit vectors `(r^, theta^, phi^)` of the global frame (pole `+z`).
pub fn spherical_frame(theta: f64, phi: f64) -> ([f64; 3], [f64; 3], [f64; 3]) {
    let (st, ct) = theta.sin_cos();
    let (sp, cp) = phi.sin_cos();
    ([st * cp, st * sp, ct], [ct * cp, ct * sp, -st], [-sp, cp, 0.0])
}

/// First zero of `J1` (the Airy first dark ring is at `AIRY_ZERO / (k0 NA)`).
pub const AIRY_ZERO: f64 = 3.8317059702075;

/// The Fresnel transmission of a far field into a second half-space (`stratified`, first version): the direction
/// `dir2` in medium 2 (index `n2`) is fed by the medium-1 direction with the same transverse wavevector; the s and p
/// components are scaled by `t_s`, `t_p` and the stationary-phase factor `k2 cos2 / (k1 cos1)`, with the phase of an
/// interface at `x[axis] = z0`. Directions fed by evanescent medium-1 waves give zero.
#[allow(clippy::too_many_arguments)]
pub fn transmit_far_field(
    rad: &Radiator,
    medium: &Medium,
    axis: usize,
    z0: f64,
    side: f64,
    eps2: f64,
    dir2: [f64; 3],
) -> CVec3 {
    let ea = scale3(unit_axis(axis), if side < 0.0 { -1.0 } else { 1.0 });
    let n1 = medium.index();
    let n2 = (eps2 * medium.mu_r).sqrt();
    let k0 = medium.k0();
    let c2 = dot3(dir2, ea);
    if c2 <= 0.0 {
        return [C64::ZERO; 3];
    }
    let t = sub3(dir2, scale3(ea, c2));
    let s2 = norm3(t);
    let s1 = n2 * s2 / n1;
    if s1 >= 1.0 {
        return [C64::ZERO; 3];
    }
    let c1 = (1.0 - s1 * s1).sqrt();
    let th = if s2 > 0.0 { scale3(t, 1.0 / s2) } else { frame_of(ea).0 };
    let dir1 = [0, 1, 2].map(|k| s1 * th[k] + c1 * ea[k]);
    let e1 = rad.far(dir1);
    let sh = unit3(cross3(dir1, ea)).unwrap_or(frame_of(ea).1);
    let p1 = cross3(dir1, sh);
    let p2 = cross3(dir2, sh);
    let es = rdot(sh, &e1);
    let ep = rdot(p1, &e1);
    let ts = 2.0 * n1 * c1 / (n1 * c1 + n2 * c2);
    let tp = 2.0 * n1 * c1 / (n2 * c1 + n1 * c2);
    let factor = (n2 * c2) / (n1 * c1);
    let zs = z0 * if side < 0.0 { -1.0 } else { 1.0 };
    let phase = C64::cis(-(k0 * n1 * c1 - k0 * n2 * c2) * zs) * factor;
    let mut out = [C64::ZERO; 3];
    for k in 0..3 {
        out[k] = (es * (ts * sh[k]) + ep * (tp * p2[k])) * phase;
    }
    out
}

// ------------------------------------------------------------------------------------------------ parameters

pub(crate) fn f64_param(p: &Value, key: &str, default: f64) -> Result<f64, Error> {
    Ok(opt_f64(p, key)?.unwrap_or(default))
}
pub(crate) fn opt_f64(p: &Value, key: &str) -> Result<Option<f64>, Error> {
    match p.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(v) => v
            .as_f64()
            .filter(|x| x.is_finite())
            .map(Some)
            .ok_or_else(|| Error::invalid(format!("params.{key} must be a finite number"))),
    }
}
pub(crate) fn usize_param(p: &Value, key: &str, default: usize) -> Result<usize, Error> {
    match p.get(key) {
        None | Some(Value::Null) => Ok(default),
        Some(v) => v
            .as_u64()
            .map(|x| x as usize)
            .ok_or_else(|| Error::invalid(format!("params.{key} must be a non-negative integer"))),
    }
}
fn f64_array(p: &Value, key: &str) -> Result<Option<Vec<f64>>, Error> {
    match p.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(v) => {
            let a = v.as_array().ok_or_else(|| Error::invalid(format!("params.{key} must be an array of numbers")))?;
            let out: Option<Vec<f64>> = a.iter().map(|x| x.as_f64().filter(|y| y.is_finite())).collect();
            out.map(Some).ok_or_else(|| Error::invalid(format!("params.{key} must be an array of finite numbers")))
        }
    }
}
pub(crate) fn vec3_param(p: &Value, key: &str) -> Result<Option<[f64; 3]>, Error> {
    match f64_array(p, key)? {
        None => Ok(None),
        Some(a) if a.len() == 3 => Ok(Some([a[0], a[1], a[2]])),
        Some(_) => Err(Error::invalid(format!("params.{key} must have three numbers"))),
    }
}
pub(crate) fn vec2_param(p: &Value, key: &str) -> Result<Option<[f64; 2]>, Error> {
    match f64_array(p, key)? {
        None => Ok(None),
        Some(a) if a.len() == 2 => Ok(Some([a[0], a[1]])),
        Some(_) => Err(Error::invalid(format!("params.{key} must have two numbers"))),
    }
}
pub(crate) fn axis_param(p: &Value, key: &str, default: usize) -> Result<usize, Error> {
    match p.get(key) {
        None | Some(Value::Null) => Ok(default),
        Some(Value::String(s)) => match s.as_str() {
            "x" => Ok(0),
            "y" => Ok(1),
            "z" => Ok(2),
            _ => Err(Error::invalid(format!("params.{key} must be x, y or z"))),
        },
        Some(v) => v
            .as_u64()
            .filter(|&a| a < 3)
            .map(|a| a as usize)
            .ok_or_else(|| Error::invalid(format!("params.{key} must be x, y or z"))),
    }
}
fn i32_list(p: &Value, key: &str) -> Result<Vec<i32>, Error> {
    match p.get(key) {
        None | Some(Value::Null) => Ok(vec![]),
        Some(v) => {
            let a = v.as_array().ok_or_else(|| Error::invalid(format!("params.{key} must be an array of integers")))?;
            a.iter()
                .map(|x| {
                    x.as_i64()
                        .map(|y| y as i32)
                        .ok_or_else(|| Error::invalid(format!("params.{key} must hold integers")))
                })
                .collect()
        }
    }
}
fn sampling_param(p: &Value) -> Result<Sampling, Error> {
    match p.get("sampling").and_then(Value::as_str) {
        None | Some("auto") => Ok(Sampling::Auto),
        Some("faces") => Ok(Sampling::Faces),
        Some("grid") => Ok(Sampling::Grid),
        Some(s) => Err(Error::invalid(format!("sampling '{s}' is not one of auto, faces, grid"))),
    }
}
/// `[min, max, n]` -> `n` points from `min` to `max` (one point `min` when `n == 1`).
fn range_param(p: &Value, key: &str) -> Result<Option<Vec<f64>>, Error> {
    match f64_array(p, key)? {
        None => Ok(None),
        Some(a) if a.len() == 3 && a[2] >= 1.0 => {
            let n = a[2] as usize;
            Ok(Some(linspace(a[0], a[1], n)))
        }
        Some(_) => Err(Error::invalid(format!("params.{key} must be [min, max, n] with n >= 1"))),
    }
}
fn linspace(a: f64, b: f64, n: usize) -> Vec<f64> {
    if n <= 1 {
        return vec![a];
    }
    (0..n).map(|i| a + (b - a) * i as f64 / (n - 1) as f64).collect()
}

/// The background medium of analysis parameters (`eps_r`, `mu_r`, `freq_hz`; the frequency defaults to the solution
/// value).
pub fn medium_from_params(params: &Value, solution_value: Option<f64>) -> Result<Medium, Error> {
    let f = match opt_f64(params, "freq_hz")? {
        Some(f) => f,
        None => solution_value
            .ok_or_else(|| Error::invalid("params.freq_hz is needed: the solution carries no frequency"))?,
    };
    Medium::new(f64_param(params, "eps_r", 1.0)?, f64_param(params, "mu_r", 1.0)?, f)
}

/// The surface of analysis parameters; without one, the boundary of the non-absorbing domains the result's frame
/// states.
pub fn surface_from_params(
    surface: Option<&Value>,
    result: &SolveResult,
    disc: &MixedDiscretisation,
) -> Result<SurfaceSpec, Error> {
    let s = match surface {
        None | Some(Value::Null) => {
            let outside = FieldFrame::of(result).map(|f| f.outside).unwrap_or_default();
            if outside.is_empty() {
                return Err(Error::invalid(
                    "params.surface is needed (no absorbing domains or radiation boundaries found; pass e.g. {\"kind\": \"box\", \"lo\": [x0,y0,z0], \"hi\": [x1,y1,z1]} or {\"kind\": \"labels\", \"labels\": [...]})",
                ));
            }
            let inside: Vec<i32> = disc.domain_labels().into_iter().filter(|d| !outside.contains(d)).collect();
            return Ok(SurfaceSpec::Domains { inside });
        }
        Some(s) => s,
    };
    let kind = s.get("kind").and_then(Value::as_str).unwrap_or("");
    if kind.is_empty() {
        if let Some(bx) = s.get("box").filter(|v| !v.is_null()) {
            return box_spec_from_value(bx);
        }
        if s.get("lo").or_else(|| s.get("min")).is_some() && s.get("hi").or_else(|| s.get("max")).is_some() {
            return box_spec_from_value(s);
        }
        if s.get("labels").is_some_and(Value::is_array) {
            return Ok(SurfaceSpec::Labels {
                labels: i32_list(s, "labels")?,
                inside_domains: i32_list(s, "inside_domains")?,
            });
        }
    }
    match kind {
        "labels" => {
            Ok(SurfaceSpec::Labels { labels: i32_list(s, "labels")?, inside_domains: i32_list(s, "inside_domains")? })
        }
        "domains" => Ok(SurfaceSpec::Domains { inside: i32_list(s, "inside")? }),
        "box" => Ok(SurfaceSpec::Box {
            lo: vec3_param(s, "lo")?.or(vec3_param(s, "min")?)
                .ok_or_else(|| Error::invalid("surface box needs lo (or min)"))?,
            hi: vec3_param(s, "hi")?.or(vec3_param(s, "max")?)
                .ok_or_else(|| Error::invalid("surface box needs hi (or max)"))?,
            sampling: sampling_param(s)?,
            h: opt_f64(s, "h")?,
        }),
        "plane" => Ok(SurfaceSpec::Plane {
            axis: axis_param(s, "axis", 2)?,
            position: f64_param(s, "position", 0.0)?,
            normal_sign: f64_param(s, "normal_sign", 1.0)?,
            lo: vec2_param(s, "lo")?,
            hi: vec2_param(s, "hi")?,
            sampling: sampling_param(s)?,
            h: opt_f64(s, "h")?,
        }),
        _ => Err(Error::invalid(format!(
            "surface kind '{kind}' is not one of labels, domains, box, plane (example: {{\"kind\": \"box\", \"lo\": [x0,y0,z0], \"hi\": [x1,y1,z1]}})"
        ))),
    }
}

fn surface_json(s: &SampledSurface, kind: &str) -> Value {
    json!({
        "kind": kind, "sampling": s.sampling, "n_samples": s.samples.len(), "n_elements": s.n_elements,
        "area_m2": s.area, "target_area_m2": s.target_area,
        "coverage": s.target_area.map(|t| s.area / t), "n_outside": s.n_outside
    })
}

fn kind_of(spec: &SurfaceSpec) -> &'static str {
    match spec {
        SurfaceSpec::Labels { .. } => "labels",
        SurfaceSpec::Domains { .. } => "domains",
        SurfaceSpec::Box { .. } => "box",
        SurfaceSpec::Plane { .. } => "plane",
    }
}

fn split(z: &[C64]) -> (Vec<f64>, Vec<f64>) {
    (z.iter().map(|c| c.re).collect(), z.iter().map(|c| c.im).collect())
}

fn rows(v: &[f64], ncol: usize) -> Vec<Vec<f64>> {
    v.chunks(ncol.max(1)).map(|r| r.to_vec()).collect()
}

/// Whether `result` carries 3D per-cell `E` fields or [`EmeFieldBasis`] (and so the far-field analysis applies).
pub fn farfield_applies(result: &SolveResult) -> bool {
    result.dim == 3
        && (EmeFieldBasis::of(result).is_some()
            || result.solutions.iter().any(|s| {
                s.cell_fields.iter().any(|f| f.name == "Ex" || f.name == "Esx")
                    && s.cell_fields.iter().any(|f| f.name.starts_with('H'))
            }))
}

fn box_spec_from_value(v: &Value) -> Result<SurfaceSpec, Error> {
    if let Some(arr) = v.as_array() {
        if arr.len() == 6 {
            let nums: Option<Vec<f64>> = arr.iter().map(|x| x.as_f64().filter(|y| y.is_finite())).collect();
            let nums = nums.ok_or_else(|| Error::invalid("params.box must hold 6 finite numbers"))?;
            return Ok(SurfaceSpec::Box {
                lo: [nums[0], nums[1], nums[2]],
                hi: [nums[3], nums[4], nums[5]],
                sampling: Sampling::Auto,
                h: None,
            });
        }
        if arr.len() == 2 {
            let parse3 = |item: &Value| -> Result<[f64; 3], Error> {
                let a = item.as_array().ok_or_else(|| Error::invalid("params.box must be [lo, hi]"))?;
                let n: Option<Vec<f64>> = a.iter().map(|x| x.as_f64().filter(|y| y.is_finite())).collect();
                match n {
                    Some(vals) if vals.len() == 3 => Ok([vals[0], vals[1], vals[2]]),
                    _ => Err(Error::invalid("params.box entries must each have 3 finite numbers")),
                }
            };
            return Ok(SurfaceSpec::Box {
                lo: parse3(&arr[0])?,
                hi: parse3(&arr[1])?,
                sampling: Sampling::Auto,
                h: None,
            });
        }
        return Err(Error::invalid("params.box array must be [lo, hi] or [xmin, ymin, zmin, xmax, ymax, zmax]"));
    }
    if v.is_object() {
        return Ok(SurfaceSpec::Box {
            lo: vec3_param(v, "lo")?
                .or(vec3_param(v, "min")?)
                .ok_or_else(|| Error::invalid("params.box needs lo (or min)"))?,
            hi: vec3_param(v, "hi")?
                .or(vec3_param(v, "max")?)
                .ok_or_else(|| Error::invalid("params.box needs hi (or max)"))?,
            sampling: sampling_param(v)?,
            h: opt_f64(v, "h")?,
        });
    }
    Err(Error::invalid("params.box must be an object {lo, hi, ...} or array"))
}

fn parse_sym_wall(s: &str) -> Option<SymmetryWall> {
    match s {
        "pec" | "odd" => Some(SymmetryWall::Pec),
        "pmc" | "even" => Some(SymmetryWall::Pmc),
        _ => None,
    }
}

fn parse_sym_axis(s: &str) -> Option<usize> {
    match s {
        "x" => Some(0),
        "y" => Some(1),
        "z" => Some(2),
        _ => None,
    }
}

fn parse_sym_str(s: &str, out: &mut Vec<SymmetryPlane>) -> Result<(), Error> {
    let low = s.trim().to_ascii_lowercase();
    if low.is_empty() || low == "none" {
        return Ok(());
    }
    let toks: Vec<&str> = low.split('_').filter(|t| !t.is_empty()).collect();
    let mut i = 0usize;
    while i < toks.len() {
        let (wall, axis) = if let (Some(w), Some(ax)) =
            (parse_sym_wall(toks[i]), toks.get(i + 1).and_then(|t| parse_sym_axis(t)))
        {
            i += 2;
            if let Some(suffix) = toks.get(i).and_then(|t| parse_sym_wall(t)) {
                let next_is_axis = toks.get(i + 1).and_then(|t| parse_sym_axis(t)).is_some();
                if !next_is_axis {
                    if suffix != w {
                        return Err(Error::invalid(format!("conflicting symmetry wall/parity suffix in '{s}'")));
                    }
                    i += 1;
                }
            }
            (w, ax)
        } else if let (Some(ax), Some(w)) = (parse_sym_axis(toks[i]), toks.get(i + 1).and_then(|t| parse_sym_wall(t))) {
            i += 2;
            (w, ax)
        } else {
            return Err(Error::invalid(format!(
                "invalid symmetry specification '{s}' (expected pec_x/pmc_y/pec_z/pec_x_pmc_z)"
            )));
        };
        if out.iter().any(|p| p.axis == axis) {
            return Err(Error::invalid(format!("duplicate symmetry axis '{}' in '{s}'", AXIS_NAMES[axis])));
        }
        out.push(SymmetryPlane { axis, position: 0.0, wall });
    }
    Ok(())
}

fn parse_sym_obj(v: &Value, out: &mut Vec<SymmetryPlane>) -> Result<(), Error> {
    if v.get("axis").is_none_or(Value::is_null) {
        return Err(Error::invalid("symmetry object requires 'axis' ('x', 'y', or 'z')"));
    }
    let axis = axis_param(v, "axis", 2)?;
    let position = match opt_f64(v, "plane")? {
        Some(p) => p,
        None => f64_param(v, "position", 0.0)?,
    };
    let wall_str =
        v.get("wall").or_else(|| v.get("parity")).and_then(Value::as_str).ok_or_else(|| {
            Error::invalid("symmetry object requires 'wall' ('pec'|'pmc') or 'parity' ('even'|'odd')")
        })?;
    let wall = parse_sym_wall(&wall_str.trim().to_ascii_lowercase())
        .ok_or_else(|| Error::invalid(format!("symmetry wall '{wall_str}' must be 'pec', 'pmc', 'even', or 'odd'")))?;
    if out.iter().any(|p| p.axis == axis) {
        return Err(Error::invalid(format!("duplicate symmetry axis '{}'", AXIS_NAMES[axis])));
    }
    out.push(SymmetryPlane { axis, position, wall });
    Ok(())
}

fn parse_symmetry_planes(params: &Value) -> Result<Vec<SymmetryPlane>, Error> {
    let mut out = Vec::new();
    match params.get("symmetry") {
        None | Some(Value::Null) => {}
        Some(Value::String(s)) => parse_sym_str(s, &mut out)?,
        Some(v @ Value::Object(_)) => parse_sym_obj(v, &mut out)?,
        Some(Value::Array(arr)) => {
            for item in arr {
                match item {
                    Value::String(s) => parse_sym_str(s, &mut out)?,
                    v @ Value::Object(_) => parse_sym_obj(v, &mut out)?,
                    _ => {
                        return Err(Error::invalid(
                            "params.symmetry array items must be strings or {axis, plane, wall} objects",
                        ))
                    }
                }
            }
        }
        _ => return Err(Error::invalid("params.symmetry must be a string, {axis, plane, wall} object, or array")),
    }
    Ok(out)
}

fn driven_port_power(dpd: &DrivenPortData, port_index: usize, freq_hz: f64) -> Result<(f64, f64, f64), Error> {
    if dpd.freqs_hz.is_empty() || dpd.s_matrix.len() != dpd.freqs_hz.len() {
        return Err(Error::invalid("DrivenPortData has empty or mismatched frequency/S-matrix arrays"));
    }
    if port_index >= dpd.ports.len() {
        return Err(Error::invalid(format!(
            "port_index {port_index} is out of bounds for {} port(s) {:?}",
            dpd.ports.len(),
            dpd.ports
        )));
    }
    let f_idx = dpd
        .freqs_hz
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| (*a - freq_hz).abs().total_cmp(&(*b - freq_hz).abs()))
        .map(|(i, _)| i)
        .unwrap_or(0);
    let s_mat = &dpd.s_matrix[f_idx];
    let sum_s2: f64 = s_mat.iter().filter_map(|row| row.get(port_index)).map(|c| c[0] * c[0] + c[1] * c[1]).sum();
    let p_inc_w = 1.0_f64;
    let p_acc_w = (1.0 - sum_s2).max(1.0e-30);
    let mismatch = (1.0 - sum_s2).clamp(0.0, 1.0);
    Ok((p_inc_w, p_acc_w, mismatch))
}

fn eval_phi_cut_json(rad: &Radiator, theta_deg: &[f64], phi_c_deg: f64, p_ff: f64, radius_m: Option<f64>) -> Value {
    let phi_rad = phi_c_deg.to_radians();
    let mut dirs = Vec::with_capacity(theta_deg.len());
    let mut frames = Vec::with_capacity(theta_deg.len());
    for &t in theta_deg {
        let f = spherical_frame(t.to_radians(), phi_rad);
        dirs.push(f.0);
        frames.push(f);
    }
    let re_far = rad.far_many(&dirs);
    let d_dbi: Vec<f64> = re_far
        .iter()
        .map(|e| {
            let dir_val = if p_ff > 0.0 { 4.0 * PI * rad.intensity(e) / p_ff } else { 0.0 };
            10.0 * dir_val.max(1.0e-30).log10()
        })
        .collect();
    let e_vecs: Vec<CVec3> = if let Some(r) = radius_m {
        let pts: Vec<[f64; 3]> = dirs.iter().map(|&d| scale3(d, r)).collect();
        rad.near_many(&pts).into_iter().map(|(e, _)| e).collect()
    } else {
        re_far
    };
    let e_th: Vec<C64> = e_vecs.iter().zip(&frames).map(|(e, f)| rdot(f.1, e)).collect();
    let e_ph: Vec<C64> = e_vecs.iter().zip(&frames).map(|(e, f)| rdot(f.2, e)).collect();
    let e_th_mag: Vec<f64> = e_th.iter().map(|z| z.abs()).collect();
    let e_ph_mag: Vec<f64> = e_ph.iter().map(|z| z.abs()).collect();
    let (e_th_re, e_th_im) = split(&e_th);
    let (e_ph_re, e_ph_im) = split(&e_ph);
    json!({
        "phi_deg": phi_c_deg,
        "theta_deg": theta_deg,
        "e_theta": e_th_mag,
        "e_phi": e_ph_mag,
        "e_theta_re": e_th_re,
        "e_theta_im": e_th_im,
        "e_phi_re": e_ph_re,
        "e_phi_im": e_ph_im,
        "directivity_dbi": d_dbi,
    })
}

/// The far-field analysis with JSON parameters (see [`FarFieldAnalysis`]).
pub fn farfield_with_params(mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
    let sel = FieldSelection::from_params(params)?;
    let sampler = CellSampler::new(mesh, result, &sel)?;
    let max_t = femcore::par::threads();
    let threads = usize_param(params, "threads", max_t)?.clamp(1, max_t);
    let medium = medium_from_params(params, sampler.solution_value())?;
    let surface_param = params.get("surface").filter(|v| !v.is_null());
    let spec = if let Some(sp) = surface_param {
        surface_from_params(Some(sp), result, sampler.disc())?
    } else if let Some(bx) = params.get("box").filter(|v| !v.is_null()) {
        box_spec_from_value(bx)?
    } else {
        surface_from_params(None, result, sampler.disc())?
    };
    let eq = match params.get("equivalence").and_then(Value::as_str) {
        Some(s) => Equivalence::parse(s)?,
        None if matches!(spec, SurfaceSpec::Plane { .. }) => Equivalence::Magnetic,
        None => Equivalence::Love,
    };
    if eq != Equivalence::Magnetic && !sampler.has_h() {
        return Err(Error::invalid(format!(
            "the {} equivalence needs the H fields {:?}; use equivalence \"magnetic\" on a plane without them",
            eq.label(),
            sel.h_names
        )));
    }
    let radius_m = match opt_f64(params, "radius_m")? {
        Some(r) => {
            if r <= 0.0 {
                return Err(Error::invalid(format!("params.radius_m must be positive, got {r}")));
            }
            Some(r)
        }
        None => None,
    };
    let sym_planes = parse_symmetry_planes(params)?;
    let sym_mult = (1usize << sym_planes.len()) as f64;
    let use_port_power = match params.get("use_port_power") {
        None | Some(Value::Null) => false,
        Some(Value::Bool(b)) => *b,
        _ => return Err(Error::invalid("params.use_port_power must be a boolean")),
    };
    let port_index = usize_param(params, "port_index", 0)?;

    let cut_mode = match params.get("cut") {
        None | Some(Value::Null) => None,
        Some(Value::String(s)) => match s.trim().to_ascii_lowercase().as_str() {
            "e_plane" | "e" => Some((true, false, None)),
            "h_plane" | "h" => Some((false, true, None)),
            "both" => Some((true, true, None)),
            other => {
                return Err(Error::invalid(format!(
                    "params.cut '{other}' must be 'e_plane', 'h_plane', 'both', or a finite phi angle in deg"
                )));
            }
        },
        Some(v) => {
            let phi = v
                .as_f64()
                .filter(|x| x.is_finite())
                .ok_or_else(|| Error::invalid("params.cut must be 'e_plane', 'h_plane', 'both', or a number"))?;
            Some((false, false, Some(phi)))
        }
    };
    let phi_cut_opt = opt_f64(params, "phi_cut_deg")?;

    let mut surf = sample_surface(&sampler, &spec)?;
    if !sym_planes.is_empty() {
        let (blo, bhi) = sampler.bbox();
        let ext = norm3(sub3(bhi, blo)).max(1.0e-12);
        let sym_tol = 1.0e-6 * ext;
        surf.samples.retain(|s| {
            !sym_planes.iter().any(|sp| (s.x[sp.axis] - sp.position).abs() <= sym_tol && s.n[sp.axis].abs() > 0.99)
        });
        if surf.samples.is_empty() {
            return Err(Error::invalid("far-field surface has no samples outside the symmetry plane(s)"));
        }
        surf.area = surf.samples.iter().map(|s| s.w).sum();
    }

    let half = if eq == Equivalence::Love { None } else { surf.half_space_normal };
    let mut rad = Radiator::new(&surf.samples, &medium, eq, half, threads);
    for &sp in &sym_planes {
        rad.add_symmetry_plane(sp);
    }
    let p_flux = sym_mult * surface_flux(&surf.samples);
    let pq = params.get("power_quadrature").cloned().unwrap_or(Value::Null);
    let (pole, hemi) = match half {
        Some(n) => (n, true),
        None => ([0.0, 0.0, 1.0], false),
    };
    let p_ff =
        rad.radiated_power(pole, hemi, usize_param(&pq, "n_theta", 48)?.max(2), usize_param(&pq, "n_phi", 96)?.max(4));

    // angular grid
    let theta_deg = match f64_array(params, "theta_deg")? {
        Some(t) => t,
        None => linspace(0.0, 180.0, usize_param(params, "n_theta", 37)?.max(1)),
    };
    let phi_deg = match f64_array(params, "phi_deg")? {
        Some(p) => p,
        None => {
            let n = usize_param(params, "n_phi", 72)?.max(1);
            (0..n).map(|j| 360.0 * j as f64 / n as f64).collect()
        }
    };
    let (nt, np) = (theta_deg.len(), phi_deg.len());
    let mut dirs = Vec::with_capacity(nt * np);
    let mut frames = Vec::with_capacity(nt * np);
    for &t in &theta_deg {
        for &p in &phi_deg {
            let f = spherical_frame(t.to_radians(), p.to_radians());
            dirs.push(f.0);
            frames.push(f);
        }
    }
    let re = rad.far_many(&dirs);
    let u: Vec<f64> = re.iter().map(|e| rad.intensity(e)).collect();
    let e_th: Vec<C64> = re.iter().zip(&frames).map(|(e, f)| rdot(f.1, e)).collect();
    let e_ph: Vec<C64> = re.iter().zip(&frames).map(|(e, f)| rdot(f.2, e)).collect();
    let d: Vec<f64> = u.iter().map(|x| if p_ff > 0.0 { 4.0 * PI * x / p_ff } else { 0.0 }).collect();
    let (imax, dmax) =
        d.iter().copied().enumerate().fold((0, f64::NEG_INFINITY), |a, (i, x)| if x > a.1 { (i, x) } else { a });
    let (eth_re, eth_im) = split(&e_th);
    let (eph_re, eph_im) = split(&e_ph);
    let (imax_re, re_max_v) = re
        .iter()
        .map(|e| cnorm2(e).sqrt())
        .enumerate()
        .fold((0, f64::NEG_INFINITY), |a, (i, x)| if x > a.1 { (i, x) } else { a });

    let (en, hn) = sampler.field_names();
    let outside = FieldFrame::of(result).map(|f| f.outside).unwrap_or_default();
    let domain_names = crate::mode_volume::parse_domain_names(params);
    let domain_props = crate::mode_volume::parse_domain_props(params, &domain_names, &outside);
    let mut u_elec = 0.0_f64;
    let mut u_mag = 0.0_f64;
    if let SamplerSource::Cells { space, nloc, e, h } = &sampler.source {
        let nloc = *nloc;
        crate::mode_volume::for_each_vol_quad_point(sampler.disc(), *space, false, |ci, sh, wt, _pt| {
            let dom = sampler.disc().cell_labels[ci];
            let (eps_r, skipped) =
                domain_props.get(&dom).map_or((medium.eps_r, outside.contains(&dom)), |p| (p.eps_r, p.is_pml));
            if skipped {
                return;
            }
            let e2 = crate::mode_volume::eval_e_norm_sq(*e, ci * nloc, sh);
            u_elec += 0.25 * EPS0 * eps_r * e2 * wt;
            if let Some(h) = *h {
                let h2 = crate::mode_volume::eval_e_norm_sq(h, ci * nloc, sh);
                u_mag += 0.25 * MU0 * medium.mu_r * h2 * wt;
            }
        })?;
    }
    let u_stored_j = sym_mult * if sampler.has_h() { u_elec + u_mag } else { 2.0 * u_elec };
    let omega_rad_s = 2.0 * PI * medium.freq_hz;
    let q_rad_farfield = (u_stored_j > 0.0 && p_ff > 0.0).then_some(omega_rad_s * u_stored_j / p_ff);
    let q_rad_flux = (u_stored_j > 0.0 && p_flux > 0.0).then_some(omega_rad_s * u_stored_j / p_flux);
    let np_safe = np.max(1);
    let mut out = json!({
        "analysis": "farfield",
        "solution": sel.solution, "e_fields": en, "h_fields": hn,
        "freq_hz": medium.freq_hz, "eps_r": medium.eps_r, "mu_r": medium.mu_r,
        "wavelength_m": medium.wavelength(), "k_per_m": medium.k(), "eta_ohm": medium.eta(),
        "equivalence": eq.label(), "surface": surface_json(&surf, kind_of(&spec)),
        "P_rad_farfield_w": p_ff, "P_rad_flux_w": p_flux,
        "U_stored_j": u_stored_j, "Q_rad_farfield": q_rad_farfield, "Q_rad_flux": q_rad_flux,
        "power_balance_rel": if p_flux != 0.0 { (p_ff - p_flux).abs() / p_flux.abs() } else { f64::NAN },
        "D_max": dmax, "D_max_dbi": 10.0 * dmax.log10(),
        "D_max_theta_deg": theta_deg.get(imax / np_safe), "D_max_phi_deg": phi_deg.get(imax % np_safe),
        "rE_max_v": re_max_v,
        "E_max_theta_deg": theta_deg.get(imax_re / np_safe), "E_max_phi_deg": phi_deg.get(imax_re % np_safe),
        "theta_deg": theta_deg, "phi_deg": phi_deg,
        "U_w_per_sr": rows(&u, np), "directivity": rows(&d, np),
        "r_e_theta_re": rows(&eth_re, np), "r_e_theta_im": rows(&eth_im, np),
        "r_e_phi_re": rows(&eph_re, np), "r_e_phi_im": rows(&eph_im, np),
        "note": "far fields are r*E in volts with exp(-j k r) left out; exp(+j w t) convention"
    });
    let o = out.as_object_mut().ok_or_else(|| Error::invalid("internal: report is not an object"))?;
    if !sym_planes.is_empty() {
        o.insert("symmetry_multiplier".into(), json!(sym_mult));
    }
    if let Some(r) = radius_m {
        let pts: Vec<[f64; 3]> = dirs.iter().map(|&d_dir| scale3(d_dir, r)).collect();
        let near_eh = rad.near_many(&pts);
        let near_eth: Vec<C64> = near_eh.iter().zip(&frames).map(|((e, _), f)| rdot(f.1, e)).collect();
        let near_eph: Vec<C64> = near_eh.iter().zip(&frames).map(|((e, _), f)| rdot(f.2, e)).collect();
        let (neth_re, neth_im) = split(&near_eth);
        let (neph_re, neph_im) = split(&near_eph);
        let (imax_e, e_max_v_per_m) = near_eh
            .iter()
            .map(|(e, _)| cnorm2(e).sqrt())
            .enumerate()
            .fold((0, f64::NEG_INFINITY), |a, (i, x)| if x > a.1 { (i, x) } else { a });
        o.insert("radius_m".into(), json!(r));
        o.insert("E_max_v_per_m".into(), json!(e_max_v_per_m));
        o.insert("E_max_theta_deg".into(), json!(theta_deg.get(imax_e / np_safe)));
        o.insert("E_max_phi_deg".into(), json!(phi_deg.get(imax_e % np_safe)));
        o.insert("e_theta_re".into(), json!(rows(&neth_re, np)));
        o.insert("e_theta_im".into(), json!(rows(&neth_im, np)));
        o.insert("e_phi_re".into(), json!(rows(&neph_re, np)));
        o.insert("e_phi_im".into(), json!(rows(&neph_im, np)));
    }

    let pin_override = opt_f64(params, "input_power_w")?;
    let dpd_opt = DrivenPortData::of(result);
    if use_port_power {
        let dpd = dpd_opt
            .as_ref()
            .ok_or_else(|| Error::invalid("params.use_port_power requires DrivenPortData on the SolveResult"))?;
        let (p_inc_w, p_acc_w, mismatch) = driven_port_power(dpd, port_index, medium.freq_hz)?;
        let p_for_gain = match pin_override {
            Some(pin) if pin > 0.0 => pin,
            Some(_) => return Err(Error::invalid("params.input_power_w must be positive")),
            None => p_acc_w,
        };
        let g: Vec<f64> = u.iter().map(|x| 4.0 * PI * x / p_for_gain).collect();
        let gmax = g.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let rg: Vec<f64> = if pin_override.is_some() {
            g.iter().map(|&gv| gv * mismatch).collect()
        } else {
            u.iter().map(|x| 4.0 * PI * x / p_inc_w).collect()
        };
        let rgmax = rg.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        o.insert("input_power_w".into(), json!(p_for_gain));
        o.insert("incident_power_w".into(), json!(p_inc_w));
        o.insert("accepted_power_w".into(), json!(p_acc_w));
        o.insert("gain".into(), json!(rows(&g, np)));
        o.insert("G_max".into(), json!(gmax));
        o.insert("G_max_dbi".into(), json!(10.0 * gmax.max(1.0e-30).log10()));
        o.insert("radiation_efficiency".into(), json!(p_ff / p_for_gain));
        o.insert("realized_gain".into(), json!(rows(&rg, np)));
        o.insert("G_realized_max".into(), json!(rgmax));
        o.insert("G_realized_max_dbi".into(), json!(10.0 * rgmax.max(1.0e-30).log10()));
    } else if let Some(pin) = pin_override {
        if pin > 0.0 {
            let g: Vec<f64> = u.iter().map(|x| 4.0 * PI * x / pin).collect();
            let gmax = g.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            o.insert("gain".into(), json!(rows(&g, np)));
            o.insert("G_max".into(), json!(gmax));
            o.insert("G_max_dbi".into(), json!(10.0 * gmax.log10()));
            o.insert("radiation_efficiency".into(), json!(p_ff / pin));
            if let Some(ref dpd) = dpd_opt {
                if let Ok((_, _, mismatch)) = driven_port_power(dpd, port_index, medium.freq_hz) {
                    let rg: Vec<f64> = g.iter().map(|&gv| gv * mismatch).collect();
                    let rgmax = rg.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                    o.insert("realized_gain".into(), json!(rows(&rg, np)));
                    o.insert("G_realized_max".into(), json!(rgmax));
                    o.insert("G_realized_max_dbi".into(), json!(10.0 * rgmax.max(1.0e-30).log10()));
                }
            }
        }
    }

    if cut_mode.is_some() || phi_cut_opt.is_some() {
        let (want_e, want_h, cut_phi_opt) = cut_mode.unwrap_or((false, false, None));
        let explicit_phi = phi_cut_opt.or(cut_phi_opt);
        let r_pk = dirs.get(imax).copied().unwrap_or([0.0, 0.0, 1.0]);
        let sin_th = (r_pk[0] * r_pk[0] + r_pk[1] * r_pk[1]).sqrt();
        let (phi_e_deg, phi_h_deg) = if sin_th < 1.0e-3 {
            let e_pk = re.get(imax).copied().unwrap_or([C64::ZERO; 3]);
            let a = e_pk[0].norm_sqr() - e_pk[1].norm_sqr();
            let b = 2.0 * (e_pk[0].re * e_pk[1].re + e_pk[0].im * e_pk[1].im);
            let mut pe = if a == 0.0 && b == 0.0 { 0.0 } else { 0.5 * b.atan2(a).to_degrees() };
            pe = ((pe % 180.0) + 180.0) % 180.0;
            if pe.abs() < 1.0e-12 || (pe - 180.0).abs() < 1.0e-12 {
                pe = 0.0;
            }
            (pe, (pe + 90.0) % 360.0)
        } else {
            let phi_pk = phi_deg.get(imax % np_safe).copied().unwrap_or(0.0);
            let phi_pk = ((phi_pk % 360.0) + 360.0) % 360.0;
            let eth_pk = e_th.get(imax).map_or(0.0, |z| z.abs());
            let eph_pk = e_ph.get(imax).map_or(0.0, |z| z.abs());
            if eth_pk >= eph_pk {
                (phi_pk, (phi_pk + 90.0) % 360.0)
            } else {
                ((phi_pk + 90.0) % 360.0, phi_pk)
            }
        };
        let mut cuts_map = serde_json::Map::new();
        if want_e {
            cuts_map.insert("e_plane".into(), eval_phi_cut_json(&rad, &theta_deg, phi_e_deg, p_ff, radius_m));
        }
        if want_h {
            cuts_map.insert("h_plane".into(), eval_phi_cut_json(&rad, &theta_deg, phi_h_deg, p_ff, radius_m));
        }
        if let Some(pc) = explicit_phi {
            cuts_map.insert("phi_cut".into(), eval_phi_cut_json(&rad, &theta_deg, pc, p_ff, radius_m));
        }
        o.insert("cuts".into(), Value::Object(cuts_map));
    }

    if let Some(einc) = opt_f64(params, "incident_amplitude_v_per_m")? {
        if einc > 0.0 {
            let rcs: Vec<f64> = re.iter().map(|e| 4.0 * PI * cnorm2(e) / (einc * einc)).collect();
            o.insert("rcs_m2".into(), json!(rows(&rcs, np)));
            o.insert("scattering_cross_section_m2".into(), json!(2.0 * medium.eta() * p_ff / (einc * einc)));
        }
    }
    if let Some(ks) = params.get("kspace").filter(|v| !v.is_null()) {
        o.insert("kspace".into(), kspace_json(&rad, ks)?);
    }
    if let Some(fp) = params.get("focal").filter(|v| !v.is_null()) {
        o.insert("focal".into(), focal_json(&rad, &medium, fp, p_flux)?);
    }
    if let Some(st) = params.get("stratified").filter(|v| !v.is_null()) {
        o.insert("stratified".into(), stratified_json(&rad, &medium, st, &phi_deg, nt)?);
    }
    Ok(out)
}

fn kspace_json(rad: &Radiator, p: &Value) -> Result<Value, Error> {
    let axis = axis_param(p, "axis", 2)?;
    let sign = if f64_param(p, "sign", 1.0)? < 0.0 { -1.0 } else { 1.0 };
    let n = usize_param(p, "n", 41)?.max(2);
    let (iu, iv) = uv_axes(axis);
    let us = linspace(-1.0, 1.0, n);
    let mut dirs = Vec::new();
    let mut idx = Vec::new();
    for (j, &uy) in us.iter().enumerate() {
        for (i, &ux) in us.iter().enumerate() {
            let s = ux * ux + uy * uy;
            if s <= 1.0 {
                let mut d = [0.0; 3];
                d[iu] = ux;
                d[iv] = uy;
                d[axis] = sign * (1.0 - s).sqrt();
                dirs.push(d);
                idx.push(j * n + i);
            }
        }
    }
    let f = rad.far_many(&dirs);
    let mut grid = vec![Value::Null; n * n];
    for (e, &i) in f.iter().zip(&idx) {
        grid[i] = json!(rad.intensity(e));
    }
    let rows: Vec<Value> = grid.chunks(n).map(|r| Value::Array(r.to_vec())).collect();
    Ok(json!({
        "axis": AXIS_NAMES[axis], "sign": sign, "ux": us, "uy": us,
        "kx_per_m": us.iter().map(|u| u * rad.k()).collect::<Vec<_>>(), "U_w_per_sr": rows
    }))
}

fn focal_json(rad: &Radiator, medium: &Medium, p: &Value, p_flux: f64) -> Result<Value, Error> {
    let axis = axis_param(p, "axis", 2)?;
    let pos = f64_param(p, "position", 0.0)?;
    let (iu, iv) = uv_axes(axis);
    let us = range_param(p, "u")?.ok_or_else(|| Error::invalid("focal needs u: [min, max, n]"))?;
    let vs = range_param(p, "v")?.unwrap_or_else(|| vec![0.0]);
    let center = vec2_param(p, "center")?.unwrap_or([0.0, 0.0]);
    let mut pts = Vec::with_capacity(us.len() * vs.len());
    for &v in &vs {
        for &u in &us {
            let mut x = [0.0; 3];
            x[axis] = pos;
            x[iu] = center[0] + u;
            x[iv] = center[1] + v;
            pts.push(x);
        }
    }
    let f = rad.near_many(&pts);
    let ea = unit_axis(axis);
    let inten: Vec<f64> = f
        .iter()
        .map(|(e, h)| {
            let s = ccross(e, &cconj(h));
            0.5 * (s[0].re * ea[0] + s[1].re * ea[1] + s[2].re * ea[2]).abs()
        })
        .collect();
    let e2: Vec<f64> = f.iter().map(|(e, _)| cnorm2(e)).collect();
    let nu = us.len();
    let (ipk, peak) =
        inten.iter().copied().enumerate().fold((0, f64::NEG_INFINITY), |a, (i, x)| if x > a.1 { (i, x) } else { a });
    let (pr, pc) = (ipk / nu, ipk % nu);
    // first minimum along +u from the peak, parabolic refinement
    let row = &inten[pr * nu..(pr + 1) * nu];
    let mut first_zero = None;
    let mut c = pc;
    while c + 1 < nu && row[c + 1] <= row[c] {
        c += 1;
    }
    if c > pc && c + 1 < nu {
        let (a, b, d) = (row[c - 1], row[c], row[c + 1]);
        let den = a - 2.0 * b + d;
        let off = if den.abs() > 0.0 { 0.5 * (a - d) / den } else { 0.0 };
        let du = if nu > 1 { us[1] - us[0] } else { 0.0 };
        first_zero = Some(us[c] + off * du - us[pc]);
    }
    let mut out = json!({
        "axis": AXIS_NAMES[axis], "position_m": pos, "center_m": center, "u_m": us, "v_m": vs,
        "intensity_w_per_m2": rows(&inten, nu), "e2_v2_per_m2": rows(&e2, nu),
        "peak_w_per_m2": peak, "peak_u_m": us[pc] + center[0], "peak_v_m": vs[pr] + center[1],
        "measured_first_zero_m": first_zero
    });
    if let Some(na) = opt_f64(p, "na")? {
        if na > 0.0 {
            let pref = f64_param(p, "power_ref_w", p_flux.abs())?;
            let k0na = medium.k0() * na;
            let airy_peak = pref * k0na * k0na / (4.0 * PI);
            if let Some(o) = out.as_object_mut() {
                o.insert("na".into(), json!(na));
                o.insert("power_ref_w".into(), json!(pref));
                o.insert("airy_peak_w_per_m2".into(), json!(airy_peak));
                o.insert("strehl".into(), json!(if airy_peak > 0.0 { peak / airy_peak } else { f64::NAN }));
                o.insert("airy_first_zero_m".into(), json!(AIRY_ZERO / k0na));
            }
        }
    }
    Ok(out)
}

fn stratified_json(rad: &Radiator, medium: &Medium, p: &Value, phi_deg: &[f64], nt: usize) -> Result<Value, Error> {
    let axis = axis_param(p, "axis", 2)?;
    let z0 = f64_param(p, "z0", 0.0)?;
    let eps2 = f64_param(p, "eps2", 1.0)?;
    if eps2 <= 0.0 {
        return Err(Error::invalid("stratified.eps2 must be > 0"));
    }
    let side = match p.get("side").and_then(Value::as_str) {
        None | Some("below") => -1.0,
        Some("above") => 1.0,
        Some(s) => return Err(Error::invalid(format!("stratified.side '{s}' is not below or above"))),
    };
    let ea = scale3(unit_axis(axis), side);
    let (e1, e2) = frame_of(ea);
    let n2 = (eps2 * medium.mu_r).sqrt();
    let eta2 = medium.eta() * medium.index() / n2;
    let ntheta = usize_param(p, "n_theta", nt.div_ceil(2).max(2))?.max(2);
    let theta = linspace(0.0, 90.0, ntheta);
    let np = phi_deg.len();
    let mut u = Vec::with_capacity(ntheta * np);
    for &t in &theta {
        let (st, ct) = t.to_radians().sin_cos();
        for &ph in phi_deg {
            let (sp, cp) = ph.to_radians().sin_cos();
            let d = [0, 1, 2].map(|k| st * (cp * e1[k] + sp * e2[k]) + ct * ea[k]);
            u.push(cnorm2(&transmit_far_field(rad, medium, axis, z0, side, eps2, d)) / (2.0 * eta2));
        }
    }
    let (x, w) = gauss_legendre(usize_param(p, "n_quad", 64)?.max(2));
    let nphi_q = 64;
    let mut ptx = 0.0;
    for (xi, wi) in x.iter().zip(&w) {
        let m = 0.5 * (xi + 1.0);
        let st = (1.0 - m * m).max(0.0).sqrt();
        for j in 0..nphi_q {
            let (sp, cp) = (2.0 * PI * j as f64 / nphi_q as f64).sin_cos();
            let d = [0, 1, 2].map(|k| st * (cp * e1[k] + sp * e2[k]) + m * ea[k]);
            let e = transmit_far_field(rad, medium, axis, z0, side, eps2, d);
            ptx += 0.5 * wi * (2.0 * PI / nphi_q as f64) * cnorm2(&e) / (2.0 * eta2);
        }
    }
    Ok(json!({
        "axis": AXIS_NAMES[axis], "z0_m": z0, "eps2": eps2, "side": if side < 0.0 { "below" } else { "above" },
        "theta_deg": theta, "phi_deg": phi_deg, "U_w_per_sr": rows(&u, np), "P_transmitted_w": ptx,
        "note": "first version: plane-wave Fresnel transmission of the medium-1 far field through an interface outside the surface; \
                 supercritical (evanescent-fed) directions and multiple reflections are left out; theta from the side normal"
    }))
}

/// The Stratton-Chu near-to-far-field analysis behind the `Analysis` trait.
///
/// Parameters: `solution` (0), `field_prefix` ("" or "s"), `e_fields`/`h_fields`, `freq_hz` (solution value), `eps_r`,
/// `mu_r` (1), `surface` ({kind: labels|domains|box|plane, ...}; default: the boundary of the non-absorbing domains),
/// `equivalence` (love; magnetic for a plane), `n_theta` (37), `n_phi` (72) or `theta_deg`/`phi_deg`,
/// `power_quadrature` {n_theta 48, n_phi 96}, `input_power_w`, `incident_amplitude_v_per_m`, `kspace` {axis, sign, n},
/// `focal` {axis, position, u: [min,max,n], v, center, na, power_ref_w}, `stratified` {axis, z0, eps2, side, n_theta},
/// `threads`.
pub struct FarFieldAnalysis;

impl crate::Analysis for FarFieldAnalysis {
    fn id(&self) -> &'static str {
        "farfield"
    }
    fn name(&self) -> &'static str {
        "Near-to-far-field transformation (Stratton-Chu)"
    }
    fn applies_to(&self, result: &SolveResult) -> bool {
        farfield_applies(result)
    }
    fn run(&self, mesh: &Mesh, result: &SolveResult) -> Result<Value, Error> {
        farfield_with_params(mesh, result, &Value::Null)
    }
    fn run_with_params(&self, mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        farfield_with_params(mesh, result, params)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gauss_legendre_integrates_polynomials() {
        let (x, w) = gauss_legendre(7);
        let s: f64 = w.iter().sum();
        assert!((s - 2.0).abs() < 1e-14);
        let i6: f64 = x.iter().zip(&w).map(|(x, w)| w * x.powi(6)).sum();
        assert!((i6 - 2.0 / 7.0).abs() < 1e-14);
    }

    #[test]
    fn triangle_rule_is_degree_five() {
        // integral of l0^2 l1^3 over the reference triangle (area 1/2) = 2! 3! 2 / 7! * area... : 2!3!/(7!) * 2 * (1/2)
        let exact = 2.0 * 6.0 / 5040.0;
        let q: f64 = TRI_Q.iter().map(|(l, w)| w * l[0].powi(2) * l[1].powi(3)).sum::<f64>();
        assert!((q - exact * 2.0).abs() < 1e-14, "{q} vs {}", exact * 2.0);
    }

    #[test]
    fn par_map_is_thread_independent() {
        let f = |i: usize| (i as f64).sqrt().sin();
        let a = par_map(1000, 1, f);
        let b = par_map(1000, 7, f);
        assert_eq!(a, b);
    }

    #[test]
    fn cavity_plane_wave_radiation_q_and_stored_energy_are_consistent() {
        use femcore::mesh::cells::{CellMesh, CellType};
        use femcore::mesh::mixed::MixedDiscretisation;
        use nyx_physics::{CellField, Solution};

        let l = 1.0e-6;
        let mut cm = CellMesh::<3>::new();
        cm.points = vec![
            [0.0, 0.0, 0.0],
            [l, 0.0, 0.0],
            [l, l, 0.0],
            [0.0, l, 0.0],
            [0.0, 0.0, l],
            [l, 0.0, l],
            [l, l, l],
            [0.0, l, l],
        ];
        cm.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let stride = md.max_lagrange_nloc(LagrangeSpace::Order1);
        let freq = 200.0e12;
        let eta0 = (MU0 / EPS0).sqrt();
        let e0 = 10.0;
        let h0 = e0 / eta0;
        let res = SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            dim: 3,
            order: 1,
            solutions: vec![Solution {
                label: "c1".into(),
                value: Some(freq),
                eigenvalue: Some([freq, 0.0]),
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: vec![e0; stride],
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ey".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: vec![0.0; stride],
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: vec![0.0; stride],
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Hx".into(),
                        unit: "A/m".into(),
                        nloc: stride,
                        re: vec![0.0; stride],
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Hy".into(),
                        unit: "A/m".into(),
                        nloc: stride,
                        re: vec![h0; stride],
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Hz".into(),
                        unit: "A/m".into(),
                        nloc: stride,
                        re: vec![0.0; stride],
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            ..Default::default()
        };
        let params = json!({
            "eps_r": 1.0,
            "surface": { "kind": "plane", "axis": 2, "position": 0.5 * l, "normal_sign": 1.0, "lo": [0.0, 0.0], "hi": [l, l] }
        });
        let out = farfield_with_params(&Mesh::D3(cm), &res, &params).unwrap();
        let u_want = 0.25 * (EPS0 * e0 * e0 + MU0 * h0 * h0) * l * l * l;
        let p_want = 0.5 * e0 * h0 * l * l;
        let q_want = 2.0 * PI * freq * u_want / p_want;
        assert!((out["U_stored_j"].as_f64().unwrap() - u_want).abs() < 1e-12 * u_want);
        assert!((out["P_rad_flux_w"].as_f64().unwrap() - p_want).abs() < 1e-12 * p_want);
        assert!((out["Q_rad_flux"].as_f64().unwrap() - q_want).abs() < 1e-12 * q_want);
    }

    fn test_dipole(x: [f64; 3], origin: [f64; 3], p: [f64; 3], k: f64) -> (CVec3, CVec3) {
        let dx = sub3(x, origin);
        let r = norm3(dx);
        if r < 1e-12 {
            return ([C64::ZERO; 3], [C64::ZERO; 3]);
        }
        let n = scale3(dx, 1.0 / r);
        let np = cross3(n, p);
        let npn = cross3(np, n);
        let ndp = dot3(n, p);
        let q = [0, 1, 2].map(|i| 3.0 * n[i] * ndp - p[i]);
        let ph = C64::cis(-k * r);
        let hfac = ph * C64::new(1.0, -1.0 / (k * r)) * (C0 * k * k / (4.0 * PI * r));
        let far = ph * (k * k / r);
        let near = ph * C64::new(1.0 / (r * r * r), k / (r * r));
        let e = [0, 1, 2].map(|i| (far * npn[i] + near * q[i]) * (1.0 / (4.0 * PI * EPS0)));
        let h = [0, 1, 2].map(|i| hfac * np[i]);
        (e, h)
    }

    fn build_hex_shell_mesh(
        lo: [f64; 3],
        hi: [f64; 3],
        n: [usize; 3],
        keep: impl Fn(usize, usize, usize) -> bool,
    ) -> femcore::mesh::cells::CellMesh<3> {
        use femcore::mesh::cells::{CellMesh, CellType};
        let mut cm = CellMesh::<3>::new();
        let mut vmap = std::collections::HashMap::<(usize, usize, usize), u32>::new();
        let mut get_v = |i: usize, j: usize, k: usize, pts: &mut Vec<[f64; 3]>| -> u32 {
            *vmap.entry((i, j, k)).or_insert_with(|| {
                let id = pts.len() as u32;
                pts.push([
                    lo[0] + (hi[0] - lo[0]) * i as f64 / n[0] as f64,
                    lo[1] + (hi[1] - lo[1]) * j as f64 / n[1] as f64,
                    lo[2] + (hi[2] - lo[2]) * k as f64 / n[2] as f64,
                ]);
                id
            })
        };
        let mut pts = Vec::new();
        let mut hexes = Vec::new();
        for k in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    if !keep(i, j, k) {
                        continue;
                    }
                    let c = [
                        get_v(i, j, k, &mut pts),
                        get_v(i + 1, j, k, &mut pts),
                        get_v(i + 1, j + 1, k, &mut pts),
                        get_v(i, j + 1, k, &mut pts),
                        get_v(i, j, k + 1, &mut pts),
                        get_v(i + 1, j, k + 1, &mut pts),
                        get_v(i + 1, j + 1, k + 1, &mut pts),
                        get_v(i, j + 1, k + 1, &mut pts),
                    ];
                    hexes.push(c);
                }
            }
        }
        cm.points = pts;
        for c in hexes {
            cm.push_cell(CellType::Hex, &c, 1);
        }
        cm
    }

    fn mirror_cell_mesh(
        cm: &femcore::mesh::cells::CellMesh<3>,
        axis: usize,
        pos: f64,
    ) -> femcore::mesh::cells::CellMesh<3> {
        use femcore::mesh::cells::{CellMesh, CellType};
        let mut out = CellMesh::<3>::new();
        out.points = cm.points.clone();
        let mut v_mir = vec![0u32; cm.points.len()];
        for (idx, &p) in cm.points.iter().enumerate() {
            if (p[axis] - pos).abs() <= 1e-12 {
                v_mir[idx] = idx as u32;
            } else {
                let mut mp = p;
                mp[axis] = 2.0 * pos - mp[axis];
                let nid = out.points.len() as u32;
                out.points.push(mp);
                v_mir[idx] = nid;
            }
        }
        for ci in 0..cm.types.len() {
            let ct = cm.types[ci];
            let dom = cm.label[ci];
            let vs = cm.cell(ci);
            out.push_cell(ct, vs, dom);
            let mv: Vec<u32> = vs.iter().map(|&v| v_mir[v as usize]).collect();
            // Swap top/bottom or pair ordering to keep positive Jacobian if needed; for Hex, swap (0,3)(1,2)(4,7)(5,6)
            if ct == CellType::Hex {
                out.push_cell(ct, &[mv[3], mv[2], mv[1], mv[0], mv[7], mv[6], mv[5], mv[4]], dom);
            } else {
                out.push_cell(ct, &mv, dom);
            }
        }
        out
    }

    fn p2_result_from_fn(
        cm: &femcore::mesh::cells::CellMesh<3>,
        freq: f64,
        f: impl Fn([f64; 3]) -> (CVec3, CVec3),
    ) -> SolveResult {
        use femcore::fem_mixed::{lagrange_nloc, lagrange_ref_nodes, IsoparametricCell};
        use femcore::mesh::mixed::MixedDiscretisation;
        use nyx_physics::{CellField, Solution};

        let md = MixedDiscretisation::from_cell_mesh(cm).unwrap();
        let space = LagrangeSpace::Order2Serendipity;
        let stride = md.max_lagrange_nloc(space);
        let nc = md.n_cells();
        let mut re = vec![vec![0.0; nc * stride]; 6];
        let mut im = vec![vec![0.0; nc * stride]; 6];
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        for ci in 0..nc {
            let ct = md.cell_type(ci);
            let nloc = lagrange_nloc(ct, space);
            let nodes = lagrange_ref_nodes(ct, space);
            let iso = IsoparametricCell::from_mesh(&md, ci);
            for a in 0..nloc {
                let jac = iso.eval_into(&nodes[a], &mut sn, &mut sdn);
                let (e, h) = f(jac.x);
                let idx = ci * stride + a;
                for q in 0..3 {
                    re[q][idx] = e[q].re;
                    im[q][idx] = e[q].im;
                    re[3 + q][idx] = h[q].re;
                    im[3 + q][idx] = h[q].im;
                }
            }
        }
        let names = ["Ex", "Ey", "Ez", "Hx", "Hy", "Hz"];
        let cell_fields = (0..6)
            .map(|q| CellField {
                name: names[q].into(),
                unit: if q < 3 { "V/m".into() } else { "A/m".into() },
                nloc: stride,
                re: re[q].clone(),
                im: im[q].clone(),
                sample_order: Some(2),
            })
            .collect();
        SolveResult {
            physics: "ems".into(),
            study: "driven".into(),
            dim: 3,
            order: 2,
            solutions: vec![Solution { label: "driven".into(), value: Some(freq), cell_fields, ..Default::default() }],
            ..Default::default()
        }
    }

    #[test]
    fn pcbd3_radius_m_and_box_shorthand_match_exact_dipole() {
        let freq = C0; // lambda = 1 m, k = 2 pi
        let k = 2.0 * PI;
        let p = [0.0, 0.0, 1.0e-9];
        let cm = build_hex_shell_mesh([-0.5, -0.5, -0.5], [0.5, 0.5, 0.5], [6, 6, 6], |i, j, k| {
            i.min(j).min(k) == 0 || i.max(j).max(k) == 5
        });
        let res = p2_result_from_fn(&cm, freq, |x| test_dipole(x, [0.0; 3], p, k));
        let mesh = Mesh::D3(cm);

        // 1. Top-level `box` shorthand without `radius_m`
        let out_far = farfield_with_params(
            &mesh,
            &res,
            &json!({
                "box": { "lo": [-0.5, -0.5, -0.5], "hi": [0.5, 0.5, 0.5], "sampling": "faces" },
                "n_theta": 19,
                "n_phi": 12
            }),
        )
        .unwrap();
        let re_max = out_far["rE_max_v"].as_f64().unwrap();
        assert!(out_far.get("E_max_v_per_m").is_none());
        assert!((out_far["E_max_theta_deg"].as_f64().unwrap() - 90.0).abs() < 1e-9);
        assert!(re_max > 0.0);

        // 2. Mid-zone `radius_m = 0.8` m vs far-zone `radius_m = 20.0` m
        let r_mid = 0.8;
        let out_mid = farfield_with_params(
            &mesh,
            &res,
            &json!({
                "box": [[-0.5, -0.5, -0.5], [0.5, 0.5, 0.5]],
                "radius_m": r_mid,
                "n_theta": 19,
                "n_phi": 12
            }),
        )
        .unwrap();
        assert_eq!(out_mid["radius_m"].as_f64().unwrap(), r_mid);
        assert!(out_mid.get("e_theta_re").is_some() && out_mid.get("e_phi_im").is_some());
        assert!(out_mid.get("r_e_theta_re").is_some());
        let (e_exact_mid, _) = test_dipole([r_mid, 0.0, 0.0], [0.0; 3], p, k);
        let e_exact_mag = (e_exact_mid[0].norm_sqr() + e_exact_mid[1].norm_sqr() + e_exact_mid[2].norm_sqr()).sqrt();
        let e_got_mag = out_mid["E_max_v_per_m"].as_f64().unwrap();
        assert!(
            (e_got_mag - e_exact_mag).abs() / e_exact_mag < 5e-3,
            "mid-zone E_max={e_got_mag} vs exact={e_exact_mag}"
        );

        let r_far = 20.0;
        let out_rfar = farfield_with_params(
            &mesh,
            &res,
            &json!({
                "box": [-0.5, -0.5, -0.5, 0.5, 0.5, 0.5],
                "radius_m": r_far,
                "n_theta": 19,
                "n_phi": 12
            }),
        )
        .unwrap();
        let e_far_got = out_rfar["E_max_v_per_m"].as_f64().unwrap();
        assert!((e_far_got - re_max / r_far).abs() / (re_max / r_far) < 2e-3);
    }

    #[test]
    fn pcbd4_symmetry_image_matches_full_space_for_vertical_and_horizontal_dipoles() {
        let freq = C0; // lambda = 1 m
        let k = 2.0 * PI;
        let d = 0.2_f64;

        // Half-mesh in y >= 0: [ -0.45, 0.45 ] x [ 0.0, 0.45 ] x [ -0.45, 0.45 ] (outer shell)
        let cm_half_y = build_hex_shell_mesh([-0.45, 0.0, -0.45], [0.45, 0.45, 0.45], [4, 2, 4], |i, j, k| {
            i == 0 || i == 3 || j == 1 || k == 0 || k == 3
        });
        let cm_full_y = mirror_cell_mesh(&cm_half_y, 1, 0.0);
        let mesh_half_y = Mesh::D3(cm_half_y.clone());
        let mesh_full_y = Mesh::D3(cm_full_y.clone());

        // Case 1: Vertical dipole p = [0, 1e-9, 0] at y = +d over PEC y=0 (image = +[0, 1e-9, 0] at y = -d)
        // and Horizontal dipole p = [1e-9, 0, 0] at y = +d over PEC y=0 (image = -[1e-9, 0, 0] at y = -d)
        // and over PMC y=0 (image = +[1e-9, 0, 0] for horizontal, -[0, 1e-9, 0] for vertical)
        let cases: [(&str, [f64; 3], [f64; 3], Value); 3] = [
            ("pec_y_vertical", [0.0, 1.0e-9, 0.0], [0.0, 1.0e-9, 0.0], json!("pec_y")),
            ("pec_y_horizontal", [1.0e-9, 0.0, 0.0], [-1.0e-9, 0.0, 0.0], json!("pec_y")),
            (
                "pmc_y_horizontal",
                [1.0e-9, 0.0, 0.0],
                [1.0e-9, 0.0, 0.0],
                json!({ "axis": "y", "plane": 0.0, "wall": "pmc" }),
            ),
        ];

        for (label, p_src, p_img, sym_val) in cases {
            let field_fn = |x: [f64; 3]| {
                let (e1, h1) = test_dipole(x, [0.0, d, 0.0], p_src, k);
                let (e2, h2) = test_dipole(x, [0.0, -d, 0.0], p_img, k);
                ([0, 1, 2].map(|i| e1[i] + e2[i]), [0, 1, 2].map(|i| h1[i] + h2[i]))
            };
            let res_half = p2_result_from_fn(&cm_half_y, freq, field_fn);
            let res_full = p2_result_from_fn(&cm_full_y, freq, field_fn);

            let out_half = farfield_with_params(
                &mesh_half_y,
                &res_half,
                &json!({
                    "surface": { "kind": "box", "lo": [-0.45, 0.0, -0.45], "hi": [0.45, 0.45, 0.45], "sampling": "faces" },
                    "symmetry": sym_val,
                    "n_theta": 19,
                    "n_phi": 24,
                    "power_quadrature": { "n_theta": 24, "n_phi": 48 }
                }),
            )
            .unwrap();
            let out_full = farfield_with_params(
                &mesh_full_y,
                &res_full,
                &json!({
                    "surface": { "kind": "box", "lo": [-0.45, -0.45, -0.45], "hi": [0.45, 0.45, 0.45], "sampling": "faces" },
                    "n_theta": 19,
                    "n_phi": 24,
                    "power_quadrature": { "n_theta": 24, "n_phi": 48 }
                }),
            )
            .unwrap();

            let pff_h = out_half["P_rad_farfield_w"].as_f64().unwrap();
            let pff_f = out_full["P_rad_farfield_w"].as_f64().unwrap();
            let pfl_h = out_half["P_rad_flux_w"].as_f64().unwrap();
            let pfl_f = out_full["P_rad_flux_w"].as_f64().unwrap();
            let u_h = out_half["U_stored_j"].as_f64().unwrap();
            let u_f = out_full["U_stored_j"].as_f64().unwrap();
            let d_h = out_half["D_max"].as_f64().unwrap();
            let d_f = out_full["D_max"].as_f64().unwrap();

            assert!((pff_h - pff_f).abs() / pff_f < 1e-10, "{label}: P_ff {pff_h} vs {pff_f}");
            assert!((pfl_h - pfl_f).abs() / pfl_f < 1e-10, "{label}: P_flux {pfl_h} vs {pfl_f}");
            assert!((u_h - u_f).abs() / u_f < 1e-10, "{label}: U_stored {u_h} vs {u_f}");
            assert!((d_h - d_f).abs() / d_f < 1e-10, "{label}: D_max {d_h} vs {d_f}");

            // Check far-field components across the entire theta x phi grid
            let eth_h = out_half["r_e_theta_re"].as_array().unwrap();
            let eth_f = out_full["r_e_theta_re"].as_array().unwrap();
            for (r_h, r_f) in eth_h.iter().zip(eth_f) {
                for (a, b) in r_h.as_array().unwrap().iter().zip(r_f.as_array().unwrap()) {
                    assert!(
                        (a.as_f64().unwrap() - b.as_f64().unwrap()).abs()
                            < 1e-10 * out_full["rE_max_v"].as_f64().unwrap(),
                        "{label}: far-field mismatch"
                    );
                }
            }
        }

        // Case 2: Paired symmetry "pec_x_pmc_z" on quarter mesh x >= 0, z >= 0
        let cm_q = build_hex_shell_mesh([0.0, -0.45, 0.0], [0.45, 0.45, 0.45], [2, 4, 2], |i, j, k| {
            i == 1 || j == 0 || j == 3 || k == 1
        });
        let cm_half_z = mirror_cell_mesh(&cm_q, 0, 0.0);
        let cm_full_xz = mirror_cell_mesh(&cm_half_z, 2, 0.0);
        let p_q = [1.0e-9, 0.0, 0.0];
        let o_q = [0.15, 0.0, 0.15];
        // PEC x=0: x -> -x, px -> +px; PMC z=0: z -> -z, px -> +px!
        let field_xz = |x: [f64; 3]| {
            let (e1, h1) = test_dipole(x, [o_q[0], o_q[1], o_q[2]], p_q, k);
            let (e2, h2) = test_dipole(x, [-o_q[0], o_q[1], o_q[2]], [p_q[0], -p_q[1], -p_q[2]], k);
            let (e3, h3) = test_dipole(x, [o_q[0], o_q[1], -o_q[2]], [p_q[0], p_q[1], -p_q[2]], k);
            let (e4, h4) = test_dipole(x, [-o_q[0], o_q[1], -o_q[2]], [p_q[0], -p_q[1], p_q[2]], k);
            ([0, 1, 2].map(|i| e1[i] + e2[i] + e3[i] + e4[i]), [0, 1, 2].map(|i| h1[i] + h2[i] + h3[i] + h4[i]))
        };
        let res_q = p2_result_from_fn(&cm_q, freq, field_xz);
        let res_full_xz = p2_result_from_fn(&cm_full_xz, freq, field_xz);
        let out_q = farfield_with_params(
            &Mesh::D3(cm_q),
            &res_q,
            &json!({
                "surface": { "kind": "box", "lo": [0.0, -0.45, 0.0], "hi": [0.45, 0.45, 0.45], "sampling": "faces" },
                "symmetry": "pec_x_pmc_z",
                "n_theta": 13,
                "n_phi": 16
            }),
        )
        .unwrap();
        let out_full_xz = farfield_with_params(
            &Mesh::D3(cm_full_xz),
            &res_full_xz,
            &json!({
                "surface": { "kind": "box", "lo": [-0.45, -0.45, -0.45], "hi": [0.45, 0.45, 0.45], "sampling": "faces" },
                "n_theta": 13,
                "n_phi": 16
            }),
        )
        .unwrap();
        assert_eq!(out_q["symmetry_multiplier"].as_f64().unwrap(), 4.0);
        let pff_q = out_q["P_rad_farfield_w"].as_f64().unwrap();
        let pff_fxz = out_full_xz["P_rad_farfield_w"].as_f64().unwrap();
        assert!((pff_q - pff_fxz).abs() / pff_fxz < 1e-10, "quadrant P_ff {pff_q} vs {pff_fxz}");
        assert!((out_q["D_max"].as_f64().unwrap() - out_full_xz["D_max"].as_f64().unwrap()).abs() < 1e-10);
    }

    #[test]
    fn pcbd9_and_fr_g3_use_port_power_realized_gain_and_principal_cuts() {
        let freq = C0;
        let k = 2.0 * PI;
        let p_dip = [1.0e-9, 0.0, 0.0];
        let cm = build_hex_shell_mesh([-0.5, -0.5, -0.5], [0.5, 0.5, 0.5], [4, 4, 4], |i, j, k| {
            i.min(j).min(k) == 0 || i.max(j).max(k) == 3
        });
        let mut res = p2_result_from_fn(&cm, freq, |x| test_dipole(x, [0.0; 3], p_dip, k));
        let dpd = DrivenPortData {
            freqs_hz: vec![freq],
            ports: vec!["p1".into(), "p2".into()],
            z0_ohm: vec![vec![[50.0, 0.0], [50.0, 0.0]]],
            // |S11|^2 + |S21|^2 = 0.16 + 0.09 = 0.25 => p_acc_w = 0.75 W, p_inc_w = 1.0 W
            s_matrix: vec![vec![vec![[0.4, 0.0], [0.3, 0.0]], vec![[0.3, 0.0], [0.4, 0.0]]]],
            z_matrix: vec![vec![vec![[50.0, 0.0]; 2]; 2]],
            y_matrix: vec![vec![vec![[0.02, 0.0]; 2]; 2]],
            hdm_solves: 1,
            rom_dim: 0,
            anchor_freqs_hz: vec![],
            max_residual: 0.0,
        };
        res.scalars.push(dpd.scalar());

        let out = farfield_with_params(
            &Mesh::D3(cm),
            &res,
            &json!({
                "box": { "lo": [-0.5, -0.5, -0.5], "hi": [0.5, 0.5, 0.5], "sampling": "faces" },
                "use_port_power": true,
                "port_index": 0,
                "cut": "both",
                "phi_cut_deg": 45.0,
                "n_theta": 19,
                "n_phi": 24
            }),
        )
        .unwrap();

        assert!((out["incident_power_w"].as_f64().unwrap() - 1.0).abs() < 1e-12);
        assert!((out["accepted_power_w"].as_f64().unwrap() - 0.75).abs() < 1e-12);
        assert!((out["input_power_w"].as_f64().unwrap() - 0.75).abs() < 1e-12);
        let gmax = out["G_max"].as_f64().unwrap();
        let rgmax = out["G_realized_max"].as_f64().unwrap();
        assert!((rgmax - 0.75 * gmax).abs() / gmax < 1e-12);
        let rad_eff = out["radiation_efficiency"].as_f64().unwrap();
        let pff = out["P_rad_farfield_w"].as_f64().unwrap();
        assert!((rad_eff - pff / 0.75).abs() < 1e-12);

        // E-plane of x-dipole is the xz-plane (phi = 0 or 180 deg); H-plane is the yz-plane (phi = 90 or 270 deg)
        let cuts = &out["cuts"];
        let ep = &cuts["e_plane"];
        let hp = &cuts["h_plane"];
        let ep_mod = ep["phi_deg"].as_f64().unwrap().rem_euclid(180.0);
        let hp_mod = hp["phi_deg"].as_f64().unwrap().rem_euclid(180.0);
        assert!(ep_mod < 1e-6 || (180.0 - ep_mod) < 1e-6, "E-plane phi={}", ep["phi_deg"]);
        assert!((hp_mod - 90.0).abs() < 1e-6, "H-plane phi={}", hp["phi_deg"]);
        assert_eq!(ep["theta_deg"].as_array().unwrap().len(), 19);
        assert_eq!(ep["directivity_dbi"].as_array().unwrap().len(), 19);
        // H-plane of x-dipole has uniform directivity ~1.5 (1.76 dBi) across theta
        let hp_d = hp["directivity_dbi"].as_array().unwrap();
        let d_min = hp_d.iter().map(|v| v.as_f64().unwrap()).fold(f64::INFINITY, f64::min);
        let d_max = hp_d.iter().map(|v| v.as_f64().unwrap()).fold(f64::NEG_INFINITY, f64::max);
        assert!((d_max - d_min).abs() < 0.02, "H-plane of x-dipole should be uniform, got [{d_min}, {d_max}]");
        assert!(cuts["phi_cut"]["phi_deg"].as_f64().unwrap() == 45.0);
    }

    #[test]
    fn surface_from_params_accepts_box_and_min_max_sugar() {
        let d = femcore::mesh::MixedDiscretisation::empty(3);
        let r = SolveResult::default();
        let s1 = surface_from_params(Some(&json!({ "box": [-1.0, -1.0, -1.0, 1.0, 1.0, 1.0] })), &r, &d).unwrap();
        assert!(matches!(s1, SurfaceSpec::Box { lo, hi, .. } if lo == [-1.0; 3] && hi == [1.0; 3]));
        let s2 = surface_from_params(
            Some(&json!({ "kind": "box", "min": [-0.5, -0.5, -0.5], "max": [0.5, 0.5, 0.5] })),
            &r,
            &d,
        )
        .unwrap();
        assert!(matches!(s2, SurfaceSpec::Box { lo, hi, .. } if lo == [-0.5; 3] && hi == [0.5; 3]));
        let s3 = surface_from_params(Some(&json!({ "labels": [2, 3] })), &r, &d).unwrap();
        assert!(matches!(s3, SurfaceSpec::Labels { labels, .. } if labels == vec![2, 3]));
    }
}
