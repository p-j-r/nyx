// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Cross-mesh cavity optomechanics and stimulated Brillouin scattering (SBS) coupling analysis (`"optomechanics"`, ADR 141, ADR 148).
//!
//! Operates purely on [`nyx_physics::SolveResult`] and [`nyx_physics::Mesh`] pairs (optical pump, optional distinct optical Stokes, and mechanical)
//! using [`femcore::transfer::TransferIndex`] and [`femcore::transfer::BoundaryIndex`] without depending
//! on `nyx-ems` or `nyx-sms`.
//!
//! Supports:
//! - 3D cavities (`cavity` + `eigenfrequency`),
//! - 2D straight waveguides (`modes` + `modes` / `eigenfrequency`), both **forward** (FSBS, $q \approx 0$) and **backward** (BSBS, $q = \beta_p - \beta_s$, flipping $E_{s,y} \to -E_{s,y}$ via reciprocity or using a distinct backward optical solve), with full complex displacement $\tilde{\mathbf{u}}$ and out-of-plane strain $-jq\tilde{\mathbf{u}}$,
//! - 2D axisymmetric whispering-gallery cavities / disks / rings (`axisymmetric_modes` + `axisymmetric_eigenfrequency`), with exact $2\pi r$ volume and surface weights, full cylindrical strain $(S_{rr}, S_{\theta\theta}, S_{zz}, \gamma_{r\theta}, \gamma_{\theta z}, \gamma_{rz})$, azimuthal phase-matching enforcement ($m_p - m_s = M$), and azimuthally averaged photoelastic tensors $\bar{p}_{IJ}$.

use crate::Analysis;
use femcore::fem::{geometry, quad_rule, shape, Geometry};
use femcore::linalg::csr::{c, C};
use femcore::material::coupled::delta_eps_eo_pe;
use femcore::material::{iso_tensor, M3, M6};
use femcore::optical::{fine_rule, C0, EPS0};
use femcore::transfer::{same_simplex_mesh, BoundaryIndex, SourceField, SourceMesh, TransferIndex, TransferOptions};
use nyx_physics::{discretise, Discretisation, Error, FieldFrame, Mesh, Solution, SolveResult};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

/// Reduced Planck constant $\hbar$ ($\text{J}\cdot\text{s}$, CODATA 2018 exact).
pub const HBAR: f64 = 1.054_571_817e-34;

/// Textbook Voigt `(xx, yy, zz, yz, xz, xy)` index pairs in `(0=x, 1=y, 2=z)`.
const TEXTBOOK_VOIGT_PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)];

/// Scattering propagation direction for single-solve Brillouin / optomechanical coupling.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ScatteringDirection {
    #[default]
    Forward,
    Backward,
}

impl ScatteringDirection {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Forward => "forward",
            Self::Backward => "backward",
        }
    }
}

/// Azimuthally averages a textbook-Voigt photoelastic tensor $p_{IJ}$ (`(xx, yy, zz, yz, xz, xy)`)
/// around the wafer $z$-axis (`axis = 2`), matching the cylindrical frame rotation around a disk or ring.
pub fn average_photoelastic_about_z(p_tb: &M6) -> M6 {
    let mut t = [[[[0.0_f64; 3]; 3]; 3]; 3];
    for (i, &(a, b)) in TEXTBOOK_VOIGT_PAIRS.iter().enumerate() {
        for (j, &(cc, d)) in TEXTBOOK_VOIGT_PAIRS.iter().enumerate() {
            for (p, q) in [(a, b), (b, a)] {
                for (s, u) in [(cc, d), (d, cc)] {
                    t[p][q][s][u] = p_tb[i][j];
                }
            }
        }
    }
    let samples = 16usize;
    let inv_s = 1.0 / (samples as f64);
    let mut avg = [[[[0.0_f64; 3]; 3]; 3]; 3];
    for sidx in 0..samples {
        let theta = 2.0 * PI * (sidx as f64) * inv_s;
        let (sn, cs) = theta.sin_cos();
        let r = [[cs, -sn, 0.0], [sn, cs, 0.0], [0.0, 0.0, 1.0]];
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    for l in 0..3 {
                        let mut acc = 0.0;
                        for a in 0..3 {
                            for b in 0..3 {
                                for cc in 0..3 {
                                    for d in 0..3 {
                                        acc += r[i][a] * r[j][b] * r[k][cc] * r[l][d] * t[a][b][cc][d];
                                    }
                                }
                            }
                        }
                        avg[i][j][k][l] += acc * inv_s;
                    }
                }
            }
        }
    }
    let mut out = [[0.0_f64; 6]; 6];
    for (i, &(a, b)) in TEXTBOOK_VOIGT_PAIRS.iter().enumerate() {
        for (j, &(cc, d)) in TEXTBOOK_VOIGT_PAIRS.iter().enumerate() {
            out[i][j] = avg[a][b][cc][d];
        }
    }
    out
}

/// Per-domain optical, photoelastic, and mass-density properties in the global wafer frame.
#[derive(Clone, Debug, PartialEq)]
pub struct OptomechanicsDomainMat {
    /// Relative permittivity tensor $\boldsymbol{\varepsilon}_r$ in global wafer axes `(x, y, z)`.
    pub eps_r: M3,
    /// Optional photoelastic Pockels tensor $p_{IJ}$ in global wafer axes (**textbook Voigt order** `(xx, yy, zz, yz, xz, xy)`).
    pub photoelastic: Option<M6>,
    /// Mass density $\rho$ ($\text{kg/m}^3$, `0.0` for vacuum/air cladding).
    pub rho: f64,
}

impl Default for OptomechanicsDomainMat {
    fn default() -> Self {
        Self { eps_r: iso_tensor(1.0), photoelastic: None, rho: 0.0 }
    }
}

/// Options and material/domain tables for [`optomechanics_with_meshes`] and [`optomechanics_with_stokes_meshes`].
#[derive(Clone, Debug)]
pub struct OptomechanicsOptions {
    /// 0-based optical pump mode index in `opt_result.solutions`.
    pub optical_mode_index: usize,
    /// Optional 0-based optical Stokes/scattered mode index (defaults to `optical_mode_index` when omitted).
    pub stokes_mode_index: Option<usize>,
    /// 0-based mechanical mode index in `mech_result.solutions`.
    pub mechanical_mode_index: usize,
    /// Out-of-plane integration length $L_y$ ($\text{m}$) for 2D planar cross-section meshes (ignored in 3D and axisymmetric).
    pub length_m: f64,
    /// Optional explicit optical pump frequency $f_{\text{pump}}$ ($\text{Hz}$); inferred from `opt_result` when `None`.
    pub optical_freq_hz: Option<f64>,
    /// Optional explicit optical Stokes frequency $f_{\text{stokes}}$ ($\text{Hz}$); inferred from distinct Stokes result or `optical_freq_hz` when `None`.
    pub stokes_freq_hz: Option<f64>,
    /// Optional mechanical quality factor $Q_m$ for SBS gain $G_B$; inferred from `mech_result` or defaults to `1000.0` when `None`.
    pub q_mech: Option<f64>,
    /// Optional optical group velocity $v_g$ ($\text{m/s}$) for 2D SBS gain; inferred from `opt_result` when `None`.
    pub v_g_opt: Option<f64>,
    /// Forward (`Forward`) or backward (`Backward`) Brillouin scattering when using a single forward optical result.
    pub scattering: ScatteringDirection,
    /// Override axisymmetric cylindrical integration ($2\pi r$); `None` auto-detects from `axisymmetric_modes` / `axisymmetric_eigenfrequency`.
    pub axisymmetric: Option<bool>,
    /// Optional longitudinal acoustic wavevector $q_{\text{ac}}$ ($\text{rad/m}$) for 2D waveguide SBS; inferred from `mech_result` `"wavevector"` scalar when `None`.
    pub acoustic_wavevector: Option<f64>,
    /// Optional optical pump azimuthal order $m_p$; inferred from `opt_result` `"azimuthal_order"` scalar when `None`.
    pub optical_azimuthal_order: Option<i64>,
    /// Optional optical Stokes azimuthal order $m_s$; inferred from distinct Stokes result or $\pm m_p$ when `None`.
    pub stokes_azimuthal_order: Option<i64>,
    /// Optional mechanical azimuthal order $M$; inferred from `mech_result` `"azimuthal_order"` scalar when `None`.
    pub mechanical_azimuthal_order: Option<i64>,
    /// Enforce axisymmetric azimuthal phase matching ($m_p - m_s = M$, default `true`).
    pub check_phase_matching: bool,
    /// Azimuthally average the photoelastic tensor $p_{IJ}$ about the $z$-axis in axisymmetric mode (default `true`).
    pub average_photoelastic_axisym: bool,
    /// Canonical `domain_id -> region_name` table for the optical pump mesh.
    pub opt_domain_names: BTreeMap<i32, String>,
    /// Canonical `boundary_id -> boundary_name` table for the optical pump mesh.
    pub opt_boundary_names: BTreeMap<i32, String>,
    /// Canonical `domain_id -> region_name` table for a distinct Stokes optical mesh (falls back to `opt_domain_names` when empty).
    pub stokes_domain_names: BTreeMap<i32, String>,
    /// Canonical `boundary_id -> boundary_name` table for a distinct Stokes optical mesh.
    pub stokes_boundary_names: BTreeMap<i32, String>,
    /// Canonical `domain_id -> region_name` table for the mechanical mesh.
    pub mech_domain_names: BTreeMap<i32, String>,
    /// Canonical `boundary_id -> boundary_name` table for the mechanical mesh.
    pub mech_boundary_names: BTreeMap<i32, String>,
    /// Material properties keyed by canonical region name.
    pub domain_materials: BTreeMap<String, OptomechanicsDomainMat>,
    /// Fallback material properties keyed by numeric domain label when region names are omitted.
    pub domain_materials_by_id: BTreeMap<i32, OptomechanicsDomainMat>,
}

impl Default for OptomechanicsOptions {
    fn default() -> Self {
        Self {
            optical_mode_index: 0,
            stokes_mode_index: None,
            mechanical_mode_index: 0,
            length_m: 1.0,
            optical_freq_hz: None,
            stokes_freq_hz: None,
            q_mech: None,
            v_g_opt: None,
            scattering: ScatteringDirection::Forward,
            axisymmetric: None,
            acoustic_wavevector: None,
            optical_azimuthal_order: None,
            stokes_azimuthal_order: None,
            mechanical_azimuthal_order: None,
            check_phase_matching: true,
            average_photoelastic_axisym: true,
            opt_domain_names: BTreeMap::new(),
            opt_boundary_names: BTreeMap::new(),
            stokes_domain_names: BTreeMap::new(),
            stokes_boundary_names: BTreeMap::new(),
            mech_domain_names: BTreeMap::new(),
            mech_boundary_names: BTreeMap::new(),
            domain_materials: BTreeMap::new(),
            domain_materials_by_id: BTreeMap::new(),
        }
    }
}

fn parse_m3_value(v: &Value, name: &str) -> Result<M3, Error> {
    if let Some(s) = v.as_f64() {
        if !s.is_finite() || s <= 0.0 {
            return Err(Error::invalid(format!("{name}: scalar permittivity must be positive and finite")));
        }
        return Ok(iso_tensor(s));
    }
    if let Some(arr) = v.as_array() {
        if arr.len() == 3 && arr.iter().all(Value::is_number) {
            let d0 = arr[0].as_f64().unwrap_or(1.0);
            let d1 = arr[1].as_f64().unwrap_or(1.0);
            let d2 = arr[2].as_f64().unwrap_or(1.0);
            if !d0.is_finite() || !d1.is_finite() || !d2.is_finite() {
                return Err(Error::invalid(format!("{name}: diagonal tensor components must be finite")));
            }
            return Ok([[d0, 0.0, 0.0], [0.0, d1, 0.0], [0.0, 0.0, d2]]);
        }
        if arr.len() == 3 && arr.iter().all(Value::is_array) {
            let mut m = [[0.0; 3]; 3];
            for (r, row) in arr.iter().enumerate() {
                let Some(ra) = row.as_array().filter(|a| a.len() == 3) else {
                    return Err(Error::invalid(format!("{name}: expected 3x3 matrix")));
                };
                for c_idx in 0..3 {
                    let x = ra[c_idx]
                        .as_f64()
                        .filter(|v| v.is_finite())
                        .ok_or_else(|| Error::invalid(format!("{name}[{r}][{c_idx}] must be finite")))?;
                    m[r][c_idx] = x;
                }
            }
            return Ok(m);
        }
    }
    Err(Error::invalid(format!("{name}: expected positive number, [eps_x, eps_y, eps_z], or 3x3 matrix")))
}

fn parse_m6_value(v: &Value, name: &str) -> Result<M6, Error> {
    if let Some(obj) = v.as_object() {
        let p11 = obj.get("p11").or_else(|| obj.get("p_11")).and_then(Value::as_f64).unwrap_or(0.0);
        let p12 = obj.get("p12").or_else(|| obj.get("p_12")).and_then(Value::as_f64).unwrap_or(0.0);
        let p44 = obj.get("p44").or_else(|| obj.get("p_44")).and_then(Value::as_f64).unwrap_or(0.5 * (p11 - p12));
        let p13 = obj.get("p13").or_else(|| obj.get("p_13")).and_then(Value::as_f64).unwrap_or(p12);
        let p31 = obj.get("p31").or_else(|| obj.get("p_31")).and_then(Value::as_f64).unwrap_or(p12);
        let p33 = obj.get("p33").or_else(|| obj.get("p_33")).and_then(Value::as_f64).unwrap_or(p11);
        let mut m = [[0.0; 6]; 6];
        m[0][0] = p11;
        m[1][1] = p11;
        m[2][2] = p33;
        m[0][1] = p12;
        m[1][0] = p12;
        m[0][2] = p13;
        m[1][2] = p13;
        m[2][0] = p31;
        m[2][1] = p31;
        m[3][3] = p44;
        m[4][4] = p44;
        m[5][5] = p44;
        return Ok(m);
    }
    if let Some(arr) = v.as_array().filter(|a| a.len() == 6) {
        let mut m = [[0.0; 6]; 6];
        for (r, row) in arr.iter().enumerate() {
            let Some(ra) = row.as_array().filter(|a| a.len() == 6) else {
                return Err(Error::invalid(format!("{name}: expected 6x6 matrix")));
            };
            for c_idx in 0..6 {
                m[r][c_idx] = ra[c_idx]
                    .as_f64()
                    .filter(|v| v.is_finite())
                    .ok_or_else(|| Error::invalid(format!("{name}[{r}][{c_idx}] must be finite")))?;
            }
        }
        return Ok(m);
    }
    Err(Error::invalid(format!("{name}: expected {{\"p11\": ..., \"p12\": ..., \"p44\": ...}} or 6x6 matrix")))
}

impl OptomechanicsOptions {
    /// Parses [`OptomechanicsOptions`] from a JSON parameter object.
    pub fn from_params(params: &Value) -> Result<Self, Error> {
        let mut opts = Self::default();
        let Some(obj) = params.as_object() else {
            return Ok(opts);
        };
        if let Some(v) = obj.get("optical_mode").or_else(|| obj.get("optical_mode_index")).filter(|v| !v.is_null()) {
            let idx = v.as_u64().ok_or_else(|| Error::invalid("parameter 'optical_mode' must be a positive integer"))?
                as usize;
            opts.optical_mode_index = if obj.contains_key("optical_mode") { idx.saturating_sub(1) } else { idx };
        }
        if let Some(v) = obj.get("stokes_mode").or_else(|| obj.get("stokes_mode_index")).filter(|v| !v.is_null()) {
            let idx =
                v.as_u64().ok_or_else(|| Error::invalid("parameter 'stokes_mode' must be a non-negative integer"))?
                    as usize;
            if obj.contains_key("stokes_mode") {
                if idx > 0 {
                    opts.stokes_mode_index = Some(idx - 1);
                }
            } else {
                opts.stokes_mode_index = Some(idx);
            }
        }
        if let Some(v) =
            obj.get("mechanical_mode").or_else(|| obj.get("mechanical_mode_index")).filter(|v| !v.is_null())
        {
            let idx =
                v.as_u64().ok_or_else(|| Error::invalid("parameter 'mechanical_mode' must be a positive integer"))?
                    as usize;
            opts.mechanical_mode_index = if obj.contains_key("mechanical_mode") { idx.saturating_sub(1) } else { idx };
        }
        if let Some(v) = obj.get("length_m").or_else(|| obj.get("length_y_m")).filter(|v| !v.is_null()) {
            let l = v
                .as_f64()
                .filter(|&x| x > 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'length_m' must be a positive finite length in metres"))?;
            opts.length_m = l;
        }
        if let Some(v) = obj.get("optical_freq_hz").or_else(|| obj.get("freq_hz")).filter(|v| !v.is_null()) {
            let f = v
                .as_f64()
                .filter(|&x| x > 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'optical_freq_hz' must be a positive finite frequency"))?;
            opts.optical_freq_hz = Some(f);
        }
        if let Some(v) = obj.get("stokes_freq_hz").filter(|v| !v.is_null()) {
            let f = v
                .as_f64()
                .filter(|&x| x > 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'stokes_freq_hz' must be a positive finite frequency"))?;
            opts.stokes_freq_hz = Some(f);
        }
        if let Some(v) = obj.get("q_mech").or_else(|| obj.get("acoustic_q")).filter(|v| !v.is_null()) {
            let q = v
                .as_f64()
                .filter(|&x| x >= 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'q_mech' must be a non-negative finite number"))?;
            if q > 0.0 {
                opts.q_mech = Some(q);
            }
        }
        if let Some(v) = obj.get("v_g_opt").filter(|v| !v.is_null()) {
            let vg = v
                .as_f64()
                .filter(|&x| x > 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'v_g_opt' must be a positive finite velocity"))?;
            opts.v_g_opt = Some(vg);
        }
        if let Some(v) = obj.get("scattering").or_else(|| obj.get("direction")).filter(|v| !v.is_null()) {
            let s =
                v.as_str().ok_or_else(|| Error::invalid("parameter 'scattering' must be 'forward' or 'backward'"))?;
            opts.scattering = match s.trim().to_ascii_lowercase().as_str() {
                "forward" | "fwd" | "fsbs" => ScatteringDirection::Forward,
                "backward" | "bwd" | "bsbs" => ScatteringDirection::Backward,
                _ => {
                    return Err(Error::invalid(format!(
                        "parameter 'scattering' must be 'forward' or 'backward', got '{s}'"
                    )))
                }
            };
        } else if let Some(v) = obj.get("backward").filter(|v| !v.is_null()) {
            let b = v.as_bool().ok_or_else(|| Error::invalid("parameter 'backward' must be a boolean"))?;
            opts.scattering = if b { ScatteringDirection::Backward } else { ScatteringDirection::Forward };
        }
        if let Some(v) = obj.get("axisymmetric").filter(|v| !v.is_null()) {
            let a = v.as_bool().ok_or_else(|| Error::invalid("parameter 'axisymmetric' must be a boolean"))?;
            opts.axisymmetric = Some(a);
        }
        if let Some(v) = obj.get("wavevector").or_else(|| obj.get("q_ac")).filter(|v| !v.is_null()) {
            let q = v
                .as_f64()
                .filter(|x| x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'wavevector' must be a finite number in rad/m"))?;
            opts.acoustic_wavevector = Some(q);
        }
        if let Some(v) = obj.get("optical_azimuthal_order").or_else(|| obj.get("m_pump")).filter(|v| !v.is_null()) {
            let m =
                v.as_i64().ok_or_else(|| Error::invalid("parameter 'optical_azimuthal_order' must be an integer"))?;
            opts.optical_azimuthal_order = Some(m);
        }
        if let Some(v) = obj.get("stokes_azimuthal_order").or_else(|| obj.get("m_stokes")).filter(|v| !v.is_null()) {
            let m =
                v.as_i64().ok_or_else(|| Error::invalid("parameter 'stokes_azimuthal_order' must be an integer"))?;
            opts.stokes_azimuthal_order = Some(m);
        }
        if let Some(v) = obj.get("mechanical_azimuthal_order").or_else(|| obj.get("m_mech")).filter(|v| !v.is_null()) {
            let m = v
                .as_i64()
                .ok_or_else(|| Error::invalid("parameter 'mechanical_azimuthal_order' must be an integer"))?;
            opts.mechanical_azimuthal_order = Some(m);
        }
        if let Some(v) = obj.get("check_phase_matching").filter(|v| !v.is_null()) {
            opts.check_phase_matching =
                v.as_bool().ok_or_else(|| Error::invalid("parameter 'check_phase_matching' must be a boolean"))?;
        }
        if let Some(v) = obj.get("average_photoelastic_axisym").filter(|v| !v.is_null()) {
            opts.average_photoelastic_axisym = v
                .as_bool()
                .ok_or_else(|| Error::invalid("parameter 'average_photoelastic_axisym' must be a boolean"))?;
        }
        if let Some(dm) = obj.get("domain_materials").and_then(Value::as_object) {
            for (k, mv) in dm {
                let Some(mobj) = mv.as_object() else {
                    return Err(Error::invalid(format!("domain_materials['{k}'] must be an object")));
                };
                let eps_r = match mobj.get("eps_r") {
                    Some(ev) => parse_m3_value(ev, &format!("domain_materials['{k}'].eps_r"))?,
                    None => iso_tensor(1.0),
                };
                let photoelastic = match mobj.get("photoelastic") {
                    Some(pv) if !pv.is_null() => {
                        Some(parse_m6_value(pv, &format!("domain_materials['{k}'].photoelastic"))?)
                    }
                    _ if mobj.contains_key("p11") || mobj.contains_key("p12") || mobj.contains_key("p44") => {
                        Some(parse_m6_value(mv, &format!("domain_materials['{k}']"))?)
                    }
                    _ => None,
                };
                let rho = mobj.get("rho").and_then(Value::as_f64).unwrap_or(0.0);
                let mat = OptomechanicsDomainMat { eps_r, photoelastic, rho };
                if let Ok(id) = k.parse::<i32>() {
                    opts.domain_materials_by_id.insert(id, mat.clone());
                }
                opts.domain_materials.insert(k.clone(), mat);
            }
        }
        Ok(opts)
    }

    fn resolve_opt_mat(&self, dom_id: i32) -> OptomechanicsDomainMat {
        if let Some(name) = self.opt_domain_names.get(&dom_id) {
            if let Some(m) = self.domain_materials.get(name) {
                return m.clone();
            }
        }
        if let Some(m) = self.domain_materials_by_id.get(&dom_id) {
            return m.clone();
        }
        OptomechanicsDomainMat::default()
    }

    fn resolve_stokes_mat(&self, dom_id: i32) -> OptomechanicsDomainMat {
        if let Some(name) = self.stokes_domain_names.get(&dom_id) {
            if let Some(m) = self.domain_materials.get(name) {
                return m.clone();
            }
        }
        self.resolve_opt_mat(dom_id)
    }

    fn resolve_mech_rho(&self, dom_id: i32) -> f64 {
        if let Some(name) = self.mech_domain_names.get(&dom_id) {
            if let Some(m) = self.domain_materials.get(name) {
                if m.rho > 0.0 {
                    return m.rho;
                }
            }
        }
        if let Some(m) = self.domain_materials_by_id.get(&dom_id) {
            if m.rho > 0.0 {
                return m.rho;
            }
        }
        0.0
    }
}

/// Complete output of [`optomechanics_with_meshes`] and [`optomechanics_with_stokes_meshes`].
#[derive(Clone, Debug, PartialEq)]
pub struct OptomechanicsReport {
    /// 1-based optical pump mode index.
    pub optical_mode: usize,
    /// 1-based optical Stokes mode index.
    pub stokes_mode: usize,
    /// 1-based mechanical mode index.
    pub mechanical_mode: usize,
    /// Optical pump mode frequency $f_{\text{pump}}$ ($\text{Hz}$).
    pub optical_freq_hz: f64,
    /// Optical Stokes mode frequency $f_{\text{stokes}}$ ($\text{Hz}$).
    pub stokes_freq_hz: f64,
    /// Mechanical mode frequency $f_m = \Omega_m / (2\pi)$ ($\text{Hz}$).
    pub mechanical_freq_hz: f64,
    /// Scattering direction (`"forward"` or `"backward"`).
    pub scattering: String,
    /// True when evaluated in cylindrical axisymmetric $(r, z)$ coordinates with $2\pi r$ integration weight.
    pub axisymmetric: bool,
    /// Acoustic longitudinal wavevector $q_{\text{ac}}$ ($\text{rad/m}$) for 2D waveguide SBS.
    pub acoustic_wavevector_rad_per_m: Option<f64>,
    /// Optical pump azimuthal order $m_p$ for axisymmetric cavities.
    pub optical_azimuthal_order: Option<i64>,
    /// Optical Stokes azimuthal order $m_s$ for axisymmetric cavities.
    pub stokes_azimuthal_order: Option<i64>,
    /// Mechanical azimuthal order $M$ for axisymmetric cavities.
    pub mechanical_azimuthal_order: Option<i64>,
    /// True when azimuthal selection rule $m_p - m_s = M$ holds (always true outside axisymmetric).
    pub phase_matched: bool,
    /// Optical energy-weighted effective radius $R_{\text{eff}}$ ($\text{m}$) for axisymmetric cavities.
    pub r_eff_m: Option<f64>,
    /// Modal effective mass $m_{\text{eff}}$ ($\text{kg}$).
    pub m_eff_kg: f64,
    /// Zero-point fluctuation amplitude $x_{\text{zpf}} = \sqrt{\hbar / (2 m_{\text{eff}} \Omega_m)}$ ($\text{m}$).
    pub x_zpf_m: f64,
    /// Normalized optical mode stored electric energy denominator $U_{\text{opt}}$ ($\text{J}$).
    pub u_opt_j: f64,
    /// Gauge-aligned photoelastic frequency pull sensitivity $G_{\text{PE}}$ ($\text{rad}/(\text{s}\cdot\text{m})$).
    pub g_om_pe_rad_s_per_m: f64,
    /// Gauge-aligned moving-boundary frequency pull sensitivity $G_{\text{MB}}$ ($\text{rad}/(\text{s}\cdot\text{m})$).
    pub g_om_mb_rad_s_per_m: f64,
    /// Gauge-aligned total optomechanical frequency shift sensitivity $G_{\text{OM}} = G_{\text{PE}} + G_{\text{MB}}$ ($\text{rad}/(\text{s}\cdot\text{m})$).
    pub g_om_rad_s_per_m: f64,
    /// Gauge-aligned total optomechanical frequency shift sensitivity $G_{\text{OM}} / (2\pi)$ ($\text{Hz/m}$).
    pub g_om_hz_per_m: f64,
    /// Gauge-aligned photoelastic vacuum optomechanical coupling rate $g_{\text{PE}}$ ($\text{rad/s}$).
    pub g_pe_rad_s: f64,
    /// Gauge-aligned photoelastic vacuum optomechanical coupling rate $g_{\text{PE}} / (2\pi)$ ($\text{Hz}$).
    pub g_pe_hz: f64,
    /// Magnitude $|g_{\text{PE}}| / (2\pi)$ ($\text{Hz}$).
    pub g_pe_abs_hz: f64,
    /// Gauge-aligned moving-boundary vacuum optomechanical coupling rate $g_{\text{MB}}$ ($\text{rad/s}$).
    pub g_mb_rad_s: f64,
    /// Gauge-aligned moving-boundary vacuum optomechanical coupling rate $g_{\text{MB}} / (2\pi)$ ($\text{Hz}$).
    pub g_mb_hz: f64,
    /// Magnitude $|g_{\text{MB}}| / (2\pi)$ ($\text{Hz}$).
    pub g_mb_abs_hz: f64,
    /// Gauge-aligned total vacuum optomechanical coupling rate $g_0 = g_{\text{PE}} + g_{\text{MB}}$ ($\text{rad/s}$).
    pub g_0_rad_s: f64,
    /// Gauge-aligned total vacuum optomechanical coupling rate $g_0 / (2\pi) = (g_{\text{PE}} + g_{\text{MB}}) / (2\pi)$ ($\text{Hz}$).
    pub g_0_hz: f64,
    /// Magnitude $|g_0|$ ($\text{rad/s}$).
    pub g_0_abs_rad_s: f64,
    /// Magnitude $|g_0| / (2\pi)$ ($\text{Hz}$).
    pub g_0_abs_hz: f64,
    /// Relative complex phase $\arg(g_{\text{MB}} / g_{\text{PE}})$ in degrees when both are non-zero.
    pub pe_mb_phase_deg: Option<f64>,
    /// Mechanical quality factor $Q_m$ used for Brillouin gain.
    pub q_mech: f64,
    /// Stimulated Brillouin scattering gain $G_B$ ($\text{W}^{-1}\text{m}^{-1}$) for 2D waveguides / rings.
    pub sbs_gain_w_inv_m_inv: Option<f64>,
    /// Photoelastic-only Brillouin gain $G_{B,\text{PE}}$ ($\text{W}^{-1}\text{m}^{-1}$).
    pub sbs_gain_pe_w_inv_m_inv: Option<f64>,
    /// Moving-boundary-only Brillouin gain $G_{B,\text{MB}}$ ($\text{W}^{-1}\text{m}^{-1}$).
    pub sbs_gain_mb_w_inv_m_inv: Option<f64>,
    /// Normalized signed photoelastic Brillouin overlap density $Q_{\text{PE}}$ ($\mu\text{m}^{-2}$) in 2D.
    pub q_pe_um2_inv: Option<f64>,
    /// Normalized signed moving-boundary Brillouin overlap density $Q_{\text{MB}}$ ($\mu\text{m}^{-2}$) in 2D.
    pub q_mb_um2_inv: Option<f64>,
    /// Number of optical core cells integrated for $g_{\text{PE}}$.
    pub active_core_cells: usize,
    /// Number of dielectric interface facets integrated for $g_{\text{MB}}$.
    pub interface_facets: usize,
    /// True when the optical and mechanical discretisations are distinct meshes transferred via `TransferIndex` + `BoundaryIndex`.
    pub cross_mesh: bool,
}

impl OptomechanicsReport {
    pub fn to_json(&self) -> Value {
        let mut v = json!({
            "optical_mode": self.optical_mode,
            "stokes_mode": self.stokes_mode,
            "mechanical_mode": self.mechanical_mode,
            "optical_freq_hz": self.optical_freq_hz,
            "stokes_freq_hz": self.stokes_freq_hz,
            "mechanical_freq_hz": self.mechanical_freq_hz,
            "scattering": self.scattering,
            "axisymmetric": self.axisymmetric,
            "phase_matched": self.phase_matched,
            "m_eff_kg": self.m_eff_kg,
            "x_zpf_m": self.x_zpf_m,
            "u_opt_j": self.u_opt_j,
            "g_om_pe_rad_s_per_m": self.g_om_pe_rad_s_per_m,
            "g_om_mb_rad_s_per_m": self.g_om_mb_rad_s_per_m,
            "g_om_rad_s_per_m": self.g_om_rad_s_per_m,
            "g_om_hz_per_m": self.g_om_hz_per_m,
            "g_pe_rad_s": self.g_pe_rad_s,
            "g_pe_hz": self.g_pe_hz,
            "g_pe_abs_hz": self.g_pe_abs_hz,
            "g_mb_rad_s": self.g_mb_rad_s,
            "g_mb_hz": self.g_mb_hz,
            "g_mb_abs_hz": self.g_mb_abs_hz,
            "g_0_rad_s": self.g_0_rad_s,
            "g_0_hz": self.g_0_hz,
            "g_0_abs_rad_s": self.g_0_abs_rad_s,
            "g_0_abs_hz": self.g_0_abs_hz,
            "q_mech": self.q_mech,
            "active_core_cells": self.active_core_cells,
            "interface_facets": self.interface_facets,
            "cross_mesh": self.cross_mesh,
        });
        if let Some(o) = v.as_object_mut() {
            if let Some(q) = self.acoustic_wavevector_rad_per_m {
                o.insert("acoustic_wavevector_rad_per_m".into(), json!(q));
            }
            if let Some(m) = self.optical_azimuthal_order {
                o.insert("optical_azimuthal_order".into(), json!(m));
            }
            if let Some(m) = self.stokes_azimuthal_order {
                o.insert("stokes_azimuthal_order".into(), json!(m));
            }
            if let Some(m) = self.mechanical_azimuthal_order {
                o.insert("mechanical_azimuthal_order".into(), json!(m));
            }
            if let Some(r) = self.r_eff_m {
                o.insert("r_eff_m".into(), json!(r));
            }
            if let Some(ph) = self.pe_mb_phase_deg {
                o.insert("pe_mb_phase_deg".into(), json!(ph));
            }
            if let Some(gb) = self.sbs_gain_w_inv_m_inv {
                o.insert("sbs_gain_w_inv_m_inv".into(), json!(gb));
            }
            if let Some(gb) = self.sbs_gain_pe_w_inv_m_inv {
                o.insert("sbs_gain_pe_w_inv_m_inv".into(), json!(gb));
            }
            if let Some(gb) = self.sbs_gain_mb_w_inv_m_inv {
                o.insert("sbs_gain_mb_w_inv_m_inv".into(), json!(gb));
            }
            if let Some(qp) = self.q_pe_um2_inv {
                o.insert("q_pe_um2_inv".into(), json!(qp));
            }
            if let Some(qm) = self.q_mb_um2_inv {
                o.insert("q_mb_um2_inv".into(), json!(qm));
            }
        }
        v
    }
}

/// Extracts per-cell complex electric field `[Ex, Ey, Ez]` (`nc * nloc`) in wafer axes from an optical [`Solution`].
fn extract_optical_cell_e(
    disc: &Discretisation,
    order: usize,
    sol: &Solution,
    is_real_waveguide_mode: bool,
) -> Result<Vec<[C; 3]>, Error> {
    let nc = disc.n_cells();
    let nloc = disc.nloc(order);
    let total = nc * nloc;

    let find_cf = |name: &str| -> Option<Vec<C>> {
        let cf = sol.cell_fields.iter().find(|f| f.name == name)?;
        if cf.re.len() != total {
            return None;
        }
        Some((0..total).map(|i| c(cf.re[i], cf.im.get(i).copied().unwrap_or(0.0))).collect())
    };

    let from_nodal = |name: &str, re_name: &str| -> Option<Vec<C>> {
        let vals = sol.flat(name).or_else(|| sol.flat(re_name))?;
        if vals.len() != disc.n_dofs(order) {
            return None;
        }
        let cv = femcore::fem::cell_values_at_nodes(disc, &vals, order);
        Some(cv.into_iter().map(|v| c(v, 0.0)).collect())
    };

    let ex = find_cf("Ex")
        .or_else(|| from_nodal("Ex", "Re Ex"))
        .ok_or_else(|| Error::invalid("optical solution has no 'Ex' field (solve with save_fields: true)"))?;
    let ez = find_cf("Ez")
        .or_else(|| from_nodal("Ez", "Re Ez"))
        .ok_or_else(|| Error::invalid("optical solution has no 'Ez' field (solve with save_fields: true)"))?;
    let ey_raw = find_cf("Ey").or_else(|| from_nodal("Ey", "Re Ey")).unwrap_or_else(|| vec![c(0.0, 0.0); total]);

    let is_evanescent = sol.eigenvalue.is_some_and(|e| e[1].abs() > e[0].abs());
    let mut out = Vec::with_capacity(total);
    for i in 0..total {
        // In lossless 2D waveguide `modes`, `Ey` is stored as the signed amplitude of `j beta phi`
        // (`+beta * phi` forward, `-|beta| * phi` backward; 90 deg out of phase with Ex, Ez for propagating modes).
        let ey = if is_real_waveguide_mode && !is_evanescent && ey_raw[i].im == 0.0 {
            c(0.0, ey_raw[i].re)
        } else {
            ey_raw[i]
        };
        out.push([ex[i], ey, ez[i]]);
    }
    Ok(out)
}

/// Extracts per-cell complex displacement `[ux, uy, uz]` (`nc * nloc`) in wafer axes from a mechanical [`Solution`].
fn extract_mechanical_cell_u(disc: &Discretisation, order: usize, sol: &Solution) -> Result<Vec<[C; 3]>, Error> {
    let nc = disc.n_cells();
    let nloc = disc.nloc(order);
    let total = nc * nloc;

    let find_cf = |name: &str| -> Option<Vec<C>> {
        let cf = sol.cell_fields.iter().find(|f| f.name == name)?;
        if cf.re.len() != total {
            return None;
        }
        Some((0..total).map(|i| c(cf.re[i], cf.im.get(i).copied().unwrap_or(0.0))).collect())
    };

    let from_nodal = |name: &str, re_name: &str| -> Option<Vec<C>> {
        let vals = sol.flat(name).or_else(|| sol.flat(re_name))?;
        if vals.len() != disc.n_dofs(order) {
            return None;
        }
        let cv = femcore::fem::cell_values_at_nodes(disc, &vals, order);
        Some(cv.into_iter().map(|v| c(v, 0.0)).collect())
    };

    let ux = find_cf("ux")
        .or_else(|| from_nodal("ux", "Re ux"))
        .ok_or_else(|| Error::invalid("mechanical solution has no 'ux' displacement field"))?;
    let uz = find_cf("uz")
        .or_else(|| from_nodal("uz", "Re uz"))
        .ok_or_else(|| Error::invalid("mechanical solution has no 'uz' displacement field"))?;
    let uy = find_cf("uy").or_else(|| from_nodal("uy", "Re uy")).unwrap_or_else(|| vec![c(0.0, 0.0); total]);

    let mut out = Vec::with_capacity(total);
    for i in 0..total {
        out.push([ux[i], uy[i], uz[i]]);
    }
    Ok(out)
}

fn infer_optical_freq_hz(
    opt_result: &SolveResult,
    opt_sol: &Solution,
    explicit_freq: Option<f64>,
) -> Result<f64, Error> {
    if let Some(f) = explicit_freq.filter(|&f| f > 0.0 && f.is_finite()) {
        return Ok(f);
    }
    if matches!(opt_result.study.as_str(), "cavity" | "axisymmetric_modes" | "driven") {
        if let Some(f) = opt_sol.value.filter(|&f| f > 0.0 && f.is_finite()) {
            return Ok(f);
        }
        if let Some([re, _]) = opt_sol.eigenvalue.filter(|e| e[0] > 0.0 && e[0].is_finite()) {
            return Ok(re);
        }
    }
    if let Some(f) = opt_result.scalar("freq").or_else(|| opt_result.scalar("f1")).filter(|&f| f > 0.0 && f.is_finite())
    {
        return Ok(f);
    }
    // Default telecom 1550 nm (193.414489 THz) for 2D waveguide mode results when study frequency is not embedded in SolveResult
    Ok(C0 / 1.55e-6)
}

fn infer_mechanical_freq_hz(mech_result: &SolveResult, mech_sol: &Solution, mode_idx: usize) -> Result<f64, Error> {
    if let Some(f) = mech_sol.value.filter(|&f| f > 0.0 && f.is_finite()) {
        return Ok(f);
    }
    if let Some([re, _]) = mech_sol.eigenvalue.filter(|e| e[0] > 0.0 && e[0].is_finite()) {
        return Ok(re);
    }
    let key_re = format!("f re {}", mode_idx + 1);
    let key_f = format!("f{}", mode_idx + 1);
    if let Some(f) =
        mech_result.scalar(&key_re).or_else(|| mech_result.scalar(&key_f)).filter(|&f| f > 0.0 && f.is_finite())
    {
        return Ok(f);
    }
    Err(Error::invalid(format!(
        "mechanical solution {} has no positive eigenfrequency (expected an eigenfrequency, modes, or driven study)",
        mode_idx + 1
    )))
}

fn exact_scalar(res: &SolveResult, key: &str) -> Option<f64> {
    res.scalars.iter().find(|(k, _)| k == key).and_then(|(_, v)| match v {
        nyx_physics::Scalar::Num(x) => Some(*x),
        nyx_physics::Scalar::Text(_) => None,
    })
}

fn infer_q_mech(mech_result: &SolveResult, mode_idx: usize, opts: &OptomechanicsOptions) -> f64 {
    if let Some(q) = opts.q_mech.filter(|&q| q > 0.0 && q.is_finite()) {
        return q;
    }
    let m1 = mode_idx + 1;
    let q_key = format!("Q{m1}");
    if let Some(q) = exact_scalar(mech_result, &q_key).filter(|&q| q > 0.0 && q < 1.0e9 && q.is_finite()) {
        return q;
    }
    let f_re = exact_scalar(mech_result, &format!("f re {m1}"))
        .or_else(|| exact_scalar(mech_result, &format!("f{m1} (Hz)")))
        .unwrap_or(0.0);
    let f_im = exact_scalar(mech_result, &format!("f im {m1}")).unwrap_or(0.0);
    if f_re > 0.0 && f_im.abs() > 5.0e-10 * f_re {
        let q = f_re / (2.0 * f_im.abs());
        if q > 0.0 && q < 1.0e9 && q.is_finite() {
            return q;
        }
    }
    1000.0
}

fn infer_v_g(
    opt_result: &SolveResult,
    opt_sol: &Solution,
    mode_idx: usize,
    opts: &OptomechanicsOptions,
) -> Option<f64> {
    if let Some(vg) = opts.v_g_opt.filter(|&v| v > 0.0 && v.is_finite()) {
        return Some(vg);
    }
    // Backward optical modes carry negative signed group velocity / effective index; take magnitude |v_g| > 0.
    let m1 = mode_idx + 1;
    if let Some(vg) = exact_scalar(opt_result, &format!("v_g {m1} (m/s)"))
        .or_else(|| exact_scalar(opt_result, &format!("v_g {m1}")))
        .map(f64::abs)
        .filter(|&v| v > 0.0 && v.is_finite())
    {
        return Some(vg);
    }
    if let Some(ng) = exact_scalar(opt_result, &format!("n_g {m1}")).map(f64::abs).filter(|&n| n > 0.0 && n.is_finite())
    {
        return Some(C0 / ng);
    }
    if opt_result.study == "modes" {
        if let Some([neff, _]) = opt_sol.eigenvalue.filter(|e| e[0].abs() > 1e-12 && e[0].is_finite()) {
            return Some(C0 / neff.abs());
        }
    }
    None
}

fn infer_azimuthal_order(res: &SolveResult, explicit: Option<i64>) -> Option<i64> {
    if explicit.is_some() {
        return explicit;
    }
    res.scalar("azimuthal_order").filter(|v| v.is_finite()).map(|v| v.round() as i64)
}

/// Checks whether a 3x3 permittivity tensor is reciprocal (`eps == eps^T`) and free of in-plane-to-propagation coupling
/// (`eps_xy == eps_zy == 0`), which is required to infer a backward Stokes mode via $E_{s,y} = -E_{p,y}$.
fn check_backward_reciprocity(eps: &M3, domain_label: &str) -> Result<(), Error> {
    let scale = eps[0][0].abs().max(eps[1][1].abs()).max(eps[2][2].abs()).max(1.0);
    let tol = 1e-9 * scale;
    let non_sym = (eps[0][1] - eps[1][0]).abs() > tol
        || (eps[0][2] - eps[2][0]).abs() > tol
        || (eps[1][2] - eps[2][1]).abs() > tol;
    if non_sym {
        return Err(Error::invalid(format!(
            "backward scattering from a single optical solve requires a reciprocal permittivity tensor on domain '{domain_label}' (solve the backward mode separately with n_target < 0 or azimuthal_order = -m and pass it via stokes_slot / stokes_result)"
        )));
    }
    if eps[0][1].abs() > tol || eps[2][1].abs() > tol {
        return Err(Error::invalid(format!(
            "backward scattering from a single optical solve requires zero x-y / z-y permittivity coupling on domain '{domain_label}' (solve the backward mode separately with n_target < 0 or azimuthal_order = -m and pass it via stokes_slot / stokes_result)"
        )));
    }
    Ok(())
}

/// Computes barycentric coordinates $\boldsymbol{\lambda}$ of physical point `x_q` inside simplex cell `ci`.
fn point_barycentric_in_cell(disc: &Discretisation, geo: &Geometry, ci: usize, x_q: &[f64]) -> Vec<f64> {
    let d = disc.dim;
    let cv = disc.cell(ci);
    let base = ci * (d + 1) * d;
    let mut lam = vec![0.0; d + 1];
    let p0 = disc.point(cv[0] as usize);
    let mut dx = [0.0; 3];
    for k in 0..d {
        dx[k] = x_q[k] - p0[k];
    }
    let mut sum_other = 0.0;
    for (v_idx, lam_v) in lam.iter_mut().enumerate().take(d + 1).skip(1) {
        let mut lv = 0.0;
        for (k, &dx_k) in dx.iter().enumerate().take(d) {
            lv += geo.g[base + v_idx * d + k] * dx_k;
        }
        *lam_v = lv;
        sum_other += lv;
    }
    lam[0] = 1.0 - sum_other;
    lam
}

/// Evaluates complex strain $\mathbf{S}(\mathbf{x}_q) \in \mathbb{C}^6$ in wafer solver Voigt order
/// `[xx, yy, zz, xy, yz, xz]` (for axisymmetric: `[rr, theta_theta, zz, r_theta, theta_z, r_z]`)
/// directly at barycentric coordinates `coords` inside mechanical cell `cell`.
#[allow(clippy::too_many_arguments)]
fn eval_complex_strain_at(
    mech_disc: &Discretisation,
    mech_geo: &Geometry,
    mech_order: usize,
    u_cell: &[[C; 3]],
    cell: usize,
    coords: &[f64],
    is_axisym: bool,
    q_ac: f64,
    m_mech: i64,
    x_q: &[f64],
) -> [C; 6] {
    let dim = mech_disc.dim;
    let nloc = mech_disc.nloc(mech_order);
    let (n_m, dn_m) = shape(&coords[..=dim], mech_order);
    let base_cell = cell * nloc;
    let base_g = cell * (dim + 1) * dim;

    let mut u_q = [c(0.0, 0.0); 3];
    let mut g_u = [[c(0.0, 0.0); 3]; 3];
    for a in 0..nloc {
        let na = n_m[a];
        let ua = u_cell[base_cell + a];
        u_q[0] += ua[0] * na;
        u_q[1] += ua[1] * na;
        u_q[2] += ua[2] * na;

        let mut gvec = [0.0_f64; 3];
        for (k, gvec_k) in gvec.iter_mut().enumerate().take(dim) {
            let mut ga = 0.0;
            for v_idx in 0..=dim {
                ga += dn_m[a * (dim + 1) + v_idx] * mech_geo.g[base_g + v_idx * dim + k];
            }
            *gvec_k = ga;
        }
        if dim == 2 {
            // In 2D cross-section: mesh axis 0 = wafer x (or r), mesh axis 1 = wafer z
            for comp in 0..3 {
                g_u[comp][0] += ua[comp] * gvec[0];
                g_u[comp][2] += ua[comp] * gvec[1];
            }
        } else {
            for comp in 0..3 {
                for k in 0..3 {
                    g_u[comp][k] += ua[comp] * gvec[k];
                }
            }
        }
    }

    if dim == 3 {
        [g_u[0][0], g_u[1][1], g_u[2][2], g_u[0][1] + g_u[1][0], g_u[1][2] + g_u[2][1], g_u[0][2] + g_u[2][0]]
    } else if is_axisym {
        let r = x_q[0].max(1e-30);
        let inv_r = 1.0 / r;
        let mim_r = c(0.0, -(m_mech as f64) * inv_r);
        let s_rr = g_u[0][0];
        let s_tt = u_q[0] * inv_r + mim_r * u_q[1];
        let s_zz = g_u[2][2];
        let g_rt = g_u[1][0] - u_q[1] * inv_r + mim_r * u_q[0];
        let g_tz = g_u[1][2] + mim_r * u_q[2];
        let g_rz = g_u[0][2] + g_u[2][0];
        [s_rr, s_tt, s_zz, g_rt, g_tz, g_rz]
    } else {
        let miq = c(0.0, -q_ac);
        let s_xx = g_u[0][0];
        let s_yy = miq * u_q[1];
        let s_zz = g_u[2][2];
        let g_xy = g_u[1][0] + miq * u_q[0];
        let g_yz = g_u[1][2] + miq * u_q[2];
        let g_xz = g_u[0][2] + g_u[2][0];
        [s_xx, s_yy, s_zz, g_xy, g_yz, g_xz]
    }
}

/// Evaluates cross-mesh optomechanical and Brillouin coupling rates
/// ($m_{\text{eff}}, x_{\text{zpf}}, G_{\text{OM}}, g_{\text{PE}}, g_{\text{MB}}, g_0, G_B$)
/// between an optical pump [`SolveResult`] on `opt_mesh` and a mechanical [`SolveResult`] on `mech_mesh`.
pub fn optomechanics_with_meshes(
    opt_mesh: &Mesh,
    opt_result: &SolveResult,
    mech_mesh: &Mesh,
    mech_result: &SolveResult,
    opts: &OptomechanicsOptions,
) -> Result<OptomechanicsReport, Error> {
    optomechanics_with_stokes_meshes(opt_mesh, opt_result, None, mech_mesh, mech_result, opts)
}

/// Like [`optomechanics_with_meshes`], with an optional distinct optical Stokes `(stokes_mesh, stokes_result)` pair
/// (for intermodal scattering $m_p \ne \pm m_s$, $\omega_p \ne \omega_s$, or explicitly solved backward modes).
pub fn optomechanics_with_stokes_meshes(
    opt_mesh: &Mesh,
    opt_result: &SolveResult,
    stokes: Option<(&Mesh, &SolveResult)>,
    mech_mesh: &Mesh,
    mech_result: &SolveResult,
    opts: &OptomechanicsOptions,
) -> Result<OptomechanicsReport, Error> {
    let opt_disc = discretise(opt_mesh)?;
    let mech_disc = discretise(mech_mesh)?;
    if opt_disc.dim != mech_disc.dim {
        return Err(Error::invalid(format!(
            "optical mesh dimension ({}D) does not match mechanical mesh dimension ({}D)",
            opt_disc.dim, mech_disc.dim
        )));
    }
    let dim = opt_disc.dim;

    let stokes_disc_owned: Option<Discretisation> = match stokes {
        Some((sm, _)) => {
            let sd = discretise(sm)?;
            if sd.dim != dim {
                return Err(Error::invalid(format!(
                    "optical stokes mesh dimension ({}D) does not match pump mesh dimension ({dim}D)",
                    sd.dim
                )));
            }
            Some(sd)
        }
        None => None,
    };
    let stokes_result = stokes.map(|(_, r)| r).unwrap_or(opt_result);
    let distinct_stokes_result = stokes.is_some();

    let opt_is_ax = opt_result.study == "axisymmetric_modes";
    let stokes_is_ax = stokes_result.study == "axisymmetric_modes";
    let mech_is_ax = mech_result.study == "axisymmetric_eigenfrequency";
    if opts.axisymmetric.is_none() && (opt_is_ax != mech_is_ax || stokes_is_ax != opt_is_ax) {
        return Err(Error::invalid(format!(
            "cannot mix axisymmetric and non-axisymmetric studies (optical pump='{}', stokes='{}', mechanical='{}'); pass axisymmetric=true/false to override explicitly",
            opt_result.study, stokes_result.study, mech_result.study
        )));
    }
    let is_axisym = opts.axisymmetric.unwrap_or(opt_is_ax || mech_is_ax);
    if is_axisym && dim != 2 {
        return Err(Error::invalid("axisymmetric optomechanics requires 2D (r, z) meshes"));
    }

    let opt_order = opt_result.field_sample_order();
    let stokes_order = stokes_result.field_sample_order();
    let mech_order = mech_result.field_sample_order();
    let ly = if dim == 2 && !is_axisym { opts.length_m } else { 1.0 };

    let opt_sol = opt_result.solutions.get(opts.optical_mode_index).ok_or_else(|| {
        Error::invalid(format!(
            "optical_mode {} is out of bounds (optical result has {} solution(s))",
            opts.optical_mode_index + 1,
            opt_result.solutions.len()
        ))
    })?;
    let stokes_idx = opts.stokes_mode_index.unwrap_or(if distinct_stokes_result { 0 } else { opts.optical_mode_index });
    let stokes_sol = stokes_result.solutions.get(stokes_idx).ok_or_else(|| {
        Error::invalid(format!(
            "stokes_mode {} is out of bounds (stokes optical result has {} solution(s))",
            stokes_idx + 1,
            stokes_result.solutions.len()
        ))
    })?;
    let mech_sol = mech_result.solutions.get(opts.mechanical_mode_index).ok_or_else(|| {
        Error::invalid(format!(
            "mechanical_mode {} is out of bounds (mechanical result has {} solution(s))",
            opts.mechanical_mode_index + 1,
            mech_result.solutions.len()
        ))
    })?;

    let f_pump = infer_optical_freq_hz(opt_result, opt_sol, opts.optical_freq_hz)?;
    let f_stokes = infer_optical_freq_hz(
        stokes_result,
        stokes_sol,
        opts.stokes_freq_hz.or(if distinct_stokes_result { None } else { Some(f_pump) }),
    )?;
    let omega_pump = 2.0 * PI * f_pump;
    let omega_stokes = 2.0 * PI * f_stokes;
    let omega_geom = (omega_pump * omega_stokes).sqrt();

    let f_mech = infer_mechanical_freq_hz(mech_result, mech_sol, opts.mechanical_mode_index)?;
    let omega_mech = 2.0 * PI * f_mech;

    // Determine acoustic wavevector q (waveguide) or azimuthal orders m_p, m_s, M (axisymmetric)
    let q_ac = if dim == 2 && !is_axisym {
        opts.acoustic_wavevector.or_else(|| mech_result.scalar("wavevector")).unwrap_or(0.0)
    } else {
        0.0
    };

    let m_pump_opt = if is_axisym { infer_azimuthal_order(opt_result, opts.optical_azimuthal_order) } else { None };
    let m_stokes_opt = if is_axisym {
        if distinct_stokes_result {
            infer_azimuthal_order(stokes_result, opts.stokes_azimuthal_order)
        } else if let Some(ms) = opts.stokes_azimuthal_order {
            Some(ms)
        } else {
            m_pump_opt.map(|mp| match opts.scattering {
                ScatteringDirection::Forward => mp,
                ScatteringDirection::Backward => -mp,
            })
        }
    } else {
        None
    };
    let m_mech_opt = if is_axisym { infer_azimuthal_order(mech_result, opts.mechanical_azimuthal_order) } else { None };
    let m_mech = m_mech_opt.unwrap_or(0);

    let phase_matched = match (is_axisym, m_pump_opt, m_stokes_opt, m_mech_opt) {
        (true, Some(mp), Some(ms), Some(mm)) => mp - ms == mm,
        _ => true,
    };
    if is_axisym && opts.check_phase_matching && !phase_matched {
        let (mp, ms, mm) = (m_pump_opt.unwrap_or(0), m_stokes_opt.unwrap_or(0), m_mech);
        let hint = if mp + mp == mm && ms == mp {
            " (hint: pass scattering='backward' so m_stokes = -m_pump and m_pump - m_stokes = 2*m_pump)"
        } else {
            ""
        };
        return Err(Error::invalid(format!(
            "axisymmetric azimuthal phase-matching mismatch: m_pump ({mp}) - m_stokes ({ms}) != m_mech ({mm}){hint}"
        )));
    }

    // Decide whether to flip Ey on Stokes via time-reversal symmetry (only when using a single forward result with scattering=Backward)
    let flip_stokes_ey = if !distinct_stokes_result && opts.scattering == ScatteringDirection::Backward {
        if dim != 2 {
            return Err(Error::invalid(
                "single-solve backward scattering requires a 2D waveguide or axisymmetric study (for 3D, pass a distinct stokes_result)",
            ));
        }
        if !matches!(opt_result.study.as_str(), "modes" | "axisymmetric_modes") && opts.axisymmetric != Some(true) {
            return Err(Error::invalid(format!(
                "single-solve backward scattering is not supported for study '{}' (expected 'modes' or 'axisymmetric_modes')",
                opt_result.study
            )));
        }
        true
    } else {
        false
    };

    let effective_scattering = if flip_stokes_ey {
        ScatteringDirection::Backward
    } else if distinct_stokes_result {
        let wave_backward = match (opt_sol.eigenvalue, stokes_sol.eigenvalue) {
            (Some([np, _]), Some([ns, _])) if opt_result.study == "modes" && np * ns < 0.0 => true,
            _ => m_pump_opt.zip(m_stokes_opt).is_some_and(|(mp, ms)| mp * ms < 0),
        };
        if wave_backward {
            ScatteringDirection::Backward
        } else {
            opts.scattering
        }
    } else {
        opts.scattering
    };

    let opt_outside: BTreeSet<i32> =
        FieldFrame::of(opt_result).map(|f| f.outside.into_iter().collect()).unwrap_or_default();
    let stokes_outside: BTreeSet<i32> =
        FieldFrame::of(stokes_result).map(|f| f.outside.into_iter().collect()).unwrap_or_default();
    let mech_outside: BTreeSet<i32> =
        FieldFrame::of(mech_result).map(|f| f.outside.into_iter().collect()).unwrap_or_default();

    if flip_stokes_ey {
        let mut checked_doms = BTreeSet::new();
        for &dom in &opt_disc.cell_labels {
            if opt_outside.contains(&dom) || !checked_doms.insert(dom) {
                continue;
            }
            let mat = opts.resolve_opt_mat(dom);
            let label = opts.opt_domain_names.get(&dom).cloned().unwrap_or_else(|| dom.to_string());
            check_backward_reciprocity(&mat.eps_r, &label)?;
        }
    }

    // 1. Extract and canonicalize complex mechanical mode displacement u(x) on mech_disc
    let mut u_cell = extract_mechanical_cell_u(&mech_disc, mech_order, mech_sol)?;
    let nc_mech = mech_disc.n_cells();
    let nloc_mech = mech_disc.nloc(mech_order);
    let mech_geo = geometry(&mech_disc);
    let (mech_q_lam, mech_q_w): (Vec<Vec<f64>>, Vec<f64>) = if dim == 2 {
        let (pts, ws) = fine_rule();
        (pts.into_iter().map(|p| p.to_vec()).collect(), ws)
    } else {
        let qr = quad_rule(dim, 2 * mech_order);
        (qr.lam, qr.w)
    };
    let mech_q_n: Vec<Vec<f64>> = mech_q_lam.iter().map(|l| shape(l, mech_order).0).collect();

    // Find peak 3D displacement norm u_max outside PML and dominant complex phasor
    let mut u_max_sq = 0.0_f64;
    let mut dom_phasor = c(1.0, 0.0);
    for ci in 0..nc_mech {
        let dom = mech_disc.cell_labels[ci];
        if mech_outside.contains(&dom) || opts.resolve_mech_rho(dom) <= 0.0 {
            continue;
        }
        for a in 0..nloc_mech {
            let u = u_cell[ci * nloc_mech + a];
            let n2 = u[0].norm_sqr() + u[1].norm_sqr() + u[2].norm_sqr();
            if n2 > u_max_sq {
                u_max_sq = n2;
                let best_c = [u[0], u[1], u[2]]
                    .into_iter()
                    .max_by(|x, y| x.norm_sqr().partial_cmp(&y.norm_sqr()).unwrap_or(std::cmp::Ordering::Equal))
                    .unwrap_or(c(1.0, 0.0));
                if best_c.norm() > 1e-30 {
                    dom_phasor = best_c / best_c.norm();
                }
            }
        }
    }
    let u_max = u_max_sq.sqrt();
    if !(u_max > 0.0 && u_max.is_finite()) {
        return Err(Error::invalid(
            "mechanical mode has zero displacement on active solid domains (check `rho` in domain_materials)",
        ));
    }

    // Mesh-independent physical sign gauge: compute solid centroid x_cm and radial breathing integral
    let mut mass_tot = 0.0_f64;
    let mut x_cm = [0.0_f64; 3];
    for ci in 0..nc_mech {
        let dom = mech_disc.cell_labels[ci];
        if mech_outside.contains(&dom) {
            continue;
        }
        let rho = opts.resolve_mech_rho(dom);
        if rho <= 0.0 {
            continue;
        }
        let cv = mech_disc.cell(ci);
        let mut xc = [0.0; 3];
        for &v in cv {
            let p = mech_disc.point(v as usize);
            for k in 0..dim {
                xc[k] += p[k] / (cv.len() as f64);
            }
        }
        let r_wt = if is_axisym { 2.0 * PI * xc[0].max(0.0) } else { ly };
        let dm = rho * mech_geo.vol[ci] * r_wt;
        mass_tot += dm;
        for k in 0..dim {
            x_cm[k] += dm * xc[k];
        }
    }
    if mass_tot > 0.0 {
        for xk in x_cm.iter_mut().take(dim) {
            *xk /= mass_tot;
        }
    }

    let rot0 = dom_phasor.conj() / u_max;
    let mut i_div = 0.0_f64;
    let mut i_mom = 0.0_f64;
    for ci in 0..nc_mech {
        let dom = mech_disc.cell_labels[ci];
        if mech_outside.contains(&dom) {
            continue;
        }
        let rho = opts.resolve_mech_rho(dom);
        if rho <= 0.0 {
            continue;
        }
        let cv = mech_disc.cell(ci);
        let mut xc = [0.0; 3];
        for &v in cv {
            let p = mech_disc.point(v as usize);
            for k in 0..dim {
                xc[k] += p[k] / (cv.len() as f64);
            }
        }
        let xc_w = femcore::section::wafer_point(&xc[..dim], dim);
        let xcm_w = femcore::section::wafer_point(&x_cm[..dim], dim);
        let mut u_avg = [0.0_f64; 3];
        for a in 0..nloc_mech {
            let u = u_cell[ci * nloc_mech + a];
            for k in 0..3 {
                u_avg[k] += (u[k] * rot0).re / (nloc_mech as f64);
            }
        }
        let r_wt_v = if is_axisym { 2.0 * PI * xc[0].max(0.0) } else { ly };
        let w = rho * mech_geo.vol[ci] * r_wt_v;
        if is_axisym {
            i_div += w * (xc_w[0] * u_avg[0] + (xc_w[2] - xcm_w[2]) * u_avg[2]);
        } else {
            i_div += w
                * ((xc_w[0] - xcm_w[0]) * u_avg[0] + (xc_w[1] - xcm_w[1]) * u_avg[1] + (xc_w[2] - xcm_w[2]) * u_avg[2]);
        }
        let r_wt = (xc_w[0] - xcm_w[0])
            + std::f64::consts::SQRT_2 * (xc_w[1] - xcm_w[1])
            + 3.0_f64.sqrt() * (xc_w[2] - xcm_w[2]);
        let u_wt = u_avg[0] + std::f64::consts::SQRT_2 * u_avg[1] + 3.0_f64.sqrt() * u_avg[2];
        i_mom += w * r_wt * u_wt;
    }
    let sign_flip = if i_div.abs() > 1e-12 * mass_tot * 1e-6 {
        if i_div < 0.0 {
            -1.0
        } else {
            1.0
        }
    } else if i_mom < 0.0 {
        -1.0
    } else {
        1.0
    };
    let norm_scale = rot0 * sign_flip;
    for u in &mut u_cell {
        u[0] *= norm_scale;
        u[1] *= norm_scale;
        u[2] *= norm_scale;
    }

    // 2. Compute modal effective mass m_eff = \int \rho |\tilde{u}|^2 dV, int |\tilde{u}|^2 dV, and x_zpf
    let mut m_eff = 0.0_f64;
    let mut int_u2_vol = 0.0_f64;
    for ci in 0..nc_mech {
        let dom = mech_disc.cell_labels[ci];
        if mech_outside.contains(&dom) {
            continue;
        }
        let rho = opts.resolve_mech_rho(dom);
        if rho <= 0.0 {
            continue;
        }
        let cv = mech_disc.cell(ci);
        for (q, (lam, &wq)) in mech_q_lam.iter().zip(&mech_q_w).enumerate() {
            let mut r_q = 1.0_f64;
            if is_axisym {
                r_q = 0.0;
                for (v_i, &v) in cv.iter().enumerate() {
                    r_q += lam[v_i] * mech_disc.point(v as usize)[0];
                }
                r_q = r_q.max(0.0);
            }
            let mut u_q = [c(0.0, 0.0); 3];
            for a in 0..nloc_mech {
                let na = mech_q_n[q][a];
                let ua = u_cell[ci * nloc_mech + a];
                u_q[0] += ua[0] * na;
                u_q[1] += ua[1] * na;
                u_q[2] += ua[2] * na;
            }
            let u_norm_sq = u_q[0].norm_sqr() + u_q[1].norm_sqr() + u_q[2].norm_sqr();
            let vol_q = mech_geo.vol[ci] * wq * if is_axisym { 2.0 * PI * r_q } else { ly };
            m_eff += rho * vol_q * u_norm_sq;
            int_u2_vol += vol_q * u_norm_sq;
        }
    }
    if !(m_eff > 0.0 && m_eff.is_finite()) {
        return Err(Error::invalid("modal effective mass m_eff is zero or non-finite"));
    }
    let x_zpf = (HBAR / (2.0 * m_eff * omega_mech)).sqrt();

    // 3. Build 6-component interleaved complex nodal displacement `[re_x, im_x, re_y, im_y, re_z, im_z]` for BoundaryIndex
    let n1_mech = mech_disc.n_dofs(mech_order);
    let mut mech_u_nodal_complex = vec![0.0_f64; n1_mech * 6];
    let mut mech_u_cnt = vec![0usize; n1_mech];
    let mut dofs_buf = Vec::new();
    for ci in 0..nc_mech {
        let dom = mech_disc.cell_labels[ci];
        if mech_outside.contains(&dom) || opts.resolve_mech_rho(dom) <= 0.0 {
            continue;
        }
        mech_disc.cell_dofs(ci, mech_order, &mut dofs_buf);
        for (a, &gd) in dofs_buf.iter().take(nloc_mech).enumerate() {
            let u = u_cell[ci * nloc_mech + a];
            let slot = 6 * gd;
            mech_u_nodal_complex[slot] += u[0].re;
            mech_u_nodal_complex[slot + 1] += u[0].im;
            mech_u_nodal_complex[slot + 2] += u[1].re;
            mech_u_nodal_complex[slot + 3] += u[1].im;
            mech_u_nodal_complex[slot + 4] += u[2].re;
            mech_u_nodal_complex[slot + 5] += u[2].im;
            mech_u_cnt[gd] += 1;
        }
    }
    for (gd, &cnt) in mech_u_cnt.iter().enumerate() {
        if cnt > 1 {
            let inv = 1.0 / (cnt as f64);
            for v in &mut mech_u_nodal_complex[6 * gd..6 * gd + 6] {
                *v *= inv;
            }
        }
    }

    let is_cross_mesh = !same_simplex_mesh(&opt_disc, &mech_disc)
        || stokes_disc_owned.as_ref().is_some_and(|sd| !same_simplex_mesh(&opt_disc, sd));
    let mech_transfer_idx =
        TransferIndex::new(SourceMesh::Simplex(&mech_disc), &opts.mech_domain_names, TransferOptions::default())
            .map_err(|e| Error::from_kernel(e.to_string()))?;
    let mech_boundary_idx = BoundaryIndex::new(&mech_disc, &opts.mech_boundary_names, TransferOptions::default())
        .map_err(|e| Error::from_kernel(e.to_string()))?;
    let u_nodal_source = SourceField::Nodal { values: &mech_u_nodal_complex, ncomp: 6, order: mech_order };

    // 4. Extract optical pump E_1(x) and Stokes E_2(x)
    let is_real_wg_pump = opt_result.study == "modes"
        && opt_sol.cell_fields.iter().find(|f| f.name == "Ey").is_some_and(|f| f.im.is_empty());
    let is_real_wg_stokes = stokes_result.study == "modes"
        && stokes_sol.cell_fields.iter().find(|f| f.name == "Ey").is_some_and(|f| f.im.is_empty());

    let e1_cell = extract_optical_cell_e(&opt_disc, opt_order, opt_sol, is_real_wg_pump)?;

    let stokes_disc_ref: &Discretisation = stokes_disc_owned.as_ref().unwrap_or(&opt_disc);
    let stokes_same_mesh =
        !distinct_stokes_result || (same_simplex_mesh(&opt_disc, stokes_disc_ref) && stokes_order == opt_order);

    let mut e2_cell = if !distinct_stokes_result && stokes_idx == opts.optical_mode_index {
        e1_cell.clone()
    } else {
        extract_optical_cell_e(stokes_disc_ref, stokes_order, stokes_sol, is_real_wg_stokes)?
    };
    if flip_stokes_ey {
        for v in &mut e2_cell {
            v[1] = -v[1];
        }
    }

    let stokes_dom_names =
        if opts.stokes_domain_names.is_empty() { &opts.opt_domain_names } else { &opts.stokes_domain_names };
    let stokes_transfer_idx: Option<TransferIndex> = if stokes_same_mesh {
        None
    } else {
        Some(
            TransferIndex::new(SourceMesh::Simplex(stokes_disc_ref), stokes_dom_names, TransferOptions::default())
                .map_err(|e| Error::from_kernel(e.to_string()))?,
        )
    };
    let nloc_stokes = stokes_disc_ref.nloc(stokes_order);

    let nc_opt = opt_disc.n_cells();
    let nloc_opt = opt_disc.nloc(opt_order);
    let opt_geo = geometry(&opt_disc);
    let (opt_q_lam, opt_q_w): (Vec<Vec<f64>>, Vec<f64>) = if dim == 2 {
        let (pts, ws) = fine_rule();
        (pts.into_iter().map(|p| p.to_vec()).collect(), ws)
    } else {
        let qr = quad_rule(dim, 2 * opt_order + 2);
        (qr.lam, qr.w)
    };
    let opt_q_n: Vec<Vec<f64>> = opt_q_lam.iter().map(|l| shape(l, opt_order).0).collect();

    let mut u_opt_1 = 0.0_f64;
    let mut u_opt_2 = 0.0_f64;
    let mut r_eff_num = 0.0_f64;
    let mut pe_integral = c(0.0, 0.0);
    let mut active_core_cells = 0usize;

    for ci in 0..nc_opt {
        let dom = opt_disc.cell_labels[ci];
        if opt_outside.contains(&dom) {
            continue;
        }
        let mat = opts.resolve_opt_mat(dom);
        let eps_r = &mat.eps_r;
        let cv = opt_disc.cell(ci);
        let dom_filter = opts.opt_domain_names.get(&dom).map(String::as_str);

        for (q, (lam, &wq)) in opt_q_lam.iter().zip(&opt_q_w).enumerate() {
            let mut x_q = [0.0_f64; 3];
            for (v_i, &v) in cv.iter().enumerate() {
                let pv = opt_disc.point(v as usize);
                for k in 0..dim {
                    x_q[k] += lam[v_i] * pv[k];
                }
            }
            let r_q = if is_axisym { x_q[0].max(0.0) } else { 1.0 };
            let vol_q = opt_geo.vol[ci] * wq * if is_axisym { 2.0 * PI * r_q } else { ly };

            let mut e1_q = [c(0.0, 0.0); 3];
            for a in 0..nloc_opt {
                let na = opt_q_n[q][a];
                let v1 = e1_cell[ci * nloc_opt + a];
                e1_q[0] += v1[0] * na;
                e1_q[1] += v1[1] * na;
                e1_q[2] += v1[2] * na;
            }
            let mut e1_eps_e1 = 0.0_f64;
            for a in 0..3 {
                for b in 0..3 {
                    e1_eps_e1 += (e1_q[a].conj() * e1_q[b]).re * eps_r[a][b];
                }
            }
            u_opt_1 += vol_q * EPS0 * e1_eps_e1;
            if is_axisym {
                r_eff_num += vol_q * r_q * EPS0 * e1_eps_e1;
            }

            if stokes_same_mesh {
                let mut e2_q = [c(0.0, 0.0); 3];
                for a in 0..nloc_opt {
                    let na = opt_q_n[q][a];
                    let v2 = e2_cell[ci * nloc_opt + a];
                    e2_q[0] += v2[0] * na;
                    e2_q[1] += v2[1] * na;
                    e2_q[2] += v2[2] * na;
                }
                let mut e2_eps_e2 = 0.0_f64;
                for a in 0..3 {
                    for b in 0..3 {
                        e2_eps_e2 += (e2_q[a].conj() * e2_q[b]).re * eps_r[a][b];
                    }
                }
                u_opt_2 += vol_q * EPS0 * e2_eps_e2;
            }
        }

        // Cross-mesh complex photoelastic integral over cells possessing a photoelastic tensor p_IJ
        let Some(p_raw) = mat.photoelastic else {
            continue;
        };
        let p_glob =
            if is_axisym && opts.average_photoelastic_axisym { average_photoelastic_about_z(&p_raw) } else { p_raw };
        if let Some(dname) = dom_filter {
            if !opts.mech_domain_names.is_empty() && !opts.mech_domain_names.values().any(|v| v == dname) {
                continue;
            }
        }
        let mut cell_touched = false;
        for (q, (lam, &wq)) in opt_q_lam.iter().zip(&opt_q_w).enumerate() {
            let mut x_q = [0.0_f64; 3];
            for (v_i, &v) in cv.iter().enumerate() {
                let pv = opt_disc.point(v as usize);
                for k in 0..dim {
                    x_q[k] += lam[v_i] * pv[k];
                }
            }
            let Some(loc) = mech_transfer_idx.locate(&x_q[..dim], dom_filter) else {
                continue;
            };
            cell_touched = true;
            let s_q = eval_complex_strain_at(
                &mech_disc,
                &mech_geo,
                mech_order,
                &u_cell,
                loc.cell,
                &loc.coords,
                is_axisym,
                q_ac,
                m_mech,
                &x_q[..dim],
            );
            let s_conj_re = [s_q[0].re, s_q[1].re, s_q[2].re, s_q[3].re, s_q[4].re, s_q[5].re];
            let s_conj_im = [-s_q[0].im, -s_q[1].im, -s_q[2].im, -s_q[3].im, -s_q[4].im, -s_q[5].im];
            let d_eps_re = delta_eps_eo_pe(eps_r, None, Some(&p_glob), None, Some(&s_conj_re));
            let d_eps_im = delta_eps_eo_pe(eps_r, None, Some(&p_glob), None, Some(&s_conj_im));

            let mut e1_q = [c(0.0, 0.0); 3];
            for a in 0..nloc_opt {
                let na = opt_q_n[q][a];
                let v1 = e1_cell[ci * nloc_opt + a];
                e1_q[0] += v1[0] * na;
                e1_q[1] += v1[1] * na;
                e1_q[2] += v1[2] * na;
            }
            let e2_q = if stokes_same_mesh {
                let mut e2 = [c(0.0, 0.0); 3];
                for a in 0..nloc_opt {
                    let na = opt_q_n[q][a];
                    let v2 = e2_cell[ci * nloc_opt + a];
                    e2[0] += v2[0] * na;
                    e2[1] += v2[1] * na;
                    e2[2] += v2[2] * na;
                }
                e2
            } else if let Some(ref st_idx) = stokes_transfer_idx {
                let Some(sloc) = st_idx.locate(&x_q[..dim], dom_filter) else {
                    continue;
                };
                let (n_st, _) = shape(&sloc.coords[..=dim], stokes_order);
                let mut e2 = [c(0.0, 0.0); 3];
                for a in 0..nloc_stokes {
                    let na = n_st[a];
                    let v2 = e2_cell[sloc.cell * nloc_stokes + a];
                    e2[0] += v2[0] * na;
                    e2[1] += v2[1] * na;
                    e2[2] += v2[2] * na;
                }
                e2
            } else {
                [c(0.0, 0.0); 3]
            };

            let mut e_deps_e = c(0.0, 0.0);
            for a in 0..3 {
                let e2c = e2_q[a].conj();
                for b in 0..3 {
                    let d_ab = c(d_eps_re[a][b], d_eps_im[a][b]);
                    e_deps_e += e2c * d_ab * e1_q[b];
                }
            }
            let r_q = if is_axisym { x_q[0].max(0.0) } else { 1.0 };
            let vol_q = opt_geo.vol[ci] * wq * if is_axisym { 2.0 * PI * r_q } else { ly };
            pe_integral += e_deps_e * (vol_q * EPS0);
        }
        if cell_touched {
            active_core_cells += 1;
        }
    }

    // If Stokes lives on a distinct mesh, compute U_opt_2 directly on stokes_disc_ref
    if !stokes_same_mesh {
        let stokes_geo = geometry(stokes_disc_ref);
        let stokes_q_n: Vec<Vec<f64>> = opt_q_lam.iter().map(|l| shape(l, stokes_order).0).collect();
        for ci in 0..stokes_disc_ref.n_cells() {
            let dom = stokes_disc_ref.cell_labels[ci];
            if stokes_outside.contains(&dom) {
                continue;
            }
            let mat = opts.resolve_stokes_mat(dom);
            let eps_r = &mat.eps_r;
            let cv = stokes_disc_ref.cell(ci);
            for (q, (lam, &wq)) in opt_q_lam.iter().zip(&opt_q_w).enumerate() {
                let mut r_q = 1.0_f64;
                if is_axisym {
                    r_q = 0.0;
                    for (v_i, &v) in cv.iter().enumerate() {
                        r_q += lam[v_i] * stokes_disc_ref.point(v as usize)[0];
                    }
                    r_q = r_q.max(0.0);
                }
                let vol_q = stokes_geo.vol[ci] * wq * if is_axisym { 2.0 * PI * r_q } else { ly };
                let mut e2_q = [c(0.0, 0.0); 3];
                for a in 0..nloc_stokes {
                    let na = stokes_q_n[q][a];
                    let v2 = e2_cell[ci * nloc_stokes + a];
                    e2_q[0] += v2[0] * na;
                    e2_q[1] += v2[1] * na;
                    e2_q[2] += v2[2] * na;
                }
                let mut e2_eps_e2 = 0.0_f64;
                for a in 0..3 {
                    for b in 0..3 {
                        e2_eps_e2 += (e2_q[a].conj() * e2_q[b]).re * eps_r[a][b];
                    }
                }
                u_opt_2 += vol_q * EPS0 * e2_eps_e2;
            }
        }
    }

    let u_opt = (u_opt_1 * u_opt_2).sqrt();
    if !(u_opt > 0.0 && u_opt.is_finite()) {
        return Err(Error::invalid("optical mode energy U_opt is zero or non-finite"));
    }
    let r_eff_m = if is_axisym && u_opt_1 > 0.0 { Some(r_eff_num / u_opt_1) } else { None };

    let g_om_pe_c = pe_integral * (-omega_geom / (2.0 * u_opt));

    // 5. Cross-mesh moving-boundary (radiation-pressure) integral over dielectric interfaces of `opt_disc`
    let mut facet_map: BTreeMap<[u32; 3], Vec<usize>> = BTreeMap::new();
    let fkey = |vs: &[u32]| -> [u32; 3] {
        let mut k = [u32::MAX; 3];
        k[..vs.len()].copy_from_slice(vs);
        k[..vs.len()].sort_unstable();
        k
    };
    for ci in 0..nc_opt {
        if opt_outside.contains(&opt_disc.cell_labels[ci]) {
            continue;
        }
        let cv = opt_disc.cell(ci);
        for skip in 0..=dim {
            let fv: Vec<u32> = (0..=dim).filter(|&i| i != skip).map(|i| cv[i]).collect();
            facet_map.entry(fkey(&fv)).or_default().push(ci);
        }
    }
    let mut explicit_facet_labels: BTreeMap<[u32; 3], i32> = BTreeMap::new();
    for fi in 0..opt_disc.n_facets() {
        let lbl = opt_disc.facet_labels[fi];
        if lbl > 0 {
            explicit_facet_labels.insert(fkey(opt_disc.facet(fi)), lbl);
        }
    }

    // 4-point Gauss-Legendre on [0, 1] in 2D (exact up to degree 7), degree-4 triangle rule in 3D
    let (f_barys, f_weights): (Vec<Vec<f64>>, Vec<f64>) = if dim == 2 {
        let a = ((3.0 - 2.0 * (6.0_f64 / 5.0).sqrt()) / 7.0).sqrt();
        let b = ((3.0 + 2.0 * (6.0_f64 / 5.0).sqrt()) / 7.0).sqrt();
        let wa = (18.0 + 30.0_f64.sqrt()) / 36.0;
        let wb = (18.0 - 30.0_f64.sqrt()) / 36.0;
        let pts = [-b, -a, a, b];
        let ws = [wb, wa, wa, wb];
        (pts.iter().map(|&t| vec![0.5 * (1.0 - t), 0.5 * (1.0 + t)]).collect(), ws.iter().map(|&w| 0.5 * w).collect())
    } else {
        let qr_f = quad_rule(2, 4);
        (qr_f.lam, qr_f.w)
    };

    let is_solid_opt_dom = |dom: i32| -> bool {
        if opts.resolve_mech_rho(dom) > 0.0 {
            return true;
        }
        if let Some(name) = opts.opt_domain_names.get(&dom) {
            if opts.domain_materials.get(name).is_some_and(|m| m.rho > 0.0) {
                return true;
            }
            if opts.mech_domain_names.values().any(|v| v == name) {
                return true;
            }
        }
        opts.domain_materials_by_id.get(&dom).is_some_and(|m| m.rho > 0.0)
    };

    let mut mb_integral = c(0.0, 0.0);
    let mut interface_facets = 0usize;

    for (key, cells) in &facet_map {
        if cells.len() != 2 {
            continue;
        }
        let (ca, cb) = (cells[0], cells[1]);
        let (da, db) = (opt_disc.cell_labels[ca], opt_disc.cell_labels[cb]);
        if da == db {
            continue;
        }
        let sa = is_solid_opt_dom(da);
        let sb = is_solid_opt_dom(db);
        if !sa && !sb {
            continue;
        }
        // Order `(c1, d1)` as the solid side and `(c2, d2)` as the exterior/cladding side
        let (c1, d1, c2, d2) = if sa && !sb {
            (ca, da, cb, db)
        } else if sb && !sa {
            (cb, db, ca, da)
        } else if opts.resolve_opt_mat(da).eps_r[0][0] >= opts.resolve_opt_mat(db).eps_r[0][0] {
            (ca, da, cb, db)
        } else {
            (cb, db, ca, da)
        };

        let mat1 = opts.resolve_opt_mat(d1);
        let mat2 = opts.resolve_opt_mat(d2);
        let eps1 = &mat1.eps_r;
        let eps2 = &mat2.eps_r;
        let diff_eps =
            (0..3).flat_map(|i| (0..3).map(move |j| (eps1[i][j] - eps2[i][j]).abs())).fold(0.0_f64, f64::max);
        if diff_eps <= 1e-12 {
            continue;
        }

        let fv: Vec<u32> = key.iter().copied().filter(|&v| v != u32::MAX).collect();
        let (measure_base, n_wafer) = if dim == 2 {
            let p0 = opt_disc.point(fv[0] as usize);
            let p1 = opt_disc.point(fv[1] as usize);
            let (dx, dz) = (p1[0] - p0[0], p1[1] - p0[1]);
            let len = dx.hypot(dz);
            if len <= 1e-30 {
                continue;
            }
            let mut nx = dz / len;
            let mut nz = -dx / len;
            let cv1 = opt_disc.cell(c1);
            if let Some(&v_opp) = cv1.iter().find(|v| !fv.contains(v)) {
                let po = opt_disc.point(v_opp as usize);
                let mx = 0.5 * (p0[0] + p1[0]);
                let mz = 0.5 * (p0[1] + p1[1]);
                if (mx - po[0]) * nx + (mz - po[1]) * nz < 0.0 {
                    nx = -nx;
                    nz = -nz;
                }
            }
            (len, [nx, 0.0, nz])
        } else {
            let p0 = opt_disc.point(fv[0] as usize);
            let p1 = opt_disc.point(fv[1] as usize);
            let p2 = opt_disc.point(fv[2] as usize);
            let u = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
            let v = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
            let cr = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
            let norm = (cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]).sqrt();
            if norm <= 1e-30 {
                continue;
            }
            let area = 0.5 * norm;
            let mut n = [cr[0] / norm, cr[1] / norm, cr[2] / norm];
            let cv1 = opt_disc.cell(c1);
            if let Some(&v_opp) = cv1.iter().find(|v| !fv.contains(v)) {
                let po = opt_disc.point(v_opp as usize);
                let mc = [(p0[0] + p1[0] + p2[0]) / 3.0, (p0[1] + p1[1] + p2[1]) / 3.0, (p0[2] + p1[2] + p2[2]) / 3.0];
                if (mc[0] - po[0]) * n[0] + (mc[1] - po[1]) * n[1] + (mc[2] - po[2]) * n[2] < 0.0 {
                    n = [-n[0], -n[1], -n[2]];
                }
            }
            (area, n)
        };

        let solid_dom_name = opts.opt_domain_names.get(&d1).map(String::as_str);
        let clad_dom_name = opts.opt_domain_names.get(&d2).map(String::as_str);
        let solid_mech_labels: Vec<i32> = match solid_dom_name {
            Some(sname) => {
                opts.mech_domain_names.iter().filter(|(_, n)| n.as_str() == sname).map(|(&id, _)| id).collect()
            }
            None => vec![d1],
        };
        let bname_opt: Option<&str> = explicit_facet_labels
            .get(key)
            .and_then(|lbl| opts.opt_boundary_names.get(lbl))
            .map(String::as_str)
            .filter(|bn| opts.mech_boundary_names.values().any(|mb| mb == *bn))
            .or_else(|| {
                let n1 = opts.opt_domain_names.get(&d1)?;
                let n2 = opts.opt_domain_names.get(&d2)?;
                let pair1 = format!("{n1}|{n2}");
                let pair2 = format!("{n2}|{n1}");
                opts.mech_boundary_names.values().find(|mb| **mb == pair1 || **mb == pair2).map(String::as_str)
            });

        let mut eps1_nn = 0.0_f64;
        let mut eps2_nn = 0.0_f64;
        for a in 0..3 {
            for b in 0..3 {
                eps1_nn += n_wafer[a] * eps1[a][b] * n_wafer[b];
                eps2_nn += n_wafer[a] * eps2[a][b] * n_wafer[b];
            }
        }
        let inv_eps1_minus_inv_eps2 = (1.0 / (EPS0 * eps1_nn.max(1e-30))) - (1.0 / (EPS0 * eps2_nn.max(1e-30)));

        let mut facet_touched = false;
        for (bary_f, &wf) in f_barys.iter().zip(&f_weights) {
            let mut x_q = [0.0_f64; 3];
            for (i, &vid) in fv.iter().enumerate() {
                let pv = opt_disc.point(vid as usize);
                for k in 0..dim {
                    x_q[k] += bary_f[i] * pv[k];
                }
            }

            // Sample complex mechanical displacement \tilde{u}(x_q) via BoundaryIndex or TransferIndex
            let u_vec = if let Some(bname) = bname_opt {
                let bev = mech_boundary_idx
                    .eval_boundary(&u_nodal_source, &x_q[..dim], bname, &solid_mech_labels)
                    .map_err(|e| Error::from_kernel(e.to_string()))?;
                if bev.found.first().copied() == Some(true) {
                    Some([
                        c(bev.values[0], bev.values[1]),
                        c(bev.values[2], bev.values[3]),
                        c(bev.values[4], bev.values[5]),
                    ])
                } else {
                    None
                }
            } else {
                None
            }
            .or_else(|| {
                let loc = mech_transfer_idx.locate(&x_q[..dim], solid_dom_name)?;
                let (n_mech, _) = shape(&loc.coords[..=dim], mech_order);
                let mut u_q = [c(0.0, 0.0); 3];
                let base = loc.cell * nloc_mech;
                for (a, &na) in n_mech.iter().take(nloc_mech).enumerate() {
                    let ua = u_cell[base + a];
                    u_q[0] += ua[0] * na;
                    u_q[1] += ua[1] * na;
                    u_q[2] += ua[2] * na;
                }
                Some(u_q)
            });

            let Some(u_q) = u_vec else {
                continue;
            };
            facet_touched = true;
            let u_dot_n_conj = u_q[0].conj() * n_wafer[0] + u_q[1].conj() * n_wafer[1] + u_q[2].conj() * n_wafer[2];

            // Evaluate limiting pump fields E_1^(1,2)(x_q) on opt_disc
            let lam1 = point_barycentric_in_cell(&opt_disc, &opt_geo, c1, &x_q[..dim]);
            let lam2 = point_barycentric_in_cell(&opt_disc, &opt_geo, c2, &x_q[..dim]);
            let (n1_vals, _) = shape(&lam1, opt_order);
            let (n2_vals, _) = shape(&lam2, opt_order);

            let mut e1_side1 = [c(0.0, 0.0); 3];
            let mut e1_side2 = [c(0.0, 0.0); 3];
            for a in 0..nloc_opt {
                let s1 = n1_vals[a];
                let s2 = n2_vals[a];
                let v1_1 = e1_cell[c1 * nloc_opt + a];
                let v1_2 = e1_cell[c2 * nloc_opt + a];
                for k in 0..3 {
                    e1_side1[k] += v1_1[k] * s1;
                    e1_side2[k] += v1_2[k] * s2;
                }
            }

            // Evaluate limiting Stokes fields E_2^(1,2)(x_q)
            let (e2_side1, e2_side2) = if stokes_same_mesh {
                let mut e2_1 = [c(0.0, 0.0); 3];
                let mut e2_2 = [c(0.0, 0.0); 3];
                for a in 0..nloc_opt {
                    let s1 = n1_vals[a];
                    let s2 = n2_vals[a];
                    let v2_1 = e2_cell[c1 * nloc_opt + a];
                    let v2_2 = e2_cell[c2 * nloc_opt + a];
                    for k in 0..3 {
                        e2_1[k] += v2_1[k] * s1;
                        e2_2[k] += v2_2[k] * s2;
                    }
                }
                (e2_1, e2_2)
            } else if let Some(ref st_idx) = stokes_transfer_idx {
                let eval_side = |d_name: Option<&str>| -> [C; 3] {
                    let Some(loc) = st_idx.locate(&x_q[..dim], d_name) else {
                        return [c(0.0, 0.0); 3];
                    };
                    let (ns, _) = shape(&loc.coords[..=dim], stokes_order);
                    let mut out = [c(0.0, 0.0); 3];
                    for a in 0..nloc_stokes {
                        let na = ns[a];
                        let v = e2_cell[loc.cell * nloc_stokes + a];
                        for k in 0..3 {
                            out[k] += v[k] * na;
                        }
                    }
                    out
                };
                (eval_side(solid_dom_name), eval_side(clad_dom_name))
            } else {
                ([c(0.0, 0.0); 3], [c(0.0, 0.0); 3])
            };

            let project_par = |e: [C; 3]| -> [C; 3] {
                let en = e[0] * n_wafer[0] + e[1] * n_wafer[1] + e[2] * n_wafer[2];
                [e[0] - en * n_wafer[0], e[1] - en * n_wafer[1], e[2] - en * n_wafer[2]]
            };
            let ep1_a = project_par(e1_side1);
            let ep1_b = project_par(e1_side2);
            let ep2_a = project_par(e2_side1);
            let ep2_b = project_par(e2_side2);
            let e1_par = [(ep1_a[0] + ep1_b[0]) * 0.5, (ep1_a[1] + ep1_b[1]) * 0.5, (ep1_a[2] + ep1_b[2]) * 0.5];
            let e2_par = [(ep2_a[0] + ep2_b[0]) * 0.5, (ep2_a[1] + ep2_b[1]) * 0.5, (ep2_a[2] + ep2_b[2]) * 0.5];

            let normal_d = |eps: &M3, e: [C; 3]| -> C {
                let mut dn = c(0.0, 0.0);
                for a in 0..3 {
                    for b in 0..3 {
                        dn += e[b] * (EPS0 * eps[a][b] * n_wafer[a]);
                    }
                }
                dn
            };
            let d1_s1 = normal_d(eps1, e1_side1);
            let d1_s2 = normal_d(eps2, e1_side2);
            let d2_s1 = normal_d(eps1, e2_side1);
            let d2_s2 = normal_d(eps2, e2_side2);

            let mut delta_eps_epar_c = c(0.0, 0.0);
            for a in 0..3 {
                let e2c = e2_par[a].conj();
                for b in 0..3 {
                    delta_eps_epar_c += e2c * e1_par[b] * (EPS0 * (eps1[a][b] - eps2[a][b]));
                }
            }
            let d_perp_prod = (d2_s1.conj() * d1_s2 + d2_s2.conj() * d1_s1) * 0.5;
            let surface_density = delta_eps_epar_c - d_perp_prod * inv_eps1_minus_inv_eps2;
            let w_surf = measure_base * wf * if is_axisym { 2.0 * PI * x_q[0].max(0.0) } else { ly };
            mb_integral += u_dot_n_conj * surface_density * w_surf;
        }
        if facet_touched {
            interface_facets += 1;
        }
    }

    let g_om_mb_c = mb_integral * (-omega_geom / (2.0 * u_opt));

    let g_pe_c = g_om_pe_c * x_zpf;
    let g_mb_c = g_om_mb_c * x_zpf;
    let g_0_c = g_pe_c + g_mb_c;

    // Preserve exact signed real convention for real standing-wave / q=0 self-coupling,
    // and apply the standard Rakich / NumBAT phase-alignment gauge for complex traveling-wave Brillouin overlaps.
    let is_real_standing = q_ac == 0.0
        && m_mech == 0
        && !distinct_stokes_result
        && !flip_stokes_ey
        && g_0_c.im.abs() <= 1e-9 * g_0_c.re.abs().max(1e-30);
    let phase_ref = if is_real_standing {
        c(1.0, 0.0)
    } else {
        let ref_c = if g_pe_c.norm() >= g_mb_c.norm() { g_pe_c } else { g_mb_c };
        let mut ph = if ref_c.norm() > 1e-30 { c(ref_c.re, -ref_c.im) / ref_c.norm() } else { c(1.0, 0.0) };
        if (g_pe_c * ph).re + (g_mb_c * ph).re < 0.0 {
            ph = -ph;
        }
        ph
    };

    let g_om_pe = (g_om_pe_c * phase_ref).re;
    let g_om_mb = (g_om_mb_c * phase_ref).re;
    let g_om_tot = g_om_pe + g_om_mb;

    let g_pe_rad_s = (g_pe_c * phase_ref).re;
    let g_mb_rad_s = (g_mb_c * phase_ref).re;
    let g_0_rad_s = g_pe_rad_s + g_mb_rad_s;

    let g_pe_hz = g_pe_rad_s / (2.0 * PI);
    let g_mb_hz = g_mb_rad_s / (2.0 * PI);
    let g_0_hz = g_0_rad_s / (2.0 * PI);

    let g_pe_abs_hz = g_pe_c.norm() / (2.0 * PI);
    let g_mb_abs_hz = g_mb_c.norm() / (2.0 * PI);
    let g_0_abs_rad_s = g_0_c.norm();
    let g_0_abs_hz = g_0_abs_rad_s / (2.0 * PI);

    let pe_mb_phase_deg = if g_pe_c.norm() > 1e-30 && g_mb_c.norm() > 1e-30 {
        let ratio = g_mb_c * g_pe_c.conj();
        Some(ratio.im.atan2(ratio.re).to_degrees())
    } else {
        None
    };

    let q_mech = infer_q_mech(mech_result, opts.mechanical_mode_index, opts);
    let vg1 = infer_v_g(opt_result, opt_sol, opts.optical_mode_index, opts);
    let vg2 = infer_v_g(stokes_result, stokes_sol, stokes_idx, opts).or(vg1);
    let l_eff = if is_axisym { 2.0 * PI * r_eff_m.unwrap_or(1.0) } else { ly };

    let (sbs_gain_w_inv_m_inv, sbs_gain_pe_w_inv_m_inv, sbs_gain_mb_w_inv_m_inv) = match (vg1, vg2) {
        (Some(v1), Some(v2)) if dim == 2 && v1 > 0.0 && v2 > 0.0 && l_eff > 0.0 => {
            // Exact coupled-mode SBS peak gain G_B = 4 Q_m L |g_0|^2 / (hbar * omega * Omega_m * |v_gp * v_gs|),
            // reducing identically to Boyd Eq. (9.3.18) / Agrawal Eq. (9.1.7) and Wiederhecker et al. (2019).
            let pref = (4.0 * q_mech * l_eff) / (HBAR * omega_geom * omega_mech * v1 * v2);
            (Some(pref * g_0_c.norm_sqr()), Some(pref * g_pe_c.norm_sqr()), Some(pref * g_mb_c.norm_sqr()))
        }
        _ => (None, None, None),
    };

    let (q_pe_um2_inv, q_mb_um2_inv) = if dim == 2 && l_eff > 0.0 && int_u2_vol > 0.0 {
        let area_u2 = int_u2_vol / l_eff;
        let area_e1 = (u_opt_1 / EPS0) / l_eff;
        let area_e2 = (u_opt_2 / EPS0) / l_eff;
        let denom = (area_e1 * area_e2 * area_u2).sqrt();
        if denom > 0.0 && denom.is_finite() {
            let q_pe_c = pe_integral / (EPS0 * l_eff);
            let q_mb_c = mb_integral / (EPS0 * l_eff);
            let q_ref = if q_pe_c.norm() >= q_mb_c.norm() { q_pe_c } else { q_mb_c };
            let mut ph = if q_ref.norm() > 1e-30 { c(q_ref.re, -q_ref.im) / q_ref.norm() } else { c(1.0, 0.0) };
            if (q_pe_c * ph).re + (q_mb_c * ph).re < 0.0 {
                ph = -ph;
            }
            (Some((q_pe_c * ph).re / denom * 1e-12), Some((q_mb_c * ph).re / denom * 1e-12))
        } else {
            (None, None)
        }
    } else {
        (None, None)
    };

    Ok(OptomechanicsReport {
        optical_mode: opts.optical_mode_index + 1,
        stokes_mode: stokes_idx + 1,
        mechanical_mode: opts.mechanical_mode_index + 1,
        optical_freq_hz: f_pump,
        stokes_freq_hz: f_stokes,
        mechanical_freq_hz: f_mech,
        scattering: effective_scattering.as_str().into(),
        axisymmetric: is_axisym,
        acoustic_wavevector_rad_per_m: (dim == 2 && !is_axisym).then_some(q_ac),
        optical_azimuthal_order: m_pump_opt,
        stokes_azimuthal_order: m_stokes_opt,
        mechanical_azimuthal_order: m_mech_opt,
        phase_matched,
        r_eff_m,
        m_eff_kg: m_eff,
        x_zpf_m: x_zpf,
        u_opt_j: u_opt,
        g_om_pe_rad_s_per_m: g_om_pe,
        g_om_mb_rad_s_per_m: g_om_mb,
        g_om_rad_s_per_m: g_om_tot,
        g_om_hz_per_m: g_om_tot / (2.0 * PI),
        g_pe_rad_s,
        g_pe_hz,
        g_pe_abs_hz,
        g_mb_rad_s,
        g_mb_hz,
        g_mb_abs_hz,
        g_0_rad_s,
        g_0_hz,
        g_0_abs_rad_s,
        g_0_abs_hz,
        pe_mb_phase_deg,
        q_mech,
        sbs_gain_w_inv_m_inv,
        sbs_gain_pe_w_inv_m_inv,
        sbs_gain_mb_w_inv_m_inv,
        q_pe_um2_inv,
        q_mb_um2_inv,
        active_core_cells,
        interface_facets,
        cross_mesh: is_cross_mesh,
    })
}

/// True when [`OptomechanicsAnalysis`] can run on `result`.
pub fn optomechanics_applies(result: &SolveResult) -> bool {
    matches!(result.physics.as_str(), "ems" | "sms") && !result.solutions.is_empty()
}

/// The cross-mesh cavity optomechanics and Brillouin coupling analysis behind [`Analysis`].
pub struct OptomechanicsAnalysis;

impl Analysis for OptomechanicsAnalysis {
    fn id(&self) -> &'static str {
        "optomechanics"
    }

    fn name(&self) -> &'static str {
        "Optomechanical & Brillouin coupling (g_PE, g_MB, g_0, G_B)"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        optomechanics_applies(result)
    }

    fn run(&self, mesh: &Mesh, result: &SolveResult) -> Result<Value, Error> {
        self.run_with_params(mesh, result, &Value::Null)
    }

    fn run_with_params(&self, mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        let opts = OptomechanicsOptions::from_params(params)?;
        let stokes_res: Option<SolveResult> = match params.get("stokes_result").filter(|v| !v.is_null()) {
            Some(v) => Some(
                serde_json::from_value(v.clone())
                    .map_err(|e| Error::invalid(format!("invalid 'stokes_result' in params: {e}")))?,
            ),
            None => None,
        };
        if let Some(mech_res_val) = params.get("mechanical_result").filter(|v| !v.is_null()) {
            let mech_res: SolveResult = serde_json::from_value(mech_res_val.clone())
                .map_err(|e| Error::invalid(format!("invalid 'mechanical_result' in params: {e}")))?;
            let stokes_pair = stokes_res.as_ref().map(|r| (mesh, r));
            return Ok(optomechanics_with_stokes_meshes(mesh, result, stokes_pair, mesh, &mech_res, &opts)?.to_json());
        }
        if let Some(opt_res_val) = params.get("optical_result").filter(|v| !v.is_null()) {
            let opt_res: SolveResult = serde_json::from_value(opt_res_val.clone())
                .map_err(|e| Error::invalid(format!("invalid 'optical_result' in params: {e}")))?;
            let stokes_pair = stokes_res.as_ref().map(|r| (mesh, r));
            return Ok(optomechanics_with_stokes_meshes(mesh, &opt_res, stokes_pair, mesh, result, &opts)?.to_json());
        }
        Err(Error::invalid(
            "optomechanics analysis requires both optical ('ems') and mechanical ('sms') results (run via Engine::analyse_with or pass 'mechanical_result' / 'optical_result' in params)",
        ))
    }
}
