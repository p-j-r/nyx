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

/// Boltzmann constant $k_B$ ($\text{J}/\text{K}$, CODATA 2018 exact).
pub const KB: f64 = 1.380_649e-23;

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

/// Per-domain optical, photoelastic, mechanical stiffness/damping, and mass-density properties in the global wafer frame.
#[derive(Clone, Debug, PartialEq)]
pub struct OptomechanicsDomainMat {
    /// Relative permittivity tensor $\boldsymbol{\varepsilon}_r$ in global wafer axes `(x, y, z)`.
    pub eps_r: M3,
    /// Optional photoelastic Pockels tensor $p_{IJ}$ in global wafer axes (**textbook Voigt order** `(xx, yy, zz, yz, xz, xy)`).
    pub photoelastic: Option<M6>,
    /// Mass density $\rho$ ($\text{kg/m}^3$, `0.0` for vacuum/air cladding).
    pub rho: f64,
    /// Optional elastic stiffness tensor $C_{IJ}$ in global wafer axes (**textbook Voigt order** `(xx, yy, zz, yz, xz, xy)`, $\text{Pa}$).
    pub c6: Option<M6>,
    /// Optional dynamic phonon viscosity tensor $\eta_{IJ}$ in global wafer axes (**textbook Voigt order**, $\text{Pa}\cdot\text{s}$).
    pub eta6: Option<M6>,
    /// Combined dimensionless structural + cryogenic floor loss factor $\eta_{s,\text{eff}} = \eta_s + 1/Q_{m,\text{floor}} \ge 0$.
    pub loss_factor: f64,
    /// True if this domain represents an artificial absorbing layer (`Pml`) whose strain/dissipation must not contribute physical heating.
    pub is_pml: bool,
}

impl Default for OptomechanicsDomainMat {
    fn default() -> Self {
        Self {
            eps_r: iso_tensor(1.0),
            photoelastic: None,
            rho: 0.0,
            c6: None,
            eta6: None,
            loss_factor: 0.0,
            is_pml: false,
        }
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
    /// Optional uniform effective temperature $T$ ($\text{K}$) for Bose-Einstein phonon bath telemetry $n_{\text{th}}(T_{\text{eff}})$.
    pub temperature_k: Option<f64>,
    /// Optional nodal/cellwise temperature field $T(\mathbf{x})$ ($\text{K}$) on `mech_mesh` for acoustic kinetic-energy-weighted $T_{\text{eff}}$.
    pub temperature_field: Option<Vec<f64>>,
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
            temperature_k: None,
            temperature_field: None,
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
        if let Some(v) = obj.get("temperature_k").filter(|v| !v.is_null()) {
            let tk = v
                .as_f64()
                .filter(|&x| x >= 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("parameter 'temperature_k' must be a non-negative finite number"))?;
            opts.temperature_k = Some(tk);
        }
        if let Some(v) = obj.get("temperature_field").filter(|v| !v.is_null()) {
            let arr = v
                .as_array()
                .ok_or_else(|| Error::invalid("parameter 'temperature_field' must be an array of numbers"))?;
            let mut tf = Vec::with_capacity(arr.len());
            for (i, item) in arr.iter().enumerate() {
                let x = item
                    .as_f64()
                    .filter(|&val| val >= 0.0 && val.is_finite())
                    .ok_or_else(|| Error::invalid(format!("temperature_field[{i}] must be a finite number >= 0")))?;
                tf.push(x);
            }
            opts.temperature_field = Some(tf);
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
                let loss_factor = mobj.get("loss_factor").and_then(Value::as_f64).unwrap_or(0.0).max(0.0);
                let is_pml = mobj.get("is_pml").and_then(Value::as_bool).unwrap_or(false);
                let c6 = match mobj.get("c6").filter(|v| !v.is_null()) {
                    Some(cv) => Some(parse_m6_value(cv, &format!("domain_materials['{k}'].c6"))?),
                    None => None,
                };
                let eta6 = match mobj.get("eta6").filter(|v| !v.is_null()) {
                    Some(ev) => Some(parse_m6_value(ev, &format!("domain_materials['{k}'].eta6"))?),
                    None => None,
                };
                let mat = OptomechanicsDomainMat { eps_r, photoelastic, rho, c6, eta6, loss_factor, is_pml };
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

    fn resolve_mech_mat(&self, dom_id: i32) -> OptomechanicsDomainMat {
        if let Some(name) = self.mech_domain_names.get(&dom_id) {
            if let Some(m) = self.domain_materials.get(name) {
                return m.clone();
            }
        }
        if let Some(m) = self.domain_materials_by_id.get(&dom_id) {
            return m.clone();
        }
        OptomechanicsDomainMat::default()
    }

    fn resolve_mech_rho(&self, dom_id: i32) -> f64 {
        self.resolve_mech_mat(dom_id).rho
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
    /// Brillouin acoustic decay linewidth $\Gamma_B = \Omega_m / Q_m$ ($\text{rad/s}$).
    pub gamma_b_rad_s: Option<f64>,
    /// Brillouin acoustic full-width half-maximum linewidth $\Delta\nu_B = \Gamma_B / (2\pi)$ ($\text{Hz}$).
    pub gamma_b_hz: Option<f64>,
    /// Intrinsic material quality factor $Q_{\text{visc}}$ on non-PML physical domains from structural + cryogenic + viscous damping (`None` when lossless).
    pub q_visc: Option<f64>,
    /// Fraction $f_{\text{visc}} = \operatorname{clamp}(Q_m / Q_{\text{visc}}, 0, 1)$ of acoustic energy damped locally into heat vs lost to PML/anchor radiation.
    pub f_visc: Option<f64>,
    /// Acoustic kinetic-energy-weighted effective phonon bath temperature $T_{\text{eff}}$ ($\text{K}$) on non-PML physical domains.
    pub t_eff_k: Option<f64>,
    /// Thermal Bose-Einstein phonon occupation $n_{\text{th}}(T_{\text{eff}}) = (\exp(\hbar\Omega_m / k_B T_{\text{eff}}) - 1)^{-1}$ (telemetry only).
    pub n_th_phonons: Option<f64>,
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
            if let Some(gb) = self.gamma_b_rad_s {
                o.insert("gamma_b_rad_s".into(), json!(gb));
            }
            if let Some(gh) = self.gamma_b_hz {
                o.insert("gamma_b_hz".into(), json!(gh));
            }
            if let Some(qv) = self.q_visc {
                o.insert("q_visc".into(), json!(qv));
            }
            if let Some(fv) = self.f_visc {
                o.insert("f_visc".into(), json!(fv));
            }
            if let Some(teff) = self.t_eff_k {
                o.insert("t_eff_k".into(), json!(teff));
            }
            if let Some(nth) = self.n_th_phonons {
                o.insert("n_th_phonons".into(), json!(nth));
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

/// Returns `(q_mech, inferred_from_loss)` where `inferred_from_loss` is `true` if `q_mech` came from
/// explicit options or solver imaginary frequency / `Q` scalar, and `false` for the lossless `1000.0` default.
fn infer_q_mech(mech_result: &SolveResult, mode_idx: usize, opts: &OptomechanicsOptions) -> (f64, bool) {
    if let Some(q) = opts.q_mech.filter(|&q| q > 0.0 && q.is_finite()) {
        return (q, true);
    }
    let m1 = mode_idx + 1;
    let q_key = format!("Q{m1}");
    if let Some(q) = exact_scalar(mech_result, &q_key).filter(|&q| q > 0.0 && q < 1.0e9 && q.is_finite()) {
        return (q, true);
    }
    let f_re = exact_scalar(mech_result, &format!("f re {m1}"))
        .or_else(|| exact_scalar(mech_result, &format!("f{m1} (Hz)")))
        .unwrap_or(0.0);
    let f_im = exact_scalar(mech_result, &format!("f im {m1}")).unwrap_or(0.0);
    if f_re > 0.0 && f_im.abs() > 5.0e-10 * f_re {
        let q = f_re / (2.0 * f_im.abs());
        if q > 0.0 && q < 1.0e9 && q.is_finite() {
            return (q, true);
        }
    }
    if let Some([re, im]) = mech_result.solutions.get(mode_idx).and_then(|s| s.eigenvalue) {
        if re > 0.0 && im.abs() > 5.0e-10 * re {
            let q = re / (2.0 * im.abs());
            if q > 0.0 && q < 1.0e9 && q.is_finite() {
                return (q, true);
            }
        }
    }
    (1000.0, false)
}

#[inline]
fn quad_form_m6_re(m: &M6, s_tb: &[C; 6]) -> f64 {
    let mut acc = 0.0_f64;
    for a in 0..6 {
        let sc = s_tb[a].conj();
        for b in 0..6 {
            acc += m[a][b] * (sc * s_tb[b]).re;
        }
    }
    acc.max(0.0)
}

#[inline]
fn bose_einstein_occupation(omega_rad_s: f64, temp_k: f64) -> f64 {
    if !(omega_rad_s > 0.0 && temp_k > 0.0 && temp_k.is_finite()) {
        return 0.0;
    }
    let x = (HBAR * omega_rad_s) / (KB * temp_k);
    if x > 700.0 {
        0.0
    } else if x < 1.0e-8 {
        (1.0 / x) - 0.5 + x / 12.0
    } else {
        1.0 / x.exp_m1()
    }
}

#[inline]
fn prolongate_p1_to_order(mesh: &Discretisation, q_p1: Vec<f64>, target_order: usize) -> Vec<f64> {
    if target_order <= 1 {
        return q_p1;
    }
    let nv = mesh.n_points();
    let edges = mesh.edges();
    let mut out = Vec::with_capacity(nv + edges.len());
    out.extend_from_slice(&q_p1);
    for &(a, b) in edges {
        out.push(0.5 * (q_p1[a as usize] + q_p1[b as usize]));
    }
    out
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
    Ok(optomechanics_with_stokes_meshes_core(opt_mesh, opt_result, stokes, mech_mesh, mech_result, opts)?.0)
}

#[derive(Clone, Debug)]
struct MechDissipationData {
    b_diss_p1: Vec<f64>,
    b_kin_p1: Vec<f64>,
    m_v_p1: Vec<f64>,
    phys_cells: Vec<bool>,
    d_mat_tot: f64,
    w_el_tot: f64,
    m_eff_phys: f64,
    q_from_loss: bool,
    l_eff: f64,
    dim: usize,
}

fn optomechanics_with_stokes_meshes_core(
    opt_mesh: &Mesh,
    opt_result: &SolveResult,
    stokes: Option<(&Mesh, &SolveResult)>,
    mech_mesh: &Mesh,
    mech_result: &SolveResult,
    opts: &OptomechanicsOptions,
) -> Result<(OptomechanicsReport, MechDissipationData), Error> {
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

    // 2. Compute modal effective mass m_eff = \int \rho |\tilde{u}|^2 dV, int |\tilde{u}|^2 dV, x_zpf,
    //    and non-PML physical domain mechanical dissipation + kinetic-energy-weighted bath temperature T_eff
    let nv_mech = mech_disc.n_points();
    let ndof_mech = mech_disc.n_dofs(mech_order);
    let temp_field_len = opts.temperature_field.as_ref().map(Vec::len);
    if let Some(len) = temp_field_len {
        if len != nv_mech && len != ndof_mech && len != nc_mech {
            return Err(Error::invalid(format!(
                "temperature_field length {len} does not match mechanical P1 nodes ({nv_mech}), P{mech_order} DOFs ({ndof_mech}), or cells ({nc_mech})"
            )));
        }
    }
    let mut t_dofs_buf = Vec::new();
    let mut b_diss_p1 = vec![0.0_f64; nv_mech];
    let mut b_kin_p1 = vec![0.0_f64; nv_mech];
    let mut m_v_p1 = vec![0.0_f64; nv_mech];
    let mut phys_cells = vec![false; nc_mech];
    let mut d_mat_tot = 0.0_f64;
    let mut w_el_tot = 0.0_f64;
    let mut m_eff_phys = 0.0_f64;
    let mut t_eff_num = 0.0_f64;
    let mut t_eff_den = 0.0_f64;

    let mut m_eff = 0.0_f64;
    let mut int_u2_vol = 0.0_f64;
    for ci in 0..nc_mech {
        let dom = mech_disc.cell_labels[ci];
        if mech_outside.contains(&dom) {
            continue;
        }
        let mmat = opts.resolve_mech_mat(dom);
        let rho = mmat.rho;
        if rho <= 0.0 {
            continue;
        }
        let is_physical_diss = !mmat.is_pml;
        if is_physical_diss {
            phys_cells[ci] = true;
        }
        let has_mat_tensor = is_physical_diss && (mmat.c6.is_some() || mmat.eta6.is_some());
        if is_physical_diss && temp_field_len == Some(ndof_mech) && ndof_mech != nv_mech {
            mech_disc.cell_dofs(ci, mech_order, &mut t_dofs_buf);
        }
        let cv = mech_disc.cell(ci);
        for (q, (lam, &wq)) in mech_q_lam.iter().zip(&mech_q_w).enumerate() {
            let mut x_q = [0.0_f64; 3];
            for (v_i, &v) in cv.iter().enumerate() {
                let p = mech_disc.point(v as usize);
                for (k, xk) in x_q.iter_mut().enumerate().take(dim) {
                    *xk += lam[v_i] * p[k];
                }
            }
            let r_q = if is_axisym { x_q[0].max(0.0) } else { 1.0 };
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
            if is_physical_diss {
                let e_kin_q = rho * u_norm_sq;
                let (w_el_q, d_loc) = if has_mat_tensor {
                    let s_w = eval_complex_strain_at(
                        &mech_disc,
                        &mech_geo,
                        mech_order,
                        &u_cell,
                        ci,
                        lam,
                        is_axisym,
                        q_ac,
                        m_mech,
                        &x_q,
                    );
                    let s_tb = [s_w[0], s_w[1], s_w[2], s_w[4], s_w[5], s_w[3]];
                    let s_c_s = mmat.c6.as_ref().map_or(0.0, |c6| quad_form_m6_re(c6, &s_tb));
                    let s_eta_s = mmat.eta6.as_ref().map_or(0.0, |eta6| quad_form_m6_re(eta6, &s_tb));
                    let w_e = 0.25 * s_c_s;
                    let d_l = 0.5 * omega_mech * (mmat.loss_factor * s_c_s + omega_mech * s_eta_s);
                    (w_e, d_l)
                } else {
                    (0.0, 0.0)
                };
                w_el_tot += vol_q * w_el_q;
                d_mat_tot += vol_q * d_loc;
                m_eff_phys += vol_q * e_kin_q;
                for (v_i, &v) in cv.iter().enumerate() {
                    let w_v = vol_q * lam[v_i];
                    let vid = v as usize;
                    m_v_p1[vid] += w_v;
                    b_diss_p1[vid] += w_v * d_loc;
                    b_kin_p1[vid] += w_v * e_kin_q;
                }
                let t_q = if let Some(tf) = opts.temperature_field.as_ref() {
                    if tf.len() == ndof_mech && ndof_mech != nv_mech {
                        Some((0..nloc_mech).map(|a| mech_q_n[q][a] * tf[t_dofs_buf[a]]).sum::<f64>())
                    } else if tf.len() == nv_mech {
                        Some((0..=dim).map(|v_i| lam[v_i] * tf[cv[v_i] as usize]).sum::<f64>())
                    } else {
                        Some(tf[ci])
                    }
                } else {
                    opts.temperature_k
                };
                if let Some(tq) = t_q.filter(|x| x.is_finite() && *x >= 0.0) {
                    t_eff_num += vol_q * e_kin_q * tq;
                    t_eff_den += vol_q * e_kin_q;
                }
                m_eff += rho * vol_q * u_norm_sq;
                int_u2_vol += vol_q * u_norm_sq;
            }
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

    let (q_mech, q_from_loss) = infer_q_mech(mech_result, opts.mechanical_mode_index, opts);
    let gamma_b_rad_s = (q_from_loss && q_mech > 0.0).then_some(omega_mech / q_mech);
    let gamma_b_hz = gamma_b_rad_s.map(|g| g / (2.0 * PI));
    let w_ref = if w_el_tot > 0.0 { w_el_tot } else { 0.25 * omega_mech * omega_mech * m_eff_phys };
    let q_visc =
        (w_ref > 0.0 && d_mat_tot > 0.0).then(|| 2.0 * omega_mech * w_ref / d_mat_tot).filter(|&q| q > 0.0 && q.is_finite());
    let f_visc = q_visc.and_then(|qv| q_from_loss.then(|| (q_mech / qv).clamp(0.0, 1.0)));
    let t_eff_k = if t_eff_den > 0.0 { Some(t_eff_num / t_eff_den) } else { opts.temperature_k };
    let n_th_phonons = t_eff_k.map(|t| bose_einstein_occupation(omega_mech, t));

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

    let report = OptomechanicsReport {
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
        gamma_b_rad_s,
        gamma_b_hz,
        q_visc,
        f_visc,
        t_eff_k,
        n_th_phonons,
        sbs_gain_w_inv_m_inv,
        sbs_gain_pe_w_inv_m_inv,
        sbs_gain_mb_w_inv_m_inv,
        q_pe_um2_inv,
        q_mb_um2_inv,
        active_core_cells,
        interface_facets,
        cross_mesh: is_cross_mesh,
    };
    let diss = MechDissipationData {
        b_diss_p1,
        b_kin_p1,
        m_v_p1,
        phys_cells,
        d_mat_tot,
        w_el_tot,
        m_eff_phys,
        q_from_loss,
        l_eff,
        dim,
    };
    Ok((report, diss))
}

/// Parameters for computing spatially resolved Brillouin phonon heating $Q_{\text{SBS}}(\mathbf{x})$
/// from [`compute_brillouin_phonon_heating`].
#[derive(Clone, Debug, Default)]
pub struct BrillouinHeatingParams {
    /// Optical pump power $P_p$ ($\text{W}$). Must be `> 0` for non-zero heating.
    pub pump_power_w: f64,
    /// Optical Stokes (or anti-Stokes) power $P_s$ ($\text{W}$). Must be `> 0` for non-zero heating.
    pub stokes_power_w: f64,
    /// Interaction length $L$ ($\text{m}$) for 2D planar waveguide pump-depletion cap (defaults to `1.0` m when omitted).
    pub length_m: Option<f64>,
    /// Optional explicit total mechanical quality factor $Q_m$ override (uses solver loss when `None`, never silent `1000.0`).
    pub q_mech_override: Option<f64>,
    /// Optional explicit local viscous heating fraction $f_{\text{visc}} \in [0, 1]$ override.
    pub f_visc_override: Option<f64>,
    /// When `true`, evaluates coherent anti-Stokes phonon annihilation (cooling), clamped by $n_{\text{mech}} \ge 0$.
    pub anti_stokes: bool,
}

/// Spatially resolved Brillouin phonon heat source $Q_{\text{SBS}}$ on the mechanical mesh plus Manley-Rowe telemetry.
#[derive(Clone, Debug)]
pub struct BrillouinHeatingField {
    /// Volumetric heat source density $Q_{\text{SBS}}(\mathbf{x})$ ($\text{W/m}^3$) at `mech_mesh` P1 vertices.
    pub q_sbs_p1: Vec<f64>,
    /// Discontinuous per-cell P1 corner heat source density (`nc * (dim + 1)`, $\text{W/m}^3$), zero on PML/outside cells.
    pub q_sbs_cell_p1: Vec<f64>,
    /// Total Brillouin acoustic power $P_{\text{SBS}}$ ($\text{W}$ in axisymmetric; $\text{W}$ over `length_m` in 2D planar).
    pub p_sbs_w: f64,
    /// Total Brillouin acoustic linear power $P'_{\text{SBS}}$ ($\text{W/m}$) in 2D planar waveguide; `None` in axisymmetric.
    pub p_sbs_w_per_m: Option<f64>,
    /// Local lattice heat power $P_{\text{heat}} = f_{\text{visc}} P_{\text{SBS}}$ ($\text{W}$).
    pub p_heat_w: f64,
    /// Local lattice linear heat power $P'_{\text{heat}} = f_{\text{visc}} P'_{\text{SBS}}$ ($\text{W/m}$) in 2D planar; `None` in axisymmetric.
    pub p_heat_w_per_m: Option<f64>,
    /// Effective stimulated Brillouin gain $G_B$ ($\text{W}^{-1}\text{m}^{-1}$) used.
    pub sbs_gain_w_inv_m_inv: f64,
    /// Total mechanical quality factor $Q_m$ used (`0.0` when lossless without override).
    pub q_mech_total: f64,
    /// Intrinsic material viscous/structural quality factor $Q_{\text{visc}}$ on physical non-PML domains.
    pub q_visc: Option<f64>,
    /// Fraction $f_{\text{visc}} = \operatorname{clamp}(Q_m / Q_{\text{visc}}, 0, 1)$ dissipated into physical heat.
    pub f_visc: f64,
    /// Brillouin acoustic decay linewidth $\Gamma_B = \Omega_m / Q_m$ ($\text{rad/s}$).
    pub gamma_b_rad_s: f64,
    /// Brillouin acoustic FWHM linewidth $\Delta\nu_B = \Gamma_B / (2\pi)$ ($\text{Hz}$).
    pub gamma_b_hz: f64,
    /// Kinetic-energy-weighted effective phonon bath temperature $T_{\text{eff}}$ ($\text{K}$).
    pub t_eff_k: Option<f64>,
    /// Thermal Bose-Einstein phonon occupation $n_{\text{th}}(T_{\text{eff}})$ (telemetry only).
    pub n_th_phonons: Option<f64>,
    /// Maximum magnitude $\max_v |Q_{\text{SBS}}(v)|$ ($\text{W/m}^3$) across mechanical P1 nodes.
    pub peak_q_sbs_w_per_m3: f64,
    /// Full optomechanics & Brillouin coupling report from the same evaluation.
    pub report: OptomechanicsReport,
}

impl BrillouinHeatingField {
    /// Prolongates `q_sbs_p1` from P1 vertices to `target_order` nodal DOFs on `mech_mesh`.
    pub fn prolongate_to_order(&self, mech_mesh: &Mesh, target_order: usize) -> Result<Vec<f64>, Error> {
        let disc = discretise(mech_mesh)?;
        Ok(prolongate_p1_to_order(&disc, self.q_sbs_p1.clone(), target_order))
    }

    /// Prolongates `q_sbs_cell_p1` (zero on PML/outside cells) to `nc * disc.nloc(target_order)` per-cell DOFs.
    pub fn prolongate_cell_to_order(&self, mech_mesh: &Mesh, target_order: usize) -> Result<Vec<f64>, Error> {
        if target_order <= 1 {
            return Ok(self.q_sbs_cell_p1.clone());
        }
        let disc = discretise(mech_mesh)?;
        let nc = disc.n_cells();
        let nloc_p1 = disc.dim + 1;
        let nloc_tgt = disc.nloc(target_order);
        let nv = disc.n_points();
        let edges = disc.edges();
        let mut out = vec![0.0_f64; nc * nloc_tgt];
        let mut dofs = Vec::new();
        for ci in 0..nc {
            let src = &self.q_sbs_cell_p1[ci * nloc_p1..(ci + 1) * nloc_p1];
            if src.iter().all(|&v| v == 0.0) {
                continue;
            }
            let cv = disc.cell(ci);
            disc.cell_dofs(ci, target_order, &mut dofs);
            for (a, &gd) in dofs.iter().take(nloc_tgt).enumerate() {
                out[ci * nloc_tgt + a] = if gd < nv {
                    cv.iter().position(|&v| v as usize == gd).map_or(0.0, |pos| src[pos])
                } else {
                    let (va, vb) = edges[gd - nv];
                    match (cv.iter().position(|&v| v == va), cv.iter().position(|&v| v == vb)) {
                        (Some(pa), Some(pb)) => 0.5 * (src[pa] + src[pb]),
                        _ => 0.0,
                    }
                };
            }
        }
        Ok(out)
    }
}

/// Evaluates cross-mesh Brillouin optomechanical coupling together with the spatially resolved
/// phonon heat source $Q_{\text{SBS}}(\mathbf{x})$ ($\text{W/m}^3$) on non-PML physical domains of `mech_mesh`.
///
/// Enforces the 2nd law of thermodynamics (`Q_SBS = 0` identically when `pump_power_w <= 0`,
/// `stokes_power_w <= 0`, or material + solve are lossless without explicit override), exact
/// Manley-Rowe phonon-to-photon energy partitioning with pump-depletion cap, and anti-Stokes
/// ground-state positivity clamping ($n_{\text{mech}} \ge 0$).
pub fn compute_brillouin_phonon_heating(
    opt_mesh: &Mesh,
    opt_result: &SolveResult,
    stokes: Option<(&Mesh, &SolveResult)>,
    mech_mesh: &Mesh,
    mech_result: &SolveResult,
    opts: &OptomechanicsOptions,
    params: &BrillouinHeatingParams,
) -> Result<BrillouinHeatingField, Error> {
    let (mut report, diss) = optomechanics_with_stokes_meshes_core(
        opt_mesh,
        opt_result,
        stokes,
        mech_mesh,
        mech_result,
        opts,
    )?;
    let mech_disc = discretise(mech_mesh)?;
    let nv = diss.m_v_p1.len();
    let nc = diss.phys_cells.len();
    let nloc_p1 = diss.dim + 1;

    let Some(g_b_report) = report.sbs_gain_w_inv_m_inv.filter(|&g| g.is_finite() && g >= 0.0) else {
        return Err(Error::invalid(
            "Brillouin phonon heating requires a 2D waveguide or axisymmetric study with finite SBS gain G_B",
        ));
    };

    let q_ov = params.q_mech_override.filter(|&q| q > 0.0 && q.is_finite());
    let has_total_q = diss.q_from_loss || q_ov.is_some();
    let omega_pump = 2.0 * PI * report.optical_freq_hz;
    let omega_stokes = 2.0 * PI * report.stokes_freq_hz;
    let omega_mech = 2.0 * PI * report.mechanical_freq_hz;

    let zero_field = |q_mech_total: f64, f_visc: f64, g_b: f64, gamma_b: f64, rep: OptomechanicsReport| {
        BrillouinHeatingField {
            q_sbs_p1: vec![0.0_f64; nv],
            q_sbs_cell_p1: vec![0.0_f64; nc * nloc_p1],
            p_sbs_w: 0.0,
            p_sbs_w_per_m: (!rep.axisymmetric).then_some(0.0),
            p_heat_w: 0.0,
            p_heat_w_per_m: (!rep.axisymmetric).then_some(0.0),
            sbs_gain_w_inv_m_inv: g_b,
            q_mech_total,
            q_visc: rep.q_visc,
            f_visc,
            gamma_b_rad_s: gamma_b,
            gamma_b_hz: gamma_b / (2.0 * PI),
            t_eff_k: rep.t_eff_k,
            n_th_phonons: rep.n_th_phonons,
            peak_q_sbs_w_per_m3: 0.0,
            report: rep,
        }
    };

    if !has_total_q {
        report.gamma_b_rad_s = None;
        report.gamma_b_hz = None;
        report.f_visc = Some(0.0);
        return Ok(zero_field(0.0, 0.0, 0.0, 0.0, report));
    }

    let q_total = q_ov.unwrap_or(report.q_mech);
    let g_b_eff = if report.q_mech > 0.0 { g_b_report * (q_total / report.q_mech) } else { 0.0 };
    let gamma_b = omega_mech / q_total;
    report.q_mech = q_total;
    report.gamma_b_rad_s = Some(gamma_b);
    report.gamma_b_hz = Some(gamma_b / (2.0 * PI));
    report.sbs_gain_w_inv_m_inv = Some(g_b_eff);

    let f_visc = if let Some(fv) = params.f_visc_override.filter(|x| x.is_finite()) {
        fv.clamp(0.0, 1.0)
    } else if let Some(qv) = report.q_visc.filter(|&q| q > 0.0 && q.is_finite()) {
        (q_total / qv).clamp(0.0, 1.0)
    } else {
        0.0
    };
    report.f_visc = Some(f_visc);

    let p_p = params.pump_power_w;
    let p_s = params.stokes_power_w;
    if !(p_p > 0.0 && p_p.is_finite() && p_s > 0.0 && p_s.is_finite()) || f_visc <= 0.0 || g_b_eff <= 0.0 {
        return Ok(zero_field(q_total, f_visc, g_b_eff, gamma_b, report));
    }

    let shape_diss_sum: f64 = diss.b_diss_p1.iter().sum();
    let (shape_p1, shape_sum) = if shape_diss_sum > 0.0 && shape_diss_sum.is_finite() {
        (&diss.b_diss_p1, shape_diss_sum)
    } else if params.f_visc_override.is_some() {
        let kin_sum: f64 = diss.b_kin_p1.iter().sum();
        if !(kin_sum > 0.0 && kin_sum.is_finite()) {
            return Ok(zero_field(q_total, 0.0, g_b_eff, gamma_b, report));
        }
        (&diss.b_kin_p1, kin_sum)
    } else {
        return Ok(zero_field(q_total, 0.0, g_b_eff, gamma_b, report));
    };

    let p_mr_cap_w = ((omega_mech / omega_pump) * p_p).max(0.0);
    let (p_sbs_w, p_sbs_w_per_m, p_heat_w, p_heat_w_per_m, q_vol_target) = if report.axisymmetric {
        let l_loop = diss.l_eff;
        let p_raw_w = (omega_mech / omega_stokes) * g_b_eff * p_p * p_s * l_loop;
        let p_signed_w = if params.anti_stokes {
            let n_th = report.n_th_phonons.unwrap_or(0.0).max(0.0);
            let p_cool_max = (HBAR * omega_mech * gamma_b * n_th).max(0.0);
            -p_raw_w.min(p_cool_max).min(p_mr_cap_w).max(0.0)
        } else {
            p_raw_w.min(p_mr_cap_w).max(0.0)
        };
        let p_h_w = f_visc * p_signed_w;
        (p_signed_w, None, p_h_w, None, p_h_w)
    } else {
        let l_int = params.length_m.filter(|&l| l > 0.0 && l.is_finite()).unwrap_or(1.0);
        let p_raw_per_m = (omega_mech / omega_stokes) * g_b_eff * p_p * p_s;
        let p_cap_per_m = p_mr_cap_w / l_int;
        let p_signed_per_m = if params.anti_stokes {
            let n_th = report.n_th_phonons.unwrap_or(0.0).max(0.0);
            let p_cool_max_per_m = (HBAR * omega_mech * gamma_b * n_th).max(0.0) / l_int;
            -p_raw_per_m.min(p_cool_max_per_m).min(p_cap_per_m).max(0.0)
        } else {
            p_raw_per_m.min(p_cap_per_m).max(0.0)
        };
        let p_h_per_m = f_visc * p_signed_per_m;
        let p_tot_w = p_signed_per_m * l_int;
        let p_h_tot_w = p_h_per_m * l_int;
        // Scale by `diss.l_eff` so cancelling against `m_v_p1` yields 2D areal integral = `p_h_per_m`.
        (p_tot_w, Some(p_signed_per_m), p_h_tot_w, Some(p_h_per_m), p_h_per_m * diss.l_eff)
    };

    let mut q_sbs_p1 = vec![0.0_f64; nv];
    let mut peak_q = 0.0_f64;
    let inv_sum = 1.0 / shape_sum;
    for vid in 0..nv {
        let mv = diss.m_v_p1[vid];
        if mv > 0.0 {
            let qv = q_vol_target * (shape_p1[vid] * inv_sum) / mv;
            q_sbs_p1[vid] = qv;
            peak_q = peak_q.max(qv.abs());
        }
    }
    let mut q_sbs_cell_p1 = vec![0.0_f64; nc * nloc_p1];
    for ci in 0..nc {
        if diss.phys_cells[ci] {
            let cv = mech_disc.cell(ci);
            for (a, &v) in cv.iter().take(nloc_p1).enumerate() {
                q_sbs_cell_p1[ci * nloc_p1 + a] = q_sbs_p1[v as usize];
            }
        }
    }
    let _ = diss.d_mat_tot + diss.w_el_tot + diss.m_eff_phys;

    Ok(BrillouinHeatingField {
        q_sbs_p1,
        q_sbs_cell_p1,
        p_sbs_w,
        p_sbs_w_per_m,
        p_heat_w,
        p_heat_w_per_m,
        sbs_gain_w_inv_m_inv: g_b_eff,
        q_mech_total: q_total,
        q_visc: report.q_visc,
        f_visc,
        gamma_b_rad_s: gamma_b,
        gamma_b_hz: gamma_b / (2.0 * PI),
        t_eff_k: report.t_eff_k,
        n_th_phonons: report.n_th_phonons,
        peak_q_sbs_w_per_m3: peak_q,
        report,
    })
}

/// Tracks the mode in `candidate` whose spatial eigenfield has the largest complex inner-product
/// overlap $O_j = |\langle \mathbf{F}_{\text{ref}}, \mathbf{F}_j \rangle|^2 / (\|\mathbf{F}_{\text{ref}}\|^2 \|\mathbf{F}_j\|^2)$
/// with mode `ref_mode_idx` in `reference` on the same mesh, returning `(best_mode_index, overlap)`.
pub fn track_mode_index(
    mesh: &Mesh,
    reference: &SolveResult,
    ref_mode_idx: usize,
    candidate: &SolveResult,
) -> Result<(usize, f64), Error> {
    let ref_sol = reference.solutions.get(ref_mode_idx).ok_or_else(|| {
        Error::invalid(format!(
            "track_mode_index: reference mode {} out of bounds ({} solution(s))",
            ref_mode_idx + 1,
            reference.solutions.len()
        ))
    })?;
    if candidate.solutions.is_empty() {
        return Err(Error::invalid("track_mode_index: candidate SolveResult has no solutions"));
    }

    let disc = discretise(mesh)?;
    let geo = geometry(&disc);
    let nc = disc.n_cells();
    let ref_order = reference.field_sample_order();
    let cand_order = candidate.field_sample_order();
    let outside: BTreeSet<i32> = FieldFrame::of(reference).map(|f| f.outside.into_iter().collect()).unwrap_or_default();

    let extract_vec_cell = |res: &SolveResult, sol: &Solution, order: usize| -> Result<Vec<[C; 3]>, Error> {
        if res.physics == "sms" {
            extract_mechanical_cell_u(&disc, order, sol)
        } else if res.physics == "ems" {
            let is_real_wg =
                res.study == "modes" && sol.cell_fields.iter().find(|f| f.name == "Ey").is_some_and(|f| f.im.is_empty());
            extract_optical_cell_e(&disc, order, sol, is_real_wg)
        } else {
            let nloc = disc.nloc(order);
            let total = nc * nloc;
            if let Some(cf) = sol.cell_fields.first() {
                if cf.re.len() == total {
                    return Ok((0..total)
                        .map(|i| [c(cf.re[i], cf.im.get(i).copied().unwrap_or(0.0)), c(0.0, 0.0), c(0.0, 0.0)])
                        .collect());
                }
            }
            if let Some(f) = sol.fields.first() {
                if f.values.len() == disc.n_dofs(order) {
                    let cv = femcore::fem::cell_values_at_nodes(&disc, &f.values, order);
                    return Ok(cv.into_iter().map(|v| [c(v, 0.0), c(0.0, 0.0), c(0.0, 0.0)]).collect());
                }
            }
            Err(Error::invalid(format!("track_mode_index: unsupported physics '{}'", res.physics)))
        }
    };

    let ref_cell = extract_vec_cell(reference, ref_sol, ref_order)?;
    let nloc_ref = disc.nloc(ref_order);
    let nloc_cand = disc.nloc(cand_order);
    let q_order = (ref_order + cand_order).max(2);
    let qr = quad_rule(disc.dim, q_order);
    let n_ref: Vec<Vec<f64>> = qr.lam.iter().map(|l| shape(l, ref_order).0).collect();
    let n_cand: Vec<Vec<f64>> = qr.lam.iter().map(|l| shape(l, cand_order).0).collect();

    let eval_mode_pts = |cell_vals: &[[C; 3]], nloc: usize, basis: &[Vec<f64>]| -> (Vec<[C; 3]>, Vec<f64>, f64) {
        let nq = qr.w.len();
        let mut pts = Vec::with_capacity(nc * nq);
        let mut wts = Vec::with_capacity(nc * nq);
        let mut norm_sq = 0.0_f64;
        for ci in 0..nc {
            if outside.contains(&disc.cell_labels[ci]) {
                continue;
            }
            let base = ci * nloc;
            for (q, &wq) in qr.w.iter().enumerate() {
                let mut v = [c(0.0, 0.0); 3];
                for a in 0..nloc {
                    let na = basis[q][a];
                    let ca = cell_vals[base + a];
                    v[0] += ca[0] * na;
                    v[1] += ca[1] * na;
                    v[2] += ca[2] * na;
                }
                let wt = geo.vol[ci] * wq;
                norm_sq += wt * (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr());
                pts.push(v);
                wts.push(wt);
            }
        }
        (pts, wts, norm_sq)
    };

    let (ref_pts, wts, ref_norm_sq) = eval_mode_pts(&ref_cell, nloc_ref, &n_ref);
    if !(ref_norm_sq > 0.0 && ref_norm_sq.is_finite()) {
        return Ok((ref_mode_idx.min(candidate.solutions.len() - 1), 0.0));
    }

    let mut best_idx = 0usize;
    let mut best_overlap = -1.0_f64;
    for (j, cand_sol) in candidate.solutions.iter().enumerate() {
        let cand_cell = extract_vec_cell(candidate, cand_sol, cand_order)?;
        let (cand_pts, _, cand_norm_sq) = eval_mode_pts(&cand_cell, nloc_cand, &n_cand);
        if !(cand_norm_sq > 0.0 && cand_norm_sq.is_finite()) {
            continue;
        }
        let mut ip = c(0.0, 0.0);
        for ((rv, cv), &wt) in ref_pts.iter().zip(&cand_pts).zip(&wts) {
            let dot = rv[0].conj() * cv[0] + rv[1].conj() * cv[1] + rv[2].conj() * cv[2];
            ip += dot * wt;
        }
        let overlap = (ip.norm_sqr() / (ref_norm_sq * cand_norm_sq)).clamp(0.0, 1.0);
        if overlap > best_overlap {
            best_overlap = overlap;
            best_idx = j;
        }
    }

    Ok((best_idx, best_overlap.max(0.0)))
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
