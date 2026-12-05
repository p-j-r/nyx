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
use femcore::fem_mixed::{
    facet_lagrange_shape, facet_rule_mixed, facet_vertices_to_cell_ref, lagrange_nloc, lagrange_shape,
    lagrange_shape_into, quad_rule_mixed, quad_rules_mixed_table, IsoparametricCell, LagrangeSpace,
    MixedLagrangeDofMap,
};
use femcore::linalg::csr::{c, C};
use femcore::material::coupled::delta_eps_eo_pe;
use femcore::material::{iso_tensor, M3, M6};
use femcore::mesh::cells::CellType;
use femcore::mesh::mixed::{
    cell_local_edges, cell_local_quad_faces, cell_local_tri_faces, FacetType, MixedDiscretisation, QUAD_EDGES,
};
use femcore::optical::{fine_rule, C0, EPS0};
use femcore::transfer::{same_mixed_mesh, BoundaryIndex, SourceMesh, TransferIndex, TransferOptions};
use nyx_physics::{Error, FieldFrame, Mesh, Solution, SolveResult};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

/// Reduced Planck constant $\hbar$ ($\text{J}\cdot\text{s}$, CODATA 2018 exact).
pub const HBAR: f64 = 1.054_571_817e-34;

/// Boltzmann constant $k_B$ ($\text{J}/\text{K}$, CODATA 2018 exact).
pub const KB: f64 = 1.380_649e-23;

/// Mechanical frequency ceiling (Hz) at or below which an eigenmode is treated as a rigid-body mode (`P9-6`).
pub const RIGID_BODY_FREQ_THRESHOLD_HZ: f64 = 1.0e3;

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
    /// When `true`, scans all mechanical solutions in `mech_result` and returns a ranked summary table (`P9-3`).
    pub scan_modes: bool,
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
            scan_modes: false,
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

fn parse_mode_index_pair(
    obj: &serde_json::Map<String, Value>,
    one_based_key: &str,
    zero_based_key: &str,
) -> Result<Option<usize>, Error> {
    let v1 = obj.get(one_based_key).filter(|v| !v.is_null());
    let v0 = obj.get(zero_based_key).filter(|v| !v.is_null());
    match (v1, v0) {
        (Some(_), Some(_)) => Err(Error::invalid(format!(
            "parameters '{one_based_key}' (1-based) and '{zero_based_key}' (0-based) are mutually exclusive"
        ))),
        (Some(v), None) => {
            let idx = v.as_u64().ok_or_else(|| {
                Error::invalid(format!("parameter '{one_based_key}' must be a positive 1-based integer (>= 1)"))
            })?;
            if idx == 0 {
                return Err(Error::invalid(format!(
                    "parameter '{one_based_key}' is 1-based (got 0); pass >= 1 or use 0-based '{zero_based_key}'"
                )));
            }
            Ok(Some((idx - 1) as usize))
        }
        (None, Some(v)) => {
            let idx = v.as_u64().ok_or_else(|| {
                Error::invalid(format!("parameter '{zero_based_key}' must be a non-negative 0-based integer (>= 0)"))
            })?;
            Ok(Some(idx as usize))
        }
        (None, None) => Ok(None),
    }
}

impl OptomechanicsOptions {
    /// Parses [`OptomechanicsOptions`] from a JSON parameter object.
    pub fn from_params(params: &Value) -> Result<Self, Error> {
        let mut opts = Self::default();
        let Some(obj) = params.as_object() else {
            return Ok(opts);
        };
        if let Some(idx) = parse_mode_index_pair(obj, "optical_mode", "optical_mode_index")? {
            opts.optical_mode_index = idx;
        }
        if let Some(idx) = parse_mode_index_pair(obj, "stokes_mode", "stokes_mode_index")? {
            opts.stokes_mode_index = Some(idx);
        }
        if let Some(idx) = parse_mode_index_pair(obj, "mechanical_mode", "mechanical_mode_index")? {
            opts.mechanical_mode_index = idx;
        }
        if let Some(v) = obj.get("scan_modes").filter(|v| !v.is_null()) {
            opts.scan_modes = v.as_bool().ok_or_else(|| Error::invalid("parameter 'scan_modes' must be a boolean"))?;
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
    /// 0-based optical pump mode index.
    pub optical_mode_index: usize,
    /// 1-based optical Stokes mode index.
    pub stokes_mode: usize,
    /// 0-based optical Stokes mode index.
    pub stokes_mode_index: usize,
    /// 1-based mechanical mode index.
    pub mechanical_mode: usize,
    /// 0-based mechanical mode index.
    pub mechanical_mode_index: usize,
    /// True when mechanical frequency is at or below [`RIGID_BODY_FREQ_THRESHOLD_HZ`] (rigid-body mode).
    pub is_rigid_body: bool,
    /// Diagnostic warning (for example rigid-body mode suppression).
    pub warning: Option<String>,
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
            "optical_mode_index": self.optical_mode_index,
            "stokes_mode": self.stokes_mode,
            "stokes_mode_index": self.stokes_mode_index,
            "mechanical_mode": self.mechanical_mode,
            "mechanical_mode_index": self.mechanical_mode_index,
            "is_rigid_body": self.is_rigid_body,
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
            if let Some(ref warn) = self.warning {
                o.insert("warning".into(), json!(warn));
            }
        }
        v
    }
}

fn infer_solution_space(
    disc: &MixedDiscretisation,
    sol: &Solution,
    result: &SolveResult,
    cf_names: &[&str],
    nodal_names: &[&str],
) -> Result<LagrangeSpace, Error> {
    for &name in cf_names {
        if let Some(cf) = sol.cell_fields.iter().find(|f| f.name == name) {
            return crate::infer_cell_field_space(disc, cf.nloc);
        }
    }
    let preferred = if result.field_sample_order() <= 1 {
        [LagrangeSpace::Order1, LagrangeSpace::Order2Serendipity, LagrangeSpace::Order2Tensor]
    } else {
        [LagrangeSpace::Order2Serendipity, LagrangeSpace::Order2Tensor, LagrangeSpace::Order1]
    };
    for &name in nodal_names {
        if let Some(vals) = sol.flat(name) {
            for &sp in &preferred {
                if vals.len() == MixedLagrangeDofMap::new(disc, sp).n_dofs {
                    return Ok(sp);
                }
            }
        }
    }
    Ok(preferred[0])
}

fn find_padded_cell_field(sol: &Solution, name: &str, nc: usize, stride: usize) -> Option<Vec<C>> {
    let total = nc * stride;
    let cf = sol.cell_fields.iter().find(|f| f.name == name)?;
    if cf.nloc != stride || cf.re.len() != total {
        return None;
    }
    Some((0..total).map(|i| c(cf.re[i], cf.im.get(i).copied().unwrap_or(0.0))).collect())
}

fn scatter_nodal_to_cell(
    disc: &MixedDiscretisation,
    space: LagrangeSpace,
    stride: usize,
    sol: &Solution,
    name: &str,
    re_name: &str,
) -> Option<Vec<C>> {
    let nc = disc.n_cells();
    let dof_map = MixedLagrangeDofMap::new(disc, space);
    let vals = sol.flat(name).or_else(|| sol.flat(re_name))?;
    if vals.len() != dof_map.n_dofs {
        return None;
    }
    let mut out = vec![c(0.0, 0.0); nc * stride];
    for ci in 0..nc {
        for (a, &gd) in dof_map.cell_dofs(ci).iter().enumerate() {
            out[ci * stride + a] = c(vals[gd], 0.0);
        }
    }
    Some(out)
}

/// Extracts per-cell complex electric field `[Ex, Ey, Ez]` (`nc * stride`) in wafer axes from an optical [`Solution`].
fn extract_optical_cell_e(
    disc: &MixedDiscretisation,
    space: LagrangeSpace,
    sol: &Solution,
    is_real_waveguide_mode: bool,
) -> Result<(Vec<[C; 3]>, usize), Error> {
    let nc = disc.n_cells();
    let stride = disc.max_lagrange_nloc(space);
    let total = nc * stride;

    let ex = find_padded_cell_field(sol, "Ex", nc, stride)
        .or_else(|| scatter_nodal_to_cell(disc, space, stride, sol, "Ex", "Re Ex"))
        .ok_or_else(|| Error::invalid("optical solution has no 'Ex' field (solve with save_fields: true)"))?;
    let ez = find_padded_cell_field(sol, "Ez", nc, stride)
        .or_else(|| scatter_nodal_to_cell(disc, space, stride, sol, "Ez", "Re Ez"))
        .ok_or_else(|| Error::invalid("optical solution has no 'Ez' field (solve with save_fields: true)"))?;
    let ey_raw = find_padded_cell_field(sol, "Ey", nc, stride)
        .or_else(|| scatter_nodal_to_cell(disc, space, stride, sol, "Ey", "Re Ey"))
        .unwrap_or_else(|| vec![c(0.0, 0.0); total]);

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
    Ok((out, stride))
}

/// Extracts per-cell complex displacement `[ux, uy, uz]` (`nc * stride`) in wafer axes from a mechanical [`Solution`].
fn extract_mechanical_cell_u(
    disc: &MixedDiscretisation,
    space: LagrangeSpace,
    sol: &Solution,
) -> Result<(Vec<[C; 3]>, usize), Error> {
    let nc = disc.n_cells();
    let stride = disc.max_lagrange_nloc(space);
    let total = nc * stride;

    let ux = find_padded_cell_field(sol, "ux", nc, stride)
        .or_else(|| scatter_nodal_to_cell(disc, space, stride, sol, "ux", "Re ux"))
        .ok_or_else(|| Error::invalid("mechanical solution has no 'ux' displacement field"))?;
    let uz = find_padded_cell_field(sol, "uz", nc, stride)
        .or_else(|| scatter_nodal_to_cell(disc, space, stride, sol, "uz", "Re uz"))
        .ok_or_else(|| Error::invalid("mechanical solution has no 'uz' displacement field"))?;
    let uy = find_padded_cell_field(sol, "uy", nc, stride)
        .or_else(|| scatter_nodal_to_cell(disc, space, stride, sol, "uy", "Re uy"))
        .unwrap_or_else(|| vec![c(0.0, 0.0); total]);

    let mut out = Vec::with_capacity(total);
    for i in 0..total {
        out.push([ux[i], uy[i], uz[i]]);
    }
    Ok((out, stride))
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
    if let Some(f) = mech_sol.value.filter(|&f| f >= 0.0 && f.is_finite()) {
        return Ok(f);
    }
    if let Some([re, _]) = mech_sol.eigenvalue.filter(|e| e[0] >= 0.0 && e[0].is_finite()) {
        return Ok(re);
    }
    let key_re = format!("f re {}", mode_idx + 1);
    let key_f = format!("f{}", mode_idx + 1);
    if let Some(f) =
        mech_result.scalar(&key_re).or_else(|| mech_result.scalar(&key_f)).filter(|&f| f >= 0.0 && f.is_finite())
    {
        return Ok(f);
    }
    Err(Error::invalid(format!(
        "mechanical solution {} has no non-negative eigenfrequency (expected an eigenfrequency, modes, or driven study)",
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

#[derive(Default)]
struct EvalScratch {
    sh: Vec<f64>,
    dxi: Vec<[f64; 3]>,
    jsh: Vec<f64>,
    jdxi: Vec<[f64; 3]>,
}

/// Evaluates complex strain $\mathbf{S}(\mathbf{x}_q) \in \mathbb{C}^6$ in wafer solver Voigt order
/// `[xx, yy, zz, xy, yz, xz]` (for axisymmetric: `[rr, theta_theta, zz, r_theta, theta_z, r_z]`)
/// directly at reference coordinates `xi` inside mechanical cell `cell`.
#[allow(clippy::too_many_arguments)]
fn eval_complex_strain_at(
    mech_disc: &MixedDiscretisation,
    mech_iso: &IsoparametricCell,
    mech_space: LagrangeSpace,
    mech_stride: usize,
    u_cell: &[[C; 3]],
    cell: usize,
    xi: &[f64],
    is_axisym: bool,
    q_ac: f64,
    m_mech: i64,
    x_q: &[f64],
    sc: &mut EvalScratch,
) -> [C; 6] {
    let dim = mech_disc.dim;
    let ct = mech_disc.cell_type(cell);
    lagrange_shape_into(ct, mech_space, xi, &mut sc.sh, &mut sc.dxi);
    let jac = mech_iso.eval_safe_into(xi, &mut sc.jsh, &mut sc.jdxi);
    let base_cell = cell * mech_stride;

    let mut u_q = [c(0.0, 0.0); 3];
    let mut g_u = [[c(0.0, 0.0); 3]; 3];
    for (a, &na) in sc.sh.iter().enumerate() {
        let ua = u_cell[base_cell + a];
        u_q[0] += ua[0] * na;
        u_q[1] += ua[1] * na;
        u_q[2] += ua[2] * na;

        let gvec = jac.map_grad(sc.dxi[a]);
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

type MixedQuadTable = ([Vec<([f64; 3], f64)>; 5], [Vec<Vec<f64>>; 5]);

fn make_vol_quad_tables(dim: usize, degree_3d: usize, space: LagrangeSpace) -> MixedQuadTable {
    let mut pts_by_ct: [Vec<([f64; 3], f64)>; 5] = Default::default();
    let mut sh_by_ct: [Vec<Vec<f64>>; 5] = Default::default();
    if dim == 2 {
        let (tri_pts, tri_w) = fine_rule();
        let tri_q: Vec<([f64; 3], f64)> =
            tri_pts.into_iter().zip(tri_w).map(|(l, w)| ([l[1], l[2], 0.0], 0.5 * w)).collect();
        let quad_r = quad_rule_mixed(CellType::Quad, 6);
        let quad_q: Vec<([f64; 3], f64)> = quad_r.pts.into_iter().zip(quad_r.w).collect();
        sh_by_ct[CellType::Tri.code() as usize] =
            tri_q.iter().map(|(xi, _)| lagrange_shape(CellType::Tri, space, xi).0).collect();
        sh_by_ct[CellType::Quad.code() as usize] =
            quad_q.iter().map(|(xi, _)| lagrange_shape(CellType::Quad, space, xi).0).collect();
        pts_by_ct[CellType::Tri.code() as usize] = tri_q;
        pts_by_ct[CellType::Quad.code() as usize] = quad_q;
    } else {
        let table = quad_rules_mixed_table(degree_3d);
        for ct in [CellType::Tet, CellType::Prism, CellType::Hex] {
            let idx = ct.code() as usize;
            let qr = &table[idx];
            let q: Vec<([f64; 3], f64)> = qr.pts.iter().copied().zip(qr.w.iter().copied()).collect();
            sh_by_ct[idx] = q.iter().map(|(xi, _)| lagrange_shape(ct, space, xi).0).collect();
            pts_by_ct[idx] = q;
        }
    }
    (pts_by_ct, sh_by_ct)
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn eval_cvec3_at(
    disc: &MixedDiscretisation,
    space: LagrangeSpace,
    stride: usize,
    cell_vals: &[[C; 3]],
    cell: usize,
    xi: &[f64],
    sh: &mut Vec<f64>,
    dxi: &mut Vec<[f64; 3]>,
) -> [C; 3] {
    lagrange_shape_into(disc.cell_type(cell), space, xi, sh, dxi);
    let base = cell * stride;
    let mut out = [c(0.0, 0.0); 3];
    for (a, &na) in sh.iter().enumerate() {
        let v = cell_vals[base + a];
        out[0] += v[0] * na;
        out[1] += v[1] * na;
        out[2] += v[2] * na;
    }
    out
}

#[inline]
fn facet_key4(vs: &[u32]) -> [u32; 4] {
    let mut k = [u32::MAX; 4];
    let n = vs.len().min(4);
    k[..n].copy_from_slice(&vs[..n]);
    k[..n].sort_unstable();
    k
}

struct MbFaceEntry {
    verts: [u32; 4],
    len: u8,
    cells: Vec<usize>,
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
}

fn optomechanics_with_stokes_meshes_core(
    opt_mesh: &Mesh,
    opt_result: &SolveResult,
    stokes: Option<(&Mesh, &SolveResult)>,
    mech_mesh: &Mesh,
    mech_result: &SolveResult,
    opts: &OptomechanicsOptions,
) -> Result<(OptomechanicsReport, MechDissipationData), Error> {
    let opt_disc = crate::resolve_result_mixed(opt_mesh, opt_result)?;
    let mech_disc = crate::resolve_result_mixed(mech_mesh, mech_result)?;
    if opt_disc.dim != mech_disc.dim {
        return Err(Error::invalid(format!(
            "optical mesh dimension ({}D) does not match mechanical mesh dimension ({}D)",
            opt_disc.dim, mech_disc.dim
        )));
    }
    let dim = opt_disc.dim;

    let stokes_result = stokes.map(|(_, r)| r).unwrap_or(opt_result);
    let stokes_disc_owned: Option<MixedDiscretisation> = match stokes {
        Some((sm, sr)) => {
            let sd = crate::resolve_result_mixed(sm, sr)?;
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

    let opt_space = infer_solution_space(&opt_disc, opt_sol, opt_result, &["Ex", "Ez", "Ey"], &["Ex", "Re Ex", "Ez"])?;
    let stokes_disc_ref: &MixedDiscretisation = stokes_disc_owned.as_ref().unwrap_or(&opt_disc);
    let stokes_space =
        infer_solution_space(stokes_disc_ref, stokes_sol, stokes_result, &["Ex", "Ez", "Ey"], &["Ex", "Re Ex", "Ez"])?;
    let mech_space =
        infer_solution_space(&mech_disc, mech_sol, mech_result, &["ux", "uz", "uy"], &["ux", "Re ux", "uz"])?;
    let opt_order = opt_space.order();
    let mech_order = mech_space.order();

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
    let (mut u_cell, mech_stride) = extract_mechanical_cell_u(&mech_disc, mech_space, mech_sol)?;
    let nc_mech = mech_disc.n_cells();
    let mech_isos: Vec<IsoparametricCell> =
        (0..nc_mech).map(|ci| IsoparametricCell::from_mesh(&mech_disc, ci)).collect();
    let mech_vols: Vec<f64> = mech_isos.iter().map(IsoparametricCell::measure).collect();
    let (mech_q_by_ct, mech_n_by_ct) = make_vol_quad_tables(dim, 2 * mech_order, mech_space);

    // Find peak 3D displacement norm u_max outside PML and dominant complex phasor
    let mut u_max_sq = 0.0_f64;
    let mut dom_phasor = c(1.0, 0.0);
    for ci in 0..nc_mech {
        let dom = mech_disc.cell_labels[ci];
        if mech_outside.contains(&dom) || opts.resolve_mech_rho(dom) <= 0.0 {
            continue;
        }
        let cloc_mech = lagrange_nloc(mech_disc.cell_type(ci), mech_space);
        for a in 0..cloc_mech {
            let u = u_cell[ci * mech_stride + a];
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
    for (ci, &vol) in mech_vols.iter().enumerate().take(nc_mech) {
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
        let dm = rho * vol * r_wt;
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
        let cloc_mech = lagrange_nloc(mech_disc.cell_type(ci), mech_space);
        let mut u_avg = [0.0_f64; 3];
        for a in 0..cloc_mech {
            let u = u_cell[ci * mech_stride + a];
            for k in 0..3 {
                u_avg[k] += (u[k] * rot0).re / (cloc_mech as f64);
            }
        }
        let r_wt_v = if is_axisym { 2.0 * PI * xc[0].max(0.0) } else { ly };
        let w = rho * mech_vols[ci] * r_wt_v;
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
    for ci in 0..nc_mech {
        let cloc_mech = lagrange_nloc(mech_disc.cell_type(ci), mech_space);
        for a in 0..cloc_mech {
            let u = &mut u_cell[ci * mech_stride + a];
            u[0] *= norm_scale;
            u[1] *= norm_scale;
            u[2] *= norm_scale;
        }
    }

    // 2. Compute modal effective mass m_eff = \int \rho |\tilde{u}|^2 dV, int |\tilde{u}|^2 dV, x_zpf,
    //    and non-PML physical domain mechanical dissipation + kinetic-energy-weighted bath temperature T_eff
    let nv_mech = mech_disc.n_points();
    let mech_dm = femcore::fem_mixed::MixedLagrangeDofMap::new(&mech_disc, mech_space);
    let ndof_mech = mech_dm.n_dofs;
    let temp_field_len = opts.temperature_field.as_ref().map(Vec::len);
    if let Some(len) = temp_field_len {
        if len != nv_mech && len != ndof_mech && len != nc_mech {
            return Err(Error::invalid(format!(
                "temperature_field length {len} does not match mechanical P1 nodes ({nv_mech}), P{mech_order} DOFs ({ndof_mech}), or cells ({nc_mech})"
            )));
        }
    }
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
    let mut jsh = Vec::new();
    let mut jdxi = Vec::new();
    let mut strain_sc = EvalScratch::default();
    let (mut p1_sh, mut p1_dxi) = (Vec::new(), Vec::new());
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
        let t_dofs_slice: &[usize] = if is_physical_diss && temp_field_len == Some(ndof_mech) && ndof_mech != nv_mech {
            mech_dm.cell_dofs(ci)
        } else {
            &[]
        };
        let ct = mech_disc.cell_type(ci);
        let idx = ct.code() as usize;
        let q_pts = &mech_q_by_ct[idx];
        let q_ns = &mech_n_by_ct[idx];
        let iso = &mech_isos[ci];
        let cv = mech_disc.cell(ci);
        for (q, &(xi, wq)) in q_pts.iter().enumerate() {
            let jac = iso.eval_into(&xi, &mut jsh, &mut jdxi);
            let r_q = if is_axisym { jac.x[0].max(0.0) } else { 1.0 };
            let mut u_q = [c(0.0, 0.0); 3];
            for (a, &na) in q_ns[q].iter().enumerate() {
                let ua = u_cell[ci * mech_stride + a];
                u_q[0] += ua[0] * na;
                u_q[1] += ua[1] * na;
                u_q[2] += ua[2] * na;
            }
            let u_norm_sq = u_q[0].norm_sqr() + u_q[1].norm_sqr() + u_q[2].norm_sqr();
            let vol_q = jac.det.abs() * wq * if is_axisym { 2.0 * PI * r_q } else { ly };
            if is_physical_diss {
                let e_kin_q = rho * u_norm_sq;
                let (w_el_q, d_loc) = if has_mat_tensor {
                    let s_w = eval_complex_strain_at(
                        &mech_disc,
                        iso,
                        mech_space,
                        mech_stride,
                        &u_cell,
                        ci,
                        &xi,
                        is_axisym,
                        q_ac,
                        m_mech,
                        &jac.x,
                        &mut strain_sc,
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
                lagrange_shape_into(ct, LagrangeSpace::Order1, &xi, &mut p1_sh, &mut p1_dxi);
                let n_v_cell = p1_sh.len();
                for v_i in 0..n_v_cell {
                    let w_v = vol_q * p1_sh[v_i];
                    let vid = cv[v_i] as usize;
                    m_v_p1[vid] += w_v;
                    b_diss_p1[vid] += w_v * d_loc;
                    b_kin_p1[vid] += w_v * e_kin_q;
                }
                let t_q = if let Some(tf) = opts.temperature_field.as_ref() {
                    if !t_dofs_slice.is_empty() {
                        Some(t_dofs_slice.iter().enumerate().map(|(a, &gd)| q_ns[q][a] * tf[gd]).sum::<f64>())
                    } else if tf.len() == nv_mech {
                        Some((0..n_v_cell).map(|v_i| p1_sh[v_i] * tf[cv[v_i] as usize]).sum::<f64>())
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
    let is_rigid_body = f_mech <= RIGID_BODY_FREQ_THRESHOLD_HZ;
    let x_zpf = if !is_rigid_body && omega_mech > 0.0 { (HBAR / (2.0 * m_eff * omega_mech)).sqrt() } else { 0.0 };

    // 3. Build cross-mesh transfer & boundary indices over MixedDiscretisation
    let is_cross_mesh = !same_mixed_mesh(&opt_disc, &mech_disc)
        || stokes_disc_owned.as_ref().is_some_and(|sd| !same_mixed_mesh(&opt_disc, sd));
    let mech_transfer_idx =
        TransferIndex::new(SourceMesh::Mixed(&mech_disc), &opts.mech_domain_names, TransferOptions::default())
            .map_err(|e| Error::from_kernel(e.to_string()))?;
    let mech_boundary_idx = BoundaryIndex::new_mixed(&mech_disc, &opts.mech_boundary_names, TransferOptions::default())
        .map_err(|e| Error::from_kernel(e.to_string()))?;

    // 4. Extract optical pump E_1(x) and Stokes E_2(x)
    let is_real_wg_pump = opt_result.study == "modes"
        && opt_sol.cell_fields.iter().find(|f| f.name == "Ey").is_some_and(|f| f.im.is_empty());
    let is_real_wg_stokes = stokes_result.study == "modes"
        && stokes_sol.cell_fields.iter().find(|f| f.name == "Ey").is_some_and(|f| f.im.is_empty());

    let (e1_cell, opt_stride) = extract_optical_cell_e(&opt_disc, opt_space, opt_sol, is_real_wg_pump)?;

    let stokes_same_mesh =
        !distinct_stokes_result || (same_mixed_mesh(&opt_disc, stokes_disc_ref) && stokes_space == opt_space);

    let (mut e2_cell, stokes_stride) = if !distinct_stokes_result && stokes_idx == opts.optical_mode_index {
        (e1_cell.clone(), opt_stride)
    } else {
        extract_optical_cell_e(stokes_disc_ref, stokes_space, stokes_sol, is_real_wg_stokes)?
    };
    if flip_stokes_ey {
        for ci in 0..stokes_disc_ref.n_cells() {
            let cloc_s = lagrange_nloc(stokes_disc_ref.cell_type(ci), stokes_space);
            for a in 0..cloc_s {
                e2_cell[ci * stokes_stride + a][1] = -e2_cell[ci * stokes_stride + a][1];
            }
        }
    }

    let stokes_dom_names =
        if opts.stokes_domain_names.is_empty() { &opts.opt_domain_names } else { &opts.stokes_domain_names };
    let stokes_transfer_idx: Option<TransferIndex> = if stokes_same_mesh {
        None
    } else {
        Some(
            TransferIndex::new(SourceMesh::Mixed(stokes_disc_ref), stokes_dom_names, TransferOptions::default())
                .map_err(|e| Error::from_kernel(e.to_string()))?,
        )
    };

    let nc_opt = opt_disc.n_cells();
    let opt_isos: Vec<IsoparametricCell> = (0..nc_opt).map(|ci| IsoparametricCell::from_mesh(&opt_disc, ci)).collect();
    let (opt_q_by_ct, opt_n_by_ct) = make_vol_quad_tables(dim, 2 * opt_order + 2, opt_space);

    let mut u_opt_1 = 0.0_f64;
    let mut u_opt_2 = 0.0_f64;
    let mut r_eff_num = 0.0_f64;
    let mut pe_integral = c(0.0, 0.0);
    let mut active_core_cells = 0usize;
    let mut sc = EvalScratch::default();

    for ci in 0..nc_opt {
        let dom = opt_disc.cell_labels[ci];
        if opt_outside.contains(&dom) {
            continue;
        }
        let mat = opts.resolve_opt_mat(dom);
        let eps_r = &mat.eps_r;
        let dom_filter = opts.opt_domain_names.get(&dom).map(String::as_str);
        let ct = opt_disc.cell_type(ci);
        let idx = ct.code() as usize;
        let opt_q_pts = &opt_q_by_ct[idx];
        let opt_q_ns = &opt_n_by_ct[idx];
        let iso = &opt_isos[ci];

        for (q, &(xi, wq)) in opt_q_pts.iter().enumerate() {
            let jac = iso.eval_into(&xi, &mut sc.jsh, &mut sc.jdxi);
            let r_q = if is_axisym { jac.x[0].max(0.0) } else { 1.0 };
            let vol_q = jac.det.abs() * wq * if is_axisym { 2.0 * PI * r_q } else { ly };

            let mut e1_q = [c(0.0, 0.0); 3];
            for (a, &na) in opt_q_ns[q].iter().enumerate() {
                let v1 = e1_cell[ci * opt_stride + a];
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
                for (a, &na) in opt_q_ns[q].iter().enumerate() {
                    let v2 = e2_cell[ci * opt_stride + a];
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
        for (q, &(xi, wq)) in opt_q_pts.iter().enumerate() {
            let jac = iso.eval_into(&xi, &mut sc.jsh, &mut sc.jdxi);
            let x_q = jac.x;
            let Some(loc) = mech_transfer_idx.locate(&x_q[..dim], dom_filter) else {
                continue;
            };
            cell_touched = true;
            let s_q = eval_complex_strain_at(
                &mech_disc,
                &mech_isos[loc.cell],
                mech_space,
                mech_stride,
                &u_cell,
                loc.cell,
                &loc.coords[..3],
                is_axisym,
                q_ac,
                m_mech,
                &x_q[..dim],
                &mut sc,
            );
            let s_conj_re = [s_q[0].re, s_q[1].re, s_q[2].re, s_q[3].re, s_q[4].re, s_q[5].re];
            let s_conj_im = [-s_q[0].im, -s_q[1].im, -s_q[2].im, -s_q[3].im, -s_q[4].im, -s_q[5].im];
            let d_eps_re = delta_eps_eo_pe(eps_r, None, Some(&p_glob), None, Some(&s_conj_re));
            let d_eps_im = delta_eps_eo_pe(eps_r, None, Some(&p_glob), None, Some(&s_conj_im));

            let mut e1_q = [c(0.0, 0.0); 3];
            for (a, &na) in opt_q_ns[q].iter().enumerate() {
                let v1 = e1_cell[ci * opt_stride + a];
                e1_q[0] += v1[0] * na;
                e1_q[1] += v1[1] * na;
                e1_q[2] += v1[2] * na;
            }
            let e2_q = if stokes_same_mesh {
                let mut e2 = [c(0.0, 0.0); 3];
                for (a, &na) in opt_q_ns[q].iter().enumerate() {
                    let v2 = e2_cell[ci * opt_stride + a];
                    e2[0] += v2[0] * na;
                    e2[1] += v2[1] * na;
                    e2[2] += v2[2] * na;
                }
                e2
            } else if let Some(ref st_idx) = stokes_transfer_idx {
                let Some(sloc) = st_idx.locate(&x_q[..dim], dom_filter) else {
                    continue;
                };
                eval_cvec3_at(
                    stokes_disc_ref,
                    stokes_space,
                    stokes_stride,
                    &e2_cell,
                    sloc.cell,
                    &sloc.coords[..3],
                    &mut sc.sh,
                    &mut sc.dxi,
                )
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
            let vol_q = jac.det.abs() * wq * if is_axisym { 2.0 * PI * r_q } else { ly };
            pe_integral += e_deps_e * (vol_q * EPS0);
        }
        if cell_touched {
            active_core_cells += 1;
        }
    }

    // If Stokes lives on a distinct mesh, compute U_opt_2 directly on stokes_disc_ref
    if !stokes_same_mesh {
        let (stokes_q_by_ct, stokes_n_by_ct) = make_vol_quad_tables(dim, 2 * opt_order + 2, stokes_space);
        for ci in 0..stokes_disc_ref.n_cells() {
            let dom = stokes_disc_ref.cell_labels[ci];
            if stokes_outside.contains(&dom) {
                continue;
            }
            let mat = opts.resolve_stokes_mat(dom);
            let eps_r = &mat.eps_r;
            let ct = stokes_disc_ref.cell_type(ci);
            let idx = ct.code() as usize;
            let iso = IsoparametricCell::from_mesh(stokes_disc_ref, ci);
            let q_pts = &stokes_q_by_ct[idx];
            let q_ns = &stokes_n_by_ct[idx];
            for (q, &(xi, wq)) in q_pts.iter().enumerate() {
                let jac = iso.eval_into(&xi, &mut sc.jsh, &mut sc.jdxi);
                let r_q = if is_axisym { jac.x[0].max(0.0) } else { 1.0 };
                let vol_q = jac.det.abs() * wq * if is_axisym { 2.0 * PI * r_q } else { ly };
                let mut e2_q = [c(0.0, 0.0); 3];
                for (a, &na) in q_ns[q].iter().enumerate() {
                    let v2 = e2_cell[ci * stokes_stride + a];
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
    let mut facet_map: BTreeMap<[u32; 4], MbFaceEntry> = BTreeMap::new();
    for ci in 0..nc_opt {
        if opt_outside.contains(&opt_disc.cell_labels[ci]) {
            continue;
        }
        let ct = opt_disc.cell_type(ci);
        let cv = opt_disc.cell(ci);
        let mut push_mb_face = |fv: &[u32]| {
            let entry = facet_map.entry(facet_key4(fv)).or_insert_with(|| {
                let mut verts = [u32::MAX; 4];
                verts[..fv.len()].copy_from_slice(fv);
                MbFaceEntry { verts, len: fv.len() as u8, cells: Vec::with_capacity(2) }
            });
            entry.cells.push(ci);
        };
        if dim == 2 {
            for &(la, lb) in cell_local_edges(ct) {
                push_mb_face(&[cv[la], cv[lb]]);
            }
        } else {
            for tf in cell_local_tri_faces(ct) {
                push_mb_face(&[cv[tf[0]], cv[tf[1]], cv[tf[2]]]);
            }
            for qf in cell_local_quad_faces(ct) {
                push_mb_face(&[cv[qf[0]], cv[qf[1]], cv[qf[2]], cv[qf[3]]]);
            }
        }
    }
    let mut explicit_facet_labels: BTreeMap<[u32; 4], i32> = BTreeMap::new();
    for fi in 0..opt_disc.n_facets() {
        let lbl = opt_disc.facet_labels[fi];
        if lbl > 0 {
            explicit_facet_labels.insert(facet_key4(opt_disc.facet(fi)), lbl);
        }
    }

    let edge_rule = (dim == 2).then(|| facet_rule_mixed(FacetType::Edge2, 7));
    let tri_rule = (dim == 3).then(|| facet_rule_mixed(FacetType::Tri3, 4));
    let quad_rule_f = (dim == 3).then(|| facet_rule_mixed(FacetType::Quad4, 4));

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

    for (key, entry) in &facet_map {
        if entry.cells.len() != 2 {
            continue;
        }
        let (ca, cb) = (entry.cells[0], entry.cells[1]);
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

        let fv = &entry.verts[..entry.len as usize];
        let cv1 = opt_disc.cell(c1);
        let mut c1_cen = [0.0_f64; 3];
        let inv_c1 = 1.0 / (cv1.len().max(1) as f64);
        for &vi in cv1 {
            let p = opt_disc.point3(vi as usize);
            for k in 0..3 {
                c1_cen[k] += p[k] * inv_c1;
            }
        }

        // Build corner / curved geometry nodes and outward reference normal from cell `c1`
        let f_type = match fv.len() {
            2 => FacetType::Edge2,
            3 => FacetType::Tri3,
            4 => FacetType::Quad4,
            _ => continue,
        };
        let corners: Vec<[f64; 3]> = fv.iter().map(|&vi| opt_disc.point3(vi as usize)).collect();
        let (f_space, f_nodes, n_flat): (LagrangeSpace, Vec<[f64; 3]>, [f64; 3]) = match f_type {
            FacetType::Edge2 => {
                let (p0, p1) = (corners[0], corners[1]);
                let (dx, dz) = (p1[0] - p0[0], p1[1] - p0[1]);
                let len = dx.hypot(dz);
                if len <= 1e-30 {
                    continue;
                }
                let (mut nx, mut nz) = (dz / len, -dx / len);
                let mx = 0.5 * (p0[0] + p1[0]);
                let mz = 0.5 * (p0[1] + p1[1]);
                if (mx - c1_cen[0]) * nx + (mz - c1_cen[1]) * nz < 0.0 {
                    nx = -nx;
                    nz = -nz;
                }
                let mid = opt_disc.edge_index(fv[0], fv[1]).and_then(|eid| opt_disc.edge_node(eid));
                if let Some(m) = mid {
                    (LagrangeSpace::Order2Serendipity, vec![p0, p1, m], [nx, 0.0, nz])
                } else {
                    (LagrangeSpace::Order1, vec![p0, p1], [nx, 0.0, nz])
                }
            }
            FacetType::Tri3 => {
                let (p0, p1, p2) = (corners[0], corners[1], corners[2]);
                let u = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
                let v = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
                let cr = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
                let norm = (cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]).sqrt();
                if norm <= 1e-30 {
                    continue;
                }
                let mut n = [cr[0] / norm, cr[1] / norm, cr[2] / norm];
                let mc = [(p0[0] + p1[0] + p2[0]) / 3.0, (p0[1] + p1[1] + p2[1]) / 3.0, (p0[2] + p1[2] + p2[2]) / 3.0];
                if (mc[0] - c1_cen[0]) * n[0] + (mc[1] - c1_cen[1]) * n[1] + (mc[2] - c1_cen[2]) * n[2] < 0.0 {
                    n = [-n[0], -n[1], -n[2]];
                }
                let e01 = opt_disc.edge_index(fv[0], fv[1]).and_then(|eid| opt_disc.edge_node(eid));
                let e02 = opt_disc.edge_index(fv[0], fv[2]).and_then(|eid| opt_disc.edge_node(eid));
                let e12 = opt_disc.edge_index(fv[1], fv[2]).and_then(|eid| opt_disc.edge_node(eid));
                if e01.is_some() || e02.is_some() || e12.is_some() {
                    let mid = |opt: Option<[f64; 3]>, a: [f64; 3], b: [f64; 3]| {
                        opt.unwrap_or([0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])])
                    };
                    (
                        LagrangeSpace::Order2Serendipity,
                        vec![p0, p1, p2, mid(e01, p0, p1), mid(e02, p0, p2), mid(e12, p1, p2)],
                        n,
                    )
                } else {
                    (LagrangeSpace::Order1, corners, n)
                }
            }
            FacetType::Quad4 => {
                let (p0, p1, p2, p3) = (corners[0], corners[1], corners[2], corners[3]);
                let d0 = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
                let d1 = [p3[0] - p1[0], p3[1] - p1[1], p3[2] - p1[2]];
                let cr = [d0[1] * d1[2] - d0[2] * d1[1], d0[2] * d1[0] - d0[0] * d1[2], d0[0] * d1[1] - d0[1] * d1[0]];
                let norm = (cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]).sqrt();
                if norm <= 1e-30 {
                    continue;
                }
                let mut n = [cr[0] / norm, cr[1] / norm, cr[2] / norm];
                let mc = [
                    0.25 * (p0[0] + p1[0] + p2[0] + p3[0]),
                    0.25 * (p0[1] + p1[1] + p2[1] + p3[1]),
                    0.25 * (p0[2] + p1[2] + p2[2] + p3[2]),
                ];
                if (mc[0] - c1_cen[0]) * n[0] + (mc[1] - c1_cen[1]) * n[1] + (mc[2] - c1_cen[2]) * n[2] < 0.0 {
                    n = [-n[0], -n[1], -n[2]];
                }
                let qfn =
                    opt_disc.quad_face_index([fv[0], fv[1], fv[2], fv[3]]).and_then(|id| opt_disc.quad_face_node(id));
                let emids = [
                    opt_disc.edge_index(fv[0], fv[1]).and_then(|e| opt_disc.edge_node(e)),
                    opt_disc.edge_index(fv[1], fv[2]).and_then(|e| opt_disc.edge_node(e)),
                    opt_disc.edge_index(fv[2], fv[3]).and_then(|e| opt_disc.edge_node(e)),
                    opt_disc.edge_index(fv[3], fv[0]).and_then(|e| opt_disc.edge_node(e)),
                ];
                if qfn.is_some() || emids.iter().any(Option::is_some) {
                    let mut ns = corners;
                    for (k, &(i, j)) in QUAD_EDGES.iter().enumerate() {
                        ns.push(emids[k].unwrap_or([
                            0.5 * (ns[i][0] + ns[j][0]),
                            0.5 * (ns[i][1] + ns[j][1]),
                            0.5 * (ns[i][2] + ns[j][2]),
                        ]));
                    }
                    if let Some(c_mid) = qfn {
                        ns.push(c_mid);
                        (LagrangeSpace::Order2Tensor, ns, n)
                    } else {
                        (LagrangeSpace::Order2Serendipity, ns, n)
                    }
                } else {
                    (LagrangeSpace::Order1, corners, n)
                }
            }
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

        let f_rule = match f_type {
            FacetType::Edge2 => edge_rule.as_ref().expect("2D edge rule"),
            FacetType::Tri3 => tri_rule.as_ref().expect("3D tri rule"),
            FacetType::Quad4 => quad_rule_f.as_ref().expect("3D quad rule"),
        };

        let mut facet_touched = false;
        for (&uv, &wf) in f_rule.pts.iter().zip(&f_rule.w) {
            let (phi_f, dphi_f) = facet_lagrange_shape(f_type, f_space, &uv);
            let mut x_q = [0.0_f64; 3];
            let mut t0 = [0.0_f64; 3];
            let mut t1 = [0.0_f64; 3];
            for (a, node) in f_nodes.iter().enumerate() {
                for k in 0..3 {
                    x_q[k] += phi_f[a] * node[k];
                    t0[k] += dphi_f[a][0] * node[k];
                    t1[k] += dphi_f[a][1] * node[k];
                }
            }
            let (ds_q, n_wafer) = if dim == 2 {
                let ds = t0[0].hypot(t0[1]);
                if ds <= 1e-30 {
                    continue;
                }
                let mut nw = [t0[1] / ds, 0.0, -t0[0] / ds];
                if nw[0] * n_flat[0] + nw[2] * n_flat[2] < 0.0 {
                    nw = [-nw[0], 0.0, -nw[2]];
                }
                (ds, nw)
            } else {
                let cr = [t0[1] * t1[2] - t0[2] * t1[1], t0[2] * t1[0] - t0[0] * t1[2], t0[0] * t1[1] - t0[1] * t1[0]];
                let ds = (cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]).sqrt();
                if ds <= 1e-30 {
                    continue;
                }
                let mut nw = [cr[0] / ds, cr[1] / ds, cr[2] / ds];
                if nw[0] * n_flat[0] + nw[1] * n_flat[1] + nw[2] * n_flat[2] < 0.0 {
                    nw = [-nw[0], -nw[1], -nw[2]];
                }
                (ds, nw)
            };

            let mut eps1_nn = 0.0_f64;
            let mut eps2_nn = 0.0_f64;
            for a in 0..3 {
                for b in 0..3 {
                    eps1_nn += n_wafer[a] * eps1[a][b] * n_wafer[b];
                    eps2_nn += n_wafer[a] * eps2[a][b] * n_wafer[b];
                }
            }
            let inv_eps1_minus_inv_eps2 = (1.0 / (EPS0 * eps1_nn.max(1e-30))) - (1.0 / (EPS0 * eps2_nn.max(1e-30)));

            // Sample complex mechanical displacement \tilde{u}(x_q) via BoundaryIndex or TransferIndex
            let u_vec = bname_opt
                .and_then(|bname| mech_boundary_idx.closest(&x_q[..dim], bname, &solid_mech_labels))
                .map(|hit| {
                    eval_cvec3_at(
                        &mech_disc,
                        mech_space,
                        mech_stride,
                        &u_cell,
                        hit.cell,
                        &hit.coords[..3],
                        &mut sc.sh,
                        &mut sc.dxi,
                    )
                })
                .or_else(|| {
                    let loc = mech_transfer_idx.locate(&x_q[..dim], solid_dom_name)?;
                    Some(eval_cvec3_at(
                        &mech_disc,
                        mech_space,
                        mech_stride,
                        &u_cell,
                        loc.cell,
                        &loc.coords[..3],
                        &mut sc.sh,
                        &mut sc.dxi,
                    ))
                });

            let Some(u_q) = u_vec else {
                continue;
            };
            facet_touched = true;
            let u_dot_n_conj = u_q[0].conj() * n_wafer[0] + u_q[1].conj() * n_wafer[1] + u_q[2].conj() * n_wafer[2];

            // Evaluate limiting pump fields E_1^(1,2)(x_q) on opt_disc
            let Some(xi1) = facet_vertices_to_cell_ref(&opt_disc, c1, fv, uv) else {
                continue;
            };
            let Some(xi2) = facet_vertices_to_cell_ref(&opt_disc, c2, fv, uv) else {
                continue;
            };
            let e1_side1 = eval_cvec3_at(&opt_disc, opt_space, opt_stride, &e1_cell, c1, &xi1, &mut sc.sh, &mut sc.dxi);
            let e1_side2 = eval_cvec3_at(&opt_disc, opt_space, opt_stride, &e1_cell, c2, &xi2, &mut sc.sh, &mut sc.dxi);

            // Evaluate limiting Stokes fields E_2^(1,2)(x_q)
            let (e2_side1, e2_side2) = if stokes_same_mesh {
                (
                    eval_cvec3_at(&opt_disc, opt_space, opt_stride, &e2_cell, c1, &xi1, &mut sc.sh, &mut sc.dxi),
                    eval_cvec3_at(&opt_disc, opt_space, opt_stride, &e2_cell, c2, &xi2, &mut sc.sh, &mut sc.dxi),
                )
            } else if let Some(ref st_idx) = stokes_transfer_idx {
                let mut eval_side = |d_name: Option<&str>| -> [C; 3] {
                    let Some(loc) = st_idx.locate(&x_q[..dim], d_name) else {
                        return [c(0.0, 0.0); 3];
                    };
                    eval_cvec3_at(
                        stokes_disc_ref,
                        stokes_space,
                        stokes_stride,
                        &e2_cell,
                        loc.cell,
                        &loc.coords[..3],
                        &mut sc.sh,
                        &mut sc.dxi,
                    )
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
            let w_surf = wf * ds_q * if is_axisym { 2.0 * PI * x_q[0].max(0.0) } else { ly };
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
    let gamma_b_rad_s = (!is_rigid_body && q_from_loss && q_mech > 0.0).then_some(omega_mech / q_mech);
    let gamma_b_hz = gamma_b_rad_s.map(|g| g / (2.0 * PI));
    let w_ref = if w_el_tot > 0.0 { w_el_tot } else { 0.25 * omega_mech * omega_mech * m_eff_phys };
    let q_visc = (!is_rigid_body && w_ref > 0.0 && d_mat_tot > 0.0)
        .then(|| 2.0 * omega_mech * w_ref / d_mat_tot)
        .filter(|&q| q > 0.0 && q.is_finite());
    let f_visc = q_visc.and_then(|qv| q_from_loss.then(|| (q_mech / qv).clamp(0.0, 1.0)));
    let t_eff_k = if t_eff_den > 0.0 { Some(t_eff_num / t_eff_den) } else { opts.temperature_k };
    let n_th_phonons = if is_rigid_body || omega_mech <= 0.0 {
        None
    } else {
        t_eff_k.map(|t| bose_einstein_occupation(omega_mech, t))
    };

    let vg1 = infer_v_g(opt_result, opt_sol, opts.optical_mode_index, opts);
    let vg2 = infer_v_g(stokes_result, stokes_sol, stokes_idx, opts).or(vg1);
    let l_eff = if is_axisym { 2.0 * PI * r_eff_m.unwrap_or(1.0) } else { ly };

    let (sbs_gain_w_inv_m_inv, sbs_gain_pe_w_inv_m_inv, sbs_gain_mb_w_inv_m_inv) = if is_rigid_body || omega_mech <= 0.0
    {
        (None, None, None)
    } else {
        match (vg1, vg2) {
            (Some(v1), Some(v2)) if dim == 2 && v1 > 0.0 && v2 > 0.0 && l_eff > 0.0 => {
                // Exact coupled-mode SBS peak gain G_B = 4 Q_m L |g_0|^2 / (hbar * omega * Omega_m * |v_gp * v_gs|),
                // reducing identically to Boyd Eq. (9.3.18) / Agrawal Eq. (9.1.7) and Wiederhecker et al. (2019).
                let pref = (4.0 * q_mech * l_eff) / (HBAR * omega_geom * omega_mech * v1 * v2);
                (Some(pref * g_0_c.norm_sqr()), Some(pref * g_pe_c.norm_sqr()), Some(pref * g_mb_c.norm_sqr()))
            }
            _ => (None, None, None),
        }
    };
    let warning = is_rigid_body.then(|| {
        format!(
            "mechanical mode {} (0-based {}) has rigid-body-like frequency f_mech = {f_mech:.3e} Hz (<= {RIGID_BODY_FREQ_THRESHOLD_HZ:.0e} Hz); zero-point coupling and SBS gain are suppressed (set min_freq_hz > 0 or add boundary constraints)",
            opts.mechanical_mode_index + 1,
            opts.mechanical_mode_index,
        )
    });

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
        optical_mode_index: opts.optical_mode_index,
        stokes_mode: stokes_idx + 1,
        stokes_mode_index: stokes_idx,
        mechanical_mode: opts.mechanical_mode_index + 1,
        mechanical_mode_index: opts.mechanical_mode_index,
        is_rigid_body,
        warning,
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
        if target_order <= 1 {
            return Ok(self.q_sbs_p1.clone());
        }
        let disc = nyx_physics::discretise_mixed(mech_mesh)?;
        let nv = disc.n_points();
        let mut out = Vec::with_capacity(nv + disc.edges.len());
        out.extend_from_slice(&self.q_sbs_p1);
        for &(a, b) in &disc.edges {
            out.push(0.5 * (self.q_sbs_p1[a as usize] + self.q_sbs_p1[b as usize]));
        }
        Ok(out)
    }

    /// Prolongates `q_sbs_cell_p1` (zero on PML/outside cells) to `nc * stride(target_order)` per-cell DOFs.
    pub fn prolongate_cell_to_order(&self, mech_mesh: &Mesh, target_order: usize) -> Result<Vec<f64>, Error> {
        if target_order <= 1 {
            return Ok(self.q_sbs_cell_p1.clone());
        }
        let disc = nyx_physics::discretise_mixed(mech_mesh)?;
        let nc = disc.n_cells();
        let nloc_p1 = disc.max_lagrange_nloc(LagrangeSpace::Order1);
        let dm = MixedLagrangeDofMap::new(&disc, LagrangeSpace::Order2Serendipity);
        let stride = disc.max_lagrange_nloc(LagrangeSpace::Order2Serendipity);
        let nv = disc.n_points();
        let mut out = vec![0.0_f64; nc * stride];
        for ci in 0..nc {
            let src = &self.q_sbs_cell_p1[ci * nloc_p1..(ci + 1) * nloc_p1];
            if src.iter().all(|&v| v == 0.0) {
                continue;
            }
            let cv = disc.cell(ci);
            for (a, &gd) in dm.cell_dofs(ci).iter().enumerate() {
                out[ci * stride + a] = if gd < nv {
                    cv.iter().position(|&v| v as usize == gd).map_or(0.0, |pos| src[pos])
                } else {
                    let (va, vb) = disc.edges[gd - nv];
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
    let (mut report, diss) =
        optomechanics_with_stokes_meshes_core(opt_mesh, opt_result, stokes, mech_mesh, mech_result, opts)?;
    let mech_disc = crate::resolve_result_mixed(mech_mesh, mech_result)?;
    let nv = diss.m_v_p1.len();
    let nc = diss.phys_cells.len();
    let nloc_p1 = mech_disc.max_lagrange_nloc(LagrangeSpace::Order1);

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

    let zero_field =
        |q_mech_total: f64, f_visc: f64, g_b: f64, gamma_b: f64, rep: OptomechanicsReport| BrillouinHeatingField {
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

    let disc = crate::resolve_result_mixed(mesh, reference)?;
    let nc = disc.n_cells();
    let isos: Vec<IsoparametricCell> = (0..nc).map(|ci| IsoparametricCell::from_mesh(&disc, ci)).collect();
    let outside: BTreeSet<i32> = FieldFrame::of(reference).map(|f| f.outside.into_iter().collect()).unwrap_or_default();

    let extract_vec_cell = |res: &SolveResult, sol: &Solution| -> Result<(Vec<[C; 3]>, LagrangeSpace, usize), Error> {
        if res.physics == "sms" {
            let sp = infer_solution_space(&disc, sol, res, &["ux", "uz", "uy"], &["ux", "Re ux", "uz"])?;
            let (u, stride) = extract_mechanical_cell_u(&disc, sp, sol)?;
            Ok((u, sp, stride))
        } else if res.physics == "ems" {
            let sp = infer_solution_space(&disc, sol, res, &["Ex", "Ez", "Ey"], &["Ex", "Re Ex", "Ez"])?;
            let is_real_wg = res.study == "modes"
                && sol.cell_fields.iter().find(|f| f.name == "Ey").is_some_and(|f| f.im.is_empty());
            let (e, stride) = extract_optical_cell_e(&disc, sp, sol, is_real_wg)?;
            Ok((e, sp, stride))
        } else {
            let ord = res.field_sample_order();
            let sp = if ord <= 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };
            let stride = disc.max_lagrange_nloc(sp);
            let total = nc * stride;
            if let Some(cf) = sol.cell_fields.first() {
                if cf.re.len() == total && cf.nloc == stride {
                    let out = (0..total)
                        .map(|i| [c(cf.re[i], cf.im.get(i).copied().unwrap_or(0.0)), c(0.0, 0.0), c(0.0, 0.0)])
                        .collect();
                    return Ok((out, sp, stride));
                }
            }
            if let Some(f) = sol.fields.first() {
                if let Some(cv) = scatter_nodal_to_cell(&disc, sp, stride, sol, &f.name, &f.name) {
                    let out = cv.into_iter().map(|z| [z, c(0.0, 0.0), c(0.0, 0.0)]).collect();
                    return Ok((out, sp, stride));
                }
            }
            Err(Error::invalid(format!("track_mode_index: unsupported physics '{}'", res.physics)))
        }
    };

    let (ref_cell, ref_space, ref_stride) = extract_vec_cell(reference, ref_sol)?;
    let cand_order = candidate.field_sample_order();
    let q_order = (ref_space.order() + cand_order).max(2);
    let (q_pts_by_ct, q_ref_by_ct) = make_vol_quad_tables(disc.dim, q_order, ref_space);

    let eval_mode_pts =
        |cell_vals: &[[C; 3]], stride: usize, n_by_ct: &[Vec<Vec<f64>>; 5]| -> (Vec<[C; 3]>, Vec<f64>, f64) {
            let mut pts = Vec::new();
            let mut wts = Vec::new();
            let mut norm_sq = 0.0_f64;
            let mut jsh = Vec::new();
            let mut jdxi = Vec::new();
            for (ci, iso) in isos.iter().enumerate().take(nc) {
                if outside.contains(&disc.cell_labels[ci]) {
                    continue;
                }
                let ct = disc.cell_type(ci);
                let idx = ct.code() as usize;
                let q_pts = &q_pts_by_ct[idx];
                let q_ns = &n_by_ct[idx];
                let base = ci * stride;
                for (q, &(xi, wq)) in q_pts.iter().enumerate() {
                    let jac = iso.eval_into(&xi, &mut jsh, &mut jdxi);
                    let mut v = [c(0.0, 0.0); 3];
                    for (a, &na) in q_ns[q].iter().enumerate() {
                        let ca = cell_vals[base + a];
                        v[0] += ca[0] * na;
                        v[1] += ca[1] * na;
                        v[2] += ca[2] * na;
                    }
                    let wt = jac.det.abs() * wq;
                    norm_sq += wt * (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr());
                    pts.push(v);
                    wts.push(wt);
                }
            }
            (pts, wts, norm_sq)
        };

    let (ref_pts, wts, ref_norm_sq) = eval_mode_pts(&ref_cell, ref_stride, &q_ref_by_ct);
    if !(ref_norm_sq > 0.0 && ref_norm_sq.is_finite()) {
        return Ok((ref_mode_idx.min(candidate.solutions.len() - 1), 0.0));
    }

    let space_key = |sp: LagrangeSpace| -> u8 {
        match sp {
            LagrangeSpace::Order1 => 0,
            LagrangeSpace::Order2Serendipity => 1,
            LagrangeSpace::Order2Tensor => 2,
        }
    };
    let mut best_idx = 0usize;
    let mut best_overlap = -1.0_f64;
    let mut cand_tables: BTreeMap<u8, [Vec<Vec<f64>>; 5]> = BTreeMap::new();
    for (j, cand_sol) in candidate.solutions.iter().enumerate() {
        let (cand_cell, cand_space, cand_stride) = extract_vec_cell(candidate, cand_sol)?;
        let n_by_ct = cand_tables
            .entry(space_key(cand_space))
            .or_insert_with(|| make_vol_quad_tables(disc.dim, q_order, cand_space).1);
        let (cand_pts, _, cand_norm_sq) = eval_mode_pts(&cand_cell, cand_stride, n_by_ct);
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

/// Scans every mechanical solution in `mech_result` for a fixed optical/Stokes mode and returns a ranked summary (`P9-3`).
pub fn optomechanics_scan_modes(
    opt_mesh: &Mesh,
    opt_result: &SolveResult,
    stokes: Option<(&Mesh, &SolveResult)>,
    mech_mesh: &Mesh,
    mech_result: &SolveResult,
    opts: &OptomechanicsOptions,
) -> Result<Value, Error> {
    if mech_result.solutions.is_empty() {
        return Err(Error::invalid("mechanical result contains no solutions to scan"));
    }
    let mut modes = Vec::with_capacity(mech_result.solutions.len());
    let mut rigid_body_skipped = 0usize;
    let mut best_gain: Option<(f64, Value)> = None;
    let mut best_g0: Option<(f64, Value)> = None;
    for m_idx in 0..mech_result.solutions.len() {
        let mut o = opts.clone();
        o.mechanical_mode_index = m_idx;
        let rep = optomechanics_with_stokes_meshes(opt_mesh, opt_result, stokes, mech_mesh, mech_result, &o)?;
        if rep.is_rigid_body {
            rigid_body_skipped += 1;
        }
        let row = json!({
            "mechanical_mode": rep.mechanical_mode,
            "mechanical_mode_index": rep.mechanical_mode_index,
            "mechanical_freq_hz": rep.mechanical_freq_hz,
            "is_rigid_body": rep.is_rigid_body,
            "g_om_hz_per_m": rep.g_om_hz_per_m,
            "g_pe_hz": rep.g_pe_hz,
            "g_mb_hz": rep.g_mb_hz,
            "g_0_hz": rep.g_0_hz,
            "g_0_abs_hz": rep.g_0_abs_hz,
            "sbs_gain_w_inv_m_inv": rep.sbs_gain_w_inv_m_inv,
            "sbs_gain_pe_w_inv_m_inv": rep.sbs_gain_pe_w_inv_m_inv,
            "sbs_gain_mb_w_inv_m_inv": rep.sbs_gain_mb_w_inv_m_inv,
            "q_mech": rep.q_mech,
            "warning": rep.warning,
        });
        if !rep.is_rigid_body {
            if let Some(gb) = rep.sbs_gain_w_inv_m_inv.filter(|g| g.is_finite()) {
                if best_gain.as_ref().is_none_or(|(b, _)| gb > *b) {
                    best_gain = Some((gb, row.clone()));
                }
            }
            if best_g0.as_ref().is_none_or(|(b, _)| rep.g_0_abs_hz > *b) {
                best_g0 = Some((rep.g_0_abs_hz, row.clone()));
            }
        }
        modes.push(row);
    }
    let best_mode = best_gain.or(best_g0).map(|(_, v)| v).unwrap_or(Value::Null);
    Ok(json!({
        "analysis": "optomechanics",
        "scan_modes": true,
        "optical_mode": opts.optical_mode_index + 1,
        "optical_mode_index": opts.optical_mode_index,
        "n_modes": modes.len(),
        "rigid_body_modes_skipped": rigid_body_skipped,
        "best_mode": best_mode,
        "modes": modes,
    }))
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
            if opts.scan_modes {
                return optomechanics_scan_modes(mesh, result, stokes_pair, mesh, &mech_res, &opts);
            }
            return Ok(optomechanics_with_stokes_meshes(mesh, result, stokes_pair, mesh, &mech_res, &opts)?.to_json());
        }
        if let Some(opt_res_val) = params.get("optical_result").filter(|v| !v.is_null()) {
            let opt_res: SolveResult = serde_json::from_value(opt_res_val.clone())
                .map_err(|e| Error::invalid(format!("invalid 'optical_result' in params: {e}")))?;
            let stokes_pair = stokes_res.as_ref().map(|r| (mesh, r));
            if opts.scan_modes {
                return optomechanics_scan_modes(mesh, &opt_res, stokes_pair, mesh, result, &opts);
            }
            return Ok(optomechanics_with_stokes_meshes(mesh, &opt_res, stokes_pair, mesh, result, &opts)?.to_json());
        }
        Err(Error::invalid(
            "optomechanics analysis requires both optical ('ems') and mechanical ('sms') results (run via Engine::analyse_with or pass 'mechanical_result' / 'optical_result' in params)",
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::mesh::cells::CellMesh;
    use nyx_physics::CellField;

    #[test]
    fn mixed_2d_tri_quad_and_3d_hex_prism_optomechanics_exact() {
        let mut p11 = [[0.0_f64; 6]; 6];
        p11[0][0] = 0.1;

        let f_opt = 200.0e12;
        let omega_opt = 2.0 * PI * f_opt;
        let f_mech = 2.0e9;
        let rho_si = 2330.0;
        let eps_si = 12.0;
        let eps_clad = 2.0;
        let e0 = 1.0e5;
        let alpha = 1.0e-3; // u_x = alpha * x -> S_xx = alpha

        // 1. 2D Tri + Quad: Core Quad [0, 1 um]^2 (dom 1), Clad two Tris [1 um, 2 um] x [0, 1 um] (dom 2)
        let l = 1.0e-6;
        let ly = 2.0e-6;
        let mut cm2 = CellMesh::<2>::new();
        cm2.points = vec![[0.0, 0.0], [l, 0.0], [2.0 * l, 0.0], [0.0, l], [l, l], [2.0 * l, l]];
        cm2.push_cell(CellType::Quad, &[0, 1, 4, 3], 1);
        cm2.push_cell(CellType::Tri, &[1, 2, 4], 2);
        cm2.push_cell(CellType::Tri, &[2, 5, 4], 2);
        let md2 = MixedDiscretisation::from_cell_mesh(&cm2).unwrap();
        let stride2 = md2.max_lagrange_nloc(LagrangeSpace::Order1);
        assert_eq!(stride2, 4);
        let nc2 = md2.n_cells();
        let mut ex2 = vec![f64::NAN; nc2 * stride2];
        let mut z2 = vec![f64::NAN; nc2 * stride2];
        let mut ux2 = vec![f64::NAN; nc2 * stride2];
        for ci in 0..nc2 {
            let vs = md2.cell(ci);
            for (a, &vi) in vs.iter().enumerate() {
                ex2[ci * stride2 + a] = e0;
                z2[ci * stride2 + a] = 0.0;
                ux2[ci * stride2 + a] = alpha * md2.point(vi as usize)[0];
            }
        }
        let opt_res2 = SolveResult {
            physics: "ems".into(),
            study: "modes".into(),
            dim: 2,
            order: 1,
            solutions: vec![Solution {
                value: Some(f_opt),
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: stride2,
                        re: ex2,
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc: stride2,
                        re: z2.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            ..Default::default()
        };
        let mech_res2 = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            dim: 2,
            order: 1,
            solutions: vec![Solution {
                value: Some(f_mech),
                cell_fields: vec![
                    CellField {
                        name: "ux".into(),
                        unit: "m".into(),
                        nloc: stride2,
                        re: ux2,
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "uz".into(),
                        unit: "m".into(),
                        nloc: stride2,
                        re: z2,
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            ..Default::default()
        };
        let mut opts2 = OptomechanicsOptions {
            length_m: ly,
            optical_freq_hz: Some(f_opt),
            opt_domain_names: [(1, "Core".into()), (2, "Clad".into())].into_iter().collect(),
            mech_domain_names: [(1, "Core".into())].into_iter().collect(),
            ..Default::default()
        };
        opts2.domain_materials.insert(
            "Core".into(),
            OptomechanicsDomainMat {
                eps_r: iso_tensor(eps_si),
                photoelastic: Some(p11),
                rho: rho_si,
                ..Default::default()
            },
        );
        opts2.domain_materials.insert(
            "Clad".into(),
            OptomechanicsDomainMat { eps_r: iso_tensor(eps_clad), photoelastic: None, rho: 0.0, ..Default::default() },
        );

        let m2 = Mesh::D2(cm2);
        let rep2 = optomechanics_with_meshes(&m2, &opt_res2, &m2, &mech_res2, &opts2).unwrap();
        let v_core2 = l * l * ly;
        let want_u2 = EPS0 * (eps_si + eps_clad) * e0 * e0 * v_core2;
        let want_meff2 = rho_si * v_core2 / 3.0;
        let u_max2 = alpha * l;
        // Core normalized u/u_max = x/L -> S_xx = 1/L; pe_int = -(eps_si^2 * p11 * S_xx) * eps0 * E0^2 * V_core
        let pe_int2 = -(eps_si * eps_si * 0.1 * (1.0 / l)) * EPS0 * e0 * e0 * v_core2;
        let want_g_pe2 = pe_int2 * (-omega_opt / (2.0 * want_u2));
        // MB at x = L: u_n = 1.0, e_par = 0, d_perp_1 = eps0 * eps_si * E0, d_perp_2 = eps0 * eps_clad * E0
        let d_prod2 = (EPS0 * eps_clad * e0) * (EPS0 * eps_si * e0);
        let surf_dens2 = -d_prod2 * (1.0 / (EPS0 * eps_si) - 1.0 / (EPS0 * eps_clad));
        let mb_int2 = 1.0 * surf_dens2 * (l * ly);
        let want_g_mb2 = mb_int2 * (-omega_opt / (2.0 * want_u2));
        let _ = u_max2;
        assert!((rep2.u_opt_j - want_u2).abs() < 1e-12 * want_u2);
        assert!((rep2.m_eff_kg - want_meff2).abs() < 1e-12 * want_meff2);
        assert!((rep2.g_om_pe_rad_s_per_m - want_g_pe2).abs() < 1e-12 * want_g_pe2.abs());
        assert!((rep2.g_om_mb_rad_s_per_m - want_g_mb2).abs() < 1e-12 * want_g_mb2.abs());

        // 2. 3D Hex + Prism: Core Hex [0, L]^3 (dom 1), Clad 2 Prisms [L, 2L] x [0, L] x [0, L] (dom 2)
        let mut cm3 = CellMesh::<3>::new();
        cm3.points = vec![
            [0.0, 0.0, 0.0],
            [l, 0.0, 0.0],
            [l, l, 0.0],
            [0.0, l, 0.0],
            [0.0, 0.0, l],
            [l, 0.0, l],
            [l, l, l],
            [0.0, l, l],
            [2.0 * l, 0.0, 0.0],
            [2.0 * l, l, 0.0],
            [2.0 * l, 0.0, l],
            [2.0 * l, l, l],
        ];
        cm3.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        cm3.push_cell(CellType::Prism, &[1, 8, 9, 5, 10, 11], 2);
        cm3.push_cell(CellType::Prism, &[1, 9, 2, 5, 11, 6], 2);
        let md3 = MixedDiscretisation::from_cell_mesh(&cm3).unwrap();
        let stride3 = md3.max_lagrange_nloc(LagrangeSpace::Order1);
        assert_eq!(stride3, 8);
        let nc3 = md3.n_cells();
        let mut ex3 = vec![f64::NAN; nc3 * stride3];
        let mut z3 = vec![f64::NAN; nc3 * stride3];
        let mut ux3 = vec![f64::NAN; nc3 * stride3];
        for ci in 0..nc3 {
            let vs = md3.cell(ci);
            for (a, &vi) in vs.iter().enumerate() {
                ex3[ci * stride3 + a] = e0;
                z3[ci * stride3 + a] = 0.0;
                ux3[ci * stride3 + a] = alpha * md3.point3(vi as usize)[0];
            }
        }
        let opt_res3 = SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            dim: 3,
            order: 1,
            solutions: vec![Solution {
                value: Some(f_opt),
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: stride3,
                        re: ex3,
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ey".into(),
                        unit: "V/m".into(),
                        nloc: stride3,
                        re: z3.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc: stride3,
                        re: z3.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            ..Default::default()
        };
        let mech_res3 = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            dim: 3,
            order: 1,
            solutions: vec![Solution {
                value: Some(f_mech),
                cell_fields: vec![
                    CellField {
                        name: "ux".into(),
                        unit: "m".into(),
                        nloc: stride3,
                        re: ux3,
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "uy".into(),
                        unit: "m".into(),
                        nloc: stride3,
                        re: z3.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "uz".into(),
                        unit: "m".into(),
                        nloc: stride3,
                        re: z3,
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            ..Default::default()
        };
        let m3 = Mesh::D3(cm3);
        let rep3 = optomechanics_with_meshes(&m3, &opt_res3, &m3, &mech_res3, &opts2).unwrap();
        let v_core3 = l * l * l;
        let want_u3 = EPS0 * (eps_si + eps_clad) * e0 * e0 * v_core3;
        let want_meff3 = rho_si * v_core3 / 3.0;
        let pe_int3 = -(eps_si * eps_si * 0.1 * (1.0 / l)) * EPS0 * e0 * e0 * v_core3;
        let want_g_pe3 = pe_int3 * (-omega_opt / (2.0 * want_u3));
        let mb_int3 = 1.0 * surf_dens2 * (l * l);
        let want_g_mb3 = mb_int3 * (-omega_opt / (2.0 * want_u3));
        assert!((rep3.u_opt_j - want_u3).abs() < 1e-12 * want_u3);
        assert!((rep3.m_eff_kg - want_meff3).abs() < 1e-12 * want_meff3);
        assert!((rep3.g_om_pe_rad_s_per_m - want_g_pe3).abs() < 1e-12 * want_g_pe3.abs());
        assert!((rep3.g_om_mb_rad_s_per_m - want_g_mb3).abs() < 1e-12 * want_g_mb3.abs());
    }

    #[test]
    fn rejects_zero_one_based_mode_indices_and_accepts_zero_based_aliases() {
        for key in ["optical_mode", "stokes_mode", "mechanical_mode"] {
            let err = OptomechanicsOptions::from_params(&json!({ key: 0 })).unwrap_err().to_string();
            assert!(
                err.contains("1-based") && err.contains(&format!("{key}_index")),
                "unexpected error for {key}=0: {err}"
            );
        }
        let err_mix = OptomechanicsOptions::from_params(&json!({ "mechanical_mode": 1, "mechanical_mode_index": 0 }))
            .unwrap_err()
            .to_string();
        assert!(err_mix.contains("mutually exclusive"), "got: {err_mix}");

        let o1 = OptomechanicsOptions::from_params(&json!({
            "optical_mode": 2,
            "stokes_mode": 3,
            "mechanical_mode": 4
        }))
        .unwrap();
        let o0 = OptomechanicsOptions::from_params(&json!({
            "optical_mode_index": 1,
            "stokes_mode_index": 2,
            "mechanical_mode_index": 3
        }))
        .unwrap();
        assert_eq!(o1.optical_mode_index, 1);
        assert_eq!(o1.stokes_mode_index, Some(2));
        assert_eq!(o1.mechanical_mode_index, 3);
        assert_eq!(o1.optical_mode_index, o0.optical_mode_index);
        assert_eq!(o1.stokes_mode_index, o0.stokes_mode_index);
        assert_eq!(o1.mechanical_mode_index, o0.mechanical_mode_index);
    }

    #[test]
    fn rigid_body_mode_flag_suppresses_divergent_sbs_gain_and_scan_modes_ranks_physical() {
        let mut p11 = [[0.0_f64; 6]; 6];
        p11[0][0] = 0.1;
        let l = 1.0e-6;
        let mut cm2 = CellMesh::<2>::new();
        cm2.points = vec![[0.0, 0.0], [l, 0.0], [l, l], [0.0, l]];
        cm2.push_cell(CellType::Quad, &[0, 1, 2, 3], 1);
        let md2 = MixedDiscretisation::from_cell_mesh(&cm2).unwrap();
        let stride = md2.max_lagrange_nloc(LagrangeSpace::Order1);
        let nc = md2.n_cells();
        let mut ex = vec![0.0; nc * stride];
        let mut ux = vec![0.0; nc * stride];
        for ci in 0..nc {
            for (a, &vi) in md2.cell(ci).iter().enumerate() {
                ex[ci * stride + a] = 1.0e5;
                ux[ci * stride + a] = 1.0e-3 * md2.point(vi as usize)[0];
            }
        }
        let z = vec![0.0; nc * stride];
        let opt_res = SolveResult {
            physics: "ems".into(),
            study: "modes".into(),
            dim: 2,
            order: 1,
            solutions: vec![Solution {
                value: Some(2.4),
                eigenvalue: Some([2.4, 0.0]),
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: ex,
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ey".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: z.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: z.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            ..Default::default()
        };
        let make_mech_sol = |f_hz: f64| Solution {
            value: Some(f_hz),
            eigenvalue: Some([f_hz, 0.0]),
            cell_fields: vec![
                CellField {
                    name: "ux".into(),
                    unit: "m".into(),
                    nloc: stride,
                    re: ux.clone(),
                    im: vec![],
                    sample_order: Some(1),
                },
                CellField {
                    name: "uy".into(),
                    unit: "m".into(),
                    nloc: stride,
                    re: z.clone(),
                    im: vec![],
                    sample_order: Some(1),
                },
                CellField {
                    name: "uz".into(),
                    unit: "m".into(),
                    nloc: stride,
                    re: z.clone(),
                    im: vec![],
                    sample_order: Some(1),
                },
            ],
            ..Default::default()
        };
        let mech_res = SolveResult {
            physics: "sms".into(),
            study: "modes".into(),
            dim: 2,
            order: 1,
            solutions: vec![make_mech_sol(5.0), make_mech_sol(10.0e9)],
            ..Default::default()
        };
        let mut opts = OptomechanicsOptions {
            length_m: 1.0,
            optical_freq_hz: Some(200.0e12),
            opt_domain_names: [(1, "Core".into())].into_iter().collect(),
            mech_domain_names: [(1, "Core".into())].into_iter().collect(),
            ..Default::default()
        };
        opts.domain_materials.insert(
            "Core".into(),
            OptomechanicsDomainMat {
                eps_r: iso_tensor(12.0),
                photoelastic: Some(p11),
                rho: 2330.0,
                ..Default::default()
            },
        );
        let mesh = Mesh::D2(cm2);

        // Mode 0 is rigid-body (5 Hz <= 1e3 Hz): flagged and SBS gain is suppressed (None)
        let rep0 = optomechanics_with_meshes(&mesh, &opt_res, &mesh, &mech_res, &opts).unwrap();
        assert!(rep0.is_rigid_body);
        assert!(rep0.warning.is_some());
        assert!(rep0.sbs_gain_w_inv_m_inv.is_none());
        assert_eq!(rep0.x_zpf_m, 0.0);

        // Scan modes ranks physical mode 1 above rigid-body mode 0
        let scan = optomechanics_scan_modes(&mesh, &opt_res, None, &mesh, &mech_res, &opts).unwrap();
        assert_eq!(scan["n_modes"].as_u64(), Some(2));
        assert_eq!(scan["rigid_body_modes_skipped"].as_u64(), Some(1));
        assert_eq!(scan["best_mode"]["mechanical_mode_index"].as_u64(), Some(1));
        assert_eq!(scan["best_mode"]["mechanical_mode"].as_u64(), Some(2));
        assert!(scan["best_mode"]["sbs_gain_w_inv_m_inv"].as_f64().is_some_and(|g| g > 0.0 && g.is_finite()));
    }
}
