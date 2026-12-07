// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Unified multi-port microwave network, QEP, Black-Box Quantization (BBQ), `S_21` circle-fit, and
//! Touchstone v1.1 analysis (`NetworkAnalysis`, FR-04).
//!
//! Operates on either a 3D cavity [`CircuitRom`] or a driven frequency-domain [`DrivenPortData`] payload:
//! - **Companion QEP (`CircuitRom`)**: Linearizes `(K_tot + i k_0 C_tot - k_0^2 M_tot) z = 0` into a balanced
//!   `2r x 2r` complex eigenproblem solved via [`femcore::linalg::dense::schur`] to extract damped complex
//!   eigenfrequencies `f_re_Hz + i f_im_Hz`, quality factors `q_c`, and linewidths `kappa_Hz = 2 |f_im|`.
//! - **ROM Frequency-Domain Synthesis**: Synthesizes multi-port `Z(omega)`, `Y(omega)`, and `S(omega)` across
//!   `freqs_hz` directly from `CircuitRom`.
//! - **Schur-Complement Black-Box Quantization (`bbq_modes`)**: Partitions ports into active junction ports `A`
//!   and terminated ports `T`, forms `Y_red(omega) = Y_AA - Y_AT (Y_TT + Y_load)^-1 Y_TA`, locates Foster
//!   parallel-resonance zeros `Im[Y_JJ(omega_m)] = 0`, and extracts `C_{Sigma,m}`, `L_{eff,m}`, `kappa_Hz`,
//!   `q_m`, and `t1_purcell_s`.
//! - **Taubin Algebraic Circle Fit (`s21_fit`, Probst et al. 2015)**: Fits `S_{out,in}(f)` on the complex plane
//!   via centered `3 x 3` Taubin algebraic circle fitting + Gauss–Newton arctan phase fitting for `"hanger"`,
//!   `"transmission"`, and `"reflection"` resonator topologies (`f_r_Hz`, `q_l`, `q_c`, `q_i`, `kappa_Hz`, `phi_0_rad`).
//! - **Touchstone v1.1 (`.sNp`)**: Formats multi-port scattering parameters in `"RI"`, `"MA"`, or `"DB"` format.
#![allow(clippy::needless_range_loop)]

use crate::bode_fano_core::{bode_fano_from_driven_port, BodeFanoReport, BodeFanoRequest};
use crate::circuit::bode_fano::compute_bode_fano_bounds;
use crate::epr::{
    assemble_rom_damping, is_nonlinear_port, jj_flux_scale, jj_inv_l_tot, resolve_ports_with_overrides, C0, EPS0,
    E_CHARGE, MU0, PLANCK_H,
};
use crate::ieee370::{compute_p370_quality, P370QualityReport};
use crate::passivity::scaled_hermitian_eig;
use crate::Analysis;
use femcore::linalg::dense::{schur, solve_small, Dense};
use femcore::linalg::driver::{dense_eigh, dense_gen_eigh, svd_c64_dense};
use femcore::linalg::scalar::{Scalar, C64};
use nyx_physics::{CircuitRom, DrivenPortData, Error, Mesh, RomPort, SolveResult};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{FRAC_PI_4, PI};
use std::fmt::Write as _;
use std::time::Instant;

/// Complex eigenmode extracted from the `2r x 2r` damped `CircuitRom` quadratic eigenvalue problem.
#[derive(Clone, Debug, PartialEq)]
pub struct QepMode {
    pub f_re_hz: f64,
    pub f_im_hz: f64,
    pub q_c: f64,
    pub kappa_hz: f64,
}

impl QepMode {
    pub fn to_json(&self) -> Value {
        json!({
            "f_re_Hz": self.f_re_hz,
            "f_im_Hz": self.f_im_hz,
            "q_c": self.q_c,
            "kappa_Hz": self.kappa_hz,
        })
    }
}

/// Foster zero-crossing mode extracted by Schur-reduced Black-Box Quantization (Nigg et al. 2012).
#[derive(Clone, Debug, PartialEq)]
pub struct BbqMode {
    pub port: String,
    pub f_m_hz: f64,
    pub c_sigma_f: f64,
    pub l_eff_h: f64,
    pub kappa_hz: f64,
    pub q_m: f64,
    pub t1_purcell_s: f64,
    pub foster_zero_residual_s: f64,
    pub foster_zero_rel_residual: f64,
    pub nu_hz: Option<f64>,
    pub alpha_hz: Option<f64>,
}

impl BbqMode {
    pub fn to_json(&self) -> Value {
        let mut obj = json!({
            "port": self.port,
            "f_m_Hz": self.f_m_hz,
            "C_Sigma_F": self.c_sigma_f,
            "L_eff_H": self.l_eff_h,
            "kappa_Hz": self.kappa_hz,
            "q_m": self.q_m,
            "t1_purcell_s": self.t1_purcell_s,
            "foster_zero_residual_S": self.foster_zero_residual_s,
            "foster_zero_rel_residual": self.foster_zero_rel_residual,
        });
        if let Some(nu) = self.nu_hz {
            obj["nu_Hz"] = json!(nu);
        }
        if let Some(alpha) = self.alpha_hz {
            obj["alpha_Hz"] = json!(alpha);
        }
        obj
    }
}

/// Nigg Black-Box Quantization (PRL 108, 240502 (2012)) report from tabulated 1-port admittance `Y(w)` or `.s1p`.
#[derive(Clone, Debug, PartialEq)]
pub struct TabulatedBbqReport {
    pub port: String,
    pub e_j_hz: Option<f64>,
    pub l_j_h: Option<f64>,
    pub modes: Vec<BbqMode>,
    pub f_m_hz: Vec<f64>,
    pub c_sigma_f: Vec<f64>,
    pub l_eff_h: Vec<f64>,
    pub kappa_hz: Vec<f64>,
    pub q_m: Vec<f64>,
    pub t1_purcell_s: Vec<f64>,
    pub nu_hz: Vec<f64>,
    pub alpha_hz: Vec<f64>,
    pub chi_matrix_hz: Vec<Vec<f64>>,
}

impl TabulatedBbqReport {
    pub fn to_json(&self) -> Value {
        json!({
            "port": self.port,
            "e_j_Hz": self.e_j_hz,
            "l_j_H": self.l_j_h,
            "modes": self.modes.iter().map(BbqMode::to_json).collect::<Vec<_>>(),
            "f_m_Hz": self.f_m_hz,
            "C_Sigma_F": self.c_sigma_f,
            "L_eff_H": self.l_eff_h,
            "kappa_Hz": self.kappa_hz,
            "q_m": self.q_m,
            "t1_purcell_s": self.t1_purcell_s,
            "nu_Hz": self.nu_hz,
            "alpha_Hz": self.alpha_hz,
            "chi_matrix_Hz": self.chi_matrix_hz,
        })
    }
}

/// Algebraic Taubin circle + phase-vs-frequency resonator fit (Probst et al. 2015).
#[derive(Clone, Debug, PartialEq)]
pub struct S21CircleFit {
    pub ports: [String; 2],
    pub resonator_branch: String,
    pub f_r_hz: f64,
    pub q_l: f64,
    pub q_c: f64,
    pub q_i: f64,
    pub kappa_hz: f64,
    pub phi_0_rad: f64,
    pub circle_center: [f64; 2],
    pub circle_radius: f64,
    pub circle_fit_rmse: f64,
    pub phase_fit_rmse_rad: f64,
    pub f_r_sigma_hz: Option<f64>,
    pub q_l_sigma: Option<f64>,
    pub q_c_sigma: Option<f64>,
    pub q_i_sigma: Option<f64>,
}

impl S21CircleFit {
    pub fn to_json(&self) -> Value {
        let mut obj = json!({
            "ports": self.ports,
            "resonator_branch": self.resonator_branch,
            "f_r_Hz": self.f_r_hz,
            "q_l": self.q_l,
            "q_c": self.q_c,
            "q_i": self.q_i,
            "kappa_Hz": self.kappa_hz,
            "phi_0_rad": self.phi_0_rad,
            "circle_center": self.circle_center,
            "circle_radius": self.circle_radius,
            "circle_fit_rmse": self.circle_fit_rmse,
            "phase_fit_rmse_rad": self.phase_fit_rmse_rad,
        });
        if let Some(s) = self.f_r_sigma_hz {
            obj["f_r_sigma_Hz"] = json!(s);
        }
        if let Some(s) = self.q_l_sigma {
            obj["q_l_sigma"] = json!(s);
        }
        if let Some(s) = self.q_c_sigma {
            obj["q_c_sigma"] = json!(s);
        }
        if let Some(s) = self.q_i_sigma {
            obj["q_i_sigma"] = json!(s);
        }
        obj
    }
}

/// Wigner–Smith time-delay analysis report (`Q_WS(omega) = +j S^H dS/domega`, seconds).
#[derive(Clone, Debug, PartialEq)]
pub struct WignerSmithReport {
    pub freqs_hz: Vec<f64>,
    pub eigen_delays_s: Vec<Vec<f64>>,
    pub trace_s: Vec<f64>,
    pub max_non_hermiticity_defect: f64,
    pub unitarity_defects: Vec<f64>,
    pub derivative_method: String,
    pub phase_jump_warning: Option<String>,
}

impl WignerSmithReport {
    pub fn to_json(&self) -> Value {
        let mut obj = json!({
            "freqs_Hz": self.freqs_hz,
            "eigen_delays_s": self.eigen_delays_s,
            "trace_s": self.trace_s,
            "max_non_hermiticity_defect": self.max_non_hermiticity_defect,
            "unitarity_defects": self.unitarity_defects,
            "derivative_method": self.derivative_method,
        });
        if let Some(ref warn) = self.phase_jump_warning {
            obj["phase_jump_warning"] = json!(warn);
        }
        obj
    }
}

/// Mixed-mode (differential/common-mode) S-parameter transformation report.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MixedModeReport {
    pub pairs: Vec<[String; 2]>,
    pub pair_labels: Vec<String>,
    pub single_ended_ports: Vec<String>,
    pub diff_z0_ohm: Vec<f64>,
    pub comm_z0_ohm: Vec<f64>,
    pub sdd: Vec<Vec<Vec<[f64; 2]>>>,
    pub sdc: Vec<Vec<Vec<[f64; 2]>>>,
    pub scd: Vec<Vec<Vec<[f64; 2]>>>,
    pub scc: Vec<Vec<Vec<[f64; 2]>>>,
    pub s_mixed: Vec<Vec<Vec<[f64; 2]>>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub touchstone_sdd: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub touchstone_mixed: Option<String>,
}

/// Typed output of [`network`] and [`network_with_params`].
#[derive(Clone, Debug, PartialEq)]
pub struct NetworkReport {
    pub ports: Vec<String>,
    pub freqs_hz: Vec<f64>,
    pub z0_ohm: Vec<Vec<[f64; 2]>>,
    pub s_matrix: Vec<Vec<Vec<[f64; 2]>>>,
    pub z_matrix: Vec<Vec<Vec<[f64; 2]>>>,
    pub y_matrix: Vec<Vec<Vec<[f64; 2]>>>,
    pub qep_modes: Vec<QepMode>,
    pub bbq_modes: Vec<BbqMode>,
    pub nu_hz: Vec<f64>,
    pub alpha_hz: Vec<f64>,
    pub chi_matrix_hz: Vec<Vec<f64>>,
    pub max_foster_zero_residual_s: Option<f64>,
    pub s21_fit: Option<S21CircleFit>,
    pub wigner_smith: Option<WignerSmithReport>,
    pub bode_fano: Option<BodeFanoReport>,
    pub touchstone_snp: Option<String>,
    pub macromodel: Option<crate::macromodel::MacromodelReport>,
    pub mixed_mode: Option<MixedModeReport>,
    pub p370: Option<P370QualityReport>,
    pub elapsed_s: f64,
}

impl NetworkReport {
    pub fn to_json(&self) -> Value {
        let mut obj = json!({
            "ports": self.ports,
            "freqs_Hz": self.freqs_hz,
            "z0_ohm": self.z0_ohm,
            "s_matrix": self.s_matrix,
            "z_matrix": self.z_matrix,
            "y_matrix": self.y_matrix,
            "qep_modes": self.qep_modes.iter().map(QepMode::to_json).collect::<Vec<_>>(),
            "bbq_modes": self.bbq_modes.iter().map(BbqMode::to_json).collect::<Vec<_>>(),
            "elapsed_s": self.elapsed_s,
        });
        if !self.nu_hz.is_empty() {
            obj["nu_Hz"] = json!(self.nu_hz);
        }
        if !self.alpha_hz.is_empty() {
            obj["alpha_Hz"] = json!(self.alpha_hz);
        }
        if !self.chi_matrix_hz.is_empty() {
            obj["chi_matrix_Hz"] = json!(self.chi_matrix_hz);
        }
        if let Some(res) = self.max_foster_zero_residual_s {
            obj["max_foster_zero_residual_S"] = json!(res);
        }
        if let Some(ref fit) = self.s21_fit {
            obj["s21_fit"] = fit.to_json();
        }
        if let Some(ref ws) = self.wigner_smith {
            obj["wigner_smith"] = ws.to_json();
        }
        if let Some(ref bf) = self.bode_fano {
            if let Ok(v) = serde_json::to_value(bf) {
                obj["bode_fano"] = v;
            }
        }
        if let Some(ref snp) = self.touchstone_snp {
            obj["touchstone_snp"] = json!(snp);
        }
        if let Some(ref mm) = self.macromodel {
            if let Ok(v) = serde_json::to_value(mm) {
                obj["macromodel"] = v;
            }
        }
        if let Some(ref mixed) = self.mixed_mode {
            if let Ok(v) = serde_json::to_value(mixed) {
                obj["mixed_mode"] = v;
            }
        }
        if let Some(ref p370) = self.p370 {
            if let Ok(v) = serde_json::to_value(p370) {
                obj["p370"] = v;
            }
        }
        obj
    }
}

/// True when `result` carries a [`CircuitRom`] or [`DrivenPortData`] payload.
pub fn network_applies(result: &SolveResult) -> bool {
    CircuitRom::of(result).is_some() || DrivenPortData::of(result).is_some()
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ResonatorBranch {
    Hanger,
    Transmission,
    Reflection,
}

impl ResonatorBranch {
    fn parse(s: &str) -> Result<Self, Error> {
        match s {
            "hanger" => Ok(Self::Hanger),
            "transmission" => Ok(Self::Transmission),
            "reflection" => Ok(Self::Reflection),
            other => Err(Error::invalid(format!(
                "resonator_branch must be 'hanger', 'transmission', or 'reflection', not '{other}'"
            ))),
        }
    }

    fn as_str(self) -> &'static str {
        match self {
            Self::Hanger => "hanger",
            Self::Transmission => "transmission",
            Self::Reflection => "reflection",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum TouchstoneFormat {
    Ri,
    Ma,
    Db,
}

impl TouchstoneFormat {
    fn parse(s: &str) -> Result<Self, Error> {
        match s.to_ascii_uppercase().as_str() {
            "RI" => Ok(Self::Ri),
            "MA" => Ok(Self::Ma),
            "DB" => Ok(Self::Db),
            _ => Err(Error::invalid(format!("touchstone_format must be 'RI', 'MA', or 'DB', not '{s}'"))),
        }
    }

    fn as_str(self) -> &'static str {
        match self {
            Self::Ri => "RI",
            Self::Ma => "MA",
            Self::Db => "DB",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum TouchstoneVersion {
    V1_1,
    V2_0,
}

impl TouchstoneVersion {
    fn parse(s: &str) -> Result<Self, Error> {
        match s.trim() {
            "1.1" | "1" | "v1.1" | "V1.1" => Ok(Self::V1_1),
            "2.0" | "2" | "v2.0" | "V2.0" => Ok(Self::V2_0),
            other => Err(Error::invalid(format!("touchstone_version must be '1.1' or '2.0', not '{other}'"))),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum FreqScale {
    Hz,
    Khz,
    Mhz,
    Ghz,
}

impl FreqScale {
    fn parse(s: &str) -> Result<Self, Error> {
        match s.trim().to_ascii_uppercase().as_str() {
            "HZ" => Ok(Self::Hz),
            "KHZ" => Ok(Self::Khz),
            "MHZ" => Ok(Self::Mhz),
            "GHZ" => Ok(Self::Ghz),
            other => {
                Err(Error::invalid(format!("frequency_scale must be 'Hz', 'kHz', 'MHz', or 'GHz', not '{other}'")))
            }
        }
    }

    fn factor_hz(self) -> f64 {
        match self {
            Self::Hz => 1.0,
            Self::Khz => 1.0e3,
            Self::Mhz => 1.0e6,
            Self::Ghz => 1.0e9,
        }
    }

    fn as_str(self) -> &'static str {
        match self {
            Self::Hz => "Hz",
            Self::Khz => "kHz",
            Self::Mhz => "MHz",
            Self::Ghz => "GHz",
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
enum ZRefSpec {
    Scalar(f64),
    PerPort(Vec<f64>),
}

#[derive(Clone, Debug)]
struct MixedModeParams {
    pairs: Vec<[Value; 2]>,
    touchstone: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ReflectKind {
    Open,
    Short,
}

impl ReflectKind {
    fn parse(s: &str) -> Result<Self, Error> {
        match s.trim().to_ascii_lowercase().as_str() {
            "open" => Ok(Self::Open),
            "short" => Ok(Self::Short),
            other => Err(Error::invalid(format!("deembed 1x_reflect kind must be 'open' or 'short', not '{other}'"))),
        }
    }

    fn gamma(self) -> C64 {
        match self {
            Self::Open => C64::new(1.0, 0.0),
            Self::Short => C64::new(-1.0, 0.0),
        }
    }
}

#[derive(Clone, Debug)]
enum ThruOrReflectSource {
    Touchstone(String),
    DrivenJson(Value),
}

#[derive(Clone, Debug)]
struct PlaneShiftSpec {
    port: Value,
    length_m: f64,
    n_eff: Option<f64>,
    eps_eff: Option<f64>,
    alpha_np_per_m: f64,
    delay_s: Option<f64>,
}

#[derive(Clone, Debug)]
enum DeembedMethod {
    PlaneShiftsOnly,
    TwoXThru { thru_source: ThruOrReflectSource, pairs: Option<Vec<[Value; 2]>> },
    OneXReflect { reflect_source: ThruOrReflectSource, kind: ReflectKind, ports: Option<Vec<Value>> },
}

#[derive(Clone, Debug)]
struct DeembedParams {
    method: DeembedMethod,
    plane_shifts: Vec<PlaneShiftSpec>,
}

struct NetworkParams {
    terminations_ohm: BTreeMap<String, f64>,
    active_ports: Option<Vec<String>>,
    s21_ports: Option<[String; 2]>,
    resonator_branch: ResonatorBranch,
    has_explicit_branch: bool,
    freqs_hz: Option<Vec<f64>>,
    y_re: Option<Vec<f64>>,
    y_im: Option<Vec<f64>>,
    touchstone_input: Option<String>,
    z0_ohm_override: Option<f64>,
    z_ref_ohm: Option<ZRefSpec>,
    e_j_hz: Option<f64>,
    l_j_h: Option<f64>,
    c_j_f: f64,
    shunt_jj: bool,
    port_name: Option<String>,
    touchstone_format: Option<TouchstoneFormat>,
    touchstone_version: Option<TouchstoneVersion>,
    freq_scale: Option<FreqScale>,
    freq_multiplier: Option<f64>,
    wigner_smith: bool,
    bode_fano: Option<BodeFanoRequest>,
    macromodel: Option<crate::macromodel::MacromodelOptions>,
    mixed_mode: Option<MixedModeParams>,
    quality_p370: bool,
    include_dc: bool,
    deembed: Option<DeembedParams>,
}

impl Default for NetworkParams {
    fn default() -> Self {
        Self {
            terminations_ohm: BTreeMap::new(),
            active_ports: None,
            s21_ports: None,
            resonator_branch: ResonatorBranch::Hanger,
            has_explicit_branch: false,
            freqs_hz: None,
            y_re: None,
            y_im: None,
            touchstone_input: None,
            z0_ohm_override: None,
            z_ref_ohm: None,
            e_j_hz: None,
            l_j_h: None,
            c_j_f: 0.0,
            shunt_jj: false,
            port_name: None,
            touchstone_format: None,
            touchstone_version: None,
            freq_scale: None,
            freq_multiplier: None,
            wigner_smith: false,
            bode_fano: None,
            macromodel: None,
            mixed_mode: None,
            quality_p370: false,
            include_dc: false,
            deembed: None,
        }
    }
}

impl NetworkParams {
    fn from_json(params: &Value) -> Result<Self, Error> {
        if params.is_null() {
            return Ok(Self::default());
        }
        let map = params
            .as_object()
            .ok_or_else(|| Error::invalid("network analysis params must be a JSON object or null"))?;

        let mut terminations_ohm = BTreeMap::new();
        if let Some(v) = map.get("terminations_ohm").filter(|v| !v.is_null()) {
            let obj =
                v.as_object().ok_or_else(|| Error::invalid("terminations_ohm must be a port-keyed JSON object"))?;
            for (k, val) in obj {
                let r = if let Some(s) = val.as_str() {
                    match s {
                        "short" => 0.0,
                        "open" => f64::INFINITY,
                        _ => {
                            return Err(Error::invalid(format!(
                                "terminations_ohm['{k}'] string must be 'short' or 'open'"
                            )));
                        }
                    }
                } else {
                    val.as_f64().filter(|&x| x.is_finite() && x >= 0.0).ok_or_else(|| {
                        Error::invalid(format!(
                            "terminations_ohm['{k}'] must be a non-negative finite impedance in Ohm, 'short', or 'open'"
                        ))
                    })?
                };
                terminations_ohm.insert(k.clone(), r);
            }
        }

        let active_ports = match map.get("active_ports") {
            None | Some(Value::Null) => None,
            Some(Value::Array(arr)) => {
                let mut out = Vec::with_capacity(arr.len());
                for (i, item) in arr.iter().enumerate() {
                    let s = item
                        .as_str()
                        .ok_or_else(|| Error::invalid(format!("active_ports[{i}] must be a port name string")))?;
                    out.push(s.to_string());
                }
                Some(out)
            }
            _ => return Err(Error::invalid("active_ports must be an array of port name strings")),
        };

        let s21_ports = match map.get("s21_ports") {
            None | Some(Value::Null) => None,
            Some(Value::Array(arr)) => {
                if arr.len() != 2 {
                    return Err(Error::invalid("s21_ports must be a 2-element array [input_port, output_port]"));
                }
                let p0 = arr[0]
                    .as_str()
                    .ok_or_else(|| Error::invalid("s21_ports[0] must be a port name string"))?
                    .to_string();
                let p1 = arr[1]
                    .as_str()
                    .ok_or_else(|| Error::invalid("s21_ports[1] must be a port name string"))?
                    .to_string();
                Some([p0, p1])
            }
            _ => return Err(Error::invalid("s21_ports must be a 2-element array [input_port, output_port]")),
        };

        let (resonator_branch, has_explicit_branch) = match map.get("resonator_branch") {
            None | Some(Value::Null) => (ResonatorBranch::Hanger, false),
            Some(Value::String(s)) => (ResonatorBranch::parse(s)?, true),
            _ => return Err(Error::invalid("resonator_branch must be 'hanger', 'transmission', or 'reflection'")),
        };

        let freqs_hz = match map.get("freqs_hz") {
            None | Some(Value::Null) => None,
            Some(Value::Array(arr)) => {
                if arr.is_empty() {
                    return Err(Error::invalid("freqs_hz must not be empty"));
                }
                let mut f_vec = Vec::with_capacity(arr.len());
                for (i, v) in arr.iter().enumerate() {
                    let f = v.as_f64().filter(|&x| x.is_finite() && x > 0.0).ok_or_else(|| {
                        Error::invalid(format!("freqs_hz[{i}] must be a positive finite frequency in Hz"))
                    })?;
                    if let Some(&prev) = f_vec.last() {
                        if f <= prev {
                            return Err(Error::invalid("freqs_hz must be strictly ascending"));
                        }
                    }
                    f_vec.push(f);
                }
                Some(f_vec)
            }
            _ => return Err(Error::invalid("freqs_hz must be an array of positive numbers")),
        };

        let touchstone_format = match map.get("touchstone_format") {
            None | Some(Value::Null) => None,
            Some(Value::String(s)) => Some(TouchstoneFormat::parse(s)?),
            _ => return Err(Error::invalid("touchstone_format must be 'RI', 'MA', or 'DB'")),
        };

        let wigner_smith = match map.get("wigner_smith") {
            None | Some(Value::Null) => false,
            Some(Value::Bool(b)) => *b,
            _ => return Err(Error::invalid("wigner_smith must be a boolean")),
        };

        let bode_fano: Option<BodeFanoRequest> = match map.get("bode_fano") {
            None | Some(Value::Null) => None,
            Some(Value::Bool(true)) => Some(BodeFanoRequest::default()),
            Some(Value::Bool(false)) => None,
            Some(v @ Value::Object(_)) => Some(
                serde_json::from_value(v.clone())
                    .map_err(|e| Error::invalid(format!("invalid bode_fano params: {e}")))?,
            ),
            _ => return Err(Error::invalid("bode_fano must be a JSON object or boolean")),
        };
        let macromodel = match map.get("macromodel") {
            None | Some(Value::Null) | Some(Value::Bool(false)) => None,
            Some(Value::Bool(true)) => Some(crate::macromodel::MacromodelOptions::default()),
            Some(v @ Value::Object(_)) => Some(
                serde_json::from_value(v.clone())
                    .map_err(|e| Error::invalid(format!("invalid macromodel params: {e}")))?,
            ),
            _ => return Err(Error::invalid("macromodel must be a JSON object or boolean")),
        };

        let parse_finite_vec = |key: &str| -> Result<Option<Vec<f64>>, Error> {
            match map.get(key) {
                None | Some(Value::Null) => Ok(None),
                Some(Value::Array(arr)) => {
                    let mut out = Vec::with_capacity(arr.len());
                    for (i, v) in arr.iter().enumerate() {
                        let x = v
                            .as_f64()
                            .filter(|x| x.is_finite())
                            .ok_or_else(|| Error::invalid(format!("{key}[{i}] must be a finite number")))?;
                        out.push(x);
                    }
                    Ok(Some(out))
                }
                _ => Err(Error::invalid(format!("{key} must be an array of finite numbers"))),
            }
        };

        let (mut y_re, mut y_im) = (parse_finite_vec("y_re")?, parse_finite_vec("y_im")?);
        if y_re.is_none() && y_im.is_none() {
            if let Some(arr) = map.get("y").filter(|v| !v.is_null()).and_then(Value::as_array) {
                let mut re = Vec::with_capacity(arr.len());
                let mut im = Vec::with_capacity(arr.len());
                for (i, v) in arr.iter().enumerate() {
                    let pair = v
                        .as_array()
                        .filter(|p| p.len() == 2)
                        .ok_or_else(|| Error::invalid(format!("y[{i}] must be [re, im]")))?;
                    let yr = pair[0]
                        .as_f64()
                        .filter(|x| x.is_finite())
                        .ok_or_else(|| Error::invalid(format!("y[{i}][0] must be finite")))?;
                    let yi = pair[1]
                        .as_f64()
                        .filter(|x| x.is_finite())
                        .ok_or_else(|| Error::invalid(format!("y[{i}][1] must be finite")))?;
                    re.push(yr);
                    im.push(yi);
                }
                y_re = Some(re);
                y_im = Some(im);
            }
        }
        if y_re.is_some() != y_im.is_some() {
            return Err(Error::invalid("y_re and y_im must both be supplied together"));
        }

        let touchstone_input = ["touchstone", "s1p", "s2p", "s3p", "s4p", "snp", "touchstone_s1p", "touchstone_snp"]
            .iter()
            .find_map(|k| map.get(*k).filter(|v| !v.is_null()))
            .map(|v| {
                v.as_str().ok_or_else(|| Error::invalid("touchstone / s1p input must be a string")).map(str::to_string)
            })
            .transpose()?;

        let parse_pos_scalar = |key: &str| -> Result<Option<f64>, Error> {
            match map.get(key) {
                None | Some(Value::Null) => Ok(None),
                Some(v) => {
                    let x = v
                        .as_f64()
                        .filter(|x| x.is_finite() && *x > 0.0)
                        .ok_or_else(|| Error::invalid(format!("{key} must be a positive finite number")))?;
                    Ok(Some(x))
                }
            }
        };
        let z0_ohm_override = match map.get("z0_ohm") {
            None | Some(Value::Null) | Some(Value::Array(_)) => None,
            Some(v) => {
                let x = v
                    .as_f64()
                    .filter(|x| x.is_finite() && *x > 0.0)
                    .ok_or_else(|| Error::invalid("z0_ohm must be a positive finite number"))?;
                Some(x)
            }
        };
        let parse_z_ref_value = |v: &Value, key: &str| -> Result<ZRefSpec, Error> {
            if let Some(x) = v.as_f64() {
                if !x.is_finite() || x <= 0.0 {
                    return Err(Error::invalid(format!("{key} must be a positive finite number")));
                }
                return Ok(ZRefSpec::Scalar(x));
            }
            if let Some(arr) = v.as_array() {
                if arr.is_empty() {
                    return Err(Error::invalid(format!("{key} array must not be empty")));
                }
                let mut out = Vec::with_capacity(arr.len());
                for (i, item) in arr.iter().enumerate() {
                    let x = item
                        .as_f64()
                        .filter(|x| x.is_finite() && *x > 0.0)
                        .ok_or_else(|| Error::invalid(format!("{key}[{i}] must be a positive finite number")))?;
                    out.push(x);
                }
                return Ok(ZRefSpec::PerPort(out));
            }
            Err(Error::invalid(format!(
                "{key} must be a positive finite number or non-empty array of positive finite numbers"
            )))
        };
        let z_ref_ohm = if let Some(v) = map.get("z_ref_ohm").filter(|v| !v.is_null()) {
            Some(parse_z_ref_value(v, "z_ref_ohm")?)
        } else if let Some(v) = map.get("Z_0").filter(|v| !v.is_null()) {
            Some(parse_z_ref_value(v, "Z_0")?)
        } else if let Some(v) = map.get("Z0_ohm").filter(|v| !v.is_null()) {
            Some(parse_z_ref_value(v, "Z0_ohm")?)
        } else if let Some(v) = map.get("z0_ohm").filter(|v| !v.is_null()) {
            // Preserve legacy `{ "touchstone": ..., "z0_ohm": ... }` import behavior when no explicit `z_ref_ohm`
            if (touchstone_input.is_none() && y_re.is_none()) || v.is_array() {
                Some(parse_z_ref_value(v, "z0_ohm")?)
            } else {
                None
            }
        } else {
            None
        };

        let touchstone_version = match map.get("touchstone_version") {
            None | Some(Value::Null) => None,
            Some(Value::String(s)) => Some(TouchstoneVersion::parse(s)?),
            _ => return Err(Error::invalid("touchstone_version must be '1.1' or '2.0'")),
        };
        let freq_scale = match map.get("frequency_scale") {
            None | Some(Value::Null) => None,
            Some(Value::String(s)) => Some(FreqScale::parse(s)?),
            _ => return Err(Error::invalid("frequency_scale must be 'Hz', 'kHz', 'MHz', or 'GHz'")),
        };
        let freq_multiplier = parse_pos_scalar("frequency_multiplier")?;

        let mixed_mode = match map.get("mixed_mode") {
            None | Some(Value::Null) | Some(Value::Bool(false)) => None,
            Some(Value::Object(mm)) => {
                let raw_pairs =
                    mm.get("pairs").and_then(Value::as_array).filter(|a| !a.is_empty()).ok_or_else(|| {
                        Error::invalid("mixed_mode.pairs must be a non-empty array of [pos, neg] pairs")
                    })?;
                let mut pairs = Vec::with_capacity(raw_pairs.len());
                for (i, item) in raw_pairs.iter().enumerate() {
                    let arr = item
                        .as_array()
                        .filter(|a| a.len() == 2)
                        .ok_or_else(|| Error::invalid(format!("mixed_mode.pairs[{i}] must be [pos, neg]")))?;
                    pairs.push([arr[0].clone(), arr[1].clone()]);
                }
                let touchstone = match mm.get("touchstone").or_else(|| mm.get("touchstone_sdd")) {
                    None | Some(Value::Null) => false,
                    Some(Value::Bool(b)) => *b,
                    _ => return Err(Error::invalid("mixed_mode.touchstone must be a boolean")),
                };
                Some(MixedModeParams { pairs, touchstone })
            }
            _ => return Err(Error::invalid("mixed_mode must be a JSON object { pairs: [[p+, p-], ...] }")),
        };

        let quality_p370 = match map.get("quality") {
            None | Some(Value::Null) | Some(Value::Bool(false)) => false,
            Some(Value::Bool(true)) => true,
            Some(Value::String(s))
                if s.eq_ignore_ascii_case("p370")
                    || s.eq_ignore_ascii_case("ieee370")
                    || s.eq_ignore_ascii_case("ieee_p370") =>
            {
                true
            }
            _ => return Err(Error::invalid("quality must be 'p370' or a boolean")),
        };

        let include_dc = match map.get("include_dc") {
            None | Some(Value::Null) => false,
            Some(Value::Bool(b)) => *b,
            _ => return Err(Error::invalid("include_dc must be a boolean")),
        };

        let deembed = match map.get("deembed") {
            None | Some(Value::Null) => None,
            Some(Value::Object(dm)) => {
                let mut plane_shifts = Vec::new();
                if let Some(ps_val) = dm.get("plane_shifts").filter(|v| !v.is_null()) {
                    let ps_arr = ps_val
                        .as_array()
                        .ok_or_else(|| Error::invalid("deembed.plane_shifts must be an array of objects"))?;
                    for (i, item) in ps_arr.iter().enumerate() {
                        let ps_obj = item.as_object().ok_or_else(|| {
                            Error::invalid(format!("deembed.plane_shifts[{i}] must be a JSON object"))
                        })?;
                        let port = ps_obj
                            .get("port")
                            .filter(|v| !v.is_null())
                            .cloned()
                            .ok_or_else(|| Error::invalid(format!("deembed.plane_shifts[{i}].port is required")))?;
                        let length_val = ps_obj.get("length_m").filter(|v| !v.is_null());
                        let delay_val = ps_obj.get("delay_s").filter(|v| !v.is_null());
                        if length_val.is_none() && delay_val.is_none() {
                            return Err(Error::invalid(format!(
                                "deembed.plane_shifts[{i}] requires 'length_m' or 'delay_s'"
                            )));
                        }
                        let length_m = match length_val {
                            None => 0.0,
                            Some(v) => v.as_f64().filter(|x| x.is_finite()).ok_or_else(|| {
                                Error::invalid(format!("deembed.plane_shifts[{i}].length_m must be finite"))
                            })?,
                        };
                        let delay_s = match delay_val {
                            None => None,
                            Some(v) => Some(v.as_f64().filter(|x| x.is_finite()).ok_or_else(|| {
                                Error::invalid(format!("deembed.plane_shifts[{i}].delay_s must be finite"))
                            })?),
                        };
                        let n_eff = match ps_obj.get("n_eff") {
                            None | Some(Value::Null) => None,
                            Some(v) => Some(v.as_f64().filter(|x| x.is_finite() && *x > 0.0).ok_or_else(|| {
                                Error::invalid(format!("deembed.plane_shifts[{i}].n_eff must be positive finite"))
                            })?),
                        };
                        let eps_eff = match ps_obj.get("eps_eff") {
                            None | Some(Value::Null) => None,
                            Some(v) => Some(v.as_f64().filter(|x| x.is_finite() && *x > 0.0).ok_or_else(|| {
                                Error::invalid(format!("deembed.plane_shifts[{i}].eps_eff must be positive finite"))
                            })?),
                        };
                        let alpha_np_per_m = match ps_obj.get("alpha_np_per_m") {
                            None | Some(Value::Null) => 0.0,
                            Some(v) => v.as_f64().filter(|x| x.is_finite()).ok_or_else(|| {
                                Error::invalid(format!("deembed.plane_shifts[{i}].alpha_np_per_m must be finite"))
                            })?,
                        };
                        plane_shifts.push(PlaneShiftSpec { port, length_m, n_eff, eps_eff, alpha_np_per_m, delay_s });
                    }
                }

                let method_name = match dm.get("method") {
                    None | Some(Value::Null) => {
                        if dm.get("thru_s2p").is_some() || dm.get("thru_driven").is_some() {
                            "2x_thru"
                        } else if dm.get("reflect_s1p").is_some() || dm.get("reflect_driven").is_some() {
                            "1x_reflect"
                        } else if !plane_shifts.is_empty() {
                            "plane_shifts"
                        } else {
                            return Err(Error::invalid(
                                "deembed requires 'plane_shifts', 'method: 2x_thru', or 'method: 1x_reflect'",
                            ));
                        }
                    }
                    Some(Value::String(s)) => s.trim(),
                    _ => return Err(Error::invalid("deembed.method must be a string")),
                };

                let method = match method_name.to_ascii_lowercase().replace('-', "_").as_str() {
                    "plane_shift" | "plane_shifts" => {
                        if plane_shifts.is_empty() {
                            return Err(Error::invalid("deembed plane_shifts must be non-empty"));
                        }
                        DeembedMethod::PlaneShiftsOnly
                    }
                    "2x_thru" | "two_x_thru" => {
                        let thru_source = if let Some(v) = dm.get("thru_s2p").filter(|v| !v.is_null()) {
                            let s = v
                                .as_str()
                                .ok_or_else(|| Error::invalid("deembed.thru_s2p must be a Touchstone string"))?;
                            ThruOrReflectSource::Touchstone(s.to_string())
                        } else if let Some(v) = dm.get("thru_driven").filter(|v| !v.is_null()) {
                            ThruOrReflectSource::DrivenJson(v.clone())
                        } else {
                            return Err(Error::invalid(
                                "deembed 2x_thru requires 'thru_s2p' (Touchstone) or 'thru_driven' (DrivenPortData)",
                            ));
                        };
                        let pairs = if let Some(p_val) = dm.get("pairs").filter(|v| !v.is_null()) {
                            let arr = p_val.as_array().filter(|a| !a.is_empty()).ok_or_else(|| {
                                Error::invalid("deembed.pairs must be a non-empty array of [p_l, p_r]")
                            })?;
                            let mut out = Vec::with_capacity(arr.len());
                            for (i, item) in arr.iter().enumerate() {
                                let p2 = item.as_array().filter(|a| a.len() == 2).ok_or_else(|| {
                                    Error::invalid(format!("deembed.pairs[{i}] must be a 2-element array [p_l, p_r]"))
                                })?;
                                out.push([p2[0].clone(), p2[1].clone()]);
                            }
                            Some(out)
                        } else if let Some(p_val) = dm.get("ports").filter(|v| !v.is_null()) {
                            let p2 = p_val
                                .as_array()
                                .filter(|a| a.len() == 2)
                                .ok_or_else(|| Error::invalid("deembed.ports for 2x_thru must be [p_l, p_r]"))?;
                            Some(vec![[p2[0].clone(), p2[1].clone()]])
                        } else {
                            None
                        };
                        DeembedMethod::TwoXThru { thru_source, pairs }
                    }
                    "1x_reflect" | "one_x_reflect" => {
                        let reflect_source = if let Some(v) = dm.get("reflect_s1p").filter(|v| !v.is_null()) {
                            let s = v
                                .as_str()
                                .ok_or_else(|| Error::invalid("deembed.reflect_s1p must be a Touchstone string"))?;
                            ThruOrReflectSource::Touchstone(s.to_string())
                        } else if let Some(v) = dm.get("reflect_driven").filter(|v| !v.is_null()) {
                            ThruOrReflectSource::DrivenJson(v.clone())
                        } else {
                            return Err(Error::invalid(
                                "deembed 1x_reflect requires 'reflect_s1p' (Touchstone) or 'reflect_driven' (DrivenPortData)",
                            ));
                        };
                        let kind = match dm.get("kind") {
                            None | Some(Value::Null) => ReflectKind::Open,
                            Some(Value::String(s)) => ReflectKind::parse(s)?,
                            _ => return Err(Error::invalid("deembed 1x_reflect.kind must be 'open' or 'short'")),
                        };
                        let ports = match dm.get("ports") {
                            None | Some(Value::Null) => None,
                            Some(Value::Array(arr)) if !arr.is_empty() => Some(arr.clone()),
                            _ => return Err(Error::invalid("deembed 1x_reflect.ports must be a non-empty array")),
                        };
                        DeembedMethod::OneXReflect { reflect_source, kind, ports }
                    }
                    other => {
                        return Err(Error::invalid(format!(
                            "unknown deembed.method '{other}'; expected 'plane_shifts', '2x_thru', or '1x_reflect'"
                        )));
                    }
                };
                Some(DeembedParams { method, plane_shifts })
            }
            _ => return Err(Error::invalid("deembed must be a JSON object")),
        };

        let e_j_hz = parse_pos_scalar("e_j_hz")?;
        let l_j_h = parse_pos_scalar("l_j_h")?;
        let c_j_f = match map.get("c_j_f") {
            None | Some(Value::Null) => 0.0,
            Some(v) => v
                .as_f64()
                .filter(|x| x.is_finite() && *x >= 0.0)
                .ok_or_else(|| Error::invalid("c_j_f must be a non-negative finite capacitance in F"))?,
        };
        let shunt_jj = match map.get("shunt_jj") {
            None | Some(Value::Null) => false,
            Some(Value::Bool(b)) => *b,
            _ => return Err(Error::invalid("shunt_jj must be a boolean")),
        };
        let port_name = match map.get("port_name") {
            None | Some(Value::Null) => None,
            Some(Value::String(s)) if !s.trim().is_empty() => Some(s.trim().to_string()),
            _ => return Err(Error::invalid("port_name must be a non-empty string")),
        };

        Ok(Self {
            terminations_ohm,
            active_ports,
            s21_ports,
            resonator_branch,
            has_explicit_branch,
            freqs_hz,
            y_re,
            y_im,
            touchstone_input,
            z0_ohm_override,
            z_ref_ohm,
            e_j_hz,
            l_j_h,
            c_j_f,
            shunt_jj,
            port_name,
            touchstone_format,
            touchstone_version,
            freq_scale,
            freq_multiplier,
            wigner_smith,
            bode_fano,
            macromodel,
            mixed_mode,
            quality_p370,
            include_dc,
            deembed,
        })
    }
}

// ------------------------------------------------------------------ 1. Companion QEP & CircuitRom S/Z/Y Synthesis

fn assemble_rom_km(rom: &CircuitRom, ports: &[RomPort]) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let r = rom.k_r.len();
    let mut k_tot = rom.k_r.clone();
    let mut m_tot = rom.m_r.clone();
    for (p, port) in ports.iter().enumerate() {
        if !is_nonlinear_port(port) {
            continue;
        }
        let inv_l = jj_inv_l_tot(port.l_j_h.unwrap_or(0.0), port.e_l_hz.unwrap_or(0.0));
        let ak = MU0 * inv_l;
        let am = port.c_j_f / EPS0;
        for i in 0..r {
            let bi = rom.b_r[i].get(p).copied().unwrap_or(0.0);
            if bi == 0.0 {
                continue;
            }
            for j in 0..r {
                let bj = rom.b_r[j].get(p).copied().unwrap_or(0.0);
                k_tot[i][j] += ak * bi * bj;
                m_tot[i][j] += am * bi * bj;
            }
        }
    }
    (k_tot, m_tot)
}

/// Solves the `2r x 2r` companion QEP `(K_tot + i k_0 C_tot - k_0^2 M_tot) z = 0` via `femcore::linalg::dense::schur`.
fn solve_rom_qep(rom: &CircuitRom, ports: &[RomPort], c_tot: &[Vec<f64>]) -> Result<Vec<QepMode>, Error> {
    let r = rom.k_r.len();
    if r == 0 {
        return Ok(Vec::new());
    }
    let (k_tot, m_tot) = assemble_rom_km(rom, ports);

    let mut m_flat = Vec::with_capacity(r * r);
    for row in &m_tot {
        m_flat.extend_from_slice(row);
    }
    let (m_eigs, m_vecs) = dense_eigh(&m_flat, r).map_err(Error::from_kernel)?;
    let m_max = m_eigs.iter().copied().fold(0.0_f64, f64::max);
    if m_max <= 0.0 {
        return Err(Error::invalid("CircuitRom mass matrix M_tot is not positive definite"));
    }

    // Build M_tot^{-1/2} = V diag(lam^{-1/2}) V^T
    let mut m_inv_sqrt = vec![vec![0.0; r]; r];
    for (k, &lam) in m_eigs.iter().enumerate() {
        if lam <= 1.0e-14 * m_max {
            return Err(Error::invalid("CircuitRom mass matrix M_tot is numerically singular"));
        }
        let s = 1.0 / lam.sqrt();
        let vk = &m_vecs[k];
        for i in 0..r {
            for j in 0..r {
                m_inv_sqrt[i][j] += s * vk[i] * vk[j];
            }
        }
    }

    let cong = |a: &[Vec<f64>]| -> Vec<Vec<f64>> {
        let mut am = vec![vec![0.0; r]; r];
        for i in 0..r {
            for j in 0..r {
                let mut s = 0.0;
                for k in 0..r {
                    s += a[i][k] * m_inv_sqrt[k][j];
                }
                am[i][j] = s;
            }
        }
        let mut out = vec![vec![0.0; r]; r];
        for i in 0..r {
            for j in i..r {
                let mut s = 0.0;
                for k in 0..r {
                    s += m_inv_sqrt[k][i] * am[k][j];
                }
                out[i][j] = s;
                out[j][i] = s;
            }
        }
        out
    };

    let k_tilde = cong(&k_tot);
    let c_tilde = if c_tot.len() == r { cong(c_tot) } else { vec![vec![0.0; r]; r] };

    let mut k_frob2 = 0.0;
    for row in &k_tilde {
        for &v in row {
            k_frob2 += v * v;
        }
    }
    let s0 = (k_frob2.sqrt() / (r as f64).sqrt()).sqrt().max(1.0);
    let inv_s0 = 1.0 / s0;
    let inv_s0_sq = inv_s0 * inv_s0;

    let mut comp = Dense::<C64>::zeros(2 * r, 2 * r);
    for i in 0..r {
        comp[(i, r + i)] = C64::ONE;
        for j in 0..r {
            comp[(r + i, j)] = C64::new(k_tilde[i][j] * inv_s0_sq, 0.0);
            comp[(r + i, r + j)] = C64::new(0.0, c_tilde[i][j] * inv_s0);
        }
    }

    let (t_mat, _) = schur(&comp).map_err(|e| Error::from_kernel(e.to_string()))?;
    let k0_to_hz = C0 / (2.0 * PI);
    let mut cands: Vec<QepMode> = Vec::new();
    for i in 0..(2 * r) {
        let k0 = t_mat[(i, i)].scale(s0);
        let f_re = k0.re * k0_to_hz;
        let f_im = k0.im * k0_to_hz;
        if f_re.is_finite() && f_re > 1.0e3 {
            let kappa_hz = 2.0 * f_im.abs();
            let q_c = if kappa_hz > 1.0e-15 * f_re { f_re / kappa_hz } else { f64::INFINITY };
            cands.push(QepMode { f_re_hz: f_re, f_im_hz: f_im, q_c, kappa_hz });
        }
    }
    cands.sort_by(|a, b| a.f_re_hz.total_cmp(&b.f_re_hz));

    if !rom.modes.is_empty() && cands.len() > rom.modes.len() {
        let mut used = vec![false; cands.len()];
        let mut picked = Vec::with_capacity(rom.modes.len());
        for row in &rom.modes {
            let mut best = None;
            let mut best_d = f64::INFINITY;
            for (k, cm) in cands.iter().enumerate() {
                if !used[k] {
                    let d = (cm.f_re_hz - row.freq_hz).abs() / row.freq_hz.max(1.0);
                    if d < best_d {
                        best_d = d;
                        best = Some(k);
                    }
                }
            }
            if let Some(k) = best {
                used[k] = true;
                picked.push(cands[k].clone());
            }
        }
        picked.sort_by(|a, b| a.f_re_hz.total_cmp(&b.f_re_hz));
        Ok(picked)
    } else if rom.r_static > 0 && rom.modes.is_empty() {
        Ok(cands.into_iter().filter(|m| m.f_re_hz < 50.0e9).collect())
    } else {
        Ok(cands)
    }
}

/// Inverts a `p x p` complex matrix `a` with tiny diagonal regularization fallback for rank-deficient ROMs,
/// returning `Err` if the matrix is zero, non-finite, or numerically singular.
fn invert_complex_matrix(a: &Dense<C64>) -> Result<Dense<C64>, Error> {
    let p = a.rows();
    if p == 0 {
        return Ok(Dense::zeros(0, 0));
    }
    let scale = a.frobenius();
    if !scale.is_finite() || scale == 0.0 {
        return Err(Error::invalid("complex matrix is numerically singular"));
    }
    let mut reg_a = a.clone();
    let mut out = Dense::<C64>::zeros(p, p);
    for attempt in 0..2 {
        let mut ok = true;
        for col in 0..p {
            let mut rhs = vec![C64::ZERO; p];
            rhs[col] = C64::ONE;
            if let Some(sol) = solve_small(&reg_a, &rhs) {
                for r in 0..p {
                    out[(r, col)] = sol[r];
                }
            } else {
                ok = false;
                break;
            }
        }
        if ok && out.is_finite() {
            return Ok(out);
        }
        if attempt == 0 {
            for d in 0..p {
                reg_a[(d, d)] += C64::new(1.0e-14 * scale, 0.0);
            }
        }
    }
    Err(Error::invalid("complex matrix is numerically singular"))
}

/// Converts a `p x p` impedance matrix `Z` and positive reference impedances `z0_ports` into
/// `(S, (Z_n + I)^{-1})` where `S = (Z_n - I)(Z_n + I)^{-1}`.
fn z_to_s_with_inv(z_mat: &Dense<C64>, z0_ports: &[f64]) -> Result<(Dense<C64>, Dense<C64>), Error> {
    let p = z_mat.rows();
    if p == 0 {
        return Ok((Dense::zeros(0, 0), Dense::zeros(0, 0)));
    }
    let inv_sqrt_z0: Vec<f64> = z0_ports.iter().map(|&z| 1.0 / z.max(1.0e-30).sqrt()).collect();
    let mut zn_minus = Dense::<C64>::zeros(p, p);
    let mut zn_plus = Dense::<C64>::zeros(p, p);
    for i in 0..p {
        for j in 0..p {
            let zn_ij = z_mat[(i, j)].scale(inv_sqrt_z0[i] * inv_sqrt_z0[j]);
            let d = if i == j { C64::ONE } else { C64::ZERO };
            zn_minus[(i, j)] = zn_ij - d;
            zn_plus[(i, j)] = zn_ij + d;
        }
    }
    let zn_plus_inv = invert_complex_matrix(&zn_plus)?;
    Ok((zn_minus.matmul(&zn_plus_inv), zn_plus_inv))
}

/// Converts a `p x p` impedance matrix `Z` and positive reference impedances `z0_ports` into `S = (Z_n - I)(Z_n + I)^-1`.
fn z_to_s_matrix(z_mat: &Dense<C64>, z0_ports: &[f64]) -> Result<Dense<C64>, Error> {
    z_to_s_with_inv(z_mat, z0_ports).map(|(s, _)| s)
}

/// Evaluates `dS/domega = 2 (Z_n + I)^{-1} (dZ_n/domega) (Z_n + I)^{-1}` for constant real `z0_ports`.
fn ds_domega_from_dz(dz_domega: &Dense<C64>, z0_ports: &[f64], zn_plus_inv: &Dense<C64>) -> Dense<C64> {
    let p = dz_domega.rows();
    if p == 0 {
        return Dense::zeros(0, 0);
    }
    let inv_sqrt_z0: Vec<f64> = z0_ports.iter().map(|&z| 1.0 / z.max(1.0e-30).sqrt()).collect();
    let dzn = Dense::from_fn(p, p, |i, j| dz_domega[(i, j)].scale(inv_sqrt_z0[i] * inv_sqrt_z0[j]));
    let prod = zn_plus_inv.matmul(&dzn).matmul(zn_plus_inv);
    Dense::from_fn(p, p, |i, j| prod[(i, j)].scale(2.0))
}

fn solve_rom_system_col(a_mat: &Dense<C64>, rhs: &[C64]) -> Option<Vec<C64>> {
    if let Some(s) = solve_small(a_mat, rhs) {
        return Some(s);
    }
    let r = a_mat.rows();
    let mut reg = a_mat.clone();
    let sc = reg.frobenius().max(1.0e-30);
    for d in 0..r {
        reg[(d, d)] += C64::new(0.0, 1.0e-14 * sc);
    }
    solve_small(&reg, rhs)
}

type RomZyDz = (Dense<C64>, Dense<C64>, Option<Dense<C64>>);

/// Evaluates the open-circuit `Z(omega)`, `Y(omega)`, and optionally analytical `dZ/domega`.
fn eval_rom_zy_core(
    rom: &CircuitRom,
    k_tot: &[Vec<f64>],
    m_tot: &[Vec<f64>],
    c_internal: &[Vec<f64>],
    omega: f64,
    need_dz: bool,
) -> Option<RomZyDz> {
    let r = rom.k_r.len();
    let p_ports = rom.ports.len();
    if r == 0 || p_ports == 0 {
        return None;
    }
    let k0 = omega / C0;
    let mut a_mat = Dense::<C64>::zeros(r, r);
    for i in 0..r {
        for j in 0..r {
            let re = k_tot[i][j] - k0 * k0 * m_tot[i][j];
            let im = if c_internal.len() == r { k0 * c_internal[i][j] } else { 0.0 };
            a_mat[(i, j)] = C64::new(re, im);
        }
    }

    let mut x_cols: Vec<Vec<C64>> = Vec::with_capacity(p_ports);
    for q in 0..p_ports {
        let rhs: Vec<C64> = (0..r).map(|i| C64::new(rom.b_r[i].get(q).copied().unwrap_or(0.0), 0.0)).collect();
        x_cols.push(solve_rom_system_col(&a_mat, &rhs)?);
    }

    let bt_mul = |cols: &[Vec<C64>], scale: C64| -> Dense<C64> {
        let mut out = Dense::<C64>::zeros(p_ports, p_ports);
        for p in 0..p_ports {
            for q in 0..p_ports {
                let mut acc = C64::ZERO;
                for i in 0..r {
                    let bp = rom.b_r[i].get(p).copied().unwrap_or(0.0);
                    if bp != 0.0 {
                        acc += cols[q][i].scale(bp);
                    }
                }
                out[(p, q)] = scale * acc;
            }
        }
        out
    };

    let z_mat = bt_mul(&x_cols, C64::new(0.0, omega * MU0));
    let y_mat = invert_complex_matrix(&z_mat).ok()?;

    let dz_opt = if need_dz {
        let inv_c0 = 1.0 / C0;
        let mut dx_cols = Vec::with_capacity(p_ports);
        for xq in &x_cols {
            let mut rhs = vec![C64::ZERO; r];
            for i in 0..r {
                let mut acc = C64::ZERO;
                for j in 0..r {
                    let da_re = -2.0 * k0 * inv_c0 * m_tot[i][j];
                    let da_im = if c_internal.len() == r { inv_c0 * c_internal[i][j] } else { 0.0 };
                    acc -= C64::new(da_re, da_im) * xq[j];
                }
                rhs[i] = acc;
            }
            dx_cols.push(solve_rom_system_col(&a_mat, &rhs)?);
        }
        let dz_a = bt_mul(&x_cols, C64::new(0.0, MU0));
        let dz_b = bt_mul(&dx_cols, C64::new(0.0, omega * MU0));
        let dz = Dense::from_fn(p_ports, p_ports, |i, j| dz_a[(i, j)] + dz_b[(i, j)]);
        Some(dz)
    } else {
        None
    };

    Some((z_mat, y_mat, dz_opt))
}

/// Evaluates the open-circuit impedance `Z(omega)` (`P x P`) and short-circuit admittance `Y(omega)` (`P x P`)
/// of `rom` at angular frequency `omega` (rad/s) using passive internal loss `c_internal` (excluding external port loads).
fn eval_rom_zy_at_omega(
    rom: &CircuitRom,
    k_tot: &[Vec<f64>],
    m_tot: &[Vec<f64>],
    c_internal: &[Vec<f64>],
    omega: f64,
) -> Option<(Dense<C64>, Dense<C64>)> {
    eval_rom_zy_core(rom, k_tot, m_tot, c_internal, omega, false).map(|(z, y, _)| (z, y))
}

fn ds_domega_finite_diff(freqs_hz: &[f64], s_mats: &[Dense<C64>]) -> Vec<Dense<C64>> {
    let n = freqs_hz.len();
    let p = s_mats.first().map_or(0, Dense::rows);
    let mut derivs = Vec::with_capacity(n);
    if n == 2 {
        let dw = 2.0 * PI * (freqs_hz[1] - freqs_hz[0]);
        let ds = Dense::from_fn(p, p, |r, c| (s_mats[1][(r, c)] - s_mats[0][(r, c)]).scale(1.0 / dw));
        derivs.push(ds.clone());
        derivs.push(ds);
        return derivs;
    }
    for k in 0..n {
        let (ia, ib, ic, mode) = if k == 0 {
            (0, 1, 2, 0u8)
        } else if k + 1 == n {
            (n - 3, n - 2, n - 1, 2u8)
        } else {
            (k - 1, k, k + 1, 1u8)
        };
        let h1 = 2.0 * PI * (freqs_hz[ib] - freqs_hz[ia]);
        let h2 = 2.0 * PI * (freqs_hz[ic] - freqs_hz[ib]);
        let sum = h1 + h2;
        let (ca, cb, cc) = match mode {
            0 => (-(2.0 * h1 + h2) / (h1 * sum), sum / (h1 * h2), -h1 / (h2 * sum)),
            1 => (-h2 / (h1 * sum), (h2 - h1) / (h1 * h2), h1 / (h2 * sum)),
            _ => (h2 / (h1 * sum), -sum / (h1 * h2), (h1 + 2.0 * h2) / (h2 * sum)),
        };
        derivs.push(Dense::from_fn(p, p, |r, c| {
            s_mats[ia][(r, c)].scale(ca) + s_mats[ib][(r, c)].scale(cb) + s_mats[ic][(r, c)].scale(cc)
        }));
    }
    derivs
}

/// Evaluates the Wigner–Smith time-delay matrix `Q_WS(omega) = +j S^H dS/domega` (`e^{+j*omega*t}` phasor).
fn compute_wigner_smith(
    freqs_hz: &[f64],
    s_mats: &[Dense<C64>],
    analytic_ds: Option<&[Dense<C64>]>,
) -> Result<WignerSmithReport, Error> {
    let n = freqs_hz.len();
    let p = s_mats.first().map_or(0, Dense::rows);
    if n == 0 || s_mats.len() != n || p == 0 {
        return Err(Error::invalid("wigner_smith requires non-empty ports and frequency grid"));
    }
    if analytic_ds.is_none() && n < 2 {
        return Err(Error::invalid("wigner_smith requires at least 2 frequencies for finite-difference derivative"));
    }

    let mut max_phase_jump = 0.0_f64;
    for k in 0..n.saturating_sub(1) {
        let s0 = &s_mats[k];
        let s1 = &s_mats[k + 1];
        for r in 0..p {
            for c in 0..p {
                let a = s0[(r, c)];
                let b = s1[(r, c)];
                if a.norm() > 1.0e-2 && b.norm() > 1.0e-2 {
                    max_phase_jump = max_phase_jump.max((b * a.conj()).arg().abs());
                }
            }
        }
    }
    let phase_jump_warning = if max_phase_jump > FRAC_PI_4 {
        Some(format!(
            "consecutive S-matrix phase step reached {max_phase_jump:.3} rad (> pi/4); refine freqs_hz to avoid under-resolved group delay"
        ))
    } else {
        None
    };

    let fd_holder: Vec<Dense<C64>>;
    let (ds_slice, derivative_method) = match analytic_ds {
        Some(ds) if ds.len() == n => (ds, "analytic_rom".to_string()),
        _ => {
            fd_holder = ds_domega_finite_diff(freqs_hz, s_mats);
            (fd_holder.as_slice(), "lagrange_2nd_order_fd".to_string())
        }
    };

    let mut eigen_delays_s = Vec::with_capacity(n);
    let mut trace_s = Vec::with_capacity(n);
    let mut unitarity_defects = Vec::with_capacity(n);
    let mut max_non_hermiticity_defect = 0.0_f64;
    let imag_j = C64::new(0.0, 1.0);

    for k in 0..n {
        let s = &s_mats[k];
        let ds = &ds_slice[k];

        // Q_WS = +j S^H (dS/domega)
        let mut q_ws = Dense::<C64>::zeros(p, p);
        let mut shs = Dense::<C64>::zeros(p, p);
        for i in 0..p {
            for m in 0..p {
                let mut acc_q = C64::ZERO;
                let mut acc_u = C64::ZERO;
                for r in 0..p {
                    let sri_conj = s[(r, i)].conj();
                    acc_q += sri_conj * ds[(r, m)];
                    acc_u += sri_conj * s[(r, m)];
                }
                q_ws[(i, m)] = imag_j * acc_q;
                shs[(i, m)] = acc_u;
            }
        }

        let mut u_sq = 0.0_f64;
        for i in 0..p {
            for j in 0..p {
                let target = if i == j { C64::ONE } else { C64::ZERO };
                u_sq += (target - shs[(i, j)]).norm_sqr();
            }
        }
        unitarity_defects.push(u_sq.sqrt());

        let mut nh_sq = 0.0_f64;
        let mut q_sym = Dense::<C64>::zeros(p, p);
        for i in 0..p {
            for j in 0..p {
                let diff = q_ws[(i, j)] - q_ws[(j, i)].conj();
                nh_sq += diff.norm_sqr();
                q_sym[(i, j)] = (q_ws[(i, j)] + q_ws[(j, i)].conj()).scale(0.5);
            }
        }
        let q_norm = q_ws.frobenius().max(1.0e-30);
        max_non_hermiticity_defect = max_non_hermiticity_defect.max(nh_sq.sqrt() / q_norm);

        let (mut evals, _) = scaled_hermitian_eig(&q_sym)?;
        evals.sort_by(|a, b| a.total_cmp(b));
        let tr: f64 = (0..p).map(|i| q_ws[(i, i)].re).sum();
        eigen_delays_s.push(evals);
        trace_s.push(tr);
    }

    Ok(WignerSmithReport {
        freqs_hz: freqs_hz.to_vec(),
        eigen_delays_s,
        trace_s,
        max_non_hermiticity_defect,
        unitarity_defects,
        derivative_method,
        phase_jump_warning,
    })
}

fn dense_to_pairs(m: &Dense<C64>) -> Vec<Vec<[f64; 2]>> {
    (0..m.rows()).map(|i| (0..m.cols()).map(|j| [m[(i, j)].re, m[(i, j)].im]).collect()).collect()
}

fn pairs_to_dense(m: &[Vec<[f64; 2]>]) -> Dense<C64> {
    let r = m.len();
    let c = m.first().map_or(0, Vec::len);
    Dense::from_fn(r, c, |i, j| C64::new(m[i][j][0], m[i][j][1]))
}

// ------------------------------------------------------------------ 2. Schur-Complement Black-Box Quantization (BBQ)

/// Computes `Y_red = Y_AA - Y_AT (Y_TT + Y_load)^-1 Y_TA`, using the algebraically identical dual
/// impedance Schur form `(Z_AA - Z_AT (Z_TT + Z_load)^-1 Z_TA)^-1` whenever `Z` is rank-deficient
/// (`P > r`, where `Y = Z^-1` is regularized) or near an admittance pole.
pub(crate) fn schur_reduced_admittance(
    y_full: &Dense<C64>,
    z_full: &Dense<C64>,
    y_is_exact: bool,
    active_idx: &[usize],
    term_idx: &[usize],
    z_load_ohm: &[f64],
) -> Result<Dense<C64>, Error> {
    let na = active_idx.len();
    if na == 0 {
        return Ok(Dense::zeros(0, 0));
    }

    if y_is_exact && y_full.is_finite() {
        // In Y-space, a shorted termination (Z_L = 0 => V_t = 0) already corresponds to dropping that port.
        // Finite Z_L > 0 adds 1/Z_L to Y_tt; open ("open" / +inf) leaves Y_tt unchanged and Schur-eliminates I_t = 0.
        let mut eff_idx = Vec::with_capacity(term_idx.len());
        let mut eff_zl = Vec::with_capacity(term_idx.len());
        for (&ti, &zl) in term_idx.iter().zip(z_load_ohm) {
            if zl != 0.0 {
                eff_idx.push(ti);
                eff_zl.push(zl);
            }
        }
        let nt = eff_idx.len();
        let y_aa = Dense::from_fn(na, na, |i, j| y_full[(active_idx[i], active_idx[j])]);
        if nt == 0 {
            return Ok(y_aa);
        }
        let y_at = Dense::from_fn(na, nt, |i, j| y_full[(active_idx[i], eff_idx[j])]);
        let y_ta = Dense::from_fn(nt, na, |i, j| y_full[(eff_idx[i], active_idx[j])]);
        let mut y_tt = Dense::from_fn(nt, nt, |i, j| y_full[(eff_idx[i], eff_idx[j])]);
        for (t, &zl) in eff_zl.iter().enumerate() {
            if zl.is_finite() && zl > 0.0 {
                y_tt[(t, t)] += C64::new(1.0 / zl, 0.0);
            }
        }
        let mut x_ta = Dense::<C64>::zeros(nt, na);
        let mut y_ok = true;
        for col in 0..na {
            let rhs: Vec<C64> = (0..nt).map(|r| y_ta[(r, col)]).collect();
            if let Some(sol) = solve_small(&y_tt, &rhs) {
                for r in 0..nt {
                    x_ta[(r, col)] = sol[r];
                }
            } else {
                y_ok = false;
                break;
            }
        }
        if y_ok {
            let corr = y_at.matmul(&x_ta);
            return Ok(Dense::from_fn(na, na, |i, j| y_aa[(i, j)] - corr[(i, j)]));
        }
    }

    // In Z-space, an open termination (I_t = 0) already corresponds to dropping that port; Z_L = 0 stays with Z_L = 0.
    let mut z_eff_idx = Vec::with_capacity(term_idx.len());
    let mut z_eff_zl = Vec::with_capacity(term_idx.len());
    for (&ti, &zl) in term_idx.iter().zip(z_load_ohm) {
        if zl.is_finite() {
            z_eff_idx.push(ti);
            z_eff_zl.push(zl);
        }
    }
    let nt = z_eff_idx.len();
    if nt == 0 {
        let z_aa = Dense::from_fn(na, na, |i, j| z_full[(active_idx[i], active_idx[j])]);
        return invert_complex_matrix(&z_aa);
    }

    // Exact Frobenius-Schur / Woodbury dual form on Z (immune to P > r rank deficiency of Z)
    let z_aa = Dense::from_fn(na, na, |i, j| z_full[(active_idx[i], active_idx[j])]);
    let z_at = Dense::from_fn(na, nt, |i, j| z_full[(active_idx[i], z_eff_idx[j])]);
    let z_ta = Dense::from_fn(nt, na, |i, j| z_full[(z_eff_idx[i], active_idx[j])]);
    let mut z_tt = Dense::from_fn(nt, nt, |i, j| z_full[(z_eff_idx[i], z_eff_idx[j])]);
    for (t, &zl) in z_eff_zl.iter().enumerate() {
        z_tt[(t, t)] += C64::new(zl, 0.0);
    }
    let z_tt_inv = invert_complex_matrix(&z_tt)?;
    let z_corr = z_at.matmul(&z_tt_inv.matmul(&z_ta));
    let z_red = Dense::from_fn(na, na, |i, j| z_aa[(i, j)] - z_corr[(i, j)]);
    invert_complex_matrix(&z_red)
}

/// Evaluates a 4-point Lagrange cubic polynomial and its derivative at `x`.
fn eval_lagrange4_and_deriv(xs: [f64; 4], ys: [f64; 4], x: f64) -> (f64, f64) {
    let mut val = 0.0;
    let mut der = 0.0;
    for i in 0..4 {
        let mut li = 1.0;
        let mut denom = 1.0;
        for j in 0..4 {
            if i != j {
                li *= x - xs[j];
                denom *= xs[i] - xs[j];
            }
        }
        let w = ys[i] / denom;
        val += w * li;
        let mut sum_prod = 0.0;
        for k in 0..4 {
            if k == i {
                continue;
            }
            let mut p = 1.0;
            for j in 0..4 {
                if j != i && j != k {
                    p *= x - xs[j];
                }
            }
            sum_prod += p;
        }
        der += w * sum_prod;
    }
    (val, der)
}

#[allow(clippy::too_many_arguments)]
fn extract_bbq_modes(
    ports: &[String],
    freqs_hz: &[f64],
    y_mats: &[Dense<C64>],
    z_mats: &[Dense<C64>],
    z0_grid: &[Vec<f64>],
    active_idx: &[usize],
    term_idx: &[usize],
    terminations_ohm: &BTreeMap<String, f64>,
    qep_hints_hz: &[f64],
    exact_rom_eval: Option<&dyn Fn(f64) -> Option<Dense<C64>>>,
) -> Result<Vec<BbqMode>, Error> {
    let n_pts = freqs_hz.len();
    if n_pts < 2 || active_idx.is_empty() {
        return Ok(Vec::new());
    }

    let y_is_exact = exact_rom_eval.is_none();
    let mut y_red_grid = Vec::with_capacity(n_pts);
    for k in 0..n_pts {
        let z_loads: Vec<f64> = term_idx
            .iter()
            .map(|&ti| {
                terminations_ohm.get(&ports[ti]).copied().unwrap_or_else(|| z0_grid[k].get(ti).copied().unwrap_or(50.0))
            })
            .collect();
        y_red_grid.push(schur_reduced_admittance(&y_mats[k], &z_mats[k], y_is_exact, active_idx, term_idx, &z_loads)?);
    }

    let refine_rom_bracket = |eval_fn: &dyn Fn(f64) -> Option<Dense<C64>>,
                              a_slot: usize,
                              port_name: &str,
                              mut lo: f64,
                              mut hi: f64,
                              mut flo: f64,
                              mut fhi: f64|
     -> Option<BbqMode> {
        let scale_ref = (flo.abs() + fhi.abs()).max(1e-30);
        let mut wm = lo - flo * (hi - lo) / (fhi - flo).max(1e-300);
        let mut last_side: i8 = 0;
        for iter in 0..48 {
            wm = wm.clamp(lo, hi);
            let ym_mat = eval_fn(wm)?;
            let fm = ym_mat[(a_slot, a_slot)].im;
            if fm.abs() <= 1.0e-15 * scale_ref || (hi - lo) <= 1.0e-14 * wm {
                break;
            }
            if fm > 0.0 {
                hi = wm;
                fhi = fm;
                if last_side == 1 {
                    flo *= 0.5;
                }
                last_side = 1;
            } else {
                lo = wm;
                flo = fm;
                if last_side == -1 {
                    fhi *= 0.5;
                }
                last_side = -1;
            }
            let sec = lo - flo * (hi - lo) / (fhi - flo).max(1e-300);
            wm = if iter % 6 == 5 || !(sec > lo && sec < hi) { 0.5 * (lo + hi) } else { sec };
        }
        let dw = (1.0e-7 * wm).max(1.0);
        let (ym, yp, yn) = (eval_fn(wm)?, eval_fn(wm + dw)?, eval_fn(wm - dw)?);
        let y_center = ym[(a_slot, a_slot)];
        let d_im_dw = (yp[(a_slot, a_slot)].im - yn[(a_slot, a_slot)].im) / (2.0 * dw);
        if d_im_dw <= 0.0 {
            return None;
        }
        let c_sigma_f = 0.5 * d_im_dw;
        let f_m_hz = wm / (2.0 * PI);
        let l_eff_h = 1.0 / (wm * wm * c_sigma_f);
        let re_y = y_center.re.max(0.0);
        let kappa_rad_s = re_y / c_sigma_f;
        let kappa_hz = kappa_rad_s / (2.0 * PI);
        let q_m = if kappa_hz > 1.0e-15 * f_m_hz { f_m_hz / kappa_hz } else { f64::INFINITY };
        let t1_purcell_s = if kappa_rad_s > 1.0e-30 { 1.0 / kappa_rad_s } else { f64::INFINITY };
        let foster_zero_residual_s = y_center.im.abs();
        let foster_zero_rel_residual = foster_zero_residual_s / (wm * d_im_dw).max(1.0e-300);
        Some(BbqMode {
            port: port_name.to_string(),
            f_m_hz,
            c_sigma_f,
            l_eff_h,
            kappa_hz,
            q_m,
            t1_purcell_s,
            foster_zero_residual_s,
            foster_zero_rel_residual,
            nu_hz: None,
            alpha_hz: None,
        })
    };

    let mut modes: Vec<BbqMode> = Vec::new();
    let push_dedup = |modes: &mut Vec<BbqMode>, cand: BbqMode| {
        if !modes.iter().any(|m| m.port == cand.port && (m.f_m_hz - cand.f_m_hz).abs() <= 1.0e-5 * cand.f_m_hz) {
            modes.push(cand);
        }
    };

    for (a_slot, &orig_p) in active_idx.iter().enumerate() {
        let port_name = &ports[orig_p];
        for k in 0..(n_pts - 1) {
            let y0 = y_red_grid[k][(a_slot, a_slot)];
            let y1 = y_red_grid[k + 1][(a_slot, a_slot)];
            if !(y0.is_finite() && y1.is_finite()) {
                continue;
            }
            if !(y0.im <= 0.0 && y1.im > 0.0) {
                continue;
            }
            let w0 = 2.0 * PI * freqs_hz[k];
            let w1 = 2.0 * PI * freqs_hz[k + 1];
            if w1 <= w0 {
                continue;
            }

            if let Some(eval_fn) = exact_rom_eval {
                if let Some(m) = refine_rom_bracket(eval_fn, a_slot, port_name, w0, w1, y0.im, y1.im) {
                    push_dedup(&mut modes, m);
                }
            } else {
                // Discrete DrivenPortData interpolation (4-point cubic when n_pts >= 4, linear otherwise)
                let mut wm = w0 - y0.im * (w1 - w0) / (y1.im - y0.im).max(1e-300);
                let (re_y, d_im_dw, foster_im) = if n_pts >= 4 {
                    let i0 = k.saturating_sub(1).min(n_pts - 4);
                    let ws = [
                        2.0 * PI * freqs_hz[i0],
                        2.0 * PI * freqs_hz[i0 + 1],
                        2.0 * PI * freqs_hz[i0 + 2],
                        2.0 * PI * freqs_hz[i0 + 3],
                    ];
                    let ims = [
                        y_red_grid[i0][(a_slot, a_slot)].im,
                        y_red_grid[i0 + 1][(a_slot, a_slot)].im,
                        y_red_grid[i0 + 2][(a_slot, a_slot)].im,
                        y_red_grid[i0 + 3][(a_slot, a_slot)].im,
                    ];
                    let res = [
                        y_red_grid[i0][(a_slot, a_slot)].re,
                        y_red_grid[i0 + 1][(a_slot, a_slot)].re,
                        y_red_grid[i0 + 2][(a_slot, a_slot)].re,
                        y_red_grid[i0 + 3][(a_slot, a_slot)].re,
                    ];
                    // Guard against nearby pole distorting cubic stencil
                    let lin_slope = (y1.im - y0.im) / (w1 - w0);
                    let (_, d0) = eval_lagrange4_and_deriv(ws, ims, wm);
                    if d0 > 0.2 * lin_slope && d0 < 5.0 * lin_slope {
                        for _ in 0..8 {
                            let (fv, dv) = eval_lagrange4_and_deriv(ws, ims, wm);
                            if dv <= 0.0 {
                                break;
                            }
                            let next = wm - fv / dv;
                            if next < w0 || next > w1 {
                                break;
                            }
                            wm = next;
                        }
                        let (im_m, slope_m) = eval_lagrange4_and_deriv(ws, ims, wm);
                        let (re_m, _) = eval_lagrange4_and_deriv(ws, res, wm);
                        (re_m, slope_m, im_m)
                    } else {
                        let t = (wm - w0) / (w1 - w0);
                        let im_lin = y0.im + t * (y1.im - y0.im);
                        (y0.re + t * (y1.re - y0.re), lin_slope, im_lin)
                    }
                } else {
                    let t = (wm - w0) / (w1 - w0);
                    let im_lin = y0.im + t * (y1.im - y0.im);
                    (y0.re + t * (y1.re - y0.re), (y1.im - y0.im) / (w1 - w0), im_lin)
                };

                if d_im_dw > 0.0 {
                    let c_sigma_f = 0.5 * d_im_dw;
                    let f_m_hz = wm / (2.0 * PI);
                    let l_eff_h = 1.0 / (wm * wm * c_sigma_f);
                    let re_pos = re_y.max(0.0);
                    let kappa_rad_s = re_pos / c_sigma_f;
                    let kappa_hz = kappa_rad_s / (2.0 * PI);
                    let q_m = if kappa_hz > 1.0e-15 * f_m_hz { f_m_hz / kappa_hz } else { f64::INFINITY };
                    let t1_purcell_s = if kappa_rad_s > 1.0e-30 { 1.0 / kappa_rad_s } else { f64::INFINITY };
                    let foster_zero_residual_s = foster_im.abs();
                    let foster_zero_rel_residual = foster_zero_residual_s / (wm * d_im_dw).max(1.0e-300);
                    push_dedup(
                        &mut modes,
                        BbqMode {
                            port: port_name.clone(),
                            f_m_hz,
                            c_sigma_f,
                            l_eff_h,
                            kappa_hz,
                            q_m,
                            t1_purcell_s,
                            foster_zero_residual_s,
                            foster_zero_rel_residual,
                            nu_hz: None,
                            alpha_hz: None,
                        },
                    );
                }
            }
        }

        // Fine local bracket scan around QEP eigenfrequency hints to catch narrow dispersive pole-zero pairs
        if let Some(eval_fn) = exact_rom_eval {
            let f_min_grid = freqs_hz[0] * 0.98;
            let f_max_grid = freqs_hz[n_pts - 1] * 1.02;
            for &f_hint in qep_hints_hz {
                if !(f_hint.is_finite() && f_hint >= f_min_grid && f_hint <= f_max_grid && f_hint > 0.0) {
                    continue;
                }
                if modes.iter().any(|m| m.port == *port_name && (m.f_m_hz - f_hint).abs() <= 5.0e-3 * f_hint) {
                    continue;
                }
                let n_local = 256usize;
                let w_lo = 2.0 * PI * f_hint * 0.99;
                let w_hi = 2.0 * PI * f_hint * 1.01;
                let mut prev_w = w_lo;
                let mut prev_im = eval_fn(w_lo).map(|ym| ym[(a_slot, a_slot)].im).unwrap_or(f64::NAN);
                for s in 1..=n_local {
                    let cur_w = w_lo + (w_hi - w_lo) * (s as f64) / (n_local as f64);
                    let cur_im = eval_fn(cur_w).map(|ym| ym[(a_slot, a_slot)].im).unwrap_or(f64::NAN);
                    if prev_im.is_finite() && cur_im.is_finite() && prev_im <= 0.0 && cur_im > 0.0 {
                        if let Some(m) = refine_rom_bracket(eval_fn, a_slot, port_name, prev_w, cur_w, prev_im, cur_im)
                        {
                            push_dedup(&mut modes, m);
                        }
                    }
                    prev_w = cur_w;
                    prev_im = cur_im;
                }
            }
        }
    }

    modes.sort_by(|a, b| a.f_m_hz.total_cmp(&b.f_m_hz));
    Ok(modes)
}

fn resolve_optional_jj(e_j_hz: Option<f64>, l_j_h: Option<f64>) -> Result<(Option<f64>, Option<f64>), Error> {
    if let Some(ej) = e_j_hz {
        if !ej.is_finite() || ej <= 0.0 {
            return Err(Error::invalid(format!("e_j_hz must be finite and positive, got {ej}")));
        }
    }
    if let Some(lj) = l_j_h {
        if !lj.is_finite() || lj <= 0.0 {
            return Err(Error::invalid(format!("l_j_h must be finite and positive, got {lj}")));
        }
    }
    let scale = jj_flux_scale();
    match (e_j_hz, l_j_h) {
        (Some(ej), Some(lj)) => Ok((Some(ej), Some(lj))),
        (Some(ej), None) => Ok((Some(ej), Some(scale / ej))),
        (None, Some(lj)) => Ok((Some(scale / lj), Some(lj))),
        (None, None) => Ok((None, None)),
    }
}

/// Computes Nigg et al. (PRL 108, 240502 (2012)) Kerr anharmonicities `alpha_Hz`, cross-Kerr
/// `chi_matrix_Hz`, and Lamb-shifted transitions `nu_Hz` from extracted Foster modes and `E_J`.
fn populate_nigg_bbq(modes: &mut [BbqMode], e_j_hz: Option<f64>) -> (Vec<f64>, Vec<f64>, Vec<Vec<f64>>) {
    let m = modes.len();
    if m == 0 {
        return (Vec::new(), Vec::new(), Vec::new());
    }
    let Some(ej) = e_j_hz.filter(|&e| e.is_finite() && e > 0.0) else {
        return (Vec::new(), Vec::new(), Vec::new());
    };
    let phi_sq: Vec<f64> =
        modes.iter().map(|mode| (2.0 * E_CHARGE * E_CHARGE) / (PLANCK_H * mode.f_m_hz * mode.c_sigma_f)).collect();
    let alpha_hz: Vec<f64> = phi_sq.iter().map(|&p2| -0.5 * ej * p2 * p2).collect();
    let mut chi_matrix_hz = vec![vec![0.0; m]; m];
    for i in 0..m {
        for j in 0..m {
            if i != j {
                chi_matrix_hz[i][j] = -ej * phi_sq[i] * phi_sq[j];
            }
        }
    }
    let mut nu_hz = Vec::with_capacity(m);
    for i in 0..m {
        let sum_chi: f64 = (0..m).filter(|&j| j != i).map(|j| chi_matrix_hz[i][j]).sum();
        let nu = modes[i].f_m_hz + alpha_hz[i] + 0.5 * sum_chi;
        nu_hz.push(nu);
        modes[i].nu_hz = Some(nu);
        modes[i].alpha_hz = Some(alpha_hz[i]);
    }
    (nu_hz, alpha_hz, chi_matrix_hz)
}

/// Parsed Touchstone 1-port grid `(freqs_hz, y_re, y_im, z0_ohm)`.
pub type TouchstoneGrid = (Vec<f64>, Vec<f64>, Vec<f64>, f64);

/// Parses a Touchstone v1.1 `.s1p` / `.y1p` / `.z1p` string into `(freqs_hz, y_re, y_im, z0_ohm)`.
pub fn parse_touchstone_s1p(text: &str, z0_override_ohm: Option<f64>) -> Result<TouchstoneGrid, Error> {
    if let Some(z0) = z0_override_ohm {
        if !z0.is_finite() || z0 <= 0.0 {
            return Err(Error::invalid(format!("z0_ohm must be finite and positive, got {z0}")));
        }
    }
    let mut freq_scale = 1.0e9_f64; // Touchstone default GHz
    let mut param_kind = 'S';
    let mut fmt = TouchstoneFormat::Ma;
    let mut r_ref = 50.0_f64;

    let mut freqs_hz = Vec::new();
    let mut y_re = Vec::new();
    let mut y_im = Vec::new();

    for (line_no, raw_line) in text.lines().enumerate() {
        let no_comment = raw_line.split('!').next().unwrap_or("").trim();
        if no_comment.is_empty() {
            continue;
        }
        if let Some(opt_rest) = no_comment.strip_prefix('#') {
            let toks: Vec<&str> = opt_rest.split_whitespace().collect();
            let mut idx = 0;
            while idx < toks.len() {
                match toks[idx].to_ascii_uppercase().as_str() {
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
                        idx += 1;
                        if idx >= toks.len() {
                            return Err(Error::invalid("Touchstone option 'R' requires reference impedance value"));
                        }
                        r_ref =
                            toks[idx].parse::<f64>().ok().filter(|&v| v.is_finite() && v > 0.0).ok_or_else(|| {
                                Error::invalid(format!("invalid Touchstone reference impedance '{}'", toks[idx]))
                            })?;
                    }
                    other => {
                        return Err(Error::invalid(format!(
                            "unrecognized Touchstone option token '{other}' on line {}",
                            line_no + 1
                        )));
                    }
                }
                idx += 1;
            }
            continue;
        }
        if no_comment.starts_with('[') {
            continue;
        }
        let toks: Vec<&str> = no_comment.split_whitespace().collect();
        if toks.len() != 3 {
            return Err(Error::invalid(format!(
                "expected 'freq v1 v2' in 1-port Touchstone data on line {}",
                line_no + 1
            )));
        }
        let f_raw: f64 = toks[0].parse::<f64>().map_err(|_| {
            Error::invalid(format!("invalid Touchstone frequency '{}' on line {}", toks[0], line_no + 1))
        })?;
        let v1: f64 = toks[1]
            .parse::<f64>()
            .map_err(|_| Error::invalid(format!("invalid Touchstone value '{}' on line {}", toks[1], line_no + 1)))?;
        let v2: f64 = toks[2]
            .parse::<f64>()
            .map_err(|_| Error::invalid(format!("invalid Touchstone value '{}' on line {}", toks[2], line_no + 1)))?;
        let f_hz = f_raw * freq_scale;
        if !f_hz.is_finite() || f_hz <= 0.0 {
            return Err(Error::invalid(format!("Touchstone frequency must be positive on line {}", line_no + 1)));
        }
        let val = match fmt {
            TouchstoneFormat::Ri => C64::new(v1, v2),
            TouchstoneFormat::Ma => {
                let ang = v2.to_radians();
                C64::new(v1 * ang.cos(), v1 * ang.sin())
            }
            TouchstoneFormat::Db => {
                let mag = 10.0_f64.powf(v1 / 20.0);
                let ang = v2.to_radians();
                C64::new(mag * ang.cos(), mag * ang.sin())
            }
        };
        let z0 = z0_override_ohm.unwrap_or(r_ref);
        let y = match param_kind {
            'Y' => val,
            'Z' => {
                if val.norm_sqr() <= 1.0e-60 {
                    return Err(Error::invalid(format!("singular Z=0 in Touchstone on line {}", line_no + 1)));
                }
                C64::ONE / val
            }
            _ => {
                let denom = (C64::ONE + val).scale(z0);
                if denom.norm_sqr() <= 1.0e-60 {
                    return Err(Error::invalid(format!("singular S11=-1 in Touchstone on line {}", line_no + 1)));
                }
                (C64::ONE - val) / denom
            }
        };
        freqs_hz.push(f_hz);
        y_re.push(y.re);
        y_im.push(y.im);
    }

    if freqs_hz.len() < 2 {
        return Err(Error::invalid("Touchstone 1-port file requires at least 2 frequency points"));
    }
    for w in freqs_hz.windows(2) {
        if w[1] <= w[0] {
            return Err(Error::invalid("Touchstone frequency points must be strictly ascending"));
        }
    }
    Ok((freqs_hz, y_re, y_im, z0_override_ohm.unwrap_or(r_ref)))
}

fn driven_from_tabulated_y(
    port_name: &str,
    freqs_hz: &[f64],
    y_re: &[f64],
    y_im: &[f64],
    z0_ohm: f64,
    shunt_lj_h: Option<f64>,
    c_j_f: f64,
) -> Result<DrivenPortData, Error> {
    let n = freqs_hz.len();
    if n < 2 || y_re.len() != n || y_im.len() != n {
        return Err(Error::invalid("tabulated Y(w) requires freqs_hz, y_re, and y_im of equal length >= 2"));
    }
    if !z0_ohm.is_finite() || z0_ohm <= 0.0 {
        return Err(Error::invalid(format!("z0_ohm must be finite and positive, got {z0_ohm}")));
    }
    let mut y_matrix = Vec::with_capacity(n);
    let mut z_matrix = Vec::with_capacity(n);
    let mut s_matrix = Vec::with_capacity(n);
    let mut z0_vec = Vec::with_capacity(n);

    for k in 0..n {
        let f = freqs_hz[k];
        if !f.is_finite() || f <= 0.0 {
            return Err(Error::invalid(format!("freqs_hz[{k}] must be finite and positive, got {f}")));
        }
        if k > 0 && f <= freqs_hz[k - 1] {
            return Err(Error::invalid("freqs_hz must be strictly ascending"));
        }
        let (re, im) = (y_re[k], y_im[k]);
        if !re.is_finite() || !im.is_finite() {
            return Err(Error::invalid(format!("tabulated Y[{k}] must be finite")));
        }
        let mut y = C64::new(re, im);
        let omega = 2.0 * PI * f;
        if c_j_f > 0.0 {
            y += C64::new(0.0, omega * c_j_f);
        }
        if let Some(lj) = shunt_lj_h {
            y += C64::new(0.0, -1.0 / (omega * lj));
        }
        let z = if y.norm_sqr() > 1.0e-60 { C64::ONE / y } else { C64::new(1.0e30, 0.0) };
        let z0_y = C64::new(z0_ohm, 0.0) * y;
        let denom = C64::ONE + z0_y;
        let s = if denom.norm_sqr() > 1.0e-60 { (C64::ONE - z0_y) / denom } else { C64::new(-1.0, 0.0) };
        y_matrix.push(vec![vec![[y.re, y.im]]]);
        z_matrix.push(vec![vec![[z.re, z.im]]]);
        s_matrix.push(vec![vec![[s.re, s.im]]]);
        z0_vec.push(vec![[z0_ohm, 0.0]]);
    }

    Ok(DrivenPortData {
        ports: vec![port_name.to_string()],
        freqs_hz: freqs_hz.to_vec(),
        y_matrix,
        z_matrix,
        s_matrix,
        z0_ohm: z0_vec,
        hdm_solves: n,
        rom_dim: 0,
        anchor_freqs_hz: Vec::new(),
        max_residual: 0.0,
    })
}

/// Runs Nigg Black-Box Quantization (PRL 108, 240502 (2012)) directly on tabulated 1-port admittance `Y(w)`.
pub fn bbq_from_tabulated_admittance(
    freqs_hz: &[f64],
    y_re: &[f64],
    y_im: &[f64],
    e_j_hz: Option<f64>,
    l_j_h: Option<f64>,
    port_name: Option<&str>,
) -> Result<TabulatedBbqReport, Error> {
    let (ej_res, lj_res) = resolve_optional_jj(e_j_hz, l_j_h)?;
    let pname = port_name.unwrap_or("port1");
    let drv = driven_from_tabulated_y(pname, freqs_hz, y_re, y_im, 50.0, None, 0.0)?;
    let n = drv.freqs_hz.len();
    let y_mats: Vec<Dense<C64>> = drv.y_matrix.iter().map(|m| pairs_to_dense(m)).collect();
    let z_mats: Vec<Dense<C64>> = drv.z_matrix.iter().map(|m| pairs_to_dense(m)).collect();
    let z0_grid = vec![vec![50.0]; n];
    let mut modes = extract_bbq_modes(
        &drv.ports,
        &drv.freqs_hz,
        &y_mats,
        &z_mats,
        &z0_grid,
        &[0],
        &[],
        &BTreeMap::new(),
        &[],
        None,
    )?;
    let (nu_hz_opt, alpha_hz_opt, chi_opt) = populate_nigg_bbq(&mut modes, ej_res);
    let m = modes.len();
    let f_m_hz: Vec<f64> = modes.iter().map(|x| x.f_m_hz).collect();
    let c_sigma_f: Vec<f64> = modes.iter().map(|x| x.c_sigma_f).collect();
    let l_eff_h: Vec<f64> = modes.iter().map(|x| x.l_eff_h).collect();
    let kappa_hz: Vec<f64> = modes.iter().map(|x| x.kappa_hz).collect();
    let q_m: Vec<f64> = modes.iter().map(|x| x.q_m).collect();
    let t1_purcell_s: Vec<f64> = modes.iter().map(|x| x.t1_purcell_s).collect();
    let nu_hz = if nu_hz_opt.is_empty() { f_m_hz.clone() } else { nu_hz_opt };
    let alpha_hz = if alpha_hz_opt.is_empty() { vec![0.0; m] } else { alpha_hz_opt };
    let chi_matrix_hz = if chi_opt.is_empty() { vec![vec![0.0; m]; m] } else { chi_opt };
    Ok(TabulatedBbqReport {
        port: pname.to_string(),
        e_j_hz: ej_res,
        l_j_h: lj_res,
        modes,
        f_m_hz,
        c_sigma_f,
        l_eff_h,
        kappa_hz,
        q_m,
        t1_purcell_s,
        nu_hz,
        alpha_hz,
        chi_matrix_hz,
    })
}

/// Parses a Touchstone `.s1p` string and runs Nigg Black-Box Quantization (`bbq_from_tabulated_admittance`).
pub fn bbq_from_touchstone_s1p(
    touchstone_text: &str,
    z0_override_ohm: Option<f64>,
    e_j_hz: Option<f64>,
    l_j_h: Option<f64>,
    port_name: Option<&str>,
) -> Result<TabulatedBbqReport, Error> {
    let (freqs_hz, y_re, y_im, _) = parse_touchstone_s1p(touchstone_text, z0_override_ohm)?;
    bbq_from_tabulated_admittance(&freqs_hz, &y_re, &y_im, e_j_hz, l_j_h, port_name)
}

// ------------------------------------------------------------------ 3. Taubin Algebraic Circle Fit + Phase Fit (Probst et al. 2015)

/// Fits a circle `(x_c, y_c, radius)` to 2D points `(x_k, y_k)` via centered `3 x 3` Taubin (1991) algebraic fit.
fn taubin_circle_fit(pts: &[[f64; 2]]) -> Result<(f64, f64, f64), Error> {
    let n = pts.len();
    if n < 3 {
        return Err(Error::invalid("Taubin S21 circle fit requires at least 3 frequency points"));
    }
    let inv_n = 1.0 / (n as f64);
    let mx: f64 = pts.iter().map(|p| p[0]).sum::<f64>() * inv_n;
    let my: f64 = pts.iter().map(|p| p[1]).sum::<f64>() * inv_n;

    let mut var_sum = 0.0;
    for p in pts {
        let dx = p[0] - mx;
        let dy = p[1] - my;
        var_sum += dx * dx + dy * dy;
    }
    let scale = (var_sum * inv_n).sqrt();
    if !(scale > 1.0e-15 && scale.is_finite()) {
        return Err(Error::invalid(
            "S21 trace has zero variance (flat off-resonant trace); cannot fit resonance circle",
        ));
    }

    // Centered and unit-RMS-scaled coordinates (u_k, v_k): mean(u) = mean(v) = 0, mean(z) = 1 where z_k = u_k^2 + v_k^2
    let (mut m_zz, mut m_zu, mut m_zv, mut m_uu, mut m_uv, mut m_vv) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    let mut mean_z = 0.0;
    for p in pts {
        let u = (p[0] - mx) / scale;
        let v = (p[1] - my) / scale;
        let z = u * u + v * v;
        mean_z += z;
        m_zz += z * z;
        m_zu += z * u;
        m_zv += z * v;
        m_uu += u * u;
        m_uv += u * v;
        m_vv += v * v;
    }
    mean_z *= inv_n;
    m_zz = m_zz * inv_n - mean_z * mean_z;
    m_zu *= inv_n;
    m_zv *= inv_n;
    m_uu *= inv_n;
    m_uv *= inv_n;
    m_vv *= inv_n;

    // 3x3 Schur-complemented Taubin pencil: M_tilde a = eta * diag(4 * mean_z, 1, 1) a
    let m3 = [m_zz, m_zu, m_zv, m_zu, m_uu, m_uv, m_zv, m_uv, m_vv];
    let b3 = [4.0 * mean_z.max(1e-12), 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    let (evals, evecs) = dense_gen_eigh(&m3, &b3, 3).map_err(Error::from_kernel)?;

    // Pick eigenvector associated with smallest non-negative eigenvalue
    let k_best = (0..3).find(|&k| evals[k] >= -1.0e-12).unwrap_or(0);
    let a_vec = &evecs[k_best];
    let (a, b, c) = (a_vec[0], a_vec[1], a_vec[2]);
    if a.abs() <= 1.0e-12 * (b.hypot(c)).max(1.0) {
        return Err(Error::invalid("S21 points are nearly collinear; cannot fit resonance circle"));
    }
    let d = -a * mean_z;
    let uc = -b / (2.0 * a);
    let vc = -c / (2.0 * a);
    let r_sq = uc * uc + vc * vc - d / a;
    if !(r_sq > 0.0 && r_sq.is_finite()) {
        return Err(Error::invalid("Taubin circle fit yielded non-positive radius"));
    }
    let xc = mx + scale * uc;
    let yc = my + scale * vc;
    let radius = scale * r_sq.sqrt();
    Ok((xc, yc, radius))
}

#[inline]
fn wrap_angle(mut a: f64) -> f64 {
    while a <= -PI {
        a += 2.0 * PI;
    }
    while a > PI {
        a -= 2.0 * PI;
    }
    a
}

/// Solves a `3 x 3` real linear system `A x = b` via Gaussian elimination with partial pivoting.
fn solve_3x3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for k in 0..3 {
        let mut piv = k;
        let mut best = a[k][k].abs();
        for (i, row) in a.iter().enumerate().skip(k + 1) {
            if row[k].abs() > best {
                best = row[k].abs();
                piv = i;
            }
        }
        if best <= 1.0e-30 {
            return None;
        }
        if piv != k {
            a.swap(k, piv);
            b.swap(k, piv);
        }
        for i in (k + 1)..3 {
            let f = a[i][k] / a[k][k];
            for j in k..3 {
                a[i][j] -= f * a[k][j];
            }
            b[i] -= f * b[k];
        }
    }
    let mut x = [0.0; 3];
    for i in (0..3).rev() {
        let mut s = b[i];
        for j in (i + 1)..3 {
            s -= a[i][j] * x[j];
        }
        x[i] = s / a[i][i];
    }
    Some(x)
}

/// Minimal forward-mode dual number `(v, d)` for exact analytic propagation of fit covariance into `(Q_c, Q_i)`.
#[derive(Clone, Copy, Debug)]
struct Dual {
    v: f64,
    d: f64,
}

impl Dual {
    #[inline]
    fn c(v: f64) -> Self {
        Self { v, d: 0.0 }
    }
    #[inline]
    fn cos(self) -> Self {
        Self { v: self.v.cos(), d: -self.v.sin() * self.d }
    }
    #[inline]
    fn sin(self) -> Self {
        Self { v: self.v.sin(), d: self.v.cos() * self.d }
    }
    #[inline]
    fn hypot(self, y: Self) -> Self {
        let h = self.v.hypot(y.v);
        let d = if h > 0.0 { (self.v * self.d + y.v * y.d) / h } else { 0.0 };
        Self { v: h, d }
    }
    #[inline]
    fn atan2(self, x: Self) -> Self {
        let den = x.v * x.v + self.v * self.v;
        let d = if den > 0.0 { (x.v * self.d - self.v * x.d) / den } else { 0.0 };
        Self { v: self.v.atan2(x.v), d }
    }
}

impl std::ops::Add for Dual {
    type Output = Self;
    #[inline]
    fn add(self, r: Self) -> Self {
        Self { v: self.v + r.v, d: self.d + r.d }
    }
}
impl std::ops::Sub for Dual {
    type Output = Self;
    #[inline]
    fn sub(self, r: Self) -> Self {
        Self { v: self.v - r.v, d: self.d - r.d }
    }
}
impl std::ops::Mul for Dual {
    type Output = Self;
    #[inline]
    fn mul(self, r: Self) -> Self {
        Self { v: self.v * r.v, d: self.d * r.v + self.v * r.d }
    }
}
impl std::ops::Div for Dual {
    type Output = Self;
    #[inline]
    fn div(self, r: Self) -> Self {
        Self { v: self.v / r.v, d: (self.d * r.v - self.v * r.d) / (r.v * r.v) }
    }
}

/// Evaluates `(Q_c, Option<Q_i>, phi_0)` in dual numbers with respect to `(xc, yc, radius, q_l, theta_0)`.
fn eval_branch_qc_qi_dual(
    branch: ResonatorBranch,
    xc: Dual,
    yc: Dual,
    radius: Dual,
    q_l: Dual,
    theta_0: Dual,
) -> (Dual, Option<Dual>, Dual) {
    let e_re = theta_0.cos();
    let e_im = theta_0.sin();
    let z_res_re = xc + radius * e_re;
    let z_res_im = yc + radius * e_im;
    let z_off_re = xc - radius * e_re;
    let z_off_im = yc - radius * e_im;

    match branch {
        ResonatorBranch::Hanger | ResonatorBranch::Reflection => {
            let a_mag_raw = z_off_re.hypot(z_off_im);
            let a_mag = if a_mag_raw.v >= 1.0e-15 { a_mag_raw } else { Dual::c(1.0e-15) };
            let off_n2 = z_off_re * z_off_re + z_off_im * z_off_im;
            let zc_norm_re = (xc * z_off_re + yc * z_off_im) / off_n2;
            let zc_norm_im = (yc * z_off_re - xc * z_off_im) / off_n2;
            let diff_re = Dual::c(1.0) - zc_norm_re;
            let diff_im = Dual::c(0.0) - zc_norm_im;
            let phi_0 = diff_im.atan2(diff_re);
            let mult = if branch == ResonatorBranch::Hanger { 2.0 } else { 1.0 };
            let denom_r = Dual::c(mult) * radius;
            let denom_safe = if denom_r.v.abs() >= 1.0e-30 { denom_r } else { Dual::c(1.0e-30) };
            let qc_abs = (q_l * a_mag) / denom_safe;
            let cos_phi = phi_0.cos();
            let qc_real = if cos_phi.v.abs() > 1.0e-6 { qc_abs / cos_phi } else { qc_abs };
            let inv_qi = (Dual::c(1.0) / q_l) - (cos_phi / qc_abs);
            let qi = if inv_qi.v > 1.0e-15 / q_l.v { Some(Dual::c(1.0) / inv_qi) } else { None };
            (qc_real, qi, phi_0)
        }
        ResonatorBranch::Transmission => {
            let phi_0 = z_res_im.atan2(z_res_re);
            let s21_peak_raw = Dual::c(2.0) * radius;
            let s21_peak = if s21_peak_raw.v >= 1.0e-30 { s21_peak_raw } else { Dual::c(1.0e-30) };
            let qc = q_l / s21_peak;
            let inv_qi = (Dual::c(1.0) / q_l) - (Dual::c(1.0) / qc);
            let qi = if inv_qi.v > 1.0e-15 / q_l.v { Some(Dual::c(1.0) / inv_qi) } else { None };
            (qc, qi, phi_0)
        }
    }
}

/// Inverts a symmetric `3 x 3` Gauss-Newton normal matrix `H = J^T J` safely via eigendecomposition,
/// returning `None` if rank-deficient or non-finite.
fn invert_3x3_cov(h: &[[f64; 3]; 3], sigma_sq: f64) -> Option<[[f64; 3]; 3]> {
    if !sigma_sq.is_finite() || sigma_sq < 0.0 {
        return None;
    }
    let flat = [h[0][0], h[0][1], h[0][2], h[0][1], h[1][1], h[1][2], h[0][2], h[1][2], h[2][2]];
    let (eigs, vecs) = dense_eigh(&flat, 3).ok()?;
    let max_eig = eigs.iter().copied().fold(0.0_f64, f64::max);
    if !(max_eig > 0.0 && max_eig.is_finite()) {
        return None;
    }
    if eigs.iter().any(|&e| !e.is_finite() || e <= 1.0e-12 * max_eig) {
        return None;
    }
    let mut cov = [[0.0; 3]; 3];
    for k in 0..3 {
        let w = sigma_sq / eigs[k];
        for i in 0..3 {
            for j in 0..3 {
                cov[i][j] += w * vecs[k][i] * vecs[k][j];
            }
        }
    }
    cov.iter().flatten().all(|x| x.is_finite()).then_some(cov)
}

/// Fits `S_{out,in}(f)` via Probst et al. (2015) Taubin circle fit + Gauss-Newton arctan phase fit.
fn fit_s21_circle(
    ports: [String; 2],
    branch: ResonatorBranch,
    freqs_hz: &[f64],
    trace: &[[f64; 2]],
) -> Result<S21CircleFit, Error> {
    if freqs_hz.len() != trace.len() || freqs_hz.len() < 4 {
        return Err(Error::invalid("S21 circle fit requires at least 4 frequency points"));
    }
    let n = freqs_hz.len();
    let (xc, yc, radius) = taubin_circle_fit(trace)?;

    // Circle-fit radial residual RMSE and linearized 3x3 Gauss-Newton Jacobian for (xc, yc, radius)
    let mut circle_rss = 0.0_f64;
    let mut jc_t_jc = [[0.0_f64; 3]; 3];
    let mut circle_jac_ok = n > 3;
    for p in trace {
        let dx = p[0] - xc;
        let dy = p[1] - yc;
        let rho = dx.hypot(dy);
        let d = rho - radius;
        circle_rss += d * d;
        if circle_jac_ok {
            if rho > 1.0e-15 * radius.max(1.0) {
                let g = [-dx / rho, -dy / rho, -1.0];
                for ia in 0..3 {
                    for ib in 0..3 {
                        jc_t_jc[ia][ib] += g[ia] * g[ib];
                    }
                }
            } else {
                circle_jac_ok = false;
            }
        }
    }
    let circle_fit_rmse = (circle_rss / (n as f64)).sqrt();
    let cov_circle = if circle_jac_ok { invert_3x3_cov(&jc_t_jc, circle_rss / ((n - 3) as f64)) } else { None };

    // Unwrap phase around circle center (xc, yc)
    let mut thetas = Vec::with_capacity(n);
    let mut prev_raw = 0.0;
    let mut acc = 0.0;
    for (k, p) in trace.iter().enumerate() {
        let raw = (p[1] - yc).atan2(p[0] - xc);
        if k == 0 {
            acc = raw;
        } else {
            acc += wrap_angle(raw - prev_raw);
        }
        prev_raw = raw;
        thetas.push(acc);
    }

    // Determine winding direction s_dir in {+1, -1} of theta(f) = theta_0 + 2 * s_dir * atan(2 * Q_l * (f - f_r) / f_r)
    let total_delta = thetas[n - 1] - thetas[0];
    let s_dir = if total_delta >= 0.0 { 1.0 } else { -1.0 };

    // Initial seed from maximum phase slope |d(theta)/df|
    let mut best_idx = n / 2;
    let mut max_slope = 0.0_f64;
    for k in 0..(n - 1) {
        let df = (freqs_hz[k + 1] - freqs_hz[k]).max(1.0e-12);
        let sl = ((thetas[k + 1] - thetas[k]) / df).abs();
        if sl > max_slope {
            max_slope = sl;
            best_idx = k;
        }
    }
    let f_min = freqs_hz[0];
    let f_max = freqs_hz[n - 1];
    let span = (f_max - f_min).max(1.0);
    let mut f_r =
        if best_idx + 1 < n { 0.5 * (freqs_hz[best_idx] + freqs_hz[best_idx + 1]) } else { freqs_hz[best_idx] };
    let mut q_l = (0.25 * f_r * max_slope).clamp(1.0, 1.0e10);
    let mut theta_0 = if best_idx + 1 < n { 0.5 * (thetas[best_idx] + thetas[best_idx + 1]) } else { thetas[best_idx] };

    let cost_of = |fr: f64, ql: f64, th0: f64| -> f64 {
        let mut s = 0.0;
        for k in 0..n {
            let u = 2.0 * ql * (freqs_hz[k] - fr) / fr;
            let pred = th0 + 2.0 * s_dir * u.atan();
            let r = wrap_angle(thetas[k] - pred);
            s += r * r;
        }
        s
    };

    // Levenberg-Marquardt refinement on (f_r_scaled = f_r / f_scale, log_ql = ln(q_l), theta_0)
    let f_scale = f_r.max(1.0);
    let mut lam = 1.0e-4_f64;
    let mut cur_cost = cost_of(f_r, q_l, theta_0);

    for _iter in 0..40 {
        let mut jtj = [[0.0; 3]; 3];
        let mut jtr = [0.0; 3];
        for k in 0..n {
            let fk = freqs_hz[k];
            let u = 2.0 * q_l * (fk - f_r) / f_r;
            let pred = theta_0 + 2.0 * s_dir * u.atan();
            let res = wrap_angle(thetas[k] - pred);
            let inv_1_u2 = 1.0 / (1.0 + u * u);

            // Derivatives of pred w.r.t. (f_r / f_scale, ln(Q_l), theta_0)
            let du_dfr_scaled = -2.0 * q_l * fk / (f_r * f_r) * f_scale;
            let du_dlql = u; // q_l * du/dq_l == u
            let g = [2.0 * s_dir * inv_1_u2 * du_dfr_scaled, 2.0 * s_dir * inv_1_u2 * du_dlql, 1.0];
            for ia in 0..3 {
                jtr[ia] += g[ia] * res;
                for ib in 0..3 {
                    jtj[ia][ib] += g[ia] * g[ib];
                }
            }
        }
        let mut a_lm = jtj;
        for d in 0..3 {
            a_lm[d][d] += lam * (jtj[d][d].max(1.0e-8));
        }
        let Some(step) = solve_3x3(a_lm, jtr) else {
            lam *= 10.0;
            continue;
        };
        let cand_fr = (f_r + step[0] * f_scale).clamp(0.5 * f_min, 1.5 * f_max);
        let cand_ql = (q_l * step[1].clamp(-2.0, 2.0).exp()).clamp(0.5, 1.0e12);
        let cand_th0 = theta_0 + step[2];
        let cand_cost = cost_of(cand_fr, cand_ql, cand_th0);

        if cand_cost <= cur_cost {
            let rel_step = (step[0] * f_scale / span).abs().max(step[1].abs()).max(step[2].abs());
            f_r = cand_fr;
            q_l = cand_ql;
            theta_0 = cand_th0;
            cur_cost = cand_cost;
            lam = (lam * 0.3).max(1.0e-12);
            if rel_step < 1.0e-12 {
                break;
            }
        } else {
            lam = (lam * 5.0).min(1.0e8);
            if f_r <= 0.0 {
                break;
            }
        }
    }

    // Evaluate undamped phase-fit Jacobian J^T J at the converged solution for linearized 1-sigma covariance
    let mut phase_rss = 0.0_f64;
    let mut jtj_final = [[0.0_f64; 3]; 3];
    for k in 0..n {
        let fk = freqs_hz[k];
        let u = 2.0 * q_l * (fk - f_r) / f_r;
        let pred = theta_0 + 2.0 * s_dir * u.atan();
        let res = wrap_angle(thetas[k] - pred);
        phase_rss += res * res;
        let inv_1_u2 = 1.0 / (1.0 + u * u);
        let du_dfr_scaled = -2.0 * q_l * fk / (f_r * f_r) * f_scale;
        let du_dlql = u;
        let g = [2.0 * s_dir * inv_1_u2 * du_dfr_scaled, 2.0 * s_dir * inv_1_u2 * du_dlql, 1.0];
        for ia in 0..3 {
            for ib in 0..3 {
                jtj_final[ia][ib] += g[ia] * g[ib];
            }
        }
    }
    let phase_fit_rmse_rad = (phase_rss / (n as f64)).sqrt();
    let cov_phase = if n > 3 { invert_3x3_cov(&jtj_final, phase_rss / ((n - 3) as f64)) } else { None };
    let f_r_sigma_hz = cov_phase.map(|c| f_scale * c[0][0].max(0.0).sqrt()).filter(|x| x.is_finite());
    let q_l_sigma = cov_phase.map(|c| q_l * c[1][1].max(0.0).sqrt()).filter(|x| x.is_finite());

    let (qc_d, qi_d_opt, phi0_d) =
        eval_branch_qc_qi_dual(branch, Dual::c(xc), Dual::c(yc), Dual::c(radius), Dual::c(q_l), Dual::c(theta_0));
    let q_c = qc_d.v;
    let q_i = qi_d_opt.map_or(f64::INFINITY, |q| q.v);
    let phi_0_rad = phi0_d.v;

    // Linearized 1-sigma propagation for Q_c and Q_i across (xc, yc, radius, q_l, theta_0)
    let (q_c_sigma, q_i_sigma) = if let (Some(cc), Some(cp)) = (cov_circle, cov_phase) {
        let mut grad_qc = [0.0_f64; 5];
        let mut grad_qi = [0.0_f64; 5];
        let mut qi_finite = qi_d_opt.is_some();
        for idx in 0..5 {
            let seed = |k: usize| if k == idx { 1.0 } else { 0.0 };
            let (qc_k, qi_k_opt, _) = eval_branch_qc_qi_dual(
                branch,
                Dual { v: xc, d: seed(0) },
                Dual { v: yc, d: seed(1) },
                Dual { v: radius, d: seed(2) },
                Dual { v: q_l, d: seed(3) },
                Dual { v: theta_0, d: seed(4) },
            );
            grad_qc[idx] = qc_k.d;
            if let Some(qi_k) = qi_k_opt {
                grad_qi[idx] = qi_k.d;
            } else {
                qi_finite = false;
            }
        }
        // Convert phase covariance of (ln Q_l, theta_0) to (Q_l, theta_0)
        let cov_ql_th0 = [[q_l * q_l * cp[1][1], q_l * cp[1][2]], [q_l * cp[2][1], cp[2][2]]];
        let prop_var = |grad: &[f64; 5]| -> Option<f64> {
            let mut v = 0.0_f64;
            for i in 0..3 {
                for j in 0..3 {
                    v += grad[i] * cc[i][j] * grad[j];
                }
            }
            for i in 0..2 {
                for j in 0..2 {
                    v += grad[3 + i] * cov_ql_th0[i][j] * grad[3 + j];
                }
            }
            (v >= 0.0 && v.is_finite()).then(|| v.sqrt())
        };
        let qc_s = prop_var(&grad_qc);
        let qi_s = if qi_finite { prop_var(&grad_qi) } else { None };
        (qc_s, qi_s)
    } else {
        (None, None)
    };

    let kappa_hz = f_r / q_l;
    Ok(S21CircleFit {
        ports,
        resonator_branch: branch.as_str().into(),
        f_r_hz: f_r,
        q_l,
        q_c,
        q_i,
        kappa_hz,
        phi_0_rad,
        circle_center: [xc, yc],
        circle_radius: radius,
        circle_fit_rmse,
        phase_fit_rmse_rad,
        f_r_sigma_hz,
        q_l_sigma,
        q_c_sigma,
        q_i_sigma,
    })
}

/// Computes the 2-port (or 1-port) scattering matrix across `sel_ports` when all remaining ports `q` are
/// either left open-circuited (`lumped_jj` with `z0_ohm == None` and not in `terminations_ohm`) or terminated
/// in `terminations_ohm[q]` / `z0_ohm[q]`.
fn extract_terminated_sub_s(
    ports: &[String],
    rom_ports: Option<&[RomPort]>,
    z_full: &Dense<C64>,
    z0_row: &[f64],
    terminations_ohm: &BTreeMap<String, f64>,
    sel: [usize; 2],
) -> Result<C64, Error> {
    let p_tot = ports.len();
    let mut sub_ports = vec![sel[0]];
    if sel[1] != sel[0] {
        sub_ports.push(sel[1]);
    }

    // Collect external non-selected ports that have a finite termination ("open"/inf is dropped cleanly in Z-space)
    let mut load_idx = Vec::new();
    let mut load_z = Vec::new();
    for q in 0..p_tot {
        if sub_ports.contains(&q) {
            continue;
        }
        if let Some(&r_override) = terminations_ohm.get(&ports[q]) {
            if r_override.is_finite() {
                load_idx.push(q);
                load_z.push(r_override);
            }
        } else if let Some(rp_list) = rom_ports {
            // In CircuitRom, nonlinear lumped_jj ports without z0_ohm are internal (open-circuited externally)
            if let Some(z0) = rp_list[q].z0_ohm.filter(|&z| z.is_finite() && z > 0.0) {
                load_idx.push(q);
                load_z.push(z0);
            }
        } else if let Some(&z0) = z0_row.get(q).filter(|&&z| z.is_finite() && z > 0.0) {
            load_idx.push(q);
            load_z.push(z0);
        }
    }

    let ns = sub_ports.len();
    let nl = load_idx.len();
    let z_ss = if nl == 0 {
        Dense::from_fn(ns, ns, |i, j| z_full[(sub_ports[i], sub_ports[j])])
    } else {
        let z_sa = Dense::from_fn(ns, ns, |i, j| z_full[(sub_ports[i], sub_ports[j])]);
        let z_sl = Dense::from_fn(ns, nl, |i, j| z_full[(sub_ports[i], load_idx[j])]);
        let z_ls = Dense::from_fn(nl, ns, |i, j| z_full[(load_idx[i], sub_ports[j])]);
        let mut z_ll = Dense::from_fn(nl, nl, |i, j| z_full[(load_idx[i], load_idx[j])]);
        for (t, &zl) in load_z.iter().enumerate() {
            z_ll[(t, t)] += C64::new(zl, 0.0);
        }
        let z_ll_inv = invert_complex_matrix(&z_ll)?;
        let corr = z_sl.matmul(&z_ll_inv.matmul(&z_ls));
        Dense::from_fn(ns, ns, |i, j| z_sa[(i, j)] - corr[(i, j)])
    };

    let z0_sub: Vec<f64> = sub_ports
        .iter()
        .map(|&pi| {
            terminations_ohm
                .get(&ports[pi])
                .copied()
                .filter(|&z| z.is_finite() && z > 0.0)
                .or_else(|| z0_row.get(pi).copied().filter(|&z| z.is_finite() && z > 0.0))
                .unwrap_or(50.0)
        })
        .collect();
    let s_sub = z_to_s_matrix(&z_ss, &z0_sub)?;
    Ok(if sel[0] == sel[1] {
        s_sub[(0, 0)]
    } else {
        // S_{out, in}: sel[0] is input port (col 0), sel[1] is output port (row 1)
        s_sub[(1, 0)]
    })
}

// ------------------------------------------------------------------ 4. De-embedding, DC Extrapolation, Mixed-Mode, and Touchstone (.sNp)

fn invert_complex_matrix_reg(a: &Dense<C64>) -> Result<Dense<C64>, Error> {
    if let Ok(inv) = invert_complex_matrix(a) {
        return Ok(inv);
    }
    let p = a.rows();
    if p == 0 {
        return Ok(Dense::zeros(0, 0));
    }
    let scale = a.frobenius().max(1.0);
    for eps in [1.0e-12, 1.0e-9, 1.0e-6] {
        let mut reg = a.clone();
        for d in 0..p {
            reg[(d, d)] += C64::new(eps * scale, 0.0);
        }
        if let Ok(inv) = invert_complex_matrix(&reg) {
            return Ok(inv);
        }
    }
    Err(Error::invalid("complex matrix inversion failed even with regularization"))
}

/// Converts scattering matrix `S` and positive real port impedances `z0_ports` into `(Z, Y)`
/// using regularized inversions so open (`S=+I`) and short (`S=-I`) limits remain finite.
fn s_to_z_and_y(s_mat: &Dense<C64>, z0_ports: &[f64]) -> Result<(Dense<C64>, Dense<C64>), Error> {
    let p = s_mat.rows();
    if p == 0 {
        return Ok((Dense::zeros(0, 0), Dense::zeros(0, 0)));
    }
    if z0_ports.len() != p {
        return Err(Error::invalid(format!(
            "z0_ports length ({}) does not match S-matrix dimension ({p})",
            z0_ports.len()
        )));
    }
    let sqrt_z0: Vec<f64> = z0_ports.iter().map(|&z| z.max(1.0e-30).sqrt()).collect();
    let mut i_minus_s = Dense::<C64>::zeros(p, p);
    let mut i_plus_s = Dense::<C64>::zeros(p, p);
    for i in 0..p {
        for j in 0..p {
            let eye = if i == j { C64::ONE } else { C64::ZERO };
            i_minus_s[(i, j)] = eye - s_mat[(i, j)];
            i_plus_s[(i, j)] = eye + s_mat[(i, j)];
        }
    }
    let zn = i_plus_s.matmul(&invert_complex_matrix_reg(&i_minus_s)?);
    let yn = i_minus_s.matmul(&invert_complex_matrix_reg(&i_plus_s)?);
    let z_mat = Dense::from_fn(p, p, |i, j| zn[(i, j)].scale(sqrt_z0[i] * sqrt_z0[j]));
    let y_mat = Dense::from_fn(p, p, |i, j| yn[(i, j)].scale(1.0 / (sqrt_z0[i] * sqrt_z0[j])));
    Ok((z_mat, y_mat))
}

fn resolve_port_ref(val: &Value, ports: &[String], ctx: &str) -> Result<usize, Error> {
    if let Some(name) = val.as_str() {
        return ports
            .iter()
            .position(|p| p == name)
            .ok_or_else(|| Error::invalid(format!("{ctx} port '{name}' does not match any port in {ports:?}")));
    }
    if let Some(idx_1based) = val.as_i64() {
        if idx_1based >= 1 && (idx_1based as usize) <= ports.len() {
            return Ok((idx_1based - 1) as usize);
        }
        return Err(Error::invalid(format!("{ctx} 1-based port index {idx_1based} out of range 1..={}", ports.len())));
    }
    Err(Error::invalid(format!("{ctx} must be a port name string or 1-based port integer")))
}

fn decode_touchstone_pair(v1: f64, v2: f64, fmt: TouchstoneFormat) -> C64 {
    match fmt {
        TouchstoneFormat::Ri => C64::new(v1, v2),
        TouchstoneFormat::Ma => {
            let (s, c) = v2.to_radians().sin_cos();
            C64::new(v1 * c, v1 * s)
        }
        TouchstoneFormat::Db => {
            let mag = 10.0_f64.powf(v1 / 20.0);
            let (s, c) = v2.to_radians().sin_cos();
            C64::new(mag * c, mag * s)
        }
    }
}

type ParsedTouchstoneNport = (usize, Vec<f64>, Vec<Dense<C64>>, Vec<f64>);

/// Parses a Touchstone v1.1 or v2.0 N-port string (`.sNp` / `.yNp` / `.zNp`) into
/// `(n_ports, freqs_hz, s_mats, ref_impedances_ohm)`.
fn parse_touchstone_nport(text: &str, expected_n_ports: Option<usize>) -> Result<ParsedTouchstoneNport, Error> {
    let mut freq_scale = 1.0e9_f64;
    let mut param_kind = 'S';
    let mut fmt = TouchstoneFormat::Ma;
    let mut hdr_n_ports: Option<usize> = None;
    let mut two_port_21_12 = true;
    let mut option_r_refs: Vec<f64> = Vec::new();
    let mut v2_ref_impedances: Vec<f64> = Vec::new();
    let mut in_reference = false;
    let mut first_data_line_tokens: Option<usize> = None;
    let mut second_data_line_tokens: Option<usize> = None;
    let mut data_floats: Vec<f64> = Vec::new();

    for (line_no, raw_line) in text.lines().enumerate() {
        let no_comment = raw_line.split('!').next().unwrap_or("").trim();
        if no_comment.is_empty() {
            continue;
        }
        if let Some(opt_rest) = no_comment.strip_prefix('#') {
            in_reference = false;
            let toks: Vec<&str> = opt_rest.split_whitespace().collect();
            let mut idx = 0;
            while idx < toks.len() {
                match toks[idx].to_ascii_uppercase().as_str() {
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
                        idx += 1;
                        if idx >= toks.len() {
                            return Err(Error::invalid("Touchstone option 'R' requires reference impedance value"));
                        }
                        option_r_refs.clear();
                        while idx < toks.len() {
                            if let Ok(val) = toks[idx].parse::<f64>() {
                                if !val.is_finite() || val <= 0.0 {
                                    return Err(Error::invalid(format!(
                                        "invalid Touchstone reference impedance '{}' on line {}",
                                        toks[idx],
                                        line_no + 1
                                    )));
                                }
                                option_r_refs.push(val);
                                idx += 1;
                            } else {
                                idx -= 1;
                                break;
                            }
                        }
                        if option_r_refs.is_empty() {
                            return Err(Error::invalid("Touchstone option 'R' requires numeric impedance"));
                        }
                    }
                    other => {
                        return Err(Error::invalid(format!(
                            "unrecognized Touchstone option token '{other}' on line {}",
                            line_no + 1
                        )));
                    }
                }
                idx += 1;
            }
            continue;
        }
        if let Some(after_open) = no_comment.strip_prefix('[') {
            in_reference = false;
            let Some(close_pos) = after_open.find(']') else {
                return Err(Error::invalid(format!("malformed Touchstone v2 keyword on line {}", line_no + 1)));
            };
            let kw = after_open[..close_pos].trim().to_ascii_lowercase();
            let rest = after_open[close_pos + 1..].trim();
            match kw.as_str() {
                "version" | "number of frequencies" | "network data" | "matrix format" | "noise frequency" => {}
                "end" => break,
                "number of ports" => {
                    let p: usize = rest.parse().map_err(|_| {
                        Error::invalid(format!("invalid [Number of Ports] '{}' on line {}", rest, line_no + 1))
                    })?;
                    if p == 0 {
                        return Err(Error::invalid("[Number of Ports] must be >= 1"));
                    }
                    hdr_n_ports = Some(p);
                }
                "two-port data order" => match rest.to_ascii_lowercase().as_str() {
                    "21_12" => two_port_21_12 = true,
                    "12_21" => two_port_21_12 = false,
                    _ => {
                        return Err(Error::invalid(format!(
                            "unsupported [Two-Port Data Order] '{rest}' on line {}",
                            line_no + 1
                        )));
                    }
                },
                "reference" => {
                    in_reference = true;
                    for tok in rest.split_whitespace() {
                        let r = tok.parse::<f64>().ok().filter(|&v| v.is_finite() && v > 0.0).ok_or_else(|| {
                            Error::invalid(format!("invalid [Reference] value '{tok}' on line {}", line_no + 1))
                        })?;
                        v2_ref_impedances.push(r);
                    }
                }
                _ => {}
            }
            continue;
        }

        let toks: Vec<&str> = no_comment.split_whitespace().collect();
        if in_reference {
            for tok in toks {
                let r = tok.parse::<f64>().ok().filter(|&v| v.is_finite() && v > 0.0).ok_or_else(|| {
                    Error::invalid(format!("invalid [Reference] value '{tok}' on line {}", line_no + 1))
                })?;
                v2_ref_impedances.push(r);
            }
            continue;
        }
        if first_data_line_tokens.is_none() {
            first_data_line_tokens = Some(toks.len());
        } else if second_data_line_tokens.is_none() {
            second_data_line_tokens = Some(toks.len());
        }
        for tok in toks {
            let v = tok.parse::<f64>().ok().filter(|x| x.is_finite()).ok_or_else(|| {
                Error::invalid(format!("invalid Touchstone numeric token '{tok}' on line {}", line_no + 1))
            })?;
            data_floats.push(v);
        }
    }

    if let (Some(exp_p), Some(hp)) = (expected_n_ports, hdr_n_ports) {
        if exp_p != hp {
            return Err(Error::invalid(format!("Touchstone file declares {hp} ports, expected {exp_p}")));
        }
    }
    let n_ports = expected_n_ports
        .or(hdr_n_ports)
        .or_else(|| match first_data_line_tokens {
            Some(3) => Some(1),
            Some(5) | Some(7) => Some(2),
            Some(9) => {
                if second_data_line_tokens == Some(8) {
                    Some(4)
                } else {
                    Some(2)
                }
            }
            _ => None,
        })
        .ok_or_else(|| Error::invalid("cannot determine Touchstone port count from file"))?;

    let stride = 1 + 2 * n_ports * n_ports;
    if data_floats.is_empty() || !data_floats.len().is_multiple_of(stride) {
        return Err(Error::invalid(format!(
            "Touchstone {n_ports}-port data length ({}) is empty or not divisible by record stride ({stride})",
            data_floats.len()
        )));
    }

    let r_ports: Vec<f64> = if !v2_ref_impedances.is_empty() {
        if v2_ref_impedances.len() != n_ports {
            return Err(Error::invalid(format!(
                "Touchstone [Reference] count ({}) does not match {n_ports} ports",
                v2_ref_impedances.len()
            )));
        }
        v2_ref_impedances
    } else if option_r_refs.len() == n_ports {
        option_r_refs
    } else if option_r_refs.len() == 1 {
        vec![option_r_refs[0]; n_ports]
    } else {
        vec![50.0; n_ports]
    };

    let n_f = data_floats.len() / stride;
    let mut freqs_hz = Vec::with_capacity(n_f);
    let mut s_mats = Vec::with_capacity(n_f);
    for chunk in data_floats.chunks_exact(stride) {
        let f_hz = chunk[0] * freq_scale;
        if !f_hz.is_finite() || f_hz < 0.0 {
            return Err(Error::invalid(format!("Touchstone frequency must be finite non-negative, got {f_hz}")));
        }
        if let Some(&prev) = freqs_hz.last() {
            if f_hz <= prev {
                return Err(Error::invalid("Touchstone frequency points must be strictly ascending"));
            }
        }
        freqs_hz.push(f_hz);
        let mut mat = Dense::<C64>::zeros(n_ports, n_ports);
        match n_ports {
            1 => {
                mat[(0, 0)] = decode_touchstone_pair(chunk[1], chunk[2], fmt);
            }
            2 => {
                let s00 = decode_touchstone_pair(chunk[1], chunk[2], fmt);
                let c_a = decode_touchstone_pair(chunk[3], chunk[4], fmt);
                let c_b = decode_touchstone_pair(chunk[5], chunk[6], fmt);
                let s11 = decode_touchstone_pair(chunk[7], chunk[8], fmt);
                mat[(0, 0)] = s00;
                if two_port_21_12 {
                    mat[(1, 0)] = c_a;
                    mat[(0, 1)] = c_b;
                } else {
                    mat[(0, 1)] = c_a;
                    mat[(1, 0)] = c_b;
                }
                mat[(1, 1)] = s11;
            }
            _ => {
                let mut offset = 1;
                for i in 0..n_ports {
                    for j in 0..n_ports {
                        mat[(i, j)] = decode_touchstone_pair(chunk[offset], chunk[offset + 1], fmt);
                        offset += 2;
                    }
                }
            }
        }
        let s_mat = match param_kind {
            'Z' => z_to_s_matrix(&mat, &r_ports)?,
            'Y' => {
                let zm = invert_complex_matrix_reg(&mat)?;
                z_to_s_matrix(&zm, &r_ports)?
            }
            _ => mat,
        };
        s_mats.push(s_mat);
    }

    Ok((n_ports, freqs_hz, s_mats, r_ports))
}

fn parse_thru_or_reflect_source(
    src: &ThruOrReflectSource,
    expected_ports: usize,
) -> Result<(Vec<f64>, Vec<Dense<C64>>), Error> {
    match src {
        ThruOrReflectSource::Touchstone(text) => {
            let (p, freqs, s_mats, _) = parse_touchstone_nport(text, Some(expected_ports))?;
            if p != expected_ports {
                return Err(Error::invalid(format!(
                    "Touchstone de-embedding source has {p} ports, expected {expected_ports}"
                )));
            }
            Ok((freqs, s_mats))
        }
        ThruOrReflectSource::DrivenJson(val) => {
            if let Ok(drv) = serde_json::from_value::<DrivenPortData>(val.clone()) {
                drv.validate_finite()?;
                if drv.ports.len() != expected_ports {
                    return Err(Error::invalid(format!(
                        "driven de-embedding source has {} ports, expected {expected_ports}",
                        drv.ports.len()
                    )));
                }
                if drv.freqs_hz.is_empty() || drv.s_matrix.len() != drv.freqs_hz.len() {
                    return Err(Error::invalid("driven de-embedding source has empty or mismatched freqs_hz/s_matrix"));
                }
                let s_mats: Vec<Dense<C64>> = drv.s_matrix.iter().map(|m| pairs_to_dense(m)).collect();
                return Ok((drv.freqs_hz, s_mats));
            }
            let obj = val.as_object().ok_or_else(|| {
                Error::invalid(
                    "deembed thru_driven / reflect_driven must be a DrivenPortData or {freqs_hz, s_matrix} object",
                )
            })?;
            let f_val = obj
                .get("freqs_hz")
                .or_else(|| obj.get("freqs_Hz"))
                .ok_or_else(|| Error::invalid("driven de-embedding source requires 'freqs_hz'"))?;
            let s_val =
                obj.get("s_matrix").ok_or_else(|| Error::invalid("driven de-embedding source requires 's_matrix'"))?;
            let freqs: Vec<f64> = serde_json::from_value(f_val.clone())
                .map_err(|e| Error::invalid(format!("invalid freqs_hz in de-embedding source: {e}")))?;
            let s_raw: Vec<Vec<Vec<[f64; 2]>>> = serde_json::from_value(s_val.clone())
                .map_err(|e| Error::invalid(format!("invalid s_matrix in de-embedding source: {e}")))?;
            if freqs.is_empty() || s_raw.len() != freqs.len() {
                return Err(Error::invalid(
                    "de-embedding source freqs_hz and s_matrix must be non-empty of equal length",
                ));
            }
            for w in freqs.windows(2) {
                if !w[0].is_finite() || !w[1].is_finite() || w[1] <= w[0] {
                    return Err(Error::invalid("de-embedding source freqs_hz must be finite and strictly ascending"));
                }
            }
            let mut s_mats = Vec::with_capacity(s_raw.len());
            for (k, mat) in s_raw.iter().enumerate() {
                if mat.len() != expected_ports || mat.iter().any(|row| row.len() != expected_ports) {
                    return Err(Error::invalid(format!(
                        "de-embedding source s_matrix[{k}] must be {expected_ports}x{expected_ports}"
                    )));
                }
                s_mats.push(pairs_to_dense(mat));
            }
            Ok((freqs, s_mats))
        }
    }
}

fn eval_s_at_freqs(src_freqs: &[f64], src_s: &[Dense<C64>], target_freqs: &[f64]) -> Result<Vec<Dense<C64>>, Error> {
    if src_freqs.is_empty() || src_freqs.len() != src_s.len() {
        return Err(Error::invalid("de-embedding source requires non-empty matching freqs and S-matrices"));
    }
    let p = src_s[0].rows();
    if src_freqs.len() == target_freqs.len()
        && src_freqs.iter().zip(target_freqs).all(|(&a, &b)| (a - b).abs() <= 1.0e-6 * b.abs().max(1.0))
    {
        return Ok(src_s.to_vec());
    }
    if src_freqs.len() == 1 {
        return Ok(vec![src_s[0].clone(); target_freqs.len()]);
    }

    let mut out = Vec::with_capacity(target_freqs.len());
    for &ft in target_freqs {
        let lo = if ft <= src_freqs[0] {
            0
        } else if ft >= src_freqs[src_freqs.len() - 1] {
            src_freqs.len() - 2
        } else {
            let pos = src_freqs.partition_point(|&f| f < ft);
            pos.saturating_sub(1).min(src_freqs.len() - 2)
        };
        let hi = lo + 1;
        let f_lo = src_freqs[lo];
        let f_hi = src_freqs[hi];
        let u = (ft - f_lo) / (f_hi - f_lo);
        let a = &src_s[lo];
        let b = &src_s[hi];
        let mut interp = Dense::<C64>::zeros(p, p);
        for i in 0..p {
            for j in 0..p {
                let za = a[(i, j)];
                let zb = b[(i, j)];
                let ma = za.norm();
                let mb = zb.norm();
                let min_m = ma.min(mb);
                let max_m = ma.max(mb);
                let dphi = if ma > 1.0e-12 && mb > 1.0e-12 {
                    let mut dp = zb.im.atan2(zb.re) - za.im.atan2(za.re);
                    while dp > PI {
                        dp -= 2.0 * PI;
                    }
                    while dp <= -PI {
                        dp += 2.0 * PI;
                    }
                    Some(dp)
                } else {
                    None
                };
                interp[(i, j)] = match dphi {
                    Some(dp) if min_m > 1.0e-9 && min_m > 0.5 * max_m && dp.abs() < 2.2 => {
                        let mag = ((1.0 - u) * ma + u * mb).max(0.0);
                        let phi = za.im.atan2(za.re) + u * dp;
                        let (s, c) = phi.sin_cos();
                        C64::new(mag * c, mag * s)
                    }
                    _ => za.scale(1.0 - u) + zb.scale(u),
                };
            }
        }
        out.push(interp);
    }
    Ok(out)
}

fn s_to_t_2x2(s: &Dense<C64>) -> Result<[[C64; 2]; 2], Error> {
    let s21 = s[(1, 0)];
    if s21.norm() <= 1.0e-14 {
        return Err(Error::invalid("2x_thru standard S21 is zero; cannot convert thru to T-matrix"));
    }
    let det_s = s[(0, 0)] * s[(1, 1)] - s[(0, 1)] * s21;
    Ok([[-det_s / s21, s[(0, 0)] / s21], [-s[(1, 1)] / s21, C64::ONE / s21]])
}

fn t_to_s_2x2(t: &[[C64; 2]; 2]) -> Result<Dense<C64>, Error> {
    let t22 = t[1][1];
    if t22.norm() <= 1.0e-14 {
        return Err(Error::invalid("2x_thru half-fixture T22 is zero; cannot extract S-matrix"));
    }
    let det_t = t[0][0] * t[1][1] - t[0][1] * t[1][0];
    let mut s = Dense::<C64>::zeros(2, 2);
    s[(0, 0)] = t[0][1] / t22;
    s[(0, 1)] = det_t / t22;
    s[(1, 0)] = C64::ONE / t22;
    s[(1, 1)] = -t[1][0] / t22;
    Ok(s)
}

fn sqrt_t_2x2(m: &[[C64; 2]; 2]) -> Result<[[C64; 2]; 2], Error> {
    let tau = m[0][0] + m[1][1];
    let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
    let mut s_det = det.sqrt();
    if s_det.re < 0.0 || (s_det.re == 0.0 && s_det.im < 0.0) {
        s_det = -s_det;
    }
    let denom_sq = tau + s_det.scale(2.0);
    if denom_sq.norm() <= 1.0e-12 * s_det.norm().max(1.0) {
        // Half-wave `2x_thru` limit `M ~ -s_det * I`: `diag(-i * sqrt(s_det), +i * sqrt(s_det))` has
        // `T_half^2 = -s_det * I` and preserves reciprocity `det(T_half) = s_det`.
        let lam = s_det.sqrt();
        let i_lam = C64::new(0.0, 1.0) * lam;
        return Ok([[-i_lam, C64::ZERO], [C64::ZERO, i_lam]]);
    }
    let d = denom_sq.sqrt();
    if d.norm() <= 1.0e-30 {
        return Err(Error::invalid("2x_thru T-matrix square root denominator vanished"));
    }
    Ok([[(m[0][0] + s_det) / d, m[0][1] / d], [m[1][0] / d, (m[1][1] + s_det) / d]])
}

/// De-embeds per-port 2-port fixture error networks `(e11, e12, e21, e22)` (outer->inner convention)
/// from measured `S_meas`:
/// `W = E12^-1 (S_meas - E11) E21^-1`, `S_dut = (I + W E22)^-1 W`.
fn peel_diagonal_port_fixtures(
    s_meas: &Dense<C64>,
    e11: &[C64],
    e12: &[C64],
    e21: &[C64],
    e22: &[C64],
) -> Result<Dense<C64>, Error> {
    let p = s_meas.rows();
    for i in 0..p {
        if e12[i].norm() <= 1.0e-14 || e21[i].norm() <= 1.0e-14 {
            return Err(Error::invalid(format!("de-embedding fixture transmission on port {} is singular", i + 1)));
        }
    }
    let w = Dense::from_fn(p, p, |i, j| {
        let num = if i == j { s_meas[(i, j)] - e11[i] } else { s_meas[(i, j)] };
        num / (e12[i] * e21[j])
    });
    if e22.iter().all(|z| z.norm() <= 1.0e-15) {
        return Ok(w);
    }
    let lhs = Dense::from_fn(p, p, |i, j| {
        let eye = if i == j { C64::ONE } else { C64::ZERO };
        eye + w[(i, j)] * e22[j]
    });
    let lhs_inv = invert_complex_matrix_reg(&lhs)?;
    Ok(lhs_inv.matmul(&w))
}

fn apply_deembedding(
    ports: &[String],
    freqs_hz: &[f64],
    z0_grid_re: &[Vec<f64>],
    s_mats: &mut [Dense<C64>],
    z_mats: &mut [Dense<C64>],
    y_mats: &mut [Dense<C64>],
    spec: &DeembedParams,
) -> Result<(), Error> {
    let p = ports.len();
    let n_f = freqs_hz.len();
    if n_f == 0 || p == 0 {
        return Ok(());
    }

    match &spec.method {
        DeembedMethod::PlaneShiftsOnly => {}
        DeembedMethod::TwoXThru { thru_source, pairs } => {
            let pair_indices: Vec<[usize; 2]> = if let Some(raw_pairs) = pairs {
                let mut seen = BTreeSet::new();
                let mut out = Vec::with_capacity(raw_pairs.len());
                for (pi, pair) in raw_pairs.iter().enumerate() {
                    let l = resolve_port_ref(&pair[0], ports, &format!("deembed.pairs[{pi}][0]"))?;
                    let r = resolve_port_ref(&pair[1], ports, &format!("deembed.pairs[{pi}][1]"))?;
                    if l == r {
                        return Err(Error::invalid("deembed 2x_thru pair left and right ports must differ"));
                    }
                    if !seen.insert(l) || !seen.insert(r) {
                        return Err(Error::invalid("deembed 2x_thru pairs must not share ports"));
                    }
                    out.push([l, r]);
                }
                out
            } else if p == 2 {
                vec![[0, 1]]
            } else {
                return Err(Error::invalid(
                    "deembed 2x_thru requires 'pairs' or 'ports' when DUT has more than 2 ports",
                ));
            };

            let (thru_freqs, thru_s_src) = parse_thru_or_reflect_source(thru_source, 2)?;
            let thru_s = eval_s_at_freqs(&thru_freqs, &thru_s_src, freqs_hz)?;
            for k in 0..n_f {
                let t_thru = s_to_t_2x2(&thru_s[k])?;
                let t_half = sqrt_t_2x2(&t_thru)?;
                let s_half = t_to_s_2x2(&t_half)?;
                let mut e11 = vec![C64::ZERO; p];
                let mut e12 = vec![C64::ONE; p];
                let mut e21 = vec![C64::ONE; p];
                let mut e22 = vec![C64::ZERO; p];
                for &[pl, pr] in &pair_indices {
                    // Left fixture: port 1 = external, port 2 = DUT inner
                    e11[pl] = s_half[(0, 0)];
                    e12[pl] = s_half[(0, 1)];
                    e21[pl] = s_half[(1, 0)];
                    e22[pl] = s_half[(1, 1)];
                    // Right fixture (mirrored): port 2 = external, port 1 = DUT inner
                    e11[pr] = s_half[(1, 1)];
                    e12[pr] = s_half[(1, 0)];
                    e21[pr] = s_half[(0, 1)];
                    e22[pr] = s_half[(0, 0)];
                }
                s_mats[k] = peel_diagonal_port_fixtures(&s_mats[k], &e11, &e12, &e21, &e22)?;
            }
        }
        DeembedMethod::OneXReflect { reflect_source, kind, ports: opt_ports } => {
            let target_ports: Vec<usize> = if let Some(ref raw_ports) = opt_ports {
                let mut seen = BTreeSet::new();
                let mut out = Vec::with_capacity(raw_ports.len());
                for (i, pv) in raw_ports.iter().enumerate() {
                    let idx = resolve_port_ref(pv, ports, &format!("deembed.ports[{i}]"))?;
                    if seen.insert(idx) {
                        out.push(idx);
                    }
                }
                out
            } else {
                (0..p).collect()
            };
            let (refl_freqs, refl_s_src) = parse_thru_or_reflect_source(reflect_source, 1)?;
            let refl_s = eval_s_at_freqs(&refl_freqs, &refl_s_src, freqs_hz)?;
            let gamma_l = kind.gamma();

            let mut t_per_freq = Vec::with_capacity(n_f);
            let mut prev_theta: Option<f64> = None;
            for k in 0..n_f {
                let ratio = refl_s[k][(0, 0)] / gamma_l;
                let norm = ratio.norm();
                if norm <= 1.0e-18 {
                    return Err(Error::invalid(format!(
                        "deembed 1x_reflect standard reflection is near zero at {} Hz",
                        freqs_hz[k]
                    )));
                }
                let mut theta = ratio.im.atan2(ratio.re);
                if let Some(prev) = prev_theta {
                    while theta - prev > PI {
                        theta -= 2.0 * PI;
                    }
                    while theta - prev <= -PI {
                        theta += 2.0 * PI;
                    }
                }
                prev_theta = Some(theta);
                let (s_half, c_half) = (0.5 * theta).sin_cos();
                let mag_half = norm.sqrt();
                t_per_freq.push(C64::new(mag_half * c_half, mag_half * s_half));
            }
            for k in 0..n_f {
                let mut e12 = vec![C64::ONE; p];
                for &tp in &target_ports {
                    e12[tp] = t_per_freq[k];
                }
                let e11 = vec![C64::ZERO; p];
                let e22 = vec![C64::ZERO; p];
                s_mats[k] = peel_diagonal_port_fixtures(&s_mats[k], &e11, &e12, &e12, &e22)?;
            }
        }
    }

    if !spec.plane_shifts.is_empty() {
        let mut loss_exp = vec![0.0_f64; p];
        let mut tau_s = vec![0.0_f64; p];
        for (i, ps) in spec.plane_shifts.iter().enumerate() {
            let pidx = resolve_port_ref(&ps.port, ports, &format!("deembed.plane_shifts[{i}].port"))?;
            loss_exp[pidx] += ps.alpha_np_per_m * ps.length_m;
            let n_eff = if let Some(ne) = ps.n_eff {
                ne
            } else if let Some(ee) = ps.eps_eff {
                ee.sqrt()
            } else {
                1.0
            };
            tau_s[pidx] += ps.delay_s.unwrap_or_else(|| ps.length_m * n_eff / C0);
        }
        for k in 0..n_f {
            let omega = 2.0 * PI * freqs_hz[k];
            let g: Vec<C64> = (0..p)
                .map(|i| {
                    let (s, c) = (omega * tau_s[i]).sin_cos();
                    let amp = loss_exp[i].exp();
                    C64::new(amp * c, amp * s)
                })
                .collect();
            let sm = &s_mats[k];
            s_mats[k] = Dense::from_fn(p, p, |i, j| sm[(i, j)] * g[i] * g[j]);
        }
    }

    for k in 0..n_f {
        let (zm, ym) = s_to_z_and_y(&s_mats[k], &z0_grid_re[k])?;
        z_mats[k] = zm;
        y_mats[k] = ym;
    }
    Ok(())
}

/// Extrapolates DC (`f = 0`) scattering matrix `S(0)` in `R^{P x P}` using Hermitian even-symmetry
/// polynomial extrapolation in `u = f^2`, with SVD singular-value clamping (`sigma_max <= 1`).
fn extrapolate_dc_s_matrix(freqs_hz: &[f64], s_mats: &[Dense<C64>]) -> Result<Dense<C64>, Error> {
    if freqs_hz.is_empty() || s_mats.is_empty() {
        return Err(Error::invalid("include_dc requires non-empty frequency points"));
    }
    let p = s_mats[0].rows();
    let m = freqs_hz.len().min(3);
    let u: Vec<f64> = freqs_hz[..m].iter().map(|&f| f * f).collect();
    let mut s0 = Dense::<C64>::zeros(p, p);
    for i in 0..p {
        for j in 0..p {
            let r: Vec<f64> = s_mats[..m].iter().map(|mat| mat[(i, j)].re).collect();
            let r0 = match m {
                1 => r[0],
                2 => r[0] - u[0] * (r[1] - r[0]) / (u[1] - u[0]),
                _ => {
                    let r_lin = r[0] - u[0] * (r[1] - r[0]) / (u[1] - u[0]);
                    let w0 = (u[1] * u[2]) / ((u[1] - u[0]) * (u[2] - u[0]));
                    let w1 = -(u[0] * u[2]) / ((u[1] - u[0]) * (u[2] - u[1]));
                    let w2 = (u[0] * u[1]) / ((u[2] - u[0]) * (u[2] - u[1]));
                    let r_quad = w0 * r[0] + w1 * r[1] + w2 * r[2];
                    let step = (r_lin - r[0]).abs() + (r[1] - r[0]).abs() + 1.0e-6;
                    if r_quad.is_finite() && (r_quad - r[0]).abs() <= 2.5 * step {
                        r_quad
                    } else {
                        r_lin
                    }
                }
            };
            s0[(i, j)] = C64::new(r0, 0.0);
        }
    }
    if let Ok((u_mat, svs, v_mat)) = svd_c64_dense(&s0) {
        if svs.iter().any(|&sv| sv > 1.0) {
            let k = svs.len();
            s0 = Dense::from_fn(p, p, |i, j| {
                let mut sum = 0.0;
                for r in 0..k {
                    sum += svs[r].min(1.0) * (u_mat[(i, r)] * v_mat[(j, r)].conj()).re;
                }
                C64::new(sum, 0.0)
            });
        }
    }
    Ok(s0)
}

#[allow(clippy::too_many_arguments)]
fn compute_mixed_mode(
    ports: &[String],
    freqs_hz: &[f64],
    s_mats: &[Dense<C64>],
    z0_ports: &[f64],
    params: &MixedModeParams,
    ts_version: TouchstoneVersion,
    ts_fmt: TouchstoneFormat,
    ts_freq_scale: FreqScale,
    ts_freq_mult: f64,
) -> Result<MixedModeReport, Error> {
    let p = ports.len();
    let mut seen = BTreeSet::new();
    let mut resolved_pairs: Vec<[usize; 2]> = Vec::with_capacity(params.pairs.len());
    let mut pair_names: Vec<[String; 2]> = Vec::with_capacity(params.pairs.len());
    let mut pair_labels: Vec<String> = Vec::with_capacity(params.pairs.len());

    for (idx, raw_pair) in params.pairs.iter().enumerate() {
        let pos = resolve_port_ref(&raw_pair[0], ports, &format!("mixed_mode.pairs[{idx}][0]"))?;
        let neg = resolve_port_ref(&raw_pair[1], ports, &format!("mixed_mode.pairs[{idx}][1]"))?;
        if pos == neg {
            return Err(Error::invalid(format!(
                "mixed_mode.pairs[{idx}] positive and negative ports must be distinct"
            )));
        }
        if !seen.insert(pos) || !seen.insert(neg) {
            return Err(Error::invalid(format!(
                "mixed_mode.pairs[{idx}] references a port already assigned to another pair"
            )));
        }
        resolved_pairs.push([pos, neg]);
        pair_names.push([ports[pos].clone(), ports[neg].clone()]);
        pair_labels.push(format!("D{}_{}_{}", idx + 1, ports[pos], ports[neg]));
    }

    let se_indices: Vec<usize> = (0..p).filter(|i| !seen.contains(i)).collect();
    let single_ended_ports: Vec<String> = se_indices.iter().map(|&i| ports[i].clone()).collect();
    let k_pairs = resolved_pairs.len();
    let n_se = se_indices.len();
    let n_mm = 2 * k_pairs + n_se;

    let inv_sqrt2 = std::f64::consts::FRAC_1_SQRT_2;
    let mut m_mat = vec![vec![0.0_f64; p]; n_mm];
    for (r, &[pos, neg]) in resolved_pairs.iter().enumerate() {
        m_mat[r][pos] = inv_sqrt2;
        m_mat[r][neg] = -inv_sqrt2;
        m_mat[k_pairs + r][pos] = inv_sqrt2;
        m_mat[k_pairs + r][neg] = inv_sqrt2;
    }
    for (s_idx, &se_port) in se_indices.iter().enumerate() {
        m_mat[2 * k_pairs + s_idx][se_port] = 1.0;
    }

    let mut diff_z0_ohm = Vec::with_capacity(k_pairs);
    let mut comm_z0_ohm = Vec::with_capacity(k_pairs);
    for &[pos, neg] in &resolved_pairs {
        let zp = z0_ports[pos];
        let zn = z0_ports[neg];
        diff_z0_ohm.push(zp + zn);
        comm_z0_ohm.push((zp * zn) / (zp + zn));
    }

    let mut sdd = Vec::with_capacity(s_mats.len());
    let mut sdc = Vec::with_capacity(s_mats.len());
    let mut scd = Vec::with_capacity(s_mats.len());
    let mut scc = Vec::with_capacity(s_mats.len());
    let mut s_mixed = Vec::with_capacity(s_mats.len());
    let mut sdd_dense = Vec::with_capacity(s_mats.len());
    let mut s_mm_dense = Vec::with_capacity(s_mats.len());

    for s_se in s_mats {
        let mut s_mm = Dense::<C64>::zeros(n_mm, n_mm);
        for i in 0..n_mm {
            for j in 0..n_mm {
                let mut acc = C64::ZERO;
                for a in 0..p {
                    let ma = m_mat[i][a];
                    if ma == 0.0 {
                        continue;
                    }
                    for b in 0..p {
                        let mb = m_mat[j][b];
                        if mb != 0.0 {
                            acc += s_se[(a, b)].scale(ma * mb);
                        }
                    }
                }
                s_mm[(i, j)] = acc;
            }
        }
        let sub_pairs = |r0: usize, c0: usize| -> Vec<Vec<[f64; 2]>> {
            (0..k_pairs)
                .map(|i| (0..k_pairs).map(|j| [s_mm[(r0 + i, c0 + j)].re, s_mm[(r0 + i, c0 + j)].im]).collect())
                .collect()
        };
        sdd.push(sub_pairs(0, 0));
        sdc.push(sub_pairs(0, k_pairs));
        scd.push(sub_pairs(k_pairs, 0));
        scc.push(sub_pairs(k_pairs, k_pairs));
        s_mixed.push(dense_to_pairs(&s_mm));
        if params.touchstone {
            sdd_dense.push(Dense::from_fn(k_pairs, k_pairs, |i, j| s_mm[(i, j)]));
            s_mm_dense.push(s_mm);
        }
    }

    let (touchstone_sdd, touchstone_mixed) = if params.touchstone && !freqs_hz.is_empty() {
        let ts_sdd = format_touchstone_snp_ext(
            &pair_labels,
            freqs_hz,
            &sdd_dense,
            &diff_z0_ohm,
            ts_fmt,
            ts_version,
            false,
            ts_freq_scale,
            ts_freq_mult,
        );
        let mut mm_labels = Vec::with_capacity(n_mm);
        for (idx, &[pos, neg]) in resolved_pairs.iter().enumerate() {
            mm_labels.push(format!("D{}_{}_{}", idx + 1, ports[pos], ports[neg]));
        }
        for (idx, &[pos, neg]) in resolved_pairs.iter().enumerate() {
            mm_labels.push(format!("C{}_{}_{}", idx + 1, ports[pos], ports[neg]));
        }
        for se in &single_ended_ports {
            mm_labels.push(se.clone());
        }
        let mut mm_z0 = Vec::with_capacity(n_mm);
        mm_z0.extend_from_slice(&diff_z0_ohm);
        mm_z0.extend_from_slice(&comm_z0_ohm);
        for &se_idx in &se_indices {
            mm_z0.push(z0_ports[se_idx]);
        }
        let ts_mixed = format_touchstone_snp_ext(
            &mm_labels,
            freqs_hz,
            &s_mm_dense,
            &mm_z0,
            ts_fmt,
            ts_version,
            false,
            ts_freq_scale,
            ts_freq_mult,
        );
        (Some(ts_sdd), Some(ts_mixed))
    } else {
        (None, None)
    };

    Ok(MixedModeReport {
        pairs: pair_names,
        pair_labels,
        single_ended_ports,
        diff_z0_ohm,
        comm_z0_ohm,
        sdd,
        sdc,
        scd,
        scc,
        s_mixed,
        touchstone_sdd,
        touchstone_mixed,
    })
}

// ------------------------------------------------------------------ 4. Touchstone v1.1 / v2.0 (.sNp) Formatter

fn format_touchstone_pair(z: C64, fmt: TouchstoneFormat) -> (f64, f64) {
    match fmt {
        TouchstoneFormat::Ri => (z.re, z.im),
        TouchstoneFormat::Ma => (z.norm(), z.im.atan2(z.re).to_degrees()),
        TouchstoneFormat::Db => (20.0 * z.norm().max(1.0e-300).log10(), z.im.atan2(z.re).to_degrees()),
    }
}

#[allow(dead_code)]
fn format_touchstone_snp(
    ports: &[String],
    freqs_hz: &[f64],
    s_mats: &[Dense<C64>],
    r_ref_ohm: f64,
    fmt: TouchstoneFormat,
) -> String {
    let refs = vec![r_ref_ohm; ports.len()];
    format_touchstone_snp_ext(ports, freqs_hz, s_mats, &refs, fmt, TouchstoneVersion::V1_1, false, FreqScale::Hz, 1.0)
}

#[allow(clippy::too_many_arguments)]
fn format_touchstone_snp_ext(
    ports: &[String],
    freqs_hz: &[f64],
    s_mats: &[Dense<C64>],
    r_ref_ports: &[f64],
    fmt: TouchstoneFormat,
    version: TouchstoneVersion,
    force_reference_kw: bool,
    freq_scale: FreqScale,
    freq_multiplier: f64,
) -> String {
    let n_ports = ports.len();
    let first_r = r_ref_ports.first().copied().unwrap_or(50.0);
    let non_uniform = r_ref_ports.iter().any(|&r| (r - first_r).abs() > 1.0e-9 * first_r.max(1.0));
    let emit_v2 = version == TouchstoneVersion::V2_0 || force_reference_kw || non_uniform;

    let mut out = String::new();
    let _ = writeln!(
        out,
        "! Touchstone v{} ({}-port) generated by nyx-analysis",
        if emit_v2 { "2.0" } else { "1.1" },
        n_ports
    );
    let port_labels: Vec<String> = ports.iter().enumerate().map(|(i, p)| format!("{}={p}", i + 1)).collect();
    let _ = writeln!(out, "! Ports: {}", port_labels.join(", "));
    if non_uniform {
        let z_strs: Vec<String> = r_ref_ports.iter().map(|r| format!("{r:.6}")).collect();
        let _ = writeln!(out, "! Reference impedance: [{}] Ohm", z_strs.join(", "));
    } else {
        let _ = writeln!(out, "! Reference impedance: {first_r:.6} Ohm");
    }
    if (freq_multiplier - 1.0).abs() > 1.0e-12 {
        let _ = writeln!(out, "! Frequency multiplier: {freq_multiplier:.9e}");
    }

    if emit_v2 {
        let _ = writeln!(out, "[Version] 2.0");
        let _ = writeln!(out, "# {} S {} R {:.6}", freq_scale.as_str(), fmt.as_str(), first_r);
        let _ = writeln!(out, "[Number of Ports] {n_ports}");
        if n_ports == 2 {
            let _ = writeln!(out, "[Two-Port Data Order] 21_12");
        }
        let _ = writeln!(out, "[Number of Frequencies] {}", freqs_hz.len());
        let z_tokens: Vec<String> = if r_ref_ports.len() == n_ports {
            r_ref_ports.iter().map(|r| format!("{r:.6}")).collect()
        } else {
            vec![format!("{first_r:.6}"); n_ports]
        };
        let _ = writeln!(out, "[Reference] {}", z_tokens.join(" "));
        let _ = writeln!(out, "[Network Data]");
    } else {
        let _ = writeln!(out, "# {} S {} R {:.6}", freq_scale.as_str(), fmt.as_str(), first_r);
    }

    let unit_div = freq_scale.factor_hz();
    for (k, &f_hz) in freqs_hz.iter().enumerate() {
        let f_out = f_hz * freq_multiplier / unit_div;
        let s = &s_mats[k];
        match n_ports {
            0 => {}
            1 => {
                let (a, b) = format_touchstone_pair(s[(0, 0)], fmt);
                let _ = writeln!(out, "{f_out:.9e} {a:.9e} {b:.9e}");
            }
            2 => {
                // Touchstone 2-port 21_12 order: S11 S21 S12 S22
                let (a11, b11) = format_touchstone_pair(s[(0, 0)], fmt);
                let (a21, b21) = format_touchstone_pair(s[(1, 0)], fmt);
                let (a12, b12) = format_touchstone_pair(s[(0, 1)], fmt);
                let (a22, b22) = format_touchstone_pair(s[(1, 1)], fmt);
                let _ = writeln!(
                    out,
                    "{f_out:.9e} {a11:.9e} {b11:.9e} {a21:.9e} {b21:.9e} {a12:.9e} {b12:.9e} {a22:.9e} {b22:.9e}"
                );
            }
            _ => {
                // Touchstone N >= 3 order: row-major (row i = 0..N, col j = 0..N), max 4 pairs per line
                for i in 0..n_ports {
                    for chunk_start in (0..n_ports).step_by(4) {
                        if i == 0 && chunk_start == 0 {
                            let _ = write!(out, "{f_out:.9e}");
                        } else {
                            let _ = write!(out, "               ");
                        }
                        let chunk_end = (chunk_start + 4).min(n_ports);
                        for j in chunk_start..chunk_end {
                            let (a, b) = format_touchstone_pair(s[(i, j)], fmt);
                            let _ = write!(out, " {a:.9e} {b:.9e}");
                        }
                        let _ = writeln!(out);
                    }
                }
            }
        }
    }
    if emit_v2 {
        let _ = writeln!(out, "[End]");
    }
    out
}

// ------------------------------------------------------------------ Public Entry Points & Analysis Trait

/// Runs [`NetworkAnalysis`] with default parameters.
pub fn network(result: &SolveResult) -> Result<NetworkReport, Error> {
    network_with_params(result, &Value::Null)
}

/// Runs [`NetworkAnalysis`] with optional JSON parameters.
pub fn network_with_params(result: &SolveResult, params: &Value) -> Result<NetworkReport, Error> {
    let t0 = Instant::now();
    let net_params = NetworkParams::from_json(params)?;
    let (tabulated_ej_hz, tabulated_lj_h) = resolve_optional_jj(net_params.e_j_hz, net_params.l_j_h)?;

    let tabulated_driven_opt: Option<DrivenPortData> = if let Some(ref ts_text) = net_params.touchstone_input {
        match parse_touchstone_s1p(ts_text, net_params.z0_ohm_override) {
            Ok((fs, y_re, y_im, z0)) => {
                let pname = net_params.port_name.as_deref().unwrap_or("port1");
                let lj_shunt = if net_params.shunt_jj { tabulated_lj_h } else { None };
                let cj = if net_params.shunt_jj { net_params.c_j_f } else { 0.0 };
                Some(driven_from_tabulated_y(pname, &fs, &y_re, &y_im, z0, lj_shunt, cj)?)
            }
            Err(orig_err) => {
                if !net_params.shunt_jj {
                    if let Ok((n_p, fs, s_mats_ts, r_ports_ts)) = parse_touchstone_nport(ts_text, None) {
                        if fs.len() >= 2 && (n_p >= 2 || ts_text.contains("[Version]")) {
                            let port_names: Vec<String> = if n_p == 1 {
                                vec![net_params.port_name.as_deref().unwrap_or("port1").to_string()]
                            } else {
                                (1..=n_p).map(|i| format!("P{i}")).collect()
                            };
                            let eff_r: Vec<f64> =
                                if let Some(ov) = net_params.z0_ohm_override { vec![ov; n_p] } else { r_ports_ts };
                            let z0_row: Vec<[f64; 2]> = eff_r.iter().map(|&r| [r, 0.0]).collect();
                            let mut z_mat_out = Vec::with_capacity(fs.len());
                            let mut y_mat_out = Vec::with_capacity(fs.len());
                            let mut s_mat_out = Vec::with_capacity(fs.len());
                            for sm in &s_mats_ts {
                                let (zm, ym) = s_to_z_and_y(sm, &eff_r)?;
                                z_mat_out.push(dense_to_pairs(&zm));
                                y_mat_out.push(dense_to_pairs(&ym));
                                s_mat_out.push(dense_to_pairs(sm));
                            }
                            Some(DrivenPortData {
                                freqs_hz: fs.clone(),
                                ports: port_names,
                                z0_ohm: vec![z0_row; fs.len()],
                                s_matrix: s_mat_out,
                                z_matrix: z_mat_out,
                                y_matrix: y_mat_out,
                                hdm_solves: 0,
                                rom_dim: 0,
                                anchor_freqs_hz: Vec::new(),
                                max_residual: 0.0,
                            })
                        } else {
                            return Err(orig_err);
                        }
                    } else {
                        return Err(orig_err);
                    }
                } else {
                    return Err(orig_err);
                }
            }
        }
    } else if let (Some(ref y_re), Some(ref y_im)) = (&net_params.y_re, &net_params.y_im) {
        let fs = net_params.freqs_hz.as_ref().ok_or_else(|| Error::invalid("tabulated y_re/y_im requires freqs_hz"))?;
        let z0 = net_params.z0_ohm_override.unwrap_or(50.0);
        let pname = net_params.port_name.as_deref().unwrap_or("port1");
        let lj_shunt = if net_params.shunt_jj { tabulated_lj_h } else { None };
        let cj = if net_params.shunt_jj { net_params.c_j_f } else { 0.0 };
        Some(driven_from_tabulated_y(pname, fs, y_re, y_im, z0, lj_shunt, cj)?)
    } else {
        None
    };

    let rom_opt = CircuitRom::of(result);
    let driven_opt = DrivenPortData::of(result);
    if tabulated_driven_opt.is_none() && rom_opt.is_none() && driven_opt.is_none() {
        return Err(Error::invalid(
            "the result carries neither a CircuitRom nor DrivenPortData (and no tabulated y_re/y_im or touchstone was provided)",
        ));
    }

    // Resolve CircuitRom ports + QEP if present
    let mut resolved_rom_ports: Option<Vec<RomPort>> = None;
    let mut c_internal_rom: Vec<Vec<f64>> = Vec::new();
    let mut k_tot_rom: Vec<Vec<f64>> = Vec::new();
    let mut m_tot_rom: Vec<Vec<f64>> = Vec::new();
    let mut qep_modes: Vec<QepMode> = Vec::new();

    if let Some(ref rom) = rom_opt {
        let (ports_ov, _) = resolve_ports_with_overrides(&rom.ports, params)?;
        for k in net_params.terminations_ohm.keys() {
            if driven_opt.is_none() && !ports_ov.iter().any(|p| &p.name == k) {
                return Err(Error::invalid(format!(
                    "terminations_ohm port '{k}' does not match any port in {:?}",
                    ports_ov.iter().map(|p| p.name.as_str()).collect::<Vec<_>>()
                )));
            }
        }
        let (c_int, c_tot, _) = assemble_rom_damping(rom, &ports_ov, Some(&net_params.terminations_ohm));
        qep_modes = solve_rom_qep(rom, &ports_ov, &c_tot)?;
        let (kt, mt) = assemble_rom_km(rom, &ports_ov);
        k_tot_rom = kt;
        m_tot_rom = mt;
        c_internal_rom = c_int;
        resolved_rom_ports = Some(ports_ov);
    }

    // Choose multi-port frequency-domain source: tabulated/Touchstone input, DrivenPortData, or CircuitRom synthesis
    enum NetworkSource<'a> {
        Driven(&'a DrivenPortData),
        Rom { rom: &'a CircuitRom, rports: &'a [RomPort] },
    }
    let source = if let Some(ref tab_drv) = tabulated_driven_opt {
        NetworkSource::Driven(tab_drv)
    } else if driven_opt.is_none() || net_params.freqs_hz.is_some() {
        if let (Some(rom), Some(rports)) = (rom_opt.as_ref(), resolved_rom_ports.as_deref()) {
            NetworkSource::Rom { rom, rports }
        } else if let Some(drv) = driven_opt.as_ref() {
            NetworkSource::Driven(drv)
        } else {
            return Err(Error::invalid("missing CircuitRom port definitions for ROM synthesis"));
        }
    } else if let Some(drv) = driven_opt.as_ref() {
        NetworkSource::Driven(drv)
    } else {
        return Err(Error::invalid("missing DrivenPortData and CircuitRom sources"));
    };

    let (ports, mut freqs_hz, mut z0_ohm, mut z_mats, mut y_mats, mut s_mats, mut analytic_ds) = match source {
        NetworkSource::Driven(drv) => {
            for k in net_params.terminations_ohm.keys() {
                if !drv.ports.iter().any(|p| p == k) {
                    return Err(Error::invalid(format!(
                        "terminations_ohm port '{k}' does not match any port in {:?}",
                        drv.ports
                    )));
                }
            }
            let n_f = drv.freqs_hz.len();
            let p = drv.ports.len();
            if drv.z_matrix.len() != n_f || drv.y_matrix.len() != n_f || drv.s_matrix.len() != n_f {
                return Err(Error::invalid(format!(
                    "driven port matrices length mismatch with freqs_hz (n_f={n_f}, z={}, y={}, s={})",
                    drv.z_matrix.len(),
                    drv.y_matrix.len(),
                    drv.s_matrix.len()
                )));
            }
            let mut z_list = Vec::with_capacity(n_f);
            let mut y_list = Vec::with_capacity(n_f);
            let mut s_list = Vec::with_capacity(n_f);
            let mut z0_out = Vec::with_capacity(n_f);

            for k in 0..n_f {
                let z_dense = pairs_to_dense(&drv.z_matrix[k]);
                let y_dense = pairs_to_dense(&drv.y_matrix[k]);
                let z0_src = drv.z0_ohm.get(k).or_else(|| drv.z0_ohm.first());
                let mut z0_row_pairs = Vec::with_capacity(p);
                let mut z0_re = Vec::with_capacity(p);
                let mut has_term_override = false;
                for (pi, p_name) in drv.ports.iter().enumerate() {
                    if let Some(&r_ov) = net_params.terminations_ohm.get(p_name).filter(|&&z| z.is_finite() && z > 0.0)
                    {
                        z0_row_pairs.push([r_ov, 0.0]);
                        z0_re.push(r_ov);
                        has_term_override = true;
                    } else {
                        let pair = z0_src.and_then(|r| r.get(pi)).copied().unwrap_or([50.0, 0.0]);
                        z0_row_pairs.push(pair);
                        z0_re.push(pair[0].max(1.0e-12));
                    }
                }
                let s_dense =
                    if has_term_override { z_to_s_matrix(&z_dense, &z0_re)? } else { pairs_to_dense(&drv.s_matrix[k]) };
                z0_out.push(z0_row_pairs);
                z_list.push(z_dense);
                y_list.push(y_dense);
                s_list.push(s_dense);
            }
            (drv.ports.clone(), drv.freqs_hz.clone(), z0_out, z_list, y_list, s_list, None)
        }
        NetworkSource::Rom { rom, rports } => {
            let port_names: Vec<String> = rports.iter().map(|p| p.name.clone()).collect();
            let p = port_names.len();

            // Synthesize on explicit `freqs_hz`, or auto-grid around QEP modes if BBQ / S21 / Touchstone / Wigner-Smith was requested
            let grid: Vec<f64> = if let Some(ref f_user) = net_params.freqs_hz {
                f_user.clone()
            } else if net_params.active_ports.is_some()
                || net_params.s21_ports.is_some()
                || net_params.touchstone_format.is_some()
                || net_params.touchstone_version.is_some()
                || net_params.freq_scale.is_some()
                || net_params.freq_multiplier.is_some()
                || net_params.z_ref_ohm.is_some()
                || net_params.mixed_mode.is_some()
                || net_params.quality_p370
                || net_params.include_dc
                || net_params.deembed.is_some()
                || net_params.wigner_smith
            {
                if let (Some(first), Some(last)) = (qep_modes.first(), qep_modes.last()) {
                    let f_lo = 0.6 * first.f_re_hz;
                    let f_hi = 1.3 * last.f_re_hz;
                    let n_auto = 251usize;
                    (0..n_auto).map(|k| f_lo + (f_hi - f_lo) * (k as f64) / ((n_auto - 1) as f64)).collect()
                } else {
                    Vec::new()
                }
            } else {
                Vec::new()
            };

            let mut z0_re = Vec::with_capacity(p);
            let mut z0_pairs_single = Vec::with_capacity(p);
            for rp in rports {
                let z0 = net_params
                    .terminations_ohm
                    .get(&rp.name)
                    .copied()
                    .filter(|&z| z.is_finite() && z > 0.0)
                    .or(rp.z0_ohm.filter(|&z| z.is_finite() && z > 0.0))
                    .unwrap_or(50.0);
                z0_re.push(z0);
                z0_pairs_single.push([z0, 0.0]);
            }

            let mut z_list = Vec::with_capacity(grid.len());
            let mut y_list = Vec::with_capacity(grid.len());
            let mut s_list = Vec::with_capacity(grid.len());
            let mut z0_out = Vec::with_capacity(grid.len());
            let mut ds_list = if net_params.wigner_smith { Vec::with_capacity(grid.len()) } else { Vec::new() };

            for &f_hz in &grid {
                let omega = 2.0 * PI * f_hz;
                let (z_m, y_m, dz_opt) =
                    eval_rom_zy_core(rom, &k_tot_rom, &m_tot_rom, &c_internal_rom, omega, net_params.wigner_smith)
                        .ok_or_else(|| Error::invalid(format!("CircuitRom Z/Y synthesis is singular at {f_hz} Hz")))?;
                let (s_m, zn_inv) = z_to_s_with_inv(&z_m, &z0_re)?;
                if let Some(dz_m) = dz_opt {
                    ds_list.push(ds_domega_from_dz(&dz_m, &z0_re, &zn_inv));
                }
                z0_out.push(z0_pairs_single.clone());
                z_list.push(z_m);
                y_list.push(y_m);
                s_list.push(s_m);
            }
            let analytic = if net_params.wigner_smith { Some(ds_list) } else { None };
            (port_names, grid, z0_out, z_list, y_list, s_list, analytic)
        }
    };

    // Validate active_ports and s21_ports against `ports`
    let port_index = |name: &str, ctx: &str| -> Result<usize, Error> {
        ports
            .iter()
            .position(|p| p == name)
            .ok_or_else(|| Error::invalid(format!("{ctx} port '{name}' does not match any port in {ports:?}")))
    };

    let active_idx: Vec<usize> = if let Some(ref ap) = net_params.active_ports {
        let mut seen = BTreeSet::new();
        let mut out = Vec::with_capacity(ap.len());
        for name in ap {
            let idx = port_index(name, "active_ports")?;
            if seen.insert(idx) {
                out.push(idx);
            }
        }
        out
    } else if !freqs_hz.is_empty() && matches!(source, NetworkSource::Rom { .. }) {
        match source {
            NetworkSource::Rom { rports, .. } => {
                rports.iter().enumerate().filter(|(_, p)| is_nonlinear_port(p)).map(|(i, _)| i).collect()
            }
            NetworkSource::Driven(_) => Vec::new(),
        }
    } else if matches!(source, NetworkSource::Driven(_)) && !net_params.terminations_ohm.is_empty() {
        (0..ports.len()).filter(|&i| !net_params.terminations_ohm.contains_key(&ports[i])).collect()
    } else if matches!(source, NetworkSource::Driven(_)) && ports.len() == 1 && net_params.s21_ports.is_none() {
        vec![0]
    } else {
        Vec::new()
    };

    let active_set: BTreeSet<usize> = active_idx.iter().copied().collect();
    // Terminated ports T for Schur BBQ: exclude internal open-circuited `lumped_jj` ports without z0_ohm/termination
    let term_idx: Vec<usize> = (0..ports.len())
        .filter(|&i| {
            if active_set.contains(&i) {
                return false;
            }
            if net_params.terminations_ohm.contains_key(&ports[i]) {
                return true;
            }
            if let NetworkSource::Rom { rports, .. } = source {
                return rports[i].z0_ohm.is_some_and(|z| z.is_finite() && z > 0.0);
            }
            true
        })
        .collect();

    let mut z0_grid_re: Vec<Vec<f64>> =
        z0_ohm.iter().map(|row| row.iter().map(|pair| pair[0].max(1.0e-12)).collect()).collect();

    if let Some(ref de_spec) = net_params.deembed {
        apply_deembedding(&ports, &freqs_hz, &z0_grid_re, &mut s_mats, &mut z_mats, &mut y_mats, de_spec)?;
        analytic_ds = None;
    }

    let mut explicit_z_ref_ports: Option<Vec<f64>> = None;
    if let Some(ref zref_spec) = net_params.z_ref_ohm {
        let target_z0: Vec<f64> = match zref_spec {
            ZRefSpec::Scalar(z) => vec![*z; ports.len()],
            ZRefSpec::PerPort(vec) => {
                if vec.len() != ports.len() {
                    return Err(Error::invalid(format!(
                        "z_ref_ohm length ({}) does not match port count ({})",
                        vec.len(),
                        ports.len()
                    )));
                }
                vec.clone()
            }
        };
        let z0_row_pairs: Vec<[f64; 2]> = target_z0.iter().map(|&z| [z, 0.0]).collect();
        for k in 0..freqs_hz.len() {
            s_mats[k] = z_to_s_matrix(&z_mats[k], &target_z0)?;
            z0_ohm[k] = z0_row_pairs.clone();
            z0_grid_re[k] = target_z0.clone();
        }
        explicit_z_ref_ports = Some(target_z0);
        analytic_ds = None;
    }

    let mut dc_prepended = false;
    if net_params.include_dc && !freqs_hz.is_empty() && freqs_hz[0] > 0.0 {
        let s0 = extrapolate_dc_s_matrix(&freqs_hz, &s_mats)?;
        let z0_0_re = z0_grid_re.first().cloned().unwrap_or_else(|| vec![50.0; ports.len()]);
        let z0_0_pairs = z0_ohm.first().cloned().unwrap_or_else(|| vec![[50.0, 0.0]; ports.len()]);
        let (z0_dc, y0_dc) = s_to_z_and_y(&s0, &z0_0_re)?;
        freqs_hz.insert(0, 0.0);
        s_mats.insert(0, s0);
        z_mats.insert(0, z0_dc);
        y_mats.insert(0, y0_dc);
        z0_ohm.insert(0, z0_0_pairs);
        z0_grid_re.insert(0, z0_0_re);
        analytic_ds = None;
        dc_prepended = true;
    }
    let rf_start = usize::from(dc_prepended);

    let mut bbq_modes = if !active_idx.is_empty() && freqs_hz[rf_start..].len() >= 2 {
        if let NetworkSource::Rom { rom: rom_ref, rports: rports_ref } = source {
            let qep_hints: Vec<f64> = qep_modes.iter().map(|m| m.f_re_hz).collect();
            let z_loads_rom: Vec<f64> = term_idx
                .iter()
                .map(|&ti| {
                    net_params.terminations_ohm.get(&ports[ti]).copied().or(rports_ref[ti].z0_ohm).unwrap_or(50.0)
                })
                .collect();
            let eval_exact = |omega: f64| -> Option<Dense<C64>> {
                let (zm, ym) = eval_rom_zy_at_omega(rom_ref, &k_tot_rom, &m_tot_rom, &c_internal_rom, omega)?;
                schur_reduced_admittance(&ym, &zm, false, &active_idx, &term_idx, &z_loads_rom).ok()
            };
            extract_bbq_modes(
                &ports,
                &freqs_hz[rf_start..],
                &y_mats[rf_start..],
                &z_mats[rf_start..],
                &z0_grid_re[rf_start..],
                &active_idx,
                &term_idx,
                &net_params.terminations_ohm,
                &qep_hints,
                Some(&eval_exact),
            )?
        } else {
            extract_bbq_modes(
                &ports,
                &freqs_hz[rf_start..],
                &y_mats[rf_start..],
                &z_mats[rf_start..],
                &z0_grid_re[rf_start..],
                &active_idx,
                &term_idx,
                &net_params.terminations_ohm,
                &[],
                None,
            )?
        }
    } else {
        Vec::new()
    };

    let rom_active_ej = if let NetworkSource::Rom { rports, .. } = source {
        if active_idx.len() == 1 {
            let rp = &rports[active_idx[0]];
            let (_, ej) = crate::epr::resolve_jj_l_and_ej(rp.l_j_h.unwrap_or(0.0), rp.e_j_hz.unwrap_or(0.0));
            (ej > 0.0).then_some(ej)
        } else {
            None
        }
    } else {
        None
    };
    let (nu_hz, alpha_hz, chi_matrix_hz) = populate_nigg_bbq(&mut bbq_modes, tabulated_ej_hz.or(rom_active_ej));

    // Taubin S21 circle fit
    let resolved_s21_ports: Option<[usize; 2]> = if let Some([ref p0, ref p1]) = net_params.s21_ports {
        Some([port_index(p0, "s21_ports[0]")?, port_index(p1, "s21_ports[1]")?])
    } else if net_params.has_explicit_branch && !freqs_hz[rf_start..].is_empty() {
        match (net_params.resonator_branch, ports.len()) {
            (ResonatorBranch::Reflection, p) if p >= 1 => Some([0, 0]),
            (_, p) if p >= 2 => Some([0, 1]),
            _ => None,
        }
    } else {
        None
    };

    let s21_fit = if let Some([idx_in, idx_out]) = resolved_s21_ports {
        if freqs_hz[rf_start..].len() < 4 {
            return Err(Error::invalid("s21_ports circle fit requires at least 4 frequency points"));
        }
        let rom_slice = match source {
            NetworkSource::Rom { rports, .. } => Some(rports),
            NetworkSource::Driven(_) => None,
        };
        let mut trace: Vec<[f64; 2]> = Vec::with_capacity(freqs_hz.len() - rf_start);
        for k in rf_start..freqs_hz.len() {
            let sk = extract_terminated_sub_s(
                &ports,
                rom_slice,
                &z_mats[k],
                &z0_grid_re[k],
                &net_params.terminations_ohm,
                [idx_in, idx_out],
            )?;
            trace.push([sk.re, sk.im]);
        }
        Some(fit_s21_circle(
            [ports[idx_in].clone(), ports[idx_out].clone()],
            net_params.resonator_branch,
            &freqs_hz[rf_start..],
            &trace,
        )?)
    } else {
        None
    };

    // Uniform-Z0 scattering representation used by macromodel and default v1.1 Touchstone export
    let uniform_z0_scattering: Option<(f64, Vec<Dense<C64>>)> = if !freqs_hz.is_empty() && !ports.is_empty() {
        let first_z0 = z0_grid_re.first().and_then(|r| r.first()).copied().unwrap_or(50.0);
        let uniform_z0 =
            z0_grid_re.iter().all(|row| row.iter().all(|&z| (z - first_z0).abs() <= 1.0e-9 * first_z0.max(1.0)));
        let r_ref = if uniform_z0 { first_z0 } else { 50.0 };
        let s_uniform: Vec<Dense<C64>> = if uniform_z0 {
            s_mats.clone()
        } else {
            let ref_vec = vec![r_ref; ports.len()];
            let mut out = Vec::with_capacity(z_mats.len());
            for zm in &z_mats {
                out.push(z_to_s_matrix(zm, &ref_vec)?);
            }
            out
        };
        Some((r_ref, s_uniform))
    } else {
        None
    };

    let ts_fmt = net_params.touchstone_format.unwrap_or(TouchstoneFormat::Ri);
    let ts_version = net_params.touchstone_version.unwrap_or(TouchstoneVersion::V1_1);
    let ts_freq_scale = net_params.freq_scale.unwrap_or(FreqScale::Hz);
    let ts_freq_mult = net_params.freq_multiplier.unwrap_or(1.0);

    // Touchstone v1.1 / v2.0 (.sNp) formatting
    let touchstone_snp = if !freqs_hz.is_empty() && !ports.is_empty() {
        if let Some(ref zref_ports) = explicit_z_ref_ports {
            let first_r = zref_ports[0];
            let non_uniform = zref_ports.iter().any(|&z| (z - first_r).abs() > 1.0e-9 * first_r.max(1.0));
            Some(format_touchstone_snp_ext(
                &ports,
                &freqs_hz,
                &s_mats,
                zref_ports,
                ts_fmt,
                ts_version,
                non_uniform,
                ts_freq_scale,
                ts_freq_mult,
            ))
        } else if ts_version == TouchstoneVersion::V2_0
            && z0_grid_re.first().is_some_and(|row0| {
                z0_grid_re.iter().all(|row| {
                    row.len() == row0.len() && row.iter().zip(row0).all(|(&a, &b)| (a - b).abs() <= 1.0e-9 * b.max(1.0))
                })
            })
        {
            Some(format_touchstone_snp_ext(
                &ports,
                &freqs_hz,
                &s_mats,
                &z0_grid_re[0],
                ts_fmt,
                ts_version,
                true,
                ts_freq_scale,
                ts_freq_mult,
            ))
        } else {
            uniform_z0_scattering.as_ref().map(|(r_ref, s_for_snp)| {
                let refs = vec![*r_ref; ports.len()];
                format_touchstone_snp_ext(
                    &ports,
                    &freqs_hz,
                    s_for_snp,
                    &refs,
                    ts_fmt,
                    ts_version,
                    false,
                    ts_freq_scale,
                    ts_freq_mult,
                )
            })
        }
    } else {
        None
    };

    let macromodel = if let Some(ref mm_opts) = net_params.macromodel {
        if ports.is_empty() || freqs_hz.len() < 2 {
            return Err(Error::invalid("macromodel requires at least 1 port and 2 frequency points"));
        }
        let (r_ref, s_uniform) = uniform_z0_scattering
            .as_ref()
            .ok_or_else(|| Error::invalid("macromodel requires non-empty ports and frequencies"))?;
        let mut opts = mm_opts.clone();
        if opts.z0_ohm.is_none() {
            opts.z0_ohm = Some(vec![*r_ref; ports.len()]);
        }
        Some(crate::macromodel::fit_s_macromodel(&ports, &freqs_hz, s_uniform, &opts)?)
    } else {
        None
    };

    let max_foster_zero_residual_s = if bbq_modes.is_empty() {
        None
    } else {
        Some(bbq_modes.iter().map(|m| m.foster_zero_residual_s).fold(0.0_f64, f64::max))
    };

    let wigner_smith = if net_params.wigner_smith {
        Some(compute_wigner_smith(&freqs_hz, &s_mats, analytic_ds.as_deref())?)
    } else {
        None
    };

    let bode_fano = if let Some(ref bf_req) = net_params.bode_fano {
        let rep = match source {
            NetworkSource::Rom { rom, .. } => compute_bode_fano_bounds(Some(rom), bf_req)?,
            NetworkSource::Driven(drv) => bode_fano_from_driven_port(drv, bf_req)?,
        };
        Some(rep)
    } else {
        None
    };

    let mixed_mode = if let Some(ref mm_params) = net_params.mixed_mode {
        if ports.len() < 2 || freqs_hz.is_empty() {
            return Err(Error::invalid("mixed_mode requires at least 2 ports and 1 frequency point"));
        }
        let mm_z0 = z0_grid_re.first().cloned().unwrap_or_else(|| vec![50.0; ports.len()]);
        Some(compute_mixed_mode(
            &ports,
            &freqs_hz,
            &s_mats,
            &mm_z0,
            mm_params,
            ts_version,
            ts_fmt,
            ts_freq_scale,
            ts_freq_mult,
        )?)
    } else {
        None
    };

    let p370 = if net_params.quality_p370 {
        if freqs_hz.len() < 2 || ports.is_empty() {
            return Err(Error::invalid("IEEE P370 quality check requires at least 1 port and 2 frequency points"));
        }
        let s_p370: Vec<Vec<Vec<C64>>> = s_mats
            .iter()
            .map(|sm| (0..sm.rows()).map(|i| (0..sm.cols()).map(|j| sm[(i, j)]).collect()).collect())
            .collect();
        Some(compute_p370_quality(&freqs_hz, &s_p370)?)
    } else {
        None
    };

    let s_matrix = s_mats.iter().map(dense_to_pairs).collect();
    let z_matrix = z_mats.iter().map(dense_to_pairs).collect();
    let y_matrix = y_mats.iter().map(dense_to_pairs).collect();

    Ok(NetworkReport {
        ports,
        freqs_hz,
        z0_ohm,
        s_matrix,
        z_matrix,
        y_matrix,
        qep_modes,
        bbq_modes,
        nu_hz,
        alpha_hz,
        chi_matrix_hz,
        max_foster_zero_residual_s,
        s21_fit,
        wigner_smith,
        bode_fano,
        touchstone_snp,
        macromodel,
        mixed_mode,
        p370,
        elapsed_s: t0.elapsed().as_secs_f64(),
    })
}

/// Unified multi-port microwave network, QEP, BBQ, `S_21` fit, and Touchstone analysis (`id: "network"`).
pub struct NetworkAnalysis;

impl Analysis for NetworkAnalysis {
    fn id(&self) -> &'static str {
        "network"
    }

    fn name(&self) -> &'static str {
        "Multi-port microwave network, QEP, Black-Box Quantization (BBQ), S21 fit, and Touchstone"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        network_applies(result)
    }

    fn run(&self, _mesh: &Mesh, result: &SolveResult) -> Result<Value, Error> {
        Ok(network(result)?.to_json())
    }

    fn run_with_params(&self, _mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        Ok(network_with_params(result, params)?.to_json())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::epr::jj_flux_scale;
    use crate::hamiltonian::hamiltonian_with_params;

    #[test]
    fn qep_schur_bbq_and_hamiltonian_purcell_t1_agree_on_transmon_resonator_network() {
        // Transmon (f_q ~ 4.8 GHz, C_q = 75 fF) + readout resonator (f_r ~ 6.8 GHz, C_r = 50 fF) + 2 feedline ports (50 Ohm each)
        let ej_hz = 15.0e9;
        let lj_h = jj_flux_scale() / ej_hz;
        let c_q = 75.0e-15;
        let c_r = 50.0e-15;
        let c_g = 3.0e-15;
        let f_r_bare = 6.8e9;
        let omega_r = 2.0 * PI * f_r_bare;
        let l_r_inv = omega_r * omega_r * (c_r + c_g);

        // Coupled to 2 feedline ports (inline) with Z0 = 50 Ohm so loaded Q_l ~ 10_000 (kappa/2pi ~ 0.68 MHz)
        let b_feed = ((omega_r * (c_r + c_g) * 50.0) / 20000.0).sqrt();

        let rom = CircuitRom {
            ports: vec![
                RomPort {
                    name: "Q1_JJ".into(),
                    kind: "lumped_jj".into(),
                    l_j_h: Some(lj_h),
                    e_j_hz: Some(ej_hz),
                    c_j_f: 0.0,
                    e_l_hz: None,
                    phi_ext_rad: 0.0,
                    n_g: 0.0,
                    squid_asymmetry: None,
                    z0_ohm: None,
                    direction: [0.0, 1.0, 0.0],
                    formulation: "rank1".into(),
                    dc_shunted: None,
                },
                RomPort {
                    name: "feed_1".into(),
                    kind: "lumped_port".into(),
                    l_j_h: None,
                    e_j_hz: None,
                    c_j_f: 0.0,
                    e_l_hz: None,
                    phi_ext_rad: 0.0,
                    n_g: 0.0,
                    squid_asymmetry: None,
                    z0_ohm: Some(50.0),
                    direction: [1.0, 0.0, 0.0],
                    formulation: "rank1".into(),
                    dc_shunted: None,
                },
                RomPort {
                    name: "feed_2".into(),
                    kind: "lumped_port".into(),
                    l_j_h: None,
                    e_j_hz: None,
                    c_j_f: 0.0,
                    e_l_hz: None,
                    phi_ext_rad: 0.0,
                    n_g: 0.0,
                    squid_asymmetry: None,
                    z0_ohm: Some(50.0),
                    direction: [1.0, 0.0, 0.0],
                    formulation: "rank1".into(),
                    dc_shunted: None,
                },
            ],
            r_static: 0,
            r_dyn: 2,
            k_r: vec![vec![0.0, 0.0], vec![0.0, MU0 * l_r_inv]],
            c_r: vec![],
            m_r: vec![vec![(c_q + c_g) / EPS0, -c_g / EPS0], vec![-c_g / EPS0, (c_r + c_g) / EPS0]],
            b_r: vec![vec![1.0, 0.0, 0.0], vec![0.0, b_feed, b_feed]],
            c_port_f: vec![],
            modes: vec![],
        };

        let res = SolveResult { scalars: vec![rom.scalar()], ..Default::default() };
        assert!(NetworkAnalysis.applies_to(&res));

        // Non-uniform ascending sweep covering [4.0, 7.5] GHz with fine VNA resolution across the ~6.81 GHz resonator
        let mut freqs: Vec<f64> = (0..151).map(|k| 4.0e9 + (7.5e9 - 4.0e9) * (k as f64) / 150.0).collect();
        for k in 0..150 {
            freqs.push(6.805e9 + (6.825e9 - 6.805e9) * (k as f64) / 149.0);
        }
        freqs.sort_by(|a, b| a.partial_cmp(b).unwrap());
        freqs.dedup_by(|a, b| (*a - *b).abs() < 1.0);
        let n_freqs = freqs.len();

        let net = network_with_params(
            &res,
            &json!({
                "active_ports": ["Q1_JJ"],
                "s21_ports": ["feed_1", "feed_2"],
                "resonator_branch": "transmission",
                "freqs_hz": freqs,
                "touchstone_format": "DB"
            }),
        )
        .unwrap();

        assert_eq!(net.qep_modes.len(), 2);
        assert_eq!(net.bbq_modes.len(), 2);

        // 1. QEP vs Schur BBQ mode frequencies & linewidths match to < 0.2%
        for m in 0..2 {
            let rel_f = (net.qep_modes[m].f_re_hz - net.bbq_modes[m].f_m_hz).abs() / net.qep_modes[m].f_re_hz;
            let rel_k = (net.qep_modes[m].kappa_hz - net.bbq_modes[m].kappa_hz).abs() / net.qep_modes[m].kappa_hz;
            assert!(rel_f < 5.0e-4, "mode {m} QEP vs BBQ freq mismatch: {rel_f:e}");
            assert!(rel_k < 2.0e-3, "mode {m} QEP vs BBQ kappa mismatch: {rel_k:e}");
        }

        // 2. S21 inline transmission circle fit recovers dressed cavity frequency & loaded Q_l within < 0.2%
        let fit = net.s21_fit.as_ref().unwrap();
        let rel_s21_f = (fit.f_r_hz - net.qep_modes[1].f_re_hz).abs() / net.qep_modes[1].f_re_hz;
        let rel_s21_q = (fit.q_l - net.qep_modes[1].q_c).abs() / net.qep_modes[1].q_c;
        assert!(rel_s21_f < 1.0e-4, "S21 fit f_r err = {rel_s21_f:e}");
        assert!(
            rel_s21_q < 2.0e-3,
            "S21 fit Q_l ({}) vs QEP Q ({}): err = {rel_s21_q:e}",
            fit.q_l,
            net.qep_modes[1].q_c
        );

        // 3. Touchstone v1.1 .s3p formatting check
        let snp = net.touchstone_snp.as_ref().unwrap();
        assert!(snp.contains("3-port"));
        assert!(snp.contains("# Hz S DB R 50.000000"));
        let data_lines: Vec<&str> = snp.lines().filter(|l| !l.starts_with('!') && !l.starts_with('#')).collect();
        // 3-port .s3p emits 3 lines per frequency point (one row per port)
        assert_eq!(data_lines.len(), n_freqs * 3);

        // 4. FR-22 cross-check: bare `kappa_cav_Hz` equals exact sum of dressed QEP linewidths (trace invariance)
        //    and agrees with dressed cavity linewidth within dispersive hybridization `(g/Delta)^2 ~ 0.7%`!
        let ham_cb =
            hamiltonian_with_params(&res, &json!({ "basis": "craig_bampton", "port_trunc": 8, "fock_trunc": [5] }))
                .unwrap();
        let sum_qep_kappa = net.qep_modes[0].kappa_hz + net.qep_modes[1].kappa_hz;
        let rel_trace = (ham_cb.kappa_cav_hz[0] - sum_qep_kappa).abs() / ham_cb.kappa_cav_hz[0];
        assert!(
            rel_trace < 1.0e-5,
            "trace invariance mismatch: bare={} vs sum_qep={}",
            ham_cb.kappa_cav_hz[0],
            sum_qep_kappa
        );
        let rel_kcav = (ham_cb.kappa_cav_hz[0] - net.qep_modes[1].kappa_hz).abs() / net.qep_modes[1].kappa_hz;
        assert!(
            rel_kcav < 1.0e-2,
            "kappa_cav_Hz ({}) vs QEP ({}) rel = {rel_kcav:e}",
            ham_cb.kappa_cav_hz[0],
            net.qep_modes[1].kappa_hz
        );

        // Note: ham_cb evaluates Purcell T1 at the anharmonic f01 (~4.79 GHz vs harmonic 5.06 GHz); check harmonic limit E_J -> large or compare with exact Schur at f01
        let ej_harm = 120.0e9;
        let ham_harm = hamiltonian_with_params(
            &res,
            &json!({ "basis": "craig_bampton", "port_trunc": 8, "fock_trunc": [5], "ej_hz_override": { "Q1_JJ": ej_harm } }),
        )
        .unwrap();
        let freqs_hi: Vec<f64> = (0..301).map(|k| 6.0e9 + (16.0e9 - 6.0e9) * (k as f64) / 300.0).collect();
        let net_harm = network_with_params(
            &res,
            &json!({
                "active_ports": ["Q1_JJ"],
                "freqs_hz": freqs_hi,
                "ej_hz_override": { "Q1_JJ": ej_harm }
            }),
        )
        .unwrap();
        let bbq_qubit = net_harm.bbq_modes.iter().max_by(|a, b| a.f_m_hz.partial_cmp(&b.f_m_hz).unwrap()).unwrap();
        let rel_t1 = (ham_harm.t1_purcell_s[0] - bbq_qubit.t1_purcell_s).abs() / bbq_qubit.t1_purcell_s;
        assert!(
            rel_t1 < 0.03,
            "Hamiltonian t1_purcell_s ({:e}) vs Schur BBQ ({:e}): rel = {rel_t1:.4}",
            ham_harm.t1_purcell_s[0],
            bbq_qubit.t1_purcell_s
        );
    }

    #[test]
    fn taubin_hanger_and_reflection_circle_fits_recover_exact_tilted_resonator_parameters() {
        // Synthetic tilted hanger notch: f_r = 6.5 GHz, Q_i = 200_000, |Q_c| = 25_000, phi_0 = 0.22 rad
        let f_r = 6.5e9_f64;
        let q_i = 200_000.0_f64;
        let qc_abs = 25_000.0_f64;
        let phi_0 = 0.22_f64;
        let inv_ql = (1.0 / q_i) + (phi_0.cos() / qc_abs);
        let q_l = 1.0 / inv_ql;

        let n_pts = 81usize;
        let span = 6.0 * (f_r / q_l);
        let freqs_hz: Vec<f64> =
            (0..n_pts).map(|k| (f_r - 0.5 * span) + span * (k as f64) / ((n_pts - 1) as f64)).collect();

        let mut s_matrix = Vec::with_capacity(n_pts);
        let mut z_matrix = Vec::with_capacity(n_pts);
        let mut y_matrix = Vec::with_capacity(n_pts);
        let mut z0_ohm = Vec::with_capacity(n_pts);

        for &f in &freqs_hz {
            let denom = C64::new(1.0, 2.0 * q_l * (f - f_r) / f_r);
            let num = C64::new(phi_0.cos(), phi_0.sin()).scale(q_l / qc_abs);
            let s21 = C64::ONE - num / denom;
            let s11 = -(num / denom);
            let mut s_mat = Dense::<C64>::zeros(2, 2);
            s_mat[(0, 0)] = s11;
            s_mat[(1, 1)] = s11;
            s_mat[(1, 0)] = s21;
            s_mat[(0, 1)] = s21;
            // Z = 50 (I + S)(I - S)^-1
            let i_minus_s = Dense::from_fn(2, 2, |i, j| (if i == j { C64::ONE } else { C64::ZERO }) - s_mat[(i, j)]);
            let i_plus_s = Dense::from_fn(2, 2, |i, j| (if i == j { C64::ONE } else { C64::ZERO }) + s_mat[(i, j)]);
            let z_mat = i_plus_s.matmul(&invert_complex_matrix(&i_minus_s).unwrap());
            let z_mat = Dense::from_fn(2, 2, |i, j| z_mat[(i, j)].scale(50.0));
            let y_mat = invert_complex_matrix(&z_mat).unwrap();

            s_matrix.push(dense_to_pairs(&s_mat));
            z_matrix.push(dense_to_pairs(&z_mat));
            y_matrix.push(dense_to_pairs(&y_mat));
            z0_ohm.push(vec![[50.0, 0.0], [50.0, 0.0]]);
        }

        let drv = DrivenPortData {
            freqs_hz,
            ports: vec!["in".into(), "out".into()],
            z0_ohm,
            s_matrix,
            z_matrix,
            y_matrix,
            hdm_solves: 3,
            rom_dim: 6,
            anchor_freqs_hz: vec![f_r],
            max_residual: 1e-9,
        };
        let res = SolveResult { scalars: vec![drv.scalar()], ..Default::default() };

        let rep = network_with_params(
            &res,
            &json!({
                "s21_ports": ["in", "out"],
                "resonator_branch": "hanger",
                "touchstone_format": "RI"
            }),
        )
        .unwrap();

        let fit = rep.s21_fit.unwrap();
        assert!((fit.f_r_hz - f_r).abs() / f_r < 1.0e-10, "f_r err: {}", fit.f_r_hz - f_r);
        assert!((fit.q_l - q_l).abs() / q_l < 1.0e-8, "q_l got {} want {}", fit.q_l, q_l);
        assert!((fit.q_i - q_i).abs() / q_i < 1.0e-6, "q_i got {} want {}", fit.q_i, q_i);
        assert!((fit.phi_0_rad - phi_0).abs() < 1.0e-8, "phi_0 got {} want {}", fit.phi_0_rad, phi_0);
        assert!(fit.circle_fit_rmse < 1.0e-12, "noiseless circle_fit_rmse = {:e}", fit.circle_fit_rmse);
        assert!(fit.phase_fit_rmse_rad < 1.0e-10, "noiseless phase_fit_rmse_rad = {:e}", fit.phase_fit_rmse_rad);
        assert!(fit.f_r_sigma_hz.unwrap() < 1.0e-2 * (f_r / q_l));
        assert!(rep.touchstone_snp.unwrap().contains("# Hz S RI R 50.000000"));
    }

    #[test]
    fn taubin_fit_diagnostics_calibrate_1sigma_uncertainties_across_branches_and_bbq_foster_residuals() {
        // 1. Monte Carlo calibration on noisy tilted hanger S21 trace (isotropic complex noise sigma_s = 2e-3)
        let f_r = 6.5e9_f64;
        let q_i = 120_000.0_f64;
        let qc_abs = 20_000.0_f64;
        let phi_0 = 0.18_f64;
        let q_l = 1.0 / ((1.0 / q_i) + (phi_0.cos() / qc_abs));
        let n_pts = 81usize;
        let span = 6.0 * (f_r / q_l);
        let freqs_hz: Vec<f64> =
            (0..n_pts).map(|k| (f_r - 0.5 * span) + span * (k as f64) / ((n_pts - 1) as f64)).collect();
        let sigma_s = 2.0e-3_f64;

        // Deterministic SplitMix64 + Box-Muller normal generator
        let mut seed = 0x9E37_79B9_7F4A_7C15_u64;
        let mut next_u01 = || -> f64 {
            seed = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = seed;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^= z >> 31;
            ((z >> 11) as f64 + 0.5) * (1.0 / ((1u64 << 53) as f64))
        };
        let mut next_gauss = || -> [f64; 2] {
            let u1 = next_u01().max(1.0e-15);
            let u2 = next_u01();
            let r = (-2.0 * u1.ln()).sqrt();
            let th = 2.0 * PI * u2;
            [sigma_s * r * th.cos(), sigma_s * r * th.sin()]
        };

        let exact_hanger: Vec<C64> = freqs_hz
            .iter()
            .map(|&f| {
                let denom = C64::new(1.0, 2.0 * q_l * (f - f_r) / f_r);
                let num = C64::new(phi_0.cos(), phi_0.sin()).scale(q_l / qc_abs);
                C64::ONE - num / denom
            })
            .collect();

        let n_trials = 64usize;
        let mut fr_vals = Vec::with_capacity(n_trials);
        let mut ql_vals = Vec::with_capacity(n_trials);
        let mut qc_vals = Vec::with_capacity(n_trials);
        let mut qi_vals = Vec::with_capacity(n_trials);
        let mut rep_sig_fr = 0.0;
        let mut rep_sig_ql = 0.0;
        let mut rep_sig_qc = 0.0;
        let mut rep_sig_qi = 0.0;

        for t in 0..n_trials {
            let noisy: Vec<[f64; 2]> = exact_hanger
                .iter()
                .map(|z| {
                    let g = next_gauss();
                    [z.re + g[0], z.im + g[1]]
                })
                .collect();
            let fit = fit_s21_circle(["in".into(), "out".into()], ResonatorBranch::Hanger, &freqs_hz, &noisy).unwrap();
            assert!(fit.circle_fit_rmse > 0.5 * sigma_s && fit.circle_fit_rmse < 2.0 * sigma_s);
            assert!(fit.phase_fit_rmse_rad > 0.0 && fit.phase_fit_rmse_rad.is_finite());
            fr_vals.push(fit.f_r_hz);
            ql_vals.push(fit.q_l);
            qc_vals.push(fit.q_c);
            qi_vals.push(fit.q_i);
            rep_sig_fr += fit.f_r_sigma_hz.unwrap();
            rep_sig_ql += fit.q_l_sigma.unwrap();
            rep_sig_qc += fit.q_c_sigma.unwrap();
            rep_sig_qi += fit.q_i_sigma.unwrap();
            if t == 0 {
                let j = fit.to_json();
                assert!(j["circle_fit_rmse"].as_f64().unwrap() > 0.0);
                assert!(j["phase_fit_rmse_rad"].as_f64().unwrap() > 0.0);
                assert!(j["f_r_sigma_Hz"].as_f64().unwrap() > 0.0);
                assert!(j["q_l_sigma"].as_f64().unwrap() > 0.0);
                assert!(j["q_c_sigma"].as_f64().unwrap() > 0.0);
                assert!(j["q_i_sigma"].as_f64().unwrap() > 0.0);
            }
        }
        let sample_std = |xs: &[f64]| -> f64 {
            let m = xs.iter().sum::<f64>() / xs.len() as f64;
            (xs.iter().map(|&x| (x - m) * (x - m)).sum::<f64>() / ((xs.len() - 1) as f64)).sqrt()
        };
        let nf = n_trials as f64;
        for (name, emp, pred) in [
            ("f_r", sample_std(&fr_vals), rep_sig_fr / nf),
            ("q_l", sample_std(&ql_vals), rep_sig_ql / nf),
            ("q_c", sample_std(&qc_vals), rep_sig_qc / nf),
            ("q_i", sample_std(&qi_vals), rep_sig_qi / nf),
        ] {
            let ratio = pred / emp;
            assert!(
                ratio > 0.5 && ratio < 2.0,
                "1-sigma calibration mismatch for {name}: predicted={pred:e}, empirical={emp:e}, ratio={ratio:.2}"
            );
        }

        // 2. Reflection & transmission branches + lossless (Q_i = inf -> q_i_sigma = None)
        let refl_lossless: Vec<[f64; 2]> = freqs_hz
            .iter()
            .map(|&f| {
                let denom = C64::new(1.0, 2.0 * qc_abs * (f - f_r) / f_r);
                let s11 = C64::ONE - C64::new(2.0, 0.0) / denom;
                [s11.re, s11.im]
            })
            .collect();
        let fit_refl =
            fit_s21_circle(["p1".into(), "p1".into()], ResonatorBranch::Reflection, &freqs_hz, &refl_lossless).unwrap();
        assert!(fit_refl.q_i.is_infinite());
        assert!(fit_refl.q_i_sigma.is_none());
        assert!(fit_refl.to_json().get("q_i_sigma").is_none());
        assert!(fit_refl.q_c_sigma.unwrap() < 1.0e-4 * qc_abs);

        let trans_trace: Vec<[f64; 2]> = freqs_hz
            .iter()
            .map(|&f| {
                let denom = C64::new(1.0, 2.0 * q_l * (f - f_r) / f_r);
                let s21 = C64::new(q_l / qc_abs, 0.0) / denom;
                let g = next_gauss();
                [s21.re + g[0], s21.im + g[1]]
            })
            .collect();
        let fit_tr =
            fit_s21_circle(["p1".into(), "p2".into()], ResonatorBranch::Transmission, &freqs_hz, &trans_trace).unwrap();
        assert!(fit_tr.q_c_sigma.unwrap() > 0.0 && fit_tr.q_i_sigma.unwrap() > 0.0);

        // 3. Foster-zero residuals in BBQ on a CircuitRom
        let l_r = 1.0 / ((2.0 * PI * 6.5e9).powi(2) * 50.0e-15);
        let mut rom = CircuitRom {
            ports: vec![
                RomPort {
                    name: "jj".into(),
                    kind: "lumped_jj".into(),
                    l_j_h: Some(10.0e-9),
                    e_j_hz: None,
                    c_j_f: 0.0,
                    e_l_hz: None,
                    phi_ext_rad: 0.0,
                    n_g: 0.0,
                    squid_asymmetry: None,
                    z0_ohm: None,
                    direction: [1.0, 0.0, 0.0],
                    formulation: "rank1".into(),
                    dc_shunted: None,
                },
                RomPort {
                    name: "ro".into(),
                    kind: "lumped_port".into(),
                    l_j_h: None,
                    e_j_hz: None,
                    c_j_f: 0.0,
                    e_l_hz: None,
                    phi_ext_rad: 0.0,
                    n_g: 0.0,
                    squid_asymmetry: None,
                    z0_ohm: Some(50.0),
                    direction: [1.0, 0.0, 0.0],
                    formulation: "rank1".into(),
                    dc_shunted: None,
                },
            ],
            r_static: 0,
            r_dyn: 2,
            k_r: vec![vec![0.0, 0.0], vec![0.0, MU0 / l_r]],
            c_r: vec![],
            m_r: vec![vec![70.0e-15 / EPS0, -2.0e-15 / EPS0], vec![-2.0e-15 / EPS0, 52.0e-15 / EPS0]],
            b_r: vec![vec![1.0, 0.0], vec![0.0, 0.02]],
            c_port_f: vec![],
            modes: vec![],
        };
        rom.modes = crate::epr::project_rom_modes(&rom, &rom.ports).unwrap();
        let res_rom = SolveResult { scalars: vec![rom.scalar()], ..Default::default() };
        let net_rom = network_with_params(&res_rom, &json!({ "active_ports": ["jj"] })).unwrap();
        assert!(!net_rom.bbq_modes.is_empty());
        assert!(
            net_rom.max_foster_zero_residual_s.unwrap() < 1.0e-12,
            "max_foster_zero_residual_s = {:e}, modes = {:?}",
            net_rom.max_foster_zero_residual_s.unwrap(),
            net_rom.bbq_modes
        );
        for bm in &net_rom.bbq_modes {
            assert!(bm.foster_zero_residual_s < 1.0e-12, "Foster residual {:e}", bm.foster_zero_residual_s);
            assert!(bm.foster_zero_rel_residual < 1.0e-12, "rel residual {:e}", bm.foster_zero_rel_residual);
            let bj = bm.to_json();
            assert!(bj.get("foster_zero_residual_S").is_some());
            assert!(bj.get("foster_zero_rel_residual").is_some());
        }
        assert!(net_rom.to_json().get("max_foster_zero_residual_S").is_some());
    }

    #[test]
    fn terminations_short_open_and_singular_matrix_inversion_behave_correctly() {
        let p_short = NetworkParams::from_json(&json!({ "terminations_ohm": { "p2": "short" } })).unwrap();
        assert_eq!(p_short.terminations_ohm["p2"], 0.0);
        let p_zero = NetworkParams::from_json(&json!({ "terminations_ohm": { "p2": 0.0 } })).unwrap();
        assert_eq!(p_zero.terminations_ohm["p2"], 0.0);
        let p_open = NetworkParams::from_json(&json!({ "terminations_ohm": { "p2": "open" } })).unwrap();
        assert!(p_open.terminations_ohm["p2"].is_infinite());
        assert!(NetworkParams::from_json(&json!({ "terminations_ohm": { "p2": -5.0 } })).is_err());
        assert!(NetworkParams::from_json(&json!({ "terminations_ohm": { "p2": "invalid" } })).is_err());

        // 2-port purely inductive tee/series admittance: Y = [[1/(iwL), -1/(iwL)], [-1/(iwL), 1/(iwL)]]
        // Wait: test Y = [[y_11, y_12], [y_12, y_22]] with Z invertible:
        // Y_aa - Y_at (Y_tt + Y_L)^{-1} Y_ta: for short (Z_L=0), Y_red = Y_11; for open (Z_L=inf), Y_red = Y_11 - Y_12^2 / Y_22
        let y_mat = Dense::from_fn(2, 2, |i, j| match (i, j) {
            (0, 0) => C64::new(0.0, 2.0),
            (1, 1) => C64::new(0.0, 4.0),
            _ => C64::new(0.0, 1.0),
        });
        let z_mat = invert_complex_matrix(&y_mat).unwrap();
        let y_short = schur_reduced_admittance(&y_mat, &z_mat, true, &[0], &[1], &[0.0]).unwrap();
        assert!((y_short[(0, 0)] - C64::new(0.0, 2.0)).norm() < 1e-12);
        let y_open = schur_reduced_admittance(&y_mat, &z_mat, true, &[0], &[1], &[f64::INFINITY]).unwrap();
        // Y_11 - Y_12^2 / Y_22 = 2i - (i)^2 / (4i) = 2i - 0.25i = 1.75i
        assert!((y_open[(0, 0)] - C64::new(0.0, 1.75)).norm() < 1e-12);

        // Singular zero matrix must return Err instead of silently returning zeros
        let zero = Dense::<C64>::zeros(2, 2);
        assert!(invert_complex_matrix(&zero).is_err());
    }

    #[test]
    fn wigner_smith_delay_line_and_coarse_phase_warning() {
        let tau = 2.5e-9_f64;
        let freqs = vec![5.0e9, 5.002e9, 5.005e9, 5.007e9, 5.01e9];
        let s_matrix: Vec<Vec<Vec<[f64; 2]>>> = freqs
            .iter()
            .map(|&f| {
                let phase = -2.0 * PI * f * tau;
                let s = C64::new(phase.cos(), phase.sin());
                vec![vec![[s.re, s.im]]]
            })
            .collect();
        let dpd = DrivenPortData {
            freqs_hz: freqs.clone(),
            ports: vec!["p0".into()],
            z0_ohm: vec![vec![[50.0, 0.0]]; freqs.len()],
            s_matrix,
            z_matrix: vec![vec![vec![[50.0, 0.0]]]; freqs.len()],
            y_matrix: vec![vec![vec![[0.02, 0.0]]]; freqs.len()],
            hdm_solves: freqs.len(),
            rom_dim: 0,
            anchor_freqs_hz: Vec::new(),
            max_residual: 0.0,
        };
        let res = SolveResult { scalars: vec![dpd.scalar()], ..Default::default() };

        let rep = network_with_params(&res, &json!({ "wigner_smith": true })).unwrap();
        let ws = rep.wigner_smith.as_ref().expect("wigner_smith report must be populated");
        assert_eq!(ws.derivative_method, "lagrange_2nd_order_fd");
        assert!(ws.phase_jump_warning.is_none());
        assert!(
            ws.max_non_hermiticity_defect < 5.0e-3,
            "FD non-Hermiticity defect = {:.3e}",
            ws.max_non_hermiticity_defect
        );
        // Positive delay +tau proves +j S^H dS/domega under exp(+j omega t) phasor
        for &tr in &ws.trace_s {
            assert!((tr - tau).abs() / tau < 5.0e-3, "delay={tr:.6e} vs tau={tau:.6e}");
        }
        assert!(ws.unitarity_defects.iter().all(|&d| d < 1.0e-12));

        // Coarse grid with > pi/4 jump must emit phase_jump_warning
        let coarse_freqs = vec![1.0e9, 1.1e9, 1.2e9];
        let s_coarse: Vec<Vec<Vec<[f64; 2]>>> = coarse_freqs
            .iter()
            .map(|&f| {
                let ph = -2.0 * PI * f * tau;
                vec![vec![[ph.cos(), ph.sin()]]]
            })
            .collect();
        let dpd_coarse = DrivenPortData {
            freqs_hz: coarse_freqs.clone(),
            ports: vec!["p0".into()],
            z0_ohm: vec![vec![[50.0, 0.0]]; coarse_freqs.len()],
            s_matrix: s_coarse,
            z_matrix: vec![vec![vec![[50.0, 0.0]]]; coarse_freqs.len()],
            y_matrix: vec![vec![vec![[0.02, 0.0]]]; coarse_freqs.len()],
            hdm_solves: 3,
            rom_dim: 0,
            anchor_freqs_hz: Vec::new(),
            max_residual: 0.0,
        };
        let res_c = SolveResult { scalars: vec![dpd_coarse.scalar()], ..Default::default() };
        let rep_c = network_with_params(&res_c, &json!({ "wigner_smith": true })).unwrap();
        assert!(rep_c.wigner_smith.as_ref().unwrap().phase_jump_warning.is_some());
    }

    #[test]
    fn wigner_smith_fabry_perot_and_rom_analytic_match_and_bode_fano_runs() {
        // 2-port symmetric lossless resonator under e^{+j omega t}:
        // S_11 = S_22 = j*(w-w0)/(k/2 + j*(w-w0)), S_12 = S_21 = (k/2)/(k/2 + j*(w-w0))
        // At w = w0, Q_WS = (2/k) * [[1, -1], [-1, 1]], eigenvalues [0, 4*Q/w0]
        let f0 = 6.0e9_f64;
        let q_f = 500.0_f64;
        let w0 = 2.0 * PI * f0;
        let kappa = w0 / q_f;
        let half_k = 0.5 * kappa;
        let freqs = vec![f0 - 1.0e5, f0, f0 + 1.0e5];
        let mut s_matrix = Vec::new();
        for &f in &freqs {
            let d = 2.0 * PI * f - w0;
            let den = C64::new(half_k, d);
            let r = C64::new(0.0, d) / den;
            let t = C64::new(half_k, 0.0) / den;
            s_matrix.push(vec![vec![[r.re, r.im], [t.re, t.im]], vec![[t.re, t.im], [r.re, r.im]]]);
        }
        let dpd = DrivenPortData {
            freqs_hz: freqs.clone(),
            ports: vec!["p0".into(), "p1".into()],
            z0_ohm: vec![vec![[50.0, 0.0], [50.0, 0.0]]; freqs.len()],
            s_matrix,
            z_matrix: vec![vec![vec![[50.0, 0.0]; 2]; 2]; freqs.len()],
            y_matrix: vec![vec![vec![[0.02, 0.0]; 2]; 2]; freqs.len()],
            hdm_solves: 3,
            rom_dim: 0,
            anchor_freqs_hz: Vec::new(),
            max_residual: 0.0,
        };
        let res = SolveResult { scalars: vec![dpd.scalar()], ..Default::default() };
        let rep = network_with_params(
            &res,
            &json!({
                "wigner_smith": true,
                "bode_fano": { "center_freq_hz": f0, "bandwidth_hz": 200.0e6, "load_r_ohm": 50.0, "load_c_f": 100.0e-15 }
            }),
        )
        .unwrap();
        let ws = rep.wigner_smith.as_ref().unwrap();
        assert!(
            ws.max_non_hermiticity_defect < 5.0e-3,
            "FD Fabry-Perot non-Hermiticity defect = {:.3e}",
            ws.max_non_hermiticity_defect
        );
        let expected_peak = 4.0 * q_f / w0;
        let mid_eigs = &ws.eigen_delays_s[1];
        assert!(mid_eigs[0].abs() < 1.0e-4 * expected_peak, "antisymmetric channel delay={:.3e}", mid_eigs[0]);
        assert!((mid_eigs[1] - expected_peak).abs() / expected_peak < 1.0e-3);
        assert!((ws.trace_s[1] - expected_peak).abs() / expected_peak < 1.0e-3);
        assert!(rep.bode_fano.is_some());

        // Analytic CircuitRom dS/domega matches central FD on a lossless full-rank 2-port, 2-mode cavity
        let w_m1 = 2.0 * PI * 6.2e9;
        let w_m2 = 2.0 * PI * 6.8e9;
        let rom = CircuitRom {
            ports: vec![
                RomPort {
                    name: "p0".into(),
                    kind: "waveport".into(),
                    l_j_h: None,
                    e_j_hz: None,
                    c_j_f: 0.0,
                    e_l_hz: None,
                    phi_ext_rad: 0.0,
                    n_g: 0.0,
                    squid_asymmetry: None,
                    z0_ohm: Some(50.0),
                    direction: [0.0, 0.0, 1.0],
                    formulation: "rank1".into(),
                    dc_shunted: None,
                },
                RomPort {
                    name: "p1".into(),
                    kind: "waveport".into(),
                    l_j_h: None,
                    e_j_hz: None,
                    c_j_f: 0.0,
                    e_l_hz: None,
                    phi_ext_rad: 0.0,
                    n_g: 0.0,
                    squid_asymmetry: None,
                    z0_ohm: Some(50.0),
                    direction: [0.0, 0.0, 1.0],
                    formulation: "rank1".into(),
                    dc_shunted: None,
                },
            ],
            r_static: 0,
            r_dyn: 2,
            k_r: vec![vec![w_m1 * w_m1 * MU0, 0.0], vec![0.0, w_m2 * w_m2 * MU0]],
            c_r: Vec::new(),
            m_r: vec![vec![1.0 / EPS0, 0.0], vec![0.0, 1.0 / EPS0]],
            b_r: vec![
                vec![1.0 / (50.0e-15_f64).sqrt(), 0.25 / (60.0e-15_f64).sqrt()],
                vec![-0.25 / (50.0e-15_f64).sqrt(), 1.0 / (60.0e-15_f64).sqrt()],
            ],
            c_port_f: vec![vec![50.0e-15, 0.0], vec![0.0, 60.0e-15]],
            modes: vec![
                nyx_physics::ModeEnergyRow {
                    freq_hz: 6.2e9,
                    q_factor: None,
                    u_elec_j: 1.0,
                    u_mag_vol_j: 1.0,
                    u_kin_ibc_j: 0.0,
                    u_ind_jj_j: Vec::new(),
                    v_mj: Vec::new(),
                    i_mj: Vec::new(),
                },
                nyx_physics::ModeEnergyRow {
                    freq_hz: 6.8e9,
                    q_factor: None,
                    u_elec_j: 1.0,
                    u_mag_vol_j: 1.0,
                    u_kin_ibc_j: 0.0,
                    u_ind_jj_j: Vec::new(),
                    v_mj: Vec::new(),
                    i_mj: Vec::new(),
                },
            ],
        };
        let rom_res = SolveResult { scalars: vec![rom.scalar()], ..Default::default() };
        let probe_fs = vec![6.48e9, 6.49e9, 6.51e9];
        let rep_rom =
            network_with_params(&rom_res, &json!({ "freqs_hz": probe_fs, "wigner_smith": true, "bode_fano": true }))
                .unwrap();
        let ws_rom = rep_rom.wigner_smith.as_ref().unwrap();
        assert_eq!(ws_rom.derivative_method, "analytic_rom");
        assert!(ws_rom.max_non_hermiticity_defect < 1.0e-12);
        assert!(ws_rom.unitarity_defects.iter().all(|&d| d < 1.0e-12));
        assert!(rep_rom.bode_fano.as_ref().unwrap().herglotz.is_some());

        // Compare analytic vs central FD at f = 6.49e9 Hz
        let (rports, _) = resolve_ports_with_overrides(&rom.ports, &Value::Null).unwrap();
        let (_, c_int, _) = assemble_rom_damping(&rom, &rports, None);
        let (k_tot, m_tot) = assemble_rom_km(&rom, &rports);
        let omega = 2.0 * PI * 6.49e9;
        let dw = 2.0 * PI * 1.0e5;
        let z0s = vec![50.0, 50.0];
        let (zm, _, dz_opt) = eval_rom_zy_core(&rom, &k_tot, &m_tot, &c_int, omega, true).unwrap();
        let (_, zn_inv) = z_to_s_with_inv(&zm, &z0s).unwrap();
        let ds_an = ds_domega_from_dz(&dz_opt.unwrap(), &z0s, &zn_inv);
        let (zp, _) = eval_rom_zy_at_omega(&rom, &k_tot, &m_tot, &c_int, omega + dw).unwrap();
        let (zn, _) = eval_rom_zy_at_omega(&rom, &k_tot, &m_tot, &c_int, omega - dw).unwrap();
        let sp = z_to_s_matrix(&zp, &z0s).unwrap();
        let sn = z_to_s_matrix(&zn, &z0s).unwrap();
        let mut diff_sq = 0.0_f64;
        let mut ref_sq = 0.0_f64;
        for i in 0..2 {
            for j in 0..2 {
                let ds_fd = (sp[(i, j)] - sn[(i, j)]).scale(0.5 / dw);
                diff_sq += (ds_an[(i, j)] - ds_fd).norm_sqr();
                ref_sq += ds_an[(i, j)].norm_sqr();
            }
        }
        let rel_ds = diff_sq.sqrt() / ref_sq.sqrt();
        assert!(rel_ds < 1.0e-6, "analytic vs central FD rel err = {rel_ds:.3e}");
    }

    #[test]
    fn fr_s9_1_tabulated_and_touchstone_s1p_bbq_extracts_nigg_kerr_and_chi_matrix() {
        // 1. Single-mode transmon tank (C = 80 fF, E_J = 16 GHz, R_loss = 250 kOhm)
        let c_q = 80.0e-15_f64;
        let e_j_hz = 16.0e9_f64;
        let l_j_h = jj_flux_scale() / e_j_hz;
        let r_loss = 250_000.0_f64;
        let f_q = 1.0 / (2.0 * PI * (l_j_h * c_q).sqrt());
        let e_c_hz = E_CHARGE * E_CHARGE / (2.0 * PLANCK_H * c_q);
        let freqs1: Vec<f64> = (0..401).map(|k| 0.85 * f_q + 0.30 * f_q * (k as f64) / 400.0).collect();
        let mut y1_re = Vec::with_capacity(freqs1.len());
        let mut y1_im = Vec::with_capacity(freqs1.len());
        for &f in &freqs1 {
            let w = 2.0 * PI * f;
            y1_re.push(1.0 / r_loss);
            y1_im.push(w * c_q - 1.0 / (w * l_j_h));
        }

        let bbq1 = bbq_from_tabulated_admittance(&freqs1, &y1_re, &y1_im, Some(e_j_hz), None, Some("JJ1")).unwrap();
        assert_eq!(bbq1.f_m_hz.len(), 1);
        assert!((bbq1.f_m_hz[0] / f_q - 1.0).abs() < 1.0e-6);
        assert!((bbq1.c_sigma_f[0] / c_q - 1.0).abs() < 1.0e-5);
        assert!((bbq1.l_eff_h[0] / l_j_h - 1.0).abs() < 1.0e-5);
        assert!((bbq1.alpha_hz[0] + e_c_hz).abs() / e_c_hz < 1.0e-4, "alpha={} vs -E_C={}", bbq1.alpha_hz[0], -e_c_hz);
        assert!((bbq1.nu_hz[0] - (f_q - e_c_hz)).abs() / f_q < 1.0e-4);

        // 2. Two-mode Foster system (transmon C_q = 75 fF, E_J = 15 GHz coupled by C_g = 4 fF to resonator f_r = 7.0 GHz)
        let c_q2 = 75.0e-15_f64;
        let c_r2 = 50.0e-15_f64;
        let c_g2 = 4.0e-15_f64;
        let e_j2 = 15.0e9_f64;
        let l_j2 = jj_flux_scale() / e_j2;
        let f_r2 = 7.0e9_f64;
        let w_r2 = 2.0 * PI * f_r2;
        let c_qq = c_q2 + c_g2;
        let c_rr = c_r2 + c_g2;
        let l_r2 = 1.0 / (w_r2 * w_r2 * c_rr);
        let g_r_loss = 2.0e-7_f64;

        let mut freqs2: Vec<f64> = (0..601).map(|k| 4.0e9 + 4.0e9 * (k as f64) / 600.0).collect();
        for k in 0..201 {
            freqs2.push(6.95e9 + 0.15e9 * (k as f64) / 200.0);
        }
        freqs2.sort_by(|a, b| a.total_cmp(b));
        freqs2.dedup_by(|a, b| (*a - *b).abs() < 1.0);

        let z0_ts = 50.0_f64;
        let mut s1p = String::from("! Two-mode qubit + resonator .s1p\n# GHz S MA R 50.0\n");
        let mut y2_re = Vec::with_capacity(freqs2.len());
        let mut y2_im = Vec::with_capacity(freqs2.len());
        for &f in &freqs2 {
            let w = 2.0 * PI * f;
            let y_res = C64::new(g_r_loss, w * c_rr - 1.0 / (w * l_r2));
            let y_c = C64::new(0.0, w * c_g2);
            let y_tot = C64::new(0.0, w * c_qq - 1.0 / (w * l_j2)) - (y_c * y_c) / y_res;
            y2_re.push(y_tot.re);
            y2_im.push(y_tot.im);
            let z0y = y_tot.scale(z0_ts);
            let s11 = (C64::ONE - z0y) / (C64::ONE + z0y);
            let mag = s11.norm();
            let ang = s11.im.atan2(s11.re).to_degrees();
            let _ = writeln!(s1p, "{:.9} {:.12e} {:.9}", f * 1.0e-9, mag, ang);
        }

        let bbq_tab = bbq_from_tabulated_admittance(&freqs2, &y2_re, &y2_im, None, Some(l_j2), None).unwrap();
        let rep_ts = network_with_params(
            &SolveResult::default(),
            &json!({ "touchstone": s1p, "z0_ohm": z0_ts, "e_j_hz": e_j2, "port_name": "Q_JJ" }),
        )
        .unwrap();
        let rep_tab = network_with_params(
            &SolveResult::default(),
            &json!({ "freqs_hz": freqs2, "y_re": y2_re, "y_im": y2_im, "e_j_hz": e_j2 }),
        )
        .unwrap();

        assert_eq!(bbq_tab.f_m_hz.len(), 2);
        assert_eq!(rep_ts.bbq_modes.len(), 2);
        assert_eq!(rep_tab.bbq_modes.len(), 2);
        for m in 0..2 {
            assert!((rep_ts.bbq_modes[m].f_m_hz - bbq_tab.f_m_hz[m]).abs() / bbq_tab.f_m_hz[m] < 1.0e-7);
            assert!((rep_ts.bbq_modes[m].c_sigma_f - bbq_tab.c_sigma_f[m]).abs() / bbq_tab.c_sigma_f[m] < 1.0e-5);
            assert!((rep_ts.alpha_hz[m] - bbq_tab.alpha_hz[m]).abs() / bbq_tab.alpha_hz[m].abs() < 1.0e-5);
            assert!((rep_tab.nu_hz[m] - bbq_tab.nu_hz[m]).abs() / bbq_tab.nu_hz[m] < 1.0e-7);
        }
        // Negative self-Kerr & cross-Kerr signs matching EPR (-2 sqrt(alpha_0 alpha_1))
        assert!(rep_ts.alpha_hz[0] < -1.0e8 && rep_ts.alpha_hz[1] < 0.0);
        let chi01 = rep_ts.chi_matrix_hz[0][1];
        let want_chi01 = -2.0 * (rep_ts.alpha_hz[0] * rep_ts.alpha_hz[1]).sqrt();
        assert!((chi01 - want_chi01).abs() / want_chi01.abs() < 1.0e-12);
        assert_eq!(rep_ts.chi_matrix_hz[0][0], 0.0);
        assert_eq!(rep_ts.chi_matrix_hz[1][0], chi01);
        let js = rep_ts.to_json();
        assert_eq!(js["chi_matrix_Hz"][0][1].as_f64().unwrap(), chi01);
    }

    fn driven_from_s_list(
        ports: Vec<String>,
        freqs_hz: Vec<f64>,
        z0_ports: Vec<f64>,
        s_list: Vec<Dense<C64>>,
    ) -> DrivenPortData {
        let z0_row: Vec<[f64; 2]> = z0_ports.iter().map(|&z| [z, 0.0]).collect();
        let mut s_mat = Vec::with_capacity(freqs_hz.len());
        let mut z_mat = Vec::with_capacity(freqs_hz.len());
        let mut y_mat = Vec::with_capacity(freqs_hz.len());
        for s in &s_list {
            let (z, y) = s_to_z_and_y(s, &z0_ports).unwrap();
            s_mat.push(dense_to_pairs(s));
            z_mat.push(dense_to_pairs(&z));
            y_mat.push(dense_to_pairs(&y));
        }
        DrivenPortData {
            freqs_hz: freqs_hz.clone(),
            ports,
            z0_ohm: vec![z0_row; freqs_hz.len()],
            s_matrix: s_mat,
            z_matrix: z_mat,
            y_matrix: y_mat,
            hdm_solves: 0,
            rom_dim: 0,
            anchor_freqs_hz: Vec::new(),
            max_residual: 0.0,
        }
    }

    fn dense_diff_frobenius(a: &Dense<C64>, b: &Dense<C64>) -> f64 {
        assert_eq!(a.rows(), b.rows());
        assert_eq!(a.cols(), b.cols());
        Dense::from_fn(a.rows(), a.cols(), |i, j| a[(i, j)] - b[(i, j)]).frobenius()
    }

    fn tline_2port_s(z0_sys: f64, zc: f64, gamma_ell: C64) -> Dense<C64> {
        let ep = (-gamma_ell).exp();
        let e2 = ep * ep;
        let gamma_0 = (zc - z0_sys) / (zc + z0_sys);
        let denom = C64::ONE - C64::new(gamma_0 * gamma_0, 0.0) * e2;
        let s11 = C64::new(gamma_0, 0.0) * (C64::ONE - e2) / denom;
        let s21 = C64::new(1.0 - gamma_0 * gamma_0, 0.0) * ep / denom;
        let mut s = Dense::<C64>::zeros(2, 2);
        s[(0, 0)] = s11;
        s[(0, 1)] = s21;
        s[(1, 0)] = s21;
        s[(1, 1)] = s11;
        s
    }

    fn cascade_2port_s(sa: &Dense<C64>, sb: &Dense<C64>) -> Dense<C64> {
        let ta = s_to_t_2x2(sa).unwrap();
        let tb = s_to_t_2x2(sb).unwrap();
        let mut tc = [[C64::ZERO; 2]; 2];
        for i in 0..2 {
            for j in 0..2 {
                tc[i][j] = ta[i][0] * tb[0][j] + ta[i][1] * tb[1][j];
            }
        }
        t_to_s_2x2(&tc).unwrap()
    }

    #[test]
    fn z_ref_ohm_renormalizes_touchstone_v2_reference_and_frequency_scale() {
        // Symmetric lossy tee network (R_series = 15 + 15 Ohm, G_shunt = 1/120 S) at 50 Ohm
        let freqs = vec![1.0e9, 2.5e9, 5.0e9, 10.0e9];
        let mut s50_list = Vec::with_capacity(freqs.len());
        let mut z_true_list = Vec::with_capacity(freqs.len());
        for &f in &freqs {
            let omega = 2.0 * PI * f;
            let z_s = C64::new(15.0, omega * 0.4e-9);
            let z_p = C64::new(120.0, 0.0) / (C64::ONE + C64::new(0.0, omega * 120.0 * 0.1e-12));
            let mut z = Dense::<C64>::zeros(2, 2);
            z[(0, 0)] = z_s + z_p;
            z[(0, 1)] = z_p;
            z[(1, 0)] = z_p;
            z[(1, 1)] = z_s + z_p;
            s50_list.push(z_to_s_matrix(&z, &[50.0, 50.0]).unwrap());
            z_true_list.push(z);
        }
        let drv = driven_from_s_list(vec!["P1".into(), "P2".into()], freqs.clone(), vec![50.0, 50.0], s50_list);
        let res = SolveResult { scalars: vec![drv.scalar()], ..Default::default() };

        // 1. Scalar z_ref_ohm = 75 Ohm + frequency_scale GHz + v1.1 header comment
        let rep75 = network_with_params(
            &res,
            &json!({
                "z_ref_ohm": 75.0,
                "touchstone_format": "MA",
                "frequency_scale": "GHz",
            }),
        )
        .unwrap();
        assert_eq!(rep75.z0_ohm[0], vec![[75.0, 0.0], [75.0, 0.0]]);
        for (k, z) in z_true_list.iter().enumerate() {
            let want = z_to_s_matrix(z, &[75.0, 75.0]).unwrap();
            let got = pairs_to_dense(&rep75.s_matrix[k]);
            assert!(dense_diff_frobenius(&got, &want) < 1.0e-13);
        }
        let snp75 = rep75.touchstone_snp.as_ref().unwrap();
        assert!(snp75.contains("! Reference impedance: 75.000000 Ohm"));
        assert!(snp75.contains("# GHz S MA R 75.000000"));
        assert!(!snp75.contains("[Version]"));

        // 2. Alias Z_0 = 100 Ohm gives exact same renormalization
        let rep100 = network_with_params(&res, &json!({ "Z_0": 100.0 })).unwrap();
        let want100 = z_to_s_matrix(&z_true_list[1], &[100.0, 100.0]).unwrap();
        assert!(dense_diff_frobenius(&pairs_to_dense(&rep100.s_matrix[1]), &want100) < 1.0e-13);

        // 3. Per-port non-uniform z_ref_ohm = [50, 100] automatically emits Touchstone v2.0 [Reference]
        let rep_nu = network_with_params(
            &res,
            &json!({
                "z_ref_ohm": [50.0, 100.0],
                "touchstone_format": "RI",
                "frequency_scale": "MHz",
                "frequency_multiplier": 1.0e-3,
            }),
        )
        .unwrap();
        let snp_nu = rep_nu.touchstone_snp.as_ref().unwrap();
        assert!(snp_nu.contains("[Version] 2.0"));
        assert!(snp_nu.contains("[Number of Ports] 2"));
        assert!(snp_nu.contains("[Two-Port Data Order] 21_12"));
        assert!(snp_nu.contains("[Number of Frequencies] 4"));
        assert!(snp_nu.contains("[Reference] 50.000000 100.000000"));
        assert!(snp_nu.contains("[Network Data]"));
        assert!(snp_nu.contains("[End]"));
        assert!(snp_nu.contains("# MHz S RI R 50.000000"));
        for (k, z) in z_true_list.iter().enumerate() {
            let want = z_to_s_matrix(z, &[50.0, 100.0]).unwrap();
            let got = pairs_to_dense(&rep_nu.s_matrix[k]);
            assert!(dense_diff_frobenius(&got, &want) < 1.0e-13);
        }

        // Round-trip parse v2.0 file (checking frequency_scale + frequency_multiplier)
        let (np, parsed_f, parsed_s, parsed_r) = parse_touchstone_nport(snp_nu, None).unwrap();
        assert_eq!(np, 2);
        assert_eq!(parsed_r, vec![50.0, 100.0]);
        for k in 0..freqs.len() {
            let expected_scaled_f = freqs[k] * 1.0e-3;
            assert!((parsed_f[k] - expected_scaled_f).abs() / expected_scaled_f < 1.0e-7);
            assert!(dense_diff_frobenius(&parsed_s[k], &pairs_to_dense(&rep_nu.s_matrix[k])) < 1.0e-7);
        }
    }

    #[test]
    fn mixed_mode_transforms_coupled_4port_and_partial_3port() {
        // Synthesize symmetric 4-port channel directly from known differential/common blocks
        let freqs = vec![1.0e9, 2.0e9];
        let sdd_exp = [
            vec![vec![[-0.1, 0.05], [0.85, -0.15]], vec![[0.85, -0.15], [-0.1, 0.05]]],
            vec![vec![[-0.12, 0.08], [0.80, -0.22]], vec![[0.80, -0.22], [-0.12, 0.08]]],
        ];
        let scc_exp = [
            vec![vec![[0.3, -0.1], [0.4, 0.2]], vec![[0.4, 0.2], [0.3, -0.1]]],
            vec![vec![[0.25, -0.15], [0.35, 0.1]], vec![[0.35, 0.1], [0.25, -0.15]]],
        ];
        let sdc_exp = [
            vec![vec![[0.02, -0.01], [-0.03, 0.01]], vec![[0.01, 0.02], [0.02, -0.01]]],
            vec![vec![[0.03, -0.02], [-0.02, 0.01]], vec![[0.01, 0.01], [0.03, -0.02]]],
        ];

        let inv_sqrt2 = std::f64::consts::FRAC_1_SQRT_2;
        let m4 = [
            [inv_sqrt2, -inv_sqrt2, 0.0, 0.0],
            [0.0, 0.0, inv_sqrt2, -inv_sqrt2],
            [inv_sqrt2, inv_sqrt2, 0.0, 0.0],
            [0.0, 0.0, inv_sqrt2, inv_sqrt2],
        ];
        let mut s4_list = Vec::new();
        for k in 0..freqs.len() {
            let mut smm = Dense::<C64>::zeros(4, 4);
            for i in 0..2 {
                for j in 0..2 {
                    smm[(i, j)] = C64::new(sdd_exp[k][i][j][0], sdd_exp[k][i][j][1]);
                    smm[(2 + i, 2 + j)] = C64::new(scc_exp[k][i][j][0], scc_exp[k][i][j][1]);
                    smm[(i, 2 + j)] = C64::new(sdc_exp[k][i][j][0], sdc_exp[k][i][j][1]);
                }
            }
            // Transform back S_se = M^T S_mm M
            let mut s_se = Dense::<C64>::zeros(4, 4);
            for a in 0..4 {
                for b in 0..4 {
                    let mut sum = C64::ZERO;
                    for i in 0..4 {
                        for j in 0..4 {
                            sum += smm[(i, j)].scale(m4[i][a] * m4[j][b]);
                        }
                    }
                    s_se[(a, b)] = sum;
                }
            }
            s4_list.push(s_se);
        }

        let drv4 = driven_from_s_list(
            vec!["P1".into(), "P2".into(), "P3".into(), "P4".into()],
            freqs.clone(),
            vec![50.0; 4],
            s4_list,
        );
        let res4 = SolveResult { scalars: vec![drv4.scalar()], ..Default::default() };
        let rep = network_with_params(
            &res4,
            &json!({
                "mixed_mode": { "pairs": [[1, 2], [3, 4]], "touchstone": true },
                "touchstone_version": "2.0",
                "touchstone_format": "RI",
            }),
        )
        .unwrap();

        let mm = rep.mixed_mode.as_ref().unwrap();
        assert_eq!(mm.diff_z0_ohm, vec![100.0, 100.0]);
        assert_eq!(mm.comm_z0_ohm, vec![25.0, 25.0]);
        assert!(mm.single_ended_ports.is_empty());
        for k in 0..freqs.len() {
            for i in 0..2 {
                for j in 0..2 {
                    assert!((mm.sdd[k][i][j][0] - sdd_exp[k][i][j][0]).abs() < 1.0e-13);
                    assert!((mm.sdd[k][i][j][1] - sdd_exp[k][i][j][1]).abs() < 1.0e-13);
                    assert!((mm.scc[k][i][j][0] - scc_exp[k][i][j][0]).abs() < 1.0e-13);
                    assert!((mm.scc[k][i][j][1] - scc_exp[k][i][j][1]).abs() < 1.0e-13);
                    assert!((mm.sdc[k][i][j][0] - sdc_exp[k][i][j][0]).abs() < 1.0e-13);
                    assert!((mm.scd[k][i][j][0]).abs() < 1.0e-13);
                }
            }
        }
        let ts_sdd = mm.touchstone_sdd.as_ref().unwrap();
        assert!(ts_sdd.contains("[Number of Ports] 2"));
        assert!(ts_sdd.contains("[Reference] 100.000000 100.000000"));
        assert!(mm
            .touchstone_mixed
            .as_ref()
            .unwrap()
            .contains("[Reference] 100.000000 100.000000 25.000000 25.000000"));

        // Partial pair check on 3 ports using named pair [["P1", "P2"]], leaving P3 untouched
        let mut s3 = Dense::<C64>::zeros(3, 3);
        s3[(0, 0)] = C64::new(-0.2, 0.0);
        s3[(1, 1)] = C64::new(-0.2, 0.0);
        s3[(0, 1)] = C64::new(0.1, 0.0);
        s3[(1, 0)] = C64::new(0.1, 0.0);
        s3[(2, 2)] = C64::new(0.45, -0.25);
        s3[(0, 2)] = C64::new(0.15, 0.0);
        s3[(2, 0)] = C64::new(0.15, 0.0);
        s3[(1, 2)] = C64::new(-0.15, 0.0);
        s3[(2, 1)] = C64::new(-0.15, 0.0);
        let drv3 = driven_from_s_list(
            vec!["P1".into(), "P2".into(), "P3".into()],
            vec![1.0e9, 2.0e9],
            vec![50.0; 3],
            vec![s3.clone(), s3],
        );
        let res3 = SolveResult { scalars: vec![drv3.scalar()], ..Default::default() };
        let rep3 = network_with_params(&res3, &json!({ "mixed_mode": { "pairs": [["P1", "P2"]] } })).unwrap();
        let mm3 = rep3.mixed_mode.as_ref().unwrap();
        assert_eq!(mm3.single_ended_ports, vec!["P3"]);
        // S_dd = -0.2 - 0.1 = -0.3, S_cc = -0.2 + 0.1 = -0.1, S_mixed[D1, SE_P3] = (0.15 - (-0.15))/sqrt(2)
        assert!((mm3.sdd[0][0][0][0] - (-0.3)).abs() < 1.0e-13);
        assert!((mm3.scc[0][0][0][0] - (-0.1)).abs() < 1.0e-13);
        assert!((mm3.s_mixed[0][0][2][0] - 0.3 * inv_sqrt2).abs() < 1.0e-13);
        assert!((mm3.s_mixed[0][1][2][0]).abs() < 1.0e-13); // common-to-P3 cancels
        assert!((mm3.s_mixed[0][2][2][0] - 0.45).abs() < 1.0e-13);
    }

    #[test]
    fn include_dc_and_ieee_p370_quality_work_on_passive_rc_network() {
        // 2-port passive causal series-R / shunt-RC lowpass on harmonic df = 0.25 GHz grid (starting at 0.25 GHz)
        let n_f = 40;
        let df = 0.25e9;
        let freqs: Vec<f64> = (1..=n_f).map(|k| (k as f64) * df).collect();
        let z0 = 50.0;
        let r_ser = 25.0;
        let r_shunt = 100.0;
        let c_shunt = 1.5e-12;
        let mut s_list = Vec::with_capacity(n_f);
        for &f in &freqs {
            let omega = 2.0 * PI * f;
            let y_p = C64::new(1.0 / r_shunt, omega * c_shunt);
            let z_p = C64::ONE / y_p;
            let z_ser = C64::new(r_ser, 0.0);
            let mut z = Dense::<C64>::zeros(2, 2);
            z[(0, 0)] = z_ser + z_p;
            z[(0, 1)] = z_p;
            z[(1, 0)] = z_p;
            z[(1, 1)] = z_ser + z_p;
            s_list.push(z_to_s_matrix(&z, &[z0, z0]).unwrap());
        }
        let mut z0_dc = Dense::<C64>::zeros(2, 2);
        let z_p0 = C64::new(r_shunt, 0.0);
        let z_s0 = C64::new(r_ser, 0.0);
        z0_dc[(0, 0)] = z_s0 + z_p0;
        z0_dc[(0, 1)] = z_p0;
        z0_dc[(1, 0)] = z_p0;
        z0_dc[(1, 1)] = z_s0 + z_p0;
        let s_dc_exact = z_to_s_matrix(&z0_dc, &[z0, z0]).unwrap();

        let drv = driven_from_s_list(vec!["in".into(), "out".into()], freqs, vec![z0, z0], s_list);
        let res = SolveResult { scalars: vec![drv.scalar()], ..Default::default() };
        let rep = network_with_params(&res, &json!({ "include_dc": true, "quality": "p370" })).unwrap();

        assert_eq!(rep.freqs_hz.len(), n_f + 1);
        assert_eq!(rep.freqs_hz[0], 0.0);
        let s0_got = pairs_to_dense(&rep.s_matrix[0]);
        for i in 0..2 {
            for j in 0..2 {
                assert!(s0_got[(i, j)].im.abs() < 1.0e-15);
            }
        }
        assert!(dense_diff_frobenius(&s0_got, &s_dc_exact) < 2.0e-3);
        let ts = rep.touchstone_snp.as_ref().unwrap();
        let first_data = ts.lines().find(|l| !l.starts_with('!') && !l.starts_with('#')).unwrap();
        assert!(first_data.starts_with("0.000000000e0"));

        let p370 = rep.p370.as_ref().unwrap();
        assert!(p370.is_harmonic_grid);
        assert!((p370.pqmi_pct - 100.0).abs() < 1.0e-9);
        assert!((p370.rqmi_pct - 100.0).abs() < 1.0e-9);
        assert!(p370.cqmi_pct >= 95.0, "expected CQMi >= 95%, got {}", p370.cqmi_pct);
        assert_eq!(p370.overall_label, "good");
    }

    #[test]
    fn deembed_plane_shifts_2x_thru_and_1x_reflect_recover_dut() {
        let freqs = vec![1.0e9, 3.0e9, 6.0e9, 10.0e9, 15.0e9];
        let z0 = 50.0;

        // Asymmetric, frequency-dependent DUT (including a point near resonance notch)
        let mut s_dut_list = Vec::with_capacity(freqs.len());
        for &f in &freqs {
            let omega = 2.0 * PI * f;
            let mut z = Dense::<C64>::zeros(2, 2);
            z[(0, 0)] = C64::new(35.0, omega * 0.8e-9);
            z[(0, 1)] = C64::new(18.0, -omega * 0.2e-9);
            z[(1, 0)] = C64::new(18.0, -omega * 0.2e-9);
            z[(1, 1)] = C64::new(62.0, omega * 0.3e-9);
            s_dut_list.push(z_to_s_matrix(&z, &[z0, z0]).unwrap());
        }

        // 1. Mismatched lossy fixture (Zc = 65 Ohm, length = 10 mm, eps_eff = 3.6, alpha = 2.0 Np/m)
        let fix_len = 0.010;
        let n_eff = 3.6_f64.sqrt();
        let alpha = 2.0;
        let mut s_thru_list = Vec::with_capacity(freqs.len());
        let mut s_meas_thru_list = Vec::with_capacity(freqs.len());
        for (k, &f) in freqs.iter().enumerate() {
            let omega = 2.0 * PI * f;
            let gamma_ell = C64::new(alpha * fix_len, omega * n_eff * fix_len / C0);
            let s_fix = tline_2port_s(z0, 65.0, gamma_ell);
            let s_2x = cascade_2port_s(&s_fix, &s_fix);
            let s_meas = cascade_2port_s(&cascade_2port_s(&s_fix, &s_dut_list[k]), &s_fix);
            s_thru_list.push(s_2x);
            s_meas_thru_list.push(s_meas);
        }

        let drv_meas = driven_from_s_list(vec!["L".into(), "R".into()], freqs.clone(), vec![z0, z0], s_meas_thru_list);
        let drv_thru =
            driven_from_s_list(vec!["T1".into(), "T2".into()], freqs.clone(), vec![z0, z0], s_thru_list.clone());
        let res_meas = SolveResult { scalars: vec![drv_meas.scalar()], ..Default::default() };

        // 1a. 2x_thru via thru_s2p Touchstone
        let thru_s2p =
            format_touchstone_snp(&["T1".into(), "T2".into()], &freqs, &s_thru_list, z0, TouchstoneFormat::Ri);
        let rep_thru_ts =
            network_with_params(&res_meas, &json!({ "deembed": { "method": "2x_thru", "thru_s2p": thru_s2p } }))
                .unwrap();
        for k in 0..freqs.len() {
            let got = pairs_to_dense(&rep_thru_ts.s_matrix[k]);
            assert!(dense_diff_frobenius(&got, &s_dut_list[k]) < 1.0e-7, "2x_thru TS err at k={k}");
        }

        // 1b. 2x_thru via thru_driven JSON object (exact to machine precision)
        let rep_thru_drv = network_with_params(
            &res_meas,
            &json!({ "deembed": { "method": "2x_thru", "thru_driven": serde_json::to_value(&drv_thru).unwrap() } }),
        )
        .unwrap();
        for k in 0..freqs.len() {
            let got = pairs_to_dense(&rep_thru_drv.s_matrix[k]);
            assert!(dense_diff_frobenius(&got, &s_dut_list[k]) < 1.0e-12, "2x_thru driven err at k={k}");
        }

        // 1c. De-embedding 2x_thru from itself yields ideal [[0, 1], [1, 0]]
        let res_thru = SolveResult { scalars: vec![drv_thru.scalar()], ..Default::default() };
        let rep_self = network_with_params(
            &res_thru,
            &json!({ "deembed": { "method": "2x_thru", "thru_driven": serde_json::to_value(&drv_thru).unwrap() } }),
        )
        .unwrap();
        for k in 0..freqs.len() {
            let got = pairs_to_dense(&rep_self.s_matrix[k]);
            assert!(got[(0, 0)].norm() < 1.0e-13);
            assert!((got[(1, 0)] - C64::ONE).norm() < 1.0e-13);
        }

        // 2. plane_shifts: 50-Ohm matched lossy transmission lines on left (eps_eff=4, 15 mm) and right (delay_s=80 ps)
        let len_l = 0.015;
        let eps_l = 4.0_f64;
        let alpha_l = 1.5;
        let tau_r = 80.0e-12;
        let mut s_meas_ps = Vec::with_capacity(freqs.len());
        for (k, &f) in freqs.iter().enumerate() {
            let omega = 2.0 * PI * f;
            let gl = C64::new(-alpha_l * len_l, -omega * eps_l.sqrt() * len_l / C0).exp();
            let gr = C64::new(0.0, -omega * tau_r).exp();
            let sd = &s_dut_list[k];
            let mut sm = Dense::<C64>::zeros(2, 2);
            sm[(0, 0)] = sd[(0, 0)] * gl * gl;
            sm[(0, 1)] = sd[(0, 1)] * gl * gr;
            sm[(1, 0)] = sd[(1, 0)] * gr * gl;
            sm[(1, 1)] = sd[(1, 1)] * gr * gr;
            s_meas_ps.push(sm);
        }
        let drv_ps = driven_from_s_list(vec!["L".into(), "R".into()], freqs.clone(), vec![z0, z0], s_meas_ps);
        let res_ps = SolveResult { scalars: vec![drv_ps.scalar()], ..Default::default() };
        let rep_ps = network_with_params(
            &res_ps,
            &json!({
                "deembed": {
                    "plane_shifts": [
                        { "port": "L", "length_m": len_l, "eps_eff": eps_l, "alpha_np_per_m": alpha_l },
                        { "port": 2, "delay_s": tau_r }
                    ]
                }
            }),
        )
        .unwrap();
        for k in 0..freqs.len() {
            let got = pairs_to_dense(&rep_ps.s_matrix[k]);
            assert!(dense_diff_frobenius(&got, &s_dut_list[k]) < 1.0e-12);
        }

        // 3. 1x_reflect with short standard across phase > 2*pi
        let mut s_refl_short = Vec::with_capacity(freqs.len());
        let mut s_meas_1x = Vec::with_capacity(freqs.len());
        for (k, &f) in freqs.iter().enumerate() {
            let omega = 2.0 * PI * f;
            let t = C64::new(-0.08, -omega * 90.0e-12).exp();
            let mut sr = Dense::<C64>::zeros(1, 1);
            sr[(0, 0)] = C64::new(-1.0, 0.0) * t * t;
            s_refl_short.push(sr);
            let sd = &s_dut_list[k];
            s_meas_1x.push(Dense::from_fn(2, 2, |i, j| sd[(i, j)] * t * t));
        }
        let reflect_s1p = format_touchstone_snp(&["ref".into()], &freqs, &s_refl_short, z0, TouchstoneFormat::Ri);
        let drv_1x = driven_from_s_list(vec!["P1".into(), "P2".into()], freqs.clone(), vec![z0, z0], s_meas_1x);
        let res_1x = SolveResult { scalars: vec![drv_1x.scalar()], ..Default::default() };
        let rep_1x = network_with_params(
            &res_1x,
            &json!({
                "deembed": {
                    "method": "1x_reflect",
                    "kind": "short",
                    "reflect_s1p": reflect_s1p
                }
            }),
        )
        .unwrap();
        for k in 0..freqs.len() {
            let got = pairs_to_dense(&rep_1x.s_matrix[k]);
            assert!(dense_diff_frobenius(&got, &s_dut_list[k]) < 1.0e-7);
        }
    }
}
