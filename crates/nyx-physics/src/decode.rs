// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Decoding the problem envelope into what a kernel reads: typed parameters with the descriptor defaults, region names resolved to
//! domain numbers (`materials_by_label`), condition selectors resolved to boundary or domain numbers (`resolve_conditions`). Every physics
//! crate uses these, so that the envelope is read the same way in all of them (ADR 41).

use crate::cqed::{TlsInterfaceSpec, TlsInterfaces};
use crate::desc::{Applies, BcDesc, ParamDesc, ParamKind, PropDesc, PropKind};
use crate::error::Error;
use crate::physics::Ctx;
use crate::result::{DiagnosticSeverity, DiagnosticWarning};
use crate::spec::{BcSpec, MaterialAssign, ProblemSpec, PropValue};
use femcore::material::{EoState, MaterialSpec, Source, TempClampInfo};
use femcore::props::Materials;
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet};

/// Typed access to the parameters of a study, a condition or the physics: returns the given value or the descriptor default,
/// rejecting unknown names or mismatched JSON types cleanly with [`Error::Invalid`].
pub struct Params<'a> {
    value: &'a Value,
    descs: &'a [ParamDesc],
}

impl<'a> Params<'a> {
    pub fn new(value: &'a Value, descs: &'a [ParamDesc]) -> Params<'a> {
        Params { value, descs }
    }

    fn desc(&self, name: &str) -> Result<&ParamDesc, Error> {
        self.descs.iter().find(|d| d.name == name).ok_or_else(|| Error::invalid(format!("unknown parameter '{name}'")))
    }

    fn given(&self, name: &str) -> Option<&Value> {
        self.value.get(name).filter(|v| !v.is_null())
    }

    /// True if the parameter key was explicitly passed with JSON `null`.
    pub fn is_null(&self, name: &str) -> bool {
        self.value.get(name).is_some_and(Value::is_null)
    }

    /// Optional numeric parameter: returns `None` when explicitly passed as `null`,
    /// otherwise the given value or the descriptor default.
    pub fn optional_number(&self, name: &str) -> Result<Option<f64>, Error> {
        if self.is_null(name) {
            Ok(None)
        } else {
            self.number(name).map(Some)
        }
    }

    /// Whether the parameter was given with a non-null value in the problem (not defaulted).
    pub fn has(&self, name: &str) -> bool {
        self.given(name).is_some()
    }

    pub fn number(&self, name: &str) -> Result<f64, Error> {
        let desc = self.desc(name)?;
        match (self.given(name), &desc.kind) {
            (Some(v), _) => v.as_f64().ok_or_else(|| Error::invalid(format!("parameter '{name}' must be a number"))),
            (None, ParamKind::Number { default, .. }) => Ok(*default),
            _ => Err(Error::invalid(format!("parameter '{name}' is not a number"))),
        }
    }

    pub fn integer(&self, name: &str) -> Result<i64, Error> {
        let desc = self.desc(name)?;
        match (self.given(name), &desc.kind) {
            (Some(v), _) => v.as_i64().ok_or_else(|| Error::invalid(format!("parameter '{name}' must be an integer"))),
            (None, ParamKind::Integer { default, .. }) => Ok(*default),
            _ => Err(Error::invalid(format!("parameter '{name}' is not an integer"))),
        }
    }

    pub fn boolean(&self, name: &str) -> Result<bool, Error> {
        let desc = self.desc(name)?;
        match (self.given(name), &desc.kind) {
            (Some(v), _) => v.as_bool().ok_or_else(|| Error::invalid(format!("parameter '{name}' must be a boolean"))),
            (None, ParamKind::Bool { default }) => Ok(*default),
            _ => Err(Error::invalid(format!("parameter '{name}' is not a boolean"))),
        }
    }

    /// Text or a choice.
    pub fn text(&self, name: &str) -> Result<String, Error> {
        let desc = self.desc(name)?;
        match (self.given(name), &desc.kind) {
            (Some(v), _) => {
                v.as_str().map(str::to_string).ok_or_else(|| Error::invalid(format!("parameter '{name}' must be text")))
            }
            (None, ParamKind::Text { default }) | (None, ParamKind::Choice { default, .. }) => Ok(default.clone()),
            _ => Err(Error::invalid(format!("parameter '{name}' is not text"))),
        }
    }

    /// Choice parameter with legacy JSON `bool` alias support (`false -> false_val`, `true -> true_val`).
    pub fn choice_or_bool(&self, name: &str, false_val: &str, true_val: &str) -> Result<String, Error> {
        let desc = self.desc(name)?;
        match (self.given(name), &desc.kind) {
            (Some(v), ParamKind::Choice { options, .. }) => {
                if let Some(b) = v.as_bool() {
                    return Ok(if b { true_val } else { false_val }.to_string());
                }
                let s = v.as_str().ok_or_else(|| {
                    Error::invalid(format!("parameter '{name}' must be one of {}", options.join(", ")))
                })?;
                if !options.iter().any(|o| o == s) {
                    return Err(Error::invalid(format!("'{s}' is not one of {}", options.join(", "))));
                }
                Ok(s.to_string())
            }
            (None, ParamKind::Choice { default, .. }) => Ok(default.clone()),
            _ => self.text(name),
        }
    }

    pub fn vector(&self, name: &str) -> Result<Vec<f64>, Error> {
        let desc = self.desc(name)?;
        match (self.given(name), &desc.kind) {
            (Some(v), _) => v
                .as_array()
                .ok_or_else(|| Error::invalid(format!("parameter '{name}' must be a vector of numbers")))?
                .iter()
                .map(|item| {
                    item.as_f64().ok_or_else(|| Error::invalid(format!("parameter '{name}' entries must be numbers")))
                })
                .collect(),
            (None, ParamKind::Vector { default, .. }) => Ok(default.clone()),
            _ => Err(Error::invalid(format!("parameter '{name}' is not a vector"))),
        }
    }

    pub fn names(&self, name: &str) -> Result<Vec<String>, Error> {
        let desc = self.desc(name)?;
        match (self.given(name), &desc.kind) {
            (Some(v), _) => v
                .as_array()
                .ok_or_else(|| Error::invalid(format!("parameter '{name}' must be a list of names")))?
                .iter()
                .map(|item| {
                    item.as_str()
                        .map(str::to_string)
                        .ok_or_else(|| Error::invalid(format!("parameter '{name}' entries must be strings")))
                })
                .collect(),
            (None, ParamKind::Names { default }) => Ok(default.clone()),
            _ => Err(Error::invalid(format!("parameter '{name}' is not a list of names"))),
        }
    }

    pub fn numbers(&self, name: &str) -> Result<Vec<f64>, Error> {
        let desc = self.desc(name)?;
        match (self.given(name), &desc.kind) {
            (Some(v), _) => v
                .as_array()
                .ok_or_else(|| Error::invalid(format!("parameter '{name}' must be a list of numbers")))?
                .iter()
                .map(|item| {
                    item.as_f64().ok_or_else(|| Error::invalid(format!("parameter '{name}' entries must be numbers")))
                })
                .collect(),
            (None, ParamKind::Numbers { default }) | (None, ParamKind::Vector { default, .. }) => Ok(default.clone()),
            _ => Err(Error::invalid(format!("parameter '{name}' is not a list of numbers"))),
        }
    }

    /// Optional number-list parameter: returns `None` when explicitly passed as `null` or when the resolved list is empty.
    pub fn optional_numbers(&self, name: &str) -> Result<Option<Vec<f64>>, Error> {
        if self.is_null(name) {
            Ok(None)
        } else {
            let v = self.numbers(name)?;
            Ok((!v.is_empty()).then_some(v))
        }
    }
}

/// Out-of-range temperature clamping recorded while evaluating an active material table.
#[derive(Clone, Debug, PartialEq)]
pub struct MaterialClampEvent {
    pub region: String,
    pub material: String,
    pub section: String,
    pub clamp: TempClampInfo,
}

impl MaterialClampEvent {
    /// Converts this clamping event into a [`DiagnosticWarning`] with code `"temperature_clamped"`.
    pub fn to_warning(&self) -> DiagnosticWarning {
        DiagnosticWarning {
            code: "temperature_clamped".into(),
            severity: DiagnosticSeverity::Warning,
            message: format!(
                "region '{}' (material '{}' [{}]): temperature {:.4} K is outside calibrated range [{:.4}, {:.4}] K; clamped to {:.4} K",
                self.region,
                self.material,
                self.section,
                self.clamp.requested_k,
                self.clamp.bounds_k[0],
                self.clamp.bounds_k[1],
                self.clamp.clamped_k,
            ),
        }
    }

    fn describe_out_of_range(&self) -> String {
        format!(
            "region '{}' (material '{}' [{}]): T = {:.4} K outside [{:.4}, {:.4}] K",
            self.region,
            self.material,
            self.section,
            self.clamp.requested_k,
            self.clamp.bounds_k[0],
            self.clamp.bounds_k[1],
        )
    }

    /// Formats a refusal error for `strict_material_range = true`.
    pub fn to_strict_error(&self) -> Error {
        Error::invalid(format!("strict_material_range: {}", self.describe_out_of_range()))
    }
}

/// Active-study material provenance uncertainty and temperature-clamping findings.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MaterialAudit {
    pub warnings: Vec<DiagnosticWarning>,
    pub clamps: Vec<MaterialClampEvent>,
}

impl MaterialAudit {
    /// Returns all warnings (both provenance uncertainty and `temperature_clamped`).
    pub fn all_warnings(&self) -> Vec<DiagnosticWarning> {
        let mut out = self.warnings.clone();
        out.extend(self.clamps.iter().map(MaterialClampEvent::to_warning));
        out
    }

    /// Returns the first strict refusal error if any active temperature evaluation was clamped.
    pub fn strict_error(&self) -> Option<Error> {
        if self.clamps.is_empty() {
            return None;
        }
        let details: Vec<String> = self.clamps.iter().map(MaterialClampEvent::describe_out_of_range).collect();
        Some(Error::invalid(format!(
            "strict_material_range refused out-of-range temperature evaluation: {}",
            details.join("; ")
        )))
    }
}

/// Permittivity model provenance for one active library-backed region (`AX-8`).
#[derive(Clone, Debug, PartialEq)]
pub struct PermittivityChoice {
    pub region: String,
    pub material: String,
    /// `"optical"` (Sellmeier / optical curve) or `"dielectric"` (RF/microwave permittivity).
    pub model: String,
    pub has_both_optical_and_rf: bool,
    pub summary: String,
}

impl PermittivityChoice {
    pub fn to_info_warning(&self) -> DiagnosticWarning {
        DiagnosticWarning {
            code: "permittivity_model_selected".into(),
            severity: DiagnosticSeverity::Info,
            message: format!("region '{}' (material '{}'): {}", self.region, self.material, self.summary),
        }
    }
}

/// Appends active permittivity model provenance (`AX-8`) to `result.log`, and for materials carrying
/// both `[optical]` and RF `[dielectric]`/`[electrical]` models surfaces `permittivity_model (<region>)`
/// scalar + `permittivity_model_selected` info diagnostic so `result_info` displays the chosen model.
pub fn append_permittivity_provenance(
    choices: &[PermittivityChoice],
    physics: &str,
    study: &str,
    result: &mut crate::SolveResult,
) {
    if choices.is_empty() {
        return;
    }
    for pc in choices {
        let line = format!("region '{}' (material '{}'): active permittivity = {}", pc.region, pc.material, pc.summary);
        if !result.log.iter().any(|existing| existing == &line) {
            result.log.push(line);
        }
        if pc.has_both_optical_and_rf {
            let key = format!("permittivity_model ({})", pc.region);
            if !result.scalars.iter().any(|(k, _)| k == &key) {
                result.scalars.push((key, crate::Scalar::Text(pc.summary.clone())));
            }
            let warn = pc.to_info_warning();
            let diag = result.diagnostics.get_or_insert_with(|| crate::SolverDiagnostics {
                solver_kind: format!("{physics}.{study}"),
                converged: true,
                max_algebraic_residual: 0.0,
                ..Default::default()
            });
            if !diag.warnings.iter().any(|w| w.code == warn.code && w.message == warn.message) {
                diag.warnings.push(warn);
            }
        }
    }
}

/// Resolves `spec.materials` per domain label and returns both [`Materials`] and the active-study [`MaterialAudit`].
pub fn materials_by_label_checked(
    spec: &ProblemSpec,
    ctx: &Ctx,
    props: &[PropDesc],
) -> Result<(Materials, MaterialAudit), Error> {
    let mut m = Materials::default();
    let is_quasi_static_electro =
        (spec.physics == "dfs" && spec.study.kind == "electrostatic") || spec.physics == "sms";
    let has_eps_r = props.iter().any(|d| d.name == "eps_r");
    let is_gyro_key = |name: &str| {
        matches!(
            name,
            "gyrotropy"
                | "gyrotropy_im"
                | "gyro_e"
                | "gyro_e_im"
                | "mu_gyrotropy"
                | "mu_gyrotropy_im"
                | "gyro_m"
                | "gyro_m_im"
        )
    };
    let is_eo_pe_key = |name: &str| {
        spec.physics == "ems"
            && matches!(
                name,
                "r11"
                    | "r_11"
                    | "r13"
                    | "r_13"
                    | "r22"
                    | "r_22"
                    | "r33"
                    | "r_33"
                    | "r41"
                    | "r_41"
                    | "r42"
                    | "r_42"
                    | "r51"
                    | "r_51"
                    | "p11"
                    | "p_11"
                    | "p12"
                    | "p_12"
                    | "p13"
                    | "p_13"
                    | "p31"
                    | "p_31"
                    | "p33"
                    | "p_33"
                    | "p14"
                    | "p_14"
                    | "p41"
                    | "p_41"
                    | "p44"
                    | "p_44"
            )
    };
    let is_nl_key = |name: &str| {
        if spec.physics != "ems" {
            return false;
        }
        if matches!(
            name,
            "n_2"
                | "chi3_xxxx"
                | "chi3_xxyy"
                | "chi3_xyxy"
                | "chi3_xyyx"
                | "b_over_a"
                | "beta_tpa"
                | "sigma_fca"
                | "k_fcd"
                | "tau_c"
                | "qpm_sign"
                | "qpm_period"
                | "Lambda_qpm"
                | "qpm_duty_cycle"
                | "qpm_phase_offset"
        ) {
            return true;
        }
        let b = name.as_bytes();
        b.len() == 3 && b[0] == b'd' && (b'1'..=b'3').contains(&b[1]) && (b'1'..=b'6').contains(&b[2])
    };
    let apply_nl_scalar = |m: &mut Materials, labels: &[i32], name: &str, v: f64| -> Result<bool, Error> {
        let b = name.as_bytes();
        let is_dij = b.len() == 3 && b[0] == b'd' && (b'1'..=b'3').contains(&b[1]) && (b'1'..=b'6').contains(&b[2]);
        for &l in labels {
            let nl = m.aniso.entry(l).or_default().nonlinear.get_or_insert_with(femcore::material::Nonlinear::default);
            if is_dij {
                let c2 = nl.chi2.get_or_insert_with(|| femcore::material::Chi2 {
                    source: Vec::new(),
                    wavelength: None,
                    kleinman: false,
                    broken_centrosymmetry: true,
                    d: [[0.0; 6]; 3],
                });
                let i = (b[1] - b'1') as usize;
                let j = (b[2] - b'1') as usize;
                c2.d[i][j] = v;
                continue;
            }
            match name {
                "n_2" => nl.chi3.get_or_insert_with(Default::default).n_2 = Some(v),
                "chi3_xxxx" => nl.chi3.get_or_insert_with(Default::default).chi3_xxxx = Some(v),
                "chi3_xxyy" => nl.chi3.get_or_insert_with(Default::default).chi3_xxyy = Some(v),
                "chi3_xyxy" => nl.chi3.get_or_insert_with(Default::default).chi3_xyxy = Some(v),
                "chi3_xyyx" => nl.chi3.get_or_insert_with(Default::default).chi3_xyyx = Some(v),
                "b_over_a" => nl.chi3.get_or_insert_with(Default::default).b_over_a = Some(v),
                "beta_tpa" => {
                    if v < 0.0 {
                        return Err(Error::invalid(format!("beta_tpa must be non-negative, got {v}")));
                    }
                    nl.chi3.get_or_insert_with(Default::default).beta_tpa = Some(v);
                }
                "sigma_fca" => {
                    if v < 0.0 {
                        return Err(Error::invalid(format!("sigma_fca must be non-negative, got {v}")));
                    }
                    nl.chi3.get_or_insert_with(Default::default).sigma_fca = Some(v);
                }
                "k_fcd" => nl.chi3.get_or_insert_with(Default::default).k_fcd = Some(v),
                "tau_c" => {
                    if v < 0.0 {
                        return Err(Error::invalid(format!("tau_c must be non-negative, got {v}")));
                    }
                    nl.chi3.get_or_insert_with(Default::default).tau_c = Some(v);
                }
                "qpm_sign" => {
                    if (v.abs() - 1.0).abs() > 1e-12 {
                        return Err(Error::invalid(format!("qpm_sign must be +1 or -1, got {v}")));
                    }
                    nl.qpm.get_or_insert_with(Default::default).sign = if v < 0.0 { -1.0 } else { 1.0 };
                }
                "qpm_period" | "Lambda_qpm" => {
                    if v <= 0.0 {
                        return Err(Error::invalid(format!("{name} must be positive, got {v}")));
                    }
                    nl.qpm.get_or_insert_with(Default::default).period = Some(v);
                }
                "qpm_duty_cycle" => {
                    if v <= 0.0 || v >= 1.0 {
                        return Err(Error::invalid(format!("qpm_duty_cycle must lie in (0, 1), got {v}")));
                    }
                    nl.qpm.get_or_insert_with(Default::default).duty_cycle = v;
                }
                "qpm_phase_offset" => {
                    nl.qpm.get_or_insert_with(Default::default).phase_offset = v;
                }
                _ => return Ok(false),
            }
        }
        Ok(true)
    };
    let find_prop_kind = |name: &str| -> Option<PropKind> {
        if has_eps_r
            && (matches!(
                name,
                "loss_tangent" | "tan_delta" | "sigma" | "eps_r_im" | "mu_r_im" | "faraday_rotation_deg_per_cm"
            ) || is_gyro_key(name)
                || (spec.physics == "ems" && name == "mu_r"))
        {
            Some(PropKind::Tensor)
        } else if is_eo_pe_key(name) || is_nl_key(name) {
            Some(PropKind::Scalar)
        } else if spec.physics == "ems" && name == "chi2_d" {
            Some(PropKind::Matrix3x6)
        } else {
            props.iter().find(|d| d.name == name).map(|d| d.kind)
        }
    };
    let apply_eo_pe_scalar = |m: &mut Materials, labels: &[i32], name: &str, v: f64| -> bool {
        for &l in labels {
            let an = m.aniso.entry(l).or_default();
            match name {
                "r11" | "r_11" => an.electro_optic.get_or_insert([[0.0; 3]; 6])[0][0] = v,
                "r13" | "r_13" => {
                    let eo = an.electro_optic.get_or_insert([[0.0; 3]; 6]);
                    eo[0][2] = v;
                    eo[1][2] = v;
                }
                "r22" | "r_22" => {
                    let eo = an.electro_optic.get_or_insert([[0.0; 3]; 6]);
                    eo[1][1] = v;
                    eo[0][1] = -v;
                    eo[5][0] = -v;
                }
                "r33" | "r_33" => an.electro_optic.get_or_insert([[0.0; 3]; 6])[2][2] = v,
                "r41" | "r_41" => {
                    let eo = an.electro_optic.get_or_insert([[0.0; 3]; 6]);
                    eo[3][0] = v;
                    eo[4][1] = v;
                    eo[5][2] = v;
                }
                "r42" | "r_42" | "r51" | "r_51" => {
                    let eo = an.electro_optic.get_or_insert([[0.0; 3]; 6]);
                    eo[3][1] = v;
                    eo[4][0] = v;
                }
                "p11" | "p_11" => {
                    let pe = an.photoelastic.get_or_insert([[0.0; 6]; 6]);
                    pe[0][0] = v;
                    pe[1][1] = v;
                    if pe[2][2] == 0.0 {
                        pe[2][2] = v;
                    }
                }
                "p12" | "p_12" => {
                    let pe = an.photoelastic.get_or_insert([[0.0; 6]; 6]);
                    pe[0][1] = v;
                    pe[1][0] = v;
                    if pe[0][2] == 0.0 {
                        pe[0][2] = v;
                        pe[1][2] = v;
                        pe[2][0] = v;
                        pe[2][1] = v;
                    }
                }
                "p13" | "p_13" => {
                    let pe = an.photoelastic.get_or_insert([[0.0; 6]; 6]);
                    pe[0][2] = v;
                    pe[1][2] = v;
                }
                "p31" | "p_31" => {
                    let pe = an.photoelastic.get_or_insert([[0.0; 6]; 6]);
                    pe[2][0] = v;
                    pe[2][1] = v;
                }
                "p33" | "p_33" => an.photoelastic.get_or_insert([[0.0; 6]; 6])[2][2] = v,
                "p14" | "p_14" => {
                    let pe = an.photoelastic.get_or_insert([[0.0; 6]; 6]);
                    pe[0][3] = v;
                    pe[1][3] = -v;
                    pe[5][4] = v;
                }
                "p41" | "p_41" => {
                    let pe = an.photoelastic.get_or_insert([[0.0; 6]; 6]);
                    pe[3][0] = v;
                    pe[3][1] = -v;
                    pe[4][5] = v;
                }
                "p44" | "p_44" => {
                    let pe = an.photoelastic.get_or_insert([[0.0; 6]; 6]);
                    pe[3][3] = v;
                    pe[4][4] = v;
                    if pe[5][5] == 0.0 {
                        pe[5][5] = v;
                    }
                }
                _ => return false,
            }
        }
        true
    };
    let apply_gyro_vec = |m: &mut Materials, labels: &[i32], name: &str, g: [f64; 3]| -> bool {
        for &l in labels {
            let an = m.aniso.entry(l).or_default();
            match name {
                "gyrotropy" | "gyro_e" => an.gyrotropy = Some(g),
                "gyrotropy_im" | "gyro_e_im" => an.gyrotropy_im = Some(g),
                "mu_gyrotropy" | "gyro_m" => an.mu_gyrotropy = Some(g),
                "mu_gyrotropy_im" | "gyro_m_im" => an.mu_gyrotropy_im = Some(g),
                _ => return false,
            }
        }
        true
    };
    let freq_hz = effective_freq_hz(spec, ctx, is_quasi_static_electro);
    let temp_k = effective_temp_k(spec, ctx);
    let faraday_lambda_m =
        ctx.wavelength.or_else(|| freq_hz.filter(|&f| f > 0.0 && f.is_finite()).map(|f| 299_792_458.0 / f));
    let default_eps = props.iter().find(|d| d.name == "eps_r").and_then(|d| d.default).unwrap_or(1.0);
    let apply_faraday = |m: &mut Materials,
                         region: &str,
                         labels: &[i32],
                         theta_deg_per_cm: [f64; 3]|
     -> Result<(), Error> {
        let lam_m = faraday_lambda_m.filter(|&l| l > 0.0 && l.is_finite()).ok_or_else(|| {
            Error::invalid(format!(
                "region '{region}': 'faraday_rotation_deg_per_cm' requires a study frequency or wavelength"
            ))
        })?;
        for &l in labels {
            let eps_avg = m
                .aniso
                .get(&l)
                .and_then(|a| a.permittivity.as_ref())
                .map(|t| {
                    let mat = t.matrix();
                    (mat[0][0] + mat[1][1] + mat[2][2]) / 3.0
                })
                .or_else(|| m.get(l, "eps_r"))
                .unwrap_or(default_eps);
            if !eps_avg.is_finite() || eps_avg <= 0.0 {
                return Err(Error::invalid(format!(
                    "region '{region}': 'faraday_rotation_deg_per_cm' requires positive real permittivity to compute refractive index, got {eps_avg}"
                )));
            }
            let n = eps_avg.sqrt();
            // theta [rad/m] = theta [deg/cm] * (pi / 180) * 100; g = n * lambda_m * theta / pi
            let scale = n * lam_m * (100.0 / 180.0);
            let g = [theta_deg_per_cm[0] * scale, theta_deg_per_cm[1] * scale, theta_deg_per_cm[2] * scale];
            m.aniso.entry(l).or_default().gyrotropy = Some(g);
        }
        Ok(())
    };
    let clear_override_aniso = |m: &mut Materials, labels: &[i32], name: &str| {
        for &l in labels {
            if let Some(an) = m.aniso.get_mut(&l) {
                match name {
                    "eps_r" => an.permittivity = None,
                    "eps_r_im" => an.permittivity_im = None,
                    "mu_r" => an.permeability = None,
                    "mu_r_im" => an.permeability_im = None,
                    "E" => {
                        an.stiffness = None;
                        an.stiffness_t = None;
                    }
                    "eta" => {
                        an.viscosity = None;
                        an.viscosity_t = None;
                    }
                    "k" => an.conductivity = None,
                    "sigma" => an.electrical_conductivity = None,
                    "alpha" => an.expansion = None,
                    _ => {}
                }
            }
        }
    };
    let check_inline_eo_si = |region: &str, name: &str, v: f64| -> Result<(), Error> {
        if spec.physics == "ems"
            && matches!(
                name,
                "r11"
                    | "r_11"
                    | "r13"
                    | "r_13"
                    | "r22"
                    | "r_22"
                    | "r33"
                    | "r_33"
                    | "r41"
                    | "r_41"
                    | "r42"
                    | "r_42"
                    | "r51"
                    | "r_51"
            )
            && v.abs() > 1.0e-6
        {
            return Err(Error::invalid(format!(
                "region '{region}': electro-optic coefficient '{name}' = {v} exceeds 1e-6 m/V; inline electro-optic coefficients must be in SI units (m/V, e.g. 30.9e-12 for 30.9 pm/V), not pm/V"
            )));
        }
        Ok(())
    };
    let apply_tensor_map = |m: &mut Materials,
                            region: &str,
                            labels: &[i32],
                            map: &std::collections::BTreeMap<String, crate::spec::PropValue>,
                            is_override: bool|
     -> Result<(), Error> {
        if map.contains_key("faraday_rotation_deg_per_cm")
            && (map.contains_key("gyrotropy") || map.contains_key("gyro_e"))
        {
            return Err(Error::invalid(format!(
                "region '{region}': cannot specify both 'faraday_rotation_deg_per_cm' and 'gyrotropy'/'gyro_e'"
            )));
        }
        for (name, v) in map {
            if name == "euler_deg" {
                let PropValue::Diag(angles) = v else {
                    return Err(Error::invalid(format!(
                        "region '{region}': 'euler_deg' must be [alpha, beta, gamma] in degrees"
                    )));
                };
                if angles.iter().any(|x| !x.is_finite()) {
                    return Err(Error::invalid(format!(
                        "region '{region}': 'euler_deg' must contain 3 finite numbers"
                    )));
                }
                for &l in labels {
                    m.aniso.entry(l).or_default().euler_deg = *angles;
                }
                continue;
            }
            let Some(prop_kind) = find_prop_kind(name) else {
                return Err(Error::invalid(format!("region '{region}': unknown property '{name}'")));
            };
            match v {
                PropValue::Scalar(s) => {
                    if prop_kind == PropKind::Matrix3x6 {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' must be a 3x6 matrix, not a scalar number"
                        )));
                    }
                    if !s.is_finite() {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' is not a finite number"
                        )));
                    }
                    if matches!(name.as_str(), "loss_tangent" | "tan_delta") && *s < 0.0 {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' must be non-negative, got {s}"
                        )));
                    }
                    if is_gyro_key(name) {
                        apply_gyro_vec(m, labels, name, [0.0, 0.0, *s]);
                    } else if is_eo_pe_key(name) {
                        check_inline_eo_si(region, name, *s)?;
                        apply_eo_pe_scalar(m, labels, name, *s);
                    } else if is_nl_key(name) {
                        apply_nl_scalar(m, labels, name, *s)?;
                    } else if name == "faraday_rotation_deg_per_cm" {
                        // Resolved after loop once final eps_r on the region is set.
                    } else {
                        for &l in labels {
                            m.set(l, name, *s);
                            if name == "tan_delta" && !map.contains_key("loss_tangent") {
                                m.set(l, "loss_tangent", *s);
                            }
                        }
                        if is_override {
                            clear_override_aniso(m, labels, name);
                        }
                    }
                }
                PropValue::Diag([x, y, z]) => {
                    if prop_kind != PropKind::Tensor {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' must be a scalar number, not a tensor"
                        )));
                    }
                    if !x.is_finite() || !y.is_finite() || !z.is_finite() {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' has a non-finite tensor component"
                        )));
                    }
                    if is_gyro_key(name) {
                        apply_gyro_vec(m, labels, name, [*x, *y, *z]);
                        continue;
                    }
                    if name == "faraday_rotation_deg_per_cm" {
                        continue;
                    }
                    if matches!(name.as_str(), "loss_tangent" | "tan_delta") && (*x < 0.0 || *y < 0.0 || *z < 0.0) {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' must be non-negative in every direction"
                        )));
                    }
                    let diag_m3 = [[*x, 0.0, 0.0], [0.0, *y, 0.0], [0.0, 0.0, *z]];
                    if is_isotropic_m3(&diag_m3) {
                        for &l in labels {
                            m.set(l, name, *x);
                            if name == "tan_delta" && !map.contains_key("loss_tangent") {
                                m.set(l, "loss_tangent", *x);
                            }
                        }
                        if is_override {
                            clear_override_aniso(m, labels, name);
                        }
                    } else if !matches!(name.as_str(), "loss_tangent" | "tan_delta") {
                        let tensor = femcore::material::Tensor::Diagonal { x: *x, y: *y, z: *z };
                        set_inline_tensor(m, region, labels, name, tensor)?;
                    }
                }
                PropValue::Sym6([xx, yy, zz, xy, xz, yz]) => {
                    if name == "faraday_rotation_deg_per_cm" {
                        return Err(Error::invalid(format!(
                            "region '{region}': property 'faraday_rotation_deg_per_cm' must be a scalar number or 3-component vector [tx, ty, tz]"
                        )));
                    }
                    if prop_kind != PropKind::Tensor {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' must be a scalar number, not a tensor"
                        )));
                    }
                    if [*xx, *yy, *zz, *xy, *xz, *yz].iter().any(|v| !v.is_finite()) {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' has a non-finite tensor component"
                        )));
                    }
                    let sym_m3 = [[*xx, *xy, *xz], [*xy, *yy, *yz], [*xz, *yz, *zz]];
                    if matches!(name.as_str(), "loss_tangent" | "tan_delta") {
                        femcore::material::tensor::TensorProp::Symmetric([*xx, *yy, *zz, *yz, *xz, *xy])
                            .check(femcore::material::tensor::Requirement::NonNegative, name)
                            .map_err(|msg| Error::invalid(format!("region '{region}': {msg}")))?;
                    }
                    if is_isotropic_m3(&sym_m3) {
                        for &l in labels {
                            m.set(l, name, *xx);
                            if name == "tan_delta" && !map.contains_key("loss_tangent") {
                                m.set(l, "loss_tangent", *xx);
                            }
                        }
                        if is_override {
                            clear_override_aniso(m, labels, name);
                        }
                    } else if !matches!(name.as_str(), "loss_tangent" | "tan_delta") {
                        let tensor = femcore::material::Tensor::Symmetric {
                            xx: *xx,
                            yy: *yy,
                            zz: *zz,
                            xy: *xy,
                            yz: *yz,
                            xz: *xz,
                        };
                        set_inline_tensor(m, region, labels, name, tensor)?;
                    }
                }
                PropValue::Matrix(mat) => {
                    if name == "faraday_rotation_deg_per_cm" {
                        return Err(Error::invalid(format!(
                            "region '{region}': property 'faraday_rotation_deg_per_cm' must be a scalar number or 3-component vector [tx, ty, tz]"
                        )));
                    }
                    if prop_kind != PropKind::Tensor {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' must be a scalar number, not a tensor"
                        )));
                    }
                    if mat.iter().flatten().any(|x| !x.is_finite()) {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' has a non-finite tensor component"
                        )));
                    }
                    let max_abs = mat.iter().flatten().fold(0.0_f64, |acc, x| acc.max(x.abs()));
                    let tol = 1e-12 * max_abs.max(1.0);
                    if is_gyro_key(name) {
                        let g = femcore::material::axial_from_skew(mat);
                        apply_gyro_vec(m, labels, name, g);
                        continue;
                    }
                    let is_asym = (mat[0][1] - mat[1][0]).abs() > tol
                        || (mat[0][2] - mat[2][0]).abs() > tol
                        || (mat[1][2] - mat[2][1]).abs() > tol;
                    let allow_non_sym =
                        spec.physics == "ems" && matches!(name.as_str(), "eps_r" | "eps_r_im" | "mu_r" | "mu_r_im");
                    if is_asym && !allow_non_sym {
                        return Err(Error::invalid(format!(
                            "region '{region}': tensor property '{name}' must be symmetric"
                        )));
                    }
                    if is_asym {
                        let g_skew = femcore::material::axial_from_skew(mat);
                        for &l in labels {
                            let an = m.aniso.entry(l).or_default();
                            match name.as_str() {
                                // Re(eps)_skew = -(g_im)_x => g_im = -axial_from_skew(Re(eps))
                                "eps_r" => an.gyrotropy_im = Some([-g_skew[0], -g_skew[1], -g_skew[2]]),
                                // Im(eps) = -eps_r_im; if eps = eps_re - i eps_r_im, skew of -eps_r_im is +G_x => g_re = -axial_from_skew(eps_r_im)
                                "eps_r_im" => an.gyrotropy = Some([-g_skew[0], -g_skew[1], -g_skew[2]]),
                                "mu_r" => an.mu_gyrotropy_im = Some([-g_skew[0], -g_skew[1], -g_skew[2]]),
                                "mu_r_im" => an.mu_gyrotropy = Some([-g_skew[0], -g_skew[1], -g_skew[2]]),
                                _ => {}
                            }
                        }
                    }
                    if matches!(name.as_str(), "loss_tangent" | "tan_delta") {
                        femcore::material::tensor::TensorProp::Symmetric([
                            mat[0][0],
                            mat[1][1],
                            mat[2][2],
                            0.5 * (mat[1][2] + mat[2][1]),
                            0.5 * (mat[0][2] + mat[2][0]),
                            0.5 * (mat[0][1] + mat[1][0]),
                        ])
                        .check(femcore::material::tensor::Requirement::NonNegative, name)
                        .map_err(|msg| Error::invalid(format!("region '{region}': {msg}")))?;
                    }
                    let sym_mat = symmetrize_m3(mat);
                    if is_isotropic_m3(&sym_mat) && !is_asym {
                        for &l in labels {
                            m.set(l, name, sym_mat[0][0]);
                            if name == "tan_delta" && !map.contains_key("loss_tangent") {
                                m.set(l, "loss_tangent", sym_mat[0][0]);
                            }
                        }
                        if is_override {
                            clear_override_aniso(m, labels, name);
                        }
                    } else if !matches!(name.as_str(), "loss_tangent" | "tan_delta") {
                        let tensor = femcore::material::Tensor::Symmetric {
                            xx: sym_mat[0][0],
                            yy: sym_mat[1][1],
                            zz: sym_mat[2][2],
                            xy: sym_mat[0][1],
                            yz: sym_mat[1][2],
                            xz: sym_mat[0][2],
                        };
                        set_inline_tensor(m, region, labels, name, tensor)?;
                    }
                }
                PropValue::Matrix3x6(mat) => {
                    if prop_kind != PropKind::Matrix3x6 {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' cannot use a 3x6 matrix"
                        )));
                    }
                    if mat.iter().flatten().any(|x| !x.is_finite()) {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' has a non-finite 3x6 matrix component"
                        )));
                    }
                    if name == "piezo_e" {
                        for &l in labels {
                            m.aniso.entry(l).or_default().piezo_e = Some(*mat);
                        }
                    } else if name == "chi2_d" {
                        for &l in labels {
                            let nl = m.aniso.entry(l).or_default().nonlinear.get_or_insert_with(Default::default);
                            nl.chi2 = Some(femcore::material::Chi2 {
                                source: Vec::new(),
                                wavelength: None,
                                kleinman: false,
                                broken_centrosymmetry: true,
                                d: *mat,
                            });
                        }
                    } else {
                        return Err(Error::invalid(format!("region '{region}': unsupported 3x6 property '{name}'")));
                    }
                }
            }
        }
        let loss_td_opt = map.get("loss_tangent").or_else(|| map.get("tan_delta"));
        if let Some(td_val) = loss_td_opt {
            if !map.contains_key("eps_r_im") {
                let default_eps = props.iter().find(|d| d.name == "eps_r").and_then(|d| d.default).unwrap_or(1.0);
                for &l in labels {
                    let eps_re_m3 = match map.get("eps_r") {
                        Some(ev) => prop_value_to_m3(ev),
                        None if is_override => m
                            .aniso
                            .get(&l)
                            .and_then(|a| a.permittivity.as_ref())
                            .map(femcore::material::Tensor::matrix)
                            .unwrap_or_else(|| femcore::material::iso_tensor(m.get(l, "eps_r").unwrap_or(default_eps))),
                        None => femcore::material::iso_tensor(m.get(l, "eps_r").unwrap_or(default_eps)),
                    };
                    let td_m3 = prop_value_to_m3(td_val);
                    let eps_im_m3 = symmetrize_m3(&mul_m3(&eps_re_m3, &td_m3));
                    let has_im = eps_im_m3.iter().flatten().any(|&v| v.abs() > 0.0);
                    if has_im {
                        if is_isotropic_m3(&eps_im_m3) {
                            m.set(l, "eps_r_im", eps_im_m3[0][0]);
                            if m.aniso.get(&l).is_some_and(|a| a.permittivity.is_some()) {
                                m.aniso.entry(l).or_default().permittivity_im = Some(m3_to_sym_tensor(&eps_im_m3));
                            } else if is_override {
                                if let Some(an) = m.aniso.get_mut(&l) {
                                    an.permittivity_im = None;
                                }
                            }
                        } else {
                            set_inline_tensor(m, region, &[l], "eps_r_im", m3_to_sym_tensor(&eps_im_m3))?;
                        }
                    } else if is_override {
                        m.set(l, "eps_r_im", 0.0);
                        m.set(l, "tan_delta", 0.0);
                        m.set(l, "loss_tangent", 0.0);
                        if let Some(an) = m.aniso.get_mut(&l) {
                            an.permittivity_im = None;
                        }
                    }
                }
            }
        }
        if let Some(fv) = map.get("faraday_rotation_deg_per_cm") {
            let theta = match fv {
                PropValue::Scalar(s) => [0.0, 0.0, *s],
                PropValue::Diag(d) => *d,
                _ => {
                    return Err(Error::invalid(format!(
                        "region '{region}': property 'faraday_rotation_deg_per_cm' must be a scalar number or 3-component vector [tx, ty, tz]"
                    )));
                }
            };
            apply_faraday(m, region, labels, theta)?;
        }
        Ok(())
    };
    let eo_state = decode_eo_state(spec)?;
    for (region, assign) in &spec.materials {
        let labels = ctx.resolver.domains(region)?;
        match assign {
            MaterialAssign::Props(map) => {
                if map.contains_key("faraday_rotation_deg_per_cm")
                    && (map.contains_key("gyrotropy") || map.contains_key("gyro_e"))
                {
                    return Err(Error::invalid(format!(
                        "region '{region}': cannot specify both 'faraday_rotation_deg_per_cm' and 'gyrotropy'/'gyro_e'"
                    )));
                }
                for (name, v) in map {
                    let Some(prop_kind) = find_prop_kind(name) else {
                        return Err(Error::invalid(format!("region '{region}': unknown property '{name}'")));
                    };
                    if prop_kind == PropKind::Matrix3x6 {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' must be a 3x6 matrix, not a scalar number"
                        )));
                    }
                    if !v.is_finite() {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' is not a finite number"
                        )));
                    }
                    if matches!(name.as_str(), "loss_tangent" | "tan_delta") && *v < 0.0 {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' must be non-negative, got {v}"
                        )));
                    }
                    if is_gyro_key(name) {
                        apply_gyro_vec(&mut m, &labels, name, [0.0, 0.0, *v]);
                    } else if is_eo_pe_key(name) {
                        check_inline_eo_si(region, name, *v)?;
                        apply_eo_pe_scalar(&mut m, &labels, name, *v);
                    } else if is_nl_key(name) {
                        apply_nl_scalar(&mut m, &labels, name, *v)?;
                    } else if name == "faraday_rotation_deg_per_cm" {
                        // Resolved after loop once final eps_r on the region is set.
                    } else {
                        for &l in &labels {
                            m.set(l, name, *v);
                            if name == "tan_delta" && !map.contains_key("loss_tangent") {
                                m.set(l, "loss_tangent", *v);
                            }
                        }
                    }
                }
                if let Some(&td) = map.get("loss_tangent").or_else(|| map.get("tan_delta")) {
                    if td > 0.0 && !map.contains_key("eps_r_im") {
                        let eps_re = map
                            .get("eps_r")
                            .copied()
                            .or_else(|| props.iter().find(|d| d.name == "eps_r").and_then(|d| d.default))
                            .unwrap_or(1.0);
                        let eps_im = eps_re * td;
                        if eps_im > 0.0 {
                            for &l in &labels {
                                m.set(l, "eps_r_im", eps_im);
                            }
                        }
                    }
                }
                if let Some(&theta) = map.get("faraday_rotation_deg_per_cm") {
                    apply_faraday(&mut m, region, &labels, [0.0, 0.0, theta])?;
                }
                apply_inline_dielectric_dispersion(&mut m, region, &labels, freq_hz, temp_k)?;
            }
            MaterialAssign::PropsTensor(map) => {
                apply_tensor_map(&mut m, region, &labels, map, false)?;
                apply_inline_dielectric_dispersion(&mut m, region, &labels, freq_hz, temp_k)?;
            }
            MaterialAssign::Named(n) => named(
                &mut m,
                region,
                &labels,
                n,
                [0.0; 3],
                ctx,
                freq_hz,
                temp_k,
                props,
                is_quasi_static_electro,
                &spec.physics,
                eo_state,
            )?,
            MaterialAssign::Oriented { material, euler_deg } => named(
                &mut m,
                region,
                &labels,
                material,
                *euler_deg,
                ctx,
                freq_hz,
                temp_k,
                props,
                is_quasi_static_electro,
                &spec.physics,
                eo_state,
            )?,
            MaterialAssign::Override { material, euler_deg, overrides } => {
                named(
                    &mut m,
                    region,
                    &labels,
                    material,
                    euler_deg.unwrap_or([0.0; 3]),
                    ctx,
                    freq_hz,
                    temp_k,
                    props,
                    is_quasi_static_electro,
                    &spec.physics,
                    eo_state,
                )?;
                apply_tensor_map(&mut m, region, &labels, overrides, true)?;
                apply_override_dielectric_dispersion(
                    &mut m,
                    region,
                    &labels,
                    material,
                    euler_deg.unwrap_or([0.0; 3]),
                    overrides,
                    ctx,
                    freq_hz,
                    temp_k,
                    eo_state,
                )?;
            }
        }
    }
    let temps: Vec<f64> = temp_k.into_iter().collect();
    let audit = audit_active_materials(spec, ctx, props, &temps)?;
    Ok((m, audit))
}

fn apply_inline_dielectric_dispersion(
    m: &mut Materials,
    region: &str,
    labels: &[i32],
    freq_hz: Option<f64>,
    temp_k: Option<f64>,
) -> Result<(), Error> {
    use femcore::material::{tensor::TensorProp, Dielectric, Tensor};
    for &l in labels {
        let ds_flag = m.get(l, "djordjevic_sarkar").unwrap_or(0.0);
        let debye_de = m.get(l, "debye_delta_eps").unwrap_or(0.0);
        let debye_tau = m.get(l, "debye_tau").unwrap_or(0.0);
        if ds_flag < 0.0 {
            return Err(Error::invalid(format!("region '{region}': djordjevic_sarkar must be >= 0 (got {ds_flag})")));
        }
        if ds_flag == 0.0 && debye_tau == 0.0 && debye_de == 0.0 {
            continue;
        }
        if debye_de < 0.0 || debye_tau < 0.0 || (debye_de > 0.0 && debye_tau <= 0.0) {
            return Err(Error::invalid(format!(
                "region '{region}': Debye dispersion requires debye_delta_eps >= 0 and debye_tau > 0"
            )));
        }
        if ds_flag > 0.0 && debye_tau > 0.0 {
            return Err(Error::invalid(format!(
                "region '{region}': cannot enable both djordjevic_sarkar and debye_tau simultaneously"
            )));
        }
        let f_ref = m.get(l, "loss_ref_freq").unwrap_or(1.0e9);
        let f_lo = m.get(l, "f_low").unwrap_or(1.0e3);
        let f_hi = m.get(l, "f_high").unwrap_or(1.0e12);
        if ds_flag > 0.0 {
            if !f_ref.is_finite() || f_ref <= 0.0 {
                return Err(Error::invalid(format!("region '{region}': loss_ref_freq must be > 0 (got {f_ref})")));
            }
            if !f_lo.is_finite() || f_lo <= 0.0 || !f_hi.is_finite() || f_hi <= f_lo {
                return Err(Error::invalid(format!(
                    "region '{region}': Djordjevic-Sarkar requires 0 < f_low < f_high (got f_low={f_lo}, f_high={f_hi})"
                )));
            }
        }
        let an_opt = m.aniso.get(&l);
        let eps_re_mat = an_opt
            .and_then(|a| a.permittivity.as_ref())
            .map(Tensor::matrix)
            .unwrap_or_else(|| femcore::material::iso_tensor(m.get(l, "eps_r").unwrap_or(1.0)));
        let td_mat = if let Some(td_s) = m.get(l, "loss_tangent").or_else(|| m.get(l, "tan_delta")) {
            femcore::material::iso_tensor(td_s)
        } else if let Some(im_t) = an_opt.and_then(|a| a.permittivity_im.as_ref()) {
            let im = im_t.matrix();
            [
                [im[0][0] / eps_re_mat[0][0].max(1e-30), 0.0, 0.0],
                [0.0, im[1][1] / eps_re_mat[1][1].max(1e-30), 0.0],
                [0.0, 0.0, im[2][2] / eps_re_mat[2][2].max(1e-30)],
            ]
        } else {
            let im_s = m.get(l, "eps_r_im").unwrap_or(0.0);
            femcore::material::iso_tensor(im_s / eps_re_mat[0][0].max(1e-30))
        };
        let to_tp = |mat: [[f64; 3]; 3]| {
            TensorProp::Symmetric([mat[0][0], mat[1][1], mat[2][2], mat[1][2], mat[0][2], mat[0][1]])
        };
        let dielec = Dielectric {
            eps_r: Some(to_tp(eps_re_mat)),
            loss_tangent: Some(to_tp(td_mat)),
            loss_ref_freq: Some(f_ref),
            model: Some(if ds_flag > 0.0 { "djordjevic_sarkar" } else { "debye" }.to_string()),
            f_low: Some(f_lo),
            f_high: Some(f_hi),
            debye_poles: if debye_tau > 0.0 { vec![[debye_de, debye_tau]] } else { Vec::new() },
            ..Default::default()
        };
        if let Some(((re_eval, im_eval), _)) = dielec.complex_permittivity_checked(freq_hz, temp_k, None, false) {
            m.set(l, "eps_r", re_eval[0][0]);
            if !is_isotropic_m3(&re_eval) || m.aniso.get(&l).is_some_and(|a| a.permittivity.is_some()) {
                m.aniso.entry(l).or_default().permittivity = Some(m3_to_sym_tensor(&re_eval));
            }
            m.set(l, "eps_r_im", im_eval[0][0]);
            if !is_isotropic_m3(&im_eval) || m.aniso.get(&l).is_some_and(|a| a.permittivity_im.is_some()) {
                m.aniso.entry(l).or_default().permittivity_im = Some(m3_to_sym_tensor(&im_eval));
            }
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn apply_override_dielectric_dispersion(
    m: &mut Materials,
    region: &str,
    labels: &[i32],
    material: &str,
    euler_deg: [f64; 3],
    overrides: &BTreeMap<String, PropValue>,
    ctx: &Ctx,
    freq_hz: Option<f64>,
    temp_k: Option<f64>,
    eo_state: femcore::material::EoState,
) -> Result<(), Error> {
    let touches_dispersion = overrides.contains_key("djordjevic_sarkar")
        || overrides.contains_key("loss_ref_freq")
        || overrides.contains_key("f_low")
        || overrides.contains_key("f_high")
        || overrides.contains_key("debye_delta_eps")
        || overrides.contains_key("debye_tau")
        || overrides.contains_key("loss_tangent")
        || overrides.contains_key("tan_delta")
        || overrides.contains_key("eps_r");
    if !touches_dispersion {
        return Ok(());
    }
    let Some(lib) = ctx.library.as_ref() else {
        return apply_inline_dielectric_dispersion(m, region, labels, freq_hz, temp_k);
    };
    let Ok(mat) = lib.require(material) else {
        return apply_inline_dielectric_dispersion(m, region, labels, freq_hz, temp_k);
    };
    let Some(mut dielec) = mat.dielectric.clone() else {
        return apply_inline_dielectric_dispersion(m, region, labels, freq_hz, temp_k);
    };
    let prefer_free = eo_state == femcore::material::EoState::Free;
    let override_disp = overrides.contains_key("djordjevic_sarkar")
        || overrides.contains_key("loss_ref_freq")
        || overrides.contains_key("f_low")
        || overrides.contains_key("f_high")
        || overrides.contains_key("debye_delta_eps")
        || overrides.contains_key("debye_tau");
    if !dielec.is_frequency_dependent() && !override_disp {
        return Ok(());
    }
    let scalar_or_mat_tp = |pv: &PropValue| {
        let mat3 = prop_value_to_m3(pv);
        femcore::material::tensor::TensorProp::Symmetric([
            mat3[0][0], mat3[1][1], mat3[2][2], mat3[1][2], mat3[0][2], mat3[0][1],
        ])
    };
    if let Some(ev) = overrides.get("eps_r") {
        let tp = scalar_or_mat_tp(ev);
        dielec.eps_r = Some(tp.clone());
        dielec.eps_clamped = Some(tp.clone());
        dielec.eps_free = Some(tp);
    }
    if let Some(tdv) = overrides.get("loss_tangent").or_else(|| overrides.get("tan_delta")) {
        dielec.loss_tangent = Some(scalar_or_mat_tp(tdv));
    }
    let scalar = |k: &str| match overrides.get(k) {
        Some(&PropValue::Scalar(x)) => Some(x),
        _ => None,
    };
    if let Some(f) = scalar("loss_ref_freq") {
        dielec.loss_ref_freq = Some(f);
    }
    if let Some(fl) = scalar("f_low") {
        dielec.f_low = Some(fl);
    }
    if let Some(fh) = scalar("f_high") {
        dielec.f_high = Some(fh);
    }
    if let Some(ds) = scalar("djordjevic_sarkar") {
        if ds > 0.0 {
            dielec.model = Some("djordjevic_sarkar".to_string());
        } else {
            dielec.model = Some("constant".to_string());
        }
    }
    if let Some(tau) = scalar("debye_tau") {
        if tau > 0.0 {
            let de = scalar("debye_delta_eps").unwrap_or(0.0);
            dielec.model = Some("debye".to_string());
            dielec.debye_poles = vec![[de, tau]];
        }
    }
    if !dielec.is_frequency_dependent() {
        return Ok(());
    }
    let evaluated_cryst = dielec.complex_permittivity_checked(freq_hz, temp_k, None, prefer_free);
    if let Some(((re_c, im_c), _)) = evaluated_cryst {
        let r = femcore::material::rotation(euler_deg);
        let re_g = femcore::material::rotate_tensor(&re_c, &r);
        let im_g = femcore::material::rotate_tensor(&im_c, &r);
        for &l in labels {
            m.set(l, "eps_r", re_g[0][0]);
            m.set(l, "eps_r_im", im_g[0][0]);
            if !is_isotropic_m3(&re_g) || m.aniso.get(&l).is_some_and(|a| a.permittivity.is_some()) {
                m.aniso.entry(l).or_default().permittivity = Some(m3_to_sym_tensor(&re_g));
            }
            if !is_isotropic_m3(&im_g) || m.aniso.get(&l).is_some_and(|a| a.permittivity_im.is_some()) {
                m.aniso.entry(l).or_default().permittivity_im = Some(m3_to_sym_tensor(&im_g));
            }
        }
    }
    Ok(())
}

/// The material properties of every region as numbers per domain label: a region name or pattern (`sapphire*`) can match several
/// domains. A property outside `props` is refused for inline properties (`validate_spec` already does that; this keeps a kernel safe when
/// called directly). A named material comes from the library of `ctx` (`MaterialAssign::Named`, or `Oriented` with Bunge angles): the
/// scalar properties the physics lists are taken under their descriptor names, the crystal data (stiffness, tensors) as an `Anisotropy`
/// where the material is anisotropic or oriented, and `eps_r` from the optical model at `ctx.wavelength` where the material has one.
pub fn materials_by_label(spec: &ProblemSpec, ctx: &Ctx, props: &[PropDesc]) -> Result<Materials, Error> {
    materials_by_label_checked(spec, ctx, props).map(|(m, _)| m)
}

fn effective_freq_hz(spec: &ProblemSpec, ctx: &Ctx, is_quasi_static_electro: bool) -> Option<f64> {
    let spec_freq = spec
        .study
        .params
        .get("freq")
        .or_else(|| spec.study.params.get("frequency"))
        .and_then(Value::as_f64)
        .or_else(|| spec.study.params.get("f_search").and_then(Value::as_f64))
        .filter(|&f| f > 0.0 && f.is_finite());
    ctx.frequency
        .or_else(|| {
            (!is_quasi_static_electro)
                .then_some(ctx.wavelength)
                .flatten()
                .filter(|&l| l > 0.0)
                .map(|l| 299_792_458.0 / l)
        })
        .or(spec_freq)
}

fn effective_temp_k(spec: &ProblemSpec, ctx: &Ctx) -> Option<f64> {
    ctx.temperature
        .or_else(|| spec.params.get("temperature").and_then(Value::as_f64).filter(|&t| t > 0.0 && t.is_finite()))
}

fn uses_prop_in_study(spec: &ProblemSpec, props: &[PropDesc], name: &str) -> bool {
    let study = spec.study.kind.as_str();
    if spec.physics == "sms" && matches!(name, "rho" | "eta") {
        return props.iter().any(|d| d.name == name) && study != "static";
    }
    props
        .iter()
        .find(|d| d.name == name)
        .is_some_and(|d| d.needed_by.is_empty() || d.needed_by.iter().any(|s| s == study))
}

#[derive(Default)]
struct AuditCollector {
    seen_warnings: BTreeSet<(String, String, String, &'static str)>,
    seen_clamps: BTreeSet<(String, String, String, u64, u64, u64)>,
    audit: MaterialAudit,
}

impl AuditCollector {
    fn record_sources(&mut self, region: &str, material: &str, section: &str, primary: &[Source], fallback: &[Source]) {
        let sources = if primary.is_empty() { fallback } else { primary };
        for src in sources {
            if !src.flags_uncertainty() {
                continue;
            }
            if src.is_unverified() || !src.is_approximate() {
                self.push_warning(region, material, section, "material_unverified", &src.cite);
            }
            if src.is_approximate() {
                self.push_warning(region, material, section, "material_approximate", &src.cite);
            }
        }
    }

    fn push_warning(&mut self, region: &str, material: &str, section: &str, code: &'static str, cite: &str) {
        let key = (region.to_string(), material.to_string(), section.to_string(), code);
        if self.seen_warnings.insert(key) {
            self.audit.warnings.push(DiagnosticWarning {
                code: code.to_string(),
                severity: DiagnosticSeverity::Warning,
                message: format!("region '{region}' (material '{material}' [{section}]): {cite}"),
            });
        }
    }

    fn record_clamp(&mut self, region: &str, material: &str, section: impl Into<String>, clamp: TempClampInfo) {
        let section = section.into();
        let key = (
            region.to_string(),
            material.to_string(),
            section.clone(),
            clamp.requested_k.to_bits(),
            clamp.bounds_k[0].to_bits(),
            clamp.bounds_k[1].to_bits(),
        );
        if self.seen_clamps.insert(key) {
            self.audit.clamps.push(MaterialClampEvent {
                region: region.to_string(),
                material: material.to_string(),
                section,
                clamp,
            });
        }
    }
}

fn clamp_section(base: &str, axis_or_component: Option<&str>) -> String {
    match axis_or_component {
        Some(tag) => format!("{base} ({tag})"),
        None => base.to_string(),
    }
}

/// Audits active-study material provenance (`Source::flags_uncertainty()`) and out-of-range temperature clamping across `spec.materials` and boundary conditions.
pub fn audit_active_materials(
    spec: &ProblemSpec,
    ctx: &Ctx,
    props: &[PropDesc],
    temps_k: &[f64],
) -> Result<MaterialAudit, Error> {
    let mut collector = AuditCollector::default();
    let mut check_temps: Vec<f64> = Vec::new();
    for &t in effective_temp_k(spec, ctx).iter().chain(temps_k.iter()) {
        if !t.is_nan() && !check_temps.iter().any(|x| x.to_bits() == t.to_bits()) {
            check_temps.push(t);
        }
    }

    let is_quasi_static_electro =
        (spec.physics == "dfs" && spec.study.kind == "electrostatic") || spec.physics == "sms";
    let freq_hz = effective_freq_hz(spec, ctx, is_quasi_static_electro);
    let thermal_load_active = spec.physics != "sms"
        || matches!(spec.params.get("thermal").and_then(Value::as_str), Some("uniform" | "imported"));
    let has_elec_bc = spec.bcs.iter().any(|bc| {
        matches!(
            bc.kind.as_str(),
            "ground" | "potential" | "surface_charge" | "floating_potential" | "terminal" | "conductor"
        )
    });
    let piezo_active = spec.physics != "sms"
        || spec.study.kind == "driven"
        || spec.params.get("piezoelectric").and_then(Value::as_str) == Some("on")
        || (spec.params.get("piezoelectric").and_then(Value::as_str) != Some("off") && has_elec_bc);
    let wants_k = uses_prop_in_study(spec, props, "k");
    let wants_cp = uses_prop_in_study(spec, props, "Cp");
    let wants_rho = uses_prop_in_study(spec, props, "rho");
    let wants_alpha = uses_prop_in_study(spec, props, "alpha") && thermal_load_active;
    let wants_e = uses_prop_in_study(spec, props, "E");
    let wants_eta = uses_prop_in_study(spec, props, "eta");
    let wants_eps_r = uses_prop_in_study(spec, props, "eps_r") && piezo_active;
    let wants_mu_r = uses_prop_in_study(spec, props, "mu_r");
    let wants_sigma = uses_prop_in_study(spec, props, "sigma")
        && (spec.physics == "dfs" || !wants_eps_r)
        && (!wants_eps_r || freq_hz.is_some_and(|f| f > 0.0));
    let tls_active = (spec.physics == "dfs" && spec.study.kind == "electrostatic")
        || (spec.physics == "ems" && matches!(spec.study.kind.as_str(), "cavity" | "driven"));

    for (region, assign) in &spec.materials {
        let Some((mat_name, euler)) = assign.library_ref() else { continue };
        let Some(lib) = ctx.library.as_ref() else { continue };
        let Ok(mat) = lib.require(mat_name) else { continue };
        let mat: &MaterialSpec = mat;

        if wants_rho {
            collector.record_sources(region, mat_name, "density", &mat.source, &[]);
        }
        if wants_e {
            if let Some(el) = &mat.elastic {
                collector.record_sources(region, mat_name, "elastic", &el.source, &mat.source);
                if let Some(ref ct) = el.c_t {
                    collector.record_sources(region, mat_name, "elastic.c_T", ct.sources(), &[]);
                    for &t in &check_temps {
                        let (_, clamp) = el.stiffness_scale_checked(Some(t));
                        if let Some(info) = clamp {
                            collector.record_clamp(region, mat_name, "elastic.c_T", info);
                        }
                    }
                }
            } else {
                collector.record_sources(region, mat_name, "elastic", &[], &mat.source);
            }
        }
        if wants_eta || wants_e {
            if let Some(ve) = &mat.viscoelastic {
                if wants_eta {
                    collector.record_sources(region, mat_name, "viscoelastic", &ve.source, &mat.source);
                }
                if let Some(ref vt) = ve.viscosity_t {
                    collector.record_sources(region, mat_name, "viscoelastic.viscosity_T", vt.sources(), &[]);
                    for &t in &check_temps {
                        let (_, clamp) = ve.viscosity_at_checked(Some(t));
                        if let Some(info) = clamp {
                            collector.record_clamp(region, mat_name, "viscoelastic.viscosity_T", info);
                        }
                    }
                }
            }
        }
        if spec.physics == "sms" && piezo_active && uses_prop_in_study(spec, props, "piezo_e") {
            if let Some(pz) = &mat.piezoelectric {
                collector.record_sources(region, mat_name, "piezoelectric", &pz.source, &mat.source);
            }
        }
        if wants_k {
            collector.record_sources(region, mat_name, "thermal", &mat.thermal.source, &mat.source);
            if let Some(curve) = &mat.thermal.conductivity_t {
                let curve_srcs: Vec<Source> = curve.sources().into_iter().cloned().collect();
                collector.record_sources(region, mat_name, "thermal.conductivity_T", &curve_srcs, &[]);
                for &t in &check_temps {
                    if let Some((_, clamps)) = mat.thermal_conductivity_at_checked(Some(t)) {
                        for (comp, info) in clamps {
                            collector.record_clamp(
                                region,
                                mat_name,
                                clamp_section("thermal.conductivity_T", comp),
                                info,
                            );
                        }
                    }
                }
            }
        }
        if wants_cp {
            collector.record_sources(region, mat_name, "thermal", &mat.thermal.source, &mat.source);
            if let Some(curve) = &mat.thermal.specific_heat_t {
                collector.record_sources(region, mat_name, "thermal.specific_heat_T", curve.sources(), &[]);
                for &t in &check_temps {
                    if let Some((_, Some(info))) = mat.specific_heat_at_checked(Some(t)) {
                        collector.record_clamp(region, mat_name, "thermal.specific_heat_T", info);
                    }
                }
            }
        }
        if wants_alpha {
            collector.record_sources(region, mat_name, "thermal", &mat.thermal.source, &mat.source);
            if let Some(curve) = &mat.thermal.expansion_t {
                let curve_srcs: Vec<Source> = curve.sources().into_iter().cloned().collect();
                collector.record_sources(region, mat_name, "thermal.expansion_T", &curve_srcs, &[]);
                for &t in &check_temps {
                    if let Some((_, clamps)) = mat.thermal_expansion_at_checked(Some(t)) {
                        for (comp, info) in clamps {
                            collector.record_clamp(region, mat_name, clamp_section("thermal.expansion_T", comp), info);
                        }
                    }
                }
            }
        }

        let has_em_section =
            mat.dielectric.is_some() || mat.electrical.permittivity.is_some() || mat.electrical.conductivity.is_some();
        let overridden_eps = assign.inline_overrides().is_some_and(|o| o.contains_key("eps_r"));
        let optical_active = wants_eps_r
            && !is_quasi_static_electro
            && !overridden_eps
            && mat.optical.is_some()
            && ctx.wavelength.is_some_and(|l| l <= 3e-4 || !has_em_section);
        if optical_active {
            if let Some(opt) = &mat.optical {
                let mut opt_sources = opt.source.clone();
                for ax in opt.axes.models() {
                    opt_sources.extend(ax.sources().iter().cloned());
                }
                collector.record_sources(region, mat_name, "optical", &opt_sources, &mat.source);
                if let Some(lam) = ctx.wavelength {
                    for &t in &check_temps {
                        if let Ok((_, clamps)) = mat.optical_permittivity_checked(lam, Some(t), euler) {
                            for (axis, info) in clamps {
                                let label = match &opt.axes {
                                    femcore::material::optics::Axes::Isotropic(_) => {
                                        if axis != 0 {
                                            continue;
                                        }
                                        "optical".to_string()
                                    }
                                    femcore::material::optics::Axes::Uniaxial { .. } => {
                                        if axis == 1 {
                                            continue;
                                        }
                                        if axis == 2 {
                                            "optical.extraordinary".to_string()
                                        } else {
                                            "optical.ordinary".to_string()
                                        }
                                    }
                                    femcore::material::optics::Axes::Biaxial(_) => {
                                        const AX: [&str; 3] = ["optical.x", "optical.y", "optical.z"];
                                        AX[axis.min(2)].to_string()
                                    }
                                };
                                collector.record_clamp(region, mat_name, label, info);
                            }
                        }
                    }
                }
            }
            if mat.electrical.permeability.is_some() {
                collector.record_sources(region, mat_name, "electrical", &mat.electrical.source, &mat.source);
            }
        } else if wants_eps_r {
            if let Some(dl) = &mat.dielectric {
                collector.record_sources(region, mat_name, "dielectric", &dl.source, &mat.source);
                if let Some(curve) = &dl.eps_t {
                    let curve_srcs: Vec<Source> = curve.sources().into_iter().cloned().collect();
                    collector.record_sources(region, mat_name, "dielectric.eps_T", &curve_srcs, &[]);
                    for &t in &check_temps {
                        if let Some((_, clamps)) =
                            mat.complex_microwave_permittivity_checked(freq_hz, Some(t), None, false, euler)
                        {
                            for (comp, info) in clamps {
                                collector.record_clamp(region, mat_name, clamp_section("dielectric.eps_T", comp), info);
                            }
                        }
                    }
                }
            } else if mat.electrical.permittivity.is_some() || mat.electrical.loss_tangent.is_some() {
                collector.record_sources(region, mat_name, "electrical", &mat.electrical.source, &mat.source);
            } else {
                collector.record_sources(region, mat_name, "dielectric", &[], &mat.source);
            }
            if (!is_quasi_static_electro && mat.electrical.permeability.is_some())
                || (wants_sigma && mat.electrical.conductivity.is_some())
            {
                collector.record_sources(region, mat_name, "electrical", &mat.electrical.source, &mat.source);
            }
        } else if (wants_mu_r || wants_sigma)
            && (mat.electrical.permeability.is_some()
                || mat.electrical.conductivity.is_some()
                || mat.electrical.conductivity_t.is_some()
                || mat.electrical.permittivity.is_some())
        {
            collector.record_sources(region, mat_name, "electrical", &mat.electrical.source, &mat.source);
        }
        if wants_sigma {
            if let Some(curve) = &mat.electrical.conductivity_t {
                let curve_srcs: Vec<Source> = curve.sources().into_iter().cloned().collect();
                collector.record_sources(region, mat_name, "electrical.conductivity_T", &curve_srcs, &[]);
                for &t in &check_temps {
                    if let Some((_, clamps)) = mat.electrical_conductivity_at_checked(Some(t)) {
                        for (comp, info) in clamps {
                            collector.record_clamp(
                                region,
                                mat_name,
                                clamp_section("electrical.conductivity_T", comp),
                                info,
                            );
                        }
                    }
                }
            }
        }

        if tls_active {
            for (iface_name, layer) in [
                ("interfaces.ma", &mat.interfaces.ma),
                ("interfaces.ms", &mat.interfaces.ms),
                ("interfaces.sa", &mat.interfaces.sa),
            ] {
                if let Some(l) = layer {
                    collector.record_sources(region, mat_name, iface_name, &l.source, &mat.source);
                }
            }
        }
        if spec.physics == "ems"
            && matches!(spec.study.kind.as_str(), "nonlinear_driven" | "nonlinear_modes" | "dgtd" | "fdtd")
        {
            if let Some(nl) = &mat.nonlinear {
                if !nl.source.is_empty() {
                    collector.record_sources(region, mat_name, "nonlinear", &nl.source, &mat.source);
                }
                if let Some(c2) = &nl.chi2 {
                    collector.record_sources(
                        region,
                        mat_name,
                        "nonlinear.chi2",
                        &c2.source,
                        if nl.source.is_empty() { &mat.source } else { &nl.source },
                    );
                }
                if let Some(c3) = &nl.chi3 {
                    collector.record_sources(
                        region,
                        mat_name,
                        "nonlinear.chi3",
                        &c3.source,
                        if nl.source.is_empty() { &mat.source } else { &nl.source },
                    );
                }
                for &t in &check_temps {
                    if let Some(info) = nl.check_temperature(t).clamp {
                        collector.record_clamp(region, mat_name, "nonlinear", info);
                    }
                }
            }
        }
    }

    if let Some(lib) = ctx.library.as_ref() {
        for bc in &spec.bcs {
            let Some(mat_name) =
                bc.params.get("material").and_then(Value::as_str).map(str::trim).filter(|s| !s.is_empty())
            else {
                continue;
            };
            let Ok(mat) = lib.require(mat_name) else { continue };
            let scope = format!("bc:{}", bc.kind);
            if matches!(bc.kind.as_str(), "london_sheet" | "surface_impedance") {
                if let Some(sc) = &mat.superconducting {
                    collector.record_sources(&scope, mat_name, "superconducting", &sc.source, &mat.source);
                }
            }
            if tls_active {
                for (iface_name, layer) in [
                    ("interfaces.ma", &mat.interfaces.ma),
                    ("interfaces.ms", &mat.interfaces.ms),
                    ("interfaces.sa", &mat.interfaces.sa),
                ] {
                    if let Some(l) = layer {
                        collector.record_sources(&scope, mat_name, iface_name, &l.source, &mat.source);
                    }
                }
            }
        }
    }

    Ok(collector.audit)
}

/// Resolves each material assignment region key in `spec.materials` to its domain labels.
pub fn domain_names_by_label(spec: &ProblemSpec, ctx: &Ctx) -> Result<std::collections::BTreeMap<i32, String>, Error> {
    let mut out = std::collections::BTreeMap::new();
    for region in spec.materials.keys() {
        for l in ctx.resolver.domains(region)? {
            out.entry(l).or_insert_with(|| region.clone());
        }
    }
    Ok(out)
}

fn map_interface_layer(layer: &femcore::material::InterfaceLayer) -> TlsInterfaceSpec {
    TlsInterfaceSpec { thickness_m: layer.thickness, eps_r: layer.eps_r, tan_delta: layer.tan_delta_tls_0 }
}

/// Resolves `[interfaces.{ma,ms,sa}]` TLS surface-loss parameters for a named material from `ctx.library`.
pub fn tls_interface_from_material_name(name: &str, ctx: &Ctx) -> Option<TlsInterfaces> {
    let trimmed = name.trim();
    if trimmed.is_empty() {
        return None;
    }
    let lib = ctx.library.as_ref()?;
    let mat = lib.get(trimmed)?;
    let out = TlsInterfaces {
        ma: mat.interfaces.ma.as_ref().map(map_interface_layer),
        ms: mat.interfaces.ms.as_ref().map(map_interface_layer),
        sa: mat.interfaces.sa.as_ref().map(map_interface_layer),
    };
    if out.is_empty() {
        None
    } else {
        Some(out)
    }
}

/// Resolves `[interfaces.{ma,ms,sa}]` TLS surface-loss parameters from named/oriented domain materials in
/// `spec.materials` (and any BC carrying a `"material"` parameter, such as `surface_impedance` or `london_sheet`)
/// via `ctx.library`.
pub fn tls_interfaces_from_spec(spec: &ProblemSpec, ctx: &Ctx) -> TlsInterfaces {
    let mut out = TlsInterfaces::default();
    let mut merge = |ifaces: TlsInterfaces| {
        if out.ma.is_none() {
            out.ma = ifaces.ma;
        }
        if out.ms.is_none() {
            out.ms = ifaces.ms;
        }
        if out.sa.is_none() {
            out.sa = ifaces.sa;
        }
    };
    for assign in spec.materials.values() {
        let mat_name = assign.library_name();
        if let Some(ifaces) = mat_name.and_then(|n| tls_interface_from_material_name(n, ctx)) {
            merge(ifaces);
        }
    }
    for bc in &spec.bcs {
        if let Some(ifaces) =
            bc.params.get("material").and_then(Value::as_str).and_then(|n| tls_interface_from_material_name(n, ctx))
        {
            merge(ifaces);
        }
    }
    out
}

fn prop_value_to_m3(v: &PropValue) -> femcore::material::M3 {
    match v {
        PropValue::Scalar(s) => femcore::material::iso_tensor(*s),
        PropValue::Diag([x, y, z]) => [[*x, 0.0, 0.0], [0.0, *y, 0.0], [0.0, 0.0, *z]],
        PropValue::Sym6([xx, yy, zz, xy, xz, yz]) => [[*xx, *xy, *xz], [*xy, *yy, *yz], [*xz, *yz, *zz]],
        PropValue::Matrix(mat) => symmetrize_m3(mat),
        PropValue::Matrix3x6(_) => [[0.0; 3]; 3],
    }
}

fn mul_m3(a: &femcore::material::M3, b: &femcore::material::M3) -> femcore::material::M3 {
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                out[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    out
}

fn symmetrize_m3(a: &femcore::material::M3) -> femcore::material::M3 {
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = 0.5 * (a[i][j] + a[j][i]);
        }
    }
    out
}

fn set_inline_tensor(
    m: &mut Materials,
    region: &str,
    labels: &[i32],
    name: &str,
    tensor: femcore::material::Tensor,
) -> Result<(), Error> {
    for &l in labels {
        let an = m.aniso.entry(l).or_default();
        match name {
            "eps_r" => an.permittivity = Some(tensor.clone()),
            "eps_r_im" => an.permittivity_im = Some(tensor.clone()),
            "mu_r" => an.permeability = Some(tensor.clone()),
            "mu_r_im" => an.permeability_im = Some(tensor.clone()),
            "k" => an.conductivity = Some(tensor.clone()),
            "sigma" => {
                an.electrical_conductivity = Some(tensor.clone());
                if an.conductivity.is_none() {
                    an.conductivity = Some(tensor.clone());
                }
            }
            "alpha" => an.expansion = Some(tensor.clone()),
            "residual_stress" => an.residual_stress = Some(tensor.clone()),
            _ => {
                return Err(Error::invalid(format!(
                    "region '{region}': property '{name}' must be a scalar number, not a tensor"
                )));
            }
        }
    }
    Ok(())
}

fn decode_eo_state(spec: &ProblemSpec) -> Result<EoState, Error> {
    let raw = spec.params.get("eo_state").or_else(|| spec.study.params.get("eo_state")).filter(|v| !v.is_null());
    let Some(val) = raw else {
        return Ok(EoState::Clamped);
    };
    let s =
        val.as_str().ok_or_else(|| Error::invalid("parameter 'eo_state' must be a string ('clamped' or 'free')"))?;
    EoState::parse(s).map_err(Error::invalid)
}

fn m3_to_sym_tensor(m: &femcore::material::M3) -> femcore::material::Tensor {
    femcore::material::Tensor::Symmetric {
        xx: m[0][0],
        yy: m[1][1],
        zz: m[2][2],
        xy: m[0][1],
        yz: m[1][2],
        xz: m[0][2],
    }
}

fn is_isotropic_m3(m: &femcore::material::M3) -> bool {
    let scale = m[0][0].abs().max(m[1][1]).abs().max(m[2][2].abs()).max(1.0);
    (m[0][0] - m[1][1]).abs() + (m[1][1] - m[2][2]).abs() + m[0][1].abs() + m[0][2].abs() + m[1][2].abs()
        < 1e-12 * scale
}

#[allow(clippy::too_many_arguments)]
fn named(
    m: &mut Materials,
    region: &str,
    labels: &[i32],
    name: &str,
    euler: [f64; 3],
    ctx: &Ctx,
    freq_hz: Option<f64>,
    temp_k: Option<f64>,
    props: &[PropDesc],
    is_quasi_static_electro: bool,
    physics: &str,
    eo_state: EoState,
) -> Result<(), Error> {
    use femcore::material::{Class, Tensor};
    let lib = ctx.library.as_ref().ok_or_else(|| {
        Error::Unsupported(format!(
            "region '{region}': the material '{name}' needs a material library, and this run has none; give the properties as numbers"
        ))
    })?;
    let mat = lib.require(name).map_err(|e| Error::invalid(format!("region '{region}': {e}")))?;
    let wants = |p: &str| props.iter().any(|d| d.name == p);
    let mut legacy = mat.legacy_scalars();
    if temp_k.is_some() {
        if let Some(cp) = mat.specific_heat_at(temp_k) {
            legacy.insert("Cp".into(), cp);
        }
        if let Some(kt) = mat.thermal_conductivity_at(temp_k) {
            if let Some(s) = kt.as_scalar() {
                legacy.insert("k".into(), s);
            } else {
                legacy.remove("k");
            }
        }
        if let Some(at) = mat.thermal_expansion_at(temp_k) {
            if let Some(s) = at.as_scalar() {
                legacy.insert("alpha".into(), s);
            } else {
                legacy.remove("alpha");
            }
        }
        if let Some(st) = mat.electrical_conductivity_at(temp_k) {
            if let Some(s) = st.as_scalar() {
                legacy.insert("sigma".into(), s);
            } else {
                legacy.remove("sigma");
            }
        }
    }
    for (k, v) in &legacy {
        if wants(k)
            || (wants("eps_r")
                && (matches!(k.as_str(), "tan_delta" | "eps_r_im") || (k == "sigma" && physics != "sms")))
        {
            for &l in labels {
                m.set(l, k, *v);
            }
        }
    }
    let mut an = mat.anisotropy_with_eo_state(euler, eo_state);
    if temp_k.is_some() {
        if let Some(kt) = mat.thermal_conductivity_at(temp_k) {
            an.conductivity = Some(m3_to_sym_tensor(&kt.matrix()));
        }
        if let Some(at) = mat.thermal_expansion_at(temp_k) {
            an.expansion = Some(m3_to_sym_tensor(&at.matrix()));
        }
        if wants("E") {
            if let Some(ref el) = mat.elastic {
                let (s_c, _) = el.stiffness_scale_checked(temp_k);
                if (s_c - 1.0).abs() > 0.0 {
                    for &l in labels {
                        if let Some(e_val) = m.get(l, "E") {
                            m.set(l, "E", e_val * s_c);
                        }
                    }
                    if let Some(femcore::material::Stiffness::General(ref mut c6)) = an.stiffness {
                        for row in c6.iter_mut() {
                            for v in row.iter_mut() {
                                *v *= s_c;
                            }
                        }
                    }
                }
            }
            if let Some(ref ve) = mat.viscoelastic {
                if ve.viscosity_t.is_some() {
                    let (v6, _) = ve.viscosity_at_checked(temp_k);
                    an.viscosity = Some(v6);
                }
            }
        }
    }
    // what the kernels read as scalars stays scalar: crystal data only where the material has a direction in it or is placed at an angle
    let tilted = euler.iter().any(|a| a.abs() > 1e-12);
    let elastic_aniso = mat.elastic.as_ref().is_some_and(|e| e.detect_class() != Class::Isotropic);
    let keep = |t: &Option<Tensor>, scalar: Option<f64>| -> Option<Tensor> {
        match (t, scalar) {
            (Some(_), Some(_)) if !tilted => None,
            (t, _) => t.clone(),
        }
    };
    let is_dfs_electro = physics == "dfs" && is_quasi_static_electro;
    let sig_t = mat.electrical.conductivity.as_ref().map(|tp| m3_to_sym_tensor(&tp.matrix()));
    an.electrical_conductivity = if wants("sigma") || (wants("eps_r") && physics != "sms") {
        keep(&sig_t, legacy.get("sigma").copied())
    } else {
        None
    };
    an.conductivity = if wants("k") && !is_dfs_electro {
        keep(&an.conductivity, legacy.get("k").copied())
    } else if wants("sigma") || (wants("eps_r") && (!wants("k") || is_dfs_electro) && physics != "sms") {
        let sig_t = mat
            .electrical_conductivity_at(temp_k)
            .or_else(|| mat.electrical.conductivity.clone())
            .map(|tp| m3_to_sym_tensor(&tp.matrix()));
        keep(&sig_t, legacy.get("sigma").copied())
    } else {
        None
    };
    an.expansion = if wants("alpha") { keep(&an.expansion, legacy.get("alpha").copied()) } else { None };
    if !wants("residual_stress") {
        an.residual_stress = None;
    }
    an.permittivity = if wants("eps_r") { keep(&an.permittivity, legacy.get("eps_r").copied()) } else { None };
    if !wants("E") {
        an.stiffness = None;
        an.viscosity = None;
        an.piezo_e = None;
        an.loss_factor = None;
        an.cryo_qm_floor = None;
        an.stiffness_t = None;
        an.viscosity_t = None;
    } else if !elastic_aniso && !tilted {
        an.stiffness = None;
    }
    if !wants("eps_r") {
        an.permittivity = None;
        an.permittivity_im = None;
        an.permeability = None;
        an.permeability_im = None;
        an.gyrotropy = None;
        an.gyrotropy_im = None;
        an.mu_gyrotropy = None;
        an.mu_gyrotropy_im = None;
        an.nonlinear = None;
    } else {
        // Optical dispersion applies at optical/THz wavelengths (<= 300 um, f >= 1 THz) or when a material
        // defines [optical] without a microwave [dielectric] or [electrical] section, never for quasi-static studies.
        let has_em_section =
            mat.dielectric.is_some() || mat.electrical.permittivity.is_some() || mat.electrical.conductivity.is_some();
        if let (false, Some(opt), Some(lambda)) =
            (is_quasi_static_electro, &mat.optical, ctx.wavelength.filter(|&lam| lam <= 3e-4 || !has_em_section))
        {
            an.permittivity_im = None;
            an.electrical_conductivity = None;
            for &l in labels {
                m.set(l, "sigma", 0.0);
            }
            let eps_cryst = mat
                .optical_permittivity(lambda, temp_k, [0.0; 3])
                .map_err(|e| Error::invalid(format!("region '{region}': {e}")))?;
            let eps_glob = mat
                .optical_permittivity(lambda, temp_k, euler)
                .map_err(|e| Error::invalid(format!("region '{region}': {e}")))?;
            if let Some(g_cryst) =
                opt.gyrotropy_crystal(lambda).map_err(|e| Error::invalid(format!("region '{region}': {e}")))?
            {
                let g_re = [g_cryst[0].re, g_cryst[1].re, g_cryst[2].re];
                let g_im = [g_cryst[0].im, g_cryst[1].im, g_cryst[2].im];
                if g_re.iter().any(|&v| v != 0.0) {
                    an.gyrotropy = Some(g_re);
                }
                if g_im.iter().any(|&v| v != 0.0) {
                    an.gyrotropy_im = Some(g_im);
                }
            }
            let re_cryst = symmetrize_m3(&[
                [eps_cryst[0][0].re, eps_cryst[0][1].re, eps_cryst[0][2].re],
                [eps_cryst[1][0].re, eps_cryst[1][1].re, eps_cryst[1][2].re],
                [eps_cryst[2][0].re, eps_cryst[2][1].re, eps_cryst[2][2].re],
            ]);
            let re_glob = symmetrize_m3(&[
                [eps_glob[0][0].re, eps_glob[0][1].re, eps_glob[0][2].re],
                [eps_glob[1][0].re, eps_glob[1][1].re, eps_glob[1][2].re],
                [eps_glob[2][0].re, eps_glob[2][1].re, eps_glob[2][2].re],
            ]);
            if is_isotropic_m3(&re_glob) {
                for &l in labels {
                    m.set(l, "eps_r", re_glob[0][0]);
                }
                an.permittivity = None;
            } else {
                an.permittivity = Some(m3_to_sym_tensor(&re_cryst));
            }
            // In exp(+i omega t), passive symmetric optical loss (n - i k)^2 has Im(eps_sym) <= 0, so loss magnitude is -Im(eps_sym).
            let im_cryst = symmetrize_m3(&[
                [-eps_cryst[0][0].im, -eps_cryst[0][1].im, -eps_cryst[0][2].im],
                [-eps_cryst[1][0].im, -eps_cryst[1][1].im, -eps_cryst[1][2].im],
                [-eps_cryst[2][0].im, -eps_cryst[2][1].im, -eps_cryst[2][2].im],
            ]);
            let im_glob = symmetrize_m3(&[
                [-eps_glob[0][0].im, -eps_glob[0][1].im, -eps_glob[0][2].im],
                [-eps_glob[1][0].im, -eps_glob[1][1].im, -eps_glob[1][2].im],
                [-eps_glob[2][0].im, -eps_glob[2][1].im, -eps_glob[2][2].im],
            ]);
            let max_re = re_cryst.iter().flatten().fold(1.0_f64, |a, v| a.max(v.abs()));
            let lossy = im_cryst.iter().flatten().any(|z| z.abs() > 1e-12 * max_re);
            if lossy {
                if is_isotropic_m3(&im_glob) && an.permittivity.is_none() {
                    for &l in labels {
                        m.set(l, "eps_r_im", im_glob[0][0]);
                    }
                    an.permittivity_im = None;
                } else {
                    an.permittivity_im = Some(m3_to_sym_tensor(&im_cryst));
                }
            }
        } else if let Some((re_cryst, im_cryst)) =
            mat.complex_microwave_permittivity(freq_hz, temp_k, None, false, [0.0; 3])
        {
            let re_glob = femcore::material::tensor_global(&m3_to_sym_tensor(&re_cryst), euler);
            if is_isotropic_m3(&re_glob) {
                for &l in labels {
                    m.set(l, "eps_r", re_glob[0][0]);
                }
                an.permittivity = None;
            } else {
                an.permittivity = Some(m3_to_sym_tensor(&re_cryst));
            }
            let has_im = im_cryst.iter().flatten().any(|&v| v.abs() > 1e-15);
            if has_im {
                let im_glob = femcore::material::tensor_global(&m3_to_sym_tensor(&im_cryst), euler);
                if is_isotropic_m3(&im_glob) && an.permittivity.is_none() {
                    for &l in labels {
                        m.set(l, "eps_r_im", im_glob[0][0]);
                        if re_glob[0][0].abs() > 0.0 {
                            m.set(l, "tan_delta", im_glob[0][0] / re_glob[0][0]);
                        }
                    }
                    an.permittivity_im = None;
                } else {
                    an.permittivity_im = Some(m3_to_sym_tensor(&im_cryst));
                }
            } else {
                an.permittivity_im = None;
            }
        }
    }
    if !wants("eps_r") && !wants("E") {
        an.photoelastic = None;
        an.electro_optic = None;
    } else if !wants("eps_r") {
        an.electro_optic = None;
    }
    if an.stiffness.is_some()
        || an.viscosity.is_some()
        || an.piezo_e.is_some()
        || an.photoelastic.is_some()
        || an.electro_optic.is_some()
        || an.conductivity.is_some()
        || an.electrical_conductivity.is_some()
        || an.permittivity.is_some()
        || an.permittivity_im.is_some()
        || an.permeability.is_some()
        || an.permeability_im.is_some()
        || an.expansion.is_some()
        || an.residual_stress.is_some()
        || an.nonlinear.is_some()
        || an.loss_factor.is_some()
        || an.cryo_qm_floor.is_some()
        || an.stiffness_t.is_some()
        || an.viscosity_t.is_some()
        || an.is_non_symmetric()
    {
        for &l in labels {
            m.aniso.insert(l, an.clone());
        }
    }
    Ok(())
}

/// A condition of the problem with its selector resolved to numbers: boundary numbers when the descriptor says `Boundary`, domain
/// numbers when it says `Domain`.
#[derive(Clone, Debug, PartialEq)]
pub struct ResolvedBc {
    pub kind: String,
    pub labels: Vec<i32>,
    pub applies: Applies,
    pub params: Value,
}

/// Resolves the `on` selector of every condition. A selector that matches nothing is an error, naming the selector.
pub fn resolve_conditions(bcs: &[BcSpec], kinds: &[BcDesc], ctx: &Ctx) -> Result<Vec<ResolvedBc>, Error> {
    let mut out = vec![];
    for bc in bcs {
        let d = kinds
            .iter()
            .find(|k| k.kind == bc.kind)
            .ok_or_else(|| Error::Unsupported(format!("no condition '{}'", bc.kind)))?;
        let labels = match d.applies {
            Applies::Boundary => ctx.resolver.boundaries(&bc.on)?,
            Applies::Domain => ctx.resolver.domains(&bc.on)?,
        };
        if labels.is_empty() {
            return Err(Error::invalid(format!("condition '{}' on '{}' selects nothing", bc.kind, bc.on)));
        }
        out.push(ResolvedBc { kind: bc.kind.clone(), labels, applies: d.applies, params: bc.params.clone() });
    }
    Ok(out)
}

/// Names the regions a problem gives materials to, for the physics' `sizing`: region `i` of the result is label `i + 1` of the returned
/// `Materials`. Needs no mesh. A region key that is a pattern (`sapphire*`) stays one entry; the mesher resolves the pattern.
pub fn materials_by_region(
    spec: &ProblemSpec,
    library: Option<&std::sync::Arc<femcore::material::Library>>,
    wavelength: Option<f64>,
    props: &[PropDesc],
) -> Result<(Vec<String>, Materials), Error> {
    struct Index(Vec<String>);
    impl crate::physics::LabelResolver for Index {
        fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
            self.0.iter().position(|r| r == region).map(|i| vec![i as i32 + 1]).ok_or_else(|| Error::invalid(region))
        }
        fn boundaries(&self, selector: &str) -> Result<Vec<i32>, Error> {
            Err(Error::invalid(selector))
        }
    }
    let names: Vec<String> = spec.materials.keys().cloned().collect();
    let resolver = Index(names.clone());
    let mut ctx = Ctx::new(&resolver);
    ctx.library = library.cloned();
    ctx.wavelength = wavelength;
    let m = materials_by_label(spec, &ctx, props)?;
    Ok((names, m))
}

/// Summarizes which permittivity model (`optical` Sellmeier/dispersion vs RF/microwave `[dielectric]`)
/// was active for each library-backed region in `spec` (`AX-8`).
pub fn describe_permittivity_choices(spec: &ProblemSpec, ctx: &Ctx, props: &[PropDesc]) -> Vec<PermittivityChoice> {
    let Some(lib) = ctx.library.as_ref() else {
        return Vec::new();
    };
    if !props.iter().any(|d| d.name == "eps_r") {
        return Vec::new();
    }
    let is_quasi_static_electro =
        (spec.physics == "dfs" && spec.study.kind == "electrostatic") || spec.physics == "sms";
    let freq_hz = effective_freq_hz(spec, ctx, is_quasi_static_electro);
    let temp_k = effective_temp_k(spec, ctx);
    let piezo_active = spec.physics != "sms"
        || spec.study.kind == "driven"
        || spec.params.get("piezoelectric").and_then(Value::as_str) == Some("on")
        || (spec.params.get("piezoelectric").and_then(Value::as_str) != Some("off")
            && spec.bcs.iter().any(|bc| {
                matches!(
                    bc.kind.as_str(),
                    "ground" | "potential" | "surface_charge" | "floating_potential" | "terminal" | "conductor"
                )
            }));
    if spec.physics == "sms" && !piezo_active {
        return Vec::new();
    }

    let mut out = Vec::new();
    for (region, assign) in &spec.materials {
        let Some((mat_name, euler)) = assign.library_ref() else {
            continue;
        };
        let Ok(mat) = lib.require(mat_name) else {
            continue;
        };
        let overrides_eps = assign.inline_overrides().is_some_and(|o| o.contains_key("eps_r"));
        let has_em_section =
            mat.dielectric.is_some() || mat.electrical.permittivity.is_some() || mat.electrical.conductivity.is_some();
        let has_both = mat.optical.is_some() && has_em_section;
        if overrides_eps {
            continue;
        }
        if let (false, Some(opt), Some(lambda)) =
            (is_quasi_static_electro, &mat.optical, ctx.wavelength.filter(|&lam| lam <= 3e-4 || !has_em_section))
        {
            if let Ok(eps_cryst) = mat.optical_permittivity(lambda, temp_k, euler) {
                let eps_xx = eps_cryst[0][0].re;
                let eps_zz = eps_cryst[2][2].re;
                let n0 = opt.nk(0, lambda, temp_k).ok().map(|v| v.0);
                let model_tag = match &opt.axes {
                    femcore::material::optics::Axes::Isotropic(ax) => match ax.dispersion {
                        femcore::material::optics::Dispersion::Sellmeier { .. } => "Sellmeier",
                        femcore::material::optics::Dispersion::Cauchy { .. } => "Cauchy",
                        femcore::material::optics::Dispersion::Schott { .. } => "Schott",
                        femcore::material::optics::Dispersion::Herzberger { .. } => "Herzberger",
                        femcore::material::optics::Dispersion::RiiFormula4 { .. } => "RII-4",
                        femcore::material::optics::Dispersion::RiiFormula5 { .. } => "RII-5",
                        femcore::material::optics::Dispersion::RiiFormula6 { .. } => "RII-6",
                        femcore::material::optics::Dispersion::Oscillators { .. } => "Drude-Lorentz",
                        femcore::material::optics::Dispersion::Tabulated { .. } => "tabulated",
                        femcore::material::optics::Dispersion::Constant { .. } => "constant",
                    },
                    _ => "anisotropic",
                };
                let lam_um = lambda * 1e6;
                let val_desc = if (eps_xx - eps_zz).abs() <= 1e-6 * eps_xx.abs().max(1.0) {
                    if let Some(n) = n0 {
                        format!("n={n:.5}, eps_r={eps_xx:.5}")
                    } else {
                        format!("eps_r={eps_xx:.5}")
                    }
                } else {
                    format!("eps_xx={eps_xx:.5}, eps_zz={eps_zz:.5}")
                };
                out.push(PermittivityChoice {
                    region: region.clone(),
                    material: mat.name.clone(),
                    model: "optical".into(),
                    has_both_optical_and_rf: has_both,
                    summary: format!("optical ({model_tag}) @ lambda={lam_um:.4} um ({val_desc})"),
                });
                continue;
            }
        }
        if let Some((re, _)) = mat.complex_microwave_permittivity(freq_hz, temp_k, None, false, euler) {
            let eps_xx = re[0][0];
            let eps_zz = re[2][2];
            let which = mat.dielectric.as_ref().map_or("electrical.permittivity", |d| {
                if d.eps_clamped.is_some() {
                    "dielectric.eps_clamped"
                } else if d.eps_free.is_some() {
                    "dielectric.eps_free"
                } else {
                    "dielectric.eps_r"
                }
            });
            let val_desc = if (eps_xx - eps_zz).abs() <= 1e-6 * eps_xx.abs().max(1.0) {
                format!("eps_r={eps_xx:.5}")
            } else {
                format!("eps_xx={eps_xx:.5}, eps_zz={eps_zz:.5}")
            };
            let f_desc = freq_hz.map_or_else(|| "quasi-static".into(), |f| format!("f={f:.4e} Hz"));
            out.push(PermittivityChoice {
                region: region.clone(),
                material: mat.name.clone(),
                model: "dielectric".into(),
                has_both_optical_and_rf: has_both,
                summary: format!("RF/microwave {which} @ {f_desc} ({val_desc})"),
            });
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::physics::LabelResolver;
    use crate::schema::params_schema;
    use crate::validate::check_params;
    use serde_json::json;
    use std::path::Path;
    use std::sync::{Arc, OnceLock};

    fn shared_test_library() -> Arc<femcore::material::Library> {
        static LIB: OnceLock<Arc<femcore::material::Library>> = OnceLock::new();
        Arc::clone(LIB.get_or_init(|| {
            let lib_dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../materials");
            #[cfg(not(miri))]
            let lib = femcore::material::Library::load_dir(&lib_dir).expect("load material library");
            #[cfg(miri)]
            let lib = {
                // Concise format-2 fixtures (without long citations or large tabulated arrays)
                // so Miri tests the exact material decoding logic without spending minutes in TOML parsing.
                let fixtures: &[(&str, &str)] = &[
                    (
                        "silicon_4k",
                        "format = 2\nname = \"silicon_4k\"\nreference_temperature = \"4.0 K\"\n\
                        [dielectric]\neps_clamped = 11.45\nloss_tangent = 2.0e-7\n\
                        [interfaces.sa]\noxide = \"SiO2\"\nthickness = \"2.0 nm\"\neps_r = 3.9\ntan_delta_tls_0 = 1.5e-3\ne_crit = \"15 V/m\"\n\
                        [interfaces.ms]\noxide = \"Si/AlOx\"\nthickness = \"2.0 nm\"\neps_r = 9.8\ntan_delta_tls_0 = 1.5e-3\ne_crit = \"10.0 V/m\"\n",
                    ),
                    (
                        "aluminium_sc_emft",
                        "format = 2\nname = \"aluminium_sc_emft\"\nreference_temperature = \"0.01 K\"\n\
                        [interfaces.ma]\noxide = \"AlOx\"\nthickness = \"3.0 nm\"\neps_r = 9.8\ntan_delta_tls_0 = 1.5e-3\ne_crit = \"10.0 V/m\"\n",
                    ),
                    (
                        "aluminum_nitride_piezomumps",
                        "format = 2\nname = \"aluminum_nitride_piezomumps\"\npoint_group = \"6mm\"\nreference_temperature = \"293.15 K\"\ndensity = \"3260 kg/m^3\"\n\
                        [elastic]\nunit = \"GPa\"\nE = 330.0\nnu = 0.24\n\
                        [dielectric]\neps_clamped = 9.5\nloss_tangent = 1.5e-3\n\
                        [piezoelectric]\nform = \"strain_charge\"\nunit = \"pC/N\"\nd31 = -2.0\nd33 = 4.5\nd15 = -3.6\n\
                        [optical]\nmodel = \"constant\"\nn = 2.02\nk = 0.0\n",
                    ),
                    (
                        "gold",
                        "format = 2\nname = \"gold\"\nkind = \"metal\"\npoint_group = \"isotropic\"\nreference_temperature = \"293.15 K\"\n\
                        [electrical]\nconductivity = 4.52e7\nconductivity_unit = \"S/m\"\n",
                    ),
                    (
                        "sapphire",
                        "format = 2\nname = \"sapphire\"\nkind = \"crystalline\"\npoint_group = \"-3m\"\ncrystal_setting = \"IEEE-1987\"\nreference_temperature = \"293.15 K\"\n\
                        [thermal]\nconductivity = { perp = 23.0, par = 25.8 }\nconductivity_unit = \"W/(m*K)\"\n\
                        [dielectric]\neps_clamped = { perp = 9.4, par = 11.5 }\nloss_tangent = 1.0e-5\n",
                    ),
                    (
                        "silicon",
                        "format = 2\nname = \"silicon\"\npoint_group = \"m-3m\"\nreference_temperature = \"293.15 K\"\n\
                        [dielectric]\neps_clamped = 11.7\nloss_tangent = 5.0e-6\n\
                        [optical]\nmodel = \"constant\"\nn = 3.48\nk = 0.0\n",
                    ),
                    (
                        "lithium_niobate_mgo",
                        "format = 2\nname = \"lithium_niobate_mgo\"\nkind = \"crystalline\"\npoint_group = \"3m\"\ncrystal_setting = \"IEEE-1987\"\nreference_temperature = \"294.15 K\"\n\
                        [dielectric]\neps_clamped = { perp = 44.3, par = 27.9 }\neps_free = { perp = 85.2, par = 28.7 }\nloss_tangent = 5.0e-4\n\
                        [electro_optic]\nwavelength = \"633 nm\"\nunit = \"pm/V\"\n\
                        [electro_optic.clamped]\nr13 = 8.6\nr22 = 3.4\nr33 = 28.6\nr51 = 28.0\n\
                        [electro_optic.free]\nr13 = 9.6\nr22 = 6.8\nr33 = 30.9\nr51 = 32.6\n",
                    ),
                    (
                        "silica",
                        "format = 2\nname = \"silica\"\nkind = \"amorphous\"\npoint_group = \"isotropic\"\nreference_temperature = \"293.15 K\"\n\
                        [dielectric]\neps_clamped = 3.75\nloss_tangent = 1.0e-4\n\
                        [optical]\nwavelength_unit = \"um\"\nrange = [0.21, 6.7]\nmodel = \"sellmeier\"\nB = [0.6961663, 0.4079426, 0.8974794]\nlambda0 = [0.0684043, 0.1162414, 9.896161]\n",
                    ),
                ];
                let texts: std::collections::BTreeMap<String, String> =
                    fixtures.iter().map(|(k, v)| ((*k).to_string(), (*v).to_string())).collect();
                let _ = &lib_dir;
                femcore::material::Library::default()
                    .with_texts(&texts)
                    .expect("load miri material subset")
            };
            Arc::new(lib)
        }))
    }

    struct DummyResolver;
    impl LabelResolver for DummyResolver {
        fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
            match region {
                "sub" => Ok(vec![1]),
                "vac" => Ok(vec![2]),
                other => Err(Error::invalid(format!("unknown region {other}"))),
            }
        }
        fn boundaries(&self, selector: &str) -> Result<Vec<i32>, Error> {
            match selector {
                "metal" => Ok(vec![10]),
                other => Err(Error::invalid(format!("unknown boundary {other}"))),
            }
        }
    }

    #[test]
    fn param_kind_numbers_validates_decodes_and_generates_schema() {
        let descs = vec![ParamDesc::numbers("freqs", "Frequencies", "Hz", "explicit frequency list")];
        let schema = params_schema(&descs);
        assert_eq!(schema["properties"]["freqs"]["type"], json!("array"));
        assert_eq!(schema["properties"]["freqs"]["items"], json!({ "type": "number" }));

        let val_ok = json!({ "freqs": [5.0e9, 6.0e9, 7.5e9] });
        check_params(&val_ok, &descs, "driven").expect("valid numbers array");
        let p = Params::new(&val_ok, &descs);
        assert!(p.has("freqs"));
        assert_eq!(p.numbers("freqs").unwrap(), vec![5.0e9, 6.0e9, 7.5e9]);
        assert_eq!(p.optional_numbers("freqs").unwrap(), Some(vec![5.0e9, 6.0e9, 7.5e9]));

        let val_empty = json!({});
        check_params(&val_empty, &descs, "driven").expect("omitted numbers array uses default");
        let p_empty = Params::new(&val_empty, &descs);
        assert!(!p_empty.has("freqs"));
        assert!(p_empty.numbers("freqs").unwrap().is_empty());
        assert_eq!(p_empty.optional_numbers("freqs").unwrap(), None);

        let val_bad = json!({ "freqs": [5.0e9, "oops"] });
        assert!(check_params(&val_bad, &descs, "driven").is_err());
        assert!(matches!(Params::new(&val_bad, &descs).numbers("freqs"), Err(Error::Invalid(_))));
        assert!(matches!(Params::new(&val_ok, &descs).number("missing"), Err(Error::Invalid(_))));
        assert!(matches!(Params::new(&val_ok, &descs).text("freqs"), Err(Error::Invalid(_))));
        assert!(matches!(
            Params::new(&json!({ "freqs": "not-an-array" }), &descs).numbers("freqs"),
            Err(Error::Invalid(_))
        ));
    }

    #[test]
    fn inline_loss_tangent_populates_complex_permittivity_and_rejects_negative() {
        let props = vec![PropDesc::new("eps_r", "Permittivity", "", PropKind::Tensor, &[], Some(1.0))];
        let mut spec = ProblemSpec::new("ems", 2, "cavity");
        spec.materials.insert(
            "sub".into(),
            MaterialAssign::Props([("eps_r".into(), 11.45), ("loss_tangent".into(), 1.0e-4)].into()),
        );
        let ctx = Ctx::new(&DummyResolver);
        let m = materials_by_label(&spec, &ctx, &props).expect("valid inline loss_tangent");
        assert!(m.has_complex_permittivity());
        let eps_im = m.get(1, "eps_r_im").expect("eps_r_im populated");
        assert!((eps_im - 11.45 * 1.0e-4).abs() < 1e-15);

        // Anisotropic tensor eps_r + tensor loss_tangent
        let mut spec_t = ProblemSpec::new("ems", 2, "cavity");
        spec_t.materials.insert(
            "sub".into(),
            MaterialAssign::PropsTensor(
                [
                    ("eps_r".into(), PropValue::Diag([9.4, 9.4, 11.6])),
                    ("loss_tangent".into(), PropValue::Diag([1e-5, 1e-5, 2e-5])),
                ]
                .into(),
            ),
        );
        let mt = materials_by_label(&spec_t, &ctx, &props).expect("valid tensor loss_tangent");
        assert!(mt.has_complex_permittivity());
        assert!(mt.aniso.get(&1).and_then(|a| a.permittivity_im.as_ref()).is_some());

        // Negative loss_tangent is rejected cleanly
        let mut spec_neg = ProblemSpec::new("ems", 2, "cavity");
        spec_neg.materials.insert(
            "sub".into(),
            MaterialAssign::Props([("eps_r".into(), 11.45), ("loss_tangent".into(), -1.0e-6)].into()),
        );
        assert!(materials_by_label(&spec_neg, &ctx, &props).is_err());
    }

    #[test]
    fn tls_interfaces_resolve_from_material_library() {
        let lib = shared_test_library();
        let mut ctx = Ctx::new(&DummyResolver);
        ctx.library = Some(lib);

        let si_ifaces = tls_interface_from_material_name("silicon_4k", &ctx).expect("silicon_4k has interfaces");
        assert!(si_ifaces.sa.is_some(), "silicon_4k [interfaces.sa]");
        assert!(si_ifaces.ms.is_some(), "silicon_4k [interfaces.ms]");
        assert_eq!(si_ifaces.ms.as_ref().unwrap().eps_r, 9.8);

        let al_ifaces =
            tls_interface_from_material_name("aluminium_sc_emft", &ctx).expect("aluminium_sc_emft has interfaces");
        assert!(al_ifaces.ma.is_some(), "aluminium_sc_emft [interfaces.ma]");

        let mut spec = ProblemSpec::new("ems", 2, "cavity");
        spec.materials.insert("sub".into(), MaterialAssign::Named("silicon_4k".into()));
        spec.bcs.push(BcSpec {
            on: "metal".into(),
            kind: "surface_impedance".into(),
            params: json!({ "material": "aluminium_sc_emft" }),
        });
        let combined = tls_interfaces_from_spec(&spec, &ctx);
        assert!(combined.ma.is_some());
        assert!(combined.ms.is_some());
        assert!(combined.sa.is_some());
    }

    #[test]
    fn sms_decode_keeps_piezo_on_isotropic_host_and_never_loads_optical_or_sigma() {
        let lib = shared_test_library();
        let mut ctx = Ctx::new(&DummyResolver);
        ctx.library = Some(lib);
        ctx.wavelength = Some(1.55e-6); // Must be ignored for sms!

        let sms_props = vec![
            PropDesc::new("E", "Young's modulus", "Pa", PropKind::Scalar, &[], None),
            PropDesc::new("nu", "Poisson's ratio", "", PropKind::Scalar, &[], None),
            PropDesc::new("rho", "Density", "kg/m^3", PropKind::Scalar, &[], None),
            PropDesc::new("eps_r", "Relative permittivity", "", PropKind::Tensor, &[], Some(1.0)),
        ];
        let mut spec = ProblemSpec::new("sms", 1, "eigenfrequency");
        spec.materials.insert("sub".into(), MaterialAssign::Named("aluminum_nitride_piezomumps".into()));
        spec.materials.insert("vac".into(), MaterialAssign::Named("gold".into()));
        let m = materials_by_label(&spec, &ctx, &sms_props).expect("decode sms materials");
        assert!(m.has_piezoelectric(), "piezo_e must survive even when E/nu and eps_r are isotropic");
        // Optical n^2 at 1.55 um is ~4.07, whereas dielectric eps_clamped is 9.5
        assert!((m.get(1, "eps_r").unwrap() - 9.5).abs() < 1e-12);
        // Electrical conductivity sigma from gold must not leak into sms
        assert!(m.get(2, "sigma").is_none());
        assert!(m.aniso.get(&2).and_then(|a| a.conductivity.as_ref()).is_none());

        // Non-mechanical physics (!wants("E")) strips piezo_e
        let dfs_props = vec![PropDesc::new("eps_r", "Permittivity", "", PropKind::Tensor, &[], Some(1.0))];
        let mut dfs_spec = ProblemSpec::new("dfs", 1, "electrostatic");
        dfs_spec.materials.insert("sub".into(), MaterialAssign::Named("aluminum_nitride_piezomumps".into()));
        let m_dfs = materials_by_label(&dfs_spec, &ctx, &dfs_props).expect("decode dfs materials");
        assert!(!m_dfs.has_piezoelectric());

        // Separate inline k and sigma tensors cleanly on the same domain, and keep sapphire thermal k out of dfs electrostatic
        let full_dfs_props = vec![
            PropDesc::new("eps_r", "Permittivity", "", PropKind::Tensor, &["electrostatic"], Some(1.0)),
            PropDesc::new("sigma", "Conductivity", "S/m", PropKind::Tensor, &["electrostatic"], Some(0.0)),
            PropDesc::new("k", "Thermal conductivity", "W/(m K)", PropKind::Tensor, &["heat_stationary"], None),
        ];
        let mut inline_map = std::collections::BTreeMap::new();
        inline_map.insert("k".into(), crate::spec::PropValue::Diag([20.0, 20.0, 30.0]));
        inline_map.insert("sigma".into(), crate::spec::PropValue::Diag([1e-5, 1e-5, 3e-5]));
        let mut sep_spec = ProblemSpec::new("dfs", 1, "electrostatic");
        sep_spec.materials.insert("sub".into(), MaterialAssign::PropsTensor(inline_map));
        sep_spec.materials.insert("vac".into(), MaterialAssign::Named("sapphire".into()));
        let m_sep = materials_by_label(&sep_spec, &ctx, &full_dfs_props).expect("decode separated k and sigma");
        let an1 = m_sep.aniso.get(&1).expect("domain 1 aniso");
        assert_eq!(an1.conductivity, Some(femcore::material::Tensor::Diagonal { x: 20.0, y: 20.0, z: 30.0 }));
        assert_eq!(
            an1.electrical_conductivity,
            Some(femcore::material::Tensor::Diagonal { x: 1e-5, y: 1e-5, z: 3e-5 })
        );
        let an2 = m_sep.aniso.get(&2).expect("sapphire aniso");
        assert_eq!(an2.electrical_conductivity, None);
        assert_eq!(an2.conductivity, None, "sapphire thermal k must not masquerade as sigma in electrostatic");
    }

    #[test]
    fn ux_e2_3_library_material_with_inline_overrides_roundtrips_and_preserves_base() {
        let lib = shared_test_library();

        // 1. {"material": "silicon", "loss_tangent": 1e-4} decodes eps_r = 11.45 and eps_r_im = 11.45 * 1e-4
        let raw_si = json!({
            "physics": "ems",
            "order": 2,
            "study": { "kind": "cavity", "f_search": 5.0e9 },
            "materials": {
                "sub": { "material": "silicon", "loss_tangent": 1.0e-4 },
                "vac": { "material": "lithium_niobate_mgo", "euler_deg": [0.0, 90.0, 0.0], "r33": 15.4e-12 }
            }
        });
        let spec: ProblemSpec = serde_json::from_value(raw_si.clone()).expect("deserialize MaterialAssign::Override");
        assert!(matches!(spec.materials.get("sub"), Some(MaterialAssign::Override { .. })));
        let ser = serde_json::to_value(&spec).expect("serialize MaterialAssign::Override");
        let roundtrip: ProblemSpec = serde_json::from_value(ser).expect("roundtrip MaterialAssign::Override");
        assert_eq!(spec, roundtrip);

        let ems_props = vec![
            PropDesc::new("eps_r", "Permittivity", "", PropKind::Tensor, &[], Some(1.0)),
            PropDesc::new("mu_r", "Permeability", "", PropKind::Tensor, &[], Some(1.0)),
        ];
        let mut ctx = Ctx::new(&DummyResolver);
        ctx.library = Some(lib.clone());
        ctx.frequency = Some(5.0e9);
        ctx.wavelength = Some(299_792_458.0 / 5.0e9);

        let m = materials_by_label(&spec, &ctx, &ems_props).expect("decode Override materials");
        let si_eps = m.get(1, "eps_r").expect("silicon base eps_r preserved");
        let si_im = m.get(1, "eps_r_im").expect("loss_tangent sets eps_r_im");
        assert!((si_eps - 11.7).abs() < 1e-6, "expected 11.7, got {si_eps}");
        assert!((si_im - si_eps * 1.0e-4).abs() < 1e-10, "expected {}, got {si_im}", si_eps * 1e-4);

        let ln_an = m.aniso.get(&2).expect("lithium niobate aniso preserved");
        assert_eq!(ln_an.euler_deg, [0.0, 90.0, 0.0]);
        assert!(ln_an.permittivity.is_some(), "permittivity preserved from library");
        let eo = ln_an.electro_optic.expect("electro_optic preserved and overridden");
        assert!((eo[2][2] - 15.4e-12).abs() < 1e-18);
        assert!(eo[0][2] > 0.0, "other crystal EO components (r13) preserved from library");

        // 2. Scalar eps_r override clears library anisotropic crystal permittivity tensor
        let mut sap_spec = ProblemSpec::new("ems", 2, "cavity");
        sap_spec.materials.insert(
            "sub".into(),
            MaterialAssign::Override {
                material: "sapphire".into(),
                euler_deg: None,
                overrides: [("eps_r".into(), crate::spec::PropValue::Scalar(12.0))].into(),
            },
        );
        let m_sap = materials_by_label(&sap_spec, &ctx, &ems_props).expect("sapphire scalar override");
        assert!((m_sap.get(1, "eps_r").unwrap() - 12.0).abs() < 1e-12);
        assert!(m_sap.aniso.get(&1).and_then(|a| a.permittivity.as_ref()).is_none());
    }

    #[test]
    fn ax_em_6_optical_only_custom_material_works_at_microwave_while_dual_materials_preserve_microwave_dielectric() {
        let base_lib = shared_test_library();
        let custom_texts = std::collections::BTreeMap::from([(
            "custom_opt_only".to_string(),
            r#"
format = 2
name = "custom_opt_only"
[optical]
model = "constant"
n = 1.6
k = 0.02
reference_temperature = "293.15 K"
"#
            .to_string(),
        )]);
        let custom_lib = base_lib.with_texts(&custom_texts).expect("add optical-only custom material");

        let ems_props = vec![
            PropDesc::new("eps_r", "Permittivity", "", PropKind::Tensor, &[], Some(1.0)),
            PropDesc::new("mu_r", "Permeability", "", PropKind::Tensor, &[], Some(1.0)),
        ];
        let mut ctx = Ctx::new(&DummyResolver);
        ctx.library = Some(Arc::new(custom_lib));
        ctx.frequency = Some(10.0e9);
        ctx.wavelength = Some(299_792_458.0 / 10.0e9); // 3 cm >> 300 um

        let mut spec = ProblemSpec::new("ems", 2, "driven");
        spec.materials.insert("sub".into(), MaterialAssign::Named("custom_opt_only".into()));
        spec.materials.insert("vac".into(), MaterialAssign::Named("silicon".into()));

        let m = materials_by_label(&spec, &ctx, &ems_props).expect("decode optical-only at microwave");
        // (1.6 - 0.02i)^2 = (2.56 - 0.0004) - i*(0.064)
        assert!((m.get(1, "eps_r").unwrap() - (1.6 * 1.6 - 0.02 * 0.02)).abs() < 1e-12);
        assert!((m.get(1, "eps_r_im").unwrap() - (2.0 * 1.6 * 0.02)).abs() < 1e-12);
        // silicon still uses microwave [dielectric] (11.7), NOT [optical] (3.48^2 ~ 12.1)
        assert!((m.get(2, "eps_r").unwrap() - 11.7).abs() < 1e-6);
    }

    #[test]
    fn e2_tan_delta_aliases_loss_tangent_and_populates_eps_r_im() {
        let ems_props = vec![
            PropDesc::new("eps_r", "Permittivity", "", PropKind::Tensor, &[], Some(1.0)),
            PropDesc::new("eps_r_im", "Imaginary permittivity", "", PropKind::Tensor, &[], Some(0.0)),
            PropDesc::new("loss_tangent", "Loss tangent", "", PropKind::Tensor, &[], Some(0.0)),
            PropDesc::new("mu_r", "Permeability", "", PropKind::Tensor, &[], Some(1.0)),
        ];
        let mut ctx = Ctx::new(&DummyResolver);

        // 1. Scalar Props map {"eps_r": 3.48, "tan_delta": 0.0037}
        let mut spec_props = ProblemSpec::new("ems", 2, "driven");
        spec_props
            .materials
            .insert("sub".into(), MaterialAssign::Props([("eps_r".into(), 3.48), ("tan_delta".into(), 0.0037)].into()));
        let m_props = materials_by_label(&spec_props, &ctx, &ems_props).expect("Props tan_delta");
        let expected_im = 3.48 * 0.0037;
        assert!((m_props.get(1, "eps_r_im").unwrap() - expected_im).abs() < 1e-12);
        assert!((m_props.get(1, "loss_tangent").unwrap() - 0.0037).abs() < 1e-12);

        // 2. PropsTensor scalar {"eps_r": 3.48, "tan_delta": 0.0037}
        let mut spec_tensor = ProblemSpec::new("ems", 2, "driven");
        spec_tensor.materials.insert(
            "sub".into(),
            MaterialAssign::PropsTensor(
                [("eps_r".into(), PropValue::Scalar(3.48)), ("tan_delta".into(), PropValue::Scalar(0.0037))].into(),
            ),
        );
        let m_tensor = materials_by_label(&spec_tensor, &ctx, &ems_props).expect("PropsTensor tan_delta");
        assert!((m_tensor.get(1, "eps_r_im").unwrap() - expected_im).abs() < 1e-12);

        // 3. Negative tan_delta rejected cleanly
        let mut spec_neg = ProblemSpec::new("ems", 2, "driven");
        spec_neg
            .materials
            .insert("sub".into(), MaterialAssign::Props([("eps_r".into(), 3.48), ("tan_delta".into(), -0.01)].into()));
        assert!(materials_by_label(&spec_neg, &ctx, &ems_props).is_err());

        // 4. AX-8 + FR-E2-4 check: silica provenance + clamped vs free EO tensor on lithium_niobate_mgo
        ctx.library = Some(shared_test_library());
        ctx.wavelength = Some(1.55e-6);
        ctx.frequency = Some(299_792_458.0 / 1.55e-6);

        let mut opt_spec = ProblemSpec::new("ems", 2, "modes");
        opt_spec.materials.insert("sub".into(), MaterialAssign::Named("silica".into()));
        let choices = describe_permittivity_choices(&opt_spec, &ctx, &ems_props);
        assert_eq!(choices.len(), 1);
        assert_eq!(choices[0].model, "optical");
        assert!(choices[0].has_both_optical_and_rf);
        assert!(choices[0].summary.contains("Sellmeier"), "{}", choices[0].summary);

        let mut eo_clamped = ProblemSpec::new("ems", 2, "modes");
        eo_clamped.materials.insert("sub".into(), MaterialAssign::Named("lithium_niobate_mgo".into()));
        let m_clamped = materials_by_label(&eo_clamped, &ctx, &ems_props).unwrap();
        let mut eo_free = eo_clamped.clone();
        eo_free.params = json!({ "eo_state": "free" });
        let m_free = materials_by_label(&eo_free, &ctx, &ems_props).unwrap();
        let r33_clamped = m_clamped.aniso[&1].electro_optic.unwrap()[2][2];
        let r33_free = m_free.aniso[&1].electro_optic.unwrap()[2][2];
        assert!(r33_free > r33_clamped, "expected free r33 ({r33_free}) > clamped r33 ({r33_clamped})");
    }

    #[test]
    fn ux_e3_2_faraday_rotation_deg_per_cm_converts_to_gyrotropy() {
        let lib = shared_test_library();
        let ems_props = vec![
            PropDesc::new("eps_r", "Permittivity", "", PropKind::Tensor, &[], Some(1.0)),
            PropDesc::new("mu_r", "Permeability", "", PropKind::Tensor, &[], Some(1.0)),
        ];
        let lam0 = 1.55e-6;
        let freq = 299_792_458.0 / lam0;
        let theta_deg_cm = 4500.0;
        let mut ctx = Ctx::new(&DummyResolver);
        ctx.library = Some(lib);
        ctx.frequency = Some(freq);
        ctx.wavelength = Some(lam0);

        // 1. Scalar inline faraday_rotation_deg_per_cm maps to +z gyrotropy
        let mut spec_scalar = ProblemSpec::new("ems", 2, "modes");
        spec_scalar.materials.insert(
            "sub".into(),
            MaterialAssign::Props(
                [("eps_r".into(), 4.84), ("faraday_rotation_deg_per_cm".into(), theta_deg_cm)].into(),
            ),
        );
        let m_scalar = materials_by_label(&spec_scalar, &ctx, &ems_props).expect("decode scalar faraday rotation");
        let n = 4.84_f64.sqrt();
        let expected_g = n * lam0 * (theta_deg_cm * std::f64::consts::PI / 180.0 * 100.0) / std::f64::consts::PI;
        let g_scalar = m_scalar.aniso.get(&1).and_then(|a| a.gyrotropy).expect("scalar gyrotropy set");
        assert_eq!(g_scalar[0], 0.0);
        assert_eq!(g_scalar[1], 0.0);
        assert!((g_scalar[2] - expected_g).abs() < 1e-12);

        // 2. 3-vector Diag([0, theta, 0]) and Override on named material
        let mut spec_diag = ProblemSpec::new("ems", 2, "modes");
        spec_diag.materials.insert(
            "sub".into(),
            MaterialAssign::Override {
                material: "silicon".into(),
                euler_deg: None,
                overrides: [(
                    "faraday_rotation_deg_per_cm".into(),
                    crate::spec::PropValue::Diag([0.0, -theta_deg_cm, 0.0]),
                )]
                .into(),
            },
        );
        let m_diag = materials_by_label(&spec_diag, &ctx, &ems_props).expect("decode diag override faraday");
        let n_si = m_diag.get(1, "eps_r").unwrap().sqrt();
        let expected_gy = n_si * lam0 * (-theta_deg_cm * 100.0 / 180.0);
        let g_diag = m_diag.aniso.get(&1).and_then(|a| a.gyrotropy).expect("diag gyrotropy set");
        assert!((g_diag[1] - expected_gy).abs() < 1e-12);

        // 3. Missing frequency/wavelength returns clear error
        let no_freq_ctx = Ctx::new(&DummyResolver);
        assert!(materials_by_label(&spec_scalar, &no_freq_ctx, &ems_props).is_err());

        // 4. Simultaneous faraday_rotation_deg_per_cm and gyrotropy rejected
        let mut spec_conflict = ProblemSpec::new("ems", 2, "modes");
        spec_conflict.materials.insert(
            "sub".into(),
            MaterialAssign::Props(
                [("eps_r".into(), 4.84), ("faraday_rotation_deg_per_cm".into(), 100.0), ("gyrotropy".into(), 0.01)]
                    .into(),
            ),
        );
        assert!(materials_by_label(&spec_conflict, &ctx, &ems_props).is_err());
    }

    #[test]
    fn inline_euler_deg_roundtrips_decodes_and_rejects_pm_per_v_eo_units() {
        use crate::{BcDesc, Dims, FieldDesc, FieldLink, Mesh, ParamDesc, Physics, Sizing, SolveResult, StudyDesc};

        struct MockEms;
        impl Physics for MockEms {
            fn id(&self) -> &'static str {
                "ems"
            }
            fn name(&self) -> &'static str {
                "EM"
            }
            fn studies(&self) -> Vec<StudyDesc> {
                vec![StudyDesc {
                    kind: "modes".into(),
                    name: "Modes".into(),
                    doc: "".into(),
                    dims: Dims::Two,
                    params: vec![
                        ParamDesc::number("freq", "Frequency", "Hz", 1.93e14, ""),
                        ParamDesc::number("n_target", "Target n", "", 2.1, ""),
                        ParamDesc::integer("n_modes", "Modes", 1, 1, ""),
                    ],
                }]
            }
            fn bc_kinds(&self) -> Vec<BcDesc> {
                vec![]
            }
            fn properties(&self) -> Vec<PropDesc> {
                vec![
                    PropDesc::new("eps_r", "Permittivity", "", PropKind::Tensor, &[], Some(1.0)),
                    PropDesc::new("mu_r", "Permeability", "", PropKind::Tensor, &[], Some(1.0)),
                ]
            }
            fn params(&self) -> Vec<ParamDesc> {
                vec![]
            }
            fn fields(&self, _: &str) -> Vec<FieldDesc> {
                vec![]
            }
            fn exports(&self) -> Vec<FieldLink> {
                vec![]
            }
            fn imports(&self) -> Vec<FieldLink> {
                vec![]
            }
            fn validate(&self, _: &ProblemSpec, _: &Mesh) -> Result<(), Error> {
                Ok(())
            }
            fn sizing(&self, s: &ProblemSpec, _: Option<&Arc<femcore::material::Library>>) -> Sizing {
                Sizing { order: s.order, headroom: 1.0, wavelengths: Default::default() }
            }
            fn solve(&self, _: &Mesh, _: &ProblemSpec, _: &mut Ctx) -> Result<SolveResult, Error> {
                unreachable!()
            }
        }

        let ems_props = MockEms.properties();
        let raw: Value = serde_json::json!({
            "format": 1,
            "physics": "ems",
            "order": 1,
            "study": { "kind": "modes", "params": { "freq": 1.93e14, "n_target": 2.1, "n_modes": 1 } },
            "materials": {
                "sub": {
                    "eps_r": [4.84, 4.84, 4.41],
                    "r33": 30.9e-12,
                    "euler_deg": [90.0, 90.0, 90.0]
                },
                "vac": { "eps_r": 1.0 }
            },
            "bcs": [],
            "params": {}
        });
        let spec: ProblemSpec = serde_json::from_value(raw).expect("deserialize inline euler_deg");
        assert_eq!(spec.materials["sub"].euler_deg(), [90.0, 90.0, 90.0]);
        let roundtrip: ProblemSpec =
            serde_json::from_value(serde_json::to_value(&spec).unwrap()).expect("roundtrip inline euler_deg");
        assert_eq!(roundtrip.materials["sub"].euler_deg(), [90.0, 90.0, 90.0]);
        crate::validate::validate_spec(&MockEms, &roundtrip).expect("validate SI r33 + euler_deg");

        let mut ctx = Ctx::new(&DummyResolver);
        ctx.frequency = Some(1.93e14);
        let decoded = materials_by_label(&roundtrip, &ctx, &ems_props).expect("decode inline euler_deg");
        assert_eq!(decoded.aniso[&1].euler_deg, [90.0, 90.0, 90.0]);
        assert!((decoded.aniso[&1].electro_optic.unwrap()[2][2] - 30.9e-12).abs() < 1e-24);

        let mut bad_unit_spec = roundtrip.clone();
        bad_unit_spec
            .materials
            .insert("sub".into(), MaterialAssign::Props([("eps_r".into(), 4.84), ("r33".into(), 30.9)].into()));
        let err_val = crate::validate::validate_spec(&MockEms, &bad_unit_spec).unwrap_err().to_string();
        assert!(err_val.contains("m/V") && err_val.contains("30.9"), "{err_val}");
        let err_dec = materials_by_label(&bad_unit_spec, &ctx, &ems_props).unwrap_err().to_string();
        assert!(err_dec.contains("m/V") && err_dec.contains("30.9"), "{err_dec}");
    }
}
