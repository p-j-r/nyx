// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! 2D quasi-TEM transmission-line parameter extraction (`Analysis` id: `"transmission_line"`).
//!
//! Converts a 2D `dfs` `electrostatic` cross-sectional capacitance solve (F/m) and optional
//! vacuum reference (`c0_per_m` or `vacuum_result`) into distributed line parameters:
//! `c_per_m`, `c0_per_m`, `eps_eff`, `l_per_m`, `z0_ohm`, `v_phase_m_s`, and optional `f_halfwave_hz`.

use crate::epr::C0;
use crate::kinetic_inductance::{fit_length_sweep_param, parse_harmonic, parse_pos_f64, LengthSweepFit};
use crate::Analysis;
use nyx_physics::{CapacitanceMatrixData, Error, Mesh, Scalar, SolveResult};
use serde::{Deserialize, Serialize};
use serde_json::Value;

/// Extracted quasi-TEM transmission-line parameters from a 2D electrostatic cross-section.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TransmissionLineReport {
    /// Line capacitance per unit length (F/m).
    pub c_per_m: f64,
    /// Air / vacuum reference capacitance per unit length (F/m).
    pub c0_per_m: f64,
    /// Effective relative permittivity `C / C0`.
    pub eps_eff: f64,
    /// Distributed inductance per unit length `1 / (c0^2 * C0)` (H/m).
    pub l_per_m: f64,
    /// Characteristic impedance `sqrt(L / C) = 1 / (c0 * sqrt(C * C0))` (Ohm).
    pub z0_ohm: f64,
    /// Quasi-TEM phase velocity `c0 / sqrt(eps_eff)` (m/s).
    pub v_phase_m_s: f64,
    /// Half-wavelength resonance frequency `harmonic * v_phase / (2 * length_m)` (Hz), when `length_m` is given.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub f_halfwave_hz: Option<f64>,
    /// Optional line physical length used to evaluate `f_halfwave_hz` (m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub length_m: Option<f64>,
    /// Companion or halfwave PEC reference frequency (Hz), when kinetic extraction is active or `f_pec_hz` is passed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub f_pec_hz: Option<f64>,
    /// Kinetic-inductance-loaded phase velocity (m/s), when `f_ki_hz` or `length_sweep` is provided.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub v_phase_ki_m_s: Option<f64>,
    /// Extracted distributed kinetic inductance per unit length `L_k' = L_tot' - L_geom'` (H/m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub l_k_per_m: Option<f64>,
    /// Extracted total inductance per unit length `L_tot' = 1 / (v_phase_ki^2 * C')` (H/m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub l_tot_per_m: Option<f64>,
    /// Kinetic-loaded characteristic impedance `sqrt(L_tot' / C')` (Ohm).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub z0_ki_ohm: Option<f64>,
    /// Kinetic inductance fraction `alpha_k = L_k' / L_tot' = 1 - (f / f_pec)^2`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub alpha_k: Option<f64>,
    /// Extrapolated reactive / fringing end-length extension `delta_L` (m) from `length_sweep`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub delta_length_m: Option<f64>,
    /// Multi-length halfwave `1 / L -> 0` regression fit summary (`length_sweep`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub length_sweep_fit: Option<LengthSweepFit>,
    /// Scalar source used to extract `c_per_m` (`"capacitance_matrix"`, `"scalar"`, `"energy"`, etc.).
    pub source: String,
}

fn find_scalar_num(result: &SolveResult, keys: &[&str]) -> Option<(String, f64)> {
    for &k in keys {
        if let Some(v) = result.scalar(k) {
            return Some((k.to_string(), v));
        }
    }
    None
}

fn find_prefix_scalar(result: &SolveResult, prefixes: &[&str]) -> Option<(String, f64)> {
    for (k, v) in &result.scalars {
        if let Scalar::Num(x) = v {
            if prefixes.iter().any(|p| k.starts_with(p)) {
                return Some((k.clone(), *x));
            }
        }
    }
    None
}

fn extract_voltage_drop(result: &SolveResult, params: &Value) -> Option<f64> {
    if let Some(dv) = params.get("dv_v").or_else(|| params.get("voltage_v")).and_then(Value::as_f64) {
        return Some(dv.abs());
    }
    if let Some((_, vmin)) = find_scalar_num(result, &["V min (V)"]) {
        if let Some((_, vmax)) = find_scalar_num(result, &["V max (V)"]) {
            let dv = (vmax - vmin).abs();
            if dv > 0.0 {
                return Some(dv);
            }
        }
    }
    if let Some(sol) = result.solutions.first() {
        for f in &sol.fields {
            if f.name == "V" || f.name == "phi" || f.name == "voltage" {
                let mut lo = f64::INFINITY;
                let mut hi = f64::NEG_INFINITY;
                for &v in &f.values {
                    if v.is_finite() {
                        lo = lo.min(v);
                        hi = hi.max(v);
                    }
                }
                if lo.is_finite() && hi.is_finite() && (hi - lo).abs() > 0.0 {
                    return Some((hi - lo).abs());
                }
            }
        }
    }
    None
}

fn resolve_terminal_index(cap: &CapacitanceMatrixData, params: &Value) -> Result<usize, Error> {
    let n = cap.maxwell_matrix_f.len();
    if n == 0 {
        return Err(Error::invalid("capacitance_matrix is empty"));
    }
    if let Some(idx) = params.get("terminal_index").and_then(Value::as_u64) {
        let i = idx as usize;
        if i >= n {
            return Err(Error::invalid(format!("terminal_index {i} out of bounds ({n})")));
        }
        return Ok(i);
    }
    if let Some(name) = params.get("terminal").and_then(Value::as_str) {
        if let Some(pos) = cap.terminals.iter().position(|t| t == name) {
            return Ok(pos);
        }
        return Err(Error::invalid(format!("terminal '{name}' not found in capacitance_matrix {:?}", cap.terminals)));
    }
    Ok(0)
}

/// Extracts per-unit-length capacitance `C_per_m` (F/m) from a 2D `dfs` `electrostatic` result.
fn extract_c_per_m(result: &SolveResult, params: &Value) -> Result<(f64, String), Error> {
    if result.physics != "dfs" || result.study != "electrostatic" || result.dim != 2 {
        return Err(Error::invalid(format!(
            "transmission_line requires a 2D dfs electrostatic SolveResult, got physics='{}', study='{}', dim={}",
            result.physics, result.study, result.dim
        )));
    }

    if let Some(cap) = CapacitanceMatrixData::of(result) {
        let mode = params.get("mode").and_then(Value::as_str).unwrap_or("single");
        if mode == "differential" && cap.maxwell_matrix_f.len() >= 2 {
            let i = params.get("terminal_a").and_then(Value::as_u64).unwrap_or(0) as usize;
            let j = params.get("terminal_b").and_then(Value::as_u64).unwrap_or(1) as usize;
            if i >= cap.maxwell_matrix_f.len() || j >= cap.maxwell_matrix_f.len() || i == j {
                return Err(Error::invalid("invalid terminal_a/terminal_b for differential capacitance"));
            }
            // C_diff = (C_ii + C_jj - 2 C_ij) / 4 for balanced opposite-polarity (+/- 0.5 V) pair
            let c_diff =
                0.25 * (cap.maxwell_matrix_f[i][i] + cap.maxwell_matrix_f[j][j] - 2.0 * cap.maxwell_matrix_f[i][j]);
            if c_diff > 0.0 && c_diff.is_finite() {
                return Ok((c_diff, "capacitance_matrix_differential".into()));
            }
        }
        let idx = resolve_terminal_index(&cap, params)?;
        let c_val = cap.maxwell_matrix_f[idx][idx];
        if c_val.is_finite() && c_val > 0.0 {
            return Ok((c_val, "capacitance_matrix".into()));
        }
    }

    if let Some((key, c_val)) =
        find_scalar_num(result, &["C (F/m)", "c_per_m", "capacitance C = 2 W_e / dV^2 (F; per metre in 2D)"])
            .or_else(|| find_prefix_scalar(result, &["capacitance C ="]))
    {
        if c_val.is_finite() && c_val > 0.0 {
            return Ok((c_val, format!("scalar:{key}")));
        }
    }

    if let Some((key, w_e)) = find_scalar_num(result, &["W_e", "stored energy W_e (J; per metre in 2D)"])
        .or_else(|| find_prefix_scalar(result, &["stored energy W_e"]))
    {
        let dv = extract_voltage_drop(result, params).ok_or_else(|| {
            Error::invalid(
                "transmission_line extracted W_e but could not determine voltage difference dV (pass `dv_v` in params)",
            )
        })?;
        if dv <= 0.0 || !w_e.is_finite() || w_e <= 0.0 {
            return Err(Error::invalid(format!("invalid W_e={w_e} or dV={dv} for capacitance extraction")));
        }
        return Ok((2.0 * w_e / (dv * dv), format!("energy:{key}")));
    }

    Err(Error::invalid("transmission_line could not find capacitance_matrix, C (F/m), or W_e in SolveResult"))
}

/// True when `result` is a 2D `dfs` `electrostatic` result carrying capacitance/energy data.
pub fn transmission_line_applies(result: &SolveResult) -> bool {
    result.physics == "dfs"
        && result.study == "electrostatic"
        && result.dim == 2
        && (CapacitanceMatrixData::of(result).is_some()
            || find_scalar_num(result, &["C (F/m)", "c_per_m", "W_e", "stored energy W_e (J; per metre in 2D)"])
                .is_some()
            || find_prefix_scalar(result, &["capacitance C =", "stored energy W_e"]).is_some())
}

/// Extracts quasi-TEM transmission-line parameters with default parameters (homogeneous `eps_eff = 1.0`).
pub fn transmission_line(mesh: &Mesh, result: &SolveResult) -> Result<TransmissionLineReport, Error> {
    transmission_line_with_params(mesh, result, &Value::Null)
}

/// Extracts quasi-TEM transmission-line parameters with optional JSON parameters:
/// - `c0_per_m: f64` — vacuum reference capacitance per unit length (F/m)
/// - `vacuum_result: SolveResult` — optional embedded vacuum 2D electrostatic `SolveResult`
/// - `eps_eff` / `eps_r: f64` — explicit effective permittivity fallback when `c0_per_m` / `vacuum_result` omitted
/// - `length_m: f64` — physical resonator length (m) for `f_halfwave_hz`
/// - `terminal` / `terminal_index` / `mode: "single" | "differential"` — conductor selection for multi-terminal matrices
/// - `dv_v` / `voltage_v: f64` — voltage difference override when deriving `C = 2 W_e / dV^2`
pub fn transmission_line_with_params(
    mesh: &Mesh,
    result: &SolveResult,
    params: &Value,
) -> Result<TransmissionLineReport, Error> {
    let embedded_vac: Option<SolveResult> = match params.get("vacuum_result") {
        Some(v) if !v.is_null() => {
            Some(serde_json::from_value(v.clone()).map_err(|e| Error::invalid(format!("invalid vacuum_result: {e}")))?)
        }
        _ => None,
    };
    transmission_line_with_vacuum_and_params(mesh, result, embedded_vac.as_ref(), params)
}

/// Typed entry point accepting an optional direct `vacuum_result: Option<&SolveResult>` reference alongside `params`.
pub fn transmission_line_with_vacuum_and_params(
    _mesh: &Mesh,
    result: &SolveResult,
    vacuum_result: Option<&SolveResult>,
    params: &Value,
) -> Result<TransmissionLineReport, Error> {
    if let Some(obj) = params.as_object() {
        for k in obj.keys() {
            if !matches!(
                k.as_str(),
                "c0_per_m"
                    | "vacuum_result"
                    | "eps_eff"
                    | "eps_r"
                    | "length_m"
                    | "harmonic"
                    | "f_ki_hz"
                    | "f_pec_hz"
                    | "length_sweep"
                    | "terminal"
                    | "terminal_index"
                    | "terminal_a"
                    | "terminal_b"
                    | "mode"
                    | "dv_v"
                    | "voltage_v"
            ) {
                return Err(Error::invalid(format!("unknown transmission_line parameter '{k}'")));
            }
        }
    }

    let (c_per_m, source) = extract_c_per_m(result, params)?;

    let c0_per_m = if let Some(vac) = vacuum_result {
        let (c0, _) = extract_c_per_m(vac, params)?;
        c0
    } else if let Some(v) = params.get("c0_per_m") {
        let c0 = v.as_f64().ok_or_else(|| Error::invalid("c0_per_m must be a finite positive number"))?;
        if !c0.is_finite() || c0 <= 0.0 {
            return Err(Error::invalid(format!("c0_per_m must be finite and > 0, got {c0}")));
        }
        c0
    } else if let Some(v) = params.get("eps_eff").or_else(|| params.get("eps_r")) {
        let er = v.as_f64().ok_or_else(|| Error::invalid("eps_eff / eps_r must be a finite positive number"))?;
        if !er.is_finite() || er <= 0.0 {
            return Err(Error::invalid(format!("eps_eff / eps_r must be finite and > 0, got {er}")));
        }
        c_per_m / er
    } else {
        c_per_m
    };

    let length_m = match params.get("length_m") {
        Some(v) if !v.is_null() => {
            let l = v.as_f64().ok_or_else(|| Error::invalid("length_m must be a finite positive number"))?;
            if !l.is_finite() || l <= 0.0 {
                return Err(Error::invalid(format!("length_m must be finite and > 0, got {l}")));
            }
            Some(l)
        }
        _ => None,
    };

    let harmonic = match params.get("harmonic").filter(|v| !v.is_null()) {
        Some(v) => parse_harmonic(v, "harmonic")?,
        None => 1,
    };
    let f_ki_param = match params.get("f_ki_hz").filter(|v| !v.is_null()) {
        Some(v) => Some(parse_pos_f64(v, "f_ki_hz")?),
        None => None,
    };
    let f_pec_param = match params.get("f_pec_hz").filter(|v| !v.is_null()) {
        Some(v) => Some(parse_pos_f64(v, "f_pec_hz")?),
        None => None,
    };
    let length_sweep_fit = fit_length_sweep_param(params.get("length_sweep"))?;

    let eps_eff = c_per_m / c0_per_m;
    let l_per_m = 1.0 / (C0 * C0 * c0_per_m);
    let z0_ohm = (l_per_m / c_per_m).sqrt();
    let v_phase_m_s = C0 / eps_eff.sqrt();
    let f_halfwave_hz = length_m.map(|len| (harmonic as f64) * v_phase_m_s / (2.0 * len));

    let v_phase_ki_m_s = if let Some(ref fit) = length_sweep_fit {
        Some(fit.v_phase_ki_m_s)
    } else if let Some(f_ki) = f_ki_param {
        if let Some(len) = length_m {
            Some(2.0 * len * f_ki / (harmonic as f64))
        } else if let Some(f_pec) = f_pec_param {
            Some(v_phase_m_s * (f_ki / f_pec))
        } else {
            return Err(Error::invalid("transmission_line parameter 'f_ki_hz' requires 'length_m' or 'f_pec_hz'"));
        }
    } else {
        None
    };

    let l_tot_per_m = v_phase_ki_m_s.map(|v_ki| 1.0 / (v_ki * v_ki * c_per_m));
    let l_k_per_m = l_tot_per_m.map(|lt| lt - l_per_m);
    let z0_ki_ohm = l_tot_per_m.map(|lt| (lt / c_per_m).sqrt());
    let alpha_k = if v_phase_ki_m_s.is_some() {
        if let (Some(f_ki), Some(f_pec)) = (f_ki_param, f_pec_param) {
            Some(1.0 - (f_ki / f_pec) * (f_ki / f_pec))
        } else if let Some(ak) = length_sweep_fit.as_ref().and_then(|s| s.alpha_k_from_ratio) {
            Some(ak)
        } else if let (Some(lk), Some(lt)) = (l_k_per_m, l_tot_per_m) {
            Some(lk / lt)
        } else {
            None
        }
    } else {
        None
    };
    let delta_length_m = length_sweep_fit.as_ref().map(|s| s.delta_length_m);
    let f_pec_hz = f_pec_param.or_else(|| f_halfwave_hz.filter(|_| v_phase_ki_m_s.is_some()));

    Ok(TransmissionLineReport {
        c_per_m,
        c0_per_m,
        eps_eff,
        l_per_m,
        z0_ohm,
        v_phase_m_s,
        f_halfwave_hz,
        length_m,
        f_pec_hz,
        v_phase_ki_m_s,
        l_k_per_m,
        l_tot_per_m,
        z0_ki_ohm,
        alpha_k,
        delta_length_m,
        length_sweep_fit,
        source,
    })
}

/// 2D quasi-TEM transmission-line parameter extraction (`Analysis` id: `"transmission_line"`).
pub struct TransmissionLineAnalysis;

impl Analysis for TransmissionLineAnalysis {
    fn id(&self) -> &'static str {
        "transmission_line"
    }

    fn name(&self) -> &'static str {
        "2D Quasi-TEM Transmission Line Parameters"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        transmission_line_applies(result)
    }

    fn run(&self, mesh: &Mesh, result: &SolveResult) -> Result<Value, Error> {
        serde_json::to_value(transmission_line(mesh, result)?).map_err(|e| Error::invalid(e.to_string()))
    }

    fn run_with_params(&self, mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        serde_json::to_value(transmission_line_with_params(mesh, result, params)?)
            .map_err(|e| Error::invalid(e.to_string()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::epr::EPS0;
    use nyx_physics::{Field, Solution};
    use serde_json::json;
    use std::f64::consts::PI;

    fn dummy_2d_electro_result(scalars: Vec<(String, Scalar)>) -> SolveResult {
        SolveResult {
            physics: "dfs".into(),
            study: "electrostatic".into(),
            order: 2,
            dim: 2,
            solutions: vec![Solution {
                label: "stationary".into(),
                fields: vec![Field {
                    name: "V".into(),
                    unit: "V".into(),
                    components: Vec::new(),
                    values: vec![0.0, 1.0],
                    sample_order: None,
                }],
                ..Default::default()
            }],
            scalars,
            ..Default::default()
        }
    }

    #[test]
    fn coaxial_line_matches_closed_form_capacitance_inductance_z0_and_halfwave() {
        let a = 0.5e-3_f64;
        let b = 1.65e-3_f64;
        let eps_r = 2.25_f64;
        let ln_ba = (b / a).ln();
        let c0_exact = 2.0 * PI * EPS0 / ln_ba;
        let c_exact = eps_r * c0_exact;
        let l_exact = (1.0 / (C0 * C0 * EPS0)) / (2.0 * PI) * ln_ba; // MU0/(2*PI)*ln(b/a)
        let z0_exact = (l_exact / c_exact).sqrt();
        let v_exact = C0 / eps_r.sqrt();
        let len_m = 10.0e-3_f64;
        let f_hw_exact = v_exact / (2.0 * len_m);

        let mesh = Mesh::new(2, Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let res = dummy_2d_electro_result(vec![("C (F/m)".into(), Scalar::Num(c_exact))]);
        let vac = dummy_2d_electro_result(vec![(
            "capacitance C = 2 W_e / dV^2 (F; per metre in 2D)".into(),
            Scalar::Num(c0_exact),
        )]);

        assert!(TransmissionLineAnalysis.applies_to(&res));
        let rep =
            transmission_line_with_vacuum_and_params(&mesh, &res, Some(&vac), &json!({ "length_m": len_m })).unwrap();
        assert!((rep.c_per_m - c_exact).abs() / c_exact < 1.0e-12);
        assert!((rep.c0_per_m - c0_exact).abs() / c0_exact < 1.0e-12);
        assert!((rep.eps_eff - eps_r).abs() / eps_r < 1.0e-12);
        assert!((rep.l_per_m - l_exact).abs() / l_exact < 1.0e-12);
        assert!((rep.z0_ohm - z0_exact).abs() / z0_exact < 1.0e-12);
        assert!((rep.v_phase_m_s - v_exact).abs() / v_exact < 1.0e-12);
        assert!((rep.f_halfwave_hz.unwrap() - f_hw_exact).abs() / f_hw_exact < 1.0e-12);

        // Also test via embedded `vacuum_result` & `W_e` fallback in `run_with_params`
        let res_w = dummy_2d_electro_result(vec![(
            "stored energy W_e (J; per metre in 2D)".into(),
            Scalar::Num(0.5 * c_exact * 4.0),
        )]);
        let val = TransmissionLineAnalysis
            .run_with_params(&mesh, &res_w, &json!({ "c0_per_m": c0_exact, "dv_v": 2.0, "length_m": len_m }))
            .unwrap();
        let rep2: TransmissionLineReport = serde_json::from_value(val).unwrap();
        assert!((rep2.z0_ohm - z0_exact).abs() / z0_exact < 1.0e-12);
    }

    #[test]
    fn rejects_3d_or_invalid_params() {
        let mesh = Mesh::new(2, Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let mut res3 = dummy_2d_electro_result(vec![("C (F/m)".into(), Scalar::Num(100.0e-12))]);
        res3.dim = 3;
        assert!(!TransmissionLineAnalysis.applies_to(&res3));
        assert!(TransmissionLineAnalysis.run(&mesh, &res3).is_err());

        let res2 = dummy_2d_electro_result(vec![("C (F/m)".into(), Scalar::Num(100.0e-12))]);
        assert!(transmission_line_with_params(&mesh, &res2, &json!({ "length_m": -1.0 })).is_err());
        assert!(transmission_line_with_params(&mesh, &res2, &json!({ "c0_per_m": 0.0 })).is_err());
        assert!(transmission_line_with_params(&mesh, &res2, &json!({ "unknown": 1 })).is_err());
    }

    #[test]
    fn length_sweep_and_f_pec_extract_kinetic_inductance_and_velocity() {
        let eps_eff = 6.25_f64;
        let c_per_m = 150.0e-12_f64;
        let c0_per_m = c_per_m / eps_eff;
        let l_geom = 1.0 / (C0 * C0 * c0_per_m);
        let alpha_true = 0.28_f64;
        let l_tot_true = l_geom / (1.0 - alpha_true);
        let l_k_true = l_tot_true - l_geom;
        let v_geom = C0 / eps_eff.sqrt();
        let v_ki_true = v_geom * (1.0 - alpha_true).sqrt();
        let z0_ki_true = (l_tot_true / c_per_m).sqrt();
        let dl_true = 85.0e-6_f64;

        let mesh = Mesh::new(2, Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let res = dummy_2d_electro_result(vec![("C (F/m)".into(), Scalar::Num(c_per_m))]);

        let sweep: Vec<Value> =
            [3.0e-3_f64, 6.0e-3, 12.0e-3].iter().map(|&l| json!([l, v_ki_true / (2.0 * (l + dl_true))])).collect();

        let rep = transmission_line_with_params(
            &mesh,
            &res,
            &json!({
                "c0_per_m": c0_per_m,
                "length_m": 6.0e-3,
                "length_sweep": sweep,
            }),
        )
        .unwrap();

        assert!((rep.v_phase_ki_m_s.unwrap() - v_ki_true).abs() / v_ki_true < 1.0e-12);
        assert!((rep.delta_length_m.unwrap() - dl_true).abs() / dl_true < 1.0e-12);
        assert!((rep.l_tot_per_m.unwrap() - l_tot_true).abs() / l_tot_true < 1.0e-12);
        assert!((rep.l_k_per_m.unwrap() - l_k_true).abs() / l_k_true < 1.0e-12);
        assert!((rep.z0_ki_ohm.unwrap() - z0_ki_true).abs() / z0_ki_true < 1.0e-12);
        assert!((rep.alpha_k.unwrap() - alpha_true).abs() < 1.0e-12);

        // Single-length frequency shift path (`f_ki_hz` + `f_pec_hz`)
        let f_pec = v_geom / (2.0 * 6.0e-3);
        let f_ki = v_ki_true / (2.0 * 6.0e-3);
        let rep_f = transmission_line_with_params(
            &mesh,
            &res,
            &json!({
                "c0_per_m": c0_per_m,
                "f_pec_hz": f_pec,
                "f_ki_hz": f_ki,
            }),
        )
        .unwrap();
        assert!((rep_f.alpha_k.unwrap() - alpha_true).abs() < 1.0e-12);
        assert!((rep_f.l_k_per_m.unwrap() - l_k_true).abs() / l_k_true < 1.0e-12);
    }
}
