// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Kinetic inductance participation and distributed transmission-line extraction
//! (`"kinetic_inductance"`, `FR-K4` / `UX-K6`).
//!
//! Computes from a `SolveResult` carrying a [`CircuitRom`] (3D `ems` `cavity` with
//! `surface_impedance` / `lumped_jj`) and/or companion PEC reference frequencies:
//! - passive distributed kinetic inductance fraction `alpha_kin_passive = U_kin_IBC / (U_kin_IBC + U_mag_vol)`,
//! - total inductive kinetic + Josephson fraction `alpha_kin_total`,
//! - distributed ratio `L_k / L_m = alpha_k / (1 - alpha_k)`,
//! - frequency-shift kinetic inductance fraction `alpha_kin_freq = 1 - (f / f_pec)^2`,
//! - distributed `L_k'`, `L_tot'`, `Z_0`, and `v_phase` when `l_geom_per_m` / `c0_per_m` / `c_per_m` / `length_m`
//!   are supplied, and
//! - multi-length halfwave `1 / L -> 0` phase-velocity extrapolation (`length_sweep`).

use crate::epr::{C0, MU0};
use crate::Analysis;
use nyx_physics::{CircuitRom, Error, Mesh, SolveResult};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

/// Typed summary of a multi-length halfwave resonator sweep (`length_sweep`).
///
/// Fits `n / (2 * f) = (L + delta_length_m) / v_phase_ki_m_s` by ordinary least squares,
/// extrapolating to the `1 / L -> 0` distributed phase velocity without lumped end-effect bias.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct LengthSweepFit {
    pub points: usize,
    pub v_phase_ki_m_s: f64,
    pub delta_length_m: f64,
    pub r_squared: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mean_f_over_f_pec: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub alpha_k_from_ratio: Option<f64>,
}

#[derive(Clone, Copy, Debug)]
struct SweepSample {
    length_m: f64,
    freq_hz: f64,
    harmonic: usize,
    f_pec_hz: Option<f64>,
}

pub(crate) fn parse_pos_f64(val: &Value, ctx: &str) -> Result<f64, Error> {
    let x = val.as_f64().ok_or_else(|| Error::invalid(format!("{ctx} must be a finite positive number")))?;
    if !x.is_finite() || x <= 0.0 {
        return Err(Error::invalid(format!("{ctx} must be finite and > 0, got {x}")));
    }
    Ok(x)
}

pub(crate) fn parse_harmonic(val: &Value, ctx: &str) -> Result<usize, Error> {
    let h = val.as_u64().ok_or_else(|| Error::invalid(format!("{ctx} must be a positive integer >= 1")))?;
    if h == 0 {
        return Err(Error::invalid(format!("{ctx} must be >= 1, got 0")));
    }
    Ok(h as usize)
}

/// Parses and fits an optional `length_sweep` JSON array:
/// each item may be `[length_m, freq_hz]`, `[length_m, freq_hz, harmonic]`,
/// `[length_m, freq_hz, harmonic, f_pec_hz]`, or `{ "length_m", "freq_hz", "harmonic"?, "f_pec_hz"? }`.
pub(crate) fn fit_length_sweep_param(val: Option<&Value>) -> Result<Option<LengthSweepFit>, Error> {
    let Some(v) = val.filter(|x| !x.is_null()) else {
        return Ok(None);
    };
    let arr = v.as_array().ok_or_else(|| {
        Error::invalid("parameter 'length_sweep' must be a non-empty array of [length_m, freq_hz] samples")
    })?;
    if arr.is_empty() {
        return Err(Error::invalid("parameter 'length_sweep' must contain at least one sample"));
    }

    let mut samples = Vec::with_capacity(arr.len());
    for (idx, item) in arr.iter().enumerate() {
        let sample = match item {
            Value::Array(pair) => {
                if pair.len() < 2 || pair.len() > 4 {
                    return Err(Error::invalid(format!(
                        "length_sweep[{idx}] array must have 2 to 4 elements ([length_m, freq_hz, harmonic?, f_pec_hz?])"
                    )));
                }
                let length_m = parse_pos_f64(&pair[0], &format!("length_sweep[{idx}][0] (length_m)"))?;
                let freq_hz = parse_pos_f64(&pair[1], &format!("length_sweep[{idx}][1] (freq_hz)"))?;
                let harmonic = match pair.get(2).filter(|x| !x.is_null()) {
                    Some(h) => parse_harmonic(h, &format!("length_sweep[{idx}][2] (harmonic)"))?,
                    None => 1,
                };
                let f_pec_hz = match pair.get(3).filter(|x| !x.is_null()) {
                    Some(fp) => Some(parse_pos_f64(fp, &format!("length_sweep[{idx}][3] (f_pec_hz)"))?),
                    None => None,
                };
                SweepSample { length_m, freq_hz, harmonic, f_pec_hz }
            }
            Value::Object(obj) => {
                let lv = obj
                    .get("length_m")
                    .ok_or_else(|| Error::invalid(format!("length_sweep[{idx}] missing 'length_m'")))?;
                let fv = obj
                    .get("freq_hz")
                    .or_else(|| obj.get("f_hz"))
                    .ok_or_else(|| Error::invalid(format!("length_sweep[{idx}] missing 'freq_hz'")))?;
                let length_m = parse_pos_f64(lv, &format!("length_sweep[{idx}].length_m"))?;
                let freq_hz = parse_pos_f64(fv, &format!("length_sweep[{idx}].freq_hz"))?;
                let harmonic = match obj.get("harmonic").filter(|x| !x.is_null()) {
                    Some(h) => parse_harmonic(h, &format!("length_sweep[{idx}].harmonic"))?,
                    None => 1,
                };
                let f_pec_hz = match obj.get("f_pec_hz").filter(|x| !x.is_null()) {
                    Some(fp) => Some(parse_pos_f64(fp, &format!("length_sweep[{idx}].f_pec_hz"))?),
                    None => None,
                };
                SweepSample { length_m, freq_hz, harmonic, f_pec_hz }
            }
            _ => {
                return Err(Error::invalid(format!(
                    "length_sweep[{idx}] must be [length_m, freq_hz] or {{length_m, freq_hz}}"
                )));
            }
        };
        samples.push(sample);
    }

    let n = samples.len() as f64;
    let xs: Vec<f64> = samples.iter().map(|s| s.length_m).collect();
    let ys: Vec<f64> = samples.iter().map(|s| (s.harmonic as f64) / (2.0 * s.freq_hz)).collect();
    let x_mean = xs.iter().sum::<f64>() / n;
    let y_mean = ys.iter().sum::<f64>() / n;
    let max_x = xs.iter().copied().fold(0.0_f64, f64::max);

    let mut s_xx = 0.0;
    let mut s_xy = 0.0;
    let mut s_yy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - x_mean;
        let dy = y - y_mean;
        s_xx += dx * dx;
        s_xy += dx * dy;
        s_yy += dy * dy;
    }

    let (v_phase_ki_m_s, delta_length_m, r_squared) = if samples.len() >= 2 && s_xx > 1.0e-24 * max_x * max_x {
        let slope = s_xy / s_xx;
        if !slope.is_finite() || slope <= 0.0 {
            return Err(Error::invalid(
                "length_sweep regression produced non-positive phase velocity (frequencies must decrease with length)",
            ));
        }
        let intercept = y_mean - slope * x_mean;
        let v_ph = 1.0 / slope;
        let d_len = intercept * v_ph;
        let ss_res: f64 = xs
            .iter()
            .zip(ys.iter())
            .map(|(&x, &y)| {
                let res = y - (slope * x + intercept);
                res * res
            })
            .sum();
        let r2 = if s_yy > 0.0 { (1.0 - ss_res / s_yy).clamp(0.0, 1.0) } else { 1.0 };
        (v_ph, d_len, r2)
    } else {
        let v_ph = samples.iter().map(|s| 2.0 * s.length_m * s.freq_hz / (s.harmonic as f64)).sum::<f64>() / n;
        (v_ph, 0.0, 1.0)
    };

    let mut ratio_sum = 0.0;
    let mut ratio_sq_sum = 0.0;
    let mut ratio_cnt = 0usize;
    for s in &samples {
        if let Some(fp) = s.f_pec_hz {
            let r = s.freq_hz / fp;
            ratio_sum += r;
            ratio_sq_sum += r * r;
            ratio_cnt += 1;
        }
    }
    let (mean_f_over_f_pec, alpha_k_from_ratio) = if ratio_cnt > 0 {
        let m = ratio_sum / (ratio_cnt as f64);
        let a = 1.0 - ratio_sq_sum / (ratio_cnt as f64);
        (Some(m), Some(a))
    } else {
        (None, None)
    };

    Ok(Some(LengthSweepFit {
        points: samples.len(),
        v_phase_ki_m_s,
        delta_length_m,
        r_squared,
        mean_f_over_f_pec,
        alpha_k_from_ratio,
    }))
}

/// Per-mode kinetic inductance extraction row inside [`KineticInductanceReport`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct KineticModeRow {
    pub mode: usize,
    pub freq_hz: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub q_factor: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub u_elec_j: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub u_mag_vol_j: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub u_kin_ibc_j: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub u_ind_jj_j: Option<f64>,
    pub alpha_kin_passive: f64,
    pub alpha_kin_total: f64,
    pub alpha_kin_ibc_of_total: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lk_over_lm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub f_pec_est_hz: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub f_pec_hz: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub alpha_kin_freq: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub df_over_f_pec: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub l_k_per_m: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub l_tot_per_m: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub z0_ohm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub v_phase_m_s: Option<f64>,
}

/// Typed output of [`kinetic_inductance`] and [`kinetic_inductance_with_params`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct KineticInductanceReport {
    pub source: String,
    pub modes: Vec<KineticModeRow>,
    pub alpha_kin_passive: Vec<f64>,
    pub alpha_kin_total: Vec<f64>,
    pub alpha_kin_freq: Vec<Option<f64>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub length_sweep: Option<LengthSweepFit>,
}

impl KineticInductanceReport {
    /// Converts this report into the canonical JSON object returned by [`KineticInductanceAnalysis`].
    pub fn to_json(&self) -> Value {
        let mut out = json!({
            "source": self.source,
            "modes": self.modes,
            "alpha_kin_passive": self.alpha_kin_passive,
            "alpha_kin_total": self.alpha_kin_total,
        });
        if self.alpha_kin_freq.iter().any(Option::is_some) {
            out["alpha_kin_freq"] = json!(self.alpha_kin_freq);
        }
        if let Some(ref fit) = self.length_sweep {
            out["length_sweep"] = json!(fit);
        }
        out
    }
}

fn extract_cavity_freqs_from_result(result: &SolveResult) -> Vec<f64> {
    if let Some(rom) = CircuitRom::of(result) {
        if !rom.modes.is_empty() {
            return rom.modes.iter().map(|m| m.freq_hz).collect();
        }
    }
    result
        .solutions
        .iter()
        .filter_map(|s| s.eigenvalue.map(|[re, _]| re).or(s.value))
        .filter(|&f| f.is_finite() && f > 0.0)
        .collect()
}

/// True when `result` carries a [`CircuitRom`] or cavity eigenmode frequencies for kinetic inductance extraction.
pub fn kinetic_inductance_applies(result: &SolveResult) -> bool {
    if let Some(rom) = CircuitRom::of(result) {
        if !rom.modes.is_empty() {
            return true;
        }
    }
    result.physics == "ems"
        && matches!(result.study.as_str(), "cavity" | "axisymmetric_modes")
        && result.solutions.iter().any(|s| {
            s.eigenvalue.is_some_and(|[re, _]| re.is_finite() && re > 0.0)
                || s.value.is_some_and(|v| v.is_finite() && v > 0.0)
        })
}

/// Computes [`KineticInductanceReport`] with default parameters.
pub fn kinetic_inductance(result: &SolveResult) -> Result<KineticInductanceReport, Error> {
    kinetic_inductance_with_pec_and_params(result, None, &Value::Null)
}

/// Computes [`KineticInductanceReport`] with optional JSON parameters (`f_pec_hz`, `f_pec_modes_hz`,
/// `pec_result`, `l_geom_per_m`, `c_per_m`, `c0_per_m`, `length_m`, `harmonic`, `harmonics`, `length_sweep`).
pub fn kinetic_inductance_with_params(result: &SolveResult, params: &Value) -> Result<KineticInductanceReport, Error> {
    let embedded_pec: Option<SolveResult> = match params.get("pec_result") {
        Some(v) if !v.is_null() => {
            Some(serde_json::from_value(v.clone()).map_err(|e| Error::invalid(format!("invalid pec_result: {e}")))?)
        }
        _ => None,
    };
    kinetic_inductance_with_pec_and_params(result, embedded_pec.as_ref(), params)
}

/// Typed entry point accepting an optional companion PEC [`SolveResult`] reference alongside `params`.
pub fn kinetic_inductance_with_pec_and_params(
    result: &SolveResult,
    pec_result: Option<&SolveResult>,
    params: &Value,
) -> Result<KineticInductanceReport, Error> {
    if let Some(obj) = params.as_object() {
        for k in obj.keys() {
            if !matches!(
                k.as_str(),
                "f_pec_hz"
                    | "f_pec_modes_hz"
                    | "pec_result"
                    | "l_geom_per_m"
                    | "c_per_m"
                    | "c0_per_m"
                    | "length_m"
                    | "harmonic"
                    | "harmonics"
                    | "length_sweep"
            ) {
                return Err(Error::invalid(format!("unknown kinetic_inductance parameter '{k}'")));
            }
        }
    }

    let length_sweep = fit_length_sweep_param(params.get("length_sweep"))?;

    let c_per_m = match params.get("c_per_m").filter(|v| !v.is_null()) {
        Some(v) => Some(parse_pos_f64(v, "c_per_m")?),
        None => None,
    };
    let c0_per_m = match params.get("c0_per_m").filter(|v| !v.is_null()) {
        Some(v) => Some(parse_pos_f64(v, "c0_per_m")?),
        None => None,
    };
    let l_geom_per_m = match params.get("l_geom_per_m").filter(|v| !v.is_null()) {
        Some(v) => Some(parse_pos_f64(v, "l_geom_per_m")?),
        None => c0_per_m.map(|c0| 1.0 / (C0 * C0 * c0)),
    };
    let length_m = match params.get("length_m").filter(|v| !v.is_null()) {
        Some(v) => Some(parse_pos_f64(v, "length_m")?),
        None => None,
    };
    let default_harmonic = match params.get("harmonic").filter(|v| !v.is_null()) {
        Some(v) => parse_harmonic(v, "harmonic")?,
        None => 1,
    };

    let rom_opt = CircuitRom::of(result).filter(|r| !r.modes.is_empty());
    let has_rom = rom_opt.is_some();

    let n_modes =
        if let Some(ref rom) = rom_opt { rom.modes.len() } else { extract_cavity_freqs_from_result(result).len() };

    if n_modes == 0 {
        return Err(Error::invalid(
            "kinetic_inductance requires a CircuitRom or cavity SolveResult with eigenmode frequencies",
        ));
    }

    let harmonics: Vec<usize> = match params.get("harmonics").filter(|v| !v.is_null()) {
        Some(v) => {
            let arr =
                v.as_array().ok_or_else(|| Error::invalid("parameter 'harmonics' must be an array of integers"))?;
            if arr.len() != n_modes {
                return Err(Error::invalid(format!(
                    "harmonics length ({}) must match number of modes ({n_modes})",
                    arr.len()
                )));
            }
            arr.iter()
                .enumerate()
                .map(|(i, x)| parse_harmonic(x, &format!("harmonics[{i}]")))
                .collect::<Result<Vec<_>, _>>()?
        }
        None => vec![default_harmonic; n_modes],
    };

    let mut f_pec_per_mode: Vec<Option<f64>> = vec![None; n_modes];
    if let Some(pec) = pec_result {
        let p_freqs = extract_cavity_freqs_from_result(pec);
        if p_freqs.is_empty() {
            return Err(Error::invalid("pec_result contains no mode frequencies"));
        }
        for (i, &fp) in p_freqs.iter().take(n_modes).enumerate() {
            f_pec_per_mode[i] = Some(fp);
        }
    }
    if let Some(arr_v) = params.get("f_pec_modes_hz").filter(|v| !v.is_null()) {
        let arr = arr_v
            .as_array()
            .ok_or_else(|| Error::invalid("parameter 'f_pec_modes_hz' must be an array of frequencies in Hz"))?;
        if arr.len() != n_modes {
            return Err(Error::invalid(format!(
                "f_pec_modes_hz length ({}) must match number of modes ({n_modes})",
                arr.len()
            )));
        }
        for (i, item) in arr.iter().enumerate() {
            f_pec_per_mode[i] = Some(parse_pos_f64(item, &format!("f_pec_modes_hz[{i}]"))?);
        }
    }
    if let Some(fp_v) = params.get("f_pec_hz").filter(|v| !v.is_null()) {
        match fp_v {
            Value::Array(arr) => {
                if arr.len() != n_modes {
                    return Err(Error::invalid(format!(
                        "f_pec_hz array length ({}) must match number of modes ({n_modes})",
                        arr.len()
                    )));
                }
                for (i, item) in arr.iter().enumerate() {
                    f_pec_per_mode[i] = Some(parse_pos_f64(item, &format!("f_pec_hz[{i}]"))?);
                }
            }
            other => {
                f_pec_per_mode[0] = Some(parse_pos_f64(other, "f_pec_hz")?);
            }
        }
    }

    if !has_rom && f_pec_per_mode.iter().all(Option::is_none) {
        return Err(Error::invalid(
            "the result carries no CircuitRom (run a 3D cavity study with surface_impedance, or provide f_pec_hz / f_pec_modes_hz / pec_result)",
        ));
    }

    let raw_freqs = extract_cavity_freqs_from_result(result);
    let mut rows = Vec::with_capacity(n_modes);
    let mut alpha_kin_passive_vec = Vec::with_capacity(n_modes);
    let mut alpha_kin_total_vec = Vec::with_capacity(n_modes);
    let mut alpha_kin_freq_vec = Vec::with_capacity(n_modes);

    for m in 0..n_modes {
        let (freq_hz, q_factor, u_elec_j, u_mag_vol_j, u_kin_ibc_j, u_ind_jj_j) = if let Some(ref rom) = rom_opt {
            let row = &rom.modes[m];
            let u_jj: f64 = row.u_ind_jj_j.iter().sum();
            (row.freq_hz, row.q_factor, Some(row.u_elec_j), Some(row.u_mag_vol_j), Some(row.u_kin_ibc_j), Some(u_jj))
        } else {
            (raw_freqs[m], None, None, None, None, None)
        };

        let f_pec_hz = f_pec_per_mode[m];
        let alpha_kin_freq = f_pec_hz.map(|fp| {
            let r = freq_hz / fp;
            1.0 - r * r
        });
        let df_over_f_pec = f_pec_hz.map(|fp| (freq_hz - fp) / fp);

        let (alpha_kin_passive, alpha_kin_total, alpha_kin_ibc_of_total) =
            if let (Some(um), Some(uk), Some(ujj)) = (u_mag_vol_j, u_kin_ibc_j, u_ind_jj_j) {
                let dp = uk + um;
                let dt = uk + um + ujj;
                let ap = if dp > 0.0 { (uk / dp).clamp(0.0, 1.0) } else { 0.0 };
                let at = if dt > 0.0 { ((uk + ujj) / dt).clamp(0.0, 1.0) } else { 0.0 };
                let ai = if dt > 0.0 { (uk / dt).clamp(0.0, 1.0) } else { 0.0 };
                (ap, at, ai)
            } else {
                let af = alpha_kin_freq.unwrap_or(0.0).clamp(0.0, 1.0);
                (af, af, af)
            };

        let alpha_eff = alpha_kin_freq.unwrap_or(alpha_kin_passive);
        let lk_over_lm =
            if alpha_eff.is_finite() && alpha_eff < 1.0 - 1.0e-15 { Some(alpha_eff / (1.0 - alpha_eff)) } else { None };
        let f_pec_est_hz = if alpha_kin_passive.is_finite() && alpha_kin_passive < 1.0 - 1.0e-15 {
            Some(freq_hz / (1.0 - alpha_kin_passive).sqrt())
        } else {
            None
        };

        let v_phase_m_s = length_m
            .map(|len| 2.0 * len * freq_hz / (harmonics[m] as f64))
            .or_else(|| {
                l_geom_per_m.zip(c_per_m).and_then(|(lm, cm)| {
                    (alpha_eff < 1.0 - 1.0e-15).then(|| {
                        let lt = lm / (1.0 - alpha_eff);
                        1.0 / (lt * cm).sqrt()
                    })
                })
            })
            .or_else(|| (m == 0).then(|| length_sweep.as_ref().map(|fit| fit.v_phase_ki_m_s)).flatten());

        let l_tot_per_m = if let Some(lm) = l_geom_per_m {
            (alpha_eff < 1.0 - 1.0e-15).then(|| lm / (1.0 - alpha_eff))
        } else if let (Some(cm), Some(vp)) = (c_per_m, v_phase_m_s) {
            Some(1.0 / (vp * vp * cm))
        } else {
            None
        };

        let l_k_per_m = if let (Some(lt), Some(lm)) = (l_tot_per_m, l_geom_per_m) {
            Some(lt - lm)
        } else {
            l_tot_per_m.map(|lt| alpha_eff * lt)
        };

        let z0_ohm = l_tot_per_m.zip(c_per_m).map(|(lt, cm)| (lt / cm).sqrt());

        alpha_kin_passive_vec.push(alpha_kin_passive);
        alpha_kin_total_vec.push(alpha_kin_total);
        alpha_kin_freq_vec.push(alpha_kin_freq);

        rows.push(KineticModeRow {
            mode: m,
            freq_hz,
            q_factor,
            u_elec_j,
            u_mag_vol_j,
            u_kin_ibc_j,
            u_ind_jj_j,
            alpha_kin_passive,
            alpha_kin_total,
            alpha_kin_ibc_of_total,
            lk_over_lm,
            f_pec_est_hz,
            f_pec_hz,
            alpha_kin_freq,
            df_over_f_pec,
            l_k_per_m,
            l_tot_per_m,
            z0_ohm,
            v_phase_m_s,
        });
    }

    let source = match (has_rom, f_pec_per_mode.iter().any(Option::is_some)) {
        (true, true) => "circuit_rom+freq_shift".into(),
        (true, false) => "circuit_rom".into(),
        (false, true) => "freq_shift".into(),
        (false, false) => "unknown".into(),
    };

    // Keep unused MU0 warning away if only referenced in tests; note MU0 is handy for Ls -> Lk conversions
    let _ = MU0;

    Ok(KineticInductanceReport {
        source,
        modes: rows,
        alpha_kin_passive: alpha_kin_passive_vec,
        alpha_kin_total: alpha_kin_total_vec,
        alpha_kin_freq: alpha_kin_freq_vec,
        length_sweep,
    })
}

/// Kinetic inductance participation and distributed parameter extraction (`Analysis` id: `"kinetic_inductance"`).
pub struct KineticInductanceAnalysis;

impl Analysis for KineticInductanceAnalysis {
    fn id(&self) -> &'static str {
        "kinetic_inductance"
    }

    fn name(&self) -> &'static str {
        "Kinetic inductance participation and distributed parameters"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        kinetic_inductance_applies(result)
    }

    fn run(&self, _mesh: &Mesh, result: &SolveResult) -> Result<Value, Error> {
        Ok(kinetic_inductance(result)?.to_json())
    }

    fn run_with_params(&self, _mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        Ok(kinetic_inductance_with_params(result, params)?.to_json())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::epr::EPS0;
    use nyx_physics::{CircuitRom, ModeEnergyRow, Solution};

    fn sample_ki_rom_result(f_pec: f64, alpha_k: f64, len_m: f64) -> (SolveResult, f64, f64, f64) {
        let f_loaded = f_pec * (1.0 - alpha_k).sqrt();
        let u_tot = 1.0e-12;
        let u_kin = alpha_k * u_tot;
        let u_mag = (1.0 - alpha_k) * u_tot;
        let rom = CircuitRom {
            ports: Vec::new(),
            r_static: 0,
            r_dyn: 1,
            k_r: vec![vec![0.0]],
            c_r: vec![vec![0.0]],
            m_r: vec![vec![1.0]],
            b_r: Vec::new(),
            c_port_f: Vec::new(),
            modes: vec![ModeEnergyRow {
                freq_hz: f_loaded,
                q_factor: Some(1.0e6),
                u_elec_j: u_tot,
                u_mag_vol_j: u_mag,
                u_kin_ibc_j: u_kin,
                u_ind_jj_j: Vec::new(),
                v_mj: Vec::new(),
                i_mj: Vec::new(),
            }],
        };
        let eps_eff = 6.225_f64;
        let c_per_m = 160.0e-12_f64;
        let c0_per_m = c_per_m / eps_eff;
        let res = SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            order: 2,
            dim: 3,
            solutions: vec![Solution {
                label: "mode 1".into(),
                eigenvalue: Some([f_loaded, 0.0]),
                ..Default::default()
            }],
            scalars: vec![rom.scalar()],
            ..Default::default()
        };
        (res, f_loaded, c0_per_m, len_m)
    }

    #[test]
    fn kinetic_inductance_extracts_alpha_lk_and_pec_frequency_shift() {
        let f_pec = 6.0e9_f64;
        let alpha_true = 0.36_f64;
        let len_m = 5.0e-3_f64;
        let c_per_m = 160.0e-12_f64;
        let (res, f_loaded, c0_per_m, _) = sample_ki_rom_result(f_pec, alpha_true, len_m);
        let l_geom = 1.0 / (C0 * C0 * c0_per_m);

        assert!(KineticInductanceAnalysis.applies_to(&res));
        let rep = kinetic_inductance_with_params(
            &res,
            &json!({
                "f_pec_hz": f_pec,
                "c0_per_m": c0_per_m,
                "c_per_m": c_per_m,
                "length_m": len_m,
            }),
        )
        .unwrap();

        assert_eq!(rep.source, "circuit_rom+freq_shift");
        let row = &rep.modes[0];
        assert!((row.alpha_kin_passive - alpha_true).abs() < 1.0e-12);
        assert!((row.alpha_kin_total - alpha_true).abs() < 1.0e-12);
        assert!((row.alpha_kin_freq.unwrap() - alpha_true).abs() < 1.0e-12);
        assert!((row.f_pec_est_hz.unwrap() - f_pec).abs() / f_pec < 1.0e-12);
        let lk_over_lm_exact = alpha_true / (1.0 - alpha_true);
        assert!((row.lk_over_lm.unwrap() - lk_over_lm_exact).abs() < 1.0e-12);
        let lk_exact = l_geom * lk_over_lm_exact;
        let ltot_exact = l_geom + lk_exact;
        assert!((row.l_k_per_m.unwrap() - lk_exact).abs() / lk_exact < 1.0e-12);
        assert!((row.l_tot_per_m.unwrap() - ltot_exact).abs() / ltot_exact < 1.0e-12);
        assert!((row.z0_ohm.unwrap() - (ltot_exact / c_per_m).sqrt()).abs() < 1.0e-10);
        assert!((row.v_phase_m_s.unwrap() - 2.0 * len_m * f_loaded).abs() < 1.0e-6);

        let _ = EPS0;
    }

    #[test]
    fn kinetic_inductance_length_sweep_extrapolates_end_effects() {
        let v_ki_true = 0.8e8_f64;
        let dl_true = 120.0e-6_f64;
        let lengths = [2.0e-3_f64, 4.0e-3_f64, 8.0e-3_f64];
        let sweep: Vec<Value> = lengths
            .iter()
            .map(|&l| {
                let f = v_ki_true / (2.0 * (l + dl_true));
                json!([l, f])
            })
            .collect();

        let (res, _, _, _) = sample_ki_rom_result(6.0e9, 0.25, 4.0e-3);
        let rep = kinetic_inductance_with_params(&res, &json!({ "length_sweep": sweep })).unwrap();
        let fit = rep.length_sweep.unwrap();
        assert!((fit.v_phase_ki_m_s - v_ki_true).abs() / v_ki_true < 1.0e-12);
        assert!((fit.delta_length_m - dl_true).abs() / dl_true < 1.0e-12);
        assert!(fit.r_squared > 0.999999999999);
    }
}
