// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Jones-matrix, Faraday/Kerr rotation, and ellipticity extraction for Floquet `diffraction_port` driven results (`G-A2-5`).

use crate::polarization::{Stokes, TimeConvention};
use crate::Analysis;
use nyx_physics::{DrivenPortData, Error, Mesh, Scalar, SolveResult};
use serde::{Deserialize, Serialize};
use serde_json::Value;

#[derive(Clone, Debug, Deserialize)]
struct DiffChannelsPayload {
    #[serde(default)]
    ports: Vec<DiffPortEntry>,
    #[serde(default)]
    channels: Vec<DiffChannelEntry>,
}

#[derive(Clone, Debug, Deserialize)]
struct DiffPortEntry {
    name: String,
}

#[derive(Clone, Debug, Deserialize)]
struct DiffChannelEntry {
    index: usize,
    port: String,
    m: i32,
    n: i32,
    pol: String,
}

/// Frequency-resolved 2x2 Jones matrix (`[TM, TE]` = `[x-like, y-like]` at normal incidence) and polarization observables.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct JonesFreqRow {
    pub freq_hz: f64,
    /// Reflection Jones matrix `[[r_xx, r_xy], [r_yx, r_yy]]` in `[re, im]` pairs (`[TM, TE]` basis on `tx_port`).
    pub reflection_jones: [[[f64; 2]; 2]; 2],
    /// Reflection intensity `|r_xx|^2 + |r_yx|^2` under TM (`x`) illumination.
    pub r_total_tm: f64,
    /// Optional Kerr rotation (rad, deg) and ellipticity (rad, deg) under TM (`x`) illumination.
    pub kerr_rotation_rad: f64,
    pub kerr_rotation_deg: f64,
    pub kerr_ellipticity_rad: f64,
    pub kerr_ellipticity_deg: f64,
    /// Optional transmission Jones matrix `[[t_xx, t_xy], [t_yx, t_yy]]` (`tx_port` -> `rx_port`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub transmission_jones: Option<[[[f64; 2]; 2]; 2]>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub t_total_tm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub faraday_rotation_rad: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub faraday_rotation_deg: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub faraday_ellipticity_rad: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub faraday_ellipticity_deg: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cross_pol_ratio_tm: Option<f64>,
}

/// Complete typed output of `jones` analysis (`Analysis` id: `"jones"`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct JonesReport {
    pub tx_port: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rx_port: Option<String>,
    pub order_m: i32,
    pub order_n: i32,
    pub basis_convention: String,
    pub rows: Vec<JonesFreqRow>,
}

fn c_norm_sq(z: [f64; 2]) -> f64 {
    z[0] * z[0] + z[1] * z[1]
}

fn polarization_angles(ex: [f64; 2], ey: [f64; 2]) -> (f64, f64, f64) {
    let st = Stokes::from_fields(ex, ey, TimeConvention::PlusJ);
    let tot = st.s0;
    if tot <= 1e-300 {
        return (0.0, 0.0, 0.0);
    }
    let psi_rad = st.psi_deg().to_radians();
    let chi_rad = st.chi_deg().to_radians();
    (tot, psi_rad, chi_rad)
}

/// True when `result` is an `ems` `driven` result carrying both `DrivenPortData` and `diffraction_channels`.
pub fn jones_applies(result: &SolveResult) -> bool {
    result.physics == "ems"
        && result.study == "driven"
        && DrivenPortData::of(result).is_some()
        && result.scalars.iter().any(|(k, _)| k == "diffraction_channels")
}

/// Extracts 2x2 Jones matrices and Faraday/Kerr rotation + ellipticity using default ports and `(0, 0)` order.
pub fn jones(_mesh: &Mesh, result: &SolveResult) -> Result<JonesReport, Error> {
    jones_with_params(_mesh, result, &Value::Null)
}

/// Extracts 2x2 Jones matrices with optional JSON parameters:
/// - `tx_port: String` — source port name (defaults to first Floquet diffraction port)
/// - `rx_port: String` — transmission receiver port name (defaults to second Floquet diffraction port if present)
/// - `m: i32`, `n: i32` — diffraction order (default `0`, `0`)
pub fn jones_with_params(_mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<JonesReport, Error> {
    if let Some(obj) = params.as_object() {
        for k in obj.keys() {
            if !matches!(k.as_str(), "tx_port" | "rx_port" | "m" | "n") {
                return Err(Error::invalid(format!("unknown jones parameter '{k}'")));
            }
        }
    }
    let pd = DrivenPortData::of(result)
        .ok_or_else(|| Error::invalid("jones analysis requires DrivenPortData on an ems driven result"))?;
    let dc_raw = result
        .scalars
        .iter()
        .find(|(k, _)| k == "diffraction_channels")
        .and_then(|(_, sv)| match sv {
            Scalar::Text(t) => Some(t.as_str()),
            _ => None,
        })
        .ok_or_else(|| {
            Error::invalid("jones analysis requires a 'diffraction_channels' scalar from diffraction_port")
        })?;
    let dc: DiffChannelsPayload = serde_json::from_str(dc_raw)
        .map_err(|e| Error::invalid(format!("invalid diffraction_channels payload: {e}")))?;

    let m = params.get("m").and_then(Value::as_i64).unwrap_or(0) as i32;
    let n = params.get("n").and_then(Value::as_i64).unwrap_or(0) as i32;

    let tx_port = match params.get("tx_port").and_then(Value::as_str) {
        Some(s) => s.to_string(),
        None => dc
            .ports
            .first()
            .map(|p| p.name.clone())
            .ok_or_else(|| Error::invalid("no diffraction ports recorded in diffraction_channels"))?,
    };
    let rx_port = match params.get("rx_port") {
        Some(Value::Null) => None,
        Some(v) => Some(v.as_str().ok_or_else(|| Error::invalid("parameter 'rx_port' must be a string"))?.to_string()),
        None => dc.ports.iter().find(|p| p.name != tx_port).map(|p| p.name.clone()),
    };

    let find_pair = |port_name: &str| -> Result<(usize, usize), Error> {
        let tm = dc
            .channels
            .iter()
            .find(|c| c.port == port_name && c.m == m && c.n == n && c.pol == "TM")
            .map(|c| c.index)
            .ok_or_else(|| Error::invalid(format!("port '{port_name}' has no ({m},{n})TM diffraction channel")))?;
        let te = dc
            .channels
            .iter()
            .find(|c| c.port == port_name && c.m == m && c.n == n && c.pol == "TE")
            .map(|c| c.index)
            .ok_or_else(|| Error::invalid(format!("port '{port_name}' has no ({m},{n})TE diffraction channel")))?;
        Ok((tm, te))
    };

    let (tx_tm, tx_te) = find_pair(&tx_port)?;
    let rx_pair = rx_port.as_deref().map(find_pair).transpose()?;

    let mut rows = Vec::with_capacity(pd.freqs_hz.len());
    for (fi, &freq_hz) in pd.freqs_hz.iter().enumerate() {
        let s = &pd.s_matrix[fi];
        let r_xx = s[tx_tm][tx_tm];
        let r_xy = s[tx_tm][tx_te];
        let r_yx = s[tx_te][tx_tm];
        let r_yy = s[tx_te][tx_te];
        let (r_tot, kerr_rad, kerr_chi_rad) = polarization_angles(r_xx, r_yx);

        let (t_jones, t_tot, far_rad, far_deg, far_chi_rad, far_chi_deg, cross_ratio) =
            if let Some((rx_tm, rx_te)) = rx_pair {
                let t_xx = s[rx_tm][tx_tm];
                let t_xy = s[rx_tm][tx_te];
                let t_yx = s[rx_te][tx_tm];
                let t_yy = s[rx_te][tx_te];
                let (tot, psi_r, chi_r) = polarization_angles(t_xx, t_yx);
                let cross = (c_norm_sq(t_yx) / c_norm_sq(t_xx).max(1e-300)).sqrt();
                (
                    Some([[t_xx, t_xy], [t_yx, t_yy]]),
                    Some(tot),
                    Some(psi_r),
                    Some(psi_r.to_degrees()),
                    Some(chi_r),
                    Some(chi_r.to_degrees()),
                    Some(cross),
                )
            } else {
                (None, None, None, None, None, None, None)
            };

        rows.push(JonesFreqRow {
            freq_hz,
            reflection_jones: [[r_xx, r_xy], [r_yx, r_yy]],
            r_total_tm: r_tot,
            kerr_rotation_rad: kerr_rad,
            kerr_rotation_deg: kerr_rad.to_degrees(),
            kerr_ellipticity_rad: kerr_chi_rad,
            kerr_ellipticity_deg: kerr_chi_rad.to_degrees(),
            transmission_jones: t_jones,
            t_total_tm: t_tot,
            faraday_rotation_rad: far_rad,
            faraday_rotation_deg: far_deg,
            faraday_ellipticity_rad: far_chi_rad,
            faraday_ellipticity_deg: far_chi_deg,
            cross_pol_ratio_tm: cross_ratio,
        });
    }

    Ok(JonesReport {
        tx_port,
        rx_port,
        order_m: m,
        order_n: n,
        basis_convention: "S[to][from]; columns/rows ordered [TM (axes_t[0] at kt=0), TE (axis_n x TM)]".into(),
        rows,
    })
}

/// 2x2 Jones matrix & Faraday/Kerr rotation analysis for Floquet diffraction ports (`Analysis` id: `"jones"`).
pub struct JonesAnalysis;

impl Analysis for JonesAnalysis {
    fn id(&self) -> &'static str {
        "jones"
    }

    fn name(&self) -> &'static str {
        "Floquet Diffraction Jones Matrix & Faraday/Kerr Rotation"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        jones_applies(result)
    }

    fn run(&self, mesh: &Mesh, result: &SolveResult) -> Result<Value, Error> {
        serde_json::to_value(jones(mesh, result)?).map_err(|e| Error::invalid(e.to_string()))
    }

    fn run_with_params(&self, mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        serde_json::to_value(jones_with_params(mesh, result, params)?).map_err(|e| Error::invalid(e.to_string()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use nyx_physics::{Mesh, Scalar};

    #[test]
    fn jones_extracts_exact_faraday_rotation_and_kerr_angles() {
        let theta = 0.12_f64;
        let t0 = 0.92_f64;
        let t_xx = [t0 * theta.cos(), 0.0];
        let t_yx = [t0 * theta.sin(), 0.0];
        let t_xy = [-t0 * theta.sin(), 0.0];
        let t_yy = [t0 * theta.cos(), 0.0];

        // Channels: 0 = P1:(0,0)TE, 1 = P1:(0,0)TM, 2 = P2:(0,0)TE, 3 = P2:(0,0)TM
        let mut s = vec![vec![[0.0, 0.0]; 4]; 4];
        s[1][1] = [0.2, 0.0];
        s[3][1] = t_xx;
        s[2][1] = t_yx;
        s[3][0] = t_xy;
        s[2][0] = t_yy;

        let pd = DrivenPortData {
            freqs_hz: vec![2.5e12],
            ports: vec!["P1:(0,0)TE".into(), "P1:(0,0)TM".into(), "P2:(0,0)TE".into(), "P2:(0,0)TM".into()],
            z0_ohm: vec![vec![[377.0, 0.0]; 4]],
            s_matrix: vec![s],
            z_matrix: vec![vec![vec![[0.0, 0.0]; 4]; 4]],
            y_matrix: vec![vec![vec![[0.0, 0.0]; 4]; 4]],
            hdm_solves: 1,
            rom_dim: 0,
            anchor_freqs_hz: vec![],
            max_residual: 0.0,
        };
        let dc_json = serde_json::json!({
            "ports": [{"name": "P1"}, {"name": "P2"}],
            "channels": [
                {"index": 0, "port": "P1", "m": 0, "n": 0, "pol": "TE"},
                {"index": 1, "port": "P1", "m": 0, "n": 0, "pol": "TM"},
                {"index": 2, "port": "P2", "m": 0, "n": 0, "pol": "TE"},
                {"index": 3, "port": "P2", "m": 0, "n": 0, "pol": "TM"},
            ]
        });
        let res = SolveResult {
            physics: "ems".into(),
            study: "driven".into(),
            scalars: vec![pd.scalar(), ("diffraction_channels".into(), Scalar::Text(dc_json.to_string()))],
            ..Default::default()
        };
        let mesh = Mesh::from_solver_mesh(&femcore::testkit::rect(1.0, 1.0, 1, 1)).unwrap();
        let rep = jones(&mesh, &res).unwrap();
        assert_eq!(rep.tx_port, "P1");
        assert_eq!(rep.rx_port.as_deref(), Some("P2"));
        let row = &rep.rows[0];
        assert!((row.faraday_rotation_rad.unwrap() - theta).abs() < 1e-12);
        assert!(row.faraday_ellipticity_rad.unwrap().abs() < 1e-12);
        assert!((row.t_total_tm.unwrap() - t0 * t0).abs() < 1e-12);
    }
}
