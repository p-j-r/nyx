// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Cross-crate superconducting-qubit (`cQED`) data contracts stored inside `SolveResult::scalars` (following `FieldFrame`, ADR 56).
//!
//! Physics crates (`nyx-dfs`, `nyx-ems`) never depend on `nyx-analysis` and `nyx-analysis` never depends on them (`layering.rs`).
//! Serialising these plain structs into `SolveResult::scalars` via `serde_json` (`float_roundtrip`) preserves that layering while
//! carrying exact multi-port capacitances, inductances, TLS interface metadata, Craig–Bampton reduced-order models, and driven
//! S/Z/Y parameters.

use crate::error::Error;
use crate::result::{Scalar, SolveResult};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

fn check_finite_slice(vals: &[f64], ctx: &str) -> Result<(), Error> {
    if vals.iter().any(|v| !v.is_finite()) {
        return Err(Error::NonFinite(format!("cQED payload '{ctx}' contains NaN or Inf")));
    }
    Ok(())
}

fn check_finite_mat(rows: &[Vec<f64>], ctx: &str) -> Result<(), Error> {
    for row in rows {
        check_finite_slice(row, ctx)?;
    }
    Ok(())
}

fn check_finite_opt_mat(opt: &Option<Vec<Vec<f64>>>, ctx: &str) -> Result<(), Error> {
    if let Some(m) = opt {
        check_finite_mat(m, ctx)?;
    }
    Ok(())
}

fn check_finite_cvec(vals: &[[f64; 2]], ctx: &str) -> Result<(), Error> {
    if vals.iter().any(|[re, im]| !re.is_finite() || !im.is_finite()) {
        return Err(Error::NonFinite(format!("cQED payload '{ctx}' contains non-finite complex entry")));
    }
    Ok(())
}

/// Scalar key carrying `CapacitanceMatrixData` on a multi-terminal `dfs` electrostatic result.
pub const CAPACITANCE_KEY: &str = "capacitance matrix";
/// Scalar key carrying `InductanceMatrixData` on a `dfs` magnetostatic result.
pub const INDUCTANCE_KEY: &str = "inductance matrix";
/// Scalar key carrying `TlsMeta` on `dfs` or `ems` results for dielectric TLS surface participation.
pub const TLS_META_KEY: &str = "tls metadata";
/// Scalar key carrying `CircuitRom` on `ems` `cavity` results with `lumped_jj` or `surface_impedance` sheets.
pub const CIRCUIT_ROM_KEY: &str = "circuit rom";
/// Scalar key carrying `DrivenPortData` on `ems` `driven` results.
pub const DRIVEN_PORT_KEY: &str = "driven port matrix";
/// Transient scalar key carrying per-cell `ElectroAmrData` during multi-pass electrostatic AMR (`AF-1`).
pub const ELECTRO_AMR_KEY: &str = "electrostatic amr indicators";

fn encode_json<T: Serialize>(key: &str, value: &T) -> (String, Scalar) {
    let text = serde_json::to_string(value).expect("cQED payload is plain serialisable data");
    (key.to_string(), Scalar::Text(text))
}

fn decode_json<T: for<'de> Deserialize<'de>>(key: &str, result: &SolveResult) -> Option<T> {
    result.scalars.iter().find(|(n, _)| n == key).and_then(|(_, v)| match v {
        Scalar::Text(t) => serde_json::from_str(t).ok(),
        Scalar::Num(_) => None,
    })
}

/// Convergence record of one pass in a multi-pass goal-oriented electrostatic AMR loop (`AF-1`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct AdaptPassRecord {
    pub pass: usize,
    pub n_cells: usize,
    pub n_dofs: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_rel_delta: Option<f64>,
    pub total_eta: f64,
}

/// Per-cell electrostatic error indicators transferred from `nyx-dfs` to `nyx-engine` during multi-pass AMR (`AF-1`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ElectroAmrData {
    pub eta2: Vec<f64>,
    pub total_eta: f64,
}

impl ElectroAmrData {
    pub fn of(result: &SolveResult) -> Option<Self> {
        decode_json(ELECTRO_AMR_KEY, result)
    }

    pub fn validate_finite(&self) -> Result<(), Error> {
        check_finite_slice(&self.eta2, "electro_amr.eta2")?;
        if !self.total_eta.is_finite() {
            return Err(Error::NonFinite("cQED payload 'electro_amr.total_eta' is not finite".into()));
        }
        Ok(())
    }

    pub fn scalar(&self) -> (String, Scalar) {
        encode_json(ELECTRO_AMR_KEY, self)
    }

    pub fn try_scalar(&self) -> Result<(String, Scalar), Error> {
        self.validate_finite()?;
        Ok(self.scalar())
    }

    pub fn strip_from(result: &mut SolveResult) {
        result.scalars.retain(|(k, _)| k != ELECTRO_AMR_KEY);
    }
}

/// Multi-terminal Maxwell, SPICE/mutual capacitance matrices (F), charging energy matrix `E_C / h` (Hz), and optional
/// Prager–Synge complementary lower/upper/midpoint bounds, AC dielectric conductance / Q matrices, and AMR pass history.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct CapacitanceMatrixData {
    pub terminals: Vec<String>,
    pub maxwell_matrix_f: Vec<Vec<f64>>,
    pub mutual_matrix_f: Vec<Vec<f64>>,
    pub ec_matrix_hz: Vec<Vec<f64>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub maxwell_lower_matrix_f: Option<Vec<Vec<f64>>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub maxwell_upper_matrix_f: Option<Vec<Vec<f64>>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub maxwell_mid_matrix_f: Option<Vec<Vec<f64>>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub maxwell_error_bound_f: Option<Vec<Vec<f64>>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub conductance_matrix_s: Option<Vec<Vec<f64>>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub q_dielectric_matrix: Option<Vec<Vec<Option<f64>>>>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub adapt_history: Vec<AdaptPassRecord>,
}

impl CapacitanceMatrixData {
    pub fn of(result: &SolveResult) -> Option<Self> {
        decode_json(CAPACITANCE_KEY, result)
    }

    pub fn validate_finite(&self) -> Result<(), Error> {
        check_finite_mat(&self.maxwell_matrix_f, "capacitance.maxwell_matrix_f")?;
        check_finite_mat(&self.mutual_matrix_f, "capacitance.mutual_matrix_f")?;
        check_finite_mat(&self.ec_matrix_hz, "capacitance.ec_matrix_hz")?;
        check_finite_opt_mat(&self.maxwell_lower_matrix_f, "capacitance.maxwell_lower_matrix_f")?;
        check_finite_opt_mat(&self.maxwell_upper_matrix_f, "capacitance.maxwell_upper_matrix_f")?;
        check_finite_opt_mat(&self.maxwell_mid_matrix_f, "capacitance.maxwell_mid_matrix_f")?;
        check_finite_opt_mat(&self.maxwell_error_bound_f, "capacitance.maxwell_error_bound_f")?;
        check_finite_opt_mat(&self.conductance_matrix_s, "capacitance.conductance_matrix_s")?;
        if let Some(qm) = &self.q_dielectric_matrix {
            for row in qm {
                for v in row.iter().flatten() {
                    if v.is_nan() {
                        return Err(Error::NonFinite(
                            "cQED payload 'capacitance.q_dielectric_matrix' contains NaN".into(),
                        ));
                    }
                }
            }
        }
        for rec in &self.adapt_history {
            if !rec.total_eta.is_finite() || rec.max_rel_delta.is_some_and(|d| !d.is_finite()) {
                return Err(Error::NonFinite(
                    "cQED payload 'capacitance.adapt_history' contains non-finite value".into(),
                ));
            }
        }
        Ok(())
    }

    pub fn scalar(&self) -> (String, Scalar) {
        encode_json(CAPACITANCE_KEY, self)
    }

    pub fn try_scalar(&self) -> Result<(String, Scalar), Error> {
        self.validate_finite()?;
        Ok(self.scalar())
    }
}

/// Multi-terminal inductance matrix `L` (H, or H/m for 2D cross-sections) from `dfs` magnetostatics.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct InductanceMatrixData {
    pub terminals: Vec<String>,
    pub inductance_matrix_h: Vec<Vec<f64>>,
    pub formulation: String,
}

impl InductanceMatrixData {
    pub fn of(result: &SolveResult) -> Option<Self> {
        decode_json(INDUCTANCE_KEY, result)
    }

    pub fn validate_finite(&self) -> Result<(), Error> {
        check_finite_mat(&self.inductance_matrix_h, "inductance.inductance_matrix_h")
    }

    pub fn scalar(&self) -> (String, Scalar) {
        encode_json(INDUCTANCE_KEY, self)
    }

    pub fn try_scalar(&self) -> Result<(String, Scalar), Error> {
        self.validate_finite()?;
        Ok(self.scalar())
    }
}

/// Native surface-oxide TLS loss layer parameters (`thickness_m`, `eps_r`, `tan_delta`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TlsInterfaceSpec {
    pub thickness_m: f64,
    pub eps_r: f64,
    pub tan_delta: f64,
}

/// Material-resolved `[interfaces.{ma,ms,sa}]` TLS surface-loss parameters.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct TlsInterfaces {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ma: Option<TlsInterfaceSpec>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ms: Option<TlsInterfaceSpec>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sa: Option<TlsInterfaceSpec>,
}

impl TlsInterfaces {
    pub fn is_empty(&self) -> bool {
        self.ma.is_none() && self.ms.is_none() && self.sa.is_none()
    }
}

/// Domain permittivities and metallized boundary/sheet annotations used by `tls_participation`.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct TlsMeta {
    /// 1-based domain label -> isotropic relative permittivity `eps_r`.
    pub domain_eps_r: BTreeMap<i32, f64>,
    /// Optional 1-based domain label -> assigned region name from `ProblemSpec::materials`.
    #[serde(default)]
    pub domain_names: BTreeMap<i32, String>,
    /// 1-based boundary labels that act as metallic surfaces (`ground`, `potential`, `terminal`, `pec`, `surface_impedance`, etc.).
    #[serde(default)]
    pub conductor_labels: Vec<i32>,
    /// 1-based boundary labels that correspond to interior zero-thickness 2D sheets.
    #[serde(default)]
    pub sheet_labels: Vec<i32>,
    /// 1-based boundary label -> physical metal film thickness (m), if supplied (e.g. from `surface_impedance`).
    #[serde(default)]
    pub sheet_thickness_m: BTreeMap<i32, f64>,
    /// 1-based boundary label -> exterior wall flag (if known).
    #[serde(default)]
    pub pec_labels: Vec<i32>,
    /// Optional `[interfaces.{ma,ms,sa}]` parameters resolved from the problem's material library.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub interfaces: Option<TlsInterfaces>,
}

impl TlsMeta {
    pub fn of(result: &SolveResult) -> Option<Self> {
        decode_json(TLS_META_KEY, result)
    }

    pub fn validate_finite(&self) -> Result<(), Error> {
        for v in self.domain_eps_r.values() {
            if !v.is_finite() {
                return Err(Error::NonFinite("cQED payload 'tls.domain_eps_r' contains non-finite value".into()));
            }
        }
        for v in self.sheet_thickness_m.values() {
            if !v.is_finite() {
                return Err(Error::NonFinite("cQED payload 'tls.sheet_thickness_m' contains non-finite value".into()));
            }
        }
        if let Some(ifaces) = &self.interfaces {
            for spec in [&ifaces.ma, &ifaces.ms, &ifaces.sa].into_iter().flatten() {
                if !spec.thickness_m.is_finite() || !spec.eps_r.is_finite() || !spec.tan_delta.is_finite() {
                    return Err(Error::NonFinite("cQED payload 'tls.interfaces' contains non-finite value".into()));
                }
            }
        }
        Ok(())
    }

    pub fn scalar(&self) -> (String, Scalar) {
        encode_json(TLS_META_KEY, self)
    }

    pub fn try_scalar(&self) -> Result<(String, Scalar), Error> {
        self.validate_finite()?;
        Ok(self.scalar())
    }
}

/// Metadata describing one lumped Josephson / nonlinear port inside `CircuitRom`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RomPort {
    pub name: String,
    pub kind: String,
    pub l_j_h: Option<f64>,
    pub e_j_hz: Option<f64>,
    pub c_j_f: f64,
    pub e_l_hz: Option<f64>,
    pub phi_ext_rad: f64,
    pub n_g: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub squid_asymmetry: Option<f64>,
    pub z0_ohm: Option<f64>,
    pub direction: [f64; 3],
    pub formulation: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dc_shunted: Option<bool>,
}

/// Exact energy partition and terminal phasors of one converged `ems` eigenmode.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ModeEnergyRow {
    pub freq_hz: f64,
    pub q_factor: Option<f64>,
    pub u_elec_j: f64,
    pub u_mag_vol_j: f64,
    pub u_kin_ibc_j: f64,
    pub u_ind_jj_j: Vec<f64>,
    /// Complex port voltage phasor `(re, im)` in V at `U_elec = 1 J` normalization (or scaled consistently with `u_elec_j`).
    pub v_mj: Vec<[f64; 2]>,
    /// Complex port inductive current phasor `(re, im)` in A.
    pub i_mj: Vec<[f64; 2]>,
}

/// Multi-port Craig–Bampton passive reduced-order model `(K_r, C_r, M_r, B_r)` + exact modal energies.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CircuitRom {
    pub ports: Vec<RomPort>,
    pub r_static: usize,
    pub r_dyn: usize,
    /// Reduced passive stiffness matrix `K_r = Q^T (K + K_IBC) Q` (`r x r`).
    pub k_r: Vec<Vec<f64>>,
    /// Reduced loss matrix `C_r = Q^T C_IBC Q` (`r x r`, empty if lossless).
    #[serde(default)]
    pub c_r: Vec<Vec<f64>>,
    /// Reduced passive mass matrix `M_r = Q^T M Q` (`r x r`).
    pub m_r: Vec<Vec<f64>>,
    /// Reduced terminal incidence matrix `B_r = Q^T B` (`r x J`).
    pub b_r: Vec<Vec<f64>>,
    /// Passive 3D terminal capacitance matrix `C_port` (F, `J x J`, excluding parallel `C_j`).
    pub c_port_f: Vec<Vec<f64>>,
    pub modes: Vec<ModeEnergyRow>,
}

impl CircuitRom {
    pub fn of(result: &SolveResult) -> Option<Self> {
        decode_json(CIRCUIT_ROM_KEY, result)
    }

    pub fn validate_finite(&self) -> Result<(), Error> {
        check_finite_mat(&self.k_r, "circuit_rom.k_r")?;
        check_finite_mat(&self.c_r, "circuit_rom.c_r")?;
        check_finite_mat(&self.m_r, "circuit_rom.m_r")?;
        check_finite_mat(&self.b_r, "circuit_rom.b_r")?;
        check_finite_mat(&self.c_port_f, "circuit_rom.c_port_f")?;
        for p in &self.ports {
            let opt_bad = [p.l_j_h, p.e_j_hz, p.e_l_hz, p.squid_asymmetry, p.z0_ohm]
                .into_iter()
                .flatten()
                .any(|x| !x.is_finite());
            if opt_bad
                || !p.c_j_f.is_finite()
                || !p.phi_ext_rad.is_finite()
                || !p.n_g.is_finite()
                || p.direction.iter().any(|x| !x.is_finite())
            {
                return Err(Error::NonFinite("cQED payload 'circuit_rom.ports' contains non-finite value".into()));
            }
        }
        for m in &self.modes {
            if !m.freq_hz.is_finite()
                || m.q_factor.is_some_and(f64::is_nan)
                || !m.u_elec_j.is_finite()
                || !m.u_mag_vol_j.is_finite()
                || !m.u_kin_ibc_j.is_finite()
            {
                return Err(Error::NonFinite("cQED payload 'circuit_rom.modes' contains non-finite value".into()));
            }
            check_finite_slice(&m.u_ind_jj_j, "circuit_rom.modes.u_ind_jj_j")?;
            check_finite_cvec(&m.v_mj, "circuit_rom.modes.v_mj")?;
            check_finite_cvec(&m.i_mj, "circuit_rom.modes.i_mj")?;
        }
        Ok(())
    }

    pub fn scalar(&self) -> (String, Scalar) {
        encode_json(CIRCUIT_ROM_KEY, self)
    }

    pub fn try_scalar(&self) -> Result<(String, Scalar), Error> {
        self.validate_finite()?;
        Ok(self.scalar())
    }
}

/// Multi-frequency scattering, impedance, and admittance matrices from `ems` `driven` study.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DrivenPortData {
    pub freqs_hz: Vec<f64>,
    pub ports: Vec<String>,
    /// `[re, im]` reference port impedance at each frequency or per port (`n_freqs x P`, or `1 x P`).
    pub z0_ohm: Vec<Vec<[f64; 2]>>,
    /// `n_freqs x P x P` complex `[re, im]`.
    pub s_matrix: Vec<Vec<Vec<[f64; 2]>>>,
    /// `n_freqs x P x P` complex `[re, im]` in Ohms.
    pub z_matrix: Vec<Vec<Vec<[f64; 2]>>>,
    /// `n_freqs x P x P` complex `[re, im]` in Siemens.
    pub y_matrix: Vec<Vec<Vec<[f64; 2]>>>,
    pub hdm_solves: usize,
    pub rom_dim: usize,
    pub anchor_freqs_hz: Vec<f64>,
    pub max_residual: f64,
}

impl DrivenPortData {
    pub fn of(result: &SolveResult) -> Option<Self> {
        decode_json(DRIVEN_PORT_KEY, result)
    }

    pub fn validate_finite(&self) -> Result<(), Error> {
        check_finite_slice(&self.freqs_hz, "driven_port.freqs_hz")?;
        check_finite_slice(&self.anchor_freqs_hz, "driven_port.anchor_freqs_hz")?;
        if !self.max_residual.is_finite() {
            return Err(Error::NonFinite("cQED payload 'driven_port.max_residual' is not finite".into()));
        }
        for row in &self.z0_ohm {
            check_finite_cvec(row, "driven_port.z0_ohm")?;
        }
        for (mat, name) in [
            (&self.s_matrix, "driven_port.s_matrix"),
            (&self.z_matrix, "driven_port.z_matrix"),
            (&self.y_matrix, "driven_port.y_matrix"),
        ] {
            for plane in mat {
                for row in plane {
                    check_finite_cvec(row, name)?;
                }
            }
        }
        Ok(())
    }

    pub fn scalar(&self) -> (String, Scalar) {
        encode_json(DRIVEN_PORT_KEY, self)
    }

    pub fn try_scalar(&self) -> Result<(String, Scalar), Error> {
        self.validate_finite()?;
        Ok(self.scalar())
    }
}

/// Scalar key carrying per-cell goal-oriented Dual-Weighted Residual (DWR) error indicators (`ADR 0152`).
pub const CELL_ERROR_KEY: &str = "__cell_error_indicator__";

/// Unified goal-oriented cellwise error indicator payload attached to [`SolveResult`] during AMR
/// (including PML cells when present, retained only when `retain_amr_data` is enabled).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CellErrorIndicator {
    pub eta: Vec<f64>,
    pub goal: String,
    pub est_error: f64,
    pub includes_pml: bool,
    pub pml_share: f64,
}

impl CellErrorIndicator {
    pub fn of(result: &SolveResult) -> Option<Self> {
        decode_json(CELL_ERROR_KEY, result)
    }

    pub fn validate_finite(&self) -> Result<(), Error> {
        if self.eta.iter().any(|v| !v.is_finite() || *v < 0.0) {
            return Err(Error::NonFinite("CellErrorIndicator.eta contains negative or non-finite values".into()));
        }
        if !self.est_error.is_finite() {
            return Err(Error::NonFinite("CellErrorIndicator.est_error is not finite".into()));
        }
        if !self.pml_share.is_finite() || !(0.0..=1.0).contains(&self.pml_share) {
            return Err(Error::NonFinite(format!(
                "CellErrorIndicator.pml_share ({}) must be finite in [0, 1]",
                self.pml_share
            )));
        }
        Ok(())
    }

    pub fn scalar(&self) -> (String, Scalar) {
        encode_json(CELL_ERROR_KEY, self)
    }

    pub fn try_scalar(&self) -> Result<(String, Scalar), Error> {
        self.validate_finite()?;
        Ok(self.scalar())
    }

    pub fn strip_from(result: &mut SolveResult) {
        result.scalars.retain(|(k, _)| k != CELL_ERROR_KEY);
    }
}

/// Verifies that any cQED JSON payload stored under `key` parses cleanly (no silent `NaN`/`Inf` -> `null` corruption) and contains finite floats.
pub fn validate_cqed_scalar(key: &str, text: &str) -> Result<(), Error> {
    let parse_err = |what: &str, e: serde_json::Error| {
        Error::NonFinite(format!("cQED payload '{what}' is invalid or contains non-finite numbers: {e}"))
    };
    match key {
        CELL_ERROR_KEY => {
            serde_json::from_str::<CellErrorIndicator>(text).map_err(|e| parse_err(key, e))?.validate_finite()
        }
        ELECTRO_AMR_KEY => {
            serde_json::from_str::<ElectroAmrData>(text).map_err(|e| parse_err(key, e))?.validate_finite()
        }
        CAPACITANCE_KEY => {
            serde_json::from_str::<CapacitanceMatrixData>(text).map_err(|e| parse_err(key, e))?.validate_finite()
        }
        INDUCTANCE_KEY => {
            serde_json::from_str::<InductanceMatrixData>(text).map_err(|e| parse_err(key, e))?.validate_finite()
        }
        TLS_META_KEY => serde_json::from_str::<TlsMeta>(text).map_err(|e| parse_err(key, e))?.validate_finite(),
        CIRCUIT_ROM_KEY => serde_json::from_str::<CircuitRom>(text).map_err(|e| parse_err(key, e))?.validate_finite(),
        DRIVEN_PORT_KEY => {
            serde_json::from_str::<DrivenPortData>(text).map_err(|e| parse_err(key, e))?.validate_finite()
        }
        _ => Ok(()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cqed_payloads_round_trip_through_solve_result_scalars() {
        let cap = CapacitanceMatrixData {
            terminals: vec!["Q1_pad1".into(), "Q1_pad2".into()],
            maxwell_matrix_f: vec![vec![60e-15, -20e-15], vec![-20e-15, 65e-15]],
            mutual_matrix_f: vec![vec![40e-15, 20e-15], vec![20e-15, 45e-15]],
            ec_matrix_hz: vec![vec![3.5e8, 1.1e8], vec![1.1e8, 3.2e8]],
            ..Default::default()
        };
        let (_, Scalar::Text(cap_none_json)) = cap.scalar() else { panic!("expected text scalar") };
        let cap_none_val: serde_json::Value = serde_json::from_str(&cap_none_json).unwrap();
        assert!(cap_none_val.get("maxwell_lower_matrix_f").is_none());
        assert!(cap_none_val.get("maxwell_upper_matrix_f").is_none());
        assert!(cap_none_val.get("maxwell_mid_matrix_f").is_none());
        assert!(cap_none_val.get("maxwell_error_bound_f").is_none());

        let cap_with_bounds = CapacitanceMatrixData {
            maxwell_lower_matrix_f: Some(vec![vec![58e-15, -19e-15], vec![-19e-15, 63e-15]]),
            maxwell_upper_matrix_f: Some(vec![vec![62e-15, -21e-15], vec![-21e-15, 67e-15]]),
            maxwell_mid_matrix_f: Some(vec![vec![60e-15, -20e-15], vec![-20e-15, 65e-15]]),
            maxwell_error_bound_f: Some(vec![vec![2e-15, 2e-15], vec![2e-15, 2e-15]]),
            ..cap.clone()
        };
        let res_bounds = SolveResult { scalars: vec![cap_with_bounds.scalar()], ..Default::default() };
        assert_eq!(CapacitanceMatrixData::of(&res_bounds), Some(cap_with_bounds));

        let cell_ind = CellErrorIndicator {
            eta: vec![1.0e-3, 2.5e-4, 0.0],
            goal: "q_factor".into(),
            est_error: -1.1e-3,
            includes_pml: true,
            pml_share: 0.2,
        };
        let (k_ce, sc_ce) = cell_ind.try_scalar().unwrap();
        let Scalar::Text(txt_ce) = &sc_ce else { panic!("expected text scalar") };
        validate_cqed_scalar(&k_ce, txt_ce).unwrap();
        let mut res_ce = SolveResult { scalars: vec![(k_ce, sc_ce)], ..Default::default() };
        assert_eq!(CellErrorIndicator::of(&res_ce), Some(cell_ind));
        CellErrorIndicator::strip_from(&mut res_ce);
        assert_eq!(CellErrorIndicator::of(&res_ce), None);

        let tls = TlsMeta {
            domain_eps_r: [(1, 1.0), (2, 11.45)].into(),
            domain_names: [(1, "vacuum".into()), (2, "silicon".into())].into(),
            conductor_labels: vec![3, 4],
            sheet_labels: vec![4],
            sheet_thickness_m: [(4, 100e-9)].into(),
            pec_labels: vec![3],
            interfaces: Some(TlsInterfaces {
                ma: Some(TlsInterfaceSpec { thickness_m: 3.0e-9, eps_r: 9.8, tan_delta: 1.5e-3 }),
                ms: Some(TlsInterfaceSpec { thickness_m: 2.0e-9, eps_r: 9.8, tan_delta: 1.5e-3 }),
                sa: Some(TlsInterfaceSpec { thickness_m: 2.0e-9, eps_r: 3.9, tan_delta: 1.5e-3 }),
            }),
        };
        let rom = CircuitRom {
            ports: vec![RomPort {
                name: "Q1_JJ".into(),
                kind: "lumped_jj".into(),
                l_j_h: Some(8.15e-9),
                e_j_hz: Some(20.06e9),
                c_j_f: 2.0e-15,
                e_l_hz: Some(1.0e9),
                phi_ext_rad: std::f64::consts::PI,
                n_g: 0.0,
                squid_asymmetry: Some(0.1),
                z0_ohm: None,
                direction: [1.0, 0.0, 0.0],
                formulation: "rank1".into(),
                dc_shunted: Some(true),
            }],
            r_static: 1,
            r_dyn: 1,
            k_r: vec![vec![1.0, 0.0], vec![0.0, 2.0]],
            c_r: vec![],
            m_r: vec![vec![1.0, 0.0], vec![0.0, 1.0]],
            b_r: vec![vec![0.5], vec![0.1]],
            c_port_f: vec![vec![19.37e-15]],
            modes: vec![ModeEnergyRow {
                freq_hz: 6.5e9,
                q_factor: None,
                u_elec_j: 1.0,
                u_mag_vol_j: 0.8,
                u_kin_ibc_j: 0.05,
                u_ind_jj_j: vec![0.15],
                v_mj: vec![[1.2, 0.0]],
                i_mj: vec![[0.0, -3.5e-3]],
            }],
        };
        let res = SolveResult { scalars: vec![cap.scalar(), tls.scalar(), rom.scalar()], ..Default::default() };
        assert_eq!(CapacitanceMatrixData::of(&res), Some(cap));
        assert_eq!(TlsMeta::of(&res), Some(tls));
        assert_eq!(CircuitRom::of(&res), Some(rom));
    }
}
