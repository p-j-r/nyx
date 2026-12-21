// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Richardson and log-SPD Stieltjes extrapolation for mesh convergence.

use super::{E_CHARGE, PLANCK_H};
use crate::meshing::MeshedModel;
use nyx_physics::{CapacitanceMatrixData, Error, Scalar, SolveResult, SpatialErrorEstimate, CAPACITANCE_KEY};
use serde_json::Value;

#[allow(clippy::needless_range_loop)]
pub(super) fn invert_spd_ec_matrix(maxwell: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, Error> {
    let n = maxwell.len();
    if n == 0 {
        return Ok(vec![]);
    }
    let mut flat = Vec::with_capacity(n * n);
    for row in maxwell {
        flat.extend_from_slice(row);
    }
    let (eigs, vecs) = femcore::linalg::driver::dense_eigh(&flat, n).map_err(Error::from_kernel)?;
    let lam_max = eigs.iter().copied().fold(0.0_f64, f64::max);
    let scale = (E_CHARGE * E_CHARGE) / (2.0 * PLANCK_H);
    let mut ec = vec![vec![0.0; n]; n];
    if lam_max <= 0.0 {
        return Ok(ec);
    }
    for k in 0..n {
        if eigs[k] > 1e-13 * lam_max {
            let inv_l = scale / eigs[k];
            for i in 0..n {
                for j in 0..n {
                    ec[i][j] += inv_l * vecs[k][i] * vecs[k][j];
                }
            }
        }
    }
    for i in 0..n {
        for j in (i + 1)..n {
            let s = 0.5 * (ec[i][j] + ec[j][i]);
            ec[i][j] = s;
            ec[j][i] = s;
        }
    }
    Ok(ec)
}

#[allow(clippy::needless_range_loop)]
pub(super) fn mutual_from_maxwell(maxwell: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = maxwell.len();
    let mut mutual = vec![vec![0.0; n]; n];
    for i in 0..n {
        let mut sum_row = 0.0;
        for k in 0..n {
            sum_row += maxwell[i][k];
            if i != k {
                mutual[i][k] = -maxwell[i][k];
            }
        }
        mutual[i][i] = sum_row;
    }
    mutual
}

/// Two-grid Richardson extrapolation of a multi-terminal Maxwell capacitance matrix (`r = h_coarse / h_fine > 1.0`, `order = p > 0.0`).
/// Returns `(extrapolated_data, per_entry_rel_error, max_entry_rel_error)`.
#[allow(clippy::needless_range_loop)]
pub fn extrapolate_capacitance(
    coarse: &CapacitanceMatrixData,
    fine: &CapacitanceMatrixData,
    method: &str,
    r: f64,
    order: f64,
) -> Result<(CapacitanceMatrixData, Vec<Vec<f64>>, f64), Error> {
    if !(r.is_finite() && r > 1.0) {
        return Err(Error::invalid("Richardson extrapolation requires element-size ratio `r > 1`"));
    }
    if !(order.is_finite() && order > 0.0) {
        return Err(Error::invalid("`extrapolate_order` must be a finite number above zero"));
    }
    if coarse.terminals != fine.terminals {
        return Err(Error::invalid("the coarse and fine capacitance matrices do not have the same terminal list"));
    }
    let n = fine.terminals.len();
    if coarse.maxwell_matrix_f.len() != n
        || fine.maxwell_matrix_f.len() != n
        || coarse.maxwell_matrix_f.iter().any(|row| row.len() != n)
        || fine.maxwell_matrix_f.iter().any(|row| row.len() != n)
    {
        return Err(Error::invalid("capacitance matrix dimensions do not match terminal count"));
    }
    let rp = r.powf(order);
    let w1 = rp / (rp - 1.0);
    let w0 = w1 - 1.0;
    let c_c = &coarse.maxwell_matrix_f;
    let c_f = &fine.maxwell_matrix_f;
    let mut c_r = vec![vec![0.0; n]; n];

    match method {
        "richardson_log_spd" => {
            for i in 0..n {
                for j in (i + 1)..n {
                    let af = 0.5 * (c_f[i][j].abs() + c_f[j][i].abs());
                    let ac = 0.5 * (c_c[i][j].abs() + c_c[j][i].abs());
                    let m_r = if af > 1e-30 && ac > 1e-30 { (w1 * af.ln() - w0 * ac.ln()).exp() } else { af };
                    c_r[i][j] = -m_r;
                    c_r[j][i] = -m_r;
                }
            }
            for i in 0..n {
                let sum_off_c: f64 = (0..n).filter(|&j| j != i).map(|j| c_c[i][j].abs()).sum();
                let self_inf_c = (c_c[i][i] - sum_off_c).max(0.0);
                let sum_off_f: f64 = (0..n).filter(|&j| j != i).map(|j| c_f[i][j].abs()).sum();
                let self_inf_f = (c_f[i][i] - sum_off_f).max(0.0);
                let self_inf_r = if self_inf_f > 1e-30 && self_inf_c > 1e-30 {
                    (w1 * self_inf_f.ln() - w0 * self_inf_c.ln()).exp()
                } else {
                    self_inf_f.max(0.0)
                };
                let sum_off_r: f64 = (0..n).filter(|&j| j != i).map(|j| c_r[i][j].abs()).sum();
                c_r[i][i] = sum_off_r + self_inf_r;
            }
        }
        "richardson_linear" => {
            for i in 0..n {
                for j in i..n {
                    let cf = 0.5 * (c_f[i][j] + c_f[j][i]);
                    let cc = 0.5 * (c_c[i][j] + c_c[j][i]);
                    let val = w1 * cf - w0 * cc;
                    c_r[i][j] = val;
                    c_r[j][i] = val;
                }
            }
        }
        other => {
            return Err(Error::invalid(format!(
                "`extrapolate` must be \"richardson_log_spd\" or \"richardson_linear\", not '{other}'"
            )));
        }
    }

    let mutual_matrix_f = mutual_from_maxwell(&c_r);
    let ec_matrix_hz = invert_spd_ec_matrix(&c_r)?;
    let mut per_entry_rel_error = vec![vec![0.0; n]; n];
    let mut max_entry_rel_error = 0.0_f64;
    for i in 0..n {
        for j in 0..n {
            let scale = c_r[i][j].abs().max(c_f[i][j].abs());
            let rel = if scale < 1e-30 { 0.0 } else { (c_r[i][j] - c_f[i][j]).abs() / scale };
            per_entry_rel_error[i][j] = rel;
            max_entry_rel_error = max_entry_rel_error.max(rel);
        }
    }

    let data = CapacitanceMatrixData {
        terminals: fine.terminals.clone(),
        maxwell_matrix_f: c_r,
        mutual_matrix_f,
        ec_matrix_hz,
        ..Default::default()
    };
    Ok((data, per_entry_rel_error, max_entry_rel_error))
}

/// Replaces the `CapacitanceMatrixData` payload (and matching `C_*` / `E_C_*` scalars and solution values) in `result` with `cap`.
pub fn apply_extrapolated_capacitance(result: &mut SolveResult, cap: &CapacitanceMatrixData) {
    let encoded = cap.scalar();
    if let Some(slot) = result.scalars.iter_mut().find(|(k, _)| k == CAPACITANCE_KEY) {
        *slot = encoded;
    } else {
        result.scalars.push(encoded);
    }

    let n = cap.terminals.len();
    let set_num = |scalars: &mut Vec<(String, Scalar)>, key: &str, val: f64| {
        if let Some((_, s)) = scalars.iter_mut().find(|(k, _)| k == key) {
            *s = Scalar::Num(val);
        }
    };
    if n >= 1 && cap.maxwell_matrix_f.len() == n {
        set_num(&mut result.scalars, "stored energy W_e (J; per metre in 2D)", 0.5 * cap.maxwell_matrix_f[0][0]);
        if n == 1 {
            set_num(
                &mut result.scalars,
                "capacitance C = 2 W_e / dV^2 (F; per metre in 2D)",
                cap.maxwell_matrix_f[0][0],
            );
        }
        for i in 0..n {
            for j in 0..n {
                set_num(
                    &mut result.scalars,
                    &format!("C_{}_{} (F)", cap.terminals[i], cap.terminals[j]),
                    cap.maxwell_matrix_f[i][j],
                );
                set_num(&mut result.scalars, &format!("C_{i}_{j} (F)"), cap.maxwell_matrix_f[i][j]);
                if cap.ec_matrix_hz.len() == n && cap.ec_matrix_hz[i].len() == n {
                    set_num(
                        &mut result.scalars,
                        &format!("E_C_{}_{} (Hz)", cap.terminals[i], cap.terminals[j]),
                        cap.ec_matrix_hz[i][j],
                    );
                    set_num(&mut result.scalars, &format!("E_C_{i}_{j} (Hz)"), cap.ec_matrix_hz[i][j]);
                }
            }
        }
        if result.solutions.len() == n {
            for j in 0..n {
                result.solutions[j].value = Some(cap.maxwell_matrix_f[j][j]);
            }
        }
    }
}

/// Extracts the extrapolated `CapacitanceMatrixData` from a finished `convergence_check` JSON reply, if one was computed.
pub fn extrapolated_capacitance(answer: &Value) -> Option<CapacitanceMatrixData> {
    let v = answer.get("extrapolated")?.get("capacitance_matrix")?;
    if v.is_null() {
        return None;
    }
    serde_json::from_value(v.clone()).ok()
}

/// Whether a finished `convergence_check` JSON reply asked to promote its extrapolated values onto the stored result.
pub fn should_apply_extrapolated(answer: &Value) -> bool {
    answer.get("extrapolated").and_then(|e| e.get("apply_extrapolated")).and_then(Value::as_bool).unwrap_or(false)
}

/// Extracts the [`SpatialErrorEstimate`] emitted by a finished `convergence_check` JSON reply, if present.
pub fn spatial_error_estimate(answer: &Value) -> Option<SpatialErrorEstimate> {
    let v = answer.get("spatial_error_estimate")?;
    if v.is_null() {
        return None;
    }
    serde_json::from_value(v.clone()).ok()
}

pub(super) fn is_conforming_volumetric_fem_cap(fine_result: &SolveResult) -> bool {
    if fine_result.physics != "dfs"
        || !matches!(fine_result.study.as_str(), "electrostatic" | "axisymmetric_electrostatic")
    {
        return false;
    }
    if fine_result.log.iter().any(|l| l.contains("planar_bem")) {
        return false;
    }
    fine_result.scalars.iter().any(|(k, _)| k == "maxwell_raw_asymmetry_rel" || k == "V min (V)")
}

#[derive(Clone, Debug)]
pub(super) struct CapExtrapolationBounds {
    pub monotone_diagonal: bool,
    pub monotone_loewner: bool,
    pub upper_bound_violated: bool,
    pub diag_increased_terminals: Vec<usize>,
    pub extrap_exceeds_fine_diag_terminals: Vec<usize>,
    pub loewner_min_eig_coarse_minus_fine: f64,
    pub loewner_min_eig_fine_minus_extrap: f64,
}

fn sym_min_eig(a: &[Vec<f64>], b: &[Vec<f64>]) -> (f64, f64) {
    let n = a.len();
    if n == 0 {
        return (0.0, 0.0);
    }
    let mut d = femcore::linalg::dense::Dense::<f64>::zeros(n, n);
    let mut fa = femcore::linalg::dense::Dense::<f64>::zeros(n, n);
    for i in 0..n {
        for j in 0..n {
            let aij = 0.5 * (a[i][j] + a[j][i]);
            let bij = 0.5 * (b[i][j] + b[j][i]);
            d[(i, j)] = aij - bij;
            fa[(i, j)] = aij;
        }
    }
    let min_d = femcore::linalg::dense::hermitian_eig(&d).ok().and_then(|(w, _)| w.first().copied()).unwrap_or(0.0);
    let max_a = femcore::linalg::dense::hermitian_eig(&fa)
        .ok()
        .and_then(|(w, _)| w.iter().copied().fold(None::<f64>, |m, v| Some(m.map_or(v.abs(), |p| p.max(v.abs())))))
        .unwrap_or(0.0);
    (min_d, max_a)
}

pub(super) fn check_capacitance_extrapolation_bounds(
    coarse: &CapacitanceMatrixData,
    fine: &CapacitanceMatrixData,
    extrap: &CapacitanceMatrixData,
    is_conforming_fem: bool,
) -> CapExtrapolationBounds {
    const REL_TOL: f64 = 1.0e-9;
    const UPPER_BOUND_BLOCK_TOL: f64 = 5.0e-3;
    let n = fine.maxwell_matrix_f.len();
    let mut diag_increased_terminals = Vec::new();
    let mut extrap_exceeds_fine_diag_terminals = Vec::new();
    let mut trace_fine = 0.0;
    let mut trace_extrap = 0.0;
    for i in 0..n {
        let cc = coarse.maxwell_matrix_f[i][i];
        let cf = fine.maxwell_matrix_f[i][i];
        let ce = extrap.maxwell_matrix_f[i][i];
        trace_fine += cf;
        trace_extrap += ce;
        if cf > cc * (1.0 + REL_TOL) + 1.0e-30 {
            diag_increased_terminals.push(i);
        }
    }
    let trace_exceeds = trace_extrap > trace_fine * (1.0 + REL_TOL) + 1.0e-30;
    for i in 0..n {
        let cf = fine.maxwell_matrix_f[i][i];
        let ce = extrap.maxwell_matrix_f[i][i];
        if ce > cf * (1.0 + UPPER_BOUND_BLOCK_TOL) + 1.0e-30
            || (trace_exceeds && ce > cf * (1.0 + REL_TOL) + 1.0e-30)
        {
            extrap_exceeds_fine_diag_terminals.push(i);
        }
    }
    let (loewner_min_eig_coarse_minus_fine, scale_cf) =
        sym_min_eig(&coarse.maxwell_matrix_f, &fine.maxwell_matrix_f);
    let (loewner_min_eig_fine_minus_extrap, scale_fe) =
        sym_min_eig(&fine.maxwell_matrix_f, &extrap.maxwell_matrix_f);
    let monotone_diagonal = diag_increased_terminals.is_empty();
    let monotone_loewner = loewner_min_eig_coarse_minus_fine >= -REL_TOL * scale_cf.max(1.0e-30);
    let extrap_loewner_up = loewner_min_eig_fine_minus_extrap < -UPPER_BOUND_BLOCK_TOL * scale_fe.max(1.0e-30);
    let upper_bound_violated =
        is_conforming_fem && (trace_exceeds || !extrap_exceeds_fine_diag_terminals.is_empty() || extrap_loewner_up);
    CapExtrapolationBounds {
        monotone_diagonal,
        monotone_loewner,
        upper_bound_violated,
        diag_increased_terminals,
        extrap_exceeds_fine_diag_terminals,
        loewner_min_eig_coarse_minus_fine,
        loewner_min_eig_fine_minus_extrap,
    }
}

pub(super) fn default_extrapolate_order(fine_model: &MeshedModel, fine_result: &SolveResult) -> f64 {
    let has_cap = CapacitanceMatrixData::of(fine_result).is_some();
    let has_sheets = nyx_physics::TlsMeta::of(fine_result).is_some_and(|t| !t.sheet_labels.is_empty())
        || fine_model
            .evaluated()
            .list
            .features
            .iter()
            .any(|f| !f.suppressed && matches!(f.op, geom::model::Op::Sheet { .. }));
    if has_cap && (fine_model.mesh().dim() == 3 || has_sheets) {
        1.0
    } else {
        (2 * fine_result.order.max(1) as usize) as f64
    }
}
