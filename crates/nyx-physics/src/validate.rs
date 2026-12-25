// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Structural validation of a problem against the descriptors of its physics: the study and condition kinds exist, parameters have the
//! declared type and range, unknown keys are reported, material property names are ones the physics reads (ROUGH_SPOTS R12). What
//! needs the mesh or the physics itself stays in `Physics::validate`.

use crate::desc::{ParamDesc, ParamKind, PropKind};
use crate::error::Error;
use crate::physics::Physics;
use crate::spec::{MaterialAssign, ProblemSpec, PropValue};
use serde_json::Value;

pub fn validate_spec(p: &dyn Physics, spec: &ProblemSpec) -> Result<(), Error> {
    if spec.format != crate::spec::FORMAT {
        return Err(Error::invalid(format!(
            "problem format {} is not supported (this program reads format {})",
            spec.format,
            crate::spec::FORMAT
        )));
    }
    if spec.physics != p.id() {
        return Err(Error::invalid(format!("the problem is for '{}' but was given to '{}'", spec.physics, p.id())));
    }
    // the orders a physics supports are its own business (`Physics::validate`); the envelope only refuses nonsense
    if spec.order == 0 || spec.order > 9 {
        return Err(Error::invalid(format!("element order must be a whole number from 1 to 9, got {}", spec.order)));
    }
    let studies = p.studies();
    let study = studies.iter().find(|s| s.kind == spec.study.kind).ok_or_else(|| {
        Error::Unsupported(format!(
            "{} has no study '{}' (it has: {})",
            p.name(),
            spec.study.kind,
            studies.iter().map(|s| s.kind.as_str()).collect::<Vec<_>>().join(", ")
        ))
    })?;
    check_params(&spec.study.params, &study.params, &format!("study '{}'", study.kind))?;
    check_params(&spec.params, &p.params(), "the physics options")?;
    let kinds = p.bc_kinds();
    for (i, bc) in spec.bcs.iter().enumerate() {
        let d = kinds.iter().find(|k| k.kind == bc.kind).ok_or_else(|| {
            Error::Unsupported(format!(
                "{} has no condition '{}' (it has: {})",
                p.name(),
                bc.kind,
                kinds.iter().map(|k| k.kind.as_str()).collect::<Vec<_>>().join(", ")
            ))
        })?;
        if bc.on.trim().is_empty() {
            return Err(Error::invalid(format!(
                "condition {} ('{}') does not say where it applies (`on`)",
                i + 1,
                bc.kind
            )));
        }
        check_params(&bc.params, &d.params, &format!("condition '{}'", bc.kind))?;
    }
    let props = p.properties();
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
        p.id() == "ems"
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
    let is_aux_em_tensor = |name: &str| {
        has_eps_r
            && (matches!(
                name,
                "loss_tangent" | "tan_delta" | "sigma" | "eps_r_im" | "mu_r_im" | "faraday_rotation_deg_per_cm"
            ) || is_gyro_key(name)
                || is_eo_pe_key(name)
                || (p.id() == "ems" && name == "mu_r"))
    };
    let check_faraday_gyro_conflict = |region: &str, has_faraday: bool, has_gyro: bool| -> Result<(), Error> {
        if has_faraday && has_gyro {
            return Err(Error::invalid(format!(
                "region '{region}': cannot specify both 'faraday_rotation_deg_per_cm' and 'gyrotropy'/'gyro_e'"
            )));
        }
        Ok(())
    };
    let is_eo_coeff_key = |name: &str| -> bool {
        p.id() == "ems"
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
    };
    let check_eo_si_range = |region: &str, name: &str, v: f64| -> Result<(), Error> {
        if is_eo_coeff_key(name) && v.abs() > 1.0e-6 {
            return Err(Error::invalid(format!(
                "region '{region}': electro-optic coefficient '{name}' = {v} exceeds 1e-6 m/V; inline electro-optic coefficients must be in SI units (m/V, e.g. 30.9e-12 for 30.9 pm/V), not pm/V"
            )));
        }
        Ok(())
    };
    let validate_tensor_map = |region: &str,
                               map: &std::collections::BTreeMap<String, crate::spec::PropValue>|
     -> Result<(), Error> {
        check_faraday_gyro_conflict(
            region,
            map.contains_key("faraday_rotation_deg_per_cm"),
            map.contains_key("gyrotropy") || map.contains_key("gyro_e"),
        )?;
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
                continue;
            }
            let desc_kind = if is_aux_em_tensor(name) {
                PropKind::Tensor
            } else if let Some(desc) = props.iter().find(|d| &d.name == name) {
                desc.kind
            } else {
                return Err(Error::invalid(format!(
                    "region '{region}': {} does not read a property '{name}' (it reads: {})",
                    p.name(),
                    props.iter().map(|d| d.name.as_str()).collect::<Vec<_>>().join(", ")
                )));
            };
            let allow_non_symmetric = (p.id() == "ems"
                && matches!(name.as_str(), "eps_r" | "eps_r_im" | "mu_r" | "mu_r_im"))
                || is_gyro_key(name);
            match v {
                PropValue::Scalar(x) => {
                    if desc_kind == PropKind::Matrix3x6 {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' must be a 3x6 matrix, not a scalar number"
                        )));
                    }
                    if !x.is_finite() {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' is not a finite number"
                        )));
                    }
                    check_eo_si_range(region, name, *x)?;
                    if matches!(name.as_str(), "loss_tangent" | "tan_delta") && *x < 0.0 {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' must be non-negative, got {x}"
                        )));
                    }
                }
                PropValue::Diag(d) => {
                    if desc_kind != PropKind::Tensor {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' must be a scalar number, not a tensor"
                        )));
                    }
                    if d.iter().any(|x| !x.is_finite()) {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' has a non-finite tensor component"
                        )));
                    }
                    if matches!(name.as_str(), "loss_tangent" | "tan_delta") && d.iter().any(|&x| x < 0.0) {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' must be non-negative in every direction"
                        )));
                    }
                }
                PropValue::Sym6(s6) => {
                    if name == "faraday_rotation_deg_per_cm" {
                        return Err(Error::invalid(format!(
                            "region '{region}': property 'faraday_rotation_deg_per_cm' must be a scalar number or 3-component vector [tx, ty, tz]"
                        )));
                    }
                    if desc_kind != PropKind::Tensor {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' must be a scalar number, not a tensor"
                        )));
                    }
                    if s6.iter().any(|x| !x.is_finite()) {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' has a non-finite tensor component"
                        )));
                    }
                    if matches!(name.as_str(), "loss_tangent" | "tan_delta") {
                        femcore::material::tensor::TensorProp::Symmetric([s6[0], s6[1], s6[2], s6[5], s6[4], s6[3]])
                            .check(femcore::material::tensor::Requirement::NonNegative, name)
                            .map_err(|msg| Error::invalid(format!("region '{region}': {msg}")))?;
                    }
                }
                PropValue::Matrix(mat) => {
                    if name == "faraday_rotation_deg_per_cm" {
                        return Err(Error::invalid(format!(
                            "region '{region}': property 'faraday_rotation_deg_per_cm' must be a scalar number or 3-component vector [tx, ty, tz]"
                        )));
                    }
                    if desc_kind != PropKind::Tensor {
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
                    if !allow_non_symmetric
                        && ((mat[0][1] - mat[1][0]).abs() > tol
                            || (mat[0][2] - mat[2][0]).abs() > tol
                            || (mat[1][2] - mat[2][1]).abs() > tol)
                    {
                        return Err(Error::invalid(format!(
                            "region '{region}': tensor property '{name}' must be symmetric"
                        )));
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
                }
                PropValue::Matrix3x6(mat) => {
                    if desc_kind != PropKind::Matrix3x6 {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' cannot use a 3x6 matrix"
                        )));
                    }
                    if mat.iter().flatten().any(|x| !x.is_finite()) {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' has a non-finite 3x6 matrix component"
                        )));
                    }
                }
            }
        }
        Ok(())
    };
    for (region, m) in &spec.materials {
        match m {
            MaterialAssign::Props(map) => {
                check_faraday_gyro_conflict(
                    region,
                    map.contains_key("faraday_rotation_deg_per_cm"),
                    map.contains_key("gyrotropy") || map.contains_key("gyro_e"),
                )?;
                for (name, v) in map {
                    let desc = props.iter().find(|d| &d.name == name);
                    let allowed = desc.is_some() || is_aux_em_tensor(name);
                    if !allowed {
                        return Err(Error::invalid(format!(
                            "region '{region}': {} does not read a property '{name}' (it reads: {})",
                            p.name(),
                            props.iter().map(|d| d.name.as_str()).collect::<Vec<_>>().join(", ")
                        )));
                    }
                    if desc.is_some_and(|d| d.kind == PropKind::Matrix3x6) {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' must be a 3x6 matrix, not a scalar number"
                        )));
                    }
                    if !v.is_finite() {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' is not a finite number"
                        )));
                    }
                    check_eo_si_range(region, name, *v)?;
                    if matches!(name.as_str(), "loss_tangent" | "tan_delta") && *v < 0.0 {
                        return Err(Error::invalid(format!(
                            "region '{region}': property '{name}' must be non-negative, got {v}"
                        )));
                    }
                }
            }
            MaterialAssign::PropsTensor(map) => validate_tensor_map(region, map)?,
            MaterialAssign::Override { material, euler_deg, overrides } => {
                if material.trim().is_empty() {
                    return Err(Error::invalid(format!("region '{region}': material name cannot be empty")));
                }
                if let Some(angles) = euler_deg {
                    if angles.iter().any(|x| !x.is_finite()) {
                        return Err(Error::invalid(format!(
                            "region '{region}': euler_deg must contain finite numbers"
                        )));
                    }
                }
                validate_tensor_map(region, overrides)?;
            }
            MaterialAssign::Named(_) | MaterialAssign::Oriented { .. } => {}
        }
    }
    Ok(())
}

/// Checks `value` (null or an object) against `descs`.
pub fn check_params(value: &Value, descs: &[ParamDesc], what: &str) -> Result<(), Error> {
    let empty = serde_json::Map::new();
    let obj = match value {
        Value::Null => &empty,
        Value::Object(m) => m,
        _ => return Err(Error::invalid(format!("{what}: parameters must be an object"))),
    };
    for k in obj.keys() {
        if !descs.iter().any(|d| &d.name == k) {
            let known: Vec<&str> = descs.iter().map(|d| d.name.as_str()).collect();
            return Err(Error::invalid(format!(
                "{what}: unknown parameter '{k}' (known: {})",
                if known.is_empty() { "none".into() } else { known.join(", ") }
            )));
        }
    }
    for d in descs {
        match obj.get(&d.name) {
            None | Some(Value::Null) => {
                if d.required {
                    return Err(Error::invalid(format!("{what}: parameter '{}' ({}) is required", d.name, d.label)));
                }
            }
            Some(v) => {
                check_value(v, d, what).map_err(|m| Error::invalid(format!("{what}: parameter '{}': {m}", d.name)))?
            }
        }
    }
    Ok(())
}

fn check_value(v: &Value, d: &ParamDesc, what: &str) -> Result<(), String> {
    match &d.kind {
        ParamKind::Number { min, max, .. } => {
            let x = v.as_f64().filter(|x| x.is_finite()).ok_or("must be a finite number")?;
            if min.is_some_and(|m| x < m) || max.is_some_and(|m| x > m) {
                return Err(format!(
                    "{x} is outside the range {}..{}",
                    min.map_or("-inf".into(), |m| m.to_string()),
                    max.map_or("inf".into(), |m| m.to_string())
                ));
            }
        }
        ParamKind::Integer { min, max, .. } => {
            let x = v.as_i64().ok_or("must be an integer")?;
            if min.is_some_and(|m| x < m) || max.is_some_and(|m| x > m) {
                return Err(format!(
                    "{x} is outside the range {}..{}",
                    min.map_or("-inf".into(), |m| m.to_string()),
                    max.map_or("inf".into(), |m| m.to_string())
                ));
            }
        }
        ParamKind::Bool { .. } => {
            v.as_bool().ok_or("must be true or false")?;
        }
        ParamKind::Choice { options, .. } => {
            if d.name == "reconstruct_fields" && v.is_boolean() {
                return Ok(());
            }
            let s = v.as_str().ok_or("must be text")?;
            if !options.iter().any(|o| o == s) {
                return Err(format!("'{s}' is not one of {}", options.join(", ")));
            }
        }
        ParamKind::Vector { len, .. } => {
            let a = v.as_array().ok_or("must be a list of numbers")?;
            if what == "condition 'load'" && d.name == "traction" {
                let valid = a.len() == *len
                    && a.iter().all(|x| {
                        x.as_f64().is_some_and(f64::is_finite) || x.as_str().is_some_and(|s| !s.trim().is_empty())
                    });
                if !valid {
                    return Err(format!("must be {len} finite numbers or non-empty formula strings"));
                }
            } else if a.len() != *len || a.iter().any(|x| !x.as_f64().is_some_and(f64::is_finite)) {
                return Err(format!("must be {len} finite numbers"));
            }
        }
        ParamKind::Text { .. } => {
            v.as_str().ok_or("must be text")?;
        }
        ParamKind::Names { .. } => {
            let a = v.as_array().ok_or("must be a list of region names")?;
            if a.iter().any(|x| !x.is_string()) {
                return Err("must be a list of region names".into());
            }
        }
        ParamKind::Numbers { .. } => {
            let a = v.as_array().ok_or("must be a list of numbers")?;
            if a.iter().any(|x| !x.as_f64().is_some_and(f64::is_finite)) {
                return Err("must be a list of finite numbers".into());
            }
        }
    }
    Ok(())
}

fn cell_field_nonfinite_counts(
    cf: &crate::result::CellField,
    order: u8,
    mixed: Option<&femcore::mesh::mixed::MixedDiscretisation>,
) -> (usize, usize) {
    if let Some(m) = mixed.filter(|m| !m.is_pure_simplex()) {
        if cf.nloc > 0 && cf.re.len() == m.n_cells() * cf.nloc {
            let space = femcore::fields::mixed_lagrange_space_for_stride(m, cf.effective_order(order), cf.nloc);
            if cf.nloc == m.max_lagrange_nloc(space) {
                let stride = cf.nloc;
                let has_im = cf.im.len() == cf.re.len();
                let (mut bad_re, mut bad_im) = (0usize, 0usize);
                for (mc, &ct) in m.cell_types.iter().enumerate().take(m.n_cells()) {
                    let nloc = femcore::fem_mixed::lagrange_nloc(ct, space);
                    let base = mc * stride;
                    for a in 0..nloc {
                        if !cf.re[base + a].is_finite() {
                            bad_re += 1;
                        }
                        if has_im && !cf.im[base + a].is_finite() {
                            bad_im += 1;
                        }
                    }
                    // Trailing slots `nloc..stride` on heterogeneous mixed meshes hold NaN padding, never Inf.
                    for a in nloc..stride {
                        if cf.re[base + a].is_infinite() {
                            bad_re += 1;
                        }
                        if has_im && cf.im[base + a].is_infinite() {
                            bad_im += 1;
                        }
                    }
                }
                if !cf.im.is_empty() && !has_im {
                    bad_im = cf.im.iter().filter(|v| !v.is_finite()).count();
                }
                return (bad_re, bad_im);
            }
        }
    }
    (cf.re.iter().filter(|v| !v.is_finite()).count(), cf.im.iter().filter(|v| !v.is_finite()).count())
}

fn check_result_finite_impl(
    result: &crate::result::SolveResult,
    mixed: Option<&femcore::mesh::mixed::MixedDiscretisation>,
) -> Result<(), Error> {
    for (k, sol) in result.solutions.iter().enumerate() {
        if let Some(v) = sol.value {
            if !v.is_finite() {
                return Err(Error::NonFinite(format!(
                    "the solution is not finite: value of solution {} ('{}') is {v}; check materials, boundary conditions and the mesh",
                    k + 1,
                    sol.label,
                )));
            }
        }
        if let Some(ev) = sol.eigenvalue {
            if !ev[0].is_finite() || !ev[1].is_finite() {
                return Err(Error::NonFinite(format!(
                    "the solution is not finite: eigenvalue of solution {} ('{}') is {ev:?}; check materials, boundary conditions and the mesh",
                    k + 1,
                    sol.label,
                )));
            }
        }
        for f in &sol.fields {
            let bad = f.values.iter().filter(|v| !v.is_finite()).count();
            if bad > 0 {
                return Err(Error::NonFinite(format!(
                    "the solution is not finite: field '{}' of solution {} ('{}') has {bad} NaN/infinite values out of {}; check materials, boundary conditions and the mesh",
                    f.name,
                    k + 1,
                    sol.label,
                    f.values.len()
                )));
            }
        }
        for cf in &sol.cell_fields {
            let (bad_re, bad_im) = cell_field_nonfinite_counts(cf, result.order, mixed);
            if bad_re > 0 || bad_im > 0 {
                return Err(Error::NonFinite(format!(
                    "the solution is not finite: cell field '{}' of solution {} ('{}') has {bad_re}/{} bad real and {bad_im}/{} bad imaginary values; check materials, boundary conditions and the mesh",
                    cf.name,
                    k + 1,
                    sol.label,
                    cf.re.len(),
                    cf.im.len(),
                )));
            }
        }
    }
    for (name, scalar) in &result.scalars {
        match scalar {
            crate::result::Scalar::Num(v) if v.is_nan() => {
                return Err(Error::NonFinite(format!(
                    "the solution is not finite: scalar '{name}' is NaN; check materials, boundary conditions and the mesh"
                )));
            }
            crate::result::Scalar::Text(text) => {
                crate::cqed::validate_cqed_scalar(name, text)?;
            }
            crate::result::Scalar::Num(_) => {}
        }
    }
    Ok(())
}

/// Every field and scalar solution metric of the result must be finite, with one physical
/// exception: `SolveResult::scalars` allows `+inf` (for example lossless cavity `Q = inf`), while
/// still rejecting `NaN` in scalars and any non-finite value in fields, cell fields, eigenvalues,
/// or solution scalar values.
pub fn check_result_finite(result: &crate::result::SolveResult) -> Result<(), Error> {
    check_result_finite_impl(result, None)
}

/// Variant of [`check_result_finite`] for native [`femcore::mesh::mixed::MixedDiscretisation`]
/// results whose per-cell `CellField` arrays pad trailing inactive slots `nloc..stride` with
/// `f64::NAN`. Active slots `0..nloc` still require strict finiteness and padding slots reject
/// `+/-inf`.
pub fn check_result_finite_mixed(
    result: &crate::result::SolveResult,
    mixed: &femcore::mesh::mixed::MixedDiscretisation,
) -> Result<(), Error> {
    check_result_finite_impl(result, Some(mixed))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::result::{CellField, Field, Scalar, Solution, SolveResult};

    fn base_result() -> SolveResult {
        SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            order: 1,
            dim: 3,
            dofs: 1,
            seconds: 0.1,
            solutions: vec![Solution {
                label: "mode 1".into(),
                fields: vec![Field::scalar("V", "V", vec![1.0, 2.0])],
                value: Some(1.5e9),
                eigenvalue: Some([2.4, -0.01]),
                cell_fields: vec![CellField {
                    name: "E".into(),
                    unit: "V/m".into(),
                    nloc: 1,
                    re: vec![0.1, 0.2, 0.3],
                    im: vec![0.0, -0.1, 0.0],
                    sample_order: None,
                }],
            }],
            scalars: vec![("f1".into(), Scalar::Num(1.5e9)), ("note".into(), Scalar::Text("ok".into()))],
            log: vec![],
            diagnostics: None,
            error_budget: None,
            mode_scalars: Vec::new(),
            extensions: None,
        }
    }

    #[test]
    fn check_result_finite_allows_lossless_q_infinity() {
        let mut r = base_result();
        r.scalars.push(("Q1".into(), Scalar::Num(f64::INFINITY)));
        check_result_finite(&r).unwrap();
    }

    #[test]
    fn check_result_finite_rejects_every_non_finite_slot() {
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut r = base_result();
            r.solutions[0].fields[0].values[1] = bad;
            assert!(check_result_finite(&r).is_err());

            let mut r = base_result();
            r.solutions[0].cell_fields[0].re[0] = bad;
            assert!(check_result_finite(&r).is_err());

            let mut r = base_result();
            r.solutions[0].cell_fields[0].im[2] = bad;
            assert!(check_result_finite(&r).is_err());

            let mut r = base_result();
            r.solutions[0].eigenvalue = Some([bad, 0.0]);
            assert!(check_result_finite(&r).is_err());

            let mut r = base_result();
            r.solutions[0].eigenvalue = Some([1.0, bad]);
            assert!(check_result_finite(&r).is_err());

            let mut r = base_result();
            r.solutions[0].value = Some(bad);
            assert!(check_result_finite(&r).is_err());
        }

        let mut r = base_result();
        r.scalars.push(("Q1".into(), Scalar::Num(f64::NAN)));
        assert!(check_result_finite(&r).is_err());

        let mut r = base_result();
        let bad_cap = crate::cqed::CapacitanceMatrixData {
            terminals: vec!["a".into()],
            maxwell_matrix_f: vec![vec![f64::NAN]],
            mutual_matrix_f: vec![vec![1.0]],
            ec_matrix_hz: vec![vec![1.0]],
            ..Default::default()
        };
        assert!(bad_cap.try_scalar().is_err());
        r.scalars.push(bad_cap.scalar());
        assert!(check_result_finite(&r).is_err());
    }

    #[test]
    fn check_result_finite_mixed_allows_trailing_nan_padding_and_rejects_active_nan_or_inf() {
        use femcore::mesh::cells::{CellMesh, CellType};
        use femcore::mesh::mixed::MixedDiscretisation;

        let mut cm = CellMesh::<2>::new();
        cm.points = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [2.0, 0.0], [2.0, 1.0]];
        cm.push_cell(CellType::Tri, &[0, 1, 2], 1); // Order2Serendipity: 6 active slots, 2 trailing padding slots
        cm.push_cell(CellType::Quad, &[1, 4, 5, 2], 1); // Order2Serendipity: 8 active slots
        let mixed = MixedDiscretisation::from_cell_mesh(&cm).unwrap();

        let make_res = |re: Vec<f64>, im: Vec<f64>| {
            let mut r = base_result();
            r.order = 2;
            r.dim = 2;
            r.solutions[0].cell_fields =
                vec![CellField { name: "ux".into(), unit: "m".into(), nloc: 8, re, im, sample_order: None }];
            r
        };

        // Valid NaN padding in Tri trailing slots 6..8 passes
        let mut valid_re = vec![1.0; 16];
        valid_re[6] = f64::NAN;
        valid_re[7] = f64::NAN;
        let mut valid_im = vec![0.5; 16];
        valid_im[6] = f64::NAN;
        valid_im[7] = f64::NAN;
        assert!(check_result_finite_mixed(&make_res(valid_re.clone(), valid_im.clone()), &mixed).is_ok());

        // Active slot NaN in Tri (0..6) or Quad (8..16) fails
        let mut bad_active = valid_re.clone();
        bad_active[3] = f64::NAN;
        assert!(check_result_finite_mixed(&make_res(bad_active, valid_im.clone()), &mixed).is_err());

        // Active slot Inf fails
        let mut bad_inf = valid_re.clone();
        bad_inf[10] = f64::INFINITY;
        assert!(check_result_finite_mixed(&make_res(bad_inf, valid_im.clone()), &mixed).is_err());

        // Trailing padding slot Inf in Tri 6..8 still fails
        let mut bad_pad_inf_re = valid_re.clone();
        bad_pad_inf_re[7] = f64::NEG_INFINITY;
        assert!(check_result_finite_mixed(&make_res(bad_pad_inf_re, valid_im.clone()), &mixed).is_err());

        let mut bad_pad_inf_im = valid_im;
        bad_pad_inf_im[6] = f64::INFINITY;
        assert!(check_result_finite_mixed(&make_res(valid_re, bad_pad_inf_im), &mixed).is_err());
    }

    #[test]
    fn o4_2_load_traction_allows_formula_strings_while_other_vectors_stay_strict() {
        use crate::{
            Applies, BcDesc, BcSpec, Ctx, Dims, Error, FieldDesc, FieldLink, Mesh, ParamDesc, Physics, ProblemSpec,
            PropDesc, Sizing, StudyDesc,
        };
        use std::sync::Arc;

        struct TractionMock;
        impl Physics for TractionMock {
            fn id(&self) -> &'static str {
                "tm"
            }
            fn name(&self) -> &'static str {
                "Traction Mock"
            }
            fn studies(&self) -> Vec<StudyDesc> {
                vec![StudyDesc {
                    kind: "static".into(),
                    name: "Static".into(),
                    doc: "".into(),
                    dims: Dims::Two,
                    params: vec![],
                }]
            }
            fn bc_kinds(&self) -> Vec<BcDesc> {
                vec![
                    BcDesc {
                        kind: "load".into(),
                        name: "Load".into(),
                        doc: "".into(),
                        applies: Applies::Boundary,
                        params: vec![ParamDesc::vector("traction", "Traction", "Pa", 3, "")],
                    },
                    BcDesc {
                        kind: "spring".into(),
                        name: "Spring".into(),
                        doc: "".into(),
                        applies: Applies::Boundary,
                        params: vec![ParamDesc::vector("stiffness", "Stiffness", "N/m", 3, "")],
                    },
                ]
            }
            fn properties(&self) -> Vec<PropDesc> {
                vec![]
            }
            fn params(&self) -> Vec<ParamDesc> {
                vec![]
            }
            fn fields(&self, _study: &str) -> Vec<FieldDesc> {
                vec![]
            }
            fn exports(&self) -> Vec<FieldLink> {
                vec![]
            }
            fn imports(&self) -> Vec<FieldLink> {
                vec![]
            }
            fn validate(&self, _spec: &ProblemSpec, _mesh: &Mesh) -> Result<(), Error> {
                Ok(())
            }
            fn sizing(&self, _spec: &ProblemSpec, _lib: Option<&Arc<femcore::material::Library>>) -> Sizing {
                Sizing::default()
            }
            fn solve(&self, _mesh: &Mesh, _spec: &ProblemSpec, _ctx: &mut Ctx) -> Result<SolveResult, Error> {
                unreachable!()
            }
        }

        let mut spec_formula = ProblemSpec::new("tm", 1, "static");
        spec_formula.bcs = vec![BcSpec {
            on: "outer".into(),
            kind: "load".into(),
            params: serde_json::json!({ "traction": ["100.0 * sin(pi * z)", 0.0, "0.0"] }),
        }];
        assert!(validate_spec(&TractionMock, &spec_formula).is_ok());

        // Empty formula string in `load.traction` is rejected.
        spec_formula.bcs[0].params = serde_json::json!({ "traction": ["  ", 0.0, 0.0] });
        assert!(validate_spec(&TractionMock, &spec_formula).is_err());

        // Wrong vector length in `load.traction` is rejected.
        spec_formula.bcs[0].params = serde_json::json!({ "traction": ["1.0", 0.0] });
        assert!(validate_spec(&TractionMock, &spec_formula).is_err());

        // Non-traction `ParamKind::Vector` stays strict: string elements rejected.
        spec_formula.bcs = vec![BcSpec {
            on: "outer".into(),
            kind: "spring".into(),
            params: serde_json::json!({ "stiffness": ["100.0", 0.0, 0.0] }),
        }];
        assert!(validate_spec(&TractionMock, &spec_formula).is_err());
    }
}
