// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Thermo-optic perturbation coefficient (`dn_eff/dT`, $\Gamma_i$, $n_g$, $\Delta\lambda/\Delta T$) analysis (`P4-4`).

use crate::mode_volume::{
    eval_cfield_at, eval_e_norm_sq, find_e_fields, for_each_vol_quad_point, has_e_fields, infer_wavelength_m,
    parse_domain_names, parse_domain_props,
};
use crate::Analysis;
use femcore::fem_mixed::{lagrange_nloc, LagrangeSpace, MixedLagrangeDofMap};
use femcore::optical::{C0, EPS0, MU0};
use nyx_physics::{CellField, Error, FieldFrame, Mesh, Solution, SolveResult};
use serde_json::{json, Value};
use std::collections::BTreeMap;

fn exact_num_scalar(res: &SolveResult, key: &str) -> Option<f64> {
    res.scalars.iter().find(|(k, _)| k == key).and_then(|(_, v)| match v {
        nyx_physics::Scalar::Num(x) => Some(*x),
        nyx_physics::Scalar::Text(_) => None,
    })
}

fn find_h_fields(sol: &Solution) -> Option<[&CellField; 3]> {
    let find = |n: &str| sol.cell_fields.iter().find(|f| f.name == n);
    Some([find("Hx")?, find("Hy")?, find("Hz")?])
}

/// Whether `thermo_optic` applies to `result`.
pub fn thermo_optic_applies(result: &SolveResult) -> bool {
    !result.solutions.is_empty() && result.solutions.first().is_some_and(has_e_fields)
}

/// Computes confinement factors $\Gamma_i$, group index $n_g$, effective thermo-optic slope $\mathrm{d}n_{\text{eff}}/\mathrm{d}T$,
/// and optional ring/cavity thermal shift $\mathrm{d}\lambda/\mathrm{d}T$ (`P4-4`).
pub fn thermo_optic_with_params(mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
    let sol_idx = params.get("solution").and_then(Value::as_u64).unwrap_or(0) as usize;
    let sol = result.solutions.get(sol_idx).ok_or_else(|| {
        Error::invalid(format!("solution {sol_idx} does not exist (result has {})", result.solutions.len()))
    })?;
    let prefix = params.get("field_prefix").and_then(Value::as_str).unwrap_or("");
    let e = find_e_fields(sol, prefix)?;
    let h_opt = find_h_fields(sol);
    let nloc = e[0].nloc;
    let disc = crate::resolve_result_mixed(mesh, result)?;
    let space = crate::infer_cell_field_space(&disc, nloc)?;
    let frame_opt = FieldFrame::of(result);
    let outside = frame_opt.as_ref().map(|f| f.outside.clone()).unwrap_or_default();
    let prop_axis = frame_opt.as_ref().map_or(1, |f| f.propagation).min(2);
    let (a1, a2) = match prop_axis {
        0 => (1, 2),
        1 => (2, 0),
        _ => (0, 1),
    };
    let domain_names = parse_domain_names(params);
    let props = parse_domain_props(params, &domain_names, &outside);
    let is_axisym =
        params.get("axisymmetric").and_then(Value::as_bool).unwrap_or_else(|| result.study == "axisymmetric_modes");
    let prop_of =
        |dom: i32| props.get(&dom).map_or((1.0, 0.0, outside.contains(&dom)), |p| (p.eps_r, p.dn_dt, p.is_pml));

    let dt_field: Option<Vec<f64>> = params
        .get("delta_t_field")
        .and_then(Value::as_array)
        .map(|a| a.iter().map(|v| v.as_f64().unwrap_or(0.0)).collect())
        .or_else(|| {
            let t_ref = params.get("t_ref_k").and_then(Value::as_f64).unwrap_or(293.15);
            params
                .get("temperature_field")
                .and_then(Value::as_array)
                .map(|a| a.iter().map(|v| v.as_f64().unwrap_or(t_ref) - t_ref).collect())
        });
    let uniform_dt = params.get("delta_t_k").and_then(Value::as_f64).filter(|x| x.is_finite());
    let dt_dofs = dt_field.as_ref().map(|_| MixedLagrangeDofMap::new(&disc, space));

    let mut u_total = 0.0_f64;
    let mut i_total = 0.0_f64;
    let mut h_total = 0.0_f64;
    let mut p_prop = 0.0_f64;
    let mut u_by_dom: BTreeMap<i32, f64> = BTreeMap::new();
    let mut i_by_dom: BTreeMap<i32, f64> = BTreeMap::new();
    let mut weighted_dt_num = 0.0_f64;
    let mut has_dt_contrib = false;

    for_each_vol_quad_point(&disc, space, is_axisym, |ci, sh, wt, _pt| {
        let dom = disc.cell_labels[ci];
        let (er, dn_dt, skipped) = prop_of(dom);
        if skipped {
            return;
        }
        let e2 = eval_e_norm_sq(e, ci * nloc, sh);
        u_total += wt * er * e2;
        i_total += wt * e2;
        *u_by_dom.entry(dom).or_insert(0.0) += wt * er * e2;
        *i_by_dom.entry(dom).or_insert(0.0) += wt * e2;
        if let Some(h) = h_opt {
            let h2 = eval_e_norm_sq(h, ci * nloc, sh);
            h_total += wt * h2;
            let (e1r, e1i) = eval_cfield_at(e[a1], ci * nloc, sh);
            let (h2r, h2i) = eval_cfield_at(h[a2], ci * nloc, sh);
            let (e2r, e2i) = eval_cfield_at(e[a2], ci * nloc, sh);
            let (h1r, h1i) = eval_cfield_at(h[a1], ci * nloc, sh);
            let s_prop = (e1r * h2r + e1i * h2i) - (e2r * h1r + e2i * h1i);
            p_prop += 0.5 * wt * s_prop;
        }
        let dt_q = if let (Some(tf), Some(dm)) = (&dt_field, &dt_dofs) {
            if tf.len() == dm.n_dofs {
                let cd = dm.cell_dofs(ci);
                Some(cd.iter().zip(sh).map(|(&d, &s)| s * tf[d]).sum::<f64>())
            } else if tf.len() == disc.n_points() {
                let cv = disc.cell(ci);
                let nv = lagrange_nloc(disc.cell_type(ci), LagrangeSpace::Order1).min(sh.len());
                Some((0..nv).map(|a| sh[a] * tf[cv[a] as usize]).sum::<f64>())
            } else if tf.len() == disc.n_cells() {
                Some(tf[ci])
            } else {
                None
            }
        } else {
            uniform_dt
        };
        if let Some(dt) = dt_q {
            has_dt_contrib = true;
            weighted_dt_num += wt * er.sqrt() * dn_dt * dt * e2;
        }
    })?;

    if !(u_total > 0.0 && i_total > 0.0) {
        return Err(Error::invalid("electric field energy is zero on non-PML domains"));
    }

    let n_eff = if result.study == "modes" { sol.eigenvalue.map(|ev| ev[0]).or(sol.value) } else { None };
    let n_g_wg = (result.study == "modes" && h_opt.is_some() && p_prop.abs() > 1e-30)
        .then(|| (0.5 * EPS0 * u_total * C0 / p_prop.abs()).max(1e-30));
    let (n_g, n_g_source) = if let Some(ng) = params.get("n_g").and_then(Value::as_f64).filter(|&x| x > 0.0) {
        (ng, "params")
    } else if let Some(ng) = exact_num_scalar(result, &format!("n_g {}", sol_idx + 1))
        .or_else(|| exact_num_scalar(result, "n_g"))
        .filter(|&x| x > 0.0)
    {
        (ng, "result_scalar")
    } else if p_prop.abs() > 1e-30 && h_opt.is_some() {
        let w_tot = 0.25 * (EPS0 * u_total + MU0 * h_total);
        (w_tot * C0 / p_prop.abs(), "poynting_energy_ratio")
    } else if let Some(neff) = n_eff.filter(|&x| x > 0.0) {
        (neff, "n_eff_fallback")
    } else {
        ((u_total / i_total).sqrt(), "rms_index_fallback")
    };
    // Fixed-omega variational perturbation dn_eff/dT uses the non-dispersive waveguide group index
    // n_g_wg = (c0 * eps0 / (2 * P_prop)) * int eps_r |E|^2 dA when H fields are present, whereas
    // resonance tracking d_lambda/dT = (lambda / n_g) * dn_eff/dT divides by the full dispersive n_g.
    let n_g_pert = n_g_wg.unwrap_or(n_g);

    let mut gamma_energy = BTreeMap::new();
    let mut gamma_intensity = BTreeMap::new();
    let mut weighted_frac_dn_dt = 0.0_f64;
    let mut per_domain = BTreeMap::new();
    for (&dom, &ud) in &u_by_dom {
        let (er, dn_dt, _) = prop_of(dom);
        let n_dom = er.sqrt();
        let ge = ud / u_total;
        let gi = i_by_dom.get(&dom).copied().unwrap_or(0.0) / i_total;
        let label = domain_names.get(&dom).cloned().unwrap_or_else(|| dom.to_string());
        weighted_frac_dn_dt += ge * (dn_dt / n_dom);
        gamma_energy.insert(label.clone(), ge);
        gamma_intensity.insert(label.clone(), gi);
        per_domain.insert(
            label,
            json!({
                "domain_id": dom,
                "eps_r": er,
                "n": n_dom,
                "dn_dT_per_k": dn_dt,
                "gamma_energy": ge,
                "gamma_intensity": gi,
                "dn_eff_dT_contribution_per_k": n_g_pert * ge * (dn_dt / n_dom),
            }),
        );
    }

    let dn_eff_dt = n_g_pert * weighted_frac_dn_dt;
    let delta_n_eff = has_dt_contrib.then(|| n_g_pert * weighted_dt_num / u_total);
    let lambda_m = infer_wavelength_m(result, sol, params);
    let d_lambda_dt = lambda_m.map(|lam| lam * dn_eff_dt / n_g);
    let f_hz = if matches!(result.study.as_str(), "cavity" | "axisymmetric_modes" | "eigenfrequency") {
        sol.eigenvalue.map(|e| e[0]).or(sol.value).filter(|&f| f > 0.0)
    } else {
        lambda_m.map(|l| C0 / l)
    };
    let df_dt = f_hz.map(|f| -f * dn_eff_dt / n_g);

    Ok(json!({
        "analysis": "thermo_optic",
        "solution": sol_idx,
        "n_eff": n_eff,
        "n_g": n_g,
        "n_g_source": n_g_source,
        "n_g_waveguide": n_g_wg,
        "dn_eff_dT_per_k": dn_eff_dt,
        "delta_n_eff": delta_n_eff,
        "wavelength_m": lambda_m,
        "d_lambda_dT_m_per_k": d_lambda_dt,
        "d_lambda_dT_pm_per_k": d_lambda_dt.map(|d| d * 1.0e12),
        "df_dT_hz_per_k": df_dt,
        "gamma": gamma_energy,
        "gamma_intensity": gamma_intensity,
        "domains": per_domain,
    }))
}

/// Effective thermo-optic sensitivity (`dn_eff/dT`, confinement factors `gamma`, `n_g`, `d_lambda/dT`) (`P4-4`).
pub struct ThermoOpticAnalysis;

impl Analysis for ThermoOpticAnalysis {
    fn id(&self) -> &'static str {
        "thermo_optic"
    }
    fn name(&self) -> &'static str {
        "Thermo-optic coefficient (dn_eff/dT, Gamma_i, n_g, dlambda/dT)"
    }
    fn applies_to(&self, result: &SolveResult) -> bool {
        thermo_optic_applies(result)
    }
    fn run(&self, mesh: &Mesh, result: &SolveResult) -> Result<Value, Error> {
        thermo_optic_with_params(mesh, result, &Value::Null)
    }
    fn run_with_params(&self, mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        thermo_optic_with_params(mesh, result, params)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::fem_mixed::LagrangeSpace;
    use femcore::mesh::cells::{CellMesh, CellType};
    use femcore::mesh::mixed::MixedDiscretisation;

    #[test]
    fn homogeneous_and_two_domain_confinement_recover_exact_thermo_optic_slope() {
        let mut cm = CellMesh::<2>::new();
        cm.points = vec![[0.0, 0.0], [1.0e-6, 0.0], [2.0e-6, 0.0], [0.0, 1.0e-6], [1.0e-6, 1.0e-6], [2.0e-6, 1.0e-6]];
        cm.push_cell(CellType::Quad, &[0, 1, 4, 3], 1);
        cm.push_cell(CellType::Quad, &[1, 2, 5, 4], 2);
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let stride = md.max_lagrange_nloc(LagrangeSpace::Order1);
        let nc = md.n_cells();
        let mut ex = vec![0.0; nc * stride];
        for ci in 0..nc {
            let amp = if ci == 0 { 2.0 } else { 1.0 };
            for a in 0..stride {
                ex[ci * stride + a] = amp;
            }
        }
        let z = vec![0.0; nc * stride];
        let eps1 = 12.0_f64;
        let eps2 = 2.0_f64;
        let dn1 = 1.87e-4_f64;
        let dn2 = 9.7e-6_f64;
        let n_eff = 2.5_f64;
        let n_g = 4.1_f64;
        let res = SolveResult {
            physics: "ems".into(),
            study: "modes".into(),
            dim: 2,
            order: 1,
            solutions: vec![Solution {
                label: "TE0".into(),
                value: Some(n_eff),
                eigenvalue: Some([n_eff, 0.0]),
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
                        re: z,
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            scalars: vec![
                (
                    "field frame".into(),
                    nyx_physics::Scalar::Text(
                        FieldFrame { lateral: 0, normal: 2, propagation: 1, left_handed: false, outside: vec![] }
                            .to_text(),
                    ),
                ),
                ("n_g 1".into(), nyx_physics::Scalar::Num(n_g)),
                ("wavelength".into(), nyx_physics::Scalar::Num(1.55e-6)),
            ],
            ..Default::default()
        };
        let params = json!({
            "domain_names": { "1": "Core", "2": "Clad" },
            "domain_materials": {
                "Core": { "eps_r": eps1, "dn_dT": dn1 },
                "Clad": { "eps_r": eps2, "dn_dT": dn2 }
            },
            "delta_t_k": 10.0
        });
        let out = thermo_optic_with_params(&Mesh::D2(cm), &res, &params).unwrap();
        let u1 = eps1 * 4.0;
        let u2 = eps2 * 1.0;
        let g1 = u1 / (u1 + u2);
        let g2 = u2 / (u1 + u2);
        let want_dn_dt = n_g * (g1 * dn1 / eps1.sqrt() + g2 * dn2 / eps2.sqrt());
        assert!((out["gamma"]["Core"].as_f64().unwrap() - g1).abs() < 1e-12);
        assert!((out["gamma"]["Clad"].as_f64().unwrap() - g2).abs() < 1e-12);
        assert!((out["dn_eff_dT_per_k"].as_f64().unwrap() - want_dn_dt).abs() < 1e-14);
        assert!((out["delta_n_eff"].as_f64().unwrap() - 10.0 * want_dn_dt).abs() < 1e-13);
        assert!((out["d_lambda_dT_m_per_k"].as_f64().unwrap() - 1.55e-6 / n_g * want_dn_dt).abs() < 1e-18);
    }

    #[test]
    fn waveguide_mode_separates_waveguide_group_index_from_dispersive_n_g() {
        let mut cm = CellMesh::<2>::new();
        cm.points = vec![[0.0, 0.0], [1.0e-6, 0.0], [0.0, 1.0e-6], [1.0e-6, 1.0e-6]];
        cm.push_cell(CellType::Quad, &[0, 1, 3, 2], 1);
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let stride = md.max_lagrange_nloc(LagrangeSpace::Order1);
        let ex_val = 2.0_f64;
        let hz_val = 1.5e-2_f64;
        let z = vec![0.0; stride];
        let eps1 = 12.0_f64;
        let dn1 = 1.87e-4_f64;
        let n_eff = 2.4_f64;
        let n_g_disp = 4.191_f64;
        let res = SolveResult {
            physics: "ems".into(),
            study: "modes".into(),
            dim: 2,
            order: 1,
            solutions: vec![Solution {
                label: "TE0".into(),
                value: Some(n_eff),
                eigenvalue: Some([n_eff, 0.0]),
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: vec![ex_val; stride],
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
                    CellField {
                        name: "Hx".into(),
                        unit: "A/m".into(),
                        nloc: stride,
                        re: z.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Hy".into(),
                        unit: "A/m".into(),
                        nloc: stride,
                        re: z.clone(),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Hz".into(),
                        unit: "A/m".into(),
                        nloc: stride,
                        re: vec![hz_val; stride],
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            scalars: vec![
                (
                    "field frame".into(),
                    nyx_physics::Scalar::Text(
                        FieldFrame { lateral: 0, normal: 2, propagation: 1, left_handed: false, outside: vec![] }
                            .to_text(),
                    ),
                ),
                ("n_g 1".into(), nyx_physics::Scalar::Num(n_g_disp)),
                ("wavelength".into(), nyx_physics::Scalar::Num(1.55e-6)),
            ],
            ..Default::default()
        };
        let params = json!({
            "domain_names": { "1": "Core" },
            "domain_materials": { "Core": { "eps_r": eps1, "dn_dT": dn1 } }
        });
        let out = thermo_optic_with_params(&Mesh::D2(cm), &res, &params).unwrap();
        let u_tot = eps1 * ex_val * ex_val * 1e-12;
        let p_prop = (0.5 * (-ex_val * hz_val) * 1e-12).abs();
        let n_g_wg = 0.5 * EPS0 * u_tot * C0 / p_prop;
        let want_dn_dt = n_g_wg * (dn1 / eps1.sqrt());
        let want_dlam_dt = 1.55e-6 * want_dn_dt / n_g_disp;
        assert!((out["n_g"].as_f64().unwrap() - n_g_disp).abs() < 1e-12);
        assert!((out["n_g_waveguide"].as_f64().unwrap() - n_g_wg).abs() < 1e-12);
        assert!((out["dn_eff_dT_per_k"].as_f64().unwrap() - want_dn_dt).abs() < 1e-14);
        assert!((out["d_lambda_dT_m_per_k"].as_f64().unwrap() - want_dlam_dt).abs() < 1e-18);
    }
}
