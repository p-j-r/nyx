// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Effective mode volume ($V_{\text{eff}}$), localisation fraction, and field energy peak analysis (`P7-4`).

use crate::Analysis;
use femcore::fem_mixed::{
    lagrange_nloc, lagrange_ref_nodes, lagrange_shape_into, quad_rule_mixed, quad_rules_mixed_table, IsoparametricCell,
    LagrangeSpace,
};
use femcore::mesh::cells::CellType;
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::optical::{fine_rule, C0};
use nyx_physics::{CellField, Error, FieldFrame, Mesh, Solution, SolveResult};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

pub(crate) fn find_e_fields<'a>(sol: &'a Solution, prefix: &str) -> Result<[&'a CellField; 3], Error> {
    let find = |n: &str| sol.cell_fields.iter().find(|f| f.name == n);
    let names = [format!("E{prefix}x"), format!("E{prefix}y"), format!("E{prefix}z")];
    let have: Vec<&str> = sol.cell_fields.iter().map(|f| f.name.as_str()).collect();
    let get = |name: &str| {
        find(name).ok_or_else(|| {
            Error::invalid(format!(
                "solution '{}' has no per-cell electric field '{name}' (available: {})",
                sol.label,
                have.join(", ")
            ))
        })
    };
    Ok([get(&names[0])?, get(&names[1])?, get(&names[2])?])
}

pub(crate) fn has_e_fields(sol: &Solution) -> bool {
    ["Ex", "Ey", "Ez"].iter().all(|n| sol.cell_fields.iter().any(|f| f.name == *n))
}

pub(crate) fn parse_domain_names(params: &Value) -> BTreeMap<i32, String> {
    let mut map = BTreeMap::new();
    if let Some(obj) = params.get("domain_names").and_then(Value::as_object) {
        for (k, v) in obj {
            if let (Ok(id), Some(name)) = (k.parse::<i32>(), v.as_str()) {
                map.insert(id, name.to_string());
            }
        }
    }
    map
}

pub(crate) struct DomainOptProp {
    pub eps_r: f64,
    pub dn_dt: f64,
    pub is_pml: bool,
}

pub(crate) fn parse_domain_props(
    params: &Value,
    domain_names: &BTreeMap<i32, String>,
    outside: &[i32],
) -> BTreeMap<i32, DomainOptProp> {
    let mut by_name: BTreeMap<String, &Value> = BTreeMap::new();
    if let Some(obj) = params.get("domain_materials").and_then(Value::as_object) {
        for (k, v) in obj {
            by_name.insert(k.clone(), v);
        }
    }
    let mut out = BTreeMap::new();
    let parse_entry = |v: &Value, dom: i32| -> DomainOptProp {
        let eps_r = v
            .get("eps_r")
            .and_then(|e| e.as_f64().or_else(|| e.as_array().and_then(|a| a.first().and_then(Value::as_f64))))
            .or_else(|| v.get("n").and_then(Value::as_f64).map(|n| n * n))
            .filter(|&e| e.is_finite() && e > 0.0)
            .unwrap_or(1.0);
        let dn_dt = v.get("dn_dT").or_else(|| v.get("dn_dt")).and_then(Value::as_f64).unwrap_or(0.0);
        let is_pml = v.get("is_pml").and_then(Value::as_bool).unwrap_or(false) || outside.contains(&dom);
        DomainOptProp { eps_r, dn_dt, is_pml }
    };
    for (&dom, name) in domain_names {
        if let Some(v) = by_name.get(name).or_else(|| by_name.get(&dom.to_string())) {
            out.insert(dom, parse_entry(v, dom));
        }
    }
    for (k, v) in &by_name {
        if let Ok(dom) = k.parse::<i32>() {
            out.entry(dom).or_insert_with(|| parse_entry(v, dom));
        }
    }
    if let Some(obj) = params.get("domain_eps_r").and_then(Value::as_object) {
        for (k, v) in obj {
            if let (Ok(dom), Some(er)) = (k.parse::<i32>(), v.as_f64().filter(|&x| x.is_finite() && x > 0.0)) {
                out.entry(dom).and_modify(|p| p.eps_r = er).or_insert_with(|| DomainOptProp {
                    eps_r: er,
                    dn_dt: 0.0,
                    is_pml: outside.contains(&dom),
                });
            }
        }
    }
    out
}

pub(crate) fn infer_wavelength_m(result: &SolveResult, sol: &Solution, params: &Value) -> Option<f64> {
    if let Some(w) = params.get("wavelength_m").and_then(Value::as_f64).filter(|&w| w > 0.0 && w.is_finite()) {
        return Some(w);
    }
    if let Some(w_um) = params.get("wavelength_um").and_then(Value::as_f64).filter(|&w| w > 0.0 && w.is_finite()) {
        return Some(w_um * 1.0e-6);
    }
    if let Some(w) = result.scalar("wavelength").filter(|&w| w > 0.0 && w.is_finite()) {
        return Some(w);
    }
    if matches!(result.study.as_str(), "cavity" | "axisymmetric_modes" | "driven" | "bloch_bands" | "eigenfrequency") {
        let f = sol.eigenvalue.map(|e| e[0]).or(sol.value).filter(|&f| f > 0.0 && f.is_finite());
        if let Some(freq_hz) = f {
            return Some(C0 / freq_hz);
        }
    }
    if let Some(freq_hz) = result.scalar("freq").filter(|&f| f > 0.0 && f.is_finite()) {
        return Some(C0 / freq_hz);
    }
    None
}

#[inline]
pub(crate) fn eval_cfield_at(f: &CellField, base: usize, n: &[f64]) -> (f64, f64) {
    let mut re = 0.0;
    let mut im = 0.0;
    for (a, &na) in n.iter().enumerate() {
        let idx = base + a;
        re += na * f.re.get(idx).copied().unwrap_or(0.0);
        if !f.im.is_empty() {
            im += na * f.im.get(idx).copied().unwrap_or(0.0);
        }
    }
    (re, im)
}

pub(crate) fn eval_e_norm_sq(e: [&CellField; 3], base: usize, n: &[f64]) -> f64 {
    let mut s = 0.0;
    for comp in e {
        let (re, im) = eval_cfield_at(comp, base, n);
        s += re * re + im * im;
    }
    s
}

/// Evaluates integrated `int eps_r |E|^2 dV` (or 2*pi*r weighted in axisym), quadrature rules matching `disc`.
pub(crate) fn for_each_vol_quad_point(
    disc: &MixedDiscretisation,
    space: LagrangeSpace,
    is_axisym: bool,
    mut f_cell: impl FnMut(usize, &[f64], f64, [f64; 3]),
) -> Result<(), Error> {
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    if disc.dim == 3 {
        let rules = quad_rules_mixed_table(4);
        let shapes: [Vec<Vec<f64>>; 5] = [
            Vec::new(),
            Vec::new(),
            rules[2].pts.iter().map(|p| femcore::fem_mixed::lagrange_shape(CellType::Tet, space, p).0).collect(),
            rules[3].pts.iter().map(|p| femcore::fem_mixed::lagrange_shape(CellType::Prism, space, p).0).collect(),
            rules[4].pts.iter().map(|p| femcore::fem_mixed::lagrange_shape(CellType::Hex, space, p).0).collect(),
        ];
        for ci in 0..disc.n_cells() {
            let ct = disc.cell_type(ci);
            let cloc = lagrange_nloc(ct, space);
            let iso = IsoparametricCell::from_mesh(disc, ci);
            let rule = &rules[ct.code() as usize];
            for ((p, &w), sh) in rule.pts.iter().zip(&rule.w).zip(&shapes[ct.code() as usize]) {
                let jac = iso.eval_into(p, &mut sn, &mut sdn);
                f_cell(ci, &sh[..cloc], w * jac.det.abs(), jac.x);
            }
        }
    } else if disc.dim == 2 {
        let (tri_pts, tri_wts) = fine_rule();
        let tri_ref: Vec<[f64; 3]> = tri_pts.iter().map(|p| [p[1], p[2], 0.0]).collect();
        let tri_shapes: Vec<Vec<f64>> =
            tri_ref.iter().map(|p| femcore::fem_mixed::lagrange_shape(CellType::Tri, space, p).0).collect();
        let quad_rule = quad_rule_mixed(CellType::Quad, 6);
        let quad_shapes: Vec<Vec<f64>> =
            quad_rule.pts.iter().map(|p| femcore::fem_mixed::lagrange_shape(CellType::Quad, space, p).0).collect();
        for ci in 0..disc.n_cells() {
            let ct = disc.cell_type(ci);
            let cloc = lagrange_nloc(ct, space);
            let iso = IsoparametricCell::from_mesh(disc, ci);
            match ct {
                CellType::Tri => {
                    for ((p, &w), sh) in tri_ref.iter().zip(&tri_wts).zip(&tri_shapes) {
                        let jac = iso.eval_into(p, &mut sn, &mut sdn);
                        let r_wt = if is_axisym { 2.0 * PI * jac.x[0].max(0.0) } else { 1.0 };
                        f_cell(ci, &sh[..cloc], w * 0.5 * jac.det.abs() * r_wt, jac.x);
                    }
                }
                CellType::Quad => {
                    for ((p, &w), sh) in quad_rule.pts.iter().zip(&quad_rule.w).zip(&quad_shapes) {
                        let jac = iso.eval_into(p, &mut sn, &mut sdn);
                        let r_wt = if is_axisym { 2.0 * PI * jac.x[0].max(0.0) } else { 1.0 };
                        f_cell(ci, &sh[..cloc], w * jac.det.abs() * r_wt, jac.x);
                    }
                }
                _ => return Err(Error::invalid(format!("unexpected 3D cell type {ct:?} in 2D mesh"))),
            }
        }
    } else {
        return Err(Error::invalid(format!("unsupported mesh dimension {}", disc.dim)));
    }
    Ok(())
}

/// Whether `mode_volume` applies to `result`.
pub fn mode_volume_applies(result: &SolveResult) -> bool {
    !result.solutions.is_empty() && result.solutions.first().is_some_and(has_e_fields)
}

/// Computes effective mode volume $V_{\text{eff}} = \int \varepsilon_r |\mathbf{E}|^2 dV / \max(\varepsilon_r |\mathbf{E}|^2)$
/// (or $A_{\text{eff}}$ in planar 2D) and localisation fractions per region (`P7-4`).
pub fn mode_volume_with_params(mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
    let sol_idx = params.get("solution").and_then(Value::as_u64).unwrap_or(0) as usize;
    let sol = result.solutions.get(sol_idx).ok_or_else(|| {
        Error::invalid(format!("solution {sol_idx} does not exist (result has {})", result.solutions.len()))
    })?;
    let prefix = params.get("field_prefix").and_then(Value::as_str).unwrap_or("");
    let e = find_e_fields(sol, prefix)?;
    let nloc = e[0].nloc;
    let disc = crate::resolve_result_mixed(mesh, result)?;
    let space = crate::infer_cell_field_space(&disc, nloc)?;
    let outside = FieldFrame::of(result).map(|f| f.outside).unwrap_or_default();
    let domain_names = parse_domain_names(params);
    let props = parse_domain_props(params, &domain_names, &outside);
    let is_axisym =
        params.get("axisymmetric").and_then(Value::as_bool).unwrap_or_else(|| result.study == "axisymmetric_modes");
    let eps_of = |dom: i32| props.get(&dom).map_or(1.0, |p| p.eps_r);
    let is_skipped = |dom: i32| props.get(&dom).map_or_else(|| outside.contains(&dom), |p| p.is_pml);

    let mut u_total = 0.0_f64;
    let mut u_by_dom: BTreeMap<i32, f64> = BTreeMap::new();
    let mut u_max = 0.0_f64;
    let mut peak_eps_r = 1.0_f64;
    let mut peak_point = [0.0_f64; 3];
    let mut peak_dom = 0_i32;

    for_each_vol_quad_point(&disc, space, is_axisym, |ci, sh, wt, pt| {
        let dom = disc.cell_labels[ci];
        if is_skipped(dom) {
            return;
        }
        let er = eps_of(dom);
        let e2 = eval_e_norm_sq(e, ci * nloc, sh);
        let u_dens = er * e2;
        u_total += wt * u_dens;
        *u_by_dom.entry(dom).or_insert(0.0) += wt * u_dens;
        if u_dens > u_max {
            u_max = u_dens;
            peak_eps_r = er;
            peak_point = pt;
            peak_dom = dom;
        }
    })?;

    // Also inspect all Lagrange nodes of every cell so peaks at vertices/mid-edges/corners are captured sharply.
    let mut shape_buf = Vec::new();
    let mut dxi_buf = Vec::new();
    for ci in 0..disc.n_cells() {
        let dom = disc.cell_labels[ci];
        if is_skipped(dom) {
            continue;
        }
        let er = eps_of(dom);
        let ct = disc.cell_type(ci);
        let cloc = lagrange_nloc(ct, space);
        let iso = IsoparametricCell::from_mesh(&disc, ci);
        for xi in lagrange_ref_nodes(ct, space) {
            let jac = iso.eval_into(&xi, &mut shape_buf, &mut dxi_buf);
            lagrange_shape_into(ct, space, &xi, &mut shape_buf, &mut dxi_buf);
            let u_dens = er * eval_e_norm_sq(e, ci * nloc, &shape_buf[..cloc]);
            if u_dens > u_max {
                u_max = u_dens;
                peak_eps_r = er;
                peak_point = jac.x;
                peak_dom = dom;
            }
        }
    }

    if !(u_total > 0.0 && u_max > 0.0) {
        return Err(Error::invalid("electric field energy is zero or non-finite on physical domains"));
    }

    let measure = u_total / u_max;
    let is_3d_vol = disc.dim == 3 || is_axisym;
    let confinement: BTreeMap<String, f64> = u_by_dom
        .iter()
        .map(|(&dom, &ud)| {
            let label = domain_names.get(&dom).cloned().unwrap_or_else(|| dom.to_string());
            (label, ud / u_total)
        })
        .collect();

    let requested_doms: BTreeSet<i32> = if let Some(arr) = params.get("regions").and_then(Value::as_array) {
        let wanted: Vec<String> = arr.iter().filter_map(|v| v.as_str().map(str::to_string)).collect();
        u_by_dom
            .keys()
            .copied()
            .filter(|dom| {
                domain_names.get(dom).is_some_and(|n| wanted.contains(n)) || wanted.contains(&dom.to_string())
            })
            .collect()
    } else if let Some(max_eps) = u_by_dom.keys().map(|&d| eps_of(d)).reduce(f64::max) {
        u_by_dom.keys().copied().filter(|&d| (eps_of(d) - max_eps).abs() <= 1e-6 * max_eps.max(1.0)).collect()
    } else {
        BTreeSet::new()
    };
    let loc_frac: f64 = requested_doms.iter().filter_map(|d| u_by_dom.get(d)).sum::<f64>() / u_total;

    let lambda_m = infer_wavelength_m(result, sol, params);
    let n_peak = peak_eps_r.sqrt();
    let mut out = json!({
        "analysis": "mode_volume",
        "solution": sol_idx,
        "axisymmetric": is_axisym,
        "u_total": u_total,
        "peak_energy_density": u_max,
        "peak_eps_r": peak_eps_r,
        "peak_domain": domain_names.get(&peak_dom).cloned().unwrap_or_else(|| peak_dom.to_string()),
        "peak_point": peak_point,
        "localisation_fraction": loc_frac,
        "confinement_by_domain": confinement,
    });
    if let Some(o) = out.as_object_mut() {
        if is_3d_vol {
            o.insert("v_eff_m3".into(), json!(measure));
            o.insert("v_eff_um3".into(), json!(measure * 1.0e18));
            if let Some(lam) = lambda_m {
                let lam_n = lam / n_peak;
                o.insert("wavelength_m".into(), json!(lam));
                o.insert("v_eff_lambda3".into(), json!(measure / lam.powi(3)));
                o.insert("v_eff_lambda_n3".into(), json!(measure / lam_n.powi(3)));
            }
        } else {
            o.insert("a_eff_m2".into(), json!(measure));
            o.insert("a_eff_um2".into(), json!(measure * 1.0e12));
            if let Some(lam) = lambda_m {
                o.insert("wavelength_m".into(), json!(lam));
                o.insert("a_eff_lambda2".into(), json!(measure / lam.powi(2)));
            }
        }
    }
    Ok(out)
}

/// Effective mode volume (`V_eff`) and field localisation analysis (`P7-4`).
pub struct ModeVolumeAnalysis;

impl Analysis for ModeVolumeAnalysis {
    fn id(&self) -> &'static str {
        "mode_volume"
    }
    fn name(&self) -> &'static str {
        "Effective mode volume (V_eff / (lambda/n)^3) and localisation fraction"
    }
    fn applies_to(&self, result: &SolveResult) -> bool {
        mode_volume_applies(result)
    }
    fn run(&self, mesh: &Mesh, result: &SolveResult) -> Result<Value, Error> {
        mode_volume_with_params(mesh, result, &Value::Null)
    }
    fn run_with_params(&self, mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        mode_volume_with_params(mesh, result, params)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::mesh::cells::CellMesh;
    use femcore::mesh::mixed::MixedDiscretisation;
    use nyx_physics::CellField;

    #[test]
    fn uniform_box_cavity_recovers_exact_mode_volume_and_localisation() {
        let (lx, ly, lz) = (1.0e-6, 0.5e-6, 0.25e-6);
        let mut cm = CellMesh::<3>::new();
        cm.points = vec![
            [0.0, 0.0, 0.0],
            [lx, 0.0, 0.0],
            [lx, ly, 0.0],
            [0.0, ly, 0.0],
            [0.0, 0.0, lz],
            [lx, 0.0, lz],
            [lx, ly, lz],
            [0.0, ly, lz],
        ];
        cm.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let stride = md.max_lagrange_nloc(LagrangeSpace::Order1);
        let res = SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            dim: 3,
            order: 1,
            solutions: vec![Solution {
                label: "m1".into(),
                value: Some(200.0e12),
                eigenvalue: Some([200.0e12, 0.0]),
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: vec![1.0; stride],
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ey".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: vec![0.0; stride],
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc: stride,
                        re: vec![0.0; stride],
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            scalars: vec![(
                "field frame".into(),
                nyx_physics::Scalar::Text(
                    FieldFrame { lateral: 0, normal: 2, propagation: 1, left_handed: false, outside: vec![] }.to_text(),
                ),
            )],
            ..Default::default()
        };
        let params = json!({
            "domain_names": { "1": "Core" },
            "domain_materials": { "Core": { "eps_r": 12.0 } }
        });
        let out = mode_volume_with_params(&Mesh::D3(cm), &res, &params).unwrap();
        let v_exact = lx * ly * lz;
        let lam = C0 / 200.0e12;
        let lam_n = lam / 12.0_f64.sqrt();
        assert!((out["v_eff_m3"].as_f64().unwrap() - v_exact).abs() < 1e-12 * v_exact);
        assert!((out["v_eff_lambda_n3"].as_f64().unwrap() - v_exact / lam_n.powi(3)).abs() < 1e-10);
        assert!((out["localisation_fraction"].as_f64().unwrap() - 1.0).abs() < 1e-12);
    }
}
