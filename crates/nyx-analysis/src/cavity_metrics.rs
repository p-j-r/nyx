// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Cavity wall-loss accounting (`"wall_loss"`) and accelerator / haloscope RF cavity metrics
//! (`"cavity_metrics"`) for 3D `ems` `cavity` and 2D `ems` `axisymmetric_modes` solutions.
//!
//! Computes:
//! - Surface conductor losses $P_i = \frac{1}{2} R_{s,i} \oint_{\Gamma_i} |\mathbf{H}_t|^2 \, dS$,
//!   boundary participation $P_i / P_{\text{tot}}$, partial $Q_i$, and total $Q_c = \omega U / P_{\text{tot}}$.
//! - Geometry factor $G = \omega \mu_0 \int_V |\mathbf{H}|^2 dV / \oint_{\partial\Omega} |\mathbf{H}_t|^2 dS$
//!   (independent of surface resistance $R_s$, so $Q_c = G / R_s$).
//! - Wall-restricted peak fields $E_{\text{pk}}$ and $B_{\text{pk}}$ (evaluated on cavity wall facets).
//! - On-axis complex accelerating voltage $V_{\text{acc}}(\beta)$, transit-time factor $T$,
//!   $(R/Q)_{\text{linac}} = |V_{\text{acc}}|^2 / (\omega U)$, and $(R/Q)_{\text{circuit}} = |V_{\text{acc}}|^2 / (2\omega U)$.
//! - Haloscope axion form factor $C = |\int_V \mathbf{E}\cdot\hat{B}_0\,dV|^2 / (V_{\text{cav}} \int_V \varepsilon_r |\mathbf{E}|^2 dV)$.

use crate::epr::{C0, EPS0, MU0};
use crate::farfield::{gauss_legendre, Locator, C64};
use crate::mode_volume::{eval_cfield_at, find_e_fields, infer_wavelength_m, parse_domain_names, parse_domain_props};
use crate::Analysis;
use femcore::fem_mixed::{
    eval_facet_jacobian_verts, facet_rule_mixed, facet_vertices_to_cell_ref, lagrange_nloc, lagrange_shape_into,
    quad_rule_mixed, quad_rules_mixed_table, IsoparametricCell, LagrangeSpace,
};
use femcore::mesh::cells::CellType;
use femcore::mesh::mixed::{
    cell_local_edges, cell_local_quad_faces, cell_local_tri_faces, FacetType, MixedDiscretisation,
};
use femcore::optical::fine_rule;
use nyx_physics::{CellField, Error, FieldFrame, Mesh, Solution, SolveResult};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::f64::consts::PI;

const DEFAULT_R_S_OHM: f64 = 1.0;

/// Per-boundary conductor wall loss breakdown.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BoundaryWallLoss {
    pub label: i32,
    pub name: String,
    pub r_s_ohm: f64,
    pub area_m2: f64,
    pub ht2_integral_a2: f64,
    pub p_loss_w: f64,
    pub participation: f64,
    pub q_i: f64,
}

/// Per-seam resistive/conductance loss breakdown (`FR-S8-1`, Reagor 2013/2016 seam admittance).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SeamLossReport {
    pub name: String,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub labels: Vec<i32>,
    pub g_seam_s_per_m: f64,
    pub length_m: f64,
    pub ht2_line_integral_a2_per_m: f64,
    pub p_seam_w: f64,
    pub q_seam: f64,
    pub y_seam_per_ohm_m: f64,
}

/// Conductor wall-loss accounting report (`Analysis` id: `"wall_loss"`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct WallLossReport {
    pub mode_index: usize,
    pub freq_hz: f64,
    pub axisymmetric: bool,
    pub u_stored_j: f64,
    pub u_e_j: f64,
    pub u_m_j: f64,
    pub equipartition_err: f64,
    pub p_total_w: f64,
    pub q_c: f64,
    pub g_ohm: f64,
    pub boundaries: Vec<BoundaryWallLoss>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub warning: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub p_seam_w: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub q_wall: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub q_seam: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub q_total: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub seams: Option<Vec<SeamLossReport>>,
}

/// RF cavity accelerator & haloscope metrics report (`Analysis` id: `"cavity_metrics"`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CavityMetricsReport {
    pub mode_index: usize,
    pub freq_hz: f64,
    pub axisymmetric: bool,
    pub u_j: f64,
    pub u_e_j: f64,
    pub u_m_j: f64,
    pub equipartition_err: f64,
    pub g_ohm: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub q0: Option<f64>,
    pub e_pk_v_m: f64,
    pub b_pk_t: f64,
    pub v_acc_v: f64,
    pub transit_time_factor: f64,
    pub beta: f64,
    pub r_over_q_linac_ohm: f64,
    pub r_over_q_circuit_ohm: f64,
    pub form_factor: f64,
    pub b0_axis: String,
    pub cavity_volume_m3: f64,
    pub wall_area_m2: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub e_pk_over_e_acc: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub b_pk_over_e_acc_t_m_v: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub warning: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub p_seam_w: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub q_wall: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub q_seam: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub q_total: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub seams: Option<Vec<SeamLossReport>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub k_cc: Option<f64>,
}

fn find_optional_h_fields<'a>(sol: &'a Solution, prefix: &str) -> Option<[&'a CellField; 3]> {
    let want = [format!("{prefix}Hx"), format!("{prefix}Hy"), format!("{prefix}Hz")];
    let hx = sol.cell_fields.iter().find(|f| f.name == want[0])?;
    let hy = sol.cell_fields.iter().find(|f| f.name == want[1])?;
    let hz = sol.cell_fields.iter().find(|f| f.name == want[2])?;
    Some([hx, hy, hz])
}

fn resolve_freq_hz(result: &SolveResult, sol: &Solution, sol_idx: usize, params: &Value) -> Result<f64, Error> {
    if let Some(v) = params.get("freq_hz").or_else(|| params.get("f_hz")).and_then(Value::as_f64) {
        if v.is_finite() && v > 0.0 {
            return Ok(v);
        }
        return Err(Error::invalid(format!("freq_hz must be finite and > 0, got {v}")));
    }
    if let Some(f) = sol.value.filter(|v| v.is_finite() && *v > 0.0) {
        return Ok(f);
    }
    if let Some([re, _]) = sol.eigenvalue.filter(|[re, _]| re.is_finite() && *re > 0.0) {
        return Ok(re);
    }
    if let Some(v) = result.scalar(&format!("f{} (Hz)", sol_idx + 1)).filter(|&v| v.is_finite() && v > 0.0) {
        return Ok(v);
    }
    if let Some(lam) = infer_wavelength_m(result, sol, params).filter(|&l| l.is_finite() && l > 0.0) {
        return Ok(C0 / lam);
    }
    Err(Error::invalid("could not infer mode frequency (Hz) from solution, scalars, or params.freq_hz"))
}

#[inline]
fn eval_cf3(f: [&CellField; 3], base: usize, sh: &[f64]) -> [C64; 3] {
    let (r0, i0) = eval_cfield_at(f[0], base, sh);
    let (r1, i1) = eval_cfield_at(f[1], base, sh);
    let (r2, i2) = eval_cfield_at(f[2], base, sh);
    [C64::new(r0, i0), C64::new(r1, i1), C64::new(r2, i2)]
}

#[inline]
fn norm2_c3(v: &[C64; 3]) -> f64 {
    v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()
}

#[inline]
fn parse_axis_idx(s: &str, key: &str) -> Result<usize, Error> {
    match s.to_ascii_lowercase().as_str() {
        "x" => Ok(0),
        "y" => Ok(1),
        "z" => Ok(2),
        _ => Err(Error::invalid(format!("{key} must be 'x', 'y', or 'z', got '{s}'"))),
    }
}

struct FieldEvalCtx<'a> {
    space: LagrangeSpace,
    nloc: usize,
    e: [&'a CellField; 3],
    h: Option<[&'a CellField; 3]>,
    is_axisym: bool,
    m_az: f64,
    omega: f64,
    r_floor: f64,
    mu_r_of: Vec<f64>,
}

#[derive(Default)]
struct EvalScratch {
    sn: Vec<f64>,
    sdn: Vec<[f64; 3]>,
    fn_sh: Vec<f64>,
    fn_dn: Vec<[f64; 3]>,
}

impl<'a> FieldEvalCtx<'a> {
    fn eval_at(
        &self,
        disc: &MixedDiscretisation,
        ci: usize,
        xi: &[f64; 3],
        sc: &mut EvalScratch,
    ) -> ([C64; 3], [C64; 3], [f64; 3], f64) {
        let ct = disc.cell_type(ci);
        let cloc = lagrange_nloc(ct, self.space);
        let iso = IsoparametricCell::from_mesh(disc, ci);
        let jac = iso.eval_into(xi, &mut sc.sn, &mut sc.sdn);
        lagrange_shape_into(ct, self.space, xi, &mut sc.fn_sh, &mut sc.fn_dn);
        let base = ci * self.nloc;
        let e_val = eval_cf3(self.e, base, &sc.fn_sh[..cloc]);
        let mu_r = self.mu_r_of[ci];

        let h_val = if let Some(h_cf) = self.h {
            eval_cf3(h_cf, base, &sc.fn_sh[..cloc])
        } else {
            let mut de = [[C64::ZERO; 3]; 3];
            for (comp, &cf) in self.e.iter().enumerate() {
                let end = (base + cloc).min(cf.re.len());
                let re = &cf.re[base..end];
                let im_opt = (base + cloc <= cf.im.len()).then(|| &cf.im[base..base + cloc]);
                for (a, &re_a) in re.iter().enumerate() {
                    let g = jac.map_grad(sc.fn_dn[a]);
                    let ev = C64::new(re_a, im_opt.map_or(0.0, |s| s[a]));
                    de[comp][0] += ev.scale(g[0]);
                    de[comp][1] += ev.scale(g[1]);
                    de[comp][2] += ev.scale(g[2]);
                }
            }
            let curl_e = if self.is_axisym {
                let er = e_val[0];
                let eth = e_val[1];
                let ez = e_val[2];
                let r = jac.x[0];
                let der_dz = de[0][1];
                let deth_dr = de[1][0];
                let deth_dz = de[1][1];
                let dez_dr = de[2][0];
                let rs = if r.abs() <= self.r_floor { self.r_floor } else { r };
                let curl_r = if r.abs() <= self.r_floor && self.m_az == 0.0 {
                    C64::ZERO - deth_dz
                } else {
                    C64::new(0.0, -self.m_az / rs) * ez - deth_dz
                };
                let curl_th = der_dz - dez_dr;
                let curl_z = if r.abs() <= self.r_floor && self.m_az == 0.0 {
                    deth_dr.scale(2.0)
                } else {
                    deth_dr + (eth + C64::new(0.0, self.m_az) * er).scale(1.0 / rs)
                };
                [curl_r, curl_th, curl_z]
            } else {
                [de[2][1] - de[1][2], de[0][2] - de[2][0], de[1][0] - de[0][1]]
            };
            let inv_wmu = C64::new(0.0, 1.0 / (self.omega * MU0 * mu_r));
            [curl_e[0] * inv_wmu, curl_e[1] * inv_wmu, curl_e[2] * inv_wmu]
        };
        (e_val, h_val, jac.x, jac.det.abs())
    }
}

#[derive(Clone)]
struct WallFacet {
    verts: Vec<u32>,
    cell: usize,
    label: i32,
}

#[derive(Clone, Debug, Default)]
struct BoundarySettings {
    default_r_s: Option<f64>,
    r_s_by_label: BTreeMap<i32, f64>,
    r_s_by_name: BTreeMap<String, f64>,
    names_by_label: BTreeMap<i32, String>,
    labels_by_name: BTreeMap<String, Vec<i32>>,
    explicit_labels: BTreeSet<i32>,
    excluded_labels: BTreeSet<i32>,
    excluded_names: BTreeSet<String>,
}

impl BoundarySettings {
    fn has_explicit_resistance(&self) -> bool {
        self.default_r_s.is_some() || !self.r_s_by_label.is_empty() || !self.r_s_by_name.is_empty()
    }

    fn resolve_name(&self, label: i32) -> String {
        self.names_by_label.get(&label).cloned().unwrap_or_else(|| {
            if label == 0 {
                "wall".into()
            } else {
                format!("boundary_{label}")
            }
        })
    }

    fn resolve_r_s(&self, label: i32, name: &str) -> f64 {
        self.r_s_by_label
            .get(&label)
            .copied()
            .or_else(|| self.r_s_by_name.get(name).copied())
            .or(self.default_r_s)
            .unwrap_or(DEFAULT_R_S_OHM)
    }
}

fn parse_boundary_settings(params: &Value) -> Result<BoundarySettings, Error> {
    let mut cfg = BoundarySettings::default();
    if let Some(v) = params.get("r_s_ohm").filter(|v| !v.is_null()) {
        let rs = v.as_f64().ok_or_else(|| Error::invalid("r_s_ohm must be a finite number >= 0"))?;
        if !rs.is_finite() || rs < 0.0 {
            return Err(Error::invalid(format!("r_s_ohm must be finite and >= 0, got {rs}")));
        }
        cfg.default_r_s = Some(rs);
    }
    if let Some(map) = params.get("boundary_names").and_then(Value::as_object) {
        for (k, v) in map {
            if let Ok(lab) = k.parse::<i32>() {
                if let Some(name) = v.as_str() {
                    cfg.names_by_label.insert(lab, name.to_string());
                    cfg.labels_by_name.entry(name.to_string()).or_default().push(lab);
                }
            } else if let Some(id) = v.as_i64() {
                let lab = id as i32;
                cfg.labels_by_name.entry(k.clone()).or_default().push(lab);
                cfg.names_by_label.entry(lab).or_insert_with(|| k.clone());
            } else if let Some(arr) = v.as_array() {
                let ids: Vec<i32> = arr.iter().filter_map(|x| x.as_i64().map(|n| n as i32)).collect();
                if !ids.is_empty() {
                    for &lab in &ids {
                        cfg.names_by_label.entry(lab).or_insert_with(|| k.clone());
                    }
                    cfg.labels_by_name.entry(k.clone()).or_default().extend(ids);
                }
            }
        }
    }
    if let Some(arr) = params.get("exclude_boundaries").and_then(Value::as_array) {
        for item in arr {
            if let Some(i) = item.as_i64() {
                cfg.excluded_labels.insert(i as i32);
            } else if let Some(s) = item.as_str() {
                if let Ok(i) = s.parse::<i32>() {
                    cfg.excluded_labels.insert(i);
                } else {
                    cfg.excluded_names.insert(s.to_string());
                }
            }
        }
    }
    if let Some(b_obj) = params.get("boundaries").and_then(Value::as_object) {
        for (key, val) in b_obj {
            let (rs_opt, name_opt) = if let Some(x) = val.as_f64() {
                (Some(x), None)
            } else if let Some(o) = val.as_object() {
                let rs = o.get("r_s_ohm").or_else(|| o.get("R_s")).and_then(Value::as_f64);
                let nm = o.get("name").and_then(Value::as_str).map(ToString::to_string);
                (rs, nm)
            } else {
                (None, None)
            };
            if let Some(rs) = rs_opt {
                if !rs.is_finite() || rs < 0.0 {
                    return Err(Error::invalid(format!("boundary '{key}' r_s_ohm must be finite and >= 0, got {rs}")));
                }
            }
            if let Ok(lab) = key.parse::<i32>() {
                cfg.explicit_labels.insert(lab);
                if let Some(rs) = rs_opt {
                    cfg.r_s_by_label.insert(lab, rs);
                }
                if let Some(nm) = name_opt {
                    cfg.names_by_label.insert(lab, nm);
                }
            } else if let Some(rs) = rs_opt {
                cfg.r_s_by_name.insert(key.clone(), rs);
                if let Some(nm) = name_opt {
                    cfg.r_s_by_name.insert(nm, rs);
                }
            }
        }
    } else if let Some(b_arr) = params.get("boundaries").and_then(Value::as_array) {
        for item in b_arr {
            if let Some(o) = item.as_object() {
                let lab = o.get("label").and_then(Value::as_i64).map(|x| x as i32);
                let name = o.get("name").and_then(Value::as_str).map(ToString::to_string);
                let rs = o.get("r_s_ohm").and_then(Value::as_f64);
                if let Some(r) = rs {
                    if !r.is_finite() || r < 0.0 {
                        return Err(Error::invalid(format!("boundary r_s_ohm must be finite and >= 0, got {r}")));
                    }
                }
                if let Some(l) = lab {
                    cfg.explicit_labels.insert(l);
                    if let Some(r) = rs {
                        cfg.r_s_by_label.insert(l, r);
                    }
                    if let Some(nm) = name {
                        cfg.names_by_label.insert(l, nm);
                    }
                } else if let (Some(nm), Some(r)) = (name, rs) {
                    cfg.r_s_by_name.insert(nm, r);
                }
            }
        }
    }
    Ok(cfg)
}

#[derive(Clone, Debug)]
struct SeamSpec {
    name: String,
    labels: Vec<i32>,
    point: Option<[f64; 3]>,
    g_seam_s_per_m: Option<f64>,
    r_s_ohm: Option<f64>,
    width_m: Option<f64>,
    length_m: Option<f64>,
}

fn resolve_seam_labels(val: &Value, cfg: &BoundarySettings) -> Result<Vec<i32>, Error> {
    let mut out = Vec::new();
    let push_one = |item: &Value, dst: &mut Vec<i32>| -> Result<(), Error> {
        if let Some(i) = item.as_i64() {
            dst.push(i as i32);
            return Ok(());
        }
        if let Some(s) = item.as_str() {
            if let Ok(i) = s.parse::<i32>() {
                dst.push(i);
                return Ok(());
            }
            if let Some(ids) = cfg.labels_by_name.get(s) {
                dst.extend_from_slice(ids);
                return Ok(());
            }
            let matching: Vec<i32> =
                cfg.names_by_label.iter().filter_map(|(&id, nm)| (nm == s).then_some(id)).collect();
            if !matching.is_empty() {
                dst.extend(matching);
                return Ok(());
            }
            return Err(Error::invalid(format!("unknown seam boundary '{s}'")));
        }
        Err(Error::invalid("seam boundary must be an integer label, name string, or array"))
    };
    if let Some(arr) = val.as_array() {
        for item in arr {
            push_one(item, &mut out)?;
        }
    } else {
        push_one(val, &mut out)?;
    }
    out.sort_unstable();
    out.dedup();
    Ok(out)
}

fn parse_seam_specs(params: &Value, cfg: &BoundarySettings) -> Result<Vec<SeamSpec>, Error> {
    let Some(raw) = params.get("seams").filter(|v| !v.is_null()) else {
        return Ok(Vec::new());
    };
    let arr = raw.as_array().ok_or_else(|| Error::invalid("`seams` must be an array of seam objects"))?;
    let mut out = Vec::with_capacity(arr.len());
    for (idx, item) in arr.iter().enumerate() {
        let obj = item.as_object().ok_or_else(|| Error::invalid(format!("seams[{idx}] must be a JSON object")))?;
        let labels = if let Some(b) = obj.get("boundary").or_else(|| obj.get("boundaries")).filter(|v| !v.is_null()) {
            resolve_seam_labels(b, cfg)?
        } else {
            Vec::new()
        };
        let point = if let Some(p) = obj.get("point").filter(|v| !v.is_null()) {
            let parr = p
                .as_array()
                .ok_or_else(|| Error::invalid(format!("seams[{idx}].point must be [r, z] or [x, y, z]")))?;
            if parr.len() != 2 && parr.len() != 3 {
                return Err(Error::invalid(format!("seams[{idx}].point must have 2 or 3 numeric coordinates")));
            }
            let x =
                parr[0].as_f64().ok_or_else(|| Error::invalid(format!("seams[{idx}].point[0] must be a number")))?;
            let y =
                parr[1].as_f64().ok_or_else(|| Error::invalid(format!("seams[{idx}].point[1] must be a number")))?;
            let z = parr.get(2).and_then(Value::as_f64).unwrap_or(0.0);
            if !x.is_finite() || !y.is_finite() || !z.is_finite() {
                return Err(Error::invalid(format!("seams[{idx}].point must be finite")));
            }
            Some([x, y, z])
        } else {
            None
        };
        if labels.is_empty() && point.is_none() {
            return Err(Error::invalid(format!("seams[{idx}] requires `boundary`/`boundaries` or `point`")));
        }
        let g_seam_s_per_m =
            if let Some(v) = obj.get("g_seam_s_per_m").or_else(|| obj.get("g_seam")).filter(|v| !v.is_null()) {
                let g = v
                    .as_f64()
                    .ok_or_else(|| Error::invalid(format!("seams[{idx}].g_seam_s_per_m must be finite and > 0")))?;
                if !g.is_finite() || g <= 0.0 {
                    return Err(Error::invalid(format!("seams[{idx}].g_seam_s_per_m must be > 0, got {g}")));
                }
                Some(g)
            } else if let Some(v) = obj.get("r_seam_ohm_m").filter(|v| !v.is_null()) {
                let r = v
                    .as_f64()
                    .ok_or_else(|| Error::invalid(format!("seams[{idx}].r_seam_ohm_m must be finite and > 0")))?;
                if !r.is_finite() || r <= 0.0 {
                    return Err(Error::invalid(format!("seams[{idx}].r_seam_ohm_m must be > 0, got {r}")));
                }
                Some(1.0 / r)
            } else {
                None
            };
        let r_s_ohm = if let Some(v) = obj.get("r_s_ohm").filter(|v| !v.is_null()) {
            let rs =
                v.as_f64().ok_or_else(|| Error::invalid(format!("seams[{idx}].r_s_ohm must be finite and >= 0")))?;
            if !rs.is_finite() || rs < 0.0 {
                return Err(Error::invalid(format!("seams[{idx}].r_s_ohm must be >= 0, got {rs}")));
            }
            Some(rs)
        } else {
            None
        };
        if g_seam_s_per_m.is_none() && r_s_ohm.is_none() {
            return Err(Error::invalid(format!(
                "seams[{idx}] requires `g_seam_s_per_m`, `r_seam_ohm_m`, or `r_s_ohm`"
            )));
        }
        let width_m = obj
            .get("width_m")
            .filter(|v| !v.is_null())
            .map(|v| {
                let w =
                    v.as_f64().ok_or_else(|| Error::invalid(format!("seams[{idx}].width_m must be finite and > 0")))?;
                if !w.is_finite() || w <= 0.0 {
                    return Err(Error::invalid(format!("seams[{idx}].width_m must be > 0, got {w}")));
                }
                Ok(w)
            })
            .transpose()?;
        let length_m = obj
            .get("length_m")
            .filter(|v| !v.is_null())
            .map(|v| {
                let l = v
                    .as_f64()
                    .ok_or_else(|| Error::invalid(format!("seams[{idx}].length_m must be finite and > 0")))?;
                if !l.is_finite() || l <= 0.0 {
                    return Err(Error::invalid(format!("seams[{idx}].length_m must be > 0, got {l}")));
                }
                Ok(l)
            })
            .transpose()?;
        let name = obj.get("name").and_then(Value::as_str).map(ToString::to_string).unwrap_or_else(|| {
            if labels.len() == 1 {
                cfg.resolve_name(labels[0])
            } else {
                format!("seam_{idx}")
            }
        });
        out.push(SeamSpec { name, labels, point, g_seam_s_per_m, r_s_ohm, width_m, length_m });
    }
    Ok(out)
}

fn parse_k_cc(params: &Value, f_mode_hz: f64) -> Result<Option<f64>, Error> {
    if let Some(arr) = params.get("passband_modes").and_then(Value::as_array) {
        let mut fs = Vec::with_capacity(arr.len());
        for (i, v) in arr.iter().enumerate() {
            let f =
                v.as_f64().ok_or_else(|| Error::invalid(format!("passband_modes[{i}] must be a finite number > 0")))?;
            if !f.is_finite() || f <= 0.0 {
                return Err(Error::invalid(format!("passband_modes[{i}] must be finite and > 0, got {f}")));
            }
            fs.push(f);
        }
        if fs.len() >= 2 {
            let f_lo = fs.iter().copied().fold(f64::INFINITY, f64::min);
            let f_hi = fs.iter().copied().fold(0.0_f64, f64::max);
            return Ok(Some(2.0 * (f_hi - f_lo) / (f_hi + f_lo)));
        }
    }
    if let Some(v) = params.get("f_companion_hz").filter(|v| !v.is_null()) {
        let f2 = v.as_f64().ok_or_else(|| Error::invalid("f_companion_hz must be a finite number > 0"))?;
        if !f2.is_finite() || f2 <= 0.0 {
            return Err(Error::invalid(format!("f_companion_hz must be finite and > 0, got {f2}")));
        }
        let f_lo = f_mode_hz.min(f2);
        let f_hi = f_mode_hz.max(f2);
        return Ok(Some(2.0 * (f_hi - f_lo) / (f_hi + f_lo)));
    }
    Ok(None)
}

fn edge_key2(a: u32, b: u32) -> [u32; 4] {
    if a <= b {
        [a, b, u32::MAX, u32::MAX]
    } else {
        [b, a, u32::MAX, u32::MAX]
    }
}

fn face_key34(vs: &[u32]) -> [u32; 4] {
    let mut k = [u32::MAX; 4];
    for (i, &v) in vs.iter().take(4).enumerate() {
        k[i] = v;
    }
    let n = vs.len().min(4);
    k[..n].sort_unstable();
    k
}

type FaceCellMap = HashMap<[u32; 4], Vec<(usize, Vec<u32>)>>;

fn collect_wall_facets(
    disc: &MixedDiscretisation,
    is_skipped_cell: &[bool],
    is_axisym: bool,
    r_floor: f64,
    cfg: &BoundarySettings,
) -> (Vec<WallFacet>, FaceCellMap) {
    let mut face_to_active_cells: FaceCellMap = HashMap::new();
    for (ci, &skipped) in is_skipped_cell.iter().enumerate() {
        if skipped {
            continue;
        }
        let ct = disc.cell_type(ci);
        let cv = disc.cell(ci);
        if disc.dim == 2 {
            for &(la, lb) in cell_local_edges(ct) {
                let (va, vb) = (cv[la], cv[lb]);
                face_to_active_cells.entry(edge_key2(va, vb)).or_default().push((ci, vec![va, vb]));
            }
        } else {
            for lf in cell_local_tri_faces(ct) {
                let verts = vec![cv[lf[0]], cv[lf[1]], cv[lf[2]]];
                face_to_active_cells.entry(face_key34(&verts)).or_default().push((ci, verts));
            }
            for lf in cell_local_quad_faces(ct) {
                let verts = vec![cv[lf[0]], cv[lf[1]], cv[lf[2]], cv[lf[3]]];
                face_to_active_cells.entry(face_key34(&verts)).or_default().push((ci, verts));
            }
        }
    }

    let is_axis_facet =
        |verts: &[u32]| -> bool { is_axisym && verts.iter().all(|&v| disc.point(v as usize)[0].abs() <= r_floor) };
    let is_excluded = |lab: i32| -> bool {
        if cfg.excluded_labels.contains(&lab) {
            return true;
        }
        cfg.names_by_label.get(&lab).is_some_and(|n| cfg.excluded_names.contains(n))
    };

    let mut seen_keys: HashSet<[u32; 4]> = HashSet::new();
    let mut out = Vec::new();
    for f in 0..disc.n_facets() {
        let fv = disc.facet(f);
        let lab = disc.facet_labels[f];
        if is_excluded(lab) {
            continue;
        }
        let explicit = cfg.explicit_labels.contains(&lab);
        if !explicit && is_axis_facet(fv) {
            continue;
        }
        let key = if disc.dim == 2 { edge_key2(fv[0], fv[1]) } else { face_key34(fv) };
        let Some(cells) = face_to_active_cells.get(&key) else {
            continue;
        };
        if !explicit && cells.len() > 1 {
            continue;
        }
        if !seen_keys.insert(key) {
            continue;
        }
        out.push(WallFacet { verts: fv.to_vec(), cell: cells[0].0, label: lab });
    }

    if out.is_empty() || disc.n_facets() == 0 {
        for (key, cells) in &face_to_active_cells {
            if cells.len() != 1 || seen_keys.contains(key) {
                continue;
            }
            let (ci, ref verts) = cells[0];
            if is_axis_facet(verts) {
                continue;
            }
            seen_keys.insert(*key);
            out.push(WallFacet { verts: verts.clone(), cell: ci, label: 0 });
        }
    }
    (out, face_to_active_cells)
}

struct IntegratedCavity {
    mode_index: usize,
    freq_hz: f64,
    omega: f64,
    is_axisym: bool,
    u_j: f64,
    u_e_j: f64,
    u_m_j: f64,
    equipartition_err: f64,
    warning: Option<String>,
    g_ohm: f64,
    cavity_volume_m3: f64,
    wall_area_m2: f64,
    e_pk_v_m: f64,
    b_pk_t: f64,
    form_factor: f64,
    b0_axis_label: String,
    v_acc_v: f64,
    transit_time_factor: f64,
    acc_length_m: f64,
    cfg: BoundarySettings,
    per_boundary_area_m2: BTreeMap<i32, f64>,
    per_boundary_ht2_a2: BTreeMap<i32, f64>,
    seams: Vec<SeamLossReport>,
}

fn integrate_cavity(
    mesh: &Mesh,
    result: &SolveResult,
    params: &Value,
    need_accel_haloscope: bool,
) -> Result<IntegratedCavity, Error> {
    if result.physics != "ems" || (result.study != "cavity" && result.study != "axisymmetric_modes") {
        return Err(Error::invalid(format!(
            "cavity analysis requires an ems cavity or axisymmetric_modes SolveResult, got physics='{}', study='{}'",
            result.physics, result.study
        )));
    }
    let sol_idx = params
        .get("solution")
        .and_then(Value::as_u64)
        .or_else(|| params.get("mode").and_then(Value::as_u64).and_then(|m| m.checked_sub(1)))
        .unwrap_or(0) as usize;
    let sol = result.solutions.get(sol_idx).ok_or_else(|| {
        Error::invalid(format!("solution {sol_idx} does not exist (result has {})", result.solutions.len()))
    })?;
    let prefix = params.get("field_prefix").and_then(Value::as_str).unwrap_or("");
    let e = find_e_fields(sol, prefix)?;
    let h = find_optional_h_fields(sol, prefix);
    let nloc = e[0].nloc;
    let disc = crate::resolve_result_mixed(mesh, result)?;
    let space = crate::infer_cell_field_space(&disc, nloc)?;
    let is_axisym = params
        .get("axisymmetric")
        .and_then(Value::as_bool)
        .unwrap_or_else(|| result.study == "axisymmetric_modes" || disc.dim == 2);
    if disc.dim != 2 && disc.dim != 3 {
        return Err(Error::invalid(format!("cavity analysis expects 2D or 3D mesh, got dim={}", disc.dim)));
    }
    let freq_hz = resolve_freq_hz(result, sol, sol_idx, params)?;
    let omega = 2.0 * PI * freq_hz;
    let m_az = params
        .get("azimuthal_order")
        .and_then(Value::as_f64)
        .or_else(|| result.scalar("azimuthal_order"))
        .unwrap_or(0.0);

    let (lo, hi) = disc.bbox();
    let char_len = if disc.dim == 2 {
        (hi[0] - lo[0]).max(hi[1] - lo[1])
    } else {
        (hi[0] - lo[0]).max(hi[1] - lo[1]).max(hi[2] - lo[2])
    }
    .max(1.0e-30);
    let r_floor = 1.0e-9 * char_len;

    let outside = FieldFrame::of(result).map(|f| f.outside).unwrap_or_default();
    let domain_names = parse_domain_names(params);
    let props = parse_domain_props(params, &domain_names, &outside);
    let mut mu_by_dom: BTreeMap<i32, f64> = BTreeMap::new();
    if let Some(obj) = params.get("domains").and_then(Value::as_object) {
        for (k, v) in obj {
            let dom_id =
                k.parse::<i32>().ok().or_else(|| domain_names.iter().find(|(_, n)| *n == k).map(|(&id, _)| id));
            if let (Some(id), Some(mr)) = (dom_id, v.get("mu_r").and_then(Value::as_f64)) {
                if mr.is_finite() && mr > 0.0 {
                    mu_by_dom.insert(id, mr);
                }
            }
        }
    }
    let mut is_skipped = Vec::with_capacity(disc.n_cells());
    let mut eps_r_of = Vec::with_capacity(disc.n_cells());
    let mut mu_r_of = Vec::with_capacity(disc.n_cells());
    for &dom in &disc.cell_labels {
        let p = props.get(&dom);
        is_skipped.push(p.map_or_else(|| outside.contains(&dom), |d| d.is_pml));
        eps_r_of.push(p.map_or(1.0, |d| d.eps_r));
        mu_r_of.push(mu_by_dom.get(&dom).copied().unwrap_or(1.0));
    }

    let cfg = parse_boundary_settings(params)?;
    let seam_specs = parse_seam_specs(params, &cfg)?;
    let b0_axis_label = params.get("b0_axis").and_then(Value::as_str).unwrap_or("z").to_ascii_lowercase();
    let b0_axis_idx = parse_axis_idx(&b0_axis_label, "b0_axis")?;
    let ctx = FieldEvalCtx { space, nloc, e, h, is_axisym, m_az, omega, r_floor, mu_r_of };

    // 1. Volume integration for stored energies, magnetic integral int |H|^2 dV, and haloscope form factor
    let mut u_e_j = 0.0_f64;
    let mut u_m_j = 0.0_f64;
    let mut int_h2_dv = 0.0_f64;
    let mut int_eps_e2_dv = 0.0_f64;
    let mut int_e_b0 = C64::ZERO;
    let mut cavity_volume_m3 = 0.0_f64;
    let mut sc = EvalScratch::default();

    let mut acc_vol_pt = |ci: usize, ev: [C64; 3], hv: [C64; 3], wt: f64| {
        let er = eps_r_of[ci];
        let mr = ctx.mu_r_of[ci];
        let e2 = norm2_c3(&ev);
        let h2 = norm2_c3(&hv);
        cavity_volume_m3 += wt;
        int_eps_e2_dv += wt * er * e2;
        int_h2_dv += wt * h2;
        u_e_j += 0.25 * wt * EPS0 * er * e2;
        u_m_j += 0.25 * wt * MU0 * mr * h2;
        if need_accel_haloscope {
            if is_axisym {
                // Revolution integral of E(r,z) * exp(-i m theta) dot B0_hat / (2*pi)
                let m_int = m_az.round();
                if b0_axis_idx == 2 && m_int == 0.0 {
                    int_e_b0 += ev[2].scale(wt);
                } else if (m_int - 1.0).abs() < 1.0e-9 || (m_int + 1.0).abs() < 1.0e-9 {
                    let sgn = if m_int > 0.0 { 1.0 } else { -1.0 };
                    let proj = match b0_axis_idx {
                        0 => (ev[0] + C64::new(0.0, sgn) * ev[1]).scale(0.5 * wt),
                        1 => (ev[0].scale(sgn) * C64::new(0.0, -0.5) + ev[1].scale(0.5)).scale(wt),
                        _ => C64::ZERO,
                    };
                    int_e_b0 += proj;
                }
            } else {
                int_e_b0 += ev[b0_axis_idx].scale(wt);
            }
        }
    };

    if disc.dim == 3 {
        let rules = quad_rules_mixed_table(4);
        for (ci, &skipped) in is_skipped.iter().enumerate() {
            if skipped {
                continue;
            }
            let ct = disc.cell_type(ci);
            let rule = &rules[ct.code() as usize];
            for (p, &w) in rule.pts.iter().zip(&rule.w) {
                let (ev, hv, _, det) = ctx.eval_at(&disc, ci, p, &mut sc);
                acc_vol_pt(ci, ev, hv, w * det);
            }
        }
    } else {
        let (tri_pts, tri_wts) = fine_rule();
        let tri_ref: Vec<[f64; 3]> = tri_pts.iter().map(|p| [p[1], p[2], 0.0]).collect();
        let quad_rule = quad_rule_mixed(CellType::Quad, 6);
        for (ci, &skipped) in is_skipped.iter().enumerate() {
            if skipped {
                continue;
            }
            let ct = disc.cell_type(ci);
            match ct {
                CellType::Tri => {
                    for (p, &w) in tri_ref.iter().zip(&tri_wts) {
                        let (ev, hv, x, det) = ctx.eval_at(&disc, ci, p, &mut sc);
                        let rev = if is_axisym { 2.0 * PI * x[0].max(0.0) } else { 1.0 };
                        acc_vol_pt(ci, ev, hv, 0.5 * w * det * rev);
                    }
                }
                CellType::Quad => {
                    for (p, &w) in quad_rule.pts.iter().zip(&quad_rule.w) {
                        let (ev, hv, x, det) = ctx.eval_at(&disc, ci, p, &mut sc);
                        let rev = if is_axisym { 2.0 * PI * x[0].max(0.0) } else { 1.0 };
                        acc_vol_pt(ci, ev, hv, w * det * rev);
                    }
                }
                _ => {}
            }
        }
    }

    let u_j = u_e_j + u_m_j;
    if !(u_j > 0.0 && u_j.is_finite()) {
        return Err(Error::invalid("cavity mode has zero electromagnetic stored energy"));
    }
    let equipartition_err = (u_e_j - u_m_j).abs() / u_j;
    let warning = (equipartition_err > 0.02).then(|| {
        format!(
            "h_boundary_underresolved: electric and magnetic stored energies differ by {:.2}% (U_e={u_e_j:.3e} J, U_m={u_m_j:.3e} J); refine boundary mesh or increase polynomial order",
            100.0 * equipartition_err
        )
    });

    // 2. Boundary wall integration (P_i, G) and wall-restricted peak fields (E_pk, B_pk)
    let (wall_facets, face_to_active_cells) = collect_wall_facets(&disc, &is_skipped, is_axisym, r_floor, &cfg);
    if wall_facets.is_empty() {
        return Err(Error::invalid("cavity mesh has no active metallic/wall boundary facets"));
    }

    let edge_rule = facet_rule_mixed(FacetType::Edge2, 4);
    let tri_rule = facet_rule_mixed(FacetType::Tri3, 4);
    let quad_rule = facet_rule_mixed(FacetType::Quad4, 4);
    let edge_samples: Vec<[f64; 2]> = vec![[-1.0, 0.0], [0.0, 0.0], [1.0, 0.0]];
    let tri_samples: Vec<[f64; 2]> =
        vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.5, 0.0], [0.5, 0.5], [0.0, 0.5], [1.0 / 3.0, 1.0 / 3.0]];
    let quad_samples: Vec<[f64; 2]> = vec![
        [-1.0, -1.0],
        [1.0, -1.0],
        [1.0, 1.0],
        [-1.0, 1.0],
        [0.0, -1.0],
        [1.0, 0.0],
        [0.0, 1.0],
        [-1.0, 0.0],
        [0.0, 0.0],
    ];

    let mut per_boundary_area_m2: BTreeMap<i32, f64> = BTreeMap::new();
    let mut per_boundary_ht2_a2: BTreeMap<i32, f64> = BTreeMap::new();
    let mut wall_area_m2 = 0.0_f64;
    let mut total_ht2_ds = 0.0_f64;
    let mut e_pk_v_m = 0.0_f64;
    let mut b_pk_t = 0.0_f64;

    let integrate_facet =
        |verts: &[u32], cell: usize, sc: &mut EvalScratch, e_pk: &mut f64, b_pk: &mut f64| -> (f64, f64, f64) {
            let (ft, f_rule, peak_uvs) = match verts.len() {
                2 => (FacetType::Edge2, &edge_rule, &edge_samples),
                3 => (FacetType::Tri3, &tri_rule, &tri_samples),
                4 => (FacetType::Quad4, &quad_rule, &quad_samples),
                _ => return (0.0, 0.0, 0.0),
            };
            let mut area_f = 0.0_f64;
            let mut arc2d_f = 0.0_f64;
            let mut ht2_f = 0.0_f64;
            let mr = ctx.mu_r_of[cell];
            for (uv, &wq) in f_rule.pts.iter().zip(&f_rule.w) {
                let (x, ds, n_hat_raw) = eval_facet_jacobian_verts(&disc, ft, verts, uv);
                let Some(xi) = facet_vertices_to_cell_ref(&disc, cell, verts, *uv) else {
                    continue;
                };
                let (ev, hv, _, _) = ctx.eval_at(&disc, cell, &xi, sc);
                let n_vec = if is_axisym { [n_hat_raw[0], 0.0, n_hat_raw[1]] } else { n_hat_raw };
                let h_n = hv[0].scale(n_vec[0]) + hv[1].scale(n_vec[1]) + hv[2].scale(n_vec[2]);
                let ht2 = (norm2_c3(&hv) - h_n.norm_sqr()).max(0.0);
                let rev = if is_axisym { 2.0 * PI * x[0].max(0.0) } else { 1.0 };
                let d_surf = wq * ds * rev;
                arc2d_f += wq * ds;
                area_f += d_surf;
                ht2_f += d_surf * ht2;
                *e_pk = (*e_pk).max(norm2_c3(&ev).sqrt());
                *b_pk = (*b_pk).max(MU0 * mr * norm2_c3(&hv).sqrt());
            }
            for uv in peak_uvs {
                if let Some(xi) = facet_vertices_to_cell_ref(&disc, cell, verts, *uv) {
                    let (ev, hv, _, _) = ctx.eval_at(&disc, cell, &xi, sc);
                    *e_pk = (*e_pk).max(norm2_c3(&ev).sqrt());
                    *b_pk = (*b_pk).max(MU0 * mr * norm2_c3(&hv).sqrt());
                }
            }
            (area_f, arc2d_f, ht2_f)
        };

    for wf in &wall_facets {
        let (area_f, _, ht2_f) = integrate_facet(&wf.verts, wf.cell, &mut sc, &mut e_pk_v_m, &mut b_pk_t);
        *per_boundary_area_m2.entry(wf.label).or_insert(0.0) += area_f;
        *per_boundary_ht2_a2.entry(wf.label).or_insert(0.0) += ht2_f;
        wall_area_m2 += area_f;
        total_ht2_ds += ht2_f;
    }

    let seams = if seam_specs.is_empty() {
        Vec::new()
    } else {
        let need_locator = seam_specs.iter().any(|s| s.point.is_some());
        let seam_loc = need_locator.then(|| Locator::new(&disc));
        let mut seam_reports = Vec::with_capacity(seam_specs.len());
        let y_denom = (omega * MU0 * int_h2_dv).max(1e-300);
        for seam in &seam_specs {
            let (ht2_line, len_m, p_seam_w, g_eff) = if !seam.labels.is_empty() {
                let label_set: HashSet<i32> = seam.labels.iter().copied().collect();
                let mut seen_seam: HashSet<[u32; 4]> = HashSet::new();
                let mut area_s = 0.0_f64;
                let mut arc2d_s = 0.0_f64;
                let mut ht2_s = 0.0_f64;
                let mut dummy_epk = 0.0_f64;
                let mut dummy_bpk = 0.0_f64;
                for f in 0..disc.n_facets() {
                    let lab = disc.facet_labels[f];
                    if !label_set.contains(&lab) {
                        continue;
                    }
                    let fv = disc.facet(f);
                    let key = if disc.dim == 2 { edge_key2(fv[0], fv[1]) } else { face_key34(fv) };
                    let Some(cells) = face_to_active_cells.get(&key) else {
                        continue;
                    };
                    if !seen_seam.insert(key) {
                        continue;
                    }
                    let (af, a2d, hf) = integrate_facet(fv, cells[0].0, &mut sc, &mut dummy_epk, &mut dummy_bpk);
                    area_s += af;
                    arc2d_s += a2d;
                    ht2_s += hf;
                }
                if let Some(rs) = seam.r_s_ohm.filter(|_| seam.g_seam_s_per_m.is_none()) {
                    let w_eff = seam.width_m.unwrap_or_else(|| {
                        if let Some(l) = seam.length_m {
                            if area_s > 0.0 {
                                area_s / l
                            } else {
                                1.0
                            }
                        } else if is_axisym && arc2d_s > 0.0 {
                            arc2d_s
                        } else {
                            1.0
                        }
                    });
                    let ht2_line = ht2_s / w_eff.max(1e-30);
                    let len_m = seam.length_m.unwrap_or_else(|| area_s / w_eff.max(1e-30));
                    let p_w = 0.5 * rs * ht2_s;
                    let g_eff = 1.0 / (rs * w_eff).max(1e-300);
                    (ht2_line, len_m, p_w, g_eff)
                } else {
                    let g = seam.g_seam_s_per_m.unwrap();
                    let w_eff = seam.width_m.unwrap_or_else(|| {
                        if is_axisym && arc2d_s > 0.0 {
                            arc2d_s
                        } else if let Some(l) = seam.length_m {
                            if area_s > 0.0 {
                                area_s / l
                            } else {
                                1.0
                            }
                        } else {
                            1.0
                        }
                    });
                    let ht2_line = ht2_s / w_eff.max(1e-30);
                    let len_m = seam.length_m.unwrap_or_else(|| area_s / w_eff.max(1e-30));
                    let p_w = 0.5 * ht2_line / g;
                    (ht2_line, len_m, p_w, g)
                }
            } else {
                let pt = seam.point.unwrap();
                let probe = if is_axisym { [pt[0].abs(), pt[1], 0.0] } else { pt };
                let Some((ci, xi)) = seam_loc.as_ref().and_then(|l| l.locate(probe)) else {
                    return Err(Error::invalid(format!(
                        "seam '{}' point {pt:?} lies outside the cavity mesh",
                        seam.name
                    )));
                };
                if is_skipped[ci] {
                    return Err(Error::invalid(format!(
                        "seam '{}' point {pt:?} lies inside an excluded/PML domain",
                        seam.name
                    )));
                }
                let (_, hv, _, _) = ctx.eval_at(&disc, ci, &xi, &mut sc);
                let h2 = norm2_c3(&hv);
                let len_m = seam.length_m.unwrap_or_else(|| if is_axisym { 2.0 * PI * pt[0].abs() } else { 1.0 });
                let ht2_line = h2 * len_m;
                let g = seam.g_seam_s_per_m.unwrap_or_else(|| {
                    let rs = seam.r_s_ohm.unwrap_or(1.0);
                    1.0 / (rs * seam.width_m.unwrap_or(1.0)).max(1e-300)
                });
                let p_w = 0.5 * ht2_line / g;
                (ht2_line, len_m, p_w, g)
            };
            let q_seam = if p_seam_w > 0.0 { omega * u_j / p_seam_w } else { f64::INFINITY };
            let y_seam_per_ohm_m = ht2_line / y_denom;
            seam_reports.push(SeamLossReport {
                name: seam.name.clone(),
                labels: seam.labels.clone(),
                g_seam_s_per_m: g_eff,
                length_m: len_m,
                ht2_line_integral_a2_per_m: ht2_line,
                p_seam_w,
                q_seam,
                y_seam_per_ohm_m,
            });
        }
        seam_reports
    };

    let g_ohm = if total_ht2_ds > 0.0 { omega * MU0 * int_h2_dv / total_ht2_ds } else { f64::INFINITY };

    let form_factor = if need_accel_haloscope && cavity_volume_m3 > 0.0 && int_eps_e2_dv > 0.0 {
        int_e_b0.norm_sqr() / (cavity_volume_m3 * int_eps_e2_dv)
    } else {
        0.0
    };

    // 3. On-axis accelerating voltage V_acc(beta) & transit-time factor
    let (v_acc_v, transit_time_factor, acc_length_m) = if need_accel_haloscope {
        let acc_axis_label = params.get("axis").and_then(Value::as_str).unwrap_or("z").to_ascii_lowercase();
        let acc_axis_idx = parse_axis_idx(&acc_axis_label, "axis")?;
        if is_axisym && acc_axis_idx != 2 {
            return Err(Error::invalid("2D axisymmetric cavity acceleration axis must be 'z'"));
        }
        let z_bounds = if let Some(arr) = params.get("z_range").and_then(Value::as_array) {
            if arr.len() != 2 {
                return Err(Error::invalid("z_range must be [z_min, z_max]"));
            }
            let a = arr[0].as_f64().ok_or_else(|| Error::invalid("z_range[0] must be a number"))?;
            let b = arr[1].as_f64().ok_or_else(|| Error::invalid("z_range[1] must be a number"))?;
            (a.min(b), a.max(b))
        } else if is_axisym {
            (lo[1], hi[1])
        } else {
            (lo[acc_axis_idx], hi[acc_axis_idx])
        };
        let beam_origin = if let Some(arr) = params.get("beam_origin").and_then(Value::as_array) {
            if arr.len() != 3 {
                return Err(Error::invalid("beam_origin must have 3 coordinates"));
            }
            [
                arr[0].as_f64().ok_or_else(|| Error::invalid("beam_origin[0] must be numeric"))?,
                arr[1].as_f64().ok_or_else(|| Error::invalid("beam_origin[1] must be numeric"))?,
                arr[2].as_f64().ok_or_else(|| Error::invalid("beam_origin[2] must be numeric"))?,
            ]
        } else if is_axisym {
            [0.0, 0.0, 0.0]
        } else {
            let mut o = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])];
            // Prefer origin (0, 0) along transverse axes when it falls inside bbox
            for ax in 0..3 {
                if ax != acc_axis_idx && lo[ax] <= 0.0 && hi[ax] >= 0.0 {
                    o[ax] = 0.0;
                }
            }
            o
        };
        let beta = match params.get("beta") {
            Some(v) if !v.is_null() => {
                let b = v.as_f64().ok_or_else(|| Error::invalid("beta must be finite and > 0"))?;
                if !b.is_finite() || b <= 0.0 {
                    return Err(Error::invalid(format!("beta must be finite and > 0, got {b}")));
                }
                b
            }
            _ => 1.0,
        };
        let kz = omega / (beta * C0);
        let len = (z_bounds.1 - z_bounds.0).max(0.0);
        if len <= 0.0 {
            (0.0, 0.0, 0.0)
        } else {
            let locator = Locator::new(&disc);
            let (gl_pts, gl_wts) = gauss_legendre(128);
            let half = 0.5 * len;
            let mid = 0.5 * (z_bounds.0 + z_bounds.1);
            let mut v_acc_c = C64::ZERO;
            let mut v_dc_abs = 0.0_f64;
            for (&t, &w) in gl_pts.iter().zip(&gl_wts) {
                let s = mid + half * t;
                let probe = if is_axisym {
                    [beam_origin[0].max(0.0), s, 0.0]
                } else {
                    let mut p = beam_origin;
                    p[acc_axis_idx] = s;
                    p
                };
                if let Some((ci, xi)) = locator.locate(probe) {
                    if is_skipped[ci] {
                        continue;
                    }
                    let (ev, _, _, _) = ctx.eval_at(&disc, ci, &xi, &mut sc);
                    let e_par = if is_axisym { ev[2] } else { ev[acc_axis_idx] };
                    let ds = half * w;
                    let phase = kz * (s - z_bounds.0);
                    v_acc_c += e_par * C64::cis(phase) * C64::new(ds, 0.0);
                    v_dc_abs += e_par.abs() * ds;
                }
            }
            let v_acc = v_acc_c.abs();
            let ttf = if v_dc_abs > 1.0e-30 { (v_acc / v_dc_abs).clamp(0.0, 1.0) } else { 0.0 };
            (v_acc, ttf, len)
        }
    } else {
        (0.0, 0.0, 0.0)
    };

    Ok(IntegratedCavity {
        mode_index: sol_idx,
        freq_hz,
        omega,
        is_axisym,
        u_j,
        u_e_j,
        u_m_j,
        equipartition_err,
        warning,
        g_ohm,
        cavity_volume_m3,
        wall_area_m2,
        e_pk_v_m,
        b_pk_t,
        form_factor,
        b0_axis_label,
        v_acc_v,
        transit_time_factor,
        acc_length_m,
        cfg,
        per_boundary_area_m2,
        per_boundary_ht2_a2,
        seams,
    })
}

#[allow(clippy::type_complexity)]
fn summarize_seams(
    omega: f64,
    u_j: f64,
    q_wall_opt: Option<f64>,
    seams: Vec<SeamLossReport>,
) -> (Option<f64>, Option<f64>, Option<f64>, Option<f64>, Option<Vec<SeamLossReport>>) {
    if seams.is_empty() {
        return (None, None, None, None, None);
    }
    let p_seam_w: f64 = seams.iter().map(|s| s.p_seam_w).sum();
    let q_seam = if p_seam_w > 0.0 { omega * u_j / p_seam_w } else { f64::INFINITY };
    let q_wall = q_wall_opt;
    let q_total = q_wall.map(|qw| {
        let p_wall = if qw.is_finite() && qw > 0.0 { omega * u_j / qw } else { 0.0 };
        let p_tot = p_wall + p_seam_w;
        if p_tot > 0.0 {
            omega * u_j / p_tot
        } else {
            f64::INFINITY
        }
    });
    (Some(p_seam_w), q_wall, Some(q_seam), q_total, Some(seams))
}

/// True when `result` is an `ems` `cavity` or `axisymmetric_modes` solve with `Ex/Ey/Ez` cell fields.
pub fn cavity_analysis_applies(result: &SolveResult) -> bool {
    result.physics == "ems"
        && (result.study == "cavity" || result.study == "axisymmetric_modes")
        && result.solutions.first().is_some_and(|s| find_e_fields(s, "").is_ok())
}

/// Computes conductor wall losses with default surface resistance (`R_s = 1.0 Ohm`).
pub fn wall_loss(mesh: &Mesh, result: &SolveResult) -> Result<WallLossReport, Error> {
    wall_loss_with_params(mesh, result, &Value::Null)
}

/// Computes conductor wall losses $P_i = \frac{1}{2} R_{s,i} \oint_{\Gamma_i} |\mathbf{H}_t|^2 \, dS$ per boundary.
pub fn wall_loss_with_params(mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<WallLossReport, Error> {
    let data = integrate_cavity(mesh, result, params, false)?;
    let mut boundaries = Vec::with_capacity(data.per_boundary_ht2_a2.len());
    let mut p_total_w = 0.0_f64;

    for (&label, &ht2) in &data.per_boundary_ht2_a2 {
        let name = data.cfg.resolve_name(label);
        let rs = data.cfg.resolve_r_s(label, &name);
        let area_m2 = data.per_boundary_area_m2.get(&label).copied().unwrap_or(0.0);
        let p_loss_w = 0.5 * rs * ht2;
        p_total_w += p_loss_w;
        let q_i = if p_loss_w > 0.0 { data.omega * data.u_j / p_loss_w } else { f64::INFINITY };
        boundaries.push(BoundaryWallLoss {
            label,
            name,
            r_s_ohm: rs,
            area_m2,
            ht2_integral_a2: ht2,
            p_loss_w,
            participation: 0.0,
            q_i,
        });
    }
    if p_total_w > 0.0 {
        for b in &mut boundaries {
            b.participation = b.p_loss_w / p_total_w;
        }
    }
    let q_c = if p_total_w > 0.0 { data.omega * data.u_j / p_total_w } else { f64::INFINITY };
    let (p_seam_w, q_wall, q_seam, q_total, seams) = summarize_seams(data.omega, data.u_j, Some(q_c), data.seams);
    Ok(WallLossReport {
        mode_index: data.mode_index,
        freq_hz: data.freq_hz,
        axisymmetric: data.is_axisym,
        u_stored_j: data.u_j,
        u_e_j: data.u_e_j,
        u_m_j: data.u_m_j,
        equipartition_err: data.equipartition_err,
        p_total_w,
        q_c,
        g_ohm: data.g_ohm,
        boundaries,
        warning: data.warning,
        p_seam_w,
        q_wall,
        q_seam,
        q_total,
        seams,
    })
}

/// Computes geometry factor $G$, peak wall fields, $R/Q$, and haloscope form factor with default parameters (`beta = 1.0`, `b0_axis = "z"`).
pub fn cavity_metrics(mesh: &Mesh, result: &SolveResult) -> Result<CavityMetricsReport, Error> {
    cavity_metrics_with_params(mesh, result, &Value::Null)
}

/// Computes SRF / haloscope cavity metrics (`geometry factor G` without `R_s`, wall-restricted `e_pk_v_m`/`b_pk_t`, `v_acc_v`, `r_over_q_linac_ohm`, `r_over_q_circuit_ohm`, optional `q0`, `seams`, `equipartition_err`, `k_cc`, and `form_factor`).
pub fn cavity_metrics_with_params(
    mesh: &Mesh,
    result: &SolveResult,
    params: &Value,
) -> Result<CavityMetricsReport, Error> {
    let data = integrate_cavity(mesh, result, params, true)?;
    let k_cc = parse_k_cc(params, data.freq_hz)?;
    let beta = params.get("beta").and_then(Value::as_f64).unwrap_or(1.0);
    let q0 = if data.cfg.has_explicit_resistance() {
        let mut p_tot = 0.0_f64;
        for (&label, &ht2) in &data.per_boundary_ht2_a2 {
            let name = data.cfg.resolve_name(label);
            let rs = data.cfg.resolve_r_s(label, &name);
            p_tot += 0.5 * rs * ht2;
        }
        if p_tot > 0.0 {
            Some(data.omega * data.u_j / p_tot)
        } else {
            None
        }
    } else {
        None
    };

    let r_over_q_linac_ohm = (data.v_acc_v * data.v_acc_v) / (data.omega * data.u_j);
    let r_over_q_circuit_ohm = 0.5 * r_over_q_linac_ohm;
    let e_acc = if data.acc_length_m > 0.0 { data.v_acc_v / data.acc_length_m } else { 0.0 };
    let e_pk_over_e_acc = (e_acc > 1.0e-30).then_some(data.e_pk_v_m / e_acc);
    let b_pk_over_e_acc_t_m_v = (e_acc > 1.0e-30).then_some(data.b_pk_t / e_acc);
    let (p_seam_w, q_wall, q_seam, q_total, seams) = summarize_seams(data.omega, data.u_j, q0, data.seams);

    Ok(CavityMetricsReport {
        mode_index: data.mode_index,
        freq_hz: data.freq_hz,
        axisymmetric: data.is_axisym,
        u_j: data.u_j,
        u_e_j: data.u_e_j,
        u_m_j: data.u_m_j,
        equipartition_err: data.equipartition_err,
        g_ohm: data.g_ohm,
        q0,
        e_pk_v_m: data.e_pk_v_m,
        b_pk_t: data.b_pk_t,
        v_acc_v: data.v_acc_v,
        transit_time_factor: data.transit_time_factor,
        beta,
        r_over_q_linac_ohm,
        r_over_q_circuit_ohm,
        form_factor: data.form_factor,
        b0_axis: data.b0_axis_label,
        cavity_volume_m3: data.cavity_volume_m3,
        wall_area_m2: data.wall_area_m2,
        e_pk_over_e_acc,
        b_pk_over_e_acc_t_m_v,
        warning: data.warning,
        p_seam_w,
        q_wall,
        q_seam,
        q_total,
        seams,
        k_cc,
    })
}

/// Conductor wall-loss accounting (`Analysis` id: `"wall_loss"`).
pub struct WallLossAnalysis;

impl Analysis for WallLossAnalysis {
    fn id(&self) -> &'static str {
        "wall_loss"
    }

    fn name(&self) -> &'static str {
        "Cavity Wall Conductor Losses"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        cavity_analysis_applies(result)
    }

    fn run(&self, mesh: &Mesh, result: &SolveResult) -> Result<Value, Error> {
        serde_json::to_value(wall_loss(mesh, result)?).map_err(|e| Error::invalid(e.to_string()))
    }

    fn run_with_params(&self, mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        serde_json::to_value(wall_loss_with_params(mesh, result, params)?).map_err(|e| Error::invalid(e.to_string()))
    }
}

/// RF accelerator and haloscope cavity figures of merit (`Analysis` id: `"cavity_metrics"`).
pub struct CavityMetricsAnalysis;

impl Analysis for CavityMetricsAnalysis {
    fn id(&self) -> &'static str {
        "cavity_metrics"
    }

    fn name(&self) -> &'static str {
        "Cavity Metrics (G, R/Q, E_pk, B_pk, Form Factor)"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        cavity_analysis_applies(result)
    }

    fn run(&self, mesh: &Mesh, result: &SolveResult) -> Result<Value, Error> {
        serde_json::to_value(cavity_metrics(mesh, result)?).map_err(|e| Error::invalid(e.to_string()))
    }

    fn run_with_params(&self, mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        serde_json::to_value(cavity_metrics_with_params(mesh, result, params)?)
            .map_err(|e| Error::invalid(e.to_string()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::mesh::cells::CellMesh;
    use nyx_physics::{CellField, SolveResult};
    use serde_json::json;

    /// Bessel J_0 and J_1 via power series (`|x| < 10`, full f64 accuracy for pillbox TM010 oracle).
    fn j0_j1(x: f64) -> (f64, f64) {
        let mut j0 = 1.0_f64;
        let mut t0 = 1.0_f64;
        let mut j1 = 0.5 * x;
        let mut t1 = 0.5 * x;
        let x2_4 = 0.25 * x * x;
        for k in 1..28 {
            let kf = k as f64;
            t0 *= -x2_4 / (kf * kf);
            j0 += t0;
            t1 *= -x2_4 / (kf * (kf + 1.0));
            j1 += t1;
        }
        (j0, j1)
    }

    fn rect_pillbox_meridian_mesh(r_rad: f64, d_len: f64, nr: usize, nz: usize) -> (Mesh, Vec<f64>, Vec<u32>) {
        let mut points = Vec::with_capacity((nr + 1) * (nz + 1) * 2);
        for iz in 0..=nz {
            let z = d_len * (iz as f64) / (nz as f64);
            for ir in 0..=nr {
                let r = r_rad * (ir as f64) / (nr as f64);
                points.push(r);
                points.push(z);
            }
        }
        let idx = |ir: usize, iz: usize| -> u32 { (iz * (nr + 1) + ir) as u32 };
        let mut cells = Vec::new();
        for iz in 0..nz {
            for ir in 0..nr {
                let v00 = idx(ir, iz);
                let v10 = idx(ir + 1, iz);
                let v01 = idx(ir, iz + 1);
                let v11 = idx(ir + 1, iz + 1);
                cells.extend_from_slice(&[v00, v10, v11, v00, v11, v01]);
            }
        }
        let domain = vec![1; cells.len() / 3];
        let mut facets = Vec::new();
        let mut facet_labels = Vec::new();
        // Label 1: bottom endcap z=0; Label 2: top endcap z=d; Label 3: cylindrical outer wall r=R; Label 4: axis r=0
        for ir in 0..nr {
            facets.extend_from_slice(&[idx(ir, 0), idx(ir + 1, 0)]);
            facet_labels.push(1);
            facets.extend_from_slice(&[idx(ir + 1, nz), idx(ir, nz)]);
            facet_labels.push(2);
        }
        for iz in 0..nz {
            facets.extend_from_slice(&[idx(nr, iz), idx(nr, iz + 1)]);
            facet_labels.push(3);
            facets.extend_from_slice(&[idx(0, iz + 1), idx(0, iz)]);
            facet_labels.push(4);
        }
        let mesh = Mesh::new(2, points.clone(), cells.clone(), domain, facets, facet_labels);
        (mesh, points, cells)
    }

    #[test]
    fn axisym_tm010_pillbox_matches_closed_form_g_wall_loss_v_acc_and_haloscope_c() {
        let r_rad = 0.05_f64;
        let d_len = 0.04_f64;
        let x01 = 2.404_825_557_695_773_f64;
        let f_hz = x01 * C0 / (2.0 * PI * r_rad);
        let omega = 2.0 * PI * f_hz;
        let e0 = 1.0_f64;
        let rs_cap = 0.02_f64;
        let rs_barrel = 0.05_f64;

        let (mesh, pts, tris) = rect_pillbox_meridian_mesh(r_rad, d_len, 48, 8);
        let n_cells = tris.len() / 3;
        let mut ez_re = vec![0.0_f64; n_cells * 3];
        let zeros = vec![0.0_f64; n_cells * 3];
        for ci in 0..n_cells {
            for a in 0..3 {
                let vi = tris[ci * 3 + a] as usize;
                let r = pts[vi * 2];
                let (j0, _) = j0_j1(x01 * r / r_rad);
                ez_re[ci * 3 + a] = e0 * j0;
            }
        }
        let sol = Solution {
            label: "TM010".into(),
            fields: Vec::new(),
            cell_fields: vec![
                CellField {
                    name: "Ex".into(),
                    unit: "V/m".into(),
                    nloc: 3,
                    re: zeros.clone(),
                    im: Vec::new(),
                    sample_order: Some(1),
                },
                CellField {
                    name: "Ey".into(),
                    unit: "V/m".into(),
                    nloc: 3,
                    re: zeros,
                    im: Vec::new(),
                    sample_order: Some(1),
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc: 3,
                    re: ez_re,
                    im: Vec::new(),
                    sample_order: Some(1),
                },
            ],
            value: Some(f_hz),
            eigenvalue: Some([f_hz, 0.0]),
        };
        let res = SolveResult {
            physics: "ems".into(),
            study: "axisymmetric_modes".into(),
            order: 1,
            dim: 2,
            solutions: vec![sol],
            scalars: vec![("azimuthal_order".into(), nyx_physics::Scalar::Num(0.0))],
            ..Default::default()
        };

        assert!(WallLossAnalysis.applies_to(&res));
        assert!(CavityMetricsAnalysis.applies_to(&res));

        let wl = wall_loss_with_params(
            &mesh,
            &res,
            &json!({
                "boundaries": {
                    "1": { "name": "bottom_cap", "r_s_ohm": rs_cap },
                    "2": { "name": "top_cap", "r_s_ohm": rs_cap },
                    "3": { "name": "barrel", "r_s_ohm": rs_barrel }
                }
            }),
        )
        .unwrap();

        let eta0 = (MU0 / EPS0).sqrt();
        let (_, j1_x01) = j0_j1(x01);
        let u_exact = 0.5 * PI * EPS0 * e0 * e0 * r_rad * r_rad * d_len * j1_x01 * j1_x01;
        let g_exact = eta0 * x01 * d_len / (2.0 * (r_rad + d_len));
        // Endcap contribution each: pi R^2 (E0/eta0)^2 J1^2; barrel: 2 pi R d (E0/eta0)^2 J1^2
        let ht2_cap_exact = PI * r_rad * r_rad * (e0 / eta0).powi(2) * j1_x01 * j1_x01;
        let ht2_barrel_exact = 2.0 * PI * r_rad * d_len * (e0 / eta0).powi(2) * j1_x01 * j1_x01;
        let p_tot_exact = 0.5 * (2.0 * rs_cap * ht2_cap_exact + rs_barrel * ht2_barrel_exact);
        let q_exact = omega * u_exact / p_tot_exact;

        assert!((wl.u_stored_j - u_exact).abs() / u_exact < 0.015, "U={} vs exact={}", wl.u_stored_j, u_exact);
        assert!((wl.g_ohm - g_exact).abs() / g_exact < 0.02, "G={} vs exact={}", wl.g_ohm, g_exact);
        assert!((wl.q_c - q_exact).abs() / q_exact < 0.02, "Q_c={} vs exact={}", wl.q_c, q_exact);
        let sum_part: f64 = wl.boundaries.iter().map(|b| b.participation).sum();
        assert!((sum_part - 1.0).abs() < 1.0e-12);
        let sum_inv_q: f64 = wl.boundaries.iter().map(|b| 1.0 / b.q_i).sum();
        assert!((sum_inv_q - 1.0 / wl.q_c).abs() * wl.q_c < 1.0e-12);

        // Cavity metrics: G must NOT depend on r_s_ohm!
        let m_no_rs = cavity_metrics(&mesh, &res).unwrap();
        let m_with_rs = cavity_metrics_with_params(&mesh, &res, &json!({ "r_s_ohm": 0.025, "beta": 1.0 })).unwrap();
        assert!(m_no_rs.q0.is_none());
        assert!((m_no_rs.g_ohm - m_with_rs.g_ohm).abs() < 1.0e-12);
        // Note: on a discrete P1 nodal-sampled mesh, U_e != U_m at O(h^2), whereas Q_0 uses U_e + U_m and G uses 4*U_m
        assert!((m_with_rs.q0.unwrap() - m_with_rs.g_ohm / 0.025).abs() / m_with_rs.q0.unwrap() < 5.0e-3);
        let wl_uniform = wall_loss_with_params(&mesh, &res, &json!({ "r_s_ohm": 0.025 })).unwrap();
        assert!((wl_uniform.q_c - m_with_rs.q0.unwrap()).abs() / wl_uniform.q_c < 1.0e-12);

        // Verify V_acc, R/Q, E_pk, B_pk, haloscope C_010 = 4 / x01^2
        let theta = omega * d_len / C0;
        let t_exact = (0.5 * theta).sin() / (0.5 * theta);
        let v_acc_exact = e0 * d_len * t_exact.abs();
        let r_q_linac_exact = v_acc_exact * v_acc_exact / (omega * u_exact);
        let c_010_exact = 4.0 / (x01 * x01);
        let b_pk_exact = 0.581865224 * e0 / C0; // max J1(u) * E0 / c0

        assert!((m_no_rs.e_pk_v_m - e0).abs() < 1.0e-6);
        assert!((m_no_rs.b_pk_t - b_pk_exact).abs() / b_pk_exact < 0.03, "B_pk={} vs {}", m_no_rs.b_pk_t, b_pk_exact);
        assert!((m_no_rs.v_acc_v - v_acc_exact).abs() / v_acc_exact < 1.0e-4);
        assert!((m_no_rs.transit_time_factor - t_exact.abs()).abs() < 1.0e-4);
        assert!((m_no_rs.r_over_q_linac_ohm - r_q_linac_exact).abs() / r_q_linac_exact < 0.02);
        assert!((m_no_rs.r_over_q_circuit_ohm - 0.5 * m_no_rs.r_over_q_linac_ohm).abs() < 1.0e-12);
        assert!((m_no_rs.form_factor - c_010_exact).abs() / c_010_exact < 0.015);
    }

    #[test]
    fn wall_restricted_e_pk_ignores_strictly_interior_field_peak_in_3d() {
        // 3D hex mesh `[0, 0.1]^3`: E_z has a bubble `x(0.1-x) y(0.1-y) z(0.1-z)` vanishing on ALL 6 walls,
        // while interior maximum at (0.05, 0.05, 0.05) is huge, PLUS small nonzero E_y = 2 V/m sin(pi x/0.1) on y walls.
        // Wait: to test boundary-only restriction, put 2x2x2 hex cells so vertices exist on (0.05,0.05,0.05) (interior) vs boundary.
        let n = 2usize;
        let l = 0.1_f64;
        let mut cm = CellMesh::<3>::new();
        for iz in 0..=n {
            for iy in 0..=n {
                for ix in 0..=n {
                    cm.points.push([
                        l * (ix as f64) / (n as f64),
                        l * (iy as f64) / (n as f64),
                        l * (iz as f64) / (n as f64),
                    ]);
                }
            }
        }
        let v = |ix: usize, iy: usize, iz: usize| -> u32 { ((iz * (n + 1) + iy) * (n + 1) + ix) as u32 };
        let mut hexes = Vec::new();
        for iz in 0..n {
            for iy in 0..n {
                for ix in 0..n {
                    let h = [
                        v(ix, iy, iz),
                        v(ix + 1, iy, iz),
                        v(ix + 1, iy + 1, iz),
                        v(ix, iy + 1, iz),
                        v(ix, iy, iz + 1),
                        v(ix + 1, iy, iz + 1),
                        v(ix + 1, iy + 1, iz + 1),
                        v(ix, iy + 1, iz + 1),
                    ];
                    cm.push_cell(CellType::Hex, &h, 1);
                    hexes.push(h);
                }
            }
        }
        let nc = hexes.len();
        let ex = vec![0.0_f64; nc * 8];
        let ey = vec![3.0_f64; nc * 8];
        let mut ez = vec![0.0_f64; nc * 8];
        let mut hz = vec![0.0_f64; nc * 8];
        for (ci, h) in hexes.iter().enumerate() {
            for (a, &vi) in h.iter().enumerate() {
                let p = cm.points[vi as usize];
                let (x, y, z) = (p[0], p[1], p[2]);
                let interior = ((x / l) * (1.0 - x / l) * (y / l) * (1.0 - y / l) * (z / l) * (1.0 - z / l)) * 64.0;
                // Strictly zero on ALL exterior boundaries, = 100 V/m at center (0.05, 0.05, 0.05)
                ez[ci * 8 + a] = 100.0 * interior;
                // Put H_z = 5 A/m on exterior faces, = 50 A/m at interior node (0.05, 0.05, 0.05)
                hz[ci * 8 + a] = 5.0 + 45.0 * interior;
            }
        }
        let mesh = Mesh::D3(cm);
        let sol = Solution {
            label: "mode1".into(),
            fields: Vec::new(),
            cell_fields: vec![
                CellField {
                    name: "Ex".into(),
                    unit: "V/m".into(),
                    nloc: 8,
                    re: ex,
                    im: Vec::new(),
                    sample_order: Some(1),
                },
                CellField {
                    name: "Ey".into(),
                    unit: "V/m".into(),
                    nloc: 8,
                    re: ey,
                    im: Vec::new(),
                    sample_order: Some(1),
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc: 8,
                    re: ez,
                    im: Vec::new(),
                    sample_order: Some(1),
                },
                CellField {
                    name: "Hx".into(),
                    unit: "A/m".into(),
                    nloc: 8,
                    re: vec![0.0; nc * 8],
                    im: Vec::new(),
                    sample_order: Some(1),
                },
                CellField {
                    name: "Hy".into(),
                    unit: "A/m".into(),
                    nloc: 8,
                    re: vec![0.0; nc * 8],
                    im: Vec::new(),
                    sample_order: Some(1),
                },
                CellField {
                    name: "Hz".into(),
                    unit: "A/m".into(),
                    nloc: 8,
                    re: hz,
                    im: Vec::new(),
                    sample_order: Some(1),
                },
            ],
            value: Some(2.0e9),
            eigenvalue: Some([2.0e9, 0.0]),
        };
        let res = SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            order: 1,
            dim: 3,
            solutions: vec![sol],
            ..Default::default()
        };
        let rep = cavity_metrics(&mesh, &res).unwrap();
        assert!(
            (rep.e_pk_v_m - 3.0).abs() < 1.0e-12,
            "wall E_pk must exclude interior peak 100 V/m, got {}",
            rep.e_pk_v_m
        );
        assert!(
            (rep.b_pk_t - MU0 * 5.0).abs() < 1.0e-15,
            "wall B_pk must exclude interior peak 50 A/m, got {}",
            rep.b_pk_t
        );
    }

    #[test]
    fn cavity_seam_loss_equipartition_warning_and_k_cc_match_closed_form() {
        let r_rad = 0.05_f64;
        let d_len = 0.04_f64;
        let x01 = 2.404_825_557_695_773_f64;
        let f_hz = x01 * C0 / (2.0 * PI * r_rad);
        let omega = 2.0 * PI * f_hz;
        let e0 = 1.0_f64;
        let eta0 = (MU0 / EPS0).sqrt();

        let (mesh, pts, tris) = rect_pillbox_meridian_mesh(r_rad, d_len, 48, 8);
        let n_cells = tris.len() / 3;
        let mut ez_re = vec![0.0_f64; n_cells * 3];
        let zeros = vec![0.0_f64; n_cells * 3];
        for ci in 0..n_cells {
            for a in 0..3 {
                let vi = tris[ci * 3 + a] as usize;
                let r = pts[vi * 2];
                let (j0, _) = j0_j1(x01 * r / r_rad);
                ez_re[ci * 3 + a] = e0 * j0;
            }
        }
        let sol = Solution {
            label: "TM010".into(),
            fields: Vec::new(),
            cell_fields: vec![
                CellField {
                    name: "Ex".into(),
                    unit: "V/m".into(),
                    nloc: 3,
                    re: zeros.clone(),
                    im: zeros.clone(),
                    sample_order: Some(1),
                },
                CellField {
                    name: "Ey".into(),
                    unit: "V/m".into(),
                    nloc: 3,
                    re: zeros.clone(),
                    im: zeros.clone(),
                    sample_order: Some(1),
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc: 3,
                    re: ez_re.clone(),
                    im: zeros.clone(),
                    sample_order: Some(1),
                },
            ],
            value: Some(f_hz),
            eigenvalue: Some([f_hz, 0.0]),
        };
        let res = SolveResult {
            physics: "ems".into(),
            study: "axisymmetric_modes".into(),
            order: 1,
            dim: 2,
            solutions: vec![sol],
            scalars: vec![("azimuthal_order".into(), nyx_physics::Scalar::Num(0.0))],
            ..Default::default()
        };

        // 1. Equipartition is accurate on converged TM010 pillbox, and k_cc matches 2*(f_hi-f_lo)/(f_hi+f_lo).
        let g_seam = 1.0e5_f64; // S/m (Reagor 2013/2016)
        let r_s = 1.0e-3_f64;
        let f_comp = 1.04 * f_hz;
        let rep = cavity_metrics_with_params(
            &mesh,
            &res,
            &json!({
                "r_s_ohm": r_s,
                "boundary_names": { "top_cap": 2 },
                "seams": [{ "name": "endcap_seam", "boundary": "top_cap", "g_seam_s_per_m": g_seam }],
                "f_companion_hz": f_comp,
            }),
        )
        .unwrap();
        assert!(rep.equipartition_err < 0.01, "expected small equipartition err, got {}", rep.equipartition_err);
        assert!(rep.warning.is_none(), "unexpected warning: {:?}", rep.warning);
        let k_cc_expected = 2.0 * (f_comp - f_hz) / (f_comp + f_hz);
        assert!((rep.k_cc.unwrap() - k_cc_expected).abs() < 1e-12);

        // Analytical seam loss at r = R? Note top_cap is r in [0, R], arc2d = R, int |H|^2 dS / R = 2*pi* (1/R) * int r (E0/eta0)^2 J1^2 dr:
        // Wait: test point-seam at (R, d/2) where |H_t| = (E0/eta0)*J1(x01) and circumference L = 2*pi*R!
        let rep_pt = cavity_metrics_with_params(
            &mesh,
            &res,
            &json!({
                "r_s_ohm": r_s,
                "seams": [{ "name": "barrel_ring", "point": [0.99 * r_rad, 0.5 * d_len], "g_seam_s_per_m": g_seam, "length_m": 2.0 * PI * r_rad }],
                "passband_modes": [0.98 * f_hz, f_hz, 1.04 * f_hz],
            }),
        )
        .unwrap();
        let (_, j1_x01) = j0_j1(x01);
        let ht2_approx = (e0 * j1_x01 / eta0).powi(2);
        let ht2_line_exact = ht2_approx * 2.0 * PI * r_rad;
        let p_seam_exact = 0.5 * ht2_line_exact / g_seam;
        assert!((rep_pt.p_seam_w.unwrap() - p_seam_exact).abs() / p_seam_exact < 0.05);
        let qw = rep_pt.q_wall.unwrap();
        let qs = rep_pt.q_seam.unwrap();
        let qt = rep_pt.q_total.unwrap();
        assert!(((1.0 / qw + 1.0 / qs) - 1.0 / qt).abs() * qt < 1e-12);
        let k_cc_pb = 2.0 * (1.04 - 0.98) / (1.04 + 0.98);
        assert!((rep_pt.k_cc.unwrap() - k_cc_pb).abs() < 1e-12);
        assert!(rep.seams.as_ref().unwrap()[0].y_seam_per_ohm_m > 0.0);

        // 2. Artificially halve H -> U_m drops 4x -> equipartition_err > 2% triggers "h_boundary_underresolved".
        let (_, j1_pts) = {
            let mut hx = vec![0.0; n_cells * 3];
            let mut hy = vec![0.0; n_cells * 3];
            for ci in 0..n_cells {
                for a in 0..3 {
                    let vi = tris[ci * 3 + a] as usize;
                    let r = pts[vi * 2];
                    let (_, j1) = j0_j1(x01 * r / r_rad);
                    hy[ci * 3 + a] = 0.5 * (e0 / eta0) * j1;
                    hx[ci * 3 + a] = 0.0;
                }
            }
            (hx, hy)
        };
        let sol_bad_h = Solution {
            label: "TM010_bad_h".into(),
            fields: Vec::new(),
            cell_fields: vec![
                CellField {
                    name: "Ex".into(),
                    unit: "V/m".into(),
                    nloc: 3,
                    re: zeros.clone(),
                    im: zeros.clone(),
                    sample_order: Some(1),
                },
                CellField {
                    name: "Ey".into(),
                    unit: "V/m".into(),
                    nloc: 3,
                    re: zeros.clone(),
                    im: zeros.clone(),
                    sample_order: Some(1),
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc: 3,
                    re: ez_re,
                    im: zeros.clone(),
                    sample_order: Some(1),
                },
                CellField {
                    name: "Hx".into(),
                    unit: "A/m".into(),
                    nloc: 3,
                    re: zeros.clone(),
                    im: zeros.clone(),
                    sample_order: Some(1),
                },
                CellField {
                    name: "Hy".into(),
                    unit: "A/m".into(),
                    nloc: 3,
                    re: zeros.clone(),
                    im: j1_pts,
                    sample_order: Some(1),
                },
                CellField {
                    name: "Hz".into(),
                    unit: "A/m".into(),
                    nloc: 3,
                    re: zeros.clone(),
                    im: zeros,
                    sample_order: Some(1),
                },
            ],
            value: Some(f_hz),
            eigenvalue: Some([f_hz, 0.0]),
        };
        let mut res_bad = res;
        res_bad.solutions = vec![sol_bad_h];
        let rep_bad = cavity_metrics(&mesh, &res_bad).unwrap();
        assert!(rep_bad.equipartition_err > 0.5);
        assert!(
            rep_bad.warning.as_deref().unwrap_or("").contains("h_boundary_underresolved"),
            "expected h_boundary_underresolved warning, got {:?}",
            rep_bad.warning
        );
        // Verify u_e_j + u_m_j == u_j invariant:
        assert!((rep_bad.u_e_j + rep_bad.u_m_j - rep_bad.u_j).abs() < 1e-18);
        let wl_bad = wall_loss(&mesh, &res_bad).unwrap();
        assert!(wl_bad.warning.as_deref().unwrap_or("").contains("h_boundary_underresolved"));
        // Avoid unused omega warning:
        assert!((omega - 2.0 * PI * f_hz).abs() < 1e-6);
    }
}
