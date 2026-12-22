// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Dielectric two-level-system (TLS) surface participation analysis (`TlsParticipationAnalysis`, Milestone 4.4).
//!
//! Computes the metal–air (`p_ma`), metal–substrate (`p_ms`), and substrate–air (`p_sa`) dielectric loss
//! participation ratios, total effective loss tangent `loss_tan_total`, and TLS-limited quality factor `q_tls`:
//! - **2D (`dim == 2`)**: Integrates the bulk electric energy `U_elec` with the 6-point degree-4 Dunavant rule
//!   (`quad_rule(2, 4)`) and P1/P2 `shape` functions, and evaluates exact boundary line integrals (`facet_rule(1)`)
//!   on the **vacuum-side** triangle for `MA` and `SA` and the **substrate-side** triangle for `MS`. Also supports
//!   explicit meshed finite-thickness oxide layers (`t_ox = 2 nm`) when present as thin dielectric domains.
//! - **3D (`dim == 3`, Matched Asymptotic Edge-Tube Regularization + Flat AABB BVH)**: Detects the 1D singular
//!   perimeter `\partial\Gamma_{SC}` of interior zero-thickness superconducting sheets, indexes all perimeter
//!   segments in a deterministic flat 3D AABB bounding-volume hierarchy (`SegmentBvh3`) for `O(log N_seg)` distance
//!   queries, integrates exterior `MA`, `MS`, and `SA` surface facets outside distance `R_0` (`edge_cutoff`),
//!   extracts the convergent perimeter singularity intensity `I_edge = \oint |A(s)|^2 ds` from the 3D electric
//!   energy inside `r(x, \partial\Gamma_{SC}) < R_0`, and adds matched asymptotic finite-thickness (`d > 0`) and
//!   optional substrate-trenching (`trench_depth_m >= 0`) corner contributions.

use crate::epr::EPS0;
use crate::Analysis;
use femcore::fem::quad_rule;
use femcore::fem_mixed::{
    facet_lagrange_shape, facet_rule_mixed, facet_vertices_to_cell_ref, gauss_legendre_1d, lagrange_shape,
    lagrange_shape_into, quad_rules_mixed_table, IsoparametricCell, LagrangeSpace,
};
use femcore::linalg::scalar::{Scalar, C64};
use femcore::mesh::cells::CellType;
use femcore::mesh::mixed::{
    cell_local_edges, cell_local_quad_faces, cell_local_tri_faces, FacetType, MixedDiscretisation,
};
use nyx_physics::{CellField, Error, Mesh, Solution, SolveResult, TlsMeta};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::f64::consts::PI;

/// Result of an opt-in edge-tube cutoff `R_0` plateau check over `{0.75 R_0, R_0, 1.25 R_0}` (reusing the solved field).
#[derive(Clone, Debug, PartialEq)]
pub struct R0PlateauCheck {
    pub applicable: bool,
    pub r0_values_m: Vec<f64>,
    pub p_total_values: Vec<f64>,
    pub q_tls_values: Vec<f64>,
    pub max_rel_spread: f64,
    pub is_plateau_stable: bool,
}

impl R0PlateauCheck {
    pub fn to_json(&self) -> Value {
        json!({
            "applicable": self.applicable,
            "r0_values_m": self.r0_values_m,
            "p_total_values": self.p_total_values,
            "q_tls_values": self.q_tls_values,
            "max_rel_spread": self.max_rel_spread,
            "is_plateau_stable": self.is_plateau_stable,
        })
    }
}

/// Cumulative dielectric TLS participation within distance `<= radius_m` from `distance_profile.origin`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TlsDistanceBin {
    pub radius_m: f64,
    pub p_ma: f64,
    pub p_ms: f64,
    pub p_sa: f64,
    pub p_total: f64,
}

/// Typed output of [`tls_participation`] and [`tls_participation_with_params`].
#[derive(Clone, Debug, PartialEq)]
pub struct TlsReport {
    pub solution: usize,
    pub u_elec_j: f64,
    pub p_ma: f64,
    pub p_ms: f64,
    pub p_sa: f64,
    pub p_total: f64,
    pub loss_tan_total: f64,
    pub q_tls: f64,
    pub edge_cutoff_m: f64,
    pub r0_m: f64,
    pub h_edge_mean_m: f64,
    pub i_edge: f64,
    pub p_ma_interior: f64,
    pub p_ms_interior: f64,
    pub p_sa_interior: f64,
    pub p_ma_edge: f64,
    pub p_ms_edge: f64,
    pub p_sa_edge: f64,
    pub p_sa_top: f64,
    pub p_sa_wall: f64,
    pub p_sa_floor: f64,
    pub convergence_check: Value,
    pub r0_plateau_check: Option<R0PlateauCheck>,
    pub distance_profile: Option<Vec<TlsDistanceBin>>,
}

impl TlsReport {
    pub fn to_json(&self) -> Value {
        let underresolved =
            self.convergence_check.get("edge_singularity_underresolved").and_then(Value::as_bool).unwrap_or(false);
        let mut out = json!({
            "solution": self.solution,
            "u_elec_J": self.u_elec_j,
            "p_ma": self.p_ma,
            "p_ms": self.p_ms,
            "p_sa": self.p_sa,
            "p_total": self.p_total,
            "loss_tan_total": self.loss_tan_total,
            "q_tls": self.q_tls,
            "edge_cutoff_m": self.edge_cutoff_m,
            "r0_m": self.r0_m,
            "h_edge_mean_m": self.h_edge_mean_m,
            "i_edge": self.i_edge,
            "p_ma_interior": self.p_ma_interior,
            "p_ms_interior": self.p_ms_interior,
            "p_sa_interior": self.p_sa_interior,
            "p_ma_edge": self.p_ma_edge,
            "p_ms_edge": self.p_ms_edge,
            "p_sa_edge": self.p_sa_edge,
            "p_sa_top": self.p_sa_top,
            "p_sa_wall": self.p_sa_wall,
            "p_sa_floor": self.p_sa_floor,
            "edge_singularity_underresolved": underresolved,
            "convergence_check": self.convergence_check,
        });
        if let Some(w) = self.convergence_check.get("warning").and_then(Value::as_str) {
            out["warning"] = json!(w);
        }
        if let Some(ref plateau) = self.r0_plateau_check {
            out["r0_plateau_check"] = plateau.to_json();
        }
        if let Some(ref bins) = self.distance_profile {
            out["distance_profile"] = json!(bins);
        }
        out
    }
}

/// Per-mode dielectric TLS surface participation and lifetime evaluated via quasi-electrostatic modal field
/// superposition (`E_m(x) = \sum_i V_{m,i} E^(i)(x)`) on an electrostatic mesh (`FR-32`).
#[derive(Clone, Debug, PartialEq)]
pub struct QuasiElectrostaticTlsMode {
    pub mode: usize,
    pub freq_hz: f64,
    pub terminal_voltages_v: Vec<f64>,
    pub report: TlsReport,
    pub t1_tls_s: f64,
}

impl QuasiElectrostaticTlsMode {
    pub fn to_json(&self) -> Value {
        let mut out = self.report.to_json();
        if let Some(obj) = out.as_object_mut() {
            obj.insert("mode".into(), json!(self.mode));
            obj.insert("freq_Hz".into(), json!(self.freq_hz));
            obj.insert("terminal_voltages_V".into(), json!(self.terminal_voltages_v));
            obj.insert("t1_tls_s".into(), json!(self.t1_tls_s));
            obj.insert("T1_TLS_s".into(), json!(self.t1_tls_s));
        }
        out
    }
}

/// Distance reference for [`DistanceProfileSpec`] (`FR-S7-2`).
#[derive(Clone, Debug)]
pub(crate) enum DistanceOrigin {
    Point([f64; 3]),
    Region(Vec<i32>),
    Boundary(Vec<i32>),
}

/// Radial distance-binning configuration (`distance_profile`).
#[derive(Clone, Debug)]
pub(crate) struct DistanceProfileSpec {
    pub(crate) origin: DistanceOrigin,
    pub(crate) radii_m: Vec<f64>,
}

/// Explicit volumetric interface layer label/name mapping (`tagged_layers`).
#[derive(Clone, Debug)]
pub(crate) struct TaggedLayersSpec {
    pub(crate) ma_labels: BTreeSet<i32>,
    pub(crate) ms_labels: BTreeSet<i32>,
    pub(crate) sa_labels: BTreeSet<i32>,
    pub(crate) eps_overrides: BTreeMap<i32, f64>,
}

/// Interface kind classification for boundary/region TLS overrides.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum IfaceKind {
    Ma,
    Ms,
    Sa,
}

/// Geometric SA surface zone classification (planar wafer top, etched trench wall, or recessed trench floor).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum SaZone {
    Top,
    Wall,
    Floor,
}

/// Per-boundary or per-region interface property overrides (`t_m`, `eps_r`, `tan_delta`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct InterfaceOverride {
    pub(crate) t_m: Option<f64>,
    pub(crate) eps_r: Option<f64>,
    pub(crate) tan_delta: Option<f64>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct OverrideAccum {
    pub(crate) ext_eps2_en2: f64,
    pub(crate) ext_epar2: f64,
    pub(crate) col_eps2_en2: f64,
    pub(crate) col_epar2: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct TlsOverrideBucket {
    pub(crate) kind: IfaceKind,
    pub(crate) sa_zone: Option<SaZone>,
    pub(crate) ov: InterfaceOverride,
    pub(crate) total: OverrideAccum,
}

/// Parameters for [`tls_participation_with_params`].
#[derive(Clone, Debug)]
pub(crate) struct TlsParams {
    pub(crate) solution: usize,
    pub(crate) t_ma: f64,
    pub(crate) t_ms: f64,
    pub(crate) t_sa: f64,
    pub(crate) eps_ma: f64,
    pub(crate) eps_ms: f64,
    pub(crate) eps_sa: f64,
    pub(crate) tan_delta_ma: f64,
    pub(crate) tan_delta_ms: f64,
    pub(crate) tan_delta_sa: f64,
    pub(crate) d: Option<f64>,
    pub(crate) edge_cutoff: Option<f64>,
    pub(crate) trench_depth_m: Option<f64>,
    pub(crate) check_r0_plateau: bool,
    pub(crate) distance_profile: Option<DistanceProfileSpec>,
    pub(crate) tagged_layers: Option<TaggedLayersSpec>,
    pub(crate) boundary_overrides: BTreeMap<i32, InterfaceOverride>,
    pub(crate) region_overrides: BTreeMap<i32, InterfaceOverride>,
    pub(crate) sa_zone_overrides: BTreeMap<SaZone, InterfaceOverride>,
}

impl TlsParams {
    #[inline]
    pub(crate) fn has_overrides(&self) -> bool {
        !self.boundary_overrides.is_empty() || !self.region_overrides.is_empty() || !self.sa_zone_overrides.is_empty()
    }

    #[inline]
    pub(crate) fn iface_defaults(&self, kind: IfaceKind) -> (f64, f64, f64) {
        match kind {
            IfaceKind::Ma => (self.t_ma, self.eps_ma, self.tan_delta_ma),
            IfaceKind::Ms => (self.t_ms, self.eps_ms, self.tan_delta_ms),
            IfaceKind::Sa => (self.t_sa, self.eps_sa, self.tan_delta_sa),
        }
    }

    #[inline]
    pub(crate) fn resolve_facet_override(
        &self,
        kind: IfaceKind,
        sa_zone: Option<SaZone>,
        boundary_labels: &[i32],
        region_labels: &[i32],
    ) -> Option<InterfaceOverride> {
        if !self.has_overrides() {
            return None;
        }
        for lab in boundary_labels {
            if let Some(&ov) = self.boundary_overrides.get(lab) {
                return Some(ov);
            }
        }
        for reg in region_labels {
            if let Some(&ov) = self.region_overrides.get(reg) {
                return Some(ov);
            }
        }
        if kind == IfaceKind::Sa {
            if let Some(zone) = sa_zone {
                if let Some(&ov) = self.sa_zone_overrides.get(&zone) {
                    return Some(ov);
                }
            }
        }
        None
    }

    #[inline]
    pub(crate) fn eval_override_terms(
        &self,
        kind: IfaceKind,
        ov: &InterfaceOverride,
        eps2_en2: f64,
        epar2: f64,
        c_e: f64,
        u_elec_j: f64,
    ) -> (f64, f64, f64) {
        let (t_def, eps_def, td_def) = self.iface_defaults(kind);
        let t = ov.t_m.unwrap_or(t_def);
        let eps = ov.eps_r.unwrap_or(eps_def).max(1e-12);
        let td = ov.tan_delta.unwrap_or(td_def);
        let u = c_e * EPS0 * t * (eps2_en2 / eps + eps * epar2);
        let part = u / u_elec_j;
        (part, part * td, u)
    }
}

impl TlsParams {
    pub(crate) fn from_json(params: &Value, meta: &TlsMeta) -> Result<Self, Error> {
        let ifaces = meta.interfaces.as_ref();
        let def_t_ma = ifaces.and_then(|i| i.ma.as_ref()).map_or(2.0e-9, |s| s.thickness_m);
        let def_eps_ma = ifaces.and_then(|i| i.ma.as_ref()).map_or(10.0, |s| s.eps_r);
        let def_td_ma = ifaces.and_then(|i| i.ma.as_ref()).map_or(1.0e-3, |s| s.tan_delta);

        let def_t_ms = ifaces.and_then(|i| i.ms.as_ref()).map_or(2.0e-9, |s| s.thickness_m);
        let def_eps_ms = ifaces.and_then(|i| i.ms.as_ref()).map_or(11.45, |s| s.eps_r);
        let def_td_ms = ifaces.and_then(|i| i.ms.as_ref()).map_or(1.0e-3, |s| s.tan_delta);

        let def_t_sa = ifaces.and_then(|i| i.sa.as_ref()).map_or(2.0e-9, |s| s.thickness_m);
        let def_eps_sa = ifaces.and_then(|i| i.sa.as_ref()).map_or(10.0, |s| s.eps_r);
        let def_td_sa = ifaces.and_then(|i| i.sa.as_ref()).map_or(1.0e-3, |s| s.tan_delta);

        let num = |k: &str, def: f64| -> Result<f64, Error> {
            match params.get(k) {
                None | Some(Value::Null) => Ok(def),
                Some(v) => v
                    .as_f64()
                    .filter(|x| x.is_finite() && *x >= 0.0)
                    .ok_or_else(|| Error::invalid(format!("parameter '{k}' must be a non-negative finite number"))),
            }
        };
        let solution = match params.get("solution") {
            None | Some(Value::Null) => 0,
            Some(v) => {
                v.as_u64().ok_or_else(|| Error::invalid("parameter 'solution' must be a non-negative integer"))?
                    as usize
            }
        };
        let d = match params.get("d") {
            None | Some(Value::Null) => None,
            Some(v) => Some(
                v.as_f64()
                    .filter(|x| x.is_finite() && *x > 0.0)
                    .ok_or_else(|| Error::invalid("parameter 'd' must be a positive film thickness in m"))?,
            ),
        };
        let edge_cutoff = match params.get("edge_cutoff") {
            None | Some(Value::Null) => None,
            Some(v) => Some(
                v.as_f64()
                    .filter(|x| x.is_finite() && *x > 0.0)
                    .ok_or_else(|| Error::invalid("parameter 'edge_cutoff' must be a positive radius in m"))?,
            ),
        };
        let trench_depth_m = match params.get("trench_depth_m") {
            None | Some(Value::Null) => None,
            Some(v) => Some(
                v.as_f64()
                    .filter(|x| x.is_finite() && *x >= 0.0)
                    .ok_or_else(|| Error::invalid("parameter 'trench_depth_m' must be a non-negative depth in m"))?,
            ),
        };
        let check_r0_plateau = match params.get("check_r0_plateau") {
            None | Some(Value::Null) => false,
            Some(v) => v.as_bool().ok_or_else(|| Error::invalid("parameter 'check_r0_plateau' must be a boolean"))?,
        };
        let distance_profile = parse_distance_profile_param(params)?;
        let tagged_layers = parse_tagged_layers_param(params)?;
        let (boundary_overrides, region_overrides, sa_zone_overrides) = parse_tls_overrides_param(params, meta)?;
        Ok(Self {
            solution,
            t_ma: num("t_ma", def_t_ma)?,
            t_ms: num("t_ms", def_t_ms)?,
            t_sa: num("t_sa", def_t_sa)?,
            eps_ma: num("eps_ma", def_eps_ma)?.max(1e-12),
            eps_ms: num("eps_ms", def_eps_ms)?.max(1e-12),
            eps_sa: num("eps_sa", def_eps_sa)?.max(1e-12),
            tan_delta_ma: num("tan_delta_ma", def_td_ma)?,
            tan_delta_ms: num("tan_delta_ms", def_td_ms)?,
            tan_delta_sa: num("tan_delta_sa", def_td_sa)?,
            d,
            edge_cutoff,
            trench_depth_m,
            check_r0_plateau,
            distance_profile,
            tagged_layers,
            boundary_overrides,
            region_overrides,
            sa_zone_overrides,
        })
    }
}

fn ingest_label_name_map(src: Option<&Value>, out: &mut BTreeMap<String, Vec<i32>>) {
    let Some(map) = src.and_then(Value::as_object) else {
        return;
    };
    for (k, v) in map {
        if let Ok(id) = k.parse::<i32>() {
            if let Some(name) = v.as_str() {
                out.entry(name.to_string()).or_default().push(id);
            }
        } else if let Some(id) = v.as_i64() {
            out.entry(k.clone()).or_default().push(id as i32);
        } else if let Some(arr) = v.as_array() {
            let ids: Vec<i32> = arr.iter().filter_map(|x| x.as_i64().map(|n| n as i32)).collect();
            if !ids.is_empty() {
                out.entry(k.clone()).or_default().extend(ids);
            }
        }
    }
}

fn resolve_distance_selector(val: &Value, names: &BTreeMap<String, Vec<i32>>, kind: &str) -> Result<Vec<i32>, Error> {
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
            if let Some(ids) = names.get(s) {
                dst.extend_from_slice(ids);
                return Ok(());
            }
            return Err(Error::invalid(format!("unknown distance_profile.{kind} '{s}'")));
        }
        Err(Error::invalid(format!("distance_profile.{kind} must be an integer ID, name string, or array")))
    };
    if let Some(arr) = val.as_array() {
        for item in arr {
            push_one(item, &mut out)?;
        }
    } else {
        push_one(val, &mut out)?;
    }
    if out.is_empty() {
        return Err(Error::invalid(format!("distance_profile.{kind} resolved to no labels")));
    }
    out.sort_unstable();
    out.dedup();
    Ok(out)
}

fn parse_distance_profile_param(params: &Value) -> Result<Option<DistanceProfileSpec>, Error> {
    let Some(val) = params.get("distance_profile").filter(|x| !x.is_null()) else {
        return Ok(None);
    };
    let obj = val.as_object().ok_or_else(|| Error::invalid("parameter 'distance_profile' must be an object"))?;

    let origin_opt = obj.get("origin").filter(|x| !x.is_null());
    let region_opt = obj.get("region").or_else(|| obj.get("regions")).filter(|x| !x.is_null());
    let boundary_opt = obj.get("boundary").or_else(|| obj.get("boundaries")).filter(|x| !x.is_null());
    let mode_count =
        usize::from(origin_opt.is_some()) + usize::from(region_opt.is_some()) + usize::from(boundary_opt.is_some());
    if mode_count == 0 {
        return Err(Error::invalid("distance_profile requires `origin`, `region`, or `boundary`"));
    }
    if mode_count > 1 {
        return Err(Error::invalid("distance_profile accepts only one of `origin`, `region`, or `boundary`"));
    }

    let origin = if let Some(v) = origin_opt {
        let arr = v.as_array().ok_or_else(|| Error::invalid("distance_profile.origin must be [x, y] or [x, y, z]"))?;
        if arr.len() != 2 && arr.len() != 3 {
            return Err(Error::invalid("distance_profile.origin must have 2 or 3 coordinates"));
        }
        let x = arr[0].as_f64().filter(|f| f.is_finite()).ok_or_else(|| Error::invalid("origin[0] must be finite"))?;
        let y = arr[1].as_f64().filter(|f| f.is_finite()).ok_or_else(|| Error::invalid("origin[1] must be finite"))?;
        let z = arr
            .get(2)
            .map(|vz| vz.as_f64().filter(|f| f.is_finite()).ok_or_else(|| Error::invalid("origin[2] must be finite")))
            .transpose()?
            .unwrap_or(0.0);
        DistanceOrigin::Point([x, y, z])
    } else if let Some(v) = region_opt {
        let mut domain_map: BTreeMap<String, Vec<i32>> = BTreeMap::new();
        ingest_label_name_map(params.get("domain_names"), &mut domain_map);
        ingest_label_name_map(params.get("region_names"), &mut domain_map);
        ingest_label_name_map(obj.get("region_names"), &mut domain_map);
        if let Some(doms) = params.get("domains").and_then(Value::as_object) {
            for (k, dv) in doms {
                let label = k.parse::<i32>().ok().or_else(|| dv.get("label").and_then(Value::as_i64).map(|x| x as i32));
                if let Some(id) = label {
                    if k.parse::<i32>().is_err() {
                        domain_map.entry(k.clone()).or_default().push(id);
                    }
                    if let Some(nm) = dv.get("name").and_then(Value::as_str) {
                        domain_map.entry(nm.to_string()).or_default().push(id);
                    }
                }
            }
        }
        DistanceOrigin::Region(resolve_distance_selector(v, &domain_map, "region")?)
    } else {
        let v = boundary_opt.unwrap();
        let mut bnd_map: BTreeMap<String, Vec<i32>> = BTreeMap::new();
        ingest_label_name_map(params.get("boundary_names"), &mut bnd_map);
        ingest_label_name_map(obj.get("boundary_names"), &mut bnd_map);
        DistanceOrigin::Boundary(resolve_distance_selector(v, &bnd_map, "boundary")?)
    };

    let arr = obj
        .get("radii_m")
        .and_then(Value::as_array)
        .ok_or_else(|| Error::invalid("distance_profile.radii_m must be an array of non-negative numbers"))?;
    if arr.is_empty() {
        return Err(Error::invalid("distance_profile.radii_m must not be empty"));
    }
    let mut radii_m = Vec::with_capacity(arr.len());
    for rv in arr {
        let r = rv
            .as_f64()
            .filter(|x| x.is_finite() && *x >= 0.0)
            .ok_or_else(|| Error::invalid("distance_profile.radii_m entries must be finite and >= 0"))?;
        radii_m.push(r);
    }
    radii_m.sort_by(f64::total_cmp);
    Ok(Some(DistanceProfileSpec { origin, radii_m }))
}

fn ingest_name_id_map(m_opt: Option<&serde_json::Map<String, Value>>, map: &mut BTreeMap<String, i32>) {
    if let Some(m) = m_opt {
        for (k, v) in m {
            if let (Ok(id), Some(name)) = (k.parse::<i32>(), v.as_str()) {
                map.insert(name.to_string(), id);
            } else if let Some(id) = v.as_i64() {
                map.insert(k.clone(), id as i32);
            }
        }
    }
}

fn ingest_entry_obj_map(
    entries_opt: Option<&serde_json::Map<String, Value>>,
    name_to_id: &mut BTreeMap<String, i32>,
    mut eps_overrides: Option<&mut BTreeMap<i32, f64>>,
) {
    let Some(entries) = entries_opt else { return };
    for (k, v) in entries {
        let label = k
            .parse::<i32>()
            .ok()
            .or_else(|| v.get("label").and_then(Value::as_i64).map(|x| x as i32))
            .or_else(|| name_to_id.get(k).copied());
        if let Some(id) = label {
            if k.parse::<i32>().is_err() {
                name_to_id.insert(k.clone(), id);
            }
            if let Some(nm) = v.get("name").and_then(Value::as_str) {
                name_to_id.insert(nm.to_string(), id);
            }
            if let (Some(ref mut eps_map), Some(er)) = (eps_overrides.as_mut(), v.get("eps_r").and_then(Value::as_f64))
            {
                if er.is_finite() && er > 0.0 {
                    eps_map.insert(id, er);
                }
            }
        }
    }
}

fn parse_sa_zone_key(k: &str) -> Option<SaZone> {
    match k.trim().to_ascii_lowercase().as_str() {
        "sa_top" | "top" => Some(SaZone::Top),
        "sa_wall" | "wall" => Some(SaZone::Wall),
        "sa_floor" | "floor" => Some(SaZone::Floor),
        _ => None,
    }
}

fn parse_interface_override_val(val: &Value, ctx: &str) -> Result<InterfaceOverride, Error> {
    let obj = val.as_object().ok_or_else(|| Error::invalid(format!("{ctx} must be an object")))?;
    let mut ov = InterfaceOverride::default();
    for (k, v) in obj {
        match k.as_str() {
            "t" | "t_m" | "thickness_m" => {
                let x = v
                    .as_f64()
                    .filter(|x| x.is_finite() && *x >= 0.0)
                    .ok_or_else(|| Error::invalid(format!("{ctx}.{k} must be finite and >= 0")))?;
                ov.t_m = Some(x);
            }
            "eps_r" | "eps" => {
                let x = v
                    .as_f64()
                    .filter(|x| x.is_finite() && *x > 0.0)
                    .ok_or_else(|| Error::invalid(format!("{ctx}.{k} must be finite and > 0")))?;
                ov.eps_r = Some(x);
            }
            "tan_delta" | "loss_tangent" => {
                let x = v
                    .as_f64()
                    .filter(|x| x.is_finite() && *x >= 0.0)
                    .ok_or_else(|| Error::invalid(format!("{ctx}.{k} must be finite and >= 0")))?;
                ov.tan_delta = Some(x);
            }
            other => return Err(Error::invalid(format!("{ctx} contains unknown field '{other}'"))),
        }
    }
    Ok(ov)
}

#[allow(clippy::type_complexity)]
fn parse_tls_overrides_param(
    params: &Value,
    meta: &TlsMeta,
) -> Result<
    (BTreeMap<i32, InterfaceOverride>, BTreeMap<i32, InterfaceOverride>, BTreeMap<SaZone, InterfaceOverride>),
    Error,
> {
    let mut boundary_name_to_id: BTreeMap<String, i32> = BTreeMap::new();
    ingest_name_id_map(params.get("boundary_names").and_then(Value::as_object), &mut boundary_name_to_id);
    ingest_entry_obj_map(params.get("boundaries").and_then(Value::as_object), &mut boundary_name_to_id, None);

    let mut region_name_to_id: BTreeMap<String, i32> = BTreeMap::new();
    for (&id, name) in &meta.domain_names {
        region_name_to_id.insert(name.clone(), id);
    }
    ingest_name_id_map(params.get("domain_names").and_then(Value::as_object), &mut region_name_to_id);
    ingest_name_id_map(params.get("region_names").and_then(Value::as_object), &mut region_name_to_id);
    ingest_entry_obj_map(params.get("domains").and_then(Value::as_object), &mut region_name_to_id, None);

    let mut boundary_overrides = BTreeMap::new();
    let mut region_overrides = BTreeMap::new();
    let mut sa_zone_overrides = BTreeMap::new();

    if let Some(val) = params.get("sa_zone_overrides").filter(|x| !x.is_null()) {
        let obj = val.as_object().ok_or_else(|| Error::invalid("parameter 'sa_zone_overrides' must be an object"))?;
        for (k, v) in obj {
            let zone = parse_sa_zone_key(k).ok_or_else(|| {
                Error::invalid(format!(
                    "unknown SA zone '{k}' in sa_zone_overrides (expected 'top', 'wall', or 'floor')"
                ))
            })?;
            sa_zone_overrides.insert(zone, parse_interface_override_val(v, &format!("sa_zone_overrides['{k}']"))?);
        }
    }

    if let Some(val) = params.get("boundary_overrides").filter(|x| !x.is_null()) {
        let obj = val.as_object().ok_or_else(|| Error::invalid("parameter 'boundary_overrides' must be an object"))?;
        for (k, v) in obj {
            let ov = parse_interface_override_val(v, &format!("boundary_overrides['{k}']"))?;
            if let Ok(id) = k.parse::<i32>() {
                boundary_overrides.insert(id, ov);
            } else if let Some(zone) = parse_sa_zone_key(k) {
                sa_zone_overrides.insert(zone, ov);
            } else if let Some(&id) = boundary_name_to_id.get(k) {
                boundary_overrides.insert(id, ov);
            } else {
                return Err(Error::invalid(format!(
                    "boundary_overrides references unknown boundary '{k}' (pass integer label, SA zone 'sa_top'/'sa_wall'/'sa_floor', or map it in boundary_names / boundaries)"
                )));
            }
        }
    }

    if let Some(val) = params.get("region_overrides").filter(|x| !x.is_null()) {
        let obj = val.as_object().ok_or_else(|| Error::invalid("parameter 'region_overrides' must be an object"))?;
        for (k, v) in obj {
            let ov = parse_interface_override_val(v, &format!("region_overrides['{k}']"))?;
            if let Ok(id) = k.parse::<i32>() {
                region_overrides.insert(id, ov);
            } else if let Some(zone) = parse_sa_zone_key(k) {
                sa_zone_overrides.insert(zone, ov);
            } else if let Some(&id) = region_name_to_id.get(k) {
                region_overrides.insert(id, ov);
            } else {
                return Err(Error::invalid(format!(
                    "region_overrides references unknown region '{k}' (pass integer label or map it in domain_names / region_names / domains)"
                )));
            }
        }
    }

    Ok((boundary_overrides, region_overrides, sa_zone_overrides))
}

fn push_override_bucket_idx(
    buckets: &mut Vec<TlsOverrideBucket>,
    kind: IfaceKind,
    sa_zone: Option<SaZone>,
    ov: InterfaceOverride,
) -> usize {
    if let Some(pos) = buckets.iter().position(|b| b.kind == kind && b.sa_zone == sa_zone && b.ov == ov) {
        return pos;
    }
    buckets.push(TlsOverrideBucket { kind, sa_zone, ov, total: OverrideAccum::default() });
    buckets.len() - 1
}

fn parse_tagged_layers_param(params: &Value) -> Result<Option<TaggedLayersSpec>, Error> {
    let Some(val) = params.get("tagged_layers").filter(|x| !x.is_null()) else {
        return Ok(None);
    };
    let obj = val.as_object().ok_or_else(|| Error::invalid("parameter 'tagged_layers' must be an object"))?;

    let mut name_to_id: BTreeMap<String, i32> = BTreeMap::new();
    let mut eps_overrides: BTreeMap<i32, f64> = BTreeMap::new();

    ingest_name_id_map(params.get("domain_names").and_then(Value::as_object), &mut name_to_id);
    ingest_name_id_map(params.get("region_names").and_then(Value::as_object), &mut name_to_id);
    ingest_name_id_map(obj.get("region_names").and_then(Value::as_object), &mut name_to_id);
    ingest_entry_obj_map(params.get("domains").and_then(Value::as_object), &mut name_to_id, Some(&mut eps_overrides));

    let resolve_list = |key: &str| -> Result<BTreeSet<i32>, Error> {
        let mut set = BTreeSet::new();
        let Some(arr_v) = obj.get(key).filter(|x| !x.is_null()) else {
            return Ok(set);
        };
        let arr = arr_v.as_array().ok_or_else(|| Error::invalid(format!("tagged_layers.{key} must be an array")))?;
        for item in arr {
            if let Some(id) = item.as_i64() {
                set.insert(id as i32);
            } else if let Some(s) = item.as_str() {
                if let Ok(id) = s.parse::<i32>() {
                    set.insert(id);
                } else if let Some(&id) = name_to_id.get(s) {
                    set.insert(id);
                } else {
                    return Err(Error::invalid(format!(
                        "tagged_layers.{key} references unknown region '{s}' (pass integer label or map it in region_names / domain_names / domains)"
                    )));
                }
            } else {
                return Err(Error::invalid(format!(
                    "tagged_layers.{key} entries must be integer labels or region names"
                )));
            }
        }
        Ok(set)
    };

    Ok(Some(TaggedLayersSpec {
        ma_labels: resolve_list("ma_regions")?,
        ms_labels: resolve_list("ms_regions")?,
        sa_labels: resolve_list("sa_regions")?,
        eps_overrides,
    }))
}

/// True when `result` has electric field cell fields (`Ex`) suitable for [`TlsParticipationAnalysis`].
pub fn tls_participation_applies(result: &SolveResult) -> bool {
    !result.solutions.is_empty()
        && result.solutions.iter().any(|s| s.cell_fields.iter().any(|f| f.name == "Ex"))
        && (TlsMeta::of(result).is_some() || result.physics == "dfs" || result.physics == "ems")
}

// ------------------------------------------------------------------ cell field evaluation helpers

pub(crate) struct EFieldAccessor<'a> {
    ex: &'a CellField,
    ey: Option<&'a CellField>,
    ez: &'a CellField,
    nloc: usize,
    pub(crate) space: LagrangeSpace,
    pub(crate) order: usize,
}

impl<'a> EFieldAccessor<'a> {
    pub(crate) fn new(sol: &'a Solution, disc: &MixedDiscretisation) -> Result<Self, Error> {
        let dim = disc.dim;
        let n_cells = disc.n_cells();
        let find = |name: &str| sol.cell_fields.iter().find(|f| f.name == name);
        let ex = find("Ex").ok_or_else(|| Error::invalid("solution has no 'Ex' cell field"))?;
        let (ey, ez) = if dim == 2 {
            if let Some(ez) = find("Ez") {
                (find("Ey"), ez)
            } else if let Some(ey) = find("Ey") {
                (None, ey)
            } else {
                return Err(Error::invalid("2D solution needs 'Ez' (or 'Ey') cell field"));
            }
        } else {
            let ey = find("Ey").ok_or_else(|| Error::invalid("3D solution has no 'Ey' cell field"))?;
            let ez = find("Ez").ok_or_else(|| Error::invalid("3D solution has no 'Ez' cell field"))?;
            (Some(ey), ez)
        };
        let nloc = ex.nloc;
        if ez.nloc != nloc || ey.is_some_and(|f| f.nloc != nloc) || nloc == 0 {
            return Err(Error::invalid("electric field components have mismatched nloc"));
        }
        for f in [Some(ex), ey, Some(ez)].into_iter().flatten() {
            if f.re.len() != n_cells * nloc || (!f.im.is_empty() && f.im.len() != n_cells * nloc) {
                return Err(Error::invalid(format!(
                    "cell field '{}' has {} entries for {} cells of {} nodes",
                    f.name,
                    f.re.len(),
                    n_cells,
                    nloc
                )));
            }
        }
        let space = crate::infer_cell_field_space(disc, nloc)?;
        let order = space.order();
        Ok(Self { ex, ey, ez, nloc, space, order })
    }

    #[inline]
    pub(crate) fn eval_with_shapes(&self, ci: usize, sh: &[f64]) -> [C64; 3] {
        debug_assert!(sh.len() <= self.nloc);
        let base = ci * self.nloc;
        let eval_one = |f: &CellField| -> C64 {
            let mut re = 0.0;
            let mut im = 0.0;
            if f.im.is_empty() {
                for (a, &na) in sh.iter().enumerate() {
                    re += na * f.re[base + a];
                }
            } else {
                for (a, &na) in sh.iter().enumerate() {
                    re += na * f.re[base + a];
                    im += na * f.im[base + a];
                }
            }
            C64::new(re, im)
        };
        let vx = eval_one(self.ex);
        let vy = self.ey.map_or(C64::ZERO, eval_one);
        let vz = eval_one(self.ez);
        [vx, vy, vz]
    }

    #[inline]
    pub(crate) fn eval_real_with_shapes(&self, ci: usize, sh: &[f64]) -> [f64; 3] {
        debug_assert!(sh.len() <= self.nloc);
        let base = ci * self.nloc;
        let eval_one = |f: &CellField| -> f64 {
            let mut re = 0.0;
            for (a, &na) in sh.iter().enumerate() {
                re += na * f.re[base + a];
            }
            re
        };
        let vx = eval_one(self.ex);
        let vy = self.ey.map_or(0.0, eval_one);
        let vz = eval_one(self.ez);
        [vx, vy, vz]
    }
}

#[inline]
fn norm_sq3(e: &[C64; 3]) -> f64 {
    e[0].norm_sqr() + e[1].norm_sqr() + e[2].norm_sqr()
}

// ------------------------------------------------------------------ 2D TLS participation

#[derive(Clone, Debug, Default)]
pub(crate) struct Tls2dBinAccum {
    pub(crate) radius_m: f64,
    pub(crate) ma_eps2_en2: f64,
    pub(crate) ma_epar2: f64,
    pub(crate) ms_eps2_en2: f64,
    pub(crate) ms_epar2: f64,
    pub(crate) sa_eps2_en2: f64,
    pub(crate) sa_epar2: f64,
    pub(crate) overrides: Vec<OverrideAccum>,
}

#[derive(Clone, Debug)]
pub(crate) struct PreparedTls2d {
    pub(crate) u_elec_j: f64,
    pub(crate) c_e: f64,
    pub(crate) ma_eps2_en2: f64,
    pub(crate) ma_epar2: f64,
    pub(crate) ms_eps2_en2: f64,
    pub(crate) ms_epar2: f64,
    pub(crate) sa_eps2_en2: f64,
    pub(crate) sa_epar2: f64,
    pub(crate) sa_top_eps2_en2: f64,
    pub(crate) sa_top_epar2: f64,
    pub(crate) sa_wall_eps2_en2: f64,
    pub(crate) sa_wall_epar2: f64,
    pub(crate) sa_floor_eps2_en2: f64,
    pub(crate) sa_floor_epar2: f64,
    pub(crate) override_buckets: Vec<TlsOverrideBucket>,
    pub(crate) h_edge_mean_m: f64,
    pub(crate) h_corner_edge_m: Option<f64>,
    pub(crate) d_film_default: f64,
    pub(crate) min_gap_m: Option<f64>,
    pub(crate) has_singular_corner: bool,
    pub(crate) has_qp_enrichment: bool,
    pub(crate) n_cells: usize,
    pub(crate) bins: Vec<Tls2dBinAccum>,
}

impl PreparedTls2d {
    pub(crate) fn eval(&self, p: &TlsParams) -> TlsReport {
        let eval_parts = |ma_n: f64, ma_p: f64, ms_n: f64, ms_p: f64, sa_n: f64, sa_p: f64| -> (f64, f64, f64) {
            let ce_eps0 = self.c_e * EPS0;
            let u_ma = ce_eps0 * p.t_ma * (ma_n / p.eps_ma + p.eps_ma * ma_p);
            let u_ms = ce_eps0 * p.t_ms * (ms_n / p.eps_ms + p.eps_ms * ms_p);
            let u_sa = ce_eps0 * p.t_sa * (p.eps_sa * sa_p + sa_n / p.eps_sa);
            (u_ma / self.u_elec_j, u_ms / self.u_elec_j, u_sa / self.u_elec_j)
        };
        let (mut p_ma, mut p_ms, _p_sa_base) = eval_parts(
            self.ma_eps2_en2,
            self.ma_epar2,
            self.ms_eps2_en2,
            self.ms_epar2,
            self.sa_eps2_en2,
            self.sa_epar2,
        );
        let (_, _, mut p_sa_top) = eval_parts(0.0, 0.0, 0.0, 0.0, self.sa_top_eps2_en2, self.sa_top_epar2);
        let (_, _, mut p_sa_wall) = eval_parts(0.0, 0.0, 0.0, 0.0, self.sa_wall_eps2_en2, self.sa_wall_epar2);
        let (_, _, mut p_sa_floor) = eval_parts(0.0, 0.0, 0.0, 0.0, self.sa_floor_eps2_en2, self.sa_floor_epar2);
        let mut p_sa = p_sa_top + p_sa_wall + p_sa_floor;
        let mut loss_tan_total = p_ma * p.tan_delta_ma + p_ms * p.tan_delta_ms + p_sa * p.tan_delta_sa;

        for bucket in &self.override_buckets {
            let (part, loss, _) = p.eval_override_terms(
                bucket.kind,
                &bucket.ov,
                bucket.total.ext_eps2_en2,
                bucket.total.ext_epar2,
                self.c_e,
                self.u_elec_j,
            );
            loss_tan_total += loss;
            match bucket.kind {
                IfaceKind::Ma => p_ma += part,
                IfaceKind::Ms => p_ms += part,
                IfaceKind::Sa => {
                    p_sa += part;
                    match bucket.sa_zone.unwrap_or(SaZone::Top) {
                        SaZone::Top => p_sa_top += part,
                        SaZone::Wall => p_sa_wall += part,
                        SaZone::Floor => p_sa_floor += part,
                    }
                }
            }
        }

        let p_total = p_ma + p_ms + p_sa;
        let distance_profile = (!self.bins.is_empty()).then(|| {
            self.bins
                .iter()
                .map(|b| {
                    let (mut b_ma, mut b_ms, mut b_sa) =
                        eval_parts(b.ma_eps2_en2, b.ma_epar2, b.ms_eps2_en2, b.ms_epar2, b.sa_eps2_en2, b.sa_epar2);
                    for (ov_acc, meta_b) in b.overrides.iter().zip(&self.override_buckets) {
                        let (part, _, _) = p.eval_override_terms(
                            meta_b.kind,
                            &meta_b.ov,
                            ov_acc.ext_eps2_en2,
                            ov_acc.ext_epar2,
                            self.c_e,
                            self.u_elec_j,
                        );
                        match meta_b.kind {
                            IfaceKind::Ma => b_ma += part,
                            IfaceKind::Ms => b_ms += part,
                            IfaceKind::Sa => b_sa += part,
                        }
                    }
                    TlsDistanceBin {
                        radius_m: b.radius_m,
                        p_ma: b_ma,
                        p_ms: b_ms,
                        p_sa: b_sa,
                        p_total: b_ma + b_ms + b_sa,
                    }
                })
                .collect()
        });
        let q_tls = if loss_tan_total > 0.0 { 1.0 / loss_tan_total } else { f64::INFINITY };
        let r0_plateau_check = p.check_r0_plateau.then(|| R0PlateauCheck {
            applicable: false,
            r0_values_m: vec![0.0],
            p_total_values: vec![p_total],
            q_tls_values: vec![q_tls],
            max_rel_spread: 0.0,
            is_plateau_stable: true,
        });

        let d_film = p.d.unwrap_or(self.d_film_default);
        let edge_scale_m = match self.min_gap_m {
            Some(g) => (5.0 * d_film).min(0.15 * g).max(d_film),
            None => 5.0 * d_film,
        };
        let h_check_m = self.h_corner_edge_m.map_or(self.h_edge_mean_m, |hc| self.h_edge_mean_m.min(hc));
        let edge_singularity_underresolved =
            self.has_singular_corner && !self.has_qp_enrichment && h_check_m > edge_scale_m;

        let mut conv = json!({
            "dim": 2,
            "mode": "exact_boundary_2d",
            "n_cells": self.n_cells,
            "d_film_m": d_film,
            "r0_m": 0.0,
            "h_edge_mean_m": self.h_edge_mean_m,
            "i_edge": 0.0,
            "edge_singularity_underresolved": edge_singularity_underresolved,
        });
        if let Some(hc) = self.h_corner_edge_m {
            conv["h_corner_edge_m"] = json!(hc);
        }
        if let Some(gap) = self.min_gap_m {
            conv["min_gap_m"] = json!(gap);
        }
        if edge_singularity_underresolved {
            conv["warning"] = json!(format!(
                "2D interface mesh (h_edge_mean = {:.3e} m, h_corner = {:.3e} m > {:.3e} m) under-resolves the conductor corner/edge singularity; add corner/gap size refinement or increase adapt_passes for converged TLS participation",
                self.h_edge_mean_m,
                h_check_m,
                edge_scale_m
            ));
        }

        TlsReport {
            solution: p.solution,
            u_elec_j: self.u_elec_j,
            p_ma,
            p_ms,
            p_sa,
            p_total,
            loss_tan_total,
            q_tls,
            edge_cutoff_m: 0.0,
            r0_m: 0.0,
            h_edge_mean_m: self.h_edge_mean_m,
            i_edge: 0.0,
            p_ma_interior: p_ma,
            p_ms_interior: p_ms,
            p_sa_interior: p_sa,
            p_ma_edge: 0.0,
            p_ms_edge: 0.0,
            p_sa_edge: 0.0,
            p_sa_top,
            p_sa_wall,
            p_sa_floor,
            convergence_check: conv,
            r0_plateau_check,
            distance_profile,
        }
    }
}

fn prepare_tls_2d_with_params(
    disc: &MixedDiscretisation,
    ef: &EFieldAccessor<'_>,
    meta: &TlsMeta,
    c_e: f64,
    dist_prof: Option<&DistanceProfileSpec>,
    params: Option<&TlsParams>,
) -> Result<PreparedTls2d, Error> {
    let rules2 = quad_rules_mixed_table(4);
    let shapes_tri: Vec<Vec<f64>> = rules2[CellType::Tri.code() as usize]
        .pts
        .iter()
        .map(|xi| lagrange_shape(CellType::Tri, ef.space, xi).0)
        .collect();
    let shapes_quad: Vec<Vec<f64>> = rules2[CellType::Quad.code() as usize]
        .pts
        .iter()
        .map(|xi| lagrange_shape(CellType::Quad, ef.space, xi).0)
        .collect();
    let nc = disc.n_cells();

    let cell_eps: Vec<f64> =
        (0..nc).map(|ci| meta.domain_eps_r.get(&disc.cell_labels[ci]).copied().unwrap_or(1.0)).collect();

    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut u_elec_j = 0.0;
    for (ci, &eps_ci) in cell_eps.iter().enumerate().take(nc) {
        let ct = disc.cell_type(ci);
        let rule = &rules2[ct.code() as usize];
        let shapes = if ct == CellType::Quad { &shapes_quad } else { &shapes_tri };
        let iso = IsoparametricCell::from_mesh(disc, ci);
        let mut cell_e2 = 0.0;
        for (q, sh) in shapes.iter().enumerate() {
            let e = ef.eval_with_shapes(ci, sh);
            let jac = iso.eval_into(&rule.pts[q], &mut sn, &mut sdn);
            cell_e2 += rule.w[q] * jac.det.abs() * norm_sq3(&e);
        }
        u_elec_j += c_e * EPS0 * eps_ci * cell_e2;
    }
    if u_elec_j <= 0.0 {
        return Err(Error::invalid("electric field has zero stored energy"));
    }

    // Build edge -> adjacent cells map: key = (v0.min(v1), v0.max(v1))
    let mut edge_to_cells: HashMap<(u32, u32), Vec<usize>> = HashMap::with_capacity(disc.n_edges());
    for ci in 0..nc {
        let v = disc.cell(ci);
        for &(la, lb) in cell_local_edges(disc.cell_type(ci)) {
            let (va, vb) = (v[la], v[lb]);
            let key = (va.min(vb), va.max(vb));
            edge_to_cells.entry(key).or_default().push(ci);
        }
    }

    let mut edge_labels: HashMap<(u32, u32), Vec<i32>> = HashMap::new();
    for f in 0..disc.n_facets() {
        let fv = disc.facet(f);
        let key = (fv[0].min(fv[1]), fv[0].max(fv[1]));
        let lab = disc.facet_labels[f];
        let entry = edge_labels.entry(key).or_default();
        if !entry.contains(&lab) {
            entry.push(lab);
        }
    }

    let (lo, hi) = disc.bbox();
    let span = ((hi[0] - lo[0]).max(hi[1] - lo[1])).max(1e-30);
    let bbox_tol = 1e-7 * span;
    let is_on_outer_bbox = |p0: &[f64], p1: &[f64]| -> bool {
        ((p0[0] - lo[0]).abs() < bbox_tol && (p1[0] - lo[0]).abs() < bbox_tol)
            || ((p0[0] - hi[0]).abs() < bbox_tol && (p1[0] - hi[0]).abs() < bbox_tol)
            || ((p0[1] - lo[1]).abs() < bbox_tol && (p1[1] - lo[1]).abs() < bbox_tol)
            || ((p0[1] - hi[1]).abs() < bbox_tol && (p1[1] - hi[1]).abs() < bbox_tol)
    };

    let cond_set: BTreeSet<i32> = meta.conductor_labels.iter().copied().collect();
    let has_interior_cond = edge_labels.iter().any(|(&(v0, v1), labs)| {
        labs.iter().any(|l| cond_set.contains(l)) && !is_on_outer_bbox(disc.point(v0 as usize), disc.point(v1 as usize))
    });

    let f_rule = facet_rule_mixed(FacetType::Edge2, 4);
    let f_shapes_q1: Vec<Vec<f64>> =
        f_rule.pts.iter().map(|uv| facet_lagrange_shape(FacetType::Edge2, LagrangeSpace::Order1, uv).0).collect();
    let f_shapes_q2: Vec<(Vec<f64>, Vec<[f64; 2]>)> = f_rule
        .pts
        .iter()
        .map(|uv| facet_lagrange_shape(FacetType::Edge2, LagrangeSpace::Order2Serendipity, uv))
        .collect();
    let (mut ma_eps2_en2, mut ma_epar2) = (0.0, 0.0);
    let (mut ms_eps2_en2, mut ms_epar2) = (0.0, 0.0);
    let (mut sa_eps2_en2, mut sa_epar2) = (0.0, 0.0);
    let (mut sa_top_eps2_en2, mut sa_top_epar2) = (0.0, 0.0);
    let (mut sa_wall_eps2_en2, mut sa_wall_epar2) = (0.0, 0.0);
    let (mut sa_floor_eps2_en2, mut sa_floor_epar2) = (0.0, 0.0);
    let mut override_buckets: Vec<TlsOverrideBucket> = Vec::new();

    let mut sub_lo_z = f64::INFINITY;
    let mut sub_hi_z = f64::NEG_INFINITY;
    let mut has_sub_cells = false;
    for (ci, &eps) in cell_eps.iter().enumerate().take(nc) {
        if eps > 1.5 {
            has_sub_cells = true;
            for &vi in disc.cell(ci) {
                let z = disc.point(vi as usize)[1];
                sub_lo_z = sub_lo_z.min(z);
                sub_hi_z = sub_hi_z.max(z);
            }
        }
    }
    let z_tol_2d = (1.0e-8 * (sub_hi_z - sub_lo_z).abs().max(span)).max(1.0e-11);

    let mut bins: Vec<Tls2dBinAccum> = dist_prof
        .map(|dp| dp.radii_m.iter().map(|&r| Tls2dBinAccum { radius_m: r, ..Default::default() }).collect())
        .unwrap_or_default();
    let dist_eval = dist_prof.map(|dp| DistanceEvaluator::build(disc, &dp.origin)).transpose()?;
    let mut iface_len_sum = 0.0;
    let mut iface_cnt = 0usize;
    let mut all_len_sum = 0.0;
    let mut all_cnt = 0usize;
    let mut cond_edges: Vec<(u32, u32, f64, [f64; 2])> = Vec::new();
    let mut sa_edges: Vec<(u32, u32, f64)> = Vec::new();

    #[derive(Clone, Copy)]
    enum Iface2d {
        Ma,
        Ms,
        Sa,
    }

    let mut integrate_edge_cell = |v0: u32,
                                   v1: u32,
                                   ci: usize,
                                   mid_opt: Option<[f64; 3]>,
                                   p0: &[f64],
                                   p1: &[f64],
                                   len: f64,
                                   iface_kind: Iface2d,
                                   eps_scale: f64,
                                   bucket_idx: Option<usize>|
     -> (f64, f64) {
        let mut int_en2 = 0.0;
        let mut int_epar2 = 0.0;
        let dx = p1[0] - p0[0];
        let dz = p1[1] - p0[1];
        let tau0 = [dx / len, dz / len];
        let n0 = [-tau0[1], tau0[0]];
        let ct = disc.cell_type(ci);
        for (q, &uv) in f_rule.pts.iter().enumerate() {
            let (tau_q, n_hat, ds_q, pt_q) = if let Some(mid) = mid_opt {
                let (ref phi, ref dphi) = f_shapes_q2[q];
                let xq = [
                    phi[0] * p0[0] + phi[1] * p1[0] + phi[2] * mid[0],
                    phi[0] * p0[1] + phi[1] * p1[1] + phi[2] * mid[1],
                    0.0,
                ];
                let tx = dphi[0][0] * p0[0] + dphi[1][0] * p1[0] + dphi[2][0] * mid[0];
                let tz = dphi[0][0] * p0[1] + dphi[1][0] * p1[1] + dphi[2][0] * mid[1];
                let ds = tx.hypot(tz);
                if ds > 1e-30 {
                    let tau = [tx / ds, tz / ds];
                    (tau, [-tau[1], tau[0]], ds, xq)
                } else {
                    (tau0, n0, 0.5 * len, xq)
                }
            } else {
                let phi = &f_shapes_q1[q];
                let xq = [phi[0] * p0[0] + phi[1] * p1[0], phi[0] * p0[1] + phi[1] * p1[1], 0.0];
                (tau0, n0, 0.5 * len, xq)
            };
            let Some(xi) = facet_vertices_to_cell_ref(disc, ci, &[v0, v1], uv) else {
                continue;
            };
            lagrange_shape_into(ct, ef.space, &xi, &mut sn, &mut sdn);
            let e = ef.eval_with_shapes(ci, &sn);
            let en = e[0].scale(n_hat[0]) + e[2].scale(n_hat[1]);
            let et = e[0].scale(tau_q[0]) + e[2].scale(tau_q[1]);
            let en2 = en.norm_sqr();
            let epar2 = et.norm_sqr() + e[1].norm_sqr();
            let wq = f_rule.w[q] * ds_q;
            let w_en2 = wq * en2;
            let w_epar2 = wq * epar2;
            int_en2 += w_en2;
            int_epar2 += w_epar2;
            if let Some(ref de) = dist_eval {
                let d_pt = de.dist(disc, pt_q, Some(ci));
                let eps2 = eps_scale * eps_scale;
                for b in &mut bins {
                    if d_pt <= b.radius_m {
                        if let Some(bidx) = bucket_idx {
                            if b.overrides.len() <= bidx {
                                b.overrides.resize(bidx + 1, OverrideAccum::default());
                            }
                            b.overrides[bidx].ext_eps2_en2 += eps2 * w_en2;
                            b.overrides[bidx].ext_epar2 += w_epar2;
                        } else {
                            match iface_kind {
                                Iface2d::Ma => {
                                    b.ma_eps2_en2 += eps2 * w_en2;
                                    b.ma_epar2 += w_epar2;
                                }
                                Iface2d::Ms => {
                                    b.ms_eps2_en2 += eps2 * w_en2;
                                    b.ms_epar2 += w_epar2;
                                }
                                Iface2d::Sa => {
                                    b.sa_eps2_en2 += eps2 * w_en2;
                                    b.sa_epar2 += w_epar2;
                                }
                            }
                        }
                    }
                }
            }
        }
        (int_en2, int_epar2)
    };

    for (&(v0, v1), cells) in &edge_to_cells {
        let p0 = disc.point(v0 as usize);
        let p1 = disc.point(v1 as usize);
        let dx = p1[0] - p0[0];
        let dz = p1[1] - p0[1];
        let len = dx.hypot(dz);
        if len <= 0.0 {
            continue;
        }
        all_len_sum += len;
        all_cnt += 1;
        let mid_opt = disc.edge_index(v0, v1).and_then(|eid| disc.edge_node(eid));
        let b_labs = edge_labels.get(&(v0, v1)).map(Vec::as_slice).unwrap_or(&[]);
        let is_cond = b_labs.iter().any(|l| cond_set.contains(l));

        if is_cond {
            if has_interior_cond && is_on_outer_bbox(p0, p1) {
                continue;
            }
            iface_len_sum += len;
            iface_cnt += 1;
            let tau = [dx / len, dz / len];
            cond_edges.push((v0, v1, len, tau));
            for &ci in cells {
                let eps_c = cell_eps[ci];
                let kind2d = if eps_c <= 1.5 { Iface2d::Ma } else { Iface2d::Ms };
                let kind = if eps_c <= 1.5 { IfaceKind::Ma } else { IfaceKind::Ms };
                let bidx = params
                    .and_then(|pp| pp.resolve_facet_override(kind, None, b_labs, &[disc.cell_labels[ci]]))
                    .map(|ov| push_override_bucket_idx(&mut override_buckets, kind, None, ov));
                let (int_en2, int_epar2) = integrate_edge_cell(v0, v1, ci, mid_opt, p0, p1, len, kind2d, eps_c, bidx);
                if let Some(bi) = bidx {
                    override_buckets[bi].total.ext_eps2_en2 += eps_c * eps_c * int_en2;
                    override_buckets[bi].total.ext_epar2 += int_epar2;
                } else if eps_c <= 1.5 {
                    ma_eps2_en2 += eps_c * eps_c * int_en2;
                    ma_epar2 += int_epar2;
                } else {
                    ms_eps2_en2 += eps_c * eps_c * int_en2;
                    ms_epar2 += int_epar2;
                }
            }
        } else if cells.len() == 2 {
            let (c0, c1) = (cells[0], cells[1]);
            let (e0, e1) = (cell_eps[c0], cell_eps[c1]);
            let vac_sub = if e0 <= 1.5 && e1 > 1.5 {
                Some((c0, e0, c1))
            } else if e1 <= 1.5 && e0 > 1.5 {
                Some((c1, e1, c0))
            } else {
                None
            };
            if let Some((c_vac, eps_vac, c_sub)) = vac_sub {
                iface_len_sum += len;
                iface_cnt += 1;
                sa_edges.push((v0, v1, len));
                let z_mid = 0.5 * (p0[1] + p1[1]);
                let abs_nz = dx.abs() / len;
                let zone = if abs_nz < 0.75 {
                    SaZone::Wall
                } else if !has_sub_cells || z_mid >= sub_hi_z - z_tol_2d {
                    SaZone::Top
                } else {
                    SaZone::Floor
                };
                let bidx = params
                    .and_then(|pp| {
                        pp.resolve_facet_override(
                            IfaceKind::Sa,
                            Some(zone),
                            b_labs,
                            &[disc.cell_labels[c_sub], disc.cell_labels[c_vac]],
                        )
                    })
                    .map(|ov| push_override_bucket_idx(&mut override_buckets, IfaceKind::Sa, Some(zone), ov));
                let (int_en2, int_epar2) =
                    integrate_edge_cell(v0, v1, c_vac, mid_opt, p0, p1, len, Iface2d::Sa, eps_vac, bidx);
                if let Some(bi) = bidx {
                    override_buckets[bi].total.ext_eps2_en2 += eps_vac * eps_vac * int_en2;
                    override_buckets[bi].total.ext_epar2 += int_epar2;
                } else {
                    let e2_n = eps_vac * eps_vac * int_en2;
                    sa_eps2_en2 += e2_n;
                    sa_epar2 += int_epar2;
                    match zone {
                        SaZone::Top => {
                            sa_top_eps2_en2 += e2_n;
                            sa_top_epar2 += int_epar2;
                        }
                        SaZone::Wall => {
                            sa_wall_eps2_en2 += e2_n;
                            sa_wall_epar2 += int_epar2;
                        }
                        SaZone::Floor => {
                            sa_floor_eps2_en2 += e2_n;
                            sa_floor_epar2 += int_epar2;
                        }
                    }
                }
            }
        }
    }

    let h_edge_mean_m = if iface_cnt > 0 {
        iface_len_sum / (iface_cnt as f64)
    } else if all_cnt > 0 {
        all_len_sum / (all_cnt as f64)
    } else {
        0.0
    };

    // Infer 2D conductor thickness (when finite-thickness strips are meshed) and SA gap width,
    // and detect whether any conductor edge terminates or turns sharply inside the cross-section.
    let mut cond_adj: HashMap<u32, Vec<(u32, f64, [f64; 2])>> = HashMap::new();
    for &(v0, v1, len, tau) in &cond_edges {
        cond_adj.entry(v0).or_default().push((v1, len, tau));
        cond_adj.entry(v1).or_default().push((v0, len, [-tau[0], -tau[1]]));
    }
    let mut sa_adj: HashMap<u32, Vec<(u32, usize)>> = HashMap::new();
    for (ei, &(v0, v1, _)) in sa_edges.iter().enumerate() {
        sa_adj.entry(v0).or_default().push((v1, ei));
        sa_adj.entry(v1).or_default().push((v0, ei));
    }

    let is_on_outer_bbox_pt = |v: u32| -> bool {
        let p = disc.point(v as usize);
        let on_x = (p[0] - lo[0]).abs() < bbox_tol || (p[0] - hi[0]).abs() < bbox_tol;
        let on_z = (p[1] - lo[1]).abs() < bbox_tol || (p[1] - hi[1]).abs() < bbox_tol;
        on_x || on_z
    };
    let mut singular_corner_max_sum = 0.0;
    let mut singular_corner_cnt = 0usize;
    for (&v, inc) in &cond_adj {
        if is_on_outer_bbox_pt(v) {
            continue;
        }
        let is_singular = sa_adj.contains_key(&v)
            || inc.len() == 1
            || (inc.len() >= 2 && inc[1..].iter().any(|&(_, _, ti)| inc[0].2[0] * ti[0] + inc[0].2[1] * ti[1] > -0.95));
        if is_singular {
            let mut max_inc_len = 0.0_f64;
            for &(_, elen, _) in inc {
                max_inc_len = max_inc_len.max(elen);
            }
            if let Some(sa_inc) = sa_adj.get(&v) {
                for &(_, ei) in sa_inc {
                    max_inc_len = max_inc_len.max(sa_edges[ei].2);
                }
            }
            if max_inc_len > 0.0 {
                singular_corner_max_sum += max_inc_len;
                singular_corner_cnt += 1;
            }
        }
    }
    let has_singular_corner = singular_corner_cnt > 0;
    let h_corner_edge_m = (singular_corner_cnt > 0).then(|| singular_corner_max_sum / (singular_corner_cnt as f64));

    let mut inferred_d_film: Option<f64> = None;
    let mut visited_cond: BTreeSet<u32> = BTreeSet::new();
    for &start_v in cond_adj.keys() {
        if !visited_cond.insert(start_v) {
            continue;
        }
        let mut stack = vec![start_v];
        let mut x_lo = f64::INFINITY;
        let mut x_hi = f64::NEG_INFINITY;
        let mut z_lo = f64::INFINITY;
        let mut z_hi = f64::NEG_INFINITY;
        while let Some(u) = stack.pop() {
            let pu = disc.point(u as usize);
            x_lo = x_lo.min(pu[0]);
            x_hi = x_hi.max(pu[0]);
            z_lo = z_lo.min(pu[1]);
            z_hi = z_hi.max(pu[1]);
            if let Some(nbrs) = cond_adj.get(&u) {
                for &(w, _, _) in nbrs {
                    if visited_cond.insert(w) {
                        stack.push(w);
                    }
                }
            }
        }
        let dx = (x_hi - x_lo).max(0.0);
        let dz = (z_hi - z_lo).max(0.0);
        let thin = dx.min(dz);
        let wide = dx.max(dz);
        if thin > 0.0 && thin < 0.25 * wide {
            inferred_d_film = Some(inferred_d_film.map_or(thin, |cur| cur.min(thin)));
        }
    }

    let mut min_gap_m: Option<f64> = None;
    let mut visited_sa_edges = vec![false; sa_edges.len()];
    for ei in 0..sa_edges.len() {
        if visited_sa_edges[ei] {
            continue;
        }
        visited_sa_edges[ei] = true;
        let (v0, v1, l0) = sa_edges[ei];
        let mut chain_len = l0;
        let mut touches_cond = cond_adj.contains_key(&v0) || cond_adj.contains_key(&v1);
        let mut stack = vec![v0, v1];
        while let Some(u) = stack.pop() {
            if cond_adj.contains_key(&u) {
                touches_cond = true;
            }
            if let Some(nbrs) = sa_adj.get(&u) {
                for &(w, ej) in nbrs {
                    if !visited_sa_edges[ej] {
                        visited_sa_edges[ej] = true;
                        chain_len += sa_edges[ej].2;
                        stack.push(w);
                    }
                }
            }
        }
        if touches_cond && chain_len > 0.0 {
            min_gap_m = Some(min_gap_m.map_or(chain_len, |cur| cur.min(chain_len)));
        }
    }

    let d_film_default =
        meta.sheet_thickness_m.values().copied().find(|&t| t > 0.0).or(inferred_d_film).unwrap_or(100.0e-9);
    let has_qp_enrichment = ef.order >= 2 && !disc.qp_edge_list().is_empty();

    Ok(PreparedTls2d {
        u_elec_j,
        c_e,
        ma_eps2_en2,
        ma_epar2,
        ms_eps2_en2,
        ms_epar2,
        sa_eps2_en2,
        sa_epar2,
        sa_top_eps2_en2,
        sa_top_epar2,
        sa_wall_eps2_en2,
        sa_wall_epar2,
        sa_floor_eps2_en2,
        sa_floor_epar2,
        override_buckets,
        h_edge_mean_m,
        h_corner_edge_m,
        d_film_default,
        min_gap_m,
        has_singular_corner,
        has_qp_enrichment,
        n_cells: nc,
        bins,
    })
}

fn run_tls_2d(
    disc: &MixedDiscretisation,
    ef: &EFieldAccessor<'_>,
    meta: &TlsMeta,
    p: &TlsParams,
    c_e: f64,
) -> Result<TlsReport, Error> {
    let prep = prepare_tls_2d_with_params(disc, ef, meta, c_e, p.distance_profile.as_ref(), Some(p))?;
    Ok(prep.eval(p))
}

// ------------------------------------------------------------------ 3D Flat AABB BVH & Edge-Tube Helpers

#[inline]
pub(crate) fn pt3(disc: &MixedDiscretisation, v: u32) -> [f64; 3] {
    disc.point3(v as usize)
}

#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}

/// Squared distance from point `x` to 3D line segment `(a, b)`.
#[inline]
pub(crate) fn point_segment_dist_sq(x: [f64; 3], a: [f64; 3], b: [f64; 3], inv_len_sq: f64) -> f64 {
    let ab = sub3(b, a);
    let ax = sub3(x, a);
    let t = (dot3(ax, ab) * inv_len_sq).clamp(0.0, 1.0);
    let dx = ax[0] - t * ab[0];
    let dy = ax[1] - t * ab[1];
    let dz = ax[2] - t * ab[2];
    dx * dx + dy * dy + dz * dz
}

/// One 3D singular sheet-perimeter line segment.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Segment3 {
    pub(crate) a: [f64; 3],
    pub(crate) b: [f64; 3],
    pub(crate) inv_len_sq: f64,
}

#[derive(Clone, Copy, Debug)]
struct BvhNode3 {
    lo: [f64; 3],
    hi: [f64; 3],
    /// For internal nodes: left child index; for leaves (`count > 0`): start offset in `ordered_segs`.
    left_or_start: u32,
    /// For internal nodes (`count == 0`): right child index; for leaves: `0` unused.
    right: u32,
    /// `0` for internal nodes, `> 0` segment count for leaf nodes.
    count: u32,
}

#[inline]
fn aabb_dist_sq(lo: [f64; 3], hi: [f64; 3], x: [f64; 3]) -> f64 {
    let dx = if x[0] < lo[0] {
        lo[0] - x[0]
    } else if x[0] > hi[0] {
        x[0] - hi[0]
    } else {
        0.0
    };
    let dy = if x[1] < lo[1] {
        lo[1] - x[1]
    } else if x[1] > hi[1] {
        x[1] - hi[1]
    } else {
        0.0
    };
    let dz = if x[2] < lo[2] {
        lo[2] - x[2]
    } else if x[2] > hi[2] {
        x[2] - hi[2]
    } else {
        0.0
    };
    dx * dx + dy * dy + dz * dz
}

/// Deterministic flat `Vec`-backed 3D AABB bounding-volume hierarchy over 3D line segments (`Segment3`).
pub(crate) struct SegmentBvh3 {
    nodes: Vec<BvhNode3>,
    segs: Vec<Segment3>,
}

impl SegmentBvh3 {
    pub(crate) fn build(segs: Vec<Segment3>) -> Self {
        let n = segs.len();
        if n == 0 {
            return Self { nodes: Vec::new(), segs: Vec::new() };
        }
        struct Item {
            orig_idx: usize,
            lo: [f64; 3],
            hi: [f64; 3],
            cen: [f64; 3],
        }
        let mut items: Vec<Item> = segs
            .iter()
            .enumerate()
            .map(|(idx, s)| Item {
                orig_idx: idx,
                lo: [s.a[0].min(s.b[0]), s.a[1].min(s.b[1]), s.a[2].min(s.b[2])],
                hi: [s.a[0].max(s.b[0]), s.a[1].max(s.b[1]), s.a[2].max(s.b[2])],
                cen: [0.5 * (s.a[0] + s.b[0]), 0.5 * (s.a[1] + s.b[1]), 0.5 * (s.a[2] + s.b[2])],
            })
            .collect();

        let mut nodes = Vec::with_capacity(2 * n);
        let mut ordered_segs = Vec::with_capacity(n);

        fn build_rec(
            items: &mut [Item],
            orig_segs: &[Segment3],
            nodes: &mut Vec<BvhNode3>,
            ordered_segs: &mut Vec<Segment3>,
        ) -> u32 {
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            let mut clo = [f64::INFINITY; 3];
            let mut chi = [f64::NEG_INFINITY; 3];
            for it in items.iter() {
                for k in 0..3 {
                    lo[k] = lo[k].min(it.lo[k]);
                    hi[k] = hi[k].max(it.hi[k]);
                    clo[k] = clo[k].min(it.cen[k]);
                    chi[k] = chi[k].max(it.cen[k]);
                }
            }
            let node_idx = nodes.len() as u32;
            if items.len() <= 4 {
                let start = ordered_segs.len() as u32;
                for it in items.iter() {
                    ordered_segs.push(orig_segs[it.orig_idx]);
                }
                nodes.push(BvhNode3 { lo, hi, left_or_start: start, right: 0, count: items.len() as u32 });
                return node_idx;
            }
            let ext = [chi[0] - clo[0], chi[1] - clo[1], chi[2] - clo[2]];
            let axis = if ext[0] >= ext[1] && ext[0] >= ext[2] {
                0
            } else if ext[1] >= ext[2] {
                1
            } else {
                2
            };
            items.sort_by(|a, b| a.cen[axis].total_cmp(&b.cen[axis]).then_with(|| a.orig_idx.cmp(&b.orig_idx)));
            let mid = items.len() / 2;
            nodes.push(BvhNode3 { lo, hi, left_or_start: 0, right: 0, count: 0 });
            let (left_slice, right_slice) = items.split_at_mut(mid);
            let left_idx = build_rec(left_slice, orig_segs, nodes, ordered_segs);
            let right_idx = build_rec(right_slice, orig_segs, nodes, ordered_segs);
            nodes[node_idx as usize].left_or_start = left_idx;
            nodes[node_idx as usize].right = right_idx;
            node_idx
        }

        build_rec(&mut items, &segs, &mut nodes, &mut ordered_segs);
        Self { nodes, segs: ordered_segs }
    }

    #[inline]
    pub(crate) fn is_empty(&self) -> bool {
        self.segs.is_empty()
    }

    #[inline]
    pub(crate) fn len(&self) -> usize {
        self.segs.len()
    }

    /// Exact minimum squared Euclidean distance from `x` to all segments in `O(log N_seg)` with zero heap allocations.
    #[inline]
    pub(crate) fn min_dist_sq(&self, x: [f64; 3]) -> f64 {
        if self.nodes.is_empty() {
            return f64::INFINITY;
        }
        let mut best_d2 = f64::INFINITY;
        let mut stack = [0u32; 64];
        let mut sp = 1usize;
        stack[0] = 0;

        while sp > 0 {
            sp -= 1;
            let node = &self.nodes[stack[sp] as usize];
            if aabb_dist_sq(node.lo, node.hi, x) >= best_d2 {
                continue;
            }
            if node.count > 0 {
                let start = node.left_or_start as usize;
                let end = start + (node.count as usize);
                for s in &self.segs[start..end] {
                    let d2 = point_segment_dist_sq(x, s.a, s.b, s.inv_len_sq);
                    if d2 < best_d2 {
                        best_d2 = d2;
                    }
                }
            } else {
                let l_idx = node.left_or_start;
                let r_idx = node.right;
                let dl = aabb_dist_sq(self.nodes[l_idx as usize].lo, self.nodes[l_idx as usize].hi, x);
                let dr = aabb_dist_sq(self.nodes[r_idx as usize].lo, self.nodes[r_idx as usize].hi, x);
                // Push farther child first so nearer child is popped andTightens best_d2 first
                if dl <= dr {
                    if dr < best_d2 && sp < stack.len() {
                        stack[sp] = r_idx;
                        sp += 1;
                    }
                    if dl < best_d2 && sp < stack.len() {
                        stack[sp] = l_idx;
                        sp += 1;
                    }
                } else {
                    if dl < best_d2 && sp < stack.len() {
                        stack[sp] = l_idx;
                        sp += 1;
                    }
                    if dr < best_d2 && sp < stack.len() {
                        stack[sp] = r_idx;
                        sp += 1;
                    }
                }
            }
        }
        best_d2
    }

    #[inline]
    pub(crate) fn min_dist(&self, x: [f64; 3]) -> f64 {
        self.min_dist_sq(x).sqrt()
    }
}

/// Exact squared Euclidean distance from point `p` to 3D triangle `(a, b, c)` (Ericson, Real-Time Collision Detection).
fn point_tri_dist_sq(p: [f64; 3], a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    let ab = sub3(b, a);
    let ac = sub3(c, a);
    let ap = sub3(p, a);
    let d1 = dot3(ab, ap);
    let d2 = dot3(ac, ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return dot3(ap, ap);
    }
    let bp = sub3(p, b);
    let d3 = dot3(ab, bp);
    let d4 = dot3(ac, bp);
    if d3 >= 0.0 && d4 <= d3 {
        return dot3(bp, bp);
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        let q = [a[0] + v * ab[0] - p[0], a[1] + v * ab[1] - p[1], a[2] + v * ab[2] - p[2]];
        return dot3(q, q);
    }
    let cp = sub3(p, c);
    let d5 = dot3(ab, cp);
    let d6 = dot3(ac, cp);
    if d6 >= 0.0 && d5 <= d6 {
        return dot3(cp, cp);
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        let q = [a[0] + w * ac[0] - p[0], a[1] + w * ac[1] - p[1], a[2] + w * ac[2] - p[2]];
        return dot3(q, q);
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let bc = sub3(c, b);
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        let q = [b[0] + w * bc[0] - p[0], b[1] + w * bc[1] - p[1], b[2] + w * bc[2] - p[2]];
        return dot3(q, q);
    }
    let denom = 1.0 / (va + vb + vc);
    let v = vb * denom;
    let w = vc * denom;
    let q =
        [a[0] + ab[0] * v + ac[0] * w - p[0], a[1] + ab[1] * v + ac[1] * w - p[1], a[2] + ab[2] * v + ac[2] * w - p[2]];
    dot3(q, q)
}

#[derive(Clone, Copy, Debug)]
struct TriAabb {
    a: [f64; 3],
    b: [f64; 3],
    c: [f64; 3],
    lo: [f64; 3],
    hi: [f64; 3],
}

impl TriAabb {
    fn new(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> Self {
        let lo = [a[0].min(b[0]).min(c[0]), a[1].min(b[1]).min(c[1]), a[2].min(b[2]).min(c[2])];
        let hi = [a[0].max(b[0]).max(c[0]), a[1].max(b[1]).max(c[1]), a[2].max(b[2]).max(c[2])];
        Self { a, b, c, lo, hi }
    }
}

fn min_tri_list_dist_sq(tris: &[TriAabb], x: [f64; 3]) -> f64 {
    let mut best = f64::INFINITY;
    for t in tris {
        if aabb_dist_sq(t.lo, t.hi, x) >= best {
            continue;
        }
        let d2 = point_tri_dist_sq(x, t.a, t.b, t.c);
        if d2 < best {
            best = d2;
        }
    }
    best
}

fn push_face_tris(disc: &MixedDiscretisation, vs: &[u32], out: &mut Vec<TriAabb>) {
    if vs.len() >= 3 {
        let (p0, p1, p2) = (pt3(disc, vs[0]), pt3(disc, vs[1]), pt3(disc, vs[2]));
        out.push(TriAabb::new(p0, p1, p2));
        if vs.len() == 4 {
            let p3 = pt3(disc, vs[3]);
            out.push(TriAabb::new(p0, p2, p3));
        }
    }
}

#[inline]
fn point_in_tri_2d(p: [f64; 3], a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> bool {
    let cross2 = |o: [f64; 3], u: [f64; 3], v: [f64; 3]| (u[0] - o[0]) * (v[1] - o[1]) - (u[1] - o[1]) * (v[0] - o[0]);
    let area = cross2(a, b, c);
    if area.abs() <= 1e-30 {
        return false;
    }
    let s0 = cross2(p, a, b) / area;
    let s1 = cross2(p, b, c) / area;
    let s2 = cross2(p, c, a) / area;
    s0 >= -1e-9 && s1 >= -1e-9 && s2 >= -1e-9
}

#[inline]
fn point_in_tet_3d(p: [f64; 3], a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> bool {
    let sv6 =
        |v0: [f64; 3], v1: [f64; 3], v2: [f64; 3], v3: [f64; 3]| dot3(sub3(v1, v0), cross3(sub3(v2, v0), sub3(v3, v0)));
    let v_tot = sv6(a, b, c, d);
    if v_tot.abs() <= 1e-36 {
        return false;
    }
    let b0 = sv6(p, b, c, d) / v_tot;
    let b1 = sv6(a, p, c, d) / v_tot;
    let b2 = sv6(a, b, p, d) / v_tot;
    let b3 = sv6(a, b, c, p) / v_tot;
    b0 >= -1e-9 && b1 >= -1e-9 && b2 >= -1e-9 && b3 >= -1e-9
}

fn point_in_cell(disc: &MixedDiscretisation, ci: usize, p: [f64; 3]) -> bool {
    let v = disc.cell(ci);
    match disc.cell_type(ci) {
        CellType::Tri => point_in_tri_2d(p, pt3(disc, v[0]), pt3(disc, v[1]), pt3(disc, v[2])),
        CellType::Quad => {
            let (p0, p1, p2, p3) = (pt3(disc, v[0]), pt3(disc, v[1]), pt3(disc, v[2]), pt3(disc, v[3]));
            point_in_tri_2d(p, p0, p1, p2) || point_in_tri_2d(p, p0, p2, p3)
        }
        CellType::Tet => point_in_tet_3d(p, pt3(disc, v[0]), pt3(disc, v[1]), pt3(disc, v[2]), pt3(disc, v[3])),
        CellType::Prism => {
            let pts =
                [pt3(disc, v[0]), pt3(disc, v[1]), pt3(disc, v[2]), pt3(disc, v[3]), pt3(disc, v[4]), pt3(disc, v[5])];
            point_in_tet_3d(p, pts[0], pts[1], pts[2], pts[3])
                || point_in_tet_3d(p, pts[1], pts[2], pts[3], pts[4])
                || point_in_tet_3d(p, pts[2], pts[3], pts[4], pts[5])
        }
        CellType::Hex => {
            let pts = [
                pt3(disc, v[0]),
                pt3(disc, v[1]),
                pt3(disc, v[2]),
                pt3(disc, v[3]),
                pt3(disc, v[4]),
                pt3(disc, v[5]),
                pt3(disc, v[6]),
                pt3(disc, v[7]),
            ];
            point_in_tet_3d(p, pts[0], pts[1], pts[3], pts[4])
                || point_in_tet_3d(p, pts[1], pts[2], pts[3], pts[6])
                || point_in_tet_3d(p, pts[1], pts[4], pts[5], pts[6])
                || point_in_tet_3d(p, pts[3], pts[4], pts[6], pts[7])
                || point_in_tet_3d(p, pts[1], pts[3], pts[4], pts[6])
        }
    }
}

enum DistanceEvaluator {
    Point([f64; 3]),
    Segments2d(SegmentBvh3),
    Tris3d(Vec<TriAabb>),
    Region {
        inside_set: BTreeSet<usize>,
        cells_aabb: Vec<(usize, [f64; 3], [f64; 3])>,
        segs_2d: Option<SegmentBvh3>,
        tris_3d: Vec<TriAabb>,
    },
}

impl DistanceEvaluator {
    fn build(disc: &MixedDiscretisation, origin: &DistanceOrigin) -> Result<Self, Error> {
        match origin {
            DistanceOrigin::Point(p) => Ok(Self::Point(*p)),
            DistanceOrigin::Boundary(labels) => {
                let want: BTreeSet<i32> = labels.iter().copied().collect();
                if disc.dim == 2 {
                    let mut segs = Vec::new();
                    for f in 0..disc.n_facets() {
                        if !want.contains(&disc.facet_labels[f]) {
                            continue;
                        }
                        let fv = disc.facet(f);
                        let a = pt3(disc, fv[0]);
                        let b = pt3(disc, fv[1]);
                        let d = sub3(b, a);
                        let l2 = dot3(d, d);
                        if l2 > 0.0 {
                            segs.push(Segment3 { a, b, inv_len_sq: 1.0 / l2 });
                        }
                    }
                    if segs.is_empty() {
                        return Err(Error::invalid(format!(
                            "distance_profile.boundary {:?} matched no facets in 2D mesh",
                            labels
                        )));
                    }
                    Ok(Self::Segments2d(SegmentBvh3::build(segs)))
                } else {
                    let mut tris = Vec::new();
                    for f in 0..disc.n_facets() {
                        if !want.contains(&disc.facet_labels[f]) {
                            continue;
                        }
                        push_face_tris(disc, disc.facet(f), &mut tris);
                    }
                    if tris.is_empty() {
                        return Err(Error::invalid(format!(
                            "distance_profile.boundary {:?} matched no facets in 3D mesh",
                            labels
                        )));
                    }
                    Ok(Self::Tris3d(tris))
                }
            }
            DistanceOrigin::Region(labels) => {
                let want: BTreeSet<i32> = labels.iter().copied().collect();
                let mut inside_set = BTreeSet::new();
                let mut cells_aabb = Vec::new();
                for ci in 0..disc.n_cells() {
                    if !want.contains(&disc.cell_labels[ci]) {
                        continue;
                    }
                    inside_set.insert(ci);
                    let mut lo = [f64::INFINITY; 3];
                    let mut hi = [f64::NEG_INFINITY; 3];
                    for &vi in disc.cell(ci) {
                        let pt = pt3(disc, vi);
                        for k in 0..3 {
                            lo[k] = lo[k].min(pt[k]);
                            hi[k] = hi[k].max(pt[k]);
                        }
                    }
                    let pad = 1e-10 * ((hi[0] - lo[0]).max(hi[1] - lo[1]).max(hi[2] - lo[2])).max(1e-12);
                    for k in 0..3 {
                        lo[k] -= pad;
                        hi[k] += pad;
                    }
                    cells_aabb.push((ci, lo, hi));
                }
                if inside_set.is_empty() {
                    return Err(Error::invalid(format!(
                        "distance_profile.region {:?} matched no cells in mesh",
                        labels
                    )));
                }
                if disc.dim == 2 {
                    let mut edge_cnt: HashMap<(u32, u32), (usize, u32, u32)> = HashMap::new();
                    for &ci in &inside_set {
                        let cv = disc.cell(ci);
                        for &(la, lb) in cell_local_edges(disc.cell_type(ci)) {
                            let (va, vb) = (cv[la], cv[lb]);
                            let key = if va <= vb { (va, vb) } else { (vb, va) };
                            let entry = edge_cnt.entry(key).or_insert((0, key.0, key.1));
                            entry.0 += 1;
                        }
                    }
                    let mut segs = Vec::new();
                    for (cnt, va, vb) in edge_cnt.into_values() {
                        if cnt == 1 {
                            let a = pt3(disc, va);
                            let b = pt3(disc, vb);
                            let d = sub3(b, a);
                            let l2 = dot3(d, d);
                            if l2 > 0.0 {
                                segs.push(Segment3 { a, b, inv_len_sq: 1.0 / l2 });
                            }
                        }
                    }
                    Ok(Self::Region {
                        inside_set,
                        cells_aabb,
                        segs_2d: Some(SegmentBvh3::build(segs)),
                        tris_3d: Vec::new(),
                    })
                } else {
                    let mut face_cnt: HashMap<[u32; 4], (usize, [u32; 4], usize)> = HashMap::new();
                    let mut bump = |verts: &[u32]| {
                        let mut key = [u32::MAX; 4];
                        for (i, &v) in verts.iter().enumerate() {
                            key[i] = v;
                        }
                        let mut sk = key;
                        sk[..verts.len()].sort_unstable();
                        let entry = face_cnt.entry(sk).or_insert((0, key, verts.len()));
                        entry.0 += 1;
                    };
                    for &ci in &inside_set {
                        let ct = disc.cell_type(ci);
                        let cv = disc.cell(ci);
                        for lf in cell_local_tri_faces(ct) {
                            bump(&[cv[lf[0]], cv[lf[1]], cv[lf[2]]]);
                        }
                        for lf in cell_local_quad_faces(ct) {
                            bump(&[cv[lf[0]], cv[lf[1]], cv[lf[2]], cv[lf[3]]]);
                        }
                    }
                    let mut tris = Vec::new();
                    for (cnt, raw_vs, len) in face_cnt.into_values() {
                        if cnt == 1 {
                            push_face_tris(disc, &raw_vs[..len], &mut tris);
                        }
                    }
                    Ok(Self::Region { inside_set, cells_aabb, segs_2d: None, tris_3d: tris })
                }
            }
        }
    }

    #[inline]
    fn is_point(&self) -> bool {
        matches!(self, Self::Point(_))
    }

    #[inline]
    fn dist(&self, disc: &MixedDiscretisation, x: [f64; 3], hint_cell: Option<usize>) -> f64 {
        match self {
            Self::Point(o) => norm3(sub3(x, *o)),
            Self::Segments2d(bvh) => bvh.min_dist([x[0], x[1], 0.0]),
            Self::Tris3d(tris) => min_tri_list_dist_sq(tris, x).sqrt(),
            Self::Region { inside_set, cells_aabb, segs_2d, tris_3d } => {
                if let Some(ci) = hint_cell {
                    if inside_set.contains(&ci) {
                        return 0.0;
                    }
                }
                for &(ci, lo, hi) in cells_aabb {
                    if x[0] >= lo[0]
                        && x[0] <= hi[0]
                        && x[1] >= lo[1]
                        && x[1] <= hi[1]
                        && x[2] >= lo[2]
                        && x[2] <= hi[2]
                        && point_in_cell(disc, ci, x)
                    {
                        return 0.0;
                    }
                }
                if let Some(bvh) = segs_2d {
                    bvh.min_dist([x[0], x[1], 0.0])
                } else {
                    min_tri_list_dist_sq(tris_3d, x).sqrt()
                }
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Face3D {
    pub(crate) verts: [u32; 4],
    pub(crate) len: u8,
}

impl Face3D {
    #[inline]
    pub(crate) fn from_slice(vs: &[u32]) -> Self {
        let mut verts = [u32::MAX; 4];
        let n = vs.len().min(4);
        verts[..n].copy_from_slice(&vs[..n]);
        Self { verts, len: n as u8 }
    }

    #[inline]
    pub(crate) fn slice(&self) -> &[u32] {
        &self.verts[..self.len as usize]
    }
}

#[inline]
pub(crate) fn face_key3(vs: &[u32]) -> [u32; 4] {
    let mut k = [u32::MAX; 4];
    let n = vs.len().min(4);
    k[..n].copy_from_slice(&vs[..n]);
    k[..n].sort_unstable();
    k
}

#[inline]
fn for_each_face_edge(vs: &[u32], mut f: impl FnMut((u32, u32))) {
    let n = vs.len();
    for i in 0..n {
        let a = vs[i];
        let b = vs[(i + 1) % n];
        f((a.min(b), a.max(b)));
    }
}

fn face_normal_area(disc: &MixedDiscretisation, vs: &[u32]) -> ([f64; 3], f64) {
    let p0 = pt3(disc, vs[0]);
    let p1 = pt3(disc, vs[1]);
    let p2 = pt3(disc, vs[2]);
    let n_raw = if vs.len() >= 4 {
        let p3 = pt3(disc, vs[3]);
        cross3(sub3(p2, p0), sub3(p3, p1))
    } else {
        cross3(sub3(p1, p0), sub3(p2, p0))
    };
    let n_len = norm3(n_raw);
    if n_len > 0.0 {
        ([n_raw[0] / n_len, n_raw[1] / n_len, n_raw[2] / n_len], 0.5 * n_len)
    } else {
        ([0.0, 0.0, 1.0], 0.0)
    }
}

pub(crate) type FaceToCells3D = HashMap<[u32; 4], Vec<usize>>;

pub(crate) struct SheetPerimeter3D {
    pub(crate) face_to_cells: FaceToCells3D,
    pub(crate) face_labels: HashMap<[u32; 4], Vec<i32>>,
    pub(crate) sheet_faces: BTreeMap<[u32; 4], (Face3D, i32)>,
    pub(crate) sa_faces: Vec<([u32; 4], Face3D, usize, SaZone)>,
    pub(crate) bvh: SegmentBvh3,
    pub(crate) total_perim_len: f64,
    pub(crate) h_edge_mean: f64,
    pub(crate) has_resolved_3d_step: bool,
    pub(crate) inferred_cavity_thickness: Option<f64>,
}

/// Detects interior zero-thickness superconducting sheet facets (`Tri3` and `Quad4`, plus conformal 3D
/// thick-sheet cavity walls when present), uncovered substrate-air facets, and the 1D singular sheet perimeter
/// `\partial\Gamma_{SC}` indexed in a [`SegmentBvh3`].
pub(crate) fn detect_sheet_perimeter_3d(
    disc: &MixedDiscretisation,
    meta: &TlsMeta,
    cell_eps: &[f64],
) -> SheetPerimeter3D {
    let nc = disc.n_cells();
    let mut face_to_cells: FaceToCells3D = HashMap::with_capacity(nc * 3);
    let mut face_geom: HashMap<[u32; 4], Face3D> = HashMap::with_capacity(nc * 3);
    for ci in 0..nc {
        let ct = disc.cell_type(ci);
        let v = disc.cell(ci);
        let mut push_face = |fv: &[u32]| {
            let key = face_key3(fv);
            face_geom.entry(key).or_insert_with(|| Face3D::from_slice(fv));
            face_to_cells.entry(key).or_default().push(ci);
        };
        for tf in cell_local_tri_faces(ct) {
            push_face(&[v[tf[0]], v[tf[1]], v[tf[2]]]);
        }
        for qf in cell_local_quad_faces(ct) {
            push_face(&[v[qf[0]], v[qf[1]], v[qf[2]], v[qf[3]]]);
        }
    }

    let (lo, hi) = disc.bbox();
    let span = (hi[0] - lo[0]).max(hi[1] - lo[1]).max(hi[2] - lo[2]).max(1e-30);
    let bbox_tol = 1e-7 * span;
    let is_on_outer_bbox = |vs: &[u32]| -> bool {
        (0..3).any(|ax| {
            vs.iter().all(|&vi| (pt3(disc, vi)[ax] - lo[ax]).abs() < bbox_tol)
                || vs.iter().all(|&vi| (pt3(disc, vi)[ax] - hi[ax]).abs() < bbox_tol)
        })
    };

    let sheet_set: BTreeSet<i32> = if !meta.sheet_labels.is_empty() {
        meta.sheet_labels.iter().copied().collect()
    } else {
        meta.conductor_labels.iter().copied().collect()
    };
    let is_cond_label = |lab: i32| -> bool {
        sheet_set.contains(&lab) || meta.conductor_labels.contains(&lab) || meta.sheet_thickness_m.contains_key(&lab)
    };
    let has_interior_cond =
        (0..disc.n_facets()).any(|f| is_cond_label(disc.facet_labels[f]) && !is_on_outer_bbox(disc.facet(f)));

    let mut face_labels: HashMap<[u32; 4], Vec<i32>> = HashMap::new();
    let mut sheet_faces: BTreeMap<[u32; 4], (Face3D, i32)> = BTreeMap::new();
    let mut zero_thick_sheet_faces: BTreeMap<[u32; 4], Face3D> = BTreeMap::new();
    let mut cavity_cond_faces: BTreeMap<[u32; 4], (Face3D, i32)> = BTreeMap::new();
    let mut ext_edges: BTreeSet<(u32, u32)> = BTreeSet::new();
    for f in 0..disc.n_facets() {
        let fv = disc.facet(f);
        let key = face_key3(fv);
        let face = face_geom.get(&key).copied().unwrap_or_else(|| Face3D::from_slice(fv));
        let is_ext = face_to_cells.get(&key).is_none_or(|cells| cells.len() <= 1);
        let lab = disc.facet_labels[f];
        let flabs = face_labels.entry(key).or_default();
        if !flabs.contains(&lab) {
            flabs.push(lab);
        }
        let on_outer_bbox = is_on_outer_bbox(fv);
        if is_ext && on_outer_bbox {
            for_each_face_edge(face.slice(), |e| {
                ext_edges.insert(e);
            });
        }
        if is_cond_label(lab) {
            if !is_ext {
                sheet_faces.entry(key).or_insert((face, lab));
                zero_thick_sheet_faces.entry(key).or_insert(face);
            } else if !has_interior_cond || !on_outer_bbox {
                sheet_faces.entry(key).or_insert((face, lab));
                cavity_cond_faces.entry(key).or_insert((face, lab));
            }
        }
    }

    let mut sa_faces: Vec<([u32; 4], Face3D, usize, SaZone)> = Vec::new();
    let mut has_vertical_sa_trench = false;
    let mut vertical_sa_trench_edges: BTreeSet<(u32, u32)> = BTreeSet::new();

    // Compute substrate slab bounding box (`eps > 1.5`) so outer finite-die chip sidewalls and backside
    // facets are cleanly distinguished from circuit-plane SA facets and local shallow interior SA trenches (FR-25):
    let mut sub_lo = [f64::INFINITY; 3];
    let mut sub_hi = [f64::NEG_INFINITY; 3];
    let mut has_sub_cells = false;
    for (ci, &eps) in cell_eps.iter().enumerate().take(nc) {
        if eps > 1.5 {
            has_sub_cells = true;
            for &vi in disc.cell(ci) {
                let p = pt3(disc, vi);
                for ax in 0..3 {
                    sub_lo[ax] = sub_lo[ax].min(p[ax]);
                    sub_hi[ax] = sub_hi[ax].max(p[ax]);
                }
            }
        }
    }
    let sub_span_xy = if has_sub_cells { (sub_hi[0] - sub_lo[0]).max(sub_hi[1] - sub_lo[1]).max(1e-30) } else { span };
    let sub_tol = 1e-6 * sub_span_xy.max(span);
    let z_tol_3d = (1.0e-8 * (sub_hi[2] - sub_lo[2]).abs().max(span)).max(1.0e-11);
    let is_on_sub_xy_outer = |vs: &[u32]| -> bool {
        has_sub_cells
            && (0..2).any(|ax| {
                vs.iter().all(|&vi| (pt3(disc, vi)[ax] - sub_lo[ax]).abs() < sub_tol)
                    || vs.iter().all(|&vi| (pt3(disc, vi)[ax] - sub_hi[ax]).abs() < sub_tol)
            })
    };
    let is_on_sub_zmin =
        |vs: &[u32]| -> bool { has_sub_cells && vs.iter().all(|&vi| (pt3(disc, vi)[2] - sub_lo[2]).abs() < sub_tol) };

    for (&key, cells) in &face_to_cells {
        if sheet_faces.contains_key(&key) || cells.len() != 2 {
            continue;
        }
        let (e0, e1) = (cell_eps[cells[0]], cell_eps[cells[1]]);
        if (e0 <= 1.5 && e1 > 1.5) || (e1 <= 1.5 && e0 > 1.5) {
            let Some(&face) = face_geom.get(&key) else { continue };
            let vs = face.slice();
            if is_on_sub_xy_outer(vs) || is_on_sub_zmin(vs) {
                continue;
            }
            let (n_hat, area) = face_normal_area(disc, vs);
            if area > 0.0 && n_hat[2].abs() < 0.99 {
                has_vertical_sa_trench = true;
                for_each_face_edge(vs, |e| {
                    vertical_sa_trench_edges.insert(e);
                });
            }
            let c_sub = if e0 > 1.5 { cells[0] } else { cells[1] };
            let z_c = vs.iter().map(|&vi| pt3(disc, vi)[2]).sum::<f64>() / (vs.len() as f64);
            let zone = if area > 0.0 && n_hat[2].abs() < 0.75 {
                SaZone::Wall
            } else if !has_sub_cells || z_c >= sub_hi[2] - z_tol_3d {
                SaZone::Top
            } else {
                SaZone::Floor
            };
            sa_faces.push((key, face, c_sub, zone));
        }
    }
    sa_faces.sort_by_key(|&(k, _, _, _)| k);

    let mut cavity_cond_edges: BTreeSet<(u32, u32)> = BTreeSet::new();
    for (face, _) in cavity_cond_faces.values() {
        for_each_face_edge(face.slice(), |e| {
            cavity_cond_edges.insert(e);
        });
    }

    let mut sheet_edge_count: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    for face in zero_thick_sheet_faces.values() {
        for_each_face_edge(face.slice(), |e| {
            *sheet_edge_count.entry(e).or_insert(0) += 1;
        });
    }

    let mut perim_edge_set: BTreeSet<(u32, u32)> = BTreeSet::new();
    let mut perim_segments: Vec<Segment3> = Vec::new();
    let mut total_perim_len = 0.0;
    for (&(a, b), &cnt) in &sheet_edge_count {
        let e = (a, b);
        if cnt == 1
            && !ext_edges.contains(&e)
            && !cavity_cond_edges.contains(&e)
            && !vertical_sa_trench_edges.contains(&e)
        {
            let pa = pt3(disc, a);
            let pb = pt3(disc, b);
            let ab = sub3(pb, pa);
            let len_sq = dot3(ab, ab);
            if len_sq > 1e-30 {
                let len = len_sq.sqrt();
                total_perim_len += len;
                perim_edge_set.insert(e);
                perim_segments.push(Segment3 { a: pa, b: pb, inv_len_sq: 1.0 / len_sq });
            }
        }
    }

    let has_resolved_3d_step = perim_segments.is_empty() && (!cavity_cond_faces.is_empty() || has_vertical_sa_trench);

    let mut h_perp_sum = 0.0;
    let mut h_perp_cnt = 0usize;
    for face in sheet_faces.values().map(|(f, _)| f).chain(sa_faces.iter().map(|(_, f, _, _)| f)) {
        let vs = face.slice();
        let (_, area) = face_normal_area(disc, vs);
        let factor = if face.len == 3 { 2.0 } else { 1.0 };
        for_each_face_edge(vs, |e| {
            if perim_edge_set.contains(&e) {
                let elen = norm3(sub3(pt3(disc, e.1), pt3(disc, e.0))).max(1e-15);
                h_perp_sum += (factor * area) / elen;
                h_perp_cnt += 1;
            }
        });
    }
    let h_edge_mean = if h_perp_cnt > 0 { h_perp_sum / (h_perp_cnt as f64) } else { 1.0e-6 };
    let bvh = SegmentBvh3::build(perim_segments);

    let inferred_cavity_thickness = if !cavity_cond_faces.is_empty() {
        let mut z_min_c = f64::INFINITY;
        let mut z_max_c = f64::NEG_INFINITY;
        for (face, _) in cavity_cond_faces.values() {
            for &v in face.slice() {
                let z = pt3(disc, v)[2];
                z_min_c = z_min_c.min(z);
                z_max_c = z_max_c.max(z);
            }
        }
        let dz = z_max_c - z_min_c;
        (dz > 0.0 && dz.is_finite()).then_some(dz)
    } else {
        None
    };

    SheetPerimeter3D {
        face_to_cells,
        face_labels,
        sheet_faces,
        sa_faces,
        bvh,
        total_perim_len,
        h_edge_mean,
        has_resolved_3d_step,
        inferred_cavity_thickness,
    }
}

/// Generates `n_sub^2` sub-triangles on the 2D reference simplex, returning `(bary3, weight)`
/// where `sum(weight) == 1.0`.
fn subdivided_tri_quad(n_sub: usize) -> Vec<([f64; 3], f64)> {
    let base = quad_rule(2, 2);
    let inv_n = 1.0 / (n_sub as f64);
    let area_scale = inv_n * inv_n;
    let mut out = Vec::with_capacity(n_sub * n_sub * base.w.len());

    let map_tri = |v0: [f64; 2], v1: [f64; 2], v2: [f64; 2], l: &[f64]| -> [f64; 3] {
        let s = l[0] * v0[0] + l[1] * v1[0] + l[2] * v2[0];
        let t = l[0] * v0[1] + l[1] * v1[1] + l[2] * v2[1];
        [1.0 - s - t, s, t]
    };

    for i in 0..n_sub {
        for j in 0..(n_sub - i) {
            let s0 = (i as f64) * inv_n;
            let t0 = (j as f64) * inv_n;
            let v0 = [s0, t0];
            let v1 = [s0 + inv_n, t0];
            let v2 = [s0, t0 + inv_n];
            for (q, l) in base.lam.iter().enumerate() {
                out.push((map_tri(v0, v1, v2, l), base.w[q] * area_scale));
            }
            if i + j + 1 < n_sub {
                let u0 = [s0 + inv_n, t0];
                let u1 = [s0 + inv_n, t0 + inv_n];
                let u2 = [s0, t0 + inv_n];
                for (q, l) in base.lam.iter().enumerate() {
                    out.push((map_tri(u0, u1, u2, l), base.w[q] * area_scale));
                }
            }
        }
    }
    out
}

/// Generates `(2 * n_sub)^2` quadrature points on the 2D reference quad `[-1, 1]^2`, returning `(uv, weight)`
/// where `sum(weight) == 4.0`.
fn subdivided_quad_quad(n_sub: usize) -> Vec<([f64; 2], f64)> {
    let g2 = gauss_legendre_1d(2);
    let inv_n = 1.0 / (n_sub as f64);
    let mut pts_1d = Vec::with_capacity(2 * n_sub);
    for k in 0..n_sub {
        let lo = -1.0 + 2.0 * (k as f64) * inv_n;
        for &(t, w) in &g2 {
            pts_1d.push((lo + (t + 1.0) * inv_n, w * inv_n));
        }
    }
    let mut out = Vec::with_capacity(pts_1d.len() * pts_1d.len());
    for &(v, wv) in &pts_1d {
        for &(u, wu) in &pts_1d {
            out.push(([u, v], wu * wv));
        }
    }
    out
}

/// Generates `(2 * n_sub)^3` quadrature points on the 3D reference tetrahedron by collapsing the subdivided cube,
/// returning `(bary4, weight)` where `sum(weight) == 1.0`.
fn subdivided_tet_quad(n_sub: usize) -> Vec<([f64; 4], f64)> {
    let g0 = 0.5 * (1.0 - 1.0 / 3.0_f64.sqrt());
    let g1 = 0.5 * (1.0 + 1.0 / 3.0_f64.sqrt());
    let inv_n = 1.0 / (n_sub as f64);
    let mut pts_1d = Vec::with_capacity(2 * n_sub);
    for k in 0..n_sub {
        let a = (k as f64) * inv_n;
        pts_1d.push((a + g0 * inv_n, 0.5 * inv_n));
        pts_1d.push((a + g1 * inv_n, 0.5 * inv_n));
    }
    let mut out = Vec::with_capacity(pts_1d.len().pow(3));
    for &(u, wu) in &pts_1d {
        for &(v, wv) in &pts_1d {
            for &(t, wt) in &pts_1d {
                let x = u;
                let y = v * (1.0 - u);
                let z = t * (1.0 - u) * (1.0 - v);
                let jac = 6.0 * (1.0 - u) * (1.0 - u) * (1.0 - v);
                out.push(([1.0 - x - y - z, x, y, z], wu * wv * wt * jac));
            }
        }
    }
    out
}

/// Generates sub-cell quadrature `(xi_ref, weight)` for a 3D cell (`Tet`, `Prism`, `Hex`) where `sum(weight) == meas(ref_cell)`,
/// so `weight * |det(J_K)|` integrates physical volume.
pub(crate) fn subdivided_cell_quad(ct: CellType, n_sub: usize) -> Vec<([f64; 3], f64)> {
    match ct {
        CellType::Tet => {
            subdivided_tet_quad(n_sub).into_iter().map(|(l4, w)| ([l4[1], l4[2], l4[3]], w / 6.0)).collect()
        }
        CellType::Prism => {
            let tri_sub = subdivided_tri_quad(n_sub);
            let g2 = gauss_legendre_1d(2);
            let inv_n = 1.0 / (n_sub as f64);
            let mut z_1d = Vec::with_capacity(2 * n_sub);
            for k in 0..n_sub {
                let lo = -1.0 + 2.0 * (k as f64) * inv_n;
                for &(t, w) in &g2 {
                    z_1d.push((lo + (t + 1.0) * inv_n, w * inv_n));
                }
            }
            let mut out = Vec::with_capacity(tri_sub.len() * z_1d.len());
            for &(zeta, wz) in &z_1d {
                for &(l3, wt) in &tri_sub {
                    out.push(([l3[1], l3[2], zeta], 0.5 * wt * wz));
                }
            }
            out
        }
        CellType::Hex => {
            let g2 = gauss_legendre_1d(2);
            let inv_n = 1.0 / (n_sub as f64);
            let mut pts_1d = Vec::with_capacity(2 * n_sub);
            for k in 0..n_sub {
                let lo = -1.0 + 2.0 * (k as f64) * inv_n;
                for &(t, w) in &g2 {
                    pts_1d.push((lo + (t + 1.0) * inv_n, w * inv_n));
                }
            }
            let mut out = Vec::with_capacity(pts_1d.len().pow(3));
            for &(z, wz) in &pts_1d {
                for &(v, wv) in &pts_1d {
                    for &(u, wu) in &pts_1d {
                        out.push(([u, v, z], wu * wv * wz));
                    }
                }
            }
            out
        }
        CellType::Tri | CellType::Quad => Vec::new(),
    }
}

fn result_is_order_1(ef: &EFieldAccessor<'_>, result: &SolveResult) -> bool {
    ef.order == 1 || result.order == 1
}

#[derive(Clone, Debug, Default)]
pub(crate) struct Tls3dBinAccum {
    pub(crate) radius_m: f64,
    pub(crate) u_tube_j: f64,
    pub(crate) ma_ext_eps2_en2: f64,
    pub(crate) ma_ext_epar2: f64,
    pub(crate) ma_col_eps2_en2: f64,
    pub(crate) ma_col_epar2: f64,
    pub(crate) ms_ext_eps2_en2: f64,
    pub(crate) ms_ext_epar2: f64,
    pub(crate) ms_col_eps2_en2: f64,
    pub(crate) ms_col_epar2: f64,
    pub(crate) sa_ext_eps2_en2: f64,
    pub(crate) sa_ext_epar2: f64,
    pub(crate) sa_col_eps2_en2: f64,
    pub(crate) sa_col_epar2: f64,
    pub(crate) overrides: Vec<OverrideAccum>,
}

#[derive(Clone, Debug)]
pub(crate) struct PreparedTls3d {
    pub(crate) solution: usize,
    pub(crate) u_elec_j: f64,
    pub(crate) c_e: f64,
    pub(crate) eps_sub: f64,
    pub(crate) d_film_default: f64,
    pub(crate) r0: f64,
    pub(crate) has_resolved_3d_step: bool,
    pub(crate) has_perimeter: bool,
    pub(crate) perimeter_segments: usize,
    pub(crate) perimeter_len_m: f64,
    pub(crate) h_edge_mean_m: f64,
    pub(crate) is_p1_field: bool,
    pub(crate) has_qp_enrichment: bool,
    pub(crate) u_tube_j: f64,
    pub(crate) i_edge: f64,
    pub(crate) ma_ext_eps2_en2: f64,
    pub(crate) ma_ext_epar2: f64,
    pub(crate) ma_col_eps2_en2: f64,
    pub(crate) ma_col_epar2: f64,
    pub(crate) ms_ext_eps2_en2: f64,
    pub(crate) ms_ext_epar2: f64,
    pub(crate) ms_col_eps2_en2: f64,
    pub(crate) ms_col_epar2: f64,
    pub(crate) sa_ext_eps2_en2: f64,
    pub(crate) sa_ext_epar2: f64,
    pub(crate) sa_col_eps2_en2: f64,
    pub(crate) sa_col_epar2: f64,
    pub(crate) sa_top_ext_eps2_en2: f64,
    pub(crate) sa_top_ext_epar2: f64,
    pub(crate) sa_wall_ext_eps2_en2: f64,
    pub(crate) sa_wall_ext_epar2: f64,
    pub(crate) sa_floor_ext_eps2_en2: f64,
    pub(crate) sa_floor_ext_epar2: f64,
    pub(crate) override_buckets: Vec<TlsOverrideBucket>,
    pub(crate) bins: Vec<Tls3dBinAccum>,
}

struct Tls3dEvalResult {
    p_ma_interior: f64,
    p_ms_interior: f64,
    p_sa_interior: f64,
    p_ma_edge: f64,
    p_ms_edge: f64,
    p_sa_edge: f64,
    p_sa_top: f64,
    p_sa_wall: f64,
    p_sa_floor: f64,
    loss_tan_total: f64,
}

impl PreparedTls3d {
    #[allow(clippy::too_many_arguments)]
    fn eval_terms_with(
        &self,
        p: &TlsParams,
        d_film: f64,
        i_edge_val: f64,
        ma_ext_n: f64,
        ma_ext_p: f64,
        ma_col_n: f64,
        ma_col_p: f64,
        ms_ext_n: f64,
        ms_ext_p: f64,
        ms_col_n: f64,
        ms_col_p: f64,
        sa_ext_n: f64,
        sa_ext_p: f64,
        sa_col_n: f64,
        sa_col_p: f64,
        sa_top_ext: Option<(f64, f64)>,
        sa_wall_ext: Option<(f64, f64)>,
        sa_floor_ext: Option<(f64, f64)>,
        override_accums: Option<&[OverrideAccum]>,
    ) -> Tls3dEvalResult {
        let ce_eps0 = self.c_e * EPS0;
        let mut u_ma_ext = ce_eps0 * p.t_ma * (ma_ext_n / p.eps_ma + p.eps_ma * ma_ext_p);
        let mut u_ma_col = ce_eps0 * p.t_ma * (ma_col_n / p.eps_ma + p.eps_ma * ma_col_p);
        let mut u_ms_ext = ce_eps0 * p.t_ms * (ms_ext_n / p.eps_ms + p.eps_ms * ms_ext_p);
        let mut u_ms_col = ce_eps0 * p.t_ms * (ms_col_n / p.eps_ms + p.eps_ms * ms_col_p);
        let u_sa_ext_def = ce_eps0 * p.t_sa * (p.eps_sa * sa_ext_p + sa_ext_n / p.eps_sa);
        let mut u_sa_col = ce_eps0 * p.t_sa * (p.eps_sa * sa_col_p + sa_col_n / p.eps_sa);

        let eval_sa = |(sn, sp): (f64, f64)| ce_eps0 * p.t_sa * (p.eps_sa * sp + sn / p.eps_sa);
        let mut p_sa_top_int = sa_top_ext.map(eval_sa).unwrap_or(u_sa_ext_def) / self.u_elec_j;
        let mut p_sa_wall_int = sa_wall_ext.map(eval_sa).unwrap_or(0.0) / self.u_elec_j;
        let mut p_sa_floor_int = sa_floor_ext.map(eval_sa).unwrap_or(0.0) / self.u_elec_j;

        let p_ma_def = u_ma_ext / self.u_elec_j;
        let p_ms_def = u_ms_ext / self.u_elec_j;
        let p_sa_def = u_sa_ext_def / self.u_elec_j;
        let mut ov_ext_loss = 0.0;
        let mut ov_sa_ext_part = 0.0;

        for (bi, bucket) in self.override_buckets.iter().enumerate() {
            let acc = match override_accums {
                Some(slice) => slice.get(bi).copied().unwrap_or_default(),
                None => bucket.total,
            };
            let (ext_part, ext_loss, u_ext) = p.eval_override_terms(
                bucket.kind,
                &bucket.ov,
                acc.ext_eps2_en2,
                acc.ext_epar2,
                self.c_e,
                self.u_elec_j,
            );
            let (_, _, u_col) = p.eval_override_terms(
                bucket.kind,
                &bucket.ov,
                acc.col_eps2_en2,
                acc.col_epar2,
                self.c_e,
                self.u_elec_j,
            );
            ov_ext_loss += ext_loss;
            match bucket.kind {
                IfaceKind::Ma => {
                    u_ma_ext += u_ext;
                    u_ma_col += u_col;
                }
                IfaceKind::Ms => {
                    u_ms_ext += u_ext;
                    u_ms_col += u_col;
                }
                IfaceKind::Sa => {
                    ov_sa_ext_part += ext_part;
                    u_sa_col += u_col;
                    match bucket.sa_zone.unwrap_or(SaZone::Top) {
                        SaZone::Top => p_sa_top_int += ext_part,
                        SaZone::Wall => p_sa_wall_int += ext_part,
                        SaZone::Floor => p_sa_floor_int += ext_part,
                    }
                }
            }
        }

        let (mut u_ma_edge, mut u_ms_edge, mut u_sa_edge) = (0.0, 0.0, 0.0);
        let trench_m = p.trench_depth_m.unwrap_or(0.0);

        if self.has_perimeter && self.r0 > 0.0 && i_edge_val > 0.0 {
            let kappa_ma = ce_eps0 * (p.t_ma / p.eps_ma);
            let kappa_ms = ce_eps0 * (self.eps_sub * self.eps_sub * p.t_ms / p.eps_ms);
            let kappa_sa = ce_eps0 * (p.eps_sa * p.t_sa);

            let (c_ma_corner, c_ms_corner, c_sa_corner) = if trench_m > 0.0 {
                let tau_ln = (1.0 + trench_m / d_film.max(1e-12)).ln();
                (-0.674 + 0.18 * tau_ln, -0.921 - 0.55 * tau_ln, 1.145 - 0.65 * tau_ln)
            } else {
                (-0.674, -0.921, 1.145)
            };

            let ln_r0_d = (self.r0 / d_film.max(1e-12)).max(1.01).ln();
            let ln_2 = 2.0_f64.ln();

            let ln_inner = (ln_r0_d - ln_2).max(0.0);
            let asymp_col_ma = kappa_ma * i_edge_val * ln_2;
            let asymp_col_ms = kappa_ms * i_edge_val * ln_2;
            let asymp_col_sa = kappa_sa * i_edge_val * ln_2;

            let col_ma = if u_ma_col > 0.0 { 0.5 * (u_ma_col + asymp_col_ma) } else { asymp_col_ma };
            let col_ms = if u_ms_col > 0.0 { 0.5 * (u_ms_col + asymp_col_ms) } else { asymp_col_ms };
            let col_sa = if u_sa_col > 0.0 { 0.5 * (u_sa_col + asymp_col_sa) } else { asymp_col_sa };

            u_ma_edge = (kappa_ma * i_edge_val * (ln_inner + c_ma_corner) + col_ma).max(0.0);
            u_ms_edge = (kappa_ms * i_edge_val * (ln_inner + c_ms_corner) + col_ms).max(0.0);
            u_sa_edge = (kappa_sa * i_edge_val * (ln_inner + c_sa_corner) + col_sa).max(0.0);
        }

        let p_ma_interior = u_ma_ext / self.u_elec_j;
        let p_ms_interior = u_ms_ext / self.u_elec_j;
        let p_sa_interior = p_sa_def + ov_sa_ext_part;
        let p_ma_edge = u_ma_edge / self.u_elec_j;
        let p_ms_edge = u_ms_edge / self.u_elec_j;
        let p_sa_edge = u_sa_edge / self.u_elec_j;

        let sum_sa_int = p_sa_top_int + p_sa_wall_int + p_sa_floor_int;
        let (p_sa_top, p_sa_wall, p_sa_floor) = if sum_sa_int > 0.0 {
            let scale = p_sa_edge / sum_sa_int;
            (p_sa_top_int * (1.0 + scale), p_sa_wall_int * (1.0 + scale), p_sa_floor_int * (1.0 + scale))
        } else {
            (p_sa_top_int + p_sa_edge, p_sa_wall_int, p_sa_floor_int)
        };

        let loss_tan_total = (p_ma_def + p_ma_edge) * p.tan_delta_ma
            + (p_ms_def + p_ms_edge) * p.tan_delta_ms
            + (p_sa_def + p_sa_edge) * p.tan_delta_sa
            + ov_ext_loss;

        Tls3dEvalResult {
            p_ma_interior,
            p_ms_interior,
            p_sa_interior,
            p_ma_edge,
            p_ms_edge,
            p_sa_edge,
            p_sa_top,
            p_sa_wall,
            p_sa_floor,
            loss_tan_total,
        }
    }

    fn eval_core(&self, p: &TlsParams, d_film: f64) -> Tls3dEvalResult {
        self.eval_terms_with(
            p,
            d_film,
            self.i_edge,
            self.ma_ext_eps2_en2,
            self.ma_ext_epar2,
            self.ma_col_eps2_en2,
            self.ma_col_epar2,
            self.ms_ext_eps2_en2,
            self.ms_ext_epar2,
            self.ms_col_eps2_en2,
            self.ms_col_epar2,
            self.sa_ext_eps2_en2,
            self.sa_ext_epar2,
            self.sa_col_eps2_en2,
            self.sa_col_epar2,
            Some((self.sa_top_ext_eps2_en2, self.sa_top_ext_epar2)),
            Some((self.sa_wall_ext_eps2_en2, self.sa_wall_ext_epar2)),
            Some((self.sa_floor_ext_eps2_en2, self.sa_floor_ext_epar2)),
            None,
        )
    }

    pub(crate) fn eval(
        &self,
        p: &TlsParams,
        d_override: Option<f64>,
        r0_plateau_check: Option<R0PlateauCheck>,
    ) -> TlsReport {
        let d_film = d_override.or(p.d).unwrap_or(self.d_film_default);
        let r = self.eval_core(p, d_film);

        let p_ma = r.p_ma_interior + r.p_ma_edge;
        let p_ms = r.p_ms_interior + r.p_ms_edge;
        let p_sa = r.p_sa_interior + r.p_sa_edge;
        let p_total = p_ma + p_ms + p_sa;
        let q_tls = if r.loss_tan_total > 0.0 { 1.0 / r.loss_tan_total } else { f64::INFINITY };

        let edge_singularity_underresolved = !self.has_qp_enrichment
            && !self.has_resolved_3d_step
            && self.has_perimeter
            && self.h_edge_mean_m > 5.0 * d_film;

        let mut conv = json!({
            "dim": 3,
            "mode": if self.has_resolved_3d_step {
                "resolved_3d_interface_integral"
            } else {
                "matched_asymptotic_edge_tube_3d"
            },
            "d_film_m": d_film,
            "r0_m": self.r0,
            "h_edge_mean_m": self.h_edge_mean_m,
            "perimeter_segments": self.perimeter_segments,
            "perimeter_len_m": self.perimeter_len_m,
            "u_tube_J": self.u_tube_j,
            "i_edge": self.i_edge,
            "edge_singularity_underresolved": edge_singularity_underresolved,
        });
        if let Some(htr) = p.trench_depth_m {
            conv["trench_depth_m"] = json!(htr);
        }
        if edge_singularity_underresolved {
            let field_desc = if self.is_p1_field { "P1" } else { "Un-enriched P2" };
            conv["warning"] = json!(format!(
                "{field_desc} electric field on coarse sheet perimeter (h_edge_mean = {:.3e} m > 5 * d_film = {:.3e} m) under-resolves the r^(-1/2) edge singularity; use order=2 with singular_edges='quarter_point' on dfs electrostatic, or call analyse('tls_participation', ...) with 'electrostatic_physics' or 'modal_voltages' for calibrated absolute Q_TLS / T1_TLS",
                self.h_edge_mean_m,
                5.0 * d_film
            ));
        }

        let distance_profile = (!self.bins.is_empty()).then(|| {
            let denom = (self.c_e * EPS0 * PI * (self.eps_sub + 1.0) * self.r0).max(1e-300);
            self.bins
                .iter()
                .map(|b| {
                    let i_edge_b = if self.r0 > 0.0 { b.u_tube_j / denom } else { 0.0 };
                    let br = self.eval_terms_with(
                        p,
                        d_film,
                        i_edge_b,
                        b.ma_ext_eps2_en2,
                        b.ma_ext_epar2,
                        b.ma_col_eps2_en2,
                        b.ma_col_epar2,
                        b.ms_ext_eps2_en2,
                        b.ms_ext_epar2,
                        b.ms_col_eps2_en2,
                        b.ms_col_epar2,
                        b.sa_ext_eps2_en2,
                        b.sa_ext_epar2,
                        b.sa_col_eps2_en2,
                        b.sa_col_epar2,
                        None,
                        None,
                        None,
                        Some(&b.overrides),
                    );
                    let b_ma = br.p_ma_interior + br.p_ma_edge;
                    let b_ms = br.p_ms_interior + br.p_ms_edge;
                    let b_sa = br.p_sa_interior + br.p_sa_edge;
                    TlsDistanceBin {
                        radius_m: b.radius_m,
                        p_ma: b_ma,
                        p_ms: b_ms,
                        p_sa: b_sa,
                        p_total: b_ma + b_ms + b_sa,
                    }
                })
                .collect()
        });

        TlsReport {
            solution: self.solution,
            u_elec_j: self.u_elec_j,
            p_ma,
            p_ms,
            p_sa,
            p_total,
            loss_tan_total: r.loss_tan_total,
            q_tls,
            edge_cutoff_m: self.r0,
            r0_m: self.r0,
            h_edge_mean_m: self.h_edge_mean_m,
            i_edge: self.i_edge,
            p_ma_interior: r.p_ma_interior,
            p_ms_interior: r.p_ms_interior,
            p_sa_interior: r.p_sa_interior,
            p_ma_edge: r.p_ma_edge,
            p_ms_edge: r.p_ms_edge,
            p_sa_edge: r.p_sa_edge,
            p_sa_top: r.p_sa_top,
            p_sa_wall: r.p_sa_wall,
            p_sa_floor: r.p_sa_floor,
            convergence_check: conv,
            r0_plateau_check,
            distance_profile,
        }
    }
}

#[derive(Clone, Debug)]
pub(crate) enum PreparedTls {
    Dim2(PreparedTls2d),
    Dim3(PreparedTls3d),
}

impl PreparedTls {
    pub(crate) fn eval(&self, p: &TlsParams, d_override: Option<f64>) -> TlsReport {
        match self {
            PreparedTls::Dim2(d2) => d2.eval(p),
            PreparedTls::Dim3(d3) => d3.eval(p, d_override, None),
        }
    }

    pub(crate) fn default_d_film(&self) -> Option<f64> {
        match self {
            PreparedTls::Dim2(_) => None,
            PreparedTls::Dim3(d3) => Some(d3.d_film_default),
        }
    }
}

fn cell_bbox_diag(disc: &MixedDiscretisation, v: &[u32]) -> f64 {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for &vi in v {
        let p = pt3(disc, vi);
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    norm3(sub3(hi, lo))
}

fn integrate_tls_3d(
    disc: &MixedDiscretisation,
    ef: &EFieldAccessor<'_>,
    meta: &TlsMeta,
    p: &TlsParams,
    c_e: f64,
    is_p1_field: bool,
    with_plateau_samples: bool,
) -> Result<(PreparedTls3d, Option<(PreparedTls3d, PreparedTls3d)>), Error> {
    let rules3 = quad_rules_mixed_table(4);
    let mut shapes3_by_ct: [Vec<Vec<f64>>; 5] = Default::default();
    for ct in [CellType::Tet, CellType::Prism, CellType::Hex] {
        let idx = ct.code() as usize;
        shapes3_by_ct[idx] = rules3[idx].pts.iter().map(|xi| lagrange_shape(ct, ef.space, xi).0).collect();
    }
    let nc = disc.n_cells();

    let cell_eps: Vec<f64> =
        (0..nc).map(|ci| meta.domain_eps_r.get(&disc.cell_labels[ci]).copied().unwrap_or(1.0)).collect();
    let eps_sub = cell_eps.iter().copied().filter(|&e| e > 1.5).fold(p.eps_ms, f64::max);
    let eps_vac = 1.0_f64;

    // 1. Bulk electric energy U_elec
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut u_elec_j = 0.0;
    let mut cell_energy = vec![0.0; nc];
    let mut cell_vol = vec![0.0; nc];
    for ci in 0..nc {
        let ct = disc.cell_type(ci);
        let idx = ct.code() as usize;
        let rule = &rules3[idx];
        let shapes = &shapes3_by_ct[idx];
        let iso = IsoparametricCell::from_mesh(disc, ci);
        let mut e2_vol = 0.0;
        let mut vol_acc = 0.0;
        for (q, sh) in shapes.iter().enumerate() {
            let e = ef.eval_with_shapes(ci, sh);
            let jac = iso.eval_into(&rule.pts[q], &mut sn, &mut sdn);
            let dvol = rule.w[q] * jac.det.abs();
            vol_acc += dvol;
            e2_vol += dvol * norm_sq3(&e);
        }
        cell_vol[ci] = vol_acc;
        let ue = c_e * EPS0 * cell_eps[ci] * e2_vol;
        cell_energy[ci] = ue;
        u_elec_j += ue;
    }
    if u_elec_j <= 0.0 {
        return Err(Error::invalid("3D electric field has zero stored energy"));
    }

    // 2. Detect sheet facets, SA facets, and build flat 3D AABB BVH over singular perimeter
    let perim = detect_sheet_perimeter_3d(disc, meta, &cell_eps);
    let d_film =
        p.d.or_else(|| meta.sheet_thickness_m.values().copied().find(|&t| t > 0.0))
            .or(perim.inferred_cavity_thickness)
            .unwrap_or(100.0e-9);
    let r0 = if perim.has_resolved_3d_step || perim.bvh.is_empty() {
        0.0
    } else {
        p.edge_cutoff.unwrap_or_else(|| (1.15 * perim.h_edge_mean).max(4.0 * d_film))
    };

    // Precompute quadrature rules once so an opt-in R_0 plateau check reuses BVH & quadrature tables.
    let tri_far = facet_rule_mixed(FacetType::Tri3, 4);
    let quad_far = facet_rule_mixed(FacetType::Quad4, 4);
    let sub_tri = subdivided_tri_quad(12);
    let sub_quad = subdivided_quad_quad(12);
    let mut sub_cell_by_ct: [Vec<([f64; 3], f64)>; 5] = Default::default();
    let mut sub_shapes_by_ct: [Vec<Vec<f64>>; 5] = Default::default();
    if !perim.bvh.is_empty() && r0 > 0.0 {
        for ct in [CellType::Tet, CellType::Prism, CellType::Hex] {
            let idx = ct.code() as usize;
            let pts = subdivided_cell_quad(ct, 4);
            sub_shapes_by_ct[idx] = pts.iter().map(|(xi, _)| lagrange_shape(ct, ef.space, xi).0).collect();
            sub_cell_by_ct[idx] = pts;
        }
    }

    let dist_eval = p.distance_profile.as_ref().map(|dp| DistanceEvaluator::build(disc, &dp.origin)).transpose()?;

    let integrate_at_r0 = |r0_val: f64| -> PreparedTls3d {
        let r0_sq = r0_val * r0_val;
        let half_r0_sq = (0.5 * r0_val) * (0.5 * r0_val);
        let mut s_sh = Vec::new();
        let mut s_dsh = Vec::new();

        let mut integrate_surface_face = |face: &Face3D,
                                          ci: usize,
                                          iface_kind: u8,
                                          eps_c: f64,
                                          bucket_idx: Option<usize>,
                                          bins: &mut [Tls3dBinAccum],
                                          dist_ev: Option<&DistanceEvaluator>|
         -> (f64, f64, f64, f64) {
            let vs = face.slice();
            let (n_hat_flat, flat_area) = face_normal_area(disc, vs);
            if flat_area <= 0.0 {
                return (0.0, 0.0, 0.0, 0.0);
            }
            let h_face = flat_area.sqrt();
            let min_v_dist = if perim.bvh.is_empty() {
                f64::INFINITY
            } else {
                vs.iter().map(|&vi| perim.bvh.min_dist(pt3(disc, vi))).fold(f64::INFINITY, f64::min)
            };

            let mut ext_en2 = 0.0;
            let mut ext_epar2 = 0.0;
            let mut col_en2 = 0.0;
            let mut col_epar2 = 0.0;
            let ct = disc.cell_type(ci);
            let eps2 = eps_c * eps_c;

            let mut eval_point = |x_pt: [f64; 3], uv: [f64; 2], n_hat: [f64; 3], wq: f64, is_ext: bool| {
                let Some(xi) = facet_vertices_to_cell_ref(disc, ci, vs, uv) else {
                    return;
                };
                lagrange_shape_into(ct, ef.space, &xi, &mut s_sh, &mut s_dsh);
                let e = ef.eval_with_shapes(ci, &s_sh);
                let en = e[0].scale(n_hat[0]) + e[1].scale(n_hat[1]) + e[2].scale(n_hat[2]);
                let en2 = en.norm_sqr();
                let epar2 = (norm_sq3(&e) - en2).max(0.0);
                let w_en2 = wq * en2;
                let w_epar2 = wq * epar2;
                if is_ext {
                    ext_en2 += w_en2;
                    ext_epar2 += w_epar2;
                } else {
                    col_en2 += w_en2;
                    col_epar2 += w_epar2;
                }
                if !bins.is_empty() {
                    let dist = dist_ev.map_or(0.0, |de| de.dist(disc, x_pt, Some(ci)));
                    for b in bins.iter_mut() {
                        if dist <= b.radius_m {
                            if let Some(bidx) = bucket_idx {
                                if b.overrides.len() <= bidx {
                                    b.overrides.resize(bidx + 1, OverrideAccum::default());
                                }
                                if is_ext {
                                    b.overrides[bidx].ext_eps2_en2 += eps2 * w_en2;
                                    b.overrides[bidx].ext_epar2 += w_epar2;
                                } else {
                                    b.overrides[bidx].col_eps2_en2 += eps2 * w_en2;
                                    b.overrides[bidx].col_epar2 += w_epar2;
                                }
                            } else {
                                match (iface_kind, is_ext) {
                                    (0, true) => {
                                        b.ma_ext_eps2_en2 += eps2 * w_en2;
                                        b.ma_ext_epar2 += w_epar2;
                                    }
                                    (0, false) => {
                                        b.ma_col_eps2_en2 += eps2 * w_en2;
                                        b.ma_col_epar2 += w_epar2;
                                    }
                                    (1, true) => {
                                        b.ms_ext_eps2_en2 += eps2 * w_en2;
                                        b.ms_ext_epar2 += w_epar2;
                                    }
                                    (1, false) => {
                                        b.ms_col_eps2_en2 += eps2 * w_en2;
                                        b.ms_col_epar2 += w_epar2;
                                    }
                                    (_, true) => {
                                        b.sa_ext_eps2_en2 += eps2 * w_en2;
                                        b.sa_ext_epar2 += w_epar2;
                                    }
                                    (_, false) => {
                                        b.sa_col_eps2_en2 += eps2 * w_en2;
                                        b.sa_col_epar2 += w_epar2;
                                    }
                                }
                            }
                        }
                    }
                }
            };

            if vs.len() == 3 {
                let (p0, p1, p2) = (pt3(disc, vs[0]), pt3(disc, vs[1]), pt3(disc, vs[2]));
                let e01 = disc.edge_index(vs[0], vs[1]).and_then(|eid| disc.edge_node(eid));
                let e02 = disc.edge_index(vs[0], vs[2]).and_then(|eid| disc.edge_node(eid));
                let e12 = disc.edge_index(vs[1], vs[2]).and_then(|eid| disc.edge_node(eid));
                let cnodes = if e01.is_some() || e02.is_some() || e12.is_some() {
                    let mid = |opt: Option<[f64; 3]>, a: [f64; 3], b: [f64; 3]| {
                        opt.unwrap_or([0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])])
                    };
                    Some([p0, p1, p2, mid(e01, p0, p1), mid(e02, p0, p2), mid(e12, p1, p2)])
                } else {
                    None
                };
                let tri_geom = |uv: [f64; 2]| -> ([f64; 3], f64, [f64; 3]) {
                    if let Some(nodes) = &cnodes {
                        let (phi, dphi) = facet_lagrange_shape(FacetType::Tri3, LagrangeSpace::Order2Serendipity, &uv);
                        let (mut x, mut t0, mut t1) = ([0.0; 3], [0.0; 3], [0.0; 3]);
                        for (a, node) in nodes.iter().enumerate() {
                            for k in 0..3 {
                                x[k] += phi[a] * node[k];
                                t0[k] += dphi[a][0] * node[k];
                                t1[k] += dphi[a][1] * node[k];
                            }
                        }
                        let nr = cross3(t0, t1);
                        let nl = norm3(nr);
                        if nl > 1e-30 {
                            (x, nl, [nr[0] / nl, nr[1] / nl, nr[2] / nl])
                        } else {
                            (x, 2.0 * flat_area, n_hat_flat)
                        }
                    } else {
                        let l0 = 1.0 - uv[0] - uv[1];
                        let x = [
                            l0 * p0[0] + uv[0] * p1[0] + uv[1] * p2[0],
                            l0 * p0[1] + uv[0] * p1[1] + uv[1] * p2[1],
                            l0 * p0[2] + uv[0] * p1[2] + uv[1] * p2[2],
                        ];
                        (x, 2.0 * flat_area, n_hat_flat)
                    }
                };
                if min_v_dist > r0_val + 1.5 * h_face {
                    for (&uv, &w_ref) in tri_far.pts.iter().zip(&tri_far.w) {
                        let (x, ds, n_hat) = tri_geom(uv);
                        eval_point(x, uv, n_hat, w_ref * ds, true);
                    }
                } else {
                    for &(l2, w_bary) in &sub_tri {
                        let uv = [l2[1], l2[2]];
                        let (x, ds, n_hat) = tri_geom(uv);
                        let dist_sq = perim.bvh.min_dist_sq(x);
                        if dist_sq <= half_r0_sq {
                            continue;
                        }
                        eval_point(x, uv, n_hat, w_bary * 0.5 * ds, dist_sq > r0_sq);
                    }
                }
            } else if vs.len() == 4 {
                let p = [pt3(disc, vs[0]), pt3(disc, vs[1]), pt3(disc, vs[2]), pt3(disc, vs[3])];
                let qfn = disc.quad_face_index([vs[0], vs[1], vs[2], vs[3]]).and_then(|id| disc.quad_face_node(id));
                let emids = [
                    disc.edge_index(vs[0], vs[1]).and_then(|e| disc.edge_node(e)),
                    disc.edge_index(vs[1], vs[2]).and_then(|e| disc.edge_node(e)),
                    disc.edge_index(vs[2], vs[3]).and_then(|e| disc.edge_node(e)),
                    disc.edge_index(vs[3], vs[0]).and_then(|e| disc.edge_node(e)),
                ];
                let (f_space, qnodes) = if qfn.is_some() || emids.iter().any(Option::is_some) {
                    let mut ns = p.to_vec();
                    for (k, &(i, j)) in femcore::mesh::mixed::QUAD_EDGES.iter().enumerate() {
                        ns.push(emids[k].unwrap_or([
                            0.5 * (p[i][0] + p[j][0]),
                            0.5 * (p[i][1] + p[j][1]),
                            0.5 * (p[i][2] + p[j][2]),
                        ]));
                    }
                    if let Some(c) = qfn {
                        ns.push(c);
                        (LagrangeSpace::Order2Tensor, ns)
                    } else {
                        (LagrangeSpace::Order2Serendipity, ns)
                    }
                } else {
                    (LagrangeSpace::Order1, p.to_vec())
                };
                let quad_geom = |uv: [f64; 2]| -> ([f64; 3], f64, [f64; 3]) {
                    let (phi, dphi) = facet_lagrange_shape(FacetType::Quad4, f_space, &uv);
                    let (mut x, mut t0, mut t1) = ([0.0; 3], [0.0; 3], [0.0; 3]);
                    for (a, node) in qnodes.iter().enumerate() {
                        for k in 0..3 {
                            x[k] += phi[a] * node[k];
                            t0[k] += dphi[a][0] * node[k];
                            t1[k] += dphi[a][1] * node[k];
                        }
                    }
                    let nr = cross3(t0, t1);
                    let ds = norm3(nr);
                    if ds > 1e-30 {
                        (x, ds, [nr[0] / ds, nr[1] / ds, nr[2] / ds])
                    } else {
                        (x, 0.25 * flat_area, n_hat_flat)
                    }
                };
                if min_v_dist > r0_val + 1.5 * h_face {
                    for (&uv, &w_ref) in quad_far.pts.iter().zip(&quad_far.w) {
                        let (x, ds, n_hat) = quad_geom(uv);
                        eval_point(x, uv, n_hat, w_ref * ds, true);
                    }
                } else {
                    for &(uv, w_ref) in &sub_quad {
                        let (x, ds, n_hat) = quad_geom(uv);
                        let dist_sq = perim.bvh.min_dist_sq(x);
                        if dist_sq <= half_r0_sq {
                            continue;
                        }
                        eval_point(x, uv, n_hat, w_ref * ds, dist_sq > r0_sq);
                    }
                }
            }
            (ext_en2, ext_epar2, col_en2, col_epar2)
        };

        let (mut ma_ext_eps2_en2, mut ma_ext_epar2, mut ma_col_eps2_en2, mut ma_col_epar2) = (0.0, 0.0, 0.0, 0.0);
        let (mut ms_ext_eps2_en2, mut ms_ext_epar2, mut ms_col_eps2_en2, mut ms_col_epar2) = (0.0, 0.0, 0.0, 0.0);
        let (mut sa_ext_eps2_en2, mut sa_ext_epar2, mut sa_col_eps2_en2, mut sa_col_epar2) = (0.0, 0.0, 0.0, 0.0);
        let (mut sa_top_ext_eps2_en2, mut sa_top_ext_epar2) = (0.0, 0.0);
        let (mut sa_wall_ext_eps2_en2, mut sa_wall_ext_epar2) = (0.0, 0.0);
        let (mut sa_floor_ext_eps2_en2, mut sa_floor_ext_epar2) = (0.0, 0.0);
        let mut override_buckets: Vec<TlsOverrideBucket> = Vec::new();
        let mut bins: Vec<Tls3dBinAccum> = p
            .distance_profile
            .as_ref()
            .filter(|_| !with_plateau_samples || (r0_val - r0).abs() <= 1e-18)
            .map(|dp| dp.radii_m.iter().map(|&r| Tls3dBinAccum { radius_m: r, ..Default::default() }).collect())
            .unwrap_or_default();
        let dist_ev = dist_eval.as_ref();

        for (key, (face, _)) in &perim.sheet_faces {
            let Some(cells) = perim.face_to_cells.get(key) else { continue };
            let b_labs = perim.face_labels.get(key).map(Vec::as_slice).unwrap_or(&[]);
            for &ci in cells {
                let eps_c = cell_eps[ci];
                let kind_u8 = if eps_c <= 1.5 { 0u8 } else { 1u8 };
                let kind = if eps_c <= 1.5 { IfaceKind::Ma } else { IfaceKind::Ms };
                let bidx = p
                    .resolve_facet_override(kind, None, b_labs, &[disc.cell_labels[ci]])
                    .map(|ov| push_override_bucket_idx(&mut override_buckets, kind, None, ov));
                let (ext_en2, ext_epar2, col_en2, col_epar2) =
                    integrate_surface_face(face, ci, kind_u8, eps_c, bidx, &mut bins, dist_ev);
                let eps2 = eps_c * eps_c;
                if let Some(bi) = bidx {
                    let tot = &mut override_buckets[bi].total;
                    tot.ext_eps2_en2 += eps2 * ext_en2;
                    tot.ext_epar2 += ext_epar2;
                    tot.col_eps2_en2 += eps2 * col_en2;
                    tot.col_epar2 += col_epar2;
                } else if eps_c <= 1.5 {
                    ma_ext_eps2_en2 += eps2 * ext_en2;
                    ma_ext_epar2 += ext_epar2;
                    ma_col_eps2_en2 += eps2 * col_en2;
                    ma_col_epar2 += col_epar2;
                } else {
                    ms_ext_eps2_en2 += eps2 * ext_en2;
                    ms_ext_epar2 += ext_epar2;
                    ms_col_eps2_en2 += eps2 * col_en2;
                    ms_col_epar2 += col_epar2;
                }
            }
        }

        for (key, face, c_sub, zone) in &perim.sa_faces {
            let Some(cells) = perim.face_to_cells.get(key) else { continue };
            if let Some(&c_vac) = cells.iter().find(|&&ci| cell_eps[ci] <= 1.5) {
                let eps_c = cell_eps[c_vac];
                let b_labs = perim.face_labels.get(key).map(Vec::as_slice).unwrap_or(&[]);
                let bidx = p
                    .resolve_facet_override(
                        IfaceKind::Sa,
                        Some(*zone),
                        b_labs,
                        &[disc.cell_labels[*c_sub], disc.cell_labels[c_vac]],
                    )
                    .map(|ov| push_override_bucket_idx(&mut override_buckets, IfaceKind::Sa, Some(*zone), ov));
                let (ext_en2, ext_epar2, col_en2, col_epar2) =
                    integrate_surface_face(face, c_vac, 2u8, eps_c, bidx, &mut bins, dist_ev);
                let eps2 = eps_c * eps_c;
                if let Some(bi) = bidx {
                    let tot = &mut override_buckets[bi].total;
                    tot.ext_eps2_en2 += eps2 * ext_en2;
                    tot.ext_epar2 += ext_epar2;
                    tot.col_eps2_en2 += eps2 * col_en2;
                    tot.col_epar2 += col_epar2;
                } else {
                    let e2_n = eps2 * ext_en2;
                    sa_ext_eps2_en2 += e2_n;
                    sa_ext_epar2 += ext_epar2;
                    sa_col_eps2_en2 += eps2 * col_en2;
                    sa_col_epar2 += col_epar2;
                    match zone {
                        SaZone::Top => {
                            sa_top_ext_eps2_en2 += e2_n;
                            sa_top_ext_epar2 += ext_epar2;
                        }
                        SaZone::Wall => {
                            sa_wall_ext_eps2_en2 += e2_n;
                            sa_wall_ext_epar2 += ext_epar2;
                        }
                        SaZone::Floor => {
                            sa_floor_ext_eps2_en2 += e2_n;
                            sa_floor_ext_epar2 += ext_epar2;
                        }
                    }
                }
            }
        }

        let mut i_edge_val = 0.0;
        let mut u_tube_val = 0.0;
        if !perim.bvh.is_empty() && r0_val > 0.0 {
            for ci in 0..nc {
                let ct = disc.cell_type(ci);
                let idx = ct.code() as usize;
                let v = disc.cell(ci);
                let mut d_min = f64::INFINITY;
                let mut d_max = 0.0_f64;
                let mut o_min = f64::INFINITY;
                let mut o_max = 0.0_f64;
                for &vi in v {
                    let p3 = pt3(disc, vi);
                    let d = perim.bvh.min_dist(p3);
                    d_min = d_min.min(d);
                    d_max = d_max.max(d);
                    if !bins.is_empty() {
                        let od = dist_ev.map_or(0.0, |de| de.dist(disc, p3, Some(ci)));
                        o_min = o_min.min(od);
                        o_max = o_max.max(od);
                    }
                }
                let h_cell = if ct == CellType::Tet { (6.0 * cell_vol[ci]).cbrt() } else { cell_bbox_diag(disc, v) };
                if d_min > r0_val + h_cell {
                    continue;
                }
                let (eff_min, eff_max) = if dist_ev.is_none_or(DistanceEvaluator::is_point) {
                    (o_min, o_max)
                } else {
                    ((o_min - h_cell).max(0.0), o_max + h_cell)
                };
                if d_max <= r0_val {
                    u_tube_val += cell_energy[ci];
                    if !bins.is_empty() {
                        let need_sub = bins.iter().any(|b| b.radius_m >= eff_min && b.radius_m < eff_max);
                        for b in &mut bins {
                            if eff_max <= b.radius_m {
                                b.u_tube_j += cell_energy[ci];
                            }
                        }
                        if need_sub {
                            let iso = IsoparametricCell::from_mesh(disc, ci);
                            let base_scale = c_e * EPS0 * cell_eps[ci];
                            let sub_pts = &sub_cell_by_ct[idx];
                            let sub_shapes = &sub_shapes_by_ct[idx];
                            for (q, &(xi, w_ref)) in sub_pts.iter().enumerate() {
                                let jac = iso.eval_into(&xi, &mut s_sh, &mut s_dsh);
                                let od = dist_ev.map_or(0.0, |de| de.dist(disc, jac.x, Some(ci)));
                                let e = ef.eval_with_shapes(ci, &sub_shapes[q]);
                                let ue_pt = base_scale * jac.det.abs() * w_ref * norm_sq3(&e);
                                for b in &mut bins {
                                    if b.radius_m >= eff_min && b.radius_m < eff_max && od <= b.radius_m {
                                        b.u_tube_j += ue_pt;
                                    }
                                }
                            }
                        }
                    }
                } else {
                    let iso = IsoparametricCell::from_mesh(disc, ci);
                    let base_scale = c_e * EPS0 * cell_eps[ci];
                    let sub_pts = &sub_cell_by_ct[idx];
                    let sub_shapes = &sub_shapes_by_ct[idx];
                    for (q, &(xi, w_ref)) in sub_pts.iter().enumerate() {
                        let jac = iso.eval_into(&xi, &mut s_sh, &mut s_dsh);
                        if perim.bvh.min_dist_sq(jac.x) <= r0_sq {
                            let e = ef.eval_with_shapes(ci, &sub_shapes[q]);
                            let ue_pt = base_scale * jac.det.abs() * w_ref * norm_sq3(&e);
                            u_tube_val += ue_pt;
                            if !bins.is_empty() {
                                let od = dist_ev.map_or(0.0, |de| de.dist(disc, jac.x, Some(ci)));
                                for b in &mut bins {
                                    if od <= b.radius_m {
                                        b.u_tube_j += ue_pt;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            i_edge_val = u_tube_val / (c_e * EPS0 * PI * (eps_sub + eps_vac) * r0_val).max(1e-300);
        }

        PreparedTls3d {
            solution: p.solution,
            u_elec_j,
            c_e,
            eps_sub,
            d_film_default: d_film,
            r0: r0_val,
            has_resolved_3d_step: perim.has_resolved_3d_step,
            has_perimeter: !perim.bvh.is_empty(),
            perimeter_segments: perim.bvh.len(),
            perimeter_len_m: perim.total_perim_len,
            h_edge_mean_m: perim.h_edge_mean,
            is_p1_field,
            has_qp_enrichment: !is_p1_field && !disc.qp_edge_list().is_empty(),
            u_tube_j: u_tube_val,
            i_edge: i_edge_val,
            ma_ext_eps2_en2,
            ma_ext_epar2,
            ma_col_eps2_en2,
            ma_col_epar2,
            ms_ext_eps2_en2,
            ms_ext_epar2,
            ms_col_eps2_en2,
            ms_col_epar2,
            sa_ext_eps2_en2,
            sa_ext_epar2,
            sa_col_eps2_en2,
            sa_col_epar2,
            sa_top_ext_eps2_en2,
            sa_top_ext_epar2,
            sa_wall_ext_eps2_en2,
            sa_wall_ext_epar2,
            sa_floor_ext_eps2_en2,
            sa_floor_ext_epar2,
            override_buckets,
            bins,
        }
    };

    let nominal = integrate_at_r0(r0);
    let plateau_pair = if with_plateau_samples && r0 > 0.0 && !perim.bvh.is_empty() {
        Some((integrate_at_r0(0.75 * r0), integrate_at_r0(1.25 * r0)))
    } else {
        None
    };
    Ok((nominal, plateau_pair))
}

fn build_r0_plateau_check(
    nominal: &PreparedTls3d,
    plateau_pair: Option<(PreparedTls3d, PreparedTls3d)>,
    p: &TlsParams,
) -> Option<R0PlateauCheck> {
    if !p.check_r0_plateau {
        return None;
    }
    let d_film = nominal.d_film_default;
    let r0 = nominal.r0;
    let r_nom = nominal.eval_core(p, d_film);
    let p_total = r_nom.p_ma_interior
        + r_nom.p_ms_interior
        + r_nom.p_sa_interior
        + r_nom.p_ma_edge
        + r_nom.p_ms_edge
        + r_nom.p_sa_edge;
    let q_tls = if r_nom.loss_tan_total > 0.0 { 1.0 / r_nom.loss_tan_total } else { f64::INFINITY };
    if let Some((prep_lo, prep_hi)) = plateau_pair {
        let r_lo = prep_lo.eval_core(p, d_film);
        let p_lo = r_lo.p_ma_interior
            + r_lo.p_ms_interior
            + r_lo.p_sa_interior
            + r_lo.p_ma_edge
            + r_lo.p_ms_edge
            + r_lo.p_sa_edge;
        let q_lo = if r_lo.loss_tan_total > 0.0 { 1.0 / r_lo.loss_tan_total } else { f64::INFINITY };
        let r_hi = prep_hi.eval_core(p, d_film);
        let p_hi = r_hi.p_ma_interior
            + r_hi.p_ms_interior
            + r_hi.p_sa_interior
            + r_hi.p_ma_edge
            + r_hi.p_ms_edge
            + r_hi.p_sa_edge;
        let q_hi = if r_hi.loss_tan_total > 0.0 { 1.0 / r_hi.loss_tan_total } else { f64::INFINITY };
        let p_min = p_lo.min(p_total).min(p_hi);
        let p_max = p_lo.max(p_total).max(p_hi);
        let max_rel_spread = (p_max - p_min) / p_total.max(1e-30);
        Some(R0PlateauCheck {
            applicable: true,
            r0_values_m: vec![prep_lo.r0, r0, prep_hi.r0],
            p_total_values: vec![p_lo, p_total, p_hi],
            q_tls_values: vec![q_lo, q_tls, q_hi],
            max_rel_spread,
            is_plateau_stable: max_rel_spread <= 0.05,
        })
    } else {
        Some(R0PlateauCheck {
            applicable: false,
            r0_values_m: vec![r0],
            p_total_values: vec![p_total],
            q_tls_values: vec![q_tls],
            max_rel_spread: 0.0,
            is_plateau_stable: true,
        })
    }
}

fn run_tls_3d(
    disc: &MixedDiscretisation,
    ef: &EFieldAccessor<'_>,
    meta: &TlsMeta,
    p: &TlsParams,
    c_e: f64,
    is_p1_field: bool,
) -> Result<TlsReport, Error> {
    let (nominal, plateau_pair) = integrate_tls_3d(disc, ef, meta, p, c_e, is_p1_field, p.check_r0_plateau)?;
    let r0_plateau_check = build_r0_plateau_check(&nominal, plateau_pair, p);
    Ok(nominal.eval(p, None, r0_plateau_check))
}

fn synthesize_linear_combination_solution(
    solutions: &[Solution],
    weights: &[f64],
    disc: &MixedDiscretisation,
) -> Result<Solution, Error> {
    if weights.is_empty() || weights.len() > solutions.len() {
        return Err(Error::invalid(format!(
            "terminal voltage vector length {} must be in 1..={} (number of terminal solutions)",
            weights.len(),
            solutions.len()
        )));
    }
    if weights.iter().any(|w| !w.is_finite()) {
        return Err(Error::NonFinite("terminal voltage weights must be finite numbers".into()));
    }

    let first_ef = EFieldAccessor::new(&solutions[0], disc)?;
    let nloc = first_ef.nloc;
    let total_len = disc.n_cells() * nloc;

    let mut ex_re = vec![0.0; total_len];
    let mut ey_re = if first_ef.ey.is_some() { Some(vec![0.0; total_len]) } else { None };
    let mut ez_re = vec![0.0; total_len];

    for (i, &w) in weights.iter().enumerate() {
        if w == 0.0 {
            continue;
        }
        let ef_i = EFieldAccessor::new(&solutions[i], disc)?;
        if ef_i.nloc != nloc {
            return Err(Error::invalid("terminal solutions have mismatched finite-element order / nloc"));
        }
        for (dst, &src) in ex_re.iter_mut().zip(ef_i.ex.re.iter()) {
            *dst += w * src;
        }
        if let (Some(ey_dst), Some(ey_src)) = (ey_re.as_mut(), ef_i.ey) {
            for (dst, &src) in ey_dst.iter_mut().zip(ey_src.re.iter()) {
                *dst += w * src;
            }
        }
        for (dst, &src) in ez_re.iter_mut().zip(ef_i.ez.re.iter()) {
            *dst += w * src;
        }
    }

    let ez_name = first_ef.ez.name.clone();
    let unit = first_ef.ex.unit.clone();
    let mut cell_fields =
        vec![CellField { name: "Ex".into(), unit: unit.clone(), nloc, re: ex_re, im: Vec::new(), sample_order: None }];
    if let Some(ey) = ey_re {
        cell_fields.push(CellField {
            name: "Ey".into(),
            unit: unit.clone(),
            nloc,
            re: ey,
            im: Vec::new(),
            sample_order: None,
        });
    }
    cell_fields.push(CellField { name: ez_name, unit, nloc, re: ez_re, im: Vec::new(), sample_order: None });

    Ok(Solution { cell_fields, ..Default::default() })
}

/// Evaluates per-mode dielectric TLS participation (`p_MA`, `p_MS`, `p_SA`, `Q_TLS`) and TLS-limited relaxation
/// lifetime (`T1_TLS_s = Q_TLS / (2 pi f_m)`) by forming unit-terminal linear field combinations
/// `E_m(x) = \sum_i V_{m,i} E^(i)(x)` on a fine electrostatic mesh (`FR-32`).
pub(crate) struct PreparedQuasiMode {
    pub(crate) mode: usize,
    pub(crate) freq_hz: f64,
    pub(crate) terminal_voltages_v: Vec<f64>,
    pub(crate) prepared: PreparedTls,
    pub(crate) params: TlsParams,
    pub(crate) r0_plateau_check: Option<R0PlateauCheck>,
}

pub(crate) fn prepare_quasi_electrostatic_tls(
    electro_mesh: &Mesh,
    electro_result: &SolveResult,
    modal_voltages: &[Vec<f64>],
    modal_freqs_hz: &[f64],
    params: &Value,
) -> Result<Vec<PreparedQuasiMode>, Error> {
    prepare_quasi_electrostatic_tls_inner(electro_mesh, electro_result, modal_voltages, modal_freqs_hz, params, false)
}

fn prepare_quasi_electrostatic_tls_inner(
    electro_mesh: &Mesh,
    electro_result: &SolveResult,
    modal_voltages: &[Vec<f64>],
    modal_freqs_hz: &[f64],
    params: &Value,
    compute_plateau: bool,
) -> Result<Vec<PreparedQuasiMode>, Error> {
    if modal_voltages.is_empty() {
        return Err(Error::invalid("modal_voltages must contain at least one mode voltage vector"));
    }
    if modal_freqs_hz.len() != modal_voltages.len() {
        return Err(Error::invalid(format!(
            "modal_freqs_hz length ({}) must match modal_voltages length ({})",
            modal_freqs_hz.len(),
            modal_voltages.len()
        )));
    }
    if electro_result.solutions.is_empty() {
        return Err(Error::invalid(
            "electro_result has no electric-field solutions (run dfs electrostatic with save_fields=true)",
        ));
    }

    let meta = TlsMeta::of(electro_result).unwrap_or_default();
    let p = TlsParams::from_json(params, &meta)?;
    let disc = crate::resolve_result_mixed(electro_mesh, electro_result)?;
    if disc.dim != electro_result.dim as usize {
        return Err(Error::invalid(format!("the result is {}D but the mesh is {}D", electro_result.dim, disc.dim)));
    }

    let mut out = Vec::with_capacity(modal_voltages.len());
    for (m_idx, (v_m, &freq_hz)) in modal_voltages.iter().zip(modal_freqs_hz.iter()).enumerate() {
        if !(freq_hz.is_finite() && freq_hz >= 0.0) {
            return Err(Error::invalid(format!(
                "modal_freqs_hz[{m_idx}] must be a non-negative finite frequency in Hz"
            )));
        }
        let synth_sol = synthesize_linear_combination_solution(&electro_result.solutions, v_m, &disc)?;
        let ef = EFieldAccessor::new(&synth_sol, &disc)?;
        let mut p_mode = p.clone();
        p_mode.solution = m_idx;
        let is_p1_field = result_is_order_1(&ef, electro_result);
        let (prepared, r0_plateau_check) = match disc.dim {
            2 => (
                PreparedTls::Dim2(prepare_tls_2d_with_params(
                    &disc,
                    &ef,
                    &meta,
                    0.5,
                    p_mode.distance_profile.as_ref(),
                    Some(&p_mode),
                )?),
                None,
            ),
            3 => {
                let (nominal, plateau_pair) = integrate_tls_3d(
                    &disc,
                    &ef,
                    &meta,
                    &p_mode,
                    0.5,
                    is_p1_field,
                    compute_plateau && p_mode.check_r0_plateau,
                )?;
                let plateau =
                    if compute_plateau { build_r0_plateau_check(&nominal, plateau_pair, &p_mode) } else { None };
                (PreparedTls::Dim3(nominal), plateau)
            }
            d => {
                return Err(Error::invalid(format!(
                    "quasi-electrostatic tls_participation supports 2D and 3D meshes, not {d}D"
                )))
            }
        };
        out.push(PreparedQuasiMode {
            mode: m_idx,
            freq_hz,
            terminal_voltages_v: v_m.clone(),
            prepared,
            params: p_mode,
            r0_plateau_check,
        });
    }
    Ok(out)
}

pub(crate) fn prepare_tls(
    mesh: &Mesh,
    result: &SolveResult,
    params: &Value,
) -> Result<(PreparedTls, TlsParams), Error> {
    let meta = TlsMeta::of(result).unwrap_or_default();
    let p = TlsParams::from_json(params, &meta)?;
    let disc = crate::resolve_result_mixed(mesh, result)?;
    if disc.dim != result.dim as usize {
        return Err(Error::invalid(format!("the result is {}D but the mesh is {}D", result.dim, disc.dim)));
    }
    if p.solution >= result.solutions.len() {
        return Err(Error::invalid(format!(
            "solution index {} is out of bounds (result has {} solution(s))",
            p.solution,
            result.solutions.len()
        )));
    }
    let sol = &result.solutions[p.solution];
    let ef = EFieldAccessor::new(sol, &disc)?;
    let c_e = if result.physics == "ems" { 0.25 } else { 0.5 };
    let is_p1_field = result_is_order_1(&ef, result);
    let prepared = match disc.dim {
        2 => PreparedTls::Dim2(prepare_tls_2d_with_params(
            &disc,
            &ef,
            &meta,
            c_e,
            p.distance_profile.as_ref(),
            Some(&p),
        )?),
        3 => PreparedTls::Dim3(integrate_tls_3d(&disc, &ef, &meta, &p, c_e, is_p1_field, false)?.0),
        d => return Err(Error::invalid(format!("tls_participation supports 2D and 3D meshes, not {d}D"))),
    };
    Ok((prepared, p))
}

pub fn tls_participation_quasi_electrostatic(
    electro_mesh: &Mesh,
    electro_result: &SolveResult,
    modal_voltages: &[Vec<f64>],
    modal_freqs_hz: &[f64],
    params: &Value,
) -> Result<Vec<QuasiElectrostaticTlsMode>, Error> {
    let prepared = prepare_quasi_electrostatic_tls_inner(
        electro_mesh,
        electro_result,
        modal_voltages,
        modal_freqs_hz,
        params,
        true,
    )?;
    let mut out = Vec::with_capacity(prepared.len());
    for item in prepared {
        let mut rep = match &item.prepared {
            PreparedTls::Dim2(d2) => d2.eval(&item.params),
            PreparedTls::Dim3(d3) => d3.eval(&item.params, None, item.r0_plateau_check),
        };
        let t1_tls_s = if item.freq_hz > 0.0 && rep.loss_tan_total > 0.0 && rep.q_tls.is_finite() {
            rep.q_tls / (2.0 * PI * item.freq_hz)
        } else {
            f64::INFINITY
        };
        rep.convergence_check["quasi_electrostatic"] = json!(true);
        rep.convergence_check["freq_Hz"] = json!(item.freq_hz);
        rep.convergence_check["t1_tls_s"] = json!(t1_tls_s);
        out.push(QuasiElectrostaticTlsMode {
            mode: item.mode,
            freq_hz: item.freq_hz,
            terminal_voltages_v: item.terminal_voltages_v,
            report: rep,
            t1_tls_s,
        });
    }
    Ok(out)
}

/// Computes dielectric TLS surface participation with default parameters.
pub fn tls_participation(mesh: &Mesh, result: &SolveResult) -> Result<TlsReport, Error> {
    tls_participation_with_params(mesh, result, &Value::Null)
}

fn run_tls_tagged_layers(
    disc: &MixedDiscretisation,
    ef: &EFieldAccessor<'_>,
    meta: &TlsMeta,
    p: &TlsParams,
    tl: &TaggedLayersSpec,
    c_e: f64,
) -> Result<TlsReport, Error> {
    let rules = quad_rules_mixed_table(4);
    let mut shapes_by_ct: [Vec<Vec<f64>>; 5] = Default::default();
    let cts: &[CellType] =
        if disc.dim == 2 { &[CellType::Tri, CellType::Quad] } else { &[CellType::Tet, CellType::Prism, CellType::Hex] };
    for &ct in cts {
        let idx = ct.code() as usize;
        shapes_by_ct[idx] = rules[idx].pts.iter().map(|xi| lagrange_shape(ct, ef.space, xi).0).collect();
    }

    let mut u_elec_j = 0.0_f64;
    let mut u_ma = 0.0_f64;
    let mut u_ms = 0.0_f64;
    let mut u_sa = 0.0_f64;
    let mut u_loss_weighted = 0.0_f64;
    let (mut ma_cells, mut ms_cells, mut sa_cells) = (0usize, 0usize, 0usize);
    let n_bins = p.distance_profile.as_ref().map_or(0, |d| d.radii_m.len());
    let dist_eval = p.distance_profile.as_ref().map(|dp| DistanceEvaluator::build(disc, &dp.origin)).transpose()?;
    let radii = p.distance_profile.as_ref().map(|d| d.radii_m.as_slice()).unwrap_or(&[]);
    let mut bin_u_ma = vec![0.0_f64; n_bins];
    let mut bin_u_ms = vec![0.0_f64; n_bins];
    let mut bin_u_sa = vec![0.0_f64; n_bins];

    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    for ci in 0..disc.n_cells() {
        let dom = disc.cell_labels[ci];
        let is_ma = tl.ma_labels.contains(&dom);
        let is_ms = tl.ms_labels.contains(&dom);
        let is_sa = tl.sa_labels.contains(&dom);
        if is_ma {
            ma_cells += 1;
        }
        if is_ms {
            ms_cells += 1;
        }
        if is_sa {
            sa_cells += 1;
        }
        let default_eps = if is_ma {
            p.eps_ma
        } else if is_sa {
            p.eps_sa
        } else if is_ms {
            p.eps_ms
        } else {
            1.0
        };
        let reg_ov = p.region_overrides.get(&dom);
        let eps_r = reg_ov
            .and_then(|ov| ov.eps_r)
            .or_else(|| tl.eps_overrides.get(&dom).copied())
            .or_else(|| meta.domain_eps_r.get(&dom).copied())
            .unwrap_or(default_eps);
        let ct = disc.cell_type(ci);
        let idx = ct.code() as usize;
        let iso = IsoparametricCell::from_mesh(disc, ci);
        let rule = &rules[idx];
        let shs = &shapes_by_ct[idx];
        for (q, (xi, &wq)) in rule.pts.iter().zip(&rule.w).enumerate() {
            let jac = iso.eval_into(xi, &mut sn, &mut sdn);
            let e = ef.eval_with_shapes(ci, &shs[q]);
            let ue = c_e * EPS0 * eps_r * jac.det.abs() * wq * norm_sq3(&e);
            u_elec_j += ue;
            if is_ma {
                u_ma += ue;
                u_loss_weighted += ue * reg_ov.and_then(|ov| ov.tan_delta).unwrap_or(p.tan_delta_ma);
            }
            if is_ms {
                u_ms += ue;
                u_loss_weighted += ue * reg_ov.and_then(|ov| ov.tan_delta).unwrap_or(p.tan_delta_ms);
            }
            if is_sa {
                u_sa += ue;
                u_loss_weighted += ue * reg_ov.and_then(|ov| ov.tan_delta).unwrap_or(p.tan_delta_sa);
            }
            if let Some(ref de) = dist_eval {
                if is_ma || is_ms || is_sa {
                    let d_pt = de.dist(disc, jac.x, Some(ci));
                    for (bi, &rad) in radii.iter().enumerate() {
                        if d_pt <= rad {
                            if is_ma {
                                bin_u_ma[bi] += ue;
                            }
                            if is_ms {
                                bin_u_ms[bi] += ue;
                            }
                            if is_sa {
                                bin_u_sa[bi] += ue;
                            }
                        }
                    }
                }
            }
        }
    }
    if !(u_elec_j > 0.0 && u_elec_j.is_finite()) {
        return Err(Error::invalid("electric field has zero stored energy"));
    }
    let p_ma = u_ma / u_elec_j;
    let p_ms = u_ms / u_elec_j;
    let p_sa = u_sa / u_elec_j;
    let p_total = p_ma + p_ms + p_sa;
    let loss_tan_total = u_loss_weighted / u_elec_j;
    let q_tls = if loss_tan_total > 0.0 { 1.0 / loss_tan_total } else { f64::INFINITY };
    let distance_profile = (n_bins > 0).then(|| {
        radii
            .iter()
            .enumerate()
            .map(|(bi, &r)| {
                let b_ma = bin_u_ma[bi] / u_elec_j;
                let b_ms = bin_u_ms[bi] / u_elec_j;
                let b_sa = bin_u_sa[bi] / u_elec_j;
                TlsDistanceBin { radius_m: r, p_ma: b_ma, p_ms: b_ms, p_sa: b_sa, p_total: b_ma + b_ms + b_sa }
            })
            .collect()
    });
    let conv = json!({
        "dim": disc.dim,
        "mode": "volumetric_tagged_layers",
        "tagged_layers": true,
        "ma_cells": ma_cells,
        "ms_cells": ms_cells,
        "sa_cells": sa_cells,
        "edge_singularity_underresolved": false,
    });
    Ok(TlsReport {
        solution: p.solution,
        u_elec_j,
        p_ma,
        p_ms,
        p_sa,
        p_total,
        loss_tan_total,
        q_tls,
        edge_cutoff_m: 0.0,
        r0_m: 0.0,
        h_edge_mean_m: 0.0,
        i_edge: 0.0,
        p_ma_interior: p_ma,
        p_ms_interior: p_ms,
        p_sa_interior: p_sa,
        p_ma_edge: 0.0,
        p_ms_edge: 0.0,
        p_sa_edge: 0.0,
        p_sa_top: p_sa,
        p_sa_wall: 0.0,
        p_sa_floor: 0.0,
        convergence_check: conv,
        r0_plateau_check: None,
        distance_profile,
    })
}

/// Computes dielectric TLS surface participation with optional JSON parameters.
pub fn tls_participation_with_params(mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<TlsReport, Error> {
    let meta = TlsMeta::of(result).unwrap_or_default();
    let p = TlsParams::from_json(params, &meta)?;
    let disc = crate::resolve_result_mixed(mesh, result)?;
    if disc.dim != result.dim as usize {
        return Err(Error::invalid(format!("the result is {}D but the mesh is {}D", result.dim, disc.dim)));
    }
    if p.solution >= result.solutions.len() {
        return Err(Error::invalid(format!(
            "solution index {} is out of bounds (result has {} solution(s))",
            p.solution,
            result.solutions.len()
        )));
    }
    let sol = &result.solutions[p.solution];
    let ef = EFieldAccessor::new(sol, &disc)?;
    let c_e = if result.physics == "ems" { 0.25 } else { 0.5 };
    let is_p1_field = result_is_order_1(&ef, result);

    if let Some(ref tl) = p.tagged_layers {
        if disc.dim != 2 && disc.dim != 3 {
            return Err(Error::invalid(format!("tls_participation supports 2D and 3D meshes, not {}D", disc.dim)));
        }
        return run_tls_tagged_layers(&disc, &ef, &meta, &p, tl, c_e);
    }

    match disc.dim {
        2 => run_tls_2d(&disc, &ef, &meta, &p, c_e),
        3 => run_tls_3d(&disc, &ef, &meta, &p, c_e, is_p1_field),
        d => Err(Error::invalid(format!("tls_participation supports 2D and 3D meshes, not {d}D"))),
    }
}

/// Opt-in edge-tube cutoff `R_0` plateau check over `{0.75 R_0, R_0, 1.25 R_0}` on an already-solved [`SolveResult`]
/// (zero redundant FEM solves).
pub fn tls_r0_plateau_check(mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<R0PlateauCheck, Error> {
    let mut p_check = if params.is_object() { params.clone() } else { json!({}) };
    p_check["check_r0_plateau"] = json!(true);
    let rep = tls_participation_with_params(mesh, result, &p_check)?;
    Ok(rep.r0_plateau_check.unwrap_or(R0PlateauCheck {
        applicable: false,
        r0_values_m: vec![rep.r0_m],
        p_total_values: vec![rep.p_total],
        q_tls_values: vec![rep.q_tls],
        max_rel_spread: 0.0,
        is_plateau_stable: true,
    }))
}

/// Dielectric TLS surface participation analysis behind the [`Analysis`] trait (`id: "tls_participation"`).
pub struct TlsParticipationAnalysis;

impl Analysis for TlsParticipationAnalysis {
    fn id(&self) -> &'static str {
        "tls_participation"
    }

    fn name(&self) -> &'static str {
        "Dielectric TLS surface participation (MA, MS, SA) and quality factor"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        tls_participation_applies(result)
    }

    fn run(&self, mesh: &Mesh, result: &SolveResult) -> Result<Value, Error> {
        Ok(tls_participation(mesh, result)?.to_json())
    }

    fn run_with_params(&self, mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        Ok(tls_participation_with_params(mesh, result, params)?.to_json())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use nyx_physics::{TlsInterfaceSpec, TlsInterfaces};
    use std::time::Instant;

    const FACES_3D: [[usize; 3]; 4] = [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]];

    #[test]
    fn segment_bvh3_matches_exact_brute_force_and_queries_4000_segments_fast() {
        // Build a 4,000-segment meandering 3D perimeter
        let n_seg = 4_000usize;
        let mut segs = Vec::with_capacity(n_seg);
        for i in 0..n_seg {
            let t0 = (i as f64) * 0.01;
            let t1 = ((i + 1) as f64) * 0.01;
            let a = [100e-6 * t0.cos() + 2e-6 * (7.0 * t0).sin(), 100e-6 * t0.sin() + 1e-6 * i as f64, 0.0];
            let b = [100e-6 * t1.cos() + 2e-6 * (7.0 * t1).sin(), 100e-6 * t1.sin() + 1e-6 * (i + 1) as f64, 0.0];
            let ab = sub3(b, a);
            let l2 = dot3(ab, ab);
            segs.push(Segment3 { a, b, inv_len_sq: 1.0 / l2 });
        }

        let t0 = Instant::now();
        let bvh = SegmentBvh3::build(segs.clone());
        let mut checksum = 0.0;
        for q in 0..20_000 {
            let fq = q as f64;
            let pt = [95e-6 * (0.003 * fq).cos(), 0.2 * fq * 1e-6, 1.5e-6 * (0.01 * fq).sin()];
            checksum += bvh.min_dist_sq(pt);
        }
        let elapsed_ms = t0.elapsed().as_secs_f64() * 1e3;
        assert!(checksum > 0.0);
        assert!(elapsed_ms < 500.0, "4000-seg BVH build + 20k queries took {elapsed_ms:.2} ms >= 500 ms");

        // Verify bit-for-bit exactness vs brute force on 100 sample points
        for q in 0..100 {
            let fq = (q * 137) as f64;
            let pt = [80e-6 * (0.11 * fq).cos(), 25e-6 * fq * 0.05, 3e-6 * (0.07 * fq).sin()];
            let got = bvh.min_dist_sq(pt);
            let want =
                segs.iter().map(|s| point_segment_dist_sq(pt, s.a, s.b, s.inv_len_sq)).fold(f64::INFINITY, f64::min);
            assert_eq!(got.to_bits(), want.to_bits(), "BVH mismatch at q={q}: got={got:e}, want={want:e}");
        }
    }

    #[test]
    fn tls_params_inherit_meta_interfaces_and_allow_explicit_overrides() {
        let meta = TlsMeta {
            interfaces: Some(TlsInterfaces {
                ma: Some(TlsInterfaceSpec { thickness_m: 3.2e-9, eps_r: 9.5, tan_delta: 2.1e-3 }),
                ms: Some(TlsInterfaceSpec { thickness_m: 1.8e-9, eps_r: 9.8, tan_delta: 1.5e-3 }),
                sa: Some(TlsInterfaceSpec { thickness_m: 2.4e-9, eps_r: 3.9, tan_delta: 1.2e-3 }),
            }),
            ..Default::default()
        };
        let p_def = TlsParams::from_json(&Value::Null, &meta).unwrap();
        assert_eq!(p_def.t_ma, 3.2e-9);
        assert_eq!(p_def.eps_ma, 9.5);
        assert_eq!(p_def.tan_delta_ma, 2.1e-3);
        assert_eq!(p_def.t_ms, 1.8e-9);
        assert_eq!(p_def.eps_ms, 9.8);
        assert_eq!(p_def.tan_delta_ms, 1.5e-3);
        assert_eq!(p_def.t_sa, 2.4e-9);
        assert_eq!(p_def.eps_sa, 3.9);
        assert_eq!(p_def.tan_delta_sa, 1.2e-3);

        // Explicit JSON param overrides TOML meta default while leaving others from meta
        let p_ov = TlsParams::from_json(&json!({ "tan_delta_ms": 5.0e-4, "trench_depth_m": 150.0e-9 }), &meta).unwrap();
        assert_eq!(p_ov.tan_delta_ms, 5.0e-4);
        assert_eq!(p_ov.t_ma, 3.2e-9);
        assert_eq!(p_ov.trench_depth_m, Some(150.0e-9));

        // Negative trench_depth_m is rejected
        assert!(TlsParams::from_json(&json!({ "trench_depth_m": -1.0e-9 }), &meta).is_err());
    }

    #[test]
    fn fr32_quasi_electrostatic_tls_linearity_and_underresolved_p1_diagnostic() {
        // Build a 3D mesh split at z = 10 um (domain 1 below, domain 2 above) with an interior z = 10 um conductor triangle
        let mut sm = femcore::testkit::block_split_z(20.0e-6, 20.0e-6, 20.0e-6, 10.0e-6, 10.0e-6, 1);
        let nc = sm.n_cells();
        let mut found_mid_tri = None;
        for ci in 0..nc {
            let v = sm.cell(ci);
            for lf in FACES_3D {
                let tri = [v[lf[0]], v[lf[1]], v[lf[2]]];
                if tri.iter().all(|&vi| (sm.point(vi as usize)[2] - 10.0e-6).abs() < 1.0e-9) {
                    found_mid_tri = Some(tri);
                    break;
                }
            }
            if found_mid_tri.is_some() {
                break;
            }
        }
        if let Some(tri) = found_mid_tri {
            sm.facets.extend_from_slice(&tri);
            sm.facet_labels.push(77);
        }
        let mesh = Mesh::from_solver_mesh(&sm).unwrap();

        let meta = TlsMeta {
            domain_eps_r: [(1, 11.45), (2, 1.0)].into_iter().collect(),
            conductor_labels: vec![77],
            sheet_labels: vec![77],
            ..Default::default()
        };

        // Order-1 (nloc = 4) and Order-2 (nloc = 10) synthetic terminal solutions
        let make_sol = |nloc: usize, ex_val: f64, ey_val: f64, ez_val: f64| -> Solution {
            Solution {
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc,
                        re: vec![ex_val; nc * nloc],
                        im: Vec::new(),
                        sample_order: None,
                    },
                    CellField {
                        name: "Ey".into(),
                        unit: "V/m".into(),
                        nloc,
                        re: vec![ey_val; nc * nloc],
                        im: Vec::new(),
                        sample_order: None,
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc,
                        re: vec![ez_val; nc * nloc],
                        im: Vec::new(),
                        sample_order: None,
                    },
                ],
                ..Default::default()
            }
        };

        // 1. Check P1 under-resolution diagnostic (`ef.order == 1 && !has_resolved_3d_step && h_edge_mean > 5 * d_film`)
        let res_p1 = SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            dim: 3,
            order: 1,
            solutions: vec![make_sol(4, 1.0e5, 0.0, 3.0e5)],
            scalars: vec![meta.scalar()],
            ..Default::default()
        };
        let rep_p1 = tls_participation_with_params(&mesh, &res_p1, &json!({ "d": 200.0e-9 })).unwrap();
        let json_p1 = rep_p1.to_json();
        assert_eq!(json_p1["edge_singularity_underresolved"], json!(true));
        assert_eq!(rep_p1.convergence_check["edge_singularity_underresolved"], json!(true));
        assert!(rep_p1.convergence_check["warning"].as_str().is_some());

        // 2. Check P2 quasi-electrostatic modal field superposition:
        //    un-enriched coarse P2 (`h_edge_mean > 5 * d_film`, no quarter-point edges) also flags `true`,
        //    whereas resolved film thickness (`5 * d_film >= h_edge_mean`) or quarter-point enriched P2 reports `false`.
        let res_p2 = SolveResult {
            physics: "dfs".into(),
            study: "electrostatic".into(),
            dim: 3,
            order: 2,
            solutions: vec![make_sol(10, 1.0e5, 0.5e5, 2.0e5), make_sol(10, -0.4e5, 1.2e5, -1.5e5)],
            scalars: vec![meta.scalar()],
            ..Default::default()
        };

        let f0 = 4.5e9;
        let f1 = 6.2e9;
        let modes = tls_participation_quasi_electrostatic(
            &mesh,
            &res_p2,
            &[vec![1.0, 0.0], vec![2.5, 0.0], vec![1.0, -1.0]],
            &[f0, f0, f1],
            &json!({ "d": 200.0e-9 }),
        )
        .unwrap();
        assert_eq!(modes.len(), 3);
        assert_eq!(modes[0].report.convergence_check["edge_singularity_underresolved"], json!(true));
        assert!(modes[0].report.convergence_check["warning"].as_str().unwrap().contains("Un-enriched P2"));

        let rep_p2_resolved = tls_participation_with_params(&mesh, &res_p2, &json!({ "d": 5.0e-6 })).unwrap();
        assert_eq!(rep_p2_resolved.convergence_check["edge_singularity_underresolved"], json!(false));

        if let Some(tri) = found_mid_tri {
            let mut sm_qp = sm.clone();
            let e = [tri[0].min(tri[1]), tri[0].max(tri[1])];
            let p0 = sm_qp.point(e[0] as usize);
            let p1 = sm_qp.point(e[1] as usize);
            let mid = [0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1]), 0.5 * (p0[2] + p1[2])];
            sm_qp.set_edge_nodes(&[(e, mid)]);
            sm_qp.set_qp_edges(&[e]);
            let mesh_qp = Mesh::from_solver_mesh(&sm_qp).unwrap();
            let rep_qp = tls_participation_with_params(&mesh_qp, &res_p2, &json!({ "d": 200.0e-9 })).unwrap();
            assert_eq!(rep_qp.convergence_check["edge_singularity_underresolved"], json!(false));
        }

        // Unit terminal [1.0, 0.0] matches direct tls_participation_with_params(solution = 0) bit-for-bit
        let direct_0 = tls_participation_with_params(&mesh, &res_p2, &json!({ "solution": 0, "d": 200.0e-9 })).unwrap();
        assert_eq!(modes[0].report.p_ma.to_bits(), direct_0.p_ma.to_bits());
        assert_eq!(modes[0].report.p_ms.to_bits(), direct_0.p_ms.to_bits());
        assert_eq!(modes[0].report.p_sa.to_bits(), direct_0.p_sa.to_bits());
        assert_eq!(modes[0].report.q_tls.to_bits(), direct_0.q_tls.to_bits());

        // Scaling terminal voltages by 2.5x scales u_elec_j by 6.25x while leaving p_ma, p_ms, p_sa, q_tls, t1_tls_s invariant
        assert!((modes[1].report.u_elec_j / modes[0].report.u_elec_j - 6.25).abs() < 1.0e-13);
        assert!((modes[1].report.p_total - modes[0].report.p_total).abs() <= 1.0e-13 * modes[0].report.p_total);
        assert!((modes[1].t1_tls_s - modes[0].t1_tls_s).abs() <= 1.0e-13 * modes[0].t1_tls_s);

        // Differential mode [1.0, -1.0] has distinct field distribution and valid finite T1_TLS_s = Q_TLS / (2 pi f1)
        let want_t1_2 = modes[2].report.q_tls / (2.0 * PI * f1);
        assert!((modes[2].t1_tls_s - want_t1_2).abs() <= 1.0e-13 * want_t1_2);
        let m2_json = modes[2].to_json();
        assert_eq!(m2_json["mode"], json!(2));
        assert_eq!(m2_json["T1_TLS_s"].as_f64().unwrap(), modes[2].t1_tls_s);

        // 3. Always surface r0_m, h_edge_mean_m, and i_edge in both 2D & 3D TlsReport and JSON;
        //    default run leaves r0_plateau_check = None (zero extra sweeps), while opt-in check_r0_plateau returns 3 radii.
        assert_eq!(rep_p1.r0_m, rep_p1.edge_cutoff_m);
        assert!(rep_p1.r0_m > 0.0);
        assert!(rep_p1.h_edge_mean_m > 0.0);
        assert!(rep_p1.i_edge > 0.0);
        assert!(rep_p1.r0_plateau_check.is_none());
        assert_eq!(json_p1["r0_m"], json!(rep_p1.r0_m));
        assert_eq!(json_p1["h_edge_mean_m"], json!(rep_p1.h_edge_mean_m));
        assert_eq!(json_p1["i_edge"], json!(rep_p1.i_edge));
        assert!(json_p1.get("r0_plateau_check").is_none());

        let rep_optin =
            tls_participation_with_params(&mesh, &res_p1, &json!({ "d": 200.0e-9, "check_r0_plateau": true })).unwrap();
        let plateau = rep_optin.r0_plateau_check.as_ref().unwrap();
        assert!(plateau.applicable);
        assert_eq!(plateau.r0_values_m.len(), 3);
        assert!((plateau.r0_values_m[0] - 0.75 * rep_p1.r0_m).abs() < 1e-18);
        assert!((plateau.r0_values_m[2] - 1.25 * rep_p1.r0_m).abs() < 1e-18);
        assert!(plateau.max_rel_spread.is_finite() && plateau.max_rel_spread >= 0.0);
        let plateau_api = tls_r0_plateau_check(&mesh, &res_p1, &json!({ "d": 200.0e-9 })).unwrap();
        assert_eq!(plateau_api, *plateau);
        assert!(rep_optin.to_json().get("r0_plateau_check").is_some());

        // 4. 2D mesh also surfaces r0_m = 0.0, i_edge = 0.0, and positive h_edge_mean_m cleanly
        let sm2 = femcore::testkit::rect_split_x(20.0e-6, 20.0e-6, 10.0e-6, 5.0e-6);
        let mesh2 = Mesh::from_solver_mesh(&sm2).unwrap();
        let nc2 = mesh2.discretise_mixed().unwrap().n_cells();
        let meta2 = TlsMeta {
            domain_eps_r: [(1, 11.45), (2, 1.0)].into_iter().collect(),
            conductor_labels: vec![1],
            ..Default::default()
        };
        let sol2 = Solution {
            cell_fields: vec![
                CellField {
                    name: "Ex".into(),
                    unit: "V/m".into(),
                    nloc: 3,
                    re: vec![1.0e4; nc2 * 3],
                    im: Vec::new(),
                    sample_order: None,
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc: 3,
                    re: vec![2.0e4; nc2 * 3],
                    im: Vec::new(),
                    sample_order: None,
                },
            ],
            ..Default::default()
        };
        let res2 = SolveResult {
            physics: "dfs".into(),
            study: "electrostatic".into(),
            dim: 2,
            order: 1,
            solutions: vec![sol2],
            scalars: vec![meta2.scalar()],
            ..Default::default()
        };
        let rep2 = tls_participation_with_params(&mesh2, &res2, &Value::Null).unwrap();
        assert_eq!(rep2.r0_m, 0.0);
        assert_eq!(rep2.i_edge, 0.0);
        assert!(rep2.h_edge_mean_m > 0.0);
        let j2 = rep2.to_json();
        assert_eq!(j2["r0_m"], json!(0.0));
        assert_eq!(j2["i_edge"], json!(0.0));
        assert!(j2["h_edge_mean_m"].as_f64().unwrap() > 0.0);
        assert!(j2["convergence_check"]["h_edge_mean_m"].as_f64().unwrap() > 0.0);
    }

    #[test]
    fn fr25_per_edge_filtering_retains_unresolved_thin_edges_alongside_cavity() {
        // Hybrid chip: one 3D cavity conductor tri (`lab = 20`) whose shared edge is resolved,
        // paired with a zero-thickness sheet tri (`lab = 10`) on an interior interface whose other
        // perimeter edges remain unresolved. Per-edge filtering must suppress only the resolved edge
        // while keeping the unresolved sheet perimeter active (`!has_resolved_3d_step`).
        let pts = vec![
            -2.0, -2.0, -2.0, 2.0, -2.0, -2.0, 0.0, 2.0, -2.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0,
            0.0,
        ];
        // Two tets on z=0 plane sharing [4,5,6] (one above, one below) so [4,5,6] is an interior tri.
        let sm = femcore::mesh::SimplexMesh::new(
            3,
            pts,
            vec![4, 5, 6, 3, 4, 5, 6, 0, 0, 1, 2, 4, 1, 2, 3, 5],
            vec![2, 1, 1, 2],
            vec![4, 5, 6, 3, 4, 5],
            vec![10, 20],
        );
        let mesh = Mesh::from_solver_mesh(&sm).unwrap();
        let disc = mesh.discretise_mixed().unwrap();
        let meta = TlsMeta {
            domain_eps_r: [(1, 11.45), (2, 1.0)].into_iter().collect(),
            sheet_labels: vec![10],
            conductor_labels: vec![10, 20],
            ..Default::default()
        };
        let cell_eps = vec![1.0, 11.45, 11.45, 1.0];
        let perim = detect_sheet_perimeter_3d(&disc, &meta, &cell_eps);
        // Edge (4, 5) is shared with cavity_cond tri [3, 4, 5] (`lab = 20`) -> excluded per-edge;
        // Edges (5, 6) and (4, 6) stay in `perim.bvh`!
        assert!(!perim.has_resolved_3d_step);
        assert_eq!(perim.bvh.len(), 2, "expected only the 2 unresolved edges to remain in perimeter BVH");
    }

    #[test]
    fn ux_s7_1_2d_cpw_edge_singularity_underresolved_coarse_vs_refined() {
        use femcore::meshing::geomdrive::{evaluate, mesh_geom_2d, GeomMeshOpts};
        use geom::expr::Expr;
        use geom::model::{Model, RegionKind};
        use geom::select::Selector;

        let build_2d_cpw = |h_global: f64, h_corner: Option<f64>| -> (Mesh, SolveResult) {
            let mut m = Model::new_2d();
            let sub = m.rect("substrate", (-25.0e-6, -20.0e-6), (25.0e-6, 0.0));
            let vac = m.rect("vacuum", (-25.0e-6, 0.0), (25.0e-6, 20.0e-6));
            let trace_l = m.rect("trace_l", (-5.0e-6, 0.0), (-3.8e-6, 100.0e-9));
            let trace_m = m.rect("trace_m", (-3.8e-6, 0.0), (3.8e-6, 100.0e-9));
            let trace_r = m.rect("trace_r", (3.8e-6, 0.0), (5.0e-6, 100.0e-9));
            let gnd_l_far = m.rect("gnd_l_far", (-25.0e-6, 0.0), (-12.2e-6, 100.0e-9));
            let gnd_l_tip = m.rect("gnd_l_tip", (-12.2e-6, 0.0), (-11.0e-6, 100.0e-9));
            let gnd_r_tip = m.rect("gnd_r_tip", (11.0e-6, 0.0), (12.2e-6, 100.0e-9));
            let gnd_r_far = m.rect("gnd_r_far", (12.2e-6, 0.0), (25.0e-6, 100.0e-9));
            m.overlay_full(
                &[
                    ("substrate", sub, RegionKind::Material, None),
                    ("vacuum", vac, RegionKind::Material, None),
                    ("trace_l", trace_l, RegionKind::Hole, None),
                    ("trace_m", trace_m, RegionKind::Hole, None),
                    ("trace_r", trace_r, RegionKind::Hole, None),
                    ("gnd_l_far", gnd_l_far, RegionKind::Hole, None),
                    ("gnd_l_tip", gnd_l_tip, RegionKind::Hole, None),
                    ("gnd_r_tip", gnd_r_tip, RegionKind::Hole, None),
                    ("gnd_r_far", gnd_r_far, RegionKind::Hole, None),
                ],
                &[],
            );
            if let Some(hc) = h_corner {
                for bnd in [
                    "trace_l.left",
                    "trace_l.top",
                    "trace_r.right",
                    "trace_r.top",
                    "gnd_l_tip.right",
                    "gnd_l_tip.top",
                    "gnd_r_tip.left",
                    "gnd_r_tip.top",
                ] {
                    m.size(
                        &format!("sz_{}", bnd.replace('.', "_")),
                        Selector::Name(bnd.into()),
                        Some(Expr::Num(hc)),
                        None,
                        None,
                    );
                }
                m.size(
                    "sz_sa_gap",
                    Selector::Interface("substrate".into(), Some("vacuum".into())),
                    Some(Expr::Num(hc * 3.0)),
                    None,
                    None,
                );
            }
            let g = mesh_geom_2d(evaluate(&m.list).unwrap(), &GeomMeshOpts::new(h_global)).unwrap();
            let sub_dom = g.domain("substrate").unwrap();
            let vac_dom = g.domain("vacuum").unwrap();
            let mut cond_labs = Vec::new();
            for f in 0..g.mesh.n_facets() {
                let fv = g.mesh.facet(f);
                let p0 = g.mesh.point(fv[0] as usize);
                let p1 = g.mesh.point(fv[1] as usize);
                let xm = 0.5 * (p0[0] + p1[0]);
                let zm = 0.5 * (p0[1] + p1[1]);
                let lab = g.mesh.facet_labels[f];
                if (-1e-9..=101e-9).contains(&zm)
                    && (xm.abs() <= 5.001e-6 || xm.abs() >= 10.999e-6)
                    && !cond_labs.contains(&lab)
                {
                    cond_labs.push(lab);
                }
            }
            let nc = g.mesh.n_cells();
            let meta = TlsMeta {
                domain_eps_r: [(sub_dom, 11.45), (vac_dom, 1.0)].into_iter().collect(),
                conductor_labels: cond_labs,
                ..Default::default()
            };
            let sol = Solution {
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: 6,
                        re: vec![1.0e5; nc * 6],
                        im: Vec::new(),
                        sample_order: None,
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc: 6,
                        re: vec![2.0e5; nc * 6],
                        im: Vec::new(),
                        sample_order: None,
                    },
                ],
                ..Default::default()
            };
            let res = SolveResult {
                physics: "dfs".into(),
                study: "electrostatic".into(),
                dim: 2,
                order: 2,
                solutions: vec![sol],
                scalars: vec![meta.scalar()],
                ..Default::default()
            };
            (Mesh::from_solver_mesh(&g.mesh).unwrap(), res)
        };

        // Coarse unadapted 2D CPW (`adapt_passes = 1`, `h = 3 um`, `d = 100 nm`, `gap = 6 um`) -> underresolved = true
        let (mesh_coarse, res_coarse) = build_2d_cpw(3.0e-6, None);
        let rep_coarse = tls_participation_with_params(&mesh_coarse, &res_coarse, &Value::Null).unwrap();
        let jc = rep_coarse.to_json();
        assert_eq!(jc["edge_singularity_underresolved"], json!(true), "coarse 2D CPW JSON: {jc}");
        assert_eq!(rep_coarse.convergence_check["edge_singularity_underresolved"], json!(true));
        assert!(jc["warning"].as_str().is_some());

        // Corner-refined 2D CPW (`h_corner = 40 nm`, `h_global = 3.5 um` on wide ground plane) -> underresolved = false
        let (mesh_fine, res_fine) = build_2d_cpw(3.5e-6, Some(40.0e-9));
        let rep_fine = tls_participation_with_params(&mesh_fine, &res_fine, &Value::Null).unwrap();
        let jf = rep_fine.to_json();
        assert_eq!(jf["edge_singularity_underresolved"], json!(false), "corner-refined 2D CPW JSON: {jf}");
        assert!(jf.get("warning").is_none());
    }

    #[test]
    fn mixed_2d_tri_quad_and_3d_hex_prism_tls_with_poison_padding() {
        use femcore::fem_mixed::lagrange_nloc;
        use femcore::mesh::cells::CellMesh;

        // 1. 2D Tri + Quad mesh: y in [-1 um, 0] (Quad, eps=11.45) and y in [0, 1 um] (Tri, eps=1.0)
        // x in [0, 2 um] split at x = 1 um; edge [0..1 um] at y=0 is conductor (lab=10), [1..2 um] is SA interface.
        let mut cm2 = CellMesh::<2>::new();
        cm2.points = vec![
            [0.0, -1.0e-6],
            [1.0e-6, -1.0e-6],
            [2.0e-6, -1.0e-6],
            [0.0, 0.0],
            [1.0e-6, 0.0],
            [2.0e-6, 0.0],
            [0.0, 1.0e-6],
            [1.0e-6, 1.0e-6],
            [2.0e-6, 1.0e-6],
        ];
        cm2.push_cell(CellType::Quad, &[0, 1, 4, 3], 1);
        cm2.push_cell(CellType::Quad, &[1, 2, 5, 4], 1);
        cm2.push_cell(CellType::Tri, &[3, 4, 6], 2);
        cm2.push_cell(CellType::Tri, &[4, 7, 6], 2);
        cm2.push_cell(CellType::Tri, &[4, 5, 7], 2);
        cm2.push_cell(CellType::Tri, &[5, 8, 7], 2);
        cm2.push_facet(&[3, 4], 10);
        let md2 = MixedDiscretisation::from_cell_mesh(&cm2).unwrap();
        md2.validate_conforming().unwrap();
        let stride2 = md2.max_lagrange_nloc(LagrangeSpace::Order1);
        assert_eq!(stride2, 4);
        let nc2 = md2.n_cells();
        let (ex0, ez0) = (3.0e4_f64, 4.0e4_f64);
        let fill2 = |val: f64| -> Vec<f64> {
            let mut v = vec![f64::NAN; nc2 * stride2];
            for ci in 0..nc2 {
                for a in 0..lagrange_nloc(md2.cell_type(ci), LagrangeSpace::Order1) {
                    v[ci * stride2 + a] = val;
                }
            }
            v
        };
        let meta2 = TlsMeta {
            domain_eps_r: [(1, 11.45), (2, 1.0)].into_iter().collect(),
            conductor_labels: vec![10],
            ..Default::default()
        };
        let res2 = SolveResult {
            physics: "dfs".into(),
            study: "electrostatic".into(),
            dim: 2,
            order: 1,
            solutions: vec![Solution {
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: stride2,
                        re: fill2(ex0),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc: stride2,
                        re: fill2(ez0),
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            scalars: vec![meta2.scalar()],
            ..Default::default()
        };
        let rep2 = tls_participation(&Mesh::D2(cm2), &res2).unwrap();
        let want_u2 = 0.5 * EPS0 * (11.45 * 2.0e-12 + 1.0 * 2.0e-12) * (ex0 * ex0 + ez0 * ez0);
        assert!((rep2.u_elec_j - want_u2).abs() < 1e-12 * want_u2);
        assert!(rep2.p_ma > 0.0 && rep2.p_ms > 0.0 && rep2.p_sa > 0.0 && rep2.q_tls.is_finite());

        // 2. 3D Hex + Prism mesh: 3x3 grid over [0, 30 um]^2, two z-layers [-10 um, 0] (sub) & [0, 10 um] (vac).
        // Row j = 2 uses Prisms, rows j = 0..2 use Hexes; center Quad4 face [10..20]^2 at z=0 is interior sheet (lab=77).
        let mut cm3 = CellMesh::<3>::new();
        let vid = |i: usize, j: usize, k: usize| (k * 16 + j * 4 + i) as u32;
        for k in 0..=2 {
            let z = -10.0e-6 + 10.0e-6 * (k as f64);
            for j in 0..=3 {
                let y = 10.0e-6 * (j as f64);
                for i in 0..=3 {
                    cm3.points.push([10.0e-6 * (i as f64), y, z]);
                }
            }
        }
        for k in 0..2 {
            let dom = if k == 0 { 1 } else { 2 };
            for j in 0..3 {
                for i in 0..3 {
                    let b = [vid(i, j, k), vid(i + 1, j, k), vid(i + 1, j + 1, k), vid(i, j + 1, k)];
                    let t = [vid(i, j, k + 1), vid(i + 1, j, k + 1), vid(i + 1, j + 1, k + 1), vid(i, j + 1, k + 1)];
                    if j < 2 {
                        cm3.push_cell(CellType::Hex, &[b[0], b[1], b[2], b[3], t[0], t[1], t[2], t[3]], dom);
                    } else {
                        cm3.push_cell(CellType::Prism, &[b[0], b[1], b[2], t[0], t[1], t[2]], dom);
                        cm3.push_cell(CellType::Prism, &[b[0], b[2], b[3], t[0], t[2], t[3]], dom);
                    }
                }
            }
        }
        cm3.push_facet(&[vid(1, 1, 1), vid(2, 1, 1), vid(2, 2, 1), vid(1, 2, 1)], 77);
        let md3 = MixedDiscretisation::from_cell_mesh(&cm3).unwrap();
        md3.validate_conforming().unwrap();
        let stride3 = md3.max_lagrange_nloc(LagrangeSpace::Order1);
        assert_eq!(stride3, 8);
        let nc3 = md3.n_cells();
        let (ex3, ey3, ez3) = (1.0e5_f64, 0.5e5_f64, 2.0e5_f64);
        let fill3 = |val: f64| -> Vec<f64> {
            let mut v = vec![f64::NAN; nc3 * stride3];
            for ci in 0..nc3 {
                for a in 0..lagrange_nloc(md3.cell_type(ci), LagrangeSpace::Order1) {
                    v[ci * stride3 + a] = val;
                }
            }
            v
        };
        let meta3 = TlsMeta {
            domain_eps_r: [(1, 11.45), (2, 1.0)].into_iter().collect(),
            sheet_labels: vec![77],
            conductor_labels: vec![77],
            ..Default::default()
        };
        let res3 = SolveResult {
            physics: "dfs".into(),
            study: "electrostatic".into(),
            dim: 3,
            order: 1,
            solutions: vec![Solution {
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: stride3,
                        re: fill3(ex3),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ey".into(),
                        unit: "V/m".into(),
                        nloc: stride3,
                        re: fill3(ey3),
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc: stride3,
                        re: fill3(ez3),
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            scalars: vec![meta3.scalar()],
            ..Default::default()
        };
        let rep3 = tls_participation_with_params(&Mesh::D3(cm3.clone()), &res3, &json!({ "d": 200.0e-9 })).unwrap();
        let vol_layer = 30.0e-6 * 30.0e-6 * 10.0e-6;
        let want_u3 = 0.5 * EPS0 * (11.45 + 1.0) * vol_layer * (ex3 * ex3 + ey3 * ey3 + ez3 * ez3);
        assert!((rep3.u_elec_j - want_u3).abs() < 1e-12 * want_u3);
        assert!((rep3.convergence_check["perimeter_len_m"].as_f64().unwrap() - 40.0e-6).abs() < 1e-12);
        assert!(rep3.i_edge > 0.0 && rep3.p_ma > 0.0 && rep3.p_ms > 0.0 && rep3.p_sa > 0.0 && rep3.q_tls.is_finite());

        // Test FR-S7-2 / UX-S3-4 distance_profile on 3D hex mesh
        let rep3_dp = tls_participation_with_params(
            &Mesh::D3(cm3.clone()),
            &res3,
            &json!({
                "d": 200.0e-9,
                "distance_profile": {
                    "origin": [10.0e-6, 10.0e-6, 0.0],
                    "radii_m": [5.0e-6, 15.0e-6, 1.0e-3]
                }
            }),
        )
        .unwrap();
        let bins = rep3_dp.distance_profile.as_ref().unwrap();
        assert_eq!(bins.len(), 3);
        assert!(bins[0].p_total <= bins[1].p_total && bins[1].p_total <= bins[2].p_total);
        assert!((bins[2].p_ma - rep3.p_ma).abs() <= 1e-12 * rep3.p_ma.max(1e-12));
        assert!((bins[2].p_ms - rep3.p_ms).abs() <= 1e-12 * rep3.p_ms.max(1e-12));
        assert!((bins[2].p_sa - rep3.p_sa).abs() <= 1e-12 * rep3.p_sa.max(1e-12));
        assert!((bins[2].p_total - rep3.p_total).abs() <= 1e-12 * rep3.p_total.max(1e-12));

        // Test UX-S3-4 tagged_layers volumetric region integration
        let mut cm_tag = CellMesh::<2>::new();
        // Stack of 3 layers in 2D cross section: MA (label 2, h=0.05um), SA (label 4, h=0.05um), Sub (label 1, h=0.90um), width=1um, uniform Ez=E0
        cm_tag.points = vec![
            [0.0, 0.0],
            [1.0e-6, 0.0],
            [0.0, 0.05e-6],
            [1.0e-6, 0.05e-6],
            [0.0, 0.10e-6],
            [1.0e-6, 0.10e-6],
            [0.0, 1.0e-6],
            [1.0e-6, 1.0e-6],
        ];
        cm_tag.push_cell(CellType::Quad, &[0, 1, 3, 2], 2); // MA layer
        cm_tag.push_cell(CellType::Quad, &[2, 3, 5, 4], 4); // SA layer
        cm_tag.push_cell(CellType::Quad, &[4, 5, 7, 6], 1); // Sub layer
        let res_tag = SolveResult {
            physics: "dfs".into(),
            study: "electrostatic".into(),
            order: 1,
            dim: 2,
            solutions: vec![Solution {
                label: "stacked".into(),
                fields: vec![],
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: 4,
                        re: vec![0.0; 12],
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc: 4,
                        re: vec![1.0e4; 12],
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                value: None,
                eigenvalue: None,
            }],
            scalars: vec![],
            mode_scalars: vec![],
            log: vec![],
            seconds: 0.0,
            dofs: 0,
            diagnostics: None,
            error_budget: None,
            extensions: None,
        };
        let rep_tag = tls_participation_with_params(
            &Mesh::D2(cm_tag),
            &res_tag,
            &json!({
                "domain_names": { "2": "ma_film", "4": "sa_film", "1": "substrate" },
                "domains": {
                    "ma_film": { "eps_r": 10.0 },
                    "sa_film": { "eps_r": 5.0 },
                    "substrate": { "eps_r": 11.45 }
                },
                "tagged_layers": {
                    "ma_regions": ["ma_film"],
                    "ms_regions": [],
                    "sa_regions": [4]
                },
                "distance_profile": {
                    "origin": [0.0, 0.0],
                    "radii_m": [0.6e-6, 2.0e-6]
                }
            }),
        )
        .unwrap();
        let w_ma = 0.05 * 10.0;
        let w_sa = 0.05 * 5.0;
        let w_sub = 0.90 * 11.45;
        let w_tot = w_ma + w_sa + w_sub;
        assert!((rep_tag.p_ma - w_ma / w_tot).abs() < 1e-12);
        assert!(rep_tag.p_ms == 0.0);
        assert!((rep_tag.p_sa - w_sa / w_tot).abs() < 1e-12);
        let dp_tag = rep_tag.distance_profile.as_ref().unwrap();
        assert!((dp_tag[1].p_total - rep_tag.p_total).abs() < 1e-12);
    }

    #[test]
    fn ux_k7_sa_top_wall_floor_and_boundary_region_overrides() {
        use femcore::mesh::cells::{CellMesh, CellType};
        let mut cm = CellMesh::<2>::new();
        let xs = [0.0, 1.0e-6, 2.0e-6, 3.0e-6];
        let ys = [0.0, 0.5e-6, 1.0e-6, 2.0e-6];
        for &y in &ys {
            for &x in &xs {
                cm.points.push([x, y]);
            }
        }
        let v = |ix: usize, iy: usize| -> u32 { (iy * 4 + ix) as u32 };
        // Col 0: substrate + conductor strip top at y = 1.0 um
        cm.push_cell(CellType::Quad, &[v(0, 0), v(1, 0), v(1, 1), v(0, 1)], 1);
        cm.push_cell(CellType::Quad, &[v(0, 1), v(1, 1), v(1, 2), v(0, 2)], 1);
        cm.push_cell(CellType::Quad, &[v(0, 2), v(1, 2), v(1, 3), v(0, 3)], 2);
        // Col 1: substrate up to y = 1.0 um (unetched SA Top)
        cm.push_cell(CellType::Quad, &[v(1, 0), v(2, 0), v(2, 1), v(1, 1)], 1);
        cm.push_cell(CellType::Quad, &[v(1, 1), v(2, 1), v(2, 2), v(1, 2)], 1);
        cm.push_cell(CellType::Quad, &[v(1, 2), v(2, 2), v(2, 3), v(1, 3)], 2);
        // Col 2: etched trench down to y = 0.5 um (SA Wall along x=2, SA Floor along y=0.5)
        cm.push_cell(CellType::Quad, &[v(2, 0), v(3, 0), v(3, 1), v(2, 1)], 1);
        cm.push_cell(CellType::Quad, &[v(2, 1), v(3, 1), v(3, 2), v(2, 2)], 2);
        cm.push_cell(CellType::Quad, &[v(2, 2), v(3, 2), v(3, 3), v(2, 3)], 2);

        cm.push_facet(&[v(0, 2), v(1, 2)], 10); // conductor MA/MS
        cm.push_facet(&[v(1, 2), v(2, 2)], 20); // SA top (length 1.0 um)
        cm.push_facet(&[v(2, 1), v(2, 2)], 21); // SA wall (length 0.5 um)
        cm.push_facet(&[v(2, 1), v(3, 1)], 22); // SA floor (length 1.0 um)

        let meta = TlsMeta {
            domain_eps_r: [(1, 11.45), (2, 1.0)].into_iter().collect(),
            domain_names: [(1, "substrate".into()), (2, "vacuum".into())].into_iter().collect(),
            conductor_labels: vec![10],
            ..Default::default()
        };
        let res = SolveResult {
            physics: "dfs".into(),
            study: "electrostatic".into(),
            order: 1,
            dim: 2,
            solutions: vec![Solution {
                label: "trenched".into(),
                fields: vec![],
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: 4,
                        re: vec![1.0e4; 36],
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc: 4,
                        re: vec![1.0e4; 36],
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                value: None,
                eigenvalue: None,
            }],
            scalars: vec![meta.scalar()],
            ..Default::default()
        };
        let mesh = Mesh::D2(cm);

        let base = tls_participation_with_params(&mesh, &res, &Value::Null).unwrap();
        assert!(base.p_sa_top > 0.0 && base.p_sa_wall > 0.0 && base.p_sa_floor > 0.0);
        assert!((base.p_sa_top + base.p_sa_wall + base.p_sa_floor - base.p_sa).abs() < 1e-14);
        assert!((base.p_sa_top - base.p_sa_floor).abs() < 1e-14);
        assert!((base.p_sa_top / base.p_sa_wall - 2.0).abs() < 1e-12);

        // Per-boundary override on the named SA wall doubles wall thickness and adjusts wall loss tangent
        let ov_wall = tls_participation_with_params(
            &mesh,
            &res,
            &json!({
                "boundary_names": { "21": "trench_wall" },
                "boundary_overrides": {
                    "trench_wall": { "t_m": 4.0e-9, "tan_delta": 5.0e-3 }
                }
            }),
        )
        .unwrap();
        assert!((ov_wall.p_sa_top - base.p_sa_top).abs() < 1e-14);
        assert!((ov_wall.p_sa_floor - base.p_sa_floor).abs() < 1e-14);
        assert!((ov_wall.p_sa_wall - 2.0 * base.p_sa_wall).abs() < 1e-14);
        assert!((ov_wall.p_sa_top + ov_wall.p_sa_wall + ov_wall.p_sa_floor - ov_wall.p_sa).abs() < 1e-14);
        let expected_lt = base.loss_tan_total - base.p_sa_wall * 1.0e-3 + ov_wall.p_sa_wall * 5.0e-3;
        assert!((ov_wall.loss_tan_total - expected_lt).abs() < 1e-14);

        // SA zone override (`floor`) triples floor thickness independently
        let ov_floor = tls_participation_with_params(
            &mesh,
            &res,
            &json!({
                "sa_zone_overrides": {
                    "floor": { "t_m": 6.0e-9 }
                }
            }),
        )
        .unwrap();
        assert!((ov_floor.p_sa_floor - 3.0 * base.p_sa_floor).abs() < 1e-14);
        assert!((ov_floor.p_sa_top - base.p_sa_top).abs() < 1e-14);

        // Region override resolved via `TlsMeta::domain_names` ("substrate") scales MS + SA loss tangents
        let ov_reg = tls_participation_with_params(
            &mesh,
            &res,
            &json!({
                "region_overrides": {
                    "substrate": { "tan_delta": 2.0e-3 }
                }
            }),
        )
        .unwrap();
        let expected_reg_lt = base.p_ma * 1.0e-3 + (base.p_ms + base.p_sa) * 2.0e-3;
        assert!((ov_reg.loss_tan_total - expected_reg_lt).abs() < 1e-14);
    }

    #[test]
    fn fr_s7_2_distance_profile_supports_region_and_boundary_selectors() {
        // Stack of 3 regions in 2D: MA (label 2, z in [0, 0.05um]), SA (label 4, z in [0.05um, 0.10um]), Sub (label 1, z in [0.10um, 1.0um])
        // Bottom boundary z = 0 is labeled 10 ("junction").
        let mut cm = femcore::mesh::cells::CellMesh::<2>::new();
        cm.points = vec![
            [0.0, 0.0],
            [1.0e-6, 0.0],
            [0.0, 0.05e-6],
            [1.0e-6, 0.05e-6],
            [0.0, 0.10e-6],
            [1.0e-6, 0.10e-6],
            [0.0, 1.0e-6],
            [1.0e-6, 1.0e-6],
        ];
        cm.push_cell(CellType::Quad, &[0, 1, 3, 2], 2); // MA layer
        cm.push_cell(CellType::Quad, &[2, 3, 5, 4], 4); // SA layer
        cm.push_cell(CellType::Quad, &[4, 5, 7, 6], 1); // Sub layer
        cm.push_facet(&[0, 1], 10); // z = 0 bottom edge ("junction")
        cm.push_facet(&[2, 3], 11); // z = 0.05um interface

        let res = SolveResult {
            physics: "dfs".into(),
            study: "electrostatic".into(),
            order: 1,
            dim: 2,
            solutions: vec![Solution {
                label: "stacked".into(),
                fields: vec![],
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: 4,
                        re: vec![0.0; 12],
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc: 4,
                        re: vec![1.0e4; 12],
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                value: None,
                eigenvalue: None,
            }],
            ..Default::default()
        };
        let mesh = Mesh::D2(cm);

        // 1. Region distance: from "ma_film" (z in [0, 0.05um]).
        // At radius 0.01um (< 0.05um): inside ma_film has dist = 0 (captures MA), SA is at dist in [0, 0.05um] -> all SA within 0.05um, none within 0.0? No, SA touches MA so quad pts range in (0.005um, 0.045um)!
        let rep_reg = tls_participation_with_params(
            &mesh,
            &res,
            &json!({
                "domain_names": { "2": "ma_film", "4": "sa_film", "1": "substrate" },
                "domains": { "ma_film": { "eps_r": 10.0 }, "sa_film": { "eps_r": 5.0 }, "substrate": { "eps_r": 11.45 } },
                "tagged_layers": { "ma_regions": ["ma_film"], "ms_regions": [], "sa_regions": ["sa_film"] },
                "distance_profile": { "region": "ma_film", "radii_m": [0.005e-6, 0.06e-6] }
            }),
        )
        .unwrap();
        let dp_reg = rep_reg.distance_profile.as_ref().unwrap();
        // Inside ma_film, distance == 0 so even radius 0.005um captures 100% of p_ma!
        assert!((dp_reg[0].p_ma - rep_reg.p_ma).abs() < 1e-12);
        // At 0.06um > 0.05um, SA is completely captured too:
        assert!((dp_reg[1].p_total - rep_reg.p_total).abs() < 1e-12);

        // 2. Boundary distance: from "junction" (z = 0 edge, label 10).
        // MA lies in z in [0, 0.05um], SA lies in z in [0.05um, 0.10um].
        let rep_bnd = tls_participation_with_params(
            &mesh,
            &res,
            &json!({
                "domain_names": { "2": "ma_film", "4": "sa_film", "1": "substrate" },
                "boundary_names": { "junction": [10] },
                "domains": { "ma_film": { "eps_r": 10.0 }, "sa_film": { "eps_r": 5.0 }, "substrate": { "eps_r": 11.45 } },
                "tagged_layers": { "ma_regions": ["ma_film"], "ms_regions": [], "sa_regions": ["sa_film"] },
                "distance_profile": { "boundary": "junction", "radii_m": [0.05e-6, 0.12e-6] }
            }),
        )
        .unwrap();
        let dp_bnd = rep_bnd.distance_profile.as_ref().unwrap();
        assert!((dp_bnd[0].p_ma - rep_bnd.p_ma).abs() < 1e-12, "at r=0.05um, all MA should be captured");
        assert!(dp_bnd[0].p_sa < 1e-12, "at r=0.05um, SA (z > 0.05um) should have 0 captured");
        assert!((dp_bnd[1].p_total - rep_bnd.p_total).abs() < 1e-12);

        // 3. Conflicting/empty selectors are rejected cleanly.
        assert!(tls_participation_with_params(&mesh, &res, &json!({ "distance_profile": { "radii_m": [1.0e-6] } }),)
            .is_err());
        assert!(tls_participation_with_params(
            &mesh,
            &res,
            &json!({ "distance_profile": { "boundary": "nonexistent", "radii_m": [1.0e-6] } }),
        )
        .is_err());
    }
}
