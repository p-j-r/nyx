// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Plain-dict superconducting circuit quantization engine handlers (`circuit_quantize`,
//! `circuit_sweep`, `circuit_inspect`, `circuit_export`), bounded LRU handle cache,
//! and engineering unit-suffix normalization (`c_fF`, `l_nH`, `e_j_GHz`, `e_c_GHz`).

use crate::engine::{Engine, Pending};
use crate::jobs::{JobId, JobOutput, Lane, Submit};
use nyx_analysis::circuit::fem_bridge::{build_circuit_spec_from_fem, FemBridgeOptions, FemJunctionOverlay};
use nyx_analysis::circuit::foster::{synthesize_foster_from_port_data, FosterOptions, PortFosterOptions};
use nyx_analysis::circuit::{
    export_circuit, inspect_circuit_with_rom, quantize_circuit, sweep_circuit, BodeFanoRequest, CircuitHandleState,
    CircuitInspectQuery, CircuitSweepAxis, CircuitSweepRequest, CoherenceRequest, CsmBlockSpec, DepritRequest,
    FloquetRequest, InstantonRequest, KrotovOptions, OpenSystemRequest, TimeEvolveRequest, TlsInterfaceInput,
};
use nyx_analysis::epr::{jj_flux_scale, E_CHARGE, PLANCK_H};
use nyx_physics::{
    CapacitanceMatrixData, CircuitRom, CircuitSpec, DrivenPortData, Error, FluxGrouping, InductanceMatrixData, TlsMeta,
};
use serde_json::{json, Map, Value};
use std::collections::{BTreeMap, HashMap, VecDeque};

const CIRCUIT_RUN_CACHE_CAP: usize = 16;

/// Bounded LRU store mapping short session handles (`circ_1`, ...) to solved `CircuitHandleState`s.
#[derive(Default)]
pub(crate) struct CircuitRunCache {
    next_id: u64,
    order: VecDeque<String>,
    map: HashMap<String, CircuitHandleState>,
}

impl CircuitRunCache {
    pub(crate) fn insert(&mut self, state: CircuitHandleState) -> String {
        self.next_id += 1;
        let handle = format!("circ_{}", self.next_id);
        if self.map.len() >= CIRCUIT_RUN_CACHE_CAP {
            if let Some(evict) = self.order.pop_front() {
                self.map.remove(&evict);
            }
        }
        self.order.push_back(handle.clone());
        self.map.insert(handle.clone(), state);
        handle
    }

    pub(crate) fn get_mut(&mut self, handle: &str) -> Result<&mut CircuitHandleState, Error> {
        if !self.map.contains_key(handle) {
            return Err(Error::invalid(format!(
                "unknown circuit handle '{handle}' (run `circuit_quantize` first; cache retains latest {CIRCUIT_RUN_CACHE_CAP} runs)"
            )));
        }
        self.order.retain(|h| h != handle);
        self.order.push_back(handle.to_string());
        Ok(self.map.get_mut(handle).expect("checked present"))
    }
}

fn require_finite_pos(val: &Value, key: &str) -> Result<f64, Error> {
    val.as_f64()
        .filter(|x| x.is_finite() && *x > 0.0)
        .ok_or_else(|| Error::invalid(format!("`{key}` must be a positive finite number")))
}

fn require_finite(val: &Value, key: &str) -> Result<f64, Error> {
    val.as_f64().filter(|x| x.is_finite()).ok_or_else(|| Error::invalid(format!("`{key}` must be a finite number")))
}

fn normalize_branch(obj: &mut Map<String, Value>, idx: usize) -> Result<(), Error> {
    if !obj.contains_key("type") {
        if let Some(kind) = obj.remove("kind") {
            obj.insert("type".into(), kind);
        }
    }
    let kind = obj
        .get("type")
        .and_then(Value::as_str)
        .ok_or_else(|| Error::invalid(format!("branches[{idx}] missing string `type`")))?
        .to_string();

    match kind.as_str() {
        "capacitor" => {
            let has_si = obj.contains_key("c_f");
            let suf_keys = ["c_fF", "c_pF", "e_c_GHz"];
            let present_suf: Vec<&&str> = suf_keys.iter().filter(|k| obj.contains_key(**k)).collect();
            if has_si && !present_suf.is_empty() {
                return Err(Error::invalid(format!(
                    "branches[{idx}]: specify either SI `c_f` or a unit suffix, not both"
                )));
            }
            if present_suf.len() > 1 {
                return Err(Error::invalid(format!("branches[{idx}]: multiple capacitance aliases provided")));
            }
            if let Some(v) = obj.remove("c_fF") {
                obj.insert("c_f".into(), json!(require_finite_pos(&v, "c_fF")? * 1.0e-15));
            } else if let Some(v) = obj.remove("c_pF") {
                obj.insert("c_f".into(), json!(require_finite_pos(&v, "c_pF")? * 1.0e-12));
            } else if let Some(v) = obj.remove("e_c_GHz") {
                let ec_hz = require_finite_pos(&v, "e_c_GHz")? * 1.0e9;
                let c_f = (E_CHARGE * E_CHARGE) / (2.0 * PLANCK_H * ec_hz);
                obj.insert("c_f".into(), json!(c_f));
            }
        }
        "inductor" => {
            let has_si = obj.contains_key("l_h");
            let has_nh = obj.contains_key("l_nH");
            let has_uh = obj.contains_key("l_uH");
            if (has_si as usize + has_nh as usize + has_uh as usize) > 1 {
                return Err(Error::invalid(format!(
                    "branches[{idx}]: specify at most one of `l_h`, `l_nH`, or `l_uH`"
                )));
            }
            if let Some(v) = obj.remove("l_nH") {
                obj.insert("l_h".into(), json!(require_finite_pos(&v, "l_nH")? * 1.0e-9));
            } else if let Some(v) = obj.remove("l_uH") {
                obj.insert("l_h".into(), json!(require_finite_pos(&v, "l_uH")? * 1.0e-6));
            }
        }
        "junction" => {
            let has_si = obj.contains_key("e_j_hz");
            let ej_aliases = ["e_j_GHz", "ej_GHz", "e_j_MHz"];
            let present_ej: Vec<&&str> = ej_aliases.iter().filter(|k| obj.contains_key(**k)).collect();
            if has_si && !present_ej.is_empty() {
                return Err(Error::invalid(format!(
                    "branches[{idx}]: specify either `e_j_hz` or a GHz/MHz alias, not both"
                )));
            }
            if present_ej.len() > 1 {
                return Err(Error::invalid(format!("branches[{idx}]: multiple E_J aliases provided")));
            }
            if let Some(v) = obj.remove("e_j_GHz") {
                obj.insert("e_j_hz".into(), json!(require_finite(&v, "e_j_GHz")? * 1.0e9));
            } else if let Some(v) = obj.remove("ej_GHz") {
                obj.insert("e_j_hz".into(), json!(require_finite(&v, "ej_GHz")? * 1.0e9));
            } else if let Some(v) = obj.remove("e_j_MHz") {
                obj.insert("e_j_hz".into(), json!(require_finite(&v, "e_j_MHz")? * 1.0e6));
            }

            if obj.contains_key("c_j_f") && (obj.contains_key("c_j_fF") || obj.contains_key("c_j_pF")) {
                return Err(Error::invalid(format!(
                    "branches[{idx}]: specify either `c_j_f` or `c_j_fF`/`c_j_pF`, not both"
                )));
            }
            if let Some(v) = obj.remove("c_j_fF") {
                obj.insert("c_j_f".into(), json!(require_finite(&v, "c_j_fF")? * 1.0e-15));
            } else if let Some(v) = obj.remove("c_j_pF") {
                obj.insert("c_j_f".into(), json!(require_finite(&v, "c_j_pF")? * 1.0e-12));
            }

            if let Some(v) = obj.remove("harmonics_GHz") {
                if obj.contains_key("harmonics") {
                    return Err(Error::invalid(format!(
                        "branches[{idx}]: specify either `harmonics` or `harmonics_GHz`, not both"
                    )));
                }
                let arr = v
                    .as_array()
                    .ok_or_else(|| Error::invalid(format!("branches[{idx}].harmonics_GHz must be an array")))?;
                let mut scaled = Vec::with_capacity(arr.len());
                for item in arr {
                    let pair = item
                        .as_array()
                        .filter(|p| p.len() == 2)
                        .ok_or_else(|| Error::invalid("each harmonic entry must be `[order, energy_GHz]`"))?;
                    let order =
                        pair[0].as_u64().ok_or_else(|| Error::invalid("harmonic order must be a positive integer"))?;
                    let amp = require_finite(&pair[1], "harmonics_GHz")? * 1.0e9;
                    scaled.push(json!([order, amp]));
                }
                obj.insert("harmonics".into(), Value::Array(scaled));
            }
        }
        "resistor" => {
            if obj.contains_key("r_ohm") && (obj.contains_key("r_kOhm") || obj.contains_key("r_MOhm")) {
                return Err(Error::invalid(format!(
                    "branches[{idx}]: specify either SI `r_ohm` or a unit suffix, not both"
                )));
            }
            if obj.contains_key("r_kOhm") && obj.contains_key("r_MOhm") {
                return Err(Error::invalid(format!("branches[{idx}]: multiple resistance aliases provided")));
            }
            if let Some(v) = obj.remove("r_kOhm") {
                obj.insert("r_ohm".into(), json!(require_finite_pos(&v, "r_kOhm")? * 1.0e3));
            } else if let Some(v) = obj.remove("r_MOhm") {
                obj.insert("r_ohm".into(), json!(require_finite_pos(&v, "r_MOhm")? * 1.0e6));
            } else if let Some(v) = obj.get("r_ohm") {
                require_finite_pos(v, "r_ohm")?;
            } else {
                return Err(Error::invalid(format!("branches[{idx}]: resistor requires positive finite `r_ohm`")));
            }
        }
        "port" => {
            if let Some(v) = obj.get("z0_ohm") {
                require_finite_pos(v, "z0_ohm")?;
            } else {
                return Err(Error::invalid(format!("branches[{idx}]: port requires positive finite `z0_ohm`")));
            }
        }
        other => {
            return Err(Error::invalid(format!(
                "branches[{idx}] unknown type '{other}' (expected 'capacitor', 'inductor', 'junction', 'resistor', or 'port')"
            )));
        }
    }

    Ok(())
}

/// Normalizes unit suffixes (`c_fF`, `l_nH`, `e_j_GHz`, `e_c_GHz`, `m_nH`, ...) into canonical `SI` `CircuitSpec`.
pub fn parse_circuit_spec_value(args: &Value) -> Result<CircuitSpec, Error> {
    let raw_obj = if let Some(spec) = args.get("spec").and_then(Value::as_object) {
        spec
    } else {
        args.as_object().ok_or_else(|| Error::invalid("circuit specification must be a JSON object"))?
    };

    const SPEC_KEYS: &[&str] = &[
        "name",
        "branches",
        "mutual_inductances",
        "gyrators",
        "ground_node",
        "flux_grouping",
        "loop_flux_phi0",
        "offset_charges",
        "custom_z",
        "singular_policy",
        "basis",
    ];
    let mut norm = Map::new();
    for &k in SPEC_KEYS {
        if let Some(v) = raw_obj.get(k) {
            if !v.is_null() {
                norm.insert(k.to_string(), v.clone());
            }
        }
    }

    let branches_val = norm.get_mut("branches").ok_or_else(|| Error::invalid("`branches` is required"))?;
    let branches_arr = branches_val.as_array_mut().ok_or_else(|| Error::invalid("`branches` must be an array"))?;
    for (idx, b) in branches_arr.iter_mut().enumerate() {
        let obj = b.as_object_mut().ok_or_else(|| Error::invalid(format!("branches[{idx}] must be an object")))?;
        normalize_branch(obj, idx)?;
    }

    if let Some(mi_arr) = norm.get_mut("mutual_inductances").and_then(Value::as_array_mut) {
        for (idx, mi) in mi_arr.iter_mut().enumerate() {
            let obj = mi
                .as_object_mut()
                .ok_or_else(|| Error::invalid(format!("mutual_inductances[{idx}] must be an object")))?;
            let has_si = obj.contains_key("m_h");
            if has_si && (obj.contains_key("m_nH") || obj.contains_key("m_uH")) {
                return Err(Error::invalid(format!(
                    "mutual_inductances[{idx}]: specify either `m_h` or `m_nH`/`m_uH`, not both"
                )));
            }
            if let Some(v) = obj.remove("m_nH") {
                obj.insert("m_h".into(), json!(require_finite(&v, "m_nH")? * 1.0e-9));
            } else if let Some(v) = obj.remove("m_uH") {
                obj.insert("m_h".into(), json!(require_finite(&v, "m_uH")? * 1.0e-6));
            }
        }
    }

    if let Some(gyr_arr) = norm.get_mut("gyrators").and_then(Value::as_array_mut) {
        for (idx, gyr) in gyr_arr.iter_mut().enumerate() {
            let obj =
                gyr.as_object_mut().ok_or_else(|| Error::invalid(format!("gyrators[{idx}] must be an object")))?;
            let has_si = obj.contains_key("g_s");
            if has_si && (obj.contains_key("g_mS") || obj.contains_key("r_ohm")) {
                return Err(Error::invalid(format!("gyrators[{idx}]: specify only one of `g_s`, `g_mS`, or `r_ohm`")));
            }
            if obj.contains_key("g_mS") && obj.contains_key("r_ohm") {
                return Err(Error::invalid(format!("gyrators[{idx}]: specify either `g_mS` or `r_ohm`, not both")));
            }
            if let Some(v) = obj.remove("g_mS") {
                obj.insert("g_s".into(), json!(require_finite(&v, "g_mS")? * 1.0e-3));
            } else if let Some(v) = obj.remove("r_ohm") {
                let r = require_finite(&v, "r_ohm")?;
                if r.abs() <= 0.0 {
                    return Err(Error::invalid(format!("gyrators[{idx}]: `r_ohm` must be non-zero")));
                }
                obj.insert("g_s".into(), json!(1.0 / r));
            }
        }
    }

    let spec: CircuitSpec = serde_json::from_value(Value::Object(norm))
        .map_err(|e| Error::invalid(format!("invalid circuit spec: {e}")))?;
    nyx_physics::validate_circuit_spec(&spec)?;
    Ok(spec)
}

fn parse_sweep_axis(val: &Value, name: &str) -> Result<CircuitSweepAxis, Error> {
    let mut axis: CircuitSweepAxis =
        serde_json::from_value(val.clone()).map_err(|e| Error::invalid(format!("invalid {name}: {e}")))?;
    match axis.param_kind.as_str() {
        "ej_GHz" | "e_j_GHz" => {
            axis.param_kind = "ej_hz".into();
            for v in &mut axis.values {
                *v *= 1.0e9;
            }
        }
        "c_fF" => {
            axis.param_kind = "c_f".into();
            for v in &mut axis.values {
                *v *= 1.0e-15;
            }
        }
        "l_nH" => {
            axis.param_kind = "l_h".into();
            for v in &mut axis.values {
                *v *= 1.0e-9;
            }
        }
        "r_kOhm" => {
            axis.param_kind = "r_ohm".into();
            for v in &mut axis.values {
                *v *= 1.0e3;
            }
        }
        "r_MOhm" => {
            axis.param_kind = "r_ohm".into();
            for v in &mut axis.values {
                *v *= 1.0e6;
            }
        }
        _ => {}
    }
    Ok(axis)
}

fn parse_junction_overlays(val: &Value) -> Result<Vec<FemJunctionOverlay>, Error> {
    let arr = val.as_array().ok_or_else(|| Error::invalid("`from_fem.junctions` must be an array"))?;
    let scale = jj_flux_scale();
    let mut out = Vec::with_capacity(arr.len());
    for (idx, item) in arr.iter().enumerate() {
        let obj =
            item.as_object().ok_or_else(|| Error::invalid(format!("from_fem.junctions[{idx}] must be an object")))?;
        let name = obj
            .get("name")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_string)
            .unwrap_or_else(|| format!("JJ_{idx}"));
        let node_a = obj
            .get("node_a")
            .or_else(|| obj.get("node"))
            .or_else(|| obj.get("pad"))
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .ok_or_else(|| Error::invalid(format!("from_fem.junctions[{idx}] missing `node_a`")))?
            .to_string();
        let node_b = obj
            .get("node_b")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .unwrap_or("gnd")
            .to_string();
        let e_j_hz = if let Some(v) = obj.get("e_j_hz") {
            require_finite(v, "e_j_hz")?
        } else if let Some(v) = obj.get("e_j_GHz").or_else(|| obj.get("ej_GHz")) {
            require_finite(v, "e_j_GHz")? * 1.0e9
        } else if let Some(v) = obj.get("e_j_MHz") {
            require_finite(v, "e_j_MHz")? * 1.0e6
        } else if let Some(v) = obj.get("l_h") {
            scale / require_finite_pos(v, "l_h")?
        } else if let Some(v) = obj.get("l_nH") {
            scale / (require_finite_pos(v, "l_nH")? * 1.0e-9)
        } else {
            return Err(Error::invalid(format!(
                "from_fem.junctions[{idx}] requires `e_j_hz`, `e_j_GHz`, `l_h`, or `l_nH`"
            )));
        };
        let c_j_f = if let Some(v) = obj.get("c_j_f") {
            require_finite(v, "c_j_f")?
        } else if let Some(v) = obj.get("c_j_fF") {
            require_finite(v, "c_j_fF")? * 1.0e-15
        } else if let Some(v) = obj.get("c_j_pF") {
            require_finite(v, "c_j_pF")? * 1.0e-12
        } else {
            0.0
        };
        let mut harmonics = Vec::new();
        if let Some(hv) = obj.get("harmonics").or_else(|| obj.get("harmonics_GHz")) {
            let mult = if obj.contains_key("harmonics_GHz") { 1.0e9 } else { 1.0 };
            let harr = hv
                .as_array()
                .ok_or_else(|| Error::invalid(format!("from_fem.junctions[{idx}].harmonics must be an array")))?;
            for entry in harr {
                let pair = entry
                    .as_array()
                    .filter(|p| p.len() == 2)
                    .ok_or_else(|| Error::invalid("each harmonic entry must be `[order, amplitude]`"))?;
                let m =
                    pair[0].as_u64().ok_or_else(|| Error::invalid("harmonic order must be positive integer"))? as u32;
                harmonics.push((m, require_finite(&pair[1], "harmonics")? * mult));
            }
        }
        let loop_flux_phi0 = obj.get("loop_flux_phi0").map(|v| require_finite(v, "loop_flux_phi0")).transpose()?;
        let offset_charge_ng =
            obj.get("offset_charge_ng").map(|v| require_finite(v, "offset_charge_ng")).transpose()?;
        out.push(FemJunctionOverlay {
            name,
            node_a,
            node_b,
            e_j_hz,
            c_j_f,
            harmonics,
            loop_flux_phi0,
            offset_charge_ng,
        });
    }
    Ok(out)
}

impl Engine {
    fn resolve_fem_slot(&self, key: &str, name: &str) -> Result<&nyx_physics::SolveResult, Error> {
        let s = name.trim();
        if s.is_empty() {
            return Err(Error::invalid(format!("`{key}` must be a non-empty slot or physics name")));
        }
        if let Some((stored, _)) = self.saved_results.get(s) {
            return Ok(stored.result.as_ref());
        }
        if let Some(stored) = self.results.get(s) {
            return Ok(stored.result.as_ref());
        }
        Err(Error::invalid(format!(
            "unknown result slot or physics '{s}' for `{key}` (call stash_result or solve first)"
        )))
    }

    fn resolve_fem_slot_with_model(
        &self,
        key: &str,
        name: &str,
    ) -> Result<(&crate::meshing::MeshedModel, &nyx_physics::SolveResult), Error> {
        let s = name.trim();
        if s.is_empty() {
            return Err(Error::invalid(format!("`{key}` must be a non-empty slot or physics name")));
        }
        if let Some((stored, _)) = self.saved_results.get(s) {
            return Ok((stored.model.as_ref(), stored.result.as_ref()));
        }
        if let Some(stored) = self.results.get(s) {
            return Ok((stored.model.as_ref(), stored.result.as_ref()));
        }
        Err(Error::invalid(format!(
            "unknown result slot or physics '{s}' for `{key}` (call stash_result or solve first)"
        )))
    }

    fn build_from_fem_spec(&self, args: &Value, fem_val: &Value) -> Result<CircuitSpec, Error> {
        let fem = fem_val.as_object().ok_or_else(|| Error::invalid("`from_fem` must be a JSON object"))?;
        let cap = if let Some(s) = fem.get("cap_slot").and_then(Value::as_str) {
            let res = self.resolve_fem_slot("cap_slot", s)?;
            Some(CapacitanceMatrixData::of(res).ok_or_else(|| {
                Error::invalid(format!("slot '{s}' does not contain a CapacitanceMatrixData payload (analyse capacitance_matrix or electrostatic solve)"))
            })?)
        } else {
            None
        };
        let ind = if let Some(s) = fem.get("ind_slot").and_then(Value::as_str) {
            let res = self.resolve_fem_slot("ind_slot", s)?;
            Some(InductanceMatrixData::of(res).ok_or_else(|| {
                Error::invalid(format!("slot '{s}' does not contain an InductanceMatrixData payload"))
            })?)
        } else {
            None
        };
        let mut foster = FosterOptions::default();
        let mut port_foster = PortFosterOptions::default();
        if let Some(mm) = fem.get("max_modes").and_then(Value::as_u64) {
            foster.max_modes = mm as usize;
            port_foster.max_modes = foster.max_modes;
        }
        if let Some(fmin) = fem.get("f_min_ghz").and_then(Value::as_f64) {
            foster.f_min_hz = fmin.max(0.0) * 1.0e9;
            port_foster.f_min_hz = foster.f_min_hz;
        } else if let Some(fmin) = fem.get("f_min_hz").and_then(Value::as_f64) {
            foster.f_min_hz = fmin.max(0.0);
            port_foster.f_min_hz = foster.f_min_hz;
        }
        if let Some(fmax) = fem.get("f_max_ghz").and_then(Value::as_f64) {
            foster.f_max_hz = fmax.max(0.1) * 1.0e9;
            foster.f_max_explicit = true;
            port_foster.f_max_hz = foster.f_max_hz;
        } else if let Some(fmax) = fem.get("f_max_hz").and_then(Value::as_f64) {
            foster.f_max_hz = fmax.max(1.0e6);
            foster.f_max_explicit = true;
            port_foster.f_max_hz = foster.f_max_hz;
        }
        if let Some(fdc) = fem.get("f_dc_cutoff_hz").and_then(Value::as_f64) {
            foster.f_dc_cutoff_hz = fdc.max(0.0);
            port_foster.f_dc_cutoff_hz = foster.f_dc_cutoff_hz;
        }
        if let Some(ord) = fem.get("vf_order").and_then(Value::as_u64) {
            port_foster.vf_order = Some(ord.max(1) as usize);
        }
        let rom = if let Some(s) = fem.get("em_slot").and_then(Value::as_str) {
            let res = self.resolve_fem_slot("em_slot", s)?;
            if let Some(rom_data) = CircuitRom::of(res) {
                Some(rom_data)
            } else if let Some(port_data) = DrivenPortData::of(res) {
                Some(synthesize_foster_from_port_data(&port_data, &port_foster)?.circuit_rom)
            } else {
                return Err(Error::invalid(format!(
                    "slot '{s}' does not contain a passive CircuitRom or DrivenPortData payload"
                )));
            }
        } else {
            None
        };
        let junctions = match fem.get("junctions").filter(|v| !v.is_null()) {
            Some(v) => parse_junction_overlays(v)?,
            None => Vec::new(),
        };
        let mut opts = FemBridgeOptions {
            name: args.get("name").and_then(Value::as_str).map(str::to_string),
            c_j_included_in_fem: fem.get("c_j_included_in_fem").and_then(Value::as_bool).unwrap_or(false),
            foster,
            ..Default::default()
        };
        if let Some(bval) = args.get("basis").filter(|v| !v.is_null()) {
            opts.basis = serde_json::from_value(bval.clone())
                .map_err(|e| Error::invalid(format!("invalid circuit basis options: {e}")))?;
        }
        if let Some(fg) = args.get("flux_grouping").filter(|v| !v.is_null()) {
            opts.flux_grouping = serde_json::from_value::<FluxGrouping>(fg.clone())
                .map_err(|e| Error::invalid(format!("invalid flux_grouping: {e}")))?;
        }
        if let Some(lf) = args.get("loop_flux_phi0").and_then(Value::as_object) {
            for (k, v) in lf {
                opts.loop_flux_phi0.insert(k.clone(), require_finite(v, k)?);
            }
        }
        if let Some(ng) = args.get("offset_charges").and_then(Value::as_object) {
            for (k, v) in ng {
                opts.offset_charges.insert(k.clone(), require_finite(v, k)?);
            }
        }
        if let Some(tn) = fem.get("terminal_nodes").and_then(Value::as_object) {
            let mut map = BTreeMap::new();
            for (k, v) in tn {
                let pair = v
                    .as_array()
                    .filter(|a| a.len() == 2)
                    .ok_or_else(|| Error::invalid("terminal_nodes entries must be `[node_a, node_b]`"))?;
                let na = pair[0].as_str().ok_or_else(|| Error::invalid("terminal node_a must be string"))?;
                let nb = pair[1].as_str().ok_or_else(|| Error::invalid("terminal node_b must be string"))?;
                map.insert(k.clone(), (na.to_string(), nb.to_string()));
            }
            opts.terminal_nodes = map;
        }
        Ok(build_circuit_spec_from_fem(cap.as_ref(), ind.as_ref(), rom.as_ref(), &junctions, &opts)?.0)
    }

    pub(crate) fn cmd_circuit_quantize(&mut self, args: &Value) -> Result<Value, Error> {
        let spec = if let Some(fem_val) = args.get("from_fem").filter(|v| !v.is_null()) {
            if args.get("branches").is_some_and(|v| !v.is_null()) {
                return Err(Error::invalid("specify either `branches` or `from_fem`, not both"));
            }
            self.build_from_fem_spec(args, fem_val)?
        } else {
            parse_circuit_spec_value(args)?
        };
        let (report, state) = quantize_circuit(&spec)?;
        let summary = report.to_summary_json();
        let handle = self.circuit_runs.insert(state);
        let mut out = match summary {
            Value::Object(m) => m,
            _ => Map::new(),
        };
        out.insert("handle".into(), Value::String(handle));
        Ok(Value::Object(out))
    }

    pub(crate) fn start_circuit_sweep(&mut self, args: &Value) -> Result<JobId, Error> {
        let spec = if let Some(handle) = args.get("handle").and_then(Value::as_str) {
            self.circuit_runs.get_mut(handle)?.spec.clone()
        } else {
            parse_circuit_spec_value(args)?
        };
        let axis_a_val = args.get("axis_a").ok_or_else(|| Error::invalid("`axis_a` is required"))?;
        let axis_a = parse_sweep_axis(axis_a_val, "axis_a")?;
        let axis_b = match args.get("axis_b").filter(|v| !v.is_null()) {
            Some(v) => Some(parse_sweep_axis(v, "axis_b")?),
            None => None,
        };
        let with_derivative = args.get("with_derivative").and_then(Value::as_bool).unwrap_or(false);
        let req = CircuitSweepRequest { axis_a, axis_b, with_derivative };

        let mut submit = Submit::new("circuit sweep", Lane::Heavy);
        submit.owner = self.owner.clone();
        let job_id = self.jobs.submit(submit, move |progress| {
            let _p = femcore::progress::install(&progress);
            progress.mirror("sweeping circuit parameters", 0.0, None, None);
            let report = sweep_circuit(&spec, &req)?;
            let val = serde_json::to_value(report).map_err(|e| Error::invalid(e.to_string()))?;
            Ok(JobOutput::CircuitSweep(val))
        });
        self.pending.insert(job_id, Pending::CircuitSweep);
        Ok(job_id)
    }

    pub(crate) fn cmd_circuit_sweep(&mut self, args: &Value) -> Result<Value, Error> {
        let wait = args.get("wait").and_then(Value::as_bool).unwrap_or(true);
        let job_id = self.start_circuit_sweep(args)?;
        if wait {
            self.wait(job_id)
        } else {
            Ok(json!({ "job": job_id }))
        }
    }

    pub(crate) fn cmd_circuit_inspect(&mut self, args: &Value) -> Result<Value, Error> {
        let handle = args
            .get("handle")
            .and_then(Value::as_str)
            .ok_or_else(|| Error::invalid("`handle` is required and must be text"))?;
        let query_name = args
            .get("query")
            .and_then(Value::as_str)
            .ok_or_else(|| Error::invalid("`query` is required and must be text"))?;

        let query = match query_name {
            "levels" => CircuitInspectQuery::Levels,
            "effective_hamiltonian" | "h_eff" => CircuitInspectQuery::EffectiveHamiltonian,
            "basis" => CircuitInspectQuery::Basis,
            "matrix_element" => {
                let op_str = args.get("operator").and_then(Value::as_str).ok_or_else(|| {
                    Error::invalid("matrix_element requires `operator` ('charge', 'flux', 'cos_phi', or 'sin_phi')")
                })?;
                let operator = serde_json::from_value(Value::String(op_str.to_string()))
                    .map_err(|e| Error::invalid(format!("invalid `operator` '{op_str}': {e}")))?;
                let mode = args.get("mode").and_then(Value::as_u64).map(|v| v as usize);
                let junction = args.get("junction").and_then(Value::as_str).map(str::to_string);
                let n_states = args.get("n_states").and_then(Value::as_u64).map(|v| v as usize);
                CircuitInspectQuery::MatrixElement { operator, mode, junction, n_states }
            }
            "derivative" => {
                let param_kind = args
                    .get("param_kind")
                    .and_then(Value::as_str)
                    .ok_or_else(|| {
                        Error::invalid("derivative requires `param_kind` ('flux_phi0', 'ej_hz', or 'offset_charge')")
                    })?
                    .to_string();
                let param_key = args
                    .get("param_key")
                    .and_then(Value::as_str)
                    .ok_or_else(|| Error::invalid("derivative requires `param_key`"))?
                    .to_string();
                CircuitInspectQuery::Derivative { param_kind, param_key }
            }
            "coherence" => {
                let mut req: CoherenceRequest = match args.get("noise_params").filter(|v| !v.is_null()) {
                    Some(v) => serde_json::from_value(v.clone())
                        .map_err(|e| Error::invalid(format!("invalid `noise_params`: {e}")))?,
                    None => CoherenceRequest::default(),
                };
                if let Some(s) = args.get("tls_slot").and_then(Value::as_str) {
                    let (model, res) = self.resolve_fem_slot_with_model("tls_slot", s)?;
                    if !nyx_analysis::tls_participation_applies(res) {
                        return Err(Error::invalid(format!(
                            "slot '{s}' cannot evaluate 3D FEM TLS participations (requires electrostatic/EM field)"
                        )));
                    }
                    let tls_rep = nyx_analysis::tls_participation(model.mesh(), res)?;
                    let meta = TlsMeta::of(res).unwrap_or_default();
                    let ifaces = meta.interfaces.as_ref();
                    let td_ma = ifaces.and_then(|i| i.ma.as_ref()).map_or(1.0e-3, |i| i.tan_delta);
                    let td_ms = ifaces.and_then(|i| i.ms.as_ref()).map_or(1.0e-3, |i| i.tan_delta);
                    let td_sa = ifaces.and_then(|i| i.sa.as_ref()).map_or(1.0e-3, |i| i.tan_delta);
                    if tls_rep.p_ma > 0.0 {
                        req.tls_interfaces.push(TlsInterfaceInput {
                            name: "MA".into(),
                            participation: tls_rep.p_ma,
                            tan_delta: td_ma,
                        });
                    }
                    if tls_rep.p_ms > 0.0 {
                        req.tls_interfaces.push(TlsInterfaceInput {
                            name: "MS".into(),
                            participation: tls_rep.p_ms,
                            tan_delta: td_ms,
                        });
                    }
                    if tls_rep.p_sa > 0.0 {
                        req.tls_interfaces.push(TlsInterfaceInput {
                            name: "SA".into(),
                            participation: tls_rep.p_sa,
                            tan_delta: td_sa,
                        });
                    }
                }
                CircuitInspectQuery::Coherence { request: Box::new(req) }
            }
            "gate_invariants" => {
                let t_s = args.get("gate_time_s").filter(|v| !v.is_null());
                let t_ns = args.get("gate_time_ns").filter(|v| !v.is_null());
                if t_s.is_some() && t_ns.is_some() {
                    return Err(Error::invalid("specify at most one of `gate_time_s` or `gate_time_ns`"));
                }
                let gate_time_s = if let Some(v) = t_s {
                    Some(require_finite_pos(v, "gate_time_s")?)
                } else if let Some(v) = t_ns {
                    Some(require_finite_pos(v, "gate_time_ns")? * 1.0e-9)
                } else {
                    None
                };
                CircuitInspectQuery::GateInvariants { gate_time_s }
            }
            "spectral_bounds" => {
                let max_levels = match args.get("max_levels").filter(|v| !v.is_null()) {
                    Some(v) => {
                        let n = v.as_u64().ok_or_else(|| {
                            Error::invalid("`max_levels` for spectral_bounds query must be an integer >= 1")
                        })? as usize;
                        if n == 0 {
                            return Err(Error::invalid("`max_levels` for spectral_bounds query must be >= 1"));
                        }
                        Some(n)
                    }
                    None => None,
                };
                CircuitInspectQuery::SpectralBounds { max_levels }
            }
            "block_diagonalize" => {
                let blocks_val = args.get("blocks").ok_or_else(|| {
                    Error::invalid("block_diagonalize query requires `blocks` array of { label, bare_labels }")
                })?;
                let blocks: Vec<CsmBlockSpec> = serde_json::from_value(blocks_val.clone()).map_err(|e| {
                    Error::invalid(format!("invalid `blocks` specification for block_diagonalize query: {e}"))
                })?;
                CircuitInspectQuery::BlockDiagonalize { blocks }
            }
            "floquet" => {
                let fp = args
                    .get("floquet_params")
                    .ok_or_else(|| Error::invalid("floquet query requires `floquet_params` object"))?;
                let req: FloquetRequest = serde_json::from_value(fp.clone())
                    .map_err(|e| Error::invalid(format!("invalid `floquet_params`: {e}")))?;
                CircuitInspectQuery::Floquet { request: Box::new(req) }
            }
            "bode_fano" => {
                let req: BodeFanoRequest = match args.get("bode_fano_params") {
                    Some(v) if !v.is_null() => serde_json::from_value(v.clone())
                        .map_err(|e| Error::invalid(format!("invalid `bode_fano_params`: {e}")))?,
                    _ => BodeFanoRequest::default(),
                };
                CircuitInspectQuery::BodeFano { request: Box::new(req) }
            }
            "kyp_synthesis" => {
                let g_gyr_r: Option<Vec<Vec<f64>>> = match args.get("g_gyr_r") {
                    Some(v) if !v.is_null() => Some(
                        serde_json::from_value(v.clone())
                            .map_err(|e| Error::invalid(format!("invalid `g_gyr_r` matrix: {e}")))?,
                    ),
                    _ => None,
                };
                CircuitInspectQuery::KypSynthesis { g_gyr_r }
            }
            "time_evolve" => {
                let req: TimeEvolveRequest = match args.get("time_evolve_params") {
                    Some(v) if !v.is_null() => serde_json::from_value(v.clone())
                        .map_err(|e| Error::invalid(format!("invalid `time_evolve_params`: {e}")))?,
                    _ => TimeEvolveRequest::default(),
                };
                CircuitInspectQuery::TimeEvolve { request: Box::new(req) }
            }
            "krotov_optimize" => {
                let opts: KrotovOptions = match args.get("krotov_params") {
                    Some(v) if !v.is_null() => serde_json::from_value(v.clone())
                        .map_err(|e| Error::invalid(format!("invalid `krotov_params`: {e}")))?,
                    _ => KrotovOptions::default(),
                };
                CircuitInspectQuery::KrotovOptimize { options: Box::new(opts) }
            }
            "open_system" => {
                let req: OpenSystemRequest = match args.get("open_system_params") {
                    Some(v) if !v.is_null() => serde_json::from_value(v.clone())
                        .map_err(|e| Error::invalid(format!("invalid `open_system_params`: {e}")))?,
                    _ => OpenSystemRequest::default(),
                };
                CircuitInspectQuery::OpenSystem { request: Box::new(req) }
            }
            "instanton" => {
                let req: InstantonRequest = match args.get("instanton_params") {
                    Some(v) if !v.is_null() => serde_json::from_value(v.clone())
                        .map_err(|e| Error::invalid(format!("invalid `instanton_params`: {e}")))?,
                    _ => InstantonRequest::default(),
                };
                CircuitInspectQuery::Instanton { request: Box::new(req) }
            }
            "deprit_normal_form" => {
                let req: DepritRequest = match args.get("deprit_params") {
                    Some(v) if !v.is_null() => serde_json::from_value(v.clone())
                        .map_err(|e| Error::invalid(format!("invalid `deprit_params`: {e}")))?,
                    _ => DepritRequest::default(),
                };
                CircuitInspectQuery::DepritNormalForm { request: Box::new(req) }
            }
            other => {
                return Err(Error::invalid(format!(
                    "unknown circuit_inspect query '{other}' (expected 'levels', 'effective_hamiltonian', 'basis', 'matrix_element', 'derivative', 'coherence', 'gate_invariants', 'spectral_bounds', 'block_diagonalize', 'floquet', 'bode_fano', 'kyp_synthesis', 'time_evolve', 'krotov_optimize', 'open_system', 'instanton', or 'deprit_normal_form')"
                )));
            }
        };

        let rom_opt: Option<CircuitRom> = if matches!(
            query,
            CircuitInspectQuery::Coherence { .. }
                | CircuitInspectQuery::BodeFano { .. }
                | CircuitInspectQuery::KypSynthesis { .. }
        ) {
            if let Some(s) = args.get("em_slot").and_then(Value::as_str) {
                let res = self.resolve_fem_slot("em_slot", s)?;
                Some(CircuitRom::of(res).ok_or_else(|| {
                    Error::invalid(format!("slot '{s}' does not contain a passive CircuitRom payload"))
                })?)
            } else {
                None
            }
        } else {
            None
        };

        let state = self.circuit_runs.get_mut(handle)?;
        inspect_circuit_with_rom(state, &query, rom_opt.as_ref())
    }

    pub(crate) fn cmd_circuit_export(&mut self, args: &Value) -> Result<Value, Error> {
        let handle = args
            .get("handle")
            .and_then(Value::as_str)
            .ok_or_else(|| Error::invalid("`handle` is required and must be text"))?;
        let path_str = args
            .get("path")
            .and_then(Value::as_str)
            .ok_or_else(|| Error::invalid("`path` is required and must be text"))?;
        let fmt = args.get("format").and_then(Value::as_str).unwrap_or_else(|| {
            if path_str.to_ascii_lowercase().ends_with(".csv") {
                "csv"
            } else {
                "json"
            }
        });

        let state = self.circuit_runs.get_mut(handle)?;
        let content = export_circuit(state, fmt)?;
        let path = std::path::Path::new(path_str);
        if let Some(parent) = path.parent().filter(|p| !p.as_os_str().is_empty()) {
            std::fs::create_dir_all(parent)
                .map_err(|e| Error::invalid(format!("failed creating directory {}: {e}", parent.display())))?;
        }
        crate::path_guard::write_atomic_exclusive(path, content.as_bytes())
            .map_err(|e| Error::invalid(format!("failed writing {path_str}: {e}")))?;

        Ok(json!({
            "ok": true,
            "handle": handle,
            "path": path_str,
            "format": fmt.to_ascii_lowercase(),
            "bytes": content.len(),
        }))
    }
}

#[cfg(test)]
mod tests {
    use crate::engine::Stored;
    use serde_json::json;

    #[test]
    fn engine_circuit_commands_unit_aliases_lru_sweep_inspect_export_and_path_guard() {
        let root = std::env::temp_dir().join(format!("nyx-engine-circuit-test-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();

        let mut e = crate::engine::Engine::new();
        e.set_path_root(Some(&root)).unwrap();

        // 1. Quantize using convenience unit suffixes (c_fF, e_j_GHz, c_j_fF, e_c_GHz)
        let q = e
            .call(
                "circuit_quantize",
                &json!({
                    "name": "fluxonium_alias",
                    "branches": [
                        { "name": "C_s", "node_a": "0", "node_b": "1", "type": "capacitor", "c_fF": 18.0 },
                        { "name": "L_s", "node_a": "0", "node_b": "1", "type": "inductor", "l_nH": 220.0 },
                        { "name": "JJ", "node_a": "0", "node_b": "1", "type": "junction", "e_j_GHz": 4.5, "c_j_fF": 2.0 }
                    ],
                    "loop_flux_phi0": { "JJ": 0.25 },
                    "basis": { "n_ho_cut": 35, "n_evals": 6 }
                }),
            )
            .unwrap();
        let h1 = q["handle"].as_str().unwrap().to_string();
        assert_eq!(h1, "circ_1");
        let f01 = q["spectrum"]["f01_hz"][0].as_f64().unwrap();
        assert!(f01 > 1.0e9 && f01 < 10.0e9);

        // 2. Inspect all query forms
        let lv = e.call("circuit_inspect", &json!({ "handle": h1, "query": "levels" })).unwrap();
        assert_eq!(lv["evals_hz"].as_array().unwrap().len(), 6);
        let he = e.call("circuit_inspect", &json!({ "handle": h1, "query": "effective_hamiltonian" })).unwrap();
        assert!(he["h_eff"]["h_eff_re_hz"].as_array().unwrap().len() >= 2);
        let ba = e.call("circuit_inspect", &json!({ "handle": h1, "query": "basis" })).unwrap();
        assert_eq!(ba["hilbert_dim"], 35);
        let me = e
            .call(
                "circuit_inspect",
                &json!({ "handle": h1, "query": "matrix_element", "operator": "flux", "mode": 0, "n_states": 4 }),
            )
            .unwrap();
        assert_eq!(me["dim"], 4);
        let df = e
            .call(
                "circuit_inspect",
                &json!({ "handle": h1, "query": "derivative", "param_kind": "flux_phi0", "param_key": "JJ" }),
            )
            .unwrap();
        assert_eq!(df["de_dparam"].as_array().unwrap().len(), 6);
        let coh = e
            .call(
                "circuit_inspect",
                &json!({
                    "handle": h1,
                    "query": "coherence",
                    "noise_params": { "q_cap": 1.0e6, "a_flux_phi0": 1.0e-6, "x_qp": 1.0e-7 }
                }),
            )
            .unwrap();
        assert!(coh["t1_s"].as_f64().unwrap().is_finite() && coh["t1_s"].as_f64().unwrap() > 0.0);
        assert!(coh["t_phi_s"].as_f64().unwrap().is_finite() && coh["t_phi_s"].as_f64().unwrap() > 0.0);
        assert!(coh["t2_s"].as_f64().unwrap().is_finite() && coh["t2_s"].as_f64().unwrap() > 0.0);

        // 3. Sweep blocking and async job wait=false + job_wait
        let sw_sync = e
            .call(
                "circuit_sweep",
                &json!({
                    "handle": h1,
                    "axis_a": { "param_kind": "ej_GHz", "param_key": "JJ", "values": [4.0, 4.5, 5.0] },
                    "with_derivative": true,
                    "wait": true
                }),
            )
            .unwrap();
        assert_eq!(sw_sync["points"].as_array().unwrap().len(), 3);
        assert!(sw_sync["points"][0]["derivative"]["de_dparam"].is_array());

        let sw_async = e
            .call(
                "circuit_sweep",
                &json!({
                    "handle": h1,
                    "axis_a": { "param_kind": "flux_phi0", "param_key": "JJ", "values": [0.2, 0.3] },
                    "wait": false
                }),
            )
            .unwrap();
        let job_id = sw_async["job"].as_u64().unwrap();
        let waited = e.call("job_wait", &json!({ "id": job_id })).unwrap();
        assert_eq!(waited["points"].as_array().unwrap().len(), 2);

        // 4. Export CSV + JSON & verify path_guard confinement
        let ex_csv = e.call("circuit_export", &json!({ "handle": h1, "path": "spec.csv" })).unwrap();
        assert_eq!(ex_csv["format"], "csv");
        assert!(root.join("spec.csv").is_file());
        let ex_json = e.call("circuit_export", &json!({ "handle": h1, "path": "nested/out.json" })).unwrap();
        assert_eq!(ex_json["format"], "json");
        assert!(root.join("nested/out.json").is_file());
        assert!(e.call("circuit_export", &json!({ "handle": h1, "path": "../escape.json" })).is_err());

        // 5. Verify e_c_GHz alias and LRU cache cap 16 eviction
        for _ in 0..16 {
            let _ = e
                .call(
                    "circuit_quantize",
                    &json!({
                        "branches": [
                            { "name": "C", "node_a": "0", "node_b": "1", "type": "capacitor", "e_c_GHz": 0.3 },
                            { "name": "J", "node_a": "0", "node_b": "1", "type": "junction", "e_j_GHz": 15.0 }
                        ],
                        "basis": { "n_charge_cut": 9, "n_evals": 4 }
                    }),
                )
                .unwrap();
        }
        assert!(e.call("circuit_inspect", &json!({ "handle": h1, "query": "levels" })).is_err());

        // 6. Verify from_fem bridge with stashed CapacitanceMatrixData and CircuitRom
        use nyx_physics::{CapacitanceMatrixData, CircuitRom, RomPort, SolveResult};
        use std::f64::consts::PI;
        use std::sync::Arc;
        e.call("project_new", &json!({ "title": "from_fem", "dim": 2, "h": 1.0 })).unwrap();
        e.call("add_rect", &json!({ "name": "box", "min": [0.0, 0.0], "max": [1.0, 1.0] })).unwrap();
        e.call("add_overlay", &json!({ "regions": [{ "name": "box", "input": "box", "kind": "Material" }] })).unwrap();
        let mesh_job = e.start_mesh().unwrap();
        e.wait(mesh_job).unwrap();
        let mesh_arc = e.model.as_ref().unwrap().1.clone();

        let cap = CapacitanceMatrixData {
            terminals: vec!["pad_a".into(), "pad_b".into()],
            maxwell_matrix_f: vec![vec![70.0e-15, -10.0e-15], vec![-10.0e-15, 70.0e-15]],
            mutual_matrix_f: vec![vec![60.0e-15, 10.0e-15], vec![10.0e-15, 60.0e-15]],
            ec_matrix_hz: vec![vec![0.0; 2]; 2],
            maxwell_lower_matrix_f: None,
            maxwell_upper_matrix_f: None,
            maxwell_mid_matrix_f: None,
            maxwell_error_bound_f: None,
            conductance_matrix_s: None,
            q_dielectric_matrix: None,
            adapt_history: Vec::new(),
        };
        let cap_res = Arc::new(SolveResult { scalars: vec![cap.scalar()], ..Default::default() });
        e.saved_results.insert(
            "cap_s".into(),
            (
                Stored {
                    result: cap_res,
                    key: String::new(),
                    job: 0,
                    at: std::time::Instant::now(),
                    model: mesh_arc.clone(),
                    run: None,
                },
                None,
            ),
        );

        let mu0 = 4.0 * PI * 1e-7;
        let eps0 = 1.0 / (mu0 * 299_792_458.0 * 299_792_458.0);
        let rom = CircuitRom {
            ports: vec![RomPort {
                name: "Q1".into(),
                kind: "lumped_jj".into(),
                l_j_h: None,
                e_j_hz: Some(15.0e9),
                c_j_f: 2.0e-15,
                e_l_hz: None,
                phi_ext_rad: 0.0,
                n_g: 0.0,
                squid_asymmetry: None,
                z0_ohm: None,
                direction: [0.0, 1.0, 0.0],
                formulation: "lumped".into(),
                dc_shunted: Some(false),
            }],
            r_static: 0,
            r_dyn: 1,
            k_r: vec![vec![0.0]],
            c_r: Vec::new(),
            m_r: vec![vec![75.0e-15 / eps0]],
            b_r: vec![vec![1.0]],
            c_port_f: Vec::new(),
            modes: Vec::new(),
        };
        let rom_res = Arc::new(SolveResult { scalars: vec![rom.scalar()], ..Default::default() });
        e.saved_results.insert(
            "em_s".into(),
            (
                Stored {
                    result: rom_res,
                    key: String::new(),
                    job: 0,
                    at: std::time::Instant::now(),
                    model: mesh_arc,
                    run: None,
                },
                None,
            ),
        );

        let q_cap = e
            .call(
                "circuit_quantize",
                &json!({
                    "from_fem": {
                        "cap_slot": "cap_s",
                        "junctions": [{ "name": "JJ", "node_a": "pad_a", "node_b": "pad_b", "e_j_GHz": 15.0, "c_j_fF": 5.0 }]
                    },
                    "basis": { "n_charge_cut": 11, "n_evals": 4 }
                }),
            )
            .unwrap();
        assert!(q_cap["spectrum"]["f01_hz"][0].as_f64().unwrap() > 6.0e9);

        let q_rom = e
            .call(
                "circuit_quantize",
                &json!({
                    "from_fem": { "em_slot": "em_s" },
                    "basis": { "n_charge_cut": 11, "n_evals": 4 }
                }),
            )
            .unwrap();
        assert!(q_rom["spectrum"]["f01_hz"][0].as_f64().unwrap() > 4.5e9);

        // 7. Verify Wave A Jacobi-Davidson solver selection and Makhlin/Weyl gate_invariants query
        let q_2q = e
            .call(
                "circuit_quantize",
                &json!({
                    "name": "two_qubit_cz",
                    "branches": [
                        { "name": "J1", "node_a": "0", "node_b": "1", "type": "junction", "e_j_GHz": 16.0, "c_j_fF": 70.0 },
                        { "name": "J2", "node_a": "0", "node_b": "2", "type": "junction", "e_j_GHz": 11.0, "c_j_fF": 68.0 },
                        { "name": "Cc", "node_a": "1", "node_b": "2", "type": "capacitor", "c_fF": 1.2 }
                    ],
                    "basis": { "n_charge_cut": 17, "n_evals": 8, "eigensolver": "jacobi_davidson", "tol": 1.0e-10 }
                }),
            )
            .unwrap();
        assert_eq!(q_2q["solver_used"], "matrix_free_jacobi_davidson");
        let h_2q = q_2q["handle"].as_str().unwrap();

        let gi_auto = e.call("circuit_inspect", &json!({ "handle": h_2q, "query": "gate_invariants" })).unwrap();
        assert!(gi_auto["is_perfect_entangler"].as_bool().unwrap());
        assert!(gi_auto["gate_distances_rad"]["cnot_cz"].as_f64().unwrap() < 5.0e-2);
        assert!(gi_auto["pauli_hz"].as_object().unwrap().len() == 16);

        let gi_fixed = e
            .call("circuit_inspect", &json!({ "handle": h_2q, "query": "gate_invariants", "gate_time_ns": 100.0 }))
            .unwrap();
        assert!((gi_fixed["gate_time_s"].as_f64().unwrap() - 100.0e-9).abs() < 1e-18);

        // Exercise PO-DVR basis + Kato-Temple spectral_bounds on fluxonium
        let q_po = e
            .call(
                "circuit_quantize",
                &json!({
                    "name": "fluxonium_po_dvr",
                    "branches": [
                        { "name": "C", "node_a": "0", "node_b": "1", "type": "capacitor", "c_fF": 19.37024 },
                        { "name": "L", "node_a": "0", "node_b": "1", "type": "inductor", "l_nH": 326.923 },
                        { "name": "JJ", "node_a": "0", "node_b": "1", "type": "junction", "e_j_GHz": 4.0 }
                    ],
                    "loop_flux_phi0": { "JJ": 0.5 },
                    "basis": { "extended_basis": "po_dvr", "n_po_dvr": 16, "n_evals": 6 }
                }),
            )
            .unwrap();
        assert_eq!(q_po["hilbert_dim"], 16);
        let h_po = q_po["handle"].as_str().unwrap();
        let sb =
            e.call("circuit_inspect", &json!({ "handle": h_po, "query": "spectral_bounds", "max_levels": 5 })).unwrap();
        assert_eq!(sb["n_levels"], 5);
        assert_eq!(sb["n_certified"], 5);
        assert!(sb["max_certified_half_width_hz"].as_f64().unwrap() < 1.0);

        // Exercise multi-block CSM block_diagonalize on the coupled two-transmon handle h_2q
        let bd = e
            .call(
                "circuit_inspect",
                &json!({
                    "handle": h_2q,
                    "query": "block_diagonalize",
                    "blocks": [
                        { "label": "vac", "bare_labels": ["|0,0>"] },
                        { "label": "single_exc", "bare_labels": ["|0,1>", "|1,0>"] },
                        { "label": "two_exc", "bare_labels": ["|0,2>", "|1,1>", "|2,0>"] }
                    ]
                }),
            )
            .unwrap();
        assert_eq!(bd["n_blocks"], 3);
        assert_eq!(bd["total_dim"], 6);
        assert!(bd["max_unitarity_err"].as_f64().unwrap() < 1e-12);
        assert!(bd["max_isospectral_err_hz"].as_f64().unwrap() < 1.0);

        // 8. Wave B: Gyrator non-reciprocal quantization, Floquet, Bode-Fano, and KYP ROM synthesis
        let gyr_q = e
            .call(
                "circuit_quantize",
                &json!({
                    "name": "gyr_2osc_eng",
                    "branches": [
                        { "name": "C1", "type": "capacitor", "node_a": "0", "node_b": "1", "c_fF": 50.0 },
                        { "name": "L1", "type": "inductor", "node_a": "0", "node_b": "1", "l_nH": 15.0 },
                        { "name": "C2", "type": "capacitor", "node_a": "0", "node_b": "2", "c_fF": 50.0 },
                        { "name": "L2", "type": "inductor", "node_a": "0", "node_b": "2", "l_nH": 15.0 }
                    ],
                    "gyrators": [
                        { "name": "G12", "port1_a": "0", "port1_b": "1", "port2_a": "0", "port2_b": "2", "g_mS": 0.4 }
                    ],
                    "basis": { "n_ho_cut": 4, "n_evals": 6 }
                }),
            )
            .unwrap();
        let h_gyr = gyr_q["handle"].as_str().unwrap();
        assert_eq!(gyr_q["transform"]["has_gyrators"], true);
        let f_split =
            gyr_q["spectrum"]["evals_hz"][2].as_f64().unwrap() - gyr_q["spectrum"]["evals_hz"][1].as_f64().unwrap();
        assert!(f_split > 1.0e8, "gyrator must lift degeneracy between modes: split={f_split}");

        let fl_res = e
            .call(
                "circuit_inspect",
                &json!({
                    "handle": h_gyr,
                    "query": "floquet",
                    "floquet_params": {
                        "drive_freq_hz": 5.5e9,
                        "drive_amplitudes_hz": [0.0, 2.0e8],
                        "n_harmonics": 4,
                        "n_states": 5
                    }
                }),
            )
            .unwrap();
        assert_eq!(fl_res["points"].as_array().unwrap().len(), 2);

        let bf_res = e
            .call(
                "circuit_inspect",
                &json!({
                    "handle": h_gyr,
                    "query": "bode_fano",
                    "bode_fano_params": {
                        "center_freq_hz": 7.0e9,
                        "bandwidth_hz": 4.0e9,
                        "matching_order_n": 3,
                        "load_r_ohm": 50.0,
                        "load_c_f": 2.0e-12,
                        "target_reflection_db": -20.0
                    }
                }),
            )
            .unwrap();
        assert_eq!(bf_res["target_is_physically_feasible"], false);

        let kyp_res = e
            .call(
                "circuit_inspect",
                &json!({
                    "handle": q_rom["handle"].as_str().unwrap(),
                    "query": "kyp_synthesis",
                    "em_slot": "em_s"
                }),
            )
            .unwrap();
        assert_eq!(kyp_res["kyp"]["is_passive"], true);

        // 9. Wave C: ZakModular, adaptive_hd, Chebyshev time_evolve, Krotov, open_system, instanton, Deprit
        let q_zak = e
            .call(
                "circuit_quantize",
                &json!({
                    "name": "fluxonium_zak",
                    "branches": [
                        { "name": "C", "node_a": "0", "node_b": "1", "type": "capacitor", "c_fF": 19.37024 },
                        { "name": "L", "node_a": "0", "node_b": "1", "type": "inductor", "l_nH": 326.923 },
                        { "name": "JJ", "node_a": "0", "node_b": "1", "type": "junction", "e_j_GHz": 4.0 }
                    ],
                    "loop_flux_phi0": { "JJ": 0.5 },
                    "basis": { "extended_basis": "zak_modular", "n_zak_q": 6, "n_zak_p": 6, "n_evals": 6 }
                }),
            )
            .unwrap();
        let h_zak = q_zak["handle"].as_str().unwrap();
        assert_eq!(q_zak["hilbert_dim"], 36);

        let inst_res = e
            .call(
                "circuit_inspect",
                &json!({ "handle": h_zak, "query": "instanton", "instanton_params": { "mode_index": 0 } }),
            )
            .unwrap();
        assert!(inst_res["euclidean_action_hbar"].as_f64().unwrap() > 1.0);

        let te_res = e
            .call(
                "circuit_inspect",
                &json!({ "handle": h_zak, "query": "time_evolve", "time_evolve_params": { "duration_s": 5.0e-9, "initial_state": 1, "n_sample_steps": 4 } }),
            )
            .unwrap();
        assert!(te_res["norm_drift"].as_f64().unwrap() < 1.0e-12);

        let os_res = e
            .call(
                "circuit_inspect",
                &json!({ "handle": h_zak, "query": "open_system", "open_system_params": { "temp_k": 0.05, "secular": true } }),
            )
            .unwrap();
        assert!(os_res["max_gibbs_err"].as_f64().unwrap() < 1.0e-9);

        let q_ahd = e
            .call(
                "circuit_quantize",
                &json!({
                    "name": "transmon_ahd",
                    "branches": [
                        { "name": "C1", "node_a": "0", "node_b": "1", "type": "capacitor", "c_fF": 80.0 },
                        { "name": "JJ1", "node_a": "0", "node_b": "1", "type": "junction", "e_j_GHz": 12.0 },
                        { "name": "C2", "node_a": "0", "node_b": "2", "type": "capacitor", "c_fF": 80.0 },
                        { "name": "L2", "node_a": "0", "node_b": "2", "type": "inductor", "l_nH": 12.0 },
                        { "name": "Cg", "node_a": "1", "node_b": "2", "type": "capacitor", "c_fF": 5.0 }
                    ],
                    "basis": { "n_ho_cut": 6, "n_charge_cut": 4, "n_evals": 4, "adaptive_hd": true }
                }),
            )
            .unwrap();
        assert_eq!(q_ahd["used_hierarchy"], true);
        let h_ahd = q_ahd["handle"].as_str().unwrap();

        let dep_res = e
            .call(
                "circuit_inspect",
                &json!({ "handle": h_ahd, "query": "deprit_normal_form", "deprit_params": { "lie_order": 2 } }),
            )
            .unwrap();
        assert!(!dep_res["self_kerr_hz"].as_array().unwrap().is_empty());

        let kr_res = e
            .call(
                "circuit_inspect",
                &json!({
                    "handle": h_ahd,
                    "query": "krotov_optimize",
                    "krotov_params": { "duration_s": 10.0e-9, "n_steps": 120, "max_iters": 6, "n_states": 4 }
                }),
            )
            .unwrap();
        assert!(kr_res["is_monotonic"].as_bool().unwrap());

        // 8. Verify DrivenPortData (nyx-sms::piezo_driven BVD style) + from_fem.junctions synthesis
        use nyx_physics::DrivenPortData;
        let f_s_hz = 5.0e9_f64;
        let c0_f = 60.0e-15_f64;
        let cm_f = 5.0e-15_f64;
        let l_m_h = 1.0 / ((2.0 * PI * f_s_hz).powi(2) * cm_f);
        let r_m_ohm = 0.05_f64;
        let r0_piezo = 50.0_f64;
        let p_freqs: Vec<f64> = (0..121).map(|i| 2.0e9 + 6.0e9 * (i as f64) / 120.0).collect();
        let mut p_z0 = Vec::with_capacity(p_freqs.len());
        let mut p_s = Vec::with_capacity(p_freqs.len());
        let mut p_z = Vec::with_capacity(p_freqs.len());
        let mut p_y = Vec::with_capacity(p_freqs.len());
        for &f in &p_freqs {
            let w = 2.0 * PI * f;
            // Y(w) = j*w*C0 + 1 / (R_m + j*(w*L_m - 1/(w*C_m))) in exp(+j*w*t) convention
            let z_mot_re = r_m_ohm;
            let z_mot_im = w * l_m_h - 1.0 / (w * cm_f);
            let z_den = z_mot_re * z_mot_re + z_mot_im * z_mot_im;
            let y_re = z_mot_re / z_den;
            let y_im = w * c0_f - z_mot_im / z_den;
            let y_n2 = y_re * y_re + y_im * y_im;
            let z_re = y_re / y_n2;
            let z_im = -y_im / y_n2;
            let s_den = (z_re + r0_piezo).powi(2) + z_im * z_im;
            let s_re = ((z_re - r0_piezo) * (z_re + r0_piezo) + z_im * z_im) / s_den;
            let s_im = (2.0 * r0_piezo * z_im) / s_den;
            p_z0.push(vec![[r0_piezo, 0.0]]);
            p_s.push(vec![vec![[s_re, s_im]]]);
            p_z.push(vec![vec![[z_re, z_im]]]);
            p_y.push(vec![vec![[y_re, y_im]]]);
        }
        let piezo_drv = DrivenPortData {
            freqs_hz: p_freqs.clone(),
            ports: vec!["piezo_elec".into()],
            z0_ohm: p_z0,
            s_matrix: p_s,
            z_matrix: p_z,
            y_matrix: p_y,
            hdm_solves: p_freqs.len(),
            rom_dim: 3,
            anchor_freqs_hz: vec![f_s_hz],
            max_residual: 1.0e-12,
        };
        let piezo_res = Arc::new(SolveResult { scalars: vec![piezo_drv.scalar()], ..Default::default() });
        e.saved_results.insert(
            "piezo_s".into(),
            (
                Stored {
                    result: piezo_res,
                    key: String::new(),
                    job: 0,
                    at: std::time::Instant::now(),
                    model: e.model.as_ref().unwrap().1.clone(),
                    run: None,
                },
                None,
            ),
        );
        let q_piezo = e
            .call(
                "circuit_quantize",
                &json!({
                    "from_fem": {
                        "em_slot": "piezo_s",
                        "junctions": [{ "name": "JJ_piezo", "node_a": "piezo_elec", "node_b": "gnd", "e_j_GHz": 16.0, "c_j_fF": 2.0 }],
                        "f_min_ghz": 1.0,
                        "f_max_ghz": 12.0,
                        "max_modes": 8
                    },
                    "basis": { "n_charge_cut": 11, "n_ho_cut": 7, "n_evals": 6 }
                }),
            )
            .unwrap();
        let f01_arr = q_piezo["spectrum"]["f01_hz"].as_array().unwrap();
        assert_eq!(f01_arr.len(), 2, "expected coupled piezo-transmon qubit + acoustic mode");
        assert!(
            f01_arr.iter().any(|v| (v.as_f64().unwrap() - f_s_hz).abs() < 0.35e9),
            "expected hybridized acoustic mode near 5 GHz, got {:?}",
            f01_arr
        );

        let _ = std::fs::remove_dir_all(&root);
    }
}
