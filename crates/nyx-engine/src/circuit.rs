// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Plain-dict superconducting circuit quantization engine handlers (`circuit_quantize`,
//! `circuit_sweep`, `circuit_inspect`, `circuit_export`), bounded LRU handle cache,
//! and engineering unit-suffix normalization (`c_fF`, `l_nH`, `e_j_GHz`, `e_c_GHz`).

use crate::engine::{Engine, Pending};
use crate::jobs::{JobId, JobOutput, Lane, Submit};
use nyx_analysis::circuit::{
    export_circuit, inspect_circuit, quantize_circuit, sweep_circuit, CircuitHandleState, CircuitInspectQuery,
    CircuitSweepAxis, CircuitSweepRequest,
};
use nyx_analysis::epr::{E_CHARGE, PLANCK_H};
use nyx_physics::{CircuitSpec, Error};
use serde_json::{json, Map, Value};
use std::collections::{HashMap, VecDeque};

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
        other => {
            return Err(Error::invalid(format!(
                "branches[{idx}] unknown type '{other}' (expected 'capacitor', 'inductor', or 'junction')"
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
        _ => {}
    }
    Ok(axis)
}

impl Engine {
    pub(crate) fn cmd_circuit_quantize(&mut self, args: &Value) -> Result<Value, Error> {
        let spec = parse_circuit_spec_value(args)?;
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
            other => {
                return Err(Error::invalid(format!(
                    "unknown circuit_inspect query '{other}' (expected 'levels', 'effective_hamiltonian', 'basis', 'matrix_element', or 'derivative')"
                )));
            }
        };

        let state = self.circuit_runs.get_mut(handle)?;
        inspect_circuit(state, &query)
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

        let _ = std::fs::remove_dir_all(&root);
    }
}
