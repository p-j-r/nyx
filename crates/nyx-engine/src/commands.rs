// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The commands: every action a front-end can take, by name, with JSON arguments, a JSON schema and a JSON reply. The window calls the typed
//! methods of `Engine` directly or these commands; the MCP server turns `catalog()` into its tool list and `call()` into its tool calls,
//! so a tool is a command and nothing else. The geometry tools are generated from `geomdesc` (gate G5: every operation, none picked by
//! hand), the physics-dependent schemas come from the registry.

use crate::engine::Engine;
use crate::geomdesc as gd;
use crate::geometry;
use crate::project::{MeshSettings, Project};
use crate::queue::QueueOpts;
use nyx_physics::{contract, BcSpec, Error, MaterialAssign, ProblemSpec, StudySpec};
use serde::Serialize;
use serde_json::{json, Map, Value};

/// How much a command changes or costs; a host may ask the person before an expensive or editing command.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Access {
    /// reads the project or the results
    Read,
    /// changes the project
    Edit,
    /// starts a mesh build or a solve, or writes files
    Expensive,
}

#[derive(Clone, Debug, Serialize)]
pub struct CommandDesc {
    pub name: String,
    pub title: String,
    pub description: String,
    pub access: Access,
    /// JSON Schema of the arguments
    pub schema: Value,
}

type R = Result<Value, Error>;

// ------------------------------------------------------------------------------------------------------------- schema helpers

fn text(doc: &str) -> Value {
    json!({ "type": "string", "description": doc })
}
fn number(doc: &str) -> Value {
    json!({ "type": "number", "description": doc })
}
fn int(doc: &str) -> Value {
    json!({ "type": "integer", "description": doc })
}
fn boolean(doc: &str) -> Value {
    json!({ "type": "boolean", "description": doc })
}
/// An expression of fields (ADR 90): a field name, a number, a handle or an operation object; `overlap` and `confinement` also take a list of them.
fn expr_schema(doc: &str) -> Value {
    json!({ "type": ["string", "number", "object", "array"], "description": doc })
}
fn parse_order_arg(val: &Value) -> Result<(u8, bool), Error> {
    match val {
        Value::String(s) if s == "auto" => Ok((2, true)),
        Value::String(s) => {
            Err(Error::invalid(format!("invalid `order` string '{s}' (expected an integer in 1..=8 or \"auto\")")))
        }
        Value::Number(n) => {
            if let Some(u) = n.as_u64() {
                Ok((u.min(u8::MAX as u64) as u8, false))
            } else if n.is_i64() {
                Err(Error::invalid("`order` must be a positive integer (1..=8) or \"auto\""))
            } else {
                Err(Error::invalid("`order` must be an integer (1..=8) or \"auto\""))
            }
        }
        _ => Err(Error::invalid("`order` must be an integer (1..=8) or \"auto\"")),
    }
}

fn parse_target_error_arg(val: &Value) -> Result<Option<f64>, Error> {
    match val {
        Value::Null => Ok(None),
        Value::Number(n) => match n.as_f64() {
            Some(x) if x.is_finite() && x > 0.0 => Ok(Some(x)),
            _ => Err(Error::invalid("`target_error` must be a finite positive number")),
        },
        _ => Err(Error::invalid("`target_error` must be a finite positive number")),
    }
}

fn object(doc: &str) -> Value {
    json!({ "type": "object", "description": doc })
}
fn leaf_sensitivity_objective_schema() -> Value {
    json!({
        "type": "object",
        "description": "scalar objective differentiated by discrete adjoint or modal sensitivity (`eigenfrequency`, `effective_index`, `quality_factor`, `transmission`, `splitter_balance`, `capacitance`, `compliance`, `target_temperature`, or `field_power`)",
        "properties": {
            "kind": {
                "type": "string",
                "enum": [
                    "eigenfrequency",
                    "effective_index",
                    "quality_factor",
                    "transmission",
                    "splitter_balance",
                    "capacitance",
                    "compliance",
                    "target_temperature",
                    "field_power"
                ],
                "description": "objective family"
            },
            "mode": int("0-based eigenmode index (default 0)"),
            "target_hz": number("optional target resonant frequency in Hz (switches objective to normalized squared mismatch)"),
            "scale_hz": number("optional normalization scale in Hz (> 0) for target_hz mismatch"),
            "target_neff": number("optional target effective or Bloch index (switches objective to 0.5 * (neff - target_neff)^2)"),
            "inverse": boolean("for quality_factor: differentiate loss tangent 1/Q instead of Q, default false"),
            "out_port": int("0-based output port index for transmission (default 1)"),
            "in_port": int("0-based excited input port index for transmission, splitter_balance, or field_power (default 0)"),
            "out_ports": { "type": "array", "items": { "type": "integer", "minimum": 0 }, "description": "0-based output port indices for splitter_balance" },
            "targets": { "type": "array", "items": { "type": "number" }, "description": "target power fractions per output port in splitter_balance" },
            "freq_index": int("optional 0-based driven frequency index (omit to average across all sweep frequencies)"),
            "target": number("optional target transmission or compliance value (switches to squared mismatch)"),
            "term_i": int("0-based row terminal index for capacitance C_{ij} (default 0)"),
            "term_j": int("0-based column terminal index for capacitance C_{ij} (default 0)"),
            "target_f": number("optional target capacitance in farads (switches to squared mismatch)"),
            "domain": text("region name or pattern for target_temperature or field_power"),
            "target_k": number("optional target temperature in kelvin for squared tracking error"),
            "p_norm": number("optional smooth L_p peak norm exponent (>= 1) for target_temperature")
        },
        "required": ["kind"],
        "additionalProperties": false
    })
}

fn sensitivity_objective_schema() -> Value {
    json!({
        "oneOf": [
            leaf_sensitivity_objective_schema(),
            {
                "type": "object",
                "description": "weighted linear combination sum_k w_k J_k of scalar or composite objectives",
                "properties": {
                    "kind": { "type": "string", "enum": ["weighted_sum"] },
                    "terms": {
                        "type": "array",
                        "minItems": 1,
                        "items": {
                            "type": "object",
                            "properties": {
                                "weight": number("scalar weight w_k (default 1.0)"),
                                "objective": { "type": "object", "description": "sub-objective (scalar or composite)" }
                            },
                            "required": ["objective"],
                            "additionalProperties": false
                        }
                    }
                },
                "required": ["kind", "terms"],
                "additionalProperties": false
            },
            {
                "type": "object",
                "description": "smooth log-sum-exp lower envelope m - (1/alpha) ln sum_k exp(-alpha (J_k - m)) for minimax / multi-frequency / dual-polarization design",
                "properties": {
                    "kind": { "type": "string", "enum": ["smooth_min"] },
                    "alpha": number("sharpness parameter alpha > 0 (default 20.0)"),
                    "terms": {
                        "type": "array",
                        "minItems": 1,
                        "items": { "type": "object", "description": "sub-objective (scalar or composite)" }
                    }
                },
                "required": ["kind", "terms"],
                "additionalProperties": false
            }
        ],
        "description": "scalar or composite objective (`weighted_sum`, `smooth_min`) differentiated by discrete adjoint or modal sensitivity"
    })
}

fn design_params_schema() -> Value {
    json!({
        "type": "array",
        "minItems": 1,
        "description": "design parameters differentiated or optimized (`param_var`, `material_scalar`, `eme_segment_length`, or `topology_density`)",
        "items": {
            "type": "object",
            "description": "one scalar CAD, scalar material, EME segment-length, or cellwise topology-density design parameter",
            "properties": {
                "kind": {
                    "type": "string",
                    "enum": ["param_var", "material_scalar", "eme_segment_length", "topology_density"],
                    "description": "design parameter category"
                },
                "name": text("geometry parameter name in FeatureList::params (for param_var)"),
                "region": text("material region name (for material_scalar)"),
                "property": text("scalar material property name such as eps_r, k, E, nu, rho, Q (for material_scalar or topology_density)"),
                "segment": int("0-based EME segment index for eme_segment_length (default 0)"),
                "min": number("optional lower box bound"),
                "max": number("optional upper box bound"),
                "domain": text("design region name or pattern (for topology_density)"),
                "filter_radius": number("unstructured Helmholtz PDE filter length scale l_f in metres (>= 0, default 0; equivalent cone-filter radius is R = 2*sqrt(3)*l_f)"),
                "simp_penalty": number("SIMP power-law exponent p (>= 1, default 3.0)"),
                "ramp_q": number("optional RAMP concavity parameter q (>= 0); overrides simp_penalty when given"),
                "beta": number("Heaviside tanh projection sharpness beta (>= 0, default 1.0)"),
                "eta": number("Heaviside projection threshold eta in [0, 1] (default 0.5); volume_fraction constraints and compliance integrate the projected physical density"),
                "val_min": number("void endpoint scalar/real property value at rho_bar = 0 (default 1e-3)"),
                "val_max": number("solid endpoint scalar/real property value at rho_bar = 1 (default 1.0)"),
                "val_min_im": number("void imaginary permittivity endpoint at rho_bar = 0 (default 0.0)"),
                "val_max_im": number("solid imaginary permittivity endpoint at rho_bar = 1 (default 0.0)"),
                "plasmon_damping": number("intermediate extinction floor for plasmon-safe metallic optical interpolation (default 0.0)"),
                "initial_density": number("uniform initial raw density in [0, 1] when densities is omitted"),
                "densities": { "type": "array", "items": { "type": "number" }, "description": "optional explicit per-cell raw densities in [0, 1]" }
            },
            "required": ["kind"],
            "additionalProperties": false
        }
    })
}

fn optimize_constraints_schema() -> Value {
    json!({
        "type": "array",
        "description": "inequality constraints c_i(x) <= 0 enforced by mma",
        "items": {
            "type": "object",
            "description": "one optimization constraint",
            "properties": {
                "kind": { "type": "string", "enum": ["volume_fraction"], "description": "constraint kind" },
                "param_index": int("0-based index of the topology_density entry in params (default 0)"),
                "max_fraction": number("upper bound on physical volume fraction in (0, 1]"),
                "min_fraction": number("optional lower bound on physical volume fraction in [0, max_fraction]")
            },
            "required": ["kind", "max_fraction"],
            "additionalProperties": false
        }
    })
}

fn continuation_schedule_schema() -> Value {
    json!({
        "type": "array",
        "description": "optional multi-stage Heaviside beta continuation schedule [{ beta, max_iters }]",
        "items": {
            "type": "object",
            "description": "one Heaviside projection sharpness stage",
            "properties": {
                "beta": number("Heaviside sharpness beta (>= 0) for this stage"),
                "max_iters": int("maximum optimizer iterations in this stage (>= 1)")
            },
            "required": ["beta", "max_iters"],
            "additionalProperties": false
        }
    })
}

fn post_analyses_schema() -> Value {
    json!({
        "type": "array",
        "description": "read-only post-solve analyses or field reductions run on full in-memory fields before fields are dropped (either { \"analysis\": \"...\", \"physics\"?: \"...\", \"params\"?: {...} } shorthand or { \"cmd\": \"analyse\" | \"eme_sweep\" | \"integrate\" | \"confinement\" | \"extremum\" | \"probe\" | \"line_cut\" | \"slice_grid\" | \"overlap\" | \"driven_sparams\", \"args\": {...} })",
        "items": {
            "type": "object",
            "description": "one read-only post-solve analysis or field-reduction request",
            "properties": {
                "analysis": text("shorthand analysis id to run via `analyse` (polarization, capacitance_matrix, inductance_matrix, epr, hamiltonian, tls_participation, network, piezo_resonator, saw, uq_cqed, farfield, overlap_beam, thermo_optic, mode_volume, optomechanics, transmission_line, wall_loss, cavity_metrics, dissipation, thermoelastic_q, box_modes, chi2_overlap, eo_vpi, nrps)"),
                "physics": text("three-letter physics code for shorthand `analysis`; defaults to the solved physics that supports the analysis"),
                "params": object("optional parameters object for shorthand `analysis`"),
                "cmd": text("explicit read-only post-solve command name (analyse, eme_sweep, integrate, confinement, extremum, probe, line_cut, slice_grid, overlap, driven_sparams, result_info, result_field, list_analyses, field, field_op)"),
                "args": object("arguments object passed to `cmd`"),
                "label": text("optional label attached to this post-analysis entry in the reply")
            },
            "additionalProperties": false
        }
    })
}
fn circuit_branches_schema() -> Value {
    json!({
        "type": "array",
        "minItems": 1,
        "description": "lumped-element circuit branches (SI units c_f, l_h, e_j_hz, c_j_f, r_ohm, z0_ohm or c_fF, c_pF, e_c_GHz, l_nH, l_uH, e_j_GHz, c_j_fF, harmonics_GHz, r_kOhm, r_MOhm)",
        "items": {
            "type": "object",
            "description": "one two-terminal circuit element",
            "properties": {
                "name": text("unique branch name"),
                "node_a": text("first endpoint node name"),
                "node_b": text("second endpoint node name"),
                "type": { "type": "string", "enum": ["capacitor", "inductor", "junction", "resistor", "port"], "description": "branch element kind" },
                "c_f": number("capacitance in farads"),
                "c_fF": number("capacitance alias in femtofarads"),
                "c_pF": number("capacitance alias in picofarads"),
                "e_c_GHz": number("capacitor charging energy E_C = e^2/(2hC) alias in GHz"),
                "l_h": number("inductance in henries"),
                "l_nH": number("inductance alias in nanohenries"),
                "l_uH": number("inductance alias in microhenries"),
                "e_j_hz": number("Josephson energy E_{J,1} in hertz"),
                "e_j_GHz": number("Josephson energy E_{J,1} alias in GHz"),
                "c_j_f": number("parallel junction capacitance in farads"),
                "c_j_fF": number("parallel junction capacitance alias in femtofarads"),
                "r_ohm": number("series/shunt resistor value in ohms (> 0, for type = 'resistor')"),
                "r_kOhm": number("resistance alias in kilo-ohms (> 0, for type = 'resistor')"),
                "r_MOhm": number("resistance alias in mega-ohms (> 0, for type = 'resistor')"),
                "z0_ohm": number("transmission-line / port reference impedance in ohms (> 0, for type = 'port')"),
                "harmonics": { "type": "array", "description": "higher Josephson harmonics [[m, E_{J,m}_Hz], ...] (signed)" },
                "harmonics_GHz": { "type": "array", "description": "higher Josephson harmonics alias [[m, E_{J,m}_GHz], ...]" }
            },
            "required": ["name", "node_a", "node_b", "type"]
        }
    })
}

fn circuit_sweep_axis_schema(doc: &str) -> Value {
    json!({
        "type": "object",
        "description": doc,
        "properties": {
            "param_kind": {
                "type": "string",
                "enum": ["flux_phi0", "offset_charge", "ej_hz", "ej_GHz", "c_f", "c_fF", "l_h", "l_nH", "r_ohm", "r_kOhm", "r_MOhm", "z0_ohm"],
                "description": "parameter category to sweep"
            },
            "param_key": text("inductive loop/branch name, junction branch name, or island node name"),
            "values": {
                "type": "array",
                "minItems": 1,
                "items": { "type": "number" },
                "description": "parameter grid values"
            }
        },
        "required": ["param_kind", "param_key", "values"]
    })
}

fn circuit_spec_props(include_from_fem: bool) -> Vec<(&'static str, Value)> {
    let mut props = vec![
        ("branches", circuit_branches_schema()),
        ("name", text("optional circuit identifier")),
        ("mutual_inductances", json!({
            "type": "array",
            "description": "mutual inductance couplings between pairs of inductor branches",
            "items": {
                "type": "object",
                "description": "mutual coupling entry",
                "properties": {
                    "branch_a": text("first inductor branch name"),
                    "branch_b": text("second inductor branch name"),
                    "m_h": number("mutual inductance M in henries"),
                    "m_nH": number("mutual inductance M alias in nanohenries"),
                    "m_uH": number("mutual inductance M alias in microhenries")
                },
                "required": ["branch_a", "branch_b"]
            }
        })),
        ("gyrators", json!({
            "type": "array",
            "description": "non-reciprocal two-port gyrator couplings between pairs of terminal branches (Faddeev–Jackiw / Williamson)",
            "items": {
                "type": "object",
                "description": "gyrator coupling entry: { name, port1_a, port1_b, port2_a, port2_b, g_s | g_mS | r_ohm }",
                "properties": {
                    "name": text("gyrator identifier"),
                    "port1_a": text("first node of port 1"),
                    "port1_b": text("second node of port 1"),
                    "port2_a": text("first node of port 2"),
                    "port2_b": text("second node of port 2"),
                    "g_s": number("gyration conductance G in Siemens"),
                    "g_mS": number("gyration conductance G alias in millisiemens"),
                    "r_ohm": number("gyration resistance R = 1/G alias in Ohms")
                },
                "required": ["port1_a", "port1_b", "port2_a", "port2_b"]
            }
        })),
        ("ground_node", text("reference ground node name (defaults to '0', 'gnd', or lexicographically first node)")),
        ("flux_grouping", json!({ "type": ["string", "object"], "description": "external flux grouping policy ('auto', 'irrotational', 'closure', or custom branch map)" })),
        ("loop_flux_phi0", object("external magnetic flux biases in units of Phi_0 keyed by loop or closure branch name")),
        ("offset_charges", object("static gate offset charges n_g in units of 2e keyed by node or periodic mode index")),
        ("custom_z", json!({ "type": "array", "description": "optional custom unimodular integer coordinate transformation matrix Z" })),
        ("singular_policy", object("massless-node policy: { policy: 'reject' } or { policy: 'regularize_parasitic', c_p_f }")),
        ("basis", object("basis/eigensolver/HD options (n_charge_cut, n_ho_cut, n_dvr, n_po_dvr, n_zak_q, n_zak_p, extended_basis ['harmonic' | 'sinc_dvr' | 'po_dvr' | 'zak_modular'], eigensolver ['auto' | 'dense' | 'lobpcg' | 'jacobi_davidson'], target_energy_hz, n_evals, tol, hierarchy, adaptive_ho_cutoff, adaptive_hd, mode_cutoffs, phi_grid_range)")),
    ];
    if include_from_fem {
        props.push((
            "from_fem",
            object("synthesize CircuitSpec from solved/stashed 3D FEM results: { cap_slot?, ind_slot?, em_slot?, junctions?, c_j_included_in_fem?, max_modes?, f_min_ghz?, f_max_ghz?, terminal_nodes? }"),
        ));
    }
    props
}

fn schema(props: Vec<(&str, Value)>, required: &[&str]) -> Value {
    let p: Map<String, Value> = props.into_iter().map(|(k, v)| (k.to_string(), v)).collect();
    json!({ "type": "object", "properties": Value::Object(p), "required": required, "additionalProperties": false })
}

fn cmd(name: &str, title: &str, description: &str, access: Access, schema: Value) -> CommandDesc {
    CommandDesc { name: name.into(), title: title.into(), description: description.into(), access, schema }
}

// ------------------------------------------------------------------------------------------------------------- argument helpers

fn args_obj(a: &Value) -> Result<&Map<String, Value>, Error> {
    static EMPTY: std::sync::OnceLock<Map<String, Value>> = std::sync::OnceLock::new();
    match a {
        Value::Null => Ok(EMPTY.get_or_init(Map::new)),
        Value::Object(m) => Ok(m),
        other => Err(Error::invalid(format!("the arguments must be an object, not {other}"))),
    }
}

fn get_str<'a>(a: &'a Value, k: &str) -> Result<&'a str, Error> {
    args_obj(a)?
        .get(k)
        .and_then(Value::as_str)
        .ok_or_else(|| Error::invalid(format!("`{k}` is required and must be text")))
}

fn opt_str<'a>(a: &'a Value, k: &str) -> Option<&'a str> {
    a.get(k).and_then(Value::as_str)
}

fn opt_bool(a: &Value, k: &str, default: bool) -> bool {
    a.get(k).and_then(Value::as_bool).unwrap_or(default)
}

fn get_u64(a: &Value, k: &str) -> Result<u64, Error> {
    a.get(k)
        .and_then(Value::as_u64)
        .ok_or_else(|| Error::invalid(format!("`{k}` is required and must be a non-negative integer (>= 0)")))
}

fn ok() -> R {
    Ok(json!({ "ok": true }))
}

fn normalize_condition_sugar(physics: &str, kind: &mut String, params: &mut Value) {
    if physics == "ems" && matches!(kind.as_str(), "abc" | "open") {
        *kind = "radiation".to_string();
    }
    let Some(obj) = params.as_object_mut() else {
        return;
    };
    if kind == "lumped_port" {
        if let Some(exc) = obj.remove("excitation") {
            if let Some(eobj) = exc.as_object() {
                if !obj.contains_key("v_source") {
                    if let Some(v) =
                        ["v_source", "voltage_v", "amplitude_v", "voltage", "v"].iter().find_map(|k| eobj.get(*k))
                    {
                        obj.insert("v_source".into(), v.clone());
                    }
                }
                if !obj.contains_key("v_source_phase_deg") {
                    if let Some(ph) = ["v_source_phase_deg", "phase_deg", "phase"].iter().find_map(|k| eobj.get(*k)) {
                        obj.insert("v_source_phase_deg".into(), ph.clone());
                    }
                }
                if !obj.contains_key("z_source") {
                    if let Some(zs) =
                        ["z_source", "z_source_ohm", "impedance_ohm", "z_ohm", "z"].iter().find_map(|k| eobj.get(*k))
                    {
                        obj.insert("z_source".into(), zs.clone());
                    }
                }
            }
        }
    } else if kind == "lumped_element" {
        for (canonical, aliases) in [("r_ohm", &["R", "r"][..]), ("l_h", &["L", "l"][..]), ("c_f", &["C", "c"][..])] {
            if !obj.contains_key(canonical) {
                for &alias in aliases {
                    if let Some(v) = obj.remove(alias) {
                        obj.insert(canonical.into(), v);
                        break;
                    }
                }
            } else {
                for &alias in aliases {
                    obj.remove(alias);
                }
            }
        }
    } else if physics == "dfs" && kind == "convection" {
        if !obj.contains_key("t_ext") {
            if let Some(v) = obj.remove("t_ambient") {
                obj.insert("t_ext".into(), v);
            }
        } else {
            obj.remove("t_ambient");
        }
    }
}

fn normalize_study_sugar(physics: &str, kind: &str, params: &mut Value) -> Result<(), Error> {
    let Some(obj) = params.as_object_mut() else {
        return Ok(());
    };
    if physics == "sms" && kind == "modes" {
        if !obj.contains_key("min_freq_hz") {
            if let Some(v) = obj.remove("f_min") {
                obj.insert("min_freq_hz".into(), v);
            }
        } else {
            obj.remove("f_min");
        }
        return Ok(());
    }
    if physics != "ems" || kind != "driven" {
        return Ok(());
    }
    let Some(fg) = obj.remove("freq_grid") else {
        return Ok(());
    };
    if obj.get("freqs_hz").is_some_and(|v| !v.is_null()) {
        return Ok(());
    }
    let get_num = |m: &Map<String, Value>, keys: &[&str]| -> Option<f64> {
        keys.iter().find_map(|k| m.get(*k).or_else(|| obj.get(*k)).and_then(Value::as_f64))
    };
    let get_cnt = |m: &Map<String, Value>, keys: &[&str]| -> Option<usize> {
        keys.iter().find_map(|k| m.get(*k).or_else(|| obj.get(*k)).and_then(Value::as_u64)).map(|n| n as usize)
    };
    let empty = Map::new();
    let (grid_kind, fg_map): (&str, &Map<String, Value>) = match &fg {
        Value::String(s) => (s.trim(), &empty),
        Value::Object(m) => {
            let k = m
                .get("kind")
                .or_else(|| m.get("scale"))
                .or_else(|| m.get("type"))
                .and_then(Value::as_str)
                .unwrap_or("harmonic")
                .trim();
            (k, m)
        }
        _ => return Err(Error::invalid("`freq_grid` must be a string ('harmonic'|'log'|'linear') or object")),
    };
    let freqs: Vec<f64> = match grid_kind.to_ascii_lowercase().as_str() {
        "harmonic" => {
            if let Some(harr) = fg_map.get("harmonics").and_then(Value::as_array) {
                let f0 = get_num(fg_map, &["f_0", "f0", "df_hz", "f_min"]).ok_or_else(|| {
                    Error::invalid("`freq_grid` 'harmonic' with `harmonics` requires `f_0` / `df_hz`")
                })?;
                if !(f0 > 0.0 && f0.is_finite()) {
                    return Err(Error::invalid("`freq_grid` fundamental frequency must be positive finite"));
                }
                let mut fs = Vec::with_capacity(harr.len());
                for hv in harr {
                    let mult = hv
                        .as_f64()
                        .filter(|&x| x > 0.0 && x.is_finite())
                        .ok_or_else(|| Error::invalid("`freq_grid.harmonics` entries must be positive numbers"))?;
                    fs.push(f0 * mult);
                }
                fs
            } else {
                let df_opt = fg_map
                    .get("df_hz")
                    .or_else(|| fg_map.get("f_0"))
                    .or_else(|| fg_map.get("f0"))
                    .and_then(Value::as_f64);
                let f_min_opt = get_num(fg_map, &["f_min"]);
                let f_max_opt = get_num(fg_map, &["f_max"]);
                let n_opt = get_cnt(fg_map, &["n_harmonics", "n_points"]);
                let (df, n_harm) = match (df_opt, f_max_opt, n_opt) {
                    (Some(df), _, Some(n)) => (df, n),
                    (Some(df), Some(fmax), None) => (df, ((fmax / df).floor() as usize).max(1)),
                    (None, Some(fmax), Some(n)) if n >= 1 => (fmax / (n as f64), n),
                    _ => {
                        return Err(Error::invalid(
                            "`freq_grid` 'harmonic' requires (`df_hz` or `f_max`) and (`n_harmonics` or `n_points`)",
                        ));
                    }
                };
                if !(df > 0.0 && df.is_finite()) || n_harm == 0 {
                    return Err(Error::invalid("`freq_grid` 'harmonic' requires positive `df` and `n >= 1`"));
                }
                let mut fs: Vec<f64> = (1..=n_harm).map(|k| df * (k as f64)).collect();
                if let Some(fmin) = f_min_opt.filter(|&x| x > 0.0 && fg_map.contains_key("df_hz")) {
                    fs.retain(|&f| f >= fmin * (1.0 - 1e-12));
                }
                fs
            }
        }
        "log" | "logarithmic" => {
            let f_min =
                get_num(fg_map, &["f_min"]).ok_or_else(|| Error::invalid("`freq_grid` 'log' requires `f_min`"))?;
            let f_max =
                get_num(fg_map, &["f_max"]).ok_or_else(|| Error::invalid("`freq_grid` 'log' requires `f_max`"))?;
            let n = get_cnt(fg_map, &["n_points"]).unwrap_or(201);
            if !(f_min > 0.0 && f_max >= f_min && f_max.is_finite()) || n == 0 {
                return Err(Error::invalid("`freq_grid` 'log' requires 0 < f_min <= f_max and n_points >= 1"));
            }
            if n == 1 {
                vec![f_min]
            } else {
                let ratio = f_max / f_min;
                (0..n).map(|k| f_min * ratio.powf((k as f64) / ((n - 1) as f64))).collect()
            }
        }
        "linear" => {
            let f_min =
                get_num(fg_map, &["f_min"]).ok_or_else(|| Error::invalid("`freq_grid` 'linear' requires `f_min`"))?;
            let f_max =
                get_num(fg_map, &["f_max"]).ok_or_else(|| Error::invalid("`freq_grid` 'linear' requires `f_max`"))?;
            let n = get_cnt(fg_map, &["n_points"]).unwrap_or(201);
            if !(f_min > 0.0 && f_max >= f_min && f_max.is_finite()) || n == 0 {
                return Err(Error::invalid("`freq_grid` 'linear' requires 0 < f_min <= f_max and n_points >= 1"));
            }
            if n == 1 {
                vec![f_min]
            } else {
                let step = (f_max - f_min) / ((n - 1) as f64);
                (0..n).map(|k| f_min + step * (k as f64)).collect()
            }
        }
        other => {
            return Err(Error::invalid(format!(
                "unknown `freq_grid` mode '{other}' (expected 'harmonic', 'log', or 'linear')"
            )))
        }
    };
    if freqs.is_empty() {
        return Err(Error::invalid("`freq_grid` expanded to an empty frequency grid"));
    }
    obj.insert("freqs_hz".into(), json!(freqs));
    Ok(())
}

// ------------------------------------------------------------------------------------------------------------- the catalog

impl Engine {
    /// Every command of this build, with its schema. The geometry `add_*` commands come from `geomdesc`; the choices of physics from
    /// the registry.
    pub fn catalog(&self) -> Vec<CommandDesc> {
        use Access::*;
        let ids: Vec<&str> = self.registry.ids();
        let phys = || json!({ "type": "string", "enum": ids, "description": "the three-letter code of the physics" });
        let wl = || json!({ "type": "number", "description": "metres: where the material values of a formula (eps_r of a dispersive model) are read; default the wavelength of the study. The fields stay those of the solve" });
        let mut c = vec![
            cmd("list_commands", "List the commands", "Every command with its title, access and schema.", Read, schema(vec![], &[])),
            cmd("project_new", "New project", "Starts an empty project (dropping the current one, its mesh and results).", Edit,
                schema(vec![
                    ("title", text("project title")),
                    ("dim", int("2 (x-z cross-section, the default) or 3")),
                    ("h", number("global element size in metres")),
                    ("ephemeral", json!({ "type": "boolean", "default": false, "description": "when true, marks the project ephemeral so automatic workspace storage (`auto_store`) is suppressed" })),
                ], &[])),
            cmd("project_info", "Project summary", "Title, geometry size, the problem of each physics, the mesh, the results (and whether they are stale), the store binding and the jobs.", Read, schema(vec![], &[])),
            cmd("project_json", "Project as JSON", "The whole project as JSON text (the file that is saved).", Read, schema(vec![], &[])),
            cmd("project_script", "Project as a script", "The project as a script (Python, `.nys`) that rebuilds it: project_new, set_param (each parameter reads `params`), one add_* per feature, set_mesh, add_material, set_problem, set_active. It does not solve. It is replayed on a scratch engine and offered only when it gives the same project; `form` says how it is written: `commands`, `geometry_json` (the geometry as one set_geometry, for ids and pins that must be kept) or `project_json` (one project_load of the whole project: exact, not readable). Starts with project_new, so over MCP it needs allow_destructive.", Read, schema(vec![], &[])),
            cmd("project_load", "Load a project from JSON", "Replaces the project by JSON text, after checking it.", Edit, schema(vec![("json", text("project JSON text"))], &["json"])),
            cmd("project_open", "Open a project file", "Reads a project JSON file.", Edit, schema(vec![("path", text("file path"))], &["path"])),
            cmd("project_save", "Save the project to a file", "Writes the project as a JSON file.", Expensive, schema(vec![("path", text("file path"))], &["path"])),
            cmd("list_operations", "List the geometry operations", "Every geometry operation with its fields, types and defaults (what the add_* commands take).", Read, schema(vec![], &[])),
            cmd("list_features", "List the features", "The feature list: parameters, and each feature with its kind and arguments.", Read, schema(vec![], &[])),
            cmd("set_geometry", "Replace the geometry", "Replaces the whole feature list by one given as JSON (what the window's geometry editor writes); it is checked first.", Edit,
                schema(vec![("geometry", object("a feature list: { dim, params, features }"))], &["geometry"])),
            cmd("set_problem", "Replace the problem of a physics", "Replaces the whole problem (study, order, materials, conditions, options) of a physics by one given as JSON, after checking it against the descriptors. Adds the physics if the project has no problem for it yet.", Edit,
                schema(vec![("physics", phys()), ("problem", object("a problem: { physics, order, study, materials, bcs, params }"))], &["physics", "problem"])),
            cmd("update_feature", "Change a feature", "Changes some fields of a feature; give only the fields to change, in the form the add command takes.", Edit,
                schema(vec![("name", text("feature name")), ("fields", object("fields to change"))], &["name", "fields"])),
            cmd("remove_feature", "Remove a feature", "Removes a feature that no later feature uses.", Edit, schema(vec![("name", text("feature name"))], &["name"])),
            cmd("rename_feature", "Rename a feature", "", Edit, schema(vec![("name", text("feature name")), ("new_name", text("new name"))], &["name", "new_name"])),
            cmd("suppress_feature", "Suppress or restore a feature", "A suppressed feature stays in the list and is skipped.", Edit,
                schema(vec![("name", text("feature name")), ("suppressed", boolean("true (default) to suppress, false to restore"))], &["name"])),
            cmd("tag_feature", "Tag a feature", "Adds (or removes) a tag of a feature.", Edit,
                schema(vec![("name", text("feature name")), ("tag", text("tag")), ("remove", boolean("true removes the tag"))], &["name", "tag"])),
            cmd("set_param", "Set a model parameter", "Sets (or creates) a named parameter that expressions in the features can use. A number, or an expression over other parameters.", Edit,
                schema(vec![("name", text("parameter name")), ("value", json!({ "oneOf": [{ "type": "number" }, { "type": "string" }], "description": "a number in metres (or the unit the features give it), or an expression over other parameters" }))], &["name", "value"])),
            cmd("remove_param", "Remove a model parameter", "", Edit, schema(vec![("name", text("parameter name"))], &["name"])),
            cmd(
                "place_on",
                "Place a feature onto a reference feature's face",
                "Evaluates the 2D/3D bounding boxes of `target` and `on`, computes a translation placing `target` flush onto `on`'s `face` (`\"zmax\"` default in 3D/2D) with optional `clearance` gap and tangential `align` (`\"center\"` default, `\"min\"`, `\"max\"`, or `\"none\"`), and appends a parametric `Op::Transform` (`TStep::Translate`) feature.",
                Edit,
                schema(
                    vec![
                        ("target", json!({ "oneOf": [{ "type": "string" }, { "type": "integer" }], "description": "feature name or id to move" })),
                        ("on", json!({ "oneOf": [{ "type": "string" }, { "type": "integer" }], "description": "reference feature name or id whose face `target` sits on" })),
                        ("face", json!({ "type": "string", "enum": ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"], "description": "face of `on` (`\"zmax\"` default; in 2D `\"zmin\"`/`\"zmax\"` and `\"ymin\"`/`\"ymax\"` address the vertical x-z cross-section axis)" })),
                        ("clearance", json!({ "oneOf": [{ "type": "number" }, { "type": "string" }], "description": "optional gap distance normal to `face` in metres (or parameter expression, default 0.0)" })),
                        ("align", json!({ "oneOf": [
                            { "type": "string", "enum": ["center", "min", "max", "none"] },
                            { "type": "array", "items": { "type": "string", "enum": ["center", "min", "max", "none"] } },
                            { "type": "object" }
                        ], "description": "tangential alignment along transverse axes (`\"center\"` default, `\"min\"`, `\"max\"`, or `\"none\"`; or per-axis list/map)" })),
                        ("name", text("optional name for the created Transform feature; default `transform1`, `transform2`, ...")),
                    ],
                    &["target", "on"],
                ),
            ),
            cmd(
                "align",
                "Align a feature's bounding box to another feature",
                "Evaluates the 2D/3D bounding boxes of `target` and `to`, computes a translation aligning `target`'s `min`/`center`/`max` coordinate(s) to `to`'s along selected `axes` (`\"x\"`, `\"y\"`, `\"z\"`, `[\"x\", \"y\"]`, etc.) plus optional `offset`, and appends a parametric `Op::Transform` (`TStep::Translate`) feature.",
                Edit,
                schema(
                    vec![
                        ("target", json!({ "oneOf": [{ "type": "string" }, { "type": "integer" }], "description": "feature name or id to move" })),
                        ("to", json!({ "oneOf": [{ "type": "string" }, { "type": "integer" }], "description": "reference feature name or id to align to" })),
                        ("axes", json!({ "oneOf": [
                            { "type": "string", "enum": ["x", "y", "z", "xy", "xz", "yz", "xyz", "all"] },
                            { "type": "array", "items": { "type": "string", "enum": ["x", "y", "z"] }, "minItems": 1 }
                        ], "description": "axis or axes to align (`\"x\"`, `\"y\"`, `\"z\"`, `[\"x\", \"y\"]`, etc.; default all active axes)" })),
                        ("mode", json!({ "oneOf": [
                            { "type": "string", "enum": ["min", "center", "max"] },
                            { "type": "object", "properties": {
                                "target": { "type": "string", "enum": ["min", "center", "max"] },
                                "to": { "type": "string", "enum": ["min", "center", "max"] }
                            } }
                        ], "description": "bounding-box anchor (`\"min\"`, `\"center\"` default, `\"max\"`, or `{ target, to }`)" })),
                        ("offset", json!({ "oneOf": [
                            { "type": "number" },
                            { "type": "string" },
                            { "type": "array", "items": { "oneOf": [{ "type": "number" }, { "type": "string" }] }, "minItems": 2, "maxItems": 3 }
                        ], "description": "optional offset in metres added along the aligned axes (scalar applied per selected axis, or [dx, dz] / [dx, dy, dz] vector, default 0.0)" })),
                        ("name", text("optional name for the created Transform feature; default `transform1`, `transform2`, ...")),
                    ],
                    &["target", "to"],
                ),
            ),
            cmd("geometry_names", "Evaluate the geometry and list its names", "Evaluates the model and returns the region names (with label, kind, area/volume `measure`, and per-region `bbox` `{ min, max }`), boundary names, groups, and overall bounding box a problem can use. Instant; it reports a geometry that does not evaluate.", Read, schema(vec![], &[])),
            cmd(
                "geometry_clearance",
                "Exact minimum clearance between two selectors",
                "Evaluates the geometry at Tier::Complex and computes exact minimum Euclidean distance, clearance status (`Flush`, `NearGap`, `Intersecting`, `Disjoint`), and closest world-space witness points `[x, y, z]` between `sel_a` and `sel_b` without meshing.",
                Read,
                schema(
                    vec![
                        ("sel_a", text("first selector (region, boundary, feature, or selector expression such as \"sharp(30)\")")),
                        ("sel_b", text("second selector (region, boundary, feature, or selector expression)")),
                    ],
                    &["sel_a", "sel_b"],
                ),
            ),
            cmd(
                "geometry_probe",
                "Probe regions and SDF bounds at sample points",
                "Evaluates points `[x, z]` (2D, mapped to `[x, 0, z]`) or `[x, y, z]` at `Tier::Classify` without building the boundary complex or mesh, returning per-point `{ point, region, region_id, sdf_bound }`.",
                Read,
                schema(
                    vec![(
                        "points",
                        json!({
                            "type": "array",
                            "description": "array of [x, z] (2D) or [x, y, z] (3D) points in metres",
                            "items": {
                                "type": "array",
                                "items": { "type": "number" },
                                "minItems": 2,
                                "maxItems": 3
                            },
                            "minItems": 1
                        }),
                    )],
                    &["points"],
                ),
            ),
            cmd("list_physics", "List the physics of this build", "The physics compiled in, their studies, and which the project loads.", Read, schema(vec![], &[])),
            cmd("describe_physics", "Describe a physics", "Studies, conditions, properties, fields and couplings of one physics, and the JSON Schema of its problem.", Read, schema(vec![("physics", phys())], &["physics"])),
            cmd("add_physics", "Add a physics to the project", "Adds a problem for a physics (a project loads one to three). The study defaults to the first the physics lists. For `ems` `study = \"fdtd\"`, pass a JSON-encoded `FdtdStudyConfig` string in `study_params.config_json` (`grid`, `boundaries.faces`, `sources` with `kind`: `mode_source` | `plane_wave` | `gaussian_beam` | `tfsf` | `point_dipole` and `waveform.kind`: `gaussian_pulse` | `ricker` | `continuous_wave`, `monitors` with `kind`: `field_monitor` | `flux_monitor` | `mode_monitor` | `diffraction_monitor` | `field_time_monitor`, `run_time_s`, `dispersive_domains`, `resonance_finder`; see `docs/FDTD.md`).", Edit,
                schema(vec![("physics", phys()), ("study", text("study kind (see describe_physics)")), ("study_params", object("study parameters")), ("order", json!({ "type": ["integer", "string"], "description": "element order (1..=8) or \"auto\" (automatic order/refinement selection), default 1" })), ("target_error", number("optional target relative error (> 0) for order = \"auto\""))], &["physics"])),
            cmd("set_study", "Set the study of a physics", "Sets the active study kind, parameters, and element order of a loaded physics. For `ems` `kind = \"fdtd\"`, pass a JSON-encoded `FdtdStudyConfig` string in `params.config_json` (top-level keys `run_time_s`, `max_steps`, `courant`, `shutoff_energy_ratio`, `grid`, `boundaries`, `sources`, `monitors`, `dispersive_domains`, `resonance_finder`, with `sources[].kind` in `mode_source` | `plane_wave` | `gaussian_beam` | `tfsf` | `point_dipole` and `monitors[].kind` in `field_monitor` | `flux_monitor` | `mode_monitor` | `diffraction_monitor` | `field_time_monitor`; see `docs/FDTD.md`).", Edit,
                schema(vec![("physics", phys()), ("kind", text("study kind")), ("params", object("study parameters")), ("order", json!({ "type": ["integer", "string"], "description": "element order (1..=8) or \"auto\" (omit to leave unchanged)" })), ("target_error", json!({ "type": ["number", "null"], "description": "optional target relative error (> 0) for order = \"auto\" (null clears)" }))], &["physics", "kind"])),
            cmd("set_material", "Assign a material to a region", "A material by name (library or project: list_materials), a named material placed at an angle (`{\"material\": \"sapphire\", \"euler_deg\": [0, 57.6, 0]}`, Bunge Z-X-Z angles in degrees), or a named crystal cut (`{\"material\": \"sapphire\", \"cut\": \"r-plane\", \"guide_along\": \"c_proj\"}`, mutually exclusive with `euler_deg` and resolved immediately via `crystal_euler`), or inline scalar/tensor properties by descriptor name (`{\"E\": 1.7e11, \"nu\": 0.28}`, diagonal `{\"eps_r\": [9.4, 9.4, 11.6]}`, symmetric 6-vector `{\"eps_r\": [xx, yy, zz, xy, xz, yz]}`, symmetric 3x3 matrix `{\"eps_r\": [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]}`, with optional `\"euler_deg\": [alpha, beta, gamma]` in degrees on inline tensor dicts, or loss/conductivity keys `{\"eps_r\": -37.0, \"eps_r_im\": 2.4}`, `loss_tangent`, `sigma`; inline electro-optic coefficients `r_ij` must be in SI `m/V`, e.g. `30.9e-12`). Under `exp(+j*omega*t)` (`eps* = eps_r - j*eps_r_im`), positive `eps_r_im` / `loss_tangent` represent passive absorption while negative `eps_r_im` is permitted for optical gain / QNM analytic continuation. In 2D waveguide cross-sections the wafer field frame is lateral `x`, normal `z`, propagation `+y` (left-handed): e.g. SOI `(001)/[110]` uses `[45, 0, 0]`; sapphire `r-plane` uses `[0, 57.6, 0]` (`guide_along: \"c_proj\"`, `eps_yz != 0`) or `[90, 57.6, 0]` (`guide_along: \"a\"`, `eps_xz != 0`), `c-plane` `[0, 0, 0]`, `a-plane` `[180, 90, 90]`/`[90, 90, 90]`, `m-plane` `[180, 90, 0]`/`[90, 90, 0]`; LiNbO3 `x-cut` `[90, 90, 90]` (`y-prop`), `y-cut` `[90, 90, 0]` (`x-prop`), `z-cut` `[0, 0, 0]`. Optical `[optical] dn_dT` is applied as a linear shift `dn_dT * (T - T_ref)`; photoelastic perturbations obey `Delta eps_r = -eps_r * (p : S) * eps_r`. Library materials with `[viscoelastic]` (e.g. `silicon`) yield finite intrinsic mechanical Q under `sms::eigenfrequency` unless `damping: \"off\"` is set, and `[residual_stress]` (e.g. `silicon_nitride`) activates with `prestress: true`.", Edit,
                schema(vec![("physics", phys()), ("region", text("region name")), ("material", json!({ "oneOf": [{ "type": "string" }, { "type": "object" }], "description": "material name, { material, euler_deg }, { material, cut, guide_along? }, or inline scalar/tensor property map (scalar, [xx, yy, zz], [xx, yy, zz, xy, xz, yz], or symmetric 3x3 matrix, plus optional euler_deg)" }))], &["physics", "region", "material"])),
            cmd("add_condition", "Add a boundary or domain condition", "`on` is a selector over the geometry (`outer & plane(x = 0)`), a boundary name or a region name. Note: `dim=2` models lie in the `(x, z)` cross-section plane (`x` lateral, `z` normal, `plane(x = ...)` / `plane(z = ...)`, `in_box([x0, 0, z0], [x1, 0, z1])`, and 3-component loads/displacements use `[x, y, z]`). Formula parameters use `where(cond, a, b)` (C-style ternary `a ? b : c` is not supported).", Edit,
                schema(vec![("physics", phys()), ("on", text("selector, boundary or region")), ("kind", text("condition kind (see describe_physics)")), ("params", object("condition parameters"))], &["physics", "on", "kind"])),
            cmd("set_condition", "Add or update a boundary or domain condition", "Updates an existing condition (by `index`, or matching `kind` and `on`) or appends a new one when no matching condition exists.", Edit,
                schema(vec![("physics", phys()), ("on", text("selector, boundary or region")), ("kind", text("condition kind (see describe_physics)")), ("params", object("condition parameters")), ("index", int("optional 0-based condition index to replace directly"))], &["physics", "on", "kind"])),
            cmd("remove_condition", "Remove a condition", "By its position (from 0) in the physics' list, as project_info shows.", Edit, schema(vec![("physics", phys()), ("index", int("position from 0"))], &["physics", "index"])),
            cmd("set_physics_params", "Set the options of a physics", "Sets physics solver options and optional policy flags (`auto_pml`, `allow_orphan_pml`, `allow_inactive_materials`, `allow_inactive_holes`, `exclude_domains`).", Edit, schema(vec![("physics", phys()), ("params", object("physics options"))], &["physics", "params"])),
            cmd("remove_physics", "Remove a physics from the project", "", Edit, schema(vec![("physics", phys())], &["physics"])),
            cmd("set_active", "Set the active physics", "The one solved by default.", Edit, schema(vec![("physics", phys())], &["physics"])),
            cmd(
                "set_coupled_loop",
                "Configure two-way Anderson coupled loop",
                "Configures or disables an explicit opt-in two-way Anderson-accelerated self-consistent coupled loop (default history depth `m = 5`) for photothermal (`ems` <-> `dfs` `heat_stationary`), electrothermal (`dfs` `conduction` `auxiliary` <-> `dfs` `heat_stationary`), or Brillouin-thermal (`ems` + `sms` <-> `dfs` `heat_stationary`) convergence (`||T^{k+1} - T^k||_inf / max(1, ||T^k||_inf) <= rtol`). Pass `enabled: false` to clear.",
                Edit,
                schema(
                    vec![
                        ("enabled", boolean("when false, clears coupled_loop so solve_run enforces acyclic one-way chains; default true")),
                        ("max_iters", int("maximum outer Anderson iterations (>= 1), default 25")),
                        ("rtol", number("relative L_inf temperature convergence tolerance (> 0), default 1e-6")),
                        ("anderson_m", int("Anderson type-II history depth m (0..=64; 0 is Picard), default 5")),
                        ("source_scale", number("non-negative multiplier applied to exported heat_source before thermal assembly (e.g. input optical power in W), default 1.0")),
                        ("auxiliary", json!({ "type": ["object", "null"], "description": "optional auxiliary source ProblemSpec (e.g. dfs conduction problem for intra-physics electrothermal V <-> T coupling); null clears auxiliary" })),
                        ("picard_damping", json!({ "type": ["number", "null"], "description": "optional relaxation damping factor beta in (0, 1] used for automatic damped-Picard fallback when Anderson stalls; null clears" })),
                        ("brillouin", json!({ "type": ["object", "null"], "description": "optional Brillouin phonon-heating coupling object ({ pump_power_w, stokes_power_w, optical_mode, stokes_mode, mechanical_mode, scattering, length_m, q_mech_override, f_visc_override, anti_stokes, track_mode, stokes_problem, update_wavevector, kappa_opt_hz }) for ems + sms <-> dfs self-consistent heating; null clears" })),
                    ],
                    &[],
                ),
            ),
            cmd(
                "set_output",
                "Configure HDF5 persistence and workspace quota policy",
                "Configures workspace persistence (`store_fields`: `\"none\" | \"scalars\" | \"fields\"`, optional component/domain/PML filters `store_field_names`, `store_field_domains`, `exclude_pml_fields`), rolling HDF5 retention (`keep_fields_last`, `keep_fields_best_k`), workspace disk quota (`max_workspace_gb`, `quota_policy`: `\"downgrade\" | \"error\"`), and verbose run logs (`verbose_log`). In-memory `SolveResult` and `save_fields` RAM behavior remain unaffected.",
                Edit,
                schema(
                    vec![
                        ("store_fields", json!({ "type": ["string", "null"], "enum": ["none", "scalars", "fields", null], "description": "HDF5 persistence policy ('none', 'scalars', or 'fields'); null resets to context default" })),
                        ("store_field_names", json!({ "type": ["array", "null"], "items": { "type": "string" }, "description": "persistence-only whitelist of field/component names (e.g. [\"E\", \"u\"]); null persists all" })),
                        ("store_field_domains", json!({ "type": ["array", "null"], "items": { "type": "string" }, "description": "persistence-only whitelist of domain names whose DOFs/cells are saved (excluded domains masked to 0 on disk); null persists all" })),
                        ("exclude_pml_fields", boolean("zero out PML regions when persisting HDF5 fields without mutating in-memory SolveResult; default false")),
                        ("keep_fields_last", json!({ "type": ["integer", "null"], "minimum": 0, "description": "retain blobs/<rid>.h5 for only the newest N runs across the workflow; null disables" })),
                        ("keep_fields_best_k", json!({ "oneOf": [{ "type": "null" }, { "type": "object", "properties": { "metric": { "type": "string", "description": "run metric key ranked descending" }, "k": { "type": "integer", "minimum": 1, "description": "top-K runs protected from field eviction" } }, "required": ["metric", "k"] }, { "type": "array", "minItems": 2, "maxItems": 2, "description": "[metric, k] tuple" }], "description": "KPI-aware retention protecting top-K runs on a metric from field eviction; null disables" })),
                        ("max_workspace_gb", json!({ "type": ["number", "null"], "exclusiveMinimum": 0.0, "description": "workspace disk cap in GB (10^9 bytes); null disables" })),
                        ("quota_policy", json!({ "type": ["string", "null"], "enum": ["downgrade", "error", null], "description": "action when workspace usage >= max_workspace_gb: 'downgrade' (default) or 'error'; null resets to 'downgrade'" })),
                        ("verbose_log", boolean("write blobs/<rid>.log on successful runs as well as failures; default false")),
                    ],
                    &[],
                ),
            ),
            cmd("check_project", "Check the project", "Checks the geometry, the element size and every problem against the descriptors of its physics, without meshing.", Read, schema(vec![], &[])),
            cmd("import_gds", "Import GDSII conductive sheets", "Reads a binary GDSII (.gds) stream in a 3D project, flattens SREF/AREF hierarchy and PATH/BOUNDARY/BOX geometry into SI metres, unions each requested [layer, datatype] pair, optionally splits disconnected conductive islands and renames islands from TEXT labels on `pin_layer`, fits circular arcs within `arc_tol`, and adds `Polygons` + `Sheet` features at height `z`. Returns `{ sheets, layers, bbox, unpadded_bbox, padded_bbox, lateral_pad, pins }`.", Edit,
                schema(vec![
                    ("path", text("file path to the binary GDSII (.gds) stream")),
                    ("layers", object("map from base sheet name to [layer, datatype] GDSII integer pair, e.g. {\"gnd\": [1, 0], \"sig\": [1, 10]}")),
                    ("z", number("wafer-normal z height of the imported conductive sheets in metres, default 0")),
                    ("split_islands", boolean("split disconnected polygons on each layer into separate sheets (<name>_0, <name>_1, ... or matched TEXT pin names), default true")),
                    ("pin_layer", json!({ "type": "array", "items": { "type": "integer" }, "minItems": 2, "maxItems": 2, "description": "[layer, texttype] GDSII pair whose TEXT labels rename matching conductive islands" })),
                    ("simplify_tol", number("collinear/chord vertex simplification tolerance in metres (shared cross-layer contact vertices stay pinned), default 0")),
                    ("arc_tol", number("1-DOF endpoint-anchored circular arc fitting tolerance in metres (0 disables arc fitting), default 0")),
                    ("cell", text("top structure cell name to flatten; omit to auto-select the unreferenced root cell")),
                    ("layer_bbox", boolean("when true (default), return bbox over imported layers only; when false, return full top-cell bbox")),
                    ("lateral_pad", number("non-negative lateral buffer margin in metres added around the returned bbox, default 0")),
                ], &["path", "layers"])),
            cmd("import_plc", "Import 3D CAD surface mesh", "Reads a binary/ASCII .stl, .msh v4.1, or .obj closed surface mesh in a 3D project, applies mandatory coordinate scaling (`unit_scale`) and optional `up_axis` normalization to Nyx Z-up metres, welds vertices scale-invariantly, verifies watertightness and consistent outward normals, segments STL surfaces by `crease_angle_deg`, stores the content-addressed asset in `project.plc_assets`, and adds an `ImportPlc` feature (plus optional `Overlay` region). Returns `{ feature, id, asset_hash, region, bbox, verts, tris, faces, creases, corners }`.", Edit,
                schema(vec![
                    ("path", text("file path to the .stl, .msh (v4.1 binary/ASCII), or .obj surface mesh")),
                    ("unit_scale", number("mandatory uniform coordinate scale factor converting input CAD units to SI metres (> 0, e.g. 0.001 for mm or 1.0 for m)")),
                    ("up_axis", json!({ "type": "string", "enum": ["Z", "Y", "X"], "default": "Z", "description": "input coordinate up-axis rotated deterministically into Nyx Z-up right-handed metres" })),
                    ("weld_tol", number("optional explicit vertex welding tolerance in metres (omit for automatic scale-relative welding at relative_weld_tol * bbox_diag)")),
                    ("relative_weld_tol", number("scale-relative vertex welding tolerance as a fraction of bounding-box diagonal when weld_tol is omitted, default 1e-7")),
                    ("crease_angle_deg", number("dihedral angle threshold in degrees (0..180) for STL face segmentation and crease extraction, default 30")),
                    ("name", text("optional feature identifier for the added ImportPlc feature")),
                    ("region", text("optional region name to add to the project's Overlay feature (creating one if absent)")),
                ], &["path", "unit_scale"])),
            cmd("add_lattice", "Add a 2D or 3D photonic-crystal lattice", "Expands into `Circle`/`Rect` (2D) or `Cylinder`/`Box` (3D when `height` is given) primitives and an optional `Union` feature without adding new `geom::Op` variants. Supports `hexagonal`, `square`, and `rectangular` grids with optional `omit` defects and per-site `shift` offsets.", Edit,
                schema(vec![
                    ("name", text("base feature name (and union name when union is true), default \"lattice\"")),
                    ("kind", json!({ "type": "string", "enum": ["hexagonal", "square", "rectangular"], "description": "lattice type, default \"hexagonal\"" })),
                    ("pitch", number("lattice constant a in metres (required for square/hexagonal; optional default for rectangular)")),
                    ("pitch_x", number("x lattice constant in metres for rectangular lattices")),
                    ("pitch_y", number("y (3D) or z (2D) lattice constant in metres for rectangular lattices")),
                    ("nx", int("number of sites along the first lattice vector (>= 1)")),
                    ("ny", int("number of sites along the second lattice vector (>= 1)")),
                    ("origin", json!({ "type": "array", "items": { "type": "number" }, "minItems": 2, "maxItems": 2, "description": "origin [x0, y0] (3D) or [x0, z0] (2D) in metres, default [0, 0]" })),
                    ("shape", json!({ "type": "string", "enum": ["circle", "rect"], "description": "site geometry: \"circle\" (default) or \"rect\"" })),
                    ("radius", number("radius in metres when shape is \"circle\"")),
                    ("size", json!({ "type": "array", "items": { "type": "number" }, "minItems": 2, "maxItems": 2, "description": "extent [wx, wy_or_wz] in metres when shape is \"rect\"" })),
                    ("omit", json!({ "type": "array", "items": { "type": "array", "items": { "type": "integer" }, "minItems": 2, "maxItems": 2 }, "description": "optional [i, j] integer lattice indices to omit (e.g. L3 or W1 defects)" })),
                    ("shift", json!({ "type": "array", "items": { "type": "object", "properties": { "ij": { "type": "array", "items": { "type": "integer" }, "minItems": 2, "maxItems": 2 }, "dx": { "type": "number" }, "dy": { "type": "number" } }, "required": ["ij"] }, "description": "optional per-site positional offsets { ij: [i, j], dx, dy } in metres" })),
                    ("height", number("3D projects: extrusion height along +z in metres")),
                    ("z0", number("3D projects: base z elevation in metres, default 0")),
                    ("union", boolean("combine generated sites into one Union feature named `name`, default true")),
                ], &["nx", "ny"])),
            cmd("add_chip_stack", "Add a 3D chip dielectric stack", "Constructs a 3D chip dielectric stack (`VacBot`, `Si`, `VacTop` boxes and `Overlay`) over a 2D `[xmin, ymin, xmax, ymax]` bounding box (explicitly given or inferred from existing 2D/sheet features in the project), expanded laterally by `lateral_pad >= 0`.", Edit,
                schema(vec![
                    ("bbox", json!({ "type": "array", "items": { "type": "number" }, "minItems": 4, "maxItems": 4, "description": "optional unpadded 2D bounding box [xmin, ymin, xmax, ymax] in metres; omit to infer from existing 2D/sheet features" })),
                    ("lateral_pad", number("non-negative lateral buffer margin in metres added on all 4 horizontal sides, default 0")),
                    ("z", number("wafer-normal z coordinate of the top substrate interface in metres, default 0")),
                    ("t_sub", number("substrate thickness in metres (alias: substrate_thickness), default 350e-6")),
                    ("substrate_thickness", number("alias for t_sub: substrate thickness in metres")),
                    ("h_vac_top", number("top vacuum thickness above z in metres (aliases: t_vac_top, vac_top_thickness), default 3 * t_sub")),
                    ("t_vac_top", number("alias for h_vac_top: top vacuum thickness in metres")),
                    ("vac_top_thickness", number("alias for h_vac_top: top vacuum thickness in metres")),
                    ("h_vac_bot", number("bottom vacuum thickness below the substrate in metres (0 omits bottom vacuum; aliases: t_vac_bot, vac_bot_thickness), default h_vac_top")),
                    ("t_vac_bot", number("alias for h_vac_bot: bottom vacuum thickness in metres")),
                    ("vac_bot_thickness", number("alias for h_vac_bot: bottom vacuum thickness in metres")),
                    ("vac_bot_box", text("feature name of the bottom vacuum Box, default \"vac_bot\"")),
                    ("substrate_box", text("feature name of the substrate Box, default \"si_sub\"")),
                    ("vac_top_box", text("feature name of the top vacuum Box, default \"vac_top\"")),
                    ("vac_bot_region", text("region name of the bottom vacuum in Overlay, default \"VacBot\"")),
                    ("substrate_region", text("region name of the substrate in Overlay, default \"Si\"")),
                    ("vac_top_region", text("region name of the top vacuum in Overlay, default \"VacTop\"")),
                    ("overlay", boolean("create or update the project's Overlay feature with the stack regions, default true")),
                ], &[])),
            cmd("add_cpw", "Add a 2D CPW cross-section", "Builds a 2D coplanar waveguide (CPW) cross-section (`dim: 2`) with a layered substrate stack (`layers`), finite- or zero-thickness center and ground conductors (`t >= 0`), a local `Size { box }` mesh refinement box covering both gaps (`O2-1`), and optional `dfs` electrostatic terminal/ground setup (`setup_dfs: true`, `order: 2`) ready for `analyse(\"transmission_line\", ...)`.", Edit,
                schema(vec![
                    ("w", number("center conductor width in metres (> 0)")),
                    ("s", number("coplanar gap width in metres (> 0)")),
                    ("t", number("metal conductor thickness in metres (>= 0; 0 creates zero-thickness 2D Sheet edges, > 0 carves conductor pockets out of air), default 0")),
                    ("layers", json!({ "type": "array", "items": { "type": "object", "properties": { "name": { "type": "string" }, "thickness": { "type": "number" }, "material": {} }, "required": ["name", "thickness"] }, "description": "substrate layers stacked top-to-bottom below z = 0, each { name, thickness, material? }" })),
                    ("air_height", number("vacuum/air height above z = 0 in metres (> t), default max(10*(w+2*s), total_sub_thickness)")),
                    ("half_width", number("lateral half-width in metres (> w/2 + s), default max(10*(w+2*s), 5*w+10*s)")),
                    ("ground", json!({ "type": "string", "enum": ["outer", "planes"], "description": "ground boundary extent: \"outer\" (ground planes + outer box walls, default) or \"planes\" (coplanar ground planes only)" })),
                    ("gap_mesh_size", number("local mesh element size h in the gap refinement box in metres (> 0)")),
                    ("air_material", json!({ "description": "material assignment for the air region (name or property map), default { \"eps_r\": 1.0 }" })),
                    ("setup_dfs", boolean("configure `dfs` electrostatic study, layer materials, terminal, and ground BCs automatically, default true")),
                    ("order", json!({ "type": "integer", "enum": [1, 2], "description": "element order for auto-configured `dfs` study, default 2" })),
                    ("overlay", boolean("create or update the project's Overlay feature with the CPW regions, default true")),
                ], &["w", "s"])),
            cmd("add_taper", "Add a smooth 3D waveguide taper", "Expands into `n_sections` 2D rectangular `Rect` cross-section profiles and a single `Op::Loft { axis: \"Y\", interp }` feature along `+y` without adding new `geom::Op` variants (`scriptout` replays cleanly). Supports `\"linear\"`, `\"parabolic\"`, `\"exponential\"`, and `\"cosine\"` width profiles across `[y0, y0 + length]` centered laterally at `x0` and spanning `[z0, z0 + h]` vertically.", Edit,
                schema(vec![
                    ("name", text("Loft feature name, default \"taper\"")),
                    ("w_start", number("starting waveguide width along x at y = y0 in metres (> 0)")),
                    ("w_end", number("ending waveguide width along x at y = y0 + length in metres (> 0)")),
                    ("h", number("waveguide core height along z in metres (> 0)")),
                    ("length", number("taper propagation length along +y in metres (> 0)")),
                    ("x0", number("waveguide lateral center x in metres, default 0.0")),
                    ("y0", number("taper start coordinate along +y in metres, default 0.0")),
                    ("z0", number("waveguide base z elevation in metres (spans [z0, z0 + h]), default 0.0")),
                    ("profile", json!({ "type": "string", "enum": ["linear", "parabolic", "exponential", "cosine"], "description": "width variation law w(t) over t in [0, 1], default \"linear\"" })),
                    ("exponent", number("power-law exponent used when profile is \"parabolic\" (must be > 0, default 2.0)")),
                    ("n_sections", int("number of cross-section stations along y (>= 2), default 16")),
                    ("interp", json!({ "type": "string", "enum": ["Linear", "CatmullRom", "CubicSplineC2", "SmoothStepC2"], "description": "Op::Loft axial interpolation law, default \"SmoothStepC2\"" })),
                ], &["w_start", "w_end", "h", "length"])),
            cmd("set_mesh", "Set the mesh settings", "Give only what changes. `adapt_scale`, `adapt_grade`, `adapt_max_cells`, `gap_cells`, `max_cells`, `dz_min`, `max_z_slabs`, `z_growth_ratio`, `max_steiner_multiplier`, `singular_edges`, `quarter_point_xi`, `pml_mode`, `structured_pml`, `geom_order`, `boundary_layers`, `first_layer`, `growth_ratio`, `sweep`, or `sweep_axis` set to null return to their defaults. `sweep` extrudes a 2D cross-section or a 3D geometry model along `sweep_axis` (default \"Y\") through layered intervals with optional `fill` or per-layer `regions` remap and creates end-cap boundary names (`ymin`/`ymax`, `xmin`/`xmax`, or `zmin`/`zmax` listed by `geometry_names`). With `physics_sizing: true`, default points per wavelength scale with physics order as `ppw = 12 / p` (12 at p=1, 6 at p=2, 4 at p=3, 3 at p=4, 2 at p=6, 1.5 at p=8). With `curved: true`, quadratic isoparametric geometry is applied for order `<= 2`, and high-order curving (`geom_order` in `3..=8`, auto-matched to the highest active physics order `>= 3` when `geom_order` is null) enforces at least 1 curved cell per 45 degrees of arc across 2D curved edges, 3D curved faces/edges, and native `Prism`/`Hex` swept extrusions. With `physics` the settings that physics is meshed with on its own are edited instead (per-physics meshing), and `active_domains` keeps only some regions of a mesh.", Edit,
                schema(vec![("h", number("global element size in metres")), ("adapt_scale", json!({ "type": ["number", "null"], "description": "adaptive meshing: the factor on the sizes the model asks for (smaller is finer); null is the simple mesher" })), ("adapt_grade", json!({ "type": ["number", "null"], "description": "adaptive / AMR metric gradation slope (> 0); null uses 0.4" })), ("adapt_max_cells", json!({ "type": ["integer", "null"], "minimum": 1, "description": "adaptive / AMR maximum cell count (>= 1); null uses 2000000" })), ("physics_sizing", boolean("size the elements from the waves of the physics (points per wavelength: default 12 / p)")), ("points_per_wavelength", json!({ "type": ["number", "null"], "description": "points per shortest wavelength when physics_sizing is on; null: 12 / p (12 for p=1, 6 for p=2, 4 for p=3, 3 for p=4, 2 for p=6, 1.5 for p=8)" })), ("pml_mode", json!({ "type": ["string", "null"], "enum": ["auto", "structured", "inline", null], "description": "how absorbing layers are meshed: \"auto\" (default, structured native Quad/Prism/Hex layers when PML regions exist), \"structured\", or \"inline\" (legacy unstructured simplices)" })), ("structured_pml", json!({ "type": ["boolean", "null"], "description": "legacy boolean alias for pml_mode (true -> \"structured\", false -> \"inline\")" })), ("max_dev", json!({ "type": ["number", "null"], "description": "largest chord deviation from a curved edge or face, metres; null: h / 50 for the adaptive mesher and no limit for the simple 3D mesher" })), ("curved", boolean("curved (quadratic or high-order isoparametric) geometry for 2D curved arcs, 2D-to-3D swept cross-sections, 3D curved surfaces (ems::cavity, dfs, sheet3d), and fitted sheet arc rims, default false")),
                    ("geom_order", json!({ "type": ["integer", "null"], "minimum": 1, "maximum": 8, "description": "high-order geometric polynomial order (1..=8) when curved is true; null auto-matches the highest active physics order >= 3 (otherwise keeps legacy order <= 2 curving)" })),
                    ("gap_cells", json!({ "type": ["number", "null"], "description": "3D sheet stack: target minimum number of 2D triangles across narrow coplanar gaps between conductor sheets (positive number, e.g. 2.5); null disables automatic gap clamping" })),
                    ("z_coarsen", boolean("3D sheet stack: progressively coarsen the 2D sheet triangulation away from the conductor plane along z via conforming pure-tetrahedral transition slabs, default false")),
                    ("max_cells", json!({ "type": ["integer", "null"], "minimum": 1, "description": "maximum number of mesh cells allowed before aborting meshing (overrides the default 2,000,000 cap on adaptive meshing and enforces pre-allocation guard on 3D sheet stacks); null restores default" })),
                    ("dz_min", json!({ "type": ["number", "null"], "exclusiveMinimum": 0, "description": "3D sheet stack: floor on initial vertical z-slab thickness near sheet planes in metres; null disables the floor" })),
                    ("max_z_slabs", json!({ "type": ["integer", "null"], "minimum": 1, "description": "3D sheet stack: maximum total number of horizontal z-slabs across active stack layers (must be >= active stack layers); null disables the cap" })),
                    ("z_growth_ratio", json!({ "type": ["number", "null"], "exclusiveMinimum": 1.0, "description": "3D sheet stack: geometric growth ratio (> 1.0) for vertical z-slab thickness away from sheet planes; null uses default 1.35" })),
                    ("max_steiner_multiplier", json!({ "type": ["integer", "null"], "minimum": 0, "description": "2D Ruppert refinement: cap on additional Steiner vertices as a multiple of initial PSLG vertices; null uses default max(20 * n_init, 100000)" })),
                    ("strict_mesh", boolean("fail meshing if 2D Ruppert refinement terminates early before completion or drops unhealed collinear sliver triangles, default true")),
                    ("singular_edges", json!({ "type": ["string", "null"], "enum": ["none", "quarter_point", null], "description": "3D sheet stack: edge singularity enrichment on zero-thickness conductor rims (\"none\" or \"quarter_point\"); null uses study defaults" })),
                    ("quarter_point_xi", json!({ "type": ["number", "null"], "minimum": 0.25, "maximum": 0.5, "description": "3D sheet stack: Barsoum quarter-point mid-edge parameter xi_QP in [0.25, 0.50]; null uses 0.25" })),
                    ("corner_grading", boolean("3D sheet stack: radical Morrison-Lewis corner grading toward sharp 2D sheet corners, default false")),
                    ("edge_grading", boolean("2D-to-3D swept meshes: geometric interface slab grading (conformal graded Quad/Hex on axis-aligned rectilinear multi-region cross-sections, corner-graded Tri/Prism fallback otherwise) paired with material+halo variable-order hp refinement for order >= 3 ems::cavity solves, default false")),
                    ("target_tol", json!({ "type": ["number", "null"], "exclusiveMinimum": 0, "description": "target relative discretization tolerance used to certify error bounds (e.g. Prager-Synge flux_bounds) before a convergence check; null uses default 1e-2" })),
                    ("adapt_passes", json!({ "type": ["integer", "null"], "minimum": 1, "description": "number of outer goal-oriented AMR passes for ems::cavity (Maxwell residual) and sms (Hessian estimator); null or 1 disables AMR" })),
                    ("adapt_rel_tol", json!({ "type": ["number", "null"], "exclusiveMinimum": 0, "description": "relative quantity-of-interest tolerance between consecutive ems::cavity / sms AMR passes; null uses 1e-3" })),
                    ("adapt_growth", json!({ "type": ["number", "null"], "exclusiveMinimum": 1.0, "description": "target mesh cell growth multiplier per ems::cavity / sms AMR pass (> 1.0); null uses 1.5" })),
                    ("retain_amr_data", boolean("retain transient cellwise ElectroAmrData / CellErrorIndicator data on SolveResult instead of stripping them after solve, default false")),
                    ("adapt_goal", json!({ "type": ["string", "null"], "enum": ["auto", "q_factor", "eigenfrequency", "s21", "compliance", "energy", null], "description": "goal functional for Dual-Weighted Residual (DWR) AMR including PML domains: null keeps standard residual/Hessian AMR (except axisymmetric_eigenfrequency PML); \"auto\", \"q_factor\", \"eigenfrequency\", \"s21\", \"compliance\", or \"energy\" activates goal-oriented DWR AMR" })),
                    ("boundary_layers", json!({ "type": ["integer", "null"], "minimum": 1, "description": "3D boundary-layer inflation: global number of prism layers (>= 1) applied to exterior boundaries; null disables global BL unless per-boundary Size rules set it" })),
                    ("first_layer", json!({ "type": ["number", "null"], "exclusiveMinimum": 0, "description": "3D boundary-layer inflation: global first prism layer thickness in metres (> 0); null defaults to h / 20 when boundary_layers is set" })),
                    ("growth_ratio", json!({ "type": ["number", "null"], "minimum": 1.0, "description": "3D boundary-layer inflation: global layer thickness growth ratio (>= 1.0); null defaults to 1.2" })),
                    ("active_domains", json!({ "type": ["array", "null"], "items": { "type": "string" }, "description": "mesh only these regions (names or name* patterns); the other cells are dropped and the region names are kept, so fields still pair by region name across meshes; null meshes every region" })),
                    ("exclude_domains", json!({ "type": ["array", "null"], "items": { "type": "string" }, "description": "regions explicitly excluded from active_domains without triggering unintentional_inactive_hole; null clears" })),
                    ("allow_inactive_materials", json!({ "type": ["boolean", "null"], "description": "allow material assignments on regions excluded by active_domains (default false)" })),
                    ("allow_inactive_holes", json!({ "type": ["boolean", "null"], "description": "allow topological holes when active_domains excludes interior/prefix-matched regions (default false)" })),
                    ("physics", text("edit the settings this physics is meshed with on its own (per-physics meshing; it starts from the project mesh settings); fields of physics on different meshes are transferred by region name")),
                    ("own", boolean("with physics: false drops the physics' own mesh settings so it uses the project mesh again")),
                    ("sweep", json!({ "type": ["array", "null"], "items": { "type": "object", "properties": { "thickness": { "type": "number", "description": "thickness of the layer along sweep_axis, metres" }, "n": { "type": "integer", "description": "cells across the thickness" }, "domain_offset": { "type": "integer", "description": "added to the domain numbers of the layer's cells" }, "fill": { "type": "string", "description": "region name: every cell of the layer belongs to it" }, "regions": { "type": "object", "description": "optional per-layer region remap { source_region: target_region } in this layer" } }, "required": ["thickness", "n"] }, "description": "layers to sweep a 2D cross-section or 3D geometry model along sweep_axis (default Y)" })),
                    ("sweep_axis", json!({ "type": ["string", "null"], "enum": ["X", "Y", "Z", "x", "y", "z", null], "description": "axis along which `sweep` extrudes a 2D cross-section or 3D model (\"X\", \"Y\", or \"Z\"); null defaults to \"Y\"" }))], &[])),
            cmd("mesh_build", "Mesh the geometry", "Meshes the geometry with the current settings. With wait false it starts a job and returns its id.", Expensive, schema(vec![("wait", boolean("wait for the mesh, default true"))], &[])),
            cmd("solve_run", "Solve", "Solves the active physics (or the named ones, in coupling order), meshing first when needed. With wait false it starts a job. When the project is bound to a workflow the run is recorded.", Expensive,
                schema(vec![("physics", json!({ "oneOf": [{ "type": "string" }, { "type": "array", "items": { "type": "string" } }], "description": "physics code(s); default the active one" })), ("wait", boolean("wait for the result, default true")), ("isolate", boolean("run the solve in a worker process: running out of memory or crashing fails this job and not the program, and a cancel stops it at once; the cost is a results round trip. Default: what the program was set up to do")), ("shared", boolean("hand the solve to the queue of the workspace, which every program that uses the workspace shares (the window, the MCP server, `nyx queue`): a queue worker process runs the items one at a time in a worker, and keeps running when the program that asked is closed. Default: what the program was set up to do; implies a worker process")), ("force", boolean("start even when the memory estimate says this machine cannot hold the solve (an estimate exists once earlier solves of this kind ran in workers); without it such a solve is refused, and one that fits the machine but not the memory free now waits")), ("save_fields", boolean("when false, omit mesh and nodal/cell field arrays from worker HDF5 I/O and stored results after running any post_analyses, keeping scalars and eigenvalues; default true")), ("store_fields", json!({ "type": ["string", "null"], "enum": ["none", "scalars", "fields", null], "description": "per-call HDF5 persistence override ('none', 'scalars', or 'fields') without affecting solver RAM or in-memory analyse() chains" })), ("store_field_names", json!({ "type": ["array", "null"], "items": { "type": "string" }, "description": "per-call persistence-only whitelist of field/component names" })), ("store_field_domains", json!({ "type": ["array", "null"], "items": { "type": "string" }, "description": "per-call persistence-only whitelist of domain names" })), ("exclude_pml_fields", boolean("per-call persistence mask zeroing PML regions in HDF5 blobs without mutating RAM results")), ("retain_amr_data", boolean("retain transient cellwise ElectroAmrData indicators on SolveResult instead of stripping them after solve; default false")), ("strict_material_range", boolean("refuse out-of-range material temperature evaluations with an error instead of clamping and emitting a warning (default false; overrides project strict_material_range)")), ("post_analyses", post_analyses_schema()), ("memory_wait_timeout_s", number("maximum seconds (>= 0) to wait when free RAM is below the solve estimate (overrides NYX_MEMORY_WAIT_TIMEOUT_S and engine default)"))], &[])),
            cmd("job_status", "Status of a job", "State, current stage, fraction done and elapsed time.", Read, schema(vec![("id", int("job id"))], &["id"])),
            cmd("job_list", "List the jobs", "", Read, schema(vec![], &[])),
            cmd("job_cancel", "Cancel a job", "The solver notices at its next check; a factorisation in progress finishes first.", Expensive, schema(vec![("id", int("job id"))], &["id"])),
            cmd("job_wait", "Wait for a job", "Blocks until the job has finished and applies its outcome. With `timeout_s` it gives up after that many seconds and returns the job's entry with `waiting: true` (the job goes on; wait again).", Expensive,
                schema(vec![("id", int("job id")), ("timeout_s", number("longest wait in seconds; omit to wait until the job has finished"))], &["id"])),
            cmd("queue_submit", "Submit work to the queue", "Queues a `solve` (default; `physics` is a code or a list), a `mesh` build or a mesh `convergence` check (`physics`, `factor`, `grids`, `tolerance`) and returns its entry at once. The heavy lane runs one job at a time in order of priority (1 a person's request, 2 an agent's, the default, 3 sweeps and batches; a waiting job rises one level after a minute), then in turns between owners, then in order of submission. The job carries a frozen copy of the project: later edits do not change it (`project_changed` says they happened). `supersede` replaces a queued request of the same kind and targets; `hold` keeps it from starting until `queue_release`. A job that comes after another of the same project reuses the mesh the first built.", Expensive,
                schema(vec![("kind", json!({ "type": "string", "enum": ["solve", "mesh", "convergence"], "description": "default solve" })), ("physics", json!({ "oneOf": [{ "type": "string" }, { "type": "array", "items": { "type": "string" } }], "description": "physics code(s); default the active one" })), ("factor", number("convergence: comparison/present element size, default 0.6")), ("grids", json!({ "type": "integer", "enum": [2, 3], "description": "convergence: number of mesh levels (2 default, or 3 for Roache GCI)" })), ("coarsen", boolean("convergence: invert factor < 1 into a coarsening ladder relative to present mesh")), ("tolerance", number("convergence: largest accepted relative difference")), ("match", json!({ "type": "string", "enum": ["index", "nearest"], "description": "convergence: solution pairing strategy (index or nearest)" })), ("extrapolate", json!({ "type": "string", "enum": ["richardson_log_spd", "richardson_linear"], "description": "convergence: optional Richardson extrapolation mode" })), ("apply_extrapolated", boolean("convergence: promote extrapolated capacitance matrix onto stored result")), ("quantities", json!({ "type": "array", "items": { "type": "string", "description": "quantity filter" }, "minItems": 1, "description": "convergence: quantity filter list" })),
                    ("priority", int("1, 2 or 3; lower runs first")), ("supersede", boolean("replace a queued request of the same kind and targets")), ("hold", boolean("start held")),
                    ("shared", boolean("hand the solve to the queue of the workspace, which every program that uses the workspace shares (the window, the MCP server, `nyx queue`): a queue worker process runs the items one at a time in a worker, and keeps running when the program that asked is closed. Default: what the program was set up to do; implies a worker process")), ("detached", boolean("solve only, with `shared`: write the item into the queue and return at once, with nothing of this session waiting for it; the answer is the item (`shared_id`, and `results`, the file that `open_results` reads once its state is `done`). Closing the program leaves it running")),
                    ("isolate", boolean("solve in a worker process (only for kind solve): running out of memory or crashing fails this job and not the program, and a cancel stops it at once; the cost is a results round trip. Default: what the program was set up to do")), ("force", boolean("start even when the memory estimate says this machine cannot hold the solve (an estimate exists once earlier solves of this kind ran in workers); without it such a solve is refused, and one that fits the machine but not the memory free now waits")),
                    ("save_fields", boolean("solve only: when false, omit mesh and nodal/cell field arrays from worker HDF5 I/O and stored results after running any post_analyses; default true")), ("store_fields", json!({ "type": ["string", "null"], "enum": ["none", "scalars", "fields", null], "description": "solve only: per-call HDF5 persistence override ('none', 'scalars', or 'fields')" })), ("store_field_names", json!({ "type": ["array", "null"], "items": { "type": "string" }, "description": "solve only: persistence-only field/component whitelist" })), ("store_field_domains", json!({ "type": ["array", "null"], "items": { "type": "string" }, "description": "solve only: persistence-only domain whitelist" })), ("exclude_pml_fields", boolean("solve only: mask PML regions when persisting HDF5 fields")), ("retain_amr_data", boolean("solve only: retain transient cellwise ElectroAmrData indicators on the stored result instead of stripping them after solve; default false")), ("strict_material_range", boolean("solve only: refuse out-of-range material temperature evaluations with an error instead of clamping and emitting a warning (default false; overrides project strict_material_range)")), ("post_analyses", post_analyses_schema()), ("memory_wait_timeout_s", number("solve only: maximum seconds (>= 0) to wait when free RAM is below the solve estimate (overrides NYX_MEMORY_WAIT_TIMEOUT_S and engine default)"))], &[])),
            cmd("queue_list", "List the queue", "Every job of this session and every item that another program wrote into the workspace queue (`foreign`, with a `shared_id`), oldest first, with its state (`queued`, `running`, `done`, `cancelled`, `failed`), lane, owner, priority, position in the queue, the time it waited and ran, its stage, what it was asked (`kind`, `targets`), `project_changed` and `applied`.", Read,
                schema(vec![("owner", text("only this owner: gui, ai or cli")), ("state", text("only this state"))], &[])),
            cmd("queue_get", "One job of the queue", "The entry of `queue_list` for one job and the last lines of its stage log. Give `id` (a job of this session) or `shared_id` (an item of the workspace queue).", Read, schema(vec![("id", int("job id")), ("shared_id", text("an item of the workspace queue (from queue_list), instead of `id`: the queue is shared, so it can be an item another program wrote"))], &[])),
            cmd("queue_cancel", "Cancel a queued or running job", "A queued job never runs. A running one stops at its next check (a factorisation in progress finishes first; a solve in a worker process is stopped at once); `cancel_requested` says so until it stops. Give `id` or `shared_id`.", Expensive, schema(vec![("id", int("job id")), ("shared_id", text("an item of the workspace queue (from queue_list), instead of `id`: the queue is shared, so it can be an item another program wrote"))], &[])),
            cmd("queue_hold", "Hold a queued job", "Keeps a queued job from starting until `queue_release`. Give `id` or `shared_id`.", Expensive, schema(vec![("id", int("job id")), ("shared_id", text("an item of the workspace queue (from queue_list), instead of `id`: the queue is shared, so it can be an item another program wrote"))], &[])),
            cmd("queue_release", "Release a held job", "Give `id` or `shared_id`.", Expensive, schema(vec![("id", int("job id")), ("shared_id", text("an item of the workspace queue (from queue_list), instead of `id`: the queue is shared, so it can be an item another program wrote"))], &[])),
            cmd("queue_set_priority", "Change the priority of a queued job", "1 runs first, 3 last. Give `id` or `shared_id`.", Expensive, schema(vec![("id", int("job id")), ("shared_id", text("an item of the workspace queue (from queue_list), instead of `id`: the queue is shared, so it can be an item another program wrote")), ("priority", int("1, 2 or 3"))], &["priority"])),
            cmd("queue_pause", "Pause the queue", "Nothing new starts; what runs finishes.", Expensive, schema(vec![], &[])),
            cmd("queue_resume", "Resume the queue", "", Expensive, schema(vec![], &[])),
            cmd("queue_wait", "Wait for a job, at most a while", "Waits for the job up to `timeout_s` seconds (required: a tool call must not block for ever) and applies its outcome. At the timeout it returns the job's entry with `waiting: true`, state and stage, and the job goes on.", Expensive,
                schema(vec![("id", int("job id")), ("timeout_s", number("longest wait in seconds"))], &["id", "timeout_s"])),
            cmd("sweep_run", "Run a sweep: one recorded run per point", "Queues one solve per explicit point (`points` or `series`) or streams a deterministic LHS / Sobol QMC ensemble (`sampling`, checking geometry and `SimplexMesh::check()` per sample and recording invalid samples as `skipped_invalid_geometry` without aborting the ensemble). An explicit point is a list of edits (`{ \"cmd\": \"set_param\", \"args\": { \"name\": \"w\", \"value\": 4e-7 } }`) applied to a copy of the project on demand without upfront `Vec<Engine>` cloning. `physics` is the code or list solved at every point (default: what a solve would solve). Points run at priority 3 on the engine's mesh/solve stage caches; optionally pass `checkpoint_path` (`.h5`) to stream points and skipped metadata incrementally to HDF5 `SweepCheckpoint`. Read the table with `sweep_table`.", Expensive,
                schema(vec![("name", text("a name for the table")), ("physics", json!({ "oneOf": [{ "type": "string" }, { "type": "array", "items": { "type": "string" } }], "description": "code or list of codes to solve at every point" })),
                    ("points", json!({ "type": "array", "items": { "type": "object", "properties": { "label": { "type": "string", "description": "a name for the point in the table; default `point N`" }, "edits": { "type": "array", "description": "the edits that make this point, applied in order to a copy of the project", "items": { "type": "object", "properties": { "cmd": { "type": "string", "description": "a command that changes the project" }, "args": { "type": "object", "description": "its arguments" } }, "required": ["cmd"] } } }, "required": ["edits"] }, "description": "the points, each a list of edits" })),
                    ("series", json!({ "type": "object", "properties": { "cmd": { "type": "string", "description": "the edit command repeated at every point" }, "args": { "type": "object", "description": "its arguments that stay the same" }, "field": { "type": "string", "description": "the argument that takes each value" }, "values": { "type": "array", "description": "the values, one point each" } }, "required": ["cmd", "field", "values"], "description": "one command repeated with `field` set to each value" })),
                    ("sampling", json!({ "type": "object", "description": "deterministic LHS / Sobol QMC streaming design-of-experiments (alternative to `points` or `series`)", "properties": {
                        "method": { "type": "string", "enum": ["lhs", "sobol"], "description": "QMC generator (`lhs` SplitMix64 Latin Hypercube Sampling, default; or low-discrepancy `sobol`)" },
                        "n_samples": { "type": "integer", "minimum": 1, "description": "number of QMC samples to stream (1..=4096)" },
                        "seed": { "type": "integer", "minimum": 0, "description": "deterministic 64-bit SplitMix64 seed" },
                        "scramble": { "type": "boolean", "description": "apply deterministic SplitMix64 XOR digital scramble to Sobol coordinates; default false" },
                        "offset": { "type": "integer", "minimum": 0, "description": "starting index in Sobol sequence (default 1 to avoid the origin corner)" },
                        "skip_invalid_geometry": { "type": "boolean", "description": "record geometry, meshing, or SimplexMesh::check failures as `skipped_invalid_geometry` without aborting the ensemble; default true" },
                        "parameters": { "type": "array", "description": "sampled parameter dimensions", "items": { "type": "object", "description": "one parametric margin (uniform `[min, max]` or normal `{ mean, sigma | rel_tol }`)", "properties": {
                            "name": { "type": "string", "description": "column label in checkpoint and table" },
                            "cmd": { "type": "string", "description": "edit command (default `set_param`)" },
                            "args": { "type": "object", "description": "base arguments kept constant (e.g. `{ \"name\": \"w\" }`)" },
                            "field": { "type": "string", "description": "argument key receiving each sampled value (default `value`)" },
                            "distribution": { "type": "string", "enum": ["uniform", "normal"], "description": "marginal distribution (default `uniform`, or `normal` when mean/sigma given)" },
                            "min": { "type": "number", "description": "lower bound (uniform range min, or optional normal clamp min)" },
                            "max": { "type": "number", "description": "upper bound (uniform range max, or optional normal clamp max)" },
                            "bounds": { "type": "array", "items": { "type": "number" }, "minItems": 2, "maxItems": 2, "description": "alternative `[min, max]` uniform range" },
                            "mean": { "type": "number", "description": "nominal mean for `normal` marginal" },
                            "sigma": { "type": "number", "description": "1-sigma standard deviation for `normal` marginal" },
                            "rel_tol": { "type": "number", "description": "relative 1-sigma tolerance `|mean| * rel_tol` for `normal` marginal" }
                        } } }
                    }, "required": ["n_samples", "parameters"] })),
                    ("checkpoint_path", text("optional .h5 file path for incremental HDF5 SweepCheckpoint streaming of solved points and skipped invalid geometries")),
                    ("checkpoint_lzf", boolean("compress checkpoint columns with Shuffle+LZF; default false")),
                    ("priority", int("1, 2 or 3; default 3")), ("hold", boolean("queue the points held; release each with queue_release")), ("reuse", json!({ "type": "string", "enum": ["none", "warm"], "description": "`warm`: each point starts its eigensolves from the modes of the previous point instead of a random block (the first point only records them), which shortens the iterations of a sweep that keeps its mesh (a material, a study value, a boundary condition, a frequency with the mesh not sized by the physics; a point whose mesh or number of unknowns differs starts cold). The numbers agree to the solver's tolerance but not bit for bit with a cold solve, so a warm point is marked `exploratory` in its row and run (`reuse`) until it is solved cold. Default `none`: every point is a cold solve" })), ("shared", boolean("hand the solve to the queue of the workspace, which every program that uses the workspace shares (the window, the MCP server, `nyx queue`): a queue worker process runs the items one at a time in a worker, and keeps running when the program that asked is closed. Default: what the program was set up to do; implies a worker process")), ("isolate", boolean("solve every point in a worker process, as for solve_run")), ("force", boolean("start even when the memory estimate says this machine cannot hold the solve (an estimate exists once earlier solves of this kind ran in workers); without it such a solve is refused, and one that fits the machine but not the memory free now waits")), ("save_fields", boolean("when false, omit mesh and nodal/cell field arrays from worker HDF5 I/O and stored results at every sweep point after running any post_analyses; default true")), ("store_fields", json!({ "type": ["string", "null"], "enum": ["none", "scalars", "fields", null], "description": "HDF5 persistence policy for sweep points ('none' default, 'scalars', or 'fields')" })), ("store_field_names", json!({ "type": ["array", "null"], "items": { "type": "string" }, "description": "persistence-only field/component whitelist for sweep HDF5 blobs" })), ("store_field_domains", json!({ "type": ["array", "null"], "items": { "type": "string" }, "description": "persistence-only domain whitelist for sweep HDF5 blobs" })), ("exclude_pml_fields", boolean("mask PML regions when persisting sweep HDF5 fields; default false")), ("post_analyses", post_analyses_schema()), ("memory_wait_timeout_s", number("maximum seconds (>= 0) to wait per sweep point when free RAM is below the solve estimate (overrides NYX_MEMORY_WAIT_TIMEOUT_S and engine default)"))], &[])),
            cmd("sweep_table", "The table of a sweep", "Applies the points that have finished and returns one row per point: its label and edits, its state (`queued`, `running`, `done`, `skipped_invalid_geometry`, `cancelled`, `failed`), the numbers of each physics solved (eigenvalues, values, numeric scalars), the unknowns and cells, the seconds and the run it was recorded as, plus `skipped_invalid_geometry` counts and optional HDF5 `checkpoint_path` when running QMC/checkpointed sweeps. With `wait_s` it waits up to that many seconds for the points to finish (`complete` says whether they all have). Without `sweep` it lists the sweeps of this session.", Read,
                schema(vec![("sweep", int("the sweep's number")), ("wait_s", number("longest wait in seconds, default 0"))], &[])),
            cmd("sweep_cancel", "Cancel the points of a sweep that have not finished", "Queued points never run; a running one stops at its next check.", Expensive, schema(vec![("sweep", int("the sweep's number"))], &["sweep"])),
            cmd("sensitivity_run", "Compute discrete adjoint sensitivities", "Evaluates the scalar or composite (`weighted_sum`, `smooth_min`) objective `J(p)` and its exact discrete adjoint, modal, or analytical Redheffer EME sensitivity gradient `dJ/dp` across named CAD parameters (`param_var`, via harmonic mesh-velocity extension), scalar material properties (`material_scalar`), EME segment lengths (`eme_segment_length`, via `dP_c/dL_c = -j beta_c P_c`), and Helmholtz-filtered SIMP/RAMP/optical cellwise densities (`topology_density`) without finite-difference solve loops. Pass `fd_check` (`true` or `{ step, params? }`) to spot-check central finite differences against the adjoint gradient.", Expensive,
                schema(vec![
                    ("physics", phys()),
                    ("objective", sensitivity_objective_schema()),
                    ("params", design_params_schema()),
                    ("shape_step_rel", number("optional relative CAD step size for harmonic boundary velocity extraction, default 1e-6")),
                    ("include_densities", boolean("include projected physical densities in the reply when topology parameters are present, default true")),
                    ("fd_check", json!({ "oneOf": [{ "type": "boolean" }, { "type": "object", "properties": { "step": number("finite-difference perturbation step h > 0"), "params": { "type": "array", "items": { "type": "integer", "minimum": 0 }, "description": "optional 0-based flat parameter indices to finite-difference" } }, "additionalProperties": false }], "description": "optional central finite-difference spot-check against the adjoint gradient" })),
                    ("wait", boolean("wait until finished (default true); when false, start as a background job and return { job }")),
                    ("isolate", boolean("run in an isolated worker process so out-of-memory stops or cancellation cannot affect the engine (default: follows engine worker isolation policy)")),
                ], &["objective", "params"])),
            cmd("optimize_run", "Run gradient-based shape, material, or topology optimization", "Optimizes CAD geometry parameters, scalar material properties, EME propagation segment lengths (`eme_segment_length`), or unstructured Helmholtz-filtered cellwise topology densities using `lbfgs`, `ncg` (Polak-Ribiere+), or constrained `mma` (method of moving asymptotes) driven by exact discrete adjoint / analytical Redheffer gradients, optional Heaviside `beta` continuation stages, and modal eigenvector tracking. Stores the final solved result (attaching `topology_density` when present) and optionally writes a JSON checkpoint to `checkpoint_path`.", Expensive,
                schema(vec![
                    ("physics", phys()),
                    ("objective", sensitivity_objective_schema()),
                    ("params", design_params_schema()),
                    ("algorithm", json!({ "type": "string", "enum": ["lbfgs", "ncg", "mma"], "description": "gradient optimizer: lbfgs (default), ncg (Polak-Ribiere+ nonlinear conjugate gradients), or mma (method of moving asymptotes)" })),
                    ("sense", json!({ "type": "string", "enum": ["minimize", "maximize"], "description": "optimization direction: minimize (default) or maximize" })),
                    ("max_iters", int("maximum optimizer iterations per stage (>= 1), default 50")),
                    ("gtol", number("relative gradient norm convergence threshold (> 0) for lbfgs and ncg, default 1e-6")),
                    ("ftol", number("relative objective change threshold (> 0) for lbfgs and ncg, default 1e-12")),
                    ("xtol", number("maximum design variable step threshold (> 0) for mma, default 1e-6")),
                    ("move_limit", number("fractional per-iteration box move limit (> 0) for mma, default 0.2")),
                    ("constraints", optimize_constraints_schema()),
                    ("continuation_schedule", continuation_schedule_schema()),
                    ("optimize", object("optional OptimizeSpec object overriding default optimizer tolerances, constraints, or continuation stages")),
                    ("remesh", boolean("rebuild the CAD mesh at every shape evaluation instead of smooth harmonic mesh morphing, default false")),
                    ("apply", boolean("apply optimized parameters and store the final solved result on the active project, default true")),
                    ("shape_step_rel", number("optional relative CAD step size for harmonic boundary velocity extraction, default 1e-6")),
                    ("checkpoint_path", text("optional JSON file path for writing optimization history and final design checkpoint")),
                    ("wait", boolean("wait until finished (default true); when false, start as a background job and return { job }")),
                    ("isolate", boolean("run in an isolated worker process so out-of-memory stops or cancellation cannot affect the engine (default: follows engine worker isolation policy)")),
                ], &["objective", "params"])),
            cmd("poll_jobs", "Apply finished jobs", "Applies every job that has finished since the last call and returns what each came to.", Read, schema(vec![], &[])),
            cmd("result_info", "Describe the results", "For each physics solved: the study, size, time, `time_convention: \"exp(+j*omega*t)\"` (`Im f > 0` indicates temporal decay), `degeneracy_groups` (`indices`, `center`, `spread_rel`, `multiplicity`), `warnings` (including degenerate-multiplet truncation alerts), structured `ports` (`names`, `freqs_hz`, `s_matrix` as `[re, im]` pairs, `s21_db`), solutions with unified `value`, `eigenvalue: [re, im]`, `Q` (`|Re| / (2 |Im|)`, or `null` when lossless), `n_g`, `multiplicity`, nodal `fields` (node-averaged, real) and `cell_fields` (per-cell complex/real fields the reductions read), scalars, unconditional solver `diagnostics` and numerical `error_budget`, `stale` (whether what this result was made from has changed since: its own problem, the materials, the mesh or a physics it takes fields from) and `age_s` (seconds since it was stored), and `validated`: `{state, tier, reason, check?}` where `state` is `exploratory` (no mesh-convergence check with a tolerance has passed on this problem), `checked` (one did or flux bounds certified it) or `check_not_affordable` (not checked, and a check is expected not to fit this machine). A stale result is never checked; every answer that carries `stale` carries `validated`.", Read, schema(vec![("physics", phys())], &[])),
            cmd("driven_sparams", "Read driven port S-parameters and power", "Returns structured complex S-parameters (`ports` as a list of verbatim port names preserving commas such as `top:(0,0)TE`, `freqs_hz`, `z0_ohm`, `s_matrix` as `[re, im]` pairs, `s21_db`, optionally renormalized to `z_ref_ohm`) together with per-port/channel power (`channel_power`) and summed logical-port power `reflectance` and `transmittance` for the selected incident `port` (index or verbatim name, default 0).", Read,
                schema(vec![
                    ("physics", phys()),
                    ("port", json!({ "oneOf": [{ "type": "string" }, { "type": "integer", "minimum": 0 }], "description": "optional incident port name (preserved verbatim, including commas such as 'top:(0,0)TE') or 0-based port index; default 0" })),
                    ("z_ref_ohm", json!({ "oneOf": [{ "type": "number", "exclusiveMinimum": 0.0 }, { "type": "array", "items": { "type": "number", "exclusiveMinimum": 0.0 }, "minItems": 1 }], "description": "optional scalar or per-port target circuit reference impedance Z_ref (Ohm) for Kurokawa S-matrix renormalization" })),
                    ("z_ref", json!({ "oneOf": [{ "type": "number", "exclusiveMinimum": 0.0 }, { "type": "array", "items": { "type": "number", "exclusiveMinimum": 0.0 }, "minItems": 1 }], "description": "alias for `z_ref_ohm`" }))
                ], &[])),
            cmd("result_field", "Read a field", "The values of one field of one solution (sampled evenly when there are more than `max_values`), with `stale` and `age_s` of the result it was read from.", Read,
                schema(vec![("physics", phys()), ("solution", int("solution number from 0, default 0")), ("field", text("field name")), ("max_values", int("default 2000"))], &["physics", "field"])),
            cmd("get_guide", "Read a nyx guide", "Read a short guide. Call with topic nyx-instructions before using other nyx tools. Other topics: geometry, optical-modes (reading mode tables), cqed (superconducting qubit capacitance, inductance, EPR, Hamiltonian and TLS participation), phononics-mems (solid mechanics, prestressed modal, MEMS, piezoelectric, thermal coupling), troubleshooting (errors).", Read,
                schema(vec![("topic", json!({ "type": "string", "enum": crate::guide::TOPICS, "description": "which card; omit for nyx-instructions" }))], &[])),
            cmd("field", "A handle to a field", "A handle to a field of a solution, to compute with (`integrate`, `extremum`, `probe`, `line_cut`, `overlap`, `confinement`, `field_op`). A handle is a small value, not the field: it names the physics, the solution and the field, and is read from the stored result each time it is used. A name is a per-cell field of the solution (`Ex`, `uz`, ...: complex when the solve is) or else a flat field of `result_info` (`T`, `|E|`: real). A vector name (`E` when `Ex` and `Ez` exist) answers one handle per component.", Read,
                schema(vec![("physics", phys()), ("solution", int("solution number from 0, default 0")), ("name", text("field name, e.g. Ex, or a vector name such as E"))], &["name"])),
            cmd("field_op", "Arithmetic on handles", "Combines handles: `add`, `mul` (two or more operands), `sub`, `div`, `neg`, `abs`, `abs2` (|z|^2 with no square root), `re`, `im`, `conj`, `sqrt` and `pow` (with `n`, a whole number 1 to 16). An operand is a handle, a field name of `physics`/`solution`, a number, or another operation `{op, args}`. The operation is checked against the results and returned as one handle.", Read,
                schema(vec![("op", text("add, sub, mul, div, neg, abs, abs2, re, im, conj, sqrt or pow")), ("args", json!({ "type": "array", "description": "the operands" })), ("n", int("the power, for pow")), ("wavelength", wl()), ("physics", phys()), ("solution", int("default 0"))], &["op", "args"])),
            cmd("integrate", "Integrate an expression over a region", "The integral of an expression of fields over a region (a region name, comma list or `name*`; default the whole mesh), with the finite-element quadrature rule (degree 4 on 3D and low-degree 2D formulas; automatically promoted to degree 6 or degree 8 on 2D triangles and up to degree 9 on 1D boundary edges for higher-degree expressions or `revolution: true`). A real expression answers a number, a complex one [re, im]. `measure` is the area or volume of the region. `revolution: true` weights by 2 pi r for a body of revolution (a 2D r-z mesh; defaults to `true` for axisymmetric studies and `false` otherwise). BATCH REDUCTIONS: pass `solutions` (`\"all\"` or a list of 0-based indices), `by_region: true`, or a batch `expr` list `[\"abs2(Ex)\", \"abs2(Ey)\"]` / named map `{\"energy\": \"...\", \"ex2\": \"...\"}` to evaluate every `(solution, region, expr)` combination in a single bit-exact quadrature pass. Answers `stale` and `age_s` of what it read. FORMULAS (every `expr` of the reductions takes one): a text such as `abs(Ex)^2 * eps_r` or `where(x > 0, T, 0)`, parsed once and evaluated at each point in Rust. Numbers (`2j` is imaginary), `pi`, `e`, `mu_0`, `eps_0`, `c_0`, `+ - * / ^`, comparisons, `and or not`; functions `abs abs2 re im conj sqrt exp sin cos arg log log10 tan sinh cosh tanh atan step min max atan2` and `where(cond, a, b)` (only the branch that applies is evaluated, so `where(x != 0, 1/x, 0)` is safe; C-style ternary `a ? b : c` is not supported). Names: the coordinates `x y z`; the fields of the result (`Ex`, `T`; in backticks when the name is not an identifier, `` `|E|` ``; `` `ems:Ex` `` or `` `ems:1:Ex` `` in backticks for another physics or solution); material values by their descriptor name (`eps_r`, `rho`; `eps` means `eps_r`; `material(\"rho\")` to be explicit); `region(\"Si\")` is 1 inside the region and 0 outside. A name like `E` stands for the vector (Ex, Ey, Ez) when the solution has those components: `dot(a, b)`, `inner(a, b)` (conjugates a), `cross`, `norm(v)`, `norm2(v)`, `E.x`. Orders, comparisons, `log` and `tan` read real values: wrap a complex one in `abs`, `re` or `im`. A material value is the one the solver saw in each cell. A tensor property (`eps_r`, `k`, `alpha`) has its entries as `eps_r_xx`, `eps_r_yy`, `eps_r_zz`, `eps_r_xy`, `eps_r_xz`, `eps_r_yz` in wafer axes with the crystal orientation applied (an isotropic material is the scalar times the identity); the plain `eps_r` is refused on a mesh where some material is a tensor. BOUNDARY INTEGRALS: with `boundary` (an outer boundary such as \"window.top\", an interface \"oxide|silicon\", or an interior 3D sheet) the sum is over the facets of the boundary instead of the cells: a line integral on a 2D mesh, a surface integral on a 3D one, with `revolution` weighting by 2 pi r. The formula may use `nx`, `ny`, `nz`, the unit normal in wafer axes, so the flux of a vector F is `dot(F, [nx, ny, nz])`. At an interface or interior sheet give `side` (a region name, or \"+z\"/\"-z\" for a sheet inside one region); the normal points out of it. On an outer boundary no `side` is needed. `wavelength` (m) reads the material values at that wavelength, not the study's; the fields stay those of the solve.", Read,
                schema(vec![("expr", expr_schema("a formula string such as \"abs(Ex)^2 * eps_r\", a handle/AST object ({op, args}, {field, ...}), a batch list of expressions [\"abs2(Ex)\", \"abs2(Ey)\"], or a batch named map {\"energy\": \"...\", \"ex2\": \"...\"}")), ("region", text("region name(s); default all")), ("by_region", boolean("accumulate per-region integrals across every domain (or within `region`) in a single pass, default false")), ("boundary", text("integrate over the facets of this boundary (an outer boundary name, an interface \"a|b\", or a 3D sheet) instead of over cells: a line integral on a 2D mesh, a surface integral on 3D. The formula may use nx, ny, nz, the unit normal. Not with region or by_region")), ("side", text("with boundary: the region (or \"+z\"/\"-z\" for a sheet inside one region) an interface is read in; the normal points out of it. Not needed on an outer boundary")), ("revolution", boolean("weight by 2 pi r (default true for axisymmetric studies, false otherwise)")), ("wavelength", wl()), ("physics", phys()), ("solution", int("0-based solution index, default 0 (mutually exclusive with solutions and time)")), ("time", number("for transient or FDTD results, pick the stored time step nearest to this time in seconds (mutually exclusive with solution and solutions)")), ("solutions", json!({ "oneOf": [{ "type": "string", "enum": ["all"] }, { "type": "array", "items": { "type": "integer", "minimum": 0 } }], "description": "\"all\" or a list of 0-based solution indices to integrate in a single pass" }))], &["expr"])),
            cmd("extremum", "Largest or smallest value of an expression", "The largest (`op: max`, default) or smallest (`min`) real value of an expression in a region or along a `boundary` (outer boundary, interface `a|b`, or interior sheet; optional `side`). By default reports the extremum at the nodes while checking P2 candidate cells/facets for larger interior peaks (`interior_extremum`); pass `interior: true` to return the P2 sub-sampled/Newton-refined interior extremum directly as `value`. A complex expression has no order: wrap it in `abs`, `abs2`, `re` or `im` (or real non-negative expressions such as `sqrt(abs2(Ex)+abs2(Ey)+abs2(Ez))`).", Read,
                schema(vec![("expr", expr_schema("a formula text such as \"abs(Ex)^2 * eps_r\" (see integrate), a handle, a field name, a number or {op, args}")), ("op", json!({ "type": "string", "enum": ["max", "min"], "description": "default max" })), ("interior", boolean("for P2 fields, return the sub-sampled and Newton-refined interior extremum directly in `value` instead of the nodal value; default false still checks peak candidates and surfaces `interior_extremum` when higher")), ("region", text("region name(s); default all (mutually exclusive with `boundary`)")), ("boundary", text("restrict the extremum to facets of this boundary (an outer boundary name, an interface \"a|b\", or a sheet; mutually exclusive with `region`)")), ("side", text("with `boundary`: the region (or \"+z\"/\"-z\" for a sheet inside one region) an interface is read in")), ("wavelength", wl()), ("physics", phys()), ("solution", int("default 0"))], &["expr"])),
            cmd("probe", "Value of an expression at points", "The value of an expression at points, interpolated in the cell that holds each point (or averaged over all cells whose domain contains the point within tolerance when `average: true`). Points are in mesh axes: [x, z] on a 2D mesh, [x, y, z] on a 3D one. A point outside the mesh answers `inside: false` and a null value. On transient or FDTD results, pass `time` (seconds) to select the nearest stored time step (returning `solution` and `time_s`). Conditional formulas use `where(cond, a, b)` rather than C-style ternary `a ? b : c`.", Read,
                schema(vec![("expr", expr_schema("a formula text such as \"abs(Ex)^2 * eps_r\" (see integrate), a handle, a field name, a number or {op, args}")), ("points", json!({ "type": "array", "description": "a list of points, each a list of coordinates", "items": { "type": "array", "items": { "type": "number" } } })), ("average", boolean("when true, locate all cells containing each point within tolerance and average the evaluated value across them; default false (first containing cell)")), ("wavelength", wl()), ("physics", phys()), ("solution", int("default 0 (mutually exclusive with time)")), ("time", number("for transient or FDTD results, pick the stored time step nearest to this time in seconds (mutually exclusive with solution)"))], &["expr", "points"])),
            cmd("line_cut", "Values of an expression along a line", "The value of an expression at `n` equally spaced points from `from` to `to` (inclusive), with the distance `s` along the line. Points outside the mesh answer `inside: false`.", Read,
                schema(vec![("expr", expr_schema("a formula text such as \"abs(Ex)^2 * eps_r\" (see integrate), a handle, a field name, a number or {op, args}")), ("from", json!({ "type": "array", "items": { "type": "number" }, "description": "start point: [x, z] on a 2D mesh, [x, y, z] on a 3D one" })), ("to", json!({ "type": "array", "items": { "type": "number" }, "description": "end point" })), ("n", int("number of points, default 101")), ("wavelength", wl()), ("physics", phys()), ("solution", int("default 0"))], &["expr", "from", "to"])),
            cmd("slice_grid", "Values of an expression on a 2D regular grid", "Evaluates an expression across a regular `ny x nx` grid in mesh coordinates (2D wafer `(x, z)` or a 2D slice plane in 3D via `plane`/`offset` or `origin`/`u`/`v`), returning `values` in row-major `[ny, nx]` order with coordinates and an `inside` mask. Each axis accepts `2` to `1024` samples subject to a total point cap `nx * ny <= 16384` for JSON `slice_grid` (`nx * ny <= 262144` via binary RPC `array`).", Read,
                schema(vec![
                    ("expr", expr_schema("a formula text such as \"abs2(Ex)\" (see integrate), a handle, a field name, a number or {op, args}")),
                    ("nx", int("number of grid samples along u (default 64, 2 to 1024; total nx * ny <= 16384 in JSON slice_grid, or <= 262144 via binary RPC array)")),
                    ("ny", int("number of grid samples along v (default 64, 2 to 1024; total nx * ny <= 16384 in JSON slice_grid, or <= 262144 via binary RPC array)")),
                    ("bounds", json!({ "type": "array", "minItems": 2, "maxItems": 2, "items": { "type": "array", "minItems": 2, "maxItems": 2, "items": { "type": "number" } }, "description": "optional [[u0, v0], [u1, v1]] corners (metres) clipping the 2D plane" })),
                    ("plane", json!({ "type": "string", "enum": ["xy", "xz", "yz"], "description": "on a 3D mesh, slice plane orientation (default \"xy\")" })),
                    ("offset", number("on a 3D mesh with `plane`, coordinate along the plane normal in metres (default mid-plane of mesh bounds)")),
                    ("origin", json!({ "type": "array", "items": { "type": "number" }, "description": "explicit slice origin point in mesh coordinates (must be paired with `u` and `v`)" })),
                    ("u", json!({ "type": "array", "items": { "type": "number" }, "description": "explicit slice u-axis span vector in mesh coordinates" })),
                    ("v", json!({ "type": "array", "items": { "type": "number" }, "description": "explicit slice v-axis span vector in mesh coordinates" })),
                    ("wavelength", wl()),
                    ("physics", phys()),
                    ("solution", int("default 0")),
                ], &["expr"])),
            cmd("overlap", "Overlap of two fields", "The overlap integral of two fields (or two lists of components, e.g. [Ex, Ey, Ez]) over a region: the complex integral of sum_k conj(a_k) b_k, the two norms (integrals of sum_k |c_k|^2) and the coefficient |overlap|^2 / (norm_a norm_b), a number from 0 to 1.", Read,
                schema(vec![("a", expr_schema("a field, a formula, an expression, or a list of components")), ("b", expr_schema("a field, a formula, an expression, or a list of components")), ("region", text("region name(s); default all")), ("revolution", boolean("weight by 2 pi r, default false")), ("wavelength", wl()), ("physics", phys()), ("solution", int("default 0"))], &["a", "b"])),
            cmd("confinement", "Fraction of a field in a region", "The integral of sum_k |c_k|^2 over one or more regions divided by the same over the whole mesh, for the components `fields` (e.g. [Ex, Ey, Ez]). Without `weight` it has no material weight; give `weight` a real formula such as \"eps_r\" for the energy fraction (the integrand is weight * sum_k |c_k|^2, in each region and over the whole mesh). Pass `solutions` (`\"all\"` or a list of 0-based indices), `by_region: true`, or `regions` (`[str]`) to accumulate all requested solutions and regions in a single bit-exact quadrature pass.", Read,
                schema(vec![("fields", expr_schema("a field, a formula, an expression, or a list of components")), ("expr", expr_schema("optional alias for `fields`: a field, formula, expression, or list of components")), ("weight", text("a real formula that multiplies the integrand at each point, e.g. eps_r; default none")), ("region", json!({ "oneOf": [{ "type": "string" }, { "type": "array", "items": { "type": "string" } }], "description": "the region (or list of regions) the fraction is of; omit when `regions` or `by_region: true` is given" })), ("regions", json!({ "type": "array", "items": { "type": "string" }, "description": "batch list of region names to compute confinement fractions over in a single pass" })), ("by_region", boolean("compute confinement fractions across every region of the mesh (or within `region`) in a single pass, default false")), ("revolution", boolean("weight by 2 pi r, default false")), ("wavelength", wl()), ("physics", phys()), ("solution", int("0-based solution index, default 0 (mutually exclusive with solutions)")), ("solutions", json!({ "oneOf": [{ "type": "string", "enum": ["all"] }, { "type": "array", "items": { "type": "integer", "minimum": 0 } }], "description": "\"all\" or a list of 0-based solution indices to evaluate in a single pass" }))], &["fields"])),
            cmd("add_absorbing_layer", "Add an outward absorbing layer", "Adds an outward zero-padding absorbing layer (`Op::Pml` with `mode = \"Outward\"`, `window = null`, `coord = \"Auto\"`, `layer_grading = 2.0`, `thickness = \"auto\"`, `layers = \"auto\"`) around the exterior of the physical domain across Cartesian, Cylindrical, or Spherical topologies.", Edit,
                schema(vec![
                    ("name", text("feature name; omit for pml1, pml2, ...")),
                    ("sides", json!({ "type": "array", "items": { "enum": ["XMin", "XMax", "YMin", "YMax", "ZMin", "ZMax"] }, "description": "active sides from [\"XMin\", \"XMax\", \"YMin\", \"YMax\", \"ZMin\", \"ZMax\"] (in 2D `(x, z)` cross-sections use XMin/XMax/ZMin/ZMax; in 3D and swept 3D waveguide meshes (`dim = 3` + `set_mesh(sweep=...)`) `YMin`/`YMax` add structured Prism/Hex propagation-end PMLs; empty: all)" })),
                    ("thickness", json!({ "oneOf": [{ "type": "number" }, { "type": "string" }], "description": "layer thickness in metres, or \"auto\" (default \"auto\")" })),
                    ("layers", json!({ "oneOf": [{ "type": "number" }, { "type": "string" }], "description": "number of structured element layers across the shell, or \"auto\" (default \"auto\")" })),
                    ("grading", json!({ "oneOf": [{ "type": "number" }, { "type": "string" }], "description": "polynomial stretch profile order m, default 2.0" })),
                    ("layer_grading", json!({ "oneOf": [{ "type": "number" }, { "type": "string" }, { "type": "null" }], "description": "geometric mesh layer grading ratio (>= 1; default 2.0)" })),
                    ("coord", json!({ "type": "string", "enum": ["Auto", "Cartesian", "Cylindrical", "Spherical", "auto", "cartesian", "cylindrical", "spherical"], "description": "coordinate topology, default \"Auto\"" })),
                    ("center", json!({ "type": ["array", "null"], "items": { "oneOf": [{ "type": "number" }, { "type": "string" }] }, "minItems": 2, "maxItems": 3, "description": "optional centre [x, y, z] (or [x, z] in 2D) for Cylindrical or Spherical shells" })),
                    ("axis", json!({ "type": ["string", "null"], "enum": ["X", "Y", "Z", null], "description": "optional cylinder axis (X, Y, or Z)" })),
                    ("regions", json!({ "type": "array", "items": { "type": "string" }, "description": "regions to extrude (empty: all)" })),
                    ("mode", json!({ "type": "string", "enum": ["Inward", "Outward", "inward", "outward"], "description": "growth mode, default \"Outward\"" })),
                    ("window", json!({ "oneOf": [{ "type": "string" }, { "type": "integer" }, { "type": "null" }], "description": "optional window feature when mode is Inward" })),
                ], &[])),
            cmd("add_pml_conditions", "Add the absorbing-layer conditions", "Adds a `pml` (or `infinite_element` for static studies) condition for every absorbing piece the geometry made with `add_pml` or `add_absorbing_layer` (replacing earlier ones on those pieces), so the physics absorbs where the geometry says. When `strength <= 0` or `auto_scale: true`, parameters are jointly auto-calibrated across materials sharing each PML slab/shell from the study's wavelengths.", Edit,
                schema(vec![
                    ("physics", phys()),
                    ("strength", number("imaginary stretch at the outer edge (default 3; <= 0 auto-calibrates from study wavelengths)")),
                    ("profile", json!({ "type": ["string", "null"], "enum": ["auto", "kappa_polynomial", "rational", "exponential", null], "description": "stretching profile (\"auto\" selects kappa_polynomial for eigenproblems/waveguides and rational for direct driven/static problems)" })),
                    ("auto_scale", boolean("jointly auto-calibrate strength, profile, and kappa_max/curvature from study wavelengths across materials sharing each PML slab/shell")),
                    ("target_reflection", number("target normal-incidence amplitude reflection R_0 when auto_scale is enabled, default 1e-6")),
                ], &["physics"])),
            cmd("pml_diagnostics", "Absorbing-layer mesh and stability diagnostics", "Returns absorbing-layer diagnostics across all PML domains: uncut `element_counts`, `min_pml_scaled_jacobian`, `pml_warnings`, normalized penetration depth `s_dist_bounds` `[0.0, 1.0]`, analytical electrical thickness (`electrical_thickness_min`) and reflection estimate (`theoretical_r0_max`, `theoretical_r0_db`), conductor/port clearance (`min_conductor_clearance_m`, `min_port_clearance_m`), `suggestions`, and pre-solve Christoffel backward-wave check (`has_backward_wave`, `min_projection`, `recommended_mpml_ratio`).", Read, schema(vec![], &[])),
            cmd("list_materials", "List the materials", "The materials a problem can name: those of the library (material files) and those the project carries.", Read, schema(vec![], &[])),
            cmd("describe_material", "Describe a material", "What a material gives (elastic class, optical model, thermal, electrical) and its TOML text.", Read, schema(vec![("name", text("material name"))], &["name"])),
            cmd("add_material", "Add a material to the project", "Adds (or replaces) a material the project carries, as TOML text (units are written in the file; `extends = \"silicon\"` starts from a library material). Read at once, so a mistake is reported here.", Edit,
                schema(vec![("name", text("material name")), ("toml", text("the material file text"))], &["name", "toml"])),
            cmd("remove_material", "Remove a project material", "", Edit, schema(vec![("name", text("material name"))], &["name"])),
            cmd("list_remote_materials", "List downloadable remote materials", "Curated presets from open material databases (`refractiveindex.info`, `AFLOW`, `NumBAT`) that `fetch_material` can download and convert on demand.", Read,
                schema(vec![("domain", json!({ "type": "string", "enum": ["all", "photonics", "phononics", "superconducting"], "description": "physics domain filter, default all" }))], &[])),
            cmd("import_material", "Import an external material record", "Converts raw payload text from an open database (`rii` YAML, `aflow` JSON, `mp` JSON or `numbat` JSONC) into validated TOML, optionally extending a library material and adding it to the project or writing `<name>.toml` into `folder`.", Edit,
                schema(vec![
                    ("name", text("material name without slashes or commas")),
                    ("format", json!({ "type": "string", "enum": ["rii", "aflow", "mp", "numbat"], "description": "source database format: rii, aflow, mp or numbat" })),
                    ("content", text("raw YAML, JSON or JSONC payload text from the external database")),
                    ("description", text("optional one-line comparative summary written into the material description field")),
                    ("extends", text("optional base material name in the library to inherit unprovided properties from")),
                    ("add_to_project", boolean("add the converted material to the active project (default true)")),
                    ("folder", text("optional destination folder to write <name>.toml into")),
                ], &["name", "format", "content"])),
            cmd("fetch_material", "Download a material from an open database", "Downloads a preset or database entry over HTTPS (no redirects) from an allowlisted host (`api.materialsproject.org`, `aflowlib.org`, `aflow.org`, `aflowlib.duke.edu`, `refractiveindex.info`, or curated `raw.githubusercontent.com` repo paths), converts it into validated TOML, and optionally adds it to the project or writes `<name>.toml` into `folder`. Refused in sandboxed script mode (`path_root`).", Expensive,
                schema(vec![
                    ("source", text("curated preset id (from `list_remote_materials`), `catalog`, `rii`, `aflow`, `mp` or `numbat`")),
                    ("target", text("preset id, database entry key, Materials Project id (e.g. mp-149), AFLOW query, NumBAT stem or allowlisted https URL (refused for `mp` or when an API key is present); omit when `source` is a preset id")),
                    ("name", text("material name in TOML (`[A-Za-z0-9_-]+`, 1..=64, no Windows reserved device names); defaults to the preset id or derived entry stem")),
                    ("description", text("optional one-line comparative summary written into the material description field")),
                    ("extends", text("optional base material name in the library to inherit unprovided properties from")),
                    ("add_to_project", boolean("add the downloaded material to the active project (default true)")),
                    ("folder", text("optional destination folder to write <name>.toml into")),
                    ("api_key", text("optional Materials Project API key (falls back to MP_API_KEY environment variable; sent only to api.materialsproject.org via curl stdin, never stored)")),
                ], &["source"])),
            cmd("search_remote_materials", "Search curated and live open material databases", "Searches the curated remote material presets by keyword, formula, domain or source database, and optionally queries live AFLOW and Materials Project HTTPS endpoints (live queries are refused in sandboxed script mode).", Read,
                schema(vec![
                    ("query", text("search keyword, chemical formula or material identifier (e.g. Si, AlN, LiNbO3, mp-149)")),
                    ("domain", json!({ "type": "string", "enum": ["all", "photonics", "phononics", "superconducting"], "description": "physics domain filter, default all" })),
                    ("source", json!({ "type": "string", "enum": ["all", "rii", "aflow", "mp", "numbat"], "description": "database filter, default all" })),
                    ("live", boolean("also query live AFLOW and Materials Project HTTPS endpoints (refused in sandboxed script mode), default false")),
                    ("api_key", text("optional Materials Project API key for live mp queries (falls back to MP_API_KEY environment variable)")),
                ], &["query"])),
            cmd("evaluate_material", "Evaluate a material at temperature, frequency and wavelength", "Evaluates a material's temperature-, frequency-, wavelength- and electric-field-dependent properties: thermal curves at T, optical (n, k) and complex permittivity at (wavelength, T), microwave complex permittivity and TLS loss tangent at (frequency, T, e_field), piezoelectric Legendre duals (eps_clamped, eps_free, C^E, C^D), photoelastic, electro-optic, viscoelastic, BCS superconducting surface impedance, and `[sheet_2d]` tensor conductivity (`sigma_xx`, `sigma_xy`, `sigma_yx`, `sigma_yy`). Pass Bunge Z-X-Z `euler_deg` (e.g. sapphire `r-plane` `c_proj`: `[0, 57.6, 0]` for `eps_yz != 0`; `a`: `[90, 57.6, 0]` for `eps_xz != 0`; see `crystal_euler`) or `cut`/`guide_along` directly.", Read,
                schema(vec![
                    ("name", text("material name in the library or active project")),
                    ("temperature", number("evaluation temperature in K (default: material reference_temperature)")),
                    ("frequency", number("evaluation frequency in Hz for microwave dielectric, BCS superconducting, and [sheet_2d] models")),
                    ("wavelength", number("evaluation free-space wavelength in m for optical and [sheet_2d] dispersion models")),
                    ("e_field", number("electric-field amplitude in V/m for saturable TLS dielectric loss")),
                    ("thickness", number("film thickness in m for BCS superconducting sheet impedance")),
                    ("film_model", json!({ "type": "string", "enum": ["kerr", "two_sided", "thin_limit"], "description": "thin-film boundary formula for BCS sheet impedance, default kerr" })),
                    ("euler_deg", json!({ "type": "array", "items": { "type": "number" }, "minItems": 3, "maxItems": 3, "description": "Bunge Z-X-Z crystal orientation angles in degrees [phi1, Phi, phi2]" })),
                    ("cut", text("optional wafer plane cut (e.g. 'r-plane', 'c-plane', '(001)'; mutually exclusive with euler_deg)")),
                    ("guide_along", text("optional waveguide propagation axis in the cut plane (e.g. 'c_proj', 'a', '[110]')")),
                    ("mu_c_ev", number("chemical potential override in eV for Kubo [sheet_2d] graphene conductivity")),
                    ("b_0_t", number("out-of-plane magnetic bias override in Tesla for Kubo/Hall [sheet_2d] conductivity")),
                ], &["name"])),
            cmd("crystal_euler", "Resolve a crystal wafer cut to Bunge Z-X-Z Euler angles", "Converts a crystal wafer plane `cut` (for example `r-plane`, `c-plane`, `a-plane`, `m-plane`, `x-cut`, `y-cut`, `z-cut`, `(001)`, `(110)`, `(111)`) and optional waveguide propagation axis `guide_along` (for example `c_proj`, `a`, `m`, `[110]`, `[100]`) into canonical Bunge Z-X-Z angles `euler_deg = [phi1, Phi, phi2]` in the Nyx wafer frame (`+x` lateral, `+y` propagation, `+z` wafer normal). Examples for `sapphire`: `r-plane` + `c_proj` -> `[0, 57.6, 0]` (`eps_yz != 0, eps_xz = 0`); `r-plane` + `a` -> `[90, 57.6, 0]` (`eps_xz != 0, eps_yz = 0`); `c-plane` -> `[0, 0, 0]`; for `silicon`: `(001)` + `[110]` -> `[45, 0, 0]`.", Read,
                schema(vec![
                    ("material", text("material name in the library or active project (e.g. 'sapphire', 'lithium_niobate', 'silicon')")),
                    ("cut", text("crystal wafer plane cut ('r-plane', 'c-plane', 'a-plane', 'm-plane', 'x-cut', 'y-cut', 'z-cut', '(001)', '(110)', '(111)')")),
                    ("guide_along", text("optional waveguide propagation axis in the wafer plane (e.g. 'c_proj', 'a', 'm', 'x', 'y', '[110]', '[100]')")),
                ], &["material", "cut"])),
            cmd("bcs_surface_impedance", "BCS thin-film surface impedance", "Evaluates Zimmermann arbitrary-purity BCS complex conductivity and thin-film surface impedance (Z_s = R_s + i omega L_k_sq) for a superconducting material or parameter set.", Read,
                schema(vec![
                    ("material", text("name of a library or project material with a [superconducting] block")),
                    ("freq", json!({ "type": "number", "minimum": 1.0, "description": "frequency in Hz" })),
                    ("thickness", json!({ "type": "number", "minimum": 1e-12, "description": "film thickness in metres" })),
                    ("temperature", number("temperature in K, default 0.01")),
                    ("film_model", json!({ "type": "string", "enum": ["two_sided", "kerr", "thin_limit"], "default": "kerr", "description": "thin-film boundary convention: two_sided (interior sheet jump), kerr (one-sided backed wall) or thin_limit (Pearl d << lambda_eff)" })),
                    ("tc", number("critical temperature T_c in K (when material is omitted or overridden)")),
                    ("gap_0", number("zero-temperature energy gap Delta(0) in J")),
                    ("gap_0_eV", number("zero-temperature energy gap Delta(0) in eV")),
                    ("lambda_L", number("clean zero-temperature London penetration depth in metres")),
                    ("xi_0", number("BCS coherence length in metres")),
                    ("mean_free_path", number("electron mean free path in metres")),
                    ("sigma_n", number("normal-state conductivity in S/m")),
                    ("dynes_gamma", number("Dynes pair-breaking broadening Gamma in J")),
                    ("r_res", number("residual sheet resistance floor in Ohm/sq")),
                    ("x_qp_floor", number("non-equilibrium normalized quasiparticle density floor")),
                ], &["freq", "thickness"])),
            cmd("convergence_check", "Check mesh convergence", "Solves the physics on 1 comparison mesh (2-grid default) or 2 comparison meshes (3-grid Roache GCI when `grids: 3`) with element sizes scaled by `factor` (`< 1` refines, `> 1` coarsens, or inverted coarsening ladder `[1.0, 1/factor, (1/factor)^2]` when `coarsen: true`; the active project is never mutated) and compares every eigenvalue, value and scalar across grids. When the target physics is an EME study (`study: \"eme\"`), keeps the 3D simplex mesh fixed, scales axial EME slice counts by `slice_multipliers` (default `[1, 2, 4]`) with `reconstruct_fields = \"none\"` on convergence sub-solves, and reports `s21_sq`, `r_p1`, `max_rel_delta`, `richardson_s21_sq`, and `converged`. By default `scale_sizes` is true so non-suppressed `add_size` rules (`h`, `max_deviation`, `min_layers`) and `gap_cells` scale proportionally on comparison copies. With `tolerance` each row says pass or fail, `converged` summarises, and the verdict is kept (`validated` becomes `checked` with tier `gci_verified` / `two_grid_checked` or stays `exploratory` / `non_convergent`). Sub-solves are isolated through `nyx-worker` and admitted against machine RAM when available. When mode ordering changes between meshes, `match: \"nearest\"` pairs mutual nearest eigenvalues and `track` filters candidate modes by target (`f`, `n_b` or `n_eff`) and/or physical mode signatures. With `extrapolate` (`\"richardson_log_spd\"` or `\"richardson_linear\"`), computes Richardson extrapolation (`extrapolate_order` defaults to 1.0 on 3D/sheet capacitance matrices, else `2 * order`) and promotes extrapolated capacitance matrices when `apply_extrapolated` is true (tagging `SpatialErrorEstimate.extrapolated_scalars_only = true`).", Expensive,
                schema(vec![("physics", phys()), ("factor", number("comparison/present element-size ratio, positive and not 1 (< 1 refines, > 1 coarsens), default 0.6")), ("grids", json!({ "type": "integer", "enum": [2, 3], "description": "number of mesh levels to solve: 2 (default fast check) or 3 (Roache GCI with observed order and safety factor)" })), ("slice_multipliers", json!({ "type": "array", "items": { "type": "integer", "minimum": 1 }, "minItems": 2, "description": "EME study only: ascending slice-count multipliers >= 1 (default [1, 2, 4]) evaluated on a fixed 3D pure-simplex mesh with reconstruct_fields = \"none\"" })), ("coarsen", boolean("when true and factor < 1, invert factor into a coarsening ladder [1.0, 1/factor, (1/factor)^2] relative to the present mesh when memory headroom is tight, default false")), ("coarsen_factors", json!({ "type": "array", "items": { "type": "number" }, "description": "explicit coarsening element-size multipliers (> 1.0) relative to the present mesh (1 entry for grids=2, 2 entries for grids=3)" })), ("scale_sizes", boolean("scale non-suppressed add_size features (h, max_deviation, min_layers) proportionally with factor on comparison copies, default true")), ("tolerance", number("largest accepted relative difference (or 3-grid GCI), e.g. 1e-3; omit to only report")), ("force", boolean("start convergence sub-solves even when machine memory estimate flags low headroom, default false")), ("isolate", boolean("override worker process isolation for convergence sub-solves (default uses nyx-worker when configured)")),
                    ("match", json!({ "type": "string", "enum": ["index", "nearest"], "description": "how the solutions of the meshes are paired: index (default) compares solution i with solution i; nearest pairs each mode with the nearest eigenvalue of the other mesh in the complex plane and lists the modes without a partner" })),
                    ("track", json!({
                        "type": "object",
                        "description": "follow mode(s) matching a target eigenvalue (f, n_b or n_eff) and/or physical mode-signature filters across meshes",
                        "properties": {
                            "f": { "type": "number", "description": "target eigenvalue real part (e.g. frequency in Hz)" },
                            "n_b": { "type": "number", "description": "target Bloch index real part" },
                            "n_eff": { "type": "number", "description": "target effective index real part" },
                            "region": { "type": "string", "description": "region name whose energy share (`share in <region> N`) must be >= min_share" },
                            "min_share": { "type": "number", "description": "minimum energy share in `region`, in [0, 1]" },
                            "component": { "type": "string", "description": "field component name (e.g. Ex, Ey, Ez) whose share must be >= min_component" },
                            "min_component": { "type": "number", "description": "minimum component share in [0, 1]" },
                            "max_layer_fraction": { "type": "number", "description": "maximum absorbing-layer energy fraction (`layer fraction N`), in [0, 1]" }
                        },
                        "additionalProperties": false
                    })),
                    ("extrapolate", json!({ "type": "string", "enum": ["richardson_log_spd", "richardson_linear"], "description": "optional two-grid Richardson extrapolation mode: richardson_log_spd (SPD-preserving log-space Maxwell capacitance extrapolation) or richardson_linear" })),
                    ("extrapolate_order", number("asymptotic convergence order p > 0 for Richardson extrapolation and GCI theoretical order; default 1.0 for 3D/sheet capacitance matrices, else 2 * order")),
                    ("apply_extrapolated", boolean("when true, promote the extrapolated capacitance matrix onto the stored latest result of physics and mark extrapolated_scalars_only in error_budget, default false")),
                    ("quantities", json!({
                        "type": "array",
                        "items": {
                            "type": "string",
                            "description": "quantity name or scalar name to include in the verdict (e.g. \"eigenvalue[0].re\", \"scalar C_0_0 (F)\", or \"C_0_0 (F)\")"
                        },
                        "minItems": 1,
                        "description": "non-empty list of quantity names to check; only matching rows count toward converged, worst_relative, and worst_quantity"
                    })),
                    ("max_cells", number("refuse, before any solve, a check whose comparison mesh has more cells than this (an adaptive 2D mesh has 6 to 8 times as many cells at factor 0.6)")),
                    ("max_seconds", number("refuse, before any solve, a check estimated (from the solves this machine has run; no refusal without an estimate) to take longer than this for the comparison mesh")),
                    ("dry_run", boolean("only build the comparison mesh(es) and answer their cells and what a solve of each is expected to cost; nothing is solved")),
                    ("wait", boolean("wait for the answer, default true; false starts a job that job_list, job_status and job_cancel see and job_wait answers"))], &["physics"])),
            cmd("export_results", "Write the results to an HDF5 file", "Writes the project, the mesh and the latest result of every solved physics (all fields, compressed, exact) into an HDF5 file (pass `write_xdmf: true` to also write a companion `.xdmf` index next to it), for nyx and its tools only (not for ParaView or VisIt). Needs a build with HDF5 support; `parallel` also needs `phdf5`.", Expensive, schema(vec![("path", text("file path, .h5")), ("parallel", boolean("write with the MPI-IO driver; every process of an MPI run calls this with the same arguments and writes its own rows (needs a build with the `phdf5` feature)")), ("wait", boolean("wait for the file, default true; false starts a job that writes what the engine holds now, under its name only when complete")), ("write_xdmf", boolean("also write a companion .xdmf index next to the HDF5 file; default false"))], &["path"])),
            cmd(
                "export_step",
                "Export 3D CAD B-Rep geometry to STEP",
                "Evaluates the current 3D project geometry at Tier::Complex (including imported PLC assets) and writes an ISO 10303-21 ASCII STEP AP242 or AP214 file (`export_step`), with exact analytic surfaces (cylinders, planes, spheres, cones, tori) and watertight tessellated fallbacks. Returns `{ path, bytes, schema, solid_count, analytic_faces, faceted_faces, warnings, euler_chars }`.",
                Expensive,
                schema(
                    vec![
                        ("path", text("output file path (.step or .stp)")),
                        ("schema", json!({ "type": "string", "enum": ["ap242", "ap214"], "description": "STEP application protocol schema, default \"ap242\"" })),
                        ("product_name", text("STEP PRODUCT entity identifier, default project title or \"nyx\"")),
                    ],
                    &["path"],
                ),
            ),
            cmd(
                "export_vtu",
                "Export mesh and solved fields to ParaView VTU",
                "Exports the native mixed P1 or P2 mesh (`Tri`, `Quad`, `Tet`, `Prism`, `Hex` and quadratic VTK types 22/23/28/24/26/25) to VTK XML UnstructuredGrid (`.vtu`) with `<CellData>` `domain` and `quality`, plus mapped scalar/vector `<PointData>` and `<CellData>` fields (splitting complex phasors into `_re`, `_im`, `_mag`) when `physics` is solved. Returns `{ path, bytes, points, cells, p2, compressed, fields }`.",
                Expensive,
                schema(
                    vec![
                        ("path", text("output file path (.vtu)")),
                        ("physics", text("solved physics code whose fields are mapped onto points and cells (optional)")),
                        ("solution", json!({ "type": "integer", "minimum": 1, "description": "1-based solution index within the physics result, default 1" })),
                        ("compressed", boolean("compress data arrays with vtkZLibDataCompressor, default true")),
                        ("p2", boolean("emit quadratic P2 VTK cells; defaults to true when curved or order >= 2, else false")),
                        ("include_quality", boolean("include CellData 'quality' (scaled Jacobian min), default true")),
                    ],
                    &["path"],
                ),
            ),
            cmd(
                "export_glb",
                "Export 3D model or mesh surface to binary glTF 2.0",
                "Exports evaluated 3D/2D geometry (`source: \"geometry\"`, default) or mixed mesh boundary surfaces (`source: \"mesh\"`, filtering `Void` regions) transformed from Nyx Z-up metres to glTF Y-up binary `.glb` with per-region PBR materials and named nodes. Returns `{ path, bytes, nodes, meshes, triangles }`.",
                Expensive,
                schema(
                    vec![
                        ("path", text("output file path (.glb)")),
                        ("source", json!({ "type": "string", "enum": ["geometry", "mesh"], "description": "surface source ('geometry' or 'mesh'), default \"geometry\"" })),
                        ("physics", text("physics code used when source = \"mesh\" (optional)")),
                        ("z_scale", json!({ "type": "number", "exclusiveMinimum": 0.0, "description": "positive vertical z exaggeration around z_mid, default 1.0" })),
                    ],
                    &["path"],
                ),
            ),
            cmd(
                "export_gds",
                "Export 2D layout or layer stack to binary GDSII",
                "Exports evaluated 2D regions or 3D `LayerStack` layers to binary GDSII (`.gds`). When solved 2D `topology_density` cell fields are available (for `physics` or the active physics), extracts closed iso-contour `BOUNDARY` polygons at `threshold` (default 0.5) on `(topology_layer, topology_datatype)` (default `[100, 0]`). Returns `{ path, bytes, dbu_m, cells, polygons, topology_contours }`.",
                Expensive,
                schema(
                    vec![
                        ("path", text("output file path (.gds)")),
                        ("lib_name", text("top GDSII library and structure name, default \"NYX\"")),
                        ("dbu_m", json!({ "type": "number", "exclusiveMinimum": 0.0, "description": "GDSII database unit in metres, default 1e-9" })),
                        ("physics", text("solved 2D physics code used to extract \"topology_density\" iso-contours (optional)")),
                        ("threshold", json!({ "type": "number", "exclusiveMinimum": 0.0, "exclusiveMaximum": 1.0, "description": "iso-contour threshold for topology_density, default 0.5" })),
                        ("topology_layer", json!({ "type": "integer", "minimum": 0, "maximum": 32767, "description": "GDSII layer number for extracted topology contours, default 100" })),
                        ("topology_datatype", json!({ "type": "integer", "minimum": 0, "maximum": 32767, "description": "GDSII datatype for extracted topology contours, default 0" })),
                    ],
                    &["path"],
                ),
            ),
            cmd(
                "vvuq_export",
                "Export canonical VVUQ provenance and error-budget report",
                "Writes an unsigned, canonical JSON VVUQ provenance and error-budget report (`vvuq_report.v1`) linking BLAKE3 digests of canonical project JSON, solver mesh, active/resolved materials, and linked/saved `results.h5` with build metadata, `SimplexMesh::check()` summary, per-physics `SolverDiagnostics`, `NumericalErrorBudget`, `Validated` state/tier, and active material warnings. Pass `export_h5: true` to also write a companion `results.h5` file beside the report when solved and none is linked yet.",
                Expensive,
                schema(
                    vec![
                        ("path", text("output JSON file path for the vvuq_report.v1 report")),
                        ("export_h5", boolean("also export a companion results.h5 file beside the report if solved and no results.h5 is linked yet, default false")),
                    ],
                    &["path"],
                ),
            ),
            cmd("results_file_info", "Describe an HDF5 results file", "The project title, the mesh size and for each physics the study, size, time, number of solutions, scalars, solver diagnostics and numerical error budget of a results file.", Read, schema(vec![("path", text("file path"))], &["path"])),
            cmd("open_results", "Open an HDF5 results file", "Makes the project of a results file the project, builds its mesh again (meshing is deterministic) and checks it is the stored mesh, then takes the stored results as the latest results, so every analysis, plot and export works on them as after a solve. Replaces the present project. Needs a build with HDF5 support. With `wait` false it starts a job (reading and meshing happen on it; the project is replaced when job_wait or poll_jobs applies it).", Edit, schema(vec![("path", text("file path, .h5")), ("wait", boolean("wait for it, default true"))], &["path"])),
            cmd("list_analyses", "List the analyses", "The analyses of results (polarization, capacitance_matrix, inductance_matrix, epr, hamiltonian, tls_participation, network, piezo_resonator, saw, uq_cqed, farfield, overlap_beam, thermo_optic, mode_volume, optomechanics, transmission_line, wall_loss, cavity_metrics, dissipation, thermoelastic_q, box_modes, chi2_overlap, eo_vpi, nrps), which solved physics each applies to and, per physics, whether its result is `stale`.", Read, schema(vec![], &[])),
            cmd("eme_sweep", "Run an analytical EME sweep", "Evaluates an analytical post-solve Eigenmode Expansion sweep (`length`, `periodicity`, or `modes`) on the cached `EmeData` of a solved `eme` study without re-solving 2D cross-section eigenmodes. `length` sweeps the propagation length of segment `segment`, `periodicity` sweeps `PeriodicSubgrid` `subgrid` repetitions in O(log N) Redheffer star products, and `modes` sweeps modal truncation counts across cached interface overlaps. Set `compute_peaks` (default `true`) to locate resonance extrema/peaks via quadratic Lagrange refinement, and `include_s_matrix: false` for compact power-only output. The reply carries `stale`, `age_s`, and `validated` of the result it was run on.", Read,
                schema(vec![
                    ("physics", phys()),
                    ("mode", json!({ "type": "string", "enum": ["length", "periodicity", "modes"], "description": "post-solve EME sweep kind: 'length', 'periodicity', or 'modes'" })),
                    ("segment", int("0-based EME segment index for mode = 'length', default 0")),
                    ("lengths", json!({ "type": "array", "items": { "type": "number", "minimum": 0.0 }, "minItems": 1, "description": "segment lengths in metres (>= 0) for mode = 'length'" })),
                    ("subgrid", int("0-based PeriodicSubgrid index for mode = 'periodicity', default 0")),
                    ("reps", json!({ "type": "array", "items": { "type": "integer", "minimum": 1 }, "minItems": 1, "description": "unit-cell repetition counts (>= 1) for mode = 'periodicity'" })),
                    ("mode_counts", json!({ "type": "array", "items": { "type": "integer", "minimum": 1 }, "minItems": 1, "description": "modal truncation counts (>= 1) per slice for mode = 'modes'" })),
                    ("compute_peaks", boolean("detect resonance peaks/dips via quadratic Lagrange refinement, default true")),
                    ("include_s_matrix", boolean("include full complex S-matrices at each sweep point (set false for compact output), default true")),
                ], &["mode"])),
            cmd("active_reflection", "Run a Floquet active-reflection scan", "Sweeps oblique Floquet scan angles `(theta_deg, phi_deg)` on the configured 3D `ems` unit-cell `driven` problem with `periodic` Bloch pairs and `diffraction_port`, returning `(0,0)` TE/TM active reflection coefficient `s00`, `active_reflection_mag`, `active_reflection_db`, `scan_vswr`, `scan_loss_db`, and normalized `scan_impedance_norm`.", Expensive,
                schema(vec![
                    ("physics", phys()),
                    ("theta_deg", json!({ "oneOf": [{ "type": "number" }, { "type": "array", "items": { "type": "number" }, "minItems": 1 }], "description": "polar scan angle(s) from broadside in degrees (e.g. [0, 15, 30, 45])" })),
                    ("phi_deg", json!({ "oneOf": [{ "type": "number" }, { "type": "array", "items": { "type": "number" }, "minItems": 1 }], "description": "azimuthal scan plane angle(s) in degrees (default [0])" })),
                    ("angles", json!({ "type": "array", "items": { "type": "array", "items": { "type": "number" }, "minItems": 2, "maxItems": 2 }, "minItems": 1, "description": "explicit [theta_deg, phi_deg] scan pairs (alternative to theta_deg x phi_deg)" })),
                    ("port", text("optional diffraction_port name when multiple Floquet ports exist")),
                ], &[])),
            cmd("stash_result", "Stash a solved result under a name", "Saves an in-memory snapshot of the latest solved result (and its problem spec) for `physics` under `name` so subsequent solves can overwrite `physics` (for example with another azimuthal order, wavevector, or backward effective-index target). Field reductions (`integrate`, `field_op`, `field`, `probe`, `line_cut`, `slice_grid`, `extremum`) can reference stashed slots via backtick-quoted targets `` `slot:field` `` / `` `slot:sol:field` `` (or `material(\"slot:eps_r\")` / `{\"physics\": slot, \"field\": ...}` handles), and `analyse` can pair stashed slots across `optomechanics`, `saw`, `chi2_overlap`, `eo_vpi`, and `nrps`.", Edit,
                schema(vec![("physics", phys()), ("name", text("slot name (1..64 ASCII alphanumeric, '_', or '-')"))], &["physics", "name"])),
            cmd("analyse", "Analyse a result", "Runs an analysis on the latest result of a physics: polarization, capacitance_matrix, inductance_matrix, epr, hamiltonian, tls_participation, network, jones, piezo_resonator, saw, uq_cqed, farfield, overlap_beam, thermo_optic, mode_volume, optomechanics, transmission_line, kinetic_inductance, wall_loss, cavity_metrics, dissipation, thermoelastic_q, box_modes, chi2_overlap, eo_vpi, nrps, fdtd_time_monitor, or fdtd_field_monitor. For `polarization`, degenerate eigenmodes on symmetric structures span an invariant subspace whose individual linear `psi_deg` angles (e.g. +-45 deg) reflect the solver's arbitrary basis choice (inspect `groups` for basis-independent metrics); for `axisymmetric_modes`, each row also carries `axisymmetric_class` (`pol`, `m`, `n_r`, `n_z`, `l_est`, `radial_e_fraction`, `azimuthal_fraction`) and normalized non-PML electric energy shares (`share in <region> N`). For `capacitance_matrix`, optional `params` perform ground projection or floating Schur elimination (`ground`, `eliminate: \"drop\" | \"floating_schur\"`), grounded/differential lumped qubit reduction (`qubits: [{ name, pads, E_J_Hz? }]`), resonator ZPF / dispersive coupling extraction (`resonators: [{ name, terminal, f_r_Hz, Z0_ohm?, resonator_type?, C_r_F? }]`, emitting Koch half-shift `chi_Hz` with `chi_convention: \"half_shift_chi\"` and full shift `chi_full_Hz = 2 * chi_Hz`), and matched-asymptotic finite-metal-thickness correction (`metal_thickness_m`, `edge_cutoff_m`). For `inductance_matrix`, extracts multi-terminal magnetostatic inductance `inductance_matrix_H`, and for `magnetodynamic` / `axisymmetric_magnetodynamic` results also returns frequency-dependent complex `impedance_matrix_Ohm` (`z_re`, `z_im`, `r_ac`, `r_dc`, `r_ac_over_r_dc`). For `epr` and `hamiltonian`, outputs include `f_cav_Hz`, `g_matrix_Hz`, `kappa_cav_Hz`, `t1_purcell_s`, and `chi_matrix_Hz` with `chi_convention: \"full_shift_2chi\"`, and `params` accept `sweep_port` (0-based index or port name), `squid_asymmetry`, `squid_flux_sweep`, and `ej_hz_sweep`. For `tls_participation`, interface thicknesses/permittivities/loss tangents auto-load from the material TOML `[interfaces.{ma,ms,sa}]`, `params` accept `trench_depth_m` (substrate over-etch depth in metres), `boundary_overrides`/`region_overrides`/`sa_zone_overrides`, and `distance_profile` (`{ origin | region | boundary, radii_m }`, where `origin` is `[x, y(, z)]`, `region` is a domain name/ID/array, and `boundary` is a boundary name/ID/array), and passing `electrostatic_physics` (e.g. `\"dfs\"`, with optional `port_terminals`, `modal_voltages`, `modal_freqs_hz`) evaluates hybrid quasi-electrostatic modal TLS participation and `T1_TLS_s` on the fine electrostatic mesh. For `network`, extracts damped companion-QEP modes, ROM-synthesized Z/Y/S matrices, Schur-complement Black-Box Quantization (`bbq_modes`), Taubin algebraic circle-fit resonator parameters (`s21_fit`), Wigner–Smith time-delay matrices (`wigner_smith`), Bode–Fano broadband matching bounds (`bode_fano`), Touchstone v1.1/v2.0 (`.sNp`, `touchstone_version`, `frequency_scale`, `z_ref_ohm`), mixed-mode balanced S-parameters (`mixed_mode`), IEEE Std 370 quality metrics (`quality: \"p370\"`), causal DC extrapolation (`include_dc`), and fixture `deembed` (`plane_shifts`, `2x_thru`, `1x_reflect`) from `CircuitRom`, `DrivenPortData`, or tabulated/Touchstone inputs (`freqs_hz` + `y_re`/`y_im` or `touchstone`/`s1p`/`s2p`, even without a prior FEM solve). For `jones`, extracts 2x2 Jones matrices and Faraday/Kerr rotation and ellipticity angles from `diffraction_port` driven solves (`tx_port`, `rx_port`, `m`, `n`). For `piezo_resonator`, extracts series/parallel resonance frequencies (`f_s_Hz`, `f_p_Hz`), IEEE coupling factors (`k_t2`, `k_eff2`), unwrapped phase-slope quality factors (`Q_s`, `Q_p`), and bounded 6-parameter mBVD equivalent circuit (`C_0`, `R_0`, `R_s`, `C_m`, `L_m`, `R_m`) from `DrivenPortData`. For `saw`, scores surface-acoustic-wave (SAW / SH-SAW) localization, computes open/short coupling `k2_saw` (`open_slot`/`short_slot`), and sweeps Bloch phase-advance dispersion (`bloch_sweep`) across stashed or inline open/short results. For `uq_cqed`, propagates fabrication and constitutive 1-sigma `uncertainties` (plus `seed`, `n_samples`, `electrostatic_physics` companion bounds) through zero-solve EPR/Hamiltonian/Capacitance/TLS post-processing while keeping ASME V&V 20 epistemic brackets strictly separated from aleatoric variances. For `farfield`, computes Stratton–Chu / equivalence far-field radiation patterns (and near/mid-zone fields at `radius_m`), directivity, gain, radiation efficiency (`use_port_power`), `realized_gain`, principal `cut` (`e_plane`, `h_plane`, `both`, `phi_cut_deg`), image `symmetry`, RCS, and closed-surface Poynting-flux radiation Q estimates (`Q_rad_flux`, `Q_rad_farfield`, `P_rad_flux_w`, `U_stored_j`) for 3D PEC-box cavities and driven PML results. For `overlap_beam`, evaluates pure electromagnetic Poynting flux (`planes` or `plane`, returning `p_inc_w`, `total_p_field_w`, and per-plane `{ name, p_field_w, fraction, area_m2, samples }`) and optional four-field Poynting coupling efficiency `eta` against `gaussian`, `thin_lens`, or `lp` `beam`/`beams` across 3D fields, `eme` results, 2D waveguide `modes` cross-sections (`axis: \"y\"` default), and 2D/3D `fdtd` DFT results (`mode: \"e_only\"` returns `null` for `p_field_w`); when `DrivenPortData` is present `p_inc_w` defaults to `1.0 W`. For `thermo_optic`, evaluates confinement factors `gamma`, dispersive group index `n_g` (alongside non-dispersive `n_g_waveguide`), effective thermo-optic slope `dn_eff_dT_per_k`, `delta_n_eff`, and `d_lambda_dT_pm_per_k` (auto-importing solved `dfs` temperature fields or taking `delta_t_k`). For `mode_volume`, computes effective mode volume `v_eff_m3` / `v_eff_lambda_n3` (3D/axisymmetric) or effective area `a_eff_m2` (2D), `localisation_fraction`, and per-domain `confinement_by_domain`. For `optomechanics`, evaluates photoelastic (`g_pe_hz`, plus indirect piezo-Pockels `electro_optic` contribution when piezoelectricity + `r^S_Ik` are present), moving-boundary (`g_mb_hz`, via anisotropic Schur complement), total vacuum optomechanical coupling (`g_0_hz`, `m_eff_kg = \\int \\rho |u|^2 dV / \\max |u|^2` normalized to peak displacement which also sets `x_zpf_m` and `g_0_hz`), and stimulated Brillouin scattering gain (`sbs_gain_w_inv_m_inv`) across shared or independent optical (`optical_physics`, `optical_slot`, `stokes_slot`) and mechanical (`mechanical_physics`, `mechanical_slot`) meshes, supporting 2D waveguides (FSBS/BSBS with signed $\\beta_s < 0$, $q = \\beta_p - \\beta_s = \\beta_p + |\\beta_s| \\approx 2\\beta$ exported as `q_expected_rad_per_m` and checked by `phase_matched`), 2D axisymmetric WGM disks/rings ($2\\pi r$ weighting, $m_p - m_s = M$, azimuthal `v_g` fallback for `sbs_gain_w_inv_m_inv`), and 3D swept/native/periodic Bloch cavities (`bloch_wavevector`, `kappa_opt_hz` for cooperativity $C_0$). Pass `scan_triple: true` (with `optical_slots`/`mechanical_slots`) to scan and rank phase- and frequency-matched `(pump, stokes, mechanical)` triples across stashed or active solves. Pointwise thermal fields (`temperature_field`, `opt_temperature_field`) and domain properties (`t_ref_k`, `dn_dt_per_k`, `c_temp_curve`, `viscosity_temp_curve`, `electro_optic`) auto-load from solved `dfs`/material specs; pass `propagation_length_m` (+ `pump_power_w`, `stokes_power_w`, `alpha_p_per_m`, `alpha_s_per_m`, `stokes_orders`, `propagation_steps`) to integrate 1D axial SBS envelope evolution. Every report emits a stable nullable schema (`frequency_matched`, `freq_detuning_hz`, `freq_detuning_over_linewidth` for triple-resonance checks, `q_expected_rad_per_m`, `sbs_gain_*`). Note that `optical_mode`, `stokes_mode`, and `mechanical_mode` are 1-based (`0` is rejected), while `optical_mode_index`, `stokes_mode_index`, and `mechanical_mode_index` are 0-based; pass `scan_modes: true` to scan all non-rigid mechanical modes (`> 1 kHz`). For `transmission_line`, computes per-unit-length `c_per_m`, `c0_per_m`, `l_per_m`, `v_phase_ki_m_s`, `l_k_per_m`, `l_tot_per_m`, `z0_ki_ohm`, `alpha_k`, characteristic impedance `z0_ohm`, effective permittivity `eps_eff`, and phase velocity `v_phase_m_s` from solved `dfs` capacitance (pass `vacuum_solve: true` to run the matched $\\varepsilon_r = 1$ vacuum solve automatically, or provide `c0_per_m` / `vacuum_result`). For `kinetic_inductance`, extracts kinetic inductance fraction `alpha_k`, `l_k_per_m`, and resonant frequency shifts relative to PEC references (`f_pec_hz`, `pec_result`, `length_sweep`). For `wall_loss`, integrates surface magnetic-field conductive wall losses `P_wall = 0.5 R_s \\int |H_t|^2 dS`, total power `p_total_w`, and conductor quality factor `q_c` on selected boundaries (with `r_s_ohm` and optional `boundaries`/`exclude_boundaries`/`solution`/`beta`). For `cavity_metrics`, evaluates SRF geometry factor `g_ohm`, `q0`, stored energies (`u_j`, `u_e_j`, `u_m_j`, `equipartition_err`, emitting `\"h_boundary_underresolved\"` warning when > 2%), optional seam losses via `seams` (`[{ name, boundary | point, g_seam_s_per_m | r_seam_ohm_m | r_s_ohm, width_m?, length_m? }]` -> `p_seam_w`, `q_wall`, `q_seam`, `q_total`, `y_seam_per_ohm_m`), cell-to-cell coupling `k_cc` (from `f_companion_hz`, `companion_slot`, or `passband_modes`), peak surface magnetic/electric fields `b_pk_t`/`e_pk_v_m`, `e_acc_v_m`, `v_acc_v`, `transit_time_factor`, `r_over_q_ohm` / `r_over_q_linac_ohm` / `r_over_q_circuit_ohm`, and `r_shunt_ohm` on `ems` cavity/eigenmode solves. For `dissipation`, evaluates structural/piezoelectric harmonic strain energy and material loss-angle dissipation `phi_eff`, `q_mech`, `p_loss_w`, and per-domain loss fractions on `sms` solves. For `thermoelastic_q`, solves the coupled harmonic heat-equation perturbation generated by an `sms` mechanical eigenmode's thermoelastic strain dilatation to extract the Zener / Lifshitz-Roukes quality factor `q_ted`, thermoelastic frequency shift `delta_f_over_f`, peak temperature rise `max_delta_t_k`, and energy-balance verification `energy_balance_rel_err` (`2D` plane stress/strain, `2D` axisymmetric, `2.5D` waveguide, and `3D`). For `box_modes`, evaluates exact zero-mesh analytical TE/TM cavity and package eigenmodes across arbitrary planar dielectric stacks (`a_m`, `b_m`, `layers` or `box_size_m`, `f_min_hz`, `f_max_hz`, `band_hz`, `wall_r_s_ohm`, `max_modes`) via pole-free $2\\times 2$ transmission-line propagation (`cutoff_fundamental_hz`, `band_collisions`, `band_clear`, `q_wall`, `q_diel`, `q_total`) without meshing or solving. For `chi2_overlap`, evaluates 2D-to-1D $\\chi^{(2)}$ SHG coupling (`d_eff_pm_per_v`, `eta_qpm_pct_per_w_cm2`, `qpm_period_ideal_m`, `gvm_fs_per_mm`, `bandwidth_fwhm_nm`, `shg_conversion_depleted`) between fundamental (`fundamental_slot`, `fundamental_mode` 1-based or `fundamental_solution` 0-based) and harmonic (`harmonic_slot`, `harmonic_mode` 1-based or `harmonic_solution` 0-based) modes. For `eo_vpi`, evaluates Pockels modulation efficiency (`v_pi_l_single_v_cm`, `v_pi_l_push_pull_v_cm`, `dn_eff_d_v_per_v`, peak-normalized `eo_overlap_gamma`, and textbook gap-normalized `eo_gap_overlap_gamma` when `gap_m` is passed) pairing optical `ems::modes` (`mode_slot`, `mode` 1-based or `mode_solution` 0-based) with DC `dfs::electrostatic` (`dc_slot`/`dc_physics`, `dc_solution` 0-based). For `nrps`, evaluates non-reciprocal phase shift (`delta_beta_rad_per_m`, `l_pi_m`, `l_pi_half_m`, `isolation_push_pull_db`, `insertion_loss_db`) pairing forward (`fwd_slot`) and backward (`bwd_slot`) magneto-optic waveguide modes. For `fdtd_time_monitor`, extracts recorded `FieldTimeMonitor` waveforms or evaluates arbitrary windowed source-normalized DFT spectra (`name`, `freqs_hz`, `normalize`, `start_time_s`, `end_time_s`, `window`); for `fdtd_field_monitor`, returns exact staggered Yee-grid point DFT spectra and stacked Prony resonances (`name?`). The reply carries `stale`, `age_s`, and `validated` of the result it was run on.", Read,
                schema(vec![("analysis", text("analysis id (list_analyses)")), ("physics", phys()), ("params", object("optional analysis parameters (capacitance_matrix: ground, eliminate, qubits, resonators, metal_thickness_m, edge_cutoff_m; hamiltonian: basis, fock_trunc, sweep_port, flux_sweep, squid_asymmetry, squid_flux_sweep, ej_hz_sweep; tls_participation: trench_depth_m, t_ma/t_ms/t_sa, distance_profile, tagged_layers, boundary_overrides, region_overrides, sa_zone_overrides, electrostatic_physics, port_terminals, modal_voltages, modal_freqs_hz; network: freqs_hz, y_re, y_im, touchstone, s1p, s2p, terminations_ohm, z_ref_ohm, active_ports, s21_ports, resonator_branch, touchstone_format, touchstone_version, frequency_scale, mixed_mode, quality, include_dc, deembed, wigner_smith, bode_fano; piezo_resonator: port, terminations, f_window_hz, z_ref_ohm, fix_r_s_ohm; saw: open_slot, short_slot, bloch_sweep, surface, polarization, skin_depth_m, wavevector, period_m, min_freq_hz, open_mode_index, short_mode_index; uq_cqed: seed, n_samples, basis, uncertainties, electrostatic_physics, qubits, resonators, metal_thickness_m; farfield: surface, radius_m, box, symmetry, use_port_power, cut, phi_cut_deg, theta_deg, phi_deg, solution; overlap_beam: plane {name, axis, position, lo, hi, n, h, normal_sign}, planes [{name, axis, position, lo, hi, n, h, normal_sign}], beam/beams {kind, waist_m, na, focus, direction, polarization, l, m, core_radius_m, n_core, n_clad}, p_inc_w, mode, solution; thermo_optic: solution, n_g, delta_t_k, t_ref_k, temperature_field, delta_t_field, wavelength_m; mode_volume: solution, regions, excluded_domains, wavelength_m; optomechanics: optical_physics, mechanical_physics, optical_slot, optical_slots, stokes_slot, mechanical_slot, mechanical_slots, scan_triple, optical_results, mechanical_results, max_detuning_over_linewidth, max_rel_detuning, max_candidates, require_stokes_downshift, skip_rigid_body, only_phase_matched, allow_same_mode, optical_mode (1-based) or optical_mode_index (0-based), stokes_mode (1-based) or stokes_mode_index (0-based), mechanical_mode (1-based) or mechanical_mode_index (0-based), scan_modes, length_m, optical_freq_hz, stokes_freq_hz, v_g_opt, scattering, axisymmetric, wavevector, bloch_wavevector, optical_azimuthal_order, stokes_azimuthal_order, mechanical_azimuthal_order, check_phase_matching, average_photoelastic_axisym, q_mech, kappa_opt_hz, temperature_k, temperature_field, opt_temperature_field, propagation_length_m, pump_power_w, stokes_power_w, alpha_p_per_m, alpha_s_per_m, stokes_orders, propagation_steps, domain_materials, core_domains, interface_boundaries, m_eff_normalization, acoustic_q; transmission_line: vacuum_solve, c0_per_m, vacuum_result, length_m, dv_v, voltage_v, terminal, terminal_index, mode, terminal_a, terminal_b; wall_loss: r_s_ohm, boundaries, exclude_boundaries, solution, beta, freq_hz; cavity_metrics: r_s_ohm, boundaries, exclude_boundaries, seams, f_companion_hz, companion_slot, companion_solution, passband_modes, solution, b0_axis, azimuthal_order, axisymmetric, length_m, cell_count, v_acc_v, z_range, beam_origin, beta; dissipation: phi, loss_angle, loss_angles, domains, e_pa, nu, temperature_k, freq_hz, f0_n, axisymmetric, plane, thickness_m, inactive, solution; thermoelastic_q: solution, mode, temperature_k, freq_hz, plane, thickness_m, axisymmetric, waveguide, azimuthal_order, wavevector, isothermal_boundaries, domains, inactive, k, rho, cp, alpha, e_pa, nu, c6; box_modes: a_m, b_m, layers [{ thickness_m, eps_r, mu_r, tan_delta }], box_size_m, f_min_hz, f_max_hz, band_hz, wall_r_s_ohm, max_modes; chi2_overlap: fundamental_slot, fundamental_physics, fundamental_mode, harmonic_slot, harmonic_physics, harmonic_mode, freq_1_hz, freq_2_hz, qpm_period_m, qpm_order, qpm_duty_cycle, length_m, pump_power_w; eo_vpi: mode_slot, optical_physics, mode, dc_slot, dc_physics, dc_solution, freq_hz, voltage_v, gap_m, length_m; nrps: fwd_slot, fwd_physics, fwd_mode, bwd_slot, bwd_physics, bwd_mode, freq_hz, length_m, excess_loss_db; epr options)"))], &["analysis", "physics"])),
            cmd("figure", "Draw geometry, mesh, or result fields", "Renders a 2D or 3D figure of solved fields (`source: \"result\"`, default), the discretised mesh (`source: \"mesh\"`), or the evaluated CAD/B-rep geometry (`source: \"geometry\"`), written to `path` (.svg or .png) or rendered in-memory as a compact inline PNG (`path` omitted, `inline: true` by default; capped at 1 MP, <= 128 KiB, max 2 per call) alongside a compact spatial JSON manifest. Pre-solve `geometry` and `mesh` views default to `kind: \"quad\"` (2x2 Front XZ, Right YZ, Top XY, and Iso views in 3D, or cross-section in 2D) and support `overlay` (`\"regions\"`, `\"bcs\"`, `\"ports\"`, `\"pml\"`, plus mesh-only pre-solve heatmaps `\"quality\"`, `\"lambda_per_h\"`, `\"curved_jacobian\"`), `focus` (`\"all\"`, `\"lint\"`, `\"worst_cells\"` on meshes, region/boundary/feature name, or `{ target?, bounds? }`), and `z_scale` exaggeration. Result views default to `kind: \"gallery\"`, with 2D kinds (`gallery`, `components`) aligning each mode's phase and 3D kinds (`slice3d`, `cutaway3d`, `isosurface3d`, `mesh3d`, `quad`) evaluating `expr` (e.g. `re(Ex)`, `abs2(E)`) directly on un-averaged 8-subtet P2 `CellFields` with optional `camera`, `show_edges`, and zero-copy Bloch unit-cell tiling (`repeat_periodic` with `exp(-i m periodic_phase)` applied before `expr`).", Read,
                schema(vec![
                    ("source", json!({ "type": "string", "enum": ["result", "mesh", "geometry"], "description": "what to draw: \"result\" (default, solved fields of `physics`), \"mesh\" (pre-solve 2D/3D discretisation), or \"geometry\" (pre-solve evaluated CAD/B-rep)" })),
                    ("physics", json!({ "type": "string", "enum": ids, "description": "three-letter physics code (required when `source` is \"result\"; optional for \"mesh\" or \"geometry\" to scope mesh and BC/port overlays)" })),
                    ("path", text("optional output location ending in .svg or .png; omit for in-memory inline PNG rendering with zero disk writes")),
                    ("kind", json!({ "type": "string", "enum": ["gallery", "components", "slice3d", "cutaway3d", "isosurface3d", "mesh3d", "quad"], "description": "figure layout: gallery (default for source=\"result\"), quad (2x2 Front XZ / Right YZ / Top XY / Iso views, default for source=\"geometry\" or \"mesh\"), components, slice3d (3D planar slice), cutaway3d (3D clipped cutaway), isosurface3d (3D translucent marching-tets isosurfaces), or mesh3d (3D region/element surface view)" })),
                    ("overlay", json!({ "type": "string", "enum": ["regions", "bcs", "ports", "pml", "quality", "lambda_per_h", "curved_jacobian"], "description": "semantic or pre-solve heatmap coloring mode: \"regions\" (default), \"bcs\" (boundary conditions), \"ports\" (wave/lumped/diffraction ports), \"pml\" (absorbing layers), or mesh-only heatmaps \"quality\" (scaled Jacobian), \"lambda_per_h\" (cells per wavelength), and \"curved_jacobian\" (curved P2 Bernstein scaled Jacobian)" })),
                    ("focus", json!({ "oneOf": [{ "type": "string" }, { "type": "object", "properties": { "target": { "type": "string", "description": "\"lint\", \"worst_cells\" (with source=\"mesh\"), or region, boundary, or feature name to frame" }, "bounds": { "type": "array", "items": { "type": "number" }, "minItems": 6, "maxItems": 6, "description": "explicit [xmin, xmax, ymin, ymax, zmin, zmax] bounds in metres" } } }], "description": "optional framing target: \"all\", \"lint\" (frames lint findings with markers), \"worst_cells\" (frames lowest-quality cells with markers on `source: \"mesh\"`), a region/boundary/feature name to zoom onto, or { target?, bounds?: [xmin, xmax, ymin, ymax, zmin, zmax] } in metres" })),
                    ("z_scale", number("optional positive vertical (z) visual exaggeration factor around z-midpoint for thin-film geometries (default 1.0)")),
                    ("inline", boolean("attach an inline PNG image to the engine side-channel (capped at 1 MP, <= 128 KiB, max 2 per call); defaults to true when `path` is omitted, false when `path` is given")),
                    ("modes", json!({ "type": "array", "items": { "type": "integer", "minimum": 1 }, "description": "the modes to draw, numbered from 1; default the first max_modes" })),
                    ("max_modes", json!({ "type": "integer", "minimum": 1, "description": "how many modes when `modes` is not given, default 12" })),
                    ("columns", json!({ "type": "integer", "minimum": 1, "maximum": 8, "description": "panels per row of a gallery, default 4" })),
                    ("cmap", json!({ "type": "string", "enum": ["inferno", "viridis", "cividis", "coolwarm"], "description": "colour map: inferno (default for unsigned magnitudes), viridis, cividis, coolwarm (default symmetric map for signed 3D formulas)" })),
                    ("warp", json!({ "type": "number", "minimum": 0, "description": "largest motion of the deformed shape as a fraction of the window width; default 0.05 for a displacement (vector field `u`) and 0 for any other field; 0 draws the undeformed section" })),
                    ("arrows", boolean("arrows of the in-plane motion, default true")),
                    ("window", json!({ "type": "array", "items": { "type": "number" }, "description": "[x0, x1, z0, z1] in metres; default the extent of the modes" })),
                    ("at", json!({ "type": "number", "description": "the y of the plane a 3D mesh is cut on (or slice3d axis offset), in metres; default its first plane or midpoint" })),
                    ("core", json!({ "type": "array", "items": { "type": "integer" }, "description": "domain numbers that carry the mode (the guide, not the substrate): the phase and the scale are taken over them; default all" })),
                    ("family", text("the vector field to draw, by its prefix (u, E); default the first")),
                    ("expr", text("3D scalar formula string evaluated per-cell without vertex averaging, e.g. \"re(Ex)\", \"abs2(E)\", \"im(Hz)\"; default |u| or |E|")),
                    ("plane", json!({ "oneOf": [{ "type": "string", "enum": ["x", "y", "z"] }, { "type": "object" }], "description": "slice plane for slice3d: \"x\"/\"y\"/\"z\", { \"axis\": \"x\"|\"y\"|\"z\", \"at\": metres }, or { \"origin\": [x, y, z], \"normal\": [nx, ny, nz] }" })),
                    ("clip", json!({ "oneOf": [{ "type": "object" }, { "type": "array", "items": { "type": ["number", "null"] }, "minItems": 6, "maxItems": 6 }], "description": "3D cutaway clip bounds in metres: { xmin, xmax, ymin, ymax, zmin, zmax } (or x/y/z [min, max] pairs) or [xmin, xmax, ymin, ymax, zmin, zmax]" })),
                    ("isosurfaces", json!({ "type": "array", "items": { "type": "number" }, "description": "threshold levels for isosurface3d (default [0.25, 0.6] of peak, or [-0.6, -0.25, 0.25, 0.6] on signed formulas)" })),
                    ("repeat_periodic", json!({ "type": "integer", "minimum": 1, "description": "number of unit-cell copies to tile along periodic_shift with Bloch phase exp(-i m periodic_phase) applied before expr, default 1" })),
                    ("periodic_shift", json!({ "type": "array", "items": { "type": "number" }, "minItems": 3, "maxItems": 3, "description": "explicit [dx, dy, dz] lattice translation in metres for repeat_periodic; auto-detected from periodic faces or y-extent when omitted" })),
                    ("periodic_phase", number("explicit Bloch phase advance per period in radians for repeat_periodic; auto-detected from result scalars or periodic BC when omitted")),
                    ("show_edges", json!({ "oneOf": [{ "type": "string", "enum": ["none", "regions", "mesh"] }, { "type": "boolean" }], "description": "3D wireframe overlay: \"regions\" (default for field views), \"mesh\" (default for mesh3d, or true) or \"none\" (or false)" })),
                    ("camera", json!({ "oneOf": [{ "type": "object", "properties": { "azimuth_deg": { "type": "number" }, "elevation_deg": { "type": "number" }, "azimuth": { "type": "number" }, "elevation": { "type": "number" } } }, { "type": "array", "items": { "type": "number" }, "minItems": 2, "maxItems": 2 }], "description": "3D orthographic camera angles in degrees: { azimuth_deg, elevation_deg } or [azimuth_deg, elevation_deg]" })),
                    ("panel_width", json!({ "type": "number", "description": "width of a panel in drawing units, default 250" })),
                    ("scale", json!({ "type": "number", "description": "pixels per drawing unit of a PNG, default 2" }))], &[])),
            cmd("circuit_quantize", "Quantize a superconducting circuit", "Quantizes a lumped-element or 3D-FEM-bridged (`from_fem`) superconducting circuit via 3-stage unimodular LLL-reduced transform, Harmonic/SincDvr/PO-DVR/Charge spectral bases, Dense / matrix-free LOBPCG or Jacobi-Davidson, or Hierarchical Diagonalization, returning transition frequencies, anharmonicities, full-shift cross-Kerr `chi_matrix_hz` (`chi_convention: \"full_shift_2chi\"`), Unitary Lowdin effective Hamiltonian `h_eff`, and a session handle. Unlabeled modes whose excitations are absent from the computed `n_evals` eigenstates return `null` with warnings.", Expensive,
                schema(circuit_spec_props(true), &[])),
            cmd("circuit_sweep", "Sweep parameters of a superconducting circuit", "Runs a deterministic 1D or 2D parameter sweep over flux_phi0, offset_charge, ej_hz, c_f, or l_h (and optional analytic Hellmann-Feynman/SOS derivatives) on the heavy job lane from either a circuit_quantize handle or an inline circuit specification.", Expensive, {
                let mut props = vec![
                    ("axis_a", circuit_sweep_axis_schema("primary sweep axis")),
                    ("axis_b", circuit_sweep_axis_schema("optional secondary sweep axis for 2D grid sweeps")),
                    ("handle", text("existing circuit_quantize handle to sweep (alternative to inline branches)")),
                    ("with_derivative", boolean("compute analytic Hellmann-Feynman and SOS 2nd derivatives along axis_a, default false")),
                    ("wait", boolean("block until sweep completes (default true); when false, returns { job }")),
                ];
                props.extend(circuit_spec_props(false));
                schema(props, &["axis_a"])
            }),
            cmd("circuit_inspect", "Inspect a quantized circuit handle", "Queries full eigenenergies, labeled transitions, Lowdin h_eff, basis/truncation diagnostics, operator matrix elements (charge, flux, cos_phi, sin_phi), analytic Hellmann-Feynman/SOS derivatives, dressed-state T1/Tphi/T2 coherence, two-qubit Makhlin/Cartan Weyl-chamber gate invariants, Kato-Temple certified two-sided spectral bounds, Cederbaum-Schirmer-Meyer multi-block unitary block diagonalization, Shirley-Sambe-Breuer-Holthaus Floquet & MIST analysis, Bode-Fano broadband matching / Herglotz sum rules, Anderson KYP passive multi-port synthesis, Chebyshev matrix-free time evolution, Krotov optimal quantum control & Lie controllability, Yurke-Denker open-system Liouvillian & Gardiner-Collett scattering, 1-loop Callan-Coleman/Kramers instanton tunneling rates, or Deprit Lie-transform normal forms on a solved circuit handle.", Read,
                schema(vec![
                    ("handle", text("handle returned by circuit_quantize")),
                    ("query", json!({ "type": "string", "enum": ["levels", "effective_hamiltonian", "basis", "matrix_element", "derivative", "coherence", "gate_invariants", "spectral_bounds", "block_diagonalize", "floquet", "bode_fano", "kyp_synthesis", "time_evolve", "krotov_optimize", "open_system", "instanton", "deprit_normal_form"], "description": "inspection query kind" })),
                    ("operator", json!({ "type": "string", "enum": ["charge", "flux", "cos_phi", "sin_phi"], "description": "operator for matrix_element query" })),
                    ("mode", int("0-based transformed mode index for matrix_element")),
                    ("junction", text("junction branch name for cos_phi / sin_phi matrix_element")),
                    ("n_states", int("number of lowest eigenstates included in matrix_element")),
                    ("param_kind", json!({ "type": "string", "enum": ["flux_phi0", "ej_hz", "offset_charge"], "description": "parameter category for derivative query" })),
                    ("param_key", text("loop, junction branch, or node key for derivative query")),
                    ("noise_params", object("noise channel parameters for coherence query (state_i, state_j, temperature_k, q_cap, tan_delta_cap, tls_interfaces, q_ind, delta_bcs_ev, x_qp, purcell_ports, flux_line_m_h, charge_line_c_f, line_z0_ohm, a_flux_phi0, a_charge_2e, a_ic_rel, shot_noise_chi_hz, shot_noise_kappa_hz, shot_noise_f_cav_hz)")),
                    ("tls_slot", text("optional electrostatic/EM slot or physics name containing electric field for 3D FEM TLS participations")),
                    ("em_slot", text("optional EM slot or physics name containing passive CircuitRom for Purcell admittance, bode_fano, or kyp_synthesis")),
                    ("gate_time_s", number("optional gate duration in seconds for gate_invariants query (auto-selected from h_eff coupling if omitted)")),
                    ("gate_time_ns", number("optional gate duration in nanoseconds for gate_invariants query")),
                    ("max_levels", int("maximum number of lowest levels to certify in spectral_bounds query")),
                    ("blocks", json!({ "type": "array", "description": "manifold block definitions for block_diagonalize query: [{ label, bare_labels }]" })),
                    ("floquet_params", object("Floquet/MIST parameters (drive_freq_hz, drive_amplitudes_hz, drive_phase_rad, operator, mode, junction, n_harmonics, n_states, tracked_states, ramp_rate_hz_per_s)")),
                    ("bode_fano_params", object("Bode-Fano broadband limit and Herglotz check parameters (port_index, center_freq_hz, bandwidth_hz, matching_order_n, load_r_ohm, load_c_f, load_l_series_h, target_reflection_db, qubit_freq_hz, jpa_target_gain_db)")),
                    ("g_gyr_r", json!({ "type": "array", "description": "optional skew-symmetric reduced-basis gyrator conductance matrix G_gyr in Siemens for kyp_synthesis" })),
                    ("time_evolve_params", object("Chebyshev time evolution parameters (duration_s, initial_dressed_amplitudes, initial_state, n_sample_steps)")),
                    ("krotov_params", object("Krotov optimal control parameters (duration_s, n_steps, max_iters, step_penalty, target_fidelity, initial_state, target_state, n_states, control_modes, target_gate_matrix)")),
                    ("open_system_params", object("Yurke-Denker open-system Liouvillian parameters (n_states, temp_k, port_re_y_s, coupling_hz, secular, duration_s, n_time_points, initial_state, operator, mode, junction, probe_freqs_hz, kappa_in_hz, kappa_out_hz, kappa_int_hz)")),
                    ("instanton_params", object("1-loop Callan-Coleman & Kramers instanton parameters (mode_index, temperature_k, damping_rad_s, n_fluc_grid)")),
                    ("deprit_params", object("Deprit Lie-transform normal form parameters (lie_order, include_sextic, resonance_tol)")),
                ], &["handle", "query"])),
            cmd("circuit_export", "Export quantized circuit results", "Writes full quantized circuit report, spectrum table, and effective Hamiltonian to JSON or CSV.", Expensive,
                schema(vec![
                    ("handle", text("handle returned by circuit_quantize")),
                    ("path", text("output path (.json or .csv)")),
                    ("format", json!({ "type": "string", "enum": ["json", "csv"], "description": "export format (inferred from path extension if omitted)" }))
                ], &["handle", "path"])),
            cmd("macromodel_export", "Export passive SPICE/Verilog-A macromodel", "Fits a passive causal rational scattering macromodel via Relaxed Vector Fitting (e^{+j*omega*t}) with Hamiltonian passivity certification and KYP/Youla factorization on a solved CircuitRom or DrivenPortData result, and writes a SPICE3 `.subckt` and/or Verilog-A `.va` netlist.", Expensive,
                schema(vec![
                    ("path", text("output path (.sp/.cir for SPICE3 subcircuit or .va for Verilog-A; with format='both', writes <path> and sibling .va)")),
                    ("physics", phys()),
                    ("format", json!({ "type": "string", "enum": ["spice", "verilog_a", "both"], "description": "netlist format (inferred from .va extension if omitted, else spice; 'both' writes SPICE and sibling .va)" })),
                    ("order", int("target Vector Fitting pole order (automatically bounded by frequency sample count, default 8)")),
                    ("enforce_passivity", boolean("enforce global Hamiltonian passivity sigma_max(S) <= 1 + 1e-9 and KYP certification (default true)")),
                    ("enforce_reciprocal", boolean("enforce reciprocal symmetry S = S^T (auto-detected from S when omitted)")),
                    ("model_name", text("subcircuit or Verilog-A module name (default nyx_macromodel)")),
                    ("network_params", object("optional network analysis parameters forwarded to network evaluation (e.g. freqs_hz, terminations_ohm)"))
                ], &["path"])),
            cmd("pce_surrogate", "Fit sparse PCE surrogate and Sobol indices", "Fits an orthonormal Legendre/Hermite Polynomial Chaos Expansion surrogate on QMC sweep samples or inline data, returning analytic Sobol sensitivity indices (sobol_first, sobol_total), moments, and isolated LOO error interval while enforcing Blatman-Sudret Q^2_LOO >= 0.99 when strict_guard is enabled.", Read,
                schema(vec![
                    ("sweep", int("completed QMC sweep id from sweep_run (provides marginals and samples)")),
                    ("quantity", text("output scalar quantity key from sweep_table numbers or metrics (e.g. 'eigenvalue[0].re' or 'ems.eigenvalue[0].re')")),
                    ("wait_s", number("seconds to wait if the sweep is still running (default 300)")),
                    ("parameters", json!({ "type": "array", "description": "inline marginal definitions [{name, dist: {kind: 'uniform'|'normal', min/max or mean/sigma}}]" })),
                    ("samples", json!({ "type": "array", "description": "inline N x D sample matrix matching parameters when not using a sweep" })),
                    ("values", json!({ "type": "array", "description": "inline length-N scalar response vector matching samples" })),
                    ("max_degree", int("maximum sparse hyperbolic PCE polynomial degree <= 16 (default 6)")),
                    ("q_norm", number("hyperbolic truncation exponent q in (0, 1] (default 1.0)")),
                    ("min_q2_loo", number("Blatman-Sudret leave-one-out Q^2 threshold below which strict_guard refuses certification (default 0.99)")),
                    ("strict_guard", boolean("refuse surrogate certification when Q^2_LOO < min_q2_loo and isolate error as epistemic (default true)")),
                    ("qoi_name", text("output quantity label recorded in UqQuantity (defaults to quantity or 'qoi')")),
                    ("unit", text("physical unit label for the surrogate output"))
                ], &[])),
            cmd("store_save", "Save into a workspace", "Binds the project to a workflow folder (`<workspace>/workflows/<slug>`, created or reused when `workflow` is given) or stores a new version of it. Later solves are recorded in `runs.jsonl`.", Expensive,
                schema(vec![("workspace", text("workspace folder, needed the first time")), ("workflow", text("optional workflow title/slug to reuse or create inside the workspace"))], &[])),
            cmd("store_open", "Open a workflow", "Opens a workflow folder and makes its experiment the project.", Edit, schema(vec![("folder", text("workflow folder")), ("experiment", text("experiment id, default the first"))], &["folder"])),
            cmd("store_runs", "Run table", "The runs of the bound experiment: status, time, params and metrics.", Read, schema(vec![], &[])),
        ];
        for d in gd::all() {
            let mut s = gd::schema(&d);
            if d.kind == "Tag" {
                if let Some(p) = s.get_mut("properties").and_then(Value::as_object_mut) {
                    p.insert(
                        "name".into(),
                        json!({
                            "type": "string",
                            "title": "the tag",
                            "description": "the boundary group tag name delivered to Op::Tag (or pass `tag`)"
                        }),
                    );
                    p.insert("tag".into(), text("alias for `name`: the boundary group tag name"));
                    p.insert(
                        "feature_name".into(),
                        text("optional name for the Tag feature in the feature list; default `tag1`, `tag2`, ..."),
                    );
                }
                s["required"] = json!(["sel"]);
            } else if let Some(p) = s.get_mut("properties").and_then(Value::as_object_mut) {
                p.insert("name".into(), text("a name for the feature; default the kind and a number (`rect1`)"));
            }
            c.push(cmd(
                &gd::tool_name(d.kind),
                d.title,
                &format!("{} [{}; dimensions {:?}]", d.doc, d.group.name(), d.dims),
                Edit,
                s,
            ));
        }
        c
    }

    // --------------------------------------------------------------------------------------------------------------------- dispatch

    /// Runs the command `name` with JSON arguments and returns its JSON reply.
    pub fn call(&mut self, name: &str, args: &Value) -> R {
        let mut a = args_obj(args)?.clone();
        if !self.path_roots.is_empty() {
            crate::path_guard::confine_args(&self.path_roots, name, &mut a)?;
        }
        let args = &Value::Object(a.clone());
        if let Some(kind) = geom_kind(name) {
            let mut fields = a.clone();
            if kind == "Tag" {
                let raw_name = match fields.remove("name") {
                    None | Some(Value::Null) => None,
                    Some(Value::String(s)) => Some(s),
                    _ => return Err(Error::invalid("`name` must be text")),
                };
                let raw_tag = match fields.remove("tag") {
                    None | Some(Value::Null) => None,
                    Some(Value::String(s)) => Some(s),
                    _ => return Err(Error::invalid("`tag` must be text")),
                };
                let raw_feat = match fields.remove("feature_name") {
                    None | Some(Value::Null) => None,
                    Some(Value::String(s)) => Some(s),
                    _ => return Err(Error::invalid("`feature_name` must be text")),
                };
                let (op_tag_name, feat_name) = match (raw_name, raw_tag, raw_feat) {
                    (Some(n), None, feat) => (Some(n), feat),
                    (None, Some(t), feat) => (Some(t), feat),
                    (Some(n), Some(t), None) => {
                        if n == t {
                            (Some(t), None)
                        } else {
                            (Some(t), Some(n))
                        }
                    }
                    (Some(n), Some(t), Some(f)) => {
                        if n == t {
                            (Some(t), Some(f))
                        } else {
                            return Err(Error::invalid(
                                "`add_tag`: pass `name` (or `tag`) for the tag name and `feature_name` for the feature name, not conflicting `name` and `tag`",
                            ));
                        }
                    }
                    (None, None, feat) => (None, feat),
                };
                if let Some(ref t) = op_tag_name {
                    fields.insert("name".into(), Value::String(t.clone()));
                }
                let n = geometry::add_feature(
                    &mut self.project.geometry,
                    kind,
                    feat_name.as_deref(),
                    &Value::Object(fields),
                )?;
                return Ok(json!({
                    "name": n,
                    "tag": op_tag_name,
                    "features": self.project.geometry.features.len()
                }));
            }
            let given = fields.remove("name");
            let n = geometry::add_feature(
                &mut self.project.geometry,
                kind,
                given.as_ref().and_then(Value::as_str),
                &Value::Object(fields),
            )?;
            return Ok(json!({ "name": n, "features": self.project.geometry.features.len() }));
        }
        match name {
            "list_commands" => Ok(json!(self.catalog().iter().map(|c| json!({ "name": c.name, "title": c.title, "access": c.access })).collect::<Vec<_>>())),
            "project_new" => {
                let dim = args.get("dim").and_then(Value::as_u64).unwrap_or(2);
                if dim != 2 && dim != 3 {
                    return Err(Error::invalid("`dim` is 2 or 3"));
                }
                let ephemeral = match args.get("ephemeral") {
                    None | Some(Value::Null) => false,
                    Some(Value::Bool(b)) => *b,
                    _ => return Err(Error::invalid("`ephemeral` must be true or false")),
                };
                let mut p = Project::new(opt_str(args, "title").unwrap_or("Untitled"), dim as u8);
                p.ephemeral = ephemeral;
                if let Some(h) = args.get("h").and_then(Value::as_f64) {
                    p.mesh.h = h;
                }
                self.set_project(p);
                ok()
            }
            "project_info" => Ok(self.info()),
            "project_json" => Ok(json!({ "json": self.project.to_json() })),
            "project_script" => {
                let e = crate::scriptout::export(&self.project)?;
                Ok(json!({ "script": e.script, "form": e.form, "commands": e.commands }))
            }
            "project_load" => self.load(Project::from_json(get_str(args, "json")?)?),
            "project_open" => {
                let path = get_str(args, "path")?;
                let t = std::fs::read_to_string(path).map_err(|e| Error::invalid(format!("{path}: {e}")))?;
                self.load(Project::from_json(&t)?)
            }
            "project_save" => {
                let path = get_str(args, "path")?;
                std::fs::write(path, self.project.to_json()).map_err(|e| Error::invalid(format!("{path}: {e}")))?;
                ok()
            }
            "list_operations" => Ok(json!(gd::all().iter().map(|d| json!({
                "kind": d.kind, "tool": gd::tool_name(d.kind), "title": d.title, "doc": d.doc, "group": d.group.name(), "dims": d.dims,
                "fields": d.fields.iter().map(|f| json!({ "name": f.name, "type": format!("{:?}", f.ty), "required": f.required, "default": f.default, "doc": f.doc })).collect::<Vec<_>>(),
            })).collect::<Vec<_>>())),
            "list_features" => Ok(geometry::describe(&self.project.geometry)),
            "set_geometry" => {
                let g: geom::model::FeatureList = serde_json::from_value(args.get("geometry").cloned().unwrap_or(Value::Null))
                    .map_err(|e| Error::invalid(format!("`geometry` is not a feature list: {e}")))?;
                geometry::set_all(&mut self.project.geometry, g)?;
                ok()
            }
            "set_problem" => {
                let id = get_str(args, "physics")?.to_string();
                let mut problem_val = args.get("problem").cloned().unwrap_or(Value::Null);
                if let Some(obj) = problem_val.as_object_mut() {
                    if let Some(ov) = obj.get("order") {
                        if ov.as_str() == Some("auto") {
                            obj.insert("order".into(), json!(2));
                            obj.insert("auto_order".into(), json!(true));
                        } else if ov.is_string() || ov.is_boolean() {
                            let _ = parse_order_arg(ov)?;
                        }
                    }
                    if let Some(tv) = obj.get("target_error") {
                        let _ = parse_target_error_arg(tv)?;
                    }
                }
                let spec: ProblemSpec = serde_json::from_value(problem_val)
                    .map_err(|e| Error::invalid(format!("`problem` is not a problem: {e}")))?;
                self.set_problem_typed(&id, spec)?;
                ok()
            }
            "update_feature" => {
                let target_name = get_str(args, "name")?;
                let mut fields_val = args.get("fields").cloned().unwrap_or(Value::Null);
                let is_tag = self
                    .project
                    .geometry
                    .features
                    .iter()
                    .any(|f| f.name == target_name && matches!(f.op, geom::model::Op::Tag { .. }));
                if is_tag {
                    if let Some(obj) = fields_val.as_object_mut() {
                        if let Some(tag_v) = obj.remove("tag") {
                            obj.entry("name".to_string()).or_insert(tag_v);
                        }
                    }
                }
                geometry::update_feature(&mut self.project.geometry, target_name, &fields_val)?;
                self.sync_absorbing_bcs_after_geometry_update()?;
                ok()
            }
            "remove_feature" => {
                geometry::remove_feature(&mut self.project.geometry, get_str(args, "name")?)?;
                self.sync_absorbing_bcs_after_geometry_update()?;
                ok()
            }
            "rename_feature" => {
                geometry::rename_feature(&mut self.project.geometry, get_str(args, "name")?, get_str(args, "new_name")?)?;
                ok()
            }
            "suppress_feature" => {
                geometry::suppress_feature(&mut self.project.geometry, get_str(args, "name")?, opt_bool(args, "suppressed", true))?;
                self.sync_absorbing_bcs_after_geometry_update()?;
                ok()
            }
            "tag_feature" => {
                geometry::tag_feature(&mut self.project.geometry, get_str(args, "name")?, get_str(args, "tag")?, opt_bool(args, "remove", false))?;
                ok()
            }
            "set_param" => {
                geometry::set_param(&mut self.project.geometry, get_str(args, "name")?, args.get("value").unwrap_or(&Value::Null))?;
                self.sync_absorbing_bcs_after_geometry_update()?;
                ok()
            }
            "remove_param" => {
                geometry::remove_param(&mut self.project.geometry, get_str(args, "name")?)?;
                self.sync_absorbing_bcs_after_geometry_update()?;
                ok()
            }
            "place_on" => {
                let target = args
                    .get("target")
                    .filter(|v| !v.is_null())
                    .ok_or_else(|| Error::invalid("`target` is required"))?;
                let on = args
                    .get("on")
                    .filter(|v| !v.is_null())
                    .ok_or_else(|| Error::invalid("`on` is required"))?;
                geometry::place_on_with_assets(
                    &mut self.project.geometry,
                    &self.project.plc_assets,
                    target,
                    on,
                    opt_str(args, "face"),
                    args.get("clearance"),
                    args.get("align"),
                    opt_str(args, "name"),
                )
            }
            "align" => {
                let target = args
                    .get("target")
                    .filter(|v| !v.is_null())
                    .ok_or_else(|| Error::invalid("`target` is required"))?;
                let to = args
                    .get("to")
                    .filter(|v| !v.is_null())
                    .ok_or_else(|| Error::invalid("`to` is required"))?;
                geometry::align_with_assets(
                    &mut self.project.geometry,
                    &self.project.plc_assets,
                    target,
                    to,
                    args.get("axes"),
                    args.get("mode"),
                    args.get("offset"),
                    opt_str(args, "name"),
                )
            }
            "geometry_names" => self.geometry_names(),
            "geometry_clearance" => geometry::clearance_with_assets(
                &self.project.geometry,
                &self.project.plc_assets,
                get_str(args, "sel_a")?,
                get_str(args, "sel_b")?,
            ),
            "geometry_probe" => {
                let arr = args
                    .get("points")
                    .and_then(Value::as_array)
                    .ok_or_else(|| Error::invalid("`points` must be an array of [x, z] or [x, y, z] coordinates"))?;
                let mut pts = Vec::with_capacity(arr.len());
                for (i, item) in arr.iter().enumerate() {
                    let row = item
                        .as_array()
                        .ok_or_else(|| Error::invalid(format!("`points[{i}]` must be an array of numbers")))?;
                    let mut coords = Vec::with_capacity(row.len());
                    for (j, v) in row.iter().enumerate() {
                        let x = v
                            .as_f64()
                            .ok_or_else(|| Error::invalid(format!("`points[{i}][{j}]` must be a number")))?;
                        coords.push(x);
                    }
                    pts.push(coords);
                }
                geometry::probe_with_assets(&self.project.geometry, &self.project.plc_assets, &pts)
            }
            "list_physics" => Ok(json!(self.registry.ids().iter().map(|id| {
                let p = self.registry.get(id).expect("listed");
                json!({ "physics": id, "name": p.name(), "studies": p.studies().iter().map(|s| s.kind.clone()).collect::<Vec<_>>(), "in_project": self.project.spec(id).is_some() })
            }).collect::<Vec<_>>())),
            "describe_physics" => {
                let p = crate::physics_for(&self.registry, get_str(args, "physics")?)?;
                Ok(contract::descriptor_snapshot(p))
            }
            "add_physics" => self.add_physics(args),
            "set_study" => {
                let physics_id = get_str(args, "physics")?.to_string();
                let kind = get_str(args, "kind")?.to_string();
                let order_upd = match args.get("order") {
                    Some(v) => Some(parse_order_arg(v)?),
                    None => None,
                };
                let target_error_upd = match args.get("target_error") {
                    Some(v) => Some(parse_target_error_arg(v)?),
                    None => None,
                };
                let mut params = args.get("params").cloned().unwrap_or(Value::Null);
                normalize_study_sugar(&physics_id, &kind, &mut params)?;
                let spec = self.project.need_spec(&physics_id)?;
                spec.study = StudySpec { kind, params };
                if let Some((o, auto)) = order_upd {
                    spec.order = o;
                    spec.auto_order = auto;
                }
                if let Some(te) = target_error_upd {
                    spec.target_error = te;
                }
                ok()
            }
            "set_material" => {
                let region = get_str(args, "region")?.to_string();
                self.check_region(&region)?;
                let raw_mat = args.get("material").cloned().unwrap_or(Value::Null);
                let resolved_mat = if raw_mat
                    .as_object()
                    .is_some_and(|o| o.contains_key("cut") || o.contains_key("guide_along"))
                {
                    let lib = self.library()?;
                    crate::materials::resolve_material_cut_assignment(&lib, raw_mat)
                        .map_err(|e| self.enrich_missing_material_error(e))?
                } else {
                    raw_mat
                };
                let m: MaterialAssign = serde_json::from_value(resolved_mat)
                    .map_err(|e| Error::invalid(format!("invalid `material`: {e}; pass a material name, {{\"material\", \"euler_deg\" | \"cut\"}}, or inline scalar/tensor properties (with optional \"euler_deg\" and SI units); for a full stiffness tensor, define the material with add_material")))?;
                self.project.need_spec(get_str(args, "physics")?)?.materials.insert(region, m);
                ok()
            }
            "add_condition" => self.add_condition(args),
            "set_condition" => {
                let physics = get_str(args, "physics")?.to_string();
                let mut kind = get_str(args, "kind")?.to_string();
                let mut params = args.get("params").cloned().unwrap_or(Value::Null);
                normalize_condition_sugar(&physics, &mut kind, &mut params);
                let mut bc = BcSpec {
                    on: get_str(args, "on")?.into(),
                    kind,
                    params,
                };
                self.fill_omitted_absorbing_bc_bounds(&physics, &bc.on, &bc.kind, &mut bc.params)?;
                self.validate_condition(&physics, &bc)?;
                let explicit_idx = match args.get("index").filter(|v| !v.is_null()) {
                    Some(v) => {
                        Some(v.as_u64().ok_or_else(|| Error::invalid("`index` must be a non-negative integer (>= 0)"))?
                            as usize)
                    }
                    None => None,
                };
                let spec = self.project.need_spec(&physics)?;
                if let Some(i) = explicit_idx {
                    if i >= spec.bcs.len() {
                        return Err(Error::invalid(format!("there is no condition {i} (there are {})", spec.bcs.len())));
                    }
                    spec.bcs[i] = bc;
                    Ok(json!({ "index": i, "replaced": true }))
                } else if let Some(i) = spec.bcs.iter().position(|b| b.kind == bc.kind && b.on == bc.on) {
                    spec.bcs[i] = bc;
                    Ok(json!({ "index": i, "replaced": true }))
                } else {
                    spec.bcs.push(bc);
                    Ok(json!({ "index": spec.bcs.len() - 1, "replaced": false }))
                }
            }
            "remove_condition" => {
                let i = get_u64(args, "index")? as usize;
                let spec = self.project.need_spec(get_str(args, "physics")?)?;
                if i >= spec.bcs.len() {
                    return Err(Error::invalid(format!("there is no condition {i} (there are {})", spec.bcs.len())));
                }
                spec.bcs.remove(i);
                ok()
            }
            "set_physics_params" => {
                let params = args.get("params").cloned().unwrap_or(Value::Null);
                let spec = self.project.need_spec(get_str(args, "physics")?)?;
                spec.params = crate::project::apply_problem_meta_params(spec, params)?;
                ok()
            }
            "remove_physics" => {
                let id = get_str(args, "physics")?.to_string();
                self.project.need_spec(&id)?;
                self.project.physics.retain(|s| s.physics != id);
                self.project.mesh_by_physics.remove(&id);
                if self.project.active.as_deref() == Some(&id) {
                    self.project.active = self.project.physics.first().map(|s| s.physics.clone());
                }
                ok()
            }
            "set_active" => {
                let id = get_str(args, "physics")?.to_string();
                self.project.need_spec(&id)?;
                self.project.active = Some(id);
                ok()
            }
            "set_coupled_loop" => self.set_coupled_loop(args),
            "set_output" => self.set_output(args),
            "check_project" => self.check_project_cmd(),
            "import_gds" => self.import_gds(args),
            "import_plc" => self.import_plc(args),
            "add_lattice" => self.add_lattice(args),
            "add_chip_stack" => self.add_chip_stack(args),
            "add_cpw" => self.add_cpw(args),
            "add_taper" => self.add_taper(args),
            "set_mesh" => self.set_mesh(args),
            "mesh_build" => {
                if opt_bool(args, "wait", true) {
                    self.mesh_now()
                } else {
                    Ok(json!({ "job": self.start_mesh()? }))
                }
            }
            "solve_run" => {
                self.check_isolation_args(args)?;
                let targets = match args.get("physics") {
                    None | Some(Value::Null) => None,
                    Some(Value::String(s)) => Some(vec![s.clone()]),
                    Some(Value::Array(a)) => Some(a.iter().filter_map(|x| x.as_str().map(String::from)).collect()),
                    Some(_) => return Err(Error::invalid("`physics` is a code or a list of codes")),
                };
                let mut opts = QueueOpts {
                    isolate: args.get("isolate").and_then(Value::as_bool),
                    force: opt_bool(args, "force", false),
                    shared: args.get("shared").and_then(Value::as_bool),
                    save_fields: crate::queue::save_fields_of(args)?,
                    post_analyses: crate::queue::post_analyses_of(args)?,
                    memory_wait_timeout_s: crate::queue::memory_wait_timeout_of(args)?,
                    retain_amr_data: crate::queue::retain_amr_data_of(args)?,
                    strict_material_range: crate::queue::strict_material_range_of(args)?,
                    store_fields: crate::queue::store_fields_of(args)?,
                    store_field_names: crate::queue::store_field_names_of(args)?,
                    store_field_domains: crate::queue::store_field_domains_of(args)?,
                    exclude_pml_fields: crate::queue::exclude_pml_fields_of(args)?,
                    ..Default::default()
                };
                if self.isolate_locked {
                    opts.isolate = Some(true);
                    opts.force = false;
                }
                let id = self.start_solve_with(targets, &opts)?;
                if opt_bool(args, "wait", true) {
                    self.wait(id)
                } else {
                    Ok(json!({ "job": id }))
                }
            }
            "job_status" => {
                let id = get_u64(args, "id")?;
                self.jobs.info(id).map(|i| json!(i)).ok_or_else(|| Error::invalid(format!("no job {id}")))
            }
            "job_list" => Ok(json!(self.jobs.list())),
            "job_cancel" => Ok(json!({ "cancelled": self.jobs.cancel(get_u64(args, "id")?) })),
            "job_wait" => match args.get("timeout_s") {
                None | Some(Value::Null) => self.wait(get_u64(args, "id")?),
                Some(v) => {
                    let t = v
                        .as_f64()
                        .filter(|&x| x >= 0.0 && x.is_finite())
                        .ok_or_else(|| Error::invalid("`timeout_s` is a finite number of seconds, zero or more"))?;
                    let dur = std::time::Duration::try_from_secs_f64(t)
                        .map(|d| d.min(std::time::Duration::from_secs(86_400)))
                        .map_err(|_| Error::invalid("`timeout_s` overflows Duration"))?;
                    self.wait_timeout(get_u64(args, "id")?, dur)
                }
            },
            "queue_submit" | "queue_list" | "queue_get" | "queue_cancel" | "queue_hold" | "queue_release" | "queue_set_priority" | "queue_pause"
            | "queue_resume" | "queue_wait" => self.queue_command(name, args),
            "sweep_run" | "sweep_table" | "sweep_cancel" => self.sweep_command(name, args),
            "sensitivity_run" => self.sensitivity_run(args),
            "optimize_run" => self.optimize_run(args),
            "poll_jobs" => Ok(json!(self
                .poll()
                .into_iter()
                .map(|(id, r)| match r {
                    Ok(v) => json!({ "job": id, "ok": v }),
                    Err(e) => json!({ "job": id, "error": { "code": e.code(), "message": e.to_string() } }),
                })
                .collect::<Vec<_>>())),
            "result_info" => self.result_info(opt_str(args, "physics")),
            "driven_sparams" => self.cmd_driven_sparams(args),
            "result_field" => self.result_field(args),
            "field" => self.cmd_field(args),
            "field_op" => self.cmd_field_op(args),
            "integrate" => self.cmd_integrate(args),
            "extremum" => self.cmd_extremum(args),
            "probe" => self.cmd_probe(args),
            "line_cut" => self.cmd_line_cut(args),
            "slice_grid" => self.cmd_slice_grid(args),
            "overlap" => self.cmd_overlap(args),
            "confinement" => self.cmd_confinement(args),
            "get_guide" => {
                let topic = opt_str(args, "topic").unwrap_or("nyx-instructions");
                let text = crate::guide::card(topic).ok_or_else(|| {
                    Error::invalid(format!("there is no guide '{topic}' (they are: {})", crate::guide::TOPICS.join(", ")))
                })?;
                Ok(json!({ "topic": topic, "text": text }))
            }
            "add_absorbing_layer" => {
                let mut fields = a.clone();
                let given = fields.remove("name");
                fields.entry("mode").or_insert_with(|| json!("Outward"));
                fields.entry("coord").or_insert_with(|| json!("Auto"));
                fields.entry("thickness").or_insert_with(|| json!("auto"));
                fields.entry("layers").or_insert_with(|| json!("auto"));
                fields.entry("grading").or_insert_with(|| json!(2.0));
                fields.entry("layer_grading").or_insert_with(|| json!(2.0));
                let n = geometry::add_feature(
                    &mut self.project.geometry,
                    "Pml",
                    given.as_ref().and_then(Value::as_str),
                    &Value::Object(fields),
                )?;
                Ok(json!({ "name": n, "features": self.project.geometry.features.len() }))
            }
            "add_pml_conditions" => {
                let physics = get_str(args, "physics")?;
                let profile = opt_str(args, "profile");
                let auto_scale = args.get("auto_scale").and_then(Value::as_bool);
                let target_r0 = args.get("target_reflection").and_then(Value::as_f64);
                let strength_arg = args.get("strength").and_then(Value::as_f64);
                if profile.is_none() && auto_scale.is_none() && target_r0.is_none() {
                    self.add_pml_conditions(physics, strength_arg.unwrap_or(3.0))
                } else {
                    self.add_pml_conditions_with(physics, strength_arg, profile, auto_scale, target_r0)
                }
            }
            "pml_diagnostics" => self.pml_diagnostics(),
            "list_materials" => self.list_materials(),
            "describe_material" => self.describe_material(get_str(args, "name")?),
            "add_material" => self.add_material(get_str(args, "name")?, get_str(args, "toml")?),
            "remove_material" => {
                self.remove_material(get_str(args, "name")?)?;
                ok()
            }
            "list_remote_materials" => self.list_remote_materials(opt_str(args, "domain")),
            "import_material" => self.import_material(
                get_str(args, "name")?,
                get_str(args, "format")?,
                get_str(args, "content")?,
                opt_str(args, "description"),
                opt_str(args, "extends"),
                opt_bool(args, "add_to_project", true),
                opt_str(args, "folder").map(std::path::Path::new),
            ),
            "fetch_material" => self.fetch_material_with_key(
                get_str(args, "source")?,
                opt_str(args, "target"),
                opt_str(args, "name"),
                opt_str(args, "description"),
                opt_str(args, "extends"),
                opt_bool(args, "add_to_project", true),
                opt_str(args, "folder").map(std::path::Path::new),
                opt_str(args, "api_key"),
            ),
            "search_remote_materials" => self.search_remote_materials(
                get_str(args, "query")?,
                opt_str(args, "domain"),
                opt_str(args, "source"),
                opt_bool(args, "live", false),
                opt_str(args, "api_key"),
            ),
            "evaluate_material" => {
                let mat_name = get_str(args, "name")?;
                let euler = match (
                    args.get("euler_deg").filter(|v| !v.is_null()),
                    opt_str(args, "cut"),
                    opt_str(args, "guide_along"),
                ) {
                    (Some(_), Some(_), _) | (Some(_), _, Some(_)) => {
                        return Err(Error::invalid(
                            "evaluate_material: 'euler_deg' and 'cut'/'guide_along' are mutually exclusive",
                        ));
                    }
                    (None, None, Some(_)) => {
                        return Err(Error::invalid("evaluate_material: 'guide_along' requires 'cut'"));
                    }
                    (Some(ev), None, None) => match ev.as_array() {
                        Some(a) if a.len() == 3 => Some([
                            a[0].as_f64().unwrap_or(0.0),
                            a[1].as_f64().unwrap_or(0.0),
                            a[2].as_f64().unwrap_or(0.0),
                        ]),
                        _ => None,
                    },
                    (None, Some(cut), guide) => {
                        let resolved = self.crystal_euler(mat_name, cut, guide)?;
                        let a = resolved["euler_deg"].as_array().ok_or_else(|| Error::invalid("invalid euler_deg"))?;
                        Some([
                            a[0].as_f64().unwrap_or(0.0),
                            a[1].as_f64().unwrap_or(0.0),
                            a[2].as_f64().unwrap_or(0.0),
                        ])
                    }
                    (None, None, None) => None,
                };
                self.evaluate_material_with_sheet(
                    mat_name,
                    args.get("temperature").and_then(Value::as_f64),
                    args.get("frequency").and_then(Value::as_f64),
                    args.get("wavelength").and_then(Value::as_f64),
                    args.get("e_field").and_then(Value::as_f64),
                    args.get("thickness").and_then(Value::as_f64),
                    opt_str(args, "film_model"),
                    euler,
                    args.get("mu_c_ev").and_then(Value::as_f64),
                    args.get("b_0_t").and_then(Value::as_f64),
                )
            }
            "crystal_euler" => {
                self.crystal_euler(get_str(args, "material")?, get_str(args, "cut")?, opt_str(args, "guide_along"))
            }
            "bcs_surface_impedance" => self.bcs_surface_impedance_cmd(args),
            "convergence_check" => {
                self.check_isolation_args(args)?;
                let (physics, factor, tolerance) = (
                    get_str(args, "physics")?,
                    args.get("factor").and_then(Value::as_f64).unwrap_or(0.6),
                    args.get("tolerance").and_then(Value::as_f64),
                );
                let matching = crate::convergence::Matching::from_args(args)?;
                let mut limits = crate::convergence::Limits::from_args(args)?;
                if self.isolate_locked {
                    limits.isolate = Some(true);
                    limits.force = false;
                }
                if opt_bool(args, "dry_run", false) {
                    // what the check would cost: both meshes are built, nothing is solved
                    return self.convergence_job().with_limits(limits).plan(physics, factor);
                }
                let start = |e: &mut Engine| {
                    e.start_convergence_limited(physics, factor, tolerance, &matching, &crate::queue::QueueOpts::default(), limits.clone())
                };
                if opt_bool(args, "wait", true) {
                    // through the queue, like a solve: it waits for the heavy lane and reuses the coarse solve of an earlier request
                    let id = start(self)?;
                    self.wait(id)
                } else {
                    Ok(json!({ "job": start(self)? }))
                }
            }
            "export_results" => {
                let parallel = args.get("parallel").and_then(Value::as_bool).unwrap_or(false);
                let write_xdmf = opt_bool(args, "write_xdmf", false);
                if opt_bool(args, "wait", true) {
                    let out = self.export_results_with_xdmf(get_str(args, "path")?, parallel, write_xdmf)?;
                    if let Some(p) = out.get("path").and_then(Value::as_str) {
                        self.last_results_h5 = Some((self.stamp(), std::path::PathBuf::from(p)));
                    }
                    Ok(out)
                } else {
                    Ok(json!({ "job": self.start_export_results_with_xdmf(get_str(args, "path")?, parallel, write_xdmf)? }))
                }
            }
            "export_step" => self.export_step(args),
            "export_vtu" => self.export_vtu(args),
            "export_glb" => self.export_glb(args),
            "export_gds" => self.export_gds(args),
            "vvuq_export" => self.vvuq_export(get_str(args, "path")?, opt_bool(args, "export_h5", false)),
            "results_file_info" => self.results_file_info(get_str(args, "path")?),
            "open_results" => {
                if opt_bool(args, "wait", true) {
                    self.open_results(get_str(args, "path")?)
                } else {
                    Ok(json!({ "job": self.start_open_results(get_str(args, "path")?)? }))
                }
            }
            "figure" => self.figure(args),
            "list_analyses" => Ok(self.list_analyses()),
            "eme_sweep" => self.eme_sweep(args),
            "active_reflection" => self.active_reflection(args),
            "stash_result" => self.stash_result(get_str(args, "physics")?, get_str(args, "name")?),
            "analyse" => {
                let analysis = get_str(args, "analysis")?;
                let params = args.get("params").unwrap_or(&Value::Null);
                let physics = match opt_str(args, "physics") {
                    Some(p) => p,
                    None if analysis == "network" && crate::analyse::has_tabulated_network_inputs(params) => "ems",
                    None if analysis == "box_modes" => "ems",
                    None => return Err(Error::invalid("missing text argument 'physics'")),
                };
                self.analyse_with(analysis, physics, params)
            }
            "circuit_quantize" => self.cmd_circuit_quantize(args),
            "circuit_sweep" => self.cmd_circuit_sweep(args),
            "circuit_inspect" => self.cmd_circuit_inspect(args),
            "circuit_export" => self.cmd_circuit_export(args),
            "macromodel_export" => self.cmd_macromodel_export(args),
            "pce_surrogate" => self.cmd_pce_surrogate(args),
            "store_save" => {
                self.save_to_workspace_with(opt_str(args, "workspace").map(Into::into), opt_str(args, "workflow"))
            }
            "store_open" => {
                let folder = get_str(args, "folder")?.to_string();
                self.open_workflow(std::path::Path::new(&folder), opt_str(args, "experiment"))
            }
            "store_runs" => match &self.link {
                None => Err(Error::invalid("the project is not bound to a workflow; use store_save first")),
                Some(l) => Ok(json!(l.runs())),
            },
            other => Err(Error::Unsupported(format!("there is no command '{other}'; list_commands lists them"))),
        }
    }

    // --------------------------------------------------------------------------------------------------------------------- parts

    fn load(&mut self, p: Project) -> R {
        p.check(&self.registry)?;
        self.set_project(p);
        ok()
    }

    fn info(&self) -> Value {
        let p = &self.project;
        json!({
            "title": p.title,
            "dim": p.geometry.dim,
            "features": p.geometry.features.len(),
            "params": p.geometry.params.iter().map(|q| json!({ "name": q.name, "value": q.value })).collect::<Vec<_>>(),
            "mesh_settings": p.mesh,
            "mesh": self.model().map(|m| m.info()),
            "active": p.active,
            "physics": p.physics.iter().map(|s| json!({
                "physics": s.physics, "study": s.study.kind, "order": s.order,
                "materials": s.materials.keys().collect::<Vec<_>>(), "conditions": s.bcs,
            })).collect::<Vec<_>>(),
            "results": self.results.iter().map(|(k, s)| json!({
                "physics": k, "stale": self.is_stale(k), "age_s": self.result_age(k), "validated": self.validated_json(k),
                "diagnostics": s.result.diagnostics, "error_budget": s.result.error_budget,
            })).collect::<Vec<_>>(),
            "store": self.link.as_ref().map(|l| json!({ "workflow": l.dir.wf.id, "folder": l.dir.root, "experiment": l.experiment, "version": l.dir.wf.version })),
            "jobs_running": self.jobs.running(),
        })
    }

    fn add_physics(&mut self, args: &Value) -> R {
        let id = get_str(args, "physics")?.to_string();
        let p = crate::physics_for(&self.registry, &id)?;
        if self.project.spec(&id).is_some() {
            return Err(Error::invalid(format!(
                "the project already has '{id}'; change it with set_study and the other commands"
            )));
        }
        if self.project.physics.len() >= 3 {
            return Err(Error::invalid("a project loads one to three physics"));
        }
        let kind = match opt_str(args, "study") {
            Some(k) => k.to_string(),
            None => p
                .studies()
                .first()
                .map(|s| s.kind.clone())
                .ok_or_else(|| Error::invalid(format!("{id} lists no study")))?,
        };
        let (order, auto_order) = match args.get("order") {
            Some(v) => parse_order_arg(v)?,
            None => (1, false),
        };
        let target_error = match args.get("target_error") {
            Some(v) => parse_target_error_arg(v)?,
            None => None,
        };
        let mut spec = ProblemSpec::new(&id, order, &kind);
        spec.auto_order = auto_order;
        spec.target_error = target_error;
        let mut study_params = args.get("study_params").cloned().unwrap_or(Value::Null);
        normalize_study_sugar(&id, &kind, &mut study_params)?;
        spec.study.params = study_params;
        self.project.physics.push(spec);
        if self.project.active.is_none() {
            self.project.active = Some(id.clone());
        }
        let mut reply = if auto_order {
            json!({ "physics": id, "study": kind, "order": "auto" })
        } else {
            json!({ "physics": id, "study": kind, "order": order })
        };
        if let Some(te) = target_error {
            reply["target_error"] = json!(te);
        }
        Ok(reply)
    }

    /// Refuses a region name that the overlay of the geometry does not have (names of absorbing pieces, with a dot, are not checked).
    fn check_region(&self, region: &str) -> Result<(), Error> {
        let names: Vec<String> = self
            .project
            .geometry
            .features
            .iter()
            .filter_map(|f| match &f.op {
                geom::model::Op::Overlay { regions, .. } => Some(regions.iter().map(|r| r.name.clone())),
                _ => None,
            })
            .flatten()
            .collect();
        let base = region.trim_end_matches('*');
        if names.is_empty() || region.contains('.') || region.contains(',') || names.iter().any(|n| n == base) {
            return Ok(());
        }
        let near = crate::apiref::nearest(&names, base);
        let mut msg = format!(
            "the geometry has no region '{region}' (the regions are: {}); add the overlay first",
            names.join(", ")
        );
        if !near.is_empty() {
            msg.push_str(&format!("; did you mean: {}?", near.join(", ")));
        }
        Err(Error::invalid(msg))
    }

    fn geometry_names(&self) -> R {
        let (mut v, ev) = geometry::names_with_eval_assets(&self.project.geometry, &self.project.plc_assets)?;
        let mut sweep_ends: Vec<String> = Vec::new();
        if self.project.mesh.sweep.is_some() {
            let (lo, hi) = crate::meshing::sweep_end_names(self.project.mesh.resolved_sweep_axis());
            sweep_ends.push(lo.to_string());
            sweep_ends.push(hi.to_string());
        }
        for ms in self.project.mesh_by_physics.values() {
            if ms.sweep.is_some() {
                let (lo, hi) = crate::meshing::sweep_end_names(ms.resolved_sweep_axis());
                for s in [lo, hi] {
                    if !sweep_ends.iter().any(|x| x == s) {
                        sweep_ends.push(s.to_string());
                    }
                }
            }
        }
        if !sweep_ends.is_empty() {
            if let Some(arr) = v.get_mut("boundaries").and_then(Value::as_array_mut) {
                for s in &sweep_ends {
                    if !arr.iter().any(|x| x.as_str() == Some(s.as_str())) {
                        arr.push(json!(s));
                    }
                }
                let mut sorted: Vec<String> = arr.iter().filter_map(|x| x.as_str().map(str::to_string)).collect();
                sorted.sort_unstable();
                sorted.dedup();
                *arr = sorted.into_iter().map(Value::String).collect();
            }
            if let Some(obj) = v.as_object_mut() {
                obj.insert("sweep_ends".into(), json!(sweep_ends));
            }
        }
        let opts = crate::lint::lint_options_for_project(&self.project, &ev);
        let lint = crate::lint::UnifiedLintReport::from_geom(crate::lint::lint_evaluated(&ev, &opts));
        if let Some(obj) = v.as_object_mut() {
            crate::lint::attach_lint_json(obj, &lint);
        }
        Ok(v)
    }

    fn validate_condition(&self, physics: &str, bc: &BcSpec) -> Result<(), Error> {
        let p = crate::physics_for(&self.registry, physics)?;
        let spec = self.project.spec(physics).ok_or_else(|| {
            let have = self.project.physics.iter().map(|s| s.physics.as_str()).collect::<Vec<_>>().join(", ");
            Error::invalid(format!(
                "the project has no physics '{physics}' (it has: {}); add it first",
                if have.is_empty() { "none" } else { &have }
            ))
        })?;
        let kinds = p.bc_kinds();
        let bc_desc = kinds.iter().find(|k| k.kind == bc.kind).ok_or_else(|| {
            let names: Vec<String> = kinds.iter().map(|k| k.kind.clone()).collect();
            let near = crate::apiref::nearest(&names, &bc.kind);
            let mut msg = format!("{} has no condition '{}' (it has: {})", p.name(), bc.kind, names.join(", "));
            if !near.is_empty() {
                msg.push_str(&format!("; did you mean: {}?", near.join(", ")));
            }
            Error::Unsupported(msg)
        })?;
        if bc.on.trim().is_empty() {
            return Err(Error::invalid(format!("condition '{}' does not say where it applies (`on`)", bc.kind)));
        }
        let resolved_study = crate::project::resolve_spec_param_exprs(&self.project.geometry, spec)
            .map(|s| s.study.params)
            .unwrap_or_else(|_| spec.study.params.clone());
        let env = crate::project::build_param_env(&self.project.geometry, &resolved_study, &spec.params)?;
        let resolved_bc = crate::project::resolve_bc_param_exprs(&env, bc, true)?;
        nyx_physics::validate::check_params(&resolved_bc.params, &bc_desc.params, &format!("condition '{}'", bc.kind))?;

        if self.project.geometry.features.is_empty() {
            return Ok(());
        }
        let Ok(ev) = geom::eval::Evaluator::new().eval_with_assets(
            &self.project.geometry,
            geom::eval::Tier::Complex,
            &self.project.plc_assets,
        ) else {
            return Ok(());
        };
        let Ok(labels) = ev.label_map() else {
            return Ok(());
        };

        match bc_desc.applies {
            nyx_physics::Applies::Domain => {
                if labels.domains.is_empty()
                    || (matches!(bc.kind.as_str(), "pml" | "infinite_element") && bc.on.contains('*'))
                {
                    return Ok(());
                }
                if let Err(err) = crate::meshing::resolve_domains(&labels, bc.on.trim()) {
                    let dom_names: Vec<String> = labels.domains.iter().map(|d| d.name.clone()).collect();
                    let near = crate::apiref::nearest(&dom_names, bc.on.trim());
                    let msg = if near.is_empty() {
                        err.to_string()
                    } else {
                        format!("{err}; did you mean: {}?", near.join(", "))
                    };
                    return Err(Error::invalid(msg));
                }
            }
            nyx_physics::Applies::Boundary => {
                let mesh = self.project.mesh_for(physics);
                Self::validate_boundary_target(mesh, &ev, &labels, bc.on.trim())?;
                if bc.kind == "periodic" {
                    if let Some(dest) = bc.params.get("dest").and_then(Value::as_str) {
                        Self::validate_boundary_target(mesh, &ev, &labels, dest.trim())?;
                    }
                }
            }
        }
        Ok(())
    }

    fn validate_boundary_target(
        mesh: &MeshSettings,
        ev: &geom::eval::Evaluated,
        labels: &geom::labels::LabelMap,
        s: &str,
    ) -> Result<(), Error> {
        if mesh.sweep.is_some() {
            let (lo, hi) = crate::meshing::sweep_end_names(mesh.resolved_sweep_axis());
            if s == lo || s == hi {
                return Ok(());
            }
        } else if s == "ymin" || s == "ymax" {
            return Err(Error::invalid("ymin and ymax are the ends of a model swept along y; this model is not swept"));
        }
        let named = crate::meshing::resolve_named_boundary_labels(labels, ev.complex().dim, s);
        if !named.is_empty() {
            return Ok(());
        }
        if ev.complex().dim == 3 && ev.complex().sheet_names().iter().any(|sh| format!("{sh}:edge") == s) {
            return Ok(());
        }
        let mut candidates: Vec<String> = labels.boundaries.iter().map(|b| b.name.clone()).collect();
        for g in &labels.groups {
            candidates.push(g.name.clone());
        }
        if ev.complex().dim == 3 {
            for b in &labels.boundaries {
                if let Some(p) = b.name.strip_suffix(".zmin") {
                    candidates.push(format!("{p}.bottom"));
                } else if let Some(p) = b.name.strip_suffix(".zmax") {
                    candidates.push(format!("{p}.top"));
                }
            }
            for sh in ev.complex().sheet_names() {
                candidates.push(format!("{sh}:edge"));
            }
        }
        if mesh.sweep.is_some() {
            let (lo, hi) = crate::meshing::sweep_end_names(mesh.resolved_sweep_axis());
            candidates.push(lo.into());
            candidates.push(hi.into());
        }
        candidates.sort_unstable();
        candidates.dedup();

        let suggest = |msg: String| -> Error {
            let near = crate::apiref::nearest(&candidates, s);
            if near.is_empty() {
                Error::invalid(msg)
            } else {
                Error::invalid(format!("{msg} (did you mean: {}?)", near.join(", ")))
            }
        };

        let sel = geom::select::Selector::parse(s).map_err(|e| suggest(format!("selector '{s}': {e}")))?;
        let r = ev.resolve(&sel).map_err(|e| suggest(format!("selector '{s}': {e}")))?;
        match r.set.kind {
            geom::select::EntityKind::Regions => Ok(()),
            geom::select::EntityKind::Vertices => {
                Err(Error::invalid(format!("'{s}' selects vertices, which carry no condition")))
            }
            geom::select::EntityKind::Edges if ev.complex().dim == 3 => {
                Err(Error::invalid(format!("'{s}' selects 3D edges, which carry no boundary face condition")))
            }
            _ => {
                if r.set.ids.iter().any(|&e| labels.label_of_edge(e).is_some()) {
                    Ok(())
                } else {
                    let hint = if ev.complex().dim == 2 {
                        " (2D models lie in the (x, z) plane; use x or z coordinates, and 3-component vectors for in_box)"
                    } else {
                        ""
                    };
                    Err(suggest(format!("'{s}' selects no boundary of this model{hint}")))
                }
            }
        }
    }

    fn add_lattice(&mut self, args: &Value) -> R {
        let obj = args_obj(args)?;
        let base_name = match obj.get("name").filter(|v| !v.is_null()) {
            Some(v) => v.as_str().ok_or_else(|| Error::invalid("`name` must be text"))?.to_string(),
            None => "lattice".to_string(),
        };
        let kind = match obj.get("kind").filter(|v| !v.is_null()) {
            Some(v) => v.as_str().ok_or_else(|| Error::invalid("`kind` must be text"))?,
            None => "hexagonal",
        };
        if !matches!(kind, "hexagonal" | "square" | "rectangular") {
            return Err(Error::invalid(format!(
                "add_lattice: unknown `kind` '{kind}' (expected \"hexagonal\", \"square\", or \"rectangular\")"
            )));
        }
        let nx = get_u64(args, "nx")? as usize;
        let ny = get_u64(args, "ny")? as usize;
        if nx == 0 || ny == 0 {
            return Err(Error::invalid("add_lattice: `nx` and `ny` must each be >= 1"));
        }
        if nx.saturating_mul(ny) > 10_000 {
            return Err(Error::invalid("add_lattice supports at most 10000 lattice sites"));
        }

        let pos_num = |k: &str| -> Result<Option<f64>, Error> {
            match obj.get(k).filter(|v| !v.is_null()) {
                None => Ok(None),
                Some(v) => v
                    .as_f64()
                    .filter(|&x| x.is_finite() && x > 0.0)
                    .map(Some)
                    .ok_or_else(|| Error::invalid(format!("add_lattice: `{k}` must be a positive finite number"))),
            }
        };
        let pitch = pos_num("pitch")?;
        let pitch_x = pos_num("pitch_x")?;
        let pitch_y = pos_num("pitch_y")?;
        let (a1, a2): ([f64; 2], [f64; 2]) = match kind {
            "square" => {
                let a = pitch
                    .or(pitch_x)
                    .ok_or_else(|| Error::invalid("add_lattice: `pitch` is required for a square lattice"))?;
                ([a, 0.0], [0.0, a])
            }
            "rectangular" => {
                let px = pitch_x.or(pitch).ok_or_else(|| {
                    Error::invalid("add_lattice: `pitch_x` (or `pitch`) is required for a rectangular lattice")
                })?;
                let py = pitch_y.or(pitch).ok_or_else(|| {
                    Error::invalid("add_lattice: `pitch_y` (or `pitch`) is required for a rectangular lattice")
                })?;
                ([px, 0.0], [0.0, py])
            }
            _ => {
                let a = pitch
                    .or(pitch_x)
                    .ok_or_else(|| Error::invalid("add_lattice: `pitch` is required for a hexagonal lattice"))?;
                let py = pitch_y.unwrap_or_else(|| 0.5 * 3.0_f64.sqrt() * a);
                ([a, 0.0], [0.5 * a, py])
            }
        };

        let origin = match obj.get("origin").filter(|v| !v.is_null()) {
            None => [0.0, 0.0],
            Some(v) => {
                let arr = v
                    .as_array()
                    .filter(|a| a.len() == 2)
                    .ok_or_else(|| Error::invalid("add_lattice: `origin` must be [x0, y0]"))?;
                let x0 = arr[0]
                    .as_f64()
                    .filter(|x| x.is_finite())
                    .ok_or_else(|| Error::invalid("`origin[0]` must be finite"))?;
                let y0 = arr[1]
                    .as_f64()
                    .filter(|x| x.is_finite())
                    .ok_or_else(|| Error::invalid("`origin[1]` must be finite"))?;
                [x0, y0]
            }
        };

        let shape = match obj.get("shape").filter(|v| !v.is_null()) {
            Some(v) => v.as_str().ok_or_else(|| Error::invalid("`shape` must be \"circle\" or \"rect\""))?,
            None => "circle",
        };
        let (radius, rect_size): (Option<f64>, Option<[f64; 2]>) = match shape {
            "circle" => {
                let r = pos_num("radius")?.ok_or_else(|| {
                    Error::invalid("add_lattice: `radius` (> 0) is required when shape is \"circle\"")
                })?;
                (Some(r), None)
            }
            "rect" => {
                let arr = obj.get("size").and_then(Value::as_array).filter(|a| a.len() == 2).ok_or_else(|| {
                    Error::invalid("add_lattice: `size` = [wx, wy] is required when shape is \"rect\"")
                })?;
                let wx = arr[0]
                    .as_f64()
                    .filter(|&x| x.is_finite() && x > 0.0)
                    .ok_or_else(|| Error::invalid("`size[0]` must be > 0"))?;
                let wy = arr[1]
                    .as_f64()
                    .filter(|&x| x.is_finite() && x > 0.0)
                    .ok_or_else(|| Error::invalid("`size[1]` must be > 0"))?;
                (None, Some([wx, wy]))
            }
            other => {
                return Err(Error::invalid(format!(
                    "add_lattice: unknown `shape` '{other}' (expected \"circle\" or \"rect\")"
                )));
            }
        };

        let mut omit_set = std::collections::BTreeSet::new();
        if let Some(omit_val) = obj.get("omit").filter(|v| !v.is_null()) {
            let arr =
                omit_val.as_array().ok_or_else(|| Error::invalid("add_lattice: `omit` must be an array of [i, j]"))?;
            for item in arr {
                let pair = item
                    .as_array()
                    .filter(|p| p.len() == 2)
                    .ok_or_else(|| Error::invalid("add_lattice: each `omit` entry must be [i, j]"))?;
                let ii = pair[0].as_i64().ok_or_else(|| Error::invalid("`omit` indices must be integers"))?;
                let jj = pair[1].as_i64().ok_or_else(|| Error::invalid("`omit` indices must be integers"))?;
                omit_set.insert((ii, jj));
            }
        }

        let mut shifts = std::collections::BTreeMap::new();
        if let Some(sh_val) = obj.get("shift").filter(|v| !v.is_null()) {
            let arr = sh_val.as_array().ok_or_else(|| Error::invalid("add_lattice: `shift` must be an array"))?;
            for item in arr {
                let ij = item
                    .get("ij")
                    .and_then(Value::as_array)
                    .filter(|p| p.len() == 2)
                    .ok_or_else(|| Error::invalid("add_lattice: `shift[].ij` must be [i, j]"))?;
                let ii = ij[0].as_i64().ok_or_else(|| Error::invalid("`shift[].ij` must contain integers"))?;
                let jj = ij[1].as_i64().ok_or_else(|| Error::invalid("`shift[].ij` must contain integers"))?;
                let dx = item.get("dx").and_then(Value::as_f64).unwrap_or(0.0);
                let dy = item.get("dy").and_then(Value::as_f64).unwrap_or(0.0);
                if !dx.is_finite() || !dy.is_finite() {
                    return Err(Error::invalid("add_lattice: `shift` dx/dy must be finite numbers"));
                }
                shifts.insert((ii, jj), [dx, dy]);
            }
        }

        let dim = self.project.geometry.dim;
        let height = pos_num("height")?;
        let z0 = obj.get("z0").and_then(Value::as_f64).unwrap_or(0.0);
        if !z0.is_finite() {
            return Err(Error::invalid("add_lattice: `z0` must be finite"));
        }
        if dim == 2 && height.is_some() {
            return Err(Error::invalid("add_lattice: `height` only applies to 3D projects (`dim = 3`)"));
        }
        if dim == 3 && height.is_none() {
            return Err(Error::invalid("add_lattice: `height` (> 0) is required in a 3D project"));
        }
        let do_union = opt_bool(args, "union", true);

        let mut sites: Vec<(usize, usize, f64, f64)> = Vec::new();
        for j in 0..ny {
            for i in 0..nx {
                if omit_set.contains(&(i as i64, j as i64)) {
                    continue;
                }
                let [dx, dy] = shifts.get(&(i as i64, j as i64)).copied().unwrap_or([0.0, 0.0]);
                let cx = origin[0] + (i as f64) * a1[0] + (j as f64) * a2[0] + dx;
                let cy = origin[1] + (i as f64) * a1[1] + (j as f64) * a2[1] + dy;
                sites.push((i, j, cx, cy));
            }
        }
        if sites.is_empty() {
            return Err(Error::invalid("add_lattice: all sites were omitted; at least one site is required"));
        }

        let snapshot = self.project.geometry.clone();
        let build_res = (|| -> Result<Vec<String>, Error> {
            let mut created = Vec::with_capacity(sites.len());
            let single = sites.len() == 1;
            for (i, j, cx, cy) in &sites {
                let fname = if single && do_union { base_name.clone() } else { format!("{base_name}_c_{i}_{j}") };
                let added = if dim == 2 {
                    if let Some(r) = radius {
                        geometry::add_feature(
                            &mut self.project.geometry,
                            "Circle",
                            Some(&fname),
                            &json!({ "center": [*cx, *cy], "r": r }),
                        )?
                    } else {
                        let [wx, wz] = rect_size.unwrap();
                        geometry::add_feature(
                            &mut self.project.geometry,
                            "Rect",
                            Some(&fname),
                            &json!({ "min": [cx - 0.5 * wx, cy - 0.5 * wz], "max": [cx + 0.5 * wx, cy + 0.5 * wz] }),
                        )?
                    }
                } else if let Some(r) = radius {
                    geometry::add_feature(
                        &mut self.project.geometry,
                        "Cylinder",
                        Some(&fname),
                        &json!({ "base": [*cx, *cy, z0], "axis": "Z", "r": r, "h": height.unwrap() }),
                    )?
                } else {
                    let [wx, wy] = rect_size.unwrap();
                    let h = height.unwrap();
                    geometry::add_feature(
                        &mut self.project.geometry,
                        "Box",
                        Some(&fname),
                        &json!({
                            "min": [cx - 0.5 * wx, cy - 0.5 * wy, z0],
                            "max": [cx + 0.5 * wx, cy + 0.5 * wy, z0 + h],
                        }),
                    )?
                };
                created.push(added);
            }
            if created.len() > 1 && do_union {
                let u_name = geometry::add_feature(
                    &mut self.project.geometry,
                    "Union",
                    Some(&base_name),
                    &json!({ "ids": created }),
                )?;
                Ok(vec![u_name])
            } else {
                Ok(created)
            }
        })();

        match build_res {
            Ok(out_names) => {
                let final_name = if do_union { out_names.last().cloned().unwrap_or(base_name) } else { base_name };
                Ok(json!({
                    "name": final_name,
                    "count": sites.len(),
                    "features": out_names,
                }))
            }
            Err(err) => {
                self.project.geometry = snapshot;
                Err(err)
            }
        }
    }

    fn add_taper(&mut self, args: &Value) -> R {
        let obj = args_obj(args)?;
        const ALLOWED: &[&str] = &[
            "name",
            "w_start",
            "w_end",
            "h",
            "length",
            "x0",
            "y0",
            "z0",
            "profile",
            "exponent",
            "n_sections",
            "interp",
        ];
        for k in obj.keys() {
            if !ALLOWED.contains(&k.as_str()) {
                return Err(Error::invalid(format!(
                    "add_taper: unknown field '{k}' (expected: {})",
                    ALLOWED.join(", ")
                )));
            }
        }
        if self.project.geometry.dim != 3 {
            return Err(Error::invalid(format!(
                "add_taper requires a 3D project (`project_new` with `dim: 3`), got dim = {}",
                self.project.geometry.dim
            )));
        }

        let pos_num = |k: &str| -> Result<f64, Error> {
            obj.get(k)
                .and_then(Value::as_f64)
                .filter(|x| x.is_finite() && *x > 0.0)
                .ok_or_else(|| Error::invalid(format!("add_taper: `{k}` is required and must be finite > 0")))
        };
        let opt_finite = |k: &str, def: f64| -> Result<f64, Error> {
            match obj.get(k).filter(|v| !v.is_null()) {
                None => Ok(def),
                Some(v) => v
                    .as_f64()
                    .filter(|x| x.is_finite())
                    .ok_or_else(|| Error::invalid(format!("add_taper: `{k}` must be a finite number"))),
            }
        };

        let w_start = pos_num("w_start")?;
        let w_end = pos_num("w_end")?;
        let h = pos_num("h")?;
        let length = pos_num("length")?;
        let x0 = opt_finite("x0", 0.0)?;
        let y0 = opt_finite("y0", 0.0)?;
        let z0 = opt_finite("z0", 0.0)?;

        let base_name = match obj.get("name").filter(|v| !v.is_null()) {
            Some(v) => {
                let s = v
                    .as_str()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| Error::invalid("add_taper: `name` must be a non-empty string"))?;
                s.to_string()
            }
            None => "taper".to_string(),
        };
        let profile = match obj.get("profile").filter(|v| !v.is_null()) {
            Some(v) => {
                let p =
                    v.as_str().map(str::trim).ok_or_else(|| Error::invalid("add_taper: `profile` must be a string"))?;
                if !matches!(p, "linear" | "parabolic" | "exponential" | "cosine") {
                    return Err(Error::invalid(format!(
                        "add_taper: unknown profile '{p}' (expected \"linear\", \"parabolic\", \"exponential\", or \"cosine\")"
                    )));
                }
                p.to_string()
            }
            None => "linear".to_string(),
        };
        let exponent = match obj.get("exponent").filter(|v| !v.is_null()) {
            None => 2.0,
            Some(v) => v
                .as_f64()
                .filter(|x| x.is_finite() && *x > 0.0)
                .ok_or_else(|| Error::invalid("add_taper: `exponent` must be finite > 0"))?,
        };
        let n_sections = match obj.get("n_sections").filter(|v| !v.is_null()) {
            None => 16usize,
            Some(v) => v
                .as_u64()
                .and_then(|u| usize::try_from(u).ok())
                .filter(|&n| (2..=1024).contains(&n))
                .ok_or_else(|| Error::invalid("add_taper: `n_sections` must be an integer in 2..=1024"))?,
        };
        let interp = match obj.get("interp").filter(|v| !v.is_null()) {
            None => "SmoothStepC2".to_string(),
            Some(v) => {
                let ip =
                    v.as_str().map(str::trim).ok_or_else(|| Error::invalid("add_taper: `interp` must be a string"))?;
                if !matches!(ip, "Linear" | "CatmullRom" | "CubicSplineC2" | "SmoothStepC2") {
                    return Err(Error::invalid(format!(
                        "add_taper: unknown interp '{ip}' (expected \"Linear\", \"CatmullRom\", \"CubicSplineC2\", or \"SmoothStepC2\")"
                    )));
                }
                ip.to_string()
            }
        };

        let width_at = |t: f64| -> f64 {
            match profile.as_str() {
                "linear" => w_start + (w_end - w_start) * t,
                "parabolic" => w_start + (w_end - w_start) * t.powf(exponent),
                "exponential" => w_start * (w_end / w_start).powf(t),
                "cosine" => w_start + (w_end - w_start) * 0.5 * (1.0 - (std::f64::consts::PI * t).cos()),
                _ => unreachable!(),
            }
        };

        let snapshot = self.project.geometry.clone();
        let build_res = (|| -> Result<(String, Vec<String>), Error> {
            let mut section_names = Vec::with_capacity(n_sections);
            let mut loft_sections = Vec::with_capacity(n_sections);
            for k in 0..n_sections {
                let t = (k as f64) / ((n_sections - 1) as f64);
                let wk = width_at(t);
                let yk = y0 + t * length;
                let sec_hint = format!("{base_name}_s_{k}");
                let sec_name = geometry::add_feature(
                    &mut self.project.geometry,
                    "Rect",
                    Some(&sec_hint),
                    &json!({
                        "min": [x0 - 0.5 * wk, z0],
                        "max": [x0 + 0.5 * wk, z0 + h],
                    }),
                )?;
                loft_sections.push(json!({
                    "profile": sec_name,
                    "origin": [0.0, yk, 0.0],
                }));
                section_names.push(sec_name);
            }
            let loft_name = geometry::add_feature(
                &mut self.project.geometry,
                "Loft",
                Some(&base_name),
                &json!({
                    "sections": loft_sections,
                    "axis": "Y",
                    "interp": interp,
                }),
            )?;
            Ok((loft_name, section_names))
        })();

        match build_res {
            Ok((loft_name, section_names)) => Ok(json!({
                "name": loft_name,
                "profile": profile,
                "interp": interp,
                "n_sections": n_sections,
                "sections": section_names,
                "y_range_m": [y0, y0 + length],
            })),
            Err(err) => {
                self.project.geometry = snapshot;
                Err(err)
            }
        }
    }

    fn check_project_cmd(&self) -> R {
        self.project.check(&self.registry)?;
        let mut warnings = Vec::new();
        if let Some(ems) = self.project.spec("ems") {
            let resolved_ems =
                crate::project::resolve_spec_param_exprs(&self.project.geometry, ems).unwrap_or_else(|_| ems.clone());
            let lambda0 = resolved_ems
                .study
                .params
                .get("wavelength")
                .and_then(Value::as_f64)
                .filter(|&w| w > 0.0 && w.is_finite())
                .or_else(|| {
                    resolved_ems
                        .study
                        .params
                        .get("freq")
                        .or_else(|| resolved_ems.study.params.get("f_search"))
                        .or_else(|| resolved_ems.study.params.get("f0"))
                        .and_then(Value::as_f64)
                        .filter(|&f| f > 0.0 && f.is_finite())
                        .map(|f| femcore::optical::C0 / f)
                });

            let has_pml_op = self
                .project
                .geometry
                .features
                .iter()
                .any(|f| !f.suppressed && matches!(f.op, geom::model::Op::Pml { .. }));
            let has_pml_bc = resolved_ems.bcs.iter().any(|b| b.kind == "pml");

            if (has_pml_op || has_pml_bc) && !self.project.geometry.features.is_empty() {
                if let Some(lam) = lambda0 {
                    if let Ok(ev) = geom::eval::Evaluator::new().eval_with_assets(
                        &self.project.geometry,
                        geom::eval::Tier::Complex,
                        &self.project.plc_assets,
                    ) {
                        if let Ok(labels) = ev.label_map() {
                            let mut pml_doms = std::collections::BTreeSet::new();
                            for bc in resolved_ems.bcs.iter().filter(|b| b.kind == "pml") {
                                if let Ok(ids) = crate::meshing::resolve_domains(&labels, &bc.on) {
                                    pml_doms.extend(ids);
                                }
                            }
                            let lib = self.library().ok();
                            struct LabelsOnly<'a>(&'a geom::labels::LabelMap);
                            impl nyx_physics::LabelResolver for LabelsOnly<'_> {
                                fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
                                    crate::meshing::resolve_domains(self.0, region)
                                }
                                fn boundaries(&self, s: &str) -> Result<Vec<i32>, Error> {
                                    Ok(self.0.boundary(s))
                                }
                            }
                            let resolver = LabelsOnly(&labels);
                            let mut ctx = nyx_physics::Ctx::new(&resolver);
                            ctx.library = lib;
                            ctx.wavelength = Some(lam);
                            let props = self.registry.get("ems").map(|p| p.properties()).unwrap_or_default();
                            let mats = nyx_physics::decode::materials_by_label(&resolved_ems, &ctx, &props).ok();

                            let is_high_index = |id: i32, name: &str| -> bool {
                                if let Some(m) = mats.as_ref() {
                                    if let Some(er) = m.get(id, "eps_r") {
                                        return er > 1.5;
                                    }
                                    if let Some(n) = m.get(id, "n") {
                                        return n * n > 1.5;
                                    }
                                    if m.aniso.get(&id).and_then(|a| a.permittivity.as_ref()).is_some() {
                                        return true;
                                    }
                                }
                                let lc = name.to_ascii_lowercase();
                                matches!(
                                    lc.as_str(),
                                    "core"
                                        | "si"
                                        | "silicon"
                                        | "sin"
                                        | "ln"
                                        | "linbo3"
                                        | "gaas"
                                        | "inp"
                                        | "waveguide"
                                        | "wg"
                                        | "cavity"
                                        | "ring"
                                        | "disk"
                                )
                            };

                            // Gather region AABBs from 2D Complex or 3D BRep regions.
                            let mut bboxes: std::collections::BTreeMap<i32, (String, geom::math::Aabb)> =
                                std::collections::BTreeMap::new();
                            for r in &ev.complex().regions {
                                for d in labels.domains.iter().filter(|d| d.name == r.name) {
                                    bboxes.insert(d.id, (d.name.clone(), r.bbox));
                                }
                            }

                            let phys_bounds = bboxes
                                .iter()
                                .filter(|(id, _)| !pml_doms.contains(id))
                                .map(|(_, (_, b))| *b)
                                .fold(None::<geom::math::Aabb>, |acc, b| match acc {
                                    None => Some(b),
                                    Some(a) => Some(a.union(&b)),
                                });

                            let dim = self.project.geometry.dim;
                            let axes: &[usize] = if dim == 2 { &[0, 2] } else { &[0, 1, 2] };
                            let port_bcs_present = resolved_ems
                                .bcs
                                .iter()
                                .any(|b| matches!(b.kind.as_str(), "waveport" | "lumped_port" | "diffraction_port"));

                            let active_pml_sides: Vec<(usize, bool)> = if has_pml_op {
                                let mut s_out = Vec::new();
                                for f in &self.project.geometry.features {
                                    if f.suppressed {
                                        continue;
                                    }
                                    if let geom::model::Op::Pml { sides, .. } = &f.op {
                                        if sides.is_empty() {
                                            for &ax in axes {
                                                s_out.push((ax, false));
                                                s_out.push((ax, true));
                                            }
                                        } else {
                                            for side in sides {
                                                use geom::model::Side;
                                                let pair = match side {
                                                    Side::XMin => (0, false),
                                                    Side::XMax => (0, true),
                                                    Side::YMin => (1, false),
                                                    Side::YMax => (1, true),
                                                    Side::ZMin => (2, false),
                                                    Side::ZMax => (2, true),
                                                };
                                                if axes.contains(&pair.0) {
                                                    s_out.push(pair);
                                                }
                                            }
                                        }
                                    }
                                }
                                s_out
                            } else {
                                Vec::new()
                            };

                            let min_req = 0.8 * lam;
                            if let Some(pbox) = phys_bounds {
                                for (&id, (name, cbox)) in &bboxes {
                                    if pml_doms.contains(&id) || !is_high_index(id, name) {
                                        continue;
                                    }
                                    let mut min_gap: Option<f64> = None;
                                    for &(ax, is_max) in &active_pml_sides {
                                        let gap =
                                            if is_max { pbox.hi[ax] - cbox.hi[ax] } else { cbox.lo[ax] - pbox.lo[ax] };
                                        if gap >= -1e-12 && (gap > 1e-12 || !port_bcs_present) {
                                            min_gap = Some(min_gap.map_or(gap, |g| g.min(gap)));
                                        }
                                    }
                                    for (&pid, (_, pm_box)) in bboxes.iter().filter(|(pid, _)| pml_doms.contains(pid)) {
                                        let _ = pid;
                                        let mut sep_sq = 0.0_f64;
                                        for &ax in axes {
                                            if pm_box.hi[ax] < cbox.lo[ax] {
                                                let d = cbox.lo[ax] - pm_box.hi[ax];
                                                sep_sq += d * d;
                                            } else if cbox.hi[ax] < pm_box.lo[ax] {
                                                let d = pm_box.lo[ax] - cbox.hi[ax];
                                                sep_sq += d * d;
                                            }
                                        }
                                        let d = sep_sq.sqrt();
                                        if d > 1e-12 || !port_bcs_present {
                                            min_gap = Some(min_gap.map_or(d, |g| g.min(d)));
                                        }
                                    }
                                    if let Some(gap) = min_gap.filter(|&g| g < min_req) {
                                        warnings.push(format!(
                                            "PML proximity warning: high-index region '{name}' sits {:.3} um from the absorbing layer (< 0.8 * lambda_0 = {:.3} um); evanescent tails may reflect prematurely unless widened",
                                            gap * 1e6,
                                            min_req * 1e6
                                        ));
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        let mut out = json!({ "ok": true, "warnings": warnings });
        if !self.project.geometry.features.is_empty() {
            if let Ok(ev) = geom::eval::Evaluator::new().eval_with_assets(
                &self.project.geometry,
                geom::eval::Tier::Complex,
                &self.project.plc_assets,
            ) {
                let lib = self.library().ok();
                let opts = crate::lint::lint_options_for_project(&self.project, &ev);
                let report = crate::lint::lint_project(&self.project, &ev, &self.registry, lib.as_deref(), &opts);
                if let Some(map) = out.as_object_mut() {
                    crate::lint::attach_lint_json(map, &report);
                }
            }
        }
        Ok(out)
    }

    fn add_condition(&mut self, args: &Value) -> R {
        let physics_id = get_str(args, "physics")?.to_string();
        let on_raw = get_str(args, "on")?.to_string();
        let mut kind = get_str(args, "kind")?.to_string();
        let mut params = args.get("params").cloned().unwrap_or(Value::Null);
        normalize_condition_sugar(&physics_id, &mut kind, &mut params);
        let on_trim = on_raw.trim();
        if on_trim.is_empty() {
            return Err(Error::invalid("`on` cannot be empty: pass a boundary name, tag, or selector"));
        }
        if self.project.spec(&physics_id).is_none() {
            self.project.need_spec(&physics_id)?;
        }
        let p = crate::physics_for(&self.registry, &physics_id)?;
        let kinds = p.bc_kinds();
        let bc_desc = kinds.iter().find(|k| k.kind == kind).ok_or_else(|| {
            let names: Vec<String> = kinds.iter().map(|k| k.kind.clone()).collect();
            let near = crate::apiref::nearest(&names, &kind);
            let mut msg = format!("{} has no condition '{}' (it has: {})", p.name(), kind, names.join(", "));
            if !near.is_empty() {
                msg.push_str(&format!("; did you mean: {}?", near.join(", ")));
            }
            Error::Unsupported(msg)
        })?;
        let applies = bc_desc.applies;

        self.fill_omitted_absorbing_bc_bounds(&physics_id, &on_raw, &kind, &mut params)?;
        if let Some(spec) = self.project.spec(&physics_id) {
            let resolved_study = crate::project::resolve_spec_param_exprs(&self.project.geometry, spec)
                .map(|s| s.study.params)
                .unwrap_or_else(|_| spec.study.params.clone());
            let env = crate::project::build_param_env(&self.project.geometry, &resolved_study, &spec.params)?;
            let tmp_bc = BcSpec { on: on_raw.clone(), kind: kind.clone(), params: params.clone() };
            let resolved_bc = crate::project::resolve_bc_param_exprs(&env, &tmp_bc, true)?;
            nyx_physics::validate::check_params(&resolved_bc.params, &bc_desc.params, &format!("condition '{kind}'"))?;
        }

        let mut matched: Option<usize> = None;
        let mut warning: Option<String> = None;

        match applies {
            nyx_physics::Applies::Domain => {
                let is_wc_pml = matches!(kind.as_str(), "pml" | "infinite_element") && on_trim.contains('*');
                if !is_wc_pml {
                    self.check_region(on_trim)?;
                }
                let has_overlay = self
                    .project
                    .geometry
                    .features
                    .iter()
                    .any(|f| !f.suppressed && matches!(f.op, geom::model::Op::Overlay { .. }));
                if has_overlay {
                    let ev = femcore::meshing::geomdrive::evaluate_with_assets(
                        &self.project.geometry,
                        &self.project.plc_assets,
                    )
                    .map_err(|e| Error::invalid(format!("geometry: {e}")))?;
                    let labels = ev.label_map().map_err(|e| Error::invalid(format!("geometry: {e}")))?;
                    if is_wc_pml {
                        let regs = crate::pml::matching_pml_regions(&ev, &labels, on_trim);
                        matched = Some(regs.len());
                        if regs.is_empty() {
                            warning =
                                Some(format!("wildcard PML selector '{on_trim}' currently matches 0 PML regions"));
                        }
                    } else {
                        let doms = crate::meshing::resolve_domains(&labels, on_trim).map_err(|err| {
                            let dom_names: Vec<String> = labels.domains.iter().map(|d| d.name.clone()).collect();
                            let near = crate::apiref::nearest(&dom_names, on_trim);
                            if near.is_empty() {
                                err
                            } else {
                                Error::invalid(format!("{err}; did you mean: {}?", near.join(", ")))
                            }
                        })?;
                        matched = Some(doms.len());
                    }
                }
            }
            nyx_physics::Applies::Boundary => {
                let has_overlay = self
                    .project
                    .geometry
                    .features
                    .iter()
                    .any(|f| !f.suppressed && matches!(f.op, geom::model::Op::Overlay { .. }));
                if has_overlay {
                    let ev = femcore::meshing::geomdrive::evaluate_with_assets(
                        &self.project.geometry,
                        &self.project.plc_assets,
                    )
                    .map_err(|e| Error::invalid(format!("geometry: {e}")))?;
                    let labels = ev.label_map().map_err(|e| Error::invalid(format!("geometry: {e}")))?;
                    let mesh_settings = self.project.mesh_for(&physics_id);

                    if crate::meshing::is_sweep_cap_name(on_trim) {
                        if mesh_settings.sweep.is_some() {
                            let n = crate::meshing::check_boundary_selector(on_trim, &ev, &labels, mesh_settings)?;
                            matched = Some(n);
                        } else {
                            let named =
                                crate::meshing::resolve_named_boundary_labels(&labels, ev.complex().dim as u8, on_trim);
                            if !named.is_empty() {
                                matched = Some(named.len());
                            } else {
                                matched = Some(0);
                                warning = Some(format!(
                                    "'{on_trim}' names a swept end cap; configure `sweep` layers in `set_mesh` before meshing or solving"
                                ));
                            }
                        }
                    } else {
                        let named =
                            crate::meshing::resolve_named_boundary_labels(&labels, ev.complex().dim as u8, on_trim);
                        if !named.is_empty() {
                            matched = Some(named.len());
                        } else if ev.complex().dim == 3
                            && ev.complex().sheet_names().iter().any(|sh| format!("{sh}:edge") == on_trim)
                        {
                            matched = Some(1);
                        } else {
                            let mut candidates: Vec<String> =
                                labels.boundaries.iter().map(|b| b.name.clone()).collect();
                            for g in &labels.groups {
                                candidates.push(g.name.clone());
                            }
                            if ev.complex().dim == 3 {
                                for b in &labels.boundaries {
                                    if let Some(p) = b.name.strip_suffix(".zmin") {
                                        candidates.push(format!("{p}.bottom"));
                                    } else if let Some(p) = b.name.strip_suffix(".zmax") {
                                        candidates.push(format!("{p}.top"));
                                    }
                                }
                                for sh in ev.complex().sheet_names() {
                                    candidates.push(format!("{sh}:edge"));
                                }
                            }
                            if mesh_settings.sweep.is_some() {
                                let (lo, hi) = crate::meshing::sweep_end_names(mesh_settings.resolved_sweep_axis());
                                candidates.push(lo.into());
                                candidates.push(hi.into());
                            }
                            candidates.sort_unstable();
                            candidates.dedup();
                            let with_suggestion = |msg: String| -> Error {
                                let near = crate::apiref::nearest(&candidates, on_trim);
                                if near.is_empty() {
                                    Error::invalid(msg)
                                } else {
                                    Error::invalid(format!("{msg} (did you mean: {}?)", near.join(", ")))
                                }
                            };

                            let sel = geom::select::Selector::parse(on_trim).map_err(|e| {
                                if labels.domain(on_trim).is_some() {
                                    Error::invalid(format!(
                                        "selector '{on_trim}': {e} ('{on_trim}' is a region name; use `boundary(region({on_trim}))` to select its boundary)"
                                    ))
                                } else if ev.list.dim == 3
                                    && on_trim
                                        .split_once('.')
                                        .is_some_and(|(_, side)| matches!(side, "left" | "right"))
                                {
                                    Error::invalid(format!(
                                        "selector '{on_trim}': {e} (in 3D, box faces use `.xmin`, `.xmax`, `.ymin`, `.ymax`, `.zmin`, `.zmax`)"
                                    ))
                                } else {
                                    with_suggestion(format!("selector '{on_trim}': {e}"))
                                }
                            })?;
                            let r =
                                ev.resolve(&sel).map_err(|e| with_suggestion(format!("selector '{on_trim}': {e}")))?;
                            match r.set.kind {
                                geom::select::EntityKind::Regions => {
                                    matched = Some(r.set.ids.len());
                                    if r.set.ids.is_empty() {
                                        warning = Some(format!("selector '{on_trim}' matched 0 regions of this model"));
                                    }
                                }
                                geom::select::EntityKind::Vertices => {
                                    return Err(Error::invalid(format!(
                                        "'{on_trim}' selects vertices, which carry no condition"
                                    )));
                                }
                                geom::select::EntityKind::Edges if ev.complex().dim == 3 => {
                                    return Err(Error::invalid(format!(
                                        "'{on_trim}' selects 3D edges, which carry no boundary face condition"
                                    )));
                                }
                                _ => {
                                    let mut v: Vec<i32> =
                                        r.set.ids.iter().filter_map(|&e| labels.label_of_edge(e)).collect();
                                    v.sort_unstable();
                                    v.dedup();
                                    matched = Some(v.len());
                                    if v.is_empty() {
                                        let hint = if ev.complex().dim == 2 {
                                            " (2D models lie in the (x, z) plane; use x or z coordinates, and 3-component vectors for in_box)"
                                        } else {
                                            ""
                                        };
                                        warning = Some(format!(
                                            "selector '{on_trim}' currently matches 0 boundaries of this model{hint}"
                                        ));
                                    }
                                }
                            }
                        }
                    }

                    if kind == "periodic" {
                        if let Some(dest) = params.get("dest").and_then(Value::as_str) {
                            let dest_trim = dest.trim();
                            if dest_trim.is_empty() {
                                return Err(Error::invalid("`periodic` condition `dest` selector cannot be empty"));
                            }
                            if !crate::meshing::is_sweep_cap_name(dest_trim)
                                && crate::meshing::resolve_named_boundary_labels(
                                    &labels,
                                    ev.complex().dim as u8,
                                    dest_trim,
                                )
                                .is_empty()
                            {
                                let sel = geom::select::Selector::parse(dest_trim).map_err(|e| {
                                    Error::invalid(format!("periodic `dest` selector '{dest_trim}': {e}"))
                                })?;
                                ev.resolve(&sel).map_err(|e| {
                                    Error::invalid(format!("periodic `dest` selector '{dest_trim}': {e}"))
                                })?;
                            }
                        }
                    }
                } else if !crate::meshing::is_sweep_cap_name(on_trim)
                    && !crate::project::looks_like_bare_boundary_name(on_trim, self.project.geometry.dim)
                {
                    if self.project.geometry.dim == 3 {
                        if let Some((feat, side)) = on_trim.split_once('.') {
                            if matches!(side, "left" | "right") {
                                return Err(Error::invalid(format!(
                                    "selector '{on_trim}': 2D side '.{side}' is not valid in 3D; use '{feat}.zmin', '{feat}.zmax', '{feat}.xmin', '{feat}.xmax', '{feat}.ymin', or '{feat}.ymax'"
                                )));
                            }
                        }
                    }
                    geom::select::Selector::parse(on_trim)
                        .map_err(|e| Error::invalid(format!("selector '{on_trim}': {e}")))?;
                }
            }
        }

        let bc = BcSpec { on: on_raw, kind, params };
        let spec = self.project.need_spec(&physics_id)?;
        spec.bcs.push(bc);
        let mut reply = json!({ "index": spec.bcs.len() - 1 });
        if let Some(n) = matched {
            reply["matched_boundaries"] = json!(n);
        }
        if let Some(w) = warning {
            reply["warning"] = json!(w);
        }
        Ok(reply)
    }

    fn set_mesh(&mut self, args: &Value) -> R {
        let a = args_obj(args)?;
        // `physics` edits the settings that physics is meshed with on its own (ADR 135); `own: false` drops them
        let target = match a.get("physics").filter(|v| !v.is_null()) {
            Some(v) => {
                let p = v.as_str().ok_or_else(|| Error::invalid("`physics` is a physics code"))?;
                self.project.need_spec(p)?;
                Some(p.to_string())
            }
            None => None,
        };
        if let Some(own) = a.get("own").filter(|v| !v.is_null()) {
            let own = own.as_bool().ok_or_else(|| Error::invalid("`own` is true or false"))?;
            let Some(p) = &target else {
                return Err(Error::invalid(
                    "`own` needs `physics`: the physics whose own mesh settings it keeps or drops",
                ));
            };
            if !own {
                self.project.mesh_by_physics.remove(p);
                return ok();
            }
        }
        let mut s: MeshSettings = match &target {
            Some(p) => self.project.mesh_for(p).clone(),
            None => self.project.mesh.clone(),
        };
        for (k, v) in a {
            match k.as_str() {
                "physics" | "own" => {}
                "active_domains" => {
                    s.active_domains = if v.is_null() {
                        None
                    } else {
                        let names: Option<Vec<String>> =
                            v.as_array().and_then(|xs| xs.iter().map(|x| x.as_str().map(str::to_string)).collect());
                        match names {
                            Some(n) if !n.is_empty() && n.iter().all(|x| !x.trim().is_empty()) => Some(n),
                            _ => return Err(Error::invalid("`active_domains` is a non-empty list of region names, or null")),
                        }
                    }
                }
                "exclude_domains" => {
                    s.exclude_domains = if v.is_null() {
                        Vec::new()
                    } else {
                        let names: Option<Vec<String>> =
                            v.as_array().and_then(|xs| xs.iter().map(|x| x.as_str().map(|t| t.trim().to_string())).collect());
                        match names {
                            Some(n) if n.iter().all(|x| !x.is_empty()) => n,
                            _ => return Err(Error::invalid("`exclude_domains` is a list of non-empty region names, or null")),
                        }
                    }
                }
                "allow_inactive_materials" => {
                    s.allow_inactive_materials = if v.is_null() {
                        false
                    } else {
                        v.as_bool().ok_or_else(|| Error::invalid("`allow_inactive_materials` is true, false, or null"))?
                    }
                }
                "allow_inactive_holes" => {
                    s.allow_inactive_holes = if v.is_null() {
                        false
                    } else {
                        v.as_bool().ok_or_else(|| Error::invalid("`allow_inactive_holes` is true, false, or null"))?
                    }
                }
                "h" => s.h = v.as_f64().ok_or_else(|| Error::invalid("`h` is a number in metres"))?,
                "adapt_scale" => {
                    s.adapt_scale = if v.is_null() {
                        None
                    } else {
                        Some(v.as_f64().ok_or_else(|| Error::invalid("`adapt_scale` is a number or null"))?)
                    }
                }
                "physics_sizing" => {
                    s.physics_sizing = v.as_bool().ok_or_else(|| Error::invalid("`physics_sizing` is true or false"))?
                }
                "points_per_wavelength" => {
                    s.points_per_wavelength = if v.is_null() {
                        None
                    } else {
                        Some(v.as_f64().ok_or_else(|| Error::invalid("`points_per_wavelength` is a number or null"))?)
                    }
                }
                "pml_mode" => {
                    s.pml_mode = if v.is_null() {
                        crate::project::PmlModeRequest::Auto
                    } else {
                        serde_json::from_value(v.clone()).map_err(|_| {
                            Error::invalid("`pml_mode` must be \"auto\", \"structured\", \"inline\", or null")
                        })?
                    };
                    if !a.contains_key("structured_pml") {
                        s.structured_pml = None;
                    }
                }
                "structured_pml" => {
                    if v.is_null() {
                        s.structured_pml = None;
                    } else {
                        let b = v
                            .as_bool()
                            .ok_or_else(|| Error::invalid("`structured_pml` is true, false, or null"))?;
                        s.structured_pml = Some(b);
                        if !a.contains_key("pml_mode") {
                            s.pml_mode = crate::project::PmlModeRequest::Auto;
                        }
                    }
                }
                "max_dev" => {
                    s.max_dev = if v.is_null() {
                        None
                    } else {
                        Some(v.as_f64().ok_or_else(|| Error::invalid("`max_dev` is a number in metres or null"))?)
                    }
                }
                "curved" => s.curved = v.as_bool().ok_or_else(|| Error::invalid("`curved` is true or false"))?,
                "geom_order" => {
                    s.geom_order = if v.is_null() {
                        None
                    } else {
                        let g = v
                            .as_u64()
                            .and_then(|x| u8::try_from(x).ok())
                            .filter(|&x| (1..=8).contains(&x))
                            .ok_or_else(|| Error::invalid("`geom_order` must be an integer in 1..=8 or null"))?;
                        Some(g)
                    }
                }
                "gap_cells" => {
                    s.gap_cells = if v.is_null() {
                        None
                    } else {
                        let gc = v.as_f64().ok_or_else(|| Error::invalid("`gap_cells` is a positive number or null"))?;
                        if !(gc > 0.0 && gc.is_finite()) {
                            return Err(Error::invalid("`gap_cells` must be a positive finite number"));
                        }
                        Some(gc)
                    }
                }
                "z_coarsen" => {
                    s.z_coarsen = v.as_bool().ok_or_else(|| Error::invalid("`z_coarsen` is true or false"))?
                }
                "adapt_grade" => {
                    s.adapt_grade = if v.is_null() {
                        None
                    } else {
                        let gr = v
                            .as_f64()
                            .ok_or_else(|| Error::invalid("`adapt_grade` is a positive number or null"))?;
                        if !(gr > 0.0 && gr.is_finite()) {
                            return Err(Error::invalid("`adapt_grade` must be a positive finite number"));
                        }
                        Some(gr)
                    }
                }
                "adapt_max_cells" => {
                    s.adapt_max_cells = if v.is_null() {
                        None
                    } else {
                        let mc = v
                            .as_u64()
                            .filter(|&n| n >= 1)
                            .ok_or_else(|| Error::invalid("`adapt_max_cells` is a positive integer (>= 1) or null"))?;
                        let mc = usize::try_from(mc).map_err(|_| Error::invalid("`adapt_max_cells` is too large"))?;
                        Some(mc)
                    }
                }
                "max_cells" => {
                    s.max_cells = if v.is_null() {
                        None
                    } else {
                        let mc = v.as_u64().ok_or_else(|| Error::invalid("`max_cells` is an integer >= 1 or null"))?;
                        let mc = usize::try_from(mc).map_err(|_| Error::invalid("`max_cells` is too large"))?;
                        if mc < 1 {
                            return Err(Error::invalid("`max_cells` must be an integer >= 1"));
                        }
                        Some(mc)
                    }
                }
                "dz_min" => {
                    s.dz_min = if v.is_null() {
                        None
                    } else {
                        let dz = v.as_f64().ok_or_else(|| Error::invalid("`dz_min` is a positive number in metres or null"))?;
                        if !(dz > 0.0 && dz.is_finite()) {
                            return Err(Error::invalid("`dz_min` must be a positive finite number"));
                        }
                        Some(dz)
                    }
                }
                "max_z_slabs" => {
                    s.max_z_slabs = if v.is_null() {
                        None
                    } else {
                        let ms = v.as_u64().ok_or_else(|| Error::invalid("`max_z_slabs` is an integer >= 1 or null"))?;
                        let ms = usize::try_from(ms).map_err(|_| Error::invalid("`max_z_slabs` is too large"))?;
                        if ms < 1 {
                            return Err(Error::invalid("`max_z_slabs` must be an integer >= 1"));
                        }
                        Some(ms)
                    }
                }
                "z_growth_ratio" => {
                    s.z_growth_ratio = if v.is_null() {
                        None
                    } else {
                        let zr = v.as_f64().ok_or_else(|| Error::invalid("`z_growth_ratio` is a number > 1.0 or null"))?;
                        if !(zr > 1.0 && zr.is_finite()) {
                            return Err(Error::invalid("`z_growth_ratio` must be a finite number strictly greater than 1.0"));
                        }
                        Some(zr)
                    }
                }
                "max_steiner_multiplier" => {
                    s.max_steiner_multiplier = if v.is_null() {
                        None
                    } else {
                        let mm = v.as_u64().ok_or_else(|| Error::invalid("`max_steiner_multiplier` is a non-negative integer or null"))?;
                        let mm = usize::try_from(mm).map_err(|_| Error::invalid("`max_steiner_multiplier` is too large"))?;
                        Some(mm)
                    }
                }
                "strict_mesh" => {
                    s.strict_mesh = v.as_bool().ok_or_else(|| Error::invalid("`strict_mesh` is true or false"))?
                }
                "singular_edges" => {
                    s.singular_edges = if v.is_null() {
                        None
                    } else {
                        let se = v
                            .as_str()
                            .ok_or_else(|| Error::invalid("`singular_edges` is \"none\", \"quarter_point\", or null"))?;
                        if !matches!(se, "none" | "quarter_point") {
                            return Err(Error::invalid(format!(
                                "`singular_edges` must be \"none\" or \"quarter_point\", got \"{se}\""
                            )));
                        }
                        Some(se.to_string())
                    }
                }
                "quarter_point_xi" => {
                    s.quarter_point_xi = if v.is_null() {
                        None
                    } else {
                        let xi = v
                            .as_f64()
                            .filter(|&x| x.is_finite() && (0.25..=0.50).contains(&x))
                            .ok_or_else(|| Error::invalid("`quarter_point_xi` is a number in [0.25, 0.50] or null"))?;
                        Some(xi)
                    }
                }
                "corner_grading" => {
                    s.corner_grading = v.as_bool().ok_or_else(|| Error::invalid("`corner_grading` is true or false"))?
                }
                "edge_grading" => {
                    s.edge_grading = v.as_bool().ok_or_else(|| Error::invalid("`edge_grading` is true or false"))?
                }
                "target_tol" => {
                    s.target_tol = if v.is_null() {
                        None
                    } else {
                        let t = v
                            .as_f64()
                            .filter(|&x| x > 0.0 && x.is_finite())
                            .ok_or_else(|| Error::invalid("`target_tol` must be a finite number > 0 or null"))?;
                        Some(t)
                    }
                }
                "adapt_passes" => {
                    s.adapt_passes = if v.is_null() {
                        None
                    } else {
                        let p = v
                            .as_u64()
                            .and_then(|x| usize::try_from(x).ok())
                            .filter(|&x| x >= 1)
                            .ok_or_else(|| Error::invalid("`adapt_passes` must be an integer >= 1 or null"))?;
                        Some(p)
                    }
                }
                "adapt_rel_tol" => {
                    s.adapt_rel_tol = if v.is_null() {
                        None
                    } else {
                        let t = v
                            .as_f64()
                            .filter(|&x| x > 0.0 && x.is_finite())
                            .ok_or_else(|| Error::invalid("`adapt_rel_tol` must be a finite number > 0 or null"))?;
                        Some(t)
                    }
                }
                "adapt_growth" => {
                    s.adapt_growth = if v.is_null() {
                        None
                    } else {
                        let g = v
                            .as_f64()
                            .filter(|&x| x > 1.0 && x.is_finite())
                            .ok_or_else(|| Error::invalid("`adapt_growth` must be a finite number > 1.0 or null"))?;
                        Some(g)
                    }
                }
                "retain_amr_data" => {
                    s.retain_amr_data =
                        v.as_bool().ok_or_else(|| Error::invalid("`retain_amr_data` is true or false"))?
                }
                "adapt_goal" => {
                    s.adapt_goal = if v.is_null() {
                        None
                    } else {
                        let g = v.as_str().ok_or_else(|| {
                            Error::invalid("`adapt_goal` must be a string or null")
                        })?;
                        if !matches!(
                            g,
                            "auto" | "q_factor" | "eigenfrequency" | "s21" | "compliance" | "energy"
                        ) {
                            return Err(Error::invalid(format!(
                                "`adapt_goal` must be auto, q_factor, eigenfrequency, s21, compliance, or energy, got '{g}'"
                            )));
                        }
                        Some(g.to_string())
                    }
                }
                "boundary_layers" => {
                    s.boundary_layers = if v.is_null() {
                        None
                    } else {
                        let bl = v
                            .as_u64()
                            .and_then(|x| usize::try_from(x).ok())
                            .filter(|&x| x >= 1)
                            .ok_or_else(|| Error::invalid("`boundary_layers` must be an integer >= 1 or null"))?;
                        Some(bl)
                    }
                }
                "first_layer" => {
                    s.first_layer = if v.is_null() {
                        None
                    } else {
                        let fl = v
                            .as_f64()
                            .filter(|&x| x > 0.0 && x.is_finite())
                            .ok_or_else(|| Error::invalid("`first_layer` must be a positive finite number or null"))?;
                        Some(fl)
                    }
                }
                "growth_ratio" => {
                    s.growth_ratio = if v.is_null() {
                        None
                    } else {
                        let gr = v
                            .as_f64()
                            .filter(|&x| x >= 1.0 && x.is_finite())
                            .ok_or_else(|| Error::invalid("`growth_ratio` must be a finite number >= 1.0 or null"))?;
                        Some(gr)
                    }
                }
                "sweep" => {
                    s.sweep = if v.is_null() {
                        None
                    } else {
                        Some(serde_json::from_value(v.clone()).map_err(|e| Error::invalid(format!("`sweep`: {e}")))?)
                    }
                }
                "sweep_axis" => {
                    s.sweep_axis = if v.is_null() {
                        None
                    } else {
                        Some(serde_json::from_value::<geom::model::Axis>(v.clone()).map_err(|_| {
                            Error::invalid("`sweep_axis` must be \"X\", \"Y\", \"Z\", or null")
                        })?)
                    }
                }
                other => {
                    return Err(Error::invalid(format!(
                        "set_mesh has no field '{other}' (h, adapt_scale, adapt_grade, adapt_max_cells, physics_sizing, points_per_wavelength, pml_mode, structured_pml, max_dev, curved, geom_order, gap_cells, z_coarsen, max_cells, dz_min, max_z_slabs, z_growth_ratio, max_steiner_multiplier, strict_mesh, singular_edges, quarter_point_xi, corner_grading, edge_grading, target_tol, adapt_passes, adapt_rel_tol, adapt_growth, retain_amr_data, adapt_goal, boundary_layers, first_layer, growth_ratio, sweep, sweep_axis, active_domains, exclude_domains, allow_inactive_materials, allow_inactive_holes, physics, own)"
                    )))
                }
            }
        }
        if !(s.h > 0.0 && s.h.is_finite()) {
            return Err(Error::invalid("the element size must be a positive finite number"));
        }
        match target {
            Some(p) => {
                self.project.mesh_by_physics.insert(p, s);
            }
            None => self.project.mesh = s,
        }
        ok()
    }

    fn set_coupled_loop(&mut self, args: &Value) -> R {
        let a = args_obj(args)?;
        if a.get("enabled").and_then(Value::as_bool) == Some(false) {
            self.project.coupled_loop = None;
            return ok();
        }
        let mut cfg = self.project.coupled_loop.clone().unwrap_or_default();
        for (k, v) in a {
            match k.as_str() {
                "enabled" => {
                    v.as_bool().ok_or_else(|| Error::invalid("`enabled` must be true or false"))?;
                }
                "max_iters" => {
                    let n = v
                        .as_u64()
                        .and_then(|x| usize::try_from(x).ok())
                        .filter(|&x| x >= 1)
                        .ok_or_else(|| Error::invalid("`max_iters` must be an integer >= 1"))?;
                    cfg.max_iters = n;
                }
                "rtol" => {
                    let t = v
                        .as_f64()
                        .filter(|&x| x > 0.0 && x.is_finite())
                        .ok_or_else(|| Error::invalid("`rtol` must be a positive finite number"))?;
                    cfg.rtol = t;
                }
                "anderson_m" => {
                    let m = v
                        .as_u64()
                        .and_then(|x| usize::try_from(x).ok())
                        .filter(|&x| x <= 64)
                        .ok_or_else(|| Error::invalid("`anderson_m` must be an integer in 0..=64"))?;
                    cfg.anderson_m = m;
                }
                "source_scale" => {
                    let s = v
                        .as_f64()
                        .filter(|&x| x >= 0.0 && x.is_finite())
                        .ok_or_else(|| Error::invalid("`source_scale` must be a non-negative finite number"))?;
                    cfg.source_scale = s;
                }
                "auxiliary" => {
                    if v.is_null() {
                        cfg.auxiliary = None;
                    } else {
                        let spec: ProblemSpec = serde_json::from_value(v.clone())
                            .map_err(|e| Error::invalid(format!("`auxiliary` is not a valid ProblemSpec: {e}")))?;
                        let p = crate::physics_for(&self.registry, &spec.physics)?;
                        nyx_physics::validate_spec(p, &spec)?;
                        cfg.auxiliary = Some(spec);
                    }
                }
                "picard_damping" => {
                    if v.is_null() {
                        cfg.picard_damping = None;
                    } else {
                        let beta = v
                            .as_f64()
                            .filter(|&x| x > 0.0 && x <= 1.0 && x.is_finite())
                            .ok_or_else(|| Error::invalid("`picard_damping` must be a finite number in (0, 1]"))?;
                        cfg.picard_damping = Some(beta);
                    }
                }
                "brillouin" => {
                    if v.is_null() {
                        cfg.brillouin = None;
                    } else {
                        let b: crate::project::BrillouinLoopConfig =
                            serde_json::from_value(v.clone()).map_err(|e| {
                                Error::invalid(format!("`brillouin` is not a valid BrillouinLoopConfig: {e}"))
                            })?;
                        crate::project::validate_brillouin_loop_config(&b)?;
                        if let Some(ref sp) = b.stokes_problem {
                            let p = crate::physics_for(&self.registry, &sp.physics)?;
                            nyx_physics::validate_spec(p, sp)?;
                        }
                        cfg.brillouin = Some(b);
                    }
                }
                other => {
                    return Err(Error::invalid(format!(
                        "set_coupled_loop has no field '{other}' (enabled, max_iters, rtol, anderson_m, source_scale, auxiliary, picard_damping, brillouin)"
                    )));
                }
            }
        }
        self.project.coupled_loop = Some(cfg);
        ok()
    }

    fn set_output(&mut self, args: &Value) -> R {
        use crate::project::{QuotaPolicy, StoreFieldsPolicy};
        let a = args_obj(args)?;
        for (k, v) in a {
            match k.as_str() {
                "store_fields" => {
                    self.project.output.store_fields = if v.is_null() {
                        None
                    } else {
                        let s = v.as_str().ok_or_else(|| {
                            Error::invalid("`store_fields` must be 'none', 'scalars', 'fields', or null")
                        })?;
                        let p = StoreFieldsPolicy::parse(s).ok_or_else(|| {
                            Error::invalid(format!("`store_fields` must be 'none', 'scalars', or 'fields', not '{s}'"))
                        })?;
                        Some(p)
                    };
                }
                "store_field_names" => {
                    self.project.output.store_field_names = if v.is_null() {
                        None
                    } else {
                        let arr = v
                            .as_array()
                            .ok_or_else(|| Error::invalid("`store_field_names` must be an array of strings or null"))?;
                        let mut out = Vec::with_capacity(arr.len());
                        for item in arr {
                            let s =
                                item.as_str().map(str::trim).filter(|s| !s.is_empty()).ok_or_else(|| {
                                    Error::invalid("`store_field_names` items must be non-empty strings")
                                })?;
                            out.push(s.to_string());
                        }
                        Some(out)
                    };
                }
                "store_field_domains" => {
                    self.project.output.store_field_domains = if v.is_null() {
                        None
                    } else {
                        let arr = v.as_array().ok_or_else(|| {
                            Error::invalid("`store_field_domains` must be an array of strings or null")
                        })?;
                        let mut out = Vec::with_capacity(arr.len());
                        for item in arr {
                            let s = item.as_str().map(str::trim).filter(|s| !s.is_empty()).ok_or_else(|| {
                                Error::invalid("`store_field_domains` items must be non-empty strings")
                            })?;
                            out.push(s.to_string());
                        }
                        Some(out)
                    };
                }
                "exclude_pml_fields" => {
                    let b = v.as_bool().ok_or_else(|| Error::invalid("`exclude_pml_fields` must be a boolean"))?;
                    self.project.output.exclude_pml_fields = b;
                }
                "keep_fields_last" => {
                    self.project.output.keep_fields_last = if v.is_null() {
                        None
                    } else {
                        let n = v.as_u64().and_then(|x| usize::try_from(x).ok()).ok_or_else(|| {
                            Error::invalid("`keep_fields_last` must be a non-negative integer or null")
                        })?;
                        Some(n)
                    };
                }
                "keep_fields_best_k" => {
                    self.project.output.keep_fields_best_k = if v.is_null() {
                        None
                    } else if let Some(obj) = v.as_object() {
                        let metric = obj
                            .get("metric")
                            .and_then(Value::as_str)
                            .map(str::trim)
                            .filter(|s| !s.is_empty())
                            .ok_or_else(|| Error::invalid("`keep_fields_best_k.metric` must be a non-empty string"))?;
                        let k = obj
                            .get("k")
                            .and_then(Value::as_u64)
                            .and_then(|x| usize::try_from(x).ok())
                            .filter(|&x| x >= 1)
                            .ok_or_else(|| Error::invalid("`keep_fields_best_k.k` must be an integer >= 1"))?;
                        Some((metric.to_string(), k))
                    } else if let Some(arr) = v.as_array() {
                        if arr.len() != 2 {
                            return Err(Error::invalid("`keep_fields_best_k` array must be [metric, k]"));
                        }
                        let metric =
                            arr[0].as_str().map(str::trim).filter(|s| !s.is_empty()).ok_or_else(|| {
                                Error::invalid("`keep_fields_best_k[0]` must be a non-empty metric name")
                            })?;
                        let k = arr[1]
                            .as_u64()
                            .and_then(|x| usize::try_from(x).ok())
                            .filter(|&x| x >= 1)
                            .ok_or_else(|| Error::invalid("`keep_fields_best_k[1]` must be an integer >= 1"))?;
                        Some((metric.to_string(), k))
                    } else {
                        return Err(Error::invalid("`keep_fields_best_k` must be { metric, k }, [metric, k], or null"));
                    };
                }
                "max_workspace_gb" => {
                    self.project.output.max_workspace_gb = if v.is_null() {
                        None
                    } else {
                        let gb = v.as_f64().filter(|&x| x > 0.0 && x.is_finite()).ok_or_else(|| {
                            Error::invalid("`max_workspace_gb` must be a positive finite number or null")
                        })?;
                        Some(gb)
                    };
                }
                "quota_policy" => {
                    self.project.output.quota_policy = if v.is_null() {
                        QuotaPolicy::Downgrade
                    } else {
                        let s = v
                            .as_str()
                            .ok_or_else(|| Error::invalid("`quota_policy` must be 'downgrade', 'error', or null"))?;
                        QuotaPolicy::parse(s).ok_or_else(|| {
                            Error::invalid(format!("`quota_policy` must be 'downgrade' or 'error', not '{s}'"))
                        })?
                    };
                }
                "verbose_log" => {
                    let b = v.as_bool().ok_or_else(|| Error::invalid("`verbose_log` must be a boolean"))?;
                    self.project.output.verbose_log = b;
                }
                other => {
                    return Err(Error::invalid(format!(
                        "set_output has no field '{other}' (store_fields, store_field_names, store_field_domains, exclude_pml_fields, keep_fields_last, keep_fields_best_k, max_workspace_gb, quota_policy, verbose_log)"
                    )));
                }
            }
        }
        ok()
    }

    fn result_info(&self, physics: Option<&str>) -> R {
        let rows: Vec<Value> = self
            .results
            .iter()
            .filter(|(k, _)| physics.is_none_or(|p| p == k.as_str()))
            .map(|(k, v)| {
                let r = &v.result;
                let primary_vals: Vec<Option<f64>> = r
                    .solutions
                    .iter()
                    .map(|s| s.eigenvalue.map(|e| e[0]).or(s.value).filter(|x| x.is_finite()))
                    .collect();
                let mut pairs: Vec<(f64, usize)> =
                    primary_vals.iter().enumerate().filter_map(|(i, ov)| ov.map(|x| (x, i))).collect();
                pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

                let mut clusters: Vec<Vec<(f64, usize)>> = Vec::new();
                for (val, idx) in pairs {
                    if let Some(cur) = clusters.last_mut() {
                        let anchor = cur[0].0;
                        let tol = 1e-4 * val.abs().max(anchor.abs()).max(1.0);
                        if (val - anchor).abs() <= tol {
                            cur.push((val, idx));
                            continue;
                        }
                    }
                    clusters.push(vec![(val, idx)]);
                }

                let mut multiplicity = vec![1usize; r.solutions.len()];
                let mut degeneracy_groups = Vec::new();
                for grp in &clusters {
                    let mult = grp.len();
                    for &(_, idx) in grp {
                        multiplicity[idx] = mult;
                    }
                    if mult >= 2 {
                        let mut idxs: Vec<usize> = grp.iter().map(|&(_, idx)| idx).collect();
                        idxs.sort_unstable();
                        let center = grp.iter().map(|&(v, _)| v).sum::<f64>() / (mult as f64);
                        let max_dev = grp.iter().map(|&(v, _)| (v - center).abs()).fold(0.0_f64, f64::max);
                        let spread_rel = max_dev / center.abs().max(1.0);
                        degeneracy_groups.push(json!({
                            "indices": idxs,
                            "center": center,
                            "spread_rel": spread_rel,
                            "multiplicity": mult,
                        }));
                    }
                }

                let mut warnings: Vec<String> = r
                    .diagnostics
                    .as_ref()
                    .map(|d| d.warnings.iter().map(|w| w.message.clone()).collect())
                    .unwrap_or_default();
                let is_eigen_study = (!r.solutions.is_empty() && r.solutions.iter().all(|s| s.eigenvalue.is_some()))
                    || matches!(
                        r.study.as_str(),
                        "cavity" | "modes" | "modes_complex" | "axisymmetric_modes" | "bloch_bands" | "eigenfrequency"
                    );
                if is_eigen_study && r.solutions.len() >= 2 {
                    let last = r.solutions.len() - 1;
                    if multiplicity[last] >= 2 {
                        warnings.push(format!(
                            "highest requested mode (index {last}) lies inside a degenerate cluster of multiplicity {}; additional partner modes may be truncated — consider increasing n_modes",
                            multiplicity[last]
                        ));
                    } else if let (Some(v_last), Some(v_prev)) = (primary_vals[last], primary_vals[last - 1]) {
                        let tol = 1e-3 * v_last.abs().max(1.0);
                        if (v_last - v_prev).abs() <= tol {
                            warnings.push(format!(
                                "highest requested mode (index {last}) is within 1e-3 relative of mode {}; increase n_modes to avoid splitting near-degenerate multiplets",
                                last - 1
                            ));
                        }
                    }
                }

                let ports_val = nyx_physics::DrivenPortData::of(r).map(|pd| {
                    json!({
                        "names": pd.ports,
                        "freqs_hz": pd.freqs_hz,
                        "s_matrix": pd.s_matrix,
                        "s21_db": s21_db_series(&pd),
                    })
                });

                let n_sols = r.solutions.len();
                let scalar_num = |key: &str| -> Option<f64> {
                    r.scalars.iter().find(|(sk, _)| sk == key).and_then(|(_, sv)| match sv {
                        nyx_physics::Scalar::Num(x) => Some(*x),
                        nyx_physics::Scalar::Text(_) => None,
                    })
                };

                let (active_regions, pml_regions) = {
                    let (mut ar, mut pr) = crate::solve::model_region_summary(&v.model);
                    if let Some(d) = &r.diagnostics {
                        if !d.active_regions.is_empty() {
                            ar = d.active_regions.clone();
                        }
                        if !d.pml_regions.is_empty() {
                            pr = d.pml_regions.clone();
                        }
                    }
                    (ar, pr)
                };

                json!({
                    "physics": k, "study": r.study, "order": r.order, "dim": r.dim, "dofs": r.dofs, "seconds": r.seconds,
                    "time_convention": "exp(+j*omega*t)",
                    "active_regions": active_regions,
                    "pml_regions": pml_regions,
                    "stale": self.is_stale(k), "age_s": self.result_age(k), "validated": self.validated_json(k),
                    "diagnostics": r.diagnostics, "error_budget": r.error_budget,
                    "degeneracy_groups": degeneracy_groups,
                    "warnings": warnings,
                    "ports": ports_val.unwrap_or(Value::Null),
                    "solutions": r.solutions.iter().enumerate().map(|(i, s)| {
                        let q_val: Option<f64> = s.eigenvalue.and_then(|[re, im]| {
                            let thresh = 1e-15 * re.abs().max(1.0);
                            (im.abs() > thresh).then(|| re.abs() / (2.0 * im.abs()))
                        });
                        let n_g_val: Option<f64> = scalar_num(&format!("n_g {}", i + 1))
                            .or_else(|| if n_sols == 1 { scalar_num("n_g") } else { None });
                        json!({
                            "index": i,
                            "label": s.label,
                            "value": s.value,
                            "eigenvalue": s.eigenvalue,
                            "Q": q_val,
                            "n_g": n_g_val,
                            "multiplicity": multiplicity[i],
                            "fields": s.fields.iter().map(|f| json!({ "name": f.name, "unit": f.unit, "components": f.components, "n": f.values.len() })).collect::<Vec<_>>(),
                            "cell_fields": s.cell_fields.iter().map(|f| json!({ "name": f.name, "unit": f.unit, "complex": !f.im.is_empty() })).collect::<Vec<_>>(),
                        })
                    }).collect::<Vec<_>>(),
                    "scalars": r.scalars,
                })
            })
            .collect();
        if rows.is_empty() {
            return Err(Error::invalid(match physics {
                Some(p) => format!("there is no result for '{p}' yet; solve first"),
                None => "there are no results yet; solve first".into(),
            }));
        }
        Ok(json!(rows))
    }

    fn result_field(&self, args: &Value) -> R {
        let p = get_str(args, "physics")?;
        let stored = self
            .results
            .get(p)
            .ok_or_else(|| Error::invalid(format!("there is no result for '{p}' yet; solve first")))?;
        let i = args.get("solution").and_then(Value::as_u64).unwrap_or(0) as usize;
        let sol = stored.result.solutions.get(i).ok_or_else(|| {
            Error::invalid(format!("the result has {} solutions; there is no {i}", stored.result.solutions.len()))
        })?;
        let name = get_str(args, "field")?;
        let max = args.get("max_values").and_then(Value::as_u64).unwrap_or(2000).max(1) as usize;
        if let Some(f) = sol.field(name) {
            let stride = f.values.len().div_ceil(max).max(1);
            let values: Vec<f64> = f.values.iter().step_by(stride).copied().collect();
            return Ok(json!({
                "name": f.name,
                "unit": f.unit,
                "components": f.components,
                "n": f.values.len(),
                "stride": stride,
                "values": values,
                "stale": self.is_stale(p),
                "age_s": self.result_age(p),
                "validated": self.validated_json(p)
            }));
        }
        if let Some(cf) = sol.cell_fields.iter().find(|f| f.name == name) {
            let nloc = cf.nloc.max(1);
            let n_cells = cf.re.len() / nloc;
            let stride = n_cells.div_ceil(max).max(1);
            let values: Vec<f64> = (0..n_cells).step_by(stride).map(|c| cf.re[c * nloc]).collect();
            return Ok(json!({
                "name": cf.name,
                "unit": cf.unit,
                "components": ["scalar"],
                "location": "cell",
                "complex": !cf.im.is_empty(),
                "n": n_cells,
                "stride": stride,
                "values": values,
                "stale": self.is_stale(p),
                "age_s": self.result_age(p),
                "validated": self.validated_json(p)
            }));
        }
        Err(Error::invalid(format!(
            "no field '{name}' (the fields are: {}; cell_fields: {})",
            sol.fields.iter().map(|f| f.name.as_str()).collect::<Vec<_>>().join(", "),
            sol.cell_fields.iter().map(|f| f.name.as_str()).collect::<Vec<_>>().join(", ")
        )))
    }

    fn cmd_driven_sparams(&self, args: &Value) -> R {
        let physics = match opt_str(args, "physics") {
            Some(p) => p.to_string(),
            None => {
                let mut candidates: Vec<&str> = self.project.active.iter().map(String::as_str).collect();
                if !candidates.contains(&"ems") {
                    candidates.push("ems");
                }
                candidates
                    .into_iter()
                    .find(|&id| {
                        self.results.get(id).is_some_and(|s| nyx_physics::DrivenPortData::of(&s.result).is_some())
                    })
                    .or_else(|| {
                        self.results
                            .iter()
                            .find(|(_, s)| nyx_physics::DrivenPortData::of(&s.result).is_some())
                            .map(|(k, _)| k.as_str())
                    })
                    .ok_or_else(|| {
                        Error::invalid(
                            "there is no result with driven port S-parameters yet; solve a driven study first",
                        )
                    })?
                    .to_string()
            }
        };
        let stored = self
            .results
            .get(&physics)
            .ok_or_else(|| Error::invalid(format!("there is no result for '{physics}' yet; solve first")))?;
        let mut pd = nyx_physics::DrivenPortData::of(&stored.result).ok_or_else(|| {
            Error::invalid(format!("the latest '{physics}' result contains no driven port S-parameters"))
        })?;
        if let Some(z_ref) = args.get("z_ref_ohm").or_else(|| args.get("z_ref")).filter(|v| !v.is_null()) {
            let rep = nyx_analysis::network_with_params(&stored.result, &json!({ "z_ref_ohm": z_ref }))?;
            pd.s_matrix = rep.s_matrix;
            pd.z0_ohm = rep.z0_ohm;
        }

        let port_groups = driven_port_groups(&stored.result, &pd.ports);
        let src_idx = resolve_incident_port_index(args.get("port"), &pd.ports)?;
        let n_ports = pd.ports.len();
        let n_freqs = pd.freqs_hz.len();
        let mut channel_power: Vec<Vec<f64>> = vec![Vec::with_capacity(n_freqs); n_ports];
        let mut reflectance = Vec::with_capacity(n_freqs);
        let mut transmittance = Vec::with_capacity(n_freqs);

        if let Some(src) = src_idx {
            let src_group = &port_groups[src];
            for mat in pd.s_matrix.iter().take(n_freqs) {
                let mut r_tot = 0.0_f64;
                let mut t_tot = 0.0_f64;
                for (out_idx, out_power) in channel_power.iter_mut().enumerate() {
                    let [re, im] = mat.get(out_idx).and_then(|row| row.get(src)).copied().unwrap_or([0.0, 0.0]);
                    let p_val = re * re + im * im;
                    out_power.push(p_val);
                    if &port_groups[out_idx] == src_group {
                        r_tot += p_val;
                    } else {
                        t_tot += p_val;
                    }
                }
                reflectance.push(r_tot);
                transmittance.push(t_tot);
            }
        }

        let mut channel_power_map = serde_json::Map::new();
        for (name, series) in pd.ports.iter().zip(channel_power) {
            channel_power_map.insert(name.clone(), json!(series));
        }

        Ok(json!({
            "physics": physics,
            "ports": pd.ports,
            "port_groups": port_groups,
            "incident_index": src_idx,
            "incident_port": src_idx.map(|i| pd.ports[i].clone()),
            "freqs_hz": pd.freqs_hz,
            "z0_ohm": pd.z0_ohm,
            "s_matrix": pd.s_matrix,
            "s21_db": s21_db_series(&pd),
            "channel_power": Value::Object(channel_power_map),
            "reflectance": reflectance,
            "transmittance": transmittance,
            "stale": self.is_stale(&physics),
            "age_s": self.result_age(&physics),
            "validated": self.validated_json(&physics),
        }))
    }
}

fn s21_db_series(pd: &nyx_physics::DrivenPortData) -> Value {
    if pd.ports.len() >= 2 {
        let vals: Vec<f64> = pd
            .s_matrix
            .iter()
            .filter_map(|mat| mat.get(1).and_then(|row| row.first()))
            .map(|&[re, im]| {
                let mag = (re * re + im * im).sqrt().max(1e-30);
                20.0 * mag.log10()
            })
            .collect();
        json!(vals)
    } else {
        Value::Null
    }
}

fn driven_port_groups(result: &nyx_physics::SolveResult, ports: &[String]) -> Vec<String> {
    let mut from_diffraction: std::collections::BTreeMap<usize, String> = std::collections::BTreeMap::new();
    let mut by_name: std::collections::BTreeMap<String, String> = std::collections::BTreeMap::new();
    if let Some((_, nyx_physics::Scalar::Text(txt))) = result.scalars.iter().find(|(k, _)| k == "diffraction_channels")
    {
        if let Ok(parsed) = serde_json::from_str::<Value>(txt) {
            if let Some(channels) = parsed.get("channels").and_then(Value::as_array) {
                for ch in channels {
                    if let Some(port_name) = ch.get("port").and_then(Value::as_str) {
                        if let Some(idx) = ch.get("index").and_then(Value::as_u64) {
                            from_diffraction.insert(idx as usize, port_name.to_string());
                        }
                        if let Some(ch_name) = ch.get("name").and_then(Value::as_str) {
                            by_name.insert(ch_name.to_string(), port_name.to_string());
                        }
                    }
                }
            }
        }
    }
    ports
        .iter()
        .enumerate()
        .map(|(i, name)| {
            from_diffraction
                .get(&i)
                .or_else(|| by_name.get(name))
                .cloned()
                .unwrap_or_else(|| name.split_once(':').map(|(base, _)| base).unwrap_or(name).to_string())
        })
        .collect()
}

fn resolve_incident_port_index(port_arg: Option<&Value>, ports: &[String]) -> Result<Option<usize>, Error> {
    let Some(val) = port_arg.filter(|v| !v.is_null()) else {
        return Ok((!ports.is_empty()).then_some(0));
    };
    if let Some(idx) = val.as_u64() {
        let i = idx as usize;
        if i >= ports.len() {
            return Err(Error::invalid(format!("port index {i} out of range (have {} ports)", ports.len())));
        }
        return Ok(Some(i));
    }
    if let Some(name) = val.as_str() {
        if let Some(i) = ports.iter().position(|p| p == name) {
            return Ok(Some(i));
        }
        if !name.contains(':') {
            let prefix = format!("{name}:");
            let matches: Vec<usize> =
                ports.iter().enumerate().filter_map(|(i, p)| p.starts_with(&prefix).then_some(i)).collect();
            if matches.len() == 1 {
                return Ok(Some(matches[0]));
            }
        }
        return Err(Error::invalid(format!("unknown port '{name}'; available ports: {}", ports.join(" | "))));
    }
    Err(Error::invalid("`port` must be a port name string or 0-based port index"))
}

/// The geometry operation an `add_*` command stands for.
fn geom_kind(name: &str) -> Option<&'static str> {
    gd::all().into_iter().find(|d| gd::tool_name(d.kind) == name).map(|d| d.kind)
}
