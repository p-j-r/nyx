// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Sweeps (productivity plan Q6, ADR 87; VVUQ Phase 4 LHS/Sobol QMC streaming §6.4):
//!
//! - **Explicit sweeps (`points` / `series`)**: validates each point one-at-a-time via a temporary scratch
//!   [`Engine`] (eliminating upfront `Vec<Engine>` cloning), then queues one priority-3 job per point on shared
//!   stage caches (`warm` reuse supported).
//! - **Deterministic QMC sweeps (`sampling`: `"lhs"` / `"sobol"`)**: generates deterministic `SplitMix64`
//!   Latin Hypercube Sampling or low-discrepancy Sobol coordinates over parametric geometry/material/study inputs
//!   and streams execution sample-by-sample inside a single priority-3 `Lane::Heavy` job in `O(1)` memory,
//!   incrementally checkpointing solved points and `skipped_invalid_geometry` diagnostics to HDF5 `SweepCheckpoint`
//!   without aborting the ensemble on invalid parameter combinations.

use crate::engine::{Engine, Pending, Purpose};
use crate::jobs::{JobId, JobOutput, Lane};
use crate::qmc::{generate_lhs_unit, generate_sobol_unit, MarginDistribution, QmcMethod, MAX_QMC_SAMPLES};
use crate::queue::QueueOpts;
use crate::store_link::RunOutcome;
use nyx_physics::Error;
use serde_json::{json, Map, Value};
use std::collections::BTreeSet;
use std::sync::Arc;
use std::time::{Duration, Instant};

/// The most points one explicit `points` / `series` request may make: a sweep is a queue of jobs, not a way to start ten thousand.
pub const MAX_POINTS: usize = 500;
/// Strict byte budget (64 MiB) for the in-RAM 2D sweep preview cache (`SweepPreviewCache`).
pub(crate) const SWEEP_PREVIEW_MAX_BYTES: usize = 64 * 1024 * 1024;
const DEFAULT_QMC_SEED: u64 = 0x4E59_585F_514D_4304;

/// Cached `(model, results)` payload for a single 2D sweep point preview.
pub type SweepPreviewPayload =
    (Arc<crate::meshing::MeshedModel>, std::collections::BTreeMap<String, Arc<nyx_physics::SolveResult>>);

#[derive(Clone)]
pub(crate) struct SweepPreviewEntry {
    pub model: Arc<crate::meshing::MeshedModel>,
    pub results: std::collections::BTreeMap<String, Arc<nyx_physics::SolveResult>>,
    pub bytes: usize,
}

/// Bounded FIFO/LRU cache of 2D sweep point solutions keyed by `(sweep_id, point_index)`.
/// Never stores 3D or 2.5D-swept results (`mixed_mesh().dim == 3`), preventing memory bloat.
#[derive(Default)]
pub(crate) struct SweepPreviewCache {
    entries: std::collections::BTreeMap<(u64, usize), SweepPreviewEntry>,
    order: std::collections::VecDeque<(u64, usize)>,
    total_bytes: usize,
}

impl SweepPreviewCache {
    pub fn insert(
        &mut self,
        key: (u64, usize),
        model: Arc<crate::meshing::MeshedModel>,
        results: std::collections::BTreeMap<String, Arc<nyx_physics::SolveResult>>,
    ) {
        if model.mixed_mesh().dim != 2 || results.is_empty() {
            return;
        }
        let bytes = estimate_preview_bytes(&model, &results);
        if bytes > SWEEP_PREVIEW_MAX_BYTES {
            return;
        }
        if let Some(prev) = self.entries.remove(&key) {
            self.total_bytes = self.total_bytes.saturating_sub(prev.bytes);
            self.order.retain(|k| *k != key);
        }
        while self.total_bytes + bytes > SWEEP_PREVIEW_MAX_BYTES {
            let Some(oldest) = self.order.pop_front() else {
                self.total_bytes = 0;
                break;
            };
            if let Some(removed) = self.entries.remove(&oldest) {
                self.total_bytes = self.total_bytes.saturating_sub(removed.bytes);
            }
        }
        self.total_bytes += bytes;
        self.entries.insert(key, SweepPreviewEntry { model, results, bytes });
        self.order.push_back(key);
    }

    pub fn get(&self, key: (u64, usize)) -> Option<SweepPreviewPayload> {
        self.entries.get(&key).map(|e| (e.model.clone(), e.results.clone()))
    }

    pub fn clear(&mut self) {
        self.entries.clear();
        self.order.clear();
        self.total_bytes = 0;
    }

    #[cfg(test)]
    pub fn total_bytes(&self) -> usize {
        self.total_bytes
    }

    #[cfg(test)]
    pub fn len(&self) -> usize {
        self.entries.len()
    }
}

pub(crate) fn estimate_preview_bytes(
    model: &crate::meshing::MeshedModel,
    results: &std::collections::BTreeMap<String, Arc<nyx_physics::SolveResult>>,
) -> usize {
    let mesh = model.mixed_mesh();
    let mesh_bytes = mesh.n_points() * std::mem::size_of::<[f64; 3]>()
        + mesh.n_cells() * (std::mem::size_of::<Vec<u32>>() + 16)
        + mesh.n_facets() * (std::mem::size_of::<Vec<u32>>() + 12)
        + 1024;
    let field_bytes: usize = results
        .values()
        .map(|r| {
            let sol_bytes: usize = r
                .solutions
                .iter()
                .map(|s| {
                    let f: usize = s.fields.iter().map(|f| f.values.len() * 8).sum();
                    let cf: usize = s.cell_fields.iter().map(|c| (c.re.len() + c.im.len()) * 8).sum();
                    f + cf + 256
                })
                .sum();
            sol_bytes + 512
        })
        .sum();
    mesh_bytes + field_bytes
}

impl Engine {
    /// Returns cached 2D sweep preview `(model, results)` for `(sweep, index)` if still within the 64 MiB LRU cache.
    pub fn sweep_point_preview(&self, sweep: u64, index: usize) -> Option<SweepPreviewPayload> {
        self.sweep_previews.get((sweep, index))
    }

    /// Clears all cached 2D sweep previews.
    pub fn clear_sweep_previews(&mut self) {
        self.sweep_previews.clear();
    }
}

pub(crate) struct Point {
    pub label: String,
    pub edits: Vec<Value>,
    pub job: JobId,
    /// what the point came to, once its job was applied
    pub row: Option<Value>,
}

pub(crate) struct Sweep {
    pub name: String,
    pub targets: Vec<String>,
    pub points: Vec<Point>,
    pub qmc_job: Option<JobId>,
    pub qmc_summary: Option<Value>,
    pub qmc_dims: Option<Vec<QmcParamDim>>,
}

#[derive(Clone, Debug)]
pub(crate) struct QmcParamDim {
    pub col_name: String,
    pub cmd: String,
    pub base_args: Map<String, Value>,
    pub field: String,
    pub distribution: MarginDistribution,
}

#[derive(Clone, Debug)]
pub(crate) struct QmcPlan {
    pub method: QmcMethod,
    pub seed: u64,
    pub scramble: bool,
    pub offset: usize,
    pub skip_invalid_geometry: bool,
    pub dims: Vec<QmcParamDim>,
    pub samples: Vec<Vec<f64>>,
}

/// A checked sweep request: explicit points or streaming QMC plan, targets, queue options, and content mesh keys.
pub(crate) struct Prepared {
    asked: Vec<Asked>,
    pub targets: Option<Vec<String>>,
    opts: QueueOpts,
    /// `reuse: "warm"`: each point starts its eigensolves from the modes of the one before (P5b, ADR 96)
    warm: bool,
    pub mesh_keys: Vec<String>,
    checkpoint_path: Option<String>,
    checkpoint_lzf: bool,
    pub sampling: Option<QmcPlan>,
}

impl Prepared {
    pub fn point_count(&self) -> usize {
        match &self.sampling {
            Some(q) => q.samples.len(),
            None => self.asked.len(),
        }
    }

    pub fn is_sampling(&self) -> bool {
        self.sampling.is_some()
    }
}

/// A point as asked for: its label and its edits (`{ "cmd": ..., "args": {...} }`).
struct Asked {
    label: String,
    edits: Vec<Value>,
}

fn asked_points(args: &Value) -> Result<Vec<Asked>, Error> {
    let (points, series) = (args.get("points").filter(|v| !v.is_null()), args.get("series").filter(|v| !v.is_null()));
    match (points, series) {
        (Some(_), Some(_)) => Err(Error::invalid("give `points`, `series`, or `sampling`, not multiple")),
        (None, None) => Err(Error::invalid(
            "give `points` (a list of { label, edits: [{ cmd, args }] }), `series` ({ cmd, args, field, values }), or `sampling`",
        )),
        (Some(p), None) => {
            let list = p.as_array().ok_or_else(|| Error::invalid("`points` is a list"))?;
            list.iter()
                .enumerate()
                .map(|(i, p)| {
                    let edits = p
                        .get("edits")
                        .and_then(Value::as_array)
                        .ok_or_else(|| Error::invalid(format!("point {i}: `edits` is a list of {{ cmd, args }}")))?
                        .clone();
                    let label = p
                        .get("label")
                        .and_then(Value::as_str)
                        .map(String::from)
                        .unwrap_or_else(|| format!("point {i}"));
                    Ok(Asked { label, edits })
                })
                .collect()
        }
        (None, Some(s)) => {
            let cmd = s.get("cmd").and_then(Value::as_str).ok_or_else(|| {
                Error::invalid("`series.cmd` is the edit command to repeat (set_param, set_study ...)")
            })?;
            let field = s
                .get("field")
                .and_then(Value::as_str)
                .ok_or_else(|| Error::invalid("`series.field` is the argument of the command that takes each value"))?;
            let values = s
                .get("values")
                .and_then(Value::as_array)
                .ok_or_else(|| Error::invalid("`series.values` is a list of the values the field takes"))?;
            let base: Map<String, Value> = match s.get("args") {
                None | Some(Value::Null) => Map::new(),
                Some(Value::Object(o)) => o.clone(),
                Some(_) => return Err(Error::invalid("`series.args` is an object")),
            };
            let mut out = Vec::with_capacity(values.len());
            for v in values {
                let mut a = base.clone();
                insert_field_path(&mut a, field, v.clone())?;
                out.push(Asked { label: format!("{field}={v}"), edits: vec![json!({ "cmd": cmd, "args": a })] });
            }
            Ok(out)
        }
    }
}

fn insert_field_path(map: &mut Map<String, Value>, field: &str, value: Value) -> Result<(), Error> {
    if field.is_empty() || field.split('.').any(str::is_empty) {
        return Err(Error::invalid(format!("invalid sweep field path '{field}'")));
    }
    if !field.contains('.') {
        map.insert(field.to_string(), value);
        return Ok(());
    }
    let segs: Vec<&str> = field.split('.').collect();
    let mut cur = map;
    for &seg in &segs[..segs.len() - 1] {
        let entry = cur.entry(seg.to_string()).or_insert_with(|| Value::Object(Map::new()));
        if entry.is_null() {
            *entry = Value::Object(Map::new());
        }
        cur = entry
            .as_object_mut()
            .ok_or_else(|| Error::invalid(format!("sweep field path '{field}': '{seg}' is not a JSON object")))?;
    }
    cur.insert(segs[segs.len() - 1].to_string(), value);
    Ok(())
}

fn parse_qmc_plan(s_val: &Value, allowed: &[String]) -> Result<QmcPlan, Error> {
    let obj = s_val.as_object().ok_or_else(|| Error::invalid("`sampling` must be a JSON object"))?;
    let method = match obj.get("method").filter(|v| !v.is_null()).and_then(Value::as_str) {
        None | Some("lhs") => QmcMethod::Lhs,
        Some("sobol") => QmcMethod::Sobol,
        Some(other) => return Err(Error::invalid(format!("sampling.method must be 'lhs' or 'sobol', not '{other}'"))),
    };
    let n_samples = obj
        .get("n_samples")
        .and_then(Value::as_u64)
        .filter(|&n| (1..=MAX_QMC_SAMPLES as u64).contains(&n))
        .ok_or_else(|| Error::invalid(format!("sampling.n_samples must be an integer in 1..={MAX_QMC_SAMPLES}")))?
        as usize;
    let seed = match obj.get("seed").filter(|v| !v.is_null()) {
        None => DEFAULT_QMC_SEED,
        Some(v) => v.as_u64().ok_or_else(|| Error::invalid("sampling.seed must be a non-negative integer"))?,
    };
    let scramble = obj.get("scramble").and_then(Value::as_bool).unwrap_or(false);
    let offset = obj
        .get("offset")
        .filter(|v| !v.is_null())
        .map(|v| v.as_u64().map(|n| n as usize).ok_or_else(|| Error::invalid("sampling.offset must be an integer")))
        .transpose()?
        .unwrap_or(1);
    let skip_invalid_geometry = obj.get("skip_invalid_geometry").and_then(Value::as_bool).unwrap_or(true);

    let p_arr = obj
        .get("parameters")
        .and_then(Value::as_array)
        .filter(|a| !a.is_empty())
        .ok_or_else(|| Error::invalid("sampling.parameters must be a non-empty array"))?;

    let mut used_cols = BTreeSet::new();
    let mut dims = Vec::with_capacity(p_arr.len());
    for (i, item) in p_arr.iter().enumerate() {
        let po = item
            .as_object()
            .ok_or_else(|| Error::invalid(format!("sampling.parameters[{i}] must be a JSON object")))?;
        let cmd = po.get("cmd").and_then(Value::as_str).unwrap_or("set_param").to_string();
        if !allowed.iter().any(|a| a == &cmd) {
            return Err(Error::invalid(format!(
                "sampling.parameters[{i}]: '{cmd}' is not an edit command a sweep point may execute"
            )));
        }
        let base_args: Map<String, Value> = match po.get("args") {
            None | Some(Value::Null) => Map::new(),
            Some(Value::Object(o)) => o.clone(),
            Some(_) => return Err(Error::invalid(format!("sampling.parameters[{i}].args must be an object"))),
        };
        let field = po.get("field").and_then(Value::as_str).unwrap_or("value").to_string();
        if field.is_empty() || field.split('.').any(str::is_empty) {
            return Err(Error::invalid(format!("sampling.parameters[{i}]: invalid field path '{field}'")));
        }
        let raw_col = po
            .get("name")
            .and_then(Value::as_str)
            .map(String::from)
            .or_else(|| base_args.get("name").and_then(Value::as_str).map(String::from))
            .unwrap_or_else(|| format!("{field}_{i}"));
        let mut col_name = raw_col.clone();
        if !used_cols.insert(col_name.clone()) {
            col_name = format!("{raw_col}_{i}");
            used_cols.insert(col_name.clone());
        }

        let bounds_arr = po.get("bounds").and_then(Value::as_array);
        let min_opt = po
            .get("min")
            .and_then(Value::as_f64)
            .or_else(|| bounds_arr.and_then(|b| b.first().and_then(Value::as_f64)));
        let max_opt =
            po.get("max").and_then(Value::as_f64).or_else(|| bounds_arr.and_then(|b| b.get(1).and_then(Value::as_f64)));

        let dist_kind = po.get("distribution").and_then(Value::as_str).unwrap_or_else(|| {
            if po.contains_key("mean") || po.contains_key("sigma") || po.contains_key("rel_tol") {
                "normal"
            } else {
                "uniform"
            }
        });

        let distribution = match dist_kind {
            "uniform" => {
                let min = min_opt.ok_or_else(|| {
                    Error::invalid(format!(
                        "sampling.parameters[{i}] uniform distribution requires 'min'/'max' or 'bounds'"
                    ))
                })?;
                let max = max_opt.ok_or_else(|| {
                    Error::invalid(format!(
                        "sampling.parameters[{i}] uniform distribution requires 'min'/'max' or 'bounds'"
                    ))
                })?;
                if !min.is_finite() || !max.is_finite() || min > max {
                    return Err(Error::invalid(format!(
                        "sampling.parameters[{i}] uniform bounds must be finite with min <= max, got [{min}, {max}]"
                    )));
                }
                MarginDistribution::Uniform { min, max }
            }
            "normal" => {
                let mean = po.get("mean").and_then(Value::as_f64).filter(|x| x.is_finite()).ok_or_else(|| {
                    Error::invalid(format!("sampling.parameters[{i}] normal distribution requires finite 'mean'"))
                })?;
                let sigma = match (po.get("sigma").and_then(Value::as_f64), po.get("rel_tol").and_then(Value::as_f64)) {
                    (Some(s), _) if s.is_finite() && s >= 0.0 => s,
                    (None, Some(r)) if r.is_finite() && r >= 0.0 => mean.abs() * r,
                    _ => {
                        return Err(Error::invalid(format!(
                            "sampling.parameters[{i}] normal distribution requires non-negative 'sigma' or 'rel_tol'"
                        )))
                    }
                };
                if let (Some(lo), Some(hi)) = (min_opt, max_opt) {
                    if lo > hi {
                        return Err(Error::invalid(format!(
                            "sampling.parameters[{i}] normal clamp min ({lo}) > max ({hi})"
                        )));
                    }
                }
                MarginDistribution::Normal { mean, sigma, min: min_opt, max: max_opt }
            }
            other => {
                return Err(Error::invalid(format!(
                    "sampling.parameters[{i}].distribution must be 'uniform' or 'normal', not '{other}'"
                )))
            }
        };

        dims.push(QmcParamDim { col_name, cmd, base_args, field, distribution });
    }

    let unit_table = match method {
        QmcMethod::Lhs => generate_lhs_unit(n_samples, dims.len(), seed)?,
        QmcMethod::Sobol => generate_sobol_unit(n_samples, dims.len(), seed, scramble, offset)?,
    };
    let samples = unit_table
        .into_iter()
        .map(|row| row.iter().zip(&dims).map(|(&u, d)| d.distribution.map_unit(u)).collect())
        .collect();

    Ok(QmcPlan { method, seed, scramble, offset, skip_invalid_geometry, dims, samples })
}

fn sample_edits_for(dims: &[QmcParamDim], coords: &[f64]) -> Vec<Value> {
    dims.iter()
        .zip(coords)
        .map(|(d, &v)| {
            let mut args = d.base_args.clone();
            let _ = insert_field_path(&mut args, &d.field, json!(v));
            json!({ "cmd": d.cmd, "args": args })
        })
        .collect()
}

fn sample_label_for(idx: usize, dims: &[QmcParamDim], coords: &[f64]) -> String {
    let summary: Vec<String> = dims.iter().zip(coords).take(3).map(|(d, &v)| format!("{}={v}", d.col_name)).collect();
    if dims.len() > 3 {
        format!("qmc-{idx}: {}, ...", summary.join(", "))
    } else {
        format!("qmc-{idx}: {}", summary.join(", "))
    }
}

impl Engine {
    /// A copy of this engine for editing: the project is a copy, the mesher, the registry and the material library are shared. Nothing it does
    /// reaches this engine.
    pub(crate) fn scratch(&self) -> Engine {
        let mut e = Engine::with(self.registry.clone(), self.mesher.clone());
        e.set_base_library_with_hash(self.base_library().clone(), self.base_library_hash().to_string());
        e.project = self.project.clone();
        e.owner = self.owner.clone();
        e.memory_wait_timeout = self.memory_wait_timeout;
        e.path_roots = self.path_roots.clone();
        e.isolate_locked = self.isolate_locked;
        e.offline = self.offline;
        e.headless_cli = self.headless_cli;
        e.cli_output = self.cli_output.clone();
        e
    }

    /// Applies the edits of point `i` to a copy of the project and checks the result. Only commands that change the project are allowed (never
    /// one that replaces it, starts work or writes a file).
    fn point_engine(&self, i: usize, edits: &[Value], allowed: &[String]) -> Result<Engine, Error> {
        let mut e = self.scratch();
        for (j, edit) in edits.iter().enumerate() {
            let at = |what: String| Error::invalid(format!("point {i}, edit {j}: {what}"));
            let cmd = edit
                .get("cmd")
                .and_then(Value::as_str)
                .ok_or_else(|| at("an edit is { \"cmd\": ..., \"args\": {...} }".into()))?;
            if !allowed.iter().any(|a| a == cmd) {
                return Err(at(format!(
                    "'{cmd}' is not an edit a point may make (the commands that change the project, except those that replace it)"
                )));
            }
            let args = edit.get("args").cloned().unwrap_or_else(|| json!({}));
            e.call(cmd, &args).map_err(|err| at(format!("{cmd}: {err}")))?;
        }
        e.project.check(&e.registry).map_err(|err| Error::invalid(format!("point {i}: {err}")))?;
        Ok(e)
    }

    /// The edit commands a point may use (excludes project-replacing and filesystem-path commands).
    fn point_commands(&self) -> Vec<String> {
        const EXCLUDED: &[&str] = &[
            "project_new",
            "project_load",
            "project_open",
            "store_open",
            "open_results",
            "import_gds",
            "import_plc",
            "import_material",
        ];
        self.catalog()
            .into_iter()
            .filter(|c| {
                c.access == crate::commands::Access::Edit
                    && !EXCLUDED.contains(&c.name.as_str())
                    && !schema_has_path_arg(&c.schema)
            })
            .map(|c| c.name)
            .collect()
    }

    pub(crate) fn sweep_command(&mut self, name: &str, args: &Value) -> Result<Value, Error> {
        match name {
            "sweep_run" => self.sweep_run(args),
            "sweep_table" => self.sweep_table(args),
            "sweep_cancel" => {
                let id = sweep_id(args)?;
                let sweep = self.sweeps.get(&id).ok_or_else(|| Error::invalid(format!("no sweep {id}")))?;
                let n = if let Some(qjob) = sweep.qmc_job {
                    if sweep.qmc_summary.is_none() && self.jobs.cancel(qjob) {
                        sweep.points.len()
                    } else {
                        0
                    }
                } else {
                    sweep.points.iter().filter(|p| p.row.is_none()).filter(|p| self.jobs.cancel(p.job)).count()
                };
                Ok(json!({ "sweep": id, "cancelled": n }))
            }
            other => Err(Error::invalid(format!("no command '{other}'"))),
        }
    }

    /// Reads and checks a sweep request without cloning `Vec<Engine>`:
    /// - For explicit `points` / `series`, validates each point via one reusable scratch [`Engine`], records its
    ///   `mesh_key`, and drops the scratch engine before moving on.
    /// - For QMC `sampling` (`lhs` / `sobol`), validates distributions/commands and generates pure numeric coordinates.
    pub(crate) fn sweep_prepare(&self, args: &Value) -> Result<Prepared, Error> {
        let has_sampling = args.get("sampling").is_some_and(|v| !v.is_null());
        let has_points = args.get("points").is_some_and(|v| !v.is_null());
        let has_series = args.get("series").is_some_and(|v| !v.is_null());
        if has_sampling && (has_points || has_series) {
            return Err(Error::invalid("give `points`, `series`, or `sampling`, not multiple"));
        }

        let targets = match args.get("physics") {
            None | Some(Value::Null) => None,
            Some(Value::String(s)) => Some(vec![s.clone()]),
            Some(Value::Array(a)) => Some(a.iter().filter_map(|x| x.as_str().map(String::from)).collect()),
            Some(_) => return Err(Error::invalid("`physics` is a code or a list of codes")),
        };
        let priority = match args.get("priority") {
            None | Some(Value::Null) => 3,
            Some(v) => match v.as_u64() {
                Some(p @ 1..=3) => p as u8,
                _ => return Err(Error::invalid("`priority` is 1, 2 or 3 (3, the default, is for sweeps)")),
            },
        };
        self.check_isolation_args(args)?;
        let memory_wait_timeout_s = crate::queue::memory_wait_timeout_of(args)?;
        let _ = crate::estimate::resolve_memory_wait_timeout(memory_wait_timeout_s, self.memory_wait_timeout)?;
        let mut opts = QueueOpts {
            priority: Some(priority),
            supersede: false,
            hold: args.get("hold").and_then(Value::as_bool).unwrap_or(false),
            isolate: args.get("isolate").and_then(Value::as_bool),
            force: args.get("force").and_then(Value::as_bool).unwrap_or(false),
            shared: args.get("shared").and_then(Value::as_bool),
            warm: None,
            save_fields: crate::queue::save_fields_of(args)?,
            post_analyses: crate::queue::post_analyses_of(args)?,
            memory_wait_timeout_s,
            retain_amr_data: false,
            strict_material_range: None,
            store_fields: crate::queue::store_fields_of(args)?,
            store_field_names: crate::queue::store_field_names_of(args)?,
            store_field_domains: crate::queue::store_field_domains_of(args)?,
            exclude_pml_fields: crate::queue::exclude_pml_fields_of(args)?,
        };
        if self.isolate_locked {
            opts.isolate = Some(true);
            opts.force = false;
        }
        let warm = match args.get("reuse").and_then(Value::as_str) {
            None | Some("none") => false,
            Some("warm") => true,
            Some(other) => return Err(Error::invalid(format!("`reuse` is `none` or `warm`, not '{other}'"))),
        };
        let checkpoint_path = match args.get("checkpoint_path") {
            None | Some(Value::Null) => None,
            Some(Value::String(s)) if !s.trim().is_empty() => {
                if cfg!(not(feature = "hdf5")) {
                    return Err(Error::Unsupported("checkpoint_path requires a build with the `hdf5` feature".into()));
                }
                let p = crate::path_guard::check_path(&self.path_roots, "sweep_run", "checkpoint_path", s)?;
                Some(p.to_string_lossy().into_owned())
            }
            Some(_) => return Err(Error::invalid("`checkpoint_path` must be a non-empty file path string")),
        };
        let checkpoint_lzf = args.get("checkpoint_lzf").and_then(Value::as_bool).unwrap_or(false);

        let allowed = self.point_commands();
        if has_sampling {
            let sampling_val = args.get("sampling").unwrap();
            let qmc = parse_qmc_plan(sampling_val, &allowed)?;
            if self.project.physics.is_empty() {
                return Err(Error::invalid("the project has no physics; add one first (add_physics)"));
            }
            self.library().map_err(|err| Error::invalid(format!("sampling: {err}")))?;
            for t in targets.as_deref().unwrap_or(&[]) {
                if self.project.spec(t).is_none() {
                    return Err(Error::invalid(format!("sampling: the project has no problem for '{t}'")));
                }
            }
            crate::queue::validate_post_analyses(&opts.post_analyses)?;
            return Ok(Prepared {
                asked: Vec::new(),
                targets,
                opts,
                warm: false,
                mesh_keys: Vec::new(),
                checkpoint_path,
                checkpoint_lzf,
                sampling: Some(qmc),
            });
        }

        let asked = asked_points(args)?;
        if asked.is_empty() {
            return Err(Error::invalid("a sweep needs at least one point"));
        }
        if asked.len() > MAX_POINTS {
            return Err(Error::invalid(format!("a sweep has at most {MAX_POINTS} points; split it")));
        }
        // Validate each point one-at-a-time via a temporary scratch engine without retaining Vec<Engine>.
        let mut mesh_keys = Vec::with_capacity(asked.len());
        for (i, a) in asked.iter().enumerate() {
            let e = self.point_engine(i, &a.edits, &allowed)?;
            e.library().map_err(|err| Error::invalid(format!("point {i}: {err}")))?;
            for t in targets.as_deref().unwrap_or(&[]) {
                if e.project.spec(t).is_none() {
                    return Err(Error::invalid(format!("point {i}: the project has no problem for '{t}'")));
                }
            }
            mesh_keys.push(e.mesh_key());
        }
        Ok(Prepared { asked, targets, opts, warm, mesh_keys, checkpoint_path, checkpoint_lzf, sampling: None })
    }

    fn estimate_sweep_disk_output(
        &self,
        targets: &[String],
        opts: &QueueOpts,
        n_pts: usize,
    ) -> Result<(crate::project::StoreFieldsPolicy, u64, String, Option<String>), Error> {
        use crate::project::StoreFieldsPolicy;
        let out_project = self.effective_output_project(&self.project, Some(opts));
        let ws_policy = self.workspace_policy_snapshot();
        let resolved = crate::store_link::resolve_store_fields_policy(
            &out_project,
            opts.store_fields,
            ws_policy.as_ref(),
            true,
            self.headless_cli,
            Self::targets_has_modes(&out_project, targets),
            opts.save_fields,
        );
        let (policy, quota_warn) = self.check_workspace_quota(&out_project, targets, resolved)?;
        let cells = self.model().map(|m| m.mesh().n_cells() as u64).unwrap_or(2_000);
        let n_phys = targets.len().max(1) as u64;
        let per_point_bytes: u64 = match policy {
            StoreFieldsPolicy::None => 0,
            StoreFieldsPolicy::Scalars => 32 * 1024,
            StoreFieldsPolicy::Fields => cells.saturating_mul(128).saturating_mul(n_phys).max(64 * 1024),
        };
        let total_bytes = per_point_bytes.saturating_mul(n_pts as u64);
        let size_label = if total_bytes == 0 {
            "0 MB".to_string()
        } else if total_bytes < 100_000 {
            "0.1 MB".to_string()
        } else if total_bytes < 1_000_000_000 {
            format!("{:.1} MB", total_bytes as f64 / 1e6)
        } else {
            format!("{:.2} GB", total_bytes as f64 / 1e9)
        };
        let msg = format!(
            "estimated sweep disk output: {size_label} ({}); pass store_fields='none' for 0 MB HDF5",
            policy.as_str()
        );
        if let Some(sink) = &self.progress_sink {
            sink(&msg);
        }
        eprintln!("{msg}");
        femcore::progress::note(msg.clone());
        Ok((policy, total_bytes, msg, quota_warn))
    }

    fn sweep_run(&mut self, args: &Value) -> Result<Value, Error> {
        let Prepared { asked, targets, opts, warm, mesh_keys: _, checkpoint_path, checkpoint_lzf, sampling } =
            self.sweep_prepare(args)?;
        if let Some(qmc) = sampling {
            return self.sweep_run_qmc(args, qmc, targets, &opts, checkpoint_path, checkpoint_lzf);
        }

        let n_pts = asked.len();
        let targets_pre = targets.clone().unwrap_or_else(|| self.default_targets());
        let (est_policy, est_bytes, est_msg, quota_warn) =
            self.estimate_sweep_disk_output(&targets_pre, &opts, n_pts)?;
        let cells: Vec<std::sync::Arc<crate::reuse::WarmCell>> =
            (0..n_pts).map(|_| crate::reuse::WarmCell::new()).collect();
        // a host that records (the MCP server) gets its workflow before the first run, as a solve does
        if self.should_auto_store() {
            self.save_to_workspace(None)?;
        }
        self.next_sweep += 1;
        let id = self.next_sweep;
        let allowed = self.point_commands();
        let mut points: Vec<Point> = vec![];
        let mut resolved = vec![];
        for (i, a) in asked.into_iter().enumerate() {
            let e = self.point_engine(i, &a.edits, &allowed)?;
            // a warm sweep links each point to the one before: its modes are this point's start block (the first point only records)
            let mut point_opts = opts.clone();
            if warm {
                let source = match points.last() {
                    Some(prev) => {
                        crate::reuse::WarmSource::Cell { cell: cells[i - 1].clone(), job: prev.job, index: i - 1 }
                    }
                    None => crate::reuse::WarmSource::Cold,
                };
                point_opts.warm = Some(crate::reuse::WarmLink { source, mine: cells[i].clone(), index: i });
            }
            match self.submit_solve(Some(&e), targets.clone(), &point_opts, Purpose::Point { sweep: id, index: i }) {
                Ok(job) => {
                    resolved = targets.clone().unwrap_or_else(|| e.default_targets());
                    points.push(Point { label: a.label, edits: a.edits, job, row: None });
                }
                Err(err) => {
                    // nothing of a failed request stays: what was submitted is cancelled and forgotten
                    for p in &points {
                        self.jobs.cancel(p.job);
                        self.pending.remove(&p.job);
                    }
                    return Err(Error::invalid(format!("point {i}: {err}")));
                }
            }
        }
        let name = args.get("name").and_then(Value::as_str).map(String::from).unwrap_or_else(|| format!("sweep {id}"));
        let listed: Vec<Value> =
            points.iter().enumerate().map(|(i, p)| json!({ "index": i, "label": p.label, "job": p.job })).collect();
        // what the sweep is expected to take, from the present mesh and the solves this machine has run (L3): the points are solved one at a time;
        // a sweep that changes the geometry or the mesh meshes every point anew, so this is the size of one point at the mesh that is current now
        let cost = self.model().map(|m| {
            let per_point = self.cost_json(&resolved, m.mesh().dim() as u8, m.mesh().n_cells() as u64);
            let seconds = per_point["solve"]["seconds"].as_f64().map(|s| s * listed.len() as f64);
            json!({ "per_point": per_point, "points": listed.len(), "seconds_estimate": seconds })
        });
        self.sweeps.insert(
            id,
            Sweep { name: name.clone(), targets: resolved, points, qmc_job: None, qmc_summary: None, qmc_dims: None },
        );
        let mut out = json!({
            "sweep": id, "name": name, "points": listed, "cost": cost,
            "disk_estimate": { "bytes": est_bytes, "store_fields": est_policy.as_str(), "points": n_pts, "message": est_msg },
            "note": "the points are queued at their priority and run one at a time; sweep_table shows them as they finish, and the current project and results are not touched",
        });
        if let Some(qw) = quota_warn {
            out["warnings"] = json!([qw]);
        }
        Ok(out)
    }

    fn sweep_run_qmc(
        &mut self,
        args: &Value,
        qmc: QmcPlan,
        targets: Option<Vec<String>>,
        opts: &QueueOpts,
        checkpoint_path: Option<String>,
        checkpoint_lzf: bool,
    ) -> Result<Value, Error> {
        let resolved_targets = targets.unwrap_or_else(|| self.default_targets());
        let n_qmc_samples = qmc.samples.len();
        let (est_policy, est_bytes, est_msg, quota_warn) =
            self.estimate_sweep_disk_output(&resolved_targets, opts, n_qmc_samples)?;
        if self.should_auto_store() {
            self.save_to_workspace(None)?;
        }
        self.next_sweep += 1;
        let id = self.next_sweep;
        let name = args.get("name").and_then(Value::as_str).map(String::from).unwrap_or_else(|| format!("sweep {id}"));
        let allowed = self.point_commands();
        let chain = resolved_targets.clone();
        let mut submit =
            self.submission(&format!("qmc sweep {id}: {}", chain.join(", ")), Lane::Heavy, opts, &format!("qmc:{id}"));
        submit.priority = opts.priority.unwrap_or(3).clamp(1, 3);

        let base_project = self.project.clone();
        let registry = self.registry.clone();
        let mesher = self.mesher.clone();
        let base_library = self.base_library().clone();
        let stages = self.stages.clone();
        let retain_amr_data = opts.retain_amr_data || base_project.mesh.retain_amr_data;
        let post_analyses = opts.post_analyses.clone();
        let explicit_isolate = self.isolate_locked || opts.isolate == Some(true);
        let want_worker = self.isolate_locked || opts.isolate.unwrap_or(self.isolate_default);
        let worker_exe = if want_worker {
            let why_not = if self.worker.is_none() {
                Some("this engine has no worker program (`Engine::set_worker`: nyx and nyx-mcp use themselves)")
            } else if !self.isolable {
                Some("this engine has a registry or mesher of its own, which a worker process cannot rebuild")
            } else if cfg!(not(feature = "hdf5")) {
                Some("this build has no HDF5 support, which the worker needs to hand its results back")
            } else {
                None
            };
            match (why_not, self.worker.clone()) {
                (None, Some(w)) => Some(w),
                (Some(why), _) if explicit_isolate => {
                    return Err(Error::invalid(format!("`isolate` is not possible: {why}")));
                }
                _ => None,
            }
        } else {
            None
        };
        let opts_isolate = opts.isolate;
        let job_root = self.job_root();
        let qmc_for_job = qmc.clone();
        let ckpt_for_job = checkpoint_path.clone();
        let path_roots = self.path_roots.clone();
        let isolate_locked = self.isolate_locked;
        let offline = self.offline;
        let history = Arc::clone(&self.history);
        let memory_probe = Arc::clone(&self.memory_probe);
        let memory_ceiling = self.memory_ceiling;
        let wait_timeout =
            crate::estimate::resolve_memory_wait_timeout(opts.memory_wait_timeout_s, self.memory_wait_timeout)?;
        let force = opts.force && !isolate_locked;

        let job_id = self.jobs.submit(submit, move |progress| {
            run_streaming_qmc_job(
                progress,
                qmc_for_job,
                chain,
                base_project,
                registry,
                mesher,
                base_library,
                stages,
                allowed,
                post_analyses,
                retain_amr_data,
                ckpt_for_job,
                checkpoint_lzf,
                path_roots,
                isolate_locked,
                offline,
                history,
                memory_probe,
                memory_ceiling,
                wait_timeout,
                force,
                worker_exe,
                opts_isolate,
                job_root,
            )
        });
        self.pending.insert(job_id, Pending::QmcSweep { sweep: id });

        let mut points = Vec::with_capacity(qmc.samples.len());
        let mut listed = Vec::with_capacity(qmc.samples.len());
        for (i, coords) in qmc.samples.iter().enumerate() {
            let label = sample_label_for(i, &qmc.dims, coords);
            let edits = sample_edits_for(&qmc.dims, coords);
            listed.push(json!({ "index": i, "label": label, "params": coords, "job": job_id }));
            points.push(Point { label, edits, job: job_id, row: None });
        }

        self.sweeps.insert(
            id,
            Sweep {
                name: name.clone(),
                targets: resolved_targets,
                points,
                qmc_job: Some(job_id),
                qmc_summary: None,
                qmc_dims: Some(qmc.dims.clone()),
            },
        );

        let dim_meta: Vec<Value> =
            qmc.dims.iter().map(|d| json!({ "name": d.col_name, "cmd": d.cmd, "field": d.field })).collect();
        let mut out = json!({
            "sweep": id,
            "name": name,
            "points": listed,
            "checkpoint_path": checkpoint_path,
            "disk_estimate": { "bytes": est_bytes, "store_fields": est_policy.as_str(), "points": n_qmc_samples, "message": est_msg },
            "sampling": {
                "method": qmc.method.as_str(),
                "n_samples": qmc.samples.len(),
                "seed": qmc.seed,
                "scramble": qmc.scramble,
                "offset": qmc.offset,
                "skip_invalid_geometry": qmc.skip_invalid_geometry,
                "parameters": dim_meta,
            },
            "note": "QMC sweep streams one sample at a time on the heavy lane; use sweep_table with wait_s to collect results and skipped_invalid_geometry counts",
        });
        if let Some(qw) = quota_warn {
            out["warnings"] = json!([qw]);
        }
        Ok(out)
    }

    pub(crate) fn apply_qmc_sweep(&mut self, sweep: u64, outcome: Result<JobOutput, Error>) -> Result<Value, Error> {
        match outcome {
            Ok(JobOutput::QmcSweep(summary)) => {
                if let Some(sw) = self.sweeps.get_mut(&sweep) {
                    if let Some(rows) = summary.get("rows").and_then(Value::as_array) {
                        for (i, row) in rows.iter().enumerate() {
                            if let Some(pt) = sw.points.get_mut(i) {
                                pt.row = Some(row.clone());
                            }
                        }
                    }
                    sw.qmc_summary = Some(summary.clone());
                }
                Ok(summary)
            }
            Ok(_) => Err(Error::invalid("QMC sweep job returned an unexpected JobOutput variant")),
            Err(e) => Err(e),
        }
    }

    pub(crate) fn sweep_table(&mut self, args: &Value) -> Result<Value, Error> {
        let Some(id) = args.get("sweep").filter(|v| !v.is_null()) else {
            return Ok(json!(self
                .sweeps
                .iter()
                .map(|(id, s)| {
                    let done = s.points.iter().filter(|p| p.row.is_some()).count();
                    json!({ "sweep": id, "name": s.name, "points": s.points.len(), "applied": done })
                })
                .collect::<Vec<_>>()));
        };
        let id = id.as_u64().ok_or_else(|| Error::invalid("`sweep` must be a non-negative integer (>= 0)"))?;
        let wait = match args.get("wait_s") {
            None | Some(Value::Null) => Duration::ZERO,
            Some(v) => {
                let t = v
                    .as_f64()
                    .filter(|t| *t >= 0.0 && t.is_finite())
                    .ok_or_else(|| Error::invalid("`wait_s` must be a finite non-negative number of seconds"))?;
                Duration::try_from_secs_f64(t)
                    .map(|d| d.min(Duration::from_secs(86_400)))
                    .map_err(|_| Error::invalid("`wait_s` overflows Duration"))?
            }
        };
        let (qmc_job_opt, jobs): (Option<JobId>, Vec<JobId>) = {
            let sw = self.sweeps.get(&id).ok_or_else(|| Error::invalid(format!("no sweep {id}")))?;
            (sw.qmc_job, sw.points.iter().filter(|p| p.row.is_none()).map(|p| p.job).collect())
        };
        let deadline = Instant::now() + wait;
        if let Some(qjob) = qmc_job_opt {
            if self.pending.contains_key(&qjob) {
                let outcome = if !wait.is_zero() {
                    self.jobs.wait_timeout(qjob, deadline.saturating_duration_since(Instant::now()))
                } else {
                    self.jobs.try_take(qjob)
                };
                if let Some(o) = outcome {
                    let _ = self.apply(qjob, o);
                }
            }
        } else {
            for job in jobs {
                if !self.pending.contains_key(&job) {
                    continue;
                }
                let outcome = if !wait.is_zero() {
                    self.jobs.wait_timeout(job, deadline.saturating_duration_since(Instant::now()))
                } else {
                    self.jobs.try_take(job)
                };
                if let Some(o) = outcome {
                    let _ = self.apply(job, o);
                }
            }
        }
        let sweep = &self.sweeps[&id];
        let mut rows = vec![];
        for (i, p) in sweep.points.iter().enumerate() {
            rows.push(match &p.row {
                Some(r) => r.clone(),
                None => {
                    let live = self.queue_entry(p.job).unwrap_or_else(|| json!({ "job": p.job }));
                    json!({ "index": i, "label": p.label, "edits": p.edits, "job": p.job, "state": live["state"], "stage": live["stage"] })
                }
            });
        }
        let finished = sweep.points.iter().filter(|p| p.row.is_some()).count();
        let mut resp = json!({
            "sweep": id, "name": sweep.name, "physics": sweep.targets,
            "points": rows, "finished": finished, "total": sweep.points.len(), "complete": finished == sweep.points.len(),
        });
        if let Some(ref summary) = sweep.qmc_summary {
            if let Some(obj) = resp.as_object_mut() {
                for key in
                    ["skipped_invalid_geometry", "skipped_points", "checkpoint_path", "solved", "failed", "cancelled"]
                {
                    if let Some(val) = summary.get(key) {
                        obj.insert(key.to_string(), val.clone());
                    }
                }
            }
        }
        Ok(resp)
    }

    /// Applies a finished point: records its run, keeps its numbers in the table and drops its result. The engine's own results and mesh are
    /// never replaced by a point.
    pub(crate) fn apply_point(
        &mut self,
        id: JobId,
        sweep: u64,
        index: usize,
        project: crate::project::Project,
        store_fields: crate::project::StoreFieldsPolicy,
        outcome: Result<JobOutput, Error>,
    ) -> Result<Value, Error> {
        let seconds = self.jobs.info(id).map(|i| i.seconds).unwrap_or(0.0);
        let mut log = self.jobs.log(id);
        let mut metrics = Map::new();
        let mut reuse: Option<Value> = None;
        let mut pt_fields_saved = true;
        let mut pt_post_analyses: Vec<Value> = Vec::new();
        let (state, error, run, numbers, dofs, cells, mesh_hash) = match outcome {
            Ok(JobOutput::Solved {
                model,
                models,
                results,
                failed,
                worker,
                reuse: reuse_of,
                fields_saved,
                post_analyses,
                staged_h5,
                ..
            }) => {
                reuse = reuse_of;
                pt_fields_saved = fields_saved;
                pt_post_analyses = post_analyses;
                let (mesh, own_meshes_arc) = {
                    let refs: Vec<(String, &nyx_physics::SolveResult)> =
                        results.iter().map(|r| (r.physics.clone(), r)).collect();
                    crate::meshing::snapshot_mixed_mesh(&model, &refs, &models)
                };
                for r in &results {
                    log.extend(r.log.iter().map(|l| format!("{}: {l}", r.physics)));
                }
                let mut numbers = Map::new();
                let mut dofs = Map::new();
                for r in &results {
                    let nums: Map<String, Value> =
                        crate::convergence::numbers(r).into_iter().map(|(k, v)| (k, json!(v))).collect();
                    numbers.insert(r.physics.clone(), Value::Object(nums));
                    dofs.insert(r.physics.clone(), json!(r.dofs));
                }
                let cells = model.mesh().n_cells();
                let mesh_hash = model.canonical_blake3().to_string();
                if let Some(r) = results.last() {
                    for (k, v) in crate::store_link::metrics_of(r) {
                        metrics.insert(k, json!(v));
                    }
                }
                match failed {
                    Some(e) => {
                        log.push(format!("stopped: {e}"));
                        drop(staged_h5);
                        let run = self
                            .record_point_with_staged_h5(
                                &project,
                                RunOutcome::Failed(&e),
                                seconds,
                                &log,
                                Some(mesh),
                                Some(&model),
                                &models,
                                &own_meshes_arc,
                                reuse.as_ref(),
                                store_fields,
                                fields_saved,
                                &[],
                                None,
                            )
                            .unwrap_or_else(|err| json!({ "error": err.to_string() }));
                        ("failed", Some(e.to_string()), run, numbers, dofs, Some(cells), Some(mesh_hash))
                    }
                    None => {
                        self.learn(&project, &results, cells as u64, model.mesh().dim() as u8, &worker);
                        let run_res = self.record_point_with_staged_h5(
                            &project,
                            RunOutcome::Solved(&results),
                            seconds,
                            &log,
                            Some(mesh),
                            Some(&model),
                            &models,
                            &own_meshes_arc,
                            reuse.as_ref(),
                            store_fields,
                            fields_saved,
                            &pt_post_analyses,
                            staged_h5.as_deref().map(|s| (s.path(), s.fields_saved())),
                        );
                        drop(staged_h5);
                        let run = run_res?;
                        if fields_saved && model.mixed_mesh().dim == 2 && !results.is_empty() {
                            let map = results.into_iter().map(|r| (r.physics.clone(), Arc::new(r))).collect();
                            self.sweep_previews.insert((sweep, index), model, map);
                        }
                        ("done", None, run, numbers, dofs, Some(cells), Some(mesh_hash))
                    }
                }
            }
            Ok(_) => (
                "failed",
                Some("a job returned something its kind does not produce".to_string()),
                Value::Null,
                Map::new(),
                Map::new(),
                None,
                None,
            ),
            Err(e) => {
                // a point cancelled before it started never ran: it leaves no record
                let never_ran = matches!(e, Error::Cancelled) && log.is_empty() && seconds == 0.0;
                let run = if never_ran {
                    Value::Null
                } else {
                    let empty_models = std::collections::BTreeMap::new();
                    let empty_meshes = std::collections::BTreeMap::new();
                    self.record_point_with_staged_h5(
                        &project,
                        RunOutcome::Failed(&e),
                        seconds,
                        &log,
                        None,
                        None,
                        &empty_models,
                        &empty_meshes,
                        None,
                        store_fields,
                        false,
                        &[],
                        None,
                    )
                    .unwrap_or_else(|err| json!({ "error": err.to_string() }))
                };
                let state = if matches!(e, Error::Cancelled) { "cancelled" } else { "failed" };
                (state, Some(e.to_string()), run, Map::new(), Map::new(), None, None)
            }
        };
        let (label, edits) = match self.sweeps.get(&sweep).and_then(|s| s.points.get(index)) {
            Some(p) => (p.label.clone(), p.edits.clone()),
            None => (format!("point {index}"), vec![]),
        };
        let row = json!({
            "index": index, "label": label, "edits": edits, "job": id, "state": state, "error": error,
            "numbers": numbers, "metrics": metrics, "unknowns": dofs, "cells": cells, "mesh_hash": mesh_hash, "seconds": seconds, "run": run,
        });
        let mut row = row;
        if let Some(r) = reuse {
            row["reuse"] = r;
        }
        if !pt_fields_saved {
            row["fields_saved"] = json!(false);
        }
        if !pt_post_analyses.is_empty() {
            row["post_analyses"] = json!(pt_post_analyses);
        }
        if let Some(p) = self.sweeps.get_mut(&sweep).and_then(|s| s.points.get_mut(index)) {
            p.row = Some(row.clone());
        }
        Ok(row)
    }

    #[allow(clippy::too_many_arguments)]
    fn record_point_with_staged_h5(
        &mut self,
        project: &crate::project::Project,
        outcome: RunOutcome,
        seconds: f64,
        log: &[String],
        mesh: Option<std::sync::Arc<femcore::mesh::MixedDiscretisation>>,
        model: Option<&std::sync::Arc<crate::meshing::MeshedModel>>,
        own_models: &std::collections::BTreeMap<String, std::sync::Arc<crate::meshing::MeshedModel>>,
        own_meshes: &std::collections::BTreeMap<String, std::sync::Arc<femcore::mesh::MixedDiscretisation>>,
        reuse: Option<&Value>,
        policy: crate::project::StoreFieldsPolicy,
        fields_saved: bool,
        post_analyses: &[Value],
        staged_h5: Option<(&std::path::Path, bool)>,
    ) -> Result<Value, Error> {
        let script = self.script.clone();
        match self.link.as_mut() {
            None => Ok(Value::Null),
            Some(l) => {
                l.script = script;
                let own_models_ref: std::collections::BTreeMap<String, &crate::meshing::MeshedModel> =
                    own_models.iter().map(|(k, m)| (k.clone(), m.as_ref())).collect();
                let own_meshes_ref: std::collections::BTreeMap<String, &femcore::mesh::MixedDiscretisation> =
                    own_meshes.iter().map(|(k, m)| (k.clone(), m.as_ref())).collect();
                match l.record_point_with_staged_h5(
                    project,
                    outcome,
                    seconds,
                    log,
                    mesh.as_deref(),
                    model.map(|m| m.as_ref()),
                    &own_models_ref,
                    &own_meshes_ref,
                    reuse,
                    policy,
                    fields_saved,
                    post_analyses,
                    staged_h5,
                    None,
                ) {
                    Ok(r) => Ok(json!({ "id": r.id, "version": r.version, "status": r.status })),
                    Err(e) if e.to_string().starts_with("quota_exceeded:") => Err(e),
                    Err(e) => Ok(json!({ "error": e.to_string() })),
                }
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn run_streaming_qmc_job(
    progress: Arc<femcore::progress::Progress>,
    qmc: QmcPlan,
    chain: Vec<String>,
    base_project: crate::project::Project,
    registry: nyx_physics::Registry,
    mesher: Arc<dyn crate::meshing::Mesher>,
    base_library: Arc<femcore::material::Library>,
    stages: Arc<crate::queue::Stages>,
    allowed: Vec<String>,
    post_analyses: Vec<Value>,
    retain_amr_data: bool,
    checkpoint_path: Option<String>,
    checkpoint_lzf: bool,
    path_roots: Vec<std::path::PathBuf>,
    isolate_locked: bool,
    offline: bool,
    history: Arc<crate::estimate::History>,
    memory_probe: crate::estimate::MemoryProbe,
    memory_ceiling: Option<u64>,
    wait_timeout: Option<f64>,
    force: bool,
    worker_exe: Option<std::path::PathBuf>,
    opts_isolate: Option<bool>,
    job_root: Option<std::path::PathBuf>,
) -> Result<JobOutput, Error> {
    let n_samples = qmc.samples.len();
    let mut rows = Vec::with_capacity(n_samples);
    let mut skipped_records = Vec::new();
    let mut n_skipped = 0usize;
    let mut n_solved = 0usize;
    let mut n_failed = 0usize;
    let mut n_cancelled = 0usize;

    #[cfg(feature = "hdf5")]
    let col_names: Vec<String> = qmc.dims.iter().map(|d| d.col_name.clone()).collect();
    #[cfg(feature = "hdf5")]
    let mut ckpt: Option<nyx_storage::SweepCheckpoint> = None;
    #[cfg(feature = "hdf5")]
    let mut pending_skipped: Vec<nyx_storage::SkippedSweepPoint> = Vec::new();
    #[cfg(not(feature = "hdf5"))]
    let _ = checkpoint_lzf;

    for (idx, coords) in qmc.samples.iter().enumerate() {
        let label = sample_label_for(idx, &qmc.dims, coords);
        let edits = sample_edits_for(&qmc.dims, coords);

        if progress.is_cancelled() {
            n_cancelled += 1;
            rows.push(json!({
                "index": idx, "label": label, "params": coords, "edits": edits,
                "state": "cancelled", "error": "cancelled"
            }));
            continue;
        }

        let _stage = femcore::progress::stage(format!("qmc sample {}/{n_samples}", idx + 1));
        let t_sample = Instant::now();

        // Build ONE scratch Engine per sample and drop it right after solving/skipping (`O(1)` memory).
        let mut sample_eng = Engine::with(registry.clone(), mesher.clone());
        sample_eng.set_base_library_arc(base_library.clone());
        sample_eng.project = base_project.clone();
        sample_eng.path_roots = path_roots.clone();
        sample_eng.isolate_locked = isolate_locked;
        sample_eng.offline = offline;

        let pre_check: Result<_, Error> = (|| {
            for edit in &edits {
                let cmd =
                    edit.get("cmd").and_then(Value::as_str).ok_or_else(|| Error::invalid("missing QMC edit cmd"))?;
                if !allowed.iter().any(|a| a == cmd) {
                    return Err(Error::invalid(format!("'{cmd}' is not an edit command")));
                }
                let args = edit.get("args").cloned().unwrap_or_else(|| json!({}));
                sample_eng.call(cmd, &args)?;
            }
            sample_eng.project.check(&sample_eng.registry)?;
            let library = sample_eng.library()?;
            let mesh_key = sample_eng.mesh_key();
            let model = match stages.mesh(&mesh_key) {
                Some(m) => m,
                None => {
                    let sizing = sample_eng.sizing();
                    let m = Arc::new(crate::meshing::mesh_project(
                        mesher.as_ref(),
                        &sample_eng.project,
                        &sample_eng.project.mesh,
                        sizing.as_ref(),
                    )?);
                    // Validate Exchange Mesh AND MixedDiscretisation integrity before accepting geometry.
                    nyx_physics::check_mesh(m.mesh())?;
                    m.prepared().check_and_mixed()?;
                    stages.put_mesh(&mesh_key, &m);
                    m
                }
            };
            Ok((model, library))
        })();

        let (model, library) = match pre_check {
            Ok(pair) => pair,
            Err(err) => {
                if qmc.skip_invalid_geometry {
                    let reason = err.to_string();
                    n_skipped += 1;
                    let sk_json = json!({
                        "index": idx,
                        "label": label,
                        "params": coords,
                        "reason": reason,
                        "status": "skipped_invalid_geometry",
                    });
                    skipped_records.push(sk_json);
                    #[cfg(feature = "hdf5")]
                    {
                        let rec = nyx_storage::SkippedSweepPoint {
                            index: idx,
                            label: label.clone(),
                            params: coords.clone(),
                            reason: reason.clone(),
                        };
                        if let Some(ref c) = ckpt {
                            c.record_skipped(&rec)
                                .map_err(|e| Error::invalid(format!("checkpoint skipped write: {e}")))?;
                        } else {
                            pending_skipped.push(rec);
                        }
                    }
                    rows.push(json!({
                        "index": idx,
                        "label": label,
                        "params": coords,
                        "edits": edits,
                        "state": "skipped_invalid_geometry",
                        "reason": reason,
                        "seconds": t_sample.elapsed().as_secs_f64(),
                    }));
                    continue;
                } else {
                    return Err(err);
                }
            }
        };

        let est = history.estimate_for_order(
            &crate::estimate::chain_key_for_project(&sample_eng.project, &chain),
            model.mesh().dim() as u8,
            model.mesh().n_cells() as u64,
            crate::estimate::chain_order_for_project(&sample_eng.project, &chain),
        );
        if let Some(est) = &est {
            crate::estimate::admit_with_ceiling(est, force, &memory_probe, &progress, wait_timeout, memory_ceiling)?;
        } else if let Some(cold) =
            crate::estimate::analytical_cold_start_estimate(&sample_eng.project, &chain, model.mesh())
        {
            crate::estimate::admit_cold_start(&cold, force, &memory_probe, &progress, memory_ceiling)?;
        }

        let use_worker = worker_exe.as_ref().filter(|_| {
            !crate::engine::can_use_local_fast_path(
                &sample_eng.project,
                &chain,
                model.mesh(),
                isolate_locked,
                opts_isolate,
            )
        });
        let (solved_model, results, failed, pt_post_analyses, worker_run) = if let Some(worker) = use_worker {
            let spec = crate::worker::RemoteSpec {
                worker: worker.clone(),
                project_json: sample_eng.project.to_json(),
                materials: crate::worker::material_texts_for_project(&sample_eng.project, &library),
                targets: chain.clone(),
                warm: None,
                save_fields: false,
                post_analyses: post_analyses.clone(),
                retain_amr_data,
                path_roots: path_roots.clone(),
                job_root: job_root.clone(),
                seed: None,
            };
            let done = crate::worker::run_remote(&spec, &progress)?;
            if done.failed.is_none() && !done.results.is_empty() {
                if let Some(peak_working_set) = done.run.peak_working_set {
                    let chain_key = crate::estimate::chain_key_for_project(&sample_eng.project, &chain);
                    history.add(crate::estimate::Row {
                        chain: chain_key,
                        dim: model.mesh().dim() as u8,
                        cells: model.mesh().n_cells() as u64,
                        dofs: done.results.iter().map(|(_, r)| r.dofs as u64).max().unwrap_or(0),
                        peak_working_set,
                        peak_commit: done.run.peak_commit.unwrap_or(0),
                        seconds: done.results.iter().map(|(_, r)| r.seconds).sum(),
                        order: crate::estimate::chain_order_for_project(&sample_eng.project, &chain),
                    });
                }
            }
            let order: Vec<String> = crate::solve::project_solve_order(
                &registry,
                &sample_eng.project,
                Some(&library),
                &chain.iter().map(String::as_str).collect::<Vec<_>>(),
            )
            .unwrap_or_else(|_| chain.clone());
            let mut stored = done.results;
            stored.sort_by_key(|(code, _)| order.iter().position(|o| o == code).unwrap_or(usize::MAX));
            let res_vec: Vec<nyx_physics::SolveResult> = stored.into_iter().map(|(_, r)| r).collect();
            (model, res_vec, done.failed, done.post_analyses, Some(done.run))
        } else {
            let (solved_model, mut results, failed) = crate::solve::run_chain_partial_amr_opts(
                &registry,
                &sample_eng.project,
                model,
                &chain,
                &library,
                Arc::clone(&progress),
                retain_amr_data,
                false,
                !post_analyses.is_empty(),
            );
            let mut pt_post_analyses = Vec::new();
            if failed.is_none() && !post_analyses.is_empty() {
                let solve_keys = sample_eng.problem_keys();
                let mesh_key = sample_eng.mesh_key();
                let mut tmp = Engine::with(registry.clone(), mesher.clone());
                tmp.set_base_library_arc(base_library.clone());
                tmp.project = sample_eng.project.clone();
                tmp.path_roots = path_roots.clone();
                tmp.isolate_locked = isolate_locked;
                tmp.offline = offline;
                tmp.model = Some((mesh_key, solved_model.clone()));
                let now = Instant::now();
                for res in std::mem::take(&mut results) {
                    let p_code = res.physics.clone();
                    let k_code = solve_keys.get(&p_code).cloned().unwrap_or_default();
                    tmp.results.insert(
                        p_code,
                        crate::engine::Stored {
                            result: Arc::new(res),
                            key: k_code,
                            job: 0,
                            at: now,
                            model: solved_model.clone(),
                            run: None,
                        },
                    );
                }
                pt_post_analyses = tmp.run_post_analyses(&post_analyses, &chain)?;
                let mut restored: Vec<nyx_physics::SolveResult> = tmp
                    .results
                    .into_values()
                    .map(|st| Arc::try_unwrap(st.result).unwrap_or_else(|a| (*a).clone()))
                    .collect();
                let order: Vec<String> = crate::solve::project_solve_order(
                    &registry,
                    &sample_eng.project,
                    Some(&library),
                    &chain.iter().map(String::as_str).collect::<Vec<_>>(),
                )
                .unwrap_or_else(|_| chain.clone());
                restored.sort_by_key(|res| order.iter().position(|o| o == &res.physics).unwrap_or(usize::MAX));
                results = restored;
            }
            (solved_model, results, failed, pt_post_analyses, None)
        };

        let cells = solved_model.mesh().n_cells();
        let mesh_hash = solved_model.canonical_blake3().to_string();
        let mut numbers = Map::new();
        let mut dofs = Map::new();
        for r in &results {
            let nums: Map<String, Value> =
                crate::convergence::numbers(r).into_iter().map(|(k, v)| (k, json!(v))).collect();
            numbers.insert(r.physics.clone(), Value::Object(nums));
            dofs.insert(r.physics.clone(), json!(r.dofs));
        }
        let mut metrics = Map::new();
        if let Some(r) = results.last() {
            for (k, v) in crate::store_link::metrics_of(r) {
                metrics.insert(k, json!(v));
            }
        }

        // Stream solved point incrementally into HDF5 SweepCheckpoint when configured.
        #[cfg(feature = "hdf5")]
        if let Some(ref cpath) = checkpoint_path {
            let (eig_re_raw, eig_im_raw): (Vec<f64>, Vec<f64>) = results
                .last()
                .map(|r| {
                    let eigs: Vec<[f64; 2]> = r.solutions.iter().filter_map(|s| s.eigenvalue).collect();
                    if !eigs.is_empty() {
                        (eigs.iter().map(|e| e[0]).collect(), eigs.iter().map(|e| e[1]).collect())
                    } else {
                        let vals: Vec<f64> = r.solutions.iter().filter_map(|s| s.value).collect();
                        let zeros = vec![0.0; vals.len()];
                        (vals, zeros)
                    }
                })
                .unwrap_or_default();

            if ckpt.is_none() {
                let checked_cpath = crate::path_guard::check_path(&path_roots, "sweep_run", "checkpoint_path", cpath)?;
                let col_refs: Vec<&str> = col_names.iter().map(String::as_str).collect();
                let created = nyx_storage::SweepCheckpoint::create_with_options(
                    &checked_cpath,
                    &col_refs,
                    eig_re_raw.len(),
                    checkpoint_lzf,
                )
                .map_err(|e| Error::invalid(format!("failed to create SweepCheckpoint '{cpath}': {e}")))?;
                if !pending_skipped.is_empty() {
                    created
                        .record_skipped_batch(&pending_skipped)
                        .map_err(|e| Error::invalid(format!("failed to record leading skipped points: {e}")))?;
                    pending_skipped.clear();
                }
                ckpt = Some(created);
            }
            if let Some(ref c) = ckpt {
                let n_m = c.n_modes();
                let mut eig_re = eig_re_raw;
                let mut eig_im = eig_im_raw;
                eig_re.resize(n_m, f64::NAN);
                eig_im.resize(n_m, f64::NAN);
                c.append_point(&nyx_storage::SweepPoint { params: coords.clone(), eig_re, eig_im })
                    .map_err(|e| Error::invalid(format!("failed to stream SweepPoint to '{cpath}': {e}")))?;
            }
        }

        let elapsed = t_sample.elapsed().as_secs_f64();
        let (state, err_str) = match failed {
            None => {
                n_solved += 1;
                ("done", None)
            }
            Some(e) => {
                n_failed += 1;
                ("failed", Some(e.to_string()))
            }
        };
        let mut row = json!({
            "index": idx,
            "label": label,
            "params": coords,
            "edits": edits,
            "state": state,
            "error": err_str,
            "numbers": numbers,
            "metrics": metrics,
            "unknowns": dofs,
            "cells": cells,
            "mesh_hash": mesh_hash,
            "seconds": elapsed,
        });
        if !pt_post_analyses.is_empty() {
            row["post_analyses"] = json!(pt_post_analyses);
        }
        if let Some(w) = worker_run {
            row["worker"] = json!(w);
        }
        rows.push(row);
    }

    // If every QMC sample was skipped before any solve initialized the checkpoint, materialize an n_modes=0 checkpoint with all skipped entries.
    #[cfg(feature = "hdf5")]
    if let Some(ref cpath) = checkpoint_path {
        if ckpt.is_none() {
            let checked_cpath = crate::path_guard::check_path(&path_roots, "sweep_run", "checkpoint_path", cpath)?;
            let col_refs: Vec<&str> = col_names.iter().map(String::as_str).collect();
            let created =
                nyx_storage::SweepCheckpoint::create_with_options(&checked_cpath, &col_refs, 0, checkpoint_lzf)
                    .map_err(|e| Error::invalid(format!("failed to create SweepCheckpoint '{cpath}': {e}")))?;
            if !pending_skipped.is_empty() {
                created
                    .record_skipped_batch(&pending_skipped)
                    .map_err(|e| Error::invalid(format!("failed to flush skipped points: {e}")))?;
            }
        }
    }

    Ok(JobOutput::QmcSweep(json!({
        "rows": rows,
        "skipped_invalid_geometry": n_skipped,
        "skipped_points": skipped_records,
        "checkpoint_path": checkpoint_path,
        "solved": n_solved,
        "failed": n_failed,
        "cancelled": n_cancelled,
    })))
}

fn schema_has_path_arg(schema: &Value) -> bool {
    match schema {
        Value::Object(obj) => {
            if let Some(Value::Object(props)) = obj.get("properties") {
                for (key, sub) in props {
                    if crate::path_guard::PATH_ARGS.contains(&key.as_str()) || schema_has_path_arg(sub) {
                        return true;
                    }
                }
            }
            for (key, val) in obj {
                if key != "properties" && schema_has_path_arg(val) {
                    return true;
                }
            }
            false
        }
        Value::Array(arr) => arr.iter().any(schema_has_path_arg),
        _ => false,
    }
}

fn sweep_id(args: &Value) -> Result<u64, Error> {
    args.get("sweep")
        .and_then(Value::as_u64)
        .ok_or_else(|| Error::invalid("`sweep` is required and must be a non-negative integer (>= 0)"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::meshing::Mesher;

    #[test]
    fn sweep_preview_cache_enforces_byte_budget_and_skips_3d() {
        let g2 = {
            let mut m = geom::model::Model::new_2d();
            let r = m.rect("box", (0.0, 0.0), (1.0, 1.0));
            m.overlay(&[("plate", r)]);
            m.list
        };
        let model2d = Arc::new(
            crate::meshing::FemcoreMesher
                .mesh(&g2, &crate::project::MeshSettings { h: 0.5, ..Default::default() }, None)
                .unwrap(),
        );
        let g3 = {
            let mut m = geom::model::Model::new_3d();
            let b = m.box_("b", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
            m.overlay(&[("block", b)]);
            m.list
        };
        let model3d = Arc::new(
            crate::meshing::FemcoreMesher
                .mesh(&g3, &crate::project::MeshSettings { h: 0.5, ..Default::default() }, None)
                .unwrap(),
        );

        let mut cache = SweepPreviewCache::default();
        let make_res = |n_floats: usize| {
            let mut map = std::collections::BTreeMap::new();
            let mut r = nyx_physics::SolveResult {
                physics: "ems".into(),
                study: "modes".into(),
                order: 1,
                dim: 2,
                ..Default::default()
            };
            r.solutions.push(nyx_physics::Solution {
                label: "m1".into(),
                fields: vec![nyx_physics::Field {
                    name: "|E|".into(),
                    unit: "V/m".into(),
                    components: vec![],
                    values: vec![1.0; n_floats],
                    sample_order: None,
                }],
                value: None,
                eigenvalue: None,
                cell_fields: vec![],
            });
            map.insert("ems".to_string(), Arc::new(r));
            map
        };

        // 3D models must never enter the preview cache
        cache.insert((1, 0), model3d, make_res(100));
        assert_eq!(cache.len(), 0);
        assert_eq!(cache.total_bytes(), 0);

        // Insert 3 x 25 MiB entries -> total > 64 MiB -> oldest (1, 0) evicted
        let floats_25mb = (25 * 1024 * 1024) / 8;
        cache.insert((1, 0), model2d.clone(), make_res(floats_25mb));
        cache.insert((1, 1), model2d.clone(), make_res(floats_25mb));
        cache.insert((1, 2), model2d, make_res(floats_25mb));
        assert!(cache.total_bytes() <= SWEEP_PREVIEW_MAX_BYTES, "bytes={}", cache.total_bytes());
        assert!(cache.get((1, 0)).is_none(), "oldest entry should be evicted");
        assert!(cache.get((1, 1)).is_some());
        assert!(cache.get((1, 2)).is_some());
    }
}
