// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The Sweep section of the Study tab of a workflow (UX plan U5, ADR 88, 124): vary one model parameter over a range, see what it costs before it
//! starts, watch the points come in and keep each finished point as a run of the workflow. Everything is the engine's own: the plan is the engine's
//! dry run of the command (`check_list`, the same count `nyx check` prints), the points are `sweep_run` jobs of the queue at priority 3 (so a
//! Compute asked for meanwhile goes before them), the table is `sweep_table`, Cancel is `sweep_cancel`. The window adds only what it must: the
//! engine of the window has no workspace link (the shell writes its own run records), so each finished point is recorded here as a run of the
//! experiment, with the metrics the engine puts on the row (the keys the runs table and its plots use). The sweep varies a *geometry
//! parameter* (a number in the model's parameter list); a study value or a material is a sweep an assistant or a command list can ask for, the
//! window does not offer it yet.

use crate::app::App;
use crate::fmt;
use crate::kit::{self, State};
use crate::shell::{params_of, OpenWf};
use crate::theme;
use eframe::egui::{self, RichText};
use nyx_engine::facade::geom::expr::Expr;
use nyx_engine::facade::geom::model::Param;
use nyx_engine::facade::physics::ParamKind;
use nyx_engine::facade::store::runs::{RunRecord, RunStatus};
use serde_json::{json, Map, Value};
use std::collections::{BTreeMap, BTreeSet};

const DEFAULT_QMC_SEED: u64 = 0x4E59_585F_514D_4304;

/// How multi-parameter sweep combinations are generated.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SweepMode {
    #[default]
    Grid,
    Zip,
    Lhs,
    Sobol,
}

impl SweepMode {
    pub const ALL: [SweepMode; 4] = [
        SweepMode::Grid,
        SweepMode::Zip,
        SweepMode::Lhs,
        SweepMode::Sobol,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Self::Grid => "Grid",
            Self::Zip => "Zip",
            Self::Lhs => "LHS",
            Self::Sobol => "Sobol",
        }
    }

    pub fn hint(self) -> &'static str {
        match self {
            Self::Grid => "Cartesian product of every axis",
            Self::Zip => "Paired point-by-point across axes",
            Self::Lhs => "Deterministic Latin Hypercube samples",
            Self::Sobol => "Low-discrepancy Sobol QMC samples",
        }
    }
}

/// Which parameter an axis varies: a geometry `Expr::Num` parameter or a numeric study parameter.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SweepTarget {
    Geom(String),
    Study {
        physics: String,
        study: String,
        param: String,
    },
}

impl SweepTarget {
    pub fn name(&self) -> &str {
        match self {
            Self::Geom(n) => n,
            Self::Study { param, .. } => param,
        }
    }
}

/// One swept parameter axis in the Sweep form.
#[derive(Clone, Debug, PartialEq)]
pub struct SweepAxis {
    pub target: SweepTarget,
    pub from: String,
    pub to: String,
    pub n: usize,
}

#[derive(Clone, Debug)]
struct ParamOption {
    target: SweepTarget,
    value: f64,
    unit: String,
    label: String,
}

/// What the engine's dry run says a sweep will cost.
#[derive(Clone, Debug, PartialEq)]
pub struct Plan {
    pub points: usize,
    pub meshes: usize,
    pub solves: usize,
    /// why it cannot start, in the engine's words
    pub problems: Vec<String>,
}

impl Plan {
    /// "5 points: 5 meshes, 5 solves"
    pub fn words(&self) -> String {
        format!(
            "{}: {}, {}",
            fmt::plural(self.points, "point"),
            if self.meshes == 1 {
                "1 mesh".to_string()
            } else {
                format!("{} meshes", self.meshes)
            },
            fmt::plural(self.solves, "solve")
        )
    }
}

/// The form of the section, one per open workflow.
#[derive(Clone, Debug)]
pub struct Form {
    /// the section is the one on show in the inspector
    pub shown: bool,
    pub param: String,
    pub from: String,
    pub to: String,
    pub n: usize,
    /// 1 or more swept parameter axes (geometry `Expr::Num` or numeric study parameters)
    pub axes: Vec<SweepAxis>,
    /// combination / sampling strategy across axes
    pub mode: SweepMode,
    /// the plan for the last values that were planned, with the text it was planned for
    plan: Option<(String, Plan)>,
    /// the metric the chart shows ("" = the one the Analysis page plots)
    pub metric: String,
    /// axis index plotted on X in `sweep_chart`
    chart_axis: usize,
    /// last `(param, from, to, n)` synced with `axes[0]`, to detect external mutations to legacy fields
    last_legacy: Option<(String, String, String, usize)>,
}

impl Default for Form {
    fn default() -> Self {
        Form {
            shown: false,
            param: String::new(),
            from: String::new(),
            to: String::new(),
            n: 5,
            axes: vec![],
            mode: SweepMode::Grid,
            plan: None,
            metric: String::new(),
            chart_axis: 0,
            last_legacy: None,
        }
    }
}

/// `n` values from `from` to `to`, evenly spaced, ends included (one value when `n` is 1).
pub fn values(from: f64, to: f64, n: usize) -> Vec<f64> {
    match n {
        0 => vec![],
        1 => vec![from],
        _ => (0..n)
            .map(|i| from + (to - from) * i as f64 / (n - 1) as f64)
            .collect(),
    }
}

/// A number as typed: plain, with an exponent ("450e-9"), or with an SI unit ("450 nm", "1.5 um", "193 THz", "5 ms").
pub fn parse_number(s: &str) -> Option<f64> {
    fmt::parse_quantity_si(s)
}

fn format_value_for_target(
    target: &SweepTarget,
    unit: &str,
    v: f64,
    units: fmt::DisplayUnits,
) -> String {
    match target {
        SweepTarget::Geom(name) => fmt::param_value_with(name, v, units),
        SweepTarget::Study { param, .. } => match unit {
            "m" => fmt::length_with(v, units.length),
            "Hz" => fmt::freq_with(v, units.frequency),
            "" => fmt::param_value_with(param, v, units),
            u => fmt::si(v, u),
        },
    }
}

fn default_bounds_for(opt: &ParamOption, units: fmt::DisplayUnits) -> (String, String) {
    let (lo, hi) = if opt.value == 0.0 || !opt.value.is_finite() {
        (0.0, 1.0)
    } else if opt.value < 0.0 {
        (opt.value * 1.2, opt.value * 0.8)
    } else {
        (opt.value * 0.8, opt.value * 1.2)
    };
    (
        format_value_for_target(&opt.target, &opt.unit, lo, units),
        format_value_for_target(&opt.target, &opt.unit, hi, units),
    )
}

/// One point of a running or finished sweep.
#[derive(Clone, Debug)]
pub struct Pt {
    pub value: f64,
    pub values: Vec<f64>,
    pub label: String,
    pub job_id: Option<u64>,
    /// the engine's state: queued, running, done, failed, cancelled
    pub state: String,
    pub stage: String,
    pub seconds: f64,
    pub metrics: BTreeMap<String, f64>,
    pub error: Option<String>,
    pub mesh_cells: Option<u64>,
    pub mesh_hash: Option<String>,
    pub run_id: Option<String>,
    pub recorded: bool,
}

impl Pt {
    fn finished(&self) -> bool {
        matches!(self.state.as_str(), "done" | "failed" | "cancelled")
    }

    pub fn glyph(&self) -> State {
        match self.state.as_str() {
            "done" => State::Done,
            "running" => State::Running,
            "failed" => State::Failed,
            "cancelled" => State::Idle,
            _ => State::Waiting,
        }
    }

    pub fn word(&self) -> &'static str {
        match self.state.as_str() {
            "done" => "Done",
            "running" => "Running",
            "failed" => "Failed",
            "cancelled" => "Cancelled",
            _ => "Waiting",
        }
    }
}

/// A sweep that was started from the window: where its runs go and how its points stand.
pub struct Active {
    pub wf_id: String,
    pub exp: String,
    pub id: u64,
    pub param: String,
    pub axes: Vec<(SweepTarget, String)>,
    /// the project the sweep started from, as the shell stores a spec (each point's spec is this with the parameters set)
    pub base: Value,
    pub points: Vec<Pt>,
}

impl Active {
    pub fn finished(&self) -> usize {
        self.points.iter().filter(|p| p.finished()).count()
    }

    pub fn complete(&self) -> bool {
        self.finished() == self.points.len()
    }

    fn apply_target_to_spec(v: &mut Value, target: &SweepTarget, val: f64) {
        match target {
            SweepTarget::Geom(name) => {
                if let Some(list) = v["geometry"]["params"].as_array_mut() {
                    for p in list.iter_mut() {
                        if p["name"] == json!(name) {
                            p["value"] = json!(val);
                        }
                    }
                }
            }
            SweepTarget::Study { physics, param, .. } => {
                if let Some(list) = v["physics"].as_array_mut() {
                    for spec in list.iter_mut() {
                        if spec["physics"].as_str() == Some(physics.as_str()) {
                            if !spec["study"]["params"].is_object() {
                                spec["study"]["params"] = json!({});
                            }
                            spec["study"]["params"][param] = json!(val);
                        }
                    }
                }
            }
        }
    }

    /// The spec a point solved: the sweep's project with the parameter set to the point's value.
    pub fn point_spec(&self, value: f64) -> String {
        let mut v = self.base.clone();
        if let Some((target, _)) = self.axes.first() {
            Self::apply_target_to_spec(&mut v, target, value);
        } else {
            Self::apply_target_to_spec(&mut v, &SweepTarget::Geom(self.param.clone()), value);
        }
        v.to_string()
    }

    /// The spec point `i` solved, updating all swept geometry and study parameters.
    pub fn point_spec_for(&self, i: usize) -> String {
        let Some(p) = self.points.get(i) else {
            return self.base.to_string();
        };
        if self.axes.is_empty() || p.values.is_empty() {
            return self.point_spec(p.value);
        }
        let mut v = self.base.clone();
        for ((target, _), &val) in self.axes.iter().zip(&p.values) {
            Self::apply_target_to_spec(&mut v, target, val);
        }
        v.to_string()
    }

    /// The run record of a finished point (`None` for a point that was cancelled before it started: it never ran).
    pub fn record_of(&self, i: usize) -> Option<(RunRecord, String)> {
        let p = self.points.get(i)?;
        let status = match p.state.as_str() {
            "done" => RunStatus::Ok,
            "failed" => RunStatus::Failed,
            _ => return None,
        };
        let spec = self.point_spec_for(i);
        let mut params = params_of(&spec);
        for ((target, _), &val) in self.axes.iter().zip(&p.values) {
            if let SweepTarget::Study { param, .. } = target {
                params.insert(param.clone(), val);
            }
        }
        let physics = self.base["active"]
            .as_str()
            .map(str::to_string)
            .or_else(|| {
                self.base["physics"]
                    .as_array()
                    .and_then(|arr| arr.first())
                    .and_then(|s| s["physics"].as_str())
                    .map(str::to_string)
            });
        let study = physics.as_deref().and_then(|code| {
            self.base["physics"]
                .as_array()
                .and_then(|arr| arr.iter().find(|s| s["physics"].as_str() == Some(code)))
                .and_then(|s| s["study"]["kind"].as_str())
                .map(str::to_string)
        });
        let rec = RunRecord {
            sec: p.seconds,
            status,
            params,
            metrics: p.metrics.clone(),
            error: p.error.clone(),
            physics,
            study,
            mesh_cells: p.mesh_cells,
            mesh_hash: p.mesh_hash.clone(),
            ..Default::default()
        };
        Some((rec, spec))
    }
}

/// The numeric parameters of the model: name and value (a parameter that is an expression over others is not swept).
pub fn numeric_params(list: &nyx_engine::facade::geom::model::FeatureList) -> Vec<(String, f64)> {
    list.params
        .iter()
        .filter_map(|p| match &p.value {
            Expr::Num(v) => Some((p.name.clone(), *v)),
            _ => None,
        })
        .collect()
}

fn generate_grid_coords(axis_vals: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let mut out = vec![vec![]];
    for vals in axis_vals {
        let mut next = Vec::with_capacity(out.len().saturating_mul(vals.len()));
        for prefix in &out {
            for &v in vals {
                let mut row = prefix.clone();
                row.push(v);
                next.push(row);
            }
        }
        out = next;
    }
    out
}

fn total_point_count(axes: &[SweepAxis], mode: SweepMode) -> Option<usize> {
    if axes.is_empty() {
        return Some(0);
    }
    match mode {
        SweepMode::Grid => {
            let mut total = 1usize;
            for a in axes {
                total = total.checked_mul(a.n)?;
            }
            Some(total)
        }
        SweepMode::Zip | SweepMode::Lhs | SweepMode::Sobol => Some(axes[0].n),
    }
}

impl App {
    fn sweep_display_units(&self) -> fmt::DisplayUnits {
        let s = self.shell.settings();
        fmt::DisplayUnits::from_settings(&s.length_unit, &s.frequency_unit)
    }

    fn sweep_param_options(&self) -> Vec<ParamOption> {
        let units = self.sweep_display_units();
        let mut out: Vec<ParamOption> = vec![];
        for (name, v) in numeric_params(&self.geom_edit) {
            let target = SweepTarget::Geom(name.clone());
            let val_str = format_value_for_target(&target, "m", v, units);
            out.push(ParamOption {
                target,
                value: v,
                unit: String::new(),
                label: format!("{name}  (geom · {val_str})"),
            });
        }
        let proj = self.engine.project();
        let active_code = self.active();
        let mut specs: Vec<&nyx_engine::facade::physics::ProblemSpec> =
            proj.physics.iter().collect();
        specs.sort_by_key(|s| usize::from(active_code.as_deref() != Some(s.physics.as_str())));
        for spec in specs {
            let Some(phys) = self.engine.registry().get(&spec.physics) else {
                continue;
            };
            let studies = phys.studies();
            let Some(study_desc) = studies.iter().find(|s| s.kind == spec.study.kind) else {
                continue;
            };
            for d in &study_desc.params {
                if let ParamKind::Number { default, .. } = &d.kind {
                    let v = spec
                        .study
                        .params
                        .get(&d.name)
                        .and_then(Value::as_f64)
                        .unwrap_or(*default);
                    let target = SweepTarget::Study {
                        physics: spec.physics.clone(),
                        study: spec.study.kind.clone(),
                        param: d.name.clone(),
                    };
                    let val_str = format_value_for_target(&target, &d.unit, v, units);
                    out.push(ParamOption {
                        target,
                        value: v,
                        unit: d.unit.clone(),
                        label: format!(
                            "{}  ({} · {} · {val_str})",
                            d.name, spec.physics, spec.study.kind
                        ),
                    });
                }
            }
        }
        out
    }

    fn resolve_target_from_name(&self, name: &str, options: &[ParamOption]) -> SweepTarget {
        options
            .iter()
            .find(|o| o.target.name() == name)
            .map(|o| o.target.clone())
            .unwrap_or_else(|| SweepTarget::Geom(name.to_string()))
    }

    fn effective_axes(&self, f: &Form, options: &[ParamOption]) -> Vec<SweepAxis> {
        if !f.axes.is_empty() {
            return f.axes.clone();
        }
        if f.param.is_empty() {
            return vec![];
        }
        vec![SweepAxis {
            target: self.resolve_target_from_name(&f.param, options),
            from: f.from.clone(),
            to: f.to.clone(),
            n: f.n,
        }]
    }

    fn unit_for_target<'a>(&self, target: &SweepTarget, options: &'a [ParamOption]) -> &'a str {
        options
            .iter()
            .find(|o| &o.target == target)
            .map(|o| o.unit.as_str())
            .unwrap_or("")
    }

    fn sync_form_axes(&self, f: &mut Form, options: &[ParamOption]) {
        let units = self.sweep_display_units();
        let legacy_now = (f.param.clone(), f.from.clone(), f.to.clone(), f.n);
        if f.axes.is_empty() {
            if !f.param.is_empty() || !f.from.is_empty() || !f.to.is_empty() {
                let target = if f.param.is_empty() {
                    options
                        .first()
                        .map(|o| o.target.clone())
                        .unwrap_or_else(|| SweepTarget::Geom(String::new()))
                } else {
                    self.resolve_target_from_name(&f.param, options)
                };
                f.axes.push(SweepAxis {
                    target,
                    from: f.from.clone(),
                    to: f.to.clone(),
                    n: f.n.clamp(1, MAX_POINTS),
                });
            } else if let Some(first) = options.first() {
                let (from, to) = default_bounds_for(first, units);
                f.axes.push(SweepAxis {
                    target: first.target.clone(),
                    from,
                    to,
                    n: f.n.clamp(1, MAX_POINTS),
                });
            }
        } else if let Some(prev) = &f.last_legacy {
            if *prev != legacy_now {
                if !f.param.is_empty() {
                    f.axes[0].target = self.resolve_target_from_name(&f.param, options);
                }
                f.axes[0].from = f.from.clone();
                f.axes[0].to = f.to.clone();
                f.axes[0].n = f.n.clamp(1, MAX_POINTS);
            }
        }

        // Replace stale targets if a parameter was renamed/removed or study kind changed.
        if !options.is_empty() {
            for axis in &mut f.axes {
                if !options.iter().any(|o| o.target == axis.target) {
                    if let Some(opt) = options
                        .iter()
                        .find(|o| o.target.name() == axis.target.name())
                        .or_else(|| options.first())
                    {
                        axis.target = opt.target.clone();
                        if axis.from.is_empty() && axis.to.is_empty() {
                            let (from, to) = default_bounds_for(opt, units);
                            axis.from = from;
                            axis.to = to;
                        }
                    }
                }
            }
        }

        if let Some(a0) = f.axes.first() {
            f.param = a0.target.name().to_string();
            f.from = a0.from.clone();
            f.to = a0.to.clone();
            f.n = a0.n;
        }
        f.last_legacy = Some((f.param.clone(), f.from.clone(), f.to.clone(), f.n));
    }

    fn build_point_edits(&self, axes: &[SweepAxis], coords: &[f64]) -> Vec<Value> {
        let mut edits = vec![];
        let mut study_updates: BTreeMap<(String, String), Map<String, Value>> = BTreeMap::new();
        for (axis, &val) in axes.iter().zip(coords) {
            match &axis.target {
                SweepTarget::Geom(name) => {
                    edits.push(
                        json!({ "cmd": "set_param", "args": { "name": name, "value": val } }),
                    );
                }
                SweepTarget::Study {
                    physics,
                    study,
                    param,
                } => {
                    let entry = study_updates
                        .entry((physics.clone(), study.clone()))
                        .or_insert_with(|| {
                            self.engine
                                .project()
                                .spec(physics)
                                .and_then(|s| s.study.params.as_object().cloned())
                                .unwrap_or_default()
                        });
                    entry.insert(param.clone(), json!(val));
                }
            }
        }
        for ((physics, kind), params) in study_updates {
            edits.push(json!({
                "cmd": "set_study",
                "args": { "physics": physics, "kind": kind, "params": params }
            }));
        }
        edits
    }

    #[allow(clippy::type_complexity)]
    fn sweep_points_and_args(
        &self,
        f: &Form,
    ) -> Result<
        (
            Vec<(SweepTarget, String)>,
            Vec<(Vec<f64>, String, Vec<Value>)>,
            Value,
        ),
        String,
    > {
        let options = self.sweep_param_options();
        let axes = self.effective_axes(f, &options);
        if axes.is_empty() {
            return Err("Select at least one parameter to sweep.".into());
        }
        let Some(total) = total_point_count(&axes, f.mode) else {
            return Err(format!("Sweep exceeds the {MAX_POINTS}-point limit."));
        };
        if total == 0 {
            return Err("A sweep needs at least 1 point.".into());
        }
        if total > MAX_POINTS {
            return Err(format!(
                "Sweep has {total} points (limit is {MAX_POINTS}); reduce points or switch from Grid to Zip/LHS/Sobol."
            ));
        }

        let mut parsed_bounds = Vec::with_capacity(axes.len());
        for a in &axes {
            if a.target.name().is_empty() {
                return Err("Select a parameter for every axis.".into());
            }
            let (Some(lo), Some(hi)) = (parse_number(&a.from), parse_number(&a.to)) else {
                return Err("Type each end as a number (450e-9) or with an SI unit (450 nm, 193 THz, 5 ms).".into());
            };
            if a.n == 0 {
                return Err("Each axis needs at least 1 point.".into());
            }
            parsed_bounds.push((lo, hi));
        }

        let coords_list: Vec<Vec<f64>> = match f.mode {
            SweepMode::Grid => {
                let per_axis: Vec<Vec<f64>> = axes
                    .iter()
                    .zip(&parsed_bounds)
                    .map(|(a, (lo, hi))| values(*lo, *hi, a.n))
                    .collect();
                generate_grid_coords(&per_axis)
            }
            SweepMode::Zip => {
                let n = axes[0].n;
                let per_axis: Vec<Vec<f64>> = parsed_bounds
                    .iter()
                    .map(|(lo, hi)| values(*lo, *hi, n))
                    .collect();
                (0..n)
                    .map(|i| per_axis.iter().map(|col| col[i]).collect())
                    .collect()
            }
            SweepMode::Lhs => {
                let n = axes[0].n;
                let unit = nyx_engine::qmc::generate_lhs_unit(n, axes.len(), DEFAULT_QMC_SEED)
                    .map_err(|e| e.to_string())?;
                unit.into_iter()
                    .map(|row| {
                        row.iter()
                            .zip(&parsed_bounds)
                            .map(|(&u, &(lo, hi))| lo + u.clamp(0.0, 1.0) * (hi - lo))
                            .collect()
                    })
                    .collect()
            }
            SweepMode::Sobol => {
                let n = axes[0].n;
                let unit =
                    nyx_engine::qmc::generate_sobol_unit(n, axes.len(), DEFAULT_QMC_SEED, false, 1)
                        .map_err(|e| e.to_string())?;
                unit.into_iter()
                    .map(|row| {
                        row.iter()
                            .zip(&parsed_bounds)
                            .map(|(&u, &(lo, hi))| lo + u.clamp(0.0, 1.0) * (hi - lo))
                            .collect()
                    })
                    .collect()
            }
        };

        let units = self.sweep_display_units();
        let axis_meta: Vec<(SweepTarget, String)> = axes
            .iter()
            .map(|a| {
                (
                    a.target.clone(),
                    self.unit_for_target(&a.target, &options).to_string(),
                )
            })
            .collect();
        let mut points_out = Vec::with_capacity(coords_list.len());
        let mut points_json = Vec::with_capacity(coords_list.len());
        for coords in coords_list {
            let label = axis_meta
                .iter()
                .zip(&coords)
                .map(|((t, u), &v)| {
                    format!("{} = {}", t.name(), format_value_for_target(t, u, v, units))
                })
                .collect::<Vec<_>>()
                .join(", ");
            let edits = self.build_point_edits(&axes, &coords);
            points_json.push(json!({ "label": label, "edits": edits }));
            points_out.push((coords, label, edits));
        }

        let sweep_name = axes
            .iter()
            .map(|a| a.target.name())
            .collect::<Vec<_>>()
            .join(" × ");
        let args = json!({ "points": points_json, "name": format!("{sweep_name} sweep") });
        Ok((axis_meta, points_out, args))
    }

    #[allow(dead_code)]
    fn sweep_args(&self, f: &Form) -> Option<Value> {
        self.sweep_points_and_args(f).ok().map(|(_, _, args)| args)
    }

    /// The engine's dry run of the sweep the form describes (planned again only when the form changed).
    fn sweep_plan(&self, f: &mut Form) -> Option<Plan> {
        let args = match self.sweep_points_and_args(f) {
            Ok((_, _, args)) => args,
            Err(msg) => {
                let pts = total_point_count(&f.axes, f.mode).unwrap_or(MAX_POINTS + 1);
                return Some(Plan {
                    points: pts,
                    meshes: 0,
                    solves: 0,
                    problems: vec![msg],
                });
            }
        };
        let text = json!({ "cmd": "sweep_run", "args": args }).to_string();
        if let Some((t, p)) = &f.plan {
            if *t == text {
                return Some(p.clone());
            }
        }
        let n_points = args["points"].as_array().map(|a| a.len()).unwrap_or(0);
        let rep = self.engine.check_list(&text);
        let plan = Plan {
            points: n_points,
            meshes: rep.meshes,
            solves: rep.solves,
            problems: rep.problems.iter().map(|p| p.message.clone()).collect(),
        };
        f.plan = Some((text, plan.clone()));
        Some(plan)
    }

    /// Starts the sweep of the form: the engine takes the points as jobs of its queue.
    pub fn start_sweep(&mut self, wf_id: &str, f: &Form) {
        // a run needs a folder: a draft gets it now (the sweep is its first change)
        if !self.ensure_dir(wf_id) {
            self.set_error("A sweep records its runs in a workflow folder, and this workflow has none (is there a workspace?).".to_string());
            return;
        }
        self.flush();
        let Some(exp) = self.shell.open.get(wf_id).map(|w| w.exp.clone()) else {
            return;
        };
        if !self.push_edits() {
            return;
        }
        let Ok((axes_meta, built_pts, args)) = self.sweep_points_and_args(f) else {
            return;
        };
        let Some(r) = self.cmd("sweep_run", args.clone()) else {
            return;
        };
        let Some(id) = r["sweep"].as_u64() else {
            return;
        };
        let job_ids: Vec<Option<u64>> = r["points"]
            .as_array()
            .map(|ps| ps.iter().map(|p| p["job"].as_u64()).collect())
            .unwrap_or_default();
        let base: Value =
            serde_json::from_str(&self.spec_json().unwrap_or_default()).unwrap_or(Value::Null);
        let n_pts = built_pts.len();
        let points = built_pts
            .into_iter()
            .enumerate()
            .map(|(i, (values, label, _))| Pt {
                value: values.first().copied().unwrap_or(f64::NAN),
                values,
                label,
                job_id: job_ids.get(i).copied().flatten(),
                state: "queued".into(),
                stage: String::new(),
                seconds: 0.0,
                metrics: BTreeMap::new(),
                error: None,
                mesh_cells: None,
                mesh_hash: None,
                run_id: None,
                recorded: false,
            })
            .collect();
        let primary_param = axes_meta
            .first()
            .map(|(t, _)| t.name().to_string())
            .unwrap_or_else(|| f.param.clone());
        self.sweep = Some(Active {
            wf_id: wf_id.to_string(),
            exp,
            id,
            param: primary_param.clone(),
            axes: axes_meta,
            base,
            points,
        });
        self.status = format!(
            "Sweep of {} started: {} queued",
            primary_param,
            fmt::plural(n_pts, "point")
        );
    }

    /// Reads the sweep's table from the engine (which applies the points that finished) and records each finished point as a run.
    pub fn poll_sweep(&mut self) {
        let Some(a) = self.sweep.as_ref() else { return };
        if a.complete()
            && a.points
                .iter()
                .all(|p| p.recorded || p.state == "cancelled")
        {
            return;
        }
        let Ok(t) = self.engine.call("sweep_table", &json!({ "sweep": a.id })) else {
            return;
        };
        let rows = t["points"].as_array().cloned().unwrap_or_default();
        let mut finished_now = vec![];
        if let Some(a) = self.sweep.as_mut() {
            for (i, r) in rows.iter().enumerate() {
                let Some(p) = a.points.get_mut(i) else {
                    continue;
                };
                p.state = r["state"].as_str().unwrap_or("queued").to_string();
                p.stage = r["stage"].as_str().unwrap_or("").to_string();
                p.seconds = r["seconds"].as_f64().unwrap_or(p.seconds);
                p.error = r["error"].as_str().map(String::from);
                p.mesh_cells = r["cells"].as_u64().or(p.mesh_cells);
                if let Some(h) = r["mesh_hash"].as_str() {
                    p.mesh_hash = Some(h.to_string());
                }
                if let Some(m) = r["metrics"].as_object() {
                    p.metrics = m
                        .iter()
                        .filter_map(|(k, v)| v.as_f64().map(|x| (k.clone(), x)))
                        .collect();
                }
                if p.finished() && !p.recorded {
                    finished_now.push(i);
                }
            }
        }
        for i in finished_now {
            let Some(a) = self.sweep.as_ref() else { return };
            let (wf, exp, a_id) = (a.wf_id.clone(), a.exp.clone(), a.id);
            let rec = a.record_of(i);
            let saved_id = if let Some((rec, spec)) = rec {
                self.record_sweep_run(&wf, &exp, rec, &spec)
            } else {
                None
            };
            if let Some(ref rid) = saved_id {
                if let Some(w) = self.shell.open.get_mut(&wf) {
                    w.run_sweep_map.insert(rid.clone(), (a_id, i));
                }
            }
            if let Some(p) = self.sweep.as_mut().and_then(|a| a.points.get_mut(i)) {
                if saved_id.is_some() {
                    p.run_id = saved_id;
                }
                p.recorded = true;
            }
        }
    }

    fn record_sweep_run(
        &mut self,
        wf: &str,
        exp: &str,
        rec: RunRecord,
        spec: &str,
    ) -> Option<String> {
        let w = self.shell.open.get_mut(wf)?;
        let d = w.dir.as_mut()?;
        match d.record_run(exp, rec, spec) {
            Ok(saved) => {
                if w.exp == exp {
                    w.reload_runs();
                }
                self.refresh_entries();
                Some(saved.id)
            }
            Err(e) => {
                self.set_error(format!("Could not record a point of the sweep: {e}"));
                None
            }
        }
    }

    /// Cancels the points of the sweep that have not finished (queued ones never run; a running one stops at its next check).
    pub fn cancel_sweep(&mut self) {
        let Some(id) = self.sweep.as_ref().map(|a| a.id) else {
            return;
        };
        self.cmd("sweep_cancel", json!({ "sweep": id }));
    }

    fn create_geometry_param(&mut self) -> Option<String> {
        let used: BTreeSet<String> = self
            .geom_edit
            .params
            .iter()
            .map(|p| p.name.clone())
            .collect();
        let mut idx = self.geom_edit.params.len() + 1;
        let name = loop {
            let candidate = format!("p{idx}");
            if !used.contains(&candidate) {
                break candidate;
            }
            idx += 1;
        };
        self.geom_edit.params.push(Param {
            name: name.clone(),
            value: Expr::Num(1.0),
        });
        self.geometry_dirty = true;
        let _ = self.push_edits();
        Some(name)
    }

    /// The section in the Build inspector.
    pub fn sweep_section(
        &mut self,
        ui: &mut egui::Ui,
        w: &mut OpenWf,
        acts: &mut Vec<crate::wfview::Act>,
    ) {
        let ctx = ui.ctx().clone();
        let units = self.sweep_display_units();
        let geom_params = numeric_params(&self.geom_edit);
        let options = self.sweep_param_options();
        ui.label(kit::muted(
            ui,
            "Vary one or more geometry or study parameters. Each point is a run of this workflow; the points wait in the queue behind anything you start yourself.",
        ));
        ui.add_space(6.0);

        if geom_params.is_empty() && options.is_empty() {
            ui.label(kit::muted(
                ui,
                "This model has no numeric parameter to vary. Create a geometry parameter or add a study with numeric parameters.",
            ));
            ui.add_space(4.0);
            if ui.button("+ Create parameter").clicked() {
                if let Some(name) = self.create_geometry_param() {
                    let units = self.sweep_display_units();
                    let opt = ParamOption {
                        target: SweepTarget::Geom(name.clone()),
                        value: 1.0,
                        unit: String::new(),
                        label: name.clone(),
                    };
                    let (from, to) = default_bounds_for(&opt, units);
                    w.sweep.param = name;
                    w.sweep.from = from;
                    w.sweep.to = to;
                    w.sweep.axes = vec![SweepAxis {
                        target: opt.target,
                        from: w.sweep.from.clone(),
                        to: w.sweep.to.clone(),
                        n: w.sweep.n.clamp(1, MAX_POINTS),
                    }];
                    w.sweep.last_legacy = Some((
                        w.sweep.param.clone(),
                        w.sweep.from.clone(),
                        w.sweep.to.clone(),
                        w.sweep.n,
                    ));
                }
            }
            return;
        }

        if geom_params.is_empty() {
            ui.horizontal_wrapped(|ui| {
                ui.label(kit::muted(ui, "No numeric geometry parameters yet."));
                if ui.small_button("+ Create parameter").clicked() {
                    if let Some(name) = self.create_geometry_param() {
                        let units = self.sweep_display_units();
                        let opt = ParamOption {
                            target: SweepTarget::Geom(name.clone()),
                            value: 1.0,
                            unit: String::new(),
                            label: name.clone(),
                        };
                        let (from, to) = default_bounds_for(&opt, units);
                        w.sweep.axes.insert(
                            0,
                            SweepAxis {
                                target: opt.target,
                                from,
                                to,
                                n: w.sweep.n.clamp(1, MAX_POINTS),
                            },
                        );
                    }
                }
            });
            ui.add_space(4.0);
        }

        self.sync_form_axes(&mut w.sweep, &options);

        ui.horizontal_wrapped(|ui| {
            ui.label("Mode");
            for mode in SweepMode::ALL {
                if kit::pill(ui, w.sweep.mode == mode, mode.label())
                    .on_hover_text(mode.hint())
                    .clicked()
                {
                    w.sweep.mode = mode;
                }
            }
        });
        ui.add_space(4.0);

        let mut remove_idx: Option<usize> = None;
        let n_axes = w.sweep.axes.len();
        let mode = w.sweep.mode;
        for (idx, axis) in w.sweep.axes.iter_mut().enumerate() {
            let selected_label = options
                .iter()
                .find(|o| o.target == axis.target)
                .map(|o| o.label.clone())
                .unwrap_or_else(|| axis.target.name().to_string());
            ui.horizontal(|ui| {
                if n_axes > 1 {
                    ui.label(kit::muted(ui, format!("#{}", idx + 1)));
                } else {
                    ui.label("Parameter");
                }
                egui::ComboBox::from_id_salt(("sweep-param", idx))
                    .selected_text(selected_label)
                    .show_ui(ui, |ui| {
                        for opt in &options {
                            if ui
                                .selectable_label(opt.target == axis.target, &opt.label)
                                .clicked()
                                && opt.target != axis.target
                            {
                                axis.target = opt.target.clone();
                                let (from, to) = default_bounds_for(opt, units);
                                axis.from = from;
                                axis.to = to;
                            }
                        }
                    });
                if n_axes > 1
                    && ui
                        .small_button("×")
                        .on_hover_text("Remove parameter")
                        .clicked()
                {
                    remove_idx = Some(idx);
                }
            });
            ui.horizontal_wrapped(|ui| {
                ui.label("From");
                ui.add(egui::TextEdit::singleline(&mut axis.from).desired_width(96.0));
                ui.label("to");
                ui.add(egui::TextEdit::singleline(&mut axis.to).desired_width(96.0));
                if mode == SweepMode::Grid {
                    ui.label("in");
                    ui.add(egui::DragValue::new(&mut axis.n).range(1..=MAX_POINTS));
                    ui.label("points");
                }
            });
            if idx + 1 < n_axes {
                ui.add_space(2.0);
            }
        }
        if let Some(i) = remove_idx {
            w.sweep.axes.remove(i);
        }

        ui.horizontal_wrapped(|ui| {
            if ui.small_button("+ Add parameter").clicked() {
                let next_opt = options
                    .iter()
                    .find(|o| !w.sweep.axes.iter().any(|a| a.target == o.target))
                    .or_else(|| options.first());
                if let Some(opt) = next_opt {
                    let (from, to) = default_bounds_for(opt, units);
                    w.sweep.axes.push(SweepAxis {
                        target: opt.target.clone(),
                        from,
                        to,
                        n: 3,
                    });
                }
            }
            if w.sweep.mode != SweepMode::Grid {
                if let Some(a0) = w.sweep.axes.first_mut() {
                    ui.label("Points");
                    ui.add(egui::DragValue::new(&mut a0.n).range(1..=MAX_POINTS));
                }
            }
        });

        // Keep legacy fields synced with axis #0.
        if let Some(a0) = w.sweep.axes.first() {
            w.sweep.param = a0.target.name().to_string();
            w.sweep.from = a0.from.clone();
            w.sweep.to = a0.to.clone();
            w.sweep.n = a0.n;
            w.sweep.last_legacy = Some((
                w.sweep.param.clone(),
                w.sweep.from.clone(),
                w.sweep.to.clone(),
                w.sweep.n,
            ));
        }

        let mut form = w.sweep.clone();
        let plan = self.sweep_plan(&mut form);
        w.sweep = form;
        match &plan {
            Some(p) if !p.problems.is_empty() => {
                for m in &p.problems {
                    ui.label(RichText::new(m).color(theme::danger(&ctx)));
                }
            }
            Some(p) => {
                ui.label(RichText::new(p.words()).strong());
            }
            None => {}
        }
        let can = plan.as_ref().is_some_and(|p| p.problems.is_empty())
            && self.sweep.as_ref().is_none_or(|a| a.complete());
        let run_label = match &plan {
            Some(p) if p.problems.is_empty() && p.solves > 0 => {
                format!("Run sweep · {}", fmt::plural(p.solves, "solve"))
            }
            _ => "Run sweep".to_string(),
        };
        let mut start = false;
        ui.horizontal(|ui| {
            if ui
                .add_enabled(can, egui::Button::new(run_label))
                .on_disabled_hover_text("A sweep is still running, or the plan has a problem")
                .clicked()
            {
                start = true;
            }
            if self.sweep.as_ref().is_some_and(|a| !a.complete())
                && kit::danger(ui, "Cancel the sweep").clicked()
            {
                self.cancel_sweep();
            }
        });
        if start {
            acts.push(crate::wfview::Act::Sweep(w.sweep.clone()));
        }
        let Some(a) = self.sweep.as_ref().filter(|a| a.wf_id == w.id) else {
            return;
        };
        ui.add_space(8.0);
        ui.separator();
        ui.label(RichText::new(format!("{} of {} done", a.finished(), a.points.len())).strong());
        let n_cols = 3;
        egui::Grid::new("sweep-table")
            .striped(true)
            .num_columns(n_cols)
            .show(ui, |ui| {
                for p in &a.points {
                    kit::status(ui, p.glyph(), p.word());
                    let val_text = if a.axes.len() > 1 && !p.label.is_empty() {
                        p.label.clone()
                    } else if let Some((target, u)) = a.axes.first() {
                        format_value_for_target(target, u, p.value, units)
                    } else {
                        fmt::param_value_with(&a.param, p.value, units)
                    };
                    ui.label(kit::mono(val_text));
                    let note = match p.state.as_str() {
                        "running" if !p.stage.is_empty() => p.stage.clone(),
                        "done" => fmt::seconds(p.seconds),
                        "failed" => p
                            .error
                            .clone()
                            .map(|e| fmt::ellipsize(&e, 48))
                            .unwrap_or_default(),
                        _ => String::new(),
                    };
                    ui.label(kit::muted(ui, note));
                    ui.end_row();
                }
            });
        if a.finished() > 0 {
            ui.add_space(6.0);
            self.sweep_chart(ui, w, acts);
        }
        if !a.complete() {
            ctx.request_repaint_after(std::time::Duration::from_millis(250));
        }
    }

    /// One chart of a metric against a swept parameter, a marker for every finished point.
    fn sweep_chart(&self, ui: &mut egui::Ui, w: &mut OpenWf, acts: &mut Vec<crate::wfview::Act>) {
        let Some(a) = self.sweep.as_ref() else { return };
        let done: Vec<(usize, &Pt)> = a
            .points
            .iter()
            .enumerate()
            .filter(|(_, p)| p.state == "done")
            .collect();
        let mut keys: Vec<&String> = done
            .iter()
            .flat_map(|(_, p)| p.metrics.keys())
            .filter(|k| !matches!(k.as_str(), "dofs" | "n_solutions" | "seconds"))
            .collect();
        keys.sort();
        keys.dedup();
        let varies = |k: &str| {
            let v: Vec<f64> = done
                .iter()
                .filter_map(|(_, p)| p.metrics.get(k).copied())
                .collect();
            v.windows(2)
                .any(|p| (p[0] - p[1]).abs() > 1e-12 * p[0].abs().max(1e-300))
        };
        if w.sweep.metric.is_empty() || !keys.iter().any(|k| **k == w.sweep.metric) {
            // the metric the Analysis page would plot first (neff, the eigenvalue), else the first that varies
            let preferred = ["neff_re", "eigenvalue_re", "value_1"]
                .iter()
                .find_map(|p| keys.iter().find(|k| k.as_str() == *p));
            w.sweep.metric = preferred
                .or_else(|| keys.iter().find(|k| varies(k)))
                .or(keys.first())
                .map(|k| k.to_string())
                .unwrap_or_default();
        }
        if w.sweep.metric.is_empty() {
            return;
        }
        if w.sweep.chart_axis >= a.axes.len().max(1) {
            w.sweep.chart_axis = 0;
        }
        ui.horizontal_wrapped(|ui| {
            ui.label("Metric");
            egui::ComboBox::from_id_salt("sweep-metric")
                .selected_text(fmt::key_label(&w.sweep.metric))
                .show_ui(ui, |ui| {
                    for k in &keys {
                        ui.selectable_value(&mut w.sweep.metric, k.to_string(), fmt::key_label(k));
                    }
                });
            if a.axes.len() > 1 {
                ui.label("against");
                let cur_name = a
                    .axes
                    .get(w.sweep.chart_axis)
                    .map(|(t, _)| t.name())
                    .unwrap_or(a.param.as_str());
                egui::ComboBox::from_id_salt("sweep-x-axis")
                    .selected_text(cur_name)
                    .show_ui(ui, |ui| {
                        for (idx, (t, _)) in a.axes.iter().enumerate() {
                            ui.selectable_value(&mut w.sweep.chart_axis, idx, t.name());
                        }
                    });
            }
        });
        let x_idx = w.sweep.chart_axis;
        let x_label = a
            .axes
            .get(x_idx)
            .map(|(t, _)| t.name().to_string())
            .unwrap_or_else(|| a.param.clone());
        let mode_idx = w
            .sweep
            .metric
            .strip_prefix("neff_re_")
            .and_then(|s| s.parse::<usize>().ok())
            .map_or(0, |k| k.saturating_sub(1));
        struct SweepCand<'a> {
            pt_idx: usize,
            pt: &'a Pt,
            coords: [f64; 2],
        }
        let cands: Vec<SweepCand<'_>> = done
            .iter()
            .filter_map(|&(pt_idx, p)| {
                let x = p.values.get(x_idx).copied().unwrap_or(p.value);
                p.metrics.get(&w.sweep.metric).map(|&y| SweepCand {
                    pt_idx,
                    pt: p,
                    coords: [x, y],
                })
            })
            .collect();
        let pts: Vec<[f64; 2]> = cands.iter().map(|c| c.coords).collect();
        let c = theme::accent(ui.ctx());
        let out = egui_plot::Plot::new(("sweep_plot", &w.id))
            .height(180.0)
            .x_axis_label(x_label)
            .allow_scroll(false)
            .show(ui, |p| {
                if pts.len() > 1 && a.axes.len() <= 1 {
                    p.line(
                        egui_plot::Line::new("sweep", egui_plot::PlotPoints::from(pts.clone()))
                            .color(c),
                    );
                }
                p.points(
                    egui_plot::Points::new("sweep", egui_plot::PlotPoints::from(pts))
                        .radius(4.0)
                        .color(c)
                        .shape(egui_plot::MarkerShape::Circle),
                );
            });
        let locked = self.busy.is_some();
        let dragged = out.response.dragged();
        let clicked_pos = (!dragged && out.response.clicked() && !locked)
            .then(|| out.response.interact_pointer_pos())
            .flatten();
        let hovered = if dragged {
            None
        } else {
            crate::wfview::pick_screen_point(
                out.response.hover_pos(),
                &out.transform,
                cands.iter().map(|cand| cand.coords),
                14.0,
            )
        };
        if let Some((hi, screen_pos)) = hovered {
            ui.painter()
                .with_clip_rect(out.response.rect)
                .circle_stroke(screen_pos, 8.5, egui::Stroke::new(2.0, c));
            let cand = &cands[hi];
            let tip = format!(
                "{}\nmode {} · {} -> {}\nClick to preview fields",
                cand.pt.label,
                mode_idx + 1,
                fmt::si(cand.coords[0], ""),
                fmt::si(cand.coords[1], "")
            );
            out.response.on_hover_text(tip);
        }
        if let Some((ci, _)) = crate::wfview::pick_screen_point(
            clicked_pos,
            &out.transform,
            cands.iter().map(|cand| cand.coords),
            14.0,
        ) {
            let cand = &cands[ci];
            acts.push(crate::wfview::Act::PreviewRunPoint {
                label: cand.pt.label.clone(),
                run_id: cand.pt.run_id.clone(),
                sweep: Some((a.id, cand.pt_idx)),
                mode_idx,
            });
        }
        crate::wfview::render_preview_miss_cta(ui, w, acts, locked);
    }
}

/// The most points one sweep may have (the engine's own limit).
pub const MAX_POINTS: usize = 500;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_are_even_and_include_both_ends() {
        assert_eq!(values(1.0, 3.0, 5), vec![1.0, 1.5, 2.0, 2.5, 3.0]);
        assert_eq!(values(2.0, 9.0, 1), vec![2.0]);
        assert!(values(0.0, 1.0, 0).is_empty());
    }

    #[test]
    fn numbers_are_read_with_exponents_and_units() {
        assert_eq!(parse_number("450e-9"), Some(450e-9));
        assert_eq!(parse_number(" 450 nm "), Some(450e-9));
        assert_eq!(parse_number("1.5um"), Some(1.5e-6));
        assert_eq!(parse_number("2 mm"), Some(2e-3));
        assert_eq!(parse_number("193 THz"), Some(193e12));
        assert_eq!(parse_number("5 ms"), Some(5e-3));
        assert_eq!(parse_number("wide"), None);
        assert_eq!(parse_number("inf"), None);
    }

    #[test]
    fn a_plan_says_what_it_costs() {
        let p = Plan {
            points: 5,
            meshes: 5,
            solves: 5,
            problems: vec![],
        };
        assert_eq!(p.words(), "5 points: 5 meshes, 5 solves");
        let one = Plan {
            points: 1,
            meshes: 1,
            solves: 1,
            problems: vec![],
        };
        assert_eq!(one.words(), "1 point: 1 mesh, 1 solve");
    }

    #[test]
    fn a_point_spec_sets_the_swept_parameter_and_nothing_else() {
        let base = json!({ "geometry": { "params": [{ "name": "w", "value": 5.0e-7 }, { "name": "t", "value": 2.2e-7 }] } });
        let a = Active {
            wf_id: "w".into(),
            exp: "e".into(),
            id: 1,
            param: "w".into(),
            axes: vec![],
            base,
            points: vec![],
        };
        let spec: Value = serde_json::from_str(&a.point_spec(4.5e-7)).unwrap();
        assert_eq!(spec["geometry"]["params"][0]["value"], json!(4.5e-7));
        assert_eq!(spec["geometry"]["params"][1]["value"], json!(2.2e-7));
    }

    #[test]
    fn record_of_populates_physics_study_and_mesh_metadata() {
        let base = json!({
            "active": "dfs",
            "physics": [{ "physics": "dfs", "study": { "kind": "electrostatic" } }],
            "geometry": { "params": [{ "name": "w", "value": 1e-6 }] }
        });
        let a = Active {
            wf_id: "w".into(),
            exp: "e1".into(),
            id: 1,
            param: "w".into(),
            axes: vec![(SweepTarget::Geom("w".into()), "m".into())],
            base,
            points: vec![Pt {
                value: 2e-6,
                values: vec![2e-6],
                label: "w = 2 µm".into(),
                job_id: Some(7),
                state: "done".into(),
                stage: String::new(),
                seconds: 0.4,
                metrics: BTreeMap::new(),
                error: None,
                mesh_cells: Some(1234),
                mesh_hash: Some("deadbeef".into()),
                run_id: None,
                recorded: false,
            }],
        };
        let (rec, _) = a.record_of(0).expect("finished point produces RunRecord");
        assert_eq!(rec.physics.as_deref(), Some("dfs"));
        assert_eq!(rec.study.as_deref(), Some("electrostatic"));
        assert_eq!(rec.mesh_cells, Some(1234));
        assert_eq!(rec.mesh_hash.as_deref(), Some("deadbeef"));
    }

    #[test]
    fn multi_axis_grid_zip_lhs_sobol_and_max_points_work() {
        let mut app = App::with_context(egui::Context::default());
        app.cmd("set_param", json!({ "name": "w", "value": 5.0e-7 }));
        app.adopt();

        let opts = app.sweep_param_options();
        assert!(opts
            .iter()
            .any(|o| matches!(&o.target, SweepTarget::Geom(n) if n == "w")));
        assert!(opts
            .iter()
            .any(|o| matches!(&o.target, SweepTarget::Study { .. })));

        let study_opt = opts
            .iter()
            .find(|o| matches!(&o.target, SweepTarget::Study { .. }))
            .unwrap()
            .clone();
        let mut form = Form {
            shown: true,
            mode: SweepMode::Grid,
            axes: vec![
                SweepAxis {
                    target: SweepTarget::Geom("w".into()),
                    from: "400 nm".into(),
                    to: "600 nm".into(),
                    n: 3,
                },
                SweepAxis {
                    target: study_opt.target.clone(),
                    from: "1".into(),
                    to: "2".into(),
                    n: 2,
                },
            ],
            ..Default::default()
        };
        let (_, pts, _) = app.sweep_points_and_args(&form).expect("2x3 grid");
        assert_eq!(pts.len(), 6);

        form.mode = SweepMode::Zip;
        form.axes[0].n = 4;
        let (_, pts_zip, _) = app.sweep_points_and_args(&form).expect("zip");
        assert_eq!(pts_zip.len(), 4);

        form.mode = SweepMode::Lhs;
        let (_, pts_lhs, _) = app.sweep_points_and_args(&form).expect("lhs");
        assert_eq!(pts_lhs.len(), 4);

        form.mode = SweepMode::Sobol;
        let (_, pts_sobol, _) = app.sweep_points_and_args(&form).expect("sobol");
        assert_eq!(pts_sobol.len(), 4);

        form.mode = SweepMode::Grid;
        form.axes[0].n = 30;
        form.axes[1].n = 30;
        let err = app.sweep_points_and_args(&form).unwrap_err();
        assert!(err.contains("500"), "expected MAX_POINTS error, got {err}");
    }

    #[test]
    fn active_point_spec_for_updates_both_geom_and_study_params() {
        let base = json!({
            "active": "ems",
            "physics": [{ "physics": "ems", "study": { "kind": "modes", "params": { "freq": 193e12, "n_modes": 4 } } }],
            "geometry": { "params": [{ "name": "w", "value": 5e-7 }] }
        });
        let a = Active {
            wf_id: "w".into(),
            exp: "e1".into(),
            id: 1,
            param: "w".into(),
            axes: vec![
                (SweepTarget::Geom("w".into()), "m".into()),
                (
                    SweepTarget::Study {
                        physics: "ems".into(),
                        study: "modes".into(),
                        param: "freq".into(),
                    },
                    "Hz".into(),
                ),
            ],
            base,
            points: vec![Pt {
                value: 4.5e-7,
                values: vec![4.5e-7, 200e12],
                label: "w = 450 nm, freq = 200 THz".into(),
                job_id: Some(1),
                state: "done".into(),
                stage: String::new(),
                seconds: 0.5,
                metrics: BTreeMap::new(),
                error: None,
                mesh_cells: Some(900),
                mesh_hash: Some("abc".into()),
                run_id: None,
                recorded: false,
            }],
        };
        let (rec, spec_str) = a.record_of(0).unwrap();
        let spec: Value = serde_json::from_str(&spec_str).unwrap();
        assert_eq!(spec["geometry"]["params"][0]["value"], json!(4.5e-7));
        assert_eq!(spec["physics"][0]["study"]["params"]["freq"], json!(200e12));
        assert_eq!(spec["physics"][0]["study"]["params"]["n_modes"], json!(4));
        assert_eq!(rec.params.get("freq").copied(), Some(200e12));
        assert_eq!(rec.mesh_cells, Some(900));
        assert_eq!(rec.mesh_hash.as_deref(), Some("abc"));
    }
}
