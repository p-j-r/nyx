// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Discrete adjoint sensitivity evaluation (`sensitivity_run`) and gradient-based shape, material,
//! and PDE-filtered topology optimization (`optimize_run`, wiring `femcore::linalg::opt::{lbfgs,
//! nonlinear_cg, mma}`, ADR 142).
//!
//! Nothing here names a specific physics crate: every forward solve and discrete adjoint evaluation
//! dispatches through `dyn nyx_physics::Physics` via `Engine::registry()`.

use crate::engine::{Engine, Pending};
use crate::geometry;
use crate::jobs::{JobId, JobOutput, Lane, OptimizeOutcome};
use crate::meshing::MeshedModel;
use crate::physics_for;
use crate::queue::QueueOpts;
use femcore::fem_mixed::{cell_measure_mixed, lagrange_nloc, LagrangeSpace};
use femcore::linalg::opt::{
    lbfgs_cancellable, mma_cancellable, nonlinear_cg_cancellable, MinOptions, MmaEval, MmaOptions, StopReason,
};
use femcore::progress::Progress;
use femcore::topology::{compute_shape_velocity, displace_mesh, HelmholtzFilter, ShapeVelocityField};
use nyx_physics::{
    validate_spec, CellField, ConstraintSpec, ContinuationStage, DesignParam, Error, LabelResolver, MaterialAssign,
    OptimizeSense, OptimizeSpec, ProblemSpec, PropValue, Scalar, SensitivityObjective, SensitivityReport,
    SensitivityRequest, SolveResult, TrackedModeBasis,
};
use serde::Deserialize;
use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;
use std::time::Instant;

fn stop_reason_name(r: StopReason) -> &'static str {
    match r {
        StopReason::GradientTolerance => "gradient_tolerance",
        StopReason::FunctionTolerance => "function_tolerance",
        StopReason::StepTolerance => "step_tolerance",
        StopReason::MaxIterations => "max_iterations",
        StopReason::LineSearchFailed => "line_search_failed",
        StopReason::KktTolerance => "kkt_tolerance",
    }
}

/// Metadata describing how one entry in `SensitivityRequest::params` maps onto the flat optimizer vector `x`.
#[derive(Clone)]
enum ParamSlot {
    ParamVar {
        name: String,
        offset: usize,
        base_val: f64,
        min: Option<f64>,
        max: Option<f64>,
    },
    MaterialScalar {
        region: String,
        property: String,
        offset: usize,
        min: Option<f64>,
        max: Option<f64>,
    },
    EmeSegmentLength {
        segment: usize,
        offset: usize,
        min: Option<f64>,
        max: Option<f64>,
    },
    Topology {
        param_idx: usize,
        domain: String,
        offset: usize,
        len: usize,
        filter: Arc<HelmholtzFilter>,
        cell_vols: Vec<f64>,
    },
}

#[derive(Clone, Copy, Debug)]
struct TopologyMetrics {
    raw_greyness: f64,
    physical_greyness: f64,
    vf_normalized_greyness: f64,
}

fn compute_topology_metrics(raw: &[f64], projected: Option<&[f64]>, vols: &[f64], vf: f64) -> TopologyMetrics {
    let weighted_mnd = |vals: &[f64]| -> f64 {
        if vals.is_empty() {
            return 0.0;
        }
        if vols.len() == vals.len() {
            let (mut num, mut den) = (0.0_f64, 0.0_f64);
            for (&r, &v) in vals.iter().zip(vols) {
                let rc = r.clamp(0.0, 1.0);
                let w = v.max(0.0);
                num += w * (4.0 * rc * (1.0 - rc));
                den += w;
            }
            if den > 0.0 {
                return num / den;
            }
        }
        vals.iter()
            .map(|&r| {
                let rc = r.clamp(0.0, 1.0);
                4.0 * rc * (1.0 - rc)
            })
            .sum::<f64>()
            / vals.len() as f64
    };
    let raw_greyness = weighted_mnd(raw);
    let physical_greyness = projected.map(weighted_mnd).unwrap_or(raw_greyness);
    let vf_normalized_greyness = if vf > 1e-12 { physical_greyness / vf } else { physical_greyness };
    TopologyMetrics { raw_greyness, physical_greyness, vf_normalized_greyness }
}

fn flatten_projected_densities(map: &BTreeMap<usize, Vec<f64>>) -> Option<Vec<f64>> {
    if map.is_empty() {
        return None;
    }
    if map.len() == 1 {
        return map.values().next().cloned();
    }
    let mut flat = Vec::new();
    for v in map.values() {
        flat.extend_from_slice(v);
    }
    Some(flat)
}

fn read_and_promote_material_scalar(
    p_phys: &dyn nyx_physics::Physics,
    spec: &mut ProblemSpec,
    model: &MeshedModel,
    library: &Arc<femcore::material::Library>,
    region: &str,
    property: &str,
) -> Result<f64, Error> {
    if let Some(assign) = spec.materials.get(region) {
        match assign {
            MaterialAssign::Props(map) => {
                if let Some(&v) = map.get(property) {
                    return Ok(v);
                }
            }
            MaterialAssign::PropsTensor(map) | MaterialAssign::Override { overrides: map, .. } => {
                if let Some(PropValue::Scalar(v)) = map.get(property) {
                    return Ok(*v);
                }
            }
            MaterialAssign::Named(_) | MaterialAssign::Oriented { .. } => {}
        }
    }
    let mut ctx = nyx_physics::Ctx::new(model);
    ctx.library = Some(library.clone());
    let mats = nyx_physics::decode::materials_by_label(spec, &ctx, &p_phys.properties())?;
    let doms = nyx_physics::LabelResolver::domains(model, region)?;
    if let Some(&d0) = doms.first() {
        if let Some(v) = mats.get(d0, property) {
            match spec.materials.get(region) {
                Some(MaterialAssign::Override { .. }) => {
                    set_spec_material_scalar(spec, region, property, v);
                }
                Some(MaterialAssign::Props(_) | MaterialAssign::PropsTensor(_)) => {}
                Some(MaterialAssign::Named(_) | MaterialAssign::Oriented { .. }) | None => {
                    let mut inline = mats.domains.get(&d0).cloned().unwrap_or_default();
                    inline.insert(property.to_string(), v);
                    spec.materials.insert(region.to_string(), MaterialAssign::Props(inline));
                }
            }
            return Ok(v);
        }
    }
    Err(Error::invalid(format!(
        "MaterialScalar '{region}.{property}' has no initial scalar value on region '{region}' (assign an inline scalar property first)"
    )))
}

fn set_spec_material_scalar(spec: &mut ProblemSpec, region: &str, property: &str, val: f64) {
    match spec.materials.get_mut(region) {
        Some(MaterialAssign::Props(map)) => {
            map.insert(property.to_string(), val);
        }
        Some(MaterialAssign::PropsTensor(map) | MaterialAssign::Override { overrides: map, .. }) => {
            map.insert(property.to_string(), PropValue::Scalar(val));
        }
        Some(MaterialAssign::Named(_)) | Some(MaterialAssign::Oriented { .. }) | None => {
            let mut props = BTreeMap::new();
            props.insert(property.to_string(), val);
            spec.materials.insert(region.to_string(), MaterialAssign::Props(props));
        }
    }
}

fn parse_optimize_spec(args: &Value) -> Result<(OptimizeSpec, bool), Error> {
    let opt_obj = args.get("optimize").filter(|v| !v.is_null());
    let mut explicit_ftol = opt_obj.and_then(|v| v.get("ftol")).is_some_and(|v| !v.is_null());
    let mut opt: OptimizeSpec = match opt_obj {
        Some(v) => serde_json::from_value(v.clone()).map_err(|e| Error::invalid(format!("`optimize`: {e}")))?,
        None => OptimizeSpec::default(),
    };
    if let Some(alg) = args.get("algorithm").and_then(Value::as_str) {
        opt.algorithm = alg.to_string();
    }
    if let Some(s) = args.get("sense").filter(|v| !v.is_null()) {
        opt.sense = serde_json::from_value(s.clone()).map_err(|e| Error::invalid(format!("`sense`: {e}")))?;
    }
    if let Some(n) = args.get("max_iters").and_then(Value::as_u64) {
        opt.max_iters = n as usize;
    }
    if let Some(g) = args.get("gtol").and_then(Value::as_f64) {
        opt.gtol = g;
    }
    if let Some(f) = args.get("ftol").and_then(Value::as_f64) {
        opt.ftol = f;
        explicit_ftol = true;
    }
    if let Some(xt) = args.get("xtol").and_then(Value::as_f64) {
        opt.xtol = xt;
    }
    if let Some(ml) = args.get("move_limit").and_then(Value::as_f64) {
        opt.move_limit = ml;
    }
    if let Some(cs) = args.get("constraints").filter(|v| !v.is_null()) {
        opt.constraints =
            serde_json::from_value(cs.clone()).map_err(|e| Error::invalid(format!("`constraints`: {e}")))?;
    }
    if let Some(sched) = args.get("continuation_schedule").filter(|v| !v.is_null()) {
        opt.continuation_schedule = serde_json::from_value(sched.clone())
            .map_err(|e| Error::invalid(format!("`continuation_schedule`: {e}")))?;
    }
    opt.validate_finite()?;
    Ok((opt, explicit_ftol))
}

#[derive(Clone, Debug, PartialEq, Deserialize)]
enum WeightedSumTag {
    #[serde(rename = "weighted_sum")]
    WeightedSum,
}

#[derive(Clone, Debug, PartialEq, Deserialize)]
enum SmoothMinTag {
    #[serde(rename = "smooth_min")]
    SmoothMin,
}

fn default_one() -> f64 {
    1.0
}

#[derive(Clone, Debug, PartialEq, Deserialize)]
struct WeightedTerm {
    #[serde(default = "default_one")]
    weight: f64,
    objective: CompositeObjective,
}

#[derive(Clone, Debug, PartialEq, Deserialize)]
#[serde(untagged)]
enum CompositeObjective {
    WeightedSum {
        #[allow(dead_code)]
        kind: WeightedSumTag,
        terms: Vec<WeightedTerm>,
    },
    SmoothMin {
        #[allow(dead_code)]
        kind: SmoothMinTag,
        #[serde(default)]
        alpha: Option<f64>,
        terms: Vec<CompositeObjective>,
    },
    Leaf(SensitivityObjective),
}

impl CompositeObjective {
    fn validate(&self, params: &[DesignParam]) -> Result<(), Error> {
        match self {
            CompositeObjective::WeightedSum { terms, .. } => {
                if terms.is_empty() {
                    return Err(Error::invalid("`weighted_sum` objective requires non-empty `terms`"));
                }
                for t in terms {
                    if !t.weight.is_finite() {
                        return Err(Error::invalid("`weighted_sum` term weight must be finite"));
                    }
                    t.objective.validate(params)?;
                }
                Ok(())
            }
            CompositeObjective::SmoothMin { alpha, terms, .. } => {
                if terms.is_empty() {
                    return Err(Error::invalid("`smooth_min` objective requires non-empty `terms`"));
                }
                let a = alpha.unwrap_or(20.0);
                if !(a.is_finite() && a > 0.0) {
                    return Err(Error::invalid("`smooth_min` `alpha` must be a positive finite number"));
                }
                for t in terms {
                    t.validate(params)?;
                }
                Ok(())
            }
            CompositeObjective::Leaf(leaf) => SensitivityRequest::new(leaf.clone(), params.to_vec()).validate_finite(),
        }
    }
}

fn combine_reports(
    reports: Vec<SensitivityReport>,
    weights: &[f64],
    objective_value: f64,
) -> Result<SensitivityReport, Error> {
    let mut iter = reports.into_iter().zip(weights.iter().copied());
    let (mut acc, w0) = iter.next().ok_or_else(|| Error::invalid("composite objective produced zero sub-reports"))?;
    acc.objective = objective_value;
    for g in &mut acc.flat_gradient {
        *g *= w0;
    }
    for block in &mut acc.gradients {
        for g in block {
            *g *= w0;
        }
    }
    for (rep, wk) in iter {
        if rep.flat_gradient.len() != acc.flat_gradient.len() || rep.gradients.len() != acc.gradients.len() {
            return Err(Error::Solver("composite sub-objectives returned mismatched gradient dimensions".into()));
        }
        for (dst, &src) in acc.flat_gradient.iter_mut().zip(&rep.flat_gradient) {
            *dst += wk * src;
        }
        for (dblock, sblock) in acc.gradients.iter_mut().zip(&rep.gradients) {
            if dblock.len() != sblock.len() {
                return Err(Error::Solver(
                    "composite sub-objectives returned mismatched gradient block lengths".into(),
                ));
            }
            for (dst, &src) in dblock.iter_mut().zip(sblock) {
                *dst += wk * src;
            }
        }
        for (k, v) in rep.aux_scalars {
            acc.aux_scalars.entry(k).or_insert(v);
        }
        acc.log.extend(rep.log);
    }
    acc.check_finite()?;
    Ok(acc)
}

fn eval_composite_with<F>(obj: &CompositeObjective, eval_leaf: &mut F) -> Result<SensitivityReport, Error>
where
    F: FnMut(&SensitivityObjective) -> Result<SensitivityReport, Error>,
{
    match obj {
        CompositeObjective::Leaf(leaf) => {
            let r = eval_leaf(leaf)?;
            r.check_finite()?;
            Ok(r)
        }
        CompositeObjective::WeightedSum { terms, .. } => {
            let mut reps = Vec::with_capacity(terms.len());
            let mut weights = Vec::with_capacity(terms.len());
            let mut obj_sum = 0.0_f64;
            for t in terms {
                let r = eval_composite_with(&t.objective, eval_leaf)?;
                obj_sum += t.weight * r.objective;
                reps.push(r);
                weights.push(t.weight);
            }
            combine_reports(reps, &weights, obj_sum)
        }
        CompositeObjective::SmoothMin { alpha, terms, .. } => {
            let a = alpha.unwrap_or(20.0);
            let mut reps = Vec::with_capacity(terms.len());
            for t in terms {
                reps.push(eval_composite_with(t, eval_leaf)?);
            }
            let m = reps.iter().map(|r| r.objective).fold(f64::INFINITY, f64::min);
            let exps: Vec<f64> = reps.iter().map(|r| (-a * (r.objective - m)).exp()).collect();
            let sum_exp: f64 = exps.iter().sum();
            if !(sum_exp.is_finite() && sum_exp > 0.0) {
                return Err(Error::NonFinite("smooth_min log-sum-exp denominator is non-finite".into()));
            }
            let obj_val = m - (sum_exp.ln() / a);
            let weights: Vec<f64> = exps.into_iter().map(|e| e / sum_exp).collect();
            combine_reports(reps, &weights, obj_val)
        }
    }
}

fn parse_objective_and_params(args: &Value) -> Result<(CompositeObjective, Vec<DesignParam>), Error> {
    let obj_val =
        args.get("objective").filter(|v| !v.is_null()).ok_or_else(|| Error::invalid("`objective` is required"))?;
    let objective: CompositeObjective =
        serde_json::from_value(obj_val.clone()).map_err(|e| Error::invalid(format!("`objective`: {e}")))?;
    let params_val = args
        .get("params")
        .filter(|v| !v.is_null())
        .ok_or_else(|| Error::invalid("`params` is required (a non-empty list of design parameters)"))?;
    let params: Vec<DesignParam> =
        serde_json::from_value(params_val.clone()).map_err(|e| Error::invalid(format!("`params`: {e}")))?;
    Ok((objective, params))
}

impl Engine {
    fn resolve_target_physics(&self, args: &Value) -> Result<String, Error> {
        if self.project.physics.is_empty() {
            return Err(Error::invalid("the project has no physics; add one first (add_physics)"));
        }
        let target = match args.get("physics").filter(|v| !v.is_null()) {
            Some(v) => {
                v.as_str().ok_or_else(|| Error::invalid("`physics` must be a three-letter physics code"))?.to_string()
            }
            None => self
                .project
                .active
                .clone()
                .or_else(|| self.project.physics.first().map(|s| s.physics.clone()))
                .ok_or_else(|| Error::invalid("the project has no active physics"))?,
        };
        if self.project.spec(&target).is_none() {
            return Err(Error::invalid(format!("the project has no problem for '{target}'")));
        }
        Ok(target)
    }

    fn ensure_base_model(&mut self) -> Result<Arc<MeshedModel>, Error> {
        self.project.geometry.validate().map_err(|e| Error::invalid(format!("geometry: {e}")))?;
        if let Some(m) = self.model() {
            return Ok(m.clone());
        }
        let key = self.mesh_key();
        if let Some(m) = self.stages.mesh(&key) {
            self.model = Some((key, m.clone()));
            return Ok(m);
        }
        let sizing = self.sizing();
        let mut m = crate::meshing::mesh_project(&*self.mesher, &self.project, &self.project.mesh, sizing.as_ref())?;
        if let Some(active) = &self.project.mesh.active_domains {
            m = m.restrict_to_active(active)?;
        }
        let arc = Arc::new(m);
        self.stages.put_mesh(&key, &arc);
        self.model = Some((key, arc.clone()));
        Ok(arc)
    }

    pub(crate) fn ensure_physics_model(&mut self, physics_id: &str) -> Result<Arc<MeshedModel>, Error> {
        self.project.geometry.validate().map_err(|e| Error::invalid(format!("geometry: {e}")))?;
        if self.project.has_own_mesh(physics_id) {
            let settings = self.project.mesh_for(physics_id).clone();
            let lib = self.library().ok();
            let sizing = if settings.physics_sizing {
                self.registry
                    .get(physics_id)
                    .and_then(|p| self.project.spec(physics_id).map(|sp| p.sizing(sp, lib.as_ref())))
                    .filter(|s| !s.wavelengths.is_empty())
            } else {
                None
            };
            let mut m = crate::meshing::mesh_project(&*self.mesher, &self.project, &settings, sizing.as_ref())?;
            if let Some(active) = &settings.active_domains {
                m = m.restrict_to_active(active)?;
            }
            return Ok(Arc::new(m));
        }
        self.ensure_base_model()
    }

    #[allow(clippy::type_complexity)]
    fn upstream_done_for(
        &mut self,
        physics_id: &str,
        library: &Arc<femcore::material::Library>,
        progress: &Arc<Progress>,
    ) -> Result<(Vec<(String, SolveResult)>, BTreeMap<String, Arc<MeshedModel>>), Error> {
        let target_p = physics_for(&self.registry, physics_id)?;
        let target_study = self.project.spec(physics_id).map(|s| s.study.kind.as_str()).unwrap_or("");
        let target_roles: Vec<String> = target_p.study_imports(target_study).into_iter().map(|l| l.role).collect();
        if target_roles.is_empty() {
            return Ok((Vec::new(), BTreeMap::new()));
        }

        // Collect stationary/static upstream physics in the project whose exported roles feed `physics_id`
        let mut upstream_ids: Vec<&str> = Vec::new();
        for sp in &self.project.physics {
            if sp.physics == physics_id {
                continue;
            }
            if !matches!(sp.study.kind.as_str(), "electrostatic" | "heat_stationary" | "conduction" | "static") {
                continue;
            }
            if let Some(src_p) = self.registry.get(&sp.physics) {
                let exports_needed =
                    src_p.spec_exports(sp, Some(library)).iter().any(|ex| target_roles.contains(&ex.role));
                if exports_needed {
                    upstream_ids.push(sp.physics.as_str());
                }
            }
        }
        if upstream_ids.is_empty() {
            return Ok((Vec::new(), BTreeMap::new()));
        }

        let mut all_ids = upstream_ids.clone();
        all_ids.push(physics_id);
        let order = crate::solve::project_solve_order(&self.registry, &self.project, Some(library), &all_ids)?;
        let upstream: Vec<String> = order.into_iter().filter(|id| id != physics_id).collect();
        if upstream.is_empty() {
            return Ok((Vec::new(), BTreeMap::new()));
        }

        // Reuse fresh stored results & per-physics models when already solved and non-stale
        if upstream.iter().all(|id| self.results.contains_key(id) && !self.is_stale(id)) {
            let mut done = Vec::with_capacity(upstream.len());
            let mut models = BTreeMap::new();
            for id in upstream {
                if let Some(st) = self.results.get(&id) {
                    models.insert(id.clone(), st.model.clone());
                    done.push((id, (*st.result).clone()));
                }
            }
            return Ok((done, models));
        }

        let proj_base = self.ensure_base_model()?;
        let out = crate::solve::run_chain_models(
            &self.registry,
            &self.project,
            proj_base,
            &upstream,
            library,
            progress.clone(),
            false,
            &*self.mesher,
        );
        if let Some(e) = out.failed {
            return Err(e);
        }
        let done = out.results.into_iter().map(|r| (r.physics.clone(), r)).collect();
        Ok((done, out.models))
    }

    /// Evaluates exact discrete adjoint sensitivities (`J(p)` and `dJ/dp`) on the current project.
    pub fn sensitivity_run(&mut self, args: &Value) -> Result<Value, Error> {
        let wait = args.get("wait").and_then(Value::as_bool).unwrap_or(true);
        let id = self.start_sensitivity_job(args, false)?;
        if wait {
            self.wait(id)
        } else {
            Ok(json!({ "job": id }))
        }
    }

    pub(crate) fn start_sensitivity_job(&mut self, args: &Value, force_inproc: bool) -> Result<JobId, Error> {
        if self.cancel_flag.load(Ordering::Acquire) {
            return Err(Error::Cancelled);
        }
        self.check_isolation_args(args)?;
        let target = self.resolve_target_physics(args)?;
        self.project.check(&self.registry)?;
        let (objective, params) = parse_objective_and_params(args)?;
        objective.validate(&params)?;

        let has_topology = params.iter().any(|p| matches!(p, DesignParam::TopologyDensity { .. }));
        let explicit_isolate = if force_inproc { Some(false) } else { args.get("isolate").and_then(Value::as_bool) };
        let remote = self.prepare_task_worker(&target, explicit_isolate, has_topology)?;
        let submit = self.submission(
            &format!("sensitivity {target}"),
            Lane::Heavy,
            &QueueOpts::default(),
            &format!("sensitivity {target}"),
        );
        let args_owned = strip_control_args(args);
        let id = if let Some((spec, pool)) = remote {
            self.jobs.submit(submit, move |progress| {
                crate::worker::run_remote_task_pooled(&pool, &spec, "sensitivity", &args_owned, &progress).map(|done| {
                    match done {
                        crate::worker::TaskDone::Sensitivity { reply, worker } => {
                            JobOutput::Sensitivity { reply, worker: Some(worker) }
                        }
                        crate::worker::TaskDone::Optimize(_) => {
                            unreachable!("sensitivity worker task returned optimize output")
                        }
                    }
                })
            })
        } else {
            let mut job_eng = self.snapshot_for_heavy_job();
            self.jobs.submit(submit, move |progress| {
                let cancel = job_eng.cancel_flag.clone();
                let reply = run_sensitivity_core(&mut job_eng, &args_owned, &progress, &cancel)?;
                Ok(JobOutput::Sensitivity { reply, worker: None })
            })
        };
        self.pending.insert(id, Pending::Sensitivity { generation: self.generation });
        self.note_job(id, "sensitivity", vec![target]);
        Ok(id)
    }

    /// Runs gradient-based shape, material, or PDE-filtered topology optimization (`lbfgs`, `ncg`, `mma`),
    /// optionally across a multi-stage Heaviside `beta`-continuation schedule, updates the project (unless
    /// `apply: false`), stores the final solved fields (including `"topology_density"` when applicable),
    /// and optionally writes an optimization checkpoint JSON file (`checkpoint_path`).
    pub fn optimize_run(&mut self, args: &Value) -> Result<Value, Error> {
        let wait = args.get("wait").and_then(Value::as_bool).unwrap_or(true);
        let id = self.start_optimize_job(args, false)?;
        if wait {
            self.wait(id)
        } else {
            Ok(json!({ "job": id }))
        }
    }

    pub(crate) fn start_optimize_job(&mut self, args: &Value, force_inproc: bool) -> Result<JobId, Error> {
        if self.cancel_flag.load(Ordering::Acquire) {
            return Err(Error::Cancelled);
        }
        self.check_isolation_args(args)?;
        let target = self.resolve_target_physics(args)?;
        self.project.check(&self.registry)?;
        let (objective, params) = parse_objective_and_params(args)?;
        objective.validate(&params)?;
        let (_opt_spec, _) = parse_optimize_spec(args)?;

        let remesh = args.get("remesh").and_then(Value::as_bool).unwrap_or(false);
        let has_topology = params.iter().any(|p| matches!(p, DesignParam::TopologyDensity { .. }));
        if has_topology && remesh {
            return Err(Error::invalid(
                "`remesh: true` cannot be combined with `topology_density` parameters (cellwise densities require a fixed mesh)",
            ));
        }

        let checkpoint_path = match args.get("checkpoint_path").filter(|v| !v.is_null()) {
            None => None,
            Some(v) => {
                let s = v
                    .as_str()
                    .filter(|s| !s.trim().is_empty())
                    .ok_or_else(|| Error::invalid("`checkpoint_path` must be a non-empty file path string"))?;
                Some(crate::path_guard::check_path(&self.path_roots, "optimize_run", "checkpoint_path", s)?)
            }
        };

        if !force_inproc && self.should_auto_store() {
            self.save_to_workspace(None)?;
        }

        let explicit_isolate = if force_inproc { Some(false) } else { args.get("isolate").and_then(Value::as_bool) };
        let remote = self.prepare_task_worker(&target, explicit_isolate, has_topology)?;
        let submit = self.submission(
            &format!("optimize {target}"),
            Lane::Heavy,
            &QueueOpts::default(),
            &format!("optimize {target}"),
        );
        let args_owned = strip_control_args(args);
        let id = if let Some((spec, pool)) = remote {
            self.jobs.submit(submit, move |progress| {
                crate::worker::run_remote_task_pooled(&pool, &spec, "optimize", &args_owned, &progress).map(|done| {
                    match done {
                        crate::worker::TaskDone::Optimize(out) => JobOutput::Optimize(out),
                        crate::worker::TaskDone::Sensitivity { .. } => {
                            unreachable!("optimize worker task returned sensitivity output")
                        }
                    }
                })
            })
        } else {
            let mut job_eng = self.snapshot_for_heavy_job();
            self.jobs.submit(submit, move |progress| {
                let cancel = job_eng.cancel_flag.clone();
                let out = run_optimize_core(&mut job_eng, &args_owned, &progress, &cancel)?;
                Ok(JobOutput::Optimize(Box::new(out)))
            })
        };
        self.pending.insert(id, Pending::Optimize { generation: self.generation, checkpoint_path });
        self.note_job(id, "optimize", vec![target]);
        Ok(id)
    }
}

fn strip_control_args(args: &Value) -> Value {
    let mut map = args.as_object().cloned().unwrap_or_default();
    map.remove("wait");
    map.remove("isolate");
    map.remove("checkpoint_path");
    Value::Object(map)
}

fn check_cancelled(progress: &Arc<Progress>, cancel: &Arc<AtomicBool>) -> Result<(), Error> {
    if cancel.load(Ordering::Acquire) || progress.is_cancelled() {
        cancel.store(true, Ordering::Release);
        progress.cancel();
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}

/// Core discrete adjoint sensitivity evaluation runnable identically in-process on `JobRunner` or inside a worker.
pub(crate) fn run_sensitivity_core(
    engine: &mut Engine,
    args: &Value,
    progress: &Arc<Progress>,
    cancel: &Arc<AtomicBool>,
) -> Result<Value, Error> {
    let t0 = Instant::now();
    check_cancelled(progress, cancel)?;
    let _installed = femcore::progress::install(progress);
    let _stage = femcore::progress::stage("computing discrete adjoint sensitivities");
    let target = engine.resolve_target_physics(args)?;
    engine.project.check(&engine.registry)?;
    let (objective, params) = parse_objective_and_params(args)?;
    objective.validate(&params)?;

    let step_rel = args.get("shape_step_rel").and_then(Value::as_f64);
    let include_densities = args.get("include_densities").and_then(Value::as_bool).unwrap_or(true);
    let fd_opt = args.get("fd_check").filter(|v| !v.is_null() && !matches!(v, Value::Bool(false))).cloned();

    let model = engine.ensure_physics_model(&target)?;
    let library = engine.library()?;
    let (done, chain_models) = engine.upstream_done_for(&target, &library, progress)?;

    let mut shape_velocities = BTreeMap::new();
    for param in &params {
        if let DesignParam::ParamVar { name, .. } = param {
            if !shape_velocities.contains_key(name) {
                let vel =
                    compute_shape_velocity(&engine.project.geometry, model.evaluated(), model.mesh(), name, step_rel)
                        .map_err(Error::invalid)?;
                shape_velocities.insert(name.clone(), vel);
            }
        }
    }

    let p = physics_for(&engine.registry, &target)?;
    let spec_raw = engine
        .project
        .spec(&target)
        .ok_or_else(|| Error::invalid(format!("the project has no problem for '{target}'")))?;
    let spec = crate::project::resolve_spec_param_exprs(&engine.project.geometry, spec_raw)?;
    validate_spec(p, &spec)?;

    let eval_at = |mesh_ref: &nyx_physics::Mesh,
                   resolver: &MeshedModel,
                   spec_cur: &ProblemSpec,
                   params_cur: &[DesignParam],
                   vels: &BTreeMap<String, ShapeVelocityField>|
     -> Result<SensitivityReport, Error> {
        check_cancelled(progress, cancel)?;
        eval_composite_with(&objective, &mut |leaf| {
            check_cancelled(progress, cancel)?;
            let mut req = SensitivityRequest::new(leaf.clone(), params_cur.to_vec());
            req.shape_velocities = vels.clone();
            let mut ctx = crate::solve::build_solve_ctx(
                &engine.registry,
                resolver,
                p,
                spec_cur,
                &library,
                progress,
                &done,
                &chain_models,
            )?;
            p.sensitivity(mesh_ref, spec_cur, &mut ctx, &req)
        })
    };

    let mut report = eval_at(model.mesh(), &model, &spec, &params, &shape_velocities)?;
    if !report.projected_densities.is_empty() {
        let mixed0 = model.mixed_mesh();
        for (p_idx, prm) in params.iter().enumerate() {
            if let DesignParam::TopologyDensity { domain, initial_density, densities, .. } = prm {
                let dom_labels = model.domains(domain)?;
                let design_cells: Vec<usize> = mixed0
                    .cell_labels
                    .iter()
                    .enumerate()
                    .filter(|(_, l)| dom_labels.contains(l))
                    .map(|(ci, _)| ci)
                    .collect();
                let nc = design_cells.len();
                let vols: Vec<f64> = design_cells.iter().map(|&ci| cell_measure_mixed(&mixed0, ci)).collect();
                let raw_vec: Vec<f64> =
                    if densities.len() == nc { densities.clone() } else { vec![initial_density.unwrap_or(0.5); nc] };
                let vf = report.volume_fractions.get(&p_idx).copied().unwrap_or(0.0);
                let metrics = compute_topology_metrics(
                    &raw_vec,
                    report.projected_densities.get(&p_idx).map(Vec::as_slice),
                    &vols,
                    vf,
                );
                report.aux_scalars.entry("raw_greyness".into()).or_insert(metrics.raw_greyness);
                report.aux_scalars.entry("physical_greyness".into()).or_insert(metrics.physical_greyness);
                report.aux_scalars.entry("vf_normalized_greyness".into()).or_insert(metrics.vf_normalized_greyness);
                report.aux_scalars.entry("volume_fraction".into()).or_insert(vf);
                let comp_opt = report.aux_scalars.get("compliance").copied().or_else(|| {
                    matches!(objective, CompositeObjective::Leaf(SensitivityObjective::Compliance { target: None }))
                        .then_some(report.objective)
                });
                if let Some(c_val) = comp_opt {
                    if c_val.is_finite() {
                        report.aux_scalars.entry("compliance_vf_normalized".into()).or_insert(c_val * vf);
                    }
                }
            }
        }
    }

    let fd_json = if let Some(fd_val) = fd_opt {
        let (explicit_step, explicit_indices): (Option<f64>, Option<Vec<usize>>) = match &fd_val {
            Value::Bool(true) => (None, None),
            Value::Object(map) => {
                let s = match map.get("step").filter(|v| !v.is_null()) {
                    Some(v) => Some(
                        v.as_f64()
                            .filter(|&x| x.is_finite() && x > 0.0)
                            .ok_or_else(|| Error::invalid("`fd_check.step` must be a positive finite number"))?,
                    ),
                    None => None,
                };
                let idx_list = match map.get("params").filter(|v| !v.is_null()) {
                    Some(v) => {
                        let arr = v
                            .as_array()
                            .ok_or_else(|| Error::invalid("`fd_check.params` must be an array of 0-based indices"))?;
                        let mut out_idx = Vec::with_capacity(arr.len());
                        for item in arr {
                            let i = item
                                .as_u64()
                                .ok_or_else(|| Error::invalid("`fd_check.params` must contain non-negative integers"))?
                                as usize;
                            if i >= report.flat_gradient.len() {
                                return Err(Error::invalid(format!(
                                    "`fd_check.params` index {i} out of bounds (n_design_vars = {})",
                                    report.flat_gradient.len()
                                )));
                            }
                            out_idx.push(i);
                        }
                        Some(out_idx)
                    }
                    None => None,
                };
                (s, idx_list)
            }
            _ => return Err(Error::invalid("`fd_check` must be boolean or an object { step?, params? }")),
        };

        let mut base_spec_fd = spec.clone();
        let mixed0 = model.mixed_mesh();
        #[cfg(feature = "ems")]
        let base_eme_lengths: Vec<f64> = if params.iter().any(|prm| matches!(prm, DesignParam::EmeSegmentLength { .. }))
        {
            let ctx0 = crate::solve::build_solve_ctx(
                &engine.registry,
                &model,
                p,
                &base_spec_fd,
                &library,
                progress,
                &done,
                &chain_models,
            )?;
            nyx_ems::eme_nominal_segment_lengths(model.mesh(), &base_spec_fd, &ctx0)?
        } else {
            Vec::new()
        };
        #[cfg(not(feature = "ems"))]
        let base_eme_lengths: Vec<f64> = Vec::new();

        #[derive(Clone)]
        enum FdTarget {
            ParamVar { name: String, base: f64, label: String },
            MaterialScalar { region: String, property: String, base: f64, label: String },
            EmeSegmentLength { segment: usize, base: f64, label: String },
            TopologyEntry { param_idx: usize, local_idx: usize, base: f64, label: String },
        }

        let mut targets_map: Vec<FdTarget> = Vec::with_capacity(report.flat_gradient.len());
        let mut scalar_indices: Vec<usize> = Vec::new();
        for (p_idx, prm) in params.iter().enumerate() {
            match prm {
                DesignParam::ParamVar { name, .. } => {
                    let base = model
                        .evaluated()
                        .scene()
                        .env
                        .get(name)
                        .ok_or_else(|| Error::invalid(format!("geometry parameter '{name}' does not exist")))?;
                    scalar_indices.push(targets_map.len());
                    targets_map.push(FdTarget::ParamVar { name: name.clone(), base, label: name.clone() });
                }
                DesignParam::MaterialScalar { region, property, .. } => {
                    let base =
                        read_and_promote_material_scalar(p, &mut base_spec_fd, &model, &library, region, property)?;
                    scalar_indices.push(targets_map.len());
                    targets_map.push(FdTarget::MaterialScalar {
                        region: region.clone(),
                        property: property.clone(),
                        base,
                        label: format!("{region}.{property}"),
                    });
                }
                DesignParam::EmeSegmentLength { segment, .. } => {
                    let base = *base_eme_lengths
                        .get(*segment)
                        .ok_or_else(|| Error::invalid(format!("eme_segment_length segment {segment} out of range")))?;
                    scalar_indices.push(targets_map.len());
                    targets_map.push(FdTarget::EmeSegmentLength {
                        segment: *segment,
                        base,
                        label: format!("eme_segment[{segment}]"),
                    });
                }
                DesignParam::TopologyDensity { domain, initial_density, densities, .. } => {
                    let dom_labels = model.domains(domain)?;
                    let n_dom = mixed0.cell_labels.iter().filter(|l| dom_labels.contains(l)).count();
                    let vec0: Vec<f64> = if densities.is_empty() {
                        vec![initial_density.unwrap_or(0.5); n_dom]
                    } else {
                        densities.clone()
                    };
                    for (li, &v0) in vec0.iter().enumerate() {
                        targets_map.push(FdTarget::TopologyEntry {
                            param_idx: p_idx,
                            local_idx: li,
                            base: v0,
                            label: format!("{domain}[{li}]"),
                        });
                    }
                }
            }
        }

        let chosen: Vec<usize> = match explicit_indices {
            Some(list) => list,
            None if !scalar_indices.is_empty() => scalar_indices,
            None => (0..targets_map.len().min(5)).collect(),
        };

        let eval_obj_scalar = |t: &FdTarget, trial_val: f64| -> Result<f64, Error> {
            let mut sp = base_spec_fd.clone();
            let mut prms = params.clone();
            match t {
                FdTarget::ParamVar { name, base, .. } => {
                    let delta = trial_val - *base;
                    let vel = shape_velocities
                        .get(name)
                        .ok_or_else(|| Error::invalid(format!("missing shape velocity for '{name}'")))?;
                    let displaced = displace_mesh(model.mesh(), delta, vel).map_err(Error::invalid)?;
                    Ok(eval_at(&displaced, &model, &sp, &prms, &shape_velocities)?.objective)
                }
                FdTarget::MaterialScalar { region, property, .. } => {
                    set_spec_material_scalar(&mut sp, region, property, trial_val);
                    Ok(eval_at(model.mesh(), &model, &sp, &prms, &shape_velocities)?.objective)
                }
                FdTarget::EmeSegmentLength { segment, .. } => {
                    #[cfg(not(feature = "ems"))]
                    {
                        let _ = segment;
                        return Err(Error::Unsupported(
                            "eme_segment_length requires nyx-engine built with `ems`".into(),
                        ));
                    }
                    #[cfg(feature = "ems")]
                    {
                        let ov = vec![(*segment, trial_val)];
                        let mut ctx = crate::solve::build_solve_ctx(
                            &engine.registry,
                            &model,
                            p,
                            &sp,
                            &library,
                            progress,
                            &done,
                            &chain_models,
                        )?;
                        nyx_ems::eme_set_spec_segment_lengths(&mut sp, &ctx, &base_eme_lengths, &ov)?;
                        let _ = &mut ctx;
                        Ok(eval_at(model.mesh(), &model, &sp, &prms, &shape_velocities)?.objective)
                    }
                }
                FdTarget::TopologyEntry { param_idx, local_idx, .. } => {
                    if let DesignParam::TopologyDensity { domain, initial_density, densities, .. } =
                        &mut prms[*param_idx]
                    {
                        if densities.is_empty() {
                            let dom_labels = model.domains(domain)?;
                            let n_dom = mixed0.cell_labels.iter().filter(|l| dom_labels.contains(l)).count();
                            *densities = vec![initial_density.unwrap_or(0.5); n_dom];
                        }
                        densities[*local_idx] = trial_val;
                    }
                    Ok(eval_at(model.mesh(), &model, &sp, &prms, &shape_velocities)?.objective)
                }
            }
        };

        let mut entries = Vec::with_capacity(chosen.len());
        let mut max_rel_err = 0.0_f64;
        for idx in chosen {
            check_cancelled(progress, cancel)?;
            let target_item = targets_map.get(idx).ok_or_else(|| {
                Error::invalid(format!("fd_check index {idx} unavailable (mapped {})", targets_map.len()))
            })?;
            let (base, label) = match target_item {
                FdTarget::ParamVar { base, label, .. }
                | FdTarget::MaterialScalar { base, label, .. }
                | FdTarget::EmeSegmentLength { base, label, .. }
                | FdTarget::TopologyEntry { base, label, .. } => (*base, label.clone()),
            };
            let h = explicit_step.unwrap_or_else(|| {
                let scale = base.abs();
                if scale > 0.0 {
                    1e-4 * scale
                } else {
                    1e-5
                }
            });
            let jp = eval_obj_scalar(target_item, base + h)?;
            let jm = eval_obj_scalar(target_item, base - h)?;
            let fd = (jp - jm) / (2.0 * h);
            let adj = report.flat_gradient[idx];
            let abs_err = (adj - fd).abs();
            let rel_err = abs_err / adj.abs().max(fd.abs()).max(1e-12);
            max_rel_err = max_rel_err.max(rel_err);
            entries.push(json!({
                "index": idx,
                "param": label,
                "step": h,
                "adjoint": adj,
                "fd": fd,
                "abs_err": abs_err,
                "rel_err": rel_err,
            }));
        }
        Some(json!({
            "step": explicit_step,
            "max_rel_err": max_rel_err,
            "entries": entries,
        }))
    } else {
        None
    };

    let mut out = json!({
        "physics": target,
        "objective": report.objective,
        "gradients": report.gradients,
        "flat_gradient": report.flat_gradient,
        "param_names": report.param_names,
        "n_design_vars": report.flat_gradient.len(),
        "aux_scalars": report.aux_scalars,
        "volume_fractions": report.volume_fractions,
        "seconds": t0.elapsed().as_secs_f64(),
        "log": report.log,
    });
    if include_densities && !report.projected_densities.is_empty() {
        out["projected_densities"] = json!(report.projected_densities);
        if let Some(flat_d) = flatten_projected_densities(&report.projected_densities) {
            out["densities"] = json!(flat_d);
        }
    }
    if let Some(fd) = fd_json {
        out["fd_check"] = fd;
    }
    Ok(out)
}

/// Core gradient optimization runnable identically in-process on `JobRunner` or inside a worker.
pub(crate) fn run_optimize_core(
    engine: &mut Engine,
    args: &Value,
    progress: &Arc<Progress>,
    cancel: &Arc<AtomicBool>,
) -> Result<OptimizeOutcome, Error> {
    let t0 = Instant::now();
    check_cancelled(progress, cancel)?;
    let target = engine.resolve_target_physics(args)?;
    engine.project.check(&engine.registry)?;

    let (objective, mut params) = parse_objective_and_params(args)?;
    objective.validate(&params)?;
    let (opt_spec, explicit_ftol) = parse_optimize_spec(args)?;

    let _installed = femcore::progress::install(progress);
    let _opt_stage = femcore::progress::stage(format!("optimizing {target} ({})", opt_spec.algorithm));

    let remesh = args.get("remesh").and_then(Value::as_bool).unwrap_or(false);
    let apply_project = args.get("apply").and_then(Value::as_bool).unwrap_or(true);
    let step_rel = args.get("shape_step_rel").and_then(Value::as_f64);

    let has_topology = params.iter().any(|p| matches!(p, DesignParam::TopologyDensity { .. }));
    if has_topology && remesh {
        return Err(Error::invalid(
            "`remesh: true` cannot be combined with `topology_density` parameters (cellwise densities require a fixed mesh)",
        ));
    }

    let registry = engine.registry.clone();
    let p_phys = physics_for(&registry, &target)?;
    let base_model = engine.ensure_physics_model(&target)?;
    let library = engine.library()?;
    let (done, chain_models) = engine.upstream_done_for(&target, &library, progress)?;
    let base_spec_raw = engine
        .project
        .spec(&target)
        .ok_or_else(|| Error::invalid(format!("the project has no problem for '{target}'")))?;
    let mut base_spec = crate::project::resolve_spec_param_exprs(&engine.project.geometry, base_spec_raw)?;

    // Build parameter slots, initial vector `x0`, box bounds `[xmin, xmax]`, cached Helmholtz filters,
    // and base harmonic shape velocities.
    let mixed0 = base_model.mixed_mesh();
    let mut slots: Vec<ParamSlot> = Vec::with_capacity(params.len());
    let mut x0: Vec<f64> = Vec::new();
    let mut xmin: Vec<f64> = Vec::new();
    let mut xmax: Vec<f64> = Vec::new();
    let mut base_velocities: BTreeMap<String, ShapeVelocityField> = BTreeMap::new();
    let mut topology_filters: BTreeMap<usize, Arc<HelmholtzFilter>> = BTreeMap::new();
    #[cfg_attr(not(feature = "ems"), allow(unused_mut))]
    let mut base_eme_lengths: Vec<f64> = Vec::new();
    #[cfg(feature = "ems")]
    let mut cached_eme_data: Option<nyx_ems::EmeData> = None;
    #[cfg(feature = "ems")]
    let pure_eme_lengths =
        !params.is_empty() && params.iter().all(|p| matches!(p, DesignParam::EmeSegmentLength { .. }));
    if params.iter().any(|p| matches!(p, DesignParam::EmeSegmentLength { .. })) {
        #[cfg(not(feature = "ems"))]
        return Err(Error::Unsupported(
            "eme_segment_length requires nyx-engine built with the `ems` physics feature".into(),
        ));
        #[cfg(feature = "ems")]
        {
            if target != "ems" {
                return Err(Error::invalid(format!(
                    "eme_segment_length applies only to physics 'ems' (study 'eme'), not '{target}'"
                )));
            }
            let mut ctx0 = crate::solve::build_solve_ctx(
                &registry,
                &base_model,
                p_phys,
                &base_spec,
                &library,
                progress,
                &done,
                &chain_models,
            )?;
            base_eme_lengths = nyx_ems::eme_nominal_segment_lengths(base_model.mesh(), &base_spec, &ctx0)?;
            if pure_eme_lengths {
                let solved0 = p_phys.solve_prepared(base_model.prepared(), &base_spec, &mut ctx0)?;
                if let Some(edata) = nyx_ems::EmeData::of(&solved0) {
                    base_eme_lengths = edata.segment_lengths();
                    cached_eme_data = Some(edata);
                }
            }
        }
    }

    for (idx, param) in params.iter().enumerate() {
        match param {
            DesignParam::ParamVar { name, min, max } => {
                let val0 = base_model
                    .evaluated()
                    .scene()
                    .env
                    .get(name)
                    .ok_or_else(|| Error::invalid(format!("geometry parameter '{name}' does not exist")))?;
                let vel = compute_shape_velocity(
                    &engine.project.geometry,
                    base_model.evaluated(),
                    base_model.mesh(),
                    name,
                    step_rel,
                )
                .map_err(Error::invalid)?;
                base_velocities.insert(name.clone(), vel);
                let span = val0.abs().max(base_model.evaluated().bounds().diagonal()).max(1e-6);
                let lo = min.unwrap_or(val0 - 0.5 * span);
                let hi = max.unwrap_or(val0 + 0.5 * span);
                let start = val0.clamp(lo, hi);
                let offset = x0.len();
                x0.push(start);
                xmin.push(lo);
                xmax.push(hi);
                slots.push(ParamSlot::ParamVar { name: name.clone(), offset, base_val: val0, min: *min, max: *max });
            }
            DesignParam::MaterialScalar { region, property, min, max } => {
                let val0 =
                    read_and_promote_material_scalar(p_phys, &mut base_spec, &base_model, &library, region, property)?;
                let span = val0.abs().max(1.0);
                let lo = min.unwrap_or((val0 - 0.9 * span).max(-1e12));
                let hi = max.unwrap_or(val0 + 10.0 * span);
                let start = val0.clamp(lo, hi);
                let offset = x0.len();
                x0.push(start);
                xmin.push(lo);
                xmax.push(hi);
                slots.push(ParamSlot::MaterialScalar {
                    region: region.clone(),
                    property: property.clone(),
                    offset,
                    min: *min,
                    max: *max,
                });
            }
            DesignParam::EmeSegmentLength { segment, min, max } => {
                let val0 = *base_eme_lengths.get(*segment).ok_or_else(|| {
                    Error::invalid(format!(
                        "eme_segment_length segment {segment} out of range (cascade has {} segment(s))",
                        base_eme_lengths.len()
                    ))
                })?;
                let lo = min.unwrap_or((0.01 * val0).max(1e-12)).max(1e-12);
                let hi = max.unwrap_or((20.0 * val0).max(lo + 1e-6));
                let start = val0.clamp(lo, hi);
                let offset = x0.len();
                x0.push(start);
                xmin.push(lo);
                xmax.push(hi);
                slots.push(ParamSlot::EmeSegmentLength { segment: *segment, offset, min: *min, max: *max });
            }
            DesignParam::TopologyDensity { domain, filter_radius, initial_density, densities, .. } => {
                let dom_labels = base_model.domains(domain)?;
                if dom_labels.is_empty() {
                    return Err(Error::invalid(format!(
                        "TopologyDensity domain '{domain}' resolved to zero mesh domains"
                    )));
                }
                let filter = Arc::new(
                    HelmholtzFilter::new_mixed(&mixed0, *filter_radius, Some(&dom_labels))
                        .map_err(Error::from_kernel)?,
                );
                let nc = filter.n_design_cells();
                let default_d0 = initial_density.unwrap_or_else(|| {
                    opt_spec
                        .constraints
                        .iter()
                        .find_map(|c| match c {
                            ConstraintSpec::VolumeFraction { param_index, max_fraction, .. } if *param_index == idx => {
                                Some(max_fraction.clamp(0.01, 0.99))
                            }
                            _ => None,
                        })
                        .unwrap_or(0.5)
                });
                let init_vec = if densities.is_empty() {
                    vec![default_d0.clamp(0.0, 1.0); nc]
                } else if densities.len() == nc {
                    densities.iter().map(|&d| d.clamp(0.0, 1.0)).collect()
                } else {
                    return Err(Error::invalid(format!(
                        "TopologyDensity densities length ({}) does not match design cell count ({nc}) in '{domain}'",
                        densities.len()
                    )));
                };
                let offset = x0.len();
                x0.extend_from_slice(&init_vec);
                xmin.extend(std::iter::repeat_n(0.0, nc));
                xmax.extend(std::iter::repeat_n(1.0, nc));
                let cell_vols: Vec<f64> =
                    filter.design_cells().iter().map(|&ci| cell_measure_mixed(&mixed0, ci)).collect();
                topology_filters.insert(idx, filter.clone());
                slots.push(ParamSlot::Topology {
                    param_idx: idx,
                    domain: domain.clone(),
                    offset,
                    len: nc,
                    filter,
                    cell_vols,
                });
            }
        }
    }

    let n_vars = x0.len();
    if n_vars == 0 {
        return Err(Error::invalid("optimize_run resolved zero scalar or cell design variables"));
    }

    let sense_sign = match opt_spec.sense {
        OptimizeSense::Minimize => 1.0,
        OptimizeSense::Maximize => -1.0,
    };

    let stages: Vec<ContinuationStage> = if opt_spec.continuation_schedule.is_empty() {
        let b0 = params
            .iter()
            .find_map(|p| match p {
                DesignParam::TopologyDensity { beta, .. } => Some(*beta),
                _ => None,
            })
            .unwrap_or(1.0);
        vec![ContinuationStage { beta: b0, max_iters: opt_spec.max_iters }]
    } else {
        opt_spec.continuation_schedule.clone()
    };

    let base_geometry = engine.project.geometry.clone();
    let base_plc_assets = engine.project.plc_assets.clone();
    let base_mesh_settings = engine.project.mesh_for(&target).clone();
    let mesher = engine.mesher.clone();

    // Shared mutable state across optimizer callback invocations.
    let mut tracked_modes: Option<TrackedModeBasis> = None;
    let mut last_good_report: Option<(Vec<f64>, Vec<DesignParam>, SensitivityReport)> = None;
    let mut eval_error: Option<Error> = None;
    let mut total_evals: usize = 0;

    // Evaluates `(physical_report)` at candidate `x_cand` for current `params_stage`.
    let mut evaluate_candidate = |x_cand: &[f64], params_stage: &[DesignParam]| -> Result<SensitivityReport, Error> {
        check_cancelled(progress, cancel)?;
        if let Some((ref x_prev, ref p_prev, ref rep_prev)) = last_good_report {
            if x_prev == x_cand && p_prev == params_stage {
                return Ok(rep_prev.clone());
            }
        }
        total_evals += 1;
        if x_cand.iter().any(|v| !v.is_finite()) {
            return Err(Error::NonFinite("optimizer proposed non-finite design coordinates".into()));
        }
        // Check explicit box bounds for unconstrained line-search trial steps (`lbfgs` / `ncg`).
        for slot in &slots {
            match slot {
                ParamSlot::ParamVar { offset, min, max, .. }
                | ParamSlot::MaterialScalar { offset, min, max, .. }
                | ParamSlot::EmeSegmentLength { offset, min, max, .. } => {
                    let v = x_cand[*offset];
                    if matches!(slot, ParamSlot::EmeSegmentLength { .. }) && v <= 0.0 {
                        return Err(Error::invalid("trial EME segment length must be positive"));
                    }
                    if let Some(lo) = min {
                        if v < *lo - 1e-15 {
                            return Err(Error::invalid("trial step below min bound"));
                        }
                    }
                    if let Some(hi) = max {
                        if v > *hi + 1e-15 {
                            return Err(Error::invalid("trial step above max bound"));
                        }
                    }
                }
                ParamSlot::Topology { offset, len, .. } => {
                    for &v in &x_cand[*offset..*offset + *len] {
                        if !(-1e-12..=1.0 + 1e-12).contains(&v) {
                            return Err(Error::invalid("trial density outside [0, 1]"));
                        }
                    }
                }
            }
        }

        let mut spec_cand = base_spec.clone();
        let mut params_cand = params_stage.to_vec();
        let mut eme_overrides: Vec<(usize, f64)> = Vec::new();
        for slot in &slots {
            match slot {
                ParamSlot::ParamVar { .. } => {}
                ParamSlot::MaterialScalar { region, property, offset, .. } => {
                    set_spec_material_scalar(&mut spec_cand, region, property, x_cand[*offset]);
                }
                ParamSlot::EmeSegmentLength { segment, offset, .. } => {
                    eme_overrides.push((*segment, x_cand[*offset]));
                }
                ParamSlot::Topology { param_idx, offset, len, .. } => {
                    if let DesignParam::TopologyDensity { densities, .. } = &mut params_cand[*param_idx] {
                        *densities = x_cand[*offset..*offset + *len].iter().map(|&d| d.clamp(0.0, 1.0)).collect();
                    }
                }
            }
        }

        #[cfg(feature = "ems")]
        if let Some(ref edata) = cached_eme_data {
            let mut cand_lengths = base_eme_lengths.clone();
            for &(seg, val) in &eme_overrides {
                if let Some(slot_l) = cand_lengths.get_mut(seg) {
                    *slot_l = val;
                }
            }
            let rep = eval_composite_with(&objective, &mut |leaf| {
                nyx_ems::evaluate_eme_length_sensitivity_from_data(edata, leaf, &params_cand, Some(&cand_lengths))
            })?;
            rep.check_finite()?;
            last_good_report = Some((x_cand.to_vec(), params_stage.to_vec(), rep.clone()));
            return Ok(rep);
        }

        // Build candidate mesh + shape velocities (`remesh: false` borrows `base_model.mesh()` when no shape parameter moved).
        type CandGeom = (Option<nyx_physics::Mesh>, Option<Arc<MeshedModel>>, BTreeMap<String, ShapeVelocityField>);
        let (cand_mesh_owned, cand_model_opt, shape_vels): CandGeom = if remesh {
            let mut geom_cand = base_geometry.clone();
            for slot in &slots {
                if let ParamSlot::ParamVar { name, offset, .. } = slot {
                    geometry::set_param(&mut geom_cand, name, &json!(x_cand[*offset]))?;
                }
            }
            let mut m = if base_plc_assets.is_empty() {
                mesher.mesh(&geom_cand, &base_mesh_settings, None)?
            } else {
                mesher.mesh_with_assets(&geom_cand, &base_plc_assets, &base_mesh_settings, None)?
            };
            if let Some(active) = &base_mesh_settings.active_domains {
                m = m.restrict_to_active(active)?;
            }
            let mut vels = BTreeMap::new();
            for slot in &slots {
                if let ParamSlot::ParamVar { name, .. } = slot {
                    let v = compute_shape_velocity(&geom_cand, m.evaluated(), m.mesh(), name, step_rel)
                        .map_err(Error::invalid)?;
                    vels.insert(name.clone(), v);
                }
            }
            let mesh_clone = (**m.mesh()).clone();
            (Some(mesh_clone), Some(Arc::new(m)), vels)
        } else {
            let any_shape_moved = slots.iter().any(|slot| match slot {
                ParamSlot::ParamVar { offset, base_val, .. } => (x_cand[*offset] - *base_val).abs() > 0.0,
                _ => false,
            });
            if !any_shape_moved || base_velocities.is_empty() {
                (None, None, base_velocities.clone())
            } else {
                let mut cur_mesh = (**base_model.mesh()).clone();
                for slot in &slots {
                    if let ParamSlot::ParamVar { name, offset, base_val, .. } = slot {
                        let delta = x_cand[*offset] - *base_val;
                        if delta.abs() > 0.0 {
                            if let Some(vel) = base_velocities.get(name) {
                                cur_mesh = displace_mesh(&cur_mesh, delta, vel).map_err(Error::invalid)?;
                            }
                        }
                    }
                }
                // Guard against element inversion during aggressive line-search trial steps.
                let mixed = cur_mesh.discretise_mixed().map_err(Error::Invalid)?;
                mixed
                    .check()
                    .map_err(|e| Error::invalid(format!("trial step inverted or collapsed a mesh element: {e}")))?;
                if (0..mixed.n_cells()).any(|c| {
                    let m = cell_measure_mixed(&mixed, c);
                    !m.is_finite() || m <= 1e-30
                }) {
                    return Err(Error::invalid("trial step inverted or collapsed a mesh element"));
                }
                (Some(cur_mesh), None, base_velocities.clone())
            }
        };
        let cand_mesh_ref: &nyx_physics::Mesh = cand_mesh_owned.as_ref().unwrap_or_else(|| base_model.mesh().as_ref());

        let resolver_model: &MeshedModel = match &cand_model_opt {
            Some(m) => m.as_ref(),
            None => base_model.as_ref(),
        };
        let rep = eval_composite_with(&objective, &mut |leaf| {
            let mut ctx = crate::solve::build_solve_ctx(
                &registry,
                resolver_model,
                p_phys,
                &spec_cand,
                &library,
                progress,
                &done,
                &chain_models,
            )?;
            #[cfg(feature = "ems")]
            if !eme_overrides.is_empty() {
                nyx_ems::eme_set_spec_segment_lengths(&mut spec_cand, &ctx, &base_eme_lengths, &eme_overrides)?;
            }
            #[cfg(not(feature = "ems"))]
            let _ = (&base_eme_lengths, &eme_overrides);

            let mut req = SensitivityRequest::new(leaf.clone(), params_cand.clone());
            req.shape_velocities = shape_vels.clone();
            req.topology_filters = topology_filters.clone();
            req.reference_modes = tracked_modes.clone();

            p_phys.sensitivity(cand_mesh_ref, &spec_cand, &mut ctx, &req)
        })?;
        rep.check_finite()?;
        if rep.flat_gradient.len() != n_vars {
            return Err(Error::Solver(format!(
                "sensitivity flat_gradient length ({}) != optimizer vector length ({n_vars})",
                rep.flat_gradient.len()
            )));
        }
        if rep.mode_basis.is_some() {
            tracked_modes = rep.mode_basis.clone();
        }
        last_good_report = Some((x_cand.to_vec(), params_stage.to_vec(), rep.clone()));
        Ok(rep)
    };

    let mut x_cur = x0.clone();
    let mut initial_objective: Option<f64> = None;
    let mut cumulative_history: Vec<f64> = Vec::new();
    let mut stage_summaries: Vec<Value> = Vec::new();
    let mut total_iters: usize = 0;
    let mut final_reason = StopReason::MaxIterations;

    for (stage_idx, stage) in stages.iter().enumerate() {
        for p in &mut params {
            if let DesignParam::TopologyDensity { beta, .. } = p {
                *beta = stage.beta;
            }
        }
        let params_stage = params.clone();

        match opt_spec.algorithm.as_str() {
            "lbfgs" | "ncg" => {
                let min_opts = MinOptions {
                    gtol: opt_spec.gtol,
                    ftol: opt_spec.ftol,
                    max_it: stage.max_iters,
                    memory: 10,
                    c1: 1e-4,
                    c2: if opt_spec.algorithm == "ncg" { 0.2 } else { 0.9 },
                };
                // Scale EmeSegmentLength variables by their initial magnitude so L-BFGS / NCG initial step d0 = -g
                // is O(1) in dimensionless length units while keeping all other parameter kinds at unit scale (1.0).
                let mut var_scales = vec![1.0_f64; n_vars];
                for slot in &slots {
                    if let ParamSlot::EmeSegmentLength { offset, .. } = slot {
                        var_scales[*offset] = x0[*offset].abs().max(1e-9);
                    }
                }
                let u_cur: Vec<f64> = x_cur.iter().zip(&var_scales).map(|(&x, &s)| x / s).collect();
                let mut x_buf = vec![0.0_f64; n_vars];
                let mut first_eval_in_stage = true;
                let mut fg = |u_try: &[f64], g_out: &mut [f64]| -> f64 {
                    for k in 0..n_vars {
                        x_buf[k] = u_try[k] * var_scales[k];
                    }
                    match evaluate_candidate(&x_buf, &params_stage) {
                        Ok(rep) => {
                            if initial_objective.is_none() {
                                initial_objective = Some(rep.objective);
                            }
                            first_eval_in_stage = false;
                            for (k, (&gk, &xk)) in rep.flat_gradient.iter().zip(&x_buf).enumerate() {
                                let mut sg = sense_sign * gk * var_scales[k];
                                // Project active box bounds so projected gradient norm vanishes cleanly at bounds.
                                if (xk <= xmin[k] + 1e-14 * var_scales[k] && sg > 0.0)
                                    || (xk >= xmax[k] - 1e-14 * var_scales[k] && sg < 0.0)
                                {
                                    sg = 0.0;
                                }
                                g_out[k] = sg;
                            }
                            sense_sign * rep.objective
                        }
                        Err(e) => {
                            if matches!(e, Error::Cancelled) || first_eval_in_stage {
                                eval_error = Some(e);
                            }
                            g_out.fill(0.0);
                            f64::INFINITY
                        }
                    }
                };
                let res = if opt_spec.algorithm == "lbfgs" {
                    lbfgs_cancellable(&mut fg, &u_cur, &min_opts, cancel)
                } else {
                    nonlinear_cg_cancellable(&mut fg, &u_cur, &min_opts, cancel)
                };
                if let Some(err) = eval_error.take() {
                    return Err(err);
                }
                if check_cancelled(progress, cancel).is_err() {
                    return Err(Error::Cancelled);
                }
                x_cur = res.x.iter().zip(&var_scales).map(|(&u, &s)| u * s).collect();
                total_iters += res.iterations;
                final_reason = res.reason;
                let phys_hist: Vec<f64> = res.history.iter().map(|&v| sense_sign * v).collect();
                if stage_idx == 0 {
                    cumulative_history.extend_from_slice(&phys_hist);
                } else if phys_hist.len() > 1 {
                    cumulative_history.extend_from_slice(&phys_hist[1..]);
                } else {
                    cumulative_history.extend_from_slice(&phys_hist);
                }
                stage_summaries.push(json!({
                    "stage": stage_idx,
                    "beta": stage.beta,
                    "iterations": res.iterations,
                    "evaluations": res.evaluations,
                    "objective": sense_sign * res.f,
                    "grad_norm": res.grad_norm,
                    "stop_reason": stop_reason_name(res.reason),
                }));
            }
            "mma" => {
                let n_mma_constraints: usize = opt_spec
                    .constraints
                    .iter()
                    .map(|c| match c {
                        ConstraintSpec::VolumeFraction { min_fraction: Some(_), .. } => 2,
                        ConstraintSpec::VolumeFraction { min_fraction: None, .. } => 1,
                    })
                    .sum();
                let mut mma_opts = MmaOptions::new(xmin.clone(), xmax.clone());
                mma_opts.move_limit = opt_spec.move_limit;
                mma_opts.max_it = stage.max_iters;
                mma_opts.xtol = opt_spec.xtol;
                let ftol_eff = if explicit_ftol { opt_spec.ftol } else { 1e-6 };
                let mma_cancel = AtomicBool::new(cancel.load(Ordering::Acquire));
                let mut first_eval_in_stage = true;
                // Normalize `(f0, g0)` by initial L1 gradient norm so `sum |g0_scaled| == 1 == sum |gc|`
                // across arbitrary SI units (aF..GHz..MJ), keeping dual multipliers well inside `[0, penalty]`.
                let mut stage_obj_scale: Option<f64> = None;
                let mut prev_x: Option<Vec<f64>> = None;
                let mut prev_obj: Option<f64> = None;
                let mut stage_iter: usize = 0;
                let mut ftol_streak: usize = 0;
                let mut max_step_last: f64 = f64::NAN;
                let mut rel_obj_last: f64 = f64::NAN;
                let mut custom_stop_reason: Option<StopReason> = None;
                let mut mma_cb = |x_try: &[f64]| -> MmaEval {
                    if cancel.load(Ordering::Acquire) {
                        mma_cancel.store(true, Ordering::Release);
                    }
                    match evaluate_candidate(x_try, &params_stage) {
                        Ok(rep) => {
                            if initial_objective.is_none() {
                                initial_objective = Some(rep.objective);
                            }
                            let scale = *stage_obj_scale.get_or_insert_with(|| {
                                let g_l1: f64 = rep.flat_gradient.iter().map(|g| g.abs()).sum();
                                if g_l1 > 1e-30 {
                                    g_l1
                                } else {
                                    rep.objective.abs().max(1.0)
                                }
                            });
                            let inv_scale = 1.0 / scale;
                            first_eval_in_stage = false;
                            let g0: Vec<f64> = rep.flat_gradient.iter().map(|&g| sense_sign * g * inv_scale).collect();
                            let mut c_vals = Vec::new();
                            let mut gc_vecs = Vec::new();
                            for con in &opt_spec.constraints {
                                match con {
                                    ConstraintSpec::VolumeFraction { param_index, max_fraction, min_fraction } => {
                                        let vf = rep.volume_fractions.get(param_index).copied().unwrap_or(0.0);
                                        let mut full_g = vec![0.0; n_vars];
                                        if let (
                                                Some(ParamSlot::Topology { offset, len, .. }),
                                                Some(sub_g),
                                            ) = (
                                                slots.iter().find(|s| matches!(s, ParamSlot::Topology { param_idx, .. } if *param_idx == *param_index)),
                                                rep.volume_fraction_gradients.get(param_index),
                                            ) {
                                                if sub_g.len() == *len {
                                                    full_g[*offset..*offset + *len].copy_from_slice(sub_g);
                                                }
                                            }
                                        c_vals.push(vf - *max_fraction);
                                        gc_vecs.push(full_g.clone());
                                        if let Some(lo) = min_fraction {
                                            c_vals.push(*lo - vf);
                                            gc_vecs.push(full_g.into_iter().map(|v| -v).collect());
                                        }
                                    }
                                }
                            }
                            let max_viol = c_vals.iter().copied().fold(0.0_f64, f64::max);
                            if let (Some(px), Some(pobj)) = (&prev_x, prev_obj) {
                                stage_iter += 1;
                                let max_dx =
                                    x_try.iter().zip(px.iter()).map(|(a, b)| (a - b).abs()).fold(0.0_f64, f64::max);
                                let rel_df =
                                    (rep.objective - pobj).abs() / rep.objective.abs().max(pobj.abs()).max(1e-30);
                                max_step_last = max_dx;
                                rel_obj_last = rel_df;
                                femcore::progress::note(format!(
                                    "stage {stage_idx} iter {stage_iter}: obj={:.6e}, rel_df={:.2e}, max_dx={:.2e}, max_viol={:.2e}",
                                    rep.objective, rel_df, max_dx, max_viol
                                ));
                                if stage_iter >= 3 && max_viol <= 1e-4 {
                                    if ftol_eff > 0.0 && rel_df <= ftol_eff {
                                        ftol_streak += 1;
                                    } else {
                                        ftol_streak = 0;
                                    }
                                    if ftol_streak >= 3 && max_dx > mma_opts.xtol {
                                        custom_stop_reason = Some(StopReason::FunctionTolerance);
                                        mma_cancel.store(true, Ordering::Release);
                                    }
                                } else {
                                    ftol_streak = 0;
                                }
                            } else {
                                femcore::progress::note(format!(
                                    "stage {stage_idx} init (beta={}): obj={:.6e}, max_viol={:.2e}",
                                    stage.beta, rep.objective, max_viol
                                ));
                            }
                            prev_x = Some(x_try.to_vec());
                            prev_obj = Some(rep.objective);
                            MmaEval { f0: sense_sign * rep.objective * inv_scale, g0, c: c_vals, gc: gc_vecs }
                        }
                        Err(e) => {
                            if matches!(e, Error::Cancelled) {
                                mma_cancel.store(true, Ordering::Release);
                            }
                            if matches!(e, Error::Cancelled) || first_eval_in_stage {
                                eval_error = Some(e);
                            }
                            MmaEval {
                                f0: 1e30,
                                g0: vec![0.0; n_vars],
                                c: vec![0.0; n_mma_constraints],
                                gc: vec![vec![0.0; n_vars]; n_mma_constraints],
                            }
                        }
                    }
                };
                let res = mma_cancellable(&mut mma_cb, &x_cur, &mma_opts, &mma_cancel);
                if let Some(err) = eval_error.take() {
                    return Err(err);
                }
                if check_cancelled(progress, cancel).is_err() {
                    return Err(Error::Cancelled);
                }
                let s_out = stage_obj_scale.unwrap_or(1.0);
                let stage_reason = custom_stop_reason.unwrap_or(res.reason);
                x_cur = res.x;
                total_iters += res.iterations;
                final_reason = stage_reason;
                let phys_hist: Vec<f64> = res.history.iter().map(|&v| sense_sign * s_out * v).collect();
                if stage_idx == 0 {
                    cumulative_history.extend_from_slice(&phys_hist);
                } else if phys_hist.len() > 1 {
                    cumulative_history.extend_from_slice(&phys_hist[1..]);
                } else {
                    cumulative_history.extend_from_slice(&phys_hist);
                }
                stage_summaries.push(json!({
                    "stage": stage_idx,
                    "beta": stage.beta,
                    "iterations": res.iterations,
                    "objective": sense_sign * s_out * res.f0,
                    "constraints": res.constraints,
                    "max_step": max_step_last.is_finite().then_some(max_step_last),
                    "rel_obj_change": rel_obj_last.is_finite().then_some(rel_obj_last),
                    "stop_reason": stop_reason_name(stage_reason),
                }));
            }
            other => {
                return Err(Error::invalid(format!("unsupported algorithm '{other}'")));
            }
        }
    }

    // Ensure we have the exact sensitivity report at the final `x_cur` (cached hit if `x_cur` was last evaluated).
    let mut final_report = evaluate_candidate(&x_cur, &params)?;
    drop(evaluate_candidate);
    let init_obj = initial_objective.unwrap_or(final_report.objective);
    let compliance_val = final_report.aux_scalars.get("compliance").copied().or_else(|| {
        matches!(objective, CompositeObjective::Leaf(SensitivityObjective::Compliance { target: None }))
            .then_some(final_report.objective)
    });

    // Build final parameter summary map and optionally apply optimal scalar/CAD parameters to `self.project`.
    let mut final_params_map = serde_json::Map::new();
    let mut updated_spec = base_spec.clone();
    let mut has_spec_slots = false;
    let mut final_eme_overrides: Vec<(usize, f64)> = Vec::new();
    let mut primary_topology_metrics: Option<(TopologyMetrics, f64)> = None;
    for slot in &slots {
        match slot {
            ParamSlot::ParamVar { name, offset, .. } => {
                let v = x_cur[*offset];
                final_params_map.insert(name.clone(), json!(v));
                if apply_project {
                    geometry::set_param(&mut engine.project.geometry, name, &json!(v))?;
                }
            }
            ParamSlot::MaterialScalar { region, property, offset, .. } => {
                let v = x_cur[*offset];
                final_params_map.insert(format!("{region}.{property}"), json!(v));
                set_spec_material_scalar(&mut updated_spec, region, property, v);
                has_spec_slots = true;
            }
            ParamSlot::EmeSegmentLength { segment, offset, .. } => {
                let v = x_cur[*offset];
                final_params_map.insert(format!("eme_length[{segment}]"), json!(v));
                final_eme_overrides.push((*segment, v));
                has_spec_slots = true;
            }
            ParamSlot::Topology { param_idx, domain, offset, len, cell_vols, .. } => {
                let vf = final_report.volume_fractions.get(param_idx).copied().unwrap_or(0.0);
                let raw_slice = &x_cur[*offset..*offset + *len];
                let metrics = compute_topology_metrics(
                    raw_slice,
                    final_report.projected_densities.get(param_idx).map(Vec::as_slice),
                    cell_vols,
                    vf,
                );
                if primary_topology_metrics.is_none() {
                    primary_topology_metrics = Some((metrics, vf));
                }
                final_report.aux_scalars.entry("raw_greyness".into()).or_insert(metrics.raw_greyness);
                final_report.aux_scalars.entry("physical_greyness".into()).or_insert(metrics.physical_greyness);
                final_report
                    .aux_scalars
                    .entry("vf_normalized_greyness".into())
                    .or_insert(metrics.vf_normalized_greyness);
                final_report.aux_scalars.entry("volume_fraction".into()).or_insert(vf);
                if let Some(c_val) = compliance_val.filter(|v| v.is_finite()) {
                    final_report.aux_scalars.entry("compliance_vf_normalized".into()).or_insert(c_val * vf);
                }
                let mut topo_json = json!({
                    "cells": len,
                    "volume_fraction": vf,
                    "greyness": metrics.physical_greyness,
                    "raw_greyness": metrics.raw_greyness,
                    "physical_greyness": metrics.physical_greyness,
                    "vf_normalized_greyness": metrics.vf_normalized_greyness,
                    "min_raw": raw_slice.iter().copied().fold(1.0f64, f64::min),
                    "max_raw": raw_slice.iter().copied().fold(0.0f64, f64::max),
                });
                if let Some(c_val) = compliance_val.filter(|v| v.is_finite()) {
                    topo_json["compliance_vf_normalized"] = json!(c_val * vf);
                }
                final_params_map.insert(format!("topology:{domain}"), topo_json);
            }
        }
    }
    #[cfg(feature = "ems")]
    if !final_eme_overrides.is_empty() {
        let ctx_tmp = crate::solve::build_solve_ctx(
            &engine.registry,
            &base_model,
            p_phys,
            &updated_spec,
            &library,
            progress,
            &done,
            &chain_models,
        )?;
        nyx_ems::eme_set_spec_segment_lengths(&mut updated_spec, &ctx_tmp, &base_eme_lengths, &final_eme_overrides)?;
    }
    #[cfg(not(feature = "ems"))]
    let _ = &final_eme_overrides;
    if apply_project && has_spec_slots {
        if let Some(sp) = engine.project.spec_mut(&target) {
            *sp = updated_spec.clone();
        }
    }

    // Run a final forward solve (attaching `"topology_density"` CellField when applicable);
    // `Engine::apply` records it in `nyx-store` and writes `checkpoint_path`.
    let mut final_result = None;
    let mut final_model_out = None;
    let final_mesh_own = engine.project.has_own_mesh(&target);
    if apply_project {
        let _stage_final = femcore::progress::stage("final forward solve");
        let final_model = if !has_topology && slots.iter().any(|s| matches!(s, ParamSlot::ParamVar { .. })) {
            engine.model = None;
            engine.ensure_physics_model(&target)?
        } else {
            base_model.clone()
        };
        let final_spec = engine.project.spec(&target).cloned().unwrap_or(updated_spec);
        let mut ctx_solve = crate::solve::build_solve_ctx(
            &engine.registry,
            &final_model,
            p_phys,
            &final_spec,
            &library,
            progress,
            &done,
            &chain_models,
        )?;
        if let Ok(mut solved) = p_phys.solve_prepared(final_model.prepared(), &final_spec, &mut ctx_solve) {
            crate::solve::name_domains(&mut solved, &final_model);
            solved.scalars.push(("opt_initial_objective".into(), Scalar::Num(init_obj)));
            solved.scalars.push(("opt_final_objective".into(), Scalar::Num(final_report.objective)));
            solved.scalars.push(("opt_iterations".into(), Scalar::Num(total_iters as f64)));
            if let Some((metrics, vf)) = primary_topology_metrics {
                solved.scalars.push(("opt_volume_fraction".into(), Scalar::Num(vf)));
                solved.scalars.push(("opt_raw_greyness".into(), Scalar::Num(metrics.raw_greyness)));
                solved.scalars.push(("opt_physical_greyness".into(), Scalar::Num(metrics.physical_greyness)));
                solved.scalars.push(("opt_vf_normalized_greyness".into(), Scalar::Num(metrics.vf_normalized_greyness)));
                if let Some(c_val) = compliance_val.filter(|v| v.is_finite()) {
                    solved.scalars.push(("opt_compliance_vf_normalized".into(), Scalar::Num(c_val * vf)));
                }
            }

            if has_topology {
                let mixed = final_model.mixed_mesh();
                let n_cells = mixed.n_cells();
                let nloc = mixed.max_lagrange_nloc(LagrangeSpace::Order1);
                let mut cell_rho = vec![0.0f64; n_cells];
                for slot in &slots {
                    if let ParamSlot::Topology { param_idx, filter, .. } = slot {
                        if let Some(rb) = final_report.projected_densities.get(param_idx) {
                            for (di, &ci) in filter.design_cells().iter().enumerate() {
                                if let Some(&val) = rb.get(di) {
                                    cell_rho[ci] = val;
                                }
                            }
                        }
                    }
                }
                let mut expanded = vec![0.0f64; n_cells * nloc];
                for (c, &r) in cell_rho.iter().enumerate() {
                    let cloc = lagrange_nloc(mixed.cell_type(c), LagrangeSpace::Order1);
                    for slot in &mut expanded[c * nloc..c * nloc + cloc] {
                        *slot = r;
                    }
                }
                let cf = CellField {
                    name: "topology_density".into(),
                    unit: "1".into(),
                    nloc,
                    re: expanded,
                    im: Vec::new(),
                    sample_order: None,
                };
                if solved.solutions.is_empty() {
                    solved.solutions.push(nyx_physics::Solution {
                        label: "optimized".into(),
                        cell_fields: vec![cf],
                        ..Default::default()
                    });
                } else {
                    for sol in &mut solved.solutions {
                        sol.cell_fields.retain(|f| f.name != "topology_density");
                        sol.cell_fields.push(cf.clone());
                    }
                }
            }
            final_result = Some(solved);
        }
        final_model_out = Some(final_model);
    }

    let converged = final_reason.is_converged()
        || (opt_spec.algorithm == "mma"
            && !cumulative_history.is_empty()
            && ((opt_spec.sense == OptimizeSense::Minimize && final_report.objective <= init_obj)
                || (opt_spec.sense == OptimizeSense::Maximize && final_report.objective >= init_obj)));

    let seconds = t0.elapsed().as_secs_f64();
    let mut reply = json!({
        "physics": target,
        "algorithm": opt_spec.algorithm,
        "sense": opt_spec.sense,
        "converged": converged,
        "stop_reason": stop_reason_name(final_reason),
        "iterations": total_iters,
        "evaluations": total_evals,
        "initial_objective": init_obj,
        "final_objective": final_report.objective,
        "history": cumulative_history,
        "stages": stage_summaries,
        "final_params": Value::Object(final_params_map),
        "aux_scalars": final_report.aux_scalars,
        "volume_fractions": final_report.volume_fractions,
        "seconds": seconds,
    });
    if !final_report.projected_densities.is_empty() {
        reply["projected_densities"] = json!(final_report.projected_densities);
        if let Some(flat_d) = flatten_projected_densities(&final_report.projected_densities) {
            reply["densities"] = json!(flat_d);
        }
    }

    Ok(OptimizeOutcome {
        reply,
        target,
        apply_project,
        updated_project: apply_project.then(|| engine.project.clone()),
        final_result,
        final_model: final_model_out,
        final_mesh_own,
        worker: None,
        algorithm: opt_spec.algorithm,
        total_iters,
        init_obj,
        final_obj: final_report.objective,
        seconds,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cooperative_cancel_aborts_sensitivity_and_optimize_cleanly() {
        let mut e = Engine::new();
        let mut call = |cmd: &str, args: Value| e.call(cmd, &args).unwrap();
        call("project_new", json!({ "title": "Cancel Opt Test", "dim": 2, "h": 0.25e-6 }));
        call("set_param", json!({ "name": "w", "value": 450e-9 }));
        call("add_rect", json!({ "name": "clad", "min": [-1.5e-6, -1.0e-6], "max": [1.5e-6, 1.0e-6] }));
        call("add_rect", json!({ "name": "core", "min": ["-w/2", 0.0], "max": ["w/2", 220e-9] }));
        call(
            "add_overlay",
            json!({ "regions": [{ "name": "sio2", "input": "clad" }, { "name": "si", "input": "core" }] }),
        );
        call(
            "add_physics",
            json!({ "physics": "ems", "study": "modes", "order": 1, "study_params": { "freq": 1.934e14, "n_modes": 1 } }),
        );
        call("set_material", json!({ "physics": "ems", "region": "sio2", "material": { "eps_r": 2.085 } }));
        call("set_material", json!({ "physics": "ems", "region": "si", "material": { "eps_r": 12.08 } }));

        e.request_cancel();
        let sens_err = e
            .call(
                "sensitivity_run",
                &json!({
                    "physics": "ems",
                    "objective": { "kind": "eigenvalue_re", "mode": 0 },
                    "params": [{ "kind": "param_var", "name": "w" }]
                }),
            )
            .unwrap_err();
        assert!(matches!(sens_err, Error::Cancelled), "expected Cancelled, got {sens_err:?}");

        let opt_err = e
            .call(
                "optimize_run",
                &json!({
                    "physics": "ems",
                    "objective": { "kind": "eigenvalue_re", "mode": 0 },
                    "params": [{ "kind": "param_var", "name": "w", "min": 350e-9, "max": 600e-9 }],
                    "max_iters": 5
                }),
            )
            .unwrap_err();
        assert!(matches!(opt_err, Error::Cancelled), "expected Cancelled, got {opt_err:?}");

        e.clear_cancel();
        assert!(!e.cancel_token().load(Ordering::Acquire));
    }
}
