// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Mesh convergence as an engine command: the same project is solved on a finer mesh (on a scratch engine, so the project, the mesh and the
//! results of the caller are untouched) and every number that identifies a solution is compared: the eigenvalues (effective indices,
//! frequencies), the values that order the solutions and the numeric scalars of the result. This replaces the `mesh_converge` check of the
//! old session tools for every physics (ADR 61).
//!
//! By default solutions are compared by index. When the order of the modes changes between the two meshes (the complex modes of an open
//! resonator do), `Matching::Nearest` pairs each mode with the nearest eigenvalue of the other mesh in the complex plane and compares the
//! pairs, and `Matching::Track` follows the one mode nearest a given value (ADR 80).

use crate::engine::Engine;
use crate::meshing::MeshedModel;
use crate::project::Project;
use crate::queue::Stages;
use femcore::progress::Progress;
use nyx_physics::{Error, Scalar, SolveResult};
use serde_json::{json, Value};
use std::path::PathBuf;
use std::sync::Arc;

const E_CHARGE: f64 = 1.602_176_634e-19;
const PLANCK_H: f64 = 6.626_070_15e-34;

mod extrapolate;
mod matching;
mod runner;

pub use extrapolate::{
    apply_extrapolated_capacitance, extrapolate_capacitance, extrapolated_capacitance, should_apply_extrapolated,
    spatial_error_estimate,
};
pub use matching::{
    decode_mode_scalar_meta, encode_mode_scalar_meta, mode_scalar_of, Matching, ModeScalarMeta, TrackFilter,
};
use runner::{build_order, check};

fn check_factor(factor: f64) -> Result<(), Error> {
    if !(factor.is_finite() && factor > 0.0 && factor != 1.0) {
        return Err(Error::invalid(
            "`factor` is the ratio of the comparison element size to the present one: positive and not 1 (0.6 refines, 1.5 coarsens)",
        ));
    }
    Ok(())
}

fn project_has_multi_pass_amr(p: &Project) -> bool {
    p.mesh.adapt_passes.is_some_and(|n| n > 1)
        || p.physics.iter().any(|s| {
            s.physics == "dfs"
                && s.study.kind == "electrostatic"
                && s.study.params.get("adapt_passes").and_then(Value::as_i64).unwrap_or(1) > 1
        })
}

fn force_single_adapt_pass(p: &mut Project) {
    if p.mesh.adapt_passes.is_some_and(|n| n > 1) {
        p.mesh.adapt_passes = Some(1);
    }
    for s in &mut p.physics {
        if s.physics == "dfs" && s.study.kind == "electrostatic" {
            if let Some(obj) = s.study.params.as_object_mut() {
                if obj.get("adapt_passes").and_then(Value::as_i64).unwrap_or(1) > 1 {
                    obj.insert("adapt_passes".into(), json!(1));
                }
            }
        }
    }
}

/// The project with its element size multiplied by `factor` (`< 1` refines, `> 1` coarsens), along with the chord limit,
/// wavelength rules, and sweep layer counts. Note `adapt_scale` is intentionally NOT multiplied by `factor` because the adaptive mesher
/// already applies `adapt_scale` onto `h`, `Op::Size`, and `wave_size` (multiplying `adapt_scale` too would refine by `factor^2`).
/// When `scale_sizes` is true (the default), non-suppressed `add_size` (`Op::Size`) features on the scratch copy also scale `h` and
/// `max_deviation` by `factor` and `min_layers` by `1 / factor`.
pub(crate) fn refined(p: &Project, factor: f64, scale_sizes: bool, sizing_order: Option<u8>) -> Project {
    use geom::expr::Expr;
    use geom::model::Op;

    let mut q = p.clone();
    force_single_adapt_pass(&mut q);
    q.mesh.h *= factor;
    if let Some(d) = q.mesh.max_dev.as_mut() {
        *d *= factor;
    }
    if q.mesh.physics_sizing {
        if let Some(ppw) = q.mesh.points_per_wavelength.as_mut() {
            *ppw /= factor;
        } else if let Some(ord) = sizing_order {
            let base_ppw = if ord >= 2 { 6.0 } else { 12.0 };
            q.mesh.points_per_wavelength = Some(base_ppw / factor);
        }
    } else if let Some(ppw) = q.mesh.points_per_wavelength.as_mut() {
        *ppw /= factor;
    }
    if let Some(gc) = q.mesh.gap_cells.as_mut() {
        *gc /= factor;
    }
    if let Some(layers) = q.mesh.sweep.as_mut() {
        for l in layers {
            l.n = ((l.n as f64) / factor).ceil().max(1.0) as usize;
        }
    }
    if scale_sizes {
        if let Some(dz) = q.mesh.dz_min.as_mut() {
            *dz *= factor;
        }
        for feat in &mut q.geometry.features {
            if feat.suppressed {
                continue;
            }
            if let Op::Size { h, max_deviation, min_layers, first_layer, .. } = &mut feat.op {
                if let Some(h) = h.as_mut() {
                    *h = match h {
                        Expr::Num(v) => Expr::Num(*v * factor),
                        Expr::Text(s) => Expr::Text(format!("({s}) * {factor:?}")),
                    };
                }
                if let Some(d) = max_deviation.as_mut() {
                    *d = match d {
                        Expr::Num(v) => Expr::Num(*v * factor),
                        Expr::Text(s) => Expr::Text(format!("({s}) * {factor:?}")),
                    };
                }
                if let Some(m) = min_layers.as_mut() {
                    *m = match m {
                        Expr::Num(v) => Expr::Num((*v / factor).ceil().max(1.0)),
                        Expr::Text(s) if factor < 1.0 => Expr::Text(format!("({s}) / {factor:?}")),
                        Expr::Text(s) => Expr::Text(format!("max(1, ({s}) / {factor:?})")),
                    };
                }
                if let Some(fl) = first_layer.as_mut() {
                    *fl = match fl {
                        Expr::Num(v) => Expr::Num(*v * factor),
                        Expr::Text(s) => Expr::Text(format!("({s}) * {factor:?}")),
                    };
                }
            } else if let Op::Pml { layers, .. } = &mut feat.op {
                *layers = match &*layers {
                    Expr::Num(v) if *v > 0.0 => Expr::Num((*v / factor).ceil().max(5.0)),
                    Expr::Num(v) => Expr::Num(*v),
                    Expr::Text(s) if s.trim().eq_ignore_ascii_case("auto") || s.trim().starts_with('-') => {
                        Expr::Text(s.clone())
                    }
                    Expr::Text(s) if factor < 1.0 => Expr::Text(format!("({s}) / {factor:?}")),
                    Expr::Text(s) => Expr::Text(format!("max(5, ({s}) / {factor:?})")),
                };
            }
        }
    }
    q
}

/// Every named number of a result, in a fixed order: `eigenvalue[i].re`, `eigenvalue[i].im`, `value[i]` and the numeric scalars.
pub(crate) fn numbers(r: &SolveResult) -> Vec<(String, f64)> {
    let mut out = vec![];
    for (i, s) in r.solutions.iter().enumerate() {
        if let Some(e) = s.eigenvalue {
            out.push((format!("eigenvalue[{i}].re"), e[0]));
            if e[1] != 0.0 {
                out.push((format!("eigenvalue[{i}].im"), e[1]));
            }
        }
        if let Some(v) = s.value {
            out.push((format!("value[{i}]"), v));
        }
    }
    for (name, s) in &r.scalars {
        if let Scalar::Num(x) = s {
            if x.is_finite() {
                out.push((format!("scalar {name}"), *x));
            }
        }
    }
    out
}

/// Everything a convergence check needs, owned, so that a front-end can run it on its own thread while the engine stays usable.
#[derive(Clone)]
pub struct ConvergenceJob {
    registry: nyx_physics::Registry,
    mesher: Arc<dyn crate::meshing::Mesher>,
    library: Arc<femcore::material::Library>,
    project: Project,
    /// the stage cache and the key under which the coarse solve may already be there (set by `Engine::start_convergence_with`)
    pub(crate) reuse: Option<(Arc<Stages>, String)>,
    /// what solves have cost on this machine: the cost of the finer mesh is looked up before it is solved
    history: Arc<crate::estimate::History>,
    /// cost caps, local size scaling, and Richardson extrapolation options (L3, FR-6, QFR-3)
    pub limits: Limits,
    /// optional worker executable (`Engine::set_worker`) for isolated sub-solves
    pub(crate) worker: Option<PathBuf>,
    /// whether isolated execution in worker processes is enabled by default (`Engine::isolate_default`)
    pub(crate) isolate_default: bool,
    /// whether isolation is locked (`Engine::isolate_locked`): refuses `isolate: false` / `force: true` and forbids fallback
    pub(crate) isolate_locked: bool,
    /// sandbox path roots propagated from the parent `Engine`
    pub(crate) path_roots: Vec<PathBuf>,
    /// whether this engine uses built-in registry/mesher so workers can reconstruct it
    pub(crate) isolable: bool,
    /// machine RAM probe used for admission checks (`estimate::admit`)
    pub(crate) memory_probe: crate::estimate::MemoryProbe,
    /// optional explicit solver RAM ceiling in bytes (`--memory MB`)
    pub(crate) memory_ceiling: Option<u64>,
    /// timeout when waiting for memory headroom during admission
    pub(crate) memory_wait_timeout: Option<f64>,
    /// cached algebraic residual of the present solve (used when present grid solve is reused)
    pub(crate) present_residual: Option<f64>,
}

/// What a convergence check may cost and how it refines and extrapolates: it is refused, before any solve, when the comparison mesh has more cells
/// than `max_cells` or when its solve is estimated to take longer than `max_seconds`. `scale_sizes` (default `true`) scales non-suppressed `add_size`
/// features proportionally on the scratch copy; `grids` selects 2-grid comparison (default) or 3-grid Roache GCI (`grids: 3`); `coarsen` or
/// `coarsen_factors` enables coarsening ladders relative to the present mesh; `extrapolate` optionally runs two-grid Richardson extrapolation
/// (`"richardson_log_spd"` or `"richardson_linear"`); `quantities` optionally restricts the verdict to matching row names.
#[derive(Clone, Debug, PartialEq)]
pub struct Limits {
    pub max_cells: Option<u64>,
    pub max_seconds: Option<f64>,
    pub scale_sizes: bool,
    pub extrapolate: Option<String>,
    pub extrapolate_order: Option<f64>,
    pub apply_extrapolated: bool,
    pub quantities: Option<Vec<String>>,
    pub grids: usize,
    pub coarsen: bool,
    pub coarsen_factors: Option<Vec<f64>>,
    pub slice_multipliers: Option<Vec<usize>>,
    pub force: bool,
    pub isolate: Option<bool>,
}

impl Default for Limits {
    fn default() -> Self {
        Limits {
            max_cells: None,
            max_seconds: None,
            scale_sizes: true,
            extrapolate: None,
            extrapolate_order: None,
            apply_extrapolated: false,
            quantities: None,
            grids: 2,
            coarsen: false,
            coarsen_factors: None,
            slice_multipliers: None,
            force: false,
            isolate: None,
        }
    }
}

impl Limits {
    /// Validates `Limits` invariants whether parsed from JSON or constructed in Rust.
    pub fn validate(&self) -> Result<(), Error> {
        if !matches!(self.grids, 2 | 3) {
            return Err(Error::invalid("`grids` must be 2 or 3"));
        }
        if let Some(cf) = &self.coarsen_factors {
            let expected = self.grids - 1;
            if cf.len() != expected {
                return Err(Error::invalid(format!(
                    "`coarsen_factors` must contain {expected} multiplier(s) (> 1.0) for `grids = {}`",
                    self.grids
                )));
            }
            if cf.iter().any(|&f| !f.is_finite() || f <= 1.0) {
                return Err(Error::invalid("every entry in `coarsen_factors` must be a finite number strictly > 1.0"));
            }
            if cf.len() == 2 && (cf[0] - cf[1]).abs() <= 1e-12 {
                return Err(Error::invalid("entries in `coarsen_factors` must be distinct"));
            }
        }
        if let Some(m) = self.max_cells {
            if m == 0 {
                return Err(Error::invalid("`max_cells` is a number of cells, above zero"));
            }
        }
        if let Some(s) = self.max_seconds {
            if !(s > 0.0 && s.is_finite()) {
                return Err(Error::invalid("`max_seconds` is a number of seconds, above zero"));
            }
        }
        if let Some(ext) = &self.extrapolate {
            if !matches!(ext.as_str(), "richardson_log_spd" | "richardson_linear") {
                return Err(Error::invalid("`extrapolate` must be \"richardson_log_spd\" or \"richardson_linear\""));
            }
        }
        if let Some(p) = self.extrapolate_order {
            if !(p > 0.0 && p.is_finite()) {
                return Err(Error::invalid("`extrapolate_order` must be a finite number above zero"));
            }
        }
        if let Some(qs) = &self.quantities {
            if qs.is_empty() {
                return Err(Error::invalid("`quantities` must be a non-empty list of quantity names"));
            }
            if qs.iter().any(|q| q.trim().is_empty()) {
                return Err(Error::invalid("every entry in `quantities` must be non-empty text"));
            }
        }
        if let Some(sm) = &self.slice_multipliers {
            if sm.len() < 2 {
                return Err(Error::invalid(
                    "`slice_multipliers` must contain at least 2 ascending integer multipliers",
                ));
            }
            if sm.contains(&0) {
                return Err(Error::invalid("every entry in `slice_multipliers` must be >= 1"));
            }
            if sm.windows(2).any(|w| w[0] >= w[1]) {
                return Err(Error::invalid("entries in `slice_multipliers` must be strictly increasing"));
            }
        }
        Ok(())
    }

    /// `max_cells`, `max_seconds`, `scale_sizes`, `grids`, `coarsen`, `coarsen_factors`, `extrapolate`, `extrapolate_order`,
    /// `apply_extrapolated`, `quantities`, `force`, and `isolate` of the command arguments.
    pub fn from_args(args: &Value) -> Result<Limits, Error> {
        let max_cells = match args.get("max_cells").filter(|v| !v.is_null()) {
            None => None,
            Some(v) => Some(
                v.as_u64()
                    .filter(|n| *n > 0)
                    .ok_or_else(|| Error::invalid("`max_cells` is a number of cells, above zero"))?,
            ),
        };
        let max_seconds = match args.get("max_seconds").filter(|v| !v.is_null()) {
            None => None,
            Some(v) => Some(
                v.as_f64()
                    .filter(|s| *s > 0.0 && s.is_finite())
                    .ok_or_else(|| Error::invalid("`max_seconds` is a number of seconds, above zero"))?,
            ),
        };
        let scale_sizes = match args.get("scale_sizes").filter(|v| !v.is_null()) {
            None => true,
            Some(v) => v.as_bool().ok_or_else(|| Error::invalid("`scale_sizes` is true or false"))?,
        };
        let extrapolate = match args.get("extrapolate").filter(|v| !v.is_null()) {
            None => None,
            Some(v) => {
                let s = v.as_str().ok_or_else(|| {
                    Error::invalid("`extrapolate` must be \"richardson_log_spd\" or \"richardson_linear\"")
                })?;
                if !matches!(s, "richardson_log_spd" | "richardson_linear") {
                    return Err(Error::invalid(
                        "`extrapolate` must be \"richardson_log_spd\" or \"richardson_linear\"",
                    ));
                }
                Some(s.to_string())
            }
        };
        let extrapolate_order = match args.get("extrapolate_order").filter(|v| !v.is_null()) {
            None => None,
            Some(v) => Some(
                v.as_f64()
                    .filter(|p| *p > 0.0 && p.is_finite())
                    .ok_or_else(|| Error::invalid("`extrapolate_order` must be a finite number above zero"))?,
            ),
        };
        let apply_extrapolated = match args.get("apply_extrapolated").filter(|v| !v.is_null()) {
            None => false,
            Some(v) => v.as_bool().ok_or_else(|| Error::invalid("`apply_extrapolated` is true or false"))?,
        };
        let quantities = match args.get("quantities").filter(|v| !v.is_null()) {
            None => None,
            Some(v) => {
                let arr = v
                    .as_array()
                    .ok_or_else(|| Error::invalid("`quantities` must be a non-empty list of quantity names"))?;
                if arr.is_empty() {
                    return Err(Error::invalid("`quantities` must be a non-empty list of quantity names"));
                }
                let mut out = Vec::with_capacity(arr.len());
                for item in arr {
                    let s = item
                        .as_str()
                        .map(str::trim)
                        .filter(|s| !s.is_empty())
                        .ok_or_else(|| Error::invalid("every entry in `quantities` must be non-empty text"))?;
                    out.push(s.to_string());
                }
                Some(out)
            }
        };
        let mut coarsen_factors = match args.get("coarsen_factors").filter(|v| !v.is_null()) {
            None => None,
            Some(v) => {
                let arr = v
                    .as_array()
                    .ok_or_else(|| Error::invalid("`coarsen_factors` must be a list of multipliers > 1.0"))?;
                let mut out = Vec::with_capacity(arr.len());
                for item in arr {
                    let f = item.as_f64().filter(|x| x.is_finite() && *x > 1.0).ok_or_else(|| {
                        Error::invalid("every entry in `coarsen_factors` must be a finite number > 1.0")
                    })?;
                    out.push(f);
                }
                out.sort_by(|a, b| a.total_cmp(b));
                Some(out)
            }
        };
        let explicit_grids = match args.get("grids").filter(|v| !v.is_null()) {
            None => None,
            Some(v) => Some(
                v.as_u64()
                    .and_then(|n| usize::try_from(n).ok())
                    .filter(|&n| matches!(n, 2 | 3))
                    .ok_or_else(|| Error::invalid("`grids` must be 2 or 3"))?,
            ),
        };
        let grids = match (explicit_grids, coarsen_factors.as_ref().map(|cf| cf.len())) {
            (Some(g), _) => g,
            (None, Some(2)) => 3,
            _ => 2,
        };
        if let Some(cf) = &mut coarsen_factors {
            cf.sort_by(|a, b| a.total_cmp(b));
        }
        let coarsen = match args.get("coarsen").filter(|v| !v.is_null()) {
            None => false,
            Some(v) => v.as_bool().ok_or_else(|| Error::invalid("`coarsen` is true or false"))?,
        };
        let force = match args.get("force").filter(|v| !v.is_null()) {
            None => false,
            Some(v) => v.as_bool().ok_or_else(|| Error::invalid("`force` is true or false"))?,
        };
        let isolate = match args.get("isolate").filter(|v| !v.is_null()) {
            None => None,
            Some(v) => Some(v.as_bool().ok_or_else(|| Error::invalid("`isolate` is true or false"))?),
        };
        let slice_multipliers = match args.get("slice_multipliers").filter(|v| !v.is_null()) {
            None => None,
            Some(v) => {
                let arr = v.as_array().ok_or_else(|| {
                    Error::invalid("`slice_multipliers` must be an array of at least 2 ascending integers >= 1")
                })?;
                let mut out = Vec::with_capacity(arr.len());
                for item in arr {
                    let m =
                        item.as_u64().and_then(|u| usize::try_from(u).ok()).filter(|&u| u >= 1).ok_or_else(|| {
                            Error::invalid("every entry in `slice_multipliers` must be an integer >= 1")
                        })?;
                    out.push(m);
                }
                Some(out)
            }
        };
        let limits = Limits {
            max_cells,
            max_seconds,
            scale_sizes,
            extrapolate,
            extrapolate_order,
            apply_extrapolated,
            quantities,
            grids,
            coarsen,
            coarsen_factors,
            slice_multipliers,
            force,
            isolate,
        };
        limits.validate()?;
        Ok(limits)
    }
}

#[allow(clippy::needless_range_loop)]
impl ConvergenceJob {
    /// Returns this job configured with `limits`.
    pub fn with_limits(mut self, limits: Limits) -> Self {
        self.limits = limits;
        self
    }

    fn scratch(&self, p: Project) -> Engine {
        let mut e = Engine::with(self.registry.clone(), self.mesher.clone());
        e.set_base_library_arc(self.library.clone());
        e.set_project(p);
        e.path_roots = self.path_roots.clone();
        e.isolate_locked = self.isolate_locked;
        e
    }

    /// Runs the check (see `Engine::convergence_check`); blocks until solves finish.
    pub fn run(&self, physics: &str, factor: f64, tolerance: Option<f64>) -> Result<Value, Error> {
        self.run_with(&Progress::new(), physics, factor, tolerance, &Matching::Index)
    }

    /// The check with the solutions paired as `matching` says.
    pub fn run_matched(
        &self,
        physics: &str,
        factor: f64,
        tolerance: Option<f64>,
        matching: &Matching,
    ) -> Result<Value, Error> {
        self.run_with(&Progress::new(), physics, factor, tolerance, matching)
    }

    /// Runs the check on the calling thread under `progress`: each solve is a stage of it, and cancel stops it.
    pub fn run_with(
        &self,
        progress: &Arc<Progress>,
        physics: &str,
        factor: f64,
        tolerance: Option<f64>,
        matching: &Matching,
    ) -> Result<Value, Error> {
        let _installed = femcore::progress::install(progress);
        check(self, progress, physics, factor, tolerance, matching)
    }

    /// Returns `(scale_from_present, is_present)` ordered from finest (`0`) to coarsest (`grids - 1`).
    fn ladder(&self, factor: f64) -> Result<Vec<(f64, bool)>, Error> {
        if self.limits.grids == 2 {
            if let Some(cf) = &self.limits.coarsen_factors {
                return Ok(vec![(1.0, true), (cf[0], false)]);
            }
            let eff = if self.limits.coarsen && factor < 1.0 { 1.0 / factor } else { factor };
            return Ok(if eff < 1.0 { vec![(eff, false), (1.0, true)] } else { vec![(1.0, true), (eff, false)] });
        }
        if let Some(cf) = &self.limits.coarsen_factors {
            return Ok(vec![(1.0, true), (cf[0], false), (cf[1], false)]);
        }
        if self.limits.coarsen || factor > 1.0 {
            let s = if factor > 1.0 { factor } else { 1.0 / factor };
            Ok(vec![(1.0, true), (s, false), (s * s, false)])
        } else {
            Ok(vec![(factor * factor, false), (factor, false), (1.0, true)])
        }
    }

    /// Meshes `project` on the calling thread.
    fn mesh_inline(&self, project: &Project) -> Result<Arc<MeshedModel>, Error> {
        let scratch = self.scratch(project.clone());
        project.check(&self.registry)?;
        let sizing = scratch.sizing();
        Ok(Arc::new(crate::meshing::mesh_project(&*self.mesher, project, &project.mesh, sizing.as_ref())?))
    }

    /// Solves `targets` of `project` on `model`, dispatching via worker + admission when enabled, else falling back locally.
    fn solve_grid(
        &self,
        project: Project,
        model: Arc<MeshedModel>,
        targets: &[String],
        physics: &str,
        progress: &Arc<Progress>,
        save_fields: bool,
    ) -> Result<(Arc<MeshedModel>, Arc<SolveResult>, bool), Error> {
        let dim = model.mesh().dim() as u8;
        let cells = model.mesh().n_cells() as u64;
        let chain_key = crate::estimate::chain_key_for_project(&project, targets);
        if let Some(est) = self.history.estimate(&chain_key, dim, cells) {
            crate::estimate::admit_with_ceiling(
                &est,
                self.limits.force,
                &self.memory_probe,
                progress,
                self.memory_wait_timeout,
                self.memory_ceiling,
            )?;
        } else if let Some(cold) = crate::estimate::analytical_cold_start_estimate(&project, targets, model.mesh()) {
            crate::estimate::admit_cold_start(
                &cold,
                self.limits.force,
                &self.memory_probe,
                progress,
                self.memory_ceiling,
            )?;
        }

        if self.isolate_locked {
            if self.limits.isolate == Some(false) {
                return Err(Error::invalid("worker isolation is locked: `isolate: false` is refused"));
            }
            if self.limits.force {
                return Err(Error::invalid("worker isolation is locked: `force: true` is refused"));
            }
        }
        let want_remote = self.isolate_locked || self.limits.isolate.unwrap_or(self.isolate_default);
        if want_remote {
            let why_not = if self.worker.is_none() {
                Some("this engine has no worker program (`Engine::set_worker`: nyx and nyx-mcp use themselves)")
            } else if !self.isolable {
                Some("this engine has a registry or mesher of its own, which a worker process cannot rebuild")
            } else if cfg!(not(feature = "hdf5")) {
                Some("this build has no HDF5 support, which the worker needs to hand its results back")
            } else {
                None
            };
            if let Some(why) = why_not {
                if self.isolate_locked || self.limits.isolate == Some(true) {
                    return Err(Error::invalid(format!("`isolate` is not possible: {why}")));
                }
            } else if let Some(worker) = &self.worker {
                #[cfg(feature = "hdf5")]
                {
                    let scratch = self.scratch(project.clone());
                    let library = scratch.library()?;
                    let spec = crate::worker::RemoteSpec {
                        worker: worker.clone(),
                        project_json: project.to_json(),
                        materials: crate::worker::material_texts(&library),
                        targets: targets.to_vec(),
                        warm: None,
                        save_fields,
                        post_analyses: Vec::new(),
                        retain_amr_data: false,
                        path_roots: scratch.path_roots.clone(),
                        job_root: None,
                        seed: None,
                    };
                    let done = crate::worker::run_remote(&spec, progress)?;
                    if let Some(err) = done.failed {
                        return Err(err);
                    }
                    let result = done
                        .results
                        .into_iter()
                        .find(|(code, _)| code == physics)
                        .map(|(_, r)| r)
                        .ok_or_else(|| Error::invalid("the worker solve gave no result"))?;
                    if let (Some(peak_working_set), Some(peak_commit)) =
                        (done.run.peak_working_set, done.run.peak_commit)
                    {
                        self.history.add(crate::estimate::Row {
                            chain: chain_key,
                            dim,
                            cells,
                            dofs: result.dofs as u64,
                            peak_working_set,
                            peak_commit,
                            seconds: result.seconds,
                            order: crate::estimate::chain_order_for_project(&project, targets),
                        });
                    }
                    return Ok((model, Arc::new(result), true));
                }
            }
        }

        let result = self.solve_on(project, &model, targets, physics, progress, save_fields)?;
        Ok((model, result, false))
    }

    /// Solves `targets` of `project` on `model`, on the calling thread, under `progress`; returns the result of `physics`.
    fn solve_on(
        &self,
        project: Project,
        model: &Arc<MeshedModel>,
        targets: &[String],
        physics: &str,
        progress: &Arc<Progress>,
        save_fields: bool,
    ) -> Result<Arc<SolveResult>, Error> {
        let scratch = self.scratch(project.clone());
        let library = scratch.library()?;
        let (results, failed) = crate::solve::run_chain_partial_opts(
            &self.registry,
            &project,
            model,
            targets,
            &library,
            progress.clone(),
            project.mesh.retain_amr_data,
            save_fields,
            false,
        );
        if let Some(err) = failed {
            return Err(err);
        }
        let result = results
            .into_iter()
            .find(|r| r.physics == physics)
            .ok_or_else(|| Error::invalid("the solve gave no result"))?;
        Ok(Arc::new(result))
    }

    /// What the check would cost, without solving anything: the present mesh and comparison mesh(es) are built, and the answer gives
    /// their cells, expected costs, and ratios.
    pub fn plan(&self, physics: &str, factor: f64) -> Result<Value, Error> {
        self.plan_with(physics, factor, self.limits.scale_sizes)
    }

    /// `plan` with an explicit `scale_sizes` toggle controlling whether local `add_size` features scale proportionally with `factor`.
    pub fn plan_with(&self, physics: &str, factor: f64, scale_sizes: bool) -> Result<Value, Error> {
        check_factor(factor)?;
        self.limits.validate()?;
        let spec = self
            .project
            .spec(physics)
            .ok_or_else(|| Error::invalid(format!("the project has no problem for '{physics}'")))?;
        let mut base = self.project.clone();
        force_single_adapt_pass(&mut base);
        if spec.physics == "ems" && spec.study.kind == "eme" {
            let mults = self.limits.slice_multipliers.clone().unwrap_or_else(|| vec![1, 2, 4]);
            let m = self.mesh_inline(&base)?;
            if !m.mesh().is_pure_simplex() {
                return Err(Error::unsupported("EME requires a pure-simplex mesh without Quad, Prism, or Hex cells"));
            }
            let cells = m.mesh().n_cells() as u64;
            return Ok(json!({
                "physics": physics,
                "study": "eme",
                "mode": "eme_slice_refinement",
                "factor": factor,
                "slice_multipliers": mults,
                "reconstruct_fields": "none",
                "dry_run": true,
                "mesh_cells": cells,
                "cells": { "coarse": cells, "refined": cells },
                "note": "EME slice-refinement convergence keeps the 3D simplex mesh fixed and refines axial slices by `slice_multipliers` with reconstruct_fields = \"none\".",
            }));
        }
        let targets = vec![physics.to_string()];
        let sizing_order = self.scratch(self.project.clone()).sizing().map(|s| s.order);
        let ladder = self.ladder(factor)?;
        let order = build_order(&ladder);
        let mut built_slots: Vec<Option<(f64, bool, u64, Value)>> = vec![None; ladder.len()];
        let mut present_cells = 0u64;
        for &idx in &order {
            let (scale, is_present) = ladder[idx];
            let proj = if is_present { base.clone() } else { refined(&base, scale, scale_sizes, sizing_order) };
            let m = self.mesh_inline(&proj)?;
            let cells = m.mesh().n_cells() as u64;
            let dim = m.mesh().dim() as u8;
            if is_present {
                present_cells = cells;
            }
            let cost = crate::preview::cost_of_project(&self.history, &proj, &targets, dim, cells);
            built_slots[idx] = Some((scale, is_present, cells, cost));
        }
        let built: Vec<(f64, bool, u64, Value)> = built_slots.into_iter().flatten().collect();
        let secs = |v: &Value| v["solve"]["seconds"].as_f64();
        let fine = &built[0];
        let coarse = built.last().expect("ladder has >= 2 levels");
        let cmp_cells = built.iter().find(|x| !x.1).map_or(fine.2, |x| x.2);
        let total = if built.iter().all(|x| secs(&x.3).is_some()) {
            Some(built.iter().map(|x| secs(&x.3).unwrap_or(0.0)).sum::<f64>())
        } else {
            None
        };
        let mut cells_obj = json!({ "coarse": coarse.2, "refined": fine.2 });
        let mut cost_obj = json!({ "coarse": coarse.3, "refined": fine.3 });
        if built.len() == 3 {
            cells_obj["medium"] = json!(built[1].2);
            cost_obj["medium"] = built[1].3.clone();
        }
        let mut out = json!({
            "physics": physics, "factor": factor, "grids": self.limits.grids,
            "scale_sizes": scale_sizes, "dry_run": true,
            "cells": cells_obj,
            "refined_over_present": cmp_cells as f64 / present_cells.max(1) as f64,
            "cost": cost_obj,
            "seconds_estimate": total,
            "note": "nothing was solved; the check solves the listed meshes (the present one is skipped when it was solved alone already). Run it with max_cells or max_seconds to have it refused when it is larger than you want",
        });
        if built.len() == 3 {
            out["scales"] = json!(built.iter().map(|x| x.0).collect::<Vec<_>>());
        }
        Ok(out)
    }
}

impl Engine {
    /// A snapshot of what `convergence_check` needs.
    pub fn convergence_job(&self) -> ConvergenceJob {
        ConvergenceJob {
            registry: self.registry.clone(),
            mesher: self.mesher.clone(),
            library: self.base_library().clone(),
            project: self.project.clone(),
            reuse: None,
            history: self.history.clone(),
            limits: Limits::default(),
            worker: self.worker.clone(),
            isolate_default: self.isolate_default || self.isolate_locked,
            isolate_locked: self.isolate_locked,
            path_roots: self.path_roots.clone(),
            isolable: self.isolable,
            memory_probe: self.memory_probe.clone(),
            memory_ceiling: self.memory_ceiling,
            memory_wait_timeout: self.memory_wait_timeout,
            present_residual: None,
        }
    }

    /// Solves `physics` on the current mesh and on one made finer by `factor`, and compares the numbers of the two results, on the calling thread
    /// and outside the queue (the `convergence_check` command goes through `start_convergence`).
    pub fn convergence_check(&self, physics: &str, factor: f64, tolerance: Option<f64>) -> Result<Value, Error> {
        self.convergence_job().run(physics, factor, tolerance)
    }

    /// `convergence_check` with the modes of the two meshes paired by their eigenvalues (`Matching::Nearest`) or one mode followed
    /// (`Matching::Track`): `worst_relative` and `converged` are then over the paired modes only, and the answer lists the pairs and the
    /// solutions without a partner.
    pub fn convergence_check_matched(
        &self,
        physics: &str,
        factor: f64,
        tolerance: Option<f64>,
        matching: &Matching,
    ) -> Result<Value, Error> {
        self.convergence_job().run_matched(physics, factor, tolerance, matching)
    }
}

#[cfg(test)]
mod tests {
    use super::matching::{is_noise, noise_modes, skip_scalar_reason};
    use super::*;

    fn rows(v: &[(&str, f64, f64)]) -> Vec<(String, f64, f64)> {
        v.iter().map(|(n, a, b)| (n.to_string(), *a, *b)).collect()
    }

    #[test]
    fn an_imaginary_part_at_the_rounding_level_is_noise_and_so_is_the_quality_factor_made_of_it() {
        // a lossless guide solved by the complex solver: im of 1e-10 against 3e-10 and a quality factor of 1e10
        let c = rows(&[
            ("eigenvalue[0].re", 2.95, 2.9501),
            ("eigenvalue[0].im", 1.0e-10, 3.0e-10),
            ("scalar Q 1 = Re/(2|Im|) of neff", 1.5e10, 5.0e9),
            ("eigenvalue[1].re", 2.4, 2.4001),
            ("eigenvalue[1].im", 1.0e-4, 1.1e-4),
            ("scalar Q 2 = Re/(2|Im|) of neff", 1.2e4, 1.1e4),
            ("scalar Q1", 1.5e10, 5.0e9),
            ("scalar Q2", 1.2e4, 1.1e4),
        ]);
        let n = noise_modes(&c);
        assert_eq!(n.iter().copied().collect::<Vec<_>>(), vec![0], "only the mode with a lossless im: {n:?}");
        assert!(
            is_noise("eigenvalue[0].im", &n)
                && is_noise("scalar Q 1 = Re/(2|Im|) of neff", &n)
                && is_noise("scalar Q1", &n)
        );
        // the real part of the same mode and everything of a lossy mode count
        assert!(!is_noise("eigenvalue[0].re", &n));
        assert!(
            !is_noise("eigenvalue[1].im", &n)
                && !is_noise("scalar Q 2 = Re/(2|Im|) of neff", &n)
                && !is_noise("scalar Q2", &n)
        );
        // `Q 10` is mode 10, not mode 1
        assert!(!is_noise("scalar Q 10 = Re/(2|Im|) of neff", &n));
    }

    #[test]
    fn a_mode_with_loss_is_never_noise_and_a_vibration_mode_is_named_by_its_frequency_scalars() {
        // a cavity with a quality factor of 1e6: im / re = 5e-7, far above the floor
        let c = rows(&[("eigenvalue[0].re", 1.0, 1.0), ("eigenvalue[0].im", 5.0e-7, 5.4e-7)]);
        assert!(noise_modes(&c).is_empty());
        // the solid study names its parts `f im 1 (Hz)`
        let s = rows(&[
            ("eigenvalue[0].re", 4.6e8, 4.6e8),
            ("eigenvalue[0].im", 1.0e-2, 4.0e-2),
            ("scalar f im 1 (Hz)", 1.0e-2, 4.0e-2),
            ("scalar f re 1 (Hz)", 4.6e8, 4.6e8),
        ]);
        let n = noise_modes(&s);
        assert_eq!(n.len(), 1);
        assert!(is_noise("scalar f im 1 (Hz)", &n) && !is_noise("scalar f re 1 (Hz)", &n));
        assert!(
            is_noise("scalar n_B im 1", &n)
                && is_noise("scalar k_y im 1 (rad/m)", &n)
                && is_noise("scalar alpha 1 (dB/cm)", &n)
                && is_noise("scalar alpha_db_per_um 1 (dB/um)", &n)
                && is_noise("scalar Q_rad 1", &n)
                && !is_noise("scalar n_B re 1", &n)
                && !is_noise("scalar n_g 1", &n)
        );
    }

    #[test]
    fn coupled_beta_rounding_and_quality_factors_without_imaginary_eigenvalue_are_noise() {
        // |im / re| = 5e-9 (between 1e-9 and 1e-8, from coupled-beta fixed-point rounding on a tilted crystal) is noise,
        // while |im / re| = 5e-7 is a physical loss and never noise
        let c = rows(&[
            ("eigenvalue[0].re", 2.4, 2.4001),
            ("eigenvalue[0].im", 1.2e-8, -1.2e-8),
            ("scalar Q 1 = Re/(2|Im|) of neff", 1.0e8, 1.0e8),
            ("eigenvalue[1].re", 2.0, 2.0),
            ("eigenvalue[1].im", 1.0e-6, 1.0e-6),
            ("scalar Q 2 = Re/(2|Im|) of neff", 1.0e6, 1.0e6),
        ]);
        let n = noise_modes(&c);
        assert_eq!(n.iter().copied().collect::<Vec<_>>(), vec![0], "{n:?}");
        assert!(is_noise("eigenvalue[0].im", &n) && is_noise("scalar Q 1 = Re/(2|Im|) of neff", &n));
        assert!(!is_noise("eigenvalue[1].im", &n) && !is_noise("scalar Q 2 = Re/(2|Im|) of neff", &n));

        // a solver that reports `scalar Q1` without `eigenvalue[0].im` (such as solid PML) marks Q >= 5e7 as noise
        let pml = rows(&[
            ("value[0]", 9.47e9, 9.4701e9),
            ("scalar Q1", 6.0e7, 1.5e8),
            ("value[1]", 9.55e9, 9.5501e9),
            ("scalar Q2", 1.2e4, 1.1e4),
        ]);
        let np = noise_modes(&pml);
        assert_eq!(np.iter().copied().collect::<Vec<_>>(), vec![0], "{np:?}");
        assert!(is_noise("scalar Q1", &np) && !is_noise("value[0]", &np) && !is_noise("scalar Q2", &np));
    }

    #[test]
    fn refined_scales_pml_layers_when_scale_sizes_is_on_and_preserves_auto_sentinel() {
        use geom::expr::Expr;
        use geom::model::{Feature, Op, Origin, PmlCoordKind, PmlGrowMode};

        let mut p = Project::new("pml_conv", 2);
        p.geometry.features.push(Feature {
            id: 1,
            name: "pml_explicit".into(),
            suppressed: false,
            origin: Origin::Code,
            tags: vec![],
            op: Op::Pml {
                window: None,
                sides: vec![],
                thickness: Expr::Num(1e-6),
                layers: Expr::Num(6.0),
                grading: Expr::Num(2.0),
                regions: vec![],
                mode: PmlGrowMode::Outward,
                coord: PmlCoordKind::Auto,
                center: None,
                axis: None,
                layer_grading: Some(Expr::Num(2.0)),
            },
        });
        p.geometry.features.push(Feature {
            id: 2,
            name: "pml_auto".into(),
            suppressed: false,
            origin: Origin::Code,
            tags: vec![],
            op: Op::Pml {
                window: None,
                sides: vec![],
                thickness: Expr::Text("auto".into()),
                layers: Expr::Num(-1.0),
                grading: Expr::Num(2.0),
                regions: vec![],
                mode: PmlGrowMode::Outward,
                coord: PmlCoordKind::Auto,
                center: None,
                axis: None,
                layer_grading: Some(Expr::Num(2.0)),
            },
        });
        let r = refined(&p, 0.5, true, Some(2));
        match &r.geometry.features[0].op {
            Op::Pml { layers, .. } => assert_eq!(*layers, Expr::Num(12.0)),
            other => panic!("unexpected op: {other:?}"),
        }
        match &r.geometry.features[1].op {
            Op::Pml { layers, .. } => assert_eq!(*layers, Expr::Num(-1.0)),
            other => panic!("unexpected op: {other:?}"),
        }
        let r_coarse = refined(&p, 2.0, true, Some(2));
        match &r_coarse.geometry.features[0].op {
            Op::Pml { layers, .. } => assert_eq!(*layers, Expr::Num(5.0)),
            other => panic!("unexpected op: {other:?}"),
        }
    }

    #[test]
    fn driven_sweep_telemetry_scalars_are_skipped_from_convergence_scoring() {
        for name in [
            "scalar hdm_solves",
            "scalar symbolic_count",
            "scalar rom_dim",
            "scalar max_prom_residual",
            "scalar rom_sweep_seconds",
            "scalar maxwell_raw_asymmetry_rel",
            "scalar max |E| (V/m)",
            "scalar max |B| (T)",
            "scalar max |J| (A/m^2)",
            "scalar V min (V)",
            "scalar V max (V)",
            "scalar min phi (V)",
            "scalar max phi (V)",
            "scalar equipartition_error",
            "scalar QNM residual 1",
            "scalar manley_rowe_rel_err",
        ] {
            assert!(skip_scalar_reason(name).is_some(), "expected {name} to be skipped");
        }
        assert!(skip_scalar_reason("scalar S21 (dB)").is_none());
        assert!(skip_scalar_reason("scalar max |u| (m)").is_none());
        assert!(skip_scalar_reason("scalar max von Mises (Pa)").is_none());
        assert!(skip_scalar_reason("scalar T min (K)").is_none());
        assert!(skip_scalar_reason("scalar C_strip_strip (F)").is_none());
        assert!(skip_scalar_reason("eigenvalue[0].re").is_none());
    }

    #[test]
    fn structured_mode_scalars_field_drives_pairing_without_name_heuristics() {
        let mut r = SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            order: 1,
            dim: 3,
            solutions: vec![nyx_physics::Solution::default(), nyx_physics::Solution::default()],
            ..Default::default()
        };
        nyx_physics::push_mode_scalar(
            &mut r.scalars,
            &mut r.mode_scalars,
            1,
            "freq_split",
            "Hz",
            "custom_tag_alpha".into(),
            Scalar::Num(6.5e9),
        );
        let meta = decode_mode_scalar_meta(&r);
        assert_eq!(meta.len(), 1);
        assert_eq!(mode_scalar_of(&r, &meta, "custom_tag_alpha"), Some(("freq_split".into(), "Hz".into(), 1)));

        // R11a formatting: space-separated mode scalars and parenthesized units stay intact,
        // while `mode_index: None` keeps global scalars ending in digits out of per-mode rows.
        nyx_physics::push_mode_scalar(
            &mut r.scalars,
            &mut r.mode_scalars,
            0,
            "layer fraction",
            "",
            "layer fraction 1".into(),
            Scalar::Num(0.42),
        );
        nyx_physics::push_mode_scalar(
            &mut r.scalars,
            &mut r.mode_scalars,
            0,
            "f re",
            "Hz",
            "f re 1 (Hz)".into(),
            Scalar::Num(3.7e8),
        );
        nyx_physics::push_mode_scalar(
            &mut r.scalars,
            &mut r.mode_scalars,
            0,
            "Q",
            "",
            "Q1".into(),
            Scalar::Num(1200.0),
        );
        r.scalars.push(("global_tag_2".into(), Scalar::Num(9.0)));
        r.mode_scalars.push(ModeScalarMeta {
            name: "global_tag_2".into(),
            base: "global_tag_2".into(),
            unit: String::new(),
            mode_index: None,
        });
        let rows = matching::numbers_of(&r, 0, 0);
        assert!(rows.iter().any(|(k, _)| k == "scalar layer fraction 1"), "{rows:?}");
        assert!(rows.iter().any(|(k, _)| k == "scalar f re 1 (Hz)"), "{rows:?}");
        assert!(rows.iter().any(|(k, _)| k == "scalar Q1"), "{rows:?}");
        assert!(rows.iter().all(|(k, _)| !k.contains("global_tag")));
    }

    #[test]
    fn n18_capacitance_extrapolation_bounds_flag_non_monotonic_blowup_and_pass_monotonic() {
        let cap = |m: Vec<Vec<f64>>| nyx_physics::CapacitanceMatrixData {
            terminals: vec!["pad1".into(), "pad2".into()],
            maxwell_matrix_f: m.clone(),
            mutual_matrix_f: m.clone(),
            ec_matrix_hz: m,
            ..Default::default()
        };
        // Non-monotonic blowup like N18 (132.30 fF -> 135.37 fF -> extrapolated 142.5 fF)
        let c_bad = cap(vec![vec![130.0e-15, -30.0e-15], vec![-30.0e-15, 132.30e-15]]);
        let f_bad = cap(vec![vec![129.0e-15, -30.0e-15], vec![-30.0e-15, 135.37e-15]]);
        let e_bad = cap(vec![vec![126.7e-15, -30.0e-15], vec![-30.0e-15, 142.50e-15]]);
        let b_bad = extrapolate::check_capacitance_extrapolation_bounds(&c_bad, &f_bad, &e_bad, true);
        assert!(!b_bad.monotone_diagonal);
        assert!(b_bad.upper_bound_violated);
        assert_eq!(b_bad.diag_increased_terminals, vec![1]);
        assert!(b_bad.extrap_exceeds_fine_diag_terminals.contains(&1));

        // Monotonic conforming-FEM convergence from above
        let c_ok = cap(vec![vec![135.0e-15, -30.0e-15], vec![-30.0e-15, 140.0e-15]]);
        let f_ok = cap(vec![vec![132.0e-15, -30.0e-15], vec![-30.0e-15, 136.0e-15]]);
        let e_ok = cap(vec![vec![129.0e-15, -30.0e-15], vec![-30.0e-15, 132.0e-15]]);
        let b_ok = extrapolate::check_capacitance_extrapolation_bounds(&c_ok, &f_ok, &e_ok, true);
        assert!(b_ok.monotone_diagonal);
        assert!(!b_ok.upper_bound_violated);
    }
}
