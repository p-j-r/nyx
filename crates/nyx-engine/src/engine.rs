// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The engine: one project, the mesh built for it, the latest result of each physics, the jobs that produce them and the binding to a
//! workflow folder. The window and the MCP server hold an `Engine` and nothing else; every action is a method here or a named command
//! (`commands.rs`, which calls these methods).
//!
//! The mesh and the results are caches keyed by the content they were made from (a hash of the geometry and mesh settings; for a result the
//! *problem key* of its physics: its own problem, the project materials, the mesh key and the keys of the physics it takes fields from), so an edit
//! never has to remember to invalidate them: a result whose key is not the one its physics has now is *stale* and says so. A key is a cache key
//! (ADR 64, ADR 84): it is never stored in a file or sent to a front-end.

use crate::jobs::{JobId, JobOutput, JobRunner, JobState, Lane, Opened, OptimizeOutcome};
use crate::meshing::{FemcoreMesher, MeshedModel, Mesher};
use crate::project::Project;
use crate::queue::{solve_key, JobMeta, QueueOpts, SolveSummary, Stages};
use crate::store_link::{RunOutcome, StoreLink};
use nyx_physics::{Error, Registry, Sizing, SolveResult};
use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::path::PathBuf;
use std::sync::Arc;
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct InlineImage {
    pub png: Vec<u8>,
    pub width: u32,
    pub height: u32,
    pub label: String,
}

/// CoW transaction snapshot of mutable project, mesh, result, and check state in [`Engine`].
#[derive(Clone)]
pub struct EngineSnapshot {
    project: Project,
    model: Option<(String, Arc<MeshedModel>)>,
    results: BTreeMap<String, Stored>,
    checks: BTreeMap<String, crate::validated::Check>,
}

/// Callback invoked with human-readable live progress lines during queued jobs (`--progress`).
pub type ProgressSink = Arc<dyn Fn(&str) + Send + Sync>;

#[derive(Clone)]
pub(crate) struct Stored {
    pub result: Arc<SolveResult>,
    /// the problem key of its physics when the solve was started
    pub key: String,
    /// the job that made it (jobs are numbered in the order they start; 0 for results read from a file)
    pub job: JobId,
    /// when it was stored
    pub at: Instant,
    /// the mesh it was solved on: the reductions (ADR 90) read its fields on exactly these cells, whatever the project's mesh is now
    pub model: Arc<MeshedModel>,
    /// the run record that holds this result's solve, when the engine wrote one (the verdict of a convergence check goes into it, P6)
    pub run: Option<String>,
}

/// What a solve job is for: the engine's own project, or one point of a sweep.
#[derive(Clone, Copy)]
pub(crate) enum Purpose {
    Current,
    Point { sweep: u64, index: usize },
}

pub(crate) enum Pending {
    Mesh {
        key: String,
        generation: u64,
    },
    Solve {
        key: String,
        keys: BTreeMap<String, String>,
        project: Box<Project>,
        generation: u64,
        upstream_used: Vec<String>,
        warnings: Vec<String>,
        store_fields: crate::project::StoreFieldsPolicy,
    },
    /// a point of a sweep: its frozen project, solved for the table and recorded; it never replaces the engine's own results
    Point {
        sweep: u64,
        index: usize,
        project: Box<Project>,
        store_fields: crate::project::StoreFieldsPolicy,
    },
    /// a streaming LHS/Sobol QMC sweep running point-by-point inside one lane job
    QmcSweep {
        sweep: u64,
    },
    /// a superconducting circuit sweep running on the heavy lane
    CircuitSweep,
    /// the physics checked and the problem key it was checked for (a verdict belongs to a problem, not to a result, ADR 91)
    Convergence {
        physics: String,
        key: String,
    },
    Sensitivity {
        generation: u64,
    },
    Optimize {
        generation: u64,
        checkpoint_path: Option<PathBuf>,
    },
    Open,
    Export,
}

/// Incremental cursor tracking streamed job stages, notes, and completion lines for `--progress`.
#[derive(Clone, Debug, Default)]
pub struct ProgressStreamState {
    emitted: Vec<String>,
    last_stage: String,
    last_pct: Option<u8>,
    header_emitted: bool,
}

pub struct Engine {
    pub(crate) registry: Registry,
    pub(crate) mesher: Arc<dyn Mesher>,
    pub(crate) project: Project,
    pub(crate) model: Option<(String, Arc<MeshedModel>)>,
    pub(crate) results: BTreeMap<String, Stored>,
    /// named stashed solve snapshots (`stash_result`) for multi-order / intermodal / backward Brillouin analyses
    pub(crate) saved_results: BTreeMap<String, (Stored, Option<nyx_physics::ProblemSpec>)>,
    pub(crate) jobs: JobRunner,
    pub(crate) pending: BTreeMap<JobId, Pending>,
    /// what each job was asked for (kind, targets, the project it was made for), for the queue commands
    pub(crate) meta: BTreeMap<JobId, JobMeta>,
    /// recent meshes and results by content, shared by queued requests (ADR 87)
    pub(crate) stages: Arc<Stages>,
    /// who this engine's requests are made for: `gui`, `ai` or `cli`
    /// What a front-end names its owner role (`gui`, `ai`, `cli`), plus optional tenant session id (`SEC-08`).
    pub(crate) owner: String,
    pub(crate) session: Option<String>,
    /// the sweeps started on this engine, by number (`sweep.rs`)
    pub(crate) sweeps: BTreeMap<u64, crate::sweep::Sweep>,
    pub(crate) next_sweep: u64,
    /// counts the projects this engine has held (`set_project`): a job started for an earlier one must not put its outcome into the present one
    pub(crate) generation: u64,
    pub(crate) link: Option<StoreLink>,
    pub(crate) workspace: Option<PathBuf>,
    /// bind the project to a workflow of `workspace` at the first solve, so what a host does shows in the dashboard (the MCP server turns it on)
    pub(crate) auto_store: bool,
    /// the material files of the program (`materials/`), before the project's own
    base_library: Arc<femcore::material::Library>,
    /// BLAKE3 digest of `base_library` TOMLs, included in `problem_key` so library edits invalidate cached keys
    base_library_hash: String,
    /// why the library is empty or partial, in words
    pub library_notes: Vec<String>,
    /// the worker program a solve runs in when it asks to be isolated (`set_worker`), and whether it does when it does not say (P4, ADR 86)
    pub(crate) worker: Option<PathBuf>,
    pub(crate) isolate_default: bool,
    /// solves are handed to the queue of the workspace unless they say `shared: false` (`set_shared_queue`, Q3)
    pub(crate) shared_default: bool,
    /// the folder whose `queue` the shared queue is (`set_shared_queue`); without it the workspace of `set_workspace` is used
    pub(crate) shared_root: Option<PathBuf>,
    /// the items of the workspace queue this engine wrote and has not collected (the others are another program's, and listed as such)
    pub(crate) shared_own: Arc<std::sync::Mutex<std::collections::BTreeSet<String>>>,
    /// one mesh is built at a time by jobs that wait in the workspace queue, so fifty sweep points do not start fifty meshers at once
    pub(crate) mesh_gate: Arc<std::sync::Mutex<()>>,
    /// false for an engine whose registry or mesher is not the compiled-in one: a worker could not reproduce it
    pub(crate) isolable: bool,
    /// what solves of this machine have cost, learned from the workers (`estimate.rs`), and how the engine asks the machine about its memory
    pub(crate) history: Arc<crate::estimate::History>,
    pub(crate) memory_probe: crate::estimate::MemoryProbe,
    /// Optional explicit solver RAM ceiling in bytes (configured via CLI `--memory MB`).
    pub(crate) memory_ceiling: Option<u64>,
    /// Optional live progress line sink (used by CLI `--progress`).
    pub(crate) progress_sink: Option<ProgressSink>,
    /// default timeout in seconds when waiting for free memory during admission (`None` waits indefinitely unless `NYX_MEMORY_WAIT_TIMEOUT_S` is set)
    pub(crate) memory_wait_timeout: Option<f64>,
    /// what the mesh-convergence checks of this session found, by the problem key they were made for (`validated.rs`)
    pub(crate) checks: BTreeMap<String, crate::validated::Check>,
    /// when non-empty, every file or folder argument of a command must lie inside one of these folders (`path_guard.rs`)
    pub(crate) path_roots: Vec<PathBuf>,
    /// when true, every solve/sweep/convergence must run isolated in a worker process (`isolate: false`, `shared: false`, `force: true` are refused)
    pub(crate) isolate_locked: bool,
    /// when true, remote material network access is refused even without `path_root`
    pub(crate) offline: bool,
    /// the script (name, text) driving this engine, when one does: the runs it makes keep the text and its hash (`store_link.rs`)
    pub(crate) script: Option<(String, String)>,
    /// origin tag recorded when auto-creating a workspace workflow (`"ai"` when unset; `"python"` for Python RPC sessions)
    pub(crate) workspace_origin: Option<String>,
    /// optional named workflow folder selected via `--workflow` or `store_save(workflow=...)`
    pub(crate) workflow_name: Option<String>,
    /// true when running inside the headless CLI (`nyx run`) where sweep/`modes` persistence defaults to `"none"`
    pub(crate) headless_cli: bool,
    /// CLI-supplied `ProjectOutputConfig` overrides (`--store-fields`, `--keep-fields-last`, `--max-workspace-gb`)
    pub(crate) cli_output: Option<crate::project::ProjectOutputConfig>,
    /// cooperative cancellation flag shared with background stdin readers for synchronous engine calls
    pub(crate) cancel_flag: Arc<std::sync::atomic::AtomicBool>,
    /// most recently saved, opened, or run-recorded `results.h5` path paired with the project stamp it came from
    pub(crate) last_results_h5: Option<(String, PathBuf)>,
    /// bounded LRU cache of solved circuit quantization handles (`circuit_quantize` / `inspect` / `export`)
    pub(crate) circuit_runs: crate::circuit::CircuitRunCache,
    /// bounded 64 MiB LRU cache of solved 2D sweep points (`(sweep_id, index)`) for instant click-to-preview
    pub(crate) sweep_previews: crate::sweep::SweepPreviewCache,
    /// pool of warm persistent `--worker-loop` child worker processes reused across isolated solves/optimizations
    pub(crate) worker_pool: Arc<crate::worker::WorkerPool>,
    /// in-memory inline PNG images attached during the current script/tool call (max 2 per call)
    pub(crate) inline_images: std::sync::Mutex<Vec<InlineImage>>,
}

/// What a worker reported, in words for the log of the run.
fn worker_words(w: &crate::jobs::WorkerRun) -> String {
    let gb = |b: u64| format!("{:.2} GB", b as f64 / 1e9);
    match (w.peak_working_set, w.peak_commit) {
        (Some(ws), Some(c)) => format!("peak memory {} in RAM, {} committed", gb(ws), gb(c)),
        (Some(ws), None) => format!("peak memory {} in RAM", gb(ws)),
        _ => "peak memory not reported by this system".into(),
    }
}

/// Upper DOF budget for running allowlisted steady/modal local solves directly in-process instead of spawning a worker.
pub const LOCAL_FAST_PATH_MAX_DOFS: usize = 5_000;

pub(crate) fn allowlisted_local_fast_path_study(physics: &str, study: &str) -> bool {
    matches!(
        (physics, study),
        ("dfs", "electrostatic" | "heat_stationary" | "conduction" | "magnetostatic")
            | ("sms", "static")
            | ("ems", "modes")
    )
}

pub(crate) fn estimated_dofs_for_chain(project: &Project, chain: &[String], mesh: &nyx_physics::Mesh) -> usize {
    let n_v = mesh.n_points();
    let n_c = mesh.n_cells();
    let dim = mesh.dim().max(1);
    let mut total = 0usize;
    for code in chain {
        let Some(spec) = project.spec(code) else {
            return usize::MAX;
        };
        if !allowlisted_local_fast_path_study(&spec.physics, &spec.study.kind) {
            return usize::MAX;
        }
        let ord = spec.order.max(1) as usize;
        let est = match (spec.physics.as_str(), spec.study.kind.as_str()) {
            ("dfs", _) => {
                if ord <= 1 {
                    n_v
                } else if ord == 2 {
                    if dim <= 2 {
                        n_v.saturating_mul(2).saturating_add(n_c)
                    } else {
                        n_v.saturating_add(3usize.saturating_mul(n_c))
                    }
                } else {
                    n_v.saturating_add(ord.saturating_mul(ord).saturating_mul(n_c))
                }
            }
            ("sms", "static") => {
                let base = if ord <= 1 {
                    n_v
                } else if dim <= 2 {
                    n_v.saturating_mul(2).saturating_add(n_c)
                } else {
                    n_v.saturating_add(3usize.saturating_mul(n_c))
                };
                dim.saturating_mul(base)
            }
            ("ems", "modes") => {
                if ord <= 1 {
                    3usize.saturating_mul(n_c).saturating_add(n_v)
                } else {
                    12usize.saturating_mul(n_c).saturating_add(n_v)
                }
            }
            _ => return usize::MAX,
        };
        total = total.saturating_add(est);
    }
    total
}

/// Estimates total DOFs across `chain` for arbitrary studies (used for `mesh_build` memory warnings).
pub(crate) type UpstreamSeeds =
    (Vec<(String, SolveResult)>, BTreeMap<String, Arc<MeshedModel>>, Vec<String>, Vec<String>);

pub(crate) fn estimated_dofs_for_mesh(project: &Project, chain: &[String], mesh: &nyx_physics::Mesh) -> Option<usize> {
    if chain.is_empty() {
        return None;
    }
    let fast = estimated_dofs_for_chain(project, chain, mesh);
    if fast != usize::MAX {
        return Some(fast);
    }
    let n_v = mesh.n_points();
    let n_c = mesh.n_cells();
    let dim = mesh.dim().max(1);
    let mut total = 0usize;
    for code in chain {
        let spec = project.spec(code)?;
        let ord = spec.order.max(1) as usize;
        let scalar_dofs = if ord <= 1 {
            n_v
        } else if dim <= 2 {
            n_v.saturating_mul(2).saturating_add(n_c)
        } else {
            n_v.saturating_add(3usize.saturating_mul(n_c))
        };
        let est = match spec.physics.as_str() {
            "dfs" => scalar_dofs,
            "sms" => dim.saturating_mul(scalar_dofs),
            "ems" => {
                if dim <= 2 {
                    if ord <= 1 {
                        3usize.saturating_mul(n_c).saturating_add(n_v)
                    } else {
                        12usize.saturating_mul(n_c).saturating_add(n_v)
                    }
                } else if ord <= 1 {
                    6usize.saturating_mul(n_c).saturating_add(n_v)
                } else {
                    20usize.saturating_mul(n_c).saturating_add(n_v)
                }
            }
            _ => return None,
        };
        total = total.saturating_add(est);
    }
    Some(total)
}

pub(crate) fn can_use_local_fast_path(
    project: &Project,
    chain: &[String],
    mesh: &nyx_physics::Mesh,
    isolate_locked: bool,
    explicit_isolate: Option<bool>,
) -> bool {
    !isolate_locked
        && explicit_isolate.is_none()
        && std::env::var_os("NYX_WORKER_DRILL").is_none()
        && project.coupled_loop.is_none()
        && !chain.is_empty()
        && !chain.iter().any(|c| project.has_own_mesh(c))
        && estimated_dofs_for_chain(project, chain, mesh) <= LOCAL_FAST_PATH_MAX_DOFS
}

fn hash_of(text: &str) -> String {
    nyx_store::util::hash_bytes(text.as_bytes())
}

pub(crate) fn hash_library(lib: &femcore::material::Library) -> String {
    let mut map = BTreeMap::new();
    for name in lib.names() {
        if let Some(m) = lib.get(&name) {
            map.insert(name, nyx_store::util::hash_bytes(m.to_toml().as_bytes()));
        }
    }
    hash_of(&nyx_physics::canonical_json(&json!(map)).to_string())
}

impl Engine {
    /// An engine with the physics compiled into this build and an empty 2D project.
    pub fn new() -> Engine {
        let mut e = Engine::with(crate::registry(), Arc::new(FemcoreMesher));
        e.isolable = true;
        let (lib, notes) = crate::materials::load_library(&crate::materials::default_dirs());
        e.set_base_library_arc(Arc::new(femcore::material::BaseLibrary::from_library(lib).to_library()));
        e.library_notes = notes;
        e
    }

    /// Creates an engine sharing a pre-loaded base material library and hash without re-reading
    /// `materials/*.toml` from disk or re-hashing them.
    pub fn with_base_library(base_library: Arc<femcore::material::Library>, base_library_hash: String) -> Engine {
        let mut e = Engine::with(crate::registry(), Arc::new(FemcoreMesher));
        e.isolable = true;
        e.set_base_library_with_hash(base_library, base_library_hash);
        e
    }

    pub fn with(registry: Registry, mesher: Arc<dyn Mesher>) -> Engine {
        let base_library = Arc::new(femcore::material::Library::default());
        let base_library_hash = hash_library(&base_library);
        Engine {
            registry,
            mesher,
            project: Project::new("Untitled", 2),
            model: None,
            results: BTreeMap::new(),
            saved_results: BTreeMap::new(),
            jobs: JobRunner::new(),
            pending: BTreeMap::new(),
            meta: BTreeMap::new(),
            stages: Arc::new(Stages::default()),
            owner: "cli".into(),
            session: None,
            sweeps: BTreeMap::new(),
            next_sweep: 0,
            generation: 0,
            link: None,
            workspace: None,
            auto_store: false,
            base_library,
            base_library_hash,
            library_notes: vec![],
            worker: None,
            isolate_default: false,
            shared_default: false,
            shared_root: None,
            shared_own: Default::default(),
            mesh_gate: Default::default(),
            isolable: false,
            history: Arc::new(crate::estimate::History::default()),
            memory_probe: Arc::new(crate::process::system_memory),
            memory_ceiling: None,
            progress_sink: None,
            memory_wait_timeout: None,
            checks: BTreeMap::new(),
            path_roots: Vec::new(),
            isolate_locked: false,
            offline: false,
            script: None,
            workspace_origin: None,
            workflow_name: None,
            headless_cli: false,
            cli_output: None,
            cancel_flag: Arc::new(std::sync::atomic::AtomicBool::new(false)),
            last_results_h5: None,
            circuit_runs: Default::default(),
            sweep_previews: Default::default(),
            worker_pool: Arc::new(crate::worker::WorkerPool::new()),
            inline_images: std::sync::Mutex::new(Vec::new()),
        }
    }

    /// Clears all inline images accumulated in the side-channel for the current call.
    pub fn clear_inline_images(&self) {
        self.inline_images.lock().unwrap_or_else(|e| e.into_inner()).clear();
    }

    /// Captures a cheap O(1) CoW snapshot of `project`, `model`, `results`, and `checks`.
    pub fn snapshot_state(&self) -> EngineSnapshot {
        EngineSnapshot {
            project: self.project.clone(),
            model: self.model.clone(),
            results: self.results.clone(),
            checks: self.checks.clone(),
        }
    }

    /// Restores a previously captured [`EngineSnapshot`], bumping `generation`, clearing `inline_images`,
    /// and strictly preserving `saved_results`.
    pub fn restore_state(&mut self, snap: EngineSnapshot) {
        self.project = snap.project;
        self.model = snap.model;
        self.results = snap.results;
        self.checks = snap.checks;
        self.generation = self.generation.wrapping_add(1);
        self.clear_inline_images();
    }

    /// Monotonic project generation counter (incremented on replacement or transaction rollback).
    pub fn generation(&self) -> u64 {
        self.generation
    }

    /// Names of all stashed result slots (`stash_result`), sorted deterministically.
    pub fn saved_result_names(&self) -> Vec<String> {
        self.saved_results.keys().cloned().collect()
    }

    /// Drains and returns all inline images accumulated in the side-channel during the current call.
    pub fn take_inline_images(&self) -> Vec<InlineImage> {
        std::mem::take(&mut *self.inline_images.lock().unwrap_or_else(|e| e.into_inner()))
    }

    /// Attaches an inline image to the side-channel, enforcing a maximum of 2 images per call.
    pub(crate) fn push_inline_image(&self, img: InlineImage) -> Result<(), &'static str> {
        let mut guard = self.inline_images.lock().unwrap_or_else(|e| e.into_inner());
        if guard.len() >= 2 {
            return Err("max 2 inline images per call");
        }
        guard.push(img);
        Ok(())
    }

    /// Names the script that drives this engine (`name`, `text`): every run recorded while it is set keeps the text, with its hash in the file name,
    /// beside the results. A script host sets it for the run of the script and clears it after; `None` clears it.
    pub fn set_script(&mut self, script: Option<(String, String)>) {
        self.script = script;
    }

    /// Keeps every file and folder argument of the commands inside `root` (S4, ADR [89]): a relative path is taken from `root`, a path that
    /// leaves it (by `..`, an absolute path or a link) makes the command fail before it runs. `None` turns the guard off. A front-end that
    /// runs a script turns it on for the run; the window and the MCP server do not use it.
    pub fn set_path_root(&mut self, root: Option<&std::path::Path>) -> Result<(), String> {
        self.path_roots = match root {
            Some(r) => vec![crate::path_guard::absolute_root(r)?],
            None => Vec::new(),
        };
        Ok(())
    }

    /// Confines command path arguments to lie inside at least one folder in `roots` (validated via `absolute_root`); an empty list turns the guard off.
    pub fn set_path_roots(&mut self, roots: Vec<PathBuf>) -> Result<(), String> {
        let mut abs = Vec::with_capacity(roots.len());
        for r in &roots {
            abs.push(crate::path_guard::absolute_root(r)?);
        }
        self.path_roots = abs;
        Ok(())
    }

    /// The folders the path guard keeps commands in.
    pub fn path_roots(&self) -> &[PathBuf] {
        &self.path_roots
    }

    /// Primary folder kept for commands when path guard is active.
    pub fn path_root(&self) -> Option<&std::path::Path> {
        self.path_roots.first().map(PathBuf::as_path)
    }

    /// Enables or disables programmatic offline mode for this engine instance (refuses remote material HTTP downloads).
    pub fn set_offline(&mut self, offline: bool) {
        self.offline = offline;
    }

    /// Returns whether this engine instance or the process environment is in offline mode.
    pub fn is_offline(&self) -> bool {
        self.offline || crate::material_fetch::is_offline()
    }

    /// Keeps what solves cost in `path` (JSON lines, appended to) and learns from what it holds: the memory and time estimates of later solves
    /// come from it. A front-end names a file in its workspace; without one the engine learns for the session only.
    pub fn set_history_file(&mut self, path: &std::path::Path) {
        self.history.set_file(path);
    }

    /// What the engine has learned about the cost of solves.
    pub fn history(&self) -> &Arc<crate::estimate::History> {
        &self.history
    }

    /// Replaces how the engine asks the machine for `(total, available)` memory in bytes (a test that plays a machine that is full).
    pub fn set_memory_probe(&mut self, probe: crate::estimate::MemoryProbe) {
        self.memory_probe = probe;
    }

    /// Sets the engine's caller-level default `memory_wait_timeout_s` (`None` waits indefinitely unless `NYX_MEMORY_WAIT_TIMEOUT_S` or an
    /// explicit request `memory_wait_timeout_s` overrides it).
    pub fn set_memory_wait_timeout(&mut self, timeout_s: Option<f64>) {
        self.memory_wait_timeout = timeout_s;
    }

    /// Returns the engine's caller-level default `memory_wait_timeout_s`.
    pub fn memory_wait_timeout(&self) -> Option<f64> {
        self.memory_wait_timeout
    }

    /// Sets an explicit upper RAM ceiling in bytes for solver admission guards (for CLI `--memory MB`).
    pub fn set_memory_ceiling(&mut self, bytes: Option<u64>) {
        self.memory_ceiling = bytes;
    }

    /// Returns the explicit solver RAM ceiling in bytes, if configured.
    pub fn memory_ceiling(&self) -> Option<u64> {
        self.memory_ceiling
    }

    /// Sets a live sink invoked with human-readable progress lines while waiting on jobs (`--progress`).
    pub fn set_progress_sink(&mut self, sink: Option<ProgressSink>) {
        self.progress_sink = sink;
    }

    /// Returns true when a live progress sink is configured.
    pub fn has_progress_sink(&self) -> bool {
        self.progress_sink.is_some()
    }

    /// Streams any newly logged or updated job progress stages/notes to `self.progress_sink`, if set.
    pub fn stream_job_progress(&self, id: JobId, state: &mut ProgressStreamState) {
        let Some(sink) = &self.progress_sink else { return };
        let info = self.jobs.info(id);
        if !state.header_emitted {
            if let Some(ref i) = info {
                let status_str = match i.state {
                    JobState::Queued => "queued",
                    JobState::Running => "running",
                    JobState::Done => "done",
                    JobState::Cancelled => "cancelled",
                    JobState::Failed(_) => "failed",
                };
                sink(&format!("job {id}: {} [{status_str}]", i.label));
                state.header_emitted = true;
            }
        }
        let log = self.jobs.log(id);
        for (idx, line) in log.iter().enumerate() {
            if idx < state.emitted.len() {
                if state.emitted[idx] != *line {
                    sink(line);
                    state.emitted[idx] = line.clone();
                }
            } else {
                sink(line);
                state.emitted.push(line.clone());
            }
        }
        if let Some(i) = info {
            let pct = i.fraction.map(|f| (f.clamp(0.0, 1.0) * 100.0).round() as u8);
            let pct_advanced = pct.is_some_and(|p| state.last_pct.is_none_or(|lp| p >= lp.saturating_add(10)));
            if !i.stage.is_empty() && (i.stage != state.last_stage || pct_advanced) {
                let open_stage = format!("{} ...", i.stage);
                let already_in_log = state.emitted.iter().any(|l| l.trim() == open_stage);
                if !already_in_log || pct_advanced {
                    if let Some(p) = pct {
                        sink(&format!("{} ({p}%, {:.1} s)", i.stage, i.stage_seconds));
                    } else {
                        sink(&format!("{} ({:.1} s)", i.stage, i.stage_seconds));
                    }
                }
                state.last_stage = i.stage;
                state.last_pct = pct;
            }
        }
    }

    /// Names the worker program (`nyx-worker`, built from this crate) that solves run in when they are isolated: a solve in a child process
    /// cannot take this process down (out of memory) and can be stopped at once (killed), at the price of a results round trip. With
    /// `by_default` every solve of this engine runs there unless it says `isolate: false`; without it only a solve that says `isolate: true`
    /// does. The solves of an engine with another registry or mesher than the compiled-in ones cannot be isolated.
    pub fn set_worker(&mut self, worker: PathBuf, by_default: bool) {
        self.worker = Some(worker);
        self.isolate_default = by_default || self.isolate_locked;
    }

    /// Locks worker-process isolation on for sandboxed/untrusted sessions: forces isolated worker execution
    /// and rejects commands requesting `isolate: false`, `shared: false`, or `force: true`.
    pub fn lock_worker_isolation(&mut self) {
        self.isolate_locked = true;
        if self.worker.is_none() {
            self.set_self_as_worker(true);
        } else {
            self.isolate_default = true;
        }
    }

    /// Rejects `isolate: false`, `shared: false`, and `force: true` in command arguments when `isolate_locked` is enabled.
    pub(crate) fn check_isolation_args(&self, args: &Value) -> Result<(), Error> {
        if !self.isolate_locked {
            return Ok(());
        }
        if args.get("isolate").and_then(Value::as_bool) == Some(false) {
            return Err(Error::invalid("worker isolation is locked: `isolate: false` is refused"));
        }
        if args.get("shared").and_then(Value::as_bool) == Some(false) {
            return Err(Error::invalid("worker isolation is locked: `shared: false` is refused"));
        }
        if args.get("force").and_then(Value::as_bool) == Some(true) {
            return Err(Error::invalid("worker isolation is locked: `force: true` is refused"));
        }
        Ok(())
    }

    /// Names the folder whose `queue` this engine shares with every other program that names it (the window, the MCP server, `nyx queue`), and
    /// with `by_default` hands every solve to it unless the request says `shared: false` (productivity plan Q3, ADR 95). A queue worker
    /// (`PROGRAM --worker FOLDER`, started when none runs) solves the items one at a time, in a solver child, whichever program wrote them; the
    /// job of this engine waits for its item and applies its results as for any worker. The cost history of the folder
    /// (`solve_history.jsonl`) becomes this engine's. A solve that cannot be isolated (no worker program, another registry or mesher, no HDF5)
    /// runs in this process as before.
    pub fn set_shared_queue(&mut self, folder: &std::path::Path, by_default: bool) {
        self.shared_root = Some(folder.to_path_buf());
        self.shared_default = by_default;
        self.history.set_file(&folder.join("solve_history.jsonl"));
    }

    /// Makes the running program its own worker: a front-end (`nyx`, `nyx-mcp`) that answers `--job FOLDER` with `worker::serve` calls this, so
    /// there is nothing else to build or to ship beside it. Never call it from a test: the program would be the test runner. False when the
    /// system does not say what the running program is.
    pub fn set_self_as_worker(&mut self, by_default: bool) -> bool {
        match std::env::current_exe() {
            Ok(exe) => {
                self.set_worker(exe, by_default);
                true
            }
            Err(_) => false,
        }
    }

    pub fn base_library(&self) -> &Arc<femcore::material::Library> {
        &self.base_library
    }

    pub fn base_library_hash(&self) -> &str {
        &self.base_library_hash
    }

    pub fn set_base_library_with_hash(&mut self, library: Arc<femcore::material::Library>, hash: String) {
        self.base_library_hash = hash;
        self.base_library = library;
    }

    pub(crate) fn set_base_library_arc(&mut self, library: Arc<femcore::material::Library>) {
        self.base_library_hash = hash_library(&library);
        self.base_library = library;
    }

    pub fn registry(&self) -> &Registry {
        &self.registry
    }

    /// Replaces the mesher (a front-end with its own mesher, or a test that counts or holds its calls). The mesh the engine holds is kept; the
    /// next one is built with the new mesher.
    pub fn set_mesher(&mut self, mesher: Arc<dyn Mesher>) {
        self.isolable = false;
        self.mesher = mesher;
    }

    pub fn project(&self) -> &Project {
        &self.project
    }

    pub fn jobs(&self) -> &JobRunner {
        &self.jobs
    }

    /// Names the workspace folder workflows are stored in. With `auto_store` the project is bound to a new workflow there at the first solve and
    /// every solve is recorded in its run table (using `workspace_origin`, defaulting to `ai`).
    pub fn set_workspace(&mut self, root: PathBuf, auto_store: bool) {
        self.workspace = Some(root);
        self.auto_store = auto_store;
    }

    /// Sets the workflow origin label (`"ai"`, `"cli"`, `"python"`, `"gui"`) recorded when `save_to_workspace` creates a workflow.
    pub fn set_workspace_origin(&mut self, origin: impl Into<String>) {
        self.workspace_origin = Some(origin.into());
    }

    /// Names the workflow folder reused or created inside the workspace (`--workflow NAME`).
    pub fn set_workflow_name(&mut self, name: Option<String>) {
        self.workflow_name = name.map(|s| s.trim().to_string()).filter(|s| !s.is_empty());
    }

    /// Marks whether this engine runs inside the headless CLI (`nyx run`), where sweep / `modes` solves default `store_fields` to `"none"`.
    pub fn set_headless_cli(&mut self, headless: bool) {
        self.headless_cli = headless;
    }

    /// Applies CLI-level `ProjectOutputConfig` overrides (`--store-fields`, `--keep-fields-last`, `--max-workspace-gb`).
    pub fn set_cli_output(&mut self, output: Option<crate::project::ProjectOutputConfig>) {
        self.cli_output = output;
    }

    /// Strips older `blobs/<rid>.h5` field files from the bound workflow, retaining the newest `keep_last` runs.
    pub fn retain_workflow_fields_last(&mut self, keep_last: usize) -> Result<usize, Error> {
        let Some(l) = self.link.as_mut() else {
            return Ok(0);
        };
        nyx_store::workspace::apply_retention_policy(
            &mut l.dir,
            Some(keep_last),
            None,
            None,
            nyx_store::util::now_secs(),
        )
        .map(|n| n as usize)
        .map_err(Error::invalid)
    }

    /// Returns the shared cooperative cancellation flag used to interrupt synchronous calls (`optimize_run`, `sensitivity_run`).
    pub fn cancel_token(&self) -> Arc<std::sync::atomic::AtomicBool> {
        self.cancel_flag.clone()
    }

    /// Requests cooperative cancellation for any active synchronous optimization/sensitivity call.
    pub fn request_cancel(&self) {
        self.cancel_flag.store(true, std::sync::atomic::Ordering::Release);
    }

    /// Clears the cooperative cancellation flag prior to starting a fresh call.
    pub fn clear_cancel(&self) {
        self.cancel_flag.store(false, std::sync::atomic::Ordering::Release);
    }

    /// What the physics of the project want the mesh to resolve, merged: the shortest wavelength of each region, the highest order and the
    /// largest headroom. `None` when the mesh is not sized from the physics (`physics_sizing` off) or no physics states a wave.
    pub fn sizing(&self) -> Option<Sizing> {
        if !self.project.mesh.physics_sizing {
            return None;
        }
        let lib = self.library().ok();
        let mut out = Sizing { order: 1, headroom: 1.0, wavelengths: BTreeMap::new() };
        for spec in &self.project.physics {
            let Some(p) = self.registry.get(&spec.physics) else { continue };
            let s = p.sizing(spec, lib.as_ref());
            out.order = out.order.max(s.order);
            out.headroom = out.headroom.max(s.headroom);
            for (region, lam) in s.wavelengths {
                let e = out.wavelengths.entry(region).or_insert(lam);
                *e = e.min(lam);
            }
        }
        (!out.wavelengths.is_empty()).then_some(out)
    }

    /// The hash of the geometry, the mesh settings and the sizing: what a mesh depends on.
    pub fn mesh_key(&self) -> String {
        let geom = crate::meshing::effective_geometry_for_mesh(&self.project, &self.project.mesh);
        let eff_mesh = crate::meshing::effective_mesh_settings(&self.project, &self.project.mesh);
        let v = if self.project.plc_assets.is_empty() {
            json!({ "geometry": geom.as_ref(), "mesh": eff_mesh.as_ref(), "sizing": self.sizing() })
        } else {
            json!({
                "geometry": geom.as_ref(),
                "plc_assets": self.project.plc_assets,
                "mesh": eff_mesh.as_ref(),
                "sizing": self.sizing()
            })
        };
        hash_of(&nyx_physics::canonical_json(&v).to_string())
    }

    /// The hash of the whole project. Staleness no longer uses it (`problem_key` does); it is kept for tools that want an identity of the whole
    /// project in this process (a cache key, ADR 64).
    pub fn stamp(&self) -> String {
        hash_of(&self.project.to_json())
    }

    /// What a result of `physics` depends on, as a cache key: the problem of that physics, the materials the project carries, the mesh key and the
    /// problem keys of the physics it takes fields from. Settings that do not change a result (the active physics, the title, plot settings) are
    /// not in it. `None` when the project has no problem for `physics`. Not an identity: the physics a solve was *chained* with is not part of it
    /// (`solve_run` with one physics runs without the fields of the others), see ADR 84.
    pub fn problem_key(&self, physics: &str) -> Option<String> {
        self.project.spec(physics)?;
        Some(self.key_of_project(&self.project, physics, &self.mesh_key(), &mut BTreeMap::new(), &mut vec![]))
    }

    /// The problem key of every physics of the project, with the mesh key computed once.
    pub fn problem_keys(&self) -> BTreeMap<String, String> {
        self.problem_keys_for(&self.project)
    }

    /// Computes problem keys for an arbitrary project snapshot (used when per-solve overrides mutate a clone).
    pub(crate) fn problem_keys_for(&self, project: &Project) -> BTreeMap<String, String> {
        let mesh = self.mesh_key();
        let mut memo = BTreeMap::new();
        for s in &project.physics {
            self.key_of_project(project, &s.physics, &mesh, &mut memo, &mut vec![]);
        }
        memo
    }

    fn key_of_project(
        &self,
        project: &Project,
        id: &str,
        mesh: &str,
        memo: &mut BTreeMap<String, String>,
        stack: &mut Vec<String>,
    ) -> String {
        if let Some(k) = memo.get(id) {
            return k.clone();
        }
        let (Some(spec), Some(me)) = (project.spec(id), self.registry.get(id)) else { return String::new() };
        if stack.iter().any(|s| s == id) {
            return String::new(); // a cycle: solving refuses it, the key only has to terminate
        }
        stack.push(id.to_string());
        let lib = self.library().ok();
        let mut from = std::collections::BTreeSet::new();
        for imp in me.study_imports(&spec.study.kind) {
            for other in &project.physics {
                if other.physics != id
                    && crate::solve::is_active_import_edge(&other.physics, &other.study.kind)
                    && self
                        .registry
                        .get(&other.physics)
                        .is_some_and(|q| q.spec_exports(other, lib.as_ref()).iter().any(|e| e.role == imp.role))
                {
                    from.insert(other.physics.clone());
                }
            }
        }
        let imports: BTreeMap<String, String> =
            from.into_iter().map(|o| (o.clone(), self.key_of_project(project, &o, mesh, memo, stack))).collect();
        stack.pop();
        let mut obj = serde_json::Map::new();
        obj.insert("physics".into(), json!(id));
        obj.insert("problem".into(), json!(spec));
        obj.insert("materials".into(), json!(project.materials));
        obj.insert("library".into(), json!(self.base_library_hash));
        obj.insert("mesh".into(), json!(mesh));
        // a physics meshed on its own depends on its own settings too (only present then, so other keys are unchanged)
        if project.has_own_mesh(id) {
            obj.insert("own_mesh".into(), json!(project.mesh_for(id)));
        }
        if project.strict_material_range {
            obj.insert("strict_material_range".into(), json!(true));
        }
        if let Some(cl) = &project.coupled_loop {
            obj.insert("coupled_loop".into(), json!(cl));
        }
        obj.insert("imports".into(), json!(imports));
        let v = serde_json::Value::Object(obj);
        let key = hash_of(&nyx_physics::canonical_json(&v).to_string());
        memo.insert(id.to_string(), key.clone());
        key
    }

    /// True when the result stored for `physics` was not made from the problem the project has now (or the project has no such problem any more).
    pub fn is_stale(&self, physics: &str) -> bool {
        match (self.results.get(physics), self.problem_key(physics)) {
            (Some(s), Some(k)) => s.key != k,
            _ => true,
        }
    }

    /// Seconds since the result of `physics` was stored.
    pub fn result_age(&self, physics: &str) -> Option<f64> {
        self.results.get(physics).map(|s| s.at.elapsed().as_secs_f64())
    }

    /// Replaces the project (a new one, or one just opened). The mesh, results, checks and store binding are cleared.
    pub fn set_project(&mut self, project: Project) {
        self.project = project;
        self.generation += 1;
        self.model = None;
        self.results.clear();
        self.saved_results.clear();
        self.checks.clear();
        self.link = None;
        self.last_results_h5 = None;
        self.stages.clear();
        self.sweep_previews.clear();
    }

    /// Validates and replaces or inserts the problem spec of `id` without JSON round-tripping.
    pub fn set_problem_typed(&mut self, id: &str, spec: nyx_physics::ProblemSpec) -> Result<(), Error> {
        let p = crate::physics_for(&self.registry, id)?;
        if spec.physics != id {
            return Err(Error::invalid(format!("the problem is for '{}', not '{id}'", spec.physics)));
        }
        if let Some(te) = spec.target_error {
            if !(te.is_finite() && te > 0.0) {
                return Err(Error::invalid("`target_error` must be a finite positive number"));
            }
        }
        let resolved = crate::project::resolve_spec_param_exprs(&self.project.geometry, &spec)?;
        nyx_physics::validate_spec(p, &resolved)?;
        match self.project.spec_mut(id) {
            Some(s) => *s = spec,
            None => {
                self.project.physics.push(spec);
                if self.project.active.is_none() {
                    self.project.active = Some(id.to_string());
                }
            }
        }
        Ok(())
    }

    /// True when the active project is marked ephemeral (`project_new(ephemeral=true)`), suppressing automatic workspace storage.
    pub fn is_ephemeral(&self) -> bool {
        self.project.ephemeral
    }

    pub(crate) fn should_auto_store(&self) -> bool {
        self.auto_store && !self.project.ephemeral && self.link.is_none() && self.workspace.is_some()
    }

    pub(crate) fn effective_workspace_root(&self) -> Option<PathBuf> {
        self.workspace.clone().or_else(|| {
            self.link.as_ref().and_then(|l| {
                let parent = l.dir.root.parent()?;
                if parent.file_name().is_some_and(|n| n == "workflows") {
                    parent.parent().map(PathBuf::from)
                } else {
                    Some(l.dir.root.clone())
                }
            })
        })
    }

    pub(crate) fn workspace_policy_snapshot(&self) -> Option<nyx_store::model::WorkspacePolicy> {
        let root = self.effective_workspace_root()?;
        nyx_store::workspace::Workspace::open(&root).ok().and_then(|ws| ws.load_policy().ok().flatten())
    }

    pub(crate) fn effective_output_project(&self, base: &Project, opts: Option<&QueueOpts>) -> Project {
        let mut p = base.clone();
        if let Some(ref cli) = self.cli_output {
            if cli.store_fields.is_some() {
                p.output.store_fields = cli.store_fields;
            }
            if cli.keep_fields_last.is_some() {
                p.output.keep_fields_last = cli.keep_fields_last;
            }
            if cli.max_workspace_gb.is_some() {
                p.output.max_workspace_gb = cli.max_workspace_gb;
            }
            if !cli.quota_policy.is_default() {
                p.output.quota_policy = cli.quota_policy;
            }
            if cli.verbose_log {
                p.output.verbose_log = true;
            }
        }
        if let Some(o) = opts {
            if o.store_fields.is_some() {
                p.output.store_fields = o.store_fields;
            }
            if o.store_field_names.is_some() {
                p.output.store_field_names = o.store_field_names.clone();
            }
            if o.store_field_domains.is_some() {
                p.output.store_field_domains = o.store_field_domains.clone();
            }
            if let Some(ex) = o.exclude_pml_fields {
                p.output.exclude_pml_fields = ex;
            }
        }
        p
    }

    pub(crate) fn targets_has_modes(project: &Project, targets: &[String]) -> bool {
        targets.iter().any(|code| {
            project.spec(code).is_some_and(|s| matches!(s.study.kind.as_str(), "modes" | "axisymmetric_modes"))
        })
    }

    pub(crate) fn check_workspace_quota(
        &self,
        output_project: &Project,
        targets: &[String],
        mut policy: crate::project::StoreFieldsPolicy,
    ) -> Result<(crate::project::StoreFieldsPolicy, Option<String>), Error> {
        use crate::project::{QuotaPolicy, StoreFieldsPolicy};
        if policy == StoreFieldsPolicy::None {
            return Ok((policy, None));
        }
        let Some(ws_root) = self.effective_workspace_root() else {
            return Ok((policy, None));
        };
        if self.link.is_none() && !self.should_auto_store() {
            return Ok((policy, None));
        }
        let Ok(ws) = nyx_store::workspace::Workspace::open(&ws_root) else {
            return Ok((policy, None));
        };
        let ws_policy = ws.load_policy().ok().flatten();
        let max_gb =
            output_project.output.max_workspace_gb.or_else(|| ws_policy.as_ref().and_then(|p| p.max_workspace_gb));
        let Some(gb) = max_gb else {
            return Ok((policy, None));
        };
        let qp = ws_policy
            .as_ref()
            .and_then(|p| p.quota_policy.as_deref().and_then(QuotaPolicy::parse))
            .filter(|_| output_project.output.quota_policy.is_default())
            .unwrap_or(output_project.output.quota_policy);
        let used = ws.disk_usage_bytes();
        let limit = (gb * 1_000_000_000.0) as u64;
        if used < limit {
            return Ok((policy, None));
        }
        match qp {
            QuotaPolicy::Error => Err(Error::invalid(format!(
                "quota_exceeded: workspace usage ({:.3} GB) reached max_workspace_gb ({gb:.3} GB)",
                used as f64 / 1e9
            ))),
            QuotaPolicy::Downgrade => {
                let may_have_extensions = targets.iter().any(|code| {
                    output_project
                        .spec(code)
                        .is_some_and(|s| matches!(s.study.kind.as_str(), "eme" | "driven" | "fdtd"))
                });
                let downgraded = if may_have_extensions { StoreFieldsPolicy::Scalars } else { StoreFieldsPolicy::None };
                let msg = format!(
                    "quota_exceeded: workspace usage ({:.3} GB) reached max_workspace_gb ({gb:.3} GB); downgrading store_fields from '{}' to '{}'",
                    used as f64 / 1e9,
                    policy.as_str(),
                    downgraded.as_str()
                );
                eprintln!("warning: {msg}");
                policy = downgraded;
                Ok((policy, Some(msg)))
            }
        }
    }

    /// The mesh if one has been built for the current geometry and settings.
    pub fn model(&self) -> Option<&Arc<MeshedModel>> {
        self.model.as_ref().filter(|(k, _)| *k == self.mesh_key()).map(|(_, m)| m)
    }

    /// The latest result of a physics and whether what it depends on has changed since (its problem key, not the whole project).
    pub fn result(&self, physics: &str) -> Option<(&Arc<SolveResult>, bool)> {
        let s = self.results.get(physics)?;
        Some((&s.result, self.is_stale(physics)))
    }

    /// The mesh the latest result of `physics` was solved on.
    pub fn result_model(&self, physics: &str) -> Option<&Arc<MeshedModel>> {
        Some(&self.results.get(physics)?.model)
    }

    /// Looks up a solved result by active physics id (`results`) or stashed slot name (`saved_results`).
    pub(crate) fn stored_result(&self, key: &str) -> Option<&Stored> {
        self.results.get(key).or_else(|| self.saved_results.get(key).map(|(s, _)| s))
    }

    /// Looks up a solved result and any stashed problem spec by active physics id or stashed slot name.
    pub(crate) fn stored_result_with_spec(&self, key: &str) -> Option<(&Stored, Option<&nyx_physics::ProblemSpec>)> {
        if let Some(s) = self.results.get(key) {
            return Some((s, self.project.spec(key)));
        }
        self.saved_results.get(key).map(|(s, spec)| (s, spec.as_ref()))
    }

    /// All available result keys: active physics ids followed by distinct stashed slot names.
    pub(crate) fn available_result_keys(&self) -> Vec<String> {
        let mut keys: Vec<String> = self.results.keys().cloned().collect();
        for slot in self.saved_results.keys() {
            if !self.results.contains_key(slot) {
                keys.push(slot.clone());
            }
        }
        keys
    }

    /// Formatted suffix listing currently solved or stashed result keys when non-empty.
    pub(crate) fn available_results_suffix(&self) -> String {
        let keys = self.available_result_keys();
        if keys.is_empty() {
            String::new()
        } else {
            format!(" (the results are: {})", keys.join(", "))
        }
    }

    /// Returns the stored active or stashed result for `key`, or a user-facing error naming available keys.
    pub(crate) fn require_stored_result(&self, key: &str) -> Result<&Stored, Error> {
        self.stored_result(key).ok_or_else(|| {
            Error::invalid(format!(
                "there is no result for '{key}' yet; solve first{}",
                self.available_results_suffix()
            ))
        })
    }

    /// Saves a named snapshot of the latest solved result (and its problem spec) of `physics`
    /// so later `analyse("optomechanics", ...)` calls can reference it via `optical_slot`, `stokes_slot`,
    /// or `mechanical_slot` after overwriting `physics` with another azimuthal order, wavevector, or backward mode.
    pub fn stash_result(&mut self, physics: &str, name: &str) -> Result<Value, Error> {
        let slot = name.trim();
        if slot.is_empty()
            || slot.len() > 64
            || !slot.chars().all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '-')
        {
            return Err(Error::invalid("stash_result 'name' must be 1..64 ASCII alphanumeric, '_', or '-' characters"));
        }
        let stored = self
            .results
            .get(physics)
            .ok_or_else(|| Error::invalid(format!("there is no result for '{physics}' yet; solve first")))?;
        let spec = self.project.spec(physics).cloned();
        let out = json!({
            "name": slot,
            "physics": physics,
            "study": stored.result.study,
            "solutions": stored.result.solutions.len(),
        });
        self.saved_results.insert(slot.to_string(), (stored.clone(), spec));
        Ok(out)
    }

    /// Collects non-stale upstream results already in `self.results` needed by `targets` (`P4-2`),
    /// returning `(seed_done, seed_models, upstream_used, warnings)`.
    pub(crate) fn collect_upstream_seeds(&self, project: &Project, targets: &[String]) -> UpstreamSeeds {
        let target_set: std::collections::BTreeSet<&str> = targets.iter().map(String::as_str).collect();
        let mut needed: Vec<(String, String, String)> = Vec::new(); // (upstream, downstream, role)
        let mut seen_pairs: std::collections::BTreeSet<(String, String)> = std::collections::BTreeSet::new();
        let mut frontier: Vec<String> = targets.to_vec();
        let mut visited: std::collections::BTreeSet<String> = targets.iter().cloned().collect();
        while let Some(cur) = frontier.pop() {
            let (Some(sp), Some(p)) = (project.spec(&cur), self.registry.get(&cur)) else { continue };
            for imp in p.study_imports(&sp.study.kind) {
                for other in &project.physics {
                    if other.physics == cur {
                        continue;
                    }
                    if !crate::solve::is_active_import_edge(&other.physics, &other.study.kind) {
                        continue;
                    }
                    let lib = self.library().ok();
                    let exports = self
                        .registry
                        .get(&other.physics)
                        .is_some_and(|q| q.spec_exports(other, lib.as_ref()).iter().any(|e| e.role == imp.role));
                    if exports {
                        if seen_pairs.insert((other.physics.clone(), cur.clone()))
                            && !target_set.contains(other.physics.as_str())
                        {
                            needed.push((other.physics.clone(), cur.clone(), imp.role.clone()));
                        }
                        if visited.insert(other.physics.clone()) {
                            frontier.push(other.physics.clone());
                        }
                    }
                }
            }
        }
        let mut seed_done = Vec::new();
        let mut seed_models = BTreeMap::new();
        let mut upstream_used = Vec::new();
        let mut warnings = Vec::new();
        let mut handled: std::collections::BTreeSet<String> = std::collections::BTreeSet::new();
        for (up, down, role) in needed {
            if !handled.insert(up.clone()) {
                continue;
            }
            if let Some(st) = self.results.get(&up) {
                if !self.is_stale(&up) {
                    seed_done.push((up.clone(), (*st.result).clone()));
                    seed_models.insert(up.clone(), st.model.clone());
                    upstream_used.push(up);
                } else {
                    warnings.push(format!(
                        "physics '{down}' imports '{role}' from '{up}', whose stored result is stale; solving '{down}' without fresh '{up}' input (solve '{up}' first or pass physics=['{up}', '{down}'])"
                    ));
                }
            } else {
                warnings.push(format!(
                    "physics '{down}' imports '{role}' from '{up}', which has no solved result in memory yet (solve '{up}' first or pass physics=['{up}', '{down}'])"
                ));
            }
        }
        (seed_done, seed_models, upstream_used, warnings)
    }

    #[cfg(feature = "hdf5")]
    pub(crate) fn install_seeded_results(&mut self, stored: &crate::h5io::Stored) -> Result<(), Error> {
        let ev = Arc::new(
            geom::eval::Evaluator::new()
                .eval_with_assets(&self.project.geometry, geom::eval::Tier::Complex, &self.project.plc_assets)
                .map_err(|e| Error::invalid(format!("seed geometry eval failed: {e}")))?,
        );
        let labels = Arc::new(ev.label_map().map_err(|e| Error::invalid(format!("seed label map failed: {e}")))?);
        let sweep_axis = self.project.mesh.sweep.as_ref().map(|_| self.project.mesh.resolved_sweep_axis());
        let primary_md = stored
            .mixed_mesh
            .clone()
            .unwrap_or_else(|| femcore::mesh::MixedDiscretisation::from_simplex_mesh(&stored.mesh).unwrap());
        let primary_model =
            Arc::new(MeshedModel::from_mixed_swept(primary_md, ev.clone(), (*labels).clone(), sweep_axis)?);
        let mk = self.mesh_key();
        let _ = self.model.get_or_insert_with(|| (mk, primary_model.clone()));
        let keys = self.problem_keys();
        for (code, res) in &stored.results {
            let model = if let Some(own_md) = stored.mixed_meshes.get(code) {
                Arc::new(MeshedModel::from_mixed_swept(own_md.clone(), ev.clone(), (*labels).clone(), sweep_axis)?)
            } else {
                primary_model.clone()
            };
            self.results.insert(
                code.clone(),
                Stored {
                    result: Arc::new(res.clone()),
                    key: keys.get(code).cloned().unwrap_or_default(),
                    job: 0,
                    at: Instant::now(),
                    model,
                    run: None,
                },
            );
        }
        Ok(())
    }

    // ----------------------------------------------------------------------------------------------------------------- jobs

    /// Starts meshing the project on a job (queued when the heavy lane is busy).
    pub fn start_mesh(&mut self) -> Result<JobId, Error> {
        self.start_mesh_with(&QueueOpts::default())
    }

    /// `start_mesh` with queue options.
    pub fn start_mesh_with(&mut self, opts: &QueueOpts) -> Result<JobId, Error> {
        self.project.geometry.validate().map_err(|e| Error::invalid(format!("geometry: {e}")))?;
        let key = self.mesh_key();
        let (mesher, geometry, plc_assets, settings, sizing) = (
            self.mesher.clone(),
            self.project.geometry.clone(),
            self.project.plc_assets.clone(),
            crate::meshing::effective_mesh_settings(&self.project, &self.project.mesh).into_owned(),
            self.sizing(),
        );
        let stages = self.stages.clone();
        let mesh_key = key.clone();
        let submit = self.submission("mesh", Lane::Heavy, opts, "mesh");
        let id = self.jobs.submit(submit, move |progress| {
            if progress.is_cancelled() {
                return Err(Error::Cancelled);
            }
            // the mesher checks the cancel flag between its passes and logs its stages, as a solve does
            let _installed = femcore::progress::install(&progress);
            if let Some(m) = stages.mesh(&mesh_key) {
                let _stage = femcore::progress::stage("mesh: the same mesh was built by an earlier request");
                return Ok(JobOutput::Mesh(m));
            }
            let m = Arc::new(if plc_assets.is_empty() {
                mesher.mesh(&geometry, &settings, sizing.as_ref())?
            } else {
                mesher.mesh_with_assets(&geometry, &plc_assets, &settings, sizing.as_ref())?
            });
            stages.put_mesh(&mesh_key, &m);
            Ok(JobOutput::Mesh(m))
        });
        self.pending.insert(id, Pending::Mesh { key, generation: self.generation });
        self.note_job(id, "mesh", vec![]);
        Ok(id)
    }

    /// Starts solving `targets` (default: the active physics, else all) on a job. The mesh is built inside the job when none is current.
    pub fn start_solve(&mut self, targets: Option<Vec<String>>) -> Result<JobId, Error> {
        self.start_solve_with(targets, &QueueOpts::default())
    }

    /// `start_solve` with queue options. The job waits in the queue while the heavy lane is busy; it carries a frozen copy of the project.
    pub fn start_solve_with(&mut self, targets: Option<Vec<String>>, opts: &QueueOpts) -> Result<JobId, Error> {
        self.submit_solve(None, targets, opts, Purpose::Current)
    }

    /// The one place a solve is submitted. `src` is the engine whose project is solved (a point of a sweep is a scratch engine with the point's
    /// edits applied; `None` is this engine). The job is always run and queued by this engine.
    pub(crate) fn submit_solve(
        &mut self,
        src: Option<&Engine>,
        targets: Option<Vec<String>>,
        opts: &QueueOpts,
        purpose: Purpose,
    ) -> Result<JobId, Error> {
        if self.isolate_locked {
            if opts.isolate == Some(false) {
                return Err(Error::invalid("worker isolation is locked: `isolate: false` is refused"));
            }
            if opts.shared == Some(false) {
                return Err(Error::invalid("worker isolation is locked: `shared: false` is refused"));
            }
            if opts.force {
                return Err(Error::invalid("worker isolation is locked: `force: true` is refused"));
            }
        }
        let lane_key = |t: &[String]| match purpose {
            Purpose::Current => format!("solve {}", t.join(",")),
            Purpose::Point { sweep, index } => format!("sweep {sweep} point {index}"),
        };
        {
            let s = src.unwrap_or(&*self);
            if s.project.physics.is_empty() {
                return Err(Error::invalid("the project has no physics; add one first (add_physics)"));
            }
            s.project.check(&s.registry)?;
        }
        let targets_pre = {
            let s = src.unwrap_or(&*self);
            targets.clone().unwrap_or_else(|| s.default_targets())
        };
        let is_sweep_pre = matches!(purpose, Purpose::Point { .. });
        let ws_policy_pre = self.workspace_policy_snapshot();
        let pre_project = {
            let s = src.unwrap_or(&*self);
            self.effective_output_project(&s.project, Some(opts))
        };
        let resolved_store_fields = crate::store_link::resolve_store_fields_policy(
            &pre_project,
            opts.store_fields,
            ws_policy_pre.as_ref(),
            is_sweep_pre,
            self.headless_cli,
            Self::targets_has_modes(&pre_project, &targets_pre),
            opts.save_fields,
        );
        let (store_fields, quota_warn) =
            self.check_workspace_quota(&pre_project, &targets_pre, resolved_store_fields)?;
        if matches!(purpose, Purpose::Current) && self.should_auto_store() {
            self.save_to_workspace(None)?;
        }
        let s = src.unwrap_or(&*self);
        let targets = targets.unwrap_or_else(|| s.default_targets());
        for t in &targets {
            if s.project.spec(t).is_none() {
                return Err(Error::invalid(format!("the project has no problem for '{t}'")));
            }
        }
        crate::queue::validate_post_analyses(&opts.post_analyses)?;
        let wait_timeout =
            crate::estimate::resolve_memory_wait_timeout(opts.memory_wait_timeout_s, self.memory_wait_timeout)?;
        let (registry, mesher, mut project, sizing) =
            (s.registry.clone(), s.mesher.clone(), self.effective_output_project(&s.project, Some(opts)), s.sizing());
        if let Some(strict) = opts.strict_material_range {
            project.strict_material_range = strict;
        }
        let (key, keys) = (s.mesh_key(), s.problem_keys_for(&project));
        let base_library = s.base_library().clone();
        let library = s.library()?;
        // a point of a sweep has its own geometry and mesh settings: it never takes the mesh this engine holds;
        // an AMR solve (`adapt_passes > 1`) also starts from the unadapted initial mesh rather than a prior adapted one
        let cached = if matches!(purpose, Purpose::Current) && !crate::amr::project_uses_amr(&project, &targets) {
            let chain_mesh_free = crate::solve::targets_all_mesh_free_planar(&project, &targets);
            s.model().filter(|m| !m.is_amr_adapted() && (m.mesh().n_cells() > 0 || chain_mesh_free)).cloned()
        } else {
            None
        };
        let stages = self.stages.clone();
        let (mesh_key, solve_keys) = (key.clone(), keys.clone());
        let label = match purpose {
            Purpose::Current => format!("solve {}", targets.join(", ")),
            Purpose::Point { sweep, index } => format!("sweep {sweep} point {index}: {}", targets.join(", ")),
        };
        // handed to the queue of the workspace (Q3)? Then it is isolated too: the queue worker's child solves it
        let shared_q =
            match opts.shared {
                Some(true) => Some(self.shared().ok_or_else(|| {
                    Error::invalid("`shared` needs a workspace folder (the shared queue lives in it)")
                })?),
                Some(false) => None,
                None if self.shared_default => self.shared(),
                None => None,
            };
        let explicit_shared = opts.shared == Some(true);
        let lane = if shared_q.is_some() { Lane::Shared } else { Lane::Heavy };
        let mut submit = self.submission(&label, lane, opts, &lane_key(&targets));
        if shared_q.is_some() {
            // the hold is the item's (a held item stays in the folder until released); the job itself only waits for it
            submit.hold = false;
        }
        let chain = targets.clone();
        let save_fields = opts.save_fields;
        let retain_amr_data = opts.retain_amr_data || project.mesh.retain_amr_data;
        let post_analyses = opts.post_analyses.clone();
        // in a worker process (P4)? the library the worker is given is the one this job would have used
        // asked for in the request, it must be possible or the request fails with the reason; only by the engine's default, a solve that cannot
        // be isolated (no worker, another registry or mesher, no HDF5) runs in this process as before
        let explicit_isolate = opts.isolate;
        let isolate_locked = self.isolate_locked;
        let explicit = self.isolate_locked || opts.isolate == Some(true) || explicit_shared;
        let job_root = self.job_root();
        let (seed_done, seed_models, upstream_used, mut seed_warnings) = s.collect_upstream_seeds(&project, &targets);
        if let Some(qw) = quota_warn {
            if !seed_warnings.contains(&qw) {
                seed_warnings.push(qw);
            }
        }
        let seed_bundle = if !seed_done.is_empty() {
            let primary_m =
                cached.clone().or_else(|| seed_models.values().next().cloned()).and_then(|m| m.try_mixed_mesh().ok());
            primary_m.map(|primary_mesh| {
                let mut own_meshes = BTreeMap::new();
                for (code, res) in &seed_done {
                    if let Some(m) = seed_models.get(code) {
                        let md = m.result_mixed_mesh(res);
                        if project.has_own_mesh(code) || !crate::worker::same_mixed_mesh(&md, &primary_mesh) {
                            own_meshes.insert(code.clone(), (*md).clone());
                        }
                    }
                }
                Arc::new(crate::worker::SeedBundle {
                    project: project.clone(),
                    primary_mesh: (*primary_mesh).clone(),
                    own_meshes,
                    results: seed_done.clone(),
                })
            })
        } else {
            None
        };
        let remote = if self.isolate_locked || shared_q.is_some() || opts.isolate.unwrap_or(self.isolate_default) {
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
                (None, Some(worker)) => Some(crate::worker::RemoteSpec {
                    worker,
                    project_json: project.to_json(),
                    materials: crate::worker::material_texts_for_project(&project, &library),
                    targets: targets.clone(),
                    warm: None,
                    save_fields,
                    post_analyses: post_analyses.clone(),
                    retain_amr_data,
                    path_roots: self.path_roots.clone(),
                    job_root,
                    seed: seed_bundle,
                }),
                (Some(why), _) if explicit => return Err(Error::invalid(format!("`isolate` is not possible: {why}"))),
                _ => None,
            }
        } else {
            None
        };
        let remote = remote.map(|spec| (spec, self.worker_pool.clone()));
        // a solve that could not be isolated stays in this process even when the queue is the default
        let shared = shared_q
            .zip(remote.clone().map(|(s, _)| s))
            .map(|(q, spec)| (q, spec, self.worker.clone().unwrap_or_default()));
        let (own_items, gate) = (self.shared_own.clone(), self.mesh_gate.clone());
        let shared_id: Arc<std::sync::Mutex<Option<String>>> = Default::default();
        let (owner, session, priority, stamp_now) =
            (submit.owner.clone(), self.session.clone(), submit.priority, self.stamp());
        let hold_item = opts.hold;
        // a point of a warm sweep (P5b): a point that waits for its predecessor does so only in the shared lane, where it holds nothing
        let warm_link = opts.warm.clone();
        let jobs_handle = self.jobs.clone();
        let estimate_slot: Arc<std::sync::Mutex<Option<crate::estimate::Estimate>>> = Default::default();
        let (history, probe, memory_ceiling, force, slot) =
            (self.history.clone(), self.memory_probe.clone(), self.memory_ceiling, opts.force, estimate_slot.clone());
        let slot_id = shared_id.clone();
        let used_shared = shared.is_some();
        let id = if let Some((q, spec, program)) = shared {
            let mut sm = SharedSolve {
                phase: SharedPhase::Init,
                _cell_guard: None,
                cached,
                stages,
                mesh_key,
                gate,
                mesher,
                project: project.clone(),
                sizing,
                history,
                probe,
                memory_ceiling,
                chain,
                slot,
                warm_link,
                jobs_handle,
                registry,
                solve_keys,
                save_fields,
                post_analyses,
                wait_timeout,
                q,
                spec,
                program,
                owner,
                session,
                priority,
                label,
                stamp_now,
                hold_item,
                force,
                slot_id,
                own_items,
            };
            self.jobs.submit_polled(submit, move |progress| sm.tick(progress))
        } else {
            let project = project.clone();
            self.jobs.submit(submit, move |progress| {
                // the mesh: the one the engine held when the request was made, else one an earlier request built, else built here
                let mut model = resolve_solve_mesh(
                    cached, &stages, &mesh_key, None, &mesher, &project, &sizing, &chain, &progress,
                )?;
                if model.mesh().n_cells() > 0 {
                    stages.put_mesh(&mesh_key, &model);
                }
                // what this solve is expected to cost, from the solves this machine has run; else an analytical cold-start guard
                let chain_key = crate::estimate::chain_key_for_project(&project, &chain);
                let chain_order = crate::estimate::chain_order_for_project(&project, &chain);
                let est = history.estimate_for_order(
                    &chain_key,
                    model.mesh().dim() as u8,
                    model.mesh().n_cells() as u64,
                    chain_order,
                );
                if let Some(est) = &est {
                    *slot.lock().expect("estimate") = Some(est.clone());
                    crate::estimate::admit_with_ceiling(est, force, &probe, &progress, wait_timeout, memory_ceiling)?;
                } else if let Some(cold) =
                    crate::estimate::analytical_cold_start_estimate(&project, &chain, model.mesh())
                {
                    crate::estimate::admit_cold_start(&cold, force, &probe, &progress, memory_ceiling)?;
                }
                // what a warm sweep hands from one point to the next: the cell is filled when this job ends, however it ends
                let _cell_guard = warm_link.as_ref().map(|l| l.guard());
                let resolved = match &warm_link {
                    Some(l) => Some(l.resolve(&jobs_handle, false, &progress)?),
                    None => None,
                };
                let mut warm_done: Option<crate::reuse::WarmDone> = None;
                let own_models: BTreeMap<String, Arc<MeshedModel>>;
                let run_in_worker = remote.as_ref().filter(|_| {
                    !can_use_local_fast_path(&project, &chain, model.mesh(), isolate_locked, explicit_isolate)
                });
                let (results, failed, worker, fields_saved, post_out, staged_h5) = match run_in_worker {
                    None => {
                        let base = model.clone();
                        let need_cell_fields_for_post = !post_analyses.is_empty();
                        let run = |progress: Arc<femcore::progress::Progress>| {
                            let out = crate::solve::run_chain_models_seeded_opts(
                                &registry,
                                &project,
                                base.clone(),
                                &chain,
                                &library,
                                progress,
                                retain_amr_data,
                                save_fields,
                                need_cell_fields_for_post,
                                mesher.as_ref(),
                                seed_done.clone(),
                                seed_models.clone(),
                            );
                            (out.model, out.results, out.failed, out.models)
                        };
                        let (next_model, mut r, f, models) = match &resolved {
                            Some(rs) => {
                                let (out, wd) = crate::reuse::with_context(rs, || run(progress));
                                warm_done = Some(wd);
                                out
                            }
                            None => run(progress),
                        };
                        model = next_model;
                        // the physics meshed on their own keep their own mesh (ADR 135); the others are stored on the project mesh
                        own_models = models.into_iter().filter(|(code, _)| project.has_own_mesh(code)).collect();
                        let mut pa_out = Vec::new();
                        if f.is_none() && !post_analyses.is_empty() {
                            let mut tmp = Engine::with(registry.clone(), mesher.clone());
                            tmp.set_base_library_arc(base_library.clone());
                            tmp.project = project.clone();
                            tmp.model = Some((mesh_key.clone(), model.clone()));
                            let at_now = Instant::now();
                            for res in std::mem::take(&mut r) {
                                let p_code = res.physics.clone();
                                let k_code = solve_keys.get(&p_code).cloned().unwrap_or_default();
                                let on = own_models.get(&p_code).cloned().unwrap_or_else(|| model.clone());
                                tmp.results.insert(
                                    p_code,
                                    Stored {
                                        result: Arc::new(res),
                                        key: k_code,
                                        job: 0,
                                        at: at_now,
                                        model: on,
                                        run: None,
                                    },
                                );
                            }
                            let pa_res = tmp.run_post_analyses(&post_analyses, &chain);
                            let mut restored: Vec<SolveResult> = tmp
                                .results
                                .into_values()
                                .map(|st| Arc::try_unwrap(st.result).unwrap_or_else(|a| (*a).clone()))
                                .collect();
                            let order: Vec<String> = crate::solve::project_solve_order(
                                &registry,
                                &project,
                                None,
                                &chain.iter().map(String::as_str).collect::<Vec<_>>(),
                            )
                            .unwrap_or_else(|_| chain.clone());
                            restored
                                .sort_by_key(|res| order.iter().position(|o| o == &res.physics).unwrap_or(usize::MAX));
                            r = restored;
                            pa_out = pa_res?;
                        }
                        if !save_fields {
                            for res in &mut r {
                                for sol in &mut res.solutions {
                                    sol.fields.clear();
                                    sol.fields.shrink_to_fit();
                                    sol.cell_fields.clear();
                                    sol.cell_fields.shrink_to_fit();
                                }
                            }
                        }
                        (r, f, None, save_fields, pa_out, None)
                    }
                    Some((spec, pool)) => {
                        let mut spec_w = spec.clone();
                        if let Some(rs) = &resolved {
                            spec_w.warm = Some(crate::worker::WarmIo { input: rs.bytes.clone() });
                        }
                        let done = crate::worker::run_remote_pooled(pool, &spec_w, &progress)?;
                        if resolved.is_some() {
                            warm_done = Some(crate::reuse::WarmDone {
                                bytes: done.warm_out.clone().map(Arc::new),
                                calls: done.warm_calls.clone(),
                            });
                        }
                        let (next_model, own_m, r, f, w, fs, pa, staged_h5) =
                            apply_remote_done(done, model, &registry, &project, &chain, &progress)?;
                        model = next_model;
                        own_models = own_m;
                        (r, f, w, fs, pa, staged_h5)
                    }
                };
                finish_solved(
                    model,
                    own_models,
                    results,
                    failed,
                    worker,
                    fields_saved,
                    post_out,
                    staged_h5,
                    &stages,
                    &solve_keys,
                    &chain,
                    &warm_link,
                    resolved.as_ref(),
                    warm_done,
                )
            })
        };
        match purpose {
            Purpose::Current => {
                self.pending.insert(
                    id,
                    Pending::Solve {
                        key,
                        keys,
                        project: Box::new(project),
                        generation: self.generation,
                        upstream_used,
                        warnings: seed_warnings,
                        store_fields,
                    },
                );
                self.note_job_estimate(id, "solve", targets, estimate_slot);
                self.note_shared(id, used_shared.then_some(shared_id));
            }
            Purpose::Point { sweep, index } => {
                self.pending.insert(id, Pending::Point { sweep, index, project: Box::new(project), store_fields });
                self.note_job_estimate(id, "sweep", targets, estimate_slot);
                self.note_shared(id, used_shared.then_some(shared_id));
            }
        }
        Ok(id)
    }

    /// Writes a solve into the queue of the workspace and leaves it there: nothing of this engine waits for it, so closing the front-end (or the
    /// script) that wrote it changes nothing. The answer is the item (`shared_id`); its results are the file `results` names, which
    /// `open_results` reads, once the item is `done`. A queue worker is started when none runs. Needs a worker program and a build with HDF5.
    #[cfg(feature = "hdf5")]
    pub fn queue_detached(&mut self, targets: Option<Vec<String>>, opts: &QueueOpts) -> Result<Value, Error> {
        if self.isolate_locked {
            if opts.isolate == Some(false) {
                return Err(Error::invalid("worker isolation is locked: `isolate: false` is refused"));
            }
            if opts.shared == Some(false) {
                return Err(Error::invalid("worker isolation is locked: `shared: false` is refused"));
            }
            if opts.force {
                return Err(Error::invalid("worker isolation is locked: `force: true` is refused"));
            }
        }
        let q = self
            .shared()
            .ok_or_else(|| Error::invalid("`detached` needs a workspace folder (the shared queue lives in it)"))?;
        let Some(worker) = self.worker.clone() else {
            return Err(Error::invalid(
                "this engine has no worker program (`Engine::set_worker`), which the queue worker's solvers need",
            ));
        };
        if !self.isolable {
            return Err(Error::invalid(
                "this engine has a registry or mesher of its own, which a queue worker cannot rebuild",
            ));
        }
        if self.project.physics.is_empty() {
            return Err(Error::invalid("the project has no physics; add one first (add_physics)"));
        }
        self.project.check(&self.registry)?;
        let targets = targets.unwrap_or_else(|| self.default_targets());
        for t in &targets {
            if self.project.spec(t).is_none() {
                return Err(Error::invalid(format!("the project has no problem for '{t}'")));
            }
        }
        crate::queue::validate_post_analyses(&opts.post_analyses)?;
        let wait_timeout =
            crate::estimate::resolve_memory_wait_timeout(opts.memory_wait_timeout_s, self.memory_wait_timeout)?;
        let library = self.library()?;
        let spec = crate::worker::RemoteSpec {
            worker: worker.clone(),
            project_json: self.project.to_json(),
            materials: crate::worker::material_texts(&library),
            targets: targets.clone(),
            warm: None,
            save_fields: opts.save_fields,
            post_analyses: opts.post_analyses.clone(),
            retain_amr_data: opts.retain_amr_data || self.project.mesh.retain_amr_data,
            path_roots: self.path_roots.clone(),
            job_root: None,
            seed: None,
        };
        let item = crate::shared_queue::NewItem {
            owner: self.owner.clone(),
            session: self.session.clone(),
            priority: opts.priority.unwrap_or(if self.owner == "gui" { 1 } else { 2 }),
            label: format!("solve {}", targets.join(", ")),
            stamp: self.stamp(),
            hold: opts.hold,
            force: opts.force,
            chain_key: None,
            mesh_dim: None,
            mesh_cells: None,
            estimate: None,
            save_fields: opts.save_fields,
            post_analyses: opts.post_analyses.clone(),
            memory_wait_timeout_s: wait_timeout,
        };
        let id = q.submit(&item, &spec)?;
        q.ensure_runner(&worker)?;
        Ok(q.item(&id).map(|i| i.to_json(&q)).unwrap_or_else(|| json!({ "shared_id": id })))
    }

    #[cfg(not(feature = "hdf5"))]
    pub fn queue_detached(&mut self, _targets: Option<Vec<String>>, _opts: &QueueOpts) -> Result<Value, Error> {
        Err(Error::Unsupported(
            "this build has no HDF5 support, which the queue worker's solvers need to hand their results back".into(),
        ))
    }

    /// Starts a mesh convergence check (two solves, the second on a finer mesh) on a job. Both solves run on the job's thread under its progress,
    /// as two stages, so the check shows in `job_list`, reports where it is and can be cancelled.
    pub fn start_convergence(&mut self, physics: &str, factor: f64, tolerance: Option<f64>) -> Result<JobId, Error> {
        self.start_convergence_with(physics, factor, tolerance, &QueueOpts::default())
    }

    /// `start_convergence` with queue options. When the solve of `physics` alone on the present mesh was done already by an earlier request, the
    /// check uses its numbers and solves only the finer mesh.
    pub fn start_convergence_with(
        &mut self,
        physics: &str,
        factor: f64,
        tolerance: Option<f64>,
        opts: &QueueOpts,
    ) -> Result<JobId, Error> {
        self.start_convergence_matched(physics, factor, tolerance, &crate::convergence::Matching::Index, opts)
    }

    /// `start_convergence_with` with the modes of the two meshes paired as `matching` says (ADR 80); anything but the default pairing solves the
    /// present mesh again, because the cache keeps the numbers of a solve and not its solutions.
    pub fn start_convergence_matched(
        &mut self,
        physics: &str,
        factor: f64,
        tolerance: Option<f64>,
        matching: &crate::convergence::Matching,
        opts: &QueueOpts,
    ) -> Result<JobId, Error> {
        self.start_convergence_limited(
            physics,
            factor,
            tolerance,
            matching,
            opts,
            crate::convergence::Limits::default(),
        )
    }

    /// `start_convergence_matched` that refuses, before any solve, a check whose finer mesh has more cells than `limits.max_cells` or is estimated
    /// to take longer than `limits.max_seconds` (L3).
    pub fn start_convergence_limited(
        &mut self,
        physics: &str,
        factor: f64,
        tolerance: Option<f64>,
        matching: &crate::convergence::Matching,
        opts: &QueueOpts,
        mut limits: crate::convergence::Limits,
    ) -> Result<JobId, Error> {
        if self.isolate_locked {
            if opts.isolate == Some(false) || limits.isolate == Some(false) {
                return Err(Error::invalid("worker isolation is locked: `isolate: false` is refused"));
            }
            if opts.shared == Some(false) {
                return Err(Error::invalid("worker isolation is locked: `shared: false` is refused"));
            }
            if opts.force || limits.force {
                return Err(Error::invalid("worker isolation is locked: `force: true` is refused"));
            }
            limits.isolate = Some(true);
            limits.force = false;
        }
        if !(factor.is_finite() && factor > 0.0 && factor != 1.0) {
            return Err(Error::invalid(
                "`factor` is the ratio of the comparison element size to the present one: positive and not 1 (0.6 refines, 1.5 coarsens)",
            ));
        }
        limits.validate()?;
        if self.project.spec(physics).is_none() {
            return Err(Error::invalid(format!("the project has no problem for '{physics}'")));
        }
        let mut job = self.convergence_job().with_limits(limits);
        // the coarse solve of the check is the solve of this physics alone on the present mesh: its key is the problem key and that chain
        job.reuse = self.problem_key(physics).map(|k| (self.stages.clone(), solve_key(&k, &[physics.to_string()])));
        job.present_residual =
            self.results.get(physics).and_then(|s| s.result.diagnostics.as_ref().map(|d| d.max_algebraic_residual));
        let (physics, matching) = (physics.to_string(), matching.clone());
        let key = self.problem_key(&physics).unwrap_or_default();
        let submit =
            self.submission(&format!("convergence {physics}"), Lane::Heavy, opts, &format!("convergence {physics}"));
        let name = physics.clone();
        let id = self.jobs.submit(submit, move |progress| {
            job.run_with(&progress, &physics, factor, tolerance, &matching).map(JobOutput::Convergence)
        });
        self.pending.insert(id, Pending::Convergence { physics: name.clone(), key });
        self.note_job(id, "convergence", vec![name]);
        Ok(id)
    }

    /// Starts reading a results file, meshing its project again and checking the mesh against the stored one, on a job. The engine is not touched
    /// until the job is applied; then the file's project replaces the project and its results become the latest results.
    pub fn start_open_results(&mut self, path: &str) -> Result<JobId, Error> {
        let confined = crate::path_guard::check_path(&self.path_roots, "open_results", "path", path)?;
        let (registry, mesher, library, path) = (
            self.registry.clone(),
            self.mesher.clone(),
            self.base_library().clone(),
            confined.to_string_lossy().into_owned(),
        );
        let submit = self.submission("open results", Lane::Heavy, &QueueOpts::default(), "open results");
        let id = self.jobs.submit(submit, move |progress| {
            crate::results_file::read_and_mesh(&registry, &mesher, &library, &path, &progress)
                .map(|o| JobOutput::Opened(Box::new(o)))
        });
        self.pending.insert(id, Pending::Open);
        self.note_job(id, "open", vec![]);
        Ok(id)
    }

    /// Starts writing the results the engine holds now (the project, the mesh and the latest result of every physics) into an HDF5 file on a job.
    /// What is written is the snapshot of this moment, whatever the engine does next. The file appears under its name only when it is complete.
    pub fn start_export_results(&mut self, path: &str, parallel: bool) -> Result<JobId, Error> {
        self.start_export_results_with_xdmf(path, parallel, false)
    }

    pub fn start_export_results_with_xdmf(
        &mut self,
        path: &str,
        parallel: bool,
        write_xdmf: bool,
    ) -> Result<JobId, Error> {
        let confined = crate::path_guard::check_path(&self.path_roots, "export_results", "path", path)?;
        if write_xdmf && !self.path_roots.is_empty() {
            let xdmf_cand = confined.with_extension("xdmf");
            let xdmf_str = xdmf_cand
                .to_str()
                .ok_or_else(|| Error::invalid("export_results: derived XDMF path is not valid UTF-8"))?;
            crate::path_guard::check_path(&self.path_roots, "export_results", "path", xdmf_str)?;
        }
        let snapshot = self.results_snapshot()?;
        let path = confined.to_string_lossy().into_owned();
        let path_roots = self.path_roots.clone();
        // writing a file is the light lane: it runs beside a solve and never waits for one
        let submit = self.submission("write results", Lane::Light, &QueueOpts::default(), "write results");
        let id = self.jobs.submit(submit, move |progress| {
            if progress.is_cancelled() {
                return Err(Error::Cancelled);
            }
            let _stage = femcore::progress::stage("writing the results file");
            crate::results_file::write_snapshot_confined(&snapshot, &path, parallel, true, write_xdmf, &path_roots)
                .map(JobOutput::Exported)
        });
        self.pending.insert(id, Pending::Export);
        self.note_job(id, "export", vec![]);
        Ok(id)
    }

    /// Takes the finished jobs and applies them: the mesh and results become current, a solve is recorded in the run table when the project
    /// is bound to a workflow. Returns what each job came to. A front-end calls this on every repaint.
    pub fn poll(&mut self) -> Vec<(JobId, Result<Value, Error>)> {
        let ids: Vec<JobId> = self.pending.keys().copied().collect();
        let mut out = vec![];
        for id in ids {
            if let Some(outcome) = self.jobs.try_take(id) {
                out.push((id, self.apply(id, outcome)));
            }
        }
        out
    }

    /// Why a queued job cannot start however long it is waited for (it is held, or the queue is paused); `None` for a job that is running or
    /// will start, and for a finished one. A host that polls a job instead of blocking on it asks, so that it does not poll for ever.
    pub fn job_blocked(&self, id: JobId) -> Option<&'static str> {
        self.jobs.blocked(id).or_else(|| self.shared_blocked(id))
    }

    /// Why a job that waits in the workspace queue cannot start however long it is waited for: its item is held, or the queue is paused.
    fn shared_blocked(&self, id: JobId) -> Option<&'static str> {
        let (q, sid) = (self.shared()?, self.shared_of_job(id)?);
        let item = q.item(&sid)?;
        if item.state.is_some() {
            return None;
        }
        if item.held {
            Some("its item is held in the workspace queue (release it with queue_release, or wait with a timeout_s)")
        } else if q.paused() {
            Some("the workspace queue is paused (resume it with queue_resume, or wait with a timeout_s)")
        } else {
            None
        }
    }

    /// Waits for a job and applies it.
    pub fn wait(&mut self, id: JobId) -> Result<Value, Error> {
        if !self.pending.contains_key(&id) {
            return Err(Error::invalid(format!(
                "job {id} is not waiting to be applied (it was applied already, or there is no such job)"
            )));
        }
        // a wait with no timeout on a job that cannot start would never return (and a host that answers one call at a time could never send the
        // call that frees it)
        if let Some(why) = self.job_blocked(id) {
            return Err(Error::invalid(format!("job {id} cannot start: {why}")));
        }
        let mut progress_state = ProgressStreamState::default();
        let outcome = loop {
            if self.cancel_flag.load(std::sync::atomic::Ordering::Acquire) {
                let _ = self.jobs.cancel(id);
            }
            self.stream_job_progress(id, &mut progress_state);
            if let Some(res) = self.jobs.wait_timeout(id, std::time::Duration::from_millis(25)) {
                break res;
            }
        };
        self.stream_job_progress(id, &mut progress_state);
        self.apply(id, outcome)
    }

    /// Polls `id` for at most `timeout` and applies its result once complete; returns `None` while still open.
    pub(crate) fn wait_step(&mut self, id: JobId, timeout: std::time::Duration) -> Option<Result<Value, Error>> {
        if !self.pending.contains_key(&id) {
            return Some(Err(Error::invalid(format!(
                "job {id} is not waiting to be applied (it was applied already, or there is no such job)"
            ))));
        }
        if let Some(why) = self.job_blocked(id) {
            return Some(Err(Error::invalid(format!("job {id} cannot start: {why}"))));
        }
        self.jobs.wait_timeout(id, timeout).map(|outcome| self.apply(id, outcome))
    }

    pub(crate) fn apply(&mut self, id: JobId, outcome: Result<JobOutput, Error>) -> Result<Value, Error> {
        let pending = self.pending.remove(&id).expect("a pending job");
        let seconds = self.jobs.info(id).map(|i| i.seconds).unwrap_or(0.0);
        match (pending, outcome) {
            (Pending::Mesh { key, generation }, Ok(JobOutput::Mesh(m))) => {
                let info = m.info();
                let mut warnings = m.warnings();
                if generation != self.generation {
                    return Err(Error::invalid(
                        "the project was replaced while the mesh was built; the mesh was dropped",
                    ));
                }
                let (cells, dim) = (m.mesh().n_cells() as u64, m.mesh().dim() as u8);
                if dim == 3 && self.project.mesh.adapt_scale.is_some() && !self.project.mesh.physics_sizing {
                    warnings.push(
                        "3D adaptive meshing warning: `adapt_scale` in 3D runs iterative tetrahedral metric adaptation (~70x slower than the default 3D mesher); prefer `add_size` without `adapt_scale` in 3D (`adapt_scale` is primarily for 2D)".into(),
                    );
                }
                let targets = self.default_targets();
                let est_dofs = estimated_dofs_for_mesh(&self.project, &targets, m.mesh());
                if let Some(dofs) = est_dofs.filter(|&d| d > 100_000) {
                    let cold = crate::estimate::analytical_cold_start_estimate(&self.project, &targets, m.mesh());
                    let msg = match cold {
                        Some(ref c) if !c.is_direct_lu => {
                            let est_gb = (c.typical_bytes as f64) / 1e9;
                            let kb_per_dof = c.bytes_per_dof_typical / 1_000;
                            let lu_gb = (dofs as f64) * 80.0e-6;
                            format!(
                                "large problem warning: estimated ~{dofs} DOFs ({}: typically ~{est_gb:.1} GB RAM (~{kb_per_dof} kB/dof) vs ~{lu_gb:.1} GB at ~80 kB/dof direct sparse LU) — consider order=1, coarsening mesh, or symmetry planes",
                                c.solver_path
                            )
                        }
                        Some(ref c) => {
                            let est_gb = (dofs as f64) * 80.0e-6;
                            format!(
                                "large problem warning: estimated ~{dofs} DOFs ({}); direct sparse LU typically uses ~{est_gb:.1} GB RAM (~80 kB/dof) — consider order=1, mixed_fp32, iterative solvers (ams_jd / amg_lobpcg), or symmetry planes",
                                c.solver_path
                            )
                        }
                        None => {
                            let est_gb = (dofs as f64) * 80.0e-6;
                            format!(
                                "large problem warning: estimated ~{dofs} DOFs; direct sparse LU typically uses ~{est_gb:.1} GB RAM (~80 kB/dof) — consider order=1, mixed_fp32, iterative solvers (ams_jd / amg_lobpcg), or symmetry planes"
                            )
                        }
                    };
                    warnings.push(msg);
                }
                let ev = Arc::clone(m.evaluated());
                let current = self.install_model(key, m);
                // what a solve on this mesh is expected to cost, so a script can decide before it starts one (L3)
                let cost = self.cost_json(&targets, dim, cells);
                let lib = self.library().ok();
                let opts = crate::lint::lint_options_for_project(&self.project, &ev);
                let lint = crate::lint::lint_project(&self.project, &ev, &self.registry, lib.as_deref(), &opts);
                let mut out = json!({
                    "job": id,
                    "state": "done",
                    "mesh": info,
                    "warnings": warnings,
                    "seconds": seconds,
                    "current": current,
                    "cost": cost,
                    "estimated_dofs": est_dofs
                });
                if let Some(map) = out.as_object_mut() {
                    crate::lint::attach_lint_json(map, &lint);
                }
                Ok(out)
            }
            (Pending::Solve { generation, .. }, Ok(JobOutput::Solved { .. })) if generation != self.generation => {
                Err(Error::invalid("the project was replaced while this solve ran; its results were dropped"))
            }
            (
                Pending::Solve { key, keys, project, upstream_used, mut warnings, store_fields, .. },
                Ok(JobOutput::Solved {
                    model,
                    models,
                    mut results,
                    failed,
                    worker,
                    fields_saved,
                    post_analyses,
                    staged_h5,
                    ..
                }),
            ) => {
                for r in &mut results {
                    let m = models.get(&r.physics).unwrap_or(&model);
                    crate::solve::append_mesh_warnings(r, m);
                }
                let (cells, dim) = (model.mesh().n_cells() as u64, model.mesh().dim() as u8);
                let (mesh, own_meshes_arc) = if cells > 0 {
                    let refs: Vec<(String, &SolveResult)> = results.iter().map(|r| (r.physics.clone(), r)).collect();
                    let (m, own) = crate::meshing::snapshot_mixed_mesh(&model, &refs, &models);
                    (Some(m), own)
                } else {
                    (None, BTreeMap::new())
                };
                let solved_on = model.clone();
                self.install_model(key, model);
                // a job that finishes after the project changed, or after a newer job of the same physics, must not replace a result that is
                // current: it replaces the stored one only when its key is the one the physics has now, or when the stored one is stale and
                // this job started later (jobs are numbered in start order)
                let now = self.problem_keys();
                let mut summary = vec![];
                // which results replace the stored ones (with the key they are stored under); they are moved into the store after the run is
                // recorded, not copied: a result holds every field of every solution, and a copy on the thread that draws cost 6 ms (plan P3)
                let mut keep: Vec<Option<String>> = vec![];
                for r in &results {
                    let current = keys.contains_key(&r.physics) && keys.get(&r.physics) == now.get(&r.physics);
                    let replace = current
                        || match self.results.get(&r.physics) {
                            None => true,
                            Some(old) => Some(&old.key) != now.get(&r.physics) && id > old.job,
                        };
                    keep.push(replace.then(|| keys.get(&r.physics).cloned().unwrap_or_default()));
                    summary.push(json!({
                        "physics": r.physics, "study": r.study, "dofs": r.dofs, "seconds": r.seconds, "solutions": r.solutions.len(),
                        "scalars": r.scalars, "current": current, "stored": replace,
                        "diagnostics": r.diagnostics, "error_budget": r.error_budget,
                    }));
                }
                let mut log = self.jobs.log(id);
                for r in &results {
                    log.extend(r.log.iter().map(|l| format!("{}: {l}", r.physics)));
                }
                if let Some(e) = failed {
                    // a physics of the chain failed after others had been solved: what was solved stays (it is a valid result of its own
                    // problem), the run is recorded as failed and the caller gets the error
                    log.push(format!("stopped: {e}"));
                    drop(staged_h5);
                    let _ = self.record_with_staged_h5(
                        &project,
                        RunOutcome::Failed(&e),
                        seconds,
                        &log,
                        mesh,
                        Some(&solved_on),
                        &models,
                        &own_meshes_arc,
                        store_fields,
                        fields_saved,
                        &[],
                        None,
                    );
                    self.store_results(results, keep, id, &solved_on, &models, None);
                    return Err(self.enrich_missing_material_error(e));
                }
                self.learn(&project, &results, cells, dim, &worker);
                let run_res = self.record_with_staged_h5(
                    &project,
                    RunOutcome::Solved(&results),
                    seconds,
                    &log,
                    mesh,
                    Some(&solved_on),
                    &models,
                    &own_meshes_arc,
                    store_fields,
                    fields_saved,
                    &post_analyses,
                    staged_h5.as_deref().map(|s| (s.path(), s.fields_saved())),
                );
                drop(staged_h5);
                let (run, quota_warn) = run_res?;
                if let Some(qw) = quota_warn {
                    if !warnings.contains(&qw) {
                        warnings.push(qw);
                    }
                }
                let run_id = run["id"].as_str().map(str::to_string);
                self.last_results_h5 = run_id
                    .as_deref()
                    .and_then(|rid| self.link.as_ref().map(|l| l.dir.blob_h5(rid)).filter(|p| p.is_file()))
                    .map(|p| (self.stamp(), p));
                self.store_results(results, keep, id, &solved_on, &models, run_id);
                let mut answer =
                    json!({ "job": id, "state": "done", "results": summary, "run": run, "seconds": seconds });
                if !fields_saved {
                    answer["fields_saved"] = json!(false);
                }
                if !post_analyses.is_empty() {
                    answer["post_analyses"] = json!(post_analyses);
                }
                if let Some(w) = worker {
                    answer["worker"] = json!(w);
                }
                if !upstream_used.is_empty() {
                    answer["upstream_used"] = json!(upstream_used);
                }
                if !warnings.is_empty() {
                    answer["warnings"] = json!(warnings);
                }
                Ok(answer)
            }
            (Pending::Point { sweep, index, project, store_fields }, outcome) => {
                self.apply_point(id, sweep, index, *project, store_fields, outcome)
            }
            (Pending::QmcSweep { sweep }, outcome) => self.apply_qmc_sweep(sweep, outcome),
            (Pending::CircuitSweep, Ok(JobOutput::CircuitSweep(v))) => Ok(v),
            (Pending::Convergence { physics, key }, Ok(JobOutput::Convergence(v))) => {
                let apply_ext = crate::convergence::should_apply_extrapolated(&v);
                let ext_cap = if apply_ext { crate::convergence::extrapolated_capacitance(&v) } else { None };
                let sp_est = crate::convergence::spatial_error_estimate(&v);
                if let Some(stored) = self.results.get_mut(&physics).filter(|s| s.key == key) {
                    if ext_cap.is_some() || sp_est.is_some() {
                        let res = Arc::make_mut(&mut stored.result);
                        if let Some(cap) = ext_cap {
                            crate::convergence::apply_extrapolated_capacitance(res, &cap);
                        }
                        if let Some(mut sp) = sp_est {
                            if apply_ext {
                                sp.extrapolated_scalars_only = Some(true);
                            }
                            let alg_rel = res.diagnostics.as_ref().map(|d| d.max_algebraic_residual).unwrap_or(0.0);
                            let rel = sp.rel_bound;
                            let budget = res.error_budget.get_or_insert_with(|| nyx_physics::NumericalErrorBudget {
                                algebraic_rel: alg_rel,
                                ..Default::default()
                            });
                            budget.algebraic_rel = alg_rel;
                            budget.alg_below_disc_ratio = if rel > 0.0 { Some(alg_rel / rel) } else { None };
                            budget.combined_num_uncertainty_rel = Some((alg_rel * alg_rel + rel * rel).sqrt());
                            budget.spatial_discretization = Some(sp);
                        }
                    }
                }
                self.checked_answer(&physics, &key, v)
            }
            (Pending::Export, Ok(JobOutput::Exported(v))) => {
                if let Some(p) = v.get("path").and_then(Value::as_str) {
                    self.last_results_h5 = Some((self.stamp(), PathBuf::from(p)));
                }
                Ok(v)
            }
            (Pending::Open, Ok(JobOutput::Opened(o))) => {
                let Opened { project, model, results, path, checks } = *o;
                // the file's project replaces the present one (that is what opening means); the results are stored under the keys of the new project
                self.set_project(project);
                self.checks = checks;
                let key = self.mesh_key();
                let cells = model.mesh().n_cells();
                self.model = Some((key, model.clone()));
                let keys = self.problem_keys();
                let mut physics = vec![];
                for (code, r) in results {
                    let k = keys.get(&code).cloned().unwrap_or_default();
                    let arc = Arc::new(r);
                    self.results.insert(
                        code.clone(),
                        Stored {
                            result: arc.clone(),
                            key: k,
                            job: id,
                            at: Instant::now(),
                            model: model.clone(),
                            run: None,
                        },
                    );
                    physics.push(json!({
                        "physics": code, "study": arc.study, "dofs": arc.dofs, "seconds": arc.seconds, "solutions": arc.solutions.len(),
                        "scalars": arc.scalars, "current": true, "stored": true,
                        "validated": self.validated_json(&code),
                        "diagnostics": arc.diagnostics, "error_budget": arc.error_budget,
                    }));
                }
                self.last_results_h5 = Some((self.stamp(), PathBuf::from(&path)));
                Ok(json!({ "title": self.project.title, "path": path, "cells": cells, "results": physics }))
            }
            (Pending::Sensitivity { generation }, Ok(JobOutput::Sensitivity { .. }))
                if generation != self.generation =>
            {
                Err(Error::invalid("the project was replaced while this sensitivity run ran; its results were dropped"))
            }
            (Pending::Sensitivity { .. }, Ok(JobOutput::Sensitivity { mut reply, worker })) => {
                if let Some(w) = worker {
                    reply["worker"] = json!(w);
                }
                Ok(reply)
            }
            (Pending::Optimize { generation, .. }, Ok(JobOutput::Optimize(_))) if generation != self.generation => {
                Err(Error::invalid("the project was replaced while this optimization ran; its results were dropped"))
            }
            (Pending::Optimize { checkpoint_path, .. }, Ok(JobOutput::Optimize(box_out))) => {
                let OptimizeOutcome {
                    mut reply,
                    target,
                    apply_project,
                    updated_project,
                    final_result,
                    final_model,
                    final_mesh_own,
                    worker,
                    algorithm,
                    total_iters,
                    init_obj,
                    final_obj,
                    seconds,
                } = *box_out;
                if apply_project {
                    if let Some(proj) = updated_project {
                        self.project = proj;
                    }
                    let mut resolved_model = None;
                    if let Some(m) = final_model {
                        if !final_mesh_own {
                            self.install_model(self.mesh_key(), Arc::clone(&m));
                        }
                        resolved_model = Some(m);
                    } else if !final_mesh_own {
                        self.model = None;
                    }
                    if let Some(res) = final_result {
                        let model_for_res = match resolved_model {
                            Some(m) => m,
                            None => self.ensure_physics_model(&target)?,
                        };
                        let key = self.problem_key(&target).unwrap_or_default();
                        let final_rec_mesh =
                            (model_for_res.mesh().n_cells() > 0).then(|| model_for_res.result_mixed_mesh(&res));
                        let results_vec = vec![res];
                        let log_lines = vec![format!(
                            "optimize_run ({algorithm}) finished in {total_iters} iterations: J = {init_obj:.6e} -> {final_obj:.6e}"
                        )];
                        let opt_project = self.effective_output_project(&self.project, None);
                        let ws_policy = self.workspace_policy_snapshot();
                        let opt_targets = vec![target.clone()];
                        let opt_store_fields = crate::store_link::resolve_store_fields_policy(
                            &opt_project,
                            None,
                            ws_policy.as_ref(),
                            false,
                            self.headless_cli,
                            Self::targets_has_modes(&opt_project, &opt_targets),
                            true,
                        );
                        let mut own_models = BTreeMap::new();
                        let mut own_meshes = BTreeMap::new();
                        if final_mesh_own {
                            own_models.insert(target.clone(), Arc::clone(&model_for_res));
                            if let Some(ref fm) = final_rec_mesh {
                                own_meshes.insert(target.clone(), Arc::clone(fm));
                            }
                        }
                        let shared_mesh = if final_mesh_own { None } else { final_rec_mesh };
                        let shared_model = if final_mesh_own { None } else { Some(&model_for_res) };
                        let (run_json, _) = self.record_with_staged_h5(
                            &opt_project,
                            RunOutcome::Solved(&results_vec),
                            seconds,
                            &log_lines,
                            shared_mesh,
                            shared_model,
                            &own_models,
                            &own_meshes,
                            opt_store_fields,
                            true,
                            &[],
                            None,
                        )?;
                        let run_id = run_json.get("id").and_then(Value::as_str).map(String::from);
                        if let Some(rid) = run_id.as_deref() {
                            if let Some(p) = self.link.as_ref().map(|l| l.dir.blob_h5(rid)).filter(|p| p.is_file()) {
                                self.last_results_h5 = Some((self.stamp(), p));
                            }
                        }
                        if let Some(res_item) = results_vec.into_iter().next() {
                            self.results.insert(
                                target.clone(),
                                Stored {
                                    result: Arc::new(res_item),
                                    key,
                                    job: id,
                                    at: Instant::now(),
                                    model: model_for_res,
                                    run: run_id,
                                },
                            );
                        }
                        if !run_json.is_null() {
                            reply["run"] = run_json;
                        }
                    }
                }
                if let Some(w) = worker {
                    reply["worker"] = json!(w);
                }
                if let Some(checked) = checkpoint_path {
                    if let Some(parent) = checked.parent().filter(|p| !p.as_os_str().is_empty()) {
                        std::fs::create_dir_all(parent)
                            .map_err(|e| Error::invalid(format!("{}: {e}", parent.display())))?;
                    }
                    let text = serde_json::to_string_pretty(&nyx_physics::canonical_json(&reply))
                        .map_err(|e| Error::invalid(format!("checkpoint serialization failed: {e}")))?;
                    crate::path_guard::write_atomic_exclusive(&checked, text.as_bytes())
                        .map_err(|e| Error::invalid(format!("{}: {e}", checked.display())))?;
                    reply["checkpoint_path"] = json!(checked.to_string_lossy());
                }
                Ok(reply)
            }
            (Pending::Solve { project, .. }, Err(e)) => {
                let log = self.jobs.log(id);
                // a failed or cancelled run is a record too: the table shows what was tried. A request cancelled before it started (replaced by a
                // newer one, or cancelled in the queue) never ran, so it leaves no record
                let never_ran = matches!(e, Error::Cancelled) && log.is_empty() && seconds == 0.0;
                if !never_ran {
                    let mesh = self.model.as_ref().and_then(|(_, m)| m.try_mixed_mesh().ok());
                    let _ = self.record(&project, RunOutcome::Failed(&e), seconds, &log, mesh);
                }
                Err(self.enrich_missing_material_error(e))
            }
            (_, Err(e)) => Err(e),
            _ => Err(Error::invalid("a job returned something its kind does not produce")),
        }
    }

    /// Moves the results of job `id` that replace the stored ones (`keep` holds, per result, the key it is stored under) into the store, each
    /// with the run that recorded it and the mesh it was solved on (`models` for a physics meshed on its own, else `solved_on`). Nothing is
    /// copied.
    fn store_results(
        &mut self,
        results: Vec<SolveResult>,
        keep: Vec<Option<String>>,
        id: JobId,
        solved_on: &Arc<MeshedModel>,
        models: &BTreeMap<String, Arc<MeshedModel>>,
        run: Option<String>,
    ) {
        for (r, key) in results.into_iter().zip(keep) {
            let Some(key) = key else { continue };
            let model = models.get(&r.physics).unwrap_or(solved_on).clone();
            self.results.insert(
                r.physics.clone(),
                Stored { result: Arc::new(r), key, job: id, at: Instant::now(), model, run: run.clone() },
            );
        }
    }

    /// Learns what a finished worker run cost: its peak memory against the size of the problem, for the estimates of later solves. Only runs
    /// whose chain finished and whose worker measured its memory count (an in-process run cannot say how much of the process was its own).
    pub(crate) fn learn(
        &self,
        project: &Project,
        results: &[SolveResult],
        cells: u64,
        dim: u8,
        worker: &Option<crate::jobs::WorkerRun>,
    ) {
        // a run of the queue worker is in the history already: it added the row itself, whoever was watching
        if worker.as_ref().is_some_and(|w| w.shared) {
            return;
        }
        let Some(ws) = worker.as_ref().and_then(|w| w.peak_working_set) else { return };
        if results.is_empty() {
            return;
        }
        let chain: Vec<String> = results.iter().map(|r| r.physics.clone()).collect();
        self.history.add(crate::estimate::Row {
            chain: crate::estimate::chain_key_for_project(project, &chain),
            dim,
            cells,
            dofs: results.iter().map(|r| r.dofs as u64).max().unwrap_or(0),
            peak_working_set: ws,
            peak_commit: worker.as_ref().and_then(|w| w.peak_commit).unwrap_or(0),
            seconds: results.iter().map(|r| r.seconds).sum(),
            order: crate::estimate::chain_order_for_project(project, &chain),
        });
    }

    pub(crate) fn install_cached_model(&mut self, key: String, model: Arc<MeshedModel>) {
        self.model = Some((key, model));
    }

    /// Creates a self-contained in-process clone of engine state for running heavy-lane `sensitivity_run`
    /// or `optimize_run` jobs without locking or mutating the parent [`Engine`] until [`Engine::apply`].
    pub(crate) fn snapshot_for_heavy_job(&self) -> Engine {
        let mut e = Engine::with(self.registry.clone(), self.mesher.clone());
        e.isolable = self.isolable;
        e.set_base_library_with_hash(self.base_library().clone(), self.base_library_hash().to_string());
        e.project = self.project.clone();
        e.model = self.model.clone();
        e.results = self.results.clone();
        e.path_roots = self.path_roots.clone();
        e.offline = self.offline;
        e.cancel_flag = self.cancel_flag.clone();
        e
    }

    /// Resolves whether a heavy task (`sensitivity_run` / `optimize_run`) on `target` should execute in
    /// an isolated worker process and prepares its [`RemoteSpec`] + [`WorkerPool`] when so.
    pub(crate) fn prepare_task_worker(
        &mut self,
        target: &str,
        explicit_isolate: Option<bool>,
        force_isolate: bool,
    ) -> Result<Option<(crate::worker::RemoteSpec, Arc<crate::worker::WorkerPool>)>, Error> {
        let ask_explicit = self.isolate_locked || explicit_isolate == Some(true);
        let want_worker = if explicit_isolate == Some(false) {
            false
        } else if ask_explicit {
            true
        } else if !self.isolate_default || self.worker.is_none() || !self.isolable || cfg!(not(feature = "hdf5")) {
            false
        } else if force_isolate || std::env::var_os("NYX_WORKER_DRILL").is_some() {
            true
        } else {
            let model = self.ensure_physics_model(target)?;
            !can_use_local_fast_path(&self.project, &[target.to_string()], model.mesh(), self.isolate_locked, None)
        };
        if !want_worker {
            return Ok(None);
        }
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
            if ask_explicit {
                return Err(Error::invalid(format!("`isolate` is not possible: {why}")));
            }
            return Ok(None);
        }
        let Some(worker) = self.worker.clone() else {
            return Ok(None);
        };
        let library = self.library()?;
        let targets = vec![target.to_string()];
        let (seed_done, seed_models, _, _) = self.collect_upstream_seeds(&self.project, &targets);
        let seed = if !seed_done.is_empty() {
            let primary_m = self
                .model()
                .cloned()
                .or_else(|| seed_models.values().next().cloned())
                .and_then(|m| m.try_mixed_mesh().ok());
            primary_m.map(|primary_mesh| {
                let mut own_meshes = BTreeMap::new();
                for (code, res) in &seed_done {
                    if let Some(m) = seed_models.get(code) {
                        let md = m.result_mixed_mesh(res);
                        if self.project.has_own_mesh(code) || !crate::worker::same_mixed_mesh(&md, &primary_mesh) {
                            own_meshes.insert(code.clone(), (*md).clone());
                        }
                    }
                }
                Arc::new(crate::worker::SeedBundle {
                    project: self.project.clone(),
                    primary_mesh: (*primary_mesh).clone(),
                    own_meshes,
                    results: seed_done,
                })
            })
        } else {
            None
        };
        Ok(Some((
            crate::worker::RemoteSpec {
                worker,
                project_json: self.project.to_json(),
                materials: crate::worker::material_texts_for_project(&self.project, &library),
                targets,
                warm: None,
                save_fields: true,
                post_analyses: vec![],
                retain_amr_data: false,
                path_roots: self.path_roots.clone(),
                job_root: self.job_root(),
                seed,
            },
            self.worker_pool.clone(),
        )))
    }

    /// Makes `model` (built for mesh key `key`) the engine's mesh unless a mesh that is current for the project is already there. True when it
    /// is the mesh the project has now.
    fn install_model(&mut self, key: String, model: Arc<MeshedModel>) -> bool {
        let now = self.mesh_key();
        let have_current = self.model.as_ref().is_some_and(|(k, _)| *k == now);
        if key == now || !have_current {
            self.model = Some((key.clone(), model));
        }
        key == now
    }

    fn record(
        &mut self,
        project: &Project,
        outcome: RunOutcome,
        seconds: f64,
        log: &[String],
        mesh: Option<Arc<femcore::mesh::MixedDiscretisation>>,
    ) -> Value {
        let out_proj = self.effective_output_project(project, None);
        let ws_policy = self.workspace_policy_snapshot();
        let policy = crate::store_link::resolve_store_fields_policy(
            &out_proj,
            None,
            ws_policy.as_ref(),
            false,
            self.headless_cli,
            false,
            true,
        );
        let mut own_models = BTreeMap::new();
        let mut own_meshes = BTreeMap::new();
        for s in &out_proj.physics {
            if out_proj.has_own_mesh(&s.physics) {
                if let Some(m) = self.result_model(&s.physics) {
                    if let Some((r, _)) = self.result(&s.physics) {
                        if m.mesh().n_cells() > 0 {
                            own_meshes.insert(s.physics.clone(), m.result_mixed_mesh(r));
                        }
                    }
                    own_models.insert(s.physics.clone(), m.clone());
                }
            }
        }
        let primary_model = self.model.as_ref().map(|(_, m)| Arc::clone(m));
        self.record_with_staged_h5(
            &out_proj,
            outcome,
            seconds,
            log,
            mesh,
            primary_model.as_ref(),
            &own_models,
            &own_meshes,
            policy,
            true,
            &[],
            None,
        )
        .map(|(v, _)| v)
        .unwrap_or_else(|e| json!({ "error": e.to_string() }))
    }

    #[allow(clippy::too_many_arguments)]
    fn record_with_staged_h5(
        &mut self,
        project: &Project,
        outcome: RunOutcome,
        seconds: f64,
        log: &[String],
        mesh: Option<Arc<femcore::mesh::MixedDiscretisation>>,
        model: Option<&Arc<MeshedModel>>,
        own_models: &BTreeMap<String, Arc<MeshedModel>>,
        own_meshes: &BTreeMap<String, Arc<femcore::mesh::MixedDiscretisation>>,
        policy: crate::project::StoreFieldsPolicy,
        fields_saved: bool,
        post_analyses: &[Value],
        staged_h5: Option<(&std::path::Path, bool)>,
    ) -> Result<(Value, Option<String>), Error> {
        let script = self.script.clone();
        match self.link.as_mut() {
            None => Ok((Value::Null, None)),
            Some(l) => {
                l.script = script;
                let own_models_ref: BTreeMap<String, &MeshedModel> =
                    own_models.iter().map(|(k, m)| (k.clone(), m.as_ref())).collect();
                let own_meshes_ref: BTreeMap<String, &femcore::mesh::MixedDiscretisation> =
                    own_meshes.iter().map(|(k, m)| (k.clone(), m.as_ref())).collect();
                match l.record_with_staged_h5(
                    project,
                    outcome,
                    seconds,
                    log,
                    mesh.as_deref(),
                    model.map(|m| m.as_ref()),
                    &own_models_ref,
                    &own_meshes_ref,
                    policy,
                    fields_saved,
                    post_analyses,
                    staged_h5,
                    None,
                ) {
                    Ok(r) => Ok((json!({ "id": r.id, "version": r.version, "status": r.status }), None)),
                    Err(e) if e.to_string().starts_with("quota_exceeded:") => Err(e),
                    Err(e) => Ok((json!({ "error": e.to_string() }), None)),
                }
            }
        }
    }

    pub(crate) fn job_root(&self) -> Option<PathBuf> {
        self.workspace
            .as_ref()
            .map(|w| w.join(".tmp-jobs"))
            .or_else(|| self.link.as_ref().map(|l| l.dir.root.join(".tmp-jobs")))
    }

    /// Mesh now (start and wait).
    pub fn mesh_now(&mut self) -> Result<Value, Error> {
        let id = self.start_mesh()?;
        self.wait(id)
    }

    /// Solve now (start and wait).
    pub fn solve_now(&mut self, targets: Option<Vec<String>>) -> Result<Value, Error> {
        let id = self.start_solve(targets)?;
        self.wait(id)
    }

    // ----------------------------------------------------------------------------------------------------------------- store

    /// Binds the project to a workflow folder in `workspace` (or commits it, when already bound).
    pub fn save_to_workspace(&mut self, workspace: Option<PathBuf>) -> Result<Value, Error> {
        self.save_to_workspace_with(workspace, None)
    }

    /// Opens `<workspace>/workflows/<slug(title)>` if present or creates it cleanly (`StoreLink::open_or_create`), binding the engine.
    pub fn open_or_create_workflow(&mut self, workspace: Option<PathBuf>, title: &str) -> Result<Value, Error> {
        self.save_to_workspace_with(workspace, Some(title))
    }

    /// Binds the project to an existing/new named workflow (`workflow`), auto-reusing unchanged slug when omitted.
    pub fn save_to_workspace_with(
        &mut self,
        workspace: Option<PathBuf>,
        workflow: Option<&str>,
    ) -> Result<Value, Error> {
        let wf_req = workflow
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_string)
            .or_else(|| self.workflow_name.clone());
        if let Some(l) = self.link.as_mut() {
            let folder_slug = l.dir.root.file_name().and_then(|n| n.to_str()).unwrap_or("");
            let switching = wf_req
                .as_deref()
                .is_some_and(|w| l.dir.wf.id != w && folder_slug != nyx_store::util::slug(w) && l.dir.wf.title != w);
            if !switching {
                let v = l.commit(&self.project)?;
                return Ok(
                    json!({ "workflow": l.dir.wf.id, "folder": l.dir.root, "experiment": l.experiment, "version": v.unwrap_or(l.dir.wf.version), "changed": v.is_some() }),
                );
            }
        }
        let root = workspace
            .or_else(|| self.effective_workspace_root())
            .ok_or_else(|| Error::invalid("name a workspace folder (`workspace`) to save into"))?;
        std::fs::create_dir_all(&root).map_err(|e| Error::invalid(format!("{}: {e}", root.display())))?;
        let wf_origin = self.workspace_origin.as_deref().unwrap_or("ai");
        let link = match wf_req.as_deref() {
            Some(title) => StoreLink::open_or_create(&root, title, &self.project, wf_origin)?,
            None => StoreLink::open_or_create_auto(&root, &self.project, wf_origin)?,
        };
        let v = json!({ "workflow": link.dir.wf.id, "folder": link.dir.root, "experiment": link.experiment, "version": link.dir.wf.version, "changed": true });
        self.workspace = Some(root);
        if let Some(title) = wf_req {
            self.workflow_name = Some(title);
        }
        self.link = Some(link);
        Ok(v)
    }

    /// Opens a workflow folder and makes its experiment the project.
    pub fn open_workflow(&mut self, folder: &std::path::Path, experiment: Option<&str>) -> Result<Value, Error> {
        let (link, project) = StoreLink::open(folder, experiment)?;
        project.check(&self.registry)?;
        let v = json!({ "workflow": link.dir.wf.id, "title": link.dir.wf.title, "experiment": link.experiment, "version": link.dir.wf.version });
        self.set_project(project);
        self.link = Some(link);
        Ok(v)
    }
}

impl Default for Engine {
    fn default() -> Self {
        Engine::new()
    }
}

#[allow(clippy::too_many_arguments)]
fn resolve_solve_mesh(
    cached: Option<Arc<MeshedModel>>,
    stages: &Stages,
    mesh_key: &str,
    gate: Option<&std::sync::Mutex<()>>,
    mesher: &Arc<dyn Mesher>,
    project: &Project,
    sizing: &Option<Sizing>,
    targets: &[String],
    progress: &Arc<femcore::progress::Progress>,
) -> Result<Arc<MeshedModel>, Error> {
    if let Some(m) = cached {
        return Ok(m);
    }
    let _stage = femcore::progress::install(progress);
    if let Some(m) = stages.mesh(mesh_key) {
        let _s = femcore::progress::stage("mesh: the same mesh was built by an earlier request");
        return Ok(m);
    }
    let _gate = gate.map(|g| g.lock().expect("mesh gate"));
    if let Some(m) = stages.mesh(mesh_key) {
        return Ok(m);
    }
    if crate::solve::targets_all_mesh_free_planar(project, targets) {
        let _s = femcore::progress::stage("planar: evaluating geometry for mesh-free 2D/planar study");
        return crate::solve::build_planar_placeholder(project).map(Arc::new);
    }
    let m = Arc::new(crate::meshing::mesh_project(mesher.as_ref(), project, &project.mesh, sizing.as_ref())?);
    stages.put_mesh(mesh_key, &m);
    Ok(m)
}

#[allow(clippy::type_complexity)]
fn apply_remote_done(
    done: crate::worker::RemoteDone,
    mut model: Arc<MeshedModel>,
    registry: &Registry,
    project: &Project,
    chain: &[String],
    progress: &Arc<femcore::progress::Progress>,
) -> Result<
    (
        Arc<MeshedModel>,
        BTreeMap<String, Arc<MeshedModel>>,
        Vec<SolveResult>,
        Option<Error>,
        Option<crate::jobs::WorkerRun>,
        bool,
        Vec<Value>,
        Option<crate::worker::StagedJobH5>,
    ),
    Error,
> {
    {
        // the last word of the log: what the process cost (the log shown is the worker's, mirrored, until now)
        let _installed = femcore::progress::install(progress);
        femcore::progress::note(format!("worker process: {}", worker_words(&done.run)));
    }
    let mut own_models: BTreeMap<String, Arc<MeshedModel>> = BTreeMap::new();
    if done.fields_saved {
        if let (Some(m), Ok(made)) = (&done.mesh, model.try_mixed_mesh()) {
            let matches_native = crate::worker::same_mixed_mesh(m, &made);
            if !matches_native {
                if crate::amr::project_uses_amr(project, chain) && m.dim == made.dim {
                    model = Arc::new(
                        MeshedModel::from_mixed_swept(
                            m.clone(),
                            model.evaluated().clone(),
                            model.labels().clone(),
                            project.mesh.sweep.as_ref().map(|_| project.mesh.resolved_sweep_axis()),
                        )?
                        .with_amr_adapted(),
                    );
                } else {
                    return Err(Error::Solver(
                        "the worker meshed the project to something else than this process did, so its results cannot be shown on this mesh (a worker of another version of nyx?)".into(),
                    ));
                }
            }
        }
        for (code, m) in done.meshes {
            let sweep_axis =
                project.mesh_for(&code).sweep.as_ref().map(|_| project.mesh_for(&code).resolved_sweep_axis());
            let own_model =
                MeshedModel::from_mixed_swept(m, model.evaluated().clone(), model.labels().clone(), sweep_axis)?;
            own_models.insert(code, Arc::new(own_model));
        }
    }
    // in the order they were solved, which the file does not keep
    let order: Vec<String> = crate::solve::project_solve_order(
        registry,
        project,
        None,
        &chain.iter().map(String::as_str).collect::<Vec<_>>(),
    )
    .unwrap_or_else(|_| chain.to_vec());
    let mut stored = done.results;
    stored.sort_by_key(|(code, _)| order.iter().position(|o| o == code).unwrap_or(usize::MAX));
    Ok((
        model,
        own_models,
        stored.into_iter().map(|(_, r)| r).collect(),
        done.failed,
        Some(done.run),
        done.fields_saved,
        done.post_analyses,
        done.staged_h5,
    ))
}

#[allow(clippy::too_many_arguments)]
fn finish_solved(
    model: Arc<MeshedModel>,
    own_models: BTreeMap<String, Arc<MeshedModel>>,
    results: Vec<SolveResult>,
    failed: Option<Error>,
    worker: Option<crate::jobs::WorkerRun>,
    fields_saved: bool,
    post_analyses: Vec<Value>,
    staged_h5: Option<crate::worker::StagedJobH5>,
    stages: &Stages,
    solve_keys: &BTreeMap<String, String>,
    chain: &[String],
    warm_link: &Option<crate::reuse::WarmLink>,
    resolved: Option<&crate::reuse::Resolved>,
    warm_done: Option<crate::reuse::WarmDone>,
) -> Result<JobOutput, Error> {
    match failed {
        Some(Error::Cancelled) => return Err(Error::Cancelled),
        Some(e) if results.is_empty() => return Err(e),
        _ => {}
    }
    let cells = model.mesh().n_cells();
    // a solve started from another's modes is not kept as the coarse solve of a convergence check: the check solves cold
    let warm_applied = warm_done.as_ref().is_some_and(|d| d.calls.iter().any(|c| c["warm"] == json!(true)));
    if !warm_applied {
        for r in &results {
            if let Some(k) = solve_keys.get(&r.physics) {
                stages.put_solve(&solve_key(k, chain), &Arc::new(SolveSummary::of(r, cells)));
            }
        }
    }
    let reuse = match (warm_link, resolved) {
        (Some(l), Some(rs)) => {
            let calls = warm_done.as_ref().map(|d| d.calls.clone()).unwrap_or_default();
            Some(crate::reuse::reuse_json(l, rs, &calls))
        }
        _ => None,
    };
    if let (Some(l), Some(d)) = (warm_link, warm_done) {
        // only a solve that finished its whole chain hands its modes on
        if failed.is_none() {
            l.mine.set(d);
        }
    }
    Ok(JobOutput::Solved {
        model,
        models: own_models,
        results,
        failed,
        worker,
        reuse,
        fields_saved,
        post_analyses,
        staged_h5: staged_h5.map(Box::new),
    })
}

enum SharedPhase {
    Init,
    WaitingWarm {
        model: Arc<MeshedModel>,
        chain_key: String,
        mesh_dim: u8,
        mesh_cells: u64,
        est: Option<crate::estimate::Estimate>,
        since: Instant,
    },
    Submit {
        model: Arc<MeshedModel>,
        resolved: Option<crate::reuse::Resolved>,
        chain_key: String,
        mesh_dim: u8,
        mesh_cells: u64,
        est: Option<crate::estimate::Estimate>,
    },
    Watching {
        model: Arc<MeshedModel>,
        resolved: Option<crate::reuse::Resolved>,
        watch: crate::shared_queue::SharedWatch,
    },
    Done,
}

struct SharedSolve {
    phase: SharedPhase,
    _cell_guard: Option<crate::reuse::CellGuard>,
    cached: Option<Arc<MeshedModel>>,
    stages: Arc<Stages>,
    mesh_key: String,
    gate: Arc<std::sync::Mutex<()>>,
    mesher: Arc<dyn Mesher>,
    project: Project,
    sizing: Option<Sizing>,
    history: Arc<crate::estimate::History>,
    probe: crate::estimate::MemoryProbe,
    memory_ceiling: Option<u64>,
    chain: Vec<String>,
    slot: Arc<std::sync::Mutex<Option<crate::estimate::Estimate>>>,
    warm_link: Option<crate::reuse::WarmLink>,
    jobs_handle: JobRunner,
    registry: Registry,
    solve_keys: BTreeMap<String, String>,
    save_fields: bool,
    post_analyses: Vec<Value>,
    wait_timeout: Option<f64>,
    q: crate::shared_queue::SharedQueue,
    spec: crate::worker::RemoteSpec,
    program: PathBuf,
    owner: String,
    session: Option<String>,
    priority: u8,
    label: String,
    stamp_now: String,
    hold_item: bool,
    force: bool,
    slot_id: Arc<std::sync::Mutex<Option<String>>>,
    own_items: Arc<std::sync::Mutex<std::collections::BTreeSet<String>>>,
}

impl SharedSolve {
    fn tick(&mut self, progress: &Arc<femcore::progress::Progress>) -> crate::jobs::PollStep {
        use crate::jobs::PollStep;
        loop {
            match std::mem::replace(&mut self.phase, SharedPhase::Done) {
                SharedPhase::Init => {
                    self._cell_guard = self.warm_link.as_ref().map(|l| l.guard());
                    if progress.is_cancelled() {
                        return PollStep::done(Err(Error::Cancelled));
                    }
                    let model = match resolve_solve_mesh(
                        self.cached.take(),
                        &self.stages,
                        &self.mesh_key,
                        Some(&self.gate),
                        &self.mesher,
                        &self.project,
                        &self.sizing,
                        &self.chain,
                        progress,
                    ) {
                        Ok(m) => m,
                        Err(e) => return PollStep::done(Err(e)),
                    };
                    if model.mesh().n_cells() > 0 {
                        self.stages.put_mesh(&self.mesh_key, &model);
                    }
                    // the queue worker has appended rows since this engine read the file
                    self.history.reload();
                    let chain_key = crate::estimate::chain_key_for_project(&self.project, &self.chain);
                    let chain_order = crate::estimate::chain_order_for_project(&self.project, &self.chain);
                    let mesh_dim = model.mesh().dim() as u8;
                    let mesh_cells = model.mesh().n_cells() as u64;
                    let est = self.history.estimate_for_queue_for_order(&chain_key, mesh_dim, mesh_cells, chain_order);
                    if let Some(est) = &est {
                        *self.slot.lock().expect("estimate") = Some(est.clone());
                        if !self.force {
                            if let Some(ceiling) = self.memory_ceiling {
                                if est.bytes_with_margin > ceiling {
                                    return PollStep::done(Err(Error::invalid(format!(
                                        "this solve needs about {:.1} GB (from {} earlier run{}), which exceeds the configured memory limit ({:.1} GB); coarsen the mesh, raise `--memory`, or pass `force: true`",
                                        est.bytes_with_margin as f64 / 1e9,
                                        est.runs,
                                        if est.runs == 1 { "" } else { "s" },
                                        ceiling as f64 / 1e9,
                                    ))));
                                }
                            }
                        }
                    } else if let Some(cold) =
                        crate::estimate::analytical_cold_start_estimate(&self.project, &self.chain, model.mesh())
                    {
                        if let Err(e) = crate::estimate::admit_cold_start(
                            &cold,
                            self.force,
                            &self.probe,
                            progress,
                            self.memory_ceiling,
                        ) {
                            return PollStep::done(Err(e));
                        }
                    }
                    self.phase =
                        SharedPhase::WaitingWarm { model, chain_key, mesh_dim, mesh_cells, est, since: Instant::now() };
                }
                SharedPhase::WaitingWarm { model, chain_key, mesh_dim, mesh_cells, est, since } => {
                    let resolved = match &self.warm_link {
                        Some(l) => match l.try_resolve(&self.jobs_handle, true, progress) {
                            Ok(Some(r)) => Some(r),
                            Ok(None) => {
                                progress.mirror(
                                    "waiting for the previous point of the sweep (its modes are this point's start)",
                                    since.elapsed().as_secs_f64(),
                                    None,
                                    None,
                                );
                                self.phase =
                                    SharedPhase::WaitingWarm { model, chain_key, mesh_dim, mesh_cells, est, since };
                                return PollStep::Pending;
                            }
                            Err(e) => return PollStep::done(Err(e)),
                        },
                        None => None,
                    };
                    self.phase = SharedPhase::Submit { model, resolved, chain_key, mesh_dim, mesh_cells, est };
                }
                SharedPhase::Submit { model, resolved, chain_key, mesh_dim, mesh_cells, est } => {
                    if progress.is_cancelled() {
                        return PollStep::done(Err(Error::Cancelled));
                    }
                    let mut spec_w = self.spec.clone();
                    if let Some(rs) = &resolved {
                        spec_w.warm = Some(crate::worker::WarmIo { input: rs.bytes.clone() });
                    }
                    let item = crate::shared_queue::NewItem {
                        owner: self.owner.clone(),
                        session: self.session.clone(),
                        priority: self.priority,
                        label: self.label.clone(),
                        stamp: self.stamp_now.clone(),
                        hold: self.hold_item,
                        force: self.force,
                        chain_key: Some(chain_key),
                        mesh_dim: Some(mesh_dim),
                        mesh_cells: Some(mesh_cells),
                        estimate: est,
                        save_fields: self.save_fields,
                        post_analyses: self.post_analyses.clone(),
                        memory_wait_timeout_s: self.wait_timeout,
                    };
                    let watch = match crate::shared_queue::SharedWatch::start(
                        self.q.clone(),
                        self.program.clone(),
                        &item,
                        &spec_w,
                        progress,
                        &self.slot_id,
                        self.own_items.clone(),
                    ) {
                        Ok(w) => w,
                        Err(e) => return PollStep::done(Err(e)),
                    };
                    self.phase = SharedPhase::Watching { model, resolved, watch };
                }
                SharedPhase::Watching { model, resolved, mut watch } => match watch.step(progress) {
                    None => {
                        self.phase = SharedPhase::Watching { model, resolved, watch };
                        return PollStep::Pending;
                    }
                    Some(Err(e)) => return PollStep::done(Err(e)),
                    Some(Ok(done)) => {
                        let warm_done = resolved.as_ref().map(|_| crate::reuse::WarmDone {
                            bytes: done.warm_out.clone().map(Arc::new),
                            calls: done.warm_calls.clone(),
                        });
                        let (next_model, own_models, results, failed, worker, fields_saved, post_out, staged_h5) =
                            match apply_remote_done(done, model, &self.registry, &self.project, &self.chain, progress) {
                                Ok(v) => v,
                                Err(e) => return PollStep::done(Err(e)),
                            };
                        return PollStep::done(finish_solved(
                            next_model,
                            own_models,
                            results,
                            failed,
                            worker,
                            fields_saved,
                            post_out,
                            staged_h5,
                            &self.stages,
                            &self.solve_keys,
                            &self.chain,
                            &self.warm_link,
                            resolved.as_ref(),
                            warm_done,
                        ));
                    }
                },
                SharedPhase::Done => {
                    return PollStep::done(Err(Error::Solver(
                        "shared solve state machine ticked after completion".into(),
                    )));
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn problem_keys_for_reflects_strict_material_range_override() {
        let mut e = Engine::new();
        e.call("project_new", &json!({ "title": "strict-key", "dim": 2, "h": 0.2 })).unwrap();
        e.call("add_rect", &json!({ "name": "box", "min": [0.0, 0.0], "max": [1.0, 1.0] })).unwrap();
        e.call("add_physics", &json!({ "physics": "dfs", "study": "heat_stationary", "order": 1 })).unwrap();
        let mut p_false = e.project().clone();
        p_false.strict_material_range = false;
        let mut p_true = p_false.clone();
        p_true.strict_material_range = true;
        let k_false = e.problem_keys_for(&p_false);
        let k_true = e.problem_keys_for(&p_true);
        assert_ne!(k_false.get("dfs"), k_true.get("dfs"));
    }

    #[test]
    fn estimated_dofs_for_mesh_tracks_small_and_large_threshold() {
        let mut e = Engine::new();
        e.call("project_new", &json!({ "title": "dof-est", "dim": 2, "h": 0.25 })).unwrap();
        e.call("add_rect", &json!({ "name": "core", "min": [0.0, 0.0], "max": [1.0, 1.0] })).unwrap();
        e.call("add_overlay", &json!({ "regions": [{ "name": "core", "input": "core" }] })).unwrap();
        e.call("add_physics", &json!({ "physics": "ems", "study": "modes", "order": 2 })).unwrap();
        e.call("set_material", &json!({ "physics": "ems", "region": "core", "material": { "eps_r": 1.0 } })).unwrap();

        let small = e.call("mesh_build", &json!({})).unwrap();
        let small_dofs = small["estimated_dofs"].as_u64().expect("estimated_dofs") as usize;
        assert!(small_dofs <= 100_000, "expected <= 100_000 dofs, got {small_dofs}");
        assert_eq!(small["warnings"].as_array().map(Vec::len), Some(0));

        // Refine element size so 12*n_c + n_v > 100_000 and verify both the helper and warning.
        e.call("set_mesh", &json!({ "h": 0.015 })).unwrap();
        let large = e.call("mesh_build", &json!({})).unwrap();
        let large_dofs = large["estimated_dofs"].as_u64().expect("estimated_dofs") as usize;
        assert!(large_dofs > 100_000, "expected > 100_000 dofs, got {large_dofs}");
        let mesh = e.model().expect("built mesh").mesh();
        let chain = vec!["ems".to_string()];
        assert_eq!(estimated_dofs_for_mesh(e.project(), &chain, mesh), Some(large_dofs));
        let warnings = large["warnings"].as_array().expect("warnings array");
        assert_eq!(warnings.len(), 1);
        let msg = warnings[0].as_str().unwrap_or("");
        assert!(msg.contains("large problem warning") && msg.contains("80 kB/dof"), "unexpected warning: {msg}");
    }

    #[test]
    fn effective_geom_order_and_mesh_key_preserve_order2_and_distinguish_ho() {
        let mut e = Engine::new();
        e.call("project_new", &json!({ "title": "go-key", "dim": 2, "h": 0.25 })).unwrap();
        e.call("add_rect", &json!({ "name": "core", "min": [0.0, 0.0], "max": [1.0, 1.0] })).unwrap();
        e.call("add_overlay", &json!({ "regions": [{ "name": "core", "input": "core" }] })).unwrap();
        e.call("add_physics", &json!({ "physics": "sms", "study": "modes", "order": 1 })).unwrap();
        e.call("set_mesh", &json!({ "curved": true })).unwrap();

        assert!(e.project().mesh.geom_order.is_none());
        let mesh_json = serde_json::to_value(&e.project().mesh).unwrap();
        assert!(mesh_json.get("geom_order").is_none());
        assert_eq!(crate::meshing::effective_geom_order(e.project(), &e.project().mesh), None);
        let key_p1 = e.mesh_key();

        e.project.physics[0].order = 2;
        assert_eq!(crate::meshing::effective_geom_order(e.project(), &e.project().mesh), None);
        assert_eq!(e.mesh_key(), key_p1, "order 1 and 2 must keep identical mesh_key");

        e.project.physics[0].order = 4;
        assert_eq!(crate::meshing::effective_geom_order(e.project(), &e.project().mesh), Some(4));
        let key_p4_auto = e.mesh_key();
        assert_ne!(key_p4_auto, key_p1);

        e.call("set_mesh", &json!({ "geom_order": 4 })).unwrap();
        assert_eq!(e.mesh_key(), key_p4_auto, "auto and explicit geom_order=4 share mesh_key");

        e.call("set_mesh", &json!({ "geom_order": 6 })).unwrap();
        assert_ne!(e.mesh_key(), key_p4_auto);

        assert!(e.call("set_mesh", &json!({ "geom_order": 0 })).is_err());
        assert!(e.call("set_mesh", &json!({ "geom_order": 9 })).is_err());
        e.call("set_mesh", &json!({ "geom_order": null })).unwrap();
        assert!(e.project().mesh.geom_order.is_none());
    }
}
