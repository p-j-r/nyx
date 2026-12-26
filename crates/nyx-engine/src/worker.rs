// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Solving in a child process (productivity plan P4, ADR 86). A solve that needs more memory than the machine has, or a factorisation that
//! nobody can interrupt, must not take the window or the MCP server with it. A *worker* is a small program (`nyx-worker`, built from this crate)
//! that solves one frozen project and writes the results file; the engine that asked runs it as a child, shows its stage log as its own, kills
//! it when the job is cancelled (at once, even in the middle of a factorisation) and reads the results back. A crash or an out-of-memory
//! failure then fails one job, not the process the person is working in.
//!
//! **What the worker is given** is everything the in-process job would have used: the frozen project (JSON), the materials of the library the
//! parent sees (TOML, by name) and the chain of physics to solve. It builds a scratch `Engine` from them and runs the same `start_solve` path,
//! so the numbers cannot differ (ADR 11; `tests/worker.rs` compares them to the bit over the examples). **What it sends back** is on stdout,
//! one line per message, each starting with `@nyx ` and holding JSON (anything else on stdout is ignored): `status` (the stage, how long it has
//! been running, the fraction done and the stage log when it changed) every 100 ms, and one `done` (the error if the solve failed, whether
//! results were written, the peak memory the process used). The results are the HDF5 file `results.h5` in the job's folder (ADR 62, 63), the
//! same round trip as opening a results file. The worker exits when its standard input closes, so it never outlives the process that started it.

use crate::engine::Engine;
use crate::jobs::{OptimizeOutcome, WorkerRun};
use crate::meshing::MeshedModel;
use crate::project::Project;
use femcore::progress::Progress;
use nyx_physics::{Error, SolveResult};
use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// Every line of the worker's standard output that is a message starts with this.
pub const PREFIX: &str = "@nyx ";

/// Pre-solved upstream results passed into an isolated worker via `seed_results.h5` (`P4-2`).
#[derive(Clone)]
pub(crate) struct SeedBundle {
    #[cfg_attr(not(feature = "hdf5"), allow(dead_code))]
    pub project: Project,
    #[cfg_attr(not(feature = "hdf5"), allow(dead_code))]
    pub primary_mesh: femcore::mesh::MixedDiscretisation,
    #[cfg_attr(not(feature = "hdf5"), allow(dead_code))]
    pub own_meshes: BTreeMap<String, femcore::mesh::MixedDiscretisation>,
    #[cfg_attr(not(feature = "hdf5"), allow(dead_code))]
    pub results: Vec<(String, SolveResult)>,
}

/// What a worker is asked to solve.
#[derive(Clone)]
pub(crate) struct RemoteSpec {
    pub worker: PathBuf,
    pub project_json: String,
    /// every material of the library the job sees, as TOML by name
    pub materials: BTreeMap<String, String>,
    pub targets: Vec<String>,
    /// a point of a warm sweep (P5b): the worker leaves its modes behind, and starts from `input` when there are some
    pub warm: Option<WarmIo>,
    /// whether to write mesh and field arrays into `results.h5` (default `true`)
    pub save_fields: bool,
    /// read-only post-solve analyses to run in-memory before fields are dropped
    pub post_analyses: Vec<Value>,
    /// keep transient cellwise `ElectroAmrData` indicators on `SolveResult`
    pub retain_amr_data: bool,
    /// optional sandbox roots from parent `Engine`
    pub path_roots: Vec<PathBuf>,
    /// optional private staging root (such as `<workspace>/.tmp-jobs`) so worker `results.h5` sits on the workspace filesystem
    pub job_root: Option<PathBuf>,
    /// optional upstream solved results to seed sequential solves (`seed_results.h5`)
    pub seed: Option<Arc<SeedBundle>>,
}

/// The modes handed to a worker for a warm start (none for the first point, which only records).
#[derive(Clone)]
pub(crate) struct WarmIo {
    pub input: Option<Arc<Vec<u8>>>,
}

/// Worker-produced `results.h5` held alongside its [`JobDir`] guard until placed into the workflow store or dropped.
pub struct StagedJobH5 {
    #[cfg_attr(not(feature = "hdf5"), allow(dead_code))]
    _dir: JobDir,
    #[cfg_attr(not(feature = "hdf5"), allow(dead_code))]
    path: PathBuf,
    #[cfg_attr(not(feature = "hdf5"), allow(dead_code))]
    fields_saved: bool,
}

impl StagedJobH5 {
    pub(crate) fn path(&self) -> &Path {
        &self.path
    }

    pub(crate) fn fields_saved(&self) -> bool {
        self.fields_saved
    }
}

/// What a worker handed back.
pub(crate) struct RemoteDone {
    /// physics code and result, as written (sorted by code)
    #[cfg_attr(not(feature = "hdf5"), allow(dead_code))]
    pub results: Vec<(String, SolveResult)>,
    #[cfg_attr(not(feature = "hdf5"), allow(dead_code))]
    pub mesh: Option<femcore::mesh::MixedDiscretisation>,
    #[cfg_attr(not(feature = "hdf5"), allow(dead_code))]
    pub meshes: BTreeMap<String, femcore::mesh::MixedDiscretisation>,
    /// why the chain stopped, when a physics failed after others were solved or before any was
    pub failed: Option<Error>,
    pub run: WorkerRun,
    /// the modes the worker left for the next point of a warm sweep, and what its eigensolves did
    pub warm_out: Option<Vec<u8>>,
    pub warm_calls: Vec<Value>,
    pub fields_saved: bool,
    pub post_analyses: Vec<Value>,
    #[cfg_attr(not(feature = "hdf5"), allow(dead_code))]
    pub staged_h5: Option<StagedJobH5>,
}

/// The materials of a library as TOML by name, what a worker rebuilds the library from.
pub fn material_texts(lib: &femcore::material::Library) -> BTreeMap<String, String> {
    lib.names().iter().filter_map(|n| lib.get(n)).map(|m| (m.name.clone(), m.to_toml())).collect()
}

/// Only the materials referenced by `project` (including `project.materials` and transitive
/// `extends` ancestors) as TOML by name, avoiding serializing all unused bundled library entries.
pub fn material_texts_for_project(project: &Project, lib: &femcore::material::Library) -> BTreeMap<String, String> {
    let mut out = BTreeMap::new();
    let mut seen = std::collections::BTreeSet::new();
    let mut stack: Vec<String> = Vec::new();
    let push_assign = |m: &nyx_physics::MaterialAssign, stack: &mut Vec<String>| {
        if let Some(name) = m.library_name() {
            stack.push(name.to_string());
        }
    };
    for s in &project.physics {
        for m in s.materials.values() {
            push_assign(m, &mut stack);
        }
    }
    if let Some(aux) = project.coupled_loop.as_ref().and_then(|c| c.auxiliary.as_ref()) {
        for m in aux.materials.values() {
            push_assign(m, &mut stack);
        }
    }
    for (name, raw) in &project.materials {
        stack.push(name.clone());
        for line in raw.lines() {
            if let Some(rest) = line.trim().strip_prefix("extends") {
                if let Some(val) = rest.trim_start().strip_prefix('=') {
                    let val = val.trim_start();
                    if let Some(q) = val.chars().next().filter(|&c| c == '"' || c == '\'') {
                        if let Some(end) = val[1..].find(q) {
                            let parent = val[1..1 + end].trim();
                            if !parent.is_empty() {
                                stack.push(parent.to_string());
                            }
                        }
                    }
                }
            }
        }
    }
    while let Some(name) = stack.pop() {
        let key = name.to_ascii_lowercase();
        if !seen.insert(key) {
            continue;
        }
        if let Some(spec) = lib.get(&name) {
            out.insert(spec.name.clone(), spec.to_toml());
        }
    }
    out
}

fn error_from(code: &str, message: String) -> Error {
    match code {
        "invalid" => Error::Invalid(message),
        "unsupported" => Error::Unsupported(message),
        "non_finite" => Error::NonFinite(message),
        "cancelled" => Error::Cancelled,
        "not_yet_moved" => Error::NotYetMoved(message),
        _ => Error::Solver(message),
    }
}

// ------------------------------------------------------------------------------------------------------------------ the worker

/// Parses a newline-delimited coordinator command sent over stdin (`{"cmd":"budget","threads":N}`).
pub(crate) fn parse_stdin_budget_cmd(line: &str) -> Option<usize> {
    let v: Value = serde_json::from_str(line.trim()).ok()?;
    if v.get("cmd").and_then(Value::as_str) != Some("budget") {
        return None;
    }
    let t = v.get("threads").and_then(Value::as_u64)?;
    usize::try_from(t).ok()
}

/// The worker program: `nyx-worker --job FOLDER` solves one job; `nyx-worker --worker WORKSPACE` is the queue worker of a workspace (Q3,
/// `shared_queue::run_queue`); `nyx-worker --worker-loop` serves multiple sequential job folders over stdio. Returns the exit code (0 when it
/// ran cleanly, whatever the job's outcome: the outcome is in the `done` message).
pub fn serve(args: &[String]) -> i32 {
    if let [flag, workspace] = args {
        if flag == "--worker" {
            return serve_queue(Path::new(workspace));
        }
    }
    if matches!(args, [flag] if flag == "--worker-loop") {
        return serve_loop();
    }
    let dir = match args {
        [flag, dir] if flag == "--job" => PathBuf::from(dir),
        _ => {
            eprintln!("usage: nyx-worker --job FOLDER   (a folder written by an engine: project.nyx.json and job.json; this program is started by nyx, not by hand)
       nyx-worker --worker WORKSPACE   (the queue worker of a workspace folder)
       nyx-worker --worker-loop        (persistent worker loop serving job folders over stdio)");
            return 2;
        }
    };
    // the process that started this one is gone when its end of our standard input closes: stop, so no solve runs on for nobody.
    // Also listen for coordinator budget commands `{"cmd":"budget","threads":N}`.
    std::thread::spawn(|| {
        use std::io::BufRead;
        let mut reader = std::io::BufReader::new(std::io::stdin());
        let mut line = String::new();
        loop {
            line.clear();
            match reader.read_line(&mut line) {
                Ok(0) | Err(_) => std::process::exit(3),
                Ok(_) => {
                    if let Some(threads) = parse_stdin_budget_cmd(&line) {
                        femcore::par::set_active_budget(threads);
                    }
                }
            }
        }
    });
    match serve_job(&dir) {
        Ok(()) => 0,
        Err(message) => {
            say(
                &json!({ "done": { "ok": false, "error": { "code": "solver", "message": message }, "has_results": false, "pid": std::process::id() } }),
            );
            1
        }
    }
}

/// Persistent worker entrypoint (`nyx-worker --worker-loop`, `nyx-mcp --worker-loop`, `nyx --worker-loop`):
/// prints `@nyx {"ready":true,"pid":...}`, keeps loaded materials, cached meshes, Rayon pool, and `femcore`
/// symbolic factorizations warm in RAM across sequential jobs received as `{"cmd":"job","dir":"..."}` lines on stdin,
/// and exits cleanly on `{"cmd":"shutdown"}` or parent stdin EOF.
#[cfg(feature = "hdf5")]
pub fn serve_loop() -> i32 {
    use std::io::BufRead;
    use std::sync::mpsc;

    enum LoopCmd {
        Job(PathBuf),
        Shutdown,
    }

    let mut state = LoopState::new();
    let pid = std::process::id();
    let (tx, rx) = mpsc::channel::<LoopCmd>();
    std::thread::spawn(move || {
        let mut reader = std::io::BufReader::new(std::io::stdin());
        let mut line = String::new();
        loop {
            line.clear();
            match reader.read_line(&mut line) {
                Ok(0) | Err(_) => std::process::exit(3),
                Ok(_) => {
                    if let Some(threads) = parse_stdin_budget_cmd(&line) {
                        femcore::par::set_active_budget(threads);
                        continue;
                    }
                    let Ok(v) = serde_json::from_str::<Value>(line.trim()) else {
                        continue;
                    };
                    match v.get("cmd").and_then(Value::as_str) {
                        Some("job") => {
                            if let Some(dir) = v.get("dir").and_then(Value::as_str) {
                                if tx.send(LoopCmd::Job(PathBuf::from(dir))).is_err() {
                                    break;
                                }
                            }
                        }
                        Some("shutdown") => {
                            let _ = tx.send(LoopCmd::Shutdown);
                            break;
                        }
                        _ => {}
                    }
                }
            }
        }
    });

    say(&json!({ "ready": true, "pid": pid }));
    while let Ok(cmd) = rx.recv() {
        let LoopCmd::Job(dir) = cmd else {
            break;
        };
        let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| run_job_dir(&dir, &mut state)));
        match res {
            Ok(Ok(done)) => say(&json!({ "done": done })),
            Ok(Err(message)) => say(&json!({
                "done": {
                    "ok": false,
                    "error": { "code": "solver", "message": message },
                    "has_results": false,
                    "pid": pid
                }
            })),
            Err(_) => {
                say(&json!({
                    "done": {
                        "ok": false,
                        "error": { "code": "solver", "message": "worker panicked while running the job" },
                        "has_results": false,
                        "pid": pid
                    }
                }));
                return 101;
            }
        }
    }
    0
}

#[cfg(not(feature = "hdf5"))]
pub fn serve_loop() -> i32 {
    eprintln!("this build of nyx-worker has no HDF5 support, so it cannot hand results back");
    1
}

/// The queue worker: runs the items of the workspace queue until it has been idle for a while (`NYX_QUEUE_IDLE_SECS`, 30 by default). Unlike a
/// job's worker it does not end with the program that started it: closing the window must leave the queue running.
#[cfg(feature = "hdf5")]
fn serve_queue(workspace: &Path) -> i32 {
    match crate::shared_queue::run_queue(workspace, &crate::shared_queue::RunnerOptions::standard(workspace)) {
        Ok(()) => 0,
        Err(e) => {
            eprintln!("nyx queue worker: {e}");
            1
        }
    }
}

#[cfg(not(feature = "hdf5"))]
fn serve_queue(_workspace: &Path) -> i32 {
    eprintln!("this build has no HDF5 support, which the queue worker's solvers need to hand their results back");
    1
}

fn say(v: &Value) {
    use std::io::Write;
    let mut out = std::io::stdout().lock();
    let _ = writeln!(out, "{PREFIX}{v}");
    let _ = out.flush();
}

#[cfg(feature = "hdf5")]
fn job_file_mode(dir: &Path) -> u32 {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if std::fs::symlink_metadata(dir)
            .is_ok_and(|m| !crate::path_guard::is_reparse_or_symlink(&m) && (m.mode() & 0o2000) != 0)
        {
            return 0o660;
        }
    }
    #[cfg(not(unix))]
    let _ = dir;
    0o600
}

#[cfg(feature = "hdf5")]
struct LoopState {
    base: Option<Arc<femcore::material::BaseLibrary>>,
    plain_library: Arc<femcore::material::Library>,
    plain_library_hash: String,
    cached_model: Option<(String, Arc<crate::meshing::MeshedModel>)>,
}

#[cfg(feature = "hdf5")]
impl LoopState {
    fn new() -> Self {
        let base_dirs = crate::materials::default_dirs();
        let (base_lib, _) = crate::materials::load_library(&base_dirs);
        if base_lib.is_empty() {
            let plain_library = Arc::new(base_lib);
            let plain_library_hash = crate::engine::hash_library(&plain_library);
            Self { base: None, plain_library, plain_library_hash, cached_model: None }
        } else {
            let base = femcore::material::BaseLibrary::from_library(base_lib);
            let plain_library = Arc::new(base.to_library());
            let plain_library_hash = crate::engine::hash_library(&plain_library);
            Self { base: Some(base), plain_library, plain_library_hash, cached_model: None }
        }
    }

    fn build_engine(&self, project: Project, texts: &BTreeMap<String, String>) -> Result<Engine, String> {
        let mut e = if texts.is_empty() {
            Engine::with_base_library(Arc::clone(&self.plain_library), self.plain_library_hash.clone())
        } else {
            let library = match &self.base {
                Some(base) => base.to_library().with_texts(texts),
                None => femcore::material::Library::default().with_texts(texts),
            }
            .map_err(|errs| {
                format!(
                    "the materials do not read: {}",
                    errs.iter().map(|e| e.to_string()).collect::<Vec<_>>().join("; ")
                )
            })?;
            let mut eng = Engine::with(crate::registry(), Arc::new(crate::meshing::FemcoreMesher));
            eng.isolable = true;
            eng.set_base_library(library);
            eng
        };
        e.set_project(project);
        Ok(e)
    }
}

#[cfg(feature = "hdf5")]
fn apply_job_path_roots(e: &mut Engine, job: &Value) -> Result<(), String> {
    if let Some(arr) = job.get("path_roots").and_then(Value::as_array) {
        let roots: Vec<PathBuf> = arr
            .iter()
            .map(|v| {
                v.as_str().map(PathBuf::from).ok_or_else(|| "job.json: path_roots entries must be strings".to_string())
            })
            .collect::<Result<Vec<_>, _>>()?;
        if !roots.is_empty() {
            e.set_path_roots(roots)?;
        }
    } else if let Some(root) = job.get("path_root").and_then(Value::as_str) {
        e.set_path_root(Some(Path::new(root)))?;
    }
    Ok(())
}

#[cfg(feature = "hdf5")]
fn wait_and_stream_status(e: &mut Engine, id: u64) -> Result<Value, Error> {
    let mut sent_log = 0usize;
    let mut sent_last = String::new();
    loop {
        match e.wait_timeout(id, std::time::Duration::from_millis(100)) {
            Ok(v) if v.get("waiting") == Some(&json!(true)) => {
                if let Some(p) = e.jobs().progress(id) {
                    let st = p.status();
                    let log = p.log();
                    let changed = log.len() != sent_log || log.last().map(String::as_str) != Some(sent_last.as_str());
                    let mut m =
                        json!({ "stage": st.stage, "stage_seconds": st.stage_seconds, "fraction": st.fraction });
                    if let Some((peak_ws, _peak_commit)) = crate::process::peak_memory() {
                        let rss = crate::process::current_rss_bytes().unwrap_or(peak_ws);
                        m["rss_bytes"] = json!(rss);
                        m["peak_rss_bytes"] = json!(peak_ws);
                    }
                    if changed {
                        sent_log = log.len();
                        sent_last = log.last().cloned().unwrap_or_default();
                        m["log"] = json!(log);
                    }
                    say(&json!({ "status": m }));
                }
            }
            other => return other,
        }
    }
}

#[cfg(feature = "hdf5")]
fn error_done_json(err: &Error) -> Value {
    json!({
        "ok": false,
        "error": { "code": err.code(), "message": err.to_string() },
        "has_results": false,
        "pid": std::process::id(),
    })
}

#[cfg(feature = "hdf5")]
fn write_snapshot_h5(
    dir: &Path,
    s: &crate::results_file::Snapshot,
    save_fields: bool,
    #[cfg_attr(not(unix), allow(unused_variables))] file_mode: u32,
) -> Result<(), String> {
    let refs: Vec<(String, &SolveResult)> = s.results.iter().map(|(c, r)| (c.clone(), r.as_ref())).collect();
    let h5_path = dir.join("results.h5");
    if s.model.mesh().n_cells() == 0 && s.own_models.values().all(|m| m.mesh().n_cells() == 0) {
        let empty = femcore::mesh::SimplexMesh::new(
            s.model.mesh().dim(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
        );
        let own_empty = BTreeMap::new();
        crate::h5io::write_results_with_physics_meshes_options(
            &h5_path,
            &s.project,
            &empty,
            &own_empty,
            &refs,
            crate::h5io::FieldStorageLayout::L4ShuffleDeflatePacked,
            save_fields,
            false,
            Some(&s.checks),
            Some(&s.materials),
        )?;
    } else {
        let (primary_mesh, own_mixed_meshes) = crate::meshing::snapshot_mixed_mesh(&s.model, &refs, &s.own_models);
        let own_mesh_refs: BTreeMap<String, &femcore::mesh::MixedDiscretisation> =
            own_mixed_meshes.iter().map(|(c, m)| (c.clone(), m.as_ref())).collect();
        crate::h5io::write_results_mixed_with_options(
            &h5_path,
            &s.project,
            &primary_mesh,
            &own_mesh_refs,
            &refs,
            crate::h5io::FieldStorageLayout::L4ShuffleDeflatePacked,
            save_fields,
            false,
            Some(&s.checks),
            Some(&s.materials),
        )?;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let _ = std::fs::set_permissions(&h5_path, std::fs::Permissions::from_mode(file_mode));
    }
    Ok(())
}

#[cfg(feature = "hdf5")]
fn serve_job(dir: &Path) -> Result<(), String> {
    let mut state = LoopState::new();
    let done = run_job_dir(dir, &mut state)?;
    say(&json!({ "done": done }));
    Ok(())
}

#[cfg(feature = "hdf5")]
fn run_job_dir(dir: &Path, state: &mut LoopState) -> Result<Value, String> {
    let file_mode = job_file_mode(dir);
    let read =
        |name: &str| std::fs::read_to_string(dir.join(name)).map_err(|e| format!("{}: {e}", dir.join(name).display()));
    let job: Value = serde_json::from_str(&read("job.json")?).map_err(|e| format!("job.json: {e}"))?;
    if std::env::var("NYX_WORKER_DRILL").as_deref() == Ok("abort")
        || job.get("drill").and_then(Value::as_str) == Some("abort")
    {
        // a crash drill for the tests: the process dies the way one does when the allocator gives up, with no answer
        std::process::abort();
    }
    let kind = job.get("kind").and_then(Value::as_str).unwrap_or("solve");
    let targets: Vec<String> = job["targets"]
        .as_array()
        .ok_or("job.json has no targets")?
        .iter()
        .filter_map(|t| t.as_str().map(String::from))
        .collect();
    let texts: BTreeMap<String, String> = job["materials"]
        .as_object()
        .ok_or("job.json has no materials")?
        .iter()
        .filter_map(|(k, v)| v.as_str().map(|t| (k.clone(), t.to_string())))
        .collect();
    let project = Project::from_json(&read("project.nyx.json")?).map_err(|e| e.to_string())?;
    let mut e = state.build_engine(project, &texts)?;
    apply_job_path_roots(&mut e, &job)?;

    let has_own_mesh = e.project().physics.iter().any(|s| e.project().has_own_mesh(&s.physics));
    let uses_amr = crate::amr::project_uses_amr(e.project(), &targets);
    let mesh_key = e.mesh_key();
    if !has_own_mesh && !uses_amr {
        if let Some((ref ck, ref cm)) = state.cached_model {
            if *ck == mesh_key {
                e.install_cached_model(ck.clone(), Arc::clone(cm));
            }
        }
    }
    if job.get("seed_results").and_then(Value::as_bool) == Some(true) {
        let seed_path = dir.join("seed_results.h5");
        if seed_path.is_file() {
            let stored = crate::h5io::read_results(&seed_path)?;
            e.install_seeded_results(&stored).map_err(|err| err.to_string())?;
        }
    }

    if kind == "sensitivity" || kind == "optimize" {
        let task_args = job.get("args").cloned().unwrap_or_else(|| json!({}));
        let id = match if kind == "sensitivity" {
            e.start_sensitivity_job(&task_args, true)
        } else {
            e.start_optimize_job(&task_args, true)
        } {
            Ok(id) => id,
            Err(err) => return Ok(error_done_json(&err)),
        };
        let reply = match wait_and_stream_status(&mut e, id) {
            Ok(v) => v,
            Err(err) => return Ok(error_done_json(&err)),
        };
        let reply_bytes = serde_json::to_vec(&reply).map_err(|err| format!("reply.json: {err}"))?;
        crate::path_guard::write_atomic_exclusive_with_mode(&dir.join("reply.json"), &reply_bytes, Some(file_mode))
            .map_err(|err| format!("reply.json: {err}"))?;

        let mut has_results = false;
        let mut has_project_out = false;
        if kind == "optimize" {
            let apply_project = task_args.get("apply").and_then(Value::as_bool).unwrap_or(true);
            if apply_project {
                crate::path_guard::write_atomic_exclusive_with_mode(
                    &dir.join("project_out.nyx.json"),
                    e.project().to_json().as_bytes(),
                    Some(file_mode),
                )
                .map_err(|err| format!("project_out.nyx.json: {err}"))?;
                has_project_out = true;
                if let Ok(s) = e.results_snapshot() {
                    if !has_own_mesh {
                        state.cached_model = Some((e.mesh_key(), Arc::clone(&s.model)));
                    }
                    write_snapshot_h5(dir, &s, true, file_mode)?;
                    has_results = true;
                }
            }
        } else if !has_own_mesh {
            if let Some(m) = e.model() {
                state.cached_model = Some((mesh_key, Arc::clone(m)));
            }
        }
        let (ws, commit) = crate::process::peak_memory().unzip();
        return Ok(json!({
            "ok": true,
            "error": Value::Null,
            "has_reply": true,
            "has_results": has_results,
            "has_project_out": has_project_out,
            "peak_working_set": ws, "peak_commit": commit,
            "pid": std::process::id(),
        }));
    }

    // a point of a warm sweep (P5b): start from the modes in `warm_in.bin` when there are some, and leave this solve's in `warm_out.bin`
    let warm_on = job["warm"].as_bool() == Some(true);
    let save_fields = job.get("save_fields").and_then(Value::as_bool).unwrap_or(true);
    let retain_amr_data = job.get("retain_amr_data").and_then(Value::as_bool).unwrap_or(false);
    let post_analyses: Vec<Value> = job.get("post_analyses").and_then(Value::as_array).cloned().unwrap_or_default();
    let warm_cell = crate::reuse::WarmCell::new();
    let mut opts = crate::queue::QueueOpts {
        retain_amr_data,
        save_fields: save_fields || !post_analyses.is_empty(),
        ..Default::default()
    };
    if warm_on {
        let input = std::fs::read(dir.join("warm_in.bin")).ok().map(Arc::new);
        opts.warm = Some(crate::reuse::WarmLink::for_worker(input, warm_cell.clone()));
    }
    let id = e.start_solve_with(Some(targets.clone()), &opts).map_err(|e| e.to_string())?;
    let outcome = wait_and_stream_status(&mut e, id);
    let mut error = outcome.err();
    if error.is_none() && !post_analyses.is_empty() {
        match e.run_post_analyses(&post_analyses, &targets) {
            Ok(pa_out) => {
                let text = serde_json::to_string(&pa_out).map_err(|x| x.to_string())?;
                crate::path_guard::write_atomic_exclusive_with_mode(
                    &dir.join("post_analyses.json"),
                    text.as_bytes(),
                    Some(file_mode),
                )
                .map_err(|err| format!("post_analyses.json: {err}"))?;
            }
            Err(pa_err) => {
                error = Some(pa_err);
            }
        }
    }
    let has_results = match e.results_snapshot() {
        Ok(s) => {
            if error.is_none() && !has_own_mesh && !uses_amr {
                state.cached_model = Some((mesh_key, Arc::clone(&s.model)));
            }
            write_snapshot_h5(dir, &s, save_fields, file_mode)?;
            true
        }
        Err(_) => false,
    };
    if let Some(d) = warm_on.then(|| warm_cell.get()).flatten() {
        if let Some(b) = &d.bytes {
            crate::path_guard::write_atomic_exclusive_with_mode(
                &dir.join("warm_out.bin"),
                b.as_slice(),
                Some(file_mode),
            )
            .map_err(|e| format!("warm_out.bin: {e}"))?;
        }
        crate::path_guard::write_atomic_exclusive_with_mode(
            &dir.join("warm_calls.json"),
            json!(d.calls).to_string().as_bytes(),
            Some(file_mode),
        )
        .map_err(|e| format!("warm_calls.json: {e}"))?;
    }
    let (ws, commit) = crate::process::peak_memory().unzip();
    // the size of what was solved, for the estimates of later solves (the queue worker adds the row to the history)
    let size = e.results_snapshot().ok().filter(|s| !s.results.is_empty()).map(|s| {
        let chain: Vec<String> = s.results.iter().map(|(c, _)| c.clone()).collect();
        json!({
            "chain": crate::estimate::chain_key_for_project(&s.project, &chain),
            "dim": s.model.mesh().dim(),
            "cells": s.model.mesh().n_cells(),
            "dofs": s.results.iter().map(|(_, r)| r.dofs).max().unwrap_or(0),
            "seconds": s.results.iter().map(|(_, r)| r.seconds).sum::<f64>(),
            "order": crate::estimate::chain_order_for_project(&s.project, &chain),
        })
    });
    Ok(json!({
        "ok": error.is_none(),
        "error": error.as_ref().map(|e| json!({ "code": e.code(), "message": e.to_string() })),
        "has_results": has_results,
        "fields_saved": save_fields,
        "peak_working_set": ws, "peak_commit": commit,
        "pid": std::process::id(),
        "size": size,
    }))
}

#[cfg(not(feature = "hdf5"))]
fn serve_job(_dir: &Path) -> Result<(), String> {
    Err("this build of nyx-worker has no HDF5 support, so it cannot hand results back".into())
}

// ------------------------------------------------------------------------------------------------------------------ the parent

/// A folder for one job's files, removed when it goes out of scope.
struct JobDir(PathBuf);

impl Drop for JobDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn new_job_dir(job_root: Option<&Path>) -> Result<JobDir, Error> {
    if let Some(root) = job_root {
        if let Ok(dir) = crate::path_guard::create_private_temp_dir_in(root, "nyx-job") {
            return Ok(JobDir(dir));
        }
    }
    let dir = crate::path_guard::create_private_temp_dir("nyx-job")
        .map_err(|e| Error::Solver(format!("could not make the job folder: {e}")))?;
    Ok(JobDir(dir))
}

fn exit_words(status: &std::process::ExitStatus, stderr: &str) -> String {
    let tail: Vec<&str> = stderr.lines().rev().take(3).collect::<Vec<_>>().into_iter().rev().collect();
    let tail = if tail.is_empty() { String::new() } else { format!("; it said: {}", tail.join(" / ")) };
    let low = stderr.to_ascii_lowercase();
    let oom_prefix = if low.contains("memory allocation of ")
        || low.contains("allocation failed")
        || low.contains("out of memory")
        || low.contains("cannot allocate memory")
        || low.contains("bad_alloc")
    {
        "out of memory in solver worker (try a coarser mesh, lower order, or an iterative/BLR solver); "
    } else {
        ""
    };
    match status.code() {
        Some(c) => format!(
            "{oom_prefix}exit code {c}{}{tail}",
            if c < 0 || c as u32 >= 0xC000_0000 {
                format!(" (0x{:08X}: the process crashed or ran out of memory)", c as u32)
            } else {
                String::new()
            }
        ),
        None => format!("{oom_prefix}it was ended by a signal{tail}"),
    }
}

/// What a worker child left when it ended: its last `done` message (none when it stopped without one), how it ended and what it wrote to stderr.
#[cfg(feature = "hdf5")]
pub(crate) struct ChildEnd {
    pub done: Option<Value>,
    pub status: std::process::ExitStatus,
    pub stderr: String,
}

/// Writes what a worker is given into `dir` using `unix_mode` for the created files on Unix.
#[cfg(feature = "hdf5")]
pub(crate) fn write_job_files_with_mode(dir: &Path, spec: &RemoteSpec, unix_mode: u32) -> Result<(), Error> {
    write_job_files_kind(dir, spec, None, unix_mode)
}

#[cfg(feature = "hdf5")]
fn write_job_files_kind(
    dir: &Path,
    spec: &RemoteSpec,
    task: Option<(&str, &Value)>,
    unix_mode: u32,
) -> Result<(), Error> {
    let io = |what: &str, e: std::io::Error| Error::Solver(format!("{what}: {e}"));
    crate::path_guard::write_private_file_with_mode(
        &dir.join("project.nyx.json"),
        spec.project_json.as_bytes(),
        unix_mode,
    )
    .map_err(|e| io("writing the job's project", e))?;
    let mut job_val = json!({
        "targets": spec.targets,
        "materials": spec.materials,
        "warm": spec.warm.is_some(),
        "seed_results": spec.seed.is_some(),
        "save_fields": spec.save_fields,
        "retain_amr_data": spec.retain_amr_data,
        "post_analyses": spec.post_analyses,
        "path_roots": spec.path_roots.iter().map(|p| p.to_string_lossy().into_owned()).collect::<Vec<_>>(),
        "path_root": spec.path_roots.first().map(|p| p.to_string_lossy().into_owned()),
    });
    if let Some((kind, args)) = task {
        job_val["kind"] = json!(kind);
        job_val["args"] = args.clone();
    }
    if let Some(drill) = std::env::var("NYX_WORKER_DRILL").ok().filter(|s| !s.is_empty()) {
        job_val["drill"] = json!(drill);
    }
    let job_bytes = job_val.to_string();
    crate::path_guard::write_private_file_with_mode(&dir.join("job.json"), job_bytes.as_bytes(), unix_mode)
        .map_err(|e| io("writing the job's description", e))?;
    if let Some(seed) = &spec.seed {
        let own_refs: BTreeMap<String, &femcore::mesh::MixedDiscretisation> =
            seed.own_meshes.iter().map(|(c, m)| (c.clone(), m)).collect();
        let refs: Vec<(String, &SolveResult)> = seed.results.iter().map(|(c, r)| (c.clone(), r)).collect();
        let seed_path = dir.join("seed_results.h5");
        crate::h5io::write_results_mixed_with_options(
            &seed_path,
            &seed.project,
            &seed.primary_mesh,
            &own_refs,
            &refs,
            crate::h5io::FieldStorageLayout::L4ShuffleDeflatePacked,
            true,
            false,
            None,
            None,
        )
        .map_err(Error::Solver)?;
    }
    if let Some(input) = spec.warm.as_ref().and_then(|w| w.input.as_ref()) {
        crate::path_guard::write_private_file_with_mode(&dir.join("warm_in.bin"), input.as_slice(), unix_mode)
            .map_err(|e| io("writing the job's warm start", e))?;
    }
    Ok(())
}

/// Writes what a worker is given into `dir`: the frozen project and the job's description.
#[cfg(feature = "hdf5")]
pub(crate) fn write_job_files(dir: &Path, spec: &RemoteSpec) -> Result<(), Error> {
    write_job_files_with_mode(dir, spec, 0o600)
}

#[cfg(feature = "hdf5")]
fn is_allowed_worker_env_key(key: &str) -> bool {
    const EXACT: &[&str] = &["PATH", "LD_LIBRARY_PATH", "SystemRoot", "WINDIR", "LOCALAPPDATA", "ProgramData"];
    const PREFIXES: &[&str] = &["NYX_", "CUDA_", "ROCR_", "HIP_", "VK_", "SLURM_", "PBS_", "LSB_", "OMPI_", "PMI_"];
    #[cfg(windows)]
    {
        if EXACT.iter().any(|allowed| key.eq_ignore_ascii_case(allowed)) {
            return true;
        }
        let upper = key.to_ascii_uppercase();
        PREFIXES.iter().any(|p| upper.starts_with(p))
    }
    #[cfg(not(windows))]
    {
        EXACT.contains(&key) || PREFIXES.iter().any(|p| key.starts_with(p))
    }
}

#[cfg(any(feature = "hdf5", test))]
fn is_allowed_worker_env_key_platform(key: &str) -> bool {
    #[cfg(feature = "hdf5")]
    {
        is_allowed_worker_env_key(key)
    }
    #[cfg(not(feature = "hdf5"))]
    {
        const EXACT: &[&str] = &["PATH", "LD_LIBRARY_PATH", "SystemRoot", "WINDIR", "LOCALAPPDATA", "ProgramData"];
        const PREFIXES: &[&str] = &["NYX_", "CUDA_", "ROCR_", "HIP_", "VK_", "SLURM_", "PBS_", "LSB_", "OMPI_", "PMI_"];
        #[cfg(windows)]
        {
            EXACT.iter().any(|allowed| key.eq_ignore_ascii_case(allowed))
                || PREFIXES.iter().any(|p| key.to_ascii_uppercase().starts_with(p))
        }
        #[cfg(not(windows))]
        {
            EXACT.contains(&key) || PREFIXES.iter().any(|p| key.starts_with(p))
        }
    }
}

#[cfg(any(feature = "hdf5", test))]
pub(crate) fn build_clean_worker_env<I>(
    vars: I,
    job_dir: &Path,
    tmp_dir: &Path,
) -> Vec<(std::ffi::OsString, std::ffi::OsString)>
where
    I: IntoIterator<Item = (std::ffi::OsString, std::ffi::OsString)>,
{
    use std::ffi::OsString;
    let mut out = Vec::new();
    for (k, v) in vars {
        if let Some(ks) = k.to_str() {
            if is_allowed_worker_env_key_platform(ks) {
                out.push((k, v));
            }
        }
    }
    out.push((OsString::from("OMP_NUM_THREADS"), OsString::from("1")));
    out.push((OsString::from("TEMP"), tmp_dir.as_os_str().to_os_string()));
    out.push((OsString::from("TMP"), tmp_dir.as_os_str().to_os_string()));
    out.push((OsString::from("TMPDIR"), tmp_dir.as_os_str().to_os_string()));
    out.push((OsString::from("HOME"), job_dir.as_os_str().to_os_string()));
    out
}

/// Applies explicit coordinator environment overrides after [`build_clean_worker_env`],
/// deduplicating existing keys (case-insensitively on Windows).
#[cfg(any(feature = "hdf5", test))]
pub(crate) fn apply_env_overrides(
    mut base: Vec<(std::ffi::OsString, std::ffi::OsString)>,
    overrides: &[(&str, String)],
) -> Vec<(std::ffi::OsString, std::ffi::OsString)> {
    use std::ffi::OsString;
    if overrides.is_empty() {
        return base;
    }
    base.retain(|(existing_k, _)| {
        let Some(ks) = existing_k.to_str() else {
            return true;
        };
        !overrides.iter().any(|(ok, _)| {
            #[cfg(windows)]
            {
                ks.eq_ignore_ascii_case(ok)
            }
            #[cfg(not(windows))]
            {
                ks == *ok
            }
        })
    });
    for (k, v) in overrides {
        base.push((OsString::from(*k), OsString::from(v)));
    }
    base
}

#[cfg(feature = "hdf5")]
struct ChildGuard {
    #[cfg(windows)]
    job: Option<crate::process::ChildJob>,
    in_hpc: bool,
}

#[cfg(feature = "hdf5")]
impl ChildGuard {
    fn for_child(_child: &std::process::Child, in_hpc: bool) -> Self {
        Self {
            #[cfg(windows)]
            job: if !in_hpc { crate::process::ChildJob::kill_on_close_for(_child) } else { None },
            in_hpc,
        }
    }

    fn terminate(&self, child: &mut std::process::Child) {
        #[cfg(windows)]
        if let Some(ref job) = self.job {
            job.terminate(1);
        }
        #[cfg(unix)]
        if !self.in_hpc {
            extern "C" {
                fn kill(pid: i32, sig: i32) -> i32;
            }
            if let Ok(pgid) = i32::try_from(child.id()) {
                if pgid > 1 {
                    // SAFETY: child was spawned into its own process group (`process_group(0)`); `-pgid` kills only that group.
                    unsafe {
                        let _ = kill(-pgid, 9);
                    }
                }
            }
        }
        #[cfg(not(unix))]
        let _ = self.in_hpc;
        let _ = child.kill();
        let _ = child.wait();
    }
}

#[cfg(feature = "hdf5")]
fn configure_child_command(
    cmd: &mut std::process::Command,
    abs_dir: &Path,
    worker_tmp: &Path,
    env_overrides: &[(&str, String)],
    in_hpc: bool,
    pdeathsig: bool,
) {
    cmd.env_clear();
    let clean_env =
        apply_env_overrides(build_clean_worker_env(std::env::vars_os(), abs_dir, worker_tmp), env_overrides);
    for (k, v) in clean_env {
        cmd.env(k, v);
    }
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        // no console window flashing up beside the application; never pass CREATE_BREAKAWAY_FROM_JOB
        cmd.creation_flags(0x0800_0000);
    }
    #[cfg(unix)]
    {
        use std::os::unix::process::CommandExt;
        if !in_hpc {
            cmd.process_group(0);
        }
        // On Linux, `PR_SET_PDEATHSIG` triggers when the *spawning thread* exits (`JobRunner` spawns ephemeral
        // threads per job), so persistent `--worker-loop` workers rely on `serve_loop`'s stdin-EOF watchdog instead.
        #[cfg(target_os = "linux")]
        if pdeathsig {
            const PR_SET_PDEATHSIG: i32 = 1;
            const SIGKILL: usize = 9;
            extern "C" {
                fn prctl(option: i32, ...) -> i32;
                fn getppid() -> i32;
                fn _exit(status: i32) -> !;
            }
            let expected_ppid = std::process::id();
            // SAFETY: post-fork `pre_exec` hook uses only async-signal-safe `prctl`, `getppid`, and `_exit`.
            unsafe {
                cmd.pre_exec(move || {
                    if prctl(PR_SET_PDEATHSIG, SIGKILL, 0usize, 0usize, 0usize) != 0 {
                        return Err(std::io::Error::last_os_error());
                    }
                    if getppid() as u32 != expected_ppid {
                        _exit(127);
                    }
                    Ok(())
                });
            }
        }
    }
    #[cfg(not(unix))]
    let _ = in_hpc;
    #[cfg(not(target_os = "linux"))]
    let _ = pdeathsig;
}

#[cfg(feature = "hdf5")]
fn mirror_worker_status(s: &Value, base: &[String], progress: &Arc<Progress>) {
    let log = s.get("log").and_then(|l| serde_json::from_value::<Vec<String>>(l.clone()).ok()).map(|l| {
        let mut all = base.to_vec();
        all.extend(l);
        all
    });
    progress.mirror(
        s.get("stage").and_then(Value::as_str).unwrap_or(""),
        s.get("stage_seconds").and_then(Value::as_f64).unwrap_or(0.0),
        s.get("fraction").and_then(Value::as_f64),
        log,
    );
}

#[cfg(feature = "hdf5")]
fn allowed_env_fingerprint(overrides: &[(&str, String)]) -> Vec<(String, String)> {
    let clean =
        apply_env_overrides(build_clean_worker_env(std::env::vars_os(), Path::new(""), Path::new("")), overrides);
    let mut out: Vec<(String, String)> = clean
        .into_iter()
        .filter_map(|(k, v)| {
            let ks = k.to_string_lossy().into_owned();
            if matches!(ks.as_str(), "HOME" | "TEMP" | "TMP" | "TMPDIR") || ks.eq_ignore_ascii_case("NYX_WORKER_DRILL")
            {
                None
            } else {
                Some((ks, v.to_string_lossy().into_owned()))
            }
        })
        .collect();
    out.sort();
    out
}

#[cfg(feature = "hdf5")]
const MAX_IDLE_WORKERS: usize = 2;

#[cfg(feature = "hdf5")]
struct PersistentWorker {
    program: PathBuf,
    env_fingerprint: Vec<(String, String)>,
    _loop_dir: JobDir,
    child: std::process::Child,
    pid: u32,
    stdin: Option<std::process::ChildStdin>,
    stdout_rx: std::sync::mpsc::Receiver<String>,
    stderr_buf: Arc<std::sync::Mutex<String>>,
    stderr_thread: Option<std::thread::JoinHandle<()>>,
    guard: ChildGuard,
}

#[cfg(feature = "hdf5")]
enum SpawnWorker {
    Ready(Box<PersistentWorker>),
    Unsupported,
}

#[cfg(feature = "hdf5")]
impl PersistentWorker {
    fn spawn(
        program: &Path,
        env_overrides: &[(&str, String)],
        cancelled: &dyn Fn() -> bool,
    ) -> Result<SpawnWorker, Error> {
        use std::io::{BufRead, Read};
        use std::process::{Command, Stdio};
        use std::sync::mpsc;
        use std::time::{Duration, Instant};

        let loop_dir = new_job_dir(None)?;
        let worker_tmp = loop_dir.0.join("tmp");
        crate::path_guard::ensure_private_dir(&worker_tmp, 0o700)
            .map_err(|e| Error::Solver(format!("making the worker's temp folder: {e}")))?;

        let in_hpc = crate::process::in_hpc_job();
        let mut cmd = Command::new(program);
        cmd.arg("--worker-loop").stdin(Stdio::piped()).stdout(Stdio::piped()).stderr(Stdio::piped());
        configure_child_command(&mut cmd, &loop_dir.0, &worker_tmp, env_overrides, in_hpc, false);

        let mut child = cmd.spawn().map_err(|e| {
            Error::Solver(format!(
                "could not start the worker program {}: {e} (the solve was not run; run it in this process instead)",
                program.display()
            ))
        })?;
        let guard = ChildGuard::for_child(&child, in_hpc);
        let pid = child.id();
        let stdin = child.stdin.take();
        let stdout = child.stdout.take().ok_or_else(|| Error::Solver("the worker has no output".into()))?;
        let stderr = child.stderr.take().ok_or_else(|| Error::Solver("the worker has no error output".into()))?;

        let (tx, rx) = mpsc::channel::<String>();
        std::thread::spawn(move || {
            for line in std::io::BufReader::new(stdout).lines().map_while(Result::ok) {
                if tx.send(line).is_err() {
                    break;
                }
            }
        });

        let stderr_buf = Arc::new(std::sync::Mutex::new(String::new()));
        let stderr_sink = Arc::clone(&stderr_buf);
        let stderr_thread = std::thread::spawn(move || {
            let mut r = std::io::BufReader::new(stderr);
            let mut chunk = [0u8; 4096];
            loop {
                match r.read(&mut chunk) {
                    Ok(0) | Err(_) => break,
                    Ok(n) => {
                        let s = String::from_utf8_lossy(&chunk[..n]);
                        if let Ok(mut buf) = stderr_sink.lock() {
                            if buf.len() > 64 * 1024 {
                                let keep_from = buf.len() - 32 * 1024;
                                if let Some(cut) = buf[keep_from..].find('\n') {
                                    buf.drain(..keep_from + cut + 1);
                                } else {
                                    buf.drain(..keep_from);
                                }
                            }
                            buf.push_str(&s);
                        }
                    }
                }
            }
        });

        let mut pw = Self {
            program: program.to_path_buf(),
            env_fingerprint: allowed_env_fingerprint(env_overrides),
            _loop_dir: loop_dir,
            child,
            pid,
            stdin,
            stdout_rx: rx,
            stderr_buf,
            stderr_thread: Some(stderr_thread),
            guard,
        };

        let deadline = Instant::now() + Duration::from_secs(15);
        loop {
            if cancelled() {
                pw.guard.terminate(&mut pw.child);
                return Err(Error::Cancelled);
            }
            let remaining = deadline.saturating_duration_since(Instant::now());
            if remaining.is_zero() {
                pw.guard.terminate(&mut pw.child);
                return Ok(SpawnWorker::Unsupported);
            }
            match pw.stdout_rx.recv_timeout(remaining.min(Duration::from_millis(25))) {
                Ok(line) => {
                    if let Some(Ok(m)) = line.strip_prefix(PREFIX).map(serde_json::from_str::<Value>) {
                        if m.get("ready").and_then(Value::as_bool) == Some(true) {
                            if let Some(reported) =
                                m.get("pid").and_then(Value::as_u64).and_then(|v| u32::try_from(v).ok())
                            {
                                pw.pid = reported;
                            }
                            return Ok(SpawnWorker::Ready(Box::new(pw)));
                        }
                    }
                }
                Err(mpsc::RecvTimeoutError::Timeout) => {}
                Err(mpsc::RecvTimeoutError::Disconnected) => {
                    let _ = pw.child.wait();
                    return Ok(SpawnWorker::Unsupported);
                }
            }
        }
    }

    fn send_line(&mut self, json_line: &str) -> bool {
        use std::io::Write;
        let Some(ref mut stdin) = self.stdin else {
            return false;
        };
        if stdin.write_all(json_line.as_bytes()).is_err() || stdin.write_all(b"\n").is_err() || stdin.flush().is_err() {
            self.stdin = None;
            return false;
        }
        true
    }

    fn clear_job_buffers(&mut self) {
        if let Ok(mut b) = self.stderr_buf.lock() {
            b.clear();
        }
        while self.stdout_rx.try_recv().is_ok() {}
    }

    fn terminate_and_wait(&mut self) {
        self.stdin.take();
        self.guard.terminate(&mut self.child);
        if let Some(h) = self.stderr_thread.take() {
            let _ = h.join();
        }
    }

    fn finish_dead(mut self) -> Result<(std::process::ExitStatus, String), Error> {
        self.stdin.take();
        let status = self.child.wait().map_err(|e| {
            self.guard.terminate(&mut self.child);
            Error::Solver(format!("waiting for the worker: {e}"))
        })?;
        if let Some(h) = self.stderr_thread.take() {
            let _ = h.join();
        }
        let stderr = self.stderr_buf.lock().map(|s| s.clone()).unwrap_or_default();
        Ok((status, stderr))
    }

    fn shutdown(mut self) {
        use std::time::{Duration, Instant};
        let _ = self.send_line(r#"{"cmd":"shutdown"}"#);
        self.stdin.take();
        let deadline = Instant::now() + Duration::from_millis(100);
        loop {
            match self.child.try_wait() {
                Ok(Some(_)) => break,
                Ok(None) if Instant::now() < deadline => std::thread::sleep(Duration::from_millis(10)),
                _ => {
                    self.guard.terminate(&mut self.child);
                    break;
                }
            }
        }
        if let Some(h) = self.stderr_thread.take() {
            let _ = h.join();
        }
    }
}

#[cfg(feature = "hdf5")]
impl Drop for PersistentWorker {
    fn drop(&mut self) {
        if self.stderr_thread.is_some() {
            self.terminate_and_wait();
        }
    }
}

#[cfg(feature = "hdf5")]
#[derive(Default)]
struct PoolInner {
    idle: Vec<PersistentWorker>,
    unsupported_programs: std::collections::HashSet<PathBuf>,
}

/// Process-local pool of warm persistent `--worker-loop` child worker processes owned by an [`Engine`].
pub struct WorkerPool {
    #[cfg(feature = "hdf5")]
    inner: std::sync::Mutex<PoolInner>,
}

impl Default for WorkerPool {
    fn default() -> Self {
        Self::new()
    }
}

impl WorkerPool {
    pub fn new() -> Self {
        Self {
            #[cfg(feature = "hdf5")]
            inner: std::sync::Mutex::new(PoolInner::default()),
        }
    }

    #[cfg(feature = "hdf5")]
    fn is_unsupported(&self, program: &Path) -> bool {
        self.inner.lock().map(|g| g.unsupported_programs.contains(program)).unwrap_or(false)
    }

    #[cfg(feature = "hdf5")]
    fn mark_unsupported(&self, program: &Path) {
        if let Ok(mut g) = self.inner.lock() {
            g.unsupported_programs.insert(program.to_path_buf());
        }
    }

    #[cfg(feature = "hdf5")]
    fn checkout_idle(&self, program: &Path, env_fp: &[(String, String)]) -> Option<PersistentWorker> {
        let mut g = self.inner.lock().ok()?;
        let mut i = g.idle.len();
        while i > 0 {
            i -= 1;
            let matches = g.idle[i].program == program && g.idle[i].env_fingerprint == env_fp;
            if !matches {
                continue;
            }
            let mut w = g.idle.remove(i);
            if matches!(w.child.try_wait(), Ok(None)) {
                return Some(w);
            }
            w.terminate_and_wait();
        }
        None
    }

    #[cfg(feature = "hdf5")]
    fn checkin(&self, worker: PersistentWorker) {
        let mut evicted = None;
        if let Ok(mut g) = self.inner.lock() {
            if g.idle.len() >= MAX_IDLE_WORKERS {
                evicted = Some(g.idle.remove(0));
            }
            g.idle.push(worker);
        } else {
            worker.shutdown();
            return;
        }
        if let Some(old) = evicted {
            old.shutdown();
        }
    }
}

#[cfg(feature = "hdf5")]
impl Drop for WorkerPool {
    fn drop(&mut self) {
        if let Ok(mut g) = self.inner.lock() {
            for w in std::mem::take(&mut g.idle) {
                w.shutdown();
            }
        }
    }
}

/// Runs `worker --job dir` as a child and waits for it. Every `status` message goes to `on_status`; `on_spawn` gets the child's process id once
/// it runs; when `cancelled` says so the child is killed at once (the whole point of a worker: no factorisation has to be waited for) and the
/// answer is `Cancelled`. Optional `env_overrides` inject per-slot thread budgets and `budget_rx` streams mid-solve `{"cmd":"budget","threads":N}` commands.
#[cfg(feature = "hdf5")]
pub(crate) fn run_child(
    worker: &Path,
    dir: &Path,
    env_overrides: &[(&str, String)],
    budget_rx: Option<std::sync::mpsc::Receiver<usize>>,
    on_status: &mut dyn FnMut(&Value),
    on_spawn: &mut dyn FnMut(u32),
    cancelled: &dyn Fn() -> bool,
) -> Result<ChildEnd, Error> {
    use std::io::{BufRead, Write};
    use std::process::{Command, Stdio};
    use std::sync::mpsc;
    use std::time::Duration;
    let io = |what: &str, e: std::io::Error| Error::Solver(format!("{what}: {e}"));
    let abs_dir = if dir.is_relative() {
        std::env::current_dir().map(|cwd| cwd.join(dir)).unwrap_or_else(|_| dir.to_path_buf())
    } else {
        dir.to_path_buf()
    };
    let worker_tmp = abs_dir.join("tmp");
    crate::path_guard::ensure_private_dir(&worker_tmp, 0o700).map_err(|e| io("making the worker's temp folder", e))?;
    let stderr_path = dir.join("stderr.txt");
    let stderr = crate::path_guard::create_private_file_with_mode(&stderr_path, job_file_mode(dir))
        .map_err(|e| io("making the worker's log file", e))?;
    let in_hpc = crate::process::in_hpc_job();
    let mut cmd = Command::new(worker);
    cmd.arg("--job").arg(dir).stdin(Stdio::piped()).stdout(Stdio::piped()).stderr(Stdio::from(stderr));
    configure_child_command(&mut cmd, &abs_dir, &worker_tmp, env_overrides, in_hpc, true);
    let mut child = cmd.spawn().map_err(|e| {
        Error::Solver(format!(
            "could not start the worker program {}: {e} (the solve was not run; run it in this process instead)",
            worker.display()
        ))
    })?;
    let guard = ChildGuard::for_child(&child, in_hpc);
    on_spawn(child.id());
    // keeping this end open is what tells the worker its parent is alive, and delivers optional budget updates
    let mut alive_stdin = child.stdin.take();
    let stdout = child.stdout.take().ok_or_else(|| Error::Solver("the worker has no output".into()))?;
    let (tx, rx) = mpsc::channel::<String>();
    std::thread::spawn(move || {
        for line in std::io::BufReader::new(stdout).lines().map_while(Result::ok) {
            if tx.send(line).is_err() {
                break;
            }
        }
    });
    let mut done: Option<Value> = None;
    loop {
        if let Some(ref brx) = budget_rx {
            while let Ok(threads) = brx.try_recv() {
                if let Some(ref mut stdin) = alive_stdin {
                    let msg = format!("{{\"cmd\":\"budget\",\"threads\":{threads}}}\n");
                    if stdin.write_all(msg.as_bytes()).is_err() || stdin.flush().is_err() {
                        alive_stdin = None;
                    }
                }
            }
        }
        match rx.recv_timeout(Duration::from_millis(40)) {
            Ok(line) => {
                if let Some(Ok(m)) = line.strip_prefix(PREFIX).map(serde_json::from_str::<Value>) {
                    if let Some(s) = m.get("status") {
                        on_status(s);
                    } else if let Some(d) = m.get("done") {
                        done = Some(d.clone());
                    }
                }
            }
            Err(mpsc::RecvTimeoutError::Timeout) => {}
            Err(mpsc::RecvTimeoutError::Disconnected) => break,
        }
        if cancelled() {
            guard.terminate(&mut child);
            return Err(Error::Cancelled);
        }
    }
    let status = child.wait().map_err(|e| io("waiting for the worker", e))?;
    Ok(ChildEnd { done, status, stderr: std::fs::read_to_string(&stderr_path).unwrap_or_default() })
}

/// The words for a worker that ended without a `done` message.
pub(crate) fn stopped_words(status: &std::process::ExitStatus, stderr: &str) -> String {
    format!(
        "the worker process stopped without an answer ({}): the solve needed more memory than was free, or the process was ended. Nothing else was affected",
        exit_words(status, stderr)
    )
}

/// Reads what a finished worker handed back: the error it reports, the results file in `dir` and what the process cost.
#[cfg(feature = "hdf5")]
pub(crate) fn read_done(d: &Value, dir: &Path, progress: Option<&Arc<Progress>>) -> Result<RemoteDone, Error> {
    let failed = d.get("error").filter(|e| !e.is_null()).map(|e| {
        error_from(
            e.get("code").and_then(Value::as_str).unwrap_or("solver"),
            e.get("message").and_then(Value::as_str).unwrap_or("the worker failed").to_string(),
        )
    });
    let (results, mesh, meshes, fields_saved) = if d.get("has_results").and_then(Value::as_bool) == Some(true) {
        let _stage = progress.map(femcore::progress::install);
        let _s = femcore::progress::stage("reading the results of the worker");
        let stored = crate::h5io::read_results(&dir.join("results.h5")).map_err(Error::Solver)?;
        let fs = d.get("fields_saved").and_then(Value::as_bool).unwrap_or(stored.fields_saved);
        (
            stored.results,
            if fs { stored.mixed_mesh } else { None },
            if fs { stored.mixed_meshes } else { BTreeMap::new() },
            fs,
        )
    } else {
        (vec![], None, BTreeMap::new(), d.get("fields_saved").and_then(Value::as_bool).unwrap_or(true))
    };
    let run = WorkerRun {
        peak_working_set: d.get("peak_working_set").and_then(Value::as_u64),
        peak_commit: d.get("peak_commit").and_then(Value::as_u64),
        pid: d.get("pid").and_then(Value::as_u64).and_then(|v| u32::try_from(v).ok()),
        reused: false,
        shared: false,
    };
    let warm_out = std::fs::read(dir.join("warm_out.bin")).ok();
    let warm_calls = std::fs::read_to_string(dir.join("warm_calls.json"))
        .ok()
        .and_then(|t| serde_json::from_str::<Vec<Value>>(&t).ok())
        .unwrap_or_default();
    let post_analyses = std::fs::read_to_string(dir.join("post_analyses.json"))
        .ok()
        .and_then(|t| serde_json::from_str::<Vec<Value>>(&t).ok())
        .unwrap_or_default();
    Ok(RemoteDone {
        results,
        mesh,
        meshes,
        failed,
        run,
        warm_out,
        warm_calls,
        fields_saved,
        post_analyses,
        staged_h5: None,
    })
}

/// Solves `spec` in a worker and waits for it, mirroring its stage log into `progress`. A cancel on `progress` kills the worker at once.
#[cfg(feature = "hdf5")]
pub(crate) fn run_remote(spec: &RemoteSpec, progress: &Arc<Progress>) -> Result<RemoteDone, Error> {
    if progress.is_cancelled() {
        return Err(Error::Cancelled);
    }
    let dir = new_job_dir(spec.job_root.as_deref())?;
    write_job_files(&dir.0, spec)?;
    // what the job logged before the worker started (the mesh, a wait for memory) stays above the worker's own log
    let base = progress.log();
    let end = run_child(
        &spec.worker,
        &dir.0,
        &[],
        None,
        &mut |s| mirror_worker_status(s, &base, progress),
        &mut |_| {},
        &|| progress.is_cancelled(),
    )?;
    let Some(d) = end.done else {
        return Err(Error::Solver(stopped_words(&end.status, &end.stderr)));
    };
    let mut done = read_done(&d, &dir.0, Some(progress))?;
    if d.get("has_results").and_then(Value::as_bool) == Some(true) {
        let h5_path = dir.0.join("results.h5");
        if h5_path.is_file() {
            done.staged_h5 = Some(StagedJobH5 { _dir: dir, path: h5_path, fields_saved: done.fields_saved });
        }
    }
    Ok(done)
}

#[cfg(feature = "hdf5")]
enum PooledOutcome {
    Finished { done: Value, pid: u32, reused: bool },
    Unsupported,
}

#[cfg(feature = "hdf5")]
fn execute_in_pool(
    pool: &Arc<WorkerPool>,
    program: &Path,
    job_dir: &Path,
    base_log: &[String],
    progress: &Arc<Progress>,
) -> Result<PooledOutcome, Error> {
    use std::sync::mpsc;
    use std::time::Duration;

    let env_fp = allowed_env_fingerprint(&[]);
    let (mut worker, reused) = match pool.checkout_idle(program, &env_fp) {
        Some(w) => (w, true),
        None => match PersistentWorker::spawn(program, &[], &|| progress.is_cancelled())? {
            SpawnWorker::Ready(w) => (*w, false),
            SpawnWorker::Unsupported => {
                pool.mark_unsupported(program);
                return Ok(PooledOutcome::Unsupported);
            }
        },
    };

    worker.clear_job_buffers();
    let cmd_line = json!({ "cmd": "job", "dir": job_dir }).to_string();
    let mut used_reused = reused;
    if !worker.send_line(&cmd_line) {
        if used_reused {
            worker.terminate_and_wait();
            worker = match PersistentWorker::spawn(program, &[], &|| progress.is_cancelled())? {
                SpawnWorker::Ready(w) => {
                    used_reused = false;
                    *w
                }
                SpawnWorker::Unsupported => {
                    pool.mark_unsupported(program);
                    return Ok(PooledOutcome::Unsupported);
                }
            };
            worker.clear_job_buffers();
            if !worker.send_line(&cmd_line) {
                let (status, stderr) = worker.finish_dead()?;
                return Err(Error::Solver(stopped_words(&status, &stderr)));
            }
        } else {
            let (status, stderr) = worker.finish_dead()?;
            return Err(Error::Solver(stopped_words(&status, &stderr)));
        }
    }

    let mut done_val: Option<Value> = None;
    loop {
        if progress.is_cancelled() {
            worker.terminate_and_wait();
            return Err(Error::Cancelled);
        }
        match worker.stdout_rx.recv_timeout(Duration::from_millis(20)) {
            Ok(line) => {
                if let Some(Ok(m)) = line.strip_prefix(PREFIX).map(serde_json::from_str::<Value>) {
                    if let Some(s) = m.get("status") {
                        mirror_worker_status(s, base_log, progress);
                    } else if let Some(d) = m.get("done") {
                        done_val = Some(d.clone());
                        break;
                    }
                }
            }
            Err(mpsc::RecvTimeoutError::Timeout) => {}
            Err(mpsc::RecvTimeoutError::Disconnected) => break,
        }
    }

    let Some(done) = done_val else {
        let (status, stderr) = worker.finish_dead()?;
        return Err(Error::Solver(stopped_words(&status, &stderr)));
    };
    let pid = worker.pid;
    pool.checkin(worker);
    Ok(PooledOutcome::Finished { done, pid, reused: used_reused })
}

/// Outcome read back from an isolated `sensitivity_run` or `optimize_run` worker execution.
pub(crate) enum TaskDone {
    Sensitivity { reply: Value, worker: WorkerRun },
    Optimize(Box<OptimizeOutcome>),
}

#[cfg(feature = "hdf5")]
fn execute_staged_dir(
    pool: &Arc<WorkerPool>,
    worker_program: &Path,
    dir: &Path,
    base_log: &[String],
    progress: &Arc<Progress>,
) -> Result<(Value, Option<u32>, bool), Error> {
    let use_single_shot = crate::process::is_sandbox_env_enabled(std::env::var("NYX_WORKER_SANDBOX").ok().as_deref())
        || std::env::var("NYX_WORKER_PERSISTENT").as_deref() == Ok("0")
        || pool.is_unsupported(worker_program);
    if !use_single_shot {
        match execute_in_pool(pool, worker_program, dir, base_log, progress)? {
            PooledOutcome::Finished { done, pid, reused } => return Ok((done, Some(pid), reused)),
            PooledOutcome::Unsupported => {}
        }
    }
    let end = run_child(
        worker_program,
        dir,
        &[],
        None,
        &mut |s| mirror_worker_status(s, base_log, progress),
        &mut |_| {},
        &|| progress.is_cancelled(),
    )?;
    let Some(d) = end.done else {
        return Err(Error::Solver(stopped_words(&end.status, &end.stderr)));
    };
    let pid = d.get("pid").and_then(Value::as_u64).and_then(|v| u32::try_from(v).ok());
    Ok((d, pid, false))
}

#[cfg(feature = "hdf5")]
fn worker_run_from_done(d: &Value, pid: Option<u32>, reused: bool) -> WorkerRun {
    WorkerRun {
        peak_working_set: d.get("peak_working_set").and_then(Value::as_u64),
        peak_commit: d.get("peak_commit").and_then(Value::as_u64),
        pid: d.get("pid").and_then(Value::as_u64).and_then(|v| u32::try_from(v).ok()).or(pid),
        reused,
        shared: false,
    }
}

#[cfg(feature = "hdf5")]
fn build_model_from_stored(
    proj: &Project,
    target: &str,
    stored: &crate::h5io::Stored,
) -> Result<Option<Arc<MeshedModel>>, Error> {
    let md = stored
        .mixed_meshes
        .get(target)
        .cloned()
        .or_else(|| stored.mixed_mesh.clone())
        .or_else(|| femcore::mesh::MixedDiscretisation::from_simplex_mesh(&stored.mesh).ok());
    let Some(md) = md else {
        return Ok(None);
    };
    let ev = Arc::new(
        geom::eval::Evaluator::new()
            .eval_with_assets(&proj.geometry, geom::eval::Tier::Complex, &proj.plc_assets)
            .map_err(|e| Error::invalid(format!("worker geometry eval failed: {e}")))?,
    );
    let labels = ev.label_map().map_err(|e| Error::invalid(format!("worker label map failed: {e}")))?;
    let ms = proj.mesh_for(target);
    let sweep_axis = ms.sweep.as_ref().map(|_| ms.resolved_sweep_axis());
    Ok(Some(Arc::new(MeshedModel::from_mixed_swept(md, ev, labels, sweep_axis)?)))
}

/// Solves `spec` using a persistent `--worker-loop` worker in `pool` when available (keeping materials,
/// cached meshes, Rayon pool, and `femcore` symbolic cache warm across sequential solves), falling back
/// cleanly to single-shot [`run_remote`] when `NYX_WORKER_SANDBOX` is enabled, `NYX_WORKER_PERSISTENT=0`,
/// or a custom worker binary does not implement `--worker-loop`.
#[cfg(feature = "hdf5")]
pub(crate) fn run_remote_pooled(
    pool: &Arc<WorkerPool>,
    spec: &RemoteSpec,
    progress: &Arc<Progress>,
) -> Result<RemoteDone, Error> {
    if progress.is_cancelled() {
        return Err(Error::Cancelled);
    }
    let dir = new_job_dir(spec.job_root.as_deref())?;
    write_job_files(&dir.0, spec)?;
    let base = progress.log();
    let (d, pid, reused) = execute_staged_dir(pool, &spec.worker, &dir.0, &base, progress)?;
    let mut done = read_done(&d, &dir.0, Some(progress))?;
    done.run.pid = done.run.pid.or(pid);
    done.run.reused = reused;
    if d.get("has_results").and_then(Value::as_bool) == Some(true) {
        let h5_path = dir.0.join("results.h5");
        if h5_path.is_file() {
            done.staged_h5 = Some(StagedJobH5 { _dir: dir, path: h5_path, fields_saved: done.fields_saved });
        }
    }
    Ok(done)
}

/// Runs `sensitivity_run` or `optimize_run` in an isolated `--worker-loop` / `--job` worker process.
#[cfg(feature = "hdf5")]
pub(crate) fn run_remote_task_pooled(
    pool: &Arc<WorkerPool>,
    spec: &RemoteSpec,
    kind: &str,
    args: &Value,
    progress: &Arc<Progress>,
) -> Result<TaskDone, Error> {
    if progress.is_cancelled() {
        return Err(Error::Cancelled);
    }
    let dir = new_job_dir(spec.job_root.as_deref())?;
    write_job_files_kind(&dir.0, spec, Some((kind, args)), 0o600)?;
    let base = progress.log();
    let (d, pid, reused) = execute_staged_dir(pool, &spec.worker, &dir.0, &base, progress)?;
    if let Some(err) = d.get("error").filter(|e| !e.is_null()) {
        return Err(error_from(
            err.get("code").and_then(Value::as_str).unwrap_or("solver"),
            err.get("message").and_then(Value::as_str).unwrap_or("the worker failed").to_string(),
        ));
    }
    let worker = worker_run_from_done(&d, pid, reused);
    let reply_text = std::fs::read_to_string(dir.0.join("reply.json"))
        .map_err(|e| Error::Solver(format!("reading worker reply.json: {e}")))?;
    let reply: Value =
        serde_json::from_str(&reply_text).map_err(|e| Error::Solver(format!("parsing worker reply.json: {e}")))?;

    if kind == "sensitivity" {
        return Ok(TaskDone::Sensitivity { reply, worker });
    }

    let apply_project = d.get("has_project_out").and_then(Value::as_bool) == Some(true);
    let updated_project = if apply_project {
        let p_text = std::fs::read_to_string(dir.0.join("project_out.nyx.json"))
            .map_err(|e| Error::Solver(format!("reading worker project_out.nyx.json: {e}")))?;
        Some(Project::from_json(&p_text).map_err(|e| Error::Solver(e.to_string()))?)
    } else {
        None
    };

    let target = reply
        .get("physics")
        .and_then(Value::as_str)
        .map(String::from)
        .unwrap_or_else(|| spec.targets.first().cloned().unwrap_or_default());
    let final_mesh_own = updated_project.as_ref().is_some_and(|p| p.has_own_mesh(&target));

    let (final_result, final_model) = if d.get("has_results").and_then(Value::as_bool) == Some(true) {
        let _installed = femcore::progress::install(progress);
        let _s = femcore::progress::stage("reading the results of the worker");
        let stored = crate::h5io::read_results(&dir.0.join("results.h5")).map_err(Error::Solver)?;
        let res = stored.results.iter().find(|(c, _)| c == &target).map(|(_, r)| r.clone());
        let mdl = match updated_project.as_ref() {
            Some(proj) => build_model_from_stored(proj, &target, &stored)?,
            None => None,
        };
        (res, mdl)
    } else {
        (None, None)
    };

    Ok(TaskDone::Optimize(Box::new(OptimizeOutcome {
        target,
        apply_project,
        updated_project,
        final_result,
        final_model,
        final_mesh_own,
        worker: Some(worker),
        algorithm: reply.get("algorithm").and_then(Value::as_str).unwrap_or("lbfgs").to_string(),
        total_iters: reply.get("iterations").and_then(Value::as_u64).unwrap_or(0) as usize,
        init_obj: reply.get("initial_objective").and_then(Value::as_f64).unwrap_or(0.0),
        final_obj: reply.get("final_objective").and_then(Value::as_f64).unwrap_or(0.0),
        seconds: reply.get("seconds").and_then(Value::as_f64).unwrap_or(0.0),
        reply,
    })))
}

#[cfg(not(feature = "hdf5"))]
pub(crate) fn run_remote(_spec: &RemoteSpec, _progress: &Arc<Progress>) -> Result<RemoteDone, Error> {
    Err(Error::Unsupported(
        "this build of nyx has no HDF5 support, which a worker needs to hand results back; solve in this process"
            .into(),
    ))
}

#[cfg(not(feature = "hdf5"))]
pub(crate) fn run_remote_pooled(
    _pool: &Arc<WorkerPool>,
    spec: &RemoteSpec,
    progress: &Arc<Progress>,
) -> Result<RemoteDone, Error> {
    run_remote(spec, progress)
}

#[cfg(not(feature = "hdf5"))]
pub(crate) fn run_remote_task_pooled(
    _pool: &Arc<WorkerPool>,
    _spec: &RemoteSpec,
    _kind: &str,
    _args: &Value,
    _progress: &Arc<Progress>,
) -> Result<TaskDone, Error> {
    Err(Error::Unsupported(
        "this build of nyx has no HDF5 support, which a worker needs to hand results back; run in this process".into(),
    ))
}

/// True when the native mixed mesh a worker stored matches the parent's (meshing is deterministic, ADR 55).
pub(crate) fn same_mixed_mesh(a: &femcore::mesh::MixedDiscretisation, b: &femcore::mesh::MixedDiscretisation) -> bool {
    femcore::transfer::same_mixed_mesh(a, b)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn new_job_dir_creates_unpredictable_private_dirs_and_cleans_up() {
        let d1 = new_job_dir(None).unwrap();
        let d2 = new_job_dir(None).unwrap();
        assert_ne!(d1.0, d2.0);
        let n1 = d1.0.file_name().unwrap().to_str().unwrap().to_string();
        let n2 = d2.0.file_name().unwrap().to_str().unwrap().to_string();
        let pid_prefix = format!("nyx-job-{}-", std::process::id());
        assert!(n1.starts_with(&pid_prefix) && n2.starts_with(&pid_prefix));
        let tok1 = &n1[pid_prefix.len()..];
        let tok2 = &n2[pid_prefix.len()..];
        assert!(tok1.len() >= 32 && tok1.bytes().all(|b| b.is_ascii_hexdigit()), "non-predictable hex token: {n1}");
        assert!(tok2.len() >= 32 && tok2.bytes().all(|b| b.is_ascii_hexdigit()), "non-predictable hex token: {n2}");
        assert_ne!(tok1, tok2);

        for p in [&d1.0, &d2.0] {
            let meta = std::fs::symlink_metadata(p).unwrap();
            assert!(!crate::path_guard::is_reparse_or_symlink(&meta));
            assert!(meta.is_dir());
            #[cfg(unix)]
            {
                use std::os::unix::fs::MetadataExt;
                assert_eq!(meta.mode() & 0o777, 0o700);
                assert_eq!(meta.uid(), crate::path_guard::current_euid());
            }
        }

        let p1 = d1.0.clone();
        drop(d1);
        assert!(!p1.exists(), "JobDir Drop must remove temp dir");
    }

    #[test]
    fn new_job_dir_with_job_root_uses_workspace_tmp_jobs_and_cleans_up() {
        let ws = crate::path_guard::create_private_temp_dir("nyx-ws-job-root").unwrap();
        let job_root = ws.join(".tmp-jobs");
        let dir = new_job_dir(Some(&job_root)).unwrap();
        assert!(dir.0.starts_with(&job_root), "expected {} under {}", dir.0.display(), job_root.display());
        let p = dir.0.clone();
        drop(dir);
        assert!(!p.exists(), "JobDir Drop must remove workspace job dir");
        assert!(job_root.is_dir());
        let _ = std::fs::remove_dir_all(&ws);
    }

    #[cfg(feature = "hdf5")]
    #[test]
    fn write_job_files_writes_private_files() {
        let dir = new_job_dir(None).unwrap();
        let spec = RemoteSpec {
            worker: PathBuf::from("nyx-worker"),
            project_json: "{}".into(),
            materials: BTreeMap::new(),
            targets: vec!["dfs".into()],
            warm: None,
            save_fields: true,
            post_analyses: vec![],
            retain_amr_data: false,
            path_roots: Vec::new(),
            job_root: None,
            seed: None,
        };
        write_job_files(&dir.0, &spec).unwrap();
        for name in ["project.nyx.json", "job.json"] {
            let p = dir.0.join(name);
            assert!(p.is_file());
            #[cfg(unix)]
            {
                use std::os::unix::fs::MetadataExt;
                let meta = std::fs::symlink_metadata(&p).unwrap();
                assert_eq!(meta.mode() & 0o777, 0o600);
            }
        }
    }

    #[test]
    fn clean_worker_env_filters_secrets_and_isolates_home_and_tmp() {
        use std::ffi::OsString;
        let job_dir = new_job_dir(None).unwrap();
        let tmp_dir = job_dir.0.join("tmp");
        crate::path_guard::ensure_private_dir(&tmp_dir, 0o700).unwrap();

        let input = vec![
            (OsString::from("PATH"), OsString::from("/usr/bin")),
            (OsString::from("NYX_THREADS"), OsString::from("4")),
            (OsString::from("CUDA_VISIBLE_DEVICES"), OsString::from("0")),
            (OsString::from("SLURM_JOB_ID"), OsString::from("99")),
            (OsString::from("PBS_JOBID"), OsString::from("12.pbs")),
            (OsString::from("LSB_JOBID"), OsString::from("77")),
            (OsString::from("OMPI_COMM_WORLD_RANK"), OsString::from("0")),
            (OsString::from("PMI_SIZE"), OsString::from("1")),
            (OsString::from("ROCR_VISIBLE_DEVICES"), OsString::from("0")),
            (OsString::from("HIP_VISIBLE_DEVICES"), OsString::from("0")),
            (OsString::from("VK_ICD_FILENAMES"), OsString::from("/icd.json")),
            (OsString::from("SystemRoot"), OsString::from("C:\\Windows")),
            (OsString::from("WINDIR"), OsString::from("C:\\Windows")),
            (OsString::from("LOCALAPPDATA"), OsString::from("C:\\Users\\x\\AppData\\Local")),
            (OsString::from("ProgramData"), OsString::from("C:\\ProgramData")),
            (OsString::from("LD_LIBRARY_PATH"), OsString::from("/opt/lib")),
            // Denied secrets & overrides
            (OsString::from("AWS_SECRET_ACCESS_KEY"), OsString::from("supersecret")),
            (OsString::from("MP_API_KEY"), OsString::from("secret_mp")),
            (OsString::from("HOME"), OsString::from("/home/attacker")),
            (OsString::from("TEMP"), OsString::from("/tmp")),
            (OsString::from("TMP"), OsString::from("/tmp")),
            (OsString::from("TMPDIR"), OsString::from("/tmp")),
            (OsString::from("OMP_NUM_THREADS"), OsString::from("64")),
        ];

        let out = build_clean_worker_env(input, &job_dir.0, &tmp_dir);
        let map: std::collections::BTreeMap<String, String> = out
            .clone()
            .into_iter()
            .map(|(k, v)| (k.to_string_lossy().into_owned(), v.to_string_lossy().into_owned()))
            .collect();

        assert!(!map.contains_key("AWS_SECRET_ACCESS_KEY"));
        assert!(!map.contains_key("MP_API_KEY"));
        assert_eq!(map.get("PATH").map(String::as_str), Some("/usr/bin"));
        assert_eq!(map.get("NYX_THREADS").map(String::as_str), Some("4"));
        assert_eq!(map.get("CUDA_VISIBLE_DEVICES").map(String::as_str), Some("0"));
        assert_eq!(map.get("SLURM_JOB_ID").map(String::as_str), Some("99"));
        assert_eq!(map.get("OMP_NUM_THREADS").map(String::as_str), Some("1"));
        assert_eq!(map.get("HOME").map(String::as_str), Some(job_dir.0.to_string_lossy().as_ref()));
        for k in ["TEMP", "TMP", "TMPDIR"] {
            assert_eq!(map.get(k).map(String::as_str), Some(tmp_dir.to_string_lossy().as_ref()));
        }

        let overridden =
            apply_env_overrides(out, &[("NYX_THREADS", "6".to_string()), ("NYX_FACTOR_THREADS", "4".to_string())]);
        let ov_map: std::collections::BTreeMap<String, String> = overridden
            .into_iter()
            .map(|(k, v)| (k.to_string_lossy().into_owned(), v.to_string_lossy().into_owned()))
            .collect();
        assert!(!ov_map.contains_key("AWS_SECRET_ACCESS_KEY"));
        assert_eq!(ov_map.get("NYX_THREADS").map(String::as_str), Some("6"));
        assert_eq!(ov_map.get("NYX_FACTOR_THREADS").map(String::as_str), Some("4"));
        assert_eq!(ov_map.get("OMP_NUM_THREADS").map(String::as_str), Some("1"));
    }

    #[test]
    fn stdin_budget_command_parser_accepts_valid_json_and_ignores_other_input() {
        assert_eq!(parse_stdin_budget_cmd(r#"{"cmd":"budget","threads":4}"#), Some(4));
        assert_eq!(parse_stdin_budget_cmd("  {\"cmd\":\"budget\",\"threads\":0}\n"), Some(0));
        assert_eq!(parse_stdin_budget_cmd(r#"{"cmd":"other","threads":4}"#), None);
        assert_eq!(parse_stdin_budget_cmd("not json"), None);
    }

    #[test]
    fn exit_words_highlights_oom_stderr() {
        let status = std::process::Command::new(if cfg!(windows) { "cmd" } else { "sh" })
            .args(if cfg!(windows) { ["/C", "exit 3"] } else { ["-c", "exit 3"] })
            .status()
            .unwrap();
        let msg = exit_words(&status, "memory allocation of 8589934592 bytes failed");
        assert!(msg.starts_with("out of memory in solver worker"), "{msg}");
        assert!(msg.contains("exit code 3"), "{msg}");
    }
}
