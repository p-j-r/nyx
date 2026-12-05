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
use crate::jobs::WorkerRun;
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
    let push_assign = |m: &nyx_physics::MaterialAssign, stack: &mut Vec<String>| match m {
        nyx_physics::MaterialAssign::Named(n) => stack.push(n.clone()),
        nyx_physics::MaterialAssign::Oriented { material, .. } => stack.push(material.clone()),
        nyx_physics::MaterialAssign::Props(_) | nyx_physics::MaterialAssign::PropsTensor(_) => {}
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
/// `shared_queue::run_queue`). Returns the exit code (0 when it ran, whatever the solve's outcome: the outcome is in the `done` message).
pub fn serve(args: &[String]) -> i32 {
    if let [flag, workspace] = args {
        if flag == "--worker" {
            return serve_queue(Path::new(workspace));
        }
    }
    let dir = match args {
        [flag, dir] if flag == "--job" => PathBuf::from(dir),
        _ => {
            eprintln!("usage: nyx-worker --job FOLDER   (a folder written by an engine: project.nyx.json and job.json; this program is started by nyx, not by hand)
       nyx-worker --worker WORKSPACE   (the queue worker of a workspace folder)");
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
                &json!({ "done": { "ok": false, "error": { "code": "solver", "message": message }, "has_results": false } }),
            );
            1
        }
    }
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
fn serve_job(dir: &Path) -> Result<(), String> {
    let file_mode = job_file_mode(dir);
    let read =
        |name: &str| std::fs::read_to_string(dir.join(name)).map_err(|e| format!("{}: {e}", dir.join(name).display()));
    let job: Value = serde_json::from_str(&read("job.json")?).map_err(|e| format!("job.json: {e}"))?;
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
    let base_dirs = crate::materials::default_dirs();
    let library = if base_dirs.is_empty() {
        femcore::material::Library::default().with_texts(&texts)
    } else {
        let (base_lib, _) = crate::materials::load_library(&base_dirs);
        femcore::material::BaseLibrary::from_library(base_lib).to_library().with_texts(&texts)
    }
    .map_err(|errs| {
        format!("the materials do not read: {}", errs.iter().map(|e| e.to_string()).collect::<Vec<_>>().join("; "))
    })?;
    let mut e = Engine::with(crate::registry(), Arc::new(crate::meshing::FemcoreMesher));
    e.set_base_library(library);
    e.set_project(project);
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
    if job.get("seed_results").and_then(Value::as_bool) == Some(true) {
        let seed_path = dir.join("seed_results.h5");
        if seed_path.is_file() {
            let stored = crate::h5io::read_results(&seed_path)?;
            e.install_seeded_results(&stored).map_err(|err| err.to_string())?;
        }
    }
    if std::env::var("NYX_WORKER_DRILL").as_deref() == Ok("abort") {
        // a crash drill for the tests: the process dies the way one does when the allocator gives up, with no answer
        std::process::abort();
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
    let mut sent_log = 0usize;
    let mut sent_last = String::new();
    let outcome = loop {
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
            other => break other,
        }
    };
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
            let refs: Vec<(String, &SolveResult)> = s.results.iter().map(|(c, r)| (c.clone(), r.as_ref())).collect();
            let (primary_mesh, own_mixed_meshes) = crate::meshing::snapshot_mixed_mesh(&s.model, &refs, &s.own_models);
            let own_mesh_refs: BTreeMap<String, &femcore::mesh::MixedDiscretisation> =
                own_mixed_meshes.iter().map(|(c, m)| (c.clone(), m.as_ref())).collect();
            let h5_path = dir.join("results.h5");
            crate::h5io::write_results_mixed(
                &h5_path,
                &s.project,
                &primary_mesh,
                &own_mesh_refs,
                &refs,
                crate::h5io::FieldStorageLayout::L2ShuffleLzfPacked,
                save_fields,
                Some(&s.checks),
                Some(&s.materials),
            )?;
            #[cfg(unix)]
            {
                use std::os::unix::fs::PermissionsExt;
                let _ = std::fs::set_permissions(&h5_path, std::fs::Permissions::from_mode(file_mode));
            }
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
        })
    });
    say(&json!({ "done": {
        "ok": error.is_none(),
        "error": error.as_ref().map(|e| json!({ "code": e.code(), "message": e.to_string() })),
        "has_results": has_results,
        "fields_saved": save_fields,
        "peak_working_set": ws, "peak_commit": commit,
        "size": size,
    } }));
    Ok(())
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
    match status.code() {
        Some(c) => format!(
            "exit code {c}{}{tail}",
            if c < 0 || c as u32 >= 0xC000_0000 {
                format!(" (0x{:08X}: the process crashed or ran out of memory)", c as u32)
            } else {
                String::new()
            }
        ),
        None => format!("it was ended by a signal{tail}"),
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
    let io = |what: &str, e: std::io::Error| Error::Solver(format!("{what}: {e}"));
    crate::path_guard::write_private_file_with_mode(
        &dir.join("project.nyx.json"),
        spec.project_json.as_bytes(),
        unix_mode,
    )
    .map_err(|e| io("writing the job's project", e))?;
    let job_bytes = json!({
        "targets": spec.targets,
        "materials": spec.materials,
        "warm": spec.warm.is_some(),
        "seed_results": spec.seed.is_some(),
        "save_fields": spec.save_fields,
        "retain_amr_data": spec.retain_amr_data,
        "post_analyses": spec.post_analyses,
        "path_roots": spec.path_roots.iter().map(|p| p.to_string_lossy().into_owned()).collect::<Vec<_>>(),
        "path_root": spec.path_roots.first().map(|p| p.to_string_lossy().into_owned()),
    })
    .to_string();
    crate::path_guard::write_private_file_with_mode(&dir.join("job.json"), job_bytes.as_bytes(), unix_mode)
        .map_err(|e| io("writing the job's description", e))?;
    if let Some(seed) = &spec.seed {
        let own_refs: BTreeMap<String, &femcore::mesh::MixedDiscretisation> =
            seed.own_meshes.iter().map(|(c, m)| (c.clone(), m)).collect();
        let refs: Vec<(String, &SolveResult)> = seed.results.iter().map(|(c, r)| (c.clone(), r)).collect();
        let seed_path = dir.join("seed_results.h5");
        crate::h5io::write_results_mixed(
            &seed_path,
            &seed.project,
            &seed.primary_mesh,
            &own_refs,
            &refs,
            crate::h5io::FieldStorageLayout::L2ShuffleLzfPacked,
            true,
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
    cmd.arg("--job").arg(dir).stdin(Stdio::piped()).stdout(Stdio::piped()).stderr(Stdio::from(stderr)).env_clear();
    let clean_env =
        apply_env_overrides(build_clean_worker_env(std::env::vars_os(), &abs_dir, &worker_tmp), env_overrides);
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
        #[cfg(target_os = "linux")]
        {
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
    let mut child = cmd.spawn().map_err(|e| {
        Error::Solver(format!(
            "could not start the worker program {}: {e} (the solve was not run; run it in this process instead)",
            worker.display()
        ))
    })?;
    #[cfg(windows)]
    let _child_job = if !in_hpc { crate::process::ChildJob::kill_on_close_for(&child) } else { None };
    #[cfg(not(any(windows, unix)))]
    let _ = in_hpc;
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
            #[cfg(windows)]
            if let Some(ref job) = _child_job {
                job.terminate(1);
            }
            #[cfg(unix)]
            if !in_hpc {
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
            let _ = child.kill();
            let _ = child.wait();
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
        &mut |s| {
            let log = s.get("log").and_then(|l| serde_json::from_value::<Vec<String>>(l.clone()).ok()).map(|l| {
                let mut all = base.clone();
                all.extend(l);
                all
            });
            progress.mirror(
                s.get("stage").and_then(Value::as_str).unwrap_or(""),
                s.get("stage_seconds").and_then(Value::as_f64).unwrap_or(0.0),
                s.get("fraction").and_then(Value::as_f64),
                log,
            );
        },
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

#[cfg(not(feature = "hdf5"))]
pub(crate) fn run_remote(_spec: &RemoteSpec, _progress: &Arc<Progress>) -> Result<RemoteDone, Error> {
    Err(Error::Unsupported(
        "this build of nyx has no HDF5 support, which a worker needs to hand results back; solve in this process"
            .into(),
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
}
