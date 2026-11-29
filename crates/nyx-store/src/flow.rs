// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! One workflow folder: `workflow.json`, `history.jsonl`, `notes.md`, `specs/` and one folder per experiment.
//!
//! ```text
//! <slug>_<id>/                  the folder never moves when the title changes
//!   workflow.json               the manifest (KB)
//!   history.jsonl               versions of the set-up
//!   notes.md                    free text
//!   specs/<hash>.nyx.json        frozen specs, content addressed (versions and runs point here)
//!   analysis/                   scripts (never run until the person approves them)
//!   <experiment id>/
//!     experiment.nyx.json        the current spec (a `nyx_project`, as the app saves it)
//!     runs.jsonl                append-only run records
//!     runs/<run id>/            heavy and deletable: log.txt, results.h5, ...
//! ```
//!
//! Every write of a whole file is write-then-rename. The manifest's run digest is derived from `runs.jsonl` and rebuilt when it is missing
//! or stale, so a crash never loses a run.

use crate::model::*;
use crate::runs::{self, RunPatch, RunRecord};
use crate::util::*;
use crate::versions::{self, Version, VersionKind};
use serde::{Deserialize, Serialize};
use std::io::Write;
use std::path::{Path, PathBuf};

/// Automatic versions closer than this on the same experiment (and with no run on the earlier one) are merged.
pub const MERGE_SECS: i64 = 300;

/// Metadata stored inside `<workflow_root>/workflow.lock`.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct LockInfo {
    pub pid: u32,
    pub started_at: i64,
    pub heartbeat: i64,
    pub token: String,
}

const LOCK_STALE_SECS: i64 = 15;

#[cfg(windows)]
fn is_pid_alive(pid: u32) -> bool {
    if pid == 0 {
        return false;
    }
    const PROCESS_QUERY_LIMITED_INFORMATION: u32 = 0x1000;
    const STILL_ACTIVE: u32 = 259;
    extern "system" {
        fn OpenProcess(dwDesiredAccess: u32, bInheritHandle: i32, dwProcessId: u32) -> *mut std::ffi::c_void;
        fn GetExitCodeProcess(hProcess: *mut std::ffi::c_void, lpExitCode: *mut u32) -> i32;
        fn CloseHandle(hObject: *mut std::ffi::c_void) -> i32;
    }
    // SAFETY: Standard Win32 process handle query; handle is always closed when non-null.
    unsafe {
        let handle = OpenProcess(PROCESS_QUERY_LIMITED_INFORMATION, 0, pid);
        if handle.is_null() {
            return std::io::Error::last_os_error().raw_os_error() == Some(5);
        }
        let mut exit_code: u32 = 0;
        let ok = GetExitCodeProcess(handle, &mut exit_code);
        CloseHandle(handle);
        ok != 0 && exit_code == STILL_ACTIVE
    }
}

#[cfg(target_os = "linux")]
fn is_pid_alive(pid: u32) -> bool {
    pid > 0 && Path::new(&format!("/proc/{pid}")).exists()
}

#[cfg(all(unix, not(target_os = "linux")))]
fn is_pid_alive(pid: u32) -> bool {
    if pid == 0 || pid > i32::MAX as u32 {
        return false;
    }
    extern "C" {
        fn kill(pid: i32, sig: i32) -> i32;
    }
    // SAFETY: Signal 0 only probes process existence without sending a signal.
    unsafe {
        if kill(pid as i32, 0) == 0 {
            return true;
        }
    }
    std::io::Error::last_os_error().raw_os_error() == Some(1)
}

#[cfg(all(not(windows), not(unix)))]
fn is_pid_alive(_pid: u32) -> bool {
    false
}

fn read_lock_info(path: &Path) -> Result<LockInfo, String> {
    let mut last_err = String::new();
    for attempt in 0..10 {
        match std::fs::read_to_string(path) {
            Ok(text) => match serde_json::from_str::<LockInfo>(&text) {
                Ok(info) => return Ok(info),
                Err(e) => last_err = e.to_string(),
            },
            Err(e) => last_err = e.to_string(),
        }
        if attempt < 9 {
            std::thread::sleep(std::time::Duration::from_millis(10));
        }
    }
    Err(io_err(path, last_err))
}

/// Advisory exclusive lock on `<workflow_root>/workflow.lock` with heartbeat and token verification.
#[derive(Debug)]
pub struct WorkflowLock {
    path: PathBuf,
    pub info: LockInfo,
}

impl WorkflowLock {
    fn try_create(path: &Path) -> std::io::Result<WorkflowLock> {
        let now = now_secs();
        let info = LockInfo {
            pid: std::process::id(),
            started_at: now,
            heartbeat: now,
            token: short_id(),
        };
        let mut f = std::fs::OpenOptions::new().write(true).create_new(true).open(path)?;
        let json = serde_json::to_string(&info).map_err(std::io::Error::other)?;
        f.write_all(json.as_bytes())?;
        f.flush()?;
        drop(f);
        Ok(WorkflowLock { path: path.to_path_buf(), info })
    }

    /// Acquires `<root>/workflow.lock`. Returns `Ok(Ok(lock))` on success, or `Ok(Err(holder))` if an active lock is held.
    pub fn acquire(root: &Path) -> Result<Result<WorkflowLock, LockInfo>, String> {
        std::fs::create_dir_all(root).map_err(|e| io_err(root, e))?;
        let path = root.join("workflow.lock");
        for _ in 0..3 {
            match Self::try_create(&path) {
                Ok(lock) => {
                    let on_disk = read_lock_info(&path)?;
                    if on_disk.token == lock.info.token {
                        return Ok(Ok(lock));
                    }
                    std::mem::forget(lock);
                    return Ok(Err(on_disk));
                }
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                    let existing = match read_lock_info(&path) {
                        Ok(info) => info,
                        Err(_) if !path.exists() => continue,
                        Err(err) => return Err(err),
                    };
                    let stale = now_secs() - existing.heartbeat > LOCK_STALE_SECS;
                    if stale && !is_pid_alive(existing.pid) {
                        let _ = std::fs::remove_file(&path);
                        continue;
                    }
                    return Ok(Err(existing));
                }
                Err(e) => return Err(io_err(&path, e)),
            }
        }
        match read_lock_info(&path) {
            Ok(existing) => Ok(Err(existing)),
            Err(e) => Err(e),
        }
    }

    /// Updates the heartbeat timestamp in `workflow.lock` if this lock still owns the token on disk.
    pub fn refresh(&mut self) -> Result<(), String> {
        let on_disk = read_lock_info(&self.path)?;
        if on_disk.token != self.info.token {
            return Err(format!("{}: workflow lock was taken over", self.path.display()));
        }
        self.info.heartbeat = now_secs();
        let json = serde_json::to_string(&self.info).map_err(|e| e.to_string())?;
        write_atomic(&self.path, json.as_bytes()).map_err(|e| io_err(&self.path, e))
    }

    /// Forcibly replaces any existing lock at `<root>/workflow.lock` with a new lock owned by this process.
    pub fn take_over(root: &Path) -> Result<WorkflowLock, String> {
        std::fs::create_dir_all(root).map_err(|e| io_err(root, e))?;
        let path = root.join("workflow.lock");
        match std::fs::remove_file(&path) {
            Ok(()) => {}
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
            Err(e) => return Err(io_err(&path, e)),
        }
        let lock = Self::try_create(&path).map_err(|e| io_err(&path, e))?;
        let on_disk = read_lock_info(&path)?;
        if on_disk.token != lock.info.token {
            std::mem::forget(lock);
            return Err(format!("{}: workflow lock was taken over concurrently", path.display()));
        }
        Ok(lock)
    }

    fn remove_if_owned(&self) -> Result<(), String> {
        let Ok(text) = std::fs::read_to_string(&self.path) else {
            return Ok(());
        };
        let Ok(on_disk) = serde_json::from_str::<LockInfo>(&text) else {
            return Ok(());
        };
        if on_disk.token == self.info.token {
            match std::fs::remove_file(&self.path) {
                Ok(()) => {}
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
                Err(e) => return Err(io_err(&self.path, e)),
            }
        }
        Ok(())
    }

    /// Releases the lock if its token still matches the file on disk.
    pub fn release(self) -> Result<(), String> {
        let res = self.remove_if_owned();
        std::mem::forget(self);
        res
    }
}

impl Drop for WorkflowLock {
    fn drop(&mut self) {
        let _ = self.remove_if_owned();
    }
}

#[derive(Debug)]
pub struct WorkflowDir {
    pub root: PathBuf,
    pub wf: Workflow,
    /// Makes the search card of an experiment from its spec value. The default reads only the title; the engine sets its own
    /// (`create_with`, `open_with`), because the store does not know what a project looks like (R21, R25).
    pub card_of: CardFn,
    loaded_manifest_hash: String,
}

/// A function from the value of a spec to its card.
pub type CardFn = fn(&serde_json::Value) -> Card;

/// The value of a spec text: the project as JSON.
fn parse_spec(text: &str) -> Result<serde_json::Value, String> {
    serde_json::from_str(text).map_err(|e| format!("not a nyx project: {e}"))
}

impl WorkflowDir {
    // ------------------------------------------------------------------------------------------------------ paths

    pub fn manifest_path(&self) -> PathBuf {
        self.root.join("workflow.json")
    }
    pub fn history_path(&self) -> PathBuf {
        self.root.join("history.jsonl")
    }
    pub fn notes_path(&self) -> PathBuf {
        self.root.join("notes.md")
    }
    pub fn spec_path(&self, eid: &str) -> PathBuf {
        self.root.join(eid).join("experiment.nyx.json")
    }
    pub fn runs_path(&self, eid: &str) -> PathBuf {
        self.root.join(eid).join("runs.jsonl")
    }
    pub fn run_dir(&self, eid: &str, rid: &str) -> PathBuf {
        self.root.join(eid).join("runs").join(rid)
    }
    pub fn frozen_path(&self, hash: &str) -> PathBuf {
        self.root.join("specs").join(format!("{}.nyx.json", hash.replace(':', "-")))
    }

    // ------------------------------------------------------------------------------------------------------ create, open, save

    /// Creates the folder `<workspace>/<slug>_<id>` with one experiment holding `spec_json` (the first version).
    pub fn create(workspace: &Path, title: &str, origin: &str, spec_json: &str) -> Result<WorkflowDir, String> {
        Self::create_as(workspace, None, title, origin, spec_json)
    }

    /// Like `create` with a chosen id (a draft that has lived in a tab keeps the id it was shown under).
    pub fn create_as(workspace: &Path, id: Option<&str>, title: &str, origin: &str, spec_json: &str) -> Result<WorkflowDir, String> {
        Self::create_with(workspace, id, title, origin, spec_json, crate::card::plain)
    }

    /// Like `create_as` with the function that makes cards from specs.
    pub fn create_with(workspace: &Path, id: Option<&str>, title: &str, origin: &str, spec_json: &str, card_of: CardFn) -> Result<WorkflowDir, String> {
        let mut wf = Workflow::new(title, origin);
        if let Some(id) = id {
            wf.id = id.to_string();
        }
        let root = workspace.join(format!("{}_{}", slug(title), wf.id));
        std::fs::create_dir_all(&root).map_err(|e| io_err(&root, e))?;
        wf.experiments.clear();
        let mut d = WorkflowDir { root, wf, card_of, loaded_manifest_hash: String::new() };
        d.add_experiment("Experiment 1", spec_json, None)?;
        d.write_gitignore()?;
        Ok(d)
    }

    pub fn open(root: &Path) -> Result<WorkflowDir, String> {
        Self::open_with(root, crate::card::plain)
    }

    /// Like `open` with the function that makes cards from specs.
    pub fn open_with(root: &Path, card_of: CardFn) -> Result<WorkflowDir, String> {
        let p = root.join("workflow.json");
        let bytes = std::fs::read(&p).map_err(|e| io_err(&p, e))?;
        let loaded_manifest_hash = hash_bytes(&bytes);
        let text = String::from_utf8(bytes).map_err(|e| io_err(&p, e))?;
        let wf: Workflow = serde_json::from_str(&text).map_err(|e| io_err(&p, format!("not a nyx workflow: {e}")))?;
        if wf.nyx > FORMAT {
            return Err(format!("{}: made with a newer nyx (format {}, this one reads {FORMAT})", p.display(), wf.nyx));
        }
        Ok(WorkflowDir { root: root.to_path_buf(), wf, card_of, loaded_manifest_hash })
    }

    pub fn loaded_manifest_hash(&self) -> &str {
        &self.loaded_manifest_hash
    }

    pub fn save(&mut self) -> Result<(), String> {
        let p = self.manifest_path();
        if !self.loaded_manifest_hash.is_empty() || p.exists() {
            let disk_bytes = std::fs::read(&p).map_err(|e| io_err(&p, e))?;
            let disk_hash = hash_bytes(&disk_bytes);
            if disk_hash != self.loaded_manifest_hash {
                return Err(format!(
                    "{}: workflow.json was modified on disk by another process (expected {}, found {}); refusing to overwrite",
                    p.display(),
                    self.loaded_manifest_hash,
                    disk_hash
                ));
            }
        }
        let text = serde_json::to_string_pretty(&self.wf).map_err(|e| e.to_string())?;
        write_atomic(&p, text.as_bytes()).map_err(|e| io_err(&p, e))?;
        self.loaded_manifest_hash = hash_bytes(text.as_bytes());
        Ok(())
    }

    /// Edited, ran or noted: the dashboard's three-day clock restarts. Looking at a workflow never calls this.
    pub fn touch(&mut self) -> Result<(), String> {
        self.wf.touched = iso(now_secs());
        self.save()
    }

    fn write_gitignore(&self) -> Result<(), String> {
        let p = self.root.join(".gitignore");
        if p.exists() {
            return Ok(());
        }
        write_atomic(&p, b"# meshes and heavy results stay out of git\n*/runs/*/*.h5\n*/runs/*/*.hdf5\n*/runs/*/*.mesh\n*.tmp*\nworkflow.lock\n").map_err(|e| io_err(&p, e))
    }

    // ------------------------------------------------------------------------------------------------------ experiments

    fn freeze(&self, text: &str) -> Result<String, String> {
        let h = hash_bytes(text.as_bytes());
        let p = self.frozen_path(&h);
        if !p.exists() {
            write_atomic(&p, text.as_bytes()).map_err(|e| io_err(&p, e))?;
        }
        Ok(h)
    }

    pub fn read_spec(&self, eid: &str) -> Result<String, String> {
        let p = self.spec_path(eid);
        std::fs::read_to_string(&p).map_err(|e| io_err(&p, e))
    }

    pub fn read_frozen(&self, hash: &str) -> Result<String, String> {
        let p = self.frozen_path(hash);
        std::fs::read_to_string(&p).map_err(|e| io_err(&p, e))
    }

    /// Adds an experiment (a fork when `parent` is given) and records the first version of it.
    pub fn add_experiment(&mut self, title: &str, spec_json: &str, parent: Option<&str>) -> Result<String, String> {
        let value = parse_spec(spec_json)?;
        let id = format!("e{}", self.wf.experiments.len() + 1);
        let hash = self.freeze(spec_json)?;
        write_atomic(&self.spec_path(&id), spec_json.as_bytes()).map_err(|e| io_err(&self.spec_path(&id), e))?;
        self.wf.experiments.push(Experiment {
            id: id.clone(),
            title: title.into(),
            parent: parent.map(String::from),
            links: vec![],
            spec_hash: hash.clone(),
            card: (self.card_of)(&value),
            runs: Digest::default(),
            model: None,
        });
        let summary = match parent {
            Some(p) => format!("Forked from {p}"),
            None => "Created".into(),
        };
        self.push_version(&id, hash, None, summary, vec![], false)?;
        self.touch()?;
        Ok(id)
    }

    /// Copies an experiment's current spec and runs nothing: the fork remembers its parent.
    pub fn fork(&mut self, eid: &str, title: &str) -> Result<String, String> {
        let text = self.read_spec(eid)?;
        self.add_experiment(title, &text, Some(eid))
    }

    pub fn link(&mut self, from: &str, to: &str, label: &str) -> Result<(), String> {
        if self.wf.experiment(to).is_none() || from == to {
            return Err("link two different experiments of this workflow".into());
        }
        let e = self.wf.experiment_mut(from).ok_or("no such experiment")?;
        e.links.retain(|l| l.to != to);
        e.links.push(Link { to: to.into(), label: label.into() });
        self.touch()
    }

    // ------------------------------------------------------------------------------------------------------ versions

    pub fn history(&self) -> Vec<Version> {
        std::fs::read_to_string(self.history_path()).map(|t| versions::parse_history(&t)).unwrap_or_default()
    }

    fn write_history(&self, v: &[Version]) -> Result<(), String> {
        write_atomic(&self.history_path(), versions::render_history(v).as_bytes()).map_err(|e| io_err(&self.history_path(), e))
    }

    fn push_version(&mut self, eid: &str, hash: String, prev: Option<String>, summary: String, changes: Vec<versions::Change>, merge: bool) -> Result<u32, String> {
        let mut h = self.history();
        let now = iso(now_secs());
        if merge {
            if let Some(last) = h.last().cloned() {
                let recent = parse_iso(&last.t).is_some_and(|t| now_secs() - t < MERGE_SECS);
                let has_runs = runs::read(&self.runs_path(eid)).0.iter().any(|r| r.version == last.n);
                if last.kind == VersionKind::Auto && last.experiment == eid && last.prev_hash.is_some() && recent && !has_runs {
                    // re-diff against the spec the merged version started from
                    let (prev, changes, summary) = match last.prev_hash.as_deref().and_then(|p| self.read_frozen(p).ok()) {
                        Some(old) => {
                            let ch = versions::diff(&parse_spec(&old)?, &parse_spec(&self.read_frozen(&hash)?)?);
                            let s = versions::summarize(&ch);
                            (last.prev_hash.clone(), ch, s)
                        }
                        None => (prev, changes, summary),
                    };
                    let n = last.n;
                    *h.last_mut().unwrap() = Version { n, t: now, kind: VersionKind::Auto, name: None, experiment: eid.into(), spec_hash: hash, prev_hash: prev, summary, changes };
                    self.write_history(&h)?;
                    return Ok(n);
                }
            }
        }
        let n = h.last().map(|v| v.n).unwrap_or(0) + 1;
        h.push(Version { n, t: now, kind: VersionKind::Auto, name: None, experiment: eid.into(), spec_hash: hash, prev_hash: prev, summary, changes });
        self.write_history(&h)?;
        self.wf.version = n;
        Ok(n)
    }

    /// Stores the current spec of `eid` when it differs from the saved one: freezes it, regenerates the card, adds (or merges into) an
    /// automatic version and touches the workflow. Returns the version number, `None` when nothing changed.
    pub fn commit_spec(&mut self, eid: &str, spec_json: &str) -> Result<Option<u32>, String> {
        let new_hash = hash_bytes(spec_json.as_bytes());
        let old_hash = self.wf.experiment(eid).ok_or_else(|| format!("no experiment {eid}"))?.spec_hash.clone();
        if new_hash == old_hash {
            return Ok(None);
        }
        let new_value = parse_spec(spec_json)?;
        let old_value = self.read_frozen(&old_hash).ok().and_then(|x| parse_spec(&x).ok());
        let changes = old_value.as_ref().map(|o| versions::diff(o, &new_value)).unwrap_or_default();
        let summary = versions::summarize(&changes);
        self.freeze(spec_json)?;
        write_atomic(&self.spec_path(eid), spec_json.as_bytes()).map_err(|e| io_err(&self.spec_path(eid), e))?;
        let e = self.wf.experiment_mut(eid).unwrap();
        e.spec_hash = new_hash.clone();
        e.card = (self.card_of)(&new_value);
        let n = self.push_version(eid, new_hash, Some(old_hash), summary, changes, true)?;
        self.wf.version = self.history().last().map(|v| v.n).unwrap_or(n);
        self.touch()?;
        Ok(Some(n))
    }

    /// Gives version `n` a name; named versions are kept as they are.
    pub fn name_version(&mut self, n: u32, name: &str) -> Result<(), String> {
        let mut h = self.history();
        let v = h.iter_mut().find(|v| v.n == n).ok_or("no such version")?;
        v.kind = VersionKind::Named;
        v.name = Some(name.trim().to_string()).filter(|s| !s.is_empty());
        self.write_history(&h)?;
        self.touch()
    }

    /// The spec text of version `n`.
    pub fn version_spec(&self, n: u32) -> Result<String, String> {
        let h = self.history();
        let v = h.iter().find(|v| v.n == n).ok_or("no such version")?;
        self.read_frozen(&v.spec_hash)
    }

    /// Makes version `n`'s spec the current one of its experiment, as a new version ("Restore this version (adds v13)").
    pub fn restore(&mut self, n: u32) -> Result<(String, String), String> {
        let h = self.history();
        let v = h.iter().find(|v| v.n == n).ok_or("no such version")?.clone();
        let text = self.read_frozen(&v.spec_hash)?;
        let eid = v.experiment.clone();
        let cur = self.wf.experiment(&eid).ok_or("that experiment is gone")?.spec_hash.clone();
        if cur != v.spec_hash {
            let (old, new) = (parse_spec(&self.read_frozen(&cur)?)?, parse_spec(&text)?);
            let changes = versions::diff(&old, &new);
            write_atomic(&self.spec_path(&eid), text.as_bytes()).map_err(|e| io_err(&self.spec_path(&eid), e))?;
            let e = self.wf.experiment_mut(&eid).unwrap();
            e.spec_hash = v.spec_hash.clone();
            e.card = (self.card_of)(&new);
            self.push_version(&eid, v.spec_hash.clone(), Some(cur), format!("Restored v{n}"), changes, false)?;
            self.touch()?;
        }
        Ok((eid, text))
    }

    // ------------------------------------------------------------------------------------------------------ runs

    pub fn runs(&self, eid: &str) -> (Vec<RunRecord>, usize) {
        runs::read(&self.runs_path(eid))
    }

    /// Adds a run to `eid`: freezes the spec it solved, appends the line and refreshes the digest.
    pub fn record_run(&mut self, eid: &str, mut r: RunRecord, spec_json: &str) -> Result<RunRecord, String> {
        r.spec = self.freeze(spec_json)?;
        let (existing, _) = self.runs(eid);
        if r.id.is_empty() {
            r.id = runs::next_id(&existing);
        }
        if r.t.is_empty() {
            r.t = iso(now_secs());
        }
        if r.femcore.is_empty() {
            r.femcore = env!("CARGO_PKG_VERSION").into();
        }
        r.version = self.wf.version;
        runs::append(&self.runs_path(eid), &r)?;
        // one manifest write for the digest and the touch (each write is a temporary file and a rename: 2 to 5 ms on a machine with a scanner)
        self.wf.touched = iso(now_secs());
        self.rebuild_digest(eid)?;
        Ok(r)
    }

    pub fn patch_run(&mut self, eid: &str, rid: &str, p: RunPatch) -> Result<(), String> {
        runs::append_patch(&self.runs_path(eid), rid, p)?;
        self.rebuild_digest(eid)?;
        self.touch()
    }

    pub fn rebuild_digest(&mut self, eid: &str) -> Result<(), String> {
        let (rs, _) = self.runs(eid);
        let d = runs::digest(&rs);
        self.wf.experiment_mut(eid).ok_or("no such experiment")?.runs = d;
        self.save()
    }

    /// True when the digest of any experiment no longer matches `runs.jsonl` (a crash between the append and the manifest write).
    pub fn digest_is_stale(&self) -> bool {
        self.wf.experiments.iter().any(|e| runs::digest(&self.runs(&e.id).0) != e.runs)
    }

    /// The main metric of an experiment as a series over its ok runs, for the dashboard sparkline: `neff_re` or the first metric.
    pub fn sparkline(&self, eid: &str) -> Vec<f64> {
        let (rs, _) = self.runs(eid);
        let ok: Vec<&RunRecord> = rs.iter().filter(|r| r.status == runs::RunStatus::Ok).collect();
        let key = if ok.iter().any(|r| r.metrics.contains_key("neff_re")) { Some("neff_re".to_string()) } else { ok.iter().find_map(|r| r.metrics.keys().find(|k| !matches!(k.as_str(), "dofs" | "n_solutions")).cloned()) };
        let Some(key) = key else { return vec![] };
        let mut v: Vec<f64> = ok.iter().filter_map(|r| r.metrics.get(&key).copied()).collect();
        let skip = v.len().saturating_sub(40);
        v.drain(..skip);
        v
    }

    // ------------------------------------------------------------------------------------------------------ workflow properties

    pub fn set_title(&mut self, t: &str) -> Result<(), String> {
        self.wf.title = t.trim().to_string();
        self.touch()
    }
    pub fn set_tags(&mut self, tags: Vec<String>) -> Result<(), String> {
        self.wf.tags = tags;
        self.touch()
    }
    pub fn set_experiment_title(&mut self, eid: &str, t: &str) -> Result<(), String> {
        self.wf.experiment_mut(eid).ok_or("no such experiment")?.title = t.trim().to_string();
        self.touch()
    }
    /// Pinning and marking done are bookkeeping: they do not restart the three-day clock.
    pub fn set_pinned(&mut self, p: bool) -> Result<(), String> {
        self.wf.pinned = p;
        self.save()
    }
    pub fn set_status(&mut self, s: Status) -> Result<(), String> {
        self.wf.status = s;
        self.save()
    }
    pub fn notes(&self) -> String {
        std::fs::read_to_string(self.notes_path()).unwrap_or_default()
    }
    pub fn set_notes(&mut self, text: &str) -> Result<(), String> {
        write_atomic(&self.notes_path(), text.as_bytes()).map_err(|e| io_err(&self.notes_path(), e))?;
        self.touch()
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use serde_json::json;

    /// A minimal project (JSON) with a title, for tests that need a spec: `w` and `n_modes` make two specs differ.
    pub fn spec_json(w: f64, n_modes: usize) -> String {
        json!({ "title": format!("rectangle {w:e} m, {n_modes} modes"), "width": w, "n_modes": n_modes }).to_string()
    }

    pub fn tmp(tag: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("nyx-store-{tag}-{}-{}", std::process::id(), short_id()));
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn a_workflow_is_created_edited_run_and_reopened() {
        let ws = tmp("flow");
        let mut d = WorkflowDir::create(&ws, "SOI TE modes sweep", "gui", &spec_json(5e-7, 4)).unwrap();
        assert!(d.root.file_name().unwrap().to_str().unwrap().starts_with("soi-te-modes-sweep_"));
        assert_eq!(d.wf.version, 1);
        assert_eq!(d.history().len(), 1);
        let e1 = d.wf.experiments[0].id.clone();
        assert!(d.wf.experiments[0].card.summary.contains("rectangle"), "{}", d.wf.experiments[0].card.summary);

        // an unchanged spec is not a new version; a changed one is, and a quick second change merges into it
        assert_eq!(d.commit_spec(&e1, &spec_json(5e-7, 4)).unwrap(), None);
        assert_eq!(d.commit_spec(&e1, &spec_json(5.5e-7, 4)).unwrap(), Some(2));
        assert_eq!(d.commit_spec(&e1, &spec_json(5.5e-7, 6)).unwrap(), Some(2), "merged");
        let h = d.history();
        assert_eq!(h.len(), 2);
        assert!(h[1].changes.iter().any(|c| c.path.ends_with("width")) && h[1].changes.iter().any(|c| c.path.ends_with("n_modes")), "{:?}", h[1].changes);

        // a run on v2 stops later edits merging into it
        let rec = RunRecord { sec: 0.11, params: [("w".to_string(), 5.5e-7)].into(), metrics: [("neff_re".to_string(), 2.44)].into(), ..Default::default() };
        let spec_now = d.read_spec(&e1).unwrap();
        let rec = d.record_run(&e1, rec, &spec_now).unwrap();
        assert!(rec.id.starts_with("r0001_") && rec.version == 2 && rec.spec.starts_with("b3:"));
        assert_eq!(d.commit_spec(&e1, &spec_json(6e-7, 6)).unwrap(), Some(3));
        assert_eq!(d.history().len(), 3);
        assert_eq!(d.wf.experiments[0].runs.count, 1);
        assert!((d.wf.experiments[0].runs.metrics["neff_re"].max - 2.44).abs() < 1e-12);

        // naming, restoring (adds a version), fork and link
        d.name_version(2, "Baseline").unwrap();
        let (eid, text) = d.restore(2).unwrap();
        assert_eq!(eid, e1);
        assert_eq!(hash_bytes(text.as_bytes()), d.wf.experiments[0].spec_hash);
        assert_eq!(d.history().last().unwrap().summary, "Restored v2");
        let e2 = d.fork(&e1, "TE modes vs thickness").unwrap();
        assert_eq!(d.wf.experiment(&e2).unwrap().parent.as_deref(), Some("e1"));
        d.link(&e2, &e1, "validates").unwrap();
        assert!(d.link(&e1, &e1, "x").is_err());

        // reopen from disk: same manifest; a manifest that missed a run is detected and repaired
        let reopened = WorkflowDir::open(&d.root).unwrap();
        assert_eq!(reopened.wf, d.wf);
        let mut stale = WorkflowDir::open(&d.root).unwrap();
        stale.wf.experiments[0].runs = Digest::default();
        assert!(stale.digest_is_stale());
        stale.rebuild_digest(&e1).unwrap();
        assert!(!stale.digest_is_stale());
        let gitignore = std::fs::read_to_string(d.root.join(".gitignore")).unwrap();
        assert!(gitignore.contains("workflow.lock"));
        assert_eq!(d.sparkline(&e1), [2.44]);
        let _ = std::fs::remove_dir_all(&ws);
    }

    #[test]
    fn workflow_lock_acquire_conflict_refresh_take_over_and_release() {
        let ws = tmp("lock");
        let mut lock1 = WorkflowLock::acquire(&ws).unwrap().expect("initial acquire succeeds");
        assert!(ws.join("workflow.lock").is_file());
        assert_eq!(lock1.info.pid, std::process::id());

        // Second acquire while first is alive returns Ok(Err(holder))
        let err_info = WorkflowLock::acquire(&ws).unwrap().expect_err("second acquire must conflict");
        assert_eq!(err_info, lock1.info);

        // Refresh updates heartbeat while token matches
        lock1.refresh().unwrap();

        // Take over replaces the lock with a new token; dropping old lock does NOT delete new lock
        let lock2 = WorkflowLock::take_over(&ws).unwrap();
        assert_ne!(lock2.info.token, lock1.info.token);
        assert!(lock1.refresh().is_err(), "old lock lost ownership");
        drop(lock1);
        assert!(ws.join("workflow.lock").is_file(), "dropping stale handle must not remove taken-over lock");

        // Explicit release removes the lock file and allows re-acquiring
        lock2.release().unwrap();
        assert!(!ws.join("workflow.lock").exists());

        // Stale & dead lock is automatically cleaned up and re-acquired
        let dead = LockInfo {
            pid: u32::MAX - 1,
            started_at: now_secs() - 100,
            heartbeat: now_secs() - 30,
            token: "deadtoken".into(),
        };
        std::fs::write(ws.join("workflow.lock"), serde_json::to_string(&dead).unwrap()).unwrap();
        let lock3 = WorkflowLock::acquire(&ws).unwrap().expect("stale dead lock should be reclaimed");
        assert_ne!(lock3.info.token, "deadtoken");
        drop(lock3);
        assert!(!ws.join("workflow.lock").exists(), "Drop must remove owned lock");

        let _ = std::fs::remove_dir_all(&ws);
    }

    #[test]
    fn save_rejects_concurrent_external_manifest_modification() {
        let ws = tmp("manifest-hash");
        let mut d1 = WorkflowDir::create(&ws, "Shared", "gui", &spec_json(5e-7, 4)).unwrap();
        let mut d2 = WorkflowDir::open(&d1.root).unwrap();
        assert_eq!(d1.loaded_manifest_hash(), d2.loaded_manifest_hash());

        // First writer saves cleanly and updates its own loaded_manifest_hash
        d1.set_pinned(true).unwrap();
        assert_ne!(d1.loaded_manifest_hash(), d2.loaded_manifest_hash());
        d1.set_title("Shared v2").unwrap();

        // Second writer with stale loaded_manifest_hash refuses to clobber
        let err = d2.set_title("Clobber").unwrap_err();
        assert!(err.contains("modified on disk"), "{err}");

        // Disk still holds d1's changes, not d2's
        let on_disk = WorkflowDir::open(&d1.root).unwrap();
        assert!(on_disk.wf.pinned);
        assert_eq!(on_disk.wf.title, "Shared v2");

        let _ = std::fs::remove_dir_all(&ws);
    }

    fn json_card(v: &serde_json::Value) -> Card {
        Card { summary: format!("engine card: {}", v["title"].as_str().unwrap_or("")), ..Default::default() }
    }

    #[test]
    fn json_specs_and_a_card_function_of_the_caller_work_without_the_old_project_shape() {
        let ws = tmp("json");
        let spec = |t: &str| serde_json::json!({ "title": t, "out": r"C:\Users\me\r.h5" }).to_string();
        let mut d = WorkflowDir::create_with(&ws, None, "json", "ai", &spec("a"), json_card).unwrap();
        let e = d.wf.experiments[0].id.clone();
        assert_eq!(d.wf.experiments[0].card.summary, "engine card: a");
        assert_eq!(d.commit_spec(&e, &spec("b")).unwrap(), Some(2));
        assert_eq!(d.wf.experiments[0].card.summary, "engine card: b");
        assert!(d.history()[1].changes.iter().any(|c| c.path.ends_with("title")), "{:?}", d.history()[1].changes);
        let reopened = WorkflowDir::open_with(&d.root, json_card).unwrap();
        assert_eq!(reopened.wf, d.wf);
        let (out, n) = crate::archive::strip_paths(&spec("b")).unwrap();
        assert_eq!(n, 1);
        assert!(out.contains("r.h5") && !out.contains("Users"));
        assert!(d.commit_spec(&e, "{not json").is_err());
        let _ = std::fs::remove_dir_all(&ws);
    }

    #[test]
    fn a_newer_format_is_refused_not_misread() {
        let ws = tmp("newer");
        let d = WorkflowDir::create(&ws, "x", "gui", &spec_json(5e-7, 4)).unwrap();
        let text = std::fs::read_to_string(d.manifest_path()).unwrap().replace("\"nyx\": 1", "\"nyx\": 99");
        std::fs::write(d.manifest_path(), text).unwrap();
        assert!(WorkflowDir::open(&d.root).unwrap_err().contains("newer nyx"));
        let _ = std::fs::remove_dir_all(&ws);
    }
}
