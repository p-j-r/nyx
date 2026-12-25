// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! 7-phase atomic transaction engine with append-only LIFO rollback journal (`install-journal.jsonl`),
//! process/queue quiesce, BLAKE3 staging verification, and safe uninstall.

use crate::bundle::{exe_filename, IntegrityVerifier, PayloadSource};
use crate::connect_hook::{self, ConnectPolicy};
use crate::discovery::{analyze_path_conflicts, discover_all_installations};
use crate::manifest::{
    discover_manifest_from_root, file_abs_path, new_install_id, utc_now_iso, DesktopEntry,
    FileAssociation, FileBase, FileRole, InstallLayout, InstallManifest, InstallScope,
    ManifestFile, ManifestSymlink, PathEdit, TargetOs, MANIFEST_FORMAT, MANIFEST_SCHEMA,
};
use crate::platform::windows::{is_inside_dir, prepare_self_delete_sync_reaper_for_scope};
use crate::platform::{HostPaths, LayoutPaths, PlatformBackend, PlatformOpts};
use crate::process::{purge_cache_and_history, ProcessInspector, RunningProc};
use crate::report::{DoctorCheck, HostOutcome, InstallReport};
use crate::safety::{
    create_dir_exclusive, create_private_temp_file, file_blake3_hex, is_symlink_or_reparse,
    open_exclusive_file, safe_remove_manifest_files, validate_install_root,
    validate_install_root_with_workspace, validate_or_create_secure_dir, validate_rel_path,
    verify_dir_no_symlinks_and_aligned,
};
use anyhow::{bail, Context, Result};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};

/// Typed classification of transaction failures used for GUI recovery and CLI exit codes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum TxFailureKind {
    RunningProcesses(Vec<RunningProc>),
    BusySharedQueue {
        workspace: PathBuf,
        open_items: usize,
        active_runner: bool,
    },
    AnotherInstallerRunning {
        pid: u32,
        lock_path: PathBuf,
    },
    ElevationRequired,
    NonEmptyTargetDir(PathBuf),
    ForeignSymlink(PathBuf),
    WorkspaceOverlap {
        install_root: PathBuf,
        workspace: PathBuf,
    },
    Integrity,
    Other,
}

/// Structured error carrying an installer CLI exit code (`0` ok, `1` error, `2` usage, `3` elevation, `4` busy, `5` integrity).
#[derive(Debug)]
pub struct ExitError {
    pub code: i32,
    pub kind: TxFailureKind,
    pub msg: String,
}

impl ExitError {
    pub fn new(code: i32, msg: impl Into<String>) -> Self {
        Self {
            code,
            kind: TxFailureKind::Other,
            msg: msg.into(),
        }
    }

    pub fn with_kind(code: i32, kind: TxFailureKind, msg: impl Into<String>) -> Self {
        Self {
            code,
            kind,
            msg: msg.into(),
        }
    }
}

impl std::fmt::Display for ExitError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.msg)
    }
}

impl std::error::Error for ExitError {}

pub fn exit_code_of(err: &anyhow::Error) -> i32 {
    if let Some(e) = err.downcast_ref::<ExitError>() {
        return e.code;
    }
    let s = err.to_string().to_ascii_lowercase();
    if s.contains("administrator") || s.contains("root privileges") || s.contains("elevation") {
        3
    } else if s.contains("currently running")
        || s.contains("running nyx process")
        || s.contains("shared workspace queue")
        || s.contains("shared solve queue")
    {
        4
    } else if s.contains("blake3")
        || s.contains("corrupted")
        || s.contains("tamper")
        || s.contains("trailer")
    {
        5
    } else {
        1
    }
}

pub fn failure_kind_of(err: &anyhow::Error) -> TxFailureKind {
    if let Some(e) = err.downcast_ref::<ExitError>() {
        if e.kind != TxFailureKind::Other {
            return e.kind.clone();
        }
    }
    match exit_code_of(err) {
        3 => TxFailureKind::ElevationRequired,
        5 => TxFailureKind::Integrity,
        _ => TxFailureKind::Other,
    }
}

#[derive(Clone, Debug)]
pub struct TxOptions {
    pub scope: InstallScope,
    pub prefix: Option<PathBuf>,
    pub workspace_dir: Option<PathBuf>,
    pub add_path: bool,
    pub desktop: bool,
    pub desktop_explicit: bool,
    pub desktop_shortcut: bool,
    pub file_assoc: bool,
    pub connect_policy: ConnectPolicy,
    pub dry_run: bool,
    pub force: bool,
    pub force_terminate_procs: bool,
    pub force_pause_queue: bool,
    pub force_non_empty_target: bool,
    pub force_foreign_symlinks: bool,
    pub allow_root_user: bool,
    pub purge_cache: bool,
    pub run_mcp_smoke: bool,
    pub uninstaller_stub: Option<PathBuf>,
    pub testing_reg_root: Option<String>,
    pub compute_profile: Option<nyx_store::compute::ComputeMode>,
    pub calibrate: bool,
    pub cancel_calibration: Option<std::sync::Arc<std::sync::atomic::AtomicBool>>,
}

impl TxOptions {
    pub fn default_user() -> Self {
        Self {
            scope: InstallScope::User,
            prefix: None,
            workspace_dir: None,
            add_path: true,
            desktop: true,
            desktop_explicit: false,
            desktop_shortcut: false,
            file_assoc: true,
            connect_policy: ConnectPolicy::Detected,
            dry_run: false,
            force: false,
            force_terminate_procs: false,
            force_pause_queue: false,
            force_non_empty_target: false,
            force_foreign_symlinks: false,
            allow_root_user: false,
            purge_cache: false,
            run_mcp_smoke: true,
            uninstaller_stub: None,
            testing_reg_root: None,
            compute_profile: None,
            calibrate: true,
            cancel_calibration: None,
        }
    }

    pub fn allow_terminate_procs(&self) -> bool {
        self.force || self.force_terminate_procs
    }

    pub fn allow_pause_queue(&self) -> bool {
        self.force || self.force_pause_queue
    }

    pub fn allow_non_empty_target(&self) -> bool {
        self.force || self.force_non_empty_target
    }

    pub fn allow_foreign_symlinks(&self) -> bool {
        self.force || self.force_foreign_symlinks
    }

    pub fn effective_scope(&self) -> InstallScope {
        if self.prefix.is_some() && self.scope == InstallScope::User {
            InstallScope::Custom
        } else {
            self.scope
        }
    }

    pub fn to_platform_opts(&self, os: TargetOs, layout: InstallLayout) -> PlatformOpts {
        PlatformOpts {
            os,
            scope: self.effective_scope(),
            layout,
            add_path: self.add_path,
            desktop: self.desktop,
            desktop_explicit: self.desktop_explicit,
            desktop_shortcut: self.desktop_shortcut,
            file_assoc: self.file_assoc,
            force: self.allow_foreign_symlinks(),
            allow_root_user: self.allow_root_user,
            dry_run: self.dry_run,
            testing_reg_root: self.testing_reg_root.clone(),
        }
    }
}

#[derive(Clone, Debug)]
pub struct TxProgress {
    pub phase: u8,
    pub total_phases: u8,
    pub fraction: f32,
    pub message: String,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "op", rename_all = "snake_case")]
enum JournalOp {
    TempDir {
        path: String,
    },
    CreatedFile {
        path: String,
    },
    ReplacedFile {
        dest: String,
        backup: String,
    },
    MovedAsideFile {
        orig: String,
        renamed: String,
    },
    CreatedSymlinks {
        links: Vec<ManifestSymlink>,
    },
    EditedPath {
        edits: Vec<PathEdit>,
    },
    CreatedDesktop {
        entries: Vec<DesktopEntry>,
    },
    EditedFileAssoc {
        assocs: Vec<FileAssociation>,
    },
    ConnectedHosts {
        mcp_exe: String,
        ids: Vec<String>,
    },
    EditedWorkspaceConfig {
        path: String,
        previous_bytes: Option<Vec<u8>>,
    },
    EditedComputeConfig {
        path: String,
        previous_bytes: Option<Vec<u8>>,
    },
}

struct Journal {
    path: PathBuf,
    file: File,
    ops: Vec<JournalOp>,
}

impl Journal {
    fn open(path: &Path) -> Result<Self> {
        if let Some(p) = path.parent() {
            validate_or_create_secure_dir(p)?;
        }
        let file = open_exclusive_file(path, 0o600)?;
        Ok(Self {
            path: path.to_path_buf(),
            file,
            ops: Vec::new(),
        })
    }

    fn record(&mut self, op: JournalOp) -> Result<()> {
        let mut line = serde_json::to_string(&op)?;
        line.push('\n');
        self.file.write_all(line.as_bytes())?;
        self.file.flush()?;
        let _ = self.file.sync_all();
        self.ops.push(op);
        Ok(())
    }

    fn commit_and_remove(self) {
        let p = self.path.clone();
        drop(self);
        let _ = std::fs::remove_file(p);
    }
}

struct AdvisoryLock {
    path: PathBuf,
}

impl AdvisoryLock {
    fn acquire(lock_dir: &Path) -> Result<Self> {
        validate_or_create_secure_dir(lock_dir)?;
        let path = lock_dir.join(".nyx-install.lock");
        if let Ok(meta) = std::fs::symlink_metadata(&path) {
            if is_symlink_or_reparse(&meta) {
                bail!(
                    "refusing symlink or reparse point at lock file '{}'",
                    path.display()
                );
            }
            if meta.file_type().is_file() {
                if let Ok(txt) = std::fs::read_to_string(&path) {
                    if let Some(pid) = txt
                        .lines()
                        .next()
                        .and_then(|l| l.trim().parse::<u32>().ok())
                    {
                        if pid != std::process::id() && pid_is_alive(pid) {
                            bail!(ExitError::with_kind(
                                4,
                                TxFailureKind::AnotherInstallerRunning {
                                    pid,
                                    lock_path: path.clone(),
                                },
                                format!(
                                    "another nyx installer process (pid {pid}) holds {}",
                                    path.display()
                                )
                            ));
                        }
                    }
                }
            }
            let _ = std::fs::remove_file(&path);
        }
        let mut f = open_exclusive_file(&path, 0o600)?;
        let _ = writeln!(f, "{}\n{}", std::process::id(), utc_now_iso());
        Ok(Self { path })
    }
}

impl Drop for AdvisoryLock {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.path);
    }
}

fn pid_is_alive(pid: u32) -> bool {
    if !crate::process::is_valid_kill_pid(pid) {
        return false;
    }
    #[cfg(unix)]
    {
        let Ok(pid_t) = crate::process::checked_pid_t(pid) else {
            return false;
        };
        // SAFETY: `pid` is validated in `2..=i32::MAX` above; signal `0` probes process existence without sending a signal.
        unsafe { libc::kill(pid_t, 0) == 0 }
    }
    #[cfg(windows)]
    {
        if crate::process::validate_pid_range(pid).is_err() {
            return false;
        }
        use std::ffi::c_void;
        #[link(name = "kernel32")]
        extern "system" {
            fn OpenProcess(access: u32, inherit: i32, pid: u32) -> *mut c_void;
            fn GetExitCodeProcess(h: *mut c_void, code: *mut u32) -> i32;
            fn CloseHandle(h: *mut c_void) -> i32;
        }
        // SAFETY: `OpenProcess`, `GetExitCodeProcess`, and `CloseHandle` are Win32 FFI calls; null handle is checked before reading exit code and closed unconditionally.
        unsafe {
            let h = OpenProcess(0x1000 /* PROCESS_QUERY_LIMITED_INFORMATION */, 0, pid);
            if h.is_null() {
                return false;
            }
            let mut code: u32 = 0;
            let ok = GetExitCodeProcess(h, &mut code) != 0 && code == 259 /* STILL_ACTIVE */;
            CloseHandle(h);
            ok
        }
    }
    #[cfg(not(any(unix, windows)))]
    {
        let _ = pid;
        false
    }
}

fn replay_rollback_ops(
    ops: &[JournalOp],
    backend: &dyn PlatformBackend,
    plat_opts: &PlatformOpts,
    paths: &HostPaths,
) {
    let connect_env = paths.connect_env(backend.os());
    for op in ops.iter().rev() {
        match op {
            JournalOp::EditedWorkspaceConfig {
                path,
                previous_bytes,
            }
            | JournalOp::EditedComputeConfig {
                path,
                previous_bytes,
            } => {
                let p = Path::new(path);
                if let Some(prev) = previous_bytes {
                    if let Some(parent) = p.parent() {
                        let _ = std::fs::create_dir_all(parent);
                    }
                    let _ = nyx_store::util::write_atomic(p, prev);
                } else {
                    if std::fs::symlink_metadata(p)
                        .is_ok_and(|m| !is_symlink_or_reparse(&m) && m.is_file())
                    {
                        let _ = std::fs::remove_file(p);
                    }
                    if let Some(parent) = p.parent() {
                        let _ = std::fs::remove_dir(parent);
                    }
                }
            }
            JournalOp::ConnectedHosts { mcp_exe, ids } => {
                if let Some(env) = &connect_env {
                    for id in ids {
                        let _ = nyx_connect::disconnect_matching(env, id, Path::new(mcp_exe));
                    }
                }
            }
            JournalOp::EditedFileAssoc { assocs } => {
                let _ = backend.remove_file_assoc(assocs, plat_opts);
            }
            JournalOp::CreatedDesktop { entries } => {
                let _ = backend.remove_desktop(entries, plat_opts);
            }
            JournalOp::EditedPath { edits } => {
                let _ = backend.remove_path(edits, plat_opts);
            }
            JournalOp::CreatedSymlinks { links } => {
                let _ = backend.remove_symlinks(links, false);
            }
            JournalOp::MovedAsideFile { orig, renamed } => {
                let r = Path::new(renamed);
                let o = Path::new(orig);
                if r.exists() {
                    if o.exists() {
                        let _ = std::fs::remove_file(o);
                    }
                    let _ = std::fs::rename(r, o);
                }
            }
            JournalOp::ReplacedFile { dest, backup } => {
                let d = Path::new(dest);
                let b = Path::new(backup);
                if b.exists() {
                    if let Some(p) = d.parent() {
                        let _ = std::fs::create_dir_all(p);
                    }
                    if d.exists() {
                        let _ = std::fs::remove_file(d);
                    }
                    let _ = std::fs::rename(b, d);
                }
            }
            JournalOp::CreatedFile { path } => {
                let p = Path::new(path);
                let _ = std::fs::remove_file(p);
                if let Some(parent) = p.parent() {
                    let _ = std::fs::remove_dir(parent);
                }
            }
            JournalOp::TempDir { path } => {
                let p = Path::new(path);
                if std::fs::symlink_metadata(p)
                    .is_ok_and(|m| !is_symlink_or_reparse(&m) && m.is_dir())
                {
                    let _ = std::fs::remove_dir_all(p);
                }
            }
        }
    }
}

fn recover_stale_journals(
    journal_dir: &Path,
    backend: &dyn PlatformBackend,
    plat_opts: &PlatformOpts,
    paths: &HostPaths,
) -> Vec<String> {
    let mut notes = Vec::new();
    let Ok(rd) = std::fs::read_dir(journal_dir) else {
        return notes;
    };
    for e in rd.filter_map(Result::ok) {
        let p = e.path();
        let name = e.file_name().to_string_lossy().into_owned();
        if !name.starts_with(".nyx-install-") || !name.ends_with(".journal.jsonl") {
            continue;
        }
        let Ok(meta) = std::fs::symlink_metadata(&p) else {
            continue;
        };
        if is_symlink_or_reparse(&meta) || !meta.file_type().is_file() {
            continue;
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            let euid = unsafe { libc::geteuid() };
            if meta.uid() != euid && meta.uid() != 0 {
                continue;
            }
        }
        if let Ok(f) = File::open(&p) {
            let mut ops = Vec::new();
            for line in BufReader::new(f).lines().map_while(Result::ok) {
                if let Ok(op) = serde_json::from_str::<JournalOp>(&line) {
                    ops.push(op);
                }
            }
            if !ops.is_empty() {
                replay_rollback_ops(&ops, backend, plat_opts, paths);
                notes.push(format!(
                    "recovered and rolled back incomplete previous transaction from {}",
                    p.display()
                ));
            }
        }
        let _ = std::fs::remove_file(&p);
    }
    notes
}

fn check_free_disk_space(target_dir: &Path, needed_bytes: u64) -> Result<()> {
    let mut check_path = target_dir;
    while !check_path.exists() {
        match check_path.parent() {
            Some(p) => check_path = p,
            None => break,
        }
    }
    #[cfg(unix)]
    {
        use std::ffi::CString;
        use std::os::unix::ffi::OsStrExt;
        if let Ok(c) = CString::new(check_path.as_os_str().as_bytes()) {
            // SAFETY: `libc::statvfs` is a plain C struct safe to zero-initialize before out-parameter population.
            let mut st: libc::statvfs = unsafe { std::mem::zeroed() };
            // SAFETY: `c` is a valid NUL-terminated `CString` path and `st` is a valid initialized `libc::statvfs` out-pointer.
            if unsafe { libc::statvfs(c.as_ptr(), &mut st) } == 0 {
                let avail = (st.f_bavail as u64).saturating_mul(st.f_frsize as u64);
                if avail < needed_bytes {
                    bail!(
                        "insufficient disk space on {}: {} MiB free, need at least {} MiB",
                        check_path.display(),
                        avail >> 20,
                        needed_bytes >> 20
                    );
                }
            }
        }
    }
    #[cfg(windows)]
    {
        use std::os::windows::ffi::OsStrExt;
        #[link(name = "kernel32")]
        extern "system" {
            fn GetDiskFreeSpaceExW(
                dir: *const u16,
                free_avail: *mut u64,
                total_bytes: *mut u64,
                total_free: *mut u64,
            ) -> i32;
        }
        let w: Vec<u16> = check_path
            .as_os_str()
            .encode_wide()
            .chain(Some(0))
            .collect();
        let mut avail: u64 = 0;
        let mut total: u64 = 0;
        let mut free_total: u64 = 0;
        // SAFETY: `w` is NUL-terminated UTF-16 and `avail`/`total`/`free_total` are valid stack `u64` out-pointers.
        if unsafe { GetDiskFreeSpaceExW(w.as_ptr(), &mut avail, &mut total, &mut free_total) } != 0
            && avail < needed_bytes
        {
            bail!(
                "insufficient disk space on {}: {} MiB free, need at least {} MiB",
                check_path.display(),
                avail >> 20,
                needed_bytes >> 20
            );
        }
    }
    Ok(())
}

fn check_processes_and_queue(
    roots: &[&Path],
    inspector: &dyn ProcessInspector,
    workspace: Option<&Path>,
    allow_terminate_procs: bool,
    allow_pause_queue: bool,
    dry_run: bool,
) -> Result<(bool, Vec<String>)> {
    let mut warnings = Vec::new();
    for root in roots {
        let procs = inspector.running_in_root(root);
        if !procs.is_empty() {
            if !allow_terminate_procs {
                let list: Vec<String> = procs
                    .iter()
                    .map(|p| format!("{} (pid {})", p.name, p.pid))
                    .collect();
                bail!(ExitError::with_kind(
                    4,
                    TxFailureKind::RunningProcesses(procs),
                    format!(
                        "running nyx process(es) in {}: {}. Close them first or re-run with --force.",
                        root.display(),
                        list.join(", ")
                    )
                ));
            }
            if !dry_run {
                for p in procs {
                    warnings.push(format!(
                        "terminated running process {} (pid {})",
                        p.name, p.pid
                    ));
                    inspector.terminate_pid(p.pid)?;
                }
            }
        }
    }

    let mut paused_here = false;
    if let Some(ws) = workspace {
        let qs = inspector.shared_queue_status(ws);
        if qs.active_runner || qs.open_items > 0 {
            if !allow_pause_queue {
                bail!(ExitError::with_kind(
                    4,
                    TxFailureKind::BusySharedQueue {
                        workspace: ws.to_path_buf(),
                        open_items: qs.open_items,
                        active_runner: qs.active_runner,
                    },
                    format!(
                        "shared workspace queue at {} has {} open solve item(s){}. Wait for jobs or pass --force.",
                        ws.display(),
                        qs.open_items,
                        if qs.active_runner { " (runner active)" } else { "" }
                    )
                ));
            }
            if !dry_run {
                paused_here = inspector.pause_shared_queue(ws)?;
                if paused_here {
                    warnings.push(format!("paused shared queue in {}", ws.display()));
                }
            }
        }
    }
    Ok((paused_here, warnings))
}

fn journal_parent_dir(layout: &LayoutPaths) -> PathBuf {
    layout
        .manifest_path
        .parent()
        .filter(|_| layout.layout == InstallLayout::MacosApp)
        .map(Path::to_path_buf)
        .unwrap_or_else(|| {
            layout
                .install_root
                .parent()
                .map(Path::to_path_buf)
                .unwrap_or_else(|| layout.install_root.clone())
        })
}

fn dest_path_for(layout: &LayoutPaths, base: FileBase, rel_path: &str) -> PathBuf {
    let dir = match base {
        FileBase::Bin => &layout.bin_dir,
        FileBase::Resource => &layout.resource_dir,
        FileBase::Share => &layout.share_dir,
    };
    dir.join(rel_path)
}

fn read_manifest_if_exists(path: &Path) -> Option<InstallManifest> {
    let text = std::fs::read_to_string(path).ok()?;
    serde_json::from_str::<InstallManifest>(&text).ok()
}

pub fn locate_manifest(
    prefix_or_root: Option<&Path>,
    current_exe: Option<&Path>,
    backend: &dyn PlatformBackend,
    scope: InstallScope,
    paths: &HostPaths,
) -> Option<(LayoutPaths, InstallManifest)> {
    let mut candidates = Vec::new();
    if let Some(p) = prefix_or_root {
        candidates.push(p.to_path_buf());
        if backend.os() == TargetOs::Macos && p.extension().and_then(|e| e.to_str()) != Some("app")
        {
            candidates.push(p.join("Nyx.app"));
        }
    }
    if let Some(exe) = current_exe {
        if let Some(bin_dir) = exe.parent() {
            if let Some(root) = bin_dir.parent() {
                if root.file_name().and_then(|n| n.to_str()) == Some("Contents") {
                    if let Some(app) = root.parent() {
                        candidates.push(app.to_path_buf());
                    }
                } else {
                    candidates.push(root.to_path_buf());
                }
            }
        }
    }
    if let Ok(def) = backend.default_install_root(scope, paths) {
        candidates.push(def);
    }

    for root in candidates {
        let lp = backend.resolve_layout(&root, scope, paths);
        if let Some(m) = read_manifest_if_exists(&lp.manifest_path) {
            return Some((lp, m));
        }
        if let Some(alt) =
            discover_manifest_from_root(backend.os(), scope, &root, paths.home.as_deref())
        {
            if let Some(m) = read_manifest_if_exists(&alt) {
                return Some((lp, m));
            }
        }
    }
    None
}

fn emit_progress(cb: &mut dyn FnMut(TxProgress), phase: u8, fraction: f32, msg: impl Into<String>) {
    cb(TxProgress {
        phase,
        total_phases: 7,
        fraction: fraction.clamp(0.0, 1.0),
        message: msg.into(),
    });
}

fn sweep_old_renamed_files(dir: &Path) {
    let Ok(rd) = std::fs::read_dir(dir) else {
        return;
    };
    for e in rd.filter_map(Result::ok) {
        let p = e.path();
        let name = e.file_name().to_string_lossy().into_owned();
        let Ok(meta) = std::fs::symlink_metadata(&p) else {
            continue;
        };
        if is_symlink_or_reparse(&meta) {
            continue;
        }
        if meta.file_type().is_file() && name.contains(".nyx-old-") {
            let _ = std::fs::remove_file(p);
        } else if meta.is_dir() && !name.starts_with('.') {
            sweep_old_renamed_files(&p);
        }
    }
}

pub fn collect_shadow_warnings(
    target_bin_dir: &Path,
    target_scope: InstallScope,
    backend: &dyn PlatformBackend,
    paths: &HostPaths,
) -> (crate::discovery::ShadowReport, Vec<String>) {
    let current_exe = std::env::current_exe().ok();
    let installs = discover_all_installations(None, current_exe.as_deref(), backend, paths);
    let shadow = analyze_path_conflicts(target_bin_dir, target_scope, &installs, backend, paths);
    let mut warnings = Vec::new();
    for b in &shadow.shadowing {
        warnings.push(format!(
            "Another nyx binary precedes {} on PATH: {} ({})",
            target_bin_dir.display(),
            b.path.display(),
            b.origin.label()
        ));
    }
    if shadow.shadowed_by_system_hive {
        warnings.push(
            "A Windows system-wide PATH entry (HKLM) takes precedence over per-user PATH (HKCU); uninstall the system-wide nyx or install with --system if needed.".into(),
        );
    }
    (shadow, warnings)
}

/// Executes Phase 1-7 atomic `install`, `upgrade`, or `repair` transaction.
pub fn run_install_or_upgrade(
    action: &str,
    source: &PayloadSource,
    opts: &TxOptions,
    backend: &dyn PlatformBackend,
    inspector: &dyn ProcessInspector,
    paths: &HostPaths,
    on_progress: &mut dyn FnMut(TxProgress),
) -> Result<InstallReport> {
    backend.harden_process();
    let effective_scope = opts.effective_scope();
    backend.check_elevation(effective_scope, opts.allow_root_user)?;

    if effective_scope == InstallScope::System && opts.workspace_dir.is_some() {
        bail!(ExitError::new(
            2,
            "--workspace cannot be combined with --system; configure a per-user workspace in nyx Settings or with a per-user install"
        ));
    }

    let install_root = match opts.prefix.clone() {
        Some(p) => {
            if backend.os() == TargetOs::Macos
                && p.extension().and_then(|e| e.to_str()) != Some("app")
            {
                p.join("Nyx.app")
            } else {
                p
            }
        }
        None => backend.default_install_root(effective_scope, paths)?,
    };

    let cfg_env = paths.workspace_config_env(backend.os());
    let validated_ws = if let Some(ref ws) = opts.workspace_dir {
        let v = nyx_store::workspace::validate_workspace_dir_with(ws, &cfg_env)
            .map_err(|e| anyhow::Error::new(ExitError::new(2, e)))?;
        Some(v)
    } else {
        None
    };
    let active_workspace = validated_ws.clone().or_else(|| paths.documents_dir.clone());

    validate_install_root_with_workspace(
        &install_root,
        backend.os(),
        effective_scope,
        paths.home.as_deref(),
        paths.local_appdata.as_deref(),
        paths.program_files.as_deref(),
        active_workspace.as_deref(),
        opts.allow_non_empty_target(),
    )?;

    let layout = backend.resolve_layout(&install_root, effective_scope, paths);
    let plat_opts = opts.to_platform_opts(backend.os(), layout.layout);
    let journal_parent = journal_parent_dir(&layout);

    emit_progress(
        on_progress,
        1,
        0.05,
        "Preflight checks and payload verification",
    );
    let verifier = IntegrityVerifier;
    let opened = source.metadata_summary(&verifier)?;
    let old_manifest = read_manifest_if_exists(&layout.manifest_path);

    let effective_action = match (action, old_manifest.as_ref()) {
        ("install", Some(_)) => "upgrade",
        _ => action,
    };

    let mut report = InstallReport::new(
        effective_action,
        effective_scope,
        layout.install_root.display().to_string(),
        opts.dry_run,
    );
    report.nyx_version = Some(opened.toc.nyx_version.clone());
    report.previous_version = old_manifest.as_ref().map(|m| m.nyx_version.clone());
    report.manifest_path = Some(layout.manifest_path.display().to_string());

    let required_bytes = ((opened.total_uncompressed as f64) * 2.2) as u64;
    check_free_disk_space(&install_root, required_bytes)?;

    if opts.dry_run {
        report.files_written = opened.toc.entries.len();
        report.path_updated = opts.add_path;
        report.desktop_updated = opts.desktop;
        report.file_assoc_updated = opts.file_assoc;
        let mcp_exe = layout.bin_dir.join(exe_filename("nyx-mcp", backend.os()));
        let old_mcp = old_manifest
            .as_ref()
            .map(|m| PathBuf::from(&m.bin_dir).join(exe_filename("nyx-mcp", backend.os())));
        let (_, host_outcomes, w, next) = connect_hook::apply_connections(
            paths.connect_env(backend.os()).as_ref(),
            effective_scope,
            &mcp_exe,
            old_mcp.as_deref(),
            old_manifest.as_ref().map_or(&[], |m| &m.ai_hosts),
            &opts.connect_policy,
            true,
        );
        report.ai_hosts = host_outcomes;
        report.warnings.extend(w);
        if opts.add_path {
            let (_, sw) = collect_shadow_warnings(&layout.bin_dir, effective_scope, backend, paths);
            report.warnings.extend(sw);
        }
        report.next_steps.extend(next);
        emit_progress(on_progress, 7, 1.0, "Dry run complete");
        return Ok(report);
    }

    validate_or_create_secure_dir(&journal_parent)?;
    let _lock = AdvisoryLock::acquire(&journal_parent)?;
    report.warnings.extend(recover_stale_journals(
        &journal_parent,
        backend,
        &plat_opts,
        paths,
    ));
    if std::fs::symlink_metadata(&layout.install_root)
        .is_ok_and(|m| !is_symlink_or_reparse(&m) && m.is_dir())
    {
        sweep_old_renamed_files(&layout.install_root);
    }

    let install_id = new_install_id();
    let journal_path = journal_parent.join(format!(".nyx-install-{install_id}.journal.jsonl"));
    let mut journal = Journal::open(&journal_path)?;

    let mut check_roots: Vec<&Path> = vec![layout.install_root.as_path()];
    let old_root_buf = old_manifest
        .as_ref()
        .map(|m| PathBuf::from(&m.install_root));
    if let Some(ref or) = old_root_buf {
        if or != &layout.install_root {
            check_roots.push(or.as_path());
        }
    }

    emit_progress(
        on_progress,
        2,
        0.15,
        "Checking active nyx processes and shared queue",
    );
    let (paused_queue, proc_warnings) = check_processes_and_queue(
        &check_roots,
        inspector,
        active_workspace.as_deref(),
        opts.allow_terminate_procs(),
        opts.allow_pause_queue(),
        opts.dry_run,
    )?;
    report.warnings.extend(proc_warnings);

    let run_result = (|| -> Result<InstallManifest> {
        // Phase 3: Stage & Verify BLAKE3
        emit_progress(on_progress, 3, 0.25, "Staging and verifying files");
        let stage_dir = journal_parent.join(format!(".nyx-stage-{install_id}"));
        let backup_dir = journal_parent.join(format!(".nyx-backup-{install_id}"));
        create_dir_exclusive(&stage_dir, 0o700)?;
        journal.record(JournalOp::TempDir {
            path: stage_dir.display().to_string(),
        })?;
        create_dir_exclusive(&backup_dir, 0o700)?;
        journal.record(JournalOp::TempDir {
            path: backup_dir.display().to_string(),
        })?;

        let current_exe = std::env::current_exe().unwrap_or_default();
        let stub = opts
            .uninstaller_stub
            .as_deref()
            .unwrap_or(current_exe.as_path());
        let toc = source.extract_to_stage(
            &stage_dir,
            backend.os(),
            stub,
            &verifier,
            &mut |idx, total, rel| {
                let frac = 0.25 + 0.30 * (idx as f32 / total.max(1) as f32);
                emit_progress(on_progress, 3, frac, format!("Extracting {rel}"));
            },
        )?;

        // Phase 4: Atomic Swap / Promote
        emit_progress(on_progress, 4, 0.60, "Installing verified files");
        std::fs::create_dir_all(&layout.install_root)?;
        verify_dir_no_symlinks_and_aligned(&layout.install_root, &layout.install_root)?;
        let mut manifest_files = Vec::with_capacity(toc.entries.len());
        let mut new_targets = BTreeSet::new();
        let mut bin_names = Vec::new();

        for (idx, entry) in toc.entries.iter().enumerate() {
            validate_rel_path(&entry.rel_path)?;
            let src_sub = match entry.base {
                FileBase::Bin => stage_dir.join("bin"),
                FileBase::Resource => stage_dir.join("resource"),
                FileBase::Share => stage_dir.join("share"),
            };
            let staged_file = src_sub.join(&entry.rel_path);
            let staged_parent = staged_file.parent().unwrap_or(&stage_dir);
            verify_dir_no_symlinks_and_aligned(&stage_dir, staged_parent)?;
            let staged_meta = std::fs::symlink_metadata(&staged_file)
                .with_context(|| format!("inspecting staged file '{}'", staged_file.display()))?;
            if is_symlink_or_reparse(&staged_meta) || !staged_meta.file_type().is_file() {
                bail!(
                    "refusing symlink or non-regular staged file '{}'",
                    staged_file.display()
                );
            }
            let dst = dest_path_for(&layout, entry.base, &entry.rel_path);
            new_targets.insert(dst.clone());
            if matches!(entry.role, FileRole::Binary | FileRole::Uninstaller) {
                bin_names.push(entry.rel_path.clone());
            }
            let dst_parent = dst.parent().unwrap_or(&layout.install_root);
            std::fs::create_dir_all(dst_parent)?;
            verify_dir_no_symlinks_and_aligned(&layout.install_root, dst_parent)?;

            match std::fs::symlink_metadata(&dst) {
                Ok(meta) => {
                    if is_symlink_or_reparse(&meta) || meta.is_dir() {
                        bail!(
                            "refusing symlink, reparse point, or directory at target '{}'",
                            dst.display()
                        );
                    }
                    let bak = backup_dir.join(format!(
                        "{idx:04}_{}",
                        entry.rel_path.replace(['/', '\\'], "_")
                    ));
                    if std::fs::symlink_metadata(&bak).is_ok() {
                        bail!("backup path already exists: {}", bak.display());
                    }
                    if std::fs::rename(&dst, &bak).is_ok() {
                        journal.record(JournalOp::ReplacedFile {
                            dest: dst.display().to_string(),
                            backup: bak.display().to_string(),
                        })?;
                    } else {
                        // Windows locked file fallback: rename aside before placing new file.
                        let aside = dst.with_extension(format!("nyx-old-{install_id}"));
                        if std::fs::symlink_metadata(&aside).is_ok() {
                            bail!("rename-aside target already exists: {}", aside.display());
                        }
                        std::fs::rename(&dst, &aside)
                            .with_context(|| format!("replacing locked file {}", dst.display()))?;
                        journal.record(JournalOp::MovedAsideFile {
                            orig: dst.display().to_string(),
                            renamed: aside.display().to_string(),
                        })?;
                    }
                }
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                    journal.record(JournalOp::CreatedFile {
                        path: dst.display().to_string(),
                    })?;
                }
                Err(e) => {
                    return Err(e)
                        .with_context(|| format!("inspecting destination '{}'", dst.display()));
                }
            }

            if std::fs::rename(&staged_file, &dst).is_err() {
                let (mut tmp_dst_file, tmp_dst_guard) =
                    create_private_temp_file(dst_parent, ".nyx-part-", ".tmp")?;
                let mut src_f = File::open(&staged_file)?;
                std::io::copy(&mut src_f, &mut tmp_dst_file)?;
                tmp_dst_file.flush()?;
                drop(tmp_dst_file);
                #[cfg(unix)]
                {
                    use std::os::unix::fs::PermissionsExt;
                    let _ = std::fs::set_permissions(
                        tmp_dst_guard.path(),
                        std::fs::Permissions::from_mode(entry.mode),
                    );
                }
                std::fs::rename(tmp_dst_guard.path(), &dst)?;
                let _ = tmp_dst_guard.disarm();
                let _ = std::fs::remove_file(&staged_file);
            }
            #[cfg(unix)]
            {
                use std::os::unix::fs::PermissionsExt;
                let _ = std::fs::set_permissions(&dst, std::fs::Permissions::from_mode(entry.mode));
            }
            let hash = if entry.blake3.is_empty() {
                file_blake3_hex(&dst)?
            } else {
                entry.blake3.clone()
            };
            manifest_files.push(ManifestFile {
                rel_path: entry.rel_path.clone(),
                base: entry.base,
                role: entry.role,
                size: entry.uncompressed_size,
                blake3: hash,
                mode: entry.mode,
            });
        }

        // Remove obsolete files from previous manifest (verified BLAKE3; backed up for rollback).
        if let Some(ref prev) = old_manifest {
            for old_f in &prev.files {
                let old_abs = file_abs_path(prev, old_f);
                let is_regular = std::fs::symlink_metadata(&old_abs)
                    .is_ok_and(|m| !is_symlink_or_reparse(&m) && m.file_type().is_file());
                if !new_targets.contains(&old_abs) && is_regular {
                    let ok_hash = file_blake3_hex(&old_abs).is_ok_and(|h| h == old_f.blake3);
                    if ok_hash || opts.force {
                        let bak = backup_dir
                            .join(format!("old_{}", old_f.rel_path.replace(['/', '\\'], "_")));
                        if std::fs::symlink_metadata(&bak).is_err()
                            && std::fs::rename(&old_abs, &bak).is_ok()
                        {
                            journal.record(JournalOp::ReplacedFile {
                                dest: old_abs.display().to_string(),
                                backup: bak.display().to_string(),
                            })?;
                        }
                    }
                }
            }
        }
        report.files_written = manifest_files.len();

        // Phase 5: OS Integrations & nyx-connect
        emit_progress(
            on_progress,
            5,
            0.78,
            "Configuring PATH, shortcuts, file associations, and AI hosts",
        );
        let symlinks = backend.install_symlinks(
            &layout.bin_dir,
            layout.link_dir.as_deref(),
            &bin_names,
            opts.allow_foreign_symlinks(),
            false,
        )?;
        if !symlinks.is_empty() {
            journal.record(JournalOp::CreatedSymlinks {
                links: symlinks.clone(),
            })?;
        }

        let old_bin = old_manifest.as_ref().map(|m| PathBuf::from(&m.bin_dir));
        let (path_edits, path_warn) =
            backend.apply_path(&layout.bin_dir, old_bin.as_deref(), &plat_opts, paths)?;
        report.warnings.extend(path_warn);
        if !path_edits.is_empty() {
            report.path_updated = true;
            journal.record(JournalOp::EditedPath {
                edits: path_edits.clone(),
            })?;
        }

        let now = utc_now_iso();
        let mut manifest = InstallManifest {
            format: MANIFEST_FORMAT,
            schema: MANIFEST_SCHEMA.to_string(),
            nyx_version: toc.nyx_version,
            installer_version: env!("CARGO_PKG_VERSION").to_string(),
            install_id: install_id.clone(),
            target_triple: toc.target_triple,
            os: backend.os(),
            scope: effective_scope,
            layout: layout.layout,
            install_root: layout.install_root.display().to_string(),
            bin_dir: layout.bin_dir.display().to_string(),
            resource_dir: layout.resource_dir.display().to_string(),
            manifest_path: layout.manifest_path.display().to_string(),
            installed_at: old_manifest
                .as_ref()
                .map_or_else(|| now.clone(), |m| m.installed_at.clone()),
            updated_at: now,
            previous_version: old_manifest.as_ref().map(|m| m.nyx_version.clone()),
            files: manifest_files,
            symlinks,
            path_edits,
            desktop_entries: vec![],
            file_associations: vec![],
            ai_hosts: vec![],
        };

        let (changed_files, bundle_warn) = backend.finalize_bundle(&manifest, &plat_opts, paths)?;
        for ef in changed_files {
            if let Some(known) = manifest
                .files
                .iter_mut()
                .find(|f| f.base == ef.base && f.rel_path == ef.rel_path)
            {
                *known = ef;
            } else {
                let abs = file_abs_path(&manifest, &ef);
                journal.record(JournalOp::CreatedFile {
                    path: abs.display().to_string(),
                })?;
                manifest.files.push(ef);
            }
        }
        report.files_written = manifest.files.len();
        report.warnings.extend(bundle_warn);

        let (desktop_entries, d_warn) = backend.install_desktop(&manifest, &plat_opts, paths)?;
        report.warnings.extend(d_warn);
        if !desktop_entries.is_empty() {
            report.desktop_updated = true;
            journal.record(JournalOp::CreatedDesktop {
                entries: desktop_entries.clone(),
            })?;
        }
        manifest.desktop_entries = desktop_entries;

        let (file_assocs, f_warn) = backend.install_file_assoc(&manifest, &plat_opts, paths)?;
        report.warnings.extend(f_warn);
        if !file_assocs.is_empty() {
            report.file_assoc_updated = true;
            journal.record(JournalOp::EditedFileAssoc {
                assocs: file_assocs.clone(),
            })?;
        }
        manifest.file_associations = file_assocs;

        let mcp_exe = layout.bin_dir.join(exe_filename("nyx-mcp", backend.os()));
        let old_mcp = old_manifest
            .as_ref()
            .map(|m| PathBuf::from(&m.bin_dir).join(exe_filename("nyx-mcp", backend.os())));
        let (ai_records, host_outcomes, c_warn, c_next) = connect_hook::apply_connections(
            paths.connect_env(backend.os()).as_ref(),
            effective_scope,
            &mcp_exe,
            old_mcp.as_deref(),
            old_manifest.as_ref().map_or(&[], |m| &m.ai_hosts),
            &opts.connect_policy,
            false,
        );
        let new_connected_ids: Vec<String> = ai_records
            .iter()
            .filter(|r| r.previous_state == "not_connected")
            .map(|r| r.host_id.clone())
            .collect();
        if !new_connected_ids.is_empty() {
            journal.record(JournalOp::ConnectedHosts {
                mcp_exe: nyx_connect::plain_path(mcp_exe.clone())
                    .display()
                    .to_string(),
                ids: new_connected_ids,
            })?;
        }
        manifest.ai_hosts = ai_records;
        report.ai_hosts = host_outcomes;
        report.warnings.extend(c_warn);
        report.next_steps.extend(c_next);

        if let Some(ref ws) = validated_ws {
            if effective_scope != InstallScope::System {
                if let Some(cfg_path) = nyx_store::workspace::user_config_path_with(&cfg_env) {
                    let prev_bytes = std::fs::symlink_metadata(&cfg_path)
                        .ok()
                        .filter(|m| !is_symlink_or_reparse(m) && m.is_file())
                        .and_then(|_| std::fs::read(&cfg_path).ok());
                    nyx_store::workspace::write_configured_workspace_with(&cfg_env, Some(ws))
                        .map_err(anyhow::Error::msg)?;
                    journal.record(JournalOp::EditedWorkspaceConfig {
                        path: cfg_path.display().to_string(),
                        previous_bytes: prev_bytes,
                    })?;
                }
            }
        }
        if effective_scope != InstallScope::System {
            if let Some(mode) = opts.compute_profile {
                let mut prefs =
                    nyx_store::compute::read_compute_preferences_with(&cfg_env).unwrap_or_default();
                if prefs.mode != mode {
                    prefs.mode = mode;
                    record_and_write_compute_prefs(&cfg_env, &prefs, &mut journal)?;
                }
            }
        }

        if opts.add_path {
            let (_, sw) = collect_shadow_warnings(&layout.bin_dir, effective_scope, backend, paths);
            report.warnings.extend(sw);
        }

        // Phase 6: Write Manifest & MCP Smoke
        emit_progress(
            on_progress,
            6,
            0.92,
            "Writing install manifest and verifying installation",
        );
        if let Some(mp) = layout.manifest_path.parent() {
            validate_or_create_secure_dir(mp)?;
        }
        if let Ok(meta) = std::fs::symlink_metadata(&layout.manifest_path) {
            if is_symlink_or_reparse(&meta) || meta.is_dir() {
                bail!(
                    "refusing symlink, reparse point, or directory at manifest path '{}'",
                    layout.manifest_path.display()
                );
            }
        }
        let m_tmp = layout
            .manifest_path
            .with_extension(format!("tmp-{install_id}"));
        let m_json = serde_json::to_string_pretty(&manifest)? + "\n";
        let m_guard = crate::safety::TempFileGuard::new(m_tmp.clone());
        {
            let mut mf = open_exclusive_file(m_guard.path(), 0o644)?;
            mf.write_all(m_json.as_bytes())?;
            mf.flush()?;
        }
        if std::fs::symlink_metadata(&layout.manifest_path).is_ok() {
            let _ = std::fs::remove_file(&layout.manifest_path);
        }
        std::fs::rename(m_guard.path(), &layout.manifest_path)?;
        let _ = m_guard.disarm();

        if opts.run_mcp_smoke && mcp_exe.is_file() {
            match connect_hook::smoke_test_mcp(&mcp_exe) {
                Ok(info) => report.doctor_checks.push(DoctorCheck {
                    name: "mcp_handshake".into(),
                    tier: "required".into(),
                    status: "ok".into(),
                    detail: format!(
                        "{} {} ({} tools)",
                        info.name,
                        info.version,
                        info.tools.len()
                    ),
                }),
                Err(e) => {
                    report.doctor_checks.push(DoctorCheck {
                        name: "mcp_handshake".into(),
                        tier: "required".into(),
                        status: "warn".into(),
                        detail: e.clone(),
                    });
                    report
                        .warnings
                        .push(format!("MCP verification warning: {e}"));
                }
            }
        }

        let cal_check = maybe_run_install_calibration(
            opts,
            effective_scope,
            backend.os(),
            &layout.bin_dir,
            &cfg_env,
            &mut journal,
            on_progress,
        );
        report.doctor_checks.push(cal_check);

        let _ = std::fs::remove_dir_all(&stage_dir);
        let _ = std::fs::remove_dir_all(&backup_dir);
        Ok(manifest)
    })();

    if paused_queue {
        if let Some(ws) = active_workspace.as_deref() {
            let _ = inspector.resume_shared_queue(ws);
        }
    }

    match run_result {
        Ok(_manifest) => {
            journal.commit_and_remove();
            if backend.os() != TargetOs::Windows
                && opts.add_path
                && effective_scope == InstallScope::User
            {
                report.next_steps.push(
                    "Restart your terminal or source your shell profile to use `nyx` on PATH."
                        .into(),
                );
            }
            emit_progress(on_progress, 7, 1.0, "Completed");
            Ok(report)
        }
        Err(err) => {
            emit_progress(on_progress, 7, 1.0, "Rolling back failed transaction");
            let ops = journal.ops.clone();
            replay_rollback_ops(&ops, backend, &plat_opts, paths);
            journal.commit_and_remove();
            Err(err)
        }
    }
}

/// Removes an installed `nyx` distribution cleanly without touching `Documents/nyx`.
pub fn run_uninstall(
    opts: &TxOptions,
    backend: &dyn PlatformBackend,
    inspector: &dyn ProcessInspector,
    paths: &HostPaths,
    on_progress: &mut dyn FnMut(TxProgress),
) -> Result<InstallReport> {
    backend.harden_process();
    let effective_scope = opts.effective_scope();
    backend.check_elevation(effective_scope, opts.allow_root_user)?;

    let current_exe = std::env::current_exe().ok();
    let Some((layout, manifest)) = locate_manifest(
        opts.prefix.as_deref(),
        current_exe.as_deref(),
        backend,
        effective_scope,
        paths,
    ) else {
        bail!("no nyx installation manifest found to uninstall (pass --prefix <INSTALL_DIR> if installed in a custom folder)");
    };

    let install_root = PathBuf::from(&manifest.install_root);
    validate_install_root(
        &install_root,
        backend.os(),
        manifest.scope,
        paths.home.as_deref(),
        paths.local_appdata.as_deref(),
        paths.program_files.as_deref(),
        true,
    )?;

    let plat_opts = opts.to_platform_opts(backend.os(), manifest.layout);
    let mut report = InstallReport::new(
        "uninstall",
        manifest.scope,
        manifest.install_root.clone(),
        opts.dry_run,
    );
    report.nyx_version = Some(manifest.nyx_version.clone());
    report.manifest_path = Some(manifest.manifest_path.clone());

    if opts.dry_run {
        report.files_removed = manifest.files.len();
        report.path_updated = !manifest.path_edits.is_empty();
        report.desktop_updated = !manifest.desktop_entries.is_empty();
        report.file_assoc_updated = !manifest.file_associations.is_empty();
        return Ok(report);
    }

    // Disconnect AI hosts FIRST so IDEs do not respawn `nyx-mcp` before we inspect processes!
    emit_progress(on_progress, 1, 0.15, "Disconnecting AI host MCP entries");
    let mcp_exe = PathBuf::from(&manifest.bin_dir).join(exe_filename("nyx-mcp", backend.os()));
    let (host_outcomes, h_warn) = connect_hook::remove_matching_connections(
        paths.connect_env(backend.os()).as_ref(),
        &mcp_exe,
        false,
    );
    report.ai_hosts = host_outcomes;
    report.warnings.extend(h_warn);

    emit_progress(
        on_progress,
        2,
        0.30,
        "Checking running nyx processes and shared queue",
    );
    let (paused_queue, proc_warnings) = check_processes_and_queue(
        &[install_root.as_path()],
        inspector,
        paths.documents_dir.as_deref(),
        opts.allow_terminate_procs(),
        opts.allow_pause_queue(),
        false,
    )?;
    report.warnings.extend(proc_warnings);

    emit_progress(
        on_progress,
        3,
        0.45,
        "Removing OS desktop, PATH, and file associations",
    );
    let _ = backend.prepare_uninstall_hook(&manifest, &plat_opts);
    report.desktop_updated = backend.remove_desktop(&manifest.desktop_entries, &plat_opts)?;
    report.file_assoc_updated =
        backend.remove_file_assoc(&manifest.file_associations, &plat_opts)?;
    report.path_updated = backend.remove_path(&manifest.path_edits, &plat_opts)?;
    let _ = backend.remove_symlinks(&manifest.symlinks, false)?;

    // Change CWD away from install_root BEFORE removing files (essential on Windows & clean Unix rmdir).
    if std::env::current_dir().is_ok_and(|cwd| is_inside_dir(&cwd, &install_root)) {
        #[cfg(windows)]
        let _ = std::env::set_current_dir(crate::platform::windows::system32_path());
        #[cfg(not(windows))]
        let _ = std::env::set_current_dir(std::env::temp_dir());
    }
    let running_uninstaller_inside = backend.os() == TargetOs::Windows
        && current_exe
            .as_deref()
            .is_some_and(|exe| is_inside_dir(exe, &install_root));

    emit_progress(on_progress, 4, 0.70, "Removing verified installed files");
    let summary = safe_remove_manifest_files(&manifest, opts.force, running_uninstaller_inside)?;
    report.files_removed = summary.removed_files;
    for skipped in summary.skipped_modified {
        report.warnings.push(format!(
            "preserved modified file {} (pass --force to remove)",
            skipped.display()
        ));
    }

    if paused_queue {
        if let Some(ws) = paths.documents_dir.as_deref() {
            let _ = inspector.resume_shared_queue(ws);
        }
    }

    if opts.purge_cache {
        emit_progress(
            on_progress,
            5,
            0.85,
            "Clearing temporary cache and solve history",
        );
        let n = purge_cache_and_history(paths.documents_dir.as_deref(), &paths.temp_dir);
        report
            .warnings
            .push(format!("purged {n} temporary cache/history item(s)"));
    }

    if let Some(ws) = &paths.documents_dir {
        report.next_steps.push(format!(
            "Your workflows and simulation results in {} were preserved.",
            ws.display()
        ));
    }

    if let Some(deferred) = summary.deferred_uninstaller {
        emit_progress(on_progress, 6, 0.95, "Scheduling final uninstaller cleanup");
        prepare_self_delete_sync_reaper_for_scope(
            &deferred,
            &install_root,
            std::process::id(),
            manifest.scope == InstallScope::System,
        )?;
    }

    let _ = &layout;
    emit_progress(on_progress, 7, 1.0, "Uninstall complete");
    Ok(report)
}

/// Reports current install status, versions, and optional MCP/binary checks without mutating anything.
pub fn run_status(
    opts: &TxOptions,
    backend: &dyn PlatformBackend,
    paths: &HostPaths,
) -> Result<InstallReport> {
    let scope = opts.effective_scope();
    let current_exe = std::env::current_exe().ok();
    let Some((_, manifest)) = locate_manifest(
        opts.prefix.as_deref(),
        current_exe.as_deref(),
        backend,
        scope,
        paths,
    ) else {
        let fallback_root = match opts.prefix.clone() {
            Some(p) => p,
            None => backend.default_install_root(scope, paths)?,
        };
        let mut r = InstallReport::new("status", scope, fallback_root.display().to_string(), false);
        r.ok = false;
        r.errors
            .push("nyx is not installed at this location".into());
        return Ok(r);
    };

    let mut report = InstallReport::new(
        "status",
        manifest.scope,
        manifest.install_root.clone(),
        false,
    );
    report.manifest_path = Some(manifest.manifest_path.clone());
    report.nyx_version = Some(manifest.nyx_version.clone());
    report.previous_version = manifest.previous_version.clone();

    if let Some(env) = paths.connect_env(backend.os()) {
        let mcp_exe = PathBuf::from(&manifest.bin_dir).join(exe_filename("nyx-mcp", backend.os()));
        for h in nyx_connect::list(&env, &mcp_exe) {
            report.ai_hosts.push(HostOutcome {
                id: h.id.to_string(),
                action: "status".to_string(),
                status: connect_hook::status_label(&h.status).to_string(),
                config_path: Some(h.config.display().to_string()),
                backup_path: None,
                detail: None,
            });
        }
    }
    let (_, sw) =
        collect_shadow_warnings(Path::new(&manifest.bin_dir), manifest.scope, backend, paths);
    report.warnings.extend(sw);
    Ok(report)
}

const CALIBRATE_ENV_SCRUB: &[&str] = &[
    "NYX_THREADS",
    "NYX_FACTOR_THREADS",
    "NYX_MAX_CONCURRENT_SOLVES",
    "NYX_MEMORY_FRACTION",
    "NYX_BW_KNEE_THREADS",
    "NYX_COMPUTE_PROFILE",
    "NYX_COMPUTE_MODE",
    "NYX_NO_CALIBRATE",
    "RAYON_NUM_THREADS",
    "OMP_NUM_THREADS",
];

fn record_and_write_compute_prefs(
    cfg_env: &nyx_store::workspace::WorkspaceConfigEnv,
    prefs: &nyx_store::compute::ComputePreferences,
    journal: &mut Journal,
) -> Result<()> {
    if let Some(cfg_path) = nyx_store::workspace::user_config_path_with(cfg_env) {
        let prev_bytes = std::fs::symlink_metadata(&cfg_path)
            .ok()
            .filter(|m| !is_symlink_or_reparse(m) && m.is_file())
            .and_then(|_| std::fs::read(&cfg_path).ok());
        nyx_store::compute::write_compute_preferences_with(cfg_env, Some(prefs))
            .map_err(anyhow::Error::msg)?;
        journal.record(JournalOp::EditedComputeConfig {
            path: cfg_path.display().to_string(),
            previous_bytes: prev_bytes,
        })?;
    }
    Ok(())
}

fn info_cal_check(detail: impl Into<String>) -> DoctorCheck {
    DoctorCheck {
        name: "compute_calibration".into(),
        tier: "optional".into(),
        status: "info".into(),
        detail: detail.into(),
    }
}

fn maybe_run_install_calibration(
    opts: &TxOptions,
    effective_scope: InstallScope,
    target_os: TargetOs,
    bin_dir: &Path,
    cfg_env: &nyx_store::workspace::WorkspaceConfigEnv,
    journal: &mut Journal,
    on_progress: &mut dyn FnMut(TxProgress),
) -> DoctorCheck {
    use std::io::Read;
    use std::process::{Command, Stdio};
    use std::sync::atomic::Ordering;
    use std::time::{Duration, Instant};

    if !opts.calibrate {
        return info_cal_check("skipped (--no-calibrate)");
    }
    if effective_scope == InstallScope::System {
        return info_cal_check("skipped for system-wide scope (per-user config unchanged)");
    }
    if target_os != TargetOs::current() {
        return info_cal_check("skipped (target OS differs from host OS)");
    }
    if std::env::var_os("NYX_NO_CALIBRATE").is_some() {
        return info_cal_check("skipped (NYX_NO_CALIBRATE is set)");
    }
    if std::env::var_os("NYX_NO_USER_CONFIG").is_some() {
        return info_cal_check("skipped (NYX_NO_USER_CONFIG is set)");
    }

    let worker_bin = bin_dir.join(exe_filename("nyx-worker", target_os));
    let nyx_bin = bin_dir.join(exe_filename("nyx", target_os));
    let bin = if worker_bin.is_file() {
        worker_bin
    } else if nyx_bin.is_file() {
        nyx_bin
    } else {
        return info_cal_check("skipped (no calibrator executable found)");
    };

    if opts
        .cancel_calibration
        .as_ref()
        .is_some_and(|c| c.load(Ordering::Relaxed))
    {
        return info_cal_check("skipped (cancelled by user)");
    }

    emit_progress(
        on_progress,
        6,
        0.95,
        "Checking system memory speed (takes ~2 seconds)...",
    );

    let mut cmd = Command::new(&bin);
    cmd.args(["--calibrate", "--json"])
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .env("NYX_NO_USER_CONFIG", "1");
    for k in CALIBRATE_ENV_SCRUB {
        cmd.env_remove(k);
    }

    let Ok(mut child) = cmd.spawn() else {
        return info_cal_check(format!("skipped (could not launch {})", bin.display()));
    };

    let stdout_handle = child.stdout.take().map(|mut s| {
        std::thread::spawn(move || {
            let mut buf = Vec::new();
            let _ = s.read_to_end(&mut buf);
            buf
        })
    });

    let deadline = Instant::now() + Duration::from_secs(10);
    loop {
        if opts
            .cancel_calibration
            .as_ref()
            .is_some_and(|c| c.load(Ordering::Relaxed))
        {
            let _ = child.kill();
            let _ = child.wait();
            return info_cal_check("skipped (cancelled by user)");
        }
        if Instant::now() >= deadline {
            let _ = child.kill();
            let _ = child.wait();
            return info_cal_check("skipped (timed out after 10s; automatic defaults kept)");
        }
        match child.try_wait() {
            Ok(Some(status)) => {
                if !status.success() {
                    return info_cal_check(format!(
                        "skipped (calibration exited with status {}; automatic defaults kept)",
                        status
                    ));
                }
                let bytes = stdout_handle
                    .and_then(|h| h.join().ok())
                    .unwrap_or_default();
                let Ok(cal) =
                    serde_json::from_slice::<nyx_store::compute::BandwidthCalibration>(&bytes)
                else {
                    return info_cal_check(
                        "skipped (unreadable calibration output; automatic defaults kept)",
                    );
                };
                let mut prefs =
                    nyx_store::compute::read_compute_preferences_with(cfg_env).unwrap_or_default();
                prefs.calibration = Some(cal.clone());
                let _ = record_and_write_compute_prefs(cfg_env, &prefs, journal);
                return DoctorCheck {
                    name: "compute_calibration".into(),
                    tier: "optional".into(),
                    status: "ok".into(),
                    detail: format!(
                        "{} CPU threads optimal, {:.1} GB/s peak ({:?})",
                        cal.bw_knee_threads, cal.bw_peak_gbps, cal.confidence
                    ),
                };
            }
            Ok(None) => std::thread::sleep(Duration::from_millis(100)),
            Err(e) => {
                let _ = child.kill();
                let _ = child.wait();
                return info_cal_check(format!("skipped ({e}; automatic defaults kept)"));
            }
        }
    }
}

fn build_compute_doctor_check(cfg_env: &nyx_store::workspace::WorkspaceConfigEnv) -> DoctorCheck {
    let hw = nyx_store::hardware::probe_hardware();
    let prefs = nyx_store::compute::read_compute_preferences_with(cfg_env);
    let env = nyx_store::compute::ComputeEnvOverrides::detect();
    let plan = nyx_store::compute::derive_compute_plan(&hw, prefs.as_ref(), &env);
    let hw_summary = nyx_store::hardware::format_hardware_summary(&hw);
    let cal_status = if plan.calibration_used {
        "calibrated"
    } else if plan.needs_recalibration {
        "recalibration suggested"
    } else {
        "automatic (uncalibrated)"
    };
    let env_note = if plan
        .active_overrides
        .iter()
        .any(|o| !o.source.starts_with("Settings"))
    {
        let vars: Vec<String> = plan
            .active_overrides
            .iter()
            .filter(|o| !o.source.starts_with("Settings"))
            .map(|o| format!("{}={}", o.source, o.value))
            .collect();
        format!("; env overrides: {}", vars.join(", "))
    } else {
        String::new()
    };
    DoctorCheck {
        name: "compute_profile".into(),
        tier: "optional".into(),
        status: if plan.needs_recalibration {
            "info"
        } else {
            "ok"
        }
        .into(),
        detail: format!(
            "{} · profile={} · up to {} parallel solves ({} threads solo, {} per slot) · {}{}",
            hw_summary,
            plan.mode.label(),
            plan.max_concurrent_solves,
            plan.single_job_threads,
            plan.slot_threads,
            cal_status,
            env_note,
        ),
    }
}

/// Runs verification checks across installed files (BLAKE3), OS integration, MCP handshake, and GUI libs.
pub fn run_doctor(
    opts: &TxOptions,
    backend: &dyn PlatformBackend,
    paths: &HostPaths,
) -> Result<InstallReport> {
    let scope = opts.effective_scope();
    let current_exe = std::env::current_exe().ok();
    let found = locate_manifest(
        opts.prefix.as_deref(),
        current_exe.as_deref(),
        backend,
        scope,
        paths,
    );
    let root_str = match found.as_ref() {
        Some((_, m)) => m.install_root.clone(),
        None => match opts.prefix.clone() {
            Some(p) => p.display().to_string(),
            None => backend
                .default_install_root(scope, paths)?
                .display()
                .to_string(),
        },
    };
    let mut report = InstallReport::new("doctor", scope, root_str, false);
    let manifest_ref = found.as_ref().map(|(_, m)| m);

    if let Some(m) = manifest_ref {
        report.manifest_path = Some(m.manifest_path.clone());
        report.nyx_version = Some(m.nyx_version.clone());
        let mut missing = 0usize;
        let mut modified = 0usize;
        for f in &m.files {
            let abs = file_abs_path(m, f);
            if !abs.is_file() {
                missing += 1;
            } else if file_blake3_hex(&abs).is_ok_and(|h| h != f.blake3) {
                modified += 1;
            }
        }
        let ok = missing == 0 && modified == 0;
        if !ok {
            report.ok = false;
        }
        report.doctor_checks.push(DoctorCheck {
            name: "manifest_integrity".into(),
            tier: "required".into(),
            status: if ok { "ok" } else { "fail" }.into(),
            detail: format!(
                "{} files verified ({missing} missing, {modified} modified)",
                m.files.len()
            ),
        });

        let mcp_exe = PathBuf::from(&m.bin_dir).join(exe_filename("nyx-mcp", backend.os()));
        if opts.run_mcp_smoke && mcp_exe.is_file() {
            match connect_hook::smoke_test_mcp(&mcp_exe) {
                Ok(info) => report.doctor_checks.push(DoctorCheck {
                    name: "mcp_handshake".into(),
                    tier: "required".into(),
                    status: "ok".into(),
                    detail: format!(
                        "{} {} ({} tools)",
                        info.name,
                        info.version,
                        info.tools.len()
                    ),
                }),
                Err(e) => {
                    report.ok = false;
                    report.doctor_checks.push(DoctorCheck {
                        name: "mcp_handshake".into(),
                        tier: "required".into(),
                        status: "fail".into(),
                        detail: e,
                    });
                }
            }
        }
    } else {
        report.ok = false;
        report.doctor_checks.push(DoctorCheck {
            name: "manifest_present".into(),
            tier: "required".into(),
            status: "fail".into(),
            detail: "install-manifest.json not found".into(),
        });
    }

    let plat_checks = backend.doctor_checks(manifest_ref, paths);
    for c in &plat_checks {
        if c.tier == "required" && c.status == "fail" {
            report.ok = false;
        }
    }
    report.doctor_checks.extend(plat_checks);

    if let Some(m) = manifest_ref {
        let (shadow, sw) = collect_shadow_warnings(Path::new(&m.bin_dir), m.scope, backend, paths);
        report.warnings.extend(sw);
        report.doctor_checks.push(DoctorCheck {
            name: "path_shadowing".into(),
            tier: "optional".into(),
            status: if shadow.shadowing.is_empty() {
                "ok"
            } else {
                "warn"
            }
            .into(),
            detail: if shadow.shadowing.is_empty() {
                format!("no shadowing nyx binaries precede {}", m.bin_dir)
            } else {
                shadow
                    .shadowing
                    .iter()
                    .map(|b| format!("{} ({})", b.path.display(), b.origin.label()))
                    .collect::<Vec<_>>()
                    .join("; ")
            },
        });
    }

    // Check compute profile & hardware sizing for the user environment.
    {
        let cfg_env = paths.workspace_config_env(backend.os());
        report
            .doctor_checks
            .push(build_compute_doctor_check(&cfg_env));
    }

    // Check which hosts currently see nyx.
    if let (Some(env), Some(m)) = (paths.connect_env(backend.os()), manifest_ref) {
        let mcp_exe = PathBuf::from(&m.bin_dir).join(exe_filename("nyx-mcp", backend.os()));
        for h in nyx_connect::list(&env, &mcp_exe) {
            report.ai_hosts.push(HostOutcome {
                id: h.id.to_string(),
                action: "doctor".to_string(),
                status: connect_hook::status_label(&h.status).to_string(),
                config_path: Some(h.config.display().to_string()),
                backup_path: None,
                detail: None,
            });
        }
    }
    Ok(report)
}

/// Repairs an existing installation from `source`, or restores missing/corrupted files cleanly.
pub fn run_repair(
    source: &PayloadSource,
    opts: &TxOptions,
    backend: &dyn PlatformBackend,
    inspector: &dyn ProcessInspector,
    paths: &HostPaths,
    on_progress: &mut dyn FnMut(TxProgress),
) -> Result<InstallReport> {
    let mut repair_opts = opts.clone();
    repair_opts.force = true;
    run_install_or_upgrade(
        "repair",
        source,
        &repair_opts,
        backend,
        inspector,
        paths,
        on_progress,
    )
}

/// Helper used by `tests/hermetic_tx.rs` to verify every field of a live `InstallManifest` against disk.
pub fn collect_installed_file_map(manifest: &InstallManifest) -> BTreeMap<String, PathBuf> {
    manifest
        .files
        .iter()
        .map(|f| (f.rel_path.clone(), file_abs_path(manifest, f)))
        .collect()
}
