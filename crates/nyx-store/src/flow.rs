// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! One workflow folder under `<workspace>/workflows/<slug>/`: `workflow.json`, `specs/`, `runs.jsonl`, lazy `history.jsonl`, and lazy `blobs/`.
//!
//! ```text
//! <workspace>/
//!   .gitignore                     (single workspace-root file)
//!   nyx-workspace.toml             (optional quota & retention policy)
//!   workflows/<slug>/
//!     workflow.json                the manifest (KB)
//!     history.jsonl                versions of the set-up (created lazily once >1 version exists)
//!     notes.md                     free text
//!     specs/<hash>.nyx.json        frozen specs, content addressed (versions and runs point here)
//!     specs/script-<hash>.nys      deduplicated provenance scripts
//!     runs.jsonl                   single append-only ledger per workflow (`exp` identifies experiment)
//!     blobs/                       heavy/optional artifacts (created lazily): `<rid>.h5`, `<rid>.log`
//! ```
//!
//! Every write of a whole file is write-then-rename. The manifest's run digest is derived from `runs.jsonl` and rebuilt when it is missing
//! or stale, so a crash never loses a run.

use crate::model::*;
use crate::runs::{self, RunPatch, RunRecord};
use crate::util::*;
use crate::versions::{self, Version, VersionKind};
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, OnceLock};
use std::time::Duration;

/// Automatic versions closer than this on the same experiment (and with no run on the earlier one) are merged.
pub const MERGE_SECS: i64 = 300;

/// Schema version written into `LockInfo` for cluster-aware leases.
pub const LOCK_INFO_VERSION: u32 = 1;
/// Recommended lease refresh interval (seconds) for heartbeat callers.
pub const WORKFLOW_LOCK_REFRESH_SECS: i64 = 5;
/// Lease TTL (seconds) for a local `WorkflowLock` whose holder PID still reports alive.
pub const WORKFLOW_LOCK_LOCAL_TTL_SECS: u64 = 15;
/// Lease TTL (seconds) for remote or legacy `version == 0` locks measured via MDS probe timestamps.
pub const WORKFLOW_LOCK_REMOTE_TTL_SECS: u64 = 45;
/// Orphan expiry (seconds) for an abandoned `.reclaim.<victim_token>` sentinel file.
pub const RECLAIM_ORPHAN_EXPIRY_SECS: u64 = 30;

/// Host/user/namespace identity used to decide whether local `is_pid_alive` probing is valid.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct HostIdentity {
    pub host_id: String,
    pub boot_id: String,
    pub uid: u32,
    pub pid_ns_inode: u64,
}

impl HostIdentity {
    /// Returns `true` only when `version >= 1` and `(host_id, boot_id, uid, pid_ns_inode)` all match `self`.
    pub fn matches_fields(
        &self,
        version: u32,
        host_id: &str,
        boot_id: &str,
        uid: u32,
        pid_ns_inode: u64,
    ) -> bool {
        version >= LOCK_INFO_VERSION
            && !host_id.is_empty()
            && !boot_id.is_empty()
            && host_id == self.host_id
            && boot_id == self.boot_id
            && uid == self.uid
            && pid_ns_inode == self.pid_ns_inode
    }

    /// Returns `true` when `info` belongs to the current host, boot session, user, and PID namespace.
    pub fn matches_lock(&self, info: &LockInfo) -> bool {
        self.matches_fields(
            info.version,
            &info.host_id,
            &info.boot_id,
            info.uid,
            info.pid_ns_inode,
        )
    }
}

#[cfg(windows)]
fn platform_host_id() -> String {
    extern "system" {
        fn GetComputerNameW(lpBuffer: *mut u16, nSize: *mut u32) -> i32;
    }
    let mut buf = [0u16; 256];
    let mut len = buf.len() as u32;
    // SAFETY: `buf` holds `len` UTF-16 code units; `GetComputerNameW` writes at most `len` and updates `len`.
    let ok = unsafe { GetComputerNameW(buf.as_mut_ptr(), &mut len) };
    if ok != 0 && len > 0 {
        let name = String::from_utf16_lossy(&buf[..len as usize]);
        let trimmed = name.trim();
        if !trimmed.is_empty() {
            return trimmed.to_string();
        }
    }
    std::env::var("COMPUTERNAME")
        .ok()
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "unknown-host".to_string())
}

#[cfg(unix)]
fn platform_host_id() -> String {
    extern "C" {
        fn gethostname(name: *mut std::ffi::c_char, len: usize) -> std::ffi::c_int;
    }
    let mut buf = [0u8; 256];
    // SAFETY: `buf` is a writable 256-byte buffer; `gethostname` writes within `buf.len()`.
    let rc = unsafe { gethostname(buf.as_mut_ptr().cast::<std::ffi::c_char>(), buf.len()) };
    if rc == 0 {
        let end = buf.iter().position(|&b| b == 0).unwrap_or(buf.len());
        let name = String::from_utf8_lossy(&buf[..end]).trim().to_string();
        if !name.is_empty() {
            return name;
        }
    }
    std::env::var("HOSTNAME")
        .ok()
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "unknown-host".to_string())
}

#[cfg(all(not(windows), not(unix)))]
fn platform_host_id() -> String {
    "unknown-host".to_string()
}

#[cfg(target_os = "linux")]
fn platform_boot_id() -> String {
    if let Ok(s) = std::fs::read_to_string("/proc/sys/kernel/random/boot_id") {
        let trimmed = s.trim();
        if !trimmed.is_empty() {
            return trimmed.to_string();
        }
    }
    if let Ok(stat) = std::fs::read_to_string("/proc/stat") {
        if let Some(btime) = stat
            .lines()
            .find_map(|l| l.strip_prefix("btime "))
            .map(str::trim)
        {
            if !btime.is_empty() {
                return format!("linux-btime-{btime}");
            }
        }
    }
    "linux-unknown".to_string()
}

#[cfg(target_os = "macos")]
fn platform_boot_id() -> String {
    extern "C" {
        fn sysctlbyname(
            name: *const std::ffi::c_char,
            oldp: *mut std::ffi::c_void,
            oldlenp: *mut usize,
            newp: *const std::ffi::c_void,
            newlen: usize,
        ) -> std::ffi::c_int;
    }
    let mut buf = [0u8; 128];
    let mut len = buf.len();
    let name = b"kern.bootsessionuuid\0";
    // SAFETY: `name` is NUL-terminated; `buf` is writable for `len` bytes.
    let rc = unsafe {
        sysctlbyname(
            name.as_ptr().cast::<std::ffi::c_char>(),
            buf.as_mut_ptr().cast::<std::ffi::c_void>(),
            &mut len,
            std::ptr::null(),
            0,
        )
    };
    if rc == 0 && len > 0 {
        let slice = &buf[..len.min(buf.len())];
        let end = slice.iter().position(|&b| b == 0).unwrap_or(slice.len());
        let uuid = String::from_utf8_lossy(&slice[..end]).trim().to_string();
        if !uuid.is_empty() {
            return uuid;
        }
    }
    "macos-unknown".to_string()
}

#[cfg(all(unix, not(any(target_os = "linux", target_os = "macos"))))]
fn platform_boot_id() -> String {
    if let Ok(s) = std::fs::read_to_string("/etc/machine-id") {
        let trimmed = s.trim();
        if !trimmed.is_empty() {
            return trimmed.to_string();
        }
    }
    "unix-unknown".to_string()
}

#[cfg(windows)]
fn platform_boot_id() -> String {
    static BOOT_ID: OnceLock<String> = OnceLock::new();
    BOOT_ID
        .get_or_init(|| {
            extern "system" {
                fn GetTickCount64() -> u64;
            }
            // SAFETY: Standard Win32 uptime counter taking no arguments.
            let uptime_ms = unsafe { GetTickCount64() };
            let now_ms = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|d| d.as_millis() as u64)
                .unwrap_or(0);
            let boot_ms = now_ms.saturating_sub(uptime_ms);
            // Bucket to nearest 60 s so concurrent processes on the same boot agree across timer jitter.
            let bucket = (boot_ms.saturating_add(30_000)) / 60_000;
            format!("win-boot-{bucket}")
        })
        .clone()
}

#[cfg(all(not(windows), not(unix)))]
fn platform_boot_id() -> String {
    "unknown-boot".to_string()
}

#[cfg(unix)]
fn platform_uid() -> u32 {
    extern "C" {
        fn geteuid() -> u32;
    }
    // SAFETY: `geteuid` has no preconditions and always succeeds.
    unsafe { geteuid() }
}

#[cfg(not(unix))]
fn platform_uid() -> u32 {
    0
}

#[cfg(target_os = "linux")]
fn platform_pid_ns_inode() -> u64 {
    if let Ok(target) = std::fs::read_link("/proc/self/ns/pid") {
        let s = target.to_string_lossy();
        if let Some(rest) = s.strip_prefix("pid:[").and_then(|r| r.strip_suffix(']')) {
            if let Ok(ino) = rest.parse::<u64>() {
                return ino;
            }
        }
    }
    use std::os::unix::fs::MetadataExt;
    std::fs::metadata("/proc/self/ns/pid")
        .map(|m| m.ino())
        .unwrap_or(0)
}

#[cfg(not(target_os = "linux"))]
fn platform_pid_ns_inode() -> u64 {
    0
}

/// Returns the current process's host, boot session, user, and PID-namespace identity (cached once per process).
pub fn current_host_identity() -> HostIdentity {
    static IDENTITY: OnceLock<HostIdentity> = OnceLock::new();
    IDENTITY
        .get_or_init(|| HostIdentity {
            host_id: platform_host_id(),
            boot_id: platform_boot_id(),
            uid: platform_uid(),
            pid_ns_inode: platform_pid_ns_inode(),
        })
        .clone()
}

/// Metadata stored inside `<workflow_root>/workflow.lock`.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct LockInfo {
    pub pid: u32,
    pub started_at: i64,
    pub heartbeat: i64,
    pub token: String,
    #[serde(default)]
    pub version: u32,
    #[serde(default)]
    pub host_id: String,
    #[serde(default)]
    pub boot_id: String,
    #[serde(default)]
    pub uid: u32,
    #[serde(default)]
    pub pid_ns_inode: u64,
    #[serde(default)]
    pub epoch: u64,
    #[serde(default)]
    pub seq: u64,
}

#[cfg(windows)]
pub fn is_pid_alive(pid: u32) -> bool {
    if pid == 0 {
        return false;
    }
    const PROCESS_QUERY_LIMITED_INFORMATION: u32 = 0x1000;
    const STILL_ACTIVE: u32 = 259;
    extern "system" {
        fn OpenProcess(
            dwDesiredAccess: u32,
            bInheritHandle: i32,
            dwProcessId: u32,
        ) -> *mut std::ffi::c_void;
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
pub fn is_pid_alive(pid: u32) -> bool {
    if pid == 0 {
        return false;
    }
    if let Ok(stat) = std::fs::read_to_string(format!("/proc/{pid}/stat")) {
        if let Some(after_comm) = stat.rfind(')') {
            if let Some(state_ch) = stat[after_comm + 1..].trim_start().chars().next() {
                return !matches!(state_ch, 'Z' | 'X' | 'x');
            }
        }
        return true;
    }
    extern "C" {
        fn kill(pid: i32, sig: i32) -> i32;
    }
    let Ok(pid_i32) = i32::try_from(pid) else {
        return false;
    };
    // SAFETY: signal 0 probes existence of `pid_i32` without delivering a signal.
    let rc = unsafe { kill(pid_i32, 0) };
    if rc == 0 {
        return true;
    }
    matches!(std::io::Error::last_os_error().raw_os_error(), Some(1))
}

#[cfg(all(unix, not(target_os = "linux")))]
pub fn is_pid_alive(pid: u32) -> bool {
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
pub fn is_pid_alive(_pid: u32) -> bool {
    false
}

fn sanitize_lock_token(raw: &str) -> String {
    if !raw.is_empty()
        && raw.len() <= 64
        && raw
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b == b'-' || b == b'_')
    {
        raw.to_string()
    } else {
        blake3::hash(raw.as_bytes()).to_hex()[..32].to_string()
    }
}

struct UnlinkOnDrop(Option<PathBuf>);

impl UnlinkOnDrop {
    fn new(path: PathBuf) -> Self {
        Self(Some(path))
    }
}

impl Drop for UnlinkOnDrop {
    fn drop(&mut self) {
        if let Some(p) = self.0.take() {
            let _ = std::fs::remove_file(p);
        }
    }
}

fn create_mds_probe_file(
    lock_dir: &Path,
    self_token: &str,
) -> Result<(UnlinkOnDrop, std::time::SystemTime), String> {
    let base_tok = sanitize_lock_token(self_token);
    for attempt in 0..4 {
        let name = if attempt == 0 {
            format!(".lock-probe.{base_tok}")
        } else {
            format!(".lock-probe.{base_tok}.{}", random_token())
        };
        let probe_path = lock_dir.join(name);
        match open_exclusive_private_file(&probe_path) {
            Ok(file) => {
                drop(file);
                let guard = UnlinkOnDrop::new(probe_path.clone());
                let mtime = std::fs::metadata(&probe_path)
                    .and_then(|m| m.modified())
                    .map_err(|e| io_err(&probe_path, e))?;
                return Ok((guard, mtime));
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(io_err(&probe_path, e)),
        }
    }
    Err(io_err(lock_dir, "could not create unique .lock-probe file"))
}

/// Measures whether `lock_path` has exceeded `ttl` against the filesystem MDS clock by creating
/// a 0-byte `.lock-probe.<self_token>` file in `lock_dir`, comparing `probe_mtime - lock_mtime >= ttl`,
/// confirming via `confirm_unchanged` on re-open that `(token, seq)` did not advance, and unlinking the probe.
pub fn mds_lock_probe_stale<F>(
    lock_dir: &Path,
    lock_path: &Path,
    self_token: &str,
    ttl: Duration,
    confirm_unchanged: F,
) -> Result<bool, String>
where
    F: FnOnce(&Path) -> Result<bool, String>,
{
    let (_guard, probe_mtime) = create_mds_probe_file(lock_dir, self_token)?;
    let lock_mtime = match std::fs::metadata(lock_path) {
        Ok(meta) => meta.modified().map_err(|e| io_err(lock_path, e))?,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(false),
        Err(e) => return Err(io_err(lock_path, e)),
    };
    let elapsed = probe_mtime
        .duration_since(lock_mtime)
        .unwrap_or(Duration::ZERO);
    if elapsed < ttl {
        return Ok(false);
    }
    confirm_unchanged(lock_path)
}

/// Serializes stale lock reclamation on `(victim_token, victim_seq)` via an exclusive
/// `.reclaim.<victim_token>` file (`create_new(true)`, 30s MDS-probed orphan expiry).
/// Re-verifies via `confirm_victim` that the same `(victim_token, victim_seq)` is still active
/// on disk before calling `replace_lock`. Returns `Ok(None)` cleanly if another node holds the
/// reclaim sentinel or already replaced the victim lock.
pub fn try_claim_victim_reclaim<T, FVerify, FReplace>(
    lock_dir: &Path,
    lock_path: &Path,
    victim_token: &str,
    probe_token: &str,
    confirm_victim: FVerify,
    replace_lock: FReplace,
) -> Result<Option<T>, String>
where
    FVerify: FnOnce(&Path) -> Result<bool, String>,
    FReplace: FnOnce(&Path) -> Result<T, String>,
{
    let safe_victim = sanitize_lock_token(victim_token);
    let reclaim_path = lock_dir.join(format!(".reclaim.{safe_victim}"));
    let mut reclaimed_orphan = false;
    let _guard = loop {
        match open_exclusive_private_file(&reclaim_path) {
            Ok(f) => {
                drop(f);
                break UnlinkOnDrop::new(reclaim_path.clone());
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                if reclaimed_orphan {
                    return Ok(None);
                }
                let orphan_ttl = Duration::from_secs(RECLAIM_ORPHAN_EXPIRY_SECS);
                let expired =
                    mds_lock_probe_stale(lock_dir, &reclaim_path, probe_token, orphan_ttl, |_| {
                        Ok(true)
                    })?;
                if !expired {
                    return Ok(None);
                }
                match std::fs::remove_file(&reclaim_path) {
                    Ok(()) => {}
                    Err(err) if err.kind() == std::io::ErrorKind::NotFound => {}
                    Err(err) => return Err(io_err(&reclaim_path, err)),
                }
                reclaimed_orphan = true;
            }
            Err(e) => return Err(io_err(&reclaim_path, e)),
        }
    };

    if !confirm_victim(lock_path)? {
        return Ok(None);
    }
    let replaced = replace_lock(lock_path)?;
    Ok(Some(replaced))
}

fn in_process_locks() -> &'static Mutex<HashSet<String>> {
    static TOKENS: OnceLock<Mutex<HashSet<String>>> = OnceLock::new();
    TOKENS.get_or_init(|| Mutex::new(HashSet::new()))
}

fn register_in_process_lock(token: &str) {
    in_process_locks()
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .insert(token.to_string());
}

fn unregister_in_process_lock(token: &str) {
    in_process_locks()
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .remove(token);
}

fn is_in_process_lock(token: &str) -> bool {
    in_process_locks()
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .contains(token)
}

fn record_run_mutex(root: &Path) -> Arc<Mutex<()>> {
    static PATH_LOCKS: OnceLock<Mutex<HashMap<PathBuf, Arc<Mutex<()>>>>> = OnceLock::new();
    let key = std::fs::canonicalize(root).unwrap_or_else(|_| root.to_path_buf());
    let mut map = PATH_LOCKS
        .get_or_init(|| Mutex::new(HashMap::new()))
        .lock()
        .unwrap_or_else(|e| e.into_inner());
    Arc::clone(map.entry(key).or_insert_with(|| Arc::new(Mutex::new(()))))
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
            std::thread::sleep(Duration::from_millis(10));
        }
    }
    Err(io_err(path, last_err))
}

/// Checks whether an existing `LockInfo` on disk is stale:
/// - Same `(host_id, boot_id, uid, pid_ns_inode)` and `version >= 1`: immediate `0s` recovery if `!is_pid_alive(pid)`,
///   otherwise MDS-probed `15s` local TTL.
/// - Remote host/boot/uid/namespace or legacy `version == 0`: strictly MDS-probed `45s` remote TTL (never calls `is_pid_alive`).
pub fn is_lock_info_stale(
    lock_dir: &Path,
    lock_path: &Path,
    existing: &LockInfo,
    probe_token: &str,
) -> Result<bool, String> {
    let self_id = current_host_identity();
    if self_id.matches_lock(existing) {
        if !is_pid_alive(existing.pid) {
            return Ok(true);
        }
        return mds_lock_probe_stale(
            lock_dir,
            lock_path,
            probe_token,
            Duration::from_secs(WORKFLOW_LOCK_LOCAL_TTL_SECS),
            |p| {
                Ok(read_lock_info(p)
                    .is_ok_and(|cur| cur.token == existing.token && cur.seq == existing.seq))
            },
        );
    }
    mds_lock_probe_stale(
        lock_dir,
        lock_path,
        probe_token,
        Duration::from_secs(WORKFLOW_LOCK_REMOTE_TTL_SECS),
        |p| {
            Ok(read_lock_info(p)
                .is_ok_and(|cur| cur.token == existing.token && cur.seq == existing.seq))
        },
    )
}

/// Advisory exclusive lock on `<workflow_root>/workflow.lock` with cluster identity, MDS-probed TTL, and atomic refresh.
#[derive(Debug)]
pub struct WorkflowLock {
    path: PathBuf,
    pub info: LockInfo,
    released: bool,
}

impl WorkflowLock {
    fn build_info(epoch: u64) -> LockInfo {
        let now = now_secs();
        let id = current_host_identity();
        LockInfo {
            pid: std::process::id(),
            started_at: now,
            heartbeat: now,
            token: random_token(),
            version: LOCK_INFO_VERSION,
            host_id: id.host_id,
            boot_id: id.boot_id,
            uid: id.uid,
            pid_ns_inode: id.pid_ns_inode,
            epoch,
            seq: 0,
        }
    }

    fn try_create(path: &Path) -> std::io::Result<WorkflowLock> {
        let info = Self::build_info(1);
        let json = serde_json::to_string(&info).map_err(std::io::Error::other)?;
        let mut f = open_exclusive_private_file(path)?;
        if let Err(e) = f.write_all(json.as_bytes()).and_then(|()| f.flush()) {
            drop(f);
            let _ = std::fs::remove_file(path);
            return Err(e);
        }
        drop(f);
        Ok(WorkflowLock {
            path: path.to_path_buf(),
            info,
            released: false,
        })
    }

    fn replace_atomic(path: &Path, prev_epoch: u64) -> Result<WorkflowLock, String> {
        let info = Self::build_info(prev_epoch.saturating_add(1).max(1));
        let json = serde_json::to_string(&info).map_err(|e| e.to_string())?;
        write_atomic(path, json.as_bytes()).map_err(|e| io_err(path, e))?;
        let on_disk = read_lock_info(path)?;
        if on_disk.token != info.token {
            return Err(format!(
                "{}: workflow lock was taken over concurrently",
                path.display()
            ));
        }
        register_in_process_lock(&info.token);
        Ok(WorkflowLock {
            path: path.to_path_buf(),
            info,
            released: false,
        })
    }

    /// Acquires `<root>/workflow.lock`. Returns `Ok(Ok(lock))` on success, or `Ok(Err(holder))` if an active lock is held.
    pub fn acquire(root: &Path) -> Result<Result<WorkflowLock, LockInfo>, String> {
        create_private_dir_all(root).map_err(|e| io_err(root, e))?;
        let path = root.join("workflow.lock");
        for _ in 0..4 {
            match Self::try_create(&path) {
                Ok(mut lock) => {
                    let on_disk = read_lock_info(&path)?;
                    if on_disk.token == lock.info.token {
                        register_in_process_lock(&lock.info.token);
                        return Ok(Ok(lock));
                    }
                    lock.released = true;
                    return Ok(Err(on_disk));
                }
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                    let existing = match read_lock_info(&path) {
                        Ok(info) => info,
                        Err(_) if !path.exists() => continue,
                        Err(err) => return Err(err),
                    };
                    let probe_tok = random_token();
                    if !is_lock_info_stale(root, &path, &existing, &probe_tok)? {
                        return Ok(Err(existing));
                    }
                    let victim_tok = existing.token.clone();
                    let victim_seq = existing.seq;
                    let victim_epoch = existing.epoch;
                    let reclaimed = try_claim_victim_reclaim(
                        root,
                        &path,
                        &victim_tok,
                        &probe_tok,
                        |p| {
                            Ok(read_lock_info(p)
                                .is_ok_and(|cur| cur.token == victim_tok && cur.seq == victim_seq))
                        },
                        |p| Self::replace_atomic(p, victim_epoch),
                    )?;
                    if let Some(lock) = reclaimed {
                        return Ok(Ok(lock));
                    }
                    continue;
                }
                Err(e) => return Err(io_err(&path, e)),
            }
        }
        match read_lock_info(&path) {
            Ok(existing) => Ok(Err(existing)),
            Err(e) => Err(e),
        }
    }

    /// Updates `heartbeat` and increments `seq` via atomic temp+rename if this lock still owns the token on disk.
    pub fn refresh(&mut self) -> Result<(), String> {
        let on_disk = read_lock_info(&self.path)?;
        if on_disk.token != self.info.token {
            return Err(format!(
                "{}: workflow lock was taken over",
                self.path.display()
            ));
        }
        self.info.heartbeat = now_secs();
        self.info.seq = self.info.seq.saturating_add(1);
        let json = serde_json::to_string(&self.info).map_err(|e| e.to_string())?;
        write_atomic(&self.path, json.as_bytes()).map_err(|e| io_err(&self.path, e))
    }

    /// Forcibly replaces any existing lock at `<root>/workflow.lock` with a new lock owned by this process.
    pub fn take_over(root: &Path) -> Result<WorkflowLock, String> {
        create_private_dir_all(root).map_err(|e| io_err(root, e))?;
        let path = root.join("workflow.lock");
        let prev_epoch = read_lock_info(&path).map(|i| i.epoch).unwrap_or(0);
        Self::replace_atomic(&path, prev_epoch)
    }

    fn remove_if_owned(&self) -> Result<(), String> {
        unregister_in_process_lock(&self.info.token);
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
    pub fn release(mut self) -> Result<(), String> {
        let res = self.remove_if_owned();
        self.released = true;
        res
    }
}

impl Drop for WorkflowLock {
    fn drop(&mut self) {
        if !self.released {
            let _ = self.remove_if_owned();
        }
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

/// Workflows directory inside a workspace (`<workspace>/workflows`).
pub fn workflows_root(workspace: &Path) -> PathBuf {
    workspace.join("workflows")
}

/// Ensures the single workspace-root `.gitignore` exists without overwriting user edits.
pub fn ensure_workspace_gitignore(workspace: &Path) -> Result<(), String> {
    create_private_dir_all(workspace).map_err(|e| io_err(workspace, e))?;
    let p = workspace.join(".gitignore");
    if p.exists() {
        return Ok(());
    }
    write_atomic(
        &p,
        b"# meshes and heavy results stay out of git\nworkflows/*/blobs/*.h5\nworkflows/*/blobs/*.hdf5\nworkflows/*/blobs/*.mesh\n*.tmp*\n.tmp-jobs/\nworkflow.lock\n",
    )
    .map_err(|e| io_err(&p, e))
}

fn allocate_numbered_workflow_dir(wf_root: &Path, base_slug: &str) -> Result<PathBuf, String> {
    let first = wf_root.join(base_slug);
    match create_private_dir_exclusive(&first) {
        Ok(()) => return Ok(first),
        Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {}
        Err(e) => return Err(io_err(&first, e)),
    }
    let mut max_n: usize = 1;
    let prefix = format!("{base_slug}-");
    if let Ok(rd) = std::fs::read_dir(wf_root) {
        for ent in rd.flatten() {
            if let Some(name) = ent.file_name().to_str() {
                if let Some(rest) = name.strip_prefix(&prefix) {
                    if let Ok(n) = rest.parse::<usize>() {
                        if n > max_n {
                            max_n = n;
                        }
                    }
                }
            }
        }
    }
    let mut n = max_n.saturating_add(1);
    for _ in 0..4096 {
        let cand = wf_root.join(format!("{base_slug}-{n}"));
        match create_private_dir_exclusive(&cand) {
            Ok(()) => return Ok(cand),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => n += 1,
            Err(e) => return Err(io_err(&cand, e)),
        }
    }
    Err(format!(
        "{}: could not allocate numbered workflow directory for '{base_slug}'",
        wf_root.display()
    ))
}

fn id_exists_in_workspace(wf_root: &Path, id: &str) -> bool {
    let Ok(rd) = std::fs::read_dir(wf_root) else {
        return false;
    };
    for ent in rd.flatten() {
        let p = ent.path().join("workflow.json");
        if p.is_file() {
            if let Ok(text) = std::fs::read_to_string(&p) {
                if let Ok(wf) = serde_json::from_str::<Workflow>(&text) {
                    if wf.id == id {
                        return true;
                    }
                }
            }
        }
    }
    false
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
        if let Some(e) = self.wf.experiment(eid) {
            self.frozen_path(&e.spec_hash)
        } else {
            self.root.join("specs").join(format!("{eid}.nyx.json"))
        }
    }
    pub fn runs_path(&self) -> PathBuf {
        self.root.join("runs.jsonl")
    }
    pub fn specs_dir(&self) -> PathBuf {
        self.root.join("specs")
    }
    pub fn frozen_path(&self, hash: &str) -> PathBuf {
        self.root
            .join("specs")
            .join(format!("{}.nyx.json", hash.replace(':', "-")))
    }
    pub fn script_path(&self, hash: &str) -> PathBuf {
        self.root
            .join("specs")
            .join(format!("script-{}.nys", hash.trim_start_matches("b3:")))
    }
    pub fn blobs_dir(&self) -> PathBuf {
        self.root.join("blobs")
    }
    pub fn blob_h5(&self, rid: &str) -> PathBuf {
        self.blobs_dir().join(format!("{rid}.h5"))
    }
    pub fn blob_log(&self, rid: &str) -> PathBuf {
        self.blobs_dir().join(format!("{rid}.log"))
    }
    pub fn blob_analyses(&self, rid: &str) -> PathBuf {
        self.blobs_dir().join(format!("{rid}.analyses.json"))
    }

    // ------------------------------------------------------------------------------------------------------ create, open, save

    /// Creates the folder `<workspace>/<slug>_<id>` with one experiment holding `spec_json` (the first version).
    pub fn create(
        workspace: &Path,
        title: &str,
        origin: &str,
        spec_json: &str,
    ) -> Result<WorkflowDir, String> {
        Self::create_as(workspace, None, title, origin, spec_json)
    }

    /// Like `create` with a chosen id (a draft that has lived in a tab keeps the id it was shown under).
    pub fn create_as(
        workspace: &Path,
        id: Option<&str>,
        title: &str,
        origin: &str,
        spec_json: &str,
    ) -> Result<WorkflowDir, String> {
        Self::create_with(workspace, id, title, origin, spec_json, crate::card::plain)
    }

    /// Like `create_as` with the function that makes cards from specs.
    pub fn create_with(
        workspace: &Path,
        id: Option<&str>,
        title: &str,
        origin: &str,
        spec_json: &str,
        card_of: CardFn,
    ) -> Result<WorkflowDir, String> {
        parse_spec(spec_json)?;
        let wf_root = workflows_root(workspace);
        create_private_dir_all(&wf_root).map_err(|e| io_err(&wf_root, e))?;
        ensure_workspace_gitignore(workspace)?;
        let mut wf = Workflow::new(title, origin);
        if let Some(id) = id {
            if !id_exists_in_workspace(&wf_root, id) {
                wf.id = id.to_string();
            }
        }
        let base_slug = slug(title);
        let root = allocate_numbered_workflow_dir(&wf_root, &base_slug)?;
        wf.experiments.clear();
        let mut d = WorkflowDir {
            root,
            wf,
            card_of,
            loaded_manifest_hash: String::new(),
        };
        d.add_experiment("Experiment 1", spec_json, None)?;
        Ok(d)
    }

    /// Opens an existing workflow at `<workspace>/workflows/<slug(title)>` (committing `spec_json` if changed),
    /// or creates it when absent.
    pub fn open_or_create_with(
        workspace: &Path,
        title: &str,
        origin: &str,
        spec_json: &str,
        card_of: CardFn,
    ) -> Result<WorkflowDir, String> {
        parse_spec(spec_json)?;
        let wf_root = workflows_root(workspace);
        create_private_dir_all(&wf_root).map_err(|e| io_err(&wf_root, e))?;
        ensure_workspace_gitignore(workspace)?;
        let s = slug(title);
        let root = wf_root.join(&s);
        if root.join("workflow.json").is_file() {
            let mut d = Self::open_with(&root, card_of)?;
            let eid =
                d.wf.experiments
                    .last()
                    .map(|e| e.id.clone())
                    .unwrap_or_else(|| "e1".into());
            d.commit_spec(&eid, spec_json)?;
            return Ok(d);
        }
        match create_private_dir_exclusive(&root) {
            Ok(()) => {
                let mut wf = Workflow::new(title, origin);
                wf.experiments.clear();
                let mut d = WorkflowDir {
                    root,
                    wf,
                    card_of,
                    loaded_manifest_hash: String::new(),
                };
                d.add_experiment("Experiment 1", spec_json, None)?;
                Ok(d)
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                for _ in 0..40 {
                    if root.join("workflow.json").is_file() {
                        break;
                    }
                    std::thread::sleep(Duration::from_millis(15));
                }
                let mut d = Self::open_with(&root, card_of)?;
                let eid =
                    d.wf.experiments
                        .last()
                        .map(|e| e.id.clone())
                        .unwrap_or_else(|| "e1".into());
                d.commit_spec(&eid, spec_json)?;
                Ok(d)
            }
            Err(e) => Err(io_err(&root, e)),
        }
    }

    /// Reuses an existing deterministic `<workspace>/workflows/<slug>` (or `<slug>-N`) when the active
    /// spec hash is unchanged; otherwise creates a fresh numbered `<slug>` / `<slug>-2` inside `workflows/`.
    pub fn reuse_unchanged_or_create_with(
        workspace: &Path,
        title: &str,
        origin: &str,
        spec_json: &str,
        card_of: CardFn,
    ) -> Result<WorkflowDir, String> {
        parse_spec(spec_json)?;
        let wf_root = workflows_root(workspace);
        create_private_dir_all(&wf_root).map_err(|e| io_err(&wf_root, e))?;
        ensure_workspace_gitignore(workspace)?;
        let base_slug = slug(title);
        let h = hash_bytes(spec_json.as_bytes());
        let first = wf_root.join(&base_slug);
        if first.join("workflow.json").is_file() {
            if let Ok(d) = Self::open_with(&first, card_of) {
                if d.wf.experiments.last().is_some_and(|e| e.spec_hash == h) {
                    return Ok(d);
                }
            }
        }
        let prefix = format!("{base_slug}-");
        let mut numbered: Vec<(usize, PathBuf)> = Vec::new();
        if let Ok(rd) = std::fs::read_dir(&wf_root) {
            for ent in rd.flatten() {
                if let Some(name) = ent.file_name().to_str() {
                    if let Some(rest) = name.strip_prefix(&prefix) {
                        if let Ok(n) = rest.parse::<usize>() {
                            numbered.push((n, ent.path()));
                        }
                    }
                }
            }
        }
        numbered.sort_by_key(|a| std::cmp::Reverse(a.0));
        for (_, cand) in numbered {
            if cand.join("workflow.json").is_file() {
                if let Ok(d) = Self::open_with(&cand, card_of) {
                    if d.wf.experiments.last().is_some_and(|e| e.spec_hash == h) {
                        return Ok(d);
                    }
                }
            }
        }
        Self::create_with(workspace, None, title, origin, spec_json, card_of)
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
        let wf: Workflow = serde_json::from_str(&text)
            .map_err(|e| io_err(&p, format!("not a nyx workflow: {e}")))?;
        if wf.nyx > FORMAT {
            return Err(format!(
                "{}: made with a newer nyx (format {}, this one reads {FORMAT})",
                p.display(),
                wf.nyx
            ));
        }
        if wf.nyx < FORMAT {
            return Err(format!(
                "{}: legacy nyx-store format {} is not supported by clean-slate format {FORMAT}",
                p.display(),
                wf.nyx
            ));
        }
        Ok(WorkflowDir {
            root: root.to_path_buf(),
            wf,
            card_of,
            loaded_manifest_hash,
        })
    }

    pub fn loaded_manifest_hash(&self) -> &str {
        &self.loaded_manifest_hash
    }

    fn verify_manifest_hash(&self) -> Result<(), String> {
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
        Ok(())
    }

    fn acquire_lock_for_write(root: &Path) -> Result<Option<WorkflowLock>, String> {
        for attempt in 0..10 {
            match WorkflowLock::acquire(root)? {
                Ok(lock) => return Ok(Some(lock)),
                Err(holder) if !holder.token.is_empty() && is_in_process_lock(&holder.token) => {
                    return Ok(None);
                }
                Err(holder) if attempt == 9 => {
                    return Err(format!(
                        "{}: workflow locked by pid {} on host '{}' (token {})",
                        root.display(),
                        holder.pid,
                        holder.host_id,
                        holder.token
                    ));
                }
                Err(_) => std::thread::sleep(Duration::from_millis(25)),
            }
        }
        unreachable!()
    }

    fn save_unlocked(&mut self) -> Result<(), String> {
        self.verify_manifest_hash()?;
        let p = self.manifest_path();
        let text = serde_json::to_string_pretty(&self.wf).map_err(|e| e.to_string())?;
        write_atomic(&p, text.as_bytes()).map_err(|e| io_err(&p, e))?;
        self.loaded_manifest_hash = hash_bytes(text.as_bytes());
        Ok(())
    }

    pub fn save(&mut self) -> Result<(), String> {
        let proc_guard = record_run_mutex(&self.root);
        let _proc_lock = proc_guard.lock().unwrap_or_else(|e| e.into_inner());
        let _wf_lock = Self::acquire_lock_for_write(&self.root)?;
        self.save_unlocked()
    }

    /// Edited, ran or noted: the dashboard's three-day clock restarts. Looking at a workflow never calls this.
    fn touch_unlocked(&mut self) -> Result<(), String> {
        self.verify_manifest_hash()?;
        self.wf.touched = iso(now_secs());
        self.save_unlocked()
    }

    pub fn touch(&mut self) -> Result<(), String> {
        let proc_guard = record_run_mutex(&self.root);
        let _proc_lock = proc_guard.lock().unwrap_or_else(|e| e.into_inner());
        let _wf_lock = Self::acquire_lock_for_write(&self.root)?;
        self.touch_unlocked()
    }

    fn freeze(&self, text: &str) -> Result<String, String> {
        let h = hash_bytes(text.as_bytes());
        let p = self.frozen_path(&h);
        if !p.exists() {
            write_atomic(&p, text.as_bytes()).map_err(|e| io_err(&p, e))?;
        }
        Ok(h)
    }

    /// Deduplicates script provenance text into `specs/script-<b3>.nys` and returns
    /// `(relative_path, byte_len)`.
    pub fn ensure_script(&self, text: &str) -> Result<(String, u64), String> {
        let h = hash_bytes(text.as_bytes());
        let p = self.script_path(&h);
        if !p.exists() {
            write_atomic(&p, text.as_bytes()).map_err(|e| io_err(&p, e))?;
        }
        let rel = format!(
            "specs/{}",
            p.file_name()
                .and_then(|n| n.to_str())
                .unwrap_or("script.nys")
        );
        Ok((rel, text.len() as u64))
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
    pub fn add_experiment(
        &mut self,
        title: &str,
        spec_json: &str,
        parent: Option<&str>,
    ) -> Result<String, String> {
        let proc_guard = record_run_mutex(&self.root);
        let _proc_lock = proc_guard.lock().unwrap_or_else(|e| e.into_inner());
        let _wf_lock = Self::acquire_lock_for_write(&self.root)?;
        self.verify_manifest_hash()?;
        let value = parse_spec(spec_json)?;
        let id = format!("e{}", self.wf.experiments.len() + 1);
        let hash = self.freeze(spec_json)?;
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
        self.touch_unlocked()?;
        Ok(id)
    }

    /// Copies an experiment's current spec and runs nothing: the fork remembers its parent.
    pub fn fork(&mut self, eid: &str, title: &str) -> Result<String, String> {
        let text = self.read_spec(eid)?;
        self.add_experiment(title, &text, Some(eid))
    }

    pub fn link(&mut self, from: &str, to: &str, label: &str) -> Result<(), String> {
        let proc_guard = record_run_mutex(&self.root);
        let _proc_lock = proc_guard.lock().unwrap_or_else(|e| e.into_inner());
        let _wf_lock = Self::acquire_lock_for_write(&self.root)?;
        self.verify_manifest_hash()?;
        if self.wf.experiment(to).is_none() || from == to {
            return Err("link two different experiments of this workflow".into());
        }
        let e = self.wf.experiment_mut(from).ok_or("no such experiment")?;
        e.links.retain(|l| l.to != to);
        e.links.push(Link {
            to: to.into(),
            label: label.into(),
        });
        self.touch_unlocked()
    }

    // ------------------------------------------------------------------------------------------------------ versions

    pub fn history(&self) -> Vec<Version> {
        if self.history_path().exists() {
            return std::fs::read_to_string(self.history_path())
                .map(|t| versions::parse_history(&t))
                .unwrap_or_default();
        }
        if self.wf.version == 0 {
            return vec![];
        }
        self.wf
            .experiments
            .first()
            .map(|e| {
                vec![Version {
                    n: 1,
                    t: self.wf.created.clone(),
                    kind: VersionKind::Auto,
                    name: None,
                    experiment: e.id.clone(),
                    spec_hash: e.spec_hash.clone(),
                    prev_hash: None,
                    summary: "Created".into(),
                    changes: vec![],
                }]
            })
            .unwrap_or_default()
    }

    fn write_history(&self, v: &[Version]) -> Result<(), String> {
        if v.len() <= 1
            && !self.history_path().exists()
            && v.iter().all(|x| x.kind == VersionKind::Auto)
        {
            return Ok(());
        }
        write_atomic(&self.history_path(), versions::render_history(v).as_bytes())
            .map_err(|e| io_err(&self.history_path(), e))
    }

    fn push_version(
        &mut self,
        eid: &str,
        hash: String,
        prev: Option<String>,
        summary: String,
        changes: Vec<versions::Change>,
        merge: bool,
    ) -> Result<u32, String> {
        let mut h = self.history();
        let now = iso(now_secs());
        if merge {
            if let Some(last) = h.last().cloned() {
                let recent = parse_iso(&last.t).is_some_and(|t| now_secs() - t < MERGE_SECS);
                let has_runs = self.runs(eid).0.iter().any(|r| r.version == last.n);
                if last.kind == VersionKind::Auto
                    && last.experiment == eid
                    && last.prev_hash.is_some()
                    && recent
                    && !has_runs
                {
                    // re-diff against the spec the merged version started from
                    let (prev, changes, summary) = match last
                        .prev_hash
                        .as_deref()
                        .and_then(|p| self.read_frozen(p).ok())
                    {
                        Some(old) => {
                            let ch = versions::diff(
                                &parse_spec(&old)?,
                                &parse_spec(&self.read_frozen(&hash)?)?,
                            );
                            let s = versions::summarize(&ch);
                            (last.prev_hash.clone(), ch, s)
                        }
                        None => (prev, changes, summary),
                    };
                    let n = last.n;
                    *h.last_mut().unwrap() = Version {
                        n,
                        t: now,
                        kind: VersionKind::Auto,
                        name: None,
                        experiment: eid.into(),
                        spec_hash: hash,
                        prev_hash: prev,
                        summary,
                        changes,
                    };
                    self.write_history(&h)?;
                    return Ok(n);
                }
            }
        }
        let n = h.last().map(|v| v.n).unwrap_or(0) + 1;
        h.push(Version {
            n,
            t: now,
            kind: VersionKind::Auto,
            name: None,
            experiment: eid.into(),
            spec_hash: hash,
            prev_hash: prev,
            summary,
            changes,
        });
        self.write_history(&h)?;
        self.wf.version = n;
        Ok(n)
    }

    /// Stores the current spec of `eid` when it differs from the saved one: freezes it, regenerates the card, adds (or merges into) an
    /// automatic version and touches the workflow. Returns the version number, `None` when nothing changed.
    pub fn commit_spec(&mut self, eid: &str, spec_json: &str) -> Result<Option<u32>, String> {
        let new_hash = hash_bytes(spec_json.as_bytes());
        let old_hash = self
            .wf
            .experiment(eid)
            .ok_or_else(|| format!("no experiment {eid}"))?
            .spec_hash
            .clone();
        if new_hash == old_hash {
            return Ok(None);
        }
        let proc_guard = record_run_mutex(&self.root);
        let _proc_lock = proc_guard.lock().unwrap_or_else(|e| e.into_inner());
        let _wf_lock = Self::acquire_lock_for_write(&self.root)?;
        self.verify_manifest_hash()?;

        let new_value = parse_spec(spec_json)?;
        let old_value = self
            .read_frozen(&old_hash)
            .ok()
            .and_then(|x| parse_spec(&x).ok());
        let changes = old_value
            .as_ref()
            .map(|o| versions::diff(o, &new_value))
            .unwrap_or_default();
        let summary = versions::summarize(&changes);
        self.freeze(spec_json)?;
        let e = self.wf.experiment_mut(eid).unwrap();
        e.spec_hash = new_hash.clone();
        e.card = (self.card_of)(&new_value);
        let n = self.push_version(eid, new_hash, Some(old_hash), summary, changes, true)?;
        self.wf.version = self.history().last().map(|v| v.n).unwrap_or(n);
        self.touch_unlocked()?;
        Ok(Some(n))
    }

    /// Gives version `n` a name; named versions are kept as they are.
    pub fn name_version(&mut self, n: u32, name: &str) -> Result<(), String> {
        let proc_guard = record_run_mutex(&self.root);
        let _proc_lock = proc_guard.lock().unwrap_or_else(|e| e.into_inner());
        let _wf_lock = Self::acquire_lock_for_write(&self.root)?;
        self.verify_manifest_hash()?;
        let mut h = self.history();
        let v = h.iter_mut().find(|v| v.n == n).ok_or("no such version")?;
        v.kind = VersionKind::Named;
        v.name = Some(name.trim().to_string()).filter(|s| !s.is_empty());
        self.write_history(&h)?;
        self.touch_unlocked()
    }

    /// The spec text of version `n`.
    pub fn version_spec(&self, n: u32) -> Result<String, String> {
        let h = self.history();
        let v = h.iter().find(|v| v.n == n).ok_or("no such version")?;
        self.read_frozen(&v.spec_hash)
    }

    /// Makes version `n`'s spec the current one of its experiment, as a new version ("Restore this version (adds v13)").
    pub fn restore(&mut self, n: u32) -> Result<(String, String), String> {
        let proc_guard = record_run_mutex(&self.root);
        let _proc_lock = proc_guard.lock().unwrap_or_else(|e| e.into_inner());
        let _wf_lock = Self::acquire_lock_for_write(&self.root)?;
        self.verify_manifest_hash()?;
        let h = self.history();
        let v = h
            .iter()
            .find(|v| v.n == n)
            .ok_or("no such version")?
            .clone();
        let text = self.read_frozen(&v.spec_hash)?;
        let eid = v.experiment.clone();
        let cur = self
            .wf
            .experiment(&eid)
            .ok_or("that experiment is gone")?
            .spec_hash
            .clone();
        if cur != v.spec_hash {
            let (old, new) = (parse_spec(&self.read_frozen(&cur)?)?, parse_spec(&text)?);
            let changes = versions::diff(&old, &new);
            let e = self.wf.experiment_mut(&eid).unwrap();
            e.spec_hash = v.spec_hash.clone();
            e.card = (self.card_of)(&new);
            self.push_version(
                &eid,
                v.spec_hash.clone(),
                Some(cur),
                format!("Restored v{n}"),
                changes,
                false,
            )?;
            self.touch_unlocked()?;
        }
        Ok((eid, text))
    }

    // ------------------------------------------------------------------------------------------------------ runs

    /// Reads all runs in this workflow's single `runs.jsonl` ledger.
    pub fn runs_all(&self) -> (Vec<RunRecord>, usize) {
        runs::read(&self.runs_path())
    }

    pub fn runs(&self, eid: &str) -> (Vec<RunRecord>, usize) {
        let (mut rs, bad) = runs::read(&self.runs_path());
        rs.retain(|r| r.exp == eid || (r.exp.is_empty() && eid == "e1"));
        (rs, bad)
    }

    /// Adds a run to `eid`: freezes the spec it solved, appends the line and refreshes the digest.
    /// Holds `WorkflowLock` across the `loaded_manifest_hash` check, `runs.jsonl` append, and `save()`.
    pub fn record_run(
        &mut self,
        eid: &str,
        mut r: RunRecord,
        spec_json: &str,
    ) -> Result<RunRecord, String> {
        let proc_guard = record_run_mutex(&self.root);
        let _proc_lock = proc_guard.lock().unwrap_or_else(|e| e.into_inner());
        let _wf_lock = Self::acquire_lock_for_write(&self.root)?;
        self.verify_manifest_hash()?;
        if self.wf.experiment(eid).is_none() {
            return Err("no such experiment".into());
        }

        r.spec = self.freeze(spec_json)?;
        if r.exp.is_empty() {
            r.exp = eid.to_string();
        }
        let (existing, _) = self.runs_all();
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
        runs::append(&self.runs_path(), &r)?;
        // one manifest write for the digest and the touch (each write is a temporary file and a rename: 2 to 5 ms on a machine with a scanner)
        self.wf.touched = iso(now_secs());
        self.rebuild_digest_unlocked(eid)?;
        Ok(r)
    }

    pub fn patch_run(&mut self, eid: &str, rid: &str, p: RunPatch) -> Result<(), String> {
        let proc_guard = record_run_mutex(&self.root);
        let _proc_lock = proc_guard.lock().unwrap_or_else(|e| e.into_inner());
        let _wf_lock = Self::acquire_lock_for_write(&self.root)?;
        self.verify_manifest_hash()?;
        if self.wf.experiment(eid).is_none() {
            return Err("no such experiment".into());
        }
        runs::append_patch(&self.runs_path(), rid, p)?;
        self.wf.touched = iso(now_secs());
        self.rebuild_digest_unlocked(eid)
    }

    /// Strips `blobs/<rid>.h5` (keeping `.log`, `.analyses.json`, `specs/`, and `runs.jsonl`) for `rids`,
    /// appending `RunPatch { artifacts: Some(retained) }` under `WorkflowLock`.
    pub fn strip_runs_h5(&mut self, rids: &[String]) -> Result<u64, String> {
        if rids.is_empty() {
            return Ok(0);
        }
        let proc_guard = record_run_mutex(&self.root);
        let _proc_lock = proc_guard.lock().unwrap_or_else(|e| e.into_inner());
        let _wf_lock = Self::acquire_lock_for_write(&self.root)?;
        self.verify_manifest_hash()?;

        let (all_runs, _) = self.runs_all();
        let by_id: HashMap<String, RunRecord> =
            all_runs.into_iter().map(|r| (r.id.clone(), r)).collect();
        let mut freed: u64 = 0;
        let mut touched_exps: HashSet<String> = HashSet::new();

        for rid in rids {
            let mut removed_any = false;
            for p in [
                self.blob_h5(rid),
                self.blobs_dir().join(format!("{rid}.hdf5")),
                self.blobs_dir().join(format!("{rid}.h5.partial")),
                self.blobs_dir().join(format!("{rid}.xdmf")),
            ] {
                if p.is_file() {
                    freed =
                        freed.saturating_add(std::fs::metadata(&p).map(|m| m.len()).unwrap_or(0));
                    std::fs::remove_file(&p).map_err(|e| io_err(&p, e))?;
                    removed_any = true;
                }
            }
            if let Some(rec) = by_id.get(rid) {
                let retained: Vec<crate::runs::Artifact> = rec
                    .artifacts
                    .iter()
                    .filter(|a| {
                        !(a.kind == "result"
                            || a.kind == "fields"
                            || a.path.ends_with(".h5")
                            || a.path.ends_with(".hdf5")
                            || a.path.ends_with(".xdmf"))
                    })
                    .cloned()
                    .collect();
                if removed_any || retained.len() != rec.artifacts.len() {
                    runs::append_patch(
                        &self.runs_path(),
                        rid,
                        RunPatch {
                            artifacts: Some(retained),
                            ..Default::default()
                        },
                    )?;
                    let eid = if rec.exp.is_empty() {
                        "e1".to_string()
                    } else {
                        rec.exp.clone()
                    };
                    touched_exps.insert(eid);
                }
            }
        }
        if !touched_exps.is_empty() {
            self.wf.touched = iso(now_secs());
            for eid in touched_exps {
                if self.wf.experiment(&eid).is_some() {
                    let (rs, _) = self.runs(&eid);
                    let d = runs::digest(&rs);
                    if let Some(exp) = self.wf.experiment_mut(&eid) {
                        exp.runs = d;
                    }
                }
            }
            self.save_unlocked()?;
        }
        Ok(freed)
    }

    fn rebuild_digest_unlocked(&mut self, eid: &str) -> Result<(), String> {
        self.verify_manifest_hash()?;
        let (rs, _) = self.runs(eid);
        let d = runs::digest(&rs);
        self.wf
            .experiment_mut(eid)
            .ok_or("no such experiment")?
            .runs = d;
        self.save_unlocked()
    }

    pub fn rebuild_digest(&mut self, eid: &str) -> Result<(), String> {
        let proc_guard = record_run_mutex(&self.root);
        let _proc_lock = proc_guard.lock().unwrap_or_else(|e| e.into_inner());
        let _wf_lock = Self::acquire_lock_for_write(&self.root)?;
        self.rebuild_digest_unlocked(eid)
    }

    /// True when the digest of any experiment no longer matches `runs.jsonl` (a crash between the append and the manifest write).
    pub fn digest_is_stale(&self) -> bool {
        self.wf
            .experiments
            .iter()
            .any(|e| runs::digest(&self.runs(&e.id).0) != e.runs)
    }

    /// The main metric of an experiment as a series over its ok runs, for the dashboard sparkline: `neff_re` or the first metric.
    pub fn sparkline(&self, eid: &str) -> Vec<f64> {
        let (rs, _) = self.runs(eid);
        let ok: Vec<&RunRecord> = rs
            .iter()
            .filter(|r| r.status == runs::RunStatus::Ok)
            .collect();
        let key = if ok.iter().any(|r| r.metrics.contains_key("neff_re")) {
            Some("neff_re".to_string())
        } else {
            ok.iter().find_map(|r| {
                r.metrics
                    .keys()
                    .find(|k| !matches!(k.as_str(), "dofs" | "n_solutions"))
                    .cloned()
            })
        };
        let Some(key) = key else { return vec![] };
        let mut v: Vec<f64> = ok
            .iter()
            .filter_map(|r| r.metrics.get(&key).copied())
            .collect();
        let skip = v.len().saturating_sub(40);
        v.drain(..skip);
        v
    }

    // ------------------------------------------------------------------------------------------------------ workflow properties

    pub fn set_title(&mut self, t: &str) -> Result<(), String> {
        let proc_guard = record_run_mutex(&self.root);
        let _proc_lock = proc_guard.lock().unwrap_or_else(|e| e.into_inner());
        let _wf_lock = Self::acquire_lock_for_write(&self.root)?;
        self.verify_manifest_hash()?;
        self.wf.title = t.trim().to_string();
        self.touch_unlocked()
    }
    pub fn set_tags(&mut self, tags: Vec<String>) -> Result<(), String> {
        let proc_guard = record_run_mutex(&self.root);
        let _proc_lock = proc_guard.lock().unwrap_or_else(|e| e.into_inner());
        let _wf_lock = Self::acquire_lock_for_write(&self.root)?;
        self.verify_manifest_hash()?;
        self.wf.tags = tags;
        self.touch_unlocked()
    }
    pub fn set_experiment_title(&mut self, eid: &str, t: &str) -> Result<(), String> {
        let proc_guard = record_run_mutex(&self.root);
        let _proc_lock = proc_guard.lock().unwrap_or_else(|e| e.into_inner());
        let _wf_lock = Self::acquire_lock_for_write(&self.root)?;
        self.verify_manifest_hash()?;
        self.wf
            .experiment_mut(eid)
            .ok_or("no such experiment")?
            .title = t.trim().to_string();
        self.touch_unlocked()
    }
    /// Pinning and marking done are bookkeeping: they do not restart the three-day clock.
    pub fn set_pinned(&mut self, p: bool) -> Result<(), String> {
        let proc_guard = record_run_mutex(&self.root);
        let _proc_lock = proc_guard.lock().unwrap_or_else(|e| e.into_inner());
        let _wf_lock = Self::acquire_lock_for_write(&self.root)?;
        self.verify_manifest_hash()?;
        self.wf.pinned = p;
        self.save_unlocked()
    }
    pub fn set_status(&mut self, s: Status) -> Result<(), String> {
        let proc_guard = record_run_mutex(&self.root);
        let _proc_lock = proc_guard.lock().unwrap_or_else(|e| e.into_inner());
        let _wf_lock = Self::acquire_lock_for_write(&self.root)?;
        self.verify_manifest_hash()?;
        self.wf.status = s;
        self.save_unlocked()
    }
    pub fn notes(&self) -> String {
        std::fs::read_to_string(self.notes_path()).unwrap_or_default()
    }
    pub fn set_notes(&mut self, text: &str) -> Result<(), String> {
        let proc_guard = record_run_mutex(&self.root);
        let _proc_lock = proc_guard.lock().unwrap_or_else(|e| e.into_inner());
        let _wf_lock = Self::acquire_lock_for_write(&self.root)?;
        self.verify_manifest_hash()?;
        write_atomic(&self.notes_path(), text.as_bytes())
            .map_err(|e| io_err(&self.notes_path(), e))?;
        self.touch_unlocked()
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
        let d = std::env::temp_dir().join(format!(
            "nyx-store-{tag}-{}-{}",
            std::process::id(),
            short_id()
        ));
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn a_workflow_is_created_edited_run_and_reopened() {
        let ws = tmp("flow");
        let mut d =
            WorkflowDir::create(&ws, "SOI TE modes sweep", "gui", &spec_json(5e-7, 4)).unwrap();
        assert!(d.root.ends_with("workflows/soi-te-modes-sweep"));
        assert!(!d.history_path().exists(), "history.jsonl is lazy on v1");
        assert!(!d.blobs_dir().exists(), "blobs/ is lazy when empty");
        assert!(
            !d.root.join(".gitignore").exists(),
            "no per-workflow .gitignore"
        );
        assert_eq!(d.wf.version, 1);
        assert_eq!(d.history().len(), 1);
        let e1 = d.wf.experiments[0].id.clone();
        assert!(
            d.wf.experiments[0].card.summary.contains("rectangle"),
            "{}",
            d.wf.experiments[0].card.summary
        );

        // an unchanged spec is not a new version; a changed one is, and a quick second change merges into it
        assert_eq!(d.commit_spec(&e1, &spec_json(5e-7, 4)).unwrap(), None);
        assert_eq!(d.commit_spec(&e1, &spec_json(5.5e-7, 4)).unwrap(), Some(2));
        assert_eq!(
            d.commit_spec(&e1, &spec_json(5.5e-7, 6)).unwrap(),
            Some(2),
            "merged"
        );
        let h = d.history();
        assert_eq!(h.len(), 2);
        assert!(
            h[1].changes.iter().any(|c| c.path.ends_with("width"))
                && h[1].changes.iter().any(|c| c.path.ends_with("n_modes")),
            "{:?}",
            h[1].changes
        );

        // a run on v2 stops later edits merging into it
        let rec = RunRecord {
            sec: 0.11,
            params: [("w".to_string(), 5.5e-7)].into(),
            metrics: [("neff_re".to_string(), 2.44)].into(),
            ..Default::default()
        };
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
        let gitignore = std::fs::read_to_string(ws.join(".gitignore")).unwrap();
        assert!(gitignore.contains("workflow.lock"));
        assert_eq!(d.sparkline(&e1), [2.44]);
        let _ = std::fs::remove_dir_all(&ws);
    }

    #[test]
    fn workflow_lock_acquire_conflict_refresh_take_over_and_release() {
        let ws = tmp("lock");
        let mut lock1 = WorkflowLock::acquire(&ws)
            .unwrap()
            .expect("initial acquire succeeds");
        assert!(ws.join("workflow.lock").is_file());
        assert_eq!(lock1.info.pid, std::process::id());

        // Second acquire while first is alive returns Ok(Err(holder))
        let err_info = WorkflowLock::acquire(&ws)
            .unwrap()
            .expect_err("second acquire must conflict");
        assert_eq!(err_info, lock1.info);

        // Refresh updates heartbeat while token matches
        lock1.refresh().unwrap();

        // Take over replaces the lock with a new token; dropping old lock does NOT delete new lock
        let lock2 = WorkflowLock::take_over(&ws).unwrap();
        assert_ne!(lock2.info.token, lock1.info.token);
        assert!(lock1.refresh().is_err(), "old lock lost ownership");
        drop(lock1);
        assert!(
            ws.join("workflow.lock").is_file(),
            "dropping stale handle must not remove taken-over lock"
        );

        // Explicit release removes the lock file and allows re-acquiring
        lock2.release().unwrap();
        assert!(!ws.join("workflow.lock").exists());

        // Same host/boot/uid/pid_ns_inode with dead PID is immediately reclaimed (0s local recovery)
        let local_id = current_host_identity();
        let dead = LockInfo {
            pid: u32::MAX - 1,
            started_at: now_secs() - 100,
            heartbeat: now_secs() - 30,
            token: "deadtoken".into(),
            version: LOCK_INFO_VERSION,
            host_id: local_id.host_id,
            boot_id: local_id.boot_id,
            uid: local_id.uid,
            pid_ns_inode: local_id.pid_ns_inode,
            epoch: 1,
            seq: 0,
        };
        std::fs::write(
            ws.join("workflow.lock"),
            serde_json::to_string(&dead).unwrap(),
        )
        .unwrap();
        let lock3 = WorkflowLock::acquire(&ws)
            .unwrap()
            .expect("stale dead lock should be reclaimed");
        assert_ne!(lock3.info.token, "deadtoken");
        assert_eq!(lock3.info.epoch, 2);
        drop(lock3);
        assert!(
            !ws.join("workflow.lock").exists(),
            "Drop must remove owned lock"
        );

        let _ = std::fs::remove_dir_all(&ws);
    }

    fn set_file_age_secs(path: &Path, age_secs: u64) {
        let target = std::time::SystemTime::now() - Duration::from_secs(age_secs);
        let f = std::fs::OpenOptions::new().write(true).open(path).unwrap();
        f.set_modified(target).unwrap();
    }

    #[test]
    fn workflow_lock_legacy_v0_json_uses_45s_ttl_not_pid_liveness() {
        let ws = tmp("lock-v0-ttl");
        create_private_dir_all(&ws).unwrap();
        let lock_path = ws.join("workflow.lock");

        // Legacy v0 JSON without host_id/boot_id/version/epoch/seq fields must deserialize cleanly
        let legacy_json = format!(
            "{{\"pid\":{},\"started_at\":{},\"heartbeat\":{},\"token\":\"legacyv0\"}}",
            u32::MAX - 1,
            now_secs() - 100,
            now_secs() - 100
        );
        let parsed: LockInfo = serde_json::from_str(&legacy_json).unwrap();
        assert_eq!(parsed.version, 0);
        assert!(parsed.host_id.is_empty());

        std::fs::write(&lock_path, &legacy_json).unwrap();
        // Fresh mtime must NOT trust dead PID on legacy v0 locks (0s PID check forbidden)
        let denied_fresh = WorkflowLock::acquire(&ws).unwrap().unwrap_err();
        assert_eq!(denied_fresh.token, "legacyv0");

        // 30s old is still under 45s remote TTL
        set_file_age_secs(&lock_path, 30);
        assert!(WorkflowLock::acquire(&ws).unwrap().is_err());

        // >= 45s old is reclaimed via MDS probe and cleans up .lock-probe.* / .reclaim.*
        set_file_age_secs(&lock_path, 50);
        let acquired = WorkflowLock::acquire(&ws)
            .unwrap()
            .expect("v0 lock past 45s TTL should reclaim");
        assert_ne!(acquired.info.token, "legacyv0");
        assert_eq!(acquired.info.version, LOCK_INFO_VERSION);
        let leftover_probes: Vec<_> = std::fs::read_dir(&ws)
            .unwrap()
            .filter_map(|e| e.ok())
            .filter(|e| {
                let n = e.file_name().to_string_lossy().into_owned();
                n.starts_with(".lock-probe.") || n.starts_with(".reclaim.")
            })
            .collect();
        assert!(
            leftover_probes.is_empty(),
            "leftover sentinels: {:?}",
            leftover_probes
        );

        let _ = std::fs::remove_dir_all(&ws);
    }

    #[test]
    fn workflow_lock_remote_host_mds_probe_and_seq_refresh() {
        let ws = tmp("lock-remote");
        create_private_dir_all(&ws).unwrap();
        let lock_path = ws.join("workflow.lock");

        // Even with our own live PID, a different host_id / boot_id / uid / pid_ns_inode triggers remote 45s TTL
        let local_id = current_host_identity();
        let mut remote_lock = LockInfo {
            pid: std::process::id(),
            started_at: now_secs(),
            heartbeat: now_secs(),
            token: "remotetok".into(),
            version: LOCK_INFO_VERSION,
            host_id: format!("{}-other-node", local_id.host_id),
            boot_id: local_id.boot_id.clone(),
            uid: local_id.uid,
            pid_ns_inode: local_id.pid_ns_inode,
            epoch: 3,
            seq: 7,
        };
        std::fs::write(&lock_path, serde_json::to_string(&remote_lock).unwrap()).unwrap();

        set_file_age_secs(&lock_path, 20);
        assert!(
            WorkflowLock::acquire(&ws).unwrap().is_err(),
            "20s < 45s remote TTL"
        );

        // If seq incremented while probe checks disk, mds_lock_probe_stale must return false
        set_file_age_secs(&lock_path, 50);
        let stale_if_seq_changed =
            mds_lock_probe_stale(&ws, &lock_path, "testprobe", Duration::from_secs(45), |p| {
                remote_lock.seq += 1;
                std::fs::write(p, serde_json::to_string(&remote_lock).unwrap()).unwrap();
                let cur: LockInfo = serde_json::from_slice(&std::fs::read(p).unwrap()).unwrap();
                Ok(cur.token == "remotetok" && cur.seq == 7)
            })
            .unwrap();
        assert!(
            !stale_if_seq_changed,
            "changed seq must abort stale classification"
        );

        // Unchanged seq past 45s TTL IS reclaimed and increments epoch
        set_file_age_secs(&lock_path, 50);
        let mut reclaimed = WorkflowLock::acquire(&ws)
            .unwrap()
            .expect("remote past 45s TTL should reclaim");
        assert_eq!(reclaimed.info.epoch, 4);
        assert_eq!(reclaimed.info.seq, 0);
        reclaimed.refresh().unwrap();
        assert_eq!(reclaimed.info.seq, 1);

        let _ = std::fs::remove_dir_all(&ws);
    }

    #[test]
    fn workflow_lock_reclaim_contention_and_orphan_expiry() {
        let ws = tmp("lock-reclaim");
        create_private_dir_all(&ws).unwrap();
        let lock_path = ws.join("workflow.lock");
        let victim = LockInfo {
            pid: u32::MAX - 1,
            started_at: now_secs() - 120,
            heartbeat: now_secs() - 120,
            token: "victimtok".into(),
            version: LOCK_INFO_VERSION,
            host_id: "remote-a".into(),
            boot_id: "boot-a".into(),
            uid: 1000,
            pid_ns_inode: 0,
            epoch: 2,
            seq: 4,
        };
        std::fs::write(&lock_path, serde_json::to_string(&victim).unwrap()).unwrap();

        // Contending fresh .reclaim.<victim_token> causes clean Ok(None) abort without replacement
        let sentinel = ws.join(".reclaim.victimtok");
        std::fs::write(&sentinel, b"").unwrap();
        let contended = try_claim_victim_reclaim::<usize, _, _>(
            &ws,
            &lock_path,
            "victimtok",
            "prober",
            |_| Ok(true),
            |_| panic!("must not replace while another node holds fresh reclaim sentinel"),
        )
        .unwrap();
        assert!(contended.is_none());

        // When reclaim sentinel is orphaned (>= 30s) but victim seq/token changed, confirm_victim aborts cleanly
        set_file_age_secs(&sentinel, 35);
        let seq_changed = try_claim_victim_reclaim::<usize, _, _>(
            &ws,
            &lock_path,
            "victimtok",
            "prober",
            |_| Ok(false),
            |_| panic!("must not replace when victim token/seq already changed"),
        )
        .unwrap();
        assert!(seq_changed.is_none());
        assert!(
            !sentinel.exists(),
            "orphan reclaim sentinel should be cleaned up"
        );

        // Orphaned sentinel + matching victim token/seq proceeds to replace cleanly
        std::fs::write(&sentinel, b"").unwrap();
        set_file_age_secs(&sentinel, 35);
        let won = try_claim_victim_reclaim(
            &ws,
            &lock_path,
            "victimtok",
            "prober",
            |_| Ok(true),
            |_| Ok(42usize),
        )
        .unwrap();
        assert_eq!(won, Some(42));
        assert!(!sentinel.exists());

        let _ = std::fs::remove_dir_all(&ws);
    }

    #[test]
    fn record_run_holds_lock_and_verifies_manifest_hash_before_runs_append() {
        let ws = tmp("record-run-lock");
        let mut d1 = WorkflowDir::create(&ws, "LockedRun", "gui", &spec_json(5e-7, 4)).unwrap();
        let eid = d1.wf.experiments[0].id.clone();
        let mut d2 = WorkflowDir::open(&d1.root).unwrap();

        // d1 updates workflow manifest (changing loaded_manifest_hash)
        d1.set_title("UpdatedTitle").unwrap();
        assert!(!d2.runs_path().exists());

        // d2 has stale loaded_manifest_hash: record_run must fail BEFORE appending to runs.jsonl
        let err = d2
            .record_run(&eid, RunRecord::default(), &spec_json(5e-7, 4))
            .unwrap_err();
        assert!(err.contains("modified on disk"), "{err}");
        assert!(
            !d2.runs_path().exists(),
            "stale record_run must not append orphan line to runs.jsonl"
        );

        // Caller holding WorkflowLock in-process can record_run smoothly without deadlocking
        let held = WorkflowLock::acquire(&d1.root)
            .unwrap()
            .expect("acquire workflow lock");
        let recorded = d1
            .record_run(&eid, RunRecord::default(), &spec_json(5e-7, 4))
            .unwrap();
        assert!(
            recorded.id.starts_with("r0001_"),
            "unexpected id {}",
            recorded.id
        );
        assert!(
            d1.root.join("workflow.lock").exists(),
            "caller's WorkflowLock remains held after record_run"
        );
        drop(held);

        // External fresh holder blocks record_run cleanly without modifying runs.jsonl
        let ext_lock_path = d1.root.join("workflow.lock");
        let local_id = current_host_identity();
        let ext = LockInfo {
            pid: std::process::id(),
            started_at: now_secs(),
            heartbeat: now_secs(),
            token: "externalholder".into(),
            version: LOCK_INFO_VERSION,
            host_id: format!("{}-remote", local_id.host_id),
            boot_id: local_id.boot_id,
            uid: local_id.uid,
            pid_ns_inode: local_id.pid_ns_inode,
            epoch: 1,
            seq: 0,
        };
        std::fs::write(&ext_lock_path, serde_json::to_string(&ext).unwrap()).unwrap();
        let ext_err = d1
            .record_run(&eid, RunRecord::default(), &spec_json(5e-7, 4))
            .unwrap_err();
        assert!(ext_err.contains("locked"), "{ext_err}");
        assert_eq!(d1.runs(&eid).0.len(), 1);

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
        Card {
            summary: format!("engine card: {}", v["title"].as_str().unwrap_or("")),
            ..Default::default()
        }
    }

    #[test]
    fn json_specs_and_a_card_function_of_the_caller_work_without_the_old_project_shape() {
        let ws = tmp("json");
        let spec =
            |t: &str| serde_json::json!({ "title": t, "out": r"C:\Users\me\r.h5" }).to_string();
        let mut d =
            WorkflowDir::create_with(&ws, None, "json", "ai", &spec("a"), json_card).unwrap();
        let e = d.wf.experiments[0].id.clone();
        assert_eq!(d.wf.experiments[0].card.summary, "engine card: a");
        assert_eq!(d.commit_spec(&e, &spec("b")).unwrap(), Some(2));
        assert_eq!(d.wf.experiments[0].card.summary, "engine card: b");
        assert!(
            d.history()[1]
                .changes
                .iter()
                .any(|c| c.path.ends_with("title")),
            "{:?}",
            d.history()[1].changes
        );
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
        let text = std::fs::read_to_string(d.manifest_path())
            .unwrap()
            .replace(&format!("\"nyx\": {FORMAT}"), "\"nyx\": 99");
        std::fs::write(d.manifest_path(), text).unwrap();
        assert!(WorkflowDir::open(&d.root)
            .unwrap_err()
            .contains("newer nyx"));
        let _ = std::fs::remove_dir_all(&ws);
    }

    #[test]
    fn workflow_lock_uses_128_bit_csprng_token() {
        let ws = tmp("lock-tok");
        let lock = WorkflowLock::acquire(&ws).unwrap().expect("acquire lock");
        assert_eq!(lock.info.token.len(), 32);
        assert!(lock
            .info
            .token
            .bytes()
            .all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f')));
        lock.release().unwrap();
        let _ = std::fs::remove_dir_all(&ws);
    }

    #[test]
    fn rapid_500_creates_and_collision_retry_never_collide() {
        let ws = tmp("rapid-500");
        let spec = spec_json(5e-7, 4);

        // 1. Forced id collision retries cleanly onto a fresh unique workflow folder instead of tripping CAS
        let first = WorkflowDir::create_as(&ws, Some("fixedid01"), "Sweep", "cli", &spec).unwrap();
        let second = WorkflowDir::create_as(&ws, Some("fixedid01"), "Sweep", "cli", &spec).unwrap();
        assert_eq!(first.wf.id, "fixedid01");
        assert_ne!(second.wf.id, "fixedid01");
        assert_ne!(first.root, second.root);
        assert!(first.root.ends_with("workflows/sweep"));
        assert!(second.root.ends_with("workflows/sweep-2"));

        // 2. Rapid parallel + tight-loop creates in the same workspace never collide
        let per_thread: usize = if cfg!(miri) { 4 } else { 125 };
        let mut handles = Vec::new();
        for _ in 0..4 {
            let ws_cl = ws.clone();
            let spec_cl = spec.clone();
            handles.push(std::thread::spawn(move || {
                let mut ids = Vec::with_capacity(per_thread);
                for _ in 0..per_thread {
                    let d = WorkflowDir::create(&ws_cl, "Sweep", "cli", &spec_cl)
                        .expect("rapid create");
                    ids.push(d.wf.id);
                }
                ids
            }));
        }
        let expected_total = 4 * per_thread + 2;
        let mut all_ids = std::collections::HashSet::with_capacity(expected_total);
        all_ids.insert(first.wf.id);
        all_ids.insert(second.wf.id);
        for h in handles {
            for id in h.join().unwrap() {
                assert!(
                    all_ids.insert(id),
                    "duplicate workflow id generated during rapid creates"
                );
            }
        }
        assert_eq!(all_ids.len(), expected_total);
        let _ = std::fs::remove_dir_all(&ws);
    }

    #[cfg(unix)]
    #[test]
    fn workflow_dir_and_lock_use_private_and_setgid_modes() {
        use std::os::unix::fs::PermissionsExt;
        let _lock = crate::util::tests::perm_env_lock();
        let _env = crate::util::tests::EnvVarGuard::set("NYX_SHARED_GROUP", None);

        let base = std::env::temp_dir().join(format!("nyx-store-flow-modes-{}", random_token()));
        create_private_dir_all(&base).unwrap();

        let personal_ws = base.join("personal");
        let wf = WorkflowDir::create(&personal_ws, "Modes", "gui", &spec_json(5e-7, 4)).unwrap();
        let lock = WorkflowLock::acquire(&wf.root)
            .unwrap()
            .expect("acquire lock");
        assert_eq!(
            std::fs::metadata(&personal_ws)
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o700
        );
        assert_eq!(
            std::fs::metadata(&wf.root).unwrap().permissions().mode() & 0o7777,
            0o700
        );
        assert_eq!(
            std::fs::metadata(wf.manifest_path())
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o600
        );
        assert_eq!(
            std::fs::metadata(wf.root.join("workflow.lock"))
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o600
        );
        lock.release().unwrap();

        let shared_ws = base.join("shared");
        std::fs::create_dir(&shared_ws).unwrap();
        std::fs::set_permissions(&shared_ws, std::fs::Permissions::from_mode(0o2770)).unwrap();
        let swf =
            WorkflowDir::create(&shared_ws, "Shared Modes", "gui", &spec_json(5e-7, 4)).unwrap();
        let slock = WorkflowLock::acquire(&swf.root)
            .unwrap()
            .expect("acquire shared lock");
        assert_eq!(
            std::fs::metadata(&swf.root).unwrap().permissions().mode() & 0o7777,
            0o2770
        );
        assert_eq!(
            std::fs::metadata(swf.manifest_path())
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o660
        );
        assert_eq!(
            std::fs::metadata(swf.root.join("workflow.lock"))
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o660
        );
        slock.release().unwrap();

        let _ = std::fs::remove_dir_all(&base);
    }
}
