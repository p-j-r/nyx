// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The queue in the workspace folder (productivity plan Q3, ADR 95): the one queue that the window, the MCP server and the command line share, and
//! the queue worker that runs it. A front-end that has a workspace writes a solve as an *item* in `<workspace>/queue/items/<id>/` and watches it;
//! a program started with `--worker <workspace>` (the *queue worker*, a process of its own that outlives the window) runs the items one at a time,
//! each in a solver child exactly as `worker.rs` runs one (ADR 86), and writes what happens into the item. Closing a front-end leaves its items
//! running; killing a solver child fails its item and nothing else; a queue worker that died is replaced by the next front-end that needs one, and
//! the item it was running is found `failed`.
//!
//! **Who writes what** (so no file has two writers and nothing needs a lock but the queue worker's lease):
//! * a front-end writes an item once, as a whole folder renamed into place (`request.json`, `project.nyx.json`, `job.json`), and afterwards only
//!   *markers*: an empty file `cancel`, an empty file `hold` (removed to release), a file `priority` holding 1, 2 or 3;
//! * the queue worker writes `state.json` (queued items have none), `order.json` (the ids in the order they will start), the lease and the
//!   results (`results.h5`, `stderr.txt`) of an item; it also appends to `solve_history.jsonl`, so the estimates are learned whoever was watching.
//!
//! **The lease** is `queue/runner.lock`: created with `create_new` by the queue worker that takes the queue, kept alive by touching its modification
//! time every second. A lease not touched for `lease_dead()` (six seconds by default, configurable via `NYX_QUEUE_LEASE_DEAD_SECS`) is dead
//! (a process id alone is not trusted: Windows reuses them). Two programs that find a dead lease both try to take it; only one `create_new`
//! succeeds, and each re-reads the file to see whose token it holds.
//!
//! Order, ageing and owners are the job runner's rules (ADR 87): priority first, lowered one level for each minute waited, then owners in turn,
//! then submission order. The order never changes a number (ADR 11): an item is a frozen project and nothing carries from one to the next.

use crate::estimate::{Estimate, History, MemoryProbe};
use nyx_physics::Error;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

const WINDOWS_RESERVED_NAMES: &[&str] = &[
    "con", "prn", "aux", "nul", "com1", "com2", "com3", "com4", "com5", "com6", "com7", "com8", "com9", "lpt1", "lpt2",
    "lpt3", "lpt4", "lpt5", "lpt6", "lpt7", "lpt8", "lpt9",
];

/// Validates a shared queue item identifier (`1..=64` ASCII `[A-Za-z0-9_-]`, no Windows reserved device names).
pub fn validate_id(id: &str) -> Result<&str, String> {
    if id.is_empty() || id.len() > 64 || !id.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-') {
        return Err(
            "a shared queue id must be 1..=64 ASCII characters [A-Za-z0-9_-]+ (no path separators, '.', or '..')"
                .into(),
        );
    }
    if WINDOWS_RESERVED_NAMES.contains(&id.to_ascii_lowercase().as_str()) {
        return Err(format!("'{id}' is a reserved Windows device name and cannot be used as a shared queue id"));
    }
    Ok(id)
}

fn not_symlink(path: &Path) -> bool {
    match std::fs::symlink_metadata(path) {
        Ok(meta) => !crate::path_guard::is_reparse_or_symlink(&meta),
        Err(e) => e.kind() == std::io::ErrorKind::NotFound,
    }
}

/// The folder the window and the MCP server share by default: `NYX_WORKSPACE`, else configured user `config.json`, else the person's `Documents/nyx`.
pub fn default_workspace() -> PathBuf {
    nyx_store::workspace::resolve_workspace_root()
}

/// Default local timeout after which an untouched lease belongs to a queue worker that is gone (`15s`).
pub const LEASE_DEAD: Duration = Duration::from_secs(15);
/// Default remote timeout after which an untouched lease from another host is considered dead (`30s`).
pub const REMOTE_LEASE_DEAD: Duration = Duration::from_secs(30);
const MIN_LEASE_DEAD_SECS: f64 = 1.0;
const MAX_LEASE_DEAD_SECS: f64 = 86_400.0;
const LEASE_BEAT_INTERVAL: Duration = Duration::from_secs(5);
const RECLAIM_ORPHAN_EXPIRY: Duration = Duration::from_secs(30);

fn env_lease_dead_override() -> Option<Duration> {
    std::env::var("NYX_QUEUE_LEASE_DEAD_SECS")
        .ok()
        .and_then(|s| s.trim().parse::<f64>().ok())
        .filter(|secs| secs.is_finite() && *secs > 0.0)
        .map(|secs| Duration::from_secs_f64(secs.clamp(MIN_LEASE_DEAD_SECS, MAX_LEASE_DEAD_SECS)))
}

/// Local timeout after which an untouched queue worker lease (`runner.lock`) is considered dead.
///
/// Configured via `NYX_QUEUE_LEASE_DEAD_SECS` (positive finite seconds, clamped to
/// `[1.0, 86400.0]`); defaults to [`LEASE_DEAD`] (`15 s`) when unset or invalid.
pub fn lease_dead() -> Duration {
    env_lease_dead_override().unwrap_or(LEASE_DEAD)
}

/// Remote timeout after which a lease from a non-matching host is considered dead.
///
/// Defaults to [`REMOTE_LEASE_DEAD`] (`30 s`), honoring `NYX_QUEUE_LEASE_DEAD_SECS` when explicitly set.
pub fn remote_lease_dead() -> Duration {
    env_lease_dead_override().unwrap_or(REMOTE_LEASE_DEAD)
}

fn beat_interval(ttl: Duration) -> Duration {
    LEASE_BEAT_INTERVAL.min(ttl / 3).max(Duration::from_millis(100))
}

/// Persistent lease payload written to `queue/runner.lock`.
///
/// Legacy `version == 0` leases (missing `host_id`) fall back strictly to TTL rather than local PID probing.
#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct RunnerLease {
    #[serde(default)]
    pub version: u32,
    #[serde(default)]
    pub pid: u32,
    #[serde(default)]
    pub token: String,
    #[serde(default)]
    pub started_ms: u64,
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

#[derive(Clone, Debug, PartialEq, Eq)]
struct HostIdentity {
    host_id: String,
    boot_id: String,
    uid: u32,
    pid_ns_inode: u64,
}

impl RunnerLease {
    fn is_local_identity(&self, cur: &HostIdentity) -> bool {
        self.version >= 1
            && !self.host_id.is_empty()
            && self.host_id == cur.host_id
            && self.boot_id == cur.boot_id
            && self.uid == cur.uid
            && self.pid_ns_inode == cur.pid_ns_inode
    }
}

impl HostIdentity {
    fn current() -> Self {
        Self {
            host_id: current_host_id(),
            boot_id: current_boot_id(),
            uid: current_uid(),
            pid_ns_inode: current_pid_ns_inode(),
        }
    }
}

fn current_host_id() -> String {
    #[cfg(windows)]
    {
        #[link(name = "kernel32")]
        extern "system" {
            fn GetComputerNameExW(name_type: u32, buffer: *mut u16, size: *mut u32) -> i32;
        }
        const COMPUTER_NAME_DNS_HOSTNAME: u32 = 1;
        let mut size = 0u32;
        // SAFETY: queries required buffer size in UTF-16 code units.
        unsafe {
            let _ = GetComputerNameExW(COMPUTER_NAME_DNS_HOSTNAME, std::ptr::null_mut(), &mut size);
        }
        if size > 1 && size <= 1024 {
            let mut buf = vec![0u16; size as usize];
            let mut len = size;
            // SAFETY: `buf` is valid for `len` UTF-16 elements.
            let ok = unsafe { GetComputerNameExW(COMPUTER_NAME_DNS_HOSTNAME, buf.as_mut_ptr(), &mut len) };
            if ok != 0 && len > 0 {
                let name = String::from_utf16_lossy(&buf[..len as usize]);
                let trimmed = name.trim();
                if !trimmed.is_empty() {
                    return trimmed.to_string();
                }
            }
        }
        std::env::var("COMPUTERNAME")
            .ok()
            .map(|s| s.trim().to_string())
            .filter(|s| !s.is_empty())
            .unwrap_or_else(|| "windows-host".into())
    }
    #[cfg(not(windows))]
    {
        if let Ok(mid) = std::fs::read_to_string("/etc/machine-id") {
            let t = mid.trim();
            if !t.is_empty() {
                return t.to_string();
            }
        }
        extern "C" {
            fn gethostname(name: *mut u8, len: usize) -> i32;
        }
        let mut buf = [0u8; 256];
        // SAFETY: `buf` is a writable 256-byte buffer.
        if unsafe { gethostname(buf.as_mut_ptr(), buf.len()) } == 0 {
            let end = buf.iter().position(|&b| b == 0).unwrap_or(buf.len());
            if let Ok(name) = std::str::from_utf8(&buf[..end]) {
                let t = name.trim();
                if !t.is_empty() {
                    return t.to_string();
                }
            }
        }
        std::env::var("HOSTNAME")
            .ok()
            .map(|s| s.trim().to_string())
            .filter(|s| !s.is_empty())
            .unwrap_or_else(|| "unix-host".into())
    }
}

fn current_boot_id() -> String {
    #[cfg(windows)]
    {
        use std::ffi::c_void;
        type NtQuerySystemInformationFn = unsafe extern "system" fn(u32, *mut c_void, u32, *mut u32) -> i32;
        #[link(name = "kernel32")]
        extern "system" {
            fn GetModuleHandleW(name: *const u16) -> *mut c_void;
            fn GetProcAddress(module: *mut c_void, name: *const u8) -> *const c_void;
        }
        const SYSTEM_TIME_OF_DAY_INFORMATION: u32 = 3;
        let mod_name: Vec<u16> = "ntdll.dll\0".encode_utf16().collect();
        // SAFETY: looks up `NtQuerySystemInformation` in `ntdll.dll` and queries 48-byte `SYSTEM_TIMEOFDAY_INFORMATION`.
        unsafe {
            let hmod = GetModuleHandleW(mod_name.as_ptr());
            if !hmod.is_null() {
                let fp = GetProcAddress(hmod, c"NtQuerySystemInformation".as_ptr().cast());
                if !fp.is_null() {
                    let func: NtQuerySystemInformationFn = std::mem::transmute(fp);
                    let mut info = [0i64; 6];
                    let mut ret_len = 0u32;
                    let status = func(
                        SYSTEM_TIME_OF_DAY_INFORMATION,
                        info.as_mut_ptr().cast(),
                        std::mem::size_of_val(&info) as u32,
                        &mut ret_len,
                    );
                    if status == 0 && info[0] != 0 {
                        return format!("{:016x}", info[0]);
                    }
                }
            }
        }
        String::new()
    }
    #[cfg(target_os = "linux")]
    {
        std::fs::read_to_string("/proc/sys/kernel/random/boot_id").map(|s| s.trim().to_string()).unwrap_or_default()
    }
    #[cfg(all(unix, not(target_os = "linux")))]
    {
        String::new()
    }
}

fn current_uid() -> u32 {
    #[cfg(unix)]
    {
        crate::path_guard::current_euid()
    }
    #[cfg(windows)]
    {
        use std::ffi::c_void;
        const TOKEN_QUERY: u32 = 0x0008;
        const TOKEN_USER: u32 = 1;
        #[link(name = "kernel32")]
        extern "system" {
            fn GetCurrentProcess() -> *mut c_void;
            fn CloseHandle(h: *mut c_void) -> i32;
        }
        #[link(name = "advapi32")]
        extern "system" {
            fn OpenProcessToken(process: *mut c_void, access: u32, token: *mut *mut c_void) -> i32;
            fn GetTokenInformation(
                token: *mut c_void,
                info_class: u32,
                info: *mut c_void,
                len: u32,
                ret_len: *mut u32,
            ) -> i32;
            fn GetLengthSid(sid: *const c_void) -> u32;
        }
        // SAFETY: queries current process token SID into a dynamically sized buffer and frees the token handle.
        unsafe {
            let mut token: *mut c_void = std::ptr::null_mut();
            if OpenProcessToken(GetCurrentProcess(), TOKEN_QUERY, &mut token) == 0 || token.is_null() {
                return 0;
            }
            let mut needed = 0u32;
            let _ = GetTokenInformation(token, TOKEN_USER, std::ptr::null_mut(), 0, &mut needed);
            let mut uid = 0u32;
            if needed >= std::mem::size_of::<*const c_void>() as u32 {
                let mut buf = vec![0u8; needed as usize];
                if GetTokenInformation(token, TOKEN_USER, buf.as_mut_ptr().cast(), needed, &mut needed) != 0 {
                    let sid_ptr = *(buf.as_ptr().cast::<*const c_void>());
                    if !sid_ptr.is_null() {
                        let sid_len = GetLengthSid(sid_ptr) as usize;
                        if sid_len > 0 && sid_len <= 256 {
                            let sid_bytes = std::slice::from_raw_parts(sid_ptr.cast::<u8>(), sid_len);
                            let mut h: u32 = 2_166_136_261;
                            for &b in sid_bytes {
                                h ^= u32::from(b);
                                h = h.wrapping_mul(16_777_619);
                            }
                            uid = h;
                        }
                    }
                }
            }
            CloseHandle(token);
            uid
        }
    }
}

fn current_pid_ns_inode() -> u64 {
    #[cfg(target_os = "linux")]
    {
        use std::os::unix::fs::MetadataExt;
        std::fs::metadata("/proc/self/ns/pid").map(|m| m.ino()).unwrap_or(0)
    }
    #[cfg(not(target_os = "linux"))]
    {
        0
    }
}

fn is_pid_alive(pid: u32) -> bool {
    if pid == 0 {
        return false;
    }
    #[cfg(windows)]
    {
        use std::ffi::c_void;
        const PROCESS_QUERY_LIMITED_INFORMATION: u32 = 0x1000;
        const ERROR_ACCESS_DENIED: u32 = 5;
        const STILL_ACTIVE: u32 = 259;
        #[link(name = "kernel32")]
        extern "system" {
            fn OpenProcess(desired_access: u32, inherit_handle: i32, process_id: u32) -> *mut c_void;
            fn GetExitCodeProcess(process: *mut c_void, exit_code: *mut u32) -> i32;
            fn GetLastError() -> u32;
            fn CloseHandle(handle: *mut c_void) -> i32;
        }
        // SAFETY: opens process handle for status query, checks exit code, and closes it immediately.
        unsafe {
            let handle = OpenProcess(PROCESS_QUERY_LIMITED_INFORMATION, 0, pid);
            if handle.is_null() {
                return GetLastError() == ERROR_ACCESS_DENIED;
            }
            let mut exit_code = 0u32;
            let ok = GetExitCodeProcess(handle, &mut exit_code);
            CloseHandle(handle);
            ok != 0 && exit_code == STILL_ACTIVE
        }
    }
    #[cfg(target_os = "linux")]
    {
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
        matches!(std::io::Error::last_os_error().raw_os_error(), Some(1)) // EPERM
    }
    #[cfg(all(unix, not(target_os = "linux")))]
    {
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
        matches!(std::io::Error::last_os_error().raw_os_error(), Some(1)) // EPERM
    }
}
/// A finished item nobody collected is removed after this long.
pub const KEEP_FINISHED: Duration = Duration::from_secs(24 * 3600);

fn now_ms() -> u64 {
    SystemTime::now().duration_since(UNIX_EPOCH).map(|d| d.as_millis() as u64).unwrap_or(0)
}

fn default_true() -> bool {
    true
}

/// What was asked, written once by the front-end.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Request {
    pub id: String,
    /// `gui`, `ai` or `cli`
    pub owner: String,
    /// Optional sub-session identifier (e.g. MCP session name) for SEC-08 tenant scoping within a shared queue.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub session: Option<String>,
    /// 1 a person's request now, 2 an agent's, 3 sweeps and batches
    pub priority: u8,
    pub label: String,
    pub targets: Vec<String>,
    /// the hash of the project the request froze
    pub stamp: String,
    pub submitted_ms: u64,
    /// start even when the memory estimate says the machine cannot hold it
    pub force: bool,
    /// the estimate the front-end made once its mesh was known (the queue worker admits by it)
    pub estimate: Option<Estimate>,
    /// the process that submitted it, for the list ("from window, pid 1234"); not trusted for anything
    pub from_pid: u32,
    #[serde(default = "default_true")]
    pub save_fields: bool,
    #[serde(default)]
    pub post_analyses: Vec<Value>,
    #[serde(default)]
    pub memory_wait_timeout_s: Option<f64>,
}

/// What a front-end puts in an item besides the frozen project.
#[derive(Clone, Debug)]
pub(crate) struct NewItem {
    pub owner: String,
    pub session: Option<String>,
    pub priority: u8,
    pub label: String,
    pub stamp: String,
    pub hold: bool,
    pub force: bool,
    pub estimate: Option<Estimate>,
    pub save_fields: bool,
    pub post_analyses: Vec<Value>,
    pub memory_wait_timeout_s: Option<f64>,
}

/// What the queue worker says of an item. An item with no `state.json` is queued.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct State {
    /// `running`, `done`, `failed` or `cancelled`
    pub state: String,
    pub stage: String,
    pub stage_seconds: f64,
    pub fraction: Option<f64>,
    pub log: Vec<String>,
    /// `{code, message}` of a failure
    pub error: Option<Value>,
    pub has_results: bool,
    pub peak_working_set: Option<u64>,
    pub peak_commit: Option<u64>,
    pub started_ms: Option<u64>,
    pub ended_ms: Option<u64>,
    /// the solver child, so a person can see which process it is
    pub child_pid: Option<u32>,
    pub runner_pid: u32,
}

impl State {
    pub fn is_finished(&self) -> bool {
        matches!(self.state.as_str(), "done" | "failed" | "cancelled")
    }
}

/// An item as a front-end sees it: the request, the worker's state and the markers.
#[derive(Clone, Debug)]
pub struct Item {
    pub request: Request,
    pub state: Option<State>,
    pub held: bool,
    pub cancel_requested: bool,
    /// the priority marker, when one was written
    pub priority: u8,
    /// the place in the order of starting (1 is next), for a queued item the queue worker has ranked
    pub position: Option<usize>,
}

impl Item {
    /// `queued`, `held`, `running`, `done`, `failed` or `cancelled`
    pub fn state_name(&self) -> &str {
        match &self.state {
            Some(s) => &s.state,
            None if self.cancel_requested => "cancelled",
            None if self.held => "held",
            None => "queued",
        }
    }

    pub fn is_open(&self) -> bool {
        !matches!(self.state_name(), "done" | "failed" | "cancelled")
    }

    /// The entry the queue commands show.
    pub fn to_json(&self, workspace_queue: &SharedQueue) -> Value {
        let r = &self.request;
        let mut v = json!({
            "shared_id": r.id, "shared": true, "label": r.label, "owner": r.owner, "kind": "solve", "targets": r.targets,
            "priority": self.priority, "state": self.state_name(), "held": self.held,
            "cancel_requested": self.cancel_requested && self.is_open(),
            "submitted_ms": r.submitted_ms, "from_pid": r.from_pid, "stamp": r.stamp,
        });
        if let Some(sess) = &r.session {
            v["session"] = json!(sess);
        }
        if let Some(p) = self.position {
            v["position"] = json!(p);
        }
        if let Some(e) = &r.estimate {
            v["estimate"] = json!(e);
        }
        if let Some(s) = &self.state {
            v["stage"] = json!(s.stage);
            v["stage_seconds"] = json!(s.stage_seconds);
            v["fraction"] = json!(s.fraction);
            v["error"] = json!(s.error);
            v["has_results"] = json!(s.has_results);
            v["child_pid"] = json!(s.child_pid);
            v["peak_working_set"] = json!(s.peak_working_set);
        }
        v["results"] = json!(workspace_queue.item_dir(&r.id).join("results.h5").to_string_lossy());
        v
    }
}

// ------------------------------------------------------------------------------------------------------------------ files

/// Writes `bytes` so that a reader sees the old file or the new one, never half of one: an exclusive randomized temporary file
/// (`create_new(true)` with `unix_mode` on Unix) renamed over the name. On Windows the rename fails while another process has the file open,
/// so it is tried again for a moment.
fn write_atomic(path: &Path, bytes: &[u8], unix_mode: u32) -> std::io::Result<()> {
    use std::io::Write;
    static N: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
    if !not_symlink(path) {
        return Err(std::io::Error::new(
            std::io::ErrorKind::PermissionDenied,
            format!("refusing to write through symbolic link {}", path.display()),
        ));
    }
    let dir = path.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or_else(|| Path::new("."));
    let base_name = path.file_name().and_then(|n| n.to_str()).unwrap_or("queue");
    let pid = std::process::id();
    let (tmp, mut file) = (|| -> std::io::Result<(PathBuf, std::fs::File)> {
        for _ in 0..32 {
            let seq = N.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
            let tok = crate::path_guard::random_hex_token(8);
            let cand = dir.join(format!(".{base_name}.tmp.{pid}.{seq}.{tok}"));
            match crate::path_guard::create_private_file_with_mode(&cand, unix_mode) {
                Ok(f) => return Ok((cand, f)),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e),
            }
        }
        Err(std::io::Error::new(std::io::ErrorKind::AlreadyExists, "could not allocate unique queue temp file"))
    })()?;
    let mut guard = crate::path_guard::TempFileGuard::new(tmp);
    file.write_all(bytes)?;
    file.flush()?;
    drop(file);
    let mut last = None;
    for _ in 0..50 {
        match std::fs::rename(guard.path(), path) {
            Ok(()) => {
                guard.disarm();
                return Ok(());
            }
            Err(e) => {
                last = Some(e);
                std::thread::sleep(Duration::from_millis(10));
            }
        }
    }
    Err(last.unwrap_or_else(|| std::io::Error::other("rename failed")))
}

fn ensure_queue_dir(dir: &Path, dir_mode: u32, shared_group: bool) -> std::io::Result<()> {
    let mut builder = std::fs::DirBuilder::new();
    builder.recursive(false);
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        builder.mode(dir_mode);
    }
    #[cfg(not(unix))]
    let _ = (dir_mode, shared_group);

    match builder.create(dir) {
        Ok(()) => {
            let meta = std::fs::symlink_metadata(dir)?;
            if crate::path_guard::is_reparse_or_symlink(&meta) || !meta.is_dir() {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::PermissionDenied,
                    format!("{} is not a regular directory", dir.display()),
                ));
            }
            #[cfg(unix)]
            {
                use std::os::unix::fs::{MetadataExt, PermissionsExt};
                if meta.uid() != crate::path_guard::current_euid() {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::PermissionDenied,
                        format!("{} is owned by another user", dir.display()),
                    ));
                }
                if (meta.mode() & 0o7777) != dir_mode {
                    std::fs::set_permissions(dir, std::fs::Permissions::from_mode(dir_mode))?;
                }
            }
            Ok(())
        }
        Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
            let meta = std::fs::symlink_metadata(dir)?;
            if crate::path_guard::is_reparse_or_symlink(&meta) || !meta.is_dir() {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::PermissionDenied,
                    format!("refusing link or non-directory at {}", dir.display()),
                ));
            }
            #[cfg(unix)]
            {
                use std::os::unix::fs::{MetadataExt, PermissionsExt};
                if meta.uid() == crate::path_guard::current_euid() {
                    if (meta.mode() & 0o7777) != dir_mode {
                        std::fs::set_permissions(dir, std::fs::Permissions::from_mode(dir_mode))?;
                    }
                } else if !shared_group || (meta.mode() & 0o007) != 0 {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::PermissionDenied,
                        format!("{} has unsafe ownership or world permissions", dir.display()),
                    ));
                }
            }
            Ok(())
        }
        Err(e) => Err(e),
    }
}

/// Reads a JSON file another process may be replacing; a read that fails or does not parse is tried again for a moment.
fn read_json<T: for<'de> Deserialize<'de>>(path: &Path) -> Option<T> {
    for _ in 0..20 {
        match std::fs::read_to_string(path) {
            Ok(text) => {
                if let Ok(v) = serde_json::from_str::<T>(&text) {
                    return Some(v);
                }
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return None,
            Err(_) => {}
        }
        std::thread::sleep(Duration::from_millis(10));
    }
    None
}

fn age_of(path: &Path) -> Option<Duration> {
    std::fs::metadata(path).ok()?.modified().ok().map(|t| SystemTime::now().duration_since(t).unwrap_or_default())
}

/// The priority a queued item competes with: its own, lowered one level for each `age` waited, never below 1 (as the job runner's).
fn effective(priority: u8, waited: Duration, age: Duration) -> u8 {
    let levels = if age.is_zero() { 0 } else { (waited.as_secs_f64() / age.as_secs_f64()) as u64 };
    (priority as u64).saturating_sub(levels).max(1) as u8
}

// ------------------------------------------------------------------------------------------------------------------ the front-end side

/// The queue folder of one workspace.
#[derive(Clone, Debug)]
pub struct SharedQueue {
    root: PathBuf,
}

impl SharedQueue {
    /// The queue of `workspace` (the folder is made when the first item is written).
    pub fn new(workspace: &Path) -> SharedQueue {
        SharedQueue { root: workspace.join("queue") }
    }

    pub fn root(&self) -> &Path {
        &self.root
    }

    fn shared_group_mode(&self) -> bool {
        if std::env::var("NYX_SHARED_GROUP").as_deref() == Ok("1") {
            return true;
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            let workspace = self.root.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(&self.root);
            for dir in [workspace, &self.root] {
                if let Ok(meta) = std::fs::symlink_metadata(dir) {
                    if !crate::path_guard::is_reparse_or_symlink(&meta) && (meta.mode() & 0o2000) != 0 {
                        return true;
                    }
                }
            }
        }
        false
    }

    fn dir_mode(&self) -> u32 {
        if self.shared_group_mode() {
            0o2770
        } else {
            0o700
        }
    }

    fn file_mode(&self) -> u32 {
        if self.shared_group_mode() {
            0o660
        } else {
            0o600
        }
    }

    fn ensure_root_dir(&self) -> std::io::Result<()> {
        if let Some(workspace) = self.root.parent().filter(|p| !p.as_os_str().is_empty()) {
            if !not_symlink(workspace) {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::PermissionDenied,
                    format!("workspace {} is a symbolic link", workspace.display()),
                ));
            }
            if !workspace.exists() {
                std::fs::create_dir_all(workspace)?;
            }
        }
        ensure_queue_dir(&self.root, self.dir_mode(), self.shared_group_mode())
    }

    fn ensure_items_dir(&self) -> std::io::Result<()> {
        self.ensure_root_dir()?;
        ensure_queue_dir(&self.items_dir(), self.dir_mode(), self.shared_group_mode())
    }

    fn items_dir(&self) -> PathBuf {
        self.root.join("items")
    }

    pub fn item_dir(&self, id: &str) -> PathBuf {
        self.items_dir().join(id)
    }

    /// Validates `id` and verifies neither the items folder nor the item folder itself is a symlink/reparse point.
    pub(crate) fn checked_item_dir(&self, id: &str) -> Result<PathBuf, String> {
        let id = validate_id(id)?;
        let items = self.items_dir();
        if !not_symlink(&items) {
            return Err(format!("queue items folder {} is a symbolic link", items.display()));
        }
        let dir = items.join(id);
        if !not_symlink(&dir) {
            return Err(format!("queue item {} is a symbolic link", dir.display()));
        }
        Ok(dir)
    }

    fn lease_path(&self) -> PathBuf {
        self.root.join("runner.lock")
    }

    /// A new id: sortable by time of submission, unique over processes.
    fn new_id() -> String {
        static N: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        format!(
            "{:013}-{:06x}-{:03x}",
            now_ms(),
            std::process::id() & 0xff_ffff,
            N.fetch_add(1, std::sync::atomic::Ordering::SeqCst) & 0xfff
        )
    }

    /// Writes a solve as an item and returns its id. The folder appears under its name only when it is complete.
    #[cfg(feature = "hdf5")]
    pub(crate) fn submit(&self, n: &NewItem, spec: &crate::worker::RemoteSpec) -> Result<String, Error> {
        let io = |what: &str, e: std::io::Error| {
            Error::Solver(format!("the queue folder {}: {what}: {e}", self.root.display()))
        };
        self.ensure_items_dir().map_err(|e| io("making it", e))?;
        let dir_mode = self.dir_mode();
        let file_mode = self.file_mode();
        let shared_group = self.shared_group_mode();
        let id = Self::new_id();
        let dest = self.checked_item_dir(&id).map_err(Error::Solver)?;
        let tmp = self.items_dir().join(format!(".new-{id}"));
        ensure_queue_dir(&tmp, dir_mode, shared_group).map_err(|e| io("making an item", e))?;
        let request = Request {
            id: id.clone(),
            owner: n.owner.clone(),
            session: n.session.clone(),
            priority: n.priority,
            label: n.label.clone(),
            targets: spec.targets.clone(),
            stamp: n.stamp.clone(),
            submitted_ms: now_ms(),
            force: n.force,
            estimate: n.estimate.clone(),
            from_pid: std::process::id(),
            save_fields: n.save_fields,
            post_analyses: n.post_analyses.clone(),
            memory_wait_timeout_s: n.memory_wait_timeout_s,
        };
        let r = (|| -> Result<(), Error> {
            crate::worker::write_job_files_with_mode(&tmp, spec, file_mode)?;
            crate::path_guard::write_private_file_with_mode(
                &tmp.join("request.json"),
                json!(request).to_string().as_bytes(),
                file_mode,
            )
            .map_err(|e| io("writing the request", e))?;
            if n.hold {
                crate::path_guard::write_private_file_with_mode(&tmp.join("hold"), b"", file_mode)
                    .map_err(|e| io("writing the hold marker", e))?;
            }
            let mut last = None;
            for _ in 0..50 {
                match std::fs::rename(&tmp, &dest) {
                    Ok(()) => return Ok(()),
                    Err(e) => {
                        last = Some(e);
                        std::thread::sleep(Duration::from_millis(10));
                    }
                }
            }
            Err(io("putting the item in place", last.unwrap_or_else(|| std::io::Error::other("rename failed"))))
        })();
        if r.is_err() {
            let _ = std::fs::remove_dir_all(&tmp);
        }
        r.map(|()| id)
    }

    /// The item `id`, if it is there.
    pub fn item(&self, id: &str) -> Option<Item> {
        let dir = self.checked_item_dir(id).ok()?;
        let req_path = dir.join("request.json");
        let state_path = dir.join("state.json");
        let prio_path = dir.join("priority");
        let hold_path = dir.join("hold");
        let cancel_path = dir.join("cancel");
        if !not_symlink(&req_path) || !not_symlink(&state_path) || !not_symlink(&prio_path) {
            return None;
        }
        let request: Request = read_json(&req_path)?;
        let state: Option<State> = read_json(&state_path);
        let priority = std::fs::read_to_string(&prio_path)
            .ok()
            .and_then(|t| t.trim().parse::<u8>().ok())
            .filter(|p| (1..=3).contains(p))
            .unwrap_or(request.priority);
        Some(Item {
            request,
            state,
            held: not_symlink(&hold_path) && hold_path.exists(),
            cancel_requested: not_symlink(&cancel_path) && cancel_path.exists(),
            priority,
            position: None,
        })
    }

    /// Every item, oldest first, with its place in the order of starting where the queue worker has ranked it.
    pub fn items(&self) -> Vec<Item> {
        if !not_symlink(&self.items_dir()) {
            return vec![];
        }
        let Ok(rd) = std::fs::read_dir(self.items_dir()) else { return vec![] };
        let mut ids: Vec<String> = rd
            .filter_map(Result::ok)
            .filter_map(|e| e.file_name().into_string().ok())
            .filter(|n| !n.starts_with('.') && validate_id(n).is_ok())
            .collect();
        ids.sort();
        let order: Vec<String> = read_json(&self.root.join("order.json")).unwrap_or_default();
        ids.iter()
            .filter_map(|id| self.item(id))
            .map(|mut i| {
                i.position = order.iter().position(|o| *o == i.request.id).map(|p| p + 1);
                i
            })
            .collect()
    }

    fn marker(&self, id: &str, name: &str, content: Option<&str>) -> bool {
        let Ok(dir) = self.checked_item_dir(id) else {
            return false;
        };
        let req_path = dir.join("request.json");
        let target = dir.join(name);
        if !not_symlink(&req_path) || !req_path.exists() || !not_symlink(&target) {
            return false;
        }
        match content {
            Some(c) => write_atomic(&target, c.as_bytes(), self.file_mode()).is_ok(),
            None => {
                let _ = std::fs::remove_file(&target);
                true
            }
        }
    }

    /// Asks for `id` to be cancelled: a queued item is cancelled at the next look of the queue worker, a running one has its solver killed.
    pub fn cancel(&self, id: &str) -> bool {
        self.marker(id, "cancel", Some(""))
    }

    pub fn hold(&self, id: &str) -> bool {
        self.marker(id, "hold", Some(""))
    }

    pub fn release(&self, id: &str) -> bool {
        self.marker(id, "hold", None)
    }

    pub fn set_priority(&self, id: &str, priority: u8) -> bool {
        (1..=3).contains(&priority) && self.marker(id, "priority", Some(&priority.to_string()))
    }

    /// The queue is paused: the queue worker finishes what it runs and starts nothing.
    pub fn pause(&self) -> bool {
        let pause_path = self.root.join("pause");
        self.ensure_root_dir().is_ok()
            && not_symlink(&pause_path)
            && write_atomic(&pause_path, b"", self.file_mode()).is_ok()
    }

    pub fn resume(&self) {
        let _ = std::fs::remove_file(self.root.join("pause"));
    }

    pub fn paused(&self) -> bool {
        self.root.join("pause").exists()
    }

    /// Removes an item (the results of a finished one included); false when it is still open or invalid.
    pub fn remove(&self, id: &str) -> bool {
        let Ok(dir) = self.checked_item_dir(id) else {
            return false;
        };
        match self.item(id) {
            Some(i) if i.is_open() => false,
            Some(_) => std::fs::remove_dir_all(dir).is_ok(),
            None => true,
        }
    }

    /// Removes the finished items; returns how many.
    pub fn clear_finished(&self) -> usize {
        self.items().iter().filter(|i| !i.is_open()).filter(|i| self.remove(&i.request.id)).count()
    }

    /// Whether a queue worker holds a live lease now (using local PID+identity checks or MDS probe TTL for remote/legacy leases).
    pub fn runner_alive(&self) -> bool {
        lease_is_alive(&self.root, &self.lease_path())
    }

    /// Starts a queue worker (`program --worker <workspace>`) unless one holds the lease. The program runs on its own (`process::spawn_detached`:
    /// no console, no standard streams, no inherited handles and, on Windows, outside the job object of the program that starts it), so closing
    /// the window or the terminal leaves it running. The queue worker takes the lease itself: when two are started at once one of them ends.
    pub fn ensure_runner(&self, program: &Path) -> Result<(), Error> {
        if self.runner_alive() {
            return Ok(());
        }
        let workspace = self.root.parent().unwrap_or(&self.root);
        crate::process::spawn_detached(program, &["--worker".into(), workspace.as_os_str().to_owned()])
            .map_err(|e| Error::Solver(format!("could not start the queue worker {}: {e}", program.display())))
    }
}

// ------------------------------------------------------------------------------------------------------------------ the queue worker

/// What the queue worker is told.
pub struct RunnerOptions {
    /// the program an item's solver child is (`program --job FOLDER`)
    pub worker: PathBuf,
    /// the queue worker ends after this long with nothing queued and nothing running
    pub idle_exit: Duration,
    /// how often it looks at the folder
    pub tick: Duration,
    /// a waiting item rises one priority level for each time this passes
    pub age: Duration,
    pub probe: MemoryProbe,
    pub history: std::sync::Arc<History>,
}

impl RunnerOptions {
    /// The settings of a real queue worker: the program itself as the solver, the machine's memory, an end after 30 s idle (`NYX_QUEUE_IDLE_SECS`).
    pub fn standard(workspace: &Path) -> RunnerOptions {
        const DEFAULT_IDLE_SECS: f64 = 30.0;
        const MIN_IDLE_SECS: f64 = 0.0;
        const MAX_IDLE_SECS: f64 = 86_400.0;
        let secs = std::env::var("NYX_QUEUE_IDLE_SECS")
            .ok()
            .and_then(|s| s.trim().parse::<f64>().ok())
            .filter(|s| s.is_finite() && *s >= 0.0)
            .map(|s| s.clamp(MIN_IDLE_SECS, MAX_IDLE_SECS))
            .unwrap_or(DEFAULT_IDLE_SECS);
        let history = std::sync::Arc::new(History::default());
        history.set_file(&workspace.join("solve_history.jsonl"));
        RunnerOptions {
            worker: std::env::current_exe().unwrap_or_else(|_| PathBuf::from("nyx")),
            idle_exit: Duration::from_secs_f64(secs),
            tick: Duration::from_millis(250),
            age: Duration::from_secs(60),
            probe: std::sync::Arc::new(crate::process::system_memory),
            history,
        }
    }
}

fn mtime_of(path: &Path) -> std::io::Result<SystemTime> {
    let meta = std::fs::symlink_metadata(path)?;
    if crate::path_guard::is_reparse_or_symlink(&meta) {
        return Err(std::io::Error::new(
            std::io::ErrorKind::PermissionDenied,
            format!("refusing symbolic link at {}", path.display()),
        ));
    }
    meta.modified()
}

fn mds_probe_elapsed(dir: &Path, target: &Path) -> std::io::Result<Duration> {
    let target_mtime = mtime_of(target)?;
    let probe_path = dir.join(format!(".lock-probe.{}", crate::path_guard::random_hex_token(8)));
    let probe_file = std::fs::OpenOptions::new().write(true).create_new(true).open(&probe_path)?;
    let _guard = crate::path_guard::TempFileGuard::new(probe_path.clone());
    drop(probe_file);
    let probe_mtime = mtime_of(&probe_path)?;
    Ok(probe_mtime.duration_since(target_mtime).unwrap_or(Duration::ZERO))
}

/// Measures remote/legacy lease staleness via a 0-byte MDS `.lock-probe.<self_token>` file,
/// verifying `(expected_token, expected_seq)` remain unchanged on re-open before reporting stale.
fn probe_mds_stale(
    dir: &Path,
    lease_path: &Path,
    expected_token: &str,
    expected_seq: u64,
    ttl: Duration,
) -> std::io::Result<bool> {
    let elapsed = mds_probe_elapsed(dir, lease_path)?;
    let Some(reopened) = read_json::<RunnerLease>(lease_path) else {
        return Ok(false);
    };
    if reopened.token != expected_token || reopened.seq != expected_seq {
        return Ok(false);
    }
    Ok(elapsed >= ttl)
}

fn ttl_for_non_local(lease: &RunnerLease, cur: &HostIdentity) -> Duration {
    if lease.version >= 1 && !lease.host_id.is_empty() && lease.host_id != cur.host_id {
        remote_lease_dead()
    } else {
        lease_dead()
    }
}

fn lease_is_alive(dir: &Path, lease_path: &Path) -> bool {
    if !not_symlink(lease_path) {
        return false;
    }
    let Some(lease) = read_json::<RunnerLease>(lease_path) else {
        return lease_path.exists() && age_of(lease_path).is_some_and(|a| a < Duration::from_secs(1));
    };
    let cur = HostIdentity::current();
    if lease.is_local_identity(&cur) {
        if !is_pid_alive(lease.pid) {
            return false;
        }
        return age_of(lease_path).is_some_and(|a| a < lease_dead());
    }
    let ttl = ttl_for_non_local(&lease, &cur);
    match probe_mds_stale(dir, lease_path, &lease.token, lease.seq, ttl) {
        Ok(stale) => !stale,
        Err(_) => age_of(lease_path).is_some_and(|a| a < ttl),
    }
}

fn reclaim_lock_filename(victim_token: &str) -> String {
    let safe = !victim_token.is_empty()
        && victim_token.len() <= 80
        && victim_token.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-');
    if safe {
        format!(".reclaim.{victim_token}")
    } else {
        let digest = nyx_store::util::hash_bytes(victim_token.as_bytes());
        let hex: String = digest
            .rsplit(':')
            .next()
            .unwrap_or(&digest)
            .chars()
            .filter(|c| c.is_ascii_alphanumeric())
            .take(16)
            .collect();
        format!(".reclaim.{hex}")
    }
}

fn is_orphan_reclaim_expired(dir: &Path, reclaim_path: &Path) -> bool {
    match mds_probe_elapsed(dir, reclaim_path) {
        Ok(elapsed) => elapsed >= RECLAIM_ORPHAN_EXPIRY,
        Err(_) => age_of(reclaim_path).is_some_and(|a| a >= RECLAIM_ORPHAN_EXPIRY),
    }
}

struct LeaseMutable {
    data: RunnerLease,
    last_beat: Instant,
}

#[derive(Clone)]
struct Lease {
    path: PathBuf,
    file_mode: u32,
    token: String,
    lost: Arc<AtomicBool>,
    state: Arc<Mutex<LeaseMutable>>,
}

impl Lease {
    fn from_data(path: PathBuf, file_mode: u32, data: RunnerLease) -> Self {
        let token = data.token.clone();
        Self {
            path,
            file_mode,
            token,
            lost: Arc::new(AtomicBool::new(false)),
            state: Arc::new(Mutex::new(LeaseMutable { data, last_beat: Instant::now() })),
        }
    }

    fn lost_flag(&self) -> Arc<AtomicBool> {
        Arc::clone(&self.lost)
    }

    fn is_lost(&self) -> bool {
        self.lost.load(Ordering::Acquire)
    }

    /// Takes the lease when nobody holds a live one, serializing stale reclaim via `.reclaim.<victim_token>`.
    fn take(q: &SharedQueue) -> Option<Lease> {
        q.ensure_root_dir().ok()?;
        let path = q.lease_path();
        if !not_symlink(&path) {
            return None;
        }
        let file_mode = q.file_mode();
        let cur = HostIdentity::current();
        let started_ms = now_ms();
        let token = format!("{}-{}-{}", std::process::id(), started_ms, crate::path_guard::random_hex_token(8));
        let new_lease = RunnerLease {
            version: 1,
            pid: std::process::id(),
            token: token.clone(),
            started_ms,
            host_id: cur.host_id,
            boot_id: cur.boot_id,
            uid: cur.uid,
            pid_ns_inode: cur.pid_ns_inode,
            epoch: started_ms,
            seq: 1,
        };
        let new_bytes = serde_json::to_vec(&new_lease).ok()?;

        if !path.exists() {
            let tmp_path = q.root.join(format!(".runner.tmp.{token}"));
            let mut tmp_file = crate::path_guard::create_private_file_with_mode(&tmp_path, file_mode).ok()?;
            let _tmp_guard = crate::path_guard::TempFileGuard::new(tmp_path.clone());
            use std::io::Write;
            tmp_file.write_all(&new_bytes).ok()?;
            tmp_file.flush().ok()?;
            drop(tmp_file);
            match std::fs::hard_link(&tmp_path, &path) {
                Ok(()) => {
                    let held = read_json::<RunnerLease>(&path);
                    if held.is_some_and(|v| v.token == token && v.seq == 1) {
                        return Some(Lease::from_data(path, file_mode, new_lease));
                    }
                    return None;
                }
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {}
                Err(_) => {
                    if let Ok(mut f) = crate::path_guard::create_private_file_with_mode(&path, file_mode) {
                        let _ = f.write_all(&new_bytes);
                        let _ = f.flush();
                        drop(f);
                        let held = read_json::<RunnerLease>(&path);
                        if held.is_some_and(|v| v.token == token && v.seq == 1) {
                            return Some(Lease::from_data(path, file_mode, new_lease));
                        }
                        return None;
                    }
                }
            }
        }

        if lease_is_alive(&q.root, &path) {
            return None;
        }
        let victim = read_json::<RunnerLease>(&path);
        let raw_victim = if victim.is_none() { std::fs::read(&path).ok() } else { None };
        let victim_token = victim.as_ref().map(|v| v.token.as_str()).filter(|t| !t.is_empty()).unwrap_or("unparsed");
        let reclaim_path = q.root.join(reclaim_lock_filename(victim_token));
        let reclaim_file = match crate::path_guard::create_private_file_with_mode(&reclaim_path, file_mode) {
            Ok(f) => f,
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                if !is_orphan_reclaim_expired(&q.root, &reclaim_path) {
                    return None;
                }
                let _ = std::fs::remove_file(&reclaim_path);
                crate::path_guard::create_private_file_with_mode(&reclaim_path, file_mode).ok()?
            }
            Err(_) => return None,
        };
        drop(reclaim_file);
        let _reclaim_guard = crate::path_guard::TempFileGuard::new(reclaim_path);

        // Re-verify victim token and sequence inside `.reclaim.<victim_token>` before replacing.
        let now_lease = read_json::<RunnerLease>(&path);
        match (&victim, &now_lease) {
            (Some(v), Some(now_v)) if v.token == now_v.token && v.seq == now_v.seq => {}
            (None, None) if std::fs::read(&path).ok() == raw_victim => {}
            _ => return None,
        }
        write_atomic(&path, &new_bytes, file_mode).ok()?;
        let held = read_json::<RunnerLease>(&path);
        held.is_some_and(|v| v.token == token && v.seq == 1).then(|| Lease::from_data(path, file_mode, new_lease))
    }

    /// Verifies lease ownership on disk and refreshes `seq` atomically every `beat_interval`.
    /// Returns `false` and latches `lost` if the lease was lost or stolen.
    fn beat(&self) -> bool {
        if self.lost.load(Ordering::Acquire) {
            return false;
        }
        let mut st = self.state.lock().expect("lease state");
        let on_disk = read_json::<RunnerLease>(&self.path);
        if !on_disk.is_some_and(|d| d.token == self.token && d.seq == st.data.seq) {
            self.lost.store(true, Ordering::Release);
            return false;
        }
        let interval = beat_interval(lease_dead());
        if st.last_beat.elapsed() >= interval {
            let mut next = st.data.clone();
            next.seq = next.seq.saturating_add(1);
            let Ok(bytes) = serde_json::to_vec(&next) else {
                self.lost.store(true, Ordering::Release);
                return false;
            };
            if write_atomic(&self.path, &bytes, self.file_mode).is_err() {
                self.lost.store(true, Ordering::Release);
                return false;
            }
            let confirmed = read_json::<RunnerLease>(&self.path);
            if !confirmed.is_some_and(|d| d.token == self.token && d.seq == next.seq) {
                self.lost.store(true, Ordering::Release);
                return false;
            }
            st.data = next;
            st.last_beat = Instant::now();
        }
        true
    }

    fn release(&self) {
        if self.is_lost() {
            return;
        }
        let cur_seq = self.state.lock().expect("lease state").data.seq;
        if read_json::<RunnerLease>(&self.path).is_some_and(|d| d.token == self.token && d.seq == cur_seq) {
            let _ = std::fs::remove_file(&self.path);
        }
    }
}

fn write_state(dir: &Path, s: &State, unix_mode: u32) {
    let _ = write_atomic(&dir.join("state.json"), json!(s).to_string().as_bytes(), unix_mode);
}

/// Runs the queue of `workspace` until it has been idle for `idle_exit`, or another queue worker holds the lease. Returns at once (and `Ok`) when
/// one does. This is the whole of `nyx --worker <workspace>`.
#[cfg(feature = "hdf5")]
pub fn run_queue(workspace: &Path, o: &RunnerOptions) -> Result<(), String> {
    let q = SharedQueue::new(workspace);
    let Some(mut lease) = Lease::take(&q) else { return Ok(()) };
    let file_mode = q.file_mode();
    // what the last queue worker left running is not running: it died with the lease it held, and its solver child went with it
    for i in q.items() {
        if matches!(i.state.as_ref().map(|s| s.state.as_str()), Some("running")) {
            if !lease.beat() {
                return Ok(());
            }
            let Ok(dir) = q.checked_item_dir(&i.request.id) else { continue };
            let mut s = i.state.clone().unwrap_or_default();
            s.state = "failed".into();
            s.ended_ms = Some(now_ms());
            s.error = Some(
                json!({ "code": "solver", "message": "the queue worker that was running this item stopped (it was ended, or the machine restarted); nothing else was affected. Submit it again" }),
            );
            write_state(&dir, &s, file_mode);
        }
    }
    let mut served: BTreeMap<String, u64> = BTreeMap::new();
    let mut tick: u64 = 0;
    let mut idle_since = std::time::Instant::now();
    loop {
        if !lease.beat() {
            return Ok(());
        }
        let items = q.items();
        // cancelled before they started
        for i in items.iter().filter(|i| i.state.is_none() && i.cancel_requested) {
            if !lease.beat() {
                return Ok(());
            }
            if let Ok(dir) = q.checked_item_dir(&i.request.id) {
                write_state(
                    &dir,
                    &State {
                        state: "cancelled".into(),
                        ended_ms: Some(now_ms()),
                        runner_pid: std::process::id(),
                        ..State::default()
                    },
                    file_mode,
                );
            }
        }
        let mut waiting: Vec<&Item> =
            items.iter().filter(|i| i.state.is_none() && !i.cancel_requested && !i.held).collect();
        let now = now_ms();
        waiting.sort_by_key(|i| {
            let waited = Duration::from_millis(now.saturating_sub(i.request.submitted_ms));
            (
                effective(i.priority, waited, o.age),
                served.get(&i.request.owner).copied().unwrap_or(0),
                i.request.id.clone(),
            )
        });
        if lease.is_lost() || !lease.beat() {
            return Ok(());
        }
        let ids: Vec<&str> = waiting.iter().map(|i| i.request.id.as_str()).collect();
        let _ = write_atomic(&q.root.join("order.json"), json!(ids).to_string().as_bytes(), file_mode);
        // forget what nobody collected
        for i in items.iter().filter(|i| i.state.as_ref().is_some_and(State::is_finished)) {
            let ended = i.state.as_ref().and_then(|s| s.ended_ms).unwrap_or(now);
            if now.saturating_sub(ended) > KEEP_FINISHED.as_millis() as u64 {
                if let Ok(dir) = q.checked_item_dir(&i.request.id) {
                    let _ = std::fs::remove_dir_all(dir);
                }
            }
        }
        match waiting.first() {
            Some(head) if !q.paused() => {
                tick += 1;
                served.insert(head.request.owner.clone(), tick);
                if !run_item(&q, head, o, &lease) || lease.is_lost() {
                    // Lease lost to another worker: exit without touching order.json or unlinking the new owner's lease.
                    return Ok(());
                }
                idle_since = std::time::Instant::now();
            }
            Some(_) => idle_since = std::time::Instant::now(),
            None => {
                if idle_since.elapsed() >= o.idle_exit {
                    lease.release();
                    // an item that was written while the lease was being given up is taken by a queue worker of its own
                    if q.items().iter().any(|i| i.state.is_none() && !i.cancel_requested && !i.held) {
                        if let Some(again) = Lease::take(&q) {
                            lease = again;
                            idle_since = std::time::Instant::now();
                            continue;
                        }
                    }
                    return Ok(());
                }
            }
        }
        std::thread::sleep(o.tick);
    }
}

/// Runs one item to its end and records the outcome in the item, returning `false` if the worker lease was lost mid-run.
#[cfg(feature = "hdf5")]
fn run_item(q: &SharedQueue, item: &Item, o: &RunnerOptions, lease: &Lease) -> bool {
    use std::sync::atomic::{AtomicBool, AtomicU32, Ordering};
    use std::sync::Arc;
    let Ok(dir) = q.checked_item_dir(&item.request.id) else {
        return !lease.is_lost();
    };
    let lease_lost = lease.lost_flag();
    if lease_lost.load(Ordering::Acquire) || !lease.beat() {
        return false;
    }
    let progress = femcore::progress::Progress::new();
    let pid = Arc::new(AtomicU32::new(0));
    let stop = Arc::new(AtomicBool::new(false));
    let started = now_ms();
    let mk = |state: &str, p: &femcore::progress::Progress, child: u32| {
        let st = p.status();
        State {
            state: state.into(),
            stage: st.stage,
            stage_seconds: st.stage_seconds,
            fraction: st.fraction,
            log: p.log(),
            started_ms: Some(started),
            child_pid: (child != 0).then_some(child),
            runner_pid: std::process::id(),
            ..State::default()
        }
    };
    let file_mode = q.file_mode();
    write_state(&dir, &mk("running", &progress, 0), file_mode);
    // the one writer of state.json while the item runs: it shows the stage, keeps the lease alive and turns the cancel marker into a cancel
    let watcher = {
        let (progress, pid, stop, dir, lease_lost) =
            (progress.clone(), pid.clone(), stop.clone(), dir.clone(), Arc::clone(&lease_lost));
        let lease = lease.clone();
        std::thread::spawn(move || {
            let mut last = String::new();
            let mut written = std::time::Instant::now();
            while !stop.load(Ordering::SeqCst) {
                if !lease.beat() {
                    progress.cancel();
                    break;
                }
                if dir.join("cancel").exists() {
                    progress.cancel();
                }
                let status = progress.status();
                let st = State {
                    state: "running".into(),
                    stage: status.stage,
                    stage_seconds: status.stage_seconds,
                    fraction: status.fraction,
                    log: progress.log(),
                    started_ms: Some(started),
                    child_pid: Some(pid.load(Ordering::SeqCst)).filter(|p| *p != 0),
                    runner_pid: std::process::id(),
                    ..State::default()
                };
                // the seconds in a stage change at every look: write when something else did, and at least once a second
                let key = format!("{}|{:?}|{}|{:?}", st.stage, st.fraction, st.log.len(), st.child_pid);
                if (key != last || written.elapsed() >= Duration::from_secs(1)) && !lease_lost.load(Ordering::Acquire) {
                    let _ = write_atomic(&dir.join("state.json"), json!(st).to_string().as_bytes(), file_mode);
                    last = key;
                    written = std::time::Instant::now();
                }
                std::thread::sleep(Duration::from_millis(100));
            }
        })
    };
    let outcome: Result<Value, Error> = (|| {
        if let Some(est) = &item.request.estimate {
            crate::estimate::admit(est, item.request.force, &o.probe, &progress, item.request.memory_wait_timeout_s)?;
        }
        let base = progress.log();
        let end = crate::worker::run_child(
            &o.worker,
            &dir,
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
            &mut |p| pid.store(p, Ordering::SeqCst),
            &|| progress.is_cancelled() || lease_lost.load(Ordering::Acquire),
        )?;
        end.done.ok_or_else(|| Error::Solver(crate::worker::stopped_words(&end.status, &end.stderr)))
    })();
    stop.store(true, Ordering::SeqCst);
    let _ = watcher.join();
    if lease_lost.load(Ordering::Acquire) || !lease.beat() {
        // Another runner has taken over the workspace lease; do not overwrite item state or history.
        return false;
    }
    let mut s = mk("failed", &progress, pid.load(Ordering::SeqCst));
    s.ended_ms = Some(now_ms());
    match outcome {
        Ok(d) => {
            s.has_results = d["has_results"].as_bool() == Some(true);
            s.peak_working_set = d["peak_working_set"].as_u64();
            s.peak_commit = d["peak_commit"].as_u64();
            match d.get("error").filter(|e| !e.is_null()) {
                None => s.state = "done".into(),
                Some(e) => s.error = Some(e.clone()),
            }
            // what the machine learned: the same row a front-end would have added, added here so it is there whoever was watching
            if let (Some(ws), true, Some(sz)) = (s.peak_working_set, s.state == "done", d.get("size")) {
                if let (Some(chain), Some(dim), Some(cells), Some(dofs)) =
                    (sz["chain"].as_str(), sz["dim"].as_u64(), sz["cells"].as_u64(), sz["dofs"].as_u64())
                {
                    o.history.add(crate::estimate::Row {
                        chain: chain.into(),
                        dim: dim as u8,
                        cells,
                        dofs,
                        peak_working_set: ws,
                        peak_commit: s.peak_commit.unwrap_or(0),
                        seconds: sz["seconds"].as_f64().unwrap_or(0.0),
                    });
                    o.history.flush();
                }
            }
        }
        Err(Error::Cancelled) => s.state = "cancelled".into(),
        Err(e) => s.error = Some(json!({ "code": e.code(), "message": e.to_string() })),
    }
    if lease_lost.load(Ordering::Acquire) || !lease.beat() {
        return false;
    }
    write_state(&dir, &s, file_mode);
    true
}

/// Non-blocking watcher state for an item submitted to the workspace queue (`Lane::Shared`).
#[cfg(feature = "hdf5")]
pub(crate) struct SharedWatch {
    q: SharedQueue,
    program: PathBuf,
    id: String,
    own: std::sync::Arc<std::sync::Mutex<std::collections::BTreeSet<String>>>,
    base: Vec<String>,
    since: std::time::Instant,
    cancel_sent: bool,
    last_start: std::time::Instant,
    finished: bool,
}

#[cfg(feature = "hdf5")]
impl SharedWatch {
    /// Submits an item to `q`, ensures a queue worker is alive, and returns a non-blocking watcher.
    pub(crate) fn start(
        q: SharedQueue,
        program: PathBuf,
        n: &NewItem,
        spec: &crate::worker::RemoteSpec,
        progress: &std::sync::Arc<femcore::progress::Progress>,
        id_slot: &std::sync::Mutex<Option<String>>,
        own: std::sync::Arc<std::sync::Mutex<std::collections::BTreeSet<String>>>,
    ) -> Result<SharedWatch, Error> {
        if progress.is_cancelled() {
            return Err(Error::Cancelled);
        }
        let id = q.submit(n, spec)?;
        *id_slot.lock().expect("shared id") = Some(id.clone());
        own.lock().expect("own items").insert(id.clone());
        if let Err(e) = q.ensure_runner(&program) {
            q.cancel(&id);
            q.remove(&id);
            own.lock().expect("own items").remove(&id);
            return Err(e);
        }
        Ok(SharedWatch {
            q,
            program,
            id,
            own,
            base: progress.log(),
            since: std::time::Instant::now(),
            cancel_sent: false,
            last_start: std::time::Instant::now(),
            finished: false,
        })
    }

    fn forget(&mut self) {
        if !self.finished {
            self.finished = true;
            self.own.lock().expect("own items").remove(&self.id);
        }
    }

    /// Performs one non-blocking poll of the workspace queue item.
    pub(crate) fn step(
        &mut self,
        progress: &std::sync::Arc<femcore::progress::Progress>,
    ) -> Option<Result<crate::worker::RemoteDone, Error>> {
        if progress.is_cancelled() && !self.cancel_sent {
            self.q.cancel(&self.id);
            self.cancel_sent = true;
        }
        // a queue worker that ended (it was killed, or it ended just as the item was written) is replaced by the next one who looks
        if !self.q.runner_alive() && self.last_start.elapsed() > Duration::from_secs(2) {
            let _ = self.q.ensure_runner(&self.program);
            self.last_start = std::time::Instant::now();
        }
        let Some(item) = self.q.item(&self.id) else {
            self.forget();
            return Some(Err(Error::Solver(
                "the item was removed from the queue by someone else before it finished".into(),
            )));
        };
        match &item.state {
            None => {
                let text = match (item.held, item.position) {
                    (true, _) => "held in the queue: release it to run".to_string(),
                    (_, Some(p)) => format!("queued: place {p} in the queue of the workspace"),
                    _ => "queued: waiting for the queue worker".to_string(),
                };
                progress.mirror(&text, self.since.elapsed().as_secs_f64(), None, None);
                None
            }
            Some(s) if !s.is_finished() => {
                let mut log = self.base.clone();
                log.extend(s.log.iter().cloned());
                progress.mirror(&s.stage, s.stage_seconds, s.fraction, Some(log));
                None
            }
            Some(s) => {
                // BUG-1: mirror final solver log lines before finalizing cancelled/failed/done runs
                let mut log = self.base.clone();
                log.extend(s.log.iter().cloned());
                progress.mirror(&s.stage, s.stage_seconds, s.fraction, Some(log));
                let dir = match self.q.checked_item_dir(&self.id) {
                    Ok(d) => d,
                    Err(why) => {
                        self.forget();
                        return Some(Err(Error::Solver(why)));
                    }
                };
                let result = if s.state == "cancelled" {
                    Err(Error::Cancelled)
                } else {
                    let d = json!({
                        "error": s.error, "has_results": s.has_results,
                        "peak_working_set": s.peak_working_set, "peak_commit": s.peak_commit,
                    });
                    crate::worker::read_done(&d, &dir, Some(progress)).map(|mut done| {
                        done.run.shared = true;
                        done
                    })
                };
                self.q.remove(&self.id);
                self.forget();
                Some(result)
            }
        }
    }
}

#[cfg(feature = "hdf5")]
impl Drop for SharedWatch {
    fn drop(&mut self) {
        self.forget();
    }
}

#[cfg(not(feature = "hdf5"))]
pub(crate) struct SharedWatch;

#[cfg(not(feature = "hdf5"))]
impl SharedWatch {
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn start(
        _q: SharedQueue,
        _program: PathBuf,
        _n: &NewItem,
        _spec: &crate::worker::RemoteSpec,
        _progress: &std::sync::Arc<femcore::progress::Progress>,
        _id_slot: &std::sync::Mutex<Option<String>>,
        _own: std::sync::Arc<std::sync::Mutex<std::collections::BTreeSet<String>>>,
    ) -> Result<SharedWatch, Error> {
        Err(Error::Unsupported(
            "this build of nyx has no HDF5 support, which the shared queue needs to hand results back; solve in this process"
                .into(),
        ))
    }

    pub(crate) fn step(
        &mut self,
        _progress: &std::sync::Arc<femcore::progress::Progress>,
    ) -> Option<Result<crate::worker::RemoteDone, Error>> {
        None
    }
}

// ------------------------------------------------------------------------------------------------------------------ the command line

fn ago(ms: u64) -> String {
    let s = now_ms().saturating_sub(ms) / 1000;
    if s < 90 {
        format!("{s} s")
    } else if s < 5400 {
        format!("{} min", s / 60)
    } else {
        format!("{} h", s / 3600)
    }
}

/// `nyx queue list|cancel|hold|release|priority|pause|resume|clear WORKSPACE [ID [N]]`: what a person at a terminal does with the queue of a
/// workspace, without a window. Returns the exit code.
pub fn cli(args: &[String]) -> i32 {
    let usage = "usage: nyx queue submit WORKSPACE PROJECT.nyx.json [PHYSICS...] [--priority 1|2|3] [--hold]
       nyx queue list WORKSPACE [--json]
       nyx queue cancel|hold|release WORKSPACE ID
       nyx queue priority WORKSPACE ID 1|2|3
       nyx queue pause|resume|clear WORKSPACE";
    let [cmd, workspace, rest @ ..] = args else {
        eprintln!("{usage}");
        return 2;
    };
    let q = SharedQueue::new(Path::new(workspace));
    let with_id = |f: &dyn Fn(&str) -> bool, what: &str| match rest.first() {
        Some(id) if f(id) => {
            println!("{what} {id}");
            0
        }
        Some(id) => {
            eprintln!("nyx: no item {id} in the queue of {workspace}");
            1
        }
        None => {
            eprintln!("{usage}");
            2
        }
    };
    match cmd.as_str() {
        "submit" => cli_submit(workspace, rest),
        "list" => {
            let items = q.items();
            if rest.first().map(String::as_str) == Some("--json") {
                println!("{}", json!(items.iter().map(|i| i.to_json(&q)).collect::<Vec<_>>()));
                return 0;
            }
            println!(
                "queue worker: {}{}",
                if q.runner_alive() { "running" } else { "not running" },
                if q.paused() { ", queue paused" } else { "" }
            );
            if items.is_empty() {
                println!("(no items)");
            }
            for i in &items {
                let stage = i.state.as_ref().map(|s| s.stage.clone()).unwrap_or_default();
                println!(
                    "{:<26} {:<9} {:<4} p{} {:<24} {} ago{}",
                    i.request.id,
                    i.state_name(),
                    i.request.owner,
                    i.priority,
                    i.request.label,
                    ago(i.request.submitted_ms),
                    if stage.is_empty() { String::new() } else { format!("  {stage}") }
                );
            }
            0
        }
        "cancel" => with_id(&|id| q.cancel(id), "cancel requested for"),
        "hold" => with_id(&|id| q.hold(id), "held"),
        "release" => with_id(&|id| q.release(id), "released"),
        "priority" => match rest.get(1).and_then(|p| p.parse::<u8>().ok()) {
            Some(p) => with_id(&|id| q.set_priority(id, p), "priority changed for"),
            None => {
                eprintln!("{usage}");
                2
            }
        },
        "pause" => {
            q.pause();
            println!("queue paused");
            0
        }
        "resume" => {
            q.resume();
            println!("queue resumed");
            0
        }
        "clear" => {
            println!("removed {} finished item(s)", q.clear_finished());
            0
        }
        _ => {
            eprintln!("{usage}");
            2
        }
    }
}

/// `nyx queue submit WORKSPACE PROJECT [PHYSICS...]`: writes a solve of a project file into the queue and returns; the queue worker runs it.
fn cli_submit(workspace: &str, rest: &[String]) -> i32 {
    let mut opts = crate::queue::QueueOpts::default();
    let (mut project, mut targets) = (None::<&String>, vec![]);
    let mut it = rest.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "--hold" => opts.hold = true,
            "--priority" => match it.next().and_then(|p| p.parse::<u8>().ok()).filter(|p| (1..=3).contains(p)) {
                Some(p) => opts.priority = Some(p),
                None => {
                    eprintln!("nyx: --priority is 1, 2 or 3");
                    return 2;
                }
            },
            _ if project.is_none() => project = Some(a),
            _ => targets.push(a.clone()),
        }
    }
    let Some(project) = project else {
        eprintln!("nyx: name the project file to solve");
        return 2;
    };
    let mut e = crate::engine::Engine::new();
    e.set_owner("cli");
    if !e.set_self_as_worker(false) {
        eprintln!("nyx: this system does not say which program is running, so no worker can be started");
        return 1;
    }
    e.set_shared_queue(Path::new(workspace), false);
    let done = e
        .call("project_open", &json!({ "path": project }))
        .and_then(|_| e.queue_detached((!targets.is_empty()).then_some(targets), &opts));
    match done {
        Ok(v) => {
            println!("queued {}", v["shared_id"].as_str().unwrap_or(""));
            0
        }
        Err(err) => {
            eprintln!("nyx: {err}");
            1
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn write_atomic_refuses_symlinks_and_uses_private_modes() {
        let root = crate::path_guard::create_private_temp_dir("nyx-sq-atomic").unwrap();
        let target = root.join("state.json");
        write_atomic(&target, br#"{"state":"done"}"#, 0o600).unwrap();
        assert_eq!(std::fs::read_to_string(&target).unwrap(), r#"{"state":"done"}"#);
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            let meta = std::fs::symlink_metadata(&target).unwrap();
            assert_eq!(meta.mode() & 0o777, 0o600);
        }

        let outside = root.join("outside.txt");
        std::fs::write(&outside, "untouched").unwrap();
        let linked = root.join("linked.json");
        #[cfg(unix)]
        std::os::unix::fs::symlink(&outside, &linked).unwrap();
        #[cfg(windows)]
        {
            let outside_dir = root.join("outside_dir");
            std::fs::create_dir_all(&outside_dir).unwrap();
            let st = std::process::Command::new("cmd")
                .args(["/C", "mklink", "/J"])
                .arg(&linked)
                .arg(&outside_dir)
                .output()
                .unwrap();
            assert!(st.status.success(), "mklink failed: {}", String::from_utf8_lossy(&st.stdout));
        }
        assert!(write_atomic(&linked, b"overwrite", 0o600).is_err());
        assert_eq!(std::fs::read_to_string(&outside).unwrap(), "untouched");

        let _ = std::fs::remove_dir_all(&root);
    }

    #[cfg(unix)]
    #[test]
    fn shared_queue_dirs_switch_between_private_and_setgid_group_modes() {
        use std::os::unix::fs::{MetadataExt, PermissionsExt};
        let root = crate::path_guard::create_private_temp_dir("nyx-sq-modes").unwrap();

        let priv_ws = root.join("priv_ws");
        std::fs::create_dir(&priv_ws).unwrap();
        let q_priv = SharedQueue::new(&priv_ws);
        assert!(!q_priv.shared_group_mode());
        q_priv.ensure_items_dir().unwrap();
        assert_eq!(std::fs::symlink_metadata(q_priv.root()).unwrap().mode() & 0o7777, 0o700);
        assert_eq!(std::fs::symlink_metadata(q_priv.items_dir()).unwrap().mode() & 0o7777, 0o700);

        let sgid_ws = root.join("sgid_ws");
        std::fs::create_dir(&sgid_ws).unwrap();
        std::fs::set_permissions(&sgid_ws, std::fs::Permissions::from_mode(0o2770)).unwrap();
        let q_sgid = SharedQueue::new(&sgid_ws);
        assert!(q_sgid.shared_group_mode());
        q_sgid.ensure_items_dir().unwrap();
        assert_eq!(std::fs::symlink_metadata(q_sgid.root()).unwrap().mode() & 0o7777, 0o2770);
        assert_eq!(std::fs::symlink_metadata(q_sgid.items_dir()).unwrap().mode() & 0o7777, 0o2770);
        assert_eq!(q_sgid.file_mode(), 0o660);

        let _ = std::fs::remove_dir_all(&root);
    }

    fn set_past_mtime(path: &Path, ago: Duration) {
        let past = SystemTime::now().checked_sub(ago).unwrap_or(UNIX_EPOCH);
        let f = std::fs::OpenOptions::new().write(true).open(path).unwrap();
        f.set_modified(past).unwrap();
    }

    #[test]
    fn runner_lease_version_zero_falls_back_strictly_to_ttl_without_pid_liveness() {
        let root = crate::path_guard::create_private_temp_dir("nyx-sq-v0").unwrap();
        let q = SharedQueue::new(&root);
        q.ensure_root_dir().unwrap();
        let lock = q.lease_path();

        // 1) Legacy version==0 lease with dead non-existent PID, but fresh mtime -> strictly alive by TTL
        let fresh_legacy = json!({
            "pid": 999_999_999u32,
            "token": "legacy-fresh",
            "started_ms": now_ms(),
        });
        write_atomic(&lock, fresh_legacy.to_string().as_bytes(), q.file_mode()).unwrap();
        let parsed = read_json::<RunnerLease>(&lock).unwrap();
        assert_eq!(parsed.version, 0);
        assert!(parsed.host_id.is_empty());
        assert!(q.runner_alive(), "fresh legacy lease must be considered alive strictly by TTL");
        assert!(Lease::take(&q).is_none(), "must not steal fresh legacy lease");

        // 2) Legacy version==0 lease missing host_id, even with OUR OWN alive PID, expired mtime -> dead by TTL
        let expired_legacy = json!({
            "pid": std::process::id(),
            "token": "legacy-expired",
            "started_ms": now_ms(),
        });
        write_atomic(&lock, expired_legacy.to_string().as_bytes(), q.file_mode()).unwrap();
        set_past_mtime(&lock, lease_dead() + Duration::from_secs(5));
        assert!(
            !q.runner_alive(),
            "expired version==0 lease must not assume local liveness even when pid matches current process"
        );
        let reclaimed = Lease::take(&q).expect("expired legacy lease must be reclaimable");
        assert_eq!(reclaimed.state.lock().unwrap().data.version, 1);
        reclaimed.release();

        let _ = std::fs::remove_dir_all(&root);
    }

    #[test]
    fn runner_lease_remote_host_skips_pid_liveness_uses_mds_probe_and_30s_ttl() {
        let root = crate::path_guard::create_private_temp_dir("nyx-sq-remote").unwrap();
        let q = SharedQueue::new(&root);
        q.ensure_root_dir().unwrap();
        let lock = q.lease_path();

        // Use current PID intentionally to prove remote host_id skips is_pid_alive!
        let remote = RunnerLease {
            version: 1,
            pid: std::process::id(),
            token: "remote-tok-1".into(),
            started_ms: now_ms(),
            host_id: "remote-compute-node-99".into(),
            boot_id: "remote-boot".into(),
            uid: current_uid(),
            pid_ns_inode: 0,
            epoch: 1,
            seq: 7,
        };
        write_atomic(&lock, &serde_json::to_vec(&remote).unwrap(), q.file_mode()).unwrap();

        // At 20s old: past 15s local TTL, still within 30s remote TTL -> ALIVE
        set_past_mtime(&lock, Duration::from_secs(20));
        assert!(q.runner_alive(), "remote lease at 20s must stay alive under 30s remote TTL");

        // Verify MDS probe returns false if seq changed before re-open
        assert!(
            !probe_mds_stale(&q.root, &lock, "remote-tok-1", 6, Duration::from_secs(10)).unwrap(),
            "seq mismatch on re-open must abort stale verdict"
        );

        // At 35s old: past 30s remote TTL -> DEAD even though pid is current process's alive PID!
        set_past_mtime(&lock, remote_lease_dead() + Duration::from_secs(5));
        assert!(!q.runner_alive(), "remote lease past 30s must be stale regardless of local pid");
        assert!(
            probe_mds_stale(&q.root, &lock, "remote-tok-1", 7, remote_lease_dead()).unwrap(),
            "MDS probe must confirm staleness when seq matches"
        );
        // No leftover .lock-probe files
        let leftover_probes: Vec<_> = std::fs::read_dir(&q.root)
            .unwrap()
            .filter_map(Result::ok)
            .filter(|e| e.file_name().to_string_lossy().starts_with(".lock-probe."))
            .collect();
        assert!(leftover_probes.is_empty(), "leftover .lock-probe files: {leftover_probes:?}");

        let reclaimed = Lease::take(&q).expect("stale remote lease should be reclaimed");
        reclaimed.release();
        let _ = std::fs::remove_dir_all(&root);
    }

    #[test]
    fn reclaim_contends_on_victim_token_expires_orphans_and_aborts_if_already_replaced() {
        let root = crate::path_guard::create_private_temp_dir("nyx-sq-reclaim").unwrap();
        let q = SharedQueue::new(&root);
        q.ensure_root_dir().unwrap();
        let lock = q.lease_path();

        let victim = RunnerLease {
            version: 1,
            pid: 999_999_998,
            token: "victim-tok-xyz".into(),
            started_ms: 1,
            host_id: "remote-node-a".into(),
            boot_id: "b".into(),
            uid: 1000,
            pid_ns_inode: 1,
            epoch: 1,
            seq: 3,
        };
        write_atomic(&lock, &serde_json::to_vec(&victim).unwrap(), q.file_mode()).unwrap();
        set_past_mtime(&lock, remote_lease_dead() + Duration::from_secs(10));

        // 1) Active .reclaim.<victim_token> (< 30s) blocks competing reclaimer
        let reclaim_path = q.root.join(reclaim_lock_filename(&victim.token));
        std::fs::write(&reclaim_path, b"").unwrap();
        assert!(Lease::take(&q).is_none(), "active .reclaim.<victim> must block takeover");
        assert_eq!(read_json::<RunnerLease>(&lock).unwrap().token, "victim-tok-xyz");

        // 2) Aged >= 30s orphan .reclaim.<victim_token> expires cleanly and takeover succeeds
        set_past_mtime(&reclaim_path, RECLAIM_ORPHAN_EXPIRY + Duration::from_secs(5));
        let taken = Lease::take(&q).expect("expired orphan .reclaim must allow takeover");
        assert!(!reclaim_path.exists(), ".reclaim lock file must be cleaned up");
        assert_ne!(read_json::<RunnerLease>(&lock).unwrap().token, "victim-tok-xyz");
        taken.release();

        // 3) Malicious victim token containing traversal characters uses safe hash filename
        let unsafe_name = reclaim_lock_filename("../escape:bad");
        assert!(!unsafe_name.contains("..") && !unsafe_name.contains('/') && !unsafe_name.contains(':'));

        let _ = std::fs::remove_dir_all(&root);
    }

    #[cfg(feature = "hdf5")]
    #[test]
    fn lease_beat_increments_seq_and_run_item_suppresses_post_loss_state_writes() {
        if std::env::var("NYX_TEST_SQ_BEAT_CHILD").as_deref() == Ok("1") {
            assert_eq!(lease_dead(), Duration::from_secs(1));
            let root = crate::path_guard::create_private_temp_dir("nyx-sq-beat").unwrap();
            let q = SharedQueue::new(&root);
            let lease = Lease::take(&q).expect("initial take");
            let lock = q.lease_path();
            assert_eq!(read_json::<RunnerLease>(&lock).unwrap().seq, 1);

            // Wait past scaled beat_interval (1s / 3 = 333ms) and beat -> seq increments atomically
            std::thread::sleep(Duration::from_millis(420));
            assert!(lease.beat());
            assert_eq!(read_json::<RunnerLease>(&lock).unwrap().seq, 2);

            // Prepare an item blocked in admit() while another worker steals the lease
            q.ensure_items_dir().unwrap();
            let id = "item_lost";
            let item_dir = q.item_dir(id);
            std::fs::create_dir_all(&item_dir).unwrap();
            let req = Request {
                id: id.into(),
                owner: "test".into(),
                session: None,
                priority: 1,
                label: "lost-lease-test".into(),
                targets: vec!["dfs".into()],
                stamp: "s".into(),
                submitted_ms: now_ms(),
                force: false,
                estimate: Some(Estimate {
                    bytes: 8_000_000_000,
                    bytes_with_margin: 8_000_000_000,
                    seconds: Some(10.0),
                    runs: 2,
                    extrapolated: false,
                    exponent: 1.5,
                }),
                from_pid: 1,
                save_fields: false,
                post_analyses: vec![],
                memory_wait_timeout_s: Some(10.0),
            };
            write_atomic(&item_dir.join("request.json"), &serde_json::to_vec(&req).unwrap(), q.file_mode()).unwrap();
            let item = q.item(id).expect("queued item");
            let opts = RunnerOptions {
                worker: PathBuf::from("nonexistent-worker"),
                idle_exit: Duration::from_secs(5),
                tick: Duration::from_millis(50),
                age: Duration::from_secs(60),
                probe: Arc::new(|| Some((16_000_000_000, 1_000_000_000))),
                history: Arc::new(History::default()),
            };

            let steal_lock = lock.clone();
            let steal_mode = q.file_mode();
            let thief = std::thread::spawn(move || {
                std::thread::sleep(Duration::from_millis(350));
                let foreign = RunnerLease {
                    version: 1,
                    pid: 123_456,
                    token: "thief-token".into(),
                    started_ms: now_ms(),
                    host_id: "other-host".into(),
                    boot_id: "b".into(),
                    uid: 1000,
                    pid_ns_inode: 0,
                    epoch: 1,
                    seq: 1,
                };
                write_atomic(&steal_lock, &serde_json::to_vec(&foreign).unwrap(), steal_mode).unwrap();
            });

            run_item(&q, &item, &opts, &lease);
            thief.join().unwrap();
            assert!(lease.is_lost(), "run_item must propagate lease_lost when beat() fails");
            let st: State = read_json(&item_dir.join("state.json")).expect("initial running state");
            assert_eq!(st.state, "running", "post-loss state.json write (cancelled/failed) must be suppressed");
            assert!(st.ended_ms.is_none(), "ended_ms must not be written after lease loss");

            let _ = std::fs::remove_dir_all(&root);
            return;
        }

        let exe = std::env::current_exe().unwrap();
        let out = std::process::Command::new(exe)
            .args([
                "--exact",
                "shared_queue::tests::lease_beat_increments_seq_and_run_item_suppresses_post_loss_state_writes",
                "--nocapture",
            ])
            .env("NYX_TEST_SQ_BEAT_CHILD", "1")
            .env("NYX_QUEUE_LEASE_DEAD_SECS", "1")
            .output()
            .unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    }
}
