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
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU32, AtomicU64, Ordering};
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
    /// Optional mesh metadata so queue coordinator can re-evaluate same-band RAM estimates after scout #1 completes
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub chain_key: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mesh_dim: Option<u8>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mesh_cells: Option<u64>,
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

/// Live telemetry for one active queue worker slot written to `<queue>/runner_status.json`.
#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct SlotStatus {
    pub id: String,
    pub owner: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub session: Option<String>,
    pub priority: u8,
    pub threads: usize,
    pub factor_threads: usize,
    pub reserved_ram_bytes: u64,
    pub live_rss_bytes: u64,
    pub fast_lane: bool,
}

/// Live multi-slot coordinator snapshot written atomically to `<queue>/runner_status.json` (`order.json` remains `Vec<String>`).
#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct RunnerStatus {
    pub active_slots: usize,
    pub max_slots: usize,
    pub active_threads: usize,
    pub thread_budget: usize,
    pub reserved_ram_bytes: u64,
    pub ram_budget_bytes: u64,
    pub fast_lane_active: bool,
    pub queue_depth: usize,
    #[serde(default)]
    pub slots: Vec<SlotStatus>,
    #[serde(default)]
    pub updated_ms: u64,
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
    pub chain_key: Option<String>,
    pub mesh_dim: Option<u8>,
    pub mesh_cells: Option<u64>,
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
            chain_key: n.chain_key.clone(),
            mesh_dim: n.mesh_dim,
            mesh_cells: n.mesh_cells,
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

    /// Reads the latest multi-slot coordinator status snapshot (`runner_status.json`), if present and safe.
    pub fn runner_status(&self) -> Option<RunnerStatus> {
        let p = self.root.join("runner_status.json");
        if !not_symlink(&p) {
            return None;
        }
        read_json(&p)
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
    /// Optional explicit override for maximum concurrent solver slots (`None` uses live `ResolvedComputePlan`).
    pub max_concurrent_solves: Option<usize>,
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
            max_concurrent_solves: None,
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

#[cfg(any(feature = "hdf5", test))]
fn fmt_gb(b: u64) -> String {
    format!("{:.1} GB", b as f64 / 1e9)
}

#[cfg(any(feature = "hdf5", test))]
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum RamAdmission {
    Admit,
    Wait,
    RefuseAbove(String),
}

/// Evaluates synchronous dual-inequality RAM admission against active slots:
/// 1) `sum(reserved) + need <= total * ceiling_fraction`
/// 2) `avail_ram.saturating_sub(sum(reserved - live_rss)) >= need`
#[cfg(any(feature = "hdf5", test))]
pub(crate) fn evaluate_ram_admission(
    active_slots_mem: &[(u64, u64)],
    need_bytes: u64,
    force: bool,
    ceiling_fraction: f64,
    probe_mem: Option<(u64, u64)>,
    runs: usize,
    extrapolated: bool,
) -> RamAdmission {
    if force || need_bytes == 0 {
        return RamAdmission::Admit;
    }
    let Some((total, avail)) = probe_mem else {
        return RamAdmission::Admit;
    };
    if (need_bytes as f64) > (total as f64) * crate::estimate::REFUSE_ABOVE {
        return RamAdmission::RefuseAbove(format!(
            "this solve needs about {} (from {} earlier run{}{}), more than this machine can hold ({} of memory in all), so it was not started; use a coarser mesh, or `force: true` to try anyway",
            fmt_gb(need_bytes),
            runs,
            if runs == 1 { "" } else { "s" },
            if extrapolated { ", extrapolated" } else { "" },
            fmt_gb(total)
        ));
    }
    let ram_cap = ((total as f64) * ceiling_fraction.clamp(0.1, 0.95)) as u64;
    let sum_reserved: u64 = active_slots_mem.iter().map(|&(res, _)| res).sum();
    let pending_growth: u64 = active_slots_mem.iter().map(|&(res, live)| res.saturating_sub(live)).sum();
    let fits_ceiling = sum_reserved.saturating_add(need_bytes) <= ram_cap;
    let fits_avail = avail.saturating_sub(pending_growth) >= need_bytes;
    if fits_ceiling && fits_avail {
        RamAdmission::Admit
    } else {
        RamAdmission::Wait
    }
}

#[cfg(feature = "hdf5")]
fn resolve_item_estimate(item: &Item, history: &History) -> Option<Estimate> {
    item.request.estimate.clone().or_else(|| {
        let ck = item.request.chain_key.as_deref()?;
        let dim = item.request.mesh_dim?;
        let cells = item.request.mesh_cells?;
        history.estimate_for_queue(ck, dim, cells)
    })
}

#[cfg(feature = "hdf5")]
const MAX_BACKFILL_JUMPS: usize = 3;

#[cfg(feature = "hdf5")]
struct SlotOutcome {
    id: String,
    dir: PathBuf,
    state: State,
    row: Option<crate::estimate::Row>,
}

#[cfg(feature = "hdf5")]
struct ActiveSlot {
    id: String,
    owner: String,
    session: Option<String>,
    priority: u8,
    threads: usize,
    factor_threads: usize,
    reserved_bytes: u64,
    live_rss: Arc<AtomicU64>,
    child_pid: Arc<AtomicU32>,
    demoted: bool,
    throttled: bool,
    fast_lane: bool,
    budget_tx: std::sync::mpsc::Sender<usize>,
    progress: Arc<femcore::progress::Progress>,
    handle: Option<std::thread::JoinHandle<()>>,
}

#[cfg(feature = "hdf5")]
fn wait_stranded_children_gracefully(q: &SharedQueue, lease: &Lease, file_mode: u32) -> bool {
    let items = q.items();
    let mut stranded: Vec<(PathBuf, State)> = Vec::new();
    let mut live_pids: Vec<u32> = Vec::new();
    for i in items {
        if matches!(i.state.as_ref().map(|s| s.state.as_str()), Some("running")) {
            let Ok(dir) = q.checked_item_dir(&i.request.id) else {
                continue;
            };
            let s = i.state.unwrap_or_default();
            if let Some(cpid) = s.child_pid.filter(|&p| p > 0 && is_pid_alive(p)) {
                live_pids.push(cpid);
            }
            stranded.push((dir, s));
        }
    }
    if !live_pids.is_empty() {
        let start = Instant::now();
        while start.elapsed() < Duration::from_secs(3) {
            if !lease.beat() {
                return false;
            }
            if live_pids.iter().all(|&p| !is_pid_alive(p)) {
                break;
            }
            std::thread::sleep(Duration::from_millis(100));
        }
    }
    for (dir, mut s) in stranded {
        if lease.is_lost() || !lease.beat() {
            return false;
        }
        s.state = "failed".into();
        s.ended_ms = Some(now_ms());
        s.error = Some(
            json!({ "code": "solver", "message": "the queue worker that was running this item stopped (it was ended, or the machine restarted); nothing else was affected. Submit it again" }),
        );
        write_state(&dir, &s, file_mode);
    }
    true
}

#[cfg(feature = "hdf5")]
fn terminate_all_slots_and_join(active_slots: &mut Vec<ActiveSlot>) {
    for slot in active_slots.iter() {
        slot.progress.cancel();
    }
    for slot in active_slots.drain(..) {
        if let Some(h) = slot.handle {
            let _ = h.join();
        }
    }
}

#[cfg(feature = "hdf5")]
fn reconcile_fast_lane_priorities(active_slots: &mut [ActiveSlot], fast_lane_active: bool) {
    if fast_lane_active {
        for s in active_slots.iter_mut() {
            if !s.fast_lane && s.priority >= 2 {
                let cpid = s.child_pid.load(Ordering::Relaxed);
                if cpid != 0 && !s.demoted {
                    crate::process::demote_child_priority(cpid);
                    s.demoted = true;
                }
            }
        }
    } else {
        let restore_solo = active_slots.len() == 1;
        for s in active_slots.iter_mut() {
            if s.demoted {
                let cpid = s.child_pid.load(Ordering::Relaxed);
                if cpid != 0 {
                    crate::process::restore_child_priority(cpid);
                }
                s.demoted = false;
            }
            if restore_solo && s.throttled {
                let _ = s.budget_tx.send(0);
                s.throttled = false;
            }
        }
    }
}

#[cfg(feature = "hdf5")]
fn drain_completed_slots(
    done_rx: &std::sync::mpsc::Receiver<SlotOutcome>,
    active_slots: &mut Vec<ActiveSlot>,
    in_flight: &mut BTreeSet<String>,
    memory_wait_since: &mut BTreeMap<String, Instant>,
    lease: &Lease,
    history: &History,
    file_mode: u32,
) -> bool {
    while let Ok(outcome) = done_rx.try_recv() {
        if let Some(pos) = active_slots.iter().position(|s| s.id == outcome.id) {
            let mut slot = active_slots.remove(pos);
            if let Some(h) = slot.handle.take() {
                let _ = h.join();
            }
        }
        in_flight.remove(&outcome.id);
        memory_wait_since.remove(&outcome.id);
        if lease.is_lost() || !lease.beat() {
            return false;
        }
        write_state(&outcome.dir, &outcome.state, file_mode);
        if let Some(row) = outcome.row {
            history.add(row);
            history.flush();
        }
    }
    true
}

#[cfg(feature = "hdf5")]
fn fail_item_with_error(dir: &Path, message: String, file_mode: u32) {
    write_state(
        dir,
        &State {
            state: "failed".into(),
            ended_ms: Some(now_ms()),
            runner_pid: std::process::id(),
            error: Some(json!({ "code": "invalid", "message": message })),
            ..State::default()
        },
        file_mode,
    );
}

#[cfg(feature = "hdf5")]
fn publish_status_files(
    q: &SharedQueue,
    waiting: &[&Item],
    active_slots: &[ActiveSlot],
    max_slots: usize,
    thread_budget: usize,
    ram_budget_bytes: u64,
    lease: &Lease,
) -> bool {
    if lease.is_lost() || !lease.beat() {
        return false;
    }
    let file_mode = q.file_mode();
    let ids: Vec<&str> = waiting.iter().map(|i| i.request.id.as_str()).collect();
    let _ = write_atomic(&q.root.join("order.json"), json!(ids).to_string().as_bytes(), file_mode);
    let status = RunnerStatus {
        active_slots: active_slots.len(),
        max_slots,
        active_threads: active_slots.iter().map(|s| s.threads).sum(),
        thread_budget,
        reserved_ram_bytes: active_slots.iter().map(|s| s.reserved_bytes).sum(),
        ram_budget_bytes,
        fast_lane_active: active_slots.iter().any(|s| s.fast_lane),
        queue_depth: waiting.len(),
        slots: active_slots
            .iter()
            .map(|s| SlotStatus {
                id: s.id.clone(),
                owner: s.owner.clone(),
                session: s.session.clone(),
                priority: s.priority,
                threads: s.threads,
                factor_threads: s.factor_threads,
                reserved_ram_bytes: s.reserved_bytes,
                live_rss_bytes: s.live_rss.load(Ordering::Relaxed),
                fast_lane: s.fast_lane,
            })
            .collect(),
        updated_ms: now_ms(),
    };
    let _ = write_atomic(
        &q.root.join("runner_status.json"),
        serde_json::to_vec(&status).unwrap_or_default().as_slice(),
        file_mode,
    );
    true
}

/// Executes one slot child synchronously without calling `lease.beat()` (coordinator owns the lease).
#[cfg(feature = "hdf5")]
#[allow(clippy::too_many_arguments)]
fn execute_slot(
    worker: &Path,
    dir: &Path,
    threads: usize,
    factor_threads: usize,
    progress: Arc<femcore::progress::Progress>,
    child_pid: Arc<AtomicU32>,
    live_rss: Arc<AtomicU64>,
    budget_rx: std::sync::mpsc::Receiver<usize>,
    lease_lost: Arc<AtomicBool>,
    file_mode: u32,
    beat_hook: Option<Lease>,
) -> Option<(State, Option<crate::estimate::Row>)> {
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
    let watcher = {
        let (progress, pid, stop, dir, lease_lost) =
            (progress.clone(), child_pid.clone(), stop.clone(), dir.to_path_buf(), Arc::clone(&lease_lost));
        std::thread::spawn(move || {
            let mut last = String::new();
            let mut written = Instant::now();
            while !stop.load(Ordering::SeqCst) {
                if let Some(ref l) = beat_hook {
                    if !l.beat() {
                        progress.cancel();
                        break;
                    }
                } else if lease_lost.load(Ordering::Acquire) {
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
                let key = format!("{}|{:?}|{}|{:?}", st.stage, st.fraction, st.log.len(), st.child_pid);
                if (key != last || written.elapsed() >= Duration::from_secs(1)) && !lease_lost.load(Ordering::Acquire) {
                    let _ = write_atomic(&dir.join("state.json"), json!(st).to_string().as_bytes(), file_mode);
                    last = key;
                    written = Instant::now();
                }
                std::thread::sleep(Duration::from_millis(100));
            }
        })
    };

    let env_overrides =
        [("NYX_THREADS", threads.max(1).to_string()), ("NYX_FACTOR_THREADS", factor_threads.max(1).to_string())];
    let base = progress.log();
    let outcome: Result<Value, Error> = (|| {
        let end = crate::worker::run_child(
            worker,
            dir,
            &env_overrides,
            Some(budget_rx),
            &mut |s| {
                if let Some(rss) = s.get("rss_bytes").and_then(Value::as_u64) {
                    live_rss.store(rss, Ordering::Relaxed);
                }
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
            &mut |p| child_pid.store(p, Ordering::SeqCst),
            &|| progress.is_cancelled() || lease_lost.load(Ordering::Acquire),
        )?;
        end.done.ok_or_else(|| Error::Solver(crate::worker::stopped_words(&end.status, &end.stderr)))
    })();

    stop.store(true, Ordering::SeqCst);
    let _ = watcher.join();
    if lease_lost.load(Ordering::Acquire) {
        return None;
    }

    let mut s = mk("failed", &progress, child_pid.load(Ordering::SeqCst));
    s.ended_ms = Some(now_ms());
    let mut row = None;
    match outcome {
        Ok(d) => {
            s.has_results = d["has_results"].as_bool() == Some(true);
            s.peak_working_set = d["peak_working_set"].as_u64();
            s.peak_commit = d["peak_commit"].as_u64();
            match d.get("error").filter(|e| !e.is_null()) {
                None => s.state = "done".into(),
                Some(e) => s.error = Some(e.clone()),
            }
            if let (Some(ws), true, Some(sz)) = (s.peak_working_set, s.state == "done", d.get("size")) {
                if let (Some(chain), Some(dim), Some(cells), Some(dofs)) =
                    (sz["chain"].as_str(), sz["dim"].as_u64(), sz["cells"].as_u64(), sz["dofs"].as_u64())
                {
                    row = Some(crate::estimate::Row {
                        chain: chain.into(),
                        dim: dim as u8,
                        cells,
                        dofs,
                        peak_working_set: ws,
                        peak_commit: s.peak_commit.unwrap_or(0),
                        seconds: sz["seconds"].as_f64().unwrap_or(0.0),
                    });
                }
            }
        }
        Err(Error::Cancelled) => s.state = "cancelled".into(),
        Err(e) => s.error = Some(json!({ "code": e.code(), "message": e.to_string() })),
    }
    Some((s, row))
}

#[cfg(all(feature = "hdf5", test))]
fn run_item(q: &SharedQueue, item: &Item, o: &RunnerOptions, lease: &Lease) -> bool {
    let Ok(dir) = q.checked_item_dir(&item.request.id) else {
        return !lease.is_lost();
    };
    let lease_lost = lease.lost_flag();
    if lease_lost.load(Ordering::Acquire) || !lease.beat() {
        return false;
    }
    let file_mode = q.file_mode();
    let progress = femcore::progress::Progress::new();
    write_state(
        &dir,
        &State {
            state: "running".into(),
            started_ms: Some(now_ms()),
            runner_pid: std::process::id(),
            ..State::default()
        },
        file_mode,
    );
    if let Some(est) = &item.request.estimate {
        let stop = Arc::new(AtomicBool::new(false));
        let beat_h = {
            let lease = lease.clone();
            let progress = progress.clone();
            let stop = stop.clone();
            std::thread::spawn(move || {
                while !stop.load(Ordering::SeqCst) {
                    if !lease.beat() {
                        progress.cancel();
                        break;
                    }
                    std::thread::sleep(Duration::from_millis(80));
                }
            })
        };
        let admit_res =
            crate::estimate::admit(est, item.request.force, &o.probe, &progress, item.request.memory_wait_timeout_s);
        stop.store(true, Ordering::SeqCst);
        let _ = beat_h.join();
        if let Err(e) = admit_res {
            if lease.is_lost() || !lease.beat() {
                return false;
            }
            fail_item_with_error(&dir, e.to_string(), file_mode);
            return true;
        }
    }
    let child_pid = Arc::new(AtomicU32::new(0));
    let live_rss = Arc::new(AtomicU64::new(0));
    let (_btx, brx) = std::sync::mpsc::channel::<usize>();
    let Some((s, row)) = execute_slot(
        &o.worker,
        &dir,
        femcore::par::threads(),
        femcore::par::factor_threads(),
        progress,
        child_pid,
        live_rss,
        brx,
        lease_lost.clone(),
        file_mode,
        Some(lease.clone()),
    ) else {
        return false;
    };
    if lease_lost.load(Ordering::Acquire) || !lease.beat() {
        return false;
    }
    if let Some(r) = row {
        o.history.add(r);
        o.history.flush();
    }
    write_state(&dir, &s, file_mode);
    true
}

/// Runs the queue of `workspace` across concurrent hardware-budgeted slots until it has been idle
/// for `idle_exit` or another queue worker takes the lease.
#[cfg(feature = "hdf5")]
pub fn run_queue(workspace: &Path, o: &RunnerOptions) -> Result<(), String> {
    let q = SharedQueue::new(workspace);
    let Some(mut lease) = Lease::take(&q) else { return Ok(()) };
    let file_mode = q.file_mode();
    if !wait_stranded_children_gracefully(&q, &lease, file_mode) {
        return Ok(());
    }

    let mut plan = nyx_store::compute::resolve_live_compute_plan().1;
    let mut served_class: BTreeMap<String, u64> = BTreeMap::new();
    let mut served_session: BTreeMap<(String, Option<String>), u64> = BTreeMap::new();
    let mut tick: u64 = 0;
    let mut idle_since = Instant::now();
    let mut idle_recal_tried = false;
    let mut active_slots: Vec<ActiveSlot> = Vec::new();
    let mut in_flight: BTreeSet<String> = BTreeSet::new();
    let mut memory_wait_since: BTreeMap<String, Instant> = BTreeMap::new();
    let (done_tx, done_rx) = std::sync::mpsc::channel::<SlotOutcome>();

    loop {
        if !lease.beat() {
            terminate_all_slots_and_join(&mut active_slots);
            return Ok(());
        }
        if !drain_completed_slots(
            &done_rx,
            &mut active_slots,
            &mut in_flight,
            &mut memory_wait_since,
            &lease,
            &o.history,
            file_mode,
        ) {
            terminate_all_slots_and_join(&mut active_slots);
            return Ok(());
        }
        let fl = active_slots.iter().any(|s| s.fast_lane);
        reconcile_fast_lane_priorities(&mut active_slots, fl);
        if active_slots.is_empty() {
            plan = nyx_store::compute::resolve_live_compute_plan().1;
        }
        let max_slots = o.max_concurrent_solves.unwrap_or(plan.max_concurrent_solves).max(1);
        let thread_budget = plan.single_job_threads.max(1);

        let items = q.items();
        for i in items.iter().filter(|i| i.state.is_none() && i.cancel_requested && !in_flight.contains(&i.request.id))
        {
            if !lease.beat() {
                terminate_all_slots_and_join(&mut active_slots);
                return Ok(());
            }
            memory_wait_since.remove(&i.request.id);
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
        for s in &active_slots {
            if let Ok(dir) = q.checked_item_dir(&s.id) {
                if dir.join("cancel").exists() {
                    s.progress.cancel();
                }
            }
        }

        let mut waiting: Vec<&Item> = items
            .iter()
            .filter(|i| i.state.is_none() && !i.cancel_requested && !i.held && !in_flight.contains(&i.request.id))
            .collect();
        let waiting_ids: BTreeSet<&str> = waiting.iter().map(|i| i.request.id.as_str()).collect();
        memory_wait_since.retain(|id, _| waiting_ids.contains(id.as_str()));

        let now = now_ms();
        waiting.sort_by_key(|i| {
            let waited = Duration::from_millis(now.saturating_sub(i.request.submitted_ms));
            (
                effective(i.priority, waited, o.age),
                served_class.get(&i.request.owner).copied().unwrap_or(0),
                served_session.get(&(i.request.owner.clone(), i.request.session.clone())).copied().unwrap_or(0),
                i.request.id.clone(),
            )
        });

        for i in items.iter().filter(|i| i.state.as_ref().is_some_and(State::is_finished)) {
            let ended = i.state.as_ref().and_then(|s| s.ended_ms).unwrap_or(now);
            if now.saturating_sub(ended) > KEEP_FINISHED.as_millis() as u64 {
                if let Ok(dir) = q.checked_item_dir(&i.request.id) {
                    let _ = std::fs::remove_dir_all(dir);
                }
            }
        }

        let probe_mem = (o.probe)();
        let ram_budget_bytes = probe_mem
            .map(|(total, _)| ((total as f64) * plan.memory_ceiling_fraction) as u64)
            .unwrap_or(plan.memory_budget_bytes);

        if !publish_status_files(&q, &waiting, &active_slots, max_slots, thread_budget, ram_budget_bytes, &lease) {
            terminate_all_slots_and_join(&mut active_slots);
            return Ok(());
        }

        if !waiting.is_empty() && !q.paused() {
            let mut launched_ids = BTreeSet::new();
            let mut skipped_for_ram = 0usize;
            for item in &waiting {
                if lease.is_lost() || !lease.beat() {
                    terminate_all_slots_and_join(&mut active_slots);
                    return Ok(());
                }
                let Ok(dir) = q.checked_item_dir(&item.request.id) else {
                    continue;
                };
                let cand_est = resolve_item_estimate(item, &o.history);
                if cand_est.is_none() && !item.request.force && !active_slots.is_empty() {
                    // Scout-First: unestimated solve waits for an empty machine to run at full solo threads.
                    break;
                }

                let need = cand_est.as_ref().map_or(0, |e| e.bytes_with_margin);
                let (runs, extrapolated) = cand_est.as_ref().map_or((0, false), |e| (e.runs, e.extrapolated));
                let active_mem: Vec<(u64, u64)> =
                    active_slots.iter().map(|s| (s.reserved_bytes, s.live_rss.load(Ordering::Relaxed))).collect();

                let can_normal_slot = active_slots.len() < max_slots;
                let waited = Duration::from_millis(now.saturating_sub(item.request.submitted_ms));
                let eff_prio = effective(item.priority, waited, o.age);
                let fast_lane_active = active_slots.iter().any(|s| s.fast_lane);
                let has_bg_slot = active_slots.iter().any(|s| !s.fast_lane && s.priority >= 2);
                let is_fast_lane =
                    !can_normal_slot && eff_prio == 1 && item.priority == 1 && !fast_lane_active && has_bg_slot;
                if !can_normal_slot && !is_fast_lane {
                    break;
                }

                let ceiling_frac = if is_fast_lane {
                    (plan.memory_ceiling_fraction + 0.05).min(0.92)
                } else {
                    plan.memory_ceiling_fraction
                };

                match evaluate_ram_admission(
                    &active_mem,
                    need,
                    item.request.force,
                    ceiling_frac,
                    probe_mem,
                    runs,
                    extrapolated,
                ) {
                    RamAdmission::RefuseAbove(msg) => {
                        fail_item_with_error(&dir, msg, file_mode);
                        launched_ids.insert(item.request.id.clone());
                        memory_wait_since.remove(&item.request.id);
                        continue;
                    }
                    RamAdmission::Wait => {
                        let wait_start = *memory_wait_since.entry(item.request.id.clone()).or_insert_with(Instant::now);
                        if let Ok(Some(limit_s)) =
                            crate::estimate::resolve_memory_wait_timeout(item.request.memory_wait_timeout_s, None)
                        {
                            if wait_start.elapsed() >= Duration::from_secs_f64(limit_s) {
                                let (total_now, free_now) = probe_mem.unwrap_or((0, 0));
                                fail_item_with_error(
                                    &dir,
                                    format!(
                                        "timed out after {limit_s:.3} s (timeout_s = {limit_s}) waiting for memory: need {} ({need} B), free {} ({free_now} B), total {} ({total_now} B); free memory, raise `memory_wait_timeout_s`, use a coarser mesh, or pass `force: true`",
                                        fmt_gb(need),
                                        fmt_gb(free_now),
                                        fmt_gb(total_now),
                                    ),
                                    file_mode,
                                );
                                launched_ids.insert(item.request.id.clone());
                                memory_wait_since.remove(&item.request.id);
                                continue;
                            }
                        }
                        skipped_for_ram += 1;
                        if skipped_for_ram > MAX_BACKFILL_JUMPS {
                            break;
                        }
                        continue;
                    }
                    RamAdmission::Admit => {}
                }

                let is_heavy = cand_est.is_none() || (ram_budget_bytes > 0 && need > (ram_budget_bytes * 55) / 100);
                let is_solo =
                    active_slots.is_empty() && (waiting.len().saturating_sub(launched_ids.len()) <= 1 || is_heavy);
                let (want_t, want_f) = if is_fast_lane {
                    let t = plan.slot_threads.clamp(2, 4).min(thread_budget);
                    (t, plan.slot_factor_threads.min(t).max(1))
                } else if is_solo {
                    (plan.single_job_threads, plan.single_job_factor_threads)
                } else {
                    if !active_slots.is_empty() {
                        let active_t: usize = active_slots.iter().map(|s| s.threads).sum();
                        if active_t.saturating_add(plan.slot_threads) > thread_budget {
                            for s in active_slots.iter_mut() {
                                if s.threads > plan.slot_threads {
                                    let _ = s.budget_tx.send(plan.slot_threads);
                                    s.throttled = true;
                                    s.threads = plan.slot_threads;
                                }
                            }
                        }
                    }
                    let active_t: usize = active_slots.iter().map(|s| s.threads).sum();
                    let rem_t = thread_budget.saturating_sub(active_t);
                    if rem_t == 0 && !active_slots.is_empty() {
                        break;
                    }
                    let t = if active_slots.is_empty() {
                        plan.slot_threads.min(thread_budget).max(1)
                    } else {
                        plan.slot_threads.min(rem_t).max(1)
                    };
                    (t, plan.slot_factor_threads.min(t).max(1))
                };

                if is_fast_lane {
                    for s in active_slots.iter_mut() {
                        if !s.fast_lane && s.priority >= 2 {
                            let cpid = s.child_pid.load(Ordering::Relaxed);
                            if cpid != 0 && !s.demoted {
                                crate::process::demote_child_priority(cpid);
                                s.demoted = true;
                            }
                            if s.threads > plan.slot_threads && !s.throttled {
                                let _ = s.budget_tx.send(plan.slot_threads);
                                s.throttled = true;
                                s.threads = plan.slot_threads;
                            }
                        }
                    }
                }

                tick += 1;
                served_class.insert(item.request.owner.clone(), tick);
                served_session.insert((item.request.owner.clone(), item.request.session.clone()), tick);
                memory_wait_since.remove(&item.request.id);
                in_flight.insert(item.request.id.clone());
                launched_ids.insert(item.request.id.clone());

                let progress = femcore::progress::Progress::new();
                write_state(
                    &dir,
                    &State {
                        state: "running".into(),
                        started_ms: Some(now_ms()),
                        runner_pid: std::process::id(),
                        ..State::default()
                    },
                    file_mode,
                );
                let child_pid = Arc::new(AtomicU32::new(0));
                let live_rss = Arc::new(AtomicU64::new(0));
                let (budget_tx, budget_rx) = std::sync::mpsc::channel::<usize>();
                let slot = ActiveSlot {
                    id: item.request.id.clone(),
                    owner: item.request.owner.clone(),
                    session: item.request.session.clone(),
                    priority: item.priority,
                    threads: want_t,
                    factor_threads: want_f,
                    reserved_bytes: need,
                    live_rss: Arc::clone(&live_rss),
                    child_pid: Arc::clone(&child_pid),
                    demoted: false,
                    throttled: false,
                    fast_lane: is_fast_lane,
                    budget_tx,
                    progress: Arc::clone(&progress),
                    handle: {
                        let worker = o.worker.clone();
                        let dir_c = dir.clone();
                        let id_c = item.request.id.clone();
                        let lease_lost = lease.lost_flag();
                        let done_tx = done_tx.clone();
                        Some(std::thread::spawn(move || {
                            if let Some((state, row)) = execute_slot(
                                &worker, &dir_c, want_t, want_f, progress, child_pid, live_rss, budget_rx, lease_lost,
                                file_mode, None,
                            ) {
                                let _ = done_tx.send(SlotOutcome { id: id_c, dir: dir_c, state, row });
                            }
                        }))
                    },
                };
                active_slots.push(slot);
                if cand_est.is_none() || is_fast_lane {
                    break;
                }
            }
            if !launched_ids.is_empty() {
                let remaining_waiting: Vec<&Item> =
                    waiting.iter().copied().filter(|i| !launched_ids.contains(&i.request.id)).collect();
                if !publish_status_files(
                    &q,
                    &remaining_waiting,
                    &active_slots,
                    max_slots,
                    thread_budget,
                    ram_budget_bytes,
                    &lease,
                ) {
                    terminate_all_slots_and_join(&mut active_slots);
                    return Ok(());
                }
            }
            idle_since = Instant::now();
        } else if !active_slots.is_empty() || !waiting.is_empty() {
            idle_since = Instant::now();
        } else {
            if !idle_recal_tried
                && idle_since.elapsed() >= Duration::from_secs(2)
                && std::env::var_os("NYX_NO_USER_CONFIG").is_none()
            {
                idle_recal_tried = true;
                if !maybe_idle_recalibrate(&q, &mut lease, &o.worker) {
                    return Ok(());
                }
            }
            if idle_since.elapsed() >= o.idle_exit {
                let _ = std::fs::remove_file(q.root.join("runner_status.json"));
                lease.release();
                if q.items().iter().any(|i| i.state.is_none() && !i.cancel_requested && !i.held) {
                    if let Some(again) = Lease::take(&q) {
                        lease = again;
                        idle_since = Instant::now();
                        continue;
                    }
                }
                return Ok(());
            }
        }

        if active_slots.is_empty() {
            std::thread::sleep(o.tick);
        } else {
            if let Ok(outcome) = done_rx.recv_timeout(o.tick) {
                if let Some(pos) = active_slots.iter().position(|s| s.id == outcome.id) {
                    let mut slot = active_slots.remove(pos);
                    if let Some(h) = slot.handle.take() {
                        let _ = h.join();
                    }
                }
                in_flight.remove(&outcome.id);
                memory_wait_since.remove(&outcome.id);
                if lease.is_lost() || !lease.beat() {
                    terminate_all_slots_and_join(&mut active_slots);
                    return Ok(());
                }
                write_state(&outcome.dir, &outcome.state, file_mode);
                if let Some(row) = outcome.row {
                    o.history.add(row);
                    o.history.flush();
                }
                idle_since = Instant::now();
            }
        }
    }
}

const IDLE_RECAL_ENV_SCRUB: &[&str] = &[
    "NYX_THREADS",
    "NYX_FACTOR_THREADS",
    "NYX_MAX_CONCURRENT_SOLVES",
    "NYX_MEMORY_FRACTION",
    "NYX_BW_KNEE_THREADS",
    "NYX_COMPUTE_MODE",
    "NYX_NO_CALIBRATE",
    "RAYON_NUM_THREADS",
    "OMP_NUM_THREADS",
];

fn idle_recal_attempt_needed(cal: &nyx_store::compute::BandwidthCalibration) -> bool {
    cal.confidence == nyx_store::compute::CalibrationConfidence::Noisy && cal.idle_recal_attempts < 3
}

fn merge_idle_recal_result(
    prefs: &mut nyx_store::compute::ComputePreferences,
    prev_attempts: u32,
    outcome: Option<nyx_store::compute::BandwidthCalibration>,
) {
    let next_attempts = prev_attempts.saturating_add(1);
    match outcome {
        Some(mut cal) => {
            cal.idle_recal_attempts = next_attempts;
            prefs.calibration = Some(cal);
        }
        None => {
            if let Some(cal) = prefs.calibration.as_mut() {
                cal.idle_recal_attempts = next_attempts;
            }
        }
    }
}

/// Runs at most one idle background recalibration if an earlier calibration was `Noisy`, attempts < 3,
/// the host is on AC power, and not running in CI. Returns `false` only if the queue lease was lost.
fn maybe_idle_recalibrate(q: &SharedQueue, lease: &mut Lease, worker: &Path) -> bool {
    use nyx_store::compute::{read_compute_preferences, write_compute_preferences, BandwidthCalibration};
    use nyx_store::hardware::{probe_hardware, PowerSource};

    if std::env::var_os("CI").is_some() || std::env::var_os("GITHUB_ACTIONS").is_some() {
        return true;
    }
    let Some(prefs) = read_compute_preferences() else {
        return true;
    };
    let Some(prev_cal) = prefs.calibration.as_ref() else {
        return true;
    };
    if !idle_recal_attempt_needed(prev_cal) {
        return true;
    }
    if probe_hardware().power_source != PowerSource::Ac || !worker.is_file() {
        return true;
    }
    if q.items().iter().any(|i| i.state.is_none() && !i.cancel_requested && !i.held) {
        return true;
    }

    let mut cmd = std::process::Command::new(worker);
    cmd.args(["--calibrate", "--json"])
        .stdin(std::process::Stdio::null())
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::null())
        .env("NYX_NO_USER_CONFIG", "1");
    for key in IDLE_RECAL_ENV_SCRUB {
        cmd.env_remove(key);
    }

    let prev_attempts = prev_cal.idle_recal_attempts;
    let Ok(mut child) = cmd.spawn() else {
        let mut updated = read_compute_preferences().unwrap_or(prefs);
        merge_idle_recal_result(&mut updated, prev_attempts, None);
        let _ = write_compute_preferences(Some(&updated));
        return true;
    };

    let stdout_handle = child.stdout.take().map(|mut s| {
        std::thread::spawn(move || {
            let mut buf = Vec::new();
            let _ = std::io::Read::read_to_end(&mut s, &mut buf);
            buf
        })
    });

    let deadline = Instant::now() + Duration::from_secs(10);
    let mut parsed: Option<BandwidthCalibration> = None;
    loop {
        if lease.is_lost() || !lease.beat() {
            let _ = child.kill();
            let _ = child.wait();
            return false;
        }
        if q.items().iter().any(|i| i.state.is_none() && !i.cancel_requested && !i.held) || Instant::now() >= deadline {
            let _ = child.kill();
            let _ = child.wait();
            break;
        }
        match child.try_wait() {
            Ok(Some(status)) => {
                if status.success() {
                    if let Some(h) = stdout_handle {
                        if let Ok(bytes) = h.join() {
                            parsed = serde_json::from_slice::<BandwidthCalibration>(&bytes).ok();
                        }
                    }
                }
                break;
            }
            Ok(None) => std::thread::sleep(Duration::from_millis(200)),
            Err(_) => {
                let _ = child.kill();
                let _ = child.wait();
                break;
            }
        }
    }

    let mut updated = read_compute_preferences().unwrap_or(prefs);
    merge_idle_recal_result(&mut updated, prev_attempts, parsed);
    let _ = write_compute_preferences(Some(&updated));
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
                chain_key: None,
                mesh_dim: None,
                mesh_cells: None,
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
                max_concurrent_solves: None,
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

    #[test]
    fn dual_inequality_ram_admission_guards_ceiling_and_pending_growth() {
        let gib = 1024 * 1024 * 1024u64;
        // 32 GB total, 20 GB free, 85% ceiling (27.2 GB)
        // Active slot reserved 12 GB but only at 2 GB live RSS -> 10 GB pending growth!
        // Effective free headroom = 20 - 10 = 10 GB.
        let active = vec![(12 * gib, 2 * gib)];
        // Needs 9 GB -> sum(12 + 9 = 21 <= 27.2) AND (20 - 10 = 10 >= 9) -> Admit!
        assert_eq!(
            evaluate_ram_admission(&active, 9 * gib, false, 0.85, Some((32 * gib, 20 * gib)), 2, false),
            RamAdmission::Admit
        );
        // Needs 11 GB -> fails live pending growth check (10 < 11) -> Wait!
        assert_eq!(
            evaluate_ram_admission(&active, 11 * gib, false, 0.85, Some((32 * gib, 20 * gib)), 2, false),
            RamAdmission::Wait
        );
        // Needs 16 GB with 24 GB free -> fails ceiling (12 + 16 = 28 > 27.2) -> Wait!
        assert_eq!(
            evaluate_ram_admission(&active, 16 * gib, false, 0.85, Some((32 * gib, 24 * gib)), 2, false),
            RamAdmission::Wait
        );
        // Needs 30 GB on 32 GB machine -> exceeds 90% REFUSE_ABOVE -> RefuseAbove!
        assert!(matches!(
            evaluate_ram_admission(&[], 30 * gib, false, 0.85, Some((32 * gib, 30 * gib)), 2, false),
            RamAdmission::RefuseAbove(_)
        ));
        // Forced bypasses refusal
        assert_eq!(
            evaluate_ram_admission(&active, 30 * gib, true, 0.85, Some((32 * gib, gib)), 2, false),
            RamAdmission::Admit
        );
    }

    #[test]
    fn idle_recalibration_guard_respects_confidence_and_attempt_cap() {
        use nyx_store::compute::{BandwidthCalibration, CalibrationConfidence, ComputePreferences};
        use nyx_store::hardware::PowerSource;

        let make_cal = |confidence, attempts| BandwidthCalibration {
            schema_version: 1,
            hardware_fingerprint: "fp".into(),
            calibrated_at_unix_s: 1,
            power_source: PowerSource::Ac,
            confidence,
            jitter_cv: 0.05,
            bw_knee_threads: 4,
            bw_peak_gbps: 20.0,
            curve: vec![],
            idle_recal_attempts: attempts,
        };

        assert!(idle_recal_attempt_needed(&make_cal(CalibrationConfidence::Noisy, 0)));
        assert!(idle_recal_attempt_needed(&make_cal(CalibrationConfidence::Noisy, 2)));
        assert!(!idle_recal_attempt_needed(&make_cal(CalibrationConfidence::Noisy, 3)));
        assert!(!idle_recal_attempt_needed(&make_cal(CalibrationConfidence::High, 0)));

        let mut prefs = ComputePreferences {
            calibration: Some(make_cal(CalibrationConfidence::Noisy, 1)),
            ..ComputePreferences::default()
        };
        merge_idle_recal_result(&mut prefs, 1, None);
        assert_eq!(prefs.calibration.as_ref().unwrap().idle_recal_attempts, 2);

        merge_idle_recal_result(&mut prefs, 2, Some(make_cal(CalibrationConfidence::High, 0)));
        assert_eq!(prefs.calibration.as_ref().unwrap().confidence, CalibrationConfidence::High);
        assert_eq!(prefs.calibration.as_ref().unwrap().idle_recal_attempts, 3);
        assert!(!idle_recal_attempt_needed(prefs.calibration.as_ref().unwrap()));
    }
}
