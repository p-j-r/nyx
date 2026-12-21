// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! nyx-mcp: a Model Context Protocol server over stdio for nyx. Newline-delimited JSON-RPC 2.0 on stdin/stdout, logs on stderr.
//! No async runtime and no SDK: the protocol surface nyx needs is five methods. Since S7 (ADR 94) the server offers four tools, not one per engine
//! command: `script_run`, `script_wait`, `script_check` and `api`. The server holds one `nyx_engine::Engine` and one script kernel
//! (`nyx_script::kernel`, created at the first script, so `initialize` and `tools/list` start no process): the agent writes Python that calls the
//! engine commands and only what the script prints or returns comes back. What a host does is stored as a workflow of the workspace folder
//! (origin `ai`), so the person sees it in the window's dashboard, with the script that made each run.
//!
//! Reading and waiting (L1, ADR 97): a reader thread takes the lines of stdin, so the server sees a host's newer request or a cancellation while
//! a script is waiting for a solve. The script itself runs in its own worker process and the engine and the kernel stay on the main thread:
//! a wait is made of slices of 200 ms (`Kernel::wait` with a short wait), and between two slices the server looks at what arrived. A `script_run`
//! or `script_wait` that arrives answers the waiting call `running` at once (the host that sent it gave up on it) and is then served; a
//! `notifications/cancelled` for the waiting call stops the wait and sends no answer; `ping` and `tools/list` are answered during a wait. A wait is
//! never longer than `--max-wait` (default 90 s) whatever the call asked: a host's tool timeout is often 180 s or less.
use std::collections::hash_map::RandomState;
use std::collections::{BTreeMap, HashSet, VecDeque};
use std::hash::{BuildHasher, Hasher};
use std::io::{BufRead, Write};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

use nyx_engine::commands::Access;
use nyx_engine::guide::{self, SERVER_INSTRUCTIONS};
use nyx_engine::Engine;
use nyx_script::kernel::{Kernel, RunError, Step};
use nyx_script::{stubs, Limits, Options};
use ruff_python_ast::visitor::{self, Visitor};
use ruff_python_ast::{Expr, Stmt};
use serde_json::{json, Value};

pub const NAME: &str = "nyx-mcp";
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
/// Protocol revisions this server speaks, newest first. It answers `initialize` with the client's if listed, else the newest.
pub const PROTOCOLS: &[&str] = &["2025-06-18", "2025-03-26", "2024-11-05"];
/// How long `script_run` and `script_wait` give a script before answering `running`, and the most they may be asked to.
pub const DEFAULT_WAIT_S: f64 = 25.0;
/// The longest wait unless `--max-wait` says otherwise. Hosts end a tool call after 60 to 180 s (Antigravity: 180 s); an answer `running` is cheap,
/// a call the host gave up on is not (L1).
pub const MAX_WAIT_S: f64 = 90.0;
/// The most `--max-wait` may name.
pub const LIMIT_WAIT_S: f64 = 900.0;
/// A wait is made of slices of this length; between two the server looks at what the host sent.
const SLICE: Duration = Duration::from_millis(200);
/// A call that carries a progress token gets a `notifications/progress` this often while it waits (some hosts restart their timeout on it).
const PROGRESS_EVERY: Duration = Duration::from_secs(5);
/// A script's value is cut past this many bytes of JSON: the point of a script is that fields stay in the engine.
pub const MAX_VALUE_BYTES: usize = 48 << 10;
/// Maximum cumulative bytes of printed lines retained across a script's execution slices.
pub const MCP_OUTPUT_BYTES: usize = 64 << 10;
/// Maximum accepted JSON-RPC line length on stdin (16 MiB).
pub const MAX_LINE_BYTES: usize = 16 * 1024 * 1024;
/// Maximum number of requests accepted in a single JSON-RPC batch array.
pub const MAX_BATCH_LEN: usize = 32;
/// Bounded reader-to-server channel and backlog capacity.
pub const CHANNEL_CAP: usize = 256;
/// Maximum number of concurrent isolated MCP sessions (`"default"` plus named sessions).
pub const MAX_SESSIONS: usize = 32;
/// Idle timeout before inactive non-`"default"` sessions are reaped.
pub const SESSION_IDLE_TTL: Duration = Duration::from_secs(3600);

fn default_dir() -> PathBuf {
    nyx_script::mcp_dir()
}

/// The folder the file arguments of a script's commands must lie in by default when `--root` is omitted: `--dir` (never raw `~/Documents/*`).
fn default_root(dir: &Path) -> PathBuf {
    dir.to_path_buf()
}

fn tools(max_wait: f64) -> Value {
    let default = DEFAULT_WAIT_S.min(max_wait);
    let wait = json!({ "type": "number", "maximum": max_wait, "description": format!("seconds to let the script run before answering `running` (default {default}, at most {max_wait}: a longer value is cut to it; script_wait continues, so keep it under your host's tool timeout)") });
    let session = json!({ "type": "string", "default": "default", "description": "isolated session name (each session has its own engine project, script REPL variables, and workspace folder; default \"default\")" });
    json!([
        {
            "name": "script_run", "title": "Run a script",
            "description": "Runs a Python script that calls the nyx engine commands as nyx.<command>(name=value, ...) and answers {status, value, printed, calls, nyx}. `value` is the script's last expression, `printed` what it printed: print the numbers you need, fields stay in the engine. Variables and functions stay from one call to the next. The script is checked before it runs. status `running` means a solve is still going: call script_wait. Read api first.",
            "inputSchema": { "type": "object", "properties": {
                "source": { "type": "string", "description": "the script text" },
                "path": { "type": "string", "description": "the name of a script saved in the workspace instead of `source` (letters, digits, - and _)" },
                "params": { "type": "object", "description": "values for the script, which reads them as the dict `params`" },
                "wait_s": wait,
                "allow_destructive": { "type": "boolean", "description": "allow project_new, project_load, project_open, store_open, open_results and remove_* (they discard the project or a part of it); ask the person first" },
                "save_as": { "type": "string", "description": "also save `source` in the workspace under this name, to run again with `path`" },
                "reset_session": { "type": "boolean", "description": "clear the script session's variables and functions before running (or without `source`/`path` to reset alone); the engine project and results are kept" },
                "atomic": { "type": "boolean", "description": "rollback project/VM edits on error unless a solve, mesh, or disk export starts (default false)" },
                "session": session
            } },
            "annotations": { "title": "Run a script", "readOnlyHint": false, "destructiveHint": false, "idempotentHint": false, "openWorldHint": false }
        },
        {
            "name": "script_wait", "title": "Continue or cancel a waiting script",
            "description": "Continues the script that script_run left `running` (a solve or a convergence check was still going) and answers like script_run. With cancel true it abandons the script instead: its job is cancelled and the variables of the scripts that finished stay.",
            "inputSchema": { "type": "object", "properties": { "wait_s": wait, "cancel": { "type": "boolean", "description": "abandon the waiting script" }, "session": session } },
            "annotations": { "title": "Continue or cancel a waiting script", "readOnlyHint": false, "destructiveHint": false, "idempotentHint": false, "openWorldHint": false }
        },
        {
            "name": "script_check", "title": "Check a script",
            "description": "Parses and type-checks a script against the nyx commands and the variables of the session and runs nothing: a misspelled command or argument, a missing argument, a syntax error, a branch on a value of a traced function. Answers {status: ok} or the error with its line.",
            "inputSchema": { "type": "object", "properties": { "source": { "type": "string", "description": "the script text" }, "path": { "type": "string", "description": "the name of a saved script instead of `source`" }, "session": session } },
            "annotations": { "title": "Check a script", "readOnlyHint": true, "destructiveHint": false, "idempotentHint": true, "openWorldHint": false }
        },
        {
            "name": "api", "title": "The nyx API",
            "description": "Read this first. Without arguments: how to work with nyx. `topic` is a guide (nyx-instructions, geometry, optical-modes, cqed, phononics-mems, optimization-uq, troubleshooting) or `commands` (every command with its title). `command` is one command with its Python signature, its documentation and its arguments.",
            "inputSchema": { "type": "object", "properties": {
                "topic": { "type": "string", "enum": ["nyx-instructions", "geometry", "optical-modes", "cqed", "phononics-mems", "optimization-uq", "troubleshooting", "commands"], "description": "which guide; omit for nyx-instructions" },
                "command": { "type": "string", "description": "a command name, e.g. add_rect" }
            } },
            "annotations": { "title": "The nyx API", "readOnlyHint": true, "destructiveHint": false, "idempotentHint": true, "openWorldHint": false }
        }
    ])
}

/// A short id for this process: the session a result belongs to.
fn session_id() -> String {
    let t = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0);
    format!(
        "s_{:08x}",
        (t ^ ((std::process::id() as u128) << 20)) as u32
    )
}

const WINDOWS_RESERVED_NAMES: &[&str] = &[
    "con", "prn", "aux", "nul", "com1", "com2", "com3", "com4", "com5", "com6", "com7", "com8",
    "com9", "lpt1", "lpt2", "lpt3", "lpt4", "lpt5", "lpt6", "lpt7", "lpt8", "lpt9",
];

fn is_windows_reserved_stem(s: &str) -> bool {
    WINDOWS_RESERVED_NAMES.contains(&s.to_ascii_lowercase().as_str())
}

fn is_symlink_or_reparse(meta: &std::fs::Metadata) -> bool {
    if meta.file_type().is_symlink() {
        return true;
    }
    #[cfg(windows)]
    {
        use std::os::windows::fs::MetadataExt;
        const FILE_ATTRIBUTE_REPARSE_POINT: u32 = 0x0400;
        if (meta.file_attributes() & FILE_ATTRIBUTE_REPARSE_POINT) != 0 {
            return true;
        }
    }
    false
}

fn reject_symlink_path(path: &Path, label: &str, expect_dir: Option<bool>) -> Result<(), String> {
    match std::fs::symlink_metadata(path) {
        Ok(meta) => {
            if is_symlink_or_reparse(&meta) {
                return Err(format!("refusing symlink for {label}"));
            }
            if expect_dir == Some(true) && !meta.is_dir() {
                return Err(format!("{label} is not a folder"));
            }
            if expect_dir == Some(false) && !meta.is_file() {
                return Err(format!("{label} is not a regular file"));
            }
            Ok(())
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(e) => Err(format!("cannot inspect {label}: {e}")),
    }
}

fn write_script_atomic(target: &Path, content: &str) -> Result<(), String> {
    static TEMP_SEQ: AtomicU64 = AtomicU64::new(0);
    let base = target.file_name().unwrap_or_default().to_string_lossy();
    let pid = std::process::id();
    let mut created: Option<(PathBuf, std::fs::File)> = None;
    for _ in 0..64 {
        let seq = TEMP_SEQ.fetch_add(1, Ordering::Relaxed);
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or(0);
        let mut h = RandomState::new().build_hasher();
        h.write_u32(pid);
        h.write_u64(seq);
        h.write_u128(nanos);
        let tok = h.finish();
        let tmp = target.with_file_name(format!(".{base}.tmp.{pid}.{seq}.{tok:016x}"));
        let mut opts = std::fs::OpenOptions::new();
        opts.write(true).create_new(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            opts.mode(0o600);
        }
        match opts.open(&tmp) {
            Ok(file) => {
                created = Some((tmp, file));
                break;
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(format!("cannot save the script: {e}")),
        }
    }
    let Some((tmp, mut file)) = created else {
        return Err("cannot save the script: could not allocate temporary file".to_string());
    };
    let write_res = (|| -> std::io::Result<()> {
        file.write_all(content.as_bytes())?;
        file.flush()?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            file.set_permissions(std::fs::Permissions::from_mode(0o600))?;
        }
        Ok(())
    })();
    drop(file);
    if let Err(e) = write_res {
        let _ = std::fs::remove_file(&tmp);
        return Err(format!("cannot save the script: {e}"));
    }
    std::fs::rename(&tmp, target).map_err(|e| {
        let _ = std::fs::remove_file(&tmp);
        format!("cannot save the script: {e}")
    })
}

/// A saved script's file stem: letters, digits, `-` and `_`, with `.nys` allowed and dropped; nothing that names a folder, starts with `.`, or is a Windows reserved device name.
fn script_stem(name: &str) -> Result<String, String> {
    if name.starts_with('.') {
        return Err(format!(
            "`{name}` is not a script name: cannot start with `.`"
        ));
    }
    let stem = name.strip_suffix(".nys").unwrap_or(name);
    if stem.is_empty()
        || stem.starts_with('.')
        || stem.len() > 80
        || !stem
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || c == '-' || c == '_')
    {
        return Err(format!("`{name}` is not a script name: letters, digits, - and _ (the file is scripts/<name>.nys of the workspace)"));
    }
    if is_windows_reserved_stem(stem) {
        return Err(format!(
            "`{name}` is a reserved script name and cannot be used"
        ));
    }
    Ok(stem.to_string())
}

/// A value too long for a model's context is replaced by its start and its size.
fn cap_value(v: Value) -> Value {
    let s = v.to_string();
    if s.len() <= MAX_VALUE_BYTES {
        return v;
    }
    let mut end = 2000;
    while !s.is_char_boundary(end) {
        end -= 1;
    }
    json!({ "truncated": true, "bytes": s.len(), "head": &s[..end], "hint": "print the numbers you need from the script instead of returning a table" })
}

/// What the reader thread took from stdin.
#[derive(Debug)]
pub enum Incoming {
    Msg(Value),
    /// a line that is not JSON or invalid UTF-8: answered with a parse error
    Bad(String),
    /// a line that exceeded `MAX_LINE_BYTES`: answered with an invalid-request error
    TooLarge(usize),
}

#[derive(Debug, PartialEq, Eq)]
pub enum BoundedLine {
    Eof,
    Line(String),
    Bad(String),
    TooLarge(usize),
}

pub fn read_bounded_line<R: BufRead>(
    reader: &mut R,
    max_bytes: usize,
) -> std::io::Result<BoundedLine> {
    let mut buf_out = Vec::new();
    let mut oversized_len: Option<usize> = None;
    loop {
        let avail = match reader.fill_buf() {
            Ok(b) => b,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        };
        if avail.is_empty() {
            return Ok(if let Some(n) = oversized_len {
                BoundedLine::TooLarge(n)
            } else if buf_out.is_empty() {
                BoundedLine::Eof
            } else {
                while buf_out.last() == Some(&b'\r') {
                    buf_out.pop();
                }
                match String::from_utf8(buf_out) {
                    Ok(s) => BoundedLine::Line(s),
                    Err(e) => BoundedLine::Bad(format!("invalid UTF-8: {e}")),
                }
            });
        }
        if let Some(nl) = avail.iter().position(|&b| b == b'\n') {
            let consume = nl + 1;
            let res = if let Some(n) = oversized_len {
                BoundedLine::TooLarge(n.saturating_add(nl))
            } else if buf_out.len().saturating_add(nl) > max_bytes {
                BoundedLine::TooLarge(buf_out.len().saturating_add(nl))
            } else {
                buf_out.extend_from_slice(&avail[..nl]);
                while buf_out.last() == Some(&b'\r') {
                    buf_out.pop();
                }
                match String::from_utf8(buf_out) {
                    Ok(s) => BoundedLine::Line(s),
                    Err(e) => BoundedLine::Bad(format!("invalid UTF-8: {e}")),
                }
            };
            reader.consume(consume);
            return Ok(res);
        }
        let n = avail.len();
        if let Some(ref mut total) = oversized_len {
            *total = total.saturating_add(n);
        } else if buf_out.len().saturating_add(n) > max_bytes {
            let total = buf_out.len().saturating_add(n);
            buf_out = Vec::new();
            oversized_len = Some(total);
        } else {
            buf_out.extend_from_slice(avail);
        }
        reader.consume(n);
    }
}

pub fn overload_reply(rejected: &Incoming) -> Option<Value> {
    let id = match rejected {
        Incoming::Msg(v) if v.is_array() => Value::Null,
        Incoming::Msg(v) => match v.get("id") {
            Some(id) if !id.is_null() => id.clone(),
            _ => return None,
        },
        Incoming::Bad(_) | Incoming::TooLarge(_) => Value::Null,
    };
    Some(json!({
        "jsonrpc": "2.0",
        "id": id,
        "error": { "code": -32001, "message": format!("server overloaded: request queue full (limit {CHANNEL_CAP})") }
    }))
}

pub fn pump_reader<R: BufRead, F: FnMut(&Value) -> bool>(
    reader: &mut R,
    tx: &mpsc::SyncSender<Incoming>,
    max_line_bytes: usize,
    mut on_overload: F,
) {
    loop {
        let m = match read_bounded_line(reader, max_line_bytes) {
            Ok(BoundedLine::Eof) | Err(_) => break,
            Ok(BoundedLine::Line(line)) => {
                if line.trim().is_empty() {
                    continue;
                }
                match serde_json::from_str::<Value>(&line) {
                    Ok(v) => Incoming::Msg(v),
                    Err(e) => Incoming::Bad(e.to_string()),
                }
            }
            Ok(BoundedLine::Bad(e)) => Incoming::Bad(e),
            Ok(BoundedLine::TooLarge(n)) => Incoming::TooLarge(n),
        };
        match tx.try_send(m) {
            Ok(()) => {}
            Err(mpsc::TrySendError::Full(rejected)) => {
                if let Some(err) = overload_reply(&rejected) {
                    if !on_overload(&err) {
                        break;
                    }
                }
            }
            Err(mpsc::TrySendError::Disconnected(_)) => break,
        }
    }
}

/// Takes the lines of stdin on a thread of its own, so the main loop can look at them while a script waits.
fn spawn_reader() -> mpsc::Receiver<Incoming> {
    let (tx, rx) = mpsc::sync_channel(CHANNEL_CAP);
    std::thread::spawn(move || {
        let stdin = std::io::stdin();
        let mut locked = stdin.lock();
        pump_reader(&mut locked, &tx, MAX_LINE_BYTES, send);
    });
    rx
}

/// One line on stdout. The reader of the lines and the main loop both answer, so a line is written under the lock of stdout. `false`: the host went away.
fn send(v: &Value) -> bool {
    let out = std::io::stdout();
    let mut o = out.lock();
    writeln!(o, "{v}").and_then(|_| o.flush()).is_ok()
}

/// The text a request id (or the `requestId` of a cancellation) is matched by.
fn key_of(v: &Value) -> Option<String> {
    (!v.is_null()).then(|| v.to_string())
}

/// What `drive` starts with.
enum Go {
    Run {
        name: String,
        src: String,
        params: Option<Value>,
        allow: bool,
        atomic: bool,
    },
    Wait,
}

/// What the host sent while a call waited.
#[derive(Default)]
pub struct Pumped {
    /// a `script_run` or `script_wait` is next in line: the host has given up on the call that waits
    pub newer: bool,
    /// the host cancelled the call that waits
    pub cancelled: bool,
}

/// Validates the optional `session` name argument (default `"default"`).
pub fn session_name(args: &Value) -> Result<String, String> {
    let Some(v) = args.get("session").filter(|v| !v.is_null()) else {
        return Ok("default".to_string());
    };
    let Some(s) = v.as_str() else {
        return Err("`session` must be a non-empty string".to_string());
    };
    if s.is_empty()
        || s.len() > 80
        || s.starts_with('.')
        || s == "."
        || s.contains("..")
        || s.contains('/')
        || s.contains('\\')
        || !s
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || c == '-' || c == '_')
        || is_windows_reserved_stem(s)
    {
        return Err(format!(
            "invalid session name `{s}`: must be non-empty letters, digits, `-` or `_` (no `/`, `\\`, `..`, leading `.`, or reserved device names)"
        ));
    }
    Ok(s.to_string())
}

pub struct McpSession {
    name: String,
    engine: Engine,
    kernel: Option<Kernel>,
    dir: PathBuf,
    root: PathBuf,
    extra_roots: Vec<PathBuf>,
    id: String,
    /// counts the scripts that ran a command in this session, so a host can tell that something moved
    revision: u64,
    last_used: Instant,
    printed_bytes: usize,
    printed_truncated: bool,
}

impl McpSession {
    #[allow(clippy::too_many_arguments)]
    fn new(
        name: &str,
        dir: PathBuf,
        root: PathBuf,
        extra_roots: Vec<PathBuf>,
        queue: PathBuf,
        base_id: &str,
        now: Instant,
        shared_library: Option<(
            std::sync::Arc<nyx_engine::facade::material::Library>,
            String,
        )>,
    ) -> McpSession {
        let mut engine = match shared_library {
            Some((lib, hash)) => Engine::with_base_library(lib, hash),
            None => Engine::new(),
        };
        engine.set_workspace(dir.clone(), true);
        engine.set_owner("ai"); // its requests queue behind a person's at the same priority (ADR 87)
        engine.set_session(name); // per-session SEC-08 authorization & visibility scoping within the shared workspace queue
        engine.set_self_as_worker(true); // solves run in a child process: running out of memory fails the job, not the server (ADR 86)
        engine.lock_worker_isolation(); // refuse isolate=false, shared=false, and force=true from untrusted MCP scripts
        engine.set_history_file(&queue.join("solve_history.jsonl")); // learn RAM estimates across the unified workspace queue
                                                                     // one queue with the window: solves are run by the queue worker of that folder, in order, whoever asked (Q3, ADR 95)
        engine.set_shared_queue(&queue, true);
        let id = if name == "default" {
            base_id.to_string()
        } else {
            format!("{base_id}:{name}")
        };
        McpSession {
            name: name.to_string(),
            engine,
            kernel: None,
            dir,
            root,
            extra_roots,
            id,
            revision: 0,
            last_used: now,
            printed_bytes: 0,
            printed_truncated: false,
        }
    }

    pub fn is_busy(&self) -> bool {
        self.kernel.as_ref().is_some_and(|k| k.waiting().is_some())
            || !self.engine.jobs().running().is_empty()
    }

    fn header(&self) -> Value {
        let hash = self.engine.stamp();
        json!({
            "session": self.id,
            "session_name": self.name,
            "revision": self.revision,
            "project_hash": hash.get(..16).unwrap_or(&hash)
        })
    }

    fn ensure_kernel(&mut self) -> Result<&mut Kernel, String> {
        if self.kernel.is_none() {
            // the path guard wants its folder to exist; the workspace is made here the first time a script needs it
            for d in [&self.dir, &self.root]
                .into_iter()
                .chain(self.extra_roots.iter())
            {
                std::fs::create_dir_all(d)
                    .map_err(|e| format!("cannot create workspace directory: {e}"))?;
            }
            // what a script prints and returns is what costs a model's context: a smaller cap than a person's `nyx run`
            let limits = Limits {
                output_bytes: MCP_OUTPUT_BYTES,
                ..Limits::default()
            };
            let mut kernel = Kernel::new(&self.engine, limits, Options::new(self.root.clone()))?;
            if !self.extra_roots.is_empty() {
                kernel.set_extra_roots(self.extra_roots.clone());
            }
            self.kernel = Some(kernel);
        }
        Ok(self.kernel.as_mut().expect("the kernel was just made"))
    }

    fn scripts_dir(&self) -> PathBuf {
        self.dir.join("scripts")
    }
}

pub struct Server {
    pub sessions: BTreeMap<String, McpSession>,
    session_idle_ttl: Duration,
    shared_library: (
        std::sync::Arc<nyx_engine::facade::material::Library>,
        String,
    ),
    dir: PathBuf,
    root: PathBuf,
    root_explicit: bool,
    queue: PathBuf,
    read_only: bool,
    proto: &'static str,
    base_session_id: String,
    /// the longest wait of a call (`--max-wait`)
    max_wait: f64,
    /// what the reader thread took, the messages that wait their turn, the requests the host cancelled before their turn, and whether stdin ended
    rx: mpsc::Receiver<Incoming>,
    pub backlog: VecDeque<Incoming>,
    pub cancelled: HashSet<String>,
    eof: bool,
    /// the `tools/call` being served: its id, its progress token, and the notes its answer carries
    current: Option<String>,
    token: Option<Value>,
    note: Option<String>,
    /// the host cancelled the call being served: it gets no answer
    suppress: bool,
}

impl Server {
    pub fn new(
        dir: PathBuf,
        root: PathBuf,
        queue: PathBuf,
        max_wait: f64,
        rx: mpsc::Receiver<Incoming>,
    ) -> Server {
        Self::with_idle_ttl(dir, root, queue, max_wait, rx, SESSION_IDLE_TTL)
    }

    pub fn with_idle_ttl(
        dir: PathBuf,
        root: PathBuf,
        queue: PathBuf,
        max_wait: f64,
        rx: mpsc::Receiver<Incoming>,
        session_idle_ttl: Duration,
    ) -> Server {
        let root_explicit = root != dir;
        Self::with_root_explicit(
            dir,
            root,
            root_explicit,
            queue,
            max_wait,
            rx,
            session_idle_ttl,
        )
    }

    pub fn with_root_explicit(
        dir: PathBuf,
        root: PathBuf,
        root_explicit: bool,
        queue: PathBuf,
        max_wait: f64,
        rx: mpsc::Receiver<Incoming>,
        session_idle_ttl: Duration,
    ) -> Server {
        let base_session_id = session_id();
        let now = Instant::now();
        let mut sessions = BTreeMap::new();
        let default_extra_roots = if !root_explicit && queue != dir {
            vec![queue.clone()]
        } else {
            Vec::new()
        };
        let default_sess = McpSession::new(
            "default",
            dir.clone(),
            root.clone(),
            default_extra_roots,
            queue.clone(),
            &base_session_id,
            now,
            None,
        );
        let shared_library = (
            default_sess.engine.base_library().clone(),
            default_sess.engine.base_library_hash().to_string(),
        );
        sessions.insert("default".to_string(), default_sess);
        Server {
            sessions,
            session_idle_ttl,
            shared_library,
            dir,
            root,
            root_explicit,
            queue,
            read_only: false,
            proto: PROTOCOLS[0],
            base_session_id,
            max_wait,
            rx,
            backlog: VecDeque::new(),
            cancelled: HashSet::new(),
            eof: false,
            current: None,
            token: None,
            note: None,
            suppress: false,
        }
    }

    pub fn set_read_only(&mut self, read_only: bool) {
        self.read_only = read_only;
    }

    pub fn is_read_only(&self) -> bool {
        self.read_only
    }

    pub fn reap_idle_sessions(&mut self, now: Instant) {
        let ttl = self.session_idle_ttl;
        self.sessions.retain(|name, sess| {
            name == "default"
                || sess.is_busy()
                || now.saturating_duration_since(sess.last_used) < ttl
        });
    }

    pub fn ensure_session(&mut self, name: &str) -> Result<&mut McpSession, (i64, String)> {
        let now = Instant::now();
        self.reap_idle_sessions(now);
        if !self.sessions.contains_key(name) {
            if self.sessions.len() >= MAX_SESSIONS {
                return Err((
                    -32002,
                    format!(
                        "SESSION_LIMIT_EXCEEDED: maximum of {MAX_SESSIONS} active sessions reached"
                    ),
                ));
            }
            let sessions_dir = self.dir.join("sessions");
            reject_symlink_path(&sessions_dir, "sessions folder", Some(true))
                .map_err(|m| (-32602, m))?;
            let s_dir = sessions_dir.join(name);
            reject_symlink_path(&s_dir, &format!("session `{name}` folder"), Some(true))
                .map_err(|m| (-32602, m))?;
            let s_root = if self.root_explicit {
                self.root.clone()
            } else {
                s_dir.clone()
            };
            // Route compute queue to the server-level workspace queue (`self.queue`) without granting
            // filesystem `extra_roots` access (`SEC-08`).
            let s_queue = self.queue.clone();
            let sess = McpSession::new(
                name,
                s_dir,
                s_root,
                Vec::new(),
                s_queue,
                &self.base_session_id,
                now,
                Some((self.shared_library.0.clone(), self.shared_library.1.clone())),
            );
            self.sessions.insert(name.to_string(), sess);
        }
        let sess = self.sessions.get_mut(name).expect("session inserted");
        sess.last_used = now;
        Ok(sess)
    }

    fn session_mut(&mut self, name: &str) -> &mut McpSession {
        let now = Instant::now();
        let sess = self
            .sessions
            .get_mut(name)
            .expect("session must already exist");
        sess.last_used = now;
        sess
    }

    fn reset_session_after_panic(&mut self, name: &str) {
        if let Some(sess) = self.sessions.get_mut(name) {
            sess.kernel = None;
            let _ = std::fs::create_dir_all(&sess.root);
            let mut roots = vec![sess.root.clone()];
            for extra in &sess.extra_roots {
                if !roots.contains(extra) {
                    roots.push(extra.clone());
                }
            }
            let _ = sess.engine.set_path_roots(roots);
            sess.engine.lock_worker_isolation();
            sess.engine.set_script(None);
        }
    }

    pub fn push_backlog(&mut self, m: Incoming) {
        if self.backlog.len() >= CHANNEL_CAP {
            if let Some(err) = overload_reply(&m) {
                let _ = send(&err);
            }
        } else {
            self.backlog.push_back(m);
        }
    }

    /// Takes in what the reader thread has for the server and answers what needs no kernel at once (`ping`, `tools/list`); the rest waits its turn
    /// in `backlog`. `waiting` is the id of the call that waits, if one does.
    pub fn pump(&mut self, waiting: Option<&str>) -> Pumped {
        self.pump_for(waiting, None)
    }

    /// Like [`Server::pump`], scoped so `script_run` / `script_wait` for another session does not set `newer`.
    pub fn pump_for(&mut self, waiting: Option<&str>, waiting_session: Option<&str>) -> Pumped {
        let mut out = Pumped::default();
        loop {
            let m = match self.rx.try_recv() {
                Ok(m) => m,
                Err(mpsc::TryRecvError::Empty) => return out,
                Err(mpsc::TryRecvError::Disconnected) => {
                    self.eof = true;
                    return out;
                }
            };
            let Incoming::Msg(v) = &m else {
                self.push_backlog(m);
                continue;
            };
            let method = v.get("method").and_then(Value::as_str).unwrap_or("");
            let has_id = v.get("id").is_some_and(|i| !i.is_null());
            match method {
                "ping" | "tools/list" if has_id => {
                    if let Some(r) = self.handle(v) {
                        let _ = send(&r);
                    }
                }
                "notifications/cancelled" => {
                    if let Some(k) = v
                        .get("params")
                        .and_then(|p| p.get("requestId"))
                        .and_then(key_of)
                    {
                        if waiting == Some(k.as_str()) {
                            out.cancelled = true;
                        } else {
                            self.cancelled.insert(k);
                        }
                    }
                }
                "tools/call" => {
                    let tool = v
                        .get("params")
                        .and_then(|p| p.get("name"))
                        .and_then(Value::as_str)
                        .unwrap_or("");
                    if matches!(tool, "script_run" | "script_wait") {
                        let same_session = match waiting_session {
                            None => true,
                            Some(ws) => {
                                let inc = v
                                    .get("params")
                                    .and_then(|p| p.get("arguments"))
                                    .and_then(|a| session_name(a).ok())
                                    .unwrap_or_else(|| "default".to_string());
                                inc == ws
                            }
                        };
                        out.newer |= same_session;
                    }
                    self.push_backlog(m);
                }
                _ => self.push_backlog(m),
            }
        }
    }

    /// The next message to serve, waiting for one; `None` when stdin has ended and nothing is left. A request the host cancelled while it waited
    /// its turn is dropped (the protocol sends no answer for it).
    fn next_message(&mut self) -> Option<Incoming> {
        loop {
            self.pump(None);
            let m = match self.backlog.pop_front() {
                Some(m) => m,
                None if self.eof => return None,
                None => match self.rx.recv() {
                    Ok(m) => {
                        self.backlog.push_back(m);
                        continue;
                    }
                    Err(_) => return None,
                },
            };
            if let Incoming::Msg(v) = &m {
                if v.get("id")
                    .and_then(key_of)
                    .is_some_and(|k| self.cancelled.remove(&k))
                {
                    continue;
                }
            }
            return Some(m);
        }
    }

    fn header_for(&mut self, sname: &str) -> Value {
        self.session_mut(sname).header()
    }

    fn initialize(&mut self, params: &Value) -> Value {
        let asked = params
            .get("protocolVersion")
            .and_then(Value::as_str)
            .unwrap_or("");
        self.proto = PROTOCOLS
            .iter()
            .copied()
            .find(|p| *p == asked)
            .unwrap_or(PROTOCOLS[0]);
        json!({
            "protocolVersion": self.proto,
            "capabilities": { "tools": { "listChanged": false } },
            "serverInfo": { "name": NAME, "title": "nyx photonics", "version": VERSION },
            "instructions": SERVER_INSTRUCTIONS,
        })
    }
}

fn path_variants(p: &Path) -> Vec<String> {
    let mut out = Vec::new();
    let mut push = |cand: &Path| {
        let s = cand.to_string_lossy();
        let trimmed = s.trim_end_matches(['/', '\\']);
        if trimmed.is_empty() || trimmed == "/" || trimmed == "\\" {
            return;
        }
        let plain = trimmed.strip_prefix(r"\\?\").unwrap_or(trimmed);
        for v in [
            plain.to_string(),
            plain.replace('\\', "/"),
            format!(r"\\?\{plain}"),
        ] {
            if !v.is_empty() && !out.contains(&v) {
                out.push(v);
            }
        }
    };
    push(p);
    if let Ok(canon) = p.canonicalize() {
        push(&canon);
    }
    out
}

fn eq_host_path(a: &str, b: &str) -> bool {
    if cfg!(windows) {
        a.len() == b.len()
            && a.bytes().zip(b.bytes()).all(|(x, y)| {
                x.eq_ignore_ascii_case(&y)
                    || (matches!(x, b'/' | b'\\') && matches!(y, b'/' | b'\\'))
            })
    } else {
        a == b
    }
}

fn is_boundary_before(s: &str, idx: usize) -> bool {
    idx == 0
        || matches!(
            s.as_bytes()[idx - 1],
            b' ' | b'"'
                | b'\''
                | b'('
                | b'['
                | b'{'
                | b'='
                | b':'
                | b','
                | b';'
                | b'\n'
                | b'\r'
                | b'\t'
        )
}

fn is_path_terminator(b: u8) -> bool {
    b.is_ascii_whitespace()
        || matches!(
            b,
            b'"' | b'\''
                | b'('
                | b')'
                | b'['
                | b']'
                | b'{'
                | b'}'
                | b'<'
                | b'>'
                | b','
                | b';'
                | b'`'
        )
}

fn scan_path_end(s: &str, start: usize, allow_drive_colon: bool) -> usize {
    let bytes = s.as_bytes();
    let mut j = start;
    while j < bytes.len() {
        let b = bytes[j];
        if is_path_terminator(b) {
            break;
        }
        if b == b':' {
            // Keep Windows drive colon (`C:\`) or verbatim colon if followed by slash
            let is_drive = allow_drive_colon
                && j == start + 1
                && bytes[start].is_ascii_alphabetic()
                && matches!(bytes.get(j + 1), Some(b'\\' | b'/'));
            if !is_drive {
                break;
            }
        }
        j += 1;
    }
    while j > start && !s.is_char_boundary(j) {
        j -= 1;
    }
    j
}

fn replace_allowed_prefix(msg: &str, prefix: &str) -> String {
    let plen = prefix.len();
    let mut out = String::with_capacity(msg.len());
    let mut i = 0;
    while i < msg.len() {
        if !msg.is_char_boundary(i) {
            i += 1;
            continue;
        }
        let rest = &msg[i..];
        if rest.len() >= plen && is_boundary_before(msg, i) {
            if let Some(head) = rest.get(..plen) {
                if eq_host_path(head, prefix) {
                    let after = &rest[plen..];
                    if after.starts_with('/') || after.starts_with('\\') {
                        i += plen + 1;
                        continue;
                    }
                    if after.is_empty()
                        || is_path_terminator(after.as_bytes()[0])
                        || after.starts_with(':')
                    {
                        out.push_str("<workspace>");
                        i += plen;
                        continue;
                    }
                }
            }
        }
        let ch = rest.chars().next().expect("non-empty rest");
        out.push(ch);
        i += ch.len_utf8();
    }
    out
}

fn replace_restricted_prefix(msg: &str, prefix: &str) -> String {
    let plen = prefix.len();
    let mut out = String::with_capacity(msg.len());
    let mut i = 0;
    while i < msg.len() {
        if !msg.is_char_boundary(i) {
            i += 1;
            continue;
        }
        let rest = &msg[i..];
        if rest.len() >= plen && is_boundary_before(msg, i) {
            if let Some(head) = rest.get(..plen) {
                if eq_host_path(head, prefix) {
                    let after = &rest[plen..];
                    if after.is_empty()
                        || after.starts_with('/')
                        || after.starts_with('\\')
                        || is_path_terminator(after.as_bytes()[0])
                        || after.starts_with(':')
                    {
                        let end = scan_path_end(msg, i, true);
                        out.push_str("<restricted>");
                        i = end.max(i + plen);
                        continue;
                    }
                }
            }
        }
        let ch = rest.chars().next().expect("non-empty rest");
        out.push(ch);
        i += ch.len_utf8();
    }
    out
}

fn redact_absolute_host_paths(msg: &str) -> String {
    let mut out = String::with_capacity(msg.len());
    let mut i = 0;
    while i < msg.len() {
        if !msg.is_char_boundary(i) {
            i += 1;
            continue;
        }
        let rest = &msg[i..];
        // Leave http:// and https:// URLs untouched
        if rest.starts_with("http://") || rest.starts_with("https://") {
            let url_end = rest
                .find(|c: char| {
                    c.is_whitespace() || matches!(c, '"' | '\'' | ')' | ']' | '}' | '>' | ',' | ';')
                })
                .unwrap_or(rest.len());
            out.push_str(&rest[..url_end]);
            i += url_end;
            continue;
        }
        if is_boundary_before(msg, i) {
            let bytes = rest.as_bytes();
            let is_win_verbatim = rest.starts_with(r"\\?\") || rest.starts_with(r"\\.\");
            let is_win_unc = rest.starts_with(r"\\")
                && bytes
                    .get(2)
                    .is_some_and(|b| b.is_ascii_alphanumeric() || *b == b'.');
            let is_win_drive = bytes.len() >= 3
                && bytes[0].is_ascii_alphabetic()
                && bytes[1] == b':'
                && matches!(bytes[2], b'\\' | b'/');
            let is_unix_abs = bytes.first() == Some(&b'/')
                && bytes.get(1).is_some_and(|b| {
                    b.is_ascii_alphanumeric() || matches!(b, b'.' | b'_' | b'@' | b'-')
                });
            if is_win_verbatim || is_win_unc || is_win_drive || is_unix_abs {
                let end = scan_path_end(msg, i, is_win_drive || is_win_verbatim);
                if end > i {
                    out.push_str("<restricted>");
                    i = end;
                    continue;
                }
            }
        }
        let ch = rest.chars().next().expect("non-empty rest");
        out.push(ch);
        i += ch.len_utf8();
    }
    out
}

fn is_read_only_figure_cmd(name: &str) -> bool {
    matches!(name, "figure" | "geometry_figure" | "mesh_figure")
}

fn validate_read_only_figure_args(
    target: &str,
    arguments: &ruff_python_ast::Arguments,
    is_call_wrapper: bool,
) -> Result<(), String> {
    let pos_start = usize::from(is_call_wrapper);
    let pos_args = &arguments.args[pos_start.min(arguments.args.len())..];

    if pos_args.len() > 1 {
        return Err(format!(
            "read-only mode: `nyx.{target}` only permits path-free keyword arguments or a single literal dict"
        ));
    }
    if let Some(arg) = pos_args.first() {
        let Expr::Dict(d) = arg else {
            return Err(format!(
                "read-only mode: `nyx.{target}` requires literal arguments so `path` can be verified statically"
            ));
        };
        for item in &d.items {
            let Some(key) = &item.key else {
                return Err(format!(
                    "read-only mode: `nyx.{target}` cannot unpack a dict in read-only mode"
                ));
            };
            let Expr::StringLiteral(key_lit) = key else {
                return Err(format!(
                    "read-only mode: `nyx.{target}` requires literal string dict keys in read-only mode"
                ));
            };
            if key_lit.value.to_str() == "path" && !matches!(item.value, Expr::NoneLiteral(_)) {
                return Err(format!(
                    "read-only mode: `nyx.{target}` may not write a file (`path` must be omitted or `None`)"
                ));
            }
        }
    }

    for kw in &arguments.keywords {
        let Some(arg_ident) = &kw.arg else {
            return Err(format!(
                "read-only mode: `nyx.{target}` cannot use `**kwargs` in read-only mode"
            ));
        };
        if arg_ident.as_str() == "path" && !matches!(kw.value, Expr::NoneLiteral(_)) {
            return Err(format!(
                "read-only mode: `nyx.{target}` may not write a file (`path` must be omitted or `None`)"
            ));
        }
    }
    Ok(())
}

fn validate_read_only_script(src: &str, engine: &Engine) -> Result<(), String> {
    let src = src.strip_prefix('\u{feff}').unwrap_or(src);
    let parsed = ruff_python_parser::parse_module(src)
        .map_err(|e| format!("read-only mode: script failed static parse ({e})"))?;
    let allowed: HashSet<String> = engine
        .catalog()
        .into_iter()
        .filter(|c| c.access == Access::Read && !matches!(c.name.as_str(), "figure" | "poll_jobs"))
        .map(|c| c.name)
        .collect();

    struct ReadOnlyChecker<'a> {
        allowed: &'a HashSet<String>,
        err: Option<String>,
    }

    impl<'a> Visitor<'a> for ReadOnlyChecker<'_> {
        fn visit_stmt(&mut self, stmt: &'a Stmt) {
            if self.err.is_some() {
                return;
            }
            match stmt {
                Stmt::Import(imp) => {
                    for alias in &imp.names {
                        let name = alias.name.as_str();
                        if name == "nyx" || name.starts_with("nyx.") || name.starts_with("_nyx") {
                            self.err =
                                Some(format!("read-only mode: importing `{name}` is not allowed"));
                            return;
                        }
                    }
                }
                Stmt::ImportFrom(imp) => {
                    if let Some(m) = &imp.module {
                        let name = m.as_str();
                        if name == "nyx" || name.starts_with("nyx.") || name.starts_with("_nyx") {
                            self.err = Some(format!(
                                "read-only mode: importing from `{name}` is not allowed"
                            ));
                            return;
                        }
                    }
                }
                _ => {}
            }
            visitor::walk_stmt(self, stmt);
        }

        fn visit_expr(&mut self, e: &'a Expr) {
            if self.err.is_some() {
                return;
            }
            if let Expr::Call(c) = e {
                if let Expr::Attribute(outer) = &*c.func {
                    if let Expr::Name(n) = &*outer.value {
                        if n.id.as_str() == "nyx" {
                            let attr = outer.attr.as_str();
                            if attr == "call" {
                                match c.arguments.args.first() {
                                    Some(Expr::StringLiteral(lit)) => {
                                        let target = lit.value.to_str();
                                        if is_read_only_figure_cmd(target) {
                                            if let Err(m) = validate_read_only_figure_args(
                                                target,
                                                &c.arguments,
                                                true,
                                            ) {
                                                self.err = Some(m);
                                                return;
                                            }
                                        } else if !self.allowed.contains(target) {
                                            self.err = Some(format!(
                                                "read-only mode: `nyx.{target}` is not allowed (only read-only commands are permitted)"
                                            ));
                                            return;
                                        }
                                    }
                                    _ => {
                                        self.err = Some(
                                            "read-only mode: `nyx.call` requires a literal read-only command name".to_string(),
                                        );
                                        return;
                                    }
                                }
                            } else if is_read_only_figure_cmd(attr) {
                                if let Err(m) =
                                    validate_read_only_figure_args(attr, &c.arguments, false)
                                {
                                    self.err = Some(m);
                                    return;
                                }
                            } else if !self.allowed.contains(attr) {
                                self.err = Some(format!(
                                    "read-only mode: `nyx.{attr}` is not allowed (only read-only commands are permitted)"
                                ));
                                return;
                            }
                            for arg in &c.arguments.args {
                                self.visit_expr(arg);
                            }
                            for kw in &c.arguments.keywords {
                                self.visit_expr(&kw.value);
                            }
                            return;
                        }
                    }
                }
            }
            if let Expr::Name(n) = e {
                let id = n.id.as_str();
                if id == "nyx" {
                    self.err = Some("read-only mode: `nyx` may only be used in direct `nyx.<read_only_command>(...)` calls".to_string());
                    return;
                }
                if id == "_nyx_host" || id.starts_with("_nyx_") {
                    self.err = Some(format!("read-only mode: `{id}` is not allowed"));
                    return;
                }
                if matches!(
                    id,
                    "getattr"
                        | "setattr"
                        | "delattr"
                        | "globals"
                        | "locals"
                        | "vars"
                        | "eval"
                        | "exec"
                        | "__import__"
                        | "compile"
                        | "open"
                ) {
                    self.err = Some(format!("read-only mode: `{id}` is not allowed"));
                    return;
                }
            }
            visitor::walk_expr(self, e);
        }
    }

    let mut checker = ReadOnlyChecker {
        allowed: &allowed,
        err: None,
    };
    for stmt in &parsed.syntax().body {
        checker.visit_stmt(stmt);
        if checker.err.is_some() {
            break;
        }
    }
    match checker.err {
        Some(m) => Err(m),
        None => Ok(()),
    }
}

/// Appends printed lines up to `max_bytes` cumulatively across slices; once exceeded, appends stop and a single truncation note is added.
pub fn append_bounded_printed(
    dst: &mut Vec<String>,
    used_bytes: &mut usize,
    truncated: &mut bool,
    incoming: Vec<String>,
    max_bytes: usize,
) {
    if *truncated {
        return;
    }
    for line in incoming {
        let cost = line.len().max(1);
        if used_bytes.saturating_add(cost) <= max_bytes {
            *used_bytes = used_bytes.saturating_add(cost);
            dst.push(line);
        } else {
            let rem = max_bytes.saturating_sub(*used_bytes);
            if rem > 0 && !line.is_empty() {
                let mut end = line.len().min(rem);
                while end > 0 && !line.is_char_boundary(end) {
                    end -= 1;
                }
                if end > 0 {
                    *used_bytes = used_bytes.saturating_add(end);
                    dst.push(line[..end].to_string());
                }
            }
            *truncated = true;
            dst.push(format!(
                "[printed output truncated: exceeded {max_bytes} bytes]"
            ));
            break;
        }
    }
}

impl Server {
    fn sanitize_error(&self, sname: &str, msg: &str) -> String {
        let mut allowed: Vec<String> = Vec::new();
        let mut restricted: Vec<String> = Vec::new();
        if let Some(sess) = self.sessions.get(sname) {
            allowed.extend(path_variants(&sess.root));
            for extra in &sess.extra_roots {
                allowed.extend(path_variants(extra));
            }
            if sess.dir != sess.root {
                restricted.extend(path_variants(&sess.dir));
            }
        } else if sname == "default" {
            allowed.extend(path_variants(&self.root));
        }
        restricted.extend(path_variants(&self.dir));
        for var in ["USERPROFILE", "HOME"] {
            if let Some(v) = std::env::var_os(var).filter(|v| !v.is_empty()) {
                restricted.extend(path_variants(Path::new(&v)));
            }
        }
        restricted.extend(path_variants(&std::env::temp_dir()));

        allowed.sort_by_key(|s| std::cmp::Reverse(s.len()));
        allowed.dedup();
        restricted.sort_by_key(|s| std::cmp::Reverse(s.len()));
        restricted.dedup();

        let mut out = msg.to_string();
        for p in &allowed {
            out = replace_allowed_prefix(&out, p);
        }
        for p in &restricted {
            out = replace_restricted_prefix(&out, p);
        }
        redact_absolute_host_paths(&out)
    }

    /// The script a call names: its text and the name its errors and its run records carry.
    fn script_of(&mut self, sname: &str, args: &Value) -> Result<(String, String), String> {
        let scripts_dir = self.session_mut(sname).scripts_dir();
        match (
            args.get("source").and_then(Value::as_str),
            args.get("path").and_then(Value::as_str),
        ) {
            (Some(_), Some(_)) => Err("give `source` or `path`, not both".to_string()),
            (Some(src), None) => {
                let src = src.strip_prefix('\u{feff}').unwrap_or(src);
                let name = match args.get("save_as").and_then(Value::as_str) {
                    Some(n) => format!("{}.nys", script_stem(n)?),
                    None => "script.nys".to_string(),
                };
                Ok((src.to_string(), name))
            }
            (None, Some(p)) => {
                let stem = script_stem(p)?;
                reject_symlink_path(&scripts_dir, "scripts folder", Some(true))?;
                let file = scripts_dir.join(format!("{stem}.nys"));
                reject_symlink_path(&file, &format!("saved script `{stem}`"), Some(false))?;
                let text = std::fs::read_to_string(&file).map_err(|_| format!("no saved script `{stem}` (they are the files of `scripts/` in the workspace)"))?;
                let text = text.strip_prefix('\u{feff}').unwrap_or(&text).to_string();
                Ok((text, format!("{stem}.nys")))
            }
            (None, None) => {
                Err("give `source` (the script text) or `path` (a saved script)".to_string())
            }
        }
    }

    /// The wait a call asked for, cut to the longest wait of the server; the second is the value that was asked when it was cut.
    fn wait_of(&self, args: &Value) -> Result<(Duration, Option<f64>), String> {
        match args.get("wait_s") {
            None | Some(Value::Null) => {
                let dur = Duration::try_from_secs_f64(DEFAULT_WAIT_S.min(self.max_wait))
                    .map_err(|_| "invalid default wait duration".to_string())?;
                Ok((dur, None))
            }
            Some(v) => match v.as_f64() {
                Some(w) if w >= 0.0 && w.is_finite() => {
                    let used = w.min(self.max_wait);
                    let dur = Duration::try_from_secs_f64(used)
                        .map_err(|_| format!("`wait_s` ({w}) overflows Duration"))?;
                    Ok((dur, (w > self.max_wait).then_some(w)))
                }
                _ => Err(format!(
                    "`wait_s` is a number of seconds from 0 to {} (a longer wait is cut to it)",
                    self.max_wait
                )),
            },
        }
    }

    /// The answer of a call that may wait: the note of a wait that was cut or ended early goes with it.
    fn answer_wait(
        &mut self,
        sname: &str,
        r: Result<Step, RunError>,
        cut: Option<f64>,
    ) -> (Value, bool, Vec<nyx_engine::InlineImage>) {
        let (mut v, is_error, images) = self.answer(sname, r);
        if let Some(asked) = cut {
            v["wait_s"] = json!({ "asked": asked, "used": self.max_wait, "note": "a wait is cut to the server's longest; script_wait continues" });
        }
        (v, is_error, images)
    }

    /// Handles queued non-blocking requests (`api`, `ping`, `tools/list`, `initialize`, and idle `script_check`) between wait slices
    /// without disturbing `pump_for` backlog ordering or any active waiting kernel.
    pub fn drain_nonblocking_backlog(&mut self, waiting_session: &str) {
        let n = self.backlog.len();
        if n == 0 {
            return;
        }
        let mut blocked_sessions: HashSet<String> = HashSet::new();
        blocked_sessions.insert(waiting_session.to_string());
        let old = std::mem::replace(&mut self.backlog, VecDeque::with_capacity(n));
        for item in old {
            let Incoming::Msg(v) = &item else {
                self.backlog.push_back(item);
                continue;
            };
            let method = v.get("method").and_then(Value::as_str).unwrap_or("");
            let Some(id_val) = v.get("id").filter(|i| !i.is_null() && !method.is_empty()) else {
                self.backlog.push_back(item);
                continue;
            };
            if let Some(k) = key_of(id_val) {
                if self.cancelled.contains(&k) {
                    continue;
                }
            }
            if matches!(method, "ping" | "tools/list" | "initialize") {
                if let Some(reply) = self.handle(v) {
                    let _ = send(&reply);
                }
                continue;
            }
            if method == "tools/call" {
                let params = v.get("params").unwrap_or(&Value::Null);
                let tool = params.get("name").and_then(Value::as_str).unwrap_or("");
                let sname = params
                    .get("arguments")
                    .and_then(|a| session_name(a).ok())
                    .unwrap_or_else(|| "default".to_string());
                if tool == "api" {
                    let saved = (
                        self.current.take(),
                        self.token.take(),
                        self.note.take(),
                        std::mem::take(&mut self.suppress),
                    );
                    let reply = self.handle(v);
                    self.current = saved.0;
                    self.token = saved.1;
                    self.note = saved.2;
                    self.suppress = saved.3;
                    if let Some(r) = reply {
                        let _ = send(&r);
                    }
                    continue;
                }
                if tool == "script_check" {
                    let kern_busy = self
                        .sessions
                        .get(&sname)
                        .is_some_and(|s| s.kernel.as_ref().is_some_and(|k| k.waiting().is_some()));
                    if !blocked_sessions.contains(&sname) && !kern_busy {
                        let saved = (
                            self.current.take(),
                            self.token.take(),
                            self.note.take(),
                            std::mem::take(&mut self.suppress),
                        );
                        let reply = self.handle(v);
                        self.current = saved.0;
                        self.token = saved.1;
                        self.note = saved.2;
                        self.suppress = saved.3;
                        if let Some(r) = reply {
                            let _ = send(&r);
                        }
                        continue;
                    }
                }
                if matches!(tool, "script_run" | "script_wait") {
                    blocked_sessions.insert(sname);
                }
            }
            self.backlog.push_back(item);
        }
    }

    /// Runs a script or continues the one that waits, for at most `wait`, in slices of `SLICE`. Between two slices the host's messages are looked at
    /// (`pump`): a newer `script_run` or `script_wait` or a cancellation ends the wait with the script still running (the job goes on in the
    /// engine's queue, the next `script_wait` picks it up). What was printed in every slice is kept, and a command is counted once.
    fn drive(&mut self, sname: &str, go: Go, wait: Duration) -> Result<Step, RunError> {
        let started = Instant::now();
        let deadline = started + wait;
        let mut last_note = started;
        let mut printed: Vec<String> = vec![];
        let slice = wait.min(SLICE);
        let mut r = {
            let sess = self.session_mut(sname);
            sess.ensure_kernel().map_err(RunError::new)?;
            if matches!(go, Go::Run { .. })
                && sess.kernel.as_ref().is_none_or(|k| k.waiting().is_none())
            {
                sess.printed_bytes = 0;
                sess.printed_truncated = false;
            }
            let (engine, kernel) = (&mut sess.engine, sess.kernel.as_mut().expect("made above"));
            match go {
                Go::Run {
                    name,
                    src,
                    params,
                    allow,
                    atomic,
                } => kernel.run_with_atomic(
                    engine,
                    &name,
                    &src,
                    params.as_ref(),
                    Some(slice),
                    allow,
                    atomic,
                ),
                Go::Wait => kernel.wait(engine, Some(slice)),
            }
        };
        loop {
            match r {
                Ok(Step::Running(mut p)) => {
                    let incoming = std::mem::take(&mut p.printed);
                    {
                        let sess = self.session_mut(sname);
                        append_bounded_printed(
                            &mut printed,
                            &mut sess.printed_bytes,
                            &mut sess.printed_truncated,
                            incoming,
                            MCP_OUTPUT_BYTES,
                        );
                    }
                    let now = Instant::now();
                    let current = self.current.clone();
                    let got = self.pump_for(current.as_deref(), Some(sname));
                    if got.cancelled {
                        self.suppress = true;
                    }
                    if now >= deadline || got.newer || got.cancelled || self.eof {
                        if got.newer {
                            self.note = Some("a newer request arrived: this wait ended; the script is still running".to_string());
                        }
                        p.printed = printed;
                        return Ok(Step::Running(p));
                    }
                    self.drain_nonblocking_backlog(sname);
                    if now.duration_since(last_note) >= PROGRESS_EVERY {
                        last_note = now;
                        if let Some(t) = &self.token {
                            let n = json!({ "jsonrpc": "2.0", "method": "notifications/progress", "params": { "progressToken": t, "progress": now.duration_since(started).as_secs_f64(), "message": format!("nyx waits for {}", p.waiting) } });
                            let _ = send(&n);
                        }
                    }
                    let slice = SLICE.min(deadline.saturating_duration_since(now));
                    let sess = self.session_mut(sname);
                    let (engine, kernel) = (
                        &mut sess.engine,
                        sess.kernel
                            .as_mut()
                            .expect("the kernel exists while a script waits"),
                    );
                    r = kernel.wait(engine, Some(slice));
                }
                Ok(Step::Done(mut o)) => {
                    let incoming = std::mem::take(&mut o.printed);
                    {
                        let sess = self.session_mut(sname);
                        append_bounded_printed(
                            &mut printed,
                            &mut sess.printed_bytes,
                            &mut sess.printed_truncated,
                            incoming,
                            MCP_OUTPUT_BYTES,
                        );
                    }
                    o.printed = printed;
                    return Ok(Step::Done(o));
                }
                Err(mut e) => {
                    let incoming = std::mem::take(&mut e.printed);
                    {
                        let sess = self.session_mut(sname);
                        append_bounded_printed(
                            &mut printed,
                            &mut sess.printed_bytes,
                            &mut sess.printed_truncated,
                            incoming,
                            MCP_OUTPUT_BYTES,
                        );
                    }
                    e.printed = printed;
                    return Err(e);
                }
            }
        }
    }

    /// The JSON the host gets for one answer of the kernel, plus any inline PNG images produced in this turn.
    fn answer(
        &mut self,
        sname: &str,
        r: Result<Step, impl Into<RunError>>,
    ) -> (Value, bool, Vec<nyx_engine::InlineImage>) {
        let r: Result<Step, RunError> = r.map_err(Into::into);
        let note = self.note.take();
        let sanitized_err = match &r {
            Err(e) => {
                let sp: Vec<String> = e
                    .printed
                    .iter()
                    .map(|l| self.sanitize_error(sname, l))
                    .collect();
                let msg = self.sanitize_error(sname, &e.message);
                let combined = if sp.is_empty() {
                    msg
                } else {
                    format!("{}\n{msg}", sp.join("\n"))
                };
                Some((combined, sp, e.calls))
            }
            Ok(_) => None,
        };
        let sess = self.session_mut(sname);
        let (mut v, is_error, images) = match r {
            Ok(Step::Done(o)) => {
                if o.calls > 0 {
                    sess.revision += 1;
                }
                (
                    json!({ "status": "done", "value": cap_value(o.value), "printed": o.printed, "calls": o.calls }),
                    false,
                    o.images,
                )
            }
            Ok(Step::Running(p)) => {
                if p.calls > 0 {
                    sess.revision += 1;
                }
                let mut v = json!({ "status": "running", "waiting_for": p.waiting, "printed": p.printed, "calls": p.calls, "next": "call script_wait to continue, or script_wait with cancel true to abandon it" });
                if let Some(n) = note {
                    v["note"] = json!(n);
                }
                // what the engine says of the job: its stage, how long it has run, how much of it is done and what such a solve took on this
                // machine before (no number when nothing was learned): enough to decide between waiting and cancelling
                let entry = sess
                    .kernel
                    .as_ref()
                    .and_then(Kernel::waiting_job)
                    .and_then(|id| sess.engine.queue_entry(id));
                if let Some(e) = entry {
                    let mut job = serde_json::Map::new();
                    for k in [
                        "id",
                        "state",
                        "stage",
                        "stage_seconds",
                        "seconds",
                        "fraction",
                        "position",
                        "queued_seconds",
                        "estimate",
                    ] {
                        if let Some(x) = e.get(k).filter(|x| !x.is_null()) {
                            job.insert(k.to_string(), x.clone());
                        }
                    }
                    v["job"] = Value::Object(job);
                }
                let images = sess.engine.take_inline_images();
                (v, false, images)
            }
            Err(_) => {
                if !sess.kernel.as_ref().is_some_and(|k| k.waiting().is_some()) {
                    sess.engine.clear_inline_images();
                }
                let (msg, sp, calls) = sanitized_err.unwrap_or_default();
                if calls > 0 {
                    sess.revision += 1;
                }
                let mut v = json!({ "status": "error", "message": msg });
                if !sp.is_empty() {
                    v["printed"] = json!(sp);
                }
                if calls > 0 {
                    v["calls"] = json!(calls);
                }
                (v, true, Vec::new())
            }
        };
        v["nyx"] = sess.header();
        (v, is_error, images)
    }

    fn script_run(&mut self, args: &Value) -> (Value, bool, Vec<nyx_engine::InlineImage>) {
        let sname = match session_name(args) {
            Ok(s) => s,
            Err(m) => return self.answer("default", Err(m)),
        };
        if self.read_only {
            if args.get("save_as").is_some_and(|v| !v.is_null()) {
                return self.answer(
                    &sname,
                    Err("read-only mode: `save_as` is disabled".to_string()),
                );
            }
            if args.get("allow_destructive").and_then(Value::as_bool) == Some(true) {
                return self.answer(
                    &sname,
                    Err("read-only mode: `allow_destructive` is disabled".to_string()),
                );
            }
        }
        let reset = args
            .get("reset_session")
            .and_then(Value::as_bool)
            .unwrap_or(false);
        let has_src = args.get("source").is_some_and(|v| !v.is_null());
        let has_path = args.get("path").is_some_and(|v| !v.is_null());
        if reset && !has_src && !has_path {
            let reset_res = self
                .session_mut(&sname)
                .kernel
                .as_mut()
                .map_or(Ok(()), Kernel::reset);
            if let Err(m) = reset_res {
                return self.answer(&sname, Err(m));
            }
            let mut v = json!({ "ok": true, "reset_session": true, "status": "done" });
            v["nyx"] = self.header_for(&sname);
            return (v, false, Vec::new());
        }
        let prepared = (|| {
            let (src, name) = self.script_of(&sname, args)?;
            if self.read_only {
                let engine = &self.session_mut(&sname).engine;
                validate_read_only_script(&src, engine)?;
            }
            let wait = self.wait_of(args)?;
            if let (Some(_), Some(save)) = (
                args.get("source"),
                args.get("save_as").and_then(Value::as_str),
            ) {
                let stem = script_stem(save)?;
                let scripts_dir = self.session_mut(&sname).scripts_dir();
                reject_symlink_path(&scripts_dir, "scripts folder", Some(true))?;
                std::fs::create_dir_all(&scripts_dir)
                    .map_err(|e| format!("cannot create the scripts folder: {e}"))?;
                reject_symlink_path(&scripts_dir, "scripts folder", Some(true))?;
                let file = scripts_dir.join(format!("{stem}.nys"));
                reject_symlink_path(&file, &format!("saved script `{stem}`"), Some(false))?;
                write_script_atomic(&file, &src)?;
            }
            Ok::<_, String>((src, name, wait))
        })();
        let (src, name, (wait, cut)) = match prepared {
            Ok(x) => x,
            Err(m) => return self.answer(&sname, Err(m)),
        };
        if reset {
            let reset_res = self
                .session_mut(&sname)
                .kernel
                .as_mut()
                .map_or(Ok(()), Kernel::reset);
            if let Err(m) = reset_res {
                return self.answer(&sname, Err(m));
            }
        }
        let params = args.get("params").cloned().filter(|p| !p.is_null());
        if params.as_ref().is_some_and(|p| !p.is_object()) {
            return self.answer(&sname, Err("`params` is an object (a dict)".to_string()));
        }
        let allow = args
            .get("allow_destructive")
            .and_then(Value::as_bool)
            .unwrap_or(false);
        let atomic = match args.get("atomic") {
            None | Some(Value::Null) => false,
            Some(Value::Bool(b)) => *b,
            Some(_) => return self.answer(&sname, Err("`atomic` is a boolean".to_string())),
        };
        let r = self.drive(
            &sname,
            Go::Run {
                name,
                src,
                params,
                allow,
                atomic,
            },
            wait,
        );
        let (mut v, is_error, images) = self.answer_wait(&sname, r, cut);
        if reset && !is_error {
            v["reset_session"] = json!(true);
        }
        (v, is_error, images)
    }

    fn script_wait(&mut self, args: &Value) -> (Value, bool, Vec<nyx_engine::InlineImage>) {
        let sname = match session_name(args) {
            Ok(s) => s,
            Err(m) => return self.answer("default", Err(m)),
        };
        if self.read_only {
            return self.answer(
                &sname,
                Err("read-only mode: `script_wait` is disabled".to_string()),
            );
        }
        let (wait, cut) = match self.wait_of(args) {
            Ok(w) => w,
            Err(m) => return self.answer(&sname, Err(m)),
        };
        let cancel = args.get("cancel").and_then(Value::as_bool).unwrap_or(false);
        let sess = self.session_mut(&sname);
        let Some(kernel) = sess.kernel.as_mut() else {
            return self.answer(&sname, Err("no script is running".to_string()));
        };
        if cancel {
            return match kernel.cancel(&mut sess.engine) {
                Ok(()) => {
                    sess.engine.clear_inline_images();
                    sess.printed_bytes = 0;
                    sess.printed_truncated = false;
                    let mut v = json!({ "status": "cancelled" });
                    v["nyx"] = sess.header();
                    (v, false, Vec::new())
                }
                Err(m) => self.answer(&sname, Err(m)),
            };
        }
        if kernel.waiting().is_none() {
            return self.answer(&sname, Err("no script is running".to_string()));
        }
        let r = self.drive(&sname, Go::Wait, wait);
        self.answer_wait(&sname, r, cut)
    }

    fn script_check(&mut self, args: &Value) -> (Value, bool, Vec<nyx_engine::InlineImage>) {
        let sname = match session_name(args) {
            Ok(s) => s,
            Err(m) => return self.answer("default", Err(m)),
        };
        let (src, name) = match self.script_of(&sname, args) {
            Ok(x) => x,
            Err(m) => return self.answer(&sname, Err(m)),
        };
        let sess = self.session_mut(&sname);
        let r = match sess.ensure_kernel() {
            Ok(_) => {
                let (engine, kernel) =
                    (&mut sess.engine, sess.kernel.as_mut().expect("made above"));
                kernel.check(engine, &name, &src)
            }
            Err(m) => Err(m),
        };
        match r {
            Ok(()) => {
                let mut v = json!({ "status": "ok" });
                v["nyx"] = self.header_for(&sname);
                (v, false, Vec::new())
            }
            Err(m) => self.answer(&sname, Err(m)),
        }
    }

    /// Plain text: a guide card, the list of commands, or one command.
    fn api(&self, args: &Value) -> Result<String, String> {
        let engine = &self
            .sessions
            .get("default")
            .expect("default session exists")
            .engine;
        if let Some(c) = args.get("command").and_then(Value::as_str) {
            return stubs::command_stub(engine, c)
                .ok_or_else(|| format!("no command `{c}` (api topic \"commands\" lists them)"));
        }
        match args.get("topic").and_then(Value::as_str).unwrap_or("nyx-instructions") {
            "commands" => Ok(stubs::command_list(engine)),
            t => guide::card(t)
                .map(str::to_string)
                .ok_or_else(|| format!("no topic `{t}`: nyx-instructions, geometry, optical-modes, cqed, phononics-mems, optimization-uq, troubleshooting, commands")),
        }
    }

    fn tools_call(&mut self, params: &Value) -> Result<Value, (i64, String)> {
        let name = params
            .get("name")
            .and_then(Value::as_str)
            .ok_or((-32602, "tools/call needs a string 'name'".to_string()))?
            .to_string();
        let args = match params.get("arguments") {
            None | Some(Value::Null) => json!({}),
            Some(a) => a.clone(),
        };
        if !args.is_object() {
            return Err((-32602, "arguments is an object".to_string()));
        }
        let target_session =
            if matches!(name.as_str(), "script_run" | "script_wait" | "script_check") {
                session_name(&args).ok()
            } else {
                None
            };
        if let Some(sname) = target_session.as_deref() {
            self.ensure_session(sname)?;
        }
        let out = catch_unwind(AssertUnwindSafe(|| match name.as_str() {
            "script_run" => Some(self.script_run(&args)),
            "script_wait" => Some(self.script_wait(&args)),
            "script_check" => Some(self.script_check(&args)),
            "api" => Some(match self.api(&args) {
                Ok(text) => (json!({ "text": text }), false, Vec::new()),
                Err(m) => (json!({ "status": "error", "message": m }), true, Vec::new()),
            }),
            _ => None,
        }));
        let Some((value, is_error, images)) = (match out {
            Ok(x) => x,
            Err(_) => {
                let sname = target_session.as_deref().unwrap_or("default");
                self.reset_session_after_panic(sname);
                Some((
                    json!({
                        "status": "error",
                        "message": "nyx hit an internal fault on this call; the session was reset and is usable again",
                        "nyx": self.header_for(sname),
                    }),
                    true,
                    Vec::new(),
                ))
            }
        }) else {
            return Err((-32602, format!("unknown tool '{name}'")));
        };
        // one copy of the answer, as text: a guide is plain text, everything else compact JSON; plus up to 2 bounded inline PNG blocks
        let text = match (name.as_str(), value.get("text").and_then(Value::as_str)) {
            ("api", Some(t)) if !is_error => t.to_string(),
            _ => value.to_string(),
        };
        let mut content = vec![json!({ "type": "text", "text": text })];
        if !is_error {
            for img in images.into_iter().take(2) {
                let pixels = (img.width as usize).saturating_mul(img.height as usize);
                if pixels > 0
                    && pixels <= 1_048_576
                    && !img.png.is_empty()
                    && img.png.len() <= 128 * 1024
                {
                    content.push(json!({
                        "type": "image",
                        "data": nyx_engine::analysis::canvas::to_base64(&img.png),
                        "mimeType": "image/png",
                    }));
                }
            }
        }
        Ok(json!({ "content": content, "isError": is_error }))
    }

    /// One incoming message; `None` means no reply (notifications).
    /// Processes one parsed or framing-errored incoming message into a JSON-RPC response, if any.
    pub fn handle_incoming(&mut self, incoming: Incoming) -> Option<Value> {
        match incoming {
            Incoming::Msg(Value::Array(batch)) => {
                if batch.is_empty() || batch.len() > MAX_BATCH_LEN {
                    return Some(json!({
                        "jsonrpc": "2.0",
                        "id": null,
                        "error": {
                            "code": -32600,
                            "message": format!("Invalid Request: batch must contain 1..={MAX_BATCH_LEN} requests")
                        }
                    }));
                }
                let out: Vec<Value> = batch.iter().filter_map(|m| self.handle(m)).collect();
                if out.is_empty() {
                    None
                } else {
                    Some(Value::Array(out))
                }
            }
            Incoming::Msg(m) => self.handle(&m),
            Incoming::Bad(e) => Some(
                json!({ "jsonrpc": "2.0", "id": null, "error": { "code": -32700, "message": format!("parse error: {e}") } }),
            ),
            Incoming::TooLarge(n) => Some(
                json!({ "jsonrpc": "2.0", "id": null, "error": { "code": -32600, "message": format!("request line exceeds maximum size of {MAX_LINE_BYTES} bytes (saw {n} bytes)") } }),
            ),
        }
    }

    pub fn handle(&mut self, msg: &Value) -> Option<Value> {
        let id = msg.get("id").cloned();
        let method = msg.get("method").and_then(Value::as_str).unwrap_or("");
        let params = msg.get("params").cloned().unwrap_or(Value::Null);
        // notifications carry no id and get no reply; so do stray responses
        let id = match id {
            Some(i) if !method.is_empty() => i,
            _ => return None,
        };
        let r = match method {
            "initialize" => Ok(self.initialize(&params)),
            "ping" => Ok(json!({})),
            "tools/list" => Ok(json!({ "tools": tools(self.max_wait) })),
            "tools/call" => {
                // the call being served: what a wait looks for in the host's messages, and what it reports progress to
                self.current = key_of(&id);
                self.token = params
                    .get("_meta")
                    .and_then(|m| m.get("progressToken"))
                    .cloned();
                self.suppress = false;
                let r = self.tools_call(&params);
                self.current = None;
                self.token = None;
                self.note = None;
                if std::mem::take(&mut self.suppress) {
                    return None; // the host cancelled it: the protocol sends no answer
                }
                r
            }
            m => Err((-32601, format!("method not found: {m}"))),
        };
        Some(match r {
            Ok(result) => json!({ "jsonrpc": "2.0", "id": id, "result": result }),
            Err((code, message)) => {
                json!({ "jsonrpc": "2.0", "id": id, "error": { "code": code, "message": message } })
            }
        })
    }
}

fn serve(
    dir: PathBuf,
    root: PathBuf,
    root_explicit: bool,
    queue: PathBuf,
    max_wait: f64,
    read_only: bool,
) {
    let mut s = Server::with_root_explicit(
        dir,
        root,
        root_explicit,
        queue,
        max_wait,
        spawn_reader(),
        SESSION_IDLE_TTL,
    );
    s.set_read_only(read_only);
    eprintln!("{NAME} {VERSION} ready");
    while let Some(incoming) = s.next_message() {
        let reply = s.handle_incoming(incoming);
        if let Some(r) = reply {
            if !send(&r) {
                break; // the host went away
            }
        }
    }
    eprintln!("{NAME} stdin closed, exiting");
}

fn usage() {
    println!(
        "nyx-mcp {VERSION}\n\nUSAGE\n  nyx-mcp [--dir PATH] [--root PATH] [--max-wait SECONDS] [--read-only]   serve MCP on stdio: the tools script_run, script_wait, script_check and api\n  nyx-mcp --rpc [--workspace DIR] [--workflow NAME] [--no-store] [--sandbox DIR] [--isolate] [--owner NAME] [--ephemeral]    serve persistent Engine JSON-RPC + binary arrays over stdio\n\nWorkflows and saved scripts go to --dir (default {}, or <root>/.nyx_mcp when --root is given without --dir). The files a script's commands may name must lie in --root (default: --dir, plus the default workspace for the default session when neither --dir nor --root is given).\nWith --read-only, scripts and calls are restricted to read-only inspection (`save_as`, `allow_destructive`, edits, solves, and file writes are refused).\nA call never waits longer than --max-wait seconds (default {MAX_WAIT_S}, at most {LIMIT_WAIT_S}) whatever its wait_s says: keep it under your host's tool timeout; script_wait continues.\nThe program nyx-script-worker must sit next to this one (or be named in NYX_SCRIPT_WORKER).",
        default_dir().display()
    );
}

fn take_flag(args: &mut Vec<String>, flag: &str) -> bool {
    if let Some(i) = args.iter().position(|a| a == flag) {
        args.remove(i);
        true
    } else {
        false
    }
}

/// Takes `--flag VALUE` out of the arguments.
fn take_opt(args: &mut Vec<String>, flag: &str) -> Option<PathBuf> {
    let i = args.iter().position(|a| a == flag)?;
    if i + 1 >= args.len() {
        eprintln!("{flag} needs a path");
        std::process::exit(2);
    }
    let v = PathBuf::from(args.remove(i + 1));
    args.remove(i);
    Some(v)
}

/// CLI entrypoint for the `nyx-mcp` server and `--job` worker dispatch.
pub fn cli_main() {
    nyx_engine::process::opt_out_of_power_throttling();
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    // started by an engine as its worker (`--job FOLDER` / `--worker WORKSPACE`): initialize solver/coordinator pool and exit
    if args.first().map(String::as_str) == Some("--job") {
        let _ = nyx_engine::init_thread_pool();
        std::process::exit(nyx_engine::worker::serve(&args));
    }
    if args.first().map(String::as_str) == Some("--worker") {
        let _ = nyx_engine::init_thread_pool_for_role(Some(2));
        std::process::exit(nyx_engine::worker::serve(&args));
    }
    if args.first().map(String::as_str) == Some("--worker-loop") {
        let _ = nyx_engine::init_thread_pool();
        std::process::exit(nyx_engine::worker::serve_loop());
    }
    if args.first().map(String::as_str) == Some("--rpc") {
        std::process::exit(nyx_engine::rpc::cli(&args[1..]));
    }
    let read_only = take_flag(&mut args, "--read-only");
    let dir_arg = take_opt(&mut args, "--dir");
    let root_arg = take_opt(&mut args, "--root");
    let max_wait = match take_opt(&mut args, "--max-wait") {
        None => MAX_WAIT_S,
        Some(v) => match v
            .to_str()
            .and_then(|s| s.parse::<f64>().ok())
            .filter(|w| (1.0..=LIMIT_WAIT_S).contains(w))
        {
            Some(w) => w,
            None => {
                eprintln!("--max-wait is a number of seconds from 1 to {LIMIT_WAIT_S}");
                std::process::exit(2);
            }
        },
    };
    let dir_given = dir_arg.is_some();
    let root_explicit = root_arg.is_some();
    let (dir, root) = match (dir_arg, root_arg) {
        (Some(d), Some(r)) => (d, r),
        (None, Some(r)) => (r.join(".nyx_mcp"), r),
        (Some(d), None) => {
            let r = default_root(&d);
            (d, r)
        }
        (None, None) => {
            let d = default_dir();
            let r = default_root(&d);
            (d, r)
        }
    };
    match args.first().map(String::as_str) {
        None => {
            let _ = nyx_engine::init_thread_pool_for_role(Some(4));
            // the queue is the window's (`NYX_WORKSPACE`, else Documents/nyx) unless `--dir` or `--root` isolated the server's workspace
            let queue = if dir_given || root_explicit {
                dir.clone()
            } else {
                nyx_engine::shared_queue::default_workspace()
            };
            serve(dir, root, root_explicit, queue, max_wait, read_only)
        }
        Some("--version" | "-V") => println!("{NAME} {VERSION}"),
        Some("--help") | Some("-h") => usage(),
        Some(other) => {
            eprintln!("unknown argument '{other}'");
            usage();
            std::process::exit(2);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fmt::Write as _;
    use std::io::Cursor;

    #[test]
    fn bounded_line_rejects_oversized_and_keeps_stream_aligned() {
        let mut data = vec![b'x'; MAX_LINE_BYTES + 64];
        data.push(b'\n');
        data.extend_from_slice(b"{\"id\":2}\r\n");
        let mut reader = std::io::BufReader::new(Cursor::new(data));

        match read_bounded_line(&mut reader, MAX_LINE_BYTES).unwrap() {
            BoundedLine::TooLarge(n) => assert_eq!(n, MAX_LINE_BYTES + 64),
            _ => panic!("expected BoundedLine::TooLarge"),
        }
        match read_bounded_line(&mut reader, MAX_LINE_BYTES).unwrap() {
            BoundedLine::Line(line) => assert_eq!(line, "{\"id\":2}"),
            _ => panic!("expected next line to stay aligned"),
        }
        assert!(matches!(
            read_bounded_line(&mut reader, MAX_LINE_BYTES).unwrap(),
            BoundedLine::Eof
        ));
    }

    #[test]
    fn pump_reader_returns_overload_error_when_channel_full() {
        let mut input = String::new();
        for i in 0..(CHANNEL_CAP + 3) {
            let _ = writeln!(input, r#"{{"jsonrpc":"2.0","id":{i},"method":"ping"}}"#);
        }
        let (tx, rx) = mpsc::sync_channel(CHANNEL_CAP);
        let mut replies = Vec::new();
        pump_reader(
            &mut Cursor::new(input.as_bytes()),
            &tx,
            MAX_LINE_BYTES,
            |reply| {
                replies.push(reply.clone());
                true
            },
        );

        assert_eq!(replies.len(), 3);
        for (idx, reply) in replies.iter().enumerate() {
            assert_eq!(reply["error"]["code"], json!(-32001));
            assert_eq!(reply["id"], json!(CHANNEL_CAP + idx));
        }
        assert_eq!(rx.try_iter().count(), CHANNEL_CAP);
    }

    #[test]
    fn session_limit_and_idle_ttl_reaping() {
        let dir = std::env::temp_dir().join(format!("nyx_mcp_unit_sess_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let (_tx, rx) = mpsc::channel();
        let mut server = Server::with_idle_ttl(
            dir.clone(),
            dir.clone(),
            dir.clone(),
            MAX_WAIT_S,
            rx,
            Duration::from_secs(30),
        );

        for i in 1..MAX_SESSIONS {
            server.ensure_session(&format!("s{i}")).unwrap();
        }
        assert_eq!(server.sessions.len(), MAX_SESSIONS);

        let (code, msg) = server
            .ensure_session("overflow")
            .err()
            .expect("33rd session must fail");
        assert_eq!(code, -32002);
        assert!(msg.contains("SESSION_LIMIT_EXCEEDED"), "{msg}");

        server.reap_idle_sessions(Instant::now() + Duration::from_secs(60));
        assert_eq!(server.sessions.len(), 1);
        assert!(server.sessions.contains_key("default"));
        server.ensure_session("overflow").unwrap();

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn dirless_named_sessions_have_isolated_roots_and_scoped_newer() {
        let dir = std::env::temp_dir().join(format!("nyx_mcp_iso_sess_{}", std::process::id()));
        let root = dir.join("user_docs");
        let _ = std::fs::remove_dir_all(&dir);
        let (tx, rx) = mpsc::channel();
        let mut server = Server::with_root_explicit(
            dir.join("app_dir"),
            root.clone(),
            false,
            dir.join("queue"),
            MAX_WAIT_S,
            rx,
            SESSION_IDLE_TTL,
        );

        assert_ne!(dir.join("app_dir"), root);
        let alpha_root = server.ensure_session("alpha").unwrap().root.clone();
        let beta_root = server.ensure_session("beta").unwrap().root.clone();
        assert_eq!(
            alpha_root,
            dir.join("app_dir").join("sessions").join("alpha")
        );
        assert_eq!(beta_root, dir.join("app_dir").join("sessions").join("beta"));
        assert_ne!(alpha_root, beta_root);

        tx.send(Incoming::Msg(json!({
            "jsonrpc": "2.0",
            "id": 99,
            "method": "tools/call",
            "params": { "name": "script_run", "arguments": { "session": "beta", "source": "1 + 1" } }
        })))
        .unwrap();
        let pumped = server.pump_for(Some("1"), Some("alpha"));
        assert!(
            !pumped.newer,
            "session beta call must not preempt session alpha wait"
        );
        assert_eq!(server.backlog.len(), 1);

        tx.send(Incoming::Msg(json!({
            "jsonrpc": "2.0",
            "id": 100,
            "method": "tools/call",
            "params": { "name": "script_wait", "arguments": { "session": "alpha" } }
        })))
        .unwrap();
        let pumped_same = server.pump_for(Some("1"), Some("alpha"));
        assert!(pumped_same.newer, "same-session wait must still set newer");
        assert_eq!(
            server.sessions.get("alpha").expect("alpha").engine.owner(),
            "ai"
        );
        assert_eq!(
            server
                .sessions
                .get("alpha")
                .expect("alpha")
                .engine
                .session(),
            Some("alpha")
        );
        // Non-blocking `api` queued behind another session's `script_run` drains between slices while `script_run` stays queued.
        tx.send(Incoming::Msg(json!({
            "jsonrpc": "2.0",
            "id": 101,
            "method": "tools/call",
            "params": { "name": "api", "arguments": { "topic": "commands" } }
        })))
        .unwrap();
        let _ = server.pump_for(Some("1"), Some("alpha"));
        let before = server.backlog.len();
        server.drain_nonblocking_backlog("alpha");
        assert_eq!(server.backlog.len(), before - 1);

        server.reset_session_after_panic("alpha");
        let alpha = server.sessions.get("alpha").unwrap();
        assert!(alpha.kernel.is_none());
        let expected_root = std::fs::canonicalize(&alpha.root).unwrap();
        let actual_root = alpha
            .engine
            .path_root()
            .and_then(|p| std::fs::canonicalize(p).ok());
        assert_eq!(actual_root.as_deref(), Some(expected_root.as_path()));

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn sanitize_error_strips_session_root_and_redacts_out_of_root_paths() {
        let dir = std::env::temp_dir().join(format!("nyx_mcp_unit_san_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(dir.join("sessions/s1")).unwrap();
        let (_tx, rx) = mpsc::channel();
        let mut server = Server::with_idle_ttl(
            dir.clone(),
            dir.clone(),
            dir.clone(),
            MAX_WAIT_S,
            rx,
            Duration::from_secs(30),
        );
        server.ensure_session("s1").unwrap();

        let s1_file = dir.join("sessions/s1/model.nyx.json");
        let s2_file = dir.join("sessions/s2/secret.nyx.json");
        let s1_root = dir.join("sessions/s1");
        let msg = format!(
            "cannot open {}: outside ({}); sibling {}; unix /etc/passwd; url https://example.com/a/b",
            s1_file.display(),
            s1_root.display(),
            s2_file.display(),
        );
        let sanitized = server.sanitize_error("s1", &msg);
        assert!(sanitized.contains("model.nyx.json"), "{sanitized}");
        assert!(sanitized.contains("<workspace>"), "{sanitized}");
        assert!(
            !sanitized.contains(s2_file.to_string_lossy().as_ref()),
            "{sanitized}"
        );
        assert!(!sanitized.contains("/etc/passwd"), "{sanitized}");
        assert!(sanitized.contains("<restricted>"), "{sanitized}");
        assert!(sanitized.contains("https://example.com/a/b"), "{sanitized}");

        let err = RunError {
            message: format!("RuntimeError: bad path {}", s2_file.display()),
            printed: vec![
                "step 1".to_string(),
                format!("log /etc/shadow and {}", s1_file.display()),
            ],
            calls: 2,
        };
        let (ans, is_err, images) = server.answer("s1", Err(err));
        assert!(is_err);
        assert!(images.is_empty());
        assert_eq!(ans["status"], json!("error"));
        let msg_out = ans["message"].as_str().unwrap();
        assert!(
            msg_out.starts_with("step 1\nlog <restricted> and model.nyx.json\nRuntimeError:"),
            "{msg_out}"
        );
        assert!(
            !msg_out.contains("/etc/shadow")
                && !msg_out.contains(s2_file.to_string_lossy().as_ref())
        );
        assert_eq!(
            ans["printed"],
            json!(["step 1", "log <restricted> and model.nyx.json"])
        );
        assert_eq!(ans["calls"], json!(2));

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn validate_read_only_script_allows_reads_and_blocks_mutations_and_escapes() {
        let engine = Engine::new();
        for ok_src in [
            "1 + 1\nnyx.project_info()\nnyx.call('list_commands')",
            "nyx.figure(source='geometry')",
            "nyx.figure(source='geometry', kind='quad', path=None)",
            "nyx.geometry_figure(kind='quad')",
            "nyx.geometry_figure(kind='quad', path=None)",
            "nyx.mesh_figure(kind='quad', overlay='regions')",
            "nyx.call('figure', source='geometry')",
            "nyx.call('figure', {'source': 'geometry', 'path': None})",
            "nyx.call('geometry_figure', kind='quad')",
            "nyx.call('mesh_figure', {'kind': 'quad', 'path': None})",
        ] {
            assert!(
                validate_read_only_script(ok_src, &engine).is_ok(),
                "must allow: {ok_src}"
            );
        }
        for bad in [
            "nyx.set_param(name='w', value=1)",
            "nyx.project_new(dim=2)",
            "nyx.solve_run()",
            "nyx.figure(physics='ems', path='out.png')",
            "nyx.figure(source='geometry', path='escape.png')",
            "nyx.geometry_figure(path='out.png')",
            "nyx.mesh_figure(path='out.png')",
            "p = 'out.png'\nnyx.geometry_figure(path=p)",
            "kw = {'path': 'out.png'}\nnyx.figure(**kw)",
            "kw = {'path': 'out.png'}\nnyx.geometry_figure(**kw)",
            "kw = {'path': 'out.png'}\nnyx.call('figure', **kw)",
            "d = {'path': 'out.png'}\nnyx.call('figure', d)",
            "d = {'path': 'out.png'}\nnyx.call('figure', {**d})",
            "k = 'path'\nnyx.call('figure', {k: 'out.png'})",
            "nyx.call('figure', {'source': 'geometry', 'path': 'escape.png'})",
            "nyx.call('geometry_figure', path='out.png')",
            "args = [{'path': 'out.png'}]\nnyx.call('figure', *args)",
            "nyx.aio.solve_run()",
            "nyx.call('set_param', name='w', value=1)",
            "cmd = 'project_info'\nnyx.call(cmd)",
            "m = nyx\nm.set_param(name='w', value=1)",
            "_nyx_host.set_param(name='w', value=1)",
            "getattr(nyx, 'set_param')",
            "import nyx",
        ] {
            assert!(
                validate_read_only_script(bad, &engine).is_err(),
                "must refuse: {bad}"
            );
        }
    }

    #[test]
    fn named_sessions_share_queue_with_sec08_isolation_and_no_global_pause() {
        let dir = std::env::temp_dir().join(format!("nyx_mcp_sec08_q_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let app_dir = dir.join("mcp_dir");
        let root_dir = dir.join("root_dir");
        let queue_dir = dir.join("shared_ws");
        let (_tx, rx) = mpsc::channel();
        let mut server = Server::with_root_explicit(
            app_dir.clone(),
            root_dir,
            false,
            queue_dir.clone(),
            MAX_WAIT_S,
            rx,
            SESSION_IDLE_TTL,
        );

        let write_item = |id: &str, owner: &str, session: Option<&str>| {
            let item_dir = queue_dir.join("queue").join("items").join(id);
            std::fs::create_dir_all(&item_dir).unwrap();
            let req = json!({
                "id": id,
                "owner": owner,
                "session": session,
                "priority": 2,
                "label": format!("job_{id}"),
                "targets": ["dfs"],
                "stamp": "s",
                "submitted_ms": 1,
                "force": false,
                "estimate": null,
                "from_pid": 1
            });
            std::fs::write(item_dir.join("request.json"), req.to_string()).unwrap();
            std::fs::write(item_dir.join("hold"), b"").unwrap();
        };

        let gui_id = "0000000000001-000001-001";
        let beta_id = "0000000000002-000002-001";
        let alpha_id = "0000000000003-000003-001";
        write_item(gui_id, "gui", None);
        write_item(beta_id, "ai", Some("beta"));
        write_item(alpha_id, "ai", Some("alpha"));

        let sess = server.ensure_session("alpha").unwrap();
        assert!(
            sess.extra_roots.is_empty(),
            "named session must never add queue root to extra_roots"
        );
        assert_eq!(sess.engine.owner(), "ai");
        assert_eq!(sess.engine.session(), Some("alpha"));

        // `queue_list` sees ONLY alpha's own item and omits out-of-root `results` paths.
        let list = sess.engine.call("queue_list", &json!({})).unwrap();
        let arr = list.as_array().unwrap();
        assert_eq!(arr.len(), 1, "expected only alpha item in {list}");
        assert_eq!(arr[0]["shared_id"], json!(alpha_id));
        assert!(
            arr[0].get("results").is_none(),
            "SEC-08 must strip out-of-root results path: {}",
            arr[0]
        );

        // Cross-session and GUI items are invisible / immutable from alpha.
        for foreign in [gui_id, beta_id] {
            assert!(sess
                .engine
                .call("queue_get", &json!({ "shared_id": foreign }))
                .is_err());
            assert!(sess
                .engine
                .call("queue_cancel", &json!({ "shared_id": foreign }))
                .is_err());
            assert!(sess
                .engine
                .call("queue_hold", &json!({ "shared_id": foreign }))
                .is_err());
            assert!(sess
                .engine
                .call("queue_release", &json!({ "shared_id": foreign }))
                .is_err());
            assert!(sess
                .engine
                .call(
                    "queue_set_priority",
                    &json!({ "shared_id": foreign, "priority": 1 })
                )
                .is_err());
        }

        // Alpha can still inspect and steer its own session item without leaking `results`.
        let own = sess
            .engine
            .call("queue_get", &json!({ "shared_id": alpha_id }))
            .unwrap();
        assert_eq!(own["shared_id"], json!(alpha_id));
        assert!(own.get("results").is_none());
        assert_eq!(
            sess.engine
                .call("queue_release", &json!({ "shared_id": alpha_id }))
                .unwrap()["released"],
            json!(true)
        );
        assert_eq!(
            sess.engine
                .call("queue_cancel", &json!({ "shared_id": alpha_id }))
                .unwrap()["cancelled"],
            json!(true)
        );

        // Isolated MCP sessions must NOT pause or resume the global workspace queue.
        assert!(sess.engine.call("queue_pause", &json!({})).is_err());
        assert!(sess.engine.call("queue_resume", &json!({})).is_err());
        assert!(!queue_dir.join("queue/pause").exists());

        let _ = std::fs::remove_dir_all(&dir);
    }
}
