// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The kernel (productivity plan S7, ADR [94]): one Monty session in a worker process that outlives a script. `run` feeds a script to it and
//! answers each pause (an engine command, a name nothing defines, a clock or file request) until the script completes, fails, or the time the
//! caller gave is spent; `wait` continues a script that was left waiting; `check` type-checks a script against the commands and the variables of
//! the session without running it. `host::run` and `host::check` (a person's `nyx run` and `nyx check`) are one script on a kernel of their own.
//!
//! * variables, functions and imports of one script are there in the next (Monty feeds are a REPL); a worker that dies (memory, stack) is
//!   replaced from the dump taken after the last script that finished, so they are back
//! * a command that waits for a job (`solve_run`, `convergence_check`, `mesh_build`, `export_results`, `open_results`, `job_wait`, `queue_wait`,
//!   and `sweep_table` with `wait_s`) is served as: start the job without waiting, then poll it; when the caller's time is spent the script
//!   stays paused at the call and the answer is `Step::Running`. The polling is the host's, not the script's: it is not a command the script
//!   sent, so it does not count against `Limits::calls`
//! * `nyx.aio.<command>` is the pollable commands as futures (`await asyncio.gather(...)`); a future left pending when a script ends has its
//!   job cancelled
//! * the project-discarding commands (`is_destructive`) are refused unless the run says they are allowed

use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use crate::local_pool::{
    on_print_sync, Checkout, Pool, PoolConfig, PoolError, ReplConfig, ResumeValue, TurnEvent,
};
use monty_types::{
    CallArgs, DateTimeSource, ExcType, MontyException, MontyObject, MontyUuid, NameLookupResult,
    NamedValues, OsPolicy, ProcessTime, RandomSeed, RandomStart, ResourceLimits, SleepMode,
};
use nyx_engine::Engine;
use serde_json::{json, Value};

use crate::convert::{args_json, from_object_with_limits, try_to_object, ConvertLimits};
use crate::{find_worker, lint, stubs, trace, Limits, Options, Outcome};

/// The commands that wait for a job. Each is served by starting the job and polling it, and each has an `nyx.aio` twin.
pub const POLLABLE: &[&str] = &[
    "solve_run",
    "convergence_check",
    "mesh_build",
    "export_results",
    "open_results",
    "job_wait",
    "queue_wait",
    "circuit_sweep",
    "sensitivity_run",
    "optimize_run",
];

/// How often the host asks the engine whether a job has finished.
const POLL: Duration = Duration::from_millis(20);

/// Maximum duration accepted for script execution or job waits (24 hours), preventing host `Duration`/`Instant` panics.
pub const MAX_TIMEOUT: Duration = Duration::from_secs(86_400);

/// Parses a timeout in seconds into a [`Duration`] clamped to [`MAX_TIMEOUT`], rejecting non-finite or negative values.
pub fn parse_timeout_secs(t: f64, field: &str) -> Result<Duration, String> {
    if !t.is_finite() || t < 0.0 {
        return Err(format!(
            "`{field}` must be a finite non-negative number of seconds, got {t}"
        ));
    }
    let d = Duration::try_from_secs_f64(t)
        .map_err(|e| format!("`{field}` ({t} s) overflows Duration: {e}"))?;
    Ok(d.min(MAX_TIMEOUT))
}

/// Commands that discard the project or a part of it.
pub fn is_destructive(name: &str) -> bool {
    matches!(
        name,
        "project_new" | "project_load" | "project_open" | "store_open" | "open_results"
    ) || name.starts_with("remove_")
}

fn is_disk_write_command(cmd: &str, args: &Value) -> bool {
    matches!(
        cmd,
        "project_save"
            | "export_results"
            | "export_step"
            | "export_vtu"
            | "export_glb"
            | "export_gds"
            | "circuit_export"
            | "macromodel_export"
            | "vvuq_export"
            | "store_save"
            | "sweep_export"
    ) || (cmd == "figure" && args.get("path").is_some_and(|v| !v.is_null()))
        || (cmd == "sweep_run" && args.get("checkpoint_path").is_some_and(|v| !v.is_null()))
}

/// Scans `src` for calls to destructive commands (`nyx.<cmd>(...)` or `nyx.call("<cmd>", ...)`).
/// Returns deduplicated command names in source order, or an empty `Vec` on parse error.
pub fn destructive_commands(src: &str) -> Vec<String> {
    use ruff_python_ast::visitor::{walk_expr, Visitor};
    use ruff_python_ast::Expr;

    let src = src.strip_prefix('\u{feff}').unwrap_or(src);
    let Ok(parsed) = ruff_python_parser::parse_module(src) else {
        return Vec::new();
    };
    struct Collect {
        found: Vec<String>,
    }
    impl Collect {
        fn push(&mut self, name: &str) {
            if is_destructive(name) && !self.found.iter().any(|x| x == name) {
                self.found.push(name.to_string());
            }
        }
    }
    impl<'a> Visitor<'a> for Collect {
        fn visit_expr(&mut self, e: &'a Expr) {
            if let Expr::Call(c) = e {
                if let Expr::Attribute(a) = &*c.func {
                    if matches!(&*a.value, Expr::Name(n) if n.id.as_str() == "nyx") {
                        let attr = a.attr.as_str();
                        if attr == "call" {
                            if let Some(Expr::StringLiteral(s)) = c.arguments.args.first() {
                                self.push(s.value.to_str());
                            }
                        } else {
                            self.push(attr);
                        }
                    }
                }
            }
            walk_expr(self, e);
        }
    }
    let mut c = Collect { found: Vec::new() };
    for stmt in &parsed.syntax().body {
        c.visit_stmt(stmt);
    }
    c.found
}

/// Commands that trigger outbound network requests (denied during sandboxed script execution).
pub fn is_network_command(name: &str, args: &Value) -> bool {
    name == "fetch_material"
        || (name == "search_remote_materials"
            && args.get("live").and_then(Value::as_bool) == Some(true))
}

/// What a script that is not finished is waiting for.
#[derive(Debug)]
pub struct Progress {
    /// what the script printed since the last answer
    pub printed: Vec<String>,
    pub calls: u64,
    /// the command and job it waits for
    pub waiting: String,
}

/// The answer to `run` and `wait`.
#[derive(Debug)]
pub enum Step {
    Done(Outcome),
    Running(Progress),
}

/// What a failed script gave back: its error message/traceback together with every line printed before the failure.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RunError {
    pub message: String,
    pub printed: Vec<String>,
    pub calls: u64,
}

impl RunError {
    pub fn new(message: impl Into<String>) -> Self {
        Self {
            message: message.into(),
            printed: Vec::new(),
            calls: 0,
        }
    }
}

impl std::fmt::Display for RunError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for RunError {}

impl From<String> for RunError {
    fn from(message: String) -> Self {
        Self::new(message)
    }
}

impl From<&str> for RunError {
    fn from(message: &str) -> Self {
        Self::new(message)
    }
}

impl std::ops::Deref for RunError {
    type Target = str;

    fn deref(&self) -> &str {
        &self.message
    }
}

/// What kind of background work `Poll` tracks.
enum PollKind {
    Job(u64),
    Sweep { sweep: u64 },
}

/// A job or sweep the host polls for a script.
struct Poll {
    cmd: String,
    kind: PollKind,
    started: Instant,
    /// the call's own timeout (`job_wait`, `queue_wait`, `sweep_table`): at it the call returns the entry/table
    timeout: Option<Duration>,
}

enum Fut {
    Ready(Result<Value, String>),
    Poll(Poll),
}

enum Paused {
    Call(Poll),
    Futures(Vec<u32>),
}

enum Next {
    Event(TurnEvent),
    PollCall(Poll),
    Settle(Vec<u32>),
    Resume,
}

enum Fail {
    /// the script failed; the session is fine
    Soft(String),
    /// the worker is gone or out of step: the session is replaced
    Fatal(String),
}

enum Act {
    Value(Result<Value, String>),
    Poll(Poll),
    Future,
}

enum Polled {
    Pending,
    Done(Result<Value, String>),
}

/// The clock is refused, `random` is seeded, sleeping returns at once: a run gives the same numbers every time.
fn os_policy() -> OsPolicy {
    OsPolicy {
        datetime: DateTimeSource::CallHost,
        sleep: SleepMode::Zero,
        process_time: ProcessTime::Zero,
        random_start: RandomStart::Seed(RandomSeed::Int(0.into())),
        ..OsPolicy::default()
    }
}

fn session_suspension_cap(limits: &Limits) -> usize {
    limits.calls.saturating_mul(64).max(2_000_000)
}

fn is_ignorable_dynamic_type_error(rule: &str, block: &str) -> bool {
    match rule {
        "invalid-syntax"
        | "unresolved-import"
        | "unresolved-reference"
        | "missing-argument"
        | "unknown-argument"
        | "too-many-positional-arguments"
        | "duplicate-kwarg" => false,
        "unresolved-attribute" => {
            !block.contains("_Nyx") && !block.contains("`nyx`") && !block.contains("Module `")
        }
        "unsupported-operator"
        | "not-subscriptable"
        | "unsupported-subscripting"
        | "no-matching-overload"
        | "invalid-argument-type"
        | "not-iterable"
        | "unsupported-bool-conversion"
        | "invalid-assignment"
        | "invalid-return-type"
        | "invalid-key"
        | "invalid-type-arguments"
        | "call-non-callable"
        | "possibly-missing-attribute"
        | "possibly-missing-implicit-call"
        | "possibly-unbound-attribute"
        | "index-out-of-bounds"
        | "redundant-cast"
        | "conflicting-declarations"
        | "unused-ignore-comment" => true,
        _ => false,
    }
}

/// Returns true when Ruff `ty` diagnostics consist exclusively of dynamic-Python value inference false positives
/// (`UX-E3-4`, e.g. mixed list/tuple dict subtraction or `sorted(..., reverse=True)`), with no structural/name/syntax errors.
fn is_dynamic_type_noise_only(diagnostics: &str) -> bool {
    let mut blocks: Vec<(&str, String)> = Vec::new();
    let mut in_error_block = false;
    for line in diagnostics.lines() {
        let trimmed = line.trim_start();
        if let Some(rest) = trimmed.strip_prefix("error[") {
            if let Some(end_bracket) = rest.find("]:") {
                let rule = &rest[..end_bracket];
                blocks.push((rule, line.to_string()));
                in_error_block = true;
                continue;
            }
        }
        if trimmed.starts_with("warning[")
            || trimmed.starts_with("info[")
            || trimmed.starts_with("Found ")
        {
            in_error_block = false;
            continue;
        }
        if in_error_block {
            if let Some((_, ref mut body)) = blocks.last_mut() {
                body.push('\n');
                body.push_str(line);
            }
        }
    }
    !blocks.is_empty()
        && blocks
            .iter()
            .all(|(rule, block)| is_ignorable_dynamic_type_error(rule, block))
}

fn repl_config(engine: &Engine, limits: &Limits) -> Result<ReplConfig, String> {
    let max_feed = parse_timeout_secs(limits.seconds, "limits.seconds")?;
    let rl = ResourceLimits::default()
        .max_feed_duration(max_feed)
        .max_memory(limits.memory_bytes)
        .max_recursion_depth(limits.depth)
        .max_suspensions(session_suspension_cap(limits));
    Ok(ReplConfig {
        script_name: "script".to_string(),
        limits: Some(rl),
        type_check: true,
        type_check_stubs: Some(stubs::nyx_pyi(engine)),
        print_flush_interval: Some(Duration::ZERO),
        os_policy: os_policy(),
        ..ReplConfig::default()
    })
}

/// The `nyx` module a script sees: one function per command of the catalog, `call`, and `aio` with the pollable commands as async functions.
fn nyx_module(engine: &Engine) -> NamedValues {
    let mut names: Vec<String> = engine.catalog().into_iter().map(|c| c.name).collect();
    names.push("call".to_string());
    names.push("_txn_begin".to_string());
    names.push("_txn_commit".to_string());
    names.push("_txn_rollback".to_string());
    let mut attrs: Vec<(MontyObject, MontyObject)> = names
        .iter()
        .map(|n| {
            (
                MontyObject::string(n.as_str()),
                MontyObject::function(n.as_str(), None),
            )
        })
        .collect();
    let aio = MontyObject::module(
        "nyx.aio",
        MontyUuid::from_u128(0x006e_7978_5f61_696f),
        POLLABLE.iter().map(|n| {
            (
                MontyObject::string(*n),
                MontyObject::async_function(format!("aio_{n}"), None),
            )
        }),
    );
    attrs.push((MontyObject::string("aio"), aio));
    let special = MontyObject::module(
        "nyx.special",
        MontyUuid::from_u128(0x006e_7978_7370_6563),
        crate::special::FUNCTIONS.iter().map(|n| {
            (
                MontyObject::string(*n),
                MontyObject::function(format!("special_{n}"), None),
            )
        }),
    );
    attrs.push((MontyObject::string("special"), special));
    let module = MontyObject::module(
        "nyx",
        MontyUuid::from_u128(0x6e79_785f_7363_7269_7074),
        attrs,
    );
    let mut inputs = NamedValues::new();
    inputs.push("nyx", module);
    inputs
}

fn params_input(params: &Value) -> Result<NamedValues, String> {
    let mut i = NamedValues::new();
    i.push("params", try_to_object(params, ConvertLimits::default())?);
    Ok(i)
}

/// Filters internal prelude frames and rewrites `<python-input-*>` filenames to the active script name.
fn clean_exception(exc: &MontyException, script_name: &str) -> MontyException {
    let frames = exc
        .traceback()
        .iter()
        .filter(|f| {
            f.filename != "<python-input-0>"
                && !f
                    .preview_line
                    .as_deref()
                    .is_some_and(|l| l.contains("_nyx_host"))
                && !f
                    .frame_name
                    .as_deref()
                    .is_some_and(|n| n.starts_with("_nyx_"))
        })
        .cloned()
        .map(|mut f| {
            if f.filename.starts_with("<python-input-") && f.filename.ends_with('>') {
                f.filename = script_name.to_string();
            }
            f
        })
        .collect();
    MontyException::with_traceback(exc.exc_type(), exc.message().map(str::to_owned), frames)
        .with_data(exc.data().clone())
}

/// What the pool's error means to the person who wrote the script.
pub(crate) fn explain(e: PoolError, limits: &Limits, script_name: &str) -> String {
    match e {
        PoolError::Runtime(exc) => clean_exception(&exc, script_name).to_string(),
        PoolError::Typing(t) => format!("the script failed the static check, nothing ran:\n{t}"),
        PoolError::Timeout { timeout } => format!("the script computed for more than {timeout:?} and was stopped (limit `seconds` = {} s of script time; engine time is not counted)", limits.seconds),
        PoolError::Crashed { cause, .. } => format!(
            "the script worker stopped ({cause:?}). Most likely the script used more than {} MiB of memory (limit `memory_bytes`) or overflowed the stack; the engine was not affected",
            limits.memory_bytes >> 20
        ),
        other => other.to_string(),
    }
}

/// An exception the script can catch for a name the host refuses.
fn refuse(kind: ExcType, text: impl Into<String>) -> ResumeValue {
    ResumeValue::Error(MontyException::new(kind, Some(text.into())))
}

fn reply(name: &str, r: Result<Value, String>) -> ResumeValue {
    match r.and_then(|v| try_to_object(&v, ConvertLimits::default())) {
        Ok(obj) => ResumeValue::Return(obj),
        Err(e) => refuse(ExcType::RuntimeError, format!("{name}: {e}")),
    }
}

/// The command a call names, and its arguments as the engine's JSON (`nyx.call("cmd", {...})` names it first).
fn command_of(name: &str, args: &CallArgs) -> Result<(String, Value), String> {
    if name == "call" {
        let cmd = args
            .arg(0)
            .and_then(|a| a.as_str().map(str::to_string))
            .ok_or("nyx.call needs the command name first")?;
        Ok((cmd, args_json(args, 1)?))
    } else {
        Ok((name.to_string(), args_json(args, 0)?))
    }
}

/// Starts the job of a command that waits for one, or says it is a plain command (`None`).
fn start_poll(engine: &mut Engine, cmd: &str, a: &Value) -> Result<Option<Poll>, String> {
    let mk_job = |job: u64, timeout: Option<Duration>| Poll {
        cmd: cmd.to_string(),
        kind: PollKind::Job(job),
        started: Instant::now(),
        timeout,
    };
    match cmd {
        "solve_run" | "convergence_check" | "mesh_build" | "export_results" | "open_results"
        | "circuit_sweep" | "sensitivity_run" | "optimize_run" => {
            if a.get("wait").and_then(Value::as_bool) == Some(false) {
                return Ok(None);
            }
            if cmd == "convergence_check" && a.get("dry_run").and_then(Value::as_bool) == Some(true)
            {
                return Ok(None);
            }
            let mut b = a.clone();
            b["wait"] = json!(false);
            let r = engine.call(cmd, &b).map_err(|e| e.to_string())?;
            let job = r
                .get("job")
                .and_then(Value::as_u64)
                .ok_or_else(|| format!("{cmd} did not start a job: {r}"))?;
            Ok(Some(mk_job(job, None)))
        }
        "job_wait" | "queue_wait" => {
            let Some(job) = a.get("id").and_then(Value::as_u64) else {
                return Ok(None);
            }; // the engine says what is wrong with the arguments
            let timeout = match a.get("timeout_s") {
                None | Some(Value::Null) => {
                    if cmd == "queue_wait" {
                        return Ok(None);
                    }
                    None
                }
                Some(v) => {
                    let Some(t) = v.as_f64() else {
                        return Err(
                            "`timeout_s` must be a finite non-negative number of seconds"
                                .to_string(),
                        );
                    };
                    Some(parse_timeout_secs(t, "timeout_s")?)
                }
            };
            Ok(Some(mk_job(job, timeout)))
        }
        "sweep_table" => {
            let Some(sweep) = a.get("sweep").and_then(Value::as_u64) else {
                return Ok(None);
            };
            match a.get("wait_s") {
                None | Some(Value::Null) => Ok(None),
                Some(v) => {
                    let Some(t) = v.as_f64() else {
                        return Err(
                            "`wait_s` must be a finite non-negative number of seconds".to_string()
                        );
                    };
                    let dur = parse_timeout_secs(t, "wait_s")?;
                    if t > 0.0 {
                        Ok(Some(Poll {
                            cmd: "sweep_table".to_string(),
                            kind: PollKind::Sweep { sweep },
                            started: Instant::now(),
                            timeout: Some(dur),
                        }))
                    } else {
                        Ok(None)
                    }
                }
            }
        }
        _ => Ok(None),
    }
}

/// Asks the engine once whether the job or sweep has finished (applying its outcome when it has).
fn poll_once(engine: &mut Engine, p: &Poll) -> Polled {
    match p.kind {
        PollKind::Job(job) => {
            match engine.call("job_wait", &json!({ "id": job, "timeout_s": 0.0 })) {
                Ok(v) if v.get("waiting").and_then(Value::as_bool) == Some(true) => {
                    if let Some(t) = p.timeout {
                        if p.started.elapsed() >= t {
                            return Polled::Done(Ok(v));
                        }
                    } else if let Some(why) = engine.job_blocked(job) {
                        return Polled::Done(Err(format!("job {job} cannot start: {why}")));
                    }
                    Polled::Pending
                }
                Ok(v) => Polled::Done(Ok(v)),
                Err(e) => Polled::Done(Err(e.to_string())),
            }
        }
        PollKind::Sweep { sweep } => {
            match engine.call("sweep_table", &json!({ "sweep": sweep, "wait_s": 0.0 })) {
                Ok(v) => {
                    if v.get("complete").and_then(Value::as_bool) == Some(true)
                        || p.timeout.is_some_and(|t| p.started.elapsed() >= t)
                    {
                        Polled::Done(Ok(v))
                    } else {
                        Polled::Pending
                    }
                }
                Err(e) => Polled::Done(Err(e.to_string())),
            }
        }
    }
}

#[derive(Clone)]
struct TxnFrame {
    snap: nyx_engine::EngineSnapshot,
    armed: bool,
    is_outer_atomic: bool,
}

/// A Monty session that outlives a script.
pub struct Kernel {
    pool: Pool,
    check_pool: Pool,
    repl: ReplConfig,
    active_script_name: String,
    limits: Limits,
    opts: Options,
    session: Option<Checkout>,
    /// the session after the prelude and after each script that finished: what a replacement worker starts from
    dump: Option<Vec<u8>>,
    out: Arc<Mutex<String>>,
    paused: Option<Paused>,
    futs: HashMap<u32, Fut>,
    calls: u64,
    session_suspensions: u64,
    allow_destructive: bool,
    /// extra folders alongside `opts.root` that script path arguments may name
    extra_roots: Vec<PathBuf>,
    /// the engine's path roots before the run that is still going, to put back
    roots_before: Option<Vec<PathBuf>>,
    /// stack of active opt-in rollback frames (`atomic=true` outer frame and nested `with nyx.transaction():` scopes)
    txns: Vec<TxnFrame>,
}

/// Appends as much of `text` as fits within `cap` bytes of `out`, snapping down to a UTF-8 character boundary.
pub fn push_bounded_output(out: &mut String, cap: usize, text: &str) {
    let rem = cap.saturating_sub(out.len());
    if rem > 0 {
        let mut end = text.len().min(rem);
        while end > 0 && !text.is_char_boundary(end) {
            end -= 1;
        }
        if end > 0 {
            out.push_str(&text[..end]);
        }
    }
}

macro_rules! printer {
    ($k:expr) => {{
        let sink = $k.out.clone();
        let cap = $k.limits.output_bytes;
        let cb = $k.opts.on_print.clone();
        on_print_sync(move |_stream, text| {
            let mut o = sink.lock().unwrap();
            push_bounded_output(&mut o, cap, text);
            drop(o);
            if let Some(ref f) = cb {
                f(text);
            }
        })
    }};
}

impl Kernel {
    /// A kernel for `engine`'s catalog. No process is started until the first script.
    pub fn new(engine: &Engine, limits: Limits, opts: Options) -> Result<Kernel, String> {
        let feed_timeout = parse_timeout_secs(limits.seconds, "limits.seconds")?;
        let repl = repl_config(engine, &limits)?;
        let worker = opts.worker.clone().or_else(find_worker).ok_or_else(|| {
            "the script worker program `nyx-script-worker` was not found next to this program (build it with `cargo build --release -p nyx-script`, or name it in NYX_SCRIPT_WORKER)".to_string()
        })?;
        let mut cfg = PoolConfig::subprocess(worker.clone());
        cfg.min_processes = 0;
        cfg.max_processes = 1;
        cfg.max_checkouts_per_worker = Some(1);
        // a hang the sandbox's own limits cannot see (the time between two commands, counted without the engine's answers)
        cfg.request_timeout = Some(feed_timeout.saturating_add(Duration::from_secs(10)));
        let pool = Pool::new(cfg).map_err(|e| explain(e, &limits, &repl.script_name))?;
        let mut check_cfg = PoolConfig::subprocess(worker);
        check_cfg.min_processes = 0;
        check_cfg.max_processes = 1;
        check_cfg.max_checkouts_per_worker = Some(64);
        check_cfg.request_timeout = Some(feed_timeout.saturating_add(Duration::from_secs(10)));
        let check_pool =
            Pool::new(check_cfg).map_err(|e| explain(e, &limits, &repl.script_name))?;
        let active_script_name = repl.script_name.clone();
        Ok(Kernel {
            pool,
            check_pool,
            repl,
            active_script_name,
            limits,
            opts,
            session: None,
            dump: None,
            out: Arc::new(Mutex::new(String::new())),
            paused: None,
            futs: HashMap::new(),
            calls: 0,
            session_suspensions: 0,
            allow_destructive: true,
            extra_roots: Vec::new(),
            roots_before: None,
            txns: Vec::new(),
        })
    }

    /// The name the static check gives the script in its messages (`file.nys:2:1`). It is the name of the session, so it is set before the first
    /// script: `nyx run` and `nyx check` name their file; the MCP server's kernel, which serves many scripts, keeps a neutral one.
    pub fn set_script_name(&mut self, name: &str) {
        self.repl.script_name = name.to_string();
        self.active_script_name = name.to_string();
    }

    /// Adds extra allowed path roots alongside `Options::root` for script path confinement.
    pub fn set_extra_roots(&mut self, extra: Vec<PathBuf>) {
        self.extra_roots = extra;
    }

    /// What the script that has not finished is waiting for.
    pub fn waiting(&self) -> Option<String> {
        self.paused.as_ref().map(|p| match p {
            Paused::Call(c) => match c.kind {
                PollKind::Job(job) => format!("{} (job {job})", c.cmd),
                PollKind::Sweep { sweep } => format!("sweep_table (sweep {sweep})"),
            },
            Paused::Futures(ids) => format!("{} future(s) started with nyx.aio", ids.len()),
        })
    }

    /// The engine job the script that has not finished is waiting for (none when it waits for a sweep or futures): a host asks the engine about it.
    pub fn waiting_job(&self) -> Option<u64> {
        match self.paused.as_ref()? {
            Paused::Call(c) => match c.kind {
                PollKind::Job(job) => Some(job),
                PollKind::Sweep { .. } => None,
            },
            Paused::Futures(_) => None,
        }
    }

    fn take_printed(&self) -> Vec<String> {
        let mut o = self.out.lock().unwrap_or_else(|p| p.into_inner());
        let lines = o.lines().map(str::to_string).collect();
        o.clear();
        lines
    }

    /// Feeds `src` to the session. It returns when the script is finished, or when `wait` is spent and it is waiting for a job.
    pub fn run(
        &mut self,
        engine: &mut Engine,
        name: &str,
        src: &str,
        params: Option<&Value>,
        wait: Option<Duration>,
        allow_destructive: bool,
    ) -> Result<Step, RunError> {
        self.run_with_atomic(engine, name, src, params, wait, allow_destructive, false)
    }

    /// Feeds `src` to the session with optional two-tier CoW rollback (`atomic`).
    ///
    /// When `atomic` is `true`, both [`Engine::snapshot_state`] and the pre-script worker dump are captured
    /// before execution. Any error rolls back `Engine` and drops the dirty worker so the next turn restores
    /// from the pre-script dump, UNLESS a `POLLABLE` command started or a disk-writing export succeeded
    /// (which immediately auto-commits and disarms all active transactions).
    #[allow(clippy::too_many_arguments)]
    pub fn run_with_atomic(
        &mut self,
        engine: &mut Engine,
        name: &str,
        src: &str,
        params: Option<&Value>,
        wait: Option<Duration>,
        allow_destructive: bool,
        atomic: bool,
    ) -> Result<Step, RunError> {
        let src = src.strip_prefix('\u{feff}').unwrap_or(src);
        // a branch on a value of the point in a function given as a formula (S6): refused before anything runs, with the line. It reads this
        // script only: a function defined by an earlier script and given as a formula here is not seen
        trace::guard(name, src)?;
        lint::check(name, src, engine)
            .map_err(|e| RunError::new(format!("the script failed the static check:\n{e}")))?;
        if let Some(w) = self.waiting() {
            return Err(RunError::new(format!("a script is still running, waiting for {w}: continue it with script_wait, or abandon it with script_wait cancel")));
        }
        if atomic {
            // Ensure pre-script VM dump matches idle worker state (or force prelude init on fresh session).
            if let Some(ref mut s) = self.session {
                if let Ok(d) = s.dump() {
                    self.dump = Some(d);
                }
            } else if self.dump.is_none() {
                let s = self.open_session(engine).map_err(RunError::new)?;
                self.session = Some(s);
            }
        }
        engine.clear_inline_images();
        self.active_script_name = name.to_string();
        self.calls = 0;
        self.allow_destructive = allow_destructive;
        self.out.lock().unwrap_or_else(|p| p.into_inner()).clear();
        let before = engine.path_roots().to_vec();
        let mut roots = Vec::with_capacity(1 + self.extra_roots.len());
        roots.push(self.opts.root.clone());
        for extra in &self.extra_roots {
            if !roots.contains(extra) {
                roots.push(extra.clone());
            }
        }
        engine.set_path_roots(roots)?;
        self.roots_before = Some(before);
        // the runs the script makes keep its text and hash (S4)
        engine.set_script(Some((name.to_string(), src.to_string())));
        let base_depth = self.txns.len();
        if atomic {
            self.txns.push(TxnFrame {
                snap: engine.snapshot_state(),
                armed: true,
                is_outer_atomic: true,
            });
        }
        let deadline = wait.map(|w| Instant::now() + w);
        let params = params.cloned().unwrap_or_else(|| json!({}));
        let r = self.start(engine, name, src, &params, deadline);
        match &r {
            Ok(Step::Done(_)) => {
                self.txns.truncate(base_depth);
            }
            Ok(Step::Running(_)) => {}
            Err(_) => {
                let reset_vm = self.rollback_unwound_txns(engine, base_depth);
                if reset_vm {
                    if let Some(s) = self.session.take() {
                        let _ = s.terminate();
                    }
                    self.session_suspensions = 0;
                }
            }
        }
        self.after(engine, &r);
        r
    }

    fn disarm_txns(&mut self) {
        for f in &mut self.txns {
            f.armed = false;
        }
    }

    fn rollback_unwound_txns(&mut self, engine: &mut Engine, base_depth: usize) -> bool {
        let mut target_snap: Option<nyx_engine::EngineSnapshot> = None;
        let mut outer_rolled_back = false;
        while self.txns.len() > base_depth {
            if let Some(frame) = self.txns.pop() {
                if frame.armed {
                    if frame.is_outer_atomic {
                        outer_rolled_back = true;
                    }
                    target_snap = Some(frame.snap);
                }
            }
        }
        if let Some(snap) = target_snap {
            engine.restore_state(snap);
        }
        outer_rolled_back
    }

    /// Continues the script that is waiting; at the end of `wait` it may still be.
    pub fn wait(&mut self, engine: &mut Engine, wait: Option<Duration>) -> Result<Step, RunError> {
        if self.paused.is_none() {
            return Err(RunError::new("no script is running"));
        }
        let deadline = wait.map(|w| Instant::now() + w);
        let Some(mut s) = self.session.take() else {
            return Err(RunError::new("the script's session is gone"));
        };
        let r = self.advance(&mut s, engine, Next::Resume, deadline);
        let r = self.settle_session(s, r);
        if !matches!(r, Ok(Step::Running(_))) {
            let reset_vm = self.rollback_unwound_txns(engine, 0);
            if reset_vm {
                if let Some(sess) = self.session.take() {
                    let _ = sess.terminate();
                }
                self.session_suspensions = 0;
            }
        }
        self.after(engine, &r);
        r
    }

    /// Abandons the script that is waiting: its job or sweep is cancelled and the session starts again from the last script that finished.
    pub fn cancel(&mut self, engine: &mut Engine) -> Result<(), String> {
        let Some(p) = self.paused.take() else {
            return Err("no script is running".to_string());
        };
        self.txns.clear();
        if let Paused::Call(c) = &p {
            match c.kind {
                PollKind::Job(job) => {
                    let _ = engine.call("job_cancel", &json!({ "id": job }));
                }
                PollKind::Sweep { sweep } => {
                    let _ = engine.call("sweep_cancel", &json!({ "sweep": sweep }));
                }
            }
        }
        self.cancel_futures(engine);
        if let Some(s) = self.session.take() {
            let _ = s.terminate();
        }
        self.session_suspensions = 0;
        self.restore_engine(engine);
        engine.clear_inline_images();
        self.out.lock().unwrap_or_else(|p| p.into_inner()).clear();
        Ok(())
    }

    /// Clears the script session (variables, functions, and saved snapshot) without touching the engine.
    pub fn reset(&mut self) -> Result<(), String> {
        if let Some(w) = self.waiting() {
            return Err(format!("a script is still running, waiting for {w}: continue it with script_wait, or abandon it with script_wait cancel"));
        }
        if let Some(s) = self.session.take() {
            let _ = s.terminate();
        }
        self.dump = None;
        self.txns.clear();
        self.session_suspensions = 0;
        self.calls = 0;
        self.futs.clear();
        self.out.lock().unwrap_or_else(|p| p.into_inner()).clear();
        Ok(())
    }

    /// Returns the OS PIDs of idle workers in the stateless syntax/type-check pool (for verification).
    pub fn check_worker_pids(&self) -> Vec<u32> {
        self.check_pool.idle_worker_pids()
    }

    /// Parses and type-checks `src` against the commands and the variables of the session and runs nothing that matters: the session it is
    /// checked in is a copy of the kernel's, reset and recycled in `check_pool`.
    pub fn check(&mut self, engine: &mut Engine, name: &str, src: &str) -> Result<(), String> {
        let src = src.strip_prefix('\u{feff}').unwrap_or(src);
        trace::guard(name, src)?;
        lint::check(name, src, engine)
            .map_err(|e| format!("the script failed the static check:\n{e}"))?;
        let mut s = self.open_session_in(true, engine)?;
        let mut on_print = printer!(self);
        // the check happens before the first instruction; a script that passes it is stopped at its first engine command, which `check`
        // never answers
        let r = match s.feed(src, params_input(&json!({}))?, vec![], false, &mut on_print) {
            Ok(ev) => Ok(ev),
            Err(PoolError::Typing(diag)) if is_dynamic_type_noise_only(&diag) => {
                s.feed(src, params_input(&json!({}))?, vec![], true, &mut on_print)
            }
            Err(e) => Err(e),
        };
        let _ = s.finish();
        self.out.lock().unwrap_or_else(|p| p.into_inner()).clear();
        match r {
            Ok(_) => Ok(()),
            // pre-command evaluation runs with empty `params = {}`; allow missing `params[...]` lookup (`KeyError`) while still failing real runtime errors
            Err(PoolError::Runtime(exc)) if exc.exc_type() == ExcType::KeyError => Ok(()),
            Err(e) => Err(explain(e, &self.limits, name)),
        }
    }

    // ---- the session ----

    /// A new session: restored from the last dump, or fresh with the prelude (the symbolic values and the `nyx` object that traces a function
    /// given as a formula, S6). The prelude makes no engine command, is not type-checked (the stub declares its names) and is a feed of its own,
    /// so the script's tracebacks keep the script's line numbers.
    fn open_session(&mut self, engine: &Engine) -> Result<Checkout, String> {
        self.open_session_in(false, engine)
    }

    fn open_session_in(
        &mut self,
        use_check_pool: bool,
        engine: &Engine,
    ) -> Result<Checkout, String> {
        let pool = if use_check_pool {
            &self.check_pool
        } else {
            &self.pool
        };
        let mut c = pool
            .checkout(&self.repl)
            .map_err(|e| explain(e, &self.limits, &self.active_script_name))?;
        let mut on_print = printer!(self);
        if let Some(d) = &self.dump {
            c.restore(d.clone(), vec![], &mut on_print)
                .map_err(|e| explain(e, &self.limits, &self.active_script_name))?;
            if !use_check_pool && self.session.is_none() {
                self.session_suspensions = 0;
            }
            return Ok(c);
        }
        match c
            .feed(
                trace::prelude(engine),
                nyx_module(engine),
                vec![],
                true,
                &mut on_print,
            )
            .map_err(|e| explain(e, &self.limits, &self.active_script_name))?
        {
            TurnEvent::Complete(_) => {}
            _ => return Err("internal error: the script prelude paused".to_string()),
        }
        self.dump = c.dump().ok();
        if !use_check_pool && self.session.is_none() {
            self.session_suspensions = 0;
        }
        Ok(c)
    }

    fn start(
        &mut self,
        engine: &mut Engine,
        _name: &str,
        src: &str,
        params: &Value,
        deadline: Option<Instant>,
    ) -> Result<Step, RunError> {
        self.calls = 0;
        let session_cap = session_suspension_cap(&self.limits) as u64;
        if self.session.is_some()
            && self
                .session_suspensions
                .saturating_add(self.limits.calls as u64)
                >= session_cap
        {
            if let Some(old) = self.session.take() {
                let _ = old.terminate();
            }
            self.session_suspensions = 0;
        }
        let mut s = match self.session.take() {
            Some(s) => s,
            None => self.open_session(engine)?,
        };
        let mut on_print = printer!(self);
        let first = match s.feed(src, params_input(params)?, vec![], false, &mut on_print) {
            Ok(ev) => Ok(ev),
            Err(PoolError::Typing(diag)) if is_dynamic_type_noise_only(&diag) => {
                s.feed(src, params_input(params)?, vec![], true, &mut on_print)
            }
            Err(e) => Err(e),
        };
        let r = match first {
            Ok(ev) => self.advance(&mut s, engine, Next::Event(ev), deadline),
            Err(e) => Err(self.pool_fail(e)),
        };
        self.settle_session(s, r)
    }

    /// Puts the session back (a script that finished also updates the dump), or drops it when the worker is gone.
    fn settle_session(&mut self, mut s: Checkout, r: Result<Step, Fail>) -> Result<Step, RunError> {
        match r {
            Ok(step) => {
                if matches!(step, Step::Done(_)) {
                    if let Ok(d) = s.dump() {
                        self.dump = Some(d);
                    }
                }
                self.session = Some(s);
                Ok(step)
            }
            Err(Fail::Soft(m)) => {
                let printed = self.take_printed();
                self.session = Some(s);
                Err(RunError {
                    message: m,
                    printed,
                    calls: self.calls,
                })
            }
            Err(Fail::Fatal(m)) => {
                let printed = self.take_printed();
                let _ = s.terminate();
                self.paused = None;
                self.session_suspensions = 0;
                let back = if self.dump.is_some() {
                    "; the variables of the scripts that finished are back in a new worker"
                } else {
                    ""
                };
                Err(RunError {
                    message: format!("{m}{back}"),
                    printed,
                    calls: self.calls,
                })
            }
        }
    }

    /// Once a script has finished, failed or been abandoned: what it started is cancelled and the engine's globals are put back.
    fn after(&mut self, engine: &mut Engine, r: &Result<Step, RunError>) {
        if !matches!(r, Ok(Step::Running(_))) {
            self.paused = None;
            self.cancel_futures(engine);
            self.restore_engine(engine);
            engine.clear_inline_images();
        }
    }

    fn restore_engine(&mut self, engine: &mut Engine) {
        engine.set_script(None);
        if let Some(before) = self.roots_before.take() {
            let _ = engine.set_path_roots(before);
        }
    }

    fn cancel_futures(&mut self, engine: &mut Engine) {
        for (_, f) in self.futs.drain() {
            if let Fut::Poll(p) = f {
                match p.kind {
                    PollKind::Job(job) => {
                        let _ = engine.call("job_cancel", &json!({ "id": job }));
                    }
                    PollKind::Sweep { sweep } => {
                        let _ = engine.call("sweep_cancel", &json!({ "sweep": sweep }));
                    }
                }
            }
        }
    }

    fn pool_fail(&self, e: PoolError) -> Fail {
        let fatal_runtime = match &e {
            PoolError::Runtime(exc) => {
                let text = exc.to_string().to_lowercase();
                exc.exc_type() == ExcType::MemoryError
                    || text.contains("memoryerror")
                    || text.contains("memory limit")
                    || text.contains("suspension limit")
                    || text.contains("max_suspensions")
                    || text.contains("timeout")
                    || text.contains("time limit")
                    || text.contains("duration")
            }
            _ => false,
        };
        let soft = match &e {
            PoolError::Typing(_) => true,
            PoolError::Runtime(_) => !fatal_runtime,
            PoolError::Finished | PoolError::Timeout { .. } | PoolError::Crashed { .. } => false,
            _ => false,
        };
        let m = explain(e, &self.limits, &self.active_script_name);
        if soft {
            Fail::Soft(m)
        } else {
            Fail::Fatal(m)
        }
    }

    // ---- the driver ----

    /// Answers pauses until the script completes, fails, or has to wait past `deadline`.
    fn advance(
        &mut self,
        s: &mut Checkout,
        engine: &mut Engine,
        start: Next,
        deadline: Option<Instant>,
    ) -> Result<Step, Fail> {
        let mut on_print = printer!(self);
        let mut next = start;
        loop {
            next = match next {
                Next::Event(TurnEvent::Complete(v)) => {
                    const RETURN_LIMITS: ConvertLimits = ConvertLimits {
                        max_depth: 128,
                        max_nodes: 100_000,
                        max_bytes: 2 << 20,
                    };
                    let value =
                        from_object_with_limits(v.as_ref(), RETURN_LIMITS).map_err(Fail::Soft)?;
                    return Ok(Step::Done(Outcome {
                        value,
                        printed: self.take_printed(),
                        calls: self.calls,
                        images: engine.take_inline_images(),
                    }));
                }
                Next::Event(TurnEvent::FunctionCall {
                    function_name,
                    args,
                    call_id,
                    ..
                }) => {
                    if let Some(spec_fn) = function_name.strip_prefix("special_") {
                        self.session_suspensions += 1;
                        let rv = match crate::special::call_monty(spec_fn, &args) {
                            Ok(obj) => ResumeValue::Return(obj),
                            Err(exc) => ResumeValue::Error(exc),
                        };
                        Next::Event(s.resume(rv, &mut on_print).map_err(|e| self.pool_fail(e))?)
                    } else {
                        if !matches!(
                            function_name.as_str(),
                            "_txn_begin" | "_txn_commit" | "_txn_rollback"
                        ) {
                            self.calls += 1;
                            self.session_suspensions += 1;
                            if self.calls > self.limits.calls as u64 {
                                return Err(Fail::Fatal(format!(
                                    "call limit {} exceeded for this turn",
                                    self.limits.calls
                                )));
                            }
                        }
                        match self.act(engine, &function_name, call_id, &args) {
                            Act::Value(r) => Next::Event(
                                s.resume(reply(&function_name, r), &mut on_print)
                                    .map_err(|e| self.pool_fail(e))?,
                            ),
                            Act::Future => Next::Event(
                                s.resume(ResumeValue::Future, &mut on_print)
                                    .map_err(|e| self.pool_fail(e))?,
                            ),
                            Act::Poll(p) => Next::PollCall(p),
                        }
                    }
                }
                Next::Event(TurnEvent::ResolveFutures {
                    pending_call_ids, ..
                }) => {
                    self.session_suspensions += 1;
                    Next::Settle(pending_call_ids)
                }
                // a name nothing defines: Python's own NameError with the line
                Next::Event(TurnEvent::NameLookup { .. }) => {
                    self.session_suspensions += 1;
                    Next::Event(
                        s.resume_name_lookup(NameLookupResult::Undefined, &mut on_print)
                            .map_err(|e| self.pool_fail(e))?,
                    )
                }
                // files, imports of modules that are not built in, the clock: refused. The sandbox raises PermissionError (with the path) or
                // ModuleNotFoundError itself; the clock gets a sentence that says why.
                Next::Event(TurnEvent::OsCall { function_name, .. }) => {
                    self.session_suspensions += 1;
                    let clock = function_name.contains("time")
                        || function_name.contains("date")
                        || function_name.contains("now")
                        || function_name.contains("today");
                    let r = if clock {
                        refuse(ExcType::RuntimeError, "not available in nyx scripts: no clock (a run must give the same numbers every time)")
                    } else {
                        ResumeValue::NotHandled
                    };
                    Next::Event(s.resume(r, &mut on_print).map_err(|e| self.pool_fail(e))?)
                }
                Next::PollCall(p) => match self.poll_until(engine, &p, deadline) {
                    Some(r) => Next::Event(
                        s.resume(reply(&p.cmd, r), &mut on_print)
                            .map_err(|e| self.pool_fail(e))?,
                    ),
                    None => {
                        self.paused = Some(Paused::Call(p));
                        return Ok(Step::Running(self.progress()));
                    }
                },
                Next::Settle(ids) => match self.settle(engine, &ids, deadline) {
                    Some(results) => Next::Event(
                        s.resume_futures(results, &mut on_print)
                            .map_err(|e| self.pool_fail(e))?,
                    ),
                    None => {
                        self.paused = Some(Paused::Futures(ids));
                        return Ok(Step::Running(self.progress()));
                    }
                },
                Next::Resume => match self.paused.take() {
                    Some(Paused::Call(p)) => Next::PollCall(p),
                    Some(Paused::Futures(ids)) => Next::Settle(ids),
                    None => return Err(Fail::Soft("no script is running".to_string())),
                },
            };
        }
    }

    fn progress(&self) -> Progress {
        Progress {
            printed: self.take_printed(),
            calls: self.calls,
            waiting: self.waiting().unwrap_or_default(),
        }
    }

    /// One command of a script.
    fn act(&mut self, engine: &mut Engine, name: &str, call_id: u32, args: &CallArgs) -> Act {
        match name {
            "_txn_begin" => {
                self.txns.push(TxnFrame {
                    snap: engine.snapshot_state(),
                    armed: true,
                    is_outer_atomic: false,
                });
                return Act::Value(Ok(Value::Null));
            }
            "_txn_commit" => {
                let _ = self.txns.pop();
                return Act::Value(Ok(Value::Null));
            }
            "_txn_rollback" => {
                if let Some(frame) = self.txns.pop() {
                    if frame.armed {
                        engine.restore_state(frame.snap);
                    }
                }
                return Act::Value(Ok(Value::Null));
            }
            _ => {}
        }
        let (is_aio, base) = match name.strip_prefix("aio_") {
            Some(b) => (true, b),
            None => (false, name),
        };
        let (cmd, a) = match command_of(base, args) {
            Ok(x) => x,
            Err(e) => return self.value_or_future(is_aio, call_id, Err(e)),
        };
        if !self.allow_destructive && is_destructive(&cmd) {
            let e = format!("{cmd} discards the project or a part of it: it is refused unless script_run is called with allow_destructive true");
            return self.value_or_future(is_aio, call_id, Err(e));
        }
        if is_network_command(&cmd, &a) {
            let e =
                format!("{cmd}: outbound network access is refused in sandboxed script execution");
            return self.value_or_future(is_aio, call_id, Err(e));
        }
        let is_pollable = POLLABLE.contains(&cmd.as_str());
        match start_poll(engine, &cmd, &a) {
            Ok(Some(p)) if is_aio => {
                self.disarm_txns();
                self.futs.insert(call_id, Fut::Poll(p));
                Act::Future
            }
            Ok(Some(p)) => {
                self.disarm_txns();
                Act::Poll(p)
            }
            Ok(None) => {
                let r = engine.call(&cmd, &a).map_err(|e| e.to_string());
                if r.is_ok() && (is_pollable || is_disk_write_command(&cmd, &a)) {
                    self.disarm_txns();
                }
                self.value_or_future(is_aio, call_id, r)
            }
            Err(e) => self.value_or_future(is_aio, call_id, Err(e)),
        }
    }

    fn value_or_future(&mut self, is_aio: bool, call_id: u32, r: Result<Value, String>) -> Act {
        if is_aio {
            self.futs.insert(call_id, Fut::Ready(r));
            Act::Future
        } else {
            Act::Value(r)
        }
    }

    /// Polls one job until it has finished, its own timeout passed, or `deadline` (`None` when it was not finished by then).
    fn poll_until(
        &mut self,
        engine: &mut Engine,
        p: &Poll,
        deadline: Option<Instant>,
    ) -> Option<Result<Value, String>> {
        let mut progress_state = nyx_engine::ProgressStreamState::default();
        loop {
            if let PollKind::Job(job) = p.kind {
                engine.stream_job_progress(job, &mut progress_state);
                if p.timeout.is_none() {
                    if let Some(why) = engine.job_blocked(job) {
                        return Some(Err(format!("job {job} cannot start: {why}")));
                    }
                }
                let until_p = p.timeout.map(|t| p.started + t);
                let next = match (until_p, deadline) {
                    (Some(a), Some(b)) => Some(a.min(b)),
                    (a, b) => a.or(b),
                };
                let tick_cap = if engine.has_progress_sink() {
                    Duration::from_millis(150)
                } else {
                    Duration::from_millis(500)
                };
                let now = Instant::now();
                let wait =
                    next.map_or(tick_cap, |t| t.saturating_duration_since(now).min(tick_cap));
                match engine.wait_timeout(job, wait) {
                    Ok(v) if v.get("waiting").and_then(Value::as_bool) == Some(true) => {
                        engine.stream_job_progress(job, &mut progress_state);
                        if let Some(t) = p.timeout {
                            if p.started.elapsed() >= t {
                                return Some(Ok(v));
                            }
                        } else if let Some(why) = engine.job_blocked(job) {
                            return Some(Err(format!("job {job} cannot start: {why}")));
                        }
                        if deadline.is_some_and(|d| Instant::now() >= d) {
                            return None;
                        }
                    }
                    Ok(v) => {
                        engine.stream_job_progress(job, &mut progress_state);
                        return Some(Ok(v));
                    }
                    Err(e) => {
                        engine.stream_job_progress(job, &mut progress_state);
                        return Some(Err(e.to_string()));
                    }
                }
                continue;
            }
            if let Polled::Done(r) = poll_once(engine, p) {
                return Some(r);
            }
            if deadline.is_some_and(|d| Instant::now() >= d) {
                return None;
            }
            let sleep_dur = deadline.map_or(POLL, |d| {
                POLL.min(d.saturating_duration_since(Instant::now()))
            });
            if !sleep_dur.is_zero() {
                std::thread::sleep(sleep_dur);
            }
        }
    }

    /// Answers the futures that can be answered; waits until at least one can, or `deadline` (`None`).
    fn settle(
        &mut self,
        engine: &mut Engine,
        ids: &[u32],
        deadline: Option<Instant>,
    ) -> Option<Vec<(u32, ResumeValue)>> {
        let mut progress_states: HashMap<u32, nyx_engine::ProgressStreamState> = HashMap::new();
        loop {
            let mut out: Vec<(u32, ResumeValue)> = vec![];
            for id in ids {
                let done = match self.futs.get(id) {
                    Some(Fut::Ready(_)) => match self.futs.remove(id) {
                        Some(Fut::Ready(r)) => Some(("nyx.aio".to_string(), r)),
                        _ => None,
                    },
                    Some(Fut::Poll(p)) => {
                        if let PollKind::Job(job) = p.kind {
                            engine
                                .stream_job_progress(job, progress_states.entry(*id).or_default());
                        }
                        match poll_once(engine, p) {
                            Polled::Done(r) => {
                                if let PollKind::Job(job) = p.kind {
                                    engine.stream_job_progress(
                                        job,
                                        progress_states.entry(*id).or_default(),
                                    );
                                }
                                let cmd = p.cmd.clone();
                                self.futs.remove(id);
                                Some((cmd, r))
                            }
                            Polled::Pending => None,
                        }
                    }
                    None => Some((
                        "nyx.aio".to_string(),
                        Err("this future is not known to the host".to_string()),
                    )),
                };
                if let Some((cmd, r)) = done {
                    out.push((*id, reply(&cmd, r)));
                }
            }
            if !out.is_empty() {
                return Some(out);
            }
            if deadline.is_some_and(|d| Instant::now() >= d) {
                return None;
            }
            let sleep_dur = deadline.map_or(POLL, |d| {
                POLL.min(d.saturating_duration_since(Instant::now()))
            });
            if !sleep_dur.is_zero() {
                std::thread::sleep(sleep_dur);
            }
        }
    }
}

impl Drop for Kernel {
    fn drop(&mut self) {
        if let Some(s) = self.session.take() {
            let _ = s.finish();
        }
        self.pool.close();
        self.check_pool.close();
    }
}
