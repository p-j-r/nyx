// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Persistent headless stdio JSON-RPC 2.0 server (`nyx-mcp --rpc` / `nyx rpc`).
//!
//! Keeps a single stateful [`Engine`] warm in memory across sequential commands, slices long
//! [`JobRunner`](crate::jobs::JobRunner) jobs every 200 ms so `ping` and `notifications/cancelled`
//! remain responsive, supports cooperative cancellation of `optimize_run`/`sensitivity_run`, and
//! streams dense IEEE-754 array payloads right after a length-prefixed JSON header frame without
//! temporary HDF5 files on disk.

use crate::jobs::{JobId, JobState};
use crate::Engine;
use nyx_physics::Error;
use serde_json::{json, Value};
use std::collections::{HashSet, VecDeque};
use std::io::{self, BufRead, Write};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{mpsc, Arc, Mutex};
use std::time::Duration;

pub const PROTOCOL_VERSION: u32 = 1;
pub const BINARY_PROTOCOL: &str = "length_prefixed_le_v1";
pub const MAX_LINE_BYTES: usize = 16 * 1024 * 1024;
pub const MAX_BATCH_LEN: usize = 64;
pub const CHANNEL_CAP: usize = 256;
const SLICE: Duration = Duration::from_millis(200);

const POLLABLE_CMDS: &[&str] = &[
    "mesh_build",
    "solve_run",
    "convergence_check",
    "export_results",
    "open_results",
    "circuit_sweep",
    "sensitivity_run",
    "optimize_run",
];

#[derive(Debug)]
enum BoundedLine {
    Eof,
    Line(String),
    Bad(String),
    TooLarge(usize),
}

enum Incoming {
    Msg(Value),
    Bad(String),
    TooLarge(usize),
    Eof,
}

fn read_bounded_line<R: BufRead>(reader: &mut R, max_bytes: usize) -> io::Result<BoundedLine> {
    let mut buf_out = Vec::new();
    let mut oversized_len: Option<usize> = None;
    loop {
        let avail = match reader.fill_buf() {
            Ok(b) => b,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        };
        if avail.is_empty() {
            return Ok(if let Some(n) = oversized_len {
                BoundedLine::TooLarge(n)
            } else if buf_out.is_empty() {
                BoundedLine::Eof
            } else {
                if buf_out.last() == Some(&b'\r') {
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
                if buf_out.last() == Some(&b'\r') {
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

fn id_key(v: &Value) -> Option<String> {
    if v.is_null() {
        None
    } else {
        Some(v.to_string())
    }
}

#[derive(Default)]
struct CancelState {
    ids: Mutex<HashSet<String>>,
    active_req: Mutex<Option<String>>,
}

impl CancelState {
    fn note_cancel(&self, cancel_flag: &AtomicBool, req_id: Option<&Value>) {
        match req_id.and_then(id_key) {
            Some(k) => {
                if self.active_req.lock().unwrap_or_else(|e| e.into_inner()).as_deref() == Some(k.as_str()) {
                    cancel_flag.store(true, Ordering::Release);
                }
                self.ids.lock().unwrap_or_else(|e| e.into_inner()).insert(k);
            }
            None => {
                cancel_flag.store(true, Ordering::Release);
            }
        }
    }

    fn set_active(&self, id: &Value) {
        *self.active_req.lock().unwrap_or_else(|e| e.into_inner()) = id_key(id);
    }

    fn clear_active(&self) {
        *self.active_req.lock().unwrap_or_else(|e| e.into_inner()) = None;
    }

    fn take_cancelled(&self, id: &Value) -> bool {
        let Some(k) = id_key(id) else { return false };
        self.ids.lock().unwrap_or_else(|e| e.into_inner()).remove(&k)
    }
}

fn spawn_reader<R: BufRead + Send + 'static>(
    mut reader: R,
    cancel_flag: Arc<AtomicBool>,
    cancel_state: Arc<CancelState>,
) -> mpsc::Receiver<Incoming> {
    let (tx, rx) = mpsc::sync_channel::<Incoming>(CHANNEL_CAP);
    let _ = std::thread::Builder::new().name("nyx-rpc-stdin".into()).spawn(move || loop {
        match read_bounded_line(&mut reader, MAX_LINE_BYTES) {
            Ok(BoundedLine::Eof) | Err(_) => {
                let _ = tx.send(Incoming::Eof);
                break;
            }
            Ok(BoundedLine::TooLarge(n)) => {
                if tx.send(Incoming::TooLarge(n)).is_err() {
                    break;
                }
            }
            Ok(BoundedLine::Bad(msg)) => {
                if tx.send(Incoming::Bad(msg)).is_err() {
                    break;
                }
            }
            Ok(BoundedLine::Line(line)) => {
                let trimmed = line.trim();
                if trimmed.is_empty() {
                    continue;
                }
                match serde_json::from_str::<Value>(trimmed) {
                    Ok(val) => {
                        if let Some(obj) = val.as_object() {
                            if obj.get("id").is_none()
                                && obj.get("method").and_then(Value::as_str) == Some("notifications/cancelled")
                            {
                                let req_id = obj.get("params").and_then(|p| p.get("id"));
                                cancel_state.note_cancel(&cancel_flag, req_id);
                                continue;
                            }
                        }
                        if tx.send(Incoming::Msg(val)).is_err() {
                            break;
                        }
                    }
                    Err(e) => {
                        if tx.send(Incoming::Bad(format!("parse error: {e}"))).is_err() {
                            break;
                        }
                    }
                }
            }
        }
    });
    rx
}

fn rpc_error(id: Value, code: i64, message: impl Into<String>, data: Option<Value>) -> Value {
    let mut err = serde_json::Map::new();
    err.insert("code".into(), json!(code));
    err.insert("message".into(), json!(message.into()));
    if let Some(d) = data {
        err.insert("data".into(), d);
    }
    json!({ "jsonrpc": "2.0", "id": id, "error": Value::Object(err) })
}

fn rpc_result(id: Value, result: Value) -> Value {
    json!({ "jsonrpc": "2.0", "id": id, "result": result })
}

fn send_json<W: Write>(writer: &mut W, msg: &Value) -> io::Result<()> {
    serde_json::to_writer(&mut *writer, msg).map_err(|e| io::Error::other(e.to_string()))?;
    writer.write_all(b"\n")?;
    writer.flush()
}

fn send_binary<W: Write>(writer: &mut W, id: &Value, arr: crate::reduce::BinaryArray) -> io::Result<()> {
    let header = rpc_result(
        id.clone(),
        json!({
            "binary_bytes": arr.bytes.len(),
            "dtype": arr.dtype,
            "shape": arr.shape,
            "meta": arr.meta,
        }),
    );
    serde_json::to_writer(&mut *writer, &header).map_err(|e| io::Error::other(e.to_string()))?;
    writer.write_all(b"\n")?;
    writer.write_all(&arr.bytes)?;
    writer.flush()
}

fn engine_error_reply(id: Value, cmd: &str, err: &Error) -> Value {
    if matches!(err, Error::Cancelled) {
        rpc_error(id, -32800, "cancelled", Some(json!({ "kind": "cancelled", "cmd": cmd })))
    } else {
        rpc_error(id, -32001, err.to_string(), Some(json!({ "kind": "engine_error", "cmd": cmd, "code": err.code() })))
    }
}

fn catalog_info(engine: &Engine) -> (String, usize) {
    let mut cmds = engine.catalog();
    cmds.sort_by(|a, b| a.name.cmp(&b.name));
    let count = cmds.len();
    let hash = nyx_store::util::hash_bytes(
        nyx_physics::canonical_json(&serde_json::to_value(&cmds).unwrap_or(Value::Null)).to_string().as_bytes(),
    );
    (hash, count)
}

fn cancel_all_open_jobs(engine: &Engine) {
    for info in engine.jobs().list() {
        if matches!(info.state, JobState::Queued | JobState::Running) {
            let _ = engine.jobs().cancel(info.id);
        }
    }
}

fn extract_id(obj: &serde_json::Map<String, Value>) -> Option<Value> {
    obj.get("id").cloned()
}

struct RpcIo<'a, W: Write> {
    rx: &'a mpsc::Receiver<Incoming>,
    backlog: &'a mut VecDeque<Incoming>,
    writer: &'a mut W,
    cancel_flag: &'a AtomicBool,
    cancel_state: &'a CancelState,
}

fn handle_call_blocking<W: Write>(
    engine: &mut Engine,
    id: &Value,
    cmd: &str,
    args: &Value,
    in_batch: bool,
    io: &mut RpcIo<'_, W>,
) -> io::Result<Value> {
    let is_pollable =
        !in_batch && POLLABLE_CMDS.contains(&cmd) && args.get("wait").and_then(Value::as_bool) != Some(false);

    if !is_pollable {
        let res = catch_unwind(AssertUnwindSafe(|| engine.call(cmd, args)));
        return Ok(match res {
            Ok(Ok(v)) => rpc_result(id.clone(), v),
            Ok(Err(e)) => engine_error_reply(id.clone(), cmd, &e),
            Err(_) => rpc_error(id.clone(), -32603, format!("internal error: panic during `{cmd}`"), None),
        });
    }

    let mut async_map = match args.as_object() {
        Some(m) => m.clone(),
        None => serde_json::Map::new(),
    };
    async_map.insert("wait".into(), json!(false));
    let async_args = Value::Object(async_map);
    let started = catch_unwind(AssertUnwindSafe(|| engine.call(cmd, &async_args)));
    let job_id: JobId = match started {
        Ok(Ok(v)) => match v.get("job").and_then(Value::as_u64) {
            Some(j) => j,
            None => return Ok(rpc_result(id.clone(), v)),
        },
        Ok(Err(e)) => return Ok(engine_error_reply(id.clone(), cmd, &e)),
        Err(_) => {
            return Ok(rpc_error(id.clone(), -32603, format!("internal error: panic starting `{cmd}`"), None));
        }
    };

    let mut cancel_sent = false;
    loop {
        if (io.cancel_flag.load(Ordering::Acquire) || io.cancel_state.take_cancelled(id)) && !cancel_sent {
            let _ = engine.jobs().cancel(job_id);
            cancel_sent = true;
        }
        let step = catch_unwind(AssertUnwindSafe(|| engine.wait_step(job_id, SLICE)));
        match step {
            Ok(Some(Ok(v))) => return Ok(rpc_result(id.clone(), v)),
            Ok(Some(Err(e))) => return Ok(engine_error_reply(id.clone(), cmd, &e)),
            Ok(None) => {}
            Err(_) => {
                let _ = engine.jobs().cancel(job_id);
                return Ok(rpc_error(
                    id.clone(),
                    -32603,
                    format!("internal error: panic while waiting for `{cmd}`"),
                    None,
                ));
            }
        }
        // Answer incoming pings without stalling; buffer anything else in arrival order.
        while let Ok(msg) = io.rx.try_recv() {
            match msg {
                Incoming::Msg(ref v)
                    if v.as_object().and_then(|m| m.get("method")).and_then(Value::as_str) == Some("ping") =>
                {
                    if let Some(pid) = v.as_object().and_then(extract_id) {
                        send_json(io.writer, &rpc_result(pid, json!({ "ok": true })))?;
                    }
                }
                other => io.backlog.push_back(other),
            }
        }
    }
}

fn dispatch_object<W: Write>(
    engine: &mut Engine,
    obj: &serde_json::Map<String, Value>,
    in_batch: bool,
    allow_binary: bool,
    io: &mut RpcIo<'_, W>,
) -> io::Result<(Option<Value>, bool)> {
    let Some(id) = extract_id(obj) else {
        // Notification (nothing expects a reply).
        return Ok((None, false));
    };
    if id.is_null() {
        return Ok((Some(rpc_error(Value::Null, -32600, "request `id` cannot be null", None)), false));
    }
    let Some(method) = obj.get("method").and_then(Value::as_str) else {
        return Ok((Some(rpc_error(id, -32600, "missing string `method`", None)), false));
    };
    let params = match obj.get("params") {
        None | Some(Value::Null) => Value::Object(serde_json::Map::new()),
        Some(v) if v.is_object() => v.clone(),
        Some(_) => return Ok((Some(rpc_error(id, -32602, "`params` must be an object or null", None)), false)),
    };

    if io.cancel_state.take_cancelled(&id) {
        return Ok((Some(rpc_error(id, -32800, "cancelled", None)), false));
    }

    match method {
        "initialize" => {
            let p_min = params.get("protocol_min").and_then(Value::as_u64).unwrap_or(PROTOCOL_VERSION as u64);
            let p_max = params.get("protocol_max").and_then(Value::as_u64).unwrap_or(PROTOCOL_VERSION as u64);
            let pv = PROTOCOL_VERSION as u64;
            if p_min > pv || p_max < pv {
                return Ok((
                    Some(rpc_error(
                        id,
                        -32000,
                        format!("unsupported protocol range [{p_min}, {p_max}]; server speaks v{PROTOCOL_VERSION}"),
                        Some(json!({ "supported_protocol": PROTOCOL_VERSION })),
                    )),
                    false,
                ));
            }
            let prov = crate::provenance::build_provenance();
            let (catalog_hash, command_count) = catalog_info(engine);
            Ok((
                Some(rpc_result(
                    id,
                    json!({
                        "protocol_version": PROTOCOL_VERSION,
                        "nyx_version": prov.nyx_version,
                        "git_commit": prov.git_commit,
                        "catalog_hash": catalog_hash,
                        "command_count": command_count,
                        "binary_protocol": BINARY_PROTOCOL,
                    }),
                )),
                false,
            ))
        }
        "ping" => Ok((Some(rpc_result(id, json!({ "ok": true }))), false)),
        "catalog" => Ok((Some(rpc_result(id, serde_json::to_value(engine.catalog()).unwrap_or(Value::Null))), false)),
        "shutdown" => {
            cancel_all_open_jobs(engine);
            Ok((Some(rpc_result(id, json!({ "ok": true }))), true))
        }
        "call" => {
            let Some(cmd) = params.get("cmd").and_then(Value::as_str).filter(|s| !s.is_empty()) else {
                return Ok((Some(rpc_error(id, -32602, "`params.cmd` must be a non-empty command name", None)), false));
            };
            let args = match params.get("args") {
                None | Some(Value::Null) => json!({}),
                Some(v) if v.is_object() => v.clone(),
                Some(_) => return Ok((Some(rpc_error(id, -32602, "`params.args` must be an object", None)), false)),
            };
            engine.clear_cancel();
            io.cancel_state.set_active(&id);
            let reply = handle_call_blocking(engine, &id, cmd, &args, in_batch, io);
            io.cancel_state.clear_active();
            engine.clear_cancel();
            Ok((Some(reply?), false))
        }
        "array" => {
            if !allow_binary || in_batch {
                return Ok((
                    Some(rpc_error(id, -32600, "method `array` cannot appear inside a JSON-RPC batch", None)),
                    false,
                ));
            }
            let Some(kind) = params.get("kind").and_then(Value::as_str) else {
                return Ok((
                    Some(rpc_error(
                        id,
                        -32602,
                        "`params.kind` is required (\"slice_grid\", \"field\", or \"mesh_points\")",
                        None,
                    )),
                    false,
                ));
            };
            let args = match params.get("args") {
                None | Some(Value::Null) => json!({}),
                Some(v) if v.is_object() => v.clone(),
                Some(_) => return Ok((Some(rpc_error(id, -32602, "`params.args` must be an object", None)), false)),
            };
            engine.clear_cancel();
            io.cancel_state.set_active(&id);
            let extracted = catch_unwind(AssertUnwindSafe(|| match kind {
                "slice_grid" => engine.eval_slice_grid_binary(&args),
                "field" => engine.extract_field_array_binary(&args),
                "mesh_points" => engine.extract_mesh_points_binary(&args),
                other => Err(Error::invalid(format!(
                    "unknown array kind '{other}' (expected \"slice_grid\", \"field\", or \"mesh_points\")"
                ))),
            }));
            io.cancel_state.clear_active();
            engine.clear_cancel();
            match extracted {
                Ok(Ok(arr)) => {
                    send_binary(io.writer, &id, arr)?;
                    Ok((None, false))
                }
                Ok(Err(e)) => Ok((Some(engine_error_reply(id, kind, &e)), false)),
                Err(_) => Ok((
                    Some(rpc_error(
                        id,
                        -32603,
                        format!("internal error: panic extracting binary array `{kind}`"),
                        None,
                    )),
                    false,
                )),
            }
        }
        other => Ok((Some(rpc_error(id, -32601, format!("method not found: '{other}'"), None)), false)),
    }
}

/// Runs the persistent headless NDJSON + binary-attachment JSON-RPC 2.0 loop until `shutdown` or EOF.
pub fn serve<R: BufRead + Send + 'static, W: Write>(engine: &mut Engine, reader: R, mut writer: W) -> io::Result<()> {
    let cancel_flag = engine.cancel_token();
    let cancel_state = Arc::new(CancelState::default());
    let rx = spawn_reader(reader, cancel_flag.clone(), cancel_state.clone());
    let mut backlog: VecDeque<Incoming> = VecDeque::new();
    let mut io = RpcIo {
        rx: &rx,
        backlog: &mut backlog,
        writer: &mut writer,
        cancel_flag: &cancel_flag,
        cancel_state: &cancel_state,
    };

    loop {
        let next = if let Some(item) = io.backlog.pop_front() {
            item
        } else {
            match io.rx.recv() {
                Ok(item) => item,
                Err(_) => Incoming::Eof,
            }
        };

        let mut should_exit = false;
        match next {
            Incoming::Eof => {
                cancel_all_open_jobs(engine);
                break;
            }
            Incoming::TooLarge(n) => {
                send_json(
                    io.writer,
                    &rpc_error(Value::Null, -32002, format!("request line exceeds {MAX_LINE_BYTES} bytes ({n})"), None),
                )?;
            }
            Incoming::Bad(msg) => {
                send_json(io.writer, &rpc_error(Value::Null, -32700, msg, None))?;
            }
            Incoming::Msg(Value::Object(obj)) => {
                let (reply, exit) = dispatch_object(engine, &obj, false, true, &mut io)?;
                if let Some(r) = reply {
                    send_json(io.writer, &r)?;
                }
                should_exit = exit;
            }
            Incoming::Msg(Value::Array(items)) => {
                if items.is_empty() {
                    send_json(io.writer, &rpc_error(Value::Null, -32600, "empty batch array", None))?;
                } else if items.len() > MAX_BATCH_LEN {
                    send_json(
                        io.writer,
                        &rpc_error(
                            Value::Null,
                            -32600,
                            format!("batch exceeds {MAX_BATCH_LEN} requests ({})", items.len()),
                            None,
                        ),
                    )?;
                } else {
                    let mut replies = Vec::with_capacity(items.len());
                    for item in items {
                        match item {
                            Value::Object(obj) => {
                                let (r, exit) = dispatch_object(engine, &obj, true, false, &mut io)?;
                                if let Some(resp) = r {
                                    replies.push(resp);
                                }
                                if exit {
                                    should_exit = true;
                                    break;
                                }
                            }
                            _ => replies.push(rpc_error(Value::Null, -32600, "batch item must be an object", None)),
                        }
                    }
                    if !replies.is_empty() {
                        send_json(io.writer, &Value::Array(replies))?;
                    }
                }
            }
            Incoming::Msg(_) => {
                send_json(
                    io.writer,
                    &rpc_error(Value::Null, -32600, "request must be a JSON object or batch array", None),
                )?;
            }
        }
        if should_exit {
            break;
        }
    }
    Ok(())
}

fn rpc_usage() -> String {
    let prog = std::env::args()
        .next()
        .and_then(|p| std::path::Path::new(&p).file_name().map(|n| n.to_string_lossy().into_owned()))
        .unwrap_or_else(|| "nyx".to_string());
    let prefix = if prog.starts_with("nyx-mcp") { format!("{prog} --rpc") } else { "nyx rpc".to_string() };
    format!(
        "usage: {prefix} [--workspace DIR] [--workflow NAME] [--no-store] [--sandbox DIR] [--isolate] [--owner NAME] [--ephemeral] [--help]"
    )
}

/// CLI entrypoint shared by `nyx-mcp --rpc` and `nyx rpc`.
pub fn cli(args: &[String]) -> i32 {
    let mut workspace: Option<PathBuf> = None;
    let mut workflow: Option<String> = None;
    let mut no_store = false;
    let mut sandbox: Option<PathBuf> = None;
    let mut isolate = false;
    let mut owner = String::from("python");
    let mut ephemeral = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                println!("{}", rpc_usage());
                return 0;
            }
            "--no-store" => no_store = true,
            "--isolate" => isolate = true,
            "--ephemeral" => ephemeral = true,
            "--workspace" => {
                i += 1;
                let Some(v) = args.get(i) else {
                    eprintln!("--workspace requires a directory\n{}", rpc_usage());
                    return 2;
                };
                workspace = Some(PathBuf::from(v));
            }
            "--workflow" => {
                i += 1;
                let Some(v) = args.get(i).filter(|s| !s.trim().is_empty()) else {
                    eprintln!("--workflow requires a non-empty name\n{}", rpc_usage());
                    return 2;
                };
                workflow = Some(v.clone());
            }
            "--sandbox" => {
                i += 1;
                let Some(v) = args.get(i) else {
                    eprintln!("--sandbox requires a directory\n{}", rpc_usage());
                    return 2;
                };
                sandbox = Some(PathBuf::from(v));
            }
            "--owner" => {
                i += 1;
                let Some(v) = args.get(i).filter(|s| !s.trim().is_empty()) else {
                    eprintln!("--owner requires a non-empty name\n{}", rpc_usage());
                    return 2;
                };
                owner = v.clone();
            }
            other => {
                eprintln!("unknown option '{other}'\n{}", rpc_usage());
                return 2;
            }
        }
        i += 1;
    }

    let _ = crate::init_thread_pool();
    let mut engine = Engine::new();
    engine.set_self_as_worker(true);
    engine.set_owner(&owner);
    engine.set_workspace_origin(&owner);
    engine.set_workflow_name(workflow);
    if ephemeral {
        engine.project.ephemeral = true;
    }
    if let Some(ws) = workspace {
        engine.set_shared_queue(&ws, false);
        engine.set_workspace(ws, !no_store);
    }
    if let Some(sb) = sandbox {
        if let Err(e) = engine.set_path_root(Some(&sb)) {
            eprintln!("nyx rpc: invalid --sandbox path: {e}");
            return 2;
        }
    }
    if isolate {
        engine.lock_worker_isolation();
    }

    let stdin = io::stdin();
    let stdout = io::stdout();
    match serve(&mut engine, io::BufReader::new(stdin), io::BufWriter::new(stdout.lock())) {
        Ok(()) => 0,
        Err(e) => {
            eprintln!("nyx rpc: I/O error: {e}");
            1
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn rpc_initialize_call_binary_slice_grid_batch_and_shutdown_work_in_memory() {
        let mut engine = Engine::new();
        let reqs = [
            json!({"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocol_min":1,"protocol_max":1}}),
            json!({"jsonrpc":"2.0","id":2,"method":"ping"}),
            json!([
                {"jsonrpc":"2.0","id":3,"method":"call","params":{"cmd":"project_new","args":{"title":"RPC Grid","dim":2,"h":0.25}}},
                {"jsonrpc":"2.0","id":4,"method":"call","params":{"cmd":"add_rect","args":{"name":"box","min":[0.0,0.0],"max":[1.0,1.0]}}},
                {"jsonrpc":"2.0","id":5,"method":"call","params":{"cmd":"add_overlay","args":{"regions":[{"name":"dom","input":"box"}]}}},
                {"jsonrpc":"2.0","id":6,"method":"call","params":{"cmd":"add_physics","args":{"physics":"dfs","study":"heat_stationary","order":1}}},
                {"jsonrpc":"2.0","id":7,"method":"call","params":{"cmd":"set_material","args":{"physics":"dfs","region":"dom","material":{"k":1.0}}}},
                {"jsonrpc":"2.0","id":8,"method":"call","params":{"cmd":"add_condition","args":{"physics":"dfs","on":"box.bottom","kind":"temperature","params":{"value":0.0}}}},
                {"jsonrpc":"2.0","id":9,"method":"call","params":{"cmd":"add_condition","args":{"physics":"dfs","on":"box.top","kind":"temperature","params":{"value":5.0}}}}
            ]),
            json!({"jsonrpc":"2.0","id":10,"method":"call","params":{"cmd":"solve_run","args":{}}}),
            json!({"jsonrpc":"2.0","id":11,"method":"array","params":{"kind":"slice_grid","args":{"expr":"T","nx":4,"ny":3}}}),
            json!({"jsonrpc":"2.0","id":12,"method":"array","params":{"kind":"field","args":{"physics":"dfs","field":"T"}}}),
            json!({"jsonrpc":"2.0","id":13,"method":"call","params":{"cmd":"no_such_command","args":{}}}),
            json!({"jsonrpc":"2.0","id":14,"method":"shutdown"}),
        ];
        let mut input = String::new();
        for r in reqs {
            input.push_str(&serde_json::to_string(&r).unwrap());
            input.push('\n');
        }
        let mut raw_out = Vec::new();
        serve(&mut engine, Cursor::new(input.into_bytes()), &mut raw_out).unwrap();

        let mut cur = Cursor::new(raw_out);
        let read_json_line = |c: &mut Cursor<Vec<u8>>| -> Value {
            let mut s = String::new();
            assert!(c.read_line(&mut s).unwrap() > 0);
            serde_json::from_str(&s).unwrap()
        };

        let init = read_json_line(&mut cur);
        assert_eq!(init["id"], 1);
        assert_eq!(init["result"]["protocol_version"], 1);
        assert_eq!(init["result"]["binary_protocol"], BINARY_PROTOCOL);

        let pong = read_json_line(&mut cur);
        assert_eq!(pong["result"]["ok"], true);

        let batch = read_json_line(&mut cur);
        assert_eq!(batch.as_array().unwrap().len(), 7);

        let solve = read_json_line(&mut cur);
        assert!(solve["result"]["results"][0]["dofs"].as_u64().unwrap() > 0);

        let grid_hdr = read_json_line(&mut cur);
        assert_eq!(grid_hdr["id"], 11);
        assert_eq!(grid_hdr["result"]["dtype"], "<f8");
        assert_eq!(grid_hdr["result"]["shape"], json!([3, 4]));
        let gbytes = grid_hdr["result"]["binary_bytes"].as_u64().unwrap() as usize;
        assert_eq!(gbytes, 12 * 8);
        let mut buf = vec![0u8; gbytes];
        std::io::Read::read_exact(&mut cur, &mut buf).unwrap();

        let field_hdr = read_json_line(&mut cur);
        assert_eq!(field_hdr["id"], 12);
        let fbytes = field_hdr["result"]["binary_bytes"].as_u64().unwrap() as usize;
        assert!(fbytes > 0);
        let mut fbuf = vec![0u8; fbytes];
        std::io::Read::read_exact(&mut cur, &mut fbuf).unwrap();

        let err = read_json_line(&mut cur);
        assert_eq!(err["id"], 13);
        assert_eq!(err["error"]["code"], -32001);
        assert_eq!(err["error"]["data"]["kind"], "engine_error");

        let sd = read_json_line(&mut cur);
        assert_eq!(sd["id"], 14);
        assert_eq!(sd["result"]["ok"], true);
    }

    #[test]
    fn rpc_parse_error_protocol_mismatch_and_batch_array_rejection() {
        let mut engine = Engine::new();
        let input = concat!(
            "not valid json\n",
            "{\"jsonrpc\":\"2.0\",\"id\":1,\"method\":\"initialize\",\"params\":{\"protocol_min\":99,\"protocol_max\":99}}\n",
            "[{\"jsonrpc\":\"2.0\",\"id\":2,\"method\":\"array\",\"params\":{\"kind\":\"mesh_points\"}}]\n",
            "{\"jsonrpc\":\"2.0\",\"id\":3,\"method\":\"unknown_method\"}\n",
        );
        let mut raw_out = Vec::new();
        serve(&mut engine, Cursor::new(input.as_bytes().to_vec()), &mut raw_out).unwrap();
        let lines: Vec<Value> =
            String::from_utf8(raw_out).unwrap().lines().map(|l| serde_json::from_str(l).unwrap()).collect();
        assert_eq!(lines[0]["error"]["code"], -32700);
        assert_eq!(lines[1]["error"]["code"], -32000);
        assert_eq!(lines[2][0]["error"]["code"], -32600);
        assert_eq!(lines[3]["error"]["code"], -32601);
    }

    #[test]
    fn rpc_cancelled_notification_aborts_matching_request() {
        let mut engine = Engine::new();
        let input = concat!(
            "{\"jsonrpc\":\"2.0\",\"method\":\"notifications/cancelled\",\"params\":{\"id\":7}}\n",
            "{\"jsonrpc\":\"2.0\",\"id\":7,\"method\":\"call\",\"params\":{\"cmd\":\"project_info\",\"args\":{}}}\n",
            "{\"jsonrpc\":\"2.0\",\"id\":8,\"method\":\"ping\"}\n",
        );
        let mut raw_out = Vec::new();
        serve(&mut engine, Cursor::new(input.as_bytes().to_vec()), &mut raw_out).unwrap();
        let lines: Vec<Value> =
            String::from_utf8(raw_out).unwrap().lines().map(|l| serde_json::from_str(l).unwrap()).collect();
        assert_eq!(lines.len(), 2);
        assert_eq!(lines[0]["id"], 7);
        assert_eq!(lines[0]["error"]["code"], -32800);
        assert_eq!(lines[1]["id"], 8);
        assert_eq!(lines[1]["result"]["ok"], true);
    }
}
