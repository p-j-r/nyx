// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Command lists from the command line (productivity plan S1), without a window:
//!
//! ```text
//! nyx check FILE [--json] [--sandbox] [--help]
//! nyx run FILE [--workspace DIR] [--no-store] [--isolate] [--param KEY=VAL] [--params JSON] [--progress] [--sandbox] [--no-check] [--full] [--json] [--seconds N] [--memory MB] [--calls N] [--help]
//! ```
//!
//! FILE is a JSON-lines list of engine commands (`{"cmd": ..., "args": {...}}`, see `nyx_engine::commandlist`). `check` reads it, checks every
//! command against the catalog and a dry run of the whole list against a copy of the engine, and prints what the list would mesh and solve; it
//! starts no job and writes nothing. `run` checks first (unless `--no-check`) and then sends the commands to the engine one after another, the same
//! engine commands the window and the MCP server use. With `--workspace` the solves are recorded as runs of a workflow in that folder.
//! Exit codes: 0 done, 1 a command failed, 2 the list is wrong or the usage is.
//!
//! A file ending in `.nys` is a **script** (productivity plan S4): Python syntax, run by Monty in a worker process (`nyx-script-worker`, which has to
//! sit next to this program). `check` parses it and checks every command and argument name against the catalog without running anything; `run` does
//! that first and then runs it. A script's files are confined to `--workspace` (else to the script's folder); `--seconds`, `--memory` (megabytes) and
//! `--calls` raise the strict default limits for one run.

use nyx_engine::commandlist::{self, Problem};
use nyx_engine::Engine;
use serde_json::{json, Value};

pub type Exit = (i32, String);

const USAGE_BODY: &str = "\
usage: nyx check FILE [--json] [--sandbox] [--help]
       nyx run FILE [--workspace DIR] [--workflow NAME] [--no-store]
                    [--store-fields none|scalars|fields|final] [--keep-fields-last N] [--max-workspace-gb X]
                    [--isolate] [--param KEY=VAL] [--params JSON]
                    [--progress] [--sandbox] [--strict-paths] [--no-check] [--full] [--json | --jsonl]
                    [--seconds N] [--memory MB] [--calls N] [--help]
       (FILE.nys is a Python script, any other file a JSON-lines command list)";

fn help_text(is_run: bool) -> String {
    if is_run {
        format!(
            "{USAGE_BODY}\n\n\
             Options:\n  \
               --workspace DIR         Confine file paths to DIR and store solves as workflow runs in DIR\n  \
               --workflow NAME         Reuse or create named workflow <DIR>/workflows/<slug(NAME)>\n  \
               --no-store              Keep DIR as the path-guard root without auto-storing workflow runs\n  \
               --store-fields MODE     HDF5 persistence policy: none, scalars, fields, or final (keep newest 1 at finish)\n  \
               --keep-fields-last N    Retain blobs/<rid>.h5 fields for only the newest N runs across the workflow\n  \
               --max-workspace-gb X    Enforce soft/hard workspace disk cap in GB (10^9 bytes)\n  \
               --isolate               Run solver jobs in isolated worker subprocesses\n  \
               --param KEY=VAL         Set script `params[KEY]` (parsed as JSON, falling back to string; repeatable)\n  \
               --params JSON           Merge a JSON object into script `params`\n  \
               --progress              Stream live solver stages and progress notes to stderr\n  \
               --sandbox               Enforce path-guard sandboxing on JSON-lines command lists\n  \
               --no-check              Skip static pre-check on JSON-lines command lists\n  \
               --full                  Print untruncated command replies\n  \
               --json                  Emit machine-readable JSON output\n  \
               --jsonl                 Stream line-delimited JSON events (mutually exclusive with --json)\n  \
               --seconds N             Script CPU time limit in seconds (excluding engine solve time)\n  \
               --memory MB             Script worker and solver memory limit in MiB\n  \
               --calls N               Maximum engine commands allowed in the script run\n  \
               -h, --help              Show this help message and exit"
        )
    } else {
        format!(
            "{USAGE_BODY}\n\n\
             Options:\n  \
               --json            Emit machine-readable JSON validation output\n  \
               --sandbox         Enforce path-guard sandboxing during validation\n  \
               --seconds N       Script static-check timeout in seconds\n  \
               --memory MB       Script worker memory limit in MiB\n  \
               --calls N         Script call limit metadata\n  \
               -h, --help        Show this help message and exit"
        )
    }
}

fn usage(what: &str) -> Exit {
    (2, format!("{what}\n{USAGE_BODY}"))
}

fn now_ts_ms() -> u64 {
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_millis() as u64
}

#[derive(Debug)]
struct Opts {
    file: String,
    workspace: Option<String>,
    workflow: Option<String>,
    no_store: bool,
    store_fields: Option<nyx_engine::project::StoreFieldsPolicy>,
    store_fields_final: bool,
    keep_fields_last: Option<usize>,
    max_workspace_gb: Option<f64>,
    isolate: bool,
    progress: bool,
    sandbox: bool,
    no_check: bool,
    full: bool,
    json: bool,
    jsonl: bool,
    has_param_flags: bool,
    params: serde_json::Map<String, Value>,
    limits: nyx_script::Limits,
    explicit_memory_bytes: Option<u64>,
}

impl Opts {
    fn cli_output_cfg(&self) -> Option<nyx_engine::project::ProjectOutputConfig> {
        if self.store_fields.is_none()
            && self.keep_fields_last.is_none()
            && self.max_workspace_gb.is_none()
            && !self.store_fields_final
        {
            return None;
        }
        Some(nyx_engine::project::ProjectOutputConfig {
            store_fields: self.store_fields,
            keep_fields_last: self.final_keep_fields_last(),
            max_workspace_gb: self.max_workspace_gb,
            ..Default::default()
        })
    }

    fn final_keep_fields_last(&self) -> Option<usize> {
        self.keep_fields_last
            .or_else(|| self.store_fields_final.then_some(1))
    }
}

fn parse_store_fields_flag(raw: &str, o: &mut Opts) -> Result<(), Exit> {
    if raw == "final" {
        o.store_fields = Some(nyx_engine::project::StoreFieldsPolicy::Fields);
        o.store_fields_final = true;
        return Ok(());
    }
    let p = nyx_engine::project::StoreFieldsPolicy::parse(raw)
        .ok_or_else(|| usage("--store-fields must be none, scalars, fields, or final"))?;
    o.store_fields = Some(p);
    o.store_fields_final = false;
    Ok(())
}

fn parse_param_kv(kv: &str, out: &mut serde_json::Map<String, Value>) -> Result<(), Exit> {
    let Some((key, raw_val)) = kv.split_once('=') else {
        return Err(usage("--param needs KEY=VAL"));
    };
    if key.is_empty() {
        return Err(usage("--param key must not be empty"));
    }
    let val = serde_json::from_str::<Value>(raw_val)
        .unwrap_or_else(|_| Value::String(raw_val.to_string()));
    out.insert(key.to_string(), val);
    Ok(())
}

fn parse_params_json(raw: &str, out: &mut serde_json::Map<String, Value>) -> Result<(), Exit> {
    match serde_json::from_str::<Value>(raw) {
        Ok(Value::Object(map)) => {
            for (k, v) in map {
                out.insert(k, v);
            }
            Ok(())
        }
        _ => Err(usage("--params needs a JSON object")),
    }
}

fn options(args: &[String]) -> Result<Opts, Exit> {
    let mut o = Opts {
        file: String::new(),
        workspace: None,
        workflow: None,
        no_store: false,
        store_fields: None,
        store_fields_final: false,
        keep_fields_last: None,
        max_workspace_gb: None,
        isolate: false,
        progress: false,
        sandbox: false,
        no_check: false,
        full: false,
        json: false,
        jsonl: false,
        has_param_flags: false,
        params: serde_json::Map::new(),
        limits: nyx_script::Limits::default(),
        explicit_memory_bytes: None,
    };
    let mut i = 0;
    while i < args.len() {
        let arg = args[i].as_str();
        if let Some(v) = arg.strip_prefix("--workspace=") {
            if v.is_empty() {
                return Err(usage("--workspace needs a folder"));
            }
            o.workspace = Some(v.to_string());
        } else if let Some(v) = arg.strip_prefix("--workflow=") {
            if v.trim().is_empty() {
                return Err(usage("--workflow needs a non-empty name"));
            }
            o.workflow = Some(v.to_string());
        } else if let Some(v) = arg.strip_prefix("--store-fields=") {
            parse_store_fields_flag(v, &mut o)?;
        } else if let Some(v) = arg.strip_prefix("--keep-fields-last=") {
            o.keep_fields_last = Some(
                v.parse()
                    .map_err(|_| usage("--keep-fields-last needs a non-negative integer"))?,
            );
        } else if let Some(v) = arg.strip_prefix("--max-workspace-gb=") {
            let gb: f64 = v
                .parse()
                .ok()
                .filter(|&x: &f64| x > 0.0 && x.is_finite())
                .ok_or_else(|| usage("--max-workspace-gb needs a positive finite number"))?;
            o.max_workspace_gb = Some(gb);
        } else if let Some(v) = arg.strip_prefix("--param=") {
            o.has_param_flags = true;
            parse_param_kv(v, &mut o.params)?;
        } else if let Some(v) = arg.strip_prefix("--params=") {
            o.has_param_flags = true;
            parse_params_json(v, &mut o.params)?;
        } else if let Some(v) = arg.strip_prefix("--seconds=") {
            o.limits.seconds = v.parse().map_err(|_| usage("--seconds needs a number"))?;
        } else if let Some(v) = arg.strip_prefix("--memory=") {
            let mb = v
                .parse::<usize>()
                .map_err(|_| usage("--memory needs a number of megabytes"))?;
            let bytes = mb
                .checked_shl(20)
                .ok_or_else(|| usage("--memory is too large"))?;
            o.limits.memory_bytes = bytes;
            o.explicit_memory_bytes = Some((mb as u64) << 20);
        } else if let Some(v) = arg.strip_prefix("--calls=") {
            o.limits.calls = v
                .parse()
                .map_err(|_| usage("--calls needs a whole number"))?;
        } else {
            match arg {
                "--workspace" => {
                    i += 1;
                    o.workspace = Some(
                        args.get(i)
                            .ok_or_else(|| usage("--workspace needs a folder"))?
                            .clone(),
                    );
                }
                "--workflow" => {
                    i += 1;
                    let v = args
                        .get(i)
                        .filter(|s| !s.trim().is_empty())
                        .ok_or_else(|| usage("--workflow needs a non-empty name"))?;
                    o.workflow = Some(v.clone());
                }
                "--store-fields" => {
                    i += 1;
                    let v = args.get(i).ok_or_else(|| {
                        usage("--store-fields needs none, scalars, fields, or final")
                    })?;
                    parse_store_fields_flag(v, &mut o)?;
                }
                "--keep-fields-last" => {
                    i += 1;
                    let v = args
                        .get(i)
                        .ok_or_else(|| usage("--keep-fields-last needs a non-negative integer"))?;
                    o.keep_fields_last =
                        Some(v.parse().map_err(|_| {
                            usage("--keep-fields-last needs a non-negative integer")
                        })?);
                }
                "--max-workspace-gb" => {
                    i += 1;
                    let v = args.get(i).ok_or_else(|| {
                        usage("--max-workspace-gb needs a positive finite number")
                    })?;
                    let gb: f64 = v
                        .parse()
                        .ok()
                        .filter(|&x: &f64| x > 0.0 && x.is_finite())
                        .ok_or_else(|| {
                            usage("--max-workspace-gb needs a positive finite number")
                        })?;
                    o.max_workspace_gb = Some(gb);
                }
                "--no-store" => o.no_store = true,
                "--isolate" => o.isolate = true,
                "--progress" => o.progress = true,
                "--param" => {
                    i += 1;
                    o.has_param_flags = true;
                    let kv = args.get(i).ok_or_else(|| usage("--param needs KEY=VAL"))?;
                    parse_param_kv(kv, &mut o.params)?;
                }
                "--params" => {
                    i += 1;
                    o.has_param_flags = true;
                    let raw = args
                        .get(i)
                        .ok_or_else(|| usage("--params needs a JSON object"))?;
                    parse_params_json(raw, &mut o.params)?;
                }
                "--sandbox" | "--strict-paths" => o.sandbox = true,
                "--no-check" => o.no_check = true,
                "--seconds" => {
                    i += 1;
                    let v = args
                        .get(i)
                        .ok_or_else(|| usage("--seconds needs a number"))?;
                    o.limits.seconds = v.parse().map_err(|_| usage("--seconds needs a number"))?;
                }
                "--memory" => {
                    i += 1;
                    let v = args
                        .get(i)
                        .ok_or_else(|| usage("--memory needs a number"))?;
                    let mb = v
                        .parse::<usize>()
                        .map_err(|_| usage("--memory needs a number of megabytes"))?;
                    let bytes = mb
                        .checked_shl(20)
                        .ok_or_else(|| usage("--memory is too large"))?;
                    o.limits.memory_bytes = bytes;
                    o.explicit_memory_bytes = Some((mb as u64) << 20);
                }
                "--calls" => {
                    i += 1;
                    let v = args.get(i).ok_or_else(|| usage("--calls needs a number"))?;
                    o.limits.calls = v
                        .parse()
                        .map_err(|_| usage("--calls needs a whole number"))?;
                }
                "--full" => o.full = true,
                "--json" => o.json = true,
                "--jsonl" => o.jsonl = true,
                a if a.starts_with('-') && a.len() > 1 => {
                    return Err(usage(&format!("unknown option {a}")))
                }
                a if o.file.is_empty() => o.file = a.to_string(),
                a => return Err(usage(&format!("one file only, not also {a}"))),
            }
        }
        i += 1;
    }
    if o.json && o.jsonl {
        return Err(usage("--json and --jsonl cannot be used together"));
    }
    if o.file.is_empty() {
        return Err(usage("no file"));
    }
    if o.no_store
        && (o.store_fields.is_some()
            || o.store_fields_final
            || o.keep_fields_last.is_some()
            || o.max_workspace_gb.is_some())
    {
        return Err(usage(
            "--store-fields, --keep-fields-last, and --max-workspace-gb cannot be combined with --no-store",
        ));
    }
    Ok(o)
}

fn read(file: &str) -> Result<String, Exit> {
    std::fs::read_to_string(file)
        .map(|s| s.strip_prefix('\u{feff}').map(str::to_string).unwrap_or(s))
        .map_err(|e| (2, format!("{file}: {e}")))
}

fn print_problems(problems: &[Problem]) {
    for p in problems {
        crate::errln!("{p}");
    }
}

/// A script (a `*.nys` file) is Python syntax run by Monty in a worker process; any other file is a JSON-lines command list.
fn is_script(file: &str) -> bool {
    file.ends_with(".nys")
}

/// Where a script may read and write files: the workspace when one is given, else the folder of the script.
fn script_root(o: &Opts) -> std::path::PathBuf {
    match &o.workspace {
        Some(w) => std::path::PathBuf::from(w),
        None => std::path::Path::new(&o.file)
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .map(std::path::Path::to_path_buf)
            .unwrap_or_else(|| std::path::PathBuf::from(".")),
    }
}

fn check_script(o: &Opts, text: &str) -> Result<(), Exit> {
    let mut engine = Engine::new();
    let opts = nyx_script::Options::new(script_root(o));
    nyx_script::host::check(&mut engine, &o.file, text, &o.limits, &opts).map_err(|e| {
        (
            2,
            format!(
                "{}\n{}: the script failed the check; nothing was run",
                e, o.file
            ),
        )
    })?;
    crate::outln!("{}: parses and matches the nyx commands; nothing was run (a script's plan, which commands it sends and what they cost, depends on its results and is known only by running it)", o.file);
    Ok(())
}

fn configure_engine_runtime(o: &Opts, engine: &mut Engine) {
    engine.set_headless_cli(true);
    engine.set_workflow_name(o.workflow.clone());
    engine.set_cli_output(o.cli_output_cfg());
    if let Some(limit) = o.explicit_memory_bytes {
        engine.set_memory_ceiling(Some(limit));
    }
    if o.progress {
        engine.set_progress_sink(Some(std::sync::Arc::new(|line: &str| {
            crate::errln!("[progress] {line}");
        })));
    }
}

fn run_script(o: &Opts, text: &str) -> Result<(), Exit> {
    let mut engine = Engine::new();
    engine.set_self_as_worker(o.isolate);
    engine.set_memory_wait_timeout(Some(30.0));
    configure_engine_runtime(o, &mut engine);
    for n in &engine.library_notes {
        crate::errln!("library: {n}");
    }
    if let Some(w) = &o.workspace {
        engine.set_workspace(std::path::PathBuf::from(w), !o.no_store);
    }
    let mut opts = nyx_script::Options::new(script_root(o));
    if o.jsonl {
        opts.on_print = Some(std::sync::Arc::new(|chunk: &str| {
            let line = chunk.strip_suffix('\n').unwrap_or(chunk);
            let line = line.strip_suffix('\r').unwrap_or(line);
            crate::outln!(
                "{}",
                json!({
                    "event": "print",
                    "ts_ms": now_ts_ms(),
                    "text": line,
                })
            );
        }));
    } else if !o.json {
        opts.on_print = Some(std::sync::Arc::new(|chunk: &str| {
            crate::write_stdout_str(chunk);
        }));
    }
    let params_val = Value::Object(o.params.clone());
    let started = std::time::Instant::now();
    // a script that fails the static check is a wrong script (2, as for a bad command list); one that fails while running is a failed run (1)
    let run_res = if o.params.is_empty() {
        nyx_script::host::run(&mut engine, &o.file, text, &o.limits, &opts)
    } else {
        nyx_script::host::run_with_params(&mut engine, &o.file, text, &params_val, &o.limits, &opts)
    };
    let out = match run_res {
        Ok(out) => out,
        Err(err) => {
            let code = if err
                .message
                .starts_with("the script failed the static check")
            {
                2
            } else {
                1
            };
            if o.jsonl {
                crate::outln!(
                    "{}",
                    json!({
                        "event": "error",
                        "ts_ms": now_ts_ms(),
                        "code": code,
                        "message": err.message,
                        "calls": err.calls,
                        "seconds": started.elapsed().as_secs_f64(),
                    })
                );
                crate::outln!(
                    "{}",
                    json!({
                        "event": "done",
                        "ts_ms": now_ts_ms(),
                        "ok": false,
                        "calls": err.calls,
                        "seconds": started.elapsed().as_secs_f64(),
                    })
                );
            } else if o.json {
                crate::outln!(
                    "{}",
                    json!({
                        "status": "error",
                        "error": err.message,
                        "printed": err.printed,
                        "calls": err.calls,
                        "seconds": started.elapsed().as_secs_f64(),
                    })
                );
            } else if opts.on_print.is_none() {
                for l in &err.printed {
                    crate::outln!("{l}");
                }
            }
            crate::console::flush_std_files();
            return Err((code, err.message));
        }
    };
    if let Some(keep) = o.final_keep_fields_last() {
        if let Err(e) = engine.retain_workflow_fields_last(keep) {
            return Err((1, format!("failed to prune workflow fields: {e}")));
        }
    }
    if o.jsonl {
        crate::outln!(
            "{}",
            json!({
                "event": "done",
                "ts_ms": now_ts_ms(),
                "ok": true,
                "value": out.value,
                "printed": out.printed,
                "calls": out.calls,
                "seconds": started.elapsed().as_secs_f64(),
            })
        );
    } else if o.json {
        crate::outln!(
            "{}",
            json!({ "value": out.value, "printed": out.printed, "calls": out.calls, "seconds": started.elapsed().as_secs_f64() })
        );
    } else {
        if !out.value.is_null() {
            crate::outln!(
                "{}",
                serde_json::to_string_pretty(&out.value).unwrap_or_default()
            );
        }
        crate::outln!(
            "{} engine commands in {:.2} s",
            out.calls,
            started.elapsed().as_secs_f64()
        );
    }
    crate::console::flush_std_files();
    Ok(())
}

/// `nyx check FILE`.
pub fn check(args: &[String]) -> Result<(), Exit> {
    if args.iter().any(|a| matches!(a.as_str(), "--help" | "-h")) {
        crate::outln!("{}", help_text(false));
        crate::console::flush_std_files();
        return Ok(());
    }
    let o = options(args)?;
    if o.jsonl {
        return Err(usage("--jsonl only applies to nyx run"));
    }
    let text = read(&o.file)?;
    if is_script(&o.file) {
        return check_script(&o, &text);
    }
    let mut engine = Engine::new();
    if o.sandbox {
        let root = script_root(&o);
        if root.exists() {
            engine
                .set_path_root(Some(&root))
                .map_err(|e| (2, format!("sandbox root '{}': {e}", root.display())))?;
        }
    }
    let r = engine.check_list(&text);
    if o.json {
        crate::outln!("{}", serde_json::to_string_pretty(&r).unwrap_or_default());
    } else if r.ok() {
        crate::outln!("{}: {} commands, hash {}", o.file, r.commands, r.hash);
        for s in &r.steps {
            crate::outln!("{:>4}  {:<18} {:<11} {}", s.line, s.cmd, s.kind, s.summary);
        }
        crate::outln!(
            "plan: {} mesh build(s) and {} solve job(s); nothing was meshed, solved or written (cost estimates are plan step Q2)",
            r.meshes, r.solves
        );
    }
    crate::console::flush_std_files();
    if r.ok() {
        Ok(())
    } else {
        if !o.json {
            print_problems(&r.problems);
        }
        crate::console::flush_std_files();
        Err((
            2,
            format!(
                "{}: {} problem(s); nothing was run",
                o.file,
                r.problems.len()
            ),
        ))
    }
}

/// `nyx run FILE`.
pub fn run(args: &[String]) -> Result<(), Exit> {
    if args.iter().any(|a| matches!(a.as_str(), "--help" | "-h")) {
        crate::outln!("{}", help_text(true));
        crate::console::flush_std_files();
        return Ok(());
    }
    let o = options(args)?;
    let text = read(&o.file)?;
    if is_script(&o.file) {
        return run_script(&o, &text);
    }
    if o.has_param_flags {
        return Err(usage("--param and --params only apply to .nys scripts"));
    }
    let mut engine = Engine::new();
    engine.set_self_as_worker(o.isolate);
    engine.set_memory_wait_timeout(Some(30.0));
    configure_engine_runtime(&o, &mut engine);
    if o.sandbox {
        let root = script_root(&o);
        if root.exists() {
            engine
                .set_path_root(Some(&root))
                .map_err(|e| (2, format!("sandbox root '{}': {e}", root.display())))?;
        }
    }
    if !o.no_check {
        let r = engine.check_list(&text);
        if !r.ok() {
            if o.jsonl {
                for p in &r.problems {
                    crate::outln!(
                        "{}",
                        json!({
                            "event": "error",
                            "ts_ms": now_ts_ms(),
                            "code": 2,
                            "message": p.to_string(),
                        })
                    );
                }
                crate::outln!(
                    "{}",
                    json!({
                        "event": "done",
                        "ts_ms": now_ts_ms(),
                        "ok": false,
                        "commands": 0,
                        "seconds": 0.0,
                    })
                );
                crate::console::flush_std_files();
            } else {
                print_problems(&r.problems);
                crate::console::flush_std_files();
            }
            return Err((
                2,
                format!(
                    "{}: {} problem(s); nothing was run (--no-check skips the check)",
                    o.file,
                    r.problems.len()
                ),
            ));
        }
    }
    let (lines, problems) = commandlist::parse(&text);
    if !problems.is_empty() {
        if o.jsonl {
            for p in &problems {
                crate::outln!(
                    "{}",
                    json!({
                        "event": "error",
                        "ts_ms": now_ts_ms(),
                        "code": 2,
                        "message": p.to_string(),
                    })
                );
            }
            crate::outln!(
                "{}",
                json!({
                    "event": "done",
                    "ts_ms": now_ts_ms(),
                    "ok": false,
                    "commands": 0,
                    "seconds": 0.0,
                })
            );
            crate::console::flush_std_files();
        } else {
            print_problems(&problems);
            crate::console::flush_std_files();
        }
        return Err((
            2,
            format!("{}: {} problem(s); nothing was run", o.file, problems.len()),
        ));
    }
    for n in &engine.library_notes {
        crate::errln!("library: {n}");
    }
    if o.sandbox && engine.path_root().is_none() {
        let root = script_root(&o);
        std::fs::create_dir_all(&root)
            .map_err(|e| (1, format!("sandbox root '{}': {e}", root.display())))?;
        engine
            .set_path_root(Some(&root))
            .map_err(|e| (2, format!("sandbox root '{}': {e}", root.display())))?;
    }
    if let Some(w) = &o.workspace {
        engine.set_workspace(std::path::PathBuf::from(w), !o.no_store);
    }
    let started = std::time::Instant::now();
    let result = commandlist::run(&mut engine, &lines, &mut |d| {
        if o.jsonl {
            let mut v = json!({
                "event": if d.reply.is_ok() { "command" } else { "error" },
                "ts_ms": now_ts_ms(),
                "line": d.line.number,
                "cmd": d.line.cmd,
                "seconds": d.seconds,
            });
            match d.reply {
                Ok(r) => v["reply"] = r.clone(),
                Err(e) => {
                    v["code"] = json!(e.code());
                    v["message"] = json!(e.to_string());
                }
            }
            crate::outln!("{v}");
            return;
        }
        if o.json {
            let mut v = json!({ "line": d.line.number, "cmd": d.line.cmd, "seconds": d.seconds });
            match d.reply {
                Ok(r) => v["reply"] = r.clone(),
                Err(e) => {
                    v["error"] = json!({ "code": e.code(), "message": e.to_string() });
                }
            }
            crate::outln!("{v}");
            return;
        }
        let (status, reply) = match d.reply {
            Ok(v) => ("ok".to_string(), v.to_string()),
            Err(e) => (format!("error {}", e.code()), e.to_string()),
        };
        let note = d.line.note.as_deref().unwrap_or("");
        crate::outln!(
            "{:>4}  {:<18} {:>8.3} s  {}{}",
            d.line.number,
            d.line.cmd,
            d.seconds,
            status,
            if note.is_empty() {
                String::new()
            } else {
                format!("  ({note})")
            }
        );
        let shown = if o.full || reply.chars().count() <= 240 {
            reply
        } else {
            format!("{}...", reply.chars().take(240).collect::<String>())
        };
        crate::outln!("        {shown}");
    });
    if o.jsonl {
        match &result {
            Ok(()) => crate::outln!(
                "{}",
                json!({
                    "event": "done",
                    "ts_ms": now_ts_ms(),
                    "ok": true,
                    "commands": lines.len(),
                    "seconds": started.elapsed().as_secs_f64(),
                })
            ),
            Err(e) => crate::outln!(
                "{}",
                json!({
                    "event": "done",
                    "ts_ms": now_ts_ms(),
                    "ok": false,
                    "error": e.to_string(),
                    "commands": lines.len(),
                    "seconds": started.elapsed().as_secs_f64(),
                })
            ),
        }
    } else if !o.json {
        crate::outln!(
            "{} commands in {:.2} s",
            lines.len(),
            started.elapsed().as_secs_f64()
        );
    }
    if result.is_ok() {
        if let Some(keep) = o.final_keep_fields_last() {
            if let Err(e) = engine.retain_workflow_fields_last(keep) {
                crate::console::flush_std_files();
                return Err((1, format!("failed to prune workflow fields: {e}")));
            }
        }
    }
    crate::console::flush_std_files();
    result.map_err(|e| (1, e.to_string()))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn vec_s(items: &[&str]) -> Vec<String> {
        items.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn help_flags_exit_cleanly_for_run_and_check() {
        assert!(run(&vec_s(&["--help"])).is_ok());
        assert!(run(&vec_s(&["-h"])).is_ok());
        assert!(run(&vec_s(&["script.nys", "--help"])).is_ok());
        assert!(check(&vec_s(&["--help"])).is_ok());
        assert!(check(&vec_s(&["-h"])).is_ok());
    }

    #[test]
    fn options_parses_param_params_no_store_and_isolate() {
        let o = options(&vec_s(&[
            "job.nys",
            "--workspace",
            "/tmp/ws",
            "--no-store",
            "--isolate",
            "--params",
            "{\"w\": 5e-7, \"mat\": \"silica\"}",
            "--param",
            "mat=silicon",
            "--param",
            "n_modes=4",
            "--param",
            "flag=true",
            "--param",
            "tag=a=b",
            "--seconds",
            "45",
            "--memory",
            "512",
            "--calls",
            "1234",
        ]))
        .unwrap();
        assert_eq!(o.file, "job.nys");
        assert_eq!(o.workspace.as_deref(), Some("/tmp/ws"));
        assert!(o.no_store);
        assert!(o.isolate);
        assert_eq!(script_root(&o), std::path::PathBuf::from("/tmp/ws"));
        assert_eq!(o.params.get("w"), Some(&json!(5e-7)));
        assert_eq!(o.params.get("mat"), Some(&json!("silicon")));
        assert_eq!(o.params.get("n_modes"), Some(&json!(4)));
        assert_eq!(o.params.get("flag"), Some(&json!(true)));
        assert_eq!(o.params.get("tag"), Some(&json!("a=b")));
        assert_eq!(o.limits.seconds, 45.0);
        assert_eq!(o.limits.memory_bytes, 512 << 20);
        assert_eq!(o.limits.calls, 1234);

        assert!(options(&vec_s(&["job.nys", "--param", "missing_eq"])).is_err());
        assert!(options(&vec_s(&["job.nys", "--param", "=bad"])).is_err());
        assert!(options(&vec_s(&["job.nys", "--params", "[1,2,3]"])).is_err());
    }

    #[test]
    fn no_store_keeps_workspace_path_guard_while_disabling_auto_store() {
        let base = std::env::temp_dir().join(format!("nyx-runfile-nostore-{}", std::process::id()));
        let ws = base.join("ws");
        let outside = base.join("outside.nyx.json");
        let _ = std::fs::remove_dir_all(&base);
        std::fs::create_dir_all(&ws).unwrap();

        let cmd_file = base.join("solve.jsonl");
        std::fs::write(
            &cmd_file,
            "{\"cmd\":\"project_new\",\"args\":{\"dim\":2,\"title\":\"nostore\",\"h\":1.0e-6}}\n\
             {\"cmd\":\"add_rect\",\"args\":{\"name\":\"box\",\"min\":[-1.0e-6,-1.0e-6],\"max\":[1.0e-6,1.0e-6]}}\n\
             {\"cmd\":\"add_overlay\",\"args\":{\"regions\":[{\"name\":\"vac\",\"input\":\"box\"}]}}\n\
             {\"cmd\":\"add_physics\",\"args\":{\"physics\":\"dfs\",\"study\":\"electrostatic\",\"order\":1}}\n\
             {\"cmd\":\"set_material\",\"args\":{\"physics\":\"dfs\",\"region\":\"vac\",\"material\":{\"eps_r\":1.0}}}\n\
             {\"cmd\":\"add_condition\",\"args\":{\"physics\":\"dfs\",\"on\":\"box.left\",\"kind\":\"terminal\",\"params\":{\"name\":\"p1\"}}}\n\
             {\"cmd\":\"add_condition\",\"args\":{\"physics\":\"dfs\",\"on\":\"box.right\",\"kind\":\"ground\"}}\n\
             {\"cmd\":\"solve_run\",\"args\":{}}\n",
        )
        .unwrap();

        run(&vec_s(&[
            cmd_file.to_str().unwrap(),
            "--workspace",
            ws.to_str().unwrap(),
            "--no-store",
            "--sandbox",
        ]))
        .unwrap();

        let entries: Vec<_> = std::fs::read_dir(&ws).unwrap().collect();
        assert!(
            entries.is_empty(),
            "--no-store must not create workflow directories in workspace, found {entries:?}"
        );

        let escape_file = base.join("escape.jsonl");
        std::fs::write(
            &escape_file,
            format!(
                "{{\"cmd\":\"project_new\",\"args\":{{\"dim\":2,\"title\":\"esc\"}}}}\n\
                 {{\"cmd\":\"project_save\",\"args\":{{\"path\":{:?}}}}}\n",
                outside.to_string_lossy()
            ),
        )
        .unwrap();
        let err = run(&vec_s(&[
            escape_file.to_str().unwrap(),
            "--workspace",
            ws.to_str().unwrap(),
            "--no-store",
            "--sandbox",
        ]));
        assert!(
            err.is_err(),
            "path outside --workspace must still be blocked under --no-store"
        );

        if nyx_script::find_worker().is_some() {
            let nys_ok = base.join("param_test.nys");
            std::fs::write(
                &nys_ok,
                "assert params['k'] == 42 and params['label'] == 'raw_str'\nprint('nys-ok')\nparams['k']\n",
            )
            .unwrap();
            run(&vec_s(&[
                nys_ok.to_str().unwrap(),
                "--workspace",
                ws.to_str().unwrap(),
                "--no-store",
                "--param",
                "k=42",
                "--param",
                "label=raw_str",
                "--json",
            ]))
            .unwrap();

            let nys_fail = base.join("fail_print.nys");
            std::fs::write(
                &nys_fail,
                "print('before-crash')\nraise RuntimeError('kaboom')\n",
            )
            .unwrap();
            let (code, msg) = run(&vec_s(&[nys_fail.to_str().unwrap(), "--json"])).unwrap_err();
            assert_eq!(code, 1);
            assert!(msg.contains("kaboom"), "{msg}");
        }

        let _ = std::fs::remove_dir_all(&base);
    }

    #[test]
    fn options_parses_progress_and_wires_memory_ceiling_and_sink() {
        let o = options(&vec_s(&["job.nys", "--progress", "--memory", "256"])).unwrap();
        assert!(o.progress);
        assert_eq!(o.explicit_memory_bytes, Some(256 << 20));
        assert!(help_text(true).contains("--progress"));

        let mut engine = Engine::new();
        configure_engine_runtime(&o, &mut engine);
        assert_eq!(engine.memory_ceiling(), Some(256 << 20));
        assert!(engine.has_progress_sink());
    }

    #[test]
    fn options_parses_workflow_store_fields_and_rejects_no_store_conflicts() {
        let o = options(&vec_s(&[
            "job.nys",
            "--workflow",
            "sos-sweep",
            "--store-fields",
            "final",
            "--max-workspace-gb",
            "2.5",
        ]))
        .unwrap();
        assert_eq!(o.workflow.as_deref(), Some("sos-sweep"));
        assert_eq!(
            o.store_fields,
            Some(nyx_engine::project::StoreFieldsPolicy::Fields)
        );
        assert!(o.store_fields_final);
        assert_eq!(o.final_keep_fields_last(), Some(1));
        assert_eq!(o.max_workspace_gb, Some(2.5));

        let k = options(&vec_s(&[
            "job.nys",
            "--store-fields=scalars",
            "--keep-fields-last=3",
        ]))
        .unwrap();
        assert_eq!(
            k.store_fields,
            Some(nyx_engine::project::StoreFieldsPolicy::Scalars)
        );
        assert_eq!(k.keep_fields_last, Some(3));
        assert_eq!(k.final_keep_fields_last(), Some(3));

        // Mutual exclusion with --no-store returns exit 2
        assert_eq!(
            options(&vec_s(&["job.nys", "--no-store", "--store-fields", "none"]))
                .unwrap_err()
                .0,
            2
        );
        assert_eq!(
            options(&vec_s(&[
                "job.nys",
                "--no-store",
                "--keep-fields-last",
                "1"
            ]))
            .unwrap_err()
            .0,
            2
        );
        assert_eq!(
            options(&vec_s(&[
                "job.nys",
                "--no-store",
                "--max-workspace-gb",
                "1.0"
            ]))
            .unwrap_err()
            .0,
            2
        );
    }
}
