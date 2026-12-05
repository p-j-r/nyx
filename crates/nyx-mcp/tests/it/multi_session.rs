// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Multi-session MCP tests over stdio (QFR-7 part 2): verifies isolated per-session `Engine` and `Kernel`
//! state (`"s1"`, `"s2"`, `"default"`), session-scoped `reset_session: true`, invalid session name rejection,
//! and `"cqed"` topic exposure in `api`.

use serde_json::{json, Value};
use std::io::{BufRead, BufReader, Write};
use std::path::PathBuf;
use std::process::{Child, ChildStdin, ChildStdout, Command, Stdio};

struct Host {
    child: Child,
    tx: ChildStdin,
    rx: BufReader<ChildStdout>,
    next: u64,
    dir: PathBuf,
}

fn worker_present() {
    let w = PathBuf::from(env!("CARGO_BIN_EXE_nyx-mcp"))
        .with_file_name(format!("nyx-script-worker{}", std::env::consts::EXE_SUFFIX));
    assert!(
        w.is_file(),
        "the script worker is not at {}: build it with `cargo build --release -p nyx-script`",
        w.display()
    );
}

impl Host {
    fn start() -> Host {
        static N: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
        let dir = std::env::temp_dir().join(format!(
            "nyx_mcp_multisess_test_{}_{}",
            std::process::id(),
            N.fetch_add(1, std::sync::atomic::Ordering::SeqCst)
        ));
        let mut child = Command::new(env!("CARGO_BIN_EXE_nyx-mcp"))
            .arg("--dir")
            .arg(&dir)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .expect("spawn nyx-mcp");
        let tx = child.stdin.take().unwrap();
        let rx = BufReader::new(child.stdout.take().unwrap());
        let mut h = Host {
            child,
            tx,
            rx,
            next: 1,
            dir,
        };
        let _ = h.request(
            "initialize",
            json!({
                "protocolVersion": "2025-06-18",
                "capabilities": {},
                "clientInfo": { "name": "test", "version": "0" }
            }),
        );
        writeln!(
            h.tx,
            "{}",
            json!({ "jsonrpc": "2.0", "method": "notifications/initialized" })
        )
        .unwrap();
        h.tx.flush().unwrap();
        h
    }

    fn request(&mut self, method: &str, params: Value) -> Value {
        let id = self.next;
        self.next += 1;
        writeln!(
            self.tx,
            "{}",
            json!({ "jsonrpc": "2.0", "id": id, "method": method, "params": params })
        )
        .unwrap();
        self.tx.flush().unwrap();
        let mut line = String::new();
        self.rx.read_line(&mut line).unwrap();
        let v: Value = serde_json::from_str(&line).unwrap();
        assert_eq!(v["id"], json!(id));
        v
    }

    fn tool(&mut self, name: &str, args: Value) -> Value {
        self.request("tools/call", json!({ "name": name, "arguments": args }))
    }
}

impl Drop for Host {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

fn payload(r: &Value) -> Value {
    serde_json::from_str(r["result"]["content"][0]["text"].as_str().unwrap()).unwrap()
}

fn ok(r: &Value) -> Value {
    assert_eq!(r["result"]["isError"], false, "{r}");
    payload(r)
}

fn failure(r: &Value) -> String {
    assert_eq!(r["result"]["isError"], true, "{r}");
    payload(r)["message"].as_str().unwrap().to_string()
}

#[test]
fn tools_schema_exposes_session_and_cqed_topic() {
    let mut h = Host::start();
    let tools = h.request("tools/list", json!({}))["result"]["tools"]
        .as_array()
        .unwrap()
        .clone();
    for tool_name in ["script_run", "script_wait", "script_check"] {
        let t = tools.iter().find(|t| t["name"] == tool_name).unwrap();
        assert_eq!(
            t["inputSchema"]["properties"]["session"]["type"], "string",
            "{tool_name}"
        );
        assert_eq!(
            t["inputSchema"]["properties"]["session"]["default"], "default",
            "{tool_name}"
        );
    }
    let api_tool = tools.iter().find(|t| t["name"] == "api").unwrap();
    let topics: Vec<&str> = api_tool["inputSchema"]["properties"]["topic"]["enum"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_str().unwrap())
        .collect();
    assert!(
        topics.contains(&"cqed"),
        "api topic enum should include cqed: {topics:?}"
    );
}

#[test]
fn interleaved_sessions_maintain_independent_engines_repl_globals_and_scoped_reset() {
    worker_present();
    let mut h = Host::start();

    // Session s1: create project 'proj_s1', param w = 4e-7, REPL global x = 10
    let r1 = ok(&h.tool(
        "script_run",
        json!({
            "session": "s1",
            "allow_destructive": true,
            "source": "nyx.project_new(dim=2, title='proj_s1')\nnyx.set_param(name='w', value=4e-7)\nx = 10\ndef f(v):\n    return v + x\nf(5)"
        }),
    ));
    assert_eq!(r1["value"], json!(15));
    assert_eq!(r1["nyx"]["session_name"], json!("s1"));

    // Session s2: create project 'proj_s2', param w = 8e-7, REPL global x = 200
    let r2 = ok(&h.tool(
        "script_run",
        json!({
            "session": "s2",
            "allow_destructive": true,
            "source": "nyx.project_new(dim=3, title='proj_s2')\nnyx.set_param(name='w', value=8e-7)\nx = 200\ndef f(v):\n    return v * x\nf(3)"
        }),
    ));
    assert_eq!(r2["value"], json!(600));
    assert_eq!(r2["nyx"]["session_name"], json!("s2"));
    assert_ne!(r1["nyx"]["session"], r2["nyx"]["session"]);
    assert_ne!(r1["nyx"]["project_hash"], r2["nyx"]["project_hash"]);

    // Interleaved reads confirm s1 and s2 do not leak projects, parameters, or REPL globals
    let check_s1 = ok(&h.tool(
        "script_run",
        json!({
            "session": "s1",
            "source": "info = nyx.project_info()\n{'title': info['title'], 'dim': info['dim'], 'w': info['params'][0]['value'], 'x': x, 'f': f(1)}"
        }),
    ));
    assert_eq!(
        check_s1["value"],
        json!({ "title": "proj_s1", "dim": 2, "w": 4e-7, "x": 10, "f": 11 })
    );

    let check_s2 = ok(&h.tool(
        "script_run",
        json!({
            "session": "s2",
            "source": "info = nyx.project_info()\n{'title': info['title'], 'dim': info['dim'], 'w': info['params'][0]['value'], 'x': x, 'f': f(2)}"
        }),
    ));
    assert_eq!(
        check_s2["value"],
        json!({ "title": "proj_s2", "dim": 3, "w": 8e-7, "x": 200, "f": 400 })
    );

    // reset_session on s1 clears s1's REPL globals while preserving s1's engine project AND leaving s2 untouched
    let rst1 = ok(&h.tool(
        "script_run",
        json!({ "session": "s1", "reset_session": true }),
    ));
    assert_eq!(rst1["ok"], json!(true));
    assert_eq!(rst1["reset_session"], json!(true));

    // In s1, x is now undefined, but proj_s1 is still in s1's engine
    let err_s1 = failure(&h.tool(
        "script_check",
        json!({ "session": "s1", "source": "x + 1" }),
    ));
    assert!(err_s1.contains("x"), "{err_s1}");
    let s1_proj = ok(&h.tool(
        "script_run",
        json!({ "session": "s1", "source": "nyx.project_info()['title']" }),
    ));
    assert_eq!(s1_proj["value"], json!("proj_s1"));

    // In s2, x and f(v) and proj_s2 are all still intact!
    assert_eq!(
        ok(&h.tool("script_check", json!({ "session": "s2", "source": "f(x)" })))["status"],
        json!("ok")
    );
    let s2_still = ok(&h.tool(
        "script_run",
        json!({
            "session": "s2",
            "source": "[nyx.project_info()['title'], x, f(4)]"
        }),
    ));
    assert_eq!(s2_still["value"], json!(["proj_s2", 200, 800]));
}

#[test]
fn invalid_session_names_are_rejected() {
    let mut h = Host::start();
    for bad in ["", ".", "..", "../escape", "a/b", "a\\b", "bad space"] {
        for tool in ["script_run", "script_wait", "script_check"] {
            let err = failure(&h.tool(tool, json!({ "session": bad, "source": "1" })));
            assert!(
                err.contains("invalid session name"),
                "{tool} with {bad:?}: {err}"
            );
        }
    }
}

#[test]
fn session_limit_returns_jsonrpc_32002_when_exceeded() {
    worker_present();
    let mut h = Host::start();

    // "default" already counts as session #1; fill up to MAX_SESSIONS (= 32).
    assert_eq!(
        ok(&h.tool(
            "script_check",
            json!({ "session": "s1", "source": "1 + 1" })
        ))["status"],
        json!("ok")
    );
    for i in 2..32 {
        let r = ok(&h.tool(
            "script_run",
            json!({ "session": format!("s{i}"), "reset_session": true }),
        ));
        assert_eq!(r["ok"], json!(true));
    }

    for tool in ["script_check", "script_run"] {
        let resp = h.request(
            "tools/call",
            json!({ "name": tool, "arguments": { "session": "s32", "source": "1 + 1" } }),
        );
        assert_eq!(resp["error"]["code"], json!(-32002), "{resp}");
        let msg = resp["error"]["message"].as_str().unwrap_or("");
        assert!(msg.contains("SESSION_LIMIT_EXCEEDED"), "{resp}");
    }

    // Existing session remains usable.
    assert_eq!(
        ok(&h.tool(
            "script_check",
            json!({ "session": "s1", "source": "2 + 2" })
        ))["status"],
        json!("ok")
    );
}

#[test]
fn sessions_confine_paths_default_and_named_and_refuse_unisolated_solve() {
    worker_present();
    static N: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(1000);
    let base = std::env::temp_dir().join(format!(
        "nyx_mcp_sec08_{}_{}",
        std::process::id(),
        N.fetch_add(1, std::sync::atomic::Ordering::SeqCst)
    ));
    let _ = std::fs::remove_dir_all(&base);

    struct Cleanup(PathBuf);
    impl Drop for Cleanup {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }
    let _cleanup = Cleanup(base.clone());

    let fake_home = base.join("home");
    let docs = fake_home.join("Documents");
    let docs_nyx = docs.join("nyx");
    let docs_mcp = docs.join("nyx_runs").join("mcp");
    std::fs::create_dir_all(&docs_nyx).unwrap();
    std::fs::create_dir_all(&docs_mcp).unwrap();

    // Create valid project JSON files in ~/Documents (forbidden), ~/Documents/nyx (default allowed),
    // and ~/Documents/nyx_runs/mcp (default allowed).
    let mut tmp_eng = nyx_engine::Engine::new();
    tmp_eng
        .call("project_new", &json!({ "dim": 2, "title": "secret_docs" }))
        .unwrap();
    std::fs::write(docs.join("secret.nyx.json"), tmp_eng.project().to_json()).unwrap();
    tmp_eng
        .call("project_new", &json!({ "dim": 2, "title": "allowed_ws" }))
        .unwrap();
    std::fs::write(
        docs_nyx.join("allowed_ws.nyx.json"),
        tmp_eng.project().to_json(),
    )
    .unwrap();
    tmp_eng
        .call("project_new", &json!({ "dim": 2, "title": "allowed_mcp" }))
        .unwrap();
    std::fs::write(
        docs_mcp.join("allowed_mcp.nyx.json"),
        tmp_eng.project().to_json(),
    )
    .unwrap();

    // 1. Default invocation (no --dir, no --root) with isolated HOME/USERPROFILE:
    let mut child = Command::new(env!("CARGO_BIN_EXE_nyx-mcp"))
        .env("USERPROFILE", &fake_home)
        .env("HOME", &fake_home)
        .env_remove("NYX_WORKSPACE")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
        .expect("spawn nyx-mcp without --dir/--root");
    let tx = child.stdin.take().unwrap();
    let rx = BufReader::new(child.stdout.take().unwrap());
    let mut h_default = Host {
        child,
        tx,
        rx,
        next: 1,
        dir: base.join("unused_host_cleanup"),
    };
    let _ = h_default.request(
        "initialize",
        json!({
            "protocolVersion": "2025-06-18",
            "capabilities": {},
            "clientInfo": { "name": "test", "version": "0" }
        }),
    );
    writeln!(
        h_default.tx,
        "{}",
        json!({ "jsonrpc": "2.0", "method": "notifications/initialized" })
    )
    .unwrap();
    h_default.tx.flush().unwrap();

    let secret_path = docs
        .join("secret.nyx.json")
        .to_string_lossy()
        .replace('\\', "/");
    let allowed_ws_path = docs_nyx
        .join("allowed_ws.nyx.json")
        .to_string_lossy()
        .replace('\\', "/");
    let allowed_mcp_path = docs_mcp
        .join("allowed_mcp.nyx.json")
        .to_string_lossy()
        .replace('\\', "/");

    // "default" without --root CANNOT read ~/Documents/secret.nyx.json
    let err = failure(&h_default.tool(
        "script_run",
        json!({
            "allow_destructive": true,
            "source": format!("nyx.project_open(path={secret_path:?})")
        }),
    ));
    assert!(
        err.to_lowercase().contains("outside")
            || err.to_lowercase().contains("folder")
            || err.to_lowercase().contains("not allowed"),
        "default must refuse ~/Documents/secret.nyx.json: {err}"
    );

    // "default" without --root CAN read both mcp_dir() and Documents/nyx
    let r_ws = ok(&h_default.tool(
        "script_run",
        json!({
            "allow_destructive": true,
            "source": format!("nyx.project_open(path={allowed_ws_path:?})\nnyx.project_info()['title']")
        }),
    ));
    assert_eq!(r_ws["value"], json!("allowed_ws"));
    let r_mcp = ok(&h_default.tool(
        "script_run",
        json!({
            "allow_destructive": true,
            "source": format!("nyx.project_open(path={allowed_mcp_path:?})\nnyx.project_info()['title']")
        }),
    ));
    assert_eq!(r_mcp["value"], json!("allowed_mcp"));

    // Named sessions s1 and s2: s2 saves inside its own folder; s1 cannot read s2, mcp_dir, Documents/nyx, or ~/Documents
    ok(&h_default.tool(
        "script_run",
        json!({
            "session": "s2",
            "allow_destructive": true,
            "source": "nyx.project_new(dim=2, title='s2_only')\nnyx.project_save(path='s2_secret.nyx.json')"
        }),
    ));
    let s2_secret = docs_mcp
        .join("sessions")
        .join("s2")
        .join("s2_secret.nyx.json")
        .to_string_lossy()
        .replace('\\', "/");
    for (label, target) in [
        ("sibling s2", s2_secret.as_str()),
        ("~/Documents/secret.nyx.json", secret_path.as_str()),
        ("Documents/nyx", allowed_ws_path.as_str()),
        ("default mcp_dir", allowed_mcp_path.as_str()),
    ] {
        let err = failure(&h_default.tool(
            "script_run",
            json!({
                "session": "s1",
                "allow_destructive": true,
                "source": format!("nyx.project_open(path={target:?})")
            }),
        ));
        assert!(
            err.to_lowercase().contains("outside")
                || err.to_lowercase().contains("folder")
                || err.to_lowercase().contains("not allowed"),
            "named session s1 must refuse {label}: {err}"
        );
    }

    // solve_run(isolate=false) is refused in MCP sessions (worker isolation locked)
    let err_iso = failure(&h_default.tool(
        "script_run",
        json!({
            "session": "s1",
            "source": "nyx.solve_run(isolate=False)"
        }),
    ));
    assert!(
        err_iso.contains("isolate") || err_iso.contains("isolation"),
        "solve_run(isolate=False) must be refused: {err_iso}"
    );
    drop(h_default);

    // 2. Explicit --root without --dir keeps dir inside <root>/.nyx_mcp (never touching ~/Documents) and shares --root across sessions
    let explicit_root = base.join("explicit_root");
    let explicit_home = base.join("explicit_home");
    std::fs::create_dir_all(&explicit_root).unwrap();
    std::fs::create_dir_all(&explicit_home).unwrap();
    std::fs::write(
        explicit_root.join("shared.nyx.json"),
        tmp_eng.project().to_json(),
    )
    .unwrap();

    let mut child2 = Command::new(env!("CARGO_BIN_EXE_nyx-mcp"))
        .arg("--root")
        .arg(&explicit_root)
        .env("USERPROFILE", &explicit_home)
        .env("HOME", &explicit_home)
        .env_remove("NYX_WORKSPACE")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
        .expect("spawn nyx-mcp with --root only");
    let tx2 = child2.stdin.take().unwrap();
    let rx2 = BufReader::new(child2.stdout.take().unwrap());
    let mut h_root = Host {
        child: child2,
        tx: tx2,
        rx: rx2,
        next: 1,
        dir: base.join("unused_host_cleanup2"),
    };
    let _ = h_root.request(
        "initialize",
        json!({
            "protocolVersion": "2025-06-18",
            "capabilities": {},
            "clientInfo": { "name": "test", "version": "0" }
        }),
    );
    writeln!(
        h_root.tx,
        "{}",
        json!({ "jsonrpc": "2.0", "method": "notifications/initialized" })
    )
    .unwrap();
    h_root.tx.flush().unwrap();

    let r_shared = ok(&h_root.tool(
        "script_run",
        json!({
            "session": "s1",
            "allow_destructive": true,
            "source": "nyx.project_open(path='shared.nyx.json')\nnyx.project_info()['title']"
        }),
    ));
    assert_eq!(r_shared["value"], json!("allowed_mcp"));
    assert!(
        explicit_root.join(".nyx_mcp").is_dir(),
        "--root without --dir must store MCP dir at <root>/.nyx_mcp"
    );
    assert!(
        !explicit_home.join("Documents").exists(),
        "--root without --dir must never touch ~/Documents"
    );
    // Out-of-root error sanitization must not leak the host home directory path.
    let err_no_leak = failure(&h_root.tool(
        "script_run",
        json!({
            "session": "s1",
            "allow_destructive": true,
            "source": format!("nyx.project_open(path={:?})", explicit_home.join("secret.nyx.json").to_string_lossy())
        }),
    ));
    let home_str = explicit_home.to_string_lossy();
    assert!(
        !err_no_leak.contains(home_str.as_ref()),
        "host home leaked in error: {err_no_leak}"
    );
    assert!(
        err_no_leak.contains("<restricted>"),
        "expected <restricted> in sanitized error: {err_no_leak}"
    );
}

#[test]
fn reserved_con_batch_cap_read_only_and_multi_slice_print_truncation() {
    worker_present();
    let mut h = Host::start();

    // 1. Windows reserved stem "con" (and case/extension variants) rejected for scripts & sessions.
    for bad in ["con", "CON", "con.nys", ".dot"] {
        let err_path = failure(&h.tool("script_run", json!({ "path": bad })));
        assert!(
            err_path.contains("script name") || err_path.contains("reserved"),
            "{bad}: {err_path}"
        );
        let err_save = failure(&h.tool("script_run", json!({ "source": "1", "save_as": bad })));
        assert!(
            err_save.contains("script name") || err_save.contains("reserved"),
            "{bad}: {err_save}"
        );
        let err_sess = failure(&h.tool("script_run", json!({ "session": bad, "source": "1" })));
        assert!(
            err_sess.contains("invalid session name"),
            "{bad}: {err_sess}"
        );
    }

    // 2. JSON-RPC batch > 32 and empty batch rejected with -32600.
    writeln!(h.tx, "[]").unwrap();
    h.tx.flush().unwrap();
    let mut line = String::new();
    h.rx.read_line(&mut line).unwrap();
    let empty_resp: Value = serde_json::from_str(&line).unwrap();
    assert_eq!(empty_resp["error"]["code"], json!(-32600), "{empty_resp}");

    let batch_33: Vec<Value> = (1..=33)
        .map(|i| json!({ "jsonrpc": "2.0", "id": i, "method": "ping", "params": {} }))
        .collect();
    writeln!(h.tx, "{}", Value::Array(batch_33)).unwrap();
    h.tx.flush().unwrap();
    line.clear();
    h.rx.read_line(&mut line).unwrap();
    let big_resp: Value = serde_json::from_str(&line).unwrap();
    assert_eq!(big_resp["error"]["code"], json!(-32600), "{big_resp}");

    // 3. Multi-slice > 64 KiB print truncation across polling Step::Running slices in Server::drive.
    let src = "\
nyx.project_new(title='trunc', h=1.2e-7)
nyx.add_rect(name='box', min=[-2.5e-6, -2e-6], max=[2.5e-6, 0.0])
nyx.add_rect(name='clad', min=[-2.5e-6, 0.0], max=[2.5e-6, 1.5e-6])
nyx.add_rect(name='core', min=[-2.5e-7, 0.0], max=[2.5e-7, 3e-7])
nyx.add_overlay(name='regions', regions=[{'name': 'BOX', 'input': 'box'}, {'name': 'clad', 'input': 'clad'}, {'name': 'Si', 'input': 'core'}])
nyx.add_physics(physics='ems', study='modes', order=2, study_params={'freq': 299792458.0 / 1.55e-6, 'n_target': 2.9, 'n_modes': 2})
nyx.set_material(physics='ems', region='BOX', material='silica')
nyx.set_material(physics='ems', region='clad', material='silica')
nyx.set_material(physics='ems', region='Si', material='silicon')
nyx.set_mesh(adapt_scale=0.4)
for _ in range(40):
    print('A' * 1000)
nyx.solve_run()
for _ in range(40):
    print('B' * 1000)
'done'
";
    let res = ok(&h.tool(
        "script_run",
        json!({ "source": src, "allow_destructive": true, "wait_s": 60 }),
    ));
    assert_eq!(res["status"], json!("done"), "{res}");
    let printed: Vec<&str> = res["printed"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_str().unwrap())
        .collect();
    let trunc_notes: Vec<&&str> = printed.iter().filter(|l| l.contains("truncated")).collect();
    assert_eq!(
        trunc_notes.len(),
        1,
        "expected a single truncation note across slices: {printed:?}"
    );
    let content_bytes: usize = printed
        .iter()
        .filter(|l| !l.contains("truncated"))
        .map(|l| l.len())
        .sum();
    assert!(
        content_bytes <= nyx_mcp::MCP_OUTPUT_BYTES,
        "content_bytes {content_bytes} exceeded limit"
    );

    // Also verify cumulative print limit holds across script_run (wait_s=0) + script_wait slices.
    let res_pause = ok(&h.tool(
        "script_run",
        json!({ "source": src, "allow_destructive": true, "wait_s": 0 }),
    ));
    assert_eq!(res_pause["status"], json!("running"), "{res_pause}");
    let res_cont = ok(&h.tool("script_wait", json!({ "wait_s": 60 })));
    assert_eq!(res_cont["status"], json!("done"), "{res_cont}");
    let p1: Vec<&str> = res_pause["printed"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_str().unwrap())
        .collect();
    let p2: Vec<&str> = res_cont["printed"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_str().unwrap())
        .collect();
    let notes_total = p1
        .iter()
        .chain(p2.iter())
        .filter(|l| l.contains("truncated"))
        .count();
    assert_eq!(
        notes_total, 1,
        "expected one truncation note across script_run + script_wait"
    );
    let bytes_total: usize = p1
        .iter()
        .chain(p2.iter())
        .filter(|l| !l.contains("truncated"))
        .map(|l| l.len())
        .sum();
    assert!(
        bytes_total <= nyx_mcp::MCP_OUTPUT_BYTES,
        "bytes_total {bytes_total} exceeded limit"
    );

    drop(h);

    // 4. --read-only CLI flag refuses save_as, allow_destructive, and mutating/writing commands.
    static RO_N: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
    let ro_dir = std::env::temp_dir().join(format!(
        "nyx_mcp_readonly_{}_{}",
        std::process::id(),
        RO_N.fetch_add(1, std::sync::atomic::Ordering::SeqCst)
    ));
    let mut ro_child = Command::new(env!("CARGO_BIN_EXE_nyx-mcp"))
        .arg("--dir")
        .arg(&ro_dir)
        .arg("--read-only")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
        .expect("spawn nyx-mcp --read-only");
    let ro_tx = ro_child.stdin.take().unwrap();
    let ro_rx = BufReader::new(ro_child.stdout.take().unwrap());
    let mut h_ro = Host {
        child: ro_child,
        tx: ro_tx,
        rx: ro_rx,
        next: 1,
        dir: ro_dir,
    };
    let _ = h_ro.request(
        "initialize",
        json!({
            "protocolVersion": "2025-06-18",
            "capabilities": {},
            "clientInfo": { "name": "test", "version": "0" }
        }),
    );
    writeln!(
        h_ro.tx,
        "{}",
        json!({ "jsonrpc": "2.0", "method": "notifications/initialized" })
    )
    .unwrap();
    h_ro.tx.flush().unwrap();

    let ro_ok = ok(&h_ro.tool(
        "script_run",
        json!({ "source": "nyx.project_info()['title']" }),
    ));
    assert_eq!(ro_ok["value"], json!("Untitled"));

    for (label, args) in [
        ("save_as", json!({ "source": "1 + 1", "save_as": "saved" })),
        (
            "allow_destructive",
            json!({ "source": "1 + 1", "allow_destructive": true }),
        ),
        (
            "set_param",
            json!({ "source": "nyx.set_param(name='w', value=1e-6)" }),
        ),
        ("project_new", json!({ "source": "nyx.project_new(dim=2)" })),
        (
            "figure",
            json!({ "source": "nyx.figure(physics='ems', path='out.png')" }),
        ),
        (
            "nyx.call",
            json!({ "source": "nyx.call('set_param', name='w', value=1e-6)" }),
        ),
        (
            "getattr",
            json!({ "source": "getattr(nyx, 'set_param')(name='w', value=1e-6)" }),
        ),
    ] {
        let err = failure(&h_ro.tool("script_run", args));
        assert!(err.to_lowercase().contains("read-only"), "{label}: {err}");
    }
    drop(h_ro);

    // 5. SEC-09 mcp_dir fallback order: HOME/USERPROFILE -> XDG_RUNTIME_DIR -> UID-isolated temp dir (never bare nyx_runs/mcp)
    let xdg_dir = std::env::temp_dir().join(format!("nyx_xdg_rt_{}", std::process::id()));
    let _ = std::fs::create_dir_all(&xdg_dir);
    let out_xdg = Command::new(env!("CARGO_BIN_EXE_nyx-mcp"))
        .arg("--help")
        .env_remove("USERPROFILE")
        .env_remove("HOME")
        .env("XDG_RUNTIME_DIR", &xdg_dir)
        .output()
        .expect("run nyx-mcp --help with XDG_RUNTIME_DIR");
    let help_xdg = String::from_utf8_lossy(&out_xdg.stdout);
    let want_xdg = xdg_dir.join("nyx_runs").join("mcp");
    assert!(
        help_xdg.contains(&want_xdg.display().to_string()),
        "expected XDG_RUNTIME_DIR mcp dir in: {help_xdg}"
    );

    let fb_tmp = std::env::temp_dir().join(format!("nyx_fb_tmp_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&fb_tmp);
    std::fs::create_dir_all(&fb_tmp).unwrap();
    let out_fallback = Command::new(env!("CARGO_BIN_EXE_nyx-mcp"))
        .arg("--help")
        .env_remove("USERPROFILE")
        .env_remove("HOME")
        .env_remove("XDG_RUNTIME_DIR")
        .env("TMP", &fb_tmp)
        .env("TEMP", &fb_tmp)
        .env("TMPDIR", &fb_tmp)
        .output()
        .expect("run nyx-mcp --help without home or XDG_RUNTIME_DIR");
    let help_fb = String::from_utf8_lossy(&out_fallback.stdout);
    let bare_shared = fb_tmp.join("nyx_runs").join("mcp");
    assert!(
        !help_fb.contains(&bare_shared.display().to_string()),
        "must never fall back to shared bare temp dir: {help_fb}"
    );
    assert!(
        help_fb.contains("nyx-u") && help_fb.contains("-runs"),
        "expected UID/user-isolated temp fallback in: {help_fb}"
    );
    let _ = std::fs::remove_dir_all(&xdg_dir);
    let _ = std::fs::remove_dir_all(&fb_tmp);

    // 6. Symlink/reparse rejection on scripts_dir and sessions/<name>
    static SYM_N: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
    let sym_base = std::env::temp_dir().join(format!(
        "nyx_mcp_sym_{}_{}",
        std::process::id(),
        SYM_N.fetch_add(1, std::sync::atomic::Ordering::SeqCst)
    ));
    let sym_dir = sym_base.join("ws");
    let sym_target = sym_base.join("outside_target");
    std::fs::create_dir_all(sym_dir.join("sessions")).unwrap();
    std::fs::create_dir_all(&sym_target).unwrap();

    #[cfg(windows)]
    {
        for link in [
            sym_dir.join("scripts"),
            sym_dir.join("sessions").join("evil"),
        ] {
            let st = Command::new("cmd")
                .args(["/C", "mklink", "/J"])
                .arg(&link)
                .arg(&sym_target)
                .output()
                .unwrap();
            assert!(
                st.status.success(),
                "mklink failed: {}",
                String::from_utf8_lossy(&st.stdout)
            );
        }
    }
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink(&sym_target, sym_dir.join("scripts")).unwrap();
        std::os::unix::fs::symlink(&sym_target, sym_dir.join("sessions").join("evil")).unwrap();
    }

    let mut sym_child = Command::new(env!("CARGO_BIN_EXE_nyx-mcp"))
        .arg("--dir")
        .arg(&sym_dir)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
        .expect("spawn nyx-mcp for symlink test");
    let sym_tx = sym_child.stdin.take().unwrap();
    let sym_rx = BufReader::new(sym_child.stdout.take().unwrap());
    let mut h_sym = Host {
        child: sym_child,
        tx: sym_tx,
        rx: sym_rx,
        next: 1,
        dir: sym_dir.clone(),
    };
    let _ = h_sym.request(
        "initialize",
        json!({ "protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": { "name": "test", "version": "0" } }),
    );
    writeln!(
        h_sym.tx,
        "{}",
        json!({ "jsonrpc": "2.0", "method": "notifications/initialized" })
    )
    .unwrap();
    h_sym.tx.flush().unwrap();

    let err_scripts = failure(&h_sym.tool("script_run", json!({ "path": "foo" })));
    assert!(
        err_scripts.contains("symlink"),
        "symlinked scripts_dir must be refused: {err_scripts}"
    );
    let resp_sess = h_sym.tool(
        "script_run",
        json!({ "session": "evil", "source": "1 + 1" }),
    );
    assert!(
        resp_sess.get("error").is_some(),
        "symlinked sessions/<name> must be refused: {resp_sess}"
    );
    drop(h_sym);
    let _ = std::fs::remove_dir_all(&sym_base);
}
